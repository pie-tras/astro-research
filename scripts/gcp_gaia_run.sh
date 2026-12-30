#!/usr/bin/env bash
# Launch, monitor, export, and tear down a Google Cloud Spot VM running the
# Gaia DR4 search (`./survey` and optional `changes`).
#
# Designed to stay inside Google AI Ultra monthly GCP developer credits ($40-$100/mo):
#   - 3.9 TB download from ESA -> GCP VM is internet INGRESS ($0.00).
#   - Uses --network-tier=STANDARD (200 GiB/mo free internet egress).
#   - Attaches a separate persistent data disk (--no-auto-delete) so Spot
#     preemptions never lose finished sections; a systemd unit auto-resumes on boot.
#   - Stops the VM automatically when the run finishes (exit code 0) so an idle
#     machine never burns credits.
#
# Usage:
#   scripts/gcp_gaia_run.sh create [--mode test|full|changes] [options]
#   scripts/gcp_gaia_run.sh status [options]
#   scripts/gcp_gaia_run.sh export [--out DIR] [options]
#   scripts/gcp_gaia_run.sh upload-gcs gs://BUCKET/PREFIX [options]
#   scripts/gcp_gaia_run.sh stop|start|delete [options]
set -euo pipefail

VM_NAME="gaia-dr4-runner"
DISK_NAME=""
ZONE="europe-north1-a"
MACHINE="e2-highcpu-16"
DISK_GB="500"
DISK_TYPE="pd-standard"
BOOT_GB="30"
MODE="test"
SHARE=""
THREADS=""
DOWNLOADS=""
HOURS=""
GPU="off"
GCS_BUCKET=""
REPO_URL="https://github.com/pie-tras/astro-research.git"
REPO_REF="main"
PROJECT=""
STOP_ON_DONE=1
DRY_RUN=0
DELETE_DISK=0
OUT_DIR="data"

usage() {
    cat <<'EOF'
Usage: scripts/gcp_gaia_run.sh <command> [options]

Commands:
  create                 Create data disk + Spot VM with auto-resuming systemd service
  status                 Print systemd state, disk usage, and `./survey status`
  logs                   Tail the runner service log on the VM
  export                 Run `scripts/share_gaia.sh` on the VM and copy compact .tar locally
  upload-gcs <gs://...>  Copy the full run folder to a same-region Cloud Storage bucket
  stop                   Stop the VM (keeps the data disk)
  start                  Restart a stopped/preempted VM (systemd auto-resumes the run)
  delete                 Delete the VM (add --delete-disk to also delete the data disk)

Options:
  --name NAME            VM name (default: gaia-dr4-runner)
  --disk-name NAME       Data disk name (default: <name>-data)
  --zone ZONE            GCP zone (default: europe-north1-a; near ESA, low Spot rate)
  --machine TYPE         Machine type (default: e2-highcpu-16; e.g. c3-highcpu-22, g2-standard-4)
  --disk-gb N            Data disk size in GiB (default: 500; use 60 for 1% test only)
  --disk-type TYPE       pd-standard ($0.04/GB-mo) or pd-balanced ($0.10/GB-mo) (default: pd-standard)
  --mode MODE            test | full | changes (default: test)
  --share S              Share slice for parallel VMs, e.g. 1/2 or 1-3/4 (only for --mode full)
  --threads N            Override processor threads passed to survey/changes
  --downloads N          Override concurrent downloads passed to survey
  --hours H              Stop after H hours (optional safety cap)
  --gpu MODE             auto | on | off (default: off; set on only with GPU machine + Vulkan)
  --gcs-bucket gs://...  Auto-sync run + compact export to GCS on clean completion
  --repo URL             Git repository URL (default: https://github.com/pie-tras/astro-research.git)
  --ref REF              Git branch/tag/commit to check out (default: main)
  --project ID           GCP project ID (default: gcloud active project)
  --no-stop-on-done      Leave VM running after exit code 0 (default: power off on completion)
  --out DIR              Local directory for `export` (default: data)
  --delete-disk          With `delete`, also delete the persistent data disk
  --dry-run              Print commands without running gcloud
  -h, --help             Show this help
EOF
}

if [[ $# -lt 1 ]]; then
    usage
    exit 1
fi

CMD="$1"
shift

GCS_ARG=""
if [[ "$CMD" == "upload-gcs" && $# -ge 1 && "${1:-}" != --* ]]; then
    GCS_ARG="$1"
    shift
fi

while [[ $# -gt 0 ]]; do
    case "$1" in
        --name) VM_NAME="$2"; shift 2 ;;
        --disk-name) DISK_NAME="$2"; shift 2 ;;
        --zone) ZONE="$2"; shift 2 ;;
        --machine) MACHINE="$2"; shift 2 ;;
        --disk-gb) DISK_GB="$2"; shift 2 ;;
        --disk-type) DISK_TYPE="$2"; shift 2 ;;
        --mode) MODE="$2"; shift 2 ;;
        --share) SHARE="$2"; shift 2 ;;
        --threads) THREADS="$2"; shift 2 ;;
        --downloads) DOWNLOADS="$2"; shift 2 ;;
        --hours) HOURS="$2"; shift 2 ;;
        --gpu) GPU="$2"; shift 2 ;;
        --gcs-bucket) GCS_BUCKET="$2"; shift 2 ;;
        --repo) REPO_URL="$2"; shift 2 ;;
        --ref) REPO_REF="$2"; shift 2 ;;
        --project) PROJECT="$2"; shift 2 ;;
        --no-stop-on-done) STOP_ON_DONE=0; shift ;;
        --out) OUT_DIR="$2"; shift 2 ;;
        --delete-disk) DELETE_DISK=1; shift ;;
        --dry-run) DRY_RUN=1; shift ;;
        -h|--help) usage; exit 0 ;;
        *) echo "Unknown option: $1" >&2; usage >&2; exit 2 ;;
    esac
done

case "$MODE" in
    test|full|changes) ;;
    *) echo "Invalid --mode '$MODE' (expected test, full, or changes)" >&2; exit 2 ;;
esac

if [[ -z "$DISK_NAME" ]]; then
    DISK_NAME="${VM_NAME}-data"
fi

GCLOUD_BASE=(gcloud)
if [[ -n "$PROJECT" ]]; then
    GCLOUD_BASE+=(--project "$PROJECT")
fi

run_cmd() {
    if [[ "$DRY_RUN" -eq 1 ]]; then
        printf '[dry-run]'
        printf ' %q' "$@"
        printf '\n'
    else
        "$@"
    fi
}

require_gcloud() {
    if [[ "$DRY_RUN" -eq 0 ]] && ! command -v gcloud >/dev/null 2>&1; then
        echo "gcloud CLI not found. Install from https://cloud.google.com/sdk/docs/install and run 'gcloud auth login'." >&2
        exit 1
    fi
}

build_runner_args() {
    local args=()
    case "$MODE" in
        test)
            args=(./survey test --dir /mnt/gaia/run --yes --plain --gpu "$GPU")
            ;;
        full)
            args=(./survey full --dir /mnt/gaia/run --yes --plain --gpu "$GPU")
            if [[ -n "$SHARE" ]]; then
                args+=(--share "$SHARE")
            fi
            ;;
        changes)
            args=(/mnt/gaia/astro-research/target/release/changes run /mnt/gaia/changes)
            ;;
    esac
    if [[ -n "$THREADS" ]]; then
        args+=(--threads "$THREADS")
    fi
    if [[ -n "$DOWNLOADS" && "$MODE" != "changes" ]]; then
        args+=(--downloads "$DOWNLOADS")
    fi
    if [[ -n "$HOURS" ]]; then
        args+=(--hours "$HOURS")
    fi
    printf '%q ' "${args[@]}"
}

write_startup_script() {
    local out_file="$1"
    local run_line
    run_line="$(build_runner_args)"
    cat >"$out_file" <<EOF
#!/usr/bin/env bash
set -euo pipefail

MOUNT_DIR="/mnt/gaia"
DEV="/dev/disk/by-id/google-gaia-data"

# 1. Mount persistent data disk (idempotent: only formats if blank)
mkdir -p "\$MOUNT_DIR"
if ! mountpoint -q "\$MOUNT_DIR"; then
    if ! blkid "\$DEV" >/dev/null 2>&1; then
        mkfs.ext4 -m 0 -E lazy_itable_init=0,lazy_journal_init=0,discard "\$DEV"
    fi
    mount -o discard,defaults "\$DEV" "\$MOUNT_DIR"
    if ! grep -q "\$DEV" /etc/fstab; then
        echo "\$DEV \$MOUNT_DIR ext4 discard,defaults,nofail 0 2" >> /etc/fstab
    fi
fi

# 2. Install toolchain once
if ! command -v cargo >/dev/null 2>&1 && [[ ! -x /root/.cargo/bin/cargo ]]; then
    export DEBIAN_FRONTEND=noninteractive
    apt-get update -qq
    apt-get install -y -qq build-essential pkg-config libssl-dev git curl ca-certificates python3 python3-venv
    curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs | sh -s -- -y --profile minimal
fi
export PATH="/root/.cargo/bin:\$PATH"

# 3. Clone or fast-forward repo on the persistent disk
REPO_DIR="\$MOUNT_DIR/astro-research"
if [[ ! -d "\$REPO_DIR/.git" ]]; then
    git clone --branch "${REPO_REF}" --single-branch "${REPO_URL}" "\$REPO_DIR"
else
    git -C "\$REPO_DIR" fetch --quiet origin "${REPO_REF}" || true
fi

# 4. Build release binaries once (reuses cached target/ on persistent disk across Spot restarts)
cargo build --release -p survey -p changes --manifest-path "\$REPO_DIR/Cargo.toml"

# 5. Write runner wrapper + systemd service so every Spot reboot resumes automatically
cat >/usr/local/bin/gaia-survey-runner.sh <<'RUNEOF'
#!/usr/bin/env bash
set -euo pipefail
export PATH="/root/.cargo/bin:\$PATH"
cd /mnt/gaia/astro-research
set +e
${run_line}
rc=\$?
set -e
echo "Runner exited with code \$rc at \$(date -u +%Y-%m-%dT%H:%M:%SZ)"
if [[ "\$rc" -eq 0 ]]; then
    if [[ "${MODE}" != "changes" ]]; then
        scripts/share_gaia.sh /mnt/gaia/run || true
        if [[ -n "${GCS_BUCKET}" ]]; then
            gcloud storage rsync -r /mnt/gaia/run "${GCS_BUCKET%/}/run" || true
            for f in /mnt/gaia/run-*.tar; do
                [[ -f "\$f" ]] && gcloud storage cp "\$f" "${GCS_BUCKET%/}/" || true
            done
        fi
    else
        /mnt/gaia/astro-research/target/release/changes list /mnt/gaia/changes --check || true
        if [[ -n "${GCS_BUCKET}" ]]; then
            gcloud storage rsync -r /mnt/gaia/changes "${GCS_BUCKET%/}/changes" || true
        fi
    fi
    if [[ "${STOP_ON_DONE}" -eq 1 ]]; then
        echo "Run complete (exit 0); powering off VM to stop compute billing."
        systemctl poweroff
    fi
fi
exit "\$rc"
RUNEOF
chmod +x /usr/local/bin/gaia-survey-runner.sh

cat >/etc/systemd/system/gaia-survey.service <<'SVCEOF'
[Unit]
Description=Gaia DR4 astro-research runner (auto-resumes on Spot reboot)
After=network-online.target
Wants=network-online.target

[Service]
Type=simple
ExecStart=/usr/local/bin/gaia-survey-runner.sh
Restart=on-failure
RestartSec=30
TimeoutStopSec=120
KillSignal=SIGINT
StandardOutput=journal
StandardError=journal

[Install]
WantedBy=multi-user.target
SVCEOF

systemctl daemon-reload
systemctl enable --now gaia-survey.service
EOF
}

require_gcloud

case "$CMD" in
    create)
        tmp_startup="$(mktemp)"
        trap 'rm -f "$tmp_startup"' EXIT
        write_startup_script "$tmp_startup"
        if [[ "$DRY_RUN" -eq 1 ]]; then
            echo "# Startup script preview written to $tmp_startup (first 15 lines):"
            head -n 15 "$tmp_startup"
        fi
        # Create persistent data disk if it does not already exist
        if [[ "$DRY_RUN" -eq 1 ]] || ! "${GCLOUD_BASE[@]}" compute disks describe "$DISK_NAME" --zone "$ZONE" >/dev/null 2>&1; then
            run_cmd "${GCLOUD_BASE[@]}" compute disks create "$DISK_NAME" \
                --zone "$ZONE" \
                --size "${DISK_GB}GB" \
                --type "$DISK_TYPE"
        else
            echo "Reusing existing persistent disk '$DISK_NAME' in $ZONE"
        fi
        scopes="storage-rw,logging-write,monitoring-write"
        run_cmd "${GCLOUD_BASE[@]}" compute instances create "$VM_NAME" \
            --zone "$ZONE" \
            --machine-type "$MACHINE" \
            --provisioning-model=SPOT \
            --instance-termination-action=STOP \
            --network-interface="network-tier=STANDARD,stack-type=IPV4_ONLY,subnet=default" \
            --boot-disk-size="${BOOT_GB}GB" \
            --boot-disk-type=pd-balanced \
            --image-family=ubuntu-2404-lts-amd64 \
            --image-project=ubuntu-os-cloud \
            --disk="name=${DISK_NAME},device-name=gaia-data,mode=rw,boot=no,auto-delete=no" \
            --scopes="$scopes" \
            --metadata-from-file="startup-script=${tmp_startup}"
        echo "Created Spot VM '$VM_NAME' ($MACHINE, $ZONE, mode=$MODE, Standard Tier networking)."
        echo "Monitor with: scripts/gcp_gaia_run.sh status --name $VM_NAME --zone $ZONE"
        ;;
    status)
        run_cmd "${GCLOUD_BASE[@]}" compute ssh "$VM_NAME" --zone "$ZONE" --command \
            'systemctl is-active gaia-survey.service || true; df -h /mnt/gaia || true; if [ -f /mnt/gaia/run/run.toml ]; then /mnt/gaia/astro-research/target/release/survey status /mnt/gaia/run; else journalctl -u gaia-survey.service -n 20 --no-pager; fi'
        ;;
    logs)
        run_cmd "${GCLOUD_BASE[@]}" compute ssh "$VM_NAME" --zone "$ZONE" --command \
            'journalctl -u gaia-survey.service -n 60 -f --no-pager'
        ;;
    export)
        mkdir -p "$OUT_DIR"
        if [[ "$MODE" == "changes" ]]; then
            run_cmd "${GCLOUD_BASE[@]}" compute ssh "$VM_NAME" --zone "$ZONE" --command \
                'cd /mnt/gaia/astro-research && /mnt/gaia/astro-research/target/release/changes list /mnt/gaia/changes --check && ls -lh /mnt/gaia/changes/*.csv'
            run_cmd "${GCLOUD_BASE[@]}" compute scp --zone "$ZONE" \
                "${VM_NAME}:/mnt/gaia/changes/*.csv" "$OUT_DIR/"
            echo "Copied Gaia changes CSV tables into $OUT_DIR/"
        else
            run_cmd "${GCLOUD_BASE[@]}" compute ssh "$VM_NAME" --zone "$ZONE" --command \
                'cd /mnt/gaia/astro-research && scripts/share_gaia.sh /mnt/gaia/run && ls -lh /mnt/gaia/run-*.tar'
            run_cmd "${GCLOUD_BASE[@]}" compute scp --zone "$ZONE" \
                "${VM_NAME}:/mnt/gaia/run-*.tar" "$OUT_DIR/"
            echo "Copied compact Gaia export into $OUT_DIR/"
        fi
        ;;
    upload-gcs)
        target="${GCS_ARG:-$GCS_BUCKET}"
        if [[ -z "$target" ]]; then
            echo "Provide a gs://BUCKET/PREFIX destination." >&2
            exit 2
        fi
        if [[ "$MODE" == "changes" ]]; then
            run_cmd "${GCLOUD_BASE[@]}" compute ssh "$VM_NAME" --zone "$ZONE" --command \
                "gcloud storage rsync -r /mnt/gaia/changes '${target%/}/changes'"
        else
            run_cmd "${GCLOUD_BASE[@]}" compute ssh "$VM_NAME" --zone "$ZONE" --command \
                "gcloud storage rsync -r /mnt/gaia/run '${target%/}/run' && ls -lh /mnt/gaia/run-*.tar 2>/dev/null && gcloud storage cp /mnt/gaia/run-*.tar '${target%/}/' || true"
        fi
        ;;
    stop)
        run_cmd "${GCLOUD_BASE[@]}" compute instances stop "$VM_NAME" --zone "$ZONE"
        ;;
    start)
        run_cmd "${GCLOUD_BASE[@]}" compute instances start "$VM_NAME" --zone "$ZONE"
        ;;
    delete)
        run_cmd "${GCLOUD_BASE[@]}" compute instances delete "$VM_NAME" --zone "$ZONE" --quiet
        if [[ "$DELETE_DISK" -eq 1 ]]; then
            run_cmd "${GCLOUD_BASE[@]}" compute disks delete "$DISK_NAME" --zone "$ZONE" --quiet
        else
            echo "Kept persistent disk '$DISK_NAME'. Pass --delete-disk to remove it and stop disk billing."
        fi
        ;;
    *)
        echo "Unknown command: $CMD" >&2
        usage >&2
        exit 2
        ;;
esac
