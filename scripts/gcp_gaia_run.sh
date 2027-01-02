#!/usr/bin/env bash
# Launch, monitor, export, and tear down a Google Cloud Spot VM running the
# Gaia DR4 search (`survey` and optional `changes`).
#
# Designed to stay inside Google AI Ultra monthly GCP developer credits ($40-$100/mo):
#   - 4.7 TB download from ESA -> GCP VM is internet INGRESS ($0.00).
#   - Uses --network-tier=STANDARD (200 GiB/mo free internet egress).
#   - Attaches a separate persistent data disk (auto-delete=no, default 800 GB) so
#     Spot preemptions never lose finished sections.
#   - Spot preemptions stop the VM (--instance-termination-action=STOP); run
#     `scripts/gcp_gaia_run.sh start` to boot it back up, after which systemd
#     automatically resumes from the last completed section. With
#     `auto-restart on`, Google Cloud does that by itself, up to the hard deadline.
#   - Hard cost safeguards:
#       1. Non-resetting VM wall-clock deadline (--termination-time, default 4h
#          test / 192h full / 12h changes) enforced by Compute Engine across
#          Spot stops and restarts.
#       2. Terminal exit codes (0, 3, 4, 5), setup failures, and repeated crash
#          failures (capped at 5) write a halt marker and power off the VM.
#       3. Same-region GCS bucket validation refuses cross-region uploads unless
#          --allow-cross-region is passed; periodic backups and retry-verified
#          uploads protect results; `delete --delete-disk` refuses without a
#          verified upload or export unless --force is given.
#
# Usage:
#   scripts/gcp_gaia_run.sh create [--mode test|full|changes] [options]
#   scripts/gcp_gaia_run.sh status [options]
#   scripts/gcp_gaia_run.sh logs [options]
#   scripts/gcp_gaia_run.sh progress [options]
#   scripts/gcp_gaia_run.sh export [--out DIR] [options]
#   scripts/gcp_gaia_run.sh upload-gcs gs://BUCKET/PREFIX [options]
#   scripts/gcp_gaia_run.sh auto-restart on|off|status [options]
#   scripts/gcp_gaia_run.sh stop|start|resume|delete [options]
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
VM_NAME="gaia-dr4-runner"
DISK_NAME=""
ZONE="europe-north1-a"
MACHINE="e2-highcpu-16"
DISK_GB="800"
DISK_TYPE="pd-standard"
BOOT_GB="30"
MODE="test"
SHARE=""
THREADS=""
DOWNLOADS=""
HOURS=""
MAX_HOURS=""
EXTEND_HOURS=""
GCS_BUCKET=""
SYNC_HOURS="3"
ALLOW_CROSS_REGION=0
REPO_URL="https://github.com/pie-tras/astro-research.git"
REPO_REF="main"
UPDATE_REPO=0
PROGRESS=0
ON_DEMAND=0
PROJECT=""
STOP_ON_DONE=1
DRY_RUN=0
DELETE_DISK=0
FORCE=0
OUT_DIR="data"

usage() {
    cat <<'EOF'
Usage: scripts/gcp_gaia_run.sh <command> [options]

Commands:
  create                 Create data disk + Spot VM with systemd service & cost guards
  status                 Show VM status, runner/upload state, disk usage, and survey status
  logs                   Tail the runner service log on the VM
  progress               Show where the progress page is, whether the VM runs, and save a copy of the page
  export                 Run bright_stars.py (when complete) + share_gaia.sh and copy locally
  upload-gcs <gs://...>  Verify same-region bucket and upload results with retries
  stop                   Stop the VM (keeps the data disk)
  start                  Start a stopped/preempted VM (resumes if not halted; stays up if halted)
  auto-restart on        Start the VM again by itself whenever Google takes it back, until its hard deadline
  auto-restart off       Leave it stopped again after a preemption
  auto-restart status    Show whether it is on, and what it would do now
  resume                 Clear halt/failure markers on a running VM and restart the runner
  delete                 Delete the VM (add --delete-disk to also remove the data disk)
  render-runner <FILE>   Write the generated gaia-survey-runner.sh locally (for inspection/tests)
  render-startup <FILE>  Write the generated VM startup-script locally (for inspection/tests)

Options:
  --name NAME            VM name (default: gaia-dr4-runner)
  --disk-name NAME       Data disk name (default: <name>-data)
  --zone ZONE            GCP zone (default: europe-north1-a; near ESA, low Spot rate)
  --machine TYPE         Machine type (default: e2-highcpu-16; e.g. c3-highcpu-22 with pd-balanced). A g2 machine,
                         e.g. g2-standard-8 with pd-balanced, gets the NVIDIA driver and searches on its GPU
  --on-demand            With `create`, a machine at the full price that Google does not take back (default: Spot)
  --disk-gb N            Data disk size in GiB (default: 800; use 60 for 1% test only)
  --disk-type TYPE       pd-standard, pd-balanced, or hyperdisk-balanced (default: pd-standard)
  --mode MODE            test | full | changes (default: test)
  --share S              Share slice for parallel VMs, e.g. 1/2 or 1-3/4 (only for --mode full)
  --threads N            Override processor threads passed to survey/changes
  --downloads N          Override concurrent downloads passed to survey/changes
  --hours H              Soft run cap passed to survey/changes (triggers exit 3, sync, poweroff)
  --max-hours H          Hard non-resetting VM deadline via --termination-time
                         (defaults: 4 test, 192 full [8d], 12 changes; 0 disables)
  --extend-hours H       With `start`, push --termination-time to now + H hours before booting
  --gcs-bucket gs://...  Same-region GCS destination for periodic backups and final sync
  --sync-hours H         Periodic GCS backup interval in hours when --gcs-bucket is set (default: 3; 0 disables)
  --progress             With `create`, keep a private progress page that also works while the VM is off
  --allow-cross-region   Allow GCS bucket in a different region than the VM (incurs egress fees)
  --repo URL             Git repository URL (default: https://github.com/pie-tras/astro-research.git)
  --ref REF              Git branch, tag, or commit SHA to check out (default: main)
  --update-repo          On an existing run disk, allow switching repo commit to --ref
  --project ID           GCP project ID (default: gcloud active project)
  --no-stop-on-done      Leave VM running on terminal exit or setup error instead of powering off
  --out DIR              Local directory for `export` and `progress` (default: data)
  --delete-disk          With `delete`, also delete the persistent data disk
  --force                With `delete --delete-disk`, bypass verified upload/export check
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

POSITIONAL_ARG=""
if [[ ("$CMD" == "upload-gcs" || "$CMD" == "render-runner" || "$CMD" == "render-startup" || "$CMD" == "auto-restart") && $# -ge 1 && "${1:-}" != --* ]]; then
    POSITIONAL_ARG="$1"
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
        --max-hours) MAX_HOURS="$2"; shift 2 ;;
        --extend-hours) EXTEND_HOURS="$2"; shift 2 ;;
        --gcs-bucket) GCS_BUCKET="$2"; shift 2 ;;
        --sync-hours) SYNC_HOURS="$2"; shift 2 ;;
        --allow-cross-region) ALLOW_CROSS_REGION=1; shift ;;
        --repo) REPO_URL="$2"; shift 2 ;;
        --ref) REPO_REF="$2"; shift 2 ;;
        --update-repo) UPDATE_REPO=1; shift ;;
        --project) PROJECT="$2"; shift 2 ;;
        --progress) PROGRESS=1; shift ;;
        --on-demand) ON_DEMAND=1; shift ;;
        --no-stop-on-done) STOP_ON_DONE=0; shift ;;
        --out) OUT_DIR="$2"; shift 2 ;;
        --delete-disk) DELETE_DISK=1; shift ;;
        --force) FORCE=1; shift ;;
        --dry-run) DRY_RUN=1; shift ;;
        --gpu)
            echo "There is no --gpu option: the machine decides. For a GPU, use --machine g2-standard-8 --disk-type pd-balanced." >&2
            exit 2
            ;;
        -h|--help) usage; exit 0 ;;
        *) echo "Unknown option: $1" >&2; usage >&2; exit 2 ;;
    esac
done

case "$MODE" in
    test|full|changes) ;;
    *) echo "Invalid --mode '$MODE' (expected test, full, or changes)" >&2; exit 2 ;;
esac

if [[ -n "$SHARE" && "$MODE" != "full" ]]; then
    echo "--share is only valid with --mode full (got --mode $MODE)." >&2
    exit 2
fi

# Only g2 machines (NVIDIA L4) are set up for the GPU search. Every other machine searches on its processors.
USE_GPU=0
if [[ "$MACHINE" == g2-* ]]; then
    USE_GPU=1
fi
if [[ "$USE_GPU" -eq 1 && "$MODE" == "changes" ]]; then
    echo "--mode changes does not use a GPU. Choose a machine without one." >&2
    exit 2
fi

if [[ "$PROGRESS" -eq 1 && "$MODE" == "changes" ]]; then
    echo "--progress is only available with --mode test or full." >&2
    exit 2
fi

if ! [[ "$SYNC_HOURS" =~ ^[0-9]+$ ]]; then
    echo "Invalid --sync-hours '$SYNC_HOURS' (expected a non-negative integer)." >&2
    exit 2
fi

if [[ -z "$MAX_HOURS" ]]; then
    case "$MODE" in
        test) MAX_HOURS="4" ;;
        full) MAX_HOURS="192" ;;
        changes) MAX_HOURS="12" ;;
    esac
fi

if [[ -z "$DISK_NAME" ]]; then
    DISK_NAME="${VM_NAME}-data"
fi

GCLOUD_BASE=(gcloud)
if [[ -n "$PROJECT" ]]; then
    GCLOUD_BASE+=(--project "$PROJECT")
fi

STATE_DIR="${GAIA_STATE_DIR:-${XDG_CACHE_HOME:-$HOME/.cache}/astro-research-gcp}"

receipt_file() {
    local proj_key="${PROJECT:-default}"
    printf '%s/%s_%s_%s.safe' "$STATE_DIR" "$proj_key" "$ZONE" "$DISK_NAME"
}

record_safe_receipt() {
    local reason="$1"
    local rf
    rf="$(receipt_file)"
    mkdir -p "$STATE_DIR"
    printf 'REASON=%s\nRECORDED_AT_UTC=%s\nDISK=%s\nZONE=%s\n' \
        "$reason" "$(date -u +%Y-%m-%dT%H:%M:%SZ)" "$DISK_NAME" "$ZONE" >"$rf"
}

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

compute_deadline_utc() {
    local hours="$1"
    if command -v python3 >/dev/null 2>&1; then
        python3 - "$hours" <<'PY'
import datetime, math, sys
h = float(sys.argv[1])
if not math.isfinite(h) or h <= 0:
    sys.exit(2)
dt = datetime.datetime.now(datetime.timezone.utc) + datetime.timedelta(hours=h)
print(dt.strftime("%Y-%m-%dT%H:%M:%SZ"))
PY
    elif [[ "$hours" =~ ^[0-9]+$ ]] && [[ "$hours" -gt 0 ]]; then
        if date -u -d "+${hours} hours" +%Y-%m-%dT%H:%M:%SZ >/dev/null 2>&1; then
            date -u -d "+${hours} hours" +%Y-%m-%dT%H:%M:%SZ
        else
            date -u -v+"${hours}H" +%Y-%m-%dT%H:%M:%SZ
        fi
    else
        echo "Invalid positive hour duration: '$hours'" >&2
        return 2
    fi
}

BOOT_DISK_TYPE="pd-balanced"

validate_machine_and_disk() {
    case "$MACHINE" in
        c3-*|c3d-*|g2-*|h3-*)
            if [[ "$DISK_TYPE" == "pd-standard" ]]; then
                echo "Machine type '$MACHINE' does not support --disk-type pd-standard. Use --disk-type pd-balanced (or hyperdisk-balanced)." >&2
                exit 2
            fi
            BOOT_DISK_TYPE="pd-balanced"
            ;;
        c4-*|c4d-*|n4-*|n4d-*)
            if [[ "$DISK_TYPE" != "hyperdisk-balanced" ]]; then
                echo "Machine type '$MACHINE' requires --disk-type hyperdisk-balanced (got '$DISK_TYPE')." >&2
                exit 2
            fi
            BOOT_DISK_TYPE="hyperdisk-balanced"
            ;;
        *)
            BOOT_DISK_TYPE="pd-balanced"
            ;;
    esac
}

validate_gcs_bucket_region() {
    local uri="$1"
    if [[ "$uri" != gs://* ]]; then
        echo "Invalid GCS URI '$uri' (expected gs://BUCKET or gs://BUCKET/PREFIX)." >&2
        exit 2
    fi
    local rest="${uri#gs://}"
    local bucket="${rest%%/*}"
    if [[ -z "$bucket" ]]; then
        echo "Invalid GCS URI '$uri' (missing bucket name)." >&2
        exit 2
    fi
    local vm_region="${ZONE%-*}"
    if [[ "$ALLOW_CROSS_REGION" -eq 1 ]]; then
        echo "WARNING: --allow-cross-region set; skipping same-region check for gs://$bucket (VM region: $vm_region)." >&2
        return 0
    fi
    if [[ "$DRY_RUN" -eq 1 ]]; then
        echo "[dry-run] Verify gs://$bucket location matches VM region '$vm_region' (pass --allow-cross-region to bypass)"
        return 0
    fi
    local bucket_loc
    bucket_loc="$("${GCLOUD_BASE[@]}" storage buckets describe "gs://${bucket}" --format="value(location)" 2>/dev/null || true)"
    if [[ -z "$bucket_loc" ]]; then
        echo "Could not read location of GCS bucket 'gs://$bucket'. Check that the bucket exists and you have permission, or pass --allow-cross-region." >&2
        exit 1
    fi
    local vm_lc bucket_lc
    vm_lc="$(printf '%s' "$vm_region" | tr '[:upper:]' '[:lower:]')"
    bucket_lc="$(printf '%s' "$bucket_loc" | tr '[:upper:]' '[:lower:]')"
    if [[ "$bucket_lc" != "$vm_lc" ]]; then
        echo "Refusing cross-region GCS bucket 'gs://$bucket' (location: $bucket_loc) from VM region '$vm_region'." >&2
        echo "Cross-region or multi-region uploads incur egress charges on a ~630 GB store." >&2
        echo "Create a single-region bucket in '$vm_region', or pass --allow-cross-region to override." >&2
        exit 1
    fi
}

# Bucket names are visible to everyone, so this one holds a hash and not the project's name.
PROGRESS_BUCKET=""
PROGRESS_PROJECT=""
find_progress_bucket() {
    if [[ "$DRY_RUN" -eq 1 ]]; then
        PROGRESS_PROJECT="${PROJECT:-ACTIVE-PROJECT}"
    else
        PROGRESS_PROJECT="${PROJECT:-$(gcloud config get-value project 2>/dev/null || true)}"
    fi
    if [[ -z "$PROGRESS_PROJECT" || "$PROGRESS_PROJECT" == "(unset)" ]]; then
        echo "No active Google Cloud project. Pass --project, or run 'gcloud config set project ID'." >&2
        exit 1
    fi
    PROGRESS_BUCKET="gaia-progress-$(printf '%s' "$PROGRESS_PROJECT" | git hash-object --stdin | cut -c1-16)"
}

progress_url() {
    printf 'https://storage.cloud.google.com/%s/%s.html' "$PROGRESS_BUCKET" "$VM_NAME"
}

# A bucket that can never be made public. Only this project, the signed-in account and the VM get in.
setup_progress_bucket() {
    local gs account number
    find_progress_bucket
    gs="gs://$PROGRESS_BUCKET"
    if [[ "$DRY_RUN" -eq 0 ]] && "${GCLOUD_BASE[@]}" storage buckets describe "$gs" >/dev/null 2>&1; then
        run_cmd "${GCLOUD_BASE[@]}" storage buckets update "$gs" --public-access-prevention
    else
        run_cmd "${GCLOUD_BASE[@]}" storage buckets create "$gs" --location="${ZONE%-*}" \
            --uniform-bucket-level-access --public-access-prevention --soft-delete-duration=0
    fi
    if [[ "$DRY_RUN" -eq 1 ]]; then
        account="YOU"
        number="PROJECT-NUMBER"
    else
        account="$(gcloud config get-value account 2>/dev/null)"
        number="$("${GCLOUD_BASE[@]}" projects describe "$PROGRESS_PROJECT" --format="value(projectNumber)")"
    fi
    # The VM runs as the project's default Compute Engine account.
    run_cmd "${GCLOUD_BASE[@]}" storage buckets add-iam-policy-binding "$gs" --format=none \
        --member="serviceAccount:${number}-compute@developer.gserviceaccount.com" --role=roles/storage.objectUser
    if [[ -n "$account" && "$account" != *.gserviceaccount.com ]]; then
        run_cmd "${GCLOUD_BASE[@]}" storage buckets add-iam-policy-binding "$gs" --format=none \
            --member="user:${account}" --role=roles/storage.objectViewer
    fi
}

# Automatic restart: Cloud Scheduler runs the workflow in gcp_auto_restart.yaml every 5 minutes. Both run in Google
# Cloud, in a region that has Cloud Scheduler (europe-north1 does not); the VM can be in any zone.
AUTO_RESTART_REGION="europe-west1"
AUTO_RESTART_WORKFLOW="gaia-auto-restart"
AUTO_RESTART_ROLE="gaiaAutoRestart"

retry_cmd() {
    local attempt
    if [[ "$DRY_RUN" -eq 1 ]]; then
        run_cmd "$@"
        return
    fi
    for attempt in 1 2 3 4 5 6; do
        if "$@"; then
            return 0
        fi
        if [[ "$attempt" -lt 6 ]]; then
            echo "Google Cloud may need a moment for new accounts and services; trying again ($attempt/5) ..." >&2
            sleep "${GAIA_CLOUD_RETRY_SLEEP:-20}"
        fi
    done
    return 1
}

# Say what the workflow would do now, without starting anything. Fails if the workflow does.
auto_restart_check() {
    local out
    out="$("${GCLOUD_BASE[@]}" workflows run "$AUTO_RESTART_WORKFLOW" --location="$AUTO_RESTART_REGION" \
        --data="{\"vm\":\"$VM_NAME\",\"zone\":\"$ZONE\",\"check\":true}" --format='value[separator="|"](state,result)')" || return 1
    if [[ "$out" != "SUCCEEDED|"* ]]; then
        echo "The check did not succeed: $out" >&2
        return 1
    fi
    out="${out#*|}"
    out="${out#\"}"
    printf 'Check: %s\n' "${out%\"}"
}

auto_restart_job_exists() {
    "${GCLOUD_BASE[@]}" scheduler jobs describe "${VM_NAME}-auto-restart" --location="$AUTO_RESTART_REGION" \
        --quiet >/dev/null 2>&1 </dev/null
}

auto_restart_on() {
    local project number account verb
    if [[ "$DRY_RUN" -eq 1 ]]; then
        project="${PROJECT:-ACTIVE-PROJECT}"
        number="PROJECT-NUMBER"
    else
        project="${PROJECT:-$(gcloud config get-value project 2>/dev/null || true)}"
        if [[ -z "$project" || "$project" == "(unset)" ]]; then
            echo "No active Google Cloud project. Pass --project, or run 'gcloud config set project ID'." >&2
            exit 1
        fi
        number="$("${GCLOUD_BASE[@]}" projects describe "$project" --format="value(projectNumber)")"
    fi
    account="gaia-auto-restart@${project}.iam.gserviceaccount.com"

    run_cmd "${GCLOUD_BASE[@]}" services enable compute.googleapis.com iam.googleapis.com \
        workflows.googleapis.com workflowexecutions.googleapis.com cloudscheduler.googleapis.com

    # An account of its own, which can look at machines and start them. It cannot create or change one, so it cannot
    # move the hard deadline.
    if [[ "$DRY_RUN" -eq 1 ]] || ! "${GCLOUD_BASE[@]}" iam service-accounts describe "$account" >/dev/null 2>&1; then
        retry_cmd "${GCLOUD_BASE[@]}" iam service-accounts create gaia-auto-restart --display-name="Gaia automatic restart"
    fi
    verb=create
    if [[ "$DRY_RUN" -eq 0 ]] && "${GCLOUD_BASE[@]}" iam roles describe "$AUTO_RESTART_ROLE" --project="$project" >/dev/null 2>&1; then
        verb=update
    fi
    run_cmd "${GCLOUD_BASE[@]}" iam roles "$verb" "$AUTO_RESTART_ROLE" --project="$project" --quiet --format=none \
        --title="Gaia automatic restart" \
        --permissions=compute.instances.get,compute.instances.start,compute.zoneOperations.list
    retry_cmd "${GCLOUD_BASE[@]}" projects add-iam-policy-binding "$project" --condition=None --format=none \
        --member="serviceAccount:$account" --role="projects/$project/roles/$AUTO_RESTART_ROLE"
    retry_cmd "${GCLOUD_BASE[@]}" projects add-iam-policy-binding "$project" --condition=None --format=none \
        --member="serviceAccount:$account" --role=roles/workflows.invoker
    # Google can ask for this before it starts a machine that itself runs as an account.
    retry_cmd "${GCLOUD_BASE[@]}" iam service-accounts add-iam-policy-binding \
        "${number}-compute@developer.gserviceaccount.com" --condition=None --format=none \
        --member="serviceAccount:$account" --role=roles/iam.serviceAccountUser

    retry_cmd "${GCLOUD_BASE[@]}" workflows deploy "$AUTO_RESTART_WORKFLOW" --location="$AUTO_RESTART_REGION" \
        --source="$SCRIPT_DIR/gcp_auto_restart.yaml" --service-account="$account" --format=none
    # Before the schedule, so that nothing runs unless the workflow can read the VM and its history.
    if [[ "$DRY_RUN" -eq 0 ]] && ! retry_cmd auto_restart_check; then
        echo "Automatic restart is NOT on: its check failed (see above). Running this command again is safe." >&2
        exit 1
    fi

    verb=create
    if [[ "$DRY_RUN" -eq 0 ]] && auto_restart_job_exists; then
        verb=update
    fi
    retry_cmd "${GCLOUD_BASE[@]}" scheduler jobs "$verb" http "${VM_NAME}-auto-restart" --location="$AUTO_RESTART_REGION" \
        --schedule="*/5 * * * *" --time-zone=Etc/UTC --format=none \
        --uri="https://workflowexecutions.googleapis.com/v1/projects/$project/locations/$AUTO_RESTART_REGION/workflows/$AUTO_RESTART_WORKFLOW/executions" \
        --message-body="{\"argument\":\"{\\\"vm\\\":\\\"$VM_NAME\\\",\\\"zone\\\":\\\"$ZONE\\\"}\"}" \
        --oauth-service-account-email="$account"
    echo "Automatic restart is on for '$VM_NAME' ($ZONE). It looks every 5 minutes, also while your computer is off."
    echo "Turn it off with: scripts/gcp_gaia_run.sh auto-restart off --name $VM_NAME --zone $ZONE"
}

auto_restart_off() {
    if [[ "$DRY_RUN" -eq 0 ]] && ! auto_restart_job_exists; then
        echo "Automatic restart is not on for '$VM_NAME'."
        return 0
    fi
    run_cmd "${GCLOUD_BASE[@]}" scheduler jobs delete "${VM_NAME}-auto-restart" --location="$AUTO_RESTART_REGION" --quiet
    echo "Automatic restart is off for '$VM_NAME'. A running VM keeps running."
}

auto_restart_status() {
    if [[ "$DRY_RUN" -eq 0 ]] && ! auto_restart_job_exists; then
        echo "Automatic restart: off for '$VM_NAME'"
        return 0
    fi
    echo "Automatic restart: on for '$VM_NAME'"
    # An empty error code means that the last look was started without a problem.
    run_cmd "${GCLOUD_BASE[@]}" scheduler jobs describe "${VM_NAME}-auto-restart" --location="$AUTO_RESTART_REGION" \
        --format="table[box](state,lastAttemptTime:label=LAST_LOOK,status.code:label=ERROR_CODE)"
    echo "Last looks, at all machines with automatic restart:"
    run_cmd "${GCLOUD_BASE[@]}" workflows executions list "$AUTO_RESTART_WORKFLOW" --location="$AUTO_RESTART_REGION" --limit=5 \
        --format="table(startTime,state)"
    if [[ "$DRY_RUN" -eq 0 ]]; then
        auto_restart_check
    fi
}

write_runner_script() {
    local out_file="$1"
    {
        cat <<'HEADER_EOF'
#!/usr/bin/env bash
set -euo pipefail
HEADER_EOF
        printf 'MODE=%q\n' "$MODE"
        printf 'SHARE=%q\n' "$SHARE"
        printf 'THREADS=%q\n' "$THREADS"
        printf 'DOWNLOADS=%q\n' "$DOWNLOADS"
        printf 'HOURS=%q\n' "$HOURS"
        printf 'GCS_BUCKET=%q\n' "$GCS_BUCKET"
        printf 'STOP_ON_DONE=%q\n' "$STOP_ON_DONE"
        printf 'USE_GPU=%q\n' "$USE_GPU"
        cat <<'RUNNER_BODY_EOF'

MOUNT_DIR="${GAIA_MOUNT_DIR:-/mnt/gaia}"
REPO_DIR="${GAIA_REPO_DIR:-$MOUNT_DIR/astro-research}"
RUN_DIR="$MOUNT_DIR/run"
CHANGES_DIR="$MOUNT_DIR/changes"
STATE_FILE="$MOUNT_DIR/.runner-state"
HALT_FILE="$MOUNT_DIR/.runner-halt"
FAIL_FILE="$MOUNT_DIR/.runner-failures"
LOCK_FILE="$MOUNT_DIR/.gcs-sync.lock"
RETRY_SLEEP="${GAIA_RETRY_SLEEP:-15}"
MAX_RETRIES="${GAIA_MAX_RETRIES:-5}"
PROGRESS_CMD="${GAIA_PROGRESS_CMD:-/usr/local/bin/gaia-progress}"

# Keep existing PATH entries ahead so stubs or system tools work, while ensuring
# built release binaries and cargo are always reachable on the VM.
export PATH="$PATH:$REPO_DIR/target/release:/root/.cargo/bin"

now_utc() {
    date -u +%Y-%m-%dT%H:%M:%SZ
}

set_state_kv() {
    local k="$1" v="$2" tmp
    mkdir -p "$MOUNT_DIR"
    tmp="${STATE_FILE}.tmp.$$"
    if [[ -f "$STATE_FILE" ]]; then
        grep -v "^${k}=" "$STATE_FILE" >"$tmp" 2>/dev/null || true
    else
        : >"$tmp"
    fi
    printf '%s=%s\n' "$k" "$v" >>"$tmp"
    mv -f "$tmp" "$STATE_FILE"
}

# Bring the progress page up to date, if there is one. Must never hold up or fail the run.
report_progress() {
    if [[ -x "$PROGRESS_CMD" ]]; then
        timeout 20 "$PROGRESS_CMD" || true
    fi
}

write_halt_marker() {
    local reason="$1"
    local code="$2"
    mkdir -p "$MOUNT_DIR"
    printf 'STATE=%s\nEXIT_CODE=%s\nHALTED_AT_UTC=%s\n' "$reason" "$code" "$(now_utc)" >"$HALT_FILE"
}

active_commit() {
    if [[ -d "$REPO_DIR/.git" ]]; then
        git -c safe.directory="$REPO_DIR" -C "$REPO_DIR" rev-parse --short HEAD 2>/dev/null || echo "unknown"
    else
        echo "unknown"
    fi
}

pick_python() {
    if [[ -x "$REPO_DIR/.venv/bin/python" ]]; then
        printf '%s\n' "$REPO_DIR/.venv/bin/python"
    else
        printf 'python3\n'
    fi
}

has_bright_tables() {
    local d="$RUN_DIR/store/bright/gaia_dr4"
    [[ -d "$d" ]] && find "$d" -maxdepth 1 -name '[!._]*.parquet' -print -quit 2>/dev/null | grep -q .
}

run_bright_stars() {
    local py
    if [[ -n "$SHARE" || -f "$RUN_DIR/share.txt" ]]; then
        echo "Partial share detected; skipping bright_stars.py until shares are merged with './survey combine'."
        set_state_kv BRIGHT_STARS_STATUS "skipped_share"
        return 0
    fi
    if [[ ! -f "$REPO_DIR/python/bright_stars.py" ]]; then
        echo "python/bright_stars.py not found in $REPO_DIR; skipping bright-star pass."
        set_state_kv BRIGHT_STARS_STATUS "skipped_missing_script"
        return 0
    fi
    if ! has_bright_tables; then
        echo "No store/bright/gaia_dr4 parquet tables found; skipping bright-star pass."
        set_state_kv BRIGHT_STARS_STATUS "skipped_no_bright_tables"
        return 0
    fi
    py="$(pick_python)"
    echo "Running python/bright_stars.py over $RUN_DIR ..."
    if "$py" "$REPO_DIR/python/bright_stars.py" "$RUN_DIR" -o "$RUN_DIR/bright-stars.csv"; then
        set_state_kv BRIGHT_STARS_STATUS "ok"
        return 0
    else
        echo "WARNING: python/bright_stars.py failed." >&2
        set_state_kv BRIGHT_STARS_STATUS "failed"
        return 1
    fi
}

sync_to_gcs() {
    local target="${1:-$GCS_BUCKET}"
    if [[ -z "$target" ]]; then
        set_state_kv UPLOAD_STATUS "skipped"
        return 0
    fi
    target="${target%/}"
    mkdir -p "$MOUNT_DIR"

    local lock_fd=9
    if command -v flock >/dev/null 2>&1; then
        eval "exec ${lock_fd}>\"\$LOCK_FILE\""
        flock "$lock_fd"
    fi

    local attempt=1
    local ok=0
    while [[ "$attempt" -le 3 ]]; do
        echo "GCS upload attempt ${attempt}/3 -> ${target} ..."
        local step_ok=1
        if [[ "$MODE" == "changes" ]]; then
            if [[ -d "$CHANGES_DIR" ]]; then
                gcloud storage rsync -r "$CHANGES_DIR" "${target}/changes" || step_ok=0
            else
                echo "No $CHANGES_DIR directory yet to upload."
                step_ok=0
            fi
        else
            if [[ -d "$RUN_DIR" ]]; then
                gcloud storage rsync -r "$RUN_DIR" "${target}/run" || step_ok=0
            else
                echo "No $RUN_DIR directory yet to upload."
                step_ok=0
            fi
            if [[ "$step_ok" -eq 1 ]]; then
                local f
                for f in "$MOUNT_DIR"/run-*.tar; do
                    if [[ -f "$f" ]]; then
                        gcloud storage cp "$f" "${target}/" || { step_ok=0; break; }
                    fi
                done
            fi
            if [[ "$step_ok" -eq 1 && -f "$RUN_DIR/bright-stars.csv" ]]; then
                gcloud storage cp "$RUN_DIR/bright-stars.csv" "${target}/bright-stars.csv" || step_ok=0
            fi
        fi

        if [[ "$step_ok" -eq 1 ]]; then
            ok=1
            break
        fi
        echo "WARNING: GCS upload attempt ${attempt}/3 failed." >&2
        if [[ "$attempt" -lt 3 && "$RETRY_SLEEP" -gt 0 ]]; then
            sleep "$RETRY_SLEEP"
        fi
        attempt=$((attempt + 1))
    done

    if command -v flock >/dev/null 2>&1; then
        flock -u "$lock_fd" 2>/dev/null || true
    fi

    set_state_kv UPLOAD_TARGET "$target"
    set_state_kv UPLOAD_AT_UTC "$(now_utc)"
    if [[ "$ok" -eq 1 ]]; then
        set_state_kv UPLOAD_STATUS "ok"
        echo "GCS upload verified -> ${target}"
        return 0
    else
        set_state_kv UPLOAD_STATUS "failed"
        echo "ERROR: GCS upload failed after 3 attempts -> ${target}" >&2
        return 1
    fi
}

# Periodic or manual sync-only mode (does not run survey, touch halt marker, or power off).
if [[ "${1:-}" == "--sync-only" ]]; then
    sync_target="${2:-$GCS_BUCKET}"
    if [[ -z "$sync_target" ]]; then
        echo "No GCS bucket configured for --sync-only." >&2
        exit 0
    fi
    if [[ "$MODE" == "changes" && ! -d "$CHANGES_DIR" ]] || [[ "$MODE" != "changes" && ! -d "$RUN_DIR" ]]; then
        echo "Data folder does not exist yet; skipping periodic sync."
        exit 0
    fi
    sync_to_gcs "$sync_target"
    exit $?
fi

# Point 3: If a previous run reached a terminal state, stay idle without powering off
# so `start` lets the operator run `status`, `export`, `upload-gcs`, or `resume`.
if [[ -f "$HALT_FILE" ]]; then
    echo "Halt marker present ($HALT_FILE); leaving VM running without starting survey or powering off."
    cat "$HALT_FILE"
    if [[ -f "$STATE_FILE" ]]; then
        echo "--- runner state ---"
        cat "$STATE_FILE"
    fi
    echo "Run 'scripts/gcp_gaia_run.sh resume' to clear the halt marker and restart the runner."
    exit 0
fi

COMMIT="$(active_commit)"
set_state_kv MODE "$MODE"
set_state_kv COMMIT "$COMMIT"
set_state_kv STATE "running"
set_state_kv UPDATED_AT_UTC "$(now_utc)"
report_progress &
echo "Starting Gaia runner (mode=$MODE, commit=$COMMIT, mount=$MOUNT_DIR) at $(now_utc)"

# `on` makes survey stop if it finds no GPU, instead of searching slowly on a few processors at a GPU's price.
GPU=off
if [[ "$USE_GPU" -eq 1 ]]; then
    GPU=on
    # As root, this also creates the /dev/nvidia* files that Vulkan needs after a boot.
    nvidia-smi -L || echo "WARNING: nvidia-smi failed." >&2
fi

RUN_CMD=()
case "$MODE" in
    test)
        RUN_CMD=(survey test --dir "$RUN_DIR" --yes --plain --gpu "$GPU")
        ;;
    full)
        RUN_CMD=(survey full --dir "$RUN_DIR" --yes --plain --gpu "$GPU")
        if [[ -n "$SHARE" ]]; then
            RUN_CMD+=(--share "$SHARE")
        fi
        ;;
    changes)
        RUN_CMD=(changes run "$CHANGES_DIR")
        ;;
esac
if [[ -n "$THREADS" ]]; then
    RUN_CMD+=(--threads "$THREADS")
fi
if [[ -n "$DOWNLOADS" ]]; then
    RUN_CMD+=(--downloads "$DOWNLOADS")
fi
if [[ -n "$HOURS" ]]; then
    RUN_CMD+=(--hours "$HOURS")
fi

INTERRUPTED=0
CHILD_PID=""
on_signal() {
    INTERRUPTED=1
    if [[ -n "$CHILD_PID" ]] && kill -0 "$CHILD_PID" 2>/dev/null; then
        kill -INT "$CHILD_PID" 2>/dev/null || true
    fi
    # Google gives a Spot VM about 30 seconds, and the current file may take longer. So report now.
    set_state_kv STATE "stopping"
    report_progress &
}
trap on_signal INT TERM

if [[ -d "$REPO_DIR" ]]; then
    cd "$REPO_DIR"
fi

set +e
if env --default-signal=INT true 2>/dev/null; then
    env --default-signal=INT "${RUN_CMD[@]}" &
else
    "${RUN_CMD[@]}" &
fi
CHILD_PID=$!
wait "$CHILD_PID"
rc=$?
while kill -0 "$CHILD_PID" 2>/dev/null; do
    wait "$CHILD_PID"
    rc=$?
done
CHILD_PID=""
set -e

echo "Runner exited with code $rc (interrupted=$INTERRUPTED) at $(now_utc)"
set_state_kv EXIT_CODE "$rc"
set_state_kv UPDATED_AT_UTC "$(now_utc)"

# Spot preemption or `systemctl stop`: leave run resumable on next boot (no halt, no poweroff).
if [[ "$INTERRUPTED" -eq 1 || "$rc" -eq 130 || "$rc" -eq 143 ]]; then
    set_state_kv STATE "interrupted"
    report_progress
    echo "Interrupted by signal; leaving run resumable on next boot."
    exit 0
fi

# Terminal exit codes from survey/changes:
#   0 = finished, 3 = stopped early (--hours or low disk), 4 = finished with failures, 5 = unusual results.
case "$rc" in
    0|3|4|5)
        rm -f "$FAIL_FILE"
        set_state_kv FAILURES "0"
        case "$rc" in
            0) state_label="completed" ;;
            3) state_label="stopped_early" ;;
            4) state_label="completed_with_failures" ;;
            5) state_label="stopped_unusual" ;;
        esac
        set_state_kv STATE "$state_label"

        if [[ "$MODE" != "changes" ]]; then
            if [[ "$rc" -eq 0 ]]; then
                run_bright_stars || true
            else
                set_state_kv BRIGHT_STARS_STATUS "skipped_incomplete"
            fi
            if [[ -f "$RUN_DIR/run.toml" && -x "$REPO_DIR/scripts/share_gaia.sh" ]]; then
                if "$REPO_DIR/scripts/share_gaia.sh" "$RUN_DIR"; then
                    set_state_kv EXPORT_STATUS "ok"
                else
                    echo "WARNING: scripts/share_gaia.sh failed." >&2
                    set_state_kv EXPORT_STATUS "failed"
                fi
            else
                set_state_kv EXPORT_STATUS "skipped"
            fi
        else
            if [[ -f "$CHANGES_DIR/plan.tsv" ]]; then
                if changes list "$CHANGES_DIR" --check; then
                    set_state_kv EXPORT_STATUS "ok"
                else
                    echo "WARNING: changes list --check failed." >&2
                    set_state_kv EXPORT_STATUS "failed"
                fi
            else
                set_state_kv EXPORT_STATUS "skipped"
            fi
        fi

        if [[ -n "$GCS_BUCKET" ]]; then
            sync_to_gcs "$GCS_BUCKET" || true
        else
            set_state_kv UPLOAD_STATUS "skipped"
        fi

        write_halt_marker "$state_label" "$rc"
        set_state_kv UPDATED_AT_UTC "$(now_utc)"
        report_progress

        if [[ "$STOP_ON_DONE" -eq 1 ]]; then
            echo "Terminal state ($state_label, exit $rc); powering off VM to stop compute billing."
            systemctl poweroff
        fi
        exit 0
        ;;
    *)
        failures=0
        if [[ -f "$FAIL_FILE" ]]; then
            failures="$(cat "$FAIL_FILE" 2>/dev/null || echo 0)"
            [[ "$failures" =~ ^[0-9]+$ ]] || failures=0
        fi
        failures=$((failures + 1))
        printf '%s\n' "$failures" >"$FAIL_FILE"
        set_state_kv FAILURES "$failures"

        if [[ "$failures" -lt "$MAX_RETRIES" ]]; then
            set_state_kv STATE "retrying"
            echo "Failure $failures/$MAX_RETRIES (exit $rc); exiting non-zero so systemd retries after RestartSec."
            exit "$rc"
        fi

        set_state_kv STATE "failed_max_retries"
        echo "Reached $failures/$MAX_RETRIES consecutive failures (last exit $rc); halting to stop runaway billing." >&2
        if [[ -n "$GCS_BUCKET" ]]; then
            sync_to_gcs "$GCS_BUCKET" || true
        else
            set_state_kv UPLOAD_STATUS "skipped"
        fi
        write_halt_marker "failed_max_retries" "$rc"
        set_state_kv UPDATED_AT_UTC "$(now_utc)"
        report_progress
        if [[ "$STOP_ON_DONE" -eq 1 ]]; then
            echo "Powering off VM after max retries."
            systemctl poweroff
        fi
        exit 0
        ;;
esac
RUNNER_BODY_EOF
    } >"$out_file"
    chmod +x "$out_file"
}

# The part of the startup script that sets up the progress page. It carries its own copy of the reporter, because
# the repository on an existing data disk may be older than this script.
write_progress_setup() {
    cat <<'PROGRESS_SETUP_EOF'
# Progress page: a report every 5 minutes, at the lowest priority. Problems here must not stop the search.
touch "$MOUNT_DIR/.runner-state"
sed -i '/^STATE=/d' "$MOUNT_DIR/.runner-state"
echo "STATE=setup" >>"$MOUNT_DIR/.runner-state"
cat >/usr/local/lib/gaia-progress.py <<'GAIA_PROGRESS_EOF'
PROGRESS_SETUP_EOF
    cat "$SCRIPT_DIR/gcp_progress.py"
    printf 'GAIA_PROGRESS_EOF\ncat >/usr/local/bin/gaia-progress <<%s\n' "'WRAPPER_EOF'"
    printf '#!/usr/bin/env bash\nexec nice -n 19 ionice -c 3 python3 -I /usr/local/lib/gaia-progress.py --bucket %q --name %q --zone %q --mode %q\n' \
        "$PROGRESS_BUCKET" "$VM_NAME" "$ZONE" "$MODE"
    cat <<'PROGRESS_SETUP_EOF'
WRAPPER_EOF
chmod +x /usr/local/bin/gaia-progress
cat >/etc/systemd/system/gaia-progress.service <<'PROGSVC'
[Unit]
Description=Progress page of the Gaia DR4 runner
After=network-online.target
RequiresMountsFor=/mnt/gaia

[Service]
Type=oneshot
ExecStart=/usr/local/bin/gaia-progress
TimeoutStartSec=120
MemoryMax=400M
PROGSVC
cat >/etc/systemd/system/gaia-progress.timer <<'PROGTMR'
[Unit]
Description=Update the Gaia DR4 progress page every 5 minutes

[Timer]
OnActiveSec=10
OnBootSec=1min
OnUnitActiveSec=5min
AccuracySec=15s

[Install]
WantedBy=timers.target
PROGTMR
systemctl daemon-reload || true
systemctl enable --now gaia-progress.timer || true

PROGRESS_SETUP_EOF
}

write_startup_script() {
    local out_file="$1"
    local launch_id="${MODE}-$(date -u +%Y%m%dT%H%M%SZ)-$$"
    local tmp_runner
    tmp_runner="$(mktemp)"
    write_runner_script "$tmp_runner"

    {
        cat <<'STARTUP_HDR_EOF'
#!/usr/bin/env bash
set -eEuo pipefail
export HOME=/root
export DEBIAN_FRONTEND=noninteractive
STARTUP_HDR_EOF
        printf 'LAUNCH_ID=%q\n' "$launch_id"
        printf 'STOP_ON_DONE=%q\n' "$STOP_ON_DONE"
        printf 'REPO_URL=%q\n' "$REPO_URL"
        printf 'REPO_REF=%q\n' "$REPO_REF"
        printf 'UPDATE_REPO=%q\n' "$UPDATE_REPO"
        printf 'GCS_BUCKET=%q\n' "$GCS_BUCKET"
        printf 'SYNC_HOURS=%q\n' "$SYNC_HOURS"
        printf 'USE_GPU=%q\n' "$USE_GPU"
        cat <<'STARTUP_BODY_EOF'

LOG_FILE="/var/log/gaia-startup.log"
exec > >(tee -a "$LOG_FILE") 2>&1

MOUNT_DIR="/mnt/gaia"
DEV="/dev/disk/by-id/google-gaia-data"

on_setup_error() {
    local line="$1"
    local ts
    # When Google takes the machine back during setup, the step under way fails. That is no setup failure: without a
    # halt marker, the next boot goes through setup again.
    if [[ "$(systemctl is-system-running 2>/dev/null || true)" == "stopping" ]]; then
        echo "Setup was cut off at line $line because the machine is shutting down; the next boot does it again."
        exit 1
    fi
    ts="$(date -u +%Y-%m-%dT%H:%M:%SZ)"
    echo "ERROR: First-boot setup failed at line $line ($ts)." >&2
    if mountpoint -q "$MOUNT_DIR" 2>/dev/null; then
        printf 'STATE=setup_failed\nFAILED_LINE=%s\nUPDATED_AT_UTC=%s\n' "$line" "$ts" >"$MOUNT_DIR/.runner-state"
        printf 'STATE=setup_failed\nEXIT_CODE=1\nHALTED_AT_UTC=%s\n' "$ts" >"$MOUNT_DIR/.runner-halt"
    else
        mkdir -p /var/lib
        printf 'STATE=setup_failed\nFAILED_LINE=%s\nHALTED_AT_UTC=%s\n' "$line" "$ts" >/var/lib/gaia-setup-failed
    fi
    if [[ -x /usr/local/bin/gaia-progress ]]; then
        timeout 20 /usr/local/bin/gaia-progress || true
    fi
    if [[ "$STOP_ON_DONE" -eq 1 ]]; then
        echo "Powering off VM after setup failure to stop compute billing."
        systemctl poweroff || true
    fi
    exit 1
}
trap 'on_setup_error $LINENO' ERR

# If a prior boot of this exact VM failed before mounting /mnt/gaia, stay up on manual start for debugging.
if [[ -f /var/lib/gaia-setup-failed ]]; then
    echo "Previous setup failure recorded (/var/lib/gaia-setup-failed); leaving VM running for inspection."
    cat /var/lib/gaia-setup-failed
    exit 0
fi

# 1. Mount persistent data disk (idempotent: only formats if blank)
mkdir -p "$MOUNT_DIR"
if ! mountpoint -q "$MOUNT_DIR"; then
    if ! blkid "$DEV" >/dev/null 2>&1; then
        mkfs.ext4 -m 0 -E lazy_itable_init=0,lazy_journal_init=0,discard "$DEV"
    fi
    mount -o discard,defaults "$DEV" "$MOUNT_DIR"
    if ! grep -q "$DEV" /etc/fstab; then
        echo "$DEV $MOUNT_DIR ext4 discard,defaults,nofail 0 2" >> /etc/fstab
    fi
fi

# On subsequent boots of this SAME VM (start after preemption or completion):
# - If halted, stay quiet so the operator can inspect/export/upload.
# - If already provisioned for this launch ID, let systemd's enabled service resume cleanly.
PREV_LAUNCH=""
if [[ -f "$MOUNT_DIR/.runner-launch-id" ]]; then
    PREV_LAUNCH="$(cat "$MOUNT_DIR/.runner-launch-id" 2>/dev/null || true)"
fi
if [[ "$PREV_LAUNCH" == "$LAUNCH_ID" ]]; then
    if [[ -f "$MOUNT_DIR/.runner-halt" ]]; then
        echo "VM booted in halted state for launch $LAUNCH_ID; skipping startup work."
        exit 0
    fi
    if [[ -x /usr/local/bin/gaia-survey-runner.sh && -f /etc/systemd/system/gaia-survey.service ]]; then
        echo "VM already provisioned for launch $LAUNCH_ID; letting systemd manage gaia-survey.service."
        # Does nothing, unless an earlier setup was cut off just before its last lines.
        systemctl daemon-reload
        if [[ -f /etc/systemd/system/gaia-sync.timer ]]; then
            systemctl enable --now gaia-sync.timer
        fi
        systemctl enable --now gaia-survey.service
        exit 0
    fi
else
    # Fresh create (e.g. moving from --mode test -> --mode full on the same data disk).
    rm -f "$MOUNT_DIR/.runner-halt" "$MOUNT_DIR/.runner-failures"
    printf '%s\n' "$LAUNCH_ID" >"$MOUNT_DIR/.runner-launch-id"
fi

STARTUP_BODY_EOF
        if [[ "$PROGRESS" -eq 1 ]]; then
            write_progress_setup
        fi
        cat <<'STARTUP_BODY_EOF'
APT_DIR="/etc/apt"

# One failed step ends the setup and switches the machine off for good. So every step that needs the network, or a lock
# that Ubuntu's own updates hold right after boot, is tried for about 10 minutes.
retry() {
    local attempt
    for attempt in $(seq 20); do
        if "$@"; then
            return 0
        fi
        echo "Attempt $attempt of 20 failed: $*" >&2
        if [[ "$attempt" -lt 20 ]]; then
            sleep 30
        fi
    done
    return 1
}
# DPkg::Lock::Timeout covers only the lock for installing. `update` takes another one, and fails at once if it is held.
install_packages() {
    dpkg --configure -a &&
        apt-get -o DPkg::Lock::Timeout=600 update -qq &&
        apt-get -o DPkg::Lock::Timeout=600 install -y -qq "$@"
}
# Google's images take packages from a mirror in their own region, REGION.gce.archive.ubuntu.com. If that is down, use
# Ubuntu's main servers, which have the same packages with the same signatures.
install_packages_from_anywhere() {
    if install_packages "$@"; then
        return 0
    fi
    echo "Switching to Ubuntu's main package servers." >&2
    grep -rlE '[a-z0-9.-]+[.]gce[.]archive[.]ubuntu[.]com' "$APT_DIR" |
        xargs -r -d '\n' sed -i -E 's/[a-z0-9.-]+[.]gce[.]archive[.]ubuntu[.]com/archive.ubuntu.com/g' || true
    install_packages "$@"
}
install_rust() {
    curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs | sh -s -- -y --profile minimal
}
clone_repo() {
    # Under another name until it is complete, in case Google takes the machine back halfway.
    rm -rf "$REPO_DIR.new" && git clone "$REPO_URL" "$REPO_DIR.new"
}

# 2. Install OS packages and Rust toolchain once
# `cargo --version` fails if an earlier setup was cut off in the middle, and dpkg may then have work left over.
if ! PATH="/root/.cargo/bin:$PATH" cargo --version >/dev/null 2>&1; then
    retry install_packages_from_anywhere \
        build-essential pkg-config libssl-dev git curl ca-certificates python3 python3-venv util-linux
    retry install_rust
fi
export PATH="/root/.cargo/bin:$PATH"

# The NVIDIA driver, with Ubuntu's ready-made modules for Google's kernel, and its Vulkan part, which the search uses.
# That part needs libegl1 even without a screen, but its package does not ask for it: Vulkan then finds no GPU.
setup_gpu() {
    local driver=580-server installed=/var/lib/gaia-gpu-installed rebooted=/var/lib/gaia-gpu-rebooted
    if [[ ! -f "$installed" ]]; then
        # Updates in the background could replace the driver under a running search.
        systemctl disable --now apt-daily.timer apt-daily-upgrade.timer unattended-upgrades.service || true
        retry install_packages_from_anywhere linux-image-gcp "linux-modules-nvidia-${driver}-gcp" \
            "nvidia-utils-${driver}" "libnvidia-gl-${driver}" nvidia-modprobe libvulkan1 libegl1 vulkan-tools || return 1
        touch "$installed"
    fi
    if modprobe nvidia && nvidia-smi -L; then
        # Only for the log. `survey` itself stops if Vulkan finds no GPU.
        vulkaninfo --summary 2>&1 | grep -E 'deviceName|ERROR' || true
        return 0
    fi
    # The modules are for the newest kernel, and the image may have started an older one.
    if [[ ! -f "$rebooted" ]]; then
        touch "$rebooted"
        echo "Restarting once, to start the kernel that the NVIDIA driver is made for. Setup then goes on by itself."
        systemctl reboot
        exit 0
    fi
    echo "The NVIDIA driver does not start: kernel $(uname -r), driver $driver." >&2
    return 1
}
if [[ "$USE_GPU" -eq 1 ]]; then
    setup_gpu
fi

# 3. Clone or inspect repo on persistent disk (supports branch, tag, or commit SHA)
REPO_DIR="$MOUNT_DIR/astro-research"
if [[ ! -d "$REPO_DIR/.git" ]]; then
    retry clone_repo
    rm -rf "$REPO_DIR"
    mv "$REPO_DIR.new" "$REPO_DIR"
    git -C "$REPO_DIR" fetch --quiet origin "$REPO_REF" 2>/dev/null || true
    git -C "$REPO_DIR" checkout "$REPO_REF"
else
    if [[ -f "$MOUNT_DIR/run/run.toml" && "$UPDATE_REPO" -eq 0 ]]; then
        CURRENT_COMMIT="$(git -C "$REPO_DIR" rev-parse HEAD)"
        echo "Existing run detected ($MOUNT_DIR/run/run.toml); keeping commit $CURRENT_COMMIT (pass --update-repo to switch to '$REPO_REF')."
        if git -C "$REPO_DIR" fetch --quiet --tags origin 2>/dev/null; then
            TARGET_COMMIT="$(git -C "$REPO_DIR" rev-parse --verify "${REPO_REF}^{commit}" 2>/dev/null || git -C "$REPO_DIR" rev-parse --verify "origin/${REPO_REF}^{commit}" 2>/dev/null || true)"
            if [[ -n "$TARGET_COMMIT" && "$TARGET_COMMIT" != "$CURRENT_COMMIT" ]]; then
                echo "WARNING: --ref '$REPO_REF' resolves to $TARGET_COMMIT, which differs from active run commit $CURRENT_COMMIT."
            fi
        fi
    else
        retry git -C "$REPO_DIR" fetch --quiet --tags origin
        git -C "$REPO_DIR" fetch --quiet origin "$REPO_REF" 2>/dev/null || true
        if ! git -C "$REPO_DIR" checkout "$REPO_REF" 2>/dev/null; then
            git -C "$REPO_DIR" checkout -B "$REPO_REF" "origin/$REPO_REF" 2>/dev/null || git -C "$REPO_DIR" checkout --detach "origin/$REPO_REF"
        elif git -C "$REPO_DIR" symbolic-ref -q HEAD >/dev/null 2>&1 && git -C "$REPO_DIR" rev-parse --verify "origin/$REPO_REF" >/dev/null 2>&1; then
            git -C "$REPO_DIR" merge --ff-only "origin/$REPO_REF" || true
        fi
    fi
fi
ACTIVE_COMMIT="$(git -C "$REPO_DIR" rev-parse --short HEAD)"
echo "Using astro-research commit: $ACTIVE_COMMIT ($(git -C "$REPO_DIR" rev-parse HEAD))"

# 4. Pre-install Python venv packages needed by bright_stars.py and share_gaia.sh
if [[ ! -x "$REPO_DIR/.venv/bin/python" ]] || ! "$REPO_DIR/.venv/bin/python" -c 'import numpy, pyarrow' 2>/dev/null; then
    python3 -m venv "$REPO_DIR/.venv"
    retry "$REPO_DIR/.venv/bin/python" -m pip install --quiet numpy pyarrow
fi

# 5. Build release binaries (reuses cached target/ on persistent disk across VM recreations)
retry cargo fetch --manifest-path "$REPO_DIR/Cargo.toml"
cargo build --release -p survey -p changes --manifest-path "$REPO_DIR/Cargo.toml"

# 6. Install runner wrapper + systemd service (+ optional periodic GCS sync timer)
cat >/usr/local/bin/gaia-survey-runner.sh <<'GAIA_RUNNER_EOF'
STARTUP_BODY_EOF
        cat "$tmp_runner"
        cat <<'STARTUP_TAIL_EOF'
GAIA_RUNNER_EOF
chmod +x /usr/local/bin/gaia-survey-runner.sh

if [[ -n "$GCS_BUCKET" && "$SYNC_HOURS" -gt 0 ]]; then
    cat >/etc/systemd/system/gaia-sync.service <<'SYNCSVC'
[Unit]
Description=Periodic GCS backup for Gaia DR4 runner
After=network-online.target
RequiresMountsFor=/mnt/gaia

[Service]
Type=oneshot
ExecStart=/usr/local/bin/gaia-survey-runner.sh --sync-only
StandardOutput=journal
StandardError=journal
SYNCSVC

    cat >/etc/systemd/system/gaia-sync.timer <<SYNCTMR
[Unit]
Description=Run periodic Gaia DR4 GCS backup every ${SYNC_HOURS} hour(s)

[Timer]
OnBootSec=${SYNC_HOURS}h
OnUnitActiveSec=${SYNC_HOURS}h
Persistent=false

[Install]
WantedBy=timers.target
SYNCTMR
fi

# Last, because the next boot takes this file as the sign that setup got here.
cat >/etc/systemd/system/gaia-survey.service <<'SVCEOF'
[Unit]
Description=Gaia DR4 astro-research runner (resumes on boot unless halted)
After=network-online.target
Wants=network-online.target
RequiresMountsFor=/mnt/gaia
StartLimitIntervalSec=0

[Service]
Type=simple
ExecStart=/usr/local/bin/gaia-survey-runner.sh
Restart=on-failure
RestartSec=30
TimeoutStopSec=120
KillMode=mixed
KillSignal=SIGTERM
StandardOutput=journal
StandardError=journal

[Install]
WantedBy=multi-user.target
SVCEOF

systemctl daemon-reload
if [[ -n "$GCS_BUCKET" && "$SYNC_HOURS" -gt 0 ]]; then
    systemctl enable --now gaia-sync.timer
fi
systemctl enable --now gaia-survey.service
STARTUP_TAIL_EOF
    } >"$out_file"
    chmod +x "$out_file"
    rm -f "$tmp_runner"
}

if [[ "$CMD" == "render-runner" ]]; then
    if [[ -z "$POSITIONAL_ARG" ]]; then
        echo "Usage: scripts/gcp_gaia_run.sh render-runner <OUT_FILE> [options]" >&2
        exit 2
    fi
    write_runner_script "$POSITIONAL_ARG"
    exit 0
fi

if [[ "$CMD" == "render-startup" ]]; then
    if [[ "$PROGRESS" -eq 1 ]]; then
        find_progress_bucket
    fi
    if [[ -z "$POSITIONAL_ARG" ]]; then
        echo "Usage: scripts/gcp_gaia_run.sh render-startup <OUT_FILE> [options]" >&2
        exit 2
    fi
    write_startup_script "$POSITIONAL_ARG"
    exit 0
fi

require_gcloud

case "$CMD" in
    create)
        validate_machine_and_disk
        if [[ -n "$GCS_BUCKET" ]]; then
            validate_gcs_bucket_region "$GCS_BUCKET"
        fi

        termination_args=()
        deadline_utc=""
        if [[ "$MAX_HOURS" != "0" ]]; then
            deadline_utc="$(compute_deadline_utc "$MAX_HOURS")"
            termination_args+=(--termination-time="$deadline_utc")
        else
            echo "WARNING: --max-hours 0 disables the VM-level --termination-time safety deadline." >&2
        fi

        # First, so that a problem with it shows up before anything that costs money exists.
        metadata_args=()
        if [[ "$PROGRESS" -eq 1 ]]; then
            setup_progress_bucket
            if [[ -n "$deadline_utc" ]]; then
                metadata_args+=(--metadata="gaia-deadline=$deadline_utc")
            fi
        fi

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

        provisioning_args=(--provisioning-model=SPOT)
        kind="Spot VM"
        if [[ "$ON_DEMAND" -eq 1 ]]; then
            provisioning_args=(--provisioning-model=STANDARD)
            kind="on-demand VM"
        fi
        if [[ "$USE_GPU" -eq 1 ]]; then
            # Google cannot move a machine with a GPU to other hardware while it runs.
            provisioning_args+=(--maintenance-policy=TERMINATE)
        fi

        # Without a time limit, an on-demand machine may not have a termination action.
        if [[ "$ON_DEMAND" -eq 0 || -n "$deadline_utc" ]]; then
            provisioning_args+=(--instance-termination-action=STOP)
        fi

        scopes="storage-rw,logging-write,monitoring-write"
        run_cmd "${GCLOUD_BASE[@]}" compute instances create "$VM_NAME" \
            --zone "$ZONE" \
            --machine-type "$MACHINE" \
            "${provisioning_args[@]}" \
            ${termination_args[@]+"${termination_args[@]}"} \
            --network-interface="network-tier=STANDARD,stack-type=IPV4_ONLY,subnet=default" \
            --boot-disk-size="${BOOT_GB}GB" \
            --boot-disk-type="$BOOT_DISK_TYPE" \
            --image-family=ubuntu-2404-lts-amd64 \
            --image-project=ubuntu-os-cloud \
            --disk="name=${DISK_NAME},device-name=gaia-data,mode=rw,boot=no,auto-delete=no" \
            --scopes="$scopes" \
            ${metadata_args[@]+"${metadata_args[@]}"} \
            --metadata-from-file="startup-script=${tmp_startup}"

        echo "Created $kind '$VM_NAME' ($MACHINE, $ZONE, disk=${DISK_GB}GB ${DISK_TYPE}, mode=$MODE, Standard Tier)."
        if [[ -n "$deadline_utc" ]]; then
            echo "Hard non-resetting VM deadline (--termination-time): $deadline_utc (${MAX_HOURS}h from launch)"
        fi
        if [[ "$ON_DEMAND" -eq 0 ]]; then
            echo "Note: If Spot preempts the VM, GCP leaves it STOPPED; run 'scripts/gcp_gaia_run.sh start --name $VM_NAME --zone $ZONE' to resume."
            echo "To have Google Cloud do that by itself: scripts/gcp_gaia_run.sh auto-restart on --name $VM_NAME --zone $ZONE"
        fi
        if [[ "$PROGRESS" -eq 1 ]]; then
            echo "Progress page, in a few minutes: $(progress_url)"
        fi
        echo "Monitor with: scripts/gcp_gaia_run.sh status --name $VM_NAME --zone $ZONE"
        ;;
    status)
        if [[ "$DRY_RUN" -eq 1 ]]; then
            run_cmd "${GCLOUD_BASE[@]}" compute instances describe "$VM_NAME" --zone "$ZONE" --format="value(status,scheduling.terminationTime)"
            run_cmd "${GCLOUD_BASE[@]}" compute ssh "$VM_NAME" --zone "$ZONE" --command 'echo status-check'
            exit 0
        fi
        vm_info="$("${GCLOUD_BASE[@]}" compute instances describe "$VM_NAME" --zone "$ZONE" --format="value(status,scheduling.terminationTime)" 2>/dev/null || true)"
        vm_status="${vm_info%%$'\t'*}"
        vm_deadline=""
        if [[ "$vm_info" == *$'\t'* ]]; then
            vm_deadline="${vm_info#*$'\t'}"
        fi
        echo "VM '$VM_NAME' ($ZONE): status=${vm_status:-NOT_FOUND}${vm_deadline:+, terminationTime=$vm_deadline}"
        if [[ -f "$(receipt_file)" ]]; then
            echo "Local safety receipt: present ($(receipt_file))"
        else
            echo "Local safety receipt: none"
        fi
        if [[ "$vm_status" != "RUNNING" ]]; then
            echo "VM is not running (cannot SSH)."
            echo "To inspect, export, upload, or resume: scripts/gcp_gaia_run.sh start --name $VM_NAME --zone $ZONE"
            echo "If terminationTime has passed, add --extend-hours 4 to start."
            exit 0
        fi
        remote_out="$("${GCLOUD_BASE[@]}" compute ssh "$VM_NAME" --zone "$ZONE" --command '
set -e
echo "service: $(systemctl is-active gaia-survey.service 2>/dev/null || true)"
if systemctl list-unit-files gaia-sync.timer >/dev/null 2>&1; then
    echo "sync-timer: $(systemctl is-active gaia-sync.timer 2>/dev/null || true)"
fi
if [ -d /mnt/gaia/astro-research/.git ]; then
    echo "commit: $(git -c safe.directory=/mnt/gaia/astro-research -C /mnt/gaia/astro-research rev-parse --short HEAD 2>/dev/null || echo unknown)"
fi
if [ -f /mnt/gaia/.runner-halt ]; then
    echo "--- halt marker ---"
    cat /mnt/gaia/.runner-halt
fi
if [ -f /mnt/gaia/.runner-exported ]; then
    echo "RUNNER_EXPORTED=1"
fi
if [ -f /mnt/gaia/.runner-state ]; then
    echo "--- runner state ---"
    cat /mnt/gaia/.runner-state
fi
df -h /mnt/gaia 2>/dev/null || true
if [ -f /mnt/gaia/run/run.toml ] && [ -x /mnt/gaia/astro-research/target/release/survey ]; then
    /mnt/gaia/astro-research/target/release/survey status /mnt/gaia/run
elif [ -f /mnt/gaia/changes/plan.tsv ] && [ -x /mnt/gaia/astro-research/target/release/changes ]; then
    /mnt/gaia/astro-research/target/release/changes list /mnt/gaia/changes
else
    journalctl -u gaia-survey.service -n 20 --no-pager 2>/dev/null || tail -n 20 /var/log/gaia-startup.log 2>/dev/null || true
fi
')"
        printf '%s\n' "$remote_out"
        if grep -q '^UPLOAD_STATUS=ok$' <<<"$remote_out"; then
            record_safe_receipt "gcs_upload_verified_via_status"
        elif grep -q '^RUNNER_EXPORTED=1$' <<<"$remote_out"; then
            record_safe_receipt "export_verified_via_status"
        fi
        ;;
    progress)
        find_progress_bucket
        page="$OUT_DIR/progress-$VM_NAME.html"
        mkdir -p "$OUT_DIR"
        echo "Progress page: $(progress_url)"
        if [[ "$DRY_RUN" -eq 0 ]]; then
            vm_status="$("${GCLOUD_BASE[@]}" compute instances describe "$VM_NAME" --zone "$ZONE" --format="value(status)" 2>/dev/null || true)"
            echo "VM '$VM_NAME' ($ZONE): status=${vm_status:-NOT_FOUND}"
        fi
        if ! run_cmd "${GCLOUD_BASE[@]}" storage cp "gs://$PROGRESS_BUCKET/$VM_NAME.html" "$page"; then
            echo "No page yet. It exists only for VMs created with --progress, a few minutes after they start." >&2
            exit 1
        fi
        echo "Copy to open in a browser: $page"
        ;;
    logs)
        run_cmd "${GCLOUD_BASE[@]}" compute ssh "$VM_NAME" --zone "$ZONE" --command \
            'journalctl -u gaia-survey.service -n 60 -f --no-pager'
        ;;
    export)
        mkdir -p "$OUT_DIR"
        if [[ "$MODE" == "changes" ]]; then
            run_cmd "${GCLOUD_BASE[@]}" compute ssh "$VM_NAME" --zone "$ZONE" --command \
                'sudo -H env PATH="/root/.cargo/bin:$PATH" bash -ceu '\''cd /mnt/gaia/astro-research && /mnt/gaia/astro-research/target/release/changes list /mnt/gaia/changes --check && ls -lh /mnt/gaia/changes/*.csv'\'''
            run_cmd "${GCLOUD_BASE[@]}" compute scp --zone "$ZONE" \
                "${VM_NAME}:/mnt/gaia/changes/*.csv" "$OUT_DIR/"
            run_cmd "${GCLOUD_BASE[@]}" compute ssh "$VM_NAME" --zone "$ZONE" --command \
                'sudo bash -ceu '\''date -u +%Y-%m-%dT%H:%M:%SZ > /mnt/gaia/.runner-exported'\'''
            if [[ "$DRY_RUN" -eq 0 ]]; then
                record_safe_receipt "local_export_changes"
            fi
            echo "Copied Gaia changes CSV tables into $OUT_DIR/"
        else
            run_cmd "${GCLOUD_BASE[@]}" compute ssh "$VM_NAME" --zone "$ZONE" --command 'sudo -H env PATH="/root/.cargo/bin:$PATH" bash -ceu '\''
cd /mnt/gaia/astro-research
if [ -f python/bright_stars.py ] && [ ! -f /mnt/gaia/run/share.txt ]; then
    if [ -d /mnt/gaia/run/store/bright/gaia_dr4 ] && find /mnt/gaia/run/store/bright/gaia_dr4 -maxdepth 1 -name "[!._]*.parquet" -print -quit | grep -q .; then
        need_bright=0
        if [ ! -f /mnt/gaia/run/bright-stars.csv ]; then
            need_bright=1
        elif [ -d /mnt/gaia/run/manifest ] && find /mnt/gaia/run/manifest -maxdepth 1 -newer /mnt/gaia/run/bright-stars.csv -print -quit | grep -q .; then
            need_bright=1
        fi
        if [ "$need_bright" -eq 1 ]; then
            py=python3
            [ -x /mnt/gaia/astro-research/.venv/bin/python ] && py=/mnt/gaia/astro-research/.venv/bin/python
            "$py" python/bright_stars.py /mnt/gaia/run -o /mnt/gaia/run/bright-stars.csv
        fi
    fi
elif [ -f /mnt/gaia/run/share.txt ]; then
    echo "Partial share detected (share.txt); run ./survey combine then python/bright_stars.py over the combined folder."
fi
scripts/share_gaia.sh /mnt/gaia/run
ls -lh /mnt/gaia/run-*.tar
if [ -f /mnt/gaia/run/bright-stars.csv ]; then
    ls -lh /mnt/gaia/run/bright-stars.csv
fi
'\'''
            run_cmd "${GCLOUD_BASE[@]}" compute scp --zone "$ZONE" \
                "${VM_NAME}:/mnt/gaia/run-*.tar" "$OUT_DIR/"
            if [[ "$DRY_RUN" -eq 1 ]]; then
                run_cmd "${GCLOUD_BASE[@]}" compute scp --zone "$ZONE" \
                    "${VM_NAME}:/mnt/gaia/run/bright-stars.csv" "$OUT_DIR/"
            else
                if "${GCLOUD_BASE[@]}" compute ssh "$VM_NAME" --zone "$ZONE" --command 'test -f /mnt/gaia/run/bright-stars.csv' >/dev/null 2>&1; then
                    run_cmd "${GCLOUD_BASE[@]}" compute scp --zone "$ZONE" \
                        "${VM_NAME}:/mnt/gaia/run/bright-stars.csv" "$OUT_DIR/"
                fi
            fi
            run_cmd "${GCLOUD_BASE[@]}" compute ssh "$VM_NAME" --zone "$ZONE" --command \
                'sudo bash -ceu '\''date -u +%Y-%m-%dT%H:%M:%SZ > /mnt/gaia/.runner-exported'\'''
            if [[ "$DRY_RUN" -eq 0 ]]; then
                record_safe_receipt "local_export_survey"
            fi
            echo "Copied compact Gaia export into $OUT_DIR/"
        fi
        ;;
    upload-gcs)
        target="${POSITIONAL_ARG:-$GCS_BUCKET}"
        if [[ -z "$target" ]]; then
            echo "Provide a gs://BUCKET/PREFIX destination." >&2
            exit 2
        fi
        validate_gcs_bucket_region "$target"
        printf -v quoted_target '%q' "$target"
        run_cmd "${GCLOUD_BASE[@]}" compute ssh "$VM_NAME" --zone "$ZONE" --command \
            "sudo /usr/local/bin/gaia-survey-runner.sh --sync-only ${quoted_target}"
        if [[ "$DRY_RUN" -eq 0 ]]; then
            record_safe_receipt "gcs_upload:${target}"
        fi
        echo "Verified upload to $target"
        ;;
    stop)
        run_cmd "${GCLOUD_BASE[@]}" compute instances stop "$VM_NAME" --zone "$ZONE"
        ;;
    start)
        if [[ -n "$EXTEND_HOURS" ]]; then
            new_deadline="$(compute_deadline_utc "$EXTEND_HOURS")"
            echo "Extending --termination-time to $new_deadline (${EXTEND_HOURS}h from now)..."
            run_cmd "${GCLOUD_BASE[@]}" compute instances set-scheduling "$VM_NAME" \
                --zone "$ZONE" \
                --termination-time="$new_deadline"
            # Only the progress page reads this.
            run_cmd "${GCLOUD_BASE[@]}" compute instances add-metadata "$VM_NAME" \
                --zone "$ZONE" --metadata="gaia-deadline=$new_deadline" || true
        fi
        if ! run_cmd "${GCLOUD_BASE[@]}" compute instances start "$VM_NAME" --zone "$ZONE"; then
            echo "Failed to start '$VM_NAME'. If its --termination-time deadline has passed, retry with --extend-hours 4." >&2
            exit 1
        fi
        ;;
    auto-restart)
        case "$POSITIONAL_ARG" in
            on) auto_restart_on ;;
            off) auto_restart_off ;;
            status) auto_restart_status ;;
            *) echo "Usage: scripts/gcp_gaia_run.sh auto-restart on|off|status [options]" >&2; exit 2 ;;
        esac
        ;;
    resume)
        run_cmd "${GCLOUD_BASE[@]}" compute ssh "$VM_NAME" --zone "$ZONE" --command \
            'sudo rm -f /mnt/gaia/.runner-halt /mnt/gaia/.runner-failures /var/lib/gaia-setup-failed && sudo systemctl restart gaia-survey.service && systemctl is-active gaia-survey.service'
        echo "Cleared halt/failure markers and restarted gaia-survey.service on '$VM_NAME'."
        ;;
    delete)
        vm_exists=1
        vm_status=""
        if [[ "$DRY_RUN" -eq 0 ]]; then
            if ! vm_status="$("${GCLOUD_BASE[@]}" compute instances describe "$VM_NAME" --zone "$ZONE" --format="value(status)" 2>/dev/null)"; then
                vm_exists=0
            fi
        fi

        if [[ "$DELETE_DISK" -eq 1 && "$FORCE" -eq 0 && "$DRY_RUN" -eq 0 ]]; then
            verified=0
            if [[ -f "$(receipt_file)" ]]; then
                verified=1
            elif [[ "$vm_exists" -eq 1 && "$vm_status" == "RUNNING" ]]; then
                if "${GCLOUD_BASE[@]}" compute ssh "$VM_NAME" --zone "$ZONE" --command \
                    'grep -q "^UPLOAD_STATUS=ok$" /mnt/gaia/.runner-state 2>/dev/null || test -f /mnt/gaia/.runner-exported' >/dev/null 2>&1; then
                    record_safe_receipt "verified_on_vm_before_delete"
                    verified=1
                fi
            fi
            if [[ "$verified" -ne 1 ]]; then
                echo "Refusing to delete persistent disk '$DISK_NAME': no verified GCS upload or local export was found." >&2
                echo "Fetch or back up results first:" >&2
                echo "  scripts/gcp_gaia_run.sh start --name $VM_NAME --zone $ZONE" >&2
                echo "  scripts/gcp_gaia_run.sh export --name $VM_NAME --zone $ZONE" >&2
                echo "  # or: scripts/gcp_gaia_run.sh upload-gcs gs://BUCKET/PREFIX --name $VM_NAME --zone $ZONE" >&2
                echo "Or pass --force to delete the VM and disk anyway." >&2
                exit 1
            fi
        fi

        if [[ "$DRY_RUN" -eq 1 || "$vm_exists" -eq 1 ]]; then
            run_cmd "${GCLOUD_BASE[@]}" compute instances delete "$VM_NAME" --zone "$ZONE" --quiet
        else
            echo "VM '$VM_NAME' is already deleted."
        fi
        if [[ "$DELETE_DISK" -eq 1 ]]; then
            run_cmd "${GCLOUD_BASE[@]}" compute disks delete "$DISK_NAME" --zone "$ZONE" --quiet
            rm -f "$(receipt_file)"
            if [[ "$DRY_RUN" -eq 1 ]] || auto_restart_job_exists; then
                auto_restart_off
            fi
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
