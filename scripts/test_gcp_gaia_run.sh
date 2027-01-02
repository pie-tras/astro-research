#!/usr/bin/env bash
# Offline unit tests for scripts/gcp_gaia_run.sh and its generated VM runner script.
# Uses stub survey, changes, gcloud, and systemctl commands on PATH (no GCP access needed).
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
SCRIPT="$ROOT/scripts/gcp_gaia_run.sh"

TMP_ROOT="$(mktemp -d)"
trap 'rm -rf "$TMP_ROOT"' EXIT

PASS=0
FAIL=0

pass() {
    PASS=$((PASS + 1))
    printf 'PASS: %s\n' "$1"
}

fail() {
    FAIL=$((FAIL + 1))
    printf 'FAIL: %s\n' "$1" >&2
}

assert_eq() {
    local got="$1" expected="$2" label="$3"
    if [[ "$got" == "$expected" ]]; then
        pass "$label"
    else
        fail "$label (got '$got', expected '$expected')"
    fi
}

assert_contains() {
    local haystack="$1" needle="$2" label="$3"
    if grep -Fq -- "$needle" <<<"$haystack"; then
        pass "$label"
    else
        fail "$label (missing '$needle')"
    fi
}

assert_not_contains() {
    local haystack="$1" needle="$2" label="$3"
    if ! grep -Fq -- "$needle" <<<"$haystack"; then
        pass "$label"
    else
        fail "$label (unexpectedly found '$needle')"
    fi
}

assert_file_exists() {
    local path="$1" label="$2"
    if [[ -f "$path" ]]; then
        pass "$label"
    else
        fail "$label (missing file $path)"
    fi
}

assert_file_absent() {
    local path="$1" label="$2"
    if [[ ! -f "$path" ]]; then
        pass "$label"
    else
        fail "$label (unexpected file $path)"
    fi
}

# Build a fresh isolated sandbox directory with stub binaries on PATH.
make_sandbox() {
    local name="$1"
    local dir="$TMP_ROOT/$name"
    mkdir -p "$dir/bin" "$dir/mnt/run/store/bright/gaia_dr4" "$dir/mnt/run/manifest" \
             "$dir/mnt/astro-research/scripts" "$dir/mnt/astro-research/python" \
             "$dir/state" "$dir/out"
    printf 'fmax = 10.0\n' >"$dir/mnt/run/run.toml"
    : >"$dir/mnt/run/store/bright/gaia_dr4/s0000.parquet"
    : >"$dir/calls.log"

    # Stub survey binary
    cat >"$dir/bin/survey" <<'STUB'
#!/usr/bin/env bash
echo "survey $*" >>"$STUB_LOG"
if [[ "${STUB_SURVEY_CATCH_INT:-0}" == "1" ]]; then
    trap 'echo "survey caught SIGINT" >>"$STUB_LOG"; exit 3' INT
    sleep 10 &
    wait $! || true
    exit 3
fi
exit "${STUB_SURVEY_RC:-0}"
STUB
    chmod +x "$dir/bin/survey"

    # Stub changes binary
    cat >"$dir/bin/changes" <<'STUB'
#!/usr/bin/env bash
echo "changes $*" >>"$STUB_LOG"
exit "${STUB_CHANGES_RC:-0}"
STUB
    chmod +x "$dir/bin/changes"

    # Stub systemctl binary
    cat >"$dir/bin/systemctl" <<'STUB'
#!/usr/bin/env bash
echo "systemctl $*" >>"$STUB_LOG"
exit 0
STUB
    chmod +x "$dir/bin/systemctl"

    # Stub gcloud binary
    cat >"$dir/bin/gcloud" <<'STUB'
#!/usr/bin/env bash
echo "gcloud $*" >>"$STUB_LOG"
# Strip optional --project <id>
if [[ "${1:-}" == "--project" ]]; then
    shift 2
fi
case "${1:-} ${2:-} ${3:-}" in
    "storage buckets describe")
        if [[ -n "${STUB_BUCKET_LOC:-}" ]]; then
            printf '%s\n' "$STUB_BUCKET_LOC"
            exit 0
        fi
        exit 1
        ;;
    "storage rsync "*|"storage cp "*)
        if [[ "${STUB_UPLOAD_FAIL:-0}" == "1" ]]; then
            exit 1
        fi
        exit 0
        ;;
    "scheduler jobs describe")
        exit "${STUB_JOB_EXISTS_RC:-1}"
        ;;
    "projects describe "*)
        echo 123456
        ;;
    "config get-value project")
        echo example-project
        ;;
    "workflows run "*)
        printf '%s\n' "${STUB_WORKFLOW_OUT-SUCCEEDED|\"The machine is RUNNING. It has never been stopped.\"}"
        ;;
    "compute instances describe")
        if [[ "${STUB_VM_EXISTS:-1}" == "0" ]]; then
            exit 1
        fi
        printf '%s\n' "${STUB_VM_STATUS:-TERMINATED}"
        exit 0
        ;;
    "compute disks describe")
        exit "${STUB_DISK_EXISTS_RC:-1}"
        ;;
    "compute ssh "*|"compute scp "*|"compute instances "*|"compute disks "*)
        exit "${STUB_GCLOUD_RC:-0}"
        ;;
    *)
        exit 0
        ;;
esac
STUB
    chmod +x "$dir/bin/gcloud"

    # Stub share_gaia.sh inside fake repo
    cat >"$dir/mnt/astro-research/scripts/share_gaia.sh" <<'STUB'
#!/usr/bin/env bash
set -euo pipefail
echo "share_gaia $*" >>"$STUB_LOG"
run_dir="$1"
printf 'dummy-tar\n' >"$(dirname "$run_dir")/run-100pct.tar"
STUB
    chmod +x "$dir/mnt/astro-research/scripts/share_gaia.sh"

    # Stub python/bright_stars.py inside fake repo
    cat >"$dir/mnt/astro-research/python/bright_stars.py" <<'STUB'
import argparse, os, pathlib
p = argparse.ArgumentParser()
p.add_argument("run")
p.add_argument("-o", "--out", required=True)
a = p.parse_args()
with open(os.environ["STUB_LOG"], "a") as f:
    f.write(f"bright_stars {a.run} -o {a.out}\n")
pathlib.Path(a.out).write_text("event_id,source_id,kind,vet_status,vet_reasons,result\n")
STUB

    printf '%s\n' "$dir"
}

echo "=== 1. Syntax checks ==="
bash -n "$SCRIPT" && pass "gcp_gaia_run.sh passes bash -n" || fail "gcp_gaia_run.sh bash -n"
"$SCRIPT" render-runner "$TMP_ROOT/runner-syntax.sh" --mode full --gcs-bucket gs://example-bucket/gaia --hours 12
bash -n "$TMP_ROOT/runner-syntax.sh" && pass "rendered runner passes bash -n" || fail "rendered runner bash -n"
"$SCRIPT" render-startup "$TMP_ROOT/startup-syntax.sh" --mode full --gcs-bucket gs://example-bucket/gaia --ref deadbeef
bash -n "$TMP_ROOT/startup-syntax.sh" && pass "rendered startup script passes bash -n" || fail "rendered startup bash -n"

startup_txt="$(cat "$TMP_ROOT/startup-syntax.sh")"
assert_contains "$startup_txt" "export HOME=/root" "startup sets HOME=/root"
assert_contains "$startup_txt" "DPkg::Lock::Timeout=600" "startup uses apt DPkg lock timeout"
assert_contains "$startup_txt" "trap 'on_setup_error \$LINENO' ERR" "startup traps setup errors to poweroff"
assert_contains "$startup_txt" 'git clone "$REPO_URL" "$REPO_DIR.new"' "startup uses full git clone for commit SHA --ref support"
assert_not_contains "$startup_txt" "--single-branch" "startup does not restrict clone with --single-branch"
assert_contains "$startup_txt" "numpy pyarrow" "startup pre-installs numpy and pyarrow"
assert_contains "$startup_txt" "gaia-sync.timer" "startup installs periodic GCS sync timer"
assert_contains "$startup_txt" "RequiresMountsFor=/mnt/gaia" "systemd unit waits for /mnt/gaia mount"

echo "=== 2. Pre-flight CLI validation & dry-run ==="
set +e
gpu_out="$("$SCRIPT" create --gpu on --dry-run 2>&1)"
gpu_rc=$?
set -e
assert_eq "$gpu_rc" "2" "--gpu option is rejected with exit 2"
assert_contains "$gpu_out" "--machine g2-standard-8" "--gpu rejection names a machine with a GPU"

set +e
c3_bad="$("$SCRIPT" create --machine c3-highcpu-22 --dry-run 2>&1)"
c3_bad_rc=$?
set -e
assert_eq "$c3_bad_rc" "2" "c3-highcpu-22 + pd-standard is rejected"
assert_contains "$c3_bad" "pd-balanced" "c3 rejection recommends pd-balanced"

c3_ok="$("$SCRIPT" create --machine c3-highcpu-22 --disk-type pd-balanced --dry-run 2>&1)"
assert_contains "$c3_ok" "--type pd-balanced" "c3-highcpu-22 + pd-balanced passes dry-run"

set +e
c4_bad="$("$SCRIPT" create --machine c4-highcpu-16 --disk-type pd-balanced --dry-run 2>&1)"
c4_bad_rc=$?
set -e
assert_eq "$c4_bad_rc" "2" "c4-highcpu-16 + pd-balanced is rejected"

c4_ok="$("$SCRIPT" create --machine c4-highcpu-16 --disk-type hyperdisk-balanced --dry-run 2>&1)"
assert_contains "$c4_ok" "--boot-disk-type=hyperdisk-balanced" "c4 uses hyperdisk-balanced boot disk"

set +e
share_bad="$("$SCRIPT" create --mode test --share 1/2 --dry-run 2>&1)"
share_bad_rc=$?
set -e
assert_eq "$share_bad_rc" "2" "--share rejected outside --mode full"

dry_full="$("$SCRIPT" create --mode full --dry-run 2>&1)"
assert_contains "$dry_full" "--size 800GB" "default disk size is 800GB"
assert_contains "$dry_full" "--provisioning-model=SPOT" "Spot provisioning enabled"
assert_contains "$dry_full" "--instance-termination-action=STOP" "STOP action enabled"
assert_contains "$dry_full" "--termination-time=" "hard non-resetting --termination-time enabled"
assert_not_contains "$dry_full" "--max-run-duration" "does not use resetting --max-run-duration"
assert_contains "$dry_full" "network-tier=STANDARD" "Standard Tier networking enabled"

assert_not_contains "$dry_full" "--maintenance-policy" "a machine without a GPU keeps Google's maintenance policy"

dry_gpu="$("$SCRIPT" create --mode full --machine g2-standard-8 --disk-type pd-balanced --on-demand --dry-run 2>&1)"
assert_contains "$dry_gpu" "--provisioning-model=STANDARD --maintenance-policy=TERMINATE --instance-termination-action=STOP --termination-time=" \
    "--on-demand with a GPU keeps the hard stop time"
assert_not_contains "$dry_gpu" "SPOT" "--on-demand is not Spot"
dry_free="$("$SCRIPT" create --mode full --on-demand --max-hours 0 --dry-run 2>&1)"
assert_not_contains "$dry_free" "--instance-termination-action" "--on-demand without a stop time has no termination action"
set +e
"$SCRIPT" create --mode changes --machine g2-standard-8 --disk-type pd-balanced --dry-run >/dev/null 2>&1
assert_eq "$?" "2" "--mode changes is rejected on a GPU machine"
set -e

dry_start="$("$SCRIPT" start --extend-hours 4 --dry-run 2>&1)"
assert_contains "$dry_start" "set-scheduling" "start --extend-hours calls set-scheduling"
assert_contains "$dry_start" "--termination-time=" "start --extend-hours passes new termination-time"

echo "=== 3. Same-region GCS guard ==="
sb="$(make_sandbox gcs_region)"
set +e
cross_out="$(PATH="$sb/bin:$PATH" STUB_LOG="$sb/calls.log" STUB_BUCKET_LOC="US" \
    "$SCRIPT" create --zone europe-north1-a --gcs-bucket gs://us-bucket/gaia 2>&1)"
cross_rc=$?
set -e
assert_eq "$cross_rc" "1" "create refuses cross-region GCS bucket"
assert_contains "$cross_out" "Refusing cross-region GCS bucket" "cross-region refusal message shown"

set +e
cross_up_out="$(PATH="$sb/bin:$PATH" STUB_LOG="$sb/calls.log" STUB_BUCKET_LOC="EUROPE-WEST1" \
    "$SCRIPT" upload-gcs gs://west-bucket/gaia --zone europe-north1-a 2>&1)"
cross_up_rc=$?
set -e
assert_eq "$cross_up_rc" "1" "upload-gcs refuses mismatched regional GCS bucket"

PATH="$sb/bin:$PATH" STUB_LOG="$sb/calls.log" STUB_BUCKET_LOC="EUROPE-NORTH1" GAIA_STATE_DIR="$sb/state" \
    "$SCRIPT" upload-gcs gs://north-bucket/gaia --zone europe-north1-a >/dev/null
pass "same-region GCS bucket (case-insensitive) succeeds"

PATH="$sb/bin:$PATH" STUB_LOG="$sb/calls.log" STUB_BUCKET_LOC="US" GAIA_STATE_DIR="$sb/state" \
    "$SCRIPT" upload-gcs gs://us-bucket/gaia --zone europe-north1-a --allow-cross-region >/dev/null 2>&1
pass "--allow-cross-region overrides region guard"

echo "=== 4. Generated runner exit code 0 (single VM + bright_stars + share_gaia + GCS + halt + poweroff) ==="
sb="$(make_sandbox rc0)"
"$SCRIPT" render-runner "$sb/runner.sh" --mode full --gcs-bucket gs://north-bucket/gaia
PATH="$sb/bin:$PATH" STUB_LOG="$sb/calls.log" STUB_SURVEY_RC=0 \
    GAIA_MOUNT_DIR="$sb/mnt" GAIA_RETRY_SLEEP=0 "$sb/runner.sh" >/dev/null
log="$(cat "$sb/calls.log")"
state="$(cat "$sb/mnt/.runner-state")"
assert_contains "$log" "--gpu off" "runner passes --gpu off to survey"
assert_contains "$log" "bright_stars $sb/mnt/run -o $sb/mnt/run/bright-stars.csv" "rc=0 runs bright_stars.py"
assert_contains "$log" "share_gaia $sb/mnt/run" "rc=0 runs share_gaia.sh"
assert_contains "$log" "gcloud storage rsync -r $sb/mnt/run gs://north-bucket/gaia/run" "rc=0 rsyncs run folder"
assert_contains "$log" "gcloud storage cp $sb/mnt/run-100pct.tar gs://north-bucket/gaia/" "rc=0 uploads compact tar"
assert_contains "$log" "gcloud storage cp $sb/mnt/run/bright-stars.csv gs://north-bucket/gaia/bright-stars.csv" "rc=0 uploads bright-stars.csv"
assert_contains "$log" "systemctl poweroff" "rc=0 powers off VM"
assert_contains "$state" "STATE=completed" "rc=0 records STATE=completed"
assert_contains "$state" "BRIGHT_STARS_STATUS=ok" "rc=0 records BRIGHT_STARS_STATUS=ok"
assert_contains "$state" "EXPORT_STATUS=ok" "rc=0 records EXPORT_STATUS=ok"
assert_contains "$state" "UPLOAD_STATUS=ok" "rc=0 records UPLOAD_STATUS=ok"
assert_file_exists "$sb/mnt/.runner-halt" "rc=0 writes .runner-halt"

echo "=== 5. Re-running after .runner-halt stays up without powering off (Point 3) ==="
: >"$sb/calls.log"
PATH="$sb/bin:$PATH" STUB_LOG="$sb/calls.log" STUB_SURVEY_RC=0 \
    GAIA_MOUNT_DIR="$sb/mnt" GAIA_RETRY_SLEEP=0 "$sb/runner.sh" >/dev/null
log_after="$(cat "$sb/calls.log")"
assert_not_contains "$log_after" "survey " "halted boot does not run survey"
assert_not_contains "$log_after" "systemctl poweroff" "halted boot does NOT power off VM"

echo "=== 6. Multi-VM --share skips bright_stars.py (Point 13) ==="
sb="$(make_sandbox share_rc0)"
"$SCRIPT" render-runner "$sb/runner.sh" --mode full --share 1/2 --gcs-bucket gs://north-bucket/gaia
PATH="$sb/bin:$PATH" STUB_LOG="$sb/calls.log" STUB_SURVEY_RC=0 \
    GAIA_MOUNT_DIR="$sb/mnt" GAIA_RETRY_SLEEP=0 "$sb/runner.sh" >/dev/null
assert_not_contains "$(cat "$sb/calls.log")" "bright_stars" "--share skips bright_stars.py"
assert_contains "$(cat "$sb/mnt/.runner-state")" "BRIGHT_STARS_STATUS=skipped_share" "--share records skipped_share"

echo "=== 7. Terminal exit codes 3, 4, 5 upload, halt, poweroff, and exit 0 (Points 1 & 2) ==="
for code_pair in "3:stopped_early" "4:completed_with_failures" "5:stopped_unusual"; do
    rc="${code_pair%%:*}"
    expected_state="${code_pair#*:}"
    sb="$(make_sandbox "rc_${rc}")"
    "$SCRIPT" render-runner "$sb/runner.sh" --mode full --hours 2 --gcs-bucket gs://north-bucket/gaia
    set +e
    PATH="$sb/bin:$PATH" STUB_LOG="$sb/calls.log" STUB_SURVEY_RC="$rc" \
        GAIA_MOUNT_DIR="$sb/mnt" GAIA_RETRY_SLEEP=0 "$sb/runner.sh" >/dev/null
    runner_rc=$?
    set -e
    assert_eq "$runner_rc" "0" "exit $rc returns 0 so systemd does not restart"
    assert_contains "$(cat "$sb/calls.log")" "gcloud storage rsync" "exit $rc syncs to GCS"
    assert_contains "$(cat "$sb/calls.log")" "systemctl poweroff" "exit $rc powers off VM"
    assert_contains "$(cat "$sb/mnt/.runner-state")" "STATE=${expected_state}" "exit $rc records STATE=${expected_state}"
    assert_file_exists "$sb/mnt/.runner-halt" "exit $rc writes .runner-halt"
done

echo "=== 8. Signal interruption (130 and live SIGINT with graceful survey exit 3) ==="
sb="$(make_sandbox rc130)"
"$SCRIPT" render-runner "$sb/runner.sh" --mode full --gcs-bucket gs://north-bucket/gaia
PATH="$sb/bin:$PATH" STUB_LOG="$sb/calls.log" STUB_SURVEY_RC=130 \
    GAIA_MOUNT_DIR="$sb/mnt" GAIA_RETRY_SLEEP=0 "$sb/runner.sh" >/dev/null
assert_file_absent "$sb/mnt/.runner-halt" "rc=130 does not set .runner-halt"
assert_file_absent "$sb/mnt/.runner-failures" "rc=130 does not increment failures"
assert_not_contains "$(cat "$sb/calls.log")" "systemctl poweroff" "rc=130 does not power off"

sb="$(make_sandbox sigint_graceful)"
"$SCRIPT" render-runner "$sb/runner.sh" --mode full --gcs-bucket gs://north-bucket/gaia
PATH="$sb/bin:$PATH" STUB_LOG="$sb/calls.log" STUB_SURVEY_CATCH_INT=1 \
    GAIA_MOUNT_DIR="$sb/mnt" GAIA_RETRY_SLEEP=0 "$sb/runner.sh" >/dev/null &
rpid=$!
sleep 0.3
kill -TERM "$rpid"
wait "$rpid"
assert_contains "$(cat "$sb/calls.log")" "survey caught SIGINT" "runner forwards SIGTERM as SIGINT to survey"
assert_file_absent "$sb/mnt/.runner-halt" "signal-triggered graceful exit 3 does NOT write .runner-halt"
assert_not_contains "$(cat "$sb/calls.log")" "systemctl poweroff" "signal-triggered graceful exit 3 does NOT power off"
assert_contains "$(cat "$sb/mnt/.runner-state")" "STATE=interrupted" "signal-triggered exit records STATE=interrupted"

echo "=== 9. Repeated crash exit 1 retries 4x then halts + powers off on 5th (Point 1) ==="
sb="$(make_sandbox crash_loop)"
"$SCRIPT" render-runner "$sb/runner.sh" --mode full --gcs-bucket gs://north-bucket/gaia
for i in 1 2 3 4; do
    : >"$sb/calls.log"
    set +e
    PATH="$sb/bin:$PATH" STUB_LOG="$sb/calls.log" STUB_SURVEY_RC=1 \
        GAIA_MOUNT_DIR="$sb/mnt" GAIA_RETRY_SLEEP=0 "$sb/runner.sh" >/dev/null 2>&1
    rc=$?
    set -e
    assert_eq "$rc" "1" "crash #$i returns 1 for systemd retry"
    assert_not_contains "$(cat "$sb/calls.log")" "systemctl poweroff" "crash #$i does not power off yet"
    assert_file_absent "$sb/mnt/.runner-halt" "crash #$i does not set .runner-halt yet"
done
: >"$sb/calls.log"
set +e
PATH="$sb/bin:$PATH" STUB_LOG="$sb/calls.log" STUB_SURVEY_RC=1 \
    GAIA_MOUNT_DIR="$sb/mnt" GAIA_RETRY_SLEEP=0 "$sb/runner.sh" >/dev/null 2>&1
rc5=$?
set -e
assert_eq "$rc5" "0" "crash #5 exits 0 to stop systemd loop"
assert_contains "$(cat "$sb/calls.log")" "gcloud storage rsync" "crash #5 attempts best-effort GCS sync"
assert_contains "$(cat "$sb/calls.log")" "systemctl poweroff" "crash #5 powers off VM"
assert_contains "$(cat "$sb/mnt/.runner-state")" "STATE=failed_max_retries" "crash #5 records failed_max_retries"
assert_file_exists "$sb/mnt/.runner-halt" "crash #5 writes .runner-halt"

echo "=== 10. Failing GCS upload retries 3x and records UPLOAD_STATUS=failed (Point 4) ==="
sb="$(make_sandbox upload_fail)"
"$SCRIPT" render-runner "$sb/runner.sh" --mode full --gcs-bucket gs://north-bucket/gaia
PATH="$sb/bin:$PATH" STUB_LOG="$sb/calls.log" STUB_SURVEY_RC=0 STUB_UPLOAD_FAIL=1 \
    GAIA_MOUNT_DIR="$sb/mnt" GAIA_RETRY_SLEEP=0 "$sb/runner.sh" >/dev/null 2>&1
rsync_count="$(grep -c '^gcloud storage rsync ' "$sb/calls.log" || true)"
assert_eq "$rsync_count" "3" "failing upload retries exactly 3 times"
assert_contains "$(cat "$sb/mnt/.runner-state")" "UPLOAD_STATUS=failed" "failing upload records UPLOAD_STATUS=failed"
assert_contains "$(cat "$sb/calls.log")" "systemctl poweroff" "terminal run still powers off so credits do not burn"

echo "=== 11. Periodic --sync-only uploads without running survey or powering off ==="
sb="$(make_sandbox sync_only)"
"$SCRIPT" render-runner "$sb/runner.sh" --mode full --gcs-bucket gs://north-bucket/gaia
PATH="$sb/bin:$PATH" STUB_LOG="$sb/calls.log" \
    GAIA_MOUNT_DIR="$sb/mnt" GAIA_RETRY_SLEEP=0 "$sb/runner.sh" --sync-only >/dev/null
log_sync="$(cat "$sb/calls.log")"
assert_contains "$log_sync" "gcloud storage rsync" "--sync-only runs GCS rsync"
assert_not_contains "$log_sync" "survey " "--sync-only does not invoke survey"
assert_not_contains "$log_sync" "systemctl poweroff" "--sync-only does not power off"
assert_file_absent "$sb/mnt/.runner-halt" "--sync-only does not write .runner-halt"
assert_contains "$(cat "$sb/mnt/.runner-state")" "UPLOAD_STATUS=ok" "--sync-only records UPLOAD_STATUS=ok"

echo "=== 12. delete --delete-disk safety gate & receipt workflow (Point 4) ==="
sb="$(make_sandbox delete_safety)"
set +e
del_refused="$(PATH="$sb/bin:$PATH" STUB_LOG="$sb/calls.log" STUB_VM_STATUS="TERMINATED" GAIA_STATE_DIR="$sb/state" \
    "$SCRIPT" delete --delete-disk --name test-vm --zone europe-north1-a 2>&1)"
del_rc=$?
set -e
assert_eq "$del_rc" "1" "delete --delete-disk refuses without verified upload/export"
assert_contains "$del_refused" "Refusing to delete persistent disk" "refusal explains why disk was kept"
assert_not_contains "$(cat "$sb/calls.log")" "compute disks delete" "refused delete never calls disks delete"
assert_not_contains "$(cat "$sb/calls.log")" "compute instances delete" "refused delete keeps VM intact for start+export"

# --force bypasses the check
: >"$sb/calls.log"
PATH="$sb/bin:$PATH" STUB_LOG="$sb/calls.log" STUB_VM_STATUS="TERMINATED" GAIA_STATE_DIR="$sb/state" \
    "$SCRIPT" delete --delete-disk --force --name test-vm --zone europe-north1-a >/dev/null
assert_contains "$(cat "$sb/calls.log")" "compute disks delete test-vm-data" "delete --delete-disk --force removes disk"

# Verified export creates receipt allowing delete --delete-disk without --force (even if VM already deleted!)
: >"$sb/calls.log"
PATH="$sb/bin:$PATH" STUB_LOG="$sb/calls.log" GAIA_STATE_DIR="$sb/state" \
    "$SCRIPT" export --name test-vm --zone europe-north1-a --out "$sb/out" >/dev/null
PATH="$sb/bin:$PATH" STUB_LOG="$sb/calls.log" STUB_VM_EXISTS=0 GAIA_STATE_DIR="$sb/state" \
    "$SCRIPT" delete --delete-disk --name test-vm --zone europe-north1-a >/dev/null
assert_contains "$(cat "$sb/calls.log")" "compute disks delete test-vm-data" "verified export receipt allows delete --delete-disk without --force even when VM already deleted"

echo "=== 13. Progress page: reports of the runner, setup and commands ==="
sb="$(make_sandbox progress_runner)"
# Stands in for the reporter: notes which state the page would show.
cat >"$sb/bin/progress" <<'STUB'
#!/usr/bin/env bash
halt=no
[[ -f "$GAIA_MOUNT_DIR/.runner-halt" ]] && halt=yes
echo "progress $(grep '^STATE=' "$GAIA_MOUNT_DIR/.runner-state") halt=$halt" >>"$STUB_LOG"
exit "${STUB_PROGRESS_RC:-0}"
STUB
chmod +x "$sb/bin/progress"
"$SCRIPT" render-runner "$sb/runner.sh" --mode full
PATH="$sb/bin:$PATH" STUB_LOG="$sb/calls.log" STUB_PROGRESS_RC=1 GAIA_PROGRESS_CMD="$sb/bin/progress" \
    GAIA_MOUNT_DIR="$sb/mnt" GAIA_RETRY_SLEEP=0 "$sb/runner.sh" >/dev/null
log="$(cat "$sb/calls.log")"
assert_contains "$log" "progress STATE=completed halt=yes" "the end is reported"
assert_eq "$(tail -n 1 <<<"$log")" "systemctl poweroff" "the end is reported before power-off, and a failed report changes nothing"

: >"$sb/calls.log"
rm -f "$sb/mnt/.runner-halt"
PATH="$sb/bin:$PATH" STUB_LOG="$sb/calls.log" STUB_SURVEY_CATCH_INT=1 GAIA_PROGRESS_CMD="$sb/bin/progress" \
    GAIA_MOUNT_DIR="$sb/mnt" GAIA_RETRY_SLEEP=0 "$sb/runner.sh" >/dev/null &
rpid=$!
sleep 1
kill -TERM "$rpid"
wait "$rpid"
log="$(cat "$sb/calls.log")"
assert_contains "$log" "progress STATE=running halt=no" "the start is reported"
assert_contains "$log" "progress STATE=interrupted halt=no" "a stop by Google is reported"

"$SCRIPT" render-startup "$sb/startup.sh" --mode full --progress --project example-project-id
bash -n "$sb/startup.sh" && pass "startup with --progress passes bash -n" || fail "startup with --progress bash -n"
startup_txt="$(cat "$sb/startup.sh")"
assert_contains "$startup_txt" "gaia-progress.timer" "startup installs the progress timer"
assert_not_contains "$startup_txt" "example-project-id" "the project's name is not in the bucket name or on the page"
sed -n "/^cat >.usr.local.lib.gaia-progress.py/,/^GAIA_PROGRESS_EOF/p" "$sb/startup.sh" | sed '1d;$d' >"$sb/reporter.py"
cmp -s "$sb/reporter.py" "$ROOT/scripts/gcp_progress.py" && pass "startup carries the reporter unchanged" || fail "startup carries the reporter unchanged"
assert_not_contains "$(cat "$TMP_ROOT/startup-syntax.sh")" "gaia-progress.timer" "no progress page without --progress"

dry_progress="$("$SCRIPT" create --mode full --progress --dry-run 2>&1)"
assert_contains "$dry_progress" "--public-access-prevention" "the page's bucket cannot be made public"
assert_not_contains "$dry_progress" "allUsers" "nobody else is let in"
assert_contains "$dry_progress" "--metadata=gaia-deadline=" "the time limit reaches the page"
set +e
"$SCRIPT" create --mode changes --progress --dry-run >/dev/null 2>&1
changes_rc=$?
set -e
assert_eq "$changes_rc" "2" "--progress is refused with --mode changes"

echo "=== 14. Progress page: what it counts ==="
python3 -I - "$ROOT/scripts/gcp_progress.py" "$sb/page" <<'PY' && pass "the reporter counts files, settings, shares and failures" || fail "the reporter counts files, settings, shares and failures"
import json, os, pathlib, re, subprocess, sys
script, mount = sys.argv[1], pathlib.Path(sys.argv[2])
folder = mount / "run/manifest"
folder.mkdir(parents=True)
(mount / "run/plan.tsv").write_text("".join(f"s{i}\t5\thttp://x/{i}\n" for i in range(200)))
def entry(i, state="done", recipe="new", error=None):
    n = 10 if state == "done" else 0
    (folder / f"s{i}.json").write_text(json.dumps({"section": f"s{i}", "state": state, "recipe": recipe, "finished": 1000 + 30 * i,
        "outputs": [["a", n], ["b", n]], "counts": {"stars": n, "points": n, "events": n, "events_passed": 1}, "error": error}))
def page(mode="full"):
    subprocess.run([sys.executable, "-I", script, "--mount", mount, "--mode", mode, "--out", mount / "p.html"], check=True)
    return json.loads(re.search(r'id="data">(.*?)</script>', (mount / "p.html").read_text(), re.S)[1])
d = page()
assert (d["state"], d["goal"], d["done"], d["per"]) == ("setup", 200, 0, None), d
entry(0, recipe="old")
for i in range(1, 6):
    entry(i)
entry(6, "failed", error="</script><b>x")
(folder / ".s7.json.1.part").write_text("{")
(folder / "s8.json").write_text("{")
d = page()
assert (d["done"], d["outdated"], d["failed"], d["per"], d["output"]) == (5, 1, 1, 30, 100), d
assert d["left_s"] == 195 * 30 and d["errors"] == ["s6: </script><b>x"] and d["counts"]["stars"] == 50, d
entry(6)  # A failed file that later worked must not stay in the cache as failed.
d = page()
assert (d["done"], d["failed"]) == (6, 0), d
assert page("test")["goal"] == 2
(mount / "run/share.txt").write_text("1-2/4")
d = page()
assert (d["goal"], d["done"]) == (100, 3), d
assert d["log"] == "", d
(mount / "setup.log").write_text("".join(f"line {i}\n" for i in range(99)) + "E: no driver\n")
os.environ["GAIA_SETUP_LOG"] = str(mount / "setup.log")
(mount / ".runner-state").write_text("STATE=setup_failed\n")
d = page()
assert d["log"].endswith("line 98\nE: no driver\n") and len(d["log"].splitlines()) == 25, d
PY

echo "=== 15. status uses git safe.directory for root-owned repo ==="
sb="$(make_sandbox status_safe_dir)"
PATH="$sb/bin:$PATH" STUB_LOG="$sb/calls.log" STUB_VM_STATUS="RUNNING" GAIA_STATE_DIR="$sb/state" \
    "$SCRIPT" status --name test-vm --zone europe-north1-a >/dev/null
assert_contains "$(cat "$sb/calls.log")" "git -c safe.directory=/mnt/gaia/astro-research -C /mnt/gaia/astro-research rev-parse --short HEAD" \
    "status passes safe.directory so non-root SSH user reads root-owned repo commit"

echo "=== 16. Automatic restart: when the workflow starts the machine ==="
py=python3
"$py" -c 'import yaml' 2>/dev/null || py="$ROOT/.venv/bin/python"
if "$py" -c 'import yaml' 2>/dev/null; then
    "$py" -I "$ROOT/scripts/test_gcp_auto_restart.py" && pass "the workflow decides right in every case" || fail "the workflow decides right in every case"
else
    echo "SKIP: needs PyYAML"
fi

# Ubuntu's own updates hold a lock at first, or the network fails: the real functions, with each command failing twice.
sb="$(make_sandbox setup_retry)"
for tool in dpkg apt-get curl git; do
    printf '#!/usr/bin/env bash\necho "%s $*" >>"$STUB_LOG"\n[[ $(grep -c "^%s $1" "$STUB_LOG") -gt "${STUB_FAILURES:-2}" ]]\n' "$tool" "$tool" >"$sb/bin/$tool"
done
printf '#!/usr/bin/env bash\nexit 0\n' | tee "$sb/bin/sleep" >"$sb/bin/sh"
chmod +x "$sb/bin/"*
mkdir -p "$sb/apt/sources.list.d"
printf 'Types: deb\nURIs: http://europe-north1.gce.archive.ubuntu.com/ubuntu/\nSuites: noble\n\nURIs: http://security.ubuntu.com/ubuntu\n' \
    >"$sb/apt/sources.list.d/ubuntu.sources"
{
    printf 'set -eEuo pipefail\ntrap "echo setup-error >>\\"\$STUB_LOG\\"" ERR\nREPO_URL=url\nREPO_DIR=%q\n' "$sb/repo"
    sed -n '/^retry() {/,/^# 2\. /p' "$TMP_ROOT/startup-syntax.sh"
    printf 'APT_DIR=%q\n' "$sb/apt"
    printf 'retry install_packages_from_anywhere\nretry install_rust\nretry clone_repo\n'
} >"$sb/setup.sh"
rc=0
PATH="$sb/bin:$PATH" STUB_LOG="$sb/calls.log" bash "$sb/setup.sh" >/dev/null 2>&1 || rc=$?
assert_eq "$rc" "0" "setup gets through when each step fails twice"
assert_not_contains "$(cat "$sb/calls.log")" "setup-error" "a step that works later is no setup failure"
assert_eq "$(grep '^URIs' "$sb/apt/sources.list.d/ubuntu.sources" | tr '\n' ' ')" \
    "URIs: http://archive.ubuntu.com/ubuntu/ URIs: http://security.ubuntu.com/ubuntu " "a failing regional mirror is replaced by Ubuntu's main servers"
assert_eq "$(grep -c '^git clone' "$sb/calls.log")" "3" "the clone is tried again"
: >"$sb/calls.log"
rc=0
PATH="$sb/bin:$PATH" STUB_LOG="$sb/calls.log" STUB_FAILURES=99 bash "$sb/setup.sh" >/dev/null 2>&1 || rc=$?
assert_eq "$rc $(grep -c '^dpkg' "$sb/calls.log")" "1 40" "setup gives up after 20 tries"
assert_contains "$(cat "$sb/calls.log")" "setup-error" "a step that never works is a setup failure"

# The driver: the real function, on a machine that first runs an older kernel than the driver's modules are for.
"$SCRIPT" render-startup "$TMP_ROOT/startup-gpu.sh" --mode full --machine g2-standard-8 --disk-type pd-balanced
bash -n "$TMP_ROOT/startup-gpu.sh" && pass "startup for a GPU passes bash -n" || fail "startup for a GPU bash -n"
assert_contains "$(cat "$TMP_ROOT/startup-gpu.sh")" "USE_GPU=1" "a g2 machine gets the driver"
assert_contains "$(cat "$TMP_ROOT/startup-syntax.sh")" "USE_GPU=0" "other machines do not"
sb="$(make_sandbox gpu)"
printf '#!/usr/bin/env bash\n[[ -f "$STUB_NEW_KERNEL" ]]\n' >"$sb/bin/modprobe"
printf '#!/usr/bin/env bash\necho "GPU 0: NVIDIA L4"\n' >"$sb/bin/nvidia-smi"
chmod +x "$sb/bin/"*
mkdir "$sb/var"
{
    printf 'set -eEuo pipefail\ntrap "echo setup-error >>\\"\$STUB_LOG\\"" ERR\nUSE_GPU=1\n'
    printf 'retry() { "$@"; }\ninstall_packages_from_anywhere() { echo "install $*" >>"$STUB_LOG"; }\n'
    sed -n '/^setup_gpu() {/,/^# 3\. /p' "$TMP_ROOT/startup-gpu.sh" | sed "s|/var/lib|$sb/var|g"
    printf 'echo setup-goes-on >>"$STUB_LOG"\n'
} >"$sb/setup.sh"
gpu_boot() {
    : >"$sb/calls.log"
    PATH="$sb/bin:$PATH" STUB_LOG="$sb/calls.log" STUB_NEW_KERNEL="$sb/new-kernel" bash "$sb/setup.sh" >/dev/null 2>&1 || true
}
gpu_boot
log="$(cat "$sb/calls.log")"
assert_contains "$log" "libnvidia-gl-580-server" "the driver comes with its Vulkan part"
assert_contains "$log" "libegl1" "and with libegl1, without which Vulkan finds no GPU"
assert_contains "$log" "systemctl reboot" "the machine restarts into the driver's kernel"
assert_not_contains "$log" "setup-" "the restart is no setup failure, and setup waits for it"
gpu_boot
assert_contains "$(cat "$sb/calls.log")" "setup-error" "a driver that still does not start is a setup failure"
assert_not_contains "$(cat "$sb/calls.log")" "systemctl reboot" "it restarts only once"
touch "$sb/new-kernel"
gpu_boot
assert_eq "$(cat "$sb/calls.log")" "setup-goes-on" "setup goes on with the driver's kernel, and installs nothing again"

"$SCRIPT" render-runner "$sb/runner.sh" --mode full --machine g2-standard-8
PATH="$sb/bin:$PATH" STUB_LOG="$sb/calls.log" GAIA_MOUNT_DIR="$sb/mnt" GAIA_RETRY_SLEEP=0 "$sb/runner.sh" >/dev/null
assert_contains "$(cat "$sb/calls.log")" "--gpu on" "a GPU machine insists on its GPU"

echo "=== 17. Automatic restart: on, off and setup ==="
sb="$(make_sandbox auto_restart)"
auto() {
    : >"$sb/calls.log"
    PATH="$sb/bin:$PATH" STUB_LOG="$sb/calls.log" GAIA_STATE_DIR="$sb/state" GAIA_CLOUD_RETRY_SLEEP=0 \
        "$SCRIPT" "$@" --name test-vm --zone europe-north1-b 2>&1
}
out="$(auto auto-restart on)"
log="$(cat "$sb/calls.log")"
assert_contains "$out" "Check: The machine is RUNNING. It has never been stopped." "on shows what the check says"
assert_contains "$log" "--permissions=compute.instances.get,compute.instances.start,compute.zoneOperations.list" "its account can only look and start"
assert_contains "$log" 'scheduler jobs create http test-vm-auto-restart' "on creates the schedule"
body="$(sed -n 's/.*--message-body=\(.*\) --oauth.*/\1/p' <<<"$log")"
assert_eq "$(python3 -c 'import json,sys; a=json.loads(json.loads(sys.argv[1])["argument"]); print(a["vm"], a["zone"], len(a))' "$body")" \
    "test-vm europe-north1-b 2" "the schedule names the machine and its zone"
assert_not_contains "$log" "termination-time" "on does not touch the hard stop time"
assert_not_contains "$log" "compute instances start" "on does not start the machine"
STUB_JOB_EXISTS_RC=0 auto auto-restart on >/dev/null
assert_contains "$(cat "$sb/calls.log")" "scheduler jobs update http test-vm-auto-restart" "on again updates the schedule"
set +e
out="$(STUB_WORKFLOW_OUT="FAILED|" auto auto-restart on)"
rc=$?
set -e
assert_eq "$rc" "1" "on fails when its check fails"
assert_contains "$out" "NOT on" "a failed check says so"
assert_not_contains "$(cat "$sb/calls.log")" "scheduler jobs" "nothing is scheduled after a failed check"
STUB_JOB_EXISTS_RC=0 auto auto-restart off >/dev/null
assert_contains "$(cat "$sb/calls.log")" "scheduler jobs delete test-vm-auto-restart" "off removes the schedule"
STUB_JOB_EXISTS_RC=0 auto delete >/dev/null
assert_not_contains "$(cat "$sb/calls.log")" "scheduler jobs delete" "delete alone keeps it, for a new machine with the same name"
STUB_JOB_EXISTS_RC=0 auto delete --delete-disk --force >/dev/null
assert_contains "$(cat "$sb/calls.log")" "scheduler jobs delete test-vm-auto-restart" "delete --delete-disk turns it off"
assert_contains "$(auto auto-restart status)" "off for 'test-vm'" "status says that it is off"

# Google takes the machine back during setup: the real error handler, with a step that fails while the system stops.
for system in stopping running; do
    sb="$(make_sandbox "setup_$system")"
    printf '#!/usr/bin/env bash\n[[ "$1" == is-system-running ]] && echo %s || echo "systemctl $*" >>"$STUB_LOG"\n' "$system" >"$sb/bin/systemctl"
    printf '#!/usr/bin/env bash\nexit 0\n' >"$sb/bin/mountpoint"
    chmod +x "$sb/bin/mountpoint"
    {
        printf '#!/usr/bin/env bash\nset -eEuo pipefail\nMOUNT_DIR=%q\nSTOP_ON_DONE=1\n' "$sb/mnt"
        sed -n "/^on_setup_error() {/,/^trap 'on_setup_error/p" "$TMP_ROOT/startup-syntax.sh"
        echo false
    } >"$sb/setup.sh"
    PATH="$sb/bin:$PATH" STUB_LOG="$sb/calls.log" bash "$sb/setup.sh" >/dev/null 2>&1 || true
done
assert_file_absent "$TMP_ROOT/setup_stopping/mnt/.runner-halt" "setup cut off by Google leaves no halt marker"
assert_not_contains "$(cat "$TMP_ROOT/setup_stopping/calls.log")" "poweroff" "setup cut off by Google does not count as a failure"
assert_file_exists "$TMP_ROOT/setup_running/mnt/.runner-halt" "a real setup failure still halts"
assert_contains "$(cat "$TMP_ROOT/setup_running/calls.log")" "poweroff" "a real setup failure still powers off"

echo ""
printf 'Summary: %d passed, %d failed\n' "$PASS" "$FAIL"
[[ "$FAIL" -eq 0 ]]
