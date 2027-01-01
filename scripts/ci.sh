#!/usr/bin/env bash
# Local CI runner for astro-research.
#
# Also invoked by .github/workflows/ci.yml (whose automatic push/PR triggers are
# currently disabled while GitHub Actions minutes are exhausted). Run this locally
# before pushing or opening a PR:
#
#   ./scripts/ci.sh                  # Clippy, workspace tests, doc links, offline Python parity (if venv ready)
#   ./scripts/ci.sh --release        # Same, running Rust tests in release mode (much faster for eventview)
#   ./scripts/ci.sh --rust-only      # Clippy + Rust tests + doc links only
#   ./scripts/ci.sh --python-only    # Build PyO3 libs + offline Python/astropy parity checks only
#   ./scripts/ci.sh --require-python # Fail instead of skipping if Python validation deps are not installed
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"

RUN_RUST=1
RUN_DOCS=1
RUN_PYTHON=1
REQUIRE_PYTHON="${CI:-false}"
TEST_PROFILE="debug"
PYTHON_BIN=""

usage() {
    sed -n '2,12p' "$0" | sed 's/^# \{0,1\}//'
}

while [[ $# -gt 0 ]]; do
    case "$1" in
        --release) TEST_PROFILE="release" ;;
        --debug) TEST_PROFILE="debug" ;;
        --rust-only|--rust) RUN_RUST=1; RUN_DOCS=1; RUN_PYTHON=0 ;;
        --python-only|--python) RUN_RUST=0; RUN_DOCS=0; RUN_PYTHON=1; REQUIRE_PYTHON="true" ;;
        --no-python) RUN_PYTHON=0 ;;
        --require-python) REQUIRE_PYTHON="true" ;;
        --venv)
            shift
            PYTHON_BIN="$1/bin/python"
            ;;
        -h|--help) usage; exit 0 ;;
        *) echo "Unknown option: $1" >&2; usage >&2; exit 2 ;;
    esac
    shift
done

step() {
    printf '\n==> %s\n' "$1"
}

TOTAL_START=$SECONDS

if [[ "$RUN_RUST" -eq 1 ]]; then
    step "Rust Clippy (workspace, all targets)"
    t0=$SECONDS
    # `!(x > 0.0)` is used intentionally across numerical crates to reject NaNs cleanly.
    cargo clippy --workspace --all-targets -- -D warnings -A clippy::neg_cmp_op_on_partial_ord
    printf '    ok (%ds)\n' "$((SECONDS - t0))"

    step "Rust tests (workspace, ${TEST_PROFILE})"
    t0=$SECONDS
    if [[ "$TEST_PROFILE" == "release" ]]; then
        cargo test --release --workspace
    else
        cargo test --workspace
    fi
    printf '    ok (%ds)\n' "$((SECONDS - t0))"
fi

if [[ "$RUN_DOCS" -eq 1 ]]; then
    step "Documentation link check"
    t0=$SECONDS
    python3 - <<'PY'
import glob, os, re, sys

files = ["README.md"] + sorted(glob.glob("docs/**/*.md", recursive=True))
bad = []
for f in files:
    text = open(f, encoding="utf-8").read()
    for m in re.finditer(r"\[[^\]]+\]\(([^)]+)\)", text):
        target = m.group(1).strip()
        if target.startswith(("http://", "https://", "mailto:", "#")):
            continue
        path = target.split("#", 1)[0]
        if not path:
            continue
        resolved = os.path.normpath(os.path.join(os.path.dirname(f) or ".", path))
        if not os.path.exists(resolved):
            bad.append((f, target, resolved))

if bad:
    for f, target, resolved in bad:
        print(f"BROKEN LINK in {f}: {target} -> {resolved}", file=sys.stderr)
    sys.exit(1)
print(f"Verified relative links across {len(files)} markdown files.")
PY
    printf '    ok (%ds)\n' "$((SECONDS - t0))"
fi

if [[ "$RUN_PYTHON" -eq 1 ]]; then
    step "Offline Python/astropy parity checks"
    if [[ -z "$PYTHON_BIN" ]]; then
        if [[ -x "$ROOT/.venv/bin/python" ]]; then
            PYTHON_BIN="$ROOT/.venv/bin/python"
        elif command -v python3 >/dev/null 2>&1; then
            PYTHON_BIN="$(command -v python3)"
        fi
    fi

    MISSING_PY=0
    if [[ -z "$PYTHON_BIN" ]] || ! "$PYTHON_BIN" -c "import numpy, scipy, astropy, astropy_healpix, photutils" 2>/dev/null; then
        MISSING_PY=1
    fi

    if [[ "$MISSING_PY" -eq 1 ]]; then
        cat >&2 <<'MSG'
    Python validation dependencies (numpy, scipy, astropy, astropy-healpix, photutils) are not installed.
    To enable offline Python parity checks locally:
      ./setup-python
MSG
        if [[ "$REQUIRE_PYTHON" == "true" ]]; then
            exit 1
        fi
        echo "    skipped (pass --require-python to fail when Python deps are missing)"
    else
        t0=$SECONDS
        echo "    Building PyO3 libraries (release)..."
        cargo build --release -p gaiaphot-py -p diffphot-py -p photdata-py

        TMP_PY="$(mktemp -d)"
        trap 'rm -rf "$TMP_PY"' EXIT
        EXT="so"
        if [[ "$(uname -s)" == "Darwin" ]]; then
            EXT="dylib"
        fi
        for lib in gaiaphot diffphot photdata; do
            cp "$ROOT/target/release/lib${lib}.${EXT}" "$TMP_PY/${lib}.so"
        done

        export PYTHONPATH="$TMP_PY:$ROOT/python${PYTHONPATH:+:$PYTHONPATH}"
        echo "    Using Python: $PYTHON_BIN"

        echo "    [1/6] python/validate.py --synthetic"
        "$PYTHON_BIN" "$ROOT/python/validate.py" --synthetic
        echo "    [2/6] python/photdata_validate.py --synthetic"
        "$PYTHON_BIN" "$ROOT/python/photdata_validate.py" --synthetic
        echo "    [3/6] python/diffphot_validate.py --synthetic"
        "$PYTHON_BIN" "$ROOT/python/diffphot_validate.py" --synthetic
        echo "    [4/6] python/lens_validate.py --fast"
        "$PYTHON_BIN" "$ROOT/python/lens_validate.py" --fast
        echo "    [5/6] python/anomalous_lens_sim.py --verify"
        "$PYTHON_BIN" "$ROOT/python/anomalous_lens_sim.py" --verify
        echo "    [6/6] python/visuals/test_visuals.py"
        "$PYTHON_BIN" "$ROOT/python/visuals/test_visuals.py"

        printf '    ok (%ds)\n' "$((SECONDS - t0))"
    fi
fi

printf '\nAll selected CI checks passed in %ds.\n' "$((SECONDS - TOTAL_START))"
