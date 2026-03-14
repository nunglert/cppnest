#!/bin/bash
# Smoke tests for non-MPI binaries.
# Usage: bash test/smoke/test_local.sh [build_dir]
#
# Runs each local binary with minimal parameters to verify it completes
# without crashing. Binaries that don't exist are skipped.
# Exits non-zero if any executed test fails.

set -uo pipefail

BUILDDIR="${1:-build/src}"
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
TESTDATA="${SCRIPT_DIR}/../data/dump/si.energies"
TMPDIR=$(mktemp -d)
trap "rm -rf $TMPDIR" EXIT

PASS=0
FAIL=0
SKIP=0

run_test() {
    local name="$1"
    local binary="$2"
    shift 2

    echo "=== $name ==="
    if [ ! -x "$binary" ]; then
        echo "--- SKIPPED: $binary not found ---"
        ((SKIP++))
        echo ""
        return
    fi
    if "$binary" "$@"; then
        echo "--- PASSED: $name ---"
        ((PASS++))
    else
        echo "--- FAILED: $name (exit code $?) ---"
        ((FAIL++))
    fi
    echo ""
}

# --- run_jagla with Jagla potential ---
run_test "run_jagla (Jagla)" "$BUILDDIR/run_jagla" \
    --n_atoms 4 --n_walkers 10 --n_iterations 10 \
    --potential_model Jagla --working_dir "$TMPDIR"

# --- run_jagla with LJ potential ---
run_test "run_jagla (LJ)" "$BUILDDIR/run_jagla" \
    --n_atoms 4 --n_walkers 10 --n_iterations 10 \
    --potential_model LJ --working_dir "$TMPDIR"

# --- run_analyse ---
if [ -f "$TESTDATA" ]; then
    run_test "run_analyse" "$BUILDDIR/run_analyse" \
        "$TESTDATA" --T_min 0.1 --dT 0.1 --n_T 10
else
    echo "=== run_analyse ==="
    echo "--- SKIPPED: test data not found at $TESTDATA ---"
    ((SKIP++))
    echo ""
fi

# --- Summary ---
echo "=============================="
echo "PASSED: $PASS  FAILED: $FAIL  SKIPPED: $SKIP"
echo "=============================="

if [ "$FAIL" -gt 0 ]; then
    exit 1
fi
