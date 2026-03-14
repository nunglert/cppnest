#!/bin/bash
# Smoke tests for MPI binaries.
# Usage: bash test/smoke/test_mpi.sh [build_dir] [num_procs]
#
# Must be run where MPI is available (e.g. compute node).
# Number of MPI ranks must match the number of pressure values (default: 2).
# Binaries that don't exist are skipped.
# Exits non-zero if any executed test fails.

set -uo pipefail

BUILDDIR="${1:-build/src}"
NP="${2:-2}"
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
    if mpirun --oversubscribe -np "$NP" "$binary" "$@"; then
        echo "--- PASSED: $name ---"
        ((PASS++))
    else
        echo "--- FAILED: $name (exit code $?) ---"
        ((FAIL++))
    fi
    echo ""
}

# --- run_jagla_replicas_MPI with Jagla potential ---
run_test "run_jagla_replicas_MPI (Jagla)" "$BUILDDIR/run_jagla_replicas_MPI" \
    --n_atoms 4 --n_walkers 10 --n_iterations 10 \
    --pressures "0.0,1.0" --potential_model Jagla \
    --working_dir "$TMPDIR"

# --- run_jagla_replicas_MPI with LJ potential ---
run_test "run_jagla_replicas_MPI (LJ)" "$BUILDDIR/run_jagla_replicas_MPI" \
    --n_atoms 4 --n_walkers 10 --n_iterations 10 \
    --pressures "0.0,1.0" --potential_model LJ \
    --working_dir "$TMPDIR"

# --- run_rejection_replicas_MPI with Toy model ---
run_test "run_rejection_replicas_MPI (Toy)" "$BUILDDIR/run_rejection_replicas_MPI" \
    --n_walkers 10 --n_iterations 10 \
    --pressures "0.0,1.0" \
    --working_dir "$TMPDIR"

# --- Summary ---
echo "=============================="
echo "PASSED: $PASS  FAILED: $FAIL  SKIPPED: $SKIP"
echo "=============================="

if [ "$FAIL" -gt 0 ]; then
    exit 1
fi
