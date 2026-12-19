#!/usr/bin/env bash
# Run cm1k's ctest suite from a (GPU) build tree and write a short report.
#
#   scripts/gpu/gpu_check.sh BUILD_DIR OUT_DIR
#
# Writes OUT_DIR/report.md (GPU, Kokkos configuration, test summary) and
# OUT_DIR/ctest.log. Exit status is ctest's. Runs on any machine; on Modal it
# is called by scripts/gpu/modal_ctest.py.
set -uo pipefail

[ $# -eq 2 ] || { echo "usage: gpu_check.sh BUILD_DIR OUT_DIR" >&2; exit 2; }
build=$(cd "$1" && pwd)
mkdir -p "$2"
out=$(cd "$2" && pwd)
# EKAT launches every test through mpiexec; containers run as root.
export OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1
export OMPI_MCA_rmaps_base_oversubscribe=1

report="$out/report.md"
{
  echo "### cm1k ctest on $(nvidia-smi --query-gpu=name,driver_version --format=csv,noheader 2>/dev/null || echo 'no NVIDIA GPU')"
  echo
  echo '```'
  grep -E '^(Kokkos_ENABLE_CUDA|Kokkos_ARCH_[A-Z0-9_]+|CM1K_DOUBLE_PRECISION|CMAKE_BUILD_TYPE):' "$build/CMakeCache.txt" | grep -v ':BOOL=OFF$' || true
  echo '```'
  echo
} | tee "$report"

(cd "$build" && ctest --output-on-failure --timeout 900 >"$out/ctest.log" 2>&1)
rc=$?
{
  echo '```'
  grep -E "Test +#|tests passed|tests failed|\*\*\*" "$out/ctest.log" || tail -n 30 "$out/ctest.log"
  echo '```'
} | tee -a "$report"
[ $rc -ne 0 ] && tail -n 80 "$out/ctest.log"
exit $rc
