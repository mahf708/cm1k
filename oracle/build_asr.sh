#!/bin/bash
# build_asr.sh <sp|dp> <build dir>: build the Fortran with testcase 17 (MAGPIE) and the dump hooks, from a clone of the private
# repository mchinita/cm1-ucla in $CM1_ASR_SRC, at $CM1_ASR_PIN (default b72a59e; CM1_ASR_CPs at 495464c works too). The clone is not changed. The build directory
# holds private code: put it where only you can read it. dp: with the exact sums of cm1k (exact_mass.patch and the domain means).
# FC: the MPI compiler (default ftn); NETCDF_DIR: netCDF with Fortran; NPROC.
set -e
HERE=$(cd "$(dirname "$0")" && pwd); P=$1; B=$2; PIN=${CM1_ASR_PIN:-b72a59e}
case $P in sp) X=;; dp) X=exact;; *) echo "first argument: sp or dp"; exit 1;; esac
[ -n "$B" ] && [ ! -e "$B" ] || { echo "usage: build_asr.sh <sp|dp> <new build dir>"; exit 1; }
[ -d "$CM1_ASR_SRC/.git" ] || { echo "set CM1_ASR_SRC to a clone of mchinita/cm1-ucla (private: ask its owner for access)"; exit 1; }
umask 077; mkdir -p "$B"
git -C "$CM1_ASR_SRC" archive $PIN cm1r21.0/src | tar -x -C "$B" --strip-components=1; mkdir -p "$B/run"
python3 "$HERE/asr_hooks.py" "$B/src" $X
cd "$B/src"; python3 "$HERE/set_makefile.py" $P
nice make -j ${NPROC:-4} FC="${FC:-ftn}" NETCDF="${NETCDF_DIR:-/usr}" CODE_VERSION=$PIN-oracle-$P > "$B/build.log" 2>&1 || { grep -nE 'Error|\*\*\*' "$B/build.log" | head; exit 1; }
ls -l "$B/run/cm1.exe"
