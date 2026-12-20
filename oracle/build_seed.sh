#!/bin/bash
# build_seed.sh <sp|dp> <name>: the Fortran model without dump hooks, plus the ensemble seed hook (cm1seed.patch), in $CM1PORT/build/<name>.
# CM1_SEED_MEMBER=1,2,... at run time changes the random initial perturbation; unset or 0 gives the stock model's results.
# Source: $CM1_SRC (default: the cm1-ucla submodule of this repo) at 78c10fc. CM1_SRC is not changed.
set -e
HERE=$(cd "$(dirname "$0")" && pwd); W=${CM1PORT:-/pscratch/sd/m/mahf708/cm1port}
P=$1; N=$2; SRC=${CM1_SRC:-$HERE/../externals/cm1-ucla}; PIN=78c10fc; B=$W/build/$N
case $P in sp|dp) ;; *) echo "first argument: sp or dp"; exit 1;; esac
[ -n "$N" ] || { echo "usage: build_seed.sh <sp|dp> <name>"; exit 1; }
[ -e "$B" ] && { echo "$B exists"; exit 1; }
source "${CM1_ENV:-$HERE/env_cpu.sh}" >/dev/null 2>&1
mkdir -p "$B"; git -C "$SRC" archive $PIN cm1r21.0 | tar -x -C "$B" --strip-components=1
( cd "$B" && patch -s -p2 < "$HERE/cm1seed.patch" ); grep -q CM1_SEED_MEMBER "$B/src/init3d.F"
cd "$B/src"; python3 "$HERE/set_makefile.py" $P
rc=0; nice make -k -j ${NPROC:-12} CODE_VERSION=$PIN-seed-$P > "$B/build.log" 2>&1 || rc=$?
echo "$N rc=$rc log=$B/build.log"; [ $rc = 0 ] || { grep -nE 'Error|\*\*\*' "$B/build.log" | head -20; exit $rc; }
