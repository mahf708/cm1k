#!/bin/bash
# build.sh <sp|dp> <name> [extra compiler flags]: build the Fortran oracle with the dump hooks in $CM1PORT/build/<name>
# Source: $CM1_SRC (default: the cm1-ucla submodule of this repo) at 78c10fc, plus cm1dump_78c10fc.patch. CM1_SRC is not changed.
set -e
HERE=/lustre/orion/cli115/proj-shared/mahf708/cm1k/scale/cm1k/oracle; W=${CM1PORT:?}
P=$1; N=$2; X=$3; SRC=${CM1_SRC:-$HERE/../externals/cm1-ucla}; PIN=78c10fc; B=$W/build/$N
case $P in sp|dp) ;; *) echo "first argument: sp or dp"; exit 1;; esac
[ -n "$N" ] || { echo "usage: build.sh <sp|dp> <name>"; exit 1; }
[ -e "$B" ] && { echo "$B exists"; exit 1; }
source "${CM1_ENV:-$HERE/env_cpu.sh}" >/dev/null 2>&1
mkdir -p "$B"; git -C "$SRC" archive $PIN cm1r21.0 | tar -x -C "$B" --strip-components=1
( cd "$B" && git apply --unsafe-paths -p2 "$HERE/cm1dump_78c10fc.patch" 2>/dev/null || patch -s -p2 < "$HERE/cm1dump_78c10fc.patch" ); [ -f "$B/src/cm1dump.F" ]
( cd "$B/src" && patch -p1 < "$HERE/exact_mass.patch" ); cd "$B/src"; python3 "$HERE/set_makefile.py" $P "$X"
rc=0; nice make -k -j ${NPROC:-12} CODE_VERSION=$PIN-oracle-$P > "$B/build.log" 2>&1 || rc=$?
echo "$N rc=$rc log=$B/build.log"; [ $rc = 0 ] || { grep -nE 'Error|\*\*\*' "$B/build.log" | head -20; exit $rc; }
bash "$HERE/replay/build_replay.sh" "$B" morrison turb movesfc rrtmg
