#!/bin/bash
# dycoms_ref.sh <rf01|rf02> <out dir> <fortran exe> <ranks> <steps> <dt> <state steps|-> [stage steps|-] [name=value ...]
# A small Fortran run of DYCOMS-II RF01 (testcase 4) or RF02 (testcase 5), with dumps for cm1k_validate. The case files come from
# $CM1_SRC/run/config_files (default externals/cm1-ucla/cm1r21.0). Grid 32 x 32 (NX, NY) with the levels of the case, fixed time
# step, netCDF output. More namelist changes after the stage steps. LAUNCH: default "mpirun -n".
# RESTART: an earlier <out dir>, to continue it from restart file number IRST.
set -e
[ $# -ge 7 ] || { sed -n 2,7p "$0"; exit 1; }
case $1 in rf01) c=les_StratoCuNoPrecip;; rf02) c=les_StratoCuDrizzle;; *) echo "first argument: rf01 or rf02"; exit 1;; esac
src=${CM1_SRC:-$(cd "$(dirname "$0")/../.." && pwd)/externals/cm1-ucla/cm1r21.0}/run/config_files/$c
d=$2; exe=$(realpath "$3"); np=$4; steps=$5; dt=$6; st=$7; sg=${8:--}; shift 7; [ $# -gt 0 ] && shift
[ -r "$src/namelist.input" ] || { echo "no case files in $src"; exit 1; }
[ -e "$d" ] && { echo "$d exists"; exit 1; }
mkdir -p "$d/dump"; cd "$d"; cp "$src"/* .; chmod u+w ./*
T=$(python3 -c "print(float($steps*$dt))")
set_nl() { [ "$(grep -cE "^ *$1 *=" namelist.input)" = 1 ] || { echo "namelist.input: no single line for $1"; exit 1; }; sed -i -E "s/^( *$1 *=) *[^,]*,/\1 $2,/" namelist.input; }
for kv in nx=${NX:-32} ny=${NY:-32} ppnode=$np adapt_dt=0 dtl=$dt timax=$T tapfrq=$T rstfrq=$T output_format=2 output_filetype=1 restart_format=2 restart_filetype=2 "$@"; do
  set_nl "${kv%%=*}" "${kv#*=}"; done
if [ -n "$RESTART" ]; then set_nl irst 1; set_nl rstnum "${IRST:?}"; cp "$RESTART"/cm1rst_* .; fi
export CM1_DUMP_DIR=$PWD/dump CM1_DUMP_STEPS=999999; unset CM1_DUMP_STAGES
[ "$st" != - ] && export CM1_DUMP_STEPS=$st; [ "$sg" != - ] && export CM1_DUMP_STAGES=$sg
rc=0; ${LAUNCH:-mpirun -n} "$np" "$exe" > cm1.log 2>&1 || rc=$?
e=$(grep -c 'Program terminated normally' cm1.log || true); echo "$(basename "$d") rc=$rc normal_ends=$e"
[ $rc = 0 ] && [ "$e" -ge 1 ]
