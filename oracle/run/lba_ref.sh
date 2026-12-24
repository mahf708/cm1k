#!/bin/bash
# lba_ref.sh <out dir> <fortran exe> <ranks> <steps> <dt> <state steps|-> [stage steps] [name=value ...]
# A small Fortran run of the LBA case (testcase = 20), with dumps for cm1k_validate. $LBA_DIR: cm1-ucla's run/config_files/les_LBA
# (namelist.input, input_sounding, lsnudge_0001.dat). The case has no input_grid_z: scripts/deepening/levels.py makes one.
# Grid 32 x 32 (NX, NY), fixed time step, no high-frequency output, serial output files. More namelist changes after the stage steps
# ("-" for none). $CM1_RUN: a directory with LANDUSE.TBL and RRTMG_[LS]W_DATA (dp: 8-byte tables, oracle/rrtmg_tables_dp.py).
# LEVELS: arguments for levels.py (then change nz too). FILES: a directory whose files replace those of $LBA_DIR. LAUNCH: default "mpirun -n".
set -e
[ $# -ge 6 ] || { sed -n 2,7p "$0"; exit 1; }
here=$(cd "$(dirname "$0")" && pwd)
d=$1; exe=$(realpath "$2"); np=$3; steps=$4; dt=$5; st=$6; sg=${7:--}; shift 6; [ $# -gt 0 ] && shift
[ -e "$d" ] && { echo "$d exists"; exit 1; }
mkdir -p "$d/dump"; cd "$d"
cp "$LBA_DIR"/{namelist.input,input_sounding,lsnudge_0001.dat} "$CM1_RUN"/LANDUSE.TBL .
for f in RRTMG_LW_DATA RRTMG_SW_DATA; do [ -r "$CM1_RUN/$f" ] && cp "$CM1_RUN/$f" .; done
[ -n "$FILES" ] && cp "$FILES"/* .
chmod u+w ./*
python3 "$here/../../scripts/deepening/levels.py" $LEVELS > input_grid_z
T=$(python3 -c "print(float($steps*$dt))")
for kv in nx=${NX:-32} ny=${NY:-32} ppnode=$np adapt_dt=0 dtl=$dt timax=$T run_time=-999.9 tapfrq=$T rstfrq=$T hifrqfrq=-600.0 output_filetype=1 restart_filetype=2 "$@"; do
  [ "$(grep -cE "^ *${kv%%=*} *=" namelist.input)" = 1 ] || { echo "namelist.input: no single line for ${kv%%=*}"; exit 1; }
  sed -i -E "s/^( *${kv%%=*} *=) *[^,]*,/\1 ${kv#*=},/" namelist.input
done
export CM1_DUMP_DIR=$PWD/dump CM1_DUMP_STEPS=999999; unset CM1_DUMP_STAGES
[ "$st" != - ] && export CM1_DUMP_STEPS=$st; [ "$sg" != - ] && export CM1_DUMP_STAGES=$sg
rc=0; ${LAUNCH:-mpirun -n} "$np" "$exe" > cm1.log 2>&1 || rc=$?
e=$(grep -c 'Program terminated normally' cm1.log || true); echo "$(basename "$d") rc=$rc normal_ends=$e"
[ $rc = 0 ] && [ "$e" -ge 1 ]
