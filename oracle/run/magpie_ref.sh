#!/bin/bash
# magpie_ref.sh <out dir> <fortran exe> <ranks> <steps> <dt> <state steps|-> [stage steps] [name=value ...]
# A small Fortran run of the MAGPIE composite case (testcase = 17), with dumps for cm1k_validate. The case files are unpublished:
# $MAGPIE_DIR is a directory with namelist.input, input_sounding, input_grid_z, lsforce_tv.dat, lsnudge_tv.dat and lsnudge_tv_rate.dat
# (docs/MAGPIE.md: whom to ask). The output holds profiles of the case, so <out dir> must be private too: the script refuses a directory
# in a git repository and creates it readable by you alone.
# Grid 32 x 32 (NX, NY) with the levels of the case, fixed time step, no high-frequency output, serial output files. More namelist changes
# after the stage steps ("-" for none); +name=value adds a line to &param2. $CM1_RUN: a directory with LANDUSE.TBL and RRTMG_[LS]W_DATA (dp: 8-byte tables, oracle/rrtmg_tables_dp.py).
# FILES: another directory whose files replace those of $MAGPIE_DIR (tests with altered
# forcing); sst_tv.dat among them switches do_sst_tv on. LAUNCH: default "mpirun -n".
# RESTART: an earlier <out dir>, to continue it from restart file number IRST.
set -e
[ $# -ge 6 ] || { sed -n 2,11p "$0"; exit 1; }
d=$1; exe=$(realpath "$2"); np=$3; steps=$4; dt=$5; st=$6; sg=${7:--}; shift 6; [ $# -gt 0 ] && shift
for f in namelist.input input_sounding input_grid_z lsforce_tv.dat lsnudge_tv.dat lsnudge_tv_rate.dat; do
  [ -r "$MAGPIE_DIR/$f" ] || { echo "no $f in MAGPIE_DIR='$MAGPIE_DIR' (unpublished: see docs/MAGPIE.md)"; exit 1; }; done
[ -e "$d" ] && { echo "$d exists"; exit 1; }
umask 077; mkdir -p "$d/dump"
git -C "$d" rev-parse --is-inside-work-tree > /dev/null 2>&1 && { echo "$d is in a git repository: choose another place"; exit 1; }
cd "$d"
cp "$MAGPIE_DIR"/{namelist.input,input_sounding,input_grid_z,lsforce_tv.dat,lsnudge_tv.dat,lsnudge_tv_rate.dat} .
[ -n "$FILES" ] && cp "$FILES"/* .
cp "$CM1_RUN"/LANDUSE.TBL "$CM1_RUN"/RRTMG_LW_DATA "$CM1_RUN"/RRTMG_SW_DATA .; chmod u+w ./*
T=$(python3 -c "print(float($steps*$dt))")
set_nl() { [ "$(grep -cE "^ *$1 *=" namelist.input)" = 1 ] || { echo "namelist.input: no single line for $1"; exit 1; }; sed -i -E "s/^( *$1 *=) *[^,]*,/\1 $2,/" namelist.input; }
for kv in nx=${NX:-32} ny=${NY:-32} ppnode=$np adapt_dt=0 dtl=$dt timax=$T run_time=-999.9 tapfrq=$T rstfrq=$T hifrqfrq=-600.0 output_filetype=1 restart_filetype=2 "$@"; do
  case $kv in +*) kv=${kv#+}; sed -i -E "/^ *testcase *=/a\\ ${kv%%=*} = ${kv#*=}," namelist.input;; *) set_nl "${kv%%=*}" "${kv#*=}";; esac; done
[ -f sst_tv.dat ] && sed -i -E '/^ *do_lsnudge_tv *=/a\ do_sst_tv = .true.,' namelist.input
if [ -n "$RESTART" ]; then set_nl irst 1; set_nl rstnum "$IRST"; cp "$RESTART"/cm1rst_* .; fi
export CM1_DUMP_DIR=$PWD/dump CM1_DUMP_STEPS=999999; unset CM1_DUMP_STAGES
[ "$st" != - ] && export CM1_DUMP_STEPS=$st; [ "$sg" != - ] && export CM1_DUMP_STAGES=$sg
rc=0; ${LAUNCH:-mpirun -n} "$np" "$exe" > cm1.log 2>&1 || rc=$?
e=$(grep -c 'Program terminated normally' cm1.log || true); echo "$(basename "$d") rc=$rc normal_ends=$e"
[ $rc = 0 ] && [ "$e" -ge 1 ]
