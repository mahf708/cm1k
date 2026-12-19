#!/bin/bash
# rrun.sh <case dir> <bomex|rico|dyn|dynz> <build> <ranks> <steps> <routines|-> <routine steps|-> [state steps|-] [stage steps]
# Example, the RICO cloudy window: rrun.sh rico_sp_n64 rico oracle_sp 64 2980 morrison 2881,2890,2930,2980 2880,2881,2890,2980 2881,2890,2980
# The dry BOMEX reference: rrun.sh ref_sp_n16 bomex oracle_sp 16 100 - - 0,1,10,100
# One run from t=0 with fixed dt (BOMEX 3 s, RICO 5 s). Output in ${RUNDIR:-$CM1PORT/runs/routine}/<case dir>.
# dyn: BOMEX sounding and forcing with subgrid turbulence, surface and microphysics off, plus a warm bubble and random
# perturbations, so only the dynamics run. dynz: dyn on a stretched vertical grid (top 2980 m: the sounding stops at 3000 m).
W=${CM1PORT:-/pscratch/sd/m/mahf708/cm1port}; R=${RUNDIR:-$W/runs/routine}
case $2 in bomex|dyn|dynz) C=les_ShallowCu; DT=3;; rico) C=les_ShallowCuPrecip; DT=5;; *) exit 1;; esac
C=$W/cm1-ucla/cm1r21.0/run/config_files/$C; T=$(( $5 * DT )).0
d=$R/$1; [ -e $d ] && { echo "$1 exists, skipped"; exit 1; }; mkdir -p $d/dump; cd $d; cp $C/LANDUSE.TBL .
sed -E -e 's/^( adapt_dt *= *)1,/\10,/' -e "s/^( timax *= *)[0-9.]+,/\1$T,/" -e "s/^( tapfrq *= *)[0-9.]+,/\1$T,/" -e "s/^( rstfrq *= *)[0-9.]+,/\1$T,/" -e "s/^( ppnode *= *)[0-9]+,/\1$4,/" $C/namelist.input > namelist.input
diff $C/namelist.input namelist.input > namelist.diff
[ $(grep -c '^>' namelist.diff) = 5 ] || { echo "$1 namelist edit failed"; exit 1; }
set_nl() { grep -qE "^ *$1 *=" namelist.input || { echo "no $1"; exit 1; }; sed -i -E "s/^( *$1 *=) *[^,]*,/\1 $2,/" namelist.input; }
case $2 in dyn*) for kv in cm1setup=0 sgsmodel=0 sfcmodel=0 oceanmodel=0 isfcflx=0 set_flx=0 set_ust=0 bbc=1 ptype=0 iinit=1 horizturb=0; do set_nl ${kv%=*} ${kv#*=}; done;; esac
[ $2 = dynz ] && for kv in stretch_z=1 nz=56 ztop=2980.0 str_bot=1000.0 str_top=2500.0 dz_bot=40.0 dz_top=80.0; do set_nl ${kv%=*} ${kv#*=}; done
diff $C/namelist.input namelist.input > namelist.diff
unset CM1_DUMP_ROUTINES CM1_DUMP_ROUTINE_STEPS CM1_DUMP_STAGES CM1_DUMP_EVERY
export CM1_DUMP_DIR=$d/dump CM1_DUMP_STEPS=999999
[ "${6:--}" != - ] && export CM1_DUMP_ROUTINES=$6 CM1_DUMP_ROUTINE_STEPS=$7
[ "${8:--}" != - ] && export CM1_DUMP_STEPS=$8
[ -n "$9" ] && export CM1_DUMP_STAGES=$9
ulimit -c 0; s=$SECONDS
srun --exact -N 1 ${POOL_NODES:+-w $POOL_NODES} -n $4 -c 2 --cpu-bind=cores --mem=${MEM:-100G} $W/build/$3/run/cm1.exe > cm1.log 2>&1
rc=$?; e=$(grep -c 'Program terminated normally' cm1.log); echo "$1 rc=$rc normal_ends=$e wall=$((SECONDS-s))s"; [ $rc = 0 ] && [ $e = $4 ]
