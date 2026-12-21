#!/bin/bash
# rrun.sh <case dir> <bomex|rico|dyn|dynz|supercell|ss11> <build> <ranks> <steps> <routines|-> <routine steps|-> [state steps|-] [stage steps]
# Example, the RICO cloudy window: rrun.sh rico_sp_n64 rico oracle_sp 64 2980 morrison 2881,2890,2930,2980 2880,2881,2890,2980 2881,2890,2980
# The dry BOMEX reference: rrun.sh ref_sp_n16 bomex oracle_sp 16 100 - - 0,1,10,100
# One run from t=0 with fixed dt (BOMEX 3 s, RICO 5 s). Output in ${RUNDIR:-$CM1PORT/runs/routine}/<case dir>.
# supercell: the stock 120 x 120 x 40, 1 km storm with Morrison ice, changed to periodic sides, no domain motion and the LES cases'
# advection and Morrison options (ihail=0: graupel, not hail; ndcnst stays 250). EXTRA="name=value ...": more namelist changes.
# radopt=2 in EXTRA: the RRTMG tables are copied from $RRTMG_DATA (default: the files of the model; a DP build needs 8-byte ones).
# ss11: the Sandu and Stevens (2011) transition case (Seifert-Beheng rain, RRTMG, imove=1, sfcmodel=3, base state and radiation
# background from input_sounding) on a small coarse grid: 64 x 64 x 160, 100 m x 20 m, top 3.2 km, dt 3 s, no hf output.
# dyn: BOMEX sounding and forcing with subgrid turbulence, surface and microphysics off, plus a warm bubble and random
# perturbations, so only the dynamics run. dynz: dyn on a stretched vertical grid (top 2980 m: the sounding stops at 3000 m).
W=${CM1PORT:-/pscratch/sd/m/mahf708/cm1port}; R=${RUNDIR:-$W/runs/routine}; U=${CM1_UCLA:-$W/cm1-ucla}   # CM1_UCLA: a checkout of another version
case $2 in bomex|dyn|dynz) C=les_ShallowCu; DT=3;; rico) C=les_ShallowCuPrecip; DT=5;; supercell) C=supercell; DT=6;; ss11) C=les_SCT_SS11; DT=3;; *) exit 1;; esac
C=$U/cm1r21.0/run/config_files/$C; T=$(( $5 * DT )).0
d=$R/$1; [ -e $d ] && { echo "$1 exists, skipped"; exit 1; }; mkdir -p $d/dump; cd $d; cp $U/cm1r21.0/run/config_files/les_ShallowCu/LANDUSE.TBL .; [ $2 = ss11 ] && cp $C/input_sounding .
sed -E -e 's/^( adapt_dt *= *)1,/\10,/' -e "s/^( timax *= *)[0-9.]+,/\1$T,/" -e "s/^( tapfrq *= *)[0-9.]+,/\1$T,/" -e "s/^( rstfrq *= *)[-0-9.]+,/\1$T,/" -e "s/^( ppnode *= *)[0-9]+,/\1$4,/" $C/namelist.input > namelist.input
diff $C/namelist.input namelist.input > namelist.diff
[ $(grep -c '^>' namelist.diff) -ge 3 ] && grep -q "^ *timax *= *$T," namelist.input && grep -qE '^ *adapt_dt *= *0,' namelist.input && grep -qE "^ *ppnode *= *$4," namelist.input || { echo "$1 namelist edit failed"; exit 1; }
set_nl() { grep -qE "^ *$1 *=" namelist.input || { echo "no $1"; exit 1; }; sed -i -E "s/^( *$1 *=) *[^,]*,/\1 $2,/" namelist.input; }
case $2 in dyn*) for kv in cm1setup=0 sgsmodel=0 sfcmodel=0 oceanmodel=0 isfcflx=0 set_flx=0 set_ust=0 bbc=1 ptype=0 iinit=1 horizturb=0; do set_nl ${kv%=*} ${kv#*=}; done;; esac
[ $2 = dynz ] && for kv in stretch_z=1 nz=56 ztop=2980.0 str_bot=1000.0 str_top=2500.0 dz_bot=40.0 dz_top=80.0; do set_nl ${kv%=*} ${kv#*=}; done
[ $2 = supercell ] && for kv in wbc=1 ebc=1 sbc=1 nbc=1 imove=0 umove=0.0 vmove=0.0 advwenov=2 idiss=0 ihail=0 iautoc=0 output_format=2 restart_format=2; do set_nl ${kv%=*} ${kv#*=}; done
grep -qE '^ *irain *=' namelist.input || sed -i -E '/^ *ihail *=/a\ irain     =  0,' namelist.input   # (0 is the default)
[ $2 = ss11 ] && for kv in dtl=3.0 nx=64 ny=64 nz=160 dx=100.0 dy=100.0 dz=20.0 stretch_z=0 ztop=3200.0 zd=2500.0 hifrqfrq=-600.0; do set_nl ${kv%=*} ${kv#*=}; done
for kv in $EXTRA; do set_nl ${kv%=*} ${kv#*=}; done
for kv in $ADD11; do sed -i -E "/^ *second *=/a\\ ${kv%=*} = ${kv#*=}," namelist.input; done   # new &param11 entries, e.g. ADD11="rad_full_sun=1" (cm1-ucla e640474)
grep -qE '^ *radopt *= *2' namelist.input && cp ${RRTMG_DATA:-$U/cm1r21.0/run}/RRTMG_[LS]W_DATA .
diff $C/namelist.input namelist.input > namelist.diff
unset CM1_DUMP_ROUTINES CM1_DUMP_ROUTINE_STEPS CM1_DUMP_STAGES CM1_DUMP_EVERY
export CM1_DUMP_DIR=$d/dump CM1_DUMP_STEPS=999999
[ "${6:--}" != - ] && export CM1_DUMP_ROUTINES=$6 CM1_DUMP_ROUTINE_STEPS=$7
[ "${8:--}" != - ] && export CM1_DUMP_STEPS=$8
[ -n "$9" ] && export CM1_DUMP_STAGES=$9
ulimit -c 0; s=$SECONDS
srun --exact -N 1 ${POOL_NODES:+-w $POOL_NODES} -n $4 -c ${CPT:-2} --cpu-bind=cores --mem=${MEM:-100G} $W/build/$3/run/cm1.exe > cm1.log 2>&1
rc=$?; e=$(grep -c 'Program terminated normally' cm1.log); echo "$1 rc=$rc normal_ends=$e wall=$((SECONDS-s))s"; [ $rc = 0 ] && [ $e = $4 ]
