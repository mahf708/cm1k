#!/bin/bash
#SBATCH -A cli115 -p batch -q normal -N 5 -t 00:45:00 -S 0 -J val18
#SBATCH -o /lustre/orion/cli115/proj-shared/mahf708/cm1k/scale/logs/%x.%j.log
# Main with PR 18 on Frontier. Node 1: unit tests, three times in each precision. Nodes 2 and 3: the Fortran in double precision with the exact dry-mass
# sum (oracle/exact_mass.patch). Node 4: cm1k in double against it, every bit (--tol 0). Node 5: single precision against the stock Fortran, restarts.
F=/lustre/orion/cli115/proj-shared/mahf708/cm1k; S=$F/scale; W=$F; V=$S/runs/val_$SLURM_JOB_ID; mkdir -p $V; cd $V; H=($(scontrol show hostnames)); date
export CM1PORT=$S/oracle RUNDIR=$V/fortran CPT=1 MEM=100G CM1K_RRTMG_DATA_DIR=$S/cm1k/tests/radiation/data RRTMG_DATA=$V/rrtmg_dp; mkdir -p $RUNDIR $RRTMG_DATA
PY=/opt/cray/pe/python/3.11.7/bin/python3; O=$S/cm1k/oracle; G="--gpus-per-task=1 --gpu-bind=closest"; C=$F/cm1-ucla/cm1r21.0/run/config_files; R=$F/runs/cloudy_ref; D=$F/runs/routine
$PY $O/rrtmg_tables_dp.py $F/cm1-ucla/cm1r21.0/run $RRTMG_DATA
hip() { source $S/cm1k/scripts/frontier/env.sh >/dev/null 2>&1; }
ora() { ( source $O/env_frontier.sh >/dev/null 2>&1; bash $O/run/rrun.sh "$@" ); }
asm() { local o=$V/one/$1; mkdir -p $o/dump; cp $RUNDIR/$1/{namelist.input,LANDUSE.TBL} $o/; sed -i -E 's/^( ppnode *= *)[0-9]+,/\11,/' $o/namelist.input    # a one-rank case
  srun --exact -N 1 -w $2 -n 1 -c 4 --mem=60G env NPAR=4 $PY $O/globaldump.py $RUNDIR/$1/dump $o/dump > $V/$1.asm.log 2>&1 || echo "asm $1 failed"; }
val() { local p=$1 w=$2 n=$3 l=$4 rc; shift 4; ( hip; srun --exact -N 1 -w $w -n $n -c 1 --mem=30G $G $S/build_pr18_$p/tests/validation/cm1k_validate "$@" ) > $V/$l.log 2>&1 < /dev/null; rc=$?
  echo "$(date +%T) $l rc=$rc $(grep -E '^(PASS|FAIL)' $V/$l.log) identical $(grep -c 'identical$' $V/$l.log) of $(grep -c 'max|ref|' $V/$l.log)"; }
for p in sp dp; do ( hip; cd $S/build_pr18_$p; sed -E "s/srun (-N 1 -w [^ ]+ --mem=20G )?-n/srun -N 1 -w ${H[0]} --mem=20G -n/" -i $(find tests -name CTestTestfile.cmake)
  for i in 1 2 3; do ctest -j 4 --timeout 400 --output-on-failure > $V/ctest_${p}_$i.log 2>&1; echo "$(date +%T) ctest $p $i rc=$?: $(grep 'tests passed' $V/ctest_${p}_$i.log)"; done ) & done
g=${H[3]}; export POOL_NODES=${H[1]}
for k in dyn dynz bomex rico; do ( ora $k $k exact_dp 1 100 - - 0,1,2,9,10,99,100 1,2,10,100; d=$RUNDIR/$k
  val dp $g 1 dp_$k.stages $d stages 1 2 10 100 --tol 0; val dp $g 1 dp_$k.init $d init --tol 0; val dp $g 1 dp_$k.run $d run 1 10 100 --init --tol 0 ) & done
( ora c_bomex bomex exact_dp 12 1300 - - 0,1200,1201,1209,1210,1299,1300 1201,1210,1300; asm c_bomex $g; d=$V/one/c_bomex
  val dp $g 1 dp_c_bomex.stages $d stages 1201 1210 1300 --tol 0; for n in 1 4; do val dp $g $n dp_c_bomex.run$n $d run 1200 1300 --init --tol 0; done ) &
( ora c_super supercell exact_dp 4 900 - - 0,224,225,299,300,599,600,899,900 225,300,600,900; asm c_super $g; val dp $g 1 dp_c_super.stages $V/one/c_super stages 225 300 600 900 --tol 0 ) &
( export POOL_NODES=${H[2]}; ora c_rico rico exact_dp 44 2980 - - 0,2880,2881,2889,2890,2979,2980 2881,2890,2980; asm c_rico $g; d=$V/one/c_rico
  val dp $g 1 dp_c_rico.stages $d stages 2881 2890 2980 --tol 0; for n in 1 4; do val dp $g $n dp_c_rico.run$n $d run 2880 2980 --init --tol 0; done ) &
( export EXTRA="radopt=2 dtrad=60.0 ctrlat=18.0 ctrlon=-61.5 year=2004 month=12 day=20 hour=21 minute=0 second=0"; ora sunset rico exact_dp 16 390 - - 0,1,361,373,385; asm sunset $g   # RRTMG at sunset
  for n in 1 4; do val dp $g $n dp_sunset.run$n $V/one/sunset run 1 361 373 385 --init --tol 0; done ) &
s=${H[4]}; ( val sp $s 1 sp_c_bomex.stages $R/c_bomex_sp stages 1201 1210 1300 --tol 0 & val sp $s 1 sp_c_rico.stages $R/c_rico_sp stages 2881 2890 2980 --tol 0 & val sp $s 1 sp_c_super.stages $R/c_super_sp stages 225 300 600 900 --tol 0 &
  val sp $s 1 sp_dynz.stages $D/dynz_sp_n1 stages 1 2 10 100 --tol 0 & wait; val sp $s 1 sp_c_bomex.run1 $R/c_bomex_sp run 1200 1300 --init --tol 0 & val sp $s 4 sp_c_rico.run4 $R/c_rico_sp run 2880 2980 --init --tol 0 & wait
rst() { local n=$1 c=$2 p=$3 a=$4 b=$5 dt=$6 r x=$(printf %08d $4) y=$(printf %08d $5) d=$V/rst_$1_$3; mkdir -p $d; cp $C/les_ShallowCu/LANDUSE.TBL $d; cd $d; hip
  local A="--set adapt_dt=0 --set dtl=$dt --set rstfrq=$((a*dt)).0 --set timax=$((b*dt)).0 --checksum --no-netcdf" E="srun --exact -N 1 -w $s -c 1 --mem=60G $G" X=$S/build_pr18_$p/src/cm1k_run e
  $E -n 4 $X $C/$c/namelist.input $A --out $d/s4 > s4.log 2>&1 || { echo "$n $p straight FAILED"; return; }
  $F/tools/rstsums.py $d/s4/restart_$y.nc > s4.sums; [ -s s4.sums ] || { echo "$n $p: no checksums"; return; }
  for r in 1 3 8; do $E -n $r $X $C/$c/namelist.input $A --restart-file $d/s4/restart_$x.nc --out $d/r$r > r$r.log 2>&1; $F/tools/rstsums.py $d/r$r/restart_$y.nc > r$r.sums
    cmp -s s4.sums r$r.sums && e=identical || e=DIFFERENT; echo "$(date +%T) restart $n $p 4->$r: $e ($(wc -l < r$r.sums) lines)"; done; }
  for p in sp dp; do ( rst bomex les_ShallowCu $p 400 800 3 ) & done; wait; for p in sp dp; do ( rst rico les_ShallowCuPrecip $p 600 900 5 ) & done; wait ) &
wait; date
