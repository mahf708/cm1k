#!/bin/bash
#SBATCH -A cli115 -p batch -q normal -N 5 -t 00:45:00 -S 0 -J tv3
#SBATCH -o /lustre/orion/cli115/proj-shared/mahf708/cm1k/tera/logs/%x.%j.log
# Tests of the tera branch after the merge with main. Nodes 1, 2: unit tests in single and double precision. Node 3: single precision against the Fortran, every bit; restarts on other rank counts.
# Node 5: double precision against the Fortran with the exact dry-mass sum, every bit (dumps of scripts/scaling/val18.sh).
F=/lustre/orion/cli115/proj-shared/mahf708/cm1k; T=$F/tera; V=$T/runs/val_$SLURM_JOB_ID; mkdir -p $V; cd $V; H=($(scontrol show hostnames)); date
export CM1K_RRTMG_DATA_DIR=$T/cm1k/tests/radiation/data; source $T/cm1k/scripts/frontier/env.sh >/dev/null 2>&1
G="--gpus-per-task=1 --gpu-bind=closest"; C=$F/cm1-ucla/cm1r21.0/run/config_files; R=$F/runs/cloudy_ref; D=$F/runs/routine; s=${H[2]}
n=0; for p in sp dp; do ( cd $T/build_${p}2; sed -E "s/srun (-N 1 -w [^ ]+ --mem=20G )?-n/srun -N 1 -w ${H[$n]} --mem=20G -n/" -i $(find tests -name CTestTestfile.cmake)
  ctest -j 4 --timeout 400 --output-on-failure > $V/ctest_$p.log 2>&1; echo "$(date +%T) ctest $p rc=$?: $(grep 'tests passed' $V/ctest_$p.log)" ) & n=$((n+1)); done
val() { local n=$1 l=$2 rc; shift 2; srun --exact -N 1 -w $s -n $n -c 1 --mem=30G $G $T/build_sp2/tests/validation/cm1k_validate "$@" > $V/$l.log 2>&1 < /dev/null; rc=$?
  echo "$(date +%T) $l rc=$rc $(grep -E '^(PASS|FAIL)' $V/$l.log) identical $(grep -c 'identical$' $V/$l.log) of $(grep -c 'max|ref|' $V/$l.log)"; }
( val 1 c_bomex.stages $R/c_bomex_sp stages 1201 1210 1300 --tol 0 & val 1 c_rico.stages $R/c_rico_sp stages 2881 2890 2980 --tol 0 &
  val 1 c_super.stages $R/c_super_sp stages 225 300 600 900 --tol 0 & val 1 dynz.stages $D/dynz_sp_n1 stages 1 2 10 100 --tol 0 & wait
  val 1 c_bomex.run1 $R/c_bomex_sp run 1200 1300 --init --tol 0 & val 4 c_rico.run4 $R/c_rico_sp run 2880 2980 --init --tol 0 & wait
  d=$V/rst; mkdir -p $d; cp $C/les_ShallowCu/LANDUSE.TBL $d; cd $d
  A="--set adapt_dt=0 --set dtl=5 --set rstfrq=3000.0 --set timax=4500.0 --checksum --no-netcdf"; E="srun --exact -N 1 -w $s -c 1 --mem=60G $G"; X=$T/build_sp2/src/cm1k_run; N=$C/les_ShallowCuPrecip/namelist.input
  $E -n 4 $X $N $A --out s4 > s4.log 2>&1 || echo "straight FAILED"; $F/tools/rstsums.py s4/restart_00000900.nc > s4.sums; [ -s s4.sums ] || echo "no checksums"
  for o in "3 0" "8 0" "8 2" "8 8"; do set -- $o; $E -n $1 $X $N $A --set nodex=$2 --restart-file s4/restart_00000600.nc --out r$1_$2 > r$1_$2.log 2>&1; $F/tools/rstsums.py r$1_$2/restart_00000900.nc > r.sums
    cmp -s s4.sums r.sums && e=identical || e=DIFFERENT; echo "$(date +%T) restart rico 4->$1 nodex $2: $e ($(wc -l < r.sums) lines)"; done ) &
# node 5
g=${H[4]}; Z=$F/scale/runs/val_6206972; vdp() { local n=$1 l=$2 rc; shift 2; RRTMG_DATA=$Z/rrtmg_dp srun --exact -N 1 -w $g -n $n -c 1 --mem=30G $G $T/build_dp2/tests/validation/cm1k_validate "$@" > $V/$l.log 2>&1 < /dev/null; rc=$?
  echo "$(date +%T) $l rc=$rc $(grep -E '^(PASS|FAIL)' $V/$l.log) identical $(grep -c 'identical$' $V/$l.log) of $(grep -c 'max|ref|' $V/$l.log)"; }
( for k in dyn dynz bomex rico; do d=$Z/fortran/$k; vdp 1 dp_$k.stages $d stages 1 2 10 100 --tol 0 & vdp 1 dp_$k.init $d init --tol 0 & vdp 1 dp_$k.run $d run 1 10 100 --init --tol 0 & wait; done
  O=$Z/one; vdp 1 dp_c_bomex.stages $O/c_bomex stages 1201 1210 1300 --tol 0 & vdp 1 dp_c_super.stages $O/c_super stages 225 300 600 900 --tol 0 & vdp 1 dp_c_rico.stages $O/c_rico stages 2881 2890 2980 --tol 0 & wait
  vdp 4 dp_c_bomex.run4 $O/c_bomex run 1200 1300 --init --tol 0 & vdp 4 dp_c_rico.run4 $O/c_rico run 2880 2980 --init --tol 0 & wait
  vdp 4 dp_sunset.run4 $O/sunset run 1 361 373 385 --init --tol 0 ) &
# node 4: the share of 1e12 points per GCD on 1024 nodes (457 x 228 x 1170): speed and peak memory
( EXE=$T/bin/cm1k_run.m1; VV=$V; source $F/scale/jobs/common.sh; V=$VV; srun --overlap -N 1 -w ${H[3]} -n 1 -c 1 --mem=1G bash $S/jobs/vram.sh $V/mem & p=$!
  run share_1024 1 8 ${H[3]} 914 912 --steps 20 --set dx=6.84 --set dy=6.84 --set dtl=0.342 --set nz=1170 --set dz=3.4 --set statfrq=6.84 --set dtrad=100000.0
  touch $V/mem.stop; wait $p; echo "peak MiB per GCD: $(cat $V/mem.max)" ) &
wait; date
