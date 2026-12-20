#!/bin/bash
#SBATCH -A cli115 -p batch -q debug -N 8 -t 00:50:00 -J cm1k-perf
#SBATCH -o /lustre/orion/cli115/proj-shared/mahf708/cm1k/logs/%x.%j.log
# Restart tests (many at once), then timings (one at a time, nothing else running).
W=/lustre/orion/cli115/proj-shared/mahf708/cm1k; V=$W/runs/perf_$SLURM_JOB_ID; mkdir -p $V; cd $V
source $W/cm1k/scripts/frontier/env.sh >/dev/null 2>&1; module list 2>&1 | tail -20; date; scontrol show hostnames | tr '\n' ' '; echo
N0=$(scontrol show hostnames | head -1)
for p in sp dp; do ( cd $W/build/hip_$p; cmake . > /dev/null; sed "s/srun -n/srun -N 1 -w $N0 --mem=20G -n/" -i $(find tests -name CTestTestfile.cmake)
  for i in 1 2 3; do ctest -j 4 --timeout 200 --output-on-failure > $V/ctest_${p}_$i.log 2>&1; echo "ctest $p $i: $(grep 'tests passed' $V/ctest_${p}_$i.log); $(grep 'Total Test time' $V/ctest_${p}_$i.log)"; done ) & done
C=$W/cm1-ucla/cm1r21.0/run/config_files; G="--gpus-per-task=1 --gpu-bind=closest"
sums() { $W/tools/rstsums.py $1; }
rst() { # case config prec mid end dt: straight on 4 GCDs, continued on 1, 3, 8
  local n=$1 c=$2 p=$3 a=$4 b=$5 dt=$6 node=$7 r x d=$V/$1_$3; mkdir -p $d; cp $C/$c/LANDUSE.TBL $d 2>/dev/null; cd $d
  local S="--set adapt_dt=0 --set dtl=$dt --set rstfrq=$((a*dt)).0 --set timax=$((b*dt)).0 --checksum --no-netcdf"
  srun --exact -N 1 -w $node -n 4 -c 1 --mem=60G $G $W/build/hip_$p/src/cm1k_run $C/$c/namelist.input $S --out $d/s4 > s4.log 2>&1 || { echo "$n $p straight FAILED"; tail -3 s4.log; return; }
  $W/tools/rstsums.py $d/s4/restart_$(printf %08d $b).nc > s4.sums
  for r in 1 3 8; do ( x=$(printf %08d $a); srun --exact -N 1 -w $node -n $r -c 1 --mem=60G $G $W/build/hip_$p/src/cm1k_run $C/$c/namelist.input $S --restart-file $d/s4/restart_$x.nc --out $d/r$r > r$r.log 2>&1
    rc=$?; $W/tools/rstsums.py $d/r$r/restart_$(printf %08d $b).nc > r$r.sums; cmp -s s4.sums r$r.sums && e=identical || e=DIFFERENT
    echo "restart $n $p 4->$r GCD at $a to $b: rc=$rc $e ($(wc -l < r$r.sums) arrays)" ) & done; wait; }
H=($(scontrol show hostnames))
rst bomex les_ShallowCu sp 400 800 3 ${H[1]} & rst bomex les_ShallowCu dp 400 800 3 ${H[2]} &
rst rico les_ShallowCuPrecip sp 600 900 5 ${H[3]} & rst rico les_ShallowCuPrecip dp 600 900 5 ${H[4]} & wait; date
run() { # nodes ranks label exe args
  local N=$1 n=$2 l=$3; shift 3; srun -N $N -n $n --ntasks-per-node=$((n/N)) -c 7 $G "$@" > $V/$l.log 2>&1 < /dev/null; echo "$l rc=$? | $(grep -E 'per step,|finished at' $V/$l.log | tail -1) | $(grep -oE 'checksum [0-9a-f]+' $V/$l.log | tail -1)"; }
D=$W/runs/routine; X=tests/validation/cm1k_validate
for t in 8 12 16; do run 1 1 dyn_sp_1_t$t $W/build/hip_sp/$X $D/dyn_sp_n1 time 60 --tile $t $t; done
for t in 8 12; do run 1 1 dyn_dp_1_t$t $W/build/hip_dp/$X $D/dyn_dp_n1 time 60 --tile $t $t; done
while read N n x y; do run $N $n weak_sp_$n $W/build/hip_sp/$X $D/dyn_sp_n1 time 50 --tile $x $y; done <<'T'
1 1 12 12
1 2 24 12
1 4 24 24
1 8 48 24
2 16 48 48
4 32 96 48
8 64 96 96
T
for k in 1 2; do MPICH_GPU_IPC_ENABLED=1 run 1 8 ipc_on_$k $W/build/hip_sp/$X $D/dyn_sp_n1 time 50 --tile 48 24; MPICH_GPU_IPC_ENABLED=0 run 1 8 ipc_off_$k $W/build/hip_sp/$X $D/dyn_sp_n1 time 50 --tile 48 24; done
while read N n x y; do run $N $n full_rico_$n $W/build/hip_sp/src/cm1k_run $C/les_ShallowCuPrecip/namelist.input --set nx=$x --set ny=$y --set adapt_dt=0 --set rstfrq=0.0 --set statfrq=5000.0 --set diagfrq=0.0 --set tapfrq=0.0 --steps 50 --checksum --no-netcdf --out $V/out_rico_$n; done <<'T'
1 1 512 512
1 8 2048 1024
8 64 4096 4096
T
date
