#!/bin/bash
#SBATCH -A cli115 -p batch -q debug -N 4 -t 00:30:00 -J cm1k-ipc
#SBATCH -o /lustre/orion/cli115/proj-shared/mahf708/cm1k/logs/%x.%j.log
# Which settings make Cray MPI's GPU IPC work: restart_tests on 4 ranks, 8 times per setting (2 settings per node at a time), then speed.
W=/lustre/orion/cli115/proj-shared/mahf708/cm1k; V=$W/runs/ipc_$SLURM_JOB_ID; mkdir -p $V; H=($(scontrol show hostnames)); ulimit -c 0
source $W/cm1k/scripts/frontier/env.sh >/dev/null 2>&1; unset MPICH_GPU_IPC_ENABLED; env | grep -E '^(HSA|GTL|MPICH)'; date
G="--gpus-per-task=1 --gpu-bind=closest"
t() { local node=$1 p=$2 l=$3 ok=0 f=0 k=0 i d; shift 3
  for i in 1 2 3 4 5 6 7 8; do d=$V/${l}_${p}_$i; mkdir -p $d; cd $d
    env "$@" timeout 60 srun --exact -N 1 -w $node -n 4 -c 1 --mem=20G $G $W/build/hip_$p/tests/io/restart_tests > log 2>&1 < /dev/null; [ $? = 124 ] && k=$((k+1))
    [ $(grep -c 'All tests passed' log) = 4 ] && ok=$((ok+1)); grep -qE 'access fault|IllegalAddress' log && f=$((f+1)); done
  echo "$l $p: passed $ok of 8, faults in $f, timeouts $k"; }
LEG=HSA_ENABLE_IPC_MODE_LEGACY; SIG=GTL_ENABLE_HSA_IPC_SIGNAL_CACHE
t ${H[0]} sp default A=1 & t ${H[0]} sp leg0 $LEG=0 &
t ${H[1]} sp leg1sig $LEG=1 $SIG=1 & t ${H[1]} dp default A=1 &
t ${H[2]} sp leg0cut0 $LEG=0 GTL_HSA_VSMSG_CUTOFF_SIZE=0 & t ${H[2]} dp leg1sig $LEG=1 $SIG=1 &
t ${H[3]} sp nocache GTL_DISABLE_HSA_CACHE=1 & t ${H[3]} sp off MPICH_GPU_IPC_ENABLED=0 & wait; date
D=$W/runs/routine; X=$W/build/hip_sp/tests/validation/cm1k_validate
sp() { local N=$1 l=$2 x=$3 y=$4; shift 4; env "$@" srun -N $N -n $((8*N)) --ntasks-per-node=8 -c 7 $G $X $D/dyn_sp_n1 time 50 --tile $x $y > $V/time_$l.log 2>&1 < /dev/null; echo "time $l $(grep -oE '[0-9.]+ s per step' $V/time_$l.log) $(grep -oE 'checksum .*' $V/time_$l.log | tail -1)"; }
for r in 1 2; do sp 1 off_$r 48 24 MPICH_GPU_IPC_ENABLED=0; sp 1 default_$r 48 24 A=1; sp 1 leg1sig_$r 48 24 $LEG=1 $SIG=1; done
sp 4 off_32 96 48 MPICH_GPU_IPC_ENABLED=0; sp 4 leg1sig_32 96 48 $LEG=1 $SIG=1; date
