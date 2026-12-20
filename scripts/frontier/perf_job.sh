#!/bin/bash
#SBATCH -A cli115 -p batch -q normal -N 8 -t 00:25:00 -J cm1k-perf2
#SBATCH -o /lustre/orion/cli115/proj-shared/mahf708/cm1k/logs/%x.%j.log
# Timings, one at a time, nothing else running on these nodes.
W=/lustre/orion/cli115/proj-shared/mahf708/cm1k; V=$W/runs/perf_$SLURM_JOB_ID; mkdir -p $V; cd $V
source $W/cm1k/scripts/frontier/env.sh >/dev/null 2>&1; module list 2>&1 | tail -20; date; scontrol show hostnames | tr '\n' ' '; echo
C=$W/cm1-ucla/cm1r21.0/run/config_files; G="--gpus-per-task=1 --gpu-bind=closest"
run() { # nodes ranks label exe args
  local N=$1 n=$2 l=$3; shift 3; srun -N $N -n $n --ntasks-per-node=$((n/N)) -c 7 $G "$@" > $V/$l.log 2>&1 < /dev/null; echo "$l rc=$? | $(grep -E 'per step,|finished at' $V/$l.log | tail -1) | $(grep -oE 'checksum [0-9a-f]+' $V/$l.log | tail -1)"; }
D=$W/runs/routine; X=tests/validation/cm1k_validate
for t in 8 12 16; do run 1 1 dyn_sp_1_t$t $W/build/tune_sp/$X $D/dyn_sp_n1 time 60 --tile $t $t; done
for t in 8 12; do run 1 1 dyn_dp_1_t$t $W/build/tune_dp/$X $D/dyn_dp_n1 time 60 --tile $t $t; done
while read N n x y; do run $N $n weak_sp_$n $W/build/tune_sp/$X $D/dyn_sp_n1 time 50 --tile $x $y; done <<'T'
1 1 12 12
1 2 24 12
1 4 24 24
1 8 48 24
2 16 48 48
4 32 96 48
8 64 96 96
T
while read N n x y; do run $N $n full_rico_$n $W/build/tune_sp/src/cm1k_run $C/les_ShallowCuPrecip/namelist.input --set nx=$x --set ny=$y --set adapt_dt=0 --set rstfrq=0.0 --set statfrq=5000.0 --set diagfrq=0.0 --set tapfrq=0.0 --steps 50 --checksum --no-netcdf --out $V/out_rico_$n; done <<'T'
1 1 512 512
1 8 2048 1024
8 64 4096 4096
T
date
