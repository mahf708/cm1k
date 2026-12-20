#!/bin/bash
#SBATCH -A cli115 -p batch -q normal -N 1024 -t 00:20:00 -J tera1
#SBATCH -o /lustre/orion/cli115/proj-shared/mahf708/cm1k/tera/logs/%x.%j.log
# A few steps at 29240 x 29240 x 1170 = 1.0003e12 points, all physics. No files but statistics.
source /lustre/orion/cli115/proj-shared/mahf708/cm1k/scale/jobs/common.sh; T=$F/tera; V=$T/runs/$SLURM_JOB_NAME.$SLURM_JOB_ID; mkdir -p $V; date; EXE=$T/bin/cm1k_run.s1
sbcast -pf $EXE /tmp/cm1k_run && EXE=/tmp/cm1k_run; date
run tera 1024 8192 - 29240 29240 --steps 20 --set dx=6.84 --set dy=6.84 --set dtl=0.342 --set nz=1170 --set dz=3.4 --set statfrq=3.42 --set dtrad=100000.0; date
grep -E "^(step|cm1k|initial|radiation)" $V/tera.log
