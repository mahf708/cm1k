#!/bin/bash
# Split history files and other stripe counts for grid A, on the eight idle nodes of job $1.
export SLURM_JOB_ID=$1; N=$(scontrol show hostnames $(squeue -h -j $1 -o %N) | head -8 | paste -sd,); EXE=/lustre/orion/cli115/proj-shared/mahf708/cm1k/scale/bin/cm1k_run.s2
source /lustre/orion/cli115/proj-shared/mahf708/cm1k/scale/jobs/common.sh; V=$S/runs/iotest; mkdir -p $V
io() { local l=$1; shift; run $l 8 64 $N 5000 5000 --steps 4 --set tapfrq=8.0 --set rstfrq=8.0 "$@"; rm -f $V/$l/cm1out_0*.nc $V/$l/restart_*.nc; }
io files4 --files 4 --stripes 16 --io-hint striping_factor=64
io files8 --files 8 --stripes 8  --io-hint striping_factor=16
