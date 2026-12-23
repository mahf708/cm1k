#!/bin/bash
#SBATCH -A cli115 -p batch -q debug -N 16 -t 01:55:00 -J cm1k-shells
#SBATCH -o /lustre/orion/cli115/proj-shared/mahf708/cm1k/shells/logs/%x.%j.log
# One part of a shell run (make_case.py), continuing from the newest restart file of its directory, or of FROM.
#   sbatch [-N nodes] run_part.sh CASE_DIR [FROM_DIR]
# FROM_DIR: output directory of the spin-up, whose restart file at 36000 s starts the hour. EXE and ARGS (more options) from the environment.
set -u
S=/lustre/orion/cli115/proj-shared/mahf708/cm1k/shells
EXE=${EXE:-$S/build-hip/src/cm1k_run}
source $S/src/scripts/frontier/env.sh >/dev/null 2>&1
cd "$1" || exit 1
mkdir -p out
newest() { ls "$1"/restart_*.nc 2>/dev/null | sort | tail -1; }
R=$(newest out); [ -z "$R" ] && [ $# -gt 1 ] && R=$(newest "$2")
if [ $# -gt 1 ] && [ -z "$R" ]; then echo "no restart file in $2"; exit 1; fi
echo "$(date) $SLURM_JOB_NUM_NODES nodes, from ${R:-the start}"
# the restart writes itself to a .nc only when complete; end before the job does
timeout --signal=TERM 6600 srun -N $SLURM_JOB_NUM_NODES --ntasks-per-node=8 -c 7 --gpus-per-task=1 --gpu-bind=closest \
  $EXE namelist.input --out out ${R:+--restart-file $R} --stripes 32 ${ARGS:-} > run.$SLURM_JOB_ID.log 2>&1 < /dev/null
echo "$(date) rc=$?"; tail -3 run.$SLURM_JOB_ID.log
