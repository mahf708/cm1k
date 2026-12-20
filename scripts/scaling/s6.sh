#!/bin/bash
#SBATCH -A cli115 -p batch -q debug -N 64 -t 01:00:00 -J s6
#SBATCH -o /lustre/orion/cli115/proj-shared/mahf708/cm1k/scale/logs/%x.%j.log
# Grid A for 6 simulated hours with the fixed cloud kernel; checksums and time per step against s4 (dt2a, dt2b).
EXE=/lustre/orion/cli115/proj-shared/mahf708/cm1k/scale/bin/cm1k_run.fix; source /lustre/orion/cli115/proj-shared/mahf708/cm1k/scale/jobs/common.sh; date
sbcast -pf $EXE /tmp/cm1k_run && EXE=/tmp/cm1k_run
run A_fix 64 512 - 5000 5000 --steps 10800 --set dtrad=300.0 --set diagfrq=600.0; date
