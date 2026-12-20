#!/bin/bash
#SBATCH -A cli115 -p batch -q normal -N 8 -t 00:30:00 -J p3
#SBATCH -o /lustre/orion/cli115/proj-shared/mahf708/cm1k/tera/logs/%x.%j.log
# Vertical solver: levels read at once upwards and downwards (u, d), with and without work during the acoustic halo exchange (o). One run at a time on
# 64 GCDs with the share of 1e12 points on 4096 nodes; the checksum must be 5c1cda7452da4dd7. Then one cloudy GCD (e8201de8b41794ed).
source /lustre/orion/cli115/proj-shared/mahf708/cm1k/scale/jobs/common.sh; T=$F/tera; V=$T/runs/$SLURM_JOB_NAME.$SLURM_JOB_ID; mkdir -p $V; date; scontrol show hostnames | tr '\n' ' '; echo
P=(--steps 40 --set dx=6.84 --set dy=6.84 --set dtl=0.342 --set nz=1170 --set dz=3.4 --set statfrq=13.68 --set dtrad=100000.0); EXE=$T/bin/cm1k_run.ud
v() { export CM1K_SOUND_UP=$1 CM1K_SOUND_DOWN=$2 CM1K_SOUND_OVERLAP=$3; }
for r in 1 2; do for c in "1 1 1" "1 1 0" "2 1 0" "3 1 0" "1 2 0" "1 3 0" "1 4 0" "2 4 0" "2 4 1"; do v $c; run u${c// /_}_$r 8 64 - 1824 912 "${P[@]}"; done; done
C=(--restart-file $S/runs/cloudy_state/restart_00003600.nc --set output_rain=0 --set dtrad=300.0 --steps 3660)
for c in "1 1 0" "2 4 0"; do v $c; run cloudy_${c// /_} 1 1 - 800 400 "${C[@]}"; done
export KOKKOS_TOOLS_LIBS=$F/tools/libkt.so; for c in "1 1 0" "2 4 0" "3 3 0"; do v $c; run kt_${c// /_} 8 64 - 1824 912 "${P[@]}"; done; date
