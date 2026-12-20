#!/bin/bash
#SBATCH -A cli115 -p batch -q normal -N 2 -t 00:30:00 -J p2
#SBATCH -o /lustre/orion/cli115/proj-shared/mahf708/cm1k/tera/logs/%x.%j.log
# Levels read at once by the vertical solver (CM1K_SOUND_BLOCK). Node 1: the share of 1e12 points on 4096 nodes, one run at a time. Node 2: a cloudy state on
# one GCD, main against the new versions, one run at a time. All versions are compared on the same node; checksums must agree.
source /lustre/orion/cli115/proj-shared/mahf708/cm1k/scale/jobs/common.sh; T=$F/tera; H=($(scontrol show hostnames))
V=$T/runs/$SLURM_JOB_NAME.$SLURM_JOB_ID; mkdir -p $V; date; echo ${H[*]}
P=(--steps 40 --set dx=6.84 --set dy=6.84 --set dtl=0.342 --set nz=1170 --set dz=3.4 --set statfrq=13.68 --set dtrad=100000.0)
( for r in 1 2; do EXE=$T/bin/cm1k_run.lev1 run clear_lev1_$r 1 8 ${H[0]} 456 456 "${P[@]}"
    for b in 1 2 4 8; do CM1K_SOUND_BLOCK=$b EXE=$T/bin/cm1k_run.blk run clear_blk${b}_$r 1 8 ${H[0]} 456 456 "${P[@]}"; done; done
  export KOKKOS_TOOLS_LIBS=$F/tools/libkt.so; for b in 1 4 8; do CM1K_SOUND_BLOCK=$b EXE=$T/bin/cm1k_run.blk run kt_blk$b 1 8 ${H[0]} 456 456 "${P[@]}"; done ) &
C=(--restart-file $S/runs/cloudy_state/restart_00003600.nc --set output_rain=0 --set dtrad=300.0 --steps 3660)
( for r in 1 2; do for b in base lev1 blk; do EXE=$T/bin/cm1k_run.$b run cloudy_${b}_$r 1 1 ${H[1]} 800 400 "${C[@]}"; done; done
  export KOKKOS_TOOLS_LIBS=$F/tools/libkt.so; for b in base blk; do EXE=$T/bin/cm1k_run.$b run ktc_$b 1 1 ${H[1]} 800 400 "${C[@]}"; done ) &
wait; date
