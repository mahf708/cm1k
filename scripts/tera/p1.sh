#!/bin/bash
#SBATCH -A cli115 -p batch -q normal -N 8 -t 00:50:00 -J p1
#SBATCH -o /lustre/orion/cli115/proj-shared/mahf708/cm1k/tera/logs/%x.%j.log
# 8 nodes with the share per GCD of 1e12 points (29240 x 29240 x 1170) on 4096 nodes, 228 x 114 x 1170. One run at a time: main (base) against the
# overlapped acoustic halo and the skipped empty levels (lev1), rank layouts, kernel times, and a cloudy state on one GCD. Checksums must agree.
source /lustre/orion/cli115/proj-shared/mahf708/cm1k/scale/jobs/common.sh; T=$F/tera
V=$T/runs/$SLURM_JOB_NAME.$SLURM_JOB_ID; mkdir -p $V; date; scontrol show hostnames | tr '\n' ' '; echo
P=(--steps 40 --set dx=6.84 --set dy=6.84 --set dtl=0.342 --set nz=1170 --set dz=3.4 --set statfrq=13.68 --set dtrad=100000.0)
for r in 1 2; do for b in base lev1; do EXE=$T/bin/cm1k_run.$b; run ${b}_$r 8 64 - 1824 912 "${P[@]}"; done; done
EXE=$T/bin/cm1k_run.base; for x in 4 16 32; do run nodex$x 8 64 - 1824 912 "${P[@]}" --set nodex=$x; done
for b in base lev1; do EXE=$T/bin/cm1k_run.$b; run one_node_$b 1 8 - 456 456 "${P[@]}"; run one_gcd_$b 1 1 - 228 114 "${P[@]}"; done
C=$(ls $S/runs/cloudy_state/restart_*.nc 2>/dev/null | head -1)
[ -n "$C" ] && for r in 1 2; do for b in base lev1; do EXE=$T/bin/cm1k_run.$b; run cloudy_${b}_$r 1 1 - 800 400 --restart-file $C --set dtrad=300.0 --steps 3660; done; done
export KOKKOS_TOOLS_LIBS=$F/tools/libkt.so; for b in base lev1; do mkdir -p $V/kt_$b; cd $V/kt_$b; EXE=$T/bin/cm1k_run.$b; run kt_${b}_run 8 64 - 1824 912 "${P[@]}"; done; unset KOKKOS_TOOLS_LIBS
for b in base lev1; do $F/tools/kp_reader $(ls $V/kt_$b/*.dat | head -1) > $V/kt_$b.txt 2>&1; echo "== $b"; head -110 $V/kt_$b.txt; done; date
