#!/bin/bash
#SBATCH -A cli115 -p batch -q normal -N 1 -t 00:40:00 -J morr
#SBATCH -o /lustre/orion/cli115/proj-shared/mahf708/cm1k/scale/logs/%x.%j.log
# Cloud kernel of PR 16 on MI250X: a cloudy state (2 h, 800 x 400 x 164, 8 GCDs), then 60 steps of it on one GCD per variant, 8 at a time.
# lbN: LaunchBounds<N> for morrison_driver, lb0: Kokkos' default; s2: before PR 16. Round 2 in another order; round 3 with kernel times.
source /lustre/orion/cli115/proj-shared/mahf708/cm1k/scale/jobs/common.sh; date; T=$S/../tools; cd $V
R=(--set dtrad=300.0)
EXE=$S/bin/cm1k_run.pr16 run state 1 8 - 800 400 --steps 3600 "${R[@]}" --set rstfrq=7200.0; date
f=$V/state/restart_00003600.nc; ls -la $f || exit 1
v() { local l=$1 b=$2; MEM=55G EXE=$S/bin/cm1k_run.$b run $l 1 1 - 800 400 --steps 3660 "${R[@]}" --restart-file $f; }
for b in s2 lb0 lb32 lb64 lb128 lb256 pr16 lb0; do n=$((n+1)); v r1_${n}_$b $b & done; wait; date
for b in lb256 lb64 s2 lb128 lb0 lb32 lb256 lb64; do m=$((m+1)); v r2_${m}_$b $b & done; wait; date
for b in s2 lb0 lb32 lb64 lb128 lb256; do ( mkdir -p $V/k_$b; cd $V/k_$b; export KOKKOS_TOOLS_LIBS=$T/libkt.so; v r3_$b $b; $T/kp_reader $V/k_$b/*.dat > $V/k_$b.txt 2>&1 ) & done; wait; date; rm -f $f
