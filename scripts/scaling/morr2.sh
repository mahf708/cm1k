#!/bin/bash
#SBATCH -A cli115 -p batch -q normal -N 1 -t 00:35:00 -J morr2
#SBATCH -o /lustre/orion/cli115/proj-shared/mahf708/cm1k/scale/logs/%x.%j.log
# As morr.sh, other variants, with kernel times. vA_B: LaunchBounds<B>; A = 1: all columns in order, 2: no test for species that do not fall,
# 4: such species get zero sedimentation steps instead of a branch, 3 = 1 + 2. The cloudy state is kept in runs/cloudy_state.
source /lustre/orion/cli115/proj-shared/mahf708/cm1k/scale/jobs/common.sh; date; T=$S/../tools; cd $V; R=(--set dtrad=300.0); f=$S/runs/cloudy_state/restart_00003600.nc
if [ ! -e $f ]; then EXE=$S/bin/cm1k_run.pr16 run state 1 8 - 800 400 --steps 3600 "${R[@]}" --set rstfrq=7200.0 --set statfrq=1800.0; mkdir -p $S/runs/cloudy_state; mv $V/state/restart_00003600.nc $f; fi; date; ls -la $f || exit 1
export KOKKOS_TOOLS_LIBS=$T/libkt.so
for r in 1 2; do for b in ${VARIANTS:-v0_64 v1_64 v2_64 v3_64 v4_64 v2_256 v4_256 v3_0}; do MEM=55G EXE=$S/bin/cm1k_run.$b run r${r}_$b 1 1 - 800 400 --steps 3660 "${R[@]}" --restart-file $f & done; wait; done
for l in $V/r?_*.log; do echo "$(basename $l .log) $(grep -oE '[0-9.]+ s/step, ' $l | tail -1) driver $(grep -A1 -- '- morrison_driver' $l | tail -1 | awk '{print $2/60*1000}') ms/step"; done; date
