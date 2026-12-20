#!/bin/bash
#SBATCH -A cli115 -p batch -q debug -N 128 -t 01:30:00 -J s4
#SBATCH -o /lustre/orion/cli115/proj-shared/mahf708/cm1k/scale/logs/%x.%j.log
# Grid A (5000 x 5000 x 164) for 6 simulated hours with clouds, twice side by side on 64 nodes each: dt 2 s in two legs with a restart between, and dt 3 s.
EXE=/lustre/orion/cli115/proj-shared/mahf708/cm1k/scale/bin/cm1k_run.s2; source /lustre/orion/cli115/proj-shared/mahf708/cm1k/scale/jobs/common.sh; date; H=($(scontrol show hostnames)); j() { local IFS=,; echo "$*"; }
sbcast -pf $EXE /tmp/cm1k_run && EXE=/tmp/cm1k_run
O=(--set dtrad=300.0 --set diagfrq=600.0 --stripes 64 --io-hint striping_factor=64)
( run dt2a 64 512 $(j ${H[@]:0:64}) 5000 5000 --steps 5400 "${O[@]}" --set rstfrq=10800.0
  [ -s $V/dt2a/restart_00005400.nc ] || { echo "dt2a left no restart file"; exit 1; }
  run dt2b 64 512 $(j ${H[@]:0:64}) 5000 5000 --steps 10800 "${O[@]}" --set tapfrq=21600.0 --restart-file $V/dt2a/restart_00005400.nc &&
  rm -f $V/dt2a/restart_*.nc ) &
run dt3 64 512 $(j ${H[@]:64:64}) 5000 5000 --steps 7200 "${O[@]}" --set dtl=3.0 &
wait; date; ls -la $V/*/*.nc
