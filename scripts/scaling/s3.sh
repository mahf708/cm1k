#!/bin/bash
#SBATCH -A cli115 -p batch -N 128 -t 00:30:00 -J s3
#SBATCH -o /lustre/orion/cli115/proj-shared/mahf708/cm1k/scale/logs/%x.%j.log
# History and restart files of grid B (10000 x 10000 x 164) on 1024 GCDs: one file and split, then a restart against the straight run.
EXE=/lustre/orion/cli115/proj-shared/mahf708/cm1k/scale/bin/cm1k_run.s2; source /lustre/orion/cli115/proj-shared/mahf708/cm1k/scale/jobs/common.sh; date
B=(--set dx=20.0 --set dy=20.0 --set dtl=1.0 --set statfrq=30.0)
run io1 128 1024 - 10000 10000 --steps 4 "${B[@]}" --set tapfrq=4.0 --set rstfrq=4.0 --set diagfrq=4.0 --stripes 128 --io-hint striping_factor=128
run read 128 1024 - 10000 10000 --steps 6 "${B[@]}" --restart-file $V/io1/restart_00000004.nc
run straight 128 1024 - 10000 10000 --steps 6 "${B[@]}"
rm -f $V/io1/cm1out_0*.nc $V/io1/restart_*.nc
run io16 128 1024 - 10000 10000 --steps 4 "${B[@]}" --set tapfrq=4.0 --set rstfrq=4.0 --files 16 --stripes 16 --io-hint striping_factor=64
rm -f $V/io16/cm1out_0*.nc $V/io16/restart_*.nc; date
