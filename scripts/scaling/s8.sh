#!/bin/bash
#SBATCH -A cli115 -p batch -q debug -N 2048 -t 00:20:00 -J s8
#SBATCH -o /lustre/orion/cli115/proj-shared/mahf708/cm1k/scale/logs/%x.%j.log
# Grid D (20000 x 20000 x 800, 10 m, 3.2e11 points) on 2048 nodes, then on 1024, 512 and 256 nodes side by side; the checksums must be equal.
EXE=/lustre/orion/cli115/proj-shared/mahf708/cm1k/scale/bin/cm1k_run.fix; source /lustre/orion/cli115/proj-shared/mahf708/cm1k/scale/jobs/common.sh; date
D=(--steps 60 --set dx=10.0 --set dy=10.0 --set dtl=0.5 --set statfrq=15.0 --set dtrad=15.0 --set nz=800 --set dz=4.975)
sbcast -pf $EXE /tmp/cm1k_run && EXE=/tmp/cm1k_run
scontrol show hostnames > $V/nodes; list() { sed -n "$1,$2p" $V/nodes | paste -sd, ; }
run D_2048 2048 16384 - 20000 20000 "${D[@]}"; date
run D_1024 1024 8192 $(list 1 1024) 20000 20000 "${D[@]}" &
run D_512 512 4096 $(list 1025 1536) 20000 20000 "${D[@]}" &
run D_256 256 2048 $(list 1537 1792) 20000 20000 "${D[@]}" --steps 30 &
wait; date
