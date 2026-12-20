#!/bin/bash
#SBATCH -A cli115 -p batch -q normal -N 1024 -t 00:15:00 -J s10
#SBATCH -o /lustre/orion/cli115/proj-shared/mahf708/cm1k/scale/logs/%x.%j.log
# D_512 of s8.sh again, twice side by side, and D_1024, with a checksum every step, to see whether and when they differ.
EXE=/lustre/orion/cli115/proj-shared/mahf708/cm1k/scale/bin/cm1k_run.fix; source /lustre/orion/cli115/proj-shared/mahf708/cm1k/scale/jobs/common.sh; date
D=(--steps 60 --set dx=10.0 --set dy=10.0 --set dtl=0.5 --set statfrq=0.5 --set dtrad=15.0 --set nz=800 --set dz=4.975)
sbcast -pf $EXE /tmp/cm1k_run && EXE=/tmp/cm1k_run
scontrol show hostnames > $V/nodes; list() { sed -n "$1,$2p" $V/nodes | paste -sd, ; }
run D_1024 1024 8192 - 20000 20000 "${D[@]}"
run D_512a 512 4096 $(list 1 512) 20000 20000 "${D[@]}" & run D_512b 512 4096 $(list 513 1024) 20000 20000 "${D[@]}" & wait
for f in D_1024 D_512a D_512b; do grep '^step' $V/$f.log | awk '{print $2, $NF}' > $V/$f.sums; echo "$f: first step that differs from D_1024: $(join $V/D_1024.sums $V/$f.sums --nocheck-order | awk '$2 != $3 {print $1; exit}') ($(wc -l < $V/$f.sums) steps)"; done; date
