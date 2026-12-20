#!/bin/bash
#SBATCH -A cli115 -p batch -q debug -N 1 -t 00:40:00 -J s7
#SBATCH -o /lustre/orion/cli115/proj-shared/mahf708/cm1k/scale/logs/%x.%j.log
# One node with the subdomains of the 10 m grid D (20000 x 20000 x 800) on 2048, 1024, 512 and 256 nodes: time per step and peak memory.
EXE=/lustre/orion/cli115/proj-shared/mahf708/cm1k/scale/bin/cm1k_run.fix; source /lustre/orion/cli115/proj-shared/mahf708/cm1k/scale/jobs/common.sh; date
D=(--steps 60 --set dx=10.0 --set dy=10.0 --set dtl=0.5 --set statfrq=15.0 --set dtrad=15.0 --set nz=800 --set dz=4.975)
for c in "2048 312 624" "1024 624 624" "512 624 1252" "256 1250 1250"; do set -- $c
  bash $S/jobs/vram.sh $V/mem_$1 & p=$!
  run mem_D_$1 1 8 - $2 $3 "${D[@]}"; touch $V/mem_$1.stop; wait $p; echo "    peak MiB per GCD: $(cat $V/mem_$1.max)"; done; date
