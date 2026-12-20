#!/bin/bash
#SBATCH -A cli115 -p batch -q normal -N 512 -t 00:20:00 -J s11
#SBATCH -o /lustre/orion/cli115/proj-shared/mahf708/cm1k/scale/logs/%x.%j.log
# The 512 nodes of D_512 in s8.sh (submit with -w $(paste -sd, $S/runs/s8.6206794/nodes_D_512)), whose result was wrong once: every node alone with
# the same small problem, then D_512 again with the ranks on the same nodes.
EXE=/lustre/orion/cli115/proj-shared/mahf708/cm1k/scale/bin/cm1k_run.fix; source /lustre/orion/cli115/proj-shared/mahf708/cm1k/scale/jobs/common.sh; date
D=(--steps 60 --set dx=10.0 --set dy=10.0 --set dtl=0.5 --set statfrq=0.5 --set dtrad=15.0 --set nz=800 --set dz=4.975)
sbcast -pf $EXE /tmp/cm1k_run && EXE=/tmp/cm1k_run
for n in $(scontrol show hostnames); do run node_$n 1 8 $n 624 1252 "${D[@]}" --no-netcdf > $V/$n.line & done; wait
for n in $(scontrol show hostnames); do grep '^step' $V/node_$n.log | awk '{print $2, $NF}' | md5sum | cut -c1-12; done | sort | uniq -c      # one line if all agree
for n in $(scontrol show hostnames); do echo "$n $(grep '^step' $V/node_$n.log | awk '{print $2, $NF}' | md5sum | cut -c1-12)"; done > $V/nodes.md5; date
run D_512 512 4096 - 20000 20000 "${D[@]}"; date
