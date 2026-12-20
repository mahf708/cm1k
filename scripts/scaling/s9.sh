#!/bin/bash
#SBATCH -A cli115 -p batch -q debug -N 4 -t 00:20:00 -J s9
#SBATCH -o /lustre/orion/cli115/proj-shared/mahf708/cm1k/scale/logs/%x.%j.log
# D_512 of s8.sh had other checksums than D_2048, D_1024 and D_256. The same subdomain shapes on a small domain, a checksum every step:
# r32 is 312 or 313 x 156 or 157 (as D_1024), r16 312 or 313 in both directions (as D_512), r8 625 x 312 or 313 (as D_256).
EXE=/lustre/orion/cli115/proj-shared/mahf708/cm1k/scale/bin/cm1k_run.fix; source /lustre/orion/cli115/proj-shared/mahf708/cm1k/scale/jobs/common.sh; date; H=($(scontrol show hostnames))
D=(--steps 60 --set dx=10.0 --set dy=10.0 --set dtl=0.5 --set statfrq=0.5 --set dtrad=15.0 --set nz=800 --set dz=4.975)
run r32 4 32 - 1250 1250 "${D[@]}"
run r16a 2 16 ${H[0]},${H[1]} 1250 1250 "${D[@]}" & run r16b 2 16 ${H[2]},${H[3]} 1250 1250 "${D[@]}" & wait
run r8 1 8 ${H[0]} 1250 1250 "${D[@]}" --steps 35 & run r16c 2 16 ${H[2]},${H[3]} 1250 1250 "${D[@]}" & wait
for f in r32 r16a r16b r16c r8; do grep '^step' $V/$f.log | awk '{print $2, $NF}' > $V/$f.sums; echo "$f: first step that differs from r32: $(join $V/r32.sums $V/$f.sums --nocheck-order | awk '$2 != $3 {print $1; exit}') ($(wc -l < $V/$f.sums) steps)"; done; date
