#!/bin/bash
#SBATCH -A cli115 -p batch -q normal -N 1 -t 00:25:00 -J smpfast
#SBATCH -o /lustre/orion/cli115/proj-shared/mahf708/cm1k/shells/logs/%x.%j.log
# sample_fast.py on one 50 m snapshot (time, memory), then against the current sample.py on one 100 m snapshot (with dbm)
S=/lustre/orion/cli115/proj-shared/mahf708/cm1k/shells; cd $S; mkdir -p fast; P=$S/../subcloud/pyenv/.pixi/envs/default/bin/python; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
C=r50/wet-hour; p=$(ls $C/out/parcels_*.bin | sed -n 25p); echo "== $p"; s=$($P src/scripts/shells/find_snapshot.py $C/out $p)
( while sleep 10; do free -g | awk 'NR==2{print $7}'; done > fast/avail.txt ) & m=$!
srun -N1 -n1 -c56 $P jobs/sample_fast.py $s $p r50/wet-spinup/out/cm1out_000001.nc fast/$(basename $p .bin).npz --workers 56; a=$?; kill $m; echo "rc $a, least memory left $(sort -n fast/avail.txt | head -1) GB"
C=r100/wet-hour; p=$(ls $C/out/parcels_*.bin | sed -n 60p); echo "== $p"; s=$($P src/scripts/shells/find_snapshot.py $C/out $p); f=r100/wet-spinup/out/cm1out_000001.nc
srun -N1 -n1 -c56 $P jobs/sample_fast.py $s $p $f fast/wet100.npz --workers 56; b=$?
srun -N1 -n1 -c56 $P src/scripts/shells/sample.py $s $p $f fast/wet100ref.npz --workers 56; c=$?
$P jobs/cmpnpz.py fast/wet100ref.npz fast/wet100.npz | tee fast/cmp100.txt; date
[ $a$b$c = 000 ] && ! grep -q False fast/cmp100.txt
