#!/bin/bash
#SBATCH -A cli115 -p batch -q normal -N 1 -t 00:58:00 -J smpref
#SBATCH -o /lustre/orion/cli115/proj-shared/mahf708/cm1k/shells/logs/%x.%j.log
# the current sample.py on the 50 m snapshot that fasttest.sh samples
S=/lustre/orion/cli115/proj-shared/mahf708/cm1k/shells; cd $S; mkdir -p fast; P=$S/../subcloud/pyenv/.pixi/envs/default/bin/python; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
C=r50/wet-hour; p=$(ls $C/out/parcels_*.bin | sed -n 25p); s=$($P src/scripts/shells/find_snapshot.py $C/out $p)
srun -N1 -n1 -c56 $P src/scripts/shells/sample.py $s $p r50/wet-spinup/out/cm1out_000001.nc fast/ref50.npz --workers 56 && $P jobs/cmpnpz.py fast/ref50.npz fast/$(basename $p .bin).npz | tee fast/cmp50.txt
