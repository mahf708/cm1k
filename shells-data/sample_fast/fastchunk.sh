#!/bin/bash
#SBATCH -A cli115 -p batch -q normal -N 8 -t 00:50:00 -J smpf50
#SBATCH -o /lustre/orion/cli115/proj-shared/mahf708/cm1k/shells/logs/%x.%j.log
# fastchunk.sh N...: like chunk50.sh for one or more chunks, with sample_fast.py; every node takes its share one by one. Skips samples that exist. Deletes nothing.
S=/lustre/orion/cli115/proj-shared/mahf708/cm1k/shells; cd $S; export P=$S/../subcloud/pyenv/.pixi/envs/default/bin/python OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1; date
export L=$S/r50/fast$SLURM_JOB_ID.files; : > $L
for n in "$@"; do for s in wet dry; do C=r50/$s-hour; [ -e $C/out/complete_$n ] || { echo "$s chunk $n is not complete"; exit 1; }; mkdir -p $C/samples
  ls $C/out/parcels_*.bin | sort | sed -n "$((12*n-11)),$((12*n))p" >> $L; done; done
[ $(wc -l < $L) = $((24*$#)) ] || { echo "not $((24*$#)) files"; exit 1; }
srun -N $SLURM_JOB_NUM_NODES --ntasks-per-node=1 -c 56 bash -c '
 awk -v r=$SLURM_PROCID -v n=$SLURM_NTASKS "(NR-1)%n==r" $L | while read p; do C=${p%/out/*}; o=$C/samples/$(basename $p .bin).npz; [ -s $o ] && continue
 s=$($P src/scripts/shells/find_snapshot.py $C/out $p) || { echo "no snapshot for $p"; continue; }
 $P jobs/sample_fast.py $s $p ${C%-hour}-spinup/out/cm1out_000001.nc $o.fast.npz --workers 56 < /dev/null > ${o%.npz}.log 2>&1 && mv $o.fast.npz $o || echo "failed: $p"; done'; date
r=0; for n in "$@"; do for s in wet dry; do C=r50/$s-hour; ( $P src/scripts/shells/check_samples.py $C --first $((36000+360*(n-1)+30)) --last $((36000+360*n)) --list $C/samples/chunk$n.list; echo "exit code $?" ) > $C/samples/check$n.txt 2>&1
 echo "== $s $n"; cat $C/samples/check$n.txt; grep -q "exit code 0" $C/samples/check$n.txt || r=1; done; done; date; exit $r
