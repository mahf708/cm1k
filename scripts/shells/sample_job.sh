#!/bin/bash
#SBATCH -A cli115 -p batch -q normal -N 8 -t 01:00:00 -J cm1k-shells-sample
#SBATCH -o /lustre/orion/cli115/proj-shared/mahf708/cm1k/shells/logs/%x.%j.log
# sample.py on every snapshot of a run that has none yet, PER_NODE at a time on each node.
#   sbatch [-N nodes] sample_job.sh CASE_DIR FIRST.nc     (FIRST: the snapshot at t = 0 of the spin-up)
# PYTHON: an interpreter with numpy, scipy and netCDF4. SAMPLES: where to write (CASE_DIR/samples); SAMPLE_ARGS: options for sample.py. Snapshots are kept; delete only those that check_samples.py lists.
set -u
S=/lustre/orion/cli115/proj-shared/mahf708/cm1k/shells
export PER_NODE=${PER_NODE:-4} PYTHON=${PYTHON:-python3} FIRST=$2 CASE=$1 SAMPLE=$S/src/scripts/shells/sample.py
export SAMPLES=${SAMPLES:-$CASE/samples} SAMPLE_ARGS=${SAMPLE_ARGS:-}
mkdir -p "$SAMPLES"
srun -N $SLURM_JOB_NUM_NODES --ntasks-per-node=$PER_NODE -c $((56/PER_NODE)) bash -c '
  export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
  n=0
  for p in "$CASE"/out/parcels_*.bin; do
    n=$((n+1)); [ $((n % SLURM_NTASKS)) -eq $SLURM_PROCID ] || continue
    o=$SAMPLES/$(basename "$p" .bin).npz; [ -s "$o" ] && continue
    s=$("$PYTHON" "$(dirname "$SAMPLE")/find_snapshot.py" "$CASE/out" "$p") || { echo "no snapshot for $p"; continue; }
    "$PYTHON" "$SAMPLE" "$s" "$p" "$FIRST" "$o.tmp.npz" --workers $SLURM_CPUS_PER_TASK ${SAMPLE_ARGS:-} > "${o%.npz}.log" 2>&1 && mv "$o.tmp.npz" "$o" || echo "failed: $p"
  done'
# every parcel file must have its sample; check_samples.py checks the times and the contents
n=0; for p in "$CASE"/out/parcels_*.bin; do [ -s "$SAMPLES/$(basename "$p" .bin).npz" ] || { echo "no sample for $p"; n=$((n+1)); }; done
echo "$n samples missing"; [ $n -eq 0 ]
