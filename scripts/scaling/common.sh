# Sourced by the job scripts. run <label> <nodes> <ranks> <node list or -> <nx> <ny> [cm1k_run arguments]: one run, 8 GCDs per node, one line of results.
# Returns the code of the run, so that a job deletes or reuses its files only after success: run ... && rm ...
F=/lustre/orion/cli115/proj-shared/mahf708/cm1k; S=$F/scale; EXE=${EXE:-$S/bin/cm1k_run}; V=$S/runs/$SLURM_JOB_NAME.$SLURM_JOB_ID; mkdir -p $V
source $F/cm1k/scripts/frontier/env.sh >/dev/null 2>&1
# GPU IPC with the signal cache (job 6204833: 16 of 16 restart tests pass, as fast as the default)
export MPICH_GPU_IPC_ENABLED=1 GTL_ENABLE_HSA_IPC_SIGNAL_CACHE=1 HSA_ENABLE_IPC_MODE_LEGACY=1
export CM1K_TILE=${CM1K_TILE-128,2,1} CM1K_RRTMG_DATA_DIR=$F/cm1k/tests/radiation/data
NML=$F/cm1-ucla/cm1r21.0/run/config_files/les_ShallowCuPrecip/namelist.input
# RICO sounding and forcing with the physics switches of the MAGPIE runs: radiation, sfcmodel 3, moving grid, tconfig 2. 164 levels below the top of the
# sounding (4 km); the cost per point does not depend on the level heights.
GIGA=(--set dx=40.0 --set dy=40.0 --set dz=24.3 --set nz=164 --set dtl=2.0 --set adapt_dt=0 --set radopt=2 --set dtrad=60.0 --set sfcmodel=3 --set tconfig=2
      --set imove=1 --set umove=-6.0 --set vmove=-3.8 --set hour=16 --set statfrq=60.0 --set diagfrq=0.0 --set tapfrq=0.0 --set rstfrq=0.0 --checksum)
run() { local l=$1 N=$2 n=$3 w=$4 x=$5 y=$6 t=$SECONDS rc; shift 6; mkdir -p $V/$l
  srun --exact -N $N -n $n --ntasks-per-node=$((n/N)) $([ $w = - ] || echo -w $w) -c 7 --mem=${MEM:-0} --gpus-per-task=1 --gpu-bind=closest \
    $EXE $NML "${GIGA[@]}" --set nx=$x --set ny=$y --out $V/$l "$@" > $V/$l.log 2>&1 < /dev/null; rc=$?
  echo "$l: $x x $y, $n GCDs, rc=$rc, wall $((SECONDS-t)) s | $(grep -oE '[0-9.]+ s/step, [0-9.e+]+ point-steps/s' $V/$l.log) | $(grep -oE 'radiation: .*slowest rank' $V/$l.log) | $(grep -oE 'checksum .*' $V/$l.log | tail -2 | tr '\n' ' ')"
  grep -E '^(wrote|read|netCDF output)' $V/$l.log | sed 's/^/    /'; [ $rc = 0 ] || grep -vE '^(step|cm1k:)' $V/$l.log | sort | uniq -c | sort -rn | head -8; return $rc; }
