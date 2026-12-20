#!/bin/bash
#SBATCH -A cli115 -p batch -q normal -N 8 -t 01:00:00 -J film
#SBATCH -o /lustre/orion/cli115/proj-shared/mahf708/cm1k/scale/logs/%x.%j.log
# RICO on 2048 x 2048 x 100 points (205 km) for 36 h with maps every minute, for films. Continues from the newest restart file if there is one.
F=/lustre/orion/cli115/proj-shared/mahf708/cm1k; S=$F/scale; R=$S/runs/rico205; mkdir -p $R/out; cd $R; date
[ -e $R/done ] && { echo "already finished"; exit 0; }
source $S/gallery/scripts/frontier/env.sh >/dev/null 2>&1
export MPICH_GPU_IPC_ENABLED=1 HSA_ENABLE_IPC_MODE_LEGACY=1
C=$F/cm1-ucla/cm1r21.0/run/config_files/les_ShallowCuPrecip; cp -n $F/cm1-ucla/cm1r21.0/run/config_files/les_ShallowCu/LANDUSE.TBL .
off=(); for v in $(grep -oE '^ *output_[a-z0-9_]+ *= *[1-9]' $C/namelist.input | sed -E 's/ *=.*//'); do case $v in output_format|output_filetype) ;; *) off+=(--set $v=0);; esac; done
A=("${off[@]}" --set dtl=5.0 --set adapt_dt=1 --set imove=1 --set umove=-6.0 --set vmove=-3.8 --set tapfrq=60.0 --set output_maps=1 --set map_z1=300.0 --set map_z2=1000.0 --set map_z3=2000.0
   --set output_wpaths=1 --set output_rain=2 --set output_sfcdiags=0)
X=$S/build_gallery_sp/src/cm1k_run; G="-c 7 --gpus-per-task=1 --gpu-bind=closest"
if [ ! -e $R/smoke.ok ]; then mkdir -p smoke     # one GPU, the small domain, 20 minutes, then a continuation
  srun --exact -N 1 -n 1 $G $X $C/namelist.input "${A[@]}" --set timax=1200.0 --set rstfrq=600.0 --out smoke > smoke.log 2>&1 && $S/filmenv/bin/python - <<'P' && touch $R/smoke.ok
import netCDF4 as nc
d = nc.Dataset("smoke/cm1out_000021.nc"); need = "cwp lwp ctop cbase th1 qv1 rain2 time xh w_z1 w_z2 w_z3".split()
missing = [v for v in need if v not in d.variables]; big = [v for v in d.variables if d[v].ndim > 3]
print("time", float(d["time"][0]), "missing", missing, "3-d fields", big); assert not missing and not big
P
  [ -e smoke.ok ] || { echo "smoke test failed"; tail -20 smoke.log; exit 1; }; fi
r=$(ls out/restart_*.nc 2>/dev/null | tail -1); echo "start: ${r:-cold}"
srun -N 8 -n 64 --ntasks-per-node=8 $G $X $C/namelist.input "${A[@]}" --set nx=2048 --set ny=2048 --set timax=129600.0 --set rstfrq=21600.0 --checksum ${r:+--restart-file $r} --out out > run.$SLURM_JOB_ID.log 2>&1
rc=$?; echo "rc=$rc"; [ $rc = 0 ] && touch $R/done; tail -4 run.$SLURM_JOB_ID.log; ls out | wc -l; date
