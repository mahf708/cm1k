#!/bin/bash
#SBATCH -A cli115 -p batch -q normal -N 3 -t 00:30:00 -J val16
#SBATCH -o /lustre/orion/cli115/proj-shared/mahf708/cm1k/scale/logs/%x.%j.log
# Tests of a build (default: tune): unit tests with GPU IPC on (node 1), Fortran comparisons (node 2), restarts (node 3).
W=/lustre/orion/cli115/proj-shared/mahf708/cm1k; B=${BUILD:-tune}; V=/lustre/orion/cli115/proj-shared/mahf708/cm1k/scale/runs/val_$SLURM_JOB_ID; mkdir -p $V; cd $V
source $W/cm1k/scripts/frontier/env.sh >/dev/null 2>&1; env | grep -E '^(GTL|HSA|MPICH_GPU)'; date; H=($(scontrol show hostnames))
export CM1K_RRTMG_DATA_DIR=$W/cm1k/tests/radiation/data
R=$W/runs/cloudy_ref; D=$W/runs/routine; X=tests/validation/cm1k_validate; C=$W/cm1-ucla/cm1r21.0/run/config_files; G="--gpus-per-task=1 --gpu-bind=closest"
for p in sp dp; do ( cd /lustre/orion/cli115/proj-shared/mahf708/cm1k/scale/build_pr16_$p; sed -E "s/srun (-N 1 -w [^ ]+ --mem=20G )?-n/srun -N 1 -w ${H[0]} --mem=20G -n/" -i $(find tests -name CTestTestfile.cmake)
  for i in 1 2 3; do ctest -j 4 --timeout 200 --output-on-failure > $V/ctest_${p}_$i.log 2>&1; echo "ctest $p $i: $(grep 'tests passed' $V/ctest_${p}_$i.log)"; done ) & done
val() { local p=$1 n=$2 l=$3; shift 3; srun --exact -N 1 -w ${H[1]} -n $n -c 1 --mem=30G $G /lustre/orion/cli115/proj-shared/mahf708/cm1k/scale/build_pr16_$p/$X "$@" > $V/$l.log 2>&1 < /dev/null; local rc=$?; echo "$l rc=$rc $(grep -E '^(PASS|FAIL)' $V/$l.log) identical $(grep -c 'identical$' $V/$l.log) of $(grep -c 'max|ref|' $V/$l.log)"; }
( for p in sp dp; do val $p 1 bomex_$p $R/c_bomex_$p stages 1201 1210 1300 & val $p 1 rico_$p $R/c_rico_$p stages 2881 2890 2980 & val $p 1 super_$p $R/c_super_$p stages 225 300 600 900 & val $p 1 dynz_$p $D/dynz_${p}_n1 stages 1 2 10 100 & done; wait
  val sp 1 run_bomex $R/c_bomex_sp run 1200 1300 --init & val sp 4 run_rico4 $R/c_rico_sp run 2880 2980 --init & wait ) &
rst() { local n=$1 c=$2 p=$3 a=$4 b=$5 dt=$6 r x=$(printf %08d $4) y=$(printf %08d $5) d=$V/$1_$3; mkdir -p $d; cp $C/$c/LANDUSE.TBL $d 2>/dev/null; cd $d
  local S="--set adapt_dt=0 --set dtl=$dt --set rstfrq=$((a*dt)).0 --set timax=$((b*dt)).0 --checksum --no-netcdf" E="srun --exact -N 1 -w ${H[2]} -c 1 --mem=60G $G"
  $E -n 4 /lustre/orion/cli115/proj-shared/mahf708/cm1k/scale/build_pr16_$p/src/cm1k_run $C/$c/namelist.input $S --out $d/s4 > s4.log 2>&1 || { echo "$n $p straight FAILED"; return; }
  $W/tools/rstsums.py $d/s4/restart_$y.nc > s4.sums; [ -s s4.sums ] || { echo "$n $p: no checksums"; return; }
  for r in 1 3 8; do $E -n $r /lustre/orion/cli115/proj-shared/mahf708/cm1k/scale/build_pr16_$p/src/cm1k_run $C/$c/namelist.input $S --restart-file $d/s4/restart_$x.nc --out $d/r$r > r$r.log 2>&1; $W/tools/rstsums.py $d/r$r/restart_$y.nc > r$r.sums
    cmp -s s4.sums r$r.sums && e=identical || e=DIFFERENT; echo "restart $n $p 4->$r: $e ($(wc -l < r$r.sums) lines)"; done; }
( rst bomex les_ShallowCu sp 400 800 3 & rst bomex les_ShallowCu dp 400 800 3 & wait; rst rico les_ShallowCuPrecip sp 600 900 5 & rst rico les_ShallowCuPrecip dp 600 900 5 & wait ) & wait; date
