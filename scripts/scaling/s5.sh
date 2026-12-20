#!/bin/bash
#SBATCH -A cli115 -p batch -q debug -N 256 -t 00:50:00 -J s5
#SBATCH -o /lustre/orion/cli115/proj-shared/mahf708/cm1k/scale/logs/%x.%j.log
# PR 16 (A100 speed) on MI250X: new and old binary on the same nodes, and two cloudy hours of grid A to compare with s4's checksums.
source /lustre/orion/cli115/proj-shared/mahf708/cm1k/scale/jobs/common.sh; date; H=($(scontrol show hostnames)); at() { local IFS=,; echo "${H[*]:$1:$2}"; }
for b in s2 pr16; do sbcast -pf $S/bin/cm1k_run.$b /tmp/cm1k_$b; done
new() { EXE=/tmp/cm1k_pr16 run "$1_new" "${@:2}"; }; old() { EXE=/tmp/cm1k_s2 run "$1_old" "${@:2}"; }; both() { new "$@"; old "$@"; }
B=(--set dx=20.0 --set dy=20.0 --set dtl=1.0 --set statfrq=30.0 --set dtrad=30.0); C=("${B[@]}" --set nz=400 --set dz=9.95); n=$(at 64 128)
new cloudy 64 512 $(at 0 64) 5000 5000 --steps 3600 --set dtrad=300.0 --set diagfrq=600.0 &
( both B_1024 128 1024 $n 10000 10000 --steps 60 "${B[@]}"; both C_1024 128 1024 $n 10000 10000 --steps 60 "${C[@]}"; both A_512 64 512 $(at 64 64) 5000 5000 --steps 60 ) &
both B_256 32 256 $(at 192 32) 10000 10000 --steps 60 "${B[@]}" &
both A_128 16 128 $(at 224 16) 5000 5000 --steps 60 &
both A_64 8 64 $(at 240 8) 5000 5000 --steps 60 &
both weak_1 1 1 ${H[248]} 625 625 --steps 60 &
( M=$V/mem; srun --exact --overlap -N 1 -n 1 -w ${H[249]} -c 1 --mem=1G --gpus=0 bash $S/jobs/vram.sh $M & sleep 2
  for x in 625 900 960 985 1000 1015; do MEM=60G new mem_$x 1 1 ${H[249]} $x $x --steps 2 & p+=($!); done; wait "${p[@]}"; touch $M.stop; wait; echo "MiB used: $(cat $M.max)" ) &
wait; date
both B_2048 256 2048 - 10000 10000 --steps 60 "${B[@]}"; both C_2048 256 2048 - 10000 10000 --steps 60 "${C[@]}"; date
