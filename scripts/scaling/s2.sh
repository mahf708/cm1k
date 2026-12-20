#!/bin/bash
#SBATCH -A cli115 -p batch -N 512 -t 00:30:00 -J s2
#SBATCH -o /lustre/orion/cli115/proj-shared/mahf708/cm1k/scale/logs/%x.%j.log
# Strong scaling of grids A, B and C, weak scaling at 625 x 625 x 164 per GCD to 4096 GCDs.
# Runs that fit side by side on different nodes run at the same time; the runs on all nodes run alone.
EXE=/lustre/orion/cli115/proj-shared/mahf708/cm1k/scale/bin/cm1k_run.s2; source /lustre/orion/cli115/proj-shared/mahf708/cm1k/scale/jobs/common.sh; date; H=($(scontrol show hostnames)); j() { local IFS=,; echo "$*"; }
sbcast -pf $EXE /tmp/cm1k_run && EXE=/tmp/cm1k_run
at() { j "${H[@]:$1:$2}"; }            # nodes first, count
r() { run "$@" & }                     # in the background
# group 1: 16 + 32 + 64 + 80 + 64 + 128 + 128 = 512 nodes
r A_128   16  128 $(at 0 16)    5000  5000 --steps 60
r B_256   32  256 $(at 16 32)  10000 10000 --steps 60 --set dx=20.0 --set dy=20.0 --set dtl=1.0 --set statfrq=30.0 --set dtrad=30.0
r B_512   64  512 $(at 48 64)  10000 10000 --steps 60 --set dx=20.0 --set dy=20.0 --set dtl=1.0 --set statfrq=30.0 --set dtrad=30.0
r C_640   80  640 $(at 112 80) 10000 10000 --steps 30 --set dx=20.0 --set dy=20.0 --set nz=400 --set dz=9.95 --set dtl=1.0 --set statfrq=30.0 --set dtrad=30.0
r weak_512 64 512 $(at 192 64) 20000 10000 --steps 60
r B_1024 128 1024 $(at 256 128) 10000 10000 --steps 60 --set dx=20.0 --set dy=20.0 --set dtl=1.0 --set statfrq=30.0 --set dtrad=30.0
r C_1024 128 1024 $(at 384 128) 10000 10000 --steps 30 --set dx=20.0 --set dy=20.0 --set nz=400 --set dz=9.95 --set dtl=1.0 --set statfrq=30.0 --set dtrad=30.0
wait; date
# group 2: 32 + 64 + 256 + 128 = 480 nodes
B=(--set dx=20.0 --set dy=20.0 --set dtl=1.0 --set statfrq=30.0 --set dtrad=30.0); C=("${B[@]}" --set nz=400 --set dz=9.95)
r A_256      32  256 $(at 0 32)     5000  5000 --steps 60
r A_512      64  512 $(at 32 64)    5000  5000 --steps 60
r B_2048    256 2048 $(at 96 256)  10000 10000 --steps 60 "${B[@]}"
r weak_1024 128 1024 $(at 352 128) 20000 20000 --steps 60
wait; date
# group 3: 256 + 256 nodes
r weak_2048 256 2048 $(at 0 256)   40000 20000 --steps 60
r C_2048    256 2048 $(at 256 256) 10000 10000 --steps 60 "${C[@]}"
wait; date
run weak_4096 512 4096 - 40000 40000 --steps 60
run C_4096    512 4096 - 10000 10000 --steps 60 "${C[@]}"
run B_4096    512 4096 - 10000 10000 --steps 60 "${B[@]}"; date
