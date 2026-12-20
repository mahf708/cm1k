#!/bin/bash
#SBATCH -A cli115 -p batch -q debug -N 9 -t 01:00:00 -J s1
#SBATCH -o /lustre/orion/cli115/proj-shared/mahf708/cm1k/scale/logs/%x.%j.log
# Grid A (5000 x 5000 x 164) and weak scaling up to it on 8 nodes; on the ninth node the memory limit of one GCD, then a run into the cloudy state.
source /lustre/orion/cli115/proj-shared/mahf708/cm1k/scale/jobs/common.sh; date; H=($(scontrol show hostnames)); j() { local IFS=,; echo "$*"; }
( M=$V/mem; srun --exact --overlap -N 1 -n 1 -w ${H[8]} -c 1 --mem=1G --gpus=0 bash $S/jobs/vram.sh $M & sleep 2
  for x in 400 625 800 900 960 1000 1030 1060; do MEM=60G run mem_$x 1 1 ${H[8]} $x $x --steps 2 & p+=($!); done; wait "${p[@]}"; touch $M.stop; wait; echo "MiB used: $(cat $M.max)"
  run cloudy 1 8 ${H[8]} 2500 1250 --steps 2250 --set dtrad=300.0 ) &
B=$!
run weak_1 1 1 ${H[0]} 625 625 --steps 60 & a=$!; run weak_8 1 8 ${H[1]} 2500 1250 --steps 60 & b=$!
run weak_16 2 16 $(j ${H[@]:2:2}) 2500 2500 --steps 60 & c=$!; run weak_32 4 32 $(j ${H[@]:4:4}) 5000 2500 --steps 60 & d=$!; wait $a $b $c $d; date
A=$(j ${H[@]:0:8})
run A_64 8 64 $A 5000 5000 --steps 60
run A_32 4 32 $(j ${H[@]:0:4}) 5000 5000 --steps 30 & a=$!; run A_32dt3 4 32 $(j ${H[@]:4:4}) 5000 2500 --steps 40 --set dtl=3.0 & b=$!; wait $a $b; date
run io_64 8 64 $A 5000 5000 --steps 4 --set tapfrq=8.0 --set rstfrq=8.0 --set diagfrq=8.0 --stripes 32
run io_read 8 64 $A 5000 5000 --steps 6 --restart-file $V/io_64/restart_00000004.nc
run io_straight 8 64 $A 5000 5000 --steps 6
rm -f $V/io_64/cm1out_0*.nc $V/io_64/restart_*.nc
run io_64s 8 64 $A 5000 5000 --steps 4 --set tapfrq=8.0 --set rstfrq=8.0 --stripes 128 --io-hint striping_factor=128
rm -f $V/io_64s/cm1out_0*.nc $V/io_64s/restart_*.nc; date; wait $B; date
