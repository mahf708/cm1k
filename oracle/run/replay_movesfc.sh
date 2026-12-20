#!/bin/bash
# replay_movesfc.sh <case dir> <build> <step,..>: merge the movesfc dumps of all ranks, replay them on one rank and compare
W=${CM1PORT:-/pscratch/sd/m/mahf708/cm1port}; c=$1; X=$W/build/$2/replay/replay_movesfc.exe; O=$c/replay_movesfc; P=$W/cm1k/oracle; mkdir -p $O/merged; bad=0
for s in ${3//,/ }; do n=$(printf 'step_%06d' $s)
  python3 $P/mergedump.py $c/dump movesfc $s $O/merged/$n > $O/$n.merge.log 2>&1 && srun --exact -N 1 ${POOL_NODES:+-w $POOL_NODES} -n 1 -c 2 --mem=8G $X $O/merged/$n $O/$n > $O/$n.log 2>&1 && grep -q 'REPLAY DONE' $O/$n.log \
    && r=$(python3 $P/cmproutine.py $O/merged/$n/out $O/$n | tr '\n' ';') || r="FAILED $r"
  echo "$c movesfc $n: $r sub-steps: $(grep -c 'sub-steps' $O/$n.log)"; [[ $r == *BIT-IDENTICAL* ]] || bad=1
done; exit $bad
