#!/bin/bash
# replay_all.sh <case dir> <build> <routine>: replay every dumped step of every rank and compare with the dumped outputs
W=${CM1PORT:-/pscratch/sd/m/mahf708/cm1port}; c=$1; X=$W/build/$2/replay/replay_$3.exe; O=$c/replay_$3; mkdir -p $O
CMP=$W/cm1k/oracle/cmproutine.py
one() { d=$1; n=$(echo "${d#$c/dump/}" | tr / _); srun --exact -N 1 ${POOL_NODES:+-w $POOL_NODES} -n 1 -c 2 --mem=8G $X $d $O/$n > $O/$n.log 2>&1 && grep -q 'REPLAY DONE' $O/$n.log && echo "$n $(python3 $CMP $d/out $O/$n | tr '\n' ';')" || echo "$n REPLAY FAILED"; }
export -f one; export c X O CMP
ls -d $c/dump/routine/$3/step_* $c/dump/rank_*/routine/$3/step_* 2>/dev/null | xargs -P ${NPAR:-24} -I{} bash -c 'one {}' | sort > $O/summary.txt
echo "$c $3: $(wc -l < $O/summary.txt) replays, $(grep -c 'BIT-IDENTICAL' $O/summary.txt) bit-identical"; grep -v BIT-IDENTICAL $O/summary.txt | head -5
[ $(grep -vc BIT-IDENTICAL $O/summary.txt) = 0 ]
