#!/bin/bash
# replay_rrtmg.sh <case dir> <build>: replay the RRTMG calls of every rank and dumped step and compare the lw, sw and out stages
W=${CM1PORT:-/pscratch/sd/m/mahf708/cm1port}; export c=$PWD/$1 X=$W/build/$2/replay/replay_rrtmg.exe CMP=$W/cm1k/oracle/cmproutine.py; export O=$c/replay_rrtmg; mkdir -p $O
one() { d=$1; n=$(echo "${d#$c/dump/}" | tr / _); cd $c; srun --exact -N 1 ${POOL_NODES:+-w $POOL_NODES} -n 1 -c 2 --mem=4G $X $d $O/$n > $O/$n.log 2>&1 && grep -q 'REPLAY DONE' $O/$n.log || { echo "$n REPLAY FAILED"; return; }
  for s in lw sw out; do echo "$n $s $(python3 $CMP $d/$s $O/$n/$s | tr '\n' ';')"; done; }
export -f one
ls -d $c/dump/routine/rrtmg/step_* $c/dump/rank_*/routine/rrtmg/step_* 2>/dev/null | xargs -P ${NPAR:-48} -I{} bash -c 'one {}' | sort > $O/summary.txt
echo "$1 rrtmg: $(wc -l < $O/summary.txt) comparisons, $(grep -c 'BIT-IDENTICAL' $O/summary.txt) bit-identical"; grep -v BIT-IDENTICAL $O/summary.txt | cut -c1-400 | head -5
[ -s $O/summary.txt ] && [ $(grep -vc BIT-IDENTICAL $O/summary.txt) = 0 ]
