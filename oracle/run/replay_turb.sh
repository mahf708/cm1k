#!/bin/bash
# replay_turb.sh <case dir> <build> <ranks> <steps,..>: replay the surface layer and subgrid turbulence from step_N and step_N.s3 with the
# ranks of the dump, and compare every local array (halos included) with step_N.sgs
W=${CM1PORT:-/pscratch/sd/m/mahf708/cm1port}; c=$1; O=$c/replay_turb; mkdir -p $O; CMP=$W/cm1k/oracle/cmproutine.py; : > $O/summary.txt
one() { s=$1; srun --exact -N 1 ${POOL_NODES:+-w $POOL_NODES} -n $N -c 2 --cpu-bind=cores --mem=${MEM:-60G} $X $c/dump $s $O > $O/$s.log 2>&1; [ $(grep -c 'REPLAY DONE' $O/$s.log) = $N ] || { echo "$s REPLAY FAILED"; return; }
  p=$(printf 'step_%06d.sgs' $s); for d in $(ls -d $c/dump/$p $c/dump/rank_*/$p 2>/dev/null); do echo "${d#$c/dump/} $(python3 $CMP $d $O/${d#$c/dump/} --common | tr '\n' ';')"; done; }
export N=$3 X=$W/build/$2/replay/replay_turb.exe
for s in ${4//,/ }; do one $s >> $O/summary.txt; done
echo "$c turb: $(wc -l < $O/summary.txt) comparisons, $(grep -c 'BIT-IDENTICAL' $O/summary.txt) bit-identical"; grep -v BIT-IDENTICAL $O/summary.txt | head -3
[ $(grep -vc BIT-IDENTICAL $O/summary.txt) = 0 ]
