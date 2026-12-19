#!/bin/bash
# mkref.sh <source case> <out name> <sp|dp> <stage steps,..> <turb|noturb> [morrison steps,..]: one-rank case runs/cloudy_ref/<out name> with halos,
# tested with the dycore validator and (turb) the 1-rank turbulence replay; Morrison arguments merged into <out name>/morrison and replayed
W=/pscratch/sd/m/mahf708/cm1port; R=$W/runs/cloudy_ref; n=$2; o=$R/$n; cd $W/runs/routine; B=$W/build/oracle4_$3; O=$W/cm1k/oracle
[ -e $o ] && { echo "$o exists"; exit 1; }; mkdir -p $o/dump $R/test
cp $1/namelist.input $1/namelist.diff $1/LANDUSE.TBL $o/; sed -i -E 's/^( ppnode *= *)[0-9]+,/\11,/' $o/namelist.input; echo "assembled by oracle/globaldump.py and mergedump.py from $W/runs/routine/$1 (build oracle4_$3)" > $o/SOURCE.txt
S="srun --exact -N 1 -w $POOL_NODES --cpu-bind=cores"
$S -n 1 -c 128 --mem=300G env NPAR=16 python3 $O/globaldump.py $1/dump $o/dump > $R/test/$n.assemble.log 2>&1 || { tail -n 3 $R/test/$n.assemble.log; exit 1; }
echo "$n assembled $(grep -c assembled $R/test/$n.assemble.log) directories"
$S -n 4 -c 2 --mem=100G $W/dyncore/validate/final2/validate_$3 $o stages ${4//,/ } > $R/test/$n.validate.log 2>&1 & v=$!
[ $5 = turb ] && for s in ${4//,/ }; do ( $S -n 1 -c 2 --mem=30G $B/replay/replay_turb.exe $o/dump $s $R/test/$n > $R/test/$n.replay_$s.log 2>&1; p=$(printf 'step_%06d.sgs' $s); echo "$n turb replay 1 rank $s: $(python3 $O/cmproutine.py $o/dump/$p $R/test/$n/$p --common | tail -n 4 | tr '\n' ';' | cut -c1-600)" ) & done
for s in ${6//,/ }; do ( p=$(printf 'step_%06d' $s); python3 $O/mergedump.py $1/dump morrison $s $o/morrison/$p && $S -n 1 -c 2 --mem=8G $B/replay/replay_morrison.exe $o/morrison/$p $R/test/$n/morrison_$s > $R/test/$n.morrison_$s.log 2>&1; echo "$n merged morrison $s: $(python3 $O/cmproutine.py $o/morrison/$p/out $R/test/$n/morrison_$s | tail -n 4 | tr '\n' ';')" ) & done; wait
echo "$n dycore validator: $(grep -E 'PASS|FAIL:' $R/test/$n.validate.log) identical $(grep -c identical $R/test/$n.validate.log) of $(grep -c 'max|ref|' $R/test/$n.validate.log); $(tail -n 2 $R/test/$n.validate.log | tr '\n' ' ' | cut -c1-300)"
