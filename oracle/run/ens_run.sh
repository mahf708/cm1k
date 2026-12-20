#!/bin/bash
# ens_run.sh <bomex|rico> <member|stock> <ranks> [build]: one full-length run of a stock LES case (BOMEX 6 h, RICO 24 h) for the seed ensemble.
# The namelist is the stock one (adaptive dt, output, stats, diagnostics and restart intervals unchanged); only ppnode = ranks is set.
# member 0: the stock random numbers; 1, 2, ...: CM1_SEED_MEMBER (needs a build_seed.sh build). "stock" runs the unmodified build sp.
# EXTRA="name=value ..." makes further namelist changes (TAG=_x then keeps the directory apart).
# Output in ${ENSDIR:-$CM1PORT/runs/ens}/<case>_m<NN>. Run it again after an interruption: it goes on from the last complete
# restart file, with irst=1, rstnum=N and restart_reset_frqtim=.false. (keeps the output times of the first run).
W=${CM1PORT:-/pscratch/sd/m/mahf708/cm1port}; R=${ENSDIR:-$W/runs/ens}
case $1 in bomex) C=les_ShallowCu;; rico) C=les_ShallowCuPrecip;; *) exit 1;; esac
C=$W/cm1-ucla/cm1r21.0/run/config_files/$C
if [ "$2" = stock ]; then d=$R/$1_stock; B=${4:-sp}; m=0; else m=$2; d=$R/$1_m$(printf %02d $m)$TAG; B=${4:-seed_sp}; fi
export CM1_SEED_MEMBER=$m; [ $2 = stock ] && unset CM1_SEED_MEMBER
mkdir -p $d; cd $d || exit 1
[ -e COMPLETE ] && { echo "$d already complete"; exit 0; }
nl() { sed -i -E "s/^( *$1 *=) *[^,]*,/\1 $2,/" namelist.input; }
cp -n $C/LANDUSE.TBL .; cp $C/namelist.input .; nl ppnode $3; for kv in $EXTRA; do nl ${kv%=*} ${kv#*=}; done
n=0
if [ -e cm1.log ]; then   # resume: newest restart file finished at least 30 s before the log's last line
  t=$(stat -c %Y cm1.log)
  for f in $(ls -r cm1rst_0*.nc 2>/dev/null); do [ $(( $(stat -c %Y $f) + 30 )) -lt $t ] && { n=$(echo $f | sed -E 's/cm1rst_0*([0-9]+).*/\1/'); break; }; done
  k=1; while [ -e cm1.log.$k ]; do k=$((k+1)); done; mv cm1.log cm1.log.$k
  [ $n -gt 0 ] && { nl irst 1; nl rstnum $n; nl restart_reset_frqtim .false.; }
fi
diff $C/namelist.input namelist.input > namelist.diff; echo "$(date) $1 $2 build=$B ranks=$3 job=$POOL_JOBID restart_from=$n" | tee -a legs.txt
ulimit -c 0; s=$SECONDS
srun --exact -N 1 ${ENS_NODE:+-w $ENS_NODE} -n $3 -c 2 --cpu-bind=cores --mem=200G ${KILL_AFTER:+timeout $KILL_AFTER} $W/build/$B/run/cm1.exe > cm1.log 2>&1
rc=$?; e=$(grep -c 'Program terminated normally' cm1.log); echo "$(date) rc=$rc normal_ends=$e wall=$((SECONDS-s))s" | tee -a legs.txt
[ $rc = 0 ] && [ $e -ge 1 ] && touch COMPLETE
