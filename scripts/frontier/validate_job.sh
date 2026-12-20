#!/bin/bash
#SBATCH -A cli115 -p batch -q debug -N 4 -t 01:00:00 -S 0 -J cm1k-val
#SBATCH -o /lustre/orion/cli115/proj-shared/mahf708/cm1k/logs/%x.%j.log
# Fortran references on nodes 1 (SP) and 2 (DP); unit tests and validation of the HIP build on nodes 3 (SP) and 4 (DP).
export W=/lustre/orion/cli115/proj-shared/mahf708/cm1k CM1PORT=/lustre/orion/cli115/proj-shared/mahf708/cm1k CPT=1 MEM=80G
export PY=/opt/cray/pe/python/3.11.7/bin/python3 O=$CM1PORT/cm1k/oracle
cd $W; V=$W/runs/val_$SLURM_JOB_ID; export V; mkdir -p $V
N=($(scontrol show hostnames $SLURM_JOB_NODELIST)); echo "nodes ${N[*]}"; date
one() { # case label, node, precision, log name, ranks, args: one validation
  local n=$1 p=$2 l=$3 r=$4; shift 4
  ( source $W/cm1k/scripts/frontier/env.sh >/dev/null 2>&1
    srun --exact -N 1 -w $n -n $r -c 1 --mem=20G --gpus-per-task=1 --gpu-bind=closest $W/build/hip_$p/tests/validation/cm1k_validate "$@" > $V/$l.log 2>&1
    echo "$(date +%T) $l rc=$? $(grep -E '^(PASS|FAIL)' $V/$l.log) | identical $(grep -c 'identical$' $V/$l.log) of $(grep -c 'max|ref|' $V/$l.log)" ); }
ora() { ( source $W/cm1k/oracle/env_frontier.sh >/dev/null 2>&1; bash $W/cm1k/oracle/run/rrun.sh "$@" ); }
asm() { # run dir, prec node: make a one-rank case
  local o=$W/runs/cloudy_ref/$1; mkdir -p $o/dump; cp $W/runs/routine/$1/{namelist.input,namelist.diff,LANDUSE.TBL} $o/; sed -i -E 's/^( ppnode *= *)[0-9]+,/\11,/' $o/namelist.input
  srun --exact -N 1 -w $2 -n 1 -c 4 --mem=60G env NPAR=4 $PY $O/globaldump.py $W/runs/routine/$1/dump $o/dump > $V/$1.asm.log 2>&1; echo "$(date +%T) asm $1 rc=$?"; }
prec() { local p=$1 c=$2 g=$3; export POOL_NODES=$c   # precision, CPU node, GPU node
  ( source $W/cm1k/scripts/frontier/env.sh >/dev/null 2>&1; cd $W/build/hip_$p; export SLURM_NODELIST=$g SLURM_MEM_PER_NODE=20G
    sed "s/srun -n/srun -N 1 -w $g --mem=20G -n/" -i $(find tests -name CTestTestfile.cmake)
    ctest -j 4 --output-on-failure > $V/ctest_$p.log 2>&1; echo "$(date +%T) ctest $p rc=$? $(grep 'tests passed' $V/ctest_$p.log)" ) &
  S=0,1,2,9,10,99,100
  for k in dyn dynz bomex rico; do ( ora ${k}_${p}_n1 $k oracle_$p 1 100 - - $S 1,2,10,100; d=$W/runs/routine/${k}_${p}_n1
     one $g $p ${k}_${p}.stages 1 $d stages 1 2 10 100; one $g $p ${k}_${p}.init 1 $d init; one $g $p ${k}_${p}.run 1 $d run 1 10 100 --init ) & done
  ( ora c_bomex_$p bomex oracle_$p 12 1300 - - 0,1200,1201,1209,1210,1299,1300 1201,1210,1300; asm c_bomex_$p $c; d=$W/runs/cloudy_ref/c_bomex_$p
    one $g $p c_bomex_$p.stages 1 $d stages 1201 1210 1300; one $g $p c_bomex_$p.run 1 $d run 1200 1300 --init; one $g $p c_bomex_$p.run4 4 $d run 1200 1300 --init ) &
  ( ora c_rico_$p rico oracle_$p 44 2980 - - 0,2880,2881,2889,2890,2979,2980 2881,2890,2980; asm c_rico_$p $c; d=$W/runs/cloudy_ref/c_rico_$p
    one $g $p c_rico_$p.stages 1 $d stages 2881 2890 2980; one $g $p c_rico_$p.run 1 $d run 2880 2980 --init; one $g $p c_rico_$p.run4 4 $d run 2880 2980 --init ) &
  ( ora c_super_$p supercell oracle_$p 4 900 - - 0,224,225,299,300,599,600,899,900 225,300,600,900; asm c_super_$p $c; one $g $p c_super_$p.stages 1 $W/runs/cloudy_ref/c_super_$p stages 225 300 600 900 ) &
  wait; }
prec sp ${N[0]} ${N[2]} & prec dp ${N[1]} ${N[3]} & wait; date
