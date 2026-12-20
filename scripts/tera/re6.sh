#!/bin/bash
#SBATCH -A cli115 -p batch -q normal -N 2 -t 00:20:00 -S 0 -J re6
#SBATCH -o /lustre/orion/cli115/proj-shared/mahf708/cm1k/tera/logs/%x.%j.log
# rrtmg_tests on 3 and 4 ranks in both precisions (timed out in tv5 while Lustre was slow; re5 still named tv5's nodes)
F=/lustre/orion/cli115/proj-shared/mahf708/cm1k; T=$F/tera; V=$T/runs/val_$SLURM_JOB_ID; mkdir -p $V; H=($(scontrol show hostnames)); date
export CM1K_RRTMG_DATA_DIR=$T/cm1k/tests/radiation/data; source $T/cm1k/scripts/frontier/env.sh >/dev/null 2>&1
n=0; for p in sp dp; do ( cd $T/build_${p}2; sed -E "s/srun (-N 1 -w [^ ]+ --mem=20G )?-n/srun -N 1 -w ${H[$n]} --mem=20G -n/" -i $(find tests -name CTestTestfile.cmake)
  ctest -R "rrtmg_tests_np[34]" --timeout 600 > $V/ctest_$p.log 2>&1; echo "$(date +%T) rrtmg $p rc=$?: $(grep 'tests passed' $V/ctest_$p.log) $(grep -oE 'Test +#[0-9]+: rrtmg_tests_np[34] .*sec' $V/ctest_$p.log | tr -s ' .' ' ' | tr '\n' ';')" ) & n=$((n+1)); done
wait; date
