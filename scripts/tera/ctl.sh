#!/bin/bash
#SBATCH -A cli115 -p batch -q normal -N 1 -t 00:10:00 -J ctl
#SBATCH -o /lustre/orion/cli115/proj-shared/mahf708/cm1k/tera/logs/%x.%j.log
# Control: does the fixed-checksum test of main (5a6d181) pass on Frontier?
T=/lustre/orion/cli115/proj-shared/mahf708/cm1k/tera; export CM1K_RRTMG_DATA_DIR=$T/main_ref/tests/radiation/data; source $T/main_ref/scripts/frontier/env.sh >/dev/null 2>&1
cd $T/build_mainref_sp && ctest -R diagnostics_tests_np1 -V 2>&1 | grep -E "bits|FAILED|passed|assertions"
