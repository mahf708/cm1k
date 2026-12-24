#!/bin/bash
# MAGIC Leg 15A for cm1k: grid and physics of Maria's SS11 (les_SCT_SS11 in cm1-ucla), forcing of E3SM's case library.
#   make_case.sh <MAGIC_iopfile_4scam.nc> <SCM_MAGIC_15A_sst_...nc> <clone of cm1-ucla> <out dir> [more options for iop2cm1k.py]
# HOURS (default 78, as the DP-SCREAM script) and PYTHON can be set. docs/reports/18_magic.md
set -euo pipefail
iop=$1 sst=$2 ucla=$3 out=$4; shift 4
here=$(cd "$(dirname "$0")" && pwd)
ss11=$ucla/cm1r21.0/run/config_files/les_SCT_SS11
mkdir -p "$out"
# Start at 05:30, not 05:27 as in E3SM: the file's record of 05:27 has a false wind of -36 m/s at the ground.
{ cat "$ss11/namelist.input"
  cat <<'N'

! MAGIC Leg 15A
 &param1
 hifrqfrq = -1.0,
 /
 &param2
 testcase = 17, irandp = 1, pert_ztop = 900.0, irdamp = 1,
 /
 &param3
 umove = -3.0, vmove = -6.0, ndcnst = 50.0,
 /
N
} > "$out/base.input"
"${PYTHON:-python3}" "$here/../iop/iop2cm1k.py" "$iop" --sst-file "$sst" --start 2013-07-21T05:30 --hours "${HOURS:-78}" \
  --top 6100 --nudge-uv 3 --namelist "$out/base.input" --out "$out" "$@"
cp "$ss11/input_grid_z" "$out/"
