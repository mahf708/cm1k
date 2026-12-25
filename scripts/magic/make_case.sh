#!/bin/bash
# MAGIC Leg 15A for cm1k: grid and physics of Maria's SS11 (les_SCT_SS11 in cm1-ucla), forcing of E3SM's case library.
#   make_case.sh <MAGIC_iopfile_4scam.nc> <SCM_MAGIC_15A_sst_...nc> <clone of cm1-ucla> <out dir> [more options for iop2cm1k.py]
# NC (droplets per cm3, default 65: the mean of 47 to 92 in the LES of McGibbon and Bretherton), HOURS (default 78, as the DP-SCREAM script) and PYTHON can be set.
set -euo pipefail
# The model ends at 6 km. Theta and vapour are nudged to the file above 4 to 5 km, far above the inversion, in place of the air that is not simulated.
# E3SM's script nudges the wind only: NUDGE_TQ= (empty) does the same.
# START=file starts from the file's sounding, which has no cloud; the default is the mixed layer with a cloud of mixed_start.py.
NUDGE_TQ=${NUDGE_TQ---nudge-tq 3 --nudge-tq-above 4000 5000}
# The surface pressure follows the file and the sun is that of the moving ship: FOLLOW= (empty) leaves both out, as E3SM's script.
iop=$1 sst=$2 ucla=$3 out=$4; shift 4
here=$(cd "$(dirname "$0")" && pwd)
ss11=$ucla/cm1r21.0/run/config_files/les_SCT_SS11
FOLLOW=${FOLLOW---surface-pressure --track $here/ship_track.txt}
mkdir -p "$out"
# Start at 05:30, not 05:27 as in E3SM: the file's record of 05:27 has a false wind of -36 m/s at the ground.
{ cat "$ss11/namelist.input"
  cat <<N

! MAGIC Leg 15A
 &param1
 hifrqfrq = -1.0,
 /
 &param2
 testcase = 17, irandp = 1, pert_ztop = 900.0, irdamp = 1,
 /
 &param3
 umove = -3.5, vmove = -5.7, ndcnst = ${NC:-65.0},
 /
 &cm1k
 fix_top_subsidence = 2,
 /
N
} > "$out/base.input"
"${PYTHON:-python3}" "$here/../iop/iop2cm1k.py" "$iop" --sst-file "$sst" --start 2013-07-21T05:30 --hours "${HOURS:-78}" \
  --top 6100 --nudge-uv ${NUDGE_UV:-0.5} $NUDGE_TQ $FOLLOW --namelist "$out/base.input" --out "$out" "$@"
cp "$ss11/input_grid_z" "$out/"
if [ "${START:-mixed}" = mixed ]; then
  mv "$out/input_sounding" "$out/input_sounding_file"
  tmp=$(mktemp -d)
  cp -r "$out/." "$tmp/in" && mv "$tmp/in/input_sounding_file" "$tmp/in/input_sounding"
  "${PYTHON:-python3}" "$here/mixed_start.py" "$tmp/in" "$out"
  rm -r "$tmp"
fi
