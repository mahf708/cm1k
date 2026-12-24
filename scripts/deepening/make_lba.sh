#!/bin/bash
# LBA, 23 February 1999 (testcase = 20), for cm1k: the case les_LBA of cm1-ucla with the vertical grid it lacks.
#   make_lba.sh <clone of cm1-ucla> <out dir> <const|diurnal> [name=value ...]
# const: 161 and 343 W/m2 (Böing et al. 2012); diurnal: the fluxes of Grabowski et al. (2006), as in Khairoutdinov and
# Randall (2006). Then other namelist changes; LEVELS: arguments for levels.py (set nz too). docs/reports/20_lba.md
set -euo pipefail
[ $# -ge 3 ] || { sed -n 2,6p "$0"; exit 1; }
src=$1/cm1r21.0/run/config_files/les_LBA out=$2 flux=$3; shift 3
here=$(cd "$(dirname "$0")" && pwd)
case $flux in const) c=.true.;; diurnal) c=.false.;; *) echo "make_lba.sh: const or diurnal, not '$flux'"; exit 1;; esac
mkdir -p "$out"
cp "$src/input_sounding" "$src/lsnudge_0001.dat" "$out/"
"${PYTHON:-python3}" "$here/levels.py" ${LEVELS:-} > "$out/input_grid_z"
"${PYTHON:-python3}" "$here/radheat.py" > "$out/radheat_tv.dat"      # read only with cm1k_run --set do_radheat_tv=.true.: the paper's radiative cooling
# cm1k writes no high-frequency files
"${PYTHON:-python3}" - "$src/namelist.input" "$out/namelist.input" hifrqfrq=-600.0 lba_flx_const=$c "$@" <<'P'
import re
import sys

text = open(sys.argv[1]).read()
for change in sys.argv[3:]:
    name, value = change.split("=", 1)
    text, n = re.subn(rf"(?m)^( *{re.escape(name)} *=)[^,!\n]*", lambda m: f"{m[1]} {value}", text)
    if n != 1:
        sys.exit(f"make_lba.sh: {n} lines set {name} in {sys.argv[1]}")
open(sys.argv[2], "w").write(text)
P
echo "$out: $flux fluxes, $(wc -l < "$out/input_grid_z") levels"
