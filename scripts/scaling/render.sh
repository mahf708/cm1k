#!/bin/bash
#SBATCH -A cli115 -p batch -q normal -N 1 -t 02:00:00 -J render
#SBATCH -o /lustre/orion/cli115/proj-shared/mahf708/cm1k/scale/logs/%x.%j.log
# Films and stills of the 205 km RICO (film.sh). STAGE=check: one `pair` still at hour 24, to settle the colour range; STAGE=all: the rest, RANGE for `pair`.
S=/lustre/orion/cli115/proj-shared/mahf708/cm1k/scale; OUT=$S/runs/rico205/out; mkdir -p $S/runs/rico205/films; cd $S/runs/rico205/films; date
export FFMPEG=$S/filmenv/bin/ffmpeg PATH=$S/filmenv/bin:$PATH OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1; G=$S/gallery/scripts/gallery; T="Trade-wind cumulus (RICO), 205 x 205 km at 100 m, cm1k"; r=${RANGE:-0.25}
f() { echo "$(date +%T) $*"; python $G/films.py $OUT "$@" --title "$T" || echo "FAILED: $*"; }
if [ "${STAGE:-check}" = check ]; then f rico205_pair pair --range $r --still 1441
else
  f rico205_above above --still 721 1441 1801 2160 --size 2048; f rico205_pair pair --range $r --still 721 1441 1801 2160
  python $G/evolution.py $OUT rico205_evolution.png "Trade-wind cumulus (RICO), 205 x 205 km" 3500
  f rico205_above above --first 91 --every 2 --size 2048 --crf 22; f rico205_pair pair --first 91 --every 2 --range $r; f rico205_winds winds --first 91 --every 4 --range 3
fi; ls -la; date
