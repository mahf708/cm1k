#!/bin/bash
# build_replay.sh <oracle build dir> <routine>...: link replay_<routine>.exe in <build>/replay from that build's own objects
set -e
HERE=$(cd "$(dirname "$0")" && pwd); B=$1; shift
[ -f "$B/src/cm1.o" ] || { echo "$B is not a finished oracle build"; exit 1; }
mkdir -p "$B/replay"; cd "$B/replay"; cp "$HERE"/*.F .
mk() { make -s --no-print-directory -C "$B/src" -f Makefile -f "$B/replay/print.mk" "print-$1" CODE_VERSION=x; }
printf 'print-%%:\n\t@echo $($*)\n' > print.mk
CPPL="$(mk CPP) $(mk DM) $(mk DP) $(mk OUTPUTOPT)"; FFL=$(mk FFLAGS); LIBS="$(mk OUTPUTINC) $(mk OUTPUTLIB) $(mk LINKOPTS)"
rm -f libcm1.a; ar crs libcm1.a $(ls "$B"/src/*.o | grep -v '/cm1\.o$')
for f in replay_io $(printf 'replay_%s ' "$@"); do $CPPL $f.F > $f.f90; ftn $FFL -I"$B/src" -c $f.f90; done
for r in "$@"; do ftn $FFL replay_$r.o replay_io.o libcm1.a $LIBS -o replay_$r.exe; echo "built $B/replay/replay_$r.exe"; done
