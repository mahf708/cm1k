"""set_makefile.py <sp|dp> [extra flags]: set the Perlmutter GNU flags in ./Makefile (run in the build copy's src/).
sp: adds -ffp-contract=off. dp: 8-byte reals, MPI reals to match, and RRTMG longwave's hard-coded 4-byte kind mapped to the default real."""
import sys
p = sys.argv[1]; x = sys.argv[2] if len(sys.argv) > 2 else ""; s = open("Makefile").read()
def r(a, b):
    global s
    assert s.count(a) == 1, a
    s = s.replace(a, b)
r("\nNETCDF = /opt/cray/pe/netcdf/4.9.0.9/gnu/12.3\n", "\nNETCDF = $(NETCDF_DIR)\n")
o = "\nOPTS = -O2 -march=native -ffree-form -ffree-line-length-none -finline-functions -fallow-argument-mismatch"
r(o+"\n", o+" -ffp-contract=off"+(" -fdefault-real-8 -fdefault-double-8" if p == "dp" else "")+(" "+x if x else "")+"\n")
if p == "dp":
    r("\nDM = -DMPI\n", "\nDM = -DMPI -DMPI_REAL=MPI_DOUBLE_PRECISION -DMPI_2REAL=MPI_2DOUBLE_PRECISION\nDP = -DDP\n")
    r("# DEPENDENCIES : only dependencies", "module_ra_rrtmg_lw.o: private DP = -DDP '-Dselected_real_kind(p)=kind(1.0)'\n\n# DEPENDENCIES : only dependencies")
open("Makefile", "w").write(s)
