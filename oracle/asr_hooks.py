"""asr_hooks.py <src directory> [exact]: puts the dump hooks of cm1dump.patch into a copy of the Fortran that has testcase 17
(cm1-ucla since a80574e, or CM1_ASR_CPs 495464c; private repositories). The patch is against cm1-ucla 88627d6, cm1dump_b72a59e.patch against that one. For older commits
cm1dump_f18f4d5.patch is used, some of whose hunks do not fit there; they are made here instead. `exact` also makes the domain means of
get_avg_uvtq (damping with irdamp = 2, nudging) exact sums, as in cm1k: for double precision, with exact_mass.patch."""
import pathlib, subprocess, sys
src = pathlib.Path(sys.argv[1]).resolve()
here = pathlib.Path(__file__).resolve().parent

def edit(name, old, new):
    s = (src/name).read_text()
    assert s.count(old) == 1, (name, old, s.count(old))
    (src/name).write_text(s.replace(old, new))

def patch(name, *more):
    return subprocess.run(["patch", "-p3", "-f", *more, "-i", str(here/name)], cwd=src, capture_output=True, text=True)

fits = [n for n in ("cm1dump.patch", "cm1dump_b72a59e.patch") if patch(n, "--dry-run").returncode == 0]
if fits: patch(fits[0])
else:
    r = patch("cm1dump_f18f4d5.patch")
    failed = sorted(p.name for p in src.glob("*.rej"))
    refill = failed[2:] == ["morrison.F.rej", "mp_driver.F.rej"]          # since cm1-ucla c07c3ce
    assert failed[:2] == ["Makefile.rej", "cm1.F.rej"] and (refill or not failed[2:]), (failed, r.stdout[-2000:])
    for p in src.glob("*.rej"): p.unlink()
    for p in src.glob("*.orig"): p.unlink()

    edit("cm1.F", "      use lsnudge_module\n", "      use lsnudge_module\n      use cm1dump\n")
    if refill:
        edit("morrison.F", "   public :: graupel_init,mp_graupel,refill_condensate\n", "   public :: graupel_init,mp_graupel,refill_condensate\n   public :: graupel_dump_consts\n")
        edit("mp_driver.F", "    use module_mp_graupel , only : mp_graupel,refill_condensate\n", "    use module_mp_graupel , only : mp_graupel,refill_condensate\n    use cm1dump , only : rdump_due\n    use cm1dump_morrison , only : dump_morrison\n")
    with open(src/"Makefile", "a") as f:
        f.write("""
cm1dump.o: input.o
cm1.o: cm1dump_state.inc cm1dump_stage.inc cm1dump_sgs.inc cm1dump.o
morrison.o: cm1dump.o
cm1dump_morrison.o: cm1dump.o input.o constants.o morrison.o
cm1dump_movesfc.o: cm1dump.o input.o constants.o
cm1dump_rrtmg.o: cm1dump.o input.o constants.o module_ra_rrtmg_lw.o
mp_driver.o: cm1dump.o cm1dump_morrison.o
radiation_driver.o: cm1dump_rrtmg.inc cm1dump_rrtmg.o cm1dump.o
solve3.o: cm1dump_movesfc.o cm1dump.o
""")
if "exact" in sys.argv[2:]:
    subprocess.run(["patch", "-p1", "-s", "-i", str(here/"exact_mass.patch")], cwd=src, check=True)
    s = (src/"testcase_simple_phys.F").read_text()
    a = s.index("subroutine get_avg_uvtq("); b = s.index("end subroutine get_avg_uvtq")
    t = s[a:b]
    def r(old, new):
        global t
        assert t.count(old) == 1, old
        t = t.replace(old, new)
    r("      double precision :: temd\n", "      double precision :: temd,xdown\n      integer*8 :: xsm(2,kb:ke,3+numq)\n")
    r("      tem = dx*dy\n", "      tem = dx*dy\n      xdown = 1.0d0/2.0d0**ceiling(log(dble(tem))/log(2.0d0)-1.0d-9)\n      xsm = 0\n")
    for n in ("1", "2", "3", "3+n"):
        r(f"cavg(k,{n}) = cavg(k,{n}) + ", f"call xsaddf(xdown*dble(")
    lines = []
    for l in t.split("\n"):
        if "call xsaddf" in l:
            n = "1" if "ua(" in l else "2" if "va(" in l else "3" if "tha(" in l else "3+n"
            l += f"),xsm(1,k,{n}),xsm(2,k,{n}))"
        lines.append(l)
    t = "\n".join(lines)
    k = t.index("      call MPI_ALLREDUCE("); e = t.index("\n", k)
    t = t[:k] + "      call MPI_ALLREDUCE(MPI_IN_PLACE,xsm,size(xsm),MPI_INTEGER8,MPI_SUM,MPI_COMM_WORLD,ierr)" + t[e:]
    r("#endif\n\n      temd = ", """#endif
      do n=1,(3+numq)
      do k=1,nk
        xsm(1,k,n) = xsm(1,k,n) + ishft(xsm(2,k,n),-36)
        xsm(2,k,n) = iand(xsm(2,k,n),68719476735_8)
        cavg(k,n) = ( dble(xsm(1,k,n))/16777216.0d0 + dble(xsm(2,k,n))/(16777216.0d0*68719476736.0d0) )/xdown
      enddo
      enddo

      temd = """)
    s = s[:a] + t + s[b:]
    s += """
      subroutine xsaddf(v,hi,lo)
      implicit none
      double precision, intent(in) :: v
      integer*8, intent(inout) :: hi,lo
      double precision :: s
      integer*8 :: f
      s = v*16777216.0d0
      f = floor(s,8)
      hi = hi + f
      lo = lo + int((s-dble(f))*68719476736.0d0,8)
      end subroutine xsaddf
"""
    (src/"testcase_simple_phys.F").write_text(s)
