"""gen_turb.py: write replay_turb.F (the array declarations, reads and writes are repetitive, so they are generated here).

replay_turb <dump dir> <step> <out dir>, run with the same number of ranks as the dump.
Repeats, with the oracle's own routines, the sequence of sfc_and_turb (turb.F) for sfcmodel = 1 or 3 and sgsmodel = 1 without a PBL scheme:
start-up ramp of cme ce1 ce2 csm, surface wind and pressure, boundary-layer height, getcecd, sfcflux, sfcdiags (sfcmodel = 1) or SFCLAYREV, SLAB (3, over water), halo exchange, calcnm, calcdef, tkekm, tkebc, gettau, getepst.
Grid and base state come from step_N, everything else from step_N.s3. The result is written in the format of step_N.sgs.
REPLAY_POISON=<array> fills that array with NaN after reading. Fields that change depend on it; none changing is strong but not full
proof that it is unused (a comparison with NaN can hide a read).
Not covered by the comparison: fm, fh (sfcmodel = 1), iamsat, and getepsd (statistics steps only)."""
S2 = "pi0s rth0s tsk znt rznt zntmp ust stau thflux qvflux cd ch cq u1 v1 s1 t1 psfc ustt ut vt st cm0 xland".split()
L2 = "mavail u10 v10 s10 hfx qfx qsfc wspd cda th2 t2 q2 zol mol br gz1oz0 psim psih hpbl dsxy".split()
# sfcmodel = 3 only:
L3 = "tmn thc snowc emiss gsw glw cpmm chs chs2 cqs2 regime lh flhc flqc qgh rmol ck cka ustm psiq fm fh chklowq capg".split()
S3 = "tst qst z0t z0q".split()
A3 = "th3d:K pp3d:K rho:K prs:K rr:K rf:K w3d:K1 nm:K1 defv:K1 defh:K1 lenscl:K1 dissten:K1 epst:K1 t11:K t12:K t13:K t22:K t23:K t33:K".split()
C3 = "kmh kmv khh khv cme csm ce1 ce2".split()
T3 = "tkea tke3d".split()
G1 = "xh:I rxh:I uh:I ruh:I xf:I1 rxf:I1 uf:I1 vh:J rvh:J vf:J1 rds:K sigma:K rdsf:K1 sigmaf:K1".split()
G3 = "pi0:K th0:K thv0:K rf0:K zh:K mh:K c1:K c2:K zf:K1 mf:K1 rmf:K1 rmh:K".split()
GT = "gz rgz gzu rgzu gzv rgzv".split()
INTS = """nstep imoist sgsmodel tconfig bcturbs horizturb cm1setup bbc tbc sfcmodel isfcflx cecd set_flx set_znt set_ust testcase eqtset imove
 pertflx ramp_sgs axisymm nx ny ni nj nk ib ie jb je kb ke ibc iec jbc jec kbc kec ibt iet jbt jet kbt ket ibm iem jbm jem kbm kem numq nqv nql1
 nql2 nqs1 nqs2 nbudget iice idiss output_dissten output_nm output_def ptype nqc nqi output_sfcflx ngxy wbc ebc sbc nbc ibl iel jbl jel itb ite
 jtb jte ktb kte ib3d ie3d jb3d je3d kb3d ke3d nout3d imp jmp kmp cmp rmp kmt nkp1 ct1we ct1sn cs1we cs1sn myid mywest myeast mysouth mynorth
 mysw mynw myne myse ibw ibe ibs ibn""".split()
REALS = "cnst_shflx cnst_lhflx cnst_znt cnst_ust cnstce cnstcd ramp_time umove vmove dx dy dz cgs1 cgs2 cgs3 cgt1 cgt2 cgt3 rdx rdy rdz zt".split()
LOGS = "use_avg_sfc idoles terrain_flag do_ib".split()
AVG = "avgsfcu avgsfcv avgsfcs avgsfcsu avgsfcsv avgsfct avgsfcq avgsfcp".split()
K = {"K": "ib:ie,jb:je,kb:ke", "K1": "ib:ie,jb:je,kb:ke+1"}
B = {"K": "ib,ie,jb,je,kb,ke", "K1": "ib,ie,jb,je,kb,ke+1"}
D1 = {"I": "ib:ie", "I1": "ib:ie+1", "J": "jb:je", "J1": "jb:je+1", "K": "kb:ke", "K1": "kb:ke+1"}
n = lambda x: x.split(":")[0]; b = lambda x: x.split(":")[1]
decl, al, stat, dyn, out = [], [], [], [], []
def arr(v, shape, where, bounds=None):
    al.append(f"  allocate( {v}({shape}) )"); rank = shape.count(":"); decl.append(f"  real, allocatable :: {v}({','.join(':'*rank)})")
    if where == "t": stat.append(f"  {v} = 1.0   ! terrain only, not dumped without terrain"); return
    (stat if where == "g" else dyn).append(f"  call geta('{v}',{v},size({v}))")
    if where == "s": out.append(f"  call dump3('{v}',{v},{bounds or shape.replace(':', ',')})")
arr("u3d", "ib:ie+1,jb:je,kb:ke", "s"); arr("v3d", "ib:ie,jb:je+1,kb:ke", "s")
for a in A3: arr(n(a), K[b(a)], "s", B[b(a)])
for a in T3: arr(a, "ibt:iet,jbt:jet,kbt:ket", "s")
for a in C3: arr(a, "ibc:iec,jbc:jec,kbc:kec", "s")
for a in S2: arr(a, "ib:ie,jb:je", "s", "ib,ie,jb,je,1,1")
for a in L2: arr(a, "ibl:iel,jbl:jel", "s", "ibl,iel,jbl,jel,1,1")
dyn1, out1, dyn, out = dyn, out, [], []
for a in L3: arr(a, "ibl:iel,jbl:jel", "s", "ibl,iel,jbl,jel,1,1")
for a in S3: arr(a, "ib:ie,jb:je", "s", "ib,ie,jb,je,1,1")
dyn3, out3, dyn, out = dyn, out, dyn1, out1
for a in G1: arr(n(a), D1[b(a)], "g")
for a in G3: arr(n(a), K[b(a)], "g")
for a in GT: arr(a, "itb:ite,jtb:jte", "t")
arr("zs", "ib:ie,jb:je", "t"); arr("gx", "itb:ite,jtb:jte,ktb:kte", "t"); arr("gy", "itb:ite,jtb:jte,ktb:kte", "t")
W3 = "ugr:ib:ie+1,jb:je,kb:ke vgr:ib:ie,jb:je+1,kb:ke".split() + [f"{d}:{K['K']}" for d in "dum1 dum2 dum3 dum4 dum5 dum6 dum7 dum8 divx ppten".split()]
for a in W3: v, sh = a.split(":", 1); al.append(f"  allocate( {v}({sh}) ); {v} = 0.0"); decl.append(f"  real, allocatable :: {v}(:,:,:)")
EX = ["ust", "u1", "v1", "s1", "znt", "wspd"]
PAT = "patchsws patchsww patchses patchsee patchnwn patchnww patchnen patchnee p2tchsws p2tchsww p2tchses p2tchsee p2tchnwn p2tchnww p2tchnen p2tchnee".split()
nl = "\n"; ALLV = [a.split("geta('")[1].split("'")[0] for a in dyn+dyn3+stat if "geta('" in a]
BUF1 = lambda a: ",".join(f"{x}(1,1,{a})" for x in "kw1 kw2 ke1 ke2 ks1 ks2 kn1 kn2".split())
src = f"""!-----------------------------------------------------------------------
!  Generated by gen_turb.py; see its header.  Do not edit.
!-----------------------------------------------------------------------
  program replay_turb
  use input
  use constants
  use bc_module
  use comm_module
  use sfcphys_module , only : getcecd,sfcflux,sfcdiags
  use module_sf_sfclayrev , only : sfclayrev,sfclayrevinit
  use module_sf_slab , only : slab
  use turb_module , only : calcnm,calcdef,tkekm,tkebc,gettau,getepst
  use ib_module , only : ibib,ieib,jbib,jeib,kbib,keib
  use cm1dump
  use replay_io , only : indir,read_scalars,die,geti,getl,getr,getd,geta
  use mpi
  use, intrinsic :: ieee_arithmetic , only : ieee_value,ieee_quiet_nan
  implicit none
  character(len=32) :: poison
  real :: bad
  character(len=600) :: root,outdir,arg
  integer :: i,j,k,n,nstep,step,nranks,rank
  real :: dt,rtime,dtdz,turbfac
  double precision :: qbsfc
  integer :: isfflx,ifsnow
  integer, parameter :: nsoil = 5
  real :: svp1,svp2,svp3,svpt0,p1000mb,eomeg,stbolt,ep1,ep2,dtmin,slab_zs(nsoil),slab_dzs(nsoil)
  real, allocatable :: tslb(:,:,:)
  double precision :: {",".join(AVG)}
  logical :: getsfc,getpbl,update_sfc,dosfcflx,dotbud,dotdwrite,cloudvar(maxq)
{nl.join(decl)}
  real, allocatable :: qa(:,:,:,:),arh1(:),arh2(:),arf1(:),arf2(:),out3d(:,:,:,:)
  real, allocatable, dimension(:) :: nw1,nw2,ne1,ne2,sw1,sw2,se1,se2
  real, allocatable, dimension(:,:,:) :: kw1,kw2,ke1,ke2,ks1,ks2,kn1,kn2,ww1,ww2,we1,we2,ws1,ws2,wn1,wn2
  logical, allocatable :: iamsat(:,:,:),bndy(:,:,:)
  integer, allocatable :: kbdy(:,:)
  integer :: rq(64,8)
  character(len=8) :: qn(10) = (/ 'qv ','qc ','qr ','qi ','qs ','qg ','nci','ncs','ncr','ncg' /)

  call MPI_INIT(ierr)
  call MPI_COMM_SIZE(MPI_COMM_WORLD,nranks,ierr)
  call MPI_COMM_RANK(MPI_COMM_WORLD,rank,ierr)
  call get_command_argument(1,root)
  call get_command_argument(2,arg)
  read(arg,*) step
  call get_command_argument(3,outdir)
  if( nranks.gt.1 )then
    write(arg,'(a,i4.4)') '/rank_',rank
    root = trim(root)//trim(arg)
    outdir = trim(outdir)//trim(arg)
  endif
  write(arg,'(a,i6.6)') '/step_',step
  root = trim(root)//trim(arg)
  indir = trim(root)//'.s3'
  call read_scalars()
{nl.join(f"  {v} = geti('{v}')" for v in INTS)}
{nl.join(f"  {v} = getr('{v}')" for v in REALS)}
{nl.join(f"  {v} = getl('{v}')" for v in LOGS)}
{nl.join(f"  {v} = getd('{v}')" for v in AVG)}
  getsfc = getl('getsfc')
  getpbl = getl('getpbl')
  update_sfc = getl('update_sfc')
  dosfcflx = getl('dosfcflx')
  dotbud = getl('dotbud')
  dotdwrite = getl('dotdwrite')
  dt = getr('dt')
  rtime = getr('rtime')
  qbsfc = getd('qbudget_08')
  timestats = 0
  nf = 0
{nl.join(f"  {p} = .false." for p in PAT)}
  if( myid.ne.rank .or. nranks*ni*nj.ne.nx*ny ) call die('run with the ranks of the dump')
  if( (sfcmodel.ne.1 .and. sfcmodel.ne.3) .or. sgsmodel.ne.1 .or. tconfig.ne.1 .or. .not.idoles .or. cm1setup.ne.1 .or. bbc.ne.3 .or. tbc.eq.3 .or. axisymm.ne.0 .or. imoist.ne.1 .or. numq.ne.10  &
      .or. testcase.lt.1 .or. (testcase.gt.7 .and. testcase.ne.17) .or. use_avg_sfc .or. do_ib .or. terrain_flag .or. pertflx.ne.0 .or. .not.getsfc  &
      .or. wbc.ne.1 .or. ebc.ne.1 .or. sbc.ne.1 .or. nbc.ne.1 ) call die('configuration not supported')
  if( sfcmodel.eq.3 )then
    isftcflx = geti('isftcflx')
    iz0tlnd = geti('iz0tlnd')
    oceanmodel = geti('oceanmodel')
    radopt = geti('radopt')
    if( oceanmodel.ne.1 .or. isfcflx.ne.1 .or. radopt.eq.1 ) call die('configuration not supported')
  endif
  call set_constants( testcase )

{nl.join(al)}
  allocate( qa(ibm:iem,jbm:jem,kbm:kem,numq) )
  allocate( arh1(ib:ie),arh2(ib:ie),arf1(ib:ie+1),arf2(ib:ie+1) )   ! axisymmetric only
  arh1 = 1.0
  arh2 = 1.0
  arf1 = 1.0
  arf2 = 1.0
{nl.join(f"  {a} = 0.0" for a in L3+S3)}
  allocate( out3d(ib3d:ie3d,jb3d:je3d,kb3d:ke3d,nout3d) )
  out3d = 0.0
  allocate( iamsat(ib:ie,jb:je,kb:ke) )
  ibib = 1
  ieib = 1
  jbib = 1
  jeib = 1
  kbib = 1
  keib = 1
  allocate( bndy(1,1,1),kbdy(1,1) )
  bndy = .false.
  kbdy = 1
  allocate( nw1(kmt),nw2(kmt),ne1(kmt),ne2(kmt),sw1(kmt),sw2(kmt),se1(kmt),se2(kmt) )
  allocate( kw1(jmp,kmt,4),kw2(jmp,kmt,4),ke1(jmp,kmt,4),ke2(jmp,kmt,4) )
  allocate( ks1(imp,kmt,4),ks2(imp,kmt,4),kn1(imp,kmt,4),kn2(imp,kmt,4) )
  allocate( ww1(cmp,jmp,kmp),ww2(cmp,jmp,kmp),we1(cmp,jmp,kmp),we2(cmp,jmp,kmp) )
  allocate( ws1(imp,cmp,kmp),ws2(imp,cmp,kmp),wn1(imp,cmp,kmp),wn2(imp,cmp,kmp) )

  ! fields before the call:
{nl.join(dyn)}
  if( sfcmodel.eq.3 )then
{nl.join("  "+x for x in dyn3)}
  endif
  do n=1,numq
    call geta('q3d_'//trim(qn(n)),qa(ibm,jbm,kbm,n),size(qa,1)*size(qa,2)*size(qa,3))
  enddo
  ! grid and base state:
  indir = root
{nl.join(stat)}
  cloudvar = .false.   ! not used by calcnm
  call get_environment_variable('REPLAY_POISON',poison)
  if( len_trim(poison).gt.0 )then
    bad = ieee_value(bad,ieee_quiet_nan)
    select case( trim(poison) )
{nl.join(f"    case('{v}'); {v} = bad" for v in ALLV)}
    case('arh1'); arh1 = bad
    case('arh2'); arh2 = bad
    case('arf1'); arf1 = bad
    case('arf2'); arf2 = bad
    case default
      do n=1,numq
        if( trim(poison).eq.'q3d_'//trim(qn(n)) )then
          qa(:,:,:,n) = bad
          poison = ' '
        endif
      enddo
      if( len_trim(poison).gt.0 ) call die('REPLAY_POISON')
    end select
  endif

  !---------------------------------------------------------------------
  !  from here as in sfc_and_turb (turb.F)

  ! start-up ramp of the subgrid coefficients
  if( ramp_sgs.ge.1 )then
    turbfac = (rtime-0.0)/ramp_time
    turbfac = max(0.0,turbfac)
    turbfac = min(1.0,turbfac)
    do k=1,nk+1
    do j=1,nj
    do i=1,ni
      if( cm0(i,j).gt.cmemin )then
        cme(i,j,k) = max( 0.001 , turbfac*cm0(i,j) )
        ce1(i,j,k) = cme(i,j,k) * c_l * c_l * ( 1.0 / ri_c - 1.0 )
        ce2(i,j,k) = max( 0.0 , cme(i,j,k) * pi * pi - ce1(i,j,k) )
        csm(i,j,k) = ( cme(i,j,k) * cme(i,j,k) * cme(i,j,k) / ( ce1(i,j,k) + ce2(i,j,k) ) )**0.25
      endif
    enddo
    enddo
    enddo
  endif

  do k=1,nk+1
  do j=1,nj
  do i=1,ni
    dissten(i,j,k)=0.0
  enddo
  enddo
  enddo
  do j=1,nj
  do i=1,ni
    psfc(i,j) = cgs1*prs(i,j,1)+cgs2*prs(i,j,2)+cgs3*prs(i,j,3)
  enddo
  enddo
  do k=1,nk
  do j=jb,je
  do i=ib,ie
    if( imove.eq.1 )then
      ugr(i,j,k) = u3d(i,j,k)+umove
      vgr(i,j,k) = v3d(i,j,k)+vmove
    else
      ugr(i,j,k) = u3d(i,j,k)
      vgr(i,j,k) = v3d(i,j,k)
    endif
  enddo
  enddo
  enddo
  do k=1,nk
  do j=1,nj
  do i=1,ni
    divx(i,j,k) = qa(i,j,k,nqv)
    dum7(i,j,k) = 0.0
  enddo
  enddo
  enddo
  do n=nql1,nql2
  do k=1,nk
  do j=1,nj
  do i=1,ni
    dum7(i,j,k)=dum7(i,j,k)+qa(i,j,k,n)
  enddo
  enddo
  enddo
  enddo
  if( iice.eq.1 )then
  do n=nqs1,nqs2
  do k=1,nk
  do j=1,nj
  do i=1,ni
    dum7(i,j,k)=dum7(i,j,k)+qa(i,j,k,n)
  enddo
  enddo
  enddo
  enddo
  endif

  do j=1,nj
  do i=1,ni
    u1(i,j) = 0.5*( ugr(i,j,1) + ugr(i+1,j,1) )
    v1(i,j) = 0.5*( vgr(i,j,1) + vgr(i,j+1,1) )
    s1(i,j) = sqrt(u1(i,j)**2+v1(i,j)**2)
    t1(i,j) = th0(i,j,1)+th3d(i,j,1)
    ppten(i,j,1) = zh(i,j,1)
  enddo
  enddo
  DO j=1,nj
    do i=1,ni
      dum8(i,j,1) = -1.0e30
    enddo
    do k=nk,2,-1
    do i=1,ni
      dtdz = ( (th0(i,j,k  )+th3d(i,j,k  ))*(1.0+repsm1*divx(i,j,k  )-dum7(i,j,k  ))  &
              -(th0(i,j,k-1)+th3d(i,j,k-1))*(1.0+repsm1*divx(i,j,k-1)-dum7(i,j,k-1)) )*rdz*mf(i,j,k)
      if( dtdz .ge. dum8(i,j,1) )then
        dum8(i,j,1) = dtdz
        hpbl(i,j) = zf(i,j,k)
      endif
    enddo
    enddo
  ENDDO
  if( sfcmodel.eq.3 )then
  ! inputs of the WRF physics
  if( minval(xland(1:ni,1:nj)).lt.1.5 ) call die('land is not supported: the slab scheme needs its soil arrays')
  do k=1,2
  do j=1,nj
  do i=1,ni
    if( k.eq.1 )then
      dum1(i,j,k)=0.5*(ugr(i,j,k)+ugr(i+1,j,k))
      dum2(i,j,k)=0.5*(vgr(i,j,k)+vgr(i,j+1,k))
      dum3(i,j,k)=th0(i,j,k)+th3d(i,j,k)
      dum7(i,j,k)=pi0(i,j,k)+pp3d(i,j,k)
      dum4(i,j,k)=dum3(i,j,k)*dum7(i,j,k)
    endif
    dum5(i,j,k) = dz*rmh(i,j,k)
  enddo
  enddo
  enddo
  if( radopt.eq.0 )then
    do j=1,nj
    do i=1,ni
      gsw(i,j) = 0.0
      glw(i,j) = 0.0
    enddo
    enddo
  endif
  isfflx = 1
  svp1=0.6112
  svp2=17.67
  svp3=29.65
  svpt0=273.15
  p1000mb      = 100000.
  eomeg=7.2921E-5
  stbolt=5.67051E-8
  ep1 = rv/rd - 1.0
  ep2 = rd/rv
  call sfclayrevinit
  call SFCLAYREV(dum1,dum2,dum4,divx,prs,dum5,   &
                 cp,g,rovcp,rd,xlv,lv1,lv2,psfc,chs,chs2,cqs2,cpmm, &
                 znt,ust,hpbl,mavail,zol,mol,regime,psim,psih, &
                 fm,fh,                                        &
                 xland,hfx,qfx,lh,tsk,flhc,flqc,qgh,qsfc,rmol, &
                 u10,v10,th2,t2,q2,rf(ib,jb,1),                &
                 gz1oz0,wspd,br,isfflx,dsxy,                   &
                 svp1,svp2,svp3,svpt0,ep1,ep2,                 &
                 karman,eomeg,stbolt,                          &
                 p1000mb,                                      &
                 1  ,ni+1 , 1  ,nj+1 , 1  ,nk+1 ,              &
                 ib ,ie , jb ,je , kb ,ke ,                    &
                 1  ,ni , 1  ,nj , 1  ,nk ,                    &
                 ustm,ck,cka,cd,cda,isftcflx,iz0tlnd,tst,qst,psiq,z0t,z0q,set_znt)
  ifsnow = 0
  dtmin = dt/60.0
  if( update_sfc .and. testcase.ne.11 )then
    allocate( tslb(ibl:iel,jbl:jel,nsoil) )   ! soil: not used over water
    tslb = 0.0
    slab_zs = 0.0
    slab_dzs = 0.0
    call SLAB(dum4,divx,prs,flhc,flqc,                     &
              psfc,xland,tmn,hfx,qfx,lh,tsk,qsfc,chklowq,  &
              gsw,glw,capg,thc,snowc,emiss,mavail,         &
              dt,rovcp,xlv,lv1,lv2,dtmin,ifsnow,           &
              svp1,svp2,svp3,svpt0,ep2,                    &
              karman,eomeg,stbolt,                         &
              tslb,slab_zs,slab_dzs,nsoil, .true. ,        &
              p1000mb,                                     &
                1, ni+1,   1, nj+1,   1, nk+1,             &
               ib, ie,  jb, je,  kb, ke,                   &
                1, ni,   1, nj,   1, nk                    )
  else
    do j=1,nj
    do i=1,ni
      if( flqc(i,j).ne.0. )then
        qsfc(i,j) = divx(i,j,1)+qfx(i,j)/flqc(i,j)
      else
        qsfc(i,j) = divx(i,j,1)
      endif
      chklowq(i,j) = mavail(i,j)
    enddo
    enddo
  endif
  do j=1,nj
  do i=1,ni
    s10(i,j) = sqrt( u10(i,j)**2 + v10(i,j)**2 )
    ch(i,j) = ck(i,j)
    cq(i,j) = ck(i,j)
    if( dosfcflx .or. output_sfcflx.ge.1 )then
      thflux(i,j) = hfx(i,j)/(cpmm(i,j)*rf(i,j,1))
      qvflux(i,j) = qfx(i,j)/rf(i,j,1)
    endif
  enddo
  enddo
  else
  call getcecd(xh,u1,v1,s1,ppten(ib,jb,1),u10,v10,s10,xland,znt,ust,cd,ch,cq,avgsfcu,avgsfcv,avgsfcs,avgsfct)
  if( isfcflx.eq.1 )  &
  call sfcflux(dt,ruh,xf,rvh,pi0s,ch,cq,pi0,thv0,th0,rf0,tsk,thflux,qvflux,mavail,  &
               rho,rf,u1,v1,s1,pp3d,th3d,divx,qbsfc,psfc,u10,v10,s10,qsfc,znt,rtime)
  call sfcdiags(tsk,thflux,qvflux,cd,ch,cq,u1,v1,s1,wspd,        &
                xland,psfc,qsfc,u10,v10,hfx,qfx,cda,znt,gz1oz0,  &
                psim,psih,br,zol,mol,hpbl,dsxy,th2,t2,q2,fm,fh,  &
                zs,ppten(ib,jb,1),pi0s,pi0,th0,pp3d,th3d,rho,rf,divx)
  endif

  ! halos of the surface fields
{nl.join(f'''  call bc2d({v})
  call comm_1s2d_start({v},ww1(1,1,{m}),ww2(1,1,{m}),we1(1,1,{m}),we2(1,1,{m}),ws1(1,1,{m}),ws2(1,1,{m}),wn1(1,1,{m}),wn2(1,1,{m}),rq(1,{m}))
  call comm_1s2d_end({v},ww1(1,1,{m}),ww2(1,1,{m}),we1(1,1,{m}),we2(1,1,{m}),ws1(1,1,{m}),ws2(1,1,{m}),wn1(1,1,{m}),wn2(1,1,{m}),rq(1,{m}))
  call bcs2_2d({v})
  call comm_2d_corner({v})''' for m, v in enumerate(EX, 1))}
  do j=0,nj+1
  do i=0,ni+1
    zntmp(i,j) = znt(i,j)
  enddo
  enddo

  iamsat = .false.
  call calcnm(c1,c2,mf,pi0,thv0,th0,cloudvar,nm,dum1,dum2,dum3,dum4,dum5,dum6,prs,pp3d,th3d,qa,iamsat)
  call calcdef(    rds,sigma,rdsf,sigmaf,zs,gz,rgz,gzu,rgzu,gzv,rgzv,                &
               xh,rxh,arh1,arh2,uh,xf,rxf,arf1,arf2,uf,vh,vf,mh,c1,c2,mf,defv,defh,  &
               dum1,dum2,u3d,v3d,w3d,t11,t12,t13,t22,t23,t33,gx,gy,rho,rr,rf)
  call     tkekm(nstep,rtime,dt,ruh,rvh,rmh,zf,mf,rmf,zntmp,ust,ustt,rf, &
                   nm,defv,defh,dum1,dum2,dum3,dum4  ,dum5   ,           &
                   kmh,kmv,khh,khv,cme,csm,ce1,ce2,tkea,lenscl,dissten,out3d, &
                   nw1,nw2,ne1,ne2,sw1,sw2,se1,se2,                   &
                   {BUF1(1)},  &
                   {BUF1(2)},  &
                   {BUF1(3)},  &
                   {BUF1(4)})
  call     tkebc(tkea,kmh,kmv,khh,khv,zntmp,ust,ustt,          &
                 {BUF1(1)},  &
                 {BUF1(2)})
  do j=0,nj+1
  do i=0,ni+1
    tke3d(i,j,1) = tkea(i,j,1)
    tke3d(i,j,nk+1) = tkea(i,j,nk+1)
  enddo
  enddo
  call     gettau(xf,rxf,arf1,arf2,ust,stau,u1,v1,s1,ustt,ut,vt,st,rf,mf,dum1,dum2,dum3,dum4,dum5,dum6, &
                  kmh,kmv,t11,t12,t13,t22,t23,t33,u3d,ugr,v3d,vgr,w3d,avgsfcu,avgsfcv,avgsfcs,avgsfcsu,avgsfcsv,bndy,kbdy)
  call getepst(xh,rxh,uh,xf,rxf,uf,vh,vf,mh,c1,c2,mf,u3d,v3d,w3d,  &
               t11,t12,t13,t22,t23,t33,rf,dum1,dum2,epst)

  !---------------------------------------------------------------------
  !  output

  write(arg,'(a,i6.6,a)') '/step_',step,'.sgs'
  outdir = trim(outdir)//trim(arg)
  call rdump_begin('turb',nstep,'out',outdir)
{nl.join(out)}
  if( sfcmodel.eq.3 )then
{nl.join("  "+x for x in out3)}
  endif
  do n=1,numq
    call dump3('q3d_'//trim(qn(n)),qa(ibm,jbm,kbm,n),ibm,iem,jbm,jem,kbm,kem)
  enddo
  call rdump_d('qbudget_08',qbsfc)
  call rdump_end()
  print *,'REPLAY DONE'
  call MPI_FINALIZE(ierr)
  end program replay_turb
"""
import sys
long = [l for l in src.splitlines() if len(l) > 260]; assert not long, long[:2]
open(sys.argv[1] if len(sys.argv) > 1 else "replay_turb.F", "w").write(src)
