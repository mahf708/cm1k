!-----------------------------------------------------------------------
!  replay_rrtmg <step dir> <out dir>
!
!  Calls the oracle's RRTMG_LWRAD and RRTMG_SWRAD, with the same arguments
!  as radiation_driver.F, on the fields read from <step dir>/in, and writes
!  <out dir>/lw, <out dir>/sw and <out dir>/out like the dumps of the model.
!  RRTMG_LW_DATA and RRTMG_SW_DATA must be in the working directory.
!  Columns are independent, so one rank replays one dump directory.
!-----------------------------------------------------------------------
  program replay_rrtmg
  use input
  use constants
  use module_ra_rrtmg_lw , only : rrtmg_lwinit,rrtmg_lwrad,set_rad_background
  use module_ra_rrtmg_sw , only : rrtmg_swinit,rrtmg_swrad
  use cm1dump_rrtmg , only : dump_rrtmg
  use replay_io , only : indir,read_scalars,die,geti,getl,getr,getd,geta
  use mpi
  implicit none
  character(len=600) :: stepdir,outdir
  character(len=8) :: poison
  integer :: nranks,nb,i,j,k,no_src_types,sf_surface_physics,aer_opt
  double precision :: mtime
  real :: p_top,radt_min,r,rcvm
  real :: xtime,gmt,degrad,declin,solcon,julian,co2out
  integer :: icloud,cldovrlp,o3input,has_reqc,has_reqi,has_reqs,mp_physics,calc_clean_atm_diag,yr,julday
  logical :: warm_rain,is_cammgmp_used,f_qv,f_qc,f_qr,f_qi,f_qs,f_qg
  real, allocatable, dimension(:,:,:) :: p8w,p3d,pi3d,dz8w,t3d,t8w,rho3d,cldfra,qv,qc
  real, allocatable, dimension(:,:,:) :: qr,qi,qs,qg,o30,effc,effi,effs,lwten,lwtenc
  real, allocatable, dimension(:,:,:) :: swten,swtenc
  real, allocatable, dimension(:,:) :: emiss,tsk,xland,xice,xsnow,albd,xlat,xlong,coszen,lwupt
  real, allocatable, dimension(:,:) :: lwuptc,lwdnt,lwdntc,lwupb,lwupbc,lwdnb,lwdnbc,glw,olr,lwcf
  real, allocatable, dimension(:,:) :: swupt,swuptc,swdnt,swdntc,swupb,swupbc,swdnb,swdnbc,swcf,gsw
  real, allocatable, dimension(:,:) :: coszr,swddir,swddni,swddif,swdownc,swddnic,swddirc
  real, allocatable, dimension(:) :: pb,tb,qb
  real, dimension(:,:,:,:), pointer :: tauaer_sw=>null(), ssaaer_sw=>null(), asyaer_sw=>null()

  call MPI_INIT(ierr)
  call MPI_COMM_SIZE(MPI_COMM_WORLD,nranks,ierr)
  if( nranks.ne.1 ) call die('run on one rank')
  call get_command_argument(1,stepdir)
  call get_command_argument(2,outdir)
  indir = trim(stepdir)//'/in'
  call read_scalars()
  myid = 0
  timestats = 0
  testcase = geti('testcase')
  call set_constants( testcase )
  if( cp.ne.getr('cp') .or. cv.ne.getr('cv') .or. g.ne.getr('g') .or. rd.ne.getr('r') .or. cvv.ne.getr('cvv')  &
      .or. cpl.ne.getr('cpl') .or. cpi.ne.getr('cpi') ) call die('constants differ')
  mtime = getd('mtime')
  xtime = getr('xtime')
  gmt = getr('gmt')
  degrad = getr('degrad')
  declin = getr('declin')
  solcon = getr('solcon')
  julian = getr('julian')
  icloud = geti('icloud')
  cldovrlp = geti('cldovrlp')
  o3input = geti('o3input')
  has_reqc = geti('has_reqc')
  has_reqi = geti('has_reqi')
  has_reqs = geti('has_reqs')
  mp_physics = geti('mp_physics')
  calc_clean_atm_diag = geti('calc_clean_atm_diag')
  yr = geti('yr')
  julday = geti('julday')
  warm_rain = getl('warm_rain')
  is_cammgmp_used = getl('is_cammgmp_used')
  f_qv = getl('f_qv')
  f_qc = getl('f_qc')
  f_qr = getl('f_qr')
  f_qi = getl('f_qi')
  f_qs = getl('f_qs')
  f_qg = getl('f_qg')
  radt_min = getr('radt')
  r = getr('r')
  p_top = getr('p_top')
  dtrad = getr('dtrad')
  eqtset = geti('eqtset')
  no_src_types = 6         ! literals in radiation_driver.F
  sf_surface_physics = 1
  aer_opt = 0
  ib = geti('ib')
  ie = geti('ie')
  jb = geti('jb')
  je = geti('je')
  kb = geti('kb')
  ke = geti('ke')
  ni = geti('ni')
  nj = geti('nj')
  nk = geti('nk')
  nx = geti('nx')
  ny = geti('ny')
  ibr = ib
  ier = ie
  jbr = jb
  jer = je
  kbr = kb
  ker = ke
  ibl = ib
  iel = ie
  jbl = jb
  jel = je
  if( cldovrlp.ne.2 .or. calc_clean_atm_diag.ne.0 ) call die('configuration not supported')

  allocate( p8w(ib:ie,jb:je,kb:ke) )
  call geta('p8w',p8w,size(p8w))
  allocate( p3d(ib:ie,jb:je,kb:ke) )
  call geta('p3d',p3d,size(p3d))
  allocate( pi3d(ib:ie,jb:je,kb:ke) )
  call geta('pi3d',pi3d,size(pi3d))
  allocate( dz8w(ib:ie,jb:je,kb:ke) )
  call geta('dz8w',dz8w,size(dz8w))
  allocate( t3d(ib:ie,jb:je,kb:ke) )
  call geta('t3d',t3d,size(t3d))
  allocate( t8w(ib:ie,jb:je,kb:ke) )
  call geta('t8w',t8w,size(t8w))
  allocate( rho3d(ib:ie,jb:je,kb:ke) )
  call geta('rho3d',rho3d,size(rho3d))
  allocate( cldfra(ib:ie,jb:je,kb:ke) )
  call geta('cldfra',cldfra,size(cldfra))
  allocate( qv(ib:ie,jb:je,kb:ke) )
  call geta('qv',qv,size(qv))
  allocate( qc(ib:ie,jb:je,kb:ke) )
  call geta('qc',qc,size(qc))
  allocate( qr(ib:ie,jb:je,kb:ke) )
  call geta('qr',qr,size(qr))
  allocate( qi(ib:ie,jb:je,kb:ke) )
  call geta('qi',qi,size(qi))
  allocate( qs(ib:ie,jb:je,kb:ke) )
  call geta('qs',qs,size(qs))
  allocate( qg(ib:ie,jb:je,kb:ke) )
  call geta('qg',qg,size(qg))
  allocate( o30(ib:ie,jb:je,kb:ke) )
  call geta('o30',o30,size(o30))
  allocate( effc(ib:ie,jb:je,kb:ke) )
  call geta('effc',effc,size(effc))
  allocate( effi(ib:ie,jb:je,kb:ke) )
  call geta('effi',effi,size(effi))
  allocate( effs(ib:ie,jb:je,kb:ke) )
  call geta('effs',effs,size(effs))
  allocate( lwten(ib:ie,jb:je,kb:ke) )
  call geta('lwten',lwten,size(lwten))
  allocate( lwtenc(ib:ie,jb:je,kb:ke) )
  call geta('lwtenc',lwtenc,size(lwtenc))
  allocate( swten(ib:ie,jb:je,kb:ke) )
  call geta('swten',swten,size(swten))
  allocate( swtenc(ib:ie,jb:je,kb:ke) )
  call geta('swtenc',swtenc,size(swtenc))
  allocate( emiss(ib:ie,jb:je) )
  call get2('emiss',emiss)
  allocate( tsk(ib:ie,jb:je) )
  call get2('tsk',tsk)
  allocate( xland(ib:ie,jb:je) )
  call get2('xland',xland)
  allocate( xice(ib:ie,jb:je) )
  call get2('xice',xice)
  allocate( xsnow(ib:ie,jb:je) )
  call get2('xsnow',xsnow)
  allocate( albd(ib:ie,jb:je) )
  call get2('albd',albd)
  allocate( xlat(ib:ie,jb:je) )
  call get2('xlat',xlat)
  allocate( xlong(ib:ie,jb:je) )
  call get2('xlong',xlong)
  allocate( coszen(ib:ie,jb:je) )
  call get2('coszen',coszen)
  allocate( lwupt(ib:ie,jb:je) )
  call get2('lwupt',lwupt)
  allocate( lwuptc(ib:ie,jb:je) )
  call get2('lwuptc',lwuptc)
  allocate( lwdnt(ib:ie,jb:je) )
  call get2('lwdnt',lwdnt)
  allocate( lwdntc(ib:ie,jb:je) )
  call get2('lwdntc',lwdntc)
  allocate( lwupb(ib:ie,jb:je) )
  call get2('lwupb',lwupb)
  allocate( lwupbc(ib:ie,jb:je) )
  call get2('lwupbc',lwupbc)
  allocate( lwdnb(ib:ie,jb:je) )
  call get2('lwdnb',lwdnb)
  allocate( lwdnbc(ib:ie,jb:je) )
  call get2('lwdnbc',lwdnbc)
  allocate( glw(ib:ie,jb:je) )
  call get2('glw',glw)
  allocate( olr(ib:ie,jb:je) )
  call get2('olr',olr)
  allocate( lwcf(ib:ie,jb:je) )
  call get2('lwcf',lwcf)
  allocate( swupt(ib:ie,jb:je) )
  call get2('swupt',swupt)
  allocate( swuptc(ib:ie,jb:je) )
  call get2('swuptc',swuptc)
  allocate( swdnt(ib:ie,jb:je) )
  call get2('swdnt',swdnt)
  allocate( swdntc(ib:ie,jb:je) )
  call get2('swdntc',swdntc)
  allocate( swupb(ib:ie,jb:je) )
  call get2('swupb',swupb)
  allocate( swupbc(ib:ie,jb:je) )
  call get2('swupbc',swupbc)
  allocate( swdnb(ib:ie,jb:je) )
  call get2('swdnb',swdnb)
  allocate( swdnbc(ib:ie,jb:je) )
  call get2('swdnbc',swdnbc)
  allocate( swcf(ib:ie,jb:je) )
  call get2('swcf',swcf)
  allocate( gsw(ib:ie,jb:je) )
  call get2('gsw',gsw)
  allocate( coszr(ib:ie,jb:je) )
  call get2('coszr',coszr)
  allocate( swddir(ib:ie,jb:je) )
  call get2('swddir',swddir)
  allocate( swddni(ib:ie,jb:je) )
  call get2('swddni',swddni)
  allocate( swddif(ib:ie,jb:je) )
  call get2('swddif',swddif)
  allocate( swdownc(ib:ie,jb:je) )
  swdownc = -999.0
  allocate( swddnic(ib:ie,jb:je) )
  swddnic = -999.0
  allocate( swddirc(ib:ie,jb:je) )
  swddirc = -999.0

  ! REPLAY_POISON=1: do not start the outputs from their old values, to see
  ! which of them the wrappers do not write (radiation_driver zeroes glw, gsw)
  call get_environment_variable('REPLAY_POISON',poison)
  if( poison.eq.'1' )then
    lwten = -777.0
    lwtenc = -777.0
    swten = -777.0
    swtenc = -777.0
    lwupt = -777.0
    lwuptc = -777.0
    lwdnt = -777.0
    lwdntc = -777.0
    lwupb = -777.0
    lwupbc = -777.0
    lwdnb = -777.0
    lwdnbc = -777.0
    glw = -777.0
    olr = -777.0
    lwcf = -777.0
    swupt = -777.0
    swuptc = -777.0
    swdnt = -777.0
    swdntc = -777.0
    swupb = -777.0
    swupbc = -777.0
    swdnb = -777.0
    swdnbc = -777.0
    swcf = -777.0
    gsw = -777.0
    coszr = -777.0
    swddir = -777.0
    swddni = -777.0
    swddif = -777.0
  endif

  nb = geti('nbg')
  if( nb.gt.0 )then
    allocate( pb(nb),tb(nb),qb(nb) )
    call geta('pbg',pb,nb)
    call geta('tbg',tb,nb)
    call geta('qbg',qb,nb)
    call set_rad_background(nb,pb,tb,qb)
  endif

  call rrtmg_lwinit( p_top,.true.,                                        &
                  ids=1  ,ide=ni+1 , jds= 1 ,jde=nj+1 , kds=1  ,kde=nk+1 ,          &
                  ims=ib ,ime=ie   , jms=jb ,jme=je   , kms=kb ,kme=ke ,            &
                  its=1  ,ite=ni   , jts=1  ,jte=nj   , kts=1  ,kte=nk )
  call rrtmg_swinit( .true.,                                              &
                  ids=1  ,ide=ni+1 , jds= 1 ,jde=nj+1 , kds=1  ,kde=nk+1 ,          &
                  ims=ib ,ime=ie   , jms=jb ,jme=je   , kms=kb ,kme=ke ,            &
                  its=1  ,ite=ni   , jts=1  ,jte=nj   , kts=1  ,kte=nk )

             CALL RRTMG_LWRAD(                                      &
                  RTHRATENLW=lwten,lwtenc=lwtenc,                   &
                  LWUPT=LWUPT,LWUPTC=LWUPTC,                        &
                  LWDNT=LWDNT,LWDNTC=LWDNTC,                        &
                  LWUPB=LWUPB,LWUPBC=LWUPBC,                        &
                  LWDNB=LWDNB,LWDNBC=LWDNBC,                        &
                  GLW=GLW,OLR=olr,LWCF=LWCF,              &
                  EMISS=EMISS,                                      &
                  P8W=p8w,P3D=p3d,PI3D=pi3d,DZ8W=dz8w,TSK=tsk,T3D=t3d,    &
                  T8W=t8w,RHO3D=rho3d,R=r,G=g,                      &
                  ICLOUD=icloud,WARM_RAIN=warm_rain,                &
                  CLDFRA3D=CLDFRA,                                  &
                  cldovrlp=cldovrlp,                                &
                  IS_CAMMGMP_USED=is_cammgmp_used,                  &
                  XLAND=XLAND,XICE=XICE,SNOW=XSNOW,                 &
                  QV3D=qv,QC3D=qc           ,QR3D=qr,     &
                  QI3D=qi            ,QS3D=qs            ,QG3D=qg            ,     &
                  O3INPUT=O3INPUT,O33D=o30,                         &
                  F_QV=F_QV,F_QC=F_QC,F_QR=F_QR,                    &
                  F_QI=F_QI,F_QS=F_QS,F_QG=F_QG,                    &
                  RE_CLOUD=effc,RE_ICE=effi,RE_SNOW=effs,  & ! G. Thompson
                  has_reqc=has_reqc,has_reqi=has_reqi,has_reqs=has_reqs, & ! G. Thompson
                  YR=YR,JULIAN=JULIAN,                              &
                  calc_clean_atm_diag=calc_clean_atm_diag,          &
                  ids=1  ,ide=ni+1 , jds= 1 ,jde=nj+1 , kds=1  ,kde=nk+1 ,          &
                  ims=ib ,ime=ie   , jms=jb ,jme=je   , kms=kb ,kme=ke ,            &
                  its=1  ,ite=ni   , jts=1  ,jte=nj   , kts=1  ,kte=nk ,            &
                  mp_physics=mp_physics,co2out=co2out               )

  call put('lw')

             CALL RRTMG_SWRAD(                                         &
                     RTHRATENSW=swten,swtenc=swtenc,                   &
                     SWUPT=SWUPT,SWUPTC=SWUPTC,                        &
                     SWDNT=SWDNT,SWDNTC=SWDNTC,                        &
                     SWUPB=SWUPB,SWUPBC=SWUPBC,                        &
                     SWDNB=SWDNB,SWDNBC=SWDNBC,                        &
                     SWCF=SWCF,GSW=GSW,                                &
                     XTIME=XTIME,GMT=GMT,XLAT=XLAT,XLONG=XLONG,        &
                     RADT=radt_min,DEGRAD=DEGRAD,DECLIN=DECLIN,        &
                     COSZR=COSZR,JULDAY=JULDAY,SOLCON=SOLCON,          &
                     ALBEDO=ALBD,t3d=t3d,t8w=t8w,TSK=TSK,            &
                     p3d=p3d,p8w=p8w,pi3d=pi3d,rho3d=rho3d,       &
                     dz8w=dz8w,                                        &
                     CLDFRA3D=CLDFRA,                                  &
                     IS_CAMMGMP_USED=is_cammgmp_used,                  &
                     R=r,G=g,              &
                     ICLOUD=icloud,WARM_RAIN=warm_rain,                &
                     cldovrlp=cldovrlp,                                &
                     XLAND=XLAND,XICE=XICE,SNOW=XSNOW,                 &
                  QV3D=qv,QC3D=qc           ,QR3D=qr,     &
                  QI3D=qi            ,QS3D=qs            ,QG3D=qg            ,     &
                  O3INPUT=O3INPUT,O33D=o30,                         &
                     AER_OPT=AER_OPT,               &
                     no_src=no_src_types,  &
                     SF_SURFACE_PHYSICS=sf_surface_physics,            &  !Zhenxin ssib sw_phy   (06/2010)
                     F_QV=f_qv,F_QC=f_qc,F_QR=f_qr,                    &
                     F_QI=f_qi,F_QS=f_qs,F_QG=f_qg,                    &
                     RE_CLOUD=effc,RE_ICE=effi,RE_SNOW=effs,  & ! G. Thompson
                     has_reqc=has_reqc,has_reqi=has_reqi,has_reqs=has_reqs, & ! G. Thompson
                     calc_clean_atm_diag=calc_clean_atm_diag,          &
                  ids=1  ,ide=ni+1 , jds= 1 ,jde=nj+1 , kds=1  ,kde=nk+1 ,          &
                  ims=ib ,ime=ie   , jms=jb ,jme=je   , kms=kb ,kme=ke ,            &
                  its=1  ,ite=ni   , jts=1  ,jte=nj   , kts=1  ,kte=nk ,            &
                     tauaer3d_sw=tauaer_sw,                             & ! jararias 2013/11
                     ssaaer3d_sw=ssaaer_sw,                             & ! jararias 2013/11
                     asyaer3d_sw=asyaer_sw,                             & ! jararias 2013/11
                     swddir=swddir,swddni=swddni,swddif=swddif,         & ! jararias 2013/08/10
                     swdownc=swdownc, swddnic=swddnic, swddirc=swddirc, &
                     xcoszen=coszen,yr=yr,julian=julian,mp_physics=mp_physics,co2out=co2out ) ! jararias 2013/08/14

  call put('sw')

  ! as in radiation_driver.F (qc, qi: for ptype = 5 the arrays passed to
  ! RRTMG are the model's own):
  if( eqtset.eq.2 )then
    do k=1,nk
    do j=1,nj
    do i=1,ni
      rcvm = cp/( cv+cvv*max(0.0,qv(i,j,k))                     &
                    +cpl*max(0.0,(qc(i,j,k)+qr(i,j,k)))         &
                    +cpi*max(0.0,(qi(i,j,k)+qs(i,j,k)+qg(i,j,k))) )
      lwten(i,j,k) = lwten(i,j,k)*rcvm
      swten(i,j,k) = swten(i,j,k)*rcvm
      lwtenc(i,j,k) = lwtenc(i,j,k)*rcvm
      swtenc(i,j,k) = swtenc(i,j,k)*rcvm
    enddo
    enddo
    enddo
  endif
  call put('out')
  print *,'REPLAY DONE'
  call MPI_FINALIZE(ierr)

  CONTAINS

  ! 2D arrays are dumped without halos; the halos are never read:
  subroutine get2(name,a)
    character(len=*), intent(in) :: name
    real, intent(out), dimension(ib:ie,jb:je) :: a
    real, dimension(ni,nj) :: b
    call geta(name,b,size(b))
    a = -1.0e30
    a(1:ni,1:nj) = b
  end subroutine get2

  subroutine put(io)
    character(len=*), intent(in) :: io
    call dump_rrtmg( &
                io,trim(outdir)//'/'//io,0,mtime,p8w,p3d,pi3d,dz8w,t3d,t8w, &
                rho3d,cldfra,qv,qc,qr,qi,qs,qg,o30,effc, &
                effi,effs,lwten,lwtenc,swten,swtenc,emiss,tsk,xland,xice, &
                xsnow,albd,xlat,xlong,coszen,lwupt,lwuptc,lwdnt,lwdntc,lwupb, &
                lwupbc,lwdnb,lwdnbc,glw,olr,lwcf,swupt,swuptc,swdnt,swdntc, &
                swupb,swupbc,swdnb,swdnbc,swcf,gsw,coszr,swddir,swddni,swddif, &
                swdownc,swddnic,swddirc,xtime,gmt,degrad,declin,solcon,julian,co2out, &
                icloud,cldovrlp,o3input,has_reqc,has_reqi,has_reqs,mp_physics,calc_clean_atm_diag,yr,julday, &
                warm_rain,is_cammgmp_used,f_qv,f_qc,f_qr,f_qi,f_qs,f_qg,p_top )
  end subroutine put

  end program replay_rrtmg
