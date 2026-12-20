!-----------------------------------------------------------------------
!  replay_morrison <step dir> <out dir>
!
!  Calls the oracle's MP_GRAUPEL (same object file as cm1.exe) on inputs
!  read from <step dir>/in, in a process where nothing else of CM1 has run,
!  and writes its outputs to <out dir> in the same format as <step dir>/out.
!  Bitwise equality with <step dir>/out shows that the dump holds everything
!  the routine reads.  Module variables of
!  'input' that are not in the dump keep their load-time value.  Pure outputs
!  (fall speeds, radii, diagnostics) start at zero.
!
!  One rank replays one step directory.  do_subcloud_homog = .true. needs
!  the domain mean, so it is only supported for dumps of 1-rank runs.
!-----------------------------------------------------------------------
  program replay_morrison
  use input
  use constants , only : set_constants
  use module_mp_graupel , only : graupel_init,mp_graupel
  use cm1dump_morrison , only : dump_morrison
  use replay_io , only : indir,read_scalars,die,geti,getl,getr,getd,geta
  use mpi
  implicit none
  character(len=600) :: stepdir,outdir
  integer :: inum0,itimestep,kzcb,nranks
  real :: dt
  logical :: getdbz,getvt,dorad,dotbud,doqbud
  double precision :: tcond,tevac,tevar,train
  real, allocatable, dimension(:,:,:) :: t3d,pii,qv,qc,qr,qi,qs,qg,nni,nsn,nr,ng,nc,   &
                                         p,rho,ddz,rmh,rr,vtc,vtr,vti,vts,vtg,w,rainnc, &
                                         effc,effi,effs,effr,effg,effis
  real, allocatable, dimension(:,:) :: prate
  real, allocatable, dimension(:) :: ruh,rvh
  real, allocatable, dimension(:,:,:,:) :: tdiag,qdiag,out3d

  call MPI_INIT(ierr)
  call MPI_COMM_SIZE(MPI_COMM_WORLD,nranks,ierr)
  if( nranks.ne.1 ) call die('run on one rank')
  call get_command_argument(1,stepdir)
  call get_command_argument(2,outdir)
  indir = trim(stepdir)//'/in'
  call read_scalars()
  itimestep = geti('itimestep')
  dt = getr('dt')
  kzcb = geti('kzcb')
  getdbz = getl('getdbz')
  getvt = getl('getvt')
  dorad = getl('dorad')
  dotbud = getl('dotbud')
  doqbud = getl('doqbud')
  do_subcloud_homog = getl('do_subcloud_homog')
  radopt = geti('radopt')
  eqtset = geti('eqtset')
  testcase = geti('testcase')
  axisymm = geti('axisymm')
  ihail = geti('ihail')
  irain = geti('irain')
  numq = geti('numq')
  ndcnst = getr('ndcnst')
  tsmall = getr('tsmall')
  dx = getr('dx')
  dy = getr('dy')
  dz = getr('dz')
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
  nrain = geti('nrain')
  ibr = geti('ibr')
  ier = geti('ier')
  jbr = geti('jbr')
  jer = geti('jer')
  kbr = geti('kbr')
  ker = geti('ker')
  ibdt = geti('ibdt')
  iedt = geti('iedt')
  jbdt = geti('jbdt')
  jedt = geti('jedt')
  kbdt = geti('kbdt')
  kedt = geti('kedt')
  ntdiag = geti('ntdiag')
  ibdq = geti('ibdq')
  iedq = geti('iedq')
  jbdq = geti('jbdq')
  jedq = geti('jedq')
  kbdq = geti('kbdq')
  kedq = geti('kedq')
  nqdiag = geti('nqdiag')
  ib3d = geti('ib3d')
  ie3d = geti('ie3d')
  jb3d = geti('jb3d')
  je3d = geti('je3d')
  kb3d = geti('kb3d')
  ke3d = geti('ke3d')
  nout3d = geti('nout3d')
  td_cond = geti('td_cond')
  td_evac = geti('td_evac')
  td_evar = geti('td_evar')
  td_melt = geti('td_melt')
  td_frz = geti('td_frz')
  td_dep = geti('td_dep')
  td_subl = geti('td_subl')
  qd_cond = geti('qd_cond')
  qd_evac = geti('qd_evac')
  qd_evar = geti('qd_evar')
  qd_dep = geti('qd_dep')
  qd_subl = geti('qd_subl')
  qd_dbz = geti('qd_dbz')
  tcond = getd('tcond')
  tevac = getd('tevac')
  tevar = getd('tevar')
  train = getd('train')
  ! only used by the timers, which are off here:
  timestats = 0
  if( do_subcloud_homog .and. ( nx.ne.ni .or. ny.ne.nj ) ) call die('do_subcloud_homog needs a 1-rank dump')
  ! rd, rv, rovcp etc. come from set_constants, checked against the dump below
  call set_constants( testcase )
  call check_constants()
  call graupel_init(ihail,inum0,ndcnst,irain)

  allocate( t3d(ib:ie,jb:je,kb:ke) )
  allocate( pii(ib:ie,jb:je,kb:ke) )
  allocate( qv(ib:ie,jb:je,kb:ke) )
  allocate( qc(ib:ie,jb:je,kb:ke) )
  allocate( qr(ib:ie,jb:je,kb:ke) )
  allocate( qi(ib:ie,jb:je,kb:ke) )
  allocate( qs(ib:ie,jb:je,kb:ke) )
  allocate( qg(ib:ie,jb:je,kb:ke) )
  allocate( nni(ib:ie,jb:je,kb:ke) )
  allocate( nsn(ib:ie,jb:je,kb:ke) )
  allocate( nr(ib:ie,jb:je,kb:ke) )
  allocate( ng(ib:ie,jb:je,kb:ke) )
  allocate( nc(ib:ie,jb:je,kb:ke) )
  allocate( p(ib:ie,jb:je,kb:ke) )
  allocate( rho(ib:ie,jb:je,kb:ke) )
  allocate( ddz(ib:ie,jb:je,kb:ke) )
  allocate( rmh(ib:ie,jb:je,kb:ke) )
  allocate( rr(ib:ie,jb:je,kb:ke) )
  allocate( vtc(ib:ie,jb:je,kb:ke) )
  allocate( vtr(ib:ie,jb:je,kb:ke) )
  allocate( vti(ib:ie,jb:je,kb:ke) )
  allocate( vts(ib:ie,jb:je,kb:ke) )
  allocate( vtg(ib:ie,jb:je,kb:ke) )
  allocate( w(ib:ie,jb:je,kb:ke+1), rainnc(ib:ie,jb:je,nrain), prate(ib:ie,jb:je), ruh(ib:ie), rvh(jb:je) )
  allocate( effc(ibr:ier,jbr:jer,kbr:ker) )
  allocate( effi(ibr:ier,jbr:jer,kbr:ker) )
  allocate( effs(ibr:ier,jbr:jer,kbr:ker) )
  allocate( effr(ibr:ier,jbr:jer,kbr:ker) )
  allocate( effg(ibr:ier,jbr:jer,kbr:ker) )
  allocate( effis(ibr:ier,jbr:jer,kbr:ker) )
  allocate( tdiag(ibdt:iedt,jbdt:jedt,kbdt:kedt,ntdiag) )
  allocate( qdiag(ibdq:iedq,jbdq:jedq,kbdq:kedq,nqdiag) )
  allocate( out3d(ib3d:ie3d,jb3d:je3d,kb3d:ke3d,nout3d) )
  ! (the effective radii start at the value that CM1 gives them, which stays in the halos)
  vtc = 0.0
  vtr = 0.0
  vti = 0.0
  vts = 0.0
  vtg = 0.0
  effc = 25.0e-6
  effi = 25.0e-6
  effs = 25.0e-6
  effr = 0.0
  effg = 0.0
  effis = 0.0
  tdiag = 0.0
  qdiag = 0.0
  out3d = 0.0
  call geta('t3d',t3d,size(t3d))
  call geta('qv',qv,size(qv))
  call geta('qc',qc,size(qc))
  call geta('qr',qr,size(qr))
  call geta('qi',qi,size(qi))
  call geta('qs',qs,size(qs))
  call geta('qg',qg,size(qg))
  call geta('nni',nni,size(nni))
  call geta('ns',nsn,size(nsn))
  call geta('nr',nr,size(nr))
  call geta('ng',ng,size(ng))
  call geta('nc',nc,size(nc))
  call geta('rainnc',rainnc,size(rainnc))
  call geta('prate',prate,size(prate))
  call geta('pii',pii,size(pii))
  call geta('p',p,size(p))
  call geta('rho',rho,size(rho))
  call geta('ddz',ddz,size(ddz))
  call geta('rmh',rmh,size(rmh))
  call geta('rr',rr,size(rr))
  call geta('w',w,size(w))
  call geta('ruh',ruh,size(ruh))
  call geta('rvh',rvh,size(rvh))

  call MP_GRAUPEL(itimestep,t3d,pii,qv,qc,qr,qi,qs,qg,nni,nsn,nr,ng,nc,   &
                p,rho,dt,ddz,w,rainnc,prate,                                &
                effc,effi,effs,effr,effg,effis,tcond,tevac,tevar,train,     &
                ruh,rvh,rmh,rr,getdbz,vtc,vtr,vti,vts,vtg,getvt,dorad,      &
                dotbud,doqbud,tdiag,qdiag,out3d,kzcb)

  call dump_morrison('out',trim(outdir),itimestep,t3d,pii,qv,qc,qr,qi,qs,qg,nni,nsn,nr,ng,nc,   &
                p,rho,dt,ddz,w,rainnc,prate,                                &
                effc,effi,effs,effr,effg,effis,tcond,tevac,tevar,train,     &
                ruh,rvh,rmh,rr,getdbz,vtc,vtr,vti,vts,vtg,getvt,dorad,      &
                dotbud,doqbud,tdiag,qdiag,out3d,kzcb)

  print *,'REPLAY DONE'
  call MPI_FINALIZE(ierr)

  CONTAINS

  subroutine check_constants()
    use constants , only : rd,rv,rovcp
    if( rd.ne.getr('rd') .or. rv.ne.getr('rv') .or. rovcp.ne.getr('rovcp') ) call die('constants differ')
  end subroutine check_constants

  end program replay_morrison
