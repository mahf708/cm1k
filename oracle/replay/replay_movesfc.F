!-----------------------------------------------------------------------
!  replay_movesfc <step dir> <out dir>
!
!  Calls the oracle's movesfc (adv_routines.F) the way solve3 does when the
!  domain moves (imove = 1, sfcmodel = 2, 3 or 4) on the fields read from
!  <step dir>/in, and writes the result like <step dir>/out.
!  One rank, periodic sides.  <step dir> must hold the whole domain without
!  halos (bounds 1:nx, 1:ny): mergedump.py makes it from the dumps of a
!  multi-rank run, so a match also shows that the result does not depend on
!  the decomposition.
!-----------------------------------------------------------------------
  program replay_movesfc
  use input
  use constants , only : epsilon,cfl_move
  use adv_routines , only : movesfc
  use cm1dump_movesfc , only : dump_movesfc
  use replay_io , only : indir,read_scalars,die,geti,getr,geta
  use mpi
  implicit none
  character(len=600) :: stepdir,outdir
  integer :: nranks,nsoil,n
  real :: dt
  real, allocatable, dimension(:) :: uh,vh
  real, allocatable, dimension(:,:) :: znt,ust,hfx,qfx,qsfc,tsk,tmn
  real, allocatable, dimension(:,:,:) :: tslb,rain

  call MPI_INIT(ierr)
  call MPI_COMM_SIZE(MPI_COMM_WORLD,nranks,ierr)
  if( nranks.ne.1 ) call die('run on one rank')
  call get_command_argument(1,stepdir)
  call get_command_argument(2,outdir)
  indir = trim(stepdir)//'/in'
  call read_scalars()
  dt = getr('dt')
  umove = getr('umove')
  vmove = getr('vmove')
  rdx = getr('rdx')
  rdy = getr('rdy')
  min_dx = getr('min_dx')
  min_dy = getr('min_dy')
  nsoil = geti('num_soil_layers')
  hadvordrs = geti('hadvordrs')
  imoist = geti('imoist')
  output_rain = geti('output_rain')
  nrain = geti('nrain')
  ngxy = geti('ngxy')
  ni = geti('ni')
  nj = geti('nj')
  nx = geti('nx')
  ny = geti('ny')
  if( ni.ne.nx .or. nj.ne.ny ) call die('needs a one-rank or merged dump')
  if( geti('ibw')+geti('ibe')+geti('ibs')+geti('ibn').ne.0 ) call die('periodic sides only')
  if( getr('epsilon').ne.epsilon .or. getr('cfl_move').ne.cfl_move ) call die('constants differ')
  if( output_rain.lt.1 .or. imoist.ne.1 ) call die('configuration not supported')
  ibw = 0
  ibe = 0
  ibs = 0
  ibn = 0
  myid = 0
  mywest = 0
  myeast = 0
  mysouth = 0
  mynorth = 0
  nf = 0
  timestats = 0
  cmp = ngxy
  imp = ni
  jmp = nj
  ! the dumped arrays hold the owned points:
  allocate( uh(ni),vh(nj),znt(ni,nj),ust(ni,nj),hfx(ni,nj),qfx(ni,nj),qsfc(ni,nj),tsk(ni,nj),tmn(ni,nj) )
  allocate( tslb(ni,nj,nsoil),rain(ni,nj,nrain) )
  call geta('uh',uh,size(uh))
  call geta('vh',vh,size(vh))
  call geta('znt',znt,size(znt))
  call geta('ust',ust,size(ust))
  call geta('hfx',hfx,size(hfx))
  call geta('qfx',qfx,size(qfx))
  call geta('qsfc',qsfc,size(qsfc))
  call geta('tsk',tsk,size(tsk))
  call geta('tmn',tmn,size(tmn))
  call geta('tslb',tslb,size(tslb))
  call geta('rain',rain,size(rain))

  ! the order and the WENO epsilons of solve3:
  call move(znt,0.0001*epsilon)
  call move(ust,1.0*epsilon)
  call move(hfx,100.0*epsilon)
  call move(qfx,1.0e-6*epsilon)
  call move(qsfc,1.0e-6*epsilon)
  call move(tsk,200.0*epsilon)
  call move(tmn,200.0*epsilon)
  do n=1,nsoil
    call move(tslb(1,1,n),200.0*epsilon)
  enddo
  call move(rain(1,1,2),10.0*epsilon)

  ib = 1
  ie = ni
  jb = 1
  je = nj
  ibl = 1
  iel = ni
  jbl = 1
  jel = nj
  call dump_movesfc('out',trim(outdir),0,nsoil,dt,uh,vh,znt,ust,hfx,qfx,qsfc,tsk,tmn,tslb,rain)
  print *,'REPLAY DONE'
  call MPI_FINALIZE(ierr)

  CONTAINS

  subroutine move(a,eps)
    real, intent(inout) :: a(ni,nj)
    real, intent(in) :: eps
    double precision :: weps
    integer :: reqs(8)
    real, dimension(1-ngxy:ni+ngxy) :: uhh
    real, dimension(1-ngxy:nj+ngxy) :: vhh
    real, dimension(1-ngxy:ni+ngxy,1-ngxy:nj+ngxy) :: sfc,d1,d2,d3
    real, dimension(cmp,jmp) :: w1,w2,e1,e2
    real, dimension(imp,cmp) :: s1,s2,n1,n2
    ib = 1-ngxy
    ie = ni+ngxy
    jb = 1-ngxy
    je = nj+ngxy
    weps = eps
    ! nothing but the owned points may be read:
    sfc = 1.0e30
    uhh = 1.0e30
    vhh = 1.0e30
    d1 = 1.0e30
    sfc(1:ni,1:nj) = a
    uhh(1:ni) = uh
    vhh(1:nj) = vh
    call movesfc(0.0,dt,weps,uhh,vhh,sfc,d1,d2,d3,reqs,w1,w2,e1,e2,s1,s2,n1,n2)
    a = sfc(1:ni,1:nj)
  end subroutine move

  end program replay_movesfc
