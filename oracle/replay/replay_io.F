!-----------------------------------------------------------------------
!  replay_io:  read one per-routine dump directory (see cm1dump.F):
!  scalars by name (from their bits) and arrays with their dumped bounds.
!  Every miss is an error.
!-----------------------------------------------------------------------
  MODULE replay_io
  implicit none
  public
  character(len=600), save :: indir
  integer, parameter :: maxs = 2000
  integer, save :: ns = 0
  character(len=32), save :: sname(maxs)
  character(len=4), save :: stype(maxs)
  integer(kind=8), save :: sbits(maxs)

  CONTAINS

  subroutine read_scalars()
    integer :: iu,ios
    character(len=200) :: line
    character(len=40) :: val,hx
    open(newunit=iu,file=trim(indir)//'/scalars.txt',status='old',action='read')
    do
      read(iu,'(a)',iostat=ios) line
      if( ios.ne.0 ) exit
      ns = ns+1
      if( ns.gt.maxs ) call die('too many scalars')
      read(line,*) sname(ns),stype(ns),val,hx
      read(hx,'(z16)') sbits(ns)
    enddo
    close(iu)
  end subroutine read_scalars

  subroutine die(msg)
    character(len=*), intent(in) :: msg
    print *,'REPLAY ERROR: ',trim(msg)
    error stop 1
  end subroutine die

  integer function find(name,typ)
    character(len=*), intent(in) :: name,typ
    integer :: n
    do n=1,ns
      if( sname(n).eq.name )then
        if( stype(n).ne.typ ) call die('type of '//name)
        find = n
        return
      endif
    enddo
    call die('missing scalar '//name)
    find = 0
  end function find

  integer function geti(name)
    character(len=*), intent(in) :: name
    integer(kind=4) :: i4
    i4 = transfer(int(sbits(find(name,'i4')),8),i4)   ! low word (little endian)
    geti = i4
  end function geti

  logical function getl(name)
    character(len=*), intent(in) :: name
    getl = sbits(find(name,'l')).ne.0
  end function getl

  real function getr(name)
    character(len=*), intent(in) :: name
    real :: x
    if( kind(x).eq.4 )then
      getr = transfer(sbits(find(name,'r4')),x)
    else
      getr = transfer(sbits(find(name,'r8')),x)
    endif
  end function getr

  double precision function getd(name)
    character(len=*), intent(in) :: name
    double precision :: x
    getd = transfer(sbits(find(name,'r8')),x)
  end function getd

  ! read array <name> into a(n); its dumped size and kind must match
  subroutine geta(name,a,n)
    character(len=*), intent(in) :: name
    integer, intent(in) :: n
    real, intent(out) :: a(n)
    integer :: iu,ios
    integer(kind=8) :: sz
    inquire(file=trim(indir)//'/'//name//'.bin',size=sz)
    if( sz.ne.int(n,8)*kind(a) ) call die('size of array '//name)
    open(newunit=iu,file=trim(indir)//'/'//name//'.bin',status='old',action='read',form='unformatted',access='stream')
    read(iu,iostat=ios) a
    if( ios.ne.0 ) call die('read of '//name)
    close(iu)
  end subroutine geta

  END MODULE replay_io
