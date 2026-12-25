!======================================================================
!! Reading and evaluation of LHAPDF6 "lhagrid1" PDF sets without LHAPDF.
!!
!! This module is self-contained: it uses neither LHAPDF nor the rest of
!! hoppet. Each member lives in its own lhagrid_pdf object, there is no
!! global state, and evaluation is thread-safe (the routines are declared
!! recursive so that no compiler gives them static local variables). The
!! exception is lhagrid_cache, of which each thread needs its own.
!!
!! The numerics follow LHAPDF's defaults, so that the two agree to
!! rounding accuracy:
!!   - "logcubic" interpolation (cubic Hermite in ln x and ln Q^2, not
!!     crossing the Q subgrid boundaries at flavour thresholds)
!!   - "continuation" extrapolation outside the grid
!!   - "ipol" alpha_s, interpolated from the table in the metadata
!! Sets that ask for another interpolator or extrapolator are refused.
!!
!! Files are searched for as in LHAPDF, see lhagrid_data_path. Metadata are
!! looked up first in the member's header, then in the set's .info file,
!! then in lhapdf.conf.
!!
!! Four types are provided. Their procedures can be called either way:
!! "call pdf%eval(x,q2,res)" or "call lhagrid_eval(pdf,x,q2,res)".
!!   lhagrid_info   what is known about a set or member, without its grid
!!   lhagrid_pdf    extends lhagrid_info by the grid of one member
!!   lhagrid_set    all members of a set on one common grid. Position and
!!                  weights of a point are worked out once for all members.
!!   lhagrid_cache  the latest results of a lhagrid_set, for programs that
!!                  ask for one member after the other at the same points
!======================================================================
module hoppet_lhagrid
  use, intrinsic :: iso_c_binding,   only: dp => c_double
  use, intrinsic :: iso_fortran_env, only: int64
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
  implicit none
  private

  type lhagrid_entry
    character(len=:), allocatable :: key, val
  end type lhagrid_entry

  type lhagrid_meta
    integer :: n = 0
    type(lhagrid_entry), allocatable :: entries(:)
  end type lhagrid_meta

  !! one Q subgrid, as read from the file
  type lhagrid_block
    real(dp), allocatable :: q(:)
    real(dp), allocatable :: xf(:,:,:)    ! (flavour, Q, x), the order in the file
  end type lhagrid_block

  !! Information about a set or one of its members. Numbers that are not given
  !! are -1, texts empty and lists of size zero, unless noted otherwise.
  type, public :: lhagrid_info
    !! 0 if usable, otherwise one of the lhagrid_err_* codes
    integer :: status = -1
    character(len=:), allocatable :: message        !< explains a non-zero status
    character(len=:), allocatable :: set_name
    character(len=:), allocatable :: set_dir        !< directory of the .info file
    integer :: member = -1                          !< -1 for the set as a whole
    character(len=:), allocatable :: description, authors, reference
    character(len=:), allocatable :: pdf_type       !< central, error, replica ...; members only
    integer  :: lhapdf_id    = -1                   !< of the set's member 0
    integer  :: data_version = -1
    integer  :: num_members  = -1                   !< including member 0
    integer  :: particle     = 2212                 !< PDG id; the proton if not given
    integer  :: order_qcd    = -1                   !< 0 for LO, 1 for NLO ...
    integer,  allocatable :: flavours(:)            !< PDG ids
    character(len=:), allocatable :: flavour_scheme !< variable or fixed
    integer  :: num_flavours = -1                   !< largest number of active flavours
    real(dp) :: xmin = -1, xmax = -1, qmin = -1, qmax = -1
    real(dp) :: mz   = -1
    real(dp) :: quark_mass(6) = -1                  !< d, u, s, c, b, t
    !! hessian, symmhessian, replicas ... in lower case; unknown if not given
    character(len=:), allocatable :: error_type
    real(dp) :: error_conf_level = -1               !< per cent; 1 sigma if not given, -1 for replicas
    character(len=:), allocatable :: alphas_type    !< ipol, ode, analytic
    integer  :: alphas_order = -1
    real(dp) :: alphas_mz    = -1
    real(dp), allocatable :: alphas_qs(:), alphas_vals(:)
    type(lhagrid_meta), private :: meta(3)          ! member, set, lhapdf.conf
  contains
    procedure :: load       => lhagrid_load_info
    procedure :: get_string => lhagrid_get_string
    procedure :: get_real   => lhagrid_get_real
    procedure :: get_int    => lhagrid_get_int
    procedure :: get_reals  => lhagrid_get_reals
  end type lhagrid_info

  type, public, extends(lhagrid_info) :: lhagrid_pdf
    integer :: nx = 0, nq = 0, nfl = 0
    !! grid knots; Q knots at a threshold between two subgrids appear twice
    real(dp), allocatable :: x(:), logx(:), q(:), q2(:), logq2(:)
    integer,  allocatable :: pid(:)       !< PDG id of each flavour in the grid
    !! cubic coefficients in ln x: (flavour, power 3..0, ix, iq)
    real(dp), allocatable, private :: c(:,:,:,:)
    integer,  private :: slot(-6:6) = 0   ! position in pid(:) of tbar..t, 0=gluon
    integer,  private :: force_positive = 0
    !! alpha_s table and its derivatives at both ends of each interval
    integer,  private :: nas = 0
    real(dp), allocatable, private :: as_q2(:), as_logq2(:), as_val(:), as_dlo(:), as_dhi(:)
  contains
    procedure :: load        => lhagrid_load
    procedure :: eval        => lhagrid_eval
    procedure :: eval_pid    => lhagrid_eval_pid
    procedure :: alphas      => lhagrid_alphas
    procedure :: has_flavour => lhagrid_has_flavour
    procedure :: has_alphas  => lhagrid_has_alphas
  end type lhagrid_pdf

  !! All members of a set, which must have the same knots and flavours
  type, public :: lhagrid_set
    integer :: status = -1                          !< as in lhagrid_info
    character(len=:), allocatable :: message
    integer :: size = 0                             !< number of members
    !! (0:size-1): metadata and alpha_s of each member. Their grids are in the
    !! set, so that evaluating them gives NaN; use the set's procedures.
    type(lhagrid_pdf), allocatable :: members(:)
    !! knots and flavours as for one member, but with coefficients for all: the
    !! first index of c is member+1 + size*(flavour-1)
    type(lhagrid_pdf), private :: grid
    !! the coefficients if they are in memory of the caller, see fill
    real(dp), pointer, contiguous, private :: c(:,:,:,:) => null()
  contains
    procedure :: load            => lhagrid_set_load
    procedure :: load_info       => lhagrid_set_load_info
    procedure :: grid_size       => lhagrid_set_grid_size
    procedure :: fill            => lhagrid_set_fill
    procedure :: use_grid        => lhagrid_set_use_grid
    procedure :: eval_pid        => lhagrid_set_eval_pid
    procedure :: eval_member_pid => lhagrid_set_eval_member_pid
  end type lhagrid_set

  type lhagrid_point
    real(dp) :: x = 0, q2 = 0
    integer  :: id = 0
  end type lhagrid_point

  !! The latest points at which a set was evaluated, with the results of all
  !! members. The first request for a point evaluates all members, the others
  !! are then only looked up.
  !!
  !! This is meant for members that go through the points in the same order,
  !! each with many points before the next member follows. The cache is
  !! therefore a list, and each member continues where it found its previous
  !! point. The order matters for the speed only: a point that is not found is
  !! evaluated again.
  !!
  !! Evaluation changes the cache, so each thread needs its own. They can share
  !! the set, which must outlive them; after loading it again, call init again.
  type, public :: lhagrid_cache
    type(lhagrid_set), pointer, private :: set => null()
    integer, private :: size = 0                    ! number of members
    integer, private :: npoints = 0                 ! length of the lists, a power of 2
    !! number of points evaluated so far; point n, counted from 0, is kept at
    !! position modulo(n, npoints)
    integer(int64), private :: end = 0, as_end = 0
    !! (0:size-1): the point at which each member continues
    integer(int64), allocatable, private :: next(:), as_next(:)
    type(lhagrid_point), allocatable, private :: points(:)
    real(dp), allocatable, private :: vals(:,:)     ! (member, position)
    !! the same for alpha_s, if all members have the same table of it
    logical,  private :: one_alphas = .false.
    real(dp), allocatable, private :: as_q2(:), as_val(:)
  contains
    procedure :: init     => lhagrid_cache_init
    procedure :: eval_pid => lhagrid_cache_eval_pid
    procedure :: alphas   => lhagrid_cache_alphas
  end type lhagrid_cache

  integer, parameter, public :: lhagrid_err_notfound    = 1  !< set or member not found
  integer, parameter, public :: lhagrid_err_format      = 2  !< malformed file
  integer, parameter, public :: lhagrid_err_unsupported = 3  !< valid, but not handled here

  public :: lhagrid_load_info, lhagrid_data_path
  public :: lhagrid_load, lhagrid_eval, lhagrid_eval_pid, lhagrid_alphas
  public :: lhagrid_set_load_info, lhagrid_set_grid_size, lhagrid_set_fill, lhagrid_set_use_grid
  public :: lhagrid_set_load, lhagrid_set_eval_pid, lhagrid_set_eval_member_pid
  public :: lhagrid_cache_init, lhagrid_cache_eval_pid, lhagrid_cache_alphas
  public :: lhagrid_has_flavour, lhagrid_has_alphas, lhagrid_quark_mass
  public :: lhagrid_get_string, lhagrid_get_real, lhagrid_get_int, lhagrid_get_reals

  character(len=*), parameter :: default_paths = '/usr/share/LHAPDF:/usr/local/share/LHAPDF'
  character, parameter :: nl = char(10), cr = char(13), tab = char(9)

contains

  !====================================================================
  !                              Loading
  !====================================================================

  !! Load one member of a set, by default member 0. Check self%status afterwards.
  subroutine lhagrid_load(self, set_name, member)
    class(lhagrid_pdf), intent(inout) :: self
    character(len=*),   intent(in)  :: set_name
    integer, optional,  intent(in)  :: member
    if (present(member)) then
      call load_member(self, set_name, member, with_grid=.true.)
    else
      call load_member(self, set_name, 0, with_grid=.true.)
    end if
  end subroutine lhagrid_load

  subroutine load_member(self, set_name, member, with_grid)
    class(lhagrid_pdf), intent(inout) :: self
    character(len=*),   intent(in)    :: set_name
    integer,            intent(in)    :: member
    logical,            intent(in)    :: with_grid
    character(len=:), allocatable     :: text
    integer :: pos
    call reset_info(self)
    call reset_grid(self)
    self%member = member
    call open_set(self, set_name)
    if (self%status > 0) return
    call open_member(self, text, pos)
    if (self%status > 0) return
    call check_supported(self)
    if (self%status > 0) return
    call fill_info(self)
    if (with_grid) call read_grids(self, text, pos)
    if (self%status > 0) return
    call setup_alphas(self)
    if (self%status > 0) return
    self%force_positive = lhagrid_get_int(self, 'ForcePositive', 0)
    self%status = 0
  end subroutine load_member

  !! Load all members of a set. Fails with lhagrid_err_unsupported if their
  !! grids differ in knots or flavours.
  subroutine lhagrid_set_load(self, set_name)
    class(lhagrid_set), intent(inout) :: self
    character(len=*),   intent(in)    :: set_name
    real(dp), allocatable :: c(:,:,:,:)
    call start_set(self, set_name)
    if (self%status /= 0) return
    call read_members(self, set_name, c)
    if (self%status == 0) call move_alloc(c, self%grid%c)
  end subroutine lhagrid_set_load

  !! The same without the grids, which take most of the time and memory. The
  !! PDFs are NaN until use_grid is called; alpha_s and metadata are complete.
  !! This is for several processes that share the grids:
  !!   all:  call set%load_info(name)
  !!   all:  get the same memory for set%grid_size() numbers
  !!   one:  call set%fill(memory), check set%status and tell the others
  !!   all:  call set%use_grid(memory)
  subroutine lhagrid_set_load_info(self, set_name)
    class(lhagrid_set), intent(inout) :: self
    character(len=*),   intent(in)    :: set_name
    type(lhagrid_pdf) :: first
    integer :: m
    call start_set(self, set_name)
    if (self%status /= 0) return
    call lhagrid_load(first, set_name, 0)
    self%status  = first%status
    self%message = first%message
    if (self%status == 0) call copy_knots(self%grid, first)
    do m = 0, self%size-1
      if (self%status /= 0) exit
      call load_member(self%members(m), set_name, m, with_grid=.false.)
      ! fill checks that this is true for all of them
      call copy_knots(self%members(m), first)
      self%status  = self%members(m)%status
      self%message = self%members(m)%message
    end do
    if (self%status /= 0) call clear_set(self)
  end subroutine lhagrid_set_load_info

  !! Number of real(dp) that fill needs
  pure integer(int64) function lhagrid_set_grid_size(self) result(n)
    class(lhagrid_set), intent(in) :: self
    n = int(self%size, int64) * self%grid%nfl * 4 * max(self%grid%nx-1, 0) * self%grid%nq
  end function lhagrid_set_grid_size

  !! Read the grids into c, which must have grid_size() elements. The set must
  !! have been loaded. Changes self%status if that fails.
  subroutine lhagrid_set_fill(self, c)
    class(lhagrid_set), intent(inout) :: self
    real(dp), target, contiguous, intent(inout) :: c(:)
    character(len=:), allocatable :: set_name
    real(dp), allocatable :: none(:,:,:,:)
    if (self%status /= 0) return
    if (size(c, kind=int64) < lhagrid_set_grid_size(self)) then
      self%status  = lhagrid_err_format
      self%message = 'the memory for the grids is too small'
      return
    end if
    set_name = self%members(0)%set_name
    call read_members(self, set_name, none, c)
  end subroutine lhagrid_set_fill

  !! Evaluate the grids in c, which fill has written, maybe in another process.
  !! c must stay in place as long as the set is used.
  subroutine lhagrid_set_use_grid(self, c)
    class(lhagrid_set), intent(inout) :: self
    real(dp), target, contiguous, intent(in) :: c(:)
    if (self%status /= 0) return
    if (allocated(self%grid%c)) deallocate(self%grid%c)
    self%c(1:self%size*self%grid%nfl, 1:4, 1:self%grid%nx-1, 1:self%grid%nq) => c
  end subroutine lhagrid_set_use_grid

  !! Forget the old contents and find out the number of members
  subroutine start_set(self, set_name)
    class(lhagrid_set), intent(inout) :: self
    character(len=*),   intent(in)    :: set_name
    type(lhagrid_info) :: info
    call clear_set(self)
    call lhagrid_load_info(info, set_name)
    self%status  = info%status
    self%message = info%message
    if (self%status /= 0) return
    if (info%num_members < 1) then
      self%status  = lhagrid_err_format
      self%message = trim(set_name)//': no NumMembers'
      return
    end if
    self%size = info%num_members
    allocate(self%members(0:self%size-1))
  end subroutine start_set

  subroutine clear_set(self)
    class(lhagrid_set), intent(inout) :: self
    if (allocated(self%members)) deallocate(self%members)
    call reset_info(self%grid)
    call reset_grid(self%grid)
    self%c => null()
    self%size = 0
  end subroutine clear_set

  !! Everything about a grid but the coefficients
  subroutine copy_knots(to, from)
    class(lhagrid_pdf), intent(inout) :: to
    class(lhagrid_pdf), intent(in)    :: from
    to%x     = from%x
    to%logx  = from%logx
    to%q     = from%q
    to%q2    = from%q2
    to%logq2 = from%logq2
    to%pid   = from%pid
    to%nx    = from%nx
    to%nq    = from%nq
    to%nfl   = from%nfl
    to%slot  = from%slot
    to%force_positive = from%force_positive
  end subroutine copy_knots

  !! Read all members. Their coefficients go to memory if it is given, and to c
  !! otherwise, which is then allocated here.
  subroutine read_members(self, set_name, c, memory)
    class(lhagrid_set), intent(inout) :: self
    character(len=*),   intent(in)    :: set_name
    real(dp), allocatable, target, intent(out) :: c(:,:,:,:)
    real(dp), target, contiguous, optional, intent(inout) :: memory(:)
    integer, parameter :: nblock = 16
    real(dp), pointer, contiguous :: p(:,:,:,:)
    integer :: n, m, m0, m1, f, k, ix, iq
    logical :: ok
    n = self%size
    do m0 = 0, n-1, nblock             ! in blocks, to limit the memory needed
      m1 = min(m0 + nblock, n) - 1
      do m = m0, m1
        associate (pdf => self%members(m), g => self%grid)
          call lhagrid_load(pdf, set_name, m)
          self%status  = pdf%status
          self%message = pdf%message
          if (self%status /= 0) exit
          if (m == 0) then
            call copy_knots(g, pdf)
            if (present(memory)) then
              p(1:n*g%nfl, 1:4, 1:g%nx-1, 1:g%nq) => memory
            else
              allocate(c(n*g%nfl, 4, g%nx-1, g%nq))
              p => c
            end if
          end if
          ok = pdf%nx == g%nx .and. pdf%nq == g%nq .and. pdf%nfl == g%nfl .and. &
               pdf%force_positive == g%force_positive
          if (ok) ok = all(pdf%x == g%x) .and. all(pdf%q == g%q) .and. all(pdf%pid == g%pid)
          if (.not. ok) then
            self%status  = lhagrid_err_unsupported
            self%message = trim(set_name)//': the members have different grids'
            exit
          end if
        end associate
      end do
      if (self%status /= 0) exit
      do iq = 1, self%grid%nq
        do ix = 1, self%grid%nx - 1
          do k = 1, 4
            do f = 1, self%grid%nfl
              do m = m0, m1
                p(m+1 + n*(f-1), k, ix, iq) = self%members(m)%c(f, k, ix, iq)
              end do
            end do
          end do
        end do
      end do
      do m = m0, m1
        deallocate(self%members(m)%c)
      end do
    end do
    if (self%status /= 0) call clear_set(self)
  end subroutine read_members

  !! Information only: about the set, or about a member if one is given
  subroutine lhagrid_load_info(self, set_name, member)
    class(lhagrid_info), intent(inout) :: self
    character(len=*),    intent(in)  :: set_name
    integer, optional,   intent(in)  :: member
    character(len=:), allocatable    :: text
    integer :: pos
    call reset_info(self)
    call open_set(self, set_name)
    if (self%status > 0) return
    if (present(member)) then
      self%member = member
      call open_member(self, text, pos)
      if (self%status > 0) return
    end if
    call fill_info(self)
    self%status = 0
  end subroutine lhagrid_load_info

  !! Back to the initial state. The load routines call this instead of having
  !! polymorphic intent(out) arguments, with which gfortran 16 crashes.
  subroutine reset_info(info)
    class(lhagrid_info), intent(inout) :: info
    integer :: i
    info%status  = -1
    info%member  = -1
    info%message = ''
    info%set_dir = ''
    do i = 1, 3
      info%meta(i)%n = 0
    end do
    call fill_info(info)             ! without metadata: the defaults
  end subroutine reset_info

  subroutine reset_grid(pdf)
    class(lhagrid_pdf), intent(inout) :: pdf
    pdf%nx  = 0
    pdf%nq  = 0
    pdf%nfl = 0
    pdf%nas = 0
    pdf%slot = 0
    pdf%force_positive = 0
    if (allocated(pdf%x))     deallocate(pdf%x, pdf%pid)
    if (allocated(pdf%logx))  deallocate(pdf%logx)
    if (allocated(pdf%q))     deallocate(pdf%q)
    if (allocated(pdf%c))     deallocate(pdf%c)
    if (allocated(pdf%q2))    deallocate(pdf%q2, pdf%logq2)
    if (allocated(pdf%as_q2)) deallocate(pdf%as_q2, pdf%as_logq2, pdf%as_val, pdf%as_dlo, pdf%as_dhi)
  end subroutine reset_grid

  !! Read lhapdf.conf and the set's .info file
  subroutine open_set(info, set_name)
    class(lhagrid_info), intent(inout) :: info
    character(len=*),    intent(in)    :: set_name
    character(len=:), allocatable :: name, text
    logical :: ok
    info%set_name = trim(set_name)
    if (len_trim(set_name) == 0) then
      call fail(info, lhagrid_err_notfound, 'empty set name')
      return
    end if
    name = find_file('lhapdf.conf')
    if (len(name) > 0) then
      call read_file(name, text, ok)
      if (ok) call parse_metadata(text, info%meta(3))
    end if
    name = find_file(info%set_name//'/'//info%set_name//'.info')
    if (len(name) == 0) then
      call fail(info, lhagrid_err_notfound, 'no '//info%set_name//'.info found in '//lhagrid_data_path())
      return
    end if
    info%set_dir = name(:index(name, '/', back=.true.)-1)
    call read_file(name, text, ok)
    if (.not. ok) then
      call fail(info, lhagrid_err_notfound, 'cannot read '//name)
      return
    end if
    call parse_metadata(text, info%meta(2))
  end subroutine open_set

  !! Read the file of member info%member and its header; pos is the start of
  !! the first separator line. As in LHAPDF, the file need not be in the same
  !! directory as the .info file.
  subroutine open_member(info, text, pos)
    class(lhagrid_info),           intent(inout) :: info
    character(len=:), allocatable, intent(out)   :: text
    integer,                       intent(out)   :: pos
    character(len=:), allocatable :: target, name
    character(len=12) :: num
    logical :: ok
    pos = 0
    if (info%member < 0) then
      call fail(info, lhagrid_err_notfound, 'invalid member number')
      return
    end if
    write(num,'(i0.4)') info%member
    target = info%set_name//'/'//info%set_name//'_'//trim(num)//'.dat'
    name = find_file(target)
    ok = len(name) > 0
    if (ok) call read_file(name, text, ok)
    if (.not. ok) then
      call fail(info, lhagrid_err_notfound, 'cannot read '//target//' in '//lhagrid_data_path())
      return
    end if
    pos = next_separator(text, 1)
    if (pos == 0) then
      call fail(info, lhagrid_err_format, 'no --- separator in member file')
      return
    end if
    call parse_metadata(text(1:pos-1), info%meta(1))
  end subroutine open_member

  !! Copy the standard metadata to the components of info
  subroutine fill_info(info)
    class(lhagrid_info), intent(inout) :: info
    real(dp), parameter   :: one_sigma = 100*erf(sqrt(0.5_dp))
    character(len=8), parameter :: masses(6) = [character(len=8) :: &
         'MDown', 'MUp', 'MStrange', 'MCharm', 'MBottom', 'MTop']
    real(dp), allocatable :: v(:)
    integer :: i
    info%description      = lhagrid_get_string(info, 'SetDesc', '')
    info%authors          = lhagrid_get_string(info, 'Authors', '')
    info%reference        = lhagrid_get_string(info, 'Reference', '')
    info%pdf_type         = lower(lhagrid_get_string(info, 'PdfType', ''))
    info%lhapdf_id        = lhagrid_get_int(info, 'SetIndex', -1)
    info%data_version     = lhagrid_get_int(info, 'DataVersion', -1)
    info%num_members      = lhagrid_get_int(info, 'NumMembers', -1)
    info%particle         = lhagrid_get_int(info, 'Particle', 2212)
    info%order_qcd        = lhagrid_get_int(info, 'OrderQCD', -1)
    info%flavour_scheme   = lower(lhagrid_get_string(info, 'FlavorScheme', ''))
    info%num_flavours     = lhagrid_get_int(info, 'NumFlavors', -1)
    info%xmin             = lhagrid_get_real(info, 'XMin', -1.0_dp)
    info%xmax             = lhagrid_get_real(info, 'XMax', -1.0_dp)
    info%qmin             = lhagrid_get_real(info, 'QMin', -1.0_dp)
    info%qmax             = lhagrid_get_real(info, 'QMax', -1.0_dp)
    info%mz               = lhagrid_get_real(info, 'MZ', -1.0_dp)
    do i = 1, 6
      info%quark_mass(i)  = lhagrid_get_real(info, trim(masses(i)), -1.0_dp)
    end do
    info%error_type       = lower(lhagrid_get_string(info, 'ErrorType', 'unknown'))
    info%error_conf_level = lhagrid_get_real(info, 'ErrorConfLevel', &
         merge(-1.0_dp, one_sigma, index(info%error_type, 'replicas') == 1))
    info%alphas_type      = lower(lhagrid_get_string(info, 'AlphaS_Type', ''))
    info%alphas_order     = lhagrid_get_int(info, 'AlphaS_OrderQCD', -1)
    info%alphas_mz        = lhagrid_get_real(info, 'AlphaS_MZ', -1.0_dp)
    call list('AlphaS_Qs', info%alphas_qs)
    call list('AlphaS_Vals', info%alphas_vals)
    call list('Flavors', v)
    info%flavours = nint(v)
  contains
    subroutine list(key, vals)
      character(len=*),      intent(in)  :: key
      real(dp), allocatable, intent(out) :: vals(:)
      logical :: found
      call lhagrid_get_reals(info, key, vals, found)
      if (.not. found) vals = [real(dp) ::]
    end subroutine list
  end subroutine fill_info

  subroutine fail(info, code, message)
    class(lhagrid_info), intent(inout) :: info
    integer,             intent(in)    :: code
    character(len=*),    intent(in)    :: message
    info%status  = code
    info%message = info%set_name//': '//message
  end subroutine fail

  !! The directories searched, separated by colons, by LHAPDF's rules:
  !! those in the environment variable LHAPDF_DATA_PATH or, only if that is not
  !! set, in LHAPATH; then the default ones, unless the variable ends in "::".
  function lhagrid_data_path() result(paths)
    character(len=:), allocatable :: paths
    character(len=:), allocatable :: var
    integer :: i, j
    logical :: is_set
    call get_variable('LHAPDF_DATA_PATH', var, is_set)
    if (.not. is_set) call get_variable('LHAPATH', var, is_set)
    j = len(var)
    if (j < 2) then
      var = var//':'//default_paths
    else if (var(j-1:j) /= '::') then
      var = var//':'//default_paths
    end if
    paths = ''                       ! leave out empty entries
    do i = 1, len(var)
      if (var(i:i) == ':') then
        if (len(paths) == 0) cycle
        if (paths(len(paths):) == ':') cycle
      end if
      paths = paths//var(i:i)
    end do
    if (len(paths) > 0) then
      if (paths(len(paths):) == ':') paths = paths(:len(paths)-1)
    end if
  end function lhagrid_data_path

  subroutine get_variable(name, val, is_set)
    character(len=*),              intent(in)  :: name
    character(len=:), allocatable, intent(out) :: val
    logical,                       intent(out) :: is_set
    integer :: n, status
    call get_environment_variable(name, length=n, status=status)
    is_set = status /= 1             ! an empty variable is set
    allocate(character(len=n) :: val)
    if (n > 0) call get_environment_variable(name, val)
  end subroutine get_variable

  !! Full name of the first match for target in the data path, or ''
  function find_file(target) result(name)
    character(len=*), intent(in)  :: target
    character(len=:), allocatable :: name, paths
    integer :: i, j
    logical :: exists
    paths = lhagrid_data_path()
    i = 1
    do while (i <= len(paths))
      j = index(paths(i:), ':')
      if (j == 0) j = len(paths) - i + 2
      name = paths(i:i+j-2)//'/'//target
      inquire(file=name, exist=exists)
      if (exists) return
      i = i + j
    end do
    name = ''
  end function find_file

  subroutine read_file(name, text, ok)
    character(len=*),              intent(in)  :: name
    character(len=:), allocatable, intent(out) :: text
    logical,                       intent(out) :: ok
    integer :: unit, ios
    integer(int64) :: n
    ok = .false.
    open(newunit=unit, file=name, access='stream', form='unformatted', &
         status='old', action='read', iostat=ios)
    if (ios /= 0) return
    inquire(unit=unit, size=n)
    if (n >= 0) then
      allocate(character(len=n) :: text)
      ios = 0
      if (n > 0) read(unit, iostat=ios) text
      ok = ios == 0
    end if
    close(unit)
  end subroutine read_file

  subroutine check_supported(pdf)
    class(lhagrid_pdf), intent(inout) :: pdf
    character(len=:), allocatable :: v
    v = lhagrid_get_string(pdf, 'Format', '')
    if (v /= 'lhagrid1') then
      call fail(pdf, lhagrid_err_unsupported, 'unsupported grid format "'//v//'"')
      return
    end if
    v = lhagrid_get_string(pdf, 'Interpolator', 'logcubic')
    if (v /= 'logcubic') then
      call fail(pdf, lhagrid_err_unsupported, 'unsupported interpolator "'//v//'"')
      return
    end if
    v = lhagrid_get_string(pdf, 'Extrapolator', 'continuation')
    if (v /= 'continuation') &
         call fail(pdf, lhagrid_err_unsupported, 'unsupported extrapolator "'//v//'"')
  end subroutine check_supported

  !! Read all subgrids; pos is the start of the first separator line
  subroutine read_grids(pdf, text, pos_in)
    class(lhagrid_pdf), intent(inout) :: pdf
    character(len=*),  intent(in)    :: text
    integer,           intent(in)    :: pos_in
    type(lhagrid_block), allocatable :: blocks(:), tmp(:)
    real(dp), allocatable :: x(:), q(:), xf(:,:,:), pids(:)
    integer :: pos, nblocks, ix, iq, k, i0, ib
    logical :: ok

    allocate(blocks(4))
    nblocks = 0
    pos = pos_in
    call skip_line(text, pos)
    do
      call skip_space(text, pos)
      if (pos > len(text)) exit
      call read_real_line(text, pos, x, ok)
      if (ok) call read_real_line(text, pos, q, ok)
      if (ok) call read_real_line(text, pos, pids, ok)
      if (.not. ok) then
        call fail(pdf, lhagrid_err_format, 'malformed subgrid header')
        return
      end if
      if (size(x) < 4 .or. size(q) < 2 .or. size(pids) < 1) then
        call fail(pdf, lhagrid_err_format, 'subgrid needs at least 4 x and 2 Q knots')
        return
      end if
      if (.not. (increasing(x) .and. increasing(q) .and. x(1) > 0 .and. q(1) > 0)) then
        call fail(pdf, lhagrid_err_format, 'knots are not positive and increasing')
        return
      end if
      if (nblocks == 0) then
        pdf%x   = x
        pdf%pid = nint(pids)
      else
        ok = size(x) == size(pdf%x) .and. size(pids) == size(pdf%pid)
        if (ok) ok = all(x == pdf%x) .and. all(nint(pids) == pdf%pid)
        if (.not. ok) then
          call fail(pdf, lhagrid_err_unsupported, 'x knots or flavours differ between subgrids')
          return
        end if
        ! subgrids normally share the Q value at which they meet
        if (blocks(nblocks)%q(size(blocks(nblocks)%q)) > q(1)) then
          call fail(pdf, lhagrid_err_format, 'Q subgrids overlap or are out of order')
          return
        end if
      end if

      allocate(xf(size(pids), size(q), size(x)))
      do ix = 1, size(x)
        do iq = 1, size(q)
          do k = 1, size(pids)
            call read_real(text, pos, xf(k,iq,ix), ok)
            if (.not. ok) then
              call fail(pdf, lhagrid_err_format, 'subgrid is truncated or has a bad number')
              return
            end if
          end do
        end do
      end do
      if (nblocks == size(blocks)) then
        allocate(tmp(2*nblocks))
        tmp(1:nblocks) = blocks
        call move_alloc(tmp, blocks)
      end if
      nblocks = nblocks + 1
      call move_alloc(q,  blocks(nblocks)%q)
      call move_alloc(xf, blocks(nblocks)%xf)

      ! the subgrid must be closed by a separator, i.e. have no excess numbers
      call skip_space(text, pos)
      ok = pos + 2 <= len(text)
      if (ok) ok = text(pos:pos+2) == '---'
      if (.not. ok) then
        call fail(pdf, lhagrid_err_format, 'subgrid is not followed by a --- separator')
        return
      end if
      call skip_line(text, pos)
    end do
    if (nblocks == 0) then
      call fail(pdf, lhagrid_err_format, 'no subgrids in member file')
      return
    end if

    pdf%nx  = size(pdf%x)
    pdf%nfl = size(pdf%pid)
    pdf%nq  = sum([(size(blocks(ib)%q), ib = 1, nblocks)])
    allocate(pdf%q(pdf%nq), pdf%c(pdf%nfl, 4, pdf%nx-1, pdf%nq))
    pdf%logx = log(pdf%x)
    i0 = 0
    do ib = 1, nblocks
      associate (b => blocks(ib))
        pdf%q(i0+1:i0+size(b%q)) = b%q
        do iq = 1, size(b%q)
          call set_x_coefficients(pdf%logx, b%xf(:,iq,:), pdf%c(:,:,:,i0+iq))
        end do
        i0 = i0 + size(b%q)
      end associate
    end do
    pdf%q2    = pdf%q**2
    pdf%logq2 = log(pdf%q2)

    pdf%slot = 0
    do k = 1, pdf%nfl
      if (pdf%pid(k) == 21 .or. pdf%pid(k) == 0) then
        pdf%slot(0) = k
      else if (abs(pdf%pid(k)) <= 6) then
        pdf%slot(pdf%pid(k)) = k
      end if
    end do
  end subroutine read_grids

  !! Cubic Hermite coefficients in ln x for all intervals at one Q, with
  !! derivatives averaged from both neighbouring intervals
  pure subroutine set_x_coefficients(logx, f, c)
    real(dp), intent(in)  :: logx(:), f(:,:)
    real(dp), intent(out) :: c(:,:,:)
    real(dp) :: d(size(f,1), size(logx)), slope(size(f,1), size(logx)-1), h
    integer  :: i, n
    n = size(logx)
    do i = 1, n-1
      slope(:,i) = (f(:,i+1) - f(:,i)) / (logx(i+1) - logx(i))
    end do
    d(:,1) = slope(:,1)
    d(:,n) = slope(:,n-1)
    do i = 2, n-1
      d(:,i) = 0.5_dp * (slope(:,i-1) + slope(:,i))
    end do
    do i = 1, n-1
      h = logx(i+1) - logx(i)
      c(:,1,i) = (d(:,i) + d(:,i+1))*h - 2*(f(:,i+1) - f(:,i))
      c(:,2,i) = 3*(f(:,i+1) - f(:,i)) - (2*d(:,i) + d(:,i+1))*h
      c(:,3,i) = d(:,i)*h
      c(:,4,i) = f(:,i)
    end do
  end subroutine set_x_coefficients

  subroutine setup_alphas(pdf)
    class(lhagrid_pdf), intent(inout) :: pdf
    real(dp), allocatable :: slope(:)
    integer :: i, n
    logical :: ok
    pdf%nas = 0
    ! other alpha_s types are left out: lhagrid_has_alphas is then false
    if (pdf%alphas_type /= 'ipol') return
    associate (qs => pdf%alphas_qs)
      ok = size(qs) == size(pdf%alphas_vals) .and. size(qs) >= 2
      if (ok) ok = all(qs > 0) .and. all(qs(2:) >= qs(:size(qs)-1)) .and. qs(size(qs)) > qs(1)
    end associate
    if (.not. ok) then
      call fail(pdf, lhagrid_err_format, 'bad AlphaS_Qs or AlphaS_Vals')
      return
    end if
    pdf%as_val = pdf%alphas_vals
    n = size(pdf%alphas_qs)
    pdf%as_q2    = pdf%alphas_qs**2
    pdf%as_logq2 = log(pdf%as_q2)
    allocate(slope(n-1), pdf%as_dlo(n-1), pdf%as_dhi(n-1))
    slope = 0
    do i = 1, n-1
      if (pdf%as_q2(i+1) > pdf%as_q2(i)) slope(i) = (pdf%as_val(i+1) - pdf%as_val(i)) / (pdf%as_logq2(i+1) - pdf%as_logq2(i))
    end do
    ! one-sided derivatives at the ends and at thresholds (repeated knots)
    do i = 1, n-1
      pdf%as_dlo(i) = slope(i)
      pdf%as_dhi(i) = slope(i)
      if (i > 1) then
        if (pdf%as_q2(i) > pdf%as_q2(i-1)) pdf%as_dlo(i) = 0.5_dp*(slope(i-1) + slope(i))
      end if
      if (i < n-1) then
        if (pdf%as_q2(i+2) > pdf%as_q2(i+1)) pdf%as_dhi(i) = 0.5_dp*(slope(i) + slope(i+1))
      end if
    end do
    pdf%nas = n
  end subroutine setup_alphas

  !====================================================================
  !                             Evaluation
  !====================================================================

  !! x*f(x,Q^2) for tbar..dbar, g, d..t. Flavours not in the grid are zero.
  !! Outside 0 < x <= (largest x knot), or for Q2 <= 0, the result is NaN.
  pure recursive subroutine lhagrid_eval(pdf, x, q2, res)
    class(lhagrid_pdf), intent(in)  :: pdf
    real(dp),          intent(in)  :: x, q2
    real(dp),          intent(out) :: res(-6:6)
    real(dp) :: f(pdf%nfl)
    integer  :: i
    if (allocated(pdf%c)) then
      call eval_slots(pdf, pdf%c, x, q2, 1, pdf%nfl, f)
    else                               ! a member of a lhagrid_set
      f = ieee_value(1.0_dp, ieee_quiet_nan)
    end if
    do i = -6, 6
      if (pdf%slot(i) > 0) then
        res(i) = f(pdf%slot(i))
      else
        res(i) = 0
      end if
    end do
  end subroutine lhagrid_eval

  !! x*f(x,Q^2) for one PDG id; 0 and 21 both mean the gluon
  pure recursive function lhagrid_eval_pid(pdf, id, x, q2) result(res)
    class(lhagrid_pdf), intent(in) :: pdf
    integer,           intent(in) :: id
    real(dp),          intent(in) :: x, q2
    real(dp) :: res, f(1)
    integer  :: k
    k = find_slot(pdf, id)
    if (k == 0) then
      res = 0
    else
      if (allocated(pdf%c)) then
        call eval_slots(pdf, pdf%c, x, q2, k, k, f)
      else                             ! a member of a lhagrid_set
        f = ieee_value(1.0_dp, ieee_quiet_nan)
      end if
      res = f(1)
    end if
  end function lhagrid_eval_pid

  !! x*f(x,Q^2) of all members, res(1) being member 0, for one PDG id
  pure recursive subroutine lhagrid_set_eval_pid(set, id, x, q2, res)
    class(lhagrid_set), intent(in)  :: set
    integer,            intent(in)  :: id
    real(dp),           intent(in)  :: x, q2
    real(dp),           intent(out) :: res(set%size)
    integer :: k
    k = find_slot(set%grid, id)
    if (k == 0) then
      res = 0
    else
      if (associated(set%c)) then
        call eval_slots(set%grid, set%c, x, q2, (k-1)*set%size + 1, k*set%size, res)
      else if (allocated(set%grid%c)) then
        call eval_slots(set%grid, set%grid%c, x, q2, (k-1)*set%size + 1, k*set%size, res)
      else
        res = ieee_value(1.0_dp, ieee_quiet_nan)
      end if
    end if
  end subroutine lhagrid_set_eval_pid

  !! x*f(x,Q^2) of one member; NaN if the set does not have it
  pure recursive function lhagrid_set_eval_member_pid(set, member, id, x, q2) result(res)
    class(lhagrid_set), intent(in) :: set
    integer,            intent(in) :: member, id
    real(dp),           intent(in) :: x, q2
    real(dp) :: res, f(1)
    integer  :: k
    if (member < 0 .or. member >= set%size) then
      res = ieee_value(1.0_dp, ieee_quiet_nan)
      return
    end if
    k = find_slot(set%grid, id)
    if (k == 0) then
      res = 0
    else
      k = (k-1)*set%size + member + 1
      if (associated(set%c)) then
        call eval_slots(set%grid, set%c, x, q2, k, k, f)
      else if (allocated(set%grid%c)) then
        call eval_slots(set%grid, set%grid%c, x, q2, k, k, f)
      else
        f = ieee_value(1.0_dp, ieee_quiet_nan)
      end if
      res = f(1)
    end if
  end function lhagrid_set_eval_member_pid

  !! An empty cache for a loaded set, which keeps at least the latest npoints
  !! points (default 1024). That should cover the points between two members.
  subroutine lhagrid_cache_init(self, set, npoints)
    class(lhagrid_cache),      intent(inout) :: self
    type(lhagrid_set), target, intent(in)    :: set
    integer, optional,         intent(in)    :: npoints
    integer :: n, m
    n = 1024
    if (present(npoints)) n = min(max(npoints, 1), 2**30)
    self%npoints = 1
    do while (self%npoints < n)
      self%npoints = 2*self%npoints
    end do
    self%set    => set
    self%size   = set%size
    self%end    = 0
    self%as_end = 0
    if (allocated(self%next)) deallocate(self%next, self%as_next, self%points, self%vals, self%as_q2, self%as_val)
    allocate(self%next(0:self%size-1), self%as_next(0:self%size-1), source=0_int64)
    allocate(self%points(0:self%npoints-1), self%vals(0:self%size-1, 0:self%npoints-1))
    allocate(self%as_q2(0:self%npoints-1), self%as_val(0:self%npoints-1))

    self%one_alphas = self%size > 0
    do m = 0, self%size-1
      associate (a => set%members(0), b => set%members(m))
        self%one_alphas = lhagrid_has_alphas(b) .and. a%nas == b%nas
        if (self%one_alphas) self%one_alphas = all(a%as_q2 == b%as_q2) .and. all(a%as_val == b%as_val)
      end associate
      if (.not. self%one_alphas) exit
    end do
  end subroutine lhagrid_cache_init

  !! The same as lhagrid_set_eval_member_pid
  recursive function lhagrid_cache_eval_pid(self, member, id, x, q2) result(res)
    class(lhagrid_cache), intent(inout) :: self
    integer,              intent(in)    :: member, id
    real(dp),             intent(in)    :: x, q2
    real(dp) :: res
    integer(int64) :: n, mask
    integer :: i
    if (member < 0 .or. member >= self%size) then
      res = ieee_value(1.0_dp, ieee_quiet_nan)
      return
    end if
    mask = self%npoints - 1
    do n = max(self%next(member), self%end - self%npoints), self%end - 1
      i = int(iand(n, mask))
      if (self%points(i)%x == x .and. self%points(i)%q2 == q2 .and. self%points(i)%id == id) then
        self%next(member) = n + 1
        res = self%vals(member, i)
        return
      end if
    end do
    ! a new point; a member that is behind the others stays where it is
    if (self%next(member) == self%end) self%next(member) = self%end + 1
    i = int(iand(self%end, mask))
    self%end = self%end + 1
    self%points(i) = lhagrid_point(x, q2, id)
    call lhagrid_set_eval_pid(self%set, id, x, q2, self%vals(:,i))
    res = self%vals(member, i)
  end function lhagrid_cache_eval_pid

  !! alpha_s(Q^2) of one member; NaN if the set does not have it
  recursive function lhagrid_cache_alphas(self, member, q2) result(res)
    class(lhagrid_cache), intent(inout) :: self
    integer,              intent(in)    :: member
    real(dp),             intent(in)    :: q2
    real(dp) :: res
    integer(int64) :: n, mask
    integer :: i
    if (member < 0 .or. member >= self%size) then
      res = ieee_value(1.0_dp, ieee_quiet_nan)
      return
    end if
    if (.not. self%one_alphas) then
      res = lhagrid_alphas(self%set%members(member), q2)
      return
    end if
    mask = self%npoints - 1
    do n = max(self%as_next(member), self%as_end - self%npoints), self%as_end - 1
      i = int(iand(n, mask))
      if (self%as_q2(i) == q2) then
        self%as_next(member) = n + 1
        res = self%as_val(i)
        return
      end if
    end do
    if (self%as_next(member) == self%as_end) self%as_next(member) = self%as_end + 1
    res = lhagrid_alphas(self%set%members(member), q2)
    i = int(iand(self%as_end, mask))
    self%as_end = self%as_end + 1
    self%as_q2(i)  = q2
    self%as_val(i) = res
  end function lhagrid_cache_alphas

  pure recursive integer function find_slot(pdf, id) result(k)
    class(lhagrid_pdf), intent(in) :: pdf
    integer,           intent(in) :: id
    if (id == 21) then
      k = pdf%slot(0)
    else if (abs(id) <= 6) then
      k = pdf%slot(id)
    else
      do k = 1, pdf%nfl
        if (pdf%pid(k) == id) return
      end do
      k = 0
    end if
  end function find_slot

  pure recursive logical function lhagrid_has_flavour(pdf, id)
    class(lhagrid_pdf), intent(in) :: pdf
    integer,           intent(in) :: id
    lhagrid_has_flavour = find_slot(pdf, id) > 0
  end function lhagrid_has_flavour

  pure recursive subroutine eval_slots(pdf, c, x, q2, k1, k2, res)
    class(lhagrid_pdf), intent(in)  :: pdf
    real(dp), contiguous, intent(in) :: c(:,:,:,:)     ! coefficients, see lhagrid_pdf
    real(dp),          intent(in)  :: x, q2
    integer,           intent(in)  :: k1, k2
    real(dp),          intent(out) :: res(k1:k2)
    logical :: ok
    ok = x > 0 .and. x <= pdf%x(pdf%nx) .and. q2 > 0 .and. q2 <= huge(q2)
    if (.not. ok) then
      res = ieee_value(1.0_dp, ieee_quiet_nan)
      return
    end if
    if (x >= pdf%x(1) .and. q2 >= pdf%q2(1) .and. q2 <= pdf%q2(pdf%nq)) then
      call interpolate(pdf, c, x, q2, k1, k2, res)
    else
      call continuation(pdf, c, x, q2, k1, k2, res)
    end if
    if (pdf%force_positive == 1) then
      res = max(res, 0.0_dp)
    else if (pdf%force_positive == 2) then
      res = max(res, 1e-10_dp)
    end if
  end subroutine eval_slots

  !! index i such that a(i) <= v < a(i+1), limited to 1..size(a)-1; at a
  !! repeated knot this is the interval above it
  pure recursive integer function locate(a, v) result(lo)
    real(dp), intent(in) :: a(:), v
    integer :: hi, mid
    lo = 1
    hi = size(a)
    do while (hi - lo > 1)
      mid = (lo + hi)/2
      if (a(mid) <= v) then
        lo = mid
      else
        hi = mid
      end if
    end do
  end function locate

  !! Interpolation inside the grid
  pure recursive subroutine interpolate(pdf, c, x, q2, k1, k2, res)
    class(lhagrid_pdf), intent(in)  :: pdf
    real(dp), contiguous, intent(in) :: c(:,:,:,:)     ! coefficients, see lhagrid_pdf
    real(dp),          intent(in)  :: x, q2
    integer,           intent(in)  :: k1, k2
    real(dp),          intent(out) :: res(k1:k2)
    integer  :: ix, iq, j, k
    real(dp) :: t, u, h, r, w(-1:2), h00, h10, h01, h11
    logical  :: at_lower, at_upper

    ix = locate(pdf%x, x)
    iq = locate(pdf%q2, q2)
    t  = (log(x)  - pdf%logx(ix))  / (pdf%logx(ix+1)  - pdf%logx(ix))
    h  = pdf%logq2(iq+1) - pdf%logq2(iq)
    u  = (log(q2) - pdf%logq2(iq)) / h

    ! derivatives in Q must not reach across the edge of a subgrid
    at_lower = iq == 1
    if (.not. at_lower) at_lower = pdf%q2(iq-1) == pdf%q2(iq)
    at_upper = iq+1 == pdf%nq
    if (.not. at_upper) at_upper = pdf%q2(iq+2) == pdf%q2(iq+1)

    ! the result is linear in the values at the Q knots iq-1..iq+2, so work
    ! out their weights w once for all flavours
    w = 0
    if (at_lower .and. at_upper) then
      w(0) = 1 - u
      w(1) = u
    else
      h00 = (2*u - 3)*u*u + 1
      h10 = ((u - 2)*u + 1)*u
      h01 = (3 - 2*u)*u*u
      h11 = (u - 1)*u*u
      w(0) = h00
      w(1) = h01
      if (at_lower) then                ! lower derivative: one-sided ...
        w(0) = w(0) - h10
        w(1) = w(1) + h10
      else                              ! ... or the average of both sides
        r = h / (pdf%logq2(iq) - pdf%logq2(iq-1))
        w(-1) = -0.5_dp*h10*r
        w(0)  = w(0) + 0.5_dp*h10*(r - 1)
        w(1)  = w(1) + 0.5_dp*h10
      end if
      if (at_upper) then                ! same for the upper derivative
        w(0) = w(0) - h11
        w(1) = w(1) + h11
      else
        r = h / (pdf%logq2(iq+2) - pdf%logq2(iq+1))
        w(0) = w(0) - 0.5_dp*h11
        w(1) = w(1) + 0.5_dp*h11*(1 - r)
        w(2) = 0.5_dp*h11*r
      end if
    end if

    res = 0
    do j = merge(0, -1, at_lower), merge(1, 2, at_upper)
      do k = k1, k2
        res(k) = res(k) + w(j) * &
             (((c(k,1,ix,iq+j)*t + c(k,2,ix,iq+j))*t + c(k,3,ix,iq+j))*t + c(k,4,ix,iq+j))
      end do
    end do
  end subroutine interpolate

  !! cubic through (0,vl) and (1,vh) with derivatives dl and dh
  pure recursive real(dp) function hermite(t, vl, dl, vh, dh)
    real(dp), intent(in) :: t, vl, dl, vh, dh
    real(dp) :: t2, t3
    t2 = t*t
    t3 = t2*t
    hermite = (2*t3 - 3*t2 + 1)*vl + (t3 - 2*t2 + t)*dl + (3*t2 - 2*t3)*vh + (t3 - t2)*dh
  end function hermite

  !! LHAPDF's "continuation": straight lines in ln x and ln Q^2 (for ln f
  !! where f is large enough), and an anomalous dimension below the lowest Q
  pure recursive subroutine continuation(pdf, c, x, q2, k1, k2, res)
    class(lhagrid_pdf), intent(in)  :: pdf
    real(dp), contiguous, intent(in) :: c(:,:,:,:)     ! coefficients, see lhagrid_pdf
    real(dp),          intent(in)  :: x, q2
    integer,           intent(in)  :: k1, k2
    real(dp),          intent(out) :: res(k1:k2)
    real(dp), dimension(k1:k2) :: f0, f1
    real(dp) :: q2min, q2max, anom, r
    integer  :: k, n
    n     = pdf%nq
    q2min = pdf%q2(1)
    q2max = pdf%q2(n)
    if (q2 > q2max) then
      ! first in Q, then in x if needed; the order matters
      if (x >= pdf%x(1)) then
        call above_q2max(x, res)
      else
        call above_q2max(pdf%x(1), f0)
        call above_q2max(pdf%x(2), f1)
        do k = k1, k2
          res(k) = extrapolate_line(log(x), pdf%logx(1), pdf%logx(2), f0(k), f1(k))
        end do
      end if
    else if (q2 < q2min) then
      call at_q2(q2min, f0)
      call at_q2(1.01_dp*q2min, f1)
      r = q2/q2min
      do k = k1, k2
        anom = 1
        if (abs(f0(k)) >= 1e-5_dp) anom = max(-2.5_dp, (f1(k) - f0(k))/f0(k)/0.01_dp)
        res(k) = f0(k) * r**(anom*r + 1 - r)
      end do
    else
      call at_q2(q2, res)
    end if
  contains
    !! value at the requested Q^2 and an x inside the grid
    pure recursive subroutine above_q2max(xx, f)
      real(dp), intent(in)  :: xx
      real(dp), intent(out) :: f(k1:k2)
      real(dp) :: g0(k1:k2), g1(k1:k2)
      integer  :: kk
      call interpolate(pdf, c, xx, q2max, k1, k2, g0)
      call interpolate(pdf, c, xx, pdf%q2(n-1), k1, k2, g1)
      do kk = k1, k2
        f(kk) = extrapolate_line(log(q2), pdf%logq2(n), pdf%logq2(n-1), g0(kk), g1(kk))
      end do
    end subroutine above_q2max

    !! value at the requested x and a Q^2 inside the grid
    pure recursive subroutine at_q2(qq, f)
      real(dp), intent(in)  :: qq
      real(dp), intent(out) :: f(k1:k2)
      real(dp) :: g0(k1:k2), g1(k1:k2)
      integer  :: kk
      if (x >= pdf%x(1)) then
        call interpolate(pdf, c, x, qq, k1, k2, f)
      else
        call interpolate(pdf, c, pdf%x(1), qq, k1, k2, g0)
        call interpolate(pdf, c, pdf%x(2), qq, k1, k2, g1)
        do kk = k1, k2
          f(kk) = extrapolate_line(log(x), pdf%logx(1), pdf%logx(2), g0(kk), g1(kk))
        end do
      end if
    end subroutine at_q2
  end subroutine continuation

  pure recursive real(dp) function extrapolate_line(t, t0, t1, f0, f1) result(f)
    real(dp), intent(in) :: t, t0, t1, f0, f1
    real(dp) :: r
    r = (t - t0)/(t1 - t0)
    if (f0 > 1e-3_dp .and. f1 > 1e-3_dp) then
      f = exp(log(f0) + r*(log(f1) - log(f0)))
    else
      f = f0 + r*(f1 - f0)
    end if
  end function extrapolate_line

  pure recursive logical function lhagrid_has_alphas(pdf)
    class(lhagrid_pdf), intent(in) :: pdf
    lhagrid_has_alphas = pdf%nas > 0
  end function lhagrid_has_alphas

  !! alpha_s(Q^2) from the set's table; NaN if it has none or if Q2 <= 0
  pure recursive function lhagrid_alphas(pdf, q2) result(as)
    class(lhagrid_pdf), intent(in) :: pdf
    real(dp),          intent(in) :: q2
    real(dp) :: as, h
    integer  :: i
    if (pdf%nas == 0 .or. .not. q2 > 0) then
      as = ieee_value(1.0_dp, ieee_quiet_nan)
    else if (q2 < pdf%as_q2(1)) then
      ! power law through the first two distinct knots
      i = 2
      do while (pdf%as_q2(i) == pdf%as_q2(1))
        i = i + 1
      end do
      as = pdf%as_val(1) * (q2/pdf%as_q2(1))**( log(pdf%as_val(i)/pdf%as_val(1)) / log(pdf%as_q2(i)/pdf%as_q2(1)) )
    else if (q2 >= pdf%as_q2(pdf%nas)) then
      as = pdf%as_val(pdf%nas)
    else
      i  = locate(pdf%as_q2, q2)
      h  = pdf%as_logq2(i+1) - pdf%as_logq2(i)
      as = hermite((log(q2) - pdf%as_logq2(i))/h, &
           &       pdf%as_val(i), pdf%as_dlo(i)*h, pdf%as_val(i+1), pdf%as_dhi(i)*h)
    end if
  end function lhagrid_alphas

  !====================================================================
  !                              Metadata
  !====================================================================

  !! The value as text, without enclosing quotes, or the default
  function lhagrid_get_string(info, key, default, found) result(val)
    class(lhagrid_info), intent(in) :: info
    character(len=*),  intent(in) :: key, default
    logical, optional, intent(out) :: found
    character(len=:), allocatable :: val
    integer :: im, i
    if (present(found)) found = .true.
    do im = 1, 3
      do i = 1, info%meta(im)%n
        if (info%meta(im)%entries(i)%key == key) then
          val = info%meta(im)%entries(i)%val
          return
        end if
      end do
    end do
    val = default
    if (present(found)) found = .false.
  end function lhagrid_get_string

  function lhagrid_get_real(info, key, default, found) result(val)
    class(lhagrid_info), intent(in) :: info
    character(len=*),  intent(in) :: key
    real(dp),          intent(in) :: default
    logical, optional, intent(out) :: found
    real(dp) :: val
    character(len=:), allocatable :: s
    integer :: pos
    logical :: ok
    s = lhagrid_get_string(info, key, '', ok)
    pos = 1
    if (ok) call read_real(s, pos, val, ok)
    if (ok) ok = pos > len(s)
    if (.not. ok) val = default
    if (present(found)) found = ok
  end function lhagrid_get_real

  function lhagrid_get_int(info, key, default, found) result(val)
    class(lhagrid_info), intent(in) :: info
    character(len=*),  intent(in) :: key
    integer,           intent(in) :: default
    logical, optional, intent(out) :: found
    integer :: val
    val = nint(lhagrid_get_real(info, key, real(default,dp), found))
  end function lhagrid_get_int

  !! A list such as [1.0, 2.0, 3.0]
  subroutine lhagrid_get_reals(info, key, vals, found)
    class(lhagrid_info),     intent(in)  :: info
    character(len=*),      intent(in)  :: key
    real(dp), allocatable, intent(out) :: vals(:)
    logical,               intent(out) :: found
    character(len=:), allocatable :: s
    integer :: i, pos
    s = lhagrid_get_string(info, key, '', found)
    if (.not. found) return
    do i = 1, len(s)
      if (s(i:i) == '[' .or. s(i:i) == ']' .or. s(i:i) == ',') s(i:i) = ' '
    end do
    pos = 1
    call read_real_line(s, pos, vals, found)
  end subroutine lhagrid_get_reals

  !! Quark mass for |id| = 1..6, or -1 if it is not given
  pure real(dp) function lhagrid_quark_mass(info, id) result(m)
    class(lhagrid_info), intent(in) :: info
    integer,             intent(in) :: id
    m = -1
    if (abs(id) >= 1 .and. abs(id) <= 6) m = info%quark_mass(abs(id))
  end function lhagrid_quark_mass

  !! The subset of YAML used by LHAPDF: "key: value" lines, whose values may
  !! continue over several lines as [lists], quoted strings or indented text
  subroutine parse_metadata(text, meta)
    character(len=*),   intent(in)  :: text
    type(lhagrid_meta), intent(out) :: meta
    type(lhagrid_entry), allocatable :: tmp(:)
    character(len=:), allocatable :: line
    integer :: pos, e, colon, i
    logical :: open_value
    allocate(meta%entries(64))
    pos = 1
    open_value = .false.
    do while (pos <= len(text))
      e = index(text(pos:), nl)
      if (e == 0) e = len(text) - pos + 2
      line = clean(text(pos:pos+e-2))
      pos = pos + e
      if (len_trim(line) == 0) cycle
      if (.not. open_value) then
        if (line(1:1) == '#') cycle
        if (len(line) >= 3) then
          if (line(1:3) == '---' .or. line(1:3) == '...') cycle
        end if
        colon = key_end(line)
        if (line(1:1) /= ' ' .and. colon > 1) then
          if (meta%n == size(meta%entries)) then
            allocate(tmp(2*meta%n))
            tmp(1:meta%n) = meta%entries
            call move_alloc(tmp, meta%entries)
          end if
          meta%n = meta%n + 1
          meta%entries(meta%n)%key = trim(line(1:colon-1))
          meta%entries(meta%n)%val = trim(adjustl(line(colon+1:)))
          open_value = unfinished(meta%entries(meta%n)%val)
          cycle
        end if
      end if
      if (meta%n == 0) cycle
      associate (v => meta%entries(meta%n))
        v%val = v%val//' '//trim(adjustl(line))
        open_value = unfinished(v%val)
      end associate
    end do
    do i = 1, meta%n
      call tidy(meta%entries(i)%val)
    end do
  contains
    function clean(s) result(r)
      character(len=*), intent(in) :: s
      character(len=len(s)) :: r
      integer :: j
      r = s
      do j = 1, len(s)
        if (r(j:j) == tab .or. r(j:j) == cr) r(j:j) = ' '
      end do
    end function clean

    !! position of the colon that ends a key: followed by a space or nothing
    pure integer function key_end(s) result(j)
      character(len=*), intent(in) :: s
      do j = 1, len(s)
        if (s(j:j) /= ':') cycle
        if (j == len(s)) return
        if (s(j+1:j+1) == ' ') return
      end do
      j = 0
    end function key_end

    pure logical function unfinished(s)
      character(len=*), intent(in) :: s
      integer :: n
      n = len_trim(s)
      unfinished = .false.
      if (n == 0) return
      select case (s(1:1))
      case ('[')
        unfinished = index(s, ']') == 0
      case ('"', "'")
        unfinished = n == 1
        if (n > 1) unfinished = index(s(2:), s(1:1)) == 0
      end select
    end function unfinished

    subroutine tidy(s)
      character(len=:), allocatable, intent(inout) :: s
      integer :: j
      s = trim(s)
      if (len(s) == 0) return
      select case (s(1:1))
      case ('"', "'")
        j = index(s(2:), s(1:1), back=.true.)
        if (j > 0) s = s(2:j)
      case ('>', '|')            ! block text: drop the indicator
        j = index(s, ' ')
        if (j > 0) s = trim(adjustl(s(j:)))
      case default
        j = index(s, ' #')       ! trailing comment
        if (j > 0) s = trim(s(1:j-1))
      end select
    end subroutine tidy
  end subroutine parse_metadata

  !====================================================================
  !                           Text utilities
  !====================================================================

  pure function lower(s) result(r)
    character(len=*), intent(in) :: s
    character(len=len(s)) :: r
    integer :: i
    r = s
    do i = 1, len(s)
      if (s(i:i) >= 'A' .and. s(i:i) <= 'Z') r(i:i) = achar(iachar(s(i:i)) + 32)
    end do
  end function lower

  pure logical function is_space(ch)
    character, intent(in) :: ch
    is_space = ch == ' ' .or. ch == nl .or. ch == tab .or. ch == cr
  end function is_space

  pure logical function increasing(a)
    real(dp), intent(in) :: a(:)
    increasing = all(a(2:) > a(:size(a)-1))
  end function increasing

  pure subroutine skip_space(text, pos)
    character(len=*), intent(in)    :: text
    integer,          intent(inout) :: pos
    do while (pos <= len(text))
      if (.not. is_space(text(pos:pos))) return
      pos = pos + 1
    end do
  end subroutine skip_space

  !! move to the first character of the next line
  pure subroutine skip_line(text, pos)
    character(len=*), intent(in)    :: text
    integer,          intent(inout) :: pos
    do while (pos <= len(text))
      pos = pos + 1
      if (text(pos-1:pos-1) == nl) return
    end do
  end subroutine skip_line

  !! start of the first line at or after pos that begins with ---, or 0
  pure integer function next_separator(text, start) result(pos)
    character(len=*), intent(in) :: text
    integer,          intent(in) :: start
    pos = start
    do while (pos + 2 <= len(text))
      if (text(pos:pos+2) == '---') return
      call skip_line(text, pos)
    end do
    pos = 0
  end function next_separator

  !! All numbers up to the end of the line; pos moves to the next line
  subroutine read_real_line(text, pos, vals, ok)
    character(len=*),      intent(in)    :: text
    integer,               intent(inout) :: pos
    real(dp), allocatable, intent(out)   :: vals(:)
    logical,               intent(out)   :: ok
    integer :: e, i, n
    logical :: in_token, sp
    e = pos
    call skip_line(text, e)       ! the line is text(pos:e-1)
    n = 0
    in_token = .false.
    do i = pos, e-1
      sp = is_space(text(i:i))
      if (.not. sp .and. .not. in_token) n = n + 1
      in_token = .not. sp
    end do
    allocate(vals(n))
    ok = n > 0
    do i = 1, n
      call read_real(text(:e-1), pos, vals(i), ok)
      if (.not. ok) return
    end do
    pos = e
  end subroutine read_real_line

  !! Read the next blank-separated number, leaving pos just after it.
  !! Correctly rounded: the fast path is used only where one operation on
  !! exactly representable numbers gives the result.
  pure subroutine read_real(text, pos, val, ok)
    character(len=*), intent(in)    :: text
    integer,          intent(inout) :: pos
    real(dp),         intent(out)   :: val
    logical,          intent(out)   :: ok
    integer, parameter :: maxpow = 22
    integer :: k
    real(dp), parameter :: p10(0:maxpow) = [( 10.0_dp**k, k = 0, maxpow )]
    integer(int64) :: mant
    integer :: first, i, ndig, ex, ex2, d, ios
    logical :: neg, neg_ex, point, simple
    character :: ch

    val = 0
    call skip_space(text, pos)
    first = pos
    do while (pos <= len(text))
      if (is_space(text(pos:pos))) exit
      pos = pos + 1
    end do
    ok = pos > first
    if (.not. ok) return

    i = first
    neg = text(i:i) == '-'
    if (neg .or. text(i:i) == '+') i = i + 1
    mant = 0; ndig = 0; ex = 0; ex2 = 0
    point = .false.; neg_ex = .false.; simple = .false.
    do while (i < pos)
      ch = text(i:i)
      d = iachar(ch) - iachar('0')
      if (d >= 0 .and. d <= 9) then
        simple = .true.
        if (mant > 0 .or. d > 0) ndig = ndig + 1
        if (ndig > 15) exit
        mant = 10*mant + d
        if (point) ex = ex - 1
      else if (ch == '.' .and. .not. point) then
        point = .true.
      else
        exit
      end if
      i = i + 1
    end do
    if (simple .and. ndig <= 15 .and. i < pos) then
      simple = index('eEdD', text(i:i)) > 0 .and. i + 1 < pos
      if (simple) then
        i = i + 1
        neg_ex = text(i:i) == '-'
        if (neg_ex .or. text(i:i) == '+') i = i + 1
        simple = i < pos .and. pos - i <= 4
        do while (simple .and. i < pos)
          d = iachar(text(i:i)) - iachar('0')
          simple = d >= 0 .and. d <= 9
          ex2 = 10*ex2 + d
          i = i + 1
        end do
        if (neg_ex) ex2 = -ex2
        ex = ex + ex2
      end if
    end if
    if (simple .and. ndig <= 15 .and. (abs(ex) <= maxpow .or. mant == 0)) then
      if (mant == 0) then
        val = 0
      else if (ex >= 0) then
        val = real(mant, dp) * p10(ex)
      else
        val = real(mant, dp) / p10(-ex)
      end if
      if (neg) val = -val
      return
    end if

    ! anything else: let the run-time library decide, but accept only
    ! characters of a number ("/", "," or "*" are special in list input)
    ok = verify(text(first:pos-1), '0123456789+-.eEdD') == 0
    if (.not. ok) return
    read(text(first:pos-1), *, iostat=ios) val
    ok = ios == 0
  end subroutine read_real

end module hoppet_lhagrid
