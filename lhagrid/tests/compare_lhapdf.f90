!! Compare the grid reader with LHAPDF, through LHAPDF's Fortran interface.
!!   compare_lhapdf [-a] [SET...]     default: all installed sets
!! Tests members 0, 1 and the last one; -a tests all members.
!! Exit code 77 means that no set was found, which ctest reports as skipped.
module compare_routines
  use, intrinsic :: iso_c_binding, only: c_char, c_int, c_null_char
  use hoppet_lhagrid
  implicit none
  integer,  parameter :: dp = kind(1.0d0)
  ! Differences are judged relative to the largest flavour at the same point,
  ! because where one flavour cancels to nearly zero, rounding is relative to
  ! the terms. The scale has a floor since all flavours vanish towards x=1.
  real(dp), parameter :: min_scale = 1e-4_dp
  real(dp), parameter :: tol(3) = [1e-11_dp, 1e-9_dp, 1e-12_dp]   ! inside, outside, alpha_s
  character(len=*), parameter :: names(3) = [character(len=7) :: 'inside', 'outside', 'alpha_s']
  integer :: ntested = 0, nfailed = 0
  logical :: all_members = .false.
  external :: initpdfm, lhapdf_initpdfset_byname, numberpdfm, getqmassm, getorderasm, getnfm
  external :: getxminm, getxmaxm, getq2minm, getq2maxm, lhapdf_getdatapath
  external :: lhapdf_xfxq2_stdpartons, lhapdf_xfxq2, lhapdf_alphasq2

  interface
    integer(c_int) function setenv(name, val, overwrite) bind(c)
      import
      character(kind=c_char), intent(in) :: name(*), val(*)
      integer(c_int), value :: overwrite
    end function setenv
    integer(c_int) function unsetenv(name) bind(c)
      import
      character(kind=c_char), intent(in) :: name(*)
    end function unsetenv
  end interface

contains

  !! The search path for various settings of LHAPDF's environment variables.
  !! Only the default directories may differ: LHAPDF's depend on its installation.
  subroutine compare_data_path()
    character(len=*), parameter :: unset = '-'
    character(len=8), parameter :: tests(2,12) = reshape([character(len=8) :: &
         unset, unset,   '/a', unset,    '/a:/b', '/c',   unset, '/c:/d',  '', '/c',      ':/a::/b', unset, &
         '/a:', unset,   '/a::', '/c',   unset, '/c::',   '::', unset,     ':', '/c',     '/', unset], [2, 12])
    character(len=:), allocatable :: old1, old2, def, ldef, mine
    character(len=4096) :: theirs
    integer :: i
    old1 = env('LHAPDF_DATA_PATH')
    old2 = env('LHAPATH')
    do i = 1, size(tests, 2)
      call set('LHAPDF_DATA_PATH', trim(tests(1,i)))
      call set('LHAPATH', trim(tests(2,i)))
      call lhapdf_getdatapath(theirs)
      mine = lhagrid_data_path()
      if (i == 1) then
        def  = mine
        ldef = trim(theirs)
        cycle
      end if
      ! replace LHAPDF's default directory by ours before comparing
      if (len_trim(theirs) >= len(ldef)) then
        if (theirs(len_trim(theirs)-len(ldef)+1:) == ldef) theirs(len_trim(theirs)-len(ldef)+1:) = def
      end if
      if (mine == trim(theirs)) cycle
      print '(8a)', 'data path for LHAPDF_DATA_PATH=', trim(tests(1,i)), ' LHAPATH=', trim(tests(2,i)), &
           ' is ', mine, ', LHAPDF ', trim(theirs)
      nfailed = nfailed + 1
    end do
    call set('LHAPDF_DATA_PATH', old1)
    call set('LHAPATH', old2)
  contains
    function env(name) result(val)
      character(len=*), intent(in)  :: name
      character(len=:), allocatable :: val
      integer :: n, status
      call get_environment_variable(name, length=n, status=status)
      allocate(character(len=n) :: val)
      if (n > 0) call get_environment_variable(name, val)
      if (status == 1) val = unset
    end function env
    subroutine set(name, val)
      character(len=*), intent(in) :: name, val
      integer(c_int) :: err
      if (val == unset) then
        err = unsetenv(name//c_null_char)
      else
        err = setenv(name//c_null_char, val//c_null_char, 1_c_int)
      end if
      if (err /= 0) error stop 'cannot change the environment'
    end subroutine set
  end subroutine compare_data_path

  subroutine compare_set(name)
    character(len=*), intent(in) :: name
    type(lhagrid_pdf) :: pdf
    real(dp) :: worst(3), at(5,3), m
    integer  :: member, nmem, ndone, id, k
    logical  :: ok

    call lhagrid_load(pdf, name, 0)
    if (pdf%status == lhagrid_err_notfound) then
      print '(2a)', name, ': not installed'
      return
    end if
    ntested = ntested + 1
    ok = pdf%status == 0
    if (.not. ok) print '(2a)', '  ', pdf%message
    worst = 0
    ndone = 0
    if (ok) then
      call lhapdf_initpdfset_byname(1, name)
      call numberpdfm(1, nmem)
      if (nmem + 1 /= pdf%num_members) call complain('num_members')
      do member = 0, nmem
        if (.not. all_members .and. member > 1 .and. member < nmem) cycle
        call lhagrid_load(pdf, name, member)
        if (pdf%status == lhagrid_err_notfound) cycle           ! incomplete installation
        if (pdf%status /= 0) then
          call complain(pdf%message)
          exit
        end if
        ndone = ndone + 1
        call compare_member(pdf, member, worst, at)
        call compare_info()
      end do
    end if
    if (ok) call compare_whole_set()
    write(*, '(a,t33,i8,3es11.1)', advance='no') name, ndone, worst
    do k = 1, 3
      if (worst(k) <= tol(k)) cycle          ! also false for NaN
      ok = .false.
      write(*, '(/,3a,i0,a,es12.5,a,es16.9,a,es24.16,a,es24.16)', advance='no') '  ', trim(names(k)), ': id=', nint(at(1,k)), &
           ' x=', at(2,k), ' Q=', at(3,k), ':', at(4,k), ', LHAPDF', at(5,k)
    end do
    print '(a)', merge('  ok    ', '  FAILED', ok)
    if (.not. ok) nfailed = nfailed + 1
  contains
    !! the same set as lhagrid_set, against its single members
    subroutine compare_whole_set()
      type(lhagrid_set) :: set
      type(lhagrid_pdf) :: one
      real(dp), allocatable :: res(:)
      real(dp) :: x, q2, f, d
      integer  :: i, j, k, step
      call set%load(name)
      if (set%status == lhagrid_err_notfound) return              ! incomplete installation
      if (set%status /= 0) then
        call complain(set%message)
        return
      end if
      allocate(res(0:set%size-1))
      step = merge(1, max(1, set%size - 1), all_members)
      d = 0
      do j = 0, set%size - 1, step
        call one%load(name, j)
        do i = 1, 400
          x  = 10.0_dp**(-10*modulo(i*0.618033988749895_dp, 1.0_dp))
          q2 = 10.0_dp**(-1 + 11*modulo(i*0.754877666246693_dp, 1.0_dp))
          k  = one%pid(1 + mod(i, one%nfl))
          f  = one%eval_pid(k, x, q2)
          call set%eval_pid(k, x, q2, res)
          d  = max(d, abs(res(j) - f)/max(1.0_dp, abs(f)), abs(set%eval_member_pid(j, k, x, q2) - f)/max(1.0_dp, abs(f)))
        end do
      end do
      if (.not. d < 1e-12_dp) call complain('the set does not agree with its members')
    end subroutine compare_whole_set

    !! what LHAPDF's Fortran interface tells about a member
    subroutine compare_info()
      type(lhagrid_info) :: info
      integer :: i
      call info%load(name, member)
      if (info%status /= 0) call complain('status of the information')
      if (info%description /= pdf%description .or. info%num_members /= pdf%num_members .or. &
           info%member /= member .or. any(info%quark_mass /= pdf%quark_mass)) call complain('information without grid')
      do id = 1, 6
        call getqmassm(1, id, m)
        call real_info(info%quark_mass(id), m, 'quark_mass')
      end do
      call getxminm(1, member, m)
      call real_info(info%xmin, m, 'xmin')
      call getxmaxm(1, member, m)
      call real_info(info%xmax, m, 'xmax')
      call getq2minm(1, member, m)
      call real_info(info%qmin**2, m, 'qmin')
      call getq2maxm(1, member, m)
      call real_info(info%qmax**2, m, 'qmax')
      call getorderasm(1, i)
      if (i /= info%alphas_order) call complain('alphas_order')
      call getnfm(1, i)
      if (i /= info%num_flavours) call complain('num_flavours')
    end subroutine compare_info
    subroutine real_info(a, b, what)
      real(dp),         intent(in) :: a, b
      character(len=*), intent(in) :: what
      if (.not. abs(a - b) <= 1e-14_dp*abs(b)) call complain(what)
    end subroutine real_info
    subroutine complain(what)
      character(len=*), intent(in) :: what
      print '(5a)', '  ', name, ': ', what, ' is wrong'
      ok = .false.
    end subroutine complain
  end subroutine compare_set

  subroutine compare_member(pdf, member, worst, at)
    type(lhagrid_pdf), intent(in)    :: pdf
    integer,           intent(in)    :: member
    real(dp),          intent(inout) :: worst(3), at(5,3)
    real(dp) :: x0, x1, q0, q1, a, b
    integer  :: i, j, n
    ! LHAPDF 6.5.6: lhapdf_xfxq2_stdpartons ignores its member argument and uses
    ! the active member
    call initpdfm(1, member)
    x0 = pdf%x(1);  x1 = pdf%x(pdf%nx)
    q0 = pdf%q(1);  q1 = pdf%q(pdf%nq)
    n = merge(2000, 20000, all_members)
    do i = 1, n
      call point(logran(x0, x1), logran(q0, q1))
    end do
    do i = 1, n/10                              ! large x
      call point(x1*(1 - 0.5_dp*uniform()), logran(q0, q1))
    end do
    do i = 1, pdf%nq                            ! at and next to Q knots and thresholds
      do j = 1, 5
        call point(logran(x0, x1), pdf%q(i)*(1 - 1e-9_dp))
        call point(logran(x0, x1), pdf%q(i))
        call point(logran(x0, x1), pdf%q(i)*(1 + 1e-9_dp))
      end do
    end do
    do i = 1, pdf%nx                            ! x knots
      call point(pdf%x(i), logran(q0, q1))
    end do
    do i = 1, n/5                               ! mostly outside, on all sides
      call point(logran(1e-3_dp*x0, x1), logran(q0/5, q1*10))
    end do
    if (lhagrid_has_alphas(pdf)) then
      do i = 1, n/2
        a = logran(q0/3, q1*3)
        call lhapdf_alphasq2(1, member, a**2, b)
        call record(3, 0, 0.0_dp, a, lhagrid_alphas(pdf, a**2), b, abs(b))
      end do
    end if
  contains
    subroutine point(x, q)
      real(dp), intent(in) :: x, q
      real(dp) :: f(-6:6), ref(-6:6), v, vref, scale, q2
      integer  :: region, k
      q2 = q**2
      region = merge(1, 2, x >= pdf%x(1) .and. q2 >= pdf%q2(1) .and. q2 <= pdf%q2(pdf%nq))
      call lhagrid_eval(pdf, x, q2, f)
      call lhapdf_xfxq2_stdpartons(1, member, x, q2, ref)
      scale = max(min_scale, maxval(abs(ref)))
      do k = -6, 6
        call record(region, k, x, q, f(k), ref(k), scale)
      end do
      do k = 1, pdf%nfl
        v = lhagrid_eval_pid(pdf, pdf%pid(k), x, q2)
        if (abs(pdf%pid(k)) <= 6) then
          vref = ref(pdf%pid(k))
        else if (pdf%pid(k) == 21) then
          vref = ref(0)
        else                                    ! photons, leptons
          call lhapdf_xfxq2(1, member, pdf%pid(k), x, q2, vref)
        end if
        call record(region, pdf%pid(k), x, q, v, vref, max(scale, abs(vref)))
      end do
    end subroutine point

    subroutine record(region, id, x, q, a, b, scale)
      integer,  intent(in) :: region, id
      real(dp), intent(in) :: x, q, a, b, scale
      real(dp) :: d
      d = abs(a - b)/scale
      if (d <= worst(region)) return
      worst(region) = d
      at(:,region) = [real(id,dp), x, q, a, b]
    end subroutine record
  end subroutine compare_member

  real(dp) function uniform()
    call random_number(uniform)
  end function uniform

  real(dp) function logran(a, b)
    real(dp), intent(in) :: a, b
    logran = a*(b/a)**uniform()
  end function logran
end module compare_routines

program compare_lhapdf
  use compare_routines
  implicit none
  character(len=200000) :: list
  character(len=200)    :: arg
  integer :: i, j, seed_size

  external :: setlhaparm, lhapdf_getpdfsetlist

  call setlhaparm('SILENT')
  call random_seed(size=seed_size)
  call random_seed(put=[(20261224 + 7*i, i = 1, seed_size)])
  call compare_data_path()
  list = ''
  do i = 1, command_argument_count()
    call get_command_argument(i, arg)
    if (arg == '-a') then
      all_members = .true.
    else
      list = trim(list)//' '//arg
    end if
  end do
  if (len_trim(list) == 0) call lhapdf_getpdfsetlist(list)

  print '(a,t33,a8,3a11)', 'largest difference to LHAPDF', 'members', names
  list = adjustl(list)
  do while (len_trim(list) > 0)
    j = index(list, ' ')
    call compare_set(list(:j-1))
    list = adjustl(list(j:))
  end do
  if (ntested == 0) stop 77
  if (nfailed > 0)  error stop 1
end program compare_lhapdf
