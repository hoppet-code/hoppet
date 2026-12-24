!! Tests of the grid reader that need neither LHAPDF nor any installed set:
!! they write small synthetic sets below ./lhagrid_test_sets and check what is
!! read back. The sets Syn and Pair are left there for test_lhagrid_c.
program test_lhagrid
  use, intrinsic :: iso_c_binding, only: c_char, c_int, c_null_char
  use, intrinsic :: ieee_arithmetic
  use hoppet_lhagrid
  implicit none
  integer, parameter :: dp = kind(1.0d0)
  character, parameter :: nl = char(10), cr = char(13)
  character(len=*), parameter :: root = 'lhagrid_test_sets'
  real(dp), parameter :: xs(6) = [1e-4_dp, 1e-3_dp, 1e-2_dp, 0.1_dp, 0.4_dp, 1.0_dp]
  real(dp), parameter :: qs(11) = [1.0_dp, 1.5_dp, 2.0_dp, 3.0_dp, 3.0_dp, 10.0_dp, 30.0_dp, 100.0_dp, 1000.0_dp, 1000.0_dp, 5000.0_dp]
  integer,  parameter :: first(3) = [1, 5, 10], last(3) = [4, 9, 11]     ! subgrids in qs
  integer,  parameter :: ids(6) = [-2, -1, 21, 1, 2, 22]
  character(len=:), allocatable :: set_info, dat, v1      ! v1 is the first grid value as text
  integer :: failures = 0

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

  if (setenv('LHAPDF_DATA_PATH'//c_null_char, '/nonexistent:'//root//c_null_char, 1_c_int) /= 0) error stop 'setenv'
  call execute_command_line('mkdir -p '//root)

  set_info = 'SetDesc: "A description: with a colon,'//nl//'  over two lines # not a comment"'//nl// &
       'Authors: A. Author, B. Author   # a comment'//nl// &
       'Format: lhagrid1'//cr//nl//'NumMembers: 2'//nl//'OrderQCD: 2'//nl//'# a full-line comment'//nl// &
       'SetIndex: 90000'//nl//'NumFlavors: 5'//nl//'XMin: 1e-4'//nl//'QMax: 5000'//nl// &
       'ErrorType: Hessian+as'//nl//'AlphaS_OrderQCD: 2'//nl//'AlphaS_MZ: 0.118'//nl// &
       'Flavors: [-2, -1, 21, 1, 2, 22]'//nl//'MDown: 0.005'//nl//'MUp: 0.002'//nl//'MBottom: 4.75'//nl// &
       'AlphaS_Type: ipol'//nl//'AlphaS_Qs: [1.0, 2.0, 3.0,'//nl//'            3.0, 10.0, 100.0]'//nl// &
       'AlphaS_Vals: [0.5, 0.4, 0.35, 0.34, 0.2, 0.1]'//nl
  dat = grid('PdfType: central'//nl//'Format: lhagrid1'//nl)
  v1  = num(truth(-2, xs(1), 1.0_dp, 1))
  call write_file('lhapdf.conf', 'MTop: 171.5'//nl//'MUp: 99'//nl)
  call write_set('Syn', set_info, dat, 0)
  call write_set('Syn', set_info, grid('PdfType: error'//nl//'Format: lhagrid1'//nl//'OrderQCD: 1'//nl), 1)

  call test_valid_set()
  call test_set()
  call test_info()
  call test_environment()
  call test_numbers()
  call test_bad_input()

  if (failures > 0) then
    print '(i0,a)', failures, ' checks failed'
    error stop 1
  end if
  print '(a)', 'all checks passed'

contains

  !! linear in ln x and ln Q2 within each subgrid, with jumps between them:
  !! reproduced exactly by the interpolation
  real(dp) function truth(id, x, q2, ib)
    integer,  intent(in) :: id, ib
    real(dp), intent(in) :: x, q2
    truth = 4 + 0.1_dp*id + 0.2_dp*log(x) + 0.3_dp*log(q2) + ib
  end function truth

  function num(v) result(s)
    real(dp), intent(in) :: v
    character(len=27) :: s
    write(s, '(es27.17e3)') v
  end function num

  function grid(header) result(s)
    character(len=*), intent(in)  :: header
    character(len=:), allocatable :: s
    character(len=8) :: c
    integer :: ib, i, iq, k
    s = header//'---'//nl
    do ib = 1, 3
      do i = 1, size(xs)
        s = s//num(xs(i))
      end do
      s = s//nl
      do iq = first(ib), last(ib)
        s = s//num(qs(iq))
      end do
      s = s//nl
      do k = 1, size(ids)
        write(c, '(i0)') ids(k)
        s = s//' '//trim(c)
      end do
      s = s//nl
      do i = 1, size(xs)
        do iq = first(ib), last(ib)
          do k = 1, size(ids)
            s = s//num(truth(ids(k), xs(i), qs(iq)**2, ib))
          end do
          s = s//nl
        end do
      end do
      s = s//'---'//nl
    end do
  end function grid

  subroutine write_file(name, text)
    character(len=*), intent(in) :: name, text
    integer :: unit
    open(newunit=unit, file=root//'/'//name, access='stream', form='unformatted', status='replace')
    write(unit) text
    close(unit)
  end subroutine write_file

  subroutine write_set(name, info_text, dat_text, member)
    character(len=*), intent(in) :: name, info_text, dat_text
    integer,          intent(in) :: member
    character(len=4) :: m
    write(m, '(i4.4)') member
    call execute_command_line('mkdir -p '//root//'/'//name)
    call write_file(name//'/'//name//'.info', info_text)
    call write_file(name//'/'//name//'_'//m//'.dat', dat_text)
  end subroutine write_set

  function replaced(s, a, b) result(r)
    character(len=*), intent(in)  :: s, a, b
    character(len=:), allocatable :: r
    integer :: i
    i = index(s, a)
    call check(i > 0, 'test text contains '//a)
    r = s(:i-1)//b//s(i+len(a):)
  end function replaced

  subroutine check(ok, what)
    logical,          intent(in) :: ok
    character(len=*), intent(in) :: what
    if (ok) return
    print '(2a)', 'FAILED: ', what
    failures = failures + 1
  end subroutine check

  subroutine close_to(a, b, tol, what)
    real(dp),         intent(in) :: a, b, tol
    character(len=*), intent(in) :: what
    if (abs(a - b) <= tol*max(1.0_dp, abs(b))) return
    print '(3a,2es25.16)', 'FAILED: ', what, ': result and expectation are', a, b
    failures = failures + 1
  end subroutine close_to

  subroutine fails_with(status, name, member, what)
    integer,          intent(in) :: status, member
    character(len=*), intent(in) :: name, what
    type(lhagrid_pdf) :: p
    call lhagrid_load(p, name, member)
    call check(p%status == status, what//': wrong status, message: '//p%message)
    call check(len(p%message) > 0, what//': no message')
  end subroutine fails_with

  subroutine test_valid_set()
    type(lhagrid_pdf) :: p, p1
    real(dp) :: res(-6:6), x, q, q2, f0, f1, inf
    real(dp), parameter :: xtest(7) = [1e-4_dp, 3e-4_dp, 1e-3_dp, 0.05_dp, 0.1_dp, 0.7_dp, 1.0_dp]
    real(dp), parameter :: frac(5) = [0.0_dp, 0.1_dp, 0.5_dp, 0.77_dp, 0.999_dp]
    integer  :: ib, i, j, k, l, nbad
    logical  :: found

    call lhagrid_load(p,  'Syn', 0)
    call lhagrid_load(p1, 'Syn', 1)
    call check(p%status == 0 .and. p1%status == 0, 'valid set: '//p%message//p1%message)
    if (p%status /= 0 .or. p1%status /= 0) return

    ! metadata
    call check(lhagrid_get_string(p, 'SetDesc', '') == 'A description: with a colon, over two lines # not a comment', 'multi-line text')
    call check(lhagrid_get_string(p, 'Authors', '') == 'A. Author, B. Author', 'trailing comment')
    call check(lhagrid_get_string(p, 'Format', '') == 'lhagrid1', 'DOS line end')
    call check(lhagrid_get_string(p, 'PdfType', '') == 'central', 'member header')
    call check(lhagrid_get_string(p, 'Nothing', 'default', found) == 'default' .and. .not. found, 'missing key')
    call check(lhagrid_get_int(p, 'OrderQCD', -1) == 2 .and. lhagrid_get_int(p1, 'OrderQCD', -1) == 1, 'member overrides set')
    call check(lhagrid_get_real(p, 'Authors', 7.0_dp, found) == 7 .and. .not. found, 'text is not a number')
    call close_to(lhagrid_quark_mass(p,  1), 0.005_dp, 0.0_dp, 'd mass')
    call close_to(lhagrid_quark_mass(p,  2), 0.002_dp, 0.0_dp, 'u mass')
    call close_to(lhagrid_quark_mass(p, -5), 4.75_dp,  0.0_dp, 'b mass')
    call close_to(lhagrid_quark_mass(p,  6), 171.5_dp, 0.0_dp, 't mass from lhapdf.conf')
    call close_to(lhagrid_quark_mass(p,  7), -1.0_dp,  0.0_dp, 'no such quark')

    ! grid
    call check(p%nx == size(xs) .and. p%nq == size(qs) .and. p%nfl == size(ids), 'grid size')
    call check(all(p%x == xs) .and. all(p%q == qs) .and. all(p%pid == ids), 'knots and flavours')
    call check(lhagrid_has_flavour(p, 21) .and. lhagrid_has_flavour(p, 0) .and. lhagrid_has_flavour(p, 22) &
         .and. .not. lhagrid_has_flavour(p, 3), 'has_flavour')
    do ib = 1, 3
      do i = first(ib), last(ib)-1
        do j = 1, size(frac)          ! frac=0 at a threshold must give the upper subgrid
          q  = qs(i) + frac(j)*(qs(i+1) - qs(i))
          q2 = q**2
          do k = 1, size(xtest)
            x = xtest(k)
            do l = 1, size(ids)
              call close_to(lhagrid_eval_pid(p, ids(l), x, q2), truth(ids(l), x, q2, ib), 1e-13_dp, 'linear function')
            end do
            call lhagrid_eval(p, x, q2, res)
            call close_to(res(0),  truth(21, x, q2, ib), 1e-13_dp, 'gluon among all flavours')
            call close_to(res(-2), truth(-2, x, q2, ib), 1e-13_dp, 'ubar among all flavours')
            call close_to(res(2),  truth(2,  x, q2, ib), 1e-13_dp, 'u among all flavours')
            call check(all(res(3:) == 0) .and. all(res(:-3) == 0), 'absent flavours are zero')
          end do
        end do
      end do
    end do

    ! outside the grid; the function is above 1e-3, so its logarithm is continued
    f0 = truth(21, 1e-4_dp, 100.0_dp, 2)
    f1 = truth(21, 1e-3_dp, 100.0_dp, 2)
    call close_to(lhagrid_eval_pid(p, 21, 1e-5_dp, 100.0_dp), f0**2/f1, 1e-12_dp, 'low x')
    f0 = truth(1, 0.1_dp, 25e6_dp, 3)
    f1 = truth(1, 0.1_dp,  1e6_dp, 3)
    call close_to(lhagrid_eval_pid(p, 1, 0.1_dp, 625e6_dp), f0**2/f1, 1e-12_dp, 'high Q')
    call close_to(lhagrid_eval_pid(p, 1, 0.1_dp, 1 - 1e-12_dp), truth(1, 0.1_dp, 1.0_dp, 1), 1e-10_dp, 'continuous at lowest Q')
    call ieee_set_halting_mode(ieee_invalid, .false.)      ! in case of HOPPET_ENABLE_FPES
    inf = ieee_value(1.0_dp, ieee_positive_inf)
    call check(ieee_is_nan(lhagrid_eval_pid(p, 1, 1.5_dp, 100.0_dp)), 'NaN for x > 1')
    call check(ieee_is_nan(lhagrid_eval_pid(p, 1, 0.0_dp, 100.0_dp)), 'NaN for x = 0')
    call check(ieee_is_nan(lhagrid_eval_pid(p, 1, 0.1_dp, -1.0_dp)),  'NaN for Q2 < 0')
    call check(ieee_is_nan(lhagrid_eval_pid(p, 1, 0.1_dp, inf)),      'NaN for infinite Q2')
    call check(ieee_is_nan(lhagrid_eval_pid(p, 1, ieee_value(1.0_dp, ieee_quiet_nan), 100.0_dp)), 'NaN for x = NaN')
    call ieee_set_flag(ieee_invalid, .false.)              ! or it traps when halting returns

    ! alpha_s
    call check(lhagrid_has_alphas(p), 'has alpha_s')
    call close_to(lhagrid_alphas(p, 4.0_dp), 0.4_dp, 1e-14_dp, 'alpha_s at a knot')
    call close_to(lhagrid_alphas(p, 9.0_dp), 0.34_dp, 1e-14_dp, 'alpha_s at a threshold')
    call close_to(lhagrid_alphas(p, 9*(1 - 1e-13_dp)), 0.35_dp, 1e-10_dp, 'alpha_s just below a threshold')
    call close_to(lhagrid_alphas(p, 1e6_dp), 0.1_dp, 0.0_dp, 'alpha_s frozen above the table')
    call close_to(lhagrid_alphas(p, 0.25_dp), 0.5_dp**2/0.4_dp, 1e-13_dp, 'alpha_s power law below the table')

    ! several threads on one object (serial if compiled without OpenMP)
    nbad = 0
    !$omp parallel do private(x, q2, res) reduction(+:nbad) num_threads(4)
    do i = 1, 100000
      x  = 10.0_dp**(-4*mod(7*i, 1000)/1000.0_dp)
      q2 = 10 + mod(i, 9000)
      call lhagrid_eval(p, x, q2, res)
      if (abs(res(2) - truth(2, x, q2, 2)) > 1e-12_dp) nbad = nbad + 1
      if (abs(lhagrid_eval_pid(p, -1, x, q2) - truth(-1, x, q2, 2)) > 1e-12_dp) nbad = nbad + 1
    end do
    call check(nbad == 0, 'evaluation from several threads')
  end subroutine test_valid_set

  !! all members on one grid: the same numbers as from the single members
  subroutine test_set()
    type(lhagrid_set) :: set
    type(lhagrid_pdf) :: p(0:1)
    real(dp) :: x, q2, one, all2(2)
    integer  :: i, j, k, m, nbad, pids(7)
    pids = [ids, 5]                                        ! 5 is not in the grid
    ! member 1 differs in its first value only
    call write_set('Pair', set_info, dat, 0)
    call write_set('Pair', set_info, replaced(dat, v1, ' 7.0'), 1)
    call set%load('Pair')
    call check(set%status == 0 .and. set%size == 2, 'load a set: '//set%message)
    if (set%status /= 0) return
    nbad = 0
    do m = 0, 1
      call p(m)%load('Pair', m)
    end do
    do i = 0, 60                                           ! in and around the grid
      x = 10.0_dp**(-6 + 0.1_dp*i)
      do j = 0, 60
        q2 = 0.1_dp*10.0_dp**(0.15_dp*j)
        do k = 1, size(pids)
          call set%eval_pid(pids(k), x, q2, all2)
          do m = 0, 1
            one = p(m)%eval_pid(pids(k), x, q2)
            if (abs(all2(m+1) - one) > 1e-12_dp*max(1.0_dp, abs(one))) nbad = nbad + 1
            if (abs(set%eval_member_pid(m, pids(k), x, q2) - one) > 1e-12_dp*max(1.0_dp, abs(one))) nbad = nbad + 1
          end do
        end do
      end do
    end do
    call check(nbad == 0, 'set and single members agree')
    call set%eval_pid(-2, xs(1), 1.0_dp, all2)
    call check(abs(all2(2) - 7) < 1e-12_dp .and. abs(all2(1) - all2(2)) > 0.1_dp, 'members are distinct')
    call check(set%members(1)%alphas(4.0_dp) == p(1)%alphas(4.0_dp), 'alpha_s of a member')
    call check(set%members(1)%member == 1, 'number of a member')
    call check(ieee_is_nan(set%members(0)%eval_pid(1, 0.1_dp, 100.0_dp)), 'NaN without a grid')
    call check(ieee_is_nan(set%eval_member_pid(2, 1, 0.1_dp, 100.0_dp)), 'NaN for a missing member')

    call write_set('Differ', set_info, dat, 0)
    call write_set('Differ', set_info, 'ForcePositive: 1'//nl//dat, 1)
    call set%load('Differ')
    call check(set%status == lhagrid_err_unsupported .and. set%size == 0 .and. &
         index(set%message, 'different grids') > 0, 'members with different grids: '//set%message)
    call set%load('NoSuchSet')
    call check(set%status == lhagrid_err_notfound, 'missing set')
  end subroutine test_set

  !! the information as components, for a set and for its members
  subroutine test_info()
    type(lhagrid_info) :: info
    type(lhagrid_pdf)  :: p
    call info%load('Syn')
    call check(info%status == 0 .and. info%member == -1, 'information about a set: '//info%message)
    if (info%status /= 0) return
    call check(info%set_name == 'Syn' .and. info%set_dir == root//'/Syn', 'set name and directory')
    call check(info%description == 'A description: with a colon, over two lines # not a comment', 'description')
    call check(info%authors == 'A. Author, B. Author' .and. info%reference == '', 'authors, no reference')
    call check(info%lhapdf_id == 90000 .and. info%data_version == -1 .and. info%num_members == 2, 'integers')
    call check(info%particle == 2212 .and. info%order_qcd == 2 .and. info%num_flavours == 5, 'particle, order, flavours')
    call check(size(info%flavours) == size(ids), 'number of flavours')
    if (size(info%flavours) == size(ids)) call check(all(info%flavours == ids), 'flavours')
    call check(info%xmin == 1e-4_dp .and. info%xmax == -1 .and. info%qmax == 5000, 'limits')
    call check(all(info%quark_mass == [0.005_dp, 0.002_dp, -1.0_dp, -1.0_dp, 4.75_dp, 171.5_dp]), 'quark masses')
    call check(info%error_type == 'hessian+as' .and. abs(info%error_conf_level - 68.268949_dp) < 1e-6_dp, 'error type')
    call check(info%alphas_type == 'ipol' .and. info%alphas_order == 2 .and. info%alphas_mz == 0.118_dp, 'alpha_s')
    call check(size(info%alphas_qs) == 6 .and. size(info%alphas_vals) == 6, 'alpha_s table')
    call check(info%pdf_type == '' .and. info%get_int('OrderQCD', -1) == 2, 'no member information in the set')

    call info%load('Syn', 1)
    call check(info%status == 0 .and. info%member == 1 .and. info%pdf_type == 'error' .and. info%order_qcd == 1, &
         'information about a member')
    call info%load('NoSuchSet')
    call check(info%status == lhagrid_err_notfound .and. info%member == -1 .and. info%order_qcd == -1, 'reused after an error')
    call p%load('Syn')
    call check(p%status == 0 .and. p%member == 0 .and. p%pdf_type == 'central', 'member 0 is the default')
    call check(p%description == lhagrid_get_string(p, 'SetDesc', '') .and. p%has_flavour(21), 'a PDF has the information')
    call p%load('Syn', 1)
    call check(p%status == 0 .and. p%order_qcd == 1, 'object loaded again')
    if (p%status == 0) call close_to(p%alphas(4.0_dp), 0.4_dp, 1e-14_dp, 'type-bound alpha_s')

    call write_set('Rep', replaced(set_info, 'Hessian+as', 'replicas'), dat, 0)
    call info%load('Rep')
    call check(info%error_type == 'replicas' .and. info%error_conf_level == -1, 'replicas have no confidence level')
  end subroutine test_info

  !! LHAPDF_DATA_PATH and LHAPATH
  subroutine test_environment()
    character(len=*), parameter :: first = root//'/first'
    character(len=:), allocatable :: def
    type(lhagrid_pdf) :: p
    integer :: n
    call set_paths('', '/c')
    def = lhagrid_data_path()
    call check(index(def, '/c') /= 1 .and. len(def) > 0, 'an empty LHAPDF_DATA_PATH hides LHAPATH')
    call set_paths('/a:/b', '/c')
    call check(lhagrid_data_path() == '/a:/b:'//def, 'LHAPDF_DATA_PATH comes first')
    call set_paths(':/a::/b:', '/c')
    call check(lhagrid_data_path() == '/a:/b:'//def, 'empty entries are skipped')
    call set_paths('/a::', '/c')
    call check(lhagrid_data_path() == '/a', 'a final :: blocks the default')
    call set_paths('::', '/c')
    call check(lhagrid_data_path() == '', 'nothing to search')
    call fails_with(lhagrid_err_notfound, 'Syn', 0, 'nothing to search')

    ! the .info file in the first directory wins; members are looked for in all
    call execute_command_line('mkdir -p '//first//'/Syn')
    call write_file('first/Syn/Syn.info', replaced(set_info, 'SetIndex: 90000', 'SetIndex: 1'))
    call set_paths(first//':'//root//'::', '')
    call p%load('Syn', 1)
    call check(p%status == 0 .and. p%lhapdf_id == 1 .and. p%set_dir == first//'/Syn', 'set in two directories')
    call set_paths(root//':'//first//'::', '')
    call p%load('Syn', 1)
    call check(p%status == 0 .and. p%lhapdf_id == 90000, 'order of the directories')

    n = unsetenv('LHAPDF_DATA_PATH'//c_null_char)
    n = setenv('LHAPATH'//c_null_char, root//c_null_char, 1_c_int)
    call check(lhagrid_data_path() == root//':'//def, 'LHAPATH if LHAPDF_DATA_PATH is not set')
    call p%load('Syn')
    call check(p%status == 0, 'set found through LHAPATH')
    n = unsetenv('LHAPATH'//c_null_char)
    call check(lhagrid_data_path() == def, 'default path')
    call set_paths('/nonexistent:'//root, '')
  end subroutine test_environment

  subroutine set_paths(data_path, old_path)
    character(len=*), intent(in) :: data_path, old_path
    if (setenv('LHAPDF_DATA_PATH'//c_null_char, data_path//c_null_char, 1_c_int) /= 0) error stop 'setenv'
    if (setenv('LHAPATH'//c_null_char, old_path//c_null_char, 1_c_int) /= 0) error stop 'setenv'
  end subroutine set_paths

  subroutine test_numbers()
    call good('1', 1.0_dp)
    call good('+.5', 0.5_dp)
    call good('-2.5D-1', -0.25_dp)
    call good('0.1234567890123456789', 0.1234567890123456789_dp)
    call good('3.3e-300', 3.3e-300_dp)
    call good('0.000000E+00', 0.0_dp)
    call good('1.2345678901234567e+300', 1.2345678901234567e+300_dp)
    call bad('abc')
    call bad('1/2')
    call bad('1,2')
    call bad('1..2')
    call bad('--1')
    call bad('2*3')
    call bad('1e')
    call bad('nan')
  end subroutine test_numbers

  subroutine good(text, val)
    character(len=*), intent(in) :: text
    real(dp),         intent(in) :: val
    type(lhagrid_pdf) :: p
    call write_set('Num', set_info, replaced(dat, v1, ' '//text), 0)
    call lhagrid_load(p, 'Num', 0)
    call check(p%status == 0, 'number '//text//': '//p%message)
    if (p%status == 0) call check(lhagrid_eval_pid(p, -2, xs(1), 1.0_dp) == val, 'value of '//text)
  end subroutine good

  subroutine bad(text)
    character(len=*), intent(in) :: text
    call write_set('Num', set_info, replaced(dat, v1, ' '//text), 0)
    call fails_with(lhagrid_err_format, 'Num', 0, 'bad number '//text)
  end subroutine bad

  !! broken or unsupported input must give an error, not a wrong PDF
  subroutine test_bad_input()
    type(lhagrid_pdf) :: p
    integer :: cuts(7), i
    call fails_with(lhagrid_err_notfound, 'NoSuchSet', 0, 'missing set')
    call fails_with(lhagrid_err_notfound, 'Syn', 7, 'missing member')
    call fails_with(lhagrid_err_notfound, 'Syn', -1, 'negative member')
    cuts = [0, 20, index(dat, '---') + 2, len(dat)/3, len(dat)/2, len(dat) - 60, len(dat) - 4]
    do i = 1, size(cuts)
      call write_set('Cut', set_info, dat(:cuts(i)), 0)
      call fails_with(lhagrid_err_format, 'Cut', 0, 'truncated file')
    end do
    call write_set('Bad', set_info, dat(:len(dat)-4)//' 1.0'//nl//'---'//nl, 0)
    call fails_with(lhagrid_err_format, 'Bad', 0, 'excess number')
    call write_set('Bad', replaced(set_info, 'lhagrid1', 'other'), replaced(dat, 'Format: lhagrid1'//nl, ''), 0)
    call fails_with(lhagrid_err_unsupported, 'Bad', 0, 'unknown format')
    call write_set('Bad', set_info//'Interpolator: linear'//nl, dat, 0)
    call fails_with(lhagrid_err_unsupported, 'Bad', 0, 'unsupported interpolator')
    call write_set('Bad', set_info//'Extrapolator: nearest'//nl, dat, 0)
    call fails_with(lhagrid_err_unsupported, 'Bad', 0, 'unsupported extrapolator')
    call write_set('Bad', replaced(set_info, '0.5, 0.4', '0.4'), dat, 0)
    call fails_with(lhagrid_err_format, 'Bad', 0, 'alpha_s lists of unequal length')

    call write_set('Other', replaced(set_info, 'ipol', 'ode'), dat, 0)
    call lhagrid_load(p, 'Other', 0)
    call check(p%status == 0 .and. .not. lhagrid_has_alphas(p), 'other alpha_s types are absent')
    call check(ieee_is_nan(lhagrid_alphas(p, 100.0_dp)), 'NaN without alpha_s')
    call write_set('Other', set_info//'ForcePositive: 1'//nl, replaced(dat, v1, ' -1.0'), 0)
    call lhagrid_load(p, 'Other', 0)
    call check(p%status == 0, 'ForcePositive set')
    if (p%status == 0) call close_to(lhagrid_eval_pid(p, -2, xs(1), 1.0_dp), 0.0_dp, 0.0_dp, 'ForcePositive')
  end subroutine test_bad_input
end program test_lhagrid
