module lhapdf_source
  implicit none
  external :: lhapdf_xfxq2_stdpartons
contains
  subroutine from_lhapdf(x, Q, res)
    real(kind(1.0d0)), intent(in)  :: x, Q
    real(kind(1.0d0)), intent(out) :: res(*)
    ! the member argument is ignored by LHAPDF 6.5.6: select it with initpdfm
    call lhapdf_xfxq2_stdpartons(1, 0, x, Q**2, res)
  end subroutine from_lhapdf
end module lhapdf_source

!! Compare PDF sets read by hoppet alone with the same sets read by LHAPDF.
!!   compare_hoppet_only READER [SET...]     default: all installed sets
!! READER is the program read_hoppet_only, which has no access to LHAPDF.
!! For the first and last member, compares the PDFs on the grid, alpha_s, and
!! hoppet tables filled from either source.
!! Exit code 77 means that no set was found, which ctest reports as skipped.
program compare_hoppet_only
  use hoppet_table
  use lhapdf_source
  implicit none
  real(dp), parameter :: min_scale = 1e-4_dp                      ! as in compare_lhapdf
  real(dp), parameter :: tol(3) = [1e-11_dp, 1e-10_dp, 1e-12_dp]  ! grid, table, alpha_s
  character(len=*), parameter :: file = 'read_hoppet_only.dat', log = 'read_hoppet_only.log'
  character(len=200000) :: list
  character(len=1000)   :: reader, arg
  integer :: i, j, nmem, ntested, nfailed
  external :: setlhaparm, lhapdf_getpdfsetlist, lhapdf_initpdfset_byname, numberpdfm, initpdfm, lhapdf_alphasq2

  call setlhaparm('SILENT')
  call get_command_argument(1, reader)
  list = ''
  do i = 2, command_argument_count()
    call get_command_argument(i, arg)
    list = trim(list)//' '//arg
  end do
  if (len_trim(list) == 0) call lhapdf_getpdfsetlist(list)

  ntested = 0
  nfailed = 0
  list = adjustl(list)
  do while (len_trim(list) > 0)
    j = index(list, ' ')
    call lhapdf_initpdfset_byname(1, list(:j-1))
    call numberpdfm(1, nmem)
    call compare(list(:j-1), 0)
    if (nmem > 0) call compare(list(:j-1), nmem)
    list = adjustl(list(j:))
  end do
  if (ntested == 0) stop 77
  if (nfailed > 0)  error stop 1

contains

  subroutine compare(set, member)
    character(len=*), intent(in) :: set
    integer,          intent(in) :: member
    type(table_setup) :: s
    real(dp), save :: x(npoints), q(npoints), as(npoints), grid(-6:6,npoints), table(-6:6,npoints)
    real(dp), save :: ref(-6:6,npoints)
    real(dp) :: ref_as, worst(3)
    integer  :: unit, status, n, i
    character(len=12) :: num
    logical  :: ok

    ntested = ntested + 1
    write(num, '(i0)') member
    ! no old file may be taken for a new result
    open(newunit=unit, file=file)
    close(unit, status='delete')
    call execute_command_line('"'//trim(reader)//'" '//set//' '//trim(num)//' '//file//' > '//log//' 2>&1', exitstat=status)
    if (status == 3 .and. member > 0) then       ! incomplete installation
      print '(a,t30,a,i4,a)', set, ' member', member, ': not installed'
      return
    end if
    if (status /= 0) then
      print '(5a)', set, ' ', trim(num), ': FAILED, the reader stopped, see ', log
      nfailed = nfailed + 1
      return
    end if
    open(newunit=unit, file=file, access='stream', form='unformatted', status='old')
    read(unit) n, s, x, q, as, grid, table
    close(unit, status='delete')

    call initpdfm(1, member)
    worst = 0
    do i = 1, npoints
      call from_lhapdf(x(i), q(i), ref(:,i))
      call lhapdf_alphasq2(1, member, q(i)**2, ref_as)
      worst(3) = max(worst(3), abs(as(i) - ref_as)/ref_as)
    end do
    worst(1) = difference(grid, ref)
    call table_values(s, from_lhapdf, x, q, ref)
    worst(2) = difference(table, ref)
    ok = all(worst <= tol) .and. n == nmem + 1
    print '(a,t30,a,i4,3(a,es8.1),a)', set, ' member', member, ': grid', worst(1), '  hoppet table', worst(2), &
         '  alpha_s', worst(3), merge('  ok    ', '  FAILED', ok)
    if (.not. ok) nfailed = nfailed + 1
  end subroutine compare

  !! largest difference relative to the largest flavour at the same point;
  !! huge if anything is NaN or if the reference is empty
  real(dp) function difference(a, b) result(d)
    real(dp), intent(in) :: a(:,:), b(:,:)
    integer :: i
    d = huge(d)
    if (any(a /= a) .or. any(b /= b) .or. all(b == 0)) return
    d = 0
    do i = 1, size(a, 2)
      d = max(d, maxval(abs(a(:,i) - b(:,i)))/max(min_scale, maxval(abs(b(:,i)))))
    end do
  end function difference
end program compare_hoppet_only
