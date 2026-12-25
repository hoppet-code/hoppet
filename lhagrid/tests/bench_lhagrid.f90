!! Where the callbacks of hoppetAssign find the PDFs
module bench_sources
  use hoppet_lhagrid
  implicit none
  integer, parameter :: dp = kind(1.0d0)
  type(lhagrid_pdf) :: pdf
  external :: lhapdf_xfxq2_stdpartons
contains
  subroutine from_lhagrid(x, Q, res)
    real(dp), intent(in)  :: x, Q
    real(dp), intent(out) :: res(*)
    call lhagrid_eval(pdf, x, Q**2, res(1:13))
  end subroutine from_lhagrid
  subroutine from_lhapdf(x, Q, res)
    real(dp), intent(in)  :: x, Q
    real(dp), intent(out) :: res(*)
    call lhapdf_xfxq2_stdpartons(1, 0, x, Q**2, res)
  end subroutine from_lhapdf
end module bench_sources

!! Speed of reading and evaluating PDF grids, with and without LHAPDF, and of
!! filling a hoppet table from each.
!!   bench_lhagrid [SET] [members to load]
program bench_lhagrid
  use, intrinsic :: iso_fortran_env, only: int64
  use bench_sources
  implicit none
  integer, parameter :: n = 100000, nt = 20000, repeats = 9
  character(len=200) :: name, arg
  type(lhagrid_pdf), allocatable :: members(:)
  real(dp), allocatable :: x(:), q2(:), f1(:,:), f2(:,:)
  real(dp) :: t(repeats,2), res(-6:6), v, s, x0, q0, q1, ymax, dy, as0, worst
  integer  :: nmem, i, r, nloop
  external :: initpdfm, setlhaparm, lhapdf_initpdfset_byname, numberpdfm, lhapdf_xfxq2, lhapdf_alphasq2
  external :: hoppetSetPoleMassVFN, hoppetSetYLnlnQInterpOrders, hoppetStartExtended
  external :: hoppetSetCoupling, hoppetAssign, hoppetEval, hoppetDeleteAll

  name = 'PDF4LHC21_40'
  if (command_argument_count() > 0) call get_command_argument(1, name)
  call setlhaparm('SILENT')
  call lhagrid_load(pdf, trim(name), 0)
  if (pdf%status /= 0) then
    print '(a)', pdf%message
    error stop 1
  end if
  call lhapdf_initpdfset_byname(1, trim(name))
  call numberpdfm(1, nmem)
  nmem = nmem + 1
  if (command_argument_count() > 1) then
    call get_command_argument(2, arg)
    read(arg, *) i
    nmem = max(1, min(i, nmem))
  end if

  print '(a)', trim(name)
  print '(t38,2a11,a12)', 'lhagrid', 'LHAPDF', 'ratio'

  s = 0
  do r = 1, repeats
    t(r,1) = now()
    call lhagrid_load(pdf, trim(name), 0)
    t(r,1) = now() - t(r,1)
    t(r,2) = now()
    call load_lhapdf(1+r, 1)
    t(r,2) = now() - t(r,2)
  end do
  call report('load one member', 1e3_dp, 'ms')
  allocate(members(0:nmem-1))
  t(1,1) = now()
  do i = 0, nmem-1
    call lhagrid_load(members(i), trim(name), i)
  end do
  t(:,1) = now() - t(1,1)
  t(1,2) = now()
  call load_lhapdf(repeats+2, nmem)
  t(:,2) = now() - t(1,2)
  write(arg, '(a,i0,a)') 'load ', nmem, ' members'
  call report(trim(arg), 1e3_dp, 'ms')

  x0 = max(pdf%x(1), 1e-6_dp)
  q0 = pdf%q(1)
  q1 = min(pdf%q(pdf%nq), 1e4_dp)
  allocate(x(n), q2(n), f1(-6:6,nt), f2(-6:6,nt))
  call random_number(x)
  call random_number(q2)
  x  = x0*(0.9_dp/x0)**x
  q2 = (q0*(q1/q0)**q2)**2

  do r = 1, repeats
    t(r,1) = now()
    do i = 1, n
      call lhagrid_eval(pdf, x(i), q2(i), res)
      s = s + res(0)
    end do
    t(r,1) = now() - t(r,1)
    t(r,2) = now()
    do i = 1, n
      call lhapdf_xfxq2_stdpartons(1, 0, x(i), q2(i), res)
      s = s + res(0)
    end do
    t(r,2) = now() - t(r,2)
  end do
  call report('all 13 flavours', 1e9_dp/n, 'ns')
  do r = 1, repeats
    t(r,1) = now()
    do i = 1, n
      s = s + lhagrid_eval_pid(pdf, 21, x(i), q2(i))
    end do
    t(r,1) = now() - t(r,1)
    t(r,2) = now()
    do i = 1, n
      call lhapdf_xfxq2(1, 0, 21, x(i), q2(i), v)
      s = s + v
    end do
    t(r,2) = now() - t(r,2)
  end do
  call report('gluon only', 1e9_dp/n, 'ns')
  if (lhagrid_has_alphas(pdf)) then
    do r = 1, repeats
      t(r,1) = now()
      do i = 1, n
        s = s + lhagrid_alphas(pdf, q2(i))
      end do
      t(r,1) = now() - t(r,1)
      t(r,2) = now()
      do i = 1, n
        call lhapdf_alphasq2(1, 0, q2(i), v)
        s = s + v
      end do
      t(r,2) = now() - t(r,2)
    end do
    call report('alpha_s', 1e9_dp/n, 'ns')
  end if

  ! the same hoppet table, filled from either source
  ymax  = ceiling(log(1/pdf%x(1)))
  dy    = 0.05_dp
  nloop = max(1, min(4, lhagrid_get_int(pdf, 'OrderQCD', 0) + 1))
  v     = 2*pdf%q(pdf%nq)
  if (lhagrid_has_flavour(pdf, 6)) v = lhagrid_quark_mass(pdf, 6)
  call hoppetSetPoleMassVFN(lhagrid_quark_mass(pdf, 4), lhagrid_quark_mass(pdf, 5), v)
  call hoppetSetYLnlnQInterpOrders(2, 2)
  call hoppetStartExtended(ymax, dy, pdf%q(1), pdf%q(pdf%nq), dy/merge(8, 4, ymax > 15), nloop, -6, 1)
  call lhapdf_alphasq2(1, 0, pdf%q2(1), as0)
  call hoppetSetCoupling(as0, pdf%q(1), nloop)
  do r = 1, repeats
    t(r,1) = now()
    call hoppetAssign(from_lhagrid)
    t(r,1) = now() - t(r,1)
  end do
  do i = 1, nt
    call hoppetEval(x(i), sqrt(q2(i)), f1(:,i))
  end do
  do r = 1, repeats
    t(r,2) = now()
    call hoppetAssign(from_lhapdf)
    t(r,2) = now() - t(r,2)
  end do
  do i = 1, nt
    call hoppetEval(x(i), sqrt(q2(i)), f2(:,i))
  end do
  call report('fill a hoppet table', 1e3_dp, 'ms')
  worst = 0
  do i = 1, nt
    worst = max(worst, maxval(abs(f1(:,i) - f2(:,i)))/max(1e-4_dp, maxval(abs(f2(:,i)))))
  end do
  print '(a,es8.1)', '  hoppet tables from the two sources agree to', worst
  call hoppetDeleteAll()
  if (s /= s) print *, 'NaN in the results'         ! also keeps the loops from being optimised away
  if (.not. worst < 1e-10_dp .or. s /= s) error stop 1

contains

  real(dp) function now()
    integer(int64) :: c, rate
    call system_clock(c, rate)
    now = real(c, dp)/real(rate, dp)
  end function now

  !! Load members 0 to m-1. LHAPDF does not load a set again into a slot that
  !! has it already, so each measurement needs a new slot; slot 1 is evaluated.
  subroutine load_lhapdf(slot, m)
    integer, intent(in) :: slot, m
    integer :: k
    call lhapdf_initpdfset_byname(slot, trim(name))
    do k = 0, m-1
      call initpdfm(slot, k)
    end do
  end subroutine load_lhapdf

  subroutine report(what, factor, unit)
    character(len=*), intent(in) :: what, unit
    real(dp),         intent(in) :: factor
    real(dp) :: a, b
    a = median(t(:,1))*factor
    b = median(t(:,2))*factor
    print '(2x,a,t38,2f11.2,1x,a,f9.2)', what, a, b, unit, b/a
  end subroutine report

  real(dp) function median(v)
    real(dp), intent(in) :: v(:)
    integer :: k
    median = v(1)
    do k = 1, size(v)
      if (count(v < v(k)) <= size(v)/2 .and. count(v <= v(k)) > size(v)/2) median = v(k)
    end do
  end function median
end program bench_lhagrid
