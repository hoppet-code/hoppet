!! The hoppet table and the points used by read_hoppet_only and
!! compare_hoppet_only, so that both programs do the same with their PDFs
module hoppet_table
  use, intrinsic :: ieee_exceptions, only: ieee_set_halting_mode, ieee_set_flag, &
    ieee_divide_by_zero
  implicit none
  integer, parameter :: dp = kind(1.0d0)
  integer, parameter :: npoints = 2000

  type table_setup
    real(dp) :: xmin, qmin, qmax, mc, mb, mt, as0
    integer  :: nloop
  end type table_setup

  external :: hoppetSetPoleMassVFN, hoppetSetYLnlnQInterpOrders, hoppetStartExtended
  external :: hoppetSetCoupling, hoppetAssign, hoppetEval, hoppetDeleteAll

contains

  !! fill the table from pdf(x,Q,res) and evaluate it at the points
  subroutine table_values(s, pdf, x, q, f)
    type(table_setup), intent(in)  :: s
    external                       :: pdf
    real(dp),          intent(in)  :: x(:), q(:)
    real(dp),          intent(out) :: f(-6:,:)
    real(dp), parameter :: dy = 0.05_dp
    real(dp) :: ymax
    integer  :: i
    ymax = ceiling(log(1/s%xmin))
    ! with HOPPET_ENABLE_FPES: hoppet divides by zero if a quark mass equals qmin
    call ieee_set_halting_mode(ieee_divide_by_zero, .false.)
    call hoppetSetPoleMassVFN(s%mc, s%mb, s%mt)
    call hoppetSetYLnlnQInterpOrders(2, 2)
    call hoppetStartExtended(ymax, dy, s%qmin, s%qmax, dy/merge(8, 4, ymax > 15), s%nloop, -6, 1)
    call hoppetSetCoupling(s%as0, s%qmin, s%nloop)
    call ieee_set_flag(ieee_divide_by_zero, .false.)
    call hoppetAssign(pdf)
    do i = 1, size(x)
      call hoppetEval(x(i), q(i), f(-6:6,i))
    end do
    call hoppetDeleteAll()
  end subroutine table_values
end module hoppet_table
