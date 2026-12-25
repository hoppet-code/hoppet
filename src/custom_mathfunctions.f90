!======================================================================
!! Fast log(log(x)) and exp(exp(x)) in double precision, used by
!! pdf_tabulate if HOPPET is configured with HOPPET_USE_CUSTOM_MATHFUNCTIONS.
!!
!! Both functions are smooth, so each is evaluated in one step instead of
!! two: the leading bits of x select a short interval, and a polynomial of
!! degree 7 in the distance to its centre gives the result. The standard
!! functions are used outside the tabulated ranges, which cover all that
!! hoppet needs.
!!
!! Largest errors: loglog 7e-15 (absolute, 2e-15 for x > 8), expexp 3e-15
!! (relative); see docs/custom-mathfunctions.md and unit-tests/check-loglog-expexp.cc.
!!
!! init_custom_mathfunctions must have been called before either function.
!======================================================================
module custom_mathfunctions
  use, intrinsic :: iso_c_binding, only: dp => c_double, i8 => c_int64_t
  implicit none
  private

  integer, parameter :: deg     = 7      ! of the polynomials, as used in poly
  integer, parameter :: nseries = 11     ! terms from which they are derived

  !! loglog: intervals of equal length within each power of 2, so that the
  !! exponent and the first log_bits bits of the mantissa are the index
  integer,     parameter :: log_bits  = 4
  integer,     parameter :: log_emin  = 2, log_emax = 30
  real(dp),    parameter :: log_xmin  = 2.0_dp**log_emin, log_xmax = 2.0_dp**log_emax
  integer(i8), parameter :: log_first = shiftr(transfer(log_xmin, 1_i8), 52 - log_bits)
  integer(i8), parameter :: log_mask  = not(maskr(52 - log_bits, i8))
  integer(i8), parameter :: log_half  = shiftl(1_i8, 51 - log_bits)

  !! expexp: intervals of length 2^-exp_bits around the multiples of it.
  !! Adding exp_shift leaves the number of the nearest one in the last bits.
  integer,     parameter :: exp_bits  = 7
  real(dp),    parameter :: exp_xmin  = -0.5_dp, exp_xmax = 3.0_dp
  real(dp),    parameter :: exp_shift = 1.5_dp*2.0_dp**(52 - exp_bits)
  integer(i8), parameter :: exp_first = transfer(exp_shift + exp_xmin, 1_i8)
  integer,     parameter :: exp_last  = nint((exp_xmax - exp_xmin)*2.0_dp**exp_bits)

  real(dp) :: log_table(0:deg, 0:(log_emax - log_emin)*2**log_bits - 1)
  real(dp) :: exp_table(0:deg, 0:exp_last), exp_centre(0:exp_last)
  logical  :: initialised = .false.

  public :: init_custom_mathfunctions, loglog, expexp

contains

  !! Fill the tables; does nothing when called again
  subroutine init_custom_mathfunctions() bind(c, name='hoppet_init_custom_mathfunctions')
    real(dp) :: a(0:nseries), b(0:nseries), centre, h
    integer  :: i, j, k, n

    if (initialised) return

    ! Taylor series in u, for x = centre + h*u and u = -1 .. 1.
    ! a = ln x, b = ln a from b' = a'/a
    n = 2**log_bits
    do i = 0, ubound(log_table, 2)
      h      = 2.0_dp**(log_emin + i/n) * 0.5_dp/n
      centre = 2.0_dp**(log_emin + i/n) * (1 + (mod(i, n) + 0.5_dp)/n)
      a(0) = log(centre)
      b(0) = log(a(0))
      do k = 1, nseries
        a(k) = -(-h/centre)**k / k
        b(k) = k*a(k)
        do j = 1, k-1
          b(k) = b(k) - j*b(j)*a(k-j)
        end do
        b(k) = b(k)/(k*a(0))
      end do
      call store(b, h, log_table(:,i))
    end do

    ! a = exp x, b = exp a from b' = a'*b
    h = 0.5_dp**(exp_bits + 1)
    do i = 0, exp_last
      centre = exp_xmin + 2*h*i
      a(0) = exp(centre)
      b(0) = exp(a(0))
      do k = 1, nseries
        a(k) = a(k-1)*h/k
        b(k) = 0
        do j = 1, k
          b(k) = b(k) + j*a(j)*b(k-j)
        end do
        b(k) = b(k)/k
      end do
      exp_centre(i) = centre
      call store(b, h, exp_table(:,i))
    end do
    initialised = .true.
  end subroutine init_custom_mathfunctions

  !! Lower the degree of a polynomial in u from nseries to deg by subtracting
  !! multiples of Chebyshev polynomials, which spreads the error evenly over
  !! -1 .. 1, and convert it to a polynomial in h*u
  pure subroutine store(series, h, coefficients)
    real(dp), intent(in)  :: series(0:nseries), h
    real(dp), intent(out) :: coefficients(0:deg)
    real(dp) :: p(0:nseries), t(0:nseries)
    integer  :: n, k
    p = series
    do n = nseries, deg + 1, -1
      t    = 0
      t(n) = 1                           ! the Chebyshev polynomial T_n / 2^(n-1)
      do k = n, 2, -2
        t(k-2) = -t(k)*k*(k - 1) / real((n - k + 2)*(n + k - 2), dp)
      end do
      p = p - p(n)*t
    end do
    do k = 0, deg
      coefficients(k) = p(k)/h**k
    end do
  end subroutine store

  !! arranged so that independent parts can be computed at the same time
  pure real(dp) function poly(c, t)
    real(dp), intent(in) :: c(0:deg), t
    real(dp) :: t2
    t2   = t*t
    poly = (c(0) + t*c(1)) + t2*((c(2) + t*c(3)) + t2*((c(4) + t*c(5)) + t2*(c(6) + t*c(7))))
  end function poly

  !! log(log(x))
  real(dp) function loglog(x) bind(c, name='hoppet_loglog')
    real(dp), value :: x
    integer(i8) :: bits
    if (.not. (x >= log_xmin .and. x < log_xmax)) then       ! also for NaN
      loglog = log(log(x))
      return
    end if
    bits = transfer(x, bits)
    ! the centre of the interval has the leading bits of x, then 1000...
    loglog = poly(log_table(:, shiftr(bits, 52 - log_bits) - log_first), &
         &        x - transfer(ior(iand(bits, log_mask), log_half), x))
  end function loglog

  !! exp(exp(x))
  real(dp) function expexp(x) bind(c, name='hoppet_expexp')
    real(dp), value :: x
    integer(i8) :: i
    if (.not. (x >= exp_xmin .and. x < exp_xmax)) then
      expexp = exp(exp(x))
      return
    end if
    i = transfer(x + exp_shift, i) - exp_first
    expexp = poly(exp_table(:,i), x - exp_centre(i))
  end function expexp

end module custom_mathfunctions
