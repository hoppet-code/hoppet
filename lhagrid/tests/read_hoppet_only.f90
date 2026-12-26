module lhagrid_source
  use hoppet_lhagrid
  implicit none
  type(lhagrid_pdf) :: pdf
contains
  subroutine from_lhagrid(x, Q, res)
    real(kind(1.0d0)), intent(in)  :: x, Q
    real(kind(1.0d0)), intent(out) :: res(*)
    call pdf%eval(x, Q**2, res(1:13))
  end subroutine from_lhagrid
end module lhagrid_source

!! Read a PDF set with hoppet alone; this program is not linked to LHAPDF.
!!   read_hoppet_only SET MEMBER FILE
!! writes PDFs from the grid and from a hoppet table to FILE, for
!! compare_hoppet_only. Exit code 3 means that there is no such set or member.
program read_hoppet_only
  use hoppet_table
  use lhagrid_source
  implicit none
  character(len=1000) :: set, arg, file
  type(table_setup)   :: s
  real(dp) :: x(npoints), q(npoints), as(npoints), grid(-6:6,npoints), table(-6:6,npoints)
  integer  :: member, unit, i, n

  call get_command_argument(1, set)
  call get_command_argument(2, arg)
  call get_command_argument(3, file)
  read(arg, *) member
  call pdf%load(trim(set), member)
  if (pdf%status /= 0) then
    print '(a)', pdf%message
    if (pdf%status == lhagrid_err_notfound) stop 3
    error stop 1
  end if

  s%xmin = pdf%x(1)
  s%qmin = pdf%q(1)
  s%qmax = pdf%q(pdf%nq)
  s%mc   = pdf%quark_mass(4)
  s%mb   = pdf%quark_mass(5)
  s%mt   = 2*s%qmax                    ! no top threshold if there is no top PDF
  if (pdf%has_flavour(6)) s%mt = pdf%quark_mass(6)
  s%as0   = pdf%alphas(s%qmin**2)
  s%nloop = max(1, min(4, pdf%order_qcd + 1))

  call random_seed(size=n)
  call random_seed(put=[(20261224 + 7*i, i = 1, n)])
  call random_number(x)
  call random_number(q)
  x = s%xmin*(0.95_dp/s%xmin)**x
  q = s%qmin*(s%qmax/s%qmin)**q
  do i = 1, npoints
    call pdf%eval(x(i), q(i)**2, grid(:,i))
    as(i) = pdf%alphas(q(i)**2)
  end do
  call table_values(s, from_lhagrid, x, q, table)

  open(newunit=unit, file=trim(file), access='stream', form='unformatted', status='replace')
  write(unit) pdf%num_members, s, x, q, as, grid, table
  close(unit)
end program read_hoppet_only
