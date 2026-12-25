!! C bindings of hoppet_lhagrid; documented in hoppet_lhagrid.h
module hoppet_lhagrid_c
  use, intrinsic :: iso_c_binding
  use hoppet_lhagrid
  implicit none

contains

  recursive function to_fortran(s) result(f)
    character(kind=c_char), intent(in) :: s(*)
    character(len=:), allocatable :: f
    integer :: i, n
    n = 0
    do while (s(n+1) /= c_null_char)
      n = n + 1
    end do
    allocate(character(len=n) :: f)
    do i = 1, n
      f(i:i) = s(i)
    end do
  end function to_fortran

  !! copy, truncated to the size of the buffer; returns the full length
  recursive integer(c_int) function to_c(f, buf, buflen) result(n)
    character(len=*),       intent(in)  :: f
    integer(c_int),         intent(in)  :: buflen
    character(kind=c_char), intent(out) :: buf(*)
    integer :: i, m
    n = len(f)
    if (buflen <= 0) return
    m = min(int(n), int(buflen) - 1)
    do i = 1, m
      buf(i) = f(i:i)
    end do
    buf(m+1) = c_null_char
  end function to_c

  recursive function get(h) result(pdf)
    type(c_ptr), intent(in) :: h
    type(lhagrid_pdf), pointer :: pdf
    call c_f_pointer(h, pdf)
  end function get

  recursive integer(c_int) function c_data_path(buf, buflen) bind(c, name='hoppet_lhagrid_data_path')
    character(kind=c_char), intent(out) :: buf(*)
    integer(c_int), value :: buflen
    c_data_path = to_c(lhagrid_data_path(), buf, buflen)
  end function c_data_path

  recursive type(c_ptr) function c_open(name, member) result(h) bind(c, name='hoppet_lhagrid_open')
    character(kind=c_char), intent(in) :: name(*)
    integer(c_int), value :: member
    type(lhagrid_pdf), pointer :: pdf
    allocate(pdf)
    call lhagrid_load(pdf, to_fortran(name), int(member))
    h = c_loc(pdf)
  end function c_open

  recursive subroutine c_close(h) bind(c, name='hoppet_lhagrid_close')
    type(c_ptr), value :: h
    type(lhagrid_pdf), pointer :: pdf
    if (.not. c_associated(h)) return
    pdf => get(h)
    deallocate(pdf)
  end subroutine c_close

  recursive integer(c_int) function c_status(h) bind(c, name='hoppet_lhagrid_status')
    type(c_ptr), value :: h
    type(lhagrid_pdf), pointer :: pdf
    pdf => get(h)
    c_status = pdf%status
  end function c_status

  recursive integer(c_int) function c_message(h, buf, buflen) bind(c, name='hoppet_lhagrid_message')
    type(c_ptr), value :: h
    character(kind=c_char), intent(out) :: buf(*)
    integer(c_int), value :: buflen
    type(lhagrid_pdf), pointer :: pdf
    pdf => get(h)
    c_message = to_c(pdf%message, buf, buflen)
  end function c_message

  recursive subroutine c_eval(h, x, q2, res) bind(c, name='hoppet_lhagrid_eval')
    type(c_ptr), value :: h
    real(c_double), value :: x, q2
    real(c_double), intent(out) :: res(13)
    type(lhagrid_pdf), pointer :: pdf
    pdf => get(h)
    call lhagrid_eval(pdf, x, q2, res)
  end subroutine c_eval

  recursive real(c_double) function c_eval_pid(h, id, x, q2) bind(c, name='hoppet_lhagrid_eval_pid')
    type(c_ptr), value :: h
    integer(c_int), value :: id
    real(c_double), value :: x, q2
    type(lhagrid_pdf), pointer :: pdf
    pdf => get(h)
    c_eval_pid = lhagrid_eval_pid(pdf, int(id), x, q2)
  end function c_eval_pid

  recursive real(c_double) function c_alphas(h, q2) bind(c, name='hoppet_lhagrid_alphas')
    type(c_ptr), value :: h
    real(c_double), value :: q2
    type(lhagrid_pdf), pointer :: pdf
    pdf => get(h)
    c_alphas = lhagrid_alphas(pdf, q2)
  end function c_alphas

  recursive integer(c_int) function c_has_alphas(h) bind(c, name='hoppet_lhagrid_has_alphas')
    type(c_ptr), value :: h
    type(lhagrid_pdf), pointer :: pdf
    pdf => get(h)
    c_has_alphas = merge(1, 0, lhagrid_has_alphas(pdf))
  end function c_has_alphas

  recursive integer(c_int) function c_has_flavour(h, id) bind(c, name='hoppet_lhagrid_has_flavour')
    type(c_ptr), value :: h
    integer(c_int), value :: id
    type(lhagrid_pdf), pointer :: pdf
    pdf => get(h)
    c_has_flavour = merge(1, 0, lhagrid_has_flavour(pdf, int(id)))
  end function c_has_flavour

  recursive real(c_double) function c_quark_mass(h, id) bind(c, name='hoppet_lhagrid_quark_mass')
    type(c_ptr), value :: h
    integer(c_int), value :: id
    type(lhagrid_pdf), pointer :: pdf
    pdf => get(h)
    c_quark_mass = lhagrid_quark_mass(pdf, int(id))
  end function c_quark_mass

  recursive integer(c_int) function c_get_string(h, key, buf, buflen) result(n) bind(c, name='hoppet_lhagrid_get_string')
    type(c_ptr), value :: h
    character(kind=c_char), intent(in)  :: key(*)
    character(kind=c_char), intent(out) :: buf(*)
    integer(c_int), value :: buflen
    type(lhagrid_pdf), pointer :: pdf
    character(len=:), allocatable :: s
    logical :: found
    pdf => get(h)
    s = lhagrid_get_string(pdf, to_fortran(key), '', found)
    n = -1
    if (found) n = to_c(s, buf, buflen)
  end function c_get_string

  recursive integer(c_int) function c_get_real(h, key, val) result(ok) bind(c, name='hoppet_lhagrid_get_real')
    type(c_ptr), value :: h
    character(kind=c_char), intent(in) :: key(*)
    real(c_double), intent(inout) :: val
    type(lhagrid_pdf), pointer :: pdf
    logical :: found
    pdf => get(h)
    val = lhagrid_get_real(pdf, to_fortran(key), val, found)
    ok  = merge(1, 0, found)
  end function c_get_real

  recursive subroutine c_grid_size(h, nx, nq, nfl) bind(c, name='hoppet_lhagrid_grid_size')
    type(c_ptr), value :: h
    integer(c_int), intent(out) :: nx, nq, nfl
    type(lhagrid_pdf), pointer :: pdf
    pdf => get(h)
    nx  = pdf%nx
    nq  = pdf%nq
    nfl = pdf%nfl
  end subroutine c_grid_size

  recursive subroutine c_grid_knots(h, x, q, pid) bind(c, name='hoppet_lhagrid_grid_knots')
    type(c_ptr), value :: h
    real(c_double), intent(out) :: x(*), q(*)
    integer(c_int), intent(out) :: pid(*)
    type(lhagrid_pdf), pointer :: pdf
    pdf => get(h)
    if (pdf%status /= 0) return
    x(1:pdf%nx)    = pdf%x
    q(1:pdf%nq)    = pdf%q
    pid(1:pdf%nfl) = pdf%pid
  end subroutine c_grid_knots

  !------------------------- whole sets -------------------------

  recursive function get_set(h) result(set)
    type(c_ptr), intent(in) :: h
    type(lhagrid_set), pointer :: set
    call c_f_pointer(h, set)
  end function get_set

  recursive type(c_ptr) function c_set_open(name) result(h) bind(c, name='hoppet_lhagrid_set_open')
    character(kind=c_char), intent(in) :: name(*)
    type(lhagrid_set), pointer :: set
    allocate(set)
    call lhagrid_set_load(set, to_fortran(name))
    h = c_loc(set)
  end function c_set_open

  recursive type(c_ptr) function c_set_open_info(name) result(h) bind(c, name='hoppet_lhagrid_set_open_info')
    character(kind=c_char), intent(in) :: name(*)
    type(lhagrid_set), pointer :: set
    allocate(set)
    call lhagrid_set_load_info(set, to_fortran(name))
    h = c_loc(set)
  end function c_set_open_info

  recursive integer(c_int64_t) function c_set_grid_size(h) bind(c, name='hoppet_lhagrid_set_grid_size')
    type(c_ptr), value :: h
    type(lhagrid_set), pointer :: set
    set => get_set(h)
    c_set_grid_size = lhagrid_set_grid_size(set)
  end function c_set_grid_size

  recursive integer(c_int) function c_set_fill(h, memory) bind(c, name='hoppet_lhagrid_set_fill')
    type(c_ptr), value :: h, memory
    type(lhagrid_set), pointer :: set
    real(c_double), pointer, contiguous :: c(:)
    set => get_set(h)
    call c_f_pointer(memory, c, [lhagrid_set_grid_size(set)])
    call lhagrid_set_fill(set, c)
    c_set_fill = set%status
  end function c_set_fill

  recursive subroutine c_set_use_grid(h, memory) bind(c, name='hoppet_lhagrid_set_use_grid')
    type(c_ptr), value :: h, memory
    type(lhagrid_set), pointer :: set
    real(c_double), pointer, contiguous :: c(:)
    set => get_set(h)
    call c_f_pointer(memory, c, [lhagrid_set_grid_size(set)])
    call lhagrid_set_use_grid(set, c)
  end subroutine c_set_use_grid

  recursive subroutine c_set_close(h) bind(c, name='hoppet_lhagrid_set_close')
    type(c_ptr), value :: h
    type(lhagrid_set), pointer :: set
    if (.not. c_associated(h)) return
    set => get_set(h)
    deallocate(set)
  end subroutine c_set_close

  recursive integer(c_int) function c_set_status(h) bind(c, name='hoppet_lhagrid_set_status')
    type(c_ptr), value :: h
    type(lhagrid_set), pointer :: set
    set => get_set(h)
    c_set_status = set%status
  end function c_set_status

  recursive integer(c_int) function c_set_message(h, buf, buflen) bind(c, name='hoppet_lhagrid_set_message')
    type(c_ptr), value :: h
    character(kind=c_char), intent(out) :: buf(*)
    integer(c_int), value :: buflen
    type(lhagrid_set), pointer :: set
    set => get_set(h)
    c_set_message = to_c(set%message, buf, buflen)
  end function c_set_message

  recursive integer(c_int) function c_set_size(h) bind(c, name='hoppet_lhagrid_set_size')
    type(c_ptr), value :: h
    type(lhagrid_set), pointer :: set
    set => get_set(h)
    c_set_size = set%size
  end function c_set_size

  recursive type(c_ptr) function c_set_member(h, member) result(m) bind(c, name='hoppet_lhagrid_set_member')
    type(c_ptr), value :: h
    integer(c_int), value :: member
    type(lhagrid_set), pointer :: set
    set => get_set(h)
    m = c_null_ptr
    if (member >= 0 .and. member < set%size) m = c_loc(set%members(member))
  end function c_set_member

  recursive subroutine c_set_eval_pid(h, id, x, q2, res) bind(c, name='hoppet_lhagrid_set_eval_pid')
    type(c_ptr), value :: h
    integer(c_int), value :: id
    real(c_double), value :: x, q2
    real(c_double), intent(out) :: res(*)
    type(lhagrid_set), pointer :: set
    set => get_set(h)
    call lhagrid_set_eval_pid(set, int(id), x, q2, res(1:set%size))
  end subroutine c_set_eval_pid

  recursive real(c_double) function c_set_eval_member_pid(h, member, id, x, q2) bind(c, name='hoppet_lhagrid_set_eval_member_pid')
    type(c_ptr), value :: h
    integer(c_int), value :: member, id
    real(c_double), value :: x, q2
    type(lhagrid_set), pointer :: set
    set => get_set(h)
    c_set_eval_member_pid = lhagrid_set_eval_member_pid(set, int(member), int(id), x, q2)
  end function c_set_eval_member_pid

  !------------------------- cache for a set -------------------------

  recursive function get_cache(h) result(cache)
    type(c_ptr), intent(in) :: h
    type(lhagrid_cache), pointer :: cache
    call c_f_pointer(h, cache)
  end function get_cache

  recursive type(c_ptr) function c_cache_open(set, npoints) result(h) bind(c, name='hoppet_lhagrid_cache_open')
    type(c_ptr), value :: set
    integer(c_int), value :: npoints
    type(lhagrid_cache), pointer :: cache
    type(lhagrid_set),   pointer :: s
    s => get_set(set)
    allocate(cache)
    call lhagrid_cache_init(cache, s, int(npoints))
    h = c_loc(cache)
  end function c_cache_open

  recursive subroutine c_cache_close(h) bind(c, name='hoppet_lhagrid_cache_close')
    type(c_ptr), value :: h
    type(lhagrid_cache), pointer :: cache
    if (.not. c_associated(h)) return
    cache => get_cache(h)
    deallocate(cache)
  end subroutine c_cache_close

  recursive real(c_double) function c_cache_eval_pid(h, member, id, x, q2) bind(c, name='hoppet_lhagrid_cache_eval_pid')
    type(c_ptr), value :: h
    integer(c_int), value :: member, id
    real(c_double), value :: x, q2
    type(lhagrid_cache), pointer :: cache
    call c_f_pointer(h, cache)         ! not get_cache: called very often
    c_cache_eval_pid = lhagrid_cache_eval_pid(cache, int(member), int(id), x, q2)
  end function c_cache_eval_pid

  recursive real(c_double) function c_cache_alphas(h, member, q2) bind(c, name='hoppet_lhagrid_cache_alphas')
    type(c_ptr), value :: h
    integer(c_int), value :: member
    real(c_double), value :: q2
    type(lhagrid_cache), pointer :: cache
    call c_f_pointer(h, cache)         ! not get_cache: called very often
    c_cache_alphas = lhagrid_cache_alphas(cache, int(member), q2)
  end function c_cache_alphas

end module hoppet_lhagrid_c
