module gext_c_interface
use, intrinsic :: iso_c_binding
use gext, only : extrapolator_type, init_extrapolator, &
    & free_extrapolator, load_descriptor, guess_c, load_c, dp, &
    & load_xy, guess_xy
implicit none

contains

subroutine c_init_extrapolator(c_extrapolator, q, nocc, error, fitting, eps, c_parallel_transport, c_retract_xy, c_verbose, c_debug) bind(C)
    implicit none
    type(c_ptr), intent(out) :: c_extrapolator
    integer(c_int), value, intent(in) :: q, nocc, fitting
    real(c_double), value, intent(in) :: eps
    integer(c_int), intent(out) :: error
    logical(c_bool), value, intent(in) :: c_parallel_transport, c_retract_xy, c_verbose, c_debug

    type(extrapolator_type), pointer :: extrapolator
    logical :: parallel_transport, retract_xy, verbose, debug

    parallel_transport = c_parallel_transport
    retract_xy = c_retract_xy
    verbose = c_verbose
    debug = c_debug

    allocate(extrapolator)

    call init_extrapolator(extrapolator, q, nocc, error, fitting, eps, parallel_transport, retract_xy, verbose, debug)
    c_extrapolator = c_loc(extrapolator)
end subroutine c_init_extrapolator

subroutine c_load_descriptor(c_extrapolator, descriptor, nd, error) bind(C)
    implicit none
    type(c_ptr), intent(inout) :: c_extrapolator
    integer(c_int), value, intent(in) :: nd
    real(c_double), intent(in) :: descriptor(nd)
    integer(c_int), intent(out) :: error

    type(extrapolator_type), pointer :: extrapolator

    call c_f_pointer(c_extrapolator, extrapolator)
    call load_descriptor(extrapolator, descriptor, nd, error)
end subroutine c_load_descriptor

subroutine c_guess_c(c_extrapolator, descriptor, nd, c_c, nbas, nocc, error) bind(C)
    implicit none
    type(c_ptr), intent(inout) :: c_extrapolator
    integer(c_int), value, intent(in) :: nd, nbas, nocc
    real(c_double), intent(in) :: descriptor(nd)
    real(c_double), intent(out) :: c_c(nbas,nocc)
    integer(c_int), intent(out) :: error

    real(dp) :: c(nbas, nocc)

    type(extrapolator_type), pointer :: extrapolator

    call c_f_pointer(c_extrapolator, extrapolator)
    call guess_c(extrapolator, descriptor, nd, c, nbas, nocc, error)
    c_c = c
end subroutine c_guess_c

subroutine c_load_c(c_extrapolator, c, nbas, nocc, error) bind(C)
    implicit none
    type(c_ptr), intent(inout) :: c_extrapolator
    integer(c_int), value, intent(in) :: nbas, nocc
    real(c_double), intent(in) :: c(nbas,nocc)
    integer(c_int), intent(out) :: error

    type(extrapolator_type), pointer :: extrapolator

    call c_f_pointer(c_extrapolator, extrapolator)
    call load_c(extrapolator, c, nbas, nocc, error)
end subroutine c_load_c

subroutine c_load_xy(c_extrapolator, c, nbas, nocc, xy, error) bind(C)
    implicit none
    type(c_ptr), intent(inout) :: c_extrapolator
    integer(c_int), value, intent(in) :: nbas, nocc
    real(c_double), intent(in) :: c(nbas,nbas), xy((nbas-nocc)*nocc*2)
    integer(c_int), intent(out) :: error

    type(extrapolator_type), pointer :: extrapolator

    call c_f_pointer(c_extrapolator, extrapolator)
    call load_xy(extrapolator, c, nbas, nocc, xy, error)
end subroutine c_load_xy

subroutine c_guess_xy(c_extrapolator, descriptor, nd, c, nbas, nocc, xy, error) bind(C)
    implicit none
    type(c_ptr), intent(inout) :: c_extrapolator
    integer(c_int), value, intent(in) :: nd, nbas, nocc
    real(c_double), intent(in) :: descriptor(nd), c(nbas,nbas)
    real(c_double), intent(out) :: xy((nbas-nocc)*nocc*2)
    integer(c_int), intent(out) :: error

    type(extrapolator_type), pointer :: extrapolator

    call c_f_pointer(c_extrapolator, extrapolator)
    call guess_xy(extrapolator, descriptor, nd, c, nbas, nocc, xy, error)
end subroutine c_guess_xy

subroutine c_free_extrapolator(c_extrapolator, error) bind(C)
    implicit none
    type(c_ptr), intent(inout) :: c_extrapolator
    integer(c_int), intent(out) :: error

    type(extrapolator_type), pointer :: extrapolator

    call c_f_pointer(c_extrapolator, extrapolator)

    call free_extrapolator(extrapolator, error)
    deallocate(extrapolator)
end subroutine c_free_extrapolator

end module gext_c_interface
