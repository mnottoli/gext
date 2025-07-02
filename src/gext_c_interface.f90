module gext_c_interface
use, intrinsic :: iso_c_binding
use gext, only : extrapolator_type, init_extrapolator, &
    & free_extrapolator, guess_c, load_c, dp
implicit none

contains

subroutine c_test(c_extrapolator) bind(C)
    implicit none
    type(c_ptr), intent(inout) :: c_extrapolator
    type(extrapolator_type), pointer :: extrapolator
    call c_f_pointer(c_extrapolator, extrapolator)
end subroutine c_test

subroutine c_init_extrapolator(c_extrapolator, q, fitting, eps, error) bind(C)
    implicit none
    type(c_ptr), intent(out) :: c_extrapolator
    integer(c_int), value, intent(in) :: q
    integer(c_int), value, intent(in) :: fitting
    real(c_double), value, intent(in) :: eps
    integer(c_int), intent(out) :: error

    type(extrapolator_type), pointer :: extrapolator

    allocate(extrapolator)

    call init_extrapolator(extrapolator, q, fitting, eps, error)
    c_extrapolator = c_loc(extrapolator)
end subroutine c_init_extrapolator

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

subroutine c_load_c(c_extrapolator, descriptor, nd, c, nbas, nocc, error) bind(C)
    implicit none
    type(c_ptr), intent(inout) :: c_extrapolator
    integer(c_int), value, intent(in) :: nd, nbas, nocc
    real(c_double), intent(in) :: descriptor(nd)
    real(c_double), intent(in) :: c(nbas,nocc)
    integer(c_int), intent(out) :: error

    type(extrapolator_type), pointer :: extrapolator

    call c_f_pointer(c_extrapolator, extrapolator)
    call load_c(extrapolator, descriptor, nd, c, nbas, nocc, error)
end subroutine c_load_c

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
