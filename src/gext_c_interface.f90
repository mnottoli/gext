module extrapolator_mod
  use iso_c_binding
  implicit none

  type, bind(C) :: extrapolator_type
     ! pointer or integer to manage internal data (opaque type)
     type(c_ptr) :: data = c_null_ptr
  end type extrapolator_type

contains

  subroutine init_c(extrapolator, q, nocc, nbas, fitting, error) bind(C, name="init_c")
    import :: c_int
    type(extrapolator_type), intent(out) :: extrapolator
    integer(c_int), value :: q, nocc, nbas
    integer(c_int), value, optional :: fitting
    integer(c_int), intent(out) :: error

    ! Call your original Fortran init
    call init(extrapolator, q, nocc, nbas, fitting, error)
  end subroutine

  subroutine extrapolate_c(extrapolator, descriptor, guess_c, nd, error) bind(C, name="extrapolate_c")
    import :: c_int, c_double
    type(extrapolator_type), intent(inout) :: extrapolator
    integer(c_int), value :: nd
    real(c_double), intent(in) :: descriptor(nd)
    real(c_double), intent(out) :: guess_c(*)
    integer(c_int), intent(out) :: error

    call extrapolate(extrapolator, descriptor, guess_c, nd, error)
  end subroutine

  subroutine load_data_c(extrapolator, descriptor, c, nd, error) bind(C, name="load_data_c")
    import :: c_int, c_double
    type(extrapolator_type), intent(inout) :: extrapolator
    integer(c_int), value :: nd
    real(c_double), intent(in) :: descriptor(nd)
    real(c_double), intent(in) :: c(*)
    integer(c_int), intent(out) :: error

    call load_data(extrapolator, descriptor, c, nd, error)
  end subroutine

  subroutine free_c(extrapolator, error) bind(C, name="free_c")
    import :: c_int
    type(extrapolator_type), intent(inout) :: extrapolator
    integer(c_int), intent(out) :: error

    call free(extrapolator, error)
  end subroutine

end module
