module gext

implicit none

integer, parameter :: dp = kind(1.0d0)

type extrapolator_type
!
!   Main buffers.
!
    real(dp), allocatable :: cs(:,:,:)
    real(dp), allocatable :: gammas_hor(:,:,:)
    real(dp), allocatable :: descriptors(:,:)
    real(dp), allocatable :: dxs(:,:,:)
!
!   Information about the tangent.
!
    real(dp), allocatable :: c0(:,:)
    logical :: tangent_set
!
!   Indexes and steps.
!
    integer :: q
    integer :: n
    integer :: last
!
!   Dimensions of matrices.
!
    integer :: nbas
    integer :: nocc
    integer :: nd
!
!   Options.
!
    integer :: fitting
    real(dp) :: eps
    logical :: parallel_transport
    logical :: retract_xy
    logical :: verbose
    logical :: debug
!
end type extrapolator_type

contains

subroutine init_extrapolator(extrapolator,q,nocc,error,fitting, &
        & eps,parallel_transport,retract_xy,verbose,debug)
!
!   Initialize the extrapolator with the input arguments.
!
!       q:         Previous steps used in the extrapolation.
!       nocc:      Number of occupied orbitals.
!       error:     Error flag, zero if normal termination.
!
!   Optional arguments:
!
!       fitting:   Fitting scheme, the possible options are:
!                      0: least square fitting (default)
!                      1: difference fitting
!                      2: quasi time reversible fitting
!       eps:       Regularization (default 1e-4).
!       parallel_transport:
!                  Enables parallel transport when guessing XY.
!       retract_xy:
!                  Retracts the guessed XY to the hyperboloid
!                  (X^2 - Y^2 = 1)
!       verbose:   if true, print more information.
!       debug:     if true, print debug information.
!
    type(extrapolator_type), intent(out) :: extrapolator
    integer, intent(in) :: q, nocc
    integer, intent(in), optional :: fitting
    integer, intent(out) :: error
    real(dp), intent(in), optional :: eps
    logical, intent(in), optional :: parallel_transport, retract_xy, &
        & verbose, debug
!
    logical :: fail
!
    error = 0
!
!   Set the mandatory arguments. Note: nbas and nd are evinced when
!   data is loaded.
!
    extrapolator%q = q
    extrapolator%nocc = nocc
!
!   Set the optional arguments.
!
    extrapolator%fitting = 0
    if (present(fitting)) extrapolator % fitting = fitting
!
    extrapolator%eps = 1d-4
    if (present(eps)) extrapolator % eps = eps
!
    extrapolator%parallel_transport = .false.
    if (present(parallel_transport)) &
        & extrapolator%parallel_transport = parallel_transport
!
    extrapolator%retract_xy = .false.
    if (present(retract_xy)) extrapolator%retract_xy = retract_xy
!
    extrapolator%verbose = .false.
    if (present(verbose)) extrapolator%verbose = verbose
!
    extrapolator%debug = .false.
    if (present(debug)) extrapolator%debug = debug
!
!   Internals.
!
    extrapolator%tangent_set = .false.
    extrapolator%n = 0
!
!   Sanity checks.
!
    fail = .false.
    if (eps.lt.0.0d0) fail = .true.
    if ((fitting.lt.0).or.(fitting.gt.2)) fail = .true.
    if (fail) then
        error = 1
    end if
!
    1 format(X,A18,X,L10)
    2 format(X,A18,X,I10)
    3 format(X,A18,X,D10.3)
    if (extrapolator%verbose) then
        write(6,*)
        write(6,*) "GExt options:"
        write(6,1) "verbose           ", extrapolator%verbose
        write(6,1) "debug             ", extrapolator%debug
        write(6,2) "q                 ", extrapolator%q
        write(6,2) "nocc              ", extrapolator%nocc
        write(6,2) "fitting           ", extrapolator%fitting
        write(6,3) "eps               ", extrapolator%eps
        write(6,1) "parallel_transport", extrapolator%parallel_transport
        write(6,1) "retract_xy        ", extrapolator%retract_xy
        write(6,*)
    end if
!
end subroutine init_extrapolator

subroutine load_descriptor(extrapolator,descriptor,nd,error)
!
!   Given a new descriptor, update the extrapolator. Note: this
!   subroutine tells the extrapolator that a new geometry is being
!   considered and advances the internal counter.
!
    type(extrapolator_type), intent(inout) :: extrapolator
    integer, intent(in) :: nd
    real(dp), intent(in) :: descriptor(nd)
    integer, intent(out) :: error
!
!   Check if the descriptor buffer is allocated.
!
    call memory(extrapolator,0,0,nd,0,error)
    if (error.ne.0) return
!
!   Advance the internal counter.
!
    extrapolator%n = extrapolator%n + 1
!
!   Set the pointer to the new position in the buffers.
!
    extrapolator%last = mod(extrapolator%n-1,extrapolator%q)+1
!
!   Add the new descriptor to the cyclic buffer.
!
    extrapolator%descriptors(:,extrapolator%last) = descriptor
!
end subroutine load_descriptor

subroutine guess_c(extrapolator,target_descriptor,nd,c,nbas,nocc,error)
!
!   Given a new descriptor, get a guess for the coefficient matrix.
!
    type(extrapolator_type), intent(inout) :: extrapolator
    integer, intent(in) :: nd, nbas, nocc
    real(dp), intent(in) :: target_descriptor(nd)
    real(dp), intent(out) :: c(nbas,nocc)
    integer, intent(out) :: error
!
    real(dp), allocatable :: gamma_guess(:,:), coefficients(:)
    integer :: info, q
!
    error = 0
    q = min(extrapolator%n,extrapolator%q)
!
    allocate(gamma_guess(nbas,nocc),coefficients(q),stat=info)
    if (info.ne.0) then
        error = 2
        return
    end if
!
!   Get the coefficients.
!
    call fitting(extrapolator,nd,q,target_descriptor,coefficients,error)
    if (error.ne.0) return
!
!   Assemble the linear combination.
!
    call dgemv("n",nbas*nocc,q,1.0d0,extrapolator%gammas_hor, &
        & nbas*nocc,coefficients,1,0.0d0,gamma_guess,1)
!
!   Map the guess tangent vector back to the manifold.
!
    call grassmann_exp(extrapolator%c0,gamma_guess,c,nbas,nocc,error)
    if (error.ne.0) return
!
    deallocate(gamma_guess,coefficients,stat=info)
    if (info.ne.0) then
        error = 3
        return
    end if
!
end subroutine guess_c

subroutine load_c(extrapolator,c,nbas,nocc,error)
!
!   Given the result of a calculation - coefficient matrix (c) - update
!   the extrapolator. Note: load_descriptor must be called beforehand
!   to set the corresponding descriptor.
!
    type(extrapolator_type), intent(inout) :: extrapolator
    integer, intent(in) :: nbas, nocc
    real(dp), intent(in) :: c(nbas,nocc)
    integer, intent(out) :: error
!
    real(dp), allocatable :: gamma_hor(:,:)
    integer :: info
!
    error = 0
!
    if (.not.(extrapolator%n.gt.0)) then
        error = 4
        return
    end if
!
    call memory(extrapolator,nbas,nocc,0,1,error)
    if (error.ne.0) return
!
    allocate(gamma_hor(nbas,nocc),stat=info)
    if (info.ne.0) then
        error = 5
        return
    end if
!
    if (.not.extrapolator%tangent_set) then
        extrapolator%c0 = c
        extrapolator%tangent_set = .true.
        gamma_hor = 0.0d0
    else
        call grassmann_log(extrapolator%c0,c,gamma_hor,nbas,nocc,error)
        if (error.ne.0) return
    end if
    extrapolator%gammas_hor(:,:,extrapolator%last) = gamma_hor
!
    deallocate(gamma_hor,stat=info)
    if (info.ne.0) then
        error = 6
        return
    end if
!
end subroutine load_c

subroutine load_xy(extrapolator,c,nbas,nocc,xy,error)
!
!   Given the result of a calculation - coefficient matrix (c) and
!   response density (dx) - update the extrapolator.
!
    type(extrapolator_type), intent(inout) :: extrapolator
    integer, intent(in) :: nbas, nocc
    real(dp), intent(in) :: c(nbas,nbas), xy((nbas-nocc)*nocc*2)
    integer, intent(out) :: error
!
    real(dp), allocatable :: dx(:,:), tmp(:,:), lambda(:,:)
    real(dp) :: dev, l
    integer :: i, a, info, second_last, q, last
!
    error = 0
    q = extrapolator%q
    last = extrapolator%last
    second_last = mod(last+q-2,q) + 1
!
    if (.not.(extrapolator%n.gt.0)) then
        error = 7
        return
    end if
!
    allocate(dx(nbas,nbas),tmp(nbas,nbas),lambda(nbas,nbas),stat=info)
    if (info.ne.0) then
        error = 8
        return
    end if
!
!   Check if the coefficient and response density buffers are allocated.
!
    call memory(extrapolator,nbas,nocc,0,2,error)
    if (error.ne.0) return
!
    if (extrapolator%debug) then
        call deviation_xy(xy*sqrt(2.0d0),nocc*(nbas-nocc),dev)
        write(6,*) "Loaded XY, deviation from hyperboloid:", dev
    end if
!
!   Construct the square response density in mo.
!
    dx = 0.0d0
    do i = 1, nocc
        do a = 1, nbas-nocc
            dx(i,a+nocc) = xy(i + (a-1)*(nocc))
            dx(a+nocc,i) = xy(nocc*(nbas-nocc) + i + (a-1)*(nocc))
        end do
    end do
!
!   Convert it to oao.
!
    call to_oao(c,dx,tmp,nbas,error)
    if (error.ne.0) return
    dx = tmp
!
!   Check the phase, and if necessary correct it.
!
    if (extrapolator%n.gt.1) then
!
!       Compute Lambda in oao.
!
        tmp = c
        tmp(:,1:nocc) = - tmp(:,1:nocc)
        call dgemm('n','t',nbas,nbas,nbas,1.0d0,c,nbas, &
            & tmp,nbas,0.0d0,lambda,nbas)
!
!       Compute the trace of DX_n+1 Lambda D_x^T
!
        call dgemm('n','t',nbas,nbas,nbas,1.d0,lambda,nbas, &
            & extrapolator%dxs(:,:,second_last),nbas,0.0d0,tmp,nbas)
        call dgemm('n','n',nbas,nbas,nbas,1.0d0,dx,nbas, &
            & tmp,nbas,0.d0,lambda,nbas)
        l = 0.0d0
        do i = 1, nbas
            l = l + lambda(i,i)
        end do
        l = l*2.0d0
!
!       Check the phase.
!
        if (extrapolator%verbose) write(6,*) "Phase check:", l
        if (l.lt.0.0d0) then
            dx = -dx
        end if
    end if
!
!   Debug
!
    if (extrapolator%debug) then
        call tangent_deviation(dx,c,nbas,nocc,dev,error)
        if (error.ne.0) return
        write(6,*) "Loaded XY, deviation from tangent space:", dev
    end if
!
!   Add the new quantities to the buffers.
!
    extrapolator%dxs(:,:,extrapolator%last) = dx
    if (extrapolator%parallel_transport) &
        & extrapolator%cs(:,:,extrapolator%last) = c
!
    deallocate(dx,tmp,lambda,stat=info)
    if (info.ne.0) then
        error = 9
        return
    end if
!
end subroutine load_xy

subroutine guess_xy(extrapolator,target_descriptor,nd,c,nbas,nocc,xy, &
        & error)
!
!   Given a new descriptor, get a guess for the coefficient matrix.
!
    type(extrapolator_type), intent(inout) :: extrapolator
    integer, intent(in) :: nd, nbas, nocc
    real(dp), intent(in) :: target_descriptor(nd)
    real(dp), intent(in) :: c(nbas,nbas)
    real(dp), intent(out) :: xy((nbas-nocc)*nocc*2)
    integer, intent(out) :: error
!
    real(dp), allocatable :: dx_guess(:,:), tmp(:,:), coefficients(:), &
        & tmp_xy(:)
    integer :: info, i, a, q
    real(dp) :: dev
!
    error = 0
    q = min(extrapolator%n,extrapolator%q)
!
    allocate(dx_guess(nbas,nbas),tmp(nbas,nbas),coefficients(q), &
        & stat=info)
    if (info.ne.0) then
        error = 10
        return
    end if
!
!   Get the coefficients.
!
    call fitting(extrapolator,nd,q,target_descriptor,coefficients,error)
    if (error.ne.0) return
!
!   Assemble the linear combination.
!
    if (.not.extrapolator%parallel_transport) then
        call dgemv("n",nbas*nbas,q,1.0d0,extrapolator%dxs, &
            & nbas*nbas,coefficients,1,0.0d0,dx_guess,1)
    else
        dx_guess = 0.0d0
        do i = 1, q
            call parallel_transport(extrapolator%cs(:,:,i),c, &
                & extrapolator%dxs(:,:,i),tmp,nbas,nocc,error)
            if (error.ne.0) return
            dx_guess = dx_guess + coefficients(i)*tmp
        end do
    end if
    if (extrapolator%verbose) then
        call tangent_deviation(dx_guess,c,nbas,nocc,dev,error)
        if (error.ne.0) return
        write(6,*) "Guessed XY, deviation from tangent space:", dev
    end if
!
!   Convert to MO.
!
    call to_mo(c,dx_guess,tmp,nbas,error)
    if (error.ne.0) return
    dx_guess = tmp
!
!   Put back into the v = (vec(X) vec(Y))
!
    do i = 1, nocc
        do a = 1, nbas-nocc
            xy(i + (a-1)*(nocc)) = dx_guess(i,a+nocc)
            xy(nocc*(nbas-nocc) + i + (a-1)*(nocc)) = dx_guess(a+nocc,i)
        end do
    end do
!
!   If required, retract to the hyperboloid X^2 + Y^2 = 1.
!
    xy = xy*sqrt(2.0d0)
    if (extrapolator%retract_xy) then
        allocate(tmp_xy(nocc*(nbas-nocc)*2),stat=info)
        if (info.ne.0) then
            error = 11
            return
        end if
        call retraction_xy(xy,nocc*(nbas-nocc),tmp_xy)
        xy = tmp_xy
        deallocate(tmp_xy,stat=info)
        if (info.ne.0) then
            error = 12
            return
        end if
    end if
    if (extrapolator%verbose) then
        call deviation_xy(xy,nocc*(nbas-nocc),dev)
        write(6,*) "Guessed XY, deviation from hyperboloid:", dev
    end if
    xy = xy/sqrt(2.0d0)
!
    deallocate(dx_guess,tmp,stat=info)
    if (info.ne.0) then
        error = 13
        return
    end if
!
end subroutine guess_xy

subroutine free_extrapolator(extrapolator,error)
!
!   Free the extrapolator data.
!
    type(extrapolator_type), intent(inout) :: extrapolator
    integer, intent(out) :: error
!
    integer :: info
!
    if (allocated(extrapolator%descriptors)) then
        deallocate(extrapolator%descriptors,stat=info)
        if (info.ne.0) then
            error = 14
            return
        end if
    end if
    if (allocated(extrapolator%gammas_hor)) then
        deallocate(extrapolator%gammas_hor,stat=info)
        if (info.ne.0) then
            error = 15
            return
        end if
    end if
    if (allocated(extrapolator%c0)) then
        deallocate(extrapolator%c0,stat=info)
        if (info.ne.0) then
            error = 16
            return
        end if
    end if
!
end subroutine free_extrapolator

! Utilities

subroutine square_to_lt(square,lt,n)
!
!   Given a symmetric square matrix, assemble the lower triangular.
!
    integer, intent(in) :: n
    real(dp), intent(in) :: square(n,n)
    real(dp), intent(out) :: lt(n*(n+1)/2)
!
    integer :: ij, i, j
!
    lt = 0.0d0
    ij = 0
    do i = 1, n
        do j = 1, i
            ij = ij + 1
            lt(ij) = square(j,i)
        end do
    end do
!
end subroutine square_to_lt

subroutine lt_to_square(lt,square,n)
!
!   Given a lower triangular matrix, assemble the square symmetric.
!
    integer, intent(in) :: n
    real(dp), intent(in) :: lt(n*(n+1)/2)
    real(dp), intent(out) :: square(n,n)
!
    integer ij, i, j
!
    square = 0.0d0
    ij = 0
    do i = 1, n
        do j = 1, i
            ij = ij + 1
            square(i,j) = lt(ij)
            if (i.ne.j) square(j,i) = lt(ij)
        end do
    end do
!
end subroutine lt_to_square

subroutine get_sqrt_overlap(ovlp,sqrt_ovlp,nbas,error)
!
!   Compute the square root of the overlap.
!
    integer, intent(in) :: nbas
    real(dp), intent(out) :: sqrt_ovlp(nbas,nbas)
    real(dp), intent(in) :: ovlp(nbas,nbas)
    integer, intent(out) :: error
!
    real(dp), allocatable :: eigval(:), wor(:), tmp(:,:)
    integer, allocatable :: iwor(:)
    integer :: lwor, liwor, info, i, j
!
    error = 0
!
    allocate(eigval(nbas),tmp(nbas,nbas),wor(1),iwor(1),stat=info)
    if (info.ne.0) then
        error = 17
        return
    end if
!
    eigval = 0.0d0
!
    lwor = -1
    liwor = -1
    call dsyevd('V','U',nbas,ovlp,nbas,eigval,wor,lwor,iwor,liwor,info)
    if (info.ne.0) then
        error = 18
        return
    end if
!
    lwor = int(wor(1))
    liwor = iwor(1)
    deallocate(wor,iwor,stat=info)
    if (info.ne.0) then
        error = 19
        return
    end if
!
    allocate(wor(lwor),iwor(liwor),stat=info)
    if (info.ne.0) then
        error = 20
        return
    end if
!
    eigval = 0.0d0
!
    call dsyevd('V','U',nbas,ovlp,nbas,eigval,wor,lwor,iwor,liwor,info)
    if (info.ne.0) then
        error = 21
        return
    end if
!
    do i = 1, nbas
      eigval(i) = sqrt(eigval(i))
    end do
!
    do i = 1, nbas
      do j = 1, nbas
        tmp(j,i) = ovlp(j,i)*eigval(i)
      end do
    end do
!
    call dgemm('n','t',nbas,nbas,nbas,1.0d0,tmp,nbas,ovlp,nbas,0.0d0, &
      & sqrt_ovlp,nbas)
!
    deallocate(wor,iwor,eigval,tmp,stat=info)
    if (info.ne.0) then
        error = 22
        return
    end if
!
end subroutine get_sqrt_overlap

! Internal functions

subroutine to_oao(c,d_mo,d_oao,nbas,error)
    integer, intent(in) :: nbas
    real(dp), intent(in) :: c(nbas,nbas), d_mo(nbas,nbas)
    real(dp), intent(out) :: d_oao(nbas,nbas)
    integer, intent(out) :: error
!
    real(dp), allocatable :: tmp(:,:)
    integer :: info
!
    allocate(tmp(nbas,nbas),stat=info)
    if (info.ne.0) then
        error = 23
        return
    end if
!
    call dgemm("n","t",nbas,nbas,nbas,1.0d0,d_mo,nbas,c,nbas,0.0d0, &
        & tmp,nbas)
    call dgemm("n","n",nbas,nbas,nbas,1.0d0,c,nbas,tmp,nbas,0.0d0, &
        & d_oao,nbas)
!
    deallocate(tmp,stat=info)
    if (info.ne.0) then
        error = 24
        return
    end if
end subroutine to_oao

subroutine to_mo(c,d_oao,d_mo,nbas,error)
    integer, intent(in) :: nbas
    real(dp), intent(in) :: c(nbas,nbas), d_oao(nbas,nbas)
    real(dp), intent(out) :: d_mo(nbas,nbas)
    integer, intent(out) :: error
!
    real(dp), allocatable :: tmp(:,:)
    integer :: info
!
    allocate(tmp(nbas,nbas),stat=info)
    if (info.ne.0) then
        error = 25
        return
    end if
!
    call dgemm("n","n",nbas,nbas,nbas,1.0d0,d_oao,nbas,c,nbas,0.0d0, &
        & tmp,nbas)
    call dgemm("t","n",nbas,nbas,nbas,1.0d0,c,nbas,tmp,nbas,0.0d0, &
        & d_mo,nbas)
!
    deallocate(tmp,stat=info)
    if (info.ne.0) then
        error = 26
        return
    end if
end subroutine to_mo

subroutine memory(extrapolator,nbas,nocc,nd,mode,error)
!
!   Check if the memory is allocated and if not, allocate it.
!   mode: kind of extrapolation:
!            0: descriptors
!            1: coefficients
!            2: perturbed density
!
    type(extrapolator_type), intent(inout) :: extrapolator
    integer, intent(in) :: nbas, nocc, nd
    integer, intent(out) :: error
    integer, intent(in) :: mode
!
    integer :: info
!
    error = 0
!
!   Check if the mode is supported.
!
    if ((mode.lt.0).or.(mode.gt.2)) then
        error = 27
        return
    end if
!
!   Allocate the descriptors.
!
    if (mode.eq.0) then
        if (.not.allocated(extrapolator%descriptors)) then
            allocate(extrapolator%descriptors(nd,extrapolator%q), &
                & stat=info)
            if (info.ne.0) then
                error = 28
                return
            end if
        end if
    end if
!
!   Allocate the tangent vectors and the reference coefficient matrix.
!
    if (mode.eq.1) then
        if (.not.allocated(extrapolator%gammas_hor)) then
            allocate(extrapolator%gammas_hor(nbas,nocc, &
                & extrapolator%q),extrapolator%c0(nbas,nocc),stat=info)
            if (info.ne.0) then
                error = 29
                return
            end if
        end if
    end if
!
!   Allocate the coefficients and the response densities.
!
    if (mode.eq.2) then
        if (extrapolator%parallel_transport) then
            if (.not.allocated(extrapolator%cs)) then
                allocate(extrapolator%cs(nbas,nbas,extrapolator%q), &
                    & stat=info)
                if (info.ne.0) then
                    error = 30
                    return
                end if
            end if
        end if
        if (.not.allocated(extrapolator%dxs)) then
            allocate(extrapolator%dxs(nbas,nbas,extrapolator%q), &
                & stat=info)
            if (info.ne.0) then
                error = 31
                return
            end if
        end if
    end if
!
end subroutine memory

subroutine tr_fitting(descriptors,nd,q,target_descriptor,eps, &
        & coefficients,last,error)
    integer, intent(in) :: nd, q, last
    real(dp), intent(in) :: descriptors(nd, q), target_descriptor(nd), &
        & eps
    real(dp), intent(out) :: coefficients(q)
    integer, intent(out) :: error
!
    real(dp), allocatable :: tr_descriptors(:,:), tr_target(:), &
        & tr_coefficients(:)
    integer :: info, i, jp, jm, ntr, first
!
    if (mod(q,2).eq.0) then
        ntr = q/2
    else
        ntr = (q-1)/2
    end if
!
    first = mod(last,q) + 1
!
    allocate(tr_descriptors(nd,ntr),tr_target(nd), &
        & tr_coefficients(ntr),stat=info)
    if (info.ne.0) then
        error = 32
        return
    end if
!
    do i = 1, ntr
        jp = mod(last+i,q) + 1
        jm = mod(last-i+q,q) + 1
        tr_descriptors(:,i) = descriptors(:,jp) + descriptors(:,jm)
    end do
!
    tr_target = target_descriptor + descriptors(:,first)
!
!   Call the normal least square fitting using the time reversible
!   quantities.
!
    call ls_fitting(tr_descriptors,nd,ntr,tr_target,eps, &
        & tr_coefficients,error)
!
!   Put back the coefficients where they should be.
!
    coefficients = 0.0d0
    do i = 1, ntr
        jp = mod(last+i,q) + 1
        jm = mod(last-i+q,q) + 1
        coefficients(jp) = coefficients(jp) + tr_coefficients(i)
        coefficients(jm) = coefficients(jm) + tr_coefficients(i)
    end do
    coefficients(first) = -1.0d0
!
    deallocate(tr_descriptors,tr_target,tr_coefficients,stat=info)
    if (info.ne.0) then
        error = 33
        return
    end if
!
end subroutine tr_fitting

subroutine diff_fitting(descriptors,nd,q,target_descriptor,eps, &
        & coefficients,last,error)
    integer, intent(in) :: nd, q, last
    real(dp), intent(in) :: descriptors(nd, q), target_descriptor(nd), &
        & eps
    real(dp), intent(out) :: coefficients(q)
    integer, intent(out) :: error
!
    real(dp), allocatable :: diff_descriptors(:,:), diff_target(:), &
        & diff_coefficients(:)
    integer :: info, i, j
!
    allocate(diff_descriptors(nd,q-1),diff_target(nd), &
        & diff_coefficients(q-1),stat=info)
    if (info.ne.0) then
        error = 34
        return
    end if
!
!   Compute the difference between the descriptor and the reference.
!
    do i = 1, q - 1
        j = mod(i+last-1,q) + 1
        diff_descriptors(:,i) = descriptors(:,j) - descriptors(:,last)
    end do
    diff_target = target_descriptor - descriptors(:,last)
!
!   Call the normal least square fitting using the diff quantities.
!
    call ls_fitting(diff_descriptors,nd,q-1, &
        & diff_target,eps,diff_coefficients,error)
!
!   Put back the coefficients where they should be.
!
    do i = 1, q - 1
        j = mod(i+last-1,q) + 1
        coefficients(j) = diff_coefficients(i)
    end do
    coefficients(last) = 1.0d0 - sum(diff_coefficients)
!
    deallocate(diff_descriptors,diff_target,diff_coefficients,stat=info)
    if (info.ne.0) then
        error = 35
        return
    end if
!
end subroutine diff_fitting

subroutine fitting(extrapolator,nd,q,target_descriptor,coefficients, &
        & error)
    type(extrapolator_type), intent(in) :: extrapolator
    integer, intent(in) :: nd, q
    real(dp), intent(in) :: target_descriptor(nd)
    real(dp), intent(out) :: coefficients(q)
    integer, intent(out) :: error
!
    real(dp), allocatable :: test_descriptor(:)
    real(dp) :: dev, xx(1) = 0.0d0, dlange
    integer :: info
!
    error = 0
    if (extrapolator%fitting.eq.0) then
        if (q.lt.1) then
            error = 36
            return
        end if
        call ls_fitting(extrapolator%descriptors,nd,q, &
            & target_descriptor,extrapolator%eps,coefficients,&
            & error)
    else if (extrapolator%fitting.eq.1) then
        if (q.lt.2) then
            error = 37
            return
        end if
        call diff_fitting(extrapolator%descriptors,nd,q, &
            & target_descriptor,extrapolator%eps,coefficients,&
            & extrapolator%last,error)
    else if (extrapolator%fitting.eq.2) then
        if (q.lt.2) then
            error = 38
            return
        end if
        call tr_fitting(extrapolator%descriptors,nd,q, &
            & target_descriptor,extrapolator%eps,coefficients,&
            & extrapolator%last,error)
    else
        error = 39
        return
    end if
    if (extrapolator%verbose) write(6,*) "Coefficients:", coefficients
!
!   If required, check the error when fitting the target descriptor.
!
    if (extrapolator%debug) then
!
        allocate(test_descriptor(nd),stat=info)
        if (info.ne.0) then
            error = 40
            return
        end if
!
        call dgemv("n",nd,q,1.0d0,extrapolator%descriptors, &
            & nd,coefficients,1,0.0d0,test_descriptor,1)
!
        test_descriptor = test_descriptor - target_descriptor
        dev = dlange('f',nd,1,test_descriptor,1,xx)
        write(6,*) "Fitting error:", dev
!
        deallocate(test_descriptor,stat=info)
        if (info.ne.0) then
            error = 41
            return
        end if
    end if
!
end subroutine fitting

subroutine ls_fitting(descriptors,nd,q,target_descriptor,eps, &
        & coefficients,error)
!
!   Given a matrix of descriptors of size (nd,q) and a target descriptor
!   of size (nd), find the linear combination that best approximates it.
!   The argument eps sets the Tikhonov regularization. This version
!   uses the lapack dgels, instead of constructing the pseudo-matrix.
!
    integer, intent(in) :: nd, q
    real(dp), intent(in) :: descriptors(nd,q), target_descriptor(nd), &
        & eps
    real(dp), intent(out) :: coefficients(q)
    integer, intent(out) :: error
!
    integer :: i, m_aug, info, lwork
    real(dp), allocatable :: a(:,:), b(:), work(:)
!
    error = 0
    m_aug = nd
    if (eps.ne.0.0d0) m_aug = nd + q
!
    allocate(a(m_aug,q),b(m_aug),stat=info)
    if (info.ne.0) then
        error = 45
        return
    end if
!
    a(1:nd,:) = descriptors
    b(1:nd) = target_descriptor
!
!   If regularized, append eps * I to the matrix and zeros to the RHS.
!
    if (eps.ne.0.0d0) then
        a(nd+1:m_aug, :) = 0.0_dp
        do i = 1, q
            a(nd + i, i) = eps
        end do
        b(nd+1:m_aug) = 0.0_dp
    end if
!
!   Query the optimal workspace size.
!
    lwork = -1
    allocate(work(1),stat=info)
    if (info.ne.0) then
        error = 46
        return
    end if
!
    call dgels("n",m_aug,q,1,a,m_aug,b,m_aug,work,lwork,info)
    if (info.ne.0) then
        error = 47
        return
    end if
!
    lwork = int(work(1))
    deallocate(work,stat=info)
    if (info.ne.0) then
        error = 48
        return
    end if
    allocate(work(lwork),stat=info)
    if (info.ne.0) then
        error = 49
        return
    end if
!
!   Solve the over-determined linear system.
!
    call dgels("n",m_aug,q,1,a,m_aug,b,m_aug,work,lwork,info)
    if (info.ne.0) then
        error = 50
        return
    end if
    coefficients = b(1:q)
!
    deallocate(a,b,work,stat=info)
    if (info.ne.0) then
        error = 51
        return
    end if
!
end subroutine ls_fitting

subroutine grassmann_log(c0,c,gamma_hor,nbas,nocc,error)
!
!   Given the reference coefficient matrix (c0), compute the Grassmann
!   logarithm (gamma_hor) of a given coefficient matrix (c). The
!   coefficient matrices are Löwdin normalized and of size (nbas,nocc).
!   The result (gamma_hor) is the horizontal lift of the tangent vector
!   (to c0) of size (nbas,nocc).
!
    integer, intent(in) :: nbas, nocc
    real(dp), intent(in) :: c0(nbas,nocc), c(nbas,nocc)
    real(dp), intent(out) :: gamma_hor(nbas,nocc)
    integer, intent(out) :: error
!
    real(dp), allocatable :: z(:,:), w(:,:), iwork(:), svdwork(:), &
        & s(:), u(:,:), vt(:,:)
    integer :: info, i, j, lwork
    real(dp) :: testwork(1)
!
    error = 0
!
    allocate(z(nocc,nbas),w(nbas,nocc),iwork(nocc),s(nocc), &
        & u(nocc,nbas),vt(nocc,nbas),stat=info)
    if (info.ne.0) then
        error = 52
        return
    end if
!
!   Compute z = c^T c0.
!
    call dgemm('t','n',nocc,nocc,nbas,1.0d0,c,nbas,c0,nbas,0.0d0,z,nocc)
!
!   Compute w = c^T - z c0^T.
!
    w = transpose(c)
    call dgemm('n','t',nocc,nbas,nocc,-1.0d0,z,nocc,c0,nbas,1.0d0,w, &
        & nocc)
!
!   Solve z x = w for x.
!
    call dgesv(nocc,nbas,z,nocc,iwork,w,nocc,info)
    if (info.ne.0) then
        error = 53
        return
    end if
!
!   Compute the singular value decomposition of w (w = u s vt).
!
    call dgesvd('s','s',nocc,nbas,w,nocc,s,u,nocc,vt,nocc,testwork,-1, &
        & info)
    lwork = int(testwork(1))
    allocate(svdwork(lwork),stat=info)
    if (info.ne.0) then
        error = 54
        return
    end if
    call dgesvd('s','s',nocc,nbas,w,nocc,s,u,nocc,vt,nocc,svdwork, &
        & lwork,info)
    if (info.ne.0) then
        error = 55
        return
    end if
!
!   Compute arctan(s) v^T.
!
    do j = 1, nbas
        do i = 1, nocc
            vt(i,j) = atan(s(i))*vt(i,j)
        end do
    end do
!
!   Compute z = u arctan(s) vt.
!
    call dgemm('n','n',nocc,nbas,nocc,1.0d0,u,nocc,vt,nocc,0.0d0,z,nocc)
!
!   Compute log(c) = z^T.
!
    gamma_hor = transpose(z)
!
    deallocate(z,w,s,u,vt,iwork,svdwork,stat=info)
    if (info.ne.0) then
        error = 56
        return
    end if
!
end subroutine grassmann_log

subroutine grassmann_exp(c0,gamma_hor,c,nbas,nocc,error)
!
!   Given the reference coefficient matrix (c0), compute the Grassmann
!   exponential (c) of a given horizontal lift (gamma_hor). The
!   coefficient matrices are Löwdin normalized and of size (nbas,nocc).
!   The horizontal lift (gamma_hor) is of size (nbas,nocc).
!
    integer, intent(in) :: nbas, nocc
    real(dp), intent(in) :: c0(nbas,nocc), gamma_hor(nbas,nocc)
    real(dp), intent(out) :: c(nbas,nocc)
    integer, intent(out) :: error
!
    real(dp), allocatable :: s(:), u(:,:), vt(:,:), svdwork(:), tau(:)
    real(dp) :: norm, testwork(1)
    real(dp), parameter :: small = 1.0d-12
    integer :: info, i, j, lwork
!
    error = 0
!
    allocate(s(nocc),u(nbas,nocc),vt(nocc,nocc),stat=info)
    if (info.ne.0) then
        error = 57
        return
    end if
!
!   Compute the singular value decomposition of gamma_hor
!   (gamma_hor = u s vt).
!
    c = gamma_hor
    call dgesvd('s','s',nbas,nocc,c,nbas,s,u,nbas,vt,nocc,testwork,-1, &
        & info)
    lwork = int(testwork(1))
    allocate(svdwork(lwork),stat=info)
    if (info.ne.0) then
        error = 58
        return
    end if
    call dgesvd('s','s',nbas,nocc,c,nbas,s,u,nbas,vt,nocc,svdwork, &
        & lwork,info)
    if (info.ne.0) then
        error = 59
        return
    end if
!
!   exp(c) = c0*v*cos(s) + u*sin(s)
!
!   compute c0*(vt)^t
!
    call dgemm('n','t',nbas,nocc,nocc,1.0d0,c0,nbas,vt,nocc,0.0d0,c, &
        & nbas)
!
!   multiply for cos(s):
!
    do j = 1, nocc
        c(:,j) = cos(s(j))*c(:,j)
    end do
!
!   add u*sin(s)
!
    do j = 1, nocc
        c(:,j) = c(:,j) + sin(s(j))*u(:,j)
    end do
!
!   final multiplication by vt (which is in principle not mandatory)
!
    call dgemm('n','n',nbas,nocc,nocc,1.0d0,c,nbas,vt,nocc,0.0d0,u,nbas)
    c = u
!
!   check that the matrix is indeed orthogonal:
!
    call dgemm('t','n',nocc,nocc,nbas,1.0d0,c,nbas,c,nbas,0.0d0,vt,nocc)
!
    do i = 1, nocc
        vt(i,i) = vt(i,i) - 1.0d0
    end do
!
    norm = 0.0d0
    do i = 1, nocc
        do j = 1, nocc
            norm = max(norm,abs(vt(j,i)))
        end do
    end do
!
    if (norm.gt.small) then
!
!     re-orthogonalize c using the QR decomposition
!
      allocate(tau(nocc),stat=info)
      if (info.ne.0) then
          error = 60
          return
      end if
!
!     compute the qr decomposition. note that u = c.
!
      call dgeqrf(nbas,nocc,u,nbas,tau,svdwork,lwork,info)
      if (info.ne.0) then
          error = 61
          return
      end if
!
!     initialize c to the identity matrix
!
      c = 0.0d0
      do i = 1, nocc
          c(i,i) = 1.0d0
      end do
!
!     extract the orthogonal matrix
!
      call dormqr('l','n',nbas,nocc,nocc,u,nbas,tau,c,nbas,svdwork, &
          & lwork,info)
      if (info.ne.0) then
          error = 62
          return
      end if
      deallocate(tau,stat=info)
      if (info.ne.0) then
          error = 63
          return
      end if
    end if
!
    deallocate(s,u,vt,svdwork,stat=info)
    if (info.ne.0) then
        error = 64
        return
    end if
!
end subroutine grassmann_exp

subroutine parallel_transport(c0,c1,dx0,dx1,nbas,nocc,error)
!
!   Given a response density dx0 (tangent to d0 = c0 c0^T) parallel
!   transport it such that it is tangent to a new density
!   (d1 = c1 c1^T), the result is stored in dx1.
!   Note that the c0, c1, dx0 should be in orthonormalized atomic
!   orbitals, the result is also returned in orthonormalized atomic
!   orbitals. For closed shell calculations nocc is the number of pairs.
!
    integer, intent(in) :: nbas, nocc
    real(dp), intent(in) :: c0(nbas,nbas), c1(nbas,nbas), dx0(nbas,nbas)
    real(dp), intent(out) :: dx1(nbas,nbas)
    integer, intent(out) :: error
!
    real(dp), allocatable :: d0(:,:), g_h(:,:), g(:,:), comm(:,:), &
       & u(:,:), s(:), vt(:,:), svdwork(:), q(:,:), expm(:,:)
    integer :: info, i, lwork
    real(dp) :: testwork(1)
!
    error = 0
!
    allocate(d0(nbas,nbas),g_h(nbas,nocc),g(nbas,nbas), &
        & comm(nbas,nbas),u(nbas,nbas),s(nbas),vt(nbas,nbas), &
        & q(nbas,nbas),expm(nbas,nbas),stat=info)
    if (info.ne.0) then
        error = 65
        return
    end if
!
!   Compute the starting density matrix.
!
    call dgemm('n','t',nbas,nbas,nocc,1.0d0,c0,nbas,c0,nbas,0.0d0,d0, &
        & nbas)
!
!   Get the vector on the tangent (wrt c0) that identifies the geodesic
!   on which we want to transport dx0.
!
    call grassmann_log(c0,c1,g_h,nbas,nocc,error)
    call horlift_to_tan(g,g_h,c0,nbas,nocc,error)
!
!   Compute the commutator \Gamma D - D \Gamma.
!
    call dgemm('n','n',nbas,nbas,nbas,-1.0d0,d0,nbas,g,nbas,0.0d0, &
        & comm,nbas)
    call dgemm('n','n',nbas,nbas,nbas,1.0d0,g,nbas,d0,nbas,1.0d0, &
        & comm,nbas)
!
!   Compute the SVD of the commutator.
!
    call dgesvd('s','s',nbas,nbas,comm,nbas,s,u,nbas,vt,nbas,testwork, &
        & -1,info)
    lwork = int(testwork(1))
    allocate(svdwork(lwork),stat=info)
    if (info.ne.0) then
        error = 66
        return
    end if
    call dgesvd('s','s',nbas,nbas,comm,nbas,s,u,nbas,vt,nbas,svdwork, &
        & lwork,info)
    if (info.ne.0) then
        error = 67
        return
    end if
!
!   Compute sin(s)*v^T.
!
    do i = 1, nbas
      vt(i,:) = sin(s(i))*vt(i,:)
    end do
!
!   Compute q = cos(s)*u^T.
!
    do i = 1, nbas
      q(i,:) = cos(s(i))*u(:,i)
    end do
!
!   Compute exp(-comm) = u*cos(s)*u^T - u*sin(s)*v^t
!
    call dgemm('n','n',nbas,nbas,nbas,-1.0d0,u,nbas,vt,nbas,0.0d0, &
        & expm,nbas)
    call dgemm('n','n',nbas,nbas,nbas,1.0d0,u,nbas,q,nbas,1.0d0, &
        & expm,nbas)
!
!   Compute first part of the result: dx0*exp(-comm)
!
    call dgemm('n','n',nbas,nbas,nbas,1.0d0,dx0,nbas,expm,nbas,0.0d0, &
        & g,nbas)
!
!   Compute exp(comm) = u*cos(s)*u^T + u*sin(s)*v^t
!
    call dgemm('n','n',nbas,nbas,nbas,1.0d0,u,nbas,vt,nbas,0.0d0, &
        & expm,nbas)
    call dgemm('n','n',nbas,nbas,nbas,1.0d0,u,nbas,q,nbas,1.0d0,expm, &
        & nbas)
!
!   Compute second part of the result: dx1 = exp(comm)*dx0*exp(-comm)
!
    call dgemm('n','n',nbas,nbas,nbas,1.0d0,expm,nbas,g,nbas,0.0d0, &
        & dx1,nbas)
!
    deallocate(d0,g_h,g,comm,u,s,vt,q,expm,svdwork,stat=info)
    if (info.ne.0) then
        error = 68
        return
    end if
!
end subroutine parallel_transport

subroutine horlift_to_tan(dx,g,c,nbas,nocc,error)
!
!   Given a horizontal lift (g) and the Löwdin normalized coefficient
!   matrix (c), find the corresponding response density dx in oao.
!
    integer, intent(in) :: nbas, nocc
    real(dp), intent(in) :: c(nbas,nbas), g(nbas,nocc)
    real(dp), intent(out) :: dx(nbas,nbas)
    integer, intent(out) :: error
!
    real(dp), allocatable :: b(:,:), tmp(:,:)
    integer :: info, nvir
!
    nvir = nbas - nocc
!
    error = 0
!
    allocate(b(nvir,nbas),tmp(nbas,nocc),stat=info)
    if (info.ne.0) then
        error = 69
        return
    end if
!
!   b = cvir^T * g
!
    call dgemm('T','N',nvir,nocc,nbas,1.0d0,c(1,nocc+1),nbas,g,nbas, &
        & 0.0d0,b,nvir)
!
!   The result is
!   dx = cvir * b * cocc^T + cocc @ b^T @ cvir^T
!   but it is split in two contributions:
!
!   tmp = cvir * b
!
    call dgemm('N','N',nbas,nocc,nvir,1.0d0,c(1,nocc+1),nbas,b,nvir, &
        & 0.0d0,tmp,nbas)
!
!   1: dx = tmp * cocc^T
!
    call dgemm('N','T',nbas,nbas,nocc,1.0d0,tmp,nbas,c,nbas,0.0d0,dx, &
        & nbas)
!
!   2: dx += cocc * tmp^T
!
    dx = dx + transpose(dx)
!   call dgemm('N','T',nbas,nbas,nocc,1.0d0,c,nbas,tmp,nbas,1.0d0,dx, &
!       & nbas)
!
    deallocate(b,tmp,stat=info)
    if (info.ne.0) then
        error = 70
        return
    end if
!
end subroutine horlift_to_tan

subroutine tan_to_horlift(dx,g,c,nbas,nocc)
!
!   Given a response density (dx) in oao and the Löwdin normalized
!   coefficient matrix (c), find the corresponding horizontal lift g,
!   also called Gamma.
!
    integer, intent(in) :: nbas, nocc
    real(dp), intent(in) :: c(nbas,nbas), dx(nbas,nbas)
    real(dp), intent(out) :: g(nbas,nocc)
!
!   g = dx * cocc
!
    call dgemm('N','N',nbas,nocc,nbas,1.0d0,dx,nbas,c,nbas,0.0d0,g,nbas)
!
end subroutine tan_to_horlift

subroutine tangent_deviation(dx,c,nbas,nocc,dev,error)
!
!   Given a transition density dx in oao, and the corresponding Löwdin
!   normalized coefficient matrix c, check how far dx is from the
!   tangent space.
!
    integer, intent(in) :: nbas, nocc
    real(dp), intent(in) :: c(nbas,nbas), dx(nbas,nbas)
    real(dp), intent(out) :: dev
    integer, intent(out) :: error
!
    real(dp), allocatable :: tmp(:,:), d(:,:)
    real(dp) :: xx(1) = 0.0d0, dlange
    integer :: info
!
    error = 0
!
    allocate(tmp(nbas,nbas),d(nbas,nbas),stat=info)
    if (info.ne.0) then
        error = 71
        return
    end if
!
!   Compute the density.
!
    call dgemm('N','T',nbas,nbas,nocc,1.0d0,c,nbas,c,nbas,0.0d0,d,nbas)
!
!   Compute tmp = dx*d + d*dx - dx
!
    call dgemm('N','N',nbas,nbas,nbas,1.0d0,dx,nbas,d,nbas,0.0d0,tmp, &
        & nbas)
    call dgemm('N','N',nbas,nbas,nbas,1.0d0,d,nbas,dx,nbas,1.0d0,tmp, &
        & nbas)
    tmp = tmp - dx
!
!   Compute the Frobenius norm of tmp.
!
    dev = dlange('F',nbas,nbas,tmp,nbas,xx)
!
    deallocate(tmp,d,stat=info)
    if (info.ne.0) then
        error = 72
        return
    end if
!
  end subroutine tangent_deviation

  subroutine test_mappings(dx,c,nbas,nocc,error)
!
!   Check if the mappings from the tangent to the horizontal lift and
!   back work.
!
    integer, intent(in) :: nbas, nocc
    real(dp), intent(in) :: c(nbas,nbas), dx(nbas,nbas)
    integer, intent(out) :: error
!
    real(dp), allocatable :: g(:,:), tmp(:,:), dx_test(:,:)
    integer :: info
    real(dp) :: dev, dlange, xx(1) = 0.0d0
!
    error = 0
!
    allocate(g(nbas,nocc),tmp(nocc,nocc),dx_test(nbas,nbas), &
        & stat=info)
    if (info.ne.0) then
        error = 73
        return
    end if
!
!   Check the deviation
!
    call tangent_deviation(dx,c,nbas,nocc,dev,error)
    write(6,*) '|DX * D + D * DX - DX| = ', dev
!
!   Map the response density to a horizontal lift and check whether
!   the result makes sense.
!
    call tan_to_horlift(dx,g,c,nbas,nocc)
    call dgemm('T','N',nocc,nocc,nbas,1.0d0,c,nbas,g,nbas,0.0d0, &
      & tmp,nocc)
    dev = dlange('F',nocc,nocc,tmp,nocc,xx)
    write(6,*) '|C^T Γ| = ', dev
!   dev = dlange('F',nbas,nocc,g,nbas,xx)
!   write(6,*) '|Γ| = ', dev
!
!   Map the horizontal lift back as a response density and check
!   whether the result makes sense.
!
    call horlift_to_tan(dx_test,g,c,nbas,nocc,error)
!   dev = dlange('F',nbas,nbas,dx_test,nbas,xx)
!   write(6,*) '|DX_test| = ', dev
    dx_test = dx_test - dx
    dev = dlange('F',nbas,nbas,dx_test,nbas,xx)
    write(6,*) '|DX - DX_test| = ', dev
!   call tangent_deviation(dx_test,c,nbas,nocc,dev)
!   write(6,*) '|DX_test * D + D * DX_test - DX_test| = ', dev
!
    deallocate(g,tmp,dx_test,stat=info)
    if (info.ne.0) then
        error = 74
        return
    end if
end subroutine test_mappings

subroutine save_matrix(a,m,n,basename,frame)
    integer, intent(in) :: m, n, frame
    real*8, intent(in) :: a(m,n)
    character(len=*), intent(in) :: basename
    integer :: i, j
    character(len=256) :: path
    write(path, '(A, I0.6, A)') trim(basename), frame, '.dat'
    open(100,file=trim(path),form="formatted")
    do i = 1, m
        do j = 1, n
            write(100,'(F20.10)',advance="no") a(i,j)
        end do
        write(100,*)
    end do
    close(100)
end subroutine save_matrix

subroutine save_matrix_bin(a,m,n,basename,frame)
    integer, intent(in) :: m, n, frame
    real*8, intent(in) :: a(m,n)
    character(len=*), intent(in) :: basename
    character(len=256) :: path
    write(path, "(A, I0.6, A)") trim(basename), frame, ".bin"
    open(100,file=trim(path),form="unformatted",access="stream", &
        & action="write",status="replace")
    write(100) a
    close(100)
end subroutine save_matrix_bin

subroutine deviation_xy(v,n,dev)
!
!   Given a vector v in R^2n, compute the deviation from the hyperboloid
!
!     |<y, Λy> - 1|,
!
!   with
!
!     Λ := (I_n 0  )
!          (0  -I_n).
!
    integer, intent(in) :: n
    real*8, intent(in) :: v(2*n)
    real*8, intent(out) :: dev
    real*8 :: a, b
!
    a = dot_product(v(1:n),v(1:n))
    b = dot_product(v(n+1:2*n),v(n+1:2*n))
!
    dev = abs(a - b - 1.0d0)
!
end subroutine deviation_xy

subroutine retraction_xy(v_tilde,n,v)
!
!   Given a vector v_tilde in the ambient space R^2n, solve analytically
!   the problem
!
!     v = argmin_y ||y - v_tilde||^2,
!
!   with y belonging to the hyperboloid
!
!     H^2n := {y \in R^2n | <y, Λy> = 1},
!
!   with
!
!     Λ := (I_n 0  )
!          (0  -I_n).
!
    integer, intent(in) :: n
    real*8, intent(in) :: v_tilde(2*n)
    real*8, intent(out) :: v(2*n)
    logical :: found_sol = .false.
    real*8 :: distances(4), min_distance, dev
    complex*16 :: a, b, roots(4)
    integer :: i, j
    real*8, parameter :: small = 1e-10
    real*8 :: root
!
!   Solve analytically the quartic equation
!
!     ||x_1||^2/(1-l)^2 - ||x_2||^2/(1+l)^2 = 1.
!
    a = dot_product(v_tilde(1:n), v_tilde(1:n))
    b = dot_product(v_tilde(n+1:2*n), v_tilde(n+1:2*n))
    call get_roots(a, b, roots)
!
!   Check if the solutions are acceptable.
!
    do i = 1, 4
        if ((abs(aimag(roots(i))).gt.small) .or. &
            & ((abs(real(roots(i))-1.0d0).le.small).or. &
            & (abs(real(roots(i))+1.0d0).le.small))) then
            distances(i) = 1.0d15
            cycle
        end if
        root = real(roots(i))
        dev = abs(a/((1.0d0 - root)**2) - b/((1.0d0 + root)**2) - 1.0d0)
        if (dev.lt.small) then
            v(1:n) = v_tilde(1:n)/(1.0d0 - root)
            v(n+1:2*n) = v_tilde(n+1:2*n)/(1.0d0 + root)
            distances(i) = dot_product(v, v) &
                & + dot_product(v_tilde, v_tilde) &
                & - 2.0d0*dot_product(v, v_tilde)
            found_sol = .true.
        else
            distances(i) = 1.0d15
        end if
    end do
    if (.not.found_sol) then
        write(6,*) "No valid solution found, skipping retraction"
        v(:) = v_tilde(:)
        return
    end if
!
!   Find the acceptable solution with the closest distance.
!
    j = 1
    min_distance = 1.0d12
    do i = 1, 4
        if (distances(i) < min_distance) then
            j = i
            min_distance = distances(i)
        end if
    end do
!
!   Assemble the solution v.
!
    v(1:n) = v_tilde(1:n)/(1.0d0 - real(roots(j)))
    v(n+1:2*n) = v_tilde(n+1:2*n)/(1.0d0 + real(roots(j)))
!
end subroutine retraction_xy

subroutine get_roots(a, b, roots)
!
!   Compute the analytical solutions to the equation
!
!     a/(1 - l)^2 - b/(1 + l)^2 = 1.
!
!   Code generated with SymPy 1.13.1
!   See http://www.sympy.org/ for more information.
!
    complex*16, intent(in) :: a, b
    complex*16, intent(out) :: roots(4)
    complex*16 :: l1, l2, l3, l4
!
    if ((1.0d0/12.0d0)*a**2 - 1.0d0/6.0d0*a*b - 2.0d0/3.0d0*a + &
        & (1.0d0/ 12.0d0)*b**2 + (2.0d0/3.0d0)*b == -4.0d0/3.0d0) then
        l1 = -1.0d0/6.0d0*sqrt(3.0d0)*(sqrt(2.0d0*a - 2.0d0*b - &
        & 2.0d0**(1.0d0/3.0d0)*(-54.0d0* (a + b)**2 - (-a + b - &
        & 2.0d0)**3 + 36.0d0*(-a + b - 2.0d0)*(-a + b + 1.0d0))**( &
        & 1.0d0/3.0d0) + 4.0d0) + sqrt(4.0d0*a - 4.0d0*b - &
        & 12.0d0*sqrt(3.0d0)*(a + b)/sqrt( 2.0d0*a - 2.0d0*b - &
        & 2.0d0**(1.0d0/3.0d0)*(-54.0d0*(a + b)**2 - (-a + b - &
        & 2.0d0)**3 + 36.0d0*(-a + b - 2.0d0)*(-a + b + &
        & 1.0d0))**(1.0d0/3.0d0) + 4.0d0) + 2.0d0**(1.0d0/ &
        & 3.0d0)*(-54.0d0*(a + b)**2 - (-a + b - 2.0d0)**3 + &
        & 36.0d0*(-a + b - 2.0d0)*(-a + b + 1.0d0))**(1.0d0/3.0d0) + &
        & 8.0d0))
    else
        l1 = -1.0d0/6.0d0*sqrt(3.0d0)*(sqrt(2.0d0*a - 2.0d0*b + &
        & (54.0d0*(a + b)**2 + sqrt ((54.0d0*(a + b)**2 + 36.0d0*(-a + &
        & b + 1.0d0)*(a - b + 2.0d0) - (a - b + 2.0d0)**3)** 2 - (a**2 &
        & - 2.0d0*a*b - 8.0d0*a + b**2 + 8.0d0*b + 16.0d0)**3) + &
        & 36.0d0*(-a + b + 1.0d0)* (a - b + 2.0d0) - (a - b + &
        & 2.0d0)**3)**(1.0d0/3.0d0) + 4.0d0 + (a**2 - 2.0d0*a*b - &
        & 8.0d0*a + b**2 + 8.0d0*b + 16.0d0)/(54.0d0*(a + b)**2 + &
        & sqrt((54.0d0*(a + b)**2 + 36.0d0*(-a + b + 1.0d0)*(a - b + &
        & 2.0d0) - (a - b + 2.0d0)**3)**2 - (a**2 - 2.0d0*a*b - &
        & 8.0d0*a + b**2 + 8.0d0*b + 16.0d0)**3) + 36.0d0*(-a + b + &
        & 1.0d0)*(a - b + 2.0d0) - (a - b + 2.0d0)**3)**(1.0d0/3.0d0)) &
        & + sqrt(4.0d0*a - 4.0d0*b - (54.0d0*(a + b)**2 + &
        & sqrt((54.0d0*(a + b)**2 + (-a + b - 2.0d0)**3 - 36.0d0*(-a + &
        & b - 2.0d0)*(-a + b + 1.0d0))**2 - (a**2 - 2.0d0*a*b - &
        & 8.0d0*a + b**2 + 8.0d0*b + 16.0d0)**3) + 36.0d0*(-a + b + &
        & 1.0d0)*(a - b + 2.0d0) - (a - b + 2.0d0)**3)**(1.0d0/3.0d0) &
        & + 8.0d0 - (a**2 - 2.0d0 *a*b - 8.0d0*a + b**2 + 8.0d0*b + &
        & 16.0d0)/(54.0d0*(a + b)**2 + sqrt((54.0d0*(a + b)** 2 + (-a &
        & + b - 2.0d0)**3 - 36.0d0*(-a + b - 2.0d0)*(-a + b + &
        & 1.0d0))**2 - (a**2 - 2.0d0*a*b - 8.0d0*a + b**2 + 8.0d0*b + &
        & 16.0d0)**3) + 36.0d0*(-a + b + 1.0d0)*(a - b + 2.0d0) - (a - &
        & b + 2.0d0)**3)**(1.0d0/3.0d0) - 12.0d0*sqrt(3.0d0)*(a + &
        & b)/sqrt((a **2 - 2.0d0*a*b - 8.0d0*a + b**2 + 8.0d0*b + &
        & (2.0d0*a - 2.0d0*b + (54.0d0*(a + b)**2 + sqrt((54.0d0*(a + &
        & b)**2 + (-a + b - 2.0d0)**3 - 36.0d0*(-a + b - 2.0d0)*(-a + &
        & b + 1.0d0))**2 - (a**2 - 2.0d0*a*b - 8.0d0*a + b**2 + &
        & 8.0d0*b + 16.0d0)**3) + 36.0d0*(-a + b + 1.0d0)*(a - b + &
        & 2.0d0) - (a - b + 2.0d0)**3)**(1.0d0/3.0d0) + &
        & 4.0d0)*(54.0d0*(a + b )**2 + sqrt((54.0d0*(a + b)**2 + (-a + &
        & b - 2.0d0)**3 - 36.0d0*(-a + b - 2.0d0)*( -a + b + &
        & 1.0d0))**2 - (a**2 - 2.0d0*a*b - 8.0d0*a + b**2 + 8.0d0*b + &
        & 16.0d0)**3) + 36.0d0 *(-a + b + 1.0d0)*(a - b + 2.0d0) - (a &
        & - b + 2.0d0)**3)**(1.0d0/3.0d0) + 16.0d0)/ (54.0d0*(a + &
        & b)**2 + sqrt((54.0d0*(a + b)**2 + (-a + b - 2.0d0)**3 - &
        & 36.0d0*(-a + b - 2.0d0)*(-a + b + 1.0d0))**2 - (a**2 - &
        & 2.0d0*a*b - 8.0d0*a + b**2 + 8.0d0*b + 16.0d0) **3) + &
        & 36.0d0*(-a + b + 1.0d0)*(a - b + 2.0d0) - (a - b + &
        & 2.0d0)**3)**(1.0d0/ 3.0d0))))
    end if
!
    if ((1.0d0/12.0d0)*a**2 - 1.0d0/6.0d0*a*b - 2.0d0/3.0d0*a + &
        & (1.0d0/ 12.0d0)*b**2 + (2.0d0/3.0d0)*b == -4.0d0/3.0d0) then
        l2 = (1.0d0/6.0d0)*sqrt(3.0d0)*(-sqrt(2.0d0*a - 2.0d0*b - &
        & 2.0d0**(1.0d0/3.0d0)*( -54.0d0*(a + b)**2 - (-a + b - &
        & 2.0d0)**3 + 36.0d0*(-a + b - 2.0d0)*(-a + b + 1.0d0)) &
        & **(1.0d0/3.0d0) + 4.0d0) + sqrt(4.0d0*a - 4.0d0*b - &
        & 12.0d0*sqrt(3.0d0)*(a + b)/ sqrt(2.0d0*a - 2.0d0*b - &
        & 2.0d0**(1.0d0/3.0d0)*(-54.0d0*(a + b)**2 - (-a + b - 2.0d0) &
        & **3 + 36.0d0*(-a + b - 2.0d0)*(-a + b + &
        & 1.0d0))**(1.0d0/3.0d0) + 4.0d0) + 2.0d0**( &
        & 1.0d0/3.0d0)*(-54.0d0*(a + b)**2 - (-a + b - 2.0d0)**3 + &
        & 36.0d0*(-a + b - 2.0d0)* (-a + b + 1.0d0))**(1.0d0/3.0d0) + &
        & 8.0d0))
    else
        l2 = (1.0d0/6.0d0)*sqrt(3.0d0)*(-sqrt(2.0d0*a - 2.0d0*b + &
        & (54.0d0*(a + b)**2 + sqrt((54.0d0*(a + b)**2 + 36.0d0*(-a + &
        & b + 1.0d0)*(a - b + 2.0d0) - (a - b + 2.0d0)** 3)**2 - (a**2 &
        & - 2.0d0*a*b - 8.0d0*a + b**2 + 8.0d0*b + 16.0d0)**3) + &
        & 36.0d0*(-a + b + 1.0d0)*(a - b + 2.0d0) - (a - b + &
        & 2.0d0)**3)**(1.0d0/3.0d0) + 4.0d0 + (a**2 - 2.0d0*a *b - &
        & 8.0d0*a + b**2 + 8.0d0*b + 16.0d0)/(54.0d0*(a + b)**2 + &
        & sqrt((54.0d0*(a + b)**2 + 36.0d0*(-a + b + 1.0d0)*(a - b + &
        & 2.0d0) - (a - b + 2.0d0)**3)**2 - (a**2 - 2.0d0*a* b - &
        & 8.0d0*a + b**2 + 8.0d0*b + 16.0d0)**3) + 36.0d0*(-a + b + &
        & 1.0d0)*(a - b + 2.0d0) - (a - b + 2.0d0)**3)**(1.0d0/3.0d0)) &
        & + sqrt(4.0d0*a - 4.0d0*b - (54.0d0*(a + b)**2 + &
        & sqrt((54.0d0*(a + b)**2 + (-a + b - 2.0d0)**3 - 36.0d0*(-a + &
        & b - 2.0d0)*(-a + b + 1.0d0))**2 - (a**2 - 2.0d0*a*b - &
        & 8.0d0*a + b**2 + 8.0d0*b + 16.0d0)**3) + 36.0d0*(-a + b + &
        & 1.0d0)*(a - b + 2.0d0) - (a - b + 2.0d0)**3)**(1.0d0/3.0d0) &
        & + 8.0d0 - (a**2 - 2.0d0 *a*b - 8.0d0*a + b**2 + 8.0d0*b + &
        & 16.0d0)/(54.0d0*(a + b)**2 + sqrt((54.0d0*(a + b)** 2 + (-a &
        & + b - 2.0d0)**3 - 36.0d0*(-a + b - 2.0d0)*(-a + b + &
        & 1.0d0))**2 - (a**2 - 2.0d0*a*b - 8.0d0*a + b**2 + 8.0d0*b + &
        & 16.0d0)**3) + 36.0d0*(-a + b + 1.0d0)*(a - b + 2.0d0) - (a - &
        & b + 2.0d0)**3)**(1.0d0/3.0d0) - 12.0d0*sqrt(3.0d0)*(a + &
        & b)/sqrt((a **2 - 2.0d0*a*b - 8.0d0*a + b**2 + 8.0d0*b + &
        & (2.0d0*a - 2.0d0*b + (54.0d0*(a + b)**2 + sqrt((54.0d0*(a + &
        & b)**2 + (-a + b - 2.0d0)**3 - 36.0d0*(-a + b - 2.0d0)*(-a + &
        & b + 1.0d0))**2 - (a**2 - 2.0d0*a*b - 8.0d0*a + b**2 + &
        & 8.0d0*b + 16.0d0)**3) + 36.0d0*(-a + b + 1.0d0)*(a - b + &
        & 2.0d0) - (a - b + 2.0d0)**3)**(1.0d0/3.0d0) + &
        & 4.0d0)*(54.0d0*(a + b )**2 + sqrt((54.0d0*(a + b)**2 + (-a + &
        & b - 2.0d0)**3 - 36.0d0*(-a + b - 2.0d0)*( -a + b + &
        & 1.0d0))**2 - (a**2 - 2.0d0*a*b - 8.0d0*a + b**2 + 8.0d0*b + &
        & 16.0d0)**3) + 36.0d0 *(-a + b + 1.0d0)*(a - b + 2.0d0) - (a &
        & - b + 2.0d0)**3)**(1.0d0/3.0d0) + 16.0d0)/ (54.0d0*(a + &
        & b)**2 + sqrt((54.0d0*(a + b)**2 + (-a + b - 2.0d0)**3 - &
        & 36.0d0*(-a + b - 2.0d0)*(-a + b + 1.0d0))**2 - (a**2 - &
        & 2.0d0*a*b - 8.0d0*a + b**2 + 8.0d0*b + 16.0d0) **3) + &
        & 36.0d0*(-a + b + 1.0d0)*(a - b + 2.0d0) - (a - b + &
        & 2.0d0)**3)**(1.0d0/ 3.0d0))))
    end if
!
    if ((1.0d0/12.0d0)*a**2 - 1.0d0/6.0d0*a*b - 2.0d0/3.0d0*a + &
        & (1.0d0/ 12.0d0)*b**2 + (2.0d0/3.0d0)*b == -4.0d0/3.0d0) then
        l3 = (1.0d0/6.0d0)*sqrt(3.0d0)*(sqrt(2.0d0*a - 2.0d0*b - &
        & 2.0d0**(1.0d0/3.0d0)*(-54.0d0 *(a + b)**2 - (-a + b - &
        & 2.0d0)**3 + 36.0d0*(-a + b - 2.0d0)*(-a + b + 1.0d0))**( &
        & 1.0d0/3.0d0) + 4.0d0) - sqrt(4.0d0*a - 4.0d0*b + &
        & 12.0d0*sqrt(3.0d0)*(a + b)/sqrt( 2.0d0*a - 2.0d0*b - &
        & 2.0d0**(1.0d0/3.0d0)*(-54.0d0*(a + b)**2 - (-a + b - &
        & 2.0d0)**3 + 36.0d0*(-a + b - 2.0d0)*(-a + b + &
        & 1.0d0))**(1.0d0/3.0d0) + 4.0d0) + 2.0d0**(1.0d0/ &
        & 3.0d0)*(-54.0d0*(a + b)**2 - (-a + b - 2.0d0)**3 + &
        & 36.0d0*(-a + b - 2.0d0)*(-a + b + 1.0d0))**(1.0d0/3.0d0) + &
        & 8.0d0))
    else
        l3 = (1.0d0/6.0d0)*sqrt(3.0d0)*(sqrt(2.0d0*a - 2.0d0*b + &
        & (54.0d0*(a + b)**2 + sqrt ((54.0d0*(a + b)**2 + 36.0d0*(-a + &
        & b + 1.0d0)*(a - b + 2.0d0) - (a - b + 2.0d0)**3)** 2 - (a**2 &
        & - 2.0d0*a*b - 8.0d0*a + b**2 + 8.0d0*b + 16.0d0)**3) + &
        & 36.0d0*(-a + b + 1.0d0)* (a - b + 2.0d0) - (a - b + &
        & 2.0d0)**3)**(1.0d0/3.0d0) + 4.0d0 + (a**2 - 2.0d0*a*b - &
        & 8.0d0*a + b**2 + 8.0d0*b + 16.0d0)/(54.0d0*(a + b)**2 + &
        & sqrt((54.0d0*(a + b)**2 + 36.0d0*(-a + b + 1.0d0)*(a - b + &
        & 2.0d0) - (a - b + 2.0d0)**3)**2 - (a**2 - 2.0d0*a*b - &
        & 8.0d0*a + b**2 + 8.0d0*b + 16.0d0)**3) + 36.0d0*(-a + b + &
        & 1.0d0)*(a - b + 2.0d0) - (a - b + 2.0d0)**3)**(1.0d0/3.0d0)) &
        & - sqrt(4.0d0*a - 4.0d0*b - (54.0d0*(a + b)**2 + &
        & sqrt((54.0d0*(a + b)**2 + 36.0d0*(-a + b + 1.0d0)*(a - b + &
        & 2.0d0) - (a - b + 2.0d0)** 3)**2 - (a**2 - 2.0d0*a*b - &
        & 8.0d0*a + b**2 + 8.0d0*b + 16.0d0)**3) + 36.0d0*(-a + b + &
        & 1.0d0)*(a - b + 2.0d0) - (a - b + 2.0d0)**3)**(1.0d0/3.0d0) &
        & + 8.0d0 - (a**2 - 2.0d0*a *b - 8.0d0*a + b**2 + 8.0d0*b + &
        & 16.0d0)/(54.0d0*(a + b)**2 + sqrt((54.0d0*(a + b)**2 + &
        & 36.0d0*(-a + b + 1.0d0)*(a - b + 2.0d0) - (a - b + &
        & 2.0d0)**3)**2 - (a**2 - 2.0d0*a* b - 8.0d0*a + b**2 + &
        & 8.0d0*b + 16.0d0)**3) + 36.0d0*(-a + b + 1.0d0)*(a - b + &
        & 2.0d0) - (a - b + 2.0d0)**3)**(1.0d0/3.0d0) + &
        & 12.0d0*sqrt(3.0d0)*(a + b)/sqrt((a**2 - 2.0d0*a*b - 8.0d0*a &
        & + b**2 + 8.0d0*b + (2.0d0*a - 2.0d0*b + (54.0d0*(a + b)**2 + &
        & sqrt((54.0d0 *(a + b)**2 + 36.0d0*(-a + b + 1.0d0)*(a - b + &
        & 2.0d0) - (a - b + 2.0d0)**3)**2 - (a**2 - 2.0d0*a*b - &
        & 8.0d0*a + b**2 + 8.0d0*b + 16.0d0)**3) + 36.0d0*(-a + b + &
        & 1.0d0)*(a - b + 2.0d0) - (a - b + 2.0d0)**3)**(1.0d0/3.0d0) &
        & + 4.0d0)*(54.0d0*(a + b)**2 + sqrt((54.0d0*(a + b)**2 + &
        & 36.0d0*(-a + b + 1.0d0)*(a - b + 2.0d0) - (a - b + 2.0d0)** &
        & 3)**2 - (a**2 - 2.0d0*a*b - 8.0d0*a + b**2 + 8.0d0*b + &
        & 16.0d0)**3) + 36.0d0*(-a + b + 1.0d0)*(a - b + 2.0d0) - (a - &
        & b + 2.0d0)**3)**(1.0d0/3.0d0) + 16.0d0)/(54.0d0*(a + b) **2 &
        & + sqrt((54.0d0*(a + b)**2 + 36.0d0*(-a + b + 1.0d0)*(a - b + &
        & 2.0d0) - (a - b + 2.0d0)**3)**2 - (a**2 - 2.0d0*a*b - &
        & 8.0d0*a + b**2 + 8.0d0*b + 16.0d0)**3) + 36.0d0*(-a + b + &
        & 1.0d0)*(a - b + 2.0d0) - (a - b + &
        & 2.0d0)**3)**(1.0d0/3.0d0))))
    end if
!
    if ((1.0d0/12.0d0)*a**2 - 1.0d0/6.0d0*a*b - 2.0d0/3.0d0*a + &
        & (1.0d0/ 12.0d0)*b**2 + (2.0d0/3.0d0)*b == -4.0d0/3.0d0) then
        l4 = (1.0d0/6.0d0)*sqrt(3.0d0)*(sqrt(2.0d0*a - 2.0d0*b - &
        & 2.0d0**(1.0d0/3.0d0)*(-54.0d0 *(a + b)**2 - (-a + b - &
        & 2.0d0)**3 + 36.0d0*(-a + b - 2.0d0)*(-a + b + 1.0d0))**( &
        & 1.0d0/3.0d0) + 4.0d0) + sqrt(4.0d0*a - 4.0d0*b + &
        & 12.0d0*sqrt(3.0d0)*(a + b)/sqrt( 2.0d0*a - 2.0d0*b - &
        & 2.0d0**(1.0d0/3.0d0)*(-54.0d0*(a + b)**2 - (-a + b - &
        & 2.0d0)**3 + 36.0d0*(-a + b - 2.0d0)*(-a + b + &
        & 1.0d0))**(1.0d0/3.0d0) + 4.0d0) + 2.0d0**(1.0d0/ &
        & 3.0d0)*(-54.0d0*(a + b)**2 - (-a + b - 2.0d0)**3 + &
        & 36.0d0*(-a + b - 2.0d0)*(-a + b + 1.0d0))**(1.0d0/3.0d0) + &
        & 8.0d0))
    else
        l4 = (1.0d0/6.0d0)*sqrt(3.0d0)*(sqrt(2.0d0*a - 2.0d0*b + &
        & (54.0d0*(a + b)**2 + sqrt ((54.0d0*(a + b)**2 + 36.0d0*(-a + &
        & b + 1.0d0)*(a - b + 2.0d0) - (a - b + 2.0d0)**3)** 2 - (a**2 &
        & - 2.0d0*a*b - 8.0d0*a + b**2 + 8.0d0*b + 16.0d0)**3) + &
        & 36.0d0*(-a + b + 1.0d0)* (a - b + 2.0d0) - (a - b + &
        & 2.0d0)**3)**(1.0d0/3.0d0) + 4.0d0 + (a**2 - 2.0d0*a*b - &
        & 8.0d0*a + b**2 + 8.0d0*b + 16.0d0)/(54.0d0*(a + b)**2 + &
        & sqrt((54.0d0*(a + b)**2 + 36.0d0*(-a + b + 1.0d0)*(a - b + &
        & 2.0d0) - (a - b + 2.0d0)**3)**2 - (a**2 - 2.0d0*a*b - &
        & 8.0d0*a + b**2 + 8.0d0*b + 16.0d0)**3) + 36.0d0*(-a + b + &
        & 1.0d0)*(a - b + 2.0d0) - (a - b + 2.0d0)**3)**(1.0d0/3.0d0)) &
        & + sqrt(4.0d0*a - 4.0d0*b - (54.0d0*(a + b)**2 + &
        & sqrt((54.0d0*(a + b)**2 + 36.0d0*(-a + b + 1.0d0)*(a - b + &
        & 2.0d0) - (a - b + 2.0d0)** 3)**2 - (a**2 - 2.0d0*a*b - &
        & 8.0d0*a + b**2 + 8.0d0*b + 16.0d0)**3) + 36.0d0*(-a + b + &
        & 1.0d0)*(a - b + 2.0d0) - (a - b + 2.0d0)**3)**(1.0d0/3.0d0) &
        & + 8.0d0 - (a**2 - 2.0d0*a *b - 8.0d0*a + b**2 + 8.0d0*b + &
        & 16.0d0)/(54.0d0*(a + b)**2 + sqrt((54.0d0*(a + b)**2 + &
        & 36.0d0*(-a + b + 1.0d0)*(a - b + 2.0d0) - (a - b + &
        & 2.0d0)**3)**2 - (a**2 - 2.0d0*a* b - 8.0d0*a + b**2 + &
        & 8.0d0*b + 16.0d0)**3) + 36.0d0*(-a + b + 1.0d0)*(a - b + &
        & 2.0d0) - (a - b + 2.0d0)**3)**(1.0d0/3.0d0) + &
        & 12.0d0*sqrt(3.0d0)*(a + b)/sqrt((a**2 - 2.0d0*a*b - 8.0d0*a &
        & + b**2 + 8.0d0*b + (2.0d0*a - 2.0d0*b + (54.0d0*(a + b)**2 + &
        & sqrt((54.0d0 *(a + b)**2 + 36.0d0*(-a + b + 1.0d0)*(a - b + &
        & 2.0d0) - (a - b + 2.0d0)**3)**2 - (a**2 - 2.0d0*a*b - &
        & 8.0d0*a + b**2 + 8.0d0*b + 16.0d0)**3) + 36.0d0*(-a + b + &
        & 1.0d0)*(a - b + 2.0d0) - (a - b + 2.0d0)**3)**(1.0d0/3.0d0) &
        & + 4.0d0)*(54.0d0*(a + b)**2 + sqrt((54.0d0*(a + b)**2 + &
        & 36.0d0*(-a + b + 1.0d0)*(a - b + 2.0d0) - (a - b + 2.0d0)** &
        & 3)**2 - (a**2 - 2.0d0*a*b - 8.0d0*a + b**2 + 8.0d0*b + &
        & 16.0d0)**3) + 36.0d0*(-a + b + 1.0d0)*(a - b + 2.0d0) - (a - &
        & b + 2.0d0)**3)**(1.0d0/3.0d0) + 16.0d0)/(54.0d0*(a + b) **2 &
        & + sqrt((54.0d0*(a + b)**2 + 36.0d0*(-a + b + 1.0d0)*(a - b + &
        & 2.0d0) - (a - b + 2.0d0)**3)**2 - (a**2 - 2.0d0*a*b - &
        & 8.0d0*a + b**2 + 8.0d0*b + 16.0d0)**3) + 36.0d0*(-a + b + &
        & 1.0d0)*(a - b + 2.0d0) - (a - b + &
        & 2.0d0)**3)**(1.0d0/3.0d0))))
    end if
!
    roots(1) = l1
    roots(2) = l2
    roots(3) = l3
    roots(4) = l4
!
end subroutine get_roots

end module gext
