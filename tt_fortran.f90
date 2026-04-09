!==============================================================================
! MODULE: tt_fortran
!
! Fortran 2003 implementation of Tensor Train (TT) decomposition.
!
! Translated from Python. Requires LAPACK (dgesvd / dgeqrf / dorgqr).
!
! Conventions:
!   - All reals are double precision (real(dp), dp = selected_real_kind(15,307))
!   - TT-cores are stored as allocatable rank-3 arrays inside a wrapper type
!     (tt_core_t), collected in a TT object (tt_t).
!   - Fortran arrays are 1-indexed; index arithmetic is adjusted accordingly.
!   - core(k) has shape  (r_{k-1}, n_k, r_k)   (left-rank × mode × right-rank)
!==============================================================================
module tt_fortran
    use iso_fortran_env, only: dp => real64
    implicit none
    private

    ! ------------------------------------------------------------------
    ! Wrapper for a single 3-D allocatable core
    ! ------------------------------------------------------------------
    type, public :: tt_core_t
        real(dp), allocatable :: data(:,:,:)   ! (r_left, n_mode, r_right)
    end type tt_core_t

    ! ------------------------------------------------------------------
    ! Tensor Train object
    ! ------------------------------------------------------------------
    type, public :: tt_t
        type(tt_core_t), allocatable :: cores(:)   ! length d
        integer,         allocatable :: shape(:)   ! original tensor shape, length d
        integer                      :: d = 0      ! number of dimensions

        contains
        procedure :: copy => tt_copy
        procedure :: destroy => tt_destroy
        procedure :: entry => tt_get_element
        procedure :: round => tt_round
        procedure :: full => tt_full
        procedure :: ranks => tt_ranks
        procedure :: print => tt_print
    end type tt_t

    interface operator (+)
        module procedure tt_add
    end interface
    interface operator (*)
        module procedure tt_mul
    end interface

    ! ------------------------------------------------------------------
    ! Public interface
    ! ------------------------------------------------------------------
    public :: tt_create
    public :: tt_svd, tt_rand
    public :: tt_zeros
    public :: tt_get_element
    public :: compute_compression_ratio, compute_relative_error
    public :: rank_truncation, fast_svd, randomized_svd
    public :: operator(+), operator(*)

contains
!=============================================================================
! UTILITY: deep copy a TT object
!=============================================================================
function tt_copy(tt) result(tt_out)
    class(tt_t), intent(in) :: tt
    type(tt_t)              :: tt_out
    integer                 :: k

    tt_out%d = tt%d
    allocate(tt_out%shape, source=tt%shape)
    allocate(tt_out%cores(tt%d))          ! allocate the array of wrappers
    do k = 1, tt%d
        allocate(tt_out%cores(k)%data, &
                 source=tt%cores(k)%data) ! deep copy each 3-D core
    end do
end function tt_copy

!=============================================================================
! UTILITY: deallocate all allocatable components of a TT object
!=============================================================================
subroutine tt_destroy(tt)
    class(tt_t), intent(inout) :: tt

    integer :: k

    if (allocated(tt%cores)) then
        do k = 1, tt%d
            if (allocated(tt%cores(k)%data)) deallocate(tt%cores(k)%data)
        end do
        deallocate(tt%cores)
    end if
    if (allocated(tt%shape)) deallocate(tt%shape)
    tt%d = 0
end subroutine tt_destroy

!=============================================================================
! tt_get_element: access a single tensor entry  tt[i_1, i_2, ..., i_d]
!   indices(:) are 1-based.
!=============================================================================
function tt_get_element(tt, indices) result(val)
    class(tt_t), intent(in) :: tt
    integer,    intent(in)  :: indices(:)
    real(dp)                :: val

    real(dp), allocatable :: vec(:), tmp(:)
    integer :: k, r_right, r_left, idx

    ! First core: select row indices(1) from (1, n_1, r_1) -> vector of length r_1
    idx     = indices(1)
    r_right = size(tt%cores(1)%data, 3)
    allocate(vec(r_right))
    vec = tt%cores(1)%data(1, idx, :)

    ! Middle and last cores
    do k = 2, tt%d
        idx    = indices(k)
        r_left  = size(tt%cores(k)%data, 1)
        r_right = size(tt%cores(k)%data, 3)

        allocate(tmp(r_right))
        ! tmp = vec @ cores(k)[:,idx,:]
        tmp = matmul(vec, tt%cores(k)%data(:, idx, :))
        deallocate(vec)
        allocate(vec(r_right))
        vec = tmp
        deallocate(tmp)
    end do

    val = vec(1)   ! last right-rank is 1
    deallocate(vec)
end function tt_get_element

subroutine tt_round(tt, ranks_in, eps, max_rank)
    class(tt_t)        :: tt
    integer,  optional, intent(in)          :: ranks_in(:)
    real(dp), optional, intent(in)          :: eps
    integer,  optional, intent(in)          :: max_rank
    
    integer  :: d, k, r_left, n_k, r_right, r_new, init_rank
    integer  :: mrank
    real(dp) :: teps
    logical  :: use_ranks
    integer :: n_next, r_next
    integer, allocatable :: ranks_list(:)
    
    real(dp), allocatable :: core_mat(:,:), Q(:,:), R_qr(:,:)
    real(dp), allocatable :: U(:,:), S(:), Vt(:,:)
    real(dp), allocatable :: tmp3(:,:,:), new_core(:,:,:)
    real(dp), allocatable :: Rt(:,:), US(:,:)
    
    d     = tt%d
    mrank = huge(0)
    teps  = 1.0e-10_dp
    
    if (present(max_rank)) mrank = max_rank
    if (present(eps))      teps  = eps
    
    use_ranks = present(ranks_in)
    if (use_ranks) then
        allocate(ranks_list(d-1))
        ranks_list = ranks_in
    end if
    
    ! ----------------------------------------------------------------
    ! Step 1: right-to-left QR orthogonalisation
    ! ----------------------------------------------------------------
    do k = d, 2, -1
        r_left  = size(tt%cores(k)%data, 1)
        n_k     = size(tt%cores(k)%data, 2)
        r_right = size(tt%cores(k)%data, 3)
    
        allocate(core_mat(n_k * r_right, r_left))
        core_mat = transpose(reshape(tt%cores(k)%data, [r_left, n_k * r_right]))
    
        call qr_decomp(core_mat, Q, R_qr)
        deallocate(core_mat)
    
        deallocate(tt%cores(k)%data)
        allocate(tt%cores(k)%data(size(Q,2), n_k, r_right))
        tt%cores(k)%data = reshape(transpose(Q), [size(Q,2), n_k, r_right])
        deallocate(Q)
    
        ! absorb R into core k-1
        r_left  = size(tt%cores(k-1)%data, 1)
        n_k     = size(tt%cores(k-1)%data, 2)
    
        allocate(Rt(size(R_qr,2), size(R_qr,1)))
        Rt = transpose(R_qr)
    
        allocate(tmp3(r_left, n_k, size(R_qr,1)))
        tmp3 = reshape( matmul( reshape(tt%cores(k-1)%data, &
            [r_left*n_k, size(Rt,1)]), Rt ), [r_left, n_k, size(Rt,2)] )
    
        deallocate(tt%cores(k-1)%data)
        allocate(tt%cores(k-1)%data, source=tmp3)
        deallocate(tmp3, Rt, R_qr)
    end do
    
    ! ----------------------------------------------------------------
    ! Step 2: left-to-right SVD truncation
    ! ----------------------------------------------------------------
    do k = 1, d - 1
        r_left  = size(tt%cores(k)%data, 1)
        n_k     = size(tt%cores(k)%data, 2)
        r_right = size(tt%cores(k)%data, 3)
    
        allocate(core_mat(r_left * n_k, r_right))
        core_mat = reshape(tt%cores(k)%data, [r_left * n_k, r_right])
    
        call fast_svd(core_mat, U, S, Vt)
        deallocate(core_mat)
    
        init_rank = size(S)
    
        if (use_ranks) then
            r_new = min(init_rank, ranks_list(k), mrank)
        else
            r_new = min(init_rank, mrank)
            r_new = min(rank_truncation(S, teps), r_new)
        end if
        r_new = max(1, r_new)
    
        ! Truncate
        U  = U(:, 1:r_new)
        S  = S(1:r_new)
        Vt = Vt(1:r_new, :)
    
        ! New core k
        allocate(new_core(r_left, n_k, r_new))
        allocate(US(size(U,1), r_new))
        US = U * spread(S, 1, size(U,1))
        new_core = reshape(US, [r_left, n_k, r_new])
        deallocate(US)
    
        deallocate(tt%cores(k)%data)
        allocate(tt%cores(k)%data, source=new_core)
        deallocate(new_core, U, S)
    
        ! Update core k+1
        n_next = size(tt%cores(k+1)%data, 2)
        r_next = size(tt%cores(k+1)%data, 3)
    
        allocate(tmp3(r_new, n_next, r_next))
        tmp3 = reshape( matmul(Vt, reshape(tt%cores(k+1)%data, [size(Vt,2), &
            n_next*r_next])), [r_new, n_next, r_next] )
    
        deallocate(tt%cores(k+1)%data)
        allocate(tt%cores(k+1)%data, source=tmp3)
        deallocate(tmp3, Vt)
    end do
    
    if (use_ranks) deallocate(ranks_list)

end subroutine tt_round


!=============================================================================
! tt_full: reconstruct the full tensor from TT cores
!   Result is a 1-D array of length product(shape); caller reshapes as needed.
!=============================================================================
function tt_full(tt) result(tensor)
    class(tt_t) :: tt
    real(dp), allocatable :: tensor(:)
    
    ! Work arrays
    real(dp), allocatable :: result_mat(:,:)   ! (prod(n_1..n_{k-1}), r_{k-1})
    real(dp), allocatable :: tmp(:,:,:)        ! intermediate after contraction
    real(dp), allocatable :: tmp2(:,:)
    
    integer :: k, r_left, n_k, r_right
    integer :: rows
    
    ! ---- first core: shape (1, n_1, r_1) -> select [1,:,:] -> (n_1, r_1)
    r_right = size(tt%cores(1)%data, 3)
    n_k     = size(tt%cores(1)%data, 2)
    
    allocate(result_mat(n_k, r_right))
    result_mat = tt%cores(1)%data(1,:,:)
    
    ! ---- middle cores
    do k = 2, tt%d - 1
        r_left  = size(tt%cores(k)%data, 1)
        n_k     = size(tt%cores(k)%data, 2)
        r_right = size(tt%cores(k)%data, 3)
    
        rows = size(result_mat, 1)
    
        if (size(result_mat, 2) /= r_left) then
            write(*,*) "tt_full: shape mismatch at core ", k
            write(*,*) "size(result_mat,2) =", size(result_mat,2)
            write(*,*) "r_left             =", r_left
            error stop
        end if
    
        allocate(tmp(rows, n_k, r_right))
        tmp = reshape( matmul(result_mat, reshape(tt%cores(k)%data, &
            [r_left, n_k*r_right])), [rows, n_k, r_right] )
    
        deallocate(result_mat)
        allocate(result_mat(rows * n_k, r_right))
        result_mat = reshape(tmp, [rows * n_k, r_right])
        deallocate(tmp)
    end do
    
    ! ---- last core: (r_{d-1}, n_d, 1) -> contract, then squeeze last dim
    k       = tt%d
    r_left  = size(tt%cores(k)%data, 1)
    n_k     = size(tt%cores(k)%data, 2)
    r_right = size(tt%cores(k)%data, 3)
    rows    = size(result_mat, 1)
    
    if (size(result_mat, 2) /= r_left) then
        write(*,*) "tt_full: shape mismatch at last core"
        write(*,*) "size(result_mat,2) =", size(result_mat,2)
        write(*,*) "r_left             =", r_left
        error stop
    end if
    
    allocate(tmp(rows, n_k, r_right))
    tmp = reshape( matmul(result_mat, reshape(tt%cores(k)%data, &
        [r_left, n_k*r_right])), [rows, n_k, r_right] )
    deallocate(result_mat)
    
    allocate(tmp2(rows, n_k))
    tmp2 = tmp(:,:,1)
    deallocate(tmp)
    
    allocate(tensor(rows * n_k))
    tensor = reshape(tmp2, [rows * n_k])
    deallocate(tmp2)

end function tt_full

!=============================================================================
! UTILITY: return ranks array (length d+1)
!   ranks(1)   = 1         (left boundary)
!   ranks(k+1) = r_k       (right rank of core k)
!   ranks(d+1) = 1         (right boundary)
!=============================================================================
function tt_ranks(tt) result(ranks)
    class(tt_t), intent(in) :: tt
    integer :: ranks(tt%d + 1)

    integer :: k

    do k = 1, tt%d
        ranks(k) = size(tt%cores(k)%data, 1)
    end do
    ranks(tt%d + 1) = size(tt%cores(tt%d)%data, 3)
end function tt_ranks

!=============================================================================
! Helper: print TT shape and ranks
!=============================================================================
subroutine tt_print(tt)
    class(tt_t),      intent(in) :: tt

    integer :: ranks(tt%d + 1)
    integer :: k

    ranks = tt%ranks()
    write(*,'(A,A)', advance='no')"  shape=[ ", ""
    do k = 1, tt%d
        write(*,'(I0,A)', advance='no') tt%shape(k), " "
    end do
    write(*,'(A)', advance='no') "]  ranks=[ "
    do k = 1, tt%d + 1
        write(*,'(I0,A)', advance='no') ranks(k), " "
    end do
    write(*,'(A)') "]"
end subroutine tt_print


!=============================================================================
! UTILITY: create a new TT object by providing the list of the TT cores 
! and dimension
!=============================================================================
function tt_create(cores, d) result(tt)
    type(tt_core_t), intent(in)  :: cores(:)
    integer,         intent(in)  :: d
    type(tt_t) :: tt 

    integer :: k

    tt%d = d
    allocate(tt%cores(d))
    allocate(tt%shape(d))

    do k = 1, d
        allocate(tt%cores(k)%data, source=cores(k)%data)
        tt%shape(k) = size(cores(k)%data, 2)   ! mode dimension
    end do
end function tt_create

!=============================================================================
! tt_add: TT addition  (result ranks = sum of input ranks)
!=============================================================================
function tt_add(tt1, tt2) result(tt_out)
    type(tt_t), intent(in)  :: tt1, tt2
    type(tt_t) :: tt_out

    integer :: d, k
    integer :: r1l, n_k, r1r, r2l, r2r

    d = tt1%d
    tt_out%d = d
    allocate(tt_out%cores(d))
    allocate(tt_out%shape(d))
    tt_out%shape = tt1%shape

    do k = 1, d
        r1l = size(tt1%cores(k)%data, 1)
        n_k = size(tt1%cores(k)%data, 2)
        r1r = size(tt1%cores(k)%data, 3)
        r2l = size(tt2%cores(k)%data, 1)
        r2r = size(tt2%cores(k)%data, 3)

        if (k == 1) then
            ! Stack along right-rank dimension: (1, n, r1r+r2r)
            allocate(tt_out%cores(k)%data(1, n_k, r1r + r2r))
            tt_out%cores(k)%data(1, :, 1:r1r)        = tt1%cores(k)%data(1,:,:)
            tt_out%cores(k)%data(1, :, r1r+1:r1r+r2r) = tt2%cores(k)%data(1,:,:)

        else if (k == d) then
            ! Stack along left-rank dimension: (r1l+r2l, n, 1)
            allocate(tt_out%cores(k)%data(r1l + r2l, n_k, 1))
            tt_out%cores(k)%data(1:r1l,       :, 1) = tt1%cores(k)%data(:,:,1)
            tt_out%cores(k)%data(r1l+1:r1l+r2l, :, 1) = tt2%cores(k)%data(:,:,1)

        else
            ! Block diagonal: (r1l+r2l, n, r1r+r2r)
            allocate(tt_out%cores(k)%data(r1l + r2l, n_k, r1r + r2r))
            tt_out%cores(k)%data = 0.0_dp
            tt_out%cores(k)%data(1:r1l,         :, 1:r1r)         = tt1%cores(k)%data
            tt_out%cores(k)%data(r1l+1:r1l+r2l, :, r1r+1:r1r+r2r) = tt2%cores(k)%data
        end if
    end do
end function tt_add

!=============================================================================
! tt_mul: element-wise (Hadamard) product via Kronecker product of cores
!=============================================================================
function tt_mul(tt1, tt2) result(tt_out)
    type(tt_t), intent(in) :: tt1, tt2
    type(tt_t) :: tt_out
    
    integer :: d, k, i
    integer :: r1l, n_k, r1r, r2l, n2_k, r2r
    real(dp), allocatable :: C(:,:)
    
    if (tt1%d /= tt2%d) then
        write(*,*) "tt_mul: dimension mismatch"
        error stop
    end if
    
    if (any(tt1%shape /= tt2%shape)) then
        write(*,*) "tt_mul: tensor shape mismatch"
        error stop
    end if
    
    d = tt1%d
    tt_out%d = d
    allocate(tt_out%cores(d))
    allocate(tt_out%shape(d))
    tt_out%shape = tt1%shape
    
    do k = 1, d
        r1l = size(tt1%cores(k)%data, 1)
        n_k = size(tt1%cores(k)%data, 2)
        r1r = size(tt1%cores(k)%data, 3)
    
        r2l = size(tt2%cores(k)%data, 1)
        n2_k = size(tt2%cores(k)%data, 2)
        r2r = size(tt2%cores(k)%data, 3)
    
        if (n_k /= n2_k) then
            write(*,*) "tt_mul: mode size mismatch at core", k
            error stop
        end if
    
        allocate(tt_out%cores(k)%data(r1l*r2l, n_k, r1r*r2r))
    
        do i = 1, n_k
            call kron(tt1%cores(k)%data(:, i, :), tt2%cores(k)%data(:, i, :), C)
            tt_out%cores(k)%data(:, i, :) = C
            deallocate(C)
        end do
    end do
end function tt_mul


!=============================================================================
! kron: Kronecker product of two 2-D matrices
!=============================================================================
subroutine kron(A, B, C)
    real(dp), intent(in)               :: A(:,:), B(:,:)
    real(dp), allocatable, intent(out) :: C(:,:)
    
    integer :: ma, na, mb, nb, i, j
    
    ma = size(A, 1);  na = size(A, 2)
    mb = size(B, 1);  nb = size(B, 2)
    
    allocate(C(ma*mb, na*nb))
    
    do i = 1, ma
        do j = 1, na
            C((i-1)*mb+1 : i*mb, (j-1)*nb+1 : j*nb) = A(i,j) * B
        end do
    end do
end subroutine kron


!=============================================================================
! rank_truncation: find minimum rank to satisfy relative error eps
!=============================================================================
function rank_truncation(S, eps) result(r)
    real(dp), intent(in) :: S(:)
    real(dp), intent(in) :: eps
    integer              :: r

    integer  :: n, k
    real(dp) :: total_energy, cumsum
    real(dp), allocatable :: S_sq(:), rel_err(:)

    n = size(S)
    allocate(S_sq(n), rel_err(n))

    S_sq       = S**2
    total_energy = sum(S_sq)

    ! cumsum from tail: rel_err(k) = sqrt( sum(S_sq(k:)) / total )
    if (total_energy > 0.0) then
        cumsum = 0.0_dp
        do k = n, 1, -1
            cumsum = cumsum + S_sq(k)
            rel_err(k) = sqrt(cumsum / total_energy)
        end do
    else
        rel_err = 0.0
    end if

    ! Find largest k such that rel_err(k) >= eps  (i.e. we need k singular values)
    r = 1
    do k = 1, n
        if (rel_err(k) >= eps) r = k
    end do

    deallocate(S_sq, rel_err)
end function rank_truncation

!=============================================================================
! fast_svd: QR-preconditioned SVD (mirrors Python fast_svd)
!   Returns U (m x k), S (k), Vt (k x n),  k = min(m,n)
!=============================================================================
subroutine fast_svd(X, U, S, Vt)
    real(dp), intent(in)               :: X(:,:)
    real(dp), allocatable, intent(out) :: U(:,:), S(:), Vt(:,:)

    integer  :: m, n, k
    real(dp) :: aspect
    real(dp), allocatable :: Q(:,:), R(:,:), Xt(:,:)
    real(dp), allocatable :: U_tmp(:,:), Vt_tmp(:,:)

    m      = size(X, 1)
    n      = size(X, 2)
    k      = min(m, n)
    aspect = 1.5_dp

    if (real(m, dp) >= aspect * real(n, dp)) then
        ! Tall case: QR then SVD(R)
        call qr_decomp(X, Q, R)                      ! Q: (m,k), R: (k,n)
        call lapack_svd(R, U_tmp, S, Vt)              ! U_tmp:(k,k), S:(k), Vt:(k,n)
        allocate(U(m, k))
        U = matmul(Q, U_tmp)
        deallocate(Q, R, U_tmp)

    else if (real(n, dp) >= aspect * real(m, dp)) then
        ! Wide case: QR of X^T then SVD(R^T)
        allocate(Xt(n, m))
        Xt = transpose(X)
        call qr_decomp(Xt, Q, R)                     ! Q: (n,k), R: (k,m)
        deallocate(Xt)

        allocate(Xt(m, k))
        Xt = transpose(R)                             ! Xt = R^T: (m,k)
        call lapack_svd(Xt, U, S, Vt_tmp)             ! U:(m,k), S:(k), Vt_tmp:(k,k)
        deallocate(Xt, R)

        allocate(Vt(k, n))
        Vt = matmul(Vt_tmp, transpose(Q))
        deallocate(Q, Vt_tmp)

    else
        ! Moderately shaped: direct SVD
        call lapack_svd(X, U, S, Vt)
    end if
end subroutine fast_svd

!=============================================================================
! lapack_svd: thin SVD via LAPACK dgesvd
!   U (m x k),  S (k),  Vt (k x n),  k = min(m, n)
!=============================================================================
subroutine lapack_svd(X, U, S, Vt)
    real(dp), intent(in)               :: X(:,:)
    real(dp), allocatable, intent(out) :: U(:,:), S(:), Vt(:,:)

    integer  :: m, n, k, lwork, info
    real(dp), allocatable :: A(:,:), work(:)

    ! LAPACK interface
    interface
        subroutine dgesvd(jobu, jobvt, m, n, a, lda, s, u, ldu, vt, ldvt, &
                          work, lwork, info)
            character, intent(in)    :: jobu, jobvt
            integer,   intent(in)    :: m, n, lda, ldu, ldvt, lwork
            integer,   intent(out)   :: info
            real(8),   intent(inout) :: a(lda,*)
            real(8),   intent(out)   :: s(*), u(ldu,*), vt(ldvt,*)
            real(8),   intent(out)   :: work(*)
        end subroutine dgesvd
    end interface

    m = size(X, 1)
    n = size(X, 2)
    k = min(m, n)

    allocate(A(m, n),   source=X)
    allocate(U(m, k))
    allocate(S(k))
    allocate(Vt(k, n))

    ! Workspace query
    lwork = -1
    allocate(work(1))
    call dgesvd('S', 'S', m, n, A, m, S, U, m, Vt, k, work, lwork, info)
    lwork = int(work(1))
    deallocate(work)
    allocate(work(lwork))

    call dgesvd('S', 'S', m, n, A, m, S, U, m, Vt, k, work, lwork, info)
    if (info /= 0) error stop 'lapack_svd: dgesvd failed'

    deallocate(A, work)
end subroutine lapack_svd

!=============================================================================
! qr_decomp: thin QR via LAPACK dgeqrf + dorgqr
!   Q (m x k),  R (k x n),  k = min(m, n)
!=============================================================================
subroutine qr_decomp(X, Q, R)
    real(dp), intent(in)               :: X(:,:)
    real(dp), allocatable, intent(out) :: Q(:,:), R(:,:)

    integer  :: m, n, k, lwork, info, i, j
    real(dp), allocatable :: A(:,:), tau(:), work(:)

    ! LAPACK interfaces
    interface
        subroutine dgeqrf(m, n, a, lda, tau, work, lwork, info)
            integer, intent(in)    :: m, n, lda, lwork
            integer, intent(out)   :: info
            real(8), intent(inout) :: a(lda,*)
            real(8), intent(out)   :: tau(*), work(*)
        end subroutine dgeqrf

        subroutine dorgqr(m, n, k, a, lda, tau, work, lwork, info)
            integer, intent(in)    :: m, n, k, lda, lwork
            integer, intent(out)   :: info
            real(8), intent(inout) :: a(lda,*)
            real(8), intent(in)    :: tau(*)
            real(8), intent(out)   :: work(*)
        end subroutine dorgqr
    end interface

    m = size(X, 1)
    n = size(X, 2)
    k = min(m, n)

    allocate(A(m, n), source=X)
    allocate(tau(k))

    ! QR factorisation
    lwork = -1
    allocate(work(1))
    call dgeqrf(m, n, A, m, tau, work, lwork, info)
    lwork = int(work(1))
    deallocate(work)
    allocate(work(lwork))
    call dgeqrf(m, n, A, m, tau, work, lwork, info)
    if (info /= 0) error stop 'qr_decomp: dgeqrf failed'
    deallocate(work)

    ! Extract upper-triangular R (k x n)
    allocate(R(k, n))
    R = 0.0_dp
    do i = 1, k
        do j = i, n
            R(i, j) = A(i, j)
        end do
    end do

    ! Form Q  (m x k)
    lwork = -1
    allocate(work(1))
    call dorgqr(m, k, k, A, m, tau, work, lwork, info)
    lwork = int(work(1))
    deallocate(work)
    allocate(work(lwork))
    call dorgqr(m, k, k, A, m, tau, work, lwork, info)
    if (info /= 0) error stop 'qr_decomp: dorgqr failed'

    allocate(Q(m, k))
    Q = A(1:m, 1:k)

    deallocate(A, tau, work)
end subroutine qr_decomp

!=============================================================================
! tt_svd: TT-SVD algorithm (left-to-right SVD unfolding)
!=============================================================================
subroutine tt_svd(tensor, shape_in, d, ranks_in, eps, tt_out)
    real(dp),  intent(in)           :: tensor(:)      ! flattened input tensor
    integer,   intent(in)           :: shape_in(:)    ! original shape, length d
    integer,   intent(in)           :: d
    integer,   optional, intent(in) :: ranks_in(:)    ! length d-1, or absent
    real(dp),  optional, intent(in) :: eps
    type(tt_t), intent(out)         :: tt_out

    integer  :: k, r_prev, n_k, r_k, s_remaining
    integer  :: init_rank
    real(dp) :: teps
    logical  :: use_ranks
    integer, allocatable :: ranks_list(:)

    real(dp), allocatable :: C(:,:), U(:,:), S(:), Vt(:,:)
    real(dp), allocatable :: US(:,:)

    ! ---- defaults
    teps      = 1.0e-10_dp
    use_ranks = present(ranks_in)
    if (present(eps)) teps = eps

    if (use_ranks) then
        allocate(ranks_list(d-1))
        ranks_list = ranks_in
    end if

    tt_out%d = d
    allocate(tt_out%cores(d))
    allocate(tt_out%shape(d), source=shape_in)

    ! Unfold tensor into 2-D and sweep left to right
    s_remaining = size(tensor)
    allocate(C(1, s_remaining))
    C(1,:) = tensor
    r_prev = 1

    do k = 1, d - 1
        n_k = shape_in(k)
        ! Reshape C to (r_prev * n_k,  rest)
        s_remaining = s_remaining / n_k
        C = reshape(C, [r_prev * n_k, s_remaining])

        call fast_svd(C, U, S, Vt)
        deallocate(C)

        init_rank = size(S)
        if (use_ranks) then
            r_k = min(ranks_list(k), init_rank)
        else
            r_k = rank_truncation(S, teps)
            r_k = max(1, min(r_k, init_rank))
        end if

        U  = U(:,  1:r_k)
        S  = S(    1:r_k)
        Vt = Vt(1:r_k, :)

        ! Core k: (r_prev, n_k, r_k) = reshape(U @ diag(S))
        allocate(US(size(U,1), r_k))
        US = U * spread(S, 1, size(U,1))
        allocate(tt_out%cores(k)%data(r_prev, n_k, r_k))
        tt_out%cores(k)%data = reshape(US, [r_prev, n_k, r_k])
        deallocate(US, U, S)

        ! C <- Vt for next iteration
        allocate(C(r_k, s_remaining))
        C = Vt
        deallocate(Vt)

        r_prev = r_k
    end do

    ! Last core: (r_prev, n_d, 1)
    allocate(tt_out%cores(d)%data(r_prev, shape_in(d), 1))
    tt_out%cores(d)%data = reshape(C, [r_prev, shape_in(d), 1])
    deallocate(C)

    if (use_ranks) deallocate(ranks_list)
end subroutine tt_svd

!=============================================================================
! randomized_svd: randomised SVD with power iteration
!=============================================================================
subroutine randomized_svd(X, rank, U, S, Vt, n_oversamples, n_iter)
    real(dp), intent(in)               :: X(:,:)
    integer,  intent(in)               :: rank
    real(dp), allocatable, intent(out) :: U(:,:), S(:), Vt(:,:)
    integer,  optional, intent(in)     :: n_oversamples
    integer,  optional, intent(in)     :: n_iter

    integer  :: m, n, p, iter, nover, nit
    real(dp), allocatable :: Omega(:,:), Y(:,:), Q(:,:), R_tmp(:,:)
    real(dp), allocatable :: B(:,:), U_tilde(:,:)

    m    = size(X, 1)
    n    = size(X, 2)
    nover = 10;  if (present(n_oversamples)) nover = n_oversamples
    nit   = 2;   if (present(n_iter))        nit   = n_iter

    p = rank + nover

    ! Step 1: random test matrix
    allocate(Omega(n, p))
    call random_number(Omega)
    ! Centre: N(0,1) approximation via Box-Muller is not needed here;
    ! uniform random is sufficient for the range finder in practice.
    ! For a proper Gaussian: use intrinsic or replace with LAPACK dlarnv.

    ! Step 2: Y = X @ Omega
    allocate(Y(m, p))
    Y = matmul(X, Omega)
    deallocate(Omega)

    ! Step 3: power iteration  Y <- X @ X^T @ Y
    do iter = 1, nit
        Y = matmul(X, matmul(transpose(X), Y))
    end do

    ! Step 4: Orthogonalise Y
    call qr_decomp(Y, Q, R_tmp)
    deallocate(Y, R_tmp)

    ! Step 5: B = Q^T @ X
    allocate(B(size(Q,2), n))
    B = matmul(transpose(Q), X)

    ! Step 6: SVD of B
    call lapack_svd(B, U_tilde, S, Vt)
    deallocate(B)

    ! Step 7: U = Q @ U_tilde
    allocate(U(m, size(U_tilde,2)))
    U = matmul(Q, U_tilde)
    deallocate(Q, U_tilde)

    ! Truncate to requested rank
    U  = U(:,  1:rank)
    S  = S(    1:rank)
    Vt = Vt(1:rank, :)
end subroutine randomized_svd

!=============================================================================
! tt_rand: TT decomposition using randomised SVD
!=============================================================================
subroutine tt_rand(tensor, shape_in, d, ranks_in, eps, tt_out, &
                   max_rank, n_oversamples, n_iter)
    real(dp),  intent(in)            :: tensor(:)
    integer,   intent(in)            :: shape_in(:)
    integer,   intent(in)            :: d
    integer,   optional, intent(in)  :: ranks_in(:)
    real(dp),  optional, intent(in)  :: eps
    type(tt_t), intent(out)          :: tt_out
    integer,   optional, intent(in)  :: max_rank
    integer,   optional, intent(in)  :: n_oversamples
    integer,   optional, intent(in)  :: n_iter

    integer  :: k, r_prev, n_k, r_k, s_remaining
    integer  :: init_rank, mrank, nover, nit
    real(dp) :: teps
    logical  :: use_ranks
    integer, allocatable :: ranks_list(:)

    real(dp), allocatable :: C(:,:), U(:,:), S(:), Vt(:,:), US(:,:)

    teps      = 1.0e-10_dp
    mrank     = 100
    nover     = 10
    nit       = 2
    use_ranks = present(ranks_in)

    if (present(eps))          teps  = eps
    if (present(max_rank))     mrank = max_rank
    if (present(n_oversamples)) nover = n_oversamples
    if (present(n_iter))        nit   = n_iter

    if (use_ranks) then
        allocate(ranks_list(d-1))
        ranks_list = ranks_in
    end if

    tt_out%d = d
    allocate(tt_out%cores(d))
    allocate(tt_out%shape(d), source=shape_in)

    s_remaining = size(tensor)
    allocate(C(1, s_remaining))
    C(1,:) = tensor
    r_prev = 1

    do k = 1, d - 1
        n_k = shape_in(k)
        s_remaining = s_remaining / n_k
        C = reshape(C, [r_prev * n_k, s_remaining])

        init_rank = min(r_prev * n_k, s_remaining)

        if (use_ranks) then
            r_k = min(init_rank, ranks_list(k), mrank)
            call randomized_svd(C, r_k, U, S, Vt, &
                                n_oversamples=nover, n_iter=nit)
        else
            r_k = min(init_rank, mrank)
            call randomized_svd(C, r_k, U, S, Vt, &
                                n_oversamples=nover, n_iter=nit)
            r_k = min(rank_truncation(S, teps), r_k)
            r_k = max(1, r_k)
            U  = U(:,  1:r_k)
            S  = S(    1:r_k)
            Vt = Vt(1:r_k, :)
        end if

        allocate(US(size(U,1), r_k))
        US = U * spread(S, 1, size(U,1))
        allocate(tt_out%cores(k)%data(r_prev, n_k, r_k))
        tt_out%cores(k)%data = reshape(US, [r_prev, n_k, r_k])
        deallocate(US, U, S)

        deallocate(C)
        allocate(C(r_k, s_remaining))
        C = Vt
        deallocate(Vt)
        r_prev = r_k
    end do

    allocate(tt_out%cores(d)%data(r_prev, shape_in(d), 1))
    tt_out%cores(d)%data = reshape(C, [r_prev, shape_in(d), 1])
    deallocate(C)

    if (use_ranks) deallocate(ranks_list)
end subroutine tt_rand

!=============================================================================
! tt_zeros: create a rank-1 TT tensor of zeros
!=============================================================================
subroutine tt_zeros(shape_in, d, tt_out)
    integer,    intent(in)  :: shape_in(:)
    integer,    intent(in)  :: d
    type(tt_t), intent(out) :: tt_out

    integer :: k

    tt_out%d = d
    allocate(tt_out%cores(d))
    allocate(tt_out%shape(d), source=shape_in)

    do k = 1, d
        allocate(tt_out%cores(k)%data(1, shape_in(k), 1))
        tt_out%cores(k)%data = 0.0_dp
    end do
end subroutine tt_zeros

!=============================================================================
! compute_compression_ratio
!=============================================================================
function compute_compression_ratio(tt) result(ratio)
    type(tt_t), intent(in) :: tt
    real(dp)               :: ratio

    integer(8) :: orig_size, tt_size
    integer    :: k

    orig_size = 1_8
    do k = 1, tt%d
        orig_size = orig_size * int(tt%shape(k), 8)
    end do

    tt_size = 0_8
    do k = 1, tt%d
        tt_size = tt_size + int(size(tt%cores(k)%data), 8)
    end do

    ratio = real(orig_size, dp) / real(tt_size, dp)
end function compute_compression_ratio

!=============================================================================
! compute_relative_error: ||original - tt_full|| / ||original||
!=============================================================================
function compute_relative_error(original, tt) result(rel_err)
    real(dp),   intent(in) :: original(:)   ! flattened original tensor
    type(tt_t), intent(in) :: tt
    real(dp)               :: rel_err

    real(dp), allocatable :: reconstructed(:), diff(:)

    reconstructed = tt%full()

    allocate(diff(size(original)))
    diff = original - reconstructed

    rel_err = norm2(diff) / norm2(original)

    deallocate(reconstructed, diff)
end function compute_relative_error

end module tt_fortran
