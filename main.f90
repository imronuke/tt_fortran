!==============================================================================
! main_driver.f90
!
! Driver program for the tensor_train module.
!==============================================================================
program main_driver
    use iso_fortran_env, only: dp => real64
    use tt_fortran
    implicit none

    ! ---- global pass/fail counters
    integer :: n_pass = 0
    integer :: n_fail = 0
    
    real    :: tc1, tc2

    write(*,'(A)') "============================================================"
    write(*,'(A)') "  Tensor Train module – test driver"
    write(*,'(A)') "============================================================"
    write(*,*)

    call cpu_time(tc1)
    call test_tt_zeros()
    call test_tt_svd_exact()
    call test_tt_svd_eps()
    call test_tt_svd_fixed_ranks()
    call test_tt_rand_fixed_ranks()
    call test_tt_rand_eps()
    call test_tt_full_roundtrip()
    call test_tt_get_element()
    call test_tt_add()
    call test_tt_mul()
    call test_tt_round()
    call test_tt_ranks()
    call test_compression_ratio()
    call test_relative_error()
    call test_large_tensor()
    call cpu_time(tc2)

    write(*,*)
    write(*,'(A)') "============================================================"
    write(*,'(A,I0,A,I0)') "  Results: ", n_pass, " passed,  ", n_fail, " failed"
    write(*,'(A)') "============================================================"

    if (n_fail > 0) stop 1   ! non-zero exit code so CI can detect failures

    write(*,*)""
    write(*,'(A,F7.3)')"CPU TIME :", tc2-tc1

contains

!=============================================================================
! Helper: report a single check
!=============================================================================
subroutine check(label, condition)
    character(len=*), intent(in) :: label
    logical,          intent(in) :: condition

    if (condition) then
        write(*,'(A,T55,A)') "  [PASS]  "//trim(label), ""
        n_pass = n_pass + 1
    else
        write(*,'(A,T55,A)') "  [FAIL]  "//trim(label), "  <---"
        n_fail = n_fail + 1
    end if
end subroutine check

!=============================================================================
! Helper: fill a 1-D array with deterministic pseudo-random values using
! a simple LCG so tests are reproducible without touching the RNG state.
!=============================================================================
subroutine fill_deterministic(arr, seed)
    real(dp), intent(out) :: arr(:)
    integer,  intent(in)  :: seed

    integer(8) :: state
    integer    :: i

    state = int(seed, 8)
    do i = 1, size(arr)
        state   = mod(6364136223846793005_8 * state + 1442695040888963407_8, &
                      2147483648_8)
        arr(i)  = real(state, dp) / 2147483648.0_dp   ! in [0, 1)
    end do
end subroutine fill_deterministic

!=============================================================================
! Helper: print TT label
!=============================================================================
subroutine print_tt_info(label, tt)
    character(len=*), intent(in) :: label
    type(tt_t),       intent(in) :: tt

    integer :: ranks(tt%d + 1)

    ranks = tt%ranks()
    write(*,'(4X, A)', advance='no') trim(label)
    call tt%print()
end subroutine print_tt_info

!=============================================================================
! TEST 1: tt_zeros
!=============================================================================
subroutine test_tt_zeros()
    type(tt_t)            :: tz
    real(dp), allocatable :: full(:)
    integer               :: shp(3)

    write(*,'(A)') "--- Test 1: tt_zeros ---"

    shp = [4, 5, 6]
    call tt_zeros(shp, 3, tz)
    full = tz%full()

    call check("tt_zeros: d=3", tz%d == 3)
    call check("tt_zeros: shape correct", all(tz%shape == shp))
    call check("tt_zeros: all elements zero", maxval(abs(full)) < 1.0e-14_dp)
    call check("tt_zeros: rank-1 everywhere", all(tz%ranks() == 1))

    call tz%destroy()
    write(*,*)
end subroutine test_tt_zeros

!=============================================================================
! TEST 2: tt_svd exact reconstruction (rank-1 tensor = outer product)
!=============================================================================
subroutine test_tt_svd_exact()
    !  Build a rank-1 tensor T(i,j,k) = a(i)*b(j)*c(k) and verify that
    !  tt_svd recovers it exactly (eps=1e-12).
    type(tt_t)            :: tt
    real(dp)              :: a(5), b(6), c(7)
    real(dp)              :: tensor(5*6*7)
    real(dp), allocatable :: full(:)
    integer               :: i, j, k, idx
    integer               :: shp(3)
    real(dp)              :: err

    write(*,'(A)') "--- Test 2: tt_svd exact (rank-1 outer product) ---"

    call fill_deterministic(a, 11)
    call fill_deterministic(b, 22)
    call fill_deterministic(c, 33)

    idx = 0
    do k = 1, 7
        do j = 1, 6
            do i = 1, 5
                idx = idx + 1
                tensor(idx) = a(i) * b(j) * c(k)
            end do
        end do
    end do

    shp = [5, 6, 7]
    call tt_svd(tensor, shp, 3, eps=1.0e-12_dp, tt_out=tt)
    full = tt%full()

    err = norm2(tensor - full) / norm2(tensor)

    call check("tt_svd exact: relative error < 1e-10", err < 1.0e-10_dp)
    call check("tt_svd exact: rank-1 (outer product)", maxval(tt%ranks()) <= 2)
    call print_tt_info("  tt_svd exact:", tt)

    call tt%destroy()
    write(*,*)
end subroutine test_tt_svd_exact

!=============================================================================
! TEST 3: tt_svd with eps threshold on a generic tensor
!=============================================================================
subroutine test_tt_svd_eps()
    type(tt_t)            :: tt
    real(dp)              :: tensor(4*5*6*7)
    real(dp), allocatable :: full(:)
    integer               :: shp(4)
    real(dp)              :: err, ratio

    write(*,'(A)') "--- Test 3: tt_svd with eps threshold ---"

    call fill_deterministic(tensor, 42)
    shp = [4, 5, 6, 7]
    call tt_svd(tensor, shp, 4, eps=1.0e-6_dp, tt_out=tt)
    full = tt%full()

    err   = norm2(tensor - full) / norm2(tensor)
    ratio = compute_compression_ratio(tt)

    call check("tt_svd eps: relative error < 1e-5", err < 1.0e-5_dp)
    call check("tt_svd eps: TT object has d=4", tt%d == 4)
    call print_tt_info("  tt_svd eps:", tt)
    write(*,'(4X,A,F8.4)') "  compression ratio = ", ratio

    call tt%destroy()
    write(*,*)
end subroutine test_tt_svd_eps

!=============================================================================
! TEST 4: tt_svd with fixed ranks
!=============================================================================
subroutine test_tt_svd_fixed_ranks()
    type(tt_t)            :: tt
    real(dp)              :: tensor(6*7*8)
    real(dp), allocatable :: full(:)
    integer               :: shp(3), rks(2)
    real(dp)              :: err
    integer               :: ranks_out(4)

    write(*,'(A)') "--- Test 4: tt_svd with fixed ranks=[3,3] ---"

    call fill_deterministic(tensor, 99)
    shp = [6, 7, 8]
    rks = [3, 3]
    call tt_svd(tensor, shp, 3, ranks_in=rks, tt_out=tt)

    ranks_out = tt%ranks()
    full = tt%full()
    err = norm2(tensor - full) / norm2(tensor)

    call check("tt_svd fixed ranks: inner ranks <= 3", &
               ranks_out(2) <= 3 .and. ranks_out(3) <= 3)
    call check("tt_svd fixed ranks: boundary ranks = 1", &
               ranks_out(1) == 1 .and. ranks_out(4) == 1)
    call print_tt_info("  tt_svd fixed:", tt)
    write(*,'(4X,A,ES10.3)') "  relative error = ", err

    call tt%destroy()
    write(*,*)
end subroutine test_tt_svd_fixed_ranks

!=============================================================================
! TEST 5: tt_rand with fixed ranks
!=============================================================================
subroutine test_tt_rand_fixed_ranks()
    type(tt_t)            :: tt
    real(dp)              :: tensor(8*9*10)
    real(dp), allocatable :: full(:)
    integer               :: shp(3), rks(2)
    real(dp)              :: err
    integer               :: ranks_out(4)

    write(*,'(A)') "--- Test 5: tt_rand with fixed ranks=[4,4] ---"

    call fill_deterministic(tensor, 77)
    shp = [8, 9, 10]
    rks = [4, 4]
    call tt_rand(tensor, shp, 3, ranks_in=rks, tt_out=tt, &
                 n_oversamples=10, n_iter=2)

    ranks_out = tt%ranks()
    full = tt%full()
    err = norm2(tensor - full) / norm2(tensor)

    call check("tt_rand fixed ranks: inner ranks <= 4", &
               ranks_out(2) <= 4 .and. ranks_out(3) <= 4)
    call check("tt_rand fixed ranks: boundary ranks = 1", &
               ranks_out(1) == 1 .and. ranks_out(4) == 1)
    call print_tt_info("  tt_rand fixed:", tt)
    write(*,'(4X,A,ES10.3)') "  relative error = ", err

    call tt%destroy()
    write(*,*)
end subroutine test_tt_rand_fixed_ranks

!=============================================================================
! TEST 6: tt_rand with eps threshold
!=============================================================================
subroutine test_tt_rand_eps()
    type(tt_t)            :: tt
    real(dp)              :: tensor(5*6*7*8)
    real(dp), allocatable :: full(:)
    integer               :: shp(4)
    real(dp)              :: err

    write(*,'(A)') "--- Test 6: tt_rand with eps threshold ---"

    call fill_deterministic(tensor, 55)
    shp = [5, 6, 7, 8]
    call tt_rand(tensor, shp, 4, eps=1.0e-4_dp, tt_out=tt, &
                 max_rank=50, n_oversamples=10, n_iter=3)
    full = tt%full()
    err = norm2(tensor - full) / norm2(tensor)

    call check("tt_rand eps: relative error < 1e-3", err < 1.0e-3_dp)
    call check("tt_rand eps: d=4", tt%d == 4)
    call print_tt_info("  tt_rand eps:", tt)
    write(*,'(4X,A,ES10.3)') "  relative error = ", err

    call tt%destroy()
    write(*,*)
end subroutine test_tt_rand_eps

!=============================================================================
! TEST 7: tt_full round-trip  (tt_svd -> tt_full)
!=============================================================================
subroutine test_tt_full_roundtrip()
    type(tt_t)            :: tt
    real(dp)              :: tensor(3*4*5)
    real(dp), allocatable :: full(:)
    integer               :: shp(3)
    real(dp)              :: err

    write(*,'(A)') "--- Test 7: tt_full round-trip ---"

    call fill_deterministic(tensor, 101)
    shp = [3, 4, 5]
    call tt_svd(tensor, shp, 3, eps=1.0e-14_dp, tt_out=tt)
    full = tt%full()
    err = norm2(tensor - full) / norm2(tensor)

    call check("tt_full round-trip: error < 1e-12", err < 1.0e-12_dp)
    call check("tt_full round-trip: size correct", size(full) == 3*4*5)

    call tt%destroy()
    write(*,*)
end subroutine test_tt_full_roundtrip

!=============================================================================
! TEST 8: tt_get_element – spot-check several entries
!=============================================================================
subroutine test_tt_get_element()
    type(tt_t)            :: tt
    real(dp)              :: tensor(4*5*6)
    real(dp), allocatable :: full(:)
    integer               :: shp(3)
    integer               :: idx(3)
    real(dp)              :: val_tt, val_ref
    integer               :: i, j, k, flat
    logical               :: ok

    write(*,'(A)') "--- Test 8: tt_get_element ---"

    call fill_deterministic(tensor, 202)
    shp = [4, 5, 6]
    call tt_svd(tensor, shp, 3, eps=1.0e-14_dp, tt_out=tt)
    full = tt%full()

    ok = .true.
    ! Check every element for this small tensor
    flat = 0
    do k = 1, 6
        do j = 1, 5
            do i = 1, 4
                flat    = flat + 1
                idx     = [i, j, k]
                val_tt  = tt%entry(idx)
                val_ref = full(flat)
                if (abs(val_tt - val_ref) > 1.0e-10_dp * (abs(val_ref) + 1.0_dp)) then
                    ok = .false.
                end if
            end do
        end do
    end do

    call check("tt_get_element: all entries match tt_full", ok)

    call tt%destroy()
    write(*,*)
end subroutine test_tt_get_element

!=============================================================================
! TEST 9: tt_add
!=============================================================================
subroutine test_tt_add()
    type(tt_t)            :: tt1, tt2, tt_sum, tt_rounded
    real(dp)              :: t1(3*4*5), t2(3*4*5)
    real(dp), allocatable :: full_sum(:)
    integer               :: shp(3)
    real(dp)              :: err
    integer               :: ranks_sum(4)

    write(*,'(A)') "--- Test 9: tt_add ---"

    call fill_deterministic(t1, 303)
    call fill_deterministic(t2, 404)
    shp = [3, 4, 5]

    call tt_svd(t1, shp, 3, eps=1.0e-12_dp, tt_out=tt1)
    call tt_svd(t2, shp, 3, eps=1.0e-12_dp, tt_out=tt2)
    tt_sum = tt1 + tt2

    full_sum = tt_sum%full()
    err = norm2((t1 + t2) - full_sum) / norm2(t1 + t2)

    ranks_sum = tt_sum%ranks()

    call check("tt_add: relative error < 1e-10", err < 1.0e-10_dp)
    call check("tt_add: boundary ranks = 1", &
               ranks_sum(1) == 1 .and. ranks_sum(4) == 1)
    call check("tt_add: d preserved", tt_sum%d == 3)
    call print_tt_info("  tt1:", tt1)
    call print_tt_info("  tt2:", tt2)
    call print_tt_info("  tt_sum:", tt_sum)
    write(*,*) ""
    write(*,*) "  After rounding"
    tt_rounded = tt_sum%copy()
    
    ! Round with a relaxed eps
    call tt_rounded%round(eps=1.0e-1_dp)
    full_sum = tt_rounded%full()
    err = norm2((t1 + t2) - full_sum) / norm2(t1 + t2)
    call check("tt_add: relative error < 1e-10", err < 1.0e-10_dp)
    call print_tt_info("  tt_rounded:", tt_rounded)

    call tt1%destroy()
    call tt2%destroy()
    call tt_sum%destroy()
    write(*,*)
end subroutine test_tt_add

!=============================================================================
! TEST 10: tt_mul  (Hadamard product)
!=============================================================================
subroutine test_tt_mul()
    type(tt_t)            :: tt1, tt2, tt_prod
    real(dp)              :: t1(3*4*5), t2(3*4*5)
    real(dp), allocatable :: full_prod(:)
    integer               :: shp(3)
    real(dp)              :: err

    write(*,'(A)') "--- Test 10: tt_mul (Hadamard) ---"

    call fill_deterministic(t1, 505)
    call fill_deterministic(t2, 606)
    shp = [3, 4, 5]

    call tt_svd(t1, shp, 3, eps=1.0e-12_dp, tt_out=tt1)
    call tt_svd(t2, shp, 3, eps=1.0e-12_dp, tt_out=tt2)
    tt_prod = tt1 * tt2

    full_prod = tt_prod%full()
    err = norm2((t1 * t2) - full_prod) / norm2(t1 * t2)

    call check("tt_mul: relative error < 1e-10", err < 1.0e-10_dp)
    call check("tt_mul: d preserved", tt_prod%d == 3)
    call print_tt_info("  tt_1:", tt1)
    call print_tt_info("  tt_2:", tt2)
    call print_tt_info("  tt_prod:", tt_prod)

    call tt1%destroy()
    call tt2%destroy()
    call tt_prod%destroy()
    write(*,*)
end subroutine test_tt_mul

!=============================================================================
! TEST 11: tt_round – verify ranks decrease and error stays small
!=============================================================================
subroutine test_tt_round()
    type(tt_t)            :: tt, tt_rounded
    type(tt_core_t)       :: cores(3)
    real(dp), allocatable :: full_orig(:), full_round(:)
    integer               :: shp(3)
    real(dp)              :: err
    integer               :: max_rank_before, max_rank_after
    integer               :: ranks_b(4), ranks_a(4)
    integer               :: k

    write(*,'(A)') "--- Test 11: tt_round ---"
    
    shp = [6, 7, 8]

    ! Create a very low-rank TT cores
    allocate(cores(1)%data(1,6,10))
    allocate(cores(2)%data(10,7,10))
    allocate(cores(3)%data(10,8,1))
    
    cores(1)%data = 0.0
    do k = 1, 6
        cores(1)%data(:,k,:) = 1.0
    end do
    cores(2)%data = 0.0
    do k = 1, 7
        cores(2)%data(:,k,:) = 2.0
    end do
    cores(3)%data = 0.0
    do k = 1, 8
        cores(3)%data(:,k,:) = 3.0
    end do

    ! create tt from cores data
    tt = tt_create(cores, 3)
    full_orig = tt%full()

    ranks_b = tt%ranks()
    max_rank_before = maxval(ranks_b)

    ! Deep-copy tt into tt_rounded manually (copy cores)
    tt_rounded = tt%copy()

    ! Round with a relaxed eps
    call tt_rounded%round(eps=1.0e-3_dp)

    full_round = tt_rounded%full()
    err = norm2(full_orig - full_round) / norm2(full_orig)

    ranks_a = tt_rounded%ranks()
    max_rank_after = maxval(ranks_a)

    call check("tt_round: err after  rounding < 1e-3",  err  < 1.0e-3_dp)
    call check("tt_round: ranks did not increase", max_rank_after <= max_rank_before)
    call print_tt_info("  before round:", tt)
    call print_tt_info("  after  round:", tt_rounded)

    call tt%destroy()
    call tt_rounded%destroy()
    write(*,*)
end subroutine test_tt_round

!=============================================================================
! TEST 12: tt_ranks structure check
!=============================================================================
subroutine test_tt_ranks()
    type(tt_t) :: tt
    real(dp)   :: tensor(2*3*4*5)
    integer    :: shp(4), rks(3), ranks_out(5)

    write(*,'(A)') "--- Test 12: tt_ranks boundary conditions ---"

    call fill_deterministic(tensor, 808)
    shp = [2, 3, 4, 5]
    rks = [2, 3, 2]
    call tt_svd(tensor, shp, 4, ranks_in=rks, tt_out=tt)

    ranks_out = tt%ranks()

    call check("tt_ranks: left boundary = 1",  ranks_out(1) == 1)
    call check("tt_ranks: right boundary = 1", ranks_out(5) == 1)
    call check("tt_ranks: inner rank 1 <= 2",  ranks_out(2) <= 2)
    call check("tt_ranks: inner rank 2 <= 3",  ranks_out(3) <= 3)
    call check("tt_ranks: inner rank 3 <= 2",  ranks_out(4) <= 2)

    call tt%destroy()
    write(*,*)
end subroutine test_tt_ranks

!=============================================================================
! TEST 13: compression ratio is reasonable
!=============================================================================
subroutine test_compression_ratio()
    type(tt_t) :: tt
    real(dp),allocatable   :: tensor(:)
    integer    :: shp(4)
    real(dp)   :: ratio

    write(*,'(A)') "--- Test 13: compute_compression_ratio ---"
    allocate(tensor(10*10*10*10))

    call fill_deterministic(tensor, 909)
    shp = [10, 10, 10, 10]
    call tt_svd(tensor, shp, 4, eps=1.0e-4_dp, tt_out=tt)

    ratio = compute_compression_ratio(tt)

    call check("compression_ratio: ratio > 0", ratio > 0.0_dp)
    write(*,'(4X,A,F8.3)') "  compression ratio = ", ratio

    call tt%destroy()
    write(*,*)
end subroutine test_compression_ratio

!=============================================================================
! TEST 14: compute_relative_error matches manual calculation
!=============================================================================
subroutine test_relative_error()
    type(tt_t)            :: tt
    real(dp)              :: tensor(5*5*5)
    real(dp), allocatable :: full(:)
    integer               :: shp(3)
    real(dp)              :: err_manual, err_fn

    write(*,'(A)') "--- Test 14: compute_relative_error ---"

    call fill_deterministic(tensor, 1010)
    shp = [5, 5, 5]
    call tt_svd(tensor, shp, 3, eps=1.0e-6_dp, tt_out=tt)
    full = tt%full()

    err_manual = norm2(tensor - full) / norm2(tensor)
    err_fn     = compute_relative_error(tensor, tt)

    call check("relative_error: function matches manual calc", &
               abs(err_fn - err_manual) < 1.0e-14_dp)
    write(*,'(4X,A,ES12.4)') "  relative error = ", err_fn

    call tt%destroy()
    write(*,*)
end subroutine test_relative_error

!=============================================================================
! TEST 15: larger tensor stress test
!=============================================================================
subroutine test_large_tensor()
    type(tt_t)            :: tt_s, tt_r
    real(dp), allocatable :: tensor(:)
    real(dp), allocatable :: full_s(:), full_r(:)
    integer               :: shp(5)
    integer               :: total
    real(dp)              :: err_s, err_r, ratio_s, ratio_r
    
    write(*,'(A)') "--- Test 15: larger low-rank tensor (12x13x14x11x10) ---"
    
    shp   = [12, 13, 14, 11, 10]
    total = product(shp)
    allocate(tensor(total))
    
    ! Build a structured low-rank tensor instead of deterministic random data
    call fill_lowrank_tensor_5d(tensor, shp, rank_cp=3)
    
    ! tt_svd
    call tt_svd(tensor, shp, 5, eps=1.0e-5_dp, tt_out=tt_s)
    full_s = tt_s%full()
    err_s   = norm2(tensor - full_s)  / norm2(tensor)
    ratio_s = compute_compression_ratio(tt_s)
    
    ! tt_rand
    call tt_rand(tensor, shp, 5, eps=1.0e-3_dp, tt_out=tt_r, &
                 max_rank=30, n_oversamples=10, n_iter=2)
    full_r = tt_r%full()
    err_r   = norm2(tensor - full_r)  / norm2(tensor)
    ratio_r = compute_compression_ratio(tt_r)
    
    call check("large tt_svd:  error < 1e-4",  err_s < 1.0e-4_dp)
    call check("large tt_rand: error < 1e-2",  err_r < 1.0e-2_dp)
    call check("large tt_svd:  compression > 1", ratio_s > 1.0_dp)
    call check("large tt_rand: compression > 1", ratio_r > 1.0_dp)
    
    call print_tt_info("  tt_svd  large:", tt_s)
    write(*,'(4X,A,ES10.3,A,F8.3)') &
        "  err=", err_s, "  ratio=", ratio_s
    
    call print_tt_info("  tt_rand large:", tt_r)
    write(*,'(4X,A,ES10.3,A,F8.3)') &
        "  err=", err_r, "  ratio=", ratio_r
    
    call tt_s%destroy()
    call tt_r%destroy()
    deallocate(tensor, full_s, full_r)
    write(*,*)

end subroutine test_large_tensor


subroutine fill_lowrank_tensor_5d(tensor, shp, rank_cp)
    real(dp), intent(out) :: tensor(:)
    integer,  intent(in)  :: shp(5)
    integer,  intent(in)  :: rank_cp
    
    real(dp), allocatable :: A1(:,:), A2(:,:), A3(:,:), A4(:,:), A5(:,:)
    integer :: i1, i2, i3, i4, i5, a, idx
    
    allocate(A1(shp(1), rank_cp))
    allocate(A2(shp(2), rank_cp))
    allocate(A3(shp(3), rank_cp))
    allocate(A4(shp(4), rank_cp))
    allocate(A5(shp(5), rank_cp))
    
    ! Deterministic factor matrices with smooth low-rank structure
    do a = 1, rank_cp
        do i1 = 1, shp(1)
            A1(i1,a) = sin(0.13_dp * a * i1) + 0.10_dp * a
        end do
        do i2 = 1, shp(2)
            A2(i2,a) = cos(0.11_dp * a * i2) + 0.05_dp * a
        end do
        do i3 = 1, shp(3)
            A3(i3,a) = sin(0.07_dp * a * i3) + cos(0.03_dp * a * i3)
        end do
        do i4 = 1, shp(4)
            A4(i4,a) = 1.0_dp / (i4 + a)
        end do
        do i5 = 1, shp(5)
            A5(i5,a) = (-1.0_dp)**a * sin(0.09_dp * a * i5) + 0.02_dp * i5
        end do
    end do
    
    idx = 0
    do i5 = 1, shp(5)
        do i4 = 1, shp(4)
            do i3 = 1, shp(3)
                do i2 = 1, shp(2)
                    do i1 = 1, shp(1)
                        idx = idx + 1
                        tensor(idx) = 0.0_dp
                        do a = 1, rank_cp
                            tensor(idx) = tensor(idx) &
                                + A1(i1,a) * A2(i2,a) * A3(i3,a) * A4(i4,a) * A5(i5,a)
                        end do
                    end do
                end do
            end do
        end do
    end do
    
    deallocate(A1, A2, A3, A4, A5)

end subroutine fill_lowrank_tensor_5d


end program main_driver
