# tt_fortran

A Fortran implementation of the **Tensor Train (TT) decomposition**, also known as the
Matrix Product State (MPS) format. The library provides routines for constructing,
manipulating, and querying TT-format tensors, with LAPACK-backed SVD and QR kernels.

> **Note:** This is an independent educational project and is **not** a replacement for,
> nor affiliated with, [tt-fort](https://github.com/oseledets/tt-fort) — the
> production-grade Fortran computing core of the TT-Toolbox by Ivan Oseledets. If you
> need a battle-tested, feature-complete Fortran TT library, please refer to that
> repository instead.

---

## Background

A *d*-dimensional tensor **T** of shape *(n₁ × n₂ × … × n_d)* is represented in TT format as a chain of 3-D cores:

```
T(i₁, i₂, …, i_d) = G₁[i₁] · G₂[i₂] · … · G_d[i_d]
```

where each core `Gₖ` has shape `(rₖ₋₁, nₖ, rₖ)` and the *TT-ranks* `r₀=1, r₁, …, r_{d-1}, r_d=1` control the approximation quality. A full tensor of size *N = n₁·…·n_d* can be stored with only *O(d · n · r²)* numbers when ranks are small, enabling significant compression for structured tensors.

---

## Requirements

| Dependency | Notes |
|---|---|
| `gfortran` ≥ 9 (or any Fortran 2003-compliant compiler) | Tested with gfortran 12 |
| LAPACK | `dgesvd`, `dgeqrf`, `dorgqr` |
| BLAS | Required by LAPACK |

Install on Ubuntu / WSL:
```bash
sudo apt update
sudo apt install gfortran liblapack-dev libblas-dev
```
For better performance replace `libblas-dev` with `libopenblas-dev` and link with `-lopenblas` instead of `-lblas`.

---

## Files

| File | Description |
|---|---|
| `tt_fortran.f90` | The module — all types and routines |
| `main.f90` | Test driver (15 test cases) |
| `Makefile` | Build system |

---

## Building

```bash
make          # debug build with bounds-checking
make clean    # remove objects, .mod files, and executable
```

The default `Makefile` uses:
```makefile
FC      = gfortran
FCFLAGS = -fbacktrace -g -pedantic -fbounds-check \
          -ffpe-trap=invalid,overflow,underflow -Wall -std=f2008
LDLIBS  = -llapack -lblas
```

For a production build, swap in the optimised flags:
```makefile
FCFLAGS = -O3 -std=f2008
```

---

## Module reference

### Types

#### `tt_core_t`
Wrapper around a single 3-D allocatable TT-core.

```fortran
type :: tt_core_t
    real(real64), allocatable :: data(:,:,:)   ! (r_left, n_mode, r_right)
end type
```

#### `tt_t`
The main TT object. All routines consume or produce values of this type.

```fortran
type :: tt_t
    type(tt_core_t), allocatable :: cores(:)  ! d cores
    integer,         allocatable :: shape(:)  ! original tensor shape
    integer                      :: d         ! number of dimensions
contains
    procedure :: copy  => tt_copy        ! deep copy
    procedure :: destroy => tt_destroy   ! Destroy tt object
    procedure :: entry => tt_get_element ! single element access
    procedure :: round => tt_round       ! in-place rank truncation
    procedure :: full  => tt_full        ! reconstruct dense tensor
    procedure :: ranks => tt_ranks       ! query TT-ranks
    procedure :: print => tt_print       ! pretty-print info
end type
```

The arithmetic operators `+` and `*` are also overloaded for `tt_t`:

```fortran
interface operator (+)
    module procedure tt_add   ! TT addition
end interface
interface operator (*)
    module procedure tt_mul   ! element-wise (Hadamard) product
end interface
```

All indices are **1-based** following Fortran convention. Core `k` has shape `(r_{k-1}, n_k, r_k)`.

---

### Construction

#### `tt_svd` — TT-SVD decomposition
```fortran
call tt_svd(tensor, shape_in, d, ranks_in, eps, tt_out)
```
Decomposes a flattened tensor using sequential SVDs (the standard TT-SVD algorithm).

| Argument | Intent | Type | Description |
|---|---|---|---|
| `tensor` | in | `real(real64)(:)` | Flattened input tensor, size = product(shape_in) |
| `shape_in` | in | `integer(:)` | Shape of the tensor, length `d` |
| `d` | in | `integer` | Number of dimensions |
| `ranks_in` | in, optional | `integer(:)` | Fixed TT-ranks, length `d-1`. Mutually exclusive with `eps` |
| `eps` | in, optional | `real(real64)` | Relative truncation threshold. Default `1e-10` |
| `tt_out` | out | `tt_t` | Resulting TT decomposition |

Either `ranks_in` or `eps` must be provided, not both. If neither is given, `eps=1e-10` is used.

```fortran
real(real64) :: tensor(4*5*6*7)
type(tt_t)   :: tt
integer      :: shp(4)

shp = [4, 5, 6, 7]
! Adaptive rank selection
call tt_svd(tensor, shp, 4, eps=1.0e-6_real64, tt_out=tt)

! Fixed ranks
call tt_svd(tensor, shp, 4, ranks_in=[3,4,3], tt_out=tt)
```

---

#### `tt_rand` — TT decomposition via randomised SVD
```fortran
call tt_rand(tensor, shape_in, d, ranks_in, eps, tt_out, &
             max_rank, n_oversamples, n_iter, random_state)
```
Same interface as `tt_svd` but uses a randomised SVD internally, which is faster for large tensors with small target ranks.

| Argument | Intent | Type | Description |
|---|---|---|---|
| `tensor` | in | `real(real64)(:)` | Flattened input tensor |
| `shape_in` | in | `integer(:)` | Tensor shape, length `d` |
| `d` | in | `integer` | Number of dimensions |
| `ranks_in` | in, optional | `integer(:)` | Fixed TT-ranks, length `d-1` |
| `eps` | in, optional | `real(real64)` | Relative truncation threshold |
| `tt_out` | out | `tt_t` | Resulting TT decomposition |
| `max_rank` | in, optional | `integer` | Hard cap on ranks. Default `100` |
| `n_oversamples` | in, optional | `integer` | Oversampling for randomised SVD. Default `10` |
| `n_iter` | in, optional | `integer` | Power iterations for randomised SVD. Default `2` |
| `random_state` | in, optional | `integer` | Seed for reproducibility |

```fortran
call tt_rand(tensor, shp, 4, eps=1.0e-4_real64, tt_out=tt, &
             max_rank=50, n_oversamples=10, n_iter=3, random_state=42)
```

---

#### `tt_zeros` — zero tensor
```fortran
call tt_zeros(shape_in, d, tt_out)
```
Creates a rank-1 TT tensor where every element is zero.

```fortran
type(tt_t) :: tz
call tt_zeros([4, 5, 6], 3, tz)
```

---

#### `tt_create` — construct from raw cores
```fortran
call tt_create(tt, cores, d)
```
Deep-copies an array of `tt_core_t` objects into a new `tt_t`. Use this when you have built cores manually.

| Argument | Intent | Type | Description |
|---|---|---|---|
| `tt` | out | `tt_t` | New TT object |
| `cores` | in | `tt_core_t(:)` | Array of pre-filled cores, length `d` |
| `d` | in | `integer` | Number of dimensions |

---

### Reconstruction and access

#### `tt%full` — reconstruct full tensor
```fortran
call tt%full(tensor)
```
Type-bound subroutine. Contracts all cores and returns the full tensor as a **flattened 1-D array**. Memory is allocated inside the subroutine. Also callable as the standalone subroutine `tt_full(tt, tensor)`.

```fortran
real(real64), allocatable :: full(:)
call tt%full(full)
! full has size = product(tt%shape), in column-major order
```

---

#### `tt%entry` — single element access
```fortran
val = tt%entry(indices)
```
Type-bound function. Returns the scalar value at position `(i₁, i₂, …, i_d)` without reconstructing the full tensor. Much more efficient than `tt%full` when only a few entries are needed. All indices are **1-based**. Also callable as the standalone function `tt_get_element(tt, indices)`.

```fortran
real(real64) :: val
val = tt%entry([2, 3, 1, 4])
```

---

### Arithmetic

#### `+` operator — addition
```fortran
tt_sum = tt1 + tt2
```
Overloaded `+` operator. Computes the TT representation of `tt1 + tt2`. The resulting ranks satisfy `r_out ≤ r₁ + r₂`. Both operands must have the same shape. Implemented by `tt_add` which remains callable directly if preferred.

```fortran
tt_sum = tt1 + tt2
! tt_sum has ranks r1(k) + r2(k) at each interior bond

! Equivalent explicit call:
call tt_add(tt1, tt2, tt_sum)
```

---

#### `*` operator — element-wise (Hadamard) product
```fortran
tt_prod = tt1 * tt2
```
Overloaded `*` operator. Computes the TT representation of the element-wise product `tt1 * tt2`. The resulting ranks satisfy `r_out ≤ r₁ · r₂`, achieved via Kronecker products of corresponding cores. Both operands must have the same shape. Implemented by `tt_mul` which remains callable directly if preferred.

```fortran
tt_prod = tt1 * tt2

! Equivalent explicit call:
call tt_mul(tt1, tt2, tt_prod)
```

Operators can be chained naturally:

```fortran
tt_result = (tt1 + tt2) * tt3
```

Note that chaining will inflate ranks quickly — follow with `tt_result%round(eps=...)` to recompress.

---

### Compression

#### `tt%round` — rank truncation
```fortran
call tt%round(ranks_in, eps, max_rank)
```
Type-bound subroutine. Reduces the TT-ranks of the object in-place while controlling the approximation error. Uses right-to-left QR orthogonalisation followed by left-to-right truncated SVD.

| Argument | Intent | Type | Description |
|---|---|---|---|
| `ranks_in` | in, optional | `integer(:)` | Target fixed ranks, length `d-1` |
| `eps` | in, optional | `real(real64)` | Relative truncation threshold. Default `1e-10` |
| `max_rank` | in, optional | `integer` | Hard cap on all ranks |

Modifies the object **in-place** — deep-copy first with `%copy()` if the original must be preserved.

```fortran
type(tt_t) :: tt_rounded

tt_rounded = tt%copy()                    ! deep copy before rounding
call tt_rounded%round(eps=1.0e-4_real64)  ! compress in-place
```

---

### Utilities

#### `tt%ranks` — query ranks
```fortran
ranks = tt%ranks()
```
Type-bound function. Returns an integer array of length `d+1` containing `[1, r₁, r₂, …, r_{d-1}, 1]`. Also callable as the standalone function `tt_ranks(tt)`.

```fortran
integer :: r(tt%d + 1)
r = tt%ranks()
write(*,*) "ranks:", r
```

---

#### `tt%print` — print TT info
```fortran
call tt%print()
```
Type-bound subroutine. Prints the tensor shape and TT-ranks to stdout in a compact human-readable format. Useful for quick inspection during development.

```fortran
call tt%print()
! Example output:
!   TT  shape=[ 4 5 6 7 ]  ranks=[ 1 3 4 3 1 ]
```

---

#### `tt%destroy()` — free memory
```fortran
call tt%destroy()
```
Type-bound subroutine. Deallocates all allocatable components of a `tt_t` object. Call this when a TT object goes out of scope in a long-running program to avoid memory leaks.

---

#### `tt%copy()` — deep copy
```fortran
tt2 = tt%copy()
```
Type-bound function that returns an independent deep copy of `tt`. Each core's `data` array is freshly allocated so that modifying `tt2` does not affect `tt`.

---

#### `compute_compression_ratio`
```fortran
ratio = compute_compression_ratio(tt)
```
Returns `product(shape) / sum_of_core_sizes` as a `real(real64)`. A ratio > 1 means the TT format uses less memory than the dense tensor.

---

#### `compute_relative_error`
```fortran
err = compute_relative_error(original, tt)
```
Computes `‖original − tt_full(tt)‖_F / ‖original‖_F`. `original` is the flattened dense tensor.

```fortran
real(real64) :: err
err = compute_relative_error(tensor, tt)
write(*,'(A,ES12.4)') "Relative error: ", err
```

---

### Internal / advanced routines

These are public so that advanced users can call them directly, but they are not needed for typical use.

| Routine | Description |
|---|---|
| `fast_svd(X, U, S, Vt)` | QR-preconditioned thin SVD. Switches strategy based on matrix aspect ratio |
| `lapack_svd(X, U, S, Vt)` | Thin SVD via LAPACK `dgesvd` |
| `qr_decomp(X, Q, R)` | Thin QR via LAPACK `dgeqrf` + `dorgqr` |
| `randomized_svd(X, rank, U, S, Vt, ...)` | Randomised SVD with power iteration |
| `rank_truncation(S, eps)` | Finds minimum rank satisfying relative error `eps` given singular values `S` |

---

## Running the tests

The test driver covers all 15 public routines:

```bash
make
./tt_test
```

Expected output format:
```
============================================================
  Tensor Train module – test driver
============================================================
--- Test: tt_zeros ---
  [PASS]  tt_zeros: d=3
  [PASS]  tt_zeros: shape correct
  [PASS]  tt_zeros: all elements zero
  [PASS]  tt_zeros: rank-1 everywhere
...
============================================================
  Results: 36 passed,  0 failed
============================================================
```

The program exits with code `1` if any test fails, making it suitable for use in CI pipelines.

---

## Memory management

All `tt_t` objects own their memory through allocatable components. The rules are:

- Every routine that produces a `tt_t` with `intent(out)` allocates its cores internally — the caller does not need to pre-allocate.
- Call `tt%destroy()` when a TT object is no longer needed in a long-running context. In short programs, Fortran's automatic deallocation on scope exit is sufficient.
- `tt%round` modifies the object **in-place**. Always deep-copy with `tt%copy()` beforehand if the original must be preserved.
- Never assign `tt2 = tt1` directly — this performs a shallow copy and both variables will alias the same core data. Use `tt2 = tt1%copy()` instead.

---

## Precision

All floating-point computations use `real(real64)` (IEEE 754 double precision, 64-bit). The kind constant `dp` is imported from `iso_fortran_env`:

```fortran
use iso_fortran_env, only: dp => real64
```

---

## Limitations and known issues

- The tensor data is passed as a **flattened 1-D array** to `tt_svd` and `tt_rand`. The caller is responsible for flattening in the correct (column-major) order before calling and for reshaping after `tt_full`.
- `randomized_svd` uses `random_number` (uniform distribution) rather than a proper Gaussian sketch. This is sufficient in practice but a Gaussian sketch via `dlarnv` would give marginally better accuracy.
- There is no parallel or GPU backend; all computation runs on a single CPU core.
