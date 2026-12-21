"""
Cholesky factorization and solves for the small dense matrices this engine
actually works with, written out rather than delegated to LAPACK.

# Why

LAPACK acquires an internal buffer from a process-global pool on every call,
under a lock, and `BLAS.set_num_threads(1)` does not change that. For a
`potrf` on a 4x4 that lock *is* the cost -- there are about thirty flops to
amortize it over. Measured on 23 cores, 20,000 factorizations split across
threads:

    n                     1      2      4      8
    LAPACK, 23 threads  0.30x  0.11x  0.14x  0.20x
    this file, 23       5.86x  8.47x  6.74x  10.87x
    this file, serial   11x    3.2x   2.1x   1.7x   faster than LAPACK

So it is not a trade: the unblocked loop is faster on one core *and* it scales,
because it touches nothing outside its own arguments. Above roughly sixteen
states LAPACK's blocking starts to earn its overhead back and this stops being
the right call -- `_CTSEM_SMALL_CHOLESKY` is where that line is drawn.

This is the reason the engine's threading was a net loss. The filter does at
least one Cholesky per row and one matrix exponential per prediction substep,
so a subject sweep is hundreds of LAPACK calls, and 23 threads spent their time
queueing for that lock rather than filtering.

# What

`_ctsem_cholesky!` factorizes the leading `d x d` block of `A` in place into an
upper triangular `U` with `U' U = A`, reading and writing only the upper
triangle -- the same convention `LinearAlgebra.cholesky!(::Matrix)` uses, so
the factor is laid out where the rest of the code already looks for it.
`CTSEMCholesky` wraps it and answers `ldiv!`, `rdiv!`, `issuccess`, `logdet`,
`.factors` and `.L`, which is everything the filter asks a factorization for.
"""

using LinearAlgebra

"""
State dimension up to which the hand-written factorization is used.

Above it LAPACK's blocking has enough arithmetic to amortize its call overhead
and its lock, and a plain triple loop starts losing badly -- ctsem models run to
a hundred latent states in extreme cases, and an unblocked `n^3` loop at that
size is not what anyone wants. The default is nevertheless *never LAPACK*,
because the lock serialises every thread and the price of the loops is small:
measured on dev1 (single thread, minimum of 3000 repeats, microseconds)

    n            4     8    16    24    32    48    64
    Cholesky hand 0.07 0.13  0.46  1.18  2.56  8.39 20.6
    Cholesky LAPACK 0.12 0.22 0.63 1.22 2.09 6.75 14.8
    LU solve hand 0.10 0.34  1.54  3.97  7.92 21.6  49.1
    LU solve LAPACK 0.20 0.44 1.26 2.51 4.53 9.78 18.8

so the unblocked loops win to about 24 states and cost at most 1.4x
(Cholesky) and 2.6x (LU) at 64 -- tens of microseconds per row.
`ctsem_set_small_linalg!(dimension = 24)` brings LAPACK back above that size
for a session that runs one fit on one core and wants it.
"""
const _CTSEM_SMALL_CHOLESKY = Ref(typemax(Int))

"""
Arithmetic budget above which a matrix product goes to BLAS `gemm` rather than
the engine's own kernels, in `rows * cols * inner`. Never, by default.

OpenBLAS's `gemm` takes a process-wide lock for its work buffer on every call
on most CPUs, so threads filtering different subjects queue for it. Measured
with eight threads calling at once, one BLAS thread (scripts/
sampler-checks-2026-10/kernels.jl): a 4x4 to 32x32 `gemm` costs about 2.2 us a
call locally (i9, AVX2) and 8.5 us on dev2 (EPYC 7702, AVX2) whatever its size
-- 30 and 50 times its serial cost at 4x4. Only CPUs where OpenBLAS has its
small-matrix kernels skip the lock, and then for `A*B` and `A*B'` only: dev1
(EPYC 9654, AVX-512) does, which is where an earlier threshold of 64 was
measured and looked right. 3x3 and smaller never reach OpenBLAS.

The engine's kernels (`_ctsem_mul!` and its transposed forms) take no lock and
come within about 1.5x of `gemm`'s serial speed from 8x8 up, so the threshold
is a setter for a single-threaded run on a large model, not a default.
"""
const _CTSEM_SMALL_PRODUCT = Ref(typemax(Int))

export ctsem_set_small_linalg!
"""
    ctsem_set_small_linalg!(; dimension, product)

Move the thresholds separating the engine's own small-matrix kernels from
LAPACK and BLAS. Exposed because the crossover is a property of the machine, not
of the mathematics -- the same reason `ctsem_set_block_threshold!` exists.
"""
function ctsem_set_small_linalg!(; dimension::Integer=_CTSEM_SMALL_CHOLESKY[],
    product::Integer=_CTSEM_SMALL_PRODUCT[])
    dimension >= 0 && product >= 0 ||
        throw(ArgumentError("thresholds must be non-negative"))
    _CTSEM_SMALL_CHOLESKY[] = Int(dimension)
    _CTSEM_SMALL_PRODUCT[] = Int(product)
    return (dimension=Int(dimension), product=Int(product))
end

"""
    _ctsem_cholesky!(A, d)

Factorize the leading `d x d` block of `A` in place, upper triangular, and
report whether it was positive definite. `A` is read as symmetric through its
upper triangle and is left partly overwritten when the answer is `false`.
"""
function _ctsem_cholesky!(A::AbstractMatrix{T}, d::Int) where {T}
    @inbounds for j in 1:d
        s = A[j, j]
        for k in 1:(j - 1)
            s -= A[k, j] * A[k, j]
        end
        # `>` and not `>=`: a zero pivot is a singular matrix, and dividing by
        # it below would put Inf in the factor rather than reporting failure.
        s > zero(real(T)) || return false
        u = sqrt(s)
        A[j, j] = u
        for i in (j + 1):d
            t = A[j, i]
            for k in 1:(j - 1)
                t -= A[k, j] * A[k, i]
            end
            A[j, i] = t / u
        end
    end
    return true
end

"""
    CTSEMCholesky(U, d, ok)

An upper triangular factor `U` with `U' U = S`, over the leading `d x d` block.

Immutable and holding only a view, so constructing one per row costs nothing:
it never escapes the function that makes it.
"""
struct CTSEMCholesky{T,M<:AbstractMatrix{T}}
    U::M
    d::Int
    ok::Bool
end

"""
    _ctsem_right_solve_lower!(Y, L, b)

`Y <- Y L^-1` in place, for `b` by `b` `Y` and lower-triangular `L` with a
nonzero diagonal: each row by back substitution.
"""
function _ctsem_right_solve_lower!(Y, L, b::Int)
    @inbounds for r in 1:b
        for j in b:-1:1
            s = Y[r, j]
            for p in (j + 1):b
                s -= Y[r, p] * L[p, j]
            end
            Y[r, j] = s / L[j, j]
        end
    end
    return Y
end

"""
    _ctsem_right_solve_lower_t!(Y, L, b)

`Y <- Y L^-T` in place, for `b` by `b` `Y` and lower-triangular `L` with a
nonzero diagonal: each row by forward substitution.
"""
function _ctsem_right_solve_lower_t!(Y, L, b::Int)
    @inbounds for r in 1:b
        for j in 1:b
            s = Y[r, j]
            for p in 1:(j - 1)
                s -= Y[r, p] * L[j, p]
            end
            Y[r, j] = s / L[j, j]
        end
    end
    return Y
end

"""
    _ctsem_left_solve_lower_t!(Y, L, b)

`Y <- L^-T Y` in place, for `b` by `b` `Y` and lower-triangular `L` with a
nonzero diagonal: each column by back substitution.
"""
function _ctsem_left_solve_lower_t!(Y, L, b::Int)
    @inbounds for c in 1:b
        for i in b:-1:1
            s = Y[i, c]
            for p in (i + 1):b
                s -= L[p, i] * Y[p, c]
            end
            Y[i, c] = s / L[i, i]
        end
    end
    return Y
end

"""Factorize `A`'s leading `d x d` block *in place* (`_ctsem_cholesky!`) and wrap
the result: `A` holds the factor afterwards, so copy it first if it is read again."""
@inline function _ctsem_cholesky(A::AbstractMatrix, d::Integer)
    ok = _ctsem_cholesky!(A, Int(d))
    return CTSEMCholesky(A, Int(d), ok)
end

LinearAlgebra.issuccess(F::CTSEMCholesky) = F.ok

function Base.getproperty(F::CTSEMCholesky, name::Symbol)
    name === :factors && return getfield(F, :U)
    # The filter only asks for `.L` when generating data, which is not the path
    # this file exists for; a triangular wrapper over the transpose is the right
    # answer and the cost of getting there does not matter.
    name === :L && return LowerTriangular(transpose(getfield(F, :U)))
    return getfield(F, name)
end

function LinearAlgebra.logdet(F::CTSEMCholesky{T}) where {T}
    total = zero(real(T))
    U = F.U
    @inbounds for i in 1:F.d
        total += log(U[i, i])
    end
    return 2 * total
end

"""`y .= S \\ b`, by forward then back substitution through `U`."""
function LinearAlgebra.ldiv!(y::AbstractVector, F::CTSEMCholesky, b::AbstractVector)
    U = F.U
    d = F.d
    @inbounds for i in 1:d
        t = b[i]
        for k in 1:(i - 1)
            t -= U[k, i] * y[k]
        end
        y[i] = t / U[i, i]
    end
    @inbounds for i in d:-1:1
        t = y[i]
        for k in (i + 1):d
            t -= U[i, k] * y[k]
        end
        y[i] = t / U[i, i]
    end
    return y
end

LinearAlgebra.ldiv!(F::CTSEMCholesky, b::AbstractVector) = ldiv!(b, F, b)

"""`F \\ b`, allocating: the solve the Laplace block elimination asks for."""
function Base.:\(F::CTSEMCholesky, b::AbstractVector)
    y = similar(b, promote_type(eltype(F.U), eltype(b)))
    return ldiv!(y, F, b)
end

function Base.:\(F::CTSEMCholesky, B::AbstractMatrix)
    Y = similar(B, promote_type(eltype(F.U), eltype(B)))
    @inbounds for j in axes(B, 2)
        ldiv!(view(Y, :, j), F, view(B, :, j))
    end
    return Y
end

"""The inverse of the factorized matrix, dense: `d` solves against the identity."""
Base.inv(F::CTSEMCholesky{T}) where {T} = F \ Matrix{T}(LinearAlgebra.I, F.d, F.d)

"""
    _ctsem_cholesky_uinv(F)

`U^-1` for the upper factor, by back substitution column by column -- what
`inv(F.U)` would give through LAPACK's `trtri`, without the call.
"""
_ctsem_cholesky_uinv(F::CTSEMCholesky{T}) where {T} =
    _ctsem_cholesky_uinv!(zeros(T, F.d, F.d), F)

"""`X` set to `U^-1` (upper triangular, zero below) for `F = U'U`; `X` at least `d x d`."""
function _ctsem_cholesky_uinv!(X::AbstractMatrix{T}, F::CTSEMCholesky{T}) where {T}
    d = F.d
    U = F.U
    @inbounds for j in 1:d, i in (j + 1):d
        X[i, j] = zero(T)
    end
    @inbounds for j in 1:d
        X[j, j] = one(T) / U[j, j]
        for i in (j - 1):-1:1
            acc = zero(T)
            for k in (i + 1):j
                acc -= U[i, k] * X[k, j]
            end
            X[i, j] = acc / U[i, i]
        end
    end
    return X
end

"""`X .= X / S`, one row at a time: `X U^-1` then `X U^-T`."""
function LinearAlgebra.rdiv!(X::AbstractMatrix, F::CTSEMCholesky)
    U = F.U
    d = F.d
    @inbounds for r in axes(X, 1)
        for i in 1:d
            t = X[r, i]
            for k in 1:(i - 1)
                t -= U[k, i] * X[r, k]
            end
            X[r, i] = t / U[i, i]
        end
        for i in d:-1:1
            t = X[r, i]
            for k in (i + 1):d
                t -= U[i, k] * X[r, k]
            end
            X[r, i] = t / U[i, i]
        end
    end
    return X
end

################################################################################
# Small matrix products
################################################################################
#
# Matrix products in per-row and per-substep code do not call BLAS: `gemm`
# locks on most CPUs (`_CTSEM_SMALL_PRODUCT` has the measurements), and a
# transposed view is worse still, because Julia cannot hand it to `gemm` and
# falls back to a copy or the generic kernel. These touch nothing outside their
# own arguments, so they thread.
#
# Doubles are computed a register block at a time (`_ctsem_block!`). Any other
# number type has two kernels: below an inner dimension of
# `_CTSEM_COLUMN_KERNEL`, a dot product per element, which is quickest when
# everything is a few registers, and from there up, each column of `C` built as a running sum of columns of `A`, four of them
# a pass (`_ctsem_colmul!`): contiguous in the row index, so it vectorises, and
# a quarter of the passes over `C`. At 12x12 that is 241 ns against 497 for the
# dot form and 167 for an unlocked `gemm` (local), 430 against 883 and 465 on
# dev2. The dot form read `A` along a row, which is strided.
#
# All six follow `mul!(C, A, B, alpha, beta)`: `C = alpha * op(A) * op(B) +
# beta * C`, with `beta = 0` overwriting rather than reading `C` -- so an
# uninitialised buffer is safe.

"""
Is this product to be done by the engine's kernels rather than by BLAS?

`inner` is the contracted dimension, which differs between the transposed forms
-- hence passing it rather than reading it off one operand.
"""
@inline _ctsem_small_product(C, inner::Integer) =
    length(C) * inner <= _CTSEM_SMALL_PRODUCT[]

"""Inner dimension from which the column kernel (`_ctsem_colmul!`) is used, for
number types other than doubles."""
const _CTSEM_COLUMN_KERNEL = 8

@inline _ctsem_bkj(B, k, j, ::Val{false}) = @inbounds B[k, j]
@inline _ctsem_bkj(B, k, j, ::Val{true}) = @inbounds B[j, k]
@inline _ctsem_bcols(B, ::Val{false}) = size(B, 2)
@inline _ctsem_bcols(B, ::Val{true}) = size(B, 1)

"""
    _ctsem_colmul!(C, A, B, alpha, beta, Val(transB))

`C = alpha * A * op(B) + beta * C`, with `op(B)` = `B` or `B'`, column by
column: `C[:, j]` is a sum of columns of `A` weighted by `op(B)[:, j]`, four
columns a pass. Contiguous in the row index, so it vectorises.

Writes the leading `size(A, 1)` by `size(op(B), 2)` block of `C` and nothing
else, as the dot-product loops always did: callers hand over a buffer sized for
the largest case and use its leading block -- the measurement update, for the
variables a row actually observed. Iterating over `C`'s own columns instead
wrote past that block and, under `@inbounds`, read past the end of `B`: a
wrong likelihood with no error, on one study of a 13-study fit whose other
units agreed to 1e-6 (juliaFit d568f112).

`@noinline`: inlined, its four unrolled loops were compiled into every caller
instance -- each of
some 130 product sites, at Float64 and every dual type the routes use, against
the 428 filter instances the precompile workload leaves -- which took the
engine's precompile from 811 s to about 1400 s (local) and the CI runners past
their limits. The wrappers stay inline: their dot loops are small code, and a
call per tiny product cost 13% of a small model's Laplace gradient.
"""
@noinline function _ctsem_colmul!(C, A, B, alpha, beta, tb::Val)
    m = size(A, 1)
    K = size(A, 2)
    T = eltype(C)
    @inbounds for j in 1:_ctsem_bcols(B, tb)
        if iszero(beta)
            @simd for i in 1:m
                C[i, j] = zero(T)
            end
        elseif !isone(beta)
            @simd for i in 1:m
                C[i, j] *= beta
            end
        end
        k = 1
        while k + 3 <= K
            b1 = alpha * _ctsem_bkj(B, k, j, tb)
            b2 = alpha * _ctsem_bkj(B, k + 1, j, tb)
            b3 = alpha * _ctsem_bkj(B, k + 2, j, tb)
            b4 = alpha * _ctsem_bkj(B, k + 3, j, tb)
            @simd for i in 1:m
                C[i, j] = muladd(A[i, k], b1, muladd(A[i, k + 1], b2,
                    muladd(A[i, k + 2], b3, muladd(A[i, k + 3], b4, C[i, j]))))
            end
            k += 4
        end
        r = K - k + 1
        if r == 3
            b1 = alpha * _ctsem_bkj(B, k, j, tb)
            b2 = alpha * _ctsem_bkj(B, k + 1, j, tb)
            b3 = alpha * _ctsem_bkj(B, k + 2, j, tb)
            @simd for i in 1:m
                C[i, j] = muladd(A[i, k], b1, muladd(A[i, k + 1], b2,
                    muladd(A[i, k + 2], b3, C[i, j])))
            end
        elseif r == 2
            b1 = alpha * _ctsem_bkj(B, k, j, tb)
            b2 = alpha * _ctsem_bkj(B, k + 1, j, tb)
            @simd for i in 1:m
                C[i, j] = muladd(A[i, k], b1, muladd(A[i, k + 1], b2, C[i, j]))
            end
        elseif r == 1
            b1 = alpha * _ctsem_bkj(B, k, j, tb)
            @simd for i in 1:m
                C[i, j] = muladd(A[i, k], b1, C[i, j])
            end
        end
    end
    return C
end

# ---------------------------------------------------------------------------
# Doubles, a register block at a time.
#
# An 8 x 4 block of `C` is held in registers while the inner index runs, so
# each step is a few fused multiply-adds with nothing stored or read back in
# between: 20 ns for an 8 x 8 product against 104 for the dot form, 60 against
# 266 for the column kernel at 12 x 12 (Ryzen 9950X3D, one thread). The blocks
# are tuples, which the compiler turns into vector instructions at heights 8, 4,
# 2 and 1 and not at others: at 12 it left them scalar, ten times slower.
#
# One compiled function on pointers serves every product and every shape, so it
# costs the image one instance; its callers check the shapes (`@boundscheck`,
# which `--check-bounds=yes` keeps under any `@inbounds`).

@inline _block_load(p::Ptr{Float64}, o::Int, ::Val{R}) where {R} =
    ntuple(r -> unsafe_load(p, o + r), Val(R))
@inline _block_fma(a::NTuple{R,Float64}, b::Float64, c::NTuple{R,Float64}) where {R} =
    ntuple(r -> muladd(a[r], b, c[r]), Val(R))
# One inner index: `acc[c] += a B[k, c]` for each of the block's columns. A
# function of its own, since a closure over the loop's accumulator would box it.
@inline _block_step(acc::NTuple{N,NTuple{R,Float64}}, a::NTuple{R,Float64}, B::Ptr{Float64},
    o::Int, sj::Int) where {N,R} =
    ntuple(c -> _block_fma(a, unsafe_load(B, o + (c - 1) * sj), acc[c]), Val(N))

@inline function _block_tile!(C::Ptr{Float64}, lc::Int, A::Ptr{Float64}, la::Int,
    B::Ptr{Float64}, sk::Int, sj::Int, i::Int, j::Int, K::Int, alpha::Float64,
    beta::Float64, ::Val{R}, ::Val{N}) where {R,N}
    acc = ntuple(_ -> ntuple(_ -> 0.0, Val(R)), Val(N))
    oa = i
    ob = sj * j + 1
    for _ in 1:K
        acc = _block_step(acc, _block_load(A, oa, Val(R)), B, ob, sj)
        oa += la
        ob += sk
    end
    for c in 1:N
        o = i + lc * (j + c - 1)
        t = acc[c]
        if iszero(beta)
            ntuple(r -> (unsafe_store!(C, alpha * t[r], o + r); nothing), Val(R))
        else
            old = _block_load(C, o, Val(R))
            ntuple(r -> (unsafe_store!(C, muladd(alpha, t[r], beta * old[r]), o + r); nothing),
                Val(R))
        end
    end
    return nothing
end

@inline function _block_columns!(C, lc, A, la, B, sk, sj, j, m, K, alpha, beta, n::Val)
    i = 0
    while i + 8 <= m
        _block_tile!(C, lc, A, la, B, sk, sj, i, j, K, alpha, beta, Val(8), n)
        i += 8
    end
    if i + 4 <= m
        _block_tile!(C, lc, A, la, B, sk, sj, i, j, K, alpha, beta, Val(4), n)
        i += 4
    end
    if i + 2 <= m
        _block_tile!(C, lc, A, la, B, sk, sj, i, j, K, alpha, beta, Val(2), n)
        i += 2
    end
    i < m && _block_tile!(C, lc, A, la, B, sk, sj, i, j, K, alpha, beta, Val(1), n)
    return nothing
end

"""
    _ctsem_block!(C, lc, A, la, B, lb, m, K, n, tb, alpha, beta)

`C = alpha A op(B) + beta C` on pointers to doubles, `C` being `m x n` and the
inner dimension `K`, with column strides `lc`, `la` and `lb`; `op(B)` is `B'`
where `tb`. `beta = 0` overwrites `C` without reading it.
"""
@noinline function _ctsem_block!(C::Ptr{Float64}, lc::Int, A::Ptr{Float64}, la::Int,
    B::Ptr{Float64}, lb::Int, m::Int, K::Int, n::Int, tb::Bool, alpha::Float64,
    beta::Float64)
    sk, sj = tb ? (lb, 1) : (1, lb)
    j = 0
    while j + 4 <= n
        _block_columns!(C, lc, A, la, B, sk, sj, j, m, K, alpha, beta, Val(4))
        j += 4
    end
    if j + 2 <= n
        _block_columns!(C, lc, A, la, B, sk, sj, j, m, K, alpha, beta, Val(2))
        j += 2
    end
    j < n && _block_columns!(C, lc, A, la, B, sk, sj, j, m, K, alpha, beta, Val(1))
    return nothing
end

"""
    _ctsem_block_tn!(C, lc, A, la, B, lb, m, K, n, tb, alpha, beta)

`_ctsem_block!` for `C = alpha A' op(B) + beta C`: eight columns of `A` by
sixteen of its rows at a time are copied, transposed, into a block on the stack,
where they are contiguous in `C`'s rows.
"""
@noinline function _ctsem_block_tn!(C::Ptr{Float64}, lc::Int, A::Ptr{Float64}, la::Int,
    B::Ptr{Float64}, lb::Int, m::Int, K::Int, n::Int, tb::Bool, alpha::Float64,
    beta::Float64)
    block = Ref{NTuple{128,Float64}}()
    GC.@preserve block begin
        p = Ptr{Float64}(Base.unsafe_convert(Ptr{NTuple{128,Float64}}, block))
        i = 0
        while i < m
            r = min(8, m - i)
            k = 0
            b = beta
            while k < K
                c = min(16, K - k)
                for q in 1:r
                    o = la * (i + q - 1) + k
                    for t in 1:c
                        unsafe_store!(p, unsafe_load(A, o + t), q + r * (t - 1))
                    end
                end
                _ctsem_block!(C + 8i, lc, p, r, B + 8 * (tb ? lb * k : k), lb, r, c, n, tb,
                    alpha, b)
                b = 1.0
                k += c
            end
            i += r
        end
    end
    return nothing
end

"""Whether a product's operands are doubles laid out in columns, which
`_ctsem_block!` reads by pointer; known when the call is compiled."""
@inline _ctsem_doubles(C, A, B) = false
@inline _ctsem_doubles(::StridedMatrix{Float64}, ::StridedMatrix{Float64},
    ::StridedMatrix{Float64}) = true

# `op(A)` is `m x K`; `C`'s leading `m x n` block is written, as by the other
# kernels.
@inline function _ctsem_block_product!(C, A, B, m::Int, K::Int, n::Int, ta::Bool, tb::Bool,
    alpha, beta)
    @boundscheck (size(C, 1) >= m && size(C, 2) >= n && size(B, tb ? 2 : 1) >= K) ||
        throw(DimensionMismatch("matrix product"))
    GC.@preserve C A B if ta
        _ctsem_block_tn!(pointer(C), stride(C, 2), pointer(A), stride(A, 2), pointer(B),
            stride(B, 2), m, K, n, tb, Float64(alpha), Float64(beta))
    else
        _ctsem_block!(pointer(C), stride(C, 2), pointer(A), stride(A, 2), pointer(B),
            stride(B, 2), m, K, n, tb, Float64(alpha), Float64(beta))
    end
    return C
end

"""`C = alpha * A * B + beta * C`."""
@inline function _ctsem_mul!(C, A, B, alpha=true, beta=false)
    _ctsem_small_product(C, size(A, 2)) ||
        return (_ctsem_barrier(mul!, C, A, B, alpha, beta); C)
    _ctsem_doubles(C, A, B) &&
        return _ctsem_block_product!(C, A, B, size(A, 1), size(A, 2), size(B, 2), false,
            false, alpha, beta)
    size(A, 2) >= _CTSEM_COLUMN_KERNEL &&
        return _ctsem_colmul!(C, A, B, alpha, beta, Val(false))
    @inbounds for j in axes(B, 2), i in axes(A, 1)
        acc = zero(eltype(C))
        for k in axes(A, 2)
            acc += A[i, k] * B[k, j]
        end
        C[i, j] = iszero(beta) ? alpha * acc : alpha * acc + beta * C[i, j]
    end
    return C
end

"""Task-local-storage key for `_ctsem_transpose_buffer`'s tables."""
struct _CTSEMTransposeKey{T} end

"""
    _ctsem_transpose_buffer(A)

A `size(A, 2) x size(A, 1)` matrix of `A`'s element type, kept in the calling
task's local storage and reused by every later call of that shape on the same
task. Task-local rather than per thread: a task can move between threads, and
the pool's workers are tasks.

The task's store is keyed by a singleton per element type and holds a typed
table keyed by shape. Keying the store by `(name, T, rows, cols)` directly
built that tuple on the heap every call -- it holds a type and two runtime
integers -- 48 bytes a call and three times as slow (83 ns against 30, dev1),
on a path that exists to keep the threads from waiting on the collector.
"""
function _ctsem_transpose_buffer(A::AbstractMatrix{T}) where {T}
    table = get!(Dict{Tuple{Int,Int},Matrix{T}}, _ctsem_scratch(),
        _CTSEMTransposeKey{T}())::Dict{Tuple{Int,Int},Matrix{T}}
    return get!(() -> Matrix{T}(undef, size(A, 2), size(A, 1)), table,
        (size(A, 2), size(A, 1)))
end

"""`C = alpha * A' * B + beta * C`.

Doubles go to `_ctsem_block_tn!` from an inner dimension of six; below it the
copy it takes costs more than it saves (4 per cent of a one-state gradient), and
the dot products the other number types need serve doubles too. Those others number types, from the column
kernel's size up: `A'` is formed explicitly and the product is
the column kernel's: the copy is O(nk) against the O(nkm) product, into a
buffer the task keeps per element type and shape (`_ctsem_transpose_buffer`)
-- a fresh matrix every call, from `permutedims`, made eight threads stop for
the collector instead. Above `_CTSEM_SMALL_PRODUCT` the same copy goes to an
ordinary `gemm`, never to `dgemm_tn`, which locks even where OpenBLAS's other
products do not: a quarter of a 12-state gradient's samples at 8 threads on
dev1.
"""
@inline function _ctsem_mulTN!(C, A, B, alpha=true, beta=false)
    _ctsem_small_product(C, size(A, 1)) || return (_ctsem_barrier(mul!, C,
        transpose!(_ctsem_transpose_buffer(A), A), B, alpha, beta); C)
    _ctsem_doubles(C, A, B) && size(A, 1) >= 6 &&
        return _ctsem_block_product!(C, A, B, size(A, 2), size(A, 1), size(B, 2), true,
            false, alpha, beta)
    size(A, 1) >= _CTSEM_COLUMN_KERNEL && return _ctsem_colmul!(C,
        transpose!(_ctsem_transpose_buffer(A), A), B, alpha, beta, Val(false))
    @inbounds for j in axes(B, 2), i in axes(A, 2)
        acc = zero(eltype(C))
        for k in axes(A, 1)
            acc += A[k, i] * B[k, j]
        end
        C[i, j] = iszero(beta) ? alpha * acc : alpha * acc + beta * C[i, j]
    end
    return C
end

"""`C = alpha * A * B' + beta * C`."""
@inline function _ctsem_mulNT!(C, A, B, alpha=true, beta=false)
    _ctsem_small_product(C, size(A, 2)) ||
        return (_ctsem_barrier(mul!, C, A, transpose(B), alpha, beta); C)
    _ctsem_doubles(C, A, B) &&
        return _ctsem_block_product!(C, A, B, size(A, 1), size(A, 2), size(B, 1), false,
            true, alpha, beta)
    size(A, 2) >= _CTSEM_COLUMN_KERNEL &&
        return _ctsem_colmul!(C, A, B, alpha, beta, Val(true))
    @inbounds for j in axes(B, 1), i in axes(A, 1)
        acc = zero(eltype(C))
        for k in axes(A, 2)
            acc += A[i, k] * B[j, k]
        end
        C[i, j] = iszero(beta) ? alpha * acc : alpha * acc + beta * C[i, j]
    end
    return C
end

"""
`y = alpha * A * x + beta * y`, writing `y[1:size(A, 1)]` and reading
`x[1:size(A, 2)]`.

Below an inner dimension of `_CTSEM_COLUMN_KERNEL`, a dot product per row;
from there, `y` as a running sum of the columns of `A`, four a pass
(`_ctsem_colmatvec!`), contiguous in the row index, so it vectorises. Never
BLAS. One thread on dev3, ns a call: the column form 41 against `gemv`'s 67
at 12 states, 612 against 705 at 64, level at 128, and quicker than
LinearAlgebra's generic `mul!` at dual types from 8 up; the row-wise dot form
it replaces from 8 up was 81 at 12 and 3100 at 64. The call to BLAS also went
through `_ctsem_barrier`, a dynamic call that boxed its views on every row of
a model of nine or more states, and compiled `mul!` at each dual type at a
user's first fit (`scripts/precompile-build/matvec_kernels.jl`).
"""
@inline function _ctsem_mulvec!(y, A, x, alpha=true, beta=false)
    size(A, 2) >= _CTSEM_COLUMN_KERNEL && return _ctsem_colmatvec!(y, A, x, alpha, beta)
    @inbounds for i in axes(A, 1)
        acc = zero(eltype(y))
        for k in axes(A, 2)
            acc += A[i, k] * x[k]
        end
        y[i] = iszero(beta) ? alpha * acc : alpha * acc + beta * y[i]
    end
    return y
end

"""
`y = alpha * A' * x + beta * y`: a dot product of `x` with each column of `A`,
contiguous, the reduction under `@simd`. Never BLAS (see `_ctsem_mulvec!`):
within 1.2 times `gemv` up to 128 states on one thread, and quicker below 64.
"""
@inline function _ctsem_mulTvec!(y, A, x, alpha=true, beta=false)
    @inbounds for i in axes(A, 2)
        acc = zero(eltype(y))
        @simd for k in axes(A, 1)
            acc += A[k, i] * x[k]
        end
        y[i] = iszero(beta) ? alpha * acc : alpha * acc + beta * y[i]
    end
    return y
end

"""
    _ctsem_colmatvec!(y, A, x, alpha, beta)

`_ctsem_mulvec!`'s column kernel: `y[1:m]` scaled by `beta` (overwritten where
it is zero), then the columns of `A` added four a pass, each weighted by
`alpha * x[k]`, as `_ctsem_colmul!` builds a column of a product.
"""
@noinline function _ctsem_colmatvec!(y, A, x, alpha, beta)
    m = size(A, 1)
    K = size(A, 2)
    T = eltype(y)
    @inbounds begin
        if iszero(beta)
            @simd for i in 1:m
                y[i] = zero(T)
            end
        elseif !isone(beta)
            @simd for i in 1:m
                y[i] *= beta
            end
        end
        k = 1
        while k + 3 <= K
            x1 = alpha * x[k]
            x2 = alpha * x[k + 1]
            x3 = alpha * x[k + 2]
            x4 = alpha * x[k + 3]
            @simd for i in 1:m
                y[i] = muladd(A[i, k], x1, muladd(A[i, k + 1], x2,
                    muladd(A[i, k + 2], x3, muladd(A[i, k + 3], x4, y[i]))))
            end
            k += 4
        end
        while k <= K
            xk = alpha * x[k]
            @simd for i in 1:m
                y[i] = muladd(A[i, k], xk, y[i])
            end
            k += 1
        end
    end
    return y
end

"""`C = alpha * a * b' + beta * C`, the outer product of two vectors."""
@inline function _ctsem_outer!(C, a, b, alpha=true, beta=false)
    @inbounds for j in eachindex(b), i in eachindex(a)
        acc = a[i] * b[j]
        C[i, j] = iszero(beta) ? alpha * acc : alpha * acc + beta * C[i, j]
    end
    return C
end

"""
    _ctsem_signed_columns!(V)

Each column of `V` with its largest entry in magnitude positive, the first of
any that tie within a relative 1e-8. An eigenvector's sign is the
eigensolver's choice, and `_ctsem_symeig`'s Jacobi rotation turns on
`theta >= 0` where two diagonals are equal, so it can change between calls on
nearly the same matrix. Draws taken through the vectors -- the continuation's
frozen points, the adequacy mixture's -- would then reflect: frozen draws are
meant to be common random numbers across placements. Signed, they keep the
lattice on the principal axes, where a lattice rule wants it; a symmetric
root would turn it off them.
"""
function _ctsem_signed_columns!(V::AbstractMatrix{Float64})
    @inbounds for j in axes(V, 2)
        big = 0.0
        for i in axes(V, 1)
            big = max(big, abs(V[i, j]))
        end
        big > 0 || continue
        for i in axes(V, 1)
            abs(V[i, j]) >= big * (1 - 1e-8) || continue
            if V[i, j] < 0
                for k in axes(V, 1)
                    V[k, j] = -V[k, j]
                end
            end
            break
        end
    end
    return V
end

"""
    _ctsem_symeig(A)

Eigenvalues (ascending) and orthonormal eigenvectors of a small symmetric
`Float64` matrix, by cyclic Jacobi rotations -- for the same reason as the
Cholesky above: LAPACK's `syevr` takes the process-global lock, and this is
called from inside the threaded unit loop.

Reads `A` as symmetric through both triangles averaged, and does not modify it.
Cyclic Jacobi converges quadratically once the off-diagonal is small, and is
accurate to a few ulps of the largest eigenvalue in *absolute* terms, which is
all its one caller (the eigenwise prior floor, where only eigenvalues near 1
matter) needs. Cost is about `6 n^3` flops per sweep and typically 5 to 8
sweeps, so it is for the dimension of one unit's random effects, not a model's.
"""
function _ctsem_symeig(A::AbstractMatrix{Float64}; maxsweeps::Integer=60)
    n = size(A, 1)
    a = Matrix{Float64}(undef, n, n)
    V = Matrix{Float64}(LinearAlgebra.I, n, n)
    _ctsem_jacobi!(a, V, A, n, maxsweeps)
    values = [a[i, i] for i in 1:n]
    order = sortperm(values)
    return (values=values[order], vectors=V[:, order])
end

"""Working storage for `_ctsem_symeig!` at one dimension."""
struct CTSEMSymEigWork
    a::Matrix{Float64}
    V::Matrix{Float64}
    raw::Vector{Float64}
    order::Vector{Int}
    values::Vector{Float64}
    vectors::Matrix{Float64}
end
CTSEMSymEigWork(n::Integer) = CTSEMSymEigWork(zeros(n, n), zeros(n, n), zeros(n),
    zeros(Int, n), zeros(n), zeros(n, n))

"""
`_ctsem_symeig(A)` into `w`, whose `values` and `vectors` the result names: the
same rotations and the same order, for a caller that decomposes once per unit.
"""
function _ctsem_symeig!(w::CTSEMSymEigWork, A::AbstractMatrix{Float64};
    maxsweeps::Integer=60)
    n = size(A, 1)
    V = w.V
    fill!(V, 0.0)
    @inbounds for i in 1:n
        V[i, i] = 1.0
    end
    _ctsem_jacobi!(w.a, V, A, n, maxsweeps)
    @inbounds for i in 1:n
        w.raw[i] = w.a[i, i]
    end
    sortperm!(w.order, w.raw)
    @inbounds for i in 1:n
        w.values[i] = w.raw[w.order[i]]
        for k in 1:n
            w.vectors[k, i] = V[k, w.order[i]]
        end
    end
    return (values=w.values, vectors=w.vectors)
end

"""Entries a Jacobi decomposition updates between garbage-collection safepoints
(`_ctsem_jacobi!`): a rotation updates `3n`."""
const _CTSEM_JACOBI_SAFEPOINT_WORK = 1 << 16

# The cyclic Jacobi sweeps both forms run: `a` receives A's symmetric part and
# is diagonalised in place, `V` (the identity on entry) accumulates the rotations.
#
# The loop allocates nothing, so without a safepoint of its own it never
# yields to a collection another thread asks for, and every thread of the
# session waits until it ends: on the affect pilot one decomposition of a study
# unit's dense curvature held eleven threads in `jl_safepoint_wait_gc` for over
# an hour (review/PILOT-stalls-read-by-gdb-2026-11-25.md). So it passes one
# every `_CTSEM_JACOBI_SAFEPOINT_WORK` entries updated: about a tenth of a
# millisecond's work, and on a matrix of a block's size never.
function _ctsem_jacobi!(a::AbstractMatrix{Float64}, V::AbstractMatrix{Float64},
    A::AbstractMatrix{Float64}, n::Int, maxsweeps::Integer)
    @inbounds for j in 1:n, i in 1:n
        a[i, j] = (A[i, j] + A[j, i]) / 2
    end
    scale = 0.0
    @inbounds for j in 1:n, i in 1:n
        scale += a[i, j]^2
    end
    tol = (eps(Float64) * sqrt(scale))^2
    work = 0
    @inbounds for _ in 1:maxsweeps
        off = 0.0
        for q in 2:n, p in 1:(q - 1)
            off += a[p, q]^2
        end
        off <= tol && break
        for q in 2:n, p in 1:(q - 1)
            apq = a[p, q]
            iszero(apq) && continue
            work += 3 * n
            if work >= _CTSEM_JACOBI_SAFEPOINT_WORK
                GC.safepoint()
                work = 0
            end
            theta = (a[q, q] - a[p, p]) / (2 * apq)
            t = (theta >= 0 ? 1.0 : -1.0) / (abs(theta) + sqrt(theta^2 + 1))
            c = 1 / sqrt(t^2 + 1)
            s = t * c
            for k in 1:n
                akp = a[k, p]; akq = a[k, q]
                a[k, p] = c * akp - s * akq
                a[k, q] = s * akp + c * akq
            end
            for k in 1:n
                apk = a[p, k]; aqk = a[q, k]
                a[p, k] = c * apk - s * aqk
                a[q, k] = s * apk + c * aqk
            end
            for k in 1:n
                vkp = V[k, p]; vkq = V[k, q]
                V[k, p] = c * vkp - s * vkq
                V[k, q] = s * vkp + c * vkq
            end
        end
    end
    return nothing
end
