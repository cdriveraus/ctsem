## An alternative covariance construction: Sigma = D * normalise(exp(A)) * D.
##
## Selected by `choleskymats == 2` -- covmattransform='z', the default -- so
## both routes can be compared in one build with nothing else differing. Under
## the other transforms `sdcovsqrt2cov!` reproduces `constraincorsqrt1` to 1e-16.
##
## Why it exists: `constraincorsqrt1` is not onto the space of correlation
## matrices, and a gradient optimiser strands on it -- at k=12, 1 of 30 matched
## starts reached the known unique optimum of an unrestricted covariance problem,
## against 30 of 30 here. It is also permutation equivariant, so an iid prior on
## the coordinates stays order invariant and a parameter shared across cells
## still means equal correlations. And its coefficients mean something: for a
## lone pair the correlation is exactly `tanh(A[i,j])`, so a coordinate is
## Fisher's z, unbounded rather than squashed into (-1, 1).
##
## Layout is deliberately identical to the sd/correlation form, so no model spec
## changes: `mat`'s diagonal is the standard deviation and its lower triangle is
## the off-diagonal coordinate, read into a hollow symmetric `A`.
##
## ## Cost, and where it goes
##
## `_ekf_predict_step!` calls `sdcovsqrt2cov!` unconditionally on every row, so
## the construction is rebuilt per row whether or not DIFFUSION depends on the
## state. Two things follow, and both are exploited below.
##
## `A` is hollow, so it carries only the correlation coordinates -- the standard
## deviations sit outside the exponential. In the usual formulation it is the
## variances that depend on the state, so `A` is then constant across rows and
## everything expensive can be cached against its contents.
##
## And `A` is symmetric, so `exp(A)` is too and the Frechet map is self-adjoint:
## the adjoint of `E -> L(A, E)` is `L(A', .) = L(A, .)`, so the same kernel
## serves the pullback with no transpose.
##
## `my_exp!` and `my_exp_frechet!` do the work. Both are matmul-only -- the one
## linear solve inside the Pade evaluation goes through
## `_solve_square_system!`, whose default path is the hand-written generic LU --
## so this route calls no LAPACK, at any element type. An earlier version of
## this file reached for `eigen` to get a cheaper per-row Frechet; that was a
## mistake twice over, because it broke the no-LAPACK-per-row rule and because
## the engine already has a better answer, below.
##
## Scratch lives in a table keyed by (element type, dimension, thread). It has to
## be a table rather than one slot: T0VAR, DIFFUSION and MANIFESTVAR of the same
## size all share the entry, and with a single slot they evict each other -- a
## constant-DIFFUSION fit measured ~890,000 exponentials that way against the
## sd/correlation route's ~1,590. The `::ExpmCovScratch{T,d}` assertion on the
## lookup is load-bearing for the same reason: without it every field read is a
## boxed `Any` access, which alone put a real gradient at 2.85x rather than
## 1.18x.


# Instrumentation for this route specifically. `_CTSEM_OPCOUNT.exp` does not
# serve: `my_exp!` increments it for every exponential, the discretisation's
# DRIFT exponentials as well as this construction's, so a difference in it
# between the two routes mixes them, and measures as much how many inner
# iterations the laplace mode-finder took, which is not the question.
#
# Calls into the expm covariance construction, and how many missed the cache.
const _EXPM_COV_CALLS = Ref(0)
const _EXPM_COV_MISSES = Ref(0)

"""Zero the expm covariance counters."""
function ctsem_cov_expm_reset_counts()
    _EXPM_COV_CALLS[] = 0
    _EXPM_COV_MISSES[] = 0
    return nothing
end

# Three distinct covariance matrices of one size is the common case (T0VAR,
# DIFFUSION, MANIFESTVAR); a few more slots cost only a comparison each.
const _EXPM_CACHE_SLOTS = 6

struct ExpmCovScratch{T}
    A::Matrix{T}
    Y::Matrix{T}
    W1::Matrix{T}
    Ybar::Matrix{T}
    Abar::Matrix{T}
    Ytmp::Matrix{T}
    M1::Matrix{T}
    M2::Matrix{T}
    g::Vector{T}
    yd::Vector{T}
    eb::ExpBuffer{T}
    fb::ExpFrechetBuffer{T}
    # Content-keyed cache: `Atab` holds the key and `Ytab` the exponential.
    Atab::Vector{Matrix{T}}
    Ytab::Vector{Matrix{T}}
    nslots::Base.RefValue{Int}
    nextslot::Base.RefValue{Int}
    # For a matrix with solved zero cells (cov_zero.jl), beside each slot's
    # key: the pattern's id (0 for none), the matrix with those cells solved,
    # which is what `Ytab` is then the exponential of, the factor of the
    # solve's Newton matrix, and whether the solve found its solution. `zq`
    # and `zl` are scratch a cell long.
    Ztab::Vector{UInt}
    Stab::Vector{Matrix{T}}
    Htab::Vector{Matrix{Float64}}
    oktab::Vector{Bool}
    zq::Vector{T}
    zl::Vector{T}
    # Pullbacks through correlations carrying no derivative, kept as matrices
    # (`_expm_cov_pullback_map!`) in a store of their own, which the forward
    # passes' misses never evict: each entry's key (the hollow matrix of the
    # off-diagonal values) and its pattern's id, what its pullbacks have cost
    # since it was keyed (in Float64 pullbacks), whether its map is built, the
    # map, and the correlations. Used in the Float64 scratch alone.
    Pkey::Vector{Matrix{Float64}}
    Pz::Vector{UInt}
    Pcount::Vector{Int}
    Pbuilt::Vector{Bool}
    Ptab::Vector{Matrix{Float64}}
    Rtab::Vector{Matrix{Float64}}
    Pn::Base.RefValue{Int}
    Pnext::Base.RefValue{Int}
end

function ExpmCovScratch{T}(D::Int) where {T}
    mk() = [zeros(T, D, D) for _ in 1:_EXPM_CACHE_SLOTS]
    ExpmCovScratch{T}(zeros(T, D, D), zeros(T, D, D), zeros(T, D, D),
        zeros(T, D, D), zeros(T, D, D), zeros(T, D, D), zeros(T, D, D),
        zeros(T, D, D), zeros(T, D), zeros(T, D),
        ExpBuffer{T}(D), ExpFrechetBuffer{T}(D),
        mk(), mk(), Ref(0), Ref(1),
        zeros(UInt, _EXPM_CACHE_SLOTS),
        [zeros(T, 0, 0) for _ in 1:_EXPM_CACHE_SLOTS],
        [zeros(Float64, 0, 0) for _ in 1:_EXPM_CACHE_SLOTS],
        fill(true, _EXPM_CACHE_SLOTS), T[], T[],
        [zeros(Float64, 0, 0) for _ in 1:_EXPM_CACHE_SLOTS],
        zeros(UInt, _EXPM_CACHE_SLOTS), zeros(Int, _EXPM_CACHE_SLOTS),
        fill(false, _EXPM_CACHE_SLOTS),
        [zeros(Float64, 0, 0) for _ in 1:_EXPM_CACHE_SLOTS],
        [zeros(Float64, 0, 0) for _ in 1:_EXPM_CACHE_SLOTS], Ref(0), Ref(1))
end

# Held in *task*-local storage, keyed by shape.
#
# This was keyed by `Threads.threadid()`, which is only as good as the
# assumption that a task stays on the thread it started on. It does not: a task
# can migrate at any yield point, and once tasks outnumber threads -- which
# nesting `@spawn` inside a chunk task does immediately -- two live tasks share
# a thread id and therefore share these buffers. The symptom is a wrong
# *gradient* with a right value, differing between two runs of the same input,
# because the corruption lands in intermediate matrices rather than in anything
# that is checked. It took a lock around the sweep to prove that was where it
# was coming from.
#
# Task-local storage removes the assumption rather than patching it: nothing is
# shared, so nothing has to be reasoned about, and no future parallel site can
# reintroduce this by forgetting to pass a slot. The struct is built once per
# task per shape; a parallel region's workers borrow their store from a pool
# that outlives them (`_ctsem_scratch`), so it is built once per worker, not
# once per evaluation.
#
# Keyed by a singleton per element type holding a table by dimension, as the
# transpose buffers are (`_ctsem_transpose_buffer`): a key tuple holding the
# type and a run-time dimension is built on the heap at every call.
struct _CTSEMExpmCovKey{T} end

function _expm_cov_scratch(::Type{T}, __d::Int) where {T}
    d = __d
    table = get!(Dict{Int,ExpmCovScratch{T}}, _ctsem_scratch(),
        _CTSEMExpmCovKey{T}())::Dict{Int,ExpmCovScratch{T}}
    sc = get(table, d, nothing)
    if sc === nothing
        sc = ExpmCovScratch{T}(d)
        table[d] = sc
    end
    return sc
end

@inline function _blocks_equal(A::AbstractMatrix, B::AbstractMatrix, __d::Int)
    d = __d
    @inbounds for j in 1:d, i in 1:d
        A[i, j] == B[i, j] || return false
    end
    return true
end

# A is hollow symmetric, read from mat's lower triangle.
@inline function _fill_hollow!(A, mat, __d::Int, ::Type{T}) where {T}
    d = __d
    @inbounds for j in 1:d, i in 1:d
        A[i, j] = i == j ? zero(T) : (i > j ? T(mat[i, j]) : T(mat[j, i]))
    end
    # Shift the diagonal by an upper bound on the largest eigenvalue, so no
    # entry of `exp(A)` exceeds one and it cannot overflow. Exact rather than a
    # tolerance: `sdcovexpm2cov!` normalises by `sqrt(Y[i,i]*Y[j,j])` and
    # `exp(A - c*I) = exp(-c)*exp(A)`, so the common factor divides straight
    # back out. The coordinate is unbounded now that the squash lives in the
    # construction, and without this a single step to a large one turns the
    # matrix into NaN.
    #
    # Both the primal and the pullback build `A` here, so both see the shift
    # and the `exp` cache keys on the same matrix. Differentiating through `c`
    # needs no counterpart in the pullback: the composite does not depend on
    # it, so dSigma/dc is exactly zero and the chain-rule term vanishes.
    #
    # The row-sum (infinity) norm bounds the spectral radius of a symmetric
    # matrix and costs one pass over `A`.
    _hollow_shift!(A, d, T)
    return nothing
end

# Set the diagonal of the hollow `A` to minus its largest row sum of absolute
# values, whatever the diagonal held: `_fill_hollow!` says why.
@inline function _hollow_shift!(A, __d::Int, ::Type{T}) where {T}
    d = __d
    shift = zero(T)
    @inbounds for i in 1:d
        rowsum = zero(T)
        for j in 1:d
            j == i || (rowsum += abs(A[i, j]))
        end
        rowsum > shift && (shift = rowsum)
    end
    @inbounds for i in 1:d
        A[i, i] = -shift
    end
    return nothing
end

"""
    _expm_cov_slot!(sc, A, dim, cells)

Index of the cache slot holding the exponential for this `A` and these solved
zero cells, filling it on a miss. With no such cells that is `exp(A)`. With
some, the slot also holds `A` with them solved (`sc.Stab`), which the
exponential is then of, the solve's factor (`sc.Htab`) and whether it found
its solution (`sc.oktab`); the key stays the matrix as it was handed over.
"""
function _expm_cov_slot!(sc::ExpmCovScratch{T}, A, __d::Int,
    cells::CTSEMZeroCells) where {T}
    d = __d
    _EXPM_COV_CALLS[] += 1
    @inbounds for e in 1:sc.nslots[]
        sc.Ztab[e] == cells.id && _blocks_equal(sc.Atab[e], A, d) && return e
    end
    _EXPM_COV_MISSES[] += 1
    slot = sc.nextslot[]
    @inbounds begin
        copyto!(sc.Atab[slot], A)
        sc.Ztab[slot] = cells.id
        sc.oktab[slot] = true
        if cells.id == UInt(0)
            my_exp!(sc.Ytab[slot], A, sc.W1, sc.eb, d)
        else
            z = length(cells.rows)
            size(sc.Stab[slot], 1) == d || (sc.Stab[slot] = zeros(T, d, d))
            size(sc.Htab[slot], 1) == z || (sc.Htab[slot] = zeros(Float64, z, z))
            length(sc.zq) == z || (resize!(sc.zq, z); resize!(sc.zl, z))
            S = sc.Stab[slot]
            copyto!(S, A)
            ok = _zcov_solved!(S, sc.Htab[slot], cells, d, sc.Ytmp, sc.W1, sc.eb, sc.zq)
            sc.oktab[slot] = ok
            ok && my_exp!(sc.Ytab[slot], S, sc.W1, sc.eb, d)
        end
    end
    sc.nslots[] = max(sc.nslots[], slot)
    sc.nextslot[] = slot == _EXPM_CACHE_SLOTS ? 1 : slot + 1
    return slot
end

"""
    _expm_cov_diagonal(A, dim)

Whether the hollow `A` built from `mat` is exactly zero, derivatives included
(`_zero_deep`) -- the case of a diagonal covariance, the default MANIFESTVAR.
Then `exp(A) = I`, the construction is `D^2` exactly and its pullback has a
closed form, so neither needs the exponential or its Frechet derivative. That
is not a small saving: on a model with 30 manifest variables the MANIFESTVAR
pullback's 30 x 30 Frechet derivative was 35% of a Laplace gradient
(the SNSF pilot, dev1). Deep, not on values: an off-diagonal parameter that
happens to sit at 0 still has a derivative, which the general route keeps.
"""
@inline function _expm_cov_diagonal(A, __d::Int)
    d = __d
    @inbounds for j in 1:d, i in 1:d
        _zero_deep(A[i, j]) || return false
    end
    return true
end

"""
    sdcovexpm2cov!(buffer, mat, dim, cells)

Write `D * normalise(exp(A)) * D` into `buffer.out`, where `D` is `mat`'s
diagonal and `A` is hollow symmetric from `mat`'s lower triangle. The cells
`cells` names are zero covariances: `A` is solved there so that `exp(A)` is
zero (cov_zero.jl), and the result is exactly zero. Where that solve finds no
solution the result is NaN, an invalid point.
"""
sdcovexpm2cov!(buffer, mat, d::Int) = sdcovexpm2cov!(buffer, mat, d, _CTSEM_NO_ZERO_CELLS)

function sdcovexpm2cov!(buffer, mat, __d::Int, cells::CTSEMZeroCells)
    d = __d
    T = eltype(buffer.out)
    sc = _expm_cov_scratch(T, d)
    A = sc.A
    _fill_hollow!(A, mat, d, T)
    if _expm_cov_diagonal(A, d)
        @inbounds for j in 1:d, i in 1:d
            buffer.out[i, j] = i == j ? T(mat[i, i])^2 : zero(T)
        end
        return nothing
    end
    slot = _expm_cov_slot!(sc, A, d, cells)
    if !sc.oktab[slot]
        fill!(buffer.out, _ctsem_nan(T))
        return nothing
    end
    Y = sc.Ytab[slot]
    yd, g = sc.yd, sc.g
    @inbounds for i in 1:d
        yd[i] = sqrt(Y[i, i])
        g[i] = T(mat[i, i]) / yd[i]
    end
    @inbounds for j in 1:d, i in 1:d
        buffer.out[i, j] = i == j ? T(mat[i, i])^2 : g[i] * g[j] * Y[i, j]
    end
    @inbounds for c in eachindex(cells.rows)
        i = cells.rows[c]; j = cells.cols[c]
        buffer.out[i, j] = zero(T)
        buffer.out[j, i] = zero(T)
    end
    return nothing
end

"""
    _sdcovexpm2cov_pullback!(mat_bar, mat, cov_bar, d)

Reverse pass of `sdcovexpm2cov!`, accumulating into `mat_bar` in `mat`'s own
layout. Follows `_sdcovsqrt2cov_pullback!`'s convention: the cotangent is
symmetrised by adding both triangles.
"""
function _sdcovexpm2cov_pullback!(mat_bar::AbstractMatrix, mat::AbstractMatrix,
        cov_bar::AbstractMatrix, d::Int, cells::CTSEMZeroCells=_CTSEM_NO_ZERO_CELLS)
    d == 0 && return mat_bar
    all(iszero, cov_bar) && return mat_bar
    _expm_cov_pullback_map!(mat_bar, mat, cov_bar, d, cells) && return mat_bar
    return _sdcovexpm2cov_pullback_body!(mat_bar, mat, cov_bar, d, cells)
end

"""
    _expm_cov_pullback_map!(mat_bar, mat, cov_bar, d, cells)

The pullback as a matrix, where `mat`'s off-diagonal cells carry no
derivative (`_constant_deep`). The covariance is `S R S`, `S` the sds on
`mat`'s diagonal and `R` the correlations, which the off-diagonal cells alone
set. Through fixed correlations, `R`'s pullback is linear in its cotangent,
whatever number that is, so the Float64 scratch keeps it, for the
off-diagonal values, as a map from the `d(d-1)/2` pairs' cotangents (each
pair's sum) to `mat_bar`'s off-diagonal cells, built from as many Float64
pullbacks at unit sds once its pullbacks have cost that many; its Frechet
derivatives and the solved cells' fold are in it. A pullback is then a product
with the map, of the cotangent scaled by the sds (`R`'s cotangent), and the
sds' own cotangent in closed form, `2 cbar_ii s_i` plus each pair's
`(cbar_ij + cbar_ji) s_j R_ij`: the sds may carry derivatives. The maps have a
store of their own: a Laplace unit's own matrices pass through the
exponential's slots between two pullbacks of a population one, and a miss
there solves the zero cells again. A Laplace unit's sweeps pull DIFFUSION and
T0VAR back at duals and jets whose correlations no effect reaches, the sds
often reached; on the affect pilot's tied model, whose effects reach the
noise sds, the general route took about three quarters of the parameter
layer's reverse at duals (2026-12-23). Per-subject gradients at Float64 pull
one covariance back once a subject, at the subject's sds. `false`, with
nothing done, before the map is built, where an off-diagonal cell carries a
derivative or `mat` is not Float64 underneath, where the matrix is diagonal
(`_expm_cov_diagonal`) or where the map is not finite (no solution for the
zero cells): the general route then.
"""
function _expm_cov_pullback_map!(mat_bar::AbstractMatrix, mat::AbstractMatrix,
    cov_bar::AbstractMatrix, __d::Int, cells::CTSEMZeroCells)
    d = __d
    T = promote_type(eltype(mat), eltype(cov_bar))
    _primal_type(T) === Float64 || return false
    @inbounds for j in 1:d, i in (j + 1):d
        _constant_deep(mat[i, j]) || return false
    end
    sc = _expm_cov_scratch(Float64, d)
    A = sc.A
    offdiagonal = false
    @inbounds for j in 1:d, i in 1:d
        a = i == j ? 0.0 : Float64(_primal(i > j ? mat[i, j] : mat[j, i]))
        A[i, j] = a
        offdiagonal |= !iszero(a)
    end
    # A diagonal covariance's pullback is the body's closed form.
    offdiagonal || return false
    e = 0
    @inbounds for k in 1:sc.Pn[]
        sc.Pz[k] == cells.id && _blocks_equal(sc.Pkey[k], A, d) && (e = k; break)
    end
    if e == 0
        e = sc.Pnext[]
        size(sc.Pkey[e]) == (d, d) || (sc.Pkey[e] = zeros(d, d))
        copyto!(sc.Pkey[e], A)
        sc.Pz[e] = cells.id
        sc.Pcount[e] = 0
        sc.Pbuilt[e] = false
        sc.Pn[] = max(sc.Pn[], e)
        sc.Pnext[] = e == _EXPM_CACHE_SLOTS ? 1 : e + 1
    end
    if !sc.Pbuilt[e]
        (sc.Pcount[e] += max(1, sizeof(T) ÷ 8)) < div(d * (d - 1), 2) &&
            return false
        _expm_cov_build_map!(sc, e, d, cells) || return false
    end
    P = sc.Ptab[e]
    R = sc.Rtab[e]
    # The off-diagonal cells': R's cotangent, each pair's scaled by its sds,
    # through the map. Its diagonal rows are the sds' at unit sds, left out.
    c = 0
    @inbounds for j in 1:d, i in (j + 1):d
        c += 1
        w = (cov_bar[i, j] + cov_bar[j, i]) * mat[i, i] * mat[j, j]
        k = 0
        for s in 1:d, r in 1:d
            k += 1
            p = P[k, c]
            (r == s || iszero(p)) || (mat_bar[r, s] += p * w)
        end
    end
    # The sds'.
    @inbounds for i in 1:d
        g = 2 * cov_bar[i, i] * mat[i, i]
        for j in 1:d
            j == i || iszero(R[i, j]) || (g += (cov_bar[i, j] + cov_bar[j, i]) * mat[j, j] * R[i, j])
        end
        mat_bar[i, i] += g
    end
    return true
end

"""Entry `e`'s pullback map (`_expm_cov_pullback_map!`): the Float64
pullback of each pair's cotangent in turn, at the key's off-diagonal values
and unit sds, and the correlations there. `false` where they are not finite,
the entry's count then starting again."""
function _expm_cov_build_map!(sc::ExpmCovScratch{Float64}, e::Int, __d::Int,
    cells::CTSEMZeroCells)
    d = __d
    ncol = div(d * (d - 1), 2)
    P = sc.Ptab[e]
    size(P) == (d * d, ncol) || (P = sc.Ptab[e] = zeros(d * d, ncol))
    R = sc.Rtab[e]
    size(R) == (d, d) || (R = sc.Rtab[e] = zeros(d, d))
    key = sc.Pkey[e]
    M = zeros(d, d)
    @inbounds for j in 1:d, i in j:d
        M[i, j] = i == j ? 1.0 : key[i, j]
    end
    E = zeros(d, d)
    B = zeros(d, d)
    c = 0
    for j in 1:d, i in (j + 1):d
        c += 1
        E[i, j] = 1.0
        fill!(B, 0.0)
        _sdcovexpm2cov_pullback_body!(B, M, E, d, cells)
        E[i, j] = 0.0
        @inbounds for k in 1:(d * d)
            P[k, c] = B[k]
        end
    end
    sdcovexpm2cov!((out=R,), M, d, cells)
    if all(isfinite, P) && all(isfinite, R)
        sc.Pbuilt[e] = true
    else
        sc.Pcount[e] = 0
    end
    return sc.Pbuilt[e]
end

function _sdcovexpm2cov_pullback_body!(mat_bar::AbstractMatrix, mat::AbstractMatrix,
        cov_bar::AbstractMatrix, __d::Int, cells::CTSEMZeroCells)
    d = __d
    T = promote_type(eltype(mat), eltype(cov_bar))
    sc = _expm_cov_scratch(T, d)
    A = sc.A
    _fill_hollow!(A, mat, d, T)
    if _expm_cov_diagonal(A, d)
        # The general route below at A = 0, where Y = I, the normalisation is
        # the identity and the Frechet map is too: the diagonal gets
        # 2 cbar_ii s_i, and each off-diagonal coordinate the pair's cotangent
        # times s_i s_j (the slope of tanh at 0 is 1).
        @inbounds for i in 1:d
            mat_bar[i, i] += 2 * T(cov_bar[i, i]) * T(mat[i, i])
            for j in 1:(i - 1)
                mat_bar[i, j] += (T(cov_bar[i, j]) + T(cov_bar[j, i])) *
                    T(mat[i, i]) * T(mat[j, j])
            end
        end
        return mat_bar
    end
    slot = _expm_cov_slot!(sc, A, d, cells)
    solved = cells.id != UInt(0)
    if !sc.oktab[slot]
        # The forward pass was NaN here: no solution for the zero cells.
        @inbounds for i in 1:d, j in 1:i
            mat_bar[i, j] = _ctsem_nan(T)
        end
        return mat_bar
    end
    Y = sc.Ytab[slot]
    yd = sc.yd
    @inbounds for i in 1:d
        yd[i] = sqrt(Y[i, i])
    end
    # A solved cell's covariance is the constant zero, whatever its cotangent.
    mask = sc.M1
    if solved
        fill!(mask, zero(T))
        @inbounds for c in eachindex(cells.rows)
            mask[cells.rows[c], cells.cols[c]] = one(T)
            mask[cells.cols[c], cells.rows[c]] = one(T)
        end
    end

    Ybar = sc.Ybar
    fill!(Ybar, zero(T))
    # Sigma_ii = s_i^2 exactly, so the diagonal carries no dependence on Y.
    # Off the diagonal Sigma_ij = s_i s_j C_ij with C_ij = Y_ij / (y_i y_j).
    @inbounds for i in 1:d
        acc = 2 * T(cov_bar[i, i]) * T(mat[i, i])
        for j in 1:d
            j == i && continue
            solved && !iszero(mask[i, j]) && continue
            w = T(cov_bar[i, j]) + T(cov_bar[j, i])
            # For a fixed i this visits each j once, and `w` already carries
            # both of that pair's cotangent entries, so there is no halving.
            acc += w * T(mat[j, j]) * (Y[i, j] / (yd[i] * yd[j]))
        end
        mat_bar[i, i] += acc
    end
    # C -> Y. Only the symmetrisation of Ybar matters downstream, because the
    # Frechet map at a symmetric A sends symmetric directions to symmetric
    # results, so putting the whole pair weight in the lower triangle is exact.
    @inbounds for i in 1:d, j in 1:(i - 1)
        solved && !iszero(mask[i, j]) && continue
        w = T(cov_bar[i, j]) + T(cov_bar[j, i])
        cbar = w * T(mat[i, i]) * T(mat[j, j])
        cij = Y[i, j] / (yd[i] * yd[j])
        Ybar[i, j] += cbar / (yd[i] * yd[j])
        Ybar[i, i] -= cbar * cij / (2 * Y[i, i])
        Ybar[j, j] -= cbar * cij / (2 * Y[j, j])
    end
    # Y = exp(A), and the adjoint of E -> L(A, E) is L(A', .) = L(A, .) for
    # symmetric A, so the same map serves the pullback.
    if !solved
        my_exp_frechet!(sc.Ytmp, sc.Abar, A, Ybar, sc.fb)
        @inbounds for i in 1:d, j in 1:(i - 1)
            mat_bar[i, j] += sc.Abar[i, j] + sc.Abar[j, i]
        end
        return mat_bar
    end
    # With solved cells `Y` is the exponential of the solved matrix, and those
    # cells' cotangent goes to the open ones (`_zcov_fold!`). `mask` has done
    # its work, so the fold takes its matrix as scratch.
    S = sc.Stab[slot]
    my_exp_frechet!(sc.Ytmp, sc.Abar, S, Ybar, sc.fb)
    L = sc.M2
    z = length(cells.rows)
    length(sc.zq) == z || (resize!(sc.zq, z); resize!(sc.zl, z))
    _zcov_fold!(L, sc.Abar, S, cells, sc.Htab[slot], d, sc.Ytmp, sc.M1, sc.fb, sc.zq, sc.zl)
    @inbounds for c in eachindex(cells.rows)
        i = cells.rows[c]; j = cells.cols[c]
        # What the loop below adds at a solved cell, which has no cotangent.
        mat_bar[i, j] -= sc.Abar[i, j] + sc.Abar[j, i] - (L[i, j] + L[j, i]) / 2
    end
    @inbounds for i in 1:d, j in 1:(i - 1)
        mat_bar[i, j] += sc.Abar[i, j] + sc.Abar[j, i] - (L[i, j] + L[j, i]) / 2
    end
    return mat_bar
end
