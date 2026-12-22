# The Gaussian measurement update, one indicator at a time.
#
# Given a row's prior `x ~ N(x0, P)` and its observed manifests
#
#     y_i = mu_i + L_i x0 + h_i (x - x0) + e_i,   e_i ~ N(0, d_i) independent,
#
# each indicator is a scalar observation of a state whose moments the ones
# before it have already updated (`h` is Jy's row, which the covariance reads,
# and `L` LAMBDA's, which the mean reads; they are one matrix in a linear
# model). With `delta` the mean's move so far, `r_i = y_i - mu_i - L_i x0`,
#
#     q = P h',  s = h q + d_i,  v = r_i - h delta,  k = q / s
#     delta += k v,   P -= k q',   ll -= (log s + v^2 / s) / 2
#
# which is the joint update's posterior and likelihood exactly, at two passes
# over an `n x n` matrix an indicator. The joint update it replaced (juliaFit
# before 2026-12) formed and factored the `m x m` innovation covariance and a
# Joseph form around it, forward and again in the reverse: with eight indicators
# of four states, about three times the multiplications.
#
# Errors that covary are made independent first: with `L L'` the Cholesky
# factor of the row's error covariance, `L^-1 h`, `L^-1 r` have unit variances
# (`_whiten!`). Whether they can covary is the model's structure
# (`errors_independent`), never a value: a covariance that happens to be zero
# still has a derivative.
#
# # The ridge
#
# Stan adds 1e-10 to the diagonal of every covariance it factors. Here it is
# part of the error variance, `d_i + 1e-10`, in the gain, the posterior and the
# likelihood alike, so one consistent model is computed and differentiated.
#
# # In an explosive direction
#
# After a long interval under a positive drift eigenvalue `P` is huge in one
# direction (1e10 on the SNSF pilot) and one indicator removes nearly all of
# it: `P - k q'` cancels, leaving a rounding error of 1e-16 of what was there,
# which can be more than what is left. `P h' = d k` holds exactly after the
# update, so the error shows as `z = P h' - d k`, and `P -= (z k' + k z') / 2`
# removes the part of it along the direction. The reverse has the same step
# (`_sequential_reverse!`). Both are taken only where the indicator removes
# most of a variance (`_CTSEM_STEP_REFINE`): elsewhere they change nothing.
# Against 256-bit arithmetic, at predicted variances to 1e10, the refined steps
# are as accurate as the joint Joseph form was (scripts/sequential-update-2026-12/).

"""Added to every error variance, and to a covariance before it is factored;
see the top of `sequential_update.jl`."""
const _CTSEM_RIDGE = 1e-10

"""How many times its error variance an indicator's innovation variance is
before its step is refined (`sequential_update.jl`): the plain step's relative
error is about this times 1e-16."""
const _CTSEM_STEP_REFINE = 1e3

"""
One row's update, an indicator at a time: what it was given (`h`, an
indicator's loading a column; the error variances `d`; the innovations at the
prior mean `r`), what each step computed (the gains `k`, innovation variances
`s`, innovations `v`, and `delta`, the mean's move after each) and the posterior
covariance `P`. The reverse reads these and nothing else, the covariances
between steps rebuilt from `P` by adding back what each step removed, which
adds positive terms and cancels nothing.

`L` is the errors' Cholesky factor where they covary. `w0`, `w` and `X` belong
to the columns of the deviations the filter integrates (`_hybrid_update!`):
each one's innovation at the row's start (`w0`) and at its step (`w`), and the
columns' move over the row.
"""
mutable struct CTSEMUpdateSteps{T}
    h::Matrix{T}        # n x m
    d::Vector{T}
    r::Vector{T}
    s::Vector{T}
    v::Vector{T}
    k::Matrix{T}        # n x m
    delta::Matrix{T}    # n x (m + 1), the first column zero
    P::Matrix{T}        # n x n
    qv::Vector{T}
    zv::Vector{T}
    L::Matrix{T}        # m x m
    correlated::Bool
    w0::Matrix{T}       # q x m
    w::Matrix{T}        # q x m
    X::Matrix{T}        # n x q
    ll::T
end
CTSEMUpdateSteps(::Type{T}, n::Int, m::Int) where {T} = CTSEMUpdateSteps{T}(zeros(T, n, m),
    zeros(T, m), zeros(T, m), zeros(T, m), zeros(T, m), zeros(T, n, m), zeros(T, n, m + 1),
    zeros(T, n, n), zeros(T, n), zeros(T, n), zeros(T, 0, 0), false, zeros(T, 0, 0),
    zeros(T, 0, 0), zeros(T, 0, 0), zero(T))

"""
The reverse's working storage (`_sequential_reverse!`): the cotangents it leaves
of `h`, `r` and `d`, those of the mean's move and of the errors' covariance, and
the running covariance. `kx`, `hx`, `vx` and `hhx` are what the integrated
deviations add at each step (`_hybrid_reverse_steps!`).
"""
struct CTSEMUpdateBars{T}
    h::Matrix{T}        # n x m
    r::Vector{T}
    d::Vector{T}
    delta::Vector{T}
    P::Matrix{T}        # n x n
    p::Vector{T}
    g::Vector{T}
    kb::Vector{T}
    x::Vector{T}
    Pbar::Matrix{T}     # n x n
    L::Matrix{T}        # m x m
    R::Matrix{T}
    W::Matrix{T}
    kx::Matrix{T}       # n x m
    hx::Matrix{T}
    vx::Vector{T}
    hhx::Vector{T}
end
function CTSEMUpdateBars(::Type{T}, n::Int, m::Int) where {T}
    z(r, c) = zeros(T, r, c)
    v(r) = zeros(T, r)
    return CTSEMUpdateBars{T}(z(n, m), v(m), v(m), v(n), z(n, n), v(n), v(n), v(n), v(n),
        z(n, n), z(m, m), z(m, m), z(m, m), z(n, m), z(n, m), v(m), v(m))
end

# ---------------------------------------------------------------------------
# Loops over a vector's rows in register-wide blocks. `n` is a handful, and a
# `@simd` loop over it runs in its scalar remainder: the vectoriser unrolls to
# sixteen rows a pass. A block held as a tuple is one vector instruction
# whatever `n` is. Doubles take fours, a pair and a single; every other number
# type singles, so a dual's instance is one small loop.

@inline function _each_block(f::F, ::Type{T}, n::Int) where {F,T}
    a = 0
    if T === Float64
        while a + 4 <= n
            f(Val(4), a)
            a += 4
        end
        if a + 2 <= n
            f(Val(2), a)
            a += 2
        end
    end
    while a < n
        f(Val(1), a)
        a += 1
    end
    return nothing
end
@inline _blk(A, o::Int, ::Val{W}) where {W} = ntuple(w -> @inbounds(A[o + w]), Val(W))
@inline _blk_zero(::Type{T}, ::Val{W}) where {T,W} = ntuple(_ -> zero(T), Val(W))
@inline function _blk_store!(A, o::Int, t::NTuple{W}) where {W}
    ntuple(w -> (@inbounds(A[o + w] = t[w]); nothing), Val(W))
    return nothing
end
# acc + s A[o + 1:W]; a function, so the loop's accumulator is never captured.
@inline _blk_axpy(acc::NTuple{W}, s, A, o::Int) where {W} =
    ntuple(w -> @inbounds(muladd(s, A[o + w], acc[w])), Val(W))

"""`y = A x`, `A` an `n x n` matrix; `x` and `y` start after `ox` and `oy`."""
@inline function _blk_mulvec!(y, oy::Int, A::Matrix{T}, x, ox::Int, n::Int) where {T}
    _each_block(T, n) do b, a
        acc = _blk_zero(T, b)
        for j in 1:n
            acc = _blk_axpy(acc, @inbounds(x[ox + j]), A, (j - 1) * n + a)
        end
        _blk_store!(y, oy + a, acc)
    end
    return y
end

"""`A += alpha x y'`, `A` an `n x n` matrix."""
@inline function _blk_ger!(A::Matrix{T}, alpha, x, ox::Int, y, oy::Int, n::Int) where {T}
    for j in 1:n
        t = alpha * @inbounds(y[oy + j])
        oj = (j - 1) * n
        _each_block(T, n) do b, a
            _blk_store!(A, oj + a, _blk_axpy(_blk(A, oj + a, b), t, x, ox + a))
        end
    end
    return A
end

"""`A += alpha (x y' + y x')`, `A` an `n x n` matrix."""
@inline function _blk_ger2!(A::Matrix{T}, alpha, x, ox::Int, y, oy::Int, n::Int) where {T}
    for j in 1:n
        tx = alpha * @inbounds(x[ox + j])
        ty = alpha * @inbounds(y[oy + j])
        oj = (j - 1) * n
        _each_block(T, n) do b, a
            acc = _blk_axpy(_blk(A, oj + a, b), ty, x, ox + a)
            _blk_store!(A, oj + a, _blk_axpy(acc, tx, y, oy + a))
        end
    end
    return A
end

"""`y += alpha x`, both `n` long."""
@inline function _blk_axpy!(y::AbstractArray{T}, oy::Int, alpha, x, ox::Int, n::Int) where {T}
    _each_block(T, n) do b, a
        _blk_store!(y, oy + a, _blk_axpy(_blk(y, oy + a, b), alpha, x, ox + a))
    end
    return y
end

"""`acc + x'y`, both `n` long."""
@inline function _blk_dot(x, ox::Int, y, oy::Int, n::Int, acc)
    @inbounds for a in 1:n
        acc = muladd(x[ox + a], y[oy + a], acc)
    end
    return acc
end

# ---------------------------------------------------------------------------
# Forward

"""
Load a row into `st`: the loadings `H[observed, :]`, the innovations at the
prior mean (`data - mu - L x`), the error variances from `Theta`, whitened
where the errors may covary, and the prior covariance. `false` where the
errors' covariance does not factor.
"""
function _load_steps!(st::CTSEMUpdateSteps{T}, H, L, mu, x, P::Matrix{T}, Theta,
    data::AbstractMatrix, obs_col::Int, observed::AbstractVector{Int}, relin::Bool, n::Int,
    independent::Bool) where {T}
    m = length(observed)
    h, r, d = st.h, st.r, st.d
    @inbounds for i in 1:m
        o = observed[i]
        acc = T(mu[relin ? i : o])
        for a in 1:n
            h[a, i] = H[o, a]
            acc = muladd(L[o, a], x[a], acc)
        end
        r[i] = data[o, obs_col] - acc
    end
    # The prior's lower triangle, both ways.
    Pw = st.P
    @inbounds for j in 1:n, i in j:n
        Pw[i, j] = P[i, j]
        Pw[j, i] = P[i, j]
    end
    st.ll = zero(T)
    st.correlated = !independent && m > 1
    st.correlated && return _whiten_steps!(st, Theta, observed, n)
    @inbounds for i in 1:m
        d[i] = Theta[observed[i], observed[i]] + T(_CTSEM_RIDGE)
    end
    return true
end

function _whiten_steps!(st::CTSEMUpdateSteps{T}, Theta, observed::AbstractVector{Int},
    n::Int) where {T}
    m = length(observed)
    size(st.L, 1) >= m || (st.L = zeros(T, length(st.d), length(st.d)))
    ok, ll = _whiten!(st.L, st.h, st.r, Theta, observed, n)
    ok || return false
    st.ll = ll
    @inbounds for i in 1:m
        st.d[i] = one(T)
    end
    return true
end

"""
Errors that covary, made independent: `L L' = Theta[observed, observed] +
ridge`, then `L^-1` on the loadings' rows (`h`'s columns) and on the innovations
`r`. Whether the covariance factored, and the log likelihood's share,
`-logdet(L)`. For arrays of any number: the second order hands it its tangents'
(`TanNums`).
"""
function _whiten!(L, h, r::AbstractVector{T}, Theta, observed::AbstractVector{Int},
    n::Int) where {T}
    m = length(observed)
    ll = zero(T)
    @inbounds for j in 1:m
        acc = Theta[observed[j], observed[j]] + T(_CTSEM_RIDGE)
        for p in 1:(j - 1)
            acc -= L[j, p] * L[j, p]
        end
        acc > zero(T) || return false, ll
        u = sqrt(acc)
        L[j, j] = u
        ll -= log(u)
        for i in (j + 1):m
            t = T(Theta[observed[i], observed[j]])
            for p in 1:(j - 1)
                t -= L[i, p] * L[j, p]
            end
            L[i, j] = t / u
        end
    end
    @inbounds for i in 1:m
        _whiten_column!(h, L, i, n)
        t = r[i]
        for p in 1:(i - 1)
            t -= L[i, p] * r[p]
        end
        r[i] = t / L[i, i]
    end
    return true, ll
end

"""Column `i` of `h`, `n` long, whitened, the columns before it already so."""
@inline function _whiten_column!(h, L, i::Int, n::Int)
    lh = size(h, 1)
    for p in 1:(i - 1)
        _blk_axpy!(h, (i - 1) * lh, -L[i, p], h, (p - 1) * lh, n)
    end
    u = inv(L[i, i])
    @inbounds for a in 1:n
        h[a, i] *= u
    end
    return nothing
end

"""
    _sequential_update!(st, n, m, z)

Run the loaded row's steps (`sequential_update.jl`), leaving the posterior
covariance in `st.P`, the mean's move in `st.delta`'s column `m + 1` and the
log likelihood, without its `m log(2 pi) / 2`, in `st.ll`. `false` where an
innovation variance is not positive.

`z`, standard normals or `nothing`, draws the row instead of reading it: the
innovations are then `sqrt(s) z`, which is the joint draw `chol(S) z`, and
`st.r` holds them at the prior mean.
"""
function _sequential_update!(st::CTSEMUpdateSteps{T}, n::Int, m::Int, z=nothing) where {T}
    h, k, P, delta, qv, zv = st.h, st.k, st.P, st.delta, st.qv, st.zv
    ll = st.ll
    @inbounds for i in 1:m
        oh = (i - 1) * n
        _blk_mulvec!(qv, 0, P, h, oh, n)
        s = _blk_dot(h, oh, qv, 0, n, st.d[i])
        # Written so that NaN is refused too.
        s > zero(T) || return false
        is = inv(s)
        move = _blk_dot(h, oh, delta, oh, n, zero(T))
        if z === nothing
            v = st.r[i] - move
        else
            v = sqrt(s) * z[i]
            st.r[i] = v + move
        end
        for a in 1:n
            k[a, i] = qv[a] * is
            delta[a, i + 1] = muladd(k[a, i], v, delta[a, i])
        end
        _blk_ger!(P, -one(T), k, oh, qv, 0, n)
        if s > _CTSEM_STEP_REFINE * st.d[i]
            _blk_mulvec!(zv, 0, P, h, oh, n)
            for a in 1:n
                zv[a] -= st.d[i] * k[a, i]
            end
            _blk_ger2!(P, -T(0.5), zv, 0, k, oh, n)
        end
        st.s[i] = s
        st.v[i] = v
        ll -= (log(s) + v * v * is) / 2
    end
    st.ll = ll
    return true
end

# ---------------------------------------------------------------------------
# Reverse

"""
    _sequential_reverse!(b, st, xbar, Pbar, n, m, llbar)

Undo the steps `st` holds. `xbar` is the cotangent of the posterior mean, left
as it is; `Pbar` that of the posterior covariance, which leaves as the prior's;
`llbar` the log likelihood's. The cotangents of the loadings, the innovations
at the prior mean and the error variances are left in `b`.

A step back, with `p = Pbar k`, `kb = v deltabar`, `A = I - k h`:

    vbar = k deltabar - llbar v / s
    hbar = P+ (kb / s - 2 p) - (k'kb - llbar (v^2 / s - 1)) k - vbar delta-
    dbar = k'p - k'kb / s + llbar ((v / s)^2 - 1 / s) / 2
    Pbar = A' Pbar A + sym(A'kb h) / s + (dbar - k'p + k'kb / s) h'h
    deltabar -= vbar h'

in the posterior covariance `P+` and the gain throughout, never the covariance
before the step: in an explosive direction (top of this file) products with
that one cancel to nothing. `(A' Pbar A) k = (d / s) A' Pbar k` holds exactly,
so where the step is refined its residual is removed as the forward's is.

`extra` where deviations the filter integrates add theirs, `b.kx` to `kb`, `b.vx`
to `vbar`, `b.hhx` to what multiplies `h'h` and `b.hx` to `hbar`
(`_hybrid_reverse_steps!`).
"""
function _sequential_reverse!(b::CTSEMUpdateBars{T}, st::CTSEMUpdateSteps{T},
    xbar::AbstractVector{T}, Pbar::Matrix{T}, n::Int, m::Int, llbar::T,
    extra::Bool) where {T}
    h, k, delta = st.h, st.k, st.delta
    hbar, P, p, g, kb, dbar = b.h, b.P, b.p, b.g, b.kb, b.delta
    @inbounds for j in 1:n
        dbar[j] = xbar[j]
        for i in 1:j
            t = (Pbar[i, j] + Pbar[j, i]) / 2
            Pbar[i, j] = t
            Pbar[j, i] = t
        end
    end
    copyto!(P, st.P)
    @inbounds for i in m:-1:1
        oh = (i - 1) * n
        s, v = st.s[i], st.v[i]
        is = inv(s)
        e = v * is
        _blk_mulvec!(p, 0, Pbar, k, oh, n)
        c = _blk_dot(k, oh, p, 0, n, zero(T))
        vbar = _blk_dot(k, oh, dbar, 0, n, -llbar * e)
        for a in 1:n
            kb[a] = v * dbar[a]
        end
        hh = llbar * (e * e - is) / 2
        if extra
            for a in 1:n
                kb[a] += b.kx[a, i]
            end
            vbar += b.vx[i]
            hh += b.hhx[i]
        end
        kkb = _blk_dot(k, oh, kb, 0, n, zero(T))
        # h's: P+ (kb / s - 2 p), then the gain's and the mean's.
        for a in 1:n
            g[a] = kb[a] * is - 2 * p[a]
        end
        _blk_mulvec!(hbar, oh, P, g, 0, n)
        t = 2 * hh * s - kkb
        for a in 1:n
            hbar[a, i] += t * k[a, i] - vbar * delta[a, i]
        end
        extra && _blk_axpy!(hbar, oh, one(T), b.hx, oh, n)
        b.r[i] = vbar
        b.d[i] = c - kkb * is + hh
        # The covariance before the step, for the one before it.
        i == 1 || _blk_ger!(P, s, k, oh, k, oh, n)
        # Pbar + g h + h' g': A' Pbar A and the rest, g their half.
        if s > _CTSEM_STEP_REFINE * st.d[i]
            for a in 1:n
                g[a] = c * h[a, i] / 2 - p[a]
            end
            _blk_ger2!(Pbar, one(T), g, 0, h, oh, n)
            _blk_mulvec!(g, 0, Pbar, k, oh, n)
            t = st.d[i] * is
            for a in 1:n
                g[a] = -(g[a] - t * (p[a] - c * h[a, i])) / 2 +
                    ((kb[a] - kkb * h[a, i]) * is + hh * h[a, i]) / 2
            end
        else
            t = c + hh - kkb * is
            for a in 1:n
                g[a] = (kb[a] * is + t * h[a, i]) / 2 - p[a]
            end
        end
        _blk_ger2!(Pbar, one(T), g, 0, h, oh, n)
        for a in 1:n
            dbar[a] -= vbar * h[a, i]
        end
    end
    return nothing
end

"""
The whitening's reverse (`_whiten!`): the cotangents of the loadings `hbar`, the
innovations `rbar` and the `q` integrated columns' innovations `wbar` taken back
to what they were, `L^-T` on each, and the errors' covariance's into `Rbar`
through the factor: `Lbar = -tril(hbar h' + rbar r' + wbar'w0) - llbar
diag(1 / L_ii)`. `Lbar` and `W` are scratch.
"""
function _unwhiten!(Rbar, hbar, rbar::AbstractVector{T}, wbar, Lbar, W, L, h, r, w0, n::Int,
    m::Int, q::Int, llbar) where {T}
    _unwhiten_columns!(hbar, L, n, m)
    q == 0 || _unwhiten_columns!(wbar, L, q, m)
    @inbounds for i in m:-1:1
        t = rbar[i]
        for p in (i + 1):m
            t -= L[p, i] * rbar[p]
        end
        rbar[i] = t / L[i, i]
    end
    @inbounds for j in 1:m, i in j:m
        acc = _blk_dot(hbar, (i - 1) * size(hbar, 1), h, (j - 1) * size(h, 1), n, rbar[i] * r[j])
        for c in 1:q
            acc = muladd(wbar[c, i], w0[c, j], acc)
        end
        Lbar[i, j] = -acc
    end
    @inbounds for i in 1:m
        Lbar[i, i] -= llbar / L[i, i]
    end
    _ctsem_chol_pullback!(Rbar, L, Lbar, m, W)
    return nothing
end

"""`L^-T` on the rows of `X'`: `X`'s `m` columns, `n` long, from the last."""
@inline function _unwhiten_columns!(X, L, n::Int, m::Int)
    lx = size(X, 1)
    @inbounds for i in m:-1:1
        for p in (i + 1):m
            _blk_axpy!(X, (i - 1) * lx, -L[p, i], X, (p - 1) * lx, n)
        end
        u = inv(L[i, i])
        for a in 1:n
            X[a, i] *= u
        end
    end
    return nothing
end

"""
    _ctsem_errors_independent(sp, m)

Whether no two manifests' errors can covary: every off-diagonal MANIFESTVAR
cell fixed at zero and written by no transform.
"""
function _ctsem_errors_independent(sp::EKFParameters, m::Int)
    probe = fill(NaN, length(sp.mutables))
    map_fixed_values!(probe, sp.fixed_indices, sp.fixed_values)
    marker = CTSEMPars(collect(1:length(sp.mutables)), sp.parameter_axis).MANIFESTVAR
    for j in 1:m, i in 1:m
        i == j && continue
        c = marker[i, j]
        (sp.fixed_indices[c] && !sp.transform_indices[c] &&
            !sp.predict_transforms_indices[c] && !sp.update_transforms_indices[c] &&
            !sp.td_transforms_indices[c] && iszero(probe[c])) || return false
    end
    return true
end
