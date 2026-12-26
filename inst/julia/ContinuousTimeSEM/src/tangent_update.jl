# The Gaussian measurement update an indicator at a time, forward and reverse,
# with tangents: `sequential_update.jl`'s steps, each operation in its order
# there paired with its tangent, W directions at once, and a jet's second parts.
#
# The steps' vectors are columns of `n x m` matrices, an indicator a column, so
# what runs here is a handful of operations on columns (`_tan_col_*`) and, for
# an indicator's scalars, ordinary arithmetic on numbers that carry their
# tangents (`_tan_num`). Errors that may covary are whitened by the first
# order's own functions, handed the tangent arrays as arrays of such numbers
# (`TanNums`): they are rare enough not to need a transcription.

# ---------------------------------------------------------------------------
# Numbers that carry an entry's tangents

"""The number an entry with tangents is read as: a dual, or in a jet sweep
(`J`) a jet."""
_tan_numtype(::Val{W}, ::Val{false}) where {W} = ForwardDiff.Dual{Nothing,Float64,W}
_tan_numtype(::Val{W}, ::Val{true}) where {W} = CTSEMTraceJet{W}

"""Entry `i` (linear) of a quantity as a number."""
@inline _tan_num(X::Union{TanMat{W},TanVec{W}}, i::Int, ::Val{false}) where {W} =
    ForwardDiff.Dual{Nothing}(@inbounds(X.v[i]),
        ForwardDiff.Partials(_tan_ld(X.d, W * (i - 1), Val(W))))
@inline _tan_num(X::Union{TanMat{W},TanVec{W}}, i::Int, ::Val{true}) where {W} =
    CTSEMTraceJet{W}(@inbounds(X.v[i]), _tan_ld(X.d, W * (i - 1), Val(W)), @inbounds(X.s[i]))

"""
Set entry `i` to the number `a`. Its tangents are stored where `X` says it has
any; a number whose tangents matter goes into a quantity marked live.
"""
@inline function _tan_num!(X::Union{TanMat{W},TanVec{W}}, i::Int, a::ForwardDiff.Dual) where {W}
    @inbounds X.v[i] = ForwardDiff.value(a)
    X.nz[] && _tan_st!(X.d, W * (i - 1), ForwardDiff.partials(a).values)
    return nothing
end
@inline function _tan_num!(X::Union{TanMat{W},TanVec{W}}, i::Int, a::CTSEMTraceJet{W}) where {W}
    @inbounds X.v[i] = a.v
    X.nz[] && _tan_st!(X.d, W * (i - 1), a.d)
    X.snz[] && (@inbounds X.s[i] = a.s)
    return nothing
end

"""A `TanMat` or `TanVec` as an array of numbers, for the first order's functions."""
struct TanNums{N,D,X} <: AbstractArray{N,D}
    x::X
end
_tan_nums(X::TanMat{W}, J::Val) where {W} = TanNums{_tan_numtype(Val(W), J),2,TanMat{W}}(X)
_tan_nums(X::TanVec{W}, J::Val) where {W} = TanNums{_tan_numtype(Val(W), J),1,TanVec{W}}(X)
Base.size(A::TanNums) = size(A.x.v)
Base.IndexStyle(::Type{<:TanNums}) = IndexLinear()
@inline Base.getindex(A::TanNums{<:ForwardDiff.Dual}, i::Int) = _tan_num(A.x, i, Val(false))
@inline Base.getindex(A::TanNums{<:CTSEMTraceJet}, i::Int) = _tan_num(A.x, i, Val(true))
@inline Base.setindex!(A::TanNums{N}, a, i::Int) where {N} = (_tan_num!(A.x, i, convert(N, a)); a)

# ---------------------------------------------------------------------------
# Operations on columns. A quantity is marked live or not for a whole row before
# its columns are written (`_tan_live!`), and a write fills its column's
# tangents, zeros included, wherever it is live; so each needs only skip the
# terms of an operand without tangents. As with the primitives, a jet's second
# parts are a function of their own.

"""Mark `X` live (`on`), and its second parts (`son`), before its entries are
written one by one."""
@inline function _tan_live!(X::Union{TanMat,TanVec}, on::Bool, son::Bool)
    on ? (X.nz[] = true) : _tan_setnz!(X, false)
    son ? (X.snz[] = true) : _tan_setsnz!(X, false)
    return X
end

"""Mark `X`, which `C` is about to be added to, live where `C` is."""
@inline function _tan_join!(X::Union{TanMat,TanVec}, C::Union{TanMat,TanVec})
    _tan_nz(C) && (X.nz[] = true)
    _tan_snz(C) && (X.snz[] = true)
    return X
end

@inline _tan_live!(on::Bool, son::Bool, X) = (_tan_live!(X, on, son); nothing)
@inline _tan_live!(on::Bool, son::Bool, X, Xs...) =
    (_tan_live!(X, on, son); _tan_live!(on, son, Xs...))
"""Whether any of these has tangents, and whether what is computed from them
has a jet's second parts."""
@inline function _tan_liveness(X, Xs...)
    on = _tan_anylive(X, Xs...)
    return on, X.jet && (on || _tan_anysecond(X, Xs...))
end
@inline _tan_anylive() = false
@inline _tan_anylive(X, Xs...) = _tan_nz(X) || _tan_anylive(Xs...)
@inline _tan_anysecond() = false
@inline _tan_anysecond(X, Xs...) = _tan_snz(X) || _tan_anysecond(Xs...)

@inline _tan_co(X::TanMat, j::Int) = size(X.v, 1) * (j - 1)
@inline _tan_co(::TanVec, ::Int) = 0
"""`acc + dA dB`, lane by lane: a sum over terms kept in lanes, summed across
once at its end (`_jet_tree`)."""
@inline _tan_lanes(acc::NTuple{W,Float64}, dA, oa, dB, ob) where {W} =
    ntuple(w -> @inbounds(muladd(dA[oa + w], dB[ob + w], acc[w])), Val(W))

"""`Y[:, jy] = A' X[:, jx]` with tangents; `A X` where `A` is symmetric."""
function _tan_col_mul!(Y::TanMat{W}, jy::Int, A::TanMat{W}, X::TanMat{W}, jx::Int) where {W}
    fa, fx = _tan_nz(A), _tan_nz(X)
    Y.jet && _tan_col_mul_s!(Y, jy, A, X, jx)
    if fa && fx
        _tan_col_mul_impl!(Y, jy, A, X, jx, Val(true), Val(true))
    elseif fa
        _tan_col_mul_impl!(Y, jy, A, X, jx, Val(true), Val(false))
    elseif fx
        _tan_col_mul_impl!(Y, jy, A, X, jx, Val(false), Val(true))
    else
        _tan_col_mul_impl!(Y, jy, A, X, jx, Val(false), Val(false))
    end
    return Y
end
function _tan_col_mul_impl!(Y::TanMat{W}, jy::Int, A::TanMat{W}, X::TanMat{W}, jx::Int,
    fa::Val{FA}, fx::Val{FX}) where {W,FA,FX}
    k, r = size(A.v)
    oy, ox = _tan_co(Y, jy), _tan_co(X, jx)
    Av, Xv, Yv, dA, dX, dY = A.v, X.v, Y.v, A.d, X.d, Y.d
    live = _tan_nz(Y)
    @inbounds for i in 1:r
        acc = 0.0
        t = _tan_zeros(Val(W))
        for q in 1:k
            la = (q - 1) + k * (i - 1)
            a, b = Av[la + 1], Xv[ox + q]
            acc = muladd(a, b, acc)
            (FA || FX) && (t = _tan_fma(t, fa, fx, dA, W * la, b, a, dX, W * (ox + q - 1)))
        end
        Yv[oy + i] = acc
        live && _tan_st!(dY, W * (oy + i - 1), t)
    end
    return nothing
end
@noinline function _tan_col_mul_s!(Y::TanMat{W}, jy::Int, A::TanMat{W}, X::TanMat{W},
    jx::Int) where {W}
    _tan_snz(Y) || return nothing
    k, r = size(A.v)
    oy, ox = _tan_co(Y, jy), _tan_co(X, jx)
    sa, sx, c = _tan_snz(A), _tan_snz(X), _tan_nz(A) && _tan_nz(X)
    Av, Xv, As, Xs, Ys, dA, dX = A.v, X.v, A.s, X.s, Y.s, A.d, X.d
    @inbounds for i in 1:r
        acc = 0.0
        t = _tan_zeros(Val(W))
        for q in 1:k
            la = (q - 1) + k * (i - 1)
            sa && (acc = muladd(As[la + 1], Xv[ox + q], acc))
            sx && (acc = muladd(Av[la + 1], Xs[ox + q], acc))
            c && (t = _tan_lanes(t, dA, W * la, dX, W * (ox + q - 1)))
        end
        Ys[oy + i] = muladd(2.0, _jet_tree(t), acc)
    end
    return nothing
end

"""`z[i] = X[:, jx]' Y[:, jy]`, with tangents."""
function _tan_col_dot!(z::TanVec{W}, i::Int, X::Union{TanMat{W},TanVec{W}}, jx::Int,
    Y::TanMat{W}, jy::Int) where {W}
    n = size(Y.v, 1)
    ox, oy = _tan_co(X, jx), _tan_co(Y, jy)
    Xv, Yv, dX, dY = X.v, Y.v, X.d, Y.d
    fx, fy = _tan_nz(X), _tan_nz(Y)
    acc = 0.0
    t = _tan_zeros(Val(W))
    @inbounds for a in 1:n
        acc = muladd(Xv[ox + a], Yv[oy + a], acc)
        fx && (t = _tan_axpyo(t, Yv[oy + a], dX, W * (ox + a - 1)))
        fy && (t = _tan_axpyo(t, Xv[ox + a], dY, W * (oy + a - 1)))
    end
    @inbounds z.v[i] = acc
    _tan_nz(z) && _tan_st!(z.d, W * (i - 1), t)
    z.jet && _tan_col_dot_s!(z, i, X, ox, Y, oy, n)
    return nothing
end
@noinline function _tan_col_dot_s!(z::TanVec{W}, i::Int, X::Union{TanMat{W},TanVec{W}},
    ox::Int, Y::TanMat{W}, oy::Int, n::Int) where {W}
    _tan_snz(z) || return nothing
    sx, sy, c = _tan_snz(X), _tan_snz(Y), _tan_nz(X) && _tan_nz(Y)
    acc = 0.0
    t = _tan_zeros(Val(W))
    @inbounds for a in 1:n
        sx && (acc = muladd(X.s[ox + a], Y.v[oy + a], acc))
        sy && (acc = muladd(X.v[ox + a], Y.s[oy + a], acc))
        c && (t = _tan_lanes(t, X.d, W * (ox + a - 1), Y.d, W * (oy + a - 1)))
    end
    @inbounds z.s[i] = muladd(2.0, _jet_tree(t), acc)
    return nothing
end

"""
`Y[:, jy] = alpha a[i] X[:, jx] + beta Y[:, jy]`, with tangents, `a[i]` entry `i`
(linear) of a vector or a matrix. `Y`'s column may start as another's: `Z[:,
jz]` in its place where given.
"""
@inline _tan_col_axpy!(Y::Union{TanMat,TanVec}, jy::Int, alpha, a, i::Int,
    X::Union{TanMat,TanVec}, jx::Int, beta) = _tan_col_axpy!(Y, jy, alpha, a, i, X, jx, beta, Y, jy)
function _tan_col_axpy!(Y::Union{TanMat{W},TanVec{W}}, jy::Int, alpha::Float64,
    a::Union{TanMat{W},TanVec{W}}, i::Int, X::Union{TanMat{W},TanVec{W}}, jx::Int, beta::Float64,
    Z::Union{TanMat{W},TanVec{W}}, jz::Int) where {W}
    n = size(X.v, 1)
    oy, ox, oz = _tan_co(Y, jy), _tan_co(X, jx), _tan_co(Z, jz)
    Y.jet && _tan_col_axpy_s!(Y, oy, alpha, a, i, X, ox, beta, Z, oz, n)
    Xv, Yv, Zv, dX, dY, dZ = X.v, Y.v, Z.v, X.d, Y.d, Z.d
    bz = iszero(beta)
    s = alpha * @inbounds(a.v[i])
    if _tan_nz(Y)
        fa, fx = _tan_nz(a), _tan_nz(X)
        fz = !bz && _tan_nz(Z)
        da = _tan_times(alpha, _tan_ld(a.d, W * (i - 1), Val(W)))
        @inbounds for q in 1:n
            t = fz ? _tan_times(beta, _tan_ld(dZ, W * (oz + q - 1), Val(W))) : _tan_zeros(Val(W))
            fa && (t = _tan_axpby(Xv[ox + q], da, 1.0, t))
            fx && (t = _tan_axpyo(t, s, dX, W * (ox + q - 1)))
            _tan_st!(dY, W * (oy + q - 1), t)
        end
    end
    @inbounds for q in 1:n
        Yv[oy + q] = bz ? s * Xv[ox + q] : muladd(s, Xv[ox + q], beta * Zv[oz + q])
    end
    return nothing
end
@noinline function _tan_col_axpy_s!(Y::Union{TanMat{W},TanVec{W}}, oy::Int, alpha::Float64,
    a::Union{TanMat{W},TanVec{W}}, i::Int, X::Union{TanMat{W},TanVec{W}}, ox::Int, beta::Float64,
    Z::Union{TanMat{W},TanVec{W}}, oz::Int, n::Int) where {W}
    _tan_snz(Y) || return nothing
    sa, sx, c = _tan_snz(a), _tan_snz(X), _tan_nz(a) && _tan_nz(X)
    sz = !iszero(beta) && _tan_snz(Z)
    @inbounds for q in 1:n
        acc = 0.0
        sa && (acc = muladd(a.s[i], X.v[ox + q], acc))
        sx && (acc = muladd(a.v[i], X.s[ox + q], acc))
        c && (acc = muladd(2.0, _jet_dot(_tan_ld(a.d, W * (i - 1), Val(W)),
            _tan_ld(X.d, W * (ox + q - 1), Val(W))), acc))
        Y.s[oy + q] = sz ? muladd(alpha, acc, beta * Z.s[oz + q]) : alpha * acc
    end
    return nothing
end

"""`Y[:, jy] = alpha X[:, jx] + beta Y[:, jy]`, with tangents. A zero `alpha` or
`beta` reads nothing of its column: scratch a failed pass left at NaN stays out
of what this writes, where `0 * NaN` would carry it into every later pass."""
function _tan_col_set!(Y::Union{TanMat{W},TanVec{W}}, jy::Int, alpha::Float64,
    X::Union{TanMat{W},TanVec{W}}, jx::Int, beta::Float64) where {W}
    n = size(X.v, 1)
    oy, ox = _tan_co(Y, jy), _tan_co(X, jx)
    az, bz = iszero(alpha), iszero(beta)
    on, son = _tan_nz(Y), _tan_snz(Y)
    fx, sx = !az && _tan_nz(X), !az && _tan_snz(X)
    @inbounds for q in 1:n
        Y.v[oy + q] = az ? (bz ? 0.0 : beta * Y.v[oy + q]) :
            bz ? alpha * X.v[ox + q] : muladd(alpha, X.v[ox + q], beta * Y.v[oy + q])
        if on
            o = W * (oy + q - 1)
            t = bz ? _tan_zeros(Val(W)) : _tan_times(beta, _tan_ld(Y.d, o, Val(W)))
            fx && (t = _tan_axpyo(t, alpha, X.d, W * (ox + q - 1)))
            _tan_st!(Y.d, o, t)
        end
        son && (Y.s[oy + q] = (bz ? 0.0 : beta * Y.s[oy + q]) + (sx ? alpha * X.s[ox + q] : 0.0))
    end
    return nothing
end

"""
`A += alpha x y'`, with tangents, from columns `x = X[:, jx]` and `y = Y[:,
jy]`; `alpha (x y' + y x')` where `both`. `sym` says the sum is symmetric: its
upper triangle is computed and mirrored.
"""
function _tan_col_ger!(A::TanMat{W}, alpha::Float64, X::TanMat{W}, jx::Int, Y::TanMat{W},
    jy::Int, sym::Bool, both::Bool) where {W}
    ox, oy = _tan_co(X, jx), _tan_co(Y, jy)
    A.jet && _tan_col_ger_s!(A, alpha, X, ox, Y, oy, sym, both)
    if !_tan_nz(A)
        _tan_col_ger_v!(A.v, alpha, X.v, ox, Y.v, oy, both)
    elseif _tan_nz(X) && _tan_nz(Y)
        _tan_col_ger_impl!(A, alpha, X, ox, Y, oy, sym, both, Val(true), Val(true))
    elseif _tan_nz(X)
        _tan_col_ger_impl!(A, alpha, X, ox, Y, oy, sym, both, Val(true), Val(false))
    elseif _tan_nz(Y)
        _tan_col_ger_impl!(A, alpha, X, ox, Y, oy, sym, both, Val(false), Val(true))
    else
        _tan_col_ger_v!(A.v, alpha, X.v, ox, Y.v, oy, both)
    end
    return A
end
function _tan_col_ger_v!(Av::Matrix{Float64}, alpha::Float64, Xv, ox::Int, Yv, oy::Int,
    both::Bool)
    @inbounds for j in axes(Av, 2), i in axes(Av, 1)
        t = Xv[ox + i] * Yv[oy + j]
        both && (t = muladd(Yv[oy + i], Xv[ox + j], t))
        Av[i, j] = muladd(alpha, t, Av[i, j])
    end
    return nothing
end
function _tan_col_ger_impl!(A::TanMat{W}, alpha::Float64, X::TanMat{W}, ox::Int, Y::TanMat{W},
    oy::Int, sym::Bool, both::Bool, ::Val{FX}, ::Val{FY}) where {W,FX,FY}
    r, c = size(A.v)
    Av, Xv, Yv, dA, dX, dY = A.v, X.v, Y.v, A.d, X.d, Y.d
    @inbounds for j in 1:c
        # `x` has an entry a row of `A` and `y` one a column. `x[j]` and
        # `y[i]` are the transposed term's, read only where `both`, whose sum
        # is square: on another shape they lie outside their columns.
        yj = alpha * Yv[oy + j]
        xj = both ? alpha * Xv[ox + j] : 0.0
        for i in 1:(sym ? j : r)
            xi = Xv[ox + i]
            yi = both ? Yv[oy + i] : 0.0
            o = W * ((i - 1) + r * (j - 1))
            t = _tan_ld(dA, o, Val(W))
            v = muladd(xi, yj, Av[i, j])
            FX && (t = _tan_axpyo(t, yj, dX, W * (ox + i - 1)))
            FY && (t = _tan_axpyo(t, alpha * xi, dY, W * (oy + j - 1)))
            if both
                v = muladd(yi, xj, v)
                FY && (t = _tan_axpyo(t, xj, dY, W * (oy + i - 1)))
                FX && (t = _tan_axpyo(t, alpha * yi, dX, W * (ox + j - 1)))
            end
            Av[i, j] = v
            _tan_st!(dA, o, t)
            if sym && i != j
                Av[j, i] = v
                _tan_st!(dA, W * ((j - 1) + r * (i - 1)), t)
            end
        end
    end
    return nothing
end
@noinline function _tan_col_ger_s!(A::TanMat{W}, alpha::Float64, X::TanMat{W}, ox::Int,
    Y::TanMat{W}, oy::Int, sym::Bool, both::Bool) where {W}
    _tan_snz(A) || return nothing
    sx, sy, c = _tan_snz(X), _tan_snz(Y), _tan_nz(X) && _tan_nz(Y)
    r, k = size(A.v)
    Xv, Yv, Xs, Ys, As, dX, dY = X.v, Y.v, X.s, Y.s, A.s, X.d, Y.d
    @inbounds for j in 1:k
        dyj = _tan_ld(dY, W * (oy + j - 1), Val(W))
        dxj = both ? _tan_ld(dX, W * (ox + j - 1), Val(W)) : dyj
        for i in 1:(sym ? j : r)
            acc = 0.0
            sx && (acc = muladd(Xs[ox + i], Yv[oy + j], acc))
            sy && (acc = muladd(Xv[ox + i], Ys[oy + j], acc))
            c && (acc = muladd(2.0, _jet_dot(_tan_ld(dX, W * (ox + i - 1), Val(W)), dyj), acc))
            if both
                sx && (acc = muladd(Xs[ox + j], Yv[oy + i], acc))
                sy && (acc = muladd(Xv[ox + j], Ys[oy + i], acc))
                c && (acc = muladd(2.0, _jet_dot(_tan_ld(dY, W * (oy + i - 1), Val(W)), dxj),
                    acc))
            end
            t = muladd(alpha, acc, As[i, j])
            As[i, j] = t
            sym && (As[j, i] = t)
        end
    end
    return nothing
end

# ---------------------------------------------------------------------------
# A row's steps

"""
One row's update with tangents (`CTSEMUpdateSteps`): what it was given, what its
steps computed (`is` is `1 / s` and `e` is `v / s`) and the posterior covariance
`P`. `w0`, `w` and `X` are the integrated deviations' columns' (`nh x m`, `n x
nh`), and `L` the errors' factor where they may covary.
"""
mutable struct TanSteps{W}
    h::TanMat{W}; k::TanMat{W}; delta::TanMat{W}
    d::TanVec{W}; r::TanVec{W}; s::TanVec{W}; v::TanVec{W}; is::TanVec{W}; e::TanVec{W}
    P::TanMat{W}
    correlated::Bool
    L::TanMat{W}
    w0::TanMat{W}; w::TanMat{W}; X::TanMat{W}
end
function TanSteps(n::Int, m::Int, nh::Int, W::Int)
    T, V = TanMat{W}, TanVec{W}
    return TanSteps{W}(T(n, m), T(n, m), T(n, m + 1), V(m), V(m), V(m), V(m), V(m), V(m),
        T(n, n), false, T(0, 0), T(nh, m), T(nh, m), T(n, nh))
end

"""
An update's scratch: the observed rows of the mean's loading as columns (`Lt`),
the steps' working columns and scalars, and what the reverse leaves
(`CTSEMUpdateBars`): the cotangents of the loadings `h`, the innovations `r`
and the error variances `d`, or `R` the errors' covariance's. `kx`, `hx`, `vx`,
`hhx`, `wbar`, `Xb` and `dX` are the integrated deviations'
(`_tan_hybrid_reverse_steps!`), `Lx` the mean's loading's cotangent, `ll` a log
likelihood nothing reads, and the last three an iterated step's reverse's.
"""
struct TanUpdScratch{W}
    Lt::TanMat{W}
    q::TanMat{W}; g::TanMat{W}; p::TanMat{W}; u::TanMat{W}; dbar::TanMat{W}
    z::TanVec{W}
    P::TanMat{W}
    h::TanMat{W}; r::TanVec{W}; d::TanVec{W}
    R::TanMat{W}; Lbar::TanMat{W}; Wc::TanMat{W}
    kx::TanMat{W}; hx::TanMat{W}; vx::TanVec{W}; hhx::TanVec{W}
    wbar::TanMat{W}; Sw::TanMat{W}; Xb::TanMat{W}; dX::TanMat{W}
    Lx::TanMat{W}
    ll::Vector{Float64}
    keep::TanVec{W}; dx::TanVec{W}; Pown::TanMat{W}
end
function TanUpdScratch(n::Int, m::Int, nh::Int, W::Int)
    T, V = TanMat{W}, TanVec{W}
    return TanUpdScratch{W}(T(n, m), T(n, 1), T(n, 1), T(n, 1), T(n, 1), T(n, 1), V(6),
        T(n, n), T(n, m), V(m), V(m), T(m, m), T(m, m), T(m, m), T(n, m), T(n, m), V(m),
        V(m), T(nh, m), T(nh, 1), T(n, nh), T(n, nh), T(n, m), zeros(2 + W),
        V(n), V(n), T(n, n))
end

"""`C[:, i] = A[o[i], :]`, with tangents: a loading's observed rows as columns."""
function _tan_rows_gather!(C::TanMat{W}, A::TanMat{W}, o::AbstractVector{Int}) where {W}
    n = size(A.v, 2)
    _tan_live!(C, _tan_nz(A), _tan_snz(A))
    on, son = _tan_nz(A), _tan_snz(A)
    @inbounds for i in eachindex(o), a in 1:n
        C.v[a, i] = A.v[o[i], a]
        on && _tan_put!(C, a, i, _tan_col(A, o[i], a))
        son && (C.s[a, i] = A.s[o[i], a])
    end
    return C
end

"""`A[o[i], :] += alpha C[:, i]`, with tangents (a vector's, `a[o[i]] += alpha
c[i]`)."""
function _tan_rows_scatter!(A::TanMat{W}, alpha::Float64, C::TanMat{W},
    o::AbstractVector{Int}) where {W}
    n = size(A.v, 2)
    _tan_join!(A, C)
    on, son = _tan_nz(C), _tan_snz(C)
    @inbounds for i in eachindex(o), a in 1:n
        A.v[o[i], a] = muladd(alpha, C.v[a, i], A.v[o[i], a])
        on && _tan_put!(A, o[i], a, _tan_axpby(1.0, _tan_col(A, o[i], a), alpha,
            _tan_col(C, a, i)))
        son && (A.s[o[i], a] = muladd(alpha, C.s[a, i], A.s[o[i], a]))
    end
    return A
end
_tan_rows_scatter!(a::TanVec, alpha::Float64, c::TanVec, o::AbstractVector{Int}) =
    _tan_scatter!(a, alpha, c, o)

"""
Load a row (`_load_steps!`): the loadings `H[o, :]`, the innovations `y - mu -
Lt' x` (`Lt` the mean's loading, gathered; `mu` by manifest, or by observed
row where `byrow`), the error variances or, where the errors may covary, their
covariance's factor and the whitened row; and the prior covariance. `ll` takes
the whitening's share. `false` where the errors' covariance does not factor.
"""
function _tan_load_steps!(st::TanSteps{W}, H::TanMat{W}, Lt::TanMat{W}, mu::TanVec{W},
    byrow::Bool, x::TanVec{W}, P::TanMat{W}, R::TanMat{W},
    y::AbstractVector{Float64}, o::AbstractVector{Int}, independent::Bool,
    ll::Vector{Float64}) where {W}
    m, n = length(o), length(x.v)
    _tan_rows_gather!(st.h, H, o)
    r, d = st.r, st.d
    st.correlated = !independent && m > 1
    # The whitening mixes the rows, with the factor's own tangents.
    live, lives = st.correlated ? _tan_liveness(Lt, mu, x, R) : _tan_liveness(Lt, mu, x)
    _tan_live!(r, live, lives)
    fl, fx = _tan_nz(Lt), _tan_nz(x)
    @inbounds for i in 1:m
        k = byrow ? i : o[i]
        ol = n * (i - 1)
        acc = mu.v[k]
        t = _tan_col(mu, k)
        for a in 1:n
            acc = muladd(Lt.v[a, i], x.v[a], acc)
            fl && (t = _tan_axpyo(t, x.v[a], Lt.d, W * (ol + a - 1)))
            fx && (t = _tan_axpyo(t, Lt.v[a, i], x.d, W * (a - 1)))
        end
        r.v[i] = y[o[i]] - acc
        live && _tan_put!(r, i, _tan_times(-1.0, t))
    end
    lives && _tan_innovation_s!(r, Lt, mu, byrow, x, o)
    _tan_copy!(st.P, P)
    if st.correlated
        return r.jet ? _tan_whiten!(st, R, o, n, ll, Val(true)) :
            _tan_whiten!(st, R, o, n, ll, Val(false))
    end
    son = _tan_snz(R)
    _tan_live!(d, _tan_nz(R), son)
    @inbounds for i in 1:m
        d.v[i] = R.v[o[i], o[i]] + _CTSEM_RIDGE
        _tan_nz(R) && _tan_put!(d, i, _tan_col(R, o[i], o[i]))
        son && (d.s[i] = R.s[o[i], o[i]])
    end
    return true
end
@noinline function _tan_innovation_s!(r::TanVec{W}, Lt::TanMat{W}, mu::TanVec{W}, byrow::Bool,
    x::TanVec{W}, o::AbstractVector{Int}) where {W}
    sl, sx, c = _tan_snz(Lt), _tan_snz(x), _tan_nz(Lt) && _tan_nz(x)
    n = length(x.v)
    @inbounds for i in eachindex(o)
        acc = _tan_snz(mu) ? mu.s[byrow ? i : o[i]] : 0.0
        t = _tan_zeros(Val(W))
        ol = n * (i - 1)
        for a in 1:n
            sl && (acc = muladd(Lt.s[a, i], x.v[a], acc))
            sx && (acc = muladd(Lt.v[a, i], x.s[a], acc))
            c && (t = _tan_lanes(t, Lt.d, W * (ol + a - 1), x.d, W * (a - 1)))
        end
        r.s[i] = -muladd(2.0, _jet_tree(t), acc)
    end
    return nothing
end

"""`_whiten!` at the tangents' numbers; unit variances into `st.d`."""
function _tan_whiten!(st::TanSteps{W}, R::TanMat{W}, o::AbstractVector{Int}, n::Int,
    ll::Vector{Float64}, J::Val) where {W}
    m = length(o)
    size(st.L.v, 1) >= m || (st.L = TanMat{W}(length(st.d.v), length(st.d.v)))
    on, son = _tan_liveness(R)
    _tan_live!(st.L, on, son)
    _tan_join!(st.h, st.L)
    ok, lw = _whiten!(_tan_nums(st.L, J), _tan_nums(st.h, J), _tan_nums(st.r, J),
        _tan_nums(R, J), o, n)
    ok || return false
    _tan_add_num!(ll, lw)
    _tan_live!(st.d, false, false)
    @inbounds for i in 1:m
        st.d.v[i] = 1.0
    end
    return true
end

"""Add a number to `ll`: a value, `W` tangents and a jet's second part."""
@inline function _tan_add_num!(ll::Vector{Float64}, a::ForwardDiff.Dual{T,Float64,W}) where {T,W}
    @inbounds ll[1] += ForwardDiff.value(a)
    _tan_st!(ll, 1, _tan_axpby(1.0, ForwardDiff.partials(a).values, 1.0, _tan_ld(ll, 1, Val(W))))
    return nothing
end
@inline function _tan_add_num!(ll::Vector{Float64}, a::CTSEMTraceJet{W}) where {W}
    @inbounds ll[1] += a.v
    _tan_st!(ll, 1, _tan_axpby(1.0, a.d, 1.0, _tan_ld(ll, 1, Val(W))))
    @inbounds ll[2 + W] += a.s
    return nothing
end

"""
The loaded row's `m` steps (`_sequential_update!`), the log likelihood without
its `m log(2 pi) / 2` into `ll`. `false` where an innovation variance is not
positive.
"""
function _tan_sequential_update!(st::TanSteps{W}, c::TanUpdScratch{W}, m::Int,
    ll::Vector{Float64}) where {W}
    h, k, P, delta, q, g, z = st.h, st.k, st.P, st.delta, c.q, c.g, c.z
    jet = P.jet
    # Whether the covariances have tangents, and the means.
    cov, covs = _tan_liveness(P, h, st.d)
    mean, means = _tan_liveness(P, h, st.d, st.r)
    _tan_live!(cov, covs, k, P, q, g, st.s, st.is)
    _tan_live!(mean, means, st.v, st.e, z, delta)
    _tan_col_set!(delta, 1, 0.0, q, 1, 0.0)
    for i in 1:m
        _tan_col_mul!(q, 1, P, h, i)            # q = P h
        _tan_col_dot!(z, 1, h, i, q, 1)
        _tan_col_dot!(z, 2, h, i, delta, i)
        (jet ? _tan_step_scalars!(ll, st, z, i, Val(true)) :
            _tan_step_scalars!(ll, st, z, i, Val(false))) || return false
        _tan_col_axpy!(k, i, 1.0, st.is, i, q, 1, 0.0)          # k = q / s
        _tan_col_axpy!(delta, i + 1, 1.0, st.v, i, k, i, 1.0, delta, i)
        _tan_col_ger!(P, -1.0, k, i, q, 1, true, false)         # P -= k q'
        if st.s.v[i] > _CTSEM_STEP_REFINE * st.d.v[i]
            _tan_col_mul!(g, 1, P, h, i)
            _tan_col_axpy!(g, 1, -1.0, st.d, i, k, i, 1.0)      # P h - d k
            _tan_col_ger!(P, -0.5, g, 1, k, i, true, true)
        end
    end
    return true
end

"""An indicator's scalars: `s = h q + d`, `v = r - h delta`, `1 / s`, `v / s`
and its log likelihood, from `z = (h q, h delta)`."""
@inline function _tan_step_scalars!(ll::Vector{Float64}, st::TanSteps, z::TanVec, i::Int, J::Val)
    s = _tan_num(z, 1, J) + _tan_num(st.d, i, J)
    ForwardDiff.value(s) > 0.0 || return false
    v = _tan_num(st.r, i, J) - _tan_num(z, 2, J)
    is = inv(s)
    e = v * is
    _tan_num!(st.s, i, s)
    _tan_num!(st.v, i, v)
    _tan_num!(st.is, i, is)
    _tan_num!(st.e, i, e)
    _tan_add_num!(ll, (log(s) + v * e) * -0.5)
    return true
end

"""
The steps' reverse (`_sequential_reverse!`): `xbar`, the posterior mean's
cotangent, is left as it is, `Pbar` leaves as the prior covariance's, and the
loadings', innovations' and error variances' are left in `c.h`, `c.r` and
`c.d`. `extra` where the integrated deviations add theirs
(`_tan_hybrid_reverse_steps!`).
"""
function _tan_sequential_reverse!(c::TanUpdScratch{W}, st::TanSteps{W}, xbar::TanVec{W},
    Pbar::TanMat{W}, m::Int, llbar::Float64, extra::Bool) where {W}
    h, k, delta, is = st.h, st.k, st.delta, st.is
    P, p, g, u, dbar, z, hbar = c.P, c.p, c.g, c.u, c.dbar, c.z, c.h
    jet = P.jet
    on, son = extra ? _tan_liveness(st.v, xbar, Pbar, c.kx, c.hx, c.vx, c.hhx) :
        _tan_liveness(st.v, xbar, Pbar)
    _tan_sym!(Pbar, Pbar)
    _tan_copy!(P, st.P)
    _tan_live!(on, son, Pbar, p, g, u, dbar, hbar, z, c.r, c.d)
    _tan_live!(c.q, _tan_nz(k), _tan_snz(k))
    _tan_col_set!(dbar, 1, 1.0, xbar, 1, 0.0)
    for i in m:-1:1
        _tan_col_mul!(p, 1, Pbar, k, i)                         # p = Pbar k
        _tan_col_dot!(z, 1, k, i, p, 1)
        _tan_col_dot!(z, 2, k, i, dbar, 1)
        extra && _tan_col_dot!(z, 3, k, i, c.kx, i)
        jet ? _tan_reverse_scalars!(c, st, i, llbar, extra, Val(true)) :
            _tan_reverse_scalars!(c, st, i, llbar, extra, Val(false))
        # g = kb / s - 2 p, kb = v dbar + kx.
        _tan_col_axpy!(g, 1, 1.0, st.e, i, dbar, 1, -2.0, p, 1)
        extra && _tan_col_axpy!(g, 1, 1.0, is, i, c.kx, i, 1.0)
        # h's: P g + (2 hh s - k'kb) k - vbar delta-.
        _tan_col_mul!(hbar, i, P, g, 1)
        _tan_col_axpy!(hbar, i, 1.0, z, 4, k, i, 1.0)
        _tan_col_axpy!(hbar, i, -1.0, c.r, i, delta, i, 1.0)
        extra && _tan_col_set!(hbar, i, 1.0, c.hx, i, 1.0)
        # The covariance before the step, for the one before it.
        if i > 1
            _tan_col_axpy!(c.q, 1, 1.0, st.s, i, k, i, 0.0)
            _tan_col_ger!(P, 1.0, k, i, c.q, 1, true, false)
        end
        # Pbar + g h + h' g': A' Pbar A and the rest, g their half.
        if st.s.v[i] > _CTSEM_STEP_REFINE * st.d.v[i]
            _tan_col_axpy!(u, 1, 0.5, z, 1, h, i, -1.0, p, 1)   # c h / 2 - p
            _tan_col_ger!(Pbar, 1.0, u, 1, h, i, true, true)
            _tan_col_mul!(u, 1, Pbar, k, i)
            # kb / 2s afresh: g + p cancels where p is the larger.
            _tan_col_axpy!(g, 1, 0.5, st.e, i, dbar, 1, -0.5, u, 1)
            extra && _tan_col_axpy!(g, 1, 0.5, is, i, c.kx, i, 1.0)
            _tan_col_axpy!(g, 1, 0.5, z, 5, p, 1, 1.0)
            _tan_col_axpy!(g, 1, 0.5, z, 6, h, i, 1.0)
        else
            _tan_col_axpy!(g, 1, 0.5, c.d, i, h, i, 0.5)
        end
        _tan_col_ger!(Pbar, 1.0, g, 1, h, i, true, true)
        _tan_col_axpy!(dbar, 1, -1.0, c.r, i, h, i, 1.0)
    end
    return nothing
end

"""
A step back's scalars, from `c.z = (k'p, k'dbar, k'kx)`: `vbar` and `dbar` into
`c.r` and `c.d`, and the coefficients of the gain in `hbar` (`c.z[4]`) and of
`p` and `h` in the refined step (`c.z[5]`, `c.z[6]`).
"""
@inline function _tan_reverse_scalars!(c::TanUpdScratch, st::TanSteps, i::Int, llbar::Float64,
    extra::Bool, J::Val)
    z = c.z
    e, is, s = _tan_num(st.e, i, J), _tan_num(st.is, i, J), _tan_num(st.s, i, J)
    kp, kd = _tan_num(z, 1, J), _tan_num(z, 2, J)
    vbar = kd - e * llbar
    hh = (e * e - is) * (llbar / 2)
    kkb = _tan_num(st.v, i, J) * kd
    if extra
        vbar += _tan_num(c.vx, i, J)
        hh += _tan_num(c.hhx, i, J)
        kkb += _tan_num(z, 3, J)
    end
    kis = kkb * is
    _tan_num!(c.r, i, vbar)
    _tan_num!(c.d, i, kp - kis + hh)
    _tan_num!(z, 4, (hh * s) * 2.0 - kkb)
    if st.s.v[i] > _CTSEM_STEP_REFINE * st.d.v[i]
        t = _tan_num(st.d, i, J) * is
        _tan_num!(z, 5, t)
        _tan_num!(z, 6, hh - kis - t * kp)
    end
    return nothing
end

"""
The whitening's reverse (`_unwhiten!`) at the tangents' numbers: `c.h`, `c.r`
and `c.wbar` as before it, and the errors' covariance's cotangent in `c.R`.
"""
function _tan_unwhiten!(c::TanUpdScratch{W}, st::TanSteps{W}, n::Int, m::Int, q::Int,
    llbar::Float64, J::Val) where {W}
    on, son = _tan_liveness(c.r, c.h, st.L)
    _tan_live!(on, son, c.R, c.Lbar, c.Wc, c.h, c.r)
    q == 0 || _tan_join!(c.wbar, c.R)
    f(X) = _tan_nums(X, J)
    _unwhiten!(f(c.R), f(c.h), f(c.r), f(c.wbar), f(c.Lbar), f(c.Wc), f(st.L), f(st.h),
        f(st.r), f(st.w0), n, m, q, llbar)
    return nothing
end
