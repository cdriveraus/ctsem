# The deviations the subject filter integrates (`CTSEMHybrid`,
# `hybrid_filter.jl`) with their tangents by hand: the columns `X`, the
# information `S` and score `s` they gather through each update, the closing
# term `1/2 b' M^-1 b - w/2 logdet M` (`M = I + G' S G`, `b = G' s`), and the
# reverse of each -- the operations of `_hybrid_update!`, `_hybrid_predict!`,
# `_reverse_hybrid_marginal!`, `_hybrid_reverse_update!` and
# `_hybrid_reverse_predict!`, each paired with its tangent.
#
# Every hybrid item has a column here, where the filter gives a subject columns
# only for the manifest intercepts it observes: an unobserved item's column
# starts at zero and stays there, its rows of `S` and `s` are zero, so it adds
# exact zeros to `M` and `b`, and `log 1` to the logdet -- the same numbers,
# at sizes fixed by the model. The factor `G` (`nh x nh`, an own variance's
# diagonal or a block's rows) is the parameter layer's, global, and so is the
# cotangent it gathers (`TanAcc.Gbar`), which `tangent_hessian.jl` pushes back.

"""`v = A[:, c]`, with tangents."""
function _tan_getcol!(v::TanVec{W}, A::TanMat{W}, c::Int) where {W}
    n = length(v.v)
    on = _tan_nz(A)
    son = _tan_snz(A)
    _tan_jet_check(v, son)
    @inbounds for r in 1:n
        v.v[r] = A.v[r, c]
        on && _tan_put!(v, r, _tan_col(A, r, c))
        son && (v.s[r] = A.s[r, c])
    end
    on ? (v.nz[] = true) : _tan_setnz!(v, false)
    son ? (v.snz[] = true) : _tan_setsnz!(v, false)
    return v
end

"""`A[:, c] += alpha v`, with tangents."""
function _tan_addcol!(A::TanMat{W}, c::Int, alpha::Float64, v::TanVec{W}) where {W}
    n = length(v.v)
    on = _tan_nz(v)
    son = _tan_snz(v)
    _tan_jet_check(A, son)
    @inbounds for r in 1:n
        A.v[r, c] = muladd(alpha, v.v[r], A.v[r, c])
        on && _tan_put!(A, r, c, _tan_axpby(1.0, _tan_col(A, r, c), alpha, _tan_col(v, r)))
        son && (A.s[r, c] = muladd(alpha, v.s[r], A.s[r, c]))
    end
    on && (A.nz[] = true)
    son && (A.snz[] = true)
    return A
end

"""
A subject's hybrid state and its closing's scratch: the columns `X` and the
cotangent `Xbar` they carry back; `S`, `s`; and `Sbar`, `sbar`, `Gbar`, the
closing term's cotangents, which the reverse walk reads at every row. A fold
(`_tan_fold_start!`) keeps its factor in the latents' rows in `C` and takes
its cotangent in `Cbar`, both `n x nh`: in `Xc` and `Tc`, the closing's
`nh x nh` scratch, a model with more latents than folded initial means read
past them, and the Julia session died fitting one (two processes, ordinal
items, one initial mean varying).
"""
struct TanHybState{W}
    X::TanMat{W}; Xt::TanMat{W}; Xbar::TanMat{W}
    S::TanMat{W}; s::TanVec{W}
    GS::TanMat{W}; M::TanMat{W}; UiM::TanMat{W}; Minv::TanMat{W}; Mbar::TanMat{W}
    GM::TanMat{W}; Xc::TanMat{W}; Tc::TanMat{W}; F::Matrix{Float64}
    b::TanVec{W}; beta::TanVec{W}
    Sbar::TanMat{W}; sbar::TanVec{W}; Gbar::TanMat{W}
    col::TanVec{W}; inc::TanVec{W}; sv::TanVec{W}
    C::TanMat{W}; Cbar::TanMat{W}
end
function TanHybState(n::Int, nh::Int, W::Int)
    T, V = TanMat{W}, TanVec{W}
    return TanHybState{W}(T(n, nh), T(n, nh), T(n, nh), T(nh, nh), V(nh),
        (T(nh, nh) for _ in 1:8)..., zeros(nh, nh), V(nh), V(nh), T(nh, nh), V(nh),
        T(nh, nh), V(n), V(n), V(n), T(n, nh), T(n, nh))
end

"""
A subject's start: every column zero, an initial mean's (`kind` 2) the unit
vector at its latent; `S` and `s` zero.
"""
function _tan_hybrid_start!(hs::TanHybState{W}, h::CTSEMHybrid) where {W}
    _tan_zero!(hs.X)
    _tan_zero!(hs.S)
    _tan_zero!(hs.s)
    @inbounds for k in eachindex(h.kind)
        h.kind[k] == 2 && (hs.X.v[h.target[k], k] = 1.0)
    end
    return hs
end

"""
An update's share, after its steps (`_hybrid_update!`): each column's innovation
at the row's start, `w0 = X' Lt + E` (`Lt` the observed rows of LAMBDA as
columns, `E` a manifest intercept's own item), whitened as the loadings are; at
each step `w = w0 + dX' h`, `dX -= k w'`, `S += w w' / s` and `s += w v / s`; and
`X += dX`.
"""
function _tan_hybrid_update!(hs::TanHybState{W}, st::TanSteps{W}, c::TanUpdScratch{W},
    h::CTSEMHybrid, o::AbstractVector{Int}) where {W}
    nh = size(hs.X.v, 2)
    w0, w, dX, Sw = st.w0, st.w, st.X, c.Sw
    on, son = st.correlated ? _tan_liveness(hs.X, c.Lt, st.h, st.k, st.L) :
        _tan_liveness(hs.X, c.Lt, st.h, st.k)
    _tan_zero!(dX)
    _tan_live!(on, son, w0, w, dX, Sw)
    _tan_join!(hs.S, w)
    _tan_join!(hs.s, w)
    _tan_join!(hs.s, st.v)
    for i in eachindex(o)
        _tan_col_mul!(w0, i, hs.X, c.Lt, i)
        @inbounds for k in eachindex(h.kind)
            h.kind[k] == 1 && h.target[k] == o[i] && (w0.v[k, i] += 1.0)
        end
        if st.correlated
            dX.jet ? _whiten_column!(_tan_nums(w0, Val(true)), _tan_nums(st.L, Val(true)), i, nh) :
                _whiten_column!(_tan_nums(w0, Val(false)), _tan_nums(st.L, Val(false)), i, nh)
        end
        _tan_col_mul!(w, i, dX, st.h, i)
        _tan_col_set!(w, i, 1.0, w0, i, 1.0)
        _tan_col_ger!(dX, -1.0, st.k, i, w, i, false, false)
        _tan_col_axpy!(Sw, 1, 1.0, st.is, i, w, i, 0.0)
        _tan_col_ger!(hs.S, 1.0, Sw, 1, w, i, true, false)
        _tan_col_axpy!(hs.s, 1, 1.0, st.v, i, Sw, 1, 1.0)
    end
    _tan_comb!(hs.X, ((1.0, dX),), true)
    return hs
end

"""
A prediction's share (`_hybrid_predict!`): `X = A X`, and a continuous
intercept's column (`kind` 3) gains `J^-1 (A - I) e_l` (`Xinc`, recorded), by
the drift's factors (`FJ`) as the intercept is, or `Phi e_l` where the
interval's intercept was taken as a series (`Phi` not `nothing`).
"""
function _tan_hybrid_predict!(hs::TanHybState{W}, Xh::TanMat{W}, Xinc::TanMat{W},
    h::CTSEMHybrid, A::TanMat{W}, JAx::TanMat{W}, FJ::Matrix{Float64},
    pivJ::Vector{Int}, Phi::Union{Nothing,TanMat{W}}) where {W}
    _tan_copy!(Xh, hs.X)
    _tan_mul!(hs.X, A, Xh)
    _tan_zero!(Xinc)
    @inbounds for k in eachindex(h.kind)
        h.kind[k] == 3 || continue
        l = h.target[k]
        inc = hs.inc
        if Phi === nothing
            _tan_getcol!(inc, A, l)
            inc.v[l] -= 1.0
            _tan_solve!(inc, FJ, pivJ, JAx)
        else
            _tan_getcol!(inc, Phi, l)
        end
        _tan_addcol!(Xinc, k, 1.0, inc)
        _tan_addcol!(hs.X, k, 1.0, inc)
    end
    return hs
end

"""
`_tan_hybrid_predict!` where the model has states outside its leading block of
genuine dynamics (`TanModel.aug`, `_hybrid_predict!`'s `naff`): a continuous
intercept's increment `Ja^-1 (Aa - I) e_l` over the block `na` by its factors
(`FJa`; `Aa` the exponential's block), or `Phia e_l` where the interval's
intercept was a series, zero beyond the block. `ia` is scratch of the block's
length.
"""
function _tan_hybrid_predict_aug!(hs::TanHybState{W}, Xh::TanMat{W}, Xinc::TanMat{W},
    h::CTSEMHybrid, A::TanMat{W}, Aa::TanMat{W}, JAa::TanMat{W}, FJa::Matrix{Float64},
    pivJa::Vector{Int}, Phia::Union{Nothing,TanMat{W}}, na::Int, ia::TanVec{W}) where {W}
    _tan_copy!(Xh, hs.X)
    _tan_mul!(hs.X, A, Xh)
    _tan_zero!(Xinc)
    @inbounds for k in eachindex(h.kind)
        h.kind[k] == 3 || continue
        l = h.target[k]
        l <= na || throw(ArgumentError(
            "a continuous intercept's deviation on latent $(l) lies outside the affine block of $(na)"))
        if Phia === nothing
            _tan_getcol!(ia, Aa, l)
            ia.v[l] -= 1.0
            _tan_solve!(ia, FJa, pivJa, JAa)
        else
            _tan_getcol!(ia, Phia, l)
        end
        inc = _tan_zero!(hs.inc)
        _tan_scatter!(inc, 1.0, ia, 1:na)
        _tan_addcol!(Xinc, k, 1.0, inc)
        _tan_addcol!(hs.X, k, 1.0, inc)
    end
    return hs
end

"""
The closing term and its reverse (`_hybrid_marginal!`,
`_reverse_hybrid_marginal!`): adds `1/2 b' beta - w/2 logdet M` and its
tangents to `ll`, or with deviations held at `dfix` (`_HYBRID_FIXED`, its
tangents zero) `d' b - 1/2 d' (M - I) d`; and leaves `Sbar`, `sbar` for the
walk and `Gbar` for the layer. `false` where `M` does not factor.
"""
function _tan_hybrid_closing!(hs::TanHybState{W}, G::TanMat{W}, w::Float64,
    ll::Vector{Float64}, dfix::Union{Nothing,TanVec{W}}=nothing) where {W}
    nh = size(G.v, 1)
    M, b, beta = hs.M, hs.b, hs.beta
    _tan_mulTN!(hs.GS, G, hs.S)
    _tan_mul!(M, hs.GS, G)
    _tan_diag!(M, 1.0)
    _tan_sym!(hs.Xc, M)
    _tan_copy!(M, hs.Xc)
    _tan_mulTvec!(b, G, hs.s)
    _tan_cholinv!(hs.UiM, M, hs.Xc, hs.Tc, hs.F) || return false
    UiM = hs.UiM
    _tan_mulNT!(hs.Minv, UiM, UiM, true, false, Val(:full), Val(true))
    _tan_mulvec!(beta, hs.Minv, b)
    dfix === nothing || return _tan_hybrid_fixed!(hs, G, ll, dfix)
    # ll += 1/2 b' beta - w/2 logdet M, logdet M = -2 sum log UiM_ii.
    quad = 0.0
    ld = 0.0
    @inbounds for a in 1:nh
        quad += b.v[a] * beta.v[a]
        ld -= 2 * log(UiM.v[a, a])
    end
    ll[1] += quad / 2 - w * ld / 2
    @inbounds for t in 1:W
        dq = 0.0
        dld = 0.0
        for a in 1:nh
            dq += b.d[t, a] * beta.v[a] + b.v[a] * beta.d[t, a]
            dld -= 2 * UiM.d[t, a, a] / UiM.v[a, a]
        end
        ll[1 + t] += dq / 2 - w * dld / 2
    end
    # A jet's: s(b' beta) and s(log UiM_aa), as the update's.
    if b.jet
        sq = 0.0
        sl = 0.0
        @inbounds for a in 1:nh
            _tan_snz(b) && (sq += b.s[a] * beta.v[a])
            _tan_snz(beta) && (sq += b.v[a] * beta.s[a])
            (_tan_nz(b) && _tan_nz(beta)) &&
                (sq += 2 * _tan_dot(b.d, W * (a - 1), beta.d, W * (a - 1), Val(W)))
            u = UiM.v[a, a]
            _tan_snz(UiM) && (sl += UiM.s[a, a] / u)
            if _tan_nz(UiM)
                o = _tan_off(UiM.d, Val(W), a, a)
                sl -= _tan_dot(UiM.d, o, UiM.d, o, Val(W)) / (u * u)
            end
        end
        ll[2 + W] += sq / 2 + w * sl
    end
    # Mbar = -(w M^-1 + beta beta')/2; Sbar = G Mbar G', sbar = G beta,
    # Gbar = 2 S G Mbar + s beta'.
    _tan_comb!(hs.Mbar, ((-w / 2, hs.Minv),))
    _tan_ger!(hs.Mbar, -0.5, beta, beta)
    _tan_mul!(hs.GM, G, hs.Mbar)
    _tan_mulNT!(hs.Sbar, hs.GM, G)
    _tan_mulvec!(hs.sbar, G, beta)
    _tan_mul!(hs.Gbar, hs.S, hs.GM, 2.0, false)
    _tan_ger!(hs.Gbar, true, hs.s, beta)
    _tan_zero!(hs.Xbar)
    return true
end

"""
The closing term at fixed deviations `d` (`_tan_hybrid_closing!`): adds
`d' b - 1/2 d' (M - I) d` and its tangents to `ll`, `d`'s own among them where
it has any (a direction in joint coordinates); `Mbar = -d d' / 2` and
`bbar = d`, so `Sbar = G Mbar G'`, `sbar = G d`, `Gbar = 2 S G Mbar + s d'`.
"""
function _tan_hybrid_fixed!(hs::TanHybState{W}, G::TanMat{W}, ll::Vector{Float64},
    d::TanVec{W}) where {W}
    nh = size(G.v, 1)
    M, b = hs.M, hs.b
    val = 0.0
    @inbounds for a in 1:nh
        val += d.v[a] * b.v[a]
        for c in 1:nh
            val -= d.v[a] * (M.v[a, c] - (a == c ? 1.0 : 0.0)) * d.v[c] / 2
        end
    end
    ll[1] += val
    @inbounds for t in 1:W
        dv = 0.0
        for a in 1:nh
            dv += d.v[a] * b.d[t, a]
            for c in 1:nh
                dv -= d.v[a] * M.d[t, a, c] * d.v[c] / 2
            end
        end
        if _tan_nz(d)
            for a in 1:nh
                r = b.v[a]
                for c in 1:nh
                    r -= (M.v[a, c] - (a == c ? 1.0 : 0.0)) * d.v[c]
                end
                dv += d.d[t, a] * r
            end
        end
        ll[1 + t] += dv
    end
    b.jet && (ll[2 + W] += _tan_hybrid_fixed_s(M, b, d, nh))
    _tan_ger!(hs.Mbar, -0.5, d, d, false)
    _tan_mul!(hs.GM, G, hs.Mbar)
    _tan_mulNT!(hs.Sbar, hs.GM, G)
    _tan_mulvec!(hs.sbar, G, d)
    _tan_mul!(hs.Gbar, hs.S, hs.GM, 2.0, false)
    _tan_ger!(hs.Gbar, true, hs.s, d)
    _tan_zero!(hs.Xbar)
    return true
end

"""
`_tan_hybrid_fixed!`'s value `d' b - 1/2 d' (M - I) d`, its second parts: each
product's, `s(xy) = s(x) y + x s(y) + 2 sum_w dx_w dy_w`, through the bilinear
and the quadratic forms.
"""
function _tan_hybrid_fixed_s(M::TanMat{W}, b::TanVec{W}, d::TanVec{W}, nh::Int) where {W}
    V = Val(W)
    sd, sb, sm = _tan_snz(d), _tan_snz(b), _tan_snz(M)
    dd, db, dm = _tan_nz(d), _tan_nz(b), _tan_nz(M)
    val = 0.0
    @inbounds for a in 1:nh
        sd && (val += d.s[a] * b.v[a])
        sb && (val += d.v[a] * b.s[a])
        (dd && db) && (val += 2 * _tan_dot(d.d, W * (a - 1), b.d, W * (a - 1), V))
        for c in 1:nh
            n = M.v[a, c] - (a == c ? 1.0 : 0.0)
            # s(d_a N_ac d_c): every pair of factors' cross term, and each
            # factor's own second part.
            q = 0.0
            sd && (q += d.s[a] * n * d.v[c] + d.v[a] * n * d.s[c])
            sm && (q += d.v[a] * M.s[a, c] * d.v[c])
            if dd
                q += 2 * n * _tan_dot(d.d, W * (a - 1), d.d, W * (c - 1), V)
                if dm
                    om = _tan_off(M.d, V, a, c)
                    q += 2 * d.v[c] * _tan_dot(d.d, W * (a - 1), M.d, om, V)
                    q += 2 * d.v[a] * _tan_dot(M.d, om, d.d, W * (c - 1), V)
                end
            end
            val -= q / 2
        end
    end
    return val
end

"""
An update's reverse share, its steps from last to first, before the base
reverse's (`_hybrid_reverse_steps!`): each step's `wbar = -Xbar'k + 2 Sbar w / s +
sbar v / s` and `Xbar += h wbar'`, and what the base adds to its own at that step,
`c.kx = -Xbar w`, `c.hx = dX wbar`, `c.vx = sbar'w / s` and `c.hhx = -(w'Sbar w +
sbar'w v) / s^2`.
"""
function _tan_hybrid_reverse_steps!(hs::TanHybState{W}, c::TanUpdScratch{W}, st::TanSteps{W},
    m::Int) where {W}
    h, k, w, z = st.h, st.k, st.w, c.z
    dX, wbar, Sw, Xb = c.dX, c.wbar, c.Sw, hs.Xbar
    on, son = _tan_liveness(Xb, hs.Sbar, hs.sbar, w, st.v, k, h)
    _tan_copy!(dX, st.X)
    _tan_copy!(c.Xb, Xb)
    Xb = c.Xb
    _tan_live!(on, son, Xb, dX, wbar, Sw, z, c.kx, c.hx, c.vx, c.hhx)
    for i in m:-1:1
        _tan_col_mul!(Sw, 1, hs.Sbar, w, i)
        _tan_col_dot!(z, 1, w, i, Sw, 1)
        _tan_col_dot!(z, 2, hs.sbar, 1, w, i)
        z.jet ? _tan_hybrid_scalars!(c, st, i, Val(true)) :
            _tan_hybrid_scalars!(c, st, i, Val(false))
        _tan_col_mul!(wbar, i, Xb, k, i)
        _tan_col_axpy!(wbar, i, 2.0, st.is, i, Sw, 1, -1.0)
        _tan_col_axpy!(wbar, i, 1.0, st.e, i, hs.sbar, 1, 1.0)
        _tan_col_comb!(c.kx, i, -1.0, Xb, w, i, false)
        # The columns' move before the step.
        _tan_col_ger!(dX, 1.0, k, i, w, i, false, false)
        _tan_col_comb!(c.hx, i, 1.0, dX, wbar, i, false)
        _tan_col_ger!(Xb, 1.0, h, i, wbar, i, false, false)
    end
    return hs
end
@inline function _tan_hybrid_scalars!(c::TanUpdScratch, st::TanSteps, i::Int, J::Val)
    is, sw = _tan_num(st.is, i, J), _tan_num(c.z, 2, J)
    _tan_num!(c.vx, i, sw * is)
    _tan_num!(c.hhx, i, -((_tan_num(c.z, 1, J) * is + sw * _tan_num(st.e, i, J)) * is))
    return nothing
end

"""`Y[:, jy] = alpha A X[:, jx]`, onto what is there where `add`: `A`'s columns
one by one."""
function _tan_col_comb!(Y::TanMat{W}, jy::Int, alpha::Float64, A::TanMat{W}, X::TanMat{W},
    jx::Int, add::Bool) where {W}
    k = size(A.v, 2)
    for q in 1:k
        _tan_col_axpy!(Y, jy, alpha, X, (jx - 1) * k + q, A, q, q == 1 && !add ? 0.0 : 1.0)
    end
    return Y
end

"""
The end of an update's reverse share (`_hybrid_reverse_loading!`), `w0 = X' Lt +
E`: `Xbar += Lt wbar'`, and LAMBDA's `Xh wbar` onto `c.Lx`.
"""
function _tan_hybrid_reverse_loading!(hs::TanHybState{W}, c::TanUpdScratch{W}, Xh::TanMat{W},
    m::Int) where {W}
    _tan_join!(hs.Xbar, c.wbar)
    _tan_join!(hs.Xbar, c.Lt)
    _tan_join!(c.Lx, c.wbar)
    _tan_join!(c.Lx, Xh)
    for i in 1:m
        _tan_col_ger!(hs.Xbar, 1.0, c.Lt, i, c.wbar, i, false, false)
        _tan_col_comb!(c.Lx, i, 1.0, Xh, c.wbar, i, true)
    end
    return hs
end

"""
A prediction's reverse share (`_hybrid_reverse_predict!`): a continuous
intercept's column first, `sbar = J^-T Xbar[:, c]`, `JAxbar -= sbar Xinc[:, c]'`,
`Abar[:, l] += sbar` -- or, where the interval's intercept was a series,
`Phibar[:, l] += Xbar[:, c]`, which the caller pulls back with its own; then
`Abar += Xbar X'` and `Xbar = A' Xbar`. `JT`, `FT` are JAx' and its factors.
"""
function _tan_hybrid_reverse_predict!(hs::TanHybState{W}, h::CTSEMHybrid, Xh::TanMat{W},
    Xinc::TanMat{W}, A::TanMat{W}, Abar::TanMat{W}, JAxbar::TanMat{W}, JT::TanMat{W},
    FT::Matrix{Float64}, pivT::Vector{Int}, Phibar::Union{Nothing,TanMat{W}}) where {W}
    Xbar = hs.Xbar
    @inbounds for k in eachindex(h.kind)
        h.kind[k] == 3 || continue
        l = h.target[k]
        sv, inc = hs.sv, hs.inc
        _tan_getcol!(sv, Xbar, k)
        if Phibar !== nothing
            _tan_addcol!(Phibar, l, 1.0, sv)
            continue
        end
        _tan_solve!(sv, FT, pivT, JT)
        _tan_getcol!(inc, Xinc, k)
        _tan_ger!(JAxbar, -1.0, sv, inc)
        _tan_addcol!(Abar, l, 1.0, sv)
    end
    _tan_mulNT!(Abar, Xbar, Xh, true, true)
    _tan_copy!(hs.Xt, Xbar)
    _tan_mulTN!(Xbar, A, hs.Xt)
    return hs
end

"""
`_tan_hybrid_reverse_predict!` over the leading block `na`
(`_tan_hybrid_predict_aug!`): `sa = Ja^-T Xbar[1:na, c]`, `JAxbar[1:na, 1:na]
-= sa Xinc[1:na, c]'`, `Abar[1:na, l] += sa`, or `Phibar[:, l] +=
Xbar[1:na, c]` on the series route; then `Abar += Xbar X'`, `Xbar = A' Xbar`.
`JTa`, `FTa` are Ja' and its factors; `sa`, `ia` (the block's length) and `Ma`
(its square) scratch.
"""
function _tan_hybrid_reverse_predict_aug!(hs::TanHybState{W}, h::CTSEMHybrid,
    Xh::TanMat{W}, Xinc::TanMat{W}, A::TanMat{W}, Abar::TanMat{W}, JAxbar::TanMat{W},
    JTa::TanMat{W}, FTa::Matrix{Float64}, pivTa::Vector{Int},
    Phibar::Union{Nothing,TanMat{W}}, na::Int, sa::TanVec{W}, ia::TanVec{W},
    Ma::TanMat{W}) where {W}
    Xbar = hs.Xbar
    blk = 1:na
    @inbounds for k in eachindex(h.kind)
        h.kind[k] == 3 || continue
        l = h.target[k]
        _tan_getcol!(hs.sv, Xbar, k)
        _tan_gather!(sa, hs.sv, blk)
        if Phibar !== nothing
            _tan_addcol!(Phibar, l, 1.0, sa)
            continue
        end
        _tan_solve!(sa, FTa, pivTa, JTa)
        _tan_getcol!(hs.inc, Xinc, k)
        _tan_gather!(ia, hs.inc, blk)
        _tan_ger!(Ma, -1.0, sa, ia, false)
        _tan_scatter!(JAxbar, 1.0, Ma, blk, blk)
        inc = _tan_zero!(hs.inc)
        _tan_scatter!(inc, 1.0, sa, blk)
        _tan_addcol!(Abar, l, 1.0, inc)
    end
    _tan_mulNT!(Abar, Xbar, Xh, true, true)
    _tan_copy!(hs.Xt, Xbar)
    _tan_mulTN!(Xbar, A, hs.Xt)
    return hs
end
