"""
The joint posterior sampled through a learnt map.

# The target

The joint density over the population parameters and the effects
(`ctsem_sample_density!`), on whichever objective it is given. On the hybrid
objective the effects the filter integrates exactly -- an effect on
MANIFESTMEANS, T0MEANS, CINT or TDPREDEFFECT through the affine transform, in a
linear Gaussian model -- are integrated (`_HYBRID_FULL`), so the target is the
exact joint over theta and the effects that remain: fewer dimensions, and none
of those effects' dependence on the others for the sampler to cross. On the
layer it is the joint over theta and every effect.

# The map

NUTS runs in latent coordinates `(w, z'_1..z'_N)`, mapped to
`(theta, u_1..u_N)` triangularly, in three parts:

    theta = theta0 + C T(w)                      theta's map
    z_U   = z'_U exp(e(theta) / 2)               the units' scale
    u_U   = m_U(theta) + R_U(theta)^-1 z_U       each unit, given theta

`C` whitens theta and `T` is a monotone triangular map (below). A member `s`
of unit `U` (one subject) sees its unit's coordinates only through
`b_s = theta[P] + J_s(theta) u_U`, its raw parameters at the positions `P` that
vary at some level, `J_s` holding each level's root at the member's offsets as
`_laplace_member_values!` shifts them. Each member's likelihood is summarised
as a Gaussian in `b_s` (precision `Lam_s`, linear term `h_s`), and for those
summaries the unit's conditional given theta is

    Q_U = I + sum_s J_s' Lam_s J_s,
    m_U = Q_U^-1 sum_s J_s' (h_s - Lam_s theta[P] - G_s (theta[R] - thref)),
    R_U = chol(Q_U):

partial non-centring (Papaspiliopoulos, Roberts and Skold 2007), centred where a
unit's data dominate and non-centred where its prior does, continuous in theta,
for any number of levels, members a unit and ranks. `G_s` couples a member's
summary to the free parameters outside `P` its likelihood also reads (`cross`):
those every subject reads and its own sampled TI predictor values, never
another subject's (`_jmap_layout`).

A member's summary at theta is one of two kinds (`_jmap_at`):

- fixed in `b_s`, its linear term following theta through the model cells its
  effects reach and by the line `G_s` in what no cell carries
  (sample_map_cells.jl);
- a function of theta learnt from exact solves, taken by a unit whose draws it
  describes better than the fixed summaries do (sample_map_units.jl).

The units' scale `e` is a function of theta learnt from draws
(sample_map_units.jl), and by name a unit of one block is placed at its mode
given theta instead (`_jmap_place`). Once learnt, each part is a fixed function
of theta, so the log Jacobian

    log det C + log det T'(w) + (D / 2) e(theta) - sum_U log det R_U,

`D` the units' coordinates, is exact, and the draws are the target's whatever
was learnt: what was learnt decides only how near normal the latent posterior
is. `_jmap_forward` is the map's forward pass and `_jmap_reverse!` its reverse.

# Learning

The summaries start from the Laplace fit -- each member's curvature in `b_s` at
its unit's mode, by the hand-coded sweeps along its raw effects, which also
give `G_s` and the cells' coupling -- and theta's whitening from the fit's
covariance. Then, from posterior draws:

1. Learning windows. A window's chains each settle a step and then all draw at
   the median of them, splitting it where it is too long (WALNUTS,
   `_jmap_window_chains`). From the draws pooled over the chains that moved,
   theta's centre and `C` from their covariance shrunk toward the last
   (`_smc_shrunk_cov`), and each member's fixed summary by least squares of
   its scores on `b_s` in the directions its draws span, the last summary kept
   in the others (`_jmap_refit`; score matching is exact for a Gaussian
   conditional from a few draws); `T` from every window's draws
   (`_jmap_learn_tri`). A chain that stopped over a window restarts from a
   draw of those that moved.
2. A check window under the map the windows end with, without a refit.
3. The units' learnt parts from the last window's and the check window's
   draws (`_jmap_learn_units`): the members' functions of theta, then the
   units' scale.
4. The kept draws, during which the map keeps learning: at 160, 320, 640, ...
   draws a chain, steps 1 and 3 run again on every kept draw so far
   (`_jmap_kept_refit!`). They stop by the rule every sampler stops by
   (`_sample_until_target`), judged on theta.

# Reporting the effects

The effects are reported as natural deviations (`_laplace_deviations!`). Where
the target integrated some, each kept draw takes them from their exact
conditional given the draw -- Gaussian, its mean and precision the hybrid
filter's closing mode and curvature (`_hybrid_member_modes`), mapped to raw
deviations by `_hybrid_dev_map` -- so a sampled fit reports every effect.

Measured on the posterior race's fixtures (`review/SAMPLING-general-joint-map-
2026-10-25.md`): on the collapsed target, with the map, 1.1-17 effective draws
per 1,000 gradients against the layer's NUTS's 0.0-0.9, accurate against long
references throughout.
"""

export ctsem_sample_map


################################################################################
# Theta's triangular map
################################################################################
#
# The whitening `u = Ct^-1 (theta - theta0)` is linear, and theta's posterior is
# not a linear transform of a normal: locations bend with other coordinates,
# scales move with them, marginals are skewed and heavy-tailed. Between the
# latent `w` and `u` sits a monotone triangular map (Marzouk, Moselhy, Parno &
# Spantini 2016; Parno & Marzouk 2018), learnt from the pooled draws of the
# learning windows. Component k, from `u` to `w`:
#
#     v_k = (u_k - f_k(u_<k)) exp(-a_k(u_<k)),   w_k = sinh(delta_k asinh(v_k) - eps_k)
#
# `f_k` quadratic in each earlier coordinate and in the products of pairs of
# them, `a_k` linear in them and capped by tanh, and a sinh-arcsinh marginal (Jones & Pewsey 2009; skew `eps`, tail
# weight `delta`). Both directions are in closed form and each component is
# increasing in its own coordinate, so it is a bijection everywhere and the
# sampler exact whatever was learnt
# (`review/SAMPLING-general-joint-map-2026-10-25.md`).
#
# The windows give a few hundred draws, and the map must not extrapolate past
# them. The earlier coordinates enter `f_k` and `a_k` through `c tanh(u / c)`
# (`_jmap_tri_sat`): the same map near the centre, a location and scale that
# stop bending beyond about `c` sd. Read as `u`, quadratics fitted from 480
# draws moved later locations by up to 22 sd at a draw 14 sd out on gN1, and
# its worst held-out draw lost 970 nats to the normal; saturated, 9, and the
# mean gain grew. `c` is 5: against 3, on nine race fixtures at twelve seeds,
# the map was about as efficient (1.08 times the effective draws a gradient)
# and one run of 108 ended under min ESS 60 to five. And
# `delta` is held at most 1, tails no lighter than the normal's: a small sample
# misses the tails, a fit from it makes them light, and the latent target is
# then heavy-tailed, where NUTS mixes slowly
# (`scripts/marginal-default-2026-10/tri_saturate.R`).
#
# A component conditions on the earlier coordinates its draws depend on most
# (`_jmap_tri_parents`), as many as its held-out likelihood says the draws
# support (`_jmap_tri_fit`): fitted at 0, 1, 2, 4, 8, ... parents on three
# quarters of the draws and scored on the last quarter, which for pooled chains
# is mostly the last chain's, it keeps the best size and stops climbing after
# two sizes that do not improve on it (adaptive transport maps: Baptista,
# Bigoni and Marzouk 2023). So the map is as large as its draws can learn,
# whether they are a stage's 200 particles or thousands of warm-up draws, and
# its coefficients do not grow with the parameters unless the draws carry
# them. On the time series' reference draws the held-out log density of a map
# so chosen was 1.2 nats above four parents without products and 0.3 above the
# best single size with them (`scripts/dais-sample-2026-11/map_ml.R`). Until
# 2026-11-03 every component read four parents; until 2026-11-01 every earlier
# coordinate, and above 30 parameters, where the draws could not fit that,
# there was no map (`review/SAMPLING-sparse-map-2026-11-01.md`).

const _JMAP_TRI_CAP = 3.0
"""Beyond about this many whitened sd an earlier coordinate stops bending a
later one's location and scale."""
const _JMAP_TRI_SAT = 5.0
_jmap_tri_sat(u) = _JMAP_TRI_SAT * tanh(u / _JMAP_TRI_SAT)
_jmap_tri_dsat(u) = 1 - tanh(u / _JMAP_TRI_SAT)^2

"""
Theta's triangular map. Component `k` conditions on the earlier coordinates
`parents[k]`; `f1[k]`, `f2[k]` and `a1[k]` are its location's linear and
quadratic coefficients and its log scale's linear ones, one for each parent,
and `f3[k]` its location's coefficients on the products of pairs of parents,
`(q, r)` for `q < r` in order.
"""
struct _JMapTri
    n::Int
    parents::Vector{Vector{Int}}
    f0::Vector{Float64}
    f1::Vector{Vector{Float64}}
    f2::Vector{Vector{Float64}}
    f3::Vector{Vector{Float64}}
    a0::Vector{Float64}
    a1::Vector{Vector{Float64}}
    eps::Vector{Float64}
    ld::Vector{Float64}
end

# Component `k`'s location and raw log scale at whitened `u`, of which it reads
# only its parents.
@inline function _jmap_tri_terms(tri::_JMapTri, k::Int, u::AbstractVector{T}) where {T}
    f = T(tri.f0[k])
    b = T(tri.a0[k])
    P = tri.parents[k]
    f1 = tri.f1[k]
    f2 = tri.f2[k]
    f3 = tri.f3[k]
    a1 = tri.a1[k]
    @inbounds for q in eachindex(P)
        s = _jmap_tri_sat(u[P[q]])
        f += f1[q] * s + f2[q] * s^2
        b += a1[q] * s
    end
    j = 0
    @inbounds for q in eachindex(P), r in (q + 1):length(P)
        j += 1
        f += f3[j] * _jmap_tri_sat(u[P[q]]) * _jmap_tri_sat(u[P[r]])
    end
    return f, b
end

"""The whitened coordinates at latent `w` and the log Jacobian of that map."""
function _jmap_tri_forward(tri::_JMapTri, w::AbstractVector{T}) where {T<:Real}
    n = tri.n
    A = _JMAP_TRI_CAP
    u = Vector{T}(undef, n)
    lj = zero(T)
    @inbounds for k in 1:n
        f, b = _jmap_tri_terms(tri, k, u)
        a = A * tanh(b / A)
        delta = exp(tri.ld[k])
        r = (asinh(w[k]) + tri.eps[k]) / delta
        u[k] = f + exp(a) * sinh(r)
        lj += a + log(cosh(r)) - log(delta) - log1p(w[k]^2) / 2
    end
    return u, lj
end

"""The latent at whitened `u`."""
function _jmap_tri_inverse(tri::_JMapTri, u::AbstractVector)
    n = tri.n
    A = _JMAP_TRI_CAP
    w = zeros(n)
    @inbounds for k in 1:n
        f, b = _jmap_tri_terms(tri, k, u)
        a = A * tanh(b / A)
        v = (u[k] - f) * exp(-a)
        w[k] = sinh(exp(tri.ld[k]) * asinh(v) - tri.eps[k])
    end
    return w
end

"""The latent gradient from the whitened one, `gu`, the log Jacobian's own
gradient included: the forward pass, then a reverse pass from the last
component, each handing its location's and scale's adjoints to its parents."""
function _jmap_tri_pullback(tri::_JMapTri, w::AbstractVector, gu::AbstractVector)
    n = tri.n
    A = _JMAP_TRI_CAP
    u = zeros(n)
    a = zeros(n)
    da = zeros(n)
    r = zeros(n)
    @inbounds for k in 1:n
        f, b = _jmap_tri_terms(tri, k, u)
        t = tanh(b / A)
        a[k] = A * t
        da[k] = 1 - t^2
        r[k] = (asinh(w[k]) + tri.eps[k]) / exp(tri.ld[k])
        u[k] = f + exp(a[k]) * sinh(r[k])
    end
    ub = collect(Float64, gu)
    gw = zeros(n)
    @inbounds for k in n:-1:1
        e = exp(a[k])
        abar = ub[k] * e * sinh(r[k]) + 1
        rbar = ub[k] * e * cosh(r[k]) + tanh(r[k])
        wk = w[k]
        gw[k] = rbar / (exp(tri.ld[k]) * sqrt(1 + wk^2)) - wk / (1 + wk^2)
        fbar = ub[k]
        bbar = abar * da[k]
        P = tri.parents[k]
        f1 = tri.f1[k]
        f2 = tri.f2[k]
        f3 = tri.f3[k]
        a1 = tri.a1[k]
        # The location's slope in each parent's saturated value: its own terms
        # and, through each product, the other parent's value.
        slope = [f1[q] + 2 * f2[q] * _jmap_tri_sat(u[P[q]]) for q in eachindex(P)]
        jj = 0
        for q in eachindex(P), r in (q + 1):length(P)
            jj += 1
            slope[q] += f3[jj] * _jmap_tri_sat(u[P[r]])
            slope[r] += f3[jj] * _jmap_tri_sat(u[P[q]])
        end
        for q in eachindex(P)
            j = P[q]
            ub[j] += (fbar * slope[q] + bbar * a1[q]) * _jmap_tri_dsat(u[j])
        end
    end
    return gw
end

# A component's negative log likelihood over the whitened draws, each weighted
# by `w` (mean one), in its coefficients `p` = f0, f1, f2, f3, a0, a1 (over its
# parents and their pairs), eps, log delta, with a unit ridge on all but the
# level and the scale. The coefficients enter the location and the raw log
# scale linearly, through the designs `Phi` = [1 s s^2 s_q s_r] and `Psi` =
# [1 s] (a row a draw, `s` the parents' saturated values,
# `_jmap_tri_designs`), so the gradient and Hessian are those designs weighted
# by each draw's first and second derivatives in the location, the raw log
# scale, eps and log delta. `pinned`: `p` stops at eps and log delta is 0.
struct _JMapTriComponent
    x::Vector{Float64}
    Phi::Matrix{Float64}
    Psi::Matrix{Float64}
    pinned::Bool
    w::Vector{Float64}
end
_JMapTriComponent(x, Phi, Psi, pinned) = _JMapTriComponent(x, Phi, Psi, pinned, ones(length(x)))

_jmap_tri_component_value(C::_JMapTriComponent, p::AbstractVector) =
    _jmap_tri_component_nll(C, p) + _jmap_tri_component_ridge(C, p)

function _jmap_tri_component_ridge(C::_JMapTriComponent, p::AbstractVector{T}) where {T}
    nf = size(C.Phi, 2)
    reg = zero(T)
    for j in 2:length(p)
        j == nf + 1 && continue
        reg += p[j]^2
    end
    return reg / 2
end

function _jmap_tri_component_nll(C::_JMapTriComponent, p::AbstractVector{T}) where {T}
    nf = size(C.Phi, 2)
    nb = size(C.Psi, 2)
    f = C.Phi * p[1:nf]
    b = C.Psi * p[(nf + 1):(nf + nb)]
    epsk = p[nf + nb + 1]
    lam = C.pinned ? zero(T) : p[nf + nb + 2]
    delta = exp(lam)
    A = _JMAP_TRI_CAP
    s = zero(T)
    @inbounds for i in eachindex(C.x)
        a = A * tanh(b[i] / A)
        v = (C.x[i] - f[i]) * exp(-a)
        r = delta * asinh(v) - epsk
        s += C.w[i] * (sinh(r)^2 / 2 - (lam + log(cosh(r)) - log1p(v^2) / 2) + a)
    end
    return s
end

function _jmap_tri_component_derivatives(C::_JMapTriComponent, p::Vector{Float64})
    Phi = C.Phi
    Psi = C.Psi
    N = length(C.x)
    nf = size(Phi, 2)
    nb = size(Psi, 2)
    ie = nf + nb + 1
    il = ie + 1
    np = length(p)
    f = Phi * p[1:nf]
    b = Psi * p[(nf + 1):(nf + nb)]
    epsk = p[ie]
    delta = C.pinned ? 1.0 : exp(p[il])
    A = _JMAP_TRI_CAP
    Lf = zeros(N); Lb = zeros(N); Lff = zeros(N); Lfb = zeros(N); Lbb = zeros(N)
    Lfe = zeros(N); Lfl = zeros(N); Lbe = zeros(N); Lbl = zeros(N)
    ge = 0.0; gl = 0.0; Hee = 0.0; Hel = 0.0; Hll = 0.0
    @inbounds for i in 1:N
        t = tanh(b[i] / A)
        a = A * t
        ab = 1 - t^2
        abb = -2 * t * ab / A
        ea = exp(-a)
        v = (C.x[i] - f[i]) * ea
        q = asinh(v)
        sq = sqrt(1 + v^2)
        q1 = 1 / sq
        q2 = -v / sq^3
        r = delta * q - epsk
        sr = sinh(r)
        cr = cosh(r)
        g1 = sr * cr - sr / cr
        g2 = cr^2 + sr^2 - 1 / cr^2
        h1 = v / (1 + v^2)
        h2 = (1 - v^2) / (1 + v^2)^2
        dq = delta * q
        dq1 = delta * q1
        # In the standardised value v, eps and log delta.
        lv = g1 * dq1 + h1
        lvv = g2 * dq1^2 + g1 * delta * q2 + h2
        lve = -g2 * dq1
        lvl = g2 * dq * dq1 + g1 * dq1
        wi = C.w[i]
        ge -= wi * g1
        gl += wi * (g1 * dq - 1)
        Hee += wi * g2
        Hel -= wi * g2 * dq
        Hll += wi * (g2 * dq^2 + g1 * dq)
        # In the location and the capped log scale, v = (x - f) exp(-a), and
        # the log Jacobian's own `+ a`.
        La = -lv * v + 1
        Laa = lvv * v^2 + lv * v
        Lfa = lvv * ea * v + lv * ea
        # The capped log scale through the raw one.
        Lf[i] = -wi * lv * ea
        Lff[i] = wi * lvv * ea^2
        Lb[i] = wi * La * ab
        Lbb[i] = wi * (Laa * ab^2 + La * abb)
        Lfb[i] = wi * Lfa * ab
        Lfe[i] = -wi * lve * ea
        Lfl[i] = -wi * lvl * ea
        Lbe[i] = -wi * lve * v * ab
        Lbl[i] = -wi * lvl * v * ab
    end
    g = zeros(np)
    H = zeros(np, np)
    fi = 1:nf
    bi = (nf + 1):(nf + nb)
    g[fi] .= transpose(Phi) * Lf
    g[bi] .= transpose(Psi) * Lb
    g[ie] = ge
    H[fi, fi] .= transpose(Phi) * (Lff .* Phi)
    H[fi, bi] .= transpose(Phi) * (Lfb .* Psi)
    H[bi, bi] .= transpose(Psi) * (Lbb .* Psi)
    H[fi, ie] .= transpose(Phi) * Lfe
    H[bi, ie] .= transpose(Psi) * Lbe
    H[ie, ie] = Hee
    if !C.pinned
        g[il] = gl
        H[fi, il] .= transpose(Phi) * Lfl
        H[bi, il] .= transpose(Psi) * Lbl
        H[ie, il] = Hel
        H[il, il] = Hll
    end
    for j in 1:np, i in (j + 1):np
        H[i, j] = H[j, i]
    end
    for j in 2:np
        j == nf + 1 && continue
        g[j] += p[j]
        H[j, j] += 1
    end
    return g, H
end

# Damped Newton on the component from `p`, on the Hessian's eigenvalues floored.
function _jmap_tri_newton(C::_JMapTriComponent, p::Vector{Float64}, iters::Int)
    val = _jmap_tri_component_value(C, p)
    for _ in 1:iters
        g, H = _jmap_tri_component_derivatives(C, p)
        (all(isfinite, g) && all(isfinite, H)) || break
        ev = eigen(Symmetric(H))
        lam = max.(ev.values, 1e-6 * maximum(abs, ev.values) + 1e-8)
        step = -(ev.vectors * ((transpose(ev.vectors) * g) ./ lam))
        t = 1.0
        improved = false
        for _ in 1:30
            pn = p .+ t .* step
            vn = _jmap_tri_component_value(C, pn)
            if isfinite(vn) && vn < val - 1e-10 * abs(val)
                improved = abs(val - vn) > 1e-9 * max(1.0, abs(val))
                p = pn
                val = vn
                break
            end
            t /= 2
        end
        improved || break
    end
    return p
end

# The squared correlation of `x` and `y` over the draws.
function _jmap_cor2(x::AbstractVector, y::AbstractVector)
    mx = sum(x) / length(x)
    my = sum(y) / length(y)
    sxy = 0.0; sxx = 0.0; syy = 0.0
    @inbounds for i in eachindex(x, y)
        dx = x[i] - mx
        dy = y[i] - my
        sxy += dx * dy
        sxx += dx^2
        syy += dy^2
    end
    return sxx > 0 && syy > 0 ? sxy^2 / (sxx * syy) : 0.0
end

# How much component `k`'s draws depend on each earlier coordinate -- its
# location linearly or bending, or its spread: the squared correlations of
# `u_k` with `s_j` and with `s_j^2`, and of `(u_k - mean)^2` with `s_j`, summed.
# `X` holds the draws (a row a coordinate); `Sd` and `S2d` the saturated values
# and their squares a column a coordinate, so each is read contiguously.
function _jmap_tri_scores(X::AbstractMatrix, Sd::AbstractMatrix, S2d::AbstractMatrix,
    k::Int)
    x = X[k, :]
    xc = x .- sum(x) / length(x)
    x2 = xc .^ 2
    score = zeros(k - 1)
    for j in 1:(k - 1)
        s = view(Sd, :, j)
        score[j] = _jmap_cor2(xc, s) + _jmap_cor2(xc, view(S2d, :, j)) + _jmap_cor2(x2, s)
    end
    return score
end

# The earlier coordinates component `k` conditions on: every one where there are
# at most `m`, otherwise the `m` its draws depend on most (`_jmap_tri_scores`).
function _jmap_tri_parents(score::Vector{Float64}, k::Int, m::Int)
    k - 1 <= m && return collect(1:(k - 1))
    m <= 0 && return Int[]
    return sort(partialsortperm(score, 1:m; rev=true))
end

"""
A component's designs over parents `P` at draws `S` (saturated values, a column
a draw): the location's [1, s, s^2, s_q s_r for q < r] and the raw log scale's
[1, s], a row a draw.
"""
function _jmap_tri_designs(S::AbstractMatrix, P::Vector{Int})
    N = size(S, 2)
    m = length(P)
    Phi = Matrix{Float64}(undef, N, 1 + 2m + m * (m - 1) ÷ 2)
    Psi = Matrix{Float64}(undef, N, 1 + m)
    @inbounds for i in 1:N
        Phi[i, 1] = 1.0
        Psi[i, 1] = 1.0
        for q in 1:m
            s = S[P[q], i]
            Phi[i, 1 + q] = s
            Phi[i, 1 + m + q] = s^2
            Psi[i, 1 + q] = s
        end
        j = 1 + 2m
        for q in 1:m, r in (q + 1):m
            j += 1
            Phi[i, j] = S[P[q], i] * S[P[r], i]
        end
    end
    return Phi, Psi
end

# A component fitted by damped Newton from `start` (the identity where none is
# given); one whose tails come out lighter than the normal's is fitted again
# with its tail weight held at the normal's. Its coefficients, log delta last,
# and whether it was held.
function _jmap_tri_component_fit(x, Phi, Psi, w, iters; start=nothing)
    np = size(Phi, 2) + size(Psi, 2) + 2
    p = _jmap_tri_newton(_JMapTriComponent(x, Phi, Psi, false, w),
        start === nothing ? zeros(np) : start, iters)
    p[end] > 0 || return p, false
    return vcat(_jmap_tri_newton(_JMapTriComponent(x, Phi, Psi, true, w), p[1:(end - 1)],
        iters), 0.0), true
end

# A component's coefficients `p` on parents `P`, laid out for parents `Q` that
# hold them (both in order): each parent's and each pair's where it now sits,
# zero for the new; `nothing` where `Q` does not hold `P`. A larger size starts
# from the smaller one's fit, the same model with the new terms at zero.
function _jmap_tri_embed(p::Vector{Float64}, P::Vector{Int}, Q::Vector{Int})
    pos = [findfirst(==(j), Q) for j in P]
    any(isnothing, pos) && return nothing
    m = length(P)
    M = length(Q)
    nf = 1 + 2m + m * (m - 1) ÷ 2
    nF = 1 + 2M + M * (M - 1) ÷ 2
    out = zeros(nF + 1 + M + 2)
    out[1] = p[1]
    for q in 1:m
        out[1 + pos[q]] = p[1 + q]
        out[1 + M + pos[q]] = p[1 + m + q]
        out[nF + 1 + pos[q]] = p[nf + 1 + q]
    end
    j = 0
    for q in 1:m, r in (q + 1):m
        j += 1
        lo, hi = pos[q], pos[r]
        out[1 + 2M + (lo - 1) * M - (lo - 1) * lo ÷ 2 + (hi - lo)] = p[1 + 2m + j]
    end
    out[nF + 1] = p[nf + 1]
    out[end - 1] = p[end - 1]
    out[end] = p[end]
    return out
end

"""
    _jmap_tri_fit(U; weights, iters, parallel, progress)

The triangular map fitted to whitened draws `U` (a column each, weighted by
`weights` where given) by maximum likelihood, a component at a time. Each
component's size is its held-out likelihood's: fitted at 0, 1, 2, 4, 8, ...
parents (`_jmap_tri_parents`, at most every earlier coordinate) on the first
three quarters of the draws and scored on the last quarter, the best size kept
and the ladder left after two sizes that do not improve on it, or where a size
has more coefficients than the draws it is fitted on carry (their effective
size, where they are weighted); then refitted on every draw. Each size's
Newton starts from the last size's fit, and the refit from the size kept: the
same fits, in fewer iterations. `nothing` where too few draws fit even the
marginal.

The components depend on the draws alone, not on each other's fits, so with
`parallel` (a caller that has sized the pool, `_laplace_ensure_pool!`) they
run on it, OpenBLAS held to one thread meanwhile so that the workers' products
do not queue on its pool; a component's fit is the same wherever it runs.
`progress(done, n)` is called from the calling task as components finish
(`_ctsem_call_hook`): on the reanalysis theta had 2,868 coordinates (2,803 of
them sampled TI predictor values), fitted one after another in silence after
every window.
"""
function _jmap_tri_fit(U::AbstractMatrix; weights::Union{Nothing,AbstractVector}=nothing,
    iters::Int=60, parallel::Bool=false, progress=nothing)
    n, N = size(U)
    nv = cld(N, 4)
    nt = N - nv
    nt > 4 || return nothing
    X = Matrix{Float64}(U)
    S = _jmap_tri_sat.(X)
    w = weights === nothing ? ones(N) : collect(Float64, weights)
    wt = w[1:nt] ./ (sum(w[1:nt]) / nt)
    wv = w[(nt + 1):N] ./ (sum(w[(nt + 1):N]) / nv)
    wall = w ./ (sum(w) / N)
    # What the training draws carry: their effective size, which weighted
    # draws (a tempering stage's cloud) hold fewer of than their count.
    neff = sum(wt)^2 / sum(abs2, wt)
    tr = 1:nt
    va = (nt + 1):N
    Xt = X[:, tr]
    St = S[:, tr]
    Sv = S[:, va]
    # The training draws' saturated values and their squares, a column a
    # coordinate, for the parents' scores.
    Sd = permutedims(St)
    S2d = Sd .^ 2
    fits = Vector{Tuple{Vector{Int},Vector{Float64},Int}}(undef, n)
    done = Threads.Atomic{Int}(0)
    caller = current_task()
    body = function (k)
        fits[k] = _jmap_tri_component_ladder(X, S, Xt, St, Sv, Sd, S2d, wt, wv, wall,
            neff, va, k, iters)
        Threads.atomic_add!(done, 1)
        current_task() === caller && _ctsem_call_hook(progress, done[], n)
        return true
    end
    if parallel && n > 1
        nb = LinearAlgebra.BLAS.get_num_threads()
        LinearAlgebra.BLAS.set_num_threads(1)
        try
            _laplace_parallel(body, 1:n)
        finally
            LinearAlgebra.BLAS.set_num_threads(nb)
        end
    else
        foreach(body, 1:n)
    end
    _ctsem_call_hook(progress, n, n)
    par = Vector{Vector{Int}}(undef, n)
    f1 = Vector{Vector{Float64}}(undef, n)
    f2 = Vector{Vector{Float64}}(undef, n)
    f3 = Vector{Vector{Float64}}(undef, n)
    a1 = Vector{Vector{Float64}}(undef, n)
    f0 = zeros(n); a0 = zeros(n); epsv = zeros(n); ld = zeros(n)
    for k in 1:n
        P, p, nf = fits[k]
        mm = length(P)
        par[k] = P
        f0[k] = p[1]
        f1[k] = p[2:(mm + 1)]
        f2[k] = p[(mm + 2):(2mm + 1)]
        f3[k] = p[(2mm + 2):nf]
        a0[k] = p[nf + 1]
        a1[k] = p[(nf + 2):(nf + mm + 1)]
        epsv[k] = p[nf + mm + 2]
        ld[k] = p[nf + mm + 3]
    end
    return _JMapTri(n, par, f0, f1, f2, f3, a0, a1, epsv, ld)
end

# Component `k` of `_jmap_tri_fit`: its parents' ladder on the training draws,
# scored on the held-out ones, then the size kept refitted on every draw. Its
# parents, coefficients and the location's design width.
function _jmap_tri_component_ladder(X, S, Xt, St, Sv, Sd, S2d, wt, wv, wall, neff, va,
    k::Int, iters::Int)
    score = _jmap_tri_scores(Xt, Sd, S2d, k)
    xk = Xt[k, :]
    xv = X[k, va]
    best = (nll=Inf, P=Int[], p=Float64[])
    prev = nothing
    worse = 0
    m = 0
    while true
        P = _jmap_tri_parents(score, k, m)
        Phi, Psi = _jmap_tri_designs(St, P)
        size(Phi, 2) + size(Psi, 2) + 2 <= neff || break
        p0 = prev === nothing ? nothing : _jmap_tri_embed(prev.p, prev.P, P)
        p, held = _jmap_tri_component_fit(xk, Phi, Psi, wt, iters; start=p0)
        prev = (P=P, p=p)
        Phv, Psv = _jmap_tri_designs(Sv, P)
        nll = _jmap_tri_component_nll(_JMapTriComponent(xv, Phv, Psv, held, wv), p)
        if nll < best.nll
            best = (nll=nll, P=P, p=p)
            worse = 0
        else
            worse += 1
        end
        (worse >= 2 || length(P) >= k - 1) && break
        m = m == 0 ? 1 : 2m
    end
    P = best.P
    Phi, Psi = _jmap_tri_designs(S, P)
    p, _ = _jmap_tri_component_fit(X[k, :], Phi, Psi, wall, iters;
        start=isempty(best.p) ? nothing : best.p)
    return (P, p, size(Phi, 2))
end

################################################################################
# The map and its parts
################################################################################
#
# What the map holds (`CTSEMJointMap`): the layout of the members' raw effects;
# each member's fixed summary and what moves it with theta, through the cells
# its effects reach (`_JMapCells`) or as a learnt function of theta
# (`_JMapUnitFns`); theta's map; and the units' scale (`_JMapScale`) or their
# placement. The learnt functions and the scale read the same features of
# theta (`_JMapFeatures`). A part read at theta for the reverse pass keeps a
# tape (`_JMapAt`), and the units' reverse pass records the cotangents of the
# summaries that move with theta (`_JMapSummaryBar`).

"""
    _JMapFeatures

What the map's learnt functions of theta read (sample_map_units.jl): the free
parameters `use`, each standardised by `centre` and `sd` and saturated at
`_JMAP_TRI_SAT` sds, as theta's own map saturates what it conditions on. A
reduced-rank level's loading column (`columns`) has a free sign that leaves the
joint density as it is, so it is read times its agreement with the estimate's
(`ref`, the estimate's column over its squared norm): the same in either sign,
smooth, and the column itself near the estimate.
"""
struct _JMapFeatures
    use::Vector{Int}
    centre::Vector{Float64}
    sd::Vector{Float64}
    columns::Vector{Vector{Int}}
    ref::Vector{Vector{Float64}}
end

"""
    _JMapScale

One scale on every unit's latent coordinates, `z = z' exp(e / 2)` with
`e = a + g' phi(theta)`, `phi` the features: NUTS samples `z'`, and the map
reads `z` (`_jmap_learn_scale`).
"""
struct _JMapScale
    features::_JMapFeatures
    g::Vector{Float64}
    a::Float64
end

"""
    _JMapUnitFn

Member `s`'s summary as a function of theta (`_jmap_fit_unitfns`), read off
the combinations `z` of theta's features that every member shares
(`_JMapUnitFns`): its raw effects at its unit's mode and its own gradient
there, `B' z + a`, and its curvature `exp(t) (R2 + V (exp(M) - I) V')`, with
`t = ta + tb' z` held to `[tlo, thi]` and `M` the `q x q` symmetric matrix
whose lower triangle is `Ma + MB' z`, its eigenvalues held to `[lo, hi]`.
`R2 = Rr Rr'` is the member's mean curvature over the solves and `V = Rr U`,
`U` the directions its whitened log curvature varied in most
(`_JMapBasis`): with `q` 0 the function scales the mean curvature, and with
`q` the curvature's rank it is the whole matrix.
"""
struct _JMapUnitFn
    s::Int
    B::Matrix{Float64}
    a::Vector{Float64}
    tb::Vector{Float64}
    ta::Float64
    tlo::Float64
    thi::Float64
    MB::Matrix{Float64}
    Ma::Vector{Float64}
    lo::Float64
    hi::Float64
    R2::Matrix{Float64}
    V::Matrix{Float64}
end

"""The members whose summaries are functions of theta, each flat member's
place among them (0 for none), and the combinations of theta's features they
read, `z = a0 + A' phi` (`A` features by combinations)."""
struct _JMapUnitFns
    features::_JMapFeatures
    A::Matrix{Float64}
    a0::Vector{Float64}
    fns::Vector{_JMapUnitFn}
    slot::Vector{Int}
end

"""
A member's coupling to theta through the model cells its effects reach
(sample_map_cells.jl): its subject, the cells the likelihood reads that read
its raw effects (`cells`, positions in the layer, and `want` over the layer),
theta's coupled positions that the cells read (`moved`: `R`, then the
member's own), the coefficients `B` that carry a change in those cells into
the summary's linear term, the member's values at the map's reference
(`vref`) and the cells there (`gref`), the layer's transform supports
(`supports`, one vector for every member of a model), and each cell's inverse
(`tx`, `tu`, `ts`: knots in the cell's value, the move of its linearisation
there and its slope; `_jmap_cell_inverse`).
"""
struct _JMapCells
    subject::Int
    cells::Vector{Int}
    moved::Vector{Int}
    want::Vector{Bool}
    B::Matrix{Float64}
    vref::Vector{Float64}
    gref::Vector{Float64}
    supports::Vector{Vector{Int}}
    tx::Vector{Vector{Float64}}
    tu::Vector{Vector{Float64}}
    ts::Vector{Vector{Float64}}
end

"""
    CTSEMJointMap

The map (this file's header), in its parts:

- The layout (`_jmap_layout`): `P` the raw positions varying at some level,
  `row` a raw position's row of `P`, `R` the free parameters outside `P` that
  every subject reads, `own[s]` member `s`'s subject's own sampled TI
  predictor values, and `members` each unit's members (flat indices).
- Each member's fixed summary in its raw effects (`Lam`, `h`) and its coupling
  `G` to `theta[R]` then `theta[own[s]]`, centred at `thref` (the parameters,
  extended). Where `cells` is built, a member's linear term follows theta
  through the cells its effects reach (`_jmap_cells_at!`; `nothing` for a
  member whose cells read nothing theta moves), and `G` holds what the cells'
  slopes do not span. Where `fns` is learnt, a member it holds takes its
  summary as a function of theta instead (`_jmap_fns_at!`).
- Theta's map: its centre `theta0`, whitening factor `Ct`, the coordinate
  order `order` in which `Ct` is triangular (`Ct[order, :]` is lower
  triangular; `_jmap_order`), and triangular map `tri`, in that order.
- The units: their common scale (`scale`, where learnt), and whether each unit
  of one block is placed at theta (`placed`, `_jmap_place`) rather than built
  from its members' summaries.

A map with neither `cells` nor `fns` has fixed summaries; the units' kernels
(`_jmap_unit`, `_jmap_unit_adjoint!`) read only such a map, which `_jmap_at`
makes of any map at a given theta.
"""
struct CTSEMJointMap{S}
    sampler::S
    npar::Int
    P::Vector{Int}
    row::Vector{Int}
    R::Vector{Int}
    own::Vector{Vector{Int}}
    members::Vector{Vector{Int}}
    Lam::Vector{Matrix{Float64}}
    h::Vector{Vector{Float64}}
    G::Vector{Matrix{Float64}}
    thref::Vector{Float64}
    cells::Union{Nothing,Vector{Union{Nothing,_JMapCells}}}
    fns::Union{Nothing,_JMapUnitFns}
    theta0::Vector{Float64}
    Ct::Matrix{Float64}
    order::Vector{Int}
    tri::Union{Nothing,_JMapTri}
    scale::Union{Nothing,_JMapScale}
    placed::Bool
end

_jmap_with(m::CTSEMJointMap; Lam=m.Lam, h=m.h, G=m.G, thref=m.thref, cells=m.cells,
    fns=m.fns, theta0=m.theta0, Ct=m.Ct, order=m.order, tri=m.tri, scale=m.scale,
    placed=m.placed) =
    CTSEMJointMap(m.sampler, m.npar, m.P, m.row, m.R, m.own, m.members, Lam, h, G,
        thref, cells, fns, theta0, Ct, order, tri, scale, placed)

"""Member `s`'s coupled positions, `R` then its own: the columns of `G[s]`."""
_jmap_coupled(m::CTSEMJointMap, s::Int) = vcat(m.R, m.own[s])

"""Whether member `s`'s summary is a learnt function of theta."""
_jmap_learnt(m::CTSEMJointMap, s::Int) = m.fns !== nothing && m.fns.slot[s] != 0

"""The members' learnt functions at one theta, kept for the reverse pass
(`_jmap_fns_pullback!`): the features' combinations, each function's raw
effects at the mode, its curvature and that curvature's log size before it is
held to its range, and the eigenpairs of its `M` (none where `q` is 0)."""
struct _JMapFnAt
    z::Vector{Float64}
    b::Vector{Vector{Float64}}
    L::Vector{Matrix{Float64}}
    t::Vector{Float64}
    vals::Vector{Vector{Float64}}
    vecs::Vector{Matrix{Float64}}
end

"""The cells at one theta, kept for the reverse pass (`_jmap_cells_pullback!`):
the extended theta."""
struct _JMapCellsAt
    th::Vector{Float64}
end

"""The members' summaries at one theta, kept for the reverse pass
(`_jmap_at_pullback!`): the learnt functions' tape and the cells', each
`nothing` where the map has none."""
struct _JMapAt
    fn::Union{Nothing,_JMapFnAt}
    cells::Union{Nothing,_JMapCellsAt}
end

"""
The cotangents of the members' summaries that move with theta, filled by the
units' reverse pass (`_jmap_bar_record!`), a curvature `L[s]` and a linear term
`h[s]` a flat member: both for a member whose summary is learnt, the linear
term alone for one coupled through its cells, and neither (empty) for the
rest.
"""
struct _JMapSummaryBar
    L::Vector{Matrix{Float64}}
    h::Vector{Vector{Float64}}
end

"""
    _JMapTheta

Theta's part of the map alone, `theta = theta0 + Ct T(w)`, for a sampler that
moves theta and nothing else through it: tempered SMC's moves and final
chains (`_smc_geometry`, sample_smc.jl), refitted from the cloud at every
stage. `Ct[order, :]` is lower triangular. The functions of theta's part below
take either.
"""
struct _JMapTheta
    npar::Int
    theta0::Vector{Float64}
    Ct::Matrix{Float64}
    order::Vector{Int}
    tri::Union{Nothing,_JMapTri}
end

_jmap_with(m::_JMapTheta; tri=m.tri) = _JMapTheta(m.npar, m.theta0, m.Ct, m.order, tri)

"""
    _jmap_order(X, w)

The order theta's whitening and triangular map take its coordinates in, read
from draws `X` (a column each, weighted by `w`). A component's log scale is
linear in its parents (`_jmap_tri_terms`), so the map follows a spread that
moves with another coordinate only where that coordinate comes first. On the
laplace fixture T0MEANS's spread grows 35-fold as the drift weakens; with
T0MEANS first, its latent scale still varied 4.7-fold across the drift, and
with the drift first it did not (`review/SAMPLING-ess-diffusion-2026-12.md`).

`D[k, j]` is the squared correlation of coordinate `k`'s squared deviation with
`j`'s saturated value, the spread's dependence `_jmap_tri_scores` reads. A
coordinate comes earlier the more it sets the others' spreads than they set
its own (`D`'s column sum less its row sum), ties in parameter order. Parameter
order where the draws are too few. Raced against parameter order on the
fixture, a panel model and the sampler race's models in
`review/SAMPLING-map-order-2026-12-15.md`.
"""
function _jmap_order(X::AbstractMatrix, w::AbstractVector)
    n, N = size(X)
    (n > 1 && N > 4) || return collect(1:n)
    p = collect(Float64, w) ./ sum(w)
    Z = Matrix{Float64}(X)
    Z .-= Z * p
    Z ./= sqrt.(max.((Z .^ 2) * p, 1e-300))
    S = _jmap_tri_sat.(Z)
    Q = Z .^ 2
    for A in (S, Q)
        A .-= A * p
        A ./= sqrt.(max.((A .^ 2) * p, 1e-300))
    end
    D = ((Q .* transpose(p)) * transpose(S)) .^ 2
    D[diagind(D)] .= 0
    net = vec(sum(D; dims=1)) .- vec(sum(D; dims=2))
    return sortperm(net; rev=true)
end

"""The whitening factor of covariance `S` in coordinate order `order`: the
Cholesky factor of `S[order, order]` with its rows put back in parameter order,
so that `theta = theta0 + Ct u` and `Ct[order, :]` is lower triangular."""
function _jmap_whitening(S::AbstractMatrix, order::Vector{Int})
    n = size(S, 1)
    Sp = Matrix{Float64}(S)[order, order]
    L = cholesky(Symmetric(Sp + 1e-12 * max(tr(Sp), 1.0) / n * I)).L
    Ct = zeros(n, n)
    Ct[order, :] .= L
    return Ct
end

"""The log determinant of theta's whitening, `log det Ct`."""
_jmap_whitening_logdet(m) = sum(i -> log(m.Ct[m.order[i], i]), 1:m.npar)

const _JMapThetaLike = Union{CTSEMJointMap,_JMapTheta}

"""
    _jmap_learn_tri(m, pooled; weights)

The map with theta's triangular map fitted from `pooled` (draws of theta, a
column each, weighted where `weights` are given: a tempering stage's cloud),
whitened by `m`'s own centre and factor, each component as large as the draws
support (`_jmap_tri_fit`); `m` as it is where they support none. At most 4000
draws are read, spread through the pool in its order, so the held-out quarter
stays the pool's last. `parallel` and `progress` are `_jmap_tri_fit`'s.
"""
function _jmap_learn_tri(m::_JMapThetaLike, pooled::AbstractMatrix;
    weights::Union{Nothing,AbstractVector}=nothing, parallel::Bool=false,
    progress=nothing)
    N = size(pooled, 2)
    pick = N > 4000 ? round.(Int, range(1, N; length=4000)) : collect(1:N)
    o = m.order
    U = LowerTriangular(m.Ct[o, :]) \ (pooled[o, pick] .- m.theta0[o])
    tri = _jmap_tri_fit(U; weights=weights === nothing ? nothing : weights[pick],
        parallel=parallel, progress=progress)
    return tri === nothing ? m : _jmap_with(m; tri=tri)
end

# Theta's whitening and its inverse go through the engine's own products
# (small_linalg.jl), never BLAS: tempered SMC moves its particles through them
# on tasks, and its draws are the same whether the particles run one after
# another or on copies (test_smc.jl) only where every product's sums are
# taken in one order.

"""Theta at latent `w`, and the log Jacobian of theta's triangular map (zero
without one; the whitening's, `log det Ct`, is a constant and left out)."""
function _jmap_theta(m::_JMapThetaLike, w::AbstractVector{<:Real})
    u, lj = m.tri === nothing ? (w, 0.0) : _jmap_tri_forward(m.tri, w)
    theta = Vector{promote_type(eltype(u), Float64)}(m.theta0)
    _ctsem_mulvec!(theta, m.Ct, u, true, true)
    return theta, lj
end

"""Theta at each column of latent `W`."""
function _jmap_thetas(m::_JMapThetaLike, W::AbstractMatrix)
    out = zeros(m.npar, size(W, 2))
    for t in axes(W, 2)
        out[:, t] .= _jmap_theta(m, view(W, :, t))[1]
    end
    return out
end

"""Theta's latent coordinates."""
function _jmap_theta_inverse(m::_JMapThetaLike, theta::AbstractVector)
    L = m.Ct
    o = m.order
    x = collect(Float64, theta) .- m.theta0
    u = similar(x)
    @inbounds for i in eachindex(u)
        r = o[i]
        acc = x[r]
        for k in 1:(i - 1)
            acc -= L[r, k] * u[k]
        end
        u[i] = acc / L[r, i]
    end
    m.tri === nothing && return u
    return _jmap_tri_inverse(m.tri, u)
end

"""The latent gradient in theta's coordinates from the joint's gradient in
theta, `gtheta`, through the whitening and the triangular map, its log
Jacobian's gradient included."""
function _jmap_theta_pullback(m::_JMapThetaLike, w::AbstractVector,
    gtheta::AbstractVector)
    gu = _ctsem_mulTvec!(zeros(m.npar), m.Ct, gtheta)
    m.tri === nothing && return gu
    return _jmap_tri_pullback(m.tri, w, gu)
end


# The positions `P` that vary, each one's row, and with coupling (`cross`) what
# each member's summary is coupled to: `R`, the free parameters outside `P`
# that every subject reads, and per member (flat index) its subject's own
# sampled TI predictor values (`TIMissingRecipe`). A subject's score is exactly
# zero at another subject's values, so a coupling to them is a zero column: on
# the reanalysis (8,446 members, 2,803 sampled values) every member carried
# 2,860 columns where it read 62 and its own, about 1.5 GB a matrix of `G` and
# of the refit's sums, read at every density evaluation.
function _jmap_layout(sampler::CTSEMSampler, cross::Bool)
    laplace = sampler.laplace
    spec = laplace.spec
    nv = length(_laplace_extend(laplace, zeros(sampler.npar)))
    P = sort(unique(reduce(vcat, [Vector{Int}(level.re_index) for level in spec.levels];
        init=Int[])))
    row = zeros(Int, nv)
    for (j, p) in enumerate(P)
        row[p] = j
    end
    nflat = length(sampler.flat_unit)
    own = [Int[] for _ in 1:nflat]
    R = Int[]
    if cross
        sampled = falses(nv)
        for j in laplace.objective.ti_missing_parameter
            sampled[j] = true
        end
        R = [j for j in 1:sampler.npar if row[j] == 0 && !sampled[j]]
        for s in 1:nflat
            U = sampler.flat_unit[s]
            i = laplace.units.members[U][sampler.flat_member[s]]
            tip = laplace.objective.subject_objectives[i].tipreds
            tip isa TIMissingRecipe || continue
            own[s] = [j for j in tip.parameter_index if j <= sampler.npar && row[j] == 0]
        end
    end
    members = [Int[] for _ in 1:sampler.nunits]
    for s in eachindex(sampler.flat_unit)
        sampler.udims[sampler.flat_unit[s]] > 0 && push!(members[sampler.flat_unit[s]], s)
    end
    return P, row, R, own, members
end

# Member s's J_s, |P| by its unit's dimension, from the levels' roots `Ls`.
function _jmap_jacobian!(J::AbstractMatrix{T}, m::CTSEMJointMap, Ls, s::Int) where {T}
    sampler = m.sampler
    laplace = sampler.laplace
    spec = laplace.spec
    U = sampler.flat_unit[s]
    offsets = laplace.units.offsets[U][sampler.flat_member[s]]
    fill!(J, zero(T))
    @inbounds for l in eachindex(spec.levels)
        level = spec.levels[l]
        k = nrandomeffects(level)
        r = nlatent(level)
        (k == 0 || r == 0) && continue
        base = offsets[l]
        L = Ls[l]
        for p in 1:k
            i = m.row[level.re_index[p]]
            for q in 1:r
                J[i, base + q] += L[p, q]
            end
        end
    end
    return J
end

# Member s's linear term `h_s - Lam_s mu - G_s shift_s` at row `a`, where its
# shift is `shift` (theta[R] less its reference) then its own values less
# theirs, read from the extended theta `th`.
@inline function _jmap_lin(m::CTSEMJointMap, s::Int, a::Int, mu, shift, th)
    Lam = m.Lam[s]
    acc = m.h[s][a]
    nP = length(m.P)
    @inbounds for b in 1:nP
        acc -= Lam[a, b] * mu[b]
    end
    G = m.G[s]
    nR = length(shift)
    @inbounds for b in 1:nR
        acc -= G[a, b] * shift[b]
    end
    own = m.own[s]
    @inbounds for j in eachindex(own)
        acc -= G[a, nR + j] * (th[own[j]] - m.thref[own[j]])
    end
    return acc
end

# Unit U's conditional given theta for the members' summaries: Q_U factored
# (`_JMapUnitFactor`) and the mean m_U. `Ls`, `mu = theta[P]`, `shift =
# theta[R] - thref[R]` and the extended theta `th` at theta. Lock-free kernels
# throughout: it runs on every leapfrog step of chains that run at once. A unit
# of nested blocks -- persons in a study -- is built and factored on its blocks
# (`_jmap_unit_blocked`); a unit of one block in place (`_ctsem_cholesky`,
# upper).
function _jmap_unit(m::CTSEMJointMap, Ls, mu::AbstractVector{T}, shift::AbstractVector,
    th::AbstractVector, U::Int) where {T}
    blocks = m.sampler.laplace.units.blocks[U]
    _JMAP_BLOCKS[] && length(blocks) > 1 &&
        return _jmap_unit_blocked(m, Ls, mu, shift, th, U, blocks)
    d = m.sampler.udims[U]
    nP = length(m.P)
    Q = Matrix{T}(I, d, d)
    c = zeros(T, d)
    J = zeros(T, nP, d)
    LJ = zeros(T, nP, d)
    lin = zeros(T, nP)
    for s in m.members[U]
        _jmap_jacobian!(J, m, Ls, s)
        Lam = m.Lam[s]
        _ctsem_mul!(LJ, Lam, J)
        _ctsem_mulTN!(Q, J, LJ, true, true)
        @inbounds for a in 1:nP
            lin[a] = _jmap_lin(m, s, a, mu, shift, th)
        end
        @inbounds for q in 1:d, a in 1:nP
            c[q] += J[a, q] * lin[a]
        end
    end
    F = _ctsem_cholesky(Q, d)
    F.ok || throw(DomainError(U, "a unit's conditional precision did not factor"))
    return _JMapUnitFactor(F), F \ c
end

"""Whether the map builds a nested unit's `Q_U` from its blocks, or densely."""
const _JMAP_BLOCKS = Ref(true)

"""
    ctsem_set_map_blocks!(on)

Build a nested unit's conditional precision in the learnt map from the unit's
blocks (`true`, the default), or densely (`false`, the oracle): the same
precision and mean, its root differing by a rotation, at the unit's width
squared in storage and cubed a leapfrog step. Returns the previous setting.
"""
function ctsem_set_map_blocks!(on::Bool)
    previous = _JMAP_BLOCKS[]
    _JMAP_BLOCKS[] = on
    return previous
end
export ctsem_set_map_blocks!

"""
A unit's conditional precision `Q_U` factored as the map's root: densely, `Q_U
= U'U` and the root `U` (`dense`), or for a unit of nested blocks from its
block elimination, `Q_U = K K'` and the root `K'` (`factors`, `coupling`,
`blocks`; `_laplace_block_draw`). Either root makes the change of variables
exact; they differ by a rotation of the unit's latent coordinates.
"""
struct _JMapUnitFactor{T}
    dense::CTSEMCholesky{T,Matrix{T}}
    factors::Vector{CTSEMCholesky{T,Matrix{T}}}
    coupling::Vector{Vector{Matrix{T}}}
    blocks::Vector{CTSEMLaplaceBlock}
end
_JMapUnitFactor(F::CTSEMCholesky{T,Matrix{T}}) where {T} = _JMapUnitFactor{T}(F,
    CTSEMCholesky{T,Matrix{T}}[], Vector{Matrix{T}}[], CTSEMLaplaceBlock[])
_JMapUnitFactor(factors::Vector{CTSEMCholesky{T,Matrix{T}}},
    coupling::Vector{Vector{Matrix{T}}}, blocks::Vector{CTSEMLaplaceBlock}) where {T} =
    _JMapUnitFactor{T}(CTSEMCholesky(zeros(T, 0, 0), 0, true), factors, coupling, blocks)
_jmap_blocked(F::_JMapUnitFactor) = !isempty(F.factors)

# The root's algebra: `R^-1 b`, `R^-T b`, `R b` and `log det R`, for either root.
_jmap_usolve(F::_JMapUnitFactor, b::AbstractVector) = _jmap_blocked(F) ?
    _laplace_block_draw(F.factors, F.coupling, F.blocks, b) : _jmap_usolve(F.dense, b)
_jmap_utsolve(F::_JMapUnitFactor, b::AbstractVector) = _jmap_blocked(F) ?
    _laplace_block_lsolve(F.factors, F.coupling, F.blocks, b) : _jmap_utsolve(F.dense, b)
_jmap_umul(F::_JMapUnitFactor, b::AbstractVector) = _jmap_blocked(F) ?
    _laplace_block_rmul(F.factors, F.coupling, F.blocks, b) : _jmap_umul(F.dense, b)
function _jmap_halflogdet(F::_JMapUnitFactor{T}) where {T}
    _jmap_blocked(F) && return _laplace_block_halflogdet(F.factors, F.blocks)
    acc = zero(T)
    @inbounds for i in 1:F.dense.d
        acc += log(F.dense.U[i, i])
    end
    return acc
end

"""A unit's blocks by their offset in its coordinates."""
_jmap_blockat(blocks::Vector{CTSEMLaplaceBlock}) =
    Dict{Int,Int}(b.offset => t for (t, b) in enumerate(blocks))

"""
Member `s`'s chain of blocks in unit `U`, innermost first: `(level, block,
column)` for each level it has coordinates at, `column` where that block starts
in the chain's own columns; and the chain's width. Each block after the first
is an ancestor of every block before it.
"""
function _jmap_member_chain(m::CTSEMJointMap, U::Int, s::Int,
    blocks::Vector{CTSEMLaplaceBlock}, blockat::Dict{Int,Int})
    laplace = m.sampler.laplace
    offsets = laplace.units.offsets[U][m.sampler.flat_member[s]]
    chain = Tuple{Int,Int,Int}[]
    col = 0
    for (l, level) in enumerate(laplace.spec.levels)
        (nrandomeffects(level) == 0 || nlatent(level) == 0) && continue
        b = blockat[offsets[l]]
        push!(chain, (l, b, col))
        col += blocks[b].size
    end
    return chain, col
end

"""Member `s`'s `J_s` on its chain's columns, as `_jmap_jacobian!` lays it on
the unit's."""
function _jmap_chain_jacobian!(J::AbstractMatrix{T}, m::CTSEMJointMap, Ls,
    chain::Vector{Tuple{Int,Int,Int}}) where {T}
    spec = m.sampler.laplace.spec
    fill!(J, zero(T))
    @inbounds for (l, _, col) in chain
        level = spec.levels[l]
        L = Ls[l]
        for p in 1:nrandomeffects(level)
            i = m.row[level.re_index[p]]
            for q in 1:nlatent(level)
                J[i, col + q] += L[p, q]
            end
        end
    end
    return J
end

"""Where block `e` sits in block `c`'s chain, `c` then its ancestors: 1 for `c`
itself, `nothing` where `e` is neither."""
function _jmap_chain_slot(blocks::Vector{CTSEMLaplaceBlock}, c::Int, e::Int)
    c == e && return 1
    t = findfirst(==(e), blocks[c].ancestors)
    return t === nothing ? nothing : t + 1
end

# Unit U's conditional for a unit of nested blocks: `Q_U` in the unit's block
# storage, each member adding to its own chain's diagonal blocks and couplings,
# factored by the block elimination, its mean by a block solve. Storage and
# work are linear in the members, where the dense build was the width squared
# and its factor the width cubed, at every leapfrog step.
function _jmap_unit_blocked(m::CTSEMJointMap, Ls, mu::AbstractVector{T},
    shift::AbstractVector, th::AbstractVector, U::Int,
    blocks::Vector{CTSEMLaplaceBlock}) where {T}
    nP = length(m.P)
    Q = CTSEMBlockMatrix(T, blocks)
    for D in Q.diag
        for i in axes(D, 1)
            D[i, i] = one(T)
        end
    end
    c = zeros(T, m.sampler.udims[U])
    blockat = _jmap_blockat(blocks)
    lin = zeros(T, nP)
    for s in m.members[U]
        chain, nc = _jmap_member_chain(m, U, s, blocks, blockat)
        Jc = zeros(T, nP, nc)
        _jmap_chain_jacobian!(Jc, m, Ls, chain)
        LJ = zeros(T, nP, nc)
        _ctsem_mul!(LJ, m.Lam[s], Jc)
        @inbounds for a in 1:nP
            lin[a] = _jmap_lin(m, s, a, mu, shift, th)
        end
        for k1 in eachindex(chain)
            _, b1, c1 = chain[k1]
            r1 = blocks[b1].size
            o1 = blocks[b1].offset
            J1 = view(Jc, :, (c1 + 1):(c1 + r1))
            @inbounds for q in 1:r1, a in 1:nP
                c[o1 + q] += J1[a, q] * lin[a]
            end
            _ctsem_mulTN!(Q.diag[b1], J1, view(LJ, :, (c1 + 1):(c1 + r1)), true, true)
            for k2 in (k1 + 1):length(chain)
                _, b2, c2 = chain[k2]
                t = findfirst(==(b2), blocks[b1].ancestors)::Int
                _ctsem_mulTN!(Q.coupling[b1][t], J1,
                    view(LJ, :, (c2 + 1):(c2 + blocks[b2].size)), true, true)
            end
        end
    end
    ok, _, factors, coupling = _laplace_block_factor(Q, blocks)
    ok || throw(DomainError(U, "a unit's conditional precision did not factor"))
    return _JMapUnitFactor(factors, coupling, blocks),
        _laplace_block_solve(factors, coupling, blocks, c)
end

"""
Murray's `P` (`_jmap_unit_adjoint!`) on blocks `a` by `a2`, in the block
elimination's order -- block, then within it -- which is the order of the
lower factor `K`: off the diagonal the later coordinate's `z` times the
earlier's `w`, halved and negated; on it `-(z_i w_i + 1) / 2`.
"""
function _jmap_murray_block(z::Vector{Float64}, w::Vector{Float64},
    blocks::Vector{CTSEMLaplaceBlock}, a::Int, a2::Int)
    oa, ka = blocks[a].offset, blocks[a].size
    ob, kb = blocks[a2].offset, blocks[a2].size
    P = Matrix{Float64}(undef, ka, kb)
    @inbounds for j in 1:kb, i in 1:ka
        ii, jj = oa + i, ob + j
        P[i, j] = if a == a2 && i == j
            -(z[ii] * w[ii] + 1) / 2
        elseif a > a2 || (a == a2 && i > j)
            -z[ii] * w[jj] / 2
        else
            -z[jj] * w[ii] / 2
        end
    end
    return P
end

# Unit U's reverse pass on its blocks: `_jmap_unit_adjoint!`'s algebra with the
# root `K'` of the block elimination, which is the Cholesky factor of `Q` in the
# elimination's order, so Murray's adjoint holds there. `X = K^-T` has a block
# at `(c, a)` only for `a` in `c`'s chain, and `Q`, so its gradient `S`, is read
# only on the pattern -- each block with itself and its ancestors -- whose
# entries need `X` and `P` on chains alone. Each member then takes `S` on its
# own chain, as the dense pass takes it on the unit.
function _jmap_unit_adjoint_blocked!(work, m::CTSEMJointMap, Ls, mu,
    shift, th, U::Int, F::_JMapUnitFactor{Float64}, u::Vector{Float64},
    g::Vector{Float64}, z::AbstractVector; bar=nothing)
    sampler = m.sampler
    spec = sampler.laplace.spec
    blocks, factors, coupling = F.blocks, F.factors, F.coupling
    nb = length(blocks)
    nP = length(m.P)
    nR = length(m.R)
    coupled = !isempty(work.Rbar)
    zv = collect(Float64, z)
    y = _laplace_block_draw(factors, coupling, blocks, zv)
    w = _laplace_block_lsolve(factors, coupling, blocks, g)
    v = _laplace_block_draw(factors, coupling, blocks, w)
    mean = u .- y
    part(x, c) = view(x, (blocks[c].offset + 1):(blocks[c].offset + blocks[c].size))
    # X's blocks along each chain, outermost block first: `X[c][1] = U_c^-1`,
    # and at the chain's k-th ancestor `-D_c^-1` of the couplings times the
    # ancestors' own blocks there.
    X = Vector{Vector{Matrix{Float64}}}(undef, nb)
    for c in nb:-1:1
        anc = blocks[c].ancestors
        Xc = Vector{Matrix{Float64}}(undef, 1 + length(anc))
        Xc[1] = _ctsem_cholesky_uinv(factors[c])
        for (k, a) in enumerate(anc)
            acc = zeros(blocks[c].size, blocks[a].size)
            for (t, at) in enumerate(anc)
                slot = _jmap_chain_slot(blocks, at, a)
                slot === nothing && continue
                acc .+= coupling[c][t] * X[at][slot]
            end
            Xc[k + 1] = -(factors[c] \ acc)
        end
        X[c] = Xc
    end
    # S on the pattern: `S[c][k]` at block c and its chain's k-th block.
    S = Vector{Vector{Matrix{Float64}}}(undef, nb)
    for c in 1:nb
        chc = vcat(c, blocks[c].ancestors)
        Sc = Vector{Matrix{Float64}}(undef, length(chc))
        for (k, e) in enumerate(chc)
            che = vcat(e, blocks[e].ancestors)
            acc = zeros(blocks[c].size, blocks[e].size)
            for (i1, a) in enumerate(chc), (i2, a2) in enumerate(che)
                acc .+= X[c][i1] * _jmap_murray_block(zv, w, blocks, a, a2) *
                    transpose(X[e][i2])
            end
            vc, ve, mc, me = part(v, c), part(v, e), part(mean, c), part(mean, e)
            @inbounds for j in axes(acc, 2), i in axes(acc, 1)
                acc[i, j] -= (vc[i] * me[j] + mc[i] * ve[j]) / 2
            end
            Sc[k] = acc
        end
        S[c] = Sc
    end
    lin = work.lin
    linb = work.linb
    blockat = _jmap_blockat(blocks)
    for s in m.members[U]
        chain, nc = _jmap_member_chain(m, U, s, blocks, blockat)
        Jc = zeros(nP, nc)
        _jmap_chain_jacobian!(Jc, m, Ls, chain)
        Lam = m.Lam[s]
        LJ = zeros(nP, nc)
        _ctsem_mul!(LJ, Lam, Jc)
        Sch = zeros(nc, nc)
        vch = zeros(nc)
        for (k1, (_, b1, c1)) in enumerate(chain)
            r1 = blocks[b1].size
            vch[(c1 + 1):(c1 + r1)] .= part(v, b1)
            for (k2, (_, b2, c2)) in enumerate(chain)
                cols = (c2 + 1):(c2 + blocks[b2].size)
                if k2 >= k1
                    Sch[(c1 + 1):(c1 + r1), cols] .= S[b1][_jmap_chain_slot(blocks, b1, b2)::Int]
                else
                    Sch[(c1 + 1):(c1 + r1), cols] .=
                        transpose(S[b2][_jmap_chain_slot(blocks, b2, b1)::Int])
                end
            end
        end
        @inbounds for a in 1:nP
            lin[a] = _jmap_lin(m, s, a, mu, shift, th)
            t = 0.0
            for q in 1:nc
                t += Jc[a, q] * vch[q]
            end
            linb[a] = t
        end
        _jmap_bar_record!(bar, s, Jc, Sch, linb, mu)
        Jb = zeros(nP, nc)
        _ctsem_mul!(Jb, LJ, Sch, 2.0, false)
        @inbounds for q in 1:nc, a in 1:nP
            Jb[a, q] += lin[a] * vch[q]
        end
        @inbounds for a in 1:nP
            acc = 0.0
            for b in 1:nP
                acc += Lam[a, b] * linb[b]
            end
            work.mubar[a] -= acc
        end
        if coupled
            G = m.G[s]
            own = m.own[s]
            @inbounds for b in 1:(nR + length(own))
                acc = 0.0
                for a in 1:nP
                    acc += G[a, b] * linb[a]
                end
                work.Rbar[b <= nR ? m.R[b] : own[b - nR]] -= acc
            end
        end
        # The roots' cotangents, where `_jmap_chain_jacobian!` placed each entry.
        @inbounds for (l, _, col) in chain
            level = spec.levels[l]
            Lb = work.Lbar[l]
            for p in 1:nrandomeffects(level)
                i = m.row[level.re_index[p]]
                for q in 1:nlatent(level)
                    Lb[p, q] += Jb[i, col + q]
                end
            end
        end
    end
    return work
end

# `U \ b` and `U' \ b` for a factor's upper triangle.
function _jmap_usolve(F::CTSEMCholesky, b::AbstractVector)
    U = F.U
    d = F.d
    x = Vector{promote_type(eltype(U), eltype(b))}(undef, d)
    @inbounds for i in d:-1:1
        t = b[i]
        for k in (i + 1):d
            t -= U[i, k] * x[k]
        end
        x[i] = t / U[i, i]
    end
    return x
end

function _jmap_utsolve(F::CTSEMCholesky, b::AbstractVector)
    U = F.U
    d = F.d
    x = Vector{promote_type(eltype(U), eltype(b))}(undef, d)
    @inbounds for i in 1:d
        t = b[i]
        for k in 1:(i - 1)
            t -= U[k, i] * x[k]
        end
        x[i] = t / U[i, i]
    end
    return x
end

function _jmap_umul(F::CTSEMCholesky, b::AbstractVector)
    U = F.U
    d = F.d
    y = Vector{promote_type(eltype(U), eltype(b))}(undef, d)
    @inbounds for i in 1:d
        t = zero(eltype(y))
        for k in i:d
            t += U[i, k] * b[k]
        end
        y[i] = t
    end
    return y
end

# `U' b` for a factor's upper triangle: the unit's precision times its
# coordinates, `Q (u - m) = R' z`, which the start density's gradient reads
# (`_jmap_start_logdensity!`).
function _jmap_utmul(F::CTSEMCholesky, b::AbstractVector)
    U = F.U
    d = F.d
    y = Vector{promote_type(eltype(U), eltype(b))}(undef, d)
    @inbounds for i in 1:d
        t = zero(eltype(y))
        for k in 1:i
            t += U[k, i] * b[k]
        end
        y[i] = t
    end
    return y
end

"""`R' b` for either root (`_JMapUnitFactor`): for a unit of nested blocks
`K b`, the transpose of `_laplace_block_rmul`'s `K' b`."""
_jmap_utmul(F::_JMapUnitFactor, b::AbstractVector) = _jmap_blocked(F) ?
    _jmap_block_kmul(F.factors, F.coupling, F.blocks, b) : _jmap_utmul(F.dense, b)

"""
`K b` for `M = K K'` (`_laplace_block_draw`), the transpose of
`_laplace_block_rmul`'s `K' x = blockdiag(U_b) Lbar' x`: each block's lower
factor `U_c'` applied to its own part, which is that block's entry and, through
its pivot's inverse and its couplings, its ancestors'.
"""
function _jmap_block_kmul(factors, coupling, blocks::Vector{CTSEMLaplaceBlock},
    b::AbstractVector)
    nb = length(blocks)
    T = promote_type(eltype(factors[1].U), eltype(b))
    out = [zeros(T, blocks[c].size) for c in 1:nb]
    for c in 1:nb
        o, k = blocks[c].offset, blocks[c].size
        R = factors[c].U
        w = zeros(T, k)
        @inbounds for i in 1:k
            s = zero(T)
            for j in 1:i
                s += R[j, i] * b[o + j]
            end
            w[i] = s
        end
        out[c] .+= w
        ancestors = blocks[c].ancestors
        isempty(ancestors) && continue
        v = factors[c] \ w
        for (s, a) in enumerate(ancestors)
            out[a] .+= transpose(coupling[c][s]) * v
        end
    end
    return _laplace_block_gather(out, blocks, T)
end

"""
    _JMapPlaced

A unit of one block placed at theta (`_jmap_place`): its effects are
`u[cols] = centre + S z[cols]` on the columns its data reach and `z` on the
rest, where only the prior's normal reads them. `centre` is the unit's mode
given theta, `M` the unclipped precision there, and `S = U^-1`, `logdetscale`,
`clipped`, `vectors` and `values` its clipped scale (`_quadrature_scale`),
which the gradient reads as the refined fit reads a rule's
(`_placed_leaf_gradient!`). `u` is the unit's vector with its reached columns
at the centre.
"""
struct _JMapPlaced
    cols::Vector{Int}
    u::Vector{Float64}
    centre::Vector{Float64}
    M::Matrix{Float64}
    S::Matrix{Float64}
    U::Matrix{Float64}
    logdetscale::Float64
    clipped::Bool
    vectors::Matrix{Float64}
    values::Vector{Float64}
end

"""Whether a unit is placed on a placed map: a unit of one block. A nested
unit keeps its members' summaries."""
_jmap_placeable(m::CTSEMJointMap, U::Int) =
    m.placed && length(m.sampler.laplace.units.blocks[U]) == 1

"""
    _jmap_place(m, Ls, mu, shift, th, U, aws)

Unit `U` placed at theta: its mode given theta and its precision there, by the
leaf rule's Newton (`_quadrature_leaf_rule!`) from the summaries' mean
(`_jmap_unit`), and where that stops short of a stationary point, the inner
solve's Newton (`_laplace_newton_unit_mode`) from there first. The start is a
function of theta and the map, so the placement is too, and the change of
variables is exact for any centre and scale that are; the implicit function
theorem, which the gradient takes the centre's derivative by, holds only at
the stationary point. `nothing` where neither reaches one.

The summaries are fixed in the members' raw effects, so where the data inform
an effect through what other parameters make of it -- a person's intercept,
whose data pin intercept over drift -- the unit's conditional moves with theta
and the summaries cannot follow: on a 200-person stand-in for the hc-wellbeing
life satisfaction model the units' latent sum of squares swung with sd 197-878
against a normal's 28. Placed, it held 27.5-29.2, and the map gave 19 times the
effective draws a minute at 12 times the cost a gradient
(`review/SAMPLING-map-scale-funnel-2026-12-02.md`). A centre a fixed number of
Newton steps from the summaries' is no saving: short of the mode the gradient
is not the density's, and NUTS's step collapsed.
"""
function _jmap_place(m::CTSEMJointMap, Ls, mu, shift, th::Vector{Float64}, U::Int, aws)
    laplace = m.sampler.laplace
    cols = collect(Int, _laplace_block_columns(laplace, U, 1))
    k = length(cols)
    _, guess = _jmap_unit(m, Ls, mu, shift, th, U)
    u = collect(Float64, guess)
    if k == 0
        return _JMapPlaced(cols, u, Float64[], zeros(0, 0), zeros(0, 0), zeros(0, 0), 0.0,
            false, zeros(0, 0), Float64[])
    end
    stationary(lr) = lr.ok && (lr.gradmax <= _PLACED_STATIONARY || lr.stationary)
    lr = _quadrature_leaf_rule!(laplace, U, th, Ls, 1, u, aws; start=u[cols])
    if !stationary(lr)
        held = _laplace_newton_unit_mode(laplace, U, th, Ls, aws, u)
        (held.converged && isfinite(held.value)) || return nothing
        u = collect(Float64, held.u)
        lr = _quadrature_leaf_rule!(laplace, U, th, Ls, 1, u, aws; start=u[cols])
        stationary(lr) || return nothing
    end
    sc = lr.sc
    @inbounds for (t, c) in enumerate(cols)
        u[c] = lr.centre[t]
    end
    return _JMapPlaced(cols, u, collect(Float64, lr.centre), Matrix{Float64}(lr.precision),
        Matrix{Float64}(sc.S), Matrix{Float64}(sc.U), Float64(sc.logdetscale), sc.clipped,
        Matrix{Float64}(sc.vectors), collect(Float64, sc.values))
end

"""The effects of placed unit `p` at latent `z`, the unit's own coordinates."""
function _jmap_placed_effects(p::_JMapPlaced, z::AbstractVector)
    u = collect(Float64, z)
    isempty(p.cols) && return u
    y = Float64[z[c] for c in p.cols]
    sy = zeros(length(y))
    _ctsem_mulvec!(sy, p.S, y)
    @inbounds for (t, c) in enumerate(p.cols)
        u[c] = p.centre[t] + sy[t]
    end
    return u
end

"""Placed unit `p`'s latent coordinates at its effects `u`: `U (u - centre)`
on the reached columns (`U = S^-1`), `u` on the rest."""
function _jmap_placed_latent(p::_JMapPlaced, u::AbstractVector)
    z = collect(Float64, u)
    isempty(p.cols) && return z
    dz = Float64[u[c] for c in p.cols] .- p.centre
    y = zeros(length(dz))
    _ctsem_mulvec!(y, p.U, dz)
    @inbounds for (t, c) in enumerate(p.cols)
        z[c] = y[t]
    end
    return z
end

"""The gradient in placed unit `p`'s latent coordinates from the joint's in its
effects `gu`: `S' gu` on the reached columns, `gu` on the rest."""
function _jmap_placed_gradient(p::_JMapPlaced, gu::Vector{Float64})
    gz = copy(gu)
    isempty(p.cols) && return gz
    a = Float64[gu[c] for c in p.cols]
    sa = _ctsem_mulTvec!(zeros(length(a)), p.S, a)
    @inbounds for (t, c) in enumerate(p.cols)
        gz[c] = sa[t]
    end
    return gz
end

################################################################################
# The members' summaries at theta
################################################################################

"""`m` with the summaries `Lam`, `h` and `G` and nothing that moves them with
theta: the map at one theta, which the units' kernels read (`_jmap_at`). The
scale is left out too; the forward pass reads it from the map itself
(`_jmap_scaled`)."""
_jmap_fixed(m::CTSEMJointMap; Lam=m.Lam, h=m.h, G=m.G) =
    _jmap_with(m; Lam=Lam, h=h, G=G, cells=nothing, fns=nothing, scale=nothing)

"""
    _jmap_at(m, theta)

The map at theta: each member's summary there (this file's header), its learnt
function of theta (`_jmap_fns_at!`), with no coupling, or its fixed summary
with its linear term moved through its cells (`_jmap_cells_at!`), as a map
with fixed summaries (`_jmap_fixed`). Also returns the tape the reverse pass
reads (`_JMapAt`): `m` and `nothing` where no summary moves with theta but by
its line. The map's own vectors are copied before an entry is replaced.
"""
function _jmap_at(m::CTSEMJointMap, theta::AbstractVector)
    (m.fns === nothing && m.cells === nothing) && return m, nothing
    Lam = m.Lam
    G = m.G
    h = copy(m.h)
    fnat = nothing
    if m.fns !== nothing
        Lam = copy(m.Lam)
        G = copy(m.G)
        fnat = _jmap_fns_at!(Lam, h, G, m, theta)
    end
    cellat = m.cells === nothing ? nothing : _jmap_cells_at!(h, m, theta)
    return _jmap_fixed(m; Lam=Lam, h=h, G=G), _JMapAt(fnat, cellat)
end

"""The store for the cotangents of `m`'s summaries that move with theta
(`_JMapSummaryBar`), `nothing` where none does. Members with neither share one
empty matrix and vector, which nothing writes."""
function _jmap_summary_bar(m::CTSEMJointMap)
    (m.fns === nothing && m.cells === nothing) && return nothing
    nP = length(m.P)
    nflat = length(m.G)
    noL = zeros(0, 0)
    noh = Float64[]
    L = Vector{Matrix{Float64}}(undef, nflat)
    h = Vector{Vector{Float64}}(undef, nflat)
    for s in 1:nflat
        learnt = _jmap_learnt(m, s)
        L[s] = learnt ? zeros(nP, nP) : noL
        h[s] = (learnt || (m.cells !== nothing && m.cells[s] !== nothing)) ? zeros(nP) : noh
    end
    return _JMapSummaryBar(L, h)
end

# Member `s`'s cotangents, recorded by the units' reverse pass where its summary
# moves with theta: from `lin = h - Lam mu - G shift` its linear term takes
# `linb`, and where the summary is learnt, from `Q += J' Lam J` and `lin` its
# curvature takes `J S J' - linb mu'`.
_jmap_bar_record!(::Nothing, s, J, S, linb, mu) = nothing
function _jmap_bar_record!(bar::_JMapSummaryBar, s::Int, J, S, linb, mu)
    hb = bar.h[s]
    isempty(hb) && return nothing
    @inbounds for a in eachindex(hb)
        hb[a] = linb[a]
    end
    Lb = bar.L[s]
    isempty(Lb) && return nothing
    nP, d = size(J)
    JS = zeros(nP, d)
    _ctsem_mul!(JS, J, S)
    _ctsem_mulNT!(Lb, JS, J)
    @inbounds for c in 1:nP, a in 1:nP
        Lb[a, c] -= linb[a] * mu[c]
    end
    return nothing
end

"""The cotangents the units' reverse pass recorded (`bar`) carried back through
the members' summaries at theta (`at`, `_jmap_at`) to theta, added into
`gtheta`: the learnt functions' (`_jmap_fns_pullback!`) and the cells'
(`_jmap_cells_pullback!`)."""
function _jmap_at_pullback!(gtheta::Vector{Float64}, m::CTSEMJointMap,
    theta::AbstractVector, at::_JMapAt, bar::_JMapSummaryBar)
    at.fn === nothing || _jmap_fns_pullback!(gtheta, m, theta, at.fn, bar)
    at.cells === nothing || _jmap_cells_pullback!(gtheta, m, at.cells, bar)
    return gtheta
end

################################################################################
# The map's forward and reverse passes
################################################################################

"""
    _jmap_effects(m, theta, zt)

Every unit's effects at theta for its own coordinates `zt` (under the scale,
`_jmap_scaled`) on a map with fixed summaries (`_jmap_at`), the map's log
Jacobian in the units, each unit's factor, and on a placed map each placed
unit's placement (`_JMapPlaced`; `nothing` for a unit on its summaries, whose
factor is the one read). Units are independent, so they run on the pool
(`_laplace_partition`), each writing its own entries; the log Jacobian is
summed over units in their order after the join, so it does not depend on how
the units were split. A unit whose conditional precision does not factor is a
`DomainError`, as it was before the split.
"""
function _jmap_effects(m::CTSEMJointMap, theta::AbstractVector{T},
    zt::AbstractVector) where {T}
    sampler = m.sampler
    laplace = sampler.laplace
    th = _laplace_extend(laplace, theta)
    Ls = _laplace_popchols(th, laplace.spec)
    mu = th[m.P]
    shift = th[m.R] .- m.thref[m.R]
    nunits = sampler.nunits
    us = Vector{Vector{T}}(undef, nunits)
    Fs = Vector{_JMapUnitFactor{T}}(undef, nunits)
    pls = Vector{Union{Nothing,_JMapPlaced}}(nothing, nunits)
    ljs = zeros(T, nunits)
    (m.placed && T !== Float64) &&
        throw(ArgumentError("a placed map's effects are evaluated at Float64"))
    ok = _laplace_partition(laplace, nunits) do mine, _w
        aws = m.placed ? _laplace_workspace!(laplace, Float64, length(th)) : nothing
        for U in mine
            d = sampler.udims[U]
            if d == 0
                us[U] = T[]
                Fs[U] = _JMapUnitFactor(CTSEMCholesky(zeros(T, 0, 0), 0, true))
                continue
            end
            if _jmap_placeable(m, U)
                p = try
                    _jmap_place(m, Ls, mu, shift, th, U, aws)
                catch err
                    _ctsem_must_propagate(err) && rethrow()
                    nothing
                end
                p === nothing && return false
                pls[U] = p
                us[U] = _jmap_placed_effects(p, view(zt, _sample_urange(sampler, U)))
                Fs[U] = _JMapUnitFactor(CTSEMCholesky(zeros(T, 0, 0), 0, true))
                ljs[U] = p.logdetscale
                continue
            end
            unit = try
                _jmap_unit(m, Ls, mu, shift, th, U)
            catch err
                _ctsem_must_propagate(err) && rethrow()
                nothing
            end
            unit === nothing && return false
            F, mean = unit
            us[U] = mean .+ _jmap_usolve(F, view(zt, _sample_urange(sampler, U)))
            Fs[U] = F
            ljs[U] = -_jmap_halflogdet(F)
        end
        return true
    end
    ok || throw(DomainError(theta, "a unit's conditional precision did not factor"))
    logjac = zero(T)
    for k in 1:nunits
        logjac += ljs[k]
    end
    return us, logjac, Fs, pls
end

"""
    _jmap_forward(m, xt)

The map's forward pass at latent `xt` (this file's header): theta, the map at
theta with fixed summaries (`mt`) and its tape (`at`, `_jmap_at`), the units'
own coordinates under the scale (`zt`) and its exponent (`e`, 0 without one,
`_jmap_scaled`), and each unit's effects, factor and placement
(`_jmap_effects`). The log Jacobian, less `log det Ct`, is returned in its
parts: theta's triangular map's (`ltheta`), the units' factors' and
placements' (`lunits`) and the scale's (`lscale`, `D e / 2`).
"""
function _jmap_forward(m::CTSEMJointMap, xt::AbstractVector)
    theta, ltheta = _jmap_theta(m, view(xt, 1:m.npar))
    mt, at = _jmap_at(m, theta)
    zt, e = _jmap_scaled(m, theta, xt)
    us, lunits, Fs, pls = _jmap_effects(mt, theta, zt)
    lscale = m.scale === nothing ? 0.0 : sum(m.sampler.udims; init=0) * e / 2
    return (theta=theta, mt=mt, at=at, zt=zt, e=e, us=us, Fs=Fs, pls=pls, ltheta=ltheta,
        lunits=lunits, lscale=lscale)
end

"""The joint sampler's vector at `theta` and the units' effects `us`, into
`x`. The drawn states' innovations, standard normal in the joint density, are
their own latent coordinates, read from `xt`."""
function _jmap_joint!(x::AbstractVector, sampler::CTSEMSampler, theta::AbstractVector,
    us::AbstractVector, xt::AbstractVector)
    x[1:length(theta)] .= theta
    for U in 1:sampler.nunits
        r = _sample_urange(sampler, U)
        isempty(r) || (x[r] .= us[U])
    end
    s = _sample_srange(sampler)
    isempty(s) || (x[s] .= view(xt, s))
    return x
end

"""
    _jmap_reverse!(g, m, xt, f, gj)

The latent gradient at `xt` into `g`, the log Jacobian's included, from the
joint density's gradient `gj` at the point the forward pass `f`
(`_jmap_forward`) mapped `xt` to: back through the units' factors and
placements (`_jmap_theta_adjoint!`, `_jmap_placed_theta!`), the members'
summaries at theta (`_jmap_at_pullback!`), the units' scale
(`_jmap_scale_reverse!`) and theta's map (`_jmap_theta_pullback`). False,
with `g` not written, where a placed unit's dependence on theta is not finite,
and where a level's population covariance does not factor for its root's
derivatives. Under `'z'` a covariance rounds to singular far out in a
correlation's raw value, and one that factored for the forward pass can fail
here, where it is factored at a dual type whose arithmetic rounds apart from
LAPACK's. Such a point is outside the support (`_laplace_draw_popchols`), as
where the forward pass stops: a leapfrog that reached one stopped the run on
the exception.
"""
function _jmap_reverse!(g::AbstractVector{Float64}, m::CTSEMJointMap, xt::AbstractVector,
    f, gj::AbstractVector{Float64})
    sampler = m.sampler
    npar = m.npar
    gus = [gj[_sample_urange(sampler, U)] for U in 1:sampler.nunits]
    gtheta = gj[1:npar]
    bar = _jmap_summary_bar(m)
    try
        _jmap_theta_adjoint!(gtheta, f.mt, f.theta, f.zt, gus, f.us, f.Fs; placed=f.pls,
            bar=bar)
    catch err
        _ctsem_must_propagate(err) && rethrow()
        return false
    end
    (f.mt.placed && !_jmap_placed_theta!(gtheta, f.mt, f.theta, f.zt, gus, f.pls)) &&
        return false
    f.at === nothing || _jmap_at_pullback!(gtheta, m, f.theta, f.at, bar::_JMapSummaryBar)
    fill!(g, 0.0)
    for U in 1:sampler.nunits
        r = _sample_urange(sampler, U)
        isempty(r) && continue
        p = f.pls[U]
        g[r] .= p === nothing ? _jmap_utsolve(f.Fs[U], gus[U]) :
            _jmap_placed_gradient(p, gus[U])
    end
    _jmap_scale_reverse!(g, gtheta, m, f.theta, f.zt, f.e)
    s = _sample_srange(sampler)
    isempty(s) || (g[s] .= view(gj, s))
    g[1:npar] .= _jmap_theta_pullback(m, view(xt, 1:npar), gtheta)
    return true
end

"""
    CTSEMJointMapDensity(map, count)

The latent density for NUTS: the joint density at the mapped point plus the
map's log Jacobian, with its gradient through the map. One a chain -- `x` and
`gj` are its scratch -- all counting gradients into `count`.
"""
struct CTSEMJointMapDensity{S}
    map::CTSEMJointMap{S}
    x::Vector{Float64}
    gj::Vector{Float64}
    count::Threads.Atomic{Int}
end
CTSEMJointMapDensity(m::CTSEMJointMap, count::Threads.Atomic{Int}) =
    CTSEMJointMapDensity(m, zeros(m.sampler.ndim), zeros(m.sampler.ndim), count)

"""
    _JMapChains

What the chains of one run carry from stage to stage, whatever map they are
under: the count of gradients taken on either density (`count`), each chain's
density on its coreset (`surrogates`, `nothing` where there are no coresets),
and the units' terms the coreset is fitted to (`terms`, a column a draw, and
their sums, `totals`). `fits` counts the fits, `cost` is what they cost in full
gradients, and `seed` gives each its random folds.
"""
mutable struct _JMapChains{S}
    count::Threads.Atomic{Int}
    surrogates::Union{Nothing,Vector{S}}
    terms::Matrix{Float64}
    totals::Vector{Float64}
    fits::Int
    cost::Float64
    seed::UInt64
end

# Whether latent `xt` maps theta past the random-effect correlation bound
# (sample_nuts.jl): there the wall (`_ctsem_corbound`) is negative. Asked at
# every leapfrog step, so it is a few small factorizations beside the density's
# subject passes. On the race's fixtures nine in ten of the divergent steps
# were past it themselves, deep past, where trajectories that started near a
# correlation the posterior reaches, or anywhere, had crossed it.
_divergence_at_bound(d::CTSEMJointMapDensity, xt::AbstractVector) = _jmap_past_bound(d.map, xt)

"""Whether latent `xt` maps theta under `m` past the correlation bound
(`_divergence_at_bound`): NUTS's density through the map and tempered SMC's moves
on the joint target (`_SMCThroughMap`) ask it."""
function _jmap_past_bound(m::CTSEMJointMap, xt::AbstractVector)
    laplace = m.sampler.laplace
    isempty(laplace.objective.corbound) && return false
    return try
        theta, _ = _jmap_theta(m, view(xt, 1:m.npar))
        _ctsem_corbound(laplace.objective, _laplace_extend(laplace,
            collect(Float64, theta))) < 0
    catch err
        _ctsem_must_propagate(err) && rethrow()
        false
    end
end

(d::CTSEMJointMapDensity)(g::AbstractVector{Float64}, xt::AbstractVector) =
    _jmap_density!(g, d, xt, nothing)

"""`_jmap_forward`, `nothing` where the map cannot place the point."""
function _jmap_try_forward(m::CTSEMJointMap, xt::AbstractVector)
    return try
        _jmap_forward(m, xt)
    catch err
        _ctsem_must_propagate(err) && rethrow()
        nothing
    end
end

"""The latent density at `xt` and its gradient, into `g`: over every unit, or
over a `coreset` of them where the parameters are the whole vector
(sample_map_coreset.jl)."""
function _jmap_density!(g::AbstractVector{Float64}, d::CTSEMJointMapDensity,
    xt::AbstractVector, coreset::Union{Nothing,CTSEMCoreset})
    Threads.atomic_add!(d.count, 1)
    m = d.map
    f = _jmap_try_forward(m, xt)
    if f === nothing
        fill!(g, 0.0)
        return -Inf
    end
    x = _jmap_joint!(d.x, m.sampler, f.theta, f.us, xt)
    v = coreset === nothing ? ctsem_sample_density!(d.gj, m.sampler, x) :
        _sample_filter_density!(d.gj, m.sampler, x, coreset)
    if !(isfinite(v) && _jmap_reverse!(g, m, xt, f, d.gj))
        fill!(g, 0.0)
        return -Inf
    end
    return v + f.lunits + f.ltheta + f.lscale
end

"""
    _jmap_placed_theta!(gtheta, m, theta, xt, gus, pls)

The placed units' dependence on theta at fixed latent z, contracted with the
joint's gradient in the effects `gus`, added into `gtheta`: the refined fit's
placed rule (`_placed_leaf_gradient!`) for a rule of one point, `y` the
point's latent coordinates on the reached columns, `a` the joint's gradient in
the effects there, `B = y a'` and `log|S|` once, the integrand's own theta
gradient left to the joint density's. The units on the pool. Returns whether
every unit's was finite.
"""
function _jmap_placed_theta!(gtheta::Vector{Float64}, m::CTSEMJointMap,
    theta::AbstractVector, xt::AbstractVector, gus::Vector{Vector{Float64}}, pls)
    sampler = m.sampler
    laplace = sampler.laplace
    spec = laplace.spec
    th = _laplace_extend(laplace, collect(Float64, theta))
    Ls = _laplace_popchols(th, spec)
    dL = _laplace_level_chol_derivatives(th, spec)
    nth = length(th)
    total = zeros(nth)
    reduction = ReentrantLock()
    ok = _laplace_partition(laplace, sampler.nunits) do mine, _w
        acc = zeros(nth)
        row = zeros(nth)
        wv = zeros(nth)
        none = zeros(nth)
        for U in mine
            p = pls[U]
            (p === nothing || isempty(p.cols)) && continue
            k = length(p.cols)
            r = _sample_urange(sampler, U)
            a = Float64[gus[U][c] for c in p.cols]
            B = zeros(k, k)
            @inbounds for i in 1:k, q in 1:k
                B[q, i] = xt[r[p.cols[q]]] * a[i]
            end
            fill!(row, 0.0)
            _placed_leaf_gradient!(row, wv, laplace, U, 1, p.u, th, Ls, dL,
                sampler.positions, p.M, p, none, none, a, B, 1.0) || return false
            acc .+= row
        end
        Base.@lock reduction begin
            total .+= acc
        end
        return true
    end
    ok || return false
    @inbounds for t in 1:m.npar
        gtheta[t] += total[t]
    end
    return true
end

# The effects' and the log Jacobian's dependence on theta at fixed latent z,
# contracted with the joint's gradient in the effects `gus`, added into
# `gtheta`: one reverse pass through each unit's factor (`_jmap_unit_adjoint!`),
# the units on the pool, each worker accumulating the cotangents of the levels'
# roots, the effects' means `theta[P]` and the coupling's `theta[R]`, which are
# then carried to theta once: the roots through `_laplace_level_chol_derivatives`
# (the joint density's own derivatives of them), the rest directly. This was 37
# forward-mode passes of every unit on the affect pilot (435 positions a dual of
# 12 lanes), 172 s a gradient against the joint density's 1.1 s
# (`review/PILOT-sampling-and-updating-2026-11-06.md`).
function _jmap_theta_adjoint!(gtheta::Vector{Float64}, m::CTSEMJointMap,
    theta::Vector{Float64}, xt::AbstractVector, gus::Vector{Vector{Float64}},
    us::Vector{Vector{Float64}}, Fs; placed=nothing, bar=nothing)
    sampler = m.sampler
    laplace = sampler.laplace
    spec = laplace.spec
    npar = m.npar
    th = _laplace_extend(laplace, theta)
    Ls = _laplace_popchols(th, spec)
    mu = th[m.P]
    shift = th[m.R] .- m.thref[m.R]
    nP = length(m.P)
    maximum(sampler.udims; init=0) == 0 && return gtheta
    # Dense scratch for the units of one block; a nested unit's pass allocates
    # on its blocks (`_jmap_unit_adjoint_blocked!`).
    dmax = maximum((sampler.udims[U] for U in 1:sampler.nunits
        if !_jmap_blocked(Fs[U])); init=0)
    Lbar = [zeros(size(L)) for L in Ls]
    mubar = zeros(nP)
    # The couplings' cotangent by raw position: `theta[R]` for every member,
    # and each member's own values.
    cbar = zeros(npar)
    coupled = !isempty(m.R) || any(!isempty, m.own)
    reduction = ReentrantLock()
    _laplace_partition(laplace, sampler.nunits) do mine, _w
        work = _JMapAdjointWork(nP, coupled ? npar : 0, dmax, Ls)
        for U in mine
            sampler.udims[U] == 0 && continue
            (placed !== nothing && placed[U] !== nothing) && continue
            _jmap_unit_adjoint!(work, m, Ls, mu, shift, th, U, Fs[U], us[U], gus[U],
                view(xt, _sample_urange(sampler, U)); bar=bar)
        end
        Base.@lock reduction begin
            for l in eachindex(Lbar)
                Lbar[l] .+= work.Lbar[l]
            end
            mubar .+= work.mubar
            coupled && (cbar .+= work.Rbar)
        end
        return true
    end
    @inbounds for a in 1:nP
        p = m.P[a]
        p <= npar && (gtheta[p] += mubar[a])
    end
    coupled && (gtheta .+= cbar)
    dL = _laplace_level_chol_derivatives(th, spec)
    @inbounds for l in eachindex(spec.levels)
        level = spec.levels[l]
        k = nrandomeffects(level)
        r = nlatent(level)
        (k == 0 || r == 0) && continue
        Lb = Lbar[l]
        for (t, j) in enumerate(sampler.positions[l])
            j <= npar || continue
            D = dL[l][t]
            acc = 0.0
            for q in 1:r, p in 1:k
                acc += D[p, q] * Lb[p, q]
            end
            gtheta[j] += acc
        end
    end
    return gtheta
end

# A worker's scratch for `_jmap_unit_adjoint!`, sized for the largest unit, and
# its accumulators: `Rbar` the couplings' cotangent by raw position, as long as
# theta where any member is coupled and empty otherwise.
struct _JMapAdjointWork
    X::Matrix{Float64}
    S::Matrix{Float64}
    XP::Matrix{Float64}
    J::Matrix{Float64}
    LJ::Matrix{Float64}
    Jb::Matrix{Float64}
    y::Vector{Float64}
    w::Vector{Float64}
    v::Vector{Float64}
    mean::Vector{Float64}
    lin::Vector{Float64}
    linb::Vector{Float64}
    Lbar::Vector{Matrix{Float64}}
    mubar::Vector{Float64}
    Rbar::Vector{Float64}
end
_JMapAdjointWork(nP::Int, nR::Int, d::Int, Ls) = _JMapAdjointWork(zeros(d, d), zeros(d, d),
    zeros(d, d), zeros(nP, d), zeros(nP, d), zeros(nP, d), zeros(d), zeros(d), zeros(d),
    zeros(d), zeros(nP), zeros(nP), [zeros(size(L)) for L in Ls], zeros(nP), zeros(nR))

# Unit U's reverse pass. Forward (`_jmap_unit`, `_jmap_effects`):
#
#     Q = I + sum_s J_s' Lam_s J_s,   c = sum_s J_s' lin_s,
#     lin_s = h_s - Lam_s mu - G_s shift,   Q = U'U,
#     u = Q^-1 c + U^-1 z,   logjac = -sum_i log U_ii.
#
# With g the joint's gradient in u, `y = U^-1 z`, `w = U^-T g`, `v = Q^-1 g`,
# `mean = u - y`, and `X = U^-1`, the symmetric gradient in Q is
#
#     S = X P X' - (v mean' + mean v') / 2,
#     P_ij = -(z_max(i,j) w_min(i,j)) / 2 off the diagonal, -(z_i w_i + 1) / 2 on it,
#
# the first term the Cholesky factor's adjoint (Murray 2016) for `g'y` and the
# log Jacobian -- with `L = U'` and `Lbar` lower, `L'Lbar` restricted to its
# lower triangle is `-z w'` there less the identity, since `U y = z` -- and the
# second `g'Q^-1 c`'s. The gradient in c is v. Then per member
# `Jbar_s = 2 Lam_s J_s S + lin_s v'`, `linbar_s = J_s v`, so
# `mubar -= Lam_s linbar_s`, `shiftbar_s -= G_s' linbar_s` (at `R` and the
# member's own positions), and the levels' roots take `Jbar_s` back at the
# positions `_jmap_jacobian!` put them.
function _jmap_unit_adjoint!(work::_JMapAdjointWork, m::CTSEMJointMap, Ls, mu, shift,
    th, U::Int, Fu::_JMapUnitFactor{Float64}, u::Vector{Float64}, g::Vector{Float64},
    z::AbstractVector; bar=nothing)
    _jmap_blocked(Fu) &&
        return _jmap_unit_adjoint_blocked!(work, m, Ls, mu, shift, th, U, Fu, u, g, z;
            bar=bar)
    F = Fu.dense
    sampler = m.sampler
    laplace = sampler.laplace
    spec = laplace.spec
    d = sampler.udims[U]
    nP = length(m.P)
    nR = length(m.R)
    coupled = !isempty(work.Rbar)
    X = view(work.X, 1:d, 1:d)
    S = view(work.S, 1:d, 1:d)
    XP = view(work.XP, 1:d, 1:d)
    J = view(work.J, :, 1:d)
    LJ = view(work.LJ, :, 1:d)
    Jb = view(work.Jb, :, 1:d)
    y = view(work.y, 1:d)
    w = view(work.w, 1:d)
    v = view(work.v, 1:d)
    mean = view(work.mean, 1:d)
    lin = work.lin
    linb = work.linb
    _ctsem_cholesky_uinv!(X, F)
    @inbounds for i in 1:d
        a = 0.0
        b = 0.0
        for k in i:d
            a += X[i, k] * z[k]
        end
        for k in 1:i
            b += X[k, i] * g[k]
        end
        y[i] = a
        w[i] = b
    end
    @inbounds for i in 1:d
        a = 0.0
        for k in i:d
            a += X[i, k] * w[k]
        end
        v[i] = a
        mean[i] = u[i] - y[i]
    end
    # P into S, then XP = X P, then S = XP X' less the mean's term.
    @inbounds for j in 1:d, i in 1:d
        S[i, j] = i == j ? -(z[i] * w[i] + 1) / 2 :
            (i > j ? -z[i] * w[j] / 2 : -z[j] * w[i] / 2)
    end
    _ctsem_mul!(XP, X, S)
    _ctsem_mulNT!(S, XP, X)
    @inbounds for j in 1:d, i in 1:d
        S[i, j] -= (v[i] * mean[j] + mean[i] * v[j]) / 2
    end
    for s in m.members[U]
        _jmap_jacobian!(J, m, Ls, s)
        Lam = m.Lam[s]
        _ctsem_mul!(LJ, Lam, J)
        @inbounds for a in 1:nP
            lin[a] = _jmap_lin(m, s, a, mu, shift, th)
            t = 0.0
            for q in 1:d
                t += J[a, q] * v[q]
            end
            linb[a] = t
        end
        _jmap_bar_record!(bar, s, J, S, linb, mu)
        _ctsem_mul!(Jb, LJ, S, 2.0, false)
        @inbounds for q in 1:d, a in 1:nP
            Jb[a, q] += lin[a] * v[q]
        end
        @inbounds for a in 1:nP
            acc = 0.0
            for b in 1:nP
                acc += Lam[a, b] * linb[b]
            end
            work.mubar[a] -= acc
        end
        if coupled
            G = m.G[s]
            own = m.own[s]
            @inbounds for b in 1:(nR + length(own))
                acc = 0.0
                for a in 1:nP
                    acc += G[a, b] * linb[a]
                end
                work.Rbar[b <= nR ? m.R[b] : own[b - nR]] -= acc
            end
        end
        # The roots' cotangents, where `_jmap_jacobian!` placed each entry.
        offsets = laplace.units.offsets[U][sampler.flat_member[s]]
        @inbounds for l in eachindex(spec.levels)
            level = spec.levels[l]
            k = nrandomeffects(level)
            r = nlatent(level)
            (k == 0 || r == 0) && continue
            base = offsets[l]
            Lb = work.Lbar[l]
            for p in 1:k
                i = m.row[level.re_index[p]]
                for q in 1:r
                    Lb[p, q] += Jb[i, base + q]
                end
            end
        end
    end
    return work
end

"""Latent coordinates of `(theta, effects x)` under `m`: the forward pass
(`_jmap_forward`) undone, its parts in reverse order."""
_jmap_inverse(m::CTSEMJointMap, theta::AbstractVector, x::AbstractVector) =
    _jmap_inverse_parts(m, theta, x).xt

"""
    _jmap_inverse_parts(m, theta, x)

`_jmap_inverse`'s latent coordinates `xt`, and each unit's part of the map's
log Jacobian there (`lunits`, the forward pass's in pieces: `-log det R_U`, or
a placed unit's scale), which a tempered sampler reads at each particle
(sample_smc.jl) without the forward pass's second build of every unit.
"""
function _jmap_inverse_parts(m::CTSEMJointMap, theta::AbstractVector, x::AbstractVector)
    mt, _ = _jmap_at(m, theta)
    sampler = m.sampler
    laplace = sampler.laplace
    xt = zeros(sampler.ndim)
    lunits = zeros(sampler.nunits)
    xt[1:m.npar] .= _jmap_theta_inverse(m, theta)
    th = _laplace_extend(laplace, collect(Float64, theta))
    Ls = _laplace_popchols(th, laplace.spec)
    mu = th[mt.P]
    shift = th[mt.R] .- mt.thref[mt.R]
    aws = mt.placed ? _laplace_workspace!(laplace, Float64, length(th)) : nothing
    for U in 1:sampler.nunits
        r = _sample_urange(sampler, U)
        isempty(r) && continue
        if _jmap_placeable(mt, U)
            p = _jmap_place(mt, Ls, mu, shift, th, U, aws)
            p === nothing && throw(DomainError(theta,
                "a unit's mode given theta was not found"))
            xt[r] .= _jmap_placed_latent(p, x[r])
            lunits[U] = p.logdetscale
        else
            F, mean = _jmap_unit(mt, Ls, mu, shift, th, U)
            xt[r] .= _jmap_umul(F, x[r] .- mean)
            lunits[U] = -_jmap_halflogdet(F)
        end
    end
    s = _sample_srange(sampler)
    isempty(s) || (xt[s] .= view(x, s))
    return (xt=_jmap_unscaled!(xt, m, theta), lunits=lunits)
end

"""`Ct^-T v` for theta's whitening (`_jmap_whitening`): `Ct[order, :]` is lower
triangular, so a back substitution in coordinate order, put back in parameter
order."""
function _jmap_whitening_tsolve(m::_JMapThetaLike, v::AbstractVector)
    L = m.Ct
    o = m.order
    n = m.npar
    y = zeros(n)
    @inbounds for i in n:-1:1
        acc = Float64(v[i])
        for k in (i + 1):n
            acc -= L[o[k], i] * y[k]
        end
        y[i] = acc / L[o[i], i]
    end
    out = zeros(n)
    @inbounds for i in 1:n
        out[o[i]] = y[i]
    end
    return out
end

"""Whether `m` is a map whose pushforward of a standard normal has the closed
form `_jmap_start_logdensity` takes: fixed summaries, no triangular map, scale
or placement, as `_jmap_build` makes it."""
_jmap_plain(m::CTSEMJointMap) = m.tri === nothing && m.scale === nothing &&
    m.fns === nothing && !m.placed

"""
    _jmap_start_logdensity(m, x)

The log density at the joint point `x` of the pushforward of a standard normal
through `m` (`_jmap_plain`): theta's normal `N(theta0, Ct Ct')` times each
unit's Gaussian conditional given theta, `N(m_U(theta), Q_U(theta)^-1)`, the
map's own (this file's header). It is `log N(xt; 0, I)` less the map's log
Jacobian at the latent point `xt` that `x` maps from. Tempered SMC starts the
joint target from it (sample_smc.jl); `-Inf` where `x` cannot be inverted.
"""
function _jmap_start_logdensity(m::CTSEMJointMap, x::AbstractVector)
    parts = try
        _jmap_inverse_parts(m, x[1:m.npar], x)
    catch err
        _ctsem_must_propagate(err) && rethrow()
        return -Inf
    end
    D = length(x)
    v = -sum(abs2, parts.xt) / 2 - D / 2 * log(2pi) -
        (_jmap_whitening_logdet(m) + sum(parts.lunits))
    return isfinite(v) ? v : -Inf
end

"""
    _jmap_start_logdensity!(g, m, x)

`_jmap_start_logdensity` and its gradient in `x`, into `g`. Given theta a
unit's conditional is Gaussian, so its gradient in the unit's effects is
`-Q_U (u_U - m_U) = -R_U' z_U`. In theta at fixed effects it is the gradient
at fixed latent `z` less what the effects' movement with theta at fixed `z`
carries: the map's reverse pass (`_jmap_reverse!`) handed `-R' z` as the
effects' cotangent returns `Ct'` times that movement plus the gradient of
`-sum_U log det R_U`, so theta's gradient is `-Ct^-T (w + g_w)`, `w` theta's
latent coordinates and `g_w` that pass's result there.
"""
function _jmap_start_logdensity!(g::AbstractVector{Float64}, m::CTSEMJointMap,
    x::AbstractVector)
    npar = m.npar
    sampler = m.sampler
    D = length(x)
    theta = x[1:npar]
    f = try
        _jmap_forward(m, _jmap_inverse(m, theta, x))
    catch err
        _ctsem_must_propagate(err) && rethrow()
        nothing
    end
    if f === nothing
        fill!(g, 0.0)
        return -Inf
    end
    xt = f.zt
    v = -sum(abs2, xt) / 2 - D / 2 * log(2pi) -
        (_jmap_whitening_logdet(m) + f.ltheta + f.lunits + f.lscale)
    gj = zeros(D)
    for U in 1:sampler.nunits
        r = _sample_urange(sampler, U)
        isempty(r) && continue
        gj[r] .= .-_jmap_utmul(f.Fs[U], view(xt, r))
    end
    gl = zeros(D)
    if !(isfinite(v) && _jmap_reverse!(gl, m, xt, f, gj))
        fill!(g, 0.0)
        return -Inf
    end
    g[1:npar] .= .-_jmap_whitening_tsolve(m, view(xt, 1:npar) .+ view(gl, 1:npar))
    for U in 1:sampler.nunits
        r = _sample_urange(sampler, U)
        isempty(r) || (g[r] .= view(gj, r))
    end
    return v
end

"""`(theta, x)`: the parameters and the joint sampler's vector at latent `xt`."""
function _jmap_point(m::CTSEMJointMap, xt::AbstractVector)
    f = _jmap_forward(m, xt)
    return f.theta, _jmap_joint!(zeros(m.sampler.ndim), m.sampler, f.theta, f.us, xt)
end

# A chain's state carried to map `m2`, reflected first into the loadings' signs
# at the estimate (`_jmap_reflect!`), so that every chain starts a window in the
# mode the map is learnt in.
function _jmap_carry(m::CTSEMJointMap, m2::CTSEMJointMap, xt::AbstractVector)
    theta, x = _jmap_point(m, xt)
    _jmap_reflect!(m, theta, x)
    return _jmap_inverse(m2, theta, x)
end

"""Chains' latent states under `m` carried to `m2` (`_jmap_carry`). A function
of its own, so that the caller's maps are not captured by a comprehension."""
_jmap_carry_all(m::CTSEMJointMap, m2::CTSEMJointMap, starts) =
    [_jmap_carry(m, m2, s) for s in starts]

################################################################################
# The loadings' signs
################################################################################
#
# A reduced-rank level's loadings carry no sign constraint: negating a column
# of `L` and that dimension of every unit's coordinates leaves every effect,
# and so the joint density, as it was (the loadings' raw prior is symmetric
# about zero, and the correlation wall reads `L L'`). A weak dimension's column
# crosses zero within a chain and settles on either side in different chains:
# on the hc-wellbeing life satisfaction model two of five dimensions were
# flipped against the estimate in half the draws
# (`review/SAMPLING-map-scale-funnel-2026-12-02.md`). Read raw, such a column's
# R-hat never meets its target, its pooled mean is near zero and its spread is
# the two modes' distance -- which the map's whitening then learnt -- and a
# chain mean in the other mode sits far from the estimate for the check for a
# higher maximum. So every reader of the draws reads them reflected into the
# signs at the estimate (`thref`): a column whose inner product with the
# estimate's is negative is negated, with the matching unit coordinates where
# a joint point is reflected.

"""Each reduced-rank level's loadings by dimension: `(level, dimension, theta
indices)`, the indices those of the free parameters (at most `npar`)."""
function _jmap_loading_columns(m::CTSEMJointMap)
    out = Tuple{Int,Int,Vector{Int}}[]
    for (l, level) in enumerate(m.sampler.laplace.spec.levels)
        isempty(level.load_index) && continue
        _, cols = _laplace_loading_entries(level)
        for q in 1:level.rank
            idx = [level.load_index[t] for t in eachindex(cols)
                   if cols[t] == q && level.load_index[t] <= m.npar]
            isempty(idx) || push!(out, (l, q, idx))
        end
    end
    return out
end

"""Whether column `idx` of draw `theta` is flipped against the estimate."""
function _jmap_flipped(m::CTSEMJointMap, theta::AbstractVector, idx::Vector{Int})
    acc = 0.0
    @inbounds for j in idx
        acc += theta[j] * m.thref[j]
    end
    return acc < 0
end

"""The draws of theta (a column each) with every loading column reflected into
the estimate's signs, in place."""
function _jmap_align!(m::CTSEMJointMap, Theta::AbstractMatrix,
    columns=_jmap_loading_columns(m))
    isempty(columns) && return Theta
    @inbounds for t in axes(Theta, 2)
        th = view(Theta, :, t)
        for (_, _, idx) in columns
            _jmap_flipped(m, th, idx) || continue
            for j in idx
                th[j] = -th[j]
            end
        end
    end
    return Theta
end

"""A joint point `(theta, x)` reflected into the estimate's signs, in place:
each flipped loading column, and that dimension's coordinate in every unit
block of its level. `every` negates every column, for the check that the joint
density does not move (`ctsem_sample_map_check`'s `reflect`)."""
function _jmap_reflect!(m::CTSEMJointMap, theta::AbstractVector, x::AbstractVector;
    every::Bool=false)
    columns = _jmap_loading_columns(m)
    isempty(columns) && return theta, x
    sampler = m.sampler
    laplace = sampler.laplace
    for (l, q, idx) in columns
        (every || _jmap_flipped(m, theta, idx)) || continue
        for j in idx
            theta[j] = -theta[j]
            j <= length(x) && (x[j] = -x[j])
        end
        # Where the loadings set a level's correlations its root is its
        # covariance's, which a column's sign leaves alone.
        _laplace_loading_correlations(laplace.spec.levels[l]) && continue
        for U in 1:sampler.nunits
            r = _sample_urange(sampler, U)
            isempty(r) && continue
            seen = Set{Int}()
            for s in m.members[U]
                base = laplace.units.offsets[U][sampler.flat_member[s]][l]
                i = first(r) - 1 + base + q
                i in seen && continue
                push!(seen, i)
                x[i] = -x[i]
            end
        end
    end
    return theta, x
end

"""
    _jmap_sign_reference(m, results)

`m` with the loadings' reference signs read from draws instead of from the
point the map was built at: each loading column's reference is the direction
the draws lie along (the leading eigenvector of their cross product, which a
draw's sign does not enter), pointed as the column at that point. For a run
started with no estimate (`ctsem_sample_map`'s `fromstart`), whose start says
which way a column points but is no estimate of it: a column near orthogonal
to the start's would flip with every draw. Only where the members' summaries
are zero, so that `thref`, also the centre of their couplings, enters nothing
else.
"""
function _jmap_sign_reference(m::CTSEMJointMap, results::Vector{_ChainResult})
    columns = _jmap_loading_columns(m)
    isempty(columns) && return m
    thref = copy(m.thref)
    Theta = reduce(hcat, [_jmap_thetas(m, Matrix{Float64}(view(r.draws, 1:m.npar, :)))
                          for r in results])
    for (_, _, idx) in columns
        X = Theta[idx, :]
        all(isfinite, X) || continue
        v = eigen(Symmetric(X * transpose(X))).vectors[:, end]
        thref[idx] .= dot(v, m.thref[idx]) < 0 ? -v : v
    end
    return _jmap_with(m; thref=thref)
end

################################################################################
# The members' scores and summaries
################################################################################

_jmap_score!(gsub, laplace, i::Int, aws, shifted, ekf) =
    _laplace_subject_value_gradient!(gsub, laplace.objective.subject_objectives[i],
        aws, shifted, ekf, _HYBRID_FULL)

"""A member's training rows as sums: `b_s`, its score in `b_s` and at its
coupled positions (`_jmap_coupled`), and the cross products the regressions
read."""
mutable struct _JMapStats
    n::Int
    sb::Vector{Float64}
    ss::Vector{Float64}
    st::Vector{Float64}
    bb::Matrix{Float64}
    bs::Matrix{Float64}
    bt::Matrix{Float64}
end
_JMapStats(nP::Int, nR::Int) = _JMapStats(0, zeros(nP), zeros(nP), zeros(nR),
    zeros(nP, nP), zeros(nP, nP), zeros(nP, nR))

"""Every member's empty sums, sized by its coupling."""
_jmap_stats(m::CTSEMJointMap) = [_JMapStats(length(m.P), size(m.G[s], 2))
                                 for s in eachindex(m.G)]

# Members `mine` at the effects `x` (theta extended `th`, roots `Ls`): one row
# each into `stats`, none where the subject is not finite. Into the sums in
# place: a row is a pass over every subject, and copies of the score at the
# coupled positions, and of their outer products, were a gigabyte a row on
# the reanalysis.
function _jmap_scores_range!(stats, m::CTSEMJointMap, flat::Vector{Int}, th, Ls, x, mine)
    sampler = m.sampler
    laplace = sampler.laplace
    aws = _laplace_workspace!(laplace, Float64, length(th))
    ekf = _laplace_ekf_workspace!(laplace, Float64)
    shifted = similar(th)
    gsub = similar(th)
    P = m.P
    R = m.R
    nP = length(P)
    nR = length(R)
    bt = zeros(nP)
    for k in mine
        s = flat[k]
        U = sampler.flat_unit[s]
        mm = sampler.flat_member[s]
        _laplace_member_values!(shifted, th, laplace.spec, Ls,
            view(x, _sample_urange(sampler, U)), laplace.units.offsets[U][mm])
        v = _jmap_score!(gsub, laplace, laplace.units.members[U][mm], aws, shifted, ekf)
        own = m.own[s]
        isfinite(v) || continue
        (all(a -> isfinite(gsub[a]), P) && all(a -> isfinite(gsub[a]), R) &&
            all(a -> isfinite(gsub[a]), own)) || continue
        @inbounds for a in 1:nP
            bt[a] = shifted[P[a]]
        end
        st = stats[s]
        st.n += 1
        @inbounds for a in 1:nP
            ba = bt[a]
            st.sb[a] += ba
            st.ss[a] += gsub[P[a]]
            for c in 1:nP
                st.bb[a, c] += ba * bt[c]
                st.bs[a, c] += ba * gsub[P[c]]
            end
        end
        @inbounds for c in 1:(nR + length(own))
            t = gsub[c <= nR ? R[c] : own[c - nR]]
            st.st[c] += t
            for a in 1:nP
                st.bt[a, c] += bt[a] * t
            end
        end
    end
    return true
end

function _jmap_scores!(stats, m::CTSEMJointMap, flat::Vector{Int}, x::Vector{Float64})
    laplace = m.sampler.laplace
    th = _laplace_extend(laplace, x[1:m.npar])
    Ls = _laplace_popchols(th, laplace.spec)
    return _laplace_partition((mine, _w) -> _jmap_scores_range!(stats, m, flat, th, Ls, x, mine),
        laplace, length(flat))
end

# Members `mine` of `flat`: each one's curvature in b_s at its unit's mode
# `modes[U]`, its coupling to its coupled positions (`R`, then its own
# `own[s]`) and the linear term that puts the summary's maximum at the mode.
# All from the hand-coded second order (`_tan_laplace_seeded`): the score's
# derivatives along the member's raw effects, a lane each, with what the filter
# integrates as its exact integral, as `_jmap_score!` takes it. Central
# differences of the score, two passes a raw effect, cost a member 1.6-3 times
# as long on the 11 test models (one to three effects), 4 times on the
# 1,000-person stand-in (11) and 7.6-7.9 times on the affect pilot (46 and
# 81), where they were 85-93% of an exact solve's 224 and 349 s at 8 threads;
# they agreed with the sweeps to 2e-7 of each quantity's size, their own error.
function _jmap_curvature_range!(Lam, h, G, sampler, P, R, own, flat, th, Ls, modes, mine)
    laplace = sampler.laplace
    nP = length(P)
    W = _laplace_seeded_lanes(laplace)
    D = zeros(length(th), W)
    shifted = similar(th)
    g0 = similar(th)
    for k in mine
        s = flat[k]
        U = sampler.flat_unit[s]
        mm = sampler.flat_member[s]
        _laplace_member_values!(shifted, th, laplace.spec, Ls, modes[U],
            laplace.units.offsets[U][mm])
        Rs = vcat(R, own[s])
        nR = length(Rs)
        H = zeros(nP, nP)
        Gt = zeros(nR, nP)
        ok = true
        for j0 in 1:W:nP
            nd = min(W, nP - j0 + 1)
            fill!(D, 0.0)
            for w in 1:nd
                D[P[j0 + w - 1], w] = 1.0
            end
            r = _tan_laplace_seeded(laplace, U, th, Ls, modes[U], (mm,), D, nd;
                mode=_HYBRID_FULL)
            ok = r.ok
            ok || break
            j0 == 1 && copyto!(g0, view(r.d0, :, 1))
            for w in 1:nd
                j = j0 + w - 1
                for a in 1:nP
                    H[a, j] = -r.d1c[P[a], w]
                end
                for a in 1:nR
                    Gt[a, j] = -r.d1c[Rs[a], w]
                end
            end
        end
        (ok && all(isfinite, H) && all(isfinite, Gt) && all(a -> isfinite(g0[a]), P)) ||
            continue
        E = eigen(Symmetric((H .+ transpose(H)) ./ 2))
        Lam[s] = E.vectors * Diagonal(max.(E.values, 0.0)) * transpose(E.vectors)
        h[s] = g0[P] .+ Lam[s] * shifted[P]
        G[s] = Matrix(transpose(Gt))
    end
    return true
end

"""What forming every member's summary at one point costs, in full passes over
the subjects: a sweep of the curvature's lanes for every `W` raw effects, each
one to two passes (1.0 on the affect pilot's simple model, 1.8 on the
1,000-person stand-in), and about six for the units' mode solves (up to 17 on
the pilot)."""
_jmap_solve_passes(m::CTSEMJointMap) =
    2 * cld(length(m.P), _laplace_seeded_lanes(m.sampler.laplace)) + 6

"""
    _jmap_member_update(Lp, Gp, st, thbar, thref)

A member's summary refitted from its sums: least squares of its score in `b`
on `b` in the directions the rows' `b` span, the previous summary `Lp` kept in
the directions they do not; with coupling, its score at its coupled positions
on `b` the same way, for `G`. `thbar` is those positions' mean over the rows,
`thref` their reference. `nothing` where the rows say too little.
"""
function _jmap_member_update(Lp::Matrix{Float64}, Gp::Matrix{Float64}, st::_JMapStats,
    thbar::Vector{Float64}, thref::Vector{Float64}; tol::Real=1e-8)
    n = st.n
    n >= 8 || return nothing
    bbar = st.sb ./ n
    sbar = st.ss ./ n
    Cbb = st.bb ./ n .- bbar * transpose(bbar)
    Cbs = st.bs ./ n .- bbar * transpose(sbar)
    E = eigen(Symmetric((Cbb .+ transpose(Cbb)) ./ 2))
    top = maximum(E.values)
    top > 0 || return nothing
    V = E.vectors[:, E.values .> tol * top]
    g = size(V, 2)
    n >= 4 * (g + 1) || return nothing
    Caa = Symmetric(transpose(V) * Cbb * V)
    Y = -(transpose(transpose(V) * Cbs) / Caa)
    Mg = transpose(V) * Y
    Mg = (Mg .+ transpose(Mg)) ./ 2
    Cg = Y .- V * (transpose(V) * Y)
    Pc = I - V * transpose(V)
    Lam = V * Mg * transpose(V) .+ Cg * transpose(V) .+ V * transpose(Cg) .+ Pc * Lp * Pc
    F = eigen(Symmetric((Lam .+ transpose(Lam)) ./ 2))
    Lam = F.vectors * Diagonal(max.(F.values, 0.0)) * transpose(F.vectors)
    G = Gp
    if size(Gp, 2) > 0
        tbar = st.st ./ n
        Cbt = st.bt ./ n .- bbar * transpose(tbar)
        YT = -(transpose(transpose(V) * Cbt) / Caa)
        G = Pc * Gp .+ V * transpose(YT)
    end
    hnew = sbar .+ Lam * bbar
    size(G, 2) > 0 && (hnew = hnew .+ G * (thbar .- thref))
    return Lam, hnew, G
end

"""The flat indices of the members whose units have coordinates."""
_jmap_flat(m::CTSEMJointMap) = reduce(vcat, m.members; init=Int[])

"""
    _jmap_build(sampler, theta0, cov; cross, placed, cells)

The map from the Laplace fit: every unit's mode at `theta0`, each member's
curvature there, theta whitened by `cov`. With `cells` (and `cross`), each
member is coupled to theta through the cells its effects reach as well
(`_jmap_cells_build!`). Returns the map and its cost in full passes over the
subjects.
"""
function _jmap_build(sampler::CTSEMSampler, theta0::Vector{Float64},
    cov::AbstractMatrix{Float64}; cross::Bool=false, placed::Bool=false,
    cells::Bool=false)
    laplace = sampler.laplace
    npar = sampler.npar
    _laplace_ensure_pool!(laplace)
    P, row, R, own, members = _jmap_layout(sampler, cross)
    nP = length(P)
    nR = length(R)
    th = _laplace_extend(laplace, theta0)
    Ls = _laplace_popchols(th, laplace.spec)
    modes = [zeros(d) for d in sampler.udims]
    # Units on the pool, as the Laplace evaluation solves them: one thread took
    # 123 s of the affect pilot's 1,324 units from their held modes.
    _laplace_parallel(laplace, 1:sampler.nunits) do U
        sampler.udims[U] == 0 && return true
        _laplace_solve_unit_mode!(laplace, U, th, Ls)
        modes[U] = copy(laplace.modes[U])
        return true
    end
    nflat = length(sampler.flat_unit)
    Lam = [zeros(nP, nP) for _ in 1:nflat]
    h = [zeros(nP) for _ in 1:nflat]
    G = [zeros(nP, nR + length(own[s])) for s in 1:nflat]
    flat = reduce(vcat, members; init=Int[])
    _laplace_partition((mine, _w) -> _jmap_curvature_range!(Lam, h, G, sampler, P, R, own,
        flat, th, Ls, modes, mine), laplace, length(flat))
    S = Symmetric((Matrix{Float64}(cov) .+ transpose(Matrix{Float64}(cov))) ./ 2)
    coupling = (cross && cells) ?
        _jmap_cells_build!(G, sampler, P, row, R, own, flat, th, Ls, modes, S) : nothing
    Ct = _jmap_whitening(S, collect(1:npar))
    m = CTSEMJointMap(sampler, npar, P, row, R, own, members, Lam, h, G, copy(th),
        coupling, nothing, copy(theta0), Ct, collect(1:npar), nothing, nothing, placed)
    return m, isempty(flat) ? 0 : _jmap_solve_passes(m)
end

"""
    _jmap_identity(sampler, theta0)

The map that changes nothing: theta a shift of its latent coordinates by
`theta0`, and each unit's coordinates its own standard normal ones (every
member's summary zero). What a run started with no estimate samples in
(`ctsem_sample_map`'s `fromstart`), its metric learnt in warm-up.
"""
function _jmap_identity(sampler::CTSEMSampler, theta0::Vector{Float64})
    npar = sampler.npar
    P, row, R, own, members = _jmap_layout(sampler, false)
    nP = length(P)
    nflat = length(sampler.flat_unit)
    return CTSEMJointMap(sampler, npar, P, row, R, own, members,
        [zeros(nP, nP) for _ in 1:nflat], [zeros(nP) for _ in 1:nflat],
        [zeros(nP, length(R) + length(own[s])) for s in 1:nflat],
        _laplace_extend(sampler.laplace, theta0), nothing, nothing, copy(theta0),
        Matrix{Float64}(I, npar, npar), collect(1:npar), nothing, nothing, false)
end

"""
    _jmap_refit(m, Wl, rng; maxrows)

The map refitted from latent draws `Wl` (columns, under `m`), at most `maxrows`
of them: theta's centre and whitening, each member's summary. Returns the new
map, the members refitted, theta's shrinkage, and the rows' cost in full passes.
`progress(done, rows)` is called after each row (`_ctsem_call_hook`): a row is
a pass over every subject, and on the reanalysis 400 of them ran for hours
with nothing said.
"""
function _jmap_refit(m::CTSEMJointMap, Wl::AbstractMatrix, rng; maxrows::Int=400,
    progress=nothing)
    sampler = m.sampler
    npar = m.npar
    n = size(Wl, 2)
    pick = n > maxrows ? sort(randperm(rng, n)[1:maxrows]) : collect(1:n)
    W = Wl[:, pick]
    nr = length(pick)
    thetas = _jmap_align!(m, _jmap_thetas(m, W[1:npar, :]))
    shrunk = _smc_shrunk_cov(Matrix{Float64}(thetas), ones(nr), m.Ct * transpose(m.Ct))
    theta0 = vec(mean(thetas; dims=2))
    S = shrunk.cov
    order = _jmap_order(thetas, ones(nr))
    Ct = _jmap_whitening(S, order)
    msum, refit, rows = _jmap_refit_summaries(m, theta0, nr,
        t -> _jmap_point(m, view(W, :, t))[2]; progress=progress)
    return _jmap_with(msum; theta0=theta0, Ct=Ct, order=order), refit, shrunk.lambda, rows
end

"""
    _jmap_refit_summaries(m, theta0, nr, point; progress)

Each member's fixed summary refitted from the scores at `nr` joint points
(`point(t)`, the joint sampler's vector of row `t`), its coupled positions'
centre at `theta0`: `_jmap_refit`'s summaries, and tempered SMC's at each stage
(sample_smc.jl), whose rows are a stage's particles. Returns the map with the
new summaries (theta's part as it was), the members refitted and the rows read.
"""
function _jmap_refit_summaries(m::CTSEMJointMap, theta0::AbstractVector, nr::Int, point;
    progress=nothing)
    nP = length(m.P)
    flat = _jmap_flat(m)
    stats = _jmap_stats(m)
    rows = 0
    if nP > 0 && !isempty(flat)
        for t in 1:nr
            _jmap_scores!(stats, m, flat, point(t))
            _ctsem_call_hook(progress, t, nr)
        end
        rows = nr
    end
    Lam = copy(m.Lam)
    h = copy(m.h)
    G = copy(m.G)
    refit = 0
    # A member coupled through its cells: its rows fit its coupling's slope
    # whole, which is moved into its cells at the rows' centre
    # (`_jmap_cells_refit`).
    jacs = m.cells === nothing ? nothing : _jmap_cells_jacobians(m, theta0, flat)
    cells = m.cells === nothing ? nothing : copy(m.cells)
    for s in flat
        cpos = _jmap_coupled(m, s)
        upd = _jmap_member_update(m.Lam[s], m.G[s], stats[s], theta0[cpos], m.thref[cpos])
        upd === nothing && continue
        Lam[s], h[s], G[s] = upd
        if jacs !== nothing && jacs[s] !== nothing
            J, y = jacs[s]
            cells[s], G[s], h[s] = _jmap_cells_refit(cells[s]::_JMapCells, G[s], h[s], J, y,
                theta0[cpos] .- m.thref[cpos])
        end
        refit += 1
    end
    return _jmap_with(m; Lam=Lam, h=h, G=G, cells=cells), refit, rows
end

"""
    _jmap_blend(m0, m1, beta)

`m1` with every member's summary `(1 - beta)` times `m0`'s plus `beta` times
its own: the linear terms, curvatures and couplings, and through its cells
the coefficients `B` (the cells, their tables and the reference are the
members' own and the same in both). Under the tempered joint
`q0^(1 - beta) pi^beta`, with `q0` the pushforward of a standard normal
through `m0` (`_jmap_start_logdensity`), a unit's conditional given theta is
the prior's normal times each member's `m0` summary to the power `1 - beta`
and its likelihood to the power `beta`; `m1`'s summaries describe the
likelihood, so this is the tempered conditional the map's form can hold.
Theta's part is `m1`'s.
"""
function _jmap_blend(m0::CTSEMJointMap, m1::CTSEMJointMap, beta::Real)
    b = Float64(beta)
    b >= 1 && return m1
    a = 1 - b
    Lam = [a .* m0.Lam[s] .+ b .* m1.Lam[s] for s in eachindex(m1.Lam)]
    h = [a .* m0.h[s] .+ b .* m1.h[s] for s in eachindex(m1.h)]
    G = [a .* m0.G[s] .+ b .* m1.G[s] for s in eachindex(m1.G)]
    cells = m1.cells
    if cells !== nothing && m0.cells !== nothing
        cells = copy(cells)
        for s in eachindex(cells)
            c1 = cells[s]
            c0 = m0.cells[s]
            (c1 === nothing || c0 === nothing) && continue
            cells[s] = _JMapCells(c1.subject, c1.cells, c1.moved, c1.want,
                a .* c0.B .+ b .* c1.B, c1.vref, c1.gref, c1.supports, c1.tx, c1.tu, c1.ts)
        end
    end
    return _jmap_with(m1; Lam=Lam, h=h, G=G, cells=cells)
end

"""
    _jmap_relearn(m, Wl, pooled, rng, cfg, logp)

One refit of the map, as each learning window ends and at each refit during
the kept draws: the members' fixed summaries and theta's centre and whitening
from latent draws `Wl` (columns, under `m`; `_jmap_refit`), then, where
`cfg.theta_map` asks for it, theta's triangular map from the draws of theta in
`pooled` (`_jmap_learn_tri`). Each step reports its progress under `logp`.
Returns the map, the members refitted, theta's shrinkage, the rows read and
each step's seconds.
"""
function _jmap_relearn(m::CTSEMJointMap, Wl::AbstractMatrix, pooled::AbstractMatrix,
    rng, cfg, logp::Float64)
    report(phase) = _JMapStageReport(phase, "refitting the map", cfg.line,
        cfg.progress_callback, logp)
    at = time()
    m2, refit, lambda, rows = _jmap_refit(m, Wl, rng; maxrows=cfg.maxrows,
        progress=report("scoring"))
    refit_secs = time() - at
    map_secs = 0.0
    if cfg.theta_map
        at = time()
        m2 = _jmap_learn_tri(m2, pooled; parallel=true, progress=report("mapping"))
        map_secs = time() - at
    end
    return (m=m2, refit=refit, lambda=lambda, rows=rows, refit_secs=refit_secs,
        map_secs=map_secs)
end

"""Which chains moved over their last window: one whose draws spread, in
theta's latent coordinates, under a tenth of the pooled spread in most of them
has stopped. All stopped reads as all moving: there is then none to restart
from."""
function _jmap_moved(results::Vector{_ChainResult}, npar::Int)
    W = reduce(hcat, [r.draws[1:npar, :] for r in results])
    pooled = max.(vec(std(W; dims=2)), 1e-300)
    moved = [median(vec(std(r.draws[1:npar, :]; dims=2)) ./ pooled) >= 0.1 for r in results]
    any(moved) || fill!(moved, true)
    return moved
end

"""The step sizes a window's chains settled, smallest and largest, and the
deepest of their mean tree depths over the window's draws: a window lasts as
long as its slowest chain, and on a simulated analogue of the hc-wellbeing
reanalysis three chains finished a window 15 minutes after the first."""
function _jmap_chain_spread(results::Vector{_ChainResult}, settled::Vector{Float64})
    depth = maximum(r -> isempty(r.depth) ? 0.0 : sum(r.depth) / length(r.depth), results)
    return (step_min=minimum(settled), step_max=maximum(settled), depth_max=Float64(depth))
end

################################################################################
# How well the map fits
################################################################################

# Under a map that fits, the latent draws are standard normal and independent,
# and the kernel takes the steps it takes on a normal of the sample's size. A
# stage's chains say how far a map is from that, and where, at no cost
# (`_jmap_fit_reading`); the direction it fits worst along costs a few hundred
# gradients and is read only where the learning windows say the map fits
# poorly (`_jmap_fit_direction`). Measured on twenty test models, a stand-in
# for the hc-wellbeing life satisfaction model and the model itself
# (review/SAMPLING-map-fit-report-2026-12-05.md): the units' reading and the
# direction name the parameters that end up mixing slowest from the first
# window; where the steps split names them only in the kept draws.

# The last full window's readings past which the map is said to fit poorly
# (that note, over 80 test runs: of the runs at 9 times a normal target's cost
# or more, 17 of 40 flagged, of those under it 2 of 40, none under 5 times).
const _JMAP_FIT_SPREAD_BAR = 3.0
const _JMAP_FIT_SPLIT_BAR = 0.2

"""The ranks of `x`, 1 to `n` (ties in order), into `r`."""
function _jmap_ranks!(r::Vector{Float64}, x::AbstractVector)
    p = sortperm(x)
    @inbounds for k in eachindex(p)
        r[p[k]] = k
    end
    return r
end

"""The `k` entries of `v` largest in absolute value: their indices and values."""
function _jmap_top(v::AbstractVector{Float64}, k::Int)
    o = sortperm(abs.(v); rev=true)[1:min(k, length(v))]
    return (at=o, value=v[o])
end

"""Theta at each of the chains' draws under `m`, chain by chain, in the
loadings' signs at the estimate."""
_jmap_fit_theta(m::CTSEMJointMap, results::Vector{_ChainResult}) =
    _jmap_align!(m, reduce(hcat, [_jmap_thetas(m, view(r.draws, 1:m.npar, :))
                                  for r in results]))

"""
    _jmap_fit_reading(results, Th, npar, ranges; top = 3)

What a stage's chains say about how well the map they drew in fits. `Th` is
theta at each draw (a column a draw, chain by chain as `results` holds them,
in the loadings' signs at the estimate), `ranges` the units' latent
coordinates.

- `split`: the share of transitions that split a step (WALNUTS's `halved`;
  NaN where none is recorded). `split_at`, `split_shift`: the `top`
  parameters whose value where those transitions started differs most from
  where the others started, in posterior sds (none under five transitions
  of either kind).
- `spread`: the sd of the units' latent sum of squares over `sqrt(2d)`, `d`
  their coordinates. Under a map that fits the sum is chi-square on `d`
  whatever theta is, so `spread` is 1; NaN without units. `link_at`, `link`:
  the `top` parameters the sum moves with, by rank correlation, 0 under a
  map that fits.
"""
function _jmap_fit_reading(results::Vector{_ChainResult}, Th::AbstractMatrix{Float64},
    npar::Int, ranges::Vector{UnitRange{Int}}; top::Int=3)
    n = size(Th, 2)
    halved = Int[]
    for r in results
        append!(halved, r.halved)
    end
    recorded = n > 0 && length(halved) == n
    split = recorded ? count(>(0), halved) / n : NaN
    mu = zeros(npar)
    sd = zeros(npar)
    @inbounds for t in 1:n, j in 1:npar
        mu[j] += Th[j, t]
    end
    mu ./= max(n, 1)
    @inbounds for t in 1:n, j in 1:npar
        sd[j] += (Th[j, t] - mu[j])^2
    end
    sd .= sqrt.(sd ./ max(n - 1, 1))

    # A transition makes draw t of its chain from draw t - 1; a chain's first
    # draw starts from its settle, which is not kept.
    from_split = zeros(npar)
    from_other = zeros(npar)
    n1 = 0
    n0 = 0
    if recorded
        off = 0
        for r in results
            L = size(r.draws, 2)
            for t in 2:L
                if halved[off + t] > 0
                    n1 += 1
                    @inbounds for j in 1:npar
                        from_split[j] += Th[j, off + t - 1]
                    end
                else
                    n0 += 1
                    @inbounds for j in 1:npar
                        from_other[j] += Th[j, off + t - 1]
                    end
                end
            end
            off += L
        end
    end
    split_at = Int[]
    split_shift = Float64[]
    if n1 >= 5 && n0 >= 5
        shift = Vector{Float64}(undef, npar)
        for j in 1:npar
            shift[j] = (from_split[j] / n1 - from_other[j] / n0) / max(sd[j], 1e-300)
        end
        picked = _jmap_top(shift, top)
        split_at = picked.at
        split_shift = picked.value
    end

    d = sum(length, ranges; init=0)
    spread = NaN
    link_at = Int[]
    link = Float64[]
    if d > 0 && n > 2
        S = _jmap_units_sums(results, ranges)
        spread = _jmap_units_spread(S, d)
        # Spearman's correlation: the ranks are a permutation of 1 to n, so
        # their mean and variance are known.
        rS = _jmap_ranks!(zeros(n), S)
        ry = zeros(n)
        centre = (n + 1) / 2
        scale = n * (n^2 - 1) / 12
        rho = zeros(npar)
        for j in 1:npar
            sd[j] > 0 || continue
            _jmap_ranks!(ry, view(Th, j, :))
            acc = 0.0
            @inbounds for i in 1:n
                acc += (rS[i] - centre) * (ry[i] - centre)
            end
            rho[j] = acc / scale
        end
        picked = _jmap_top(rho, top)
        link_at = picked.at
        link = picked.value
    end
    return (draws=n, split=split, split_at=split_at, split_shift=split_shift,
        spread=spread, link_at=link_at, link=link)
end

"""The units' latent sum of squares at each of the chains' draws, chain by
chain, `ranges` the units' latent coordinates."""
function _jmap_units_sums(results::Vector{_ChainResult}, ranges::Vector{UnitRange{Int}})
    S = zeros(sum(r -> size(r.draws, 2), results; init=0))
    off = 0
    for r in results
        X = r.draws
        @inbounds for t in axes(X, 2)
            s = 0.0
            for rg in ranges, j in rg
                s += X[j, t]^2
            end
            S[off + t] = s
        end
        off += size(X, 2)
    end
    return S
end

"""The sd of the units' latent sums of squares `S` over `sqrt(2d)`, `d` their
coordinates: 1 under a map that fits, NaN without units or draws to read."""
function _jmap_units_spread(S::AbstractVector{Float64}, d::Int)
    n = length(S)
    (d > 0 && n > 2) || return NaN
    mS = sum(S) / n
    return sqrt(sum(x -> (x - mS)^2, S) / (n - 1) / (2 * d))
end

"""A reading's scalars, for the windows' record."""
_jmap_fit_columns(r) = (split=r.split, units_spread=r.spread,
    units_link=isempty(r.link) ? NaN : maximum(abs, r.link))

"""Whether a reading says the map fits poorly: the units' spread 3 or more,
or a fifth of the transitions splitting a step."""
_jmap_fit_poor(r) = (isfinite(r.spread) && r.spread >= _JMAP_FIT_SPREAD_BAR) ||
    (isfinite(r.split) && r.split >= _JMAP_FIT_SPLIT_BAR)

"""
    _jmap_curvature_width(W, G)

The largest eigenvalue of `A^1/2 C A^1/2`, `A` the covariance of the draws `W`
and `C` that of the gradients `G` at them (a column a draw), and its direction
in the draws' coordinates (`A^1/2` times the eigenvector, unit length):
curvature times width along it, 1 along every direction of a normal, moved by
no affine change of coordinates. From `n` draws of a normal in `p` coordinates
it reads up to about `(1 + sqrt(p / n))^4`.
"""
function _jmap_curvature_width(W::AbstractMatrix{Float64}, G::AbstractMatrix{Float64})
    E = eigen(Symmetric(cov(W; dims=2)))
    root = E.vectors * Diagonal(sqrt.(max.(E.values, 0.0))) * transpose(E.vectors)
    F = eigen(Symmetric(root * cov(G; dims=2) * root))
    v = root * F.vectors[:, end]
    return F.values[end], v ./ max(norm(v), 1e-300)
end

"""
    _jmap_fit_direction(m, results, Th, counter; ngrad = 200, top = 3)

The direction of theta the map `m` fits worst along, from the chains that
drew in it: curvature times width's (`_jmap_curvature_width`) over theta's
latent coordinates, its gradients taken at `max(ngrad, 3 npar)` of the
draws spread through them and counted into `counter`. Named through the map's
linear part in theta's posterior sds (from `Th`, as `_jmap_fit_reading`
takes it): `at` the `top` parameters it moves most, `weight` their share of
it, signed, the largest 1. `value` is the eigenvalue, NaN with too few draws
to estimate theta's covariances. Its sign is the eigensolver's, so only the
weights' signs relative to each other mean anything.
"""
function _jmap_fit_direction(m::CTSEMJointMap, results::Vector{_ChainResult},
    Th::AbstractMatrix{Float64}, counter::Threads.Atomic{Int}; ngrad::Int=200, top::Int=3)
    npar = m.npar
    n = size(Th, 2)
    D = size(results[1].draws, 1)
    k = min(n, max(ngrad, 3 * npar))
    k > npar + 2 || return (value=NaN, at=Int[], weight=Float64[], draws=0)
    lens = [size(r.draws, 2) for r in results]
    starts = cumsum(vcat(0, lens[1:(end - 1)]))
    density = CTSEMJointMapDensity(m, counter)
    W = zeros(npar, k)
    G = zeros(npar, k)
    ok = fill(false, k)
    x = zeros(D)
    g = zeros(D)
    for (i, p) in enumerate(round.(Int, range(1, n; length=k)))
        c = searchsortedlast(starts, p - 1)
        x .= view(results[c].draws, :, p - starts[c])
        v = density(g, x)
        ok[i] = isfinite(v) && all(isfinite, g)
        W[:, i] .= view(results[c].draws, 1:npar, p - starts[c])
        G[:, i] .= view(g, 1:npar)
    end
    count(ok) > npar + 2 || return (value=NaN, at=Int[], weight=Float64[], draws=count(ok))
    value, v = _jmap_curvature_width(W[:, ok], G[:, ok])
    u = m.Ct * v
    sd = vec(std(Th; dims=2))
    u ./= max.(sd, 1e-300)
    u ./= max(maximum(abs, u), 1e-300)
    picked = _jmap_top(u, top)
    return (value=value, at=picked.at, weight=picked.value, draws=count(ok))
end

"""The window line's account of how well the map fits: the share of draws
that split a step and, with units, their spread and what it moves with."""
function _jmap_fit_line(r, names::AbstractVector{<:AbstractString})
    text = isfinite(r.split) ? @sprintf(", %.0f%% of draws split a step", 100 * r.split) : ""
    if isfinite(r.spread)
        text *= @sprintf(", random effects' spread %.2g times a map that fits", r.spread)
        isempty(r.link_at) || (text *= " (changing with " * join([string(names[j], " ",
            round(r.link[i]; digits=2)) for (i, j) in enumerate(r.link_at)], ", ") * ")")
    end
    return text
end

"""
    _jmap_window_chains(nchains, parallel, seed, centre, metric, nsettle, ndraws, ...)

A learning window's chains: each settles a step (plain NUTS, `_run_chain`'s
warm-up), and all then draw at the median of the settled steps, WALNUTS
splitting it where it is too long for where a chain stands (`_sample_draws!`).
Returns the chains and the steps they settled.

Each chain at its own settled step, as until 2026-12-04, the steps came out up
to thirty times apart and the window waited on the chain at the smallest; a
chain whose step was too long for where it went stalled until a retune found
its step again (`_ChainRetune`, which never fired at the shared step in 20
runs). A shared step under plain NUTS learnt two to three times faster and
left the kept draws diverging; under WALNUTS neither: over ten seeds of gN1 and
mvmix it learnt in 1.05-1.08 times the gradients, within the seeds' spread,
with kept draws as good (review/SAMPLING-walnuts-2026-12-03.md).
"""
function _jmap_window_chains(nchains::Int, parallel::Bool, seed::Integer,
    centre::Vector{Float64}, metric::CTSEMMetric, nsettle::Int, ndraws::Int,
    maxdepth::Int, target_accept::Float64, maxdelta::Float64, init_scale::Float64,
    adapt_metric::Bool, adapt, density_for; init_eps::Float64=0.0, starts=nothing,
    chain_callback=nothing)
    settled = _sample_chains(nchains, parallel, seed, centre, metric, nsettle, 0,
        maxdepth, target_accept, maxdelta, init_scale, adapt_metric, adapt, density_for;
        init_eps=init_eps, starts=starts, chain_callback=chain_callback)
    steps = [r.stepsize for r in settled]
    shared = median(steps)
    held = [_ChainResult(r.draws, r.accept, r.divergent, r.bound, r.depth, r.energy,
        shared, r.warmup_divergent, r.warmup_used, r.x, r.metric, r.target, r.halvings,
        r.halved) for r in settled]
    drawn = _run_chains(nchains, parallel, seed + 7, 0, ndraws,
        (c, rng, reporter, watcher) -> _run_chain(density_for(c), held[c].x,
            held[c].metric, rng, 0, ndraws, maxdepth, target_accept, maxdelta, 0.0,
            false, nothing; resume=held[c], progress=reporter, callback=watcher);
        chain_callback=chain_callback)
    return _merge_chains(held, drawn), steps
end

"""Each chain's start under `m2`: a chain that moved goes on from its last
state, a stopped one from a random draw of those that moved."""
function _jmap_restarts(m::CTSEMJointMap, m2::CTSEMJointMap, results, moved, Wl, rng)
    return [moved[c] ? _jmap_carry(m, m2, results[c].x) :
            _jmap_carry(m, m2, Wl[:, rand(rng, 1:size(Wl, 2))]) for c in eachindex(results)]
end

################################################################################
# Reporting the effects
################################################################################

# For each unit, each of the report layout's blocks (`report.units.blocks[U]`)
# matched to the sampled objective's block of the same level and members, 0
# where the sampled objective has none -- a unit whose effects are all
# integrated keeps no block there. The two objectives are built from one fit,
# so their units and members agree; refused if they do not.
function _jmap_report_match(report::CTSEMLaplaceObjective, laplace::CTSEMLaplaceObjective)
    length(report.units.members) == length(laplace.units.members) ||
        throw(ArgumentError("the report objective's units are not the sampled one's"))
    match = Vector{Vector{Int}}(undef, length(report.units.members))
    for U in eachindex(report.units.members)
        report.units.members[U] == laplace.units.members[U] ||
            throw(ArgumentError("the report objective's members are not the sampled one's"))
        mine = laplace.units.blocks[U]
        match[U] = [something(findfirst(b -> b.level == blk.level && b.members == blk.members,
            mine), 0) for blk in report.units.blocks[U]]
    end
    return match
end

# One draw's natural deviations in the report layout's coordinates: each
# block's coordinate part from the sampled objective's matching block, through
# that objective's roots `Ls` -- zero where all of the block's effects are
# integrated, whose part is added from their conditional afterwards.
function _jmap_layer_deviations!(dev, report, laplace, sampler, Ls, x, devstarts, match)
    fill!(dev, 0.0)
    @inbounds for U in eachindex(report.units.members)
        ubase = sampler.uoffsets[U]
        for (b, hb) in enumerate(match[U])
            hb == 0 && continue
            blk = laplace.units.blocks[U][hb]
            L = Ls[blk.level]
            s = devstarts[U][b]
            for p in axes(L, 1)
                acc = 0.0
                for q in axes(L, 2)
                    acc += L[p, q] * x[ubase + blk.offset + q]
                end
                dev[s + p] = acc
            end
        end
    end
    return dev
end

"""
    _sample_report_effects(laplace, report, sampler, results, nchains, ndraws, npar,
        save_effects, seed, line, point)

A joint sampler's kept draws as theta and natural deviations, the one report
of the joint target whichever sampler drew it. `point(c, t)` gives chain `c`'s
draw `t` as `(theta, x)`, `x` the joint sampler's vector on `laplace`. The
deviations are laid out on `report`, the layer of the same fit (every effect a
coordinate; `laplace` itself where `report` is `nothing`): each block's
coordinate part from `laplace`'s matching block, and where `laplace`'s filter
integrates effects, those drawn from their exact conditional given the draw
(`_jmap_hybrid_range!`), so a sampled fit reports every effect. Returns
`(pooled, effects, hybrid)`: the pooled draws with theta (and the deviations,
under `save_effects`), the effects' summary, and whether any were integrated.

Drawing the integrated effects solves each member's mode at every kept draw:
on fold models 11-20 joint gradients a draw (2026-11-25), so on a large model
hours after the chains have ended. It reports on the run's `line`, not to a
callback.
"""
function _sample_report_effects(laplace::CTSEMLaplaceObjective, report, sampler,
    results, nchains::Int, ndraws::Int, npar::Int, save_effects::Bool, seed::Integer,
    line::CTSEMSampleLine, point)
    layout = report === nothing ? laplace : report
    match = _jmap_report_match(layout, laplace)
    devstarts, ndev = _laplace_deviation_offsets(layout)
    kept = save_effects ? npar + ndev : npar
    pooled = _sample_pool(results, nchains, ndraws, npar; rows=kept)
    draws = pooled.draws
    total = nchains * ndraws
    effect_sum = zeros(Float64, ndev)
    effect_sq = zeros(Float64, ndev)
    blocks = _laplace_deviation_blocks(layout)
    effect_cross = zeros(Float64, _effect_cross_length(blocks))
    hyb = laplace.objective.params.hybrid
    hybrid = _hybrid_on(hyb)
    lv = laplace.spec.levels[1]
    mblocks = hybrid ? _jmap_member_blocks(layout, devstarts) : nothing
    # Each unit's modes at the last draw, where the next draw's solve starts
    # (`_hybrid_member_modes`' `previous`).
    held = Vector{Union{Nothing,_HybridModeHook{Float64}}}(nothing,
        length(laplace.units.members))
    dev = zeros(Float64, ndev)
    failed = 0
    stage = _sample_stage(line, "integrated effects")
    stage.enabled &= hybrid && ndev > 0
    for c in 1:nchains, t in 1:ndraws
        column = (c - 1) * ndraws + t
        theta, x = point(c, t)
        th = _laplace_extend(laplace, theta)
        Ls = _laplace_popchols(th, laplace.spec)
        _jmap_layer_deviations!(dev, layout, laplace, sampler, Ls, x, devstarts, match)
        if hybrid && ndev > 0
            B = _hybrid_dev_map(hyb, lv, th)
            ok = _laplace_partition((mine, _w) -> _jmap_hybrid_range!(dev, laplace, th,
                Ls, x, sampler, B, mblocks, seed, column, mine, held), laplace,
                sampler.nunits)
            ok || (failed += 1)
        end
        @inbounds for j in 1:npar
            draws[j, column] = theta[j]
        end
        @inbounds for j in 1:ndev
            effect_sum[j] += dev[j]
            effect_sq[j] += dev[j] * dev[j]
            save_effects && (draws[npar + j, column] = dev[j])
        end
        _effect_cross_add!(effect_cross, dev, blocks)
        _due(stage) && _progress_line(stage, column, total)
    end
    failed > 0 && _sample_note!(line, "  ", failed,
        " draw(s) had a subject whose integrated effects could not be evaluated")
    return (pooled=pooled,
        effects=_effect_summary(effect_sum, effect_sq, effect_cross, total, blocks),
        hybrid=hybrid)
end

# Each member's subject-level block start in the natural deviations, -1 where
# it has none.
function _jmap_member_blocks(laplace::CTSEMLaplaceObjective, devstarts)
    out = [fill(-1, length(laplace.units.members[U])) for U in eachindex(laplace.units.members)]
    for U in eachindex(laplace.units.members), (b, blk) in enumerate(laplace.units.blocks[U])
        blk.level == 1 && length(blk.members) == 1 && (out[U][blk.members[1]] = devstarts[U][b])
    end
    return out
end

# Units `mine`: the filter-integrated deviations of every member, drawn from
# their conditional given the draw (`_hybrid_member_modes`, started from the
# unit's modes at the last draw, `held`, which it replaces), added through `B`
# into `dev`. Items a member's pass did not integrate take their prior. False
# where a member could not be evaluated.
function _jmap_hybrid_range!(dev, laplace, th, Ls, x, sampler, B, mblocks, seed, column, mine,
    held)
    aws = _laplace_workspace!(laplace, Float64, length(th))
    nh = size(B, 2)
    re = laplace.spec.levels[1].re_index
    ok = true
    for U in mine
        hook = _hybrid_member_modes(laplace, U, th, Ls,
            Vector{Float64}(view(x, _sample_urange(sampler, U))), aws; previous=held[U])
        if hook === nothing
            ok = false
            continue
        end
        held[U] = hook
        rng = Random.Xoshiro(hash((seed, column, U)))
        for mm in eachindex(laplace.units.members[U])
            start = mblocks[U][mm]
            start < 0 && continue
            d = randn(rng, nh)
            q = hook.q[mm]
            if q > 0
                F = _ctsem_cholesky(copy(hook.A[mm]), q)
                if F.ok
                    e = _jmap_usolve(F, d[1:q])
                    full = zeros(nh)
                    seen = falses(nh)
                    for (c, item) in enumerate(hook.items[mm])
                        full[item] = hook.dhat[mm][c] + e[c]
                        seen[item] = true
                    end
                    for j in 1:nh
                        seen[j] || (full[j] = d[j])
                    end
                    d = full
                end
            end
            for p in axes(B, 1)
                acc = 0.0
                for j in 1:nh
                    acc += B[p, j] * d[j]
                end
                dev[start + p] += acc
            end
        end
    end
    return ok
end

################################################################################
# The sampler
################################################################################

"""
    _JMapLearnReport(reporter, callback, total, nchains; details)

The learning windows' progress, reported as one phase counted over the whole
schedule (`total` iterations a chain). It is the callback every chain of each
window calls (`_run_chains`, rate-limited there), and maps that window's own
counts -- warm-up from one, then draws from one -- onto the schedule:
`offset` is the iterations a chain before this window, `nwarmup` this
window's warm-up, both set as it starts. It prints on `reporter` and hands the caller's callback the
same five fields under the phase `"learning"`, which is all a worker process
reports through (`.ctBackendProgressFileWriter()`). Reported as they came,
the counts would restart eight times; reported not at all, as until
2026-11-18, the line was blank from the sampler's start to its kept draws --
hours on a hard model -- and a run in worker processes showed nothing then.

Every chain reports (`_JMapChainWatch`, `_run_chains`' `chain_callback`), one
at a time under `lock`, and the count is the chains' mean position: a window
ends when its last chain does, and chain 1 alone, as it reported until
2026-11-22, fell silent whenever it finished first -- 15 minutes on a
simulated analogue of the hc-wellbeing reanalysis while three chains finished
window 2, and on the reanalysis itself hours that read as a silent refit.
Beside it the line gives the window's divergences over every chain, and with
`details` the log density of the chain furthest behind and each chain's
iterations into the window where they differ.
"""
mutable struct _JMapLearnReport
    reporter::CTSEMProgress
    callback::CTSEMCallback
    offset::Int
    nwarmup::Int
    total::Int
    logp::Float64
    at::Vector{Int}
    lps::Vector{Float64}
    divs::Vector{Int}
    details::Bool
    lock::ReentrantLock
end

_JMapLearnReport(reporter::CTSEMProgress, callback::CTSEMCallback, total::Int,
    nchains::Int; details::Bool=false) = _JMapLearnReport(reporter, callback, 0, 0,
        total, NaN, zeros(Int, nchains), fill(NaN, nchains), zeros(Int, nchains),
        details, ReentrantLock())

"""A window's start: every chain at the schedule's `offset`, none diverged."""
function _jmap_learn_window!(r::_JMapLearnReport, nwarmup::Int)
    r.nwarmup = nwarmup
    fill!(r.at, r.offset)
    fill!(r.divs, 0)
    return r
end

function (r::_JMapLearnReport)(c::Int, phase, iteration, total, logp, divergent)
    Base.@lock r.lock begin
        r.at[c] = r.offset + Int(iteration) + (phase == "sampling" ? r.nwarmup : 0)
        r.lps[c] = Float64(logp)
        r.divs[c] = Int(divergent)
        at = sum(r.at) ÷ length(r.at)
        k = argmin(r.at)
        r.logp = r.lps[k]
        div = sum(r.divs)
        lag = maximum(r.at) > minimum(r.at)
        # Printed once the chain shown has finished a transition.
        !isnan(r.logp) && _due(r.reporter) && _progress_line(r.reporter, at, r.total,
            r.details ? @sprintf("logp %11.2f", r.logp) : "", @sprintf("div %d", div),
            r.details && lag ? "chains " * join(r.at .- r.offset, " ") : "")
        _invoke_callback(r.callback, "learning", at, r.total, r.logp, div)
    end
    return nothing
end

"""Chain `c`'s callback into the learning report."""
struct _JMapChainWatch
    report::_JMapLearnReport
    chain::Int
end

(w::_JMapChainWatch)(phase, iteration, total, logp, divergent) =
    w.report(w.chain, phase, iteration, total, logp, divergent)

"""
    _JMapStageReport(phase, label, line, callback, logp)

A window-end refit stage's progress, `(done, total)` at a time: its rows
(`"scoring"`, `_jmap_refit`) or theta's triangular fit (`"mapping"`,
`_jmap_learn_tri`), printed on the run's `line` and handed to the caller's
callback under that phase with the learning line's last log density (the
furthest-behind chain's), which is what the
line and a worker process report until the chains run again. After window 2
on the reanalysis the two ran 13 hours with nothing printed.
"""
mutable struct _JMapStageReport
    reporter::CTSEMProgress
    callback::CTSEMCallback
    phase::String
    logp::Float64
end

_JMapStageReport(phase::String, label::String, line::CTSEMSampleLine, callback,
    logp::Float64) = _JMapStageReport(_sample_stage(line, label),
        CTSEMCallback(callback; every=1.0), phase, logp)

function (r::_JMapStageReport)(done, total)
    _due(r.reporter) && _progress_line(r.reporter, done, total)
    _invoke_callback(r.callback, r.phase, done, total, r.logp, 0)
    return nothing
end

################################################################################
# Learning the units' parts
################################################################################

"""The draws learning reads from `stages` (each its map and chains, `nothing`
where there was none): at most `n` of the chains that moved, spread evenly
through them, as `(stage, chain, draw)`. The refits' rows, the choice of the
units' functions and the units' scale all read their draws through this."""
function _jmap_picks(stages, n::Int, npar::Int)
    picks = Tuple{Int,Int,Int}[]
    for (k, sg) in enumerate(stages)
        sg === nothing && continue
        moved = _jmap_moved(sg.results, npar)
        for (c, r) in enumerate(sg.results)
            moved[c] || continue
            for t in axes(r.draws, 2)
                push!(picks, (k, c, t))
            end
        end
    end
    np = length(picks)
    return np > n ? picks[unique(round.(Int, range(1, np; length=n)))] : picks
end

"""The latent draws `_jmap_picks` takes from `stages`, carried into `m`, a
column each."""
function _jmap_carried(m::CTSEMJointMap, stages, n::Int)
    cols = Vector{Float64}[]
    for (k, c, t) in _jmap_picks(stages, n, m.npar)
        sg = stages[k]
        x = sg.results[c].draws[:, t]
        try
            push!(cols, sg.map === m ? x : _jmap_carry(sg.map, m, x))
        catch err
            _ctsem_must_propagate(err) && rethrow()
        end
    end
    return isempty(cols) ? zeros(m.sampler.ndim, 0) : reduce(hcat, cols)
end

"""The fewest exact solves in a batch of the units' functions: the first
batch's must fix the members' bases (40 solves not held out, a quarter held)."""
const _JMAP_FN_BATCH = 64

"""
    _jmap_learn_units(m, latest, stages, cfg; logp)

The units' learnt parts on `m` (sample_map_units.jl), from posterior draws,
each where `cfg` asks for it and none on a placed map: the members' summaries
as functions of theta, fitted to exact solves at draws of theta from the
stretch `latest` (up to `cfg.unit_draws` of them, half as many once the store
`cfg.fncache` holds solves) and to every solve held (`_jmap_fit_unitfns`), and
taken unit by unit where they describe the draws of `stages` better
(`_jmap_choose_unitfns`); then the units' scale from at most 800 of those
draws (`_jmap_carried`, `_jmap_learn_scale`). Both read the draws of `stages`
through `_jmap_picks`. Run once the learning windows end and at each refit
during the kept draws.

The solves are made in batches of at least `_JMAP_FN_BATCH`, the functions
fitted and chosen after each, and the next batch made only where the last one
paid (`_jmap_fn_pays!`). Where solves are held, the functions are first
refitted to them and chosen on these draws, which decides whether a run that
stopped solving starts again. Each step reports its progress as the learning
windows' do, under `logp` (the learning line's last log density), which also
lets an interrupt through. Returns the map, the solves' cost in full passes,
and what the functions and the scale learnt (`nothing` for one not learnt).
"""
function _jmap_learn_units(m::CTSEMJointMap, latest, stages, cfg; logp::Float64=NaN)
    none = (m=m, extra=0, functions=nothing, scale=nothing)
    m.placed && return none
    report(phase, label="refitting the map") = _JMapStageReport(phase, label, cfg.line,
        cfg.progress_callback, logp)
    extra = 0
    functions = nothing
    if cfg.unit_functions
        store = cfg.fncache
        n = _jmap_cache_empty(store) ? cfg.unit_draws : cld(cfg.unit_draws, 2)
        nb = max(1, n ÷ _JMAP_FN_BATCH)
        Thf, heldf, bf = _jmap_fn_rows((latest,), n, m.npar; batches=nb)
        mchosen = m
        solves = 0
        batches = 0
        decided = nothing
        b = _jmap_cache_empty(store) ? 1 : 0
        while b <= nb
            cols = findall(==(b), bf)
            at = time()
            solving = report("solving", b == 0 ? "refitting the map" :
                @sprintf("refitting the map, batch %d of %d", b, nb))
            fnfit, fitinfo = _jmap_fit_unitfns(m, Thf[:, cols], heldf[cols];
                progress=solving, cache=store)
            made = fitinfo === nothing ? 0 : fitinfo.solves
            extra += made * _jmap_solve_passes(m)
            solves += made
            batches += made > 0
            fitinfo === nothing || (functions = fitinfo)
            chose = nothing
            if fnfit !== nothing
                mfn, chose = _jmap_choose_unitfns(m, fnfit, stages;
                    progress=report("choosing"))
                if chose !== nothing
                    functions = merge(fitinfo, chose)
                    # A map the choice leaves without functions, as it was, is
                    # kept as it is.
                    mchosen = (mfn.fns === nothing && m.fns === nothing) ? m : mfn
                end
            end
            secs = time() - at
            store.secs += secs
            if chose === nothing
                # Too few solves to fit yet: the next batch, unless the run
                # has stopped solving.
                (b == 0 && store.stopped) && break
                b += 1
                continue
            end
            ahead = count(==(b < nb ? b + 1 : max(b, 1)), bf)
            decided = _jmap_fn_pays!(store, chose, made, secs, ahead, time() - cfg.t0)
            _sample_detail(cfg.line, "  the units' functions after ",
                length(store.theta), " solves: ", chose.taken, " of ", chose.units,
                " units take them, log density a draw ", round(decided.gain; sigdigits=3),
                " above the fixed summaries; the last batch saves ",
                round(100 * decided.value; sigdigits=2), "% of the sampling, the next costs ",
                round(100 * decided.cost; sigdigits=2), "%",
                b < nb ? (decided.pays ? ": solving on" : ": no more solves") : "")
            decided.pays || break
            b += 1
        end
        functions === nothing || (functions = merge(functions, (solves=solves,
            batches=batches, stopped=store.stopped, saves=store.value,
            next_cost=decided === nothing ? NaN : decided.cost)))
        m = mchosen
    end
    scale = nothing
    if cfg.unit_scale
        m, scale = _jmap_learn_scale(m, _jmap_carried(m, stages, 800))
    end
    return (m=m, extra=extra, functions=functions, scale=scale)
end

"""What `_jmap_learn_units` learnt (`units`), in detail (`_sample_detail`)."""
function _jmap_units_lines(line::CTSEMSampleLine, units)
    fn = units.functions
    if fn !== nothing && haskey(fn, :taken)
        _sample_detail(line, "  the units' functions: ", fn.taken, " of ", fn.units,
            " units take them (", fn.combinations, " combinations of theta's features, ",
            "curvatures varying in ", round(fn.q_mean; digits=1),
            " directions on average; log density a draw ",
            round(fn.score_chosen - fn.score_today; sigdigits=3),
            " above the fixed summaries over ", fn.draws, " draws)")
    end
    sc = units.scale
    sc === nothing || _sample_detail(line, "  the units' scale: moves with sd ",
        round(sc.sd; sigdigits=2), " over ", sc.rows, " draws, ",
        round(sc.residual; sigdigits=2), " left")
    return nothing
end

################################################################################
# Learning while the kept draws are drawn
################################################################################
#
# The learning windows throw their draws away. With `keep_learning` the map
# goes on learning during the kept draws instead: at 160, 320, 640, ... kept
# draws a chain it learns from every kept draw so far what the windows and the
# end of learning learn -- the members' fixed summaries and theta's map
# (`_jmap_relearn`), then the units' learnt parts (`_jmap_learn_units`) -- so
# each refit moves the map less as the draws accumulate. Without it no refit
# falls due, and the kept draws are drawn under the map learning ended with. Each chain goes on from its own state carried to the new map,
# after a short re-tuning of its step. A fixed map's sampler targets the
# posterior exactly, the change of variables being exact; refits at doubling
# intervals from more draws each time are adaptation that diminishes, under
# which the chains still converge to it (Roberts & Rosenthal 2007). A draw is
# read through the map that drew it. The units' functions are fitted to every
# exact solve made so far: a solve depends on theta alone.
#
# A leading stretch drawn under a map that fits poorly -- the units' spread at
# `_JMAP_FIT_SPREAD_BAR` or past it -- is dropped as warm-up: the map still
# learns from it, and the estimate does not read it. Kept, a stretch that
# mixes slowly lowers the estimated effective size of the whole chain, whose
# estimate assumes one rate throughout, by more than its own draws add: on the
# random-drift fixture a first stretch at a spread of 33 left 17 effective
# draws of 1,200 a chain, and 103 with it dropped.
#
# On the race of 2026-12-07/08 (review/SAMPLING-map-corrections-race-2026-12-07.md)
# learning was level with a map fixed after the windows on the 11 test models
# and ahead on the hc-wellbeing stand-ins, in rate and accuracy. A stretch
# after a refit sometimes fit worse than the one before; the map from before
# the refit, run beside it from the same states, had as many such stretches,
# so no check at refit time is kept.

"""The kept draws' state: the map in use (`m`), the finished segments of
draws, the map each was drawn under and whether it was dropped, theta at each
finished segment's draws chain by chain in the loadings' signs at the estimate
(what the stopping rule reads), the segment under `m` (`held`), draws a chain
in the finished segments, the draws a chain at which the next refit is due
(`typemax(Int)` for none), the draws of theta that theta's triangular map is
learnt from, the refits' cost in full passes and a record of each refit."""
mutable struct _JMapKept{M<:CTSEMJointMap}
    m::M
    maps::Vector{M}
    segments::Vector{Vector{_ChainResult}}
    dropped::Vector{Bool}
    thetas::Vector{Vector{Matrix{Float64}}}
    held::Vector{_ChainResult}
    done::Int
    next::Int
    pooled::Matrix{Float64}
    extra::Int
    log::Vector{NamedTuple}
end

"""Theta at each chain's draws under `m`, a matrix a chain, in the loadings'
signs at the estimate."""
_jmap_segment_thetas(m::CTSEMJointMap, results::Vector{_ChainResult}) =
    Matrix{Float64}[_jmap_align!(m, _jmap_thetas(m, Matrix{Float64}(view(r.draws, 1:m.npar, :))))
                    for r in results]

"""Every kept draw's theta so far, dropped segments left out, chain-major, as
the stopping rule reads it."""
function _jmap_kept_pool(st::_JMapKept)
    current = _jmap_segment_thetas(st.m, st.held)
    cols = Matrix{Float64}[]
    for c in eachindex(st.held)
        for k in eachindex(st.thetas)
            st.dropped[k] || push!(cols, st.thetas[k][c])
        end
        push!(cols, current[c])
    end
    return reduce(hcat, cols)
end

"""A refit's learning during the kept draws, from every kept draw so far
(`stages`, each segment's map and chains): the members' fixed summaries and
theta's map (`_jmap_relearn`), then the units' learnt parts
(`_jmap_learn_units`), the stretch just drawn (`results`, under `m`) the one
their new solves are made at. Returns the map and what each step did."""
function _jmap_kept_learn(m::CTSEMJointMap, st::_JMapKept, stages, results, rng, cfg)
    re = _jmap_relearn(m, _jmap_carried(m, stages, cfg.maxrows), st.pooled, rng, cfg, NaN)
    refit, rows = re.refit, re.rows
    units = _jmap_learn_units(re.m, (map=m, results=results), stages, cfg)
    fn = units.functions
    return (m=units.m, refit=refit, rows=rows, extra=rows + units.extra,
        taken=(fn !== nothing && haskey(fn, :taken)) ? fn.taken : -1,
        scale_sd=units.scale === nothing ? NaN : units.scale.sd)
end

"""
    _jmap_kept_refit!(st, chains, rng, seed, cfg)

The map refitted from every kept draw so far, dropped segments included, as
the learning windows and the end of learning fit it, and the chains carried to
it and re-tuned (`cfg.nsettle` warm-up iterations, kept by no one): the
finished segment joins `st.segments`, dropped where it leads and the units'
spread in it is at the bar or past it (`cfg.drop`), and the next refit is due
at twice the draws a chain has kept. The chains' coreset, where they have one,
is refitted with it (`_jmap_learn_coreset!`).
"""
function _jmap_kept_refit!(st::_JMapKept, chains::_JMapChains, rng,
    seed::Integer, cfg)
    at = time()
    m = st.m
    npar = m.npar
    results = st.held
    n = size(results[1].draws, 2)
    th = _jmap_segment_thetas(m, results)
    reading = _jmap_fit_reading(results, reduce(hcat, th), npar, cfg.unitranges)
    drop = cfg.drop && all(st.dropped) && isfinite(reading.spread) &&
        reading.spread >= _JMAP_FIT_SPREAD_BAR
    push!(st.maps, m)
    push!(st.segments, results)
    push!(st.dropped, drop)
    push!(st.thetas, th)
    st.done += n
    stages = [(map=st.maps[k], results=st.segments[k]) for k in eachindex(st.segments)]
    moved = _jmap_moved(results, npar)
    st.pooled = hcat(st.pooled, reduce(hcat, th[moved]))
    onto = _jmap_coreset_columns(chains)
    # A refit that fails keeps the map the chains are on, so the draws kept so
    # far are not lost with it.
    learnt = try
        _jmap_learn_coreset!(chains, m,
            _jmap_carried(m, (last(stages),), _JMAP_CORESET_DRAWS))
        _jmap_kept_learn(m, st, stages, results, rng, cfg)
    catch err
        _ctsem_must_propagate(err) && rethrow()
        _sample_note!(cfg.line, "  refitting the map after ", st.done,
            " kept draws a chain failed, so the map was kept as it was: ",
            sprint(showerror, err))
        (m=m, refit=0, rows=0, extra=0, taken=-1, scale_sd=NaN)
    end
    m2 = learnt.m
    refit = learnt.refit
    rows = learnt.rows
    ntaken = learnt.taken
    scale_sd = learnt.scale_sd
    st.extra += learnt.extra
    starts = _jmap_carry_all(m, m2, [r.x for r in results])
    eps = median([r.stepsize for r in results])
    st.held = _sample_chains(length(results), cfg.parallel, seed, cfg.centre, cfg.metric,
        cfg.nsettle, 0, cfg.maxdepth, cfg.target_accept, cfg.maxdelta, 0.0,
        cfg.adapt_metric, cfg.adapt, _jmap_density_for(m2, chains); init_eps=eps,
        starts=starts, line=cfg.line)
    st.m = m2
    st.next = 2 * st.done
    secs = time() - at
    push!(st.log, (draws=st.done, secs=secs, refit=refit, rows=rows,
        units_spread=reading.spread, split=reading.split, dropped=drop,
        function_units=ntaken, scale_sd=scale_sd, stepsize=eps, onto...))
    _sample_detail(cfg.line, "  map refitted after ", st.done,
        " kept draws a chain: ", refit, " summaries refitted",
        ntaken >= 0 ? string(", units' functions in ", ntaken, " units") : "",
        isfinite(scale_sd) ? string(", units' scale moving with sd ",
            round(scale_sd; sigdigits=2)) : "",
        "; random effects' spread since the last refit ",
        round(reading.spread; sigdigits=3),
        drop ? ", so those draws are dropped as warm-up" : "",
        " (", round(secs; digits=1), " s)")
    return nothing
end

"""Every chain extended by `wanted` draws, in pieces that stop at each refit
that falls due (`_jmap_kept_refit!`)."""
function _jmap_kept_grow!(st::_JMapKept, chains::_JMapChains, rng, wanted::Int,
    seed::Integer, cfg)
    left = wanted
    piece = 0
    while left > 0
        have = st.done + size(st.held[1].draws, 2)
        if have >= st.next
            _jmap_kept_refit!(st, chains, rng, seed + 7919 * (length(st.maps) + 1), cfg)
            have = st.done
        end
        k = min(left, st.next - have)
        piece += 1
        cfg.line.draws = have
        st.held = _merge_chains(st.held,
            _continue_chains(length(st.held), cfg.parallel, seed + 17 * piece, k,
                cfg.maxdepth, cfg.maxdelta, _jmap_density_for(st.m, chains), st.held;
                line=cfg.line, progress_callback=cfg.progress_callback))
        left -= k
    end
    return nothing
end

"""
    _jmap_final(m, chains, ...; keep_learning)

The kept draws, from map `m`: a re-tuning warm-up and `ndraws` a chain from
`starts`, then extended by the one stopping rule (`_sample_until_target`)
judged on theta rather than on its latent coordinates. Under `keep_learning`
the map goes on learning while they are drawn (this section's header), the
chains drawn in pieces that stop at each refit (`_jmap_kept_grow!`); without
it no refit falls due. Returns the draws of every segment not dropped, chain
by chain in order (draw `t` drawn under `maps[segment[t]]`) and their number
a chain, the draws a chain the dropped segments held, the rule's trace, the
refits' cost in full passes and their record, and the last map. `resign`
takes the loadings' reference signs from the first stretch of kept draws
(`_jmap_sign_reference`).
"""
function _jmap_final(m::CTSEMJointMap, chains::_JMapChains,
    nchains::Int, seed::Integer, nwarmup::Int, ndraws::Int, init_scale::Float64,
    eps::Float64, starts, min_ess::Float64, mean_ess::Float64, max_draws::Int,
    rhat_target::Float64, t0::Float64, coordinate, rng, pooled::Matrix{Float64}, cfg;
    keep_learning::Bool=true, first_refit::Int=160, resign::Bool=false)
    next = keep_learning ? first_refit : typemax(Int)
    first = min(ndraws, next)
    held = _sample_chains(nchains, cfg.parallel, seed, cfg.centre, cfg.metric, nwarmup,
        first, cfg.maxdepth, cfg.target_accept, cfg.maxdelta, init_scale, cfg.adapt_metric,
        cfg.adapt, _jmap_density_for(m, chains); init_eps=eps, starts=starts,
        line=cfg.line, progress_callback=cfg.progress_callback)
    st = _JMapKept(resign ? _jmap_sign_reference(m, held) : m, typeof(m)[],
        Vector{_ChainResult}[], Bool[],
        Vector{Matrix{Float64}}[], held, 0, next, pooled, 0, NamedTuple[])
    _jmap_kept_grow!(st, chains, rng, ndraws - first, seed + 500, cfg)
    run = _sample_until_target(() -> _jmap_kept_pool(st),
        (wanted, attempt) -> _jmap_kept_grow!(st, chains, rng, wanted,
            seed + 1000 * attempt, cfg),
        nchains, ndraws, min_ess, mean_ess, max_draws, rhat_target, cfg.line; t0=t0,
        coordinate=coordinate)
    kept = [k for k in eachindex(st.segments) if !st.dropped[k]]
    parts = vcat(st.segments[kept], [st.held])
    maps = vcat(st.maps[kept], [st.m])
    results = reduce(_merge_chains, parts)
    segment = reduce(vcat, [fill(k, size(p[1].draws, 2)) for (k, p) in enumerate(parts)])
    dropped = sum(k -> st.dropped[k] ? size(st.segments[k][1].draws, 2) : 0,
        eachindex(st.segments); init=0)
    return (results=results, ndraws=size(results[1].draws, 2), drawn=run.total,
        dropped=dropped, trace=run.trace, maps=maps, segment=segment,
        extra=st.extra, log=st.log, final=st.m)
end

"""Chain `c`'s draw `t` as `(theta, x)` in the loadings' signs at the
estimate, read through the map that drew it (`maps[segment[t]]`)."""
function _jmap_draw_point(maps::Vector, segment::Vector{Int}, results::Vector{_ChainResult})
    return function (c, t)
        mp = maps[segment[t]]
        return _jmap_reflect!(mp, _jmap_point(mp, view(results[c].draws, :, t))...)
    end
end

"""
NUTS through the map after its first learning window (`ctsem_sample_map` with
`first_only`): the window's chains, for the same call to go on from
(`resume`), and where each chain's draws are centred. `distance` is a chain
mean's squared distance from the estimate, in theta's latent coordinates under
the starting map, whitened by the Hessian the caller handed in, and in the
wider of that Hessian's normal and the window's own spread
(`_jmap_window_distances`); NaN for a chain that stopped, and with no Hessian,
whose whitening is not the estimate's marginal covariance. A mean past `bar`
lies where neither reaches: the posterior's mass is centred away from the
estimate, which no curvature at the estimate can show (R's check for a higher
maximum, `.ctBackendMaximumCheck()`, climbs the fit's objective from
`means`). The distance is the parameters' alone where missing TI predictor
values are sampled beside them (`_jmap_parameters`); `means` holds both.
`map` is the starting map and `extra` its cost (`_jmap_build`), kept so that
going on neither builds it again nor differs by what a second build's mode
solves would; `chains` is what the chains carry between stages, their
gradients counted so far and their coreset (`_JMapChains`).
"""
struct CTSEMMapStart{M,C}
    map::M
    extra::Int
    chains::C
    results::Vector{_ChainResult}
    gradients::Int
    secs::Float64
    bar::Float64
    distance::Vector{Float64}
    means::Matrix{Float64}
    flagged::Vector{Bool}
end

"""
    _jmap_parameters(m)

How many of theta's leading positions are the fit's parameters: all of them,
or those before the first sampled missing TI predictor value, which R places
past every other free position (`.ctJuliaTIMissingSampled()`). The fit's
objective has no coordinate for such a value. Under the starting map, whose
whitening is lower triangular in parameter order, the leading latent
coordinates of a theta are its parameters whitened by their own covariance,
the values integrated out of the Hessian's normal.
"""
_jmap_parameters(m::CTSEMJointMap) = min(m.npar,
    minimum(m.sampler.laplace.objective.ti_missing_parameter; init=m.npar + 1) - 1)

function _jmap_start(m::CTSEMJointMap, extra::Int, chains::_JMapChains,
    results::Vector{_ChainResult}, moved, secs::Float64, bar::Float64, metric::Bool)
    npar = m.npar
    means = zeros(npar, length(results))
    distance = fill(NaN, length(results))
    # Read in the loadings' signs at the estimate (`_jmap_align!`), in the
    # parameters' latent coordinates under the starting map.
    parameters = 1:_jmap_parameters(m)
    windows = Matrix{Float64}[]
    for (c, r) in enumerate(results)
        thetas = _jmap_align!(m, _jmap_thetas(m, Matrix{Float64}(view(r.draws, 1:npar, :))))
        means[:, c] .= vec(sum(thetas; dims=2)) ./ size(thetas, 2)
        push!(windows, reduce(hcat, [_jmap_theta_inverse(m, view(thetas, :, t))[parameters]
                                     for t in axes(thetas, 2)]))
    end
    if metric
        within = _jmap_window_distances(windows, collect(Bool, moved))
        for c in eachindex(results)
            moved[c] && (distance[c] = within[c])
        end
    end
    flagged = [bar > 0 && isfinite(d) && d > bar for d in distance]
    return CTSEMMapStart(m, extra, chains, results, chains.count[] + extra, secs, bar,
        distance, means, flagged)
end

"""
Each chain's squared distance from the estimate over a window, from its draws
in latent coordinates whitened at the estimate (`windows`, a matrix a chain):
its mean against the wider, direction by direction, of the Hessian's normal
there (the identity) and the window's spread within the chains that moved
(`spread`), i.e. `m' (V max(L, 1) V')^-1 m` for that spread's eigenvectors `V`
and eigenvalues `L`. The bar on it (R's `.ctMaximumBar()`, the 0.999 point of a
draw of the Hessian's normal) holds for the mean of any number of a chain's
draws while the posterior is no wider than that normal; where it is wider
along a direction the chains cross slowly, the mean is near one draw of it and
the Hessian's metric alone put it past the bar often. On test-julia-sample.R's
random-drift fixture (centred at the estimate, sds up to 4.6 times the
Hessian's) that metric flagged 23 runs of 80 and this one none, its largest
26.1 of 27.9; on the affect pilot's window (a higher maximum 41.6 nats up) the
two chains read about 2,400 and 3,000 of 950 here against 4,500 and 5,400
(review/OPEN.md, 2026-11-22). The spread between chains is left out, so that
one chain that finds another basin while the others stay counts as found.
"""
function _jmap_window_distances(windows::Vector{Matrix{Float64}}, spread::AbstractVector{Bool})
    means = Vector{Float64}[vec(sum(W; dims=2)) ./ size(W, 2) for W in windows]
    distance = Float64[sum(abs2, w) for w in means]
    blocks = Matrix{Float64}[]
    for c in eachindex(windows)
        n = size(windows[c], 2)
        (spread[c] && n > 1) || continue
        push!(blocks, (windows[c] .- means[c]) ./ sqrt(n - 1))
    end
    isempty(blocks) && return distance
    X = reduce(hcat, blocks) ./ sqrt(length(blocks))
    all(isfinite, X) || return distance
    F = svd(X)
    for c in eachindex(means)
        z = transpose(F.U) * means[c]
        inside = 0.0
        scaled = 0.0
        for j in eachindex(z)
            inside += z[j]^2
            scaled += z[j]^2 / max(F.S[j]^2, 1.0)
        end
        distance[c] = max(distance[c] - inside, 0.0) + scaled
    end
    return distance
end

"""
    ctsem_map_centre(start)

What R reads of a `CTSEMMapStart`: the bar, each chain's squared distance and
whether it is past the bar, the chains' mean theta (a column a chain), and
what the window cost.
"""
ctsem_map_centre(s::CTSEMMapStart) = (bar=s.bar, distance=s.distance, means=s.means,
    flagged=s.flagged, gradients=s.gradients, secs=s.secs,
    draws=size(s.results[1].draws, 2), nchains=length(s.results))

export ctsem_map_centre

"""
    ctsem_sample_map(laplace, values; kwargs...)

Sample the joint posterior through a learnt map (this file's header). `laplace`
is the hybrid objective where the model has effects the filter integrates, the
layer otherwise. The keywords every sampler takes are the chains (`nchains`,
`nwarmup`, `ndraws`, `seed`, `init_scale`, `stepsize`), the trajectory
(`maxdepth`, `target_accept`, `maxdelta`), `hessian`, the stopping rule
(`min_ess`, `mean_ess`, `max_draws`, `rhat_target`, `_sample_until_target`),
`coordinate` (another process deciding it) and the progress report: `verbose`
prints one line for the whole run (`CTSEMSampleLine`), through `progress_sink`
where one is given, and `progress_details` what each stage found as well. A
call for the first window alone (`first_only`) leaves the line open for the
call that goes on from it. The map's: `windows`
(draws a chain in each learning window, after `nwarmup` warm-up iterations on
the map from the fit), `nsettle` (the re-tuning warm-up after each refit and
before the kept draws), `ncheck` (a check window under the final map),
`maxrows` (the most draws a refit reads), `cross` (each member's summary
coupled to the free parameters outside its effects), `report` (the layer's
objective, whose layout the effects are reported in: a unit whose effects are
all integrated has no block on the hybrid objective), `theta_map` (theta's
triangular map learnt; false keeps its whitening alone).

`first_only` returns after the first window's draws, before anything is learnt
from them, as a `CTSEMMapStart`: where each chain is centred against
`centre_bar` (`ctsem_map_centre`). The same call with that as `resume` goes on
from those draws, to the draws an uninterrupted call returns. So a caller can
act on the first window before the rest is paid for, and a run it lets go on
loses nothing.

Returns the samplers' record (`_sample_result`), with the draws of theta and, with
`save_effects`, of the natural deviations, plus the map's: `gradients` (every
density evaluation and score pass, in gradients), the learning windows, the
kept draws' gradients and how well the final map fits them (`kept`,
`_jmap_fit_reading`), the last full window's reading with the direction the
map fits worst along where that reading says it fits poorly (`learnt`,
nothing otherwise), and the most parents a component of theta's map
conditions on (`theta_parents`, -1 without a map).

`parameter_names` names theta's coordinates in the window lines. `notice`,
given, is called with `learnt` once learning ends, where it is not nothing,
before the kept draws start.

The map's parts (this file's header) are each on by default and each switched
off by name, to compare against: `cell_coupling` (with `cross`) moves each
member's linear term through the model cells its effects reach
(sample_map_cells.jl), against a straight line in theta alone;
`unit_functions` learns members' summaries as functions of theta, at
`unit_draws` exact solves (`_jmap_fit_unitfns`), and `unit_scale` the units'
scale (`_jmap_learn_scale`), both once the windows end (`_jmap_learn_units`);
`keep_learning` runs the learning again during the kept draws
(`_jmap_final`) and drops a leading stretch drawn under a map that
fits poorly. The record says what the functions and the scale learnt
(`functions`, `scale`), lists each refit (`relearned`) and the draws a chain
dropped (`relearn_dropped`).

`placed` places every unit of one block at its mode and curvature at the
evaluated parameters (`_jmap_place`), at 9 to 20 times a gradient's cost; by
name alone, since a switch on the units' spread fired where placing cost 18
times the run (review/SAMPLING-map-corrections-race-2026-12-07.md). A placed
map learns neither functions nor a scale.

`handover` starts the kept draws from another sampler's map and states, with
no learning windows (`windows = Int[]`, `ncheck = 0`): `map` (a map of this
objective's sampler), `starts` (a latent point under it a chain), `stepsize`
and `pooled` (draws of theta in the loadings' signs at the estimate, which
theta's map is learnt from with those of the kept draws). With `terms` and
`totals`, the units' terms at some of those draws (a column a draw) and their
sums, the chains' first coreset is fitted to them. Tempered SMC hands over its
last stage's map and particles (sample_smc_joint.jl). `nwarmup` is then the
re-tuning warm-up before the kept draws.

`fixed` keeps the map built from the fit and learns nothing: no learning
windows, no check window, and no refit during the kept draws, whatever
`windows`, `unit_scale`, `unit_functions` and `keep_learning` say. That is
NUTS with a fixed metric: theta whitened by the Hessian handed in, each
unit's effects centred and scaled by its summary at the estimate (or placed,
with `placed`). `nwarmup` is then the chains' whole warm-up, and
`adapt_metric` re-estimates theta's metric over it where it is 150 iterations
or more (`_adapt_windows`); with the map learnt, no warm-up is that long and
`adapt_metric` does nothing.

`fromstart` samples from `values` with nothing known of the posterior there,
as Stan does: no map (`_jmap_identity`), and over `nwarmup` a metric for every
block of coordinates, theta's, each unit's effects' and each innovation's,
estimated in Stan's windows (`_adapt_windows`, which need 150 iterations)
unless `adapt_metric` is FALSE.
`hessian` is not read. `init_scale` is the spread of the chains' starts about
`values`, effects' and innovations' coordinates among them, so a small one
starts every chain near `values` with the effects near their means. The
loadings' signs are read against the draws' own (`_jmap_sign_reference`).

`coreset` lets the chains move on a coreset of the units, each draw's endpoint
tested against the full density, where the parameters are the whole vector
sampled (sample_map_coreset.jl), with the map learnt or `fixed`; false takes
every unit at every step, for the same posterior, and is what that is checked
against. Ignored where effects are drawn. The record says what the chains
ended on (`coreset_size` and its fellows, `_surrogate_record`) and what the
run cost in full gradients (`full_gradients`, beside the count of gradients
taken on either density, `gradients`).

`states` draws the latent states as well (`intoverstates = FALSE`): the
state-explicit objective on `laplace`'s filter objective, `laplace` a view with
no effects of its own. The innovations are standard normal coordinates the map
leaves as they are, and the record reports the states they imply, their mean
and sd at each row of the data (`states_mean`, `states_sd`).
"""
function ctsem_sample_map(laplace::CTSEMLaplaceObjective, values::AbstractVector;
    npar::Integer=length(values), nchains::Integer=4, nwarmup::Integer=75,
    ndraws::Integer=500, maxdepth::Integer=10, target_accept::Real=0.8,
    maxdelta::Real=1000.0, seed::Integer=20260828, init_scale::Real=1.0,
    fromstart::Bool=false, adapt_metric::Bool=fromstart, save_effects::Bool=false,
    hessian::Union{Nothing,AbstractMatrix}=nothing, verbose::Bool=false,
    min_ess::Real=0.0, mean_ess::Real=0.0, max_draws::Integer=0,
    rhat_target::Real=1.01, progress_overwrite::Bool=true, progress_callback=nothing,
    progress_sink=nothing, progress_details::Bool=false, stepsize::Real=0.0,
    coordinate=nothing,
    windows::Union{Nothing,AbstractVector{<:Integer}}=nothing, nsettle::Integer=25,
    ncheck::Integer=25, maxrows::Integer=400, cross::Bool=true,
    report::Union{Nothing,CTSEMLaplaceObjective}=nothing, theta_map::Bool=true,
    first_only::Bool=false, centre_bar::Real=0.0,
    resume::Union{Nothing,CTSEMMapStart}=nothing, handover::Union{Nothing,NamedTuple}=nothing,
    parameter_names::AbstractVector=String[], notice=nothing, placed::Bool=false,
    unit_scale::Bool=true, unit_functions::Bool=true, unit_draws::Integer=320,
    keep_learning::Bool=true, cell_coupling::Bool=true, fixed::Bool=false,
    coreset::Bool=true, states::Union{Nothing,CTSEMJointObjective}=nothing)
    _laplace_refuse_ti(laplace, "NUTS through the learnt map")
    t0 = time()
    forward0 = ctsem_forward_gradients()
    explosive0 = ctsem_explosive_passes()
    nchains = Int(nchains); nwarmup = Int(nwarmup); ndraws = Int(ndraws)
    _check_sample_arguments(nchains, ndraws, target_accept; nwarmup=nwarmup)
    sampler = ctsem_sampler(laplace, npar; states=states)
    npar = sampler.npar
    D = sampler.ndim
    nstates = _sample_nstates(sampler)
    theta0 = collect(Float64, values)[1:npar]
    unlearnt = fixed || fromstart
    width = _laplace_ensure_pool!(laplace)
    parallel = nchains > 1 && Threads.nthreads() > 1

    # Theta's whitening: the marginal covariance, from the Hessian the caller
    # hands in (the fit's, rescaled by its check where it has one), its flat
    # directions bounded by the prior; the conditional block where none is given.
    prec = _ctsem_prior_precision(laplace.objective, npar)
    # Names of their own here: `th` and `Ls` again would make the draw loop's
    # below, which a closure there captures, function locals assigned twice,
    # each a `Core.Box`.
    (handover !== nothing && (windows === nothing || !isempty(windows) || ncheck > 0 ||
        resume !== nothing || first_only)) && throw(ArgumentError(
        "a handover's chains go straight to the kept draws: windows = Int[] and ncheck = 0"))
    # A call going on from its first window (`resume`) takes that window's map,
    # and one handed another sampler's (`handover`) that map.
    built = if handover !== nothing
        handover.map.sampler.laplace === laplace ||
            throw(ArgumentError("handover is another objective's map"))
        (handover.map::CTSEMJointMap{typeof(sampler)}, 0)
    elseif resume !== nothing
        resume.map.sampler.laplace === laplace ||
            throw(ArgumentError("resume is another objective's first window"))
        (resume.map::CTSEMJointMap{typeof(sampler)}, resume.extra)
    elseif fromstart
        (_jmap_identity(sampler, theta0), 0)
    elseif hessian === nothing
        th0 = _laplace_extend(laplace, theta0)
        Ls0 = _laplace_popchols(th0, laplace.spec)
        _laplace_parallel(laplace, 1:sampler.nunits) do U
            _laplace_solve_unit_mode!(laplace, U, th0, Ls0)
            return true
        end
        _jmap_build(sampler, theta0,
            _conditional_population_covariance(sampler, th0, Ls0, nothing); cross=cross,
            placed=placed, cells=cell_coupling)
    else
        H = Matrix{Float64}(hessian)[1:npar, 1:npar]
        _jmap_build(sampler, theta0,
            _prior_bounded_covariance(Symmetric(-(H .+ transpose(H)) ./ 2), prec); cross=cross,
            placed=placed, cells=cell_coupling)
    end
    m, extra = built

    ranges = UnitRange{Int}[1:npar]
    covs = Matrix{Float64}[Matrix{Float64}(I, npar, npar)]
    for U in 1:sampler.nunits
        r = _sample_urange(sampler, U)
        isempty(r) && continue
        push!(ranges, r)
        push!(covs, Matrix{Float64}(I, length(r), length(r)))
    end
    unitranges = ranges[2:end]
    for j in _sample_srange(sampler)
        push!(ranges, j:j)
        push!(covs, ones(1, 1))
    end
    metric = _metric_from_covariances(ranges, covs)
    adapt = [fromstart || b == 1 for b in eachindex(ranges)]
    parnames = length(parameter_names) == npar ? String.(parameter_names) :
        [string("theta", j) for j in 1:npar]
    line = _sample_line(verbose, progress_overwrite, progress_sink, progress_details,
        resume === nothing ? 0.0 : resume.secs)
    # Draws have a total to count to only where no target ends the run.
    line.total = (coordinate !== nothing || min_ess > 0 || mean_ess > 0) ? 0 : ndraws
    (resume === nothing && handover === nothing) &&
        _sample_detail(line, fromstart ? "Sampling from the starting values: " :
            fixed ? "Sampling through the map built from the fit: " :
            "Sampling through a learnt map: ",
        nchains, " chain(s), ",
        D, " dimensions (", npar, " population + ", D - npar,
        nstates > 0 ? " innovations of the latent states), " : " effects), ",
        width, " worker(s) shared")

    rng = Random.Xoshiro(UInt64(seed) + 0x6a6d6170)
    centre = zeros(D)
    starts = handover === nothing ? nothing : handover.starts
    eps = handover === nothing ? Float64(stepsize) : Float64(handover.stepsize)
    windowlog = NamedTuple[]
    # Theta's triangular map is learnt from the windows' pooled draws, over a
    # third window.
    learn = theta_map
    (unlearnt && (first_only || resume !== nothing || handover !== nothing)) &&
        throw(ArgumentError("fixed and fromstart learn no map: there is no " *
            "first window to return or go on from, and no handover to take"))
    windows = unlearnt ? Int[] :
        windows === nothing ? (learn ? [40, 80, 160] : [40, 80]) : windows
    # What learning reads once the windows end and during the kept draws: how
    # the chains run, what is learnt, the store of exact solves the units'
    # functions are fitted to, and where progress is reported.
    cfg = (parallel=parallel, centre=centre, metric=metric, nsettle=Int(nsettle),
        maxdepth=Int(maxdepth), target_accept=Float64(target_accept),
        maxdelta=Float64(maxdelta), adapt_metric=adapt_metric, adapt=adapt,
        unitranges=unitranges, maxrows=Int(maxrows), theta_map=learn,
        unit_functions=unit_functions, unit_scale=unit_scale, unit_draws=Int(unit_draws),
        fncache=_jmap_solve_cache(), t0=t0 - (resume === nothing ? 0.0 : resume.secs),
        line=line, progress_callback=progress_callback, drop=coordinate === nothing)
    checking = ncheck > 0 && !isempty(windows)
    # The windows and the check window, reported as one phase; handed to the
    # chains only where something reads it. A loop, not a generator, which
    # would capture `nwarmup`, assigned twice here, in a box.
    nlearn = checking ? Int(nsettle) + Int(ncheck) : 0
    for (w, nw) in enumerate(windows)
        nlearn += (w == 1 ? nwarmup : Int(nsettle)) + Int(nw)
    end
    learning = _JMapLearnReport(_sample_stage(line, "learning the map"),
        CTSEMCallback(progress_callback; every=0.0), nlearn, nchains;
        details=line.details)
    # Its count goes on from the first window's, so its clock does too.
    learning.reporter.started = line.out.started
    watch = (verbose || progress_callback !== nothing) ?
        (c -> _JMapChainWatch(learning, c)) : nothing
    pooled = handover === nothing ? zeros(npar, 0) : Matrix{Float64}(handover.pooled)
    # The first window, where the call is asked for that alone or goes on from
    # one (`CTSEMMapStart`).
    (first_only && isempty(windows)) && throw(ArgumentError(
        "first_only returns after the first learning window, and windows is empty"))
    (resume === nothing || (!isempty(windows) && length(resume.results) == nchains &&
        size(resume.results[1].draws) == (D, Int(windows[1])))) ||
        throw(ArgumentError("resume is not this call's first window"))
    # What the chains carry between stages: their gradients' count and, where
    # the parameters are all that is sampled, the coreset they move on
    # (sample_map_coreset.jl), first fitted at draws of the normal they start
    # in, to the terms a handover brings, or by each chain in its warm-up
    # where no window follows to fit one after.
    chains = resume !== nothing ? _jmap_chains_copy(resume.chains) :
        _jmap_chains(m, Threads.Atomic{Int}(0), nchains, seed, Float64(target_accept),
            coreset, isempty(windows) && handover === nothing)
    counter = chains.count
    if resume === nothing && !isempty(windows)
        _jmap_learn_coreset!(chains, m,
            randn(Random.Xoshiro(chains.seed), D, _JMAP_CORESET_DRAWS); keep=false)
    elseif handover !== nothing && haskey(handover, :terms)
        _jmap_fit_coreset!(chains, CTSEMJointMapDensity(m, counter), handover.terms,
            handover.totals, true)
    end
    fitstage = nothing
    for (w, nw) in enumerate(windows)
        mw = m
        _jmap_learn_window!(learning, w == 1 ? nwarmup : Int(nsettle))
        # A first window handed over (`CTSEMMapStart`) keeps no settled steps,
        # only the one they shared.
        results, settled = (w == 1 && resume !== nothing) ?
            (resume.results, [r.stepsize for r in resume.results]) :
            _jmap_window_chains(nchains, parallel, seed + 101 * w, centre, metric,
            w == 1 ? nwarmup : Int(nsettle), Int(nw), Int(maxdepth), Float64(target_accept),
            Float64(maxdelta), Float64(init_scale), adapt_metric, adapt,
            _jmap_density_for(mw, chains); init_eps=eps, starts=starts,
            chain_callback=watch)
        learning.offset += learning.nwarmup + Int(nw)
        moved = _jmap_moved(results, npar)
        if w == 1 && first_only
            return _jmap_start(m, extra, chains, results, moved, time() - t0,
                Float64(centre_bar), hessian !== nothing)
        end
        # How well the map the window drew in fits; the last full window's
        # reading decides whether learning ends with a word about it.
        Th = _jmap_fit_theta(mw, results)
        reading = _jmap_fit_reading(results, Th, npar, unitranges)
        fitstage = (map=mw, results=results, theta=Th, reading=reading)
        Wl = _pool_draws(results[moved], D)
        onto = _jmap_coreset_columns(chains)
        _jmap_learn_coreset!(chains, mw,
            _jmap_carried(mw, ((map=mw, results=results),), _JMAP_CORESET_DRAWS))
        learn && (pooled = hcat(pooled, _jmap_align!(m, _jmap_thetas(m, Wl[1:npar, :]))))
        re = _jmap_relearn(m, Wl, pooled, rng, cfg, learning.logp)
        m2 = re.m
        extra += re.rows
        starts = _jmap_restarts(m, m2, results, moved, Wl, rng)
        eps = median([r.stepsize for r in results[moved]])
        spread = _jmap_chain_spread(results, settled)
        push!(windowlog, (window=Int(nw), stopped=count(!, moved), refit=re.refit,
            shrink=re.lambda, stepsize=eps, refit_secs=re.refit_secs,
            map_secs=re.map_secs, placed=mw.placed, spread...,
            _jmap_fit_columns(reading)..., onto...))
        _sample_detail(line, "  map window ", w, " of ", length(windows), ": ",
            nw, " draws a chain, ", count(!, moved), " chain(s) restarted, ", re.refit,
            " summaries refitted, step ", round(eps; sigdigits=3), " (settled ",
            round(spread.step_min; sigdigits=3), " to ", round(spread.step_max; sigdigits=3),
            ", tree depth up to ", round(spread.depth_max; digits=1), " on average)",
            _jmap_fit_line(reading, parnames))
        m = m2
    end
    checkstage = nothing
    if checking
        mc = m
        _jmap_learn_window!(learning, Int(nsettle))
        results, settled = _jmap_window_chains(nchains, parallel, seed + 997, centre,
            metric, Int(nsettle), Int(ncheck), Int(maxdepth), Float64(target_accept),
            Float64(maxdelta), 0.0, adapt_metric, adapt,
            _jmap_density_for(mc, chains); init_eps=eps, starts=starts,
            chain_callback=watch)
        moved = _jmap_moved(results, npar)
        Wl = _pool_draws(results[moved], D)
        checkstage = (map=mc, results=results)
        creading = _jmap_fit_reading(results, _jmap_fit_theta(mc, results), npar, unitranges)
        starts = _jmap_restarts(mc, mc, results, moved, Wl, rng)
        eps = median([r.stepsize for r in results[moved]])
        push!(windowlog, (window=0, stopped=count(!, moved), refit=0, shrink=NaN,
            stepsize=eps, refit_secs=0.0, map_secs=0.0, placed=mc.placed,
            _jmap_chain_spread(results, settled)..., _jmap_fit_columns(creading)...,
            _jmap_coreset_columns(chains)...))
    end
    # The units' learnt parts, from the last full window's draws and the check
    # window's (`_jmap_learn_units`).
    fninfo = nothing
    scaleinfo = nothing
    if fitstage !== nothing
        units = _jmap_learn_units(m, fitstage, (fitstage, checkstage), cfg;
            logp=learning.logp)
        extra += units.extra
        fninfo = units.functions
        scaleinfo = units.scale
        _jmap_units_lines(line, units)
        if units.m !== m
            starts = _jmap_carry_all(m, units.m, starts)
            m = units.m
        end
    end
    # Where the last full window says the map fits poorly: the direction it
    # fits worst along, and a word to the caller (`notice`) before the kept
    # draws, which will be slow. Read off the last full window, since the
    # check window's draws are too few for the units' spread. Not where a
    # scale or functions were learnt since: that reading is of a map the kept
    # draws do not use, and what they cost is said from their own reading
    # (`.ctMapFitShortText()`).
    learnt = nothing
    if fitstage !== nothing && fitstage.map.placed == m.placed &&
            m.scale === nothing && m.fns === nothing &&
            _jmap_fit_poor(fitstage.reading)
        before = counter[]
        direction = _jmap_fit_direction(fitstage.map, fitstage.results, fitstage.theta,
            counter)
        learnt = merge(fitstage.reading, (direction_at=direction.at,
            direction=direction.weight, direction_value=direction.value,
            direction_gradients=counter[] - before))
        if notice !== nothing
            try
                notice(learnt)
            catch err
                println(_console(), "  the map's notice failed: ", err)
                flush(_console())
            end
        end
    end
    resumed_secs = resume === nothing ? 0.0 : resume.secs
    learned = time() - t0 + resumed_secs
    learn_gradients = counter[] + extra
    learn_full = _jmap_full_gradients(chains) + extra

    # The kept draws, to the targets, judged on theta: under a map learnt on
    # while they are drawn (`keep_learning`), or under the map learning ended
    # with.
    kept_before = counter[]
    final = _jmap_final(m, chains, nchains, seed,
        isempty(windows) ? nwarmup : Int(nsettle), ndraws, Float64(init_scale), eps,
        starts, Float64(min_ess), Float64(mean_ess), max(Int(max_draws), ndraws),
        Float64(rhat_target), t0, coordinate, rng, pooled, cfg;
        keep_learning=keep_learning && !unlearnt, resign=fromstart)
    extra += final.extra
    mf = final.final
    results = final.results
    nkept = final.ndraws
    kept_gradients = counter[] - kept_before
    kept_secs = time() - t0 + resumed_secs - learned

    # Theta and the natural deviations at every kept draw, in the report
    # objective's layout, in the loadings' signs at the estimate.
    point = _jmap_draw_point(final.maps, final.segment, results)
    reported = _sample_report_effects(laplace, report, sampler, results, nchains,
        nkept, npar, save_effects, seed, line, point)
    pooled = reported.pooled
    hybrid = reported.hybrid
    ndev = length(reported.effects.mean)
    total = nchains * nkept
    trajectory = _sample_report_states(sampler, total,
        k -> point((k - 1) ÷ nkept + 1, (k - 1) % nkept + 1))
    # How well the final map fits, from the kept draws and theta as reported.
    kept = _jmap_fit_reading(results, view(pooled.draws, 1:npar, :), npar, unitranges)
    record = _sample_result(pooled; nchains=nchains, ndraws=nkept, npar=npar,
            ndim=npar + ndev + nstates, maxdepth=Int(maxdepth),
            stepsize=[r.stepsize for r in results],
            target_accept=[r.target for r in results],
            warmup_divergent=[r.warmup_divergent for r in results], trace=final.trace,
            saved_effects=save_effects, effects=reported.effects)
    # Tempered SMC ends its own line.
    line === progress_sink || _sample_line_done!(line, record)
    return merge(record, _surrogate_record(chains.surrogates),
        (sampler="nuts", states_mean=trajectory.mean, states_sd=trajectory.sd,
         # Forward-mode subject gradients and explosive filter passes during
         # this call, which R reads to look for explosive draws.
         forward_gradients=ctsem_forward_gradients() - forward0,
         explosive_passes=ctsem_explosive_passes() - explosive0,
         # The units a coreset is chosen from, 0 where none applies.
         nunits=_jmap_coreset_capable(sampler) ? length(laplace.units.members) : 0,
         map=(gradients=counter[] + extra + (hybrid ? total : 0),
              # What those cost in full gradients, with the full values at the
              # endpoints of draws on a coreset and at its fits' points.
              full_gradients=_jmap_full_gradients(chains) + extra + (hybrid ? total : 0),
              learn_full_gradients=learn_full,
              learn_gradients=learn_gradients, learn_secs=learned,
              # Iterations a chain before its kept draws: the learning
              # schedule and the final phase's warm-up.
              warmup=learning.total + (isempty(windows) ? nwarmup : Int(nsettle)),
              # Whether the map built from the fit was kept, nothing learnt,
              # and whether there was none to build.
              fixed=fixed, fromstart=fromstart,
              windows=windowlog, coordinates=D - npar - nstates, states=nstates,
              integrated=hybrid,
              kept_gradients=kept_gradients, kept_secs=kept_secs, kept=kept, learnt=learnt,
              placed=mf.placed, scale=scaleinfo, functions=fninfo, relearned=final.log,
              relearn_dropped=final.dropped,
              # The most free parameters one member's summary is coupled to:
              # those every subject reads, and its own sampled TI values.
              coupled=length(mf.R) + maximum(length, mf.own; init=0),
              theta_parents=mf.tri === nothing ? -1 :
                maximum(length, mf.tri.parents; init=0))))
end

"""
    ctsem_sample_map(objective::CTSEMObjective, values; kwargs...)

The map on a filter objective: a model without random effects, or one whose
effects the filter carries as states (`intoverpop = 'augmented'`). Its
Laplace view has no effects (`ctsem_laplace_objective` with none: each subject
a unit of none), so the joint posterior is the marginal one and the map is
theta's alone, through the same code as every other target. The view is built
by the call, and one going on from a first window (`resume`) takes that
window's.
"""
function ctsem_sample_map(objective::CTSEMObjective, values::AbstractVector;
    resume=nothing, kwargs...)
    laplace = resume === nothing ? ctsem_laplace_objective(objective) :
        resume.map.sampler.laplace
    laplace.objective === objective ||
        throw(ArgumentError("resume is another objective's first window"))
    return ctsem_sample_map(laplace, values; resume=resume, kwargs...)
end

"""
    ctsem_sample_map(objective::CTSEMJointObjective, values; kwargs...)

NUTS on the state-explicit target (`intoverstates = FALSE`), the joint density
of the parameters and the innovations the latent states are built from.
`values` are the parameters alone: every chain starts its innovations at draws
of their standard normal (within `init_scale` of zero under `fromstart`), and
the parameters are whitened by the marginal Hessian (`hessian`), as on every
target. The map learnt is of the parameters,
so how the innovations depend on them stays in the target: where a Gaussian
indicator's measurement variance nears zero the innovations' posterior narrows
with it, and the chains seldom enter that tail, the map learnt or kept as built
from the fit (`fixed`). A run that missed it can report an R-hat near 1
(CT-SEM's review/SAMPLING-state-explicit-target-2026-12.md).
"""
ctsem_sample_map(objective::CTSEMJointObjective, values::AbstractVector; kwargs...) =
    ctsem_sample_map(objective.objective, values; npar=objective.npar,
        states=objective, kwargs...)

"""
    ctsem_sample_map_check(laplace, values; hessian, cross, seed, nu, h, tri)

The map's exactness at a random latent point, with the map built as
`ctsem_sample_map` builds it from `values`: the latent density's gradient
against central differences (in every population coordinate and `nu` effect
coordinates), and the map's log Jacobian against the log absolute determinant
of its Jacobian by differences, each as the largest error over the largest
entry. Both near zero say the change of variables is exact; for tests. `tri`
puts a random triangular map on theta, after a whitening in a random
coordinate order (`_jmap_order`). `inverse` is the largest error of the latent
point recovered from the point it maps to (`_jmap_inverse`), relative to its
largest entry. `reflect` is the joint density's
change, relative, when every loading column and its units' coordinates are
negated (`_jmap_reflect!`): zero, or NaN without a reduced-rank level.
`cells` builds the members' coupling through their cells, as sampling does
(`cells` in the result counts the members it couples).
"""
function ctsem_sample_map_check(laplace::CTSEMLaplaceObjective, values::AbstractVector;
    hessian::Union{Nothing,AbstractMatrix}=nothing, cross::Bool=true, seed::Integer=1,
    nu::Integer=6, h::Real=1e-5, tri::Bool=false, placed::Bool=false, scale::Bool=false,
    fns::Bool=false, cells::Bool=true,
    states::Union{Nothing,CTSEMJointObjective}=nothing)
    sampler = ctsem_sampler(laplace, length(values); states=states)
    npar = sampler.npar
    theta0 = collect(Float64, values)[1:npar]
    prec = _ctsem_prior_precision(laplace.objective, npar)
    cov = if hessian === nothing
        Matrix{Float64}(I, npar, npar)
    else
        H = Matrix{Float64}(hessian)[1:npar, 1:npar]
        _prior_bounded_covariance(Symmetric(-(H .+ transpose(H)) ./ 2), prec)
    end
    m, _ = _jmap_build(sampler, theta0, cov; cross=cross, placed=placed, cells=cells)
    D = sampler.ndim
    rng = Random.Xoshiro(UInt64(seed))
    if tri
        n = npar
        par = [[j for j in 1:(k - 1) if rand(rng) < 0.6] for k in 1:n]
        coef(sc) = [sc .* randn(rng, length(par[k])) for k in 1:n]
        pairs(sc) = [sc .* randn(rng, length(par[k]) * (length(par[k]) - 1) ÷ 2) for k in 1:n]
        m = _jmap_with(m; tri=_JMapTri(n, par, 0.1 .* randn(rng, n), coef(0.2), coef(0.1),
            pairs(0.1), 0.1 .* randn(rng, n), coef(0.2), 0.2 .* randn(rng, n),
            0.2 .* randn(rng, n)))
        order = randperm(rng, n)
        m = _jmap_with(m; Ct=_jmap_whitening(m.Ct * transpose(m.Ct), order), order=order)
    end
    (scale || fns) && (m = _jmap_random_learnt(m, rng; scale=scale, fns=fns))
    xt = 0.3 .* randn(rng, D)
    d = CTSEMJointMapDensity(m, Threads.Atomic{Int}(0))
    g = zeros(D)
    d(g, xt)
    idx = vcat(1:npar, (npar + 1):min(D, npar + Int(nu)))
    gp = zeros(D)
    gerr = 0.0
    for a in idx
        xp = copy(xt); xp[a] += h
        xm = copy(xt); xm[a] -= h
        gerr = max(gerr, abs((d(gp, xp) - d(gp, xm)) / (2h) - g[a]))
    end
    J = zeros(D, D)
    for a in 1:D
        xp = copy(xt); xp[a] += h
        xm = copy(xt); xm[a] -= h
        theta_p, x_p = _jmap_point(m, xp)
        theta_m, x_m = _jmap_point(m, xm)
        J[:, a] .= (x_p .- x_m) ./ (2h)
    end
    f = _jmap_forward(m, xt)
    ncells = m.cells === nothing ? 0 : count(!isnothing, m.cells)
    expected = _jmap_whitening_logdet(m) + f.ltheta + f.lunits + f.lscale
    numeric = logabsdet(J)[1]
    th0, x0 = _jmap_point(m, xt)
    inverse = maximum(abs, _jmap_inverse(m, th0, x0) .- xt) / max(maximum(abs, xt), 1e-300)
    gx = zeros(D)
    v0 = ctsem_sample_density!(gx, sampler, x0)
    reflect = if isempty(_jmap_loading_columns(m))
        NaN
    else
        _, x1 = _jmap_reflect!(m, copy(th0), copy(x0); every=true)
        abs(ctsem_sample_density!(gx, sampler, x1) - v0) / max(abs(v0), 1.0)
    end
    return (gradient=gerr / max(maximum(abs, g[idx]), 1e-300),
        jacobian=abs(numeric - expected) / max(abs(expected), 1.0), inverse=inverse,
        ndim=D, coordinates=D - npar, reflect=reflect, cells=ncells)
end

export ctsem_sample_map_check
