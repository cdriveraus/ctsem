"""
A choice and its response time as one observation of a latent drift: the
Wiener first-passage density of the drift diffusion model (manifesttype 5,
`CTSEM_OBS_WIENER`).

# The observation

The data value is the signed response time: `y = RT` for a response at the
upper boundary, `y = -RT` at the lower. With diffusion coefficient 1, boundary
separation `a`, relative start `w` and nondecision time `tau`, the decision
time is `t = RT - tau` and, for drift `v` (Navarro & Fuss, 2009),

    f(t, boundary | v) = a^-2 exp(v x - v^2 t / 2) g(t / a^2, w*)

with `x = a (up - w)` the end point relative to the start, `w*` the start's
distance from the boundary reached (`1 - w` at the upper, `w` at the lower)
and `g` the density for drift 0 and boundary 1. As a function of `v` this is

    f = N(x / t; v, 1 / t) exp(h),    h = log a - 2 log t + log S(t / a^2, w*)

where `S` is `g` with its Gaussian factor taken out (`_wiener_logS`), and the
`x^2 / 2t` terms of the kernel and of `g` cancel. So a trial is an exact linear
Gaussian observation of the drift: pseudo-observation `z = x / t` with variance
`q = 1 / t`, plus a term `h` that does not involve the drift.

The drift is the row's linear predictor `eta = lambda'x + mu`. Trial to trial
drift variability `sv` is a Gaussian term added to it, so it joins the
predictor's variance `b` exactly as a count's dispersion does
(`_count_dispersion`), and the moments here never read it. Under the predicted
`eta ~ N(ebar, b)` everything is closed form, as for a censored row
(`_censored_moments`):

    logZ = h + log N(z; ebar, q + b)
    E[eta | y] - ebar = (z - ebar) b / (q + b)
    V[eta | y] = b q / (q + b)

and the update is the exact Kalman update.

# The extras

`(sv, a, tau, w)`: `sv` is MANIFESTVAR's diagonal entry, read as a standard
deviation as a count's dispersion is, and `a`, `tau`, `w` are the row's WIENER
cells. The moments read the last three (`_extras_read`).

# Variability and contaminants

A row whose item has variability or contaminants (`EKFParameters.wienerhidden`)
carries seven more: `(st0, sz, pc, cmax, pd, dmax, k)`, WIENER's fourth to
ninth cells and the rule's node count. The nondecision time is uniform over
`tau +- st0/2`, the relative start uniform over `w +- sz/2`, and with
probability `pc` the trial is a contaminant: either response, with a response
time uniform on `(0, cmax)`. With probability `pd` a trial that is not a
contaminant is a delayed decision: its nondecision time gets a further delay
uniform on `(0, dmax)`, and its response and decision time are the
diffusion's. Given the boundary, nondecision time and start a trial is the
exact Gaussian observation of the drift above, so the row is a mixture of
Gaussian observations: `k`-point Gauss-Legendre rules over the uniforms (the
delay's at each node of the nondecision time's, over that time to `dmax`
past it), and the contaminant, whose posterior is the prior. Its moments are the
mixture's, collapsed to a mean and a variance (`_wiener_mixture!`), with
partials by hand, so the sweeps take the row's second order as for any other
kind. The nondecision time's rule, and the delay's, is laid in the log of
the decision time it leaves (`_wiener_rule`), and a range that passes the
response time ends at the edge (held smoothly above `_WIENER_T0`), where the
density ends: otherwise the nodes past the response take the continuation's
charge and the objective follows whichever node crossed it. A delay of a
second or more passes most responses, so its rule mostly covers the decision
times from the edge to the response.

# The edge

Where `tau` passes a response time the density is zero. A unit's inner Newton
starts at the population values, which lie past the edge for anyone whose
fastest response is below the population `tau`, so the likelihood needs a
finite continuation there. The decision time is clamped smoothly at
`_WIENER_T0` (exact to 1e-14 s for decision times above about 30 ms), and a
trial past the edge is charged `slope d + quad d^2` nats for `d` seconds past
it. The charge is at least the Jacobian the density of the response time needs
there, so the density integrates to at most one for any `tau`. Three other
shapes failed on real data: no Jacobian (an unbounded maximum as `a` goes to
zero, found at `tau = 1e41`), a doubly exponential wall (Newton could not get
back), and the Jacobian alone (a second maximum that gave up a few fast
trials). The quadratic term lands a step from past the edge within
`slope / (2 quad)` = 5 ms of it.

# The series

`S(u, w)` is the small-time series where `u` is small and the large-time series
where it is large, blended on `log u` by a logistic weight; with six terms each
both are accurate across the blend (within 2e-5 nats of RWiener's density for
decision times 0.03-8 s and boundaries 0.6-2.5). The term counts are fixed: a
count that changed with the parameters would make the objective jump.
"""

const _WIENER_T0 = 0.005
const _WIENER_EDGE = 1000.0
const _WIENER_SLOPE = 1e5
const _WIENER_QUAD = 1e7
const _WIENER_KSMALL = 6
const _WIENER_KLARGE = 6
const _WIENER_BLEND = 10.0
const _WIENER_LARGE_C = 0.5 * log(2 * pi) + log(pi)
const _WIENER_HALFLOG2PI = 0.5 * log(2 * pi)

"""`log(1 + e^x)` without overflow, at any number type the engine runs."""
@inline _wiener_softplus(x) = x > 0 ? x + log1p(exp(-x)) : log1p(exp(x))

"""
The log of a series sum, and whether the sum was above `floor`. Below it the
series is outside its range and the blend gives it no weight, and the log is
the constant `log(floor)`: the log of a floored number has a second
derivative `-1 / floor^2`, which overflows at 1e-300 and made a trace jet's
second part 0 * Inf, NaN, wherever a decision time was under about 8 ms.
"""
@inline _wiener_logpos(S, floor::Float64) =
    _primal(S) > floor ? (log(S), true) : (zero(S) + log(floor), false)

"""
    _wiener_logS_small(u, ws)

`log S` from the small-time series, `S = sum_k (ws + 2k) exp(-(2k^2 + 2k ws) / u)`,
`k = -K..K`, and its partials in `u` and `ws`. Every exponent is at most zero.
"""
@inline function _wiener_logS_small(u, ws)
    S = zero(u * ws)
    Su = zero(S)
    Sw = zero(S)
    for k in -_WIENER_KSMALL:_WIENER_KSMALL
        if k == 0
            S += ws
            Sw += one(S)
            continue
        end
        c = 2 * k * k + 2 * k * ws
        e = exp(-c / u)
        term = (ws + 2 * k) * e
        S += term
        Su += term * c / (u * u)
        Sw += e - term * (2 * k) / u
    end
    lS, ok = _wiener_logpos(S, 1e-12)
    ok || return (lS, zero(lS), zero(lS))
    return (lS, Su / S, Sw / S)
end

"""
    _wiener_logS_large(u, ws)

`log S` from the large-time series, `log g + log(2 pi u^3) / 2 + ws^2 / 2u` with
`g = pi sum_k k exp(-k^2 pi^2 u / 2) sin(k pi ws)`, `k = 1..K`, and its partials
in `u` and `ws`.
"""
@inline function _wiener_logS_large(u, ws)
    L = zero(u * ws)
    Lu = zero(L)
    Lw = zero(L)
    for k in 1:_WIENER_KLARGE
        r = (k * k - 1) * pi * pi / 2
        e = exp(-r * u)
        s = sin(k * pi * ws)
        c = cos(k * pi * ws)
        L += k * e * s
        Lu -= k * e * s * r
        Lw += k * e * c * k * pi
    end
    lL, ok = _wiener_logpos(L, 1e-300)
    value = _WIENER_LARGE_C + 1.5 * log(u) + ws * ws / (2 * u) - pi * pi / 2 * u + lL
    du = 1.5 / u - ws * ws / (2 * u * u) - pi * pi / 2
    dw = ws / u
    ok && (du += Lu / L; dw += Lw / L)
    return (value, du, dw)
end

"""
    _wiener_logS(u, ws)

`log S(u, ws)` blended between the two series on `log u`, and its partials in
`u` and `ws`.
"""
@inline function _wiener_logS(u, ws)
    ls, lsu, lsw = _wiener_logS_small(u, ws)
    ll, llu, llw = _wiener_logS_large(u, ws)
    ω = _logistic(_WIENER_BLEND * log(u))
    dω = _WIENER_BLEND * ω * (1 - ω) / u
    value = (1 - ω) * ls + ω * ll
    du = (1 - ω) * lsu + ω * llu + dω * (ll - ls)
    dw = (1 - ω) * lsw + ω * llw
    return (value, du, dw)
end

"""
    _wiener_kernel(y, a, tau, w)

A trial's Gaussian kernel in the drift and the term free of it, with their
partials in the row's parameters: `(z, q, h, z_a, z_tau, z_w, q_tau, h_a,
h_tau, h_w)` for pseudo-observation `z = x / t`, kernel variance `q = 1 / t`
and `h` (the module's header). `y` is the signed response time, data, so which
boundary was reached is decided on its value.
"""
@inline function _wiener_kernel(y::Real, a, tau, w)
    up = y > 0
    sgn = up ? 1 : -1
    gap = abs(y) - tau - _WIENER_T0
    kg = _WIENER_EDGE * gap
    t = _WIENER_T0 + _wiener_softplus(kg) / _WIENER_EDGE
    t_tau = -_logistic(kg)
    d = _wiener_softplus(-kg) / _WIENER_EDGE
    charge = _WIENER_SLOPE * d + _WIENER_QUAD * d * d
    charge_tau = (_WIENER_SLOPE + 2 * _WIENER_QUAD * d) * _logistic(-kg)
    ws = up ? 1 - w : w
    ws_w = up ? -1 : 1
    u = t / (a * a)
    lS, lS_u, lS_w = _wiener_logS(u, ws)
    z = sgn * a * ws / t
    q = 1 / t
    h = log(a) - 2 * log(t) + lS - charge
    z_a = sgn * ws / t
    z_w = sgn * a * ws_w / t
    z_tau = -z * t_tau / t
    q_tau = -t_tau / (t * t)
    h_a = 1 / a - 2 * lS_u * u / a
    h_w = lS_w * ws_w
    h_tau = -2 * t_tau / t + lS_u * t_tau / (a * a) - charge_tau
    return (z, q, h, z_a, z_tau, z_w, q_tau, h_a, h_tau, h_w)
end

"""The `(sv, a, tau, w)` a Wiener row carries (`_ordinal_thresholds!`), as
they are, for the reason `_censor_limits` gives."""
@inline _wiener_extras(extras) = (extras[1], extras[2], extras[3], extras[4])

"""
Whether a Wiener row's extras carry variability, a contaminant or delayed
decisions that are not zero: `(st0, sz, pc, cmax, pd, dmax, k)` after
`(sv, a, tau, w)` (the module's header). Decided on the values, so a row whose
cells are all zero is the plain kernel's to the last bit; a free cell's
transform does not reach zero.
"""
@inline function _wiener_mixed(extras)
    length(extras) >= _WIENER_HIDDEN_EXTRAS || return false
    return _primal(extras[5]) > 0 || _primal(extras[6]) > 0 ||
        _primal(extras[7]) > 0 || _primal(extras[9]) > 0
end

"""The extras a Wiener row with variability, contaminants or delayed decisions
carries: `(sv, a, tau, w, st0, sz, pc, cmax, pd, dmax, k)`, WIENER's nine
cells between `sv` and the rule's node count."""
const _WIENER_HIDDEN_EXTRAS = 11

# Gauss-Legendre rules on (0, 1), by Golub-Welsch, built with the module: read
# per row, so a table rather than a locked cache.
const _WIENER_GL_MAX = 41
function _gauss_legendre01_build(k::Int)
    k == 1 && return ([0.5], [1.0])
    beta = [i / sqrt(4i^2 - 1) for i in 1:(k - 1)]
    e = eigen(SymTridiagonal(zeros(k), beta))
    return ((e.values .+ 1) ./ 2, e.vectors[1, :] .^ 2)
end
const _GL01_RULES = [_gauss_legendre01_build(k) for k in 1:_WIENER_GL_MAX]

"""`k`-point Gauss-Legendre nodes and weights on (0, 1), `k` held to
`1:_WIENER_GL_MAX`."""
@inline _gauss_legendre01(k::Integer) =
    @inbounds _GL01_RULES[clamp(Int(k), 1, _WIENER_GL_MAX)]

"""
    _wiener_rule(tau, st0, sz, y, k)

A row's rules over its nondecision time and start: `(ua, wa, ub, wb, logt, rt,
lo, xl, D, xl_tau, xl_st0, xh_tau, xh_st0)`, the Gauss-Legendre nodes and
weights on (0, 1) for each (one node where its width is zero), and the
nondecision time's range in the log of the decision time it leaves: from `xl`,
the log of the shortest (`rt - lo - st0`, held above `_WIENER_T0` where the
range passes the response, as the density ends there), to `xl + D`, the log of
the longest (`rt - lo`), with their partials in `tau` and `st0`. The density
rises from nothing at short decision times steeply in the decision time and
smoothly in its log: on the same nodes the rule in the nondecision time erred
10 to 17 times as much. `logt` is false where the whole range is past the
response (the nodes then lie over it, each taking the continuation's charge).

The shortest is held above the edge smoothly, on the kernel's own scale
(`_WIENER_EDGE`), where the kernel's charge leaves no density. Held by a
switch, the rule's lower end stopped moving with `tau` as it reached the edge,
and the rule's slope in `tau` jumped there by its own error: at 3 nodes from
-2.9 to -18.5 a second, 0.05 at 5 and 0.001 at 9. A unit's inner mode then
sat on the jump, where Newton cannot end (a person with three responses at
0.416 s on the speed/accuracy data, at the fit's start).
"""
@inline function _wiener_rule(tau::T, st0, sz, y::Real, k::Int) where {T}
    hst0 = _primal(st0) > 0
    ua, wa = _gauss_legendre01(hst0 ? k : 1)
    ub, wb = _gauss_legendre01(_primal(sz) > 0 ? k : 1)
    rt = abs(Float64(y))
    lo = tau - st0 / 2
    top = rt - lo
    bot = top - st0
    kb = _WIENER_EDGE * (bot - _WIENER_T0)
    low = _WIENER_T0 + _wiener_softplus(kb) / _WIENER_EDGE
    low_bot = _logistic(kb)
    logt = hst0 && _primal(top) > _primal(low)
    xh = logt ? log(top) : zero(T)
    xl = logt ? log(low) : zero(T)
    xh_tau = logt ? -inv(top) : zero(T)
    xh_st0 = logt ? inv(2 * top) : zero(T)
    xl_tau = logt ? -low_bot / low : zero(T)
    xl_st0 = logt ? -low_bot / (2 * low) : zero(T)
    return (ua, wa, ub, wb, logt, rt, lo, xl, xh - xl, xl_tau, xl_st0, xh_tau, xh_st0)
end

"""
Node `(i, j)` of a row's rules (`_wiener_rule`): `(taui, wj, ta, ts, wsz, lw,
lw_tau, lw_st0)`, its nondecision time and start and their partials (`taui` in
`tau` and `st0`, `wj` in `sz`; in `w`, one), and the nondecision node's log
weight beyond its rule weight -- the change of variable and the uniform's
density -- with its partials in `tau` and `st0`.
"""
@inline function _wiener_node(rule, tau::T, w, st0, sz, i::Int, j::Int) where {T}
    ua, _, ub, _, logt, rt, lo, xl, D, xl_tau, xl_st0, xh_tau, xh_st0 = rule
    u = @inbounds ua[i]
    v = @inbounds ub[j]
    wj = length(ub) > 1 ? w + sz * (v - 0.5) : zero(T) + w
    wsz = length(ub) > 1 ? T(v - 0.5) : zero(T)
    if !(length(ua) > 1 || _primal(st0) > 0)
        return (zero(T) + tau, wj, one(T), zero(T), wsz, zero(T), zero(T), zero(T))
    end
    logt || return (lo + st0 * u, wj, one(T), T(u - 0.5), wsz, zero(T), zero(T),
        zero(T))
    # t0 = rt - e^x, x uniform in its rule over (xl, xl + D): the weight is
    # D e^x / st0.
    x = xl + D * u
    et = exp(x)
    x_tau = xl_tau + (xh_tau - xl_tau) * u
    x_st0 = xl_st0 + (xh_st0 - xl_st0) * u
    lw = log(D) + x - log(st0)
    lw_tau = (xh_tau - xl_tau) / D + x_tau
    lw_st0 = (xh_st0 - xl_st0) / D + x_st0 - inv(st0)
    return (rt - et, wj, -et * x_tau, -et * x_st0, wsz, lw, lw_tau, lw_st0)
end

"""
    _wiener_mixture!(J, ebar, s, y, extras)

`(logZ, mean - ebar, variance, true)` for a Wiener row with variability, a
contaminant or delayed decisions (the module's header) under
`eta ~ N(ebar, s^2)`, `s^2` holding `sv^2`: the mixture of the rules'
Gaussian observations and the contaminant, collapsed. With a `J`, zero on
entry, its partials by hand in the columns `_wiener_partials!` lays out, the
extras' `(sv, a, tau, w, st0, sz, pc, cmax, pd, dmax, k)` -- `sv` and `k` not
read; with `nothing`, the moments alone.

Trials that are neither contaminants nor delayed take the rules over the
nondecision time and start, at weight `(1 - pc)(1 - pd)`. Delayed ones, at
weight `(1 - pc) pd`, take at each node of the nondecision time's rule the
same kind of rule over that time to `dmax` past it (`_wiener_rule` at the
delay's centre), so their nondecision time is the trial's own plus a uniform
delay. Each component is `_wiener_mix_component!`'s. A start outside (0, 1)
has no density: the row is then not finite, an invalid point.
"""
function _wiener_mixture!(J, ebar::T, s::T, y::Real, extras) where {T}
    _, a, tau, w = _wiener_extras(extras)
    st0, sz, pc, cmax, pd, dmax = extras[5], extras[6], extras[7], extras[8],
        extras[9], extras[10]
    k = round(Int, Float64(_primal(extras[11])))
    partials = J !== nothing
    b = s * s
    rule = _wiener_rule(tau, st0, sz, y, k)
    ua, wa, ub, wb = rule
    hcont = _primal(pc) > 0
    lnc = hcont ? log1p(-pc) : zero(T)
    lnc_pc = hcont ? -inv(1 - pc) : zero(T)
    hdel = _primal(pd) > 0
    lnd = hdel ? log1p(-pd) : zero(T)
    lnd_pd = hdel ? -inv(1 - pd) : zero(T)
    none = zero(T)
    sums = (-Inf, zero(T), zero(T), zero(T))
    @inbounds for i in eachindex(ua), j in eachindex(ub)
        taui, wj, ta, ts, wsz, lw, lw_tau, lw_st0 = _wiener_node(rule, tau, w, st0, sz, i, j)
        (0 < _primal(wj) < 1) || return (T(-Inf), zero(T), zero(T), true)
        sums = _wiener_mix_component!(J, sums, y, a, b, ebar, taui, wj,
            log(wa[i] * wb[j]) + lw + lnc + lnd, ta, ts, none, lw_tau, lw_st0, none,
            wsz, lnc_pc, lnd_pd, hdel, false)
    end
    if hdel
        lnp = lnc + log(pd)
        lnp_pd = inv(pd)
        @inbounds for i in eachindex(ua)
            # The trial's own nondecision time at node `i`, then the delay's
            # rule over that time to `dmax` past it, centred at `mid`.
            taui, _, ta, ts, _, lw, lw_tau, lw_st0 = _wiener_node(rule, tau, w, st0,
                sz, i, 1)
            mid = taui + dmax / 2
            drule = _wiener_rule(mid, dmax, sz, y, k)
            ud, wd = drule[1], drule[2]
            for l in eachindex(ud), j in eachindex(ub)
                t0, wj, dm, dd, wsz, lwd, lwd_m, lwd_d = _wiener_node(drule, mid, w,
                    dmax, sz, l, j)
                (0 < _primal(wj) < 1) || return (T(-Inf), zero(T), zero(T), true)
                sums = _wiener_mix_component!(J, sums, y, a, b, ebar, t0, wj,
                    log(wa[i] * wd[l] * wb[j]) + lw + lwd + lnp, dm * ta, dm * ts,
                    dm / 2 + dd, lw_tau + lwd_m * ta, lw_st0 + lwd_m * ts,
                    lwd_m / 2 + lwd_d, wsz, lnc_pc, lnp_pd, true, true)
            end
        end
    end
    ref, S0, M0, Q0 = sums
    # The contaminant: either response, its time uniform on (0, cmax), and
    # nothing learnt about the drift.
    if hcont && abs(Float64(y)) <= _primal(cmax)
        A = log(pc) + log(0.5 / cmax)
        Ap = Float64(_primal(A))
        if Ap > ref
            f = isfinite(ref) ? exp(ref - Ap) : 0.0
            S0 *= f
            M0 *= f
            Q0 *= f
            partials && (J .*= f)
            ref = Ap
        end
        e = exp(A - ref)
        S0 += e
        Q0 += e * b
        if partials
            _wiener_mix_add!(J, 2, e, zero(T), zero(T), one(T), zero(T), b)
            _wiener_mix_add!(J, 9, e, inv(pc), zero(T), zero(T), zero(T), b)
            _wiener_mix_add!(J, 10, e, -inv(cmax), zero(T), zero(T), zero(T), b)
        end
    end
    isfinite(ref) || return (T(-Inf), zero(T), zero(T), true)
    logZ = ref + log(S0)
    M = M0 / S0
    E2 = Q0 / S0
    if partials
        @inbounds for c in axes(J, 2)
            dL = J[1, c] / S0
            dM = J[2, c] / S0 - M * dL
            J[1, c] = dL
            J[2, c] = dM
            J[3, c] = J[3, c] / S0 - E2 * dL - 2 * M * dM
        end
    end
    return (logZ, M, E2 - M * M, true)
end

"""
One Gaussian component of `_wiener_mixture!`, at nondecision time `t0`, start
`wj` and log weight `lwt` beyond its kernel, added to the running sums
`(ref, sum e^A, sum e^A m, sum e^A (v + m^2))`, taken against the running
maximum `ref` and rescaled as it rises; returns the sums. With a `J`, the
component's partials go into `J`'s rows as the module's header describes,
through `t0` and `lwt` in `tau`, `st0` and `dmax` (`t0_*`, `lw_*`), through
the start in `w` (one) and `sz` (`wsz`), and through the weight in `pc` and
`pd` (`lw_pc`, `lw_pd`): `pd`'s only where the row has delayed decisions
(`hdel`), `dmax`'s only for a delayed component (`delayed`).
"""
function _wiener_mix_component!(J, sums, y::Real, a, b, ebar::T, t0, wj, lwt,
    t0_tau, t0_st0, t0_dmax, lw_tau, lw_st0, lw_dmax, wsz, lw_pc, lw_pd,
    hdel::Bool, delayed::Bool) where {T}
    ref, S0, M0, Q0 = sums
    z, q, h, z_a, z_tau, z_w, q_tau, h_a, h_tau, h_w = _wiener_kernel(y, a, t0, wj)
    V = q + b
    dev = z - ebar
    ll = h - dev * dev / (2 * V) - log(V) / 2 - _WIENER_HALFLOG2PI
    m = dev * b / V
    v = b * q / V
    A = lwt + ll
    Ap = Float64(_primal(A))
    if Ap > ref
        f = isfinite(ref) ? exp(ref - Ap) : 0.0
        S0 *= f
        M0 *= f
        Q0 *= f
        J === nothing || (J .*= f)
        ref = Ap
    end
    e = exp(A - ref)
    vm = v + m * m
    S0 += e
    M0 += e * m
    Q0 += e * vm
    J === nothing && return (ref, S0, M0, Q0)
    # The component's partials in `ebar`, `b`, `a`, its own nondecision time
    # and start (`_wiener_partials!`), then through the node maps.
    L = (dev * dev - V) / (2 * V * V)
    r = b / V
    mq = -dev * b / (V * V)
    lt = h_tau - (dev / V) * z_tau + L * q_tau
    mt = r * z_tau + mq * q_tau
    vt = r * r * q_tau
    lw = h_w - (dev / V) * z_w
    mw = r * z_w
    _wiener_mix_add!(J, 1, e, dev / V, -b / V, zero(T), m, vm)
    _wiener_mix_add!(J, 2, e, L, dev * q / (V * V), (q / V)^2, m, vm)
    _wiener_mix_add!(J, 4, e, h_a - (dev / V) * z_a, r * z_a, zero(T), m, vm)
    _wiener_mix_add!(J, 5, e, lt * t0_tau + lw_tau, mt * t0_tau, vt * t0_tau, m, vm)
    _wiener_mix_add!(J, 6, e, lw, mw, zero(T), m, vm)
    _wiener_mix_add!(J, 7, e, lt * t0_st0 + lw_st0, mt * t0_st0, vt * t0_st0, m, vm)
    _wiener_mix_add!(J, 8, e, lw * wsz, mw * wsz, zero(T), m, vm)
    _wiener_mix_add!(J, 9, e, lw_pc, zero(T), zero(T), m, vm)
    hdel && _wiener_mix_add!(J, 11, e, lw_pd, zero(T), zero(T), m, vm)
    delayed && _wiener_mix_add!(J, 12, e, lt * t0_dmax + lw_dmax, mt * t0_dmax,
        vt * t0_dmax, m, vm)
    return (ref, S0, M0, Q0)
end

"""A component's partials in column `c` into `_wiener_mixture!`'s sums at
weight `e`: `dA`, `dm` and `dv`, with its mean `m` and `vm = v + m^2`."""
@inline function _wiener_mix_add!(J, c::Int, e, dA, dm, dv, m, vm)
    @inbounds begin
        J[1, c] += e * dA
        J[2, c] += e * (dA * m + dm)
        J[3, c] += e * (dA * vm + dv + 2 * m * dm)
    end
    return nothing
end

"""
    _wiener_loglikelihood(eta, y, extras)

A trial's log density given the drift's predictor `eta`, its variability `sv`
integrated: `h + log N(z; eta, q + sv^2)`; with variability or a contaminant,
their mixture (`_wiener_mixture!` at prior variance `sv^2`).
"""
@inline function _wiener_loglikelihood(eta, y::Real, extras)
    sv, a, tau, w = _wiener_extras(extras)
    _wiener_mixed(extras) &&
        return _wiener_mixture!(nothing, eta, zero(eta) + sv, y, extras)[1]
    z, q, h = _wiener_kernel(y, a, tau, w)
    V = q + sv * sv
    dev = z - eta
    return h - dev * dev / (2 * V) - log(V) / 2 - _WIENER_HALFLOG2PI
end

"""`(score, information)` of `_wiener_loglikelihood` in `eta`; with
variability or a contaminant, the mixture's score and observed information,
the information held above a small floor."""
@inline function _wiener_score(eta, y::Real, extras)
    sv, a, tau, w = _wiener_extras(extras)
    _wiener_mixed(extras) && return _wiener_mixture_score(eta, y, extras)
    z, q, _ = _wiener_kernel(y, a, tau, w)
    V = q + sv * sv
    return ((z - eta) / V, inv(V))
end

function _wiener_mixture_score(eta::T, y::Real, extras) where {T}
    sv, a, tau, w = _wiener_extras(extras)
    st0, sz, pc, cmax, pd, dmax = extras[5], extras[6], extras[7], extras[8],
        extras[9], extras[10]
    k = round(Int, Float64(_primal(extras[11])))
    rule = _wiener_rule(tau, st0, sz, y, k)
    ua, wa, ub, wb = rule
    lnc = _primal(pc) > 0 ? log1p(-pc) : zero(T)
    hdel = _primal(pd) > 0
    lnd = hdel ? log1p(-pd) : zero(T)
    sums = (-Inf, zero(T), zero(T), zero(T))
    for i in eachindex(ua), j in eachindex(ub)
        taui, wj, _, _, _, lw = _wiener_node(rule, tau, w, st0, sz, i, j)
        (0 < _primal(wj) < 1) || return (zero(T), one(T))
        sums = _wiener_score_component(sums, y, a, sv, eta, taui, wj,
            @inbounds(log(wa[i] * wb[j])) + lw + lnc + lnd)
    end
    if hdel
        # Delayed decisions, laid as `_wiener_mixture!` lays them.
        lnp = lnc + log(pd)
        for i in eachindex(ua)
            taui, _, _, _, _, lw = _wiener_node(rule, tau, w, st0, sz, i, 1)
            mid = taui + dmax / 2
            drule = _wiener_rule(mid, dmax, sz, y, k)
            ud, wd = drule[1], drule[2]
            for l in eachindex(ud), j in eachindex(ub)
                t0, wj, _, _, _, lwd = _wiener_node(drule, mid, w, dmax, sz, l, j)
                (0 < _primal(wj) < 1) || return (zero(T), one(T))
                sums = _wiener_score_component(sums, y, a, sv, eta, t0, wj,
                    @inbounds(log(wa[i] * wd[l] * wb[j])) + lw + lwd + lnp)
            end
        end
    end
    ref, S0, S1, S2 = sums
    if _primal(pc) > 0 && abs(Float64(y)) <= _primal(cmax)
        A = log(pc) + log(0.5 / cmax) + _WIENER_HALFLOG2PI
        Ap = Float64(_primal(A))
        if Ap > ref
            f = isfinite(ref) ? exp(ref - Ap) : 0.0
            S0 *= f; S1 *= f; S2 *= f
            ref = Ap
        end
        S0 += exp(A - ref)
    end
    isfinite(ref) || return (zero(T), one(T))
    score = S1 / S0
    return (score, max(score * score - S2 / S0, T(1e-8)))
end

"""A component of `_wiener_mixture_score` at nondecision time `t0`, start `wj`
and log weight `lwt`, added to the running sums `(ref, sum e^A, sum e^A score,
sum e^A (score^2 - 1/V))`."""
@inline function _wiener_score_component(sums, y::Real, a, sv, eta, t0, wj, lwt)
    ref, S0, S1, S2 = sums
    z, q, h = _wiener_kernel(y, a, t0, wj)
    V = q + sv * sv
    dev = z - eta
    A = lwt + h - dev * dev / (2 * V) - log(V) / 2
    Ap = Float64(_primal(A))
    if Ap > ref
        f = isfinite(ref) ? exp(ref - Ap) : 0.0
        S0 *= f; S1 *= f; S2 *= f
        ref = Ap
    end
    e = exp(A - ref)
    sc = dev / V
    return (ref, S0 + e, S1 + e * sc, S2 + e * (sc * sc - inv(V)))
end

"""
    _wiener_moments(ebar, s, y, extras)

`(logZ, mean - ebar, variance)` for a Wiener row under `eta ~ N(ebar, s^2)`, in
closed form; `s^2` already holds `sv^2` (`_ekf_binary_update!`). With
variability or a contaminant, the mixture's (`_wiener_mixture!`).
"""
@inline function _wiener_moments(ebar::T, s::T, y::Real, extras) where {T}
    if _wiener_mixed(extras)
        logZ, m, v, _ = _wiener_mixture!(nothing, ebar, s, y, extras)
        return (logZ, m, v)
    end
    _, a, tau, w = _wiener_extras(extras)
    z, q, h = _wiener_kernel(y, a, tau, w)
    b = s * s
    V = q + b
    dev = z - ebar
    logZ = h - dev * dev / (2 * V) - log(V) / 2 - _WIENER_HALFLOG2PI
    return (logZ, dev * b / V, b * q / V)
end

"""
    _wiener_partials!(J, ebar, s, y, extras)

`_wiener_moments(ebar, s, y, extras)` with its partials written into `J` by
hand, as `_binary_moment_jacobian` lays them out: rows `logZ`, mean offset and
variance; columns `ebar`, `b = s^2`, then the extras `sv` (not read: zero),
`a`, `tau`, `w`. Generic in `T`, so the hand-coded sweeps take its second order
by running it at their duals and jets. Returns `(logZ, offset, variance, true)`.

Through the kernel's `z`, `q` and `h`, with `V = q + b` and `dev = z - ebar`:
`d logZ = dh - (dev/V) dz + L dq`, `L = (dev^2 - V) / 2V^2`;
`d m = (b/V) dz - (dev b / V^2) dq`; `d v = (b/V)^2 dq`.
"""
function _wiener_partials!(J::AbstractMatrix{T}, ebar::T, s::T, y::Real, extras) where {T}
    _wiener_mixed(extras) && return _wiener_mixture!(J, ebar, s, y, extras)
    _, a, tau, w = _wiener_extras(extras)
    z, q, h, z_a, z_tau, z_w, q_tau, h_a, h_tau, h_w = _wiener_kernel(y, a, tau, w)
    b = s * s
    V = q + b
    dev = z - ebar
    logZ = h - dev * dev / (2 * V) - log(V) / 2 - _WIENER_HALFLOG2PI
    L = (dev * dev - V) / (2 * V * V)
    @inbounds begin
        J[1, 1] = dev / V
        J[1, 2] = L
        J[2, 1] = -b / V
        J[2, 2] = dev * q / (V * V)
        J[3, 2] = (q / V)^2
        if size(J, 2) >= 6
            r = b / V
            mq = -dev * b / (V * V)
            J[1, 4] = h_a - (dev / V) * z_a
            J[2, 4] = r * z_a
            J[1, 5] = h_tau - (dev / V) * z_tau + L * q_tau
            J[2, 5] = r * z_tau + mq * q_tau
            J[3, 5] = r * r * q_tau
            J[1, 6] = h_w - (dev / V) * z_w
            J[2, 6] = r * z_w
        end
    end
    return (logZ, dev * b / V, b * q / V, true)
end

"""
    _wiener_upper_probability(v, a, w)

The probability that a diffusion with drift `v` from `w a` reaches the upper
boundary of `[0, a]` first, `(1 - e^{-2 v a w}) / (1 - e^{-2 v a})`, written to
stay finite for drifts of either sign and continuous through zero, where it
is `w`.
"""
@inline function _wiener_upper_probability(v::Real, a::Real, w::Real)
    k = 2 * v * a
    abs(k) < 1e-8 && return w + k * w * (1 - w) / 2
    # For a negative drift, numerator and denominator times e^k, so that no
    # exponential taken is above one.
    return k > 0 ? expm1(-k * w) / expm1(-k) :
        (exp(k * (1 - w)) - exp(k)) / -expm1(k)
end

"""
    _wiener_survival(t, v, a, w)

`P(T > t, lower boundary)` for a diffusion with drift `v` from `w a`: the
large-time series of the density integrated from `t` to infinity,
`(pi / a^2) e^{-v a w} sum_k k sin(k pi w) e^{-l_k t} / l_k`,
`l_k = v^2/2 + k^2 pi^2 / 2a^2`, to 200 terms, stopping once a term's bound
with its sine at one is negligible: a term itself is zero wherever `k w` is an
integer, every even `k` at `w = 1/2`, and stopping on one there ended the sum
at `k = 12` before it converged for short times. For generation and the
distribution function (`_wiener_item_cdf`), never the likelihood.
"""
function _wiener_survival(t::Float64, v::Float64, a::Float64, w::Float64)
    total = 0.0
    for k in 1:200
        l = v * v / 2 + k * k * pi * pi / (2 * a * a)
        e = -v * a * w - l * t
        bound = k * exp(min(e, 700.0)) / l
        total += bound * sin(k * pi * w)
        k > 10 && bound < 1e-16 * abs(total) && break
    end
    return pi / (a * a) * total
end

"""
    _wiener_draw(v, a, w, u1, u2)

One first passage, as `(up, t)`: the boundary from `u1` against
`_wiener_upper_probability`, and the decision time from `u2` by inverting that
boundary's survival function (`_wiener_survival`, the upper boundary as the
lower with the drift and start reflected), by bisection to 1e-12 s.
"""
function _wiener_draw(v::Float64, a::Float64, w::Float64, u1::Float64, u2::Float64)
    pup = _wiener_upper_probability(v, a, w)
    up = u1 < pup
    vv, ww = up ? (-v, 1 - w) : (v, w)
    p = up ? pup : 1 - pup
    target = (1 - u2) * p
    lo, hi = 0.0, a * a
    while _wiener_survival(hi, vv, a, ww) > target && hi < 1e6
        lo = hi
        hi *= 2
    end
    for _ in 1:200
        mid = (lo + hi) / 2
        _wiener_survival(mid, vv, a, ww) > target ? (lo = mid) : (hi = mid)
        hi - lo < 1e-12 && break
    end
    return (up, (lo + hi) / 2)
end

"""
    _wiener_hidden(extras)

A Wiener row's `(st0, sz, pc, cmax, pd, dmax, k)` (the module's header), zeros
and one node where the row carries none.
"""
@inline function _wiener_hidden(extras)
    length(extras) >= _WIENER_HIDDEN_EXTRAS || return (0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1)
    return (extras[5], extras[6], extras[7], extras[8], extras[9], extras[10],
        round(Int, Float64(_primal(extras[11]))))
end

"""
    _wiener_hidden_draw(extras, tau, w, rng)

Generation's draw of a trial's hidden variables, as the update integrates
them: a contaminant with probability `pc`, uniform on `(0, cmax)` at either
boundary (its signed time returned third, else 0), otherwise a nondecision
time uniform over `tau +- st0/2` and a start uniform over `w +- sz/2`, and
with probability `pd` a delay uniform on `(0, dmax)` added to the nondecision
time. Draws nothing, and leaves the stream alone, where the row has none.
"""
function _wiener_hidden_draw(extras, tau::Float64, w::Float64, rng)
    _wiener_mixed(extras) || return tau, w, 0.0
    st0, sz, pc, cmax, pd, dmax = map(x -> Float64(_primal(x)),
        _wiener_hidden(extras)[1:6])
    if pc > 0
        uc = rand(rng)
        ut = rand(rng)
        us = rand(rng)
        uc < pc && return tau, w, cmax * ut * (us < 0.5 ? -1.0 : 1.0)
    end
    st0 > 0 && (tau += st0 * (rand(rng) - 0.5))
    sz > 0 && (w += sz * (rand(rng) - 0.5))
    if pd > 0
        ud = rand(rng)
        uw = rand(rng)
        ud < pd && (tau += dmax * uw)
    end
    return tau, w, 0.0
end

"""
    _wiener_choice_moments(ebar, s2, extras)

The predicted choice of a Wiener row whose drift predictor is `N(ebar, s2)`
(`s2` without `sv^2`, which is added here): the probability of the upper
boundary averaged over the drift by 41 Gauss-Hermite nodes, and over the start
and a contaminant where the row has them, and the Bernoulli variance of that.
What ctKalman and ctPredict report for the item.
"""
function _wiener_choice_moments(ebar::T, s2::T, extras) where {T}
    sv, a, _, w = _wiener_extras(extras)
    _, sz, pc = _wiener_hidden(extras)
    spread = sqrt(max(s2 + sv * sv, zero(T)))
    nodes, weights = _gauss_hermite(41)
    ub, wb = _gauss_legendre01(_primal(sz) > 0 ? 15 : 1)
    m = zero(T)
    @inbounds for j in eachindex(ub), k in eachindex(nodes)
        v = ebar + sqrt(T(2)) * spread * T(nodes[k])
        wj = length(ub) > 1 ? w + sz * (ub[j] - 0.5) : w
        m += T(wb[j] * weights[k] / sqrt(pi)) * _wiener_upper_probability(v, a, wj)
    end
    m = (1 - pc) * m + pc / 2
    return (m, m * (1 - m))
end

"""
    _wiener_item_cdf(ebar, s2, y, extras)

A Wiener row's predictive distribution function, for the probability integral
transforms the misfit tests use (item_pit.jl), whose drift predictor is
`N(ebar, s2)` (`s2` holding `sv^2`, as the update has it): `(lower, upper, J)`.

`lower` and `upper` are the choice's, the lower boundary ordered first, so
`(0, P(lower))` for a response there and `(P(lower), 1)` for one at the upper;
their difference is the probability of the boundary reached. `J` is the
probability of reaching that boundary within the observed decision time
`t = |y| - tau`, zero where `tau` passes the response. The response time's
distribution function given the choice is `J / (upper - lower)`: uniform
under the model given the choice, so independent of the choice's own
transform. Each is averaged over the drift by 41 Gauss-Hermite nodes, as
`_wiener_choice_moments`, and over the nondecision time, start, contaminant
and delay where the row has them; the ratio is taken by the caller, after the
mixture predictive has averaged the three over its draws. A delayed decision
reaches the boundary within `t` when its decision time is under `t` less the
delay, so its `J` is that probability averaged over the delays short of `t`.
"""
function _wiener_item_cdf(ebar::Float64, s2::Float64, y::Real, extras)
    _, a, tau, w = _wiener_extras(extras)
    st0, sz, pc, cmax, pd, dmax = map(x -> Float64(_primal(x)),
        _wiener_hidden(extras)[1:6])
    a = Float64(_primal(a)); tau = Float64(_primal(tau)); w = Float64(_primal(w))
    up = y > 0
    spread = sqrt(max(s2, 0.0))
    nodes, weights = _gauss_hermite(41)
    # The nondecision time, start and delay over 15-node rules where they
    # vary: a diagnostic, so one rule whatever the fit's.
    ua, wa = _gauss_legendre01(st0 > 0 ? 15 : 1)
    ub, wb = _gauss_legendre01(sz > 0 ? 15 : 1)
    ud, wd = _gauss_legendre01(15)
    plower = 0.0
    J = 0.0
    Jd = 0.0
    @inbounds for j in eachindex(ub), k in eachindex(nodes)
        v = ebar + sqrt(2.0) * spread * nodes[k]
        wj = sz > 0 ? w + sz * (ub[j] - 0.5) : w
        wk = wb[j] * weights[k] / sqrt(pi)
        # The lower boundary's probability as the upper one's of the
        # reflected process, so it keeps its digits where it is small.
        pl = _wiener_upper_probability(-v, a, 1 - wj)
        plower += wk * pl
        # The upper boundary as the lower one with drift and start
        # reflected (`_wiener_draw`).
        pb, vv, ww = up ? (_wiener_upper_probability(v, a, wj), -v, 1 - wj) :
            (pl, v, wj)
        for i in eachindex(ua)
            t = abs(y) - (st0 > 0 ? tau + st0 * (ua[i] - 0.5) : tau)
            t > 0 || continue
            Jt = max(pb - _wiener_survival(t, vv, a, ww), 0.0)
            J += wa[i] * wk * Jt
            pd > 0 || continue
            if dmax > 0
                span = min(t, dmax)
                for l in eachindex(ud)
                    Jd += wa[i] * wk * span / dmax * wd[l] *
                        max(pb - _wiener_survival(t - span * ud[l], vv, a, ww), 0.0)
                end
            else
                Jd += wa[i] * wk * Jt
            end
        end
    end
    # A contaminant: either response, its time uniform on (0, cmax).
    plower = (1 - pc) * plower + pc / 2
    pd > 0 && (J = (1 - pd) * J + pd * Jd)
    J = (1 - pc) * J + (cmax > 0 ? pc / 2 * min(abs(y) / cmax, 1.0) : 0.0)
    plower = min(max(plower, 0.0), 1.0)
    lower, upper = up ? (plower, 1.0) : (0.0, plower)
    return (lower, upper, min(J, upper - lower))
end
