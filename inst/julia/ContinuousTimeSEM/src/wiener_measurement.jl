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

# Variability

A row whose item has a range of its nondecision time or start
(`EKFParameters.wienerhidden`) carries three more: `(st0, sz, k)`, WIENER's
fourth and fifth cells and the rule's node count. The nondecision time is
uniform over `tau +- st0/2` and the relative start uniform over `w +- sz/2`.
Given the boundary, nondecision time and start a trial is the exact Gaussian
observation of the drift above, so the row is a mixture of Gaussian
observations: a `k`-point Gauss-Legendre rule over the start, and over the
nondecision time `k + 4` nodes in the log of the decision time it leaves,
held where the decision time's density is (`_wiener_panel`). Its
moments are the mixture's, collapsed to a mean and a variance
(`_wiener_mixture!`), with partials by hand, so the sweeps take the row's
second order as for any other kind. A range that passes the response time ends
at the edge (held smoothly above `_WIENER_T0`), where the density ends:
otherwise the nodes past the response take the continuation's charge and the
objective follows whichever node crossed it.

Two things once in this kind are not. Contaminant trials, either response at
a time uniform up to a longest one, are a uniform mixture component of the
manifest (`ctModel(TDrandom = )`, component_mixture.jl), whose row
calls this kind for the rest. Delayed decisions, a proportion of trials whose
nondecision time was longer by a uniform delay, were removed (Charles,
2026-12-12); a component with its own nondecision time is a delay of a fixed
length.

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

The exponentials come from three. On either side of `k = 0` the exponent of
term `k + 1` is that of term `k` less `(4|k| + 2 +- 2ws) / u`, so each term's
exponential is the last one's times a ratio, and each ratio is the last one's
times `exp(-4 / u)`. The terms fall with `|k|`, so a term that underflows
leaves the rest of its side at zero, which they are to working precision.
"""
@inline function _wiener_logS_small(u, ws)
    S = zero(u * ws) + ws
    Su = zero(S)
    Sw = one(S)
    iu = inv(u)
    C = exp(-4 * iu)
    for side in (1, -1)
        # Term `side`'s exponential, and the ratio from it to the next.
        e = exp(-(2 + 2 * side * ws) * iu)
        ratio = e * C
        for m in 1:_WIENER_KSMALL
            k = side * m
            c = 2 * k * k + 2 * k * ws
            term = (ws + 2 * k) * e
            S += term
            Su += term * c * iu * iu
            Sw += e - term * (2 * k) * iu
            e *= ratio
            ratio *= C
        end
    end
    lS, ok = _wiener_logpos(S, 1e-12)
    ok || return (lS, zero(lS), zero(lS))
    return (lS, Su / S, Sw / S)
end

"""
    _wiener_logS_large(u, ws, lu)

`log S` from the large-time series, `log g + log(2 pi u^3) / 2 + ws^2 / 2u` with
`g = pi sum_k k exp(-k^2 pi^2 u / 2) sin(k pi ws)`, `k = 1..K`, and its partials
in `u` and `ws`. `lu` is `log(u)`, which the blend reads too.

The terms come from one exponential and one sine and cosine: with
`q = exp(-pi^2 u / 2)`, term `k`'s exponential (`k^2 pi^2 u / 2` less the
`pi^2 u / 2` taken out) is `q^(k^2 - 1)`, the last one's times `q^(2k - 1)`, and
`sin(k pi ws)` and `cos(k pi ws)` are the last ones turned by `pi ws`. The turn
adds no cancellation where `ws` is near 0 or 1 and the sines are small.
"""
@inline function _wiener_logS_large(u, ws, lu)
    L = zero(u * ws)
    Lu = zero(L)
    Lw = zero(L)
    q = exp(-pi * pi / 2 * u)
    q2 = q * q
    e = one(L)
    step = q2 * q
    s1, c1 = sincos(pi * ws)
    s = s1
    c = c1
    for k in 1:_WIENER_KLARGE
        r = (k * k - 1) * pi * pi / 2
        L += k * e * s
        Lu -= k * e * s * r
        Lw += k * e * c * k * pi
        e *= step
        step *= q2
        s, c = s * c1 + c * s1, c * c1 - s * s1
    end
    lL, ok = _wiener_logpos(L, 1e-300)
    value = _WIENER_LARGE_C + 1.5 * lu + ws * ws / (2 * u) - pi * pi / 2 * u + lL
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
    lu = log(u)
    ls, lsu, lsw = _wiener_logS_small(u, ws)
    ll, llu, llw = _wiener_logS_large(u, ws, lu)
    ω = _logistic(_WIENER_BLEND * lu)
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
    # softplus and the logistic at kg and -kg from one exponential, each as
    # `_wiener_softplus` and `_logistic` take it on that side of zero.
    if kg > 0
        e = exp(-kg)
        l = log1p(e)
        spp, spn = kg + l, l
        lgp, lgn = inv(1 + e), e / (1 + e)
    else
        e = exp(kg)
        l = log1p(e)
        spp, spn = l, l - kg
        lgp, lgn = e / (1 + e), inv(1 + e)
    end
    t = _WIENER_T0 + spp / _WIENER_EDGE
    t_tau = -lgp
    d = spn / _WIENER_EDGE
    charge = _WIENER_SLOPE * d + _WIENER_QUAD * d * d
    charge_tau = (_WIENER_SLOPE + 2 * _WIENER_QUAD * d) * lgn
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
Whether a Wiener row's extras carry variability that is not zero:
`(st0, sz, k)` after `(sv, a, tau, w)` (the module's header). Decided on the
values, so a row whose
cells are all zero is the plain kernel's to the last bit; a free cell's
transform does not reach zero.
"""
@inline function _wiener_mixed(extras)
    length(extras) >= _WIENER_HIDDEN_EXTRAS || return false
    return _primal(extras[5]) > 0 || _primal(extras[6]) > 0
end

"""The extras a Wiener row with variability carries:
`(sv, a, tau, w, st0, sz, k)`, WIENER's five cells between `sv` and the rule's
node count."""
const _WIENER_HIDDEN_EXTRAS = 7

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

"""How many more nodes than the rule's count the nondecision range takes
(`_wiener_panel`): 7 at the count 3 that `measurementnodes = 'auto'` starts
at."""
const _WIENER_CORE_MORE = 4
@inline _wiener_core(k::Int) = k + _WIENER_CORE_MORE
"""How far the density's exponent has fallen at the ends of a span of `K`
nodes: 4 at 5 nodes and 0.75 more a node, 5.5 at 7. At those the rule's total
over response times was within 0.3% of the exact one at 7 nodes for a
decision time however narrow; a longer span at the same nodes credited it
more, a shorter one less."""
@inline _wiener_span_fall(K::Int) = 4.0 + 0.75 * (K - 5)
"""How far past a span's end a range wholly outside it is given nodes, in the
density's own rate of change there."""
const _WIENER_ZONE = 8.0
"""The span's length over the scale of the smooth minimum and maximum that
bring a span's end to such a range, and over the width of the ramp that holds
the panel inside a range."""
const _WIENER_HOLD = 40.0
const _WIENER_RAMP = 8.0
"""The drift times the distance to the boundary over which the span turns from
a drift towards the boundary to one away from it. At 0.001 the span's ends
turned within a change of drift a difference step crosses, and the Laplace
objective's gradient was 1e-4 of itself from its differences."""
const _WIENER_SIGN = 0.3

"""
A value and its partials in the six inputs a Wiener row's nondecision rule
reads, `(ebar, b, a, tau, w, st0)`. `_wiener_panel` is run at these where a
row's partials are wanted, so the layout's partials are the chain rule's.
"""
struct _WienerG{T}
    v::T
    d::NTuple{6,T}
end
@inline _wg(v::T, i::Int) where {T} =
    _WienerG{T}(v, ntuple(c -> c == i ? one(T) : zero(T), Val(6)))
@inline _wg_chain(x::_WienerG{T}, v::T, dv::T) where {T} =
    _WienerG{T}(v, ntuple(c -> dv * x.d[c], Val(6)))
@inline _primal(x::_WienerG) = _primal(x.v)
@inline Base.:+(x::_WienerG{T}, y::_WienerG{T}) where {T} =
    _WienerG{T}(x.v + y.v, ntuple(c -> x.d[c] + y.d[c], Val(6)))
@inline Base.:-(x::_WienerG{T}, y::_WienerG{T}) where {T} =
    _WienerG{T}(x.v - y.v, ntuple(c -> x.d[c] - y.d[c], Val(6)))
@inline Base.:*(x::_WienerG{T}, y::_WienerG{T}) where {T} =
    _WienerG{T}(x.v * y.v, ntuple(c -> x.d[c] * y.v + x.v * y.d[c], Val(6)))
@inline function Base.:/(x::_WienerG{T}, y::_WienerG{T}) where {T}
    q = x.v / y.v
    return _WienerG{T}(q, ntuple(c -> (x.d[c] - q * y.d[c]) / y.v, Val(6)))
end
@inline Base.:-(x::_WienerG{T}) where {T} = _WienerG{T}(-x.v, ntuple(c -> -x.d[c], Val(6)))
@inline Base.:+(x::_WienerG{T}, y::Real) where {T} = _WienerG{T}(x.v + y, x.d)
@inline Base.:+(y::Real, x::_WienerG) = x + y
@inline Base.:-(x::_WienerG{T}, y::Real) where {T} = _WienerG{T}(x.v - y, x.d)
@inline Base.:-(y::Real, x::_WienerG{T}) where {T} =
    _WienerG{T}(y - x.v, ntuple(c -> -x.d[c], Val(6)))
@inline Base.:*(x::_WienerG{T}, y::Real) where {T} =
    _WienerG{T}(x.v * y, ntuple(c -> x.d[c] * y, Val(6)))
@inline Base.:*(y::Real, x::_WienerG) = x * y
@inline Base.:/(x::_WienerG{T}, y::Real) where {T} =
    _WienerG{T}(x.v / y, ntuple(c -> x.d[c] / y, Val(6)))
@inline function Base.:/(y::Real, x::_WienerG{T}) where {T}
    q = y / x.v
    return _WienerG{T}(q, ntuple(c -> -q * x.d[c] / x.v, Val(6)))
end
@inline Base.log(x::_WienerG) = _wg_chain(x, log(x.v), inv(x.v))
@inline Base.log1p(x::_WienerG) = _wg_chain(x, log1p(x.v), inv(1 + x.v))
@inline function Base.sqrt(x::_WienerG)
    r = sqrt(x.v)
    return _wg_chain(x, r, inv(2 * r))
end
@inline function Base.exp(x::_WienerG)
    e = exp(x.v)
    return _wg_chain(x, e, e)
end
@inline _wiener_softplus(x::_WienerG) =
    _wg_chain(x, _wiener_softplus(x.v), _logistic(x.v))
@inline Base.zero(x::_WienerG{T}) where {T} =
    _WienerG{T}(zero(T), ntuple(c -> zero(T), Val(6)))
"""`_wiener_softplus` for the panel's smooth minimum and maximum. Most rows are
far from their corners, where the value is its argument or nothing to a
double, and past 40 either way that is what is returned, without the
exponential."""
@inline function _wiener_hold(x)
    p = _primal(x)
    p > 40 && return x
    p < -40 && return zero(x)
    return _wiener_softplus(x)
end
"""
A ramp that is 0 up to 0 and `z - 1/2` from 1, twice differentiable between
(`z^3 - z^4 / 2`). It holds a panel's end inside a range: an end that is
outside leaves the range's own end where it is, exactly.
"""
@inline function _wiener_ramp(z)
    p = _primal(z)
    p <= 0 && return zero(z)
    p >= 1 && return z - 0.5
    return z * z * z * (1 - z / 2)
end
"""A row input as the layout reads it: itself for the moments alone, with its
partials where a Jacobian is filled."""
@inline _wiener_seed(::Nothing, v, i::Int) = v
@inline _wiener_seed(::AbstractMatrix{T}, v, i::Int) where {T} = _wg(zero(T) + v, i)
"""A value and six partials given apart, at the type their sum has: a row's
inputs can be of several (a jet beside plain numbers)."""
@inline function _wg_of(v, d::NTuple{6,Any})
    z = zero(v) + zero(d[1]) + zero(d[2]) + zero(d[3]) + zero(d[4]) + zero(d[5]) + zero(d[6])
    return _WienerG{typeof(z)}(z + v, (z + d[1], z + d[2], z + d[3], z + d[4], z + d[5],
        z + d[6]))
end
"""A node or its log weight as a component takes it: the value for the moments
alone, with its partials where a Jacobian is filled."""
@inline _wiener_pack(::Nothing, v, d) = v
@inline _wiener_pack(::AbstractMatrix, v, d) = _wg_of(v, d)
@inline _wg_value(x::_WienerG) = x.v
@inline _wg_value(x) = x

"""
    _wiener_panel(ebar, b, a, tau, wj, st0, rt, up, K)

Where a row's rule over its nondecision range puts its `K` Gauss-Legendre
nodes, in the log of the decision time: `(start, length)` of one panel inside
the range of decision times the nondecision range leaves, `(xl, xh)`: from
the log of the shortest, held smoothly above `_WIENER_T0` where the range
passes the response (a hold by a switch left the rule's slope in `tau` jumping
there by its own error, and a unit's inner mode sat on the jump, where Newton
cannot end), to the log of the longest.

The panel is the range held inside the span where the decision time's
density is. Under `eta ~ N(ebar, b)` the density's exponent in the decision
time `t` is `-(d - m t)^2 / (2 t (1 + b t))`, `d = a ws` the distance to the
boundary reached and `m` the drift towards it, and the times at which it has
fallen by `L` (`_wiener_span_fall`) from its largest are the roots of a
quadratic: the span `(t_lo, t_hi)`, the upper end no later than the
two-boundary decay allows. A drift away from the boundary has the shape of the
drift `|m| - 2 d b` towards it.

- A range inside the span is integrated whole: an end of the span outside the
  range leaves that end of the range where it is, to the last bit
  (`_wiener_ramp`), so such a row has the nodes of a rule over its whole range.
- A range that covers the span has its nodes on the span, which do not depend
  on the response time. Between, an end of the span that is inside the range
  by more than the ramp's width moves the panel's end to it, half the width
  beyond.
- A range wholly below or above the span has its mass at the end nearest it,
  within a few of the density's rates of change there (`_WIENER_ZONE`), and
  the span's end is brought to that.

A rule whose nodes follow the response is not a density of it. With `k` nodes
from the shortest decision time to the longest, the nodes of a range that
passes the response sat at nearly the same decision times for every response,
and a decision time narrower than their spacing was credited at every one: the
rule's total over response times reached 3.98 at 3 nodes and 1.26 at 11 where
the exact total was 0.55, and fits climbed to where it was largest (CT-SEM
scripts/ddm-eval-cost-2026-12). Here the spacing follows the density's width
wherever the range is longer than it, so the total stays within a fraction of
a percent of the exact one however narrow the decision time is.

Generic in its numbers: the row's own type for the moments, `_WienerG` for
their partials.
"""
function _wiener_panel(ebar, b, a, tau, wj, st0, rt::Float64, up::Bool, K::Int)
    top = rt - (tau - st0 / 2)
    bot = top - st0
    low = _WIENER_T0 + _wiener_hold(_WIENER_EDGE * (bot - _WIENER_T0)) / _WIENER_EDGE
    xl = log(low)
    xh = log(top)
    ws = up ? 1 - wj : wj
    m = up ? ebar : -ebar
    d = a * ws
    L = _wiener_span_fall(K)
    delta = _WIENER_SIGN / d
    n = sqrt(m * m + delta * delta)
    ve = n - d * b * (1 - m / n)
    vp = (ve + sqrt(ve * ve + delta * delta)) / 2
    dv = d * vp
    Sq = sqrt(L * L + 2 * L * dv + 2 * L * (b * (d * d)))
    den = dv + L + Sq
    tlo = d * d / den
    rhi = (vp * vp - 2 * L * b) / den
    a2 = a * a
    rcap = (pi * pi / (2 * (L + 2))) / a2
    dr = rhi - rcap
    r = (rhi + rcap + sqrt(dr * dr + 0.01 * (rcap * rcap))) / 2
    # The rates the density changes at past the span's ends: in 1 / t below
    # it, `(d^2 - vp^2 t_lo^2) / 2` written without its cancellation, and in t
    # above it.
    frac = (L + Sq) / den
    klo = d * d * frac * (2 - frac) / 2
    x = vp * vp - (d * r) * (d * r)
    eps = (0.1 * pi * pi) / a2
    lhi = (pi * pi / 2) / a2 + (x + sqrt(x * x + eps * eps)) / 4
    xa = log(tlo)
    xb = -log(r)
    span = xb - xa
    h = span / _WIENER_HOLD
    width = span / _WIENER_RAMP
    # The span's ends, or the zone at the range's nearer end where the range
    # lies outside the span.
    lower = xa - h * _wiener_hold((xa - (xh - log1p(_WIENER_ZONE * top / klo))) / h)
    upper = xb + h * _wiener_hold(((xl + log1p(_WIENER_ZONE / (lhi * low))) - xb) / h)
    start = xl + width * _wiener_ramp((lower - xl) / width)
    stop = xh - width * _wiener_ramp((xh - upper) / width)
    return (start, stop - start)
end

"""
    _wiener_rule(tau, st0, sz, y, k)

What a row's rules over its nondecision time and start need: `(ua, wa, ub, wb,
reaches, rt, lo)`. `ub` and `wb` are the start's `k` Gauss-Legendre nodes and
weights on (0, 1), one node where its width is zero. `reaches` says whether
the nondecision range leaves this response a decision time above the edge:
the longest, `rt - lo` with `lo` the range's lower end, against the shortest
as it is held above `_WIENER_T0`. Its nondecision nodes are then
`_wiener_panel`'s. Otherwise they are `ua` and `wa`, `k` nodes in the
nondecision time itself: a range wholly past the response, whose nodes each
take the continuation's charge. One node, `k = 1`, is the nondecision time at
its centre.
"""
@inline function _wiener_rule(tau::T, st0, sz, y::Real, k::Int) where {T}
    hst0 = _primal(st0) > 0 && k > 1
    ua, wa = _gauss_legendre01(hst0 ? k : 1)
    ub, wb = _gauss_legendre01(_primal(sz) > 0 ? k : 1)
    rt = abs(Float64(y))
    lo = tau - st0 / 2
    top = rt - lo
    bot = top - st0
    low = _WIENER_T0 + _wiener_softplus(_WIENER_EDGE * (bot - _WIENER_T0)) / _WIENER_EDGE
    return (ua, wa, ub, wb, hst0 && _primal(top) > _primal(low), rt, lo)
end

"""Start node `j` of a row's rule (`_wiener_rule`): `(wj, wsz)`, the start and
its partial in `sz` (in `w`, one)."""
@inline function _wiener_start(rule, tau::T, w, sz, j::Int) where {T}
    ub = rule[3]
    length(ub) > 1 || return (zero(T) + w, zero(T))
    v = @inbounds ub[j]
    return (w + sz * (v - 0.5), T(v - 0.5))
end

"""Node `i` of a nondecision range wholly past the response, or of none
(`_wiener_rule`): `(taui, ts)`, the nondecision time and its partial in `st0`
(in `tau`, one)."""
@inline function _wiener_past(rule, tau::T, st0, i::Int) where {T}
    ua = rule[1]
    length(ua) > 1 || return (zero(T) + tau, zero(T))
    u = @inbounds ua[i]
    return (rule[7] + st0 * u, T(u - 0.5))
end

"""
    _wiener_mixture!(J, ebar, s, y, extras)

`(logZ, mean - ebar, variance, true)` for a Wiener row with variability of its
nondecision time or start (the module's header) under `eta ~ N(ebar, s^2)`,
`s^2` holding `sv^2`: the mixture of the rules' Gaussian observations,
collapsed. With a `J`, zero on entry, its partials by hand in the columns
`_wiener_partials!` lays out, the extras' `(sv, a, tau, w, st0, sz, k)` -- `sv`
and `k` not read; with `nothing`, the moments alone. Each component is
`_wiener_mix_component!`'s. A start outside (0, 1) has no density: the row is
then not finite, an invalid point.
"""
function _wiener_mixture!(J, ebar::T, s::T, y::Real, extras) where {T}
    _, a, tau, w = _wiener_extras(extras)
    st0, sz = extras[5], extras[6]
    k = round(Int, Float64(_primal(extras[7])))
    partials = J !== nothing
    b = s * s
    rule = _wiener_rule(tau, st0, sz, y, k)
    ua, wa, ub, wb, reaches, rt = rule
    sums = (-Inf, zero(T), zero(T), zero(T))
    z0 = zero(T)
    @inbounds for j in eachindex(ub)
        wj, wsz = _wiener_start(rule, tau, w, sz, j)
        (0 < _primal(wj) < 1) || return (T(-Inf), zero(T), zero(T), true)
        lwb = log(wb[j])
        if reaches
            sums = _wiener_panel_components!(J, sums, y, a, b, ebar, tau, wj, st0, rt,
                k, lwb, wsz)
            continue
        end
        for i in eachindex(ua)
            taui, ts = _wiener_past(rule, tau, st0, i)
            sums = _wiener_mix_component!(J, sums, y, a, b, ebar,
                _wiener_pack(J, taui, (z0, z0, z0, one(T), z0, ts)), wj,
                _wiener_pack(J, z0 + (log(wa[i]) + lwb), (z0, z0, z0, z0, z0, z0)), wsz)
        end
    end
    ref, S0, M0, Q0 = sums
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
One Gaussian component of `_wiener_mixture!`, at nondecision time `t0g`, start
`wj` and log weight `lwg` beyond its kernel, added to the running sums
`(ref, sum e^A, sum e^A m, sum e^A (v + m^2))`, taken against the running
maximum `ref` and rescaled as it rises; returns the sums. With a `J`, the
component's partials go into `J`'s rows as the module's header describes: the
kernel's own, those through its nondecision time and log weight, which carry
their partials in the row's six inputs (`_WienerG`), and through the start in
`w` (one) and `sz` (`wsz`).
"""
function _wiener_mix_component!(J, sums, y::Real, a, b, ebar::T, t0g, wj, lwg,
    wsz) where {T}
    ref, S0, M0, Q0 = sums
    t0 = _wg_value(t0g)
    lwt = _wg_value(lwg)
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
    # The node's and its weight's partials in (ebar, b, a, tau, w, st0).
    td = t0g.d
    ld = lwg.d
    _wiener_mix_add!(J, 1, e, dev / V + lt * td[1] + ld[1], -b / V + mt * td[1],
        vt * td[1], m, vm)
    _wiener_mix_add!(J, 2, e, L + lt * td[2] + ld[2], dev * q / (V * V) + mt * td[2],
        (q / V)^2 + vt * td[2], m, vm)
    _wiener_mix_add!(J, 4, e, h_a - (dev / V) * z_a + lt * td[3] + ld[3],
        r * z_a + mt * td[3], vt * td[3], m, vm)
    _wiener_mix_add!(J, 5, e, lt * td[4] + ld[4], mt * td[4], vt * td[4], m, vm)
    wA = lw + lt * td[5] + ld[5]
    wM = mw + mt * td[5]
    wV = vt * td[5]
    _wiener_mix_add!(J, 6, e, wA, wM, wV, m, vm)
    _wiener_mix_add!(J, 7, e, lt * td[6] + ld[6], mt * td[6], vt * td[6], m, vm)
    _wiener_mix_add!(J, 8, e, wA * wsz, wM * wsz, wV * wsz, m, vm)
    return (ref, S0, M0, Q0)
end

"""
The components of one start's nondecision range, at `_wiener_panel`'s nodes,
added to `_wiener_mixture!`'s sums: each node a decision time `e^x`, at log
weight its rule's, the change of variable's (`x` and the panel's length) and
the uniform's (`-log st0`), with `lwb` the start node's.
"""
function _wiener_panel_components!(J, sums, y::Real, a, b, ebar::T, tau, wj, st0,
    rt::Float64, k::Int, lwb::Float64, wsz) where {T}
    K = _wiener_core(k)
    st0g = _wiener_seed(J, st0, 6)
    start, len = _wiener_panel(_wiener_seed(J, ebar, 1), _wiener_seed(J, b, 2),
        _wiener_seed(J, a, 3), _wiener_seed(J, tau, 4), _wiener_seed(J, wj, 5), st0g,
        rt, y > 0, K)
    base = log(len) - log(st0g)
    u, wt = _gauss_legendre01(K)
    @inbounds for i in eachindex(u)
        x = start + len * u[i]
        sums = _wiener_mix_component!(J, sums, y, a, b, ebar, rt - exp(x), wj,
            base + x + (log(wt[i]) + lwb), wsz)
    end
    return sums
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
integrated: `h + log N(z; eta, q + sv^2)`; with variability of the
nondecision time or start, their mixture (`_wiener_mixture!` at prior variance
`sv^2`).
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
variability of the nondecision time or start, the mixture's score and observed
information, the information held above a small floor."""
@inline function _wiener_score(eta, y::Real, extras)
    sv, a, tau, w = _wiener_extras(extras)
    _wiener_mixed(extras) && return _wiener_mixture_score(eta, y, extras)
    z, q, _ = _wiener_kernel(y, a, tau, w)
    V = q + sv * sv
    return ((z - eta) / V, inv(V))
end

function _wiener_mixture_score(eta::T, y::Real, extras) where {T}
    sv, a, tau, w = _wiener_extras(extras)
    st0, sz = extras[5], extras[6]
    k = round(Int, Float64(_primal(extras[7])))
    rule = _wiener_rule(tau, st0, sz, y, k)
    ua, wa, ub, wb, reaches, rt = rule
    sums = (-Inf, zero(T), zero(T), zero(T))
    for j in eachindex(ub)
        wj, _ = _wiener_start(rule, tau, w, sz, j)
        (0 < _primal(wj) < 1) || return (zero(T), one(T))
        lwb = @inbounds log(wb[j])
        if reaches
            # The panel's nodes at this drift, held where they are: the score
            # of the rule's components, not of their movement with the drift.
            K = _wiener_core(k)
            start, len = _wiener_panel(eta, sv * sv, a, tau, wj, st0, rt, y > 0, K)
            u, wt = _gauss_legendre01(K)
            for i in eachindex(u)
                x = start + len * @inbounds(u[i])
                sums = _wiener_score_component(sums, y, a, sv, eta, rt - exp(x), wj,
                    log(len) - log(st0) + x + (@inbounds(log(wt[i])) + lwb))
            end
            continue
        end
        for i in eachindex(ua)
            taui, _ = _wiener_past(rule, tau, st0, i)
            sums = _wiener_score_component(sums, y, a, sv, eta, taui, wj,
                @inbounds(log(wa[i])) + lwb)
        end
    end
    ref, S0, S1, S2 = sums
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
variability of the nondecision time or start, the mixture's (`_wiener_mixture!`).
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

A Wiener row's `(st0, sz, k)` (the module's header), zeros and one node where
the row carries none.
"""
@inline function _wiener_hidden(extras)
    length(extras) >= _WIENER_HIDDEN_EXTRAS || return (0.0, 0.0, 1)
    return (extras[5], extras[6], round(Int, Float64(_primal(extras[7]))))
end

"""
    _wiener_hidden_draw(extras, tau, w, rng)

Generation's draw of a trial's hidden variables, as the update integrates
them: a nondecision time uniform over `tau +- st0/2` and a start uniform over
`w +- sz/2`. Draws nothing, and leaves the stream alone, where the row has
none.
"""
function _wiener_hidden_draw(extras, tau::Float64, w::Float64, rng)
    _wiener_mixed(extras) || return tau, w
    st0, sz = map(x -> Float64(_primal(x)), _wiener_hidden(extras)[1:2])
    st0 > 0 && (tau += st0 * (rand(rng) - 0.5))
    sz > 0 && (w += sz * (rand(rng) - 0.5))
    return tau, w
end

"""
    _wiener_choice_moments(ebar, s2, extras)

The predicted choice of a Wiener row whose drift predictor is `N(ebar, s2)`
(`s2` without `sv^2`, which is added here): the probability of the upper
boundary averaged over the drift by 41 Gauss-Hermite nodes, and over the start
where the row has its range, and the Bernoulli variance of that.
What ctKalman and ctPredict report for the item.
"""
function _wiener_choice_moments(ebar::T, s2::T, extras) where {T}
    sv, a, _, w = _wiener_extras(extras)
    _, sz = _wiener_hidden(extras)
    spread = sqrt(max(s2 + sv * sv, zero(T)))
    nodes, weights = _gauss_hermite(41)
    ub, wb = _gauss_legendre01(_primal(sz) > 0 ? 15 : 1)
    m = zero(T)
    @inbounds for j in eachindex(ub), k in eachindex(nodes)
        v = ebar + sqrt(T(2)) * spread * T(nodes[k])
        wj = length(ub) > 1 ? w + sz * (ub[j] - 0.5) : w
        m += T(wb[j] * weights[k] / sqrt(pi)) * _wiener_upper_probability(v, a, wj)
    end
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
`_wiener_choice_moments`, and over the nondecision time and start where the
row has their ranges; the ratio is taken by the caller, after the mixture
predictive has averaged the three over its draws.
"""
function _wiener_item_cdf(ebar::Float64, s2::Float64, y::Real, extras)
    _, a, tau, w = _wiener_extras(extras)
    st0, sz = map(x -> Float64(_primal(x)), _wiener_hidden(extras)[1:2])
    a = Float64(_primal(a)); tau = Float64(_primal(tau)); w = Float64(_primal(w))
    up = y > 0
    spread = sqrt(max(s2, 0.0))
    nodes, weights = _gauss_hermite(41)
    # The nondecision time and start over 15-node rules where they vary: a
    # diagnostic, so one rule whatever the fit's.
    ua, wa = _gauss_legendre01(st0 > 0 ? 15 : 1)
    ub, wb = _gauss_legendre01(sz > 0 ? 15 : 1)
    plower = 0.0
    J = 0.0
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
            J += wa[i] * wk * max(pb - _wiener_survival(t, vv, a, ww), 0.0)
        end
    end
    plower = min(max(plower, 0.0), 1.0)
    lower, upper = up ? (plower, 1.0) : (0.0, plower)
    return (lower, upper, min(J, upper - lower))
end
