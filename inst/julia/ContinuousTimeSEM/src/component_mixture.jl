"""
Mixture components of a manifest variable (what the binary values of
ctModel's `TDrandom` make of it): its density as a weighted sum of the
variable's own density and components beside it, each either that density at
replaced cells or a fixed density that does not involve the state. A component
belongs to a drawn value (`CTSEMDrawn`); a row run once per value holds its
proportion at 0 or 1 (drawn_update.jl), and every other row mixes it here.

# The model

With proportions `s_1..s_K` in the order written, a component's proportion is
of the observations the components before it did not take:

    w_k = s_k prod_{j<k} (1 - s_j),      w_0 = prod_j (1 - s_j)

`w_0` the variable as specified. Given the linear predictor an observation's
density is `sum_k w_k f_k(y)`, and which component it came from is drawn anew
at each row.

# The row

Under `eta ~ N(a, b)` a component of the variable's own kind is the kind's row
function at the component's extras, intercept and dispersion
(`_binary_moments`, `_binary_moment_partials!`), which gives
`(logZ_k, m_k, v_k)`; a fixed component gives `(log f_k(y), 0, b)`, its
posterior the prior. With `A_k = log w_k + logZ_k` and `p_k = exp(A_k - logZ)`

    logZ = logsumexp_k A_k,   m = sum_k p_k m_k,   v = sum_k p_k (v_k + m_k^2) - m^2

and the partials are the chain rule over these. Each component is integrated on
its own, centred on its own mode, for the reason `_asymptote_moments` gives for
a likelihood that is not log-concave. `_asymptote_moments` is this for the
binary kind, and the tests hold this against it. A choice and response time's
contaminant trials, once inside `_wiener_mixture!`, are a uniform component:
the two agreed to rounding before the kind's own was removed
(CT-SEM review/SPEC-component-mixture-2026-12-11.md).

A count's dispersion and a Wiener row's drift variability ride the predictor's
variance, and components may differ in them, so for a mixed row the update
does not add them (`_ekf_binary_update!`): each component is taken at its own
`b_k = b + sigma_k^2`, and its moments brought back to the predictor without
the dispersion, whose variance `b` the update projects by:
`r = b / b_k`, `m = r m_k`, `v = b - r^2 (b_k - v_k)`.

# The kind and the extras

A row function takes a manifest's extras and kind and nothing else, so both
say that the manifest has components: the kind is its type plus
`CTSEM_OBS_MIXED` (`_item_kind`), and the extras, as `_ordinal_thresholds!`
assembles them, are

    base (nb) | proportions (K) | a block a component | tail

A block is `shift, pad, copy (nb)` for a component of the variable's own kind
-- its intercept's shift, a column the partials use, and its extras: the
base's with the replaced ones overwritten -- and one entry, its parameter, for
a fixed one. The tail is constants: `body, value, proportion column, cell column`
a component, `component, position, column` a replaced extra, then how many
replaced extras, `K` and `nb`. The columns are MIXTURE's, which the reverse
passes read off the extras to hand each cotangent back
(`_mixture_extras_cotangent!`), having no workspace to ask.
"""

const CTSEM_OBS_MIXED = 10
const _MIX_CELLS = 1
const _MIX_UNIFORM = 2
const _MIX_POINT = 3

@inline _mixed_kind(kind::Int) = kind >= CTSEM_OBS_MIXED

"""The kind the row functions take for manifest `i`: its type, plus
`CTSEM_OBS_MIXED` where it has mixture components."""
@inline function _item_kind(sp, i::Int)
    t = Int(@inbounds sp.manifesttype[i])
    mx = sp.measurement.mixtures
    return (i <= length(mx) && !isempty(@inbounds(mx[i]).body)) ? t + CTSEM_OBS_MIXED : t
end

"""Whether manifest `i` has mixture components."""
@inline function _item_mixed(sp, i::Int)
    mx = sp.measurement.mixtures
    return i <= length(mx) && !isempty(@inbounds(mx[i]).body)
end

"""Where a mixed row's extras keep what: their length, the base's count, the
components, the replaced extras, and where the tail's component entries and
replaced extras start."""
struct _MixLayout
    n::Int
    nb::Int
    K::Int
    R::Int
    t0::Int
    r0::Int
end

@inline function _mix_layout(x)
    n = length(x)
    @inbounds begin
        nb = Int(_primal(x[n]))
        K = Int(_primal(x[n - 1]))
        R = Int(_primal(x[n - 2]))
    end
    r0 = n - 3 * R - 2
    return _MixLayout(n, nb, K, R, r0 - 4 * K, r0)
end

@inline _mix_body(x, l::_MixLayout, k::Int) = Int(_primal(@inbounds x[l.t0 + 4 * (k - 1)]))
@inline _mix_value(x, l::_MixLayout, k::Int) =
    Float64(_primal(@inbounds x[l.t0 + 4 * (k - 1) + 1]))
@inline _mix_propcol(x, l::_MixLayout, k::Int) =
    Int(_primal(@inbounds x[l.t0 + 4 * (k - 1) + 2]))
@inline _mix_cellcol(x, l::_MixLayout, k::Int) =
    Int(_primal(@inbounds x[l.t0 + 4 * (k - 1) + 3]))

"""Whether a kind's first extra is a dispersion that rides the predictor's
variance (`_count_dispersion`)."""
@inline _mix_dispersed(base::Int, nb::Int) =
    (base == CTSEM_OBS_COUNT || base == CTSEM_OBS_WIENER) && nb >= 1

"""How many extras a manifest with components `mx` and `nb` base extras
assembles into."""
function _mixture_extras_count(mx::CTSEMItemMixture, nb::Int)
    K = length(mx.body)
    n = nb + K
    R = 0
    for k in 1:K
        n += mx.body[k] == _MIX_CELLS ? 2 + nb : 1
        R += length(mx.pos[k])
    end
    return n + 4 * K + 3 * R + 3
end

"""The most extras a manifest with components assembles into where its own
are at most `nb`, 0 for a model without components. A bound: the scratch
they are written to is sized by it (`ContinuousEKFWorkspace`)."""
function _mixture_extras_max(sp, nb::Int)
    most = 0
    mx = sp.measurement.mixtures
    for i in eachindex(mx)
        isempty(mx[i].body) && continue
        most = max(most, _mixture_extras_count(mx[i], nb))
    end
    return most
end

"""
    _mixture_extras!(ws, pars, row, nb)

Manifest `row`'s extras with its components, after its own `nb`, which
`_base_thresholds!` has written to the workspace scratch (the module's header
gives the layout). A component's copy of the extras is the base's as
assembled, so cumulated thresholds and a censored row's limits come with it.
"""
function _mixture_extras!(ws, pars, row::Int, nb::Int)
    mx = @inbounds ws.sp.measurement.mixtures[row]
    K = length(mx.body)
    th = ws.thresholds
    Z = zero(eltype(th))
    M = pars.MIXTURE
    @inbounds begin
        # A component of a drawn value the row's run holds takes the held 0
        # or 1 as its proportion (drawn_update.jl).
        pin = ws.drawn.pin
        for k in 1:K
            v = mx.source[k]
            held = v > 0 ? pin[v] : -1
            th[nb + k] = held < 0 ? M[row, mx.proportion[k]] : (held == 1 ? one(Z) : Z)
        end
        o = nb + K
        for k in 1:K
            if mx.body[k] == _MIX_CELLS
                th[o + 1] = mx.cell[k] > 0 ? M[row, mx.cell[k]] : Z
                th[o + 2] = Z
                for j in 1:nb
                    th[o + 2 + j] = th[j]
                end
                pos, col = mx.pos[k], mx.col[k]
                for q in eachindex(pos)
                    th[o + 2 + pos[q]] = M[row, col[q]]
                end
                o += 2 + nb
            else
                th[o + 1] = mx.cell[k] > 0 ? M[row, mx.cell[k]] : Z
                o += 1
            end
        end
        R = 0
        for k in 1:K
            th[o + 1] = mx.body[k]
            th[o + 2] = mx.value[k]
            # No column for a held proportion: it has no cotangent.
            v = mx.source[k]
            th[o + 3] = (v > 0 && pin[v] >= 0) ? 0 : mx.proportion[k]
            th[o + 4] = mx.cell[k]
            o += 4
        end
        for k in 1:K
            pos, col = mx.pos[k], mx.col[k]
            for q in eachindex(pos)
                th[o + 1] = k
                th[o + 2] = pos[q]
                th[o + 3] = col[q]
                o += 3
                R += 1
            end
        end
        th[o + 1] = R
        th[o + 2] = K
        th[o + 3] = nb
    end
    return view(th, 1:(o + 3))
end

"""The extras a mixed row reads: everything before the tail."""
@inline function _mixture_extras_read(x)
    l = _mix_layout(x)
    return 1:(l.t0 - 1)
end

# ---------------------------------------------------------------- components

"""
A fixed component's log density at `y`, with its partials in its parameter
and in a censored base's half-width: `(L, dpar, dh)`.

A point is all mass at `value`: a count's or a category's value, or a
censored row's limit, where a value recorded at that limit has it. A uniform
is every category equally likely (`value` their number); between a censored
row's limits on the recorded scale, a density for a value recorded exactly
and the part of the range its interval covers with a half-width; and for a
choice and response time either response at a time uniform up to `par`.
"""
@inline function _mix_fixed(y::Real, x, l::_MixLayout, base::Int, body::Int,
    value::Float64, par)
    z = zero(par)
    none = z - Inf
    if body == _MIX_POINT
        if base == CTSEM_OBS_CENSORED
            lower = Float64(_primal(@inbounds x[1]))
            upper = Float64(_primal(@inbounds x[2]))
            hit = (value <= lower && _censored_at(y, lower, false)) ||
                (value >= upper && _censored_at(y, upper, true))
            return (hit ? z : none, z, z)
        end
        return (y == value ? z : none, z, z)
    end
    if base == CTSEM_OBS_WIENER
        (_primal(par) > 0 && abs(Float64(y)) <= _primal(par)) || return (none, z, z)
        return (log(0.5 / par), -inv(par), z)
    elseif base == CTSEM_OBS_CENSORED
        lower = Float64(_primal(@inbounds x[1]))
        upper = Float64(_primal(@inbounds x[2]))
        (isfinite(lower) && isfinite(upper)) || return (none, z, z)
        yf = Float64(y)
        h = l.nb >= 5 ? @inbounds(x[4]) : z
        hp = Float64(_primal(h))
        if hp > 0
            below = yf - hp > lower
            above = yf + hp < upper
            lo = below ? yf - h : z + lower
            hi = above ? yf + h : z + upper
            _primal(hi - lo) > 0 || return (none, z, z)
            return (log(hi - lo) - log(upper - lower), z, (below + above) / (hi - lo))
        end
        (lower < yf < upper) || return (none, z, z)
        return (z - log(upper - lower), z, z)
    elseif base == CTSEM_OBS_BINARY || base == CTSEM_OBS_ORDINAL
        return (z - log(value), z, z)
    end
    return (none, z, z)
end

"""
A component of the row's own kind under `eta ~ N(a, b)`: `(logZ, m, v)`, the
moments those of the predictor without the component's dispersion (the
module's header). `s` is `sqrt(b)` as the caller has it, which at `b = 0`
carries no partial a square root would spoil.
"""
@inline function _mix_kind_moments(a, s, b, y::Real, nodes, weights, ex, base::Int,
    disp::Bool)
    if disp
        sig = @inbounds ex[1]
        if _primal(sig) != 0
            bk = b + sig * sig
            ak, sk = promote(a, sqrt(bk))
            L, m, v = _binary_moments(ak, sk, y, nodes, weights, ex, base)
            r = b / bk
            return (L, r * m, b - r * r * (bk - v))
        end
    end
    ak, sk = promote(a, s)
    return _binary_moments(ak, sk, y, nodes, weights, ex, base)
end

"""A component into the running sums `(ref, sum e^A, sum e^A m, sum e^A (v +
m^2))`, taken against the running maximum `ref` and rescaled as it rises."""
@inline function _mix_fold(sums, A, M, V)
    ref, S0, M0, Q0 = sums
    Ap = Float64(_primal(A))
    Ap == -Inf && return sums
    if Ap > ref
        f = isfinite(ref) ? exp(ref - Ap) : 0.0
        S0 *= f
        M0 *= f
        Q0 *= f
        ref = Ap
    end
    e = exp(A - ref)
    return (ref, S0 + e, M0 + e * M, Q0 + e * (V + M * M))
end

"""
    _mixture_moments(a, s, y, nodes, weights, x, kind)

`(logZ, mean - a, variance)` of a row with mixture components under
`eta ~ N(a, s^2)`, `s^2` without any dispersion (the module's header).
"""
function _mixture_moments(a::T, s::T, y::Real, nodes, weights, x, kind::Int) where {T}
    R = promote_type(T, eltype(x))
    base = kind - CTSEM_OBS_MIXED
    l = _mix_layout(x)
    nb, K = l.nb, l.K
    b = _primal(s) > 0 ? s * s : zero(s)
    disp = _mix_dispersed(base, nb)
    lw0 = zero(R)
    @inbounds for k in 1:K
        lw0 += log1p(-x[nb + k])
    end
    L, M, V = _mix_kind_moments(a, s, b, y, nodes, weights, view(x, 1:nb), base, disp)
    sums = _mix_fold((-Inf, zero(R), zero(R), zero(R)), lw0 + L, zero(R) + M, zero(R) + V)
    o = nb + K
    rest = zero(R)
    @inbounds for k in 1:K
        sk = x[nb + k]
        lw = log(sk) + rest
        rest += log1p(-sk)
        body = _mix_body(x, l, k)
        if body == _MIX_CELLS
            L, M, V = _mix_kind_moments(a + x[o + 1], s, b, y, nodes, weights,
                view(x, (o + 3):(o + 2 + nb)), base, disp)
            sums = _mix_fold(sums, lw + L, zero(R) + M, zero(R) + V)
            o += 2 + nb
        else
            Lf, _, _ = _mix_fixed(y, x, l, base, body, _mix_value(x, l, k), x[o + 1])
            sums = _mix_fold(sums, lw + Lf, zero(R), zero(R) + b)
            o += 1
        end
    end
    ref, S0, M0, Q0 = sums
    isfinite(ref) || return (R(-Inf), zero(R), zero(R))
    Mm = M0 / S0
    return (ref + log(S0), Mm, Q0 / S0 - Mm * Mm)
end

"""
    _mixture_loglikelihood(eta, y, x, kind)

A mixed row's log density given the linear predictor `eta`: the components'
(`_category_loglikelihood` at each one's intercept and extras) at their
weights.
"""
_mixture_loglikelihood(eta, y::Real, x, kind::Int) =
    _mixture_loglikelihood(_category_loglikelihood, eta, y, x, kind)

"""The same with `f(eta, y, extras, kind)` for a component's log density: on
the state-explicit path `_ctsem_state_loglikelihood`, which integrates a
count's dispersion."""
function _mixture_loglikelihood(f::F, eta::T, y::Real, x, kind::Int) where {F,T}
    R = promote_type(T, eltype(x))
    base = kind - CTSEM_OBS_MIXED
    l = _mix_layout(x)
    nb, K = l.nb, l.K
    lw0 = zero(R)
    @inbounds for k in 1:K
        lw0 += log1p(-x[nb + k])
    end
    acc = lw0 + f(zero(R) + eta, y, view(x, 1:nb), base)
    o = nb + K
    rest = zero(R)
    @inbounds for k in 1:K
        sk = x[nb + k]
        lw = log(sk) + rest
        rest += log1p(-sk)
        body = _mix_body(x, l, k)
        if body == _MIX_CELLS
            acc = _logaddexp(acc, lw + f(zero(R) + eta + x[o + 1], y,
                view(x, (o + 3):(o + 2 + nb)), base))
            o += 2 + nb
        else
            Lf, _, _ = _mix_fixed(y, x, l, base, body, _mix_value(x, l, k), x[o + 1])
            acc = _logaddexp(acc, lw + Lf)
            o += 1
        end
    end
    return acc
end

# ------------------------------------------------------------------ partials

"""
A component of the row's own kind with its partials in `W`, whose columns are
`a`, `b` and the component's extras: `(logZ, m, v, handled)`, the moments and
partials those of the predictor without the component's dispersion.

With `r = b / b_k`, `b_k = b + sigma^2`: `m = r m_k`, `v = b - r^2 (b_k - v_k)`,
so a moment's partial in `a` or an extra is the kind's times `r` or `r^2`, and
`b` and `sigma` move `r` too, `dr/db = sigma^2 / b_k^2`,
`dr/dsigma = -2 sigma r / b_k`. The kind leaves the dispersion's own column
alone, since it reaches it through `b_k`.
"""
function _mix_kind_partials!(W::AbstractMatrix{T}, a::T, b::T, y::Real, nodes, weights,
    ex, base::Int, disp::Bool) where {T}
    nbk = length(ex)
    sig = disp ? T(@inbounds ex[1]) : zero(T)
    spread = disp && _primal(sig) != 0
    bk = spread ? b + sig * sig : b
    L, m, v, handled = _binary_moment_partials!(W, a, bk, y, nodes, weights, ex, base)
    handled || return (L, m, v, false)
    if _primal(L) == -Inf
        @inbounds for c in 1:(2 + nbk), r in 1:3
            W[r, c] = zero(T)
        end
        return (T(-Inf), zero(T), zero(T), true)
    end
    spread || return (L, m, v, true)
    r = b / bk
    rb = sig * sig / (bk * bk)
    rs = -2 * sig * r / bk
    @inbounds begin
        Lb, mb, vb = W[1, 2], W[2, 2], W[3, 2]
        W[2, 1] *= r
        W[3, 1] *= r * r
        W[2, 2] = rb * m + r * mb
        W[3, 2] = 1 - 2 * r * rb * (bk - v) - r * r * (1 - vb)
        W[1, 3] += 2 * sig * Lb
        W[2, 3] = r * W[2, 3] + rs * m + 2 * sig * r * mb
        W[3, 3] = r * r * W[3, 3] - 2 * r * rs * (bk - v) - 2 * sig * r * r * (1 - vb)
        for j in 2:nbk
            W[2, 2 + j] *= r
            W[3, 2 + j] *= r * r
        end
    end
    return (L, r * m, b - r * r * (bk - v), true)
end

"""A component's partials `(dA, dm, dv)` in some input as its part of the
mixture's sums, at its weight `p`, mean `m` and `vm = v + m^2`."""
@inline _mix_g(p, m, vm, dA, dm, dv) =
    (p * dA, p * (dA * m + dm), p * (dA * vm + dv + 2 * m * dm))

"""The mixture's partials in an input from the components' summed parts `G`,
at the mixture's mean `Mm` and second moment `E2`."""
@inline function _mix_final(G, Mm, E2)
    dL = G[1]
    dM = G[2] - Mm * dL
    return (dL, dM, G[3] - E2 * dL - 2 * Mm * dM)
end

@inline function _mix_put!(J, c::Int, F)
    @inbounds begin
        J[1, c] = F[1]
        J[2, c] = F[2]
        J[3, c] = F[3]
    end
    return nothing
end

@inline _mix_col(J, c::Int) = @inbounds (J[1, c], J[2, c], J[3, c])

"""A row one of whose components' rules hands it to forward mode
(`_binary_moment_dual!`): `J` zero again, since what was written so far is
some components' partials and their kept moments."""
function _mix_unhandled!(J::AbstractMatrix{T}, n::Int) where {T}
    @inbounds for c in 1:(2 + n), r in 1:3
        J[r, c] = zero(T)
    end
    return (T(-Inf), zero(T), zero(T), false)
end

"""
    _mixture_partials!(J, a, b, y, nodes, weights, x, kind)

`_mixture_moments` at `s^2 = b` with its partials in `J` by hand, as
`_binary_moment_jacobian` lays them out: rows `logZ`, mean offset and
variance; columns `a`, `b`, then the row's extras. Returns
`(logZ, offset, variance, handled)`, `handled` false where a component's rule
hands the row to forward mode.

Each component of the row's own kind writes its partials where its extras'
columns are: the base into the first columns, as for a row without
components, and a block through a view of its `shift, pad, copy` columns, so
that its partials in `a` and `b` land on the shift's and the pad's. A
component's moments are kept in a column of its tail entry until every one is
known; then each column takes its component's part of the mixture's sums,
those of `a` and `b` every component's, and a proportion's every weight it
moves.
The tail's columns end zero.
"""
function _mixture_partials!(J::AbstractMatrix{T}, a::T, b::T, y::Real, nodes, weights, x,
    kind::Int) where {T}
    promote_type(T, eltype(x)) === T || return (T(-Inf), zero(T), zero(T), false)
    base = kind - CTSEM_OBS_MIXED
    l = _mix_layout(x)
    n, nb, K = l.n, l.nb, l.K
    disp = _mix_dispersed(base, nb)
    @inbounds for c in 1:(2 + n), r in 1:3
        J[r, c] = zero(T)
    end
    lw0 = zero(T)
    @inbounds for k in 1:K
        lw0 += log1p(-x[nb + k])
    end
    c0 = 2 + n - 1
    # The base's partials in its own columns, as each component's block is.
    L, M, V, handled = _mix_kind_partials!(view(J, :, 1:(2 + nb)), a, b, y, nodes,
        weights, view(x, 1:nb), base, disp)
    handled || return _mix_unhandled!(J, n)
    _mix_put!(J, c0, (lw0 + L, M, V))
    o = nb + K
    rest = zero(T)
    @inbounds for k in 1:K
        sk = x[nb + k]
        lw = log(sk) + rest
        rest += log1p(-sk)
        body = _mix_body(x, l, k)
        ch = 2 + l.t0 + 4 * (k - 1)
        if body == _MIX_CELLS
            W = view(J, :, (2 + o + 1):(2 + o + 2 + nb))
            L, M, V, handled = _mix_kind_partials!(W, a + x[o + 1], b, y, nodes, weights,
                view(x, (o + 3):(o + 2 + nb)), base, disp)
            handled || return _mix_unhandled!(J, n)
            _mix_put!(J, ch, (lw + L, M, V))
            o += 2 + nb
        else
            Lf, dpar, dh = _mix_fixed(y, x, l, base, body, _mix_value(x, l, k), x[o + 1])
            _mix_put!(J, ch, (lw + Lf, zero(T), b))
            J[1, 2 + o + 1] = dpar
            J[1, ch + 1] = dh
            o += 1
        end
    end
    # The mixture's value and moments.
    ref = Float64(_primal(@inbounds J[1, c0]))
    @inbounds for k in 1:K
        ref = max(ref, Float64(_primal(J[1, 2 + l.t0 + 4 * (k - 1)])))
    end
    if !(ref > -Inf)
        @inbounds for c in 1:(2 + n), r in 1:3
            J[r, c] = zero(T)
        end
        return (T(-Inf), zero(T), zero(T), true)
    end
    S0 = zero(T)
    Mm = zero(T)
    E2 = zero(T)
    @inbounds for k in 0:K
        A, Mk, Vk = _mix_col(J, k == 0 ? c0 : 2 + l.t0 + 4 * (k - 1))
        _primal(A) > -Inf || continue
        e = exp(A - ref)
        S0 += e
        Mm += e * Mk
        E2 += e * (Vk + Mk * Mk)
    end
    Mm /= S0
    E2 /= S0
    # Each column's part of the sums. The base first: a fixed component's
    # partial in a censored row's half-width joins that column after it.
    A, Mk, Vk = _mix_col(J, c0)
    p = _primal(A) > -Inf ? exp(A - ref) / S0 : zero(T)
    vm = Vk + Mk * Mk
    ga = _mix_g(p, Mk, vm, _mix_col(J, 1)...)
    gb = _mix_g(p, Mk, vm, _mix_col(J, 2)...)
    for j in 1:nb
        _mix_put!(J, 2 + j, _mix_final(_mix_g(p, Mk, vm, _mix_col(J, 2 + j)...), Mm, E2))
    end
    o = nb + K
    @inbounds for k in 1:K
        body = _mix_body(x, l, k)
        ch = 2 + l.t0 + 4 * (k - 1)
        A, Mk, Vk = _mix_col(J, ch)
        p = _primal(A) > -Inf ? exp(A - ref) / S0 : zero(T)
        vm = Vk + Mk * Mk
        if body == _MIX_CELLS
            cs = 2 + o + 1
            G = _mix_g(p, Mk, vm, _mix_col(J, cs)...)
            ga = (ga[1] + G[1], ga[2] + G[2], ga[3] + G[3])
            _mix_put!(J, cs, _mix_final(G, Mm, E2))
            G = _mix_g(p, Mk, vm, _mix_col(J, cs + 1)...)
            gb = (gb[1] + G[1], gb[2] + G[2], gb[3] + G[3])
            _mix_put!(J, cs + 1, (zero(T), zero(T), zero(T)))
            for j in 1:nb
                _mix_put!(J, cs + 1 + j,
                    _mix_final(_mix_g(p, Mk, vm, _mix_col(J, cs + 1 + j)...), Mm, E2))
            end
            o += 2 + nb
        else
            # Its variance is the prior's: one in `b`.
            gb = (gb[1], gb[2], gb[3] + p)
            cp = 2 + o + 1
            _mix_put!(J, cp, _mix_final(_mix_g(p, Mk, vm, J[1, cp], zero(T), zero(T)),
                Mm, E2))
            dh = J[1, ch + 1]
            if _primal(dh) != 0
                F = _mix_final(_mix_g(p, Mk, vm, dh, zero(T), zero(T)), Mm, E2)
                J[1, 6] += F[1]
                J[2, 6] += F[2]
                J[3, 6] += F[3]
            end
            o += 1
        end
    end
    # A proportion moves every weight at or after its own: its component's by
    # `1 / s`, the later ones' and the base's by `-1 / (1 - s)`.
    A, Mk, Vk = _mix_col(J, c0)
    p = _primal(A) > -Inf ? exp(A - ref) / S0 : zero(T)
    later = (p, p * Mk, p * (Vk + Mk * Mk))
    @inbounds for k in K:-1:1
        A, Mk, Vk = _mix_col(J, 2 + l.t0 + 4 * (k - 1))
        p = _primal(A) > -Inf ? exp(A - ref) / S0 : zero(T)
        own = (p, p * Mk, p * (Vk + Mk * Mk))
        sk = x[nb + k]
        skp = Float64(_primal(sk))
        if skp == 0 || skp == 1
            # A proportion a run over drawn values holds (`_mixture_extras!`).
            _mix_put!(J, 2 + nb + k, (zero(T), zero(T), zero(T)))
        else
            up, down = inv(sk), inv(1 - sk)
            _mix_put!(J, 2 + nb + k, _mix_final((up * own[1] - down * later[1],
                up * own[2] - down * later[2], up * own[3] - down * later[3]), Mm, E2))
        end
        later = (later[1] + own[1], later[2] + own[2], later[3] + own[3])
    end
    _mix_put!(J, 1, _mix_final(ga, Mm, E2))
    _mix_put!(J, 2, _mix_final(gb, Mm, E2))
    @inbounds for c in (2 + l.t0):(2 + n), r in 1:3
        J[r, c] = zero(T)
    end
    return (ref + log(S0), Mm, E2 - Mm * Mm, true)
end

# ---------------------------------------------------------- reverse passes

"""
    _mixture_extras_cotangent!(θ̄ca, row, asymrow, τ, kind, cot)

A mixed row's extras cotangents onto the cells they came from
(`_extras_cotangent!`, which sends a mixed kind here). A component's copy of
an extra it does not replace is the base's, so its cotangent joins the
base's before the base's own rule runs; a replaced one's, a proportion's, a
shift's and a fixed component's parameter's go to their MIXTURE cells. The
dispersion, which for a row without components rides `b`, is an extra here
and goes to MANIFESTVAR.
"""
function _mixture_extras_cotangent!(θ̄ca, row::Int, asymrow::Int, τ, kind::Int,
    cot::F) where {F}
    base = kind - CTSEM_OBS_MIXED
    l = _mix_layout(τ)
    nb, K = l.nb, l.K
    θ̄M = θ̄ca.MIXTURE
    @inbounds for k in 1:K
        # 0 for a proportion a run over drawn values held.
        pc = _mix_propcol(τ, l, k)
        pc > 0 && (θ̄M[row, pc] += cot(nb + k))
    end
    o = nb + K
    @inbounds for k in 1:K
        c = _mix_cellcol(τ, l, k)
        c > 0 && (θ̄M[row, c] += cot(o + 1))
        o += _mix_body(τ, l, k) == _MIX_CELLS ? 2 + nb : 1
    end
    @inbounds for q in 0:(l.R - 1)
        k = Int(_primal(τ[l.r0 + 3 * q]))
        pos = Int(_primal(τ[l.r0 + 3 * q + 1]))
        col = Int(_primal(τ[l.r0 + 3 * q + 2]))
        θ̄M[row, col] += cot(_mix_copy_start(τ, l, k) + pos)
    end
    nb == 0 && return nothing
    folded = p -> _mix_folded(τ, l, cot, p)
    if _mix_dispersed(base, nb)
        @inbounds θ̄ca.MANIFESTVAR[row, row] += folded(1)
    end
    base == CTSEM_OBS_COUNT && return nothing
    _extras_cotangent!(θ̄ca, row, asymrow, view(τ, 1:nb), base, folded)
    return nothing
end

"""Where component `k`'s copy of the base's extras starts, less one: its
entry `p` is at this plus `p`."""
@inline function _mix_copy_start(x, l::_MixLayout, k::Int)
    o = l.nb + l.K
    for j in 1:(k - 1)
        o += _mix_body(x, l, j) == _MIX_CELLS ? 2 + l.nb : 1
    end
    return o + 2
end

"""Whether component `k` replaces the base's extra `p`."""
@inline function _mix_replaced(x, l::_MixLayout, k::Int, p::Int)
    @inbounds for q in 0:(l.R - 1)
        Int(_primal(x[l.r0 + 3 * q])) == k && Int(_primal(x[l.r0 + 3 * q + 1])) == p &&
            return true
    end
    return false
end

"""The cotangent of the base's extra `p` with those of the copies that do not
replace it."""
@inline function _mix_folded(x, l::_MixLayout, cot::F, p::Int) where {F}
    acc = cot(p)
    o = l.nb + l.K
    for k in 1:l.K
        if _mix_body(x, l, k) == _MIX_CELLS
            _mix_replaced(x, l, k, p) || (acc += cot(o + 2 + p))
            o += 2 + l.nb
        else
            o += 1
        end
    end
    return acc
end

# ----------------------------------------------------------------- generation

"""A draw from a fixed component (`_mix_fixed`): a point's value, a category
or a value between a censored row's limits at random, recorded as the row
records (`_censored_record` on the linear scale), or either response at a
time uniform up to `par`."""
function _mix_fixed_draw(rng, x, l::_MixLayout, base::Int, body::Int, value::Float64,
    par::Float64)
    body == _MIX_POINT && return value
    u = rand(rng)
    if base == CTSEM_OBS_WIENER
        return (rand(rng) < 0.5 ? 1.0 : -1.0) * par * u
    elseif base == CTSEM_OBS_CENSORED
        lower = Float64(_primal(@inbounds x[1]))
        upper = Float64(_primal(@inbounds x[2]))
        half = l.nb >= 5 ? Float64(_primal(@inbounds x[4])) : 0.0
        return Float64(_censored_record(lower + u * (upper - lower), lower, upper, half, 1.0))
    elseif base == CTSEM_OBS_BINARY
        return u < 0.5 ? 1.0 : 0.0
    end
    return Float64(min(floor(Int, u * value) + 1, Int(value)))
end

"""
    _generate_mixture!(gen, ws, pars, λ, μ, row, obs_col, n, x, kind)

One observation of a manifest with mixture components (`_generate_binary!`,
which sends a mixed kind here): its component at the weights, from `gen.rng`,
then the value as the kind draws it at that component's intercept and extras,
or from the fixed density.
"""
function _generate_mixture!(gen, ws, pars, λ, μ, row::Int, obs_col::Int, n::Int, x,
    kind::Int)
    T = eltype(ws.state)
    base = kind - CTSEM_OBS_MIXED
    l = _mix_layout(x)
    nb, K = l.nb, l.K
    u = rand(gen.rng)
    o = nb + K
    left = 1.0
    acc = 0.0
    @inbounds for k in 1:K
        w = left * Float64(_primal(x[nb + k]))
        left -= w
        body = _mix_body(x, l, k)
        if u < acc + w
            body == _MIX_CELLS && return _generate_binary!(gen, ws, pars, λ, μ + x[o + 1],
                row, obs_col, n, view(x, (o + 3):(o + 2 + nb)), base)
            y = T(_mix_fixed_draw(gen.rng, x, l, base, body, _mix_value(x, l, k),
                Float64(_primal(x[o + 1]))))
            gen.out[row, gen.offset + obs_col] = y
            return y
        end
        acc += w
        o += body == _MIX_CELLS ? 2 + nb : 1
    end
    return _generate_binary!(gen, ws, pars, λ, μ, row, obs_col, n, view(x, 1:nb), base)
end

# -------------------------------------------------- reports and the state path

"""A fixed component's mean and variance on the scale a row of its kind is
reported on (`_response_moments`): a choice and response time as its choice."""
function _mix_fixed_moments(x, l::_MixLayout, base::Int, body::Int, value::Float64)
    body == _MIX_POINT && return (value, 0.0)
    if base == CTSEM_OBS_CENSORED
        lower = Float64(_primal(@inbounds x[1]))
        upper = Float64(_primal(@inbounds x[2]))
        return ((lower + upper) / 2, (upper - lower)^2 / 12)
    elseif base == CTSEM_OBS_ORDINAL
        return ((value + 1) / 2, (value * value - 1) / 12)
    end
    return (0.5, 0.25)
end

"""
    _mixture_response_moments(ηbar, s2, kind, x)

Marginal mean and variance of an observation of a manifest with mixture
components whose linear predictor is `N(ηbar, s2)` (`_response_moments`, which
sends a mixed kind here): the components' at their weights.
"""
function _mixture_response_moments(ηbar::T, s2::T, kind::Int, x) where {T}
    base = kind - CTSEM_OBS_MIXED
    l = _mix_layout(x)
    nb, K = l.nb, l.K
    left = one(T)
    m1 = zero(T)
    m2 = zero(T)
    o = nb + K
    @inbounds for k in 1:K
        w = left * x[nb + k]
        left -= w
        body = _mix_body(x, l, k)
        if body == _MIX_CELLS
            mu, var = _response_moments(promote(ηbar + x[o + 1], s2)..., base,
                view(x, (o + 3):(o + 2 + nb)))
            m1 += w * mu
            m2 += w * (var + mu * mu)
            o += 2 + nb
        else
            fm, fv = _mix_fixed_moments(x, l, base, body, _mix_value(x, l, k))
            m1 += w * fm
            m2 += w * (fv + fm * fm)
            o += 1
        end
    end
    mu, var = _response_moments(ηbar, s2, base, view(x, 1:nb))
    m1 += left * mu
    m2 += left * (var + mu * mu)
    return (m1, max(m2 - m1 * m1, zero(m1)))
end

"""A fixed component's `(F(y-), F(y))` (`_ctsem_item_cdf`)."""
function _mix_fixed_cdf(y::Real, x, l::_MixLayout, base::Int, body::Int, value::Float64)
    yf = Float64(y)
    body == _MIX_POINT && return (value < yf ? 1.0 : 0.0, value <= yf ? 1.0 : 0.0)
    if base == CTSEM_OBS_CENSORED
        lower = Float64(_primal(@inbounds x[1]))
        upper = Float64(_primal(@inbounds x[2]))
        h = l.nb >= 5 ? Float64(_primal(@inbounds x[4])) : 0.0
        span = upper - lower
        h > 0 && return ((clamp(yf - h, lower, upper) - lower) / span,
            (clamp(yf + h, lower, upper) - lower) / span)
        u = (clamp(yf, lower, upper) - lower) / span
        return (u, u)
    elseif base == CTSEM_OBS_ORDINAL
        return ((yf - 1) / value, yf / value)
    end
    return yf > 0.5 ? (0.5, 1.0) : (0.0, 0.5)
end

"""
    _mixture_item_cdf(ηbar, s2, y, x, kind, nodes, weights)

`(F(y-), F(y))` for an observation of a manifest with mixture components
(`_ctsem_item_cdf`, which sends a mixed kind here): the components' at their
weights, each at its own intercept, extras and dispersion, which for a mixed
row `s2` does not hold.
"""
function _mixture_item_cdf(ηbar::T, s2::T, y::Real, x, kind::Int, nodes, weights) where {T}
    base = kind - CTSEM_OBS_MIXED
    l = _mix_layout(x)
    nb, K = l.nb, l.K
    disp = _mix_dispersed(base, nb)
    left = 1.0
    lo = zero(T)
    hi = zero(T)
    o = nb + K
    @inbounds for k in 1:K
        w = left * Float64(_primal(x[nb + k]))
        left -= w
        body = _mix_body(x, l, k)
        if body == _MIX_CELLS
            ex = view(x, (o + 3):(o + 2 + nb))
            sig = disp ? T(_primal(ex[1])) : zero(T)
            a, b = _ctsem_item_cdf(ηbar + T(_primal(x[o + 1])), s2 + sig * sig, y, ex,
                base, nodes, weights)
            lo += w * a
            hi += w * b
            o += 2 + nb
        else
            fa, fb = _mix_fixed_cdf(y, x, l, base, body, _mix_value(x, l, k))
            lo += w * fa
            hi += w * fb
            o += 1
        end
    end
    sig = disp ? T(_primal(@inbounds x[1])) : zero(T)
    a, b = _ctsem_item_cdf(ηbar, s2 + sig * sig, y, view(x, 1:nb), base, nodes, weights)
    return (lo + left * a, hi + left * b)
end

"""
    _mixture_wiener_cdf(ebar, s2, y, x, kind)

`_wiener_item_cdf` for a choice and response time with mixture components:
`(lower, upper, J)` from the components' probability of the lower boundary and
of reaching the response's boundary within its time, at their weights. A
uniform component gives either response at a time uniform up to its longest.
"""
function _mixture_wiener_cdf(ebar::Float64, s2::Float64, y::Real, x, kind::Int)
    l = _mix_layout(x)
    nb, K = l.nb, l.K
    up = y > 0
    left = 1.0
    pl = 0.0
    J = 0.0
    o = nb + K
    @inbounds for k in 1:K
        w = left * Float64(_primal(x[nb + k]))
        left -= w
        if _mix_body(x, l, k) == _MIX_CELLS
            ex = view(x, (o + 3):(o + 2 + nb))
            sv = Float64(_primal(ex[1]))
            a, b, Jk = _wiener_item_cdf(ebar + Float64(_primal(x[o + 1])), s2 + sv * sv,
                y, ex)
            pl += w * (up ? a : b)
            J += w * Jk
            o += 2 + nb
        else
            par = Float64(_primal(x[o + 1]))
            pl += w * 0.5
            J += w * 0.5 * (par > 0 ? clamp(abs(Float64(y)) / par, 0.0, 1.0) : 0.0)
            o += 1
        end
    end
    sv = Float64(_primal(@inbounds x[1]))
    a, b, Jk = _wiener_item_cdf(ebar, s2 + sv * sv, y, view(x, 1:nb))
    pl += left * (up ? a : b)
    J += left * Jk
    return up ? (pl, 1.0, J) : (0.0, pl, J)
end

"""
    _mixture_draw_categorical(gen, eta, row, col, x, kind)

One observation of a manifest with mixture components given the state
(`_ctsem_draw_categorical`, which sends a mixed kind here): its component at
the weights, from `gen.rng`, then that component's draw.
"""
function _mixture_draw_categorical(gen, eta::T, row::Int, col::Int, x, kind::Int) where {T}
    base = kind - CTSEM_OBS_MIXED
    l = _mix_layout(x)
    nb, K = l.nb, l.K
    u = rand(gen.rng)
    o = nb + K
    left = 1.0
    acc = 0.0
    @inbounds for k in 1:K
        w = left * Float64(_primal(x[nb + k]))
        left -= w
        body = _mix_body(x, l, k)
        if u < acc + w
            body == _MIX_CELLS && return _ctsem_draw_categorical(gen, eta + x[o + 1], row,
                col, view(x, (o + 3):(o + 2 + nb)), base)
            return T(_mix_fixed_draw(gen.rng, x, l, base, body, _mix_value(x, l, k),
                Float64(_primal(x[o + 1]))))
        end
        acc += w
        o += body == _MIX_CELLS ? 2 + nb : 1
    end
    return _ctsem_draw_categorical(gen, eta, row, col, view(x, 1:nb), base)
end
