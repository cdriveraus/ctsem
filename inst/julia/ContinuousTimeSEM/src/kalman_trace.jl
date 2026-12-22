using LinearAlgebra, Random

################################################################################
# Per-row Kalman output
################################################################################
#
# What `ctKalman()`/`ctPredict()` need: prior, filtered and smoothed states and
# observations for every row, and -- for a model with random effects -- each
# subject's own parameters.
#
# All of it is a byproduct of the pass the likelihood already makes, so this
# rides on that pass rather than adding a second one. The mechanism is the
# `trace` argument the filter already carries for the adjoint: a trace is
# whatever implements the `_record_*!` hooks, the adjoint tape implements the
# ones it needs, and `CTSEMKalmanTrace` implements the ones it needs. Dispatch
# rather than branching means the primal and adjoint paths compile to exactly
# the code they did before this file existed -- a `nothing` trace, and now a
# tape, resolve every hook to a no-op inlined away.
#
# Three hooks are new (`_record_row_prior!`, `_record_row_update!`,
# `_record_transition!`), because the adjoint has no use for the quantities they
# capture and so never needed a call site there. They sit in the filter loop
# rather than inside `_ekf_update_observed!` so that they see the row index and
# fire even on a fully missing row, which the update returns early from.
#
# Manifest quantities are recorded over *all* manifest variables, observed or
# not, as Stan does. Three other things Stan does approximately are done exactly
# here; none touches the likelihood or the gradient, because all three affect
# only what is reported:
#
#   * the measurement model is re-evaluated at the *updated* state before the
#     filtered observation estimate is recorded. Stan applies LAMBDA and
#     MANIFESTMEANS as the prior state left them, and its own comment on that
#     block says it "could be improved by recomputing all state dependent pars,
#     error covariances etc. at each step". This matters in ordinary models, not
#     exotic ones: ctsem represents an individually varying parameter as an
#     augmented latent state and MANIFESTMEANS is individually varying by
#     default, so the measurement intercept *is* a state whose pre-update value
#     Stan reports;
#   * with bounded substeps the interval transition is the product of the
#     substep transitions -- the derivative of what the filter actually
#     computed -- rather than the whole-interval exponential recomputed from the
#     last substep;
#   * a TD impulse maps the covariance through Jtd and so belongs in the
#     interval transition the smoother uses. Stan saves only the exponential.

export CTSEMKalmanTrace, ctsem_kalman, ctsem_kalman_subject_matrices

const _CTSEM_KALMAN_PRIOR = 1
const _CTSEM_KALMAN_UPD = 2
const _CTSEM_KALMAN_SMOOTH = 3

"""
A mixture row's non-Gaussian item before the response map, one entry a
component (`CTSEMMixtureReport`): the components' weights, summing to one, and
each one's linear predictor, its variance and its extras. The sequential
predictive maps each with the effects' uncertainty added and mixes them
(`_laplace_sequential_response!`).
"""
struct CTSEMMixtureLinear{T}
    w::Vector{Float64}
    lin::Vector{T}
    var::Vector{T}
    extras::Vector{Vector{Float64}}
end

"""
    CTSEMKalmanTrace(nlatent, nmanifest, nrows, nsubjects, nall)

Sink for per-row Kalman output, indexed by *global* data row so that one
allocation covers the whole dataset and each subject writes its own slice.

The leading dimension of `eta`, `etacov`, `y` and `ycov` is 1 = prior, 2 =
updated, 3 = smoothed, matching Stan's `etaa`/`ycova` layout so the R side needs
no second unpacking path.
"""
mutable struct CTSEMKalmanTrace{T}
    nlatent::Int
    nmanifest::Int
    nrows::Int
    eta::Array{T,3}
    etacov::Array{T,4}
    y::Array{T,3}
    ycov::Array{T,4}
    # The updated row's linear predictor, before the response map below replaced
    # it in `y`. The smoother corrects a *linear* predictor and then maps, so it
    # needs the pre-map value back; nothing else does, which is why only the
    # updated pass is kept.
    ylinear::Matrix{T}
    llrow::Vector{T}
    transition::Vector{Matrix{T}}
    Jy::Vector{Matrix{T}}
    subject::Vector{Int}
    subject_params::Vector{Vector{T}}
    subject_t0::Vector{Vector{T}}
    # A stationary start's cells as the filter's start wrote them
    # (`_record_stationary!`), which its covariance is built from: a DIFFUSION
    # cell that reads a state at the start mean, not at the smoothed state the
    # subject's other matrices are evaluated at. Empty without one.
    subject_start::Vector{Vector{T}}
    # Scratch for re-evaluating the measurement model at the updated state
    # without leaking anything back into the filter.
    param_snapshot::Vector{T}
    theta_snapshot::Matrix{T}
    # Set by the driver before each subject's forward pass.
    offset::Int
    current_subject::Int
    # Each non-Gaussian observation's predictive distribution function just
    # below and at what was observed, in the order the filter applied them
    # (item_pit.jl); NaN elsewhere. Filled only when `pitwanted`.
    pitwanted::Bool
    pitlower::Matrix{Float64}
    pitupper::Matrix{Float64}
    # A choice-RT item's probability of the boundary it reached within the
    # observed decision time (`_wiener_item_cdf`); NaN elsewhere.
    pittime::Matrix{Float64}
    # Each non-Gaussian observation's linear predictor, its variance and its
    # extras (`thresholds`), before the response map, for every pass: the
    # sequential predictive adds the effects' uncertainty to that variance and
    # maps again (`_laplace_sequential_record!`). Filled only when
    # `linearwanted` (`_kalman_want_linear!`).
    linearwanted::Bool
    ylin::Array{T,3}
    ylinvar::Array{T,3}
    yextras::Array{Vector{Float64},3}
    ykind::Vector{Int}
    # Each non-Gaussian observation's log predictive probability, which a
    # mixture row's bounds are weighted by (`CTSEMMixtureReport`); sized with
    # the bounds.
    pitlogz::Matrix{Float64}
    # A mixture row's items before the response map, by (row, item), for the
    # prior pass when `linearwanted` (`CTSEMMixtureLinear`).
    mixlinear::Dict{Tuple{Int,Int},CTSEMMixtureLinear{T}}
end

function CTSEMKalmanTrace(::Type{T}, nlatent::Int, nmanifest::Int, nrows::Int,
    nsubjects::Int, nall::Int) where {T}
    return CTSEMKalmanTrace{T}(nlatent, nmanifest, nrows,
        zeros(T, 3, nrows, nlatent), zeros(T, 3, nrows, nlatent, nlatent),
        zeros(T, 3, nrows, nmanifest), zeros(T, 3, nrows, nmanifest, nmanifest),
        zeros(T, nrows, nmanifest),
        zeros(T, nrows), [Matrix{T}(I, nlatent, nlatent) for _ in 1:nrows],
        [zeros(T, nmanifest, nlatent) for _ in 1:nrows], zeros(Int, nrows),
        [zeros(T, nall) for _ in 1:nsubjects], [zeros(T, nlatent) for _ in 1:nsubjects],
        [T[] for _ in 1:nsubjects],
        zeros(T, nall), zeros(T, nmanifest, nmanifest), 0, 0,
        false, fill(NaN, nrows, nmanifest), fill(NaN, nrows, nmanifest),
        fill(NaN, nrows, nmanifest),
        false, zeros(T, 0, 0, 0), zeros(T, 0, 0, 0),
        Array{Vector{Float64},3}(undef, 0, 0, 0), zeros(Int, nmanifest), zeros(0, 0),
        Dict{Tuple{Int,Int},CTSEMMixtureLinear{T}}())
end

"""Have `trace` keep each non-Gaussian observation's linear predictor, its
variance and its extras before the response map (`_kalman_store_response!`)."""
function _kalman_want_linear!(trace::CTSEMKalmanTrace{T}) where {T}
    trace.linearwanted = true
    dims = (3, trace.nrows, trace.nmanifest)
    trace.ylin = fill(T(NaN), dims)
    trace.ylinvar = fill(T(NaN), dims)
    trace.yextras = [Float64[] for _ in 1:3, _ in 1:trace.nrows, _ in 1:trace.nmanifest]
    return trace
end

# No-ops for the trace types that do not want these, so the primal and adjoint
# paths are untouched by their presence.
@inline _record_row_prior!(::Nothing, args...) = nothing
@inline _record_row_update!(::Nothing, args...) = nothing
@inline _record_transition!(::Nothing, args...) = nothing
@inline _record_td_transition!(::Nothing, args...) = nothing
@inline _record_row_prior!(::CTSEMAdjointTape, args...) = nothing
@inline _record_row_update!(::CTSEMAdjointTape, args...) = nothing
@inline _record_transition!(::CTSEMAdjointTape, args...) = nothing
@inline _record_td_transition!(::CTSEMAdjointTape, args...) = nothing

# ... and no-ops for every adjoint hook, so the same filter runs with a Kalman
# trace in place of a tape.
@inline _record_subject_values!(::CTSEMKalmanTrace, args...) = nothing
@inline _record_init!(::CTSEMKalmanTrace, args...) = nothing
@inline _record_theta!(::CTSEMKalmanTrace, args...) = nothing
@inline _record_group!(::CTSEMKalmanTrace, args...) = nothing
@inline _record_td!(::CTSEMKalmanTrace, args...) = nothing
@inline _record_update!(::CTSEMKalmanTrace, args...) = nothing
@inline _begin_predict!(::CTSEMKalmanTrace, args...) = nothing
@inline _record_predict!(::CTSEMKalmanTrace, args...) = nothing
# A stationary start keeps its cells, once it has its covariance.
function _record_stationary!(trace::CTSEMKalmanTrace, ws, pars, meanonly::Bool=false)
    (meanonly || !(1 <= trace.current_subject <= length(trace.subject_start))) &&
        return nothing
    kept = trace.subject_start[trace.current_subject]
    resize!(kept, length(getdata(pars)))
    copyto!(kept, getdata(pars))
    return nothing
end
@inline _record_stationary_elements!(trace::CTSEMKalmanTrace, ws, pars,
    meanonly::Bool=false) = _record_stationary!(trace, ws, pars, meanonly)

################################################################################
# Response-scale reporting for non-Gaussian manifest variables
################################################################################
#
# Everything built on `ctKalman()` -- `ctPredict()`, the plots, the residuals --
# holds a reported observation estimate against the observation itself. For a
# Gaussian indicator the linear predictor is that estimate. For the others it is
# not, and reporting it unchanged was reporting the wrong quantity in the wrong
# units: on a binary model with data in [0,1] the prior estimate ranged over
# [0.291, 4.172] -- a probability of 4.17 -- and on a count model with counts in
# [0, 27] averaging 5.12 it ranged over [0.850, 1.346], which is the log rate
# plotted as if it were a rate.
#
# What is reported is the *marginal* moment, with the state uncertainty in that
# manifest's own direction integrated out: `E[g(η)]`, not `g(E[η])`. That is the
# distribution an observation is a draw from, so it is the one a residual is
# taken against; the two differ by a factor of `exp(s²/2)` for a count, and by
# the usual attenuation towards one half for a binary. Stan reports the plug-in
# `inv_logit(ηbar)` for a binary indicator and has no count or ordinal path at
# all, so this is not a parity difference that can be split.

"""
Whether manifest variable `i` is reported on a response scale rather than as
its linear predictor.

Named kinds only, and never `> 0`: `manifesttype` is an open enumeration that
grows as measurement kinds are added, and a kind this file has no map for has to
fall through to the linear predictor rather than be mapped by whichever branch
happens to catch it.
"""
@inline function _is_response_scale(types, i::Int)
    i <= length(types) || return false
    kind = types[i]
    return kind == CTSEM_OBS_BINARY || kind == CTSEM_OBS_ORDINAL ||
        kind == CTSEM_OBS_COUNT || kind == CTSEM_OBS_CENSORED ||
        kind == CTSEM_OBS_WIENER
end

"""
    _response_moments(ηbar, s2, kind, thresholds)

Marginal mean and variance of one non-Gaussian observation whose linear
predictor is `N(ηbar, s2)`. `kind` is one of the kinds `_is_response_scale`
admits.
"""
@inline function _response_moments(ηbar::T, s2::T, kind::Int, thresholds) where {T}
    # With mixture components, theirs at their weights (component_mixture.jl).
    kind >= CTSEM_OBS_MIXED &&
        return _mixture_response_moments(ηbar, s2, kind, thresholds)
    s2 = max(s2, zero(T))
    # A Wiener item is reported as its choice: the probability of the upper
    # boundary.
    kind == CTSEM_OBS_WIENER && return _wiener_choice_moments(ηbar, s2, thresholds)
    if kind == CTSEM_OBS_COUNT
        # The dispersion is part of the log rate's spread, so it belongs here
        # exactly as it does in the filter's update: what is reported has to be
        # the moments of the distribution the likelihood actually integrated.
        σc = _count_dispersion(thresholds, T)
        s2 += σc * σc
        # A Poisson with a Gaussian log rate: the rate is log-normal, so both
        # moments are closed forms and no quadrature is needed. The variance is
        # the Poisson's own plus the rate's, `μ + μ²(e^{s²} - 1)`.
        #
        # Both exponents take `_CTSEM_COUNT_MAX_LOG_RATE`, the ceiling the
        # likelihood already imposes on the rate. At that ceiling of 200 the
        # mean is 7.2e86 and the variance 3.7e260, so the worst a trial point
        # out here can report is a huge number rather than an `Inf` that would
        # spread into every summary computed from this array.
        cap = T(_CTSEM_COUNT_MAX_LOG_RATE[])
        mean = exp(min(ηbar + s2 / 2, cap))
        return (mean, mean + mean * mean * expm1(min(s2, cap)))
    end
    if kind == CTSEM_OBS_CENSORED
        # What is predicted is the observation, so the measurement error is part
        # of the spread before the instrument truncates it -- unlike the other
        # kinds, which have no error term of their own.
        #
        # The doubly censored mean and variance are closed forms, so no
        # quadrature is needed here either. Reporting `ηbar` instead, as the
        # linear-predictor fallback would, is wrong exactly when the censoring
        # is doing something: it is the mean of the *latent* observation rather
        # than of the one that can be recorded.
        lower, upper, sd = _censor_limits(thresholds, T)
        half, power = _censor_response(thresholds, T)
        v = s2 + sd * sd
        spread = sqrt(max(v, zero(T)))
        # With a transform the recorded value is `G^{-1}` of the latent
        # response, clipped, and has no closed-form moments; the rule
        # integrates it. Rounding is left out of the reported moments, which
        # are of the continuous response the recorded one rounds.
        if !_is_linear_power(power)
            origin = _response_origin(lower)
            nodes, weights = _gauss_hermite(41)
            m1 = zero(T)
            m2 = zero(T)
            @inbounds for k in eachindex(nodes)
                z = ηbar + sqrt(T(2)) * spread * T(nodes[k])
                r = min(max(_response_inverse(z, origin, power), lower), upper)
                w = T(weights[k]) / sqrt(T(pi))
                m1 += w * r
                m2 += w * r * r
            end
            return (m1, max(m2 - m1 * m1, zero(T)))
        end
        # No spread at all: the prediction is the latent value as the
        # instrument would record it, and it carries no variance.
        spread > zero(T) || return (min(max(ηbar, lower), upper), zero(T))
        haslo = isfinite(lower)
        hashi = isfinite(upper)
        # An infinite limit contributes nothing, and has to be branched around
        # rather than computed: `Inf * 0` is NaN, and both `lower * Φa` and
        # `a * φa` are of that form when the limit is not there.
        a = haslo ? (lower - ηbar) / spread : zero(T)
        b = hashi ? (upper - ηbar) / spread : zero(T)
        Φa = haslo ? exp(_norm_logcdf(a)) : zero(T)
        Φb = hashi ? exp(_norm_logcdf(b)) : one(T)
        φa = haslo ? exp(_norm_logpdf(a)) : zero(T)
        φb = hashi ? exp(_norm_logpdf(b)) : zero(T)
        middle = Φb - Φa
        mean = (haslo ? lower * Φa : zero(T)) +
            (hashi ? upper * (one(T) - Φb) : zero(T)) +
            ηbar * middle + spread * (φa - φb)
        second = (haslo ? lower * lower * Φa : zero(T)) +
            (hashi ? upper * upper * (one(T) - Φb) : zero(T)) +
            ηbar * ηbar * middle + 2 * ηbar * spread * (φa - φb) +
            v * (middle + (haslo ? a * φa : zero(T)) -
                 (hashi ? b * φb : zero(T)))
        return (mean, max(second - mean * mean, zero(T)))
    end
    nodes, weights = _binary_rule()
    s = sqrt(s2)
    if kind == CTSEM_OBS_BINARY || isempty(thresholds)
        # `exp(logZ)` is the marginal `P(y = 1)` -- the same integral the filter
        # takes as this row's likelihood -- so the reported probability and the
        # likelihood cannot disagree. Empty thresholds mean binary here as they
        # do everywhere else in the engine.
        logZ, _, _ = _binary_moments(ηbar, s, 1, nodes, weights, (),
            CTSEM_OBS_BINARY)
        p = isfinite(logZ) ? exp(logZ) : inv(one(T) + exp(-ηbar))
        p = min(max(p, zero(T)), one(T))
        return (p, p * (one(T) - p))
    end
    # Ordinal: the expected category index, which is the scale the observed
    # category is on and so the scale a residual against it is in.
    K = length(thresholds) + 1
    total = zero(T)
    m1 = zero(T)
    m2 = zero(T)
    @inbounds for k in 1:K
        logZ, _, _ = _binary_moments(ηbar, s, k, nodes, weights, thresholds,
            CTSEM_OBS_ORDINAL)
        p = isfinite(logZ) ? exp(logZ) : zero(T)
        total += p
        m1 += k * p
        m2 += (k * k) * p
    end
    # The exact category integrals sum to one; the quadrature's sum to one only
    # to the accuracy tabulated at `_CTSEM_BINARY_NODES`. Dividing through costs
    # one division and makes the mean lie in `[1, K]` and the variance stay
    # non-negative by construction rather than by luck.
    if total > zero(T)
        mean = m1 / total
        return (mean, max(m2 / total - mean * mean, zero(T)))
    end
    # Every category underflowed, which takes a predictor hundreds of units
    # outside the range the thresholds cover. Which category it falls in is
    # still perfectly well defined, and saying so keeps the value in range where
    # the zero this would otherwise report is not even a category.
    k = 1
    @inbounds for τ in thresholds
        ηbar > τ && (k += 1)
    end
    return (T(k), zero(T))
end

"""
    _category_slots(sp)

The categories `ctsem_kalman(...; linear = true)` reports probabilities for,
slot `c` holding category `c - 1`: `0:K` for `K` the most categories of an
ordinal item, `0:1` with binary items alone, and no slots without either kind.
"""
function _category_slots(sp)
    K = 0
    for i in eachindex(sp.manifesttype)
        kind = _item_kind(sp, i)
        if kind == CTSEM_OBS_BINARY
            K = max(K, 1)
        elseif kind == CTSEM_OBS_ORDINAL
            K = max(K, i <= length(sp.ncategories) ? sp.ncategories[i] : 0)
        end
    end
    return K == 0 ? 0 : K + 1
end

"""
    _category_probabilities!(p, ηbar, s2, kind, thresholds)

Each category's probability for a binary or ordinal observation whose linear
predictor is `N(ηbar, s2)`, into `p`, whose slot `c` is category `c - 1`:
`P(y = 0)` and `P(y = 1)` for a binary item, `P(y = k)` for an ordinal item's
categories `1:K`. They are the integrals the filter's update takes
(`_binary_moments`), normalised as `_response_moments` normalises the ordinal
mean, so the probabilities and the reported mean agree. Other slots are left.
"""
function _category_probabilities!(p::AbstractVector{Float64}, ηbar::Float64,
    s2::Float64, kind::Int, thresholds)
    (isfinite(ηbar) && isfinite(s2)) || return p
    nodes, weights = _binary_rule()
    s = sqrt(max(s2, 0.0))
    if kind == CTSEM_OBS_BINARY || isempty(thresholds)
        logZ, _, _ = _binary_moments(ηbar, s, 1, nodes, weights, (), CTSEM_OBS_BINARY)
        q = isfinite(logZ) ? exp(logZ) : inv(1.0 + exp(-ηbar))
        q = min(max(q, 0.0), 1.0)
        p[1] = 1.0 - q
        p[2] = q
        return p
    end
    K = length(thresholds) + 1
    total = 0.0
    @inbounds for k in 1:K
        logZ, _, _ = _binary_moments(ηbar, s, k, nodes, weights, thresholds,
            CTSEM_OBS_ORDINAL)
        p[k + 1] = isfinite(logZ) ? exp(logZ) : 0.0
        total += p[k + 1]
    end
    if total > 0.0
        @inbounds for k in 1:K
            p[k + 1] /= total
        end
        return p
    end
    # Every category underflowed: all of it in the category the predictor
    # falls in, as `_response_moments` reports it.
    c = 1
    @inbounds for τ in thresholds
        ηbar > τ && (c += 1)
    end
    @inbounds for k in 1:K
        p[k + 1] = k == c ? 1.0 : 0.0
    end
    return p
end

"""
    _category_record!(yprob, k, row, item, ηbar, s2, kind, thresholds)

Row `row`'s category probabilities for `item` in pass `k` of `yprob`, for a
binary or ordinal item; nothing for any other.
"""
function _category_record!(yprob::Array{Float64,4}, k::Int, row::Int, item::Int,
    ηbar::Float64, s2::Float64, kind::Int, thresholds)
    size(yprob, 4) > 0 || return nothing
    (kind == CTSEM_OBS_BINARY || kind == CTSEM_OBS_ORDINAL) || return nothing
    _category_probabilities!(view(yprob, k, row, item, :), ηbar, s2, kind, thresholds)
    return nothing
end

"""
The linear predictors behind the response-scale values of a traced filter
(`linearwanted`): `ylin` and `ylinvar`, each non-Gaussian item's linear
predictor mean and variance in each pass, and `yprob`, each binary and ordinal
item's category probabilities (`_category_slots`), left out without such an
item: the bridge does not carry an empty array. NaN elsewhere.
"""
function _kalman_linear_result(trace::CTSEMKalmanTrace, sp)
    nrows = trace.nrows
    m = trace.nmanifest
    lin = (ylin=Array{Float64}(trace.ylin), ylinvar=Array{Float64}(trace.ylinvar))
    slots = _category_slots(sp)
    slots == 0 && return lin
    yprob = fill(NaN, 3, nrows, m, slots)
    @inbounds for k in 1:3, r in 1:nrows, a in 1:m
        ηbar = Float64(trace.ylin[k, r, a])
        isnan(ηbar) && continue
        _category_record!(yprob, k, r, a, ηbar, Float64(trace.ylinvar[k, r, a]),
            trace.ykind[a], trace.yextras[k, r, a])
    end
    return merge(lin, (yprob=yprob,))
end

"""
    _kalman_store_response!(trace, kind, row, ws, pars, statecov)

Replace the linear predictor and its Gaussian variance with response-scale
moments, for every manifest row that is not Gaussian.
"""
function _kalman_store_response!(trace::CTSEMKalmanTrace, kind::Int, row::Int,
    ws, pars, statecov)
    # Compiled only for a model with a non-Gaussian indicator; see
    # `_ekf_categorical_call`.
    _ekf_has_categorical(ws) || return nothing
    _ekf_categorical_call(ws, _kalman_store_response_rows!, trace, kind, row, ws,
        pars, statecov)
    return nothing
end

function _kalman_store_response_rows!(trace::CTSEMKalmanTrace, kind::Int, row::Int,
    ws, pars, statecov)
    types = ws.sp.manifesttype
    n = trace.nlatent
    m = trace.nmanifest
    @inbounds for i in 1:m
        _is_response_scale(types, i) || continue
        # The predictor the Gaussian pass just wrote, and its variance in the
        # direction the categorical update integrates against, the
        # measurement's Jacobian `Jy` (`_ekf_categorical_offset`).
        ηbar = trace.y[kind, row, i]
        s2 = zero(eltype(statecov))
        for a in 1:n
            inner = zero(eltype(statecov))
            for b in 1:n
                inner += statecov[a, b] * pars.Jy[i, b]
            end
            s2 += pars.Jy[i, a] * inner
        end
        τ = _ordinal_thresholds!(ws, pars, i)
        if trace.linearwanted
            trace.ylin[kind, row, i] = ηbar
            trace.ylinvar[kind, row, i] = s2
            trace.yextras[kind, row, i] = Float64[_primal(v) for v in τ]
            trace.ykind[i] = _item_kind(ws.sp, i)
        end
        value, variance = _response_moments(promote(ηbar, s2)..., _item_kind(ws.sp, i),
            τ)
        trace.y[kind, row, i] = value
        trace.ycov[kind, row, i, i] = variance
        kind == _CTSEM_KALMAN_UPD && (trace.ylinear[row, i] = ηbar)
        # The cross-covariances against every other row go to zero rather than
        # keeping the value the Gaussian pass computed. `Jy P Jy'` is a
        # covariance between two *linear predictors*; once this row is reported
        # as a probability, a rate or a category index, the pair no longer share
        # a scale for a covariance to be expressed in, and there is no reason
        # for the number that was there to be right. An absent one is better
        # than a wrong one here because this matrix is factorized --
        # `standardisederrors` takes its Cholesky -- so a wrong entry does not
        # stay local.
        for j in 1:m
            j == i && continue
            trace.ycov[kind, row, i, j] = zero(eltype(trace.ycov))
            trace.ycov[kind, row, j, i] = zero(eltype(trace.ycov))
        end
    end
    return nothing
end

"""
The manifest means `LAMBDA state + MANIFESTMEANS` into `yv` and their
covariance `Θ + Jy P Jy'` into `Yv`, `P` the state covariance, a row of `Jy P`
at a time: O(m n^2 + m^2 n), where forming `P Jy[j, :]` again for every pair
was O(m^2 n^2). The Kalman trace (`_kalman_store!`) and the sequential
mixture (laplace_mixture.jl) both read rows this way.
"""
function _ctsem_manifest_moments!(yv, Yv, pars, Θ, state, statecov, n::Int, m::Int)
    LAMBDA = pars.LAMBDA
    MANIFESTMEANS = pars.MANIFESTMEANS
    Jy = pars.Jy
    @inbounds for i in 1:m
        value = MANIFESTMEANS[i, 1]
        for j in 1:n
            value += LAMBDA[i, j] * state[j]
        end
        yv[i] = value
    end
    @inbounds for i in 1:m
        for j in 1:m
            Yv[i, j] = Θ[i, j]
        end
        for b in 1:n
            t = zero(eltype(Θ))
            for a in 1:n
                t += Jy[i, a] * statecov[a, b]
            end
            for j in 1:m
                Yv[i, j] += t * Jy[j, b]
            end
        end
    end
    return nothing
end

"""
    _kalman_store!(trace, kind, row, ws, pars, state, statecov)

Write one (state, covariance) pair and the manifest quantities implied by it.
"""
function _kalman_store!(trace::CTSEMKalmanTrace, kind::Int, row::Int, ws, pars,
    state, statecov)
    n = trace.nlatent
    m = trace.nmanifest
    Θ = ws.bufferΘ.out
    @inbounds for i in 1:n
        trace.eta[kind, row, i] = state[i]
        for j in 1:n
            trace.etacov[kind, row, i, j] = statecov[i, j]
        end
    end
    _ctsem_manifest_moments!(view(trace.y, kind, row, :), view(trace.ycov, kind, row, :, :),
        pars, Θ, state, statecov, n, m)
    _kalman_store_response!(trace, kind, row, ws, pars, statecov)
    return nothing
end

function _record_row_prior!(trace::CTSEMKalmanTrace, ws, pars, row::Int)
    r = trace.offset + row
    isempty(trace.mixlinear) || _mixlinear_clear!(trace, r)
    _kalman_store!(trace, _CTSEM_KALMAN_PRIOR, r, ws, pars, ws.state, ws.P_predict.data)
    trace.subject[r] = trace.current_subject
    return nothing
end

"""
    _record_row_update!(trace, ws, pars, sp, context, row, row_ll)

Record the filtered estimates, with the measurement model re-evaluated at the
updated state.

`context` already refers to `ws.state`, which the measurement update mutated in
place, so re-running the transform groups against it evaluates them where the
filter now is rather than where it was before the observation arrived. All
three groups are rerun, in filter order (predict, td, update) -- not just
predict and update -- so an update-group cell that reads a td-group cell
(TDPREDEFFECT, Jtd) sees that cell's value at the post-update state too,
rather than the value the forward pass's own td step left behind before the
measurement update ran. Confirmed missing and fixed: J9/F3
(review/J9-duplicate-edge-blocks.md) -- a td-group cell that was
state-dependent and read by an update-group cell used to be reported at the
pre-update state, off by the entire td-group contribution rather than by a
rounding amount.

The parameter vector and the manifest covariance are restored afterwards, so
this cannot reach the likelihood: the filter continues from exactly where it
was.
"""
function _record_row_update!(trace::CTSEMKalmanTrace, ws, pars, sp, context,
    row::Int, row_ll)
    r = trace.offset + row
    all_params = getdata(pars)
    copyto!(trace.param_snapshot, all_params)
    copyto!(trace.theta_snapshot, ws.bufferΘ.out)

    apply_complex_transforms_at_indices!(all_params, ws.predict_param_indices,
        sp.predict_transforms, context)   # PARS the measurement cells may read
    apply_complex_transforms_at_indices!(all_params, ws.td_param_indices,
        sp.td_transforms, context)        # TDPREDEFFECT/Jtd an update-group cell may read
    apply_complex_transforms_at_indices!(all_params, ws.update_param_indices,
        sp.update_transforms, context)
    ContinuousTimeSEM.sdcovsqrt2cov!(ws.bufferΘ, pars.MANIFESTVAR, _ctsem_manifestvar_code(ws.sp), ws.manifest_dim)

    _kalman_store!(trace, _CTSEM_KALMAN_UPD, r, ws, pars, ws.state, ws.P_update.data)
    # Jy about the updated state: that is where the smoother takes its
    # measurement correction.
    @inbounds copyto!(trace.Jy[r], pars.Jy)
    trace.llrow[r] = row_ll === nothing ? NaN : row_ll

    copyto!(all_params, trace.param_snapshot)
    copyto!(ws.bufferΘ.out, trace.theta_snapshot)
    return nothing
end

# A mixture row's report (`CTSEMMixtureReport`): the prior slot's moments and
# state, and the plug-in linear predictor, which the components' stores
# overwrite and the report puts back.
_report_mixture_begin!(trace::CTSEMKalmanTrace{T}, obs_col::Int, J::Int,
    observed) where {T} = _report_mixture_new(trace, T, obs_col, trace.offset + obs_col,
        J, observed, trace.nmanifest)
@inline _drawn_reports(::CTSEMKalmanTrace) = true
_trace_prior_y(trace::CTSEMKalmanTrace, r::Int) = view(trace.y, _CTSEM_KALMAN_PRIOR, r, :)
_trace_prior_ycov(trace::CTSEMKalmanTrace, r::Int) =
    view(trace.ycov, _CTSEM_KALMAN_PRIOR, r, :, :)
_trace_response_scale(trace::CTSEMKalmanTrace, ws, i::Int) =
    _is_response_scale(ws.sp.manifesttype, i)
function _trace_prior_state!(trace::CTSEMKalmanTrace, r::Int, m0, P0, n::Int)
    @inbounds for i in 1:n
        trace.eta[_CTSEM_KALMAN_PRIOR, r, i] = m0[i]
        for j in 1:n
            trace.etacov[_CTSEM_KALMAN_PRIOR, r, i, j] = P0[i, j]
        end
    end
    return nothing
end
function _trace_linear_save(trace::CTSEMKalmanTrace, r::Int)
    trace.linearwanted || return nothing
    k = _CTSEM_KALMAN_PRIOR
    return (copy(view(trace.ylin, k, r, :)), copy(view(trace.ylinvar, k, r, :)),
        trace.yextras[k, r, :])
end
_trace_linear_restore!(::CTSEMKalmanTrace, ::Int, ::Nothing) = nothing
_trace_lin_wanted(trace::CTSEMKalmanTrace) = trace.linearwanted
_trace_lin_wanted(::Any) = false
_trace_prior_lin(trace::CTSEMKalmanTrace, r::Int) =
    (view(trace.ylin, _CTSEM_KALMAN_PRIOR, r, :), view(trace.ylinvar, _CTSEM_KALMAN_PRIOR, r, :),
        view(trace.yextras, _CTSEM_KALMAN_PRIOR, r, :))
function _mixlinear_clear!(trace::CTSEMKalmanTrace, r::Int)
    for i in 1:trace.nmanifest
        delete!(trace.mixlinear, (r, i))
    end
    return nothing
end
_mixlinear_set!(::Any, args...) = nothing
function _mixlinear_set!(trace::CTSEMKalmanTrace{T}, r::Int, i::Int, w, lin, var,
    extras) where {T}
    trace.mixlinear[(r, i)] = CTSEMMixtureLinear{T}(collect(Float64, w), collect(T, lin),
        collect(T, var), collect(Vector{Float64}, extras))
    return nothing
end
function _trace_linear_restore!(trace::CTSEMKalmanTrace, r::Int, saved)
    k = _CTSEM_KALMAN_PRIOR
    trace.ylin[k, r, :] .= saved[1]
    trace.ylinvar[k, r, :] .= saved[2]
    trace.yextras[k, r, :] .= saved[3]
    return nothing
end

# The interval transition, composed as the filter composed it: the substeps
# propagate x <- A_s x + b_s, so the interval Jacobian is A_S ... A_1. For a
# state-independent JAx this equals the whole-interval exponential exactly; for
# a state-dependent one it is the derivative of what was actually computed.
function _record_transition!(trace::CTSEMKalmanTrace, ws, pars, row::Int, substep::Int,
    n_substeps::Int, Δt)
    r = trace.offset + row
    @inbounds if substep == 1
        copyto!(trace.transition[r], ws.discrete_ca.dDRIFT)
    else
        trace.transition[r] = ws.discrete_ca.dDRIFT * trace.transition[r]
    end
    return nothing
end

# A TD impulse sits between the previous row's posterior and this row's prior and
# maps the covariance through Jtd, so it is part of the interval transition.
function _record_td_transition!(trace::CTSEMKalmanTrace, pars, row::Int, ntdpred::Int)
    ntdpred == 0 && return nothing
    r = trace.offset + row
    @inbounds trace.transition[r] = Matrix(pars.Jtd) * trace.transition[r]
    return nothing
end

"""
    _kalman_smooth_response!(trace, ws, row, Jyr, Δ, covsm, ysm, ycovsm)

Redo one smoothed row's non-Gaussian manifest entries on the response scale.

The correction below is linear, and for a non-Gaussian row the quantity it is
being applied to is not: `y_upd` is already a probability, a rate or a category
index, so `y + Jy (x_sm - x_upd)` would add a logit-scale increment to a
probability and leave `[0, 1]` as a matter of routine rather than as an edge
case. `ylinear` kept the pre-map predictor for exactly this. Correcting *that*,
taking its smoothed variance through the same `Jy`, and mapping the pair again
gives a smoothed estimate on the same scale as the filtered one it refines.
"""
function _kalman_smooth_response!(trace::CTSEMKalmanTrace, ws, row::Int, Jyr,
    Δ, covsm, ysm, ycovsm)
    # Compiled only for a model with a non-Gaussian indicator; see
    # `_ekf_categorical_call`.
    _ekf_has_categorical(ws) || return nothing
    _ekf_categorical_call(ws, _kalman_smooth_response_rows!, trace, ws, row, Jyr,
        Δ, covsm, ysm, ycovsm)
    return nothing
end

"""
Without a workspace (the sequential passes, `_laplace_sequential_rows!`) the
smoothed linear predictor of each item the updated row kept one for, its
variance and extras, into the trace's linear slots, for the caller to map
(`_laplace_sequential_response!`); the response-scale `y` is left as the
linear correction wrote it.
"""
function _kalman_smooth_response!(trace::CTSEMKalmanTrace, ::Nothing, row::Int, Jyr,
    Δ, covsm, ysm, ycovsm)
    trace.linearwanted || return nothing
    @inbounds for i in 1:trace.nmanifest
        isnan(_primal(trace.ylin[_CTSEM_KALMAN_UPD, row, i])) && continue
        ηbar, s2 = _kalman_smooth_predictor(trace, row, i, Jyr, Δ, covsm)
        trace.ylin[_CTSEM_KALMAN_SMOOTH, row, i] = ηbar
        trace.ylinvar[_CTSEM_KALMAN_SMOOTH, row, i] = s2
        trace.yextras[_CTSEM_KALMAN_SMOOTH, row, i] = trace.yextras[_CTSEM_KALMAN_UPD, row, i]
    end
    return nothing
end

"""Item `i`'s smoothed linear predictor and its variance: the updated one
corrected by `Jy Δ`, and `Jy P_sm Jy'`."""
function _kalman_smooth_predictor(trace::CTSEMKalmanTrace, row::Int, i::Int, Jyr, Δ,
    covsm)
    n = trace.nlatent
    ηbar = trace.ylinear[row, i]
    s2 = zero(eltype(covsm))
    @inbounds for a in 1:n
        ηbar += Jyr[i, a] * Δ[a]
        inner = zero(eltype(covsm))
        for b in 1:n
            inner += covsm[a, b] * Jyr[i, b]
        end
        s2 += Jyr[i, a] * inner
    end
    return ηbar, s2
end

function _kalman_smooth_response_rows!(trace::CTSEMKalmanTrace, ws, row::Int, Jyr,
    Δ, covsm, ysm, ycovsm)
    types = ws.sp.manifesttype
    pars = ws.pars
    m = trace.nmanifest
    @inbounds for i in 1:m
        _is_response_scale(types, i) || continue
        ηbar, s2 = _kalman_smooth_predictor(trace, row, i, Jyr, Δ, covsm)
        τ = _ordinal_thresholds!(ws, pars, i)
        value, variance = _response_moments(promote(ηbar, s2)..., _item_kind(ws.sp, i),
            τ)
        if trace.linearwanted && !isnan(_primal(trace.ylin[_CTSEM_KALMAN_UPD, row, i]))
            trace.ylin[_CTSEM_KALMAN_SMOOTH, row, i] = ηbar
            trace.ylinvar[_CTSEM_KALMAN_SMOOTH, row, i] = s2
            trace.yextras[_CTSEM_KALMAN_SMOOTH, row, i] =
                trace.yextras[_CTSEM_KALMAN_UPD, row, i]
        end
        ysm[i] = value
        ycovsm[i, i] = variance
        for j in 1:m
            j == i && continue
            ycovsm[i, j] = zero(eltype(ycovsm))
            ycovsm[j, i] = zero(eltype(ycovsm))
        end
    end
    return nothing
end

"""
    _kalman_smooth!(trace, ws, first, nobs)

Backward RTS pass over one subject's rows, already filtered.

Fixed-interval smoothing needs the last row before it can produce the first, so
it cannot ride inside the forward loop; it is a genuinely separate pass and is
written as one rather than disguised as part of the first.

`ws` is here only for the response-scale rows: they need the manifest types and,
for an ordinal variable, the subject's thresholds, which are constant within a
subject and so are the ones the filter finished with. With `ws = nothing` those
rows keep their linear predictor for the caller to map (the sequential passes,
which run this at a seeded dual: `_laplace_sequential_rows!`).
"""
function _kalman_smooth!(trace::CTSEMKalmanTrace{T}, ws, first::Int,
    nobs::Int) where {T}
    n = trace.nlatent
    last = first + nobs - 1
    P = Matrix{T}(undef, n, n)
    for r in last:-1:first
        if r == last
            @inbounds trace.eta[_CTSEM_KALMAN_SMOOTH, r, :] .= trace.eta[_CTSEM_KALMAN_UPD, r, :]
            @inbounds trace.etacov[_CTSEM_KALMAN_SMOOTH, r, :, :] .=
                trace.etacov[_CTSEM_KALMAN_UPD, r, :, :]
            @inbounds trace.y[_CTSEM_KALMAN_SMOOTH, r, :] .= trace.y[_CTSEM_KALMAN_UPD, r, :]
            @inbounds trace.ycov[_CTSEM_KALMAN_SMOOTH, r, :, :] .=
                trace.ycov[_CTSEM_KALMAN_UPD, r, :, :]
            if trace.linearwanted
                @inbounds for i in 1:trace.nmanifest
                    trace.ylin[_CTSEM_KALMAN_SMOOTH, r, i] = trace.ylin[_CTSEM_KALMAN_UPD, r, i]
                    trace.ylinvar[_CTSEM_KALMAN_SMOOTH, r, i] =
                        trace.ylinvar[_CTSEM_KALMAN_UPD, r, i]
                    trace.yextras[_CTSEM_KALMAN_SMOOTH, r, i] =
                        trace.yextras[_CTSEM_KALMAN_UPD, r, i]
                end
            end
            continue
        end
        # gain = P_upd[r] A[r+1]' inv(P_prior[r+1]), with Stan's makesym() ridge
        # on the matrix being inverted, solved rather than inverted.
        @inbounds P .= trace.etacov[_CTSEM_KALMAN_PRIOR, r+1, :, :]
        _symmetrize_and_ridge!(P, n)
        Pupd = @inbounds trace.etacov[_CTSEM_KALMAN_UPD, r, :, :]
        cross = Pupd * trace.transition[r+1]'
        gain = (Symmetric(P) \ cross')'

        etanext_s = @inbounds trace.eta[_CTSEM_KALMAN_SMOOTH, r+1, :]
        etanext_p = @inbounds trace.eta[_CTSEM_KALMAN_PRIOR, r+1, :]
        etaupd = @inbounds trace.eta[_CTSEM_KALMAN_UPD, r, :]
        etasm = etaupd .+ gain * (etanext_s .- etanext_p)

        covnext_s = @inbounds trace.etacov[_CTSEM_KALMAN_SMOOTH, r+1, :, :]
        covnext_p = @inbounds trace.etacov[_CTSEM_KALMAN_PRIOR, r+1, :, :]
        covsm = Pupd .+ gain * (covnext_s .- covnext_p) * gain'

        # The measurement correction is taken about the updated state, where Jy
        # was recorded and y_upd evaluated. For a measurement equation linear in
        # the augmented state -- every intoverpop model's -- the two together are
        # exact: y_upd = Jy x_upd, so y_sm = Jy x_sm.
        Jyr = trace.Jy[r]
        yupd = @inbounds trace.y[_CTSEM_KALMAN_UPD, r, :]
        ycovupd = @inbounds trace.ycov[_CTSEM_KALMAN_UPD, r, :, :]
        Δ = etasm .- etaupd
        ysm = yupd .+ Jyr * Δ
        ycovsm = ycovupd .+ Jyr * (covsm .- Pupd) * Jyr'
        _kalman_smooth_response!(trace, ws, r, Jyr, Δ, covsm, ysm, ycovsm)

        @inbounds trace.eta[_CTSEM_KALMAN_SMOOTH, r, :] .= etasm
        @inbounds trace.etacov[_CTSEM_KALMAN_SMOOTH, r, :, :] .= covsm
        @inbounds trace.y[_CTSEM_KALMAN_SMOOTH, r, :] .= ysm
        @inbounds trace.ycov[_CTSEM_KALMAN_SMOOTH, r, :, :] .= ycovsm
    end
    return nothing
end

"""
    _ctsem_kalman_compact(out)

What the misfit tests read of a filter's output, and nothing else: the
predicted and updated states (`eta12`), their variances (`etavar12`, the
diagonals of the state covariances), and the predicted observations and their
covariance (`y1`, `ycov1`), beside the row log densities, subjects and
non-Gaussian bounds. The full arrays carry the smoothed pass and every state
covariance, which on an augmented fit with eight states is several megabytes a
call -- seconds across the R bridge at its 1-2 MB/s, against milliseconds of
filtering -- and an estimation correction makes two such calls a parameter.
"""
function _ctsem_kalman_compact(out)
    P, nrows, n = size(out.eta)
    etavar = Array{Float64}(undef, 2, nrows, n)
    @inbounds for p in 1:2, r in 1:nrows, j in 1:n
        etavar[p, r, j] = out.etacov[p, r, j, j]
    end
    return (eta12=out.eta[1:2, :, :], etavar12=etavar, y1=out.y[1, :, :],
        ycov1=out.ycov[1, :, :, :], llrow=out.llrow, subject=out.subject,
        pitlower=out.pitlower, pitupper=out.pitupper,
        pittime=hasproperty(out, :pittime) ? out.pittime : zeros(0, 0),
        pitgauss=hasproperty(out, :pitgauss) ? out.pitgauss : zeros(0, 0),
        pitseq=hasproperty(out, :pitseq) ? out.pitseq : zeros(0, 0),
        ess=hasproperty(out, :ess) ? out.ess : Float64[])
end

"""
    ctsem_kalman(objective, values; subject_matrices=true, fields=String[], compact=false)

Prior, filtered and smoothed states and observations for every data row, plus
each subject's own model matrices.

`values` is one raw parameter vector, used for every subject -- or a matrix
whose row `i` is subject `i`'s own. The second form is what a Laplace fit needs,
where each subject is filtered at its own realized parameters rather than at a
shared population vector. Either way a row is before TI-predictor effects,
which the filter adds from each subject's predictors, as it does in a fit; a
row that already carries them has them twice. The returned named tuple carries
`eta`, `etacov`, `y`, `ycov` with leading dimension 1 = prior, 2 = updated, 3 =
smoothed; `llrow`; `subject`; `subject_loglik`; `transition` (the interval
Jacobian that reached each row, `nrows` by `n` by `n`); and, unless
`subject_matrices=false`, a `size`-by-`nsubjects` matrix packed in the layout
`ctsem_parameter_layout` describes.
`compact=true` returns only what the misfit tests read (`_ctsem_kalman_compact`).

A subject's matrices are its parameter vector as of its last row with T0MEANS
replaced by its smoothed initial state. That is where individual differences
come out: ctsem carries an individually varying parameter as an augmented
latent state with no drift and no diffusion, so the smoothed t0 estimate of that
state is the subject's value for it.
"""
function ctsem_kalman(objective::CTSEMObjective, values::AbstractVecOrMat;
    subject_matrices::Bool=true, fields=String[], compact::Bool=false,
    linear::Bool=false)

    sp = objective.params
    persubject = values isa AbstractMatrix
    persubject && size(values, 1) == length(objective.full_subjects) ||
        persubject && throw(DimensionMismatch(
            "one row of parameters per subject is required"))
    raw = persubject ? Vector{Float64}(view(values, 1, :)) : Vector{Float64}(values)
    ws = _init_continuous_ekf_workspace(Float64, sp)
    # A plug-in filter: a Laplace fit's subjects arrive with any deviations the
    # filter would integrate already in their parameters.
    ws.hyb.mode = _HYBRID_OFF
    n = ws.state_dim
    m = ws.manifest_dim
    nall = length(sp.mutables)
    subjects = objective.full_subjects
    nrows = sum(size(sub.data, 2) for sub in subjects)

    trace = CTSEMKalmanTrace(Float64, n, m, nrows, length(subjects), nall)
    # `linear`: the linear predictors behind the response-scale values, and
    # the category probabilities (`_kalman_linear_result`).
    linear && _kalman_want_linear!(trace)
    wantedfields = fields isa AbstractString ? [fields] : collect(fields)
    trace.pitwanted = any(f -> f in ("pitlower", "pitupper", "pittime"), wantedfields)
    trace.pitwanted && (trace.pitlogz = fill(NaN, size(trace.pitlower)))
    loglik = zeros(Float64, length(subjects))

    offset = 0
    for (i, sub) in enumerate(subjects)
        nobs = size(sub.data, 2)
        trace.offset = offset
        trace.current_subject = i
        persubject && copyto!(raw, view(values, i, :))
        tipreds = _ctsem_tipred_vector(sub.tipreds, raw)
        value = _extended_kalman_filter_continuous!(ws, raw, sub.data,
            collect(sub.timesteps), sp, sub.tdpreds, tipreds, i, sub.max_timestep,
            trace, nothing, nothing, sub.relin)
        loglik[i] = value
        if isfinite(value)
            _kalman_smooth!(trace, ws, offset + 1, nobs)
            # Re-materialise at the smoothed state before recording.
            #
            # The row loop runs the predict group at the *start* of a row, from
            # the state before that row's update, so when the pass ends
            # `ws.pars` holds every state-dependent cell computed one
            # observation short: a carrier state's CINT came out at the value
            # the filter held going into the last row, not the one it held
            # after it. Measured on a 20-subject, 25-occasion fit, that made
            # ctSubjectPars() report each subject's parameter at a regression
            # slope of 0.983 against the fully informed estimate -- and the
            # shortfall is one observation, so it is far larger for a design
            # with few occasions per subject.
            #
            # It also made the recorded matrices disagree with each other:
            # `_ctsem_subject_matrices` overwrites T0MEANS with the smoothed
            # state below, so the state was fully informed while every cell
            # computed *from* that state was not. Both come from the smoothed
            # state now.
            #
            # A carrier has no drift and no diffusion, so its smoothed value is
            # its fully updated one; for a genuinely dynamic state the smoothed
            # value at the first row is the state the T0 matrices describe,
            # which is the point the recorded matrices are labelled with.
            @inbounds for k in 1:n
                ws.state[k] = trace.eta[_CTSEM_KALMAN_SMOOTH, offset + 1, k]
            end
            let all_params = getdata(ws.pars),
                ctx = CTSEMRowContext(ws.state, ws.pars, view(sub.tdpreds, :, 1),
                    tipreds, sub.timesteps[1], zero(Float64), i, 1)
                apply_complex_transforms_at_indices!(all_params,
                    ws.predict_param_indices, sp.predict_transforms, ctx)
                apply_complex_transforms_at_indices!(all_params,
                    ws.td_param_indices, sp.td_transforms, ctx)
                apply_complex_transforms_at_indices!(all_params,
                    ws.update_param_indices, sp.update_transforms, ctx)
            end
            # getdata(ws.pars), not ws.all_params: the filter copies the
            # materialized vector into the ComponentArray once and every
            # state-dependent transform writes there afterwards, so
            # ws.all_params still holds the pre-transform values and its
            # state-dependent cells (JAx, Jy, ...) were never written at all.
            copyto!(trace.subject_params[i], getdata(ws.pars))
            @inbounds trace.subject_t0[i] .= trace.eta[_CTSEM_KALMAN_SMOOTH, offset + 1, :]
        end
        offset += nobs
    end

    # The interval transitions come back as an array rather than a vector of
    # matrices, both because the R bridge marshals a list element by element and
    # because this is the quantity the smoother is most easily got wrong in --
    # exposing it makes it checkable from outside.
    transitions = zeros(Float64, nrows, n, n)
    for r in 1:nrows, i in 1:n, j in 1:n
        @inbounds transitions[r, i, j] = trace.transition[r][i, j]
    end
    result = (eta=trace.eta, etacov=trace.etacov, y=trace.y, ycov=trace.ycov,
        llrow=trace.llrow, subject=trace.subject, subject_loglik=loglik,
        transition=transitions, pitlower=trace.pitlower, pitupper=trace.pitupper,
        pittime=trace.pittime)
    compact && return _ctsem_kalman_compact(result)
    # `fields` keeps only the named arrays. The covariance and transition
    # arrays are the bulk -- `etacov` alone is `nrows * nlatent^2` -- and a
    # caller that wants only the prior prediction error needs `y` and nothing
    # else. That matters because the cost of this call is almost entirely
    # moving the result to R at about 1 MB/s, not computing it: measured at
    # 2.5 s across the bridge against 0.07 s in the engine.
    if !isempty(fields)
        # A length-one character vector crosses the bridge as a bare `String`,
        # not a one-element vector, so `Symbol.(fields)` would broadcast over a
        # scalar and hand `Set` something it cannot iterate. Asking for exactly
        # one field is the common case here, which is why this is the first
        # thing that breaks rather than an edge case.
        names = fields isa AbstractString ? [Symbol(fields)] :
            [Symbol(f) for f in fields]
        wanted = Set(names)
        missing_fields = setdiff(wanted, Set(keys(result)))
        isempty(missing_fields) || throw(ArgumentError(
            "unknown kalman field(s): " * join(sort(collect(missing_fields)), ", ")))
        result = NamedTuple{Tuple(k for k in keys(result) if k in wanted)}(result)
    end
    linear && (result = merge(result, _kalman_linear_result(trace, sp)))
    subject_matrices || return result
    return merge(result, (subject_matrices=_ctsem_subject_matrices(objective, trace),))
end

"""
    ctsem_kalman_subject_matrices(objective, draws; subject_values=nothing, from_level=1)

`ctsem_kalman`'s `subject_matrices` at every row of `draws`, in one call: a
named tuple of `subject_matrices`, an `ndraws`-by-`size`-by-`nsubjects` array
(NaN for a draw that failed), `failed`, a `Bool` per draw, and `first_error`,
the message of the first failure ("" if none).

On the Laplace route `subject_values` is an `ndraws`-by-`nsubjects`-by-`npar`
array, each draw's per-subject vectors before TI-predictor effects, as
`ctsem_kalman`'s `subject_values` takes one draw's; `from_level` is as there.
A draw whose values are not finite fails.
`ctExtract(subjectMatrices = TRUE)` made one bridge call a draw, and a
round trip and a matrix sent each time were most of its cost: 10,000 draws
were 10,000 calls.
"""
function ctsem_kalman_subject_matrices(objective, draws::AbstractMatrix;
    subject_values::Union{Nothing,AbstractArray}=nothing, from_level::Integer=1)
    ndraws = size(draws, 1)
    out = Array{Float64,3}(undef, 0, 0, 0)
    failed = fill(false, ndraws)
    first_error = ""
    for d in 1:ndraws
        _ctsem_interrupt_check()
        # A draw the subject values could not be built at, its population
        # covariance not factoring (`_laplace_draw_popchols`), fails here
        # rather than filtering NaN parameters.
        if subject_values !== nothing && !all(isfinite, view(subject_values, d, :, :))
            isempty(first_error) && (first_error = "the subject values at this " *
                "draw are not finite, as where its population covariance does not factor")
            failed[d] = true
            continue
        end
        mats = try
            _kalman_draw_subject_matrices(objective, draws, d, subject_values, from_level)
        catch err
            err isa InterruptException && rethrow()
            isempty(first_error) && (first_error = sprint(showerror, err))
            nothing
        end
        if mats === nothing
            failed[d] = true
            continue
        end
        if isempty(out)
            out = fill(NaN, ndraws, size(mats, 1), size(mats, 2))
        end
        @views out[d, :, :] .= mats
    end
    return (subject_matrices=out, failed=failed, first_error=first_error)
end

_kalman_draw_subject_matrices(objective::CTSEMObjective, draws::AbstractMatrix,
    d::Integer, ::Nothing, from_level::Integer) =
    ctsem_kalman(objective, Vector{Float64}(view(draws, d, :));
        subject_matrices=true, fields=["subject_loglik"]).subject_matrices

"""
    _ctsem_subject_matrices(objective, trace)

Pack every subject's matrices into the flat layout `ctsem_parameter_layout`
describes, one column per subject.
"""
function _ctsem_subject_matrices(objective::CTSEMObjective, trace::CTSEMKalmanTrace)
    sp = objective.params
    layout = ctsem_parameter_layout(objective)
    nsubjects = length(trace.subject_params)
    out = zeros(Float64, layout.size, nsubjects)
    pars = CTSEMPars(zeros(Float64, length(sp.mutables)), sp.parameter_axis)
    startws = (sp.stationary || _stationary_elements_on(sp.stationary_elements)) ?
        _init_continuous_ekf_workspace(Float64, sp) : nothing
    for i in 1:nsubjects
        copyto!(getdata(pars), trace.subject_params[i])
        @inbounds for k in 1:trace.nlatent
            pars.T0MEANS[k, 1] = trace.subject_t0[i][k]
        end
        start = isempty(trace.subject_start[i]) ? nothing :
            CTSEMPars(trace.subject_start[i], sp.parameter_axis)
        _ctsem_pack_matrices!(view(out, :, i), pars, sp, layout, startws, start)
    end
    return out
end


################################################################################
# Posterior-predictive data generation
################################################################################
#
# The same forward pass, drawing each row's observation from its own prior
# predictive instead of reading it. Unlike the recorders above this is not a
# passive observer -- it changes what the filter consumes, so the state carried
# forward is conditioned on the drawn data rather than the real data, which is
# exactly what makes the result a draw from the model.
#
# It rides on the filter for the same reason the recorders do: a separate
# simulator would have to re-derive the prior predictive at every row and would
# be free to disagree with the filter about it. Here the draw is taken from the
# already-factorized innovation covariance the update is about to use, so the
# two cannot come apart.
#
# The standard normal draws come from the caller, not from an engine RNG, so
# that a seed set in R gives the same data whichever engine ran it.

export CTSEMGenerateSpec, ctsem_generate

"""
    CTSEMGenerateSpec(base, out, llrow)

`base` and `out` are `nmanifest` by `nrows`, in the same layout as the observed
data. `offset` and `rng` are set by the driver before each subject's pass.

`base` holds one standard normal per cell, and that deviate is the *state's*:
for a Gaussian row the innovation, for a censored one the draw before
censoring, for a count the linear predictor. `rng` supplies the one thing a
Gaussian model has no counterpart for -- a count's own Poisson noise given that
predictor, which is a second source of randomness rather than a second use of
the first. `_ctsem_generate_rng` says where it comes from.

Missing entries are never generated: the generated dataset keeps the original
missingness, because the point of it is comparison against the observations that
are actually there.
"""
mutable struct CTSEMGenerateSpec
    base::Matrix{Float64}
    out::Matrix{Float64}
    llrow::Vector{Float64}
    offset::Int
    rng::MersenneTwister
    # The values drawn at each row (`_drawn_generate!`), value by row.
    drawn::Matrix{Float64}
end

CTSEMGenerateSpec(base, out, llrow) =
    CTSEMGenerateSpec(base, out, llrow, 0, MersenneTwister(0),
        zeros(0, size(out, 2)))

"""
    _ctsem_generate_rng(seed, i)

The generation stream for one subject, seeded from the two halves of `seed` and
the subject index.

A count is the one observation whose draw needs more randomness than the one
standard normal per cell that `base` carries: its distribution given the state
is a Poisson, and given a dispersion a Poisson mixed over the predictor, and
those stages are independent rather than two readings of the same deviate. This
is where the rest comes from, on both generation routes.

`seed` is drawn in R with R's own generator, so `set.seed()` governs it exactly
as it governs `base` and a generated dataset stays reproducible from the seed
the user set. A stream per subject rather than one run through the whole
dataset means no two `(seed, subject)` pairs share draws and the order subjects
are visited in cannot change a result -- the same reasoning, and the same
construction, as `_ctsem_particle_rng`.
"""
function _ctsem_generate_rng(seed::Integer, i::Integer)
    s = UInt64(seed)
    return MersenneTwister(UInt32[UInt32(s & 0xffffffff), UInt32(s >> 32),
        UInt32(i)])
end

function _generate_row!(gen::CTSEMGenerateSpec, ws, st::CTSEMUpdateSteps, pars,
    observed::AbstractVector{Int}, obs_col::Int, n::Int)
    r = gen.offset + obs_col
    m = length(observed)
    z = view(ws.bufferΘ.row_sq, 1:m)
    @inbounds for i in 1:m
        z[i] = gen.base[observed[i], r]
    end
    # Each indicator's innovation is a draw from its variance given the ones
    # before it, which is the joint draw `chol(S) z`.
    _sequential_update!(st, n, m, z) || return false
    @inbounds for i in 1:m
        o = observed[i]
        y = pars.MANIFESTMEANS[o]
        for j in 1:n
            y += pars.LAMBDA[o, j] * ws.state[j]
        end
        # The innovations at the prior mean, unwhitened where the errors covary.
        if st.correlated
            for p in 1:i
                y += st.L[i, p] * st.r[p]
            end
        else
            y += st.r[i]
        end
        gen.out[o, r] = y
    end
    return true
end

"""
    ctsem_generate(objective, values, base; seed=1)

One posterior-predictive dataset.

`values` is one raw parameter vector, used for every subject -- or a matrix
whose row `i` is subject `i`'s own, exactly as `ctsem_kalman` accepts. The
second form is what the Laplace route needs, since it has no single shared
vector to draw every subject from. `base` is `nmanifest` by `nrows` standard
normals. Returns `Y` (the generated observations, `NaN` wherever the original
data was missing), `llrow` (each row's log likelihood *of the generated
data*) and `subject_loglik`.

`workspace` is a filter workspace for this call alone, made here when none is
given; `ctsem_generate_draws` hands each of its tasks one.
"""
function ctsem_generate(objective::CTSEMObjective, values::AbstractVecOrMat,
    base::AbstractMatrix; seed::Integer=1, workspace=nothing)
    ws = workspace === nothing ?
        _init_continuous_ekf_workspace(Float64, objective.params) : workspace
    return _ctsem_generate(ws, objective, values, base, seed)
end

# Behind a barrier, so the workspace's type is concrete for the filter calls.
function _ctsem_generate(ws, objective::CTSEMObjective, values::AbstractVecOrMat,
    base::AbstractMatrix, seed::Integer)
    sp = objective.params
    subjects = objective.full_subjects
    persubject = values isa AbstractMatrix
    persubject && size(values, 1) == length(subjects) ||
        persubject && throw(DimensionMismatch(
            "one row of parameters per subject is required"))
    raw = persubject ? Vector{Float64}(view(values, 1, :)) : Vector{Float64}(values)
    ws.hyb.mode = _HYBRID_OFF  # as `ctsem_kalman`: deviations are in `values`
    m = ws.manifest_dim
    nrows = sum(size(sub.data, 2) for sub in subjects)
    size(base) == (m, nrows) ||
        throw(DimensionMismatch("base must be $(m) by $(nrows)"))

    generate = CTSEMGenerateSpec(Matrix{Float64}(base), fill(NaN, m, nrows),
        zeros(Float64, nrows))
    nv = length(sp.measurement.drawn.kind)
    generate.drawn = fill(NaN, nv, nrows)
    loglik = zeros(Float64, length(subjects))

    offset = 0
    for (i, sub) in enumerate(subjects)
        generate.offset = offset
        generate.rng = _ctsem_generate_rng(seed, i)
        persubject && copyto!(raw, view(values, i, :))
        loglik[i] = _extended_kalman_filter_continuous!(ws, raw, sub.data,
            collect(sub.timesteps), sp, sub.tdpreds, _ctsem_tipred_vector(sub.tipreds, raw),
            i, sub.max_timestep, nothing, generate)
        offset += size(sub.data, 2)
    end
    # The drawn values only where the model has any: an empty matrix does not
    # cross the bridge to R.
    nv > 0 && return (Y=generate.out, llrow=generate.llrow, subject_loglik=loglik,
        drawn=generate.drawn)
    return (Y=generate.out, llrow=generate.llrow, subject_loglik=loglik)
end
