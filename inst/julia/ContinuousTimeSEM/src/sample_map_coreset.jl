# NUTS through the map (sample_map.jl) on a coreset, where the sampled vector
# is the parameters alone.
#
# Where the subject filter integrates every random effect, or the model has
# none, the joint density is the log prior plus a sum of units' terms in theta,
# and a few units with weights can stand in for the sum on a trajectory, each
# draw's endpoint tested against the full density (sample_surrogate.jl). The
# chain moves in the map's latent coordinates and the units' terms are functions
# of theta, so a coreset fitted under one map serves under the next. The log
# Jacobian is in both densities at a point and cancels in the endpoint test, so
# the draws are the posterior's whatever the map and the coreset.
#
# One coreset serves every chain. It is fitted where the sampler stops the
# chains to learn the map, from the units' terms at draws of all of them: first
# at draws of the normal the chains start in, then as each learning window ends
# and at each refit during the kept draws (`_jmap_learn_coreset!`). A term
# depends on theta alone, so every fit reads the terms of the earlier draws as
# well. A chain fits none of its own (`_SurrogateDensity`'s `fits`), except
# where the sampler has no learning window to fit one after and no coreset
# handed over: the chains then fit theirs in their warm-up, as
# `ctsem_sample_marginal`'s do.
#
# On a joint target with effects to draw, a subset of the units leaves most of
# the sampled vector with nothing but its prior, so there is no coreset there.

"""The draws whose units' terms are added at each fit of the coreset, and the
most a fit reads, the latest."""
const _JMAP_CORESET_DRAWS = 64
const _JMAP_CORESET_HELD = 256

# The surrogate's questions (sample_surrogate.jl), answered by the density
# through the map: `x` is a latent point throughout.

_smc_coreset_capable(d::CTSEMJointMapDensity) = _jmap_coreset_capable(d.map.sampler.laplace)
_jmap_coreset_capable(laplace::CTSEMLaplaceObjective) =
    _laplace_filter_only(laplace) && length(laplace.units.members) >= 2
_smc_unit_cost(d::CTSEMJointMapDensity) = _ctsem_unit_shares(d.map.sampler.laplace)
_ctsem_gradient_values(d::CTSEMJointMapDensity) =
    _ctsem_gradient_values(d.map.sampler.laplace)

_marginal_density!(d::CTSEMJointMapDensity, gradient_method,
    g::AbstractVector{Float64}, xt::AbstractVector) = d(g, xt)

_coreset_density!(d::CTSEMJointMapDensity, coreset::CTSEMCoreset,
    g::AbstractVector{Float64}, xt::AbstractVector) = _jmap_density!(g, d, xt, coreset)

function _marginal_value(d::CTSEMJointMapDensity, gradient_method, xt::AbstractVector)
    f = _jmap_try_forward(d.map, xt)
    f === nothing && return -Inf
    r = _sample_filter_evaluate(d.map.sampler, f.theta, false)
    r === nothing && return -Inf
    v = r.value + f.lunits + f.ltheta + f.lscale
    return isfinite(v) ? Float64(v) : -Inf
end

"""The units' terms at the latent points `X` (columns), NaN at one that cannot
be used: the points over the pool, or in turn where a chain asks."""
function _smc_unit_terms(d::CTSEMJointMapDensity, X::AbstractMatrix{Float64})
    laplace = d.map.sampler.laplace
    n = size(X, 2)
    value = fill(-Inf, n)
    total = fill(NaN, n)
    terms = fill(NaN, length(laplace.units.members), n)
    _laplace_parallel(laplace, 1:n) do j
        f = _jmap_try_forward(d.map, view(X, :, j))
        r = f === nothing ? nothing : _sample_filter_evaluate(d.map.sampler, f.theta, false)
        if r !== nothing
            value[j] = r.value
            total[j] = _laplace_weighted_total(laplace, r.unit_loglik)
            terms[:, j] .= r.unit_loglik
        end
        return true
    end
    return (value=value, total=total, terms=terms)
end

"""The chains' densities at the start of a run under map `m`: on coresets
where `coreset` asks for them and the target allows it, the chains fitting
their own in warm-up under `own`."""
function _jmap_chains(m::CTSEMJointMap, count::Threads.Atomic{Int}, nchains::Int,
    seed::Integer, target_accept::Float64, coreset::Bool, own::Bool)
    S = typeof(_SurrogateDensity(CTSEMJointMapDensity(m, count), :adjoint, 0, 0))
    # A density through the map a chain: it holds the chain's scratch, and the
    # chains run at once.
    ds = (coreset && _jmap_coreset_capable(m.sampler.laplace)) ?
        S[_SurrogateDensity(CTSEMJointMapDensity(m, count), :adjoint, m.sampler.ndim,
            hash((UInt64(seed), c, :surrogate)); floor=target_accept,
            fits=own ? 0 : _SURROGATE_FITS) for c in 1:nchains] : nothing
    return _JMapChains{S}(count, ds, zeros(0, 0), Float64[], 0, 0.0,
        hash((UInt64(seed), :coreset)))
end

"""A copy of the chains' state that a run can go on from without changing the
original (`CTSEMMapStart`)."""
function _jmap_chains_copy(ch::_JMapChains{S}) where {S}
    count = Threads.Atomic{Int}(ch.count[])
    ds = ch.surrogates === nothing ? nothing :
        S[_jmap_surrogate_copy(d, count) for d in ch.surrogates]
    return _JMapChains{S}(count, ds, ch.terms, ch.totals, ch.fits, ch.cost, ch.seed)
end
function _jmap_surrogate_copy(d::_SurrogateDensity, count::Threads.Atomic{Int})
    e = _ctsem_shallow_copy(d)
    e.objective = CTSEMJointMapDensity(d.objective.map, count)
    e.xold = copy(d.xold)
    e.gold = copy(d.gold)
    return e
end

"""Chain `c`'s density under map `m`, as a function of `c`. In a function of
its own so that a caller reassigning its map captures none of its locals."""
_jmap_density_for(m::CTSEMJointMap, ch::_JMapChains) =
    c -> _jmap_chain_density(m, ch.count, ch.surrogates, c)
_jmap_chain_density(m::CTSEMJointMap, count, ::Nothing, c::Int) =
    CTSEMJointMapDensity(m, count)
function _jmap_chain_density(m::CTSEMJointMap, count, ds::Vector, c::Int)
    d = ds[c]
    d.objective.map === m || (d.objective = CTSEMJointMapDensity(m, count))
    return d
end

"""
    _jmap_learn_coreset!(ch, m, X; keep=true)

Every chain's coreset fitted at once, from the units' terms at the latent
points `X` under `m` and at those kept from earlier calls (`keep` keeps
these), priced by the chains' own work a transition and the acceptance their
last coreset showed (`_surrogate_select`). Where no size is cheaper than a
transition in full the chains go on as they are: one whose coreset was refused
too often has already given it up (`_surrogate_batch!`).
"""
function _jmap_learn_coreset!(ch::_JMapChains, m::CTSEMJointMap, X::AbstractMatrix{Float64};
    keep::Bool=true)
    ds = ch.surrogates
    (ds === nothing || isempty(X)) && return nothing
    d = CTSEMJointMapDensity(m, ch.count)
    full = _smc_unit_terms(d, X)
    ch.cost += size(X, 2) / _ctsem_gradient_values(d)
    return _jmap_fit_coreset!(ch, d, full.terms, full.total, keep)
end

"""`_jmap_learn_coreset!`'s fit, the new points' terms given: from the points
just evaluated, or from tempered SMC's last cloud, which hands them over."""
function _jmap_fit_coreset!(ch::_JMapChains, d::CTSEMJointMapDensity,
    terms::Matrix{Float64}, totals::Vector{Float64}, keep::Bool)
    ds = ch.surrogates
    ds === nothing && return nothing
    if !isempty(ch.totals)
        terms = hcat(ch.terms, terms)
        totals = vcat(ch.totals, totals)
    end
    if length(totals) > _JMAP_CORESET_HELD
        held = (length(totals) - _JMAP_CORESET_HELD + 1):length(totals)
        terms = terms[:, held]
        totals = totals[held]
    end
    if keep
        ch.terms = terms
        ch.totals = totals
    end
    ch.fits += 1
    work = _surrogate_work(d, sum(s.leapfrogs for s in ds), sum(s.transitions for s in ds))
    inflate = _surrogate_inflation(maximum(s.error for s in ds), sum(s.accepted for s in ds),
        sum(s.proposed for s in ds))
    fit = _surrogate_select(d, terms, totals, work, inflate, first(ds).floor,
        Random.Xoshiro(ch.seed + UInt64(ch.fits)))
    fit === nothing && return nothing
    coreset = CTSEMCoreset(fit.units, fit.weights)
    foreach(s -> _surrogate_take!(s, coreset, fit), ds)
    return nothing
end

"""The chains' coreset now, for a stage's record: its mean size and the share
of the moved endpoints accepted since it was fitted."""
function _jmap_coreset_columns(ch::_JMapChains)
    ds = ch.surrogates
    ds === nothing && return (coreset=0.0, coreset_accept=NaN)
    proposed = sum(s.proposed for s in ds)
    return (coreset=sum(s.coreset === nothing ? 0 : s.size for s in ds) / length(ds),
        coreset_accept=proposed > 0 ? sum(s.accepted for s in ds) / proposed : NaN)
end

"""What the chains' evaluations have cost so far, in full gradients: each full
gradient one, a coreset's at its share, and the full values at the endpoints
and the fits' points."""
function _jmap_full_gradients(ch::_JMapChains)
    ds = ch.surrogates
    ds === nothing && return Float64(ch.count[])
    return ch.count[] - sum(s.calls for s in ds) + sum(s.spent for s in ds) + ch.cost
end
