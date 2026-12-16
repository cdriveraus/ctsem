# Tempered SMC on the sampler's one target (`ctsem_sample_smc` with `joint = true`,
# sample_smc.jl): the joint posterior over theta and the effects the filter
# does not integrate, NUTS's target through the map (`ctsem_sample_density!`,
# sample_map.jl). The stages are sample_smc.jl's, and this file is what the
# joint target hands them; the kept draws are NUTS's through the map (below).
#
# The start is the Gaussian NUTS through the map starts from: the pushforward
# of a standard normal through the map built at the fit (`_jmap_build`), theta's
# whitening from the fit's covariance widened `widen` times, each unit's
# conditional given theta from its Laplace summaries. Its density has a closed
# form (`_jmap_start_logdensity`), and it is held fixed across the stages,
# which temper `(1 - beta) log q0 + beta log pi` as on a marginal target.
#
# A stage moves through a joint map refitted to its cloud. Theta's part is a
# marginal target's (`_smc_geometry`, from the cloud's theta rows). The units'
# summaries of the posterior's conditionals are refitted from the scores at
# particles resampled to the stage's weights, by the map's own refit
# (`_jmap_refit_summaries`), and blended with the start's by `beta`
# (`_jmap_blend`): the tempered conditional of a unit is the start's to the
# power `1 - beta` times the posterior's to the power `beta`, which in the
# map's Gaussian form is the summaries' natural parameters blended. Each refit
# starts from the last, so a member whose rows say too little keeps what the
# last refit had.
#
# A reduced-rank level's loadings have no sign (sample_map.jl, "The loadings'
# signs"). The start holds the particles near the estimate's signs until the
# posterior; at `beta = 1` every particle is reflected into them, which leaves
# its density as it was, and the draws are read reflected, as the map
# sampler's are. Theta's rows of the cloud are read so at every stage.
#
# At the posterior the particles hand over to NUTS through the map's kept
# draws (`_smc_finish`): a few chains from particles spread over the cloud,
# under the last stage's map, which learns on from their draws (the units'
# functions and scale, theta's map) as NUTS's kept draws through it do, and
# stops by its rule, R-hat included. The final phase of many short chains
# that the marginal target runs (sample_smc.jl) did not sample the joint: its
# chains start from the particles, which on four of the race's 12 models lacked
# part of a lower tail the stages' short moves had not reached, and agree
# with each other whether or not they mix, so every run reported converged.
# On mvmix, 0.0% of its draws fell below the reference's 1% point; chains of
# 600 draws from the same particles reached it, at two to eight times the
# gradients of NUTS through the map (review/SAMPLING-smc-joint-target-2026-12.md).
#
# Where the filter integrates every effect, or the model has none, theta is the
# whole vector and the joint posterior is the filter's marginal over it. The
# stages' moves then run on a coreset of the units as sample_smc.jl describes,
# and the last cloud hands over the units' terms the kept draws' first coreset
# is fitted to (sample_map_coreset.jl), with what the last moves left owing:
# the chains' starts and the cloud the map learns from are resampled by it.
# Where effects are drawn no coreset applies (`_smc_capable`): a subset of the
# units leaves the others' effects with nothing but their prior.

"""
    _SMCJoint

The joint target: the joint posterior on `sampler` (`ctsem_sample_density!`),
started from the pushforward of a standard normal through `m0`. `lik` holds
the members' summaries of the posterior's conditionals as last refitted from
a stage's cloud, from at most `maxrows` particles. `cost` counts the
density's evaluations, in gradients over every unit (one on a coreset at its
units' share, `unit_cost`), `build` the passes over the subjects that building
`m0` took and `rows` the refits' rows, each a pass. `report` and
`save_effects` are NUTS's through the map (`_sample_report_effects`).
"""
mutable struct _SMCJoint{S,M}
    sampler::S
    m0::M
    lik::M
    maxrows::Int
    cost::Threads.Atomic{Float64}
    unit_cost::Vector{Float64}
    build::Int
    rows::Int
    report::Union{Nothing,CTSEMLaplaceObjective}
    save_effects::Bool
end

"""The joint target's objective: a filter objective is taken as a layer with
no effects, as NUTS through the map takes it."""
_smc_joint_objective(objective::CTSEMLaplaceObjective) = objective
_smc_joint_objective(objective::CTSEMObjective) = ctsem_laplace_objective(objective)

"""
    _smc_joint_target(laplace, values, hessian, widen, npar, cross, cells, maxrows,
        report, save_effects)

The joint target from the fit at `values`: the start map built as the map
sampler builds its first (`ctsem_sample_map`), theta's whitening from the
bounded inverse of `-hessian` (the conditional block at the units' modes where
none is given), then widened `widen` times.
"""
function _smc_joint_target(laplace::CTSEMLaplaceObjective, values::AbstractVector,
    hessian, widen::Real, npar::Int, cross::Bool, cells::Bool, maxrows::Int, report,
    save_effects::Bool)
    _laplace_refuse_ti(laplace, "Tempered SMC on the joint posterior")
    sampler = ctsem_sampler(laplace, npar)
    np = sampler.npar
    theta0 = collect(Float64, values)[1:np]
    _laplace_ensure_pool!(laplace)
    cov = if hessian === nothing
        th0 = _laplace_extend(laplace, theta0)
        Ls0 = _laplace_popchols(th0, laplace.spec)
        _laplace_parallel(laplace, 1:sampler.nunits) do U
            _laplace_solve_unit_mode!(laplace, U, th0, Ls0)
            return true
        end
        _conditional_population_covariance(sampler, th0, Ls0, nothing)
    else
        H = Matrix{Float64}(hessian)[1:np, 1:np]
        _prior_bounded_covariance(Symmetric(-(H .+ transpose(H)) ./ 2),
            _ctsem_prior_precision(laplace.objective, np))
    end
    # Built at the fit's covariance, which the cells' coupling is fitted in,
    # and widened after.
    m, build = _jmap_build(sampler, theta0, cov; cross=cross, cells=cells)
    m0 = _jmap_with(m; Ct=m.Ct .* Float64(widen))
    unit_cost = _jmap_coreset_capable(laplace) ? _ctsem_unit_shares(laplace) : Float64[]
    return _SMCJoint(sampler, m0, m0, maxrows, Threads.Atomic{Float64}(0.0), unit_cost,
        build, 0, report, save_effects)
end

_smc_objective(t::_SMCJoint) = t.sampler.laplace
_smc_npar(t::_SMCJoint) = t.sampler.npar
_smc_ndim(t::_SMCJoint) = t.sampler.ndim
_smc_capable(t::_SMCJoint) = _jmap_coreset_capable(t.sampler.laplace)
_smc_start_cov(t::_SMCJoint) = t.m0.Ct * transpose(t.m0.Ct)
_smc_start_geo(t::_SMCJoint) = t.m0
_smc_logq(t::_SMCJoint, x) = _jmap_start_logdensity(t.m0, x)
_smc_dimensions_text(t::_SMCJoint) = t.sampler.ndim == t.sampler.npar ?
    string(t.sampler.npar, " dimensions") :
    string(t.sampler.ndim, " dimensions (", t.sampler.npar, " population + ",
        t.sampler.ndim - t.sampler.npar, " effects)")
_smc_start_text(t::_SMCJoint, widen::Real) =
    string("the map at the fit, theta's normal at ", widen, "x")

"""The particles in parallel on the shared objective, whose joint density
several tasks evaluate at once as NUTS's chains through the map do (`_each_point!`'s
`:shared`); one after another without the threads for it."""
_smc_mode(t::_SMCJoint, parallel::Bool) =
    (parallel && Threads.nthreads() > 1 && _laplace_pool_width() > 1) ? :shared : :serial

"""`n` draws from the start: a standard normal pushed through `m0`."""
function _smc_draw_start(t::_SMCJoint, rng, n::Int)
    Z = randn(rng, t.sampler.ndim, n)
    X = similar(Z)
    for k in 1:n
        X[:, k] .= _jmap_point(t.m0, view(Z, :, k))[2]
    end
    return X
end

"""The cloud's theta rows, each in the loadings' signs at the estimate."""
_smc_theta_rows(t::_SMCJoint, X::AbstractMatrix) = _jmap_align!(t.m0, X[1:t.sampler.npar, :])

"""Every particle of `X` reflected into the loadings' signs at the estimate,
in place (`_jmap_reflect!`): at the posterior, whose density it leaves as it
was."""
function _smc_reflect!(t::_SMCJoint, X::AbstractMatrix)
    isempty(_jmap_loading_columns(t.m0)) && return X
    npar = t.sampler.npar
    for k in axes(X, 2)
        _jmap_reflect!(t.m0, X[1:npar, k], view(X, :, k))
    end
    return X
end

"""The joint density as a `(g, x)` closure, or the coreset `cs`'s, its cost
counted, `-Inf` where it cannot be evaluated; `obj` is unused, the density
being the shared objective's."""
function _smc_density(t::_SMCJoint, obj, cs)
    sampler = t.sampler
    spent = t.cost
    share = cs === nothing ? 1.0 : _ctsem_coreset_share(t.unit_cost, cs.units)
    return function (g, x)
        Threads.atomic_add!(spent, share)
        v = try
            cs === nothing ? ctsem_sample_density!(g, sampler, x) :
                _sample_filter_density!(g, sampler, x, cs)
        catch err
            _ctsem_must_propagate(err) && rethrow()
            -Inf
        end
        return isfinite(v) ? Float64(v) : -Inf
    end
end

"""The joint density at every column of `X` (`value`), the particles laid out
by `mode`, and where theta is the whole vector the units' terms too
(`_smc_terms`). A value is a gradient's cost where effects are drawn, whose
density has no value-only pass."""
function _smc_values(t::_SMCJoint, X::AbstractMatrix{Float64}, want_terms::Bool,
    mode::Symbol)
    n = size(X, 2)
    laplace = t.sampler.laplace
    if _laplace_filter_only(laplace)
        Threads.atomic_add!(t.cost, n / _ctsem_gradient_values(laplace))
        return _smc_terms(laplace, X, want_terms)
    end
    value = fill(-Inf, n)
    ld = _smc_density(t, nothing, nothing)
    ndim = t.sampler.ndim
    _each_point!(t.sampler.laplace, n, mode; scratch=() -> zeros(ndim)) do i, obj, g
        value[i] = ld(g, X[:, i])
        return nothing
    end
    return (value=value, total=nothing, terms=nothing)
end

function _smc_coreset_values(t::_SMCJoint, X::AbstractMatrix{Float64}, coreset)
    laplace = t.sampler.laplace
    Threads.atomic_add!(t.cost, size(X, 2) * _ctsem_coreset_share(t.unit_cost, coreset.units) /
        _ctsem_gradient_values(laplace))
    return _smc_coreset_values(laplace, X, coreset)
end

function _smc_tempered(t::_SMCJoint, obj, cs, b)
    ld = _smc_density(t, obj, cs)
    b >= 1 && return ld
    m0 = t.m0
    gq = zeros(t.sampler.ndim)
    return function (g, x)
        v = ld(g, x)
        isfinite(v) || return -Inf
        q = _jmap_start_logdensity!(gq, m0, x)
        isfinite(q) || return -Inf
        g .= b .* g .+ (1 - b) .* gq
        return b * v + (1 - b) * q
    end
end

"""
    _smc_stage_geo(t, X, w, cov, transform, beta, rng)

The map a stage's moves run through, from the cloud `X` weighted by `w`:
theta's part a marginal target's (`_smc_geometry`, whitened by `cov`), the
units' summaries refitted to particles resampled to `w` (at most `maxrows`)
and blended with the start's by `beta` (this file's header).
"""
function _smc_stage_geo(t::_SMCJoint, X::AbstractMatrix{Float64}, w::Vector{Float64},
    cov, transform::Bool, beta::Real, rng)
    npar = t.sampler.npar
    rows = _smc_systematic(w, rng, min(t.maxrows, size(X, 2)))
    thbar = vec(sum(view(X, 1:npar, rows); dims=2)) ./ length(rows)
    lik, _, nrows = _jmap_refit_summaries(t.lik, thbar, length(rows), k -> X[:, rows[k]])
    t.lik = lik
    t.rows += nrows
    th = _smc_geometry(_smc_theta_rows(t, X), w, cov, transform)
    return _jmap_with(_jmap_blend(t.m0, lik, beta); theta0=th.theta0, Ct=th.Ct,
        order=th.order, tri=th.tri)
end

"""The identity metric in the latent coordinates, a block for theta and one a
unit, as NUTS's through the map (`ctsem_sample_map`)."""
function _smc_metric(t::_SMCJoint)
    sampler = t.sampler
    ranges = UnitRange{Int}[1:sampler.npar]
    covs = Matrix{Float64}[Matrix{Float64}(I, sampler.npar, sampler.npar)]
    for U in 1:sampler.nunits
        r = _sample_urange(sampler, U)
        isempty(r) && continue
        push!(ranges, r)
        push!(covs, Matrix{Float64}(I, length(r), length(r)))
    end
    return _metric_from_covariances(ranges, covs)
end

_smc_hands_over(t::_SMCJoint) = true

"""
    _smc_handover(t, X, owed, full, geo, step, nmoves, nchains, coreset, seed)

What the kept draws start from (`ctsem_sample_map`'s `handover`), given the
cloud `X` at the posterior: `nchains` of the last stage's chain ends (every
`nmoves`-th particle) taken in an order spread over the cloud
(`_smc_spread_order`), the last stage's map `geo` and its step, the cloud's
theta as the draws theta's map is learnt from and, where the stages moved on
coresets (`coreset`), the units' terms there (`full`, `_smc_values`) as those
the chains' coreset is fitted to. After moves on a coreset the cloud is
resampled by the log weights they left owing (`owed`) before any of that.
"""
function _smc_handover(t::_SMCJoint, X::AbstractMatrix{Float64},
    owed::AbstractVector{Float64}, full, geo::CTSEMJointMap, step::Float64, nmoves::Int,
    nchains::Int, coreset::Bool, seed::Integer)
    ends = collect(nmoves:nmoves:size(X, 2))
    order = ends[_smc_spread_order(length(ends))]
    nkept = min(nchains, length(order))
    picks = order[1:nkept]
    cloud = collect(axes(X, 2))
    if any(!iszero, owed)
        rng = Random.Xoshiro(hash((UInt64(seed), :handover)))
        w = exp.(owed .- maximum(owed))
        picks = order[_smc_systematic(w[order], rng, nkept)]
        cloud = _smc_systematic(w, rng)
    end
    handover = (map=geo, starts=[_smc_latent(geo, X[:, k]) for k in picks], stepsize=step,
        pooled=_smc_theta_rows(t, X[:, cloud]))
    (coreset && full.terms !== nothing) || return handover
    # As many states as a fit reads, spread over the cloud, each once: a state
    # in two folds of the fit would be held out from itself.
    read = unique(cloud)
    read = read[unique(round.(Int, range(1, length(read);
        length=min(_JMAP_CORESET_HELD, length(read)))))]
    return (; handover..., terms=full.terms[:, read], totals=full.total[read])
end

"""
    _smc_finish(t, X, owed, full, geo, step, nmoves, kept; kwargs...)

NUTS through the map's kept draws from the cloud `X` at the posterior (this
file's header), `kept.nchains` chains of them, from what `_smc_handover` makes
of the last stage. `ctsem_sample_map`'s `kept` settings and the keywords are
its own. Returns its record.
"""
function _smc_finish(t::_SMCJoint, X::AbstractMatrix{Float64},
    owed::AbstractVector{Float64}, full, geo::CTSEMJointMap, step::Float64, nmoves::Int,
    kept::NamedTuple; coreset::Bool, seed::Integer, ndraws::Int, min_ess::Real,
    mean_ess::Real, max_draws::Int, rhat_target::Real, maxdepth::Int,
    target_accept::Float64, maxdelta::Float64, verbose::Bool, progress_overwrite::Bool,
    progress_callback, progress_sink)
    handover = _smc_handover(t, X, owed, full, geo, step, nmoves, kept.nchains, coreset, seed)
    verbose && println(_console(), "  NUTS through the map from ", length(handover.starts),
        " particles, learning on from their draws")
    return ctsem_sample_map(t.sampler.laplace, t.m0.theta0; npar=t.sampler.npar,
        nchains=length(handover.starts), nwarmup=kept.nsettle, nsettle=kept.nsettle,
        ndraws=ndraws, maxdepth=maxdepth, target_accept=target_accept, maxdelta=maxdelta,
        seed=seed, save_effects=t.save_effects, verbose=verbose, min_ess=min_ess,
        mean_ess=mean_ess, max_draws=max_draws, rhat_target=rhat_target,
        progress_overwrite=progress_overwrite, progress_callback=progress_callback,
        progress_sink=progress_sink, windows=Int[], ncheck=0, report=t.report,
        handover=handover, unit_scale=kept.unit_scale, unit_functions=kept.unit_functions,
        keep_learning=kept.keep_learning, coreset=coreset)
end

"""The joint target's record: every evaluation of the density and pass over
the subjects outside one, in gradients over every unit (`gradients`), the
tempering's and the kept draws' (`r`, `ctsem_sample_map`'s record), and the
tempering's parts."""
_smc_record(t::_SMCJoint, r) = (smc_target="joint",
    joint=(gradients=t.cost[] + t.build + t.rows + r.map.full_gradients,
        tempering=t.cost[] + t.build + t.rows, kept=r.map.full_gradients,
        density=t.cost[], build=t.build, refit_rows=t.rows,
        coordinates=t.sampler.ndim - t.sampler.npar, integrated=r.map.integrated))

_smc_latent(geo::CTSEMJointMap, x) = _jmap_inverse(geo, x[1:geo.npar], x)
_smc_point(geo::CTSEMJointMap, w) = _jmap_point(geo, w)[2]

"""
    _SMCThroughMap(map, ld, x, gj)

The density `ld(g, x)` at the joint point `x` in the latent coordinates of the
joint map `map`, its log Jacobian added and its gradient carried back through
the map's reverse pass, as `CTSEMJointMapDensity` carries the joint density's:
the joint target's `_smc_through`. `x` and `gj` are its scratch, so each chain
takes one of its own. A struct rather than a closure so that NUTS can ask
whether a divergent step crossed the correlation bound (`_jmap_past_bound`).
"""
struct _SMCThroughMap{S,L}
    map::CTSEMJointMap{S}
    ld::L
    x::Vector{Float64}
    gj::Vector{Float64}
end

_smc_through(ld, geo::CTSEMJointMap) =
    _SMCThroughMap(geo, ld, zeros(geo.sampler.ndim), zeros(geo.sampler.ndim))

_divergence_at_bound(d::_SMCThroughMap, xt::AbstractVector) = _jmap_past_bound(d.map, xt)

function (d::_SMCThroughMap)(g::AbstractVector{Float64}, xt::AbstractVector)
    m = d.map
    f = _jmap_try_forward(m, xt)
    if f === nothing
        fill!(g, 0.0)
        return -Inf
    end
    v = d.ld(d.gj, _jmap_joint!(d.x, m.sampler, f.theta, f.us))
    if !(isfinite(v) && _jmap_reverse!(g, m, xt, f, d.gj))
        fill!(g, 0.0)
        return -Inf
    end
    return v + f.lunits + f.ltheta + f.lscale
end
