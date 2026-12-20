"""
The joint posterior over population parameters *and* random effects, as a
log density with a gradient -- the target a Hamiltonian sampler needs.

# What this is an alternative to

`laplace.jl` integrates the random effects out by fitting a Gaussian at the mode
of each unit's inner problem. That is exact when the integrand is Gaussian in
`u` and approximate otherwise, and the error is not a constant: it grows
monotonically with the population scale, which tilts the profile and shrinks the
scale estimate. `quadrature.jl` measures that error and can correct it to first
order; this file removes it instead, by not making the approximation.

The target is

    log pi(theta, u) = sum_i loglik_i(theta + sum_l L_l(theta) u[b(i,l)])
                       - sum_U u_U'u_U / 2
                       + log p(theta)

which is the same object `_laplace_unit_objective_gradient` evaluates, summed
over units and with `theta` free rather than held. Sampling it gives the exact
posterior for both `theta` and every subject's effects, with no Gaussian
assumption anywhere.

# Why the parameterisation is already the right one

`u` enters as `theta + L(theta) u` with a standard normal prior, which is the
non-centred parameterisation -- the one hierarchical samplers need, because the
centred form couples each effect's scale to its location and produces Neal's
funnel. The Laplace layer chose it for its own reasons (the inner problem is
better conditioned that way) and the sampler inherits it for free.

It is not a complete escape: `L(theta)` still depends on the population scale,
so the funnel is weakened rather than removed, and a scale near zero still
pinches. `sample_nuts.jl` reports divergences, which is how that shows up.

# Cost

One gradient is one adjoint sweep per subject -- the same sweep the Laplace
inner Newton step uses, without the Newton iteration, without the curvature, and
without the log determinant. So a single gradient here is *cheaper* than a
single Laplace evaluation. The sampler needs far more of them, which is the
trade: exactness for time.

The dimension is `npar + sum_U dim(u_U)`, so a hundred subjects with two effects
each is a little over two hundred -- unremarkable for NUTS, and the reason the
metric in `sample_nuts.jl` is worth building carefully.
"""

using LinearAlgebra

export CTSEMSampler, ctsem_sampler

"""
    CTSEMSampler(laplace, npar)

The joint target built from a `CTSEMLaplaceObjective`.

Reuses the Laplace object outright -- its `spec` says which raw parameters vary
and at which level, its `units` say how the effects are laid out and shared, and
its per-chunk adjoint workspaces are exactly what the subject sweeps need.

The joint density itself does not touch `modes`: the effects are coordinates of
`x` here, so a chain moves through them rather than solving for them, and a fit
can be sampled and then summarised without the sample having moved anything
underneath. Placing the chain's *starting* effects does read them, in
`ctsem_sample_start`, which is why its callers solve them at the parameter
vector first.

`x` is laid out as `[theta; u_1; u_2; ...]`, population parameters first and
then each unit's latent vector in unit order. Where the latent states are drawn
(`intoverstates = FALSE`), no unit has effects and `x` is `[theta; z]`, `z` the
standard normal innovations the states are built from in `states`' order, with
`transition` how a step moves them (`CTSEMJointObjective`).
"""
struct CTSEMSampler{L}
    laplace::L
    npar::Int
    nunits::Int
    udims::Vector{Int}
    # Where unit `U`'s block of `x` begins, as a 0-based offset.
    uoffsets::Vector{Int}
    ndim::Int
    # Per level, the raw positions of its population scale and correlation
    # parameters -- the ones `L_l` depends on, and so the only ones with a
    # gradient contribution through the shift.
    positions::Vector{Vector{Int}}
    # Every subject of every unit, flattened, as parallel `(unit, member)`
    # vectors. The density loop divides over *this*, not over units: a sampled
    # model is frequently one study, and a unit axis then leaves every core but
    # one idle. Built once here because the alternative is rebuilding it on
    # every leapfrog step.
    #
    # It costs nothing measurable serially, which was once suspected: a chain
    # ran 16% slower on one core after this change (review/laplace-parallel-
    # axis.md). One density call at a fixed point (dev1, one unit of 60
    # subjects, 90 parameters, one worker) took 3.87 ms before the subject axis
    # (c5c99649), 3.83 after it (4e962182) and 2.72 at 908b068d, where looping
    # unit-major with one view per unit and accumulating straight into
    # `gradient` also took 2.72; the same held in a 20-thread session with the
    # chunk ceiling at one. The chain's 16% is not in the density.
    flat_unit::Vector{Int}
    flat_member::Vector{Int}
    # The innovations of the drawn latent states, `nothing` where the filter
    # integrates the states.
    states::Union{Nothing,CTSEMStateLayout}
    transition::Symbol
end

"""
    ctsem_sampler(laplace, npar; states=nothing)

The sampler of `laplace`'s joint target. `states`, the state-explicit objective
(`CTSEMJointObjective`) on the same filter objective, draws the latent states
as well; `laplace` is then a view with no random effects of its own, since the
state-explicit target carries them as states.
"""
function ctsem_sampler(laplace::CTSEMLaplaceObjective, npar::Integer;
    states::Union{Nothing,CTSEMJointObjective}=nothing)
    _laplace_refuse_ti(laplace, "The joint sampler")
    npar = Int(npar)
    npar >= 1 || throw(ArgumentError("npar must be positive"))
    # The free parameters are drawn; any stated population values
    # (`CTSEMAnchors`) are appended to them where the density reads them.
    na = _laplace_nanchors(laplace)
    na == 0 || npar == laplace.objective.params.anchors.nfree || throw(ArgumentError(
        "npar must be the free parameters' count, " *
        string(laplace.objective.params.anchors.nfree)))
    _laplace_check_indices(laplace, npar + na)
    units = laplace.units
    nunits = length(units.members)
    udims = copy(units.dims)
    uoffsets = Vector{Int}(undef, nunits)
    at = npar
    for U in 1:nunits
        uoffsets[U] = at
        at += udims[U]
    end
    positions = [_laplace_level_positions(laplace.spec, l)
                 for l in eachindex(laplace.spec.levels)]
    flat_unit = Int[]
    flat_member = Int[]
    for U in 1:nunits, m in eachindex(units.members[U])
        push!(flat_unit, U)
        push!(flat_member, m)
    end
    states === nothing && return CTSEMSampler(laplace, npar, nunits, udims, uoffsets, at,
        positions, flat_unit, flat_member, nothing, :exponential)
    at == npar || throw(ArgumentError(
        "the latent states are drawn on an objective without Laplace random effects"))
    (states.objective === laplace.objective && states.npar == npar) || throw(ArgumentError(
        "states is another objective's, or counts other parameters"))
    return CTSEMSampler(laplace, npar, nunits, udims, uoffsets, at + states.layout.ndim,
        positions, flat_unit, flat_member, states.layout, states.transition)
end

"""Where unit `U`'s latent block sits in `x`, as a unit range."""
@inline _sample_urange(sampler::CTSEMSampler, U::Integer) =
    (sampler.uoffsets[U] + 1):(sampler.uoffsets[U] + sampler.udims[U])

"""Where the drawn states' innovations sit in `x`; empty where none are drawn."""
@inline _sample_srange(sampler::CTSEMSampler) =
    (sampler.ndim - _sample_nstates(sampler) + 1):sampler.ndim
_sample_nstates(sampler::CTSEMSampler) =
    sampler.states === nothing ? 0 : sampler.states.ndim

"""The state-explicit objective of a sampler that draws the states."""
_sample_states_objective(sampler::CTSEMSampler) =
    CTSEMJointObjective(sampler.laplace.objective, sampler.states::CTSEMStateLayout,
        sampler.npar, sampler.transition)

"""Whether the parameters are the whole vector sampled, the density then the
filter's own (`_sample_filter_density!`)."""
_sample_filter_only(sampler::CTSEMSampler) =
    sampler.states === nothing && _laplace_filter_only(sampler.laplace)

"""
    ctsem_sample_density!(gradient, sampler, x)

The joint log density at `x`, writing its gradient into `gradient`.

Returns `-Inf` and leaves the gradient finite-but-meaningless when any subject's
likelihood is not finite, which a sampler must treat as a rejection rather than
an error: a leapfrog trajectory routinely steps somewhere the filter cannot
evaluate, and throwing there would end the chain instead of the trajectory.

Parallel over *subjects*, under the same `ctsem_set_max_chunks!` ceiling the
Laplace path uses.

Over units is what this did before, and it does not work: a sampled model is
often a single study, and there is then one unit and nothing to divide.
Measured on dev1 with 20 threads, one unit of 60 subjects, the same chain took
8.16 ms per leapfrog step on one core and 8.81 on twenty -- no speedup at all,
where the Laplace objective on the same shape gets 5.19x from dividing the same
subjects. The unit axis is the right one only when there are units to spare.

The price is that several subjects of one unit contribute to the *same* entries
of the gradient: the innermost level's block belongs to one subject, but every
level above it is shared by all the subjects under it, and `theta` is shared by
everyone. So each worker accumulates into a full-length buffer of its own and
adds it in once, under a lock, at the end of its chunk -- one acquisition per
worker per density call, against thousands of subject filters.

The standard normal prior on the effects is per unit, not per subject, so it
stays on the calling task above the loop.

Where the filter integrates every effect, or the model has none, `x` is the
parameters alone and the density is a sum over units with nothing to place:
`_sample_filter_density!` evaluates it. Where the latent states are drawn,
`_sample_states_density!` does.
"""
function ctsem_sample_density!(gradient::Vector{Float64}, sampler::CTSEMSampler,
    x::AbstractVector{Float64})
    length(gradient) == sampler.ndim ||
        throw(DimensionMismatch("gradient must have $(sampler.ndim) entries"))
    length(x) == sampler.ndim ||
        throw(DimensionMismatch("x must have $(sampler.ndim) entries"))
    laplace = sampler.laplace
    sampler.states === nothing || return _sample_states_density!(gradient, sampler, x)
    _laplace_filter_only(laplace) && return _sample_filter_density!(gradient, sampler, x)
    spec = laplace.spec
    npar = sampler.npar
    nunits = sampler.nunits
    theta = _laplace_extend(laplace, Vector{Float64}(view(x, 1:npar)))

    # The population Cholesky factors and their derivatives with respect to the
    # scale and correlation parameters. Both are `theta`-only, so they are built
    # once per gradient rather than once per subject.
    Ls, dL = try
        (_laplace_popchols(theta, spec), _laplace_level_chol_derivatives(theta, spec))
    catch err
        err isa InterruptException && rethrow()
        # A population covariance that will not factorize is outside the
        # support, not a bug: reject the point.
        fill!(gradient, 0.0)
        return -Inf
    end

    fill!(gradient, 0.0)
    # A chain is an item of the region one level out, so it already holds a
    # band of its own and splits it here; two chains can never reach the same
    # adjoint workspace because their bands are disjoint by construction.
    _laplace_ensure_pool!(laplace)

    # The standard normal prior on each unit's effects. Per unit, so it runs
    # here rather than inside the subject loop, and it touches each entry of
    # `gradient` exactly once.
    prior = 0.0
    @inbounds for U in 1:nunits
        for a in _sample_urange(sampler, U)
            prior -= x[a] * x[a] / 2
            gradient[a] -= x[a]
        end
    end

    nsub = length(sampler.flat_unit)
    reduction = ReentrantLock()
    shared_total = Ref(0.0)

    run = function (mine, _w)
        # Sized by `theta`, which carries any stated population values after
        # the `npar` drawn.
        aws = _laplace_workspace!(laplace, Float64, length(theta))
        # Per slot, not per subject: several chains filter the *same* subject at
        # the same time, where the unit loop never does, so the workspace cached
        # on the subject would be shared and silently corrupted.
        ekf = _laplace_ekf_workspace!(laplace, Float64)
        gsub = _laplace_scratch_vector!(laplace, Float64, length(theta), :sample_gsub)
        shifted = _laplace_scratch_vector!(laplace, Float64, length(theta), :sample_shift)
        # This worker's whole contribution, added in once at the end. Full
        # length because subjects of one unit share every level above the
        # innermost, and all of them share `theta`.
        # `wacc`, not `acc`: the level loop below already has a scalar `acc`,
        # and a closure assigning a name the enclosing function also has is how
        # this engine loses a gradient silently.
        wacc = _laplace_scratch_vector!(laplace, Float64, sampler.ndim, :sample_acc)
        fill!(wacc, 0.0)
        gtheta = wacc
        total = 0.0
        @inbounds begin
            for s in mine
                U = sampler.flat_unit[s]
                m = sampler.flat_member[s]
                i = laplace.units.members[U][m]
                uview = view(x, _sample_urange(sampler, U))
                offsets = laplace.units.offsets[U][m]
                _laplace_member_values!(shifted, theta, spec, Ls, uview, offsets)
                # The filter-integrated deviations' exact integral
                # (`_HYBRID_FULL`): on the hybrid objective that makes this the
                # joint with those effects integrated out; on the layer there
                # are none and the mode changes nothing. Their profile, the
                # default, would not be a density.
                loglik = _laplace_subject_value_gradient!(gsub,
                    laplace.objective.subject_objectives[i], aws, shifted, ekf,
                    _HYBRID_FULL)
                if !isfinite(loglik)
                    return false
                end
                total += loglik
                # `shifted = theta + sum_l L_l u`, so every parameter picks up
                # the subject's own gradient directly...
                for t in 1:npar
                    gtheta[t] += gsub[t]
                end
                for l in eachindex(spec.levels)
                    level = spec.levels[l]
                    k = nrandomeffects(level)
                    # The level's block of `u` has `r` entries, which is `k`
                    # only at full rank: a reduced-rank `L` is `k x r`. Looping
                    # `q` to `k` there read past `L` and wrote past the block,
                    # unchecked under `@inbounds` -- NaN loading gradients and a
                    # Julia that died a few calls later, on the SNSF pilot.
                    r = nlatent(level)
                    (k == 0 || r == 0) && continue
                    base = offsets[l]
                    L = Ls[l]
                    re = level.re_index
                    # ...the effects pick it up through `L`...
                    for q in 1:r
                        acc = 0.0
                        for p in 1:k
                            acc += L[p, q] * gsub[re[p]]
                        end
                        wacc[sampler.uoffsets[U] + base + q] += acc
                    end
                    # ...and the scale and correlation parameters pick it up a
                    # second time, through `L` depending on them. Written as
                    # explicit loops rather than `dL[l][t] * u_block` because
                    # this is the innermost loop of the whole sampler and the
                    # product would allocate a vector per parameter per subject.
                    for (t, j) in enumerate(sampler.positions[l])
                        D = dL[l][t]
                        acc = 0.0
                        for p in 1:k
                            shift = 0.0
                            for q in 1:r
                                shift += D[p, q] * x[sampler.uoffsets[U] + base + q]
                            end
                            acc += gsub[re[p]] * shift
                        end
                        gtheta[j] += acc
                    end
                end
            end
        end
        Base.@lock reduction begin
            shared_total[] += total
            @inbounds for a in 1:sampler.ndim
                gradient[a] += wacc[a]
            end
        end
        return true
    end

    _laplace_partition(run, laplace, nsub) || return -Inf
    value = prior + shared_total[]
    value += _ctsem_log_prior(laplace.objective, theta)
    _ctsem_log_prior_gradient!(view(gradient, 1:npar), laplace.objective, theta)
    return isfinite(value) ? value : -Inf
end

"""
    _sample_filter_evaluate(sampler, theta, gradient, coreset=nothing)

`_laplace_filter_evaluate` at the parameters `theta` for a sampler: the log
prior plus every unit's term, or a `coreset`'s weighted terms, with the units'
terms and, with `gradient`, the gradient. `nothing` where the point cannot be
used. Several chains may call it at once on one objective: it filters on the
pool's workspaces, one a slot, and what it records on the objective is the same
at every point.
"""
function _sample_filter_evaluate(sampler::CTSEMSampler, theta::AbstractVector,
    gradient::Bool, coreset::Union{Nothing,CTSEMCoreset}=nothing)
    laplace = sampler.laplace
    r = try
        _laplace_filter_evaluate(laplace, _laplace_extend(laplace,
            Vector{Float64}(view(theta, 1:sampler.npar))), gradient, coreset, nothing)
    catch err
        _ctsem_must_propagate(err) && rethrow()
        nothing
    end
    (r === nothing || !isfinite(r.value)) && return nothing
    (gradient && !all(isfinite, view(r.gradient, 1:sampler.npar))) && return nothing
    return r
end

"""
    _sample_filter_density!(gradient, sampler, x, coreset=nothing)

`ctsem_sample_density!` on a target with no coordinates
(`_laplace_filter_only`), over every unit or a `coreset` of them. Through the
filter's own chunk (`_laplace_filter_evaluate`), which unwinds the parameter
transforms once a chunk and batches the exponential's derivative across its
subjects, where the loop over subjects does both for each.
"""
function _sample_filter_density!(gradient::Vector{Float64}, sampler::CTSEMSampler,
    x::AbstractVector{Float64}, coreset::Union{Nothing,CTSEMCoreset}=nothing)
    r = _sample_filter_evaluate(sampler, x, true, coreset)
    if r === nothing
        fill!(gradient, 0.0)
        return -Inf
    end
    @inbounds for j in 1:sampler.npar
        gradient[j] = r.gradient[j]
    end
    return Float64(r.value)
end

"""
    _sample_states_density!(gradient, sampler, x)

`ctsem_sample_density!` where the latent states are drawn: the observations'
log density given the states, the innovations' standard normal and the prior,
which is `CTSEMJointObjective`'s density, with its gradient by forward mode a
subject (`_ctsem_joint_subject_gradient`). The subjects are divided over the
pool, several chains at once on one objective: a filter workspace belongs to
the task that uses it.
"""
function _sample_states_density!(gradient::Vector{Float64}, sampler::CTSEMSampler,
    x::AbstractVector{Float64})
    joint = _sample_states_objective(sampler)
    npar = sampler.npar
    theta = Vector{Float64}(view(x, 1:npar))
    fill!(gradient, 0.0)
    reduction = ReentrantLock()
    shared_total = Ref(0.0)
    ok = try
        _laplace_partition(sampler.laplace, length(joint.layout.zoffsets)) do mine, _w
            part = _sample_states_part!(gradient, joint, theta, x, mine)
            part === nothing && return false
            Base.@lock reduction begin
                shared_total[] += part[1]
                @inbounds for t in 1:npar
                    gradient[t] += part[2][t]
                end
            end
            return true
        end
    catch err
        _ctsem_must_propagate(err) && rethrow()
        false
    end
    value = ok ? shared_total[] + _ctsem_log_prior(joint.objective, theta) : NaN
    if !isfinite(value)
        fill!(gradient, 0.0)
        return -Inf
    end
    _ctsem_log_prior_gradient!(view(gradient, 1:npar), joint.objective, theta)
    return value
end

"""
    _sample_states_part!(gradient, joint, theta, x, mine)

One worker's share of `_sample_states_density!`: the sum of subjects `mine`'s
terms and its gradient in `theta`, with their innovations' gradients written
into `gradient`. `nothing` where a term is not finite.
"""
function _sample_states_part!(gradient::Vector{Float64}, joint::CTSEMJointObjective,
    theta::Vector{Float64}, x::AbstractVector{Float64}, mine)
    npar = length(theta)
    total, gtheta = 0.0, zeros(npar)
    for i in mine
        range = _ctsem_joint_range(joint, i)
        value, partials = _ctsem_joint_subject_gradient(joint, i, theta, view(x, range))
        (isfinite(value) && all(isfinite, partials)) || return nothing
        total += value
        @inbounds for t in 1:npar
            gtheta[t] += partials[t]
        end
        copyto!(gradient, first(range), partials, npar + 1, length(range))
    end
    return total, gtheta
end

"""
    _sample_report_states(sampler, total, point)

The mean and sd of the latent states over `total` draws, each `nlatent` by the
data's rows: `point(k)` gives draw `k` as `(theta, x)`. Empty where the states
are not drawn. The draws are divided over the pool.
"""
function _sample_report_states(sampler::CTSEMSampler, total::Int, point)
    sampler.states === nothing && return (mean=zeros(0, 0), sd=zeros(0, 0))
    joint = _sample_states_objective(sampler)
    dims = (joint.layout.nlatent, joint.layout.nrows)
    # Each worker's mean and sum of squared departures (Welford), combined by
    # count after the join.
    parts = Tuple{Int,Matrix{Float64},Matrix{Float64}}[]
    reduction = ReentrantLock()
    _laplace_partition(sampler.laplace, total) do mine, _w
        part = _states_moments(joint, dims, mine, point)
        Base.@lock reduction push!(parts, part)
        return true
    end
    centre = sum(n .* m for (n, m, _) in parts) ./ total
    squares = sum(s .+ n .* (m .- centre) .^ 2 for (n, m, s) in parts)
    return (mean=centre, sd=sqrt.(squares ./ max(total - 1, 1)))
end

"""The count, mean and sum of squared departures of the states at draws `mine`."""
function _states_moments(joint::CTSEMJointObjective, dims, mine, point)
    n, mu, ss = 0, zeros(dims), zeros(dims)
    for k in mine
        _, x = point(k)
        states = ctsem_joint_states(joint, x)
        n += 1
        @inbounds for j in eachindex(mu)
            d = states[j] - mu[j]
            mu[j] += d / n
            ss[j] += d * (states[j] - mu[j])
        end
    end
    return n, mu, ss
end

"""
    ctsem_sample_density(sampler, x)

Allocating form, for tests and for one-off checks.
"""
function ctsem_sample_density(sampler::CTSEMSampler, x::AbstractVector;
    )
    g = zeros(Float64, sampler.ndim)
    value = ctsem_sample_density!(g, sampler, collect(Float64, x);
        )
    return (value=value, gradient=g)
end

export ctsem_sample_density, ctsem_sample_density!

"""
    ctsem_sample_start(sampler, values)

An `x` holding the population parameters `values` and zero effects.

Zero is the prior mean of `u` and, after a Laplace fit, close to its posterior
mode as well -- the effects are standardised, so the modes are order one and the
chain is already in the typical set. That is the point of starting a sampler
from an optimised fit rather than from a random draw.
"""
function ctsem_sample_start(sampler::CTSEMSampler, values::AbstractVector;
    use_modes::Bool=true)
    # An entry point: the objective here is routinely a *different* one from
    # any this session has evaluated -- `ctFitUncertainty(fit, uncertainty =
    # 'sample')` on a reloaded fit builds a fresh one -- and its workspace
    # store is empty until this sizes it. The band lives on the task and the
    # store lives on the object, so arriving
    # with a band from some earlier object and no store of this one's is
    # exactly the mismatch `_laplace_check_slot` refuses.
    _laplace_ensure_pool!(sampler.laplace)
    x = zeros(Float64, sampler.ndim)
    copyto!(view(x, 1:sampler.npar), view(collect(Float64, values), 1:sampler.npar))
    use_modes || return x
    # The effects at their conditional modes rather than at zero.
    #
    # Zero is the prior mean and a defensible start, but the Laplace fit that
    # produced `values` has already solved for where each unit's effects
    # actually sit given those parameters, and that is a strictly better place
    # to begin: it is the mode of the very conditional distribution the metric's
    # effect blocks describe. Starting at zero asks the chain to travel there
    # first, through the part of warmup that is also adapting the step size.
    #
    # Guarded on length, and on nothing else -- in particular this cannot tell
    # a solved mode from an unsolved one. A `CTSEMLaplaceObjective` allocates
    # `modes` at full length and zero-filled, so an objective that has never
    # been evaluated reaches here with the guard satisfied and every effect at
    # zero. The callers solve them at the parameter vector being sampled from
    # before this is called for exactly that reason; on a fit with
    # informative per-subject records, zero effects are not a neutral start but
    # a catastrophic one, measured at a joint density of -411899 where the fit's
    # own modes give -5297.
    laplace = sampler.laplace
    @inbounds for U in 1:sampler.nunits
        mode = laplace.modes[U]
        length(mode) == sampler.udims[U] || continue
        all(isfinite, mode) || continue
        for q in eachindex(mode)
            x[sampler.uoffsets[U] + q] = mode[q]
        end
    end
    return x
end

export ctsem_sample_start
