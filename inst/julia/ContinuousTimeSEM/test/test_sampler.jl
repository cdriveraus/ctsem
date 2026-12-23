# The Hamiltonian sampler: the joint target, the trajectories, and the metric.
#
# Two kinds of test here, and the second kind is the one that earns its runtime.
#
# The gradient is checked against ForwardDiff over the whole `(theta, u)` vector,
# which is straightforward and catches a wrong chain rule immediately.
#
# The *sampler* is checked against targets whose posterior is known in closed
# form, because a wrong sampler does not error -- it returns a plausible-looking
# posterior that is quietly the wrong one. Two real bugs were found this way and
# neither would have been found any other way:
#
#   * a single candidate buffer shared across recursion depths, so a child
#     overwrote the candidate its parent was holding. On a standard normal that
#     gave posterior sd 1.03-1.10 and E[x^4] 3.7-4.9, against 1 and 3.
#   * the subtree no-U-turn check reaching one state back *outside* the subtree,
#     which breaks the reversibility argument the algorithm rests on. That gave
#     sd 0.974 on an isotropic 4-D normal.
#
# Neither shrank with ten times the draws, which is the signature to test for:
# these assertions are on moments that converge, at tolerances tight enough that
# a few percent of bias fails them.

using ForwardDiff, LinearAlgebra, Random, Statistics

# `_fresh_linear`, `_fresh_nonlinear`, `_fresh_twolevel` and `_fresh_threelevel`
# come from `laplace_fixtures.jl`, which `test_laplace.jl` also includes. Shared
# rather than rebuilt because `ekf_from_columns` parses transform strings through
# `eval`, so a rebuilt model is uniquely typed and recompiles the whole filter.
isdefined(@__MODULE__, :_LAPLACE_LINEAR_OBJECTIVE) ||
    include(joinpath(@__DIR__, "laplace_fixtures.jl"))

################################################################################
# The joint density and its gradient
################################################################################

"""The joint log density written the obvious way, for ForwardDiff to chew on."""
function _sampler_reference(sampler, x::AbstractVector{T}) where {T}
    lp = sampler.laplace
    spec = lp.spec
    theta = x[1:sampler.npar]
    Ls = ContinuousTimeSEM._laplace_popchols(theta, spec)
    total = zero(T)
    for U in 1:sampler.nunits
        range = (sampler.uoffsets[U] + 1):(sampler.uoffsets[U] + sampler.udims[U])
        u = x[range]
        for (m, i) in enumerate(lp.units.members[U])
            shifted = ContinuousTimeSEM._laplace_member_values(theta, spec, Ls, u,
                lp.units.offsets[U][m])
            total += lp.objective.subject_objectives[i](shifted)
        end
        total -= dot(u, u) / 2
    end
    return total + ContinuousTimeSEM._ctsem_log_prior(lp.objective, theta)
end

# Three subject-level effects at rank one: loadings at raw 6-8, no scales. The
# effect block has one entry for three effects, which the density's chain rule
# once looped over as three -- reading past `L` and writing past the block.
_sampler_reduced() = (ctsem_laplace_objective(_LAPLACE_LINEAR_OBJECTIVE;
    re_index=[1, 2, 5], sd_index=Int[], cor_index=Int[], sd_scale=[1.0, 1.0, 1.0],
    level_nre=[3], group=collect(1:6), level_ngroups=[6], level_rank=[1],
    load_index=[6, 7, 8]), [0.2, -0.1, 0.3, -0.2, 0.05, 0.6, 0.4, 0.3])

@testset "the joint gradient matches ForwardDiff at every level" begin
    for (label, fresh) in (("one level", _fresh_linear),
        ("nonlinear", _fresh_nonlinear), ("two levels", _fresh_twolevel),
        ("three levels", _fresh_threelevel), ("rank one", _sampler_reduced))
        laplace, values = fresh()
        sampler = ContinuousTimeSEM.ctsem_sampler(laplace, length(values))
        x = ContinuousTimeSEM.ctsem_sample_start(sampler, values)
        # Non-zero effects, or the population scale's contribution through
        # `dL * u` is multiplied by zero and the part most likely to be wrong is
        # never exercised at all.
        for a in (sampler.npar + 1):sampler.ndim
            x[a] = 0.35 * sin(1.7a)
        end
        got = ContinuousTimeSEM.ctsem_sample_density(sampler, x)
        @test got.value ≈ _sampler_reference(sampler, x) rtol = 1e-12
        @test got.gradient ≈ ForwardDiff.gradient(z -> _sampler_reference(sampler, z), x) rtol = 1e-8
    end
end

@testset "the density does not depend on how widely it is divided" begin
    # The density loop divides over *subjects*, and several subjects of one unit
    # write the same entries: every level above the innermost is shared by the
    # subjects under it, and `theta` is shared by all of them. Each worker
    # therefore accumulates privately and adds its buffer in under a lock, and
    # this is the assertion that the accumulation is actually private.
    #
    # Against the ForwardDiff reference rather than against itself, because two
    # widths of the same wrong reduction would agree. The reference knows
    # nothing about workers.
    original = ContinuousTimeSEM.ctsem_max_chunks().max_chunks
    try
        for (label, fresh) in (
            ("one unit, several subjects", _fresh_linear),
            ("two levels", _fresh_twolevel),
            ("three levels", _fresh_threelevel))
            laplace, values = fresh()
            sampler = ContinuousTimeSEM.ctsem_sampler(laplace, length(values))
            x = ContinuousTimeSEM.ctsem_sample_start(sampler, values)
            for a in (sampler.npar + 1):sampler.ndim
                x[a] = 0.35 * sin(1.7a)
            end
            reference = ForwardDiff.gradient(z -> _sampler_reference(sampler, z), x)

            ContinuousTimeSEM.ctsem_set_max_chunks!(1)
            gserial = zeros(sampler.ndim)
            vserial = ContinuousTimeSEM.ctsem_sample_density!(gserial, sampler, x)

            for width in (2, 4, 8)
                ContinuousTimeSEM.ctsem_set_max_chunks!(width)
                g = zeros(sampler.ndim)
                v = ContinuousTimeSEM.ctsem_sample_density!(g, sampler, x)
                @test v ≈ vserial rtol = 1e-12
                @test g ≈ gserial rtol = 1e-10
                @test g ≈ reference rtol = 1e-8
            end
            @test vserial ≈ _sampler_reference(sampler, x) rtol = 1e-12
            @test gserial ≈ reference rtol = 1e-8
        end
    finally
        ContinuousTimeSEM.ctsem_set_max_chunks!(original)
    end
end

@testset "chains running at once share the pool" begin
    # Chains are the items of a pool region, and each chain's density divides
    # its subjects again (`_laplace_partition`). Taking all that was idle, the
    # first chain into a density held the pool and the others ran on one
    # thread each. Each takes its share now, the pool over the chains running
    # (`_laplace_region_share`), and its density is the one it has alone.
    P = ContinuousTimeSEM
    original = P.ctsem_max_chunks().max_chunks
    pool = min(8, Threads.nthreads())
    if pool < 4
        @info "chains running at once share the pool: needs four threads, skipped"
    else
        try
            P.ctsem_set_max_chunks!(pool)
            laplace, values = _fresh_linear()
            sampler = P.ctsem_sampler(laplace, length(values))
            x = P.ctsem_sample_start(sampler, values)
            for a in (sampler.npar + 1):sampler.ndim
                x[a] = 0.35 * sin(1.7a)
            end
            alone = P.ctsem_sample_density(sampler, x)
            started = Threads.Atomic{Int}(0)
            widths = zeros(Int, 4)
            dens = Vector{Any}(undef, 4)
            ok = P._laplace_parallel(laplace, 1:4) do c
                # Every chain running before any divides its density, so that
                # each sees the others; given up after a minute.
                Threads.atomic_add!(started, 1)
                t = time()
                while started[] < 4 && time() - t < 60
                    yield()
                end
                P._laplace_partition(laplace, 1000) do mine, _w
                    _w == 1 && (widths[c] = step(mine))
                    true
                end
                dens[c] = P.ctsem_sample_density(sampler, x)
                true
            end
            @test ok
            @test started[] == 4
            @test all(w -> 1 <= w <= cld(pool, 4), widths)
            for d in dens
                @test d.value ≈ alone.value rtol = 1e-12
                @test d.gradient ≈ alone.gradient rtol = 1e-10
            end
        finally
            P.ctsem_set_max_chunks!(original)
        end
    end
end


# `CTSEMLaplaceObjective`'s inner modes are retained state, warm-started
# across calls (laplace.jl's own docstring on the struct). A sampler's chain
# on the marginal objective calls the
# objective at a different theta on every step, so unlike an optimizer's
# trajectory the calls are not merely "close together" -- a warm start
# could in principle land the inner Newton solve at the same theta from
# genuinely different starting points. The claim that this cannot happen --
# the inner problem is concave in `u`, so any warm start converges to the
# same mode -- was asserted by a docstring with no test behind it (J9's
# comment sweep, review/J9-duplicate-edge-blocks.md's Finding 4 follow-up).
# This is that test: the same theta evaluated after three different
# histories -- a nearby warm start, a warm start from far away that forces
# Newton to actually move, and a cold start directly at theta with no prior
# call at all -- must give the same value and gradient.
@testset "the inner mode does not depend on how the chain got there" begin
    theta = [0.25, -0.4, 0.1, 0.15, -0.3]

    laplace_near, _ = _fresh_nonlinear()
    near = copy(theta); near[1] += 0.05; near[3] -= 0.05
    ContinuousTimeSEM.ctsem_evaluate(laplace_near, near; gradient=false)
    from_near = ContinuousTimeSEM.ctsem_evaluate(laplace_near, theta; gradient=true)

    laplace_far, _ = _fresh_nonlinear()
    far = theta .+ [1.5, -1.2, 0.9, -1.4, 1.1]
    ContinuousTimeSEM.ctsem_evaluate(laplace_far, far; gradient=false)
    from_far = ContinuousTimeSEM.ctsem_evaluate(laplace_far, theta; gradient=true)

    laplace_cold, _ = _fresh_nonlinear()
    from_cold = ContinuousTimeSEM.ctsem_evaluate(laplace_cold, theta; gradient=true)

    @test from_near.value ≈ from_far.value atol = 1e-10
    @test from_near.value ≈ from_cold.value atol = 1e-10
    @test from_near.gradient ≈ from_far.gradient atol = 1e-9
    @test from_near.gradient ≈ from_cold.gradient atol = 1e-9

    # The retained modes themselves agree too, not just what they imply for
    # the value and gradient -- a stronger check than the density agreeing
    # by coincidence at this one point.
    for u in eachindex(laplace_near.modes)
        @test laplace_near.modes[u] ≈ laplace_far.modes[u] atol = 1e-9
        @test laplace_near.modes[u] ≈ laplace_cold.modes[u] atol = 1e-9
    end
end

# Where a chain starts is read off the Laplace object's retained per-unit
# modes -- which hold whatever its last call left there -- so a sampler solves
# them at the sampled parameter vector first (`ctsem_sample_map`). Nothing
# about a wrong one is visible: the density is finite, the gradient is finite,
# and the chain sits still at a step size of order 1e-9. Measured on a 100-subject fit whose joint density at the
# mode is -5297, a freshly built objective started a chain at -4.7e9 and one
# last evaluated at the pre-optimisation start values at -4.0e14 -- the state
# every process-parallel chain of `ctFit(sample = TRUE)` is in, since the
# worker pool is warmed before the optimisation it overlaps.
#
# So this asserts what the reference state gives, from the two states that
# reach it by ordinary use. The last assertion is what keeps it from passing
# vacuously: modes that were never solved are zeros of the right length, so
# every comparison here would agree at zero effects.
# The units' modes at `theta`, solved as `ctsem_sample_map` solves them before
# it places a start.
function _solve_modes_at!(laplace, theta)
    P = ContinuousTimeSEM
    th = P._laplace_extend(laplace, collect(Float64, theta))
    Ls = P._laplace_popchols(th, laplace.spec)
    P._laplace_ensure_pool!(laplace)
    P._laplace_parallel(laplace, 1:length(laplace.units.members)) do U
        P._laplace_solve_unit_mode!(laplace, U, th, Ls)
        return true
    end
    return nothing
end

@testset "the starting point does not depend on the objective's history" begin
    for (name, fresh, theta, distant) in (
            ("nonlinear", _fresh_nonlinear, [0.25, -0.4, 0.1, 0.15, -0.3],
                [1.5, -1.2, 0.9, -1.4, 1.1]),
            ("two levels", _fresh_twolevel,
                [0.2, -0.1, 0.3, -0.2, 0.05, -0.3, -0.15, 0.4, -0.25],
                [0.8, -0.9, 1.1, -0.7, 0.6, 0.5, 0.4, -0.6, 0.7]))
        reference, _ = fresh()
        ContinuousTimeSEM.ctsem_evaluate(reference, theta; gradient=false)
        sampler = ContinuousTimeSEM.ctsem_sampler(reference, length(theta))
        _solve_modes_at!(reference, theta)
        centre = ContinuousTimeSEM.ctsem_sample_start(sampler, theta)
        g = zeros(length(centre))
        logp = ContinuousTimeSEM.ctsem_sample_density!(g, sampler, centre)

        histories = (
            "never evaluated" => lp -> nothing,
            "evaluated far away" => lp ->
                ContinuousTimeSEM.ctsem_evaluate(lp, theta .+ distant; gradient=false))
        for (label, prepare) in histories
            other, _ = fresh()
            prepare(other)
            s = ContinuousTimeSEM.ctsem_sampler(other, length(theta))
            _solve_modes_at!(other, theta)
            x = ContinuousTimeSEM.ctsem_sample_start(s, theta)
            @test x ≈ centre atol = 1e-7
            @test ContinuousTimeSEM.ctsem_sample_density!(g, s, x) ≈ logp atol = 1e-7
        end

        # Not vacuous: the modes are somewhere, so the effects the start places
        # are not the zeros an unsolved objective would have handed back.
        @test maximum(abs, centre[(sampler.npar + 1):end]) > 0.02
    end
end

@testset "the sampled dimension is the population vector plus every effect" begin
    laplace, values = _fresh_twolevel()
    sampler = ContinuousTimeSEM.ctsem_sampler(laplace, length(values))
    @test sampler.npar == length(values)
    @test sampler.ndim == length(values) + sum(laplace.units.dims)
    # This fixture's objective has not been evaluated, and an unevaluated one
    # holds zero modes -- so zero is what the start places, their prior mean.
    # After a fit the modes are elsewhere and the start follows them there:
    # a sampler solves them at the sampled parameter vector first, which is
    # what the history test above pins.
    x = ContinuousTimeSEM.ctsem_sample_start(sampler, values)
    @test x[1:sampler.npar] == collect(Float64, values)
    @test all(iszero, x[(sampler.npar + 1):end])
end

@testset "a point that cannot be evaluated is a rejection, not an error" begin
    laplace, values = _fresh_linear()
    sampler = ContinuousTimeSEM.ctsem_sampler(laplace, length(values))
    x = ContinuousTimeSEM.ctsem_sample_start(sampler, values)

    # A leapfrog trajectory routinely steps somewhere the model cannot be
    # evaluated. Throwing there would end the chain rather than the trajectory,
    # so every such point must come back as -Inf with a finite gradient the
    # caller will discard.
    poisoned = copy(x)
    poisoned[1] = NaN
    got = ContinuousTimeSEM.ctsem_sample_density(sampler, poisoned)
    @test got.value == -Inf
    @test all(isfinite, got.gradient)

    # A population scale so large the covariance will not factorize takes the
    # same route -- outside the support, not a bug.
    scaled = copy(x)
    for level in laplace.spec.levels, j in level.sd_index
        scaled[j] = 1e6
    end
    @test isfinite(ContinuousTimeSEM.ctsem_sample_density(sampler, scaled).value) ||
        ContinuousTimeSEM.ctsem_sample_density(sampler, scaled).value == -Inf

    # Far from the data the filter degrades rather than failing, and that is
    # worth pinning: a merely terrible point must stay usable, because the
    # sampler needs its gradient to climb back out.
    distant = copy(x)
    distant[1] = 1e6
    far = ContinuousTimeSEM.ctsem_sample_density(sampler, distant)
    @test isfinite(far.value)
    @test far.value < -1e6
    @test all(isfinite, far.gradient)
end

################################################################################
# The metric
################################################################################

@testset "a metric block is never wider than the prior where the likelihood curves upward" begin
    # `_conditional_population_covariance` measures the joint curvature at the
    # modes, where a population scale direction can curve upward and cancel the
    # prior's precision; inverted as it stood, that gave raw-scale variances of
    # 35^2 and 69^2 on two bench models. The likelihood's upward part is dropped
    # and the prior is what bounds the variance.
    prec = [1.0, 1.0]
    P = Symmetric([4.0 0.0; 0.0 -0.99] .+ Diagonal(prec))   # precisions 5 and 0.01
    C = ContinuousTimeSEM._prior_bounded_covariance(P, prec)
    @test C[1, 1] ≈ 1 / 5
    @test C[2, 2] ≈ 1.0                                   # the prior's, not 1 / 0.01
    # A likelihood that curves down in every direction: nothing changes.
    P2 = Symmetric([3.0 0.5; 0.5 2.0])
    @test ContinuousTimeSEM._prior_bounded_covariance(P2, [0.5, 0.5]) ≈
        ContinuousTimeSEM._bounded_inverse(P2)
    # No prior: the plain bounded inverse.
    @test ContinuousTimeSEM._prior_bounded_covariance(P, zeros(2)) ≈
        ContinuousTimeSEM._bounded_inverse(P)
end

@testset "momentum drawn from the metric has the metric's inverse covariance" begin
    # Sigma is the *inverse* mass matrix, so momentum has covariance Sigma^-1.
    # Getting this backwards is an easy slip that leaves the sampler correct but
    # catastrophically slow, so it is asserted rather than assumed.
    S = [4.0 1.2; 1.2 1.0]
    metric = ContinuousTimeSEM._metric_from_covariances([1:2], [copy(S)])
    rng = Random.Xoshiro(3)
    p = zeros(2)
    draws = Matrix{Float64}(undef, 2, 200_000)
    for t in axes(draws, 2)
        ContinuousTimeSEM._metric_momentum!(p, metric, rng)
        draws[:, t] = p
    end
    @test cov(draws; dims=2) ≈ inv(S) rtol = 0.03

    # And the velocity is Sigma * p, with the kinetic energy sharing its work.
    v = zeros(2); scratch = zeros(2); q = [0.7, -0.3]
    kinetic = ContinuousTimeSEM._metric_velocity!(v, metric, q, scratch)
    @test v ≈ S * q
    @test kinetic ≈ dot(q, S * q) / 2
end

################################################################################
# The sampler, against posteriors that are known exactly
################################################################################

"""Run the sampler over a plain log density, outside the ctsem model."""
function _sample_target(logdensity!, ndim, metric; ndraws=20_000, nwarmup=500,
    seed=1, maxdepth=10)
    rng = Random.Xoshiro(seed)
    ws = ContinuousTimeSEM._NUTSWorkspace(ndim, maxdepth)
    x = zeros(ndim); g = zeros(ndim)
    logp = logdensity!(g, x)
    eps = ContinuousTimeSEM._init_stepsize(logdensity!, metric, rng, x, g, logp, ws)
    da = ContinuousTimeSEM._DualAverage(eps, 0.8)
    for _ in 1:nwarmup
        step = ContinuousTimeSEM._nuts_transition!(ws, logdensity!, metric, rng,
            x, g, logp, eps, maxdepth, 1000.0)
        logp = step.logp
        eps = ContinuousTimeSEM._dual_update!(da, step.accept)
    end
    eps = ContinuousTimeSEM._dual_final(da)
    draws = Matrix{Float64}(undef, ndim, ndraws)
    divergent = 0
    for t in 1:ndraws
        step = ContinuousTimeSEM._nuts_transition!(ws, logdensity!, metric, rng,
            x, g, logp, eps, maxdepth, 1000.0)
        logp = step.logp
        divergent += step.divergent
        draws[:, t] = x
    end
    return draws, divergent
end

################################################################################
# WALNUTS in the kept draws (`_walnuts_leaf!`)
################################################################################

# Neal's funnel: v ~ N(0, s^2), and d coordinates N(0, exp(v)) given v. The
# step a chain needs falls as exp(v / 2), so a step tuned where the chain warms
# up is too long in the neck.
struct _WalnutsFunnel
    s::Float64
end
function (f::_WalnutsFunnel)(g::Vector{Float64}, x::Vector{Float64})
    v = x[1]
    d = length(x) - 1
    ev = exp(-v)
    ss = 0.0
    @inbounds for i in 2:length(x)
        ss += x[i]^2
        g[i] = -x[i] * ev
    end
    g[1] = -v / f.s^2 - d / 2 + ss * ev / 2
    return -v^2 / (2 * f.s^2) - d * v / 2 - ss * ev / 2
end

mutable struct _WalnutsCount{F}
    f::F
    n::Int
end
(c::_WalnutsCount)(g, x) = (c.n += 1; c.f(g, x))

"""A chain warmed up by plain NUTS's dual averaging towards 0.8, then its kept
draws through the engine's own loop (`_sample_draws!`), under WALNUTS at
`delta` where `on`."""
function _walnuts_chain(logdensity!, ndim; on=true, delta=1.0, ndraws=4000,
    nwarmup=300, seed=1, maxdepth=10, x0=zeros(ndim))
    P = ContinuousTimeSEM
    metric = P.ctsem_identity_metric(ndim)
    rng = Random.Xoshiro(seed)
    ws = P._NUTSWorkspace(ndim, maxdepth)
    x = copy(x0); g = zeros(ndim)
    logp = logdensity!(g, x)
    eps = P._init_stepsize(logdensity!, metric, rng, x, g, logp, ws)
    da = P._DualAverage(eps, 0.8)
    for _ in 1:nwarmup
        step = P._nuts_transition!(ws, logdensity!, metric, rng, x, g, logp, eps,
            maxdepth, 1000.0)
        logp = step.logp
        eps = P._dual_update!(da, step.accept)
    end
    previous = P.ctsem_set_walnuts!(on; delta=delta)
    try
        return P._sample_draws!(logdensity!, ws, rng, x, g, logp, P._dual_final(da), metric,
            ndraws, maxdepth, 1000.0, P._ChainReport(), P.CTSEMCallback(nothing))
    finally
        P.ctsem_set_walnuts!(previous.on; delta=previous.delta,
            halvings=previous.halvings)
    end
end

@testset "WALNUTS where no macro step needs halving is NUTS draw for draw" begin
    # With a tolerance no energy reaches every macro step is one leapfrog step
    # and every weight NUTS's.
    f = _WalnutsFunnel(1.0)
    a = _WalnutsCount(f, 0)
    plain = _walnuts_chain(a, 11; on=false, ndraws=1000, seed=7)
    b = _WalnutsCount(f, 0)
    walnuts = _walnuts_chain(b, 11; delta=1e6, ndraws=1000, seed=7)
    @test plain.draws == walnuts.draws
    @test a.n == b.n
    @test all(==(0), walnuts.halvings)
    @test all(==(0), plain.halvings)
end

@testset "WALNUTS keeps the funnel's moments where nearly every macro step halves" begin
    # A tolerance of 0.01 nats halves the macro step in all but a few draws and
    # gives many states zero weight: the draws must still be the funnel's. Over
    # four sets of 240,000 draws the sd of v was 0.995-1.006 and its mass below
    # -2 0.0210-0.0231 (truth 1 and 0.0228); plain NUTS 0.995-1.011 and
    # 0.0215-0.0244.
    f = _WalnutsFunnel(1.0)
    v = Float64[]
    halved = 0
    n = 0
    for r in 1:60
        res = _walnuts_chain(f, 11; delta=0.01, ndraws=4000, seed=r)
        append!(v, res.draws[1, :])
        halved += count(>(0), res.halvings)
        n += 4000
    end
    @test halved / n > 0.95
    @test mean(v) ≈ 0 atol = 0.03
    @test std(v) ≈ 1 atol = 0.02
    @test count(<(-2), v) / n ≈ 0.0228 atol = 0.004
end

@testset "WALNUTS samples a standard normal" begin
    f = (g, x) -> (g .= .-x; -sum(abs2, x) / 2)
    res = _walnuts_chain(f, 10; delta=1.0, ndraws=5000, seed=3)
    @test std(vec(res.draws)) ≈ 1 rtol = 0.03
    @test mean(vec(res.draws) .^ 4) ≈ 3 atol = 0.2
end

@testset "WALNUTS samples a half normal up to its edge" begin
    # Past the edge the density is zero: a macro step that leaves it halves
    # until its micro steps stay inside, or ends the tree there.
    hn = (g, x) -> x[1] < 0 ? (g[1] = 0.0; -Inf) : (g[1] = -x[1]; -x[1]^2 / 2)
    res = _walnuts_chain(hn, 1; delta=1.0, ndraws=5000, seed=5, x0=[0.5])
    @test mean(res.draws) ≈ sqrt(2 / pi) atol = 0.04
    @test std(res.draws) ≈ sqrt(1 - 2 / pi) atol = 0.04
    @test any(>(0), res.halvings)
end

@testset "a standard normal is sampled with the right moments" begin
    ld! = function (g, x)
        g[1] = -x[1]
        return -x[1]^2 / 2
    end
    draws, divergent = _sample_target(ld!, 1, ContinuousTimeSEM.ctsem_identity_metric(1);
        ndraws=60_000, seed=4)
    x = vec(draws)
    @test divergent == 0
    @test mean(x) ≈ 0 atol = 0.02
    # The buffer-aliasing bug gave 1.03-1.10 here and did not shrink with more
    # draws, so 1.5% is a real assertion and not a formality.
    @test std(x) ≈ 1 rtol = 0.015
    @test mean(x .^ 4) ≈ 3 rtol = 0.05
    @test quantile(x, 0.975) ≈ 1.96 atol = 0.05
end

# A transition says whether its divergence lay past a bound the density can
# place (`_divergence_at_bound`), and only then: a standard normal with a
# cubic wall past 1, stepped far too coarsely, diverges at the wall alone. The
# same density as a plain function places nothing.
struct _BoundWallTarget end
function (t::_BoundWallTarget)(g, x)
    over = max(x[1] - 1, 0.0)
    g[1] = -x[1] - 3000 * over^2
    return -x[1]^2 / 2 - 1000 * over^3
end
ContinuousTimeSEM._divergence_at_bound(::_BoundWallTarget, x::AbstractVector) = x[1] > 1

function _bound_wall_steps(logdensity!; n=2000, eps=0.9, seed=11)
    rng = Random.Xoshiro(seed)
    ws = ContinuousTimeSEM._NUTSWorkspace(1, 6)
    metric = ContinuousTimeSEM.ctsem_identity_metric(1)
    x = [0.5]; g = zeros(1)
    logp = logdensity!(g, x)
    divergent = 0; bound = 0; bound_alone = 0
    for _ in 1:n
        step = ContinuousTimeSEM._nuts_transition!(ws, logdensity!, metric, rng,
            x, g, logp, eps, 6, 1000.0)
        logp = step.logp
        divergent += step.divergent
        bound += step.bound
        bound_alone += step.bound && !step.divergent
    end
    return (divergent=divergent, bound=bound, bound_alone=bound_alone)
end

@testset "a divergence past a bound the density places is said to be there" begin
    wall = _BoundWallTarget()
    placed = _bound_wall_steps(wall)
    # Coarse steps on a normal are stable; only the wall makes them diverge,
    # and each time it does the transition says it was past the bound.
    @test placed.divergent > 0
    @test placed.bound == placed.divergent
    @test placed.bound_alone == 0
    # The same density as a plain function places nothing: every divergence
    # keeps its ordinary meaning.
    plain = _bound_wall_steps((g, x) -> wall(g, x))
    @test plain.divergent > 0
    @test plain.bound == 0
end

@testset "an isotropic normal is sampled with the right scale in four dimensions" begin
    # Four dimensions specifically: the subtree U-turn bug was worst here,
    # giving sd 0.974 where one dimension gave 0.999 and sixteen gave 1.000.
    ld! = function (g, x)
        g .= .-x
        return -dot(x, x) / 2
    end
    draws, divergent = _sample_target(ld!, 4, ContinuousTimeSEM.ctsem_identity_metric(4);
        ndraws=60_000, seed=6)
    @test divergent == 0
    for j in 1:4
        @test std(view(draws, j, :)) ≈ 1 rtol = 0.02
        @test mean(view(draws, j, :)) ≈ 0 atol = 0.03
    end
end

@testset "a correlated normal is sampled with the right covariance" begin
    S = [1.0 0.8 0.3; 0.8 1.5 -0.2; 0.3 -0.2 0.6]
    P = inv(S)
    ld! = function (g, x)
        mul!(g, P, x)
        g .= .-g
        return -dot(x, P * x) / 2
    end
    # One dense block: the block metric must reproduce the target exactly when
    # it is handed the answer.
    metric = ContinuousTimeSEM._metric_from_covariances([1:3], [copy(S)])
    draws, divergent = _sample_target(ld!, 3, metric; ndraws=40_000, seed=8)
    @test divergent == 0
    @test cov(draws; dims=2) ≈ S rtol = 0.06
end

@testset "closed-form targets stay this close at four times the draws" begin
    # The three tests above run each target at one draw count, so a small,
    # persistent bias close to their tolerance would pass unnoticed -- this
    # file's own header comment names the diagnostic ("neither shrank with ten
    # times the draws") without automating it. A consistent estimator's error
    # falls as 1/sqrt(N); a bias does not. Rather than compare two random
    # draws against each other, which is itself noisy enough to flip sign
    # target to target (measured, on this exact setup: the correlated case's
    # covariance error went *up* from 40k to 160k draws by chance, on a error
    # an order of magnitude under either tolerance), each target here is run
    # once more at four times its draw count and checked against half the
    # tolerance the smaller-draw-count test above uses -- half being what
    # 1/sqrt(4) predicts for noise, and tight enough that a bias sitting near
    # the original tolerance has no room left to hide in.
    ld1! = function (g, x)
        g[1] = -x[1]
        return -x[1]^2 / 2
    end
    draws1, divergent1 = _sample_target(ld1!, 1,
        ContinuousTimeSEM.ctsem_identity_metric(1); ndraws=240_000, seed=4)
    x = vec(draws1)
    @test divergent1 == 0
    @test mean(x) ≈ 0 atol = 0.01
    @test std(x) ≈ 1 rtol = 0.0075
    @test mean(x .^ 4) ≈ 3 rtol = 0.025
    @test quantile(x, 0.975) ≈ 1.96 atol = 0.025

    ld4! = function (g, x)
        g .= .-x
        return -dot(x, x) / 2
    end
    draws4, divergent4 = _sample_target(ld4!, 4,
        ContinuousTimeSEM.ctsem_identity_metric(4); ndraws=240_000, seed=6)
    @test divergent4 == 0
    for j in 1:4
        @test std(view(draws4, j, :)) ≈ 1 rtol = 0.01
        @test mean(view(draws4, j, :)) ≈ 0 atol = 0.015
    end

    S = [1.0 0.8 0.3; 0.8 1.5 -0.2; 0.3 -0.2 0.6]
    P = inv(S)
    ld3! = function (g, x)
        mul!(g, P, x)
        g .= .-g
        return -dot(x, P * x) / 2
    end
    metric3 = ContinuousTimeSEM._metric_from_covariances([1:3], [copy(S)])
    draws3, divergent3 = _sample_target(ld3!, 3, metric3; ndraws=160_000, seed=8)
    @test divergent3 == 0
    @test cov(draws3; dims=2) ≈ S rtol = 0.03
end

################################################################################
# Diagnostics
################################################################################

@testset "R-hat and ESS say what they should on draws with known behaviour" begin
    rng = Random.Xoshiro(12)
    # Independent draws from one distribution: R-hat at 1, ESS near the count.
    agreeing = randn(rng, 1, 4000)
    diagnostics = ctsem_sample_diagnostics(agreeing, 4)
    @test diagnostics.rhat[1] < 1.02
    @test diagnostics.ess[1] > 1000

    # Chains centred somewhere different each: R-hat must notice.
    disagreeing = randn(rng, 1, 4000)
    for c in 1:4, t in 1:1000
        disagreeing[1, (c - 1) * 1000 + t] += 3.0 * c
    end
    @test ctsem_sample_diagnostics(disagreeing, 4).rhat[1] > 1.5

    # A slowly mixing chain has fewer effective draws than draws.
    correlated = zeros(1, 4000)
    for c in 1:4
        value = 0.0
        for t in 1:1000
            value = 0.95 * value + sqrt(1 - 0.95^2) * randn(rng)
            correlated[1, (c - 1) * 1000 + t] = value
        end
    end
    @test ctsem_sample_diagnostics(correlated, 4).ess[1] < 1000
end

@testset "R-hat sees chains that differ in spread, tail size sees a missed tail" begin
    rng = Random.Xoshiro(21)
    # Same centre, one chain three times as wide: the chains agree on location
    # and not on spread, which only the folded R-hat measures.
    spread = randn(rng, 1, 4000)
    spread[1, 1:1000] .*= 3.0
    @test ctsem_sample_diagnostics(spread, 4).rhat[1] > 1.05

    # Independent draws: tail size near the count, like bulk size.
    iid = randn(rng, 1, 8000)
    d = ctsem_sample_diagnostics(iid, 4)
    @test d.ess_tail[1] > 2000
    @test d.ess[1] > 2000

    # The lower tail visited in one burst: 100 consecutive draws of one chain,
    # every one in the lower 5% of the distribution -- inside its range, all on
    # one side -- the shape gN3's study-level standard deviation had. The
    # chains agree in location and spread well enough for R-hat, and the bulk
    # size stays in the thousands; the 5% point rests on that one burst, and
    # only the tail size says so (measured: bulk 1509-2048, tail 410-658,
    # R-hat 1.002-1.003 over three draws of this construction, since the ESS
    # pairing was corrected on 2026-10-07; the bulk read 2700-5000 before).
    burst = randn(rng, 1, 8000)
    k = 0
    while k < 100
        z = randn(rng)
        z < -1.645 || continue
        k += 1
        burst[1, 500 + k] = z
    end
    b = ctsem_sample_diagnostics(burst, 4)
    @test b.rhat[1] < 1.01
    @test b.ess[1] > 1200
    @test b.ess_tail[1] < b.ess[1] / 3
    @test b.ess_tail[1] < 1000
end

@testset "diagnostics over chains of different lengths" begin
    CT = ContinuousTimeSEM
    # The equal-length formulas as they stood before chains could differ in
    # length (Stan's, unweighted), kept here as the reference: the weighted
    # ones must reduce to them exactly when every chain is the same length.
    function ref_split_rhat(chains)
        ndraws, nchains = size(chains)
        half = div(ndraws, 2)
        pieces = Vector{Vector{Float64}}()
        for c in 1:nchains
            push!(pieces, chains[1:half, c])
            push!(pieces, chains[(ndraws - half + 1):ndraws, c])
        end
        m = length(pieces)
        means = [sum(p) / half for p in pieces]
        vars = [sum(abs2, p .- means[j]) / (half - 1) for (j, p) in enumerate(pieces)]
        W = sum(vars) / m
        grand = sum(means) / m
        B = half * sum(abs2, means .- grand) / (m - 1)
        sqrt((((half - 1) / half) * W + B / half) / W)
    end
    function ref_ess(chains)
        ndraws, nchains = size(chains)
        means = [sum(chains[:, c]) / ndraws for c in 1:nchains]
        vars = [sum(abs2, chains[:, c] .- means[c]) / (ndraws - 1) for c in 1:nchains]
        W = sum(vars) / nchains
        grand = sum(means) / nchains
        B = ndraws * sum(abs2, means .- grand) / (nchains - 1)
        varplus = ((ndraws - 1) / ndraws) * W + B / ndraws
        corr(t) = 1 - (W - sum(sum((chains[i, c] - means[c]) *
            (chains[i + t, c] - means[c]) for i in 1:(ndraws - t)) / ndraws
            for c in 1:nchains) / nchains) / varplus
        pairs = Float64[]
        t = 0
        while t + 1 <= min(ndraws - 2, 1000)
            pair = corr(t) + corr(t + 1)
            pair <= 0 && break
            push!(pairs, pair)
            t += 2
        end
        for i in 2:length(pairs)
            pairs[i] = min(pairs[i], pairs[i - 1])
        end
        nchains * ndraws / max(1.0, -1.0 + 2 * sum(pairs))
    end
    rng = Random.Xoshiro(31)
    x = zeros(500, 4)
    for c in 1:4
        v = 0.0
        for t in 1:500
            v = 0.7 * v + randn(rng)
            x[t, c] = v + 0.1 * c
        end
    end
    @test CT._split_rhat(x) ≈ ref_split_rhat(x) rtol = 1e-12
    @test CT._ess(x) ≈ ref_ess(x) rtol = 1e-12
    z = CT._rank_normalise(x)
    d = ctsem_sample_diagnostics(reshape(vec(x), 1, :), 4)
    @test d.ess[1] ≈ ref_ess(z) rtol = 1e-12
    @test d == ctsem_sample_diagnostics(reshape(vec(x), 1, :), fill(500, 4))

    # AR(1) chains started in their stationary distribution, of four different
    # lengths: the effective size of their mean is known in closed form,
    # N (1 - phi) / (1 + phi), and the chains agree.
    phi = 0.6
    lengths = [800, 2000, 400, 1200]
    ar = Float64[]
    for n in lengths
        v = randn(rng)
        for t in 1:n
            v = phi * v + sqrt(1 - phi^2) * randn(rng)
            push!(ar, v)
        end
    end
    truth = sum(lengths) * (1 - phi) / (1 + phi)
    d = ctsem_sample_diagnostics(reshape(ar, 1, :), lengths)
    @test 0.8 * truth < d.ess[1] < 1.25 * truth
    @test d.rhat[1] < 1.02
    @test isfinite(d.ess_tail[1])

    # Equal lengths, and the closed form again: the pairing from lag 0 is what
    # gets this right; from lag 1 it read about twice the truth.
    equal = Float64[]
    for c in 1:4
        v = randn(rng)
        for t in 1:1100
            v = phi * v + sqrt(1 - phi^2) * randn(rng)
            push!(equal, v)
        end
    end
    e = ctsem_sample_diagnostics(reshape(equal, 1, :), 4)
    @test 0.8 * truth < e.ess[1] < 1.25 * truth

    # One chain somewhere else: R-hat sees it whatever the lengths. Its weight
    # is its length, as in a one-way analysis of variance with unequal groups,
    # so the shortest chain shifted three standard deviations reads lower than
    # the same shift on an equal-length chain would, and still far above 1.01.
    shifted = copy(ar)
    shifted[(sum(lengths[1:2]) + 1):sum(lengths[1:3])] .+= 3.0
    @test ctsem_sample_diagnostics(reshape(shifted, 1, :), lengths).rhat[1] > 1.1

    # A chain shorter than the lags the sequence reaches stops contributing
    # to them rather than ending the sequence early.
    slow = Float64[]
    for n in (60, 4000)
        v = randn(rng)
        for t in 1:n
            v = 0.95 * v + sqrt(1 - 0.95^2) * randn(rng)
            push!(slow, v)
        end
    end
    s = ctsem_sample_diagnostics(reshape(slow, 1, :), [60, 4000])
    @test isfinite(s.ess[1])
    @test s.ess[1] < 4060 * 0.05 / 1.95 * 1.5

    @test_throws DimensionMismatch ctsem_sample_diagnostics(reshape(ar, 1, :), [800, 10])

    # The stopping rule over chains of different lengths: their mean is the
    # draws per chain the budget counts, and the answer is a whole number.
    v = ctsem_sample_verdict(reshape(ar, 1, :), lengths; ndraws=100,
        min_ess=1e5, max_draws=4000)
    @test v.wanted isa Int
    @test v.wanted > 0
    @test !v.met
    full = ctsem_sample_verdict(reshape(ar, 1, :), lengths; ndraws=100,
        min_ess=1e5, max_draws=1100)
    @test full.budget
    @test full.wanted == 0
    # A batch is at least a twentieth of the run so far: a check reads every
    # draw. R-hat alone is short here, for which the rule asks its fewest.
    long = ctsem_sample_verdict(reshape(ar, 1, :), lengths; ndraws=20,
        min_ess=1, rhat_target=0, max_draws=10_000)
    @test long.wanted == floor(Int, sum(lengths) / length(lengths) / 20) > 5
end

@testset "the adaptation schedule brackets its windows the way Stan does" begin
    # Too short for a window: the Laplace metric is used as it stands, which is
    # a reasonable mode here rather than a degenerate one.
    @test isempty(ContinuousTimeSEM._adapt_windows(100))
    windows = ContinuousTimeSEM._adapt_windows(1000)
    @test !isempty(windows)
    @test first(windows) > 75            # after the opening buffer
    @test last(windows) == 1000 - 50     # and before the closing one
    @test issorted(windows)
end

################################################################################
# End to end
################################################################################

@testset "a model samples end to end and reports its diagnostics" begin
    laplace, values = _fresh_linear()
    out = ContinuousTimeSEM.ctsem_sample_map(laplace, values; nchains=2,
        nwarmup=120, ndraws=120, seed=5, maxdepth=7, fixed=true)
    @test size(out.draws) == (length(values), 2 * 120)
    @test out.npar == length(values)
    @test out.ndim > out.npar
    @test !out.saved_effects
    # Natural deviations; a full-rank level's are as many as its coordinates.
    ndev = last(ContinuousTimeSEM._laplace_deviation_offsets(laplace))
    @test ndev == out.ndim - out.npar
    @test length(out.effect_mean) == ndev
    @test length(out.effect_sd) == ndev
    @test all(isfinite, out.draws)
    @test length(out.rhat) == out.npar
    @test length(out.stepsize) == 2
    @test all(>(0), out.stepsize)
    @test out.ndivergent >= 0

    # The effects are kept when asked for, and then the draws carry them.
    with = ContinuousTimeSEM.ctsem_sample_map(laplace, values; nchains=1,
        nwarmup=60, ndraws=60, seed=5, maxdepth=7, save_effects=true, fixed=true)
    @test size(with.draws, 1) == with.npar + ndev
    @test with.saved_effects
end
