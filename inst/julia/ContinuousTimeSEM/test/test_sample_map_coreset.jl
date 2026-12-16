# NUTS through the map on a coreset of the units (sample_map_coreset.jl),
# where the parameters are all that is sampled, and tempered SMC there, which
# hands its particles and their coreset over to it (sample_smc_joint.jl).
#
# Two posteriors are known without a sampler. With only means free, the log
# likelihood of a linear model is quadratic in them and the prior is normal, so
# the posterior is the normal whose mean and covariance one gradient and one
# Hessian give. With a mean and a diffusion sd free it is skewed, and a grid
# over the two parameters integrates it. A draw on a coreset is tested against
# the full density at its endpoint, so a wrong test, a Jacobian left in one
# density and not in the other, or a chain reading another's scratch moves the
# draws off both.

using LinearAlgebra, Random, Statistics

isdefined(@__MODULE__, :_laplace_test_data) || include("laplace_fixtures.jl")

# The linear model over `nsubjects` people with the named cells free, its data
# simulated from itself at `x`: people who differ by chance alone.
function _coreset_map_objective(free::Dict, npar::Int, nsubjects::Int; seed::Int=21)
    rng = Random.Xoshiro(seed)
    drift, cint, diffusion, mean, merr, t0sd = -0.5, 0.2, 0.5, 0.3, 0.4, 0.6
    starts = Int[]; times = Float64[]; y = Float64[]
    for s in 1:nsubjects
        push!(starts, length(y) + 1)
        state = t0sd * randn(rng)
        t = 0.0
        for k in 1:(4 + s % 3)
            if k > 1
                dt = 0.3 + 0.4 * rand(rng)
                a = exp(drift * dt)
                state = a * state + cint * (a - 1) / drift +
                    diffusion * sqrt((a^2 - 1) / (2drift)) * randn(rng)
                t += dt
            end
            push!(times, t)
            push!(y, state + mean + merr * randn(rng))
        end
    end
    df = _laplace_test_dataframe(drift=[drift;;], jax=[drift;;], cint=[cint;;],
        diffusion=[diffusion;;], lambda=[1.0;;], jy=[1.0;;], manifestmeans=[mean;;],
        manifestvar=[merr;;], t0var=[t0sd;;], t0means=[0.0;;], free=free)
    return ctsem_laplace_objective(ctsem_objective(ekf_from_data_frame(df), starts, times,
        reshape(y, 1, :); prior_index=collect(1:npar), prior_scale=ones(npar)))
end

# A climb to the mode, and the Hessian there.
function _coreset_map_mode(laplace, x0::Vector{Float64})
    x = copy(x0)
    for _ in 1:20
        g = ctsem_evaluate(laplace, x; gradient=true).gradient
        x .-= ctsem_hessian(laplace, x) \ g
        norm(g) < 1e-8 && break
    end
    return x, ctsem_hessian(laplace, x)
end

# The two ways the runner is used: the map learnt over windows, and nothing
# learnt, where each chain fits its own coreset as it warms up.
const _CORESET_MAP_RUNS = (
    learnt=(;),
    nothing_learnt=(windows=Int[], nwarmup=200, theta_map=false, unit_scale=false,
        unit_functions=false, keep_learning=false))

const _CORESET_MAP_NORMAL = _coreset_map_objective(Dict(
    (:T0MEANS, 1, 1) => (1, "param[1]"), (:CINT, 1, 1) => (2, "param[2]"),
    (:MANIFESTMEANS, 1, 1) => (3, "param[3]")), 3, 150)
const _CORESET_MAP_SKEWED = _coreset_map_objective(Dict(
    (:DIFFUSION, 1, 1) => (1, "exp(param[1])"),
    (:MANIFESTMEANS, 1, 1) => (2, "param[2]")), 2, 60)

@testset "the map's density on a coreset is the units' weighted sum through the map" begin
    P = ContinuousTimeSEM
    laplace = _CORESET_MAP_SKEWED
    x, H = _coreset_map_mode(laplace, [-0.7, 0.3])
    s = P.ctsem_sampler(laplace, 2)
    m, _ = P._jmap_build(s, x, inv(Symmetric(-H)))
    d = P.CTSEMJointMapDensity(m, Threads.Atomic{Int}(0))
    n = length(laplace.units.members)
    rng = Random.Xoshiro(2)
    w = randn(rng, 2)
    g = zeros(2); gc = zeros(2)
    full = d(g, w)
    # Every unit at weight one is the full density, and the value the endpoint
    # test asks for is the one the gradient came with.
    every = P.CTSEMCoreset(collect(1:n), ones(n))
    @test P._coreset_density!(d, every, gc, w) ≈ full rtol = 1e-12
    @test gc ≈ g rtol = 1e-9
    @test P._marginal_value(d, :adjoint, w) ≈ full rtol = 1e-12
    # A coreset's gradient is its own value's, the log Jacobian included.
    coreset = P.CTSEMCoreset([3, 17, 41], [20.0, 9.0, 31.0])
    value = P._coreset_density!(d, coreset, gc, w)
    h = 1e-5
    fd = map(1:2) do j
        up = copy(w); up[j] += h
        down = copy(w); down[j] -= h
        (P._coreset_density!(d, coreset, g, up) - P._coreset_density!(d, coreset, g, down)) / 2h
    end
    @test gc ≈ fd rtol = 1e-6
    # Both densities carry the same Jacobian, so their difference is the
    # difference of the units' sums.
    terms = P._smc_unit_terms(d, reshape(w, 2, 1))
    @test value - full ≈ sum(coreset.weights .* terms.terms[coreset.units, 1]) -
        terms.total[1] rtol = 1e-8
    @test P._smc_coreset_capable(d)
end

@testset "NUTS through the map on a coreset draws a posterior that is exactly normal" begin
    P = ContinuousTimeSEM
    laplace = _CORESET_MAP_NORMAL
    m, H = _coreset_map_mode(laplace, zeros(3))
    sd = sqrt.(diag(inv(Symmetric(-H))))
    R = inv(Symmetric(-H)) ./ (sd * sd')
    for (name, settings) in pairs(_CORESET_MAP_RUNS)
        run = P.ctsem_sample_map(laplace, m; hessian=H, nchains=4, ndraws=1000,
            min_ess=1500.0, max_draws=4000, seed=5, settings...)
        # On a coreset, and cheaper for it, with most of its moves accepted.
        @test run.coreset
        @test all(0 .< run.coreset_size .< 150)
        @test !any(run.coreset_abandoned)
        @test all(run.coreset_accepted ./ run.coreset_proposed .> 0.5)
        @test run.map.full_gradients < run.map.gradients / 3
        @test run.nunits == 150
        X = run.draws
        @test all(abs.(vec(mean(X; dims=2)) .- m) ./ (sd ./ sqrt.(run.ess)) .< 4)
        @test all(0.93 .< vec(std(X; dims=2)) ./ sd .< 1.07)
        @test maximum(abs.(cor(X; dims=2) .- R)) < 0.1
    end
end

# The skewed posterior's first parameter on a grid: its mean, sd and the point
# below which a share `q` of it lies. A smooth density's sums over an even grid
# that reaches past its tails are exact to far below the draws' error.
function _coreset_map_grid(laplace, x, H)
    sd = sqrt.(diag(inv(Symmetric(-H))))
    a = range(x[1] - 9sd[1], x[1] + 6sd[1]; length=121)
    b = range(x[2] - 6sd[2], x[2] + 6sd[2]; length=61)
    v = [ctsem_evaluate(laplace, [p, q]).value for p in a, q in b]
    w = exp.(v .- maximum(v))
    w ./= sum(w)
    pa = vec(sum(w; dims=2))
    ma = sum(pa .* a)
    sa = sqrt(sum(pa .* (a .- ma) .^ 2))
    # A point's lower probability: the grid's density summed below it, the cell
    # it falls in by halves.
    lower = cumsum(pa) .- pa ./ 2
    point(q) = (i = searchsortedlast(lower, q);
        a[i] + (q - lower[i]) / (lower[i + 1] - lower[i]) * step(a))
    return (mean=ma, sd=sa, skew=sum(pa .* ((a .- ma) ./ sa) .^ 3), point=point)
end

# The draws' first parameter against it.
function _coreset_map_against(run, grid)
    y = run.draws[1, :]
    @test abs(mean(y) - grid.mean) / (grid.sd / sqrt(run.ess[1])) < 4
    @test 0.94 < std(y) / grid.sd < 1.06
    # Monte Carlo errors at an effective 3000 draws: 0.002 and 0.004.
    for (q, error) in ((0.01, 0.002), (0.05, 0.004), (0.95, 0.004), (0.99, 0.002))
        @test abs(mean(y .<= grid.point(q)) - q) < 4error
    end
end

@testset "NUTS through the map on a coreset draws a skewed posterior, tails and all" begin
    P = ContinuousTimeSEM
    laplace = _CORESET_MAP_SKEWED
    x, H = _coreset_map_mode(laplace, [-0.7, 0.3])
    grid = _coreset_map_grid(laplace, x, H)
    @test grid.skew < -0.1
    for (name, settings) in pairs(_CORESET_MAP_RUNS)
        run = P.ctsem_sample_map(laplace, x; hessian=H, nchains=4, ndraws=2000,
            min_ess=3000.0, max_draws=6000, seed=9, settings...)
        @test run.coreset && all(run.coreset_size .> 0)
        _coreset_map_against(run, grid)
    end
end

@testset "tempered SMC of the parameters alone hands its cloud and its coreset over" begin
    P = ContinuousTimeSEM
    laplace = _CORESET_MAP_SKEWED
    x, H = _coreset_map_mode(laplace, [-0.7, 0.3])
    sd = sqrt.(diag(inv(Symmetric(-H))))
    grid = _coreset_map_grid(laplace, x, H)
    # From a start a posterior sd off in each parameter and half as wide, so
    # that the stages have something to do.
    run = P.ctsem_sample_smc(laplace, x .+ sd; hessian=H, widen=0.5, nparticles=100,
        nmoves=2, joint=true, nchains=4, ndraws=2000, min_ess=3000.0, max_draws=6000, seed=9)
    @test run.sampler == "smc" && run.smc_target == "joint"
    @test run.stage_beta[end] == 1.0
    @test run.joint.coordinates == 0
    # The stages moved on coresets, and so did the chains.
    @test any(run.stage_coreset_size .> 0)
    @test run.coreset && all(run.coreset_size .> 0) && run.nunits == 60
    @test run.nchains == 4
    @test maximum(run.rhat) < 1.01
    @test run.joint.gradients ≈ run.joint.tempering + run.map.full_gradients
    @test run.map.full_gradients < run.map.gradients
    _coreset_map_against(run, grid)
    # The states a coreset's moves leave owe a weight, and those the chains
    # start from and the map learns from are resampled by it: where all of it
    # is on one state, that is the state every chain starts from.
    s = P.ctsem_sampler(laplace, 2)
    t = P._smc_joint_target(laplace, x, H, 1.0, 2, true, true, 100, nothing, false)
    X = P._smc_draw_start(t, Random.Xoshiro(4), 12)
    owed = fill(-1e3, 12); owed[6] = 0.0
    full = P._smc_values(t, X, true, :serial)
    one = P._smc_handover(t, X, owed, full, t.m0, 0.5, 3, 3, true, 1)
    @test length(one.starts) == 3 && all(w -> P._smc_point(t.m0, w) ≈ X[:, 6], one.starts)
    @test one.pooled ≈ repeat(X[:, 6], 1, 12)
    # The coreset's fit reads each state once, however often it was drawn.
    @test one.terms == full.terms[:, [6]] && one.totals == full.total[[6]]
    # Nothing owed: every state as it is, and no terms without coresets.
    all12 = P._smc_handover(t, X, zeros(12), full, t.m0, 0.5, 3, 3, true, 1)
    @test all12.pooled ≈ X && all12.terms == full.terms && all12.totals == full.total
    @test !haskey(P._smc_handover(t, X, zeros(12), full, t.m0, 0.5, 3, 3, false, 1), :terms)
    # The chains move on the coreset fitted to those terms: nothing else fits
    # one where nothing is learnt from the kept draws.
    short = P.ctsem_sample_smc(laplace, x .+ sd; hessian=H, widen=0.5, nparticles=100,
        nmoves=2, joint=true, nchains=2, ndraws=20, min_ess=0.0, seed=9,
        unit_scale=false, unit_functions=false, keep_learning=false)
    @test all(short.coreset_size .> 0)
    # Without coresets nothing is owed, every evaluation is a full one, and the
    # same posterior is drawn.
    full = P.ctsem_sample_smc(laplace, x .+ sd; hessian=H, widen=0.5, nparticles=100,
        nmoves=2, joint=true, nchains=2, ndraws=20, min_ess=0.0, seed=9, coreset=false)
    @test !full.coreset && all(iszero, full.stage_coreset_size)
    @test full.map.full_gradients == full.map.gradients
end

# A divergence at the correlation bound is read off the density the chain runs
# on (`_divergence_at_bound`), so one on a coreset passes the question on.
struct _CoresetMapEdge end
ContinuousTimeSEM._divergence_at_bound(::_CoresetMapEdge, x::AbstractVector) = x[1] > 1

@testset "a chain that may use a coreset still places its divergences" begin
    P = ContinuousTimeSEM
    d = P._SurrogateDensity(_CoresetMapEdge(), :adjoint, 1, 1)
    @test P._divergence_at_bound(d, [2.0])
    @test !P._divergence_at_bound(d, [0.0])
end

@testset "a run on a coreset goes on from its first window as one call would, and again" begin
    P = ContinuousTimeSEM
    laplace = _CORESET_MAP_SKEWED
    x, H = _coreset_map_mode(laplace, [-0.7, 0.3])
    common = (hessian=H, nchains=2, ndraws=40, min_ess=0.0, seed=3)
    # At one thread, where the sums over units add in one order.
    P._ctsem_with_max_chunks(1) do
        whole = P.ctsem_sample_map(laplace, x; common...)
        first = P.ctsem_sample_map(laplace, x; common..., first_only=true)
        for _ in 1:2
            run = P.ctsem_sample_map(laplace, x; common..., resume=first)
            @test run.draws == whole.draws
            @test run.map.gradients == whole.map.gradients
            @test run.map.full_gradients ≈ whole.map.full_gradients
            @test run.coreset_size == whole.coreset_size
        end
    end
end

@testset "coreset = false takes every unit, and so does a target with effects to draw" begin
    P = ContinuousTimeSEM
    laplace = _CORESET_MAP_SKEWED
    x, H = _coreset_map_mode(laplace, [-0.7, 0.3])
    run = P.ctsem_sample_map(laplace, x; hessian=H, nchains=2, ndraws=20, min_ess=0.0,
        seed=3, coreset=false)
    @test !run.coreset
    @test run.map.full_gradients == run.map.gradients
    starts, times, data = _laplace_test_data(6, 1)
    joint = ctsem_laplace_objective(ctsem_objective(_LAPLACE_LINEAR_OBJECTIVE.params, starts,
        times, data; prior_index=collect(1:8), prior_scale=ones(8)), [1, 2], [6, 7], [8],
        [1.0, 1.0])
    x0 = copy(_LAPLACE_LINEAR_VALUES)
    drawn = P.ctsem_sample_map(joint, x0; npar=8, hessian=ctsem_hessian(joint, x0),
        nchains=2, ndraws=10, windows=[10], min_ess=0.0, seed=3)
    @test !drawn.coreset
end
