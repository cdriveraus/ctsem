# NUTS through the map (`ctsem_sample_map`, sample_map.jl), the default
# sampler, end to end against answers known without it.
#
# On the linear fixture as a joint target (joint_linear_fixture.jl) each
# unit's conditional given theta is exactly Gaussian, and theta's marginal is
# the exact Laplace marginal, which importance sampling on the marginal
# objective gives through none of the map's code (`_joint_marginal_reference`).
# A wrong forward pass, Jacobian, refit or hand-over between windows moves one
# or the other. Read for the sampler as it runs by default, its map learnt
# over windows and refitted during the kept draws, and with `fixed`, where the
# map built from the fit is kept and nothing is learnt.

using LinearAlgebra, Random, Statistics

isdefined(@__MODULE__, :_joint_linear) || include("joint_linear_fixture.jl")

@testset "NUTS through the map draws each unit's exact conditional and theta's exact marginal" begin
    P = ContinuousTimeSEM
    laplace, x0 = _joint_linear(12)
    npar = length(x0)
    H = P.ctsem_hessian(laplace, x0)
    ref = _joint_marginal_reference(laplace, x0)
    mr, sr = ref.mean, ref.sd
    for fixed in (false, true)
        run = P.ctsem_sample_map(laplace, x0; npar=npar, hessian=H, nchains=4,
            nwarmup=fixed ? 200 : 75, ndraws=300, min_ess=300.0, max_draws=3000,
            seed=7, save_effects=true, fixed=fixed)
        @test run.sampler == "nuts"
        @test run.saved_effects
        @test size(run.draws, 1) == npar + 24
        @test run.map.coordinates == 24
        # With `fixed` there is no learning window, nothing is refitted during
        # the kept draws, and the warm-up is the one asked for.
        @test run.map.fixed == fixed
        # The counts R reads to look for explosive draws: none on this
        # stable fixture, and both reported.
        @test (run.forward_gradients, run.explosive_passes) == (0, 0)
        @test isempty(run.map.windows) == fixed
        fixed && @test run.map.warmup == 200
        fixed && @test isempty(run.map.relearned)
        fixed && @test run.map.functions === nothing && run.map.scale === nothing
        # Theta against the exact marginal, in Monte Carlo errors of the
        # difference, and its spread. The run's sizes cover the saved effects
        # too.
        X = run.draws[1:npar, :]
        ess = run.ess[1:npar]
        z = abs.(vec(mean(X; dims=2)) .- mr) ./
            (sr .* sqrt.(1 ./ max.(ess, 1) .+ 1 ./ max.(ref.ess, 1)))
        @test maximum(z) < 4
        @test all(0.8 .< vec(std(X; dims=2)) ./ sr .< 1.25)
        # Each unit's effects given theta: standard normal residuals.
        r = _joint_residuals(laplace, run.draws, npar; every=3)
        @test abs(mean(r)) < 0.1
        @test 0.85 < var(r) < 1.15
    end
    # `fixed` has no first window to return or to go on from.
    @test_throws ArgumentError P.ctsem_sample_map(laplace, x0; npar=npar, hessian=H,
        nchains=2, ndraws=10, fixed=true, first_only=true)
    # A filter objective is sampled through a view of it without effects, built
    # by each call; a call going on from a first window takes that window's.
    objective = laplace.objective
    Hf = P.ctsem_hessian(objective, x0)
    from(; kwargs...) = P.ctsem_sample_map(objective, x0; npar=npar, hessian=Hf,
        nchains=2, ndraws=20, seed=3, kwargs...)
    # At one thread, where the sums over subjects add in one order.
    begun = P._ctsem_with_max_chunks(1) do
        begun = from(first_only=true)
        @test from(resume=begun).draws == from().draws
        begun
    end
    @test length(P.ctsem_map_centre(begun).distance) == 2
    @test_throws ArgumentError P.ctsem_sample_map(_joint_linear(12)[1].objective, x0;
        npar=npar, nchains=2, ndraws=20, resume=begun)
end

# `fromstart`: no estimate to build a map from, so the chains start at the
# values given, here a prior sd or so from the mode, and learn their metric over
# Stan's windows. The same two answers, with every effect a coordinate of its
# own, and with none (the filter's objective).
@testset "NUTS from the starting values learns its scales in warm-up and draws the same posterior" begin
    P = ContinuousTimeSEM
    laplace, x0 = _joint_linear(12)
    npar = length(x0)
    ref = _joint_marginal_reference(laplace, x0)
    start = x0 .+ [0.8, -0.8, 0.5, 0.5, -0.5, 0.6, -0.6, 0.3]
    run = P.ctsem_sample_map(laplace, start; npar=npar, fromstart=true, nchains=4,
        nwarmup=500, ndraws=500, min_ess=300.0, max_draws=5000, seed=7,
        save_effects=true)
    @test run.map.fromstart
    @test !run.map.fixed
    @test run.map.coordinates == 24
    @test isempty(run.map.windows) && isempty(run.map.relearned)
    @test run.map.warmup == 500
    X = run.draws[1:npar, :]
    z = abs.(vec(mean(X; dims=2)) .- ref.mean) ./
        (ref.sd .* sqrt.(1 ./ max.(run.ess[1:npar], 1) .+ 1 ./ max.(ref.ess, 1)))
    @test maximum(z) < 4
    @test all(0.75 .< vec(std(X; dims=2)) ./ ref.sd .< 1.33)
    r = _joint_residuals(laplace, run.draws, npar; every=5)
    @test abs(mean(r)) < 0.1
    @test 0.85 < var(r) < 1.15
    # Without effects to draw.
    plain = P.ctsem_sample_map(laplace.objective, start; npar=npar, fromstart=true,
        nchains=2, nwarmup=200, ndraws=50, seed=3)
    @test plain.map.fromstart && plain.map.coordinates == 0
    @test all(isfinite, plain.draws)
    # There is no first window to return or to go on from.
    @test_throws ArgumentError P.ctsem_sample_map(laplace, start; npar=npar,
        nchains=2, ndraws=10, fromstart=true, first_only=true)
end

# A reduced-rank level's loading columns are read in the signs of the estimate.
# From the starting values there is none, and a start nearly orthogonal to the
# posterior's column would flip it from draw to draw: its reference is the
# direction the draws themselves lie along.
@testset "the loadings' reference signs are read from the draws where there is no estimate" begin
    P = ContinuousTimeSEM
    laplace = ctsem_laplace_objective(_LAPLACE_LINEAR_OBJECTIVE;
        re_index=[1, 2, 5], sd_index=Int[], cor_index=Int[], sd_scale=[1.0, 1.0, 1.0],
        level_nre=[3], group=collect(1:6), level_ngroups=[6], level_rank=[1],
        load_index=[6, 7, 8])
    start = [0.2, -0.1, 0.3, -0.2, 0.05, 0.01, 0.4, 0.0]
    sampler = P.ctsem_sampler(laplace, length(start))
    m = P._jmap_identity(sampler, start)
    column = [0.9, 0.01, -0.7]
    rng = Xoshiro(4)
    chain(sign) = begin
        draws = zeros(sampler.ndim, 40)
        for t in 1:40
            draws[6:8, t] = sign * (-1)^t * column .+ 0.05 .* randn(rng, 3) .- start[6:8]
        end
        P._ChainResult(draws, zeros(40), falses(40), falses(40), zeros(Int, 40),
            zeros(40), 0.1, 0, 0, draws[:, end], P.ctsem_identity_metric(sampler.ndim), 0.8,
            zeros(Int, 40), zeros(Int, 40))
    end
    results = [chain(1), chain(-1)]
    read(m) = reduce(hcat, [P._jmap_align!(m, P._jmap_thetas(m,
        Matrix{Float64}(view(r.draws, 1:m.npar, :)))) for r in results])
    flips(X) = min(count(>(0), X[6, :]), count(<(0), X[6, :]))
    # In the start's signs half the draws are the other way round.
    @test flips(read(m)) > 10
    signed = P._jmap_sign_reference(m, results)
    @test flips(read(signed)) == 0
    @test std(read(signed)[6, :]) < 0.1
    # Pointed as the start's column is.
    @test sum(signed.thref[6:8] .* start[6:8]) > 0
    @test abs(sum(signed.thref[6:8] .* column)) / sqrt(sum(abs2, column)) > 0.99
end

# The linear fixture with a product of two parameters in a cell its effects
# reach: CINT is a person's own plus the product of `log1p_exp` at raw
# positions 6 and 7, with the population scales after them, at about its mode.
# Coupled to theta through its cells (`cell_coupling`, sample_map_cells.jl), a
# member follows theta where such a cell is not linear in the parameters its
# effects leave alone; on a model without one, the linear fixture among them,
# the coupling adds nothing to the map. The cell is linear in the effects, so
# each unit stays exactly Gaussian in them.
function _joint_product(nsubjects::Int; seed::Int=3)
    df = _laplace_test_dataframe(
        drift=[-0.5;;], jax=[-0.5;;], cint=[0.0;;], diffusion=[0.2;;],
        lambda=[1.0;;], jy=[1.0;;], manifestmeans=[0.0;;], manifestvar=[0.3;;],
        t0var=[0.4;;], t0means=[0.0;;],
        free=Dict(
            (:T0MEANS, 1, 1) => (1, "param[1]"),
            (:CINT, 1, 1) => (2, "param[2] + log1p_exp(param[6]) * log1p_exp(param[7])"),
            (:DRIFT, 1, 1) => (3, "-log1p_exp(param[3])"),
            (:JAx, 1, 1) => (3, "-log1p_exp(param[3])"),
            (:DIFFUSION, 1, 1) => (4, "log1p_exp(param[4])"),
            (:MANIFESTMEANS, 1, 1) => (5, "param[5]"),
        ),
    )
    starts, times, data = _laplace_test_data(nsubjects, 1; seed=seed)
    prior = ctsem_objective(ekf_from_data_frame(df), starts, times, data;
        prior_index=collect(1:10), prior_scale=ones(10))
    return ctsem_laplace_objective(prior, [1, 2], [8, 9], [10], [1.0, 1.0]),
        [0.157, -0.161, 1.742, -1.458, -0.15, -0.052, -0.052, -0.653, -0.774, -0.085]
end

@testset "a product in a cell the effects reach: the cells' coupling changes the map, and either map draws the joint" begin
    P = ContinuousTimeSEM
    laplace, x0 = _joint_product(12)
    npar = length(x0)
    H = P.ctsem_hessian(laplace, x0)
    sampler = P.ctsem_sampler(laplace, npar)
    build(cells) = P._jmap_build(sampler, x0, Matrix{Float64}(I, npar, npar);
        cross=true, cells=cells)[1]
    # How far the map's centre for a unit's effects is from their exact
    # conditional mean, in that conditional's sds, the furthest unit's.
    function centre_error(m, theta)
        xt = zeros(sampler.ndim)
        xt[1:npar] .= P._jmap_theta_inverse(m, theta)
        us = P._jmap_forward(m, xt).us
        return maximum(eachindex(laplace.units.members)) do U
            g, Q = _joint_unit_quadratic(laplace, U, theta, us[U])
            norm(cholesky(Symmetric(Q)).U * (Q \ g))
        end
    end
    on = build(true)
    off = build(false)
    @test count(!isnothing, on.cells) == 12
    @test off.cells === nothing
    @test centre_error(on, x0) < 1e-6
    @test centre_error(off, x0) < 1e-6
    # The manifest mean and the two factors moved, the curvatures as they were:
    # the cell's own value gives the centre exactly, and a line in the factors
    # misses their product.
    moved = copy(x0)
    moved[5:7] .+= [0.3, 2.0, 2.0]
    @test centre_error(on, moved) < 1e-6
    @test centre_error(off, moved) > 0.5
    # The draws, through the map kept as built, so that every one goes through
    # the coupling or through the line. A unit's effects given theta are
    # standard normal residuals. Theta is read by Stein's identity on its exact
    # marginal, the Laplace marginal here, under which E[(x - c) grad log p] is
    # -1 for each parameter and any c.
    runs = map((true, false)) do cells
        run = P.ctsem_sample_map(laplace, x0; npar=npar, hessian=H, nchains=4,
            nwarmup=200, ndraws=300, min_ess=300.0, max_draws=3000, seed=7,
            save_effects=true, fixed=true, cell_coupling=cells)
        r = _joint_residuals(laplace, run.draws, npar; every=3)
        @test abs(mean(r)) < 0.1
        @test 0.85 < var(r) < 1.15
        X = run.draws[1:npar, 1:3:end]
        S = (X .- x0) .* P.ctsem_evaluate_batch_gradient(laplace, X)[2:end, :]
        ess = min.(run.ess[1:npar], run.ess_tail[1:npar], size(X, 2))
        z = (vec(mean(S; dims=2)) .+ 1) ./ (vec(std(S; dims=2)) ./ sqrt.(ess))
        @test maximum(abs, z) < 4
        run
    end
    @test runs[1].draws[:, 1:300] != runs[2].draws[:, 1:300]
end
