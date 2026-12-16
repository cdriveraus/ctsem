# NUTS through the map (`ctsem_sample_map`, sample_map.jl), the default
# sampler, end to end against answers known without it.
#
# On the linear fixture as a joint target (joint_linear_fixture.jl) each
# unit's conditional given theta is exactly Gaussian, and theta's marginal is
# the exact Laplace marginal, which NUTS with a fixed metric samples on the
# marginal objective (`_marginal_nuts_reference`) through none of the map's code.
# A wrong forward pass, Jacobian, refit or hand-over between windows moves one
# or the other. Read for the sampler as it runs by default, its map learnt
# over windows and refitted during the kept draws, and with `fixed`, where the
# map built from the fit is kept and nothing is learnt.

using LinearAlgebra, Random, Statistics

isdefined(@__MODULE__, :_joint_linear) || include("joint_linear_fixture.jl")
isdefined(@__MODULE__, :_marginal_nuts_reference) || include("marginal_nuts_reference.jl")

@testset "NUTS through the map draws each unit's exact conditional and theta's exact marginal" begin
    P = ContinuousTimeSEM
    laplace, x0 = _joint_linear(12)
    npar = length(x0)
    H = P.ctsem_hessian(laplace, x0)
    ref = _marginal_nuts_reference(laplace, x0; hessian=H)
    mr = vec(mean(ref.draws; dims=2))
    sr = vec(std(ref.draws; dims=2))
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
end
