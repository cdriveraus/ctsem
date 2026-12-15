# Tempered SMC on the joint target (sample_smc_joint.jl): the joint posterior
# over the population parameters and every unit's effects.
#
# The shared linear fixture's units are exactly Gaussian in their effects, so
# two answers are known without a sampler: each unit's conditional given theta
# (its mode and curvature at that theta), and the marginal of theta, which is
# the exact Laplace marginal and which SMC on the marginal target samples. A
# wrong start density, blend or Jacobian moves one or the other. With few
# subjects a population sd is weakly identified and the joint has a funnel,
# whose lower tail SMC has missed while reporting convergence on theta-only
# targets (CT-SEM review/SAMPLING-ess-diffusion-2026-12.md), so the tail is
# read as shares of draws below the exact marginal's quantiles.

using LinearAlgebra, Random, Statistics

isdefined(@__MODULE__, :_fresh_linear) || include("laplace_fixtures.jl")

function _smcj_linear(nsubjects::Int; seed::Int=3)
    starts, times, data = _laplace_test_data(nsubjects, 1; seed=seed)
    prior = ctsem_objective(_LAPLACE_LINEAR_OBJECTIVE.params, starts, times, data;
        prior_index=collect(1:8), prior_scale=ones(8))
    return ctsem_laplace_objective(prior, [1, 2], [6, 7], [8], [1.0, 1.0]),
        copy(_LAPLACE_LINEAR_VALUES)
end

# The gradient and negative Hessian in `u` of unit `U`'s log integrand
# `ll_U(theta, u) - |u|^2 / 2`, by differences, which are exact for a quadratic
# at any step.
function _smcj_unit_quadratic(laplace, U, theta, u)
    f = v -> _unit_loglik(laplace, U, theta, v) - sum(abs2, v) / 2
    k = length(u)
    h = 0.5
    e = j -> (z = zeros(k); z[j] = h; z)
    g = [(f(u .+ e(a)) - f(u .- e(a))) / (2h) for a in 1:k]
    Q = [-(f(u .+ e(a) .+ e(b)) - f(u .+ e(a) .- e(b)) - f(u .- e(a) .+ e(b)) +
        f(u .- e(a) .- e(b))) / (4h^2) for a in 1:k, b in 1:k]
    return g, Q
end

# Each unit's effects at every draw, standardised by the unit's exact
# conditional given the draw's theta: `R (u - m)`, `R' R` the conditional
# precision, `m` its mean, both read off the unit's quadratic log integrand at
# `u` itself. Standard normal, independently, if the draws are the joint's.
function _smcj_residuals(laplace, draws::AbstractMatrix, npar::Int; every::Int=1)
    P = ContinuousTimeSEM
    starts, _ = P._laplace_deviation_offsets(laplace)
    out = Float64[]
    for t in 1:every:size(draws, 2)
        theta = draws[1:npar, t]
        L = P._laplace_popchols(theta, laplace.spec)[1]
        for U in eachindex(laplace.units.members)
            d = draws[npar .+ starts[U][1] .+ (1:2), t]
            u = L \ d
            g, Q = _smcj_unit_quadratic(laplace, U, theta, u)
            append!(out, cholesky(Symmetric(Q)).U * (-(Q \ g)))
        end
    end
    return out
end

@testset "the joint target's start density is the start map's pushforward" begin
    P = ContinuousTimeSEM
    for (laplace, x0, label) in ((_smcj_linear(10)..., "one level"),
                                 (_fresh_twolevel()..., "two levels"))
        t = P._smc_joint_target(laplace, x0, nothing, 2.0, length(x0), true, true, 50,
            nothing, false)
        D = t.sampler.ndim
        rng = Random.Xoshiro(4)
        for _ in 1:2
            # At a point the start maps a latent draw to, its value is the
            # standard normal's less the map's log Jacobian.
            z = randn(rng, D)
            f = P._jmap_forward(t.m0, z)
            x = P._jmap_joint!(zeros(D), t.sampler, f.theta, f.us)
            expected = -sum(abs2, z) / 2 - D / 2 * log(2pi) -
                (P._jmap_whitening_logdet(t.m0) + f.ltheta + f.lunits + f.lscale)
            @test P._jmap_start_logdensity(t.m0, x) ≈ expected rtol = 1e-10
            # Its gradient against central differences, off the draw.
            xp = x .+ 0.05 .* randn(rng, D)
            g = zeros(D)
            P._jmap_start_logdensity!(g, t.m0, xp)
            fd = map(1:D) do j
                e = zeros(D)
                e[j] = 1e-5
                (P._jmap_start_logdensity(t.m0, xp .+ e) -
                    P._jmap_start_logdensity(t.m0, xp .- e)) / 2e-5
            end
            @test maximum(abs, g .- fd) / maximum(abs, fd) < 1e-6
        end
    end
end

@testset "tempered SMC on the joint target draws each unit's exact conditional and theta's exact marginal" begin
    laplace, x0 = _smcj_linear(12)
    npar = length(x0)
    H = ContinuousTimeSEM.ctsem_hessian(laplace, x0)
    common = (hessian=H, widen=1.5, nparticles=100, nmoves=2, maxdepth=6, seed=3,
        ndraws=10, max_draws=60, parallel=false)
    # The joint run's particles hand over to four chains through the map,
    # whose draws a chain are `ndraws` and `max_draws`.
    joint = ContinuousTimeSEM.ctsem_sample_smc(laplace, x0; common..., joint=true,
        save_effects=true, min_ess=150.0, ndraws=100, max_draws=3000)
    ref = ContinuousTimeSEM.ctsem_sample_smc(laplace, x0; coreset=false, min_ess=300.0,
        common...)
    @test joint.sampler == "smc"
    @test joint.smc_target == "joint"
    @test ref.smc_target == "marginal"
    @test joint.stage_beta[end] == 1.0
    @test joint.saved_effects
    @test size(joint.draws, 1) == npar + 24
    @test joint.joint.coordinates == 24
    @test joint.joint.refit_rows > 0
    @test joint.joint.tempering == joint.joint.density + joint.joint.build +
        joint.joint.refit_rows
    @test joint.joint.gradients == joint.joint.tempering + joint.joint.kept
    @test joint.nchains == 4
    # NUTS's R-hat target on theta, 1.01, without being given one.
    @test maximum(joint.rhat[1:npar]) < 1.01
    # Theta against the exact marginal, in Monte Carlo errors of the
    # difference, and its spread.
    Xj = joint.draws[1:npar, :]
    mj = vec(mean(Xj; dims=2)); mr = vec(mean(ref.draws; dims=2))
    sr = vec(std(ref.draws; dims=2))
    # The joint run's sizes cover the saved effects too.
    ej = joint.ess[1:npar]
    z = abs.(mj .- mr) ./ (sr .* sqrt.(1 ./ max.(ej, 1) .+ 1 ./ max.(ref.ess, 1)))
    @test maximum(z) < 4
    @test all(0.8 .< vec(std(Xj; dims=2)) ./ sr .< 1.25)
    # Each unit's effects given theta: standard normal residuals.
    r = _smcj_residuals(laplace, joint.draws, npar; every=3)
    @test abs(mean(r)) < 0.1
    @test 0.85 < var(r) < 1.15
end

@testset "tempered SMC on the joint target reaches a population sd's lower tail" begin
    # Four subjects: the first effect's population sd (raw position 6) is
    # weakly identified, and its effects shrink with it.
    laplace, x0 = _smcj_linear(4; seed=5)
    H = ContinuousTimeSEM.ctsem_hessian(laplace, x0)
    common = (hessian=H, widen=2.0, nparticles=100, nmoves=2, maxdepth=6, seed=11,
        ndraws=10, max_draws=80, parallel=false)
    # The exact marginal by NUTS, which reaches the tail where SMC on the
    # marginal has not.
    ref = ContinuousTimeSEM.ctsem_sample_marginal(laplace, x0; hessian=H, nchains=4,
        nwarmup=300, ndraws=1500, seed=12, coreset=false)
    joint = ContinuousTimeSEM.ctsem_sample_smc(laplace, x0; common..., joint=true,
        min_ess=300.0, ndraws=100, max_draws=1500)
    q = quantile(ref.draws[6, :], [0.01, 0.05])
    below = [mean(joint.draws[6, :] .<= v) for v in q]
    @test below[1] < 0.035
    @test 0.02 < below[2] < 0.1
end
