# The shared linear fixture as a joint target, with what is known about it
# without a sampler, for the tests of the samplers that draw the joint
# posterior over the population parameters and every unit's effects
# (test_sample_map.jl, test_smc_joint.jl).
#
# Its units are exactly Gaussian in their effects, so each unit's conditional
# given theta is known from its mode and curvature at that theta, and the
# marginal of theta is the exact Laplace marginal, which a sampler of the
# marginal objective draws.

using LinearAlgebra, Random

isdefined(@__MODULE__, :_fresh_linear) || include("laplace_fixtures.jl")

function _joint_linear(nsubjects::Int; seed::Int=3)
    starts, times, data = _laplace_test_data(nsubjects, 1; seed=seed)
    prior = ctsem_objective(_LAPLACE_LINEAR_OBJECTIVE.params, starts, times, data;
        prior_index=collect(1:8), prior_scale=ones(8))
    return ctsem_laplace_objective(prior, [1, 2], [6, 7], [8], [1.0, 1.0]),
        copy(_LAPLACE_LINEAR_VALUES)
end

# `_fresh_twolevel`'s six subjects in three studies with the same prior, on its
# nine raw parameters: a nested model whose posterior is proper, for a sampler.
function _joint_twolevel()
    starts, times, data = _laplace_test_data(6, 1)
    prior = ctsem_objective(_LAPLACE_LINEAR_OBJECTIVE.params, starts, times, data;
        prior_index=collect(1:9), prior_scale=ones(9))
    return ctsem_laplace_objective(prior; re_index=[1, 2, 5], sd_index=[6, 7, 9],
        cor_index=[8], sd_scale=[1.0, 1.0, 1.0], level_nre=[2, 1],
        group=vcat(1:6, _TWOLEVEL_GROUP), level_ngroups=[6, 3]),
        [0.2, -0.1, 0.3, -0.2, 0.05, -0.3, -0.15, 0.4, -0.25]
end

# The gradient and negative Hessian in `u` of unit `U`'s log integrand
# `ll_U(theta, u) - |u|^2 / 2`, by differences, which are exact for a quadratic
# at any step.
function _joint_unit_quadratic(laplace, U, theta, u)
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
function _joint_residuals(laplace, draws::AbstractMatrix, npar::Int; every::Int=1)
    P = ContinuousTimeSEM
    starts, _ = P._laplace_deviation_offsets(laplace)
    out = Float64[]
    for t in 1:every:size(draws, 2)
        theta = draws[1:npar, t]
        L = P._laplace_popchols(theta, laplace.spec)[1]
        for U in eachindex(laplace.units.members)
            d = draws[npar .+ starts[U][1] .+ (1:2), t]
            u = L \ d
            g, Q = _joint_unit_quadratic(laplace, U, theta, u)
            append!(out, cholesky(Symmetric(Q)).U * (-(Q \ g)))
        end
    end
    return out
end

# Theta's exact marginal by importance sampling on the marginal objective: a
# reference through none of the samplers' code, whose precision is its
# effective size. The proposal is a multivariate t of 7 degrees of freedom,
# the prior's width at first, moved to the weighted moments over five rounds.
# NUTS with a fixed metric was the reference until 2026-12-16 and does not mix
# on this fixture: with twelve subjects, eight runs of four chains of 1,500 had
# R-hat 1.05 to 1.23 and smallest effective sizes of 12 to 115, in 79 to 136 s,
# where this has 1,300 to 4,000 in 22 s (dev4, four threads).
function _joint_marginal_reference(laplace, centre::AbstractVector;
    n::Int=20_000, seed::Integer=12)
    rng = Xoshiro(seed)
    p, df = length(centre), 7
    m = collect(Float64, centre)
    S = Matrix(1.0I, p, p)
    for round in 1:6
        k = round < 6 ? 3000 : n
        L = cholesky(Symmetric(Matrix(S))).L
        z = randn(rng, p, k) ./ sqrt.(sum(abs2, randn(rng, df, k); dims=1) ./ df)
        X = m .+ L * z
        w = ctsem_evaluate_batch(laplace, X) .+
            (df + p) / 2 .* log1p.(vec(sum(abs2, z; dims=1)) ./ df)
        w = exp.(w .- maximum(w))
        w ./= sum(w)
        m = X * w
        S = (X .- m) * Diagonal(w) * (X .- m)'
        round < 6 && continue
        # Equally weighted draws for the quantiles (systematic resampling).
        c = cumsum(w)
        pick = [min(searchsortedfirst(c, (i - 0.5) / n), n) for i in 1:n]
        return (mean=m, sd=sqrt.(diag(S)), ess=1 / sum(abs2, w), draws=X[:, pick])
    end
end
