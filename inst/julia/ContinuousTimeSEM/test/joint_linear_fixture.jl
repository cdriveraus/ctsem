# The shared linear fixture as a joint target, with what is known about it
# without a sampler, for the tests of the samplers that draw the joint
# posterior over the population parameters and every unit's effects
# (test_sample_map.jl, test_smc_joint.jl).
#
# Its units are exactly Gaussian in their effects, so each unit's conditional
# given theta is known from its mode and curvature at that theta, and the
# marginal of theta is the exact Laplace marginal, which a sampler of the
# marginal objective draws.

using LinearAlgebra

isdefined(@__MODULE__, :_fresh_linear) || include("laplace_fixtures.jl")

function _joint_linear(nsubjects::Int; seed::Int=3)
    starts, times, data = _laplace_test_data(nsubjects, 1; seed=seed)
    prior = ctsem_objective(_LAPLACE_LINEAR_OBJECTIVE.params, starts, times, data;
        prior_index=collect(1:8), prior_scale=ones(8))
    return ctsem_laplace_objective(prior, [1, 2], [6, 7], [8], [1.0, 1.0]),
        copy(_LAPLACE_LINEAR_VALUES)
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
