# NUTS with a fixed metric on an objective of the parameters alone, built here
# from the sampler's chains: a reference for the samplers that reaches the same
# posterior through none of the map's code.

using LinearAlgebra

"""
    _marginal_nuts_reference(objective, centre; hessian, densities, ...)

The chains start around `centre` with the metric `hessian` gives, adapt it over
`nwarmup` iterations and draw `ndraws` each. They run one after another, since
they share the objective's workspaces. `densities`, one a chain, are what they
move on in place of the objective's own density.
"""
function _marginal_nuts_reference(objective, centre::AbstractVector; hessian,
    nchains::Int=4, nwarmup::Int=300, ndraws::Int=1500, seed::Integer=12,
    maxdepth::Int=10, gradient_method::Symbol=:adjoint, densities=nothing)
    P = ContinuousTimeSEM
    n = length(centre)
    information = Symmetric(Matrix(-(hessian .+ transpose(hessian)) ./ 2))
    metric = P._metric_from_covariances([1:n], [P._bounded_inverse(information)])
    full = (g, x) -> P._marginal_density!(objective, gradient_method, g, x)
    results = P._sample_chains(nchains, false, seed, collect(Float64, centre), metric,
        nwarmup, ndraws, maxdepth, 0.8, 1000.0, 1.0, true, nothing,
        c -> densities === nothing ? full : densities[c])
    return P._sample_result(P._sample_pool(results, nchains, ndraws, n);
        nchains=nchains, ndraws=ndraws, npar=n, ndim=n, maxdepth=maxdepth,
        stepsize=[r.stepsize for r in results],
        warmup_divergent=[r.warmup_divergent for r in results], trace=nothing)
end
