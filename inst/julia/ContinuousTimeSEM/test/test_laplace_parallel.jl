using Random, Test

# Draws evaluated several at once (`_each_point!`'s pool), each worker on a
# copy of the objective: a Laplace objective's (`_laplace_draw_copy`) or a
# variational one's (`_vf_draw_copy`).
#
# A copy shares every field it does not replace, and draws evaluated at once
# write what they share at the same time. A unit's kept curvature columns were
# shared until 2026-12-10: one draw's curvature pass could fill the columns
# another draw had started at its own point, which that draw's gradient then
# read as its own. So the first testset lists each field of the two objectives
# as the copy's own or shared, and a field added to either fails it until it is
# listed. The rest compare draws evaluated at once with one at a time, with
# more draws than units, so that several draws evaluate one unit at once. That
# needs threads, which the engine's CI run does not have; there they check the
# serial path alone.

isdefined(@__MODULE__, :_LAPLACE_LINEAR_OBJECTIVE) ||
    include(joinpath(@__DIR__, "laplace_fixtures.jl"))

const _LPAR = ContinuousTimeSEM

# What an evaluation writes, which a copy has of its own (a field holding a
# number is the copy's by construction), and what it only reads, which a copy
# shares.
const _LAPLACE_COPY_OWN = [:modes, :alt_modes, :block_modes, :mode_values,
    :columns, :curvatures, :inner_iterations, :inner_gradient, :inner_converged,
    :hessian_repaired, :mode_repaired, :logdet_floored, :last_values,
    :soft_quadrature_units]
const _LAPLACE_COPY_SHARED = [:objective, :spec, :units, :inner_maxiter,
    :inner_tol, :workspaces, :soft_directions, :soft_blend_lo, :soft_blend_hi,
    :soft_pair_lo, :soft_pair_hi, :quadratic, :hybrid_term, :affine, :inert,
    :known, :anchors, :alt_anchors, :block_anchors, :anchor_values,
    :random_starts, :random_stream]
const _VF_COPY_OWN = [:laplace, :lam, :shares, :lam_trial, :shares_trial,
    :unit_value, :theta_trial, :converged, :fallbacks, :last, :accepted,
    :has_trial, :running, :evaluations, :gradient_passes, :curvature_passes,
    :curvature_formed, :exact_iterations, :exact_capped, :held_steps,
    :laplace_starts]
const _VF_COPY_SHARED = [:layouts, :tol, :kappa, :quasi, :refresh, :maxit,
    :lbfgs, :pending, :need, :start, :dlam, :theta_acc]

"""The first field in `own` whose container the copy shares with the
original, or `nothing`."""
function _lpar_shared_own(orig, copy, own)
    for f in own
        a = getfield(orig, f)
        (isbits(a) || a === nothing) && continue
        a === getfield(copy, f) && return f
    end
    return nothing
end

_lpar_pool() = Threads.nthreads() > 1 && _LPAR._laplace_pool_width() > 1

@testset "a draw's copy owns what an evaluation writes" begin
    for (T, own, shared) in (
            (_LPAR.CTSEMLaplaceObjective, _LAPLACE_COPY_OWN, _LAPLACE_COPY_SHARED),
            (_LPAR.CTSEMVariational, _VF_COPY_OWN, _VF_COPY_SHARED))
        @test isempty(intersect(own, shared))
        @test Set(fieldnames(T)) == Set(vcat(own, shared))
    end
    laplace, values = _fresh_nonlinear()
    _LPAR.ctsem_laplace_evaluate(laplace, values)
    units = eachindex(laplace.modes)
    L = _LPAR._laplace_draw_copy(laplace, units)
    @test _lpar_shared_own(laplace, L, _LAPLACE_COPY_OWN) === nothing
    @test all(L.modes[U] !== laplace.modes[U] && L.columns[U] !== laplace.columns[U] &&
        L.curvatures[U] !== laplace.curvatures[U] for U in units)
    # A coreset's copy owns its units' state and shares the rest.
    C = _LPAR._laplace_draw_copy(laplace, [2])
    @test C.columns[2] !== laplace.columns[2] && C.columns[1] === laplace.columns[1]
    V = ctsem_variational(laplace; tol=1e-12)
    _LPAR.ctsem_variational_evaluate(V, values)
    W = _LPAR._vf_draw_copy(V)
    @test _lpar_shared_own(V, W, _VF_COPY_OWN) === nothing
    @test _lpar_shared_own(V.laplace, W.laplace, _LAPLACE_COPY_OWN) === nothing
end

@testset "a Laplace batch's draws at once are each draw's own evaluation" begin
    # Five units and 24 draws, so several draws evaluate one unit at once;
    # then with the modes held, as the stages after a fit evaluate. The full
    # batches and a coreset's, against one draw at a time.
    laplace, values = _fresh_nonlinear()
    n = length(laplace.modes)
    X = values .+ 0.05 .* randn(MersenneTwister(611), length(values), 24)
    @test _LPAR._ctsem_batch_mode(laplace, 24) == (_lpar_pool() ? :pool : :serial)
    @test _LPAR._ctsem_batch_mode(laplace, 1) == :serial
    batches() = (_LPAR.ctsem_evaluate_batch(laplace, X),
        _LPAR.ctsem_evaluate_batch_gradient(laplace, X),
        _LPAR.ctsem_coreset_batch_gradient(laplace, X, [1, 3, 4], [2.0, 1.5, 1.5]))
    for held in (false, true)
        if held
            _LPAR.ctsem_laplace_evaluate(laplace, values)
            @test _LPAR.ctsem_laplace_hold_modes!(laplace, values, collect(1:n),
                reduce(hcat, laplace.modes)) == n
        end
        try
            fv, fg, cg = batches()
            _LPAR.ctsem_set_coreset_draw_parallel!(false)
            fv1, fg1, cg1 = try
                batches()
            finally
                _LPAR.ctsem_set_coreset_draw_parallel!(true)
            end
            @test all(isfinite, fv) && all(isfinite, fg) && all(isfinite, cg)
            # Each element, so that one draw's gradient read from another's
            # columns is not lost in a norm over all of them.
            @test all(isapprox.(fv, fv1; rtol=1e-10))
            @test all(isapprox.(fg, fg1; rtol=1e-8, atol=1e-10))
            @test all(isapprox.(cg, cg1; rtol=1e-8, atol=1e-10))
            @test fg[1, :] ≈ fv rtol = 1e-10
        finally
            held && _LPAR.ctsem_laplace_release_modes!(laplace)
        end
    end
end
