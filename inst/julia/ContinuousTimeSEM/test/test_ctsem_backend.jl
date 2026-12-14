using DataFrames, ForwardDiff, LinearAlgebra, Random

# Keep this test independent of filename order in runtests.jl.
function _ctsem_backend_parameters(; manifest_variance=0.4, t0_variance=0.3)
    matrices = Symbol[]
    rows = Int[]
    cols = Int[]
    values = Float64[]
    function add_matrix!(name::Symbol, mat::AbstractMatrix)
        for j in axes(mat, 2), i in axes(mat, 1)
            push!(matrices, name); push!(rows, i); push!(cols, j)
            push!(values, mat[i, j])
        end
    end
    add_matrix!(:DRIFT, [-0.5;;])
    add_matrix!(:JAx, [-0.5;;])
    add_matrix!(:CINT, reshape([0.0], :, 1))
    add_matrix!(:DIFFUSION, [0.2;;])
    add_matrix!(:LAMBDA, [1.0;;])
    add_matrix!(:Jy, [1.0;;])
    add_matrix!(:MANIFESTMEANS, reshape([0.0], :, 1))
    add_matrix!(:MANIFESTVAR, [manifest_variance;;])
    add_matrix!(:T0VAR, [t0_variance;;])
    add_matrix!(:T0MEANS, reshape([0.0], :, 1))
    add_matrix!(:TDPREDEFFECT, [1.0;;])
    add_matrix!(:Jtd, [1.0;;])
    add_matrix!(:PARS, reshape([0.0], :, 1))
    axis = retrieve_axes(DataFrame(matrix=matrices, row=rows, col=cols))
    n = length(values)
    ContinuousTimeSEM.EKFParameters(falses(n), fill(false, n), fill(false, n),
        fill(false, n), fill(false, n), Function[], Function[], Function[], Function[],
        Int[], axis, fill(true, n), AbstractFloat[values...], Int[], Int[], Int[], [1])
end

function _ctsem_static_state_parameters()
    matrices = Symbol[]
    rows = Int[]
    cols = Int[]
    values = Float64[]
    function add_matrix!(name::Symbol, mat::AbstractMatrix)
        for j in axes(mat, 2), i in axes(mat, 1)
            push!(matrices, name); push!(rows, i); push!(cols, j)
            push!(values, mat[i, j])
        end
    end
    add_matrix!(:DRIFT, [-0.5 0.0; 0.0 0.0])
    add_matrix!(:JAx, [-0.5 10.0; 0.0 0.0])
    add_matrix!(:CINT, reshape([0.0, 0.0], :, 1))
    add_matrix!(:DIFFUSION, [0.2 0.0; 0.0 0.0])
    add_matrix!(:LAMBDA, [1.0 0.0])
    add_matrix!(:Jy, [1.0 0.0])
    add_matrix!(:MANIFESTMEANS, reshape([0.0], :, 1))
    add_matrix!(:MANIFESTVAR, [0.4;;])
    add_matrix!(:T0VAR, [0.3 0.0; 0.0 3.0])
    add_matrix!(:T0MEANS, reshape([0.0, 0.0], :, 1))
    add_matrix!(:PARS, reshape([0.0], :, 1))
    axis = retrieve_axes(DataFrame(matrix=matrices, row=rows, col=cols))
    n = length(values)
    ContinuousTimeSEM.EKFParameters(falses(n), fill(false, n), fill(false, n),
        fill(false, n), fill(false, n), Function[], Function[], Function[], Function[],
        Int[], axis, fill(true, n), AbstractFloat[values...], Int[], Int[], Int[], [1])
end

@testset "TD impulses apply before each row measurement" begin
    sp = _ctsem_backend_parameters()
    subject_starts = [1]
    times = [0.0, 1.0]
    data = reshape([1.0, 1.0], 1, :)
    no_impulse = ContinuousTimeSEM.ctsem_objective(sp, subject_starts, times, data,
        zeros(0, 2), zeros(1, 0))
    impulse = ContinuousTimeSEM.ctsem_objective(sp, subject_starts, times, data,
        reshape([1.0, 0.0], 1, :), zeros(1, 0))
    @test impulse(Float64[]) > no_impulse(Float64[])
end

@testset "ctsem backend multi-subject objective" begin
    sp = _ctsem_backend_parameters()
    subject_starts = [1, 3]
    times = [0.0, 0.5, 0.0, 0.5, 1.0]
    data = reshape([0.1, -0.2, 0.0, 0.2, -0.1], 1, :)
    objective = ContinuousTimeSEM.ctsem_objective(sp, subject_starts, times, data)
    result = ContinuousTimeSEM.ctsem_evaluate(objective, Float64[]; contributions=true)
    @test isfinite(result.value)
    @test sum(result.subject_loglik) ≈ result.value
    @test sum(result.row_loglik) ≈ result.value
    @test length(result.row_loglik) == length(times)
    @test result.gradient == Float64[]
end

@testset "ctsem backend validates R-prepared subject starts" begin
    sp = _ctsem_backend_parameters()
    @test_throws ArgumentError ContinuousTimeSEM.ctsem_objective(
        sp, [2], [0.0, 0.0, 1.0], reshape([0.0, 0.1, 0.2], 1, :),
    )
end

@testset "static augmented states have finite likelihoods" begin
    sp = _ctsem_static_state_parameters()
    objective = ContinuousTimeSEM.ctsem_objective(sp, [1], [0.0, 1.0],
        reshape([0.0, 0.0], 1, :))
    @test isfinite(objective(Float64[]))
end

@testset "adjoint primitives agree with directional finite differences" begin
    A = [-0.4 0.1; 0.0 -0.2]
    E = [0.2 -0.1; 0.05 0.3]
    h = 1e-6
    expected = (exp(A + h * E) - exp(A - h * E)) / (2h)
    @test ContinuousTimeSEM._ctsem_exp_frechet_block(A, E) ≈ expected rtol=1e-5
end

# `_ctsem_overshot` decides which half of "saturated" a fit is in, and
# `converged` is keyed on its answer. A mock objective is used rather than a
# fitted model because the two cases differ only in the shape of the objective
# along the flagged coordinate, and that is exactly what a mock can state.
struct _OvershotMock
    peak::Float64
end
ContinuousTimeSEM.ctsem_evaluate(m::_OvershotMock, x::AbstractVector;
    gradient::Bool=true, contributions::Bool=false, gradient_method=:adjoint) =
    (value = -sum(abs2, x .- m.peak), gradient = nothing)

@testset "a saturated coordinate that is not a maximum is an overshoot" begin
    # The optimizer overstepped: the objective peaks at 1 and the reported
    # estimate is at 20, where the transform is flat. Pulling the coordinate
    # back improves the objective, so this is not a maximum. This is the shape
    # measured on a binary model -- one L-BFGS iteration to raw 20.9, log
    # likelihood 16 units below the profile peak.
    mock = _OvershotMock(1.0)
    value = -sum(abs2, [20.0] .- 1.0)
    out = ContinuousTimeSEM._ctsem_overshot(mock, [20.0], [1], value, 1e-3)
    @test out.overshot
    @test out.gain > 100

    # And the other half: the data do not identify the coordinate, so the
    # optimizer ran it to the edge from a maximum that really is there. Nothing
    # a pullback can do improves it, so the fit converged.
    atpeak = _OvershotMock(0.0)
    out2 = ContinuousTimeSEM._ctsem_overshot(atpeak, [0.0], [1],
        -sum(abs2, [0.0]), 1e-3)
    @test !out2.overshot
    @test out2.gain == 0.0

    # The saturation flag is not what selects the probe. The default probe
    # orders coordinates by magnitude and never reads the flag, so an empty
    # flag changes nothing about what it finds.
    out3 = ContinuousTimeSEM._ctsem_overshot(mock, [20.0], Int[], value, 1e-3)
    @test out3.overshot
    @test out3.coordinates == [1]

    # Under `:saturation` it is the flag, and an empty one means nothing
    # evaluated and nothing claimed -- the behaviour the switch preserves.
    previous = ContinuousTimeSEM.ctsem_set_overshoot_probe!(:saturation)
    try
        @test ContinuousTimeSEM._ctsem_overshot(mock, [20.0], [1], value, 1e-3).overshot
        flagless = ContinuousTimeSEM._ctsem_overshot(mock, [20.0], Int[], value, 1e-3)
        @test !flagless.overshot
        @test flagless.gain == 0.0
    finally
        ContinuousTimeSEM.ctsem_set_overshoot_probe!(previous)
    end

    # And `:off` claims nothing whatever is handed to it.
    previous = ContinuousTimeSEM.ctsem_set_overshoot_probe!(:off)
    try
        @test !ContinuousTimeSEM._ctsem_overshot(mock, [20.0], [1], value, 1e-3).overshot
    finally
        ContinuousTimeSEM.ctsem_set_overshoot_probe!(previous)
    end
    @test ContinuousTimeSEM._CTSEM_OVERSHOOT_PROBE[] === :magnitude
end

# The end-of-run verdict skips the probe where every coordinate is small and
# nothing is flagged (`_CTSEM_OVERSHOOT_MIN_RAW`). The mock peaks at zero and
# the estimate sits at 1.5, so a probe WOULD find a gain there: what is tested
# is that it is not asked, and that a flag or one large coordinate asks it.
@testset "the end-of-run probe is skipped only where every coordinate is small" begin
    mock = _OvershotMock(0.0)
    verdict(x, flagged) = ContinuousTimeSEM._ctsem_optimise_verdict(mock, x,
        zeros(length(x)), -sum(abs2, x), 1e-9, 1e-9, 0.0, flagged, 1e-8, 1e-6)
    @test !verdict([1.5, -0.5], Int[]).overshot
    @test verdict([1.5, -0.5], [1]).overshot
    @test verdict([2.5, -0.5], Int[]).overshot
    @test ContinuousTimeSEM._ctsem_overshoot_skippable([1.9, -1.9], Int[])
    @test !ContinuousTimeSEM._ctsem_overshoot_skippable([NaN, 0.0], Int[])
end

# With a finish's Hessian in hand the probe pulls back only the coordinates
# that lie in its flat subspace, or that the transforms flag; with none it is
# not run at all, whatever the coordinates' size. See
# `_ctsem_overshoot_candidates`.
@testset "the end-of-run probe pulls back the coordinates the curvature calls flat" begin
    CT = ContinuousTimeSEM
    # A maximised objective's Hessian: curvature 4 and 25 behind the first two
    # coordinates and none behind the third.
    H = -[4.0 0.0 0.0; 0.0 25.0 0.0; 0.0 0.0 0.0]
    @test CT._ctsem_flat_loaded(H) == [3]
    @test CT._ctsem_flat_loaded(-[4.0 0.0; 0.0 25.0]) == Int[]
    # A flat direction through two coordinates names both; a share under the
    # bar names neither of the trusted ones.
    v = [1.0, 1.0, 0.0] ./ sqrt(2)
    U = [v [1.0, -1.0, 0.0] ./ sqrt(2) [0.0, 0.0, 1.0]]
    Hmixed = -(U * Diagonal([0.0, 9.0, 16.0]) * U')
    @test CT._ctsem_flat_loaded(Hmixed) == [1, 2]
    # Candidates: the flat coordinates and the flagged ones, read off the
    # Hessian; unknown without one.
    mock = _OvershotMock(0.0)
    @test CT._ctsem_overshoot_candidates(mock, [2.5, -0.5, 7.0], Int[], H,
        1e-12, 1e-3) == [3]
    @test CT._ctsem_overshoot_candidates(mock, [2.5, -0.5, 7.0], [1], H,
        1e-12, 1e-3) == [1, 3]
    @test CT._ctsem_overshoot_candidates(mock, [2.5, -0.5, 7.0], Int[], nothing,
        1e-12, 1e-3) === nothing
    # The skip rule: known and empty skips at any magnitude; a flag never
    # skips; unknown falls back to the magnitude rule.
    @test CT._ctsem_overshoot_skippable([2.5, -0.5, 7.0], Int[], Int[])
    @test !CT._ctsem_overshoot_skippable([2.5, -0.5, 7.0], Int[], [3])
    @test !CT._ctsem_overshoot_skippable([2.5, -0.5, 7.0], [1], Int[])
    @test !CT._ctsem_overshoot_skippable([2.5, -0.5, 7.0], Int[], nothing)
    # The sets over a pool are that pool's magnitude-ordered prefixes, with a
    # flagged coordinate outside it brought in.
    sets = CT._ctsem_pullback_sets([0.5, -9.0, 2.0, 0.1, -4.0]; among=[3, 5])
    @test sets == [[5], [5, 3]]
    sets = CT._ctsem_pullback_sets([0.5, -9.0, 2.0, 0.1, -4.0], [1]; among=[3, 5])
    @test sets == [[5], [5, 3], [5, 3, 1]]
    @test isempty(CT._ctsem_pullback_sets([0.5, -9.0]; among=Int[]))
    # And the verdict: the mock peaks at zero, so a pullback of any coordinate
    # gains. With the third coordinate the only candidate the probe moves it
    # alone and finds the gain there; with no candidate it is not asked,
    # though the first coordinate is large.
    verdict(x, flagged, candidates) = CT._ctsem_optimise_verdict(mock, x,
        zeros(length(x)), -sum(abs2, x), 1e-9, 1e-9, 0.0, flagged, 1e-8, 1e-6;
        candidates=candidates)
    out = verdict([2.5, -0.5, 7.0], Int[], [3])
    @test out.overshot
    @test out.overshoot.coordinates == [3]
    @test !verdict([2.5, -0.5, 7.0], Int[], Int[]).overshot
    @test verdict([2.5, -0.5, 7.0], Int[], nothing).overshot
    # After the iteration cap the pool is the transforms' alone, Hessian or
    # none (the mock has no transforms, so only the flag), and the verdict
    # does not widen it: below, the third coordinate has nothing to give and
    # the first, which would, is asked only where the search may widen.
    @test CT._ctsem_overshoot_candidates(mock, [2.5, -0.5, 7.0], Int[], nothing,
        1e-12, 1e-3; capped=true) == Int[]
    @test CT._ctsem_overshoot_candidates(mock, [2.5, -0.5, 7.0], [1], nothing,
        1e-12, 1e-3; capped=true) == [1]
    capped(x, candidates; widen) = CT._ctsem_optimise_verdict(mock, x,
        zeros(length(x)), -sum(abs2, x), 1e-9, 1e-9, 0.0, Int[], 1e-8, 1e-6;
        candidates=candidates, widen=widen)
    @test capped([2.5, -0.5, 0.0], [3]; widen=true).overshot
    @test !capped([2.5, -0.5, 0.0], [3]; widen=false).overshot
end

# The reason the probe is not one coordinate at a time. A degenerate corner is
# left by moving a whole block together, and every single-coordinate move out of
# one is worse than staying -- which is what a collapsed population scale and
# its correlations look like, and what made the old probe report those fits as
# maxima. See `_ctsem_overshot`.
struct _JointMock end
ContinuousTimeSEM.ctsem_evaluate(::_JointMock, x::AbstractVector;
    gradient::Bool=true, contributions::Bool=false, gradient_method=:adjoint) =
    (value = -(x[1] - x[2])^2 - 0.01 * sum(abs2, x), gradient = nothing)

@testset "the move out of a degenerate corner is not along a coordinate" begin
    mock = _JointMock()
    estimate = [10.0, 10.0]
    value = ContinuousTimeSEM.ctsem_evaluate(mock, estimate; gradient=false).value
    @test value ≈ -2.0
    # Either coordinate alone is far worse; both together gain 2.
    @test ContinuousTimeSEM.ctsem_evaluate(mock, [0.0, 10.0]; gradient=false).value < -100
    @test ContinuousTimeSEM.ctsem_evaluate(mock, [10.0, 0.0]; gradient=false).value < -100
    @test ContinuousTimeSEM.ctsem_evaluate(mock, [0.0, 0.0]; gradient=false).value ≈ 0.0

    out = ContinuousTimeSEM._ctsem_overshot(mock, estimate, [1], value, 1e-3)
    @test out.overshot
    @test out.coordinates == [1, 2]
    # 1.5, not the 2.0 available at the origin: the probe stops at the first
    # improvement, which here is the half-way pullback. The gain is a lower
    # bound on what is left, and it is reported as one -- the question it
    # answers is whether this is a maximum, and any improvement settles that.
    @test out.gain ≈ 1.5 atol = 1e-8

    # The old probe, on the same point, says maximum. Both coordinates are
    # flagged, so this is not a matter of flagging the right one.
    previous = ContinuousTimeSEM.ctsem_set_overshoot_probe!(:saturation)
    try
        singly = ContinuousTimeSEM._ctsem_overshot(mock, estimate, [1, 2], value, 1e-3)
        @test !singly.overshot
    finally
        ContinuousTimeSEM.ctsem_set_overshoot_probe!(previous)
    end
end

# A second maximum where a transform caps the parameter, from far out. The
# profile log likelihood in drift measured on a two-level Laplace model (400
# subjects in 40 studies, drift -0.5), linearly interpolated: an interior
# maximum at -0.5 and a boundary one at the random walk, 22 nats lower, with a
# valley at -0.1 between them. The fit stopped at raw 11.16, where the drift
# transform has capped it at -1e-6. The relative ladder tries raw 5.6, 2.8 and
# 1.1 (all in or beyond the valley) and then 0 (drift -1.39, far down the other
# side), so only the magnitudes below its 0.1 rung find the way back.
struct _ProfileMock
    drift::Vector{Float64}
    loglik::Vector{Float64}
end
_profile_drift(x) = -(1e-6 + 2 * log1p(exp(-2 * x)))
function _profile_value(m::_ProfileMock, d)
    d <= m.drift[1] && return m.loglik[1]
    d >= m.drift[end] && return m.loglik[end]
    k = searchsortedlast(m.drift, d)
    w = (d - m.drift[k]) / (m.drift[k + 1] - m.drift[k])
    return (1 - w) * m.loglik[k] + w * m.loglik[k + 1]
end
ContinuousTimeSEM.ctsem_evaluate(m::_ProfileMock, x::AbstractVector;
    gradient::Bool=true, contributions::Bool=false, gradient_method=:adjoint) =
    (value = _profile_value(m, _profile_drift(x[1])), gradient = nothing)

@testset "a pullback reaches back past a valley to an interior maximum" begin
    CT = ContinuousTimeSEM
    mock = _ProfileMock(
        [-2.0, -1.0, -0.7, -0.5, -0.35, -0.2, -0.1, -0.05, -0.02, -0.005, 0.0],
        [-3804.5, -3542.0, -3491.2, -3480.2, -3487.3, -3504.7, -3510.2, -3506.4,
         -3503.3, -3502.4, -3502.2])
    estimate = [11.16]
    value = CT.ctsem_evaluate(mock, estimate; gradient=false).value
    # The fixture still needs the new rungs: none of the ladder's own is better.
    @test all(CT.ctsem_evaluate(mock, f .* estimate; gradient=false).value <= value
        for f in CT._CTSEM_PULLBACK_FRACTIONS)
    out = CT._ctsem_overshot(mock, estimate, [1], value, 1e-3)
    @test out.overshot
    @test out.gain > 1
    @test -0.7 < _profile_drift(out.point[1]) < -0.15

    # The rungs are magnitudes of the largest coordinate, between 0.1 and 0,
    # and only when they fall there.
    ladder = CT._ctsem_pullback_fractions(11.16)
    @test ladder[1:3] == [0.5, 0.25, 0.1]
    @test ladder[4:6] ≈ [1.0, 0.5, 0.25] ./ 11.16
    @test ladder[7:end] == collect(CT._CTSEM_PULLBACK_FRACTIONS[4:end])
    @test CT._ctsem_pullback_fractions(2.0) == collect(CT._CTSEM_PULLBACK_FRACTIONS)
end

# One free drift and one free diffusion, with the transforms that matter here:
# `-log1p_exp` saturates in one direction and not the other, and `log1p_exp`
# does the reverse. Built locally rather than borrowed from
# `test_adjoint_gradient_validation.jl`, which has the same shape -- a fixture
# reached across files makes a test depend on the suite's include order, and
# that is the defect `test-julia-convergence.R` was rewritten to remove.
function _backend_saturating_parameters()
    matrices = Symbol[]; rows = Int[]; cols = Int[]
    parnumber = Union{Missing,Int}[]; value = Union{Missing,Float64}[]
    transform = Union{Missing,String}[]
    add!(name, i, j, v, pn, tf) = begin
        push!(matrices, name); push!(rows, i); push!(cols, j)
        push!(parnumber, pn); push!(value, v); push!(transform, tf)
    end
    add!(:DRIFT, 1, 1, missing, 1, "-log1p_exp(param[1])")
    add!(:JAx, 1, 1, missing, 1, "-log1p_exp(param[1])")
    add!(:DIFFUSION, 1, 1, missing, 2, "log1p_exp(param[2])")
    add!(:CINT, 1, 1, 0.0, missing, missing)
    add!(:LAMBDA, 1, 1, 1.0, missing, missing)
    add!(:Jy, 1, 1, 1.0, missing, missing)
    add!(:MANIFESTMEANS, 1, 1, 0.0, missing, missing)
    add!(:MANIFESTVAR, 1, 1, 0.3, missing, missing)
    add!(:T0VAR, 1, 1, 0.5, missing, missing)
    add!(:T0MEANS, 1, 1, 0.0, missing, missing)
    add!(:PARS, 1, 1, 0.0, missing, missing)
    df = DataFrame(matrix=matrices, row=rows, col=cols, parnumber=parnumber,
        value=value, transform=transform)
    ekf_from_data_frame(df)
end

# The relative flatness measure, on a real parameter object rather than a mock,
# because what it has to get right is a *transform* -- and the fixture's drift
# is `-log1p_exp(param[1])`, which is exactly the shape that stalled the fit
# this was written for.
@testset "flatness is measured against a transform's own live value" begin
    sp = _backend_saturating_parameters()
    ratios(v) = ContinuousTimeSEM._ctsem_flat_ratios(sp, v, eachindex(v))

    # At the origin every ratio is 1 by construction: that is the reference.
    at_zero = ratios([0.0, 0.0])
    @test all(isapprox(r, 1.0; atol=1e-12) for r in values(at_zero))

    # Run the drift out to where its transform dies and the ratio collapses,
    # while the diffusion's, which has not moved, stays at one. An absolute
    # floor cannot make that distinction without knowing which transform it is
    # looking at.
    #
    # Negative, not positive. `-log1p_exp(param)` has derivative
    # `-sigmoid(param)`, which goes to zero as `param` goes to *minus*
    # infinity and to one as it grows -- so raw -12 is the dead end and raw +12
    # is the live one, where the ratio is 2 rather than small. Which direction
    # a transform dies in is exactly what a magnitude rule cannot know and this
    # measure does not need to.
    far = ratios([-12.0, 0.0])
    @test far[1] < 1e-4
    @test isapprox(far[2], 1.0; atol=1e-12)
    @test ratios([12.0, 0.0])[1] > 1

    @test ContinuousTimeSEM._ctsem_flat_coordinates(sp, [-12.0, 0.0],
        eachindex([12.0, 0.0]); ratio=1e-3) == [1]
    @test isempty(ContinuousTimeSEM._ctsem_flat_coordinates(sp, [12.0, 0.0],
        eachindex([12.0, 0.0]); ratio=1e-3))
end

# A mock whose maximum is exactly where the flat coordinate sits, so nothing a
# pullback can reach is better. This is `test_state_sampling.jl`'s count model
# in miniature: a fit converging *into* a flat region, which stalled-and-flat
# alone stopped before it arrived.
struct _AtPeakMock end
ContinuousTimeSEM.ctsem_evaluate(::_AtPeakMock, x::AbstractVector;
    gradient::Bool=true, contributions::Bool=false, gradient_method=:adjoint) =
    (value = -sum(abs2, x .- [-12.0, 0.0]), gradient = nothing)

# The conjunction and its hysteresis. Three conditions, and the third is the
# one an earlier version lacked.
@testset "a fit is stopped only when there is somewhere better to go" begin
    sp = _backend_saturating_parameters()
    trace = ContinuousTimeSEM.CTSEMTrace(:objective, :gradient_norm)
    # The flat tail has to be longer than the window, or the window reaches
    # back into the climb and the progress test correctly declines to fire.
    climb = collect(range(-1000.0, -1.0; length = 121))
    for (i, v) in enumerate(vcat(climb, fill(-1.0, 100)))
        ContinuousTimeSEM._record!(trace, i, v, 1.0)
    end
    @test ContinuousTimeSEM._ctsem_stalled(trace, 80, 0.5)
    watch() = ContinuousTimeSEM.CTSEMStallWatch(window=80, cooldown=30)

    # Stalled, nothing flat: slow rather than stuck. Not stopped, and not
    # asked again for the cooldown.
    w = watch()
    @test !ContinuousTimeSEM._ctsem_stall_verdict!(w, trace, 221, _AtPeakMock(),
        sp, [0.0, 0.0], 1:2, 1e-3)
    @test w.triggers == 1
    @test w.quiet_until == 251

    # Inside the cooldown it does not even look.
    @test !ContinuousTimeSEM._ctsem_stall_verdict!(w, trace, 240, _AtPeakMock(),
        sp, [0.0, 0.0], 1:2, 1e-3)
    @test w.triggers == 1

    # After it, it looks again, and a first stage is never stopped on
    # progress alone however long it creeps.
    for iteration in (251, 300, 400, 500)
        @test !ContinuousTimeSEM._ctsem_stall_verdict!(w, trace, iteration,
            _AtPeakMock(), sp, [0.0, 0.0], 1:2, 1e-3)
    end
    @test w.triggers == 5
    @test !w.exhausted

    # Stalled AND flat, but the objective is at its supremum there: still not
    # stopped. Without this the count model over the joint density -- whose
    # drift arrives at raw -18.5 on a flat transform and is a genuine maximum
    # -- was stopped before it arrived and reported as a failed fit.
    peak = watch()
    @test !ContinuousTimeSEM._ctsem_stall_verdict!(peak, trace, 221,
        _AtPeakMock(), sp, [-12.0, 0.0], 1:2, 1e-3)
    @test isempty(peak.flat)
    @test peak.quiet_until == 251          # treated as the slow case

    # Stalled, flat, and somewhere better: stopped, with the coordinate named
    # and the point to resume from in hand.
    stuck = watch()
    @test ContinuousTimeSEM._ctsem_stall_verdict!(stuck, trace, 221,
        _OvershotMock(1.0), sp, [-12.0, 0.0], 1:2, 1e-3)
    @test stuck.flat == [1]
    @test length(stuck.point) == 2
    @test stuck.gain > 0
    # The point is a pullback of the flat coordinate, not of everything.
    @test stuck.point[2] == 0.0
    @test abs(stuck.point[1]) < 12.0

    # No parameter object is not half a conjunction.
    idle = watch()
    @test !ContinuousTimeSEM._ctsem_stall_verdict!(idle, trace, 221,
        _OvershotMock(1.0), nothing, [-12.0, 0.0], 1:2, 1e-3)
end

# A walk off to a limit at infinity: stalled with nothing flat while a
# coordinate far past its prior keeps doubling between triggers, as the
# adequacy tutorial's second-order refits did for hours (`CTSEMStallWatch`,
# "Walking off to a limit"). The fixture's diffusion is softplus, linear on
# its positive arm, so it walks there with nothing flat; on its negative arm,
# which is flat, the overshoot detector stops a fit first.
@testset "a walk off to a limit is stopped and named" begin
    sp = _backend_saturating_parameters()
    trace = ContinuousTimeSEM.CTSEMTrace(:objective, :gradient_norm)
    # The tail creeps 0.16 nats a window: under the half nat that starts a
    # look, over what stops a resumed stage on progress alone, so the walk is
    # the only thing that can stop the resumed watches below.
    climb = collect(range(-1000.0, -1.0; length = 121))
    creep = collect(range(-1.0, -1.0 + 0.002 * 199; length = 200))
    for (i, v) in enumerate(vcat(climb, creep))
        ContinuousTimeSEM._record!(trace, i, v, 1.0)
    end
    watch(; alone = false) = ContinuousTimeSEM.CTSEMStallWatch(window=80,
        cooldown=30, alone=alone)
    # The first trigger has nothing to compare with: the slow case.
    w = watch()
    @test !ContinuousTimeSEM._ctsem_stall_verdict!(w, trace, 221, _AtPeakMock(),
        sp, [0.0, 15.0], 1:2, 1e-3)
    @test !w.diverged
    # Doubled, ten prior sds out, the same sign: stopped, the coordinate named.
    @test ContinuousTimeSEM._ctsem_stall_verdict!(w, trace, 251, _AtPeakMock(),
        sp, [0.0, 31.0], 1:2, 1e-3)
    @test w.diverged
    @test w.flat == [2]
    # Not inside ten, nor across a sign change, nor short of doubling: the rule
    # alone, with no transforms to call either point flat.
    for (a, b) in (([0.0, 4.0], [0.0, 9.0]), ([0.0, 15.0], [0.0, -31.0]),
            ([0.0, 15.0], [0.0, 25.0]))
        v = watch(alone = true)
        @test !ContinuousTimeSEM._ctsem_stall_verdict!(v, trace, 221,
            _AtPeakMock(), nothing, a, 1:2, 1e-3)
        @test !ContinuousTimeSEM._ctsem_stall_verdict!(v, trace, 251,
            _AtPeakMock(), nothing, b, 1:2, 1e-3)
        @test !v.diverged
    end
end

# `ctsem_pullback` is what a caller acts on. The mock's maximum is at the
# origin and the estimate is out at [10, 10], where no single coordinate
# improves and both together do -- the degenerate-corner shape.
@testset "the pullback hands back a point, or says there is none" begin
    mock = _JointMock()
    out = ContinuousTimeSEM.ctsem_pullback(mock, [10.0, 10.0]; tolerance=1e-3)
    @test out.found
    @test out.point == [5.0, 5.0]
    @test out.coordinates == [1, 2]
    @test out.gain > 1

    # At a maximum there is nothing to hand back, and the point it returns is
    # the one it was given rather than a half-formed candidate.
    at_peak = ContinuousTimeSEM.ctsem_pullback(mock, [0.0, 0.0]; tolerance=1e-3)
    @test !at_peak.found
    @test at_peak.point == [0.0, 0.0]
end

# The ladder reaches past zero. A contraction cannot change a sign, and one
# measured escape needed a population correlation to go from -2.358 to +0.327.
# A pinned objective: the primitive a profile point and an escape attempt share.
#
# It has to hold the coordinate *and* keep being the objective it wraps. The
# second half is the one that can break silently: the laplace route overrides
# most of the optimisable protocol -- its own trial predicate, trace columns and
# verbose report -- and a wrapper that let any of that fall back to the generic
# default would still run, still converge, and quietly stop refusing points
# whose inner Newton had not converged.
# A `CTSEMOptimisable`, because that is what `ctsem_pin` requires and the
# requirement is the point: the wrapper forwards the whole optimisable
# protocol, so anything it can wrap has to have one.
struct _PinMock <: ContinuousTimeSEM.CTSEMOptimisable
    seen::Vector{Vector{Float64}}
end
_PinMock() = _PinMock(Vector{Float64}[])
function ContinuousTimeSEM.ctsem_evaluate(m::_PinMock, x::AbstractVector;
        gradient::Bool=true, contributions::Bool=false, gradient_method=:adjoint)
    push!(m.seen, collect(Float64, x))
    value = -sum(abs2, x) / 2
    # `row_loglik` and `subject_loglik` because the result assembly reads both
    # -- the filter routes decompose the likelihood by row and by subject, and
    # this mock has neither, so they are empty rather than absent. The full set
    # `ctsem_optimize` reads off a final evaluation is value, gradient,
    # row_loglik and subject_loglik.
    return (value = value, gradient = gradient ? -collect(Float64, x) : nothing,
        row_loglik = Float64[], subject_loglik = Float64[])
end
ContinuousTimeSEM._ctsem_params(::_PinMock) = nothing
# No transforms behind this mock, so nothing can saturate. Defined because the
# generic `_ctsem_saturated_for` would go looking for `EKFParameters`, and
# because the pinned wrapper forwards this rather than rebuilding it -- which
# is what the forwarding is for.
ContinuousTimeSEM._ctsem_saturated_for(::_PinMock, minimizer) = Int[]

@testset "a pinned objective holds its coordinates and stays itself" begin
    inner = _PinMock()
    pinned = ContinuousTimeSEM.ctsem_pin(inner, [2], [5.0])

    # The inner objective is evaluated at the pinned value whatever the
    # optimiser hands in, so the pin cannot be walked past.
    out = ContinuousTimeSEM.ctsem_evaluate(pinned, [1.0, -3.0])
    @test inner.seen[end] == [1.0, 5.0]
    @test out.value ≈ -(1.0^2 + 5.0^2) / 2

    # And the gradient comes back zero there, which is what actually holds it:
    # L-BFGS builds its direction from gradients and secant pairs, and a
    # coordinate contributing zero to both keeps what it started with.
    @test out.gradient[1] ≈ -1.0
    @test out.gradient[2] == 0.0

    # A gradient-free evaluation is not given one.
    @test ContinuousTimeSEM.ctsem_evaluate(pinned, [1.0, -3.0];
        gradient=false).gradient === nothing

    # The probe path expands too, or the pullback would measure the objective
    # at a point the fit can never reach.
    @test ContinuousTimeSEM._ctsem_probe_value(pinned, [1.0, -3.0]) ≈
        ContinuousTimeSEM._ctsem_probe_value(inner, [1.0, 5.0])

    # A pinned coordinate is out of the saturation range: it cannot saturate or
    # overshoot, because it cannot move, and leaving it in would let the
    # pullback report a gain from moving something this objective holds still.
    @test ContinuousTimeSEM._ctsem_saturation_range(pinned, [0.0, 0.0]) == [1]
    @test collect(ContinuousTimeSEM._ctsem_saturation_range(inner, [0.0, 0.0])) == [1, 2]

    # The route's own methods are forwarded rather than reimplemented. The
    # label is the one thing deliberately changed, so a progress line says
    # which stage this is.
    @test occursin("pinned", ContinuousTimeSEM._ctsem_optimise_label(pinned))
    @test ContinuousTimeSEM._ctsem_params(pinned) === ContinuousTimeSEM._ctsem_params(inner)

    # Validated at construction, not at the first evaluation: a misspelled
    # index should cost nothing rather than a whole optimisation that pinned
    # the wrong coordinate.
    @test_throws ArgumentError ContinuousTimeSEM.ctsem_pin(inner, [1, 1], [0.0, 0.0])
    @test_throws ArgumentError ContinuousTimeSEM.ctsem_pin(inner, [1], [0.0, 1.0])
    @test_throws ArgumentError ContinuousTimeSEM.ctsem_pin(inner, [1], [NaN])
    @test_throws ArgumentError ContinuousTimeSEM.ctsem_pin(inner, [0], [0.0])
end

@testset "a pinned optimisation is a profile point" begin
    # The definition: maximise over everything else with one coordinate fixed.
    # The constrained maximum is below the free one and the gap is what the
    # profile reports -- here exactly `p^2 / 2`, because the coordinates are
    # independent in this objective.
    inner = _PinMock()
    for at in (0.5, 1.0, 2.0)
        pinned = ContinuousTimeSEM.ctsem_pin(inner, [2], [at])
        result = ContinuousTimeSEM.ctsem_optimize(pinned, [0.0, 0.0];
            maxiter=200, verbose=false, progress=false)
        best = collect(Float64, result.minimizer)
        # The free coordinate finds its own optimum...
        @test isapprox(best[1], 0.0; atol=1e-6)
        # ...and the drop from the free maximum is the pinned coordinate's own
        # contribution, which is what a profile measures.
        @test isapprox(result.maximum_loglik, -at^2 / 2; atol=1e-6)
    end
end

@testset "the pullback fractions include reflections" begin
    fractions = ContinuousTimeSEM._CTSEM_PULLBACK_FRACTIONS
    @test any(f -> f < 0, fractions)
    @test -1.0 in fractions          # a pure sign flip
    @test 0.0 in fractions
    @test issorted(fractions; rev=true)
end

# The stall rule, on the shape it was written for. A trace rather than a fit,
# because what the rule reads is a sequence of objective values and the whole
# question is which sequences it calls stalled -- a fit would take a quarter of
# an hour to produce one of them.
@testset "a run that has stopped converging is stalled" begin
    trace_of(values) = begin
        t = ContinuousTimeSEM.CTSEMTrace(:objective, :gradient_norm)
        for (i, v) in enumerate(values)
            ContinuousTimeSEM._record!(t, i, v, 1.0)
        end
        t
    end
    stalled(values, window = 80, bar = ContinuousTimeSEM._CTSEM_STALL_LOOK) =
        ContinuousTimeSEM._ctsem_stalled(trace_of(values), window, bar)

    # The measured fit: 4749 nats climbed, then eighty iterations that moved
    # 0.0155. Its own numbers, so a change to the rule that stopped catching
    # this fails here rather than in a quarter of an hour of wall clock.
    climb = collect(range(-8470.0, -3721.05; length = 241))
    plateau = collect(range(-3721.04874, -3721.03329; length = 80))
    @test stalled(vcat(climb, plateau))
    # And not while it was still climbing.
    @test !stalled(climb)

    # The window's own gain decides, not how far the fit came to it: the same
    # plateau after a climb of a tenth of a nat, or after none, is stalled
    # alike, and a window that gains 0.65 nats is not, whatever came before.
    @test stalled(vcat(collect(range(-3721.15, -3721.05; length = 241)), plateau))
    @test stalled(fill(-5.0, 200))
    @test !stalled(vcat(climb, collect(range(-3721.0, -3720.4; length = 80))))
    @test !stalled(vcat(collect(range(-3721.06, -3721.05; length = 241)),
        collect(range(-3721.0, -3720.4; length = 80))))

    # Fewer rows than the window: nothing to say yet.
    @test !stalled(collect(1.0:50.0))

    # Off, by the control the R side exposes as `optimcontrol$stallwindow = 0`.
    @test !stalled(vcat(climb, plateau), 0)

    # The window is what it says: the same plateau is not stalled when the rule
    # is asked to look further back than the plateau is long.
    @test !stalled(vcat(climb, plateau), 200)
end

@testset "the pullback sets are magnitude-ordered prefixes" begin
    sets = ContinuousTimeSEM._ctsem_pullback_sets([0.5, -9.0, 2.0, 0.1, -4.0])
    # Ordered by |raw|: 2 (9), 5 (4), 3 (2), 1 (0.5), 4 (0.1).
    @test length.(sets) == [1, 2, 3, 4, 5]
    @test sets[1] == [2]
    @test sets[2] == [2, 5]
    @test sets[3] == [2, 5, 3]
    @test sort(sets[5]) == [1, 2, 3, 4, 5]
    # Every set is a prefix of the next. Every size is present, which is what
    # a geometric ladder gave up and what dataset 12's escaping set of three
    # needed -- see `_ctsem_pullback_sets`.
    for i in 1:(length(sets) - 1)
        @test sets[i] == sets[i + 1][1:length(sets[i])]
    end
    # One coordinate, and none.
    @test ContinuousTimeSEM._ctsem_pullback_sets([3.0]) == [[1]]
    @test isempty(ContinuousTimeSEM._ctsem_pullback_sets(Float64[]))
end

@testset "the line search names a jump rather than backtracking through it" begin
    C = ContinuousTimeSEM
    # A quadratic that jumps by 0.3 the moment the point leaves where it
    # starts: a Laplace fit at a point where a unit's inner solve stopped on a
    # shoulder, every step off it losing the shoulder's mass. Its minimum is
    # 0.14 away, so no step gains as much as the jump costs.
    x0 = [1.0, -2.0]
    a = x0 .- 0.1
    jumpy! = function (F, G, x)
        G === nothing || (G .= x .- a)
        F === nothing && return nothing
        return 0.5 * sum(abs2, x .- a) + (x == x0 ? 0.0 : 0.3)
    end
    jump = C.CTSEMJump()
    r = C._ctsem_lbfgs(jumpy!, x0; maxiter=50, jump=jump)
    @test r.linesearch_failed
    @test jump.seen
    @test jump.alpha_hi >= 4 * jump.alpha_lo
    @test isapprox(jump.excess, 0.3; atol=0.02)
    @test (r.iterations, r.minimizer) == (0, x0)
    # Unwatched, it backtracks to the end and still takes no step: one below
    # the point's resolution passed the Armijo test, and is not a step.
    plain = C._ctsem_lbfgs(jumpy!, x0; maxiter=50)
    @test plain.linesearch_failed
    @test (plain.iterations, plain.minimizer) == (0, x0)
    # A smooth objective, watched, converges as it would and sees no jump.
    smooth! = function (F, G, x)
        G === nothing || (G .= x)
        F === nothing ? nothing : 0.5 * sum(abs2, x)
    end
    quiet = C.CTSEMJump()
    s = C._ctsem_lbfgs(smooth!, x0; maxiter=50, g_tol=1e-10, jump=quiet)
    @test s.g_converged
    @test !quiet.seen
    # A jump under a curvature that dwarfs it at the search's longer trials, as
    # on the affect pilot: from the origin the first trial's step is 0.1, where
    # a quadratic's excess is 12.5 against the jump's 0.5 a thousandth of the
    # way along, and nothing past the jump gains as much as it costs, so the
    # optimum is its edge. Read against the square of the step, the jump is
    # named within two iterations; read at a hundredth of the length, the
    # curvature hid it until the run had crept to the edge, thirteen.
    steep! = function (F, G, x)
        G === nothing || (G .= 2.5e5 .* (x .- 1e-3))
        F === nothing && return nothing
        return 1.25e5 * (x[1] - 1e-3)^2 + (x[1] > 1e-4 ? 0.5 : 0.0)
    end
    hidden = C.CTSEMJump()
    h = C._ctsem_lbfgs(steep!, [0.0]; maxiter=50, jump=hidden)
    @test hidden.seen
    @test h.iterations <= 3
    @test isapprox(hidden.excess, 0.5; rtol=0.2)
    @test h.minimizer[1] <= 1e-4
    @test C._ctsem_jump_excess(1e-3, 1.18, 1e-2, 1.65)
    @test !C._ctsem_jump_excess(1e-3, 1.0 * 1e-6, 1e-2, 1.0 * 1e-4)
    @test !C._ctsem_jump_excess(4e-3, 1.0, 1e-2, 1.0)
end

@testset "the diagonal L-BFGS scaling learns each coordinate's curvature" begin
    C = ContinuousTimeSEM
    rng = Random.MersenneTwister(3)
    a = exp10.(range(-3, 3; length=12))      # curvatures six orders apart
    # On a separable quadratic the true diagonal is a fixed point of the
    # rescaled update, whatever the pair.
    for _ in 1:5
        s = randn(rng, 12)
        B = C._ctsem_lbfgs_diagonal!(copy(a), s, a .* s, ones(12))
        @test B ≈ a rtol=1e-10
    end
    # From the metric's shape it stays positive. (It does not approach the
    # truth quickly from random pairs -- a factor of ~1000 off after 200 --
    # which is not what it is for: the pairs L-BFGS feeds it follow the path.)
    B = nothing
    for _ in 1:200
        s = randn(rng, 12)
        B = C._ctsem_lbfgs_diagonal!(B, s, a .* s, ones(12))
        @test all(>(0), B)
    end
    # L-BFGS with it reaches the minimum of the ill-conditioned quadratic in
    # fewer iterations than with one secant ratio: measured 55 against 133 at
    # the default memory, and 67 against no convergence in 5000 at memory 3.
    fg! = function (F, G, x)
        G === nothing || (G .= a .* x)
        F === nothing ? nothing : 0.5 * sum(a .* x .^ 2)
    end
    x0 = fill(1.0, 12)
    plain = C._ctsem_lbfgs(fg!, x0; memory=20, maxiter=2000, g_tol=1e-8)
    diag = C._ctsem_lbfgs(fg!, x0; memory=20, maxiter=2000, g_tol=1e-8, diagonal=true)
    @test plain.g_converged && diag.g_converged
    @test diag.iterations < plain.iterations
    @test maximum(abs, diag.minimizer) < 1e-4
end

@testset "a cold L-BFGS run's moves grow at most growth-fold per coordinate" begin
    C = ContinuousTimeSEM
    a = 10.0 .^ range(-2, 2; length=8)
    target = collect(range(-1, 2; length=8))
    # The accepted points: each the last point whose gradient was taken
    # before the callback hears of its step.
    function path(growth; pairs=nothing)
        last = Ref(zeros(8))
        points = Vector{Vector{Float64}}()
        fg! = function (F, G, x)
            G === nothing || (last[] = copy(x); G .= a .* (x .- target))
            F === nothing ? nothing : 0.5 * sum(a .* (x .- target) .^ 2)
        end
        cb = state -> (push!(points, copy(last[])); false)
        r = C._ctsem_lbfgs(fg!, zeros(8); maxiter=300, g_tol=1e-8,
            diagonal=true, growth=growth, pairs=pairs, callback=cb)
        return r, points
    end
    # Whether every move stays within `growth` times its coordinate's longest
    # earlier move, floored at a tenth of the longest earlier move of any.
    function within(points, growth)
        reachv = abs.(points[2] .- points[1])
        for k in 2:(length(points) - 1)
            d = abs.(points[k + 1] .- points[k])
            lim = growth .* max.(reachv, 0.1 * maximum(reachv))
            all(d .<= lim .* (1 + 1e-10) .+ 1e-14) || return false
            reachv = max.(reachv, d)
        end
        return true
    end
    capped, cpoints = path(2.0)
    free, fpoints = path(0.0)
    @test capped.g_converged && free.g_converged
    @test maximum(abs, capped.minimizer .- target) < 1e-4
    @test within(cpoints, 2.0)
    # The problem is one where the uncapped run does take a longer step.
    @test !within(fpoints, 2.0)
    # A run handed curvature is not capped: from the free run's pairs it
    # follows the same path with the cap as without it.
    warm, wpoints = path(2.0; pairs=free.memory)
    warm0, w0points = path(0.0; pairs=free.memory)
    @test wpoints == w0points
    # A run handed an inverse takes its first step on it. Where that step is
    # taken whole, nothing is held: with the cap or without, the same path.
    # Where its full length is refused -- here the identity, the wrong shape
    # for curvatures from 0.01 to 100, and a target closer than the first
    # step's unit length -- the run is held from its second step.
    function hpath(growth, inverse, goal)
        last = Ref(zeros(8))
        points = Vector{Vector{Float64}}()
        fg! = function (F, G, x)
            G === nothing || (last[] = copy(x); G .= a .* (x .- goal))
            F === nothing ? nothing : 0.5 * sum(a .* (x .- goal) .^ 2)
        end
        cb = state -> (push!(points, copy(last[])); false)
        r = C._ctsem_lbfgs(fg!, zeros(8); maxiter=300, g_tol=1e-8, growth=growth,
            inverse=inverse, callback=cb)
        return r, points
    end
    flat = Matrix(1.0I, 8, 8)
    whole2, wholep2 = hpath(2.0, flat, target)
    whole0, wholep0 = hpath(0.0, flat, target)
    @test wholep2 == wholep0
    near = 0.1 .* target
    held, heldp = hpath(2.0, flat, near)
    unheld, unheldp = hpath(0.0, flat, near)
    @test held.g_converged && unheld.g_converged
    @test maximum(abs, held.minimizer .- near) < 1e-4
    @test within(heldp, 2.0)
    @test !within(unheldp, 2.0)
end

# A sum over units for the batch test below: unit k's log likelihood is
# -|x - c_k|^2 / 2, except that a unit marked `bad` cannot be evaluated where
# x[1] > 0.5. The methods are the few a batch reads of its objective.
if !isdefined(@__MODULE__, :_BatchToy)
    struct _BatchToy
        centres::Vector{Vector{Float64}}
        bad::Vector{Bool}
    end
    function ContinuousTimeSEM.ctsem_subject_gradients(o::_BatchToy, x::AbstractVector)
        S = reduce(vcat, [permutedims(c .- x) for c in o.centres])
        value = -sum(sum(abs2, c .- x) for c in o.centres) / 2
        if any(o.bad) && x[1] > 0.5
            S[o.bad, :] .= NaN
            value = NaN
        end
        return (value=value, scores=S)
    end
    ContinuousTimeSEM._ctsem_batch_nsubjects(o::_BatchToy) = length(o.centres)
    ContinuousTimeSEM._ctsem_prior_objective(o::_BatchToy) = o
    ContinuousTimeSEM._ctsem_log_prior(o::_BatchToy, x) = 0.0
    ContinuousTimeSEM._ctsem_log_prior_gradient!(g, o::_BatchToy, x) = g
    ContinuousTimeSEM._ctsem_subset_objective(o::_BatchToy, idx::AbstractVector{<:Integer}) =
        _BatchToy(o.centres[idx], o.bad[idx])
end

@testset "a grown batch that cannot evaluate the point goes back to one it can" begin
    C = ContinuousTimeSEM
    # Seven units centred near x1 = 1.3 and an eighth at x1 = -8 that cannot
    # be evaluated past x1 = 0.5; the full optimum is at x1 = 0.2. The batch
    # starts on the first two and takes the eighth last, so it has carried the
    # fit past 0.5 when the eighth joins.
    centres = [[1.0 + 0.1k, 0.2 * (-1)^k] for k in 1:7]
    push!(centres, [-8.0, 0.0])
    full = _BatchToy(centres, [fill(false, 7); true])
    calls = Tuple{Int,Bool}[]   # each evaluation: its units, and whether refused
    trial = function (o, F, G, x)
        r = C.ctsem_subject_gradients(o, x)
        push!(calls, (length(o.centres), !isfinite(r.value)))
        if !isfinite(r.value)
            G === nothing || fill!(G, NaN)
            return F === nothing ? nothing : floatmax(Float64) / 1e8
        end
        G === nothing || (G .= -vec(sum(r.scores; dims=1)))
        F === nothing ? nothing : -r.value
    end
    fg! = (F, G, x) -> trial(full, F, G, x)
    m = 2
    batch = C.CTSEMBatch(full, C._ctsem_subset_objective(full, 1:m), collect(1:8), m, 8,
        8, 0.25, trial, [m], [0], nothing, Float64[])
    r = C._ctsem_lbfgs(fg!, [0.0, 0.0]; maxiter=200, g_tol=1e-8, batch=batch)
    # The eighth unit joined at a point it refuses, which the run left.
    first8 = findfirst(c -> c[1] == 8, calls)
    @test first8 !== nothing && calls[first8][2]
    @test r.batch_sizes[end] == 8
    @test r.minimum < C._CTSEM_REFUSED
    @test r.g_converged
    @test r.minimizer ≈ sum(centres) ./ 8 atol = 1e-6
end

@testset "the sgd phase climbs an ill-conditioned problem and hands over on its progress rule" begin
    C = ContinuousTimeSEM
    # Minimised: a quadratic with curvatures five orders apart, offset so the
    # start is far from the optimum in every coordinate.
    a = exp10.(range(-2, 3; length=10))
    c = fill(3.0, 10)
    fg! = function (F, G, x)
        G === nothing || (G .= a .* (x .- c))
        F === nothing ? nothing : 0.5 * sum(a .* (x .- c) .^ 2)
    end
    f0 = 0.5 * sum(a .* c .^ 2)
    seen = Int[]
    r = C._ctsem_sgd(fg!, zeros(10); maxiter=3000,
        callback=st -> (push!(seen, st.iteration); false))
    # It climbed most of the way, returned its best point with that point's
    # value, and the callback saw the start and then each iteration in order.
    @test r.minimum < 1e-3 * f0
    @test r.minimum ≈ 0.5 * sum(a .* (r.minimizer .- c) .^ 2)
    @test seen == [0; 2:r.iterations]
    @test r.f_calls == r.g_calls
    # No coordinate moved more than the cap in one step.
    steps = Float64[]
    prev = zeros(10)
    tracked = function (F, G, x)
        push!(steps, maximum(abs, x .- prev)); prev .= x
        fg!(F, G, x)
    end
    C._ctsem_sgd(tracked, zeros(10); maxiter=200)
    @test maximum(steps) <= 0.5 + 1e-12
    # The progress rule ends the phase far sooner than sgd()'s own absolute one,
    # well short of the optimum, which is left to L-BFGS.
    early = C._ctsem_sgd(fg!, zeros(10); maxiter=3000, progress=1e-2)
    @test early.iterations < r.iterations
    @test early.minimum < 0.1 * f0
    # An objective that refuses every step ends the phase rather than looping.
    refuse = function (F, G, x)
        G === nothing || (G .= a .* (x .- c))
        F === nothing ? nothing : (x == zeros(10) ? f0 : 1e300)
    end
    stuck = C._ctsem_sgd(refuse, zeros(10); maxiter=100)
    @test stuck.linesearch_failed
    @test stuck.minimizer == zeros(10)
end

@testset "beyond the dense prefixes the pullback sets double" begin
    C = ContinuousTimeSEM
    n = 100
    x = collect(Float64, n:-1:1)   # already in |raw| order: coordinate k is rank k
    sets = C._ctsem_pullback_sets(x; dense=4)
    @test length.(sets) == [1, 2, 3, 4, 8, 16, 32, 64, 100]
    for i in 1:(length(sets) - 1)
        @test sets[i] == sets[i + 1][1:length(sets[i])]
    end
    # A flagged coordinate inside the dense prefixes adds nothing; one ranked
    # beyond them is tried as a set of its own, with the others flagged.
    @test C._ctsem_pullback_sets(x, [2]; dense=4) == sets
    withflag = C._ctsem_pullback_sets(x, [70, 3]; dense=4)
    @test withflag[5] == [3, 70]
    @test withflag[[1:4; 6:end]] == sets
    # At the default a 16-parameter model keeps every prefix, and a 715-parameter
    # one is probed in 22 sets rather than 715.
    @test length(C._ctsem_pullback_sets(randn(16))) == 16
    @test length(C._ctsem_pullback_sets(randn(715))) == 16 + 5 + 1
end

@testset "the overshoot probe reports each set and stops on an interrupt" begin
    C = ContinuousTimeSEM
    seen = Tuple{Int,Int}[]
    # `nothing` refuses every point, so every set is tried and nothing is found.
    out = C._ctsem_overshot(nothing, collect(Float64, 40:-1:1), Int[], 0.0, 1e-3;
        progress=(d, t) -> push!(seen, (d, t)))
    @test !out.overshot
    total = length(C._ctsem_pullback_sets(zeros(40)))
    @test seen == [(i, total) for i in 0:(total - 1)]
    # R's request to stop is a file; set it by hand rather than through
    # `ctsem_set_interrupt!`, which also detaches the process from its console.
    flag = tempname(); touch(flag)
    saved = (C._CTSEM_INTERRUPT_FILE[], C._CTSEM_PARENT_PID[])
    C._CTSEM_INTERRUPT_FILE[] = flag; C._CTSEM_PARENT_PID[] = 0
    C._CTSEM_INTERRUPT_NEXT[] = 0.0
    try
        @test_throws InterruptException C._ctsem_overshot(nothing,
            collect(Float64, 40:-1:1), Int[], 0.0, 1e-3)
    finally
        C._CTSEM_INTERRUPT_FILE[], C._CTSEM_PARENT_PID[] = saved
        C._CTSEM_INTERRUPT_NEXT[] = 0.0; C._CTSEM_INTERRUPT_SEEN[] = false
        rm(flag; force=true)
    end
end


# The convergence criterion. `converge_tol` is in nats and what is tested
# against it is the objective still available, so these are about units and
# about what the verdict refuses to look at, not about one model's numbers.
#
# `_ctsem_optimise_verdict` needs no usable objective here. The probe does now
# evaluate whatever it is handed -- it no longer returns early on an empty
# saturation flag, and the estimate is put at raw 3 so that the magnitude gate
# (`_CTSEM_OVERSHOOT_MIN_RAW`) does not skip it -- but `nothing` has no
# `ctsem_evaluate` method, so every probe point is refused and no gain is
# claimed. That is the same guard a real objective's non-finite point gets,
# exercised on the cheapest possible objective, and it leaves the convergence
# rule testable on its own.
@testset "convergence is judged on the objective still available" begin
    verdict(gain, last = Inf; g = 1.0e3, tol = 1.0e-6) =
        ContinuousTimeSEM._ctsem_optimise_verdict(nothing, [3.0], [0.0],
            -1483.0, g, gain, last, Int[], 1e-8, tol)

    # Below the tolerance is converged, above it is not -- and the gradient is
    # a thousand in both, which is the point: it is not consulted.
    @test verdict(1.0e-9).converged_enough
    @test !verdict(1.0e-3).converged_enough
    @test verdict(1.0e-9; g = 1.0e9).converged_enough

    # Either condition suffices, and the second is the one that carries a fit
    # whose metric has been corrupted by a flat direction: measured on a
    # saturated fit, `1/2 g'Bg` read 1.002 where the exact gap was 2.1e-15,
    # while its last iteration gained nothing at all.
    @test verdict(1.002, 0.0).converged_enough
    @test !verdict(1.002, 0.093).converged_enough

    # The tolerance is absolute, in nats. A log likelihood difference is a
    # likelihood ratio, so it means the same thing at any N and needs no scale
    # -- which is why nothing here divides by the objective.
    @test verdict(2.0e-6; tol = 1.0e-6).converged_enough == false
    @test verdict(2.0e-6; tol = 1.0e-5).converged_enough

    # A run with neither quantity yet has `Inf` for both, so a fit that took no
    # step cannot pass on an uninitialised number.
    @test !verdict(Inf, Inf).converged_enough

    # A NaN gradient is refused even with nothing left to gain: `Optim` can set
    # its own flag on an earlier iterate, and `NaN <= tolerance` is false, so
    # this is tested rather than inferred. One draw in ten reported convergence
    # this way.
    @test !verdict(1.0e-9; g = NaN).converged_enough
end



# A trial point that throws for a numerical reason is rejected. One that throws
# because the code is wrong must not be: a caught `MethodError` once turned a
# refactor into a NaN quadrature gap and an identity sampler metric, and the
# same catch sat around every optimiser trial point.
struct _ThrowMock <: ContinuousTimeSEM.CTSEMOptimisable
    err::Any
end
ContinuousTimeSEM.ctsem_evaluate(m::_ThrowMock, x::AbstractVector; kwargs...) =
    throw(m.err)

@testset "a trial point rejects numerical failures and rethrows bugs" begin
    trial(err) = ContinuousTimeSEM._ctsem_optimise_trial(_ThrowMock(err),
        [0.0], true, :adjoint, 1e10, nothing)

    numerical = trial(DomainError(-1.0, "log of a negative"))
    @test numerical.evaluated === nothing
    @test numerical.valid == false
    @test trial(ArgumentError("matrix is not positive definite")).valid == false

    @test_throws MethodError trial(MethodError(+, ("a",)))
    @test_throws UndefVarError trial(UndefVarError(:nowhere))
    @test_throws BoundsError trial(BoundsError([1], 2))
    @test_throws InterruptException trial(InterruptException())

    # From a spawned region the error arrives wrapped, and the wrapper is not
    # what decides.
    task = @task throw(MethodError(+, ("a",)))
    schedule(task)
    wrapped = try
        wait(task)
        nothing
    catch err
        err
    end
    @test wrapped isa TaskFailedException
    @test ContinuousTimeSEM._ctsem_must_propagate(wrapped)
    @test !ContinuousTimeSEM._ctsem_must_propagate(DomainError(-1.0))
end


# ------------------------------------------------------------------ the endgame
#
# The finish (`_ctsem_newton_finish`) on objectives whose shape is known, so each
# property is asserted where it can only hold for the reason given. Several of
# these moved here from R's test-backend-optimgap.R on 2026-09-25 with the steps
# they tested -- the flat-direction probe, the ladder along negative curvature,
# the damped step's line search -- which moved into the engine then.

# The maximised objective, its gradient and its Hessian, each given, so a test
# can hand the finish curvature that is wrong on purpose. Counts what the value
# path and the Hessian cost.
struct _EndgameMock <: ContinuousTimeSEM.CTSEMOptimisable
    value::Function
    gradient::Function
    hessian::Function
    calls::Base.RefValue{Int}
    hessians::Base.RefValue{Int}
end
_endgame_mock(f; g = x -> ForwardDiff.gradient(f, x),
    h = x -> ForwardDiff.hessian(f, x)) = _EndgameMock(f, g, h, Ref(0), Ref(0))
function ContinuousTimeSEM.ctsem_evaluate(m::_EndgameMock, x::AbstractVector;
        gradient::Bool=true, contributions::Bool=false, gradient_method=:adjoint)
    m.calls[] += 1
    y = collect(Float64, x)
    return (value = m.value(y), gradient = gradient ? m.gradient(y) : nothing,
        row_loglik = Float64[], subject_loglik = Float64[])
end
function ContinuousTimeSEM.ctsem_hessian(m::_EndgameMock, x::AbstractVector;
        chunk::Integer=0, progress=nothing)
    m.hessians[] += 1
    return Matrix{Float64}(m.hessian(collect(Float64, x)))
end
ContinuousTimeSEM._ctsem_params(::_EndgameMock) = nothing
ContinuousTimeSEM._ctsem_saturated_for(::_EndgameMock, minimizer) = Int[]
# A route whose Hessian is cheap and exact, so `ctsem_optimize` finishes on it
# as it does on the marginal route.
ContinuousTimeSEM._ctsem_finish_curvature(::_EndgameMock) = :exact
ContinuousTimeSEM._ctsem_cheap_hessian(::_EndgameMock) = true

# The finish from `x0`, on the optimiser's own trial path.
function _endgame_run(m, x0; kwargs...)
    fg! = ContinuousTimeSEM._ctsem_trial_closure(m, :adjoint)
    x = collect(Float64, x0)
    G = zeros(length(x))
    f = fg!(0.0, G, x)
    return ContinuousTimeSEM._ctsem_newton_finish(m, x, f, G, fg!; kwargs...)
end

@testset "the flat probe reports the best actual gain, and zero when there is none" begin
    probe = ContinuousTimeSEM._ctsem_flat_probe
    # A likelihood rising along the direction: the probe has to find it and say
    # how far it went, because that number is what a norm of the gradient
    # cannot give.
    rising = x -> 3 * x[2]
    found = probe(rising, [0.0, 0.0], 0.0, [0.0, 1.0])
    @test found.gain == 12          # the longest step, 4, times 3
    @test found.length == 4
    @test probe(x -> -3 * x[2], [0.0, 0.0], 0.0, [0.0, 1.0]).gain == 0
    # A direction of length zero is nothing to probe, not an error.
    none = probe(rising, [0.0, 0.0], 0.0, [0.0, 0.0])
    @test none.gain == 0
    @test isempty(none.direction)
    @test none.evaluations == 0
    # A point the route refuses is a step not taken, not a failed
    # certification.
    @test probe(x -> -Inf, [0.0, 0.0], 0.0, [0.0, 1.0]).gain == 0
end

@testset "a flat direction that still gains says what the probe measured" begin
    # AnomAuth S1 from default starts, in miniature: a gain of 5.5e-05 at a
    # quarter of a unit and less further out. The length that gave it, the
    # longest the objective could be evaluated at, and the unit direction are
    # what the verdict's message reads (`.ctBackendFlatGainReason()` in R).
    bump = x -> x[2] <= 0.25 ? 2.2e-4 * x[2] : 5.5e-5 - 1e-5 * (x[2] - 0.25)
    out = ContinuousTimeSEM._ctsem_flat_probe(bump, [0.0, 0.0], 0.0, [0.0, 3.0])
    @test out.gain ≈ 5.5e-5
    @test out.length == 0.25
    @test out.longest == 4
    @test out.direction == [0.0, 1.0]
    # The longest length is the longest the objective could be evaluated at,
    # not the longest asked for: refused beyond 2, the probe looked no further
    # than 1.
    short = ContinuousTimeSEM._ctsem_flat_probe(x -> x[2] > 2 ? -Inf : bump(x),
        [0.0, 0.0], 0.0, [0.0, 1.0])
    @test short.longest == 1
end

# Whether the mock's route names a jump's units (`_ctsem_jump_units`), and
# which: a Laplace route names the units whose terms moved with where their
# inner solves stopped; the mock names unit 2, or none.
const _ENDGAME_JUMP_NAMES = Ref(true)
ContinuousTimeSEM._ctsem_jump_units(m::_EndgameMock, jump) = _ENDGAME_JUMP_NAMES[] ?
    (units=[2], changes=[-jump.excess], point_units=[0], point_values=zeros(1, 1)) :
    nothing

@testset "the finish names a jump its steps creep along rather than crossing it" begin
    C = ContinuousTimeSEM
    # A quadratic whose value is 0.3 higher within 1e-6 of where the finish
    # starts: a Laplace unit whose inner solve reaches a better mode only at
    # isolated points. The maximum is 0.14 away, worth 0.01, so every step
    # off the spike loses, and only steps below its width are taken.
    x0 = [1.0, -2.0]
    a = x0 .+ 0.1
    spike = x -> -0.5 * sum(abs2, x .- a) - (sqrt(sum(abs2, x .- x0)) > 1e-6 ? 0.3 : 0.0)
    m = _endgame_mock(spike)
    jump = C.CTSEMJump()
    out = _endgame_run(m, x0; jump=jump, probe=false)
    @test out.jumped !== nothing
    @test out.jumped.units == [2]
    @test out.hessian === nothing
    @test jump.seen
    @test (jump.alpha_hi, jump.alpha_lo) == (C._CTSEM_FINISH_JUMP_RATIO, 1.0)
    @test isapprox(jump.excess, 0.3; atol=0.01)
    # Where the steps stood: on the spike, three creeping steps in at most.
    @test sqrt(sum(abs2, out.x .- x0)) < 1e-6
    @test out.steps <= 3
    # Unwatched, the steps creep on the spike as long as the finish lets them.
    plain = _endgame_run(m, x0; probe=false)
    @test plain.jumped === nothing
    @test sqrt(sum(abs2, plain.x .- x0)) < 1e-6
    # A jump the route names nothing for ends the watch, and the steps go on
    # as they would unwatched.
    _ENDGAME_JUMP_NAMES[] = false
    try
        unnamed = _endgame_run(m, x0; jump=C.CTSEMJump(), probe=false)
        @test unnamed.jumped === nothing
        @test unnamed.steps == plain.steps
        @test unnamed.x == plain.x
    finally
        _ENDGAME_JUMP_NAMES[] = true
    end
    # A smooth objective whose curvature the model puts at a millionth of its
    # own: every search shrinks its step a hundredfold and more, past refused
    # trials, and the test along one line finds the shortfall growing with
    # the square of the step -- no jump -- and the finish converges.
    smooth = x -> -0.5 * sum(abs2, x .- a)
    flat = _endgame_mock(smooth; h = x -> -1e-6 * Matrix{Float64}(I, 2, 2))
    quiet = C.CTSEMJump()
    s = _endgame_run(flat, x0; jump=quiet, probe=false, curvature=:chord, tol=1e-12)
    @test s.jumped === nothing
    @test !quiet.seen
    @test s.x ≈ a atol=1e-4
end

@testset "the finish sees a jump whose searches start near its scale" begin
    C = ContinuousTimeSEM
    # The affect pilot's creep (v3_sub40ns from its 11th finish step, dev4):
    # each step lands where a unit's inner solve keeps a better mode that any
    # longer step loses, and each step found was shorter than the last, so
    # here the width the mode is kept within shrinks eightfold at every step
    # taken (where its gradient is). The trust radius carries over, so no
    # search shrinks a hundredfold: the first accepts after one refusal, the
    # second after two (fourfold each), the third sixteenfold below its first
    # trial and over sixty below the model's whole step.
    x0 = [1.0, -2.0]
    a = x0 .+ 0.1
    anchor = Ref(copy(x0)); width = Ref(0.05)
    creep = x -> -0.5 * sum(abs2, x .- a) -
        (sqrt(sum(abs2, x .- anchor[])) > width[] ? 0.3 : 0.0)
    moved = function (x)
        x == anchor[] || (anchor[] = copy(x); width[] /= 8)
        return -(x .- a)
    end
    m = _endgame_mock(creep; g = moved, h = x -> -Matrix{Float64}(I, 2, 2))
    jump = C.CTSEMJump()
    out = _endgame_run(m, x0; jump=jump, probe=false)
    @test out.jumped !== nothing
    @test out.jumped.units == [2]
    @test out.hessian === nothing
    @test isapprox(jump.excess, 0.3; atol=0.01)
    # Seen in the third search, confirmed by the third step below it.
    @test out.steps <= 5
end

@testset "at a saddle the ascent is looked for along the negative curvature" begin
    # f(x, y) = x^2/2 - y^2/2, maximised, has a saddle at the origin: a maximum
    # in y, a minimum in x. The Newton step over the trusted direction (y) has
    # nothing to offer there, which is how a rank-deficient laplace fit sat in
    # R's correction loop for hours; the ascent is along x, and the side the
    # gradient leans to is the one to try first.
    saddle = p -> 0.5 * p[1]^2 - 0.5 * p[2]^2
    split = ContinuousTimeSEM._ctsem_information_split([-1.0 0.0; 0.0 1.0])
    @test count(split.negative) == 1
    at = [0.01, 0.0]
    out = ContinuousTimeSEM._ctsem_saddle_ladder(saddle, at, saddle(at), split,
        [0.01, 0.0])
    @test out.best !== nothing
    @test out.best.value > saddle(at)
    @test out.best.point[1] > at[1]        # uphill, on the gradient's side
    @test out.best.point[2] == 0.0
    # At a maximum there is no negative curvature, so nothing is proposed and
    # the objective is never called.
    called = Ref(0)
    bowl = p -> (called[] += 1; -sum(abs2, p))
    none = ContinuousTimeSEM._ctsem_saddle_ladder(bowl, [0.0, 0.0], 0.0,
        ContinuousTimeSEM._ctsem_information_split([2.0 0.0; 0.0 2.0]),
        [0.0, 0.0])
    @test none.best === nothing
    @test called[] == 0
end

@testset "the finish at a saddle escapes along the negative curvature" begin
    # Maximised: -x^2/2 + y^2/2 - y^4/4. The origin is a saddle (a minimum in y)
    # with a zero gradient, so the Newton step has nothing to take and a
    # gradient-based optimiser nowhere to go; the maxima are at y = +-1, a
    # quarter above it.
    m = _endgame_mock(p -> -0.5 * p[1]^2 + 0.5 * p[2]^2 - 0.25 * p[2]^4)
    out = _endgame_run(m, [0.0, 0.0])
    @test out.escapes == 1
    @test -out.f ≈ 0.25 atol = 1e-10
    @test abs(out.x[2]) ≈ 1.0 atol = 1e-6
    # It ended on a maximum, so no saddle is left, and on the exact Hessian
    # there: one at the start, one after the escape.
    @test !out.saddle
    @test out.full_hessians == 2
    @test out.hessian_at == out.x
    @test all(eigvals(Symmetric(-out.hessian)) .> 0)
    @test "saddle" in out.history.kind

    # A saddle the route will not let it leave -- every point off it refused,
    # as a Laplace point is when a unit's inner solve fails -- ends there, and
    # says the ladder was tried: a verdict the certification can read, rather
    # than a point returned with a direction nobody looked along.
    refused = y -> y[2] == 0 ? m.value(y) : -Inf
    stuck = _endgame_run(m, [0.0, 0.0]; value_at = refused)
    @test stuck.escapes == 0
    @test stuck.saddle
    @test stuck.ladder_tried
    @test stuck.x == [0.0, 0.0]
    # ... and that it measured nothing there, which is not the same as finding
    # nothing.
    @test stuck.saddle_walked == 0
end

@testset "an escape after the steps spent their budget is still walked" begin
    # Maximised: -x^2/2 + 1.69 y^2/2 - y^4/4, a saddle at the origin and maxima
    # at y = +-1.3, off the ladder's lengths, so the escape lands at y = 1 with
    # a gradient of 0.69 to go. With `maxit = 1` the start converges at once
    # and leaves one step in the budget, and the escape is that step: a
    # 529-parameter fit's finish escaped so after its last walk, and returned
    # the ladder's point unwalked, |g| 1.3e3.
    m = _endgame_mock(p -> -0.5 * p[1]^2 + 0.845 * p[2]^2 - 0.25 * p[2]^4)
    out = _endgame_run(m, [0.0, 0.0]; maxit = 1)
    @test out.escapes == 1
    @test abs(out.x[2]) ≈ 1.3 atol = 1e-4
    @test -out.f ≈ 1.69^2 / 4 atol = 1e-8
    @test out.gain < 1e-8
    saddle_at = findfirst(==("saddle"), out.history.kind)
    @test saddle_at !== nothing && saddle_at < length(out.history.kind)
end

# The finish on the chord, recording the step each Hessian was formed at. The
# mock's Hessian costs one gradient per parameter (`_ctsem_hessian_cost`), so
# at 40 parameters a walk's budget is 40 steps.
function _chord_run(f, x0; kwargs...)
    seen = Ref(0); at = Int[]
    m = _endgame_mock(f; h = x -> (push!(at, seen[]); ForwardDiff.hessian(f, x)))
    out = _endgame_run(m, x0; curvature = :chord,
        callback = s -> (seen[] = s.iteration; false), kwargs...)
    (out = out, at = at)
end

@testset "a chord walk ends once its steps are not worth a Hessian" begin
    # A chained curved valley near its optimum: the first Hessian's steps
    # gain little after 15, and walking them to the budget of 40, as the
    # chord did, took 87 steps and four Hessians where a fresh one at 15 takes
    # 56 and three (dev1, 2026-10-16).
    chained = p -> -sum(100 * (p[i+1] - p[i]^2)^2 + (1 - p[i])^2 for i in 1:length(p)-1)
    r = _chord_run(chained, 0.8 .+ 0.1 .* randn(MersenneTwister(5), 40))
    @test r.out.gain < 1e-8
    @test length(r.at) >= 2 && r.at[2] < 40
    # A walk that converges keeps its Hessian: one at the start and the exact
    # one at the end, whatever its steps' rate.
    for (f, x0) in ((p -> -sum(abs2, p .- 1) / 2 - 0.05 * sum(x -> x^4, p .- 1), fill(-2.0, 40)),
            (p -> -sum(log1p(exp(-(p[i] * (i / 40) - 0.3))) for i in 1:40) - sum(abs2, p) / 20,
                zeros(40)))
        c = _chord_run(f, x0)
        @test c.out.gain < 1e-8
        @test length(c.at) == 2
    end
end

@testset "a point its exact Hessian certifies is not stepped off" begin
    # A quadratic 40 parameters wide, its Hessian one gradient a parameter (the
    # chord), started where the exact gain is 1e-3: within a certification
    # tolerance of 1e-2, so the finish stops there on the one Hessian. Asked
    # for the finish's own tolerance alone it steps on, leaves the Hessian
    # behind, and forms another to certify where it went.
    A = let Q = qr(randn(MersenneTwister(2), 40, 40)).Q
        Matrix(Q * Diagonal(range(1, 50; length = 40)) * Q')
    end
    quad = p -> -dot(p .- 1, A * (p .- 1)) / 2
    d = randn(MersenneTwister(3), 40)
    d .*= sqrt(2e-3 / dot(d, A * d))            # an exact gain of 1e-3
    x0 = ones(40) .+ d
    held = _chord_run(quad, x0; certify_tol = 1e-2)
    @test held.out.steps == 0
    @test held.out.full_hessians == 1
    @test held.out.gain ≈ 1e-3 rtol = 1e-6
    @test held.out.hessian_at == x0
    # Asked for a Hessian within a thousandth of a standard error, the
    # finish forms one to certify where its steps went: they moved 0.045...
    on = _chord_run(quad, x0; reuse_se = 0.001)
    @test on.out.steps >= 1
    @test on.out.full_hessians == 2
    @test on.out.gain < 1e-8
    # ...and within the default distance, the one it walked on still describes
    # the point, a few hundredths of a standard error away.
    kept = _chord_run(quad, x0)
    @test kept.out.steps >= 1
    @test kept.out.full_hessians == 1
    @test 0 < kept.out.distance <= ContinuousTimeSEM._CTSEM_HESSIAN_REUSE_SE
    @test kept.out.gain < 1e-8
    # The same where the Hessian is cheap: the gain is as exact there.
    cheap = _endgame_run(_endgame_mock(quad), x0; certify_tol = 1e-2)
    @test cheap.steps == 0
    @test cheap.full_hessians == 1
end

@testset "a Hessian the caller holds is walked on rather than formed again" begin
    # A stage resumed after a certification holds the certification's Hessian
    # at about where it starts. On a quadratic the walk on it converges in one
    # step, and the only Hessian formed is the final one.
    A = let Q = qr(randn(MersenneTwister(1), 40, 40)).Q
        Matrix(Q * Diagonal(range(1, 50; length = 40)) * Q')
    end
    quad = p -> -dot(p .- 1, A * (p .- 1)) / 2
    near = fill(0.01, 40)
    held = ForwardDiff.hessian(quad, near)
    plain = _chord_run(quad, zeros(40))
    seeded = _chord_run(quad, zeros(40); hessian0 = held, hessian0_at = near)
    @test plain.out.full_hessians == 2
    @test seeded.out.full_hessians == 1
    @test seeded.out.x ≈ ones(40) atol = 1e-8
    @test seeded.out.hessian ≈ held atol = 1e-8     # the exact one at the end
    # Where Hessians are cheap the finish forms its own.
    exact = _endgame_run(_endgame_mock(quad), zeros(40); hessian0 = held, hessian0_at = near)
    @test exact.full_hessians == 2
end

@testset "the saddle ladder walks every negative direction, and says which it measured" begin
    # Two directions of negative curvature by the Hessian given: the more
    # negative (x) is flat in fact -- quartic, as a direction whose curvature is
    # zero by symmetry and comes out at rounding of either sign -- and the other
    # (y) a real saddle. Walking the most negative only found nothing there.
    split = ContinuousTimeSEM._ctsem_information_split(diagm([-2.0, -1.0, 3.0]))
    @test count(split.negative) == 2
    up = p -> -p[1]^4 + p[2]^2 - p[3]^2
    out = ContinuousTimeSEM._ctsem_saddle_ladder(up, zeros(3), 0.0, split, zeros(3))
    @test out.best !== nothing
    @test out.best.point[1] == 0.0
    @test out.best.point[2] != 0.0
    @test out.walked == 2
    # Flat along both: nothing proposed, and both measured.
    flat = p -> -p[1]^4 - p[2]^4 - p[3]^2
    none = ContinuousTimeSEM._ctsem_saddle_ladder(flat, zeros(3), 0.0, split,
        zeros(3); enough = Inf)
    @test none.best === nothing
    @test none.walked == 2
    # A route that refuses every point off the start measured nothing.
    refused = ContinuousTimeSEM._ctsem_saddle_ladder(
        p -> all(iszero, p) ? 0.0 : -Inf, zeros(3), 0.0, split, zeros(3))
    @test refused.best === nothing
    @test refused.walked == 0
    # The walk stops after a direction that gains more than `enough`.
    both = p -> p[1]^2 + p[2]^2 - p[3]^2
    first = ContinuousTimeSEM._ctsem_saddle_ladder(both, zeros(3), 0.0, split,
        zeros(3))
    @test first.walked == 1
    @test first.best.point[1] != 0.0
end

@testset "negative curvature that is rounding is measured flat, with or without a step" begin
    # Maximised: -x^2/2 - y^4/4, a maximum at the origin and flat in y to second
    # order, with its Hessian given 1e-3 the wrong side of zero in y. The ladder
    # walks y, finds nothing, and the point comes back with that measurement
    # for the certification to read.
    f = p -> -0.5 * p[1]^2 - 0.25 * p[2]^4
    hm = [-1.0 0.0; 0.0 1e-3]
    m = _endgame_mock(f; h = p -> hm)
    out = _endgame_run(m, [0.0, 0.0]; certify_tol = 1e-6)
    @test out.saddle
    @test out.ladder_tried
    @test out.escapes == 0
    @test out.saddle_walked == 1
    @test out.saddle_gain == 0.0
    @test out.x == [0.0, 0.0]
    # The same numbers without a step, as `ctsem_endgame` takes them.
    still = _endgame_run(m, [0.0, 0.0]; take_steps = false)
    @test still.saddle_walked == 1
    @test still.saddle_gain == 0.0
    # And from a Hessian R holds.
    held = ContinuousTimeSEM.ctsem_saddle_probe(m, [0.0, 0.0], hm)
    @test held.newton_saddle_walked == 1
    @test held.newton_saddle_gain == 0.0
    @test ContinuousTimeSEM.ctsem_saddle_probe(m, [0.0, 0.0],
        [-1.0 0.0; 0.0 -1.0]).newton_saddle_walked == 0
    # A real saddle measured without a step says what it found, and stays put.
    real = _endgame_mock(p -> -0.5 * p[1]^2 + 0.5 * p[2]^2 - 0.25 * p[2]^4)
    there = _endgame_run(real, [0.0, 0.0]; take_steps = false)
    @test there.saddle_walked == 1
    @test there.saddle_gain ≈ 0.25
    @test there.x == [0.0, 0.0]
end

# A plateau on a curved ridge, as test-julia-convergence.R's random walks have
# one: maximised, a ridge along b = 0.15 a^2 whose height is a bump of 15 at
# a = 2 and about 2e-7 at a = -4. There the gradient and the curvature along
# the ridge are both all but zero, so the Newton step has nothing to take, and
# the ridge curves, so a straight step along it falls off.
_ridge_c(a) = 0.15 * a^2
_ridge(p) = -50 * (p[2] - _ridge_c(p[1]))^2 + 15 * exp(-(p[1] - 2)^2 / 2)

@testset "the flat walk follows a curved ridge that a straight step leaves" begin
    m = _endgame_mock(_ridge)
    fg! = ContinuousTimeSEM._ctsem_trial_closure(m, :adjoint)
    value_at = y -> ContinuousTimeSEM._ctsem_probe_value(m, y)
    x = [-4.0, _ridge_c(-4.0)]
    G = zeros(2)
    f = fg!(0.0, G, x)
    split = ContinuousTimeSEM._ctsem_information_split(-ForwardDiff.hessian(_ridge, x);
        rtol=1e-6)
    @test count(.!split.trusted) == 1
    out = ContinuousTimeSEM._ctsem_flat_walk(fg!, value_at, x, f, G, split)
    @test out.best !== nothing
    @test f - out.best.f > 0.01            # measured, against ~2e-7 at the start
    @test out.best.length == 4             # towards the bump, the longest rung
    # On the ridge, where the same rung taken straight is a unit off it.
    u = ContinuousTimeSEM._ctsem_flat_residual(split, -G)
    u = u ./ sqrt(sum(abs2, u))
    off(p) = abs(p[2] - _ridge_c(p[1]))
    @test off(x .+ 4 .* u) > 0.5
    @test off(out.best.point) < off(x .+ 4 .* u) / 20
    # The corrections are what keep it on the ridge: without them every rung
    # falls off, and so does the certification's straight probe.
    @test ContinuousTimeSEM._ctsem_flat_walk(fg!, value_at, x, f, G, split;
        corrections=0, screen_corrections=0).best === nothing
    @test ContinuousTimeSEM._ctsem_flat_probe(_ridge, x, -f, u).gain == 0
    # Its first side taken straight is the certification's probe, as the
    # straight probe gives it.
    straight = ContinuousTimeSEM._ctsem_flat_probe(_ridge, x, -f, u)
    @test out.probe.gain == straight.gain
    @test out.probe.longest == straight.longest
    @test out.probe.direction ≈ u
    # The one candidate direction is walked beside the leading one (the
    # gradient's), and its verdict is from its own rungs.
    @test out.walked == 1 && out.complete
    k = findfirst(.!split.trusted)
    @test out.flat[k] == (out.change[k] < ContinuousTimeSEM._CTSEM_FLAT_LADDER_BAR)
    # Each rung is reported before it is walked, both sides, with its
    # signed length; the result is the same.
    walked = Float64[]
    told = ContinuousTimeSEM._ctsem_flat_walk(fg!, value_at, x, f, G, split;
        progress=len -> push!(walked, len))
    @test told.best.point == out.best.point && told.gcalls == out.gcalls
    @test walked[1:3] == [0.25, 1.0, 4.0]
    @test any(<(0), walked) && all(len -> abs(len) <=
        ContinuousTimeSEM._CTSEM_FLAT_LADDER_REACH, walked)
end

@testset "the flat walk's verdicts are the screen's: flat, refused, one-sided, unusable" begin
    # Maximised: a peak in a, a direction b the objective is flat along to
    # within the bar over four raw units (a quadratic of curvature 1e-3), one,
    # c, that falls past the bar inside four units (curvature 0.3, flat to the
    # eigenvalue rule at 1e-7 of 1e4 only by its scale here), one, d, flat on
    # its positive side and falling on its negative, and one, e, that cannot
    # be evaluated past two units on either side. As R's
    # `.ctOptimFlatDirectionScreen()` judges them: b flat, c not, d flat by its
    # one flat side, e not judged (both sides say nothing).
    obj(p) = -5e3 * p[1]^2 - 5e-4 * p[2]^2 - 0.15 * p[3]^2 -
        (p[4] < 0 ? 2.0 * p[4]^2 : 1e-5 * p[4]^2) - 1e-6 * p[5]^2
    m = _endgame_mock(p -> abs(p[5]) > 2 ? -Inf : obj(p))
    fg! = ContinuousTimeSEM._ctsem_trial_closure(m, :adjoint)
    value_at = y -> ContinuousTimeSEM._ctsem_probe_value(m, y)
    x = zeros(5)
    G = zeros(5)
    f = fg!(0.0, G, x)
    split = ContinuousTimeSEM._ctsem_information_split(
        Matrix(Diagonal([1e4, 1e-3, 0.3, 2e-5, 2e-6])); rtol=1e-4)
    @test count(.!split.trusted) == 4
    out = ContinuousTimeSEM._ctsem_flat_walk(fg!, value_at, x, f, G, split)
    @test out.complete && out.walked == 4
    @test out.best === nothing
    # The eigenvector of each coordinate's curvature, by its axis.
    axis(j) = findfirst(k -> abs(split.vectors[j, k]) > 0.99, 1:5)
    bar = ContinuousTimeSEM._CTSEM_FLAT_LADDER_BAR
    @test out.flat[axis(2)]
    @test out.change[axis(2)] ≈ 5e-4 * 16 atol = 1e-8
    @test !out.flat[axis(3)] && out.change[axis(3)] >= bar
    @test out.flat[axis(4)] && out.change[axis(4)] < bar
    @test !out.flat[axis(5)] && isnan(out.change[axis(5)])
    @test !out.flat[axis(1)] && isnan(out.change[axis(1)])
    # At most `maxdirections`, the flattest first; the rest unwalked.
    two = ContinuousTimeSEM._ctsem_flat_walk(fg!, value_at, x, f, G, split;
        maxdirections=2)
    @test two.walked == 2 && two.candidates == [axis(5), axis(4)]
    @test isnan(two.change[axis(2)])
    # And as R reads it, the record the finish hands over.
    fields = ContinuousTimeSEM._ctsem_flatwalk_fields(
        (walk=out, at=x, f=f, split=split), 5)
    @test fields.newton_flat_ran && fields.newton_flat_complete
    @test fields.newton_flat_flat == out.flat
    @test size(fields.newton_flat_eigenvectors) == (5, 5)
    @test fields.newton_flat_gain == 0.0 && fields.newton_flat_point == [0.0]
    @test !ContinuousTimeSEM._ctsem_flatwalk_fields(nothing, 5).newton_flat_ran
    # The same record from a Hessian R holds, the maximised objective's.
    held = ContinuousTimeSEM.ctsem_flat_walk(m, x,
        -Matrix(Diagonal([1e4, 1e-3, 0.3, 2e-5, 2e-6])); rtol=1e-4)
    @test held.newton_flat_flat == out.flat
    @test isequal(held.newton_flat_change, out.change)
    # Every direction trusted: nothing to walk, whatever the gradient, which
    # outside the trusted directions is then the projection's roundoff.
    trusted = ContinuousTimeSEM._ctsem_information_split(
        Matrix(Diagonal([1e4, 1e-3, 0.3, 2e-5, 2e-6])); rtol=1e-12)
    @test all(trusted.trusted)
    none = ContinuousTimeSEM._ctsem_flat_walk(fg!, value_at, [0.01, 0.2, 0.1, 0.3, 0.1],
        f, [1.0, 0.5, -0.3, 0.2, 0.1], trusted)
    @test none.fcalls == 0 && none.gcalls == 0 && none.walked == 0
    @test none.probe.evaluations == 0 && none.best === nothing
    # One untrusted direction, b, with the gradient along it: the leading
    # direction is that candidate, and its rungs settle it, with no second
    # walk -- the same calls as a walk that has no candidate to judge.
    one = ContinuousTimeSEM._ctsem_information_split(
        Matrix(Diagonal([1e4, 1e-3, 0.3, 50.0, 60.0])); rtol=1e-6)
    @test count(.!one.trusted) == 1
    xb = [0.0, 0.5, 0.0, 0.0, 0.0]
    Gb = zeros(5)
    fb = fg!(0.0, Gb, xb)
    led = ContinuousTimeSEM._ctsem_flat_walk(fg!, value_at, xb, fb, Gb, one)
    alone = ContinuousTimeSEM._ctsem_flat_walk(fg!, value_at, xb, fb, Gb, one;
        maxdirections=0)
    b = findfirst(k -> abs(one.vectors[2, k]) > 0.99, 1:5)
    @test led.walked == 1 && led.complete
    @test led.fcalls == alone.fcalls && led.gcalls == alone.gcalls
    @test isfinite(led.change[b]) && isnan(alone.change[b])
    @test led.flat[b] == (led.change[b] < bar)
    @test led.probe.evaluations > 0
end

@testset "a move along a direction without a standard error is measured in raw units" begin
    C = ContinuousTimeSEM
    dist(H, d) = C._ctsem_hessian_distance(C._ctsem_information_split(H), zeros(length(d)), d)
    # Trusted: the largest move over its standard error, as R's covariance.
    info = [4.0 1.0; 1.0 25.0]
    se = sqrt.(diag(inv(info)))
    @test dist(info, [0.01, -0.02]) ≈ maximum(abs.([0.01, -0.02]) ./ se)
    # Untrusted: raw units, more where the curvature is steeper than the prior's.
    @test dist(Matrix(Diagonal([4.0, 0.0])), [0.0, 0.5]) ≈ 0.5
    @test dist(Matrix(Diagonal([4.0, -9.0])), [0.0, 0.1]) ≈ 0.3
    # The affect pilot's case: a coordinate lying mostly along a negative
    # curvature, its trusted standard error tiny. A move along that direction
    # is its raw length, where read through the trusted standard error it was
    # hundreds.
    a = 0.02
    R = [cos(a) -sin(a); sin(a) cos(a)]
    H = R * Diagonal([1e6, -0.16]) * transpose(R)
    @test dist(H, 0.0046 .* R[:, 2]) ≈ 0.0046 rtol = 1e-8
    # Nothing trusted: no standard error to keep.
    @test dist(-Matrix(1.0I, 2, 2), [0.1, 0.0]) == Inf
    @test dist(H, [0.0, 0.0]) == 0.0
end

@testset "a Hessian curved downward past a flat direction is kept only at its own point" begin
    C = ContinuousTimeSEM
    kept(H, d) = C._ctsem_hessian_kept(C._ctsem_information_split(H),
        zeros(length(d)), d, C._CTSEM_HESSIAN_REUSE_SE)
    # The update test's fixture with 20 subjects, reduced to two directions:
    # a curvature of -0.084 against 4540 is a saddle's, and is not the
    # Hessian 0.2 standard errors away, nor 0.155 raw units along its
    # negative direction, though both are within the distance.
    saddle = Matrix(Diagonal([4540.0, -0.084]))
    for d in ([0.003, 0.0], [0.0, 0.155])
        @test C._ctsem_hessian_distance(C._ctsem_information_split(saddle),
            zeros(2), d) <= C._CTSEM_HESSIAN_REUSE_SE
        @test !kept(saddle, d)
    end
    @test kept(saddle, [0.0, 0.0])
    # A curvature zero by symmetry, at rounding of either sign: the affect
    # pilot's population loading, -0.16 against about 2.2e6, is kept.
    a = 0.02
    R = [cos(a) -sin(a); sin(a) cos(a)]
    rounding = R * Diagonal([2.2e6, -0.16]) * transpose(R)
    @test kept(rounding, 0.0046 .* R[:, 2])
    # Negative definite: kept by the distance alone.
    @test kept(Matrix(Diagonal([4540.0, 0.035])), [0.0, 0.155])
    @test !kept(Matrix(Diagonal([4540.0, 0.035])), [0.0, 2.0])
end

@testset "the finish leaves a plateau on a curved ridge where the route allows it" begin
    m = _endgame_mock(_ridge)
    x0 = [-4.0, _ridge_c(-4.0)]
    up = _endgame_run(m, x0; flat_rtol=1e-6, flat_escape=true, certify_tol=1e-6)
    @test -up.f ≈ 15 atol = 1e-6
    @test up.x ≈ [2.0, _ridge_c(2.0)] atol = 1e-4
    @test "flat" in up.history.kind
    @test up.escapes >= 1
    # Where the route does not allow it (the state-explicit objective,
    # `_ctsem_flat_escape`), the finish stays where it was asked to finish.
    stay = _endgame_run(m, x0; flat_rtol=1e-6)
    @test -stay.f < 1e-5
    @test !("flat" in stay.history.kind)
    # An escape that gains less than `certify_tol` is not taken.
    tiny = _endgame_run(m, x0; flat_rtol=1e-6, flat_escape=true, certify_tol=100.0)
    @test !("flat" in tiny.history.kind)
    @test tiny.escapes == 0
    # Nor one to a point `flat_allowed` refuses -- on the Laplace objective, one
    # where the corrected objective does not gain (`_ctsem_flat_allowed`): the
    # ridge rises toward larger `a`, and refusing that way leaves the finish
    # where it was.
    held = _endgame_run(m, x0; flat_rtol=1e-6, flat_escape=true, certify_tol=1e-6,
        flat_allowed=(from, to) -> to[1] <= from[1])
    @test !("flat" in held.history.kind)
    @test -held.f < 1e-5
end

@testset "negative curvature does not starve the step that closes the gap" begin
    # Maximised: -(x - 3)^2/2 + y^2/2 - y^4/4, from beside the saddle in y with
    # three units still to go in x -- a gap of 4.5 in the trusted direction.
    # Flooring the negative curvature made the y part of the step 1e8 times too
    # long; the line search shrank the whole step to tame it, so the x part
    # shrank too, and the chord, which keeps its Hessian, did the same every
    # step. Taken at the size of its curvature, the first step is whole.
    m = _endgame_mock(p -> -0.5 * (p[1] - 3)^2 + 0.5 * p[2]^2 - 0.25 * p[2]^4)
    out = _endgame_run(m, [0.0, 0.05]; curvature = :chord)
    @test out.history.alpha[1] == 1.0
    @test abs(out.x[1] - 3) < 1e-6
    @test abs(abs(out.x[2]) - 1) < 1e-3
    @test -out.f ≈ 0.25 atol = 1e-7
    @test out.escapes == 0
    @test out.steps < 20
end

@testset "a chord finish keeps its Hessian when the steps moved the estimate little" begin
    # Maximised: a quartic bowl, so the curvature changes with the point and a
    # Hessian from elsewhere is not the one here. Standard errors near one.
    c = [0.3, -0.2, 0.5]
    f = p -> -0.5 * sum(abs2, p .- c) - 0.1 * sum(q -> q^4, p .- c)
    # From a thousandth of a standard error away: the chord's steps converge
    # and move the estimate far less than a hundredth of one, so the Hessian
    # taken at the hand-over is the final one, and says where it was taken.
    m = _endgame_mock(f)
    x0 = c .+ 1e-3
    near = _endgame_run(m, x0; curvature = :chord)
    @test near.full_hessians == 1
    @test m.hessians[] == 1
    @test near.hessian_at == x0
    @test 0 < near.distance <= ContinuousTimeSEM._CTSEM_HESSIAN_REUSE_SE
    @test near.gain < 1e-8
    @test maximum(abs, near.x .- c) < 1e-8
    # From a fifth of a standard error the hand-over Hessian stands too,
    # and says how far off it was taken: within the reuse distance a
    # second one would buy standard errors closer by that share at most.
    mid = _endgame_run(_endgame_mock(f), c .+ 0.2; curvature = :chord)
    @test mid.full_hessians == 1
    @test 0.1 < mid.distance <= ContinuousTimeSEM._CTSEM_HESSIAN_REUSE_SE
    @test mid.gain < 1e-8
    # From two standard errors, the steps move it too far for the
    # hand-over Hessian to stand, and the final one is exact at the estimate.
    far = _endgame_run(_endgame_mock(f), c .+ 2.0; curvature = :chord)
    @test far.full_hessians >= 2
    @test far.hessian_at == far.x
    @test far.distance == 0
    # Walked on the new one as on the first, not one Hessian a step.
    @test all(==("newton"), far.history.kind)
    # And a chord that uses up its steps is walked again on the Hessian where
    # it stopped, rather than given no more steps or one Hessian a step.
    short = _endgame_run(_endgame_mock(f), c .+ 1.0; curvature = :chord, maxit = 2)
    @test short.gain < 1e-8
    @test maximum(abs, short.x .- c) < 1e-3
    @test all(==("newton"), short.history.kind)
    @test short.full_hessians >= 2
    # The exact finish never keeps one from elsewhere.
    exact = _endgame_run(_endgame_mock(f), x0; curvature = :exact)
    @test exact.hessian_at == exact.x
end

@testset "a direction the certification trusts is stepped at its own curvature" begin
    # Maximised: one stiff direction and one at relative curvature 1e-10 --
    # trusted by the certification's rule (above 1e-12) and below the finish's
    # floor (1e-8) -- with a quarter of a unit to go along it, as a random-effect
    # sd on a ray toward zero had on AnomAuth S1. Floored, each chord step went
    # a hundredth of the way and gained a fiftieth of the gap, and the finish ran
    # out of steps; at its own curvature the first step closes it, and the
    # Hessian is kept, since a quarter of a unit is a four-hundredth of a
    # standard error there.
    f = p -> -0.5e6 * p[1]^2 - 0.5e-4 * (p[2] - 0.25)^2
    trusted = _endgame_run(_endgame_mock(f), [0.0, 0.0]; curvature = :chord)
    @test trusted.steps <= 2
    @test trusted.x[2] ≈ 0.25 atol = 1e-8
    @test trusted.full_hessians == 1
    @test trusted.gain < 1e-8
    # Below the certification's rule the direction is flat, the probe's to
    # measure, and the step along it is still floored: a relative curvature of
    # 1e-14 moves the estimate by nothing a step could see.
    g = p -> -0.5e6 * p[1]^2 - 0.5e-8 * (p[2] - 0.25)^2
    flat = _endgame_run(_endgame_mock(g), [0.0, 0.0]; curvature = :chord)
    @test abs(flat.x[2]) < 1e-6
end

@testset "the chord follows a curvature that decays along its walk" begin
    # Maximised: one stiff direction and an exponential tail, the shape of a
    # random-effect sd on a ray toward zero -- the likelihood rises without
    # bound in raw units and the curvature decays with it, so every Hessian is
    # stale one step later. At the curvature of the hand-over each chord step
    # was shorter than the last and the finish ran out of steps, then formed
    # exact Hessians to finish (seven in the stage on AnomAuth S1); the
    # secant along each slow step keeps the steps the length the ray needs.
    b = 1e-4
    f = p -> -0.5e4 * p[1]^2 - b * exp(2 * p[2])
    m = _endgame_mock(f)
    out = _endgame_run(m, [0.0, 0.0]; curvature = :chord, probe = false)
    @test out.gain < 1e-8
    @test out.steps < 30
    @test out.full_hessians <= 2
    @test m.hessians[] == out.full_hessians
    # Walked as far as the tolerance needs: what is left along the ray is the
    # objective's own remaining gain, b exp(2 p2).
    @test b * exp(2 * out.x[2]) < 1e-7
    # The update itself: it maps the step to its change in gradient, stays
    # symmetric, and leaves the matrix alone where the step says nothing new.
    H = [4.0 1.0; 1.0 3.0]
    s = [1.0, 0.0]
    y = [2.0, 7.0]
    U = ContinuousTimeSEM._ctsem_sr1(H, s, y)
    @test U * s ≈ y
    @test U ≈ transpose(U)
    @test ContinuousTimeSEM._ctsem_sr1(H, s, H * s) === H
    # A quadratic's Hessian is learned from steps along its axes.
    A = [5.0 2.0 0.0; 2.0 4.0 1.0; 0.0 1.0 3.0]
    B = Matrix{Float64}(I, 3, 3)
    for k in 1:3
        e = zeros(3); e[k] = 1.0
        B = ContinuousTimeSEM._ctsem_sr1(B, e, A * e)
    end
    @test B ≈ A
end

@testset "a first step that does not contract hands the point back" begin
    # A quadratic whose Hessian is reported a hundred times too large, as the
    # curvature at a point outside Newton's region misleads: the first step goes
    # a hundredth of the way, the gain predicted there has barely contracted,
    # and a finish asked to check (`handback`) gives the point back after it.
    c = [1.0, -2.0]
    f = p -> -0.5 * sum(abs2, p .- c)
    wrong = p -> -100.0 * Matrix{Float64}(I, 2, 2)
    back = _endgame_run(_endgame_mock(f; h = wrong), [4.0, 3.0]; handback = true)
    @test back.handback
    @test back.steps == 1
    @test back.hessian === nothing
    @test -back.f > f([4.0, 3.0])
    # A first step the objective would not take whole is outside the region by
    # itself, even one that then contracts the gain: on a tenth of the true
    # curvature the Newton step overshoots tenfold, the trust region's third
    # try is taken, and the gain there is a seventh of the first.
    short = _endgame_mock(p -> -100 * (p[1] - 0.1)^2; h = p -> fill(-20.0, 1, 1))
    held = _endgame_run(short, [0.0]; handback = true, probe = false)
    @test held.handback
    @test held.steps == 1
    @test held.history.alpha[1] < 1
    # Not asked, the same finish walks on; with the right curvature the first
    # step closes the gap and there is nothing to hand back.
    @test !_endgame_run(_endgame_mock(f; h = wrong), [4.0, 3.0]).handback
    right = _endgame_run(_endgame_mock(f), [4.0, 3.0]; handback = true)
    @test !right.handback
    @test maximum(abs, right.x .- c) < 1e-8
end

# A quadratic whose Hessian at the first point it is asked for is reported a
# hundred times too large, as the curvature at a point outside Newton's region
# misleads, and is right everywhere after.
function _endgame_misled(c)
    asked = Ref(0)
    f = p -> -0.5 * sum(abs2, p .- c)
    n = length(c)
    h = p -> (asked[] += 1) == 1 ? -100.0 * Matrix{Float64}(I, n, n) :
        -Matrix{Float64}(I, n, n)
    return f, h
end

@testset "a finish that may not hand back walks on a misleading first Hessian" begin
    # The first step on it goes a hundredth of the way and contracts the gain
    # by almost nothing. Where the Hessian is too dear to throw away, that used
    # to be thrown away too; the exact finish refreshes on the slow step
    # instead, and the chord corrects its copy along the step by the secant,
    # and both close the gap.
    c = [1.0, -2.0]
    f, h = _endgame_misled(c)
    exact = _endgame_run(_endgame_mock(f; h = h), [4.0, 3.0])
    @test maximum(abs, exact.x .- c) < 1e-8
    @test exact.hessian !== nothing
    @test exact.hessian_at == exact.x
    @test exact.full_hessians <= 3
    f, h = _endgame_misled(c)
    chord = _endgame_run(_endgame_mock(f; h = h), [4.0, 3.0]; curvature = :chord)
    @test maximum(abs, chord.x .- c) < 1e-8
    @test chord.full_hessians <= 2
    @test !chord.handback
    @test !exact.handback
end

@testset "the trust region holds back the direction the model cannot carry" begin
    # One stiff direction a thousandth from its optimum, and one so weakly
    # curved at the start that its Newton step runs 130 raw units, past an
    # optimum 5 away (a pseudo-Huber valley: curvature falls as the distance
    # grows). Damping the whole step, as a line search along it does, left the
    # stiff direction short by as much as the weak one was cut; the trust
    # region damps by curvature, so its first step closes the stiff direction
    # while the weak one is held to what the model bears.
    f = p -> -0.5e4 * p[1]^2 - 1e-2 * (sqrt(1 + (p[2] - 5)^2) - 1)
    norms = Float64[]
    out = _endgame_run(_endgame_mock(f), [1e-3, 0.0]; curvature = :chord,
        probe = false, callback = st -> (push!(norms, st.g_norm); false))
    @test out.history.alpha[1] < 0.1           # the weak direction held back
    # The stiff one taken whole: its gradient, 10 at the start, is gone after
    # the first step, and what is left is the weak direction's, about 0.01.
    @test norms[1] < 0.02
    # Walked on, it reaches the valley floor.
    @test abs(out.x[2] - 5) < 1e-4
    @test abs(out.x[1]) < 1e-8
    # The multiplier puts a step outside the region on its boundary, and
    # leaves one inside it alone.
    mult = ContinuousTimeSEM._ctsem_trust_multiplier
    lam = [1e4, 7.5e-5]; cc = [10.0, -0.0098]
    mu = mult(lam, cc, 2.0)
    @test mu > 0
    @test sqrt(sum(abs2, cc ./ (lam .+ mu))) ≈ 2.0 rtol = 1e-5
    @test mult(lam, cc, 200.0) == 0
end

@testset "the finish probes the directions its Hessian does not trust" begin
    # A direction with no curvature at the estimate and a live gradient, which
    # the gap cannot see: stepping along it gains, so the certification must
    # hear it. And no probe unless a certification asked for one.
    f = p -> -0.5 * p[1]^2 + 1e-14 * p[2] + 8e-4 * p[2]^3
    out = _endgame_run(_endgame_mock(f), [0.0, 0.0])
    @test out.probe.length == 4
    @test out.probe.gain ≈ f([0.0, 4.0]) - f([0.0, 0.0])
    @test out.probe.direction ≈ [0.0, 1.0]
    @test isempty(_endgame_run(_endgame_mock(f), [0.0, 0.0];
        probe = false).probe.direction)
end

@testset "the finish's line search backtracks as far as the arithmetic allows" begin
    # Curvature wrong by a factor of sixteen, as a trusted curvature spanning
    # nine orders once made a Newton step fifty units long: the undamped step
    # overshoots and the search has to halve four times. Nothing is tuned to
    # that -- halving stops at the objective's own resolution, so a differently
    # conditioned model simply takes a different number.
    peak = 1 / 16
    f = p -> -100 * (p[1] - peak)^2
    m = _endgame_mock(f; h = p -> fill(-200 / 16, 1, 1))
    out = _endgame_run(m, [0.0]; curvature = :chord)
    @test out.history.kind[1] == "newton"
    @test out.history.alpha[1] <= 0.125
    @test -out.f > f([0.0])
    @test out.x[1] ≈ peak atol = 1e-6
end

@testset "an increase the objective cannot represent is not a step" begin
    # Armijo alone does not rule this out: sufficient increase scales with the
    # step, so an increase of 1e-20 satisfies it once alpha is small enough, and
    # taking it spends a step on a point no different from the one it left. The
    # gradient and curvature here promise half a nat; the value gains nothing it
    # can represent.
    crumbs = _endgame_mock(p -> p[1] > 0 ? -2705.0 + 1e-20 : -2705.0;
        g = p -> [1.0], h = p -> fill(-1.0, 1, 1))
    out = _endgame_run(crumbs, [0.0]; curvature = :exact)
    @test out.steps == 0
    @test out.x == [0.0]
    # And it ends on the objective's resolution, not on a rung count fitted to
    # some model: a bounded number of evaluations.
    @test crumbs.calls[] < 400
    # A representable, Armijo-sufficient increase is taken.
    real = _endgame_mock(p -> p[1] > 0 ? -2705.0 + 1e-3 : -2705.0;
        g = p -> [1.0], h = p -> fill(-1.0, 1, 1))
    taken = _endgame_run(real, [0.0]; curvature = :exact)
    @test taken.steps >= 1
    @test -taken.f == -2705.0 + 1e-3
end

# On a resumed stage the watch may stop on progress alone, once a window gains
# no more than a tenth of a standard error's gap (`_CTSEM_RESOLUTION_CAP`). It
# is the one rule for a resume that has stopped gaining: it replaced resuming
# with the predicted-gain stop switched off and the cap quadrupled.
@testset "a resumed stage stops once a window gains nothing usable" begin
    C = ContinuousTimeSEM
    function first_stop(values; alone = true)
        watch = C.CTSEMStallWatch(window = 80, cooldown = 30, alone = alone)
        t = C.CTSEMTrace(:objective, :gradient_norm)
        for (i, v) in enumerate(values)
            C._record!(t, i, v, 1.0)
            C._ctsem_stall_verdict!(watch, t, i, nothing, nothing, Float64[],
                nothing, 1e-3) && return (i, watch.exhausted)
        end
        return (0, watch.exhausted)
    end
    # AnomAuth's resume: flat at -2900.7749 for its whole budget, which once
    # ran 57 minutes. Stopped at its first window.
    ridge = fill(-2900.7749, 300)
    @test first_stop(ridge) == (81, true)
    # A first stage keeps the conjunction: no transform layer, no stop.
    @test first_stop(ridge; alone = false) == (0, false)
    # A resume that is still gaining is left alone: 108 iterations for 2.9
    # nats, the case switching the predicted-gain rule off was measured on.
    @test first_stop(collect(range(-100.0, -97.1; length = 108))) == (0, false)
    # And one creeping a tenth of a nat a window is slow, not stuck: looked at,
    # not stopped.
    @test first_stop(collect(range(-100.0, -100.0 + 0.1 / 80 * 299;
        length = 300))) == (0, false)
end

@testset "a first step on no curvature does not end the run" begin
    # The first step is the gradient, scaled; here the stiff coordinate
    # dominates it, so the line search backs off to alpha ~ 2e-8, and the
    # step's own predicted gain, alpha g'p / 2 ~ 1e-4, is under the gap
    # tolerance while 50 is left in the soft coordinate. It ended the run as
    # converged after one iteration.
    m = _endgame_mock(p -> -0.5 * (1e14 * p[1]^2 + p[2]^2))
    r = ContinuousTimeSEM.ctsem_optimize(m, [1e-9, 10.0]; maxiter=200,
        gap_tol=1e-3, newton=false, certify=false,
        progress=false, verbose=false, overshoot_probe=:off)
    @test r.iterations > 1
end

@testset "every bar on a gain rises to what the objective cannot resolve" begin
    C = ContinuousTimeSEM
    # The steps' window: nothing before five steps on the full objective, then
    # the least of the last five; a coreset or batch step is no measurement.
    # It raises L-BFGS's gap rule alone.
    ls = C.CTSEMDirectional()
    for e in (5.0, 4.0, 3.0, 2.0)
        C._ctsem_resolution_step!(ls, e, true)
    end
    @test C._ctsem_step_resolution(ls) == 0
    C._ctsem_resolution_step!(ls, 1.0, false)
    @test isnan(ls.discrepancy) && C._ctsem_step_resolution(ls) == 0
    C._ctsem_resolution_step!(ls, 6.0, true)
    @test C._ctsem_step_resolution(ls) == 2.0
    C._ctsem_resolution_step!(ls, 7.0, true); C._ctsem_resolution_step!(ls, 8.0, true)
    @test C._ctsem_step_resolution(ls) == 2.0
    C._ctsem_resolution_step!(ls, 9.0, true); C._ctsem_resolution_step!(ls, 10.0, true)
    @test C._ctsem_step_resolution(ls) == 6.0
    @test C._ctsem_gap_floor(1e-8, ls) == C._CTSEM_RESOLUTION_CAP
    @test C._ctsem_gap_floor(0.0, ls) == 0
    @test C._ctsem_resolution(ls) == 0 && C._ctsem_tolerance(1e-6, ls) == 1e-6
    # A step the finish's trust search refused at every radius on an exact
    # Hessian raises every bar, the gap rule's with them, up to the cap; a bar
    # turned off stays off.
    lr = C.CTSEMDirectional()
    C._ctsem_refused!(lr, 3e-5)
    @test C._ctsem_resolution(lr) == 3e-5
    @test C._ctsem_tolerance(1e-8, lr) == 3e-5 && C._ctsem_tolerance(1e-6, lr) == 3e-5
    @test C._ctsem_gap_floor(1e-8, lr) == 3e-5
    @test C._ctsem_tolerance(1e-3, lr) == 1e-3 && C._ctsem_tolerance(0.0, lr) == 0
    @test C._ctsem_tolerance(1e-6, nothing) == 1e-6
    C._ctsem_refused!(lr, 1e-6)
    @test lr.refused == 3e-5
    C._ctsem_refused!(lr, 2.0)
    @test C._ctsem_tolerance(1e-6, lr) == C._CTSEM_RESOLUTION_CAP
    # An ill-conditioned quadratic whose value carries noise of 1e-6, as a
    # value through inner solves stopped at their tolerance does: its steps
    # disagree with their gradients by about that, far above a gap tolerance
    # of 1e-10, and the gap rule stops where they stop being resolved rather
    # than running to the iteration cap. Nothing was refused, so the other
    # bars stand. Noise in the gradient alone, as this test had until
    # 2026-11-01, is no such objective: the line search accepts steps on the
    # value, and on Julia 1.13 L-BFGS reached the maximum to 1e-10 regardless
    # (its noise was a `hash`, whose values 1.13 changed; `Xoshiro`'s it
    # did not).
    D = collect(range(1.0, 1e3; length = 8))
    c = collect(range(-1.0, 1.0; length = 8))
    smooth = p -> -0.5 * sum(D .* (p .- c) .^ 2)
    noisy = p -> smooth(p) + 1e-6 * (rand(Random.Xoshiro(reinterpret(UInt64, sum(p)))) - 0.5)
    m = _endgame_mock(noisy; g = p -> -(D .* (p .- c)), h = p -> -Matrix(Diagonal(D)))
    kw = (maxiter=400, gap_tol=1e-10, newton=false, certify=false,
        progress=false, verbose=false, overshoot_probe=:off)
    r = C.ctsem_optimize(m, c .+ 1.0; kw...)
    @test 1e-9 < r.gap_floor < 1e-4
    @test r.resolution == 0 && r.converge_floor == 1e-6
    @test r.iterations < 400
    @test smooth(c) - smooth(r.minimizer) < 1e-5
    d = filter(isfinite, r.trace[:discrepancy])
    @test length(d) == r.iterations && all(>=(0), d)
    # A smooth objective resolves far below the tolerance, which stands.
    s = C.ctsem_optimize(_endgame_mock(smooth), c .+ 1.0; kw...)
    @test s.gap_floor == 1e-10 && s.resolution == 0 && s.converge_floor == 1e-6
end

@testset "a point whose gradient is not its slope is certified at what it resolves" begin
    C = ContinuousTimeSEM
    # The affect pilot's certification (2026-11-01), in miniature: where the
    # gradient is not the slope, the exact Hessian's Newton step promises a
    # gain that no step finds. Here the maximum is a kink at p1 = 0, where the
    # gradient reads the right-hand slope, 0.005 - 0.01, and the step it
    # promises, 1.25e-5 nats, goes left, where the objective falls. Held to
    # 1e-6, such a point was unconverged, and R sent the pilot back to L-BFGS
    # and a second five-hour Hessian.
    f = p -> -0.5 * ((p[1] - 0.005)^2 + 4 * (p[2] + 0.2)^2) - 0.01 * abs(p[1])
    promised = 0.005^2 / 2
    ls = C.CTSEMDirectional()
    out = _endgame_run(_endgame_mock(f), [0.0, -0.2]; tol=1e-8, certify_tol=1e-6,
        resolution=ls)
    @test out.steps == 0
    @test ls.refused ≈ promised && out.gain ≈ promised
    @test out.gain <= C._ctsem_tolerance(1e-6, ls)
    # And through the whole run: a quadratic whose gradient, within 1e-3 of
    # its maximum, carries a bias that no point there cancels -- what a value
    # and a gradient that disagree near the optimum look like. L-BFGS stops
    # on a line search it cannot pass, the finish's exact step is refused,
    # and the run is converged at the bar that set, near the maximum.
    q = p -> -0.5 * ((p[1] - 0.3)^2 + 4 * (p[2] + 0.2)^2)
    bias = [0.004, 0.0]
    near = p -> sqrt((p[1] - 0.3)^2 + (p[2] + 0.2)^2) < 1e-3
    m = _endgame_mock(q; g = p -> ForwardDiff.gradient(q, p) .+ (near(p) ? bias : 0 .* bias))
    kw = (maxiter=200, gap_tol=1e-8, converge_tol=1e-6, newton=true, certify=true,
        progress=false, verbose=false, overshoot_probe=:off)
    r = C.ctsem_optimize(m, [0.5, 0.3]; kw...)
    @test r.converged
    @test 1e-6 < r.resolution <= bias[1]^2 / 2 && r.converge_floor == r.resolution
    @test r.predicted_gain <= r.converge_floor
    @test q([0.3, -0.2]) - q(r.minimizer) < 1e-6
    # The same quadratic with its own gradient refuses nothing and certifies
    # at the bar.
    s = C.ctsem_optimize(_endgame_mock(q), [0.5, 0.3]; kw...)
    @test s.converged && s.resolution == 0 && s.converge_floor == 1e-6
end

@testset "a walk within its Hessian's reach is judged on that Hessian" begin
    C = ContinuousTimeSEM
    # A stage resumed on its certification's Hessian (the chord, seeded at
    # the point), on an objective whose gradient within 1e-3 of the maximum
    # carries a bias no point there cancels. The first Newton step lands on
    # the maximum, where the held Hessian reads 8e-6 left: within the
    # certification's 5e-5, on the matrix the certification will read, so the
    # point is converged there and the Hessian kept. Held to the walk's own
    # tolerance, 5e-7, on its updated copy, the next step was one the
    # objective refuses, and the Hessian was formed again for it.
    q = p -> -0.5 * ((p[1] - 0.3)^2 + 4 * (p[2] + 0.2)^2)
    near = p -> sqrt((p[1] - 0.3)^2 + (p[2] + 0.2)^2) < 1e-3
    biased(b) = _endgame_mock(q;
        g = p -> ForwardDiff.gradient(q, p) .+ (near(p) ? [b, 0.0] : [0.0, 0.0]))
    x0 = [0.32, -0.2]                           # an exact gain of 2e-4
    held = ForwardDiff.hessian(q, x0)
    kw = (curvature=:chord, hessian0=held, hessian0_at=x0, tol=5e-7, certify_tol=5e-5)
    m = biased(0.004)
    ls = C.CTSEMDirectional()
    out = _endgame_run(m, x0; resolution=ls, kw...)
    @test out.steps == 1
    @test m.hessians[] == 0 && out.full_hessians == 0
    @test out.hessian == held && out.hessian_at == x0
    @test 0 < out.distance <= C._CTSEM_HESSIAN_REUSE_SE
    @test out.gain ≈ 0.004^2 / 2
    @test ls.refused == 0
    # A bias the certification's tolerance does not cover: the step it
    # promises is asked of the walk's copy, then of the exact Hessian, which
    # is this point's too, and what neither finds is what the objective does
    # not resolve. No Hessian is formed for it.
    m = biased(0.02)
    ls = C.CTSEMDirectional()
    out = _endgame_run(m, [0.35, -0.2]; resolution=ls, kw...,
        hessian0_at=[0.35, -0.2])
    @test out.steps == 1 && m.hessians[] == 0
    @test ls.refused ≈ 0.02^2 / 2 && out.gain ≈ ls.refused
    @test out.gain <= C._ctsem_tolerance(5e-5, ls)
    @test out.hessian == held
    # Farther than the Hessian reaches, the walk is judged as it was: on a
    # quadratic it converges on the chord and the exact Hessian is formed
    # where it ends.
    far = _endgame_mock(q)
    out = _endgame_run(far, [3.0, 1.0]; kw..., hessian0_at=[3.0, 1.0])
    @test far.hessians[] == 1 && out.hessian_at == out.x
end

@testset "a held Hessian curved downward past a flat direction is formed again at the point" begin
    C = ContinuousTimeSEM
    # A maximum at (0.3, -0.2), curved along both coordinates. The held
    # Hessian, as a hand-over point's can be, curves downward along the
    # second (-0.05 against 1). The walk converges 0.02 standard errors from
    # where it was taken, and the saddle ladder at the point finds nothing
    # along the second coordinate, so by distance alone the finish returned
    # the held matrix, whose standard errors leave that direction out.
    q = p -> -0.5 * ((p[1] - 0.3)^2 + 4 * (p[2] + 0.2)^2)
    x0 = [0.32, -0.2]
    held = Matrix(Diagonal([-1.0, 0.05]))   # of the maximised objective
    kw = (curvature=:chord, hessian0=held, hessian0_at=x0, tol=5e-7, certify_tol=5e-5)
    m = _endgame_mock(q)
    refused = C.ctsem_opcounts().hessian_saddle
    out = _endgame_run(m, x0; kw...)
    @test C.ctsem_opcounts().hessian_saddle > refused
    @test m.hessians[] == 1
    @test out.hessian_at == out.x
    @test out.hessian ≈ ForwardDiff.hessian(q, out.x)
    @test !out.saddle
    # At rounding along a direction flat at the maximum, as a loading's that
    # is zero by symmetry, it is kept.
    flat = p -> -0.5 * (p[1] - 0.3)^2 - (p[2] + 0.2)^4
    rounding = Matrix(Diagonal([-1.0, 5e-8]))
    m = _endgame_mock(flat)
    out = _endgame_run(m, x0; kw..., hessian0=rounding)
    @test m.hessians[] == 0
    @test out.hessian == rounding && out.hessian_at == x0
end

@testset "a held Hessian whose softest curvature is not the point's is formed again, and none is kept after" begin
    C = ContinuousTimeSEM
    # A maximum at (0.3, -0.2), with curvature 1 along the first coordinate
    # and, along the second, 0.01 at the maximum rising as 0.01 + 12 u^2 with
    # u = p2 + 0.2: a soft direction whose curvature changes quickly, as a
    # population sd's does on the shoulder of a plateau. The Hessian held at
    # u = 0.05 has curvature 0.04 there, a standard error of 5, so the walk's
    # move towards the maximum is about 0.01 standard errors and the distance
    # keeps it; at the point the walk ends the curvature is a third to a
    # quarter of the held matrix's. Once refused, the finish keeps no Hessian
    # taken elsewhere: the one it returns is the final point's, though the
    # one formed at the refusal is within the distance and its curvature
    # within 1 + reuse_se of the final point's.
    q = p -> -0.5 * (p[1] - 0.3)^2 - 0.005 * (p[2] + 0.2)^2 - (p[2] + 0.2)^4
    x0 = [0.3, -0.15]
    held = ForwardDiff.hessian(q, x0)
    kw = (curvature=:chord, hessian0=held, hessian0_at=x0, tol=5e-9,
        certify_tol=5e-7)
    m = _endgame_mock(q)
    refused = C.ctsem_opcounts().hessian_curved
    out = _endgame_run(m, x0; kw...)
    @test C.ctsem_opcounts().hessian_curved == refused + 1
    @test m.hessians[] >= 2
    @test out.hessian_at == out.x
    @test out.hessian ≈ ForwardDiff.hessian(q, out.x)
    @test abs(out.x[2] + 0.2) < 0.01
    # The same move on a quadratic, whose curvature is the held matrix's
    # everywhere: kept, and no Hessian formed.
    quad = p -> -0.5 * (p[1] - 0.3)^2 - 0.02 * (p[2] + 0.2)^2
    m = _endgame_mock(quad)
    refused = C.ctsem_opcounts().hessian_curved
    out = _endgame_run(m, x0; kw..., hessian0=ForwardDiff.hessian(quad, x0))
    @test m.hessians[] == 0
    @test C.ctsem_opcounts().hessian_curved == refused
    @test out.hessian_at == x0 && out.x != x0
    # The check itself, on the information (the minimised objective's
    # Hessian) and a gradient that differences exactly: kept within a factor
    # 1 + reuse_se of the held curvature along its softest direction, the
    # first coordinate's at 1 being far stiffer.
    split = C._ctsem_information_split(Matrix(Diagonal([1.0, 0.04])))
    for (c, kept) in ((0.04, true), (0.05, true), (0.031, true), (0.053, false),
            (0.03, false), (-0.01, false))
        g = p -> [p[1] - 0.3, c * p[2]]
        fg!(F, G, p) = (G .= g(p); 0.0)
        x = [0.3, 0.0]
        r = C._ctsem_kept_curvature(nothing, fg!, x, g(x), split, 0.3)
        @test r.kept == kept
        @test r.ratio ≈ c / 0.04 rtol = 1e-6
        @test r.gradients == 1
    end
end

@testset "a stage that starts within its held Hessian's reach goes to the finish" begin
    C = ContinuousTimeSEM
    q = p -> -0.5 * ((p[1] - 3.0)^2 + 4 * (p[2] + 2.5)^2)
    H = ForwardDiff.hessian(q, [3.0, -2.5])
    g(p) = -ForwardDiff.gradient(q, p)          # of the minimised objective
    # Within a tenth of a standard error of where the Hessian was taken, with
    # no more than that left to gain by it.
    @test C._ctsem_finish_first(H, [3.05, -2.5], [3.05, -2.5], g([3.05, -2.5]), 0.1, 1e-12)
    @test C._ctsem_finish_first(H, [3.0, -2.5], [3.05, -2.5], g([3.05, -2.5]), 0.1, 1e-12)
    @test !C._ctsem_finish_first(H, [3.3, -2.5], [3.3, -2.5], g([3.3, -2.5]), 0.1, 1e-12)
    @test !C._ctsem_finish_first(H, [3.0, -2.5], [3.3, -2.5], g([3.3, -2.5]), 0.1, 1e-12)
    @test !C._ctsem_finish_first(-H, [3.05, -2.5], [3.05, -2.5], g([3.05, -2.5]), 0.1, 1e-12)
    @test !C._ctsem_finish_first(H[1:1, 1:1], [3.05], [3.05, -2.5], g([3.05, -2.5]), 0.1, 1e-12)
    # Through the run: no L-BFGS step, the finish's step on the held Hessian,
    # and that Hessian kept for the point; not a run that never left its
    # start, though here it ends where the objective refuses the step.
    x0 = [3.05, -2.5]
    kw = (maxiter=200, gap_tol=5e-7, converge_tol=5e-5, newton=true, certify=true,
        newton_curvature=:chord, progress=false, verbose=false)
    m = _endgame_mock(q)
    r = C.ctsem_optimize(m, x0; newton_hessian=H, newton_hessian_at=x0,
        overshoot_probe=:off, kw...)
    @test r.converged && r.stop_reason == "gap"
    @test r.iterations == r.newton_steps == 1
    @test r.newton_hessians == 0 && m.hessians[] == 0
    @test r.hessian == H && r.hessian_evaluated_at == x0
    @test r.minimizer ≈ [3.0, -2.5] atol = 1e-10
    near = p -> sqrt((p[1] - 3.0)^2 + (p[2] + 2.5)^2) < 0.1
    stuck = _endgame_mock(q; g = p -> ForwardDiff.gradient(q, p) .+ (near(p) ? [0.02, 0.0] : [0.0, 0.0]))
    s = C.ctsem_optimize(stuck, [3.0, -2.5]; newton_hessian=H,
        newton_hessian_at=[3.0, -2.5], overshoot_probe=:off, kw...)
    @test s.iterations == 0 && s.minimizer == [3.0, -2.5]
    @test s.converged && !s.stalled
    @test s.resolution ≈ 0.02^2 / 2 && s.converge_floor == s.resolution
    # Farther off the stage is L-BFGS's first, as any is.
    f = C.ctsem_optimize(_endgame_mock(q), [4.0, -1.0]; newton_hessian=H,
        newton_hessian_at=[4.0, -1.0], overshoot_probe=:off, kw...)
    @test f.iterations > f.newton_steps
    @test f.minimizer ≈ [3.0, -2.5] atol = 1e-6
    # `:cleared`: the caller probed the start, so a run that ends beside it is
    # not probed again, and one that ends farther is. A third coordinate the
    # objective does not read is flat, which is what the probe pulls back.
    q3 = p -> q(p[1:2])
    H3 = ForwardDiff.hessian(q3, [3.0, -2.5, 5.0])
    count(probe, start) = (mm = _endgame_mock(q3);
        C.ctsem_optimize(mm, start; newton_hessian=H3, newton_hessian_at=start,
            overshoot_probe=probe, kw...); mm.calls[])
    beside = [3.05, -2.5, 5.0]
    @test count(:cleared, beside) == count(:off, beside) < count(:magnitude, beside)
    away = [4.0, -1.0, 5.0]
    @test count(:cleared, away) == count(:magnitude, away) > count(:off, away)
end

@testset "a finish that ends on its walk is the run's finish" begin
    C = ContinuousTimeSEM
    # `newton_final = :walked`: the finish returns the matrix its walk
    # stepped on and no exact Hessian for where it ended. Read as a finish
    # with no usable Hessian, the walk was dropped and L-BFGS went on, so the
    # run handed back neither, and its caller formed the exact Hessian the
    # walk was to stand in for.
    q = p -> -0.5 * ((p[1] - 0.3)^2 + 4 * (p[2] + 0.2)^2) - 0.05 * (p[1] - 0.3)^4
    m = _endgame_mock(q)
    # L-BFGS hands over as soon as it has spent the Hessian's cost
    # (`newton_switch` above any step's gain), so the finish has a walk to make
    # however close L-BFGS would have come by itself: left to its own rule it
    # reached the gap tolerance from most starts, and the finish took no step.
    r = C.ctsem_optimize(m, [1.5, 0.8]; maxiter=200, gap_tol=1e-2,
        converge_tol=1e-8, newton=true, certify=true, newton_curvature=:chord,
        newton_final=:walked, newton_switch=10.0, progress=false, verbose=false,
        overshoot_probe=:off)
    @test r.newton_steps >= 1
    @test size(r.newton_walked) == (2, 2)
    @test r.newton_hessians == 1 && m.hessians[] == 1
    # Such a stage is an intermediate one: its point is no estimate, so its
    # gap rule is held to a tenth of a standard error, the most any bar rises
    # to, where a stage that will be certified is held to `gap_tol`.
    ill = p -> -0.5 * sum(collect(range(1.0, 1e3; length = 8)) .* (p .- 1) .^ 2)
    kw = (maxiter=500, gap_tol=1e-10, converge_tol=1e-8, newton=true, certify=true,
        newton_curvature=:chord, progress=false, verbose=false, overshoot_probe=:off)
    tight = C.ctsem_optimize(_endgame_mock(ill), zeros(8); kw...)
    loose = C.ctsem_optimize(_endgame_mock(ill), zeros(8); newton_final=:walked, kw...)
    @test tight.gap_floor == 1e-10 && loose.gap_floor == C._CTSEM_RESOLUTION_CAP
    @test loose.iterations - loose.newton_steps <= tight.iterations - tight.newton_steps
    @test ill(ones(8)) - ill(loose.minimizer) < C._CTSEM_RESOLUTION_CAP
    # `:dear` is one only where its walk would be on the Krylov model.
    dear = C.ctsem_optimize(_endgame_mock(ill), zeros(8); newton_final=:dear, kw...)
    @test dear.gap_floor == 1e-10
    # A stage to be certified whose finish is the Krylov model's: L-BFGS gives
    # way a tenth of the reuse distance from the exact Hessian that follows,
    # and that Hessian's steps are held to the certification's
    # tolerance. (The mock has no products, so the finish goes straight to the
    # exact Hessian.)
    reach = C.ctsem_optimize(_endgame_mock(ill), zeros(8);
        merge(kw, (newton_curvature=:krylov,))...)
    @test reach.gap_floor == C._ctsem_hessian_reach(C._CTSEM_REACH_MARGIN * C._CTSEM_HESSIAN_REUSE_SE)
    @test reach.iterations - reach.newton_steps <= tight.iterations - tight.newton_steps
    @test reach.newton_steps >= 1
    @test ill(ones(8)) - ill(reach.minimizer) < 1e-8
end

@testset "ctsem_optimize hands the endgame's numbers back" begin
    # From beside the saddle above: L-BFGS converges into it (the gradient in y
    # is exactly zero along y = 0) and hands over, and the finish escapes.
    m = _endgame_mock(p -> -0.5 * p[1]^2 + 0.5 * p[2]^2 - 0.25 * p[2]^4)
    r = ContinuousTimeSEM.ctsem_optimize(m, [0.5, 0.0]; maxiter=200,
        gap_tol=1e-8, newton=true, certify=true,
        progress=false, verbose=false, overshoot_probe=:off)
    @test r.newton_escapes == 1
    @test abs(r.minimizer[2]) ≈ 1 atol = 1e-6
    @test r.maximum_loglik ≈ 0.25 atol = 1e-10
    @test !r.newton_saddle
    @test size(r.hessian) == (2, 2)
    @test r.hessian_evaluated_at == r.minimizer
    @test r.hessian_distance == 0
    @test r.stop_reason in ("gap", "gradient", "linesearch")
    @test length(r.newton_history_kind) == r.newton_steps
    @test "saddle" in r.newton_history_kind
    # With nothing to certify, no probe; the steps are still taken where the
    # Hessian is cheap, as they always were.
    bare = ContinuousTimeSEM.ctsem_optimize(m, [0.5, 0.0]; maxiter=200,
        gap_tol=1e-8, newton=true, certify=false,
        progress=false, verbose=false, overshoot_probe=:off)
    @test bare.newton_steps >= 1
    @test !bare.probe_ran
end

@testset "the progress callback hears the finish, at the finish's own point" begin
    # The callback, which R's checkpointing reads its restart point from, was
    # called from L-BFGS only, so it fell silent for as long as the finish ran:
    # five hours on the SNSF pilot. Here L-BFGS climbs towards the saddle on
    # y = 0 (the eighth coordinate) and the finish escapes it, so a point off
    # that line can only have come from the finish. The ill-conditioned block
    # beside it keeps L-BFGS going past a Hessian's cost, so the hand-over is
    # early and the finish has a Newton step to take before the escape.
    D = collect(range(1.0, 1e3; length = 7))
    f = p -> -0.5 * sum(D .* p[1:7] .^ 2) + 0.5 * p[8]^2 - 0.25 * p[8]^4
    seen = Tuple{Int,Float64,Vector{Float64}}[]
    cb = (iteration, total, value, gnorm, x) ->
        (push!(seen, (Int(iteration), Float64(value), copy(x))); nothing)
    r = ContinuousTimeSEM.ctsem_optimize(_endgame_mock(f), vcat(ones(7), 0.0);
        maxiter=200, gap_tol=1e-8, newton=true,
        certify=false, progress=false, verbose=false, overshoot_probe=:off,
        progress_callback=cb, callback_every=0.0)
    @test r.newton_escapes == 1
    last_lbfgs = r.iterations - r.newton_steps
    finish = filter(s -> s[1] > last_lbfgs, seen)
    @test length(unique(first.(finish))) == r.newton_steps
    # The closing call is forced whatever happened before it, so what shows the
    # finish being heard is a call between L-BFGS's last iteration and it.
    @test r.newton_steps >= 2
    @test any(s -> last_lbfgs < s[1] < r.iterations, seen)
    @test all(s -> abs(s[3][8]) < 1e-8, filter(s -> s[1] <= last_lbfgs, seen))
    @test any(s -> abs(s[3][8]) > 0.5, finish)
    # Each point the finish reports is the one its value was taken at -- not the
    # last point evaluated, which may be a Hessian column or a rejected trial.
    @test all(s -> s[2] ≈ f(s[3]), finish)
    @test seen[end][3] == r.minimizer
end

@testset "ctsem_optimize goes back to L-BFGS when the hand-over was early" begin
    # A quadratic L-BFGS needs more than a Hessian's cost (8 gradients) for,
    # with a Hessian a hundredfold too large, and the switch set so high that
    # L-BFGS hands over as soon as it has spent that: the finish hands back,
    # L-BFGS runs to its own stopping rule, and the finish runs again there.
    # Everything either finish did is counted.
    D = collect(range(1.0, 1e3; length = 8))
    c = collect(range(-1.0, 1.0; length = 8))
    f = p -> -0.5 * sum(D .* (p .- c) .^ 2)
    m = _endgame_mock(f; h = p -> -100.0 * Matrix(Diagonal(D)))
    r = ContinuousTimeSEM.ctsem_optimize(m, c .+ 1.0; maxiter=200,
        gap_tol=1e-8, newton=true, newton_switch=1e6,
        certify=false, progress=false, verbose=false, overshoot_probe=:off)
    @test r.newton_handback
    # Within the gap rule, in objective units. The finish's Hessian is wrong,
    # so it cannot polish, and where L-BFGS stops along the soft directions
    # depends on its path: 1.7e-6 away and 1e-10 short, resumed from its pairs.
    @test f(c) - f(r.minimizer) < 1e-8
    @test r.newton_steps >= 1
    @test length(r.newton_history_kind) == r.newton_steps
    @test r.newton_hessians == m.hessians[] == 2
    @test r.iterations > r.newton_steps
    @test r.stop_reason in ("gap", "gradient", "linesearch")
    # With the Hessian right, the early hand-over is borne out and kept.
    kept = ContinuousTimeSEM.ctsem_optimize(_endgame_mock(f), c .+ 1.0;
        maxiter=200, gap_tol=1e-8, newton=true,
        newton_switch=1e6, certify=false, progress=false, verbose=false,
        overshoot_probe=:off)
    @test !kept.newton_handback
    @test maximum(abs, kept.minimizer .- c) < 1e-8
end


@testset "the cap the closing line reports is L-BFGS's, not the finish's steps" begin
    # The finish's steps count in the line but not against `maxiter`: a dear
    # Hessian is walked for as many steps as it cost, so on a large model they
    # alone can pass the cap in a fit that converged. The exponential tail
    # needs about a dozen steps after L-BFGS stops at its third iteration -- a
    # metric a million times too stiff makes its predicted gain negligible --
    # on a chord too dear to hand back (a budget of one step).
    m = _endgame_mock(p -> -0.5e4 * p[1]^2 - 1e-4 * exp(2 * p[2]))
    lines = String[]
    r = ContinuousTimeSEM.ctsem_optimize(m, [0.01, 0.0]; maxiter=3,
        gap_tol=1e-8, newton=true, precondition=[1e6, 1e6],
        newton_maxit=1, newton_curvature=:chord,
        certify=false, progress=true, progress_every=1e-9,
        progress_sink=(text, kind) -> (push!(lines, text); nothing),
        verbose=false, overshoot_probe=:off)
    @test r.iterations > 3
    @test r.stop_reason != "cap"
    @test any(occursin("iterations", l) for l in lines)
    @test !any(occursin("ITERATION CAP", l) for l in lines)
end

@testset "an early hand-over waits until L-BFGS has spent what a Hessian costs" begin
    # An ill-conditioned quadratic L-BFGS needs more than 8 iterations for, 8
    # parameters wide, so a Hessian costs 8 gradients. However high the switch,
    # L-BFGS hands over only once it has spent that, and the finish's step
    # budget no longer decides anything. With the switch alone it handed over
    # after one iteration, as a 529-parameter marginal fit did with 140 nats
    # to climb (ECLS-K, dev2).
    D = collect(range(1.0, 1e3; length = 8))
    c = collect(range(-1.0, 1.0; length = 8))
    f = p -> -0.5 * sum(D .* (p .- c) .^ 2)
    x0 = c .+ 1.0
    kw = (maxiter=500, gap_tol=1e-8, certify=false, progress=false,
        verbose=false, overshoot_probe=:off)
    alone = ContinuousTimeSEM.ctsem_optimize(_endgame_mock(f), x0; newton=false, kw...)
    @test alone.iterations > 8
    for budget in (3, 30)
        r = ContinuousTimeSEM.ctsem_optimize(_endgame_mock(f), x0; newton=true,
            newton_switch=1e6, newton_maxit=budget, kw...)
        @test r.iterations - r.newton_steps == 8
        @test maximum(abs, r.minimizer .- c) < 1e-8
    end
    # Where L-BFGS stops by its own rule before it has spent a Hessian's cost
    # -- a well-conditioned quadratic 40 wide -- the finish starts there.
    D40 = collect(range(1.0, 2.0; length = 40))
    c40 = collect(range(-1.0, 1.0; length = 40))
    f40 = p -> -0.5 * sum(D40 .* (p .- c40) .^ 2)
    own = ContinuousTimeSEM.ctsem_optimize(_endgame_mock(f40), c40 .+ 1.0;
        newton=false, kw...)
    @test own.iterations < 40
    r40 = ContinuousTimeSEM.ctsem_optimize(_endgame_mock(f40), c40 .+ 1.0;
        newton=true, newton_switch=1e6, kw...)
    @test r40.iterations - r40.newton_steps == own.iterations
    @test !r40.newton_handback
end

# Shared with `test_laplace.jl`; see `laplace_fixtures.jl`.
isdefined(@__MODULE__, :_LAPLACE_LINEAR_OBJECTIVE) ||
    include(joinpath(@__DIR__, "laplace_fixtures.jl"))

# The nonlinear Laplace fixture's model -- a random initial level, a drift that
# grows with the state, free diffusion and manifest mean -- over data simulated
# from a process of that shape, fifty subjects of eight waves, so its optimum
# is interior and determined in every direction. The shared linear fixture is
# not, twice over: it frees T0MEANS, CINT and MANIFESTMEANS together, three
# means of which the data determine two, and its deterministic sinusoids put
# the optimum out along flat transforms (raw drift near 35, diffusion near -47).
# There the floored Newton step walks a nearly flat ray far in raw units however
# little it moves in standard errors -- measured on that fixture and on OU data
# fitted by the same model: a thousandth of a standard error came back as a
# second Hessian. Built on the shared nonlinear fixture's parameter object, so
# no new model type is compiled.
function _endgame_laplace_objective(; nsubjects=50, nobs=8, seed=20260925)
    rng = Random.MersenneTwister(seed)
    starts = Int[]; times = Float64[]; ys = Float64[]
    a = -0.5; dt = 0.5; substeps = 20; h = dt / substeps
    position = 1
    for s in 1:nsubjects
        push!(starts, position)
        state = 0.5 + 0.8 * randn(rng) + 0.4 * randn(rng)
        for t in 1:nobs
            if t > 1
                for _ in 1:substeps
                    state += a * (1 + 0.15 * state) * state * h +
                        0.3 * sqrt(h) * randn(rng)
                end
            end
            push!(times, dt * (t - 1))
            push!(ys, state + 0.2 + 0.3 * randn(rng))
            position += 1
        end
    end
    objective = ctsem_objective(_LAPLACE_NONLINEAR_OBJECTIVE.params, starts,
        times, reshape(ys, 1, :))
    return ctsem_laplace_objective(objective, [1], [5], Int[], [1.0])
end

@testset "a Laplace fit's finish ends on one Hessian when its steps are small" begin
    # The Laplace Hessian is 2 npar warm-started gradients, so the finish takes
    # one at the hand-over, reuses it for its steps (the chord) and keeps it as
    # the final one when they moved the estimate less than a hundredth of a
    # standard error. Deterministic below: from the optimum, and from the
    # optimum moved along its best-determined direction by a thousandth of a
    # standard error and by half of one.
    laplace = _endgame_laplace_objective()
    start = [0.5, -0.4, -1.0, 0.2, 0.0]
    fit = ctsem_laplace_optimize(laplace, start; maxiter=500,
        gap_tol=1e-8, newton=true, certify=true,
        progress=false)
    @test fit.converged
    @test fit.newton_hessians >= 1
    @test size(fit.hessian) == (length(start), length(start))
    @test length(fit.hessian_evaluated_at) == length(start)
    @test fit.hessian_distance <= ContinuousTimeSEM._CTSEM_HESSIAN_REUSE_SE
    best = collect(Float64, fit.minimizer)
    split = ContinuousTimeSEM._ctsem_information_split(-fit.hessian)
    # Interior and determined in every direction, or this tests something else.
    @test all(split.trusted)
    k = argmax(split.values)
    along(amount) = best .+ (amount / sqrt(split.values[k])) .* split.vectors[:, k]
    fg! = ContinuousTimeSEM._ctsem_trial_closure(laplace, :adjoint)
    function finish_from(x0)
        G = zeros(length(x0))
        f = fg!(0.0, G, x0)
        ContinuousTimeSEM._ctsem_newton_finish(laplace, x0, f, G, fg!;
            curvature = :chord)
    end
    here = finish_from(best)
    @test here.full_hessians == 1
    @test here.hessian_at == best
    @test here.distance <= ContinuousTimeSEM._CTSEM_HESSIAN_REUSE_SE
    near = finish_from(along(1e-3))
    @test near.steps >= 1
    @test near.full_hessians == 1
    @test near.hessian_at == along(1e-3)
    @test 0 < near.distance <= ContinuousTimeSEM._CTSEM_HESSIAN_REUSE_SE
    @test near.gain < 1e-8
    # Past the reuse distance the Hessian is formed again.
    far = finish_from(along(3.0))
    @test far.full_hessians >= 2
    @test far.hessian_at == far.x
    @test far.distance == 0
    # And without a certification to read it, the Laplace route runs no finish
    # at all: its Hessian would be one nobody asked for.
    bare = ctsem_laplace_optimize(_endgame_laplace_objective(), start;
        maxiter=500, gap_tol=1e-8, newton=true,
        certify=false, progress=false)
    @test bare.newton_hessians == 0
end

@testset "every route walks one Hessian, whatever it costs" begin
    # Whether a fresh Hessian pays is the walk's to judge, against what one
    # costs (`_ctsem_hessian_cost`): no route refreshes at every step by size.
    laplace = _endgame_laplace_objective(; nsubjects=5)
    curvature = ContinuousTimeSEM._ctsem_finish_curvature
    @test curvature(laplace.objective) === :chord
    # A Laplace objective whose units have coordinates walks the Krylov model,
    # which falls back to the chord where the exact Hessian is cheap
    # (`_CTSEM_KRYLOV_MIN_COST`).
    @test curvature(laplace) === :krylov
    @test curvature(nothing) === nothing
    @test ContinuousTimeSEM._ctsem_hessian_cost(laplace.objective, 529) == 529
    @test ContinuousTimeSEM._ctsem_hessian_cost(laplace, 529) == 1058
end

@testset "the structured model learns what the outer product misses, and steps while it predicts" begin
    # `CTSEMStructured`: B, the centred outer product of the units' scores plus
    # the prior's precision, and A, learned by SR1 from the secant residual. A
    # Hessian that differs from B by rank one is B + A after one step, and
    # the next step is then Newton's. Fixed scores, so B is the same at every
    # point.
    rng = Random.MersenneTwister(3)
    n = 4; N = 30
    S = randn(rng, N, n)
    Sc = S .- sum(S; dims=1) ./ N
    precision = fill(0.5, n)
    B0 = transpose(Sc) * Sc .+ Diagonal(precision)
    v = randn(rng, n)
    H = B0 .+ v * transpose(v)
    g0 = randn(rng, n)
    f(x) = dot(g0, x) + dot(x, H * x) / 2
    grad(x) = g0 .+ H * x
    store = ContinuousTimeSEM.CTSEMScoreStore(N, n)
    at!(x) = (copyto!(store.S, S); copyto!(store.x, x); store.valid = true)
    m = ContinuousTimeSEM.CTSEMStructured(store, precision, n)
    x0 = zeros(n); at!(x0)
    # Not in use until it has predicted a step better than L-BFGS.
    @test ContinuousTimeSEM._ctsem_structured_direction(m, x0, grad(x0)) === nothing
    @test ContinuousTimeSEM._ctsem_structured_B!(m, x0)
    @test m.B ≈ B0
    # A step L-BFGS took at alpha = 1, at half of Newton's length.
    s = -(H \ grad(x0)) ./ 2
    x1 = x0 .+ s; at!(x1)
    ContinuousTimeSEM._ctsem_structured_update!(m, x0, x1, grad(x0), grad(x1),
        f(x0), f(x1), s, 1.0, false)
    @test m.B .+ m.A ≈ H
    # The update read B only through its products with the step, from the
    # scores: B is formed for a step the model takes, not at every iteration.
    @test m.Bx == x0
    @test ContinuousTimeSEM._ctsem_structured_Bmul(S, precision, s) ≈ B0 * s
    # In use, its step is Newton's, to the minimum.
    m.active = true
    d = ContinuousTimeSEM._ctsem_structured_direction(m, x1, grad(x1))
    @test x1 .+ d ≈ -(H \ g0)
    # Never longer than twice the last accepted step.
    @test m.last ≈ norm(s)
    m.last = 1e-3
    @test norm(ContinuousTimeSEM._ctsem_structured_direction(m, x1, grad(x1))) ≈ 2e-3
    m.last = norm(s)
    # A step it predicted exactly keeps it in use; one it overstated by more
    # than twice hands back to L-BFGS.
    x2 = x1 .+ d; at!(x2)
    ContinuousTimeSEM._ctsem_structured_update!(m, x1, x2, grad(x1), grad(x2),
        f(x1), f(x2), d, 1.0, true)
    @test m.active
    @test m.steps == 1
    at!(x1)
    @test ContinuousTimeSEM._ctsem_structured_B!(m, x1)
    at!(x2)
    gain = f(x1) - f(x2)
    ContinuousTimeSEM._ctsem_structured_update!(m, x1, x2, grad(x1), grad(x2),
        f(x1), f(x1) - gain / 3, d, 1.0, true)
    @test !m.active
    # Scores the store holds for another point build nothing.
    store.valid = false
    @test !ContinuousTimeSEM._ctsem_structured_B!(m, x2)
end

# A stand-in route for the local curvature: its Hessian columns are a fixed
# matrix's (`_ctsem_local_columns`).
struct _LocalQuadratic
    H::Matrix{Float64}
end
ContinuousTimeSEM._ctsem_local_columns(o::_LocalQuadratic, x::AbstractVector,
    cols::AbstractVector{Int}, S::AbstractMatrix; kw...) = o.H[:, cols]

@testset "the local curvature is exact where it is cheap and the scores' elsewhere" begin
    # `CTSEMLocalCurvature`: three parameters read by 3 of 40 units take their
    # Hessian columns exactly; the other five, read by every unit, keep the
    # score information's model of their curvature given the three.
    C3 = ContinuousTimeSEM
    rng = Random.MersenneTwister(7)
    n = 8; N = 40; C = 1:3; G = 4:8
    S = randn(rng, N, n)
    S[4:N, C] .= 0
    cols, cost = C3._ctsem_local_select(S)
    @test cols == collect(C)
    @test cost ≈ 9 / N
    # Columns no unit reads twice share a point: here the three local ones are
    # read by the same three units, so each needs its own; with readers apart,
    # one point serves two.
    @test length(C3._ctsem_local_colours([[1, 2], [1, 3], [2]], 3)) == 2
    @test sort(length.(C3._ctsem_local_colours([[1, 2], [3], [4, 5]], 5))) == [3]
    precision = fill(0.5, n)
    B = C3._ctsem_score_information!(zeros(n, n), S, precision)
    Sc = S .- sum(S; dims=1) ./ N
    @test B ≈ transpose(Sc) * Sc .+ Diagonal(precision)
    # A Hessian whose local block is far stiffer and more ill-conditioned than
    # the three units' scores say.
    U = qr(randn(rng, 3, 3)).Q * Diagonal([1e4, 30.0, 0.05])
    H = copy(B)
    H[C, C] .+= U * transpose(U)
    P, Pinv = C3._ctsem_local_assemble(H[:, C], collect(C), B)
    @test P[C, :] ≈ H[C, :]
    @test P[:, C] ≈ H[:, C]
    schur(M) = M[G, G] .- M[G, C] * (M[C, C] \ M[C, G])
    @test schur(P) ≈ schur(B)
    @test Pinv * P ≈ Matrix(I, n, n)
    # The finish's Krylov model takes it as its preconditioner as it takes
    # the scores' (`_ctsem_newton_finish`'s `krylov_base`).
    @test C3._ctsem_krylov_model(B).M ≈ C3._ctsem_krylov_model(S, precision).M
    # Far from an optimum the local block can have negative curvature: taken
    # at its size, as the finish takes it.
    Hn = copy(H)
    E = eigen(Symmetric(Hn[C, C]))
    Hn[C, C] .= E.vectors * Diagonal([-E.values[1]; E.values[2:end]]) *
        transpose(E.vectors)
    Pn, _ = C3._ctsem_local_assemble(Hn[:, C], collect(C), B)
    @test Pn[C, C] ≈ H[C, C]

    # Built once the run has spent what it costs, only where the scores
    # describe the point, and once they have described two: unit 1 reads
    # parameter 1 with a zero score at the first, which alone would leave it
    # out. Never where no column is cheap.
    store = C3.CTSEMScoreStore(N, n)
    lc = C3.CTSEMLocalCurvature(_LocalQuadratic(H), store, precision)
    at!(st, y, Sy) = (copyto!(st.S, Sy); copyto!(st.x, y); st.valid = true)
    x0 = fill(0.1, n)
    x = zeros(n)
    @test !C3._ctsem_local_due(lc, x0)
    S0 = copy(S)
    S0[1, 1] = 0.0
    at!(store, x0, S0)
    lc.since = 1
    @test !C3._ctsem_local_due(lc, x0)
    @test !lc.readers[1, 1] && lc.seen == 1
    @test !C3._ctsem_local_due(lc, x0)
    @test lc.seen == 1
    at!(store, x, S)
    @test C3._ctsem_local_due(lc, x)
    @test lc.readers == (S .!= 0)
    @test lc.columns == collect(C)
    @test C3._ctsem_local_build!(lc, x) ≈ Pinv
    @test (lc.builds, lc.since, lc.spent) == (1, 0, cost)
    # Each rebuild waits twice as long as the last: at a cost of one
    # gradient, two after the first build, four after the second.
    lc.cost = 1.0
    lc.since = 1
    @test !C3._ctsem_local_due(lc, x)
    lc.since = 2
    @test C3._ctsem_local_due(lc, x)
    C3._ctsem_local_build!(lc, x)
    lc.since = 3
    @test !C3._ctsem_local_due(lc, x)
    lc.since = 4
    @test C3._ctsem_local_due(lc, x)
    # A run that starts on another's (`_ctsem_local_start!`) chooses its columns as a
    # first run does and waits as that run's next build would.
    carried = C3.CTSEMLocalCurvature(_LocalQuadratic(H), store, precision)
    carried.builds = 2
    carried.since = 0
    @test !C3._ctsem_local_due(carried, x)
    at!(store, x0, S)
    @test !C3._ctsem_local_due(carried, x0)
    @test carried.columns == collect(C)
    carried.since = ceil(Int, 4 * carried.cost)
    @test C3._ctsem_local_due(carried, x0)
    shared = C3.CTSEMLocalCurvature(_LocalQuadratic(H), C3.CTSEMScoreStore(N, n),
        precision)
    shared.since = 100
    at!(shared.store, x, randn(rng, N, n))
    @test !C3._ctsem_local_due(shared, x)
    @test !shared.done
    at!(shared.store, x0, randn(rng, N, n))
    @test !C3._ctsem_local_due(shared, x0)
    @test shared.done

    # L-BFGS on the quadratic: with the local curvature it reaches the minimum
    # in fewer iterations than with the learned diagonal alone.
    g0 = randn(rng, n)
    fg! = function (F, Gout, y)
        if Gout !== nothing
            Gout .= g0 .+ H * y
            copyto!(store.S, S); copyto!(store.x, y); store.valid = true
        end
        F === nothing ? nothing : dot(g0, y) + dot(y, H * y) / 2
    end
    store.valid = false
    plain = C3._ctsem_lbfgs(fg!, zeros(n); diagonal=true, maxiter=2000,
        g_tol=1e-6)
    lc = C3.CTSEMLocalCurvature(_LocalQuadratic(H), store, precision)
    store.valid = false
    withlocal = C3._ctsem_lbfgs(fg!, zeros(n); diagonal=true, maxiter=2000,
        g_tol=1e-6, local_curvature=lc)
    @test lc.builds >= 1
    # A run that stops where its largest gradient is under `g_tol` is within
    # `|H^-1| sqrt(n) g_tol` of the minimum and no closer: a relative bar of
    # 1e-5 sat at that distance, and a runner's last bits failed it (juliaFit
    # 241deaa7, by 3 per cent). The plain run can stop on its line search
    # instead, on this curvature of 1e8 against 4: on dev1 (2026-11-01) it did
    # after 98 iterations, at max|g| 4.3e-4 and 8.0e-7 from the minimum
    # against that bar's 7.4e-7, with 1.3e-11 left to gain. Either stop is the
    # minimum for any purpose; what is asserted is the one it reports.
    reach = opnorm(inv(H)) * sqrt(n) * 1e-6
    @test withlocal.g_converged && norm(withlocal.minimizer .+ H \ g0) <= reach
    gp = g0 .+ H * plain.minimizer
    @test plain.g_converged ? norm(plain.minimizer .+ H \ g0) <= reach :
        (plain.linesearch_failed && dot(gp, H \ gp) / 2 < 1e-9)
    @test withlocal.iterations < plain.iterations
end

# A stand-in route with units, their scores and a local curvature: the
# minimised objective is `sum_U (a_U'x - b_U)^2 / 2 + x' diag(precision) x / 2`,
# a unit reading the parameters where its row of `A` is nonzero.
mutable struct _LocalMock <: ContinuousTimeSEM.CTSEMOptimisable
    A::Matrix{Float64}
    b::Vector{Float64}
    precision::Vector{Float64}
end
_local_mock_hessian(m::_LocalMock) = transpose(m.A) * m.A + Diagonal(m.precision)
function ContinuousTimeSEM.ctsem_evaluate(m::_LocalMock, x::AbstractVector;
        gradient::Bool=true, contributions::Bool=false, gradient_method=:adjoint)
    y = collect(Float64, x)
    r = m.A * y .- m.b
    return (value = -sum(abs2, r) / 2 - sum(m.precision .* abs2.(y)) / 2,
        gradient = gradient ? -(transpose(m.A) * r) .- m.precision .* y : nothing,
        row_loglik = Float64[], subject_loglik = Float64[])
end
ContinuousTimeSEM.ctsem_hessian(m::_LocalMock, x::AbstractVector;
    chunk::Integer=0, progress=nothing) = -Matrix(_local_mock_hessian(m))
ContinuousTimeSEM._ctsem_params(::_LocalMock) = nothing
ContinuousTimeSEM._ctsem_saturated_for(::_LocalMock, minimizer) = Int[]
ContinuousTimeSEM._ctsem_finish_curvature(::_LocalMock) = :exact
ContinuousTimeSEM._ctsem_cheap_hessian(::_LocalMock) = true
ContinuousTimeSEM._ctsem_scores_supported(::_LocalMock) = true
ContinuousTimeSEM._ctsem_nunits(m::_LocalMock) = size(m.A, 1)
ContinuousTimeSEM._ctsem_local_capable(::_LocalMock) = true
ContinuousTimeSEM._ctsem_prior_objective(m::_LocalMock) = m
ContinuousTimeSEM._ctsem_prior_precision(m::_LocalMock, npar::Integer) = copy(m.precision)
ContinuousTimeSEM._ctsem_local_columns(m::_LocalMock, x::AbstractVector,
    cols::AbstractVector{Int}, S::AbstractMatrix; kw...) = _local_mock_hessian(m)[:, cols]
# It keeps a run's local curvature, as the engine's objectives do.
ContinuousTimeSEM._ctsem_local_held(m::_LocalMock) =
    get(ContinuousTimeSEM._CTSEM_LOCAL_HELD, m, nothing)
ContinuousTimeSEM._ctsem_local_hold!(m::_LocalMock,
    held::ContinuousTimeSEM.CTSEMLocalHeld) =
    (ContinuousTimeSEM._CTSEM_LOCAL_HELD[m] = held; nothing)
function ContinuousTimeSEM._ctsem_optimise_trial_scores(m::_LocalMock, x,
        gradient_method, limit::Real, log, store::ContinuousTimeSEM.CTSEMScoreStore)
    y = collect(Float64, x)
    e = ContinuousTimeSEM.ctsem_evaluate(m, y)
    # The units' scores of the maximised objective, the prior's gradient out.
    copyto!(store.S, -((m.A * y .- m.b) .* m.A))
    copyto!(store.x, y)
    store.valid = true
    return (evaluated=(value=e.value, gradient=e.gradient), valid=true)
end

@testset "a cold run builds the local curvature before a walk on the Krylov model" begin
    C = ContinuousTimeSEM
    # Asked for once a run, where none is built or carried and the scores
    # describe the point; the next reading of that point then builds it
    # whatever the run has spent.
    rng = Random.MersenneTwister(7)
    n = 8; N = 40
    S = randn(rng, N, n)
    S[4:N, 1:3] .= 0
    precision = fill(0.5, n)
    H = C._ctsem_score_information!(zeros(n, n), S, precision)
    store = C.CTSEMScoreStore(N, n)
    at!(st, y, Sy) = (copyto!(st.S, Sy); copyto!(st.x, y); st.valid = true)
    x0 = fill(0.1, n); x = zeros(n)
    lc = C.CTSEMLocalCurvature(_LocalQuadratic(H), store, precision)
    @test !C._ctsem_local_want!(nothing, x)
    @test !C._ctsem_local_want!(lc, x)          # no scores yet
    at!(store, x0, S)
    @test !C._ctsem_local_due(lc, x0)           # one point read
    at!(store, x, S)
    @test !C._ctsem_local_want!(lc, x0)         # the scores are another point's
    lc.cost = 100.0
    @test !C._ctsem_local_due(lc, x)            # two read, the cost not spent
    lc.cost = 100.0
    @test C._ctsem_local_want!(lc, x) && lc.wanted
    @test C._ctsem_local_due(lc, x)
    @test !C._ctsem_local_want!(lc, x)          # once a run
    C._ctsem_local_build!(lc, x)
    lc.cost = 100.0
    @test lc.builds == 1 && !C._ctsem_local_due(lc, x)
    carried = C.CTSEMLocalCurvature(_LocalQuadratic(H), store, precision)
    carried.builds = 1
    @test !C._ctsem_local_want!(carried, x)
    none = C.CTSEMLocalCurvature(_LocalQuadratic(H), store, precision)
    none.done = true
    @test !C._ctsem_local_want!(none, x)

    # In a run: ten groups of four units, each group with sixteen parameters
    # of its own (cheap: a tenth of the units read each, a build sixteen
    # gradients), and four every unit reads, one of them under a precision of
    # 1e8 and off its optimum. A cold run's first step is along that
    # coordinate, its one pair gives every coordinate that curvature, and its
    # second step predicts under the Hessian's reach with a hundred times
    # that to gain.
    rng = Random.MersenneTwister(11)
    groups = 10; per = 4; own = 16; common = 4
    N = groups * per; n = groups * own + common
    A = zeros(N, n)
    for U in 1:N
        g = (U - 1) ÷ per
        A[U, g * own .+ (1:own)] .= randn(rng, own)
        A[U, groups * own .+ (1:common)] .= randn(rng, common)
    end
    precision = fill(1.0, n)
    precision[n] = 1e8
    m = _LocalMock(A, 3 .* randn(rng, N), precision)
    Hm = _local_mock_hessian(m)
    best = Hm \ (transpose(A) * m.b)
    start = zeros(n); start[n] = 1e-3
    value(y) = C.ctsem_evaluate(m, y; gradient=false).value
    @test value(best) - value(start) > 1
    kw = (maxiter=500, gap_tol=1e-10, converge_tol=1e-8, newton=true, certify=true,
        newton_curvature=:krylov, progress=false, verbose=false, overshoot_probe=:off)
    lbfgs(r) = r.iterations - r.newton_steps
    # Without a local curvature the run hands over at its second step, and
    # the finish finds what is left.
    plain = C.ctsem_optimize(m, start; kw...)
    @test lbfgs(plain) == 2 && plain.local_builds == 0
    @test plain.newton_history_gain[1] > 1
    # With one, the hand-over waits for its first build, ahead of the
    # sixteen gradients the schedule would wait for, and L-BFGS goes on with
    # it to within the Hessian's reach.
    with = C.ctsem_optimize(m, start; lbfgs_local=true, kw...)
    @test with.local_builds == 1 && with.local_columns == groups * own
    @test lbfgs(with) > 2
    # The optimiser's gradients, not the flat walk's: the mock's prior of 1e8
    # on one coordinate puts every direction under 1e-7 of it among the
    # candidates the walk measures (`_ctsem_flat_walk`).
    @test with.g_calls - with.newton_steps - with.newton_flat_gradients < 16
    @test value(best) - value(with.minimizer) < C._ctsem_hessian_reach(C._CTSEM_HESSIAN_REUSE_SE)
    # A run handed a curvature is not cold: it stops by its rule, unbuilt.
    warm = C.ctsem_optimize(m, start; lbfgs_local=true, lbfgs_inverse=inv(Hm), kw...)
    @test warm.local_builds == 0
    C.ctsem_lbfgs_forget!(m)
    # Nor does a run whose finish forms the exact Hessian wait: its first
    # step shows what L-BFGS left.
    exact = C.ctsem_optimize(m, start; lbfgs_local=true,
        merge(kw, (newton_curvature=:auto, gap_tol=1e-2))...)
    @test exact.local_builds == 0
    for r in (plain, warm, exact)
        @test r.minimizer ≈ best atol = 1e-6
    end

    # The objective keeps the local curvature a run ended with
    # (`lbfgs_pairs = :objective`), and it goes to the objective a
    # smoothing pass moves to, the precisions' change on its diagonal
    # (`ctsem_lbfgs_carry!`). A run there starts on it: not cold, nothing
    # built, and its L-BFGS ends within a millionth of a nat of the maximum
    # (the finish has no step left to take), where without it the run
    # handed over at its second step with over a nat left.
    C.ctsem_lbfgs_forget!(m)
    @test C._ctsem_local_held(m) === nothing
    kept = C.ctsem_optimize(m, start; lbfgs_local=true, lbfgs_pairs=:objective, kw...)
    held = C._ctsem_local_held(m)
    @test kept.local_builds == 1
    @test held isa C.CTSEMLocalHeld && held.builds == 1
    @test held.inverse * held.P ≈ Matrix(I, n, n) rtol = 1e-6
    index = [1, n - 1]; delta = [2.0, 5.0]
    shift = zeros(n); shift[index] .= delta
    moved = _LocalMock(A, m.b, precision .+ shift)
    @test C._ctsem_local_carry!(moved, m, index, delta)
    got = C._ctsem_local_held(moved)
    @test got.P ≈ held.P .+ Diagonal(shift) && got.builds == 1
    @test got.inverse * got.P ≈ Matrix(I, n, n) rtol = 1e-6
    @test C._ctsem_local_held(m) === held
    bestmoved = _local_mock_hessian(moved) \ (transpose(A) * m.b)
    next = C.ctsem_optimize(moved, start; lbfgs_local=true, lbfgs_pairs=:objective, kw...)
    @test next.local_builds == 0
    short(o, at, top) = C.ctsem_evaluate(o, top; gradient=false).value -
        C.ctsem_evaluate(o, at; gradient=false).value
    @test short(moved, start, bestmoved) > 1
    @test short(moved, next.minimizer, bestmoved) < 1e-6
    @test C._ctsem_local_held(moved).builds == 1
    # An inverse the caller hands in is the run's, not the held one.
    own = C.ctsem_optimize(moved, start; lbfgs_local=true, lbfgs_pairs=:objective,
        lbfgs_inverse=inv(_local_mock_hessian(moved)), kw...)
    @test own.local_builds == 0 && C._ctsem_local_held(moved).builds == 1
    # A change that leaves the matrix indefinite hands nothing on, and a
    # forgotten objective holds none.
    @test !C._ctsem_local_carry!(moved, m, collect(1:n), fill(-1e9, n))
    @test C._ctsem_local_held(moved) === nothing
    C.ctsem_lbfgs_forget!(m)
    @test C._ctsem_local_held(m) === nothing
    @test !C._ctsem_local_carry!(moved, m, index, delta)
end

@testset "a fit with the structured model ends where L-BFGS alone does" begin
    # The marginal and Laplace routes, from near the optimum: the structured
    # model takes steps, and the run reaches the same maximum.
    laplace = _endgame_laplace_objective()
    start = [0.5, -0.4, -1.0, 0.2, 0.0]
    kw = (maxiter=500, gap_tol=1e-10, newton=false, certify=false,
        progress=false)
    best = ctsem_laplace_optimize(laplace, start; kw...)
    near = collect(Float64, best.minimizer) .+ 0.05
    plain = ctsem_laplace_optimize(laplace, near; kw...)
    with = ctsem_laplace_optimize(laplace, near; lbfgs_scores=true, kw...)
    @test with.structured_steps > 0
    @test plain.structured_steps == 0
    @test with.maximum_loglik ≈ plain.maximum_loglik atol=1e-6
    # The marginal objective has no random effect, nor its sd (parameter 5).
    marginal = laplace.objective
    mbest = ContinuousTimeSEM.ctsem_optimize(marginal, start[1:4]; kw...)
    mnear = collect(Float64, mbest.minimizer) .+ 0.05
    mplain = ContinuousTimeSEM.ctsem_optimize(marginal, mnear; kw...)
    mwith = ContinuousTimeSEM.ctsem_optimize(marginal, mnear; lbfgs_scores=true,
        kw...)
    @test mwith.structured_steps > 0
    @test mwith.maximum_loglik ≈ mplain.maximum_loglik atol=1e-6
end

# The overshoot probe's screen (`CTSEMProbeScreen`): a trial it sets aside must
# be one the full objective puts under the tolerance, and a value it reports
# must be the full objective's. Every trial of the search over every coordinate
# is judged both ways, at an optimum, where nothing gains, and with the random
# effect's scale collapsed, where pulling it back does.
@testset "the probe's screen keeps every trial the full objective gains on" begin
    C = ContinuousTimeSEM
    laplace = _endgame_laplace_objective(; nsubjects=300)
    best = ctsem_laplace_optimize(laplace, [0.5, -0.4, -1.0, 0.2, 0.0];
        maxiter=500, gap_tol=1e-10, newton=false, certify=false,
        progress=false, overshoot_probe=:off)
    x = collect(Float64, best.minimizer)
    collapsed = copy(x)
    collapsed[5] = -15.0
    tol = 1e-3
    N = C._ctsem_nunits(laplace)
    for (at, gaining) in ((x, false), (collapsed, true))
        v = C._ctsem_probe_value(laplace, at)
        screen = C._ctsem_probe_screen(laplace, at)
        @test screen isa C.CTSEMProbeScreen
        spent = 0
        full = 0
        gains = 0
        probe = copy(at)
        for set in C._ctsem_pullback_sets(at, Int[])
            for f in C._ctsem_pullback_fractions(maximum(p -> abs(at[p]), set))
                for p in set
                    probe[p] = f * at[p]
                end
                before = C.ctsem_opcounts()
                judged = C._ctsem_probe_trial(screen, laplace, probe, v, tol)
                after = C.ctsem_opcounts()
                exact = C._ctsem_probe_value(laplace, probe)
                gains += exact - v > tol
                exact - v > tol && @test isfinite(judged)
                isfinite(judged) && @test judged ≈ exact rtol=1e-10
                spent += after.overshoot_units - before.overshoot_units +
                    N * (after.overshoot_values - before.overshoot_values)
                full += N
            end
            for p in set
                probe[p] = at[p]
            end
        end
        @test (gains > 0) == gaining
        @test spent < full / 2
    end
    # The search itself, screened and not: the same verdict, and the same
    # point where it finds one, since the first trial that gains is kept.
    for at in (x, collapsed)
        v = C._ctsem_probe_value(laplace, at)
        on = C._ctsem_overshot(laplace, at, Int[], v, tol)
        C.ctsem_set_probe_screen!(false)
        off = try
            C._ctsem_overshot(laplace, at, Int[], v, tol)
        finally
            C.ctsem_set_probe_screen!(true)
        end
        @test on.overshot == off.overshot
        @test on.coordinates == off.coordinates
        @test on.point == off.point
        @test on.overshot ? on.gain ≈ off.gain : on.gain <= off.gain + 1e-9
    end
end

@testset "the probe's screen samples units that read a coordinate few read apart" begin
    C = ContinuousTimeSEM
    readers = falses(200, 3)
    readers[:, 1] .= true
    readers[1:10, 2] .= true
    readers[150:200, 3] .= true
    @test isempty(C._ctsem_screen_strata(readers, Int[]))
    @test C._ctsem_screen_strata(readers, [2]) == [collect(1:10)]
    @test C._ctsem_screen_strata(readers, [1, 2]) == [collect(1:10), collect(11:200)]
    @test C._ctsem_screen_strata(readers, [2, 3]) ==
        [collect(1:10), collect(150:200)]
    # A small stratum is taken whole, a large one by its share, never under
    # the floor.
    @test C._ctsem_screen_allot(10, 64, 200) == 10
    @test C._ctsem_screen_allot(190, 64, 200) == cld(64 * 190, 200)
    @test C._ctsem_screen_allot(20, 64, 200) == C._CTSEM_SCREEN_STRATUM
    # A whole stratum adds its units' change exactly, and a sampled one with
    # no spread adds its estimate alone.
    b = C._ctsem_screen_bound([[1.0, 2.0], fill(-1.0, 16)], [[0.0, 0.0], zeros(16)],
        [0.0, 0.0], [2, 100])
    @test b.estimate ≈ 3.0 - 100.0
    @test b.upper ≈ b.estimate
    # A sampled unit far above the rest: the unsampled units may hold more
    # like it, at the rule of three's rate.
    y = vcat(fill(-1.0, 15), 2.0)
    g = C._ctsem_screen_bound([y], [zeros(16)], [0.0], [100])
    @test g.upper >= g.estimate + (100 - 16) * (3 / 16) * (2.0 - sum(y) / 16)
    # Changes that are their first-order predictions and a constant: the
    # predictions' spread is no uncertainty, and the stratum's sum of them,
    # here zero, is known exactly.
    p = collect(range(-5.0, 5.0; length=16))
    r = C._ctsem_screen_bound([p .- 0.1], [p], [0.0], [100])
    @test r.estimate ≈ -10.0
    @test r.upper ≈ r.estimate atol=1e-9
    plain = C._ctsem_screen_bound([p .- 0.1], [zeros(16)], [0.0], [100])
    @test plain.upper > 100
end
