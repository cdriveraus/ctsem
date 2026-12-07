using LinearAlgebra
using DataFrames
using Random

# A substep mesh -- one count per row -- travels in the same slot as the
# `maxtimestep` rule. These tests pin that the two agree where they must, that
# the automatic mesh refines exactly the models that need it, and that every
# consumer of the objective (adjoint, state-explicit dimension) honours a mesh.

function _mesh_test_dataframe(; drift, jax, cint, diffusion, lambda, jy, manifestmeans,
    manifestvar, t0var, t0means, pars=zeros(1, 1), free=Dict(), predict=Dict())
    matrices = Symbol[]; rows = Int[]; cols = Int[]
    parnumber = Union{Missing,Int}[]; value = Union{Missing,Float64}[]
    transform = Union{Missing,String}[]; predicttransform = Union{Missing,String}[]
    updatetransform = Union{Missing,String}[]
    function addmat!(name::Symbol, mat::AbstractMatrix)
        for j in axes(mat, 2), i in axes(mat, 1)
            key = (name, i, j)
            push!(matrices, name); push!(rows, i); push!(cols, j)
            if haskey(free, key)
                pn, tf = free[key]
                push!(parnumber, pn); push!(value, missing); push!(transform, tf)
            else
                push!(parnumber, missing); push!(value, Float64(mat[i, j])); push!(transform, missing)
            end
            push!(predicttransform, get(predict, key, missing))
            push!(updatetransform, missing)
        end
    end
    addmat!(:DRIFT, drift); addmat!(:JAx, jax); addmat!(:CINT, cint)
    addmat!(:DIFFUSION, diffusion); addmat!(:LAMBDA, lambda); addmat!(:Jy, jy)
    addmat!(:MANIFESTMEANS, manifestmeans); addmat!(:MANIFESTVAR, manifestvar)
    addmat!(:T0VAR, t0var); addmat!(:T0MEANS, t0means); addmat!(:PARS, pars)
    DataFrame(matrix=matrices, row=rows, col=cols, parnumber=parnumber, value=value,
        transform=transform, predicttransform=predicttransform, updatetransform=updatetransform)
end

# Linear two-latent model, one cross effect free.
_MESH_LINEAR = ekf_from_data_frame(_mesh_test_dataframe(
    drift=[-0.5 0.3; 0.1 -0.3], jax=[-0.5 0.3; 0.1 -0.3], cint=[0.0; 0.0;;],
    diffusion=[0.2 0.0; 0.0 0.15], lambda=[1.0 0.0; 0.0 1.0], jy=[1.0 0.0; 0.0 1.0],
    manifestmeans=[0.0; 0.0;;], manifestvar=[0.1 0.0; 0.0 0.1],
    t0var=[1.0 0.0; 0.0 1.0], t0means=[0.0; 0.0;;],
    free=Dict((:DRIFT, 1, 2) => (1, "param[1]"), (:JAx, 1, 2) => (1, "param[1]"))))

# One latent whose drift strengthens with the state: f(x) = p (1 + c x) x, so the
# Jacobian p (1 + 2 c x) moves as the state does and one step per interval is
# not exact. `c` is PARS[1,1].
_MESH_NONLINEAR = ekf_from_data_frame(_mesh_test_dataframe(
    drift=[0.0;;], jax=[0.0;;], cint=[0.0;;], diffusion=[0.5;;], lambda=[1.0;;], jy=[1.0;;],
    manifestmeans=[0.0;;], manifestvar=[0.05;;], t0var=[1.0;;], t0means=[2.0;;],
    pars=[0.6;;],
    free=Dict((:PARS, 1, 1) => (1, "param[1]")),
    predict=Dict((:DRIFT, 1, 1) => "-0.8 * (1 + PARS[1,1] * state[1])",
        (:JAx, 1, 1) => "-0.8 * (1 + 2 * PARS[1,1] * state[1])")))

# One latent with a linear drift and noise that grows with the state, so the
# noise changes along each prediction as the mean decays from its start. `p`
# is PARS[1,1].
_MESH_NOISE = ekf_from_data_frame(_mesh_test_dataframe(
    drift=[-0.4;;], jax=[-0.4;;], cint=[0.0;;], diffusion=[0.5;;], lambda=[1.0;;],
    jy=[1.0;;], manifestmeans=[0.0;;], manifestvar=[0.05;;], t0var=[0.2;;],
    t0means=[2.0;;], pars=[0.6;;],
    free=Dict((:PARS, 1, 1) => (1, "param[1]")),
    predict=Dict((:DIFFUSION, 1, 1) => "0.3 * exp(PARS[1,1] * state[1])")))

# The same noise reading a second state whose mean never moves (its row of the
# drift and its intercept zero), as a random effect the augmented route
# carries as a state: the noise is the same along the interval.
_MESH_NOISE_CARRIER = ekf_from_data_frame(_mesh_test_dataframe(
    drift=[-0.4 0.0; 0.0 0.0], jax=[-0.4 0.0; 0.0 0.0], cint=[0.0; 0.0;;],
    diffusion=[0.5 0.0; 0.0 0.0], lambda=[1.0 0.0], jy=[1.0 0.0],
    manifestmeans=[0.0;;], manifestvar=[0.05;;], t0var=[0.2 0.0; 0.0 0.5],
    t0means=[2.0; 0.3;;], pars=[0.6;;],
    free=Dict((:PARS, 1, 1) => (1, "param[1]")),
    predict=Dict((:DIFFUSION, 1, 1) => "0.3 * exp(PARS[1,1] * state[2])")))

_mesh_times(nsub, nrow, dt) = ([1 + (s - 1) * nrow for s in 1:nsub],
    repeat(collect(0.0:dt:(dt * (nrow - 1))), nsub))

@testset "substep rule and mesh agree where they should" begin
    @test ContinuousTimeSEM._ctsem_substeps(1.0, Inf, 3) == 1
    @test ContinuousTimeSEM._ctsem_substeps(1.0, 0.3, 3) == 4
    @test ContinuousTimeSEM._ctsem_substeps(1.0, [1, 7, 2], 2) == 7
    starts, times = _mesh_times(3, 5, 1.0)
    data = 0.3 .* randn(MersenneTwister(1), 2, length(times))
    by_rule = ContinuousTimeSEM.ctsem_objective(_MESH_LINEAR, starts, times, data,
        zeros(0, length(times)), zeros(3, 0), 0.5)
    mesh = fill(2, length(times))
    by_mesh = ContinuousTimeSEM.ctsem_objective(_MESH_LINEAR, starts, times, data,
        zeros(0, length(times)), zeros(3, 0), mesh)
    @test by_rule([0.2]) ≈ by_mesh([0.2]) atol=1e-12
    # A linear model is exact at any step, so the mesh can move the answer only
    # through the Stan-matching 1e-10 ridge the filter adds to the covariance
    # before *each* propagation: two substeps ridge twice. Measured at 1.4e-7 on
    # this model; the same holds for `maxtimestep`, and is not new here.
    one_step = ContinuousTimeSEM.ctsem_objective(_MESH_LINEAR, starts, times, data)
    @test one_step([0.2]) ≈ by_mesh([0.2]) atol=1e-5
    # Length and positivity are checked.
    @test_throws DimensionMismatch ContinuousTimeSEM.ctsem_objective(_MESH_LINEAR, starts,
        times, data, zeros(0, length(times)), zeros(3, 0), fill(2, length(times) - 1))
    bad = fill(2, length(times)); bad[3] = 0
    @test_throws ArgumentError ContinuousTimeSEM.ctsem_objective(_MESH_LINEAR, starts,
        times, data, zeros(0, length(times)), zeros(3, 0), bad)
end

@testset "a linear model gets the floor without a filter pass" begin
    starts, times = _mesh_times(4, 6, 0.7)
    data = 0.3 .* randn(MersenneTwister(2), 2, length(times))
    obj = ContinuousTimeSEM.ctsem_objective(_MESH_LINEAR, starts, times, data)
    out = ContinuousTimeSEM.ctsem_auto_substeps(obj, [0.2]; tol=1e-6)
    @test out.finite && out.passes == 0
    @test out.refined == 0 && out.total == out.intervals == 4 * 5
    @test all(==(1), out.mesh)
    # With a maxtimestep floor the mesh is the rule's counts.
    out2 = ContinuousTimeSEM.ctsem_auto_substeps(obj, [0.2]; tol=1e-6, floor_rule=0.3)
    @test all(==(3), out2.mesh[2:6]) && out2.refined == 0
end

@testset "a nonlinear model is refined where the state is large, and converges" begin
    starts, times = _mesh_times(20, 8, 1.0)
    rng = MersenneTwister(3)
    # States start near 2 (T0MEANS) and decay; data that keep some subjects high
    # and let others fall so the indicator varies across rows.
    data = reshape(vcat([2.0 .* exp.(-0.3 .* (0:7)) .+ 0.2 .* randn(rng, 8) .+ (s % 3 == 0 ? 1.5 : 0.0)
                          for s in 1:20]...), 1, :)
    obj = ContinuousTimeSEM.ctsem_objective(_MESH_NONLINEAR, starts, times, data)
    θ = [0.6]
    loose = ContinuousTimeSEM.ctsem_auto_substeps(obj, θ; tol=0.5)
    tight = ContinuousTimeSEM.ctsem_auto_substeps(obj, θ; tol=0.01)
    @test loose.finite && tight.finite
    @test tight.refined > 0
    @test tight.total > loose.total
    @test tight.max_substeps <= 64
    # Each tightening of the tolerance brings the likelihood closer to a fine
    # mesh: the mechanism, not a calibration -- the tolerance's meaning in
    # likelihood units is what review/INTEGRATOR-substeps measures on simulated
    # data, and it depends on the model. Row by row: the rows' errors differ in
    # sign, and their sum over the panel moved by cancellation -- the loose
    # mesh's total was further off than one step's with the prediction
    # moment-matched, though every row's own error shrank.
    rows(mesh) = ContinuousTimeSEM._ctsem_row_loglikelihood(
        ContinuousTimeSEM.ctsem_objective(_MESH_NONLINEAR, starts, times, data,
            zeros(0, length(times)), zeros(20, 0), mesh), θ)
    ll_fine = rows(fill(64, length(times)))
    err(mesh) = sum(abs, rows(mesh) .- ll_fine)
    err_one = err(fill(1, length(times)))
    err_loose = err(loose.mesh)
    err_tight = err(tight.mesh)
    @test err_tight < err_loose < err_one
    @test err_tight < 0.25 * err_one
    # A mesh at the tolerance re-measures as within tolerance (fixed point).
    again = ContinuousTimeSEM.ctsem_auto_substeps(
        ContinuousTimeSEM.ctsem_objective(_MESH_NONLINEAR, starts, times, data,
            zeros(0, length(times)), zeros(20, 0), tight.mesh), θ; tol=0.01)
    @test again.passes >= 1
end

@testset "the midpoint step is second order in the substeps, the single step first" begin
    # Equal substeps on every interval against a fine mesh: halving the substep
    # quarters the midpoint step's error and halves the single step's
    # (`_ekf_midpoint_substep!`; `ctsem_set_midpoint!(false)` the single step).
    starts, times = _mesh_times(10, 6, 1.0)
    rng = MersenneTwister(4)
    data = reshape(vcat([2.0 .* exp.(-0.3 .* (0:5)) .+ 0.2 .* randn(rng, 6) .+
        (s % 3 == 0 ? 1.5 : 0.0) for s in 1:10]...), 1, :)
    θ = [0.6]
    ll(n) = ContinuousTimeSEM.ctsem_objective(_MESH_NONLINEAR, starts, times, data,
        zeros(0, length(times)), zeros(10, 0), fill(n, length(times)))(θ)
    ws = ContinuousTimeSEM._init_continuous_ekf_workspace(Float64, _MESH_NONLINEAR)
    @test ws.midpoint && !ws.moment
    ratio() = (r = ll(512); (ll(8) - r) / (ll(16) - r))
    @test 3.3 < ratio() < 4.7
    single = try
        ContinuousTimeSEM.ctsem_set_midpoint!(false)
        ratio()
    finally
        ContinuousTimeSEM.ctsem_set_midpoint!(true)
    end
    @test 1.7 < single < 2.3
    # The mesh's indicator follows the step: a tolerance the single step's
    # mesh meets at some count is met by the midpoint's at no more.
    obj = ContinuousTimeSEM.ctsem_objective(_MESH_NONLINEAR, starts, times, data)
    mid = ContinuousTimeSEM.ctsem_auto_substeps(obj, θ; tol=0.001)
    one = try
        ContinuousTimeSEM.ctsem_set_midpoint!(false)
        ContinuousTimeSEM.ctsem_auto_substeps(obj, θ; tol=0.001)
    finally
        ContinuousTimeSEM.ctsem_set_midpoint!(true)
    end
    @test mid.finite && one.finite
    @test mid.total < one.total
end

@testset "noise that reads a moving state takes the midpoint step and a mesh" begin
    ws = ContinuousTimeSEM._init_continuous_ekf_workspace(Float64, _MESH_NOISE)
    @test ws.midpoint && !ws.moment && !ws.diffusion_static
    carrier = ContinuousTimeSEM._init_continuous_ekf_workspace(Float64,
        _MESH_NOISE_CARRIER)
    @test !carrier.midpoint
    starts, times = _mesh_times(10, 6, 2.0)
    rng = MersenneTwister(5)
    data = reshape(vcat([2.0 .* exp.(-0.4 .* (0:5)) .+ 0.3 .* randn(rng, 6)
        for s in 1:10]...), 1, :)
    θ = [0.6]
    ll(n) = ContinuousTimeSEM.ctsem_objective(_MESH_NOISE, starts, times, data,
        zeros(0, length(times)), zeros(10, 0), fill(n, length(times)))(θ)
    # Second order in the substeps with the noise at the midpoint, first with
    # it at the start (`ctsem_set_midpoint!(false)`).
    ratio() = (r = ll(512); (ll(8) - r) / (ll(16) - r))
    @test 3.3 < ratio() < 4.7
    single = try
        ContinuousTimeSEM.ctsem_set_midpoint!(false)
        ratio()
    finally
        ContinuousTimeSEM.ctsem_set_midpoint!(true)
    end
    @test 1.7 < single < 2.3
    # The indicator sees the noise: a tighter tolerance refines more, and
    # brings every row's likelihood closer to a fine mesh's.
    obj = ContinuousTimeSEM.ctsem_objective(_MESH_NOISE, starts, times, data)
    loose = ContinuousTimeSEM.ctsem_auto_substeps(obj, θ; tol=0.05)
    tight = ContinuousTimeSEM.ctsem_auto_substeps(obj, θ; tol=0.002)
    @test loose.finite && tight.finite
    @test tight.refined > 0 && tight.total > loose.total
    rows(mesh) = ContinuousTimeSEM._ctsem_row_loglikelihood(
        ContinuousTimeSEM.ctsem_objective(_MESH_NOISE, starts, times, data,
            zeros(0, length(times)), zeros(10, 0), mesh), θ)
    fine = rows(fill(64, length(times)))
    err(mesh) = sum(abs, rows(mesh) .- fine)
    @test err(tight.mesh) < err(loose.mesh) < err(fill(1, length(times)))
    # The single step's indicator follows its own, first order, error.
    one = try
        ContinuousTimeSEM.ctsem_set_midpoint!(false)
        ContinuousTimeSEM.ctsem_auto_substeps(obj, θ; tol=0.002)
    finally
        ContinuousTimeSEM.ctsem_set_midpoint!(true)
    end
    @test one.finite && one.total > tight.total
    # The adjoint honours the midpoint step's noise and a mesh.
    meshed = ContinuousTimeSEM.ctsem_objective(_MESH_NOISE, starts, times, data,
        zeros(0, length(times)), zeros(10, 0), tight.mesh)
    result = ContinuousTimeSEM.ctsem_validate_forward_gradient(meshed, θ)
    @test result.relative_error < 1e-4
    @test result.adjoint_relative_error < 1e-9
    # Noise that reads a state whose mean does not move changes nothing along
    # the interval: the floor, as for a linear model.
    cobj = ContinuousTimeSEM.ctsem_objective(_MESH_NOISE_CARRIER, starts, times, data)
    flat = ContinuousTimeSEM.ctsem_auto_substeps(cobj, θ; tol=1e-6)
    @test flat.finite && flat.refined == 0
end

@testset "adjoint and state-explicit dimension honour a mesh" begin
    starts, times = _mesh_times(3, 5, 1.0)
    rng = MersenneTwister(4)
    data = reshape(2.0 .* exp.(-0.3 .* repeat(0:4, 3)) .+ 0.2 .* randn(rng, 15), 1, :)
    mesh = ones(Int, length(times))
    mesh[[2, 4, 7, 9, 13]] .= 3
    obj = ContinuousTimeSEM.ctsem_objective(_MESH_NONLINEAR, starts, times, data,
        zeros(0, length(times)), zeros(3, 0), mesh)
    θ = [0.6]
    result = ContinuousTimeSEM.ctsem_validate_forward_gradient(obj, θ)
    @test result.relative_error < 1e-4
    @test result.adjoint_relative_error < 1e-9
    # One innovation per substep: 1 (initial) + sum of counts over intervals per subject.
    expected = 3 * 1 + sum(mesh[t] for t in eachindex(mesh) if (t - 1) % 5 != 0)
    @test ContinuousTimeSEM.ctsem_state_dimension(obj) == expected
end

# The Laplace route filters each subject at the population vector shifted by its
# random effects, and every evaluation of the Laplace term does so at the modes,
# so that is where its mesh is measured. Shared with `test_laplace.jl`; see
# `laplace_fixtures.jl`.
isdefined(@__MODULE__, :_LAPLACE_LINEAR_OBJECTIVE) ||
    include(joinpath(@__DIR__, "laplace_fixtures.jl"))

@testset "a Laplace objective is measured with each subject at its modes" begin
    laplace, θ = _fresh_nonlinear()
    obj = laplace.objective
    nsub = length(obj.subject_objectives)
    # The fixture is only mildly nonlinear; a tight tolerance makes it refine,
    # so what is compared below is not the floor on both sides.
    tol = 1e-4
    out = ContinuousTimeSEM.ctsem_auto_substeps(laplace, θ; tol=tol)
    @test out.finite
    @test length(out.mesh) == sum(length(s.timesteps) for s in obj.full_subjects)
    @test out.refined > 0
    # The plain objective with each subject at its own vector, built from the
    # modes `ctsem_laplace_modes` reports on the raw scale rather than from the
    # shift the method applies itself.
    modes = ContinuousTimeSEM.ctsem_laplace_modes(laplace, θ)
    persubject = repeat(transpose(θ), nsub)
    for i in 1:nsub, (j, p) in enumerate(modes.parameter)
        persubject[i, p] += modes.raw[modes.group[i], j]
    end
    @test out.mesh == ContinuousTimeSEM.ctsem_auto_substeps(obj, persubject; tol=tol).mesh
    # A matrix whose rows are all the same vector is the vector form, and a
    # matrix needs a row for every subject.
    @test ContinuousTimeSEM.ctsem_auto_substeps(obj, repeat(transpose(θ), nsub); tol=tol).mesh ==
        ContinuousTimeSEM.ctsem_auto_substeps(obj, θ; tol=tol).mesh
    @test_throws DimensionMismatch ContinuousTimeSEM.ctsem_auto_substeps(obj,
        persubject[1:(nsub - 1), :]; tol=tol)
end

@testset "a Laplace mesh or plan solves modes only where it is measured" begin
    C = ContinuousTimeSEM
    # A linear measurement has no plan, and a linear model's mesh is the floor
    # wherever a subject is filtered, so neither solves a mode. Each used to
    # search every unit's mode first, one unit after another, at every fit's
    # start.
    laplace, θ = _fresh_linear()
    before = deepcopy(laplace.modes)
    @test C.ctsem_relin_plan(laplace, θ) === nothing
    @test C.ctsem_relin_plan(laplace, θ; cores=2) === nothing
    out = C.ctsem_auto_substeps(laplace, θ; tol=1e-4)
    @test out.finite && out.refined == 0
    @test isequal(laplace.modes, before)
    # Where the mesh is measured the modes are solved on the pool, under the
    # caller's ceiling, which is put back.
    nl, θn = _fresh_nonlinear()
    ceiling = C.ctsem_max_chunks().max_chunks
    @test C.ctsem_auto_substeps(nl, θn; tol=1e-4, cores=2).mesh ==
        C.ctsem_auto_substeps(_fresh_nonlinear()[1], θn; tol=1e-4).mesh
    @test C.ctsem_max_chunks().max_chunks == ceiling
    @test !isequal(nl.modes, deepcopy(_fresh_nonlinear()[1].modes))
end
