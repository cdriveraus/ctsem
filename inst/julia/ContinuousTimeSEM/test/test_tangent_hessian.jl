using DataFrames, ForwardDiff, LinearAlgebra, Random

# The hand-coded second order (`tangent_hessian.jl`) against the Hessian's dual
# route (`dual_oracles.jl`), its oracle: the two compute the same derivative of
# the same filter, so
# they agree to rounding. One model exercises what the hand route covers --
# every drift cell, a cross-loading, correlated diffusion and measurement
# errors, missing values and a row with none observed, substeps, unequal and
# zero subject weights, a prior, two chunks of columns, TI predictors whose
# effects give each subject its own parameter layer, a TD predictor, stationary
# initial moments, the same cells in discrete time, cells the filter
# evaluates by row, reading the state, and categorical indicators of every
# kind (`tangent_categorical.jl`).

isdefined(@__MODULE__, :_adjoint_test_dataframe) ||
    include(joinpath(@__DIR__, "adjoint_fixtures.jl"))
isdefined(@__MODULE__, :_oracle_hessian) ||
    include(joinpath(@__DIR__, "dual_oracles.jl"))

function _tangent_test_model(; driftscale=1.0, max_timestep=Inf, perrow=false, ti=false,
    td=false, stationary=false, continuous=true, rows=false, relin=false, plan=-1,
    moment=false, cat=false, timiss=false, elements=false, count=false, censor=false,
    response=false, asym=false, floor=false, noise=false, horizon=Inf)
    drift = [-0.6 0.2; 0.1 -0.5]
    # `floor`: the first and third manifests load on nothing, so with `cat`
    # their predictors have no variance -- the first a count or censored item
    # with `count` or `censor`, the third binary, with asymptotes under `asym`
    # -- and the filter adds their likelihoods at their means and moves
    # nothing.
    lambda = [(floor ? 0.0 : 1.0) 0.0; 0.7 0.0; 0.0 (floor ? 0.0 : 1.0)]
    # `driftscale` shrinks every drift cell: near zero, the filter integrates
    # the intervals as series.
    d(e) = driftscale == 1 ? e : "$(driftscale) * ($(e))"
    free = Dict(
        (:DRIFT, 1, 1) => (1, d("-log1p_exp(param[1])")),
        (:JAx, 1, 1) => (1, d("-log1p_exp(param[1])")),
        (:DRIFT, 2, 1) => (2, d("param[2]")), (:JAx, 2, 1) => (2, d("param[2]")),
        (:DRIFT, 1, 2) => (3, d("param[3]")), (:JAx, 1, 2) => (3, d("param[3]")),
        (:DRIFT, 2, 2) => (4, d("-log1p_exp(param[4])")),
        (:JAx, 2, 2) => (4, d("-log1p_exp(param[4])")),
        (:DIFFUSION, 1, 1) => (5, "log1p_exp(param[5])"),
        (:DIFFUSION, 2, 1) => (6, "param[6]"),
        (:DIFFUSION, 2, 2) => (7, "log1p_exp(param[7])"),
        (:CINT, 1, 1) => (8, "param[8]"), (:CINT, 2, 1) => (9, "param[9]"),
        (:LAMBDA, 2, 1) => (10, "param[10]"), (:Jy, 2, 1) => (10, "param[10]"),
        (:MANIFESTMEANS, 1, 1) => (11, "param[11]"),
        (:MANIFESTMEANS, 2, 1) => (12, "param[12]"),
        (:MANIFESTMEANS, 3, 1) => (13, "param[13]"),
        (:MANIFESTVAR, 1, 1) => (14, "log1p_exp(param[14])"),
        (:MANIFESTVAR, 2, 2) => (15, "log1p_exp(param[15])"),
        (:MANIFESTVAR, 3, 3) => (16, "log1p_exp(param[16])"),
        (:MANIFESTVAR, 3, 1) => (17, "param[17]"),
        (:T0MEANS, 1, 1) => (18, "param[18]"), (:T0MEANS, 2, 1) => (19, "param[19]"),
        (:T0VAR, 1, 1) => (20, "log1p_exp(param[20])"),
        (:T0VAR, 2, 1) => (21, "param[21]"),
        (:T0VAR, 2, 2) => (22, "log1p_exp(param[22])"),
    )
    # `perrow`: JAx[1,1] read from DRIFT at every row, as a state-dependent
    # drift's Jacobian is, which the hand route refuses.
    perrow && delete!(free, (:JAx, 1, 1))
    # `rows`: cells the filter evaluates by row, reading the state -- a bilinear
    # drift, its Jacobian, a diffusion and a manifest mean -- through free PARS
    # cells (parameters 25 and 26), beside the TD predictor.
    predict = perrow ? Dict((:JAx, 1, 1) => "DRIFT[1,1]") : Dict{Tuple{Symbol,Int,Int},String}()
    update = Dict{Tuple{Symbol,Int,Int},String}()
    # `noise`: of those, the diffusion alone, reading both states, beside drift
    # and measurement cells that read none: linear dynamics whose noise moves
    # with the state, which take the midpoint step too.
    if rows || noise
        td = true
        for key in (noise ? ((:DIFFUSION, 2, 2),) : ((:JAx, 1, 1), (:DRIFT, 1, 2),
            (:JAx, 1, 2), (:DIFFUSION, 2, 2), (:MANIFESTMEANS, 3, 1)))
            delete!(free, key)
        end
        free[(:PARS, 1, 1)] = (25, "param[25]")
        free[(:PARS, 2, 1)] = (26, "param[26]")
        if noise
            predict[(:DIFFUSION, 2, 2)] =
                "log1p_exp(PARS[2,1] + PARS[1,1] * state[2]) * (1 + 0.1 * state[1]^2)"
        else
            predict[(:DRIFT, 1, 2)] = "PARS[1,1] * state[1]"
            predict[(:JAx, 1, 1)] = "DRIFT[1,1] + PARS[1,1] * state[2]"
            predict[(:JAx, 1, 2)] = "PARS[1,1] * state[1]"
            predict[(:DIFFUSION, 2, 2)] = "log1p_exp(PARS[2,1]) * (1 + 0.1 * state[1]^2)"
            update[(:MANIFESTMEANS, 3, 1)] = "PARS[2,1] + 0.2 * state[1]^2"
        end
    end
    # `relin`: a loading and its Jacobian reading the state, so the filter
    # iterates each row's update to its mode; `plan`, a frozen count of steps
    # a row (-1 to the mode).
    # `moment`: the first drift cell cubic in its state, its Jacobian bending, so
    # the filter moment-matches each prediction.
    if moment
        delete!(free, (:DRIFT, 1, 1))
        predict[(:DRIFT, 1, 1)] = "-log1p_exp(PARS[2,1]) * (1 + 0.2 * state[1]^2)"
        predict[(:JAx, 1, 1)] =
            "-log1p_exp(PARS[2,1]) * (1 + 0.6 * state[1]^2) + PARS[1,1] * state[2]"
    end
    if relin
        delete!(free, (:LAMBDA, 2, 1))
        delete!(free, (:Jy, 2, 1))
        update[(:LAMBDA, 2, 1)] = "PARS[1,1] + 0.3 * state[1]"
        update[(:Jy, 2, 1)] = "PARS[1,1] + 0.6 * state[1]"
    end
    # `cat`: the second manifest ordinal in three categories, its thresholds
    # parameters 27 and 28, and the third binary. With it, `count` makes the
    # first a count, its dispersion MANIFESTVAR's first sd; `censor` makes it
    # censored at -0.3 and 0.4, its sd the same cell, and `response` gives it
    # a response scale, a half-width and power (parameters 29 and 30); `asym`
    # gives the binary asymptotes (the next two).
    extra = Pair{Symbol,Matrix{Float64}}[]
    npar_cat = 28
    if cat
        free[(:THRESHOLDS, 2, 1)] = (27, "param[27]")
        free[(:THRESHOLDS, 2, 2)] = (28, "log1p_exp(param[28])")
        push!(extra, :THRESHOLDS => zeros(3, 2))
        if response
            free[(:RESPONSE, 1, 1)] = (29, "0.05 + 0.1 * inv_logit(param[29])")
            free[(:RESPONSE, 1, 2)] = (30, "log1p_exp(param[30])")
            push!(extra, :RESPONSE => [0.0 1.0; 0.0 1.0; 0.0 1.0])
            npar_cat = 30
        end
        if asym
            free[(:ASYMPTOTES, 1, 1)] = (npar_cat + 1, "0.2 * inv_logit(param[$(npar_cat + 1)])")
            free[(:ASYMPTOTES, 1, 2)] = (npar_cat + 2,
                "0.8 + 0.2 * inv_logit(param[$(npar_cat + 2)])")
            push!(extra, :ASYMPTOTES => [0.0 1.0])
            npar_cat += 2
        end
    end
    # `td`: a TD predictor whose effects on both states are parameters 23 and 24.
    if td
        free[(:TDPREDEFFECT, 1, 1)] = (23, "param[23]")
        free[(:TDPREDEFFECT, 2, 1)] = (24, "param[24]")
    end
    df = _adjoint_test_dataframe(drift=drift, jax=drift, cint=[0.1; -0.1;;],
        diffusion=[0.5 0.0; 0.1 0.4], lambda=lambda, jy=lambda,
        manifestmeans=zeros(3, 1), manifestvar=Matrix(0.3I, 3, 3),
        t0var=[1.0 0.0; 0.2 1.0], t0means=zeros(2, 1), free=free,
        tdpredeffect=td ? zeros(2, 1) : nothing, jtd=td ? [1.0 0.0; 0.0 1.0] : nothing,
        pars=(rows || noise) ? zeros(2, 1) : zeros(1, 1), predict=predict, update=update,
        extra=extra)
    # `ti`: two TI predictors, with effects on a drift cell, a diffusion sd and
    # correlation, an intercept, a loading, a mean, a measurement sd, an
    # initial mean and an initial sd -- each subject a layer of its own.
    tieffects = DataFrame(parameter=[1, 5, 6, 8, 10, 12, 14, 18, 20],
        predictor=[1, 2, 1, 2, 1, 2, 1, 2, 1], coefficient=collect(23:31))
    # `stationary`: the first row's prior the stationary moments; `continuous`
    # false, the same cells as a discrete-time model.
    first_kind = count ? 3 : censor ? 4 : 0
    sp = ekf_from_data_frame(df, ti ? tieffects : DataFrame(parameter=Int[],
        predictor=Int[], coefficient=Int[]); continuous_time=continuous,
        stationary=stationary, manifesttype=cat ? [first_kind, 2, 1] : Int[],
        ncategories=cat ? [0, 3, 2] : Int[], asymptoterow=asym ? [0, 0, 1] : Int[],
        censormin=censor ? [-0.3, -Inf, -Inf] : Float64[],
        censormax=censor ? [0.4, Inf, Inf] : Float64[],
        # `elements`: the first latent's initial mean and variance stationary,
        # over the closure the second drives into it.
        stationary_mean=elements ? [1, 0] : Int[], stationary_block=elements ? [1, 0] : Int[],
        stationary_closure=elements ? [1, 1] : Int[])
    # `horizon`: the model's horizon (`CTSEMStationaryElements`). The drift's
    # time scale is about 1.7 (`_ctsem_stationary_timescale!`), so at 2.5 the
    # start's moments are integrated, by the series kernels, to about 3.2, on
    # the stretch where the start's horizon falls with the time scale
    # (`_ctsem_horizon_of_timescale`).
    sp.stationary_elements.horizon = horizon
    npar = ti ? (timiss ? 33 : 31) : cat ? npar_cat : (rows || noise) ? 26 : td ? 24 : 22
    starts = Int[]
    times = Float64[]
    columns = Vector{Float64}[]
    tdcolumns = Vector{Float64}[]
    for s in 1:6
        push!(starts, length(times) + 1)
        t = 0.0
        for r in 1:(5 + s % 4)
            push!(times, t)
            y = [0.5 * sin(1.3s + r), 0.4 * cos(0.7s - 2r), 0.3 * sin(s * r)]
            if cat
                y[2] = 1.0 + (y[2] > -0.15) + (y[2] > 0.2)
                y[3] = y[3] > 0 ? 1.0 : 0.0
                count && (y[1] = round(2 + 4 * y[1]))
                censor && (y[1] = clamp(y[1], -0.3, 0.4))
            end
            (s + r) % 5 == 0 && (y[2] = NaN)
            (s + 2r) % 7 == 0 && (y[1] = NaN)
            s == 3 && r == 2 && (y .= NaN)
            push!(columns, y)
            push!(tdcolumns, [r % 3 == 1 ? 1.0 : 0.4 * sin(s + r)])
            t += 0.3 + 0.9 * abs(sin(2.1s + 1.7r))
        end
    end
    tipreds = ti ? [0.3 -1.1; -0.8 0.4; 1.2 0.9; 0.0 -0.5; 0.5 1.4; -1.3 -0.2] :
        zeros(6, 0)
    # `timiss`: the first predictor missing for subjects 2 and 5, its values
    # sampled as parameters 32 and 33 (`TIMissingRecipe`).
    timiss && (tipreds[2, 1] = 99999.0; tipreds[5, 1] = 99999.0)
    missing_kw = timiss ? (ti_missing_subject=[2, 5], ti_missing_predictor=[1, 1],
        ti_missing_parameter=[32, 33], ti_missing_mu=[0.1, 0.1],
        ti_missing_sigma=[0.8, 0.8]) : (;)
    objective = ctsem_objective(sp, starts, times, reduce(hcat, columns),
        td ? reduce(hcat, tdcolumns) : zeros(0, length(times)), tipreds, max_timestep;
        prior_index=collect(1:npar), prior_scale=fill(2.0, npar),
        subject_weights=[1.0, 2.0, 0.5, 1.0, 0.0, 1.5], missing_kw...)
    # Each subject once: where rows were left out of the likelihood, the full
    # copies are other objects.
    plan >= 0 && foreach(so -> append!(so.relin, fill(plan, length(so.timesteps))),
        unique(vcat(objective.subject_objectives, objective.full_subjects)))
    values = [0.3, 0.15, -0.1, 0.2, -0.4, 0.2, -0.3, 0.1, -0.2, 0.6, 0.05, -0.1,
        0.15, -1.0, -0.8, -1.2, 0.1, 0.2, -0.1, 0.0, 0.3, -0.5]
    ti && append!(values, [0.1, -0.15, 0.2, 0.05, -0.1, 0.12, 0.08, -0.2, 0.15])
    timiss && append!(values, [0.4, -0.6])
    td && append!(values, [0.7, -0.4])
    (rows || noise) && append!(values, [0.3, -0.2])
    if cat
        append!(values, zeros(npar_cat - length(values)))
        values[27:28] = [-0.3, 0.2]
        npar_cat > 28 && (values[29:npar_cat] = 0.3 .* sin.(29:npar_cat))
    end
    return objective, values
end

# The dual route's Hessian (`dual_oracles.jl`).
_tangent_dual_hessian(objective, values) = _oracle_hessian(objective, values)

@testset "the hand-coded Hessian is the dual's" begin
    for opts in ((;), (max_timestep=0.4,), (ti=true,), (max_timestep=0.4, td=true),
        (stationary=true,), (continuous=false, td=true), (rows=true,),
        (rows=true, max_timestep=0.4), (rows=true, continuous=false), (perrow=true,),
        (rows=true, relin=true), (rows=true, relin=true, plan=2),
        (rows=true, moment=true), (rows=true, moment=true, relin=true, max_timestep=0.4),
        (rows=true, moment=true, continuous=false), (cat=true,), (cat=true, td=true),
        (cat=true, rows=true, relin=true), (cat=true, continuous=false, max_timestep=0.4),
        (cat=true, count=true), (cat=true, censor=true), (cat=true, count=true, asym=true),
        (cat=true, censor=true, response=true, asym=true), (cat=true, stationary=true),
        (cat=true, censor=true, response=true, rows=true), (cat=true, floor=true),
        (cat=true, floor=true, count=true, asym=true),
        (cat=true, floor=true, censor=true, response=true),
        (stationary=true, perrow=true), (elements=true,), (elements=true, perrow=true),
        (elements=true, max_timestep=0.4), (stationary=true, horizon=2.5),
        (elements=true, horizon=2.5),
        # Stationary moments on each subject's own layer, weighted in its walk,
        # beside the shared layer's once a block above.
        (ti=true, stationary=true), (ti=true, elements=true),
        (ti=true, timiss=true), (noise=true,), (noise=true, max_timestep=0.4))
        objective, values = _tangent_test_model(; opts...)
        n = length(values)
        @test ContinuousTimeSEM._tan_refusal(objective) === nothing
        H = zeros(n, n)
        # Taken by the hand route, not refused at the point.
        @test ContinuousTimeSEM._tan_hessian_columns!(H, objective, values, collect(1:n),
            nothing)
        reference = _tangent_dual_hessian(objective, values)
        @test all(isfinite, reference)
        @test (H .+ H') ./ 2 ≈ reference rtol = 1e-11
        # Unsymmetrised it is already symmetric to rounding: one exact Hessian.
        @test maximum(abs.(H .- H')) <= 1e-10 * maximum(abs.(reference))
        @test ctsem_hessian(objective, values) == (H .+ H') ./ 2
        cols = [3, 7, 13, 20]
        @test ctsem_hessian_columns(objective, values, cols) ≈ reference[:, cols] rtol = 1e-11
    end
end

# A start integrated to a horizon exists where the stationary one does not:
# with cross effects of 1 the drift has an eigenvalue near +0.17, and the
# horizon is the model's. The adjoint against forward mode there, and the
# hand-coded Hessian against the dual's.
@testset "a stationary start to a horizon past the edge" begin
    for opts in ((stationary=true,), (elements=true,))
        objective, values = _tangent_test_model(; opts..., horizon=20.0)
        values = copy(values)
        values[2] = 1.0
        values[3] = 1.0
        n = length(values)
        @test isfinite(objective(values))
        adjoint = ContinuousTimeSEM.ctsem_adjoint_gradient(objective, values)
        forward = ForwardDiff.gradient(objective, values)
        @test adjoint.value ≈ objective(values) rtol = 1e-12
        @test adjoint.gradient ≈ forward rtol = 1e-10
        H = zeros(n, n)
        @test ContinuousTimeSEM._tan_hessian_columns!(H, objective, values, collect(1:n),
            nothing)
        @test (H .+ H') ./ 2 ≈ _tangent_dual_hessian(objective, values) rtol = 1e-10
        objective.params.stationary_elements.horizon = Inf
        @test !isfinite(objective(values))
    end
end

# Where a Jacobian reads the state every substep is the midpoint step
# (`_ekf_midpoint_substep!`), so the models above with cells by row take it; the
# single step it replaced, `ctsem_set_midpoint!(false)`, is still the filter's
# oracle and the sweep follows it too.
@testset "the hand-coded Hessian follows the single step too" begin
    ContinuousTimeSEM.ctsem_set_midpoint!(false)
    try
        for opts in ((rows=true,), (rows=true, moment=true, max_timestep=0.4),
            (noise=true, max_timestep=0.4))
            objective, values = _tangent_test_model(; opts...)
            n = length(values)
            H = zeros(n, n)
            @test ContinuousTimeSEM._tan_hessian_columns!(H, objective, values,
                collect(1:n), nothing)
            reference = _tangent_dual_hessian(objective, values)
            @test (H .+ H') ./ 2 ≈ reference rtol = 1e-11
        end
    finally
        ContinuousTimeSEM.ctsem_set_midpoint!(true)
    end
end

# The floor's likelihood and partials (`_category_floor_partials!`) serve the
# adjoint and the hand-coded sweeps alike, so their agreement says nothing about
# the partials themselves: the gradient against central differences of the
# value, which `_category_loglikelihood` gives directly.
@testset "the variance floor's gradient is its likelihood's" begin
    for opts in ((cat=true, floor=true), (cat=true, floor=true, count=true, asym=true),
        (cat=true, floor=true, censor=true, response=true))
        objective, values = _tangent_test_model(; opts...)
        g = ContinuousTimeSEM.ctsem_adjoint_gradient(objective, values).gradient
        h = 1e-6
        fd = map(eachindex(values)) do j
            e = zeros(length(values))
            e[j] = h
            (ContinuousTimeSEM.ctsem_adjoint_gradient(objective, values .+ e).value -
             ContinuousTimeSEM.ctsem_adjoint_gradient(objective, values .- e).value) / (2h)
        end
        @test all(isfinite, g)
        @test maximum(abs, g .- fd) <= 1e-6 * max(1.0, maximum(abs, fd))
    end
end

# Each row's categorical items conditioned on together
# (`CTSEMMeasurementRule.joint`, categorical_joint_row.jl): its adjoint
# against forward mode, and its hand-coded Hessian against the dual's. Its
# value against a dense integral of each kind of row is checked by
# CT-SEM/scripts/categorical-joint-row-update-all-kinds-2026-12/.
@testset "rows conditioned on together: the adjoint and the hand-coded Hessian" begin
    for (opts, hessian) in (((cat=true,), true), ((cat=true, count=true, asym=true), false),
        ((cat=true, censor=true, response=true, rows=true), true))
        oneby, values = _tangent_test_model(; opts...)
        objective, _ = _tangent_test_model(; opts...)
        objective.params.measurement.joint = 3
        v = objective(values)
        @test isfinite(v)
        @test v != oneby(values)
        adj = ContinuousTimeSEM.ctsem_adjoint_gradient(objective, values)
        @test adj.value ≈ v rtol = 1e-12
        @test adj.gradient ≈ ForwardDiff.gradient(objective, values) rtol = 1e-8
        hessian || continue
        n = length(values)
        H = zeros(n, n)
        @test ContinuousTimeSEM._tan_hessian_columns!(H, objective, values, collect(1:n),
            nothing)
        @test (H .+ H') ./ 2 ≈ _tangent_dual_hessian(objective, values) rtol = 1e-10
    end
end

# The augmented route's shape: two latents and a third state carrying a
# random intercept on the first's drift, static, with no diffusion and its
# population variance a block of its own (`RAWPOPVAR`, `_place_population_block!`);
# the intercept's solve then runs over the two latents and the noise's over
# the diffusing ones (`affine_dim`, `diffusion_state_indices`).
function _tangent_aug_model(; continuous=true, max_timestep=Inf, driftscale=1.0,
    stationary=false)
    carry = continuous ? 0.0 : 1.0
    drift = [-0.6 0.2 1.0; 0.1 -0.5 0.0; 0.0 0.0 carry]
    lambda = [1.0 0.0 0.0; 0.7 0.0 0.0; 0.0 1.0 0.0]
    d(e) = driftscale == 1 ? e : "$(driftscale) * ($(e))"
    free = Dict(
        (:DRIFT, 1, 1) => (1, d("-log1p_exp(param[1])")),
        (:JAx, 1, 1) => (1, d("-log1p_exp(param[1])")),
        (:DRIFT, 2, 1) => (2, d("param[2]")), (:JAx, 2, 1) => (2, d("param[2]")),
        (:DRIFT, 2, 2) => (3, d("-log1p_exp(param[3])")),
        (:JAx, 2, 2) => (3, d("-log1p_exp(param[3])")),
        (:DIFFUSION, 1, 1) => (4, "log1p_exp(param[4])"),
        (:DIFFUSION, 2, 1) => (5, "param[5]"),
        (:DIFFUSION, 2, 2) => (6, "log1p_exp(param[6])"),
        (:CINT, 2, 1) => (7, "param[7]"),
        (:LAMBDA, 2, 1) => (8, "param[8]"), (:Jy, 2, 1) => (8, "param[8]"),
        (:MANIFESTMEANS, 1, 1) => (9, "param[9]"),
        (:MANIFESTMEANS, 3, 1) => (10, "param[10]"),
        (:MANIFESTVAR, 1, 1) => (11, "log1p_exp(param[11])"),
        (:MANIFESTVAR, 2, 2) => (12, "log1p_exp(param[12])"),
        (:MANIFESTVAR, 3, 3) => (13, "log1p_exp(param[13])"),
        (:T0MEANS, 1, 1) => (14, "param[14]"),
        (:T0VAR, 1, 1) => (15, "log1p_exp(param[15])"),
        (:T0VAR, 2, 2) => (16, "log1p_exp(param[16])"),
        (:RAWPOPVAR, 1, 1) => (17, "log1p_exp(param[17])"),
        (:T0MEANS, 3, 1) => (18, "param[18]"),
    )
    df = _adjoint_test_dataframe(drift=drift, jax=drift, cint=zeros(3, 1),
        diffusion=zeros(3, 3), lambda=lambda, jy=lambda, manifestmeans=zeros(3, 1),
        manifestvar=Matrix(0.3I, 3, 3), t0var=[1.0 0.0 0.0; 0.0 1.0 0.0; 0.0 0.0 0.0],
        t0means=zeros(3, 1), free=free, extra=[:RAWPOPVAR => zeros(1, 1)])
    sp = ekf_from_data_frame(df, DataFrame(parameter=Int[], predictor=Int[],
        coefficient=Int[]), [1, 2]; continuous_time=continuous, affine_dim=2,
        population_indices=[3], population_scale=[1.0], stationary=stationary)
    starts = Int[]
    times = Float64[]
    columns = Vector{Float64}[]
    for s in 1:6
        push!(starts, length(times) + 1)
        t = 0.0
        for r in 1:(5 + s % 4)
            push!(times, t)
            y = [0.5 * sin(1.3s + r) + 0.3 * sin(s), 0.4 * cos(0.7s - 2r), 0.3 * sin(s * r)]
            (s + r) % 5 == 0 && (y[2] = NaN)
            push!(columns, y)
            t += 0.3 + 0.9 * abs(sin(2.1s + 1.7r))
        end
    end
    objective = ctsem_objective(sp, starts, times, reduce(hcat, columns),
        zeros(0, length(times)), zeros(6, 0), max_timestep;
        prior_index=collect(1:18), prior_scale=fill(2.0, 18),
        subject_weights=[1.0, 2.0, 0.5, 1.0, 0.0, 1.5])
    values = [0.3, 0.15, 0.2, -0.4, 0.2, 0.1, -0.2, 0.6, 0.05, -0.1, -1.0, -0.8, -1.2,
        0.1, 0.0, -0.5, -0.3, 0.2]
    return objective, values
end

# An observation whose moments the rule cannot take -- its mode search used its
# budget, at a prediction 1e12 units wide -- makes the point invalid, as a
# covariance that does not factor does. Refused, it stopped the fit.
@testset "a categorical observation the rule cannot take is an invalid point" begin
    CT = ContinuousTimeSEM
    for W in (2, 6), y in (3.0, 5.0)
        o = CT.TanCatObs(1, Val(W))
        cs = CT.TanCatScratch(1, Val(W))
        o.kind, o.y, o.lo, o.nr = CT.CTSEM_OBS_COUNT, y, 1, 0
        ones_ = ntuple(_ -> 1.0, Val(W))
        o.a = CT.TanS{W}(1e12, ones_, 0.0)
        o.b = CT.TanS{W}(1e24, ones_, 0.0)
        @test CT._tan_cat_moments!(o, cs, cs.tau, 0, W) == CT._TAN_INVALID
        o.a = CT.TanS{W}(1.0, ones_, 0.0)
        o.b = CT.TanS{W}(0.5, ones_, 0.0)
        @test CT._tan_cat_moments!(o, cs, cs.tau, 0, W) == CT._TAN_OK
    end
end

@testset "the augmented route's static carriers and population block" begin
    # A stationary start beside the static carrier, on substeps short enough
    # that the intervals are taken as series, from their tables where the drift
    # holds over the rows (`TanModel.drows`). (A drift scaled to 0.02 here is
    # unstable, with no stationary moments.)
    for opts in ((;), (max_timestep=0.4,), (continuous=false,), (driftscale=0.02,),
        (stationary=true,), (stationary=true, max_timestep=0.005))
        objective, values = _tangent_aug_model(; opts...)
        n = length(values)
        @test ContinuousTimeSEM._tan_refusal(objective) === nothing
        H = zeros(n, n)
        @test ContinuousTimeSEM._tan_hessian_columns!(H, objective, values, collect(1:n),
            nothing)
        counts = ContinuousTimeSEM._CTSEM_OPCOUNT
        before = (counts.series_intercept[], counts.series_noise[])
        reference = _tangent_dual_hessian(objective, values)
        if get(opts, :max_timestep, Inf) < 0.1
            # The filter took both series somewhere.
            @test counts.series_intercept[] > before[1]
            @test counts.series_noise[] > before[2]
        end
        @test all(isfinite, reference)
        @test (H .+ H') ./ 2 ≈ reference rtol = 1e-10
    end
end

@testset "the row scores by the hand-coded forward are the filter's" begin
    # `ctsem_row_scores` along 15 directions, two chunks of lanes, against the
    # filter at the Hessian's dual, its oracle.
    for (make, opts) in ((_tangent_test_model, (;)), (_tangent_test_model, (ti=true,)),
        (_tangent_test_model, (stationary=true,)), (_tangent_test_model, (elements=true,)),
        (_tangent_test_model, (rows=true, relin=true, max_timestep=0.4)),
        (_tangent_test_model, (noise=true, max_timestep=0.4)),
        (_tangent_test_model, (cat=true, moment=true, rows=true)),
        (_tangent_test_model, (cat=true, count=true, asym=true)),
        (_tangent_test_model, (cat=true, censor=true, response=true)),
        (_tangent_aug_model, (;)))
        objective, values = make(; opts...)
        dirs = [sin(1.7i + 0.9j) for i in eachindex(values), j in 1:15]
        hand = ctsem_row_scores(objective, values, dirs)
        # Every row, as `ctsem_row_scores` reports them.
        full = ContinuousTimeSEM._ctsem_full_rows(objective)
        rows = [size(s.data, 2) for s in full.subject_objectives]
        H = fill(NaN, sum(rows), 15)
        ContinuousTimeSEM._tan_row_scores!(H, full, collect(values), dirs, rows)
        @test isequal(H, hand)
        dual = _oracle_row_scores(objective, values, dirs)
        @test all(isfinite, dual)
        @test hand ≈ dual rtol = 1e-10
    end
end

@testset "intervals taken as series" begin
    # A drift close to zero against the intervals: the filter integrates every
    # interval's intercept and noise as series. At 0.02, with substeps, some
    # intervals take them and some the closed forms. With stationary elements
    # the sweep is by row while the drift holds over the rows, so it keeps the
    # series tables (`TanModel.drows`).
    for opts in ((driftscale=1e-5,), (driftscale=0.02, max_timestep=0.4),
        (driftscale=1e-5, elements=true), (driftscale=0.02, max_timestep=0.4, elements=true))
        objective, values = _tangent_test_model(; opts...)
        n = length(values)
        counts = ContinuousTimeSEM._CTSEM_OPCOUNT
        before = (counts.series_intercept[], counts.series_noise[])
        reference = _tangent_dual_hessian(objective, values)
        # The filter took both series somewhere.
        @test counts.series_intercept[] > before[1]
        @test counts.series_noise[] > before[2]
        H = zeros(n, n)
        @test ContinuousTimeSEM._tan_hessian_columns!(H, objective, values, collect(1:n),
            nothing)
        @test (H .+ H') ./ 2 ≈ reference rtol = 1e-10
    end
end

@testset "the series by listed terms is the series by dense products" begin
    # A drift with most cells zero -- a level two processes revert to, an
    # average read off one of them, a rotation -- so the doublings, the power
    # tables and their pullbacks go by the terms their patterns leave
    # (`TanSeriesLists`), and the exponential comes off the intercept's chain
    # (`_tan_series_exp!`). `ctsem_set_series_lists!(false)` runs the same
    # sweep on the dense products: intervals with no doubling, a few and many,
    # tangents alone and with second parts, forward and pulled back.
    C = ContinuousTimeSEM
    W = 4
    n = 6
    cells = ((1, 1), (1, 2), (1, 3), (2, 1), (2, 2), (2, 3), (3, 3), (4, 1), (4, 4))
    intervals = (0.03, 0.7, 6.0)
    snapshot(M) = (copy(M.v), copy(M.d), copy(M.s))
    function dense_random(rng, jets)
        M = C.TanMat{W}(n, n)
        M.v .= randn(rng, n, n)
        M.d .= randn(rng, W, n, n)
        jets && (M.s .= randn(rng, n, n))
        C._tan_setnz_from!(M)
        C._tan_setsnz_from!(M)
        return M
    end
    function sweep(lists::Bool, jets::Bool)
        C.ctsem_set_series_lists!(lists)
        try
            Base.ScopedValues.with(C._TAN_JETS => jets) do
                rng = Random.Xoshiro(11)
                J = C.TanMat{W}(n, n)
                Q = C.TanMat{W}(n, n)
                for (i, j) in cells
                    J.v[i, j] = i == j ? -abs(randn(rng)) - 0.2 : 0.4 * randn(rng)
                    J.d[:, i, j] .= 0.3 .* randn(rng, W)
                    jets && (J.s[i, j] = 0.2 * randn(rng))
                end
                J.v[5, 6] = -2.0
                J.v[6, 5] = 2.0
                drift = copy(J.v)
                for (i, j) in ((1, 1), (2, 1), (2, 2), (3, 3))
                    q = i == j ? 0.5 + abs(randn(rng)) : 0.3 * randn(rng)
                    d = 0.2 .* randn(rng, W)
                    c = 0.1 * randn(rng)
                    for (a, b) in ((i, j), (j, i))
                        Q.v[a, b] = q
                        Q.d[:, a, b] .= d
                        jets && (Q.s[a, b] = c)
                    end
                end
                for M in (J, Q)
                    C._tan_setnz_from!(M)
                    C._tan_setsnz_from!(M)
                end
                tabi = C.TanSeriesTable(n, W, false)
                tabn = C.TanSeriesTable(n, W, true)
                si, sn = C.TanSeries(n, W), C.TanSeries(n, W)
                out = Dict{String,Any}()
                for (k, h) in enumerate(intervals)
                    Phi = C._tan_series_intercept_table!(si, C._tan_table_for!(tabi, J, nothing), h)
                    out["Phi$k"] = snapshot(Phi)
                    out["A$k"] = snapshot(C._tan_series_exp!(si, tabi))
                    V = C._tan_series_noise_table!(sn, C._tan_table_for!(tabn, J, Q), h)
                    out["V$k"] = snapshot(V)
                    out["doublings$k"] = (si.s, sn.s)
                    C._tan_series_intercept_table_pullback!(tabi, si, dense_random(rng, jets),
                        0.7, dense_random(rng, jets))
                    C._tan_series_noise_table_pullback!(tabn, sn, dense_random(rng, jets), 0.7)
                end
                released = C._tan_table_release!(tabi) && C._tan_table_release!(tabn)
                out["Jbar, intercept"] = snapshot(tabi.Jbar)
                out["Jbar, noise"] = snapshot(tabn.Jbar)
                out["Qbar"] = snapshot(tabn.Qbar)
                return (out=out, on=tabi.lists.on && tabn.lists.on, released=released,
                    drift=drift)
            end
        finally
            C.ctsem_set_series_lists!(true)
        end
    end
    for jets in (false, true)
        dense = sweep(false, jets)
        listed = sweep(true, jets)
        @test !dense.on
        @test listed.on
        @test dense.released && listed.released
        # No doubling at the shortest interval, several at the longest.
        @test dense.out["doublings1"] == (0, 0)
        @test all(>=(3), dense.out["doublings3"])
        for (key, d) in dense.out
            l = listed.out[key]
            if d isa Tuple{Int,Int}
                @test l == d
                continue
            end
            for part in 1:3
                scale = 1 + maximum(abs, d[part]; init=0.0)
                @test maximum(abs, l[part] .- d[part]; init=0.0) <= 1e-12 * scale
            end
        end
        # The exponential off the chain is the exponential.
        for (k, h) in enumerate(intervals)
            @test listed.out["A$k"][1] ≈ exp(listed.drift .* h) rtol = 1e-11
        end
    end
end

@testset "the test models take the filter's routes they are meant to" begin
    # Cells by row without iterating the update; with a loading's Jacobian
    # reading the state, iterated; neither moment-matched.
    for (relin, moment) in ((false, false), (true, false), (false, true))
        objective, _ = _tangent_test_model(rows=true, relin=relin, moment=moment)
        ws = ContinuousTimeSEM._init_continuous_ekf_workspace(Float64, objective.params)
        @test ws.relinearise == relin
        @test ws.moment == moment
        # The Jacobian reads the state in each: the midpoint step.
        @test ws.midpoint
    end
    # The noise alone reads the state: the midpoint step, and no moments.
    objective, _ = _tangent_test_model(noise=true)
    ws = ContinuousTimeSEM._init_continuous_ekf_workspace(Float64, objective.params)
    @test ws.midpoint && !ws.moment && !ws.diffusion_static
    # In discrete time there is no step to take at a midpoint.
    objective, _ = _tangent_test_model(noise=true, continuous=false)
    ws = ContinuousTimeSEM._init_continuous_ekf_workspace(Float64, objective.params)
    @test !ws.midpoint
end
