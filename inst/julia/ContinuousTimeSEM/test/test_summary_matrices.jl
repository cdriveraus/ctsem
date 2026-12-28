# Model-implied parameter matrices.
#
# These are what the R side's summary and plot functions are built on, so the
# checks worth making are the ones that would let a wrong summary look right:
#
#   * the flat layout and the values agree -- a block written at the wrong
#     offset would still produce a plausible-looking matrix of the right shape;
#   * the derived matrices satisfy their defining equations rather than merely
#     being reproduced by the same code that computed them;
#   * a state-dependent cell is reported at the state it was evaluated at, and
#     is named as state dependent, since a caller that treats it as a constant
#     is the failure mode this interface exists to prevent;
#   * a batch of parameter vectors gives column by column what one at a time
#     gives, because R always calls it in batch.

@testset "parameter matrices: layout, values and derived quantities" begin
    df = DataFrame(
        matrix = [:T0MEANS, :T0MEANS, :LAMBDA, :LAMBDA, :LAMBDA, :LAMBDA,
                  :DRIFT, :DRIFT, :DRIFT, :DRIFT,
                  :DIFFUSION, :DIFFUSION, :DIFFUSION, :DIFFUSION,
                  :MANIFESTVAR, :MANIFESTVAR, :MANIFESTVAR, :MANIFESTVAR,
                  :MANIFESTMEANS, :MANIFESTMEANS, :CINT, :CINT,
                  :T0VAR, :T0VAR, :T0VAR, :T0VAR,
                  :JAx, :JAx, :JAx, :JAx, :Jy, :Jy, :Jy, :Jy, :PARS],
        row = [1, 2, 1, 2, 1, 2, 1, 2, 1, 2, 1, 2, 1, 2, 1, 2, 1, 2, 1, 2, 1, 2,
               1, 2, 1, 2, 1, 2, 1, 2, 1, 2, 1, 2, 1],
        col = [1, 1, 1, 1, 2, 2, 1, 1, 2, 2, 1, 1, 2, 2, 1, 1, 2, 2, 1, 1, 1, 1,
               1, 1, 2, 2, 1, 1, 2, 2, 1, 1, 2, 2, 1],
        parnumber = Union{Missing,Int}[
            1, 2, missing, missing, missing, missing,
            3, 4, 5, 6,
            7, 8, missing, 9,
            missing, missing, missing, missing,
            10, 11, 12, 13,
            missing, missing, missing, missing,
            missing, missing, missing, missing,
            missing, missing, missing, missing, missing],
        value = Union{Missing,Float64}[
            missing, missing, 1.0, 0.0, 0.0, 1.0,
            missing, missing, missing, missing,
            missing, missing, 0.0, missing,
            0.1, 0.0, 0.0, 0.1,
            missing, missing, missing, missing,
            1.0, 0.0, 0.0, 1.0,
            missing, missing, missing, missing,
            1.0, 0.0, 0.0, 1.0, 0.0],
        transform = Union{Missing,String}[
            "param[1]", "param[2]", missing, missing, missing, missing,
            "-log1p_exp(param[3])", "param[4]", "param[5]", "-log1p_exp(param[6])",
            "log1p_exp(param[7])", "param[8]", missing, "log1p_exp(param[9])",
            missing, missing, missing, missing,
            "param[10]", "param[11]", "param[12]", "param[13]",
            missing, missing, missing, missing,
            missing, missing, missing, missing,
            missing, missing, missing, missing, missing],
        predicttransform = Union{Missing,String}[
            fill(missing, 26)...,
            "DRIFT[1,1]", "DRIFT[2,1]", "DRIFT[1,2]", "DRIFT[2,2]",
            fill(missing, 5)...],
        updatetransform = fill(missing, 35),
    )
    sp = ekf_from_data_frame(df)
    times = [0.0, 0.5, 1.2, 0.0, 0.4]
    data = reduce(hcat, [[0.3, -0.1], [0.2, 0.4], [-0.2, 0.1], [0.5, 0.0], [0.1, -0.3]])
    objective = ctsem_objective(sp, [1, 4], times, data)
    values = [0.2, -0.1, 0.3, 0.05, -0.05, 0.25, -0.2, 0.1, -0.15,
              0.02, -0.03, 0.04, -0.06]

    layout = ctsem_parameter_layout(objective)
    flat = ctsem_parameter_matrices(objective, values)
    @test size(flat) == (layout.size, 1)
    @test layout.size == sum(layout.nrow .* layout.ncol)
    @test layout.offset == vcat(0, cumsum(layout.nrow .* layout.ncol)[1:end-1])
    for name in ("DIFFUSIONcov", "MANIFESTcov", "T0cov", "asymDIFFUSIONcov", "asymCINT")
        @test name in layout.matrix
    end

    block(name) = begin
        k = findfirst(==(name), layout.matrix)
        reshape(flat[(layout.offset[k]+1):(layout.offset[k]+layout.nrow[k]*layout.ncol[k]), 1],
            layout.nrow[k], layout.ncol[k])
    end

    # The transformed values are the transforms, evaluated. Checking two of the
    # nonlinear ones is enough to catch a block written at the wrong offset,
    # which is the error a shape check cannot see.
    DRIFT = block("DRIFT")
    @test DRIFT[1, 1] ≈ -ContinuousTimeSEM.log1p_exp(values[3])
    @test DRIFT[2, 1] ≈ values[4]
    @test block("DIFFUSION")[1, 1] ≈ ContinuousTimeSEM.log1p_exp(values[7])
    @test block("T0MEANS") ≈ reshape(values[1:2], 2, 1)

    # Derived matrices, against their defining equations rather than against a
    # second call to the code that produced them. The model is on
    # covmattransform 'z', the constructors' default: a matrix's diagonal holds
    # the sds, and the correlations are the matrix exponential of the hollow
    # symmetric matrix of its lower cells, scaled to a unit diagonal.
    @test sp.covmatcode == 2
    zcov(M) = begin
        sd = diag(M)
        Y = exp(Matrix(Symmetric(M - Diagonal(sd), :L)))
        (sd .* (Y ./ sqrt.(diag(Y) .* diag(Y)'))) .* sd'
    end
    DIFFUSIONcov = block("DIFFUSIONcov")
    @test DIFFUSIONcov ≈ zcov(block("DIFFUSION"))
    @test DIFFUSIONcov ≈ Matrix(ContinuousTimeSEM.sdcovsqrt2cov(block("DIFFUSION"), 2))
    @test issymmetric(round.(DIFFUSIONcov, digits=12))
    @test block("T0cov") ≈ zcov(block("T0VAR"))
    @test block("MANIFESTcov") ≈ zcov(block("MANIFESTVAR"))

    asym = block("asymDIFFUSIONcov")
    @test maximum(abs, DRIFT * asym + asym * DRIFT' + DIFFUSIONcov) < 1e-10
    @test maximum(abs, DRIFT * block("asymCINT") + block("CINT")) < 1e-10
end

@testset "state-dependent cells are evaluated at the given state and named" begin
    # JAx[1,1] follows the state rather than DRIFT, so the reported value has to
    # move with `state` -- and has to be flagged, because a caller treating it
    # as a constant is exactly what this interface exists to prevent.
    df = DataFrame(
        matrix = [:T0MEANS, :LAMBDA, :DRIFT, :DIFFUSION, :MANIFESTVAR,
                  :MANIFESTMEANS, :CINT, :T0VAR, :JAx, :Jy, :PARS],
        row = fill(1, 11), col = fill(1, 11),
        parnumber = Union{Missing,Int}[1, missing, 2, 3, missing, 4, missing,
            missing, missing, missing, missing],
        value = Union{Missing,Float64}[missing, 1.0, missing, missing, 0.1,
            missing, 0.0, 1.0, missing, 1.0, 0.0],
        transform = Union{Missing,String}["param[1]", missing,
            "-log1p_exp(param[2])", "log1p_exp(param[3])", missing, "param[4]",
            missing, missing, missing, missing, missing],
        predicttransform = Union{Missing,String}[fill(missing, 8)...,
            "DRIFT[1,1] - 0.5 * state[1]", missing, missing],
        updatetransform = fill(missing, 11),
    )
    sp = ekf_from_data_frame(df)
    objective = ctsem_objective(sp, [1], [0.0, 0.4, 1.1], reshape([0.1, -0.2, 0.3], 1, 3))
    values = [0.7, 0.3, -0.2, 0.05]

    layout = ctsem_parameter_layout(objective)
    @test layout.n_statedep == 1
    cells = ctsem_state_dependent_cells(objective)
    @test cells.matrix == ["JAx"]
    @test cells.row == [1]
    @test cells.col == [1]

    jax = findfirst(==("JAx"), layout.matrix)
    drift = findfirst(==("DRIFT"), layout.matrix)
    at_default = ctsem_parameter_matrices(objective, values)
    at_state = ctsem_parameter_matrices(objective, values; state=[2.0])
    # The default state is T0MEANS, which here is values[1].
    @test at_default[layout.offset[jax]+1, 1] ≈
        at_default[layout.offset[drift]+1, 1] - 0.5 * values[1]
    @test at_state[layout.offset[jax]+1, 1] ≈
        at_default[layout.offset[drift]+1, 1] - 0.5 * 2.0
    # Only the state-dependent cell moved.
    moved = findall(k -> !isapprox(at_default[k, 1], at_state[k, 1]), 1:layout.size)
    @test moved == [layout.offset[jax] + 1]
end

@testset "a linear model reports no state-dependent cells, and says so by count" begin
    # `ctsem_parameter_layout` must never hand the R bridge a zero-length vector:
    # JuliaConnectoR hangs marshalling one, and a model with no state-dependent
    # cells -- which is most models -- is exactly when that would happen. So the
    # layout carries a count and the cells come from a separate call.
    df = DataFrame(
        matrix = [:T0MEANS, :LAMBDA, :DRIFT, :DIFFUSION, :MANIFESTVAR,
                  :MANIFESTMEANS, :CINT, :T0VAR, :JAx, :Jy, :PARS],
        row = fill(1, 11), col = fill(1, 11),
        parnumber = Union{Missing,Int}[1, missing, 2, 3, missing, 4, missing,
            missing, missing, missing, missing],
        value = Union{Missing,Float64}[missing, 1.0, missing, missing, 0.1,
            missing, 0.0, 1.0, -0.5, 1.0, 0.0],
        transform = Union{Missing,String}["param[1]", missing, "-log1p_exp(param[2])",
            "log1p_exp(param[3])", missing, "param[4]", missing, missing,
            missing, missing, missing],
        predicttransform = fill(missing, 11),
        updatetransform = fill(missing, 11),
    )
    sp = ekf_from_data_frame(df)
    objective = ctsem_objective(sp, [1], [0.0, 0.4, 1.1], reshape([0.1, -0.2, 0.3], 1, 3))
    layout = ctsem_parameter_layout(objective)
    @test layout.n_statedep == 0
    @test !any(isempty, (layout.matrix, layout.nrow, layout.ncol, layout.offset))
    @test isempty(ctsem_state_dependent_cells(objective).matrix)
end

@testset "a batch of parameter vectors matches one at a time" begin
    df = DataFrame(
        matrix = [:T0MEANS, :LAMBDA, :DRIFT, :DIFFUSION, :MANIFESTVAR,
                  :MANIFESTMEANS, :CINT, :T0VAR, :JAx, :Jy, :PARS],
        row = fill(1, 11), col = fill(1, 11),
        parnumber = Union{Missing,Int}[1, missing, 2, 3, missing, 4, missing,
            missing, missing, missing, missing],
        value = Union{Missing,Float64}[missing, 1.0, missing, missing, 0.1,
            missing, 0.0, 1.0, missing, 1.0, 0.0],
        transform = Union{Missing,String}["param[1]", missing,
            "-log1p_exp(param[2])", "log1p_exp(param[3])", missing, "param[4]",
            missing, missing, missing, missing, missing],
        predicttransform = Union{Missing,String}[fill(missing, 8)...,
            "DRIFT[1,1]", missing, missing],
        updatetransform = fill(missing, 11),
    )
    sp = ekf_from_data_frame(df)
    objective = ctsem_objective(sp, [1], [0.0, 0.4, 1.1], reshape([0.1, -0.2, 0.3], 1, 3))

    draws = [0.1 0.4 -0.3; 0.3 -0.2 0.5; -0.2 0.1 0.2; 0.05 -0.4 0.0]
    batched = ctsem_parameter_matrices(objective, draws)
    @test size(batched, 2) == 3
    for column in 1:3
        @test batched[:, column] ≈ ctsem_parameter_matrices(objective, draws[:, column])[:, 1]
    end
end

@testset "a non-stationary drift gives NaN asymptotics, not an error" begin
    # A positive drift has no asymptotic form. One such posterior draw must not
    # abort the summary of the others, so it comes back as NaN.
    df = DataFrame(
        matrix = [:T0MEANS, :LAMBDA, :DRIFT, :DIFFUSION, :MANIFESTVAR,
                  :MANIFESTMEANS, :CINT, :T0VAR, :JAx, :Jy, :PARS],
        row = fill(1, 11), col = fill(1, 11),
        parnumber = Union{Missing,Int}[1, missing, 2, 3, missing, 4, missing,
            missing, missing, missing, missing],
        value = Union{Missing,Float64}[missing, 1.0, missing, missing, 0.1,
            missing, 0.0, 1.0, missing, 1.0, 0.0],
        transform = Union{Missing,String}["param[1]", missing, "param[2]",
            "log1p_exp(param[3])", missing, "param[4]", missing, missing,
            missing, missing, missing],
        predicttransform = Union{Missing,String}[fill(missing, 8)...,
            "DRIFT[1,1]", missing, missing],
        updatetransform = fill(missing, 11),
    )
    sp = ekf_from_data_frame(df)
    objective = ctsem_objective(sp, [1], [0.0, 0.4, 1.1], reshape([0.1, -0.2, 0.3], 1, 3))
    layout = ctsem_parameter_layout(objective)
    k = findfirst(==("asymDIFFUSIONcov"), layout.matrix)

    stable = ctsem_parameter_matrices(objective, [0.1, -0.8, -0.2, 0.05])
    @test isfinite(stable[layout.offset[k]+1, 1])
    # DRIFT = 0 exactly: the Lyapunov system is singular.
    singular = ctsem_parameter_matrices(objective, [0.1, 0.0, -0.2, 0.05])
    @test isnan(singular[layout.offset[k]+1, 1])
end

@testset "asymptotics only for the latents that settle" begin
    # X and Y a stable pair, W stable and driving X, a trend with an auto
    # effect of 0, and Z stable but driven by the trend. X, Y and W settle
    # whatever the trend does; the trend and Z have no equilibrium mean.
    A = [-0.4  0.15 0.0 0.0  0.2;
          0.28 -0.28 0.0 0.0  0.0;
          0.0  0.0  0.0 0.0  0.0;
          0.0  0.0  0.3 -0.5 0.0;
          0.0  0.0  0.0 0.0 -0.6]
    Q = [1.0 0.2 0.0 0.0 0.0;
         0.2 0.8 0.0 0.0 0.0;
         0.0 0.0 0.0 0.0 0.0;
         0.0 0.0 0.0 0.5 0.0;
         0.0 0.0 0.0 0.0 0.3]
    c = reshape([0.1, -0.2, 0.26, 0.4, 0.5], 5, 1)
    settles = ContinuousTimeSEM._ctsem_settling_states(A, true)
    @test settles == [true, true, false, false, true]
    D, m = ContinuousTimeSEM._ctsem_asymptotics(A, Q, c, collect(1:5), 5, true, 5)
    K = [1, 2, 5]
    @test A[K, K] * m[K, 1] ≈ -c[K, 1] rtol = 1e-12
    @test all(isnan, m[3:4, 1])
    # No noise reaches the trend, so it adds nothing to Z's spread: Z, stable
    # given the trend, has a covariance though its mean has no equilibrium,
    # and the trend's is zero.
    KD = [1, 2, 4, 5]
    @test maximum(abs, A[KD, KD] * D[KD, KD] + D[KD, KD] * A[KD, KD]' + Q[KD, KD]) < 1e-12
    @test D[4, 4] ≈ 0.5 rtol = 1e-12
    @test all(iszero, D[3, :]) && all(iszero, D[:, 3])
    # Noise into the trend makes it a random walk: no covariance for it, nor
    # for Z, which it drives; X, Y and W keep theirs.
    Qw = copy(Q); Qw[3, 3] = 0.2
    Dw, _ = ContinuousTimeSEM._ctsem_asymptotics(A, Qw, c, collect(1:5), 5, true, 5)
    @test all(isnan, Dw[3:4, :]) && all(isnan, Dw[:, 3:4])
    @test maximum(abs, A[K, K] * Dw[K, K] + Dw[K, K] * A[K, K]' + Qw[K, K]) < 1e-12
    # Outside the diffusion states no noise arrives: zero, not NaN.
    D2, _ = ContinuousTimeSEM._ctsem_asymptotics(A, Q, c, [1, 2, 5], 5, true, 5)
    @test all(iszero, D2[3:4, :]) && all(iszero, D2[:, 3:4])
    # The book's quadratic trend: a level driven by a slope of auto effect 0.
    B = [-0.5 0.0 0.0; 0.0 0.0 1.0; 0.0 0.0 0.0]
    @test ContinuousTimeSEM._ctsem_settling_states(B, true) == [true, false, false]
    # Discrete time: an autoregression of 1 does not settle.
    Ad = [0.6 0.1 0.0; 0.0 0.5 0.0; 0.0 0.0 1.0]
    @test ContinuousTimeSEM._ctsem_settling_states(Ad, false) == [true, true, false]
    Dd, md = ContinuousTimeSEM._ctsem_asymptotics(Ad, Matrix(1.0I, 3, 3),
        reshape([0.2, 0.1, 0.3], 3, 1), [1, 2, 3], 3, false, 3)
    @test (I - Ad[1:2, 1:2]) * md[1:2, 1] ≈ [0.2, 0.1] rtol = 1e-12
    @test isnan(md[3, 1])
    @test Dd[1:2, 1:2] ≈ Ad[1:2, 1:2] * Dd[1:2, 1:2] * Ad[1:2, 1:2]' + I rtol = 1e-10
    @test all(isnan, Dd[3, :])
end

@testset "a stationary start is the moments of a process begun a horizon before" begin
    # One latent, its drift `a`, diffusion and intercept free, started
    # stationary. Its time scale is 1 / |a|, and integrated to a horizon h the
    # start's variance is q (e^{2ah} - 1) / (2a) and its mean c (e^{ah} - 1) / a,
    # which exist at and past a = 0; at h = Inf the stationary -q / (2a) and
    # -c / a. On a model of horizon H, h is infinite while the time scale is
    # under H / 10, H from the time scale's reaching H, and between them falls
    # (`_ctsem_horizon_of_timescale`). The points below take each: a = -1.3 is
    # exact at H = 25 and at H there at H = 0.7, a = -0.05 between at H = 25,
    # and a = 0 and 0.2, which have no stationary distribution, at H.
    df = DataFrame(
        matrix = [:T0MEANS, :LAMBDA, :DRIFT, :DIFFUSION, :MANIFESTVAR,
                  :MANIFESTMEANS, :CINT, :T0VAR, :JAx, :Jy, :PARS],
        row = fill(1, 11), col = fill(1, 11),
        parnumber = Union{Missing,Int}[missing, missing, 1, 2, missing, missing, 3,
            missing, missing, missing, missing],
        value = Union{Missing,Float64}[0.0, 1.0, missing, missing, 0.1,
            0.0, missing, 1.0, missing, 1.0, 0.0],
        transform = Union{Missing,String}[missing, missing, "param[1]",
            "log1p_exp(param[2])", missing, missing, "param[3]", missing,
            missing, missing, missing],
        predicttransform = Union{Missing,String}[fill(missing, 8)...,
            "DRIFT[1,1]", missing, missing],
        updatetransform = fill(missing, 11),
    )
    sp = ekf_from_data_frame(df; stationary=true)
    objective = ctsem_objective(sp, [1, 4], [0.0, 0.4, 1.1, 0.0, 0.5, 2.0],
        reshape([0.1, -0.2, 0.3, 0.2, 0.0, -0.1], 1, 6))
    layout = ctsem_parameter_layout(objective)
    slot(name) = layout.offset[findfirst(==(name), layout.matrix)] + 1
    try
        hof(a, H) = first(ContinuousTimeSEM._ctsem_horizon_of_timescale(
            a < 0 ? -1 / a : Inf, H))
        @test isinf(hof(-1.3, 25.0))
        @test hof(-1.3, 0.7) == 0.7
        @test 25.0 < hof(-0.05, 25.0) < Inf
        @test hof(0.2, 25.0) == 25.0
        for H in (Inf, 0.7, 25.0), a in (-1.3, -0.05, 0.0, 0.2)
            isinf(H) && a >= 0 && continue
            sp.stationary_elements.horizon = H
            h = hof(a, H)
            m = ctsem_parameter_matrices(objective, [a, 0.4, 0.7])
            # The diffusion covariance as the engine builds it from its cell.
            q = m[slot("DIFFUSIONcov"), 1]
            x = a * h
            v, mu = isinf(h) ? (-q / (2a), -0.7 / a) :
                a == 0 ? (q * h, 0.7 * h) : (q * expm1(2x) / (2a), 0.7 * expm1(x) / a)
            @test m[slot("T0cov"), 1] ≈ v rtol = 1e-12
            @test m[slot("T0MEANS"), 1] ≈ mu rtol = 1e-12
            @test isfinite(objective([a, 0.4, 0.7]))
        end
        # A drift whose time scale is under a tenth of the horizon starts as
        # the stationary start does, to the bit.
        sp.stationary_elements.horizon = 25.0
        near = objective([-1.3, 0.4, 0.7])
        sp.stationary_elements.horizon = Inf
        @test near === objective([-1.3, 0.4, 0.7])
        # Without a horizon there is no start past the edge.
        @test !isfinite(objective([0.2, 0.4, 0.7]))
    finally
        sp.stationary_elements.horizon = Inf
    end
end
