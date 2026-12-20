# The hand-coded Laplace sweeps (`tangent_laplace.jl`) against forward mode
# through the filter at the duals and jets they replaced, their oracles
# (`dual_oracles.jl`): the curvature's dense and blocked routes, one to
# three levels, effects on the means and on the dynamics and noise, both at
# once by the split route, a curved mean, a drift evaluated by row, and
# categorical indicators.

isdefined(@__MODULE__, :_LAPLACE_LINEAR_OBJECTIVE) ||
    include(joinpath(@__DIR__, "laplace_fixtures.jl"))
isdefined(@__MODULE__, :_adjoint_test_dataframe) ||
    include(joinpath(@__DIR__, "adjoint_fixtures.jl"))
isdefined(@__MODULE__, :_oracle_hessian) ||
    include(joinpath(@__DIR__, "dual_oracles.jl"))

# One latent read by an ordinal item in three categories, a count and an item
# censored at -0.25 and 0.3 (`tangent_categorical.jl`): the thresholds, the
# count's dispersion and intercept and the censored item's sd and intercept
# free, and random effects on the initial mean, the intercept and the drift. A
# fourth item, ordinal on the first's thresholds, reads no state, so its
# predictor has no variance: the filter adds its likelihood at its mean, which
# shares the censored item's intercept, and moves nothing.
const _TAN_CATEGORICAL_OBJECTIVE = let
    df = _adjoint_test_dataframe(
        drift=[-0.5;;], jax=[-0.5;;], cint=[0.0;;], diffusion=[0.3;;],
        lambda=[1.0; 0.6; 0.8; 0.0;;], jy=[1.0; 0.6; 0.8; 0.0;;], manifestmeans=zeros(4, 1),
        manifestvar=Matrix(0.3I, 4, 4), t0var=[0.5;;], t0means=[0.0;;],
        free=Dict(
            (:T0MEANS, 1, 1) => (1, "param[1]"),
            (:CINT, 1, 1) => (2, "param[2]"),
            (:DRIFT, 1, 1) => (3, "-log1p_exp(param[3])"),
            (:JAx, 1, 1) => (3, "-log1p_exp(param[3])"),
            (:DIFFUSION, 1, 1) => (4, "log1p_exp(param[4])"),
            (:MANIFESTMEANS, 2, 1) => (5, "param[5]"),
            (:THRESHOLDS, 1, 1) => (6, "param[6]"),
            (:THRESHOLDS, 1, 2) => (7, "log1p_exp(param[7])"),
            (:MANIFESTVAR, 2, 2) => (8, "log1p_exp(param[8])"),
            (:MANIFESTVAR, 3, 3) => (9, "log1p_exp(param[9])"),
            (:MANIFESTMEANS, 3, 1) => (10, "param[10]"),
            (:MANIFESTMEANS, 4, 1) => (10, "0.5 * param[10] - 0.2"),
            (:THRESHOLDS, 4, 1) => (6, "param[6]"),
            (:THRESHOLDS, 4, 2) => (7, "log1p_exp(param[7])"),
        ),
        extra=[:THRESHOLDS => zeros(4, 2)])
    sp = ekf_from_data_frame(df; manifesttype=[2, 3, 4, 2], ncategories=[3, 0, 0, 3],
        censormin=[-Inf, -Inf, -0.25, -Inf], censormax=[Inf, Inf, 0.3, Inf])
    starts, times, data = _laplace_test_data(6, 4; seed=4)
    for c in axes(data, 2)
        v = data[:, c]
        data[1, c] = 1.0 + (v[1] > -0.1) + (v[1] > 0.15)
        data[2, c] = round(2 + 4 * v[2])
        data[3, c] = clamp(v[3], -0.25, 0.3)
        data[4, c] = 1.0 + (v[4] > -0.2) + (v[4] > 0.1)
        c % 5 == 2 && (data[2, c] = NaN)
        c % 7 == 3 && (data[1, c] = NaN)
    end
    ctsem_objective(sp, starts, times, data)
end
_fresh_categorical() = (ctsem_laplace_objective(_TAN_CATEGORICAL_OBJECTIVE, [1, 2, 3],
    [11, 12, 13], [14, 15, 16], [1.0, 1.0, 1.0]),
    [0.1, -0.1, 0.2, -0.3, 0.2, -0.2, 0.3, -0.8, -1.0, 0.05, -0.3, -0.4, -0.5, 0.1,
        -0.1, 0.2])
# One effect, the intercept's: a unit's moments along its one lane
# (`_tan_cat_lane_pass!`).
_fresh_categorical1() = (ctsem_laplace_objective(_TAN_CATEGORICAL_OBJECTIVE, [2], [11],
    Int[], [1.0]), [0.1, -0.1, 0.2, -0.3, 0.2, -0.2, 0.3, -0.8, -1.0, 0.05, -0.3])

# The linear model with its initial mean's transform curved: an effect there
# moves the innovations nonlinearly, so Gauss-Newton is not its curvature, and
# the objective says so as R's would, `affine` naming only the intercept.
const _TAN_CURVED_MEAN_OBJECTIVE = let
    df = _laplace_test_dataframe(
        drift=[-0.5;;], jax=[-0.5;;], cint=[0.0;;], diffusion=[0.2;;],
        lambda=[1.0;;], jy=[1.0;;], manifestmeans=[0.0;;], manifestvar=[0.3;;],
        t0var=[0.4;;], t0means=[0.0;;],
        free=Dict(
            (:T0MEANS, 1, 1) => (1, "2 * log1p_exp(param[1])"),
            (:CINT, 1, 1) => (2, "param[2]"),
            (:DRIFT, 1, 1) => (3, "-log1p_exp(param[3])"),
            (:JAx, 1, 1) => (3, "-log1p_exp(param[3])"),
            (:DIFFUSION, 1, 1) => (4, "log1p_exp(param[4])"),
            (:MANIFESTMEANS, 1, 1) => (5, "param[5]"),
        ),
    )
    subject_starts, times, data = _laplace_test_data(6, 1)
    ctsem_objective(ekf_from_data_frame(df), subject_starts, times, data)
end

@testset "hand-coded Laplace curvature against the dual" begin
    C = ContinuousTimeSEM
    function curvatures(laplace, values, seed)
        Ls = C._laplace_popchols(values, laplace.spec)
        rng = Random.MersenneTwister(seed)
        out = Tuple{Matrix{Float64},Matrix{Float64}}[]
        for U in eachindex(laplace.units.members)
            d = length(laplace.units.blocks[U]) == 0 ? 0 :
                sum(b -> b.size, laplace.units.blocks[U])
            d == 0 && continue
            u = 0.4 .* randn(rng, d)
            hand = C._laplace_block_dense(C._laplace_unit_curvature(laplace, U, values, Ls,
                u), laplace.units.blocks[U], d)
            # The curvature is minus the unit objective's Hessian.
            push!(out, (hand, -_oracle_unit_hessian(laplace, U, values, Ls, u)))
        end
        return out
    end
    function served(laplace, values)
        ctx = get(laplace.workspaces[C._laplace_slot()],
            (:tan_curvature, length(values), C._HYBRID_PROFILE), nothing)
        return ctx !== nothing
    end
    cases = [
        ("means", () -> _fresh_linear()),
        # Every effect in the means affinely: Gauss-Newton for the whole member.
        ("means, quadratic", () -> (ctsem_laplace_objective(_LAPLACE_LINEAR_OBJECTIVE,
            [1, 2], [6, 7], [8], [1.0, 1.0]; quadratic=true), copy(_LAPLACE_LINEAR_VALUES))),
        # Two effects on the dynamics and noise beside three in the means: the
        # split, one full sweep and one forward (`_tan_laplace_split_member!`).
        ("means beside dynamics, split", () -> (ctsem_laplace_objective(
            _LAPLACE_LINEAR_OBJECTIVE, [1, 2, 5, 3, 4], collect(6:10), collect(11:20),
            ones(5); affine_level=[1, 1, 1], affine_effect=[1, 2, 3]),
            vcat(_LAPLACE_LINEAR_VALUES[1:5], [-0.3, -0.15, -0.2, -0.4, -0.35],
                0.1 .* sin.(1:10)))),
        # An intercept beside an initial mean whose transform is curved: the
        # objective's `affine` keeps the member off Gauss-Newton.
        ("curved mean", () -> (ctsem_laplace_objective(_TAN_CURVED_MEAN_OBJECTIVE,
            [1, 2], [6, 7], [8], [1.0, 1.0]; affine_level=[1], affine_effect=[2]),
            copy(_LAPLACE_LINEAR_VALUES))),
        ("dynamics and noise", () -> (ctsem_laplace_objective(_LAPLACE_LINEAR_OBJECTIVE,
            [3, 4], [6, 7], [8], [1.0, 1.0]), copy(_LAPLACE_LINEAR_VALUES))),
        ("drift by row", () -> _fresh_nonlinear()),
        ("two levels", () -> _fresh_twolevel()),
        ("three levels", () -> _fresh_threelevel()),
        ("categorical", () -> _fresh_categorical()),
        ("categorical, one effect", () -> _fresh_categorical1()),
    ]
    threshold = C._LAPLACE_BLOCK_THRESHOLD[]
    try
        for (name, make) in cases, blocked in (false, true)
            C.ctsem_set_block_threshold!(blocked ? 1 : threshold)
            laplace, values = make()
            pairs = curvatures(laplace, values, 3)
            @testset "$name, $(blocked ? "blocked" : "dense")" begin
                @test served(laplace, values)
                @test !isempty(pairs)
                for (hand, dual) in pairs
                    @test all(isfinite, hand)
                    @test maximum(abs, hand .- dual) <= 1e-9 * max(1.0, maximum(abs, dual))
                end
            end
        end
    finally
        C.ctsem_set_block_threshold!(threshold)
    end
end

@testset "hand-coded seeded sweeps against the dual" begin
    C = ContinuousTimeSEM
    cases = [
        ("means", () -> _fresh_linear()),
        ("drift by row", () -> _fresh_nonlinear()),
        ("three levels", () -> _fresh_threelevel()),
        ("categorical", () -> _fresh_categorical()),
    ]
    for (name, make) in cases
        laplace, values = make()
        Ls = C._laplace_popchols(values, laplace.spec)
        rng = Random.MersenneTwister(7)
        @testset "$name" begin
            for U in eachindex(laplace.units.members)
                d = sum(b -> b.size, laplace.units.blocks[U]; init=0)
                u = 0.4 .* randn(rng, d)
                nm = length(laplace.units.members[U])
                for d1 in (randn(rng, length(values)), zeros(length(values)))
                    hand = C._laplace_unit_seeded_gradient(laplace, U, values, Ls, u,
                        1:nm, d1)
                    h0, h1 = copy(hand.d0), copy(hand.d1c)
                    dual = _oracle_seeded_gradient(laplace, U, values, Ls, u, 1:nm, d1)
                    @test hand.ok && dual.ok
                    @test maximum(abs, h0 .- dual.d0) <= 1e-9 * max(1.0, maximum(abs, dual.d0))
                    @test maximum(abs, h1 .- dual.d1c) <= 1e-9 * max(1.0, maximum(abs, dual.d1c))
                end
                # Directions a lane each, the sweep's full width and fewer:
                # each lane's block is that direction's own derivative.
                lanes = C._laplace_seeded_lanes(laplace)
                for nd in (lanes, lanes - 1)
                    D = randn(rng, length(values), lanes)
                    hand = C._laplace_unit_seeded_gradient(laplace, U, values, Ls, u,
                        1:nm, D, nd)
                    h0, h1 = copy(hand.d0), copy(hand.d1c)
                    @test hand.ok
                    @test size(h1) == (length(values), nm * nd)
                    for j in 1:nd
                        dual = _oracle_seeded_gradient(laplace, U, values, Ls, u, 1:nm,
                            D[:, j])
                        @test maximum(abs, h0 .- dual.d0) <=
                            1e-9 * max(1.0, maximum(abs, dual.d0))
                        @test maximum(abs, h1[:, ((j - 1) * nm + 1):(j * nm)] .- dual.d1c) <=
                            1e-9 * max(1.0, maximum(abs, dual.d1c))
                    end
                end
            end
        end
    end
end

@testset "hand-coded sequential predictions' passes against the dual" begin
    # Each subject's seeded plug-in pass (`_tan_laplace_trace!`), which the
    # sequential predictions build from, against the filter at the curvature's
    # dual on the same duals: the moments and row likelihoods it records, the
    # interval transitions, and the rows the smoother makes from them, values
    # and lanes.
    C = ContinuousTimeSEM
    cases = [
        ("means", () -> _fresh_linear()),
        ("dynamics and noise", () -> (ctsem_laplace_objective(_LAPLACE_LINEAR_OBJECTIVE,
            [3, 4], [6, 7], [8], [1.0, 1.0]), copy(_LAPLACE_LINEAR_VALUES))),
        ("drift by row", () -> _fresh_nonlinear()),
        ("categorical", () -> _fresh_categorical()),
    ]
    for (name, make) in cases
        laplace, values = make()
        out = C.ctsem_laplace_sequential(laplace, values)
        served = get(laplace.workspaces[C._laplace_slot()],
            (:tan_curvature, length(values), C._HYBRID_OFF), nothing) !== nothing
        S = C._laplace_curvature_dual(laplace)
        W = ForwardDiff.npartials(S)
        theta = C._laplace_extend(laplace, collect(Float64, values))
        Ls = C._laplace_popchols(theta, laplace.spec)
        sp = laplace.objective.params
        ews = C._laplace_workspace!(laplace, Float64, length(theta)).ekf_ws
        rng = Random.MersenneTwister(5)
        vals(A) = map(ForwardDiff.value, A)
        lane(A, w) = map(z -> ForwardDiff.partials(z, w), A)
        @testset "$name" begin
            @test served
            @test any(isfinite, out.llrow)
            for U in eachindex(laplace.units.members)
                i = laplace.units.members[U][1]
                u = 0.3 .* randn(rng, laplace.units.dims[U])
                shifted = C._laplace_member_values!(zeros(length(theta)), theta,
                    laplace.spec, Ls, u, laplace.units.offsets[U][1])
                dirs = randn(rng, length(theta), W)
                x = S[S(shifted[t], ForwardDiff.Partials(ntuple(w -> dirs[t, w], Val(W))))
                    for t in eachindex(theta)]
                T = size(laplace.objective.subject_objectives[i].data, 2)
                function trace()
                    tr = C.CTSEMKalmanTrace(S, ews.state_dim, ews.manifest_dim, T, 1,
                        length(sp.mutables))
                    tr.offset = 0
                    tr.current_subject = 1
                    return C._kalman_want_linear!(tr)
                end
                th, to = trace(), trace()
                okh = C._tan_laplace_trace!(th, laplace, theta, i, x, W)
                @test okh == _oracle_trace!(to, laplace, i, x)
                okh || continue
                for get in (vals, (A -> lane(A, 1)), (A -> lane(A, W)))
                    err = maximum(r -> maximum(abs, get(th.transition[r]) .-
                        get(to.transition[r])), 2:T; init=0.0)
                    big = maximum(r -> maximum(abs, get(to.transition[r])), 2:T; init=0.0)
                    @test err <= 1e-9 * max(1.0, big)
                end
                C._kalman_smooth!(th, nothing, 1, T)
                C._kalman_smooth!(to, nothing, 1, T)
                for f in (:eta, :etacov, :y, :ycov, :llrow, :ylin, :ylinvar)
                    a, b = getfield(th, f), getfield(to, f)
                    for get in (vals, (A -> lane(A, 1)), (A -> lane(A, W)))
                        ga, gb = get(a), get(b)
                        @test isequal(isnan.(ga), isnan.(gb))
                        ok = .!isnan.(gb)
                        @test maximum(abs, ga[ok] .- gb[ok]; init=0.0) <=
                            1e-9 * max(1.0, maximum(abs, gb[ok]; init=0.0))
                    end
                end
            end
        end
    end
end

@testset "hand-coded mode cross derivatives and soft-quadrature passes against the dual" begin
    C = ContinuousTimeSEM
    cases = [
        ("means", () -> _fresh_linear()),
        ("dynamics and noise", () -> (ctsem_laplace_objective(_LAPLACE_LINEAR_OBJECTIVE,
            [3, 4], [6, 7], [8], [1.0, 1.0]), copy(_LAPLACE_LINEAR_VALUES))),
        ("drift by row", () -> _fresh_nonlinear()),
        ("two levels", () -> _fresh_twolevel()),
        ("categorical", () -> _fresh_categorical()),
    ]
    rel(a, b) = maximum(abs, a .- b) / max(1.0, maximum(abs, b))
    for (name, make) in cases
        laplace, values = make()
        C.ctsem_laplace_evaluate(laplace, values; gradient=false)
        theta = C._laplace_extend(laplace, collect(Float64, values))
        spec = laplace.spec
        Ls = C._laplace_popchols(theta, spec)
        dL = C._laplace_level_chol_derivatives(theta, spec)
        positions = Vector{Int}[C._laplace_level_positions(spec, l)
            for l in eachindex(spec.levels)]
        rng = Random.MersenneTwister(9)
        @testset "$name" begin
            # The mode Jacobian runs whole on the cross derivatives.
            @test all(J -> all(isfinite, J), C.ctsem_laplace_mode_jacobian(laplace, values))
            for U in eachindex(laplace.modes)
                z = copy(laplace.modes[U])
                isempty(z) && continue
                # The mode's cross derivatives (`_laplace_mode_cross`).
                H = C._laplace_mode_cross(laplace, U, theta, Ls, dL, positions, z, nothing)
                Hd = _oracle_mode_cross(laplace, U, theta, Ls, dL, positions, z, nothing)
                @test all(isfinite, H)
                @test rel(H, Hd) <= 1e-9
                # The soft-direction quadrature's first-order pass and trace jet pass.
                G = C._SoftQuadratureThetaGradient(laplace, U, theta, Ls, dL, positions, nothing)
                beta = randn(rng, length(z))
                r = C._soft_quadrature_directional(G, z, beta)
                rd = _oracle_soft_quadrature_directional(G, z, beta)
                @test rel(r.theta, rd.theta) <= 1e-8
                @test rel(r.z, rd.z) <= 1e-8
                # The trace term, member by member along each member's own
                # directions, against the jet along the matrix's eigendirections.
                A = randn(rng, length(z), length(z))
                Gam = A .+ A'
                E = C._ctsem_symeig(Gam)
                tb, zb = zeros(length(theta)), zeros(length(z))
                @test C._soft_quadrature_trace!(tb, zb, G, z, Gam)
                jt, jz = zeros(length(theta)), zeros(length(z))
                W = C._CTSEM_JET_WIDTH
                for (sgn, dirs) in ((1.0, findall(>(0), E.values)),
                                    (-1.0, findall(<(0), E.values)))
                    for first in 1:W:length(dirs)
                        jd = _oracle_soft_quadrature_jet(G, z, E,
                            dirs[first:min(first + W - 1, length(dirs))], W)
                        jt .-= sgn .* jd.theta
                        jz .-= sgn .* jd.z
                    end
                end
                @test rel(tb, jt) <= 1e-8
                @test rel(zb, jz) <= 1e-8
            end
            # The soft-quadrature adjoint runs whole on those passes.
            @test any(!isnothing, [C._laplace_soft_quadrature_unit_adjoint(laplace, U, values)
                for U in eachindex(laplace.modes)])
        end
    end
end

@testset "hand-coded trace jets against the jet" begin
    C = ContinuousTimeSEM
    cases = [
        ("means", () -> _fresh_linear()),
        ("dynamics and noise", () -> (ctsem_laplace_objective(_LAPLACE_LINEAR_OBJECTIVE,
            [3, 4], [6, 7], [8], [1.0, 1.0]), copy(_LAPLACE_LINEAR_VALUES))),
        ("means beside dynamics", () -> (ctsem_laplace_objective(
            _LAPLACE_LINEAR_OBJECTIVE, [1, 2, 5, 3, 4], collect(6:10), collect(11:20),
            ones(5)), vcat(_LAPLACE_LINEAR_VALUES[1:5], [-0.3, -0.15, -0.2, -0.4, -0.35],
            0.1 .* sin.(1:10)))),
        ("curved mean", () -> (ctsem_laplace_objective(_TAN_CURVED_MEAN_OBJECTIVE,
            [1, 2], [6, 7], [8], [1.0, 1.0]), copy(_LAPLACE_LINEAR_VALUES))),
        ("two levels", () -> _fresh_twolevel()),
        ("three levels", () -> _fresh_threelevel()),
        # Cells by row: the engine's own code at the jet, a chunk at a time.
        ("drift by row", () -> _fresh_nonlinear()),
        ("categorical", () -> _fresh_categorical()),
        ("categorical, one effect", () -> _fresh_categorical1()),
    ]
    try
        for (name, make) in cases
            laplace, values = make()
            Ls = C._laplace_popchols(values, laplace.spec)
            rng = Random.MersenneTwister(11)
            npar = length(values)
            @testset "$name" begin
                for U in eachindex(laplace.units.members)
                    d = sum(b -> b.size, laplace.units.blocks[U]; init=0)
                    u = 0.4 .* randn(rng, d)
                    nm = length(laplace.units.members[U])
                    # One direction (the narrow jet), three, and seven (two
                    # chunks of the sweep's width).
                    for nd in (1, 3, 7)
                        D = zeros(npar, C._CTSEM_JET_WIDTH)
                        D[:, 1:nd] .= randn(rng, npar, nd)
                        hand = C._laplace_unit_jet_gradient(laplace, U, values, Ls, u,
                            1:nm, D, nd)
                        h0, hS = copy(hand.d0), copy(hand.dS)
                        jet = _oracle_jet_gradient(laplace, U, values, Ls, u, 1:nm, D, nd,
                            C._ctsem_jet_width(nd))
                        @test hand.ok && jet.ok
                        @test maximum(abs, h0 .- jet.d0) <=
                            1e-9 * max(1.0, maximum(abs, jet.d0))
                        @test maximum(abs, hS .- jet.dS) <=
                            1e-9 * max(1.0, maximum(abs, jet.dS))
                    end
                end
                served = get(laplace.workspaces[C._laplace_slot()],
                    (:tan_jet, npar, C.CTSEMTraceJet{C._CTSEM_JET_WIDTH}, C._HYBRID_PROFILE),
                    nothing) !== nothing
                @test served
            end
        end
    finally
    end
end

@testset "hand-coded Laplace sweeps on the series' tables against the dual and the jet" begin
    # Every interval on the series (`ctsem_set_series_discretization_below!`):
    # the curvature, the seeded sweeps and the trace jets take it by its tables
    # (`TanSeriesTable`), whose cotangents each member's sweep releases at its
    # flush; the oracles take the filter's own series at the dual and the jet.
    C = ContinuousTimeSEM
    below = C._CTSEM_SERIES_BELOW[]
    cases = [
        ("means", () -> _fresh_linear()),
        ("dynamics and noise", () -> (ctsem_laplace_objective(_LAPLACE_LINEAR_OBJECTIVE,
            [3, 4], [6, 7], [8], [1.0, 1.0]), copy(_LAPLACE_LINEAR_VALUES))),
        ("categorical", () -> _fresh_categorical()),
    ]
    tol(a, b) = maximum(abs, a .- b) <= 1e-9 * max(1.0, maximum(abs, b))
    try
        C.ctsem_set_series_discretization_below!(Inf)
        counts = C._CTSEM_OPCOUNT
        for (name, make) in cases
            laplace, values = make()
            Ls = C._laplace_popchols(values, laplace.spec)
            rng = Random.MersenneTwister(5)
            npar = length(values)
            @testset "$name" begin
                for U in eachindex(laplace.units.members)
                    d = sum(b -> b.size, laplace.units.blocks[U]; init=0)
                    d == 0 && continue
                    u = 0.4 .* randn(rng, d)
                    nm = length(laplace.units.members[U])
                    hand = C._laplace_block_dense(C._laplace_unit_curvature(laplace, U,
                        values, Ls, u), laplace.units.blocks[U], d)
                    before = (counts.series_intercept[], counts.series_noise[])
                    dual = -_oracle_unit_hessian(laplace, U, values, Ls, u)
                    # The filter took both series.
                    @test counts.series_intercept[] > before[1]
                    @test counts.series_noise[] > before[2]
                    @test tol(hand, dual)
                    d1 = randn(rng, npar)
                    hs = C._laplace_unit_seeded_gradient(laplace, U, values, Ls, u, 1:nm, d1)
                    h0, h1 = copy(hs.d0), copy(hs.d1c)
                    ds = _oracle_seeded_gradient(laplace, U, values, Ls, u, 1:nm, d1)
                    @test hs.ok && ds.ok
                    @test tol(h0, ds.d0)
                    @test tol(h1, ds.d1c)
                    for nd in (1, 7)
                        D = zeros(npar, C._CTSEM_JET_WIDTH)
                        D[:, 1:nd] .= randn(rng, npar, nd)
                        hj = C._laplace_unit_jet_gradient(laplace, U, values, Ls, u, 1:nm,
                            D, nd)
                        j0, jS = copy(hj.d0), copy(hj.dS)
                        jet = _oracle_jet_gradient(laplace, U, values, Ls, u, 1:nm, D, nd,
                            C._ctsem_jet_width(nd))
                        @test hj.ok && jet.ok
                        @test tol(j0, jet.d0)
                        @test tol(jS, jet.dS)
                    end
                end
            end
        end
    finally
        C.ctsem_set_series_discretization_below!(below)
    end
end

@testset "the curvature's kept columns are the gradient's sweeps" begin
    # A level whose root is not square -- a reduced rank, own variances --
    # takes its explicit trace terms from each member's gradient differentiated
    # along the level's dimensions (`_laplace_seeded_unit_gradient!`), which
    # are the columns the value's curvature pass formed at the mode and kept
    # (`CTSEMUnitColumns`): by the full sweeps, by the split route, and for a
    # unit of several members under two levels, dense and by block. The
    # columns kept are the sweeps' at every effect, and the gradient that reads
    # them is the gradient that sweeps (`ctsem_set_kept_columns!(false)`).
    C = ContinuousTimeSEM
    cases = [
        # Three effects in the means at rank one: loadings at raw 6-8.
        ("rank one", () -> (ctsem_laplace_objective(_LAPLACE_LINEAR_OBJECTIVE;
            re_index=[1, 2, 5], sd_scale=ones(3), level_nre=[3], group=collect(1:6),
            level_ngroups=[6], level_rank=[1], load_index=[6, 7, 8]),
            [0.2, -0.1, 0.3, -0.2, 0.05, 0.6, 0.4, 0.3])),
        # Five effects, two of them on the dynamics and noise, at rank two with
        # an own variance on all but the last: six coordinates, so the split
        # route's one full sweep and one forward are fewer than the coordinates'
        # two.
        ("rank two with own variances, split", () -> (ctsem_laplace_objective(
            _LAPLACE_LINEAR_OBJECTIVE; re_index=[1, 2, 5, 3, 4], sd_scale=ones(5),
            level_nre=[5], group=collect(1:6), level_ngroups=[6], level_rank=[2],
            load_index=collect(6:14), unique_index=[15, 16, 17, 18, 0],
            affine_level=[1, 1, 1], affine_effect=[1, 2, 3]),
            vcat(_LAPLACE_LINEAR_VALUES[1:5], 0.4 .* cos.(1:9), fill(-0.4, 4)))),
        # Subjects' two effects at rank one within studies' one.
        ("two levels", () -> (ctsem_laplace_objective(_LAPLACE_LINEAR_OBJECTIVE;
            re_index=[1, 2, 5], sd_index=[8], sd_scale=ones(3), level_nre=[2, 1],
            group=vcat(1:6, _TWOLEVEL_GROUP), level_ngroups=[6, 3], level_rank=[1, 1],
            load_index=[6, 7]), [0.2, -0.1, 0.3, -0.2, 0.05, 0.5, 0.35, -0.25])),
    ]
    threshold = C._LAPLACE_BLOCK_THRESHOLD[]
    try
        for (name, make) in cases, blocked in (false, true)
            C.ctsem_set_block_threshold!(blocked ? 1 : threshold)
            @testset "$name, $(blocked ? "blocked" : "dense")" begin
                laplace, values = make()
                @test !C._laplace_square_roots(laplace.spec)
                on = ctsem_laplace_evaluate(laplace, values; gradient=true)
                @test isfinite(on.value) && all(isfinite, on.gradient)
                theta = collect(Float64, C._laplace_extend(laplace, values))
                Ls = C._laplace_popchols(theta, laplace.spec)
                for U in eachindex(laplace.units.members)
                    u = laplace.modes[U]
                    k = C._laplace_kept_columns(laplace, U, theta, u, C._laplace_hmode(laplace))
                    @test k !== nothing
                    k === nothing && continue
                    nm = length(laplace.units.members[U])
                    for (l, level) in enumerate(laplace.spec.levels), q in 1:C.nlatent(level)
                        D = zeros(length(theta), 1)
                        D[level.re_index, 1] .= Ls[l][:, q]
                        pass = C._laplace_unit_seeded_gradient(laplace, U, theta, Ls, u, 1:nm,
                            D, 1)
                        @test pass.ok
                        for m in 1:nm
                            swept = pass.d1c[k.pos, m]
                            @test k.filled[k.coff[l] + q, m]
                            @test maximum(abs, swept .- k.H[:, k.coff[l] + q, m]) <=
                                1e-9 * max(1.0, maximum(abs, swept))
                        end
                    end
                end
                C.ctsem_set_kept_columns!(false)
                try
                    swept, _ = make()
                    off = ctsem_laplace_evaluate(swept, values; gradient=true)
                    @test !any(c -> any(c.filled), swept.columns)
                    @test abs(on.value - off.value) <= 1e-10 * max(1.0, abs(off.value))
                    @test maximum(abs, on.gradient .- off.gradient) <=
                        1e-9 * max(1.0, maximum(abs, off.gradient))
                finally
                    C.ctsem_set_kept_columns!(true)
                end
            end
        end
    finally
        C.ctsem_set_block_threshold!(threshold)
    end
end
