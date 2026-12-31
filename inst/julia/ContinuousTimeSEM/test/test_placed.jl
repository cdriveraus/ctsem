using ForwardDiff, LinearAlgebra, Random, Statistics

# The placed objective (`laplace_placed.jl`): the hybrid with each flagged
# unit's rule -- product Gauss-Hermite or lattice-t (`point_sets.jl`) -- placed
# at its mode and curvature at every evaluation, and its exact gradient
# through the placement.
#
# What has to hold, each checked on its own:
#
#  1. At the continuation's centre the placed value is the continuation's
#     placed value, unit by unit: the same rule at the same point.
#  2. The gradient is the derivative of the value: central differences of the
#     placed value, at the centre and away from it, on a nonlinear one-level
#     fixture, a nonlinear two-level one (a leaf's conditional mode chained
#     through the root's nodes), a linear two-level one, on lattice rules
#     (four effects a subject, and a four-effect study over subjects), at
#     three levels, linear and nonlinear, and on units of several root
#     blocks, outer blocks and leaves.
#  3. On a Gaussian integrand a rule of one block, or of a root over leaves,
#     is exact wherever it sits, so the placement terms vanish and the
#     gradient is the continuation's at fixed nodes.
#  4. The Hessian, localised to each column's readers, is the plain central
#     difference of the exact gradient.

isdefined(@__MODULE__, :_LAPLACE_LINEAR_OBJECTIVE) ||
    include(joinpath(@__DIR__, "laplace_fixtures.jl"))

# Subjects nested in two studies on the nonlinear objective: a T0MEANS effect
# a subject, whose state-dependent drift makes the integrand non-Gaussian, and
# a MANIFESTMEANS effect a study. Raw layout: 1-4 the model parameters, 5 the
# subject scale, 6 the study scale.
_fresh_placed_nested() = (ctsem_laplace_objective(_LAPLACE_NONLINEAR_OBJECTIVE;
    re_index=[1, 4], sd_index=[5, 6], cor_index=Int[], sd_scale=[1.0, 1.0],
    level_nre=[1, 1], group=vcat(1:5, [1, 1, 2, 2, 2]), level_ngroups=[5, 2]),
    [0.1, 0.4, -0.2, 0.05, -0.25, -0.1])

# Four effects a subject on the nonlinear objective: T0MEANS, the
# state-dependent drift, DIFFUSION and MANIFESTMEANS. Raw layout: 1-4 the model
# parameters, 5-8 the scales, 9-14 the correlations.
_fresh_placed_wide() = (ctsem_laplace_objective(_LAPLACE_NONLINEAR_OBJECTIVE;
    re_index=[1, 2, 3, 4], sd_index=[5, 6, 7, 8], cor_index=collect(9:14),
    sd_scale=[1.0, 1.0, 1.0, 1.0]),
    [0.1, 0.4, -0.2, 0.05, -0.25, -0.6, -0.6, -0.4, 0.1, 0.0, -0.1, 0.05, 0.0, 0.1])

# Every subject's T0MEANS under a study's four effects: each study a root of
# four effects, on the lattice, over leaves of one, on product rules. Raw
# layout: 1-4 the model parameters, 5 the subject scale, 6-9 the study scales,
# 10-15 their correlations.
_fresh_placed_wide_nested() = (ctsem_laplace_objective(_LAPLACE_NONLINEAR_OBJECTIVE;
    re_index=[1, 1, 2, 3, 4], sd_index=[5, 6, 7, 8, 9], cor_index=collect(10:15),
    sd_scale=[1.0, 1.0, 1.0, 1.0, 1.0], level_nre=[1, 4],
    group=vcat(1:5, [1, 1, 2, 2, 2]), level_ngroups=[5, 2]),
    [0.1, 0.4, -0.2, 0.05, -0.25, -0.5, -0.6, -0.6, -0.4, 0.1, 0.0, -0.1, 0.05,
     0.0, 0.1])

# Subjects in studies in a region on the nonlinear objective, an effect at
# each level: T0MEANS a subject, MANIFESTMEANS a study and the
# state-dependent drift the region, so every block's integrand is
# non-Gaussian. Raw layout: 1-4 the model parameters, 5-7 the scales.
_fresh_placed_three() = (ctsem_laplace_objective(_LAPLACE_NONLINEAR_OBJECTIVE;
    re_index=[1, 4, 2], sd_index=[5, 6, 7], cor_index=Int[], sd_scale=[1.0, 1.0, 1.0],
    level_nre=[1, 1, 1], group=vcat(1:5, [1, 1, 2, 2, 2], [1, 1, 1, 1, 1]),
    level_ngroups=[5, 2, 1]),
    [0.1, 0.4, -0.2, 0.05, -0.25, -0.1, -0.5])

# The same studies in a region with no effects: one unit whose two root
# blocks, the studies, each hold their subjects. Raw layout: 1-4 the model
# parameters, 5-6 the scales.
_fresh_placed_roots() = (ctsem_laplace_objective(_LAPLACE_NONLINEAR_OBJECTIVE;
    re_index=[1, 4], sd_index=[5, 6], cor_index=Int[], sd_scale=[1.0, 1.0],
    level_nre=[1, 1, 0], group=vcat(1:5, [1, 1, 2, 2, 2], [1, 1, 1, 1, 1]),
    level_ngroups=[5, 2, 1]),
    [0.1, 0.4, -0.2, 0.05, -0.25, -0.1])

# Subjects in studies with no effects: each study a unit whose root blocks
# are its subjects. Raw layout: 1-4 the model parameters, 5 the scale.
_fresh_placed_leafroots() = (ctsem_laplace_objective(_LAPLACE_NONLINEAR_OBJECTIVE;
    re_index=[1], sd_index=[5], cor_index=Int[], sd_scale=[1.0],
    level_nre=[1, 0], group=vcat(1:5, [1, 1, 2, 2, 2]), level_ngroups=[5, 2]),
    [0.1, 0.4, -0.2, 0.05, -0.25])

# Every unit flagged (a negative tolerance), each on its screened rule
# (`draws_se` out of reach, so the refine keeps it).
_placed_from(laplace, theta) = ctsem_laplace_placed(ctsem_laplace_continuation(
    laplace, theta; tolerance=-1.0, draws_se=1e9))

@testset "the placed value is the continuation's placed value at its centre" begin
    for (label, fresh) in (("one level", _fresh_nonlinear),
                           ("nested", _fresh_placed_nested),
                           ("two levels, linear", _fresh_twolevel),
                           ("lattice", _fresh_placed_wide),
                           ("lattice root", _fresh_placed_wide_nested),
                           ("three levels", _fresh_placed_three),
                           ("three levels, linear", _fresh_threelevel),
                           ("several roots", _fresh_placed_roots),
                           ("leaf roots", _fresh_placed_leafroots))
        laplace, values = fresh()
        theta = collect(Float64, values)
        o = ctsem_laplace_continuation(laplace, theta; tolerance=-1.0, draws_se=1e9)
        P = ctsem_laplace_placed(o)
        @test (label, length(P.placed)) == (label, length(o.flagged))
        r = ctsem_laplace_placed_evaluate(P, theta; gradient=false)
        @test (label, isapprox(r.value, o.centre_value; rtol=1e-10)) == (label, true)
        @test (label, maximum(abs, r.unit_loglik[o.flagged] .-
            o.centre_quadrature[o.flagged]) < 1e-9) == (label, true)
    end
end

@testset "the placed gradient is the derivative of the placed value" begin
    for (label, fresh) in (("one level", _fresh_nonlinear),
                           ("nested", _fresh_placed_nested),
                           ("two levels, linear", _fresh_twolevel),
                           ("lattice", _fresh_placed_wide),
                           ("lattice root", _fresh_placed_wide_nested),
                           ("three levels", _fresh_placed_three),
                           ("three levels, linear", _fresh_threelevel),
                           ("several roots", _fresh_placed_roots),
                           ("leaf roots", _fresh_placed_leafroots))
        laplace, values = fresh()
        theta = collect(Float64, values)
        P = _placed_from(laplace, theta)
        lattice = label in ("lattice", "lattice root")
        @test (label, lattice == any(U -> any(ps -> ps.family === :lattice,
            P.sets[U]), P.placed)) == (label, true)
        n = length(theta)
        for shift in (zeros(n), fill(0.05, n), [0.1 * (-1)^j for j in 1:n])
            r = ctsem_laplace_placed_check(P, theta .+ shift; step=1e-6)
            @test (label, all(isfinite, r.gradient)) == (label, true)
            @test (label, all(isapprox.(r.gradient, r.differences; rtol=1e-5,
                atol=1e-6))) == (label, true)
        end
    end
end

@testset "a density's own terms are added to the placed objective, beside it" begin
    # Every unit placed, and the units left to Laplace alone.
    for (label, tolerance) in (("placed", -1.0), ("Laplace", Inf))
        laplace, values = _fresh_twolevel()
        theta = collect(Float64, values) .+ 0.1
        P = ctsem_laplace_placed(ctsem_laplace_continuation(laplace, theta;
            tolerance=tolerance, draws_se=1e9))
        plain = ctsem_laplace_placed_evaluate(P, theta; gradient=true)
        Q = ctsem_laplace_placed_density(P, [2, 1], ["2 * log(abs(param[2]))",
            "log(abs(param[1]))"], ["2 / param[2]", "1 / param[1]"])
        dense = ctsem_laplace_placed_evaluate(Q, theta; gradient=true)
        @test (label, isapprox(dense.value - plain.value,
            2 * log(abs(theta[2])) + log(abs(theta[1])); atol=1e-8)) == (label, true)
        added = zeros(length(theta))
        added[1:2] .= [1 / theta[1], 2 / theta[2]]
        @test (label, all(isapprox.(dense.gradient .- plain.gradient, added;
            atol=1e-6))) == (label, true)
        # The fit's own objective is as it was.
        again = ctsem_laplace_placed_evaluate(P, theta; gradient=true)
        @test (label, isapprox(again.value, plain.value; atol=1e-9)) == (label, true)
    end
end

@testset "a placed rule's points summed over the pool's slots are the serial sum" begin
    # A unit's points and an outer block's nodes are summed in ranges on the
    # pool's free slots (`_placed_ranges`) and merged in order; at a pool of
    # one they are one range. The two must agree to
    # rounding, value and gradient, and the split must happen.
    if Threads.nthreads() > 1
        held = ContinuousTimeSEM._CTSEM_MAX_CHUNKS[]
        try
            for (label, fresh) in (("lattice", _fresh_placed_wide),
                                   ("lattice root", _fresh_placed_wide_nested),
                                   ("three levels", _fresh_placed_three))
                laplace, values = fresh()
                theta = collect(Float64, values)
                P = _placed_from(laplace, theta)
                at = theta .+ [0.03 * (-1)^j for j in eachindex(theta)]
                # Once first, so both reads start each unit's solve from its
                # mode there (an evaluation moves the anchors).
                ContinuousTimeSEM._CTSEM_MAX_CHUNKS[] = 1
                ctsem_laplace_placed_evaluate(P, at; gradient=false)
                one = ctsem_laplace_placed_evaluate(P, at; gradient=true)
                ContinuousTimeSEM._CTSEM_MAX_CHUNKS[] = min(4, Threads.nthreads())
                @test (label, length(ContinuousTimeSEM._placed_ranges(256, 256)) > 1) ==
                    (label, true)
                many = ctsem_laplace_placed_evaluate(P, at; gradient=true)
                @test (label, isapprox(many.value, one.value; rtol=1e-12)) == (label, true)
                @test (label, all(isapprox.(many.gradient, one.gradient; rtol=1e-9,
                    atol=1e-10))) == (label, true)
            end
        finally
            ContinuousTimeSEM._CTSEM_MAX_CHUNKS[] = held
        end
    end
end

@testset "on a Gaussian integrand the placement terms vanish" begin
    # Two levels only: a block between the root and the leaves sits at the
    # joint mode at every node above it, so on a deeper tree the rule is not
    # exact on a Gaussian integrand and its placement terms do not vanish.
    laplace, values = _fresh_twolevel()
    theta = collect(Float64, values)
    o = ctsem_laplace_continuation(laplace, theta; tolerance=-1.0)
    P = ctsem_laplace_placed(o)
    placed = ctsem_laplace_placed_evaluate(P, theta; gradient=true).gradient
    fixed = ctsem_laplace_continuation_evaluate(o, theta; gradient=true).gradient
    @test all(isapprox.(placed, fixed; rtol=1e-7, atol=1e-8))
end

@testset "a lattice rule past its target is raised, and the error is read where it sits" begin
    C = ContinuousTimeSEM
    laplace, values = _fresh_placed_wide()
    theta = collect(Float64, values)
    P = _placed_from(laplace, theta)
    ctsem_laplace_placed_evaluate(P, theta; gradient=false)
    U = P.placed[1]
    # The refine reads a lattice by its count step as well as its spread, so
    # the first count, with no half count to compare, does not stand alone.
    start = 2 * C._LATTICE_START
    @test P.sets[U][1].family === :lattice && P.sets[U][1].count == start
    before = P.se[U]
    @test isfinite(before) && before > 0
    # Under a target the start's spread exceeds, the unit is rough and its
    # points double until the spread is within it, or the lattice's most.
    P.cont.draws_se = before / 3
    @test U in C._placed_rough(P, 1.0)
    @test C._placed_raise!(P, theta, [U]) == 1
    @test P.sets[U][1].count > start
    @test P.cont.unit_rules[U].points == P.sets[U][1].count
    @test P.se[U] < before
    @test P.se[U] <= P.cont.draws_se || P.sets[U][1].count == C._PLACED_LATTICE_MAX
    # The error at the last evaluation: each lattice unit's spread there, or
    # its count step where that is larger; the spreads in quadrature, and the
    # count steps with the systematic errors, summed with their signs. The
    # raise's step is the unit's signed error, against its spreads.
    @test abs(P.cont.centre_bias[U]) ≈ P.cont.centre_error[U]
    @test P.cont.centre_bias_se[U] > 0
    ctsem_laplace_placed_evaluate(P, theta .+ 0.05; gradient=false)
    e = ctsem_laplace_placed_error(P)
    lat = [V for V in P.placed if P.sets[V][1].family === :lattice]
    cs = [isfinite(P.cont.centre_error[V]) ? P.cont.centre_error[V] : 0.0 for V in lat]
    @test e.centre_error[lat] == max.(P.se[lat], cs)
    @test isapprox(e.error_draws, sqrt(sum(abs2, P.se[lat]; init=0.0)); rtol=1e-12)
    @test isapprox(e.error, e.error_draws + e.error_nodes + e.error_residual; rtol=1e-12)
    # Opposite signs cancel to the steps' own noise; a shared sign adds.
    @test C._continuation_systematic([0.01, -0.01, NaN], [0.002, 0.002, 1.0], 1:3) ≈
        sqrt(2) * 0.002
    @test C._continuation_systematic([0.01, 0.01], [0.002, 0.002], 1:2) ≈ 0.02
    # The slope check: the lattice units' gradients on two independent sets
    # of shifts, through the curvature, in standard errors. Every unit a
    # bar of zero leaves carrying something, none under an infinite one, and
    # the other sets are lent and taken back.
    H = ctsem_laplace_placed_hessian(P, theta)
    sets = copy(P.sets)
    loose = C._placed_slope_check(P, theta, H; bar=Inf)
    @test isfinite(loose.sd) && loose.sd > 0
    @test isempty(loose.units)
    tight = C._placed_slope_check(P, theta, H; bar=0.0)
    @test tight.sd == loose.sd
    @test !isempty(tight.units) && issubset(tight.units, lat)
    @test loose.doublings == 0 && 1 <= tight.doublings <= 5
    @test loose.complete
    @test all(V -> P.sets[V] === sets[V], P.placed)
    # Without a curvature there is nothing to carry the error through.
    @test isempty(C._placed_slope_check(P, theta, zeros(1, 1)).units)
    # Every unit's contribution is summed with its sign, and the lattice
    # units' root of squares is added.
    @test C._placed_slope_measure([1.0 -2.0; 0.5 1.0; 3.0 4.0], [true, true, false],
        trues(3)) ≈ [4.5 + 3.0, 3.0 + 4.0]
    @test C._placed_slope_measure([1.0 -2.0; 0.5 1.0; 3.0 4.0], [true, true, false],
        [true, false, false]) ≈ [1.0, 2.0]
    # Product units are read by their node step and raised by it, the step's
    # change standing as the unit's node error.
    laplace1, values1 = _fresh_nonlinear()
    theta1 = collect(Float64, values1)
    R = _placed_from(laplace1, theta1)
    @test all(V -> R.cont.unit_rules[V].family === :product, R.placed)
    t1 = C._placed_slope_check(R, theta1, ctsem_laplace_placed_hessian(R, theta1); bar=0.0)
    @test !isempty(t1.units) && issubset(t1.units, R.placed) && t1.complete
    V = t1.units[1]
    n0 = R.cont.unit_rules[V].nodes
    @test C._placed_raise!(R, theta1, [V]; times=1) == 1
    @test R.cont.unit_rules[V].nodes == n0 + 2
    @test R.sets[V][1].count == n0 + 2
    @test isfinite(R.cont.centre_error[V])
    # At its most nodes a product rule is read against its own last step, so
    # the check still reads every unit and its sd is the fit's se.
    C._placed_raise!(R, theta1, [V]; times=2)
    @test R.cont.unit_rules[V].nodes == C._CONTINUATION_NODES_MAX
    @test C._placed_coarser(R.cont.unit_rules[V]) ==
        C.CTSEMRuleChoice(:product, C._CONTINUATION_NODES_MAX - 2, 0)
    @test C._placed_coarser(C.CTSEMRuleChoice(:lattice, 5, C._LATTICE_MAX)) === nothing
    t2 = C._placed_slope_check(R, theta1, ctsem_laplace_placed_hessian(R, theta1); bar=0.0)
    @test t2.complete && isfinite(t2.sd) && t2.sd > 0
    @test V in t2.units
    # A mixed rule's finer one steps its nodes as well as its points, along
    # the refine's mixed sequence; at the most of both there is none.
    @test C._placed_finer(C.CTSEMRuleChoice(:mixed, 5, 16)) ==
        C.CTSEMRuleChoice(:mixed, 7, 32)
    @test C._placed_finer(C.CTSEMRuleChoice(:mixed, C._CONTINUATION_NODES_MAX,
        C._LATTICE_MAX)) === nothing
    # The choice by the estimate's error: under no bar each unit moves to the
    # cheapest rule it is measured on, the first lattice (the refine left it
    # on the second); under any bar every
    # unit's rule is one of its families' and its sets are that rule's.
    Q = _placed_from(laplace, theta)
    @test C._placed_choose!(Q, theta, H; bar=Inf) == length(Q.placed)
    @test all(V -> Q.cont.unit_rules[V] == C.CTSEMRuleChoice(:lattice, 5, C._LATTICE_START),
        Q.placed)
    C._placed_choose!(Q, theta, H; bar=1e-3)
    for V in Q.placed
        c = Q.cont.unit_rules[V]
        @test c.family in (:product, :lattice)
        @test Q.sets[V][1].family === c.family
        @test Q.sets[V][1].count == (c.family === :product ? c.nodes : c.points)
    end
    @test C._placed_choose!(Q, theta, zeros(1, 1)) == 0
    # A lattice unit the refine left unsettled is not tried by the choice, and
    # the run's start doubles its points to the placed most; the others take
    # their choice.
    Q4 = _placed_from(laplace, theta)
    V4 = first(Q4.placed)
    Q4.cont.unit_rules[V4] = C.CTSEMRuleChoice(:lattice, 5, C._LATTICE_MAX)
    Q4.sets[V4] = C._rule_sets(Q4.cont.laplace, V4, Q4.cont.unit_rules[V4])
    Q4.cont.centre_error[V4] = 2 * Q4.cont.draws_se
    @test C._placed_rules!(Q4, theta, H, Inf, (;)).raised == length(Q4.placed)
    @test Q4.cont.unit_rules[V4] == C.CTSEMRuleChoice(:lattice, 5, C._PLACED_LATTICE_MAX)
    @test Q4.sets[V4][1].count == C._PLACED_LATTICE_MAX
    @test isfinite(Q4.cont.centre_error[V4]) && isfinite(Q4.se[V4])
    @test all(V -> V == V4 ||
        Q4.cont.unit_rules[V] == C.CTSEMRuleChoice(:lattice, 5, C._LATTICE_START), Q4.placed)
    # The slope check at the climb's start reads the gradients the choice
    # formed on each unit's rule and the rule that measured it, and reaches
    # what it would evaluating them again.
    Q2 = _placed_from(laplace, theta)
    known = Dict{Int,Tuple{Vector{Float64},Vector{Float64}}}()
    C._placed_choose!(Q2, theta, H; bar=1e-3, known=known)
    @test !isempty(known) && issubset(keys(known), Q2.placed)
    ctsem_laplace_placed_evaluate(Q2, theta; gradient=false)
    kept = C._placed_slope_check(Q2, theta, H; bar=0.0, known=known)
    fresh = C._placed_slope_check(Q2, theta, H; bar=0.0)
    @test kept.sd == fresh.sd
    @test kept.units == fresh.units && kept.doublings == fresh.doublings
    # A unit's choice evaluates each rule once (`_placed_choose_eval!`): a value
    # and then the same rule with its gradient are two evaluations, a repeat of
    # either is none, what it keeps is a fresh evaluation's, and other shifts
    # are another rule.
    Q3 = _placed_from(laplace, theta)
    L3 = Q3.cont.laplace
    V3 = first(Q3.placed)
    th3 = C._laplace_extend(L3, theta)
    Ls3 = C._laplace_popchols(th3, L3.spec)
    dL3 = C._laplace_level_chol_derivatives(th3, L3.spec)
    pos3 = [C._laplace_level_positions(L3.spec, l) for l in eachindex(L3.spec.levels)]
    rule3 = C.CTSEMRuleChoice(:lattice, 5, C._LATTICE_START)
    seen = Dict{Tuple{C.CTSEMRuleChoice,Int},
        Tuple{Bool,Float64,Float64,Union{Nothing,Vector{Float64}}}}()
    before = ctsem_opcounts().choice_points
    ev(alt, grad) = C._placed_choose_eval!(seen, Q3, V3, rule3, alt, grad, th3, Ls3,
        dL3, pos3)
    ev(0, false)
    e2 = ev(0, true)
    @test ev(0, true) === e2 && ev(0, false) === e2
    @test ctsem_opcounts().choice_points - before ==
        2 * round(Int, C._rule_cost(L3, V3, rule3))
    row = zeros(length(th3))
    r = C._placed_unit!(row, Q3, V3, th3, Ls3, dL3, pos3, true;
        sets=C._rule_sets(L3, V3, rule3))
    @test e2[1] && row == e2[4] && r.value == e2[2]
    @test ev(1, false)[2] != e2[2]
end

@testset "the localised Hessian is the difference of the exact gradient" begin
    laplace, values = _fresh_placed_nested()
    theta = collect(Float64, values)
    P = _placed_from(laplace, theta)
    H = ctsem_laplace_placed_hessian(P, theta; step=1e-4)
    @test all(isfinite, H)
    @test H == transpose(H)
    home = deepcopy(P.anchors)
    n = length(theta)
    D = zeros(n, n)
    for t in 1:n
        h = 1e-4 * max(1.0, abs(theta[t]))
        xp = copy(theta); xp[t] += h
        xm = copy(theta); xm[t] -= h
        P.anchors = deepcopy(home); P.cache = nothing; P.value_cache = nothing
        gp = ctsem_laplace_placed_evaluate(P, xp; gradient=true).gradient
        P.anchors = deepcopy(home); P.cache = nothing; P.value_cache = nothing
        gm = ctsem_laplace_placed_evaluate(P, xm; gradient=true).gradient
        D[:, t] .= (gp .- gm) ./ (2h)
    end
    D = (D .+ transpose(D)) ./ 2
    @test all(isapprox.(H, D; rtol=1e-6, atol=1e-8))
end

# Products of a known matrix, the maximised objective's Hessian, for the
# Krylov model's stop.
struct _PlacedTestHVP
    A::Matrix{Float64}
end
ContinuousTimeSEM._ctsem_hvp!(c::_PlacedTestHVP, v::AbstractVector) = c.A * v

@testset "the Krylov model stops once its standard errors settle" begin
    C = ContinuousTimeSEM
    n = 30
    rng = Random.Xoshiro(3)
    X = randn(rng, n, n)
    M = X' * X ./ n + I
    # The curvature differs from the base by a factor of up to three in four
    # directions and by under 0.1% in the rest.
    R = cholesky(Symmetric(M)).L
    V = Matrix(qr(randn(rng, n, n)).Q)
    d = vcat([3.0, 0.4, 2.0, 0.5], 1 .+ 1e-3 .* (rand(rng, n - 4) .- 0.5))
    A = R * V * Diagonal(d) * V' * R'
    A = (A .+ A') ./ 2
    k = C._ctsem_krylov_model(M)
    added = C._ctsem_krylov_extend!(k, _PlacedTestHVP(-A), randn(rng, n); maxadd=n,
        stop=C._KrylovSettled(k, 0.01))
    @test 4 <= added < n
    se(B) = sqrt.(diag(inv(B)))
    @test maximum(abs.(log.(se(C._ctsem_krylov_matrix(k)) ./ se(A)))) < 0.02
    # Every direction taken, the model is the matrix.
    k2 = C._ctsem_krylov_model(M)
    @test C._ctsem_krylov_extend!(k2, _PlacedTestHVP(-A), randn(rng, n); maxadd=n,
        stop=_ -> false) == n
    @test C._ctsem_krylov_matrix(k2) ≈ A rtol=1e-8
end

@testset "the curvature is the Laplace part's Hessian and the placed terms' products" begin
    C = ContinuousTimeSEM
    laplace, values = _fresh_placed_nested()
    theta = collect(Float64, values)
    P = _placed_from(laplace, theta)
    n = length(theta)
    H = ctsem_laplace_placed_hessian(P, theta; step=1e-4)
    home = deepcopy(P.anchors)
    # A product a parameter spans every direction: the Laplace part's Hessian
    # (here the prior's alone, every unit placed) and the forward differences
    # of the placed terms' gradients.
    K = ctsem_laplace_placed_curvature(P, theta; products=n)
    @test K == transpose(K)
    @test maximum(abs, K .- H) <= 1e-3 * maximum(abs, H)
    # Taking them leaves the placed objective's maxima where they were.
    @test maximum(maximum(abs, P.anchors[U] .- home[U]) for U in P.placed) < 1e-8
    # The finish's and the standard errors' curvature stops on the standard
    # errors, which are then within a few times its tolerance of the full
    # Hessian's wherever that has any.
    D = ctsem_hessian(P, theta)
    @test all(isfinite, D) && D == transpose(D)
    F = eigen(Symmetric(-H))
    if all(>(0), F.values)
        se(B) = sqrt.(diag(inv(B)))
        @test maximum(abs.(log.(se(-D) ./ se(-H)))) < 0.05
    end
end

@testset "the curvature's products difference no Laplace term" begin
    C = ContinuousTimeSEM
    # Half the units on rules and the rest on Laplace, the soft blend's upper
    # end 2e-5 under a Laplace unit's smallest curvature eigenvalue: a step of
    # 1e-4 takes that unit's term across the jump in its second derivative,
    # where products of the whole placed gradient were off by 21.8 in the
    # metric of the full Hessian's absolute value.
    theta = [0.1, -2.0, -0.2, 0.05, -0.25, 2.0, 0.0]
    make() = ctsem_laplace_objective(_LAPLACE_NONLINEAR_OBJECTIVE, [1, 2], [5, 6], [7],
        [1.0, 1.0])
    laplace = make()
    ctsem_laplace_evaluate(laplace, theta; gradient=false)
    th = C._laplace_extend(laplace, theta)
    Ls = C._laplace_popchols(th, laplace.spec)
    U = 4
    u = Vector{Float64}(laplace.modes[U])
    M = C._laplace_unit_curvature(laplace, U, th, Ls, u)
    lam = minimum(eigvals(Symmetric(Matrix(C._laplace_block_dense(M,
        laplace.units.blocks[U], length(u))))))
    hi = lam * (1 - 2e-5)
    laplace = make()
    ctsem_set_soft_directions!(laplace, :quadrature; lo=hi - 0.15, hi=hi)
    P = ctsem_laplace_placed(ctsem_laplace_continuation(laplace, theta; tolerance=1e9,
        draws_se=1e9, force=[1, 3, 5]))
    @test P.placed == [1, 3, 5]
    n = length(theta)
    H = ctsem_laplace_placed_hessian(P, theta; step=1e-4)
    K = ctsem_laplace_placed_curvature(P, theta; products=n)
    F = eigen(Symmetric(H))
    W = F.vectors * Diagonal(1 ./ sqrt.(abs.(F.values))) * F.vectors'
    @test opnorm(Symmetric(W * (K .- H) * W)) < 0.05
end

@testset "within an optimisation the anchors move only at accepted points" begin
    C = ContinuousTimeSEM
    laplace, values = _fresh_nonlinear()
    theta = collect(Float64, values)
    P = _placed_from(laplace, theta)
    C._ctsem_anchor_start!(P, theta)
    @test P.running
    v0 = ctsem_laplace_placed_evaluate(P, theta; gradient=false).value
    home = deepcopy(P.anchors)
    far = theta .+ 0.5
    # A trial moves no anchor, so the value at the accepted point does not
    # depend on what was tried after it.
    ctsem_laplace_placed_evaluate(P, far; gradient=false)
    @test P.anchors == home
    P.cache = nothing; P.value_cache = nothing
    @test ctsem_laplace_placed_evaluate(P, theta; gradient=false).value ≈ v0 atol=1e-12
    # An accepted step does.
    ctsem_laplace_placed_evaluate(P, far; gradient=false)
    C._ctsem_anchor_here!(P)
    @test P.anchors != home
    C.ctsem_laplace_clear_anchors!(P)
    @test !P.running
    # Outside a run every evaluation moves them.
    ctsem_laplace_placed_evaluate(P, theta; gradient=false)
    @test maximum(maximum(abs, P.anchors[U] .- home[U]) for U in P.placed) < 1e-8
end

# A loading whose sign the data cannot fix (`_build_placed_sign_objective`,
# laplace_fixtures.jl).
const _PLACED_SIGN_OBJECTIVE = _build_placed_sign_objective()
_fresh_placed_sign() = ctsem_laplace_objective(_PLACED_SIGN_OBJECTIVE, [1], [2], Int[],
    [1.0])

@testset "the refine's search adds a maximum the unit's search missed" begin
    # The loading whose sign the data cannot fix (the fixture above):
    # each unit has a maximum either side, and away from a population mean of
    # zero the unit's search from the origin reaches only the near one. Newton
    # from a point in the far basin finds the other, which goes into the
    # unit's known modes, and the unit's search reaches it from then on. See
    # `_continuation_search!`.
    C = ContinuousTimeSEM
    laplace = _fresh_placed_sign()
    theta = C._laplace_extend(laplace, [1.2, 0.3])
    Ls = C._laplace_popchols(theta, laplace.spec)
    aws = C._laplace_workspace!(laplace, Float64, length(theta))
    U = 1
    C._laplace_solve_unit_mode!(laplace, U, theta, Ls, aws)
    near = copy(laplace.modes[U])
    @test isempty(laplace.alt_modes[U]) && isempty(laplace.known[U])
    # Every maximum Newton reaches from a grid of starts.
    maxima = Vector{Float64}[]
    for s in range(-12.0, 12.0; length=49)
        r = C._laplace_newton_unit_mode(laplace, U, theta, Ls, aws, [s])
        (r.converged && isfinite(r.value)) || continue
        any(m -> abs(m[1] - r.u[1]) < 1e-4, maxima) || push!(maxima, collect(r.u))
    end
    far = maxima[findfirst(m -> abs(m[1] - near[1]) > 1e-2, maxima)]
    @test C._continuation_search!(laplace, U, theta, Ls, aws, [near, far .+ 0.1]) == 1
    @test length(laplace.known[U]) == 1 && abs(laplace.known[U][1][1] - far[1]) < 1e-6
    # Found once, it is not added again.
    @test C._continuation_search!(laplace, U, theta, Ls, aws, [far .- 0.1]) == 0
    C._laplace_solve_unit_mode!(laplace, U, theta, Ls, aws)
    reached = vcat([laplace.modes[U]], laplace.alt_modes[U])
    @test any(m -> abs(m[1] - far[1]) < 1e-6, reached)
    @test any(m -> abs(m[1] - near[1]) < 1e-6, reached)
    # Under a fit's held modes a solve follows them and searches nothing, so
    # the maximum the search finds joins them, until the hold ends.
    laplace = _fresh_placed_sign()
    @test ctsem_laplace_hold_modes!(laplace, [1.2, 0.3], [U], reshape(near, :, 1)) == 1
    try
        C._laplace_solve_unit_mode!(laplace, U, theta, Ls, aws)
        @test abs(laplace.modes[U][1] - near[1]) < 1e-6 && isempty(laplace.alt_modes[U])
        @test C._continuation_search!(laplace, U, theta, Ls, aws, [far .+ 0.1]) == 1
        C._laplace_solve_unit_mode!(laplace, U, theta, Ls, aws)
        @test abs(laplace.modes[U][1] - near[1]) < 1e-6
        @test any(m -> abs(m[1] - far[1]) < 1e-6, laplace.alt_modes[U])
    finally
        ctsem_laplace_release_modes!(laplace)
    end
    @test isempty(laplace.anchors) || isempty(laplace.anchors[U])
end

# The sign fixture with the process starting at a mean of 1.5: the first
# observations then favour one sign of each subject's loading, and Newton from
# the origin reaches the other side's maximum for half of them. The probes
# find the better one. With them off (`ctsem_set_mode_probes!`) no start a
# search takes does, which is the case a run's random starts are for
# (`_LAPLACE_RANDOM_STARTS`). The same data two subjects to a study: without
# a study effect each study is two root blocks, and with one on the loading it
# is a nested unit, each subject's other maximum its block's.
const _PLACED_SIGN_SHIFTED_OBJECTIVE = _build_placed_sign_objective(; t0mean=1.5)
_fresh_placed_sign_shifted() = ctsem_laplace_objective(_PLACED_SIGN_SHIFTED_OBJECTIVE,
    [1], [2], Int[], [1.0])
_fresh_placed_sign_shifted_roots() = ctsem_laplace_objective(
    _PLACED_SIGN_SHIFTED_OBJECTIVE; re_index=[1], sd_index=[2], cor_index=Int[],
    sd_scale=[1.0], level_nre=[1, 0], group=vcat(1:6, [1, 1, 2, 2, 3, 3]),
    level_ngroups=[6, 3])
_fresh_placed_sign_shifted_nested() = ctsem_laplace_objective(
    _PLACED_SIGN_SHIFTED_OBJECTIVE; re_index=[1, 1], sd_index=[2, 3], cor_index=Int[],
    sd_scale=[1.0, 1.0], level_nre=[1, 1], group=vcat(1:6, [1, 1, 2, 2, 3, 3]),
    level_ngroups=[6, 3])

# A run anchored at `x` and its search where it stops, with `starts` random
# starts a unit: the value the run held, what the search did, the value after
# it, and the objective, its anchors still the run's.
function _placed_sign_run_search(make, x; starts::Int)
    C = ContinuousTimeSEM
    previous = ctsem_set_random_starts!(starts)
    try
        laplace = make()
        C._ctsem_anchor_start!(laplace, x)
        held = ctsem_laplace_evaluate(laplace, x; gradient=false).value
        found = C.CTSEMFoundModes()
        taken = C._ctsem_take_search_modes!(laplace, x, found)
        after = ctsem_laplace_evaluate(laplace, x; gradient=false).value
        return (laplace=laplace, held=held, taken=taken, after=after, found=found)
    finally
        ctsem_set_random_starts!(previous)
    end
end

@testset "a run's search where it stops starts each unit from random points about its mode" begin
    C = ContinuousTimeSEM
    x = [0.1, 1.0]
    # With the probes, every unit's two maxima.
    full = ctsem_laplace_evaluate(_fresh_placed_sign_shifted(), x; gradient=false).value
    probes = ctsem_set_mode_probes!(false)
    try
        # Without them, and without random starts, the search is the run's own
        # opening search again and joins nothing: the units Newton from the
        # origin leaves on their lower maximum stay there.
        none = _placed_sign_run_search(_fresh_placed_sign_shifted, x; starts=0)
        @test none.held < full - 1.0
        @test none.taken.units == 0 && isempty(none.found.units)
        @test none.after ≈ none.held atol=1e-10
        # With them every unit's other maximum is joined, and the run holds
        # what the probes find. Many starts, so that the test does not rest on
        # which draws a Julia version's `hash` gives.
        r = _placed_sign_run_search(_fresh_placed_sign_shifted, x; starts=256)
        @test r.held ≈ none.held atol=1e-10
        @test r.taken.units == 6 && r.taken.joined == 6
        @test r.after ≈ full atol=1e-8
        @test r.taken.change ≈ full - r.held atol=1e-8
        @test all(a -> length(a) == 1, r.laplace.alt_anchors)
        @test sort(r.found.units) == 1:6
        @test all(U -> length(r.laplace.known[U]) == 1, 1:6)
        # The starts are the search's alone: none is left for the evaluations
        # after it, and the same search at the point adds nothing.
        @test r.laplace.random_starts == 0
        previous = ctsem_set_random_starts!(256)
        again = try
            C._ctsem_take_search_modes!(r.laplace, x, C.CTSEMFoundModes())
        finally
            ctsem_set_random_starts!(previous)
        end
        @test again.units == 0
        # The number set is a search's; a plain evaluation and a run's opening
        # search take none.
        previous = ctsem_set_random_starts!(256)
        try
            plain = _fresh_placed_sign_shifted()
            @test ctsem_laplace_evaluate(plain, x; gradient=false).value ≈ none.held atol=1e-10
            C._ctsem_anchor_start!(plain, x)
            @test all(isempty, plain.alt_anchors)
            # Nor does a jump's search, which is there to make its named
            # units' terms continuous: a jump at a unit's own mode, off it in
            # its last digits, joins nothing.
            jump = (units=[1], point_units=[1],
                point_values=reshape(plain.anchors[1] .+ 1e-6, :, 1))
            @test !C._ctsem_take_jump_modes!(plain, x, jump, C.CTSEMFoundModes())
            @test all(isempty, plain.alt_anchors)
            C.ctsem_laplace_clear_anchors!(plain)
        finally
            ctsem_set_random_starts!(previous)
        end
        # A search's starts are a function of its point, the unit and the
        # start's number: the same search finds the same maxima, whatever was
        # evaluated before it.
        twice = _placed_sign_run_search(_fresh_placed_sign_shifted, x; starts=3)
        thrice = _placed_sign_run_search(_fresh_placed_sign_shifted, x; starts=3)
        @test twice.found.units == thrice.found.units
        @test twice.found.modes == thrice.found.modes
        @test twice.laplace.random_stream == thrice.laplace.random_stream != 0
        other = _placed_sign_run_search(_fresh_placed_sign_shifted, x .+ 1e-9; starts=3)
        @test other.laplace.random_stream != twice.laplace.random_stream
        laplace = twice.laplace
        laplace.random_starts = 3
        s = C._laplace_random_starts(laplace, 2, [0.5])
        @test length(s) == 3 && s == C._laplace_random_starts(laplace, 2, [0.5])
        @test s != C._laplace_random_starts(laplace, 3, [0.5])
        # About the unit's mode: another mode moves every start with it.
        @test C._laplace_random_starts(laplace, 2, [1.5]) ≈ [v .+ 1.0 for v in s]
        laplace.random_stream += 1
        @test s != C._laplace_random_starts(laplace, 2, [0.5])
        laplace.random_starts = 0
        @test isempty(C._laplace_random_starts(laplace, 2, [0.5]))
    finally
        ctsem_set_mode_probes!(probes)
    end
    @test_throws ArgumentError ctsem_set_random_starts!(-1)
end

@testset "a run's random starts reach the maxima of a unit's blocks" begin
    C = ContinuousTimeSEM
    probes = ctsem_set_mode_probes!(true)
    full_roots = ctsem_laplace_evaluate(_fresh_placed_sign_shifted_roots(), [0.1, 1.0];
        gradient=false).value
    full_nested = ctsem_laplace_evaluate(_fresh_placed_sign_shifted_nested(),
        [0.1, 2.0, 0.3]; gradient=false).value
    ctsem_set_mode_probes!(false)
    try
        # Two root blocks to a unit: a start moves both subjects at once, and
        # the unit's maxima are the combinations it reaches.
        none = _placed_sign_run_search(_fresh_placed_sign_shifted_roots, [0.1, 1.0];
            starts=0)
        @test none.taken.units == 0 && none.held < full_roots - 1.0
        r = _placed_sign_run_search(_fresh_placed_sign_shifted_roots, [0.1, 1.0];
            starts=256)
        @test r.taken.units == 3
        @test r.after ≈ full_roots atol=1e-8
        @test r.taken.change ≈ full_roots - r.held atol=1e-8
        # A nested unit, a study's effect above its two subjects': the maximum
        # a start reaches is handed to the blocks it differs in as their own
        # (`_laplace_block_project!`), each subject's other maximum given the
        # rest, as the probes find them a block at a time.
        none = _placed_sign_run_search(_fresh_placed_sign_shifted_nested,
            [0.1, 2.0, 0.3]; starts=0)
        @test none.taken.units == 0 && none.held < full_nested - 1.0
        @test all(isempty, none.laplace.block_anchors)
        r = _placed_sign_run_search(_fresh_placed_sign_shifted_nested, [0.1, 2.0, 0.3];
            starts=256)
        @test r.taken.units == 3
        @test all(a -> length(a) == 2, r.laplace.block_anchors)
        @test r.after ≈ full_nested atol=1e-6
        @test r.taken.change ≈ r.after - r.held atol=1e-8
    finally
        ctsem_set_mode_probes!(probes)
    end
end

@testset "a Hessian's points take no start their centre did not" begin
    # The sign fixture: each unit has a maximum either side. Under a fit's
    # held modes the objective is the held maxima's term, and its Hessian
    # that term's: the held gradient differenced. A unit's known mode is a
    # start for a search, which a hold does not make, and a Hessian's points
    # start from the centre's modes and follow them
    # (`_laplace_solve_unit_mode!`). Run from the known modes as well, as
    # they were, each point's solve reached the other maximum and preferred
    # it, and the Hessian was the other maxima's.
    C = ContinuousTimeSEM
    values = [1.2, 0.3]
    laplace = _fresh_placed_sign()
    theta = C._laplace_extend(laplace, values)
    Ls = C._laplace_popchols(theta, laplace.spec)
    aws = C._laplace_workspace!(laplace, Float64, length(theta))
    NU = length(laplace.units.members)
    near = Vector{Float64}[]
    far = Vector{Float64}[]
    for U in 1:NU
        C._laplace_solve_unit_mode!(laplace, U, theta, Ls, aws)
        push!(near, copy(laplace.modes[U]))
        r = C._laplace_newton_unit_mode(laplace, U, theta, Ls, aws, [-4.5])
        @test r.converged && r.u[1] < near[U][1] - 1.0
        push!(far, collect(Float64, r.u))
    end
    function held(modes, known)
        lap = _fresh_placed_sign()
        for U in 1:NU, m in known[U]
            push!(lap.known[U], copy(m))
        end
        @test ctsem_laplace_hold_modes!(lap, values, collect(1:NU),
            reduce(hcat, modes)) == NU
        try
            H = ctsem_laplace_hessian(lap, values)
            at = deepcopy(lap.modes)
            others = sum(length, lap.alt_modes)
            # The held term's gradient at each column's two points.
            D = zeros(2, 2)
            for j in 1:2
                h = 1e-4 * max(1.0, abs(values[j]))
                up = copy(values); up[j] += h
                down = copy(values); down[j] -= h
                D[:, j] = (ctsem_laplace_evaluate(lap, up; gradient=true).gradient .-
                    ctsem_laplace_evaluate(lap, down; gradient=true).gradient) ./ (2h)
            end
            return (H=H, D=(D .+ D') ./ 2, modes=at, others=others)
        finally
            ctsem_laplace_release_modes!(lap)
        end
    end
    none = [Vector{Float64}[] for _ in 1:NU]
    alone = held(far, none)
    known = held(far, [[near[U]] for U in 1:NU])
    other = held(near, none)
    scale = maximum(abs, alone.D)
    # The two sides' terms curve differently, so taking the other shows.
    @test maximum(abs, alone.D .- other.D) > 0.1 * scale
    for r in (alone, known, other)
        @test maximum(abs, r.H .- r.D) <= 1e-6 * scale
        @test r.others == 0
    end
    @test maximum(abs, known.H .- alone.H) <= 1e-9 * scale
    @test all(U -> abs(known.modes[U][1] - far[U][1]) < 1e-6, 1:NU)
end

@testset "a unit's maxima share its term by rank" begin
    C = ContinuousTimeSEM
    # The best at full weight takes the whole term, whatever lies below it.
    s = C._laplace_mode_shares([1.0, 1.0, 0.4], [0.0, -1.17, -3.0])
    @test s.pi == [1.0, 0.0, 0.0]
    # What no fade claims is shared in proportion to the claims, so a maximum
    # whose fade is zero holds nothing and losing it leaves the term where it
    # was. The affect pilot's nostable fit, unit 145: the best by term at a
    # fold (fade 0) beside two maxima a shallow valley parts. Left with the
    # best, the remainder 0.23 moved 0.155 nats when the solve lost it.
    t = [-612.55356, -611.87553, -612.69286]
    f = [0.5697, 0.0, 0.4747]
    s = C._laplace_mode_shares(f, t)
    @test s.pi[2] == 0 && sum(s.pi) ≈ 1
    lost = C._laplace_mode_shares(f[[1, 3]], t[[1, 3]])
    @test sum(s.pi .* t) ≈ sum(lost.pi .* t[[1, 3]]) atol=1e-12
    # Nothing claimed: the best takes the term.
    s = C._laplace_mode_shares([0.0, 0.0], [-10.825, -11.158])
    @test s.pi == [1.0, 0.0] && s.claimed == 0
    @test C._laplace_mode_shares([0.3], [0.0]).pi == [1.0]
    # A faded one hands the rest down the ranking, and where the values ranked
    # are the values combined, a tie in the ranking moves nothing.
    combine(f, t, a) = sum(C._laplace_mode_shares(f, t).pi .* a)
    f = [0.3, 0.6, 0.8]
    up = [1.0 + 1e-9, 1.0, -2.0]
    down = [1.0 - 1e-9, 1.0, -2.0]
    @test combine(f, up, up) ≈ combine(f, down, down) atol=1e-8
    # The fades' coefficients are `f_k dA/df_k`, the combination's derivative
    # in each fade on its own scale.
    rng = Random.Xoshiro(3)
    worst = 0.0
    for trial in 1:200
        K = rand(rng, 2:5)
        t = randn(rng, K)
        a = randn(rng, K)
        f = rand(rng, K)
        rand(rng) < 0.3 && (f[rand(rng, 1:K)] = 1.0)
        A = combine(f, t, a)
        c = C._laplace_mode_fade_coefficients(C._laplace_mode_shares(f, t), f, a, A)
        for k in 1:K
            0 < f[k] < 1 || continue
            fp = copy(f); fp[k] += 1e-6
            fm = copy(f); fm[k] -= 1e-6
            d = (combine(fp, t, a) - combine(fm, t, a)) / 2e-6
            worst = max(worst, abs(f[k] * d - c[k]))
        end
    end
    @test worst < 1e-8
end

@testset "a valley between two maxima is the segment's minimum" begin
    C = ContinuousTimeSEM
    # Read off the lowest of seven points, the valley was a minimum of seven
    # smooth functions and bent where two crossed: as the minimum moves from
    # 3/4 towards 7/8 the lowest point switches at 13/16, and a maximum's fade
    # and share bent there (the affect pilot's certification stalled on one).
    # Refined between the lowest point's neighbours, it is the segment's
    # minimum wherever that lies.
    for m in (0.70, 0.8124, 0.8126, 0.86)
        h = t -> -1 + 3 * (t - m)^2 - (t - m)^3
        lo, i0 = findmin([h(i / 8) for i in 1:7])
        r = C._laplace_segment_min(h, (i0 - 1) / 8, i0 / 8, (i0 + 1) / 8, lo)
        @test abs(r.t - m) < 1e-7
        @test r.value ≈ -1 atol=1e-13
    end
    # Two dips, the shallower on a point and the deeper midway between two:
    # the lowest point is in the shallower, and refined there alone the
    # valley would jump to the deeper's minimum once one of its points went
    # lower. Every dip is refined, and the valley is the deeper's minimum.
    dips = t -> -0.05 * exp(-(t - 0.3125)^2 / 0.0072) - 0.035 * exp(-(t - 0.75)^2 / 0.0072)
    @test argmin([dips(i / 8) for i in 1:7]) == 6
    v = C._laplace_segment_valley(dips, dips(0.0), dips(1.0))
    @test v.value ≈ -0.05 atol=1e-9
    @test abs(v.t - 0.3125) < 1e-3
end

# A unit's log integral by a dense grid, the reference a rule is measured
# against: each of its root blocks one effect wide, integrated on its own.
function _placed_dense_unit(laplace, values, U; lo=-25.0, hi=25.0, n=50001)
    C = ContinuousTimeSEM
    theta = C._laplace_extend(laplace, collect(Float64, values))
    Ls = C._laplace_popchols(theta, laplace.spec)
    aws = C._laplace_workspace!(laplace, Float64, length(theta))
    units = laplace.units
    xs = range(lo, hi; length=n)
    total = 0.0
    for block in units.blocks[U]
        @assert block.size == 1 && isempty(block.ancestors)
        t = map(xs) do x
            u = zeros(units.dims[U])
            u[block.offset + 1] = x
            h = 0.0
            for m in block.members
                h += C._laplace_member_loglik(aws, laplace.objective.subject_objectives[
                    units.members[U][m]], C._laplace_member_values(theta, laplace.spec,
                    Ls, u, units.offsets[U][m]))
            end
            h - x^2 / 2
        end
        peak = maximum(t)
        total += peak + log(sum(exp.(t .- peak)) * step(xs)) - log(2 * pi) / 2
    end
    return total
end

# A refined run on the shifted sign fixture, every unit on a rule, anchored at
# `x`, and its search where it stops with `starts` random starts a unit, after
# evaluations at the points `before`: the value the run held, what the search
# did, the value after it, and the objective.
function _placed_sign_refined_search(make, x; starts::Int, before=Vector{Float64}[])
    C = ContinuousTimeSEM
    previous = ctsem_set_random_starts!(starts)
    try
        laplace = make()
        P = _placed_from(laplace, C._laplace_extend(laplace, x))
        C._ctsem_anchor_start!(P, x)
        for b in before
            ctsem_laplace_placed_evaluate(P, b; gradient=false)
        end
        held = ctsem_laplace_placed_evaluate(P, x; gradient=false).value
        found = C.CTSEMFoundModes()
        taken = C._ctsem_take_search_modes!(P, x, found)
        after = ctsem_laplace_placed_evaluate(P, x; gradient=false).value
        return (P=P, held=held, taken=taken, after=after, found=found)
    finally
        ctsem_set_random_starts!(previous)
    end
end

@testset "a refined run's search where it stops starts its placed units from random points" begin
    # The flagged units are the ones furthest from Gaussian, where a second
    # maximum is likeliest; the placed objective's search where a run stops
    # takes the Laplace route's random starts for them
    # (`_laplace_with_random_starts`). With the probes off no other start
    # reaches a unit's other maximum. One unit a subject, two root blocks a
    # unit, and a study's effect above its subjects'.
    C = ContinuousTimeSEM
    cases = (("one level", _fresh_placed_sign_shifted, [0.1, 1.0]),
             ("two root blocks", _fresh_placed_sign_shifted_roots, [0.1, 1.0]),
             ("nested", _fresh_placed_sign_shifted_nested, [0.1, 2.0, 0.3]))
    probes = ctsem_set_mode_probes!(false)
    try
        for (label, make, x) in cases
            none = _placed_sign_refined_search(make, x; starts=0)
            @test (label, none.taken.units) == (label, 0)
            # Many starts, so that the test does not rest on which draws a
            # Julia version's `hash` gives.
            r = _placed_sign_refined_search(make, x; starts=256)
            placed = r.P.placed
            @test (label, isapprox(r.held, none.held; atol=1e-10)) == (label, true)
            @test (label, r.taken.units) == (label, length(placed))
            @test (label, r.after > none.held + 2.0) == (label, true)
            @test (label, isapprox(r.taken.change, r.after - r.held; atol=1e-8)) ==
                (label, true)
            # With the maxima found, a unit's rules hold its integral, as a
            # dense grid gives it: within the screened rules' own error, where
            # the run without them is nats short. A nested unit's leaves are
            # placed about one conditional mode given the root's node, so the
            # subjects' other maxima are not all reached there, and the grid
            # (`_placed_dense_unit`) takes root blocks only.
            if label != "nested"
                dense = sum(_placed_dense_unit(make(), x, U) for U in placed)
                @test (label, none.held < dense - 1.0, abs(r.after - dense) < 0.1) ==
                    (label, true, true)
            end
            # What the search found is kept as known modes, for every later
            # objective built for the fit.
            @test (label, !isempty(r.found.units),
                all(U -> !isempty(r.P.cont.laplace.known[U]), placed)) ==
                (label, true, true)
            # The starts are the search's alone: none is left for the
            # evaluations after it, and the same search there adds nothing.
            @test (label, r.P.cont.laplace.random_starts) == (label, 0)
            previous = ctsem_set_random_starts!(256)
            again = try
                C._ctsem_take_search_modes!(r.P, x, C.CTSEMFoundModes())
            finally
                ctsem_set_random_starts!(previous)
            end
            @test (label, again.units) == (label, 0)
            # The run's opening search takes none.
            previous = ctsem_set_random_starts!(256)
            opened = try
                laplace = make()
                P = _placed_from(laplace, C._laplace_extend(laplace, x))
                C._ctsem_anchor_start!(P, x)
                v = ctsem_laplace_placed_evaluate(P, x; gradient=false).value
                C.ctsem_laplace_clear_anchors!(P)
                v
            finally
                ctsem_set_random_starts!(previous)
            end
            @test (label, isapprox(opened, none.held; atol=1e-10)) == (label, true)
            # A search's starts are a function of its point, the unit and the
            # start's number: at a few starts, the same search finds the same
            # maxima whatever was evaluated before it.
            once = _placed_sign_refined_search(make, x; starts=3)
            other = _placed_sign_refined_search(make, x; starts=3,
                before=[x .+ 0.3, x .- 0.2])
            @test (label, once.found.units, once.found.modes) ==
                (label, other.found.units, other.found.modes)
            @test (label, isapprox(once.after, other.after; atol=1e-10)) == (label, true)
        end
    finally
        ctsem_set_mode_probes!(probes)
    end
end

@testset "a refined climb returns the maxima every one of its runs found" begin
    # What the searches put in the known modes comes back to the fit, which
    # keeps it (`.ctLaplacePlacedRefine()`): every run's, not the last's. The
    # sign fixture with a prior: without one the climb takes the loading's
    # spread to zero, where no unit has a second maximum to find; from here it
    # ends where each unit has two.
    C = ContinuousTimeSEM
    probes = ctsem_set_mode_probes!(false)
    previous = ctsem_set_random_starts!(256)
    try
        laplace = ctsem_laplace_objective(_build_placed_sign_objective(; prior=1.0),
            [1], [2], Int[], [1.0])
        x = [0.1, 1.0]
        P = _placed_from(laplace, C._laplace_extend(laplace, x))
        @test all(isempty, laplace.known)
        res = ctsem_laplace_placed_optimize(P, x)
        units = res.found_mode_units
        @test !isempty(units) && all(U -> U in P.placed, units)
        @test length(units) == sum(length, laplace.known) == size(res.found_mode_values, 2)
        @test all(j -> any(m -> m == res.found_mode_values[1:length(m), j],
            laplace.known[units[j]]), eachindex(units))
    finally
        ctsem_set_random_starts!(previous)
        ctsem_set_mode_probes!(probes)
    end
end

@testset "a unit with two maxima shares its integrand between their rules" begin
    # Each maximum's rule integrates the share its Laplace approximation
    # claims, and the shares sum to the unit's integral: mirror images at a
    # population mean of zero, and away from it, where the far maximum is
    # lower. The gradient is the value's. The far maximum is followed from
    # there, as an optimisation follows it: a search started out here does not
    # reach it.
    laplace = _fresh_placed_sign()
    P = _placed_from(laplace, [0.0, 0.3])
    @test all(U -> length(P.alt_anchors[U]) == 1, P.placed)
    for (i, m) in enumerate(range(0.0, 1.2; length=13))
        v = ctsem_laplace_placed_evaluate(P, [m, 0.3]; gradient=false)
        i in (1, 5, 13) || continue
        @test all(U -> length(P.alt_modes[U]) == 1 && P.live[U] == 2, P.placed)
        reference = Float64[_placed_dense_unit(laplace, [m, 0.3], U) for U in P.placed]
        @test v.unit_loglik[P.placed] ≈ reference atol=2e-3
        i == 1 && continue
        r = ctsem_laplace_placed_check(P, [m, 0.3]; step=1e-6)
        @test all(isfinite, r.gradient)
        @test r.gradient ≈ r.differences rtol=1e-5 atol=1e-6
    end
    # Along the mean the maximum on the far side falls away and is dropped
    # (here past `_LAPLACE_MODE_SPAN` below the near one): the term has no
    # step where it goes, and the gradient is the value's on both sides.
    # Followed from one point to the next, as an optimisation's accepted
    # points follow them.
    P = _placed_from(_fresh_placed_sign(), [0.0, 0.3])
    grid = collect(range(0.0, 3.0; length=301))
    h = step(range(0.0, 3.0; length=301))
    value = Float64[]
    live = Int[]
    for m in grid
        push!(value, ctsem_laplace_placed_evaluate(P, [m, 0.3]; gradient=false).value)
        push!(live, sum(U -> 1 + length(P.alt_modes[U]), P.placed))
    end
    @test live[1] == 2 * length(P.placed)
    @test live[end] < live[1]
    d2 = abs.(diff(diff(value)))
    @test maximum(d2) < 50 * h^2 * (1 + maximum(abs, diff(value)) / h)
    for m in (grid[findfirst(<(live[1]), live)] - h, grid[findfirst(<(live[1]), live)])
        Q = _placed_from(_fresh_placed_sign(), [m, 0.3])
        r = ctsem_laplace_placed_check(Q, [m, 0.3]; step=1e-7)
        @test r.gradient ≈ r.differences rtol=1e-4 atol=1e-5
    end
end

# The sign fixture's subjects two to a study, the study with no effects: each
# study a unit whose two root blocks are its subjects.
_fresh_placed_sign_roots() = ctsem_laplace_objective(_PLACED_SIGN_OBJECTIVE;
    re_index=[1], sd_index=[2], cor_index=Int[], sd_scale=[1.0], level_nre=[1, 0],
    group=vcat(1:6, [1, 1, 2, 2, 3, 3]), level_ngroups=[6, 3])

@testset "a unit of several roots shares each root's integrand between its maxima" begin
    # A unit's second maximum flips one subject's sign and leaves the other
    # where it was, so the two maxima's rules coincide at the other subject
    # and the shares are taken root by root (`_placed_at_maxima!`). The term
    # reaches the dense integral as the far basins fall away, and the
    # gradient is the value's.
    laplace = _fresh_placed_sign_roots()
    P = _placed_from(laplace, [0.0, 0.3])
    two = Int[U for U in P.placed if length(P.alt_anchors[U]) == 1]
    @test length(two) >= 1
    for m in (0.3, 0.6, 1.2)
        v = ctsem_laplace_placed_evaluate(P, [m, 0.3]; gradient=false)
        @test all(U -> P.live[U] == 2, two)
        if m > 0.5
            reference = Float64[_placed_dense_unit(laplace, [m, 0.3], U) for U in two]
            @test v.unit_loglik[two] ≈ reference atol=5e-3
        end
        r = ctsem_laplace_placed_check(P, [m, 0.3]; step=1e-6)
        @test r.gradient ≈ r.differences rtol=1e-5 atol=1e-6
    end
end
