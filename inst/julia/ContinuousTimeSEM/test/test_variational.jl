using ForwardDiff, LinearAlgebra, Random, Statistics

# The variational objective (`variational.jl`): each unit's effects integrated
# by a lower bound, its approximation fitted at every evaluation.
#
# What has to hold, each checked on its own:
#
#  1. On a Gaussian integrand the Gaussian family's bound is the integral,
#     which Laplace gives exactly there -- on units of one block, of subjects
#     in studies and of three levels. The tree family is exact there with
#     parameters linear in the members, not quadratic in the coordinates.
#  2. The shaped family's log Jacobian is log |det du/dz| of its own map, its
#     hand-written second derivatives are the generic map's, and its entropy
#     on its own rule is the nodes' on a rule fine enough to settle it.
#  3. The gradient is the derivative of the value (the envelope theorem), on
#     non-Gaussian integrands: one effect a subject, and subjects in studies.
#  4. On a non-Gaussian integrand the bound lies below the integral, which
#     brute-force quadrature gives.
#  5. The family chosen by need, and an optimisation, its value after the run
#     the run's.

isdefined(@__MODULE__, :_LAPLACE_LINEAR_OBJECTIVE) ||
    include(joinpath(@__DIR__, "laplace_fixtures.jl"))

const _VF = ContinuousTimeSEM

# Subjects nested in two studies on the nonlinear objective (as test_placed.jl's
# `_fresh_placed_nested`): a T0MEANS effect a subject, a MANIFESTMEANS effect a
# study.
_vf_nested_nonlinear() = (ctsem_laplace_objective(_LAPLACE_NONLINEAR_OBJECTIVE;
    re_index=[1, 4], sd_index=[5, 6], cor_index=Int[], sd_scale=[1.0, 1.0],
    level_nre=[1, 1], group=vcat(1:5, [1, 1, 2, 2, 2]), level_ngroups=[5, 2]),
    [0.1, 0.4, -0.2, 0.05, -0.25, -0.1])

# Three levels with every effect a mean's (the fixtures' `_fresh_threelevel`
# puts the region's on the drift, through a nonlinear transform): subjects'
# T0MEANS and CINT, studies' and regions' MANIFESTMEANS.
_vf_threelevel_gauss() = (ctsem_laplace_objective(_LAPLACE_LINEAR_OBJECTIVE;
    re_index=[1, 2, 5, 5], sd_index=[6, 7, 9, 10], cor_index=[8],
    sd_scale=[1.0, 1.0, 1.0, 1.0], level_nre=[2, 1, 1],
    group=vcat(1:6, _THREELEVEL_STUDY, _THREELEVEL_REGION), level_ngroups=[6, 3, 2]),
    [0.2, -0.1, 0.3, -0.2, 0.05, -0.3, -0.15, 0.4, -0.25, 0.1])

@testset "variational objective" begin
    @testset "Gaussian integrand: the bound is the integral" begin
        for fresh in (_fresh_linear, _fresh_twolevel, _vf_threelevel_gauss)
            laplace, values = fresh()
            exact = ctsem_laplace_evaluate(laplace, values; gradient=false)
            V = ctsem_variational(laplace; family="gauss", tol=1e-12)
            r = _VF.ctsem_variational_evaluate(V, values)
            @test r.converged
            @test r.unit_loglik ≈ exact.unit_loglik atol = 1e-8
        end
        # A skewed or bending family on a Gaussian integrand stays at zero
        # shape up to its rule's error.
        laplace, values = _fresh_linear()
        exact = ctsem_laplace_evaluate(laplace, values; gradient=false)
        for family in ("skew", "bend")
            V = ctsem_variational(laplace; family=family, tol=1e-12)
            r = _VF.ctsem_variational_evaluate(V, values)
            @test r.converged
            @test maximum(abs.(r.unit_loglik .- exact.unit_loglik)) < 0.003
        end
    end

    @testset "the tree family's parameters are linear in the members" begin
        for fresh in (_fresh_twolevel, _fresh_threelevel)
            laplace, _ = fresh()
            V = ctsem_variational(laplace; family="gauss")
            for (U, lay) in enumerate(V.layouts)
                blocks = laplace.units.blocks[U]
                want = sum(b.size * (b.size + 3) ÷ 2 +
                           b.size * sum((blocks[a].size for a in b.ancestors); init=0)
                           for b in blocks; init=0)
                @test lay.p == want
                @test length(lay.pblocks) == length(blocks)
                # Each member's term reads its own chain's parameters alone.
                for mem in lay.members
                    mine = [b for b in eachindex(blocks) if mem.member in blocks[b].members]
                    @test all(q -> lay.pblock[q] in mine, mem.plist)
                    @test length(mem.chain) == sum(blocks[b].size for b in mine)
                end
            end
        end
    end

    @testset "shaped family: log Jacobian, second derivatives, entropy" begin
        rng = Random.Xoshiro(3)
        for (d, skew, bend) in ((1, true, false), (2, true, false), (2, true, true),
            (3, true, true), (3, false, true))
            f = _VF.CTSEMVFamily(d, skew; bend=bend)
            lam = 0.3 .* randn(rng, f.p)
            Z = randn(rng, d, 5)
            nd = _VF._vf_nodes(f, lam, Z)
            for k in 1:5
                z = Z[:, k]
                Jz = ForwardDiff.jacobian(zz -> _VF._vf_map_generic(f, lam, zz)[1], z)
                @test nd.lj[k] ≈ logabsdet(Jz)[1] atol = 1e-10
                u, l = _VF._vf_map_generic(f, lam, z)
                @test nd.U[:, k] ≈ u atol = 1e-12
                @test nd.J[k] ≈ ForwardDiff.jacobian(_VF._VFMapAt(f, z), lam) atol = 1e-10
            end
            Zf, wf = _VF._vf_rule_product(d, d == 1 ? 200 : d == 2 ? 100 : 30)
            @test _VF._vf_entropy(f, lam) ≈
                  dot(wf, _VF._vf_nodes(f, lam, Zf; jacobian=false).lj) atol = 2e-5
            if skew && !bend
                r = randn(rng, d)
                H = zeros(f.p, f.p)
                _VF._vf_second!(H, 1.0, f, lam, _VF._vf_L(f, lam), Z[:, 1], r)
                @test (H .+ transpose(H)) ./ 2 ≈
                      ForwardDiff.hessian(_VF._VFUAt(f, Z[:, 1], r), lam) atol = 1e-8
            end
        end
    end

    @testset "the gradient is the value's" begin
        for (fresh, family) in ((_fresh_nonlinear, "auto"), (_fresh_nonlinear, "gauss"),
            (_vf_nested_nonlinear, "auto"))
            laplace, values = fresh()
            V = ctsem_variational(laplace; family=family, tol=1e-14)
            r = _VF.ctsem_variational_evaluate(V, values)
            @test r.converged
            h = 1e-4
            for j in eachindex(values)
                up = copy(values)
                up[j] += h
                dn = copy(values)
                dn[j] -= h
                fd = (_VF.ctsem_variational_evaluate(V, up; gradient=false).value -
                      _VF.ctsem_variational_evaluate(V, dn; gradient=false).value) / (2h)
                @test r.gradient[j] ≈ fd rtol = 1e-4 atol = 1e-6
            end
        end
    end

    @testset "below the integral" begin
        laplace, values = _fresh_nonlinear()
        V = ctsem_variational(laplace)
        r = _VF.ctsem_variational_evaluate(V, values)
        z, w = _VF._vf_gh(80)
        for U in eachindex(laplace.units.members)
            a = [log(w[k]) + _unit_loglik(laplace, U, values, [z[k]]) for k in eachindex(z)]
            pk = maximum(a)
            exact = pk + log(sum(exp.(a .- pk)))
            @test r.unit_loglik[U] <= exact + 1e-4
            # A skewed approximation of one effect leaves little of the integral.
            @test exact - r.unit_loglik[U] < 0.01
        end
    end

    @testset "the family chosen by need" begin
        # One block of two coordinates: started Gaussian, tried with the
        # bending family where a run stops. On a Gaussian integrand bending
        # gains nothing, so no unit switches and each stays a candidate; on a
        # non-Gaussian one the bound cannot fall.
        laplace, values = _fresh_linear()
        V = ctsem_variational(laplace)
        @test all(V.pending) && all(l -> l.shaped === nothing, V.layouts)
        _VF.ctsem_variational_evaluate(V, values)
        c = ctsem_variational_choose!(V, values)
        @test c.units == 0 && all(V.pending)
        # The nonlinear fixture with effects on T0MEANS and MANIFESTMEANS:
        # raw 1-4 the model, 5-6 the scales, 7 their correlation.
        laplace2 = ctsem_laplace_objective(_LAPLACE_NONLINEAR_OBJECTIVE, [1, 4], [5, 6], [7],
            [1.0, 1.0])
        values2 = [0.1, 0.4, -0.2, 0.05, -0.25, -0.4, 0.2]
        V2 = ctsem_variational(laplace2; need=0.0)
        r2 = _VF.ctsem_variational_evaluate(V2, values2)
        c2 = ctsem_variational_choose!(V2, values2)
        r3 = _VF.ctsem_variational_evaluate(V2, values2)
        @test c2.units == count(l -> l.shaped !== nothing && l.shaped.bend, V2.layouts)
        @test r3.value >= r2.value - 1e-8
        @test r3.value ≈ r2.value + c2.change atol = 1e-6
        ctsem_variational_reset!(V2)
        @test all(V2.pending) && all(l -> l.shaped === nothing, V2.layouts)
        # A nested unit's family is the tree's and is not tried.
        V3 = ctsem_variational(_vf_nested_nonlinear()[1])
        @test !any(V3.pending)
    end

    @testset "where a run stops a unit takes another maximum's approximation where it bounds higher" begin
        # The sign fixture with the process starting at a mean of 1.5: each
        # subject's loading effect has a maximum either side, and with the
        # probes off Newton from the origin reaches the lower one for half of
        # them, where a unit's first approximation is then the Laplace
        # approximation. The search where a run stops finds the other with
        # its random starts, and the approximation solved from it bounds
        # higher. One unit a subject, two root blocks a unit, and a study's
        # effect above its subjects'.
        shifted = _build_placed_sign_objective(; t0mean=1.5)
        group = vcat(1:6, [1, 1, 2, 2, 3, 3])
        cases = (
            ("one level", () -> ctsem_laplace_objective(shifted, [1], [2], Int[], [1.0]),
                [0.1, 1.0]),
            ("two root blocks", () -> ctsem_laplace_objective(shifted; re_index=[1],
                sd_index=[2], cor_index=Int[], sd_scale=[1.0], level_nre=[1, 0],
                group=group, level_ngroups=[6, 3]), [0.1, 1.0]),
            ("nested", () -> ctsem_laplace_objective(shifted; re_index=[1, 1],
                sd_index=[2, 3], cor_index=Int[], sd_scale=[1.0, 1.0], level_nre=[1, 1],
                group=group, level_ngroups=[6, 3]), [0.1, 2.0, 0.3]))
        # With the probes each unit starts at its best maximum.
        probes = ctsem_set_mode_probes!(true)
        best = Dict(label => _VF.ctsem_variational_evaluate(ctsem_variational(make()), x;
            gradient=false).value for (label, make, x) in cases)
        ctsem_set_mode_probes!(false)
        # Many starts, so that the test does not rest on which draws a Julia
        # version's `hash` gives.
        previous = ctsem_set_random_starts!(256)
        try
            for (label, make, x) in cases
                V = ctsem_variational(make())
                before = _VF.ctsem_variational_evaluate(V, x; gradient=false).value
                @test (label, before < best[label] - 1.0) == (label, true)
                found = _VF.CTSEMFoundModes()
                c = _VF._ctsem_take_search_modes!(V, x, found)
                after = _VF.ctsem_variational_evaluate(V, x; gradient=false).value
                @test (label, c.maxima > 0, c.units >= c.maxima) == (label, true, true)
                @test (label, isapprox(after, before + c.change; atol=1e-5)) == (label, true)
                @test (label, isapprox(after, best[label]; atol=1e-5)) == (label, true)
                # Every maximum of a unit with more than one is kept as a known
                # mode, for the random-effects check and later objectives.
                @test (label, !isempty(found.units),
                    length(found.units) == sum(length, V.laplace.known)) ==
                    (label, true, true)
                # The starts are the search's alone, and the search again
                # takes nothing.
                @test (label, V.laplace.random_starts) == (label, 0)
                again = _VF._ctsem_take_search_modes!(V, x, _VF.CTSEMFoundModes())
                @test (label, again.maxima) == (label, 0)
                # Whatever was evaluated before it, the search ends at the
                # same bound.
                W = ctsem_variational(make())
                _VF.ctsem_variational_evaluate(W, x .+ 0.2; gradient=false)
                _VF.ctsem_variational_evaluate(W, x; gradient=false)
                _VF._ctsem_take_search_modes!(W, x, _VF.CTSEMFoundModes())
                @test (label, isapprox(_VF.ctsem_variational_evaluate(W, x;
                    gradient=false).value, after; atol=1e-5)) == (label, true)
            end
        finally
            ctsem_set_random_starts!(previous)
            ctsem_set_mode_probes!(probes)
        end
    end

    @testset "the Hessian is the solved bound's" begin
        # The implicit Hessian against differences of gradients solved to the
        # last bit, where no unit's approximation stays fixed at the points; at
        # the fixtures' values, since the formula holds wherever each unit's
        # approximation is at its optimum. Then the solves started from the
        # accepted approximation moved by the Hessian's derivative reach the
        # same optimum as solves from the accepted approximation alone.
        laplace2 = ctsem_laplace_objective(_LAPLACE_NONLINEAR_OBJECTIVE, [1, 4], [5, 6], [7],
            [1.0, 1.0])
        values2 = [0.1, 0.4, -0.2, 0.05, -0.25, -0.4, 0.2]
        for (laplace, values, family) in ((_fresh_nonlinear()..., "auto"),
            (_vf_nested_nonlinear()..., "auto"), (laplace2, values2, "gauss"),
            (laplace2, values2, "bend"))
            V = ctsem_variational(laplace; family=family, tol=1e-14)
            _VF.ctsem_variational_evaluate(V, values)
            Hd = _VF.ctsem_hessian(V, values; method=:differenced)
            Hi = _VF.ctsem_hessian(V, values)
            @test Hi ≈ Hd rtol = 1e-4 atol = 1e-5
            @test V.dlam !== nothing
            moved = values .+ 0.05 .* (-1) .^ (1:length(values))
            rp = _VF.ctsem_variational_evaluate(V, moved; gradient=false)
            W = ctsem_variational(laplace; family=family, tol=1e-14)
            _VF.ctsem_variational_evaluate(W, values)
            ra = _VF.ctsem_variational_evaluate(W, moved; gradient=false)
            @test rp.unit_loglik ≈ ra.unit_loglik atol = 1e-8
        end
    end

    @testset "the probe's screen samples the units' bounds" begin
        # A coreset's units alone, at its weights, leaving the trial; every
        # unit's weighted gradient as the scores; and the screen's trial
        # value the full one where it takes every unit.
        laplace, values = _fresh_nonlinear()
        n = length(values)
        nunits = length(laplace.units.members)
        V = ctsem_variational(laplace; tol=1e-12)
        full = _VF.ctsem_variational_evaluate(V, values)
        prior = full.value - sum(full.unit_loglik)
        trial = deepcopy(V.lam_trial)
        cs = _VF._laplace_coreset(V, [2, 4], [1.0, 3.0])
        sub = _VF._laplace_coreset_try(V, values, false, cs)
        @test sub.unit_loglik[[2, 4]] ≈ full.unit_loglik[[2, 4]] atol = 1e-10
        @test all(isnan, sub.unit_loglik[setdiff(1:nunits, [2, 4])])
        @test sub.value ≈ full.unit_loglik[2] + 3 * full.unit_loglik[4] + prior atol = 1e-10
        @test V.lam_trial == trial
        S = zeros(nunits, n)
        r = _VF._laplace_coreset_try(V, values, true, nothing; scores=S)
        gp = zeros(length(_VF._laplace_extend(laplace, values)))
        _VF._ctsem_log_prior_gradient!(gp, laplace.objective, _VF._laplace_extend(laplace, values))
        @test vec(sum(S; dims=1)) .+ gp[1:n] ≈ r.gradient atol = 1e-10
        @test V.lam_trial == trial
        s = _VF.CTSEMProbeScreen(V, values, nothing, Float64[], Float64[], NaN, NaN,
            falses(0, 0), zeros(0, 0))
        xt = values .+ 0.05 .* (-1.0) .^ (1:n)
        @test _VF._ctsem_probe_trial(s, V, xt, full.value, Inf) ≈
              _VF.ctsem_variational_evaluate(V, xt; gradient=false).value atol = 1e-8
    end

    @testset "asked again at the same point, the last evaluation answers" begin
        # L-BFGS asks for the gradient at a step it accepted on its value
        # alone. The value's evaluation solved every unit there and has the
        # gradient, so the second call solves nothing.
        laplace, values = _fresh_nonlinear()
        V = ctsem_variational(laplace)
        _VF.ctsem_variational_evaluate(V, values)
        x = values .+ 0.05
        a = _VF.ctsem_variational_evaluate(V, x; gradient=false)
        n = V.evaluations
        b = _VF.ctsem_variational_evaluate(V, x; gradient=true)
        @test V.evaluations == n
        @test b.value == a.value
        @test b.gradient == a.gradient
        # Solved again from the same accepted approximations, the same answer.
        V.last = nothing
        c = _VF.ctsem_variational_evaluate(V, x)
        @test V.evaluations == n + 1
        @test c.value ≈ a.value atol = 1e-10
        @test c.gradient ≈ a.gradient atol = 1e-8
        # Another evaluation between, or a stage that puts its state back,
        # and the point is solved again.
        _VF.ctsem_variational_evaluate(V, values .- 0.05)
        _VF.ctsem_variational_evaluate(V, x)
        @test V.evaluations == n + 3
        snap = _VF.ctsem_variational_snapshot(V)
        _VF.ctsem_variational_restore!(V, snap)
        _VF.ctsem_variational_evaluate(V, x)
        @test V.evaluations == n + 4
        # An evaluation that keeps nothing is not kept either.
        _VF.ctsem_variational_evaluate(V, x; keep=false)
        _VF.ctsem_variational_evaluate(V, x)
        @test V.evaluations == n + 6
    end

    @testset "a stage taken back" begin
        # A run that R does not keep leaves its approximations accepted; the
        # snapshot taken before it puts back the kept stage's, so the
        # estimate's value needs no solve.
        laplace, values = _fresh_nonlinear()
        V = ctsem_variational(laplace)
        res = ctsem_optimize(V, values; maxiter=200, newton=false)
        x = collect(Float64, res.minimizer)
        before = _VF.ctsem_variational_evaluate(V, x)
        snap = _VF.ctsem_variational_snapshot(V)
        ctsem_optimize(V, values .+ 0.3; maxiter=5, newton=false)
        @test V.theta_acc != x
        _VF.ctsem_variational_restore!(V, snap)
        @test V.theta_acc == snap.state.theta_acc
        i0 = _VF.ctsem_variational_info(V)
        after = _VF.ctsem_variational_evaluate(V, x)
        i1 = _VF.ctsem_variational_info(V)
        @test after.value ≈ before.value atol = 1e-10
        @test after.gradient ≈ before.gradient atol = 1e-8
        @test i1.held_steps == i0.held_steps
        @test i1.exact_iterations == i0.exact_iterations
    end

    # Steps taken in a unit's inner solves, formed and held.
    _vf_steps(V) = _VF.ctsem_variational_info(V).exact_iterations +
        _VF.ctsem_variational_info(V).held_steps

    @testset "a unit starts from its Laplace approximation" begin
        # The root on the unit's tree is the Laplace covariance's, and the
        # family read at the start's parameters has the Laplace mode as its
        # mean and that covariance, on one block, subjects in studies, three
        # levels and a nonlinear nested unit.
        for (fresh, family) in ((_fresh_linear, "gauss"), (_fresh_twolevel, "gauss"),
                (_vf_threelevel_gauss, "gauss"), (_vf_nested_nonlinear, "gauss"),
                (_fresh_nonlinear, "skew"))
            laplace, values = fresh()
            V = ctsem_variational(laplace; family=family)
            ctx = _VF._vf_ctx(laplace, values)
            for (U, lay) in enumerate(V.layouts)
                blocks = laplace.units.blocks[U]
                d = laplace.units.dims[U]
                m = _VF._laplace_solve_unit_mode!(laplace, U, ctx.theta, ctx.Ls; retain=false)
                @test m.converged
                u = Vector{Float64}(m.u)
                M = _VF._laplace_copy_blockmatrix(
                    _VF._laplace_unit_curvature(laplace, U, ctx.theta, ctx.Ls, u))
                R = _VF._vf_tree_root(blocks, M)
                Rd = zeros(d, d)
                for (b, blk) in enumerate(blocks), (c, Rbc) in R[b]
                    Rd[(blk.offset + 1):(blk.offset + blk.size),
                       (blocks[c].offset + 1):(blocks[c].offset + blocks[c].size)] .= Rbc
                end
                S = inv(_VF._laplace_block_dense(M, blocks, d))
                @test Rd * transpose(Rd) ≈ S rtol = 1e-10
                lam = _VF._vf_root_parameters(lay, blocks, u, R)
                mean, cov = _VF._vf_unit_moments(lay, lam)
                held = lay.shaped === nothing ? findall(>(0), lay.im) : collect(1:lay.d)
                @test !isempty(held)
                @test mean[held] ≈ u[held] rtol = 1e-12
                @test cov[held, held] ≈ S[held, held] rtol = 1e-10
            end
        end
        # On a Gaussian integrand the Laplace approximation is the bound's
        # maximum: no unit takes a Newton step, and value and gradient are the
        # integral's, which the prior's start reaches to its tolerance (a
        # decrement under 1e-12 leaves the approximation about 1e-6 off, and
        # the gradient by as much).
        for fresh in (_fresh_linear, _fresh_twolevel, _vf_threelevel_gauss)
            laplace, values = fresh()
            exact = ctsem_laplace_evaluate(laplace, values; gradient=true)
            V = ctsem_variational(laplace; family="gauss", tol=1e-12)
            started = _VF.ctsem_variational_evaluate(V, values; gradient=true)
            @test started.converged
            @test _VF.ctsem_variational_info(V).exact_iterations == 0
            @test _VF.ctsem_variational_info(V).held_steps == 0
            @test started.unit_loglik ≈ exact.unit_loglik atol = 1e-8
            @test started.gradient ≈ exact.gradient atol = 1e-7
            previous = _VF.ctsem_set_variational_laplace_start!(false)
            try
                W = ctsem_variational(laplace; family="gauss", tol=1e-12)
                prior = _VF.ctsem_variational_evaluate(W, values; gradient=true)
                @test _vf_steps(W) > 0
                @test started.value ≈ prior.value atol = 1e-8
                @test started.gradient ≈ prior.gradient atol = 1e-5
            finally
                _VF.ctsem_set_variational_laplace_start!(previous)
            end
        end
        # On a nonlinear integrand it reaches the same maximum in fewer steps.
        laplace, values = _vf_nested_nonlinear()
        V = ctsem_variational(laplace; tol=1e-12)
        started = _VF.ctsem_variational_evaluate(V, values; gradient=true)
        previous = _VF.ctsem_set_variational_laplace_start!(false)
        try
            W = ctsem_variational(laplace; tol=1e-12)
            prior = _VF.ctsem_variational_evaluate(W, values; gradient=true)
            @test started.value ≈ prior.value atol = 1e-8
            @test _vf_steps(V) < _vf_steps(W)
        finally
            _VF.ctsem_set_variational_laplace_start!(previous)
        end
    end

    @testset "a unit short of its maximum makes the evaluation unconverged" begin
        # One exact step from the prior, and no held steps, reach no unit's
        # maximum here: the evaluation says so, its value is refused as the
        # optimiser's, and the refusal names the units.
        laplace, values = _fresh_nonlinear()
        previous = _VF.ctsem_set_variational_laplace_start!(false)
        try
            V = ctsem_variational(laplace; maxit=1, quasi=0)
            r = _VF.ctsem_variational_evaluate(V, values; gradient=true)
            @test !r.converged
            short = _VF.ctsem_variational_info(V).unconverged
            @test !isempty(short)
            @test occursin("did not converge for unit", _VF._ctsem_optimise_refusal(V))
            @test occursin(string(short[1]), _VF._ctsem_optimise_refusal(V))
            @test isnan(ctsem_evaluate(V, values; gradient=false).value)
            W = ctsem_variational(laplace)
            @test _VF.ctsem_variational_evaluate(W, values; gradient=false).converged
            @test isempty(_VF.ctsem_variational_info(W).unconverged)
            @test _VF._ctsem_optimise_refusal(W) == ""
        finally
            _VF.ctsem_set_variational_laplace_start!(previous)
        end
    end

    @testset "a unit far from its approximation starts from Laplace's" begin
        # Each unit's approximation moved 40 prior sds off: Newton's steps,
        # capped at 5, cannot reach the maximum in `maxit` from there, and
        # from the Laplace approximation at the point, whose bound is the
        # higher, they do, to the bound a first evaluation reaches.
        laplace, values = _fresh_nonlinear()
        ref = _VF.ctsem_variational_evaluate(ctsem_variational(laplace; tol=1e-12),
            values; gradient=true)
        for on in (true, false)
            previous = _VF.ctsem_set_variational_laplace_start!(on)
            try
                V = ctsem_variational(laplace; tol=1e-12, maxit=5)
                _VF.ctsem_variational_evaluate(V, values; gradient=false)
                @test V.accepted
                for (U, lay) in enumerate(V.layouts)
                    im = lay.shaped === nothing ? filter(>(0), lay.im) : lay.shaped.im
                    V.lam[U][im] .+= 40
                end
                V.last = nothing
                r = _VF.ctsem_variational_evaluate(V, values; gradient=true)
                if on
                    @test r.converged
                    @test _VF.ctsem_variational_info(V).laplace_starts == length(V.layouts)
                    @test r.value ≈ ref.value atol = 1e-6
                    @test r.gradient ≈ ref.gradient atol = 1e-4
                else
                    @test !r.converged
                    @test _VF.ctsem_variational_info(V).laplace_starts == 0
                end
            finally
                _VF.ctsem_set_variational_laplace_start!(previous)
            end
        end
    end

    @testset "optimised, and read after the run" begin
        for fresh in (_fresh_nonlinear, _vf_nested_nonlinear)
            laplace, values = fresh()
            V = ctsem_variational(laplace)
            res = ctsem_optimize(V, values; maxiter=200, newton=false)
            x = collect(Float64, res.minimizer)
            after = _VF.ctsem_variational_evaluate(V, x; gradient=true)
            @test after.value ≈ res.maximum_loglik atol = 1e-6
            @test norm(after.gradient) < 1e-3
            @test V.accepted && !V.running
        end
    end

    @testset "units' terms and rows' scores read the bound" begin
        # On a Gaussian integrand the bound is Laplace's term, so leave-one-out's
        # units' terms and the score tests' row scores are Laplace's; and
        # neither moves the approximations the objective holds.
        laplace, values = _fresh_linear()
        V = ctsem_variational(laplace; family="gauss", tol=1e-12)
        _VF.ctsem_variational_evaluate(V, values)
        held = deepcopy(V.lam)
        draws = hcat(values, values .+ 0.05)
        tv = ctsem_unit_terms(V, draws)
        tl = ctsem_unit_terms(laplace, draws)
        @test all(tv.converged)
        @test tv.unit_loglik ≈ tl.unit_loglik atol = 1e-7
        @test tv.value ≈ tl.value atol = 1e-6
        one = ctsem_unit_terms(V, draws[:, 1:1]; subjects=2)
        @test one.unit_loglik[2, 1] ≈ tl.unit_loglik[2, 1] atol = 1e-7
        @test all(isnan, one.unit_loglik[[1; 3:end], 1]) && isnan(one.value[1])
        n = length(values)
        D = Matrix{Float64}(I, n, n)
        @test ctsem_row_scores(V, values, D) ≈ ctsem_row_scores(laplace, values, D) atol = 1e-6
        @test V.lam == held
        # Off it a subject's rows sum to its unit's score on the bound.
        laplace, values = _fresh_nonlinear()
        V = ctsem_variational(laplace; tol=1e-12)
        r = _VF.ctsem_variational_evaluate(V, values; units=true)
        D = Matrix{Float64}(I, length(values), length(values))
        R = ctsem_row_scores(V, values, D)
        @test all(isfinite, R)
        rows = [size(s.data, 2) for s in laplace.objective.full_subjects]
        stop = cumsum(rows)
        for (U, members) in enumerate(laplace.units.members)
            i = members[1]
            span = (stop[i] - rows[i] + 1):stop[i]
            w = _VF._laplace_unit_weight(laplace, U)
            @test vec(sum(R[span, :]; dims=1)) .* w ≈ r.unit_gradient[:, U] atol = 1e-6
        end
        # The Hessian's columns are the whole Hessian's, and leave the
        # approximations' derivatives where the whole one put them.
        Hfull = ctsem_hessian(V, values)
        dlam = deepcopy(V.dlam)
        Hc = ctsem_hessian_columns(V, values, [1, 3])
        @test Hc ≈ Hfull[:, [1, 3]] rtol = 1e-4 atol = 1e-5
        @test V.dlam == dlam
    end

    @testset "the full density at many draws" begin
        # The interval check's batches: the draws evaluated several at once,
        # each on a copy of what an evaluation writes, and one at a time give
        # the same numbers, each the objective's at its draw, and neither
        # moves the approximations the objective holds. Then again with the
        # Hessian's derivatives held, from which each unit's start is
        # predicted, as in the check.
        laplace, values = _fresh_nonlinear()
        V = ctsem_variational(laplace; tol=1e-12)
        _VF.ctsem_variational_evaluate(V, values)
        X = hcat(values, values .+ 0.03, values .- 0.02)
        u = ctsem_unit_terms(V, X)
        @test all(u.converged)
        for derivatives in (false, true)
            derivatives && ctsem_hessian(V, values)
            @test (V.dlam !== nothing) == derivatives
            lam = deepcopy(V.lam)
            fv = ctsem_evaluate_batch(V, X)
            fg = ctsem_evaluate_batch_gradient(V, X)
            ctsem_set_coreset_draw_parallel!(false)
            fv1 = ctsem_evaluate_batch(V, X)
            fg1 = ctsem_evaluate_batch_gradient(V, X)
            ctsem_set_coreset_draw_parallel!(true)
            @test fv ≈ fv1 atol = 1e-10
            @test fg ≈ fg1 atol = 1e-10
            @test fv ≈ u.value atol = 1e-8
            @test fg[1, :] ≈ fv atol = 1e-8
            @test V.lam == lam
        end
    end

    @testset "the quadrature gap is against the bound" begin
        # The quadrature's integral less the bound (here within the
        # quadrature's own error of zero).
        laplace, values = _fresh_nonlinear()
        V = ctsem_variational(laplace; tol=1e-12)
        _VF.ctsem_variational_evaluate(V, values)
        H = ctsem_hessian(V, values)
        c = ctsem_laplace_correction(V, values, H; nodes=9)
        @test c.gap ≈ c.quadrature - c.laplace
        @test c.laplace ≈ _VF.ctsem_variational_evaluate(V, values; gradient=false,
            keep=false).value atol = 1e-10
        @test abs(c.gap) < 0.01
    end
end
