using ForwardDiff, LinearAlgebra, Statistics

# Missing TI predictor values integrated by their subject's Laplace unit
# (`CTSEMLaplaceTI`, R's tipredMissing = 'integrate'): each missing cell a
# coordinate of its subject's own block, `mu + sigma * w`, written to one
# position per predictor past the free parameters, which the subject's
# `TIMissingRecipe` reads. Checked
#  1. the value against Gauss-Hermite integration of the plug-in unit term over
#     the imputation normal, where Laplace is exact (an affine effect);
#  2. the gradient against the nested forward-mode oracle and central
#     differences, on every route a unit's gradient takes: the seeded sweeps at
#     one and two levels, a reduced-rank level, a hybrid block, the units of a
#     level the filter integrates whole (the split route), the soft-direction
#     quadrature, two predictors, and a unit with two maxima in its value;
#  3. the placed objective of the refined fit;
#  4. that units without missing values keep their layout, and the routes that
#     do not integrate the values refuse them.

isdefined(@__MODULE__, :_LAPLACE_LINEAR_OBJECTIVE) ||
    include(joinpath(@__DIR__, "laplace_fixtures.jl"))

const _TIC = ContinuousTimeSEM

"""
A linear one-latent model with random T0MEANS and CINT a subject (or a study
MANIFESTMEANS too, `twolevel`), predictor 1 on MANIFESTMEANS and, with
`drift_effect`, on the drift; with `twopred`, predictor 2 on CINT, missing for
the first missing subject. Raw: 1-5 the model, 6-7 the subject scales, 8 their
correlation, [9 the study scale], the TI coefficients, then one position per
predictor for the integrated values, sent as stated values of zero.
"""
function _ti_fixture(; drift_effect::Bool, nsub=6, missing=[3, 5], twolevel=false,
        twopred=false, levelkw=nothing, soft=false, hi=0.7)
    df = _laplace_test_dataframe(
        drift=[-0.5;;], jax=[-0.5;;], cint=[0.0;;], diffusion=[0.2;;],
        lambda=[1.0;;], jy=[1.0;;], manifestmeans=[0.0;;], manifestvar=[0.3;;],
        t0var=[0.4;;], t0means=[0.0;;],
        free=Dict(
            (:T0MEANS, 1, 1) => (1, "param[1]"),
            (:CINT, 1, 1) => (2, "param[2]"),
            (:DRIFT, 1, 1) => (3, "-log1p_exp(param[3])"),
            (:JAx, 1, 1) => (3, "-log1p_exp(param[3])"),
            (:DIFFUSION, 1, 1) => (4, "log1p_exp(param[4])"),
            (:MANIFESTMEANS, 1, 1) => (5, "param[5]"),
        ))
    nlev = twolevel ? 9 : 8
    par = [5]; pred = [1]; coef = [nlev + 1]
    if drift_effect
        push!(par, 3); push!(pred, 1); push!(coef, nlev + 2)
    end
    if twopred
        push!(par, 2); push!(pred, 2); push!(coef, maximum(coef) + 1)
    end
    sp = ekf_from_data_frame(df, DataFrame(parameter=par, predictor=pred, coefficient=coef))
    starts, times, data = _laplace_test_data(nsub, 1)
    npred = twopred ? 2 : 1
    tip = reshape(collect(range(-0.6, 0.9, length=nsub * npred)), nsub, npred)
    nfree = maximum(coef)
    slot = [nfree + j for j in 1:npred]
    cells_s = Int[]; cells_p = Int[]
    for s in missing
        push!(cells_s, s); push!(cells_p, 1)
        tip[s, 1] = 99999.0
    end
    if twopred
        push!(cells_s, missing[1]); push!(cells_p, 2)
        tip[missing[1], 2] = 99999.0
    end
    sp.anchors.nfree = nfree
    sp.anchors.values = zeros(npred)
    mu = [0.2 - 0.1 * ((k - 1) % 4 + 1) for k in eachindex(cells_s)]
    sigma = [0.7 - 0.1 * ((k - 1) % 4 + 1) for k in eachindex(cells_s)]
    obj = ctsem_objective(sp, starts, times, data, zeros(0, size(data, 2)), tip, Inf;
        ti_integrate_subject=cells_s, ti_integrate_predictor=cells_p,
        ti_integrate_position=slot[cells_p])
    kw = levelkw !== nothing ? levelkw : twolevel ?
        (re_index=[1, 2, 5], sd_index=[6, 7, 9], cor_index=[8],
            sd_scale=[1.0, 1.0, 1.0], level_nre=[2, 1],
            group=vcat(1:nsub, [cld(i, 2) for i in 1:nsub]), level_ngroups=[nsub, cld(nsub, 2)]) :
        (re_index=[1, 2], sd_index=[6, 7], cor_index=[8], sd_scale=[1.0, 1.0])
    lap = ctsem_laplace_objective(obj; kw..., ti_subject=cells_s,
        ti_position=slot[cells_p], ti_mu=mu, ti_sigma=sigma,
        ti_affine=fill(drift_effect ? 0 : 1, length(cells_s)),
        soft_directions=soft ? "quadrature" : "logdet_floor", soft_blend_hi=hi)
    theta = vcat([0.2, -0.1, 0.3, -0.2, 0.05, -0.3, -0.15, 0.4],
        twolevel ? [-0.25] : Float64[], [0.3, -0.25, 0.2][1:length(coef)])
    return (lap=lap, theta=theta, sp=sp, starts=starts, times=times, data=data, tip=tip,
        cells_s=cells_s, cells_p=cells_p, mu=mu, sigma=sigma, kw=kw, nfree=nfree)
end

"""The seeded gradient against the nested oracle and central differences."""
function _ti_gradcheck(f; h=1e-5)
    lap, theta = f.lap, f.theta
    r = ctsem_laplace_evaluate(lap, theta)
    rn = ctsem_laplace_evaluate(lap, theta; nested_gradient=true)
    fd = map(1:f.nfree) do t
        tp = copy(theta); tp[t] += h
        tm = copy(theta); tm[t] -= h
        (ctsem_laplace_evaluate(lap, tp; gradient=false).value -
         ctsem_laplace_evaluate(lap, tm; gradient=false).value) / (2h)
    end
    return (g=r.gradient, gn=rn.gradient, fd=fd)
end

@testset "an integrated value is the quadrature of the plug-in term" begin
    f = _ti_fixture(drift_effect=false)
    @test f.lap.units.dims == [2, 2, 3, 2, 3, 2]
    r = ctsem_laplace_evaluate(f.lap, f.theta; gradient=false)
    J = SymTridiagonal(zeros(40), sqrt.(1.0:39))
    E = eigen(J)
    nodes, w = E.values, E.vectors[1, :] .^ 2
    for (k, s) in enumerate(f.cells_s)
        vals = map(nodes) do z
            tip = copy(f.tip)
            tip[s, 1] = f.mu[k] + f.sigma[k] * z
            for j in eachindex(f.cells_s)
                f.cells_s[j] == s || (tip[f.cells_s[j], f.cells_p[j]] = f.mu[j])
            end
            obj = ctsem_objective(f.sp, f.starts, f.times, f.data,
                zeros(0, size(f.data, 2)), tip, Inf)
            ctsem_laplace_evaluate(ctsem_laplace_objective(obj; f.kw...), f.theta;
                gradient=false).unit_loglik[s]
        end
        mx = maximum(vals)
        @test r.unit_loglik[s] ≈ mx + log(sum(w .* exp.(vals .- mx))) atol = 1e-10
    end
end

@testset "the gradient on every route" begin
    configs = [
        (drift_effect=true,),
        (drift_effect=true, twolevel=true, nsub=8, missing=[2, 3, 7]),
        (drift_effect=true, twopred=true, soft=true, hi=50.0),
        (drift_effect=true, levelkw=(re_index=[1, 2], sd_index=Int[], cor_index=Int[],
            sd_scale=[1.0, 1.0], level_rank=[1], load_index=[6, 7])),
        (drift_effect=true, levelkw=(re_index=[1, 5], sd_index=[6, 7], cor_index=[8],
            sd_scale=[1.0, 1.0], hybrid_effect=[2], hybrid_kind=[1], hybrid_target=[1],
            hybrid_slope=[1.0])),
        (drift_effect=true, soft=true, hi=50.0, levelkw=(re_index=[5], sd_index=[6],
            cor_index=Int[], sd_scale=[1.0], hybrid_effect=[1], hybrid_kind=[1],
            hybrid_target=[1], hybrid_slope=[1.0])),
    ]
    for kw in configs
        f = _ti_fixture(; kw...)
        c = _ti_gradcheck(f)
        nf = f.nfree
        @test maximum(abs.(c.g[1:nf] .- c.gn[1:nf])) < 1e-9
        @test maximum(abs.(c.g[1:nf] .- c.fd)) < 1e-7
    end
end

@testset "subject values at draws with missing values, a reduced rank and a hybrid" begin
    # As test_laplace.jl's check of subject values at draws, here with each
    # subject's integrated TI value, a loading level and deviations the filter
    # integrates.
    configs = [
        (drift_effect=true,),
        (drift_effect=true, levelkw=(re_index=[1, 2], sd_index=Int[], cor_index=Int[],
            sd_scale=[1.0, 1.0], level_rank=[1], load_index=[6, 7])),
        (drift_effect=true, levelkw=(re_index=[1, 5], sd_index=[6, 7], cor_index=[8],
            sd_scale=[1.0, 1.0], hybrid_effect=[2], hybrid_kind=[1], hybrid_target=[1],
            hybrid_slope=[1.0])),
    ]
    for kw in configs
        f = _ti_fixture(; kw...)
        r = _draws_values_check(f.lap, f.theta)
        @test r.change > 1e-3
        @test r.gap < 1e-10 * max(1.0, r.change)
        @test r.errors[2] < 0.15 * r.change
        # With the hybrid the linearisation is first-order right only: the
        # integrated TI value's mode derivative (`_laplace_hybrid_mode_jacobian`)
        # is off by about 0.7% of the step, which shows below a step of 0.05.
        @test r.errors[3] < r.errors[1] / 10
        e = _draws_values_check(f.lap, f.theta; tolerance=1e-6, steps=(1.0, 0.5, 0.2))
        @test maximum(e.errors) < 1e-5
        # The default within about a tenth of each value's conditional sd. At
        # the loading level the linearised deviation leaves the draw's
        # loadings, by 33 sd at a step of 1.
        r = _draws_values_check(f.lap, f.theta; steps=(1.0, 0.5, 0.2), sds=true)
        d = _draws_values_check(f.lap, f.theta; tolerance=0.1, steps=(1.0, 0.5, 0.2),
            sds=true)
        @test r.ratios[1] > 0.5
        @test maximum(d.ratios) < 0.2
    end
end

@testset "units without a missing value keep their layout and the filter route" begin
    f = _ti_fixture(drift_effect=true, levelkw=(re_index=[5], sd_index=[6],
        cor_index=Int[], sd_scale=[1.0], hybrid_effect=[1], hybrid_kind=[1],
        hybrid_target=[1], hybrid_slope=[1.0]))
    lap = f.lap
    @test lap.units.dims == [0, 0, 1, 0, 1, 0]
    @test _TIC._laplace_filter_split(lap)
    th = _TIC._laplace_extend(lap, f.theta)
    S1 = zeros(length(lap.units.members), length(th)); S2 = copy(S1)
    a = _TIC._laplace_evaluate(lap, th; scores=S1)
    b = _TIC._laplace_evaluate(lap, th; scores=S2, unitloop=true)
    @test a.value ≈ b.value atol = 1e-12
    @test a.gradient ≈ b.gradient atol = 1e-12
    @test S1 ≈ S2 atol = 1e-12
    # A subject's value at its mode is its mean plus sd times its coordinate.
    sv = _TIC.ctsem_laplace_subject_values(lap, f.theta; ti_effects=false)
    for (k, s) in enumerate(f.cells_s)
        U = findfirst(m -> s in m, lap.units.members)
        @test sv[s, f.nfree + 1] ≈ f.mu[k] + f.sigma[k] * lap.modes[U][end]
    end
end

@testset "a value with two maxima, and the placed objective" begin
    # The predictor moves a loading, and the data fix only its square.
    df = _laplace_test_dataframe(
        drift=[-0.5;;], jax=[-0.5;;], cint=[0.0;;], diffusion=[0.2;;],
        lambda=[1.0;;], jy=[1.0;;], manifestmeans=[0.0;;], manifestvar=[0.3;;],
        t0var=[0.4;;], t0means=[0.0;;],
        free=Dict((:T0MEANS, 1, 1) => (1, "param[1]"),
            (:DRIFT, 1, 1) => (2, "-log1p_exp(param[2])"),
            (:JAx, 1, 1) => (2, "-log1p_exp(param[2])"),
            (:DIFFUSION, 1, 1) => (3, "log1p_exp(param[3])"),
            (:LAMBDA, 1, 1) => (4, "param[4]"), (:Jy, 1, 1) => (4, "param[4]")))
    sp = ekf_from_data_frame(df, DataFrame(parameter=[4], predictor=[1], coefficient=[6]))
    starts, times, data = _laplace_test_data(6, 1)
    data .*= 4.0
    tip = reshape(collect(range(-0.6, 0.9, length=6)), 6, 1)
    tip[[2, 4], 1] .= 99999.0
    sp.anchors.nfree = 6
    sp.anchors.values = [0.0]
    obj = ctsem_objective(sp, starts, times, data, zeros(0, size(data, 2)), tip, Inf;
        ti_integrate_subject=[2, 4], ti_integrate_predictor=[1, 1],
        ti_integrate_position=[7, 7])
    lap = ctsem_laplace_objective(obj; re_index=[1], sd_index=[5], sd_scale=[1.0],
        ti_subject=[2, 4], ti_position=[7, 7], ti_mu=[0.0, 0.0], ti_sigma=[1.0, 1.0],
        ti_affine=[0, 0], soft_directions="quadrature")
    f = (lap=lap, theta=[0.2, 0.3, -0.2, 0.05, -0.3, 1.5], nfree=6)
    c = _ti_gradcheck(f)
    @test count(!isempty, lap.alt_modes) == 2
    @test maximum(abs.(c.g .- c.gn)) < 1e-9
    @test maximum(abs.(c.g .- c.fd)) < 1e-6

    # The refined fit's placed objective, every unit flagged.
    g = _ti_fixture(drift_effect=true, twolevel=true, nsub=8, missing=[2, 3, 7])
    o = _TIC.ctsem_laplace_continuation(g.lap, g.theta; tolerance=-1.0, draws_all=false)
    P = _TIC.ctsem_laplace_placed(o)
    r = _TIC.ctsem_laplace_placed_evaluate(P, g.theta)
    fd = map(1:g.nfree) do t
        tp = copy(g.theta); tp[t] += 1e-5
        tm = copy(g.theta); tm[t] -= 1e-5
        (_TIC.ctsem_laplace_placed_evaluate(P, tp; gradient=false).value -
         _TIC.ctsem_laplace_placed_evaluate(P, tm; gradient=false).value) / 2e-5
    end
    @test maximum(abs.(r.gradient[1:g.nfree] .- fd)) < 1e-6
end

@testset "the variational bound integrates the values" begin
    # Affine values on Gaussian units: the bound is the integral, which is
    # Laplace's term there. A member chain without the values holds them at
    # their means and misses it.
    f = _ti_fixture(drift_effect=false)
    exact = ctsem_laplace_evaluate(f.lap, f.theta; gradient=false)
    V = ctsem_variational(f.lap; family="gauss", tol=1e-12)
    r = _TIC.ctsem_variational_evaluate(V, f.theta)
    @test r.converged
    @test r.unit_loglik ≈ exact.unit_loglik atol = 1e-8
    # A value on the drift, at one level and two: the gradient is the value's.
    for kw in ((drift_effect=true,),
        (drift_effect=true, twolevel=true, nsub=8, missing=[2, 3, 7]))
        g = _ti_fixture(; kw...)
        V = ctsem_variational(g.lap; tol=1e-14)
        r = _TIC.ctsem_variational_evaluate(V, g.theta)
        @test r.converged
        h = 1e-4
        for j in 1:g.nfree
            up = copy(g.theta); up[j] += h
            dn = copy(g.theta); dn[j] -= h
            fd = (_TIC.ctsem_variational_evaluate(V, up; gradient=false).value -
                  _TIC.ctsem_variational_evaluate(V, dn; gradient=false).value) / (2h)
            @test r.gradient[j] ≈ fd rtol = 1e-4 atol = 1e-6
        end
    end
end

@testset "the one-step term takes the values" begin
    # Beside a mean effect the filter integrates, the one-step term is Laplace
    # over every coordinate together, the layer's, with the values among them.
    hyb = (re_index=[1, 5], sd_index=[6, 7], cor_index=[8], sd_scale=[1.0, 1.0],
        hybrid_effect=[2], hybrid_kind=[1], hybrid_target=[1], hybrid_slope=[1.0])
    lay = (re_index=[1, 5], sd_index=[6, 7], cor_index=[8], sd_scale=[1.0, 1.0])
    for soft in (false, true)
        fh = _ti_fixture(drift_effect=true, levelkw=hyb, soft=soft, hi=soft ? 50.0 : 0.7)
        fl = _ti_fixture(drift_effect=true, levelkw=lay, soft=soft, hi=soft ? 50.0 : 0.7)
        ctsem_set_hybrid_term!(fh.lap, :onestep)
        rh = ctsem_laplace_evaluate(fh.lap, fh.theta)
        rl = ctsem_laplace_evaluate(fl.lap, fl.theta)
        nf = fh.nfree
        @test rh.value ≈ rl.value atol = 1e-10
        @test maximum(abs.(rh.gradient[1:nf] .- rl.gradient[1:nf])) < 1e-9
        c = _ti_gradcheck(fh)
        @test maximum(abs.(c.g[1:nf] .- c.fd)) < 1e-7
    end
end

@testset "what does not integrate the values refuses them" begin
    f = _ti_fixture(drift_effect=true)
    @test_throws ArgumentError _TIC.ctsem_sampler(f.lap, f.nfree)
    @test_throws ArgumentError _TIC.ctsem_saem_init(f.lap, f.theta)
    # A recipe that does not read the position the unit writes.
    @test_throws ArgumentError ctsem_laplace_objective(f.lap.objective; f.kw...,
        ti_subject=[3], ti_position=[f.nfree + 2], ti_mu=[0.0], ti_sigma=[1.0])
    # A position past the vector.
    f.sp.anchors.values = Float64[]
    f.sp.anchors.nfree = 0
    @test_throws ArgumentError ctsem_laplace_evaluate(f.lap, f.theta)
end
