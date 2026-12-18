# A reduced-rank level with a scale for each effect has its correlations from its
# loadings (`_laplace_loading_correlations`) and is evaluated through its
# covariance, so it has the value a full-rank level has at the same covariance,
# with the filter integrating some of its effects or none, and as many
# coordinates.

isdefined(@__MODULE__, :_LAPLACE_LINEAR_OBJECTIVE) || include("laplace_fixtures.jl")

const _LC = ContinuousTimeSEM

# The raw coordinates of a full-rank 'z' level (covmatcode 2) whose covariance
# is `Sigma`, its scales first: the sd transform's inverse, and the off
# diagonals of the matrix with a zero diagonal whose exponential has the
# correlations, its logarithm where a scaling makes that diagonal zero.
function _lc_full_coordinates(Sigma, scale)
    sd = sqrt.([Sigma[j, j] for j in axes(Sigma, 1)])
    R = Sigma ./ (sd * sd')
    d = ones(length(sd))
    Z = log(Symmetric(R))
    for _ in 1:500
        d .*= exp.(-diag(Z) ./ 2)
        Z = log(Symmetric(Diagonal(d) * R * Diagonal(d)))
    end
    raw = [(log(expm1((sd[j] - 1e-10) / scale[j])) + 1) / 2 for j in eachindex(sd)]
    return raw, [Z[i, j] for j in axes(Z, 2) for i in axes(Z, 1) if i > j]
end

# Effects on the initial mean, the intercept, the manifest mean, and two
# parameters of the dynamics and noise: the first three affine.
const _LC_EFFECTS = [1, 2, 5, 3, 4]
const _LC_SCALE = [1.0, 0.7, 1.3, 0.5, 0.6]
const _LC_HYBRID = (hybrid_effect=[3], hybrid_kind=[1], hybrid_target=[1], hybrid_slope=[1.0])

# An objective of its own for each: what the filter integrates is recorded on the
# objective's parameters, which the last Laplace objective built on them sets.
function _lc_objectives(; hybrid, load=(;), loadings=0.5 .* cos.(1:9))
    nl = length(loadings)
    base = (re_index=_LC_EFFECTS, sd_scale=_LC_SCALE, level_nre=[5], group=collect(1:6),
        level_ngroups=[6])
    extra = hybrid ? _LC_HYBRID : (;)
    joined = ctsem_laplace_objective(_build_laplace_linear_objective(); base..., extra...,
        load..., level_rank=[2], load_index=collect(6:(5 + nl)), level_nsd=[5],
        sd_index=collect((6 + nl):(10 + nl)))
    values = vcat(_LAPLACE_LINEAR_VALUES[1:5], loadings, [-0.4, 0.2, -0.8, 0.1, -0.2])
    Sigma = _LC.ctsem_laplace_popcov(joined, values)
    sd, cor = _lc_full_coordinates(Sigma, _LC_SCALE)
    full = ctsem_laplace_objective(_build_laplace_linear_objective(); base..., extra...,
        level_covmatcode=[2], sd_index=collect(6:10), cor_index=collect(11:20))
    return joined, values, full, vcat(_LAPLACE_LINEAR_VALUES[1:5], sd, cor), Sigma
end

const _LC_PATTERN = (level_nload=[5], load_row=[1, 4, 2, 3, 5], load_col=[1, 1, 2, 2, 2])

@testset "loadings that set a level's correlations" begin
    for hybrid in (false, true), patterned in (false, true)
        @testset "$(hybrid ? "filter takes one effect" : "every effect a coordinate"), $(patterned ? "pattern" : "triangle")" begin
            joined, x, full, y, Sigma = patterned ?
                _lc_objectives(; hybrid, load=_LC_PATTERN, loadings=[0.6, -0.4, 0.5, 0.3, -0.35]) :
                _lc_objectives(; hybrid)
            lv = joined.spec.levels[1]
            @test _LC._laplace_loading_correlations(lv)
            @test _LC.nlatent(lv) == (hybrid ? 4 : 5)
            @test _LC.ctsem_laplace_popcov(full, y) ≈ Sigma rtol = 1e-10
            a = ctsem_laplace_evaluate(joined, x; gradient=true)
            b = ctsem_laplace_evaluate(full, y; gradient=true)
            @test a.value ≈ b.value rtol = 1e-9
            @test a.gradient[1:5] ≈ b.gradient[1:5] rtol = 1e-6
            h = 1e-5
            at(v) = ctsem_laplace_evaluate(joined, v; gradient=true)
            fd = similar(x)
            H = zeros(length(x), length(x))
            for j in eachindex(x)
                up = copy(x); up[j] += h
                dn = copy(x); dn[j] -= h
                u, d = at(up), at(dn)
                fd[j] = (u.value - d.value) / 2h
                H[:, j] = (u.gradient .- d.gradient) ./ 2h
            end
            @test maximum(abs, a.gradient .- fd) < 1e-6 * max(1, maximum(abs, fd))
            at(x)
            exact = ctsem_laplace_hessian(joined, x)
            exact = exact isa AbstractMatrix ? exact : exact.hessian
            @test maximum(abs, exact .- (H .+ H') ./ 2) < 1e-4 * max(1, maximum(abs, H))
        end
    end
end

@testset "the root pattern of a level with loadings for correlations" begin
    level = _LC.CTSEMLaplaceLevel(1:4, 5:8, Int[], ones(4), [1], 1; rank=2,
        load_index=1:4, load_row=[1, 4, 1, 2], load_col=[1, 1, 2, 2])
    # Effect 3 loads on nothing; effects 2 and 4 covary through effect 1 once
    # it is conditioned on.
    @test _LC._laplace_root_pattern(level) ==
        Bool[1 0 0 0; 1 1 0 0; 0 0 1 0; 1 1 0 1]
    x = vcat([0.5, 0.4, -0.3, 0.6], fill(-0.2, 4))
    L = _LC._laplace_popchol(x, level)
    @test (abs.(L) .> 1e-14) == _LC._laplace_root_pattern(level)
    # Own variances on some effects only keep a column each.
    some = _LC.CTSEMLaplaceLevel(1:4, Int[], Int[], ones(4), [1], 1; rank=1,
        load_index=1:4, unique_index=[5, 0, 6, 0])
    @test !_LC._laplace_full_root(some)
    @test _LC.nlatent(some) == 3
    # Scales are for every effect or none, and beside them there is no own
    # variance to identify.
    @test_throws DimensionMismatch _LC.CTSEMLaplaceLevel(1:4, 5:6, Int[], ones(4), [1], 1;
        rank=1, load_index=1:4)
    @test_throws ArgumentError _LC.CTSEMLaplaceLevel(1:4, 5:8, Int[], ones(4), [1], 1;
        rank=1, load_index=1:4, unique_index=9:12)
end

@testset "the shares a loading sets" begin
    for x in (0.0, 1e-4, 0.0316, 0.0317, 0.5, 3.0, 9.0)
        shared, own = _LC._loading_shares(x^2)
        @test (shared * x)^2 + own^2 ≈ 1 rtol = 1e-12
        @test shared * x ≈ tanh(x) rtol = 1e-12
        # The series and the functions meet with their slopes.
        d = ForwardDiff.derivative(n -> first(_LC._loading_shares(n)), x^2)
        exact = x < 1e-3 ? -1 / 3 + 4x^2 / 15 : (sech(x)^2 - tanh(x) / x) / (2x^2)
        @test d ≈ exact rtol = 1e-7
    end
end

@testset "the correlation bound on loadings" begin
    for patterned in (false, true)
        loadings = patterned ? [0.6, -0.4, 0.5, 0.3, -0.35] : 0.5 .* cos.(1:9)
        joined, x, full, y, _ = patterned ?
            _lc_objectives(; hybrid=false, load=_LC_PATTERN, loadings) :
            _lc_objectives(; hybrid=false, loadings)
        lv = joined.spec.levels[1]
        load = zeros(Int, 2, 5)
        for (idx, row, col) in zip(lv.load_index, _LC._laplace_loading_entries(lv)...)
            load[col, row] = idx
        end
        wall = only(_LC._ctsem_corbound_blocks([5], [3], vec(load), zeros(10), Int[], [10]))
        # Beside a block with a cell fixed at zero, a block of loadings reads
        # no zero flags: at rank 1 its 5 entries are fewer than the 10 cells
        # below its diagonal, and reading those ran past the vector's end.
        pair = _LC._ctsem_corbound_blocks([5, 2], [3, 2], [1:5; 0], zeros(6),
            [0, 0, 0, 0, 0, 1], [5, 1])
        @test isempty(pair[1].zeros.rows)
        @test pair[2].zeros.rows == [2] && pair[2].zeros.cols == [1]
        # The same wall as the full-rank level's at the same covariance.
        other = _LC.CTSEMCorBound(5, 2, collect(11:20), zeros(10))
        @test _LC._ctsem_corbound_logs(wall, x) ≈ _LC._ctsem_corbound_logs(other, y) rtol = 1e-8
        # Own shares near zero, past what two dimensions leave room for, pass
        # the bound.
        z = copy(x)
        z[lv.load_index] .*= 14
        objective = joined.objective
        push!(objective.corbound, wall)
        @test _LC._ctsem_corbound(objective, x) == 0
        @test _LC._ctsem_corbound(objective, z) < 0
        g = _LC._ctsem_corbound_gradient!(zeros(length(z)), objective, z)
        @test g ≈ ForwardDiff.gradient(v -> _LC._ctsem_corbound(objective, v), z) rtol = 1e-6
    end
end

@testset "a density's row term" begin
    # What R writes for an effect that loads on three dimensions: the value on
    # its first loading's row and a slope on each (`.ctLoadingJacobian()`).
    norm2 = "(0.01 + param[1]^2 + param[2]^2 + param[3]^2)"
    value = only(_LC._ctsem_density_exprs(["-1 * log" * norm2]))
    slopes = _LC._ctsem_density_exprs(["-2 * param[$j] / " * norm2 for j in 1:3])
    x = [0.4, -0.2, 0.7]
    f(v) = -log(0.01 + sum(abs2, v))
    @test value(x) ≈ f(x)
    @test [s(x) for s in slopes] ≈ ForwardDiff.gradient(f, x)
end
