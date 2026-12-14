# How well the map sampler's learnt map fits (sample_map.jl,
# `_jmap_fit_reading`, `_jmap_curvature_width`): on draws a map that fits
# would give, and on draws with a known misfit, a funnel in the units and
# steps that split at one place.

using LinearAlgebra, Random, Statistics

const _CT_FIT = ContinuousTimeSEM

# Chains of the given latent draws (a matrix a chain) with WALNUTS's record.
function _fit_chains(draws::Vector{Matrix{Float64}}, halved::Vector{Vector{Int}})
    D = size(draws[1], 1)
    metric = _CT_FIT.CTSEMMetric([1:D], [Matrix{Float64}(I, D, D)])
    return [_CT_FIT._ChainResult(X, fill(0.8, size(X, 2)), fill(false, size(X, 2)),
        fill(false, size(X, 2)), fill(3, size(X, 2)), zeros(size(X, 2)), 0.3, 0, 0,
        X[:, end], metric, 0.8, h, h) for (X, h) in zip(draws, halved)]
end

const _FIT_NPAR = 4
const _FIT_UNITS = [(_FIT_NPAR + 2k - 1):(_FIT_NPAR + 2k) for k in 1:30]

@testset "a map that fits reads as one: spread 1, nothing linked, nothing split" begin
    rng = Xoshiro(11)
    D = _FIT_NPAR + 60
    draws = [randn(rng, D, 400) for _ in 1:4]
    results = _fit_chains(draws, [zeros(Int, 400) for _ in 1:4])
    Th = reduce(hcat, [X[1:_FIT_NPAR, :] for X in draws])
    r = _CT_FIT._jmap_fit_reading(results, Th, _FIT_NPAR, _FIT_UNITS)
    @test r.draws == 1600
    @test r.split == 0
    @test isempty(r.split_at)
    # The spread's sd over 1,600 draws of a chi-square on 60 is about 0.02.
    @test 0.9 < r.spread < 1.1
    # A rank correlation's sd under independence is 1 / sqrt(1,600).
    @test maximum(abs, r.link) < 0.15
    @test length(r.link_at) == 3
    @test !_CT_FIT._jmap_fit_poor(r)
    # Without units there is no spread to read.
    none = _CT_FIT._jmap_fit_reading(results, Th, _FIT_NPAR, UnitRange{Int}[])
    @test isnan(none.spread) && isempty(none.link_at)
    # Nor a split share without WALNUTS's record.
    plain = _fit_chains(draws, [Int[] for _ in 1:4])
    @test isnan(_CT_FIT._jmap_fit_reading(plain, Th, _FIT_NPAR, _FIT_UNITS).split)
end

@testset "a funnel moves the units' spread with its parameter; splits name where they start" begin
    rng = Xoshiro(12)
    D = _FIT_NPAR + 60
    draws = Matrix{Float64}[]
    halved = Vector{Int}[]
    for _ in 1:4
        X = randn(rng, D, 400)
        # The units' coordinates widen with theta 1, as a map whose summaries
        # are fixed leaves them when the effects' spread moves with it.
        X[(_FIT_NPAR + 1):end, :] .*= exp.(0.5 .* transpose(X[1, :]))
        # A transition splits where it starts with theta 2 high.
        h = [t > 1 && X[2, t - 1] > 1 ? 1 : 0 for t in 1:400]
        push!(draws, X)
        push!(halved, h)
    end
    results = _fit_chains(draws, halved)
    Th = reduce(hcat, [X[1:_FIT_NPAR, :] for X in draws])
    r = _CT_FIT._jmap_fit_reading(results, Th, _FIT_NPAR, _FIT_UNITS)
    @test r.link_at[1] == 1
    @test r.link[1] > 0.5
    @test r.spread > 3
    @test r.split_at[1] == 2
    @test r.split_shift[1] > 1
    @test 0.1 < r.split < 0.2
    @test _CT_FIT._jmap_fit_poor(r)
    line = _CT_FIT._jmap_fit_line(r, ["a", "b", "c", "d"])
    @test occursin("of draws split a step", line)
    @test occursin("changing with a 0.", line)
end

@testset "curvature times width finds the direction the draws are too wide along" begin
    rng = Xoshiro(13)
    # Draws of a standard normal, gradients of a target four times as stiff
    # along the third coordinate: curvature times width 16 there, 1 elsewhere.
    W = randn(rng, 3, 4000)
    G = -Diagonal([1.0, 1.0, 4.0]) * W
    value, v = _CT_FIT._jmap_curvature_width(W, G)
    @test isapprox(value, 16; rtol=0.1)
    @test abs(v[3]) > 0.99
    # Gradients of the normal the draws' own covariance describes: exactly 1.
    value1, _ = _CT_FIT._jmap_curvature_width(W, -(cov(W; dims=2) \ W))
    @test isapprox(value1, 1; rtol=1e-8)
end
