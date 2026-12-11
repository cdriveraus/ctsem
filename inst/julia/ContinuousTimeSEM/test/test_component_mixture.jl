# A manifest's mixture components (component_mixture.jl) at the level of one
# row: the mixed kind's moments and hand partials against the two mixtures the
# engine has for single kinds (`_wiener_mixture!`'s contaminant, the binary
# asymptotes), against forward mode in every input, and against a dense
# integral over the linear predictor.

using Test, Random, LinearAlgebra
using ContinuousTimeSEM
using ForwardDiff

const CM = ContinuousTimeSEM

# A mixed row's extras as `_mixture_extras!` assembles them. A component is
# `(body = 1, share, shift, replace = [position => value, ...])` or
# `(body = 2 or 3, share, par, value)`.
function cm_extras(base::Vector{Float64}, comps)
    nb = length(base)
    K = length(comps)
    x = copy(base)
    append!(x, [c.share for c in comps])
    col = K
    tail = Float64[]
    triples = Float64[]
    for (k, c) in enumerate(comps)
        if c.body == 1
            copyk = copy(base)
            for (p, v) in c.replace
                copyk[p] = v
                col += 1
                append!(triples, (k, p, col))
            end
            col += 1
            append!(x, (c.shift, 0.0))
            append!(x, copyk)
            append!(tail, (1, 0.0, k, col))
        else
            col += 1
            push!(x, c.par)
            append!(tail, (c.body, c.value, k, col))
        end
    end
    append!(x, tail)
    append!(x, triples)
    append!(x, (length(triples) / 3, K, nb))
    return x
end

cm_rule() = CM._gauss_hermite(CM._CTSEM_BINARY_NODES[])

# The hand partials of a mixed row against forward mode in `a`, `b` and every
# extra before the tail but `constants` (a censored row's limits, which the
# kinds hold as constants); the tail's columns zero.
function cm_forward_check(a, b, y, x, kind; constants = Int[])
    nodes, weights = cm_rule()
    l = CM._mix_layout(x)
    live = setdiff(1:(l.t0 - 1), constants)
    J = zeros(3, 2 + length(x))
    r = CM._binary_moment_partials!(J, a, b, y, nodes, weights, x, kind)
    @test r[4]
    v = CM._binary_moments(a, sqrt(b), y, nodes, weights, x, kind)
    @test collect(r[1:3]) ≈ collect(v) rtol = 1e-12 atol = 1e-13
    F = ForwardDiff.jacobian(vcat(a, b, x[live])) do z
        xz = Vector{eltype(z)}(x)
        xz[live] .= z[3:end]
        collect(CM._binary_moments(z[1], sqrt(z[2]), y, nodes, weights, xz, kind))
    end
    mine = J[:, vcat(1, 2, 2 .+ live)]
    err = maximum(abs.(mine .- F) ./ max.(1.0, abs.(F)))
    @test err < 1e-8
    @test all(iszero, J[:, (2 + l.t0):end])
    return err
end

@testset "mixture components: the row against the engine's own mixtures" begin
    nodes, weights = cm_rule()
    rng = Random.Xoshiro(20261211)
    W = CM.CTSEM_OBS_MIXED + CM.CTSEM_OBS_WIENER
    worst = 0.0
    worstJ = 0.0
    J13 = zeros(3, 13)
    for _ in 1:2000
        a = 0.6 + 1.9 * rand(rng)
        tau = 0.15 + 0.3 * rand(rng)
        w = 0.3 + 0.4 * rand(rng)
        sv = rand(rng) < 0.5 ? 0.0 : rand(rng)
        pc = 0.005 + 0.3 * rand(rng)
        cmax = 1.0 + 4.0 * rand(rng)
        rt = rand(rng) < 0.05 ? tau - 0.02 * rand(rng) : tau + 0.02 + 6.0 * rand(rng)^3
        y = rand(rng) < 0.7 ? rt : -rt
        ebar = 2.0 * randn(rng)
        b0 = 0.3 * exp(randn(rng))
        # The built-in row takes the variance with the drift's variability in
        # it; the mixed row takes it without.
        fill!(J13, 0.0)
        r0 = CM._wiener_mixture!(J13, ebar, sqrt(b0 + sv^2), y,
            [sv, a, tau, w, 0.0, 0.0, pc, cmax, 0.0, 0.0, 5.0])
        x = cm_extras([sv, a, tau, w], [(body = 2, share = pc, par = cmax, value = 0.0)])
        J = zeros(3, 2 + length(x))
        r1 = CM._binary_moment_partials!(J, ebar, b0, y, nodes, weights, x, W)
        r2 = CM._binary_moments(ebar, sqrt(b0), y, nodes, weights, x, W)
        # In the predictor without the variability: m = r m_k, v = b - r^2 (b_k - v_k).
        bk = b0 + sv^2
        r = b0 / bk
        want = (r0[1], r * r0[2], b0 - r^2 * (bk - r0[3]))
        for i in 1:3
            worst = max(worst, abs(r1[i] - want[i]), abs(r2[i] - want[i]))
        end
        # logZ's partials are the built-in's: ebar, boundary, nondecision
        # time, start, share, longest time.
        for (mine, theirs) in ((1, 1), (2 + 2, 4), (2 + 3, 5), (2 + 4, 6), (2 + 5, 9),
            (2 + 6, 10))
            worstJ = max(worstJ, abs(J[1, mine] - J13[1, theirs]) /
                max(1.0, abs(J13[1, theirs])))
        end
    end
    @test worst < 1e-11
    @test worstJ < 1e-10

    # A binary item's asymptotes as points at 1 and 0: with shares s1, s2 the
    # weights are s1, (1 - s1) s2 and (1 - s1)(1 - s2), so c = s1 and
    # 1 - d = (1 - s1) s2.
    B = CM.CTSEM_OBS_MIXED + CM.CTSEM_OBS_BINARY
    worst = 0.0
    Je = zeros(3, 4)
    for _ in 1:2000
        c = 0.4 * rand(rng)
        d = 1 - 0.3 * rand(rng)
        a = 2.5 * randn(rng)
        b = 0.05 + 4.0 * rand(rng)^2
        y = rand(rng) < 0.5 ? 1.0 : 0.0
        fill!(Je, 0.0)
        r0 = CM._binary_moment_partials!(Je, a, b, y, nodes, weights, [c, d],
            CM.CTSEM_OBS_BINARY)
        x = cm_extras(Float64[], [(body = 3, share = c, par = 0.0, value = 1.0),
            (body = 3, share = (1 - d) / (1 - c), par = 0.0, value = 0.0)])
        r1 = CM._binary_moments(a, sqrt(b), y, nodes, weights, x, B)
        for i in 1:3
            worst = max(worst, abs(r1[i] - r0[i]))
        end
    end
    @test worst < 1e-11
end

@testset "mixture components: hand partials against forward mode" begin
    rng = Random.Xoshiro(7)
    M = CM.CTSEM_OBS_MIXED
    worst = 0.0
    for _ in 1:40
        a = 1.5 * randn(rng)
        b = 0.1 + rand(rng)
        # A count with a dispersion: structural zeros, and a component with
        # another intercept and dispersion.
        x = cm_extras([0.4], [(body = 3, share = 0.15, par = 0.0, value = 0.0),
            (body = 1, share = 0.3, shift = 0.7, replace = [1 => 0.9])])
        for y in (0, 2, 7)
            worst = max(worst, cm_forward_check(a, b, y, x, M + CM.CTSEM_OBS_COUNT))
        end
        # A count without one.
        x = cm_extras([0.0], [(body = 3, share = 0.2, par = 0.0, value = 0.0)])
        worst = max(worst, cm_forward_check(a, b, 0, x, M + CM.CTSEM_OBS_COUNT))
        # Ordinal: careless answers, an answer always given, and a shifted
        # component.
        x = cm_extras([-2.0, -0.5, 0.7, 2.1],
            [(body = 2, share = 0.1, par = 0.0, value = 5.0),
                (body = 3, share = 0.2, par = 0.0, value = 3.0),
                (body = 1, share = 0.25, shift = -0.8, replace = Pair{Int,Float64}[])])
        for y in (1, 3, 5)
            worst = max(worst, cm_forward_check(a, b, y, x, M + CM.CTSEM_OBS_ORDINAL))
        end
        # Censored with a response scale: outliers as a wider error and as a
        # uniform, a value recorded exactly, to an interval, and at the floor
        # with structural zeros there.
        for half in (0.0, 0.5), y in (0.0, 3.0, 8.6)
            x = cm_extras([0.0, 10.0, 1.2, half, 0.8],
                [(body = 1, share = 0.1, shift = 0.0, replace = [3 => 3.5]),
                    (body = 2, share = 0.12, par = 0.0, value = 0.0),
                    (body = 3, share = 0.2, par = 0.0, value = 0.0)])
            # The limits, and the first component's copy of them.
            worst = max(worst, cm_forward_check(a + 3, b, y, x, M + CM.CTSEM_OBS_CENSORED;
                constants = [1, 2, 11, 12]))
        end
        # A choice and response time: contaminants and a component with its
        # own nondecision time and drift variability, plain and with the
        # nondecision time's range.
        for hidden in (false, true), y in (0.62, -0.9, 2.4)
            base = hidden ? [0.3, 1.4, 0.3, 0.5, 0.15, 0.0, 0.0, 4.0, 0.0, 0.0, 5.0] :
                [0.3, 1.4, 0.3, 0.5]
            x = cm_extras(base, [(body = 2, share = 0.08, par = 4.0, value = 0.0),
                (body = 1, share = 0.2, shift = 0.4, replace = [3 => 0.45, 1 => 0.6])])
            worst = max(worst, cm_forward_check(a, b, y, x, M + CM.CTSEM_OBS_WIENER))
        end
        # Binary with asymptotes and a component at another intercept.
        x = cm_extras([0.1, 0.95], [(body = 1, share = 0.3, shift = 1.1,
            replace = [1 => 0.3])])
        for y in (0, 1)
            worst = max(worst, cm_forward_check(a, b, y, x, M + CM.CTSEM_OBS_BINARY))
        end
    end
    @test worst < 1e-8
end

@testset "mixture components: the row against a dense integral" begin
    nodes, weights = cm_rule()
    M = CM.CTSEM_OBS_MIXED
    # Simpson's rule over the predictor of the mixed density given it.
    function dense(a, b, y, x, kind; n = 40001, span = 12.0)
        s = sqrt(b)
        h = 2 * span * s / (n - 1)
        Z = 0.0
        M1 = 0.0
        M2 = 0.0
        for i in 1:n
            eta = a - span * s + (i - 1) * h
            f = exp(CM._category_loglikelihood(eta, y, x, kind)) *
                exp(-(eta - a)^2 / (2b)) / sqrt(2pi * b)
            wt = (i == 1 || i == n) ? 1.0 : (iseven(i) ? 4.0 : 2.0)
            Z += wt * f
            M1 += wt * f * (eta - a)
            M2 += wt * f * (eta - a)^2
        end
        m = M1 / Z
        return (log(Z * h / 3), m, M2 / Z - m * m)
    end
    x = cm_extras([-2.0, -0.5, 0.7, 2.1], [(body = 2, share = 0.2, par = 0.0, value = 5.0),
        (body = 1, share = 0.3, shift = 1.5, replace = Pair{Int,Float64}[])])
    for (a, b) in ((0.5, 0.3), (-1.0, 2.0)), y in (1, 3, 5)
        r = CM._binary_moments(a, sqrt(b), y, nodes, weights, x, M + CM.CTSEM_OBS_ORDINAL)
        d = dense(a, b, y, x, M + CM.CTSEM_OBS_ORDINAL)
        @test collect(r) ≈ collect(d) atol = 1e-5
    end
    # Without a dispersion, where the density given the predictor is the
    # whole of it.
    x = cm_extras([0.0], [(body = 3, share = 0.2, par = 0.0, value = 0.0)])
    for (a, b) in ((0.5, 0.3), (1.5, 1.0)), y in (0, 3)
        r = CM._binary_moments(a, sqrt(b), y, nodes, weights, x, M + CM.CTSEM_OBS_COUNT)
        d = dense(a, b, y, x, M + CM.CTSEM_OBS_COUNT)
        @test collect(r) ≈ collect(d) atol = 2e-3
    end
end
