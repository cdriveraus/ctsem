"""
The variational objective: each unit's random effects integrated by a lower
bound on its marginal likelihood, fitted at every evaluation, in place of the
Laplace term (review/DESIGN-unit-bound-2026-11-26.md).

A unit's approximation maps a standard normal `z` to its standardised
effects `u` on the hybrid's coordinates (the deviations the filter integrates
stay integrated exactly), `u = m + L x(z)`, and its bound is

    B_U = sum_members E[log L_m(u)] - E[|u|^2] / 2 + E[log |du/dz|] + dim / 2

less a weak prior on the family's shape (`kappa`). Each member's term is an
integral over its own chain of the unit's coordinates alone -- its own
block's and its ancestors' -- on nodes over that chain. The other two terms
involve no model: for the Gaussian family both are in closed form; for the
shaped family the entropy is on fine one-dimensional rules, so the family
cannot gain by stretching its map between the nodes, and `-E|u|^2 / 2` on the
unit's own nodes, whose points and Jacobians are there already. The approximation maximises `B_U`, so the bound's gradient in the
parameters is the partial with the nodes held: first derivatives of the
members' likelihoods at their nodes.

Two families:

- The Gaussian family on the unit's block tree (`_vf_tree_layout`), for every
  unit by default. A coordinate's row of `L` reaches its own block's earlier
  coordinates and every coordinate of its block's ancestors, nothing else, so
  the parameters grow linearly in the members. That is exact for a unit whose
  likelihood is Gaussian in its effects: the posterior precision has no
  coupling between sibling blocks, so in root-first order the covariance's
  factor has none either. Rules over a member's chain: product Gauss-Hermite,
  3 nodes a coordinate, up to three coordinates; the rotated `2k + 1` rule
  beyond (unbiased over rotations, not a guaranteed bound member by member).
- The shaped family (`CTSEMVFamily`) for a unit of one block and at most three
  coordinates: each coordinate skewed (`y = sinh((asinh z + e) / d)`), and at
  two or three bending with the earlier ones, `x_j = y_j exp(sum_i c_ji
  s(y_i)) + sum_i b_ji (s(y_i)^2 - 1)`, `s(y) = 5 tanh(y / 5)`. One coordinate
  is skewed from the start (7 nodes); a unit of two or three starts Gaussian
  and takes the bending family where it gains (`_ctsem_take_search_modes!`, 5
  nodes a coordinate).

Every rule has positive weights. A rule with negative weights is no bound: on
the cut rule (each axis by Gauss-Hermite, the rest by the degree-5 rule's
off-axis points) one of gA1's three-coordinate units moved its approximation's
mean 100 prior sds out, where the negative-weight nodes read a likelihood of
-2e7, for a "bound" of +1e6.

The inner solve is Newton on the bound's Hessian in the family's parameters,
which has the unit's tree: a member's term couples its own block's parameters
with its ancestors' and never with a sibling's. So the step is the Laplace
route's block elimination (`_laplace_block_factor`, `_laplace_block_solve`)
over the parameters' blocks, a Levenberg shift where the matrix is not
definite. The members' shares of the curvature need their likelihood's
curvature at every node, the dear part, so each unit holds them from where
they were last formed and steps on gradient passes alone, each member's share
updated by SR1 from its own gradient's change (as `_LaplacePSR1` holds the
Laplace route's); the curvature is formed afresh only where the held shares do
not serve (`_vf_solve_held`). The prior and entropy terms are exact at every
step.

Within an optimisation (`running`) each evaluation starts every unit from the
approximation the last accepted point left, and the optimiser's per-step
callback (`_ctsem_anchor_here!`) makes the last evaluation's approximations
the accepted ones, as the Laplace route moves its anchors. Outside one, an
evaluation starts from the accepted approximations and keeps nothing, so a
value is the parameters' given the held state. Once a Hessian has given each
approximation's derivative in the parameters (`V.dlam`), every evaluation, in
an optimisation or not, starts from the accepted approximation moved by it.

The Hessian differentiates each unit's approximation through its optimum
(`ctsem_hessian`): `B_tt + B_tl M^-1 B_lt` from passes at the approximation
held, no inner solve at the difference points. A unit's bound may have more
than one optimum in its approximation (a likelihood not log-concave in the
effects, or the shaped family's own non-concavity). A unit follows whichever
its start leads to between a run's stops; where a run stops, a search of the
Laplace objective underneath finds each unit's maxima, and a unit takes the
approximation solved from another maximum where its bound is higher
(`_vf_take_other_maxima!`).

The log likelihood a fit reports is not this file's: R takes the
random-effects check's integral at the estimate (`ctsem_laplace_check` on the
Laplace objective underneath), which integrates nested units block by block.
"""

export ctsem_variational, ctsem_variational_info, ctsem_variational_reset!,
    ctsem_variational_choose!, ctsem_set_variational_predict!,
    ctsem_set_variational_laplace_start!,
    ctsem_variational_snapshot, ctsem_variational_restore!,
    ctsem_variational_tolerance!, ctsem_variational_start!

# ---- the shaped family (one block, at most three coordinates) ----------------------

"""The shaped family: `d` coordinates, which axes are skewed, whether it bends,
and where each parameter sits in its vector (`m`, `log diag L`, the strict
lower triangle of `L` by column, `(e_j, log d_j)` for each skewed axis, then
`(b_ji, c_ji)` for i < j where it bends). Its first `2d + d(d - 1)/2`
parameters are laid out as the Gaussian tree family's on one block, so a
Gaussian approximation carries over by appending zeros."""
struct CTSEMVFamily
    d::Int
    skew::Vector{Bool}
    bend::Bool
    im::UnitRange{Int}
    ild::UnitRange{Int}
    ilo::Matrix{Int}
    ie::Vector{Int}
    idl::Vector{Int}
    ib::Matrix{Int}
    ic::Matrix{Int}
    p::Int
    shape::Vector{Int}
end

function CTSEMVFamily(d::Integer, skew::Bool; bend::Bool=false)
    d = Int(d)
    at = 0
    im = (at + 1):(at + d)
    at += d
    ild = (at + 1):(at + d)
    at += d
    ilo = zeros(Int, d, d)
    for j in 1:d, i in (j + 1):d
        at += 1
        ilo[i, j] = at
    end
    ie = zeros(Int, d)
    idl = zeros(Int, d)
    if skew
        for j in 1:d
            at += 1
            ie[j] = at
            at += 1
            idl[j] = at
        end
    end
    bnd = bend && d > 1
    ib = zeros(Int, d, d)
    ic = zeros(Int, d, d)
    if bnd
        for j in 2:d, i in 1:(j - 1)
            at += 1
            ib[j, i] = at
            at += 1
            ic[j, i] = at
        end
    end
    shape = vcat(skew ? vcat(ie, idl) : Int[], filter(>(0), vec(ib)), filter(>(0), vec(ic)))
    return CTSEMVFamily(d, fill(skew, d), bnd, im, ild, ilo, ie, idl, ib, ic, at, shape)
end

# The shaped family's map at any element type, for its derivatives: u and
# log |du/dz|. Small and free of the filter, so differentiated by ForwardDiff
# on the callable structs below.
function _vf_map_generic(f::CTSEMVFamily, lam::AbstractVector, z::AbstractVector)
    T = promote_type(eltype(lam), eltype(z))
    d = f.d
    y = Vector{T}(undef, d)
    lj = zero(T)
    for j in 1:d
        if f.skew[j]
            dl = lam[f.idl[j]]
            a = (asinh(z[j]) + lam[f.ie[j]]) / exp(dl)
            y[j] = sinh(a)
            lj += _vf_lcosh(a) - dl - log1p(z[j]^2) / 2
        else
            y[j] = z[j]
        end
    end
    x = Vector{T}(undef, d)
    for j in 1:d
        if f.bend && j > 1
            loc = zero(T)
            sj = zero(T)
            for i in 1:(j - 1)
                si = 5 * tanh(y[i] / 5)
                loc += lam[f.ib[j, i]] * (si^2 - 1)
                sj += lam[f.ic[j, i]] * si
            end
            x[j] = y[j] * exp(sj) + loc
            lj += sj
        else
            x[j] = y[j]
        end
    end
    u = Vector{T}(undef, d)
    for i in 1:d
        li = lam[f.ild[i]]
        acc = lam[f.im[i]] + exp(li) * x[i]
        for j in 1:(i - 1)
            acc += lam[f.ilo[i, j]] * x[j]
        end
        u[i] = acc
        lj += li
    end
    return u, lj
end

struct _VFMapAt
    f::CTSEMVFamily
    z::Vector{Float64}
end
(m::_VFMapAt)(lam) = (q = _vf_map_generic(m.f, lam, m.z); vcat(q[1], q[2]))

# r'u alone, for the likelihood term's second derivatives through the map.
struct _VFUAt
    f::CTSEMVFamily
    z::Vector{Float64}
    r::Vector{Float64}
end
(m::_VFUAt)(lam) = dot(m.r, _vf_map_generic(m.f, lam, m.z)[1])

# log cosh, smooth at any element type.
_vf_lcosh(a) = abs(a) > 20 ? abs(a) - log(2.0) + log1p(exp(-2 * abs(a))) : log(cosh(a))

# One axis's transform at node value z: y and its derivatives in (e, log d).
function _vf_axis(f::CTSEMVFamily, lam::Vector{Float64}, z::Float64, j::Int)
    f.skew[j] || return (y=z, ye=0.0, yd=0.0, yee=0.0, yed=0.0, ydd=0.0)
    del = exp(lam[f.idl[j]])
    a = (asinh(z) + lam[f.ie[j]]) / del
    sh = sinh(a)
    ch = cosh(a)
    return (y=sh, ye=ch / del, yd=-a * ch, yee=sh / del^2, yed=-(a * sh + ch) / del,
        ydd=a * ch + a^2 * sh)
end

function _vf_L(f::CTSEMVFamily, lam::Vector{Float64})
    d = f.d
    L = zeros(d, d)
    @inbounds for i in 1:d
        L[i, i] = exp(lam[f.ild[i]])
        for j in 1:(i - 1)
            L[i, j] = lam[f.ilo[i, j]]
        end
    end
    return L
end

"""The nodes' points `U` (d x K), their log Jacobians, and each node's
Jacobian of `[u; log |du/dz|]` in the family's parameters."""
function _vf_nodes(f::CTSEMVFamily, lam::Vector{Float64}, Z::Matrix{Float64};
    jacobian::Bool=true)
    f.bend && return _vf_nodes_bend(f, lam, Z, jacobian)
    d, K = size(Z)
    L = _vf_L(f, lam)
    U = zeros(d, K)
    lj = zeros(K)
    J = Vector{Matrix{Float64}}(undef, K)
    ldL = 0.0
    for i in 1:d
        ldL += lam[f.ild[i]]
    end
    y = zeros(d)
    for k in 1:K
        Jk = zeros(d + 1, f.p)
        l = ldL
        for j in 1:d
            z = Z[j, k]
            ax = _vf_axis(f, lam, z, j)
            y[j] = ax.y
            if f.skew[j]
                dl = lam[f.idl[j]]
                a = (asinh(z) + lam[f.ie[j]]) / exp(dl)
                l += _vf_lcosh(a) - dl - log1p(z^2) / 2
                th = tanh(a)
                for i in j:d
                    Jk[i, f.ie[j]] = L[i, j] * ax.ye
                    Jk[i, f.idl[j]] = L[i, j] * ax.yd
                end
                Jk[d + 1, f.ie[j]] = th / exp(dl)
                Jk[d + 1, f.idl[j]] = -a * th - 1
            end
        end
        for i in 1:d
            acc = lam[f.im[i]]
            for j in 1:i
                acc += L[i, j] * y[j]
            end
            U[i, k] = acc
            Jk[i, f.im[i]] = 1.0
            Jk[i, f.ild[i]] = L[i, i] * y[i]
            Jk[d + 1, f.ild[i]] = 1.0
            for j in 1:(i - 1)
                Jk[i, f.ilo[i, j]] = y[j]
            end
        end
        lj[k] = l
        J[k] = Jk
    end
    return (U=U, lj=lj, J=J)
end

function _vf_nodes_bend(f::CTSEMVFamily, lam::Vector{Float64}, Z::Matrix{Float64},
    jacobian::Bool)
    d, K = size(Z)
    U = zeros(d, K)
    lj = zeros(K)
    J = Vector{Matrix{Float64}}(undef, K)
    for k in 1:K
        z = Z[:, k]
        u, l = _vf_map_generic(f, lam, z)
        U[:, k] .= u
        lj[k] = l
        J[k] = jacobian ? ForwardDiff.jacobian(_VFMapAt(f, z), lam) : zeros(0, 0)
    end
    return (U=U, lj=lj, J=J)
end

# The Hessian in the family's parameters of r'u at one node, the skewed
# family by hand (the bending family's is ForwardDiff's, `_VFUAt`).
function _vf_second!(H::Matrix{Float64}, wk::Float64, f::CTSEMVFamily,
    lam::Vector{Float64}, L::Matrix{Float64}, z::AbstractVector, r::AbstractVector)
    d = f.d
    for j in 1:d
        ax = _vf_axis(f, lam, z[j], j)
        dj = f.ild[j]
        H[dj, dj] += wk * r[j] * L[j, j] * ax.y
        f.skew[j] || continue
        e = f.ie[j]
        g = f.idl[j]
        t = wk * r[j] * L[j, j]
        H[dj, e] += t * ax.ye
        H[e, dj] += t * ax.ye
        H[dj, g] += t * ax.yd
        H[g, dj] += t * ax.yd
        for i in (j + 1):d
            o = f.ilo[i, j]
            H[o, e] += wk * r[i] * ax.ye
            H[e, o] += wk * r[i] * ax.ye
            H[o, g] += wk * r[i] * ax.yd
            H[g, o] += wk * r[i] * ax.yd
        end
        rl = 0.0
        for i in j:d
            rl += r[i] * L[i, j]
        end
        H[e, e] += wk * rl * ax.yee
        H[e, g] += wk * rl * ax.yed
        H[g, e] += wk * rl * ax.yed
        H[g, g] += wk * rl * ax.ydd
    end
    return H
end

"""E[log |du/dz|] under the standard normal, at any element type: log |L|,
each skewed axis's term, and each bending coefficient times the mean of
`s(y_i)`, every one an integral over one coordinate, on 96-node
Gauss-Hermite."""
function _vf_entropy(f::CTSEMVFamily, lam::AbstractVector)
    z1, w1 = _vf_gh(96)
    T = eltype(lam)
    out = zero(T)
    for i in 1:f.d
        out += lam[f.ild[i]]
    end
    (any(f.skew) || f.bend) || return out
    for i in 1:f.d
        sy = zero(T)
        for k in eachindex(z1)
            if f.skew[i]
                dl = lam[f.idl[i]]
                a = (asinh(z1[k]) + lam[f.ie[i]]) / exp(dl)
                out += w1[k] * (_vf_lcosh(a) - dl - log1p(z1[k]^2) / 2)
                f.bend && (sy += w1[k] * 5 * tanh(sinh(a) / 5))
            elseif f.bend
                sy += w1[k] * 5 * tanh(z1[k] / 5)
            end
        end
        if f.bend
            for j in (i + 1):f.d
                out += lam[f.ic[j, i]] * sy
            end
        end
    end
    return out
end

struct _VFEntropyAt
    f::CTSEMVFamily
end
(m::_VFEntropyAt)(lam) = _vf_entropy(m.f, lam)

# ---- rules --------------------------------------------------------------------------

"""Gauss-Hermite for the standard normal, `n` nodes: the engine's rule
(`_gauss_hermite`, for weight `exp(-x^2)`, cached) rescaled."""
function _vf_gh(n::Integer)
    x, w = _gauss_hermite(n)
    return sqrt(2.0) .* x, w ./ sqrt(pi)
end

"""Product Gauss-Hermite over `d` coordinates for the standard normal, `n` a
coordinate: the placed rules' product set (`_point_set_product`, which
refuses one too large to evaluate), its weights read against the normal."""
function _vf_rule_product(d::Integer, n::Integer)
    d == 0 && return zeros(0, 1), [1.0]
    ps = _point_set_product(d, n)
    Y = ps.points
    w = [exp(ps.logweights[k] - sum(abs2, view(Y, :, k)) / 2 - d * log(2pi) / 2)
         for k in axes(Y, 2)]
    return Y, w ./ sum(w)
end

"""The centre and +-sqrt(d + 2) along `R` random rotations, drawn once
(`seed`) and kept: exact to degree 3, unbiased to degree 5 over rotations,
`2Rd + 1` nodes, positive weights."""
function _vf_rule_rot(d::Integer, R::Integer, seed::Integer)
    d == 0 && return zeros(0, 1), [1.0]
    rng = Random.Xoshiro(seed)
    Z = zeros(d, 1)
    w = [2 / (d + 2)]
    for _ in 1:R
        Q = Matrix(qr(randn(rng, d, d)).Q)[:, 1:d]
        Z = hcat(Z, sqrt(d + 2) .* Q, -sqrt(d + 2) .* Q)
        append!(w, fill(1 / (2 * R * (d + 2)), 2 * d))
    end
    return Z, w
end

"""A Gaussian member's rule over its chain of `k` coordinates: product, 3 a
coordinate, to three; rotated beyond, seeded by the unit and member."""
_vf_gauss_rule(k::Int, rule::Symbol, seed::Int) =
    (rule === :product || (rule === :auto && k <= 3)) ? _vf_rule_product(k, 3) :
    _vf_rule_rot(k, 1, seed)

# ---- a unit's layout: its family's parameters on its block tree --------------------

"""One member of a unit: its chain of coordinates (outermost level first), the
family's parameters its term reads (ascending), and for each chain
coordinate the local index of its mean and log diagonal and its row's
`(chain position, local parameter)` pairs (Gaussian family), with its rule."""
struct _VFMember
    member::Int
    chain::Vector{Int}
    plist::Vector{Int}
    jm::Vector{Int}
    jld::Vector{Int}
    jrow::Vector{Vector{Tuple{Int,Int}}}
    Z::Matrix{Float64}
    w::Vector{Float64}
end

"""A unit's family: Gaussian on its block tree, or shaped on one block; the
family's parameters' blocks (the unit's tree over them, `pblocks`, with each
parameter's block and place in it), each coordinate's mean, log diagonal and
row parameters (Gaussian) with the coordinate each multiplies (`rowc`), and
its members."""
struct CTSEMVLayout
    shaped::Union{Nothing,CTSEMVFamily}
    d::Int
    p::Int
    pblocks::Vector{CTSEMLaplaceBlock}
    pblock::Vector{Int}
    plocal::Vector{Int}
    im::Vector{Int}
    ild::Vector{Int}
    rowp::Vector{Vector{Int}}
    rowc::Vector{Vector{Int}}
    members::Vector{_VFMember}
    rule::Symbol
end

# Each member's chain of coordinates, outermost level first, and last its
# missing TI predictor values (`CTSEMLaplaceTI`), which sit after the subject
# level's coordinates in its block.
function _vf_chains(laplace::CTSEMLaplaceObjective, U::Int)
    spec = laplace.spec
    out = Vector{Vector{Int}}()
    for mm in eachindex(laplace.units.members[U])
        offs = laplace.units.offsets[U][mm]
        chain = Int[]
        for l in reverse(eachindex(spec.levels))
            r = nlatent(spec.levels[l])
            r == 0 && continue
            append!(chain, offs[l] .+ (1:r))
        end
        append!(chain, offs.ti_start .+ (1:_laplace_nti(offs)))
        push!(out, chain)
    end
    return out
end

"""The Gaussian family on unit `U`'s block tree. Parameters by block (the
unit's blocks, innermost first): each coordinate's mean, then log diagonal,
the block's own strict lower triangle by column, then its rows' entries on
each ancestor's coordinates.

A member's chain and nodes take only the coordinates the unit's data reach
(`_laplace_active_columns`). No member's term reads the others, so the
family's best choice for them is the prior, and with `reach` they hold no
parameters (`im`, `ild` 0 and no rows): the approximation is the prior there,
and the bound the one over every coordinate, on a rule over fewer and with
fewer parameters. A person who answers few of a study's items holds a
coordinate for each item's own offset; on the affect pilot (48 coordinates, a
median of 17 reached) the parameters were 1,224 a unit, one block, which every
inner Newton step assembled and factored though the members read 170.
Without `reach` the others keep parameters, which only the prior and entropy
terms read: the layout of a unit that may take the bending family, whose
first parameters are this family's (`_ctsem_take_search_modes!`)."""
function _vf_tree_layout(laplace::CTSEMLaplaceObjective, U::Int, rule::Symbol, seed::Int;
    reach::Bool=true)
    blocks = laplace.units.blocks[U]
    d = laplace.units.dims[U]
    act = _laplace_active_columns(laplace, U)
    isactive = fill(act === nothing, d)
    act === nothing || (isactive[act] .= true)
    held = reach ? isactive : fill(true, d)
    im = zeros(Int, d)
    ild = zeros(Int, d)
    rowp = [Int[] for _ in 1:d]
    rowc = [Int[] for _ in 1:d]
    pblocks = CTSEMLaplaceBlock[]
    pblock = Int[]
    plocal = Int[]
    at = 0
    for (b, blk) in enumerate(blocks)
        start = at
        coords = (blk.offset + 1):(blk.offset + blk.size)
        k = blk.size
        for i in coords
            held[i] || continue
            at += 1
            im[i] = at
        end
        for i in coords
            held[i] || continue
            at += 1
            ild[i] = at
        end
        for jl in 1:k, il in (jl + 1):k
            (held[coords[il]] && held[coords[jl]]) || continue
            at += 1
            push!(rowp[coords[il]], at)
            push!(rowc[coords[il]], coords[jl])
        end
        for a in blk.ancestors
            ab = blocks[a]
            for i in coords, j in (ab.offset + 1):(ab.offset + ab.size)
                (held[i] && held[j]) || continue
                at += 1
                push!(rowp[i], at)
                push!(rowc[i], j)
            end
        end
        push!(pblocks, CTSEMLaplaceBlock(start, at - start, blk.members, blk.level,
            blk.ancestors))
        append!(pblock, fill(b, at - start))
        append!(plocal, 1:(at - start))
    end
    members = _VFMember[]
    for (mm, whole) in enumerate(_vf_chains(laplace, U))
        chain = Int[c for c in whole if isactive[c]]
        pos = Dict(c => a for (a, c) in enumerate(chain))
        plist = Int[]
        for i in chain
            push!(plist, im[i], ild[i])
            for t in eachindex(rowp[i])
                haskey(pos, rowc[i][t]) && push!(plist, rowp[i][t])
            end
        end
        sort!(plist)
        local_of(q) = searchsortedfirst(plist, q)
        jrow = [Tuple{Int,Int}[(pos[rowc[i][t]], local_of(rowp[i][t]))
                 for t in eachindex(rowp[i]) if haskey(pos, rowc[i][t])] for i in chain]
        Z, w = _vf_gauss_rule(length(chain), rule, Int(hash((seed, U, mm)) >> 2))
        push!(members, _VFMember(mm, chain, plist, [local_of(im[i]) for i in chain],
            [local_of(ild[i]) for i in chain], jrow, Z, w))
    end
    return CTSEMVLayout(nothing, d, at, pblocks, pblock, plocal, im, ild, rowp, rowc,
        members, rule)
end

"""The shaped family on unit `U`, one block of `f.d` coordinates: every
member's chain is the whole unit, and its nodes are the unit's product rule."""
function _vf_shaped_layout(laplace::CTSEMLaplaceObjective, U::Int, f::CTSEMVFamily,
    nodes::Int)
    blocks = laplace.units.blocks[U]
    (length(blocks) == 1 && f.d == laplace.units.dims[U]) ||
        throw(ArgumentError("the shaped family is for a unit of one block"))
    Z, w = _vf_rule_product(f.d, nodes)
    all1 = collect(1:f.p)
    members = [_VFMember(mm, collect(1:f.d), all1, Int[], Int[], Vector{Tuple{Int,Int}}[],
        Z, w) for mm in eachindex(laplace.units.members[U])]
    pblocks = [CTSEMLaplaceBlock(0, f.p, blocks[1].members, blocks[1].level, Int[])]
    return CTSEMVLayout(f, f.d, f.p, pblocks, fill(1, f.p), collect(1:f.p), Int[], Int[],
        Vector{Int}[], Vector{Int}[], members, :product)
end

# ---- a unit's terms --------------------------------------------------------------------

struct _VCtx
    theta::Vector{Float64}
    Ls::Vector{Matrix{Float64}}
    dL::Any
    positions::Vector{Vector{Int}}
end

function _vf_ctx(laplace::CTSEMLaplaceObjective, values::AbstractVector)
    theta = Vector{Float64}(_laplace_extend(laplace, collect(Float64, values)))
    spec = laplace.spec
    Ls = [Matrix{Float64}(M) for M in _laplace_popchols(theta, spec)]
    return _VCtx(theta, Ls, _laplace_level_chol_derivatives(theta, spec),
        [_laplace_level_positions(spec, l) for l in eachindex(spec.levels)])
end

"""The prior and entropy terms, `-E|u|^2 / 2 + E[log |du/dz|] + d / 2`: value,
gradient, and the negated Hessian. For the Gaussian tree family a vector, its
diagonal: `-E|u|^2 / 2 = -sum_i (m_i^2 + exp(2 l_i) + sum_j L_ij^2) / 2`
and the entropy `sum_i l_i`. For the shaped family a matrix: `-|u|^2 / 2` on
the unit's own nodes (`nd`, whose points and Jacobians the members' terms
use), the entropy on its fine one-dimensional rule (`_vf_entropy`) and the
shape prior; the Hessian only where `hessian`."""
function _vf_prior_entropy(lay::CTSEMVLayout, lam::Vector{Float64}, kappa::Float64,
    hessian::Bool, nd=nothing)
    if lay.shaped !== nothing
        f = lay.shaped
        ent = _VFEntropyAt(f)
        B = f.d / 2 + ent(lam)
        g = ForwardDiff.gradient(ent, lam)
        Hneg = hessian ? -ForwardDiff.hessian(ent, lam) : zeros(0, 0)
        for j in f.shape
            B -= kappa * lam[j]^2 / 2
            g[j] -= kappa * lam[j]
            hessian && (Hneg[j, j] += kappa)
        end
        Z = lay.members[1].Z
        w = lay.members[1].w
        L = hessian ? _vf_L(f, lam) : zeros(0, 0)
        for k in eachindex(w)
            u = view(nd.U, :, k)
            Ju = view(nd.J[k], 1:f.d, :)
            B -= w[k] * sum(abs2, u) / 2
            mul!(g, transpose(Ju), u, -w[k], 1.0)
            hessian || continue
            _ctsem_mulTN!(Hneg, Ju, Ju, w[k], true)
            if f.bend
                Hneg .+= w[k] .* ForwardDiff.hessian(_VFUAt(f, Z[:, k], Vector(u)), lam)
            else
                _vf_second!(Hneg, w[k], f, lam, L, view(Z, :, k), u)
            end
        end
        hessian && (Hneg .= (Hneg .+ transpose(Hneg)) ./ 2)
        return (B=B, g=g, Hneg=Hneg)
    end
    B = 0.0
    g = zeros(lay.p)
    Hneg = zeros(lay.p)
    for i in 1:lay.d
        q = lay.im[i]
        q == 0 && continue
        B += 0.5
        B -= lam[q]^2 / 2
        g[q] = -lam[q]
        Hneg[q] = 1.0
        q = lay.ild[i]
        e2 = exp(2 * lam[q])
        B += lam[q] - e2 / 2
        g[q] = 1 - e2
        Hneg[q] = 2 * e2
        for q in lay.rowp[i]
            B -= lam[q]^2 / 2
            g[q] = -lam[q]
            Hneg[q] = 1.0
        end
    end
    return (B=B, g=g, Hneg=Hneg)
end

"""A Gaussian member's chain at node `z`: its points and their Jacobian in the
member's parameters (`u_a = m_a + exp(l_a) z_a + sum_j L_aj z_j`)."""
function _vf_tree_point!(uc::Vector{Float64}, Jn::Matrix{Float64}, mem::_VFMember,
    lam::Vector{Float64}, z::AbstractVector)
    fill!(Jn, 0.0)
    @inbounds for a in eachindex(mem.chain)
        qm = mem.plist[mem.jm[a]]
        ql = mem.plist[mem.jld[a]]
        Laa = exp(lam[ql])
        acc = lam[qm] + Laa * z[a]
        Jn[a, mem.jm[a]] = 1.0
        Jn[a, mem.jld[a]] = Laa * z[a]
        for (b, t) in mem.jrow[a]
            acc += lam[mem.plist[t]] * z[b]
            Jn[a, t] = z[b]
        end
        uc[a] = acc
    end
    return uc
end

"""Unit `U`'s bound at the family's parameters `lam`: value, gradient in them,
each member's gradient in its own parameters, and with `curvature` each
member's Hessian in them; the prior and entropy terms' negated Hessian; the
gradient in the population parameters (`GE`, the extended vector); counts
of gradient and curvature passes. `B = -Inf` where a member cannot be
evaluated at some node."""
function _vf_unit_terms(V, U::Int, ctx::_VCtx, lam::Vector{Float64}, curvature::Bool)
    lay = V.layouts[U]
    laplace = V.laplace
    nx = length(ctx.theta)
    aws = _laplace_workspace!(laplace, Float64, nx)
    scratch = _continuation_scratch(laplace, nx)
    f = lay.shaped
    nd = f === nothing ? nothing : _vf_nodes(f, lam, lay.members[1].Z)
    # The shaped family's prior-and-entropy Hessian is formed with the members'
    # curvature and held with their shares (`_vf_solve_held`); the Gaussian
    # family's is a diagonal in closed form.
    pe = _vf_prior_entropy(lay, lam, V.kappa, curvature || f === nothing, nd)
    B = pe.B
    g = copy(pe.g)
    GE = zeros(nx)
    gth = zeros(nx)
    u = zeros(lay.d)
    gu = zeros(lay.d)
    gm = [zeros(length(mem.plist)) for mem in lay.members]
    Hm = curvature ? [zeros(length(mem.plist), length(mem.plist)) for mem in lay.members] :
        Matrix{Float64}[]
    Lsh = f === nothing ? zeros(0, 0) : _vf_L(f, lam)
    mode = _laplace_hmode(laplace)
    gp = 0
    hp = 0
    invalid = (B=-Inf, g=g, gpe=pe.g, gm=gm, Hm=Hm, Hneg=pe.Hneg, GE=GE, gpasses=gp,
        hpasses=hp)
    for (mi, mem) in enumerate(lay.members)
        k = length(mem.chain)
        np = length(mem.plist)
        offs = laplace.units.offsets[U][mem.member]
        uc = zeros(k)
        Jt = zeros(k, np)
        r = zeros(k)
        T1 = curvature ? zeros(k, np) : zeros(0, 0)
        for kk in eachindex(mem.w)
            z = view(mem.Z, :, kk)
            Jn = if f === nothing
                _vf_tree_point!(uc, Jt, mem, lam, z)
                Jt
            else
                uc .= view(nd.U, :, kk)
                view(nd.J[kk], 1:k, :)
            end
            @inbounds for (a, c) in enumerate(mem.chain)
                u[c] = uc[a]
                gu[c] = 0.0
            end
            fill!(gth, 0.0)
            ll = try
                _continuation_member!(gth, laplace, U, mem.member, ctx.theta, ctx.Ls, ctx.dL,
                    ctx.positions, u, aws, scratch, true)
            catch err
                err isa InterruptException && rethrow()
                -Inf
            end
            gp += 1
            isfinite(ll) || return invalid
            _laplace_loading_chain!(gu, scratch.grad, laplace.spec, ctx.Ls, offs)
            @inbounds for (a, c) in enumerate(mem.chain)
                r[a] = gu[c]
            end
            wk = mem.w[kk]
            B += wk * ll
            GE .+= wk .* gth
            mul!(gm[mi], transpose(Jn), r, wk, 1.0)
            curvature || continue
            Jw = try
                _laplace_columns_jacobian(laplace, U, ctx.theta, ctx.Ls, u, mem.chain,
                    [mem.member], mode, nothing)
            catch err
                err isa InterruptException && rethrow()
                return invalid
            end
            hp += 1
            Hll = zeros(k, k)
            @inbounds for b in 1:k, a in 1:k
                Hll[a, b] = (Jw[mem.chain[a], b] + Jw[mem.chain[b], a]) / 2
            end
            all(isfinite, Hll) || return invalid
            # The engine's small products: BLAS's matrix product takes a
            # process-wide lock on every call (CLAUDE.md, "Julia threads").
            _ctsem_mul!(T1, Hll, Jn)
            _ctsem_mulTN!(Hm[mi], Jn, T1, wk, true)
            if f === nothing
                @inbounds for a in 1:k
                    t = mem.jld[a]
                    Hm[mi][t, t] += wk * r[a] * exp(lam[mem.plist[t]]) * z[a]
                end
            elseif f.bend
                Hm[mi] .+= wk .* ForwardDiff.hessian(_VFUAt(f, Vector(z), copy(r)), lam)
            else
                _vf_second!(Hm[mi], wk, f, lam, Lsh, z, r)
            end
        end
        @inbounds for (t, q) in enumerate(mem.plist)
            g[q] += gm[mi][t]
        end
        curvature && (Hm[mi] .= (Hm[mi] .+ transpose(Hm[mi])) ./ 2)
    end
    (isfinite(B) && all(isfinite, g)) || return invalid
    return (B=B, g=g, gpe=pe.g, gm=gm, Hm=Hm, Hneg=pe.Hneg, GE=GE, gpasses=gp,
        hpasses=hp)
end

"""The negated Hessian in the family's parameters on the unit's tree
(`CTSEMBlockMatrix` over `pblocks`): each member's negated share, scattered
into its blocks and their couplings, plus the prior and entropy terms'."""
function _vf_assemble(lay::CTSEMVLayout, shares::Vector{Matrix{Float64}}, Hneg)
    M = CTSEMBlockMatrix(Float64, lay.pblocks)
    for (mi, mem) in enumerate(lay.members)
        S = shares[mi]
        for (tb, qb) in enumerate(mem.plist), (ta, qa) in enumerate(mem.plist)
            ba = lay.pblock[qa]
            bb = lay.pblock[qb]
            if ba == bb
                M.diag[ba][lay.plocal[qa], lay.plocal[qb]] += S[ta, tb]
            else
                slot = findfirst(==(bb), lay.pblocks[ba].ancestors)
                slot === nothing && continue
                M.coupling[ba][slot][lay.plocal[qa], lay.plocal[qb]] += S[ta, tb]
            end
        end
    end
    if Hneg isa AbstractVector
        for q in eachindex(Hneg)
            M.diag[lay.pblock[q]][lay.plocal[q], lay.plocal[q]] += Hneg[q]
        end
    elseif !isempty(Hneg)
        M.diag[1] .+= Hneg
    end
    return M
end

"""`M` (the negated Hessian on the parameters' tree) factored by the block
elimination (`_laplace_block_factor`), with a Levenberg shift where it is not
definite: `(factors, coupling, shifted)`, `factors === nothing` where no
shift made it factor. Solve with `_laplace_block_solve`."""
function _vf_block_factor(M::CTSEMBlockMatrix{Float64}, pblocks)
    F = _laplace_block_factor(M, pblocks)
    F[1] && return (F[3], F[4], false)
    top = 1.0
    for D in M.diag, i in axes(D, 1)
        top = max(top, abs(D[i, i]))
    end
    mu = 1e-8 * top
    for _ in 1:30
        Ms = _laplace_copy_blockmatrix(M)
        for D in Ms.diag, i in axes(D, 1)
            D[i, i] += mu
        end
        F = _laplace_block_factor(Ms, pblocks)
        F[1] && return (F[3], F[4], true)
        mu *= 10
    end
    return (nothing, nothing, true)
end

"""A Newton step on `M` (`_vf_block_factor`): `(step, shifted)`, `step ===
nothing` where no shift made it factor."""
function _vf_block_step(M::CTSEMBlockMatrix{Float64}, pblocks, g::Vector{Float64})
    fac, cpl, shifted = _vf_block_factor(M, pblocks)
    fac === nothing && return (nothing, true)
    return (_laplace_block_solve(fac, cpl, pblocks, g), shifted)
end

# A held share's SR1 update from a step `s` and its term's gradient's change
# `y` (negated: the share is the negated Hessian), skipped where the update's
# denominator is small against the step and the residual.
function _vf_sr1!(S::Matrix{Float64}, s::Vector{Float64}, y::Vector{Float64})
    rr = y .- S * s
    den = dot(rr, s)
    abs(den) > 1e-8 * norm(s) * norm(rr) || return S
    S .+= (rr * transpose(rr)) ./ den
    return S
end

"""Where the shaped family's Newton matrix is not definite and its step has
nothing left to gain, the direction of its most negative curvature: a
saddle of the bound, which a Levenberg step does not leave. `nothing`
otherwise, and on the tree family."""
function _vf_saddle_direction(lay::CTSEMVLayout, M::CTSEMBlockMatrix{Float64})
    lay.shaped === nothing && return nothing
    E = _ctsem_symeig(Matrix(Symmetric(M.diag[1])))
    i = argmin(E.values)
    E.values[i] < -1e-6 || return nothing
    return E.vectors[:, i]
end

"""Whether unit `U`'s members can be evaluated at their prior mean: a unit that
cannot is beyond any approximation at these parameters (an explosive drift,
a variance below zero), said at the cost of one point a member."""
function _vf_finite_at_zero(V, U::Int, ctx::_VCtx)
    laplace = V.laplace
    nx = length(ctx.theta)
    aws = _laplace_workspace!(laplace, Float64, nx)
    scratch = _continuation_scratch(laplace, nx)
    u = zeros(V.layouts[U].d)
    for mem in V.layouts[U].members
        ll = try
            _continuation_member!(Float64[], laplace, U, mem.member, ctx.theta, ctx.Ls,
                nothing, ctx.positions, u, aws, scratch, false)
        catch err
            err isa InterruptException && rethrow()
            -Inf
        end
        isfinite(ll) || return false
    end
    return true
end

"""A start every node of which is finite: the approximation shrunk towards the
prior, on gradient passes, or `nothing`."""
function _vf_finite_start(V, U::Int, ctx::_VCtx)
    lay = V.layouts[U]
    _vf_finite_at_zero(V, U, ctx) || return nothing
    for s in 1:12
        lam = zeros(lay.p)
        ild = lay.shaped === nothing ? filter(>(0), lay.ild) : lay.shaped.ild
        lam[ild] .= -s * log(2.0)
        e = _vf_unit_terms(V, U, ctx, lam, false)
        isfinite(e.B) && return lam
    end
    return nothing
end

"""Newton on the bound's exact Hessian (the members' curvature at every node
of every point it evaluates), the step capped, Armijo backtracking;
converged where half the decrement is under `tol` on a definite matrix. A
shaped unit at a saddle leaves along its most negative curvature. With
`handback` above zero it stops (`handed`) at the first point where half the
decrement on a definite matrix is under `handback` and not under `tol`,
handing that point and its curvature to the held solve (`_vf_solve_formed`)."""
function _vf_solve(V, U::Int, ctx::_VCtx, lam0::Vector{Float64}; handback::Float64=0.0)
    lay = V.layouts[U]
    lam = copy(lam0)
    gp = 0
    hp = 0
    e = _vf_unit_terms(V, U, ctx, lam, true)
    gp += e.gpasses
    hp += e.hpasses
    if !isfinite(e.B)
        start = _vf_finite_start(V, U, ctx)
        start === nothing && return (lam=lam, e=e, converged=false, gpasses=gp, hpasses=hp,
            shares=Matrix{Float64}[], iterations=0, capped=false, handed=false)
        lam = start
        e = _vf_unit_terms(V, U, ctx, lam, true)
        gp += e.gpasses
        hp += e.hpasses
        isfinite(e.B) || return (lam=lam, e=e, converged=false, gpasses=gp, hpasses=hp,
            shares=Matrix{Float64}[], iterations=0, capped=false, handed=false)
    end
    converged = lay.p == 0
    handed = false
    it = 0
    while !converged
        M = _vf_assemble(lay, [-H for H in e.Hm], e.Hneg)
        D, shifted = _vf_block_step(M, lay.pblocks, e.g)
        D === nothing && break
        dec = dot(e.g, D)
        if !shifted && dec / 2 >= V.tol && dec / 2 < handback
            handed = true
            break
        end
        escape = false
        if dec / 2 < V.tol
            if !shifted
                converged = true
                break
            end
            v = _vf_saddle_direction(lay, M)
            v === nothing && (converged = true; break)
            D = 0.5 .* (dot(v, e.g) < 0 ? -v : v)
            escape = true
        end
        it >= V.maxit && break
        it += 1
        big = maximum(abs, D)
        big > 5 && (D .*= 5 / big)
        slope = dot(e.g, D)
        alpha = 1.0
        accepted = false
        e1 = e
        lam1 = lam
        # The full step is formed with the curvature, which the next step
        # needs; a shorter trial on gradient passes alone, and the curvature
        # formed only at the one accepted. Formed at every trial, a unit
        # whose steps were cut paid a curvature (nodes times coordinates
        # lanes) for each rejected trial.
        for t in 1:30
            lam1 = lam .+ alpha .* D
            e1 = _vf_unit_terms(V, U, ctx, lam1, t == 1)
            gp += e1.gpasses
            hp += e1.hpasses
            need = escape ? 1e-12 * max(1.0, abs(e.B)) : 1e-4 * alpha * slope
            if isfinite(e1.B) && e1.B >= e.B + need
                # A curvature that is not finite rejects the trial, as it did
                # when every trial formed it.
                if t > 1
                    e1 = _vf_unit_terms(V, U, ctx, lam1, true)
                    gp += e1.gpasses
                    hp += e1.hpasses
                end
                if isfinite(e1.B)
                    accepted = true
                    break
                end
            end
            alpha /= 2
        end
        if !accepted
            converged = escape || dec / 2 < 1e-6
            break
        end
        lam, e = lam1, e1
    end
    return (lam=lam, e=e, converged=converged, gpasses=gp, hpasses=hp,
        shares=_vf_shares(lay, e), iterations=it, capped=!handed && it >= V.maxit,
        handed=handed)
end

"""The solve that forms the curvature where the held one cannot go on: Newton
on the exact Hessian until half its decrement is under `refresh`, then the
held solve from that point and its curvature (SR1 on gradient passes alone),
and where that converges the curvature formed once more at its end, where
Newton on it checks the maximum and leaves the exact curvature as the shares
the unit's next held solve starts from. A formed step costs the members'
curvature at every node, about ten held steps on the dance-of-leadership
model's dyads (curvature 170 ms a pass against a gradient's 10, dev4);
continued to `tol`, Newton took about five formed steps a dyad from its
Laplace approximation, its last few inside where the held solve converges.
Left with the held solve's SR1 shares, the evaluations after the first solve
at the estimate took 1.2-2 times as long."""
function _vf_solve_formed(V, U::Int, ctx::_VCtx, lam0::Vector{Float64})
    r = _vf_solve(V, U, ctx, lam0; handback=V.refresh)
    r.handed || return merge(r, (held=0,))
    h = _vf_solve_held(V, U, ctx, r.lam, r.shares; formed=false)
    (h.converged && !h.formed) || return (lam=h.lam, e=h.e, converged=h.converged,
        gpasses=r.gpasses + h.gpasses, hpasses=r.hpasses + h.hpasses, shares=h.shares,
        iterations=r.iterations + h.iterations, capped=h.capped, handed=false, held=h.held)
    f = _vf_solve(V, U, ctx, h.lam)
    return (lam=f.lam, e=f.e, converged=f.converged,
        gpasses=r.gpasses + h.gpasses + f.gpasses, hpasses=r.hpasses + h.hpasses + f.hpasses,
        shares=f.shares, iterations=r.iterations + h.iterations + f.iterations,
        capped=f.capped, handed=false, held=h.held)
end

# The shares a solve hands to the held one: each member's negated curvature,
# and for the shaped family the prior-and-entropy term's last.
_vf_shares(lay::CTSEMVLayout, e) = lay.shaped === nothing ? [-H for H in e.Hm] :
    vcat([-H for H in e.Hm], isempty(e.Hneg) ? Matrix{Float64}[] : [copy(e.Hneg)])

"""The inner solve with the members' shares of the curvature held: from where
they were last formed, stepping on gradient passes alone, each share updated
by SR1 from its member's gradient's change (as `_LaplacePSR1` holds the
Laplace route's; damped BFGS on shares made definite formed the curvature
more often on gD3, 67% of unit-evaluations against 48%); the prior and
entropy terms exact for the Gaussian family, and for the shaped family a
share of their own, held and updated alike. The curvature is formed afresh (`_vf_solve`) where the start's
decrement is above `refresh`, a step had to be cut below a quarter, or
`quasi` steps did not converge."""
function _vf_solve_held(V, U::Int, ctx::_VCtx, lam0::Vector{Float64},
    shares0::Vector{Matrix{Float64}}; fallback::Union{Nothing,Vector{Float64}}=nothing,
    alternative=nothing, formed::Bool=true)
    lay = V.layouts[U]
    lam = copy(lam0)
    shares = [copy(S) for S in shares0]
    gp = 0
    e = _vf_unit_terms(V, U, ctx, lam, false)
    gp += e.gpasses
    # A start that cannot be evaluated gives way to `fallback` (a predicted
    # start to the accepted approximation, `_vf_unit!`).
    if !isfinite(e.B) && fallback !== nothing
        lam = copy(fallback)
        e = _vf_unit_terms(V, U, ctx, lam, false)
        gp += e.gpasses
    end
    # Why it gave way to the formed curvature (`_VF_GAVE_WAY`).
    why = 4
    it = 0
    if isfinite(e.B)
        while true
            shaped = lay.shaped !== nothing
            shaped && length(shares) != length(lay.members) + 1 && break
            M = _vf_assemble(lay, shares, shaped ? shares[end] : e.Hneg)
            D, shifted = _vf_block_step(M, lay.pblocks, e.g)
            D === nothing && break
            dec = dot(e.g, D)
            if dec / 2 < V.tol && !shifted
                return (lam=lam, e=e, converged=true, gpasses=gp, hpasses=0, shares=shares,
                    formed=false, iterations=0, capped=false, held=it, why=0, laplace=false)
            end
            (it == 0 && dec / 2 > V.refresh) && (why = 1; break)
            it >= V.quasi && (why = 2; break)
            it += 1
            big = maximum(abs, D)
            big > 5 && (D .*= 5 / big)
            slope = dot(e.g, D)
            alpha = 1.0
            accepted = false
            lam1 = lam
            e1 = e
            for _ in 1:8
                lam1 = lam .+ alpha .* D
                e1 = _vf_unit_terms(V, U, ctx, lam1, false)
                gp += e1.gpasses
                if isfinite(e1.B) && e1.B >= e.B + 1e-4 * alpha * slope
                    accepted = true
                    break
                end
                alpha /= 2
            end
            (accepted && alpha >= 0.25) || (why = 3; break)
            for (mi, mem) in enumerate(lay.members)
                _vf_sr1!(shares[mi], lam1[mem.plist] .- lam[mem.plist], e.gm[mi] .- e1.gm[mi])
            end
            shaped && _vf_sr1!(shares[end], lam1 .- lam, e.gpe .- e1.gpe)
            lam, e = lam1, e1
        end
    end
    # A start too far from the maximum for the held curvature (`refresh`), or
    # one that cannot be evaluated, gives way to `alternative` (the unit's
    # Laplace approximation at the point, `_vf_unit!`) where its bound is the
    # higher. The exact solve that follows costs a curvature at every node a
    # step, and the alternative about a thirtieth of one: on the
    # dance-of-leadership model 0.25 raw units from the accepted
    # approximations every dyad's held start gave way and took 8.6 exact
    # steps on average, from the Laplace approximation at the estimate 3.9.
    swapped = false
    if alternative !== nothing && (why == 1 || !isfinite(e.B))
        alt = alternative()
        if alt !== nothing
            gp += alt.gpasses
            if !isfinite(e.B) || alt.B > e.B
                lam = alt.lam
                swapped = true
            end
        end
    end
    # Called from the formed solve (`formed = false`), whose curvature this
    # could not go on from, Newton runs to `tol`.
    r = formed ? _vf_solve_formed(V, U, ctx, lam) : _vf_solve(V, U, ctx, lam)
    return (lam=r.lam, e=r.e, converged=r.converged, gpasses=r.gpasses + gp,
        hpasses=r.hpasses, shares=r.shares, formed=true, iterations=r.iterations,
        capped=r.capped, held=it + (formed ? r.held : 0), why=why, laplace=swapped)
end

"""Why a unit's solve formed its curvature, as counted in `fallbacks`
(`ctsem_variational_info`): the held start's decrement was above `refresh`,
`quasi` held steps did not converge, a held step was cut below a quarter, the
held curvature gave no step or the start could not be evaluated, or the unit
had no held curvature yet."""
const _VF_GAVE_WAY = ("refresh", "quasi", "cut", "nostep", "none")

# ---- the objective ---------------------------------------------------------------------

"""
    CTSEMVariational

The variational objective over a Laplace objective's units (`laplace`, whose
spec, units, pool and hybrid hooks it uses): each unit's layout (its family
on its block tree), and the approximation and held curvature shares
accepted (`lam`, `shares`) and from the last evaluation (`*_trial`). See the
file's docstring.
"""
mutable struct CTSEMVariational{L} <: CTSEMOptimisable
    laplace::L
    layouts::Vector{CTSEMVLayout}
    lam::Vector{Vector{Float64}}
    shares::Vector{Vector{Matrix{Float64}}}
    lam_trial::Vector{Vector{Float64}}
    shares_trial::Vector{Vector{Matrix{Float64}}}
    accepted::Bool
    has_trial::Bool
    running::Bool
    tol::Float64
    kappa::Float64
    quasi::Int
    refresh::Float64
    maxit::Int
    unit_value::Vector{Float64}
    evaluations::Int
    gradient_passes::Int
    curvature_passes::Int
    curvature_formed::Int
    # Exact solves' Newton iterations, and those that stopped at `maxit`.
    exact_iterations::Int
    exact_capped::Int
    # Held steps, and why a unit's solve formed its curvature (`_VF_GAVE_WAY`).
    held_steps::Int
    # Solves of a unit with an approximation of its own that started from
    # its Laplace approximation at the point: far from the approximation, or
    # not converging from it (`_vf_unit!`).
    laplace_starts::Int
    fallbacks::Vector{Int}
    lbfgs::Union{Nothing,CTSEMLBFGSMemory}
    # Units whose family is chosen by need (`family = "auto"`, one block of two
    # or three coordinates): Gaussian, tried with the bending family where a
    # run stops (`_ctsem_take_search_modes!`), largest gain first, until what
    # the rest would gain together is under `need` nats.
    pending::Vector{Bool}
    need::Float64
    # The layouts and choices a new fit starts from (`ctsem_variational_reset!`).
    start::Tuple{Vector{CTSEMVLayout},Vector{Bool}}
    # Each unit's approximation's derivative in the free parameters, from the
    # last Hessian (`ctsem_hessian`), `nothing` before one or once a unit's
    # family changes; and the free parameters at the accepted approximations
    # and at the trial's. A unit's solves start from its accepted
    # approximation moved by the derivative (`_vf_unit!`).
    dlam::Any
    theta_acc::Vector{Float64}
    theta_trial::Vector{Float64}
    # The last evaluation kept as the trial, for the call that asks again at
    # the same point (`_vf_evaluate`), or `nothing`.
    last::Any
    # Whether each unit's solve at the last evaluation reached its tolerance.
    # An evaluation with a unit short of it is not converged, and the
    # optimiser refuses the point (`ctsem_evaluate`, `_ctsem_optimise_refusal`).
    converged::Vector{Bool}
end

"""
    ctsem_variational(laplace; family = "auto", rule = "auto", seed = 1,
        tol = 1e-8, kappa = 1e-3, quasi = 10, refresh = 5.0, maxit = 50,
        need = 0.05)

The variational objective over `laplace`'s units. `family = "auto"`: the
Gaussian family on each unit's block tree (`_vf_tree_layout`), except a unit
of one block and one coordinate, which is skewed (product Gauss-Hermite, 7
nodes), and a unit of one block and two or three coordinates, which is tried
with the bending family (5 nodes a coordinate) where a run stops: units take
it largest gain first until what the rest would gain together is under
`need` nats. A total of 0.05 that varies over a standard error moves the
estimate by about 0.05 of one, half the random-effects check's bar. "gauss" for the Gaussian
family everywhere; "skew" or "bend" for the shaped family on units of one
block and at most three coordinates (Gaussian elsewhere). `rule` = "product"
or "rot" fixes the Gaussian members' rule.
"""
function ctsem_variational(laplace::CTSEMLaplaceObjective; family::AbstractString="auto",
    rule::AbstractString="auto", seed::Integer=1, tol::Real=1e-8, kappa::Real=1e-3,
    quasi::Integer=10, refresh::Real=5.0, maxit::Integer=50, need::Real=0.05)
    family in ("auto", "gauss", "skew", "bend") ||
        throw(ArgumentError("family: auto, gauss, skew or bend"))
    rule in ("auto", "product", "rot") || throw(ArgumentError("rule: auto, product or rot"))
    _laplace_ensure_pool!(laplace)
    n = length(laplace.units.dims)
    layouts = CTSEMVLayout[]
    pending = fill(false, n)
    for U in 1:n
        d = laplace.units.dims[U]
        oneblock = length(laplace.units.blocks[U]) == 1 && 1 <= d <= 3
        shaped = oneblock && (family in ("skew", "bend") || (family == "auto" && d == 1))
        pending[U] = family == "auto" && oneblock && d >= 2
        lay = if shaped
            f = CTSEMVFamily(d, true; bend=family == "bend")
            _vf_shaped_layout(laplace, U, f, d == 1 ? 7 : 5)
        else
            _vf_tree_layout(laplace, U, Symbol(rule), Int(seed); reach=!pending[U])
        end
        push!(layouts, lay)
    end
    return CTSEMVariational(laplace, layouts, [zeros(l.p) for l in layouts],
        [Matrix{Float64}[] for _ in layouts], [zeros(l.p) for l in layouts],
        [Matrix{Float64}[] for _ in layouts], false, false, false, Float64(tol),
        Float64(kappa), Int(quasi), Float64(refresh), Int(maxit), fill(NaN, n), 0, 0, 0, 0,
        0, 0, 0, 0, zeros(Int, length(_VF_GAVE_WAY)), nothing, pending, Float64(need), (copy(layouts), copy(pending)), nothing,
        Float64[], Float64[], nothing, fill(true, n))
end

const _VF_LAPLACE_START = Ref(true)

"""
    ctsem_set_variational_laplace_start!(on)

Whether a unit with no approximation yet starts its solve from its Laplace
approximation (`_vf_laplace_start`, the default) or from the prior, the oracle.
Returns the previous setting.
"""
function ctsem_set_variational_laplace_start!(on::Bool)
    previous = _VF_LAPLACE_START[]
    _VF_LAPLACE_START[] = on
    return previous
end

"""The lower root of `M`'s inverse laid out on the unit's tree as the Gaussian
family's scale is (`_vf_tree_layout`): `R[b][c]`, block `b`'s rows on block
`c`'s columns, for `c` block `b` itself (lower triangular) or one of its
ancestors, so that `R R'` is `M`'s inverse. Blocks are eliminated deepest
first, each given its ancestors as the elimination leaves it: its own rows are
the root of its conditional covariance `D_b^-1`, and its rows on an
ancestor's columns are its regression on the ancestors, `-D_b^-1 C_b`, taken
through their rows. The tree's precision has no coupling between blocks on
different branches, and the root has none either, which is what the family
represents. A conditional curvature's eigenvalues are floored at the
soft-direction rule's node floor (`_LAPLACE_SOFT_NODE_CURVATURE_FLOOR`)."""
function _vf_tree_root(blocks::Vector{CTSEMLaplaceBlock}, M::CTSEMBlockMatrix{Float64})
    nb = length(blocks)
    D = [Matrix{Float64}(M.diag[b]) for b in 1:nb]
    C = [[Matrix{Float64}(c) for c in M.coupling[b]] for b in 1:nb]
    # A block's ancestors have fewer ancestors than it has: deepest first.
    order = sortperm([length(blk.ancestors) for blk in blocks]; rev=true)
    K = [Matrix{Float64}[] for _ in 1:nb]
    own = Vector{Matrix{Float64}}(undef, nb)
    for b in order
        anc = blocks[b].ancestors
        E = _ctsem_symeig(D[b])
        X0 = E.vectors * Diagonal(1 ./ max.(E.values, _LAPLACE_SOFT_NODE_CURVATURE_FLOOR)) *
            transpose(E.vectors)
        X = (X0 .+ transpose(X0)) ./ 2
        F = copy(X)
        _ctsem_cholesky!(F, size(F, 1)) ||
            throw(ArgumentError("a conditional covariance did not factor"))
        own[b] = Matrix(transpose(UpperTriangular(F)))
        K[b] = [-(X * C[b][t]) for t in eachindex(anc)]
        # The ancestors' curvature with this block eliminated.
        for t in eachindex(anc), t2 in eachindex(anc)
            a, a2 = anc[t], anc[t2]
            if a == a2
                D[a] .-= transpose(C[b][t]) * X * C[b][t]
            else
                s = findfirst(==(a2), blocks[a].ancestors)
                s === nothing && continue
                C[a][s] .-= transpose(C[b][t]) * X * C[b][t2]
            end
        end
    end
    R = [Dict{Int,Matrix{Float64}}() for _ in 1:nb]
    for b in reverse(order)
        anc = blocks[b].ancestors
        R[b][b] = own[b]
        for c in anc
            acc = zeros(blocks[b].size, blocks[c].size)
            for (t, a) in enumerate(anc)
                haskey(R[a], c) && (acc .+= K[b][t] * R[a][c])
            end
            R[b][c] = acc
        end
    end
    return R
end

"""The family's parameters at the Gaussian with mean `u` and scale `R`
(`_vf_tree_root`): on the tree family each held coordinate's mean, log
diagonal and row entries; on the shaped family its location and scale, its
shape parameters at zero, where it is that Gaussian."""
function _vf_root_parameters(lay::CTSEMVLayout, blocks::Vector{CTSEMLaplaceBlock},
    u::Vector{Float64}, R)
    lam = zeros(lay.p)
    f = lay.shaped
    if f !== nothing
        L = R[1][1]
        for i in 1:f.d
            lam[f.im[i]] = u[i]
            lam[f.ild[i]] = log(L[i, i])
            for j in 1:(i - 1)
                lam[f.ilo[i, j]] = L[i, j]
            end
        end
        return lam
    end
    blockof = zeros(Int, lay.d)
    localof = zeros(Int, lay.d)
    for (b, blk) in enumerate(blocks), il in 1:blk.size
        blockof[blk.offset + il] = b
        localof[blk.offset + il] = il
    end
    for i in 1:lay.d
        lay.im[i] == 0 && continue
        b = blockof[i]
        il = localof[i]
        lam[lay.im[i]] = u[i]
        lam[lay.ild[i]] = log(R[b][b][il, il])
        for t in eachindex(lay.rowp[i])
            j = lay.rowc[i][t]
            lam[lay.rowp[i][t]] = R[b][blockof[j]][il, localof[j]]
        end
    end
    return lam
end

# The approximation's scale halved, its mean kept.
function _vf_halve_scale!(lam::Vector{Float64}, lay::CTSEMVLayout)
    f = lay.shaped
    if f !== nothing
        for i in 1:f.d
            lam[f.ild[i]] -= log(2.0)
            for j in 1:(i - 1)
                lam[f.ilo[i, j]] /= 2
            end
        end
        return lam
    end
    for i in 1:lay.d
        lay.ild[i] == 0 && continue
        lam[lay.ild[i]] -= log(2.0)
        for q in lay.rowp[i]
            lam[q] /= 2
        end
    end
    return lam
end

"""Unit `U`'s first approximation: its Laplace approximation at `ctx.theta`,
the mean at the unit's Laplace mode and the scale the root of the inverse
curvature there (`_vf_tree_root`), halved until every node of the unit's rule
can be evaluated, with the gradient passes that took. `nothing` where the mode
or its curvature cannot be found or no halving gives a finite bound: the
solve then starts from the prior. Started from the prior, a unit whose
posterior lies far from it (the dance-of-leadership dyads, 32 effects, a
softest curvature 0.09 of the prior's) took Newton steps of a few
thousandths, capped at `maxit` with its bound 600 nats under the unit's
integral; from its Laplace approximation it converged in six
(`review/PLACED-frozen-draws-climb-2026-12-09.md`)."""
function _vf_laplace_start(V, U::Int, ctx::_VCtx)
    lay = V.layouts[U]
    laplace = V.laplace
    (lay.p == 0 || laplace.units.dims[U] == 0) && return nothing
    u = try
        m = _laplace_solve_unit_mode!(laplace, U, ctx.theta, ctx.Ls; retain=false)
        m.converged && all(isfinite, m.u) ? Vector{Float64}(m.u) : nothing
    catch err
        err isa InterruptException && rethrow()
        nothing
    end
    u === nothing && return nothing
    return _vf_laplace_approximation(V, U, ctx, u)
end

"""Unit `U`'s Laplace approximation at its maximum `u` as the family's
parameters (`_vf_root_parameters`), halved until every node of the unit's
rule can be evaluated, as `_vf_laplace_start` takes it at the search's mode
and `_vf_take_other_maxima!` at another maximum. `nothing` where the
curvature there is not finite or no halving gives a finite bound."""
function _vf_laplace_approximation(V, U::Int, ctx::_VCtx, u::Vector{Float64})
    lay = V.layouts[U]
    laplace = V.laplace
    R = try
        M = _laplace_unit_curvature(laplace, U, ctx.theta, ctx.Ls, u)
        ok = all(all(isfinite, B) for B in M.diag) &&
            all(all(isfinite, c) for row in M.coupling for c in row)
        ok ? _vf_tree_root(laplace.units.blocks[U], M) : nothing
    catch err
        err isa InterruptException && rethrow()
        nothing
    end
    R === nothing && return nothing
    lam = _vf_root_parameters(lay, laplace.units.blocks[U], u, R)
    gp = 0
    for h in 0:12
        h > 0 && _vf_halve_scale!(lam, lay)
        e = _vf_unit_terms(V, U, ctx, lam, false)
        gp += e.gpasses
        isfinite(e.B) && return (lam=lam, gpasses=gp, B=e.B)
    end
    return nothing
end

function _vf_unit!(V::CTSEMVariational, ctx::_VCtx, U::Int, unit::Vector{Float64},
    GE::Matrix{Float64}, gps::Vector{Int}, hps::Vector{Int}, formed::Vector{Bool},
    its::Vector{Int}, caps::Vector{Bool}, held::Vector{Int}, why::Vector{Int},
    convs::Vector{Bool}, rest::Vector{Bool})
    started = false
    first = isempty(V.shares[U])
    alternative = _VF_LAPLACE_START[] ? (() -> _vf_laplace_start(V, U, ctx)) : nothing
    r = if first
        # A unit with no approximation yet (all zeros, the prior) starts from
        # its Laplace approximation; one handed an approximation starts there.
        lam0 = V.lam[U]
        gp0 = 0
        if _VF_LAPLACE_START[] && all(iszero, lam0)
            st = _vf_laplace_start(V, U, ctx)
            st === nothing || ((lam0, gp0, started) = (st.lam, st.gpasses, true))
        end
        s = _vf_solve_formed(V, U, ctx, lam0)
        (lam=s.lam, e=s.e, gpasses=s.gpasses + gp0, hpasses=s.hpasses, shares=s.shares,
            formed=true, iterations=s.iterations, capped=s.capped, held=s.held,
            why=length(_VF_GAVE_WAY), converged=s.converged, laplace=started)
    elseif V.dlam !== nothing && _VF_PREDICT[] && length(V.theta_acc) == size(V.dlam[U], 2)
        # The accepted approximation moved by its derivative from the last
        # Hessian: near where that was formed, off the solved one by the
        # move's square, so its bound is off by the fourth power and many
        # units take no step -- the interval check's draws, a profile, the
        # probe's trials, the finish's steps. The accepted approximation is
        # the fallback where the start cannot be evaluated.
        n = length(V.theta_acc)
        start = V.lam[U] .+ V.dlam[U] * (view(ctx.theta, 1:n) .- V.theta_acc)
        _vf_solve_held(V, U, ctx, start, V.shares[U]; fallback=V.lam[U],
            alternative=alternative)
    else
        _vf_solve_held(V, U, ctx, V.lam[U], V.shares[U]; alternative=alternative)
    end
    # A unit with an approximation of its own that solved from its Laplace
    # approximation at the point (`_vf_solve_held`'s alternative).
    first || (rest[U] = r.laplace)
    started |= r.laplace
    # A solve that did not converge from the unit's approximation is solved
    # again from the unit's Laplace approximation here, and takes that where
    # it converges. Where the first converges the unit keeps following its own
    # maximum. On the sign fixture of test-julia-variational.R, at an estimate
    # with a loading's sd of 0.03, a mean 0.25 away put each person's
    # approximation 8 sds from its maximum and every solve stopped at `maxit`.
    if !r.converged && _VF_LAPLACE_START[] && !started
        st = _vf_laplace_start(V, U, ctx)
        if st !== nothing
            s = _vf_solve_formed(V, U, ctx, st.lam)
            if s.converged && isfinite(s.e.B)
                rest[U] = true
                r = (lam=s.lam, e=s.e, gpasses=r.gpasses + st.gpasses + s.gpasses,
                    hpasses=r.hpasses + s.hpasses, shares=s.shares, formed=true,
                    iterations=r.iterations + s.iterations, capped=r.capped,
                    held=r.held + s.held, why=r.why, converged=true, laplace=true)
            end
        end
    end
    gps[U] = r.gpasses
    hps[U] = r.hpasses
    formed[U] = r.formed
    its[U] = r.iterations
    caps[U] = r.capped
    held[U] = r.held
    why[U] = r.why
    convs[U] = r.converged
    isfinite(r.e.B) || return false
    V.lam_trial[U] = r.lam
    V.shares_trial[U] = r.shares
    unit[U] = r.e.B
    GE[:, U] .= r.e.GE
    return true
end

function _vf_commit!(V::CTSEMVariational)
    V.has_trial || return nothing
    for U in eachindex(V.lam)
        V.lam[U] = copy(V.lam_trial[U])
        V.shares[U] = V.shares_trial[U]
    end
    V.theta_acc = copy(V.theta_trial)
    V.accepted = true
    return nothing
end

"""
    ctsem_variational_evaluate(V, values; gradient = true, units = false)

The bound summed over units with the prior, and its gradient; per unit the
bounds (`unit_loglik`) and, with `units`, each unit's gradient (its weight
applied, the prior not). Every unit is solved from the accepted
approximations; the result is the trial until the optimiser accepts it
(`_ctsem_anchor_here!`). Outside an optimisation nothing is kept, except that
a first evaluation's approximations become the accepted ones.
"""
function ctsem_variational_evaluate(V::CTSEMVariational, values::AbstractVector;
    gradient::Bool=true, units::Bool=false, coreset::Union{Nothing,CTSEMCoreset}=nothing,
    keep::Bool=coreset === nothing)
    if !keep
        kept = (copy(V.lam_trial), copy(V.shares_trial), V.has_trial, copy(V.unit_value),
            copy(V.theta_trial))
        r = _vf_evaluate(V, values, gradient, units, coreset, false)
        V.lam_trial, V.shares_trial, V.has_trial, V.unit_value, V.theta_trial = kept
        return r
    end
    return _vf_evaluate(V, values, gradient, units, coreset, true)
end

function _vf_evaluate(V::CTSEMVariational, values::AbstractVector, gradient::Bool,
    units::Bool, coreset::Union{Nothing,CTSEMCoreset}, keep::Bool)
    # Asked again at the point the last evaluation kept, with nothing evaluated
    # or changed since, the answer is that evaluation's: its value came with
    # its gradient, whether or not the gradient was asked for. L-BFGS asks for
    # the gradient at a step it accepted on its value alone, and solving every
    # unit again from the accepted approximations doubled such a step's cost
    # (the depressiveness model's 1,000-woman analogue: 25 s twice).
    reuse = keep && coreset === nothing && !units
    if reuse && _vf_reusable(V, values)
        return V.last.r
    end
    V.last = nothing
    laplace = V.laplace
    npar = length(values)
    nunits = length(V.layouts)
    V.evaluations += 1
    bad = (value=-Inf, gradient=zeros(npar), unit_loglik=fill(NaN, nunits),
        unit_gradient=zeros(npar, units ? nunits : 0), converged=false)
    ctx = try
        _vf_ctx(laplace, values)
    catch err
        err isa InterruptException && rethrow()
        nothing
    end
    ctx === nothing && return bad
    # A coreset's units alone, each at the coreset's weight in place of its own.
    us = coreset === nothing ? collect(1:nunits) : coreset.units
    wts = if coreset === nothing
        [_laplace_unit_weight(laplace, U) for U in 1:nunits]
    else
        w = zeros(nunits)
        w[coreset.units] .= coreset.weights
        w
    end
    nx = length(ctx.theta)
    unit = fill(NaN, nunits)
    GE = zeros(nx, nunits)
    gps = zeros(Int, nunits)
    hps = zeros(Int, nunits)
    formed = fill(false, nunits)
    its = zeros(Int, nunits)
    caps = fill(false, nunits)
    held = zeros(Int, nunits)
    why = zeros(Int, nunits)
    convs = fill(true, nunits)
    rest = fill(false, nunits)
    ok = _laplace_parallel(laplace, us) do U
        return _vf_unit!(V, ctx, U, unit, GE, gps, hps, formed, its, caps, held, why,
            convs, rest)
    end
    V.laplace_starts += count(rest)
    V.converged[us] .= convs[us]
    V.gradient_passes += sum(gps)
    V.curvature_passes += sum(hps)
    V.curvature_formed += count(formed)
    V.exact_iterations += sum(its)
    V.exact_capped += count(caps)
    V.held_steps += sum(held)
    for k in eachindex(V.fallbacks)
        V.fallbacks[k] += count(==(k), why)
    end
    (ok && all(U -> isfinite(unit[U]), us)) || return bad
    if keep
        V.has_trial = true
        V.unit_value = unit
        V.theta_trial = collect(Float64, values)
        (!V.running && !V.accepted) && _vf_commit!(V)
    end
    prior = _ctsem_log_prior(laplace.objective, ctx.theta)
    gp = zeros(nx)
    _ctsem_log_prior_gradient!(gp, laplace.objective, ctx.theta)
    G = GE .* transpose(wts)
    gradient = (vec(sum(G; dims=2)) .+ gp)[1:npar]
    r = (value=sum(wts[U] * unit[U] for U in us; init=0.0) + prior,
        gradient=gradient, unit_loglik=unit,
        unit_gradient=units ? G[1:npar, :] : zeros(npar, 0), converged=all(convs[us]))
    reuse && (V.last = (n=V.evaluations, x=collect(Float64, values), tol=V.tol,
        trial=V.theta_trial, r=r))
    return r
end

# Whether the last evaluation answers one at `values`: no evaluation since (any
# counts one, and a stage that puts its own state back replaces the trial),
# the same point and tolerance, and the trial it kept still in place. What
# changes the approximations otherwise forgets it (`V.last = nothing`).
_vf_reusable(V::CTSEMVariational, values::AbstractVector) = V.last !== nothing &&
    V.last.n == V.evaluations && V.has_trial && V.last.trial === V.theta_trial &&
    V.last.tol == V.tol && V.last.x == values

# The overshoot probe's screen (`CTSEMProbeScreen`, laplace_coreset.jl) samples
# the units' bounds: a few units at a time, with their weights, and every
# unit's gradient at the estimate, none of it touching the trial the
# optimiser holds. On AnomAuth's 800 persons the unscreened trials were 141 s
# of a 227 s fit.
_ctsem_probe_units(V::CTSEMVariational) = V
_coreset_units(V::CTSEMVariational) = length(V.layouts)
_laplace_unit_weight(V::CTSEMVariational, U::Integer) = _laplace_unit_weight(V.laplace, U)
_laplace_coreset(V::CTSEMVariational, units::AbstractVector, weights::AbstractVector) =
    _laplace_coreset(V.laplace, units, weights)
# The prior's term, which sits outside the units.
_ctsem_screen_prior(V::CTSEMVariational, x::AbstractVector) =
    _ctsem_screen_prior(V.laplace, x)

function _laplace_coreset_try(V::CTSEMVariational, x::Vector{Float64}, gradient::Bool,
    coreset::Union{Nothing,CTSEMCoreset}; scores::Union{Nothing,Matrix{Float64}}=nothing)
    r = try
        ctsem_variational_evaluate(V, x; gradient=gradient, units=scores !== nothing,
            coreset=coreset, keep=false)
    catch err
        _ctsem_must_propagate(err) && rethrow()
        nothing
    end
    (r === nothing || !r.converged || !isfinite(r.value)) && return nothing
    if scores !== nothing
        scores .= transpose(r.unit_gradient)
        all(isfinite, scores) || return nothing
    end
    return r
end

"""Counts (evaluations, gradient and curvature passes a member's node, how
many times a unit's curvature was formed) and each unit's shape: its
coordinates, its members' nodes in all, its family and rule."""
function ctsem_variational_info(V::CTSEMVariational)
    lay = V.layouts
    return (evaluations=V.evaluations, gradient_passes=V.gradient_passes,
        curvature_passes=V.curvature_passes, curvature_formed=V.curvature_formed,
        exact_iterations=V.exact_iterations, exact_capped=V.exact_capped,
        held_steps=V.held_steps, laplace_starts=V.laplace_starts,
        unconverged=findall(!, V.converged),
        fallbacks=copy(V.fallbacks), fallback_reasons=collect(String, _VF_GAVE_WAY),
        units=length(lay), dims=[l.d for l in lay], parameters=[l.p for l in lay],
        blocks=[length(l.pblocks) for l in lay],
        nodes=[sum(length(m.w) for m in l.members; init=0) for l in lay],
        skewed=[l.shaped !== nothing && any(l.shaped.skew) for l in lay],
        bending=[l.shaped !== nothing && l.shaped.bend for l in lay],
        pending=copy(V.pending), rules=[String(l.rule) for l in lay])
end

"""
    _ctsem_take_search_modes!(V::CTSEMVariational, x, found)

Where a run stops by its own rule at `x`: a unit with another maximum takes
the approximation solved from it where its bound is higher
(`_vf_take_other_maxima!`), and then the family choice
(`_vf_take_families!`). The change to the objective at `x` sends the run on
from there with its curvature pairs, as the Laplace route's search for other
maxima does, up to the run's mode rounds. `NaN` where neither has anything to
try.
"""
function _ctsem_take_search_modes!(V::CTSEMVariational, x::AbstractVector, found)
    V.last = nothing
    a = _vf_take_other_maxima!(V, x, found)
    b = _vf_take_families!(V, x)
    units = a.units + b.units
    change = (isnan(a.change) ? 0.0 : a.change) + (isnan(b.change) ? 0.0 : b.change)
    units == 0 && (change = isnan(a.change) && isnan(b.change) ? NaN : 0.0)
    return (change=change, units=units, joined=units, maxima=a.units, families=b.units)
end

"""
    _vf_take_other_maxima!(V, x, found)

Where a run stops at `x`: a search of the Laplace objective underneath for
each unit's maxima, random starts included (`_laplace_with_random_starts`),
and for a unit with more than one, its bound solved from the Laplace
approximation at each maximum other than the one its approximation's mean is
nearest (`_vf_laplace_approximation`). A bound is under the unit's integral
whatever the approximation, so the higher one is the better approximation:
taken largest gain first, until what the rest would gain together is under
`V.need` nats, as the family choice takes its units. Every maximum of such a
unit goes into the known modes (`found`), so that the random-effects check
and every later objective built for the fit reach it. A unit's first
approximation is the Laplace approximation at the one maximum a plain search
returns, and its solve follows wherever that leads: on the affect pilot at
one Laplace fit's estimate two of the eight persons known to have several
maxima had a higher bound from another maximum's approximation, by 1.12 and
0.03 nats, and at another fit's estimate none did; the search took 31 s and
a start of every unit 20 s there (dev1, 10 threads;
`CT-SEM/scripts/variational-refined-units-maxima-search-2026-12/`).
Returns the change to the objective at `x` and the units that took one,
`NaN` and 0 where the search could not be made.
"""
function _vf_take_other_maxima!(V::CTSEMVariational, x::AbstractVector, found)
    laplace = V.laplace
    n = length(V.layouts)
    n == 0 && return (change=NaN, units=0)
    xv = collect(Float64, x)
    searched = try
        _laplace_with_random_starts(laplace, xv) do
            ctsem_laplace_evaluate(laplace, xv; gradient=false)
        end
    catch err
        _ctsem_must_propagate(err) && rethrow()
        nothing
    end
    searched === nothing && return (change=NaN, units=0)
    maxima = Vector{Vector{Vector{Float64}}}(undef, n)
    for U in 1:n
        list = Vector{Float64}[]
        if !isempty(laplace.modes[U])
            push!(list, copy(laplace.modes[U]))
            append!(list, Vector{Float64}[copy(m) for m in laplace.alt_modes[U]])
            # A nested unit's blocks' other maxima, as maxima of the whole
            # unit at its mode (`_laplace_block_expand`).
            isempty(laplace.block_modes) || append!(list, Vector{Float64}[
                _laplace_block_expand(laplace.units.blocks[U], laplace.modes[U], e)
                for e in laplace.block_modes[U]])
        end
        maxima[U] = list
    end
    several = Int[U for U in 1:n if length(maxima[U]) > 1 && V.layouts[U].p > 0]
    isempty(several) && return (change=0.0, units=0)
    if found !== nothing
        for U in several, m in maxima[U]
            _ctsem_known_add!(laplace, U, m, found)
        end
    end
    ctx = _vf_ctx(laplace, xv)
    gains = fill(-Inf, n)
    cand = Vector{Any}(undef, n)
    _laplace_parallel(laplace, several) do U
        local lay, base, mean, near, best, top
        lay = V.layouts[U]
        base = isempty(V.shares[U]) ? _vf_solve(V, U, ctx, V.lam[U]) :
            _vf_solve_held(V, U, ctx, V.lam[U], V.shares[U])
        isfinite(base.e.B) || return true
        mean = _vf_unit_moments(lay, V.lam[U])[1]
        near = argmin([_laplace_maxabsdiff(m, mean) for m in maxima[U]])
        best = nothing
        top = base.e.B
        for (k, m) in enumerate(maxima[U])
            k == near && continue
            st = _vf_laplace_approximation(V, U, ctx, m)
            st === nothing && continue
            s = _vf_solve_formed(V, U, ctx, st.lam)
            (s.converged && isfinite(s.e.B) && s.e.B > top) || continue
            best = s
            top = s.e.B
        end
        best === nothing && return true
        gains[U] = top - base.e.B
        cand[U] = best
        return true
    end
    todo = Int[U for U in several if gains[U] > 0]
    change = 0.0
    units = 0
    left = sum(gains[U] for U in todo; init=0.0)
    for U in sort(todo; by=U -> -gains[U])
        left > V.need || break
        left -= gains[U]
        c = cand[U]
        V.lam[U] = copy(c.lam)
        V.shares[U] = c.shares
        V.lam_trial[U] = copy(c.lam)
        V.shares_trial[U] = c.shares
        change += _laplace_unit_weight(laplace, U) * gains[U]
        units += 1
    end
    units > 0 && (V.dlam = nothing)
    return (change=change, units=units)
end

"""
    _vf_take_families!(V, x)

Where a run stops at `x`: each unit whose family is chosen by
need and still Gaussian fits the bending family there from its Gaussian
approximation (whose parameters are the bending family's first ones, so the
bound starts where the Gaussian's is). Units take it largest gain first,
until what the rest would gain together is under `V.need` nats. The change to
the objective at `x` sends the run on from there with its curvature pairs, as
the Laplace route's search for other maxima does, up to the run's mode
rounds. A unit that does not take it stays a candidate at the run's later
stops: tried once only, gD3's units were tried where L-BFGS first stopped,
far from the optimum, and 25 of 60 that bend at the optimum stayed Gaussian
(0.94 nats). On gD3 every unit gained at the optimum (median 0.05 nats); on
gD1 none gained more than 0.005, 0.07 in all. Returns the change and the units
that took it, `NaN` and 0 where no unit is a candidate.
"""
function _vf_take_families!(V::CTSEMVariational, x::AbstractVector)
    todo = findall(V.pending)
    isempty(todo) && return (change=NaN, units=0)
    laplace = V.laplace
    ctx = _vf_ctx(laplace, x)
    gains = fill(-Inf, length(V.layouts))
    cand = Vector{Any}(undef, length(V.layouts))
    _laplace_parallel(laplace, todo) do U
        lay0 = V.layouts[U]
        base = isempty(V.shares[U]) ? _vf_solve(V, U, ctx, V.lam[U]) :
            _vf_solve_held(V, U, ctx, V.lam[U], V.shares[U])
        isfinite(base.e.B) || return true
        lay = _vf_bend_layout(laplace, U, lay0.d)
        lam0 = vcat(base.lam, zeros(lay.p - lay0.p))
        # Solved on the bending layout without touching the unit's own.
        trial = _VFOne(V, U, lay)
        s = _vf_solve(trial, U, ctx, lam0)
        isfinite(s.e.B) || return true
        gains[U] = s.e.B - base.e.B
        cand[U] = (lay=lay, lam=s.lam, shares=s.shares)
        return true
    end
    # Largest gain first, until what the rest would gain together is under
    # `V.need`: each unit's gain is of one sign, so a rule per unit leaves their
    # sum, which grows with the units (gD1's 60 units left 0.07 nats under a
    # bar of 0.005 a unit; 3,000 like them would leave 3.5).
    change = 0.0
    units = 0
    left = sum(max(gains[U], 0.0) for U in todo)
    for U in sort(todo; by=U -> -gains[U])
        (left > V.need && gains[U] > 0) || break
        left -= gains[U]
        V.pending[U] = false
        c = cand[U]
        V.layouts[U] = c.lay
        V.lam[U] = copy(c.lam)
        V.shares[U] = c.shares
        V.lam_trial[U] = copy(c.lam)
        V.shares_trial[U] = c.shares
        change += _laplace_unit_weight(laplace, U) * gains[U]
        units += 1
    end
    units == 0 && return (change=0.0, units=0)
    V.dlam = nothing
    return (change=change, units=units)
end

_ctsem_search_note(::CTSEMVariational, taken) = @sprintf(
    "where the run stopped %d unit(s) took an approximation from another of their maxima and %d the bending family, moving the objective by %+.3g; the run goes on",
    taken.maxima, taken.families, taken.change)

# A view of the objective with one unit's layout replaced, for solving a
# candidate family without touching the unit's own (`_vf_unit_terms` and the
# solves read `layouts`, `laplace` and the settings alone).
struct _VFOne{L}
    laplace::L
    layouts::Dict{Int,CTSEMVLayout}
    tol::Float64
    kappa::Float64
    quasi::Int
    refresh::Float64
    maxit::Int
end
_VFOne(V::CTSEMVariational, U::Int, lay::CTSEMVLayout) = _VFOne(V.laplace,
    Dict(U => lay), V.tol, V.kappa, V.quasi, V.refresh, V.maxit)

"""
    ctsem_variational_reset!(V)

Forgets every unit's approximation, held curvature and family choice, and the
linear term, so the next optimisation starts each unit from the prior on its
starting family: a new fit on an objective R had cached.
"""
function ctsem_variational_reset!(V::CTSEMVariational)
    layouts, pending = V.start
    V.layouts = copy(layouts)
    V.pending = copy(pending)
    for U in eachindex(V.layouts)
        V.lam[U] = zeros(V.layouts[U].p)
        V.shares[U] = Matrix{Float64}[]
        V.lam_trial[U] = zeros(V.layouts[U].p)
        V.shares_trial[U] = Matrix{Float64}[]
    end
    V.accepted = false
    V.has_trial = false
    V.running = false
    V.lbfgs = nothing
    V.dlam = nothing
    V.theta_acc = Float64[]
    V.theta_trial = Float64[]
    V.evaluations = V.gradient_passes = V.curvature_passes = V.curvature_formed = 0
    V.exact_iterations = V.exact_capped = V.held_steps = V.laplace_starts = 0
    fill!(V.fallbacks, 0)
    return nothing
end

"""
    ctsem_variational_snapshot(V)
    ctsem_variational_restore!(V, snapshot)

`V`'s accepted state copied, and put back: each unit's family (its layout),
approximation and held curvature, the point they were accepted at, the last
Hessian's derivative of them and the units still to be tried with the
bending family. For R to take back a stage it does not keep
(`.ctBackendCorrectResult()`): the stages after an optimisation evaluate
outside a run, from the accepted state, and without this they started from
the rejected stage's. On AnomAuth a rejected run-off left the accepted
approximations 80 raw units from the estimate, and the interval check's draws
cost 0.63 s each against 0.036 from the estimate's. Restoring forgets the
trial and L-BFGS's memory, which belong to the stage taken back.
"""
# Mutable, so the R bridge hands it back as a reference rather than
# translating its layouts.
mutable struct CTSEMVariationalSnapshot
    state::Any
end

function ctsem_variational_snapshot(V::CTSEMVariational)
    return CTSEMVariationalSnapshot((layouts=copy(V.layouts), lam=[copy(l) for l in V.lam],
        shares=[[copy(S) for S in sh] for sh in V.shares], theta_acc=copy(V.theta_acc),
        dlam=V.dlam === nothing ? nothing : [copy(D) for D in V.dlam],
        pending=copy(V.pending), accepted=V.accepted))
end

function ctsem_variational_restore!(V::CTSEMVariational, kept::CTSEMVariationalSnapshot)
    snapshot = kept.state
    V.layouts = copy(snapshot.layouts)
    V.pending = copy(snapshot.pending)
    for U in eachindex(V.layouts)
        V.lam[U] = copy(snapshot.lam[U])
        V.shares[U] = [copy(S) for S in snapshot.shares[U]]
        V.lam_trial[U] = copy(snapshot.lam[U])
        V.shares_trial[U] = [copy(S) for S in snapshot.shares[U]]
    end
    V.theta_acc = copy(snapshot.theta_acc)
    V.dlam = snapshot.dlam === nothing ? nothing : [copy(D) for D in snapshot.dlam]
    V.accepted = snapshot.accepted
    V.has_trial = false
    V.running = false
    V.lbfgs = nothing
    return nothing
end

"""
    ctsem_variational_choose!(V, values)

What a run takes where it stops (`_ctsem_take_search_modes!`): other maxima's
approximations and the family choice, made at `values`; for a caller outside
an optimisation.
"""
ctsem_variational_choose!(V::CTSEMVariational, values::AbstractVector) =
    _ctsem_take_search_modes!(V, collect(Float64, values), nothing)

# ---- a fit's approximations, kept with it -----------------------------------------------

# A unit's bending family, as the family by need takes it.
_vf_bend_layout(laplace::CTSEMLaplaceObjective, U::Int, d::Int) =
    _vf_shaped_layout(laplace, U, CTSEMVFamily(d, true; bend=true), 5)

# Which of its two families a unit holds: 0 the one it starts on, 1 the bending
# family the family by need gave it.
_vf_kind(V::CTSEMVariational, U::Int) = V.layouts[U] === V.start[1][U] ? 0 : 1

"""
    _ctsem_anchor_modes(V::CTSEMVariational; known = true)

The accepted approximations, reported as a run's modes are
(`_ctsem_fit_modes`), so that R keeps them on the fit as its modes
(R/ctJuliaFitModes.R) and every stage that reads the fit holds them (`ctsem_laplace_hold_modes!`):
unit `units[j]`'s family (`_vf_kind`) and then its parameters, in column `j`
of a NaN-padded matrix. A column is `1 + p` long against a unit's `d` effects,
so a Laplace objective, which takes a mode only at its unit's length, passes
over them. Nothing before the first accepted point.
"""
function _ctsem_anchor_modes(V::CTSEMVariational; known::Bool=true)
    V.accepted || return nothing
    n = length(V.layouts)
    n == 0 && return nothing
    values = fill(NaN, 1 + maximum(l -> l.p, V.layouts), n)
    for U in 1:n
        values[1, U] = _vf_kind(V, U)
        values[1 .+ (1:length(V.lam[U])), U] .= V.lam[U]
    end
    return (units=collect(1:n), values=values)
end

# The approximations that columns of `modes` give (`_ctsem_anchor_modes`):
# each unit's family and parameters where a column fits it.
function _vf_state_from(V::CTSEMVariational, units::AbstractVector, modes::AbstractMatrix)
    n = length(V.layouts)
    M = Matrix{Float64}(modes)
    layouts = copy(V.layouts)
    lam = [copy(l) for l in V.lam]
    pending = copy(V.pending)
    given = fill(false, n)
    for (j, U) in enumerate(units)
        (1 <= U <= n && j <= size(M, 2) && !given[U]) || continue
        col = _laplace_known_column(M, j)
        (length(col) >= 2 && all(isfinite, col)) || continue
        kind = round(Int, col[1])
        start = V.start[1][U]
        lay = if kind == 0
            start
        elseif kind == 1 && V.start[2][U]
            V.layouts[U] === start ? _vf_bend_layout(V.laplace, U, start.d) : V.layouts[U]
        else
            continue
        end
        length(col) - 1 == lay.p || continue
        layouts[U] = lay
        lam[U] = col[2:end]
        pending[U] = kind == 0 && V.start[2][U]
        given[U] = true
    end
    return (layouts=layouts, lam=lam, pending=pending, given=given, count=count(given))
end

# Puts approximations in place as the accepted ones at the free parameters
# `at`, their held curvature to be formed afresh. Where every unit is given
# what the objective already accepts, nothing changes, the held curvature and
# the last Hessian's derivative included. Returns whether anything changed.
function _vf_put_state!(V::CTSEMVariational, s, at::Vector{Float64})
    changed = !V.accepted
    for U in eachindex(V.layouts)
        s.given[U] || continue
        V.accepted && s.layouts[U] === V.layouts[U] && s.lam[U] == V.lam[U] && continue
        changed = true
        V.layouts[U] = s.layouts[U]
        V.pending[U] = s.pending[U]
        V.lam[U] = copy(s.lam[U])
        V.shares[U] = Matrix{Float64}[]
        V.lam_trial[U] = copy(s.lam[U])
        V.shares_trial[U] = Matrix{Float64}[]
    end
    changed || return false
    V.dlam = nothing
    V.theta_acc = copy(at)
    V.accepted = true
    V.has_trial = false
    return true
end

"""
    ctsem_variational_start!(V, values, units, modes)

Starts an objective that has accepted nothing from a fit's approximations
(`_ctsem_anchor_modes`, kept on the fit as its modes), at the fit's estimate
`values`. R does this where it builds the objective for a stored fit, so a
reader in a new session starts each unit from the fit's own approximation
rather than solving it from the prior, which at width is most of a fit and
on a unit with two optima need not find the fit's. A resume from a
checkpoint starts so too (`_ctsem_anchor_start!`). Returns the units
started, 0 where the objective has accepted approximations already.
"""
function ctsem_variational_start!(V::CTSEMVariational, values::AbstractVector,
    units::AbstractVector, modes::AbstractMatrix)
    V.accepted && return 0
    s = _vf_state_from(V, units, modes)
    s.count > 0 && _vf_put_state!(V, s, collect(Float64, values))
    return s.count
end

# The state each hold replaced (`ctsem_laplace_hold_modes!`), innermost last,
# and whether it replaced anything.
const _VF_HOLDS = IdDict{Any,Vector{Any}}()
const _VF_HOLDS_LOCK = ReentrantLock()

"""
    ctsem_laplace_hold_modes!(V::CTSEMVariational, values, units, modes)
    ctsem_laplace_release_modes!(V::CTSEMVariational)

Holds a variational fit's approximations (`_ctsem_anchor_modes`, kept on the
fit as its modes) as the accepted ones, at the fit's estimate `values`, until
the release. Every evaluation of a stage that reads the fit then starts each
unit from the fit's own approximation, so the value is the parameters' given
the fit, in any session and after any other stage on the objective, as the
Laplace route's held modes make its value. A unit whose bound has two optima
follows the one its start leads to. Where the objective already holds them
(the session that fitted), nothing changes. The release puts back what the
hold replaced. Returns the units held.
"""
function ctsem_laplace_hold_modes!(V::CTSEMVariational, values::AbstractVector,
    units::AbstractVector, modes::AbstractMatrix)
    s = _vf_state_from(V, units, modes)
    s.count == 0 && return 0
    kept = ctsem_variational_snapshot(V)
    changed = _vf_put_state!(V, s, collect(Float64, values))
    lock(_VF_HOLDS_LOCK) do
        push!(get!(() -> Any[], _VF_HOLDS, V), (kept, changed))
    end
    return s.count
end

function ctsem_laplace_release_modes!(V::CTSEMVariational)
    left, under = lock(_VF_HOLDS_LOCK) do
        stack = get(_VF_HOLDS, V, Any[])
        popped = isempty(stack) ? nothing : pop!(stack)
        isempty(stack) && delete!(_VF_HOLDS, V)
        (length(stack), popped)
    end
    if under !== nothing && under[2]
        lbfgs = V.lbfgs
        ctsem_variational_restore!(V, under[1])
        V.lbfgs = lbfgs
    end
    return left
end

# ---- the optimisable protocol -----------------------------------------------------------

function ctsem_evaluate(V::CTSEMVariational, values::AbstractVector; gradient::Bool=true,
    contributions::Bool=false, gradient_method=:adjoint)
    r = ctsem_variational_evaluate(V, values; gradient=gradient)
    # A unit short of its maximum has a bound that depends on where its solve
    # started, so the point is refused, as the Laplace route refuses one whose
    # inner mode did not converge (`_ctsem_optimise_refusal` names the units).
    # Taken, a capped unit's bound made the dance-of-leadership fit's value at
    # one point differ by 81 nats with the evaluations before it.
    value = r.converged ? r.value : NaN
    contributions || return (value=value, gradient=r.gradient)
    return (value=value, gradient=r.gradient,
        subject_loglik=_vf_subject_values(V, r.unit_loglik))
end

# Each subject's share of its unit's term, spread evenly over the unit's
# members as the Laplace route spreads its own (`ctsem_laplace_evaluate`): a
# unit with a study level does not decompose over its subjects.
function _vf_subject_values(V::CTSEMVariational, unit::Vector{Float64})
    out = fill(NaN, length(V.laplace.objective.subject_objectives))
    for (U, members) in enumerate(V.laplace.units.members)
        share = unit[U] / length(members)
        for i in members
            out[i] = share
        end
    end
    return out
end

"""
    ctsem_hessian(V, values; step = 1e-4, method = :implicit)

The fit's Hessian. The objective is `f(theta) = sum_U w_U max_lam B_U(theta,
lam)` plus the prior, so its Hessian is `sum_U w_U (B_tt + B_tl M_U^-1 B_lt)`
(`M_U = -B_ll`, definite at the optimum) plus the prior's: `B_tt` and `B_lt`
by central differences of the envelope gradient and of the gradient in `lam`
with each unit's approximation held where it is solved at `values`, and
`M_U` the exact curvature there, factored on the unit's tree
(`_vf_block_factor`). No inner solve runs at the difference points, so no
solve's tolerance decides whether a unit's approximation moves with them.
Differencing solved gradients (`method = :differenced`, the oracle) leaves a
unit's approximation fixed wherever the step's decrement, about `h^2 B_tl
M^-1 B_lt`, falls under the inner tolerance, and that unit then contributes
the fixed approximation's curvature, which is stiffer. A column visits only
the units that read its parameter: a nonzero envelope gradient at `values`
or at a point moved in every coordinate (`_laplace_reader_point`). Leaves
each unit's approximation as a linear function of the parameters, `D_U =
M_U^-1 B_lt`, to start the solves that follow (`V.dlam`, `_vf_unit!`).
Falls back to the oracle where a unit cannot be
evaluated beside `values` or its curvature does not factor.
"""
function ctsem_hessian(V::CTSEMVariational, values::AbstractVector; chunk::Integer=0,
    progress=nothing, step::Real=1e-4, method::Symbol=:implicit)
    method === :differenced && return _vf_hessian_differenced(V, values; step=step)
    method === :implicit || throw(ArgumentError("method: :implicit or :differenced"))
    x = collect(Float64, values)
    n = length(x)
    h = Float64(step)
    laplace = V.laplace
    nunits = length(V.layouts)
    kept = (copy(V.lam_trial), copy(V.shares_trial), V.has_trial, copy(V.unit_value),
        copy(V.theta_trial))
    r0 = _vf_evaluate_solved(V, x; gradient=false)
    lam = [copy(l) for l in V.lam_trial]
    V.lam_trial, V.shares_trial, V.has_trial, V.unit_value, V.theta_trial = kept
    isfinite(r0.value) || return _vf_hessian_differenced(V, x; step=step)
    ctx = _vf_ctx(laplace, x)
    nx = length(ctx.theta)
    ctxy = _vf_ctx(laplace, _laplace_reader_point(x, h))
    wts = [_laplace_unit_weight(laplace, U) for U in 1:nunits]
    facs = Vector{Any}(nothing, nunits)
    G0 = zeros(nx, nunits)
    Gy = zeros(nx, nunits)
    ok = _laplace_parallel(laplace, 1:nunits) do U
        lay = V.layouts[U]
        # A unit with no family parameters (every effect integrated by the
        # filter) still has its curvature in the parameters, `B_tt`; it has
        # no approximation to move.
        e = _vf_unit_terms(V, U, ctx, lam[U], lay.p > 0)
        isfinite(e.B) || return false
        G0[:, U] .= e.GE
        if lay.p > 0
            fac, cpl, _ = _vf_block_factor(_vf_assemble(lay, [-H for H in e.Hm], e.Hneg),
                lay.pblocks)
            fac === nothing && return false
            facs[U] = (fac, cpl)
        end
        ey = _vf_unit_terms(V, U, ctxy, lam[U], false)
        isfinite(ey.B) ? (Gy[:, U] .= ey.GE) : fill!(view(Gy, :, U), 1.0)
        return true
    end
    ok || return _vf_hessian_differenced(V, x; step=step)
    readers = (view(G0, 1:n, :) .!= 0) .| (view(Gy, 1:n, :) .!= 0)
    Htt = zeros(n, n)
    Blt = [zeros(V.layouts[U].p, n) for U in 1:nunits]
    col = zeros(nx, nunits)
    gpp = zeros(nx)
    gpm = zeros(nx)
    for j in 1:n
        xp = copy(x)
        xp[j] += h
        xm = copy(x)
        xm[j] -= h
        ctxp = _vf_ctx(laplace, xp)
        ctxm = _vf_ctx(laplace, xm)
        us = [U for U in 1:nunits if readers[j, U]]
        okj = _laplace_parallel(laplace, us) do U
            ep = _vf_unit_terms(V, U, ctxp, lam[U], false)
            em = _vf_unit_terms(V, U, ctxm, lam[U], false)
            (isfinite(ep.B) && isfinite(em.B)) || return false
            Blt[U][:, j] .= (ep.g .- em.g) ./ (2 * h)
            col[:, U] .= wts[U] .* (ep.GE .- em.GE) ./ (2 * h)
            return true
        end
        okj || return _vf_hessian_differenced(V, x; step=step)
        for U in us
            Htt[:, j] .+= view(col, 1:n, U)
        end
        fill!(gpp, 0.0)
        fill!(gpm, 0.0)
        _ctsem_log_prior_gradient!(gpp, laplace.objective, ctxp.theta)
        _ctsem_log_prior_gradient!(gpm, laplace.objective, ctxm.theta)
        Htt[:, j] .+= (view(gpp, 1:n) .- view(gpm, 1:n)) ./ (2 * h)
    end
    H = Htt
    D = Vector{Matrix{Float64}}(undef, nunits)
    for U in 1:nunits
        lay = V.layouts[U]
        D[U] = zeros(lay.p, n)
        facs[U] === nothing && continue
        js = findall(view(readers, :, U))
        fac, cpl = facs[U]
        for j in js
            D[U][:, j] .= _laplace_block_solve(fac, cpl, lay.pblocks, Blt[U][:, j])
        end
        H[js, js] .+= wts[U] .* (transpose(Blt[U][:, js]) * D[U][:, js])
    end
    V.dlam = D
    return (H .+ transpose(H)) ./ 2
end

const _VF_PREDICT = Ref(true)

"""
    ctsem_set_variational_predict!(on)

Whether a unit's solves start from its accepted approximation moved by its
derivative in the parameters from the last Hessian (`ctsem_hessian`,
`_vf_unit!`); off, from the accepted approximation. The oracle for the
predicted starts.
"""
ctsem_set_variational_predict!(on::Bool) = (_VF_PREDICT[] = on; nothing)

"""
    ctsem_variational_tolerance!(V, tol)

Sets the tolerance each unit's approximation is solved to (`V.tol`, on half
the Newton decrement) and returns the one it replaces. The interval check on
a variational fit solves its draws roughly (`.ctVariationalRoughCheck()` in
R): on gD3 at 1e-8 72% of its unit-evaluations formed their curvature after
held steps that gave way, and the check took three times the Laplace fit.
"""
function ctsem_variational_tolerance!(V::CTSEMVariational, tol::Real)
    old = V.tol
    V.tol = Float64(tol)
    return old
end

"""`ctsem_variational_evaluate` at a point where every unit must reach its
maximum, a Hessian's: where one does not, the units are solved again with four
and then sixteen times `maxit`, as a Laplace Hessian's point is
(`_laplace_hessian_point`)."""
function _vf_evaluate_solved(V::CTSEMVariational, x::AbstractVector; kwargs...)
    r = ctsem_variational_evaluate(V, x; kwargs...)
    budget = V.maxit
    try
        for k in 1:2
            r.converged && break
            V.maxit = budget * 4^k
            V.last = nothing
            r = ctsem_variational_evaluate(V, x; kwargs...)
        end
    finally
        V.maxit = budget
    end
    return r
end

"""The fit's Hessian by central differences of the exact gradient, every unit
solved from the accepted approximations at each point: the oracle for
`ctsem_hessian`'s implicit one."""
function _vf_hessian_differenced(V::CTSEMVariational, values::AbstractVector;
    step::Real=1e-4)
    x = collect(Float64, values)
    n = length(x)
    H = zeros(n, n)
    # The differences leave the trial where it was: the optimiser's next
    # accepted point is not one of them.
    kept = (copy(V.lam_trial), copy(V.shares_trial), V.has_trial, copy(V.unit_value),
        copy(V.theta_trial))
    for j in 1:n
        xp = copy(x)
        xp[j] += step
        xm = copy(x)
        xm[j] -= step
        gpl = _vf_evaluate_solved(V, xp).gradient
        gmi = _vf_evaluate_solved(V, xm).gradient
        H[:, j] .= (gpl .- gmi) ./ (2 * step)
    end
    V.lam_trial, V.shares_trial, V.has_trial, V.unit_value, V.theta_trial = kept
    return (H .+ transpose(H)) ./ 2
end

"""The Laplace objective's stationary start at `values`
(`ctsem_stationary_horizon`)."""
ctsem_stationary_horizon(V::CTSEMVariational, values::AbstractVector) =
    ctsem_stationary_horizon(V.laplace, values)

"""Each unit's gradient (its weight applied) with its share of the prior, as
the Laplace route's rows carry theirs."""
function ctsem_subject_gradients(V::CTSEMVariational, values::AbstractVector;
    prior::Bool=true, sink::Union{Nothing,AbstractVector}=nothing)
    n = length(values)
    r = ctsem_variational_evaluate(V, values; units=true)
    sink === nothing || copyto!(sink, r.unit_loglik)
    isfinite(r.value) || return (value=r.value, scores=fill(NaN, length(V.layouts), n))
    S = Matrix(transpose(r.unit_gradient))
    if prior
        theta = _laplace_extend(V.laplace, collect(Float64, values))
        Sx = zeros(size(S, 1), length(theta))
        Sx[:, 1:n] .= S
        _ctsem_prior_scores!(Sx, V.laplace.objective, theta,
            _laplace_unit_of_subject(V.laplace))
        S = Sx[:, 1:n]
    end
    return (value=r.value, scores=S)
end

_ctsem_optimise_label(::CTSEMVariational) = "variational"
_ctsem_finish_curvature(::CTSEMVariational) = :chord
_ctsem_hessian_cost(::CTSEMVariational, npar::Integer) = 2 * Int(npar)
ctsem_hessian_source(::CTSEMVariational) =
    "central differences of the gradient with each unit's approximation held, and each unit's exact curvature"
_ctsem_gradient_values(V::CTSEMVariational) = _ctsem_gradient_values(V.laplace)
_ctsem_lbfgs_held(V::CTSEMVariational) = V.lbfgs
_ctsem_lbfgs_hold!(V::CTSEMVariational, memory::CTSEMLBFGSMemory) =
    (V.lbfgs = memory; nothing)
_ctsem_params(V::CTSEMVariational) = _ctsem_params(V.laplace)
_ctsem_saturated_for(V::CTSEMVariational, minimizer) =
    _laplace_saturated_parameters(V.laplace, minimizer)
# `inner_converged` and `inner_failures` as the Laplace route reports them, for
# each unit's maximisation of its bound: R warns when the first is not true,
# and a result without it read as not converged on every variational fit.
_ctsem_optimise_result_extra(V::CTSEMVariational, final, log) =
    (variational=ctsem_variational_info(V), inner_converged=all(V.converged),
        inner_failures=count(!, V.converged))

# Within an optimisation each evaluation starts from the approximations the
# last accepted point left; the per-step callback accepts the last
# evaluation's. A run on an objective with none accepted -- a new session's,
# a resume from a checkpoint -- starts from the approximations it is handed
# (`_ctsem_anchor_modes`, as a checkpoint keeps them), where it is handed any.
function _ctsem_anchor_start!(V::CTSEMVariational, x::AbstractVector;
    resume_units=nothing, resume_values=nothing)
    resume_units === nothing || resume_values === nothing ||
        ctsem_variational_start!(V, x, resume_units, resume_values)
    if !V.accepted
        # A run's first solves start furthest from their maxima, and a unit
        # that stops at `maxit` there makes the start refused: they take four
        # times the budget, as a capped Laplace point is evaluated again with
        # more (`_laplace_hessian_point`).
        budget = V.maxit
        V.maxit = 4 * budget
        try
            ctsem_variational_evaluate(V, x)
        finally
            V.maxit = budget
        end
    end
    V.running = true
    return nothing
end

function _ctsem_optimise_refusal(V::CTSEMVariational)
    failed = findall(!, V.converged)
    isempty(failed) && return ""
    return string(": the variational approximation did not converge for unit",
        length(failed) == 1 ? " " : "s ", join(failed, ", "), " of ",
        length(V.converged))
end

function _ctsem_anchor_here!(V::CTSEMVariational)
    V.running || return nothing
    _vf_commit!(V)
    return nothing
end

_ctsem_anchor_finish!(V::CTSEMVariational, x) = (V.running = false; nothing)

function ctsem_laplace_clear_anchors!(V::CTSEMVariational)
    V.running = false
    return nothing
end

# The Laplace route's entry points R calls on the fit's objective, for a
# variational fit's (`intoverpop = 'variational'`).
ctsem_laplace_optimize(V::CTSEMVariational, start::AbstractVector;
    nested_gradient::Bool=false, kwargs...) = ctsem_optimize(V, start; kwargs...)

ctsem_laplace_hessian(V::CTSEMVariational, values::AbstractVector; step::Real=1e-4,
    kwargs...) = ctsem_hessian(V, values; step=step)

# A coreset or the units' scores are not taken here: refused by name rather
# than dropped, which would hand a caller the full objective as its coreset's.
function ctsem_laplace_evaluate(V::CTSEMVariational, values::AbstractVector;
    gradient::Bool=true, nested_gradient::Bool=false, coreset=nothing, scores=nothing)
    (coreset === nothing && scores === nothing) || throw(ArgumentError(
        "the variational objective takes no coreset or units' scores here"))
    return ctsem_variational_evaluate(V, values; gradient=gradient)
end

# ---- what a variational fit reports of the effects --------------------------------------

"""
    _vf_unit_mean(lay, lam)
    _vf_unit_draw(lay, lam, z)

A unit's approximation at its parameters `lam`: the mean of its effects, in the
unit's coordinates as a Laplace objective's modes are, and its effects at the
standard normal `z`. The Gaussian tree family's mean is its `m`; a shaped
family's is taken through its map on a product rule of 9 nodes a coordinate.
"""
_vf_unit_mean(lay::CTSEMVLayout, lam::AbstractVector) = first(_vf_unit_moments(lay, lam))

"""The mean and covariance of a unit's approximation: the Gaussian tree
family's in closed form, `u = m + R z` with `R` the scales on its diagonal and
the rows' loadings off it (`_vf_unit_draw`); the shaped family's through its
map on the same product rule as the mean."""
function _vf_unit_moments(lay::CTSEMVLayout, lam::AbstractVector)
    if lay.shaped === nothing
        d = lay.d
        R = zeros(Float64, d, d)
        for i in 1:d
            R[i, i] = lay.ild[i] == 0 ? 1.0 : exp(lam[lay.ild[i]])
            for t in eachindex(lay.rowp[i])
                R[i, lay.rowc[i][t]] += lam[lay.rowp[i][t]]
            end
        end
        C = zeros(Float64, d, d)
        _ctsem_mulNT!(C, R, R)
        return Float64[q == 0 ? 0.0 : lam[q] for q in lay.im], C
    end
    f = lay.shaped
    Z, w = _vf_rule_product(f.d, 9)
    m = zeros(f.d)
    C = zeros(f.d, f.d)
    for k in axes(Z, 2)
        u = _vf_map_generic(f, lam, view(Z, :, k))[1]
        for b in 1:f.d
            m[b] += w[k] * u[b]
            for a in 1:f.d
                C[a, b] += w[k] * u[a] * u[b]
            end
        end
    end
    for b in 1:f.d, a in 1:f.d
        C[a, b] -= m[a] * m[b]
    end
    return m, C
end

function _vf_unit_draw(lay::CTSEMVLayout, lam::AbstractVector, z::AbstractVector)
    lay.shaped === nothing || return collect(Float64, _vf_map_generic(lay.shaped, lam, z)[1])
    u = Float64[(lay.im[i] == 0 ? 0.0 : lam[lay.im[i]]) +
        (lay.ild[i] == 0 ? 1.0 : exp(lam[lay.ild[i]])) * z[i] for i in 1:lay.d]
    for i in 1:lay.d, t in eachindex(lay.rowp[i])
        u[i] += lam[lay.rowp[i][t]] * z[lay.rowc[i][t]]
    end
    return u
end

# Each unit's approximation at `values`, solved from the accepted ones as an
# evaluation outside a run solves them, and nothing kept.
function _vf_solved(V::CTSEMVariational, values::AbstractVector)
    kept = (copy(V.lam_trial), copy(V.shares_trial), V.has_trial, copy(V.unit_value),
        copy(V.theta_trial))
    r = _vf_evaluate(V, collect(Float64, values), false, false, nothing, false)
    lam = [copy(l) for l in V.lam_trial]
    V.lam_trial, V.shares_trial, V.has_trial, V.unit_value, V.theta_trial = kept
    r.converged || throw(ErrorException(
        "the variational bound cannot be evaluated at these parameters"))
    return lam
end

# Each subject's raw vector, before TI-predictor effects, at its unit's
# effects `us[U]`, with the levels inside `from_level` left out; the
# deviations its filter integrates at their conditional modes given those
# effects, as `ctsem_laplace_subject_values` puts them at the modes, and with
# `rng` a draw from their conditional posterior about them.
function _vf_shifted_values(V::CTSEMVariational, theta::Vector{Float64},
    Ls::Vector{Matrix{Float64}}, us, from_level::Integer; rng=nothing)
    laplace = V.laplace
    shifted = _laplace_shifted_values(laplace, theta, Ls, U ->
        _laplace_restrict_levels(laplace, U, us[U], from_level))
    h = laplace.objective.params.hybrid
    (from_level <= 1 && _hybrid_on(h)) || return shifted
    lv = laplace.spec.levels[1]
    B = _hybrid_dev_map(h, lv, theta)
    aws = _laplace_workspace!(laplace, Float64, length(theta))
    for U in eachindex(laplace.units.members)
        hook = _hybrid_member_modes(laplace, U, theta, Ls, us[U], aws)
        if hook === nothing
            for i in laplace.units.members[U]
                shifted[i, :] .= NaN
            end
            continue
        end
        for (m, i) in enumerate(laplace.units.members[U])
            d = copy(hook.dhat[m])
            if rng !== nothing && !isempty(d)
                F = cholesky(Symmetric((hook.A[m] .+ transpose(hook.A[m])) ./ 2); check=false)
                issuccess(F) && (d .+= F.U \ randn(rng, length(d)))
            end
            for (c, k) in enumerate(hook.items[m]), p in axes(B, 1)
                b = B[p, k]
                iszero(b) || (shifted[i, lv.re_index[p]] += b * d[c])
            end
        end
    end
    return shifted
end

"""
    ctsem_laplace_subject_values(V::CTSEMVariational, values; from_level = 1,
        ti_effects = true)

Each subject's own raw parameter vector on a variational fit: the population
vector shifted by the mean of its unit's approximation at `values` (solved
from the accepted approximations), the deviations its filter integrates at
their conditional modes given that, and then its TI-predictor effects. A
Laplace objective's method puts the effects at their modes; the approximation
is this fit's posterior of them, and where a unit's posterior is skewed or
bent (a wall, a random drift on short records) its mean and the mode differ.
`ti_effects` and `from_level` as there. `nsubjects x length(values)`.
"""
function ctsem_laplace_subject_values(V::CTSEMVariational, values::AbstractVector;
    from_level::Integer=1, ti_effects::Bool=true)
    laplace = V.laplace
    lam = _vf_solved(V, values)
    theta = _laplace_extend(laplace, collect(Float64, values))
    Ls = [Matrix{Float64}(M) for M in _laplace_popchols(theta, laplace.spec)]
    us = [_vf_unit_mean(V.layouts[U], lam[U]) for U in eachindex(lam)]
    shifted = _vf_shifted_values(V, theta, Ls, us, from_level)
    return ti_effects ? _laplace_add_ti_effects(laplace, shifted) : shifted
end

"""
    ctsem_laplace_subject_values(V::CTSEMVariational, draws, thetahat;
        ti_effects = true, conditional = false, seed = 1, from_level = 1)

Each subject's raw vector at every draw of the parameters, as the Laplace
objective's method of this form gives them: each unit's approximation at the
draw, linearised about `thetahat` by the last Hessian's derivative of it where
the objective holds one there (`V.dlam`) and otherwise held at `thetahat`'s,
and its mean, or with `conditional` a draw from it (plausible values); the
deviations the filter integrates at their conditional modes given the drawn
effects, and with `conditional` drawn from their conditional posterior. The
effects take `seed`'s stream alone, so the same seed at two `from_level`s
makes the same draw of them. `ndraws x nsubjects x npar`, NaN at a draw whose
population covariance does not factor (`_laplace_draw_popchols`).
"""
function ctsem_laplace_subject_values(V::CTSEMVariational, draws::AbstractMatrix,
    thetahat::AbstractVector; ti_effects::Bool=true, conditional::Bool=false,
    seed::Integer=1, from_level::Integer=1)
    laplace = V.laplace
    centre = collect(Float64, thetahat)
    n = length(centre)
    lam0 = _vf_solved(V, centre)
    linear = V.dlam !== nothing && V.accepted && length(V.theta_acc) == n &&
        _laplace_maxabsdiff(V.theta_acc, centre) <= 1e-8 * max(1.0, maximum(abs, centre))
    draws = _laplace_extend_rows(laplace, draws)
    rng = MersenneTwister(seed)
    rngd = MersenneTwister(hash((seed, :deviations)))
    nd = size(draws, 1)
    out = zeros(Float64, nd, length(laplace.objective.subject_objectives), size(draws, 2))
    for s in 1:nd
        theta = collect(Float64, view(draws, s, :))
        step = view(theta, 1:n) .- centre
        us = Vector{Vector{Float64}}(undef, length(V.layouts))
        for U in eachindex(V.layouts)
            lay = V.layouts[U]
            lam = linear ? V.lam[U] .+ V.dlam[U] * step : lam0[U]
            us[U] = conditional ? _vf_unit_draw(lay, lam, randn(rng, lay.d)) :
                _vf_unit_mean(lay, lam)
        end
        # NaN at a draw outside the support, as on the Laplace objective.
        chols = _laplace_draw_popchols(theta, laplace.spec)
        if chols === nothing
            out[s, :, :] .= NaN
            continue
        end
        Ls = [Matrix{Float64}(M) for M in chols]
        shifted = _vf_shifted_values(V, theta, Ls, us, from_level;
            rng=conditional ? rngd : nothing)
        out[s, :, :] = ti_effects ? _laplace_add_ti_effects(laplace, shifted) : shifted
    end
    return out
end

"""
    ctsem_kalman(V::CTSEMVariational, values; from_level = 1, subject_values = nothing,
        kwargs...)

The Laplace objective's Kalman pass at each subject's values from the fit's
approximations (`ctsem_laplace_subject_values` above) where the caller hands
none.
"""
function ctsem_kalman(V::CTSEMVariational, values::AbstractVector; from_level::Integer=1,
    subject_values::Union{Nothing,AbstractMatrix}=nothing, kwargs...)
    if subject_values === nothing
        subject_values = ctsem_laplace_subject_values(V, values; from_level=from_level,
            ti_effects=false)
    end
    return ctsem_kalman(V.laplace, values; from_level=from_level,
        subject_values=subject_values, kwargs...)
end

"""
    ctsem_laplace_sequential(V::CTSEMVariational, values; compact = false)

The Laplace objective's predictions from each subject's earlier rows
(laplace_sequential.jl), with the subject's effects at their approximation
given those rows: the unit's approximation fitted on the truncated record by
the fit's own inner Newton (`_vf_solve`), started from the one a row earlier,
and its mean and covariance in place of the mode and the inverse curvature.
The deviations the filter integrates sit at their conditional modes given that
mean (`_vf_sequential_joint`). Each row's log predictive density is the
difference of the unit's bounds with and without it, so a subject's rows sum
to its bound in the objective. The smoothed rows take the approximation given
the whole record.
"""
ctsem_laplace_sequential(V::CTSEMVariational, values::AbstractVector;
    compact::Bool=false, linear::Bool=false) =
    _laplace_sequential_run(V, V.laplace, values, compact, linear)

function _laplace_sequential_prep(V::CTSEMVariational, theta::Vector{Float64})
    spec = V.laplace.spec
    return _VCtx(theta, [Matrix{Float64}(M) for M in _laplace_popchols(theta, spec)],
        _laplace_level_chol_derivatives(theta, spec),
        [_laplace_level_positions(spec, l) for l in eachindex(spec.levels)])
end

function _laplace_sequential_unit!(out, V::CTSEMVariational, U::Integer,
    theta::Vector{Float64}, Ls::Vector{Matrix{Float64}}, offset::Integer,
    ::Type{S}, ctx::_VCtx) where {S}
    laplace = V.laplace
    # Folded initial means (`_hybrid_fold!`) as the Laplace path takes them; a
    # unit with no coordinate has nothing for the bound to approximate.
    fold = _hybrid_folds(laplace)
    if laplace.units.dims[U] == 0
        return fold ? _laplace_sequential_unit!(out, laplace, U, theta, Ls, offset, S) :
            _laplace_sequential_filtered!(out, laplace, U, theta, Ls, offset, S)
    end
    c = _laplace_sequential_shared(laplace, U, theta, S)
    so = laplace.objective.subject_objectives[c.i]
    saved = _laplace_unit_saved(laplace, U, so)
    full = saved.full
    T = size(full.data, 2)
    lay = V.layouts[U]
    d = laplace.units.dims[U]
    aws = _laplace_workspace!(laplace, Float64, length(theta))
    # The prior, N(0, I): where the approximation of the empty record is.
    lam = zeros(Float64, lay.p)
    observed = _laplace_sequential_observed(full)
    prevterm = 0.0
    prevmodes = nothing
    try
        for t in 0:T
            # A row with nothing observed leaves the approximation as it was;
            # the pass from the last observed row records it, as on the
            # Laplace path.
            if t >= 1 && !observed[t]
                out.llrow[offset + t] = 0.0
                continue
            end
            items = Int[]
            dhat = Float64[]
            foldcov = zeros(Float64, 0, 0)
            if t == 0
                u = zeros(Float64, d)
                Sigma = Matrix{Float64}(LinearAlgebra.I, d, d)
                if fold
                    items, dhat, foldcov = _laplace_sequential_fold_prior(c.hyb)
                end
            else
                _laplace_truncate!(so, full, t)
                s = _vf_solve(V, U, ctx, lam)
                isfinite(s.e.B) || continue
                lam = s.lam
                out.llrow[offset + t] = s.e.B - prevterm
                prevterm = s.e.B
                u, Sigma = _vf_unit_moments(lay, lam)
                if fold
                    modes = _hybrid_member_modes(laplace, U, theta, Ls, u, aws;
                        previous=prevmodes)
                    modes === nothing && continue
                    prevmodes = modes
                    items = modes.items[1]
                    dhat = modes.dhat[1]
                    foldcov = _laplace_sequential_inverse(modes.A[1])
                elseif c.hybrid
                    modes = _hybrid_member_modes(laplace, U, theta, Ls, u, aws)
                    modes === nothing && continue
                    items = modes.items[1]
                    dhat = modes.dhat[1]
                    Sigma = _vf_sequential_joint(laplace, U, theta, Ls, u, modes, Sigma)
                end
            end
            _laplace_sequential_rows!(out, laplace, U, theta, Ls, offset, S, c, so, full,
                t, T, u, items, dhat, Sigma; fold=fold, foldcov=foldcov,
                next=_laplace_sequential_next(observed, t))
        end
    finally
        _laplace_unit_restore!(laplace, U, so, saved)
    end
    return nothing
end

"""
The joint covariance of a unit's effects, `C` about their mean `u`, and the
observed deviations its filter integrates (`modes`, at their conditional modes
given `u`), ordered `u` then the deviations. Given the effects each deviation
is normal about its mode with precision `A`, the joint curvature's block over
the deviations, and the mode moves with the effects by `G = -A^-1 M_du`, so
the deviations' covariance is `A^-1 + G C G'` and their covariance with the
effects `G C`.
"""
function _vf_sequential_joint(laplace::CTSEMLaplaceObjective, U::Integer,
    theta::Vector{Float64}, Ls::Vector{Matrix{Float64}}, u::Vector{Float64}, modes,
    C::Matrix{Float64})
    d = length(u)
    dhat = modes.dhat[1]
    q = length(dhat)
    q == 0 && return C
    Mj = Matrix{Float64}(_hybrid_joint_curvature(laplace, U, theta, Ls, vcat(u, dhat),
        _hybrid_layout(d, modes.q)).diag[1])
    Ainv = _laplace_sequential_inverse(view(Mj, (d + 1):(d + q), (d + 1):(d + q)))
    G = zeros(Float64, q, d)
    @inbounds for b in 1:d, a in 1:q, e in 1:q
        G[a, b] -= Ainv[a, e] * Mj[d + e, b]
    end
    GC = zeros(Float64, q, d)
    _ctsem_mul!(GC, G, C)
    out = zeros(Float64, d + q, d + q)
    out[1:d, 1:d] .= C
    GCG = zeros(Float64, q, q)
    _ctsem_mulNT!(GCG, GC, G)
    @inbounds for b in 1:d, a in 1:q
        out[d + a, b] = GC[a, b]
        out[b, d + a] = GC[a, b]
    end
    @inbounds for b in 1:q, a in 1:q
        out[d + a, d + b] = Ainv[a, b] + GCG[a, b]
    end
    return out
end

# One draw of `ctsem_kalman_subject_matrices` on a variational fit's objective.
function _kalman_draw_subject_matrices(V::CTSEMVariational, draws::AbstractMatrix,
    d::Integer, subject_values, from_level::Integer)
    rows = subject_values === nothing ? nothing :
        Matrix{Float64}(view(subject_values, d, :, :))
    return ctsem_kalman(V, Vector{Float64}(view(draws, d, :)); from_level=from_level,
        subject_matrices=true, fields=["subject_loglik"],
        subject_values=rows).subject_matrices
end

# The plans made before a fit (substeps, relinearisation), generation, the
# mixture predictive from each subject's earlier rows (importance-sampled,
# whatever the proposal), and the random-effects check whose integral a
# variational fit reports, take the Laplace objective the bound is built on.
# Each subject's effects, the Kalman pass at them and the sequential
# predictions are the approximations' (above). What reads the objective's value per unit or
# per row -- LOO's unit terms, the score tests' Hessian columns and row
# scores -- reads the bound (variational_readers.jl); the joint samplers take
# the Laplace objective's joint target.
for f in (:ctsem_laplace_subject_values,
    :ctsem_laplace_sequential_mixture, :ctsem_laplace_population_deviations,
    :ctsem_laplace_deviation_layout, :ctsem_parameter_layout,
    :ctsem_state_dependent_cells, :ctsem_laplace_conditioning,
    :ctsem_auto_substeps, :ctsem_relin_plan, :ctsem_effect_information,
    :ctsem_generate, :ctsem_generate_draws, :ctsem_generate_states, :ctsem_kalman,
    :ctsem_laplace_coordinate_dimension, :ctsem_laplace_effect_draws,
    :ctsem_laplace_popcov, :ctsem_laplace_posterior_nodes, :ctsem_laplace_unit_dims,
    :ctsem_parameter_matrices, :ctsem_state_dimension, :ctsem_state_layout,
    :ctsem_state_trajectories)
    @eval $f(V::CTSEMVariational, args...; kwargs...) = $f(V.laplace, args...; kwargs...)
end

"""
    ctsem_laplace_check(V::CTSEMVariational, values; unit_scores = true, kwargs...)

The random-effects check at a variational fit's estimate: the Laplace
objective's (`ctsem_laplace_check` on `V.laplace`, whose integral the fit
reports), its `gradient` and `unit_gradient` taken against the bound's rather
than Laplace's. So they are the integral's minus the objective the fit
maximised, and the step the caller takes from them is the estimate's distance
from the integral's maximum, as on a Laplace fit. Read against Laplace's, a
variational fit on the nonlinear test model read 1.7 standard errors from an
estimate within 0.2 of the refined fit. Each unit's approximation there, its
mean and covariance (`_vf_unit_moments`), is a component of its draws'
proposal beside Laplace's normal (`_continuation_proposal_component`).
"""
function ctsem_laplace_check(V::CTSEMVariational, values::AbstractVector;
    unit_scores::Bool=true, kwargs...)
    x = collect(Float64, values)
    kept = (copy(V.lam_trial), copy(V.shares_trial), V.has_trial, copy(V.unit_value),
        copy(V.theta_trial))
    b = ctsem_variational_evaluate(V, x; units=unit_scores)
    proposals = Dict(U => _vf_unit_moments(V.layouts[U], V.lam_trial[U])
        for U in eachindex(V.layouts) if isfinite(b.unit_loglik[U]))
    V.lam_trial, V.shares_trial, V.has_trial, V.unit_value, V.theta_trial = kept
    isfinite(b.value) || throw(ErrorException(
        "the variational bound cannot be evaluated where the check was asked for"))
    against = (gradient=b.gradient,
        scores=unit_scores ? Matrix(transpose(b.unit_gradient)) : nothing)
    return ctsem_laplace_check(V.laplace, x; unit_scores=unit_scores, against=against,
        proposals=proposals, kwargs...)
end
