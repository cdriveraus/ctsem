# A nested unit's leaves integrate their own soft directions.
#
# The soft-direction quadrature (`_laplace_soft_quadrature_term`) corrects
# Laplace where a unit's curvature has a direction softer than the prior's:
# it integrates the softest direction at three nodes and the rest by Laplace at
# each. On a nested unit, persons in a study, that direction is nearly always
# one person's: on the affect pilot's study units 90-97% of it lay in a single
# person's block and at most 3.5% in the study's. Taken over the whole unit,
# that one person put the whole study on the rule -- its nodes and its reverse
# pass over every member, three trace passes a gradient -- where with the
# study's effects as parameters only that person paid it; and where two
# persons were soft, it integrated one mixed direction and left the rest on
# Laplace, or floored the pair.
#
# Laplace's term on a nested unit factors by the blocks: with the leaves
# (blocks no other lies under) eliminated first,
#
#     logdet M = logdet E + sum_b logdet M_bb,
#
# `M_bb` leaf `b`'s curvature given the rest of the unit at its mode and `E`
# the rest's curvature with the leaves eliminated (its Schur complement). The
# unit's term is
#
#     T = (1 - w) (T_lap + sum_b S_b) + w T_whole,
#
# `w` the band's weight at `E`'s smallest eigenvalue
# (`_laplace_rest_lowest`), so that the whole unit's rule `T_whole` takes
# over as the rest turns soft, and `S_b` leaf `b`'s correction: the soft rule's
# term on the leaf's lifted problem less that problem's Laplace term
# (`_laplace_leaf_lifted`), zero where the problem's eigenvalues are above the
# band.
#
# The lifted problem is the leaf and its ancestors, the rest of the unit
# entering by its Laplace quadratic in the ancestors' coordinates `a`: the leaf's
# members' log likelihood less the coordinates' prior, plus `g'(a - c) - (a -
# c)' P (a - c) / 2`, `c` the ancestors' coordinates at the unit's maximum,
# `P` the curvature on them of everything outside the leaf (the unit's `M`
# with every other block eliminated, less the leaf's members' and the prior's
# part), and `g` the slope that makes the unit's maximum the problem's own.
# Its curvature at the maximum is `M` with every block but the leaf and its
# ancestors eliminated, and its smallest eigenvalue on the leaf is the leaf's
# with the rest of the unit free to move, `kappa_b`, the smallest of `K_b =
# M_bb - M_bA (M/b)_AA^-1 M_Ab`. The rule's direction is held to the leaf's
# coordinates (`_laplace_soft_restricted`): `K_b`'s eigenvector, along which
# the problem's profile has curvature `kappa_b`. Each node starts where the
# ancestors follow the leaf and takes its Newton step with them free, so the
# rule integrates the leaf's soft direction with the rest of the unit
# following it, at the cost of the leaf's members, and the nodes' curvature
# floor is in the model's own units. A leaf with no ancestor of positive size
# keeps its own problem.
#
# The problem was first posed with the ancestors' coordinates scaled by 1000,
# which made its softest direction the leaf's but put the nodes' floor at
# 0.25e-6 on the ancestors in the model's units. Away from the optimum the
# floor bound there, and the correction grew with the scale: at one point on
# a couples' fit's path a leaf's was 6.7 nats at 1000, 0.9 at 10 and 0.27 at 3,
# where the whole unit's rule moved Laplace's term by 0.03, and three fits of
# four ran away to log posteriors of 1e12 and more.
#
# The quadratic stands for a likelihood, which has a maximum, and can have
# none itself: where the rest of the unit curves upward in the ancestors'
# coordinates (other members' dynamics near instability) and the leaf's
# members alone hold the maximum there, `P` is negative beyond the prior's
# curvature. At a node the leaf's curvature falls, and the step then gains
# along the quadratic without bound. On a path of the couples' model `I + P`
# had eigenvalues of -18 to -1326, corrections reached 2e3 to 9e8 nats, and 4
# fits of 24 ran away. So `I + P`, the ancestors' prior and quadratic
# together, is floored as the nodes' curvature is (`_laplace_lifted_floored`).
# At 12 of the model's estimates its smallest eigenvalue was 0.15 to 0.92 and the
# floor moved a unit's term by at most 0.006.
#
# The leaf's rule given the rest held at its mode, which this replaced, was
# right where the rest holds still as the leaf moves. On the affect pilot `E`'s
# smallest eigenvalue was 2.4-10.5, 0-3 persons a study were soft, and their
# `kappa_b` was 0.85-0.99 of their eigenvalue given the study. On a model of
# couples observed in two or three interactions each (the leaves), a couple's
# effects are fixed by those few and move with any of them
# (CT-SEM/review/REDUCEDRANK-correlation-loadings-2026-12-18.md): the
# ratio was 0.29 to 0.42 on seven couples, where the rule given the rest lay
# 0.70 to 1.09 above the integral. Over 30 couples the errors against the
# random-effects check's integral summed to 16.4 under the rule given the
# rest, 9.3 under the whole unit's rule and 9.5 under the lifted one. The
# whole unit's rule hands off to Laplace where its two softest directions
# near a tie, as two soft leaves' do: such a couple lay 1.03 above its integral
# under it and 0.26 under the lifted one.
#
# The gradient is the soft rule's reverse pass on the lifted problem, with `c`,
# `g` and `P` parameters of their own (`_LiftedThetaGradient`), each then
# taken through the unit's maximum: `c` moves with it, `g` is the leaf's
# members' slope there (a directional pass over them), and `P` is `M`'s Schur
# complement less the leaf's members' curvature (seeds on `M` along lifted
# vectors, and a trace pass over the leaf's members), through the floor below
# where it binds. What lands on the unit's
# coordinates is carried through its maximum by one solve and one pass for all
# the leaves together (`_soft_factored_close!`).
#
# A block's other maxima (laplace_blocksum.jl) are compared given the rest held
# at the unit's maximum, as their values are, so their corrections stay the
# leaf's rule given the rest (`_laplace_leaf_soft`).

const _LAPLACE_BLOCK_SOFT = Ref(true)

"""
    ctsem_set_block_soft!(on)

Whether a nested unit's soft-direction quadrature goes leaf by leaf
(`_laplace_block_soft_term`; `true`, the default) or over the whole unit, the
oracle. Returns the previous setting.
"""
function ctsem_set_block_soft!(on::Bool)
    previous = _LAPLACE_BLOCK_SOFT[]
    _LAPLACE_BLOCK_SOFT[] = on
    return previous
end
export ctsem_set_block_soft!

"""Whether unit `U`'s soft-direction quadrature goes leaf by leaf: a nested
unit, the quadrature on, on the unit's own coordinates (the one-step hybrid
decides on joint ones)."""
_laplace_block_soft_on(laplace::CTSEMLaplaceObjective, U::Integer) =
    _LAPLACE_BLOCK_SOFT[] && _LAPLACE_PRIOR_FLOOR[] &&
    laplace.soft_directions === :quadrature && length(laplace.units.blocks[U]) > 1 &&
    !_laplace_joint_hybrid(laplace)

"""A nested unit's leaves: its blocks with coordinates that no block lies under."""
function _laplace_leaves(blocks::Vector{CTSEMLaplaceBlock})
    under = fill(false, length(blocks))
    for block in blocks, a in block.ancestors
        under[a] = true
    end
    return Int[b for b in eachindex(blocks) if !under[b] && blocks[b].size > 0]
end

"""Whether leaf `b`'s own curvature, `M`'s diagonal block, has an eigenvalue
under the band's top: `M_bb - hi I` does not factor."""
function _laplace_leaf_soft_gate(laplace::CTSEMLaplaceObjective, M::CTSEMBlockMatrix,
    b::Int, hi::Real)
    D = M.diag[b]
    n = size(D, 1)
    A = _laplace_scratch_matrix!(laplace, Float64, n, n, :leaf_gate)
    @inbounds for j in 1:n, i in 1:n
        A[i, j] = (_laplace_deepvalue(D[i, j]) + _laplace_deepvalue(D[j, i])) / 2 -
            (i == j ? hi : 0.0)
    end
    return !_ctsem_cholesky!(A, n)
end

"""
    _laplace_leaf_closures(laplace, U, values, Ls, aws, base, st)

Leaf `st.b`'s objective and curvature in its own coordinates, the rest of the
unit held at `base` (`_laplace_block_sum`'s `h_b`): `objf(y)` its members' log
likelihood less its coordinates' prior, with its gradient and the members'
`hlogdet`, as `_laplace_unit_objective_gradient` returns a unit's; `curvf(y)`
its curvature on the subtree's blocks; `densef(y)` that dense.
"""
function _laplace_leaf_closures(laplace::CTSEMLaplaceObjective, U::Integer,
    values::AbstractVector{T}, Ls, aws, base::AbstractVector{T}, st) where {T}
    point = let base = base, st = st
        y -> begin
            u = Vector{eltype(y)}(undef, length(base))
            @inbounds for i in eachindex(base)
                u[i] = base[i]
            end
            @inbounds for (k, i) in enumerate(st.idx)
                u[i] = y[k]
            end
            u
        end
    end
    objf = let laplace = laplace, U = U, values = values, Ls = Ls, aws = aws, st = st,
            point = point
        y -> begin
            u = point(y)
            r = _laplace_unit_loglik_gradient(laplace, U, values, Ls, u, aws, st.members)
            n = length(st.idx)
            g = Vector{eltype(u)}(undef, n)
            v = r.value
            @inbounds for (k, i) in enumerate(st.idx)
                g[k] = r.gradient[i] - u[i]
                v -= u[i]^2 / 2
            end
            (value=v, gradient=g, hlogdet=r.hlogdet)
        end
    end
    curvf = let laplace = laplace, U = U, values = values, Ls = Ls, st = st, point = point
        y -> _laplace_subtree_curvature(laplace, U, values, Ls, point(y), st)
    end
    densef = let curvf = curvf, st = st
        y -> _laplace_block_dense(curvf(y), st.sub, length(st.idx))
    end
    return (objf=objf, curvf=curvf, densef=densef, point=point)
end

"""
    _laplace_leaf_soft(laplace, U, values, Ls, aws, base, st, Mb)

Leaf `st.b`'s correction `S_b` at `base` (the file's header), `Mb` its
curvature there on the subtree's blocks: the soft rule's term on its objective
given the rest (`_laplace_soft_quadrature_term` with the leaf's closures) less
its Laplace term. Also whether the rule scored it (`flagged`; a near-tied
pair is handed off to the floored Laplace term, still flagged) or floored a
degenerate pair where the curvature does not factor (`floor`), and its Laplace
logdet. `nothing` where its value
is not finite or `Mb` does not factor.
"""
function _laplace_leaf_soft(laplace::CTSEMLaplaceObjective, U::Integer,
    values::AbstractVector{T}, Ls, aws, base::AbstractVector{T}, st,
    Mb::CTSEMBlockMatrix{T}) where {T}
    cl = _laplace_leaf_closures(laplace, U, values, Ls, aws, base, st)
    y = T[base[i] for i in st.idx]
    inner = cl.objf(y)
    isfinite(_laplace_deepvalue(inner.value)) || return nothing
    ok, ld, _, _ = _laplace_block_factor(Mb, st.sub)
    ok || return nothing
    logdetM = ld + 2 * inner.hlogdet
    lap = inner.value - logdetM / 2
    r = _laplace_soft_quadrature_term(laplace, U, values, Ls, y, aws; M=Mb,
        logdetM=logdetM, inner=inner, objective=cl.objf, curvature=cl.curvf,
        blocks=st.sub)
    S = (r.flagged || r.logdet_floor) ? r.value - lap : zero(lap)
    return (S=S, flagged=r.flagged, floor=r.logdet_floor, logdet=logdetM, cl=cl, y=y)
end

"""
    _laplace_block_rest(M, blocks, leaves)

A nested unit's rest with its leaves eliminated: `E = M_RR - sum_b M_Rb M_bb^-1
M_bR`, `R` every coordinate outside a leaf (block `a`'s at offset `roff[a]`
there, `r` in all), with each leaf's coupling `Gs[b] = M_bR` and `X[b] =
M_bb^-1 M_bR`. A unit whose leaves have no ancestor of positive size has `r =
0`. Generic in the element type; `nothing` where a leaf's curvature does not
factor.
"""
function _laplace_block_rest(M::CTSEMBlockMatrix{T}, blocks::Vector{CTSEMLaplaceBlock},
    leaves::Vector{Int}) where {T}
    isleaf = fill(false, length(blocks))
    for b in leaves
        isleaf[b] = true
    end
    rest = Int[b for b in eachindex(blocks) if !isleaf[b] && blocks[b].size > 0]
    roff = fill(-1, length(blocks))
    r = 0
    for b in rest
        roff[b] = r
        r += blocks[b].size
    end
    E = zeros(T, r, r)
    for b in rest
        k, o = blocks[b].size, roff[b]
        D = M.diag[b]
        @inbounds for j in 1:k, i in 1:k
            E[o + i, o + j] = (D[i, j] + D[j, i]) / 2
        end
        for (t, a) in enumerate(blocks[b].ancestors)
            roff[a] < 0 && continue
            C = M.coupling[b][t]
            oa = roff[a]
            @inbounds for j in 1:blocks[a].size, i in 1:k
                E[o + i, oa + j] = C[i, j]
                E[oa + j, o + i] = C[i, j]
            end
        end
    end
    Gs = Vector{Matrix{T}}(undef, length(blocks))
    X = Vector{Matrix{T}}(undef, length(blocks))
    for b in leaves
        nb = blocks[b].size
        Gb = zeros(T, nb, r)
        for (t, a) in enumerate(blocks[b].ancestors)
            roff[a] < 0 && continue
            C = M.coupling[b][t]
            @inbounds for j in 1:blocks[a].size, i in 1:nb
                Gb[i, roff[a] + j] = C[i, j]
            end
        end
        Xb = _laplace_spd_solve(M.diag[b], Gb)
        Xb === nothing && return nothing
        Gs[b] = Gb
        X[b] = Xb
        @inbounds for j in 1:r, i in 1:r
            acc = zero(T)
            for p in 1:nb
                acc += Gb[p, i] * Xb[p, j]
            end
            E[i, j] -= acc
        end
    end
    @inbounds for j in 1:r, i in (j + 1):r
        s = (E[i, j] + E[j, i]) / 2
        E[i, j] = s
        E[j, i] = s
    end
    return (E=E, rest=rest, roff=roff, r=r, Gs=Gs, X=X)
end

"""
    _laplace_rest_lowest(M, blocks, leaves; rest)

The smallest eigenvalue of the rest's curvature with the leaves eliminated,
`E` (`_laplace_block_rest`, `rest` where the caller has it), and its
eigenvector lifted to the unit, `v = (w on R, -M_bb^-1 M_bR w on each leaf)`,
along which `v' dM v` is the eigenvalue's derivative. `nothing` where the unit
has no rest or a leaf does not factor. Exact to first order in a dual `M`
(`_laplace_eig_first_order`).
"""
function _laplace_rest_lowest(M::CTSEMBlockMatrix{T}, blocks::Vector{CTSEMLaplaceBlock},
    leaves::Vector{Int}; rest=_laplace_block_rest(M, blocks, leaves)) where {T}
    (rest === nothing || rest.r == 0) && return nothing
    eig = _laplace_eig_first_order(rest.E)
    d = sum(k.size for k in blocks; init=0)
    v = _laplace_lift_rest!(zeros(Float64, d), eig.primal.vectors[:, 1], 0, blocks,
        rest.rest, rest.roff, leaves, rest.X)
    return (lambda=eig.values[1], v=v)
end

"""`vR`, a vector on a nested unit's rest's coordinates (offsets `roff`),
lifted into `v`: itself on the rest, `-M_cc^-1 M_cR vR` on each leaf `c` but
`skip` (`X[c]` that solve's matrix, `_laplace_block_rest`)."""
function _laplace_lift_rest!(v::Vector{Float64}, vR::Vector{Float64}, skip::Int,
    blocks::Vector{CTSEMLaplaceBlock}, rest::Vector{Int}, roff::Vector{Int},
    leaves::Vector{Int}, X)
    for b in rest, i in 1:blocks[b].size
        v[blocks[b].offset + i] = vR[roff[b] + i]
    end
    r = length(vR)
    for c in leaves
        c == skip && continue
        Xc = X[c]
        @inbounds for i in 1:blocks[c].size
            acc = 0.0
            for j in 1:r
                acc += _laplace_deepvalue(Xc[i, j]) * vR[j]
            end
            v[blocks[c].offset + i] = -acc
        end
    end
    return v
end

"""
    _laplace_ancestry(blocks, b)

Block `b` and its ancestors of positive size as a layout of their own, as
`_laplace_subtree` lays out a subtree: the blocks in the unit's order (`S`),
their coordinates in the unit (`idx`), the blocks relabelled (`sub`), where
each unit coordinate lies in it (`loc`, 0 outside), the members (`members`,
block `b`'s), and the positions in `idx` of the block's own coordinates (`bi`)
and the ancestors' (`ai`).
"""
function _laplace_ancestry(blocks::Vector{CTSEMLaplaceBlock}, b::Int)
    nb = length(blocks)
    S = Int[t for t in 1:nb if (t == b || t in blocks[b].ancestors) && blocks[t].size > 0]
    pos = zeros(Int, nb)
    for (k, t) in enumerate(S)
        pos[t] = k
    end
    sub = Vector{CTSEMLaplaceBlock}(undef, length(S))
    idx = Int[]
    bi = Int[]
    ai = Int[]
    off = 0
    for (k, t) in enumerate(S)
        sub[k] = CTSEMLaplaceBlock(off, blocks[t].size, blocks[t].members,
            blocks[t].level, Int[pos[a] for a in blocks[t].ancestors if pos[a] > 0])
        append!(idx, (blocks[t].offset + 1):(blocks[t].offset + blocks[t].size))
        append!(t == b ? bi : ai, (off + 1):(off + blocks[t].size))
        off += blocks[t].size
    end
    d = sum(k.size for k in blocks; init=0)
    loc = zeros(Int, d)
    for (k, i) in enumerate(idx)
        loc[i] = k
    end
    return (b=b, S=S, pos=pos, sub=sub, idx=idx, loc=loc, members=blocks[b].members,
        bi=bi, ai=ai)
end

"""
    _laplace_leaf_lifted_curvature(M, blocks, b, rs, st, einv)

Leaf `b`'s lifted problem's curvature at the unit's maximum, dense on its
ancestry's coordinates (`st`, `_laplace_ancestry`): `M` with every block but
the leaf and its ancestors eliminated. Its leaf rows are `M`'s, and its
ancestors' block is `E / E_NN + M_Ab M_bb^-1 M_bA`, `E` the rest with the
leaves eliminated (`rs`, `_laplace_block_rest`) and `N` the rest outside the
leaf's ancestors, `E / E_NN = (E^-1)_AA^-1`. `einv` holds `E^-1` once a leaf
has needed it. Also the ancestors' (`ra`) and the others' (`rn`) positions in
the rest and `Y = E_NN^-1 E_NA = -(E^-1)_NA (E / E_NN)`, which lifts a vector on
the ancestors to the unit (`_laplace_leaf_lift`). Generic in the element type;
`nothing` where `E` does not factor.
"""
function _laplace_leaf_lifted_curvature(M::CTSEMBlockMatrix{T},
    blocks::Vector{CTSEMLaplaceBlock}, b::Int, rs, st,
    einv::Base.RefValue{Union{Nothing,Matrix{T}}}) where {T}
    r = rs.r
    nb = blocks[b].size
    Gb, Xb = rs.Gs[b], rs.X[b]
    ra = Int[]
    for t in st.S
        t == b || append!(ra, (rs.roff[t] + 1):(rs.roff[t] + blocks[t].size))
    end
    inA = fill(false, r)
    inA[ra] .= true
    rn = Int[p for p in 1:r if !inA[p]]
    na, nn = length(ra), length(rn)
    Y = zeros(T, nn, na)
    if nn == 0
        S = T[rs.E[p, q] for p in ra, q in ra]
    else
        if einv[] === nothing
            P = _laplace_spd_solve(rs.E, Matrix{T}(I, r, r))
            P === nothing && return nothing
            einv[] = P
        end
        P = einv[]::Matrix{T}
        S = _laplace_spd_solve(T[P[p, q] for p in ra, q in ra], Matrix{T}(I, na, na))
        S === nothing && return nothing
        @inbounds for l in 1:na, k in 1:nn
            acc = zero(T)
            for m in 1:na
                acc -= P[rn[k], ra[m]] * S[m, l]
            end
            Y[k, l] = acc
        end
    end
    n = length(st.idx)
    C = zeros(T, n, n)
    D = M.diag[b]
    @inbounds for j in 1:nb, i in 1:nb
        C[st.bi[i], st.bi[j]] = (D[i, j] + D[j, i]) / 2
    end
    @inbounds for k in 1:na, i in 1:nb
        C[st.bi[i], st.ai[k]] = Gb[i, ra[k]]
        C[st.ai[k], st.bi[i]] = Gb[i, ra[k]]
    end
    @inbounds for l in 1:na, k in 1:na
        acc = (S[k, l] + S[l, k]) / 2
        for p in 1:nb
            acc += Gb[p, ra[k]] * Xb[p, ra[l]]
        end
        C[st.ai[k], st.ai[l]] = acc
    end
    @inbounds for l in 1:n, k in (l + 1):n
        s = (C[k, l] + C[l, k]) / 2
        C[k, l] = s
        C[l, k] = s
    end
    return (C=C, ra=ra, rn=rn, Y=Y)
end

"""Whether leaf `st.b`'s lifted problem, curvature `C` at the unit's maximum
(`_laplace_leaf_lifted_curvature`), has an eigenvalue under the band's top `hi`
on the leaf's coordinates with the ancestors free (`K_b`,
`_laplace_soft_restricted`): the rule's own gate."""
function _laplace_leaf_lifted_gate(C::AbstractMatrix, st, hi::Real)
    n = size(C, 1)
    A = Float64[_laplace_deepvalue(C[i, j]) for i in 1:n, j in 1:n]
    schur = _laplace_schur_onto(A, st.bi)
    schur === nothing && return true
    K = schur.K
    nb = size(K, 1)
    @inbounds for i in 1:nb
        K[i, i] -= hi
    end
    return !_ctsem_cholesky!(K, nb)
end

"""
    _laplace_lifted_closures(laplace, U, values, Ls, aws, base, st, P, g, c)

A leaf's lifted problem in its coordinates `q` (the unit's point `base` with
the ancestry's coordinates set to `q`): `objf(q)` the leaf's members' log
likelihood less the coordinates' prior plus the rest's quadratic `g'(a -
c) - (a - c)' P (a - c) / 2` on the ancestors' coordinates `a`, with its
gradient in `q` and the members' `hlogdet`; `curvf(q)` its curvature on the
ancestry's blocks; `densef(q)` that dense.
"""
function _laplace_lifted_closures(laplace::CTSEMLaplaceObjective, U::Integer,
    values::AbstractVector{T}, Ls, aws, base::AbstractVector{T}, st, P, g,
    c) where {T}
    n = length(st.idx)
    na = length(st.ai)
    pa = zeros(Int, n)
    pa[st.ai] .= 1:na
    point = let base = base, st = st, n = n
        q -> begin
            u = Vector{eltype(q)}(undef, length(base))
            @inbounds for i in eachindex(base)
                u[i] = base[i]
            end
            @inbounds for k in 1:n
                u[st.idx[k]] = q[k]
            end
            u
        end
    end
    objf = let laplace = laplace, U = U, values = values, Ls = Ls, aws = aws, st = st,
            point = point, P = P, g = g, c = c, n = n, na = na
        q -> begin
            u = point(q)
            r = _laplace_unit_loglik_gradient(laplace, U, values, Ls, u, aws, st.members)
            S = eltype(u)
            v = r.value
            gr = Vector{S}(undef, n)
            @inbounds for k in 1:n
                i = st.idx[k]
                gr[k] = r.gradient[i] - u[i]
                v -= u[i]^2 / 2
            end
            dA = S[u[st.idx[st.ai[k]]] - c[k] for k in 1:na]
            @inbounds for k in 1:na
                Pd = zero(S)
                for l in 1:na
                    Pd += P[k, l] * dA[l]
                end
                v += (g[k] - Pd / 2) * dA[k]
                gr[st.ai[k]] += g[k] - Pd
            end
            (value=v, gradient=gr, hlogdet=r.hlogdet)
        end
    end
    curvf = let laplace = laplace, U = U, values = values, Ls = Ls, st = st,
            point = point, P = P, pa = pa
        q -> begin
            Cm = _laplace_subtree_curvature(laplace, U, values, Ls, point(q), st)
            for (k, blk) in enumerate(st.sub)
                ok = blk.offset
                D = Cm.diag[k]
                @inbounds for j in 1:blk.size, i in 1:blk.size
                    p1, p2 = pa[ok + i], pa[ok + j]
                    p1 > 0 && p2 > 0 && (D[i, j] += P[p1, p2])
                end
                for (t, a) in enumerate(blk.ancestors)
                    oa = st.sub[a].offset
                    Cc = Cm.coupling[k][t]
                    @inbounds for j in 1:st.sub[a].size, i in 1:blk.size
                        p1, p2 = pa[ok + i], pa[oa + j]
                        p1 > 0 && p2 > 0 && (Cc[i, j] += P[p1, p2])
                    end
                end
            end
            Cm
        end
    end
    densef = let curvf = curvf, st = st, n = n
        q -> _laplace_block_dense(curvf(q), st.sub, n)
    end
    return (objf=objf, curvf=curvf, densef=densef, point=point)
end

"""
    _laplace_lifted_floored(P)

A lifted problem's quadratic `P` with `I + P`, the ancestors' prior and the
rest of the unit's quadratic, floored eigenvalue by eigenvalue as a node's
curvature is (`_laplace_soft_node_floored_curvature`), and whether the floor
binds. `P` itself where it does not, to the last bit.
"""
function _laplace_lifted_floored(P::Matrix{T}) where {T}
    n = size(P, 1)
    top = _LAPLACE_SOFT_NODE_CURVATURE_FLOOR * (1 + _LAPLACE_SOFT_NODE_CURVATURE_BLEND)
    A = Float64[(_laplace_deepvalue(P[i, j]) + _laplace_deepvalue(P[j, i])) / 2 +
        (i == j ? 1 - top : 0.0) for i in 1:n, j in 1:n]
    _ctsem_cholesky!(A, n) && return (P, false)
    B = T[P[i, j] + (i == j) for i in 1:n, j in 1:n]
    F = Matrix{T}(_laplace_soft_node_floored_curvature(B))
    @inbounds for i in 1:n
        F[i, i] -= 1
    end
    return (F, true)
end

"""
    _laplace_leaf_lifted(laplace, U, values, Ls, aws, base, st, C)

Leaf `st.b`'s correction `S_b` (the file's header) at the unit's maximum `base`,
`C` its lifted problem's curvature there (`_laplace_leaf_lifted_curvature`): the
soft rule's term on the lifted problem less its Laplace term. Also whether the
rule scored it (`flagged`) or floored a degenerate pair (`floor`), the
problem's Laplace logdet, its closures, its maximum in its own coordinates
(`q`) and curvature there (`M`), and its quadratic (`P`, `g`, `c`; `P0` before
its floor, `floored` whether that binds, `_laplace_lifted_floored`). The rule's
direction is held to the leaf's coordinates (`restrict`). `nothing` where its
value is not finite or its curvature does not factor.
"""
function _laplace_leaf_lifted(laplace::CTSEMLaplaceObjective, U::Integer,
    values::AbstractVector{T}, Ls, aws, base::AbstractVector{T}, st,
    C::AbstractMatrix{T}) where {T}
    n = length(st.idx)
    na = length(st.ai)
    Cb = _laplace_block_dense(_laplace_subtree_curvature(laplace, U, values, Ls, base, st),
        st.sub, n)
    P0 = Matrix{T}(undef, na, na)
    @inbounds for l in 1:na, k in 1:na
        i, j = st.ai[k], st.ai[l]
        P0[k, l] = (C[i, j] + C[j, i]) / 2 - (Cb[i, j] + Cb[j, i]) / 2
    end
    P, floored = _laplace_lifted_floored(P0)
    r0 = _laplace_unit_loglik_gradient(laplace, U, values, Ls, base, aws, st.members)
    isfinite(_laplace_deepvalue(r0.value)) || return nothing
    g = T[base[st.idx[k]] - r0.gradient[st.idx[k]] for k in st.ai]
    c = T[base[st.idx[k]] for k in st.ai]
    cl = _laplace_lifted_closures(laplace, U, values, Ls, aws, base, st, P, g, c)
    q = T[base[st.idx[k]] for k in 1:n]
    inner = cl.objf(q)
    isfinite(_laplace_deepvalue(inner.value)) || return nothing
    MT = cl.curvf(q)
    ok, ld, _, _ = _laplace_block_factor(MT, st.sub)
    ok || return nothing
    logdetM = ld + 2 * inner.hlogdet
    lap = inner.value - logdetM / 2
    rr = _laplace_soft_quadrature_term(laplace, U, values, Ls, q, aws; M=MT,
        logdetM=logdetM, inner=inner, objective=cl.objf, curvature=cl.curvf,
        blocks=st.sub, restrict=st.bi)
    S = (rr.flagged || rr.logdet_floor) ? rr.value - lap : zero(lap)
    return (S=S, flagged=rr.flagged, floor=rr.logdet_floor, logdet=logdetM, cl=cl, q=q,
        M=MT, P=P, P0=P0, floored=floored, g=g, c=c)
end

"""`e`, a vector on leaf `st.b`'s ancestors' coordinates, lifted to the unit along
the rest's response with the leaf held (`_laplace_leaf_lifted_curvature`'s
`lc`): `e` on the ancestors, `-Y e` on the rest's others, `-M_cc^-1 M_cR` that
on each other leaf `c`, zero on the leaf. `v' dM v` along it is `e' d(M/b)_AA e`."""
function _laplace_leaf_lift(blocks::Vector{CTSEMLaplaceBlock}, st, rs, lc,
    leaves::Vector{Int}, e::AbstractVector{Float64}, d::Int)
    vR = zeros(Float64, rs.r)
    for (k, p) in enumerate(lc.ra)
        vR[p] = e[k]
    end
    for (k, p) in enumerate(lc.rn)
        acc = 0.0
        for l in eachindex(e)
            acc += _laplace_deepvalue(lc.Y[k, l]) * e[l]
        end
        vR[p] = -acc
    end
    return _laplace_lift_rest!(zeros(Float64, d), vR, st.b, blocks, rs.rest, rs.roff,
        leaves, rs.X)
end

"""
    _laplace_schur_onto(A, keep)

A symmetric `A`'s Schur complement onto the coordinates `keep`, `K = A_kk -
A_kr A_rr^-1 A_rk` with `r` the others (`rest`), and `X = A_rr^-1 A_rk`.
Generic in the element type; `nothing` where `A_rr` does not factor.
"""
function _laplace_schur_onto(A::AbstractMatrix{T}, keep::AbstractVector{Int}) where {T}
    rest = Int[i for i in 1:size(A, 1) if !(i in keep)]
    nk, nr = length(keep), length(rest)
    K = Matrix{T}(A[keep, keep])
    X = nr > 0 ? _laplace_spd_solve(A[rest, rest], A[rest, keep]) : zeros(T, 0, nk)
    X === nothing && return nothing
    @inbounds for j in 1:nk, i in 1:nk
        acc = zero(T)
        for k in 1:nr
            acc += A[keep[i], rest[k]] * X[k, j]
        end
        K[i, j] -= acc
    end
    return (K=_laplace_symmetrise!(K), X=X, rest=rest)
end

"""`D \\ B` for a symmetric positive definite `D` by the engine's own Cholesky
(no LAPACK lock: `small_linalg.jl`), `nothing` where `D` does not factor."""
function _laplace_spd_solve(D::AbstractMatrix{T}, B::AbstractMatrix{T}) where {T}
    n = size(D, 1)
    R = Matrix{T}(undef, n, n)
    @inbounds for j in 1:n, i in 1:n
        R[i, j] = (D[i, j] + D[j, i]) / 2
    end
    _ctsem_cholesky!(R, n) || return nothing
    X = Matrix{T}(B)
    m = size(B, 2)
    # R'R X = B: forward with R', back with R (R upper).
    @inbounds for c in 1:m
        for i in 1:n
            acc = X[i, c]
            for k in 1:(i - 1)
                acc -= R[k, i] * X[k, c]
            end
            X[i, c] = acc / R[i, i]
        end
        for i in n:-1:1
            acc = X[i, c]
            for k in (i + 1):n
                acc -= R[i, k] * X[k, c]
            end
            X[i, c] = acc / R[i, i]
        end
    end
    return X
end

"""The band's weight at `lambda` and its slope there (`_laplace_smoothstep_weight`)."""
function _laplace_smoothstep_weight_slope(lambda::Real, lo::Real, hi::Real)
    lambda <= lo && return (1.0, 0.0)
    lambda >= hi && return (0.0, 0.0)
    s = (lambda - lo) / (hi - lo)
    return (1 - (3 * s^2 - 2 * s^3), -(6 * s - 6 * s^2) / (hi - lo))
end

"""
    _laplace_block_soft_term(laplace, U, values, Ls, u, aws, M, logdetM, inner)

Nested unit `U`'s term at its maximum `u` by leaf (the file's header), `M` its
curvature there, `logdetM` its joint logdet and `inner` its objective. Returns
the term, whether any leaf or the rest moved it off plain Laplace (`active`,
the route its gradient takes), and its pieces; `nothing` where a piece cannot
be scored, and the whole unit's rule then decides.
"""
function _laplace_block_soft_term(laplace::CTSEMLaplaceObjective, U::Integer,
    values::AbstractVector{T}, Ls, u::AbstractVector{T}, aws, M::CTSEMBlockMatrix{T},
    logdetM, inner) where {T}
    blocks = laplace.units.blocks[U]
    lo, hi = laplace.soft_blend_lo, laplace.soft_blend_hi
    lap = inner.value - logdetM / 2
    leaves = _laplace_leaves(blocks)
    rs = _laplace_block_rest(M, blocks, leaves)
    rs === nothing && return nothing
    einv = Ref{Union{Nothing,Matrix{T}}}(nothing)
    S = zero(lap)
    soft = Int[]
    for b in leaves
        st = _laplace_ancestry(blocks, b)
        lc = _laplace_leaf_lifted_curvature(M, blocks, b, rs, st, einv)
        lc === nothing && return nothing
        _laplace_leaf_lifted_gate(lc.C, st, hi) || continue
        r = _laplace_leaf_lifted(laplace, U, values, Ls, aws, u, st, lc.C)
        r === nothing && return nothing
        (r.flagged || r.floor) || continue
        S += r.S
        push!(soft, b)
    end
    rest = _laplace_rest_lowest(M, blocks, leaves; rest=rs)
    w = rest === nothing ? zero(lap) : _laplace_smoothstep_weight(rest.lambda, lo, hi)
    term = lap + S
    if !iszero(_laplace_deepvalue(w))
        g = _laplace_soft_quadrature_term(laplace, U, values, Ls, u, aws; M=M,
            logdetM=logdetM, inner=inner)
        term = (1 - w) * (lap + S) + w * g.value
    end
    return (term=term, active=!isempty(soft) || !iszero(_laplace_deepvalue(w)),
        soft=soft, w=w)
end

################################################################################
# Gradient
################################################################################

"""
A `_SoftQuadratureThetaGradient` read in a subtree's own coordinates, the rest
of the unit held at `base`: what the soft rule's reverse pass
(`_laplace_soft_quadrature_reverse_factored`) asks of a unit, asked of a leaf.
`G` is restricted to the subtree's members and prior (its `group`, `prior`);
its passes' gradients in the rest's coordinates are dropped, the caller
reading them off the means instead (`_laplace_leaf_soft_gradient!`).
"""
struct _SubtreeThetaGradient{G}
    G::G
    base::Vector{Float64}
    idx::Vector{Int}
    loc::Vector{Int}
end

function _subtree_point(Gs::_SubtreeThetaGradient, y::AbstractVector)
    u = copy(Gs.base)
    @inbounds for (k, i) in enumerate(Gs.idx)
        u[i] = y[k]
    end
    return u
end

function (Gs::_SubtreeThetaGradient)(y)
    g = Gs.G(_subtree_point(Gs, y))
    g === nothing && return nothing
    return (theta=g.theta, z=g.z[Gs.idx])
end

function _soft_quadrature_directional(Gs::_SubtreeThetaGradient, y::Vector{Float64},
    beta::Vector{Float64})
    B = zeros(Float64, length(Gs.base))
    @inbounds for (k, i) in enumerate(Gs.idx)
        B[i] = beta[k]
    end
    r = _soft_quadrature_directional(Gs.G, _subtree_point(Gs, y), B)
    r === nothing && return nothing
    return (theta=r.theta, z=r.z[Gs.idx])
end

function _soft_quadrature_trace!(thetabar::Vector{Float64}, zbar::Vector{Float64},
    Gs::_SubtreeThetaGradient, y::Vector{Float64}, Gamma)
    zf = zeros(Float64, length(Gs.base))
    _soft_quadrature_trace!(thetabar, zf, Gs.G, _subtree_point(Gs, y),
        _SubtreeMemberGamma(Gamma, Gs.loc)) || return false
    @inbounds for (k, i) in enumerate(Gs.idx)
        zbar[k] += zf[i]
    end
    return true
end

"""
A trace term's adjoint `Gamma` on a subtree's coordinates (a dense matrix or a
`_SoftGamma` on the subtree's blocks), read by members whose coordinates are
the unit's: `loc` places a unit coordinate in the subtree, zero outside it,
where the adjoint is zero.
"""
struct _SubtreeMemberGamma{T}
    inner::T
    loc::Vector{Int}
end

function _soft_member_gamma(Gamma::_SubtreeMemberGamma, G::_SoftQuadratureThetaGradient,
    m::Integer)
    S = G.coords[m]
    n = length(S)
    out = zeros(Float64, n, n)
    @inbounds for j in 1:n, i in 1:n
        p, q = Gamma.loc[S[i]], Gamma.loc[S[j]]
        (p == 0 || q == 0) && continue
        out[i, j] = _soft_gamma_entry(Gamma.inner, p, q)
    end
    return out
end

"""Entry `(p, q)` of a trace adjoint, symmetrised: a dense matrix's, or a
`_SoftGamma`'s `c M^-1 + sum_k w_k sym(a_k b_k')`."""
_soft_gamma_entry(Gamma::AbstractMatrix, p::Int, q::Int) = (Gamma[p, q] + Gamma[q, p]) / 2
function _soft_gamma_entry(Gamma::_SoftGamma, p::Int, q::Int)
    acc = iszero(Gamma.c) ? 0.0 : Gamma.c * _soft_inverse_entry(Gamma, p, q)
    for k in eachindex(Gamma.w)
        acc += Gamma.w[k] * (Gamma.a[k][p] * Gamma.b[k][q] + Gamma.b[k][p] * Gamma.a[k][q]) / 2
    end
    return acc
end

"""
    _laplace_leaf_soft_gradient!(thetabar, zbar, laplace, U, theta, Ls, dL,
        positions, aws, base, st, Mb, c)

`c dS_b` (`_laplace_leaf_soft`) into `thetabar` given the rest at `base`, its
movement in the leaf's own maximum included (the soft reverse's close, and
Laplace's), and into `zbar` what it leaves on the rest's coordinates: `c L_a'`
its derivative in level `a`'s population means, for each ancestor `a` (the
file's header). Returns `S_b`, or `nothing` where a piece fails.
"""
function _laplace_leaf_soft_gradient!(thetabar::Vector{Float64}, zbar::Vector{Float64},
    laplace::CTSEMLaplaceObjective, U::Integer, theta::Vector{Float64},
    Ls::Vector{Matrix{Float64}}, dL, positions, aws, base::Vector{Float64}, st,
    Mb::CTSEMBlockMatrix{Float64}, c::Float64)
    spec = laplace.spec
    blocks = laplace.units.blocks[U]
    npar = length(theta)
    r = _laplace_leaf_soft(laplace, U, theta, Ls, aws, base, st, Mb)
    r === nothing && return nothing
    (r.flagged || r.floor) || return 0.0
    c == 0 && return r.S
    G = _SoftQuadratureThetaGradient(laplace, U, theta, Ls, dL, positions, nothing;
        group=collect(Int, st.members), prior=collect(Int, st.idx))
    Gs = _SubtreeThetaGradient(G, base, collect(Int, st.idx), st.loc)
    y = r.y
    tb = zeros(Float64, npar)
    if r.flagged
        g = _laplace_soft_quadrature_reverse_factored(laplace, y, r.cl.objf, r.cl.curvf,
            st.sub, Gs, npar)
        g === nothing && (g = _laplace_soft_quadrature_reverse(laplace, y, r.cl.objf,
            r.cl.densef, Gs, npar))
        g === nothing && return nothing
        tb .+= g
    elseif r.logdet < 0
        # A floored pair: `h - max(logdet, 0) / 2` is `h`, flat in `y` at the
        # leaf's maximum.
        gh = Gs(y)
        gh === nothing && return nothing
        tb .+= gh.theta
    else
        return r.S
    end
    # Less Laplace's `h - logdet / 2`, through the leaf's maximum.
    F = _soft_shifted_factor(Mb, st.sub, 0.0)
    F === nothing && return nothing
    tl = zeros(Float64, npar)
    _soft_factored_close!(tl, Gs, y, 1.0, _SoftGamma(-0.5, F, st.sub),
        zeros(Float64, length(y)), F, st.sub) === nothing && return nothing
    tb .-= tl
    all(isfinite, tb) || return nothing
    @inbounds for t in 1:npar
        thetabar[t] += c * tb[t]
    end
    for a in blocks[st.b].ancestors
        l = blocks[a].level
        rho = spec.levels[l].re_index
        L = Ls[l]
        @inbounds for q in 1:blocks[a].size
            acc = 0.0
            for p in eachindex(rho)
                acc += L[p, q] * tb[rho[p]]
            end
            zbar[blocks[a].offset + q] += c * acc
        end
    end
    return r.S
end

"""
A leaf's members' `_SoftQuadratureThetaGradient` read on its lifted problem
(`_laplace_leaf_lifted`), what the soft rule's reverse pass asks of a unit: the
problem's point `q` is the unit's `base` with the ancestry's coordinates `idx`
set to `q`, the rest's quadratic on the ancestors' positions `ai` is
added, and the raw vector is extended by the quadratic's own parameters, its
centre `c`, slope `g` and curvature `P` (by columns), which the caller carries
back to the unit (`_laplace_leaf_lifted_gradient!`).
"""
struct _LiftedThetaGradient{G}
    G::G
    base::Vector{Float64}
    idx::Vector{Int}
    loc::Vector{Int}
    ai::Vector{Int}
    P::Matrix{Float64}
    g::Vector{Float64}
    c::Vector{Float64}
    npar::Int
end

function _lifted_point(Gl::_LiftedThetaGradient, q::AbstractVector)
    u = copy(Gl.base)
    @inbounds for (k, i) in enumerate(Gl.idx)
        u[i] = q[k]
    end
    return u
end

# The quadratic's displacement on the ancestors, `u_A - c`.
_lifted_displacement(Gl::_LiftedThetaGradient, u::Vector{Float64}) =
    Float64[u[Gl.idx[k]] - Gl.c[j] for (j, k) in enumerate(Gl.ai)]

function (Gl::_LiftedThetaGradient)(q)
    u = _lifted_point(Gl, q)
    r = Gl.G(u)
    r === nothing && return nothing
    na, npar = length(Gl.ai), Gl.npar
    dA = _lifted_displacement(Gl, u)
    PdA = Gl.P * dA
    th = zeros(Float64, npar + 2 * na + na^2)
    th[1:npar] .= r.theta
    zq = Float64[r.z[i] for i in Gl.idx]
    @inbounds for j in 1:na
        zq[Gl.ai[j]] += Gl.g[j] - PdA[j]
        th[npar + j] = -(Gl.g[j] - PdA[j])
        th[npar + na + j] = dA[j]
    end
    @inbounds for l in 1:na, k in 1:na
        th[npar + 2 * na + (l - 1) * na + k] = -dA[k] * dA[l] / 2
    end
    return (theta=th, z=zq)
end

function _soft_quadrature_directional(Gl::_LiftedThetaGradient, q::Vector{Float64},
    beta::Vector{Float64})
    u = _lifted_point(Gl, q)
    B = zeros(Float64, length(u))
    @inbounds for (k, i) in enumerate(Gl.idx)
        B[i] = beta[k]
    end
    r = _soft_quadrature_directional(Gl.G, u, B)
    r === nothing && return nothing
    na, npar = length(Gl.ai), Gl.npar
    dA = _lifted_displacement(Gl, u)
    bA = Float64[B[Gl.idx[k]] for k in Gl.ai]
    PbA = Gl.P * bA
    th = zeros(Float64, npar + 2 * na + na^2)
    th[1:npar] .= r.theta
    zq = Float64[r.z[i] for i in Gl.idx]
    @inbounds for j in 1:na
        zq[Gl.ai[j]] -= PbA[j]
        th[npar + j] = PbA[j]
        th[npar + na + j] = bA[j]
    end
    @inbounds for l in 1:na, k in 1:na
        th[npar + 2 * na + (l - 1) * na + k] = -(bA[k] * dA[l] + dA[k] * bA[l]) / 2
    end
    return (theta=th, z=zq)
end

# The problem's curvature is `C_members + P on the ancestors`: the members'
# trace with `Gamma`, and `P`'s parameters `Gamma`'s block on the ancestors.
function _soft_quadrature_trace!(thetabar::Vector{Float64}, zbar::Vector{Float64},
    Gl::_LiftedThetaGradient, q::Vector{Float64}, Gamma)
    u = _lifted_point(Gl, q)
    npar, na = Gl.npar, length(Gl.ai)
    tb = zeros(Float64, npar)
    zf = zeros(Float64, length(u))
    _soft_quadrature_trace!(tb, zf, Gl.G, u, _SubtreeMemberGamma(Gamma, Gl.loc)) ||
        return false
    @inbounds for t in 1:npar
        thetabar[t] += tb[t]
    end
    @inbounds for (k, i) in enumerate(Gl.idx)
        zbar[k] += zf[i]
    end
    @inbounds for l in 1:na, k in 1:na
        p, s = Gl.ai[k], Gl.ai[l]
        thetabar[npar + 2 * na + (l - 1) * na + k] += _soft_gamma_entry(Gamma, p, s)
    end
    return true
end

"""
    _laplace_leaf_lifted_gradient!(thetabar, zbar, gams, vecs, laplace, U, theta,
        Ls, dL, positions, aws, base, st, lc, rs, leaves)

Leaf `st.b`'s correction's derivative (`_laplace_leaf_lifted`) at the unit's
maximum `base`, `lc` its lifted curvature there
(`_laplace_leaf_lifted_curvature`): what it has in the raw vector at fixed unit
coordinates into `thetabar`, what it has in those coordinates into `zbar`, and
its derivative in `M` as seeds `sum_k gams_k vecs_k' dM vecs_k`, both left for
the caller to carry through the unit's maximum (`_soft_factored_close!`). The
lifted problem's own maximum moves in its reverse pass, and the quadratic's
parameters are taken back to the unit: `c` is the unit's ancestors'
coordinates, `g` the leaf's members' slope there, and `P` the lifted
curvature's ancestors' block less the members' part. Returns `S_b`, or
`nothing` where a piece fails.
"""
function _laplace_leaf_lifted_gradient!(thetabar::Vector{Float64},
    zbar::Vector{Float64}, gams::Vector{Float64}, vecs::Vector{Vector{Float64}},
    laplace::CTSEMLaplaceObjective, U::Integer, theta::Vector{Float64},
    Ls::Vector{Matrix{Float64}}, dL, positions, aws, base::Vector{Float64}, st, lc, rs,
    leaves::Vector{Int})
    blocks = laplace.units.blocks[U]
    npar, d = length(theta), length(base)
    r = _laplace_leaf_lifted(laplace, U, theta, Ls, aws, base, st, lc.C)
    r === nothing && return nothing
    (r.flagged || r.floor) || return 0.0
    na = length(st.ai)
    nx = npar + 2 * na + na^2
    Gb = _SoftQuadratureThetaGradient(laplace, U, theta, Ls, dL, positions, nothing;
        group=collect(Int, st.members), prior=collect(Int, st.idx))
    Gl = _LiftedThetaGradient(Gb, base, collect(Int, st.idx), st.loc, st.ai,
        Matrix{Float64}(r.P), Vector{Float64}(r.g), Vector{Float64}(r.c), npar)
    q = r.q
    tb = zeros(Float64, nx)
    if r.flagged
        g = _laplace_soft_quadrature_reverse(laplace, q, r.cl.objf, r.cl.densef, Gl, nx;
            restrict=st.bi)
        g === nothing && return nothing
        tb .+= g
    elseif r.logdet < 0
        # A floored pair: `h - max(logdet, 0) / 2` is `h`, flat in `q` at the
        # problem's maximum.
        gh = Gl(q)
        gh === nothing && return nothing
        tb .+= gh.theta
    else
        return r.S
    end
    # Less Laplace's `h - logdet / 2`, through the problem's maximum.
    F = _soft_shifted_factor(r.M, st.sub, 0.0)
    F === nothing && return nothing
    tl = zeros(Float64, nx)
    _soft_factored_close!(tl, Gl, q, 1.0, _SoftGamma(-0.5, F, st.sub),
        zeros(Float64, length(q)), F, st.sub) === nothing && return nothing
    tb .-= tl
    all(isfinite, tb) || return nothing
    @inbounds for t in 1:npar
        thetabar[t] += tb[t]
    end
    na == 0 && return r.S
    ia = Int[st.idx[k] for k in st.ai]
    # `c` is the unit's ancestors' coordinates.
    @inbounds for j in 1:na
        zbar[ia[j]] += tb[npar + j]
    end
    # `g = -grad_A h_b`, the leaf's members' and the prior's slope.
    gbar = tb[(npar + na + 1):(npar + 2 * na)]
    if any(!iszero, gbar)
        B = zeros(Float64, d)
        B[ia] .= gbar
        rd = _soft_quadrature_directional(Gb, base, B)
        rd === nothing && return nothing
        thetabar .-= rd.theta
        zbar .-= rd.z
    end
    # `P = C_AA - Cb_AA`, through its floor where that binds: the members'
    # curvature by a trace pass over them, the lifted curvature's block along
    # each eigenvector of `Pbar` lifted to `M`.
    Pb = reshape(tb[(npar + 2 * na + 1):nx], na, na)
    Pbar = (Pb .+ transpose(Pb)) ./ 2
    if r.floored
        E0 = _ctsem_symeig(Matrix{Float64}(_dense_sym(r.P0 + I)))
        Pbar = _dense_sym(_soft_node_floored_curvature_adjoint(E0.vectors, E0.values, Pbar))
    end
    if any(!iszero, Pbar)
        n = length(st.idx)
        Gq = zeros(Float64, n, n)
        Gq[st.ai, st.ai] .= .-Pbar
        _soft_quadrature_trace!(thetabar, zbar, Gb, base,
            _SubtreeMemberGamma(Gq, st.loc)) || return nothing
        E = _ctsem_symeig(Pbar)
        for k in 1:na
            iszero(E.values[k]) && continue
            push!(gams, E.values[k])
            push!(vecs, _laplace_leaf_lift(blocks, st, rs, lc, leaves, E.vectors[:, k], d))
        end
    end
    return r.S
end

"""
    _laplace_block_soft_gradient!(row, laplace, U, theta, Ls, dLlevels,
        dLsolved, M, curvature)

The gradient of `_laplace_block_soft_term` at the unit's maximum
(`laplace.modes[U]`), `M` its curvature and `curvature` its factorization:
`(1 - w) (dT_lap + sum_b dS_b) + w dT_whole + (T_whole - T_lap - sum_b S_b)
dw`, `T_lap` by the seeded route, each leaf's `S_b` by its lifted problem's
reverse pass (`_laplace_leaf_lifted_gradient!`), `T_whole` by the whole unit's
soft reverse, and `dw` through `v' dM v` (`_laplace_rest_lowest`); what the
leaves and `w` leave on the unit's coordinates and on `M` carried through its
maximum by one closing pass. `false` where a piece fails.
"""
function _laplace_block_soft_gradient!(row::Vector{Float64},
    laplace::CTSEMLaplaceObjective, U::Integer, theta::Vector{Float64},
    Ls::Vector{Matrix{Float64}}, dLlevels, dLsolved, M::CTSEMBlockMatrix{Float64},
    curvature)
    spec = laplace.spec
    blocks = laplace.units.blocks[U]
    z = laplace.modes[U]
    npar, d = length(theta), length(z)
    lo, hi = laplace.soft_blend_lo, laplace.soft_blend_hi
    aws = _laplace_workspace!(laplace, Float64, npar)
    positions = [_laplace_level_positions(spec, l) for l in eachindex(spec.levels)]
    factors, elim = curvature
    leaves = _laplace_leaves(blocks)
    rs = _laplace_block_rest(M, blocks, leaves)
    rs === nothing && return false
    rest = _laplace_rest_lowest(M, blocks, leaves; rest=rs)
    w, wp = rest === nothing ? (0.0, 0.0) :
        _laplace_smoothstep_weight_slope(rest.lambda, lo, hi)
    fill!(row, 0.0)
    # What the leaves and `w` leave for the closing pass: on the unit's
    # coordinates (`zbar`) and on `M` (`gams`, `vecs`), already weighted.
    zbar = zeros(Float64, d)
    gams = Float64[]
    vecs = Vector{Float64}[]
    S = 0.0
    if w < 1
        gS = zeros(Float64, npar)
        einv = Ref{Union{Nothing,Matrix{Float64}}}(nothing)
        for b in leaves
            st = _laplace_ancestry(blocks, b)
            lc = _laplace_leaf_lifted_curvature(M, blocks, b, rs, st, einv)
            lc === nothing && return false
            _laplace_leaf_lifted_gate(lc.C, st, hi) || continue
            s = _laplace_leaf_lifted_gradient!(gS, zbar, gams, vecs, laplace, U, theta,
                Ls, dLlevels, positions, aws, z, st, lc, rs, leaves)
            s === nothing && return false
            S += s
        end
        _laplace_seeded_unit_gradient!(row, laplace, U, theta, Ls, dLlevels, dLsolved,
            M, factors, elim) || return false
        row .+= gS
        row .*= (1 - w)
        zbar .*= (1 - w)
        gams .*= (1 - w)
    end
    if w > 0
        # The whole unit's term as its rule scored it: integrated, or handed off
        # to the floored Laplace term where its softest pair is near a tie
        # (alike members usually are; both flagged), floored, or plain Laplace
        # above the band; each differentiated as such.
        inner = _laplace_unit_objective_gradient(laplace, U, theta, Ls, z, aws)
        ok, ld, _, _ = _laplace_block_factor(M, blocks)
        ok || return false
        logdetM = ld + 2 * inner.hlogdet
        whole = _laplace_soft_quadrature_term(laplace, U, theta, Ls, z, aws; M=M,
            logdetM=logdetM, inner=inner)
        gw = zeros(Float64, npar)
        if whole.flagged
            g = _laplace_soft_quadrature_unit_adjoint(laplace, U, theta)
            g === nothing && return false
            gw .= g
        elseif whole.logdet_floor && logdetM < 0
            # The floor binding: `g - max(logdet, 0) / 2` is `g`.
            _laplace_floored_unit_gradient!(gw, laplace, U, theta, Ls, dLlevels) ||
                return false
        else
            _laplace_seeded_unit_gradient!(gw, laplace, U, theta, Ls, dLlevels, dLsolved,
                M, factors, elim) || return false
        end
        row .+= w .* gw
        if wp != 0
            push!(gams, (whole.value - (inner.value - logdetM / 2) - S) * wp)
            push!(vecs, rest.v)
        end
    end
    if !isempty(gams) || any(!iszero, zbar)
        F = _soft_shifted_factor(M, blocks, 0.0)
        F === nothing && return false
        Gw = _SoftQuadratureThetaGradient(laplace, U, theta, Ls, dLlevels, positions,
            nothing)
        _soft_factored_close!(row, Gw, z, 0.0, _SoftGamma(0.0, F, blocks, gams, vecs, vecs),
            zbar, F, blocks) === nothing && return false
    end
    return all(isfinite, row)
end

"""The derivative of `_laplace_rest_lowest`'s eigenvalue in the raw vector,
`v' dM v` along its lifted eigenvector with the unit's maximum moving: the soft
rule's closing pass seeded with `v v'`."""
function _laplace_rest_lambda_gradient(laplace::CTSEMLaplaceObjective, U::Integer,
    theta::Vector{Float64}, Ls, dLlevels, positions, z::Vector{Float64},
    M::CTSEMBlockMatrix{Float64}, v::Vector{Float64})
    blocks = laplace.units.blocks[U]
    F = _soft_shifted_factor(M, blocks, 0.0)
    F === nothing && return nothing
    Gw = _SoftQuadratureThetaGradient(laplace, U, theta, Ls, dLlevels, positions, nothing)
    out = zeros(Float64, length(theta))
    _soft_factored_close!(out, Gw, z, 0.0, _SoftGamma(0.0, F, blocks, [1.0], [v], [v]),
        zeros(Float64, length(z)), F, blocks) === nothing && return nothing
    return out
end

################################################################################
# A nested unit whose curvature does not factor
################################################################################
#
# Where the inner solve ends at a point that is not a strict maximum -- in a
# fit, a line search's long trial where some members' dynamics grow a
# hundredfold over a gap -- a unit's curvature `M` does not factor: it is
# indefinite, or a pivot's condition is past what `_laplace_block_factor`
# accepts. The whole unit's soft rule took such a unit densely: four Jacobi
# decompositions of `d x d` and a Gram-Schmidt basis. On the affect pilot's
# study units, `d` over a thousand, one evaluation took one to two hours on one
# thread while the session's other threads waited on it
# (CT-SEM/review/PILOT-stalls-read-by-gdb-2026-11-25.md).
#
# The line search rejects such points, so their term must be finite, cheap and
# continuous, not accurate. A nested unit takes the Laplace term with each pivot
# of its block elimination floored as the soft rule's nodes floor eigenvalues
# (`_laplace_soft_node_curvature_floor`, `f`):
#
#     T = g - (1/2) sum_b logdet f(P_b),
#
# the blocks eliminated innermost first, as `_laplace_block_factor` takes them,
# each pivot `P_b` replaced by `f(P_b)` in the elimination as well
# (`_laplace_pivot_floor_elimination`). Where every pivot's eigenvalues are at
# or above the floor's top this is Laplace's own `g - logdet M / 2`, however
# badly conditioned `M` is; elsewhere a soft or negative pivot direction is
# credited what the floor credits a node's. Its cost is the elimination's,
# linear in the members, and it is smooth in `M` (`f` is C2). Its gradient is
# the elimination's reverse (`_laplace_pivot_floor_adjoint`) through the soft
# rule's trace passes and closing solve (`_soft_factored_close!`).

"""
One pivot of `_laplace_pivot_floor_elimination`: `logdet f(P)` and `f(P)^-1`,
exact to first order in `P`'s dual parts (Daleckii-Krein, as
`_laplace_soft_node_floored_curvature`), and the primal eigenpairs `Q, mu` and
floored values `f` its reverse reads.
"""
struct _PivotFloor{T}
    logdet::T
    inverse::Matrix{T}
    Q::Matrix{Float64}
    mu::Vector{Float64}
    f::Vector{Float64}
end

# `h = 1 / f`'s divided difference between two eigenvalues of a pivot, its
# slope where they coincide (the floor's own coincidence rule,
# `_soft_node_floored_curvature_adjoint`).
function _pivot_floor_inverse_divided(a::Float64, b::Float64)
    f = _laplace_soft_node_curvature_floor
    if abs(a - b) <= 1e-12 * max(1.0, abs(a))
        return -_laplace_soft_node_curvature_floor_slope(a) / f(a)^2
    end
    return (1 / f(a) - 1 / f(b)) / (a - b)
end

"""
    _laplace_pivot_floor(P)

Pivot `P` with each eigenvalue floored (`_laplace_soft_node_curvature_floor`), as
a `_PivotFloor`: read as symmetric through both triangles averaged.
"""
function _laplace_pivot_floor(P::AbstractMatrix{T}) where {T}
    n = size(P, 1)
    P0 = Matrix{Float64}(undef, n, n)
    @inbounds for j in 1:n, i in 1:n
        P0[i, j] = (Float64(_laplace_deepvalue(P[i, j])) +
            Float64(_laplace_deepvalue(P[j, i]))) / 2
    end
    E = _ctsem_symeig(P0)
    Q, mu = E.vectors, E.values
    f = Float64[_laplace_soft_node_curvature_floor(x) for x in mu]
    # The middle factor `C` of `f(P)^-1 = Q C Q'`: `diag(1 / f)`, plus at a
    # dual `P` its first-order part.
    C = zeros(T, n, n)
    logdet = zero(T)
    @inbounds for i in 1:n
        C[i, i] = 1 / f[i]
        logdet += log(f[i])
    end
    if T !== Float64
        D = Matrix{T}(undef, n, n)
        @inbounds for j in 1:n, i in 1:n
            D[i, j] = (P[i, j] + P[j, i]) / 2 - P0[i, j]
        end
        Dt = transpose(Q) * D * Q
        @inbounds for j in 1:n, i in 1:n
            C[i, j] += _pivot_floor_inverse_divided(mu[i], mu[j]) * Dt[i, j]
        end
        @inbounds for i in 1:n
            logdet += _laplace_soft_node_curvature_floor_slope(mu[i]) / f[i] * Dt[i, i]
        end
    end
    inverse = zeros(T, n, n)
    @inbounds for j in 1:n, k in 1:n, l in 1:n
        c = C[l, k]
        iszero(c) && continue
        qjk = Q[j, k]
        for i in 1:n
            inverse[i, j] += Q[i, l] * c * qjk
        end
    end
    return _PivotFloor{T}(logdet, inverse, Q, mu, f)
end

# `A * B` and `A' * B` by loops, generic in the element types: never BLAS,
# which takes a process-wide lock (small_linalg.jl).
function _pivot_floor_mul(A::AbstractMatrix, B::AbstractMatrix)
    C = zeros(promote_type(eltype(A), eltype(B)), size(A, 1), size(B, 2))
    @inbounds for j in axes(B, 2), k in axes(A, 2)
        b = B[k, j]
        iszero(b) && continue
        for i in axes(A, 1)
            C[i, j] += A[i, k] * b
        end
    end
    return C
end
function _pivot_floor_mulTN(A::AbstractMatrix, B::AbstractMatrix)
    C = zeros(promote_type(eltype(A), eltype(B)), size(A, 2), size(B, 2))
    @inbounds for j in axes(B, 2), i in axes(A, 2)
        acc = zero(eltype(C))
        for k in axes(A, 1)
            acc += A[k, i] * B[k, j]
        end
        C[i, j] = acc
    end
    return C
end

"""
    _laplace_pivot_floor_elimination(M, blocks)

`M` eliminated as `_laplace_block_factor` eliminates it, innermost block first,
with each pivot replaced by its floored form (`_laplace_pivot_floor`) both in
the log determinant and in the Schur updates it makes to its ancestors:
`(logdet, pivots, coupling)`, `logdet` the sum of `logdet f(P_b)`, `pivots`
the `_PivotFloor`s and `coupling` the couplings as the elimination used them.
Generic in the element type. `nothing` where a pivot's eigenvalues are not
finite.
"""
function _laplace_pivot_floor_elimination(M::CTSEMBlockMatrix{T},
    blocks::Vector{CTSEMLaplaceBlock}) where {T}
    nb = length(blocks)
    diag = [Matrix{T}(d) for d in M.diag]
    coupling = [[Matrix{T}(c) for c in row] for row in M.coupling]
    pivots = Vector{_PivotFloor{T}}(undef, nb)
    logdet = zero(T)
    for b in 1:nb
        p = _laplace_pivot_floor(diag[b])
        all(isfinite, p.mu) || return nothing
        pivots[b] = p
        logdet += p.logdet
        ancestors = blocks[b].ancestors
        isempty(ancestors) && continue
        W = [_pivot_floor_mul(p.inverse, coupling[b][t]) for t in eachindex(ancestors)]
        for t in eachindex(ancestors)
            a = ancestors[t]
            diag[a] .-= _laplace_symmetrise(_pivot_floor_mulTN(coupling[b][t], W[t]))
            for s in eachindex(ancestors)
                s == t && continue
                slot = findfirst(==(ancestors[s]), blocks[a].ancestors)
                slot === nothing && continue
                coupling[a][slot] .-= _pivot_floor_mulTN(coupling[b][t], W[s])
            end
        end
    end
    return (logdet=logdet, pivots=pivots, coupling=coupling)
end

"""
    _laplace_pivot_floor_adjoint(F, blocks)

The gradient of `_laplace_pivot_floor_elimination`'s `logdet` with respect to
the curvature it eliminated, `F` its Float64 result: `(diag, coupling)` in the
curvature's own block pattern, the derivative in each stored block, a coupling
block standing for both its entries and their transposes. The elimination
reversed, outermost block first: a pivot's share is `Q diag(f'/f) Q'` and,
through its inverse `h(P) = f(P)^-1` in the Schur updates, the Daleckii-Krein
pullback of what those updates' adjoints ask of it; the couplings' shares are
the updates' own.
"""
function _laplace_pivot_floor_adjoint(F, blocks::Vector{CTSEMLaplaceBlock})
    nb = length(blocks)
    Dbar = [zeros(Float64, k.size, k.size) for k in blocks]
    Cbar = [[zeros(Float64, k.size, blocks[a].size) for a in k.ancestors] for k in blocks]
    for b in nb:-1:1
        p = F.pivots[b]
        Q, mu, f = p.Q, p.mu, p.f
        n = length(mu)
        # `logdet f(P)`'s own share.
        ct = zeros(Float64, n, n)
        @inbounds for i in 1:n
            ct[i, i] = _laplace_soft_node_curvature_floor_slope(mu[i]) / f[i]
        end
        ancestors = blocks[b].ancestors
        if !isempty(ancestors)
            C = F.coupling[b]
            G = p.inverse
            Gbar = zeros(Float64, n, n)
            for t in eachindex(ancestors)
                a = ancestors[t]
                # diag[a] -= C_t' G C_t
                Gbar .-= _pivot_floor_mul(_pivot_floor_mul(C[t], Dbar[a]), transpose(C[t]))
                Cbar[b][t] .-= 2 .* _pivot_floor_mul(_pivot_floor_mul(G, C[t]), Dbar[a])
                for s in eachindex(ancestors)
                    s == t && continue
                    slot = findfirst(==(ancestors[s]), blocks[a].ancestors)
                    slot === nothing && continue
                    # coupling[a][slot] -= C_t' G C_s
                    X = Cbar[a][slot]
                    Gbar .-= _pivot_floor_mul(_pivot_floor_mul(C[t], X), transpose(C[s]))
                    Cbar[b][t] .-= _pivot_floor_mul(_pivot_floor_mul(G, C[s]), transpose(X))
                    Cbar[b][s] .-= _pivot_floor_mul(_pivot_floor_mul(G, C[t]), X)
                end
            end
            # Through `G = h(P)`: Daleckii-Krein on the symmetric part.
            Gt = _pivot_floor_mulTN(Q, _pivot_floor_mul(_laplace_symmetrise(Gbar), Q))
            @inbounds for j in 1:n, i in 1:n
                ct[i, j] += _pivot_floor_inverse_divided(mu[i], mu[j]) * Gt[i, j]
            end
        end
        Dbar[b] = _laplace_symmetrise(_pivot_floor_mul(_pivot_floor_mul(Q, ct), transpose(Q)))
    end
    return (diag=Dbar, coupling=Cbar)
end

"""
    _laplace_pivot_floor_term(laplace, U, values, Ls, u, aws, inner)

Nested unit `U`'s term at `u`, where its curvature does not factor: `g - (1/2)
sum_b logdet f(P_b)` (the section's header), from the curvature at `u` formed
afresh, `inner` the unit objective there. `NaN` where the elimination cannot
be made.
"""
function _laplace_pivot_floor_term(laplace::CTSEMLaplaceObjective, U::Integer,
    values::AbstractVector{T}, Ls, u::AbstractVector{T}, aws, inner) where {T}
    M = _laplace_unit_curvature(laplace, U, values, Ls, u)::CTSEMBlockMatrix{T}
    F = _laplace_pivot_floor_elimination(M, laplace.units.blocks[U])
    F === nothing && return _ctsem_nan(T)
    return inner.value - inner.hlogdet - F.logdet / 2
end

"""
    _laplace_pivot_floor_gradient!(row, laplace, U, theta, Ls, dLlevels)

`_laplace_pivot_floor_term`'s gradient at unit `U`'s mode into `row`: `g`'s own,
and `logdet`'s through `M`'s trace passes, `-Gamma / 2` with `Gamma` the
elimination's adjoint (`_laplace_pivot_floor_adjoint`), closed through the
mode's movement by the implicit function theorem (`_soft_factored_close!`), on
`M`'s own elimination where it is not singular (`_soft_node_factor`) and on
the floored one's otherwise. `false` where a pass fails.
"""
function _laplace_pivot_floor_gradient!(row::Vector{Float64},
    laplace::CTSEMLaplaceObjective, U::Integer, theta::Vector{Float64},
    Ls::Vector{Matrix{Float64}}, dLlevels)
    spec = laplace.spec
    blocks = laplace.units.blocks[U]
    z = laplace.modes[U]
    M = _laplace_copy_blockmatrix(_laplace_unit_curvature(laplace, U, theta, Ls, z))
    F = _laplace_pivot_floor_elimination(M, blocks)
    F === nothing && return false
    bar = _laplace_pivot_floor_adjoint(F, blocks)
    Gamma = _soft_gamma_entries(-0.5, bar.diag,
        [[c ./ 2 for c in row_] for row_ in bar.coupling], blocks)
    F0 = _soft_node_factor(M, blocks)
    F0 === nothing && (F0 = (logdet=F.logdet,
        factors=[_LDLPivot(p.f, p.Q) for p in F.pivots], coupling=F.coupling))
    positions = [_laplace_level_positions(spec, l) for l in eachindex(spec.levels)]
    G = _SoftQuadratureThetaGradient(laplace, U, theta, Ls, dLlevels, positions, nothing)
    fill!(row, 0.0)
    _soft_factored_close!(row, G, z, 1.0, Gamma, zeros(Float64, length(z)), F0,
        blocks) === nothing && return false
    return all(isfinite, row)
end
