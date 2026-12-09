################################################################################
# Members coupled to theta linearly in the cells their effects reach
################################################################################

# A member's summary is a quadratic in its raw effects `b` whose linear term
# moves with theta, `h - G (theta_c - thref_c)` over the coupled positions
# `theta_c` (`R`, then the member's own): a straight line in each raw
# parameter. Theta reaches the member's likelihood through the model's cells,
# and a cell can be any expression of the raw parameters. In `dr1 + sdst * z`
# a study's shift is a product of two, which lines in `sdst` and in `z` follow
# only near the estimate: on the affect pilot that put the persons' part of
# the map at 4.5 times a map that fits. So the line is moved into the cells
# that read `b`, evaluated with the member's effects at the reference:
# `h - B (K(theta) - K(thref)) - G_r (theta_c - thref_c)`, with `B = G J^+`
# (`J` the cells' slope in `theta_c` at the reference, minimum norm) and
# `G_r = G - B J` what the cells' slopes do not span (the spread of effects the
# filter integrates is one such: it reaches the likelihood through no cell).
# To first order nothing changes; what is added is every expression of theta
# inside those cells beyond the first. It is a fixed function of theta, so the
# change of variables stays exact.
#
# The summary is a quadratic in `b`, so what it follows linearly is a move of
# the effects, not of a cell: a cell that is a transform of the effects plus
# an expression of theta (a drift's `-log1p_exp(dr1 + sdst * z + b)`) moves
# with theta as the effects would move it, by the transform's slope there, not
# its slope at the reference. So each cell's move is read through its inverse
# along the effects: `u_k` such that the effects moved by `u_k d_k` (`d_k` the
# cell's slope in `b` over its square, so a small `u_k` moves the cell by
# `u_k`) move the cell as theta does, `phi_k(u_k) = K_k(theta)`. A cell linear
# in `b` reads `u_k = K_k(theta) - K_k(thref)`. `phi_k` is tabulated at the
# build over the cell's spread under theta's covariance and read by cubic
# Hermite interpolation (`_jmap_cell_inverse`), so a gradient costs what the
# cells' line did. On the 144-person replica the units' centres the map
# predicts at draws from the fit's normal erred 6.9 (sum of squares in the
# whitened effects) read linearly in the cells and 1.25 through their
# inverses (`cellcheck4.jl`).
#
# Moving the summary's argument instead, the effects shifted to put the cells
# where theta puts them, is exact only where a move of `b` reproduces a
# parameter's move of the cells. On the pilot, whose persons' effects reach
# several cells each scaled by a parameter of its own, that held for 14% of
# the couplings, and a least-squares shift for the rest diverged
# (`scripts/map-cells-2026-12/cellcheck.jl`, `cellcheck2.jl`, `cellcheck3.jl`).
#
# The cells are those the likelihood reads: every cell but PARS's, which a
# cell's expression has composed into it before any row, less those a row
# group computes, plus those a row group reads, and not a stationary start's
# T0 cells. A PARS cell taken as read holds its effect where it is, and on the
# 144-person replica of the pilot that left the map's misfit at 1.8 where the
# cells read gave 1.1.

"""A worker's scratch for the cells: a member's values `v`, its subject values
`sv`, the layer `ap` and its cotangent `apbar`, the subject values' cotangent
`svbar`, the values' `vbar`, the regular pullback's seeded duals `scratch`,
the TI predictor row `tip`, and the cells `y` and a cotangent on them `t`."""
struct _JMapCellWork
    v::Vector{Float64}
    sv::Vector{Float64}
    ap::Vector{Float64}
    apbar::Vector{Float64}
    svbar::Vector{Float64}
    vbar::Vector{Float64}
    scratch::Vector{ForwardDiff.Dual{Nothing,Float64,1}}
    tip::Vector{Float64}
    y::Vector{Float64}
    t::Vector{Float64}
end

function _JMapCellWork(laplace::CTSEMLaplaceObjective, nv::Int)
    nall = length(laplace.objective.subject_objectives[1].params.mutables)
    return _JMapCellWork(zeros(nv), Float64[], zeros(nall), zeros(nall), Float64[],
        zeros(nv), ForwardDiff.Dual{Nothing,Float64,1}[], Float64[], Float64[], Float64[])
end

# The layer's cells in `want` alone, group by group as `_apply_regular_groups!`
# runs them.
@inline _jmap_cell_groups!(ap, sv, ::Tuple{}, cells, want, g::Int) = nothing
@inline function _jmap_cell_groups!(ap, sv, groups::Tuple, cells, want, g::Int)
    _jmap_cell_group!(ap, sv, groups[1], cells[g], want)
    return _jmap_cell_groups!(ap, sv, Base.tail(groups), cells, want, g + 1)
end

function _jmap_cell_group!(ap::Vector{Float64}, sv::Vector{Float64}, group::Vector{F},
    cells::Vector{Int}, want::Vector{Bool}) where {F}
    @inbounds for k in eachindex(group)
        c = cells[k]
        want[c] && (ap[c] = group[k](sv)::Float64)
    end
    return nothing
end

"""Member `c`'s cells at its values `v`, into `out`."""
function _jmap_cells_eval!(out::Vector{Float64}, w::_JMapCellWork,
    laplace::CTSEMLaplaceObjective, c::_JMapCells, v::Vector{Float64})
    subj = laplace.objective.subject_objectives[c.subject]
    sp = subj.params
    _materialize_subject_values!(w.sv, v, sp, _ctsem_tipred_vector(subj.tipreds, v, w.tip))
    _jmap_cell_groups!(w.ap, w.sv, sp.regular_groups, sp.regular_group_cells, c.want, 1)
    @inbounds for k in eachindex(c.cells)
        out[k] = w.ap[c.cells[k]]
    end
    return out
end

"""The cotangent `cbar` on member `c`'s cells at its values `v`, carried to
the values and added into `vbar`: the layer's own reverse pass
(`_ctsem_regular_pullback!`, `_ctsem_ti_pullback!`)."""
function _jmap_cells_vjp!(vbar::Vector{Float64}, w::_JMapCellWork,
    laplace::CTSEMLaplaceObjective, c::_JMapCells, v::Vector{Float64},
    cbar::Vector{Float64})
    subj = laplace.objective.subject_objectives[c.subject]
    sp = subj.params
    _materialize_subject_values!(w.sv, v, sp, _ctsem_tipred_vector(subj.tipreds, v, w.tip))
    n = length(w.sv)
    resize!(w.svbar, n)
    fill!(w.svbar, 0.0)
    if length(w.scratch) < n
        D1 = ForwardDiff.Dual{Nothing,Float64,1}
        append!(w.scratch, fill(D1(NaN, ForwardDiff.Partials((0.0,))), n - length(w.scratch)))
    end
    @inbounds for k in eachindex(c.cells)
        w.apbar[c.cells[k]] = cbar[k]
    end
    _ctsem_regular_pullback!(w.svbar, w.apbar, w.sv, sp, c.supports, w.scratch)
    @inbounds for k in eachindex(c.cells)
        w.apbar[c.cells[k]] = 0.0
    end
    _ctsem_ti_pullback!(vbar, w.svbar, sp, subj.tipreds, v)
    return vbar
end

# `v` as the member's values at the reference with the coupled positions that
# move its cells (`c.moved`) at `th`.
@inline function _jmap_cells_theta!(v::Vector{Float64}, c::_JMapCells, th::AbstractVector)
    copyto!(v, c.vref)
    @inbounds for j in c.moved
        v[j] = th[j]
    end
    return v
end

"""
    _jmap_cell_inverse(c, k, y)

Cell `k`'s move `u` at its value `y` and `du/dy` (sample_map_cells.jl's
header): cubic Hermite between its knots, the end knots' lines beyond.
"""
@inline function _jmap_cell_inverse(c::_JMapCells, k::Int, y::Float64)
    x = c.tx[k]
    u = c.tu[k]
    s = c.ts[k]
    n = length(x)
    @inbounds begin
        y <= x[1] && return u[1] + s[1] * (y - x[1]), s[1]
        y >= x[n] && return u[n] + s[n] * (y - x[n]), s[n]
        j = searchsortedlast(x, y)
        hx = x[j + 1] - x[j]
        t = (y - x[j]) / hx
        t2 = t * t
        t3 = t2 * t
        val = (2t3 - 3t2 + 1) * u[j] + (t3 - 2t2 + t) * hx * s[j] +
              (3t2 - 2t3) * u[j + 1] + (t3 - t2) * hx * s[j + 1]
        der = (6t2 - 6t) * (u[j] - u[j + 1]) / hx + (3t2 - 4t + 1) * s[j] +
              (3t2 - 2t) * s[j + 1]
    end
    return val, der
end

"""
    _jmap_cells_term!(t, w, laplace, c, th)

Member `c`'s cells' part of its linear term at the extended theta `th`,
`B u(K(theta))`, into `t`.
"""
function _jmap_cells_term!(t::Vector{Float64}, w::_JMapCellWork,
    laplace::CTSEMLaplaceObjective, c::_JMapCells, th::AbstractVector)
    nK = length(c.cells)
    resize!(w.y, nK)
    _jmap_cells_eval!(w.y, w, laplace, c, _jmap_cells_theta!(w.v, c, th))
    @inbounds for k in 1:nK
        w.y[k] = first(_jmap_cell_inverse(c, k, w.y[k]))
    end
    _ctsem_mulvec!(t, c.B, w.y)
    return t
end

"""
    _jmap_cells_reverse!(gpos, w, laplace, c, th, tbar)

The reverse of `_jmap_cells_term!`: the cotangent `tbar` of the term carried
to the coupled positions that move the cells (`c.moved`) and added into
`gpos` there.
"""
function _jmap_cells_reverse!(gpos::AbstractVector{Float64}, w::_JMapCellWork,
    laplace::CTSEMLaplaceObjective, c::_JMapCells, th::AbstractVector,
    tbar::Vector{Float64})
    nK = length(c.cells)
    resize!(w.t, nK)
    resize!(w.y, nK)
    _jmap_cells_theta!(w.v, c, th)
    _jmap_cells_eval!(w.y, w, laplace, c, w.v)
    _ctsem_mulTvec!(w.t, c.B, tbar)
    @inbounds for k in 1:nK
        w.t[k] *= last(_jmap_cell_inverse(c, k, w.y[k]))
    end
    vbar = w.vbar
    fill!(vbar, 0.0)
    _jmap_cells_vjp!(vbar, w, laplace, c, w.v, w.t)
    @inbounds for j in c.moved
        gpos[j] += vbar[j]
    end
    return gpos
end

"""
    _jmap_layer_reads(sp, nvalues)

What a model's layer gives the likelihood: over the layer's positions, the
cells it reads (`_jmap_cells` above says which); each regular transform's
support in the subject values (`_ctsem_regular_transform_supports`, for
`nvalues` of them); and each transform's cell.
"""
function _jmap_layer_reads(sp::EKFParameters, nvalues::Int)
    nall = length(sp.mutables)
    lay = _ctsem_layout(sp.parameter_axis)
    span(name) = begin
        i = findfirst(==(name), lay.names)
        i === nothing ? (1:0) : (lay.first[i]:(lay.first[i] + lay.nrows[i] * lay.ncols[i] - 1))
    end
    reads = fill(true, nall)
    reads[span(:PARS)] .= false
    t0m = span(:T0MEANS)
    t0v = span(:T0VAR)
    if sp.stationary
        reads[t0m] .= false
        reads[t0v] .= false
    elseif _stationary_elements_on(sp.stationary_elements)
        el = sp.stationary_elements
        for i in el.means
            i <= length(t0m) && (reads[first(t0m) + i - 1] = false)
        end
        iv = findfirst(==(:T0VAR), lay.names)
        nr = iv === nothing ? 0 : lay.nrows[iv]
        for b in el.blocks, i in b, j in b
            (i <= nr && j <= nr) && (reads[first(t0v) + (j - 1) * nr + i - 1] = false)
        end
    end
    idr = findfirst(==(:DRIFT), lay.names)
    nst = idr === nothing ? 0 : lay.nrows[idr]
    itd = findfirst(==(:TDPREDEFFECT), lay.names)
    ntd = itd === nothing ? 0 : lay.ncols[itd]
    written = Int[]
    for (tfs, ind) in ((sp.predict_transforms, sp.predict_transforms_indices),
                       (sp.update_transforms, sp.update_transforms_indices),
                       (sp.td_transforms, sp.td_transforms_indices))
        idx = findall(ind)
        isempty(idx) && continue
        sup, _ = _ctsem_complex_transform_supports(tfs, idx, sp, nst, ntd)
        for v in sup, k in v
            reads[k] = true
        end
        append!(written, idx)
    end
    reads[written] .= false
    supports = _ctsem_regular_transform_supports(sp, nvalues)
    tfcell = zeros(Int, length(supports))
    for g in eachindex(sp.regular_group_cells)
        cells = sp.regular_group_cells[g]
        tfs = sp.regular_group_tf[g]
        for k in eachindex(cells)
            tfcell[tfs[k]] = cells[k]
        end
    end
    return reads, supports, tfcell
end

const _JMAP_CELL_KNOTS = (0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0, 8.0)

# Cell `k`'s value and its slope along `d` with the effects at `vref + u d`:
# its own evaluation and reverse pass (`probe` holds the cell alone).
function _jmap_cell_point!(w::_JMapCellWork, laplace::CTSEMLaplaceObjective,
    probe::_JMapCells, P::Vector{Int}, d::Vector{Float64}, u::Float64)
    v = w.v
    copyto!(v, probe.vref)
    @inbounds for a in eachindex(P)
        v[P[a]] += u * d[a]
    end
    x = probe.gref
    _jmap_cells_eval!(x, w, laplace, probe, v)
    fill!(w.vbar, 0.0)
    resize!(w.t, 1)
    w.t[1] = 1.0
    _jmap_cells_vjp!(w.vbar, w, laplace, probe, v, w.t)
    s = 0.0
    @inbounds for a in eachindex(P)
        s += w.vbar[P[a]] * d[a]
    end
    return x[1], s
end

"""
    _jmap_cell_table!(c, k, w, laplace, P, F, sd)

Cell `k`'s inverse (sample_map_cells.jl's header) into `c.tx[k]`, `c.tu[k]`
and `c.ts[k]`: knots at `u` out to 8 times `sd`, the cell's spread under
theta's covariance, kept outwards from the reference while the cell rises
with a slope of at least a twentieth of its slope there. `F` is the cell's
slope in the effects at the reference. A cell theta does not spread keeps the
line through the reference.
"""
function _jmap_cell_table!(c::_JMapCells, k::Int, w::_JMapCellWork,
    laplace::CTSEMLaplaceObjective, P::Vector{Int}, F::Vector{Float64}, sd::Float64)
    gk = c.gref[k]
    nF = sum(abs2, F)
    if !(sd > 0 && isfinite(sd) && nF > 0)
        c.tx[k] = [gk]; c.tu[k] = [0.0]; c.ts[k] = [1.0]
        return c
    end
    d = F ./ nF
    want = fill(false, length(c.want))
    want[c.cells[k]] = true
    probe = _JMapCells(c.subject, [c.cells[k]], c.moved, want, zeros(0, 0), c.vref,
        zeros(1), c.supports, Vector{Float64}[], Vector{Float64}[], Vector{Float64}[])
    lo = _jmap_cell_side(w, laplace, probe, P, d, sd, gk, -1.0)
    hi = _jmap_cell_side(w, laplace, probe, P, d, sd, gk, 1.0)
    c.tx[k] = vcat(reverse(lo[1]), gk, hi[1])
    c.tu[k] = vcat(reverse(lo[2]), 0.0, hi[2])
    c.ts[k] = vcat(reverse(lo[3]), 1.0, hi[3])
    return c
end

# One side's knots of `_jmap_cell_table!` (`sgn` -1 or 1), outwards.
function _jmap_cell_side(w::_JMapCellWork, laplace::CTSEMLaplaceObjective,
    probe::_JMapCells, P::Vector{Int}, d::Vector{Float64}, sd::Float64, gk::Float64,
    sgn::Float64)
    xs = Float64[]
    us = Float64[]
    ss = Float64[]
    prev = gk
    for z in _JMAP_CELL_KNOTS
        u = sgn * z * sd
        x, s = _jmap_cell_point!(w, laplace, probe, P, d, u)
        (isfinite(x) && isfinite(s) && s >= 0.05 && sgn * (x - prev) > 0) || break
        push!(xs, x)
        push!(us, u)
        push!(ss, 1 / s)
        prev = x
    end
    return xs, us, ss
end

"""
    _jmap_cells_member!(Gs, w, laplace, i, reads, row, P, R, own, v, S)

Member's coupling through its cells (`_JMapCells`) for subject `i` at its
values `v` at the map's reference: the cells read that read its effects, each
one's slope in theta's coupled positions by its reverse pass (`J`), the
coefficients `B = Gs J^+`, `Gs` less `B J`, and each cell's inverse
(`_jmap_cell_table!`, its spread from theta's covariance `S`). `nothing` where
no coupled position moves those cells.
"""
function _jmap_cells_member!(Gs::Matrix{Float64}, w::_JMapCellWork,
    laplace::CTSEMLaplaceObjective, i::Int, reads, row::Vector{Int}, P::Vector{Int},
    R::Vector{Int}, own::Vector{Int}, v::Vector{Float64}, S::AbstractMatrix{Float64})
    readm, supports, tfcell = reads
    nP = length(P)
    cells = Int[]
    for tf in eachindex(supports)
        cell = tfcell[tf]
        (cell > 0 && readm[cell]) || continue
        any(p -> p <= length(row) && row[p] > 0, supports[tf]) && push!(cells, cell)
    end
    isempty(cells) && return nothing
    sort!(cells)
    nall = length(readm)
    want = fill(false, nall)
    want[cells] .= true
    moved = vcat(R, own)
    none = Vector{Float64}[]
    probe = _JMapCells(i, cells, moved, want, zeros(nP, 0), v, Float64[], supports,
        none, none, none)
    nK = length(cells)
    nR = length(R)
    nc = length(moved)
    J = zeros(nK, nc)
    F = zeros(nK, nP)
    keep = fill(false, nK)
    e = zeros(nK)
    vbar = w.vbar
    for k in 1:nK
        e[k] = 1.0
        fill!(vbar, 0.0)
        _jmap_cells_vjp!(vbar, w, laplace, probe, v, e)
        e[k] = 0.0
        @inbounds for q in 1:nc
            J[k, q] = vbar[moved[q]]
        end
        @inbounds for a in 1:nP
            F[k, a] = vbar[P[a]]
        end
        # A cell is kept where it moves with the effects and with theta.
        keep[k] = any(!iszero, view(F, k, :)) && any(!iszero, view(J, k, :))
    end
    any(keep) || return nothing
    if !all(keep)
        cells = cells[keep]
        J = J[keep, :]
        F = F[keep, :]
        fill!(want, false)
        want[cells] .= true
        nK = length(cells)
    end
    B = _jmap_cells_coefficients(Gs, J)
    c = _JMapCells(i, cells, moved, want, B, v, zeros(nK), supports,
        Vector{Vector{Float64}}(undef, nK), Vector{Vector{Float64}}(undef, nK),
        Vector{Vector{Float64}}(undef, nK))
    _jmap_cells_eval!(c.gref, w, laplace, c, v)
    Sm = Matrix{Float64}(S[moved, moved])
    SJ = zeros(nc)
    for k in 1:nK
        Jk = J[k, :]
        _ctsem_mulvec!(SJ, Sm, Jk)
        _jmap_cell_table!(c, k, w, laplace, P, F[k, :], sqrt(max(dot(Jk, SJ), 0.0)))
    end
    _ctsem_mul!(Gs, B, J, -1.0, true)
    return c
end

"""`G J^+`: the coefficients on the cells, of minimum norm, that give `G`
over the directions `J`'s rows span, from `J J'` with its eigenvalues under
1e-10 of the largest dropped."""
function _jmap_cells_coefficients(G::Matrix{Float64}, J::Matrix{Float64})
    nK = size(J, 1)
    M = zeros(nK, nK)
    _ctsem_mulNT!(M, J, J)
    ev = _ctsem_symeig(M)
    top = maximum(ev.values; init=0.0)
    ivals = [l > 1e-10 * top ? 1 / l : 0.0 for l in ev.values]
    Minv = ev.vectors * Diagonal(ivals) * transpose(ev.vectors)
    GJ = zeros(size(G, 1), nK)
    _ctsem_mulNT!(GJ, G, J)
    B = zeros(size(G, 1), nK)
    _ctsem_mul!(B, GJ, Minv)
    return B
end

"""
    _jmap_cells_build!(G, sampler, P, row, R, own, flat, th, Ls, modes, S)

Each member's coupling through the cells its effects reach, at the map's
reference `th` with its unit at `modes`, and its `G` less the part the cells
now carry (`_jmap_cells_member!`; `S` theta's covariance). A vector over the
flat members, `nothing` for one whose cells read nothing theta moves.
"""
function _jmap_cells_build!(G::Vector{Matrix{Float64}}, sampler::CTSEMSampler,
    P::Vector{Int}, row::Vector{Int}, R::Vector{Int}, own::Vector{Vector{Int}},
    flat::Vector{Int}, th::Vector{Float64}, Ls, modes, S::AbstractMatrix{Float64})
    laplace = sampler.laplace
    spec = laplace.spec
    out = Vector{Union{Nothing,_JMapCells}}(nothing, length(sampler.flat_unit))
    (isempty(flat) || (isempty(R) && all(isempty, own))) && return out
    subjects = laplace.objective.subject_objectives
    nv = length(th)
    # What each parameter set's layer reads, once a set: the subjects of a
    # model share one.
    sets = IdDict{Any,Tuple{Vector{Bool},Vector{Vector{Int}},Vector{Int}}}()
    for s in flat
        U = sampler.flat_unit[s]
        sp = subjects[laplace.units.members[U][sampler.flat_member[s]]].params
        haskey(sets, sp) && continue
        sets[sp] = _jmap_layer_reads(sp, nv + _ctsem_anchor_append(sp, nv) + length(sp.ti_tail))
    end
    _laplace_partition(laplace, length(flat)) do mine, _w
        w = _JMapCellWork(laplace, nv)
        for k in mine
            s = flat[k]
            U = sampler.flat_unit[s]
            mm = sampler.flat_member[s]
            i = laplace.units.members[U][mm]
            v = zeros(nv)
            _laplace_member_values!(v, th, spec, Ls, modes[U], laplace.units.offsets[U][mm])
            out[s] = _jmap_cells_member!(G[s], w, laplace, i, sets[subjects[i].params], row,
                P, R, own[s], v, S)
        end
        return true
    end
    return out
end

"""
    _jmap_cells_jacobians(m, theta, flat)

Each coupled member's cells' moves at `theta` through their inverses
(`_jmap_cell_inverse`), and the moves' slope in theta's coupled positions
(`R`, then its own) there: a reverse pass a cell. `nothing` for a member not
coupled through its cells.
"""
function _jmap_cells_jacobians(m::CTSEMJointMap, theta::AbstractVector, flat::Vector{Int})
    laplace = m.sampler.laplace
    th = _laplace_extend(laplace, collect(Float64, theta))
    out = Vector{Union{Nothing,Tuple{Matrix{Float64},Vector{Float64}}}}(nothing, length(m.G))
    cells = m.cells
    cells === nothing && return out
    _laplace_partition(laplace, length(flat)) do mine, _w
        w = _JMapCellWork(laplace, length(th))
        for k in mine
            s = flat[k]
            c = cells[s]
            c === nothing && continue
            nK = length(c.cells)
            nc = length(c.moved)
            v = _jmap_cells_theta!(zeros(length(th)), c, th)
            y = zeros(nK)
            _jmap_cells_eval!(y, w, laplace, c, v)
            J = zeros(nK, nc)
            e = zeros(nK)
            for j in 1:nK
                e[j] = 1.0
                fill!(w.vbar, 0.0)
                _jmap_cells_vjp!(w.vbar, w, laplace, c, v, e)
                e[j] = 0.0
                u, du = _jmap_cell_inverse(c, j, y[j])
                y[j] = u
                @inbounds for q in 1:nc
                    J[j, q] = du * w.vbar[c.moved[q]]
                end
            end
            out[s] = (J, y)
        end
        return true
    end
    return out
end

"""
    _jmap_cells_refit(c, G, h, J, y, dth)

A refitted member's summary moved into its cells (`_jmap_cells_member!`), the
rows having fitted its coupling's slope `G` whole at their centre, where the
cells' moves stand at `y` with slope `J` (`_jmap_cells_jacobians`) and theta's
coupled positions at `dth`: `B = G J^+` there, `G` less `B J`, and the linear term moved
so the summary is unchanged at the centre. Returns `(c, G, h)`.
"""
function _jmap_cells_refit(c::_JMapCells, G::Matrix{Float64}, h::Vector{Float64},
    J::Matrix{Float64}, y::Vector{Float64}, dth::Vector{Float64})
    B = _jmap_cells_coefficients(G, J)
    BJ = zeros(size(G))
    _ctsem_mul!(BJ, B, J)
    h2 = copy(h)
    _ctsem_mulvec!(h2, BJ, dth, -1.0, true)
    _ctsem_mulvec!(h2, B, y, 1.0, true)
    return _JMapCells(c.subject, c.cells, c.moved, c.want, B, c.vref, c.gref, c.supports,
        c.tx, c.tu, c.ts), G .- BJ, h2
end

"""The coupled members' cells at theta, for the reverse pass: the extended
theta."""
struct _JMapCellsAt
    th::Vector{Float64}
end

"""What the reverse pass needs of the map at theta (`_jmap_at`): the learnt
summaries' (`_JMapFnAt`) and the cells' (`_JMapCellsAt`), each `nothing` where
the map has none."""
struct _JMapAt
    fn::Union{Nothing,_JMapFnAt}
    cells::Union{Nothing,_JMapCellsAt}
end

"""
    _jmap_cells_at!(h, m, theta)

Each member coupled through its cells and without a learnt summary takes its
linear term at theta, `h - B u(K(theta))`, into `h` (a copy of the
map's, its entries replaced, never written in place). Returns what the
reverse pass needs (`_JMapCellsAt`).
"""
function _jmap_cells_at!(h::Vector{Vector{Float64}}, m::CTSEMJointMap, theta::AbstractVector)
    laplace = m.sampler.laplace
    th = _laplace_extend(laplace, collect(Float64, theta))
    nP = length(m.P)
    flat = _jmap_flat(m)
    slot = m.fns === nothing ? nothing : m.fns.slot
    cells = m.cells::Vector{Union{Nothing,_JMapCells}}
    _laplace_partition(laplace, length(flat)) do mine, _w
        w = _JMapCellWork(laplace, length(th))
        t = zeros(nP)
        for k in mine
            s = flat[k]
            c = cells[s]
            (c === nothing || (slot !== nothing && slot[s] != 0)) && continue
            _jmap_cells_term!(t, w, laplace, c, th)
            h[s] = m.h[s] .- t
        end
        return true
    end
    return _JMapCellsAt(th)
end

"""The cotangents the units' reverse pass recorded (`fb`) carried back through
the learnt summaries and the cells to theta, added into `gtheta`."""
function _jmap_at_pullback!(gtheta::Vector{Float64}, m::CTSEMJointMap,
    theta::AbstractVector, at::_JMapAt, fb::_JMapFnBar)
    at.fn === nothing || _jmap_at_pullback!(gtheta, m, theta, at.fn, fb)
    at.cells === nothing || _jmap_cells_pullback!(gtheta, m, at.cells, fb)
    return gtheta
end

# Each coupled member's linear term took `-B u(K(theta))`, so its
# cotangent `linb` (`fb.cellh`) sends `-linb` to the term, carried to theta by
# `_jmap_cells_reverse!`. The members on the pool, each worker summing into
# its own vector.
function _jmap_cells_pullback!(gtheta::Vector{Float64}, m::CTSEMJointMap,
    at::_JMapCellsAt, fb::_JMapFnBar)
    isempty(fb.cellh) && return gtheta
    laplace = m.sampler.laplace
    flat = _jmap_flat(m)
    nP = length(m.P)
    nth = length(at.th)
    cells = m.cells::Vector{Union{Nothing,_JMapCells}}
    total = zeros(nth)
    reduction = ReentrantLock()
    _laplace_partition(laplace, length(flat)) do mine, _w
        w = _JMapCellWork(laplace, nth)
        acc = zeros(nth)
        tbar = zeros(nP)
        for k in mine
            s = flat[k]
            hb = fb.cellh[s]
            (isempty(hb) || all(iszero, hb)) && continue
            c = cells[s]
            c === nothing && continue
            @inbounds for a in 1:nP
                tbar[a] = -hb[a]
            end
            _jmap_cells_reverse!(acc, w, laplace, c, at.th, tbar)
        end
        Base.@lock reduction begin
            total .+= acc
        end
        return true
    end
    @inbounds for t in 1:m.npar
        gtheta[t] += total[t]
    end
    return gtheta
end
