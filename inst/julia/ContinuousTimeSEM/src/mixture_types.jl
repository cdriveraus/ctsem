# The mixture measurement update: its workspace buffers and tape record.
#
# A measurement cell other than a mean -- MANIFESTVAR, THRESHOLDS, ASYMPTOTES,
# WIENER -- that reads a latent state is otherwise evaluated at the predicted
# state, so the row never updates that state through it (the plug-in update).
# Here a row whose observed items have such a cell is integrated over the
# states those cells read: Gauss-Hermite nodes over them from the predicted
# moments, the other states at their regression on them, the row's ordinary
# update at each node, and the posterior the nodes' mixture, collapsed to its
# mean and covariance (`_ekf_mixture_update!`, mixture_update.jl). The node
# count per state is the specification's (`EKFParameters.measurement`); one
# node is the plug-in update.
#
# Items whose states never covary with each other's need not be integrated
# together. They fall into groups -- items joined by a measurement covariance,
# or by touching states that can covary: loaded or read by their cells, and
# joined through the dynamics, the noise, the initial covariance, the
# population block or another item's loadings -- and a row updates the items
# of groups with no non-mean cell reading a state first, then each other group
# in turn, a mixture over that group's states alone (`_ekf_mixture_rows!`): a
# sum of `nodes^states` over the groups where integrating every state together
# takes their product, and the same integral, since the prior and every
# posterior factor over the groups. Groups whose states covary integrated in
# turn are not: each stage's collapse to moments loses what the next needs,
# and on two processes with correlated noise and volatility that cost 3.5e-3
# nats a row at any node count (CT-SEM/review/FILTER-mixture-update-built-2026-12-08.md).

"""
A filter workspace's mixture buffers. `S` the states a non-mean measurement
cell reads and `items` the manifest variables with such a cell
(`_ctsem_mixture_states`); then a row's prior, its factor columns over `S` and
conditional covariance, and each component's log likelihood, log weight,
posterior mean and covariance. The workspace's own also holds `parts`, one
for each group of items (`S` that group's states, `items` its members, those
sharing its noise included), `part` each manifest's group (0 for none), and
the row's items of one stage and its prior covariance (`obs`, `Prow`).
"""
mutable struct CTSEMMixture{T}
    S::Vector{Int}
    items::Vector{Bool}
    m0::Vector{T}
    P0::Matrix{T}
    Pc::Matrix{T}
    B::Matrix{T}
    lls::Vector{T}
    logw::Vector{T}
    means::Matrix{T}
    covs::Array{T,3}
    parts::Vector{CTSEMMixture{T}}
    part::Vector{Int}
    obs::Vector{Int}
    Prow::Matrix{T}
    z::Vector{Float64}
    # The rule over `S` (`_mixture_rule!`): its points' standard normal
    # coordinates, their log weights, and the settings it was made for.
    rz::Matrix{Float64}
    rlw::Vector{Float64}
    rkey::NTuple{3,Int}
    # The update group's cells a node evaluates again (`_ctsem_mixture_cells`),
    # on the workspace's own mixture: their places in the group, the positions
    # they write, their expressions and what each reads. No expressions where a
    # node evaluates the whole group.
    cells::Vector{Int}
    cell_indices::Vector{Int}
    cell_exprs::Vector{CTSEMExpr}
    cell_supports::Vector{Vector{Int}}
    cell_tipred::Vector{Vector{Int}}
end

CTSEMMixture{T}(S::Vector{Int}, items::Vector{Bool}, n::Int) where {T} =
    CTSEMMixture{T}(S, items, zeros(T, n), zeros(T, n, n), zeros(T, n, n),
        zeros(T, n, length(S)), T[], T[], zeros(T, n, 0), zeros(T, n, n, 0),
        CTSEMMixture{T}[], zeros(Int, length(items)), zeros(Int, length(items)),
        zeros(T, n, n), zeros(length(S)), zeros(0, 0), Float64[], (0, 0, 0),
        Int[], Int[], CTSEMExpr[], Vector{Int}[], Vector{Int}[])

"""
    _mixture_rule!(mix, rule)

The points a mixture over `mix`'s states takes, as their standard normal
coordinates (one column a point) and log weights summing to one, kept on `mix`
for the settings `rule` (`CTSEMMeasurementRule`). The product Gauss-Hermite
rule at `rule.nodes` a state, unless `rule.points` is positive and the product
rule has more points than the lattice-t set at `rule.points` a shift, as the
refined fit chooses a block's rule (`_rule_block_product`): then that set
(`_mixture_lattice_rule`). The product rule's points grow as the nodes to the
power of the states; the lattice's do not.
"""
function _mixture_rule!(mix::CTSEMMixture, rule)
    r = length(mix.S)
    key = (r, rule.nodes, rule.points)
    mix.rkey == key && return mix.rz, mix.rlw
    q = rule.nodes
    choice = CTSEMRuleChoice(rule.points > 0 ? :mixed : :product, q, rule.points)
    if _rule_block_product(choice, r)
        Z, lw = _mixture_product_rule(r, q)
    else
        Z, lw = _mixture_lattice_rule(r, rule.points)
    end
    mix.rz = Z
    mix.rlw = lw
    mix.rkey = key
    return Z, lw
end

"""
    ctsem_mixture_lattice(objective)

The widest group of states the measurement integrates together on the lattice
rule rather than the product rule (`_mixture_rule!`), as its count of states
and its points; zeros where every group takes the product rule. What a fit's
message names.
"""
function ctsem_mixture_lattice(objective)
    sp = _ctsem_params(objective)
    rule = sp.measurement
    out = [0, 0]
    (rule.nodes > 1 && rule.points > 0) || return out
    ws = _init_continuous_ekf_workspace(Float64, sp)
    mixes = isempty(ws.mix.parts) ? [ws.mix] : ws.mix.parts
    choice = CTSEMRuleChoice(:mixed, rule.nodes, rule.points)
    for mix in mixes
        r = length(mix.S)
        (r == 0 || r <= out[1] || _rule_block_product(choice, r)) && continue
        out = [r, length(_mixture_rule!(mix, rule)[2])]
    end
    return out
end

"""The product Gauss-Hermite rule over `r` standard normal coordinates, `q`
nodes each: `q^r` points, the first coordinate varying fastest."""
function _mixture_product_rule(r::Int, q::Int)
    gx, gw = _gauss_hermite(q)
    J = q^r
    Z = Matrix{Float64}(undef, r, J)
    lw = zeros(J)
    for jj in 1:J
        k = jj - 1
        for d in 1:r
            id = k % q + 1
            k = k ÷ q
            Z[d, jj] = sqrt(2.0) * gx[id]
            lw[jj] += log(gw[id] / sqrt(pi))
        end
    end
    return Z, lw
end

"""
    _mixture_lattice_rule(r, n)

The refined fit's lattice-t set over `r` standard normal coordinates
(`_point_set_lattice`: a rank-1 lattice through t4 marginals, `n` points a
shift, `n` a power of two, eight shifts and a tenth more points from the
normal), placed at the origin on the unit scale and weighed for the normal,
the weights normalised. Its points are then moved by the one affine map that
gives them, under those weights, mean zero and covariance the identity, as the
product rule's have: a row whose items do not read the states keeps its prior's
moments exactly, and the rule integrates every polynomial of degree two.
"""
function _mixture_lattice_rule(r::Int, n::Int)
    ispow2(n) || throw(ArgumentError("a mixture's lattice takes a power of two points a shift"))
    ps = _point_set_lattice(r, n, (:mixture, r))
    E = Matrix{Float64}(LinearAlgebra.I, r, r)
    pl = _point_set_place(ps, zeros(r), E, E, 0.0)
    Z = copy(pl.Z)
    J = size(Z, 2)
    lw = Vector{Float64}(undef, J)
    for j in 1:J
        s = 0.0
        for d in 1:r
            s += Z[d, j]^2
        end
        lw[j] = pl.logw[j] - s / 2 - r * log(2pi) / 2
    end
    top = maximum(lw)
    tot = 0.0
    for j in 1:J
        tot += exp(lw[j] - top)
    end
    lw .-= top + log(tot)
    w = exp.(lw)
    zbar = Z * w
    Z .-= zbar
    C = (Z .* transpose(w)) * transpose(Z)
    L = cholesky(Symmetric(C)).L
    return Matrix(L \ Z), lw
end

function CTSEMMixture{T}(S::Vector{Int}, items::Vector{Bool}, n::Int,
    groups::Vector{Vector{Int}}, members::Vector{Vector{Bool}}) where {T}
    mix = CTSEMMixture{T}(S, items, n)
    for g in eachindex(groups)
        push!(mix.parts, CTSEMMixture{T}(groups[g], members[g], n))
        for i in eachindex(members[g])
            members[g][i] && (mix.part[i] = g)
        end
    end
    return mix
end

"""
    _ctsem_mixture_cells!(mix, sp, update_indices, n)

Keep on `mix` the update group's cells a mixture row evaluates again at each
node: those that read a state, and those that read a position one of those
writes. The rest take the same value at every node, the value the group gave
them at the row's prior, which the filter and the sweep evaluate before the
row's update; so a node leaves them as they are, and their cotangents go back
through that evaluation's record once rather than through every node's. On a
Wiener mixture whose drift and boundary cells read the row's TD predictors two
cells in three were of that kind. Only where the group is expressions
(`CTSEMExpr`), whose states are known; compiled cells are all evaluated, as
before.
"""
function _ctsem_mixture_cells!(mix::CTSEMMixture, sp::EKFParameters,
    update_indices::AbstractVector{Int}, n::Int)
    K = length(update_indices)
    (K == 0 || isempty(mix.S)) && return mix
    exprs = sp.update_transforms
    exprs isa Vector{CTSEMExpr} || return mix
    pars = CTSEMPars(zeros(length(sp.mutables)), sp.parameter_axis)
    ntd = hasproperty(pars, :TDPREDEFFECT) ? size(pars.TDPREDEFFECT, 2) : 0
    supports, tipred = _ctsem_complex_transform_supports(exprs, update_indices, sp, n, ntd)
    node = [!isempty(exprs[k].states) || exprs[k].form === _XFORM_SCALED_STATE
        for k in 1:K]
    grow = true
    while grow
        grow = false
        written = Set(update_indices[k] for k in 1:K if node[k])
        for k in 1:K
            node[k] && continue
            any(in(written), supports[k]) || continue
            node[k] = true
            grow = true
        end
    end
    sub = findall(node)
    (isempty(sub) || length(sub) == K) && return mix
    mix.cells = sub
    mix.cell_indices = update_indices[sub]
    mix.cell_exprs = exprs[sub]
    mix.cell_supports = supports[sub]
    mix.cell_tipred = tipred[sub]
    return mix
end

"""Whether a workspace's rows can take the mixture update: a state read by a
non-mean measurement cell, and more than one node a state."""
@inline _mixture_possible(ws) = !isempty(ws.mix.S) && ws.sp.measurement.nodes > 1

"""
One row's mixture on the adjoint tape. `begin_entry` is the program index of
its `:mixbegin`; component `j`'s entries are `starts[j]:stops[j]`. `z` the
components' standard normal coordinates over `S`, `B` the factor columns, then
each component's log weight, log likelihood, posterior mean and covariance.
"""
mutable struct CTSEMMixtureRecord{T}
    begin_entry::Int
    starts::Vector{Int}
    stops::Vector{Int}
    S::Vector{Int}
    z::Matrix{Float64}
    B::Matrix{T}
    logw::Vector{T}
    lls::Vector{T}
    means::Matrix{T}
    covs::Array{T,3}
end

CTSEMMixtureRecord{T}() where {T} = CTSEMMixtureRecord{T}(0, Int[], Int[], Int[],
    zeros(0, 0), zeros(T, 0, 0), T[], T[], zeros(T, 0, 0), zeros(T, 0, 0, 0))

"""
The mixture reverse's scratch, one set a tape (`_reverse_mixture!`): the
components' posterior weights and the cotangents it forms, sized by
`_mixture_scratch!` as rows of other shapes arrive. Allocated per row, the
gradient of a two-state model at 7 nodes allocated 2 MB a call and the
hand-coded Hessian 99 MB.
"""
mutable struct CTSEMMixtureScratch{T}
    π::Vector{T}
    μ::Vector{T}
    μ̄::Vector{T}
    Σ̄::Matrix{T}
    Σ̄s::Matrix{T}
    d::Vector{T}
    Σ̄d::Vector{T}
    h::Vector{T}
    x̄0::Vector{T}
    P̄0::Matrix{T}
    B̄::Matrix{T}
    G::Matrix{T}
    U::Matrix{T}
    Ubar::Matrix{T}
    Pp::Matrix{T}
    cholB::Matrix{T}
    cholZ::Matrix{T}
end

CTSEMMixtureScratch{T}() where {T} = CTSEMMixtureScratch{T}(T[], T[], T[],
    zeros(T, 0, 0), zeros(T, 0, 0), T[], T[], T[], T[], zeros(T, 0, 0), zeros(T, 0, 0),
    zeros(T, 0, 0), zeros(T, 0, 0), zeros(T, 0, 0), zeros(T, 0, 0), zeros(T, 0, 0),
    zeros(T, 0, 0))

"""The scratch sized for a row of `n` states, `r` read and `J` components:
each buffer made again only where its size changes."""
function _mixture_scratch!(sc::CTSEMMixtureScratch{T}, n::Int, r::Int, J::Int) where {T}
    length(sc.π) == J || (resize!(sc.π, J); resize!(sc.h, J))
    if length(sc.μ) != n
        for v in (sc.μ, sc.μ̄, sc.d, sc.Σ̄d, sc.x̄0)
            resize!(v, n)
        end
        sc.Σ̄ = zeros(T, n, n)
        sc.Σ̄s = zeros(T, n, n)
        sc.P̄0 = zeros(T, n, n)
    end
    if size(sc.B̄) != (n, r)
        sc.B̄ = zeros(T, n, r)
        sc.G = zeros(T, n, r)
    end
    if size(sc.U) != (r, r)
        sc.U = zeros(T, r, r)
        sc.Ubar = zeros(T, r, r)
        sc.Pp = zeros(T, r, r)
        sc.cholB = zeros(T, r, r)
        sc.cholZ = zeros(T, r, r)
    end
    return sc
end

"""
What the adjoint tape keeps of one mixture update (`_ekf_mixture_update!`) in
place of its components' records: the inputs that give the update again. The
reverse pass runs the update again from them, walks its components back and
drops their records (`_reverse_mixture_check!`), so a subject's tape holds one
row's components at a time instead of every row's. `part` is the mixture (0
the workspace's own, `g` its group `g`), `obs` the row's items in it, `m0` and
`P0` its prior, `vals` the parameter vector at the positions the predict, TD
and update groups write by row (`_mixture_written`), then the row's context.
Part -1 is a row's runs over its drawn values (`_ekf_drawn_update!`).
"""
mutable struct CTSEMMixtureCheck{T}
    part::Int
    obs::Vector{Int}
    nobs::Int
    m0::Vector{T}
    P0::Matrix{T}
    vals::Vector{T}
    time::Float64
    dt::Float64
    subject::Int
    row::Int
    obs_col::Int
    log2pi::Float64
    steps::Int
    # Where rows are run once per drawn value (drawn_update.jl): the row's TD
    # predictors as the update read them and the values it held, which a run
    # of it again puts back. Empty otherwise.
    td::Vector{Float64}
    pin::Vector{Int}
end

CTSEMMixtureCheck{T}() where {T} = CTSEMMixtureCheck{T}(0, Int[], 0, T[], zeros(T, 0, 0),
    T[], 0.0, 0.0, 0, 0, 0, 0.0, 0, Float64[], Int[])

"""
The subject's own inputs to its filter, which a mixture update's run again
reads as the forward did (`_reverse_mixture_check!`): the filter workspace, the
parameter object the filter's cells write, the data, TD predictors and TI
predictor values, the same objects so the update runs at the same types.
"""
struct CTSEMMixtureReplay{WS,P,D,TD,TI}
    ws::WS
    pars::P
    data::D
    tdpreds::TD
    tipreds::TI
end

"""`dest` holding `src`'s values, made again only where the shapes differ."""
@inline function _mixture_keep(dest::Array{T,N}, src::Array{T,N}) where {T,N}
    size(dest) == size(src) || (dest = similar(src))
    copyto!(dest, src)
    return dest
end

"""
    _ctsem_mixture_states(sp, update_indices, n, m)

The states a non-mean measurement cell reads, the manifest variables with
such a cell, and their groups: the update group run in order at a probe state
and with each state moved in turn, comparing MANIFESTVAR, THRESHOLDS,
ASYMPTOTES and WIENER cell by cell, as `_ctsem_moment_classes` probes the
predict group. Items are joined where their cells read a common state or a
MANIFESTVAR cell between them is not zero at the probe; a group is each set
so joined that holds an item with such a cell, its states those its items'
cells read. A group that throws at the probe gives none, and the plug-in
update.
"""
function _ctsem_mixture_states(sp::EKFParameters, update_indices::AbstractVector{Int},
    n::Int, m::Int)
    items = fill(false, m)
    none = (Int[], items, Vector{Int}[], Vector{Bool}[])
    isempty(update_indices) && return none
    # Fixed cells at their values, so a measurement covariance fixed at zero
    # joins no items.
    probe = collect(range(0.31, step=0.013, length=length(sp.mutables)))
    map_fixed_values!(probe, sp.fixed_indices, sp.fixed_values)
    parsp = CTSEMPars(copy(probe), sp.parameter_axis)
    names = Symbol[nm for nm in (:MANIFESTVAR, :THRESHOLDS, :ASYMPTOTES, :WIENER,
            :MIXTURE)
        if hasproperty(parsp, nm)]
    isempty(names) && return none
    ntd = hasproperty(parsp, :TDPREDEFFECT) ? size(parsp.TDPREDEFFECT, 2) : 0
    run = function (state)
        pk = copy(probe)
        parsk = CTSEMPars(pk, sp.parameter_axis)
        tdpreds = collect(range(0.19, step=0.007, length=ntd))
        ctx = CTSEMRowContext(state, parsk, tdpreds, _CTSEMProbePredictors(), 0.5, 0.25,
            1, 2)
        apply_complex_transforms_at_indices!(pk, update_indices, sp.update_transforms, ctx)
        return parsk
    end
    base = reshape(collect(range(0.23, step=0.011, length=n)), n, 1)
    S = Int[]
    reads_of = [Int[] for _ in 1:m]
    touch = [Int[] for _ in 1:m]
    root = collect(1:m)
    means = Symbol[nm for nm in (:LAMBDA, :MANIFESTMEANS) if hasproperty(parsp, nm)]
    try
        at = run(base)
        for k in 1:n
            moved = copy(base)
            moved[k, 1] += 0.37
            pk = run(moved)
            # A mean cell that reads the state touches it too.
            for nm in means
                A = getproperty(at, nm)
                Bm = getproperty(pk, nm)
                for c in CartesianIndices(A)
                    A[c] == Bm[c] && continue
                    i = Tuple(c)[1]
                    i <= m && push!(touch[i], k)
                end
            end
            reads = false
            for nm in names
                A = getproperty(at, nm)
                Bm = getproperty(pk, nm)
                for c in CartesianIndices(A)
                    A[c] == Bm[c] && continue
                    reads = true
                    i, j = Tuple(c)
                    if nm === :MANIFESTVAR
                        _mixture_mark!(items, reads_of, i, k, m)
                        _mixture_mark!(items, reads_of, j, k, m)
                    elseif nm === :ASYMPTOTES
                        for q in eachindex(sp.asymptoterow)
                            sp.asymptoterow[q] == i && _mixture_mark!(items, reads_of, q, k, m)
                        end
                    else
                        _mixture_mark!(items, reads_of, i, k, m)
                    end
                end
            end
            reads && push!(S, k)
        end
        V = at.MANIFESTVAR
        for c in CartesianIndices(V)
            i, j = Tuple(c)
            (i != j && i <= m && j <= m && !iszero(V[c])) && _mixture_join!(root, i, j)
        end
        if hasproperty(at, :LAMBDA)
            L = at.LAMBDA
            for c in CartesianIndices(L)
                i, k = Tuple(c)
                (i <= m && k <= n && !iszero(L[c])) && push!(touch[i], k)
            end
        end
    catch
        return (Int[], fill(false, m), Vector{Int}[], Vector{Bool}[])
    end
    # States that can covary: off the diagonal of the dynamics, a TD
    # impulse's Jacobian, the noise or the initial covariance at the probe
    # (fixed cells at their values), the population block's states, and the
    # states any one item touches, whose update couples them. Items touching
    # one such set integrate together.
    lroot = collect(1:n)
    for nm in (:DRIFT, :JAx, :Jtd, :DIFFUSION, :T0VAR)
        hasproperty(parsp, nm) || continue
        A = getproperty(parsp, nm)
        for c in CartesianIndices(A)
            i, j = Tuple(c)
            (i != j && i <= n && j <= n && !iszero(A[c])) && _mixture_join!(lroot, i, j)
        end
    end
    pop = sp.population_indices
    for a in 2:length(pop)
        _mixture_join!(lroot, pop[1], pop[a])
    end
    for i in 1:m
        append!(touch[i], reads_of[i])
        for a in 2:length(touch[i])
            _mixture_join!(lroot, touch[i][1], touch[i][a])
        end
    end
    first = zeros(Int, n)
    for i in 1:m, k in touch[i]
        c = _mixture_root(lroot, k)
        first[c] == 0 ? (first[c] = i) : _mixture_join!(root, i, first[c])
    end
    groups = Vector{Int}[]
    members = Vector{Bool}[]
    seen = Int[]
    for i in 1:m
        items[i] || continue
        g = _mixture_root(root, i)
        g in seen && continue
        push!(seen, g)
        mem = [_mixture_root(root, j) == g for j in 1:m]
        st = Int[]
        for j in 1:m
            mem[j] && append!(st, reads_of[j])
        end
        push!(groups, sort!(unique!(st)))
        push!(members, mem)
    end
    return (S, items, groups, members)
end

"""Item `i` has a non-mean cell that reads state `k`."""
function _mixture_mark!(items, reads_of, i::Int, k::Int, m::Int)
    i <= m || return nothing
    items[i] = true
    (isempty(reads_of[i]) || last(reads_of[i]) != k) && push!(reads_of[i], k)
    return nothing
end

function _mixture_root(root::Vector{Int}, i::Int)
    while root[i] != i
        i = root[i]
    end
    return i
end

_mixture_join!(root::Vector{Int}, i::Int, j::Int) =
    (root[_mixture_root(root, i)] = _mixture_root(root, j); nothing)
