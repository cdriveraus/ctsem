"""
The refined fit's rules placed at every evaluation, and its gradient taken
through the placement.

# Why this exists

The continuation (`laplace_continuation.jl`) holds each flagged unit's rule
fixed in the standardised effects where it was placed, climbs that frozen
objective, and places the rules again between rounds. Its gradient is the
Fisher identity at fixed nodes, which leaves out how the rule's own error
moves with its placement. So the rounds' fixed point is not the maximum of the
objective with the rules placed at the point, the keep rule reads that error
moving as gain or loss, and the density the uncertainty draws on returns a
value placed at the point with a gradient that is not that value's
(`review/SURVEY-quadrature-2026-10-30.md`, sections 4 and 6B).

Here a flagged unit's product rule is placed at its mode and curvature at
every evaluation, as SAS NLMIXED and lme4's `nAGQ` place theirs, and the
gradient is the derivative of that value. One function, smooth wherever the
unit's posterior is one basin, that L-BFGS and the Newton finish climb as they
climb the Laplace objective, and that a sampler reads with a gradient that is
its value's.

# The gradient

A unit's term, its block's effects `u` (`k` of them), its log integrand
`f(u) = sum_m ll_m(theta + L u) - u'u/2` and its mode `c(theta)` with
precision `M = -d2f/du2` there, is

    Q = log sum_j exp(lw_j + f(c + S y_j)) + log|S| - k log(2 pi) / 2

with `y_j` and `lw_j` the unit's fixed point set (`point_sets.jl`: product
Gauss-Hermite or lattice-t), and `S = U^-1` for `M~ = U'U`, `M~` the precision
with its eigenvalues clipped at the prior's (`_quadrature_scale`). With
`pi_j` the normalised node weights,

    dQ/dtheta = sum_j pi_j df/dtheta(z_j)        Fisher, the frozen rule's
              + a' dc/dtheta                     the centre moving
              + <Mbar, dM/dtheta>                the scale and log|S| moving

where `a = sum_j pi_j grad_u f(z_j)` and `Mbar` is what `tr(dS B) - logdet(M~)/2`
asks of `dM~` (`B = sum_j pi_j y_j grad_u f(z_j)'`), carried back
through the Cholesky factor and the clip (`_placed_mbar`). `dM/dtheta` is
total: `M` moves at a fixed centre and with it, so its centre part joins
`a`, `b_i = <Mbar, dM/du_i>`, and by the implicit function theorem
`dc/dtheta = M^-1 d(grad_u f)/dtheta`. With `v = M^-1 (a + b)`:

  - `v' d(grad_u f)/dtheta`: one seeded sweep at the mode along `L v`, the
    derivative of the gradient along it, and the chain through `L(theta)`.
  - `<Mbar, dM/dtheta>` at a fixed centre, `M = I - L'HL`: the sum over
    `Mbar`'s eigendirections of the third derivative along each, which is the
    trace-jet sweep the Laplace log determinant's gradient runs
    (`_laplace_unit_jet_gradient`), a pass per sign, with `Mbar` in place of
    `M^-1`; and `2 <dL/dtheta, H L Mbar>`, `L`'s own derivative, from the
    seeded sweep's further lanes along `L Mbar`.

None of this reads what the point set is, so every family of rule shares it.
For a Gaussian integrand on a product rule the three placement terms cancel,
as they must: the rule is then exact wherever it sits. A lattice rule is not
exact there, but its error is then the same function of the fixed points at
every placement, so it does not move with the parameters.

# What is placed, and what is not

A flagged unit of one block, on the rule the continuation chose for it
(`o.unit_rules`: product or lattice, and its count, by cost for the accuracy,
`_continuation_refine!`), placed as `_continuation_unit_rule` places it: at the
leaf's mode by Newton (`_quadrature_leaf_rule!`) from the Laplace mode, which
the inner solve's Newton follows from the unit's maximum at the last accepted
point of an optimisation, or outside one at the last evaluation (`anchors`,
`_placed_unit!`). Within an
optimisation the units are anchored as the Laplace route's are: searched at a
run's start and where L-BFGS stops, followed between, so a trial's value does
not depend on the trials before it. A unit whose search found more than one
maximum follows each, places its rule at each and shares the integrand
between them by the maxima's Laplace approximations (`_placed_mode_sum!`), so
its term stays continuous through a fold. Every flagged unit is placed. A
nested unit is placed as the continuation places it, each outer block at the
joint mode and its eliminated precision and each leaf at its conditional mode
at every node of the blocks above it (`_placed_outer_sum`), which chains a
second implicit derivative; each block on its own set, the same set at every
node above it. So is a unit no rule reached its target on, on the finest rule
the continuation tried (`_continuation_refine!`): frozen draws do not move
with the parameters, and a climb on them gained what their weights over-read
as it moved, then lost it when they were placed again
(`CT-SEM/review/PLACED-frozen-draws-climb-2026-12-09.md`). The other units
keep their Laplace terms (`o.rest`), and the prior is theirs.

# Deviations the filter integrates

Where each subject's filter integrates deviations of its own (`CTSEMHybrid`),
the integrand at a node is the members' log likelihood with them integrated
exactly (`_HYBRID_FULL`), as the continuation's is, and the leaf's mode and
precision are that integrand's. So are the sweeps at the mode: seeded and jet
sweeps take that mode (`_tan_laplace_context`, `_tan_jet_context`), the closing
term's log determinant weighted one.
"""

using LinearAlgebra

export ctsem_laplace_placed, ctsem_laplace_placed_density,
    ctsem_laplace_placed_evaluate, ctsem_laplace_placed_check,
    ctsem_laplace_placed_hessian, ctsem_laplace_placed_curvature, ctsem_laplace_placed_info,
    ctsem_laplace_placed_optimize, ctsem_laplace_placed_quadrature,
    ctsem_laplace_placed_error

"""
    CTSEMLaplacePlaced

The hybrid with its flagged units' rules placed at every evaluation; see the
module docstring. `cont` is the continuation it was built from, which supplies
the flagged set, the Laplace part (`cont.rest`) and each unit's rule
(`cont.unit_rules`). `placed` are the flagged units, placed at every
evaluation, `sets` each placed unit's point set per block (`point_sets.jl`;
empty for a unit not placed), `se` each placed unit's rule error at the last
evaluation (a lattice rule's shifts' spread, zero for a product rule's), and
`anchors` each placed unit's effects at its maximum where the next
evaluation's Newton starts, with the other maxima it follows (`alt_anchors`,
`_placed_mode_sum!`). Within an optimisation (`running`) they are the maxima
at the last accepted point, moved by the optimiser's per-step callbacks
(`_ctsem_anchor_here!`) from those the last evaluation reached (`modes`,
`alt_modes`); outside one, every evaluation moves them. `live` is how many
maxima carried weight in each unit's term at the last evaluation.
"""
mutable struct CTSEMLaplacePlaced{C} <: CTSEMOptimisable
    cont::C
    placed::Vector{Int}
    sets::Vector{Vector{CTSEMPointSet}}
    se::Vector{Float64}
    anchors::Vector{Vector{Float64}}
    alt_anchors::Vector{Vector{Vector{Float64}}}
    modes::Vector{Vector{Float64}}
    alt_modes::Vector{Vector{Vector{Float64}}}
    live::Vector{Int}
    running::Bool
    cache::Any
    value_cache::Any
    value_calls::Int
    gradient_calls::Int
    seconds_values::Float64
    seconds_gradients::Float64
    seconds_hessian::Float64
    lbfgs::Union{Nothing,CTSEMLBFGSMemory}
    # Per placed unit, its rule's effective points at the last evaluation and
    # at the first after its sets were made (`_placed_rough`).
    unit_ess::Vector{Float64}
    unit_ess_placed::Vector{Float64}
    # The parameters (extended) `modes` were reached at and `anchors` were,
    # from which a maximum a long step loses is followed again
    # (`_laplace_follow_one`).
    mode_values::Vector{Float64}
    anchor_values::Vector{Float64}
end

"""
    ctsem_laplace_placed(o)

The placed objective from the continuation `o`, its flagged set and rules as
`o` holds them: every flagged unit is placed at every evaluation, on the
point sets of the rule `o` chose for it (`o.unit_rules`, `_rule_sets`). Each
placed unit's anchors start at the maxima a search at `o`'s centre finds
(`_laplace_solve_unit_mode!`), its mode first, so at the centre a unit with
one maximum takes `o`'s placed value.
"""
function ctsem_laplace_placed(o::CTSEMLaplaceContinuation)
    laplace = o.laplace
    nunits = length(laplace.units.members)
    placed = copy(o.flagged)
    sets = [CTSEMPointSet[] for _ in 1:nunits]
    for U in placed
        sets[U] = _rule_sets(laplace, U, _continuation_choice(o, U))
    end
    none() = [Vector{Float64}[] for _ in 1:nunits]
    P = CTSEMLaplacePlaced{typeof(o)}(o, placed, sets, fill(NaN, nunits),
        [Float64[] for _ in 1:nunits], none(), [Float64[] for _ in 1:nunits], none(),
        zeros(Int, nunits), false, nothing, nothing, 0, 0, 0.0, 0.0, 0.0, nothing,
        fill(NaN, nunits), fill(NaN, nunits), Float64[], Float64[])
    _placed_search!(P, copy(o.centre); join=false)
    return P
end

"""
    ctsem_laplace_placed_density(P, jacobian_index, jacobian_value, jacobian_slope)

`P` with a density's own terms (`_ctsem_density_prior`, as `ctsem_objective`
takes them) in its prior: what an uncertainty method integrates over where the
refined fit maximised `P`. The rules, the units' modes and the workspaces are
`P`'s, so one of the two is evaluated at a time.
"""
function ctsem_laplace_placed_density(P::CTSEMLaplacePlaced, jacobian_index,
    jacobian_value, jacobian_slope)
    function with_terms(laplace)
        objective = _ctsem_shallow_copy(laplace.objective)
        objective.jacobian_index = Int.(jacobian_index)
        objective.jacobian_value = _ctsem_density_exprs(jacobian_value)
        objective.jacobian_slope = _ctsem_density_exprs(jacobian_slope)
        objective.unit_sum = nothing
        out = _ctsem_shallow_copy(laplace)
        out.objective = objective
        return out
    end
    cont = _ctsem_shallow_copy(P.cont)
    cont.laplace = with_terms(P.cont.laplace)
    cont.rest = P.cont.rest === P.cont.laplace ? cont.laplace : with_terms(P.cont.rest)
    Q = _ctsem_shallow_copy(P)
    Q.cont = cont
    Q.cache = Q.value_cache = nothing
    return Q
end

"""
    _placed_search!(P, theta; join=true)

A search at `theta` for each placed unit's maxima (`_laplace_solve_unit_mode!`:
Newton from the origin, the probes, the known modes, past a maximum near its
fold the one it hands over to, and the random starts where the caller sets
them), each unit anchored on every maximum it
finds and, with `join`, on every one its anchors held (followed to `theta`
by Newton) that the search missed: what a run's start and its stops take
(`_ctsem_anchor_start!`, `_ctsem_take_search_modes!`), as the Laplace route's
merge does (`_ctsem_merge_modes!`). Each maximum one side held and the other
missed goes into the unit's known modes, and `found`, so that later searches
reach it too. Returns how many units' maxima changed; the evaluation caches
are dropped where any did.
"""
function _placed_search!(P::CTSEMLaplacePlaced, theta::Vector{Float64}; join::Bool=true,
    found::CTSEMFoundModes=CTSEMFoundModes())
    laplace = P.cont.laplace
    Ls = _laplace_popchols(theta, laplace.spec)
    np = length(P.placed)
    sets = Vector{Vector{Vector{Float64}}}(undef, np)
    missed = [Vector{Float64}[] for _ in 1:np]
    # A Vector{Bool}, not a BitVector: the units' tasks write their own
    # entries at once, and a BitVector's neighbouring entries share a word, so
    # one task's write can undo another's. A unit whose write was lost kept no
    # anchor, and its first evaluation stopped on a BoundsError (gD1, all
    # units forced).
    changed = fill(false, np)
    _laplace_parallel(laplace, 1:np) do i
        local U, aws, held, searched, d
        U = P.placed[i]
        d = laplace.units.dims[U]
        aws = _laplace_workspace!(laplace, Float64, length(theta))
        held = Vector{Float64}[]
        if join
            for a in vcat(Vector{Float64}[P.anchors[U]], P.alt_anchors[U])
                length(a) == d || continue
                r = _laplace_newton_unit_mode(laplace, U, theta, Ls, aws, a)
                (r.converged && isfinite(r.value)) || continue
                any(h -> _laplace_maxabsdiff(h, r.u) < 1e-4, held) ||
                    push!(held, collect(Float64, r.u))
            end
        end
        _laplace_solve_unit_mode!(laplace, U, theta, Ls, aws)
        searched = vcat(Vector{Float64}[copy(laplace.modes[U])],
            Vector{Float64}[copy(m) for m in laplace.alt_modes[U]])
        if isempty(held)
            sets[i] = searched
            changed[i] = true
            return true
        end
        new = Vector{Float64}[m for m in searched
            if !any(h -> _laplace_maxabsdiff(h, m) < 1e-4, held)]
        missed[i] = vcat(new, Vector{Float64}[h for h in held
            if !any(m -> _laplace_maxabsdiff(h, m) < 1e-4, searched)])
        sets[i] = vcat(held, new)
        changed[i] = !isempty(new)
        return true
    end
    n = 0
    for (i, U) in enumerate(P.placed)
        for m in missed[i]
            _ctsem_known_add!(laplace, U, m, found)
        end
        changed[i] || continue
        P.anchors[U] = sets[i][1]
        P.alt_anchors[U] = sets[i][2:end]
        n += 1
    end
    P.modes = deepcopy(P.anchors)
    P.alt_modes = deepcopy(P.alt_anchors)
    P.mode_values = copy(theta)
    P.anchor_values = copy(theta)
    if n > 0
        P.cache = nothing
        P.value_cache = nothing
    end
    return n
end

"""
    _placed_mbar(sc, B, k)

`Mbar`, the symmetric `k x k` matrix with `<Mbar, dM>` the change in
`tr(dS B) + logdet logdet(S)` for a change `dM` of the unclipped precision
(`logdet` one but under a defensive component, `_placed_leaf!`), `S = U^-1`
and `M~ = U'U` (`_quadrature_scale`). Through the factor: `dS = -S dU S`, so
`tr(dS B) = <Ubar, dU>` with `Ubar = -triu((S B S)')`, and the upper Cholesky's
reverse, `Mbar = sym(S Phi(Ubar U') S')` with `Phi` the upper triangle and half
the diagonal; `logdet(S) = -logdet(M~)/2` adds `-S S'/2`. Through the clip,
`M~ = V max(Lambda, 1) V'`, by the divided differences of `max(., 1)` on the
eigenvalues (Daleckii-Krein).
"""
function _placed_mbar(sc, B::Matrix{Float64}, k::Int; logdet::Real=1.0)
    S = sc.S
    U = sc.U
    SBS = _placed_mm(_placed_mm(S, B), S)
    Ubar = zeros(k, k)
    @inbounds for j in 1:k, i in 1:j
        Ubar[i, j] = -SBS[j, i]
    end
    X = zeros(k, k)
    _ctsem_mulNT!(X, Ubar, U)
    Phi = zeros(k, k)
    @inbounds for j in 1:k, i in 1:j
        Phi[i, j] = i == j ? X[i, i] / 2 : X[i, j]
    end
    W = zeros(k, k)
    _ctsem_mulNT!(W, _placed_mm(S, Phi), S)
    SS = zeros(k, k)
    _ctsem_mulNT!(SS, S, S)
    Mbar = (W .+ transpose(W)) ./ 2 .- (logdet / 2) .* SS
    sc.clipped || return Mbar
    V = sc.vectors
    lam = sc.values
    G = zeros(k, k)
    _ctsem_mulTN!(G, V, _placed_mm(Mbar, V))
    @inbounds for j in 1:k, i in 1:k
        li, lj = lam[i], lam[j]
        K = if abs(li - lj) > 1e-12 * max(abs(li), abs(lj), 1.0)
            (max(li, 1.0) - max(lj, 1.0)) / (li - lj)
        else
            (li + lj) / 2 > 1.0 ? 1.0 : 0.0
        end
        G[i, j] *= K
    end
    out = zeros(k, k)
    _ctsem_mulNT!(out, _placed_mm(V, G), V)
    return (out .+ transpose(out)) ./ 2
end

"""`A * B` for the rule's small matrices, by the engine's kernel rather than a
BLAS product, which takes OpenBLAS's process-wide lock (`small_linalg.jl`)."""
function _placed_mm(A::AbstractMatrix{Float64}, B::AbstractMatrix{Float64})
    C = zeros(size(A, 1), size(B, 2))
    _ctsem_mul!(C, A, B)
    return C
end

"""`A * x`, by the engine's kernel."""
function _placed_mv(A::AbstractMatrix{Float64}, x::AbstractVector{Float64})
    # `_ctsem_mulvec!` reads `x[1:size(A, 2)]` unchecked.
    size(A, 2) == length(x) || throw(DimensionMismatch(string("a ", size(A, 1), " x ",
        size(A, 2), " matrix times a vector of ", length(x))))
    y = zeros(size(A, 1))
    _ctsem_mulvec!(y, A, x)
    return y
end

"""
    _placed_block_dir!(dir, spec, Ls, units, U, b, w; add = false)

Block `b` of unit `U`, a vector `w` over the whole block, as a direction on the
raw parameters: the level's root applied to the level's coordinates, and
`sigma` at each missing TI value a subject block holds after them
(`CTSEMMemberLayout`).
"""
function _placed_block_dir!(dir::AbstractVector{Float64}, spec, Ls, units, U::Int, b::Int,
    w::AbstractVector{Float64}; add::Bool=false)
    block = units.blocks[U][b]
    L = Ls[block.level]
    nl = size(L, 2)
    _placed_scatter!(dir, spec, block.level,
        _placed_mv(L, length(w) == nl ? w : w[1:nl]); add=add)
    tib = _laplace_ti_block(units, U, block)
    if tib !== nothing
        lay = tib[2]
        length(w) == nl + _laplace_nti(lay) || throw(DimensionMismatch(
            "a subject block's vector holds its level's coordinates and its missing TI values"))
        @inbounds for t in 1:_laplace_nti(lay)
            dir[lay.ti_pos[t]] += lay.ti_sigma[t] * w[nl + t]
        end
    end
    return dir
end

"""A leaf's vector over its rule's coordinates, `at` their places in the block,
as one over the whole block, zero elsewhere: a rule over the coordinates a
unit's data reach (`_laplace_block_columns`) leaves the others at the prior,
and the level's root reads the whole block. Multiplied by the root as it
stood, the reached coordinates' vector read entries past its end, which on the
affect pilot's units put NaN in the refined objective's sweeps."""
function _placed_level(w::AbstractVector{Float64}, at::AbstractVector{Int}, n::Int)
    z = zeros(n)
    @inbounds for (t, c) in enumerate(at)
        z[c] = w[t]
    end
    return z
end

"""Scatter a level-space vector `w` (one entry per effect of level `l`) onto
the raw parameters, into `dir`; `add = true` adds it to what `dir` holds, as a
direction moving effects at two levels that share a raw parameter needs."""
function _placed_scatter!(dir::AbstractVector{Float64}, spec, l::Int, w::AbstractVector;
    add::Bool=false)
    add || fill!(dir, 0.0)
    rho = spec.levels[l].re_index
    @inbounds for p in eachindex(rho)
        dir[rho[p]] += w[p]
    end
    return dir
end

"""The largest gradient a leaf's centre may keep (`_quadrature_leaf_rule!`'s
`gradmax`) for the placement to be differentiated there, unless its solve
ended at the maximum to what the arithmetic resolves (`stationary`)."""
const _PLACED_STATIONARY = 1e-6

"""
A placed rule's points summed in one pass with a running maximum: `peak` the
largest log term so far, `acc` the sum of `exp(t - peak)`, `acc2` of its
squares, `racc` of the weights times each point's `r`, `repacc` by shift,
`leafse` a nested unit's leaves' errors weighted; with the gradient, the
weighted sums of the points' scores (`gacc`; at a leaf the members' scores in
their own parameters too, `vacc`) and of what each point asks of the centre
and the scale (`aacc`, `Bacc`); under a partition between a unit's maxima
(`_PlacedPartition`), by maximum, what the points' shares ask of its rule's
centre, scale and `log|S|` and of its `log alpha` (`xa`, `xB`, `xg`, `xal`);
at an outer block of a nested unit, what each outer rule beneath it asks of
its placement (`dacc`, laid out by `_placed_nested_place`'s `layout`).
Ranges of a rule's points are summed apart and merged in order (`_placed_sum_merge`), so a unit's rule is not left to one
thread while the pool waits: with one flagged unit, a climb on the round-9
fit ran thirteen hours, all of it on the main thread (dev3, 2026-11-01).
"""
mutable struct _PlacedSum
    peak::Float64
    acc::Float64
    acc2::Float64
    racc::Float64
    leafse::Float64
    repacc::Vector{Float64}
    gacc::Vector{Float64}
    vacc::Vector{Float64}
    aacc::Vector{Float64}
    Bacc::Matrix{Float64}
    xa::Matrix{Float64}
    xB::Array{Float64,3}
    xg::Vector{Float64}
    xal::Vector{Float64}
    dacc::Vector{Float64}
end

_PlacedSum(k::Int, npar::Int, nrep::Int, want_gradient::Bool, raw::Bool, K::Int=0,
    nd::Int=0) =
    _PlacedSum(-Inf, 0.0, 0.0, 0.0, 0.0, zeros(nrep),
        want_gradient ? zeros(npar) : Float64[],
        want_gradient && raw ? zeros(npar) : Float64[], zeros(k), zeros(k, k),
        zeros(k, want_gradient ? K : 0), zeros(k, k, want_gradient ? K : 0),
        zeros(want_gradient ? K : 0), zeros(want_gradient ? K : 0),
        zeros(want_gradient ? nd : 0))

"""Makes `t` the sum's peak where it is above it, rescaling what `s` holds,
and returns the point's weight `exp(t - peak)`."""
function _placed_sum_weight!(s::_PlacedSum, t::Float64)
    if t > s.peak
        if isfinite(s.peak)
            f = exp(s.peak - t)
            s.acc *= f
            s.acc2 *= f * f
            s.racc *= f
            s.leafse *= f
            s.repacc .*= f
            s.gacc .*= f
            s.vacc .*= f
            s.aacc .*= f
            s.Bacc .*= f
            s.xa .*= f
            s.xB .*= f
            s.xg .*= f
            s.xal .*= f
            s.dacc .*= f
        end
        s.peak = t
    end
    return exp(t - s.peak)
end

"""The parts of a rule's points (`_PlacedSum`), summed apart, as one sum, each
rescaled to the largest peak, in order: so the result depends on the ranges,
which depend only on the pool's width, and not on which slot summed which."""
function _placed_sum_merge(parts::Vector{_PlacedSum})
    length(parts) == 1 && return parts[1]
    first_ = parts[1]
    out = _PlacedSum(-Inf, 0.0, 0.0, 0.0, 0.0, zero(first_.repacc), zero(first_.gacc),
        zero(first_.vacc), zero(first_.aacc), zero(first_.Bacc), zero(first_.xa),
        zero(first_.xB), zero(first_.xg), zero(first_.xal), zero(first_.dacc))
    out.peak = maximum(q.peak for q in parts)
    isfinite(out.peak) || return out
    for q in parts
        isfinite(q.peak) || continue
        f = exp(q.peak - out.peak)
        out.acc += f * q.acc
        out.acc2 += f * f * q.acc2
        out.racc += f * q.racc
        out.leafse += f * q.leafse
        out.repacc .+= f .* q.repacc
        out.gacc .+= f .* q.gacc
        out.vacc .+= f .* q.vacc
        out.aacc .+= f .* q.aacc
        out.Bacc .+= f .* q.Bacc
        out.xa .+= f .* q.xa
        out.xB .+= f .* q.xB
        out.xg .+= f .* q.xg
        out.xal .+= f .* q.xal
        out.dacc .+= f .* q.dacc
    end
    return out
end

"""The ranges a placed rule's `n` points are summed in, `evaluations` member
evaluations in all: as the continuation splits its rules' (`_continuation_ranges`),
one range for a small rule or a pool of one, else up to a slot each. Where
every slot is busy with other units the ranges run in order on the unit's
own, and a slot another unit hands back takes the next range
(`_laplace_pull!`), so the last units to finish share the pool."""
_placed_ranges(n::Integer, evaluations::Integer) =
    _continuation_ranges(n, evaluations, _laplace_pool_width())

"""How many points a placed rule on `ps` evaluates (`_point_set_place`)."""
_placed_npoints(ps::CTSEMPointSet) = size(ps.points, 2) + size(ps.prior, 2)

"""
    _placed_order(P)

Positions in `P.placed`, dearest unit first, for the region that evaluates
them (`_placed_evaluate`): a unit's member evaluations at one placement, its
roots' (`_placed_block_cost`), times the maxima it placed a rule at last time
(`live`). Started first, the cheap units fill the
pool around a dear unit, and the region does not end waiting on the part of
one that no other slot can take (its Newton, its sweeps, the range it is in):
1.73 s an evaluation against 1.86 at 16 threads on the map-spread analogue
with ten dear units (dev2, 2026-11-26). Each unit's result is kept by its
position, so the order moves no value.
"""
function _placed_order(P::CTSEMLaplacePlaced)
    units = P.cont.laplace.units
    cost = zeros(length(P.placed))
    for (i, U) in enumerate(P.placed)
        blocks = units.blocks[U]
        sets = P.sets[U]
        isempty(sets) && continue
        tree = _quadrature_children(blocks)
        c = sum(_placed_block_cost(blocks, tree.children, sets, r) for r in tree.roots;
            init=0)
        cost[i] = c * max(1, P.live[U])
    end
    return sortperm(cost; rev=true)
end

"""
    _PlacedPartition

How a unit's integrand is shared between the rules placed at its maxima
(`_placed_mode_sum!`): rule `own`'s points weigh

    beta_own(x) = alpha_own g_own(x) / sum_l alpha_l g_l(x),

`g_l` the normal density of rule `l`'s centre and scale over one root block's
coordinates (a unit's shares are taken root by root, `_placed_at_maxima!`) and
`alpha_l` its maximum's fade times its Laplace mass. So each rule integrates the part of the
integrand that its maximum's Laplace approximation claims, and the parts sum
to the integrand at every point. `logalpha` holds `log alpha_l + log|U_l|`,
`U_l = S_l^-1` (`_quadrature_scale`), `centre` the rules' centres.
"""
struct _PlacedPartition
    own::Int
    logalpha::Vector{Float64}
    centre::Vector{Vector{Float64}}
    U::Vector{Matrix{Float64}}
end

"""Scratch for `_placed_share!`, over `k` coordinates: each maximum's
`y_l = U_l (x - c_l)`, `e_l = U_l' y_l` and share `beta_l`."""
_placed_share_scratch(part::_PlacedPartition, k::Int) = (y=[zeros(k) for _ in part.U],
    e=[zeros(k) for _ in part.U], beta=zeros(length(part.U)), d=zeros(k))

"""
    _placed_share!(sc, part, z)

`log beta_own(z)` (`_PlacedPartition`), each maximum's `y_l`, `e_l` and share
`beta_l(z)` left in `sc`.
"""
function _placed_share!(sc, part::_PlacedPartition, z::AbstractVector{Float64})
    K = length(part.U)
    lg = sc.beta
    @inbounds for l in 1:K
        sc.d .= z .- part.centre[l]
        _ctsem_mulvec!(sc.y[l], part.U[l], sc.d)
        _ctsem_mulTvec!(sc.e[l], part.U[l], sc.y[l])
        lg[l] = part.logalpha[l] - dot(sc.y[l], sc.y[l]) / 2
    end
    m = maximum(lg)
    tot = 0.0
    @inbounds for l in 1:K
        tot += exp(lg[l] - m)
    end
    lse = m + log(tot)
    own = lg[part.own] - lse
    @inbounds for l in 1:K
        lg[l] = exp(lg[l] - lse)
    end
    return own
end

"""
    _placed_share_gradient!(s, ey, sc, part, w, moves)

What a point of weight `w` asks of the rules through its share, from
`_placed_share!`'s `sc`: at the point held, of each maximum's centre
(`kappa_l e_l`), scale (`kappa_l y_l e_l'`, as `B` is read), `log|S|`
(`-kappa_l`) and `log alpha` (`kappa_l`), `kappa_l = w (1[l = own] - beta_l)`,
into `s`; and where the point moves with its own rule (`moves`), of its
position, `grad log beta_own = -e_own + sum_l beta_l e_l`, added to `ey`.
"""
function _placed_share_gradient!(s::_PlacedSum, ey::Vector{Float64}, sc,
    part::_PlacedPartition, w::Float64, moves::Bool)
    K = length(part.U)
    k = length(ey)
    if moves
        @inbounds for i in 1:k
            g = -sc.e[part.own][i]
            for l in 1:K
                g += sc.beta[l] * sc.e[l][i]
            end
            ey[i] += g
        end
    end
    @inbounds for l in 1:K
        kappa = w * ((l == part.own ? 1.0 : 0.0) - sc.beta[l])
        kappa == 0 && continue
        y = sc.y[l]
        e = sc.e[l]
        for i in 1:k
            s.xa[i, l] += kappa * e[i]
            for r in 1:k
                s.xB[r, i, l] += kappa * y[r] * e[i]
            end
        end
        s.xg[l] -= kappa
        s.xal[l] += kappa
    end
    return nothing
end

"""
    _placed_leaf_points!(s, laplace, U, members, columns, theta, Ls, dL,
        positions, u, pl, scU, want_gradient, range; part)

The leaf's placed points `range` (`_placed_leaf!`) summed into `s`: at each,
its members' log likelihood with the block's effects `columns` of `u` at the
point, and their scores where asked; under a partition (`part`), its share
too (`_placed_share!`). A point whose members cannot be scored carries no
weight. Runs on whichever slot takes the range, with that slot's
workspace; `u` is its own.
"""
function _placed_leaf_points!(s::_PlacedSum, laplace::CTSEMLaplaceObjective, U::Int,
    members, columns::AbstractVector{Int}, theta::Vector{Float64}, Ls, dL, positions,
    u::Vector{Float64}, pl, scU::AbstractMatrix{Float64}, want_gradient::Bool,
    range::UnitRange{Int}; part::Union{Nothing,_PlacedPartition}=nothing)
    spec = laplace.spec
    units = laplace.units
    npar = length(theta)
    k = length(columns)
    d = length(u)
    nrep = length(s.repacc)
    aws = _laplace_workspace!(laplace, Float64, npar)
    scratch = _continuation_scratch(laplace, npar)
    Z = pl.Z
    Yp = pl.Y
    lw = pl.logw
    gh = zeros(npar)
    gv = zeros(npar)
    gu = zeros(d)
    z = zeros(k)
    ey = zeros(k)
    gy = zeros(k)
    shs = part === nothing ? nothing : _placed_share_scratch(part, k)
    for j in range
        @inbounds for t in 1:k
            z[t] = Z[t, j]
            u[columns[t]] = z[t]
        end
        if want_gradient
            fill!(gh, 0.0)
            fill!(gv, 0.0)
            fill!(gu, 0.0)
        end
        h = 0.0
        ok = true
        for m in members
            ll = _continuation_member!(gh, laplace, U, m, theta, Ls, dL, positions, u,
                aws, scratch, want_gradient)
            if !isfinite(ll)
                ok = false
                break
            end
            h += ll
            if want_gradient
                gv .+= scratch.grad
                _laplace_loading_chain!(gu, scratch.grad, spec, Ls, units.offsets[U][m])
            end
        end
        ok || continue
        lb = part === nothing ? 0.0 : _placed_share!(shs, part, z)
        w = _placed_sum_weight!(s, lw[j] - dot(z, z) / 2 + h + lb)
        s.acc += w
        s.acc2 += w * w
        s.racc += w * pl.r[j]
        nrep > 1 && (s.repacc[pl.rep[j]] += w)
        if want_gradient
            s.gacc .+= w .* gh
            s.vacc .+= w .* gv
            # What the point's term asks of the centre and the scale: a placed
            # point moves with them, `grad f + (1 - r) z`; a prior point is
            # held, and only its weight moves, `r U' grad log rho(y)`.
            if pl.prior[j]
                @inbounds for t in 1:k
                    yv = Yp[t, j]
                    gy[t] = -1.25 * yv / (1 + yv * yv / 4)
                end
                _ctsem_mulTvec!(ey, scU, gy)
                ey .*= pl.r[j]
            else
                @inbounds for i in 1:k
                    ey[i] = gu[columns[i]] - pl.r[j] * z[i]
                end
            end
            part === nothing || _placed_share_gradient!(s, ey, shs, part, w, !pl.prior[j])
            @inbounds for i in 1:k
                s.aacc[i] += w * ey[i]
                for r in 1:k
                    s.Bacc[r, i] += w * Yp[r, j] * ey[i]
                end
            end
        end
    end
    return true
end

"""
    _placed_leaf!(row, wv, P, U, b, u, start, theta, Ls, dL, positions, want_gradient)

Leaf block `b` of unit `U`'s placed term, its ancestors held where `u` has
them: the conditional mode by Newton from `start` (`_quadrature_leaf_rule!`),
its precision, the block's point set (`sets[b]`, the unit's own by default)
placed there; see the
module docstring. With
`want_gradient`, its gradient in `theta` at those ancestors into `row`, and
into `wv` the raw-space vector whose loadings give its derivative in an
ancestor's effects (`L_a' wv[rho_a]`): the node-weighted mean of the members'
raw gradients, plus the gradient's derivative along the mode's direction `L v`,
less the jets' `grad <Mbar, L'HL>` -- the same three terms as the `theta`
gradient, without the chain through `L(theta)`, since an ancestor's effects
reach the members only through their raw values. `u`'s leaf columns are left at
the conditional mode. Returns `(ok, value, se, ess)`, `se` the rule's error there
(`_point_set_error`).
"""
function _placed_leaf!(row::Vector{Float64}, wv::Vector{Float64}, P::CTSEMLaplacePlaced,
    U::Int, b::Int, u::Vector{Float64}, start::Vector{Float64},
    theta::Vector{Float64}, Ls, dL, positions, want_gradient::Bool;
    sets::Vector{CTSEMPointSet}=P.sets[U])
    failure = (ok=false, value=NaN, se=NaN, ess=NaN)
    r = _placed_leaf_sum(P, U, b, u, start, theta, Ls, dL, positions, want_gradient;
        sets=sets)
    r === nothing && return failure
    want_gradient || return (ok=true, value=r.value, se=r.se, ess=r.ess)
    _placed_leaf_gradient!(row, wv, P.cont.laplace, U, b, u, theta, Ls, dL, positions,
        r.M, r.sc, r.fisher, r.vfisher, r.a, r.B, r.gamma) || return failure
    return (ok=true, value=r.value, se=r.se, ess=r.ess)
end

"""
    _placed_leaf_sum(P, U, b, u, start, theta, Ls, dL, positions, want_gradient;
        sets, part, rule)

What `_placed_leaf!` assembles its term and gradient from: the leaf's rule
placed at its conditional mode (or `rule`, `_placed_place`'s), its points
summed, and with `want_gradient` the Fisher terms (`fisher`, `vfisher`) and
what the term asks of the centre (`a`), the scale (`B`) and `log|S|`
(`gamma`), and under a partition between a unit's maxima (`part`) what the
points' shares ask of each maximum's rule (`xa`, `xB`, `xg`, `xal`), each
normalised over the points' weights. `u`'s leaf columns are left at the
centre. `nothing` where the rule cannot be placed or summed.
"""
function _placed_leaf_sum(P::CTSEMLaplacePlaced, U::Int, b::Int, u::Vector{Float64},
    start::Vector{Float64}, theta::Vector{Float64}, Ls, dL, positions,
    want_gradient::Bool; sets::Vector{CTSEMPointSet}=P.sets[U],
    part::Union{Nothing,_PlacedPartition}=nothing, rule=nothing)
    laplace = P.cont.laplace
    block = laplace.units.blocks[U][b]
    columns = _laplace_block_columns(laplace, U, b)
    k = length(columns)
    members = block.members
    nm = length(members)
    npar = length(theta)
    lr = rule === nothing ? _quadrature_leaf_rule!(laplace, U, theta, Ls, b, u,
        _laplace_workspace!(laplace, Float64, npar); start=start) : rule
    # The implicit function theorem is the centre's derivative only at a
    # stationary point; a solve stopped short of one has none to give. A
    # stationary point to the arithmetic is one: where a person's log densities
    # near 1e9 cancel, the gradient at the maximum carries 1e-3 of roundoff,
    # and read off the gradient the rule was refused at 13 of 24 evaluations
    # beside a simulated SWB timescales fit's estimate.
    (lr.ok && (lr.gradmax <= _PLACED_STATIONARY || lr.stationary)) || return nothing
    c = lr.centre
    sc = lr.sc
    ps = sets[b]
    pl = _point_set_place(ps, c, sc.S, sc.U, sc.logdetscale)
    K = part === nothing ? 0 : length(part.U)
    # The points in ranges, each on a slot the pool has free
    # (`_placed_leaf_points!`), merged in order.
    ranges = _placed_ranges(size(pl.Z, 2), size(pl.Z, 2) * nm)
    parts = [_PlacedSum(k, npar, ps.nrep, want_gradient, true, K) for _ in ranges]
    if length(ranges) == 1
        _placed_leaf_points!(parts[1], laplace, U, members, columns, theta, Ls, dL,
            positions, u, pl, sc.U, want_gradient, ranges[1]; part=part)
    else
        _laplace_parallel(laplace, eachindex(ranges)) do q
            _placed_leaf_points!(parts[q], laplace, U, members, columns, theta, Ls, dL,
                positions, copy(u), pl, sc.U, want_gradient, ranges[q]; part=part)
        end
    end
    sum_ = _placed_sum_merge(parts)
    peak = sum_.peak
    acc = sum_.acc
    isfinite(peak) || return nothing
    # A lattice rule is read as a ratio against its Gaussian
    # (`_point_set_gaussian`); a product rule integrates that exactly.
    ratio = ps.family === :lattice
    gs = ratio ? _point_set_gaussian(pl, sc.U, ps.nrep) : nothing
    value = ratio ? peak + log(acc) - gs.peak - log(gs.sum) + sc.logdetscale :
        peak + log(acc) - k * log(2 * pi) / 2
    se = ratio ? _point_set_error(sum_.repacc ./ gs.repsums, ps.nrep) :
        _point_set_error(sum_.repacc, ps.nrep)
    ess = acc^2 / sum_.acc2
    @inbounds for (t, col) in enumerate(columns)
        u[col] = c[t]
    end
    a = sum_.aacc ./ acc
    B = sum_.Bacc ./ acc
    gamma = sum_.racc / acc
    if want_gradient && ratio
        # Less the Gaussian's sum's own moves, and Laplace's log|S| beside it.
        aD, BD, gD = _placed_gaussian_moments(gs, pl, k)
        a .-= aD
        B .-= BD
        gamma += 1 - gD
    end
    return (value=value, se=se, ess=ess, M=Matrix{Float64}(lr.precision), sc=sc,
        fisher=sum_.gacc ./ acc, vfisher=sum_.vacc ./ acc, a=a, B=B, gamma=gamma,
        xa=sum_.xa ./ acc, xB=sum_.xB ./ acc, xg=sum_.xg ./ acc, xal=sum_.xal ./ acc)
end

"""
    _placed_leaf_gradient!(row, wv, laplace, U, b, u, theta, Ls, dL, positions, M, sc,
        fisher, vfisher, a, B, gamma)

The gradient of a leaf block's placed term in `theta` through its centre and
scale, the block's ancestors held where `u` has them and its own columns at the
centre: `M` the unclipped precision there, `sc` its clipped scale
(`_quadrature_scale`). What the term asks of the centre is `a`, of the scale
`B` (by the points `y`, `sum w y e'`) and of `log|S|` `gamma`; `fisher` is the
integrand's own gradient in `theta` at fixed effects, and `vfisher` its
raw-space counterpart. Into `row` the gradient in `theta`, into `wv` the
raw-space vector whose loadings give its derivative in an ancestor's effects
(`_placed_leaf!`). A rule placed at every evaluation (`_placed_leaf!`) and the
learnt map's units placed at theta (sample_map.jl, `fisher` zero, the joint
density's gradient carrying it) both take it from here. Returns whether every
piece was finite.
"""
function _placed_leaf_gradient!(row::Vector{Float64}, wv::Vector{Float64},
    laplace::CTSEMLaplaceObjective, U::Int, b::Int, u::Vector{Float64},
    theta::Vector{Float64}, Ls, dL, positions, M::Matrix{Float64}, sc,
    fisher::AbstractVector{Float64}, vfisher::AbstractVector{Float64},
    a::AbstractVector{Float64}, B::AbstractMatrix{Float64}, gamma::Real)
    spec = laplace.spec
    units = laplace.units
    block = units.blocks[U][b]
    columns = _laplace_block_columns(laplace, U, b)
    k = length(columns)
    l = block.level
    members = block.members
    nm = length(members)
    npar = length(theta)
    d = units.dims[U]
    Mbar = _placed_mbar(sc, B, k; logdet=gamma)
    all(isfinite, Mbar) || return false
    L = Ls[l]
    at = columns .- block.offset
    offsets = units.offsets[U][first(members)]
    dir = zeros(npar)
    # The integrand's own derivatives: with deviations the filter integrates,
    # their exact integral's, as at the nodes (`_continuation_member!`).
    mode = _hybrid_on(laplace.objective.params.hybrid) ? _HYBRID_FULL : _HYBRID_PROFILE

    # <Mbar, L'HL> by its eigendirections, a jet pass a sign.
    E = _ctsem_symeig(Mbar)
    g = zeros(npar)
    dSnet = zeros(npar)
    have_g = false
    for sgn in (1.0, -1.0)
        picked = [r for r in 1:k if sgn * E.values[r] > 0]
        isempty(picked) && continue
        for first_ in 1:_CTSEM_JET_WIDTH:length(picked)
            chunk = picked[first_:min(first_ + _CTSEM_JET_WIDTH - 1, length(picked))]
            D = zeros(npar, length(chunk))
            for (col, r) in enumerate(chunk)
                _placed_block_dir!(dir, spec, Ls, units, U, b, _placed_level(
                    sqrt(abs(E.values[r])) .* E.vectors[:, r], at, block.size))
                D[:, col] .= dir
            end
            pass = _laplace_unit_jet_gradient(laplace, U, theta, Ls, u, members, D,
                length(chunk); mode=mode)
            pass.ok || return false
            (all(isfinite, pass.dS) && all(isfinite, pass.d0)) || return false
            @inbounds for m in 1:nm, t in 1:npar
                dSnet[t] += sgn * pass.dS[t, m]
                have_g || (g[t] += pass.d0[t, m])
            end
            have_g = true
        end
    end

    # b = <Mbar, dM/du> and the mode's direction v = M^-1 (a + b).
    bfull = zeros(d)
    _laplace_loading_chain!(bfull, dSnet, spec, Ls, offsets)
    rhs = Float64[a[i] - bfull[columns[i]] for i in 1:k]
    FM = _ctsem_cholesky(copy(M), k)
    v = if issuccess(FM)
        FM \ rhs
    else
        EM = _ctsem_symeig(M)
        all(x -> abs(x) > 1e-12, EM.values) || return false
        _placed_mv(EM.vectors, _placed_mv(Matrix(transpose(EM.vectors)), rhs) ./
            EM.values)
    end
    all(isfinite, v) || return false

    # H along L v and along L Mbar's columns, from seeded sweeps at the mode.
    ndir = 1 + k
    Dm = zeros(npar, ndir)
    _placed_block_dir!(dir, spec, Ls, units, U, b, _placed_level(v, at, block.size))
    Dm[:, 1] .= dir
    for q in 1:k
        _placed_block_dir!(dir, spec, Ls, units, U, b, _placed_level(Mbar[:, q], at,
            block.size))
        Dm[:, 1 + q] .= dir
    end
    HD = _placed_sweep!(g, have_g, laplace, U, theta, Ls, u, members, Dm, mode)
    HD === nothing && return false

    # The assembly: Fisher, the centre moving, the scale moving.
    vfull = zeros(d)
    @inbounds for (t, col) in enumerate(columns)
        vfull[col] = v[t]
    end
    @inbounds for t in 1:npar
        row[t] = fisher[t] + HD[t, 1] - dSnet[t]
        wv[t] = vfisher[t] + HD[t, 1] - dSnet[t]
    end
    Hd = HD[:, 1]
    _laplace_chol_chain!(row, Hd, spec, dL, positions, u, offsets)
    _laplace_chol_chain!(row, g, spec, dL, positions, vfull, offsets)
    _laplace_chol_chain!(row, .-dSnet, spec, dL, positions, u, offsets)
    eq = zeros(d)
    for q in 1:k
        fill!(eq, 0.0)
        eq[columns[q]] = 1.0
        _laplace_chol_chain!(row, -2 .* HD[:, 1 + q], spec, dL, positions, eq, offsets)
    end
    return all(isfinite, row) && all(isfinite, wv)
end

"""
    _placed_gaussian_moments(gs, pl, k)

What the Gaussian's sum (`_point_set_gaussian`) asks of the centre, the scale
and `log|S|`, normalised over its own weights: `sum pi_j e_j`, `sum pi_j y_j
e_j'` and `sum pi_j r_j`, as the integrand's sum's `a`, `B` and `gamma` are
taken in `_placed_leaf!`.
"""
function _placed_gaussian_moments(gs, pl, k::Int)
    N = length(gs.t)
    a = zeros(k)
    B = zeros(k, k)
    g = 0.0
    for j in 1:N
        w = exp(gs.t[j] - gs.peak) / gs.sum
        w == 0 && continue
        g += w * pl.r[j]
        @inbounds for i in 1:k
            ei = w * gs.e[i, j]
            a[i] += ei
            for r in 1:k
                B[r, i] += pl.Y[r, j] * ei
            end
        end
    end
    return a, B, g
end

"""
    _placed_sweep!(g, have_g, laplace, U, theta, Ls, u, members, D, mode)

The members' gradients' derivatives along `D`'s columns at `u`, summed over
the members (`npar x size(D, 2)`), by seeded sweeps as wide as the curvature's
lanes; the members' summed gradient into `g` where `have_g` is false.
`nothing` where a sweep fails.
"""
function _placed_sweep!(g::Vector{Float64}, have_g::Bool, laplace, U::Int,
    theta::Vector{Float64}, Ls, u::Vector{Float64}, members, D::Matrix{Float64},
    mode::Int)
    npar, ndir = size(D)
    nm = length(members)
    lanes = _laplace_seeded_lanes(laplace)
    HD = zeros(npar, ndir)
    for first_ in 1:lanes:ndir
        stop = min(first_ + lanes - 1, ndir)
        nd = stop - first_ + 1
        pass = _laplace_unit_seeded_gradient(laplace, U, theta, Ls, u, members,
            Matrix{Float64}(D[:, first_:stop]), nd; mode=mode)
        pass.ok || return nothing
        all(isfinite, pass.d1c) || return nothing
        @inbounds for w in 1:nd, m in 1:nm, t in 1:npar
            HD[t, first_ + w - 1] += pass.d1c[t, (w - 1) * nm + m]
        end
        if !have_g
            @inbounds for m in 1:nm, t in 1:npar
                g[t] += pass.d0[t, m]
            end
            have_g = true
        end
    end
    return HD
end

"""
    _placed_unit!(row, P, U, theta, Ls, dL, positions, want_gradient)

Unit `U`'s placed term at `theta`, and with `want_gradient` its gradient into
`row` (unweighted). Its maxima are followed from its anchors as the Laplace
route follows an anchored unit's (`_laplace_solve_unit_mode!`): the inner
solve's Newton from the anchor (`_laplace_newton_unit_mode`), and from each of
the others where its anchors hold more (`P.alt_anchors`,
`_laplace_follow_modes`). One maximum is its rule placed there
(`_placed_one!`); more are combined (`_placed_mode_sum!`), until all but one
have gone past a fold. So one solver decides where every unit is, whatever
its count of maxima, the one the search and the Laplace route use; the leaf's
own Newton (`_quadrature_leaf_rule!`) only takes the centre from there to the
integrand's mode where the filter's deviations make it differ, and to a
conditional mode at a nested unit's root nodes. Followed by the leaf's Newton
instead, a unit of one maximum was followed by another solver than one of two,
each repairing an indefinite curvature its own way, and the search's Newton
from the same anchor could reach another basin. Returns `(ok, value, se, ess,
modes, live)`: `se` the rule's error, `ess` its effective points, `modes` the
maxima to follow from here (the one of largest weight first) and `live` how
many carried weight.
"""
function _placed_unit!(row::Vector{Float64}, P::CTSEMLaplacePlaced, U::Int,
    theta::Vector{Float64}, Ls, dL, positions, want_gradient::Bool;
    sets::Vector{CTSEMPointSet}=P.sets[U])
    laplace = P.cont.laplace
    aws = _laplace_workspace!(laplace, Float64, length(theta))
    start = P.anchors[U]
    held = _laplace_newton_unit_mode(laplace, U, theta, Ls, aws, start)
    if _LAPLACE_MODE_SUM[] && !isempty(P.alt_anchors[U])
        kept = _laplace_follow_modes(laplace, U, theta, Ls, aws, held, start,
            P.alt_anchors[U]; from=isempty(P.anchor_values) ? nothing : P.anchor_values)
        length(kept) >= 2 && return _placed_mode_sum!(row, P, U, theta, Ls, dL,
            positions, want_gradient, sets, kept, aws)
        # One maximum left, or none: that one, or the anchor's, on its own.
        isempty(kept) || (start = collect(Float64, kept[1].u))
    elseif held.converged && isfinite(held.value)
        start = collect(Float64, held.u)
    end
    r = _placed_one!(row, P, U, start, theta, Ls, dL, positions, want_gradient, sets)
    return (ok=r.ok, value=r.value, se=r.se, ess=r.ess,
        modes=Vector{Float64}[r.anchor], live=1)
end

"""
    _placed_one!(row, P, U, start, theta, Ls, dL, positions, want_gradient, sets)

Unit `U`'s rule placed at the maximum `start`, the inner solve's
(`_placed_unit!`, `_placed_at_maxima!`). Returns `(ok, value, se, ess, anchor)`,
`anchor` the unit's effects at that maximum.
"""
function _placed_one!(row::Vector{Float64}, P::CTSEMLaplacePlaced, U::Int,
    start::Vector{Float64}, theta::Vector{Float64}, Ls, dL, positions,
    want_gradient::Bool, sets::Vector{CTSEMPointSet})
    aws = _laplace_workspace!(P.cont.laplace, Float64, length(theta))
    r = _placed_at_maxima!(row, P, U, theta, Ls, dL, positions, want_gradient, sets,
        Vector{Float64}[start], aws)
    r === nothing && return (ok=false, value=NaN, se=NaN, ess=NaN, anchor=start)
    return (ok=true, value=r.value, se=r.se, ess=r.ess, anchor=r.anchor)
end

"""
    _placed_mode_sum!(row, P, U, theta, Ls, dL, positions, want_gradient, sets,
        kept, aws)

Unit `U`'s term where it follows more than one maximum (`kept`, Newton results
from its anchors, `_laplace_follow_modes`): its rule placed at each maximum
the Laplace route's mode sum fades in (`_laplace_mode_sum`), each integrating
the share of the integrand its maximum's Laplace approximation claims
(`_PlacedPartition`), and the shares' integrals summed,

    Q = log sum_k I_k,   I_k = int f(x) beta_k(x) dx by rule k,

`beta_k = alpha_k g_k / sum_l alpha_l g_l`, `g_k` the normal density of rule
`k`'s centre and scale and `alpha_k` its fade times `exp` of its Laplace term;
for a unit of several root blocks, whose integrals are independent, root by
root (`_placed_at_maxima!`). The shares sum to one at every point, so the sum
estimates the unit's whole integral whatever the maxima placed, and a fit
gains nothing by growing one; summed Laplace masses did (gD1 s7), each
approximating more than its share. A maximum's fade reaches zero before its
fold, and its share with it, so the term is continuous wherever the mode sum
is.

To 2026-12-12 each rule estimated the whole integral, the others' basins in
its tails, and the rules were combined as the mode sum combines its terms. On
the dance model's unit 21 one point of a rule, 12.4 scales out and in the
other maximum's basin, came to carry nearly all of its weight, and the refined
fit climbed 3.9 nats on that point
(`review/PLACED-frozen-draws-climb-2026-12-09.md`). Under the partition such a
point carries the share its own maximum claims there.
"""
function _placed_mode_sum!(row::Vector{Float64}, P::CTSEMLaplacePlaced, U::Int,
    theta::Vector{Float64}, Ls, dL, positions, want_gradient::Bool,
    sets::Vector{CTSEMPointSet}, kept, aws)
    laplace = P.cont.laplace
    failure = (ok=false, value=NaN, se=NaN, ess=NaN,
        modes=Vector{Float64}[P.anchors[U]], live=0)
    laplace.modes[U] = collect(Float64, kept[1].u)
    laplace.alt_modes[U] = Vector{Float64}[collect(Float64, m.u) for m in kept[2:end]]
    primal = _laplace_unit_primal(laplace, U, theta, Ls, laplace.modes[U], aws)
    isfinite(primal.term) || return failure
    s = _laplace_mode_sum(laplace, U, theta, Ls, aws, primal)
    # The maxima to follow from here, as the sum recorded them: the one of
    # largest weight, then the rest within its span.
    modes = vcat(Vector{Float64}[copy(laplace.modes[U])],
        Vector{Float64}[copy(m) for m in laplace.alt_modes[U]])
    live = s.fades === nothing ? [1] : findall(>(0), s.fades.f)
    starts = Vector{Float64}[collect(Float64, s.modes[k]) for k in live]
    r = length(live) == 1 ?
        _placed_at_maxima!(row, P, U, theta, Ls, dL, positions, want_gradient, sets,
            starts, aws) :
        _placed_at_maxima!(row, P, U, theta, Ls, dL, positions, want_gradient, sets,
            starts, aws; s=s, live=live)
    r === nothing && return failure
    return (ok=true, value=r.value, se=r.se, ess=r.ess, modes=modes, live=length(live))
end

"""
    _placed_at_maxima!(row, P, U, theta, Ls, dL, positions, want_gradient, sets,
        starts, aws; s, live)

Unit `U`'s term from rules placed at the maxima `starts` (`_placed_place`), one
or, with the mode sum `s` and the positions in it of the maxima that carry
weight (`live`), several (`_placed_mode_sum!`), and its gradient into `row`.

Each root block of the unit, the outermost level's or, where that level has
no effects, each of the next level's with any, is integrated on its own, its
integral independent of the others': a leaf by its rule at its mode
(`_placed_leaf_sum`), an outer block by its rule at the unit's joint mode
over its children (`_placed_outer_sum`). Where there are several maxima, each
root's integrand is shared between the rules' parts at it, by its own
coordinates (`_PlacedPartition`): the maxima of a unit whose integral
factorises differ where its roots' do, and at a root where they coincide, the
rules coincide and the shares sum one rule's estimate. The term is the roots'
sums of their parts, and its error the roots' errors, each the parts' errors
weighted by their integrals, summed.

The gradient is `sum_k (I_k / I) d log I_k` at each root: each rule's own
terms; what each point's share asks of every rule's centre, scale and
`log|S|` (`_placed_share_gradient!`), assembled by that rule's placement
derivative, a leaf's (`_placed_leaf_gradient!`) or the outer rules' together
(`_placed_nested_gradient!`), which are linear in what is asked of them; and
what it asks of each `log alpha_k`, through the fade and the Laplace term
(`_laplace_mode_sum_gradient!`). `nothing` where a rule cannot be placed or
summed.
"""
function _placed_at_maxima!(row::Vector{Float64}, P::CTSEMLaplacePlaced, U::Int,
    theta::Vector{Float64}, Ls, dL, positions, want_gradient::Bool,
    sets::Vector{CTSEMPointSet}, starts::Vector{Vector{Float64}}, aws;
    s=nothing, live::Vector{Int}=[1])
    laplace = P.cont.laplace
    npar = length(theta)
    K = length(starts)
    # Every rule placed before any is summed, since each point weighs every
    # maximum's density.
    placed = Any[]
    for k in 1:K
        pk = _placed_place(P, U, starts[k], theta, Ls, aws)
        pk === nothing && return nothing
        push!(placed, pk)
    end
    roots = placed[1].roots
    nr = length(roots)
    leafroot = Bool[isempty(placed[1].children[r]) for r in roots]
    sums = Matrix{Any}(undef, K, nr)
    for ri in 1:nr
        r = roots[ri]
        if K > 1
            logalpha = Float64[log(s.fades.f[k]) + s.terms[k] - placed[i].sc[ri].logdetscale
                for (i, k) in enumerate(live)]
            centres = Vector{Float64}[placed[i].centre[ri] for i in 1:K]
            Us = Matrix{Float64}[Matrix{Float64}(placed[i].sc[ri].U) for i in 1:K]
        end
        for i in 1:K
            part = K > 1 ? _PlacedPartition(i, logalpha, centres, Us) : nothing
            q = leafroot[ri] ?
                _placed_leaf_sum(P, U, r, placed[i].u, placed[i].centre[ri], theta, Ls,
                    dL, positions, want_gradient; sets=sets, part=part,
                    rule=placed[i].rule[ri]) :
                _placed_outer_sum(P, U, r, placed[i].st.cj, placed[i].st, theta, Ls, dL,
                    positions, want_gradient; sets=sets, part=part)
            q === nothing && return nothing
            sums[i, ri] = q
        end
    end
    # Each root's parts, summed; the roots' terms, summed.
    p = zeros(K, nr)
    value = 0.0
    err = 0.0
    ess = Inf
    for ri in 1:nr
        lq = Float64[sums[i, ri].value for i in 1:K]
        top = maximum(lq)
        q = top + log(sum(exp(x - top) for x in lq))
        p[:, ri] .= exp.(lq .- q)
        value += q
        err += sum(p[i, ri] * (isfinite(sums[i, ri].se) ? sums[i, ri].se : 0.0)
            for i in 1:K)
        ess = min(ess, sums[argmax(view(p, :, ri)), ri].ess)
    end
    if want_gradient
        fill!(row, 0.0)
        part_row = zeros(npar)
        calpha = s === nothing ? Float64[] : zeros(length(s.fades.f))
        for l in 1:K
            st = placed[l].st
            fisher = zeros(npar)
            pieces = st === nothing ? Float64[] : zeros(st.dlen)
            for ri in 1:nr
                r = roots[ri]
                q = sums[l, ri]
                w = p[l, ri]
                k = length(placed[l].centre[ri])
                # A leaf's own pieces are its sum's; an outer block's are
                # within its `pieces`, and the shares' are added to them there.
                a = leafroot[ri] ? w .* q.a : zeros(k)
                B = leafroot[ri] ? w .* q.B : zeros(k, k)
                g = leafroot[ri] ? w * q.gamma : 0.0
                if K > 1
                    for i in 1:K
                        a .+= p[i, ri] .* view(sums[i, ri].xa, :, l)
                        B .+= p[i, ri] .* view(sums[i, ri].xB, :, :, l)
                        g += p[i, ri] * sums[i, ri].xg[l]
                        calpha[live[l]] += p[i, ri] * sums[i, ri].xal[l]
                    end
                end
                if leafroot[ri]
                    _placed_leaf_gradient!(part_row, zeros(npar), laplace, U, r,
                        placed[l].u, theta, Ls, dL, positions, q.M, q.sc,
                        w .* q.fisher, w .* q.vfisher, a, B, g) || return nothing
                    row .+= part_row
                else
                    fisher .+= w .* q.fisher
                    pieces .+= w .* q.pieces
                    _placed_pieces_add!(pieces, st, r, a, B, g)
                end
            end
            if st !== nothing
                _placed_nested_gradient!(part_row, P, U, theta, Ls, dL, positions, st,
                    fisher, pieces) || return nothing
                row .+= part_row
            end
        end
        if s !== nothing
            # Each maximum's log alpha, through its fade and its Laplace term.
            seeds = _laplace_mode_seeds(s.fades, calpha)
            weighs = merge(s, (route=calpha, gbar=seeds.gbar, Mbar=seeds.Mbar,
                pts=seeds.pts))
            _laplace_mode_sum_gradient!(part_row, laplace, U, theta, Ls, dL,
                _laplace_level_chol_solves(laplace.spec, Ls, dL), weighs) || return nothing
            row .+= part_row
        end
        all(isfinite, row) || return nothing
    end
    return (value=value, se=err, ess=ess, anchor=placed[1].u)
end

"""
    _placed_place(P, U, start, theta, Ls, aws)

Unit `U`'s rules placed at the maximum `start` before their points are summed
(`_placed_at_maxima!`): where a root block has blocks beneath it, the unit's joint
mode by Newton from `start` and every outer block's scale there (`st`,
`_placed_nested_place`); each root that is a leaf at its mode and clipped
scale (`rule`, `_quadrature_leaf_rule!`). `roots` and `children` are the
unit's block tree (`_quadrature_children`), `centre` and `sc` each root's
rule's, over the coordinates the mode sum shares between maxima
(`_PlacedPartition`), and `u` the unit's effects with every root at its
centre. `nothing` where a rule cannot be placed.
"""
function _placed_place(P::CTSEMLaplacePlaced, U::Int, start::Vector{Float64},
    theta::Vector{Float64}, Ls, aws)
    laplace = P.cont.laplace
    blocks = laplace.units.blocks[U]
    tree = _quadrature_children(blocks)
    roots = tree.roots
    st = nothing
    u = copy(start)
    if any(r -> !isempty(tree.children[r]), roots)
        st = _placed_nested_place(P, U, theta, Ls, start)
        st === nothing && return nothing
        u = copy(st.cj)
    end
    centre = Vector{Vector{Float64}}(undef, length(roots))
    sc = Vector{Any}(undef, length(roots))
    rule = Vector{Any}(nothing, length(roots))
    for (i, r) in enumerate(roots)
        if isempty(tree.children[r])
            lr = _quadrature_leaf_rule!(laplace, U, theta, Ls, r, u, aws;
                start=Float64[u[c] for c in _laplace_block_columns(laplace, U, r)])
            (lr.ok && (lr.gradmax <= _PLACED_STATIONARY || lr.stationary)) ||
                return nothing
            centre[i] = lr.centre
            sc[i] = lr.sc
            rule[i] = lr
        else
            centre[i] = st.cj[(blocks[r].offset + 1):(blocks[r].offset + blocks[r].size)]
            sc[i] = st.scales[r]
        end
    end
    return (roots=roots, children=tree.children, centre=centre, sc=sc, rule=rule, u=u,
        st=st)
end

"""
    _placed_outer_points!(s, P, U, b, u, st, theta, Ls, dL, positions, pl, scU,
        want_gradient, sets, range; part)

Outer block `b`'s nodes `range` (`_placed_outer_sum`) summed into `s`, its
ancestors held where `u` has them: at each node, each child integrated with
`b` there, a leaf by its rule at its conditional mode (`_placed_leaf!`) and an
outer block by its rule over its own children (`_placed_outer_sum`); their
terms the node's log likelihood, under a partition (`part`) its share too
(`_placed_share!`), and with the gradient the children's gradients in
`theta`, their raw-space vectors (into `vacc`, for `b`'s ancestors), their
gradient in `b`'s effects (into what the node asks of the centre and the
scale) and what the outer rules beneath ask of their placements (`dacc`).
`false` where a child could not be scored, which fails the rule, as in
`_continuation_node_sum`, rather than dropping its node.
"""
function _placed_outer_points!(s::_PlacedSum, P::CTSEMLaplacePlaced, U::Int, b::Int,
    u0::Vector{Float64}, st, theta::Vector{Float64}, Ls, dL, positions, pl,
    scU::AbstractMatrix{Float64}, want_gradient::Bool, sets::Vector{CTSEMPointSet},
    range::UnitRange{Int}; part::Union{Nothing,_PlacedPartition}=nothing)
    laplace = P.cont.laplace
    spec = laplace.spec
    units = laplace.units
    blocks = units.blocks[U]
    cj = st.cj
    kids = st.children[b]
    cols = (blocks[b].offset + 1):(blocks[b].offset + blocks[b].size)
    npar = length(theta)
    k = length(cols)
    d = length(cj)
    nrep = length(s.repacc)
    Z = pl.Z
    Yp = pl.Y
    lw = pl.logw
    rowc = zeros(npar)
    wvc = zeros(npar)
    G = zeros(k)
    gd = zeros(d)
    z = zeros(k)
    ey = zeros(k)
    gy = zeros(k)
    rowsum = zeros(npar)
    vsum = zeros(npar)
    dsum = zeros(length(s.dacc))
    shs = part === nothing ? nothing : _placed_share_scratch(part, k)
    for j in range
        u = copy(u0)
        @inbounds for t in 1:k
            z[t] = Z[t, j]
            u[cols[t]] = z[t]
        end
        if want_gradient
            fill!(rowsum, 0.0)
            fill!(vsum, 0.0)
            fill!(G, 0.0)
            fill!(dsum, 0.0)
        end
        h = 0.0
        hse = 0.0
        for c in kids
            if isempty(st.children[c])
                ccols = (blocks[c].offset + 1):(blocks[c].offset + blocks[c].size)
                leaf = _placed_leaf!(rowc, wvc, P, U, c, u, Float64[cj[q] for q in ccols],
                    theta, Ls, dL, positions, want_gradient; sets=sets)
                leaf.ok || return false
                h += leaf.value
                hse += leaf.se^2
                want_gradient && (rowsum .+= rowc)
            else
                inner = _placed_outer_sum(P, U, c, u, st, theta, Ls, dL, positions,
                    want_gradient; sets=sets)
                inner === nothing && return false
                h += inner.value
                hse += inner.se^2
                if want_gradient
                    rowsum .+= inner.fisher
                    wvc .= inner.vfisher
                    dsum .+= inner.pieces
                end
            end
            if want_gradient
                vsum .+= wvc
                fill!(gd, 0.0)
                _laplace_loading_chain!(gd, wvc, spec, Ls,
                    units.offsets[U][first(blocks[c].members)])
                @inbounds for t in 1:k
                    G[t] += gd[cols[t]]
                end
            end
        end
        lb = part === nothing ? 0.0 : _placed_share!(shs, part, z)
        w = _placed_sum_weight!(s, lw[j] - dot(z, z) / 2 + h + lb)
        s.acc += w
        s.acc2 += w * w
        s.racc += w * pl.r[j]
        s.leafse += w * sqrt(hse)
        nrep > 1 && (s.repacc[pl.rep[j]] += w)
        if want_gradient
            s.gacc .+= w .* rowsum
            isempty(s.vacc) || (s.vacc .+= w .* vsum)
            s.dacc .+= w .* dsum
            # As at a leaf (`_placed_leaf_points!`), with the children's
            # gradient in the block's effects for the members'.
            if pl.prior[j]
                @inbounds for t in 1:k
                    yv = Yp[t, j]
                    gy[t] = -1.25 * yv / (1 + yv * yv / 4)
                end
                _ctsem_mulTvec!(ey, scU, gy)
                ey .*= pl.r[j]
            else
                @inbounds for i in 1:k
                    ey[i] = G[i] - pl.r[j] * z[i]
                end
            end
            part === nothing || _placed_share_gradient!(s, ey, shs, part, w, !pl.prior[j])
            @inbounds for i in 1:k
                s.aacc[i] += w * ey[i]
                for r in 1:k
                    s.Bacc[r, i] += w * Yp[r, j] * ey[i]
                end
            end
        end
    end
    return true
end

"""Member evaluations one value of block `b`'s rule costs: its points times its
members at a leaf, times its children's costs at an outer block."""
function _placed_block_cost(blocks, children, sets::Vector{CTSEMPointSet}, b::Int)
    n = _placed_npoints(sets[b])
    isempty(children[b]) && return n * length(blocks[b].members)
    return n * sum(_placed_block_cost(blocks, children, sets, c) for c in children[b];
        init=0)
end


"""
    _placed_nested_place(P, U, theta, Ls, start)

A unit's outer rules placed (`_placed_place`): the joint mode by Newton from
`start`, the unit's curvature there and its block factor, and each outer
block's eliminated precision's clipped scale (`scales`); `layout`, where each
outer block's pieces start in a vector over them (`a`, `B`, `gamma` in turn,
`dlen` long in all). `nothing` where any fails.
"""
function _placed_nested_place(P::CTSEMLaplacePlaced, U::Int, theta::Vector{Float64},
    Ls, start::Vector{Float64})
    laplace = P.cont.laplace
    blocks = laplace.units.blocks[U]
    tree = _quadrature_children(blocks)
    aws = _laplace_workspace!(laplace, Float64, length(theta))
    jm = _laplace_newton_unit_mode(laplace, U, theta, Ls, aws, copy(start))
    (jm.converged && isfinite(jm.value)) || return nothing
    cj = collect(Float64, jm.u)
    M = _laplace_copy_blockmatrix(_laplace_unit_curvature(laplace, U, theta, Ls, cj))
    fz = _laplace_factor_repaired!(_laplace_copy_blockmatrix(M), blocks)
    (fz.ok && !fz.repaired) || return nothing
    scales = [_quadrature_scale_failed() for _ in blocks]
    layout = zeros(Int, length(blocks))
    dlen = 0
    for b in eachindex(blocks)
        isempty(tree.children[b]) && continue
        k = blocks[b].size
        scales[b] = _quadrature_scale(fz.factors[b], k)
        scales[b].ok || return nothing
        layout[b] = dlen
        dlen += k * (k + 1) + 1
    end
    return (cj=cj, M=M, fz=fz, scales=scales, children=tree.children, layout=layout,
        dlen=dlen)
end


"""
    _placed_outer_sum(P, U, b, u, st, theta, Ls, dL, positions, want_gradient; sets, part)

Outer block `b`'s rule, placed as the continuation places it
(`_continuation_block_rule`): at the unit's joint mode, scaled by the block's
eliminated precision `D_b`, its curvature after the blocks beneath it are
integrated out (`st`, `_placed_nested_place`), and at each of its nodes each
child integrated with it there, an outer child by its own rule and a leaf by
its rule at its conditional mode (`_placed_leaf!`), its ancestors held where
`u` has them (`_placed_outer_points!`). The outer rules' placements depend on
the parameters alone, so the gradient is each outer block's three parts,
assembled once for the unit (`_placed_nested_gradient!`): the node-weighted
mean of the children's gradients at fixed outer placements (Fisher), the
joint mode moving, and each `D_b` moving. A child's derivative in its
parent's effects is the parent level's loadings of its raw-space vector
(`_placed_leaf!`). Its error is the rule's and, in quadrature, its children's
at its nodes, each weighted as its node is: a child's set is the same at
every node, so its errors there are not independent and do not average out.
Returns its value and error, and
with `want_gradient`, each normalised over the nodes' weights, the children's
gradients in `theta` at the outer placements (`fisher`), their raw-space
vectors (`vfisher`), what `b`'s rule and every outer rule beneath it ask of
their centres, scales and `log|S|` (`pieces`, laid out by `st.layout`), and
under a partition (`part`, the root's) what the nodes' shares ask of each
maximum's rule (`xa`, `xB`, `xg`, `xal`). `nothing` where a child or the sum
fails.
"""
function _placed_outer_sum(P::CTSEMLaplacePlaced, U::Int, b::Int, u::Vector{Float64}, st,
    theta::Vector{Float64}, Ls, dL, positions, want_gradient::Bool;
    sets::Vector{CTSEMPointSet}=P.sets[U], part::Union{Nothing,_PlacedPartition}=nothing)
    laplace = P.cont.laplace
    blocks = laplace.units.blocks[U]
    block = blocks[b]
    k = block.size
    cols = (block.offset + 1):(block.offset + k)
    npar = length(theta)
    cj = st.cj
    sc = st.scales[b]
    ps = sets[b]
    pl = _point_set_place(ps, Float64[cj[c] for c in cols], sc.S, sc.U, sc.logdetscale)
    K = part === nothing ? 0 : length(part.U)
    # The nodes in ranges, each on a slot the pool has free
    # (`_placed_outer_points!`), merged in order.
    ranges = _placed_ranges(size(pl.Z, 2), _placed_block_cost(blocks, st.children,
        sets, b))
    parts = [_PlacedSum(k, npar, ps.nrep, want_gradient, !isempty(block.ancestors), K,
        st.dlen) for _ in ranges]
    ok = if length(ranges) == 1
        _placed_outer_points!(parts[1], P, U, b, u, st, theta, Ls, dL, positions, pl,
            sc.U, want_gradient, sets, ranges[1]; part=part)
    else
        _laplace_parallel(laplace, eachindex(ranges)) do q
            _placed_outer_points!(parts[q], P, U, b, u, st, theta, Ls, dL, positions,
                pl, sc.U, want_gradient, sets, ranges[q]; part=part)
        end
    end
    ok || return nothing
    sum_ = _placed_sum_merge(parts)
    peak = sum_.peak
    acc = sum_.acc
    isfinite(peak) || return nothing
    ratio = ps.family === :lattice
    gs = ratio ? _point_set_gaussian(pl, sc.U, ps.nrep) : nothing
    value = ratio ? peak + log(acc) - gs.peak - log(gs.sum) + sc.logdetscale :
        peak + log(acc) - k * log(2 * pi) / 2
    se = sqrt((ratio ? _point_set_error(sum_.repacc ./ gs.repsums, ps.nrep) :
        _point_set_error(sum_.repacc, ps.nrep))^2 + (sum_.leafse / acc)^2)
    ess = acc^2 / sum_.acc2
    pieces = sum_.dacc ./ acc
    if want_gradient
        a = sum_.aacc ./ acc
        B = sum_.Bacc ./ acc
        gamma = sum_.racc / acc
        if ratio
            # Less the Gaussian's sum's own moves, and Laplace's log|S| beside it.
            aD, BD, gD = _placed_gaussian_moments(gs, pl, k)
            a .-= aD
            B .-= BD
            gamma += 1 - gD
        end
        _placed_pieces_add!(pieces, st, b, a, B, gamma)
    end
    return (value=value, se=se, ess=ess, fisher=sum_.gacc ./ acc,
        vfisher=sum_.vacc ./ acc, pieces=pieces, xa=sum_.xa ./ acc, xB=sum_.xB ./ acc,
        xg=sum_.xg ./ acc, xal=sum_.xal ./ acc)
end

"""Outer block `b`'s pieces (`a`, `B`, `gamma`) added into `pieces` at its place
in `st.layout`."""
function _placed_pieces_add!(pieces::Vector{Float64}, st, b::Int,
    a::AbstractVector{Float64}, B::AbstractMatrix{Float64}, gamma::Real)
    k = length(a)
    o = st.layout[b]
    @inbounds for t in 1:k
        pieces[o + t] += a[t]
    end
    @inbounds for t in 1:(k * k)
        pieces[o + k + t] += B[t]
    end
    pieces[o + k + k * k + 1] += gamma
    return pieces
end

"""
    _placed_responses(st, blocks, b)

How the conditional modes of outer block `b`'s descendants move with `b`'s
coordinates, its ancestors held: `R[d]`, `k_d x k_b`, for each block `d`
beneath `b`, from `M_DD R = -M_Db` over them, solved by the unit's block
factor (`st.fz`) as `_laplace_block_solve` solves: restricted to a block's
descendants the factor is theirs, since it eliminates innermost first. At a
root over leaves `R[c] = -M_cc^-1 M_c0`.
"""
function _placed_responses(st, blocks, b::Int)
    fz = st.fz
    desc = Int[d for d in eachindex(blocks) if b in blocks[d].ancestors]
    y = Dict{Int,Matrix{Float64}}()
    for d in desc
        y[d] = .-st.M.coupling[d][findfirst(==(b), blocks[d].ancestors)]
    end
    # Forward, innermost first, within the descendants.
    for d in sort(desc)
        w = fz.factors[d] \ y[d]
        for (t, a) in enumerate(blocks[d].ancestors)
            haskey(y, a) || continue
            y[a] .-= _placed_mm(Matrix(transpose(fz.coupling[d][t])), w)
        end
    end
    # Back, outermost first.
    x = Dict{Int,Matrix{Float64}}()
    for d in sort(desc; rev=true)
        acc = copy(y[d])
        for (t, a) in enumerate(blocks[d].ancestors)
            haskey(x, a) || continue
            acc .-= _placed_mm(fz.coupling[d][t], x[a])
        end
        x[d] = fz.factors[d] \ acc
    end
    return x
end

"""
    _placed_nested_gradient!(row, P, U, theta, Ls, dL, positions, st, fisher, pieces)

The gradient of a unit's outer rules into `row`, from their sums' pieces
(`_placed_outer_sum`) at their placement `st`: `fisher`, the joint mode moving
and each outer block's `D_b` moving. The joint mode moves by
`M^-1 dgrad/dtheta` over the whole unit; `<Mbar_b, dD_b> =
<E_b Mbar_b E_b', dM>`, `E_b = [I; R_b]` with `R_b` the responses of `b`'s
descendants' conditional modes to its coordinates (`_placed_responses`), so
its jets run along `E_b`'s columns for each leaf's members beneath `b`, and
`v = M^-1 (sum_b a_b + b_W)` is one block solve. A leaf that is a root has no
part here (`_placed_leaf_gradient!`). It is linear in `fisher` and `pieces`,
so a mode sum assembles each rule's from what is asked of it
(`_placed_at_maxima!`). `false` where a pass fails.
"""
function _placed_nested_gradient!(row::Vector{Float64}, P::CTSEMLaplacePlaced, U::Int,
    theta::Vector{Float64}, Ls, dL, positions, st, fisher::AbstractVector{Float64},
    pieces::AbstractVector{Float64})
    laplace = P.cont.laplace
    spec = laplace.spec
    units = laplace.units
    blocks = units.blocks[U]
    children = st.children
    npar = length(theta)
    d = units.dims[U]
    cj = st.cj
    fz = st.fz
    colsof(b) = (blocks[b].offset + 1):(blocks[b].offset + blocks[b].size)
    outer = Int[b for b in eachindex(blocks) if !isempty(children[b])]
    leaves = Int[b for b in eachindex(blocks)
        if isempty(children[b]) && !isempty(blocks[b].ancestors)]
    # Each outer rule's Mbar, its eigendirections and its descendants'
    # responses, and what its centre asks of the joint mode.
    Mbar = Dict{Int,Matrix{Float64}}()
    Eig = Dict{Int,Any}()
    R = Dict{Int,Dict{Int,Matrix{Float64}}}()
    rhs = zeros(d)
    for b in outer
        k = blocks[b].size
        o = st.layout[b]
        B = reshape(pieces[(o + k + 1):(o + k + k * k)], k, k)
        Mb = _placed_mbar(st.scales[b], Matrix{Float64}(B), k;
            logdet=pieces[o + k + k * k + 1])
        all(isfinite, Mb) || return false
        Mbar[b] = Mb
        Eig[b] = _ctsem_symeig(Mb)
        R[b] = _placed_responses(st, blocks, b)
        cb = colsof(b)
        @inbounds for t in 1:k
            rhs[cb[t]] += pieces[o + t]
        end
    end
    mode = _hybrid_on(laplace.objective.params.hybrid) ? _HYBRID_FULL : _HYBRID_PROFILE
    dir = zeros(npar)
    # J_l E_b y for leaf l's members: b's coordinates moved by y, and every
    # block on l's chain beneath b by its response.
    chaindir! = function (dirv, l, b, y)
        _placed_block_dir!(dirv, spec, Ls, units, U, b, y)
        Rb = R[b]
        for c in Iterators.flatten((blocks[l].ancestors, l))
            haskey(Rb, c) || continue
            _placed_block_dir!(dirv, spec, Ls, units, U, c, _placed_mv(Rb[c], y);
                add=true)
        end
        return dirv
    end
    # Per leaf: the jets along each outer ancestor's E_b q_r for its members,
    # at the joint mode.
    dS = Dict{Int,Vector{Float64}}()
    gl = Dict{Int,Vector{Float64}}()
    bfull = zeros(d)
    for l in leaves
        members = blocks[l].members
        nm = length(members)
        dSnet = zeros(npar)
        g = zeros(npar)
        have_g = false
        for b in blocks[l].ancestors
            E = Eig[b]
            for sgn in (1.0, -1.0)
                picked = [r for r in eachindex(E.values) if sgn * E.values[r] > 0]
                isempty(picked) && continue
                for first_ in 1:_CTSEM_JET_WIDTH:length(picked)
                    chunk = picked[first_:min(first_ + _CTSEM_JET_WIDTH - 1, length(picked))]
                    D = zeros(npar, length(chunk))
                    for (col, r) in enumerate(chunk)
                        D[:, col] .= chaindir!(dir, l, b,
                            sqrt(abs(E.values[r])) .* E.vectors[:, r])
                    end
                    pass = _laplace_unit_jet_gradient(laplace, U, theta, Ls, cj, members,
                        D, length(chunk); mode=mode)
                    pass.ok || return false
                    (all(isfinite, pass.dS) && all(isfinite, pass.d0)) || return false
                    @inbounds for m in 1:nm, t in 1:npar
                        dSnet[t] += sgn * pass.dS[t, m]
                        have_g || (g[t] += pass.d0[t, m])
                    end
                    have_g = true
                end
            end
        end
        _laplace_loading_chain!(bfull, dSnet, spec, Ls, units.offsets[U][first(members)])
        dS[l] = dSnet
        gl[l] = have_g ? g : fill(NaN, npar)
    end
    rhs .-= bfull
    v = _laplace_block_solve!(zeros(d), fz.factors, fz.coupling, blocks, rhs)
    all(isfinite, v) || return false

    row .= fisher
    eq = zeros(d)
    tmp = zeros(npar)
    for l in leaves
        members = blocks[l].members
        offsets = units.offsets[U][first(members)]
        chain = vcat(blocks[l].ancestors, l)
        qcols = reduce(vcat, [collect(colsof(c)) for c in chain])
        # Along J v, and along J W e_q, W = sum_b E_b Mbar_b E_b', for each
        # coordinate on the leaf's chain.
        Dm = zeros(npar, 1 + length(qcols))
        for (i, c) in enumerate(chain)
            _placed_block_dir!(dir, spec, Ls, units, U, c, v[colsof(c)]; add=i > 1)
        end
        Dm[:, 1] .= dir
        col = 1
        for c in chain
            for qi in 1:blocks[c].size
                col += 1
                for b in blocks[l].ancestors
                    # E_b' e_q: b's own coordinate, or its response's row.
                    e = c == b ? Float64[t == qi ? 1.0 : 0.0 for t in 1:blocks[b].size] :
                        haskey(R[b], c) ? R[b][c][qi, :] : nothing
                    e === nothing && continue
                    Dm[:, col] .+= chaindir!(tmp, l, b, _placed_mv(Mbar[b], e))
                end
            end
        end
        g = gl[l]
        have_g = all(isfinite, g)
        have_g || fill!(g, 0.0)
        HD = _placed_sweep!(g, have_g, laplace, U, theta, Ls, cj, members, Dm, mode)
        HD === nothing && return false
        dSnet = dS[l]
        @inbounds for t in 1:npar
            row[t] += HD[t, 1] - dSnet[t]
        end
        _laplace_chol_chain!(row, HD[:, 1], spec, dL, positions, cj, offsets)
        _laplace_chol_chain!(row, g, spec, dL, positions, v, offsets)
        _laplace_chol_chain!(row, .-dSnet, spec, dL, positions, cj, offsets)
        for (i, q) in enumerate(qcols)
            fill!(eq, 0.0)
            eq[q] = 1.0
            _laplace_chol_chain!(row, -2 .* HD[:, 1 + i], spec, dL, positions, eq, offsets)
        end
    end
    return all(isfinite, row)
end

"""
    ctsem_laplace_placed_evaluate(P, values; gradient=true)

The placed objective at `values`: the Laplace terms of the units left to it
and the prior (`P.cont.rest`), and every flagged unit's rule placed there.
`converged` is false where the Laplace part's inner solve
did not converge or a flagged unit could not be scored, as on the continuation.
"""
function ctsem_laplace_placed_evaluate(P::CTSEMLaplacePlaced, values::AbstractVector;
    gradient::Bool=true)
    o = P.cont
    n = length(values)
    theta = _laplace_extend(o.laplace, collect(Float64, values))
    for hit in (P.cache, P.value_cache)
        if hit !== nothing && hit.theta == theta &&
                (!gradient || hit.result.gradient !== nothing)
            # The maxima that evaluation reached, as if it ran again: an
            # accepted step's anchors are the last evaluation's.
            _placed_restore_modes!(P, hit.modes)
            return _laplace_free_result(_continuation_copy(hit.result), n)
        end
    end
    result = _placed_evaluate(P, theta, gradient)
    entry = (theta=theta, result=_continuation_copy(result), modes=_placed_mode_snapshot(P))
    gradient ? (P.cache = entry) : (P.value_cache = entry)
    return _laplace_free_result(result, n)
end

# With `scores` (`nunits x length(theta)`), every unit's score as the Laplace
# route gives them (`ctsem_laplace_evaluate`): the rest's from it, a placed
# unit's from its rule, each weighted as it enters the gradient.
function _placed_evaluate(P::CTSEMLaplacePlaced, theta::Vector{Float64}, gradient::Bool;
    scores::Union{Nothing,Matrix{Float64}}=nothing)
    started = time_ns()
    o = P.cont
    laplace = o.laplace
    spec = laplace.spec
    npar = length(theta)
    rs = scores === nothing ? nothing : zeros(length(o.rest_units), npar)
    rest = ctsem_laplace_evaluate(o.rest, theta; gradient=gradient, scores=rs)
    if scores !== nothing
        fill!(scores, 0.0)
        for (position, U) in enumerate(o.rest_units)
            scores[U, :] .= view(rs, position, :)
        end
    end
    Ls = _laplace_popchols(theta, spec)
    dL = gradient ? _laplace_level_chol_derivatives(theta, spec) : nothing
    positions = [_laplace_level_positions(spec, l) for l in eachindex(spec.levels)]
    _laplace_ensure_pool!(laplace)
    np = length(P.placed)
    pvalues = fill(NaN, np)
    pse = fill(NaN, np)
    pess = fill(NaN, np)
    plive = zeros(Int, np)
    prows = [gradient ? zeros(npar) : Float64[] for _ in 1:np]
    pmodes = Vector{Vector{Vector{Float64}}}(undef, np)
    placed_ok = _laplace_parallel(laplace, _placed_order(P)) do i
        local U, r
        U = P.placed[i]
        r = try
            _placed_unit!(prows[i], P, U, theta, Ls, dL, positions, gradient)
        catch err
            _ctsem_must_propagate(err) && rethrow()
            (ok=false, value=NaN, se=NaN, ess=NaN,
                modes=Vector{Float64}[P.anchors[U]], live=0)
        end
        pvalues[i] = r.value
        pse[i] = r.se
        pess[i] = r.ess
        plive[i] = r.live
        pmodes[i] = r.modes
        return r.ok
    end
    if placed_ok
        for (i, U) in enumerate(P.placed)
            P.modes[U] = pmodes[i][1]
            P.alt_modes[U] = pmodes[i][2:end]
            P.live[U] = plive[i]
            P.se[U] = pse[i]
            P.unit_ess[U] = pess[i]
            isnan(P.unit_ess_placed[U]) && (P.unit_ess_placed[U] = pess[i])
        end
        P.mode_values = copy(theta)
        # Outside an optimisation every evaluation moves the anchors; within
        # one only an accepted step does (`_ctsem_anchor_here!`), so that a
        # trial's value does not depend on the trials before it.
        P.running || _placed_anchor_here!(P)
    end
    ok = placed_ok
    nunits = length(laplace.units.members)
    unit_loglik = zeros(nunits)
    for (position, U) in enumerate(o.rest_units)
        unit_loglik[U] = rest.unit_loglik[position]
    end
    total = rest.value
    grad = gradient ? copy(rest.gradient) : nothing
    for (i, U) in enumerate(P.placed)
        w = _laplace_unit_weight(laplace, U)
        unit_loglik[U] = pvalues[i]
        total += w * pvalues[i]
        gradient && (grad .+= w .* prows[i])
        gradient && scores !== nothing && (scores[U, :] .= w .* prows[i])
    end
    value = ok ? total : NaN
    gradient && !ok && (grad = fill(NaN, npar))
    subject_loglik = copy(rest.subject_loglik)
    for U in P.placed
        members = laplace.units.members[U]
        for i in members
            subject_loglik[i] = unit_loglik[U] / length(members)
        end
    end
    elapsed = (time_ns() - started) / 1e9
    if gradient
        P.gradient_calls += 1
        P.seconds_gradients += elapsed
    else
        P.value_calls += 1
        P.seconds_values += elapsed
    end
    return (value=value, gradient=grad, unit_loglik=unit_loglik,
        subject_loglik=subject_loglik, converged=rest.converged && ok)
end

"""What the last evaluation left besides its value: the maxima it reached, the
placed units' and the Laplace part's (`_laplace_mode_snapshot`), and the
placed rules' errors and effective sizes, which a run's stop and its end read
(`_placed_rough`); copied, and put back by
`_placed_restore_modes!` where a cached evaluation is returned. Without them
a run's end read a later trial's effective sizes at the point it returned to,
found nothing to raise there, and handed back a run its stop had ended."""
_placed_mode_snapshot(P::CTSEMLaplacePlaced) = (modes=deepcopy(P.modes),
    alt=deepcopy(P.alt_modes), live=copy(P.live), se=copy(P.se),
    unit_ess=copy(P.unit_ess), values=copy(P.mode_values),
    rest=_laplace_mode_snapshot(P.cont.rest))
function _placed_restore_modes!(P::CTSEMLaplacePlaced, s)
    P.modes = deepcopy(s.modes)
    P.alt_modes = deepcopy(s.alt)
    P.mode_values = copy(s.values)
    P.live = copy(s.live)
    P.se = copy(s.se)
    P.unit_ess = copy(s.unit_ess)
    _laplace_restore_modes!(P.cont.rest, s.rest)
    P.running || _placed_anchor_here!(P)
    return nothing
end

"""The placed units' anchors moved to the maxima the last evaluation reached."""
function _placed_anchor_here!(P::CTSEMLaplacePlaced)
    P.anchors = deepcopy(P.modes)
    P.alt_anchors = deepcopy(P.alt_modes)
    P.anchor_values = copy(P.mode_values)
    return nothing
end

"""
    ctsem_laplace_placed_quadrature(P, values)

What a refined fit reports at `values`: every unit's quadrature, the flagged
units' by their rules placed there (as `ctsem_laplace_placed_evaluate` scores
them) and every other unit's by the rule the screen would place for it there
(`_continuation_unit_rule`, on the rule it was screened on); the prior; and
each unit's term spread over its members. The objective the
estimate maximises holds the unflagged units' Laplace terms instead, which the
screen found within its tolerance of these.
"""
function ctsem_laplace_placed_quadrature(P::CTSEMLaplacePlaced, values::AbstractVector)
    o = P.cont
    laplace = o.laplace
    theta = _laplace_extend(laplace, collect(Float64, values))
    r = _placed_evaluate(P, theta, false)
    units = copy(r.unit_loglik)
    Ls = _laplace_popchols(theta, laplace.spec)
    opts = _continuation_opts(o)
    _laplace_parallel(laplace, eachindex(o.rest_units)) do i
        local U, placed
        U = o.rest_units[i]
        isempty(laplace.units.blocks[U]) && return true
        placed = try
            _continuation_unit_rule(laplace, U, theta, Ls,
                _laplace_workspace!(laplace, Float64, length(theta)), opts)
        catch err
            _ctsem_must_propagate(err) && rethrow()
            nothing
        end
        placed === nothing || (units[U] = placed.value)
        return true
    end
    value = _laplace_weighted_total(laplace, units) +
        _ctsem_log_prior(laplace.objective, theta)
    members = laplace.units.members
    subjects = zeros(length(laplace.objective.subject_objectives))
    for U in eachindex(members), i in members[U]
        subjects[i] = units[U] / length(members[U])
    end
    return (value=value, unit_loglik=units, subject_loglik=subjects,
        converged=r.converged)
end

"""
    ctsem_laplace_placed_check(P, values; step=1e-5, index=nothing)

The placed objective's gradient at `values` against central differences of its
value, per parameter (`index`, every one by default): the oracle the gradient
is tested against. Each difference starts every unit's Newton from its mode at
`values`, so the two values differ by the placement and not by where a solve
stopped.
"""
function ctsem_laplace_placed_check(P::CTSEMLaplacePlaced, values::AbstractVector;
    step::Real=1e-5, index=nothing)
    x = collect(Float64, values)
    r = ctsem_laplace_placed_evaluate(P, x; gradient=true)
    home = (deepcopy(P.anchors), deepcopy(P.alt_anchors), copy(P.anchor_values))
    homed!() = (P.anchors = deepcopy(home[1]); P.alt_anchors = deepcopy(home[2]);
        P.anchor_values = copy(home[3]))
    idx = index === nothing ? collect(eachindex(x)) : collect(Int, index)
    fd = fill(NaN, length(idx))
    for (j, t) in enumerate(idx)
        h = step * max(1.0, abs(x[t]))
        xp = copy(x); xp[t] += h
        xm = copy(x); xm[t] -= h
        homed!()
        P.cache = nothing; P.value_cache = nothing
        vp = _placed_evaluate(P, _laplace_extend(P.cont.laplace, xp), false).value
        homed!()
        vm = _placed_evaluate(P, _laplace_extend(P.cont.laplace, xm), false).value
        fd[j] = (vp - vm) / (2 * h)
    end
    homed!()
    P.cache = nothing; P.value_cache = nothing
    return (value=r.value, gradient=r.gradient[idx], differences=fd, index=idx)
end

"""
    _placed_term!(row, P, i, theta, Ls, dL, positions)

The `i`-th placed unit's value and unweighted gradient at `theta` into `row`
(`_placed_unit!`), from its anchor. What a Hessian column differences, a term
at a time.
"""
_placed_term!(row::Vector{Float64}, P::CTSEMLaplacePlaced, i::Int,
    theta::Vector{Float64}, Ls, dL, positions) =
    _placed_unit!(row, P, P.placed[i], theta, Ls, dL, positions, true).ok

"""
    _placed_term_rows(P, theta, positions)

Every placed unit's unweighted gradient at `theta` (extended), each from its
anchor (`_placed_term!`), or `nothing` where one did not solve: what the full
placed Hessian (`ctsem_laplace_placed_hessian`) and the curvature's products
(`CTSEMPlacedTermsHVP`) difference. `positions` are each level's positions in
`theta` (`_laplace_level_positions`).
"""
function _placed_term_rows(P::CTSEMLaplacePlaced, theta::Vector{Float64}, positions)
    laplace = P.cont.laplace
    spec = laplace.spec
    Ls = _laplace_popchols(theta, spec)
    dL = _laplace_level_chol_derivatives(theta, spec)
    rows = [zeros(length(theta)) for _ in eachindex(P.placed)]
    ok = _laplace_parallel(laplace, eachindex(P.placed)) do i
        _placed_term!(rows[i], P, i, theta, Ls, dL, positions)
    end
    return ok ? rows : nothing
end

"""
    ctsem_subject_gradients(P::CTSEMLaplacePlaced, values; prior=true)

Each unit's score on the placed objective (`nunits x npar`): a placed unit's
from its rule, the rest's as the Laplace route gives them, each carrying
its share of the prior unless `prior = false`, as for the Laplace objective
(`ctsem_subject_gradients`). What a score test reads where every unit is
integrated by its rule (R's `ctScoreTest(intoverpop = 'quadrature')`).
"""
function ctsem_subject_gradients(P::CTSEMLaplacePlaced, values::AbstractVector;
    prior::Bool=true)
    laplace = P.cont.laplace
    n = length(values)
    theta = _laplace_extend(laplace, collect(Float64, values))
    nunits = length(laplace.units.members)
    S = zeros(Float64, nunits, length(theta))
    r = _placed_evaluate(P, theta, true; scores=S)
    isfinite(r.value) || return (value=r.value, scores=fill(NaN, nunits, n))
    prior && _ctsem_prior_scores!(S, laplace.objective, theta,
        _laplace_unit_of_subject(laplace))
    return (value=r.value, scores=size(S, 2) == n ? S : S[:, 1:n])
end

"""
    ctsem_laplace_placed_hessian(P, values; step=1e-4, progress=nothing)

The placed objective's Hessian at `values`: the Laplace part's and the prior's
(`ctsem_laplace_hessian` on `P.cont.rest`, localised to the units that read
each parameter), and the flagged terms' by central differences of their exact
gradients, each column over the terms that read it -- a nonzero gradient at
`values` or at a point moved in every coordinate, since a reader's gradient can
be exactly zero at a point of symmetry (`_laplace_hessian_readers`) -- and
columns whose readers do not overlap moved together
(`_ctsem_local_colours`). Every unit's Newton starts from its mode at `values`.
`progress` is the Laplace part's, called as `ctsem_laplace_hessian` calls it;
the flagged terms' columns report nothing.

The finish and the standard errors read `ctsem_laplace_placed_curvature`,
which took about a sixth of this on a 110-parameter stand-in of the dance
model and half to nine tenths on the small fixtures; this is its reference in
the tests, and what it falls back on where Laplace's Hessian cannot be
factored.
"""
function ctsem_laplace_placed_hessian(P::CTSEMLaplacePlaced, values::AbstractVector;
    step::Real=1e-4, progress=nothing)
    started = time_ns()
    o = P.cont
    laplace = o.laplace
    spec = laplace.spec
    x = collect(Float64, values)
    n = length(x)
    ctsem_laplace_placed_evaluate(P, x; gradient=false)
    H = Matrix{Float64}(ctsem_laplace_hessian(o.rest, x; step=step, progress=progress))
    theta = _laplace_extend(laplace, x)
    npar = length(theta)
    positions = [_laplace_level_positions(spec, l) for l in eachindex(spec.levels)]
    units = P.placed
    nt = length(units)
    np = length(P.placed)
    weights = [_laplace_unit_weight(laplace, U) for U in units]
    base = _placed_term_rows(P, theta, positions)
    base === nothing && return fill(NaN, n, n)
    moved = copy(theta)
    for j in 1:n
        h = step * max(1.0, abs(x[j])) * (1 + mod(j * 0.6180339887498949, 1.0))
        moved[j] += isodd(j) ? h : -h
    end
    shifted = _placed_term_rows(P, moved, positions)
    reads = [Int[i for i in 1:nt if base[i][t] != 0 ||
        (shifted !== nothing && shifted[i][t] != 0)] for t in 1:n]
    for colour in _ctsem_local_colours(reads, nt)
        hs = [step * max(1.0, abs(x[t])) for t in colour]
        plus = copy(theta)
        minus = copy(theta)
        for (c, t) in enumerate(colour)
            plus[t] += hs[c]
            minus[t] -= hs[c]
        end
        terms = sort!(unique(reduce(vcat, (reads[t] for t in colour); init=Int[])))
        isempty(terms) && continue
        rp = [zeros(npar) for _ in terms]
        rm = [zeros(npar) for _ in terms]
        Lp = _laplace_popchols(plus, spec)
        Lm = _laplace_popchols(minus, spec)
        dLp = _laplace_level_chol_derivatives(plus, spec)
        dLm = _laplace_level_chol_derivatives(minus, spec)
        # A unit following several maxima writes its Laplace records while its
        # rules are summed (`_placed_mode_sum!`), so its two sides run in one
        # task (side 0); any other term's run apart.
        jobs = Tuple{Int,Int}[]
        for a in eachindex(terms)
            i = terms[a]
            if i <= np && !isempty(P.alt_anchors[P.placed[i]])
                push!(jobs, (a, 0))
            else
                push!(jobs, (a, 1))
                push!(jobs, (a, -1))
            end
        end
        ok = _laplace_parallel(laplace, eachindex(jobs)) do q
            local a, side
            a, side = jobs[q]
            side >= 0 && !_placed_term!(rp[a], P, terms[a], plus, Lp, dLp, positions) &&
                return false
            side <= 0 && !_placed_term!(rm[a], P, terms[a], minus, Lm, dLm, positions) &&
                return false
            return true
        end
        for (c, t) in enumerate(colour)
            if !ok
                H[:, t] .= NaN
                continue
            end
            for (a, i) in enumerate(terms)
                i in reads[t] || continue
                @inbounds for s in 1:n
                    H[s, t] += weights[i] * (rp[a][s] - rm[a][s]) / (2 * hs[c])
                end
            end
        end
    end
    P.seconds_hessian += (time_ns() - started) / 1e9
    return (H .+ transpose(H)) ./ 2
end

"""
    CTSEMPlacedHVP

Products of the placed objective's Hessian with vectors at one point, `x`, by
forward differences of its exact gradient, as `CTSEMLaplaceHVP` takes them on
the Laplace route: one gradient a product, no coordinate moved by more than
`step` times `max(1, |x_j|)` (`_ctsem_hvp_length`), and every differencing
point's units started from the maxima at `x`, which are put back after it
with the evaluation caches (`base`, `cache`), so that `x` is not evaluated
again. `g0` is the gradient at `x`, of the maximised objective, which the
products are too; a product is `nothing` where its point's evaluation did not
converge. Made by `_ctsem_hvp_setup`, used by `_ctsem_hvp!`.
"""
mutable struct CTSEMPlacedHVP{T}
    placed::T
    x::Vector{Float64}
    g0::Vector{Float64}
    base::Any
    cache::Any
    value_cache::Any
    step::Float64
    products::Int
end

function _ctsem_hvp_setup(P::CTSEMLaplacePlaced, x::AbstractVector;
        scores::Bool=false, step::Real=1e-4, retries::Integer=2)
    xv = collect(Float64, x)
    r = ctsem_laplace_placed_evaluate(P, xv; gradient=true)
    (r.converged && all(isfinite, r.gradient)) || return nothing
    base = _placed_mode_snapshot(P)
    cache = P.cache
    value_cache = P.value_cache
    S = nothing
    if scores
        try
            S = ctsem_subject_gradients(P, xv; prior=false).scores
        finally
            _placed_restore_modes!(P, base)
            P.cache = cache
            P.value_cache = value_cache
        end
        all(isfinite, S) || (S = nothing)
    end
    ctx = CTSEMPlacedHVP(P, xv, collect(Float64, r.gradient), base, cache, value_cache,
        Float64(step), 0)
    return (context=ctx, gradient=ctx.g0, scores=S)
end

"""`H v` for the placed objective at the context's point (`CTSEMPlacedHVP`), of
the maximised objective; `nothing` where the differencing point did not
converge."""
function _ctsem_hvp!(c::CTSEMPlacedHVP, v::AbstractVector)
    h = _ctsem_hvp_length(c.x, v, c.step)
    h > 0 || return zeros(length(c.x))
    P = c.placed
    r = try
        _placed_restore_modes!(P, c.base)
        ctsem_laplace_placed_evaluate(P, c.x .+ h .* v; gradient=true)
    finally
        _placed_restore_modes!(P, c.base)
        P.cache = c.cache
        P.value_cache = c.value_cache
    end
    c.products += 1
    (r.converged && all(isfinite, r.gradient)) || return nothing
    Hv = (collect(Float64, r.gradient) .- c.g0) ./ h
    return all(isfinite, Hv) ? Hv : nothing
end

"""
    CTSEMPlacedTermsHVP

Products of the placed objective's Hessian with vectors at `x`, as its
curvature takes them (`ctsem_laplace_placed_curvature`): the Laplace part's
and the prior's Hessian there, `rest`, times the vector, plus the forward
difference of the placed units' exact gradients alone along it
(`_placed_term_rows`), each unit's from its anchor at `x`, no coordinate moved
by more than `step` times `max(1, |x_j|)` (`_ctsem_hvp_length`). `rows` are
those gradients at `x`, `weights` the units' weights and `positions` each
level's positions in the parameters. A product is `nothing` where a unit did
not solve. Used by `_ctsem_hvp!`.
"""
mutable struct CTSEMPlacedTermsHVP{T}
    placed::T
    x::Vector{Float64}
    rest::Matrix{Float64}
    rows::Vector{Vector{Float64}}
    weights::Vector{Float64}
    positions::Vector{Vector{Int}}
    step::Float64
    products::Int
end

"""`H v` for the placed objective at the context's point (`CTSEMPlacedTermsHVP`),
of the maximised objective; `nothing` where a placed unit did not solve."""
function _ctsem_hvp!(c::CTSEMPlacedTermsHVP, v::AbstractVector)
    n = length(c.x)
    h = _ctsem_hvp_length(c.x, v, c.step)
    h > 0 || return zeros(n)
    P = c.placed
    rows = _placed_term_rows(P, _laplace_extend(P.cont.laplace, c.x .+ h .* v),
        c.positions)
    c.products += 1
    rows === nothing && return nothing
    Hv = c.rest * collect(Float64, v)
    for i in eachindex(rows)
        w = c.weights[i] / h
        @inbounds for s in 1:n
            Hv[s] += w * (rows[i][s] - c.rows[i][s])
        end
    end
    return all(isfinite, Hv) ? Hv : nothing
end

"""
    _placed_laplace_part(P, x; step=1e-4)

The placed units' Laplace terms' Hessian at `x`, without the prior: the
Laplace objective over those units alone (`_ctsem_subset_objective`), which
carries the prior as `P.cont.rest` does, less the prior's columns
(`_laplace_prior_column`). The base the curvature's model of the placed
terms starts from (`ctsem_laplace_placed_curvature`).
"""
function _placed_laplace_part(P::CTSEMLaplacePlaced, x::Vector{Float64};
    step::Real=1e-4)
    laplace = P.cont.laplace
    n = length(x)
    H = Matrix{Float64}(ctsem_laplace_hessian(_ctsem_subset_objective(laplace, P.placed),
        x; step=step))
    theta = _laplace_extend(laplace, x)
    for j in 1:n
        H[:, j] .-= view(_laplace_prior_column(laplace.objective, theta, j,
            step * max(1.0, abs(x[j]))), 1:n)
    end
    return (H .+ transpose(H)) ./ 2
end

"""
    ctsem_laplace_placed_curvature(P, values; rtol=0.01, products=0, progress=nothing)

The placed objective's Hessian at `values` (maximised), as the finish and the
standard errors read it: the Laplace part's and the prior's as the full
placed Hessian takes it (`ctsem_laplace_hessian` on `P.cont.rest`), plus a
Krylov model (`CTSEMKrylov`) of the placed units' terms, based on their
Laplace terms' Hessian (`_placed_laplace_part`) and extended by products of
the placed terms alone (`CTSEMPlacedTermsHVP`), the run started from the two
objectives' gradient difference there, until the model's standard errors
settle (`_KrylovSettled`, `rtol`) or after `products` products (by default
one a parameter, where the model is the Hessian of forward differences).
Where the model's base cannot be factored, the full placed Hessian
(`ctsem_laplace_placed_hessian`); with no unit placed, the Laplace Hessian.

The full Hessian costs two gradients a parameter: on the dance model (110
parameters, every unit reading every one) a placed gradient took 21 minutes
at 14 threads, so its Hessian about 77 hours. The correction to Laplace's
Hessian is not of low rank (on the wide fixtures 9 of 22 to 23 of 33
directions were off by more than 10%), so the model takes as many products
as the standard errors need: over the bench's Laplace cells and the wide
fixtures 0.45 to 0.82 a parameter (all five on a five-parameter cell), every
standard error within 1.4% of the full Hessian's; on a 110-parameter
stand-in of the dance model 0.26 a parameter, the worst standard error within
6.5% and the median within 0.5%, where the full Hessian's own worst moved by
22% with its rules' lattice shift (review/PLACED-hessian-2026-12-12.md).

No product differences a Laplace term. A Laplace term's second derivative
jumps at a soft blend's end, and a forward difference of the whole placed
gradient taken across one, with a Laplace unit 2e-5 from the end, was off by
up to twice the largest entry; the Laplace part's columns compare each unit's
two sides instead (`_laplace_bent_units`), and the placed units' rules have
no such jump
(CT-SEM/review/WORKLIST-units-maxima-search-and-hessian-changes-on-variational-and-refined-fits-2026-12-30.md,
item 7).

`progress(done, total)` reports the Laplace part's gradients and then the
products, against their sum with the cap.
"""
function ctsem_laplace_placed_curvature(P::CTSEMLaplacePlaced, values::AbstractVector;
    rtol::Real=0.01, products::Integer=0, progress=nothing)
    started = time_ns()
    x = collect(Float64, values)
    n = length(x)
    o = P.cont
    laplace = o.laplace
    r = ctsem_laplace_placed_evaluate(P, x; gradient=true)
    (r.converged && all(isfinite, r.gradient)) || return fill(NaN, n, n)
    g0 = collect(Float64, r.gradient)
    base = _placed_mode_snapshot(P)
    cache = P.cache
    value_cache = P.value_cache
    # The Laplace objective over every unit holds the rest's units and the
    # placed units' Laplace maxima; both are put back.
    held = laplace === o.rest ? nothing : _laplace_mode_snapshot(laplace)
    cap = products > 0 ? min(Int(products), n) : n
    ahead = Ref(0)
    tell_rest = progress === nothing ? nothing :
        ((d, t) -> (ahead[] = t; progress(d, t + cap)))
    spec = laplace.spec
    positions = [_laplace_level_positions(spec, l) for l in eachindex(spec.levels)]
    theta = _laplace_extend(laplace, x)
    local H, B, gL, rows
    try
        H = Matrix{Float64}(ctsem_laplace_hessian(o.rest, x; progress=tell_rest))
        if isempty(P.placed)
            P.seconds_hessian += (time_ns() - started) / 1e9
            return H
        end
        B = _placed_laplace_part(P, x)
        gL = collect(Float64, ctsem_laplace_evaluate(laplace, theta;
            gradient=true).gradient)[1:n]
        _placed_restore_modes!(P, base)
        rows = _placed_term_rows(P, theta, positions)
    finally
        held === nothing || _laplace_restore_modes!(laplace, held)
        _placed_restore_modes!(P, base)
        P.cache = cache
        P.value_cache = value_cache
    end
    rows === nothing && return fill(NaN, n, n)
    km = all(isfinite, H) && all(isfinite, B) ? _ctsem_krylov_model(-(H .+ B)) : nothing
    if km === nothing
        P.seconds_hessian += (time_ns() - started) / 1e9
        return ctsem_laplace_placed_hessian(P, x; progress=progress)
    end
    # The run starts from the two objectives' gradient difference at `x`. On
    # the bench's cells and the wide fixtures it settled within three products
    # of a random start, and five products brought the Newton step from `x`
    # within 10% of the full Hessian's. Where the two gradients agree, from a
    # fixed vector with no zero and no pattern.
    G = gL .- g0
    if !(all(isfinite, G) && any(!iszero, G))
        G = [2 * mod(j * 0.6180339887498949, 1.0) - 1 for j in 1:n]
    end
    ctx = CTSEMPlacedTermsHVP(P, x, H, rows,
        Float64[_laplace_unit_weight(laplace, U) for U in P.placed], positions, 1e-4, 0)
    tell = progress === nothing ? nothing : (a -> progress(ahead[] + a, ahead[] + cap))
    try
        _ctsem_krylov_extend!(km, ctx, G; maxadd=cap, progress=tell,
            stop=_KrylovSettled(km, rtol))
    finally
        _placed_restore_modes!(P, base)
        P.cache = cache
        P.value_cache = value_cache
    end
    P.seconds_hessian += (time_ns() - started) / 1e9
    return -_ctsem_krylov_matrix(km)
end

"""
How far past its target a placed rule's error may grow before the run raises
its count (`_placed_rough`): four times `draws_se`, a rule the climb has
taken somewhere it plainly does not serve. A rule's count is chosen where the
continuation was placed (`_continuation_refine!`), and a climb can walk to
where it serves worse: on w6 the 128-point lattices chosen at the Laplace
estimate, 0.18 nats in all there, stood at 1.16 at the estimate the climb
reached, one unit's at 0.85. What decides whether a rule serves is the slope
check at the climb's end (`_placed_slope_check`); raised at twice the target,
w6 restarted its climb eight times and ended unconverged.
"""
const _PLACED_ROUGH = 4.0

"""
How far, in an estimate's standard errors, the placed rules' error may move
any estimate (`_placed_slope_check`, `_placed_choose!`), unless the climb is
handed another (`ctsem_laplace_placed_optimize`'s `slope_bar`, R's
`quadratureTolerance` in `ctFitUncertainty`'s control). At 0.1, the shift
check's `material` bar
until 2026-11-27, the hc-wellbeing life satisfaction fit's rules (6,985 units)
took four times the member points the continuation gave them, a value and
gradient 449 s against 98 at 8 cores; at 0.5 the map-spread analogue's took
0.12-0.19 of 0.1's points and left the estimate 0.22-0.26 se from a reference
(`CT-SEM/review/PLACED-rule-budget-2026-11-27.md`).
"""
const _PLACED_SLOPE_BAR = 0.5

"""
    _placed_slope_check(P, values, H; bar=_PLACED_SLOPE_BAR)

How far the placed rules' error can move the estimate at `values`, in its
standard errors, and the units that carry it. What moves an estimate is a
rule's error's slope, not its level, and a lattice rule's value error is
smooth in the parameters but its slope need not be small: with each unit's
128-point lattice within 0.05 nats at the Laplace estimate, the climb on w4s
and w6 walked 1.4 and 1.9 se from a reference fit's estimate, to where the
rules together over-credited the integral by 1.4 and 3.4 nats. Product rules
are read too: on gA14 thirty-nine one-effect units at five nodes, each within
its target, together left the estimate 0.64 se from a reference fit's.

Each lattice unit's gradient on its own points against its gradient on twice
as many, the count step, and each product unit's against the rule two nodes
finer, its node step (`_placed_finer`): the difference sees the rule's
systematic error as well as its noise. Two
independent sets of shifts at the same count (`_rule_sets`'s `alt`), whose
difference over `sqrt(2)` has the variance of either's error, see the noise
alone: read so, w4s's estimate stood 0.63 se from a reference fit where the
check said 0.16, the ratio's small-sample bias shared by both sets. A unit
already at the most points is read on independent shifts, and one on a
product or mixed rule at its most nodes against its own last step, the rule
two nodes coarser (`_placed_coarser`). Left unread, such a unit made the
check incomplete and the fit reported the value's error as a distance: at a
tolerance of 0.1 on the map-spread analogue (1,000 units), 5.24 se from 13.7
nats of node error, where the estimate stood 0.031 se from one refined at 0.5.
Carried through the inverse curvature `-H` on its directions with curvature,
as the standard errors are, and divided by them, it is that unit's
contribution to the estimate's error in standard errors. The units' errors
share a sign: a product rule's at every unit, a lattice's partly, most at low
counts. So per coordinate the estimate's error from the rules is every
unit's contribution summed with its sign, plus the lattice units' root of
squares for their part that does not share one (`_placed_slope_measure`).
Lattices in quadrature alone read the map-spread analogue's error at 0.22 se
where a reference put it at 0.37, and w4s's at 0.056 against 0.11; read so,
they were under the truth in 32 of 56 allocations of nine fixtures, summed
signed as well in 20, median 1.4 times it
(`CT-SEM/review/PLACED-rule-budget-2026-11-27.md`). Returns `(sd, units, doublings)`: the largest
coordinate's; the units taken largest contribution first until what is left is
under `bar`; and how many times their points are to double (or a product
rule's nodes to step by two) for the whole to come under `bar`, were their
errors to fall as `n^-0.7`, the slowest rate the lattice showed (at ten
effects; `point_sets.jl`) -- one to five, and checked again after -- and
whether it read every flagged unit (`complete`).

`known` holds, for units whose two gradients the caller has at `values` on
these rules, the pair (`_placed_choose!`'s, unit => (own, other)), which are
read rather than evaluated again: at the start of a climb the choice has just
formed every one-block unit's, and evaluating them again was a quarter of
that stage on the hc-wellbeing life satisfaction fit (1,247 of 4,656 s at
8 cores, dev3, 2026-11-26).
"""
function _placed_slope_check(P::CTSEMLaplacePlaced, values::AbstractVector,
    H::AbstractMatrix; bar::Real=_PLACED_SLOPE_BAR, progress=nothing,
    known::Union{Nothing,Dict{Int,Tuple{Vector{Float64},Vector{Float64}}}}=nothing)
    o = P.cont
    laplace = o.laplace
    spec = laplace.spec
    x = collect(Float64, values)
    n = length(x)
    # Each placed unit read against its finer rule; at its most, a lattice on
    # independent shifts and a product or mixed rule against its last step.
    lattice = Bool[any(ps -> ps.family === :lattice, P.sets[U]) for U in P.placed]
    units = Int[U for (U, l) in zip(P.placed, lattice) if l ||
        _placed_finer(o.unit_rules[U]) !== nothing ||
        _placed_coarser(o.unit_rules[U]) !== nothing]
    # Whether every flagged unit's error is read here.
    complete = length(units) == length(P.placed)
    metric = isempty(units) ? nothing : _placed_metric(H, n)
    metric === nothing && return (sd=0.0, units=Int[], doublings=0, complete=false)
    Cinv, se = metric.Cinv, metric.se
    theta = _laplace_extend(laplace, x)
    npar = length(theta)
    Ls = _laplace_popchols(theta, spec)
    dL = _laplace_level_chol_derivatives(theta, spec)
    positions = [_laplace_level_positions(spec, l) for l in eachindex(spec.levels)]
    nu = length(units)
    own = [zeros(npar) for _ in 1:nu]
    other = [zeros(npar) for _ in 1:nu]
    finer = [_placed_finer(o.unit_rules[U]) for U in units]
    shifted = Bool[f === nothing && any(ps -> ps.family === :lattice, P.sets[U])
        for (U, f) in zip(units, finer)]
    alt = [f !== nothing ? _rule_sets(laplace, U, f) :
        sh ? _rule_sets(laplace, U, o.unit_rules[U]; alt=1) :
        _rule_sets(laplace, U, _placed_coarser(o.unit_rules[U]))
        for (U, f, sh) in zip(units, finer, shifted)]
    if known !== nothing
        for (i, U) in enumerate(units)
            pair = get(known, U, nothing)
            pair === nothing && continue
            own[i] = pair[1]
            other[i] = pair[2]
        end
    end
    todo = Int[i for i in 1:nu if known === nothing || !haskey(known, units[i])]
    tick = _placed_tick(progress, length(todo))
    ok = _laplace_parallel(laplace, todo) do i
        local U, r
        U = units[i]
        r = _placed_unit!(own[i], P, U, theta, Ls, dL, positions, true).ok &&
            _placed_unit!(other[i], P, U, theta, Ls, dL, positions, true;
                sets=alt[i]).ok
        _placed_tick!(tick)
        return r
    end
    ok || return (sd=NaN, units=Int[], doublings=0, complete=false)
    contribution = zeros(nu, n)
    for i in 1:nu
        w = _laplace_unit_weight(laplace, units[i])
        d = ((shifted[i] ? 1 / sqrt(2) : 1.0) * w) .*
            (own[i][1:n] .- other[i][1:n])
        contribution[i, :] .= (Cinv * d) ./ se
    end
    signed = Bool[o.unit_rules[U].family !== :lattice for U in units]
    total = _placed_slope_measure(contribution, signed, trues(nu))
    sd = maximum(total)
    order = sortperm([maximum(abs, contribution[i, :]) for i in 1:nu]; rev=true)
    carrying = Int[]
    kept = trues(nu)
    left = copy(total)
    for i in order
        maximum(left) <= bar && break
        push!(carrying, units[i])
        kept[i] = false
        left = _placed_slope_measure(contribution, signed, kept)
    end
    need = 1.0
    for k in 1:n
        total[k] > bar || continue
        room = bar - left[k]
        share = total[k] - left[k]
        (room > 0 && share > 0) || continue
        need = max(need, log2(share / room) / 0.7)
    end
    return (sd=sd, units=carrying, doublings=isempty(carrying) ? 0 :
        clamp(ceil(Int, need), 1, 5), complete=complete)
end

"""Per coordinate, the estimate's error from the units `kept` of `contribution`'s
rows (`_placed_slope_check`): every row summed, its magnitude, plus the root
of the squares of the rows not `signed` (the lattice units')."""
function _placed_slope_measure(contribution::Matrix{Float64}, signed::Vector{Bool},
    kept::AbstractVector{Bool})
    n = size(contribution, 2)
    s = zeros(n)
    r = zeros(n)
    for i in axes(contribution, 1)
        kept[i] || continue
        @inbounds for k in 1:n
            s[k] += contribution[i, k]
        end
        signed[i] && continue
        @inbounds for k in 1:n
            r[k] += contribution[i, k]^2
        end
    end
    return abs.(s) .+ sqrt.(r)
end

"""The rule a placed unit's error is read against (`_placed_slope_check`) and
the one it is raised to (`_placed_raise!`): a lattice rule with its points
doubled, its count step; a product rule two nodes finer, its node step; a
mixed rule a step along the refine's mixed sequence (`_continuation_steps`),
two nodes finer and its points doubled, each to its most. `nothing` where
nothing can grow. Doubling a mixed rule's points alone left a nested unit
whose blocks all take product rules on the same rule, and the slope check read
its error as zero (gN1, gN3)."""
function _placed_finer(c::CTSEMRuleChoice)
    if c.family === :product
        c.nodes + 2 <= _CONTINUATION_NODES_MAX || return nothing
        return CTSEMRuleChoice(:product, c.nodes + 2, 0)
    end
    if c.family === :mixed
        nodes = min(c.nodes + 2, _CONTINUATION_NODES_MAX)
        points = min(2 * c.points, _LATTICE_MAX)
        (nodes, points) == (c.nodes, c.points) && return nothing
        return CTSEMRuleChoice(:mixed, nodes, points)
    end
    c.points < _PLACED_LATTICE_MAX || return nothing
    return CTSEMRuleChoice(c.family, c.nodes, 2 * c.points)
end

"""The rule a product or mixed rule at its most is read against by the slope
check (`_placed_slope_check`): the step before it, two nodes coarser (a mixed
rule's points halved too), its own last step. `nothing` for a lattice, read on
independent shifts instead, and for a rule with no coarser step."""
function _placed_coarser(c::CTSEMRuleChoice)
    c.family === :lattice && return nothing
    c.nodes - 2 >= 1 || return nothing
    c.family === :product && return CTSEMRuleChoice(:product, c.nodes - 2, 0)
    return CTSEMRuleChoice(:mixed, c.nodes - 2, max(c.points ÷ 2, 1))
end

"""
    _placed_metric(H, n)

The inverse curvature `-H^-1` on the directions with curvature, as the
standard errors are taken, and those standard errors; `nothing` where `H` is
not an `n x n` matrix with curvature.
"""
function _placed_metric(H::AbstractMatrix, n::Integer)
    (size(H) == (n, n) && all(isfinite, H)) || return nothing
    info = -(Matrix{Float64}(H) .+ transpose(Matrix{Float64}(H))) ./ 2
    E = eigen(Symmetric(info))
    top = maximum(E.values)
    top > 0 || return nothing
    keep = E.values .> 1e-8 * top
    V = E.vectors[:, keep]
    Cinv = V * Diagonal(1 ./ E.values[keep]) * transpose(V)
    se = sqrt.(max.(diag(Cinv), 0.0))
    se[se .<= 0] .= Inf
    return (Cinv=Cinv, se=se)
end

"""
    _placed_choose!(P, values, H; bar=_PLACED_SLOPE_BAR)

Each placed unit of one block put on the cheapest rule whose own share of the
estimate's error is under `bar / sqrt(units)`, at `values` on the curvature
`H`: the slope check's measure (`_placed_slope_check`) taken unit by unit and
rule by rule. A product rule's share is its gradient against the rule two
nodes finer, the finer one's measure of it; a lattice rule's, its gradient
against the lattice of twice its points, likewise (at the most points,
against independent shifts, over `sqrt(2)`). A rule must also meet the
value's targets the refine holds it to (`_continuation_refine!`): a product
rule its two node steps' tail within the flagged units' share, a lattice its
spread and count step within `draws_se`; read on one node step alone, the
gradient's share put gA14's heavy-tailed one-effect units back on five nodes
the refine had rejected, two nats off. Rules are
tried in the order of what a pair of them costs (`_rule_cost`), so a unit
takes the product rule wherever its exactness on a near-Gaussian integrand
makes it the cheaper at the accuracy an estimate needs. The continuation
chose by the value's error (`_continuation_refine!`), which the lattice
meets far sooner than its gradient: on w4s every unit took a 128-point
lattice there, and the estimate needed about 2,000 points a unit, where the
625 of the 5-node product rule did as well. A unit no rule takes there keeps
the one with the smallest share. A unit the refine left unsettled, its finest
rule's error past `draws_se`, is not tried: no count the refine tried met
the value's targets there, the targets a candidate must meet here, so the
choice evaluated each of its rules with a gradient and kept its own. The
run's start raises it instead (`_placed_rules!`).
Returns how many units changed rule; with
`known`, each unit's two gradients on the rule it took and the rule that
measured it go there, for the slope check that follows at `values`
(`_placed_slope_check`).
"""
function _placed_choose!(P::CTSEMLaplacePlaced, values::AbstractVector,
    H::AbstractMatrix; bar::Real=_PLACED_SLOPE_BAR, progress=nothing,
    known::Union{Nothing,Dict{Int,Tuple{Vector{Float64},Vector{Float64}}}}=nothing)
    o = P.cont
    laplace = o.laplace
    spec = laplace.spec
    x = collect(Float64, values)
    n = length(x)
    single = Int[U for U in P.placed if length(laplace.units.blocks[U]) == 1]
    units = Int[U for U in single if !(o.centre_error[U] > o.draws_se)]
    metric = isempty(units) ? nothing : _placed_metric(H, n)
    metric === nothing && return 0
    budget = Float64(bar) / sqrt(length(single))
    theta = _laplace_extend(laplace, x)
    Ls = _laplace_popchols(theta, spec)
    dL = _laplace_level_chol_derivatives(theta, spec)
    positions = [_laplace_level_positions(spec, l) for l in eachindex(spec.levels)]
    chosen = Vector{CTSEMRuleChoice}(undef, length(units))
    pairs = Vector{Union{Nothing,Tuple{Vector{Float64},Vector{Float64}}}}(nothing,
        length(units))
    tick = _placed_tick(progress, length(units))
    _laplace_parallel(laplace, eachindex(units)) do i
        local r
        r = _placed_choose_unit(P, units[i], theta, Ls, dL, positions, metric, n,
            budget)
        chosen[i] = r.rule
        pairs[i] = r.pair
        _placed_tick!(tick)
        return true
    end
    if known !== nothing
        for (i, U) in enumerate(units)
            pairs[i] === nothing || (known[U] = pairs[i])
        end
    end
    rules = copy(o.unit_rules)
    changed = 0
    for (i, U) in enumerate(units)
        chosen[i] == rules[U] && continue
        rules[U] = chosen[i]
        P.sets[U] = _rule_sets(laplace, U, chosen[i])
        P.unit_ess_placed[U] = NaN
        changed += 1
    end
    o.unit_rules = rules
    P.cache = nothing
    P.value_cache = nothing
    return changed
end

"""
    _placed_choose_eval!(seen, P, U, choice, alt, want_gradient, theta, Ls, dL, positions)

Unit `U`'s placed term on `choice` (its lattice shifts `alt`), with its
gradient where `want_gradient`, for `_placed_choose_unit`: `(ok, value, se,
row)`, `row` the gradient (unweighted) or `nothing`. At fixed `theta` the term
depends on the rule and the unit's anchors alone, and the candidates' rules
overlap -- the rule that measures a lattice is the next lattice candidate,
a product rule's finer and coarser steps are its neighbours' own -- so each
evaluation is kept in `seen` and made once: stepped through the pairs
afresh, a unit evaluated each rule of its climb twice, the measuring one and
then the candidate, and a choice cost about six times its chosen rules'
points where once is four.
"""
function _placed_choose_eval!(seen::Dict{Tuple{CTSEMRuleChoice,Int},
        Tuple{Bool,Float64,Float64,Union{Nothing,Vector{Float64}}}},
    P::CTSEMLaplacePlaced, U::Int, choice::CTSEMRuleChoice, alt::Int,
    want_gradient::Bool, theta::Vector{Float64}, Ls, dL, positions)
    key = (choice, alt)
    hit = get(seen, key, nothing)
    hit !== nothing && (!want_gradient || hit[4] !== nothing) && return hit
    laplace = P.cont.laplace
    row = zeros(length(theta))
    r = _placed_unit!(row, P, U, theta, Ls, dL, positions, want_gradient;
        sets=_rule_sets(laplace, U, choice; alt=alt))
    Threads.atomic_add!(_CTSEM_OPCOUNT.choice_points,
        round(Int, _rule_cost(laplace, U, choice)))
    entry = (r.ok, Float64(r.value), Float64(r.se), want_gradient ? row : nothing)
    seen[key] = entry
    return entry
end

"""One unit of `_placed_choose!`: the cheapest rule of its families
(`_continuation_steps`) whose share is within `budget`, by the cost of the
pair of rules that measures it, each rule evaluated once
(`_placed_choose_eval!`). Returns `(rule, pair)`, `pair` the unit's
gradients on that rule and on the one that measured it, or `nothing` where
no rule met the value's targets and the unit keeps its own."""
function _placed_choose_unit(P::CTSEMLaplacePlaced, U::Int, theta::Vector{Float64},
    Ls, dL, positions, metric, n::Int, budget::Float64)
    o = P.cont
    laplace = o.laplace
    w = _laplace_unit_weight(laplace, U)
    families = _continuation_steps(laplace, U, _continuation_opts(o))
    # Each candidate: the rule, the rule that measures it (itself on other
    # shifts for a lattice), a product rule's coarser step (`steps[j - 1]`,
    # for its value's tail), and the pair's cost; their sets built in turn.
    cands = Tuple{CTSEMRuleChoice,CTSEMRuleChoice,CTSEMRuleChoice,Float64}[]
    for steps in families
        for (j, c) in enumerate(steps)
            if c.family === :lattice
                f = _placed_finer(c)
                push!(cands, (c, f === nothing ? c : f, c,
                    _rule_cost(laplace, U, c) + _rule_cost(laplace, U, f === nothing ? c : f)))
            elseif j >= 2 && j < length(steps)
                push!(cands, (c, steps[j + 1], steps[j - 1],
                    _rule_cost(laplace, U, c) + _rule_cost(laplace, U, steps[j + 1])))
            end
        end
    end
    sort!(cands; by=last)
    # The value's targets the refine holds a rule to (`_continuation_refine!`):
    # a rule that misses them is no choice, whatever its gradient's share.
    systematic = o.draws_se / sqrt(max(length(o.flagged), 1))
    best = o.unit_rules[U]
    bestshare = Inf
    bestpair = nothing
    seen = Dict{Tuple{CTSEMRuleChoice,Int},Tuple{Bool,Float64,Float64,
        Union{Nothing,Vector{Float64}}}}()
    for (c, m, prev, _) in cands
        lattice = c.family === :lattice
        same = lattice && m == c
        scale = same ? 1 / sqrt(2) : 1.0
        ra = _placed_choose_eval!(seen, P, U, c, 0, true, theta, Ls, dL, positions)
        rb = _placed_choose_eval!(seen, P, U, m, same ? 1 : 0, true, theta, Ls, dL,
            positions)
        (ra[1] && rb[1]) || continue
        a = ra[4]::Vector{Float64}
        b = rb[4]::Vector{Float64}
        if c.family === :product
            rp = _placed_choose_eval!(seen, P, U, prev, 0, false, theta, Ls, dL,
                positions)
            rp[1] || continue
            e = _continuation_product_error([rp[2], ra[2], rb[2]], 3)
            (e !== nothing && e.coarse <= systematic) || continue
        elseif lattice
            max(ra[3], same ? 0.0 : abs(ra[2] - rb[2])) <= o.draws_se || continue
        end
        d = (w * scale) .* (a[1:n] .- b[1:n])
        share = maximum(abs, (metric.Cinv * d) ./ metric.se)
        if share < bestshare
            best = c
            bestshare = share
            bestpair = (copy(a), copy(b))
        end
        share <= budget && return (rule=c, pair=bestpair)
    end
    return (rule=best, pair=bestpair)
end

"""
    _placed_rough(P, factor)

The placed lattice units whose points can still be doubled and whose rule, at
the last evaluation, has an error (`P.se`, the shifts' spread) past `factor`
times the target, or effective points under half what they were where its
sets were made. The spread is the late signal: on unit 30 of the round-9
stall a placed t component at the mode was climbed where it was weakest, its
effective points falling from 87 to 1.5 of 1,280 while its spread moved from
0.100 to 0.112 by the time the effective size had halved, and ended at 0.82
against a true error of 1.53 (`review/MIXTURE-multibasin-measure-2026-10-30.md`,
section 3).
"""
_placed_rough(P::CTSEMLaplacePlaced, factor::Real) = Int[U for U in P.placed if
    any(ps -> ps.family === :lattice && ps.count < _PLACED_LATTICE_MAX, P.sets[U]) &&
    ((isfinite(P.se[U]) && P.se[U] > factor * P.cont.draws_se) ||
     (isfinite(P.unit_ess[U]) && isfinite(P.unit_ess_placed[U]) &&
      P.unit_ess[U] < P.unit_ess_placed[U] / 2))]

"""
    _placed_raise!(P, values, units)

Each of `units`' lattice points doubled, at `values`, until its error there is
within the target or its points are the most a placed lattice takes
(`_PLACED_LATTICE_MAX`), or with `times` doubled that many times (to the most); a
product rule's nodes are stepped by two `times` times, once at least, to
`_CONTINUATION_NODES_MAX`. The continuation keeps the new rule
(`o.unit_rules`), so counts only rise and a unit never switches back. Returns
how many were raised.
"""
function _placed_raise!(P::CTSEMLaplacePlaced, values::AbstractVector,
    units::Vector{Int}; times::Integer=0)
    o = P.cont
    laplace = o.laplace
    theta = _laplace_extend(laplace, collect(Float64, values))
    Ls = _laplace_popchols(theta, laplace.spec)
    positions = [_laplace_level_positions(laplace.spec, l)
        for l in eachindex(laplace.spec.levels)]
    rules = copy(o.unit_rules)
    # The units side by side, each writing its own slots: the run's start
    # raises every unit the refine left unsettled (`_placed_rules!`), 40 of
    # the dance-of-leadership model's at 2,048 and 4,096 points a shift.
    _laplace_parallel(laplace, eachindex(units)) do i
        local U, choice, row, previous, r, finer
        U = units[i]
        choice = rules[U]
        row = zeros(length(theta))
        # Each step's change in the unit's value, the coarser rule's node or
        # count step, stands as the new rule's systematic error
        # (`o.centre_error`, `ctsem_laplace_placed_error`).
        previous = _placed_unit!(row, P, U, theta, Ls, nothing, positions, false)
        if choice.family === :product || times > 0
            for _ in 1:max(Int(times), 1)
                finer = _placed_finer(choice)
                finer === nothing && break
                choice = finer
            end
            P.sets[U] = _rule_sets(laplace, U, choice)
            r = _placed_unit!(row, P, U, theta, Ls, nothing, positions, false)
            if previous.ok && r.ok
                o.centre_error[U] = abs(r.value - previous.value)
                o.centre_bias[U] = previous.value - r.value
                o.centre_bias_se[U] = choice.family === :lattice ?
                    sqrt(previous.se^2 + r.se^2) : 0.0
            end
            r.ok && choice.family !== :product && (P.se[U] = r.se)
            P.unit_ess_placed[U] = NaN
        else
            while choice.points < _PLACED_LATTICE_MAX
                choice = CTSEMRuleChoice(choice.family, choice.nodes, 2 * choice.points)
                P.sets[U] = _rule_sets(laplace, U, choice)
                P.unit_ess_placed[U] = NaN
                r = _placed_unit!(row, P, U, theta, Ls, nothing, positions, false)
                r.ok || continue
                if previous.ok
                    o.centre_error[U] = abs(r.value - previous.value)
                    o.centre_bias[U] = previous.value - r.value
                    o.centre_bias_se[U] = sqrt(previous.se^2 + r.se^2)
                end
                P.se[U] = r.se
                max(r.se, previous.ok ? o.centre_error[U] : Inf) <= o.draws_se && break
                previous = r
            end
        end
        rules[U] = choice
        return true
    end
    o.unit_rules = rules
    P.cache = nothing
    P.value_cache = nothing
    return length(units)
end

# Each unit on the cheapest rule its share of the estimate's error allows at
# `x` on the curvature `H` (`_placed_choose!`), then the whole checked as a
# climb's end checks it, on the gradients the choice formed, and the units it
# names raised: the units raised, and the check's sd (`NaN` where it did not
# read every flagged unit).
function _placed_rules!(P::CTSEMLaplacePlaced, x::Vector{Float64}, H::Matrix{Float64},
    bar::Float64, kwargs)
    o = P.cont
    # The lattice units the refine left unsettled, which the choice does not
    # try: their points doubled on to the placed most (`_PLACED_LATTICE_MAX`).
    unsettled = Int[U for U in P.placed if length(o.laplace.units.blocks[U]) == 1 &&
        o.centre_error[U] > o.draws_se && o.unit_rules[U].family === :lattice &&
        o.unit_rules[U].points < _PLACED_LATTICE_MAX]
    known = Dict{Int,Tuple{Vector{Float64},Vector{Float64}}}()
    raised = _placed_choose!(P, x, H; known=known, bar=bar,
        progress=_placed_stage_progress(kwargs, "Refined fit, choosing rules"))
    isempty(unsettled) || (raised += _placed_raise!(P, x, unsettled))
    ctsem_laplace_placed_evaluate(P, x; gradient=false)
    check = _placed_slope_check(P, x, H; known=known, bar=bar,
        progress=_placed_stage_progress(kwargs, "Refined fit, slope check"))
    steep = Int[U for U in check.units if _placed_finer(P.cont.unit_rules[U]) !== nothing]
    isempty(steep) || (raised += _placed_raise!(P, x, steep; times=check.doublings))
    return (raised=raised, slope_sd=check.complete ? check.sd : NaN)
end

"""
    ctsem_laplace_placed_optimize(P, start; restarts=8,
        slope_bar=_PLACED_SLOPE_BAR, kwargs...)

`ctsem_optimize` on the placed objective from `start`, its keywords passed on.
Its units are anchored as the Laplace route's are: a search at each run's
start (`_ctsem_anchor_start!`), each unit's Newton from its maxima at the last
accepted point, and a search where L-BFGS stops by its own rule, whose new
maxima join the ones followed (`_ctsem_take_search_modes!`), the Laplace
part's units with them. A unit with more than one maximum combines their
rules (`_placed_mode_sum!`).
The run stops where a placed rule's error has grown past `_PLACED_ROUGH` times
its target (`_placed_rough`), and again where it ends with one, since its
Newton finish does not consult the stop; the rough rules are raised there
(`_placed_raise!`), and the run goes on from there with its L-BFGS memory; a
run its stop ended goes on even where its end finds nothing to do. Where it
ends
on a Hessian, the slope check (`_placed_slope_check`) reads how far the
rules' error can move the estimate; the units carrying more than
`slope_bar` standard errors (`_PLACED_SLOPE_BAR`) have their points raised as many
doublings as it says, and the run goes on with its memory, the objective
having moved by less than the rules' error. At most `restarts` times in all,
the last of them run to its end with no stop. With `hessian`, a curvature
at `start` (the Laplace fit's), each unit of one block is first put on the
cheapest rule whose share of the estimate's error is within `slope_bar`
over the root of the units (`_placed_choose!`), a lattice unit the refine
left unsettled has its points doubled to the placed most
(`_PLACED_LATTICE_MAX`), and the whole is checked there, so that the run
starts
with the rules the estimate needs: checked only where each climb ended, w4s
and w6 restarted eight times. The result is the last run's, with
`restarts` the count, `raised` the units raised, `multimodal` the units
whose term took more than one maximum's share at the end, and `slope_sd` the slope
check's last sd (`NaN` where none ran or it did not read every flagged unit).
`found_mode_units` and `found_mode_values` are every run's, the maxima its
searches put in the known modes, for the fit to keep
(`.ctLaplacePlacedRefine()`), as a Laplace fit keeps its runs'.
"""
function ctsem_laplace_placed_optimize(P::CTSEMLaplacePlaced, start::AbstractVector;
    restarts::Integer=8, hessian=nothing, slope_bar::Real=_PLACED_SLOPE_BAR,
    kwargs...)
    bar = Float64(slope_bar)
    x = collect(Float64, start)
    count = 0
    raised = 0
    pairs = get(kwargs, :lbfgs_pairs, nothing)
    rest = Dict{Symbol,Any}(k => v for (k, v) in kwargs if k !== :lbfgs_pairs)
    slope = NaN
    found = CTSEMFoundModes()
    if hessian !== nothing
        chosen = _placed_rules!(P, x, Matrix{Float64}(hessian), bar, kwargs)
        raised += chosen.raised
        slope = chosen.slope_sd
    end
    try
        while true
            last = count >= restarts
            res = ctsem_optimize(P, x; rest..., lbfgs_pairs=pairs,
                stop=last ? nothing : _PlacedStop(P))
            x = collect(Float64, res.minimizer)
            for (j, U) in enumerate(res.found_mode_units)
                U > 0 || continue
                v = res.found_mode_values[:, j]
                push!(found.units, U)
                push!(found.modes, v[1:something(findfirst(isnan, v), length(v) + 1) - 1])
            end
            # The last evaluation need not have been at the point returned.
            ctsem_laplace_placed_evaluate(P, x; gradient=false)
            rough = _placed_rough(P, _PLACED_ROUGH)
            # A run its stop ended has not converged, whatever its end finds
            # to do: its end can have moved off the point the stop read.
            stopped = string(get(res, :stop_reason, "")) == "stopped"
            steep = Int[]
            doublings = 0
            if isempty(rough) && !stopped && res.hessian isa AbstractMatrix
                check = _placed_slope_check(P, x, res.hessian; bar=bar,
                    progress=_placed_stage_progress(kwargs, "Refined fit, slope check"))
                slope = check.complete ? check.sd : NaN
                doublings = check.doublings
                steep = Int[U for U in check.units if
                    _placed_finer(P.cont.unit_rules[U]) !== nothing]
            end
            if last || !(!isempty(rough) || !isempty(steep) || stopped)
                units, values = _ctsem_found_columns(found)
                return merge(res, (restarts=count, raised=raised,
                    multimodal=Base.count(U -> P.live[U] > 1, P.placed), slope_sd=slope,
                    found_mode_units=units, found_mode_values=values))
            end
            isempty(rough) || (raised += _placed_raise!(P, x, rough))
            isempty(steep) || (raised += _placed_raise!(P, x, steep; times=doublings))
            count += 1
        end
    finally
        # A run an interrupt or an error ended leaves its anchors behind.
        ctsem_laplace_clear_anchors!(P)
    end
end

"""The stop `ctsem_laplace_placed_optimize` hands its run: a placed rule's
error past `_PLACED_ROUGH` times its target. A callable rather than a closure,
so that nothing it reads is a captured local."""
struct _PlacedStop{P}
    placed::P
end
(s::_PlacedStop)(st) = !isempty(_placed_rough(s.placed, _PLACED_ROUGH))

"""
    _placed_stage_progress(kwargs, label)

A `(done, total)` callback for a stage `ctsem_laplace_placed_optimize` runs
before or between its runs -- the rule choice, the slope check -- through the
progress keywords the runs take, on a line of its own (`label`) with its own
clock, or `nothing` without progress. The climb's own line starts with its
run: on the hc-wellbeing life satisfaction fit (6,985 units flagged) the rule
choice and slope check took 79 minutes at 8 cores (dev3, 2026-11-26) with
nothing printed after the screen, and the refinement read as stalled.
"""
function _placed_stage_progress(kwargs, label::AbstractString)
    reporter = _ctsem_progress_reporter(Bool(get(kwargs, :progress, false)),
        String(label), Bool(get(kwargs, :progress_overwrite, true)),
        get(kwargs, :progress_sink, nothing), Float64(get(kwargs, :progress_every, 0.0)))
    reporter.enabled || return nothing
    return function (done::Integer, total::Integer)
        _due(reporter) && _progress_fraction(reporter,
            @sprintf("%d of %d units", done, total))
        nothing
    end
end

"""
A region's count of finished units for `_placed_stage_progress`, reported only
by the task that opened the region: the sink calls into R, which is reached
from the task R called. `nothing` without progress.
"""
struct _PlacedTick{F}
    progress::F
    total::Int
    done::Threads.Atomic{Int}
    owner::Task
end
_placed_tick(progress, total::Integer) = progress === nothing ? nothing :
    _PlacedTick(progress, Int(total), Threads.Atomic{Int}(0), current_task())
_placed_tick!(::Nothing) = nothing
function _placed_tick!(t::_PlacedTick)
    done = Threads.atomic_add!(t.done, 1) + 1
    current_task() === t.owner && t.progress(done, t.total)
    return nothing
end

"""
    ctsem_laplace_placed_error(P)

The refined objective's error against the exact marginal at its last
evaluation, in `ctsem_laplace_continuation_info`'s fields (`error`,
`error_draws`, `error_nodes`, `error_residual`, `centre_error`): each placed
lattice or mixed unit's spread there (`P.se`) in quadrature; the product
rules' node errors and the lattice units' count steps, from where their counts
were set, summed with their signs (`o.centre_bias`,
`_continuation_systematic`); and what the screen left on Laplace as at the
placement. A lattice rule's spread is free at every evaluation and moves with
where the rule sits; read at the placement alone it said 0.18 nats on w6 where
the estimate the climb reached carried 1.16.
"""
function ctsem_laplace_placed_error(P::CTSEMLaplacePlaced)
    o = P.cont
    err = _continuation_error(o)
    units = copy(o.centre_error)
    random = 0.0
    unsignederror = 0.0
    signedunits = Int[]
    for U in P.placed
        if !any(ps -> ps.family === :lattice, P.sets[U]) && P.live[U] <= 1
            # A product rule's node error, from the placement: with its sign
            # where a step gave one.
            if isfinite(o.centre_bias[U])
                push!(signedunits, U)
            elseif isfinite(o.centre_error[U])
                unsignederror += o.centre_error[U]
            end
            continue
        end
        isfinite(P.se[U]) || continue
        if any(ps -> ps.family === :lattice, P.sets[U])
            # Its spread where it sits, and its count step from where its
            # count was set, the systematic error the spread cannot see
            # (`_continuation_count_step`, `_placed_raise!`), with its sign.
            cs = isfinite(o.centre_error[U]) ? o.centre_error[U] : 0.0
            units[U] = max(P.se[U], cs)
            random += P.se[U]^2
            isfinite(o.centre_bias[U]) && push!(signedunits, U)
        elseif P.live[U] > 1
            # A product rule's node error beside its maxima's rules' errors
            # (`_placed_mode_sum!`), the larger.
            units[U] = max(P.se[U], isfinite(o.centre_error[U]) ? o.centre_error[U] : 0.0)
            unsignederror += units[U]
        end
    end
    draws = sqrt(random)
    nodes = _continuation_systematic(o.centre_bias, o.centre_bias_se, signedunits) +
        unsignederror
    return (error=draws + nodes + err.residual, error_draws=draws, error_nodes=nodes,
        error_residual=err.residual, centre_error=units)
end

"""
    ctsem_laplace_placed_info(P)

The placed objective's accounting: units placed, calls, seconds;
per placed unit its rule's family of the root block (`lattice` 1 where it is
lattice-t, 0 product), its count (`count`: nodes a coordinate, or lattice
points a shift), its points (`points`, member evaluations a value,
`_rule_cost`), its error at the last evaluation (`se`) and how many maxima
its term shared its integrand between there (`live`, `_placed_mode_sum!`). A list with no unit
is `[0]`, for the bridge (an empty vector hangs it).
"""
function ctsem_laplace_placed_info(P::CTSEMLaplacePlaced)
    nonempty(v) = isempty(v) ? [0] : v
    laplace = P.cont.laplace
    roots = [_quadrature_children(laplace.units.blocks[U]).roots[1] for U in P.placed]
    lattice = Int[P.sets[U][r].family === :lattice ? 1 : 0
        for (U, r) in zip(P.placed, roots)]
    counts = Int[P.sets[U][r].count for (U, r) in zip(P.placed, roots)]
    points = Float64[_rule_cost(laplace, U, _continuation_choice(P.cont, U))
        for U in P.placed]
    return (placed=nonempty(copy(P.placed)),
        lattice=nonempty(lattice), count=nonempty(counts),
        points=isempty(points) ? [0.0] : points,
        se=isempty(P.placed) ? [0.0] : P.se[P.placed],
        live=isempty(P.placed) ? [0] : P.live[P.placed],
        value_calls=P.value_calls, gradient_calls=P.gradient_calls,
        seconds_values=P.seconds_values, seconds_gradients=P.seconds_gradients,
        seconds_hessian=P.seconds_hessian)
end

# The optimisable protocol (see ctsem_backend.jl), as the continuation takes it.

function ctsem_evaluate(P::CTSEMLaplacePlaced, values::AbstractVector;
    gradient::Bool=true, contributions::Bool=false, gradient_method=:adjoint)
    r = ctsem_laplace_placed_evaluate(P, values; gradient=gradient)
    value = r.converged ? r.value : NaN
    contributions || return (value=value, gradient=r.gradient)
    return (value=value, gradient=r.gradient, subject_loglik=r.subject_loglik)
end

_ctsem_optimise_label(::CTSEMLaplacePlaced) = "refined fit, rules placed"
_ctsem_finish_curvature(::CTSEMLaplacePlaced) = :chord
# At most a product a parameter past Laplace's Hessian
# (`ctsem_laplace_placed_curvature`).
_ctsem_hessian_cost(::CTSEMLaplacePlaced, npar::Integer) = Int(npar)
# The Laplace objective's price: the units outside the rules are its terms.
_ctsem_gradient_values(P::CTSEMLaplacePlaced) = _ctsem_gradient_values(P.cont.laplace)
_ctsem_lbfgs_held(P::CTSEMLaplacePlaced) =
    P.lbfgs === nothing ? _ctsem_lbfgs_held(P.cont.laplace) : P.lbfgs
_ctsem_lbfgs_hold!(P::CTSEMLaplacePlaced, memory::CTSEMLBFGSMemory) =
    (P.lbfgs = memory; nothing)
ctsem_hessian(P::CTSEMLaplacePlaced, values::AbstractVector; chunk::Integer=0,
    progress=nothing) = ctsem_laplace_placed_curvature(P, values; progress=progress)
ctsem_hessian_source(::CTSEMLaplacePlaced) =
    "the Laplace part's Hessian by central differences of its exact gradient, with the rules' terms modelled by products of their exact gradients"
_ctsem_params(P::CTSEMLaplacePlaced) = _ctsem_params(P.cont.laplace)
_ctsem_saturated_for(P::CTSEMLaplacePlaced, minimizer) =
    _laplace_saturated_parameters(P.cont.laplace, minimizer)
_ctsem_optimise_result_extra(P::CTSEMLaplacePlaced, final, log) =
    (placed_units=length(P.placed),)

# Anchored as the Laplace route's optimisations are (`_ctsem_anchor_start!`):
# the placed units by their own anchors, the Laplace part's units by its.
function _ctsem_anchor_start!(P::CTSEMLaplacePlaced, x::AbstractVector;
    resume_units=nothing, resume_values=nothing)
    _LAPLACE_ANCHORS[] || return nothing
    xv = collect(Float64, x)
    _ctsem_anchor_start!(P.cont.rest, xv)
    _placed_search!(P, _laplace_extend(P.cont.laplace, xv))
    P.running = true
    return nothing
end

function _ctsem_anchor_here!(P::CTSEMLaplacePlaced)
    P.running || return nothing
    _placed_anchor_here!(P)
    _ctsem_anchor_here!(P.cont.rest)
    return nothing
end

_ctsem_anchor_finish!(P::CTSEMLaplacePlaced, x) = ctsem_laplace_clear_anchors!(P)

function ctsem_laplace_clear_anchors!(P::CTSEMLaplacePlaced)
    P.running = false
    ctsem_laplace_clear_anchors!(P.cont.rest)
    return nothing
end

"""
    _ctsem_take_search_modes!(P, x, found)

Where an anchored run on the placed objective stopped by its own rule at `x`:
the Laplace part's units joined with a search there as on the Laplace route
(`_ctsem_take_search_modes!`), and each placed unit's maxima with its own
(`_placed_search!`), random starts included as there
(`_laplace_with_random_starts`), so that a maximum born on the run's way, or
one past a fold, joins the ones the unit combines (`_placed_mode_sum!`). The
placed units are the ones furthest from Gaussian, where a second maximum is
likeliest; the run's opening search takes no random starts. Returns the
change this makes to the objective at `x` and how many units' maxima changed,
`NaN` and 0 where none did or the joined objective cannot be evaluated there;
the run carries on from `x` where the change passes `_CTSEM_MODE_RESUME_TOL`.
"""
function _ctsem_take_search_modes!(P::CTSEMLaplacePlaced, x::AbstractVector,
    found::CTSEMFoundModes)
    P.running || return (change=NaN, units=0)
    o = P.cont
    xv = collect(Float64, x)
    before = ctsem_laplace_placed_evaluate(P, xv; gradient=false)
    isfinite(before.value) || return (change=NaN, units=0)
    rest_found = CTSEMFoundModes()
    r = _ctsem_take_search_modes!(o.rest, xv, rest_found)
    for (U, m) in zip(rest_found.units, rest_found.modes)
        push!(found.units, o.rest === o.laplace ? U : o.rest_units[U])
        push!(found.modes, m)
    end
    held = (deepcopy(P.anchors), deepcopy(P.alt_anchors), copy(P.anchor_values))
    n = _laplace_with_random_starts(o.laplace, xv) do
        _placed_search!(P, _laplace_extend(o.laplace, xv); found=found)
    end
    units = n + (isfinite(r.change) ? r.units : 0)
    units == 0 && return (change=NaN, units=0)
    P.cache = nothing
    P.value_cache = nothing
    after = ctsem_laplace_placed_evaluate(P, xv; gradient=false)
    if !isfinite(after.value)
        P.anchors, P.alt_anchors, P.anchor_values = held
        P.modes, P.alt_modes = deepcopy(held[1]), deepcopy(held[2])
        P.mode_values = copy(held[3])
        P.cache = nothing
        P.value_cache = nothing
        return (change=NaN, units=0)
    end
    _placed_anchor_here!(P)
    return (change=Float64(after.value) - Float64(before.value), units=units)
end

function _ctsem_optimise_trial(P::CTSEMLaplacePlaced, x, want_gradient::Bool,
    gradient_method, limit::Real, log)
    evaluated = _ctsem_try_evaluate(() ->
        ctsem_laplace_placed_evaluate(P, x; gradient=want_gradient))
    valid = evaluated !== nothing && isfinite(evaluated.value) && evaluated.converged &&
        (!want_gradient || _ctsem_gradient_usable(evaluated.gradient, limit))
    return (evaluated=evaluated, valid=valid)
end
