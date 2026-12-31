"""
Laplace-approximate marginal likelihood for subject-level parameter random
effects.

# What this replaces

ctsem's existing route for individual differences (`intoverpop`) *augments the
latent state*: each varying parameter becomes an extra, static latent state
carrying its own population variance, and the ordinary Kalman filter integrates
it out along with the dynamic states. That is exact for a linear-Gaussian model
and needs no new machinery, but every subject then pays for a state space of
dimension `nlatent + nindvarying` -- and the filter's cost is cubic in that
dimension, in the Lyapunov solve, the matrix exponential and its Frechet
derivative alike. Twelve random effects on a four-latent model is a sixteen-
dimensional system per row, for every subject, at every evaluation.

This file takes the other route. Each subject keeps the *small* `nlatent`
system, and the random effects are integrated out per subject by a Laplace
approximation over a `k = nindvarying` dimensional integral. The per-subject
inner problems are completely independent, so the curvature that has to be
factorized is `nsubjects` separate `k x k` blocks rather than one large system.

# The model

Exactly the one the generated Stan model already states for `intoverpop == 0`
(`ctModelWriter.R`, `rawindparams[indvaryingindex] += rawpopcovchol *
baseindparams[si]`):

    raw_i = theta + scatter(L * z_i) + TI-predictor effects,   z_i ~ N(0, I)

with `L` the Cholesky factor of the raw-scale population covariance, built from
`theta` by `_laplace_popchol` in the same parameterisation Stan uses. The
difference is only in how `z_i` is handled: Stan samples it, this integrates it
out. TI-predictor effects are untouched and stay where they are, inside the
engine's own per-subject parameter layer -- both contributions are additive on
the raw scale, so they compose without either knowing about the other.

# The approximation

Write the inner objective for subject `i`, with the standard-normal density's
own exponent folded in:

    g_i(z) = ll_i(theta, z) - z'z / 2

Then, because the `(2*pi)^(-k/2)` in `N(z|0,I)` cancels the `(2*pi)^(k/2)` the
Laplace approximation produces,

    log integral_i  =  g_i(zhat_i) - logdet(-H_i) / 2

with `zhat_i` the inner mode and `H_i` the inner curvature there. No constants
survive; that cancellation is asserted in `test_laplace.jl` against a
deliberately Gaussian integrand, where Laplace is exact.

# The outer gradient

`H_i` depends on `theta` both directly and through `zhat_i(theta)`, so an exact
outer gradient needs third derivatives of the process likelihood. That is the
requirement that stopped this feature's earlier Stan-based attempt: Stan Math's
higher-order primitives would not instantiate for the generated ctsem model.
Here it is simply `ForwardDiff` over the engine's existing forward-over-reverse
Hessian, which nests because every layer below is generic in its scalar type.

`zhat_i(theta)`'s own derivative comes from one Newton step taken in dual
arithmetic from the converged primal mode (`_laplace_dual_mode`). Since the
inner gradient's primal part is zero at the mode, that step contributes nothing
to the primal and exactly `-H^-1 dg/dtheta` to the dual -- which is the implicit
function theorem, obtained without ever forming `dH/dtheta` by hand.

"""

using LinearAlgebra
using Printf
using ForwardDiff

export CTSEMLaplaceSpec, CTSEMLaplaceObjective, ctsem_laplace_objective,
    ctsem_laplace_evaluate, ctsem_laplace_modes, ctsem_laplace_optimize,
    ctsem_laplace_popcov

"""
    CTSEMLaplaceLevel(re_index, sd_index, cor_index, sd_scale, group, ngroups;
                      covmatcode = 2)

One level of the hierarchy: which raw parameters vary at it, which raw
parameters say how much, and which group each subject belongs to.

The subject level is the case `group == 1:nsubjects`; a study level assigns
several subjects the same group. Levels are ordered innermost first, so
`levels[1]` is the subject level whenever there is one.

All the index fields point into the *same* flat raw parameter vector the rest
of the engine works in; the population covariance parameters live in a tail of
that vector which no model matrix cell reads. That keeps one contiguous
parameter vector for the outer optimizer, the prior term and the Hessian, with
no packing anywhere.

  * `re_index[j]`: raw position of the `j`-th parameter varying at this level.
  * `sd_index[j]`: raw position of its population scale, before transformation.
  * `cor_index`: raw positions of the unconstrained correlation parameters, in
    column-major lower-triangular order -- the order Stan's own counter walks.
  * `sd_scale[j]`: the model's `sdscale` multiplier for that parameter.
  * `sd_fixed`, `cor_fixed`: raw values for scales and correlation coordinates
    the model states rather than estimates. A stated entry has index 0 in
    `sd_index` or `cor_index` and its raw value here; a free one has its raw
    position there and `NaN` here. Empty means nothing is stated.
  * `group[i]`: which group at this level subject `i` belongs to.
  * `covmatcode`: which covariance construction this level's population matrix
    uses, in `sdcovsqrt2cov`'s own encoding -- 0 the row-normalised correlation
    square root, 1 a factor, 2 Fisher z inside a matrix exponential, the
    default (`_CTSEM_COVMATCODE`). Per level because each level's population
    covariance is its own matrix.
  * `rank`: how many dimensions this level's population covariance spans.
    Equal to `k` for the ordinary full-rank level, in which case `sd_index` and
    `cor_index` describe it as above and `load_index` is empty. Below `k` it is
    a reduced-rank level: `load_index` holds the `k*rank - rank*(rank-1)/2`
    entries of a `k x rank` loading matrix in column-major lower-triangular
    order, `cor_index` is empty, and where `sd_index` is too the covariance is
    `L * L'`. With `sd_index`, the effects' scales are parameters as a full-rank
    level's are and the loadings set the correlations
    (`_laplace_loading_correlations`). Without, its latent block is `nlatent(level)`-dimensional, not
    `k`-dimensional: the deviation a unit contributes is `F * u` for
    `u ~ N(0, I)` (see `_laplace_member_values!`) with `F` the level's root,
    `k x nlatent`, and every site that indexes `u` asks `nlatent`.
  * `unique_index[j]`: raw position of effect `j`'s own variance, or 0 when it
    has none; empty when no effect has one. Only on a reduced level (the rank
    may then be 0): the covariance becomes `L * L' + diag(psi.^2)`, the
    factor-analytic form, and the root `F = [L | Psi]` gains one column per
    own variance, a single entry `psi_j` in row `j`, transformed as a
    full-rank level's scale. An own variance on a full-rank level would not
    be identified, so it is refused.
  * `load_row`, `load_col`: the effect and dimension each loading fills, in
    `load_index` order, when the level states a pattern; empty for the
    triangle above. A pattern places dimensions in blocks, each loaded by
    the effects the model names for it and triangular in its own first rows,
    so an effect named in no block shares no dimension with the others
    (`ctFit(popblocks =)`). A patterned level is a loading level whatever its
    rank.
"""
struct CTSEMLaplaceLevel
    re_index::Vector{Int}
    sd_index::Vector{Int}
    cor_index::Vector{Int}
    load_index::Vector{Int}
    sd_scale::Vector{Float64}
    group::Vector{Int}
    ngroups::Int
    covmatcode::Int
    rank::Int
    unique_index::Vector{Int}
    sd_fixed::Vector{Float64}
    cor_fixed::Vector{Float64}
    # Effects the subject filter integrates rather than this level
    # (`CTSEMHybrid`): where the root is the covariance's factor
    # (`_laplace_full_root`), the effects themselves (a block,
    # `_laplace_block`), whose columns of the root, taken with them last, the
    # level drops; on another level their own variances, which then have no
    # column of the root. No coordinate of its block either way. Empty when
    # there are none.
    hybrid::Vector{Bool}
    # The effect and dimension of each loading, when the level states a
    # pattern (`_laplace_loading_entries`); empty for the triangle.
    load_row::Vector{Int}
    load_col::Vector{Int}

    function CTSEMLaplaceLevel(re_index, sd_index, cor_index, sd_scale, group,
        ngroups::Integer; covmatcode::Integer=_CTSEM_COVMATCODE, rank::Integer=-1,
        load_index=Int[], sd_fixed=Float64[], cor_fixed=Float64[],
        unique_index=Int[], hybrid=Bool[], load_row=Int[], load_col=Int[])
        re = Vector{Int}(collect(re_index))
        sd = Vector{Int}(collect(sd_index))
        cor = Vector{Int}(collect(cor_index))
        load = Vector{Int}(collect(load_index))
        scale = Vector{Float64}(collect(sd_scale))
        grp = Vector{Int}(collect(group))
        lrow = Vector{Int}(collect(load_row))
        lcol = Vector{Int}(collect(load_col))
        patterned = !isempty(lrow)
        k = length(re)
        # A negative rank means "not stated", which is the full-rank level every
        # caller before this argument existed builds. A pattern may span more
        # dimensions than effects: an effect can load on several blocks.
        r = rank < 0 ? k : Int(rank)
        (r >= 0 && (patterned || r <= k)) || throw(ArgumentError(
            "rank must lie in 0:$(k) for a level with $(k) random effects, got $(r)"))
        length(scale) == k ||
            throw(DimensionMismatch("one sdscale per random effect is required"))
        if patterned
            (length(lrow) == length(lcol) == length(load)) || throw(DimensionMismatch(
                "load_row and load_col give one effect and one dimension per loading"))
            (all(p -> 1 <= p <= k, lrow) && all(q -> 1 <= q <= r, lcol)) ||
                throw(ArgumentError("a loading's effect lies in 1:$(k) and its dimension in 1:$(r)"))
            allunique(zip(lrow, lcol)) || throw(ArgumentError(
                "each effect loads on a dimension at most once"))
            all(q -> q in lcol, 1:r) || throw(ArgumentError(
                "every dimension of a patterned level needs a loading"))
        elseif r < k
            expected = k * r - div(r * (r - 1), 2)
            length(load) == expected || throw(DimensionMismatch(
                "expected $(expected) loading parameters for rank $(r) over $(k) random effects, got $(length(load))"))
        else
            length(sd) == k ||
                throw(DimensionMismatch("one population scale parameter per random effect is required"))
            expected = div(k * (k - 1), 2)
            length(cor) == expected || throw(DimensionMismatch(
                "expected $(expected) correlation parameters for $(k) random effects, got $(length(cor))"))
            isempty(load) || throw(ArgumentError(
                "load_index applies to a reduced-rank level only; this level is full rank"))
        end
        # Refused rather than ignored: a level carrying both descriptions would
        # leave which one the covariance came from decided by the order of two
        # branches, which is the kind of thing that stays wrong for months
        # because both produce a perfectly ordinary matrix.
        if patterned || r < k
            isempty(cor) || throw(ArgumentError(
                "a reduced-rank level's correlations come from load_index; cor_index must be empty"))
            isempty(sd) || (length(sd) == k && r > 0) || throw(DimensionMismatch(
                "a reduced-rank level has a population scale for every effect, with loadings, or for none"))
        end
        allunique(re) || throw(ArgumentError("random-effect parameter indices must be distinct within a level"))
        uniq = Vector{Int}(collect(unique_index))
        if !isempty(uniq)
            length(uniq) == k || throw(DimensionMismatch(
                "unique_index holds one entry per random effect, 0 for none"))
            all(>=(0), uniq) || throw(ArgumentError("unique_index entries are raw positions or 0"))
            any(>(0), uniq) && ((r == k && !patterned) || !isempty(sd)) && throw(ArgumentError(
                "own variances need a reduced-rank level without population scales: elsewhere they are not identified"))
            all(iszero, uniq) && (uniq = Int[])
        end
        r == 0 && isempty(uniq) && k > 0 && throw(ArgumentError(
            "a rank-0 level needs an own variance on some effect; otherwise it has no variation"))
        hyb = Vector{Bool}(collect(hybrid))
        if !isempty(hyb)
            length(hyb) == k || throw(DimensionMismatch(
                "hybrid holds one entry per random effect"))
            !isempty(sd) ||
                all(p -> !hyb[p] || (!isempty(uniq) && uniq[p] > 0), 1:k) ||
                throw(ArgumentError("on a reduced-rank level, an effect the filter integrates needs an own variance"))
            any(hyb) || (hyb = Bool[])
        end
        isempty(grp) || (minimum(grp) >= 1 && maximum(grp) <= ngroups) ||
            throw(ArgumentError("group ids must lie in 1:ngroups"))
        sdfix = isempty(sd_fixed) ? fill(NaN, length(sd)) : Vector{Float64}(collect(sd_fixed))
        corfix = isempty(cor_fixed) ? fill(NaN, length(cor)) : Vector{Float64}(collect(cor_fixed))
        for (what, index, fixed) in (("scale", sd, sdfix), ("correlation", cor, corfix))
            length(fixed) == length(index) || throw(DimensionMismatch(
                "one fixed $(what) value, or NaN, per $(what) entry is required"))
            all((index .== 0) .== isfinite.(fixed)) || throw(ArgumentError(
                "a stated $(what) has index 0 and a finite value; a free one a raw position and NaN"))
        end
        return new(re, sd, cor, load, scale, grp, Int(ngroups), Int(covmatcode), r, uniq,
            sdfix, corfix, hyb, lrow, lcol)
    end
end

"""True when this level's population covariance is a loading matrix: it spans
fewer dimensions than it has random effects, or it states a pattern."""
isreducedrank(level::CTSEMLaplaceLevel) =
    level.rank < length(level.re_index) || !isempty(level.load_row)

"""
    _laplace_loading_correlations(level)

Whether a loading level has a population scale for each effect (`sd_index`) and
its loadings set the correlations alone (`_level_loadcov`): the factor model
with an own variance on every effect. The covariance is then of full rank, and
the level is evaluated as a full-rank level at the same covariance is, with the
same value. As loadings and own variances side by side, `[L Psi]`, it spanned
the rank on top of that, and the filter integrated the own part of an effect
and Laplace's method the shared part, so the value at one covariance depended
on how it was split: 60 log units on a model of couples with ordinal items,
whose fits then found maxima that far apart (2026-12-17).

A level with own variances on some effects only has a column for each
(`unique_index`, `_laplace_poploading`): without one on every effect the
covariance can be singular, and a loading carries its effect's scale.
"""
_laplace_loading_correlations(level::CTSEMLaplaceLevel) =
    isreducedrank(level) && !isempty(level.sd_index)

"""Whether the level's root is its covariance's Cholesky factor
(`_laplace_popcov_full`) rather than its loadings: a full-rank level, or one
whose loadings set its correlations (`_laplace_loading_correlations`)."""
_laplace_full_root(level::CTSEMLaplaceLevel) =
    !isreducedrank(level) || _laplace_loading_correlations(level)

"""Whether the subject filter integrates some of the effects (`hybrid`) of a
level whose root is its covariance's factor (`_laplace_full_root`): the level
then keeps only the leading columns of its root taken in
`_laplace_block_order`, and the filter the conditional rest (`CTSEMHybrid`)."""
_laplace_block(level::CTSEMLaplaceLevel) = any(level.hybrid) && _laplace_full_root(level)

"""A block level's root order: the effects it keeps, then those the filter
integrates, each in effect order."""
_laplace_block_order(level::CTSEMLaplaceLevel) =
    vcat(findall(!, level.hybrid), findall(level.hybrid))

"""
    _laplace_loading_entries(level)

The effect and dimension each of a reduced-rank level's loadings fills, in
`load_index` order: the level's pattern (`load_row`, `load_col`), or the
triangle a level without one has, dimension `q` loaded by effects `q:k`,
dimension by dimension.
"""
function _laplace_loading_entries(level::CTSEMLaplaceLevel)
    isempty(level.load_row) || return (level.load_row, level.load_col)
    k = nrandomeffects(level)
    rows = Int[]
    cols = Int[]
    for q in 1:level.rank, p in q:k
        push!(rows, p)
        push!(cols, q)
    end
    return (rows, cols)
end

"""
    _laplace_loading_allowed(level)

Which entries `A[m, q]` a move `L -> L A` of a reduced-rank level's loadings
may use and keep its pattern: `m >= q`, and every effect loading on dimension
`m` loads on `q` too. The triangle allows its whole lower triangle; a pattern
of blocks, each block's. The allowed pairs are closed under products, so
`exp(E)` of a matrix on them stays on them.
"""
function _laplace_loading_allowed(level::CTSEMLaplaceLevel)
    r = level.rank
    rows, cols = _laplace_loading_entries(level)
    has = falses(nrandomeffects(level), r)
    for t in eachindex(rows)
        has[rows[t], cols[t]] = true
    end
    allowed = falses(r, r)
    for q in 1:r, m in q:r
        allowed[m, q] = all(p -> !has[p, m] || has[p, q], axes(has, 1))
    end
    return allowed
end

"""Number of model parameters this level moves."""
nrandomeffects(level::CTSEMLaplaceLevel) = length(level.re_index)

"""
Dimensions this level's latent block spans.

The same as `nrandomeffects` for a level whose root is its covariance's factor
(`_laplace_full_root`), less the effects the filter integrates, and the rank
plus the own variances for another, and keeping the two apart is the whole of
what makes a reduced level cheap. They were one number until a rank could differ from an effect
count, and every site that used it meant one or the other: `re_index[p]` is
indexed by the parameter count, `u[offset + q]` by the block dimension. A site
that takes the wrong one still runs and still returns a number.
"""
nlatent(level::CTSEMLaplaceLevel) = _laplace_full_root(level) ?
    nrandomeffects(level) - count(level.hybrid) : level.rank + nunique(level)

"""
Number of this level's effects with an own variance (`unique_index`) that the
level itself carries: one column of its root each. An own variance the filter
integrates (`hybrid`) is not counted -- it has no column here.
"""
nunique(level::CTSEMLaplaceLevel) = count(p -> _laplace_own(level, p),
    eachindex(level.unique_index))

"""Whether effect `p`'s own variance is a column of the level's root."""
@inline _laplace_own(level::CTSEMLaplaceLevel, p::Integer) =
    level.unique_index[p] > 0 && (isempty(level.hybrid) || !level.hybrid[p])

"""
    CTSEMLaplaceTI(subject, position, mu, sigma, affine)

Missing TI predictor values integrated by their subject's unit
(R's `tipredMissing = 'integrate'`), one entry per missing cell. Cell
`c`'s value is `mu[c] + sigma[c] * w`, `w` a standard normal coordinate of
subject `subject[c]`'s own block (the subject level's, after the level's own
coordinates), and is written to `position[c]` of the subject's shifted values
(`_laplace_ti_shift!`), the place its `TIMissingRecipe` reads. A position is
shared by every subject missing the same predictor and past the free
parameters and stated values, where nothing else reads it. `mu` and `sigma`
are the imputation regression's, data rather than parameters, so the map from
`w` to the value moves with no parameter. `affine[c]` says the predictor's
effects all enter means through affine transforms, so a unit stays a concave
quadratic in it (`_laplace_unit_quadratic`).
"""
struct CTSEMLaplaceTI
    subject::Vector{Int}
    position::Vector{Int}
    mu::Vector{Float64}
    sigma::Vector{Float64}
    affine::Vector{Bool}
    function CTSEMLaplaceTI(subject, position, mu, sigma, affine)
        n = length(subject)
        (length(position) == length(mu) == length(sigma) == length(affine) == n) ||
            throw(DimensionMismatch("one position, mean, sd and affine flag per missing TI cell"))
        all(s -> isfinite(s) && s > 0, sigma) || throw(ArgumentError(
            "a missing TI predictor value's sd must be positive and finite"))
        all(isfinite, mu) || throw(ArgumentError(
            "a missing TI predictor value's mean must be finite"))
        return new(Vector{Int}(collect(subject)), Vector{Int}(collect(position)),
            Vector{Float64}(collect(mu)), Vector{Float64}(collect(sigma)),
            Vector{Bool}(collect(affine)))
    end
end
CTSEMLaplaceTI() = CTSEMLaplaceTI(Int[], Int[], Float64[], Float64[], Bool[])

"""Whether any unit integrates a missing TI predictor value."""
_laplace_has_ti(spec) = !isempty(spec.ti.subject)

"""
    _laplace_refuse_ti(laplace, what)

Refuse a route that does not integrate missing TI predictor values with a
unit's coordinates (`CTSEMLaplaceTI`): the joint samplers and SAEM draw a
unit's effects through its levels' roots alone. A sample takes the values as
parameters instead (R's `.ctJuliaTIMissingSampled()`).
"""
function _laplace_refuse_ti(laplace, what::AbstractString)
    _laplace_has_ti(laplace.spec) && throw(ArgumentError(string(what,
        " does not take missing TI predictor values integrated by the units; ",
        "sample them as parameters instead")))
    return nothing
end

"""
    CTSEMMemberLayout

Where one member of a unit sits in the unit's coordinates `u`: the start of
each level's block for it (`level[l]`, zero-based, indexed as `offsets[l]`, so
the layout reads as the vector of level offsets it extends), and the missing
TI predictor values its own block integrates (`CTSEMLaplaceTI`): coordinates
`ti_start + 1 : ti_start + n`, the cells' positions in its shifted values,
means, sds and whether each enters means affinely. Every map between `u` and a member's values takes the layout
(`_laplace_member_values!`, `_laplace_loading_chain!`), so it reaches every
reader that maps through them.
"""
struct CTSEMMemberLayout <: AbstractVector{Int}
    level::Vector{Int}
    ti_start::Int
    ti_pos::Vector{Int}
    ti_mu::Vector{Float64}
    ti_sigma::Vector{Float64}
    ti_affine::Vector{Bool}
end
CTSEMMemberLayout(level::Vector{Int}) =
    CTSEMMemberLayout(level, 0, Int[], Float64[], Float64[], Bool[])
Base.size(o::CTSEMMemberLayout) = size(o.level)
Base.IndexStyle(::Type{CTSEMMemberLayout}) = IndexLinear()
Base.@propagate_inbounds Base.getindex(o::CTSEMMemberLayout, l::Int) = o.level[l]
Base.@propagate_inbounds Base.setindex!(o::CTSEMMemberLayout, v, l::Int) =
    (o.level[l] = v)

"""
    _laplace_unit_quadratic(laplace, U)

Whether unit `U`'s inner problem is a concave quadratic (the objective's
`quadratic`, of its effects), with every missing TI value it integrates
entering means affinely too. A unit without such values is as the objective
says.
"""
function _laplace_unit_quadratic(laplace, U::Integer)
    laplace.quadratic || return false
    for lay in laplace.units.offsets[U]
        all(lay.ti_affine) || return false
    end
    return true
end

"""How many missing TI predictor values a member's own block integrates."""
@inline _laplace_nti(o::CTSEMMemberLayout) = length(o.ti_pos)
@inline _laplace_nti(o::AbstractVector) = 0

"""
    CTSEMLaplaceSpec(levels)

The whole hierarchy: one `CTSEMLaplaceLevel` per level, innermost first.

A single-level spec is the ordinary subject-random-effects case and is what the
four-vector constructor below builds.
"""
struct CTSEMLaplaceSpec
    levels::Vector{CTSEMLaplaceLevel}
    # Missing TI predictor values each subject's unit integrates
    # (`CTSEMLaplaceTI`); empty for every other model.
    ti::CTSEMLaplaceTI
end
CTSEMLaplaceSpec(levels::Vector{CTSEMLaplaceLevel}) =
    CTSEMLaplaceSpec(levels, CTSEMLaplaceTI())

"""Single-level convenience form: subject-level effects, one group per subject."""
function CTSEMLaplaceSpec(re_index, sd_index, cor_index, sd_scale,
    nsubjects::Integer=0; covmatcode::Integer=_CTSEM_COVMATCODE)
    group = collect(1:Int(nsubjects))
    return CTSEMLaplaceSpec([CTSEMLaplaceLevel(re_index, sd_index, cor_index,
        sd_scale, group, Int(nsubjects); covmatcode=covmatcode)])
end

"""Total number of random effects across every level, per subject."""
nrandomeffects(spec::CTSEMLaplaceSpec) = sum(nrandomeffects(l) for l in spec.levels; init=0)

nlevels(spec::CTSEMLaplaceSpec) = length(spec.levels)

"""Total latent dimensions across every level, per subject."""
nlatent(spec::CTSEMLaplaceSpec) = sum(nlatent(l) for l in spec.levels; init=0)

"""True when every level's root is square -- its covariance's factor
(`_laplace_full_root`), and no block the filter integrates (`_laplace_block`),
whose root keeps only its leading columns: what `L \\ dL` needs to mean
anything."""
_laplace_square_roots(spec::CTSEMLaplaceSpec) =
    all(l -> _laplace_full_root(l) && !_laplace_block(l), spec.levels)

"""
    CTSEMLaplaceBlock(offset, size, members, level, ancestors)

One block of a unit's latent vector: where it sits, how big it is, which
members of the unit own it, which level it belongs to, and which blocks sit
above it in the hierarchy.

`ancestors` is what makes the curvature's sparsity usable. Two blocks couple
only if some member depends on both, and with strict nesting that happens only
when one contains the other -- so a block's nonzero couplings are exactly its
ancestors, and the elimination that exploits this produces no fill-in at all.
"""
struct CTSEMLaplaceBlock
    offset::Int
    size::Int
    members::Vector{Int}
    level::Int
    ancestors::Vector{Int}
end

"""
Another maximum of one block of a nested unit, given the rest of the unit at
its mode: block `b`'s subtree (the block and the blocks beneath it) at
coordinates `y`, laid out as `_laplace_subtree` lays them. A nested unit's
blocks combine their own maxima (`_laplace_block_sum`), so a person's other
maximum is that person's, not a maximum of the whole study.
"""
struct CTSEMBlockMode
    b::Int
    y::Vector{Float64}
end

"""
    CTSEMLaplaceUnits

How the integral factorises.

# Nesting is required, and is not an oversight

The hierarchy must be strictly nested: every group at an inner level belongs to
exactly one group at each outer level. Crossed designs -- subjects seen by
several raters, pupils in both a class and a neighbourhood that cut across each
other -- cannot be expressed here.

That is a consequence of what makes this fast rather than a missing feature. A
unit's curvature couples two blocks only when some member depends on both, and
with strict nesting that happens exactly when one block contains the other. The
sparsity pattern is then a *tree*, eliminating innermost-first produces no
fill-in, and the cost is `sum_b k_b^3` instead of `dim(u)^3` -- linear rather
than cubic in the members of a group. Crossing two levels puts a cycle in that
graph: the elimination fills in, the tree recursion in `quadrature.jl` no longer
enumerates the integral correctly, and the per-unit factorisation stops being
the right decomposition at all.

Supporting crossed effects means a different factorisation, not a relaxed check
here. Until then, the R side refuses such a model rather than silently treating
one grouping as nested inside the other.

Subjects sharing an outer random effect cannot be integrated separately: the
effect couples them. The *unit* is therefore the group at the outermost level
-- a study, when subjects are nested in studies -- and the latent vector `u` a
unit integrates over stacks one block per (level, group) it contains: the
study's own effects, and each of its subjects' effects.

With one level this degenerates to one subject per unit and `u == z`, which is
exactly the two-level-free case and costs nothing extra.

  * `members[U]`: subject indices in unit `U`.
  * `offsets[U][m][l]`: where level `l`'s block for `members[U][m]` starts in
    `u`, zero-based. Members of the same study share the study-level offset,
    which is precisely how the coupling is expressed. `offsets[U][m]` is the
    member's `CTSEMMemberLayout`, which also places the missing TI predictor
    values its own block integrates: after the subject level's coordinates in
    that block, which is then `nlatent(level) + n` wide.
  * `dims[U]`: length of `u` for unit `U`.
"""
struct CTSEMLaplaceUnits
    members::Vector{Vector{Int}}
    offsets::Vector{Vector{CTSEMMemberLayout}}
    dims::Vector{Int}
    # The blocks of `u`, and which members each one belongs to. A subject block
    # belongs to one member; a study block to every member of the study. This
    # is what makes the curvature sparse and, more importantly, what makes
    # *forming* it cheap -- see `_laplace_unit_curvature`.
    #
    # Each entry is `(offset, size, member positions)`, positions indexing into
    # `members[U]`.
    blocks::Vector{Vector{CTSEMLaplaceBlock}}
    # The coordinates of `u` that can reach unit `U`'s data, and the rest
    # (`inactive`), both sorted. A coordinate is inactive when every effect its
    # column of the root loads on is inert for the block's group -- it moves
    # only cells of manifests the group never observes (`inert` in
    # `_laplace_build_units`). Nothing in the likelihood depends on it, so its
    # curvature row is exactly the prior's, its mode exactly 0, and every sweep
    # along it exactly zero: `_laplace_unit_curvature` and
    # `_laplace_seeded_unit_gradient!` skip it, and nothing else changes --
    # the layout of `u`, the modes and what is reported stay as they were.
    active::Vector{Vector{Int}}
    inactive::Vector{Vector{Int}}
end

"""Units with every coordinate active: the layout before inert effects were
known, and what a spec without them builds."""
CTSEMLaplaceUnits(members, offsets, dims, blocks) = CTSEMLaplaceUnits(members,
    offsets, dims, blocks, [collect(1:d) for d in dims], [Int[] for _ in dims])

"""
    _laplace_root_pattern(level)

Which entries of the level's root (`_laplace_popchol`), effects by
coordinates, can be other than zero: a loading where the level states one, an
own variance's column its one effect; and for a covariance's Cholesky factor
(`_laplace_full_root`), the effects from the column's own on in the root's
order, less those a patterned covariance leaves at zero (the factor's fill-in
included).
"""
function _laplace_root_pattern(level::CTSEMLaplaceLevel)
    k = nrandomeffects(level)
    r = nlatent(level)
    out = fill(false, k, r)
    rows, cols = isreducedrank(level) ? _laplace_loading_entries(level) : (Int[], Int[])
    if !_laplace_full_root(level)
        for t in eachindex(rows)
            out[rows[t], cols[t]] = true
        end
        column = level.rank
        for p in eachindex(level.unique_index)
            _laplace_own(level, p) || continue
            column += 1
            out[p, column] = true
        end
        return out
    end
    order = _laplace_block(level) ? _laplace_block_order(level) : collect(1:k)
    C = fill(isempty(level.load_row), k, k)
    if !isempty(level.load_row)
        for a in eachindex(rows), b in eachindex(rows)
            cols[a] == cols[b] && (C[rows[a], rows[b]] = true)
        end
        C = C[order, order]
        for q in 1:k
            C[q, q] = true
            for j in (q + 1):k, i in (q + 1):k
                C[i, q] && C[j, q] && (C[i, j] = true)
            end
        end
    end
    for q in 1:r, t in q:k
        C[t, q] && (out[order[t], q] = true)
    end
    return out
end

"""
    _laplace_coordinate_inert(pattern, q, inert)

Whether coordinate `q` of a level's block loads only on effects in `inert`
(sorted effect indices), by the level's root `pattern`
(`_laplace_root_pattern`).
"""
function _laplace_coordinate_inert(pattern::AbstractMatrix{Bool}, q::Integer,
    inert::AbstractVector{Int})
    isempty(inert) && return false
    return all(p -> !pattern[p, q] || insorted(p, inert), axes(pattern, 1))
end

"""
    _laplace_build_units(spec, nsubjects)

Group subjects into integration units and lay out each unit's latent vector.

Strict nesting is assumed and checked by the R side; here the outermost level's
grouping simply defines the units, and every inner level's groups are placed
inside whichever unit its subjects fall in.

`inert`, when given, holds per level and per group the effects (sorted indices
into the level's `re_index`) that cannot reach that group's data, which the R
side reads off the model and the data: an effect whose every cell is a
measurement cell of a manifest none of the group's subjects observes. It
decides which coordinates are inactive (`CTSEMLaplaceUnits`).
"""
function _laplace_build_units(spec::CTSEMLaplaceSpec, nsubjects::Integer;
    inert::Union{Nothing,Vector{Vector{Vector{Int}}}}=nothing)
    levels = spec.levels
    nlev = length(levels)
    ti = spec.ti
    cells = _laplace_ti_cells(ti, nsubjects)
    if !isempty(ti.subject)
        # A subject's missing values join its own block, the subject level's,
        # which an R spec with such values always has, empty or not.
        (nlev > 0 && levels[1].ngroups == nsubjects && allunique(levels[1].group)) ||
            throw(ArgumentError("missing TI predictor values integrated by their " *
                "subject's unit need a subject level, one group per subject, innermost"))
    end
    if nlev == 0 || nsubjects == 0
        return CTSEMLaplaceUnits([[i] for i in 1:nsubjects],
            [[CTSEMMemberLayout(Int[])] for _ in 1:nsubjects], zeros(Int, nsubjects),
            [CTSEMLaplaceBlock[] for _ in 1:nsubjects])
    end
    outer = levels[end]
    nunits = outer.ngroups
    members = [Int[] for _ in 1:nunits]
    for i in 1:nsubjects
        push!(members[outer.group[i]], i)
    end
    offsets = Vector{Vector{CTSEMMemberLayout}}(undef, nunits)
    dims = zeros(Int, nunits)
    inactive = [Int[] for _ in 1:nunits]
    patterns = inert === nothing ? Matrix{Bool}[] : [_laplace_root_pattern(lv) for lv in levels]
    for U in 1:nunits
        cursor = 0
        seen = Dict{Tuple{Int,Int},Int}()
        offsets[U] = Vector{CTSEMMemberLayout}(undef, length(members[U]))
        for (m, i) in enumerate(members[U])
            lev = zeros(Int, nlev)
            tistart = 0
            for l in 1:nlev
                # Latent dimensions, not parameters: this is how wide the
                # block is in `u`.
                k = nlatent(levels[l])
                key = (l, levels[l].group[i])
                slot = get(seen, key, -1)
                if slot < 0
                    slot = cursor
                    seen[key] = slot
                    cursor += k
                    if inert !== nothing
                        groupinert = inert[l][levels[l].group[i]]
                        for q in 1:k
                            _laplace_coordinate_inert(patterns[l], q, groupinert) &&
                                push!(inactive[U], slot + q)
                        end
                    end
                    # The subject's missing TI values, at the end of its own
                    # block: always active, since each is read by its
                    # predictor's effects on this subject alone.
                    if l == 1
                        tistart = cursor
                        cursor += length(cells[i])
                    end
                end
                lev[l] = slot
            end
            c = cells[i]
            offsets[U][m] = isempty(c) ? CTSEMMemberLayout(lev) :
                CTSEMMemberLayout(lev, tistart, ti.position[c], ti.mu[c], ti.sigma[c],
                    ti.affine[c])
        end
        dims[U] = cursor
        sort!(inactive[U])
    end
    active = [setdiff(1:dims[U], inactive[U]) for U in 1:nunits]

    # Invert the offset map: which member positions share each block.
    blocks = Vector{Vector{CTSEMLaplaceBlock}}(undef, nunits)
    for U in 1:nunits
        owners = Dict{Int,Vector{Int}}()
        sizes = Dict{Int,Int}()
        blocklevel = Dict{Int,Int}()
        for (m, i) in enumerate(members[U])
            for l in 1:nlev
                # The subject level's block is wider by the subject's missing
                # TI values (`CTSEMMemberLayout`).
                k = nlatent(levels[l]) + (l == 1 ? _laplace_nti(offsets[U][m]) : 0)
                k == 0 && continue
                off = offsets[U][m][l]
                push!(get!(owners, off, Int[]), m)
                sizes[off] = k
                blocklevel[off] = l
            end
        end
        # Innermost level first. The elimination below depends on that order:
        # a block is eliminated only once every block beneath it has been, which
        # is what keeps the factorization free of fill-in.
        ordered = sort(collect(keys(owners)); by = off -> (blocklevel[off], off))
        position = Dict(off => t for (t, off) in enumerate(ordered))
        blocks[U] = CTSEMLaplaceBlock[]
        for off in ordered
            members_here = sort(unique(owners[off]))
            l = blocklevel[off]
            # Ancestors: the blocks this one's members share at every outer
            # level. Strict nesting makes them the same for every member, so
            # reading them off the first is enough.
            m = members_here[1]
            ancestors = Int[]
            for outer in (l + 1):nlev
                nlatent(levels[outer]) == 0 && continue
                push!(ancestors, position[offsets[U][m][outer]])
            end
            push!(blocks[U], CTSEMLaplaceBlock(off, sizes[off], members_here, l,
                ancestors))
        end
    end
    return CTSEMLaplaceUnits(members, offsets, dims, blocks, active, inactive)
end

"""
    _laplace_ti_cells(ti, nsubjects)

Each subject's missing TI cells (`CTSEMLaplaceTI`), as indices into its
vectors, in cell order.
"""
function _laplace_ti_cells(ti::CTSEMLaplaceTI, nsubjects::Integer)
    cells = [Int[] for _ in 1:nsubjects]
    for (c, i) in enumerate(ti.subject)
        1 <= i <= nsubjects || throw(ArgumentError(
            "a missing TI cell names subject $i, outside the objective's $nsubjects"))
        push!(cells[i], c)
    end
    return cells
end

"""
Whether units skip their inactive coordinates (`CTSEMLaplaceUnits`). On; off
evaluates every coordinate, which gives the same objective and gradient at more
cost and is there to show that it does. `ctsem_set_laplace_prune!` sets it.
"""
const _LAPLACE_PRUNE = Ref(true)

export ctsem_set_laplace_prune!
"""Set whether Laplace units skip coordinates that cannot reach their data."""
ctsem_set_laplace_prune!(on::Bool) = (_LAPLACE_PRUNE[] = on)

"""
A unit's curvature columns as the pass that formed them left them
(`_tan_laplace_columns!`), for the gradient's explicit trace terms, which read
the same columns (`_laplace_seeded_unit_gradient!`): `H[r, c, m]` is member
`m`'s gradient at its `r`th effect position (`pos`) differentiated along its
`c`th coordinate, its levels' dimensions in turn (`coff[l] + q`), and `filled`
says which were formed. They are the columns at `values`, `base` (the unit's
coordinates), the hybrid `mode` and the members' `rows` of data, and are read
only there: a pass at another point starts them afresh. `lock` serialises that
start: a nested unit's blocks of one level are passes run at once
(`_laplace_by_level`), each writing its own members' columns.
"""
mutable struct CTSEMUnitColumns
    values::Vector{Float64}
    base::Vector{Float64}
    mode::Int
    rows::Int
    H::Array{Float64,3}
    filled::Matrix{Bool}
    pos::Vector{Int}
    coff::Vector{Int}
    lock::ReentrantLock
end
CTSEMUnitColumns() = CTSEMUnitColumns(Float64[], Float64[], typemin(Int), -1,
    zeros(Float64, 0, 0, 0), fill(false, 0, 0), Int[], Int[], ReentrantLock())

"""
A unit's exact curvature at its anchor, the first matrix of its anchored
solves (`_laplace_newton_unit_mode`'s `warm`): `anchor`, at the coordinates
`anchor_at` (empty: none), and `last`, the curvature the unit's last solve
ended on, at `last_at`, which becomes the anchor's when the anchors move to
that solve's modes (`_laplace_anchor_curvatures!`). A nested unit of several
members keeps its members' shares instead (`anchor_elems`, `last_elems`:
`_LaplacePSR1`'s `E`), never the `d x d` matrix.
"""
mutable struct CTSEMUnitCurvature
    anchor::Matrix{Float64}
    anchor_at::Vector{Float64}
    last::Matrix{Float64}
    last_at::Vector{Float64}
    anchor_elems::Vector{Float64}
    last_elems::Vector{Float64}
end
CTSEMUnitCurvature() = CTSEMUnitCurvature(Matrix{Float64}(undef, 0, 0), Float64[],
    Matrix{Float64}(undef, 0, 0), Float64[], Float64[], Float64[])

"""
    CTSEMLaplaceObjective(objective, spec; inner_maxiter, inner_tol)

A `CTSEMObjective` plus the hierarchy to integrate out of it.

The inner modes are retained between calls, but they do not start the next
evaluation's Newton solve: that starts at the origin, so the value is a
function of theta alone. See `_laplace_solve_unit_mode!`, and
`ctsem_set_warm_start!` to retain them as starts and measure what that costs.
"""
mutable struct CTSEMLaplaceObjective{O} <: CTSEMOptimisable
    objective::O
    spec::CTSEMLaplaceSpec
    units::CTSEMLaplaceUnits
    # One mode vector per unit; ragged, because units differ in size whenever
    # studies do.
    modes::Vector{Vector{Float64}}
    inner_maxiter::Int
    inner_tol::Float64
    # Adjoint workspaces: one dictionary per chunk of the unit loop, each
    # mapping a scalar type to its workspace. The engine's own cache lives on
    # the CTSEMObjective and holds one type at a time, which would thrash badly
    # here -- an exact outer gradient uses Float64 and two nested dual types
    # within a single evaluation.
    #
    # A dictionary *per chunk* rather than one shared dictionary keyed by chunk:
    # the workspaces were already private, but the container was not, and
    # concurrent inserts into one `Dict` corrupt it. Julia catches that
    # ("Multiple concurrent writes to Dict detected!") rather than silently
    # returning wrong numbers, which is how this was found.
    workspaces::Vector{Dict{Any,Any}}
    # Per unit, filled by the last evaluation; see `ctsem_laplace_diagnostics`.
    inner_iterations::Vector{Int}
    inner_gradient::Vector{Float64}
    inner_converged::Vector{Bool}
    hessian_repaired::Vector{Bool}
    # Repair *at the reported mode*, as distinct from `hessian_repaired`, which
    # is true if any Newton iterate needed shifting on the way there. Those mean
    # different things and only one of them is a reason to doubt the answer:
    # Newton away from a mode routinely passes through a point where the
    # curvature is not negative definite, and on a 40-subject model at the
    # generating parameters that happened for twelve subjects while every one of
    # their final curvatures was fine.
    mode_repaired::Vector{Bool}
    # Whether the prior floor bound for this unit at the last evaluation; see
    # `_laplace_prior_floor_logdet`. Not a fault -- a legitimately wide
    # posterior is floored too -- but the reported term is a bound rather than
    # the Laplace value there, and nothing else says so.
    logdet_floored::Vector{Bool}
    # The parameter vector of the last evaluation, so that report-time
    # diagnostics (`ctsem_laplace_conditioning`) describe the same point the
    # modes and flags above do. A copy the evaluation already made; nothing is
    # computed from it per evaluation.
    last_values::Vector{Float64}
    # The prior floor this objective evaluates under, `:logdet_floor` or `:quadrature`,
    # and the soft-direction quadrature's hand-off band; see `ctsem_set_soft_directions!`. On
    # the objective rather than the session, so that no fit changes how
    # another evaluates.
    soft_directions::Symbol
    soft_blend_lo::Float64
    soft_blend_hi::Float64
    # The gap between the two smallest eigenvalues over which the rule hands
    # off to the logdet floor as they close (`_laplace_soft_pair_weight`).
    soft_pair_lo::Float64
    soft_pair_hi::Float64
    # Units the soft-direction quadrature flagged at the last evaluation.
    soft_quadrature_units::Int
    # Whether every unit's inner problem is a concave quadratic: Gaussian
    # indicators, a linear model, and every effect entering a mean vector
    # through the affine transform (R's `.ctJuliaLaplaceQuadratic()`). Then it
    # has one maximum, Newton from the origin finds it, and the mode probes,
    # which look for another, are skipped (`_laplace_solve_unit_mode!`).
    quadratic::Bool
    # The Laplace term where the filter integrates deviations: `:twostep`,
    # their exact integral given the coordinates, or `:onestep`, Laplace over
    # both together (`ctsem_set_hybrid_term!`). On the objective, so a one-step
    # comparison does not change how any other objective evaluates.
    hybrid_term::Symbol
    # Per level, which effects enter every unit's inner problem as that test's
    # mean effects (R's `.ctJuliaLaplaceAffine()`), where the test holds for
    # some effects and not all; empty otherwise. Given the other effects, a
    # unit is concave in these, so the probes search only the span the others
    # move (`_laplace_probe_span`).
    affine::Vector{Vector{Bool}}
    # Per level and group, the effects that cannot reach the group's data
    # (`_laplace_build_units`'s `inert`); empty where none are known.
    inert::Vector{Vector{Vector{Int}}}
    # Per unit, modes its inner solve also starts Newton from
    # (`_laplace_known_modes`): those a fit's line search or finish saw where
    # the unit's term jumped, kept so the solve reaches the better mode at
    # every point rather than only where a probe happens to. Fixed outside an
    # optimisation, so its value is a function of theta alone there; within
    # one, a mode the run finds joins (`_ctsem_take_jump_modes!`,
    # `_ctsem_take_search_modes!`), and the run reports it for the caller to
    # keep with the specification (`CTSEMFoundModes`).
    known::Vector{Vector{Vector{Float64}}}
    # Within an optimisation, each unit's mode at the last accepted point, which
    # every evaluation's solve then starts from instead of searching
    # (`_laplace_solve_unit_mode!`, `_ctsem_anchor_start!`); empty outside one.
    anchors::Vector{Vector{Float64}}
    # Per unit, its other maxima at the last evaluation, beside `modes`, which
    # holds the one of largest term; empty for a unit with one. A unit with
    # more is scored by the sum over them (`_laplace_mode_sum`). Rebound per
    # unit, never written in place.
    alt_modes::Vector{Vector{Vector{Float64}}}
    # Within an optimisation, each unit's other maxima at the last accepted
    # point, each followed from there as `anchors` follows its mode
    # (`_laplace_follow_modes`); empty outside one.
    alt_anchors::Vector{Vector{Vector{Float64}}}
    # Per nested unit, its blocks' other maxima given the rest of the unit at
    # its mode (`CTSEMBlockMode`, `_laplace_block_sum`), and within an
    # optimisation those at the last accepted point, which each evaluation
    # follows from (empty outside one). Rebound per unit, never written in
    # place.
    block_modes::Vector{Vector{CTSEMBlockMode}}
    block_anchors::Vector{Vector{CTSEMBlockMode}}
    # Per unit, the parameters (extended) its `modes` were solved at, and
    # within an optimisation those its anchors were, from which a maximum
    # Newton loses over a long step is followed again (`_laplace_follow_one`).
    # Shared by the units solved at one point; `anchor_values` is empty
    # outside an optimisation.
    mode_values::Vector{Vector{Float64}}
    anchor_values::Vector{Vector{Float64}}
    # Per unit, the curvature columns its last curvature pass formed, which
    # the gradient reads where they are the mode's (`CTSEMUnitColumns`).
    columns::Vector{CTSEMUnitColumns}
    # Per unit, the exact curvature at its anchor, which its anchored solves
    # step on first (`CTSEMUnitCurvature`).
    curvatures::Vector{CTSEMUnitCurvature}
    # How many random starts each unit's search also takes at the evaluation
    # under way, and the stream they are drawn from, the point's own
    # (`_laplace_random_starts`): set by a run's search where it stops
    # (`_ctsem_anchor_compare`) and 0 otherwise, so a value outside one is a
    # function of theta that no draw enters.
    random_starts::Int
    random_stream::UInt64
end

# `soft_blend_lo = 0.2` and `soft_blend_hi = 0.7` are measured, not derived: see the
# provenance paragraph at the soft-direction quadrature's section further down.
function CTSEMLaplaceObjective(objective::CTSEMObjective, spec::CTSEMLaplaceSpec;
    inner_maxiter::Integer=_LAPLACE_INNER_MAXITER[], inner_tol::Real=1e-10,
    soft_directions=:logdet_floor, soft_blend_lo::Real=0.2, soft_blend_hi::Real=0.7,
    soft_pair_lo::Real=_LAPLACE_SOFT_PAIR_LO, soft_pair_hi::Real=_LAPLACE_SOFT_PAIR_HI,
    inert::Union{Nothing,Vector{Vector{Vector{Int}}}}=nothing, quadratic::Bool=false,
    hybrid_term=:twostep, affine::Vector{Vector{Bool}}=Vector{Bool}[],
    known::Vector{Vector{Vector{Float64}}}=Vector{Vector{Float64}}[])
    Symbol(soft_directions) in (:logdet_floor, :quadrature) ||
        throw(ArgumentError("soft_directions must be :quadrature or :logdet_floor"))
    0 < soft_blend_lo < soft_blend_hi || throw(ArgumentError("the gate needs 0 < lo < hi"))
    0 <= soft_pair_lo < soft_pair_hi ||
        throw(ArgumentError("the pair hand-off needs 0 <= lo < hi"))
    Symbol(hybrid_term) in (:twostep, :onestep) ||
        throw(ArgumentError("the hybrid term is :twostep or :onestep"))
    nsubjects = length(objective.subject_objectives)
    units = _laplace_build_units(spec, nsubjects; inert=inert)
    nunits = length(units.members)
    return CTSEMLaplaceObjective{typeof(objective)}(objective, spec, units,
        [zeros(Float64, units.dims[U]) for U in 1:nunits],
        Int(inner_maxiter), Float64(inner_tol), [Dict{Any,Any}()],
        zeros(Int, nunits), zeros(Float64, nunits), falses(nunits), falses(nunits),
        falses(nunits), falses(nunits), Float64[], Symbol(soft_directions), Float64(soft_blend_lo),
        Float64(soft_blend_hi), Float64(soft_pair_lo), Float64(soft_pair_hi), 0, quadratic,
        Symbol(hybrid_term), affine,
        inert === nothing ? Vector{Vector{Int}}[] : inert,
        isempty(known) ? [Vector{Float64}[] for _ in 1:nunits] : known,
        Vector{Float64}[], [Vector{Float64}[] for _ in 1:nunits],
        Vector{Vector{Float64}}[], [CTSEMBlockMode[] for _ in 1:nunits],
        Vector{CTSEMBlockMode}[], [Float64[] for _ in 1:nunits], Vector{Float64}[],
        [CTSEMUnitColumns() for _ in 1:nunits],
        [CTSEMUnitCurvature() for _ in 1:nunits], 0, UInt64(0))
end

"""
Whether an anchored mode solve steps first on the exact curvature at its
anchor (`_laplace_newton_unit_mode`'s `warm`, `CTSEMUnitCurvature`), forming
one only where a step shows that matrix no longer describes the unit, and at
the end. On; off forms the exact curvature at the start first, the same mode
at one curvature more a unit. `ctsem_set_warm_curvature!` sets it.
"""
const _LAPLACE_WARM_CURVATURE = Ref(true)

export ctsem_set_warm_curvature!
"""Set whether an anchored mode solve starts on the curvature at its anchor."""
ctsem_set_warm_curvature!(on::Bool) = (_LAPLACE_WARM_CURVATURE[] = on)

"""Forget every unit's curvature at its anchor: a search follows, or a hold,
whose values are the parameters' alone given what it holds."""
function _laplace_forget_curvatures!(laplace::CTSEMLaplaceObjective)
    for c in laplace.curvatures
        resize!(c.anchor_at, 0)
        resize!(c.last_at, 0)
    end
    return nothing
end

"""
The exact curvature unit `U`'s solve ended on (`final`, its mode in
`laplace.modes[U]`), kept for the anchors to take (`_laplace_anchor_curvatures!`):
a unit with one maximum, the units an anchored solve starts on a kept matrix
(`_laplace_newton_unit_mode`); dense where the unit is held dense
(`_laplace_dense_unit`), its members' shares otherwise (`_LaplacePSR1`). Before the primal reads `final`,
which shifts a curvature it repairs in place.
"""
function _laplace_keep_final!(laplace::CTSEMLaplaceObjective, U::Integer, final)
    _LAPLACE_WARM_CURVATURE[] || return nothing
    c = laplace.curvatures[U]
    d = laplace.units.dims[U]
    if final === nothing || d == 0 || !isempty(laplace.alt_modes[U]) ||
            !isempty(laplace.block_modes[U])
        resize!(c.last_at, 0)
        return nothing
    end
    blocks = laplace.units.blocks[U]
    if _laplace_dense_unit(laplace, U)
        size(c.last) == (d, d) || (c.last = Matrix{Float64}(undef, d, d))
        _laplace_dense_of!(c.last, final, blocks)
    else
        P = _laplace_psr1_init!(_laplace_psr1(laplace, U, blocks), final, blocks)
        resize!(c.last_elems, length(P.E))
        copyto!(c.last_elems, P.E)
    end
    resize!(c.last_at, d)
    copyto!(c.last_at, laplace.modes[U])
    return nothing
end

"""
    _laplace_mode_curvatures(laplace)

Per unit, the exact curvature its last solve ended on, copied and kept as an
anchor's is (`CTSEMUnitCurvature`): for solves that start from that solve's
modes at parameters a differencing step away, the points of a Hessian's
columns (`_laplace_hessian_columns`) and of its products with vectors
(`CTSEMLaplaceHVP`), which put these in the objective's place while they run.
Such a solve steps first on the matrix kept at its start and forms the exact
one where its steps end, as an anchored solve does
(`_laplace_newton_unit_mode`'s `warm`), where it formed one at its start as
well. Empty for a unit whose solve kept none (`_laplace_keep_final!`): one
with other maxima, or whose solve ended on a repaired curvature.

Why. On the affect pilot (1,321 persons of 46 effects, dev1, 10 threads) the
two points of a Hessian column spent 54% of their time in exact curvatures,
three a unit at each point: at the start of its solve, where it ended, and
for the search past a fold (`_laplace_mode_curvature`). The term reads the
second.
"""
function _laplace_mode_curvatures(laplace::CTSEMLaplaceObjective)
    out = Vector{CTSEMUnitCurvature}(undef, length(laplace.curvatures))
    for U in eachindex(out)
        c = laplace.curvatures[U]
        out[U] = (_LAPLACE_WARM_CURVATURE[] && !isempty(c.last_at) &&
                c.last_at == laplace.modes[U]) ?
            CTSEMUnitCurvature(copy(c.last), copy(c.last_at),
                Matrix{Float64}(undef, 0, 0), Float64[], copy(c.last_elems), Float64[]) :
            CTSEMUnitCurvature()
    end
    return out
end

"""
Each unit's curvature at its anchor, after the anchors moved to the modes the
last evaluation left (`_ctsem_anchor_here!`, `_ctsem_anchor_start!`): the
curvature that evaluation's solve ended on where the anchor is its mode, and
none where the anchor is another point. So an anchored solve's first matrix
is the anchor's own, and the value at given parameters is the same whatever
was evaluated between the anchors' moves.
"""
function _laplace_anchor_curvatures!(laplace::CTSEMLaplaceObjective)
    for U in eachindex(laplace.curvatures)
        c = laplace.curvatures[U]
        a = U <= length(laplace.anchors) ? laplace.anchors[U] : Float64[]
        if !isempty(a) && c.last_at == a
            c.anchor, c.last = c.last, c.anchor
            c.anchor_elems, c.last_elems = c.last_elems, c.anchor_elems
            c.anchor_at, c.last_at = c.last_at, c.anchor_at
            resize!(c.last_at, 0)
        elseif c.anchor_at != a
            resize!(c.anchor_at, 0)
        end
    end
    return nothing
end

"""
Whether the gradient's explicit trace terms read the curvature columns the
value's pass formed at the mode (`CTSEMUnitColumns`). On; off sweeps them again
(`_laplace_seeded_unit_gradient!`), the same numbers at a sweep for every four
dimensions of a level, and is there to show that they are.
`ctsem_set_kept_columns!` sets it.
"""
const _LAPLACE_KEEP_COLUMNS = Ref(true)

export ctsem_set_kept_columns!
"""Set whether a Laplace gradient reads the curvature columns its value formed."""
ctsem_set_kept_columns!(on::Bool) = (_LAPLACE_KEEP_COLUMNS[] = on)

"""The rows of data unit `U`'s members hold, which a truncated record changes."""
function _laplace_unit_rows(laplace::CTSEMLaplaceObjective, U::Integer)
    n = 0
    subjects = laplace.objective.subject_objectives
    for i in laplace.units.members[U]
        n += size(subjects[i].data, 2)
    end
    return n
end

"""Unit `U`'s kept curvature columns where they are the ones at `values`, `u`
and `mode`; `nothing` otherwise."""
function _laplace_kept_columns(laplace::CTSEMLaplaceObjective, U::Integer,
    values::Vector{Float64}, u::Vector{Float64}, mode::Int)
    _LAPLACE_KEEP_COLUMNS[] || return nothing
    k = laplace.columns[U]
    (k.mode == mode && k.rows == _laplace_unit_rows(laplace, U) && k.values == values &&
        k.base == u) || return nothing
    return k
end

"""
The rows the explicit trace terms' sweeps are kept at
(`_laplace_seeded_unit_gradient!`): `rowof[t]` for parameter `t`, the effects'
positions of every level in turn, and 0 for a parameter no level's effect is
at, whose row no trace reads. Returns the number of rows.
"""
function _laplace_sweep_rows!(rowof::Vector{Int}, spec::CTSEMLaplaceSpec)
    fill!(rowof, 0)
    n = 0
    for level in spec.levels, t in level.re_index
        @inbounds rowof[t] == 0 && (rowof[t] = (n += 1))
    end
    return n
end

"""
Level `l`'s dimensions `q0 + 1:q0 + nd` of the explicit trace terms' sweeps
(`levelsweeps[l]`, each `nrow x nmem`, parameter `t` at row `rowof[t]`) from
the kept columns, whose rows are the effects' positions. `false`, and nothing
written, unless every member of `seeing` has each of the dimensions it sees.
"""
function _laplace_kept_levelsweeps!(out::Vector{Matrix{Float64}}, k::CTSEMUnitColumns,
    laplace::CTSEMLaplaceObjective, U::Integer, l::Int, q0::Int, nd::Int,
    seeing::Vector{Int}, isactive::Vector{Bool}, rowof::Vector{Int}, nrow::Int, nmem::Int)
    offsets = laplace.units.offsets[U]
    c0 = k.coff[l]
    @inbounds for m in seeing, j in 1:nd
        isactive[offsets[m][l] + q0 + j] || continue
        k.filled[c0 + q0 + j, m] || return false
    end
    pos = k.pos
    for j in 1:nd
        swept = zeros(Float64, nrow, nmem)
        @inbounds for m in seeing
            isactive[offsets[m][l] + q0 + j] || continue
            for r in eachindex(pos)
                swept[rowof[pos[r]], m] = k.H[r, c0 + q0 + j, m]
            end
        end
        out[q0 + j] = swept
    end
    return true
end

"""
    _laplace_active_columns(laplace, U)

Unit `U`'s active coordinates, or `nothing` when all of them are to be
evaluated: none is inactive, or pruning is off.
"""
@inline function _laplace_active_columns(laplace::CTSEMLaplaceObjective, U::Integer)
    _LAPLACE_PRUNE[] || return nothing
    isempty(laplace.units.inactive[U]) && return nothing
    return laplace.units.active[U]
end

"""
    _laplace_block_columns(laplace, U, b; reach = true)

Block `b`'s coordinates in unit `U`'s numbering that a rule over the block
integrates: on a unit of one block, with `reach`, only those the unit's data
reach (`_laplace_active_columns`); otherwise all of them. An unreached
coordinate's integrand is the prior's, decoupled from the rest, so it
integrates to one and a rule's points along it only add noise and cost: the
random-effects check's draws, the refinement's rules and their choice
(`_rule_default`, `_rule_sets`) all read the block through this. On the affect
pilot a unit has 48 coordinates and a median of 17 reached. A nested unit's
blocks keep every coordinate: their rules eliminate over the whole block.
"""
function _laplace_block_columns(laplace::CTSEMLaplaceObjective, U::Integer, b::Integer;
    reach::Bool=true)
    block = laplace.units.blocks[U][b]
    full = (block.offset + 1):(block.offset + block.size)
    (reach && length(laplace.units.blocks[U]) == 1) || return collect(full)
    act = _laplace_active_columns(laplace, U)
    act === nothing && return collect(full)
    cols = Int[c for c in full if insorted(c, act)]
    # A block no data reach integrates to one whatever its rule; it keeps its
    # width rather than a rule in no dimensions.
    return isempty(cols) ? collect(full) : cols
end

"""
    ctsem_laplace_objective(objective; re_index, sd_index, cor_index, sd_scale, ...)

Build a `CTSEMLaplaceObjective` from flat index vectors, which is the form the
R side sends across the bridge.

The index vectors are *keyword* arguments with empty defaults because of that
bridge: JuliaConnectoR deadlocks marshalling a zero-length vector, so R must be
able to omit one rather than send it. `cor_index` is empty for exactly one real
model shape -- a single random effect at a level, which has no correlations --
and that shape is common enough that it cannot be an error.

For more than one level, the vectors are concatenated innermost level first and
split by `level_nre` (random effects per level). `group` is likewise
concatenated, `nsubjects` entries per level, and `level_ngroups` says how many
groups each level has. With one level all of that collapses to the
single-level form and none of it needs sending.

`sd_fixed` and `cor_fixed`, when sent, run parallel to `sd_index` and
`cor_index`: the raw value of a scale or correlation coordinate the model
states, at an index of 0, and `NaN` beside a free one.

`level_nsd`, when sent, is each level's number of population scales. Without
it a full-rank level has one for each effect and a reduced one none; a reduced
level with one for each has its correlations from its loadings
(`_laplace_loading_correlations`).

`inert_level`, `inert_group` and `inert_effect`, when sent, are parallel: each
triple says that effect `inert_effect` (an index into that level's effects)
cannot reach group `inert_group`'s data at level `inert_level`
(`_laplace_build_units`).

`hybrid_effect`, `hybrid_kind`, `hybrid_target`, `hybrid_slope` and
`hybrid_pred`, when sent, are parallel too: the subject level's effects
(indices into its effects) whose own variance the subject filter integrates
instead of this objective, the kind of cell each one moves (1 a manifest
intercept, 2 an initial state mean, 3 a continuous intercept, 4 a time
dependent predictor's effect), the manifest or latent it moves, that cell's
transform's slope in the raw value, and a predictor effect's predictor, 0 for
the others (`CTSEMHybrid`). They leave the level's
root and its block, and fill the wrapped objective's `params.hybrid`, which
every subject's filter shares. An item whose `hybrid_effect` is 0 is a mean
cell affine in the integrated effects jointly given the unit's coordinates,
its slopes computed per subject from the cell (`CTSEMHybrid`'s `varying`);
`hybrid_veffect` lists the effects such items read beyond the items' own,
and the integrated effects are the items' own in item order, then these.

`quadratic`, when sent, says every unit's inner problem is a concave quadratic,
so the mode probes are skipped (`CTSEMLaplaceObjective`'s field of that name).
`known_unit` and `known_values`, when sent, are the modes units' solves also
start from (the field `known`): column `j` of `known_values` is a mode of unit
`known_unit[j]`, its entries before the first NaN, the rest padding
(`_laplace_known_column`); one whose length is not the unit's on this
objective is another objective's and is passed over.
`affine_level` and `affine_effect`, when sent, are parallel: each pair names an
effect (an index into that level's effects) that enters as that test's mean
effects do where it holds for some effects and not all (the field `affine`).
`ti_subject`, `ti_position`, `ti_mu`, `ti_sigma` and `ti_affine`, when sent, are
parallel too: one entry per missing TI predictor value a subject's unit
integrates (`CTSEMLaplaceTI`), `ti_affine` 1 where the predictor's effects all
enter means affinely. The objective's subjects read them through their
`TIMissingRecipe` at `ti_position`, and level 1 must be the subject level.
"""
function ctsem_laplace_objective(objective::CTSEMObjective; re_index=Int[],
    sd_index=Int[], cor_index=Int[], sd_scale=Float64[], level_nre=Int[],
    group=Int[], level_ngroups=Int[], level_covmatcode=Int[],
    level_rank=Int[], level_nsd=Int[], load_index=Int[], sd_fixed=Float64[], cor_fixed=Float64[],
    unique_index=Int[], inert_level=Int[], inert_group=Int[], inert_effect=Int[],
    hybrid_effect=Int[], hybrid_kind=Int[], hybrid_target=Int[], hybrid_slope=Float64[],
    hybrid_pred=Int[], hybrid_veffect=Int[], level_nload=Int[], load_row=Int[], load_col=Int[],
    inner_maxiter::Integer=_LAPLACE_INNER_MAXITER[], inner_tol::Real=1e-10,
    soft_directions="logdet_floor", soft_blend_lo::Real=0.2, soft_blend_hi::Real=0.7, quadratic::Bool=false,
    hybrid_term="twostep", affine_level=Int[], affine_effect=Int[], known_unit=Int[],
    known_values=Matrix{Float64}(undef, 0, 0), ti_subject=Int[], ti_position=Int[],
    ti_mu=Float64[], ti_sigma=Float64[], ti_affine=Int[])
    nsubjects = length(objective.subject_objectives)
    counts = isempty(level_nre) ? [length(re_index)] : Vector{Int}(Int.(level_nre))
    ngroups = isempty(level_ngroups) ? [nsubjects] : Vector{Int}(Int.(level_ngroups))
    length(counts) == length(ngroups) || throw(DimensionMismatch(
        "level_nre and level_ngroups must describe the same number of levels"))
    groups = isempty(group) ? collect(1:nsubjects) : Vector{Int}(Int.(group))
    length(groups) == nsubjects * length(counts) || throw(DimensionMismatch(
        "group must hold one entry per subject per level"))
    # The model's own construction unless a level names its own. Read from the
    # objective rather than defaulted to 0, so a covmattransform='z' model does
    # not get a Laplace population distribution built the other way -- which is
    # a wrong answer with no symptom, since both constructions return a
    # perfectly ordinary covariance matrix.
    codes = if isempty(level_covmatcode)
        fill(objective.params.covmatcode, length(counts))
    else
        Vector{Int}(Int.(level_covmatcode))
    end
    length(codes) == length(counts) || throw(DimensionMismatch(
        "level_covmatcode must hold one construction code per level"))

    # One rank per level, defaulting to that level's own `k`, which is the
    # full-rank description every caller before this existed sends.
    ranks = if isempty(level_rank)
        copy(counts)
    else
        Vector{Int}(Int.(level_rank))
    end
    length(ranks) == length(counts) || throw(DimensionMismatch(
        "level_rank must hold one rank per level"))

    # The integrated effects: the items' own, then those computed items read.
    heffects = vcat(Int[e for e in hybrid_effect if e > 0], Int.(hybrid_veffect))
    allunique(heffects) || throw(ArgumentError("an integrated effect is listed twice"))
    levels = CTSEMLaplaceLevel[]
    # Four cursors rather than one reused for two things: a reduced level
    # consumes loadings and no scales or correlations, so the scale cursor and
    # the effect cursor stop advancing together the moment one level is reduced.
    re_at = 0; sd_at = 0; cor_at = 0; load_at = 0
    # Loading patterns (`load_row`, `load_col`), when sent, cover every reduced
    # level, with `level_nload` saying how many loadings each has.
    patterns = !isempty(load_row)
    patterns && length(level_nload) != length(counts) && throw(DimensionMismatch(
        "load_row needs level_nload, one loading count per level"))
    for l in eachindex(counts)
        k = counts[l]
        r = ranks[l]
        patterned = patterns && level_nload[l] > 0
        reduced = r < k || patterned
        ncor = reduced ? 0 : div(k * (k - 1), 2)
        nsd = isempty(level_nsd) ? (reduced ? 0 : k) : Int(level_nsd[l])
        nload = patterns ? Int(level_nload[l]) :
            reduced ? k * r - div(r * (r - 1), 2) : 0
        push!(levels, CTSEMLaplaceLevel(
            Int.(re_index[(re_at + 1):(re_at + k)]),
            Int.(sd_index[(sd_at + 1):(sd_at + nsd)]),
            Int.(cor_index[(cor_at + 1):(cor_at + ncor)]),
            Float64.(sd_scale[(re_at + 1):(re_at + k)]),
            groups[((l - 1) * nsubjects + 1):(l * nsubjects)],
            ngroups[l]; covmatcode=codes[l], rank=r,
            load_index=Int.(load_index[(load_at + 1):(load_at + nload)]),
            sd_fixed=isempty(sd_fixed) ? Float64[] :
                Float64.(sd_fixed[(sd_at + 1):(sd_at + nsd)]),
            cor_fixed=isempty(cor_fixed) ? Float64[] :
                Float64.(cor_fixed[(cor_at + 1):(cor_at + ncor)]),
            unique_index=isempty(unique_index) ? Int[] :
                Int.(unique_index[(re_at + 1):(re_at + k)]),
            hybrid=(l == 1 && !isempty(heffects)) ?
                [p in heffects for p in 1:k] : Bool[],
            load_row=patterned ? Int.(load_row[(load_at + 1):(load_at + nload)]) : Int[],
            load_col=patterned ? Int.(load_col[(load_at + 1):(load_at + nload)]) : Int[]))
        re_at += k; sd_at += nsd; cor_at += ncor; load_at += nload
    end
    # The deviations the filter integrates, into the shared `EKFParameters`.
    hyb = objective.params.hybrid
    hyb.block = false
    hyb.version += 1
    hyb.varying = false
    hyb.ieff = Int[]; hyb.cell = Int[]; hyb.vpos = Int[]; hyb.want = Bool[]
    if isempty(hybrid_effect)
        hyb.kind = Int[]; hyb.target = Int[]; hyb.psi_index = Int[]; hyb.effect = Int[]
        hyb.sd_scale = Float64[]; hyb.slope = Float64[]; hyb.pred = Int[]
    else
        pred = isempty(hybrid_pred) ? zeros(Int, length(hybrid_effect)) : Int.(hybrid_pred)
        (length(hybrid_target) == length(hybrid_effect) == length(hybrid_slope) ==
            length(hybrid_kind) == length(pred)) || throw(DimensionMismatch(
                "hybrid_effect, hybrid_kind, hybrid_target, hybrid_slope and hybrid_pred must be the same length"))
        all(k -> k in (1, 2, 3, 4), hybrid_kind) || throw(ArgumentError(
            "hybrid_kind must be 1 (a manifest intercept), 2 (an initial state mean), 3 (a continuous intercept) or 4 (a time dependent predictor's effect)"))
        all(i -> hybrid_kind[i] != 4 || pred[i] >= 1, eachindex(pred)) || throw(ArgumentError(
            "a time dependent predictor's effect (hybrid_kind 4) needs its predictor in hybrid_pred"))
        lv = levels[1]
        hyb.kind = Int.(hybrid_kind)
        hyb.pred = pred
        hyb.target = Int.(hybrid_target)
        hyb.effect = heffects
        hyb.slope = Float64.(hybrid_slope)
        if any(==(0), hybrid_effect) || !isempty(hybrid_veffect)
            _hybrid_set_varying!(hyb, objective.params, Int.(hybrid_effect), lv)
        end
        if _laplace_block(lv)
            # The level's construction, in the block order with the items last
            # in item order, and its free scales and correlations.
            hyb.block = true
            hyb.psi_index = zeros(Int, length(heffects))
            hyb.sd_scale = zeros(length(heffects))
            hyb.lv_sd = copy(lv.sd_index); hyb.lv_cor = copy(lv.cor_index)
            hyb.lv_sdfix = copy(lv.sd_fixed); hyb.lv_corfix = copy(lv.cor_fixed)
            hyb.lv_scale = copy(lv.sd_scale); hyb.lv_code = lv.covmatcode
            hyb.lv_load = copy(lv.load_index)
            hyb.lv_row, hyb.lv_col = isempty(lv.load_index) ? (Int[], Int[]) :
                map(copy, _laplace_loading_entries(lv))
            hyb.perm = vcat(findall(p -> !(p in heffects), 1:nrandomeffects(lv)), heffects)
            hyb.lparams = sort!(unique!(filter(>(0), vcat(lv.sd_index, lv.cor_index,
                lv.load_index))))
        else
            hyb.psi_index = [lv.unique_index[p] for p in heffects]
            hyb.sd_scale = [lv.sd_scale[p] for p in heffects]
        end
    end
    inert = nothing
    if !isempty(inert_level)
        (length(inert_group) == length(inert_level) == length(inert_effect)) ||
            throw(DimensionMismatch(
                "inert_level, inert_group and inert_effect must be the same length"))
        inert = [[Int[] for _ in 1:ngroups[l]] for l in eachindex(counts)]
        for (l, g, p) in zip(inert_level, inert_group, inert_effect)
            (1 <= l <= length(counts) && 1 <= g <= ngroups[l] && 1 <= p <= counts[l]) ||
                throw(ArgumentError("inert entry (level $l, group $g, effect $p) " *
                    "is outside the hierarchy"))
            push!(inert[l][g], Int(p))
        end
        foreach(lv -> foreach(x -> unique!(sort!(x)), lv), inert)
    end
    affine = Vector{Bool}[]
    if !isempty(affine_level)
        length(affine_effect) == length(affine_level) || throw(DimensionMismatch(
            "affine_level and affine_effect must be the same length"))
        affine = [fill(false, counts[l]) for l in eachindex(counts)]
        for (l, p) in zip(affine_level, affine_effect)
            (1 <= l <= length(counts) && 1 <= p <= counts[l]) || throw(ArgumentError(
                "affine entry (level $l, effect $p) is outside the hierarchy"))
            affine[l][p] = true
        end
    end
    # Missing TI values each subject's unit integrates, where sent; each
    # subject's recipe must read them where the unit writes them.
    ti = isempty(ti_subject) ? CTSEMLaplaceTI() :
        CTSEMLaplaceTI(Int.(ti_subject), Int.(ti_position), Float64.(ti_mu),
            Float64.(ti_sigma), isempty(ti_affine) ? fill(false, length(ti_subject)) :
                Bool.(ti_affine .!= 0))
    _laplace_check_ti_recipes(objective, ti)
    isempty(ti.subject) || Symbol(hybrid_term) === :twostep || throw(ArgumentError(
        "the one-step hybrid term does not take missing TI predictor values integrated by the units"))
    laplace = CTSEMLaplaceObjective(objective, CTSEMLaplaceSpec(levels, ti);
        inner_maxiter=inner_maxiter, inner_tol=inner_tol, soft_directions=Symbol(soft_directions),
        soft_blend_lo=soft_blend_lo, soft_blend_hi=soft_blend_hi, inert=inert, quadratic=quadratic,
        hybrid_term=Symbol(hybrid_term), affine=affine)
    # A one-entry matrix may cross the bridge as a number.
    isempty(known_unit) || _laplace_add_known!(laplace, Int.(collect(known_unit)),
        known_values isa Number ? fill(Float64(known_values), 1, 1) :
            Matrix{Float64}(reshape(known_values, size(known_values, 1), :)))
    return laplace
end

"""
    _laplace_check_ti_recipes(objective, ti)

Refuse missing TI values a unit would integrate (`CTSEMLaplaceTI`) where the
subject's predictors do not read them from the position the unit writes, or
where the objective also samples them as parameters: either way the value
integrated would not be the value the filter reads.
"""
function _laplace_check_ti_recipes(objective::CTSEMObjective, ti::CTSEMLaplaceTI)
    isempty(ti.subject) && return nothing
    isempty(objective.ti_missing_parameter) || throw(ArgumentError(
        "missing TI values are either sampled as parameters or integrated, not both"))
    for c in eachindex(ti.subject)
        tip = objective.subject_objectives[ti.subject[c]].tipreds
        (tip isa TIMissingRecipe && ti.position[c] in tip.parameter_index) ||
            throw(ArgumentError("subject $(ti.subject[c])'s predictors do not read " *
                "its integrated missing TI value from position $(ti.position[c])"))
    end
    return nothing
end

"""
    _laplace_add_known!(laplace, units, values)

Adds column `j` of `values` (`_laplace_known_column`) to unit `units[j]`'s
known modes (the field `known`) where its length is the unit's here, leaving
out any within 1e-8 of one it has.
"""
function _laplace_add_known!(laplace::CTSEMLaplaceObjective, units::Vector{Int},
    values::Matrix{Float64})
    length(units) == size(values, 2) || throw(DimensionMismatch(
        "known_unit needs one entry per column of known_values"))
    for (j, U) in enumerate(units)
        1 <= U <= length(laplace.known) || throw(ArgumentError(
            "known mode for unit $U, outside the objective's units"))
        # A mode of the objective whose unit is laid out otherwise -- the
        # hybrid's on the layer, where the effects the filter integrates are
        # coordinates too, or the layer's on the hybrid -- has another length
        # and is no point here. Read as this unit's first entries, a hybrid's
        # mode padded with zeros stopped a layer build of the rescue grid's
        # gC8, or set its other coordinates to zero.
        u = _laplace_known_column(values, j)
        length(u) == laplace.units.dims[U] || continue
        all(isfinite, u) || continue
        any(k -> _laplace_maxabsdiff(k, u) < 1e-8, laplace.known[U]) && continue
        push!(laplace.known[U], u)
    end
    return laplace
end

"""
    _laplace_known_column(values, j)

Column `j` of a matrix of units' modes (`known_values`, a jump's or an
anchored run's `point_values`): its entries before
the first NaN. Modes of different units have different lengths, so such a
matrix pads each column with NaN to the longest, and a column's length says
which objective's layout it is in.
"""
function _laplace_known_column(values::AbstractMatrix, j::Integer)
    k = findfirst(isnan, view(values, :, j))
    n = k === nothing ? size(values, 1) : k - 1
    return collect(Float64, view(values, 1:n, j))
end

"""
    ctsem_laplace_turn_modes(laplace, units, values, level, turn)

Units' modes (column `j` of the NaN-padded `values` a mode of unit `units[j]`,
`_laplace_known_column`) as they are once level `level`'s shared dimensions
are turned: where its loadings `L` become `L * turn'`, `turn` orthogonal, the
coordinates of each of the level's blocks on those dimensions become
`turn * u`, the same deviation `L * u`. What else a block holds stays: an own
variance's coordinate, and the missing predictor values after a subject
block's. A level whose root is its covariance's factor (`_laplace_full_root`)
has that covariance's coordinates, which no rotation of its loadings changes.
A column that is not a mode of its unit here (another layout's length) is
returned as it is. `nothing` for an objective whose units this does not lay
out.

Why. A fit writes a reduced-rank triangle again on the effects that vary
most, between its stages (R's `.ctLoadingAnchorsChoose()`): the same
covariance, so the same point, but each unit's coordinates turn with the
dimensions. The maxima the fit held, its known modes and those the stage
ended on, were dropped there as another layout's, and the next stage opened
with a search from the origin. On the affect pilot (1,321 persons, rank-6 and
rank-3 loadings) that search lacked maxima the fit had found on its way, and
four whole fits started their second stage 9 to 18 nats under where the first
had ended
(`CT-SEM/review/LAPLACE-two-pilot-fits-apart-in-flat-valley-units-maxima-not-found-2026-12-29.md`).
A maximum is the same deviation under either triangle, so it is turned and
kept.
"""
ctsem_laplace_turn_modes(::Any, units, values, level, turn) = nothing
function ctsem_laplace_turn_modes(laplace::CTSEMLaplaceObjective, units, values,
    level::Integer, turn)
    l = Int(level)
    1 <= l <= length(laplace.spec.levels) || throw(ArgumentError(
        "level " * string(l) * " is not one of the objective's"))
    lv = laplace.spec.levels[l]
    out = Matrix{Float64}(reshape(values, size(values, 1), :))
    us = Int[Int(U) for U in units]
    length(us) == size(out, 2) || throw(DimensionMismatch(
        "one unit for each column of modes is required"))
    (isreducedrank(lv) && !_laplace_full_root(lv)) || return out
    r = lv.rank
    length(turn) == r * r || throw(DimensionMismatch(
        "the turn of a level's shared dimensions is square in its rank"))
    T = Matrix{Float64}(reshape(turn, r, r))
    u = Vector{Float64}(undef, r)
    for (j, U) in enumerate(us)
        1 <= U <= length(laplace.units.dims) || continue
        n = something(findfirst(isnan, view(out, :, j)), size(out, 1) + 1) - 1
        n == laplace.units.dims[U] || continue
        for block in laplace.units.blocks[U]
            block.level == l || continue
            for q in 1:r
                u[q] = out[block.offset + q, j]
            end
            for q in 1:r
                acc = 0.0
                for t in 1:r
                    acc += T[q, t] * u[t]
                end
                out[block.offset + q, j] = acc
            end
        end
    end
    return out
end

export ctsem_laplace_turn_modes

"""Positional convenience form, for single-level calls written in Julia."""
ctsem_laplace_objective(objective::CTSEMObjective, re_index, sd_index, cor_index,
    sd_scale; kwargs...) =
    ctsem_laplace_objective(objective; re_index=re_index, sd_index=sd_index,
        cor_index=cor_index, sd_scale=sd_scale, kwargs...)

################################################################################
# The population covariance
################################################################################

"""
    _laplace_check_indices(laplace, npar)

Refuse a parameter vector too short to hold every index the spec references.

The R side checks the same invariant when it builds the specification, so this
should be unreachable; it exists because the failure it replaces is a
`BoundsError` raised deep inside a filter, which the optimizer's invalid-point
guard turns into a silently wrong fit rather than an error.
"""
function _laplace_check_indices(laplace::CTSEMLaplaceObjective, npar::Integer)
    for (l, level) in enumerate(laplace.spec.levels)
        for (what, index) in (("varying parameter", level.re_index),
                              ("population scale", level.sd_index),
                              ("correlation", level.cor_index),
                              ("loading", level.load_index),
                              ("own variance", level.unique_index))
            top = maximum(index; init=0)
            top <= npar || throw(ArgumentError(string(
                "level ", l, " references ", what, " ", top,
                " but the parameter vector holds ", npar)))
        end
    end
    top = maximum(laplace.spec.ti.position; init=0)
    top <= npar || throw(ArgumentError(string("a missing TI value is written to ",
        "position ", top, " but the parameter vector holds ", npar)))
    return nothing
end

"""
    _laplace_extend(laplace, theta)

`theta` as everything below an entry point reads it: the free parameters, then
any stated population values (`CTSEMAnchors`), which the random effects shift
like any other raw parameter (a level's `re_index` names them). Every entry
point that takes a parameter vector from R, the optimiser or a sampler passes
it through here first, and what it returns per parameter -- a gradient, a
Hessian, a Jacobian's columns, scores -- goes back at the caller's length. A
vector that already carries the values, or a model with none, comes back as it
is, so an entry point reached from another passes through unchanged.

And it refuses a vector too short for the specification
(`_laplace_check_indices`), here where every entry point passes rather than
in each: a raw vector sized by the parameter table alone, without the Laplace
route's population scales, was read past its end under `@inbounds` by
`ctsem_kalman`'s subject values, and on Windows the garbage read beside it
corrupted the heap, so a later garbage collection crashed and the session hung
calls later, wherever that collection fell.
"""
function _laplace_extend(laplace::CTSEMLaplaceObjective, theta::AbstractVector{T}) where {T}
    sp = laplace.objective.params
    n = length(theta)
    na = _ctsem_anchor_append(sp, n)
    _laplace_check_indices(laplace, n + na)
    na == 0 && return theta
    out = Vector{T}(undef, n + na)
    copyto!(out, 1, theta, 1, n)
    return _ctsem_fill_anchors!(out, sp, n, na)
end

"""Every row of `draws` extended as `_laplace_extend` extends one vector."""
function _laplace_extend_rows(laplace::CTSEMLaplaceObjective,
    draws::AbstractMatrix{T}) where {T}
    sp = laplace.objective.params
    n = size(draws, 2)
    na = _ctsem_anchor_append(sp, n)
    na == 0 && return draws
    out = Matrix{T}(undef, size(draws, 1), n + na)
    out[:, 1:n] .= draws
    for j in 1:na
        out[:, n + j] .= sp.anchors.values[j]
    end
    return out
end

"""How many stated population values the model has (`CTSEMAnchors`); they
are the last entries of an extended vector."""
_laplace_nanchors(laplace::CTSEMLaplaceObjective) =
    length(laplace.objective.params.anchors.values)

"""An evaluation's result with its gradient cut back to the caller's `n`
parameters (`_laplace_extend`)."""
function _laplace_free_result(r, n::Integer)
    (r === nothing || r.gradient === nothing || length(r.gradient) == n) && return r
    return merge(r, (gradient=r.gradient[1:n],))
end

"""
    _laplace_popchol(values, level)

The Cholesky factor of one level's raw-scale population covariance.

Term for term the generated Stan model's construction (`ctModelWriter.R`
around `rawpopsd = ...` through `rawpopcovchol = cholesky_decompose(...)`),
including both of its numerical offsets and its exact correlation
parameterisation, so that a Laplace fit and a Stan fit of the same model are
describing the same population distribution rather than two similar ones.

`_laplace_popcov_full` builds the covariance. Its `base` is exactly Stan's
`rawpopcovbase`: the transformed scales on the diagonal, the correlation
coordinates in the lower triangle. Handing it
to `sdcovsqrt2cov` is what makes this the same construction the filter and the
stan program use rather than a second implementation of it -- this function
used to spell the code=0 route out by hand, and so silently ignored the model's
`covmattransform`.
"""
function _laplace_popchol(values::AbstractVector{T}, level::CTSEMLaplaceLevel) where {T}
    k = nrandomeffects(level)
    k == 0 && return zeros(T, 0, 0)
    _laplace_full_root(level) || return _laplace_poploading(values, level)
    Sigma = _laplace_popcov_full(values, level)
    if _laplace_block(level)
        # `[[C_LL, 0], [C_FL, C_FF]]` in the block order: the leading columns
        # are the level's, which carry the integrated effects' conditional
        # mean `C_FL u_L`; the filter integrates `C_FF u_F` (`_hybrid_factor!`).
        order = _laplace_block_order(level)
        nL = nlatent(level)
        S = zeros(T, k, nL)
        nL == 0 && return S
        Lp = cholesky(Symmetric(Sigma[order, order])).L
        S[order, :] = view(Lp, :, 1:nL)
        return S
    end
    return Matrix(cholesky(Symmetric(Sigma, :L)).L)
end

"""
    _laplace_popcov_full(values, level)

The raw-scale population covariance of a level whose root is its factor
(`_laplace_full_root`), by the model's own construction, or from its scales
and loadings (`_level_loadcov`), without a factor: what `_laplace_popchol`
factors, and what a report reads. A report must not factor it -- a draw from
an estimate's uncertainty can fall far enough past the correlation bound that
the matrix, valid but near singular, no longer factors in floating point.
"""
function _laplace_popcov_full(values::AbstractVector, level::CTSEMLaplaceLevel)
    if isreducedrank(level)
        rows, cols = _laplace_loading_entries(level)
        return _level_loadcov(values, level.load_index, rows, cols, level.sd_index,
            level.sd_scale)
    end
    return _level_popcov(values, level.sd_index, level.cor_index, level.sd_fixed,
        level.cor_fixed, level.sd_scale, level.covmatcode)
end

"""
    _level_loadcov(values, load_index, rows, cols, sd_index, sd_scale)

The covariance of a level whose loadings set its correlations
(`_laplace_loading_correlations`), from its arrays: effect `p` has the sd `s`
of `values[sd_index[p]]`, as a full-rank level's (`_level_popcov`), and the
loadings `l` (loading `t` at `values[load_index[t]]`, on effect `rows[t]` and
dimension `cols[t]`) split it: the dimensions give it the part
`s tanh(|l|) l / |l|`, and its own part has sd `s / cosh(|l|)`
(`_loading_shares`). `|l|` is Fisher's z of the effect's correlation with its
dimensions, so every correlation matrix with that structure has loadings, one
that is nearly singular at a distance of a few units, and loadings of zero are
independent effects. For the level (`_laplace_popcov_full`) and for the effects
the subject filter integrates on one (`CTSEMHybrid`).
"""
function _level_loadcov(values::AbstractVector{T}, load_index::AbstractVector{<:Integer},
    rows::AbstractVector{<:Integer}, cols::AbstractVector{<:Integer},
    sd_index::AbstractVector{<:Integer}, sd_scale::AbstractVector) where {T}
    k = length(sd_index)
    r = maximum(cols; init=0)
    L = zeros(T, r, k)
    @inbounds for t in eachindex(rows)
        L[cols[t], rows[t]] = values[load_index[t]]
    end
    own = Vector{T}(undef, k)
    @inbounds for j in 1:k
        n = zero(T)
        for q in 1:r
            n += L[q, j] * L[q, j]
        end
        s = log1p_exp(2 * values[sd_index[j]] - 1) * sd_scale[j] + 1e-10
        shared, alone = _loading_shares(n)
        own[j] = s * alone
        for q in 1:r
            L[q, j] *= s * shared
        end
    end
    Sigma = zeros(T, k, k)
    @inbounds for j in 1:k
        for i in j:k
            acc = zero(T)
            for q in 1:r
                acc += L[q, i] * L[q, j]
            end
            Sigma[i, j] = Sigma[j, i] = acc
        end
        Sigma[j, j] += own[j] * own[j]
    end
    return Sigma
end

"""
    _loading_shares(n)

`tanh(x) / x` and `1 / cosh(x)` at `x = sqrt(n)`, `n` the squared norm of an
effect's loadings: what its loadings are multiplied by, and its own part's
share, of its sd. Both are analytic in `n`, and near zero are their series.
"""
function _loading_shares(n::T) where {T}
    if n < 1e-3
        return 1 - n / 3 * (1 - 2n / 5 * (1 - 17n / 42)),
            1 - n / 2 * (1 - 5n / 12 * (1 - 61n / 150))
    end
    x = sqrt(n)
    return tanh(x) / x, 2 / (exp(x) + exp(-x))
end

"""
    _level_popcov(values, sd_index, cor_index, sd_fixed, cor_fixed, sd_scale, covmatcode)

The construction itself, from a level's arrays: `_laplace_popcov_full` for a
level, and the subject filter's for the effects it integrates on one
(`CTSEMHybrid`'s `block`), so the two read one definition.
"""
function _level_popcov(values::AbstractVector{T}, sd_index::AbstractVector{<:Integer},
    cor_index::AbstractVector{<:Integer}, sd_fixed::AbstractVector,
    cor_fixed::AbstractVector, sd_scale::AbstractVector, covmatcode::Integer) where {T}
    k = length(sd_index)
    k == 0 && return zeros(T, 0, 0)
    scales = Vector{T}(undef, k)
    @inbounds for j in 1:k
        idx = sd_index[j]
        raw = idx == 0 ? sd_fixed[j] : values[idx]
        scales[j] = log1p_exp(2 * raw - 1) * sd_scale[j] + 1e-10
    end
    base = zeros(T, k, k)
    counter = 0
    @inbounds for j in 1:k
        base[j, j] = scales[j]
        for i in 1:k
            if i > j
                counter += 1
                # No squash here: `constraincorsqrt1` applies it, and `'z'`
                # has none. How nearly singular the matrix may become is the
                # objective's bound (`_ctsem_corbound`), the same on every
                # route; a clamp on the coordinates here once made this route
                # fit a different parameter space from the augmented one.
                idx = cor_index[counter]
                base[i, j] = idx == 0 ? cor_fixed[counter] : values[idx]
            end
        end
    end
    # `scales` already carries the 1e-10 floor its own transform applies, and
    # nothing is added on top of it here: one floor, in the diagonal element's
    # transform, matching the stan path.
    # `_sdcovsqrt2cov_uncached!` rather than `sdcovsqrt2cov`: the same
    # construction, without the content-keyed cache in front of it. This
    # function runs under nested ForwardDiff -- the outer gradient needs third
    # derivatives -- and a cache whose key comparison is `!=` on Duals compares
    # values and not partials. One construction per outer evaluation per level
    # is not a path worth caching anyway.
    buffer = _make_square_buffer(T, k)
    _sdcovsqrt2cov_uncached!(buffer, base, Int(covmatcode), k)
    return Matrix(Symmetric(buffer.out, :L))
end

"""
    _laplace_poploading(values, level)

A reduced-rank level's factor where it is not its covariance's
(`_laplace_full_root`): `k x nlatent`, the loading itself followed by one
column per own variance (`unique_index`), so that `F * F'` is the
population covariance and `F * u` is the deviation for `u ~ N(0, I)` of
dimension `nlatent` (the rank plus the own variances).

The block is `nlatent`-dimensional, not `k`, which is what makes a reduced
level cheap; see `nlatent`. No Cholesky is taken, because there is nothing
to decompose -- the parameters *are* the factor, which is also why the loadings
need no positivity transform and no correlation cap (an own variance takes the
scales' transform, which also fixes the sign of its single-entry column). `sd_scale` multiplies a row, so a
level still scales its own spread exactly as the full-rank form does, and a
loading is signed: negating a whole column leaves `L * L'` alone, so read the
covariance rather than the sign of one entry.
"""
function _laplace_poploading(values::AbstractVector{T}, level::CTSEMLaplaceLevel) where {T}
    k = nrandomeffects(level)
    r = level.rank
    L = zeros(T, k, nlatent(level))
    if isempty(level.load_row)
        counter = 0
        @inbounds for q in 1:r
            for p in q:k
                counter += 1
                L[p, q] = values[level.load_index[counter]] * level.sd_scale[p]
            end
        end
    else
        # A pattern (`load_row`, `load_col`): each loading where it says.
        @inbounds for t in eachindex(level.load_row)
            p = level.load_row[t]
            L[p, level.load_col[t]] = values[level.load_index[t]] * level.sd_scale[p]
        end
    end
    # Own variances (`unique_index`): one column each, a single entry in the
    # effect's own row, transformed as a full-rank level's scale
    # (`_laplace_popchol`) so a raw value means the same spread either way.
    column = r
    @inbounds for p in eachindex(level.unique_index)
        _laplace_own(level, p) || continue
        idx = level.unique_index[p]
        column += 1
        L[p, column] = log1p_exp(2 * values[idx] - 1) * level.sd_scale[p] + 1e-10
    end
    return L
end

"""Every level's Cholesky factor, innermost first."""
_laplace_popchols(values::AbstractVector{T}, spec::CTSEMLaplaceSpec) where {T} =
    [_laplace_popchol(values, level) for level in spec.levels]

"""
    _laplace_draw_popchols(values, spec)

`_laplace_popchols` at a draw, or `nothing` where a level's population
covariance does not factor. Such a point is outside the support: the objective
cannot be evaluated there, the samplers reject it (sample_density.jl) and the
subject filter's block returns NaN (`_hybrid_dev_map`). A draw of a normal
approximation lands on one where its correlation coordinates fall far past the
bound: the tutorial fit's 'hessian' draw at coordinates of 11, 3 se out, had a
covariance whose smallest eigenvalue was 8e-18 against a largest of 0.09.
Readers of draws give that draw NaN, which the R side drops as inadmissible, as
it drops a draw its filter cannot take, rather than stopping on it.
"""
function _laplace_draw_popchols(values::AbstractVector, spec::CTSEMLaplaceSpec)
    try
        return _laplace_popchols(values, spec)
    catch err
        err isa LinearAlgebra.PosDefException || rethrow()
        return nothing
    end
end

"""Single-level shorthand. The fitting path takes every level through
`_laplace_popchols`; only `test_laplace.jl` reaches for this one."""
_laplace_popchol(values::AbstractVector, spec::CTSEMLaplaceSpec) =
    _laplace_popchol(values, spec.levels[1])

"""
    ctsem_laplace_popcov(laplace, values, level=1)

The raw-scale population covariance matrix implied by `values` at one level.
Reporting helper; the fit itself only ever needs the Cholesky factor.
"""
function ctsem_laplace_popcov(laplace::CTSEMLaplaceObjective, values::AbstractVector,
    level::Integer=1)
    return _laplace_level_covariance(laplace.spec.levels[level],
        collect(Float64, values))
end

"""
    _laplace_level_covariance(level, x)

A level's raw-scale population covariance at `x`: its root's `L L'`, plus, on
a level whose root is its loadings, the squared own sd of every effect whose
deviation the subject filter integrates (`hybrid`), which has no column there.
"""
function _laplace_level_covariance(lv::CTSEMLaplaceLevel, x::Vector{Float64})
    _laplace_full_root(lv) && return _laplace_popcov_full(x, lv)
    L = _laplace_poploading(x, lv)
    Sigma = L * transpose(L)
    for p in eachindex(lv.hybrid)
        lv.hybrid[p] || continue
        psi = log1p_exp(2 * x[lv.unique_index[p]] - 1) * lv.sd_scale[p] + 1e-10
        Sigma[p, p] += psi^2
    end
    return Sigma
end

"""
    _laplace_saturated_parameters(laplace, values; threshold=_CTSEM_TRANSFORM_FLOOR[])

Which raw parameter indices have a materialising transform that has stopped
responding at `values`, over the whole raw vector `ctsem_laplace_optimize`
works in.

Two layers, because two different pieces of code materialise raw values here:
ordinary parameter-table coordinates (including each level's `re_index`) go
through `laplace.objective.params.regular_transforms` and are covered by
`_ctsem_saturated_parameters` (`parameter_transforms.jl`); each level's
`sd_index` and `cor_index` coordinates go through the population-scale and
-correlation formulas `_laplace_popchol` evaluates directly
(`log1p_exp(2x-1) * sdscale + 1e-10`, and for the correlation square root
`2/(1+exp(-x)) - 1`; `'z'` has no squash to saturate), which sit outside
`regular_transforms` entirely -- "a tail of the vector no model matrix cell
reads", per `CTSEMLaplaceLevel`'s docstring -- so they need their own
derivative here.

A raw index reached by neither layer -- a TI-predictor coefficient -- is never
flagged, as in `_ctsem_saturated_parameters`.
"""
function _laplace_saturated_parameters(laplace::CTSEMLaplaceObjective,
        values::AbstractVector{T}; threshold::Real=_CTSEM_TRANSFORM_FLOOR[]) where {T<:Real}
    found = Set(_ctsem_saturated_parameters(laplace.objective.params, values,
        eachindex(values); threshold=threshold))
    for level in laplace.spec.levels
        for j in eachindex(level.sd_index)
            idx = level.sd_index[j]
            idx == 0 && continue
            scale = level.sd_scale[j]
            d = abs(ForwardDiff.derivative(
                raw -> log1p_exp(2 * raw - 1) * scale + 1e-10, values[idx]))
            d < threshold && push!(found, idx)
        end
        level.covmatcode == 2 && continue
        for idx in level.cor_index
            idx == 0 && continue
            d = abs(ForwardDiff.derivative(
                raw -> 2 / (1 + exp(-raw)) - 1, values[idx]))
            d < threshold && push!(found, idx)
        end
    end
    return sort!(collect(found))
end

"""
    _laplace_member_values(values, spec, Ls, u, offsets)

The raw parameter vector one subject is filtered with: the population vector,
shifted at every level by that level's effects for the group this subject
belongs to.

The engine's own per-subject parameter layer then adds TI-predictor effects on
top, exactly as it does without random effects. Every shift is additive on the
raw scale, so none of them has to know about the others.
"""
function _laplace_member_values(values::AbstractVector{T}, spec::CTSEMLaplaceSpec,
    Ls::Vector{<:AbstractMatrix}, u::AbstractVector, offsets::AbstractVector{Int}) where {T}
    S = promote_type(T, eltype(u), eltype(eltype(Ls)))
    shifted = Vector{S}(undef, length(values))
    return _laplace_member_values!(shifted, values, spec, Ls, u, offsets)
end

"""
    _laplace_member_values!(shifted, values, spec, Ls, u, offsets)

The same shift, into a buffer the caller owns.

The sampler evaluates this once per subject per gradient and does hundreds of
thousands of gradients, so the allocating form's vector-per-subject is worth
removing there. Everywhere else the allocating form reads better and the
allocation is lost in the adjoint sweep that follows it.
"""
function _laplace_member_values!(shifted::AbstractVector, values::AbstractVector,
    spec::CTSEMLaplaceSpec, Ls::Vector{<:AbstractMatrix}, u::AbstractVector,
    offsets::AbstractVector{Int})
    S = eltype(shifted)
    # Outside the loop's `@inbounds`: a vector short of an index a level
    # shifts -- a stated population value (`CTSEMAnchors`) an entry point did
    # not append (`_laplace_extend`) -- would otherwise be written past its end.
    for level in spec.levels
        isempty(level.re_index) || checkbounds(values, maximum(level.re_index))
    end
    _laplace_nti(offsets) == 0 || (checkbounds(values, maximum(offsets.ti_pos));
        checkbounds(u, offsets.ti_start + _laplace_nti(offsets)))
    copyto!(shifted, values)
    _laplace_level_shift!(shifted, spec, Ls, u, offsets)
    _laplace_ti_shift!(shifted, u, offsets)
    return shifted
end

"""
    _laplace_level_shift!(shifted, spec, Ls, u, offsets)

Adds every level's `L u` for one member to `shifted`, at the parameters the
level moves: `_laplace_member_values!` without the copy of the population
vector and without the missing TI values. Bounds are the caller's to check.
"""
@inline function _laplace_level_shift!(shifted::AbstractVector, spec::CTSEMLaplaceSpec,
    Ls::Vector{<:AbstractMatrix}, u::AbstractVector, offsets::AbstractVector{Int})
    S = eltype(shifted)
    @inbounds for l in eachindex(spec.levels)
        level = spec.levels[l]
        k = nrandomeffects(level)
        r = nlatent(level)
        (k == 0 || r == 0) && continue
        base = offsets[l]
        L = Ls[l]
        # `p` walks the parameters this level moves, `q` the dimensions of its
        # block. They are the same number only for a full-rank level.
        for p in 1:k
            acc = zero(S)
            for q in 1:r
                acc += L[p, q] * u[base + q]
            end
            shifted[level.re_index[p]] += acc
        end
    end
    return shifted
end

"""
    _laplace_ti_shift!(shifted, u, offsets)

A member's missing TI predictor values into its shifted values, each
`mu + sigma * w` from its coordinate `w` in `u` (`CTSEMMemberLayout`): written,
not added, since the position holds nothing else. Nothing for a member with
none.
"""
@inline _laplace_ti_shift!(shifted::AbstractVector, u::AbstractVector,
    offsets::AbstractVector{Int}) = shifted
@inline function _laplace_ti_shift!(shifted::AbstractVector, u::AbstractVector,
    offsets::CTSEMMemberLayout)
    t0 = offsets.ti_start
    @inbounds for t in eachindex(offsets.ti_pos)
        shifted[offsets.ti_pos[t]] = offsets.ti_mu[t] + offsets.ti_sigma[t] * u[t0 + t]
    end
    return shifted
end

"""
    _laplace_ti_chain!(acc, grad, offsets)

The missing TI values' part of `_laplace_loading_chain!`: each value's
coordinate gains `sigma` times the member's gradient at the value's position.
"""
@inline _laplace_ti_chain!(acc::AbstractVector, grad::AbstractVector,
    offsets::AbstractVector{Int}) = acc
@inline function _laplace_ti_chain!(acc::AbstractVector, grad::AbstractVector,
    offsets::CTSEMMemberLayout)
    t0 = offsets.ti_start
    @inbounds for t in eachindex(offsets.ti_pos)
        acc[t0 + t] += offsets.ti_sigma[t] * grad[offsets.ti_pos[t]]
    end
    return acc
end

"""
    _laplace_ti_direction!(dir, offsets, s)

The missing TI values' part of a member's shift along `s` in the unit's
coordinates, added onto `dir` in its raw positions: `sigma` times each value's
coordinate of `s`.
"""
@inline _laplace_ti_direction!(dir::AbstractVector, offsets::AbstractVector{Int},
    s::AbstractVector) = dir
@inline function _laplace_ti_direction!(dir::AbstractVector, offsets::CTSEMMemberLayout,
    s::AbstractVector)
    t0 = offsets.ti_start
    @inbounds for t in eachindex(offsets.ti_pos)
        dir[offsets.ti_pos[t]] += offsets.ti_sigma[t] * s[t0 + t]
    end
    return dir
end

"""
    _laplace_subject_values(values, spec, L, z)

Single-level shorthand: the population vector shifted by one subject's own
effects. The fitting path shifts through `_laplace_member_values`, which takes
any number of levels; this one is reached only by `test_laplace.jl`, as the
readable statement of what that shift is at one level.
"""
function _laplace_subject_values(values::AbstractVector{T}, spec::CTSEMLaplaceSpec,
    L::AbstractMatrix, z::AbstractVector) where {T}
    S = promote_type(T, eltype(L), eltype(z))
    shifted = Vector{S}(undef, length(values))
    copyto!(shifted, values)
    level = spec.levels[1]
    offset = L * z
    @inbounds for j in eachindex(level.re_index)
        shifted[level.re_index[j]] += offset[j]
    end
    return shifted
end

# The worker pool.
#
# Everything in this file that runs in parallel runs on one pool of at most
# `cores` workers, and a worker's identity is *ambient*: it lives in task-local
# storage as a base slot and a budget, and `_laplace_parallel` splits that budget
# among the workers it claims. Nothing is passed down and so nothing can be
# dropped on the way.
#
# That is the point. The previous arrangement threaded a slot and a count through
# eight functions as two separate arguments with independent defaults. A caller
# could supply half of a band, and the half whose absence is *safe* -- the count,
# whose default means "run serially" -- is the one that got dropped. Twice. It
# cost 4.6x down to 1.2x on the primal, with the answer correct throughout, so no
# test could report it. An ambient budget cannot be half-supplied, and a caller
# that forgets to touch it inherits its parent's, which is always within bounds.
#
# Nesting is bounded by construction: a region hands each worker `budget / nw`,
# so the workers alive at any moment never outnumber the pool however deep the
# nesting goes. That is also the `cores` ceiling the caller asked for, held by
# arithmetic rather than by a tuner multiplying two numbers and hoping.
"""Workers the pool may use: the `cores` ceiling, capped by the threads there are."""
@inline function _laplace_pool_size()
    requested = _CTSEM_MAX_CHUNKS[]
    return max(1, requested == 0 ? Threads.nthreads() :
        min(requested, Threads.nthreads()))
end


# Free workspace slots, as a stack behind a lock.
#
# A lock and a `Vector{Int}` rather than anything cleverer: acquisition happens
# a handful of times per parallel region, against subject filters that take
# milliseconds, so contention is irrelevant and being obviously correct is not.
const _LAPLACE_FREE_LOCK = ReentrantLock()
const _LAPLACE_FREE = Int[]

"""The pool size the free stack was built for; 0 until it is built."""
const _LAPLACE_POOL_N = Ref(0)

"""
    _laplace_slot_try_acquire()

A free slot, or `nothing` if none is free *right now*.

Never blocks, and that is the whole safety argument. A region always makes
progress on the slot its own task already holds, so a caller that gets nothing
here runs the work itself rather than waiting for a resource that a task
downstream of it may be holding. There is no cycle to deadlock on.
"""
function _laplace_slot_try_acquire()
    # An unlocked peek first. This reads a length while another task may be
    # pushing or popping, so the answer can be stale -- and both ways of being
    # wrong are harmless. A false "empty" costs a helper this region did not
    # have to take; a false "non-empty" still takes the lock and rechecks.
    # What it buys is the common case: once the pool is exhausted, every region
    # below asks and is refused, and those refusals should not serialise on a
    # lock.
    isempty(_LAPLACE_FREE) && return nothing
    lock(_LAPLACE_FREE_LOCK) do
        isempty(_LAPLACE_FREE) ? nothing : pop!(_LAPLACE_FREE)
    end
end

"""Hand a slot back. Called as soon as a worker runs out of items, not at the
end of the region -- see `_laplace_parallel` for why that timing is the point."""
function _laplace_slot_release(slot::Int)
    lock(_LAPLACE_FREE_LOCK) do
        push!(_LAPLACE_FREE, slot)
    end
    return nothing
end

"""How wide the pool is. An upper bound for sizing per-slot storage, never a
promise that this many workers are available."""
@inline _laplace_pool_width() = max(1, _laplace_pool_size())

"""The slot this task's scratch lives in. Slot 1 unless a pool worker set it."""
@inline _laplace_slot() = get(task_local_storage(), :ctsem_slot, 1)::Int

"""
Whether this task was handed its band by a parallel region, rather than taking
the whole pool as the outermost caller.

Set only by `_laplace_parallel` and `_laplace_partition`, on the tasks they
spawn, and never cleared -- a task is one or the other for its whole life.
"""
@inline _laplace_is_worker() =
    get(task_local_storage(), :ctsem_pool_worker, false)::Bool

"""
Refuse a slot the store does not have, by name.

Restoring a guard that was removed as "unnecessary under the pool". It was not:
the thing it catches is an arithmetic error in the claim, and the pool moved
that arithmetic rather than removing it. Without this the failure is a
`BoundsError` inside a spawned task, wrapped in a `TaskFailedException`, with
nothing in it naming the pool.
"""
@inline function _laplace_check_slot(laplace::CTSEMLaplaceObjective, slot::Integer)
    1 <= slot <= length(laplace.workspaces) && return nothing
    error("laplace worker pool: slot $slot asked for, " *
          "$(length(laplace.workspaces)) exist. The caller reached a parallel " *
          "region without `_laplace_ensure_pool!`, or claimed more workers " *
          "than its band holds.")
end

"""
    _laplace_ensure_pool!(laplace)

Fix the pool size and make sure there is a scratch store per worker.

Called by `_laplace_parallel` and `_laplace_partition`, which are the only two
things that spawn and so the only two that need the store. It used to be the
responsibility of every entry point instead, and three of them did not do it;
each was a slot past the end of a store nothing had sized, and each cost a
suite run to find. A few entry points still call it directly, which is
harmless -- it is idempotent -- and says at the top of the function what state
the rest of it assumes.

Idempotent, and a no-op for a pool worker: a worker returns the band it was
lent and never touches the store, so only the outermost task ever grows the
vector and there is no concurrent `push!` on an array its siblings are
indexing.
"""
function _laplace_ensure_pool!(laplace::CTSEMLaplaceObjective)
    # A worker returns the band it was lent and touches nothing. Only the
    # outermost task grows the vector, so there is no concurrent `push!` on it
    # -- which would be a data race on the backing array while its siblings are
    # indexing it.
    _laplace_is_worker() && return _laplace_pool_width()
    n = _laplace_pool_size()
    while length(laplace.workspaces) < n
        push!(laplace.workspaces, Dict{Any,Any}())
    end
    # The band too, not just the store. Reached only by a non-worker, which is
    # the outermost task by definition, so it takes the whole pool.
    #
    # "Has a band already" was the first test for that and is wrong: a band set
    # on the main task stays there for the rest of the session, so a later call
    # with a different `cores` sized the store to the new pool and kept the old
    # band -- in one direction a band wider than the store, which
    # `_laplace_check_slot` then refused. Being a worker is the thing actually
    # being asked about, so it is what gets recorded.
    task_local_storage(:ctsem_slot, 1)
    # Slot 1 belongs to this task, the root of the evaluation; the rest are the
    # pool.
    #
    # **Rebuilt only when the pool size changes**, and that condition is the
    # whole of the correctness argument. "Only a non-worker reaches here, so no
    # helper can hold a slot" was the first version and it is false: the root
    # task is not a worker, and it runs items itself, so an item whose body
    # opens a nested region brings the root back through here *while its own
    # helpers are still holding slots*. Refilling then hands the same slot to
    # two tasks, which surfaces as two subject evaluations sharing one adjoint
    # tape -- a `BoundsError` indexing a record vector, from inside a spawned
    # task, with nothing in it naming the pool.
    #
    # Slots come back through a `finally`, so the stack is full again between
    # evaluations and there is nothing to reclaim.
    if _LAPLACE_POOL_N[] != n
        lock(_LAPLACE_FREE_LOCK) do
            empty!(_LAPLACE_FREE)
            for slot in n:-1:2
                push!(_LAPLACE_FREE, slot)
            end
            _LAPLACE_POOL_N[] = n
        end
    end
    return n
end


"""
    _laplace_partition(f, laplace, n)

Call `f(mine, w)` once per worker, with a disjoint stride of `1:n` and the
worker's own index, so a reduction can keep one accumulator per worker and sum
them after the join.

For work whose per-item cost is small but whose *setup* is not. The seeded
assembly walks every block of the unit for the members it owns; giving it one
member at a time would be that same walk once per member.

Unlike `_laplace_parallel` this spends the whole budget on one axis, because
the members of a unit are the finest axis there is -- there is nothing below
for a sub-budget to buy.
"""
function _laplace_partition(f, laplace::CTSEMLaplaceObjective, n::Int)
    n <= 0 && return true
    # Sizing the store is this function's job, not its callers'.
    #
    # It used to be "called at the top of every entry point", and two entry
    # points did not: the dense unit Hessian and `ctsem_sample_start`, each
    # of which is reached on an objective this
    # session may never have evaluated -- `ctFitUncertainty(fit, uncertainty =
    # 'sample')` on a reloaded fit builds a fresh one. The band lives on the
    # task and the store lives on the object, so a task carrying a band from
    # an earlier object spawned workers
    # that indexed past this one's empty store. Each was found by a separate
    # forty-minute suite run.
    #
    # Spawning is the only thing that needs the store, and these two functions
    # are the only things that spawn, so putting it here makes the omission
    # unrepresentable rather than merely detected.
    _laplace_ensure_pool!(laplace)
    n == 1 && return f(1:1:1, 1) !== false
    # Take what is idle, then divide among what was actually taken. The count
    # is discovered rather than computed, so nothing here has to know what an
    # item costs -- see `_laplace_parallel` for the argument.
    #
    # Slots are held for the whole region here, unlike there, because each
    # worker gets a fixed stride and works to completion. It is the *choice* of
    # how many workers that has become dynamic, not the division among them.
    #
    # No more than this task's share of the pool where it runs an item of a
    # region beside others (`_laplace_region_share`): chains are such items,
    # and each chain's density a partition. Taking all that was idle, the
    # first chain into a density took the pool and the others filtered every
    # subject on one thread, so the slowest set the pace: four densities of
    # the 1,324-person synthetic pilot at once took 2.8 s at twelve threads,
    # against 1.2 s with each taking its share (local, 2026-12-23).
    want = min(n, _laplace_region_share())
    slots = Int[]
    while length(slots) < want - 1
        slot = _laplace_slot_try_acquire()
        slot === nothing && break
        push!(slots, slot)
    end
    nw = length(slots) + 1
    nw == 1 && return f(1:1:n, 1) !== false
    oks = fill(true, nw)
    try
        Threads.@sync begin
            for (k, slot) in enumerate(slots)
                Threads.@spawn _ctsem_with_scratch() do
                    task_local_storage(:ctsem_pool_worker, true)
                    task_local_storage(:ctsem_slot, slot)
                    oks[k + 1] = f((k + 1):nw:n, k + 1) !== false
                end
            end
            # The caller takes a stride too, on the slot it already holds.
            oks[1] = f(1:nw:n, 1) !== false
        end
    finally
        for slot in slots
            _laplace_slot_release(slot)
        end
    end
    return all(oks)
end

"""
    _laplace_parallel(f, laplace, items)

Run `f(item)` for every item, on the pool, and report whether all succeeded.

`f` returning `false` stops that worker and fails the whole region, which is
how the failure paths here already report. Items are taken from a shared
counter rather than dealt out in advance, so one slow item cannot leave the
rest of the pool idle, and a slot another region hands back joins this one
before its next item (`_laplace_pull!`), so a region that started alone does
not stay alone.

A budget of one runs serially, and so does a single item -- which is what makes
nesting free: the innermost regions of a saturated pool cost nothing but a
branch and a peek at the free slots before each item.
"""
function _laplace_parallel(f, laplace::CTSEMLaplaceObjective, items)
    _laplace_ensure_pool!(laplace)      # see `_laplace_partition`
    return _laplace_parallel(f, items)
end

"""
    _laplace_parallel(f, items)

The same, for a region whose caller has already sized the store.

One caller: the chain runner in `sample_run.jl`, which is generic over a
density closure and has no objective to hand -- deliberately, since that is
what lets it run the same chains whatever their target. It reaches here only
when the caller passed `parallel = true`, which `ctsem_sample_map` does after
sizing the store, so the region below is never the outermost one.

This is the hole the objective argument closes everywhere else, kept open here
on purpose and watched by `_laplace_check_slot`, which turns a slot past the
end into a named error rather than a `BoundsError` inside a task.
"""
function _laplace_parallel(f, items)
    n = length(items)
    n == 0 && return true
    n == 1 && return f(@inbounds items[1]) !== false

    # Alone, a plain loop, until the pool has a slot to give: asked before each
    # item while two are left, one for a helper and one for this task.
    #
    # The shared counter, the failure flag and the task vector are heap
    # allocations and atomic operations *per item*, and a region with no
    # helper needs none of them. That distinction was missing in the first
    # version of this, which routed the alone case through the same machinery:
    # measured on a thirteen-study model it cost 6% at one worker and 32% at
    # five, which is the whole of this design's overhead and none of its
    # purpose. The unlocked peek costs a load.
    #
    # Asked before each item, not once at the start. Asked once, a region that
    # started while the pool was busy ran alone to its end, whatever came free:
    # the refined fit's flagged units each start their points while every slot
    # is busy with other units, and the last few to finish ran their points on
    # one thread each while the rest of the pool waited: 10.8 of 16 cores busy
    # on the map-spread analogue with ten dear units, 14.9 with this (dev2,
    # 2026-11-26).
    done = 0
    while done < n
        if done <= n - 2 && !isempty(_LAPLACE_FREE)
            slot = _laplace_slot_try_acquire()
            slot === nothing || return _laplace_parallel_from(f, items, n, done, slot)
        end
        done += 1
        ok = @inbounds f(items[done])
        ok === false && return false
    end
    return true
end

"""
A parallel region's shared state (`_laplace_parallel`): its items, the counter
they are taken from, the failure flag, and every helper spawned so far, which
any of its workers may add to (`_laplace_recruit!`) and the region's own task
waits for (`_laplace_join!`).
"""
struct _LaplaceRegion{F,I}
    f::F
    items::I
    n::Int
    next::Threads.Atomic{Int}
    # `Atomic`, not a plain `Bool`: several workers may set it, and a shared
    # `Bool` written by several tasks is a race even when they all write the
    # same value.
    failed::Threads.Atomic{Bool}
    helpers::Vector{Task}
    lock::Threads.SpinLock
    # Its workers taking items now: a partition inside an item takes its share
    # of the pool by them (`_laplace_region_share`).
    active::Threads.Atomic{Int}
end

"""
The slots a partition run by this task may hold (`_laplace_partition`): the
pool over the workers of the region whose item this task runs, rounded up,
where it runs one; else the pool. The workers are counted as the partition
starts, so a region's last items, run beside fewer, take more.
"""
function _laplace_region_share()
    r = get(task_local_storage(), :ctsem_region, nothing)
    r === nothing && return typemax(Int)
    return cld(_laplace_pool_size(), max(1, (r::_LaplaceRegion).active[]))
end

"""
    _laplace_parallel_from(f, items, n, done, slot)

`_laplace_parallel`'s items after the first `done`, which its task ran alone,
on the pool: a helper on `slot`, one on every other slot idle now, and any
that comes free later (`_laplace_pull!`), the region's own task working too.
"""
function _laplace_parallel_from(f, items, n::Int, done::Int, slot::Int)
    r = _LaplaceRegion(f, items, n, Threads.Atomic{Int}(done),
        Threads.Atomic{Bool}(false), Task[], Threads.SpinLock(), Threads.Atomic{Int}(0))
    # Whatever is idle right now, and never wait for it.
    #
    # This is the whole change from a computed band. Nothing here predicts how
    # much work an item is, because nothing needs to: a worker that draws a
    # cheap item runs out of items, releases its slot, and the workers still
    # inside an expensive one pick it up before their next item. A study that
    # turns out to sit in an awkward part of the parameter space ends up with
    # more of the pool for exactly as long as it deserves it, and the cost
    # model that used to decide this in advance -- and was wrong by about a
    # factor of two on the thirteen-study affect model -- is gone.
    #
    # One fewer than the items left, because this task is a worker too.
    # Leaving the rest of the pool alone matters: regions nested inside these
    # items need slots, and a loop that grabbed everything would starve them.
    _laplace_recruit!(r, slot)
    taken = 1
    while taken < n - done - 1
        more = _laplace_slot_try_acquire()
        more === nothing && break
        _laplace_recruit!(r, more)
        taken += 1
    end
    # The caller works too, on the slot it already holds, so the region always
    # completes even when the pool is empty.
    #
    # If the caller's share throws -- R asking the call to stop is the usual
    # reason, from a chain's progress checkpoint (interrupt.jl) -- the helpers
    # are told to stop and waited for before the exception goes on. Otherwise
    # they outlive the call that spawned them: its reply reaches R, R removes
    # the file they would have stopped at, and they sample on in the background
    # alongside whatever R asks for next.
    try
        _laplace_pull!(r)
    catch
        r.failed[] = true
        _laplace_join!(r)
        rethrow()
    end
    err = _laplace_join!(r)
    err === nothing || throw(err)
    return !r.failed[]
end

"""
    _laplace_recruit!(r, slot)

A helper for region `r` on `slot`, which it hands back once the region's
items run out. The slot goes in as an *argument*, so each task captures its
own value: a loop reassigning one `slot` variable and closing over it would
give every task the same binding -- the closure-rebinding trap this file has
been caught by twice before -- and hand one workspace to several workers.
"""
function _laplace_recruit!(r::_LaplaceRegion, slot::Int)
    helper = Threads.@spawn _ctsem_with_scratch() do
        task_local_storage(:ctsem_pool_worker, true)
        task_local_storage(:ctsem_slot, slot)
        try
            _laplace_pull!(r)
        catch
            # The others stop at their next item rather than run the region
            # out; the region's own task rethrows this once all have ended.
            r.failed[] = true
            rethrow()
        finally
            # As soon as the queue is empty, not at the end of the region.
            # That timing is what lets a finished worker's slot reach the
            # unit that is still going.
            _laplace_slot_release(slot)
        end
    end
    lock(r.lock)
    try
        push!(r.helpers, helper)
    finally
        unlock(r.lock)
    end
    return nothing
end

"""
    _laplace_join!(r)

Wait for every helper of region `r`, including those helpers spawned while
it waited, and return the first one's failure, or `nothing`. A helper is
listed by the worker that spawns it before that worker can end, so once every
listed helper has ended no more can come.
"""
function _laplace_join!(r::_LaplaceRegion)
    err = nothing
    k = 0
    while true
        lock(r.lock)
        helper = k < length(r.helpers) ? r.helpers[k + 1] : nothing
        unlock(r.lock)
        helper === nothing && break
        k += 1
        try
            wait(helper)
        catch e
            err === nothing && (err = e)
        end
    end
    return err
end

"""
Pull items off region `r`'s counter until they run out or one fails, taking
on a helper first wherever a slot is free and two items are left, so slots
other regions hand back reach this one while it runs.
"""
function _laplace_pull!(r::_LaplaceRegion)
    # Counted among the region's workers while it takes items, and the region
    # named to what its items run (`_laplace_region_share`); the task's own
    # region, if it is a worker of one further out, put back after.
    outer = get(task_local_storage(), :ctsem_region, nothing)
    task_local_storage(:ctsem_region, r)
    Threads.atomic_add!(r.active, 1)
    try
        while !r.failed[]
            if !isempty(_LAPLACE_FREE) && r.n - r.next[] >= 2
                slot = _laplace_slot_try_acquire()
                slot === nothing || _laplace_recruit!(r, slot)
            end
            i = Threads.atomic_add!(r.next, 1) + 1
            i > r.n && break
            if r.f(@inbounds r.items[i]) === false
                r.failed[] = true
                break
            end
        end
    finally
        Threads.atomic_sub!(r.active, 1)
        task_local_storage(:ctsem_region, outer)
    end
    return nothing
end

"""
    _laplace_workspace!(laplace, ::Type{T}, nvalues, slot)

An adjoint workspace for scalar type `T`, cached on the Laplace object.

The engine's own cache holds a single type and rebuilds when it changes, which
is right for its callers (a Hessian call, then ordinary gradients again) and
wrong for this one: an exact outer gradient uses `Float64` for the primal inner
solve and nested duals for the outer sweep, interleaved per subject. Caching
per type turns that thrash into one build per type per model.
"""
function _laplace_workspace!(laplace::CTSEMLaplaceObjective, ::Type{T},
    nvalues::Integer, slot::Integer=_laplace_slot()) where {T}
    # `slot` is the chunk index, not the thread id. A task can migrate between
    # threads at any yield point, so thread-indexed mutable scratch is a race
    # rather than an optimisation -- the same reason `_get_or_init_adjoint_
    # workspaces!` hands one workspace to each chunk.
    _laplace_check_slot(laplace, slot)
    store = laplace.workspaces[slot]
    key = (T, Int(nvalues))
    cached = get(store, key, nothing)
    cached === nothing || return cached
    objective = laplace.objective
    built = CTSEMAdjointWorkspace(T, objective.params, Int(nvalues))
    store[key] = built
    return built
end

"""
    _laplace_scratch_vector!(laplace, V, n, slot, tag)

A reusable vector of length `n`, cached per slot under `tag`, like the adjoint
and filter workspaces beside it.

The member loops used to allocate their working vectors *per member*: the
subject gradient, the seeded input and the shifted parameter vector, three
fresh arrays for every subject of every sweep. That was invisible while the
LAPACK lock dominated threading and is not now. Measured on dev1 at 20 threads,
collection is 28% of a serial gradient and 51% of a sixteen-way one, and it
scales 2.5x where the work scales 6.7x -- so it is collection that sets the
ceiling, and allocation is what collection costs.

Per slot, not per thread, and never shared: a slot belongs to one task for the
duration of a call, which is the contract the worker pool enforces -- a task
holds a band of slots and lends disjoint sub-bands to anything it spawns, so no
two live tasks can name the same one.
"""
function _laplace_scratch_vector!(laplace::CTSEMLaplaceObjective, ::Type{V},
    n::Integer, tag::Symbol, slot::Integer=_laplace_slot()) where {V}
    _laplace_check_slot(laplace, slot)
    store = laplace.workspaces[slot]
    key = (tag, V, Int(n))
    cached = get(store, key, nothing)
    cached === nothing || return cached::Vector{V}
    built = Vector{V}(undef, Int(n))
    store[key] = built
    return built
end

"""
    _laplace_scratch_matrix!(laplace, V, nrow, ncol, tag)

A reusable `nrow` by `ncol` matrix, cached per slot under `tag`.

For results whose shape is fixed by the model rather than by the call --
principally the curvature's per-block jacobian, which is as tall as the whole
unit's random-effect dimension and as wide as one block.
"""
function _laplace_scratch_matrix!(laplace::CTSEMLaplaceObjective, ::Type{V},
    nrow::Integer, ncol::Integer, tag::Symbol,
    slot::Integer=_laplace_slot()) where {V}
    _laplace_check_slot(laplace, slot)
    store = laplace.workspaces[slot]
    key = (tag, V, Int(nrow), Int(ncol))
    cached = get(store, key, nothing)
    cached === nothing || return cached::Matrix{V}
    built = Matrix{V}(undef, Int(nrow), Int(ncol))
    store[key] = built
    return built
end

"""The calling slot's `CTSEMSymEigWork` for dimension `d`."""
function _laplace_scratch_symeig!(laplace::CTSEMLaplaceObjective, d::Integer)
    _laplace_check_slot(laplace, _laplace_slot())
    store = laplace.workspaces[_laplace_slot()]
    key = (:symeig, Int(d))
    cached = get(store, key, nothing)
    cached === nothing || return cached::CTSEMSymEigWork
    built = CTSEMSymEigWork(d)
    store[key] = built
    return built
end

"""
    _laplace_scratch_levels!(laplace, S, Ls, tag)

`Ls` converted to scalar type `S`, in buffers cached per slot.

The curvature's per-block jacobian used to rebuild its whole dual working set on
every evaluation -- the parameter vector, the level factors, and `uu`, which is
as long as all the unit's random effects together. ForwardDiff calls that body
once per chunk of every block, so on a two-hundred-subject unit it was hundreds
of megabytes per Newton step, and the mode solve takes many. Measured at 918 MB
of the 1.44 GB a single gradient allocated, which is 63% of it, and collection
was 58% of the wall clock. Copying into a buffer costs a pass over the vector;
allocating one costs that plus the collector.
"""
function _laplace_scratch_levels!(laplace::CTSEMLaplaceObjective, ::Type{S},
    Ls::Vector{<:AbstractMatrix}, tag::Symbol) where {S}
    _laplace_check_slot(laplace, _laplace_slot())
    store = laplace.workspaces[_laplace_slot()]
    # Keyed by type alone and checked against the shapes, rather than keyed by
    # `size.(Ls)`, which built a vector on every curvature sweep. An objective's
    # levels keep their shapes, so the check passes after the first build.
    key = (tag, S)
    cached = get(store, key, nothing)
    if cached === nothing || !_laplace_same_shapes(cached::Vector{Matrix{S}}, Ls)
        cached = [Matrix{S}(undef, size(L)) for L in Ls]
        store[key] = cached
    end
    out = cached::Vector{Matrix{S}}
    @inbounds for i in eachindex(Ls)
        copyto!(out[i], Ls[i])
    end
    return out
end

function _laplace_same_shapes(a::Vector, b::Vector)
    length(a) == length(b) || return false
    @inbounds for i in eachindex(a)
        size(a[i]) == size(b[i]) || return false
    end
    return true
end

"""
    _laplace_ekf_workspace!(laplace, T, slot)

The filter's own workspace, per chunk rather than per subject.

`ContinuousEKFObjective` caches one workspace on itself, which is right when the
only parallelism partitions subjects -- the Laplace unit loop does, so no two
tasks ever filter the same subject at once. It is *wrong* for a sampler running
several chains at once, where every chain filters every subject: they would
share one set of buffers and quietly corrupt each other's filters.

The workspace depends only on the shared `EKFParameters`, never on the subject,
so one per chunk covers all of them.
"""
function _laplace_ekf_workspace!(laplace::CTSEMLaplaceObjective, ::Type{T},
    slot::Integer=_laplace_slot()) where {T}
    _laplace_check_slot(laplace, slot)
    store = laplace.workspaces[slot]
    key = (:ekf_workspace, T)
    cached = get(store, key, nothing)
    cached === nothing || return cached
    built = _init_continuous_ekf_workspace(T, laplace.objective.params)
    store[key] = built
    return built
end

"""
    _laplace_subject_value_gradient!(gradient, subject_objective, aws, values)

Subject `i`'s log likelihood at `values`, and its gradient with respect to
`values`, written into `gradient`.

This is one subject of the summed adjoint chunk's loop, lifted out because
the Laplace layer needs each subject evaluated at a *different* parameter
vector -- which is exactly what the summed adjoint is built never to have to
do. The two shortcuts that make the summed gradient fast, the shared parameter
layer and the cross-subject Frechet batch, are per-subject-incorrect here, so
the Frechet batch is flushed within the subject.
"""
function _laplace_subject_value_gradient!(gradient::AbstractVector{T},
    subject_objective, aws, values::AbstractVector{T},
    ekf_workspace=nothing, mode::Int=_HYBRID_PROFILE) where {T}
    # Positional, not a keyword: the sampler calls this with `aws` untyped, and
    # a dynamic call with a keyword builds its named tuple on the heap, the
    # workspace copied inside it -- 56 KB an evaluation on gC8.
    # `aws.ekf_ws` rather than the subject's own cached workspace, and
    # `ekf_workspace` overrides both.
    #
    # A workspace depends only on the shared `EKFParameters` and the element
    # type, never on the subject, so the adjoint workspace's is the right one
    # for every subject this task filters -- and being a field of a typed struct
    # it arrives here *concrete*, where the accessor hands back an abstract
    # `ContinuousEKFWorkspace{T}` and makes the forward call below a dynamic
    # dispatch. It is also per task, where the subject's cached one is shared
    # between tasks that filter the same subject, which only a sampler does.
    #
    # An override must have the same type for the same reason, and it does: the
    # sampler builds it from the same `params` and the same `T`.
    ws = ekf_workspace === nothing ? aws.ekf_ws : ekf_workspace::typeof(aws.ekf_ws)
    # The filter's own deviations (`CTSEMHybrid`): their profile unless `mode`
    # asks for something else, and back to the profile afterwards, so a direct
    # filter call on this workspace never inherits a caller's setting.
    ws.hyb.mode = mode
    tape = _tape_reset!(aws.tape)
    # The row this evaluation reads: a sampled TI predictor cell's value is
    # the raw parameter's at `values`, and the forward pass and the group
    # replay (`ctx.tipreds`) must both see it.
    tipreds = _ctsem_tipred_fill!(aws.tipreds, subject_objective.tipreds, values)
    aws.frechet_count = 0
    deferred = aws.defer_frechet
    aws.defer_frechet = false
    try
        local bf, br
        bf = _laplace_mark()
        loglik = _extended_kalman_filter_continuous!(ws, values,
            subject_objective.data, subject_objective.timesteps,
            subject_objective.params, subject_objective.tdpreds,
            tipreds, subject_objective.subject,
            subject_objective.max_timestep, tape, nothing, nothing, subject_objective.relin)
        _laplace_charge!(_LAPLACE_BYTES_FWD, bf)
        isfinite(loglik) || return loglik
        if _growth_unstable(ws)
            _ctsem_forward_subject_gradient!(gradient, subject_objective, values,
                mode, ws.hyb.dfix)
            return loglik
        end
        br = _laplace_mark()
        fill!(aws.theta_bar, zero(T))
        _ctsem_tipred_bar_reset!(aws, subject_objective.tipreds, length(tipreds))
        _ctsem_reverse_tape!(tape, subject_objective.params, aws, aws.n, aws.m,
            CTSEMMixtureReplay(ws, ws.pars, subject_objective.data,
                subject_objective.tdpreds, tipreds))
        fill!(gradient, zero(T))
        _ctsem_parameter_layer!(gradient, aws.theta_bar, tape.subject_values,
            subject_objective.params, aws, subject_objective.tipreds, values)
        _hybrid_scatter_pass!(aws.ekf_ws, gradient, tape.hyb,
            subject_objective.params.hybrid, aws, tape.subject_values,
            subject_objective.tipreds, values)
        _ctsem_tipred_scatter!(gradient, aws, subject_objective.tipreds)
        _laplace_charge!(_LAPLACE_BYTES_REV, br)
        return loglik
    finally
        aws.defer_frechet = deferred
        ws.hyb.mode = _HYBRID_PROFILE
    end
end

"""
    _laplace_member_loglik(aws, so, shifted)

A member's log likelihood at `shifted`, value only, on this task's workspace,
with the deviations its filter integrates (`CTSEMHybrid`) integrated exactly --
their profile less `logdet(M) / 2` (`_HYBRID_FULL`) -- so that it is the
integrand over the unit's effects: what quadrature, the continuation and SAEM
integrate, where the Laplace layer takes the profile. Without such deviations
it is the subject's own value. A barrier on `aws`, which arrives untyped from
the slot's cache: read from it directly, its inline `ekf_ws` was copied to the
heap for every member, 700 bytes a call on gC8.
"""
@noinline function _laplace_member_loglik(aws, so, shifted)
    hb = aws.ekf_ws.hyb
    hb.mode = _HYBRID_FULL
    try
        return _ekf_run(aws.ekf_ws, so, shifted,
            _ctsem_tipred_fill!(aws.tipreds, so.tipreds, shifted), nothing)
    finally
        hb.mode = _HYBRID_PROFILE
    end
end

"""
    ctsem_set_hybrid_term!(laplace, term)

Which Laplace term an objective takes where its filter integrates deviations
(`CTSEMHybrid`), and returns the previous one (the objective's `hybrid_term`).

`:twostep`, the default: the deviations as their exact integral given the
unit's coordinates (`_HYBRID_FULL`), Laplace then over the coordinates alone
-- its mode, curvature and gradient all of that integrand. `:onestep`: Laplace
over the coordinates and the deviations together, the layer's term: the
profile's mode and curvature, with the deviations' `logdet(M) / 2` added at
that mode. The two are equal wherever the deviations' posterior precision does
not depend on the coordinates (every coordinate a mean effect); elsewhere the
one-step term leaves out that dependence's curvature. On the Bursti-CT-VAR (a
person's random drift beside burst intercepts the filter integrates) that left
it 12 nats above the integral over 500 persons, two-step 0.6 below, and the
burst variance 40% low against the posterior mean
(review/LAPLACE-intercepts-beside-random-dynamics-2026-11-17.md). R asks for
`:onestep` where a comparison crosses a model the filter cannot integrate
(`.ctLaplaceTerm()`).
"""
function ctsem_set_hybrid_term!(laplace::CTSEMLaplaceObjective, term)
    t = Symbol(term)
    t in (:twostep, :onestep) ||
        throw(ArgumentError("the hybrid term is :twostep or :onestep"))
    old = laplace.hybrid_term
    laplace.hybrid_term = t
    return old
end
export ctsem_set_hybrid_term!

"""What the Laplace term's passes ask each member's filter for the deviations
it integrates: their exact integral (`_HYBRID_FULL`) or their profile."""
@inline _laplace_hmode(laplace::CTSEMLaplaceObjective) =
    laplace.hybrid_term === :twostep && _hybrid_on(laplace.objective.params.hybrid) ?
        _HYBRID_FULL : _HYBRID_PROFILE

"""Whether the Laplace term is the one-step one over coordinates and
integrated deviations together: the hybrid on and its term the profile's,
which the soft-direction quadrature then decides and scores in joint
coordinates (hybrid_joint.jl)."""
@inline _laplace_joint_hybrid(laplace::CTSEMLaplaceObjective) =
    laplace.hybrid_term === :onestep && _hybrid_on(laplace.objective.params.hybrid)

################################################################################
# Factorizing a unit's curvature without forming it
################################################################################
#
# A unit's curvature couples two blocks only when some member depends on both,
# and with strict nesting that happens only when one block contains the other.
# So the nonzero couplings of a block are exactly its ancestors, the sparsity
# pattern is a tree, and eliminating blocks innermost-first produces *no
# fill-in*: every Schur update lands on ancestor-ancestor couplings that were
# already nonzero.
#
# That gives `sum_b k_b^3` work instead of `dim(u)^3`, which for a study of `n`
# subjects is linear rather than cubic in `n`. The larger gain is memory: a
# study of 2000 subjects with two effects each has `dim(u) ~ 4000`, and a dense
# curvature for it is 128 MB *per unit*, held for every unit across the whole
# fit. The block form stores `sum_b k_b^2` plus the couplings, which is
# kilobytes.
#
# `CTSEMBlockMatrix` is symmetric and only the lower side is kept: `diag[b]` is
# the block's own `k_b x k_b` piece and `coupling[b][t]` is the coupling to
# `blocks[b].ancestors[t]`, stored as `k_b x k_a`.

"""The stand-in a failed or order-1 sweep returns where a matrix would go."""
const _LAPLACE_NO_MATRIX = zeros(Float64, 0, 0)

"""
Symmetric block curvature for one unit, stored by block rather than densely.

Generic in its element type because the outer gradient differentiates through
the factorization: the nested route evaluates the log determinant with dual
numbers, so every step below has to work for those as readily as for `Float64`.
"""
struct CTSEMBlockMatrix{T}
    diag::Vector{Matrix{T}}
    coupling::Vector{Vector{Matrix{T}}}
end

"""A block matrix's copy, to keep past the slot scratch it was formed in."""
_laplace_copy_blockmatrix(M::CTSEMBlockMatrix{T}) where {T} =
    CTSEMBlockMatrix{T}([copy(b) for b in M.diag],
        [[copy(c) for c in row] for row in M.coupling])

"""`M` copied into `dest`, a block matrix of the same shape."""
function _laplace_copy_blockmatrix!(dest::CTSEMBlockMatrix, M::CTSEMBlockMatrix)
    for b in eachindex(M.diag)
        copyto!(dest.diag[b], M.diag[b])
        for t in eachindex(M.coupling[b])
            copyto!(dest.coupling[b][t], M.coupling[b][t])
        end
    end
    return dest
end

"""An all-zero block matrix shaped for one unit."""
function CTSEMBlockMatrix(::Type{T}, blocks::Vector{CTSEMLaplaceBlock}) where {T}
    diag = [zeros(T, b.size, b.size) for b in blocks]
    coupling = [[zeros(T, b.size, blocks[a].size) for a in b.ancestors]
                for b in blocks]
    return CTSEMBlockMatrix{T}(diag, coupling)
end

CTSEMBlockMatrix(blocks::Vector{CTSEMLaplaceBlock}) =
    CTSEMBlockMatrix(Float64, blocks)

"""
    _laplace_scratch_blockmatrix!(laplace, T, U, blocks, tag)

A block matrix shaped for unit `U`, cached per slot under `tag`.

The curvature builds one of these per Newton step, and the mode solve takes
many steps per evaluation -- on two hundred subjects that is two hundred small
matrices plus their couplings, thrown away and rebuilt each time. Every entry
is written before the matrix is read, block by block over every level, so
reusing the storage cannot carry a value forward; if a block fails, the caller
abandons the whole curvature rather than reading a partial one.

Keyed by the unit's shape (`_laplace_shape_key`): a unit of one block shares
it with every unit of that size, and any other unit holds its own. A worker
holds one per unit it is given, and the pool strides units across workers
deterministically, so the total held is the unit count rather than units times
workers.
"""
function _laplace_scratch_blockmatrix!(laplace::CTSEMLaplaceObjective, ::Type{T},
    U::Integer, blocks::Vector{CTSEMLaplaceBlock}, tag::Symbol) where {T}
    _laplace_check_slot(laplace, _laplace_slot())
    store = laplace.workspaces[_laplace_slot()]
    key = _laplace_shape_key(tag, T, U, blocks)
    cached = get(store, key, nothing)
    if cached !== nothing
        c = cached::CTSEMBlockMatrix{T}
        # A layout other than the unit's own (the soft-quadrature term's joint
        # coordinates) can share a key with it; what does not fit is replaced.
        _laplace_blocks_fit(c.diag, c.coupling, blocks) && return c
    end
    built = CTSEMBlockMatrix(T, blocks)
    store[key] = built
    return built
end

"""Reassemble a block matrix densely. Testing and small-unit use only."""
_laplace_block_dense(M::CTSEMBlockMatrix{T}, blocks::Vector{CTSEMLaplaceBlock},
    dim::Integer) where {T} = _laplace_block_dense!(zeros(T, dim, dim), M, blocks)

"""`_laplace_block_dense` into `out`, which is overwritten."""
function _laplace_block_dense!(out::AbstractMatrix, M::CTSEMBlockMatrix,
    blocks::Vector{CTSEMLaplaceBlock})
    fill!(out, zero(eltype(out)))
    for (b, block) in enumerate(blocks)
        rows = (block.offset + 1):(block.offset + block.size)
        out[rows, rows] .= M.diag[b]
        for (t, a) in enumerate(block.ancestors)
            cols = (blocks[a].offset + 1):(blocks[a].offset + blocks[a].size)
            out[rows, cols] .= M.coupling[b][t]
            out[cols, rows] .= transpose(M.coupling[b][t])
        end
    end
    return out
end

"""
Take the block form of a dense symmetric matrix.

The pruned route's small unit of several blocks returns through here
(`_laplace_unit_curvature_pruned`), so this is not test-only however much it
reads like it.
"""
function _laplace_block_of(dense::AbstractMatrix{T},
    blocks::Vector{CTSEMLaplaceBlock}) where {T}
    M = CTSEMBlockMatrix(T, blocks)
    for (b, block) in enumerate(blocks)
        rows = (block.offset + 1):(block.offset + block.size)
        copyto!(M.diag[b], view(dense, rows, rows))
        for (t, a) in enumerate(block.ancestors)
            cols = (blocks[a].offset + 1):(blocks[a].offset + blocks[a].size)
            copyto!(M.coupling[b][t], view(dense, rows, cols))
        end
    end
    return M
end

"""
Whether unit `U`'s inner solve holds its curvature dense between exact ones
(`_laplace_newton_unit_mode`'s SR1 updates, the anchors' kept curvature): one
block, or one member, whose blocks are then a chain and their diagonals and
couplings the whole matrix. A person alone in a study is two blocks of one
member, and held block-sparse it formed the exact curvature at every Newton
step (the affect pilot's 486 such units, 1.3 times their cost as persons).
"""
_laplace_dense_unit(laplace::CTSEMLaplaceObjective, U::Integer) =
    length(laplace.units.blocks[U]) == 1 || length(laplace.units.members[U]) == 1

"""`M` as the dense `out`, for a `_laplace_dense_unit`."""
_laplace_dense_of!(out::Matrix{Float64}, M::CTSEMBlockMatrix{Float64},
    blocks::Vector{CTSEMLaplaceBlock}) = length(blocks) == 1 ?
    copyto!(out, M.diag[1]) : _laplace_block_dense!(out, M, blocks)

"""The dense `dense` into `M`'s blocks, in place: `_laplace_dense_of!`'s inverse."""
function _laplace_block_from_dense!(M::CTSEMBlockMatrix{Float64},
    dense::Matrix{Float64}, blocks::Vector{CTSEMLaplaceBlock})
    length(blocks) == 1 && return (copyto!(M.diag[1], dense); M)
    for (b, block) in enumerate(blocks)
        rows = (block.offset + 1):(block.offset + block.size)
        M.diag[b] .= view(dense, rows, rows)
        for (t, a) in enumerate(block.ancestors)
            cols = (blocks[a].offset + 1):(blocks[a].offset + blocks[a].size)
            M.coupling[b][t] .= view(dense, rows, cols)
        end
    end
    return M
end

"""The Cholesky type `_laplace_block_factor` produces for element type `T`."""
# The engine's own factorization, not `LinearAlgebra.Cholesky`: this runs once
# per block per Newton step per subject, inside the threaded subject loop, and
# LAPACK's per-call lock is what stopped that loop from threading (see
# small_linalg.jl). The blocks are the size of a subject's random effects.
const _LaplaceCholesky{T} = CTSEMCholesky{T,Matrix{T}}

"""One unit's factorized curvature: the per-block Choleskys and the eliminated
couplings, exactly what `_laplace_block_solve` and `_laplace_selected_inverse`
consume. Named because it is held one per unit for a whole evaluation and a
`Vector{Any}` of them makes every solve a dynamic dispatch."""
const _LaplaceFactorization{T} =
    Tuple{Vector{_LaplaceCholesky{T}},Vector{Vector{Matrix{T}}}}

"""
Storage for a factorization nobody keeps -- a Newton step's, used for one solve
and dropped: the per-block copies `_laplace_block_factor` factors in place, the
eliminated couplings, and the factors. One per slot and unit shape
(`_laplace_factor_store!`); the primal's factorization, which the gradient
phase reads, never uses one.
"""
struct _LaplaceFactorStore{T}
    diag::Vector{Matrix{T}}
    coupling::Vector{Vector{Matrix{T}}}
    factors::Vector{_LaplaceCholesky{T}}
end

function _LaplaceFactorStore{T}(blocks::Vector{CTSEMLaplaceBlock}) where {T}
    M = CTSEMBlockMatrix(T, blocks)
    return _LaplaceFactorStore{T}(M.diag, M.coupling,
        Vector{_LaplaceCholesky{T}}(undef, length(blocks)))
end

"""
A per-slot scratch key for something shaped like unit `U`: by size alone for a
unit of one block with nothing above it -- every unit of a single-level model --
so all units of that size share one, and by unit otherwise.
"""
_laplace_shape_key(tag::Symbol, ::Type{T}, U::Integer,
    blocks::Vector{CTSEMLaplaceBlock}) where {T} =
    length(blocks) == 1 && isempty(blocks[1].ancestors) ?
        (tag, T, :single, blocks[1].size) : (tag, T, :unit, Int(U))

# The working arrays `_laplace_block_factor` factors into: copies of `M`'s
# blocks, fresh or the store's. `factors` is concretely typed, not `Vector{Any}`:
# `factors[b] \ x` and `logdet(factors[b])` are called once per block per solve,
# and through an `Any` element every one of them is a dynamic dispatch.
function _laplace_factor_buffers(M::CTSEMBlockMatrix{T}, nb::Int, ::Nothing) where {T}
    return ([copy(d) for d in M.diag], [[copy(c) for c in row] for row in M.coupling],
        Vector{_LaplaceCholesky{T}}(undef, nb))
end

function _laplace_factor_buffers(M::CTSEMBlockMatrix{T}, nb::Int,
    store::_LaplaceFactorStore{T}) where {T}
    for b in 1:nb
        copyto!(store.diag[b], M.diag[b])
        for t in eachindex(M.coupling[b])
            copyto!(store.coupling[b][t], M.coupling[b][t])
        end
    end
    return (store.diag, store.coupling, store.factors)
end

"""
The calling slot's `_LaplaceFactorStore` for `blocks` -- unit `U`'s own unless
the caller factors another layout of it, as the soft-quadrature term does in joint
coordinates (`_hybrid_joint_soft_quadrature`), whose one block also spans the deviations
the filter integrates. A cached store that does not fit `blocks` is replaced.
"""
function _laplace_factor_store!(laplace::CTSEMLaplaceObjective, ::Type{T},
    U::Integer, blocks::Vector{CTSEMLaplaceBlock}=laplace.units.blocks[U]) where {T}
    _laplace_check_slot(laplace, _laplace_slot())
    store = laplace.workspaces[_laplace_slot()]
    key = _laplace_shape_key(:factor_store, T, U, blocks)
    cached = get(store, key, nothing)
    if cached !== nothing
        c = cached::_LaplaceFactorStore{T}
        _laplace_blocks_fit(c.diag, c.coupling, blocks) && return c
    end
    built = _LaplaceFactorStore{T}(blocks)
    store[key] = built
    return built
end

"""Whether block storage `diag`, `coupling` is shaped for `blocks`."""
function _laplace_blocks_fit(diag::Vector, coupling::Vector,
    blocks::Vector{CTSEMLaplaceBlock})
    length(diag) == length(blocks) == length(coupling) || return false
    @inbounds for (b, block) in enumerate(blocks)
        size(diag[b]) == (block.size, block.size) || return false
        length(coupling[b]) == length(block.ancestors) || return false
        for (t, a) in enumerate(block.ancestors)
            size(coupling[b][t]) == (block.size, blocks[a].size) || return false
        end
    end
    return true
end

"""
    _laplace_block_factor(M, blocks)

Eliminate the blocks innermost-first, returning
`(ok, logdet, factors, coupling)`.

`factors` holds, per block, the Cholesky of its diagonal *after* every
descendant has been eliminated into it, and the couplings that were used --
enough to solve with. `ok` is false if any diagonal failed to factorize, which
is how a curvature that is not positive definite reports itself here.

The Schur update `A -= B' D^-1 B` is applied to the ancestor couplings, and
because a block's ancestors form a chain, every entry it touches is one that
was already nonzero. That is the no-fill-in property, and it is why this stays
linear in the number of members.
"""
function _laplace_block_factor(M::CTSEMBlockMatrix{T},
    blocks::Vector{CTSEMLaplaceBlock};
    store::Union{Nothing,_LaplaceFactorStore{T}}=nothing) where {T}
    nb = length(blocks)
    # Copies of the blocks to factor in place: fresh where the caller keeps the
    # factorization (the primal's, read by the gradient phase), a store's where
    # it does not -- a Newton step uses its factors once. Assigned once, from a
    # function: the comprehension below captures `coupling`, and a captured
    # name assigned in two branches is boxed.
    diag, coupling, factors = _laplace_factor_buffers(M, nb, store)
    total = zero(T)
    for b in 1:nb
        # In place on this function's own copy of the block, which nothing
        # reads once it is factored -- the factor keeps it. Symmetrising into
        # a new matrix and then copying that was two more allocations per block
        # per evaluation (gC8: 2,400 a Laplace gradient).
        f = _ctsem_cholesky(_laplace_symmetrise!(diag[b]), size(diag[b], 1))
        issuccess(f) || return (false, T(NaN), factors, coupling)
        # Numerically singular counts as failure, so the caller shifts it.
        #
        # `issuccess` asks whether the matrix is positive definite, not whether
        # it can be inverted usefully, and a block that is barely definite
        # factorizes happily and then gives an enormous inverse. The outer
        # gradient goes through exactly that inverse -- the implicit function
        # theorem step in `_laplace_dual_unit_mode` -- so the *value* at such a
        # point is fine while the *gradient* overflows to Inf. Trial points
        # were then rejected for a non-finite gradient, 67 of them in one
        # 25-subject fit, and the line search ran out of room and stopped 0.6
        # log units short with a gradient of 11.
        #
        # The test is on the Cholesky diagonal, which costs one pass over it,
        # and the threshold corresponds to a condition number around 1e15 --
        # so this fires where the inverse has no significant digits left, and
        # not on a merely awkward model.
        # The diagonal's extremes by a loop: `diag(f.factors)` was a vector per
        # block per factorization.
        let F = f.factors, k = size(F, 1)
            if k > 0
                lo = hi = abs(F[1, 1])
                @inbounds for i in 2:k
                    lo = min(lo, abs(F[i, i]))
                    hi = max(hi, abs(F[i, i]))
                end
                hi > 0 && lo <= sqrt(eps(real(float(one(T))))) * hi &&
                    return (false, T(NaN), factors, coupling)
            end
        end
        factors[b] = f
        total += logdet(f)
        ancestors = blocks[b].ancestors
        isempty(ancestors) && continue
        # W = D^-1 B for this block's couplings, then push B' W into the
        # ancestor-ancestor entries.
        W = [f \ coupling[b][t] for t in eachindex(ancestors)]
        for t in eachindex(ancestors)
            a = ancestors[t]
            # `_ctsem_mulTN!`, not `transpose(B) * W`: that is OpenBLAS's
            # `dgemm_tn`, which takes a process-wide lock on every call.
            update = _ctsem_mulTN!(similar(W[t], size(coupling[b][t], 2), size(W[t], 2)),
                coupling[b][t], W[t])
            diag[a] .-= _laplace_symmetrise!(update)
            for s in eachindex(ancestors)
                s == t && continue
                c = ancestors[s]
                # Where does the (a, c) coupling live? One of them is an
                # ancestor of the other; the update belongs on the lower one's
                # row.
                slot = findfirst(==(c), blocks[a].ancestors)
                if slot !== nothing
                    _ctsem_mulTN!(coupling[a][slot], coupling[b][t], W[s], -1, true)
                end
            end
        end
    end
    return (true, total, factors, coupling)
end

@inline _laplace_symmetrise(A) = (A .+ transpose(A)) ./ 2

"""`A` overwritten by `(A + A') / 2`, and returned."""
function _laplace_symmetrise!(A::AbstractMatrix)
    n = size(A, 1)
    @inbounds for j in 1:n, i in (j + 1):n
        v = (A[i, j] + A[j, i]) / 2
        A[i, j] = v
        A[j, i] = v
    end
    return A
end

"""
    _laplace_selected_inverse(factors, elim, blocks)

The entries of `C = inv(M)` that lie in `M`'s own sparsity pattern: every
block's diagonal, and every block's coupling to each of its ancestors.

This is the Takahashi recursion. Writing the factorization as `M = L D L'` with
unit lower `L`, the below-diagonal entries for block `b` are
`L[a,b] = B[b,a]' inv(D_b)` over `a` in `anc(b)`, and then, taking blocks from
the outermost inwards,

    C[anc(b), b] = -C[anc(b), anc(b)] L[anc(b), b]
    C[b, b]      = inv(D_b) - L[anc(b), b]' C[anc(b), b]

The recursion closes on the stored pattern rather than spilling outside it: the
ancestors of a block form a chain, so for two of them one is an ancestor of the
other and their coupling is already a stored entry. Nothing dense is ever
formed, which is the whole point -- `C` itself is dense for an arrow matrix,
and only these selected entries are wanted.

They are wanted because `dH/dtheta` is block sparse, so

    tr(C dH/dtheta) = sum_b tr(C[b,b] dH[b,b]/dtheta)
                    + 2 sum_b sum_{a in anc(b)} tr(C[a,b] dH[b,a]/dtheta)

and every term needs only an entry this returns.

Returns `(diag, coupling)` shaped exactly like the `CTSEMBlockMatrix` it
inverts: `diag[b]` is `C[b,b]` and `coupling[b][t]` is `C[b, anc(b)[t]]`.
"""
function _laplace_selected_inverse(factors, elim, blocks::Vector{CTSEMLaplaceBlock})
    nb = length(blocks)
    Cdiag = [zeros(Float64, b.size, b.size) for b in blocks]
    Ccoup = [[zeros(Float64, b.size, blocks[a].size) for a in b.ancestors]
             for b in blocks]

    # Where block `a`'s coupling to block `c` is stored, and whether it needs
    # transposing to read as `C[a, c]`.
    function entry(a::Int, c::Int)
        a == c && return (:diag, a, 0, false)
        slot = findfirst(==(c), blocks[a].ancestors)
        slot !== nothing && return (:coup, a, slot, false)
        slot = findfirst(==(a), blocks[c].ancestors)
        slot !== nothing && return (:coup, c, slot, true)
        return (:none, 0, 0, false)
    end
    function readC(a::Int, c::Int)
        kind, i, t, flip = entry(a, c)
        kind === :diag && return Cdiag[i]
        kind === :coup && return flip ? transpose(Ccoup[i][t]) : Ccoup[i][t]
        # Outside the pattern. Two blocks with no ancestor relation never
        # couple in `M`, and no term of the trace above asks for them.
        return zeros(Float64, blocks[a].size, blocks[c].size)
    end

    for b in nb:-1:1
        ancestors = blocks[b].ancestors
        Dinv = inv(factors[b])
        if isempty(ancestors)
            Cdiag[b] .= _laplace_symmetrise(Dinv)
            continue
        end
        # L[a, b] = B[b,a]' inv(D_b), as a k_a x k_b block.
        Lb = [transpose(elim[b][t]) * Dinv for t in eachindex(ancestors)]
        # C[anc, b] = -C[anc, anc] L[anc, b], accumulated over the ancestor set.
        for t in eachindex(ancestors)
            a = ancestors[t]
            acc = zeros(Float64, blocks[a].size, blocks[b].size)
            for sidx in eachindex(ancestors)
                c = ancestors[sidx]
                acc .+= readC(a, c) * Lb[sidx]
            end
            Ccoup[b][t] .= .-transpose(acc)
        end
        # C[b,b] = inv(D_b) - L[anc,b]' C[anc,b]
        acc = copy(Dinv)
        for t in eachindex(ancestors)
            acc .-= transpose(Lb[t]) * transpose(Ccoup[b][t])
        end
        Cdiag[b] .= _laplace_symmetrise(acc)
    end
    return (Cdiag, Ccoup)
end

"""
`_laplace_selected_inverse` for the seeded gradient, which reads it and drops
it: for a unit of one block, `C = sym(inv(D))` into the slot's storage by the
same column solves `inv` makes; any other unit takes the general route.
"""
function _laplace_selected_inverse_scratch!(laplace::CTSEMLaplaceObjective,
    U::Integer, factors, elim, blocks::Vector{CTSEMLaplaceBlock})
    (length(blocks) == 1 && isempty(blocks[1].ancestors)) ||
        return _laplace_selected_inverse(factors, elim, blocks)
    k = blocks[1].size
    C = _laplace_scratch_blockmatrix!(laplace, Float64, U, blocks, :sg_C)
    Dinv = _laplace_scratch_matrix!(laplace, Float64, k, k, :sg_Dinv)
    e = fill!(_laplace_scratch_vector!(laplace, Float64, k, :sg_unit), 0.0)
    @inbounds for j in 1:k
        e[j] = 1.0
        ldiv!(view(Dinv, :, j), factors[1], e)
        e[j] = 0.0
    end
    Cd = C.diag[1]
    @inbounds for j in 1:k, i in 1:k
        Cd[i, j] = (Dinv[i, j] + Dinv[j, i]) / 2
    end
    return (C.diag, C.coupling)
end

"""
    _laplace_block_solve(factors, coupling, blocks, rhs)

Solve `M x = rhs` using the factorization above, by forward substitution over
the elimination order and back substitution against it.
"""
function _laplace_block_solve(factors, coupling, blocks::Vector{CTSEMLaplaceBlock},
    rhs::Vector{T}) where {T}
    nb = length(blocks)
    # One block with nothing above it -- every single-level unit -- is one
    # solve; the elimination below is the same solve with five temporaries
    # round it, once per Newton step.
    nb == 1 && blocks[1].size == length(rhs) && return factors[1] \ rhs
    y = [rhs[(blocks[b].offset + 1):(blocks[b].offset + blocks[b].size)] for b in 1:nb]
    # Forward: subtract each eliminated block's contribution from its ancestors.
    for b in 1:nb
        w = factors[b] \ y[b]
        for (t, a) in enumerate(blocks[b].ancestors)
            y[a] .-= transpose(coupling[b][t]) * w
        end
    end
    # Back: solve outermost-first, substituting into the blocks beneath.
    x = [zeros(T, blocks[b].size) for b in 1:nb]
    for b in nb:-1:1
        acc = copy(y[b])
        for (t, a) in enumerate(blocks[b].ancestors)
            acc .-= coupling[b][t] * x[a]
        end
        x[b] = factors[b] \ acc
    end
    out = zeros(T, sum(b.size for b in blocks; init=0))
    for b in 1:nb
        out[(blocks[b].offset + 1):(blocks[b].offset + blocks[b].size)] .= x[b]
    end
    return out
end

"""`_laplace_block_solve` into `out`; for a single block, with nothing built."""
function _laplace_block_solve!(out::AbstractVector, factors, coupling,
    blocks::Vector{CTSEMLaplaceBlock}, rhs::Vector)
    length(blocks) == 1 && blocks[1].size == length(rhs) &&
        return ldiv!(out, factors[1], rhs)
    return copyto!(out, _laplace_block_solve(factors, coupling, blocks, rhs))
end

"""
    _laplace_negate_definite(H)

`(-H, was_negative_definite)` with `-H` made positive definite if it was not.

`H` is the inner curvature, which the approximation requires to be negative
definite: `-H` is the precision matrix of the Gaussian being fitted to the
integrand, and its determinant is the approximation's normalizing constant. A
non-negative-definite `H` means the point is not a maximum, which happens on
the way to one and can happen at one for a badly identified model. Shifting the
diagonal is the standard repair; reporting that it happened is what keeps it
from being a silent change of objective.
"""
function _laplace_negate_definite(H::AbstractMatrix{T}) where {T}
    negated = -(H .+ transpose(H)) ./ 2
    size(negated, 1) == 0 && return (true, negated)
    factorization = cholesky(Symmetric(negated); check=false)
    issuccess(factorization) && return (true, negated)
    shift = sqrt(eps(real(float(one(T)))))
    scale = maximum(abs, diag(negated))
    scale = isfinite(scale) && scale > 0 ? scale : one(real(float(one(T))))
    for _ in 1:30
        candidate = negated + (shift * scale) * I
        if issuccess(cholesky(Symmetric(candidate); check=false))
            return (false, candidate)
        end
        shift *= 10
    end
    return (false, negated + (scale + one(scale)) * I)
end

################################################################################
# One unit, one latent vector
################################################################################

"""
    _laplace_unit_loglik_value(laplace, U, values, Ls, u, aws, gradient)

`_laplace_unit_loglik_gradient`'s `value` and `hlogdet` over every member, by
one forward pass a member, with `gradient` (empty) handed back as its
gradient: for a unit with no coordinate, whose gradient in `u` has no entries,
and the probes' screen, which must read the integrand the mode was found on
(`_laplace_hmode`). The reverse sweep that gradient took was a third of such a
unit's term, and the mode solve's sweep another third.
"""
function _laplace_unit_loglik_value(laplace::CTSEMLaplaceObjective, U::Integer,
    values::AbstractVector{T}, Ls::Vector{<:AbstractMatrix}, u::AbstractVector{T},
    aws, gradient::AbstractVector;
    positions=eachindex(laplace.units.members[U]),
    each::AbstractVector{Float64}=Float64[]) where {T}
    spec = laplace.spec
    units = laplace.units
    members = units.members[U]
    shift = _laplace_scratch_vector!(laplace, T, length(values), :loglik_shift)
    total = zero(T)
    hsum = zero(T)
    mode = _laplace_hmode(laplace)
    whl = mode == _HYBRID_FULL ? zero(T) : one(T)
    hb = aws.ekf_ws.hyb
    hb.mode = mode
    try
        # `positions`: the members summed, all by default; `each`, where given,
        # takes each one's log likelihood (`_laplace_probe_nested`).
        for m in positions
            i = members[m]
            so = laplace.objective.subject_objectives[i]
            shifted = _laplace_member_values!(shift, values, spec, Ls, u, units.offsets[U][m])
            loglik = _ekf_run(aws.ekf_ws, so, shifted,
                _ctsem_tipred_fill!(aws.tipreds, so.tipreds, shifted), nothing)
            isfinite(loglik) || return (value=loglik, gradient=gradient, hlogdet=zero(T))
            isempty(each) || (each[m] = loglik)
            total += loglik
            hsum += whl * hb.half_logdet
        end
    finally
        hb.mode = _HYBRID_PROFILE
    end
    return (value=total, gradient=gradient, hlogdet=hsum)
end

"""
    _laplace_unit_loglik_gradient(laplace, U, values, Ls, u, aws, positions)

The summed *process* log likelihood of the given member positions and its
gradient with respect to `u`, and `hlogdet`, the summed `logdet(M) / 2` of the
deviations the members' filters integrate (`CTSEMHybrid`; zero without), whose
profile the log likelihood holds -- without the `-u'u/2` term, which belongs to the
unit as a whole rather than to any member.

Restricting the member set is what makes the blocked curvature below cheap. It
is exact, not an approximation: a member outside the set has no dependence on
the block being differentiated, so its second derivative with respect to that
block is structurally zero rather than merely small.
"""
function _laplace_unit_loglik_gradient(laplace::CTSEMLaplaceObjective, U::Integer,
    values::AbstractVector{T}, Ls::Vector{<:AbstractMatrix}, u::AbstractVector{T},
    aws, positions, into::Union{Nothing,AbstractVector}=nothing,
    mode::Int=_laplace_hmode(laplace), hook=nothing;
    chains::Union{Nothing,Vector{Float64}}=nothing,
    chain_start::Union{Nothing,Vector{Int}}=nothing) where {T}
    spec = laplace.spec
    units = laplace.units
    members = units.members[U]
    # The deviations' `logdet(M) / 2` still to be taken off the value: none
    # where the value is their integral.
    whl = mode == _HYBRID_FULL ? zero(T) : one(T)

    # One member's contribution, into the accumulators the caller hands it.
    # Unlike the seeded assembly these are *reductions*, not per-member columns:
    # every member of a block adds into that block's slice of `u`, which is
    # exactly the coupling that makes the unit one integral. So a task gets its
    # own `inner` and its own total, and they are summed after the join.
    one! = function (m, ws, grad, shift, acc_inner)
        local i, offsets, shifted, loglik
        i = members[m]
        offsets = units.offsets[U][m]
        shifted = _laplace_member_values!(shift, values, spec, Ls, u, offsets)
        # `hook`: what a caller reads from, or hands to, each member's filter
        # around its pass (`_hybrid_before!`, `_hybrid_after!`).
        _hybrid_before!(hook, m, ws)
        loglik = _laplace_subject_value_gradient!(grad,
            laplace.objective.subject_objectives[i], ws, shifted, nothing, mode)
        isfinite(loglik) || return loglik
        _hybrid_after!(hook, m, ws, u)
        _laplace_loading_chain!(acc_inner, grad, spec, Ls, offsets)
        # Each member's own share on its chain's coordinates, for the inner
        # solve's partitioned updates (`_LaplacePSR1`).
        chains === nothing || _laplace_member_chain_out!(chains, chain_start[m], grad,
            spec, Ls, offsets)
        return loglik
    end

    # A range or vector is indexed as it is; anything else is collected.
    pos = positions isa AbstractVector{<:Integer} ? positions : collect(positions)
    npos = length(pos)
    # "Is anyone free", not "is the pool wide". Those differ whenever the pool
    # is fully committed above this call -- which is the normal state of a
    # nested region -- and asking the wrong one takes the parallel path with no
    # helpers: four per-slot arrays allocated, a partition entered, a single
    # worker doing all of it, and the reduction run anyway. Measured at 43% on
    # a thirteen-study model at five workers.
    if _laplace_pool_width() <= 1 || npos < 2 || isempty(_LAPLACE_FREE)
        # The caller may lend its accumulator. This vector is the whole unit's
        # random-effect dimension in dual arithmetic -- about 144 KB on two
        # hundred subjects -- and the curvature allocates one per block per
        # Newton step while writing nine of its entries. Measured at 318 MB of
        # a 1.21 GB gradient. The Newton path still allocates, because it holds
        # one gradient across a line search while computing the next.
        inner = into === nothing ? zeros(T, length(u)) : fill!(into, zero(T))
        total = zero(T)
        hsum = zero(T)
        gradient = _laplace_scratch_vector!(laplace, T, length(values), :loglik_grad)
        shift = _laplace_scratch_vector!(laplace, T, length(values), :loglik_shift)
        for m in pos
            loglik = one!(m, aws, gradient, shift, inner)
            isfinite(loglik) ||
                return (value=loglik, gradient=fill(_ctsem_nan(T), length(u)), hlogdet=zero(T))
            total += loglik
            hsum += whl * aws.ekf_ws.hyb.half_logdet
        end
        return (value=total, gradient=inner, hlogdet=hsum)
    end

    # A reduction, not per-member columns: every member of a block adds into
    # that block's slice of `u`, which is exactly the coupling that makes the
    # unit one integral. So each worker keeps its own and they are summed after.
    # Keyed by the slot a worker holds, not by a dense worker index, and
    # taken from per-slot scratch rather than allocated here.
    #
    # Two things follow. The worker count no longer has to be known before the
    # region starts, which is what lets it be whatever the pool can spare. And
    # the accumulators stop being built per call: this used to allocate one
    # vector of the unit's whole random-effect dimension per worker, every
    # time, which is the shape of allocation the rest of this file spent a
    # night removing.
    #
    # `fill(false, ...)` and not `falses`: a `BitVector` packs eight flags to a
    # byte, so two workers setting different slots would read-modify-write the
    # same word and one would be lost.
    width = _laplace_pool_width()
    used = fill(false, width)
    totals = zeros(T, width)
    hls = zeros(T, width)
    bad = zeros(T, width)
    okk = fill(true, width)
    _laplace_partition(laplace, npos) do mine, _w
        local ws, grad, shift, acc, tot, htot, i, loglik, slot
        slot = _laplace_slot()
        # `::typeof(aws)` and not a bare fetch. `_laplace_workspace!` cannot
        # promise a concrete type -- the filter workspace's dimensions come
        # from the model at run time, so the best it can say is
        # `CTSEMAdjointWorkspace{T}` -- and calling `one!` with an abstractly
        # typed workspace is a dynamic dispatch per member, which boxes the
        # log likelihood it returns. `aws` is this function's own argument and
        # therefore concrete, and every slot's workspace for the same `T` and
        # the same objective has the same type, so naming it costs nothing and
        # throws loudly if that ever stops being true.
        ws = _laplace_workspace!(laplace, T, length(values))::typeof(aws)
        grad = _laplace_scratch_vector!(laplace, T, length(values), :loglik_grad)
        shift = _laplace_scratch_vector!(laplace, T, length(values), :loglik_shift)
        acc = _laplace_scratch_vector!(laplace, T, length(u), :primal_inner)
        fill!(acc, zero(T))
        used[slot] = true
        tot = zero(T)
        htot = zero(T)
        for i in mine
            loglik = one!(pos[i], ws, grad, shift, acc)
            if !isfinite(loglik)
                okk[slot] = false
                bad[slot] = loglik
                return false
            end
            tot += loglik
            htot += whl * ws.ekf_ws.hyb.half_logdet
        end
        totals[slot] = tot
        hls[slot] = htot
        return true
    end
    @inbounds for w in 1:width
        okk[w] || return (value=bad[w], gradient=fill(_ctsem_nan(T), length(u)), hlogdet=zero(T))
    end
    inner = into === nothing ? zeros(T, length(u)) : fill!(into, zero(T))
    @inbounds for w in 1:width
        used[w] || continue
        acc = _laplace_scratch_vector!(laplace, T, length(u), :primal_inner, w)
        for j in eachindex(inner)
            inner[j] += acc[j]
        end
    end
    return (value=sum(totals), gradient=inner, hlogdet=sum(hls))
end

"""
`_laplace_unit_loglik_gradient(...).gradient`, for the curvature's sweeps. Their
workspace is a slot's, which `_laplace_workspace!` cannot type, so the call is a
dynamic dispatch: returning the named tuple boxed it on every sweep, where the
vector alone is a reference.
"""
_laplace_unit_loglik_gradient_vector(laplace, U, values, Ls, u, aws, positions,
    into, mode, hook) = _laplace_unit_loglik_gradient(laplace, U, values, Ls, u,
    aws, positions === nothing ? eachindex(laplace.units.members[U]) : positions,
    into, mode, hook).gradient

"""
    _laplace_unit_objective_gradient(laplace, U, values, Ls, u, aws)

`(g_U(u), dg_U/du)` for unit `U`: the summed process log likelihood of its
subjects at their shifted parameter vectors, less `u'u/2`, and its gradient
with respect to `u`.

The chain rule through the shifts is one matrix-vector product per subject per
level: the likelihood's gradient with respect to that subject's shifted raw
vector, restricted to the level's varying positions, pushed back through that
level's Cholesky factor and accumulated into the level's block of `u`. Two
subjects in the same study accumulate into the *same* study block, which is
exactly the coupling that makes the study a single integration unit.
"""
function _laplace_unit_objective_gradient(laplace::CTSEMLaplaceObjective, U::Integer,
    values::AbstractVector{T}, Ls::Vector{<:AbstractMatrix}, u::AbstractVector{T},
    aws, into::Union{Nothing,AbstractVector}=nothing;
    chains::Union{Nothing,Vector{Float64}}=nothing,
    chain_start::Union{Nothing,Vector{Int}}=nothing) where {T}
    result = _laplace_unit_loglik_gradient(laplace, U, values, Ls, u, aws,
        eachindex(laplace.units.members[U]), into; chains=chains,
        chain_start=chain_start)
    isfinite(result.value) || return result
    inner = result.gradient
    @inbounds for a in eachindex(u)
        inner[a] -= u[a]
    end
    return (value=result.value - dot(u, u) / 2, gradient=inner, hlogdet=result.hlogdet)
end

"""
Whether a unit's inner Newton starts from the mode the last evaluation left, or
from the origin every time. Off, and see `_laplace_solve_unit_mode!` for why.
"""
const _LAPLACE_WARM_START = Ref(false)

"""
Whether to charge allocated bytes to a phase of the evaluation.

Off, and a `const false` rather than a `Ref`, so every `if _LAPLACE_COUNT_BYTES`
below folds away at compile time and the counters cost nothing at all. Flip it
to `true` and rebuild to get the table back.

It stays in the tree because the question it answers -- which phase allocates --
has no other instrument here. The sampled allocation profiler attributes 96.6%
of the bytes to "unattributed", because the engine is precompiled into a shared
library and its stack frames carry `.so` paths that the profiler cannot resolve
to source lines. That is not a setting to change; it is what a pkgimage is.

Read the counters serially. `Base.gc_bytes()` is process-wide, so a delta taken
around one worker's phase counts every other worker's allocation as well, and
the parts then sum to several times the whole -- 5.7 GB against a 1.2 GB total,
on the first attempt. `ctsem_set_max_chunks!(1)` first, and check the sum.
"""
const _LAPLACE_COUNT_BYTES = false

const _LAPLACE_BYTES_MODE = Threads.Atomic{Int}(0)
const _LAPLACE_BYTES_CURV = Threads.Atomic{Int}(0)
const _LAPLACE_BYTES_OBJ = Threads.Atomic{Int}(0)
const _LAPLACE_BYTES_GRAD = Threads.Atomic{Int}(0)
const _LAPLACE_BYTES_FWD = Threads.Atomic{Int}(0)
const _LAPLACE_BYTES_SWEEP = Threads.Atomic{Int}(0)
const _LAPLACE_BYTES_SELINV = Threads.Atomic{Int}(0)
const _LAPLACE_BYTES_REV = Threads.Atomic{Int}(0)
function ctsem_phase_bytes()
    _LAPLACE_COUNT_BYTES || error("phase byte counting is compiled out: set " *
        "`_LAPLACE_COUNT_BYTES = true` in src/laplace.jl and rebuild. " *
        "Reporting zeros here would read as an evaluation that allocated " *
        "nothing.")
    return _ctsem_phase_bytes()
end

_ctsem_phase_bytes() = (mode=_LAPLACE_BYTES_MODE[], curv=_LAPLACE_BYTES_CURV[],
    obj=_LAPLACE_BYTES_OBJ[], grad=_LAPLACE_BYTES_GRAD[],
    fwd=_LAPLACE_BYTES_FWD[], rev=_LAPLACE_BYTES_REV[],
    sweep=_LAPLACE_BYTES_SWEEP[], selinv=_LAPLACE_BYTES_SELINV[])
function ctsem_phase_reset!()
    _LAPLACE_BYTES_MODE[] = 0
    _LAPLACE_BYTES_CURV[] = 0
    _LAPLACE_BYTES_OBJ[] = 0
    _LAPLACE_BYTES_GRAD[] = 0
    _LAPLACE_BYTES_FWD[] = 0
    _LAPLACE_BYTES_REV[] = 0
    _LAPLACE_BYTES_SWEEP[] = 0
    _LAPLACE_BYTES_SELINV[] = 0
    return nothing
end
export ctsem_phase_bytes, ctsem_phase_reset!
@inline _laplace_mark() = _LAPLACE_COUNT_BYTES ? Int(Base.gc_bytes()) : 0

@inline function _laplace_charge!(counter, before)
    _LAPLACE_COUNT_BYTES || return nothing
    Threads.atomic_add!(counter, Int(Base.gc_bytes()) - before)
    return nothing
end

# Temporary: is the member loop actually dividing, and how wide?

"""Temporary: which check in the seeded assembly refused, readable from R."""
const _LAPLACE_DIAG = Ref(0)
ctsem_laplace_diag() = _LAPLACE_DIAG[]
ctsem_laplace_diag_reset!() = (_LAPLACE_DIAG[] = 0)
export ctsem_laplace_diag, ctsem_laplace_diag_reset!


"""
How many Newton iterations a unit's inner solve is allowed, by default.

Fifty was the figure under the warm start, where it was a *continuation*
budget: a unit that ran out carried its iterate into the next evaluation and
went on from there, so the cap was per call and the solve had no cap at all.
From the origin it is the whole solve, and one unit of the count model in
`test-julia-count.R` needs 53 -- it stalled at `|dg/du|` 2.4e-3 on the fiftieth
and reached 1.1e-12 three iterations later.
"""
const _LAPLACE_INNER_MAXITER = Ref(200)

"""
The longest step, in prior sds, of each retry of a unit's inner solve that did
not end (`_laplace_solve_unit_mode!`). Of 386 solves that failed on persons with
a random drift and an ordinal item, limits of 0.125, 0.25, 0.5, 1 and 2 found
386, 359, 160, 51 and 28 modes, the same one wherever two did. Where every
person of a large unit explodes at the origin (the nested panel of
test-laplace-slot-bands.R) the short steps stopped and 0.5 or 1 found the mode.
"""
const _LAPLACE_RETRY_REACH = (0.125, 0.5, 1.0)

"""
A retry's iterations. Those that found a mode took at most 37; at a point no
step improves, a retry can stand still until it is stopped.
"""
const _LAPLACE_RETRY_MAXITER = 50

"""
    ctsem_set_warm_start!(warm)

Start each unit's inner Newton from the retained mode (`true`) or from the
origin (`false`, the default). Returns the previous setting.

Here to measure what the warm start costs, not as a setting to fit with: it
makes the objective depend on the order the points were visited in, which is
what `_laplace_solve_unit_mode!` describes.
"""
function ctsem_set_warm_start!(warm::Bool)
    previous = _LAPLACE_WARM_START[]
    _LAPLACE_WARM_START[] = warm
    return previous
end

export ctsem_set_warm_start!

"""
Whether the inner solve looks for a better mode than the one it reaches from
the origin (`_laplace_probe_modes`). On by default; `ctsem_set_mode_probes!`.
"""
const _LAPLACE_MODE_PROBES = Ref(true)

# Whether the inner solve updates its curvature by SR1 between exact ones
# (`_laplace_newton_unit_mode`); off, every Newton step forms it exactly. For
# the tests, which compare the two.
const _LAPLACE_INNER_SR1 = Ref(true)

"""
Precision below which a direction of a mode's curvature is probed: the
softcut the gated-gaps job's exact reference settled on
(`CT-SEM/review/LAPLACE-gated-gaps-2026-09-24.md` 1d), the precision below
which a direction can be non-Gaussian enough to matter.
"""
const _LAPLACE_PROBE_SOFT = 3.5

"""
How far a probe starts from the mode, in posterior sds along its direction.
Two missed, on the pilot's person-persistence fit, a person's second mode two
units away past a valley at one, which a probe started at 2.5 and at 3 reached;
the point a probe starts at has to be past the valley, not merely towards it.
"""
const _LAPLACE_PROBE_REACH = 3.0

"""
How far, in nats, a unit's value at a probe start may differ from the found
mode's quadratic there for the line to count as Gaussian without its screening
gradient (`_laplace_probe_modes`). The gradient sends a start on where Newton
from it would land more than a posterior sd from the mode, and at a start `r`
sds out a departure from the quadratic rising as the `p`-th power of the
distance moves the value by `r / p` of that landing distance: under 0.1 nats
at `r = 3`, Newton lands within a sd unless the departure rises faster than the
30th power. That holds along a soft direction's probe, three sds out, not at
the reflection (`_LAPLACE_PROBE_REFLECT_TOL`). On the affect pilot a trace of
every start found the nine that reached Newton at 0.37 nats and more, and the
two better modes at 1.09 and more. At 1e-3 the screen sent on 1218 of 1320
starts on the nonlinear nl10 benchmark, where the gradients flagged 7 lines,
all above 0.1, and Newton ran from none: 18% of its gradient.
"""
const _LAPLACE_PROBE_VALUE_TOL = 0.1

"""
`_LAPLACE_PROBE_VALUE_TOL` at the reflection through the origin, which lies
many posterior sds from a pinned mode, where the unit can cross the mode's
quadratic: at a crossing the value agrees with a Gaussian line, so only a line
Gaussian to this tolerance goes without its gradient. At 0.1 a pinned person
on test-julia-laplace-modes.R's sign fixture had their better mode past the
origin missed so; 1e-3 is the screen's tolerance from the affect pilot's
trace, where no line the gradient called non-Gaussian lay within 1.3e-3.
"""
const _LAPLACE_PROBE_REFLECT_TOL = 1e-3

"""
    ctsem_set_mode_probes!(on)

Turn the inner solve's probes for a better mode (`_laplace_probe_modes`) on or
off. Returns the previous setting. Off is the objective as it was, Newton from
the origin alone, which is what a measurement of the probes is made against.
"""
function ctsem_set_mode_probes!(on::Bool)
    previous = _LAPLACE_MODE_PROBES[]
    _LAPLACE_MODE_PROBES[] = on
    return previous
end

export ctsem_set_mode_probes!

"""
How many random starts a unit's search also takes where an anchored run
stops and where it ends (`_laplace_random_starts`, `_ctsem_anchor_compare`).
Each is a Newton solve of the unit; 0 takes none
(`ctsem_set_random_starts!`).

Why. Newton from the origin, the probes along the found mode's soft
directions and its reflection reach a unit's higher maximum only where it
lies that way. On the affect pilot (1,321 persons of 48 coordinates, rank-6
and rank-3 loadings) two whole fits from one start each ended holding the
lower of two maxima for one person, 3.95 and 2.48 nats under the higher, a
different person in each, and their estimates lay a standard error apart in a
cross-effect. Neither the run nor a search from the origin at the estimate
reached the higher one. Newton from the mode plus a standard normal draw did
(`_laplace_random_starts`), at 20 s for a start of every unit against 31 s
for a search (dev1, 10 threads;
`CT-SEM/review/LAPLACE-two-pilot-fits-apart-in-flat-valley-units-maxima-not-found-2026-12-29.md`).
A start reaches a given maximum by chance, so the draws change with the
point and a fit's searches add up: what one misses another may find, and a
maximum found stays with the run and the fit (`_ctsem_merge_modes!`).
"""
const _LAPLACE_RANDOM_STARTS = Ref(4)

# What a point's stream of random starts is hashed with (`_ctsem_anchor_compare`).
const _LAPLACE_RANDOM_STREAM = UInt(0x72616e646f6d7374)

"""
    ctsem_set_random_starts!(n)

How many random starts a unit's search takes where an anchored run stops
(`_LAPLACE_RANDOM_STARTS`). Returns the previous number. 0 is the search as it
was, which a measurement of the random starts is made against.
"""
function ctsem_set_random_starts!(n::Integer)
    n >= 0 || throw(ArgumentError("the number of random starts is 0 or more"))
    previous = _LAPLACE_RANDOM_STARTS[]
    _LAPLACE_RANDOM_STARTS[] = Int(n)
    return previous
end

export ctsem_set_random_starts!

"""
    _laplace_random_starts(laplace, U, mode)

The random starts of unit `U`'s search at the evaluation under way
(`random_starts` of them): `mode`, the mode the search has so far, plus a
standard normal draw in the unit's coordinates, whose prior that is, the even
ones' draws doubled. Each start has a stream of its own, of the point's
stream (`random_stream`), the unit and the start's number, so a search at a
point takes the same starts whatever was evaluated before it and in whatever
order the units are solved.

Why the mode, and that far from it. Six starts of each of seven kinds for
every person at the affect pilot's two estimates, counted by how many reached
the three higher maxima a fit lacked (of 18): the mode plus a doubled draw 6,
plus a draw 5, plus the difference between two other persons' modes 3,
another person's mode plus a draw 3, a draw alone 2, another person's mode 0,
and the mode plus half a draw 0. Other units' modes lie near the population
mean in most coordinates, where the search's own start from the origin has
been. A doubled draw's Newton takes 1.3 times a draw's
(`CT-SEM/scripts/gpu-laplace-units-assessment-2026-12/pilot_fit_units_maxima_by_kind_of_start.R`).
"""
function _laplace_random_starts(laplace::CTSEMLaplaceObjective, U::Integer,
    mode::AbstractVector{Float64})
    d = length(mode)
    starts = Vector{Vector{Float64}}(undef, laplace.random_starts)
    for k in eachindex(starts)
        z = randn(Random.Xoshiro(hash((laplace.random_stream, Int(U), k))), d)
        scale = isodd(k) ? 1.0 : 2.0
        @inbounds for i in 1:d
            z[i] = mode[i] + scale * z[i]
        end
        starts[k] = z
    end
    return starts
end

"""
    _laplace_with_random_starts(f, laplace, x)

`f()` with each unit's search taking random starts
(`_LAPLACE_RANDOM_STARTS`, `_laplace_random_starts`) drawn from the stream of
point `x`, a hash of it, so that a search at given parameters takes the same
starts whatever was evaluated before it, and none left for what runs after.
The search where a run stops and where it ends, on the Laplace route
(`_ctsem_anchor_compare`) and for the refined fit's placed units
(`_ctsem_take_search_modes!(::CTSEMLaplacePlaced, ...)`).
"""
function _laplace_with_random_starts(f, laplace::CTSEMLaplaceObjective,
    x::Vector{Float64})
    laplace.random_starts = _LAPLACE_RANDOM_STARTS[]
    laplace.random_stream = UInt64(hash(x, _LAPLACE_RANDOM_STREAM))
    try
        return f()
    finally
        laplace.random_starts = 0
    end
end

"""Unit size at or above which the blocked curvature beats the dense one."""
const _LAPLACE_BLOCK_THRESHOLD = Ref(14)

export ctsem_set_block_threshold!
"""
    ctsem_set_block_threshold!(n)

Set the unit size at which curvature assembly switches from differentiating the
whole gradient to differentiating block by block. Exposed because the crossover
is a property of the machine and the model, not of the mathematics.
"""
function ctsem_set_block_threshold!(n::Integer)
    n >= 0 || throw(ArgumentError("threshold must be non-negative"))
    _LAPLACE_BLOCK_THRESHOLD[] = Int(n)
    return Int(n)
end

"""
    _laplace_unit_curvature(laplace, U, values, Ls, u)

`-d2g/du du` for a unit, in block form, assembled without ever building the
dense matrix.

Column block `b` of the log-likelihood's curvature is `d(dll/du)/du_b`, and a
member that does not sit under `b` has no dependence on `u_b`, so one Jacobian
per block gives that block's diagonal *and* its couplings to its ancestors --
which, by the tree sparsity, is every nonzero entry in its row. The `-u'u/2`
term contributes the identity, added once here.

Returned negated (`M = -H`) because that is the positive definite matrix
everything downstream wants: the precision of the Gaussian being fitted, whose
determinant is the approximation's normalizing constant.

There is one representation downstream, always the block one, but two ways of
filling it. Per-block assembly is `O(n)` in unit size where a single Jacobian
over the whole gradient is `O(n^2)`, but it makes one `ForwardDiff.jacobian`
call per block instead of one, and below roughly a dozen members that overhead
costs more than the sweeps it saves -- measured at two to three times more.
Small units are therefore assembled with one dense Jacobian and split into
blocks afterwards, which is the same matrix by a cheaper route at that size.
`_LAPLACE_BLOCK_THRESHOLD` is the crossover, and it is empirical rather than
derived; `ctsem_set_block_threshold!` moves it.
"""
function _laplace_unit_curvature(laplace::CTSEMLaplaceObjective, U::Integer,
    values::AbstractVector{T}, Ls::Vector{<:AbstractMatrix}, u::AbstractVector{T};
    hook=nothing, mode::Int=_laplace_hmode(laplace),
    into::Union{Nothing,CTSEMBlockMatrix{T}}=nothing) where {T}
    # `into`: where a caller that uses the curvature once (a Newton step) wants
    # it, rather than a block matrix of its own. The small-unit route below
    # reads it, and the pruned route for a unit of one block; the blocked
    # routes fill the slot's per-unit matrix anyway.
    # `hook` is handed every member's pass (`_laplace_unit_loglik_gradient`):
    # a `CTSEMHybridCross` reads the cross curvature with the deviations the
    # filter integrates off the same sweeps. `mode` is what those passes return
    # for them (`CTSEMHybridBuffers`): their profile, or at fixed deviations,
    # which with a hook is the joint curvature's every block
    # (`_hybrid_joint_curvature`).
    blocks = laplace.units.blocks[U]
    base = _laplace_scratch_vector!(laplace, T, length(u), :curv_base)
    copyto!(base, u)
    act = _laplace_active_columns(laplace, U)
    act === nothing ||
        return _laplace_unit_curvature_pruned(laplace, U, values, Ls, base, act;
            hook=hook, mode=mode, into=into)
    if length(blocks) <= 1 || length(u) < _LAPLACE_BLOCK_THRESHOLD[]
        # One Jacobian over every column and member, through the routine the
        # blocked routes use (`_LaplaceColumnsGradient`), into the slot's
        # scratch. Built fresh, the padded input, the Jacobian, its leading
        # block, the identity, the symmetrised copy and the dense curvature
        # were six arrays a Newton step, most of what a small unit's mode solve
        # allocated.
        n = length(base)
        Jw = _laplace_columns_jacobian(laplace, U, values, Ls, base,
            _laplace_index_scratch!(laplace, n, :curv_cols),
            _laplace_index_scratch!(laplace, length(laplace.units.members[U]),
                :curv_members), mode, hook)
        # M = I - (J + J') / 2, block by block. A matrix of its own unless the
        # caller handed one: `_laplace_unit_primal`'s is kept until the gradient
        # reads it.
        # Not `M`: the blocked route below assigns that name and its closures
        # capture it, and a captured name assigned twice is boxed.
        Mdense = into === nothing ? CTSEMBlockMatrix(T, blocks) : into
        for (b, block) in enumerate(blocks)
            ob = block.offset
            D = Mdense.diag[b]
            @inbounds for j in 1:block.size, i in 1:block.size
                D[i, j] = (i == j ? one(T) : zero(T)) -
                    (Jw[ob + i, ob + j] + Jw[ob + j, ob + i]) / 2
            end
            for (t, a) in enumerate(block.ancestors)
                oa = blocks[a].offset
                C = Mdense.coupling[b][t]
                @inbounds for j in 1:blocks[a].size, i in 1:block.size
                    C[i, j] = -(Jw[ob + i, oa + j] + Jw[oa + j, ob + i]) / 2
                end
            end
        end
        return Mdense
    end
    M = _laplace_scratch_blockmatrix!(laplace, T, U, blocks, :curv_M)
    # One block's fill. `M.diag[b]` and `M.coupling[b][*]` belong to that block
    # alone, so two blocks never write the same memory. What they can share is a
    # *subject*: an outer block's members are all of its descendants'. Blocks of
    # one level cover disjoint members, so a level at a time is safe and levels
    # are not.
    fill_block! = function (b::Int)
        # `local` for the reason spelled out in `_laplace_seeded_unit_gradient!`:
        # a name assigned here that is also a local of the enclosing function
        # would be shared by every task, silently.
        local block, columns, J, t, a, rows, Jw
        block = blocks[b]
        columns = (block.offset + 1):(block.offset + block.size)
        Jw = _laplace_columns_jacobian(laplace, U, values, Ls, base,
            _laplace_index_scratch!(laplace, block.size, :curv_cols, block.offset),
            block.members, mode, hook)
        J = view(Jw, :, 1:block.size)
        # M = I - d2(sum ll)/du du, block by block.
        M.diag[b] .= .-(@view J[columns, :])
        @inbounds for t in 1:block.size
            M.diag[b][t, t] += one(T)
        end
        for (t, a) in enumerate(block.ancestors)
            rows = (blocks[a].offset + 1):(blocks[a].offset + blocks[a].size)
            M.coupling[b][t] .= .-transpose(@view J[rows, :])
        end
        return nothing
    end

    _laplace_by_level(fill_block!, laplace, blocks)
    return M
end

"""
`_laplace_unit_curvature_pruned`'s dense matrix into `dense`: the identity, less
the Jacobian over the active coordinates `act`, symmetrised. The Jacobian
first, as `dense` may be a matrix the caller's solve holds.
"""
function _laplace_pruned_dense!(dense::Matrix{T}, laplace::CTSEMLaplaceObjective,
    U::Integer, values::AbstractVector{T}, Ls::Vector{<:AbstractMatrix},
    base::AbstractVector{T}, act::Vector{Int}, mode::Int, hook) where {T}
    Jw = isempty(act) ? nothing :
        _laplace_columns_jacobian(laplace, U, values, Ls, base, act,
            _laplace_index_scratch!(laplace, length(laplace.units.members[U]),
                :curv_members), mode, hook)
    fill!(dense, zero(T))
    @inbounds for t in axes(dense, 1)
        dense[t, t] = one(T)
    end
    Jw === nothing && return dense
    @inbounds for (j, cj) in enumerate(act), (i, ci) in enumerate(act)
        dense[ci, cj] -= (Jw[ci, j] + Jw[cj, i]) / 2
    end
    return dense
end

"""
    _laplace_unit_curvature_pruned(laplace, U, values, Ls, base, act)

`_laplace_unit_curvature` for a unit with inactive coordinates
(`CTSEMLaplaceUnits`): the Jacobian is taken over the active coordinates `act`
alone, and every inactive row and column is the prior's identity with no
coupling -- which is what it is exactly, since no member's likelihood depends
on an inactive coordinate. The same matrix the full Jacobian gives, at one
forward lane per active coordinate rather than per coordinate. `base` holds
`u`. A separate function rather than a branch inside the other, so a unit
without inactive coordinates runs, and compiles, exactly what it did.
"""
function _laplace_unit_curvature_pruned(laplace::CTSEMLaplaceObjective, U::Integer,
    values::AbstractVector{T}, Ls::Vector{<:AbstractMatrix}, base::AbstractVector{T},
    act::Vector{Int}; hook=nothing, mode::Int=_laplace_hmode(laplace),
    into::Union{Nothing,CTSEMBlockMatrix{T}}=nothing) where {T}
    blocks = laplace.units.blocks[U]
    d = length(base)
    if length(blocks) <= 1 || d < _LAPLACE_BLOCK_THRESHOLD[]
        # A unit of one block: the dense matrix is that block, so it is filled
        # where it goes, the caller's matrix (`_laplace_unit_curvature`'s
        # `into`) or a block matrix of its own. Through a dense matrix and its
        # block form, an exact curvature in a mode solve made three matrices
        # of the unit's size. From 46 effects a unit each is over 16 kB, a
        # block the Windows heap is slow to free (up to 0.2 ms each, against
        # 2 microseconds under 16 kB), with every thread stopped: filled in
        # place, a climb on the affect pilot's synthetic data (48 effects a
        # unit, 12 threads) took 204 s where it took 213 s.
        if length(blocks) == 1 && isempty(blocks[1].ancestors) && blocks[1].size == d
            Mone = into === nothing ? CTSEMBlockMatrix(T, blocks) : into
            _laplace_pruned_dense!(Mone.diag[1], laplace, U, values, Ls, base, act, mode,
                hook)
            hook === nothing ||
                _laplace_pruned_hook_passes!(laplace, U, values, Ls, base, act, mode, hook)
            return Mone
        end
        dense = Matrix{T}(undef, d, d)
        _laplace_pruned_dense!(dense, laplace, U, values, Ls, base, act, mode, hook)
        hook === nothing ||
            _laplace_pruned_hook_passes!(laplace, U, values, Ls, base, act, mode, hook)
        return _laplace_block_of(dense, blocks)
    end
    isactive = fill(false, d)
    @inbounds for c in act
        isactive[c] = true
    end
    M = _laplace_scratch_blockmatrix!(laplace, T, U, blocks, :curv_M)
    # As in `_laplace_unit_curvature`'s block route, over each block's active
    # columns only; `local` for the reason given there.
    fill_block! = function (b::Int)
        local block, off, columns, n, D, Cp, Jw, rows
        block = blocks[b]
        off = block.offset
        columns = Int[c for c in (off + 1):(off + block.size) if isactive[c]]
        n = length(columns)
        D = M.diag[b]
        fill!(D, zero(T))
        @inbounds for t in 1:block.size
            D[t, t] = one(T)
        end
        for t in eachindex(block.ancestors)
            fill!(M.coupling[b][t], zero(T))
        end
        n == 0 && return nothing
        Jw = _laplace_columns_jacobian(laplace, U, values, Ls, base, columns,
            block.members, mode, hook)
        # M = I - d2(sum ll)/du du on the active columns, as the full route.
        @inbounds for (j, cj) in enumerate(columns), ci in columns
            D[ci - off, cj - off] -= Jw[ci, j]
        end
        for (t, a) in enumerate(block.ancestors)
            rows = (blocks[a].offset + 1):(blocks[a].offset + blocks[a].size)
            Cp = M.coupling[b][t]
            @inbounds for (j, cj) in enumerate(columns), (i, r) in enumerate(rows)
                Cp[cj - off, i] = -Jw[r, j]
            end
        end
        return nothing
    end
    _laplace_by_level(fill_block!, laplace, blocks)
    hook === nothing ||
        _laplace_pruned_hook_passes!(laplace, U, values, Ls, base, act, mode, hook)
    return M
end

"""
    _laplace_pruned_hook_passes!(laplace, U, values, Ls, base, act, mode, hook)

The passes of the members `_laplace_unit_curvature_pruned` ran in no Jacobian,
run for `hook`: `_laplace_unit_curvature` hands every member's pass to its
hook, and a member no block of which has an active coordinate -- a subject
with nothing observed -- had none. Run along one inactive coordinate, whose
Jacobian column is exactly zero and is not read, so the hook sees the sweep it
sees for every other member, at the same type. Without it the hybrid's hooks
read no deviations for such a member while the profile pass had laid out the
joint coordinates for them, and ctKalman failed for a new patient with no
observations ("member 1 integrates 0 deviations in joint coordinates laid out
for 2").
"""
function _laplace_pruned_hook_passes!(laplace::CTSEMLaplaceObjective, U::Integer,
    values::AbstractVector, Ls::Vector{<:AbstractMatrix}, base::AbstractVector,
    act::Vector{Int}, mode::Int, hook)
    blocks = laplace.units.blocks[U]
    d = length(base)
    isactive = fill(false, d)
    @inbounds for c in act
        isactive[c] = true
    end
    column = findfirst(!, isactive)
    column === nothing && return nothing
    covered = fill(false, length(laplace.units.members[U]))
    if length(blocks) <= 1 || d < _LAPLACE_BLOCK_THRESHOLD[]
        # One Jacobian over every member, wherever there is an active column.
        isempty(act) || return nothing
    else
        for block in blocks
            any(c -> isactive[c], (block.offset + 1):(block.offset + block.size)) ||
                continue
            for m in block.members
                covered[m] = true
            end
        end
    end
    rest = findall(!, covered)
    isempty(rest) && return nothing
    _laplace_columns_jacobian(laplace, U, values, Ls, base, [column], rest, mode, hook)
    return nothing
end

"""
The gradient a unit curvature's forward-mode Jacobian differentiates: of
`members`' log likelihood (positions in the unit's member list) in the unit's
coordinates, with `columns` taken from the input and the rest held at `base`.

One type for every route of `_laplace_unit_curvature` -- dense or blocked,
pruned or not -- because it is the Jacobian's tag, and the tag is the dual
type of everything the unit term differentiates: the filter, its reverse pass,
a categorical item's moments. As a closure per route, a unit of 14 or more
effects (the blocked routes) compiled all of that again beside the small units
the package image holds; on the affect pilot's first evaluation, with its
interval-censored items, that was most of what remained to compile once the
width was one (review/PRECOMPILE-curvature-width-2026-10-26.md). `columns` and
`members` are plain vectors for the same reason, and `hook` is held untyped: as
a type parameter, the hybrid's two hooks (`CTSEMHybridCross`,
`_HybridFixedCross`) made two more tags beside the plain curvature's, and the
package image held the filter and its reverse at all three. The hook is read
only around each member's pass (`_hybrid_before!`, `_hybrid_after!`), so the
one dynamic call a sweep costs nothing beside the sweep.
"""
struct _LaplaceColumnsGradient{L,V,LS,B}
    laplace::L
    U::Int
    values::V
    Ls::LS
    base::B
    columns::Vector{Int}
    members::Vector{Int}
    mode::Int
    hook::Any
end

function (g::_LaplaceColumnsGradient)(ub)
    laplace = g.laplace
    S = eltype(ub)
    d = length(g.base)
    ws = _laplace_workspace!(laplace, S, length(g.values))
    vs = _laplace_scratch_vector!(laplace, S, length(g.values), :curv_vs)
    copyto!(vs, g.values)
    Lss = _laplace_scratch_levels!(laplace, S, g.Ls, :curv_levels)
    uu = _laplace_scratch_vector!(laplace, S, d, :curv_uu)
    copyto!(uu, g.base)
    @inbounds for (t, c) in enumerate(g.columns)
        uu[c] = ub[t]
    end
    # Dispatched on the hook at run time (see above), so the result is asserted.
    return _laplace_unit_loglik_gradient_vector(laplace, g.U, vs, Lss, uu, ws,
        g.members, _laplace_scratch_vector!(laplace, S, d, :curv_inner), g.mode,
        g.hook)::Vector{S}
end

"""
    _laplace_curvature_dual(laplace)

The dual type a unit's curvature sweeps run at (`_laplace_columns_jacobian`):
the tag of `_LaplaceColumnsGradient` through `_CTSEMLeading`, at the
curvature's width. A forward pass seeded in a unit's coordinates that is never
nested in another derivative -- the sequential predictions' -- runs at it
rather than at a type of its own, since every type is a compile of the filter
and its reverse pass, and a Laplace fit has compiled this one.
"""
function _laplace_curvature_dual(laplace::CTSEMLaplaceObjective)
    g = _LaplaceColumnsGradient(laplace, 0, Float64[], Matrix{Float64}[], Float64[],
        Int[], Int[], 0, nothing)
    return ForwardDiff.Dual{ForwardDiff.Tag{typeof(_CTSEMLeading(g, 0, true)),Float64},
        Float64,last(_CTSEM_CURVATURE_WIDTHS[])}
end

"""`offset + 1:offset + n` in the slot's `Int` scratch under `tag`."""
function _laplace_index_scratch!(laplace::CTSEMLaplaceObjective, n::Integer,
    tag::Symbol, offset::Integer=0)
    v = _laplace_scratch_vector!(laplace, Int, n, tag)
    @inbounds for t in 1:n
        v[t] = offset + t
    end
    return v
end

"""
    _laplace_columns_jacobian(laplace, U, values, Ls, base, columns, members,
        mode, hook)

The Jacobian of `members`' log-likelihood gradient in the unit's coordinates
`columns`, at `base`: what both block routes of `_laplace_unit_curvature` read
a block's rows of the curvature from, over a block's columns or its active
ones. As tall as the unit, because that is what the gradient body returns,
while a block reads its own rows and its ancestors' -- fifteen of eighteen
hundred on a two-hundred-subject unit; computing every row is unavoidable,
since forward mode fills the whole dual result, but allocating it is not, so it
is the slot's scratch (fresh, it cost 130 KB per block per Newton step). At a
bucketed width (`_CTSEM_CURVATURE_WIDTHS`): its first `length(columns)`
columns are the ones asked for, and the padding's, which the gradient never
reads, are ignored.
"""
function _laplace_columns_jacobian(laplace::CTSEMLaplaceObjective, U::Integer,
    values::AbstractVector, Ls::Vector{<:AbstractMatrix}, base::AbstractVector{T},
    columns::Vector{Int}, members::Vector{Int}, mode::Int, hook) where {T}
    n = length(columns)
    d = length(base)
    width = _ctsem_dual_width(n, _CTSEM_CURVATURE_WIDTHS[])
    nx = max(n, width)
    _CTSEM_OPCOUNT.sweep_curvature[] += length(members) * cld(n, max(width, 1))
    # By the hand-coded second order (`tangent_laplace.jl`), the soft-direction quadrature's
    # cross curvature read off the same sweeps; at another element type -- the
    # nested-gradient oracle's -- forward mode over the members' gradient.
    if T === Float64 && eltype(values) === Float64
        (hook === nothing || hook isa CTSEMHybridCross{Float64} ||
            (hook isa _HybridFixedCross && hook.cross isa CTSEMHybridCross{Float64})) ||
            throw(ArgumentError(string("a curvature hook the sweeps do not read: ",
                typeof(hook))))
        Jh = _laplace_scratch_matrix!(laplace, Float64, d, nx, :curv_jac)
        _tan_laplace_columns_jacobian!(Jh, laplace, U, values, Ls, base, columns, members,
            mode, hook)
        return Jh
    end
    block_of = _LaplaceColumnsGradient(laplace, Int(U), values, Ls, base, columns,
        members, mode, hook)
    xb = _laplace_scratch_vector!(laplace, T, nx, :curv_ub)
    @inbounds for (t, c) in enumerate(columns)
        xb[t] = base[c]
    end
    @inbounds for t in (n + 1):nx
        xb[t] = zero(T)
    end
    Jw = _laplace_scratch_matrix!(laplace, T, d, nx, :curv_jac)
    _ctsem_width_jacobian!(Jw, block_of, xb, n, width; whole=true,
        store=laplace.workspaces[_laplace_slot()])
    return Jw
end

"""
    _laplace_by_level(f, laplace, blocks)

`f(b)` for each of a unit's blocks, a level at a time and the blocks of a
level in parallel (`_laplace_parallel`): blocks of one level cover disjoint
members, and blocks of different levels do not, so only within a level may two
run at once. A level with many blocks divides over blocks; a level with one
spends the budget on that block's members instead, which is automatic -- the
region inside inherits whatever this one did not claim. A unit's innermost
level is one block per subject, which only the block axis can spread, and its
outermost is a single block over every member, which only the member axis
can, so the choice is per level.
"""
function _laplace_by_level(f, laplace::CTSEMLaplaceObjective, blocks)
    at = 1
    while at <= length(blocks)
        stop = at
        while stop < length(blocks) && blocks[stop + 1].level == blocks[at].level
            stop += 1
        end
        _laplace_parallel(laplace, at:stop) do b
            f(b)
        end
        at = stop + 1
    end
    return nothing
end

"""
    _laplace_block_precision(laplace, U, theta, Ls, u, b, z; mode=_HYBRID_PROFILE)

Block `b`'s precision `I - d2 ll / du_b du_b`, with its own coordinates at `z`
and the rest of the unit's effects where `u` has them: what the adaptive
quadrature scales a leaf's nodes by (`_quadrature_leaf_rule!`) and the
continuation's importance components by (`_continuation_block_functions`), at
points other than the mode. `mode` is what each member's filter returns for
the deviations it integrates (`CTSEMHybridBuffers`); the quadrature asks for
their exact integral, `_HYBRID_FULL`, the integrand it integrates.

A unit of one block takes it from `_laplace_unit_curvature` there, which for
such a unit is the same Jacobian of the same gradient at the same width, so
the two rules compile no dual type the Laplace fit's own curvature has not.
Each took its own `ForwardDiff.jacobian` of a closure of its own before, and a
closure's tag is a new dual type through the whole filter and its reverse
pass: about 75 s of compilation (local) in the first correction of a session
on ord4, for numbers that come out the same to the bit. A block of a nested
unit takes the Jacobian over its own coordinates through the same callable
(`_laplace_columns_jacobian`), its members' gradient in those columns.
"""
function _laplace_block_precision(laplace::CTSEMLaplaceObjective, U::Integer,
    theta::Vector{Float64}, Ls::Vector{Matrix{Float64}}, u::Vector{Float64},
    b::Integer, z::AbstractVector; mode::Int=_HYBRID_PROFILE, reach::Bool=true)
    blocks = laplace.units.blocks[U]
    block = blocks[b]
    columns = _laplace_block_columns(laplace, U, b; reach=reach)
    k = length(columns)
    work = copy(u)
    @inbounds for (t, c) in enumerate(columns)
        work[c] = z[t]
    end
    length(blocks) == 1 &&
        return Matrix{Float64}(_laplace_unit_curvature(laplace, U, theta, Ls, work;
            mode=mode).diag[1][columns, columns])
    J = _laplace_columns_jacobian(laplace, U, theta, Ls, work, collect(columns),
        block.members, mode, nothing)
    A = Matrix{Float64}(J[columns, 1:k])
    return Matrix{Float64}(LinearAlgebra.I, k, k) .- _laplace_symmetrise(A)
end

"""
    _laplace_repair_blocks!(M, blocks)

Shift the block diagonals until the whole matrix factorizes, reporting whether
anything had to be done.

The block equivalent of `_laplace_negate_definite`: the curvature has to be
negative definite for the approximation to mean anything, and it need not be on
the way to a mode or at one for a badly identified model. Shifting is the
standard repair; reporting it is what stops it being a silent change of
objective.
"""
function _laplace_repair_blocks!(M::CTSEMBlockMatrix{T},
    blocks::Vector{CTSEMLaplaceBlock}) where {T}
    return _laplace_factor_repaired!(M, blocks).repaired
end

"""
    _laplace_factor_repaired!(M, blocks)

Repair `M` if it needs it and return the factorization that proved it did not,
as `(repaired, ok, logdet, factors, coupling)`.

The same work as `_laplace_repair_blocks!` followed by `_laplace_block_factor`,
minus one whole factorization. The repair has to factorize to find out whether
anything is wrong, and every caller then factorized again to get the factors --
so the ordinary case, where nothing needs repairing, was paying for two
eliminations per Newton step and two more per evaluation.
"""
function _laplace_factor_repaired!(M::CTSEMBlockMatrix{T},
    blocks::Vector{CTSEMLaplaceBlock};
    store::Union{Nothing,_LaplaceFactorStore{T}}=nothing) where {T}
    ok, logdetM, factors, coupling = _laplace_block_factor(M, blocks; store=store)
    ok && return (repaired=false, ok=true, logdet=logdetM, factors=factors,
        coupling=coupling)
    scale = maximum((maximum(abs, d) for d in M.diag); init=one(real(T)))
    scale = isfinite(scale) && scale > 0 ? scale : one(real(T))
    shift = sqrt(eps(real(float(one(T)))))
    for _ in 1:30
        for d in M.diag
            for i in axes(d, 1); d[i, i] += shift * scale; end
        end
        ok, logdetM, factors, coupling = _laplace_block_factor(M, blocks; store=store)
        ok && return (repaired=true, ok=true, logdet=logdetM, factors=factors,
            coupling=coupling)
        shift *= 10
    end
    return (repaired=true, ok=false, logdet=T(NaN), factors=factors,
        coupling=coupling)
end

"""
    _laplace_solve_unit_mode!(laplace, U, values, Ls; retain)

Newton's method on `g_U`, from the origin -- or from the retained mode for
unit `U` when `retain` is true, which by default it is when
`ctsem_set_warm_start!` has asked for that -- and then from points along that
mode's soft directions and its reflection, where the line to one shows a second
maximum, keeping the mode with the largest Laplace term
(`_laplace_probe_modes`). At every width: a cap of five effects, taken from the
quadrature's (whose cost is exponential in the width, where probing's is not),
left a loading model of six effects per person, at the default start's
loading means of zero, at each person's stationary origin between two maxima
-- its objective 4800 below the true, its gradient off tenfold (dev1).

A solve that `ctsem_set_warm_start!` started from a retained mode takes no
other start: no probe, no known mode (`_laplace_known_modes`) and no search
past a fold (`_laplace_partner_modes!`, `_laplace_block_partners!`). It
follows the other maxima the unit held. Those warm starts are the
differencing schemes' (a Hessian's columns, its products with vectors, the
local curvature's): their base point was solved from the origin and searched,
or from a run's anchors or a fit's held modes, and every differenced point
belongs to the maxima the base holds, since the derivative there is their
term's. Another start can only cost time or, joining at a point a maximum the
base does not hold, difference across the jump. On the Fisher example's final
model (11 effects a person) the probes made each gradient 1.6 times slower.
The known modes and the search past a fold were run at every point until
2026-12-28. A unit held at one of its two maxima, the other a known mode
(test_placed.jl's sign fixture), had its points take the other and the
Hessian was that maximum's, -13 where the held term's was -474. On the affect
pilot (1,321 persons of 46 effects) the search past a fold was half of a
point's time for a person with other maxima near a fold, 7 s for one, which
the other threads waited for (CT-SEM
review/LAPLACE-hessian-points-took-starts-centre-did-not-2026-12-28.md).

`g_U` is a log likelihood minus a quadratic, so its curvature is negative
definite near the mode and Newton is the right method; away from the mode, and
for a nonlinear process model, it need not be. Two guards, both visible in the
diagnostics rather than silent: a curvature that is not negative definite is
shifted until it is and the unit flagged as repaired, and a step that does not
improve `g_U` is halved before the iteration gives up.

`retain` per call is for a caller that chains related solves and owns what
`laplace.modes[U]` holds between them: the sequential pass starts each
truncated record from the mode of the record one row shorter, and the first
from the origin, so its result is still a function of theta alone.
"""
_laplace_solve_unit_mode!(laplace::CTSEMLaplaceObjective, U::Integer,
    values::AbstractVector{Float64}, Ls::Vector{Matrix{Float64}};
    retain::Bool=_LAPLACE_WARM_START[]) =
    _laplace_solve_unit_mode!(laplace, U, values, Ls,
        _laplace_workspace!(laplace, Float64, length(values)); retain=retain)

# With the slot's workspace in hand: called with it concretely typed, Newton and
# the probes below are static calls, and nothing they return is boxed.
function _laplace_solve_unit_mode!(laplace::CTSEMLaplaceObjective, U::Integer,
    values::AbstractVector{Float64}, Ls::Vector{Matrix{Float64}}, aws;
    retain::Bool=_LAPLACE_WARM_START[])
    d = laplace.units.dims[U]
    if d == 0
        # No coordinate: the mode is empty and found, and its value is the
        # members' profile, one forward pass each.
        _laplace_record_empty_mode!(laplace, U)
        value = _laplace_unit_loglik_value(laplace, U, values, Ls, laplace.modes[U], aws,
            laplace.modes[U]).value
        return (u=laplace.modes[U], value=value, converged=isfinite(value), final=nothing)
    end
    # Within an optimisation, from the unit's mode at the last accepted point
    # and nothing else (`_ctsem_anchor_start!`): see there for why. After a
    # fit, from its modes held (`ctsem_laplace_hold_modes!`), the same way.
    if !retain && !isempty(laplace.anchors) && length(laplace.anchors[U]) == d
        held = _laplace_newton_unit_mode(laplace, U, values, Ls, aws,
            laplace.anchors[U]; warm=true)
        # A nested unit's blocks' other maxima, from where they stood at the
        # last accepted point: the evaluation follows them given the unit's
        # maximum (`_laplace_block_sums`).
        laplace.block_modes[U] = (isempty(laplace.block_anchors) ||
            U > length(laplace.block_anchors)) ? CTSEMBlockMode[] :
            laplace.block_anchors[U]
        # A unit with other maxima follows each from its own anchor
        # (`_laplace_follow_modes`); the sum over them decides its term
        # (`_laplace_mode_sum`), and the first kept stands as its mode till then.
        if _LAPLACE_MODE_SUM[] && !isempty(laplace.alt_anchors) &&
                !isempty(laplace.alt_anchors[U])
            kept = _laplace_follow_modes(laplace, U, values, Ls, aws, held)
            if !isempty(kept)
                lead = kept[1]
                laplace.modes[U] = lead.u
                laplace.alt_modes[U] = Vector{Float64}[m.u for m in kept[2:end]]
                laplace.inner_iterations[U] = sum(m.iterations for m in kept)
                laplace.inner_gradient[U] = maximum(m.gradmax for m in kept)
                laplace.inner_converged[U] = true
                laplace.hessian_repaired[U] = any(m.repaired for m in kept)
                return (u=lead.u, value=lead.value, converged=true, final=lead.final)
            end
        elseif held.converged && isfinite(held.value)
            laplace.modes[U] = held.u
            isempty(laplace.alt_modes[U]) || (laplace.alt_modes[U] = Vector{Float64}[])
            laplace.inner_iterations[U] = held.iterations
            laplace.inner_gradient[U] = held.gradmax
            laplace.inner_converged[U] = true
            laplace.hessian_repaired[U] = held.repaired
            return (u=held.u, value=held.value, converged=true, final=held.final)
        end
    end
    # The unit's other maxima as they stood, which a warm solve (`retain`)
    # follows below.
    previous_alts = laplace.alt_modes[U]
    # Newton copies its start, so neither needs a vector of its own.
    origin = _laplace_scratch_vector!(laplace, Float64, d, :mode_origin)
    retained = retain ? laplace.modes[U] : fill!(origin, 0.0)
    started_warm = any(!iszero, retained)
    # From a retained mode the solve steps first on the curvature kept at it,
    # where there is one, as an anchored solve does on its anchor's: a
    # Hessian's points keep the curvatures at their centre's modes
    # (`_laplace_mode_curvatures`).
    warm = _laplace_newton_unit_mode(laplace, U, values, Ls, aws, retained;
        warm=started_warm)
    best = warm
    fromwarm = started_warm
    # A search's start is the origin, and that is not a detail of the
    # iteration: it is what makes the value a function of theta. (An anchored
    # solve, above, does not search; a run's anchors are its own, and its end
    # searches again: `_ctsem_anchor_start!`.)
    #
    # Newton warm-started from the mode the last evaluation left is the obvious
    # economy, and it is sound exactly when `g_U` has one mode -- which it does
    # for a linear-Gaussian model, where the integrand is Gaussian in `u` and
    # the inner problem is concave. It is not, for a nonlinear one. Measured on
    # a 50-subject model with a random `-log1p_exp(-param)` drift, at one fixed
    # parameter vector, alternating with distant evaluations:
    #
    #     from the origin   -3234.201758   every time, |dg/du| 4.1e-9
    #     warm              -3234.201758
    #     warm              -3387.582975   same theta, |dg/du| 4.4e-6
    #     warm              -3354.568832
    #
    # Every warm value is a different stationary point and every one is worse.
    # An outer optimiser handed that is not maximising a function: its own trace
    # climbed to -3234.20 and the re-evaluation of that same minimizer returned
    # -3349.14, and over eight seeded starts three reached the optimum, one
    # stopped at a log likelihood of -1.5e7 with a gradient of 2.4e15. From the
    # origin, eight of eight, all to -2959.05.
    #
    # The origin is the population mean, it is the same point for every caller
    # and always inside the support, and it costs the inner iterations the warm
    # start would have saved: 16% on a 200-subject linear-Gaussian fit where the
    # warm start is safe -- identical estimate, identical outer iterations -- and
    # less than nothing on the model above, where a poisoned mode costs the outer
    # optimiser far more than the inner solve ever saved.
    #
    # `_LAPLACE_WARM_START` turns it back on, to measure that. When it is on, a
    # warm start that fails is retried from the origin and the better of the two
    # kept, which is the guard that used to stand here on its own.
    if !warm.converged && started_warm
        cold = _laplace_newton_unit_mode(laplace, U, values, Ls, aws,
            fill!(origin, 0.0))
        if cold.converged || (isfinite(cold.value) &&
                (!isfinite(best.value) || cold.value > best.value))
            best = cold
            fromwarm = false
        end
    end
    # Where Newton from the origin does not end, the search goes on from the
    # first of the unit's known modes from which it does (`known`: the fit's,
    # and those a run is handed for its opening search). Taken only after the
    # origin's solve had ended, they could not help the unit that needed them
    # most. On a choice and response time model with contaminant trials, a
    # person answering faster than the population's nondecision time had no
    # solve from the origin at a finer rule's nodes, where the stage before
    # held its mode, and that level could not start (CT-SEM
    # scripts/ddm-eval-cost-2026-12/stage_starts.R).
    if !best.converged && !isempty(laplace.known[U])
        for start in laplace.known[U]
            length(start) == d || continue
            r = _laplace_newton_unit_mode(laplace, U, values, Ls, aws, start)
            (r.converged && isfinite(r.value)) || continue
            best = r
            fromwarm = false
            break
        end
    end
    # Then from the origin again in limited steps (`_LAPLACE_RETRY_REACH`).
    # Where the curvature is indefinite, the repaired one's step can be many
    # prior sds long and end where a person's dynamics explode. The value there
    # is rounding error: on an ordinal model of couples, -2465 or -8.9e24 at
    # points 1e-14 apart. Accepted by chance, such a point has a curvature of
    # 1e40, no step from it gains, and one couple of 116 refused the fit's
    # start (CT-SEM scripts/ordinal-wide-categories-2026-12/).
    if !best.converged
        for reach in _LAPLACE_RETRY_REACH
            r = _laplace_newton_unit_mode(laplace, U, values, Ls, aws,
                fill!(origin, 0.0); reach=reach,
                maxiter=min(laplace.inner_maxiter, _LAPLACE_RETRY_MAXITER))
            (r.converged && isfinite(r.value)) || continue
            _CTSEM_OPCOUNT.inner_limited[] += 1
            best = r
            fromwarm = false
            break
        end
    end
    # Not where every unit's inner problem is a concave quadratic: there is no
    # second maximum to find, and screening for one cost 25-50% of an
    # evaluation on random-intercept models, values unchanged
    # (scripts/gsm-uncertainty-2026-10/warm_reference.R).
    # Every maximum the search reaches, for the sum over them
    # (`_laplace_mode_sum`); the choice of one below is the probes' as before.
    set = (_LAPLACE_MODE_SUM[] && best.converged) ? Any[best] : nothing
    # A nested unit's blocks keep their own other maxima (`_laplace_block_sum`),
    # each block's search on its subtree (`_laplace_probe_nested`).
    nblocks = length(laplace.units.blocks[U])
    blockset = (set !== nothing && nblocks > 1 && !_laplace_joint_hybrid(laplace)) ?
        [Vector{Float64}[] for _ in 1:nblocks] : nothing
    # A warm solve follows the unit's other maxima from where they stood, as
    # an anchored one does: a Hessian's differencing points all start from the
    # same modes (`_laplace_mode_snapshot`), every one of them.
    if set !== nothing && retain
        for a in previous_alts
            length(a) == d || continue
            r = _laplace_newton_unit_mode(laplace, U, values, Ls, aws, a)
            (r.converged && isfinite(r.value)) || continue
            _laplace_mode_join!(set, laplace, U, values, Ls, aws, r)
        end
        if blockset !== nothing
            for e in laplace.block_modes[U]
                1 <= e.b <= nblocks && push!(blockset[e.b], e.y)
            end
        end
    end
    # A differencing point's solve that ended from the mode it was handed
    # holds its centre's maxima, followed above, and takes no other start: a
    # maximum joined here is one the centre does not hold.
    following = fromwarm && _LAPLACE_WARM_START[]
    if _LAPLACE_MODE_PROBES[] && !_laplace_unit_quadratic(laplace, U) && best.converged && 0 < d &&
            !following
        best = _laplace_probe_modes(laplace, U, values, Ls, aws, best; set=set,
            blockset=blockset)
    end
    # And, in a run's search where it stops, from random starts about the
    # maximum found so far (`_LAPLACE_RANDOM_STARTS`), each taken as a known
    # mode is: Newton on the whole unit, and for a nested unit what its blocks
    # take of the maximum it reaches as their own (`_laplace_block_project!`).
    # Not where the unit is a concave quadratic, which has one maximum. Before
    # the known modes, so that the starts are about what the parameters alone
    # give and a search repeated at a point takes the same ones: after them,
    # a maximum the first search found would move the second's starts.
    (best.converged && !following && laplace.random_starts > 0 &&
        !_laplace_unit_quadratic(laplace, U)) &&
        (best = _laplace_known_modes(laplace, U, values, Ls, aws, best; set=set,
            blockset=blockset, starts=_laplace_random_starts(laplace, U, best.u)))
    # And from the modes the fit saw where this unit's term jumped.
    (best.converged && !following && !isempty(laplace.known[U])) &&
        (best = _laplace_known_modes(laplace, U, values, Ls, aws, best; set=set,
            blockset=blockset))
    # And past a maximum near its fold, the one it hands over to: for a nested
    # unit, past a block's configuration near its fold, given the rest.
    if set !== nothing && best.converged && !following
        blockset === nothing ? _laplace_partner_modes!(set, laplace, U, values, Ls, aws) :
            _laplace_block_partners!(blockset, laplace, U, values, Ls, aws, copy(best.u);
                curvature=best.final)
    end
    # And each block at its best configuration given the others, as they move
    # one another through the unit's shared effects.
    (blockset !== nothing && best.converged) &&
        (best = _laplace_block_settle!(blockset, laplace, U, values, Ls, aws, best))
    # Bound once for the comprehension, which captures what it reads: `best`,
    # assigned above more than once, would be a `Core.Box`.
    chosen = best.u
    laplace.modes[U] = chosen
    found_alts = set === nothing ? Vector{Float64}[] :
        Vector{Float64}[m.u for m in set if _laplace_maxabsdiff(m.u, chosen) >= 1e-4]
    # A nested unit keeps as maxima of its own only those that are no block's
    # other maximum: the rest are its persons' (`_laplace_block_project!`).
    laplace.alt_modes[U] = blockset === nothing ? found_alts :
        Vector{Float64}[m for m in found_alts if !_laplace_block_project!(blockset,
            laplace, U, values, Ls, aws, collect(Float64, chosen), m)]
    laplace.block_modes[U] = blockset === nothing ? CTSEMBlockMode[] :
        CTSEMBlockMode[CTSEMBlockMode(b, y) for b in 1:nblocks for y in blockset[b]]
    laplace.inner_iterations[U] = best.iterations
    laplace.inner_gradient[U] = best.gradmax
    laplace.inner_converged[U] = best.converged
    laplace.hessian_repaired[U] = best.repaired
    return (u=best.u, value=best.value, converged=best.converged,
        final=best.final)
end

"""
    _laplace_mode_curvature(laplace, U, values, Ls, m)

Unit `U`'s exact curvature at the maximum `m`, a Newton result
(`_laplace_newton_unit_mode`): the one its solve ended on (`final`), which the
term reads too (`_laplace_unit_primal`'s `given`), so to read and never to
write; formed here only where the solve kept none, as one that ended on a
repaired curvature.

Formed again at every maximum for the search past a fold
(`_laplace_partner_modes!`, `_laplace_block_partners!`), it was one in three of
the exact curvatures of a Hessian's points while their solves searched there
too (`_laplace_solve_unit_mode!`):
on the affect pilot (1,321 persons of 46 effects, dev1, 10 threads) 15% of the
time of a column's two points (CT-SEM
scripts/gpu-laplace-units-assessment-2026-12/hessian_point_pair_whole_objective_profile.R).
"""
function _laplace_mode_curvature(laplace::CTSEMLaplaceObjective, U::Integer,
    values::AbstractVector{Float64}, Ls::Vector{Matrix{Float64}}, m)
    final = m.final
    final isa CTSEMBlockMatrix{Float64} && return final
    return _laplace_unit_curvature(laplace, U, values, Ls,
        collect(Float64, m.u))::CTSEMBlockMatrix{Float64}
end

"""
    _laplace_partner_modes!(set, laplace, U, values, Ls, aws)

For each maximum in `set` near its fold -- its curvature's smallest eigenvalue
under `_LAPLACE_MODE_FADE`, where its weight in the unit's combination fades
(`_laplace_mode_sum`) -- Newton from points 0.25 to 2 prior units either way
along that eigenvector, and the maxima it reaches joined to `set`
(`_laplace_mode_join!`). Past the fold the inner solve falls into one of them,
and the combination hands the fading maximum's weight over to it only if it
holds it. The probes do not reach it: their reach along a direction scales as
one over the square root of its precision, far past a neighbour that close
(the affect pilot's unit 894, at its fold an eigenvalue of 3e-4 and another
maximum 0.54 away, which the search never found; the run jumped there).
"""
function _laplace_partner_modes!(set, laplace::CTSEMLaplaceObjective, U::Integer,
    values::AbstractVector{Float64}, Ls::Vector{Matrix{Float64}}, aws)
    d = laplace.units.dims[U]
    d == 0 && return set
    blocks = laplace.units.blocks[U]
    for i in 1:length(set)
        u = copy(set[i].u)
        # The softest direction from the curvature's own blocks
        # (`_laplace_block_lowest`): a nested unit made dense was its width
        # cubed, hours at each maximum for a study of thousands.
        M = _laplace_mode_curvature(laplace, U, values, Ls, set[i])
        low = _laplace_block_lowest(M, blocks, _LAPLACE_MODE_FADE)
        if low === nothing
            Md = _laplace_block_dense(M, blocks, d)
            all(isfinite, Md) || continue
            E = _ctsem_symeig(_dense_sym(Matrix{Float64}(Md)))
            E.values[1] < _LAPLACE_MODE_FADE || continue
            v = E.vectors[:, 1]
        else
            isempty(low.values) && continue
            v = low.vectors[:, 1]
        end
        for s in (0.25, 0.5, 1.0, 2.0), sgn in (1.0, -1.0)
            r = _laplace_newton_unit_mode(laplace, U, values, Ls, aws, u .+ (sgn * s) .* v)
            (r.converged && isfinite(r.value)) || continue
            _laplace_mode_join!(set, laplace, U, values, Ls, aws, r)
        end
    end
    return set
end

"""What the mode solve records for a unit with no coordinate: an empty mode,
found at once."""
function _laplace_record_empty_mode!(laplace::CTSEMLaplaceObjective, U::Integer)
    isempty(laplace.modes[U]) || (laplace.modes[U] = Float64[])
    isempty(laplace.alt_modes[U]) || (laplace.alt_modes[U] = Vector{Float64}[])
    isempty(laplace.block_modes[U]) || (laplace.block_modes[U] = CTSEMBlockMode[])
    laplace.inner_iterations[U] = 0
    laplace.inner_gradient[U] = 0.0
    laplace.inner_converged[U] = true
    laplace.hessian_repaired[U] = false
    return nothing
end

"""
    _laplace_inner_tolerance(laplace, value)

How small the inner gradient has to be for the mode to count as found.

`inner_tol` alone is an absolute bound, and an absolute bound on a gradient is
the same mistake the outer `g_tol` makes: it asks for a number of digits that
depends on how large the unit's objective happens to be. On a 25-subject
ordinal model one unit stalled at `1.009e-10` against a tolerance of `1e-10` --
missing by one percent -- and because a unit that misses makes the *whole*
trial point invalid, the outer line search lost 50 of its 89 evaluations to it
and stopped after three iterations, 129 log units short.

What actually has to be true is that the mode is precise enough for the value
and the gradient to be reproducible. At a maximum the value error is second
order in the mode error, so stopping at `|g| = ε` costs about `ε²/2λ` in the
value -- 2e-17 at `ε = 1e-8`, which is below the last bit of a log likelihood
of order 1e3. The outer gradient's error is first order, about `ε` times a
cross-derivative of order ten, so 1e-7 at the same `ε`; the outer tolerance
this feeds is `1e-6 * |value|`, around 1e-3 here, so that is four orders of
margin. A relative floor of `1e-10` with the absolute one kept underneath it
sits comfortably inside all of that.

So comfortably that it is worth knowing what loosening it would buy, since the
floor is the only lever on the mode solve's cost: it decides whether a unit
takes one Newton step or two, and the line search accepts the full step every
time, so a solve is one member sweep at the origin plus one per step. Where the
random effects enter through a transform, the first step leaves `|dg/du|`
around 5e-6 and the second drives it to 6e-15 -- ten million times past what is
asked -- for a third sweep over every member of every unit.

Measured on dev1, fitting a 200-subject one-latent model simulated from known
parameters to convergence, each setting twice in both orders, at 200 units of
one subject and at 20 units of ten. Speedup, then sweeps, then the largest
parameter change against the fit at the default:

    1e-9    1.03  0.96  3.7e-7      1e-8    1.11  0.88  2.5e-6
    1e-7    1.17  0.82  6.0e-5

About a ninth of a fit for a sixth decimal place. Not taken: the estimates move,
and a looser floor puts a discontinuity into the objective wherever a unit flips
between one step and two, which the outer optimiser feels as a different path --
at 1e-9 that path effect is larger than the saving and one shape came out
slower. Recorded here rather than made a setting, so that the next person to
look at the mode solve has the number.
"""
@inline _laplace_inner_tolerance(laplace::CTSEMLaplaceObjective, value::Real) =
    max(laplace.inner_tol, 1e-10 * (one(value) + abs(value)))

"""
    _laplace_stationary_gain(gradient, step)

How much objective one Newton step was predicted to gain: `g' M^-1 g / 2`.

`step` is `M^-1 g` and is already computed by the solve, so this costs a dot
product. It is the quantity `_laplace_newton_unit_mode` needs when its line
search comes back empty -- in the same units as the value, which is the only
comparison that survives a reparameterisation of `u`. `Inf` when it is not
finite, so an unusable number can never certify a mode.
"""
@inline function _laplace_stationary_gain(gradient::AbstractVector,
        step::AbstractVector)
    isempty(gradient) && return 0.0
    gain = dot(gradient, step) / 2
    isfinite(gain) ? abs(gain) : Inf
end

"""Whether `step` cannot move `u`: every entry under the resolution of a double at
the coordinate's size, or at one, the effects' prior sd. A step that is not a
number moves it, to somewhere the line search finds no value."""
@inline function _laplace_step_stuck(u::AbstractVector{Float64}, step::AbstractVector{Float64})
    @inbounds for i in eachindex(u, step)
        abs(step[i]) <= eps(Float64) * max(abs(u[i]), 1.0) || return false
    end
    return true
end

"""
    _laplace_floor_step(laplace, gradient, step, value)

Whether a Newton step's predicted gain (`_laplace_stationary_gain`) is below
what the value resolves (`_laplace_inner_tolerance`), so that no line search
can rank its trials. There a step on an unrepaired curvature is taken where it
at least halves the gradient (`_laplace_floor_step_taken`, SR1's test of
whether its matrix still describes the unit). Otherwise the solve is at its
floor where the curvature is exact, and forms the exact one where it is an
update (the unit mode solve's). The unit mode solve, a placed rule's leaf and
Laplace's expansion read it alike; the categorical mode solve's `_newton_gain`
against `_mode_tolerance` is the same test.

Measured on the adequacy tutorial's second-order candidate (Fisher data, 40
units, one thread, dev3) as its inertia time went from 1 h to 1e-6 h: the
units' values carried 5e-14 of roundoff at their modes, then 1e-12 at 1e-4 h
and 5e-11 at 1e-6 h. Every step below that spent the twenty halvings of a line
search that could not rank it, a step taken whenever the gradient fell at all
walked four units to the 200-iteration cap on the gradient's noise, and a value
took 402 s against 15.
"""
@inline _laplace_floor_step(laplace::CTSEMLaplaceObjective, gradient::AbstractVector,
    step::AbstractVector, value::Real) =
    _laplace_stationary_gain(gradient, step) <= _laplace_inner_tolerance(laplace, value)

"""Whether a step taken at the floor (`_laplace_floor_step`) found anything: its
gradient at most half the one it left."""
@inline _laplace_floor_step_taken(before::AbstractVector, after::AbstractVector) =
    maximum(abs, after; init=0.0) <= maximum(abs, before; init=0.0) / 2

"""
`_laplace_loading_chain!` for one member into its own slice of `out`, from
`start + 1`: its gradient on its chain's coordinates, a level at a time in
level order, the subject level's followed by the member's missing TI values
(`_LaplacePSR1`'s layout).
"""
function _laplace_member_chain_out!(out::Vector{Float64}, start::Int,
    grad::AbstractVector, spec::CTSEMLaplaceSpec, Ls, offsets::AbstractVector{Int})
    pos = start
    @inbounds for l in eachindex(spec.levels)
        level = spec.levels[l]
        k = nrandomeffects(level)
        r = nlatent(level)
        if !(k == 0 || r == 0)
            L = Ls[l]
            for q in 1:r
                a = 0.0
                for pp in 1:k
                    a += L[pp, q] * Float64(grad[level.re_index[pp]])
                end
                out[pos + q] = a
            end
            pos += r
        end
        if l == 1
            for t in 1:_laplace_nti(offsets)
                out[pos + t] = offsets.ti_sigma[t] * Float64(grad[offsets.ti_pos[t]])
            end
            pos += _laplace_nti(offsets)
        end
    end
    return out
end

"""
The inner solve's partitioned SR1 (Griewank and Toint) for a nested unit of
several members, whose curvature is block-sparse and a rank-one update would
fill: `M = I + sum_m E_m`, `E_m` member `m`'s share of minus the log
likelihood's Hessian on its chain's coordinates (`S`, a level at a time, from
`start[m] + 1`; `E_m` column-major from `estart[m] + 1`), each updated by SR1
from its own secant, the change in its own gradient (`_laplace_member_chain_out!`).
From an exact curvature each `E_m` takes its member's entries, an entry several
members share (a study's own block) split between them equally: the sum is the
curvature, and the split only where each update starts. `blockof` and `place`
say where a coordinate sits in the block matrix. Slot scratch throughout, so a
solve allocates nothing for it.
"""
struct _LaplacePSR1
    S::Vector{Int}
    start::Vector{Int}
    estart::Vector{Int}
    E::Vector{Float64}
    pcur::Vector{Float64}
    ptry::Vector{Float64}
    blockof::Vector{Int}
    place::Vector{Int}
    sbuf::Vector{Float64}
    rbuf::Vector{Float64}
end

function _laplace_psr1(laplace::CTSEMLaplaceObjective, U::Integer,
    blocks::Vector{CTSEMLaplaceBlock})
    spec = laplace.spec
    members = laplace.units.members[U]
    offsets = laplace.units.offsets[U]
    nm = length(members)
    d = laplace.units.dims[U]
    start = _laplace_scratch_vector!(laplace, Int, nm + 1, :psr1_start)
    estart = _laplace_scratch_vector!(laplace, Int, nm + 1, :psr1_estart)
    start[1] = 0
    estart[1] = 0
    widest = 0
    for m in 1:nm
        n = _laplace_nti(offsets[m])
        for level in spec.levels
            k, r = nrandomeffects(level), nlatent(level)
            (k == 0 || r == 0) && continue
            n += r
        end
        start[m + 1] = start[m] + n
        estart[m + 1] = estart[m] + n * n
        widest = max(widest, n)
    end
    S = _laplace_scratch_vector!(laplace, Int, start[nm + 1], :psr1_S)
    for m in 1:nm
        pos = start[m]
        for (l, level) in enumerate(spec.levels)
            k, r = nrandomeffects(level), nlatent(level)
            if !(k == 0 || r == 0)
                for q in 1:r
                    S[pos + q] = offsets[m][l] + q
                end
                pos += r
            end
            # The member's missing TI values, after the subject level's own
            # (`_laplace_member_chain_out!`).
            if l == 1
                for t in 1:_laplace_nti(offsets[m])
                    S[pos + t] = offsets[m].ti_start + t
                end
                pos += _laplace_nti(offsets[m])
            end
        end
    end
    blockof = _laplace_scratch_vector!(laplace, Int, d, :psr1_blockof)
    place = _laplace_scratch_vector!(laplace, Int, d, :psr1_place)
    for (b, block) in enumerate(blocks), i in 1:block.size
        blockof[block.offset + i] = b
        place[block.offset + i] = i
    end
    return _LaplacePSR1(S, start, estart,
        _laplace_scratch_vector!(laplace, Float64, estart[nm + 1], :psr1_E),
        _laplace_scratch_vector!(laplace, Float64, start[nm + 1], :psr1_p1),
        _laplace_scratch_vector!(laplace, Float64, start[nm + 1], :psr1_p2),
        blockof, place,
        _laplace_scratch_vector!(laplace, Float64, widest, :psr1_s),
        _laplace_scratch_vector!(laplace, Float64, widest, :psr1_r))
end

# The ancestor slot of block `a` among inner block `b`'s ancestors.
@inline function _psr1_slot(blocks::Vector{CTSEMLaplaceBlock}, b::Int, a::Int)
    t = findfirst(==(a), blocks[b].ancestors)
    t === nothing && error("blocks $(b) and $(a) are not inner and ancestor")
    return t
end

"""Each member's `E_m` from the exact curvature `M` (`_LaplacePSR1`)."""
function _laplace_psr1_init!(P::_LaplacePSR1, M::CTSEMBlockMatrix{Float64},
    blocks::Vector{CTSEMLaplaceBlock})
    nm = length(P.start) - 1
    @inbounds for m in 1:nm
        s0, e0 = P.start[m], P.estart[m]
        n = P.start[m + 1] - s0
        for j in 1:n, i in 1:n
            c1, c2 = P.S[s0 + i], P.S[s0 + j]
            b1, b2 = P.blockof[c1], P.blockof[c2]
            p1, p2 = P.place[c1], P.place[c2]
            v = if b1 == b2
                M.diag[b1][p1, p2] - (p1 == p2 ? 1.0 : 0.0)
            elseif b1 < b2
                M.coupling[b1][_psr1_slot(blocks, b1, b2)][p1, p2]
            else
                M.coupling[b2][_psr1_slot(blocks, b2, b1)][p2, p1]
            end
            P.E[e0 + (j - 1) * n + i] = v / length(blocks[min(b1, b2)].members)
        end
    end
    return P
end

"""`I + sum_m E_m` into the block matrix `M` (`_LaplacePSR1`)."""
function _laplace_psr1_assemble!(M::CTSEMBlockMatrix{Float64}, P::_LaplacePSR1,
    blocks::Vector{CTSEMLaplaceBlock})
    for (b, block) in enumerate(blocks)
        D = M.diag[b]
        fill!(D, 0.0)
        @inbounds for t in 1:block.size
            D[t, t] = 1.0
        end
        for t in eachindex(block.ancestors)
            fill!(M.coupling[b][t], 0.0)
        end
    end
    nm = length(P.start) - 1
    @inbounds for m in 1:nm
        s0, e0 = P.start[m], P.estart[m]
        n = P.start[m + 1] - s0
        for j in 1:n, i in 1:n
            c1, c2 = P.S[s0 + i], P.S[s0 + j]
            b1, b2 = P.blockof[c1], P.blockof[c2]
            v = P.E[e0 + (j - 1) * n + i]
            if b1 == b2
                M.diag[b1][P.place[c1], P.place[c2]] += v
            elseif b1 < b2
                M.coupling[b1][_psr1_slot(blocks, b1, b2)][P.place[c1], P.place[c2]] += v
            end
        end
    end
    return M
end

"""
Each member's SR1 update from the accepted step `u - uold` and the change in
its own gradient, `pold - pnew` its secant (`_LaplacePSR1`); skipped, as the
dense update is, where the denominator is too small to trust.
"""
function _laplace_psr1_update!(P::_LaplacePSR1, u::Vector{Float64},
    uold::Vector{Float64}, pnew::Vector{Float64}, pold::Vector{Float64})
    nm = length(P.start) - 1
    sv, rv = P.sbuf, P.rbuf
    @inbounds for m in 1:nm
        s0, e0 = P.start[m], P.estart[m]
        n = P.start[m + 1] - s0
        for i in 1:n
            sv[i] = u[P.S[s0 + i]] - uold[P.S[s0 + i]]
        end
        den = 0.0
        rn = 0.0
        sn = 0.0
        for i in 1:n
            acc = 0.0
            for j in 1:n
                acc += P.E[e0 + (j - 1) * n + i] * sv[j]
            end
            rv[i] = (pold[s0 + i] - pnew[s0 + i]) - acc
            den += rv[i] * sv[i]
            rn += rv[i]^2
            sn += sv[i]^2
        end
        abs(den) > 1e-8 * sqrt(rn * sn) || continue
        for j in 1:n, i in 1:n
            P.E[e0 + (j - 1) * n + i] += rv[i] * rv[j] / den
        end
    end
    return P
end

"""
The dense SR1 update of `B` from the accepted step `u - uold` and the change
in the gradient: the curvature is minus the gradient's Jacobian, so its secant
is the old gradient less the new. Skipped where the denominator is too small
to trust. `sstep` and `rvec` are scratch.
"""
function _laplace_sr1_update!(B::Matrix{Float64}, sstep::Vector{Float64},
    rvec::Vector{Float64}, u::Vector{Float64}, uold::Vector{Float64},
    gnew::Vector{Float64}, gold::Vector{Float64})
    d = length(u)
    @inbounds for i in 1:d
        sstep[i] = u[i] - uold[i]
    end
    @inbounds for i in 1:d
        acc = 0.0
        for j in 1:d
            acc += B[i, j] * sstep[j]
        end
        rvec[i] = (gold[i] - gnew[i]) - acc
    end
    den = dot(rvec, sstep)
    if abs(den) > 1e-8 * norm(rvec) * norm(sstep)
        @inbounds for j in 1:d, i in 1:d
            B[i, j] += rvec[i] * rvec[j] / den
        end
    end
    return B
end

"""
    _laplace_newton_unit_mode(laplace, U, values, Ls, aws, start)

Newton on `g_U` from one given starting point, reporting what happened rather
than writing anything back.

Split out of `_laplace_solve_unit_mode!` so that the same iteration can be run
twice from different starts -- see the cold retry there. `reach` is the longest
step it tries, in prior sds, and `maxiter` its iterations, for the retry there
with limited steps.
"""
function _laplace_newton_unit_mode(laplace::CTSEMLaplaceObjective, U::Integer,
    values::AbstractVector{Float64}, Ls::Vector{Matrix{Float64}}, aws,
    start::AbstractVector{Float64}; warm::Bool=false, reach::Float64=Inf,
    maxiter::Int=laplace.inner_maxiter)
    d = laplace.units.dims[U]
    blocks = laplace.units.blocks[U]
    # The current point and the trial, with their gradients, swapped when a step
    # is accepted; the curvature, its factorization and the step. All the
    # slot's: a step uses each once, and building them fresh was most of what a
    # small unit's mode solve allocated. `start` is read, not written. Only the
    # mode found is the caller's, copied out at the end, because it is kept
    # (`laplace.modes[U]`, and every mode the probes reach).
    u = copyto!(_laplace_scratch_vector!(laplace, Float64, d, :newton_u1), start)
    utry = _laplace_scratch_vector!(laplace, Float64, d, :newton_u2)
    gcur = _laplace_scratch_vector!(laplace, Float64, d, :newton_g1)
    gtry = _laplace_scratch_vector!(laplace, Float64, d, :newton_g2)
    step = _laplace_scratch_vector!(laplace, Float64, d, :newton_step)
    Mwork = _laplace_scratch_blockmatrix!(laplace, Float64, U, blocks, :newton_M)
    fstore = _laplace_factor_store!(laplace, Float64, U)
    repaired = false
    converged = false
    iterations = 0
    # The last exact curvature formed, before any repair, for
    # `_laplace_probe_modes`: one step from the mode, so its directions are the
    # mode's, never an SR1 update. The slot's scratch, so read it before the
    # next solve on this slot.
    curvature = nothing
    keep = _LAPLACE_MODE_PROBES[] && d > 0
    # The curvature is most of what a mode solve costs (60-70% of a Laplace
    # evaluation, dev1), and Newton formed it afresh at every iteration. Here it
    # is formed exactly at the first iterate -- so the solve stays a function of
    # the parameters alone, from the origin as before; started instead from the
    # prior's identity, which forms nothing there, solves were 5-15% slower on
    # wide2 and bigre (dev2), the first poor step forming it anyway after the
    # steps it wasted -- and then updated by
    # SR1 from each accepted step's change in the gradient, as the finish's walk
    # updates its Hessian, until a step shows the matrix no longer describes the
    # unit: one the line search had to shorten, or one that did not halve the
    # gradient. Then it is formed exactly again. The Laplace term at the mode
    # forms its own exact curvature (`_laplace_unit_primal`), so nothing the
    # objective reports rests on an updated matrix. The probes read the last
    # exact curvature, which every solve ends on (below). Not on a unit of
    # several members under nested blocks, whose curvature is stored
    # block-sparse and a rank-one update would fill (`_laplace_dense_unit`).
    #
    # Where the solve ends must not depend on which, and the gradient bound
    # alone did not say it: it is relative to the unit's value
    # (`_laplace_inner_tolerance`), so it says the gradient is small, not that
    # the mode is near, and a solve could stop anywhere up to the bound over
    # the curvature short of it -- 2e-8 for exact Newton on a 15-effect model,
    # more for an updated curvature, which converges only superlinearly and
    # stopped just under the bound. On the affect pilot (35 effects a unit)
    # SR1 moved the objective 1.7e-6, above the outer gap tolerance, and the
    # gradient 1e-4 in the loadings, against Newton; neither was the mode. So
    # the solve ends only when the Newton step on the exact curvature at the
    # point is under `inner_tol`, and that curvature is the term's too
    # (`final`). An SR1 solve reaches it by its own steps: where they no
    # longer halve the gradient (the floor steps, below), the exact one is
    # formed at the same point to verify it. Neither the step bound nor a
    # failed line search
    # is read from an updated matrix: like a repaired one, it does not measure
    # the distance to the mode.
    sr1 = _LAPLACE_INNER_SR1[] && d > 0 && _laplace_dense_unit(laplace, U)
    # The rest of the nested units update member by member (`_LaplacePSR1`).
    psr1 = _LAPLACE_INNER_SR1[] && d > 0 && !sr1
    P = psr1 ? _laplace_psr1(laplace, U, blocks) : nothing
    pcur = psr1 ? P.pcur : _LAPLACE_NO_CHAINS
    ptry = psr1 ? P.ptry : _LAPLACE_NO_CHAINS
    cstart = psr1 ? P.start : _LAPLACE_NO_CHAIN_START
    # Taken whether or not they are used: a local that is either `nothing` or
    # an array makes every call on it dynamic. Empty where SR1 does not run: a
    # nested unit's `d` by `d` was a gigabyte a slot for a study of thousands.
    B = _laplace_scratch_matrix!(laplace, Float64, sr1 ? d : 0, sr1 ? d : 0,
        :newton_sr1)
    sstep = _laplace_scratch_vector!(laplace, Float64, d, :newton_sr1_s)
    rvec = _laplace_scratch_vector!(laplace, Float64, d, :newton_sr1_r)
    exact = true
    # An anchored solve (`warm`) starts at its anchor, a step or two from its
    # mode, at parameters a step from the anchor's, so the exact curvature at
    # the anchor, which the evaluation that set the anchor formed, is nearly
    # this start's (`CTSEMUnitCurvature`). It is the first matrix, updated by
    # SR1 as any other, and the exact one is formed where a step is shortened
    # or does not halve the gradient, and at the end, as below. The anchor's,
    # not the last evaluation's: a value at given parameters must not depend
    # on what was evaluated before it. On the affect pilot a unit's exact
    # curvature was 35 ms and an anchored solve formed two, at its start and
    # at its end, with four gradients at 5 ms between: 156 ms a value 0.01
    # standard errors from the anchors' point against 57 at it (dev3, one
    # thread, `82_step_cost.R`).
    if warm && sr1 && _LAPLACE_WARM_CURVATURE[]
        wc = laplace.curvatures[U]
        if size(wc.anchor) == (d, d) && length(wc.anchor_at) == d && wc.anchor_at == start
            copyto!(B, wc.anchor)
            exact = false
        end
    end
    if warm && psr1 && _LAPLACE_WARM_CURVATURE[]
        wc = laplace.curvatures[U]
        if length(wc.anchor_elems) == length(P.E) && length(wc.anchor_at) == d &&
                wc.anchor_at == start
            copyto!(P.E, wc.anchor_elems)
            exact = false
        end
    end
    # Whether the step that reached `u` was taken on an exact curvature, and
    # whether `fstore` holds an exact, unrepaired factorization, whose solve
    # measures the distance left. A start was reached by no step: from any
    # start the first iterate's exact curvature measures the distance before
    # the solve ends, and costs nothing where it ends there, since the term
    # reads it (`final`). Counted as a step, as the origin once was, a start
    # under the gradient bound ended the solve where it began: an anchor from
    # the last accepted point, or a known mode, was then the unit's mode up to
    # the bound over the curvature short of it, while a start a little further
    # out went on to the mode, and the affect pilot's unit 201 read 2.4e-7
    # lower at its anchors' own point than beside it.
    stepped_exact = false
    factored_exact = false
    # The exact curvature at the point the solve ends on, formed there for the
    # last decision, which the term then reads instead of forming it again
    # (`_laplace_unit_primal`'s `given`): one curvature a unit fewer.
    final = nothing
    current = _laplace_unit_objective_gradient(laplace, U, values, Ls, u, aws,
        gcur; chains=psr1 ? pcur : nothing, chain_start=psr1 ? cstart : nothing)
    if !isfinite(current.value) && any(!iszero, u)
        fill!(u, 0.0)
        current = _laplace_unit_objective_gradient(laplace, U, values, Ls, u, aws,
            gcur; chains=psr1 ? pcur : nothing, chain_start=psr1 ? cstart : nothing)
    end
    for iteration in 1:maxiter
        iterations = iteration
        small = d == 0 || maximum(abs, current.gradient) <
            _laplace_inner_tolerance(laplace, current.value)
        if small && d == 0
            converged = true
            break
        end
        # Reached by a step on a curvature the factorization repaired, the
        # point is measured on the exact curvature here: where that is repaired
        # too there is nothing exact to measure the distance with, and the
        # bound is all there is (below, after the factorization); where it
        # factors, its step decides, as anywhere. Taken on the bound alone, a
        # solve stopped where it began to make sense: the bound is relative to
        # the value, and at a trial point where a study unit's members
        # exploded (nested panel fixture, value -3e37 at the origin by the
        # filter of 2026-11, rounding error; -1.8e4 exactly) one
        # repaired step from the origin landed 2.6e18 prior sds out, under a
        # bound of 2e27, and that was the unit's mode. The probes then started
        # from it, 149 Newton solves to the iteration cap.
        verify = small && stepped_exact && !factored_exact
        verify && (exact = true)
        # Under the bound the distance to the mode is measured on the exact
        # curvature at this point, which is then the term's curvature too, so
        # the measurement costs nothing more. An SR1 solve first walks on, a
        # gradient a step, until its own steps find nothing more (below).
        small && !(sr1 || psr1) && (exact = true)
        # The band, not just the slot. Each Newton step builds the curvature
        # over every block, and that is the bulk of the primal -- passing only
        # the slot alone left the count at its default, so the whole mode solve
        # ran serially while everything else divided. It cost 4.6x down to
        # 1.2x on the value-only path and no test could have reported it.
        # Asserted: inference does not see through the curvature's routes, and
        # an untyped `M` made the factorization below a dynamic call that boxed
        # its result, every Newton step.
        M = if exact
            _CTSEM_OPCOUNT.inner_curvatures[] += 1
            Mx = _laplace_unit_curvature(laplace, U, values, Ls, u;
                into=Mwork)::CTSEMBlockMatrix{Float64}
            sr1 && _laplace_dense_of!(B, Mx, blocks)
            psr1 && _laplace_psr1_init!(P, Mx, blocks)
            Mx
        else
            psr1 ? _laplace_psr1_assemble!(Mwork, P, blocks) :
                _laplace_block_from_dense!(Mwork, B, blocks)
            Mwork
        end
        used_exact = exact
        keep && used_exact && (curvature = _laplace_copy_blockmatrix!(
            _laplace_scratch_blockmatrix!(laplace, Float64, U, blocks, :probe_curvature), M))
        fac = _laplace_factor_repaired!(M, blocks; store=fstore)
        factored_exact = used_exact && fac.ok && !fac.repaired
        repaired |= fac.repaired
        if verify && !factored_exact
            converged = true
            break
        end
        fac.ok || break
        _laplace_block_solve!(step, fac.factors, fac.coupling, blocks,
            current.gradient)
        # The step, too, says the mode is found: `M^-1 g` is how far it is, in
        # the effects' own standardised units, whatever the curvature. The
        # gradient bound alone cannot say so where the curvature is large,
        # because roundoff in `g` grows with it. A random T0MEANS whose state's
        # remaining variance is 1e-6 under no measurement error has a
        # curvature of 1e7, and its unit sat at |g| 3.3e-10 against a
        # tolerance of 1.4e-10 for 200 iterations with a step of 3e-17, then
        # failed the trial point. Not from a repaired curvature, whose step
        # does not measure the distance to a maximum.
        if !fac.repaired && maximum(abs, step) < laplace.inner_tol
            if exact
                converged = true
                final = _laplace_copy_blockmatrix(M)
                break
            end
            # An updated curvature's step this short is a floor step (below)
            # while it moves the point: the updated steps go on to the
            # gradient's roundoff, a gradient each, and the exact curvature is
            # formed where they end. Formed here, at a point up to `inner_tol`
            # from the mode, the term's log-determinant carried that distance
            # at first order, 1e-9 to 1e-8 nats an evaluation on the pilot
            # below. A step that moves nothing is a gradient of zero, which
            # `_laplace_floor_step_taken` reads as halved, to the iteration
            # cap.
            if _laplace_step_stuck(u, step) ||
                    !_laplace_floor_step(laplace, current.gradient, step, current.value)
                exact = true
                continue
            end
        end
        # Where the step's predicted gain is below what the value resolves, no
        # line search can rank its trials (`_laplace_floor_step`), and the
        # gradient ranks the step: taken where it halves the gradient. On the
        # exact curvature a step that does not is the mode in floating point.
        # On the affect pilot, well-conditioned units (curvature 1.3 to 134)
        # sat here one step short -- |g| 25-100 times the bound, the step
        # 1e3-1e4 times `inner_tol`, 1e-13 left to gain against a value of
        # -1000 -- and stopping them there made the objective differ by 1.1e-6
        # between Intel and AMD nodes, through the log-determinant at those
        # modes.
        #
        # On an updated curvature a step that does not halve the gradient says
        # only that the matrix no longer describes the unit, as after any
        # other step, and the exact one is formed. One that does is taken and
        # the matrix updated from its secant, as after any other, and such
        # steps go on under `inner_tol` (above) until one fails. The exact
        # curvature is then formed once, at a point its own step does not
        # improve, and is the term's: the solve still ends only on it. Formed
        # here first, as it was until 2026-12, it took one step of the size
        # the updated one's had and was formed again at the point that
        # reached: on the affect pilot's synthetic data (1,324 persons of 48
        # effects, a point 1e-5 from the anchors') both steps 1.9e-7 at the
        # median, 1,319 of the solves that way, and the two curvatures 40% of
        # an evaluation with its gradient. Taken on the updated one an
        # evaluation was 7.2 s against 8.6, and 8.2 against 9.6 a point 1e-3
        # away, the Newton step left at the modes 2e-15 at the median against
        # 4e-15 and 2e-13 (local, 12 threads; CT-SEM
        # scripts/inner-solve-exact-curvatures-2026-12).
        if !fac.repaired && _laplace_floor_step(laplace, current.gradient, step,
                current.value)
            utry .= u .+ step
            trial = _laplace_unit_objective_gradient(laplace, U, values, Ls,
                utry, aws, gtry; chains=psr1 ? ptry : nothing,
                chain_start=psr1 ? cstart : nothing)
            if isfinite(trial.value)
                if _laplace_floor_step_taken(current.gradient, gtry)
                    u, utry = utry, u
                    gcur, gtry = gtry, gcur
                    pcur, ptry = ptry, pcur
                    current = trial
                    stepped_exact = used_exact
                    if !used_exact
                        sr1 && _laplace_sr1_update!(B, sstep, rvec, u, utry, gcur, gtry)
                        psr1 && _laplace_psr1_update!(P, u, utry, pcur, ptry)
                    end
                    continue
                end
                if exact
                    converged = true
                    final = _laplace_copy_blockmatrix(M)
                    break
                end
            end
            # An updated curvature's step that found nothing, or had no value:
            # the exact one before any verdict.
            if !exact
                exact = true
                continue
            end
            # Not evaluable at its full length: the line search halves it.
        end
        longest = maximum(abs, step)
        longest > reach && (step .*= reach / longest)
        # A step too short to move the point, at its own size or at one prior
        # sd, moves it at no scale that matters, and the next iteration forms
        # the same curvature and takes the same step: the solve is stuck, at a
        # mode only where the bound says so. The line search accepts a trial
        # that loses nothing, and so accepted this one as often as it was let:
        # on the nested panel fixture at an explosive trial point a probe's
        # Newton reached a point where the repaired curvature's step was 1e-65,
        # and formed that curvature 144 times more, every probe of the unit's
        # 149 the same, 114 s a value. Near the origin a step of 1e-20 still
        # changes the bits, and the same unit, its values exact to a few nats,
        # took such a step 350 times (`_laplace_step_stuck`).
        utry .= u .+ step
        if _laplace_step_stuck(u, step)
            if !exact
                exact = true
                continue
            end
            converged = small
            break
        end
        accepted = false
        # Whether any trial could be evaluated at all, which is what separates
        # "there is nothing left to gain here" from "the step went somewhere
        # the model has no value". See the `stationary` branch below.
        evaluable = false
        # How far the value moves where the step predicts it should not: the
        # largest loss among the shortest trials, at most 2^-15 of the step,
        # where the quadratic predicts a change of 6e-5 of the step's gain.
        # What the value cannot resolve, measured (see `!accepted` below).
        noise = 0.0
        scale = 1.0
        for trialno in 1:20
            utry .= u .+ scale .* step
            trial = _laplace_unit_objective_gradient(laplace, U, values, Ls,
                utry, aws, gtry; chains=psr1 ? ptry : nothing,
                chain_start=psr1 ? cstart : nothing)
            evaluable |= isfinite(trial.value)
            if isfinite(trial.value) && trial.value >= current.value - 1e-12
                u, utry = utry, u
                gcur, gtry = gtry, gcur
                pcur, ptry = ptry, pcur
                current = trial
                accepted = true
                break
            end
            trialno > 15 && isfinite(trial.value) &&
                (noise = max(noise, current.value - trial.value))
            scale /= 2
        end
        accepted && (stepped_exact = used_exact)
        if accepted && sr1
            # `u` is the accepted point and `utry` the one it left; `gcur` and
            # `gtry` their gradients.
            _laplace_sr1_update!(B, sstep, rvec, u, utry, gcur, gtry)
            exact = scale < 1 ||
                maximum(abs, gcur) > maximum(abs, gtry) / 2
        end
        if accepted && psr1
            # `pcur` the accepted point's members' gradients, `ptry` the ones
            # it left, as `gcur` and `gtry`.
            _laplace_psr1_update!(P, u, utry, pcur, ptry)
            exact = scale < 1 ||
                maximum(abs, gcur) > maximum(abs, gtry) / 2
        end
        if !accepted && !exact
            # An updated curvature's step found nothing: form it exactly and
            # try again before any verdict.
            exact = true
            continue
        end
        if !accepted
            # Aim for the tolerance; do not fail for missing it when the
            # arithmetic is what stopped you.
            #
            # The curvature here is repaired to negative definite before the
            # solve, so the Newton direction is an ascent direction. If no
            # scale of it -- down to 2^-20 -- produces a value that is even
            # equal, then the improvement still available has fallen below the
            # objective's own roundoff, and that is what being at a mode looks
            # like in floating point. Measured on a count model: |g| 2.43e-4
            # against a curvature of 7158, so `g^2/2M` = 4.1e-12 of value left
            # to gain, while the first trial came back 4.1e-11 lower -- noise,
            # on a value of size 242.
            #
            # Reporting that as a failure is what killed the fit rather than
            # the unit: one unit of forty invalidates the whole trial point, so
            # the outer optimiser was offered nothing usable and stopped at its
            # starting values, six times in twenty random starts.
            #
            # What separates the two is not whether a trial could be
            # evaluated -- it is how much objective the step that failed was
            # predicted to gain. `step` is `M^-1 g`, so `g'step/2` is exactly
            # that, for a dot product, and it is in the units the value is in.
            # Below the objective's own tolerance the line search is measuring
            # roundoff, which is the case above; at `g'step/2` of 1e4 it is not,
            # and calling that a mode hands the outer optimiser a Laplace term
            # evaluated away from one. That is not a function of theta: the same
            # parameter vector then evaluates differently depending on which
            # trial points preceded it, the line search follows a surface that
            # is not the objective, and the fit walks somewhere worse than it
            # started. Measured on a 50-subject nonlinear-drift model: units
            # flagged converged at `|dg/du|` of 4e7, an outer fit that ran from
            # -4282 to -14192, and three correction restarts that could not
            # recover it.
            #
            # `inner_gradient` keeps what was actually reached, so a unit that
            # stopped four orders above the tolerance is visible in the
            # diagnostics rather than silently equated with one that did not.
            #
            # On an exact, unrepaired curvature a step this small was ranked by
            # its gradient before the search (`_laplace_floor_step`); what
            # reaches here is a repaired curvature, a step the model had no
            # value for at its full length, or a value noisier than the
            # tolerance supposes.
            #
            # That tolerance reads the value's roundoff off its size, and a
            # unit's value can be a small difference of large terms: a person
            # whose answers barely move, beside a measurement error near zero,
            # sums log densities of about 1e9 to a value of -1.5, which then
            # moves by 7e-7 between points two ulps apart. A Newton step there
            # predicting 2e-9 is ranked by no trial, and the unit, at its mode
            # to the arithmetic, was reported short and its point rejected: on
            # a simulated analogue of the SWB timescales random-diffusion fits
            # (600 persons, six integer items, measurement error near zero)
            # every one of a stage's 124 evaluations, and 59-83 units at each
            # of the Hessian's points; the GESIS fit (3,461 persons) lost 1,664
            # of its 2,700 evaluations in the same way. More iterations and
            # anchored starts changed nothing. So on an exact, unrepaired
            # curvature, along which the step is an ascent direction, the
            # shortest trials measure the value's noise (`noise` above), and a
            # step predicting no more than that is at the floor
            # (`inner_noise` in `ctsem_opcounts()`). A step predicting more is
            # not, wherever the gradient is the value's: over trials that short
            # a correct gradient moves the value by 2^-14 of the gain, so a
            # loss there as large as the gain is the value's noise, not the
            # step's.
            floored = _laplace_floor_step(laplace, current.gradient, step,
                current.value)
            noisy = !floored && used_exact && !fac.repaired &&
                _laplace_stationary_gain(current.gradient, step) <= noise
            noisy && evaluable && (_CTSEM_OPCOUNT.inner_noise[] += 1)
            stationary = evaluable && (floored || noisy)
            converged = stationary
            stationary && exact && !fac.repaired &&
                (final = _laplace_copy_blockmatrix(M))
            break
        end
    end
    # A solve that ran out of iterations has not measured its distance to the
    # mode, whatever its gradient: the bound is not the stopping rule above, so
    # counting it here let a starved budget stop short and still call the mode
    # found. The Hessian's escalation, which raises the budget only for a unit
    # that did not converge, then never ran, and its columns differed from the
    # full budget's by 3e-8 relative (test-julia-laplace.R, 2026-10-18).
    d == 0 && (converged = true)
    _CTSEM_OPCOUNT.inner_solves[] += 1
    _CTSEM_OPCOUNT.inner_iterations[] += iterations
    # The gradient's largest entry, the one thing its readers ask of it: the
    # vector is the slot's, and the next solve on this slot overwrites it.
    return (u=copy(u), value=current.value,
        gradmax=d == 0 ? 0.0 : maximum(abs, current.gradient),
        converged=converged, iterations=iterations, repaired=repaired,
        curvature=curvature, final=final)
end

"""
    _laplace_probe_modes(laplace, U, values, Ls, aws, found)

The unit's mode with the largest Laplace term among `found`, the one Newton
reached from the origin, and those Newton reaches from `_LAPLACE_PROBE_REACH`
posterior sds either way (at most three prior sds) along each of `found`'s soft
directions -- precision below `_LAPLACE_PROBE_SOFT`, a negative one included --
and from `-found.u`, its reflection through the origin. Only within the span
where the unit can have a second maximum (`_laplace_probe_span`), whose soft
directions are those of its marginal precision.

Why. Where `g_U` has two maxima, Newton from the origin reaches whichever one
the origin's basin holds, and as the parameters move the basin's edge crosses
the origin: the unit's term jumps to the other mode's, and the objective with
it. On the affect pilot's person-persistence fit the optimiser climbed into
exactly such an edge and stalled there: one person with modes 5 log units apart
in `g_U`, a valley 0.15 below the lower, the term 7.7 lower on the far side of
the edge and central differences of the objective growing as one over the
step. The lower mode carried `exp(-7.7)` of the higher's mass, so the higher
mode's term was the Laplace approximation, and the jump only which basin the
origin fell in. A lower mode is often shallow along the way to a higher one, so
its soft directions are where to look.

Not always, and the reflection is for when not. On the pilot's
person-persistence fit (rank-3 loadings, three effects a person) three
people's better modes lay 4 to 6 posterior sds from the found ones, past a
valley, with the found mode pinned
in every direction in two of them (least precision 3.7 and 4.3): a person's
data explained on one loading dimension or on another, at -3.2 on the first or
+3.0 on the second. No soft-direction probe ran or reached them, and the
objective was 12.9 short there. Newton from `-found.u` found all three; probes
at 6 posterior sds along every direction found two, at ten times the cost; at
the reflection the found mode's quadratic is wrong by construction, so the
screen passes it, and near the origin, where the reflection is the found mode,
the screen stops it.

A probe is screened before Newton runs from it, at the cost of one value and,
where that is not the found mode's quadratic to `_LAPLACE_PROBE_VALUE_TOL`,
one gradient: where `g_U` is the quadratic the found mode's curvature `M`
describes, the gradient at `p` is `-M (p - u)` and a Newton step from `p` lands
on `u`. Newton runs only where the actual gradient `a` would land it more than
one posterior sd away, `(a + M (p - u))' M^-1 (a + M (p - u)) > 1`, or where `M`
does not factor. Most probes return to the mode they started from, and this
is what they cost then.

Between two maxima the term (`_laplace_unit_primal`), not `g_U`, decides:
where their terms cross, the larger is the better single-mode approximation of
the integral and the objective stays continuous there, which choosing by height
does not. But only between maxima (`_laplace_modes_separated`): where `g_U`
climbs from one point to the other without a dip, the lower is a point on the
higher's slope, where Newton stopped on a nearly flat stretch, and the higher is
the mode. Comparing terms there kept the stopping point whenever its curvature
was soft enough for the soft-direction quadrature to score it above plain Laplace at the mode
-- on the pilot, a person 0.18 below their mode in `g_U` and 0.51 above it in
term -- so the unit's term depended on where Newton stopped.

It is still a search: a better mode no probe reaches is not found, and where a
probe starts to reach one the objective changes by that mode's gain. A unit
with two modes of comparable mass is one no single-mode term approximates, and
integrating it by quadrature is the remedy there (`laplace_placed.jl`).

A unit of nested blocks whose curvature factors at the mode is searched a
block at a time instead (`_laplace_probe_nested`).
"""
function _laplace_probe_modes(laplace::CTSEMLaplaceObjective, U::Integer,
    values::AbstractVector{Float64}, Ls::Vector{Matrix{Float64}}, aws, found;
    set=nothing, blockset=nothing)
    d = length(found.u)
    blocks = laplace.units.blocks[U]
    # A copy, in the unit's own block storage: `found.curvature` is the slot's
    # scratch, and the probes' own solves overwrite it. Never dense: for a
    # nested unit of thousands of members, its width squared in memory and
    # cubed in time (`_laplace_block_lowest`). Its diagonal blocks are
    # symmetrised, as the factorization symmetrises its own copies.
    M = _laplace_copy_blockmatrix!(
        _laplace_scratch_blockmatrix!(laplace, Float64, U, blocks, :probe_M),
        found.curvature === nothing ?
            _laplace_unit_curvature(laplace, U, values, Ls, copy(found.u)) :
            found.curvature)
    for D in M.diag
        _laplace_symmetrise!(D)
    end
    F = _soft_shifted_factor(M, blocks, 0.0)
    screened = F !== nothing
    # A unit of nested blocks is searched a block at a time, each block's
    # starts evaluating only the members under it (`_laplace_probe_nested`).
    (screened && length(blocks) > 1) && return _laplace_probe_nested(laplace, U,
        values, Ls, aws, found, M, F, blocks; set=set, blockset=blockset)
    # The soft directions, each a column of `D` already scaled to its reach,
    # softest first. Over the span a second mode can
    # lie in (`_laplace_probe_span`): there a direction's precision is its
    # marginal one, the Schur complement, and its line moves the coordinates
    # outside the span to their conditional mean given it, `M^-1 Q (Q' M^-1
    # Q)^-1` of the step in the span. With the span every coordinate those are
    # the eigenvectors of `M`, as here when it is not known or `M` does not
    # factor.
    span = screened ? _laplace_probe_span(laplace, U, Ls, d) : nothing
    if span === nothing
        # The values ascend, so the soft directions are the first `nsoft`.
        low = _laplace_block_lowest(M, blocks, _LAPLACE_PROBE_SOFT)
        if low === nothing
            E = _ctsem_symeig(_laplace_block_dense(M, blocks, d))
            all(isfinite, E.values) || return found
            n = count(<(_LAPLACE_PROBE_SOFT), E.values)
            low = (values=E.values[1:n], vectors=E.vectors[:, 1:n])
        end
        nsoft = length(low.values)
        D = _laplace_scratch_matrix!(laplace, Float64, d, nsoft, :probe_dirs)
        @inbounds for j in 1:nsoft
            reach = min(_LAPLACE_PROBE_REACH / sqrt(max(low.values[j], 1e-8)), 3.0)
            for i in 1:d
                D[i, j] = reach * low.vectors[i, j]
            end
        end
        reflected = any(!iszero, found.u)
    else
        n = size(span, 2)
        # No span: the unit is concave, or the prior's quadratic, everywhere.
        n == 0 && return found
        X = _laplace_scratch_matrix!(laplace, Float64, d, n, :probe_X)
        for t in 1:n
            copyto!(view(X, :, t), _soft_solve(F, blocks, view(span, :, t)))
        end
        C = _laplace_scratch_matrix!(laplace, Float64, n, n, :probe_C)
        @inbounds for b in 1:n, a in 1:n
            acc = 0.0
            for i in 1:d
                acc += span[i, a] * X[i, b]
            end
            C[a, b] = acc
        end
        E = _ctsem_symeig!(_laplace_scratch_symeig!(laplace, n), C)
        all(isfinite, E.values) || return found
        # Variances ascend, so the soft directions, precision `1 / c` under
        # the threshold, are the last; softest first.
        nsoft = 0
        while nsoft < n && E.values[n - nsoft] > 1 / _LAPLACE_PROBE_SOFT
            nsoft += 1
        end
        D = _laplace_scratch_matrix!(laplace, Float64, d, nsoft, :probe_dirs)
        @inbounds for j in 1:nsoft
            c = E.values[n + 1 - j]
            # Reach `r` marginal sds along the direction is `r sqrt(c)` there,
            # and `M^-1 Q C^-1` maps it into `u`: `X w r sqrt(c) / c`.
            scale = min(_LAPLACE_PROBE_REACH * sqrt(c), 3.0) / c
            for i in 1:d
                acc = 0.0
                for t in 1:n
                    acc += X[i, t] * E.vectors[t, n + 1 - j]
                end
                D[i, j] = scale * acc
            end
        end
        # The reflection only where the found mode is off the origin within
        # the span: outside it the unit is concave, and from `-found.u` Newton
        # returns to the found mode.
        inside = 0.0
        @inbounds for t in 1:n
            acc = 0.0
            for i in 1:d
                acc += span[i, t] * found.u[i]
            end
            inside += acc^2
        end
        reflected = inside > 1e-16 * max(1.0, sum(abs2, found.u))
    end
    (nsoft > 0 || reflected) || return found
    _CTSEM_OPCOUNT.probe_units[] += 1
    best = found
    bestterm = NaN
    seen = [found.u]
    # The screen's working vectors, the slot's: none outlives one probe.
    atgrad = _laplace_scratch_vector!(laplace, Float64, d, :probe_grad)
    miss = _laplace_scratch_vector!(laplace, Float64, d, :probe_miss)
    solved = _laplace_scratch_vector!(laplace, Float64, d, :probe_solve)
    delta = _laplace_scratch_vector!(laplace, Float64, d, :probe_delta)
    moved = _laplace_scratch_vector!(laplace, Float64, d, :probe_moved)
    # Each soft direction either way, then the reflection.
    for probe in 1:(2 * nsoft + (reflected ? 1 : 0))
        # The slot's: Newton reads its start and does not keep it.
        start = _laplace_scratch_vector!(laplace, Float64, d, :probe_start)
        _CTSEM_OPCOUNT.probe_starts[] += 1
        if probe <= 2 * nsoft
            j = (probe + 1) >> 1
            sign = isodd(probe) ? -1.0 : 1.0
            start .= found.u .+ sign .* view(D, :, j)
        else
            start .= .-found.u
        end
        if screened
            # The value first, a forward pass: where it is the found mode's
            # quadratic to `_LAPLACE_PROBE_VALUE_TOL`, the line is Gaussian as
            # far as the screen below could tell, without its gradient. On the
            # nonlinear nl10 benchmark the screening gradients were 30% of a
            # gradient (review/BENCH-nl10-laplace-cost-2026-10-26.md). A value
            # that disagrees for another reason only sends the start on to them.
            # The reflection at `_LAPLACE_PROBE_REFLECT_TOL`: it lies far from
            # the found mode, where the unit can cross the mode's quadratic.
            v = _laplace_unit_loglik_value(laplace, U, values, Ls, start, aws,
                atgrad).value
            _CTSEM_OPCOUNT.probe_values[] += 1
            tol = probe <= 2 * nsoft ? _LAPLACE_PROBE_VALUE_TOL :
                _LAPLACE_PROBE_REFLECT_TOL
            # `moved` = M (p - u), by the curvature's blocks.
            delta .= start .- found.u
            _soft_block_mulvec!(moved, M, blocks, delta)
            if isfinite(v)
                drop = dot(delta, moved)
                abs(v - dot(start, start) / 2 - (found.value - drop / 2)) < tol &&
                    continue
            end
            at = _laplace_unit_objective_gradient(laplace, U, values, Ls, start,
                aws, atgrad)
            _CTSEM_OPCOUNT.probe_gradients[] += 1
            isfinite(at.value) || continue
            # miss = a + M (p - u)
            miss .= at.gradient .+ moved
            dot(miss, _laplace_block_solve!(solved, F.factors, F.coupling, blocks,
                miss)) > 1 || continue
            _CTSEM_OPCOUNT.probe_nongaussian[] += 1
            # And only where a second maximum can lie on the line: past the
            # found one the line falls, and a maximum beyond a valley makes it
            # rise again, so the slope along it turns outward somewhere. The
            # screen above passes wherever the unit is not Gaussian along the
            # line, a maximum or not, and a Newton solve from every such start
            # made probing units of 15 effects cost four times their solve and
            # find nothing (dev1). The slope at the start, then at three
            # quarters, a half and a quarter of the way; Newton starts at the
            # first point that rises outward, which lies in the other basin.
            # A maximum narrower than a quarter of the line is missed.
            outward = dot(at.gradient, start) - dot(at.gradient, found.u) > 0
            if !outward
                ray = _laplace_scratch_vector!(laplace, Float64, d, :probe_ray)
                raygrad = _laplace_scratch_vector!(laplace, Float64, d,
                    :probe_raygrad)
                for t in (0.75, 0.5, 0.25)
                    @inbounds for i in 1:d
                        ray[i] = found.u[i] + t * (start[i] - found.u[i])
                    end
                    rg = _laplace_unit_objective_gradient(laplace, U, values, Ls,
                        ray, aws, raygrad)
                    _CTSEM_OPCOUNT.probe_gradients[] += 1
                    isfinite(rg.value) || continue
                    if dot(rg.gradient, start) - dot(rg.gradient, found.u) > 0
                        copyto!(start, ray)
                        outward = true
                        break
                    end
                end
            end
            outward || continue
        end
        r = _laplace_newton_unit_mode(laplace, U, values, Ls, aws, start)
        _CTSEM_OPCOUNT.probe_newtons[] += 1
        (r.converged && isfinite(r.value)) || continue
        any(m -> _laplace_maxabsdiff(m, r.u) < 1e-4, seen) && continue
        push!(seen, r.u)
        set === nothing || _laplace_mode_join!(set, laplace, U, values, Ls, aws, r)
        best, bestterm, better = _laplace_prefer_mode(laplace, U, values, Ls, aws,
            best, bestterm, r, found)
        better && (_CTSEM_OPCOUNT.probe_better[] += 1)
    end
    return best
end

"""
    _laplace_probe_nested(laplace, U, values, Ls, aws, found, M, F, blocks; set,
        blockset)

`_laplace_probe_modes` for a unit of nested blocks -- persons in a study --
whose curvature `M` factors at `found` (`F`): the same starts and screen, taken
a block at a time. For each block `b`, the soft directions of its span
(`_laplace_probe_span_blocks`) given every coordinate outside `b`'s subtree (`b`
and the blocks beneath it) at the base: their precision is `b`'s within the
subtree, the Schur complement of the subtree's own curvature, and the blocks
beneath `b` move to their conditional mean along each. Then the subtree's
reflection, `-u` within it, where the base has a part along the span there.

A start moves only the subtree's coordinates, so its value differs from the
base's only by the terms of the members under `b` (`blocks[b].members`), and
the screen evaluates those alone; its gradient in the subtree's coordinates is
theirs too, and its test of where Newton would land reads the subtree's
curvature. Below the top, Newton runs on the subtree alone, the rest of the
unit held (`_laplace_block_newton`): a maximum it reaches that a valley parts
from the block's other configurations is the block's (`blockset[b]`, which
`_laplace_block_sum` combines), and where its conditional term is the better
the block takes it, its old configuration kept beside it, for the later
blocks' starts to leave from. So a person's search costs a person's passes,
and what one person's search found and another's compose: from `found` alone,
of two persons with better maxima on a fixture of sign-ambiguous loadings the
study kept one. The top block, the study's, moves every person: its starts
leave from the whole unit's maximum with the persons' choices composed
(Newton on the whole unit from the base), Newton from them runs on the whole
unit, and a maximum it reaches is the whole unit's (`set`), chosen between as
before (`_laplace_prefer_mode`).

Searched as one unit, every start evaluated every member, and the span's
directions were mixed through `M^-1` over the whole unit: on the affect
pilot's persons in studies about 19 starts a person, each a pass over the
whole study, and a first evaluation at 40 persons a study that had not
finished in 28 minutes. With Newton on the whole unit from a person's start, a
study of 200 persons with two maxima each kept 190 maxima of the whole study,
each a pass over all of it at every evaluation.
"""
function _laplace_probe_nested(laplace::CTSEMLaplaceObjective, U::Integer,
    values::AbstractVector{Float64}, Ls::Vector{Matrix{Float64}}, aws, found,
    M::CTSEMBlockMatrix{Float64}, F, blocks::Vector{CTSEMLaplaceBlock}; set=nothing,
    blockset=nothing)
    d = length(found.u)
    nb = length(blocks)
    nmem = length(laplace.units.members[U])
    cols = _laplace_probe_span_blocks(laplace, U, Ls)
    # Each member's log likelihood at the found mode, by the screen's own
    # value function, so a start's value is the found one's with the moved
    # members' terms replaced.
    each = zeros(Float64, nmem)
    total = _laplace_unit_loglik_value(laplace, U, values, Ls, found.u, aws,
        Float64[]; each=each).value
    isfinite(total) || return found
    # The point the starts leave from: `found`, then with each block's better
    # configuration, and the best mode so far (below).
    baseu = found.u
    basevalue = found.value
    usq = dot(baseu, baseu)
    work = copy(baseu)
    grad = zeros(Float64, d)
    best = found
    bestterm = NaN
    improved = false
    # The blocks that took another configuration since `M` was the base's.
    shifted = falses(nb)
    seen = [found.u]
    counted = false
    for b in 1:nb
        kb = blocks[b].size
        kb == 0 && continue
        st = _laplace_subtree(blocks, b)
        S, idx, sub = st.S, st.idx, st.sub
        top = length(S) == nb
        # Below the top, the block's own search (`blockset`); without one -- the
        # sum over maxima off, its oracle -- the whole unit's, as before.
        blocklocal = !top && blockset !== nothing
        # A block above one that took another configuration starts from the
        # base as it now is: at the top, the whole unit's maximum again.
        if any(t -> shifted[t], S)
            if top
                rn = _laplace_whole_mode_record(laplace, U, values, Ls, aws, baseu, found)
                if rn !== nothing
                    best, bestterm, baseu = rn, NaN, rn.u
                end
            end
            Mb = _laplace_copy_blockmatrix(top && best.final !== nothing ? best.final :
                _laplace_unit_curvature(laplace, U, values, Ls, copy(baseu)))
            for Dg in Mb.diag
                _laplace_symmetrise!(Dg)
            end
            Fb = _soft_shifted_factor(Mb, blocks, 0.0)
            Fb === nothing && return best
            tb = _laplace_unit_loglik_value(laplace, U, values, Ls, baseu, aws,
                Float64[]; each=each).value
            isfinite(tb) || return best
            M, F, total = Mb, Fb, tb
            usq = dot(baseu, baseu)
            basevalue = tb - usq / 2
            copyto!(work, baseu)
            fill!(shifted, false)
        end
        Qb = cols === nothing ? Matrix{Float64}(I, kb, kb) : cols[b]
        nq = size(Qb, 2)
        dS = length(idx)
        uS = baseu[idx]
        # The reflection where the base has a part along the span within the
        # subtree: elsewhere the unit is concave given the rest (see
        # `_laplace_probe_modes`).
        inside = 0.0
        for t in S
            o = blocks[t].offset
            if cols === nothing
                for i in 1:blocks[t].size
                    inside += baseu[o + i]^2
                end
            else
                Qt = cols[t]
                for c in axes(Qt, 2)
                    acc = 0.0
                    for i in axes(Qt, 1)
                        acc += Qt[i, c] * baseu[o + i]
                    end
                    inside += acc^2
                end
            end
        end
        reflected = inside > 1e-16 * max(1.0, sum(abs2, uS))
        (nq > 0 || reflected) || continue
        # The subtree's own curvature and its factor: the whole unit's at the
        # top block.
        if top
            Ms = M
            Fs = F
        else
            Ms = _laplace_subtree_matrix(M, blocks, st)
            Fs = _soft_shifted_factor(Ms, sub, 0.0)
            Fs === nothing && continue
        end
        ob = sub[st.pos[b]].offset
        # The soft directions over the block's span, as `_laplace_probe_modes`
        # takes them over the unit's: `X = M_S^-1 Q`, the span's precision in
        # the subtree `C^-1 = (Q' X)^-1`, and a direction's reach mapped into
        # the subtree by `X`.
        nsoft = 0
        D = zeros(Float64, dS, 0)
        if nq > 0
            X = zeros(Float64, dS, nq)
            rhs = zeros(Float64, dS)
            for c in 1:nq
                fill!(rhs, 0.0)
                for i in 1:kb
                    rhs[ob + i] = Qb[i, c]
                end
                copyto!(view(X, :, c), _soft_solve(Fs, sub, rhs))
            end
            C = zeros(Float64, nq, nq)
            @inbounds for c2 in 1:nq, c1 in 1:nq
                acc = 0.0
                for i in 1:kb
                    acc += Qb[i, c1] * X[ob + i, c2]
                end
                C[c1, c2] = acc
            end
            _laplace_symmetrise!(C)
            E = _ctsem_symeig(C)
            if all(isfinite, E.values)
                while nsoft < nq && E.values[nq - nsoft] > 1 / _LAPLACE_PROBE_SOFT
                    nsoft += 1
                end
                D = zeros(Float64, dS, nsoft)
                @inbounds for j in 1:nsoft
                    c = E.values[nq + 1 - j]
                    scale = min(_LAPLACE_PROBE_REACH * sqrt(c), 3.0) / c
                    for i in 1:dS
                        acc = 0.0
                        for t in 1:nq
                            acc += X[i, t] * E.vectors[t, nq + 1 - j]
                        end
                        D[i, j] = scale * acc
                    end
                end
            elseif !reflected
                continue
            end
        end
        nprobe = 2 * nsoft + (reflected ? 1 : 0)
        nprobe == 0 && continue
        counted || (_CTSEM_OPCOUNT.probe_units[] += 1; counted = true)
        group = blocks[b].members
        base = 0.0
        for m in group
            base += each[m]
        end
        # Below the top, the block's configurations as `_laplace_block_sum`
        # scores them, its own first, and the best other one by conditional
        # term so far.
        hown = base - sum(abs2, uS) / 2
        configs = blocklocal ? Any[(y=uS, h=hown, M=Ms, F=Fs)] : Any[]
        tauown = blocklocal ? hown - Fs.logdet / 2 : NaN
        better = nothing
        delta = zeros(Float64, dS)
        moved = zeros(Float64, dS)
        miss = zeros(Float64, dS)
        for probe in 1:nprobe
            _CTSEM_OPCOUNT.probe_starts[] += 1
            if probe <= 2 * nsoft
                j = (probe + 1) >> 1
                sgn = isodd(probe) ? -1.0 : 1.0
                @inbounds for i in 1:dS
                    delta[i] = sgn * D[i, j]
                end
            else
                @inbounds for i in 1:dS
                    delta[i] = -2 * uS[i]
                end
            end
            wsq = usq
            @inbounds for i in 1:dS
                w = uS[i] + delta[i]
                work[idx[i]] = w
                wsq += w * w - uS[i] * uS[i]
            end
            # The value first, of the members under the block alone.
            vg = _laplace_unit_loglik_value(laplace, U, values, Ls, work, aws,
                Float64[]; positions=group).value
            _CTSEM_OPCOUNT.probe_values[] += 1
            tol = probe <= 2 * nsoft ? _LAPLACE_PROBE_VALUE_TOL :
                _LAPLACE_PROBE_REFLECT_TOL
            _soft_block_mulvec!(moved, Ms, sub, delta)
            gaussian = false
            if isfinite(vg)
                drop = dot(delta, moved)
                gaussian = abs(total - base + vg - wsq / 2 - (basevalue - drop / 2)) < tol
            end
            outward = false
            if !gaussian
                at = _laplace_unit_loglik_gradient(laplace, U, values, Ls, work, aws,
                    group, grad)
                _CTSEM_OPCOUNT.probe_gradients[] += 1
                if isfinite(at.value)
                    # miss = a + M_S (p - u) in the subtree, `a` its gradient
                    # there, the prior's included.
                    slope = 0.0
                    @inbounds for i in 1:dS
                        a = at.gradient[idx[i]] - work[idx[i]]
                        miss[i] = a + moved[i]
                        slope += a * delta[i]
                    end
                    if dot(miss, _soft_solve(Fs, sub, miss)) > 1
                        _CTSEM_OPCOUNT.probe_nongaussian[] += 1
                        outward = slope > 0
                        # The slope at three quarters, a half and a quarter of
                        # the way, as in `_laplace_probe_modes`.
                        if !outward
                            for t in (0.75, 0.5, 0.25)
                                @inbounds for i in 1:dS
                                    work[idx[i]] = uS[i] + t * delta[i]
                                end
                                rg = _laplace_unit_loglik_gradient(laplace, U, values,
                                    Ls, work, aws, group, grad)
                                _CTSEM_OPCOUNT.probe_gradients[] += 1
                                isfinite(rg.value) || continue
                                slope = 0.0
                                @inbounds for i in 1:dS
                                    slope += (rg.gradient[idx[i]] - work[idx[i]]) * delta[i]
                                end
                                if slope > 0
                                    outward = true
                                    break
                                end
                            end
                        end
                    end
                end
            end
            if !outward
                @inbounds for i in 1:dS
                    work[idx[i]] = uS[i]
                end
                continue
            end
            _CTSEM_OPCOUNT.probe_newtons[] += 1
            if blocklocal
                rb = _laplace_block_newton(laplace, U, values, Ls, aws, baseu, st,
                    uS .+ delta)
                @inbounds for i in 1:dS
                    work[idx[i]] = uS[i]
                end
                (rb.converged && isfinite(rb.value) && rb.F !== nothing) || continue
                _laplace_block_join!(configs, laplace, U, values, Ls, aws, baseu, st,
                    rb) || continue
                tau = rb.value - rb.F.logdet / 2
                tau > tauown && (better === nothing || tau > better.tau) &&
                    (better = (y=rb.y, tau=tau))
                continue
            end
            r = _laplace_newton_unit_mode(laplace, U, values, Ls, aws, work)
            @inbounds for i in 1:dS
                work[idx[i]] = uS[i]
            end
            (r.converged && isfinite(r.value)) || continue
            any(m -> _laplace_maxabsdiff(m, r.u) < 1e-4, seen) && continue
            push!(seen, r.u)
            set === nothing || _laplace_mode_join!(set, laplace, U, values, Ls, aws, r)
            best, bestterm, b2 = _laplace_prefer_mode(laplace, U, values, Ls, aws,
                best, bestterm, r, found)
            b2 && (_CTSEM_OPCOUNT.probe_better[] += 1; improved = true)
        end
        if blocklocal
            # The block's other maxima for the sum over them, and where one's
            # conditional term is the better, the block takes it, its own kept
            # beside it.
            if blockset !== nothing
                for c in 2:length(configs)
                    better !== nothing && _laplace_maxabsdiff(configs[c].y, better.y) < 1e-12 &&
                        continue
                    push!(blockset[b], copy(configs[c].y))
                end
                better === nothing || push!(blockset[b], copy(uS))
            end
            if better !== nothing
                _CTSEM_OPCOUNT.probe_better[] += 1
                baseu = copy(baseu)
                baseu[idx] .= better.y
                tb = _laplace_unit_loglik_value(laplace, U, values, Ls, baseu, aws,
                    Float64[]; positions=group, each=each).value
                isfinite(tb) || return best
                total = sum(each)
                usq = dot(baseu, baseu)
                basevalue = total - usq / 2
                copyto!(work, baseu)
                shifted[b] = true
            end
            continue
        end
        # A better mode of the whole unit becomes the base the later blocks'
        # starts leave from, its curvature and members' values with it. A
        # rebase costs a pass over the members and a factorization, beside the
        # whole-unit Newton that found the mode.
        if improved
            improved = false
            Mb = _laplace_copy_blockmatrix(best.final === nothing ?
                _laplace_unit_curvature(laplace, U, values, Ls, copy(best.u)) :
                best.final)
            for Dg in Mb.diag
                _laplace_symmetrise!(Dg)
            end
            Fb = _soft_shifted_factor(Mb, blocks, 0.0)
            Fb === nothing && return best
            tb = _laplace_unit_loglik_value(laplace, U, values, Ls, best.u, aws,
                Float64[]; each=each).value
            isfinite(tb) || return best
            M = Mb
            F = Fb
            total = tb
            baseu = best.u
            basevalue = best.value
            usq = dot(baseu, baseu)
            copyto!(work, baseu)
        end
    end
    # Blocks that took another configuration where no block above searched
    # after them: the base made the whole unit's maximum.
    if any(shifted)
        rn = _laplace_whole_mode_record(laplace, U, values, Ls, aws, baseu, found)
        rn === nothing || (best = rn)
    end
    return best
end

"""Newton on the whole unit from `start`, as the record the search keeps for a
mode (`_laplace_prefer_mode`'s), adding to `found`'s iterations and repairs;
`nothing` where it does not converge."""
function _laplace_whole_mode_record(laplace::CTSEMLaplaceObjective, U::Integer,
    values::AbstractVector{Float64}, Ls::Vector{Matrix{Float64}}, aws,
    start::Vector{Float64}, found)
    rn = _laplace_newton_unit_mode(laplace, U, values, Ls, aws, start)
    (rn.converged && isfinite(rn.value)) || return nothing
    return (u=rn.u, value=rn.value, gradmax=rn.gradmax, converged=true,
        iterations=found.iterations + rn.iterations,
        repaired=found.repaired || rn.repaired, curvature=nothing, final=rn.final)
end

"""
    _laplace_prefer_mode(laplace, U, values, Ls, aws, best, bestterm, r, found)

Whether Newton's end point `r` replaces `best` as unit `U`'s mode, by the rule
`_laplace_probe_modes` describes: between separate maxima the larger Laplace
term (`_laplace_unit_primal`), otherwise the higher `g_U`. `bestterm` is
`best`'s term where it has been computed, `NaN` until then; `found` is the
solve the search started from, whose iterations and repairs the new mode's
record adds to. Returns `(best, bestterm, better)`.
"""
function _laplace_prefer_mode(laplace::CTSEMLaplaceObjective, U::Integer,
    values::AbstractVector{Float64}, Ls::Vector{Matrix{Float64}}, aws, best,
    bestterm::Float64, r, found)
    if _laplace_modes_separated(laplace, U, values, Ls, aws, best, r)
        isnan(bestterm) && (bestterm = _laplace_unit_primal(laplace, U,
            values, Ls, copy(best.u), aws).term)
        term = _laplace_unit_primal(laplace, U, values, Ls, copy(r.u), aws).term
        (isfinite(term) && (!isfinite(bestterm) || term > bestterm)) ||
            return (best, bestterm, false)
    else
        r.value > best.value || return (best, bestterm, false)
        term = NaN
    end
    return ((u=r.u, value=r.value, gradmax=r.gradmax, converged=true,
        iterations=found.iterations + r.iterations,
        repaired=found.repaired || r.repaired, curvature=nothing,
        final=r.final), term, true)
end

"""
    _laplace_known_modes(laplace, U, values, Ls, aws, found)

Unit `U`'s mode once Newton has also run from each of its known modes (the
field `known`), chosen as the probes choose (`_laplace_prefer_mode`). `starts`
are other points to run it from in their place, as a run's search does from
random ones where it stops (`_laplace_random_starts`).

Why. Where a probe's Newton reaches a unit's better mode only at isolated
points, each such point sits above its neighbourhood by that mode's gain and
an optimiser creeps on it (CLAUDE.md, "A unit's term has one definition, and
its mode is chosen"). On the affect pilot (v3_sub40ns, step 11 of its finish,
dev4) unit 694 lost 3.85 nats at every step from 1e-6 to 1e-4 along the
gradient, and units 764 and 546 1.3 and 0.35 at other lengths; solved also
from the modes at that point, the objective moved as its gradient said, 2e-4
nats at 1e-6 and 0.17 at 1e-3, and 694 kept its better mode to a step of 0.1
(`CT-SEM/scripts/pilot-curvature-2026-10/known_modes.R`). The search from the
origin runs first and still decides wherever a known start lands worse: from
the modes alone the solve missed what the probes found, by up to 3.2 nats at
a step of 0.3.
"""
function _laplace_known_modes(laplace::CTSEMLaplaceObjective, U::Integer,
    values::AbstractVector{Float64}, Ls::Vector{Matrix{Float64}}, aws, found;
    set=nothing, blockset=nothing,
    starts::Vector{Vector{Float64}}=laplace.known[U])
    best = found
    bestterm = NaN
    d = length(found.u)
    # Where the search's mode and each start taken, and where it ended, stand:
    # a start near one returns what that did. A run's known modes pile up --
    # a jump's from either side, each stage's -- and on the affect pilot's
    # study units a search took most of them back to the same maximum, a
    # Newton on the whole unit each (24 s for one start of unit 16).
    seen = Vector{Float64}[collect(Float64, found.u)]
    for start in starts
        length(start) == d || continue
        (_laplace_maxabsdiff(start, best.u) < _LAPLACE_KNOWN_NEAR ||
            any(v -> _laplace_maxabsdiff(start, v) < _LAPLACE_KNOWN_NEAR, seen)) && continue
        push!(seen, collect(Float64, start))
        r = _laplace_newton_unit_mode(laplace, U, values, Ls, aws, start)
        (r.converged && isfinite(r.value)) || continue
        push!(seen, collect(Float64, r.u))
        # A nested unit's blocks take what differs from the mode as their own
        # (`_laplace_block_project!`); what they do not take is the whole
        # unit's, kept beside its mode as the probes' are (`_laplace_mode_join!`).
        projected = blockset !== nothing && _laplace_block_project!(blockset, laplace,
            U, values, Ls, aws, collect(Float64, best.u), r.u)
        (!projected && set !== nothing) &&
            _laplace_mode_join!(set, laplace, U, values, Ls, aws, r)
        _laplace_maxabsdiff(r.u, best.u) < 1e-4 && continue
        best, bestterm, _ = _laplace_prefer_mode(laplace, U, values, Ls, aws,
            best, bestterm, r, found)
    end
    return best
end

"""
How near, in prior units at every coordinate, a known start may lie to the
search's mode, or to a start already taken or where it ended, to be passed
over as returning the same maximum (`_laplace_known_modes`).
"""
const _LAPLACE_KNOWN_NEAR = 0.05

"""
Whether an optimisation anchors each unit's solve at its mode at the last
accepted point (`_ctsem_anchor_start!`). On by default;
`ctsem_set_mode_anchors!(false)` searches at every evaluation, the oracle.
"""
const _LAPLACE_ANCHORS = Ref(true)

"""
    ctsem_set_mode_anchors!(on)

Turn the anchoring `_ctsem_anchor_start!` describes on or off. Returns the
previous setting.
"""
function ctsem_set_mode_anchors!(on::Bool)
    previous = _LAPLACE_ANCHORS[]
    _LAPLACE_ANCHORS[] = on
    return previous
end

"""
Whether a unit with more than one maximum is scored by the combination of
their terms (`_laplace_mode_sum`), or by the one of largest term, as before
it. On by default; `ctsem_set_mode_sum!(false)` is the oracle.
"""
const _LAPLACE_MODE_SUM = Ref(true)

"""
    ctsem_set_mode_sum!(on)

Turn the sum over a unit's maxima (`_laplace_mode_sum`) on or off. Returns the
previous setting.
"""
function ctsem_set_mode_sum!(on::Bool)
    previous = _LAPLACE_MODE_SUM[]
    _LAPLACE_MODE_SUM[] = on
    return previous
end

"""
The eigenvalue of a mode's curvature, in prior units, below which it fades out
of its unit's combination (`_laplace_mode_sum`): at a fold the mode meets a
saddle, and its smallest eigenvalue, and with it the weight, reach zero there.
"""
const _LAPLACE_MODE_FADE = 0.1

"""
The depth, in nats, of a valley towards another maximum below which a mode
fades out of its unit's combination (`_laplace_mode_sum`): the inner
solve loses a maximum over a shallow valley well before its curvature
vanishes, at 0.006 nats on the affect pilot.
"""
const _LAPLACE_MODE_DEPTH = 0.1

"""
How far below a unit's largest term, in nats, another maximum's may lie and
still be kept in its sum (`_laplace_mode_sum`): past it the mode's mass is
under 1e-11 of the largest's, and following it would cost a solve at every
evaluation.
"""
const _LAPLACE_MODE_SPAN = 25.0

# A mode's fade in its unit's combination as a function of its smallest
# eigenvalue over `_LAPLACE_MODE_FADE`, or its valley's depth over
# `_LAPLACE_MODE_DEPTH`, and its derivative: the quintic smoothstep, zero at
# and below 0, one at and above 1, its first and second derivatives zero at
# both ends, so the gradient is continuous where a mode starts to fade.
@inline function _laplace_fade_weight(x::Float64)
    x <= 0 && return 0.0
    x >= 1 && return 1.0
    return x^3 * (10 - 15 * x + 6 * x^2)
end
@inline function _laplace_fade_slope(x::Float64)
    (x <= 0 || x >= 1) && return 0.0
    return 30 * x^2 * (1 - x)^2
end

"""
    _laplace_valley_weight(a, b)

The factor a valley puts on the fade of the maximum on one side of it, `a` how
far it lies below that maximum and `b` below the one on its other side, both
over `_LAPLACE_MODE_DEPTH`, with its derivatives in `a` and `b`:

    phi = 1 - w (1 - s(a)),   w = s(b / (a + b)),

`s` the fade's smoothstep (`_laplace_fade_weight`). A valley endangers the
maximum on its shallow side, which Newton carries over it into the other's
basin; the one on the deep side stays when that happens. So the shallow side
fades by its depth and the deep side not at all, the weight passing between
them smoothly as the two depths cross (`w` is one half where they are equal).
Faded by its own depth on both sides, every valley faded the deep side too,
and losing the shallow maximum took that fade with it: the unit's term jumped
by what the fade had handed down. On the affect pilot's full fit (unit 5708) a
maximum 0.004 nats above its valley faded the one 0.067 above it to 0.8,
which passed a fifth of the term to a third maximum 2.4 nats lower; the run
lost the shallow one and the search found it again at every round, about 0.5
nats each time, and the fit resumed nine times on it.
"""
@inline function _laplace_valley_weight(a::Float64, b::Float64)
    a >= 1 && return (phi=1.0, da=0.0, db=0.0)
    sa = _laplace_fade_weight(a)
    dsa = _laplace_fade_slope(a)
    isfinite(b) || return (phi=sa, da=dsa, db=0.0)
    tot = a + b
    tot > 0 || return (phi=0.5, da=0.0, db=0.0)
    w = _laplace_fade_weight(b / tot)
    dw = _laplace_fade_slope(b / tot)
    return (phi=1 - w * (1 - sa),
        da=w * dsa + (1 - sa) * dw * b / tot^2,
        db=-(1 - sa) * dw * a / tot^2)
end

"""
    _laplace_mode_join!(set, laplace, U, values, Ls, aws, r)

Newton's end point `r` into `set`, unit `U`'s maxima so far (Newton results):
one on another's slope -- no dip between them (`_laplace_modes_separated`) --
is that one, kept where it is higher; one a valley parts from every other
joins. The search chooses between them as before (`_laplace_prefer_mode`);
this keeps them all, for the sum over them (`_laplace_mode_sum`).
"""
function _laplace_mode_join!(set::Vector{Any}, laplace::CTSEMLaplaceObjective,
    U::Integer, values::AbstractVector{Float64}, Ls::Vector{Matrix{Float64}}, aws, r)
    for k in eachindex(set)
        m = set[k]
        _laplace_maxabsdiff(m.u, r.u) < 1e-4 && return set
        if !_laplace_modes_separated(laplace, U, values, Ls, aws, m, r)
            r.value > m.value && (set[k] = r)
            return set
        end
    end
    push!(set, r)
    return set
end

"""
    _laplace_left_basin(laplace, U, values, Ls, aws, anchor, r)

Whether Newton from `anchor` ended at `r` in another basin than the one it
started in: `g_U` dips between them (`_laplace_modes_separated`).
"""
function _laplace_left_basin(laplace::CTSEMLaplaceObjective, U::Integer,
    values::AbstractVector{Float64}, Ls::Vector{Matrix{Float64}}, aws,
    anchor::Vector{Float64}, r)
    _laplace_maxabsdiff(anchor, r.u) < 1e-4 && return false
    grad = _laplace_scratch_vector!(laplace, Float64, length(anchor), :basin_grad)
    ga = _laplace_unit_objective_gradient(laplace, U, values, Ls, anchor, aws,
        grad).value
    isfinite(ga) || return true
    return _laplace_modes_separated(laplace, U, values, Ls, aws,
        (u=anchor, value=ga), r)
end

"""
    _laplace_follow_modes(laplace, U, values, Ls, aws, held)

Within an optimisation, unit `U`'s maxima followed from the run's anchors:
`held`, Newton's end from the unit's anchor, and each of its other anchors
(`alt_anchors`), each followed by `_laplace_follow_one`, as Newton results,
the first one the unit's mode. One lost even along the step in halves, or
that converged onto another's mode, has gone -- past a fold, where its weight
in the sum had already faded to nothing -- and is dropped. No mode joins that
the run's anchors do not hold, so the sum changes only as its modes fade.
Empty where none converged; the solve then searches. `anchor`, `alts` and
`from`, the parameters they were found at, are the run's by default; the
refined fit's placed units bring their own (`_placed_mode_sum!`).
"""
_laplace_follow_modes(laplace::CTSEMLaplaceObjective, U::Integer,
    values::AbstractVector{Float64}, Ls::Vector{Matrix{Float64}}, aws, held) =
    _laplace_follow_modes(laplace, U, values, Ls, aws, held, laplace.anchors[U],
        laplace.alt_anchors[U];
        from=U <= length(laplace.anchor_values) ? laplace.anchor_values[U] : nothing)
function _laplace_follow_modes(laplace::CTSEMLaplaceObjective, U::Integer,
    values::AbstractVector{Float64}, Ls::Vector{Matrix{Float64}}, aws, held,
    anchor::Vector{Float64}, alts::Vector{Vector{Float64}}; from=nothing)
    kept = Any[]
    r = _laplace_follow_one(laplace, U, values, Ls, aws, anchor, held, from)
    r === nothing || push!(kept, r)
    d = laplace.units.dims[U]
    for a in alts
        length(a) == d || continue
        ra = _laplace_follow_one(laplace, U, values, Ls, aws, a, nothing, from)
        ra === nothing && continue
        any(m -> _laplace_maxabsdiff(m.u, ra.u) < 1e-4, kept) && continue
        push!(kept, ra)
    end
    return kept
end

"""
    _laplace_follow_one(laplace, U, values, Ls, aws, anchor, r, from)

The maximum at `anchor`, found at the parameters `from`, followed to `values`
(`Ls` their roots): Newton from the anchor (`r`, where the caller has run it
already), kept where it converged in the anchor's basin
(`_laplace_left_basin`). Where it did not and `from` is known, the maximum is
followed along the step in halves, each half's Newton starting from the mode
the one before reached, at most `_LAPLACE_FOLLOW_HALVINGS` times; `nothing`
where it is lost even so. A long step loses a maximum a short one keeps: on
the reflect fixture an L-BFGS step moved a person's maximum from -2.87 to
-1.12, Newton from the old point crossed to the person's other maximum, and
the run, scored without the better one, went on to a local optimum 9 to 12
nats below the one a search reached, at four seeds of eight
(test-julia-laplace-modes.R). Followed in halves, all three maxima the step
had lost were the search's.
"""
function _laplace_follow_one(laplace::CTSEMLaplaceObjective, U::Integer,
    values::AbstractVector{Float64}, Ls::Vector{Matrix{Float64}}, aws,
    anchor::Vector{Float64}, r, from)
    r === nothing && (r = _laplace_newton_unit_mode(laplace, U, values, Ls, aws, anchor))
    _laplace_followed(laplace, U, values, Ls, aws, anchor, r) && return r
    (from === nothing || length(from) != length(values) || from == values) &&
        return nothing
    to = collect(Float64, values)
    mid = (from .+ to) ./ 2
    depth = _LAPLACE_FOLLOW_HALVINGS - 1
    h = _laplace_follow_halves(laplace, U, from, mid, aws, anchor, depth)
    h === nothing && return nothing
    return _laplace_follow_halves(laplace, U, mid, to, aws, collect(Float64, h.u), depth;
        Ls=Ls)
end

"""How many times `_laplace_follow_one` halves a step before taking a maximum
for gone: a sixteenth of it."""
const _LAPLACE_FOLLOW_HALVINGS = 4

# Whether Newton from `anchor` ended at a maximum `r` in the anchor's basin.
_laplace_followed(laplace::CTSEMLaplaceObjective, U::Integer,
    values::AbstractVector{Float64}, Ls::Vector{Matrix{Float64}}, aws,
    anchor::Vector{Float64}, r) =
    r.converged && isfinite(r.value) &&
    !_laplace_left_basin(laplace, U, values, Ls, aws, anchor, r)

# The maximum at `anchor`, a mode at `from`, followed to `to` by Newton, and
# where that fails along each half of the step in turn, `depth` more times at
# most (`_laplace_follow_one`).
function _laplace_follow_halves(laplace::CTSEMLaplaceObjective, U::Integer,
    from::Vector{Float64}, to::Vector{Float64}, aws, anchor::Vector{Float64},
    depth::Int; Ls::Vector{Matrix{Float64}}=_laplace_popchols(to, laplace.spec))
    r = _laplace_newton_unit_mode(laplace, U, to, Ls, aws, anchor)
    _laplace_followed(laplace, U, to, Ls, aws, anchor, r) && return r
    depth == 0 && return nothing
    mid = (from .+ to) ./ 2
    h = _laplace_follow_halves(laplace, U, from, mid, aws, anchor, depth - 1)
    h === nothing && return nothing
    return _laplace_follow_halves(laplace, U, mid, to, aws, collect(Float64, h.u),
        depth - 1; Ls=Ls)
end

"""
    _laplace_mode_sum(laplace, U, theta, Ls, aws, primal)

Unit `U`'s term where its inner problem has more than one maximum (`modes[U]`
and `alt_modes[U]`, `primal` the first's `_laplace_unit_primal`): the best
maximum's term, handed over to the next best as it fades out before the inner
solve can lose it,

    T = sum_k pi_k t_k,   pi the shares `_laplace_mode_shares(f, t)`,
    f_k = prod_i s(lambda_ki / _LAPLACE_MODE_FADE) prod_j phi(depth_kj, depth_jk),

`t_k` the mode's term, `lambda_ki` its curvature's eigenvalues, `depth_kj` how
far the valley towards maximum `j` lies below it (`_laplace_modes_geometry`, in
the soft-direction quadrature's coordinates), `s` the smoothstep
`_laplace_fade_weight`, one at and above one, and `phi` the valley's factor,
`s(depth_kj / _LAPLACE_MODE_DEPTH)` on its shallow side and one on its deep
side (`_laplace_valley_weight`). Ranked by term, each maximum
takes its fade of what the ones above it left: a best maximum at full weight
is the term, whatever lies below it. Products, not the smallest eigenvalue and
the nearest valley: a fade read off whichever of two is the smaller bends where
they cross, as the valley did when it was read off the lowest of seven points
(`_laplace_modes_geometry`).

It is for optimising, not an exact integral of a multimodal unit (Charles,
2026-10-29): continuous in the parameters, cheap, and giving the optimiser no
reason to go anywhere. Scored by one maximum, a unit's term fell by the
vanishing mode's mass the moment the inner solve lost it, and an optimisation
on the affect pilot crept for hours along that edge
(CT-SEM/review/PILOT-curvature-coresets-2026-10-25.md, last section). Summed
as masses, even split by their basins, every maximum a unit grew was worth up
to its mass: on bench gD1 a fit widened a random drift's sd to grow them, 3.1
Laplace nats up and 3.5 exact nats down
(CT-SEM/review/HANDOVER-affint-optimiser-2026-10-29.md). Averaged by their
masses (`pi_k` proportional to `f_k exp(t_k)`, to juliaFit 5d06816d), a lower
maximum at full weight took a share of the term, so the term moved wherever a
search found or missed one: on the adequacy tutorial's Fisher fit (round 10)
one person's second maximum, 1.26 away and 1.17 nats below, healthy at both
fades, was found by the search only from 5e-6 along a drift, took 0.24 of the
average, and the person's term fell 0.28 nats there; the fit had stopped
where the search stopped finding it, and refits from it crept. A run
following both was paid for losing the lower one. The combination adds
nothing a single maximum would not: `T` is at most the largest term, and a
unit with one maximum keeps its own. The fade follows how a maximum is lost.
The run follows each from its anchor and drops one that Newton carries over a
valley into another's basin (`_laplace_follow_modes`); on the pilot that
befell a maximum whose valley was 0.006 nats and whose smallest eigenvalue was
0.097, its eigenvalue's fade barely begun. At a fold the valley closes as the
eigenvalue reaches zero. Either way the weight is near nothing by then. The
price is that a maximum a shallow valley parts from another, a shoulder,
counts for little until the valley deepens. A mode more than
`_LAPLACE_MODE_SPAN` below the largest term, or whose term or quadratic is not
finite, is dropped.

Writes `modes[U]` (the mode of largest weight, which every other reader of
the objective takes as the unit's) and `alt_modes[U]` (the rest kept).
Returns the modes, their primals, the term, each mode's share `pi` and the
weight `route` of its own gradient, what the closing passes are seeded with
(`gbar`, `Mbar` and the valley points `pts`; `_laplace_mode_sum_gradient!`)
with each mode's geometry `E` (`_laplace_modes_geometry`), the index of the
records' mode, `dominant`, and the fades (`fades`, with each mode's `f`), which
with the terms weigh the refined fit's share of the integrand at each maximum
(`_placed_mode_sum!`). Where one share takes the whole term, every mode is
returned all the same, for those weights; the unit's gradient is then the one
mode's.
"""
function _laplace_mode_sum(laplace::CTSEMLaplaceObjective, U::Integer,
    theta::Vector{Float64}, Ls, aws, primal)
    all_modes = vcat([laplace.modes[U]], laplace.alt_modes[U])
    # Each maximum's curvature a copy: a wide nested unit's is the slot's
    # scratch, which the next maximum's primal overwrites, and every route
    # below reads its own.
    keep_M(p) = merge(p, (M=_laplace_copy_blockmatrix(p.M),))
    all_prims = Any[keep_M(primal)]
    for k in 2:length(all_modes)
        push!(all_prims, keep_M(_laplace_unit_primal(laplace, U, theta, Ls,
            all_modes[k], aws)))
    end
    all_terms = Float64[p.term for p in all_prims]
    finite = findall(isfinite, all_terms)
    isempty(finite) &&
        return _laplace_one_mode(all_terms[1], all_modes[1], all_prims[1])
    top = maximum(view(all_terms, finite))
    keep = Int[k for k in finite if all_terms[k] >= top - _LAPLACE_MODE_SPAN]
    modes = all_modes[keep]
    prims = all_prims[keep]
    terms = all_terms[keep]
    K = length(keep)
    records!(lead) = (laplace.modes[U] = modes[lead];
        laplace.alt_modes[U] = Vector{Float64}[modes[k] for k in 1:K if k != lead])
    if K == 1
        records!(1)
        return _laplace_one_mode(terms[1], modes[1], prims[1])
    end
    geo = _laplace_modes_geometry(laplace, U, theta, modes)
    if geo === nothing
        dominant = argmax(terms)
        records!(dominant)
        return _laplace_one_mode(terms[dominant], modes[dominant], prims[dominant])
    end
    fade, dscale = _LAPLACE_MODE_FADE, _LAPLACE_MODE_DEPTH
    # Each mode's curvature eigenvalues, and its valleys towards the others
    # below its height, each over its scale.
    # Only those under the fade's band, where the weight is less than one.
    x = Vector{Float64}[geo.geos[k].low.values ./ fade for k in 1:K]
    y = Vector{Float64}[Float64[j == k ? Inf :
        max(geo.geos[k].g - geo.valley[k, j], 0.0) / dscale for j in 1:K] for k in 1:K]
    f = Float64[prod(_laplace_fade_weight, x[k]; init=1.0) *
        prod((_laplace_valley_weight(y[k][j], y[j][k]).phi for j in 1:K if j != k);
            init=1.0)
        for k in 1:K]
    live = findall(>(0), f)
    if isempty(live)
        dominant = argmax(terms)
        records!(dominant)
        return _laplace_one_mode(terms[dominant], modes[dominant], prims[dominant])
    end
    shares = _laplace_mode_shares(f, terms)
    pi = shares.pi
    value = sum(pi[k] * terms[k] for k in 1:K if pi[k] > 0)
    lead = argmax(pi)
    records!(lead)
    # dT = sum_k pi_k dt_k + sum_k c_k d log f_k: the shares depend on the
    # terms only through their ranking, which holds between ties, where the
    # combination is continuous, so c_k = f_k dT/df_k
    # (`_laplace_mode_fade_coefficients`); d log f_k takes each fading
    # eigenvalue's v' dM_k v and each fading valley's d depth = dg_k - d g(p),
    # p the valley's point between mode k and mode j.
    route = copy(pi)
    fades = (geo=geo, x=x, y=y, live=live, f=f)
    seeds = _laplace_mode_seeds(fades,
        _laplace_mode_fade_coefficients(shares, f, terms, value))
    return (value=value, modes=modes, prims=prims, pi=pi, route=route,
        E=Any[g for g in geo.geos], gbar=seeds.gbar, Mbar=seeds.Mbar, pts=seeds.pts,
        dominant=lead, terms=terms, fades=fades)
end

"""
    _laplace_mode_shares(f, rank)

The shares in which a unit's maxima make its term (`_laplace_mode_sum`), from
their fades `f` and the values that rank them, `rank` (the best first): each
takes its fade of what the ones above it left,

    w_(1) = f_(1),   w_(i) = f_(i) prod_{j < i} (1 - f_(j)),

and what none of them claims, `prod_i (1 - f_(i))`, is shared out in
proportion to what each claimed, `pi = w / sum(w)`. So a maximum whose fade
is zero holds nothing, whatever the others' fades, and the inner solve can
lose it without the term moving. Where none claims anything the best takes
the whole term, as a lone maximum does whatever its fade.

From 2026-11-17 to 2026-12-04 what none claimed stayed with the best
instead, which kept a lower maximum to at most its own fade. But a best
whose own fade was zero then held the whole remainder, and lost it to the
next when the solve lost the maximum. On the affect pilot's nostable fit a
person's best maximum by term sat at a fold (smallest eigenvalue 0.04, no
valley left), fade zero, while two maxima a 0.02-nat valley parts held 0.57
and 0.47: it kept 0.23 of the term, and losing it moved the term 0.155
nats, which the finish read as a jump twice and the fit stopped uncertified
(review/LAPLACE-jump-units-2026-12-04.md). The proportional rule had been
dropped for two maxima on a nearly flat top each faded under a thousandth,
when a valley faded both its sides (the bench's gB8 went round a pit 0.138
deep eight times, review/bench/2026-11-17-modeloss.md). A valley now fades
its shallow side alone (`_laplace_valley_weight`), so the maximum highest in
`g` keeps at least half its weight against each valley, and every claim is
small only where that maximum is at a fold too.

A best maximum at full weight takes the whole term, and one that fades hands
what it loses to the rest. The combination `sum_k pi_k a_k` is continuous
where two ranks swap only if their `a` are equal there, so the values
combined are the values ranked: the Laplace terms in the mode sum, a block's
configurations (`_laplace_block_sum`). Returns `pi`, the ranking `order`,
`rest`, the best, and `claimed`, `sum(w)` (zero where the best took the
term unclaimed).
"""
function _laplace_mode_shares(f::Vector{Float64}, rank::Vector{Float64})
    order = sortperm(rank; rev=true)
    w = zeros(Float64, length(f))
    left = 1.0
    for k in order
        w[k] = f[k] * left
        left *= 1 - f[k]
    end
    rest = order[1]
    # The sum of the claims, not `1 - left`, which loses every digit of a
    # small claim.
    claimed = sum(w)
    if claimed > 0
        w ./= claimed
    else
        w[rest] = 1.0
    end
    return (pi=w, order=order, rest=rest, claimed=claimed)
end

"""
    _laplace_mode_fade_coefficients(shares, f, a, A)

`f_k dA/df_k` for `A = sum_k pi_k a_k` and the shares `_laplace_mode_shares`
gives: what `_laplace_mode_seeds` weights each mode's `d log f_k` by. With
the claims `w`, `W = sum(w)`, `P_i = prod_{j < i} (1 - f_(j))`, what the
maxima ranked above `i` leave, and the rest's own combination about `A` from
the bottom up, `R_i = f_(i) (a_(i) - A) + (1 - f_(i)) R_(i+1)`, `R_(K+1) = 0`,

    dA/df_(i) = P_i ((a_(i) - A) - R_(i+1)) / W,

`A = sum w a / W` moving with each claim as `sum_j dw_j (a_j - A) / W`. Zero
where nothing is claimed and the best took the term: no fade moves it there.

Every `a` must be finite: a mode carrying no share may take any value, `A`
say, since its coefficient, and every one its value reaches, is zero there or
multiplies a fade's zero slope.
"""
function _laplace_mode_fade_coefficients(shares, f::Vector{Float64},
    a::Vector{Float64}, A::Float64)
    K = length(f)
    c = zeros(Float64, K)
    shares.claimed > 0 || return c
    order = shares.order
    R = zeros(Float64, K + 1)
    for i in K:-1:1
        k = order[i]
        R[i] = f[k] * (a[k] - A) + (1 - f[k]) * R[i + 1]
    end
    P = 1.0
    for i in 1:K
        k = order[i]
        c[k] = f[k] * P * ((a[k] - A) - R[i + 1]) / shares.claimed
        P *= 1 - f[k]
    end
    return c
end

"""
    _laplace_mode_seeds(fades, c)

What `_laplace_mode_sum_gradient!`'s closing passes are seeded with for
`sum_k c_k d log f_k`, the maxima's fades (`_laplace_mode_sum`'s `fades`)
weighted by `c`: each mode's fading eigenvalues' `Mbar`, as weights and
vectors (`w`, `v`; `_laplace_mode_close`), and each valley's point with the
weight its depth's derivative takes (`gbar`, `pts`). The mode sum weights
them by `f_k dT/df_k` of its terms (`_laplace_mode_fade_coefficients`), the
refined fit by what its shares of the integrand ask of each `log f_k`
(`_placed_mode_sum!`).
"""
function _laplace_mode_seeds(fades, c::Vector{Float64})
    geo, x, y = fades.geo, fades.x, fades.y
    K = length(x)
    fade, dscale = _LAPLACE_MODE_FADE, _LAPLACE_MODE_DEPTH
    gbar = zeros(Float64, K)
    Mbar = Any[nothing for _ in 1:K]
    pts = Any[]
    for k in fades.live
        ck = c[k]
        ck == 0 && continue
        low = geo.geos[k].low
        for i in eachindex(x[k])
            sx = _laplace_fade_slope(x[k][i])
            sx == 0 && continue
            Mbar[k] === nothing && (Mbar[k] = (w=Float64[], v=Vector{Float64}[]))
            push!(Mbar[k].w, ck * sx / (_laplace_fade_weight(x[k][i]) * fade))
            push!(Mbar[k].v, low.vectors[:, i])
        end
        # Each valley's factor reads its depth below both ends
        # (`_laplace_valley_weight`): `d depth_kj = dg_k - dg(p)` and
        # `d depth_jk = dg_j - dg(p)`, at the one point.
        for j in 1:K
            j == k && continue
            vw = _laplace_valley_weight(y[k][j], y[j][k])
            (vw.da == 0 && vw.db == 0) && continue
            ea = ck * vw.da / (vw.phi * dscale)
            eb = ck * vw.db / (vw.phi * dscale)
            t = geo.vt[k, j]
            gbar[k] += ea
            gbar[j] += eb
            push!(pts, (e=ea + eb, k=k, j=j, t=t,
                p=geo.geos[k].z0 .+ t .* (geo.geos[j].z0 .- geo.geos[k].z0)))
        end
    end
    return (gbar=gbar, Mbar=Mbar, pts=pts)
end

# `_laplace_mode_sum`'s result for a unit scored by one mode alone.
_laplace_one_mode(term, mode, prim) = (value=term, modes=[mode], prims=Any[prim],
    pi=[1.0], route=[1.0], E=Any[nothing], gbar=[0.0], Mbar=Any[nothing], pts=Any[],
    dominant=1, terms=[term], fades=nothing)

"""
    _laplace_mode_sum_gradient!(row, laplace, U, theta, Ls, dLlevels, dLsolved, s)

Unit `U`'s gradient where its term combines its maxima (`_laplace_mode_sum`'s
`s`), into `row`: each mode's own gradient by its own route
(`_laplace_unit_gradient_route!`, the unit's records set to that mode's for
the call) times its weight `route`; each fading valley's point, through the
objective's gradient there (`_laplace_mode_point_gradient`), into the raw
vector and both ends; and each mode's height, eigenvalue and position by the
soft-direction quadrature's closing pass (`_laplace_mode_close`). `false` where a route or a
pass fails.
"""
function _laplace_mode_sum_gradient!(row::Vector{Float64},
    laplace::CTSEMLaplaceObjective, U::Integer, theta::Vector{Float64}, Ls, dLlevels,
    dLsolved, s)
    fill!(row, 0.0)
    part = zeros(Float64, length(theta))
    K = length(s.modes)
    zbar = [zeros(Float64, length(s.E[k].z0)) for k in 1:K]
    saved_mode = laplace.modes[U]
    saved_floored = laplace.logdet_floored[U]
    saved_repaired = laplace.mode_repaired[U]
    records!(k) = (laplace.modes[U] = s.modes[k];
        laplace.logdet_floored[U] = s.prims[k].floored;
        laplace.mode_repaired[U] = s.prims[k].fac.repaired)
    try
        for k in 1:K
            s.route[k] == 0 && continue
            records!(k)
            p = s.prims[k]
            good, _ = _laplace_unit_gradient_route!(part, laplace, U, theta, Ls,
                dLlevels, dLsolved, p.soft_quadrature, p.M, (p.fac.factors, p.fac.coupling))
            good || return false
            row .+= s.route[k] .* part
        end
        # A valley's depth below mode k is g there less g at its point p, which
        # moves with p and with both ends of its segment.
        for q in s.pts
            r = _laplace_mode_point_gradient(laplace, U, theta, s.modes[q.k], q.p)
            r === nothing && return false
            row .-= q.e .* r.theta
            zbar[q.k] .-= (q.e * (1 - q.t)) .* r.z
            zbar[q.j] .-= (q.e * q.t) .* r.z
        end
        for k in 1:K
            Mb = s.Mbar[k]
            (s.gbar[k] != 0 || Mb !== nothing || any(!iszero, zbar[k])) || continue
            records!(k)
            gr = _laplace_mode_close(laplace, U, theta, s.modes[k], s.E[k], s.gbar[k],
                Mb === nothing ? (w=Float64[], v=Vector{Float64}[]) : Mb, zbar[k])
            gr === nothing && return false
            row .+= gr
        end
    finally
        laplace.modes[U] = saved_mode
        laplace.logdet_floored[U] = saved_floored
        laplace.mode_repaired[U] = saved_repaired
    end
    return all(isfinite, row)
end

"""
    _ctsem_anchor_start!(objective, x)

Anchors an optimisation's inner solves: a full search at `x` -- Newton from the
origin, the probes, the known modes (`_laplace_solve_unit_mode!`) -- and its
modes kept (`anchors`), from which every later evaluation's solve starts
instead of searching, until the next accepted point moves them
(`_ctsem_anchor_here!`, from the optimiser's per-step callbacks) and the run's
end clears them (`_ctsem_anchor_finish!`).

Why. A search costs Newton from the origin, twelve iterations a unit on the
affect pilot, and the probes, fifteen screening gradients a unit that found
nothing there; from the last accepted point's mode Newton takes one. Measured
on 150 of the pilot's units at a checkpoint (`CT-SEM/scripts/
pilot-curvature-2026-10/pilot_levers.R`, dev3): a value 0.86 s a unit
searching, 0.73 without the probes, 0.17 anchored, every unit's value the same.
Where a unit has one maximum, Newton reaches it from any start and stops on
the exact step (`_laplace_newton_unit_mode`), so the start changes nothing the
arithmetic resolves. Where it has two, the anchor keeps the unit in the basin
the last accepted point found, so the term moves continuously with the
parameters: the spikes a search makes where it reaches the better mode only at
isolated points (CLAUDE.md, "A unit's term has one definition") do not arise
between searches. A better mode a search would find is missed until the next
search, at the run's end, which a run far from its optimum loses little by; the
end's search says what it missed, and the caller resumes from there with those
modes known (`.ctJuliaOptimise()` in R). An anchor from an earlier fit would
make one fit's objective depend on another's path, so a run starts with a
search and leaves none behind.

`resume_units` and `resume_values` (a NaN-padded matrix, `_laplace_known_column`)
are modes a checkpoint of an earlier run of the same fit held
(`_ctsem_anchor_modes`), which this search also starts from, as known modes,
and keeps no further: the search's own rule chooses among them as among its
other starts, and what the run then reaches that a search misses goes to the
known modes at its end (`_ctsem_anchor_finish!`), as an anchored run's does.
Without them a resume from a checkpoint, which held the parameters alone,
searched afresh and scored the affect pilot's point 2-5 nats below the run's
own modes.
"""
_ctsem_anchor_start!(::CTSEMOptimisable, x; resume_units=nothing,
    resume_values=nothing) = nothing
function _ctsem_anchor_start!(laplace::CTSEMLaplaceObjective, x::AbstractVector;
    resume_units=nothing, resume_values=nothing)
    laplace.anchors = Vector{Float64}[]
    laplace.anchor_values = Vector{Float64}[]
    _laplace_forget_curvatures!(laplace)
    _LAPLACE_ANCHORS[] || return nothing
    laplace.alt_anchors = Vector{Vector{Float64}}[]
    laplace.block_anchors = Vector{CTSEMBlockMode}[]
    known = laplace.known
    resuming = resume_units !== nothing && resume_values !== nothing &&
        !isempty(resume_units) && any(>(0), resume_units)
    if resuming
        laplace.known = [copy(k) for k in known]
        units = Int[Int(U) for U in resume_units]
        values = Matrix{Float64}(reshape(resume_values, size(resume_values, 1), :))
        keep = [1 <= U <= length(laplace.known) for U in units]
        _laplace_add_known!(laplace, units[keep], values[:, keep])
    end
    r = try
        ctsem_laplace_evaluate(laplace, collect(Float64, x); gradient=false)
    finally
        laplace.known = known
    end
    isfinite(r.value) || return nothing
    laplace.anchors = [copy(m) for m in laplace.modes]
    laplace.alt_anchors = [Vector{Float64}[copy(m) for m in a] for a in laplace.alt_modes]
    laplace.block_anchors = [copy(a) for a in laplace.block_modes]
    laplace.anchor_values = _laplace_values_copy(laplace.mode_values)
    _laplace_anchor_curvatures!(laplace)
    return nothing
end

# Each unit's parameters copied, those the units share copied once.
function _laplace_values_copy(vs::Vector{Vector{Float64}})
    seen = IdDict{Vector{Float64},Vector{Float64}}()
    return Vector{Float64}[get!(() -> copy(v), seen, v) for v in vs]
end

"""
    _ctsem_anchor_modes(objective)

An anchored run's modes at its last accepted point, each unit's and the other
maxima it follows (`alt_anchors`), and then its known modes (`known`: the
caller's, and those the run found on its way and no longer follows), as
`(units, values)`: column `j` of the NaN-padded `values` a mode of unit
`units[j]`. `nothing` outside an anchored run. What a checkpoint keeps beside
the parameters, for a resume to start its search from
(`_ctsem_anchor_start!`'s `resume_units`): a new process builds its objective
from the model, with no known modes of its own.
"""
_ctsem_anchor_modes(::Any; known::Bool=true) = nothing
function _ctsem_anchor_modes(laplace::CTSEMLaplaceObjective; known::Bool=true)
    isempty(laplace.anchors) && return nothing
    units = Int[]
    modes = Vector{Float64}[]
    for U in eachindex(laplace.anchors)
        isempty(laplace.anchors[U]) && continue
        j0 = length(modes) + 1
        push!(units, U); push!(modes, laplace.anchors[U])
        if U <= length(laplace.alt_anchors)
            for m in laplace.alt_anchors[U]
                push!(units, U); push!(modes, m)
            end
        end
        if U <= length(laplace.block_anchors)
            blocks = laplace.units.blocks[U]
            for e in laplace.block_anchors[U]
                push!(units, U)
                push!(modes, _laplace_block_expand(blocks, laplace.anchors[U], e))
            end
        end
        (known && U <= length(laplace.known)) || continue
        for k in laplace.known[U]
            any(j -> _laplace_maxabsdiff(modes[j], k) < 1e-8, j0:length(modes)) &&
                continue
            push!(units, U); push!(modes, k)
        end
    end
    isempty(units) && return nothing
    values = fill(NaN, maximum(length, modes), length(units))
    for j in eachindex(modes)
        values[1:length(modes[j]), j] .= modes[j]
    end
    return (units=units, values=values)
end

"""
    _ctsem_anchor_here!(objective)

Moves the anchors to the modes the last evaluation left: called after an
accepted step, whose point that evaluation was. A coreset stage's evaluation
leaves the other units' modes where they were, which is where they stay, and
each unit's anchors keep the parameters they were found at (`anchor_values`).
"""
_ctsem_anchor_here!(::CTSEMOptimisable) = nothing
function _ctsem_anchor_here!(laplace::CTSEMLaplaceObjective)
    isempty(laplace.anchors) && return nothing
    laplace.anchors = [copy(m) for m in laplace.modes]
    laplace.alt_anchors = [Vector{Float64}[copy(m) for m in a] for a in laplace.alt_modes]
    laplace.block_anchors = [copy(a) for a in laplace.block_modes]
    laplace.anchor_values = _laplace_values_copy(laplace.mode_values)
    _laplace_anchor_curvatures!(laplace)
    return nothing
end

"""
    _ctsem_anchor_take!(objective, subset, units)

The anchors of `subset`, an objective over `objective`'s units `units`
(`_ctsem_subset_objective`), taken into `objective`'s for those units, each
with the parameters it was found at: a batch stage's after each accepted step
(`_ctsem_batch_anchor_here!`), which the full objective, not evaluated while
the batch is smaller than the data, hands on to a grown batch and takes itself
once the batch is the data. A unit's curvature at its old anchor no longer
describes it and is dropped (`_laplace_anchor_curvatures!`).
"""
_ctsem_anchor_take!(::Any, ::Any, units) = nothing
function _ctsem_anchor_take!(laplace::CTSEMLaplaceObjective,
    subset::CTSEMLaplaceObjective, units::AbstractVector{<:Integer})
    (isempty(laplace.anchors) || isempty(laplace.alt_anchors) ||
        isempty(laplace.anchor_values) || isempty(subset.anchors)) && return nothing
    for (j, U) in enumerate(units)
        laplace.anchors[U] = subset.anchors[j]
        laplace.alt_anchors[U] = subset.alt_anchors[j]
        (isempty(laplace.block_anchors) || isempty(subset.block_anchors)) ||
            (laplace.block_anchors[U] = subset.block_anchors[j])
        laplace.anchor_values[U] = subset.anchor_values[j]
    end
    _laplace_anchor_curvatures!(laplace)
    return nothing
end

"""
    _ctsem_anchor_finish!(objective, x)

The end of an anchored run: the anchored evaluation at `x` and a search there
(the anchors cleared), compared unit by unit where they ended at different
points, by the search's own rule (`_laplace_prefer_mode`). Where it prefers
the anchored mode, the anchor reached a mode a search from the origin misses,
and it is returned (`kept`) for the caller to add to the known modes, so every
later objective built for the fit reaches it too; where it prefers the
search's, the run missed a better mode (`missed`, with `gain`, the change it
makes to the objective at `x`), and the caller resumes from `x` with it known. Both as units and a NaN-padded matrix of modes, `[0]`
and `zeros(1, 1)` where none. The anchors are left cleared.
"""
_ctsem_anchor_finish!(::CTSEMOptimisable, x) = nothing
function _ctsem_anchor_finish!(laplace::CTSEMLaplaceObjective, x::AbstractVector)
    isempty(laplace.anchors) && return nothing
    xv = collect(Float64, x)
    c = _ctsem_anchor_compare(laplace, xv; random=true)
    c === nothing && return nothing
    hu, hm, ha, su, sm, sa = c.hu, c.hm, c.ha, c.su, c.sm, c.sa
    # Under the sum over a unit's maxima (`_laplace_mode_sum`), its two sets of
    # maxima: those only the anchored run held are kept, those only the search
    # found were missed, and the gain is what the search's sum changes where
    # it found more -- nothing, where what it found lies below a best maximum
    # at full weight, which takes the whole term.
    if _LAPLACE_MODE_SUM[]
        keptu = Int[]; keptm = Vector{Float64}[]
        missu = Int[]; missm = Vector{Float64}[]
        setgain = 0.0
        for U in eachindex(hu)
            (isfinite(hu[U]) && isfinite(su[U])) || continue
            isempty(hm[U]) && continue
            hs = vcat([hm[U]], ha[U])
            ss = vcat([sm[U]], sa[U])
            held_only = [m for m in hs if !any(x -> _laplace_maxabsdiff(x, m) < 1e-4, ss)]
            found_only = [m for m in ss if !any(x -> _laplace_maxabsdiff(x, m) < 1e-4, hs)]
            for m in held_only
                push!(keptu, U); push!(keptm, m)
            end
            for m in found_only
                push!(missu, U); push!(missm, m)
            end
            # A nested unit's blocks' other maxima, as maxima of the whole unit
            # at the anchored mode (`_laplace_block_expand`), which a hold reads
            # back as the blocks' (`_laplace_block_classify`).
            blocks = laplace.units.blocks[U]
            missblock = false
            for e in c.hb[U]
                any(f -> _laplace_block_same(e, f), c.sb[U]) && continue
                push!(keptu, U); push!(keptm, _laplace_block_expand(blocks, hm[U], e))
            end
            for e in c.sb[U]
                any(f -> _laplace_block_same(e, f), c.hb[U]) && continue
                push!(missu, U); push!(missm, _laplace_block_expand(blocks, hm[U], e))
                missblock = true
            end
            (isempty(found_only) && !missblock) || (setgain += su[U] - hu[U])
        end
        packed(units, modes) = begin
            isempty(units) && return ([0], zeros(1, 1))
            width = maximum(length, modes; init=1)
            m = fill(NaN, width, length(units))
            for j in eachindex(units)
                m[1:length(modes[j]), j] = modes[j]
            end
            (units, m)
        end
        ku, kv = packed(keptu, keptm)
        mu, mv = packed(missu, missm)
        return (kept_units=ku, kept_values=kv, missed_units=mu, missed_values=mv,
            missed_gain=setgain)
    end
    # Where the two ended at different points, which one the search's own rule
    # prefers (`_laplace_prefer_mode`): by the larger term only between
    # separate maxima. Compared by term alone, a stationary point beside a
    # maximum, which the soft-direction quadrature can score above it, would be kept.
    theta = _laplace_extend(laplace, xv)
    Ls = _laplace_popchols(theta, laplace.spec)
    aws = _laplace_workspace!(laplace, Float64, length(theta))
    kept = Int[]; missed = Int[]; gain = 0.0
    for U in eachindex(hu)
        (isfinite(hu[U]) && isfinite(su[U])) || continue
        (isempty(hm[U]) || _laplace_maxabsdiff(hm[U], sm[U]) < 1e-4) && continue
        s = _laplace_newton_unit_mode(laplace, U, theta, Ls, aws, sm[U])
        a = _laplace_newton_unit_mode(laplace, U, theta, Ls, aws, hm[U])
        (s.converged && a.converged && isfinite(s.value) && isfinite(a.value)) ||
            continue
        _, _, anchored_better = _laplace_prefer_mode(laplace, U, theta, Ls, aws,
            s, NaN, a, s)
        if anchored_better
            push!(kept, U)
        else
            push!(missed, U)
            gain += su[U] - hu[U]
        end
    end
    columns(units, modes) = begin
        isempty(units) && return ([0], zeros(1, 1))
        width = maximum(U -> length(modes[U]), units; init=1)
        m = fill(NaN, width, length(units))
        for (j, U) in enumerate(units)
            m[1:length(modes[U]), j] = modes[U]
        end
        (units, m)
    end
    kept_units, kept_values = columns(kept, hm)
    missed_units, missed_values = columns(missed, sm)
    return (kept_units=kept_units, kept_values=kept_values,
        missed_units=missed_units, missed_values=missed_values, missed_gain=gain)
end

"""
    _ctsem_anchor_compare(laplace, x)

An anchored run's evaluation at `x` beside a search there, the anchors
cleared between them: the anchored value (`held`) and each unit's term
(`hu`), mode (`hm`) and other maxima (`ha`), and the search's (`su`, `sm`,
`sa`). `nothing` where either evaluation fails, the anchors left cleared.
Under `random` each unit's search also takes random starts
(`_laplace_with_random_starts`): the search where a run stops and where it
ends, never a jump's, which is there to make the named units' terms
continuous.
"""
function _ctsem_anchor_compare(laplace::CTSEMLaplaceObjective, xv::Vector{Float64};
    random::Bool=false)
    held = try
        ctsem_laplace_evaluate(laplace, xv; gradient=false)
    catch err
        _ctsem_must_propagate(err) && rethrow()
        ctsem_laplace_clear_anchors!(laplace)
        return nothing
    end
    hu = collect(Float64, held.unit_loglik)
    hm = [copy(m) for m in laplace.modes]
    ha = [Vector{Float64}[copy(m) for m in a] for a in laplace.alt_modes]
    hb = [copy(a) for a in laplace.block_modes]
    ctsem_laplace_clear_anchors!(laplace)
    search() = ctsem_laplace_evaluate(laplace, xv; gradient=false)
    searched = try
        random ? _laplace_with_random_starts(search, laplace, xv) : search()
    catch err
        _ctsem_must_propagate(err) && rethrow()
        return nothing
    end
    return (held=Float64(held.value), hu=hu, hm=hm, ha=ha, hb=hb,
        su=collect(Float64, searched.unit_loglik), sm=[copy(m) for m in laplace.modes],
        sa=[Vector{Float64}[copy(m) for m in a] for a in laplace.alt_modes],
        sb=[copy(a) for a in laplace.block_modes])
end

"""
Modes an optimisation put in its objective's known modes as it found them
(`_ctsem_take_jump_modes!`, `_ctsem_take_search_modes!`), mode `modes[j]` of
unit `units[j]`, for the caller to keep with the fit's specification (R's
`spec\$laplace\$known`), so every objective built for the fit reaches them.
"""
struct CTSEMFoundModes
    units::Vector{Int}
    modes::Vector{Vector{Float64}}
end
CTSEMFoundModes() = CTSEMFoundModes(Int[], Vector{Float64}[])

# Mode `u` into unit `U`'s known modes and `found`, where it is of the unit's
# length and not one the unit has (`_laplace_add_known!`'s rule); whether it
# went in.
function _ctsem_known_add!(laplace::CTSEMLaplaceObjective, U::Int,
    u::Vector{Float64}, found::CTSEMFoundModes)
    (isempty(u) || !(1 <= U <= length(laplace.known))) && return false
    n = length(laplace.known[U])
    _laplace_add_known!(laplace, [U], reshape(copy(u), :, 1))
    length(laplace.known[U]) > n || return false
    push!(found.units, U)
    push!(found.modes, copy(u))
    return true
end

# `found` as a result's units and NaN-padded matrix of modes
# (`_laplace_known_column`), `[0]` and `zeros(1, 1)` where none.
function _ctsem_found_columns(found::CTSEMFoundModes)
    isempty(found.units) && return ([0], zeros(1, 1))
    m = fill(NaN, maximum(length, found.modes), length(found.units))
    for j in eachindex(found.modes)
        m[1:length(found.modes[j]), j] = found.modes[j]
    end
    return (copy(found.units), m)
end

"""
    _ctsem_merge_modes!(laplace, x, found)

Within an optimisation, a search at `x` beside the run's anchored evaluation
(`_ctsem_anchor_compare`), and the two joined: each unit anchored on every
maximum either found (the set `_laplace_mode_sum` combines; under its oracle,
`ctsem_set_mode_sum!(false)`, the one mode the search's rule prefers,
`_laplace_prefer_mode`), and each maximum one of them missed put in the known
modes (`_ctsem_known_add!`), so later searches reach it too. Returns the
change this makes to the objective at `x`, the units whose maxima differ
between the two, and of those the units the run now holds a maximum for that
it did not (`joined`): where the search only misses one the run holds, the run
goes on with the maxima it had. `NaN` and 0, the anchors as they were, where
the two agree or an evaluation fails. `random` is `_ctsem_anchor_compare`'s.
"""
function _ctsem_merge_modes!(laplace::CTSEMLaplaceObjective, xv::Vector{Float64},
    found::CTSEMFoundModes; random::Bool=false)
    saved = laplace.anchors
    saved_alt = laplace.alt_anchors
    saved_blocks = laplace.block_anchors
    saved_values = laplace.anchor_values
    restore!() = (laplace.anchors = saved; laplace.alt_anchors = saved_alt;
        laplace.block_anchors = saved_blocks; laplace.anchor_values = saved_values)
    c = _ctsem_anchor_compare(laplace, xv; random=random)
    if c === nothing
        restore!()
        return (change=NaN, units=0, joined=0)
    end
    n = length(c.hu)
    anchors = Vector{Vector{Float64}}(undef, n)
    alts = Vector{Vector{Vector{Float64}}}(undef, n)
    theta = _laplace_extend(laplace, xv)
    Ls = _laplace_popchols(theta, laplace.spec)
    aws = _laplace_workspace!(laplace, Float64, length(theta))
    changed = 0
    joined = 0
    # A nested unit's blocks' other maxima (`CTSEMBlockMode`), joined as the
    # unit's are: each found by only one of the two kept, and put in the known
    # modes as a maximum of the whole unit (`_laplace_block_expand`), which a
    # later search reads back as the block's (`_laplace_block_project!`).
    blockanchors = Vector{Vector{CTSEMBlockMode}}(undef, n)
    blockchanged = falses(n)
    for U in 1:n
        hb, sb = c.hb[U], c.sb[U]
        hb_only = CTSEMBlockMode[e for e in hb if !any(f -> _laplace_block_same(e, f), sb)]
        sb_only = CTSEMBlockMode[e for e in sb if !any(f -> _laplace_block_same(e, f), hb)]
        blockanchors[U] = vcat(hb, sb_only)
        (isempty(hb_only) && isempty(sb_only)) && continue
        _LAPLACE_MODE_SUM[] || continue
        blockchanged[U] = true
        isempty(sb_only) || (joined += 1)
        blocks = laplace.units.blocks[U]
        for e in hb_only
            isempty(c.hm[U]) || _ctsem_known_add!(laplace, U,
                _laplace_block_expand(blocks, c.hm[U], e), found)
        end
        for e in sb_only
            isempty(c.sm[U]) || _ctsem_known_add!(laplace, U,
                _laplace_block_expand(blocks, c.sm[U], e), found)
        end
    end
    changed += count(blockchanged)
    for U in 1:n
        hs = isempty(c.hm[U]) ? Vector{Float64}[] : vcat([c.hm[U]], c.ha[U])
        ss = isempty(c.sm[U]) ? Vector{Float64}[] : vcat([c.sm[U]], c.sa[U])
        held_only = Vector{Float64}[m for m in hs
            if !any(s -> _laplace_maxabsdiff(s, m) < 1e-4, ss)]
        found_only = Vector{Float64}[m for m in ss
            if !any(h -> _laplace_maxabsdiff(h, m) < 1e-4, hs)]
        if isempty(hs) || (isempty(held_only) && isempty(found_only)) ||
                !(isfinite(c.hu[U]) && isfinite(c.su[U]))
            anchors[U] = isempty(hs) ? c.sm[U] : c.hm[U]
            alts[U] = isempty(hs) ? c.sa[U] : c.ha[U]
            continue
        end
        blockchanged[U] || (changed += 1)
        isempty(found_only) || (joined += 1)
        if _LAPLACE_MODE_SUM[]
            set = c.su[U] < c.hu[U] ? vcat(hs, found_only) : vcat(ss, held_only)
            anchors[U] = set[1]
            alts[U] = set[2:end]
            for m in held_only
                _ctsem_known_add!(laplace, U, m, found)
            end
            for m in found_only
                _ctsem_known_add!(laplace, U, m, found)
            end
        else
            s = _laplace_newton_unit_mode(laplace, U, theta, Ls, aws, c.sm[U])
            a = _laplace_newton_unit_mode(laplace, U, theta, Ls, aws, c.hm[U])
            held_better = s.converged && a.converged && isfinite(s.value) &&
                isfinite(a.value) &&
                _laplace_prefer_mode(laplace, U, theta, Ls, aws, s, NaN, a, s)[3]
            anchors[U] = held_better ? c.hm[U] : c.sm[U]
            (held_better || _laplace_maxabsdiff(c.sm[U], c.hm[U]) < 1e-4) || (joined += 1)
            alts[U] = Vector{Float64}[]
            _ctsem_known_add!(laplace, U, anchors[U], found)
        end
    end
    if changed == 0
        restore!()
        return (change=NaN, units=0, joined=0)
    end
    laplace.anchors = anchors
    laplace.alt_anchors = alts
    laplace.block_anchors = blockanchors
    laplace.anchor_values = fill(theta, n)
    merged = try
        ctsem_laplace_evaluate(laplace, xv; gradient=false)
    catch err
        _ctsem_must_propagate(err) && rethrow()
        nothing
    end
    if merged === nothing || !isfinite(merged.value)
        restore!()
        return (change=NaN, units=0, joined=0)
    end
    _ctsem_anchor_here!(laplace)
    return (change=Float64(merged.value) - c.held, units=changed, joined=joined)
end

"""
How far, in nats, the maxima a search joins to an anchored run's must move the
objective where the run stopped for the run to carry on from there
(`_ctsem_take_search_modes!`): under it the run finishes on the joined set.
"""
const _CTSEM_MODE_RESUME_TOL = 1e-3

"""
    _ctsem_take_search_modes!(objective, x, found)

Where an anchored optimisation stopped by its own rule at `x`: a search there
joined to the run's maxima (`_ctsem_merge_modes!`): the change that made to
the objective there and the units whose maxima changed, for the run to carry
on from `x` where it moved by more than `_CTSEM_MODE_RESUME_TOL` rather than
finish on what it held. A run follows the maxima it started with and cannot
see one born on its way, or a better one past a valley, so the search is
where it learns of them; at the end of the run, after the finish's Hessian,
it cost the affect pilot nine hours a time. The search takes random starts
too (`_LAPLACE_RANDOM_STARTS`). `NaN` and 0 on a route without anchors.
"""
_ctsem_take_search_modes!(::Any, x, found) = (change=NaN, units=0, joined=0)
function _ctsem_take_search_modes!(laplace::CTSEMLaplaceObjective, x::AbstractVector,
    found::CTSEMFoundModes)
    isempty(laplace.anchors) && return (change=NaN, units=0, joined=0)
    return _ctsem_merge_modes!(laplace, collect(Float64, x), found; random=true)
end

"""
    _ctsem_take_jump_modes!(objective, x, named, found)

A jump the route named at `x` (`_ctsem_jump_units`): the modes its units'
solves stopped at, on either side, put in the known modes, and the run's
anchors joined with a search at `x` that starts from them too
(`_ctsem_merge_modes!`), so the run carries on from `x` with those units'
terms continuous there: where the solve reached a unit's better mode only at
isolated points, a start there makes its term continuous (R's
`.ctJuliaOptimise()` once did this by a new run). `false` where the jump
added nothing at `x`, which another run could not change either, or on a
route without known modes.

Added nothing is judged at `x`: whether the search there, from the jump's
modes, gave some unit a maximum the run did not hold (`_ctsem_merge_modes!`'s
`joined`). Not by whether a mode was new to the known modes: the modes a jump
sees are where Newton stopped at points off `x`, so a jump met again a step
later brings modes that differ from the last ones in their last digits and
are the same maxima. Judged so, the run on the SWB timescales model
(smoke_psm_gesis_orig, 300 people, juliaFit 331d72c6) took unit 206's jump as
new at every round, and each round formed the exact Hessian again (an hour at
eight threads) to step into the same jump of 0.375 nats. Nor by whether the
two sets differ: where the run holds a maximum the search misses, the run
goes on with what it held, and the round changes nothing. The modes still go
to the known modes and `found`, so the caller, which reads a jump's modes
against those, does not resume on them either.
"""
_ctsem_take_jump_modes!(::Any, x, named, found) = false
function _ctsem_take_jump_modes!(laplace::CTSEMLaplaceObjective, x::AbstractVector,
    named, found::CTSEMFoundModes)
    named === nothing && return false
    n0 = length(found.units)
    for j in eachindex(named.point_units)
        U = Int(named.point_units[j])
        U in named.units || continue
        _ctsem_known_add!(laplace, U, _laplace_known_column(named.point_values, j), found)
    end
    length(found.units) > n0 || return false
    # Unanchored, every evaluation searches, and a new known mode is a new
    # start for each of them.
    isempty(laplace.anchors) && return true
    return _ctsem_merge_modes!(laplace, collect(Float64, x), found).joined > 0
end

"""
    ctsem_laplace_clear_anchors!(objective)

Clears an optimisation's anchors (`_ctsem_anchor_start!`): R's `on.exit` for a
run an interrupt ended before `_ctsem_anchor_finish!` could.
"""
ctsem_laplace_clear_anchors!(::Any) = nothing
ctsem_laplace_clear_anchors!(laplace::CTSEMLaplaceObjective) =
    (laplace.anchors = Vector{Float64}[];
     laplace.alt_anchors = Vector{Vector{Float64}}[];
     laplace.block_anchors = Vector{CTSEMBlockMode}[];
     laplace.anchor_values = Vector{Float64}[]; nothing)

export ctsem_set_mode_anchors!, ctsem_laplace_clear_anchors!, ctsem_set_mode_sum!

# ------------------------------------------------------------- a fit's modes
#
# A run's value is the anchored objective: each unit's maxima followed from
# its modes at the last accepted point, searched again where the run stops
# and ends (`_ctsem_anchor_start!`), and the certification's Hessian is that
# function's. What reads the fit afterwards reads that function: each unit's
# Newton starts from the modes the run ended with, found at the estimate, and
# each maximum is followed from there to the point (`_laplace_follow_modes`),
# the anchors held and never moved. So the value is a function of the
# parameters given the fit: its Hessian's differencing points cannot land a
# unit on different maxima, and it is a density a sampler can target, which
# anchors moved by a chain's own history would not be wherever a unit has two
# maxima. It is also the cheapest: a gradient on the affect pilot, at draws a
# standard error from the estimate, 81-85 s held against 117-129 s searched
# from the origin (16 threads). Further out a search finds maxima the held
# modes miss and misses some they keep (5 to 25 nats either way at those
# draws). Neither is the integral, and combining them was dropped
# (2026-11-06): a maximum added beside the best, across a shallow valley,
# fades the best's weight in the mode sum, so the combination fell below the
# held value, at twice its cost. Where a unit's term depends on which maxima
# are found, Laplace is poor for it, and sampling the joint is the answer.

"""
    _ctsem_fit_modes(held, anchored)

A run's modes at its end, for the caller to keep with the fit: each unit's
anchored maxima there (`_ctsem_anchor_modes(...; known = false)`, taken before
the anchors are cleared) and any better ones the closing search found that the
run missed (`_ctsem_anchor_finish!`'s `missed_*`), as units and a NaN-padded
matrix of modes; `[0]` and `zeros(1, 1)` where the run anchored none.
"""
function _ctsem_fit_modes(held, anchored)
    units = Int[]
    cols = Vector{Float64}[]
    if held !== nothing
        for j in eachindex(held.units)
            push!(units, held.units[j])
            push!(cols, _laplace_known_column(held.values, j))
        end
    end
    if anchored !== nothing
        for (j, U) in enumerate(anchored.missed_units)
            U >= 1 || continue
            m = _laplace_known_column(anchored.missed_values, j)
            any(k -> units[k] == U && length(cols[k]) == length(m) &&
                _laplace_maxabsdiff(cols[k], m) < 1e-8, eachindex(units)) && continue
            push!(units, U)
            push!(cols, m)
        end
    end
    isempty(units) && return (units=[0], values=zeros(1, 1))
    values = fill(NaN, maximum(length, cols), length(units))
    for j in eachindex(cols)
        values[1:length(cols[j]), j] .= cols[j]
    end
    return (units=units, values=values)
end

# The anchors each hold on an objective replaced (`ctsem_laplace_hold_modes!`),
# innermost last: a release puts them back, so a stage inside another releases
# only its own hold.
const _LAPLACE_HOLDS = IdDict{Any,Vector{Any}}()
const _LAPLACE_HOLDS_LOCK = ReentrantLock()

"""
    ctsem_laplace_hold_modes!(objective, values, units, modes)

Holds a fit's modes on `objective` until `ctsem_laplace_release_modes!`: each
unit's first mode (column `j` of the NaN-padded `modes` a mode of unit
`units[j]`) its anchor and the rest the other maxima it follows, all found at
the free parameters `values`, the fit's estimate. Every evaluation then starts
the unit's Newton from them and follows each maximum from `values` to the
point (`_laplace_follow_modes`), and nothing moves them but a run, which sets
its own and clears them at its end. A mode whose length is not the unit's on
this objective -- the hybrid's and the layer's units differ -- is left out,
and a unit with none searches. Holds nest. Not where anchoring is off
(`ctsem_set_mode_anchors!(false)`, the oracle). Returns the units held.
"""
ctsem_laplace_hold_modes!(::Any, values, units, modes) = 0
function ctsem_laplace_hold_modes!(laplace::CTSEMLaplaceObjective,
    values::AbstractVector, units::AbstractVector, modes::AbstractMatrix)
    _LAPLACE_ANCHORS[] || return 0
    n = length(laplace.units.members)
    at = _laplace_extend(laplace, collect(Float64, values))
    M = Matrix{Float64}(modes)
    anchors = [Float64[] for _ in 1:n]
    alts = [Vector{Float64}[] for _ in 1:n]
    blockalts = [CTSEMBlockMode[] for _ in 1:n]
    for (j, U) in enumerate(units)
        (1 <= U <= n && j <= size(M, 2)) || continue
        m = _laplace_known_column(M, j)
        (length(m) == laplace.units.dims[U] && all(isfinite, m)) || continue
        if isempty(anchors[U])
            anchors[U] = m
            continue
        end
        # A nested unit's maximum that differs from its mode within one block's
        # subtree alone is that block's other maximum (`_laplace_block_expand`).
        blocks = laplace.units.blocks[U]
        e = length(blocks) > 1 ? _laplace_block_classify(blocks, anchors[U], m) : nothing
        e === nothing ? push!(alts[U], m) : push!(blockalts[U], e)
    end
    held = count(!isempty, anchors)
    held == 0 && return 0
    lock(_LAPLACE_HOLDS_LOCK) do
        push!(get!(() -> Any[], _LAPLACE_HOLDS, laplace),
            (laplace.anchors, laplace.alt_anchors, laplace.block_anchors,
                laplace.anchor_values))
    end
    laplace.anchors = anchors
    laplace.alt_anchors = alts
    laplace.block_anchors = blockalts
    laplace.anchor_values = [at for _ in 1:n]
    _laplace_forget_curvatures!(laplace)
    return held
end

"""
    ctsem_laplace_release_modes!(objective)

Releases the last hold `ctsem_laplace_hold_modes!` made, putting back the
anchors it replaced: the hold under it, or none. Returns the holds left.
"""
ctsem_laplace_release_modes!(::Any) = 0
function ctsem_laplace_release_modes!(laplace::CTSEMLaplaceObjective)
    left, under = lock(_LAPLACE_HOLDS_LOCK) do
        stack = get(_LAPLACE_HOLDS, laplace, Any[])
        popped = isempty(stack) ? nothing : pop!(stack)
        isempty(stack) && delete!(_LAPLACE_HOLDS, laplace)
        (length(stack), popped)
    end
    if under === nothing
        ctsem_laplace_clear_anchors!(laplace)
    else
        laplace.anchors, laplace.alt_anchors, laplace.block_anchors,
            laplace.anchor_values = under
    end
    return left
end

export ctsem_laplace_hold_modes!, ctsem_laplace_release_modes!

"""
    _laplace_probe_span(laplace, U, Ls, d)

An orthonormal basis, `d` by `n`, of the coordinates of unit `U`'s `u` along
which it can have a second maximum, or `nothing` where that is every
coordinate: the span of the loadings' rows for the effects that reach the
unit's data and are not the quadratic test's mean effects (`affine`).

The likelihood reads `u` only through the rows of the effects that reach the
data, so across their null space the unit is the prior's standard normal and
its mode is 0, on any model. On the affect pilot half the probe lines lay
there, the person's own intercepts cancelling a shared dimension on every item
they answered; an inactive coordinate (`CTSEMLaplaceUnits`) is the case of one
axis. And with the other effects fixed, the mean effects move every predicted
mean affinely and no covariance or gain, so the unit is concave in what their
rows add, with one maximum, and every maximum of the unit is that one at some
point of the span. Without pruning (`ctsem_set_laplace_prune!`) every effect
counts as reaching, which makes it the oracle for this as for the inert skip.

Each level's rows are taken alone, so a parameter that several levels move
adds a row per level: their span holds the summed rows', and is no smaller.
"""
function _laplace_probe_span(laplace::CTSEMLaplaceObjective, U::Integer,
    Ls::Vector{Matrix{Float64}}, d::Integer)
    cols = _laplace_probe_span_blocks(laplace, U, Ls)
    cols === nothing && return nothing
    blocks = laplace.units.blocks[U]
    n = sum(size(c, 2) for c in cols; init=0)
    Q = _laplace_scratch_matrix!(laplace, Float64, d, n, :probe_span)
    fill!(Q, 0.0)
    c = 0
    @inbounds for (t, V) in enumerate(cols)
        o = blocks[t].offset
        for j in axes(V, 2)
            c += 1
            for i in axes(V, 1)
                Q[o + i, c] = V[i, j]
            end
        end
    end
    return Q
end

"""
    _laplace_probe_span_blocks(laplace, U, Ls)

`_laplace_probe_span`'s basis a block at a time, as each block's own
orthonormal columns (`size` by `n_b`, largest eigenvalue first), or `nothing`
where the span is every coordinate. A row of the loadings adds only to the
block its level holds at its member's offset, so the basis is block diagonal,
and a nested unit's search reads it so (`_laplace_probe_nested`): laid out
densely, a study of thousands of persons was a matrix of its width by its
persons' columns.
"""
function _laplace_probe_span_blocks(laplace::CTSEMLaplaceObjective, U::Integer,
    Ls::Vector{Matrix{Float64}})
    affine = laplace.affine
    inert = laplace.inert
    prune = _LAPLACE_PRUNE[] && !isempty(inert)
    (isempty(affine) && !prune) && return nothing
    spec = laplace.spec
    units = laplace.units
    blocks = units.blocks[U]
    # A row adds only to the block its level holds at its member's offset, so
    # the loadings' Gram matrix is block diagonal over the unit's blocks and is
    # decomposed a block at a time. Made dense, a study of thousands of persons
    # took its width cubed, hours, at every search.
    blockat = Dict{Int,Int}(b.offset => t for (t, b) in enumerate(blocks))
    G = Matrix{Float64}[zeros(Float64, b.size, b.size) for b in blocks]
    left = 0
    @inbounds for (m, i) in enumerate(units.members[U])
        offsets = units.offsets[U][m]
        for l in eachindex(spec.levels)
            level = spec.levels[l]
            k = nrandomeffects(level)
            r = nlatent(level)
            (k == 0 || r == 0) && continue
            Gb = G[blockat[offsets[l]]]
            L = Ls[l]
            g = level.group[i]
            for p in 1:k
                if (!isempty(affine) && affine[l][p]) || (prune && insorted(p, inert[l][g]))
                    left += 1
                    continue
                end
                for b in 1:r
                    lb = L[p, b]
                    iszero(lb) && continue
                    for a in 1:r
                        Gb[a, b] += L[p, a] * lb
                    end
                end
            end
        end
        # The member's missing TI values, each its own row: `sigma` on its
        # coordinate, after the subject level's in that block. One whose
        # predictor enters means affinely is a mean effect of the test.
        for t in 1:_laplace_nti(offsets)
            if offsets.ti_affine[t]
                left += 1
                continue
            end
            Gb = G[blockat[offsets[1]]]
            a = offsets.ti_start - offsets[1] + t
            Gb[a, a] += offsets.ti_sigma[t]^2
        end
    end
    # Every row reaches and moves a nonlinear effect: the loadings span every
    # coordinate, and the probes are as before.
    left == 0 && return nothing
    # Each block's eigenpairs, largest first within it: rows whose loadings
    # are roundoff of the largest over the unit add nothing a probe could
    # reach.
    vals = Vector{Vector{Float64}}(undef, length(blocks))
    vecs = Vector{Matrix{Float64}}(undef, length(blocks))
    biggest = 0.0
    for (t, Gb) in enumerate(G)
        if iszero(maximum(abs, Gb; init=0.0))
            vals[t] = Float64[]
            vecs[t] = zeros(Float64, size(Gb, 1), 0)
            continue
        end
        Et = _ctsem_symeig(Gb)
        vals[t] = collect(Float64, Et.values)
        vecs[t] = Matrix{Float64}(Et.vectors)
        biggest = max(biggest, maximum(vals[t]))
    end
    cols = Vector{Matrix{Float64}}(undef, length(blocks))
    n = 0
    cut = 1e-12 * biggest
    for t in eachindex(blocks)
        v = vals[t]
        keep = biggest > 0 ? Int[j for j in length(v):-1:1 if v[j] > cut] : Int[]
        cols[t] = vecs[t][:, keep]
        n += length(keep)
    end
    n == laplace.units.dims[U] && return nothing
    return cols
end

"""`maximum(abs, a .- b)` without the difference vector."""
function _laplace_maxabsdiff(a::AbstractVector, b::AbstractVector)
    m = 0.0
    @inbounds for i in eachindex(a, b)
        m = max(m, abs(a[i] - b[i]))
    end
    return m
end

"""
    _laplace_modes_separated(laplace, U, values, Ls, aws, a, b)

Whether two of unit `U`'s Newton end points are separate maxima of `g_U`: it
dips below the lower of the two somewhere on the segment between them (seven
interior points), or cannot be evaluated there. Otherwise the lower is a point
on the higher's slope. See `_laplace_probe_modes`.

Any dip, however shallow: a shoulder -- a maximum a valley of hundredths of a
nat parts from a higher one -- has a soft curvature, and its larger term is
the better one. On a bench model (gD3) two units of two effects had shoulders
0.009 and 0.02 nats deep, and against each unit's integral on a grid the
shoulder's term was 0.007 and 0.46 off, the higher maximum's 0.54 and 0.61.
A depth threshold would choose the higher maximum there. What does go wrong
with shoulders is the search: from the higher maximum no probe reached
either, so which term a unit got depended on which maximum Newton reached
first, and the SR1 and exact solves reached different ones.
"""
function _laplace_modes_separated(laplace::CTSEMLaplaceObjective, U::Integer,
    values::AbstractVector{Float64}, Ls::Vector{Matrix{Float64}}, aws, a, b)
    lower = min(a.value, b.value)
    margin = 1e-8 * (1 + abs(lower))
    point = _laplace_scratch_vector!(laplace, Float64, length(a.u), :sep_point)
    grad = _laplace_scratch_vector!(laplace, Float64, length(a.u), :sep_grad)
    for k in 1:7
        t = k / 8
        point .= a.u .+ t .* (b.u .- a.u)
        g = _laplace_unit_objective_gradient(laplace, U, values, Ls, point, aws,
            grad).value
        (isfinite(g) && g >= lower - margin) || return true
    end
    return false
end

"""
    _laplace_dual_unit_mode(laplace, U, values, Ls, uhat, curvature, aws)

The unit's inner mode as a function of the outer parameters, to first order.

One Newton step from the converged primal mode, taken with dual parameters.
The inner gradient's *primal* part is zero there, so the step's primal part is
zero and its dual part is exactly `-H^-1 dg/dtheta`: the implicit function
theorem, without forming that cross-derivative explicitly. Using the primal
`curvature` for the solve rather than a dual one is not an approximation for
the same reason -- any dual part of the inverse would multiply a zero primal
gradient.
"""
function _laplace_dual_unit_mode(laplace::CTSEMLaplaceObjective, U::Integer,
    values::AbstractVector{T}, Ls::Vector{<:AbstractMatrix},
    uhat::Vector{Float64}, curvature, aws) where {T}
    isempty(uhat) && return Vector{T}(undef, 0)
    u0 = convert(Vector{T}, uhat)
    inner = _laplace_unit_objective_gradient(laplace, U, values, Ls, u0, aws)
    factors, coupling = curvature
    return u0 .+ _laplace_block_solve(factors, coupling, laplace.units.blocks[U],
        inner.gradient)
end

"""
Whether the approximating Gaussian may claim more volume than the prior.

On by default. `ctsem_set_prior_floor!(false)` restores the unfloored Laplace,
which is what the measurements comparing the two are made against.
"""
const _LAPLACE_PRIOR_FLOOR = Ref(true)

"""
    ctsem_set_prior_floor!(on)

Turn the prior floor on `_laplace_prior_floor_logdet` describes on or off.
Returns the previous setting.
"""
function ctsem_set_prior_floor!(on::Bool)
    previous = _LAPLACE_PRIOR_FLOOR[]
    _LAPLACE_PRIOR_FLOOR[] = on
    return previous
end
export ctsem_set_prior_floor!

"""
    _laplace_prior_floor_logdet(logdetM)

`logdet(M)` floored at zero: the approximating Gaussian may not claim more
volume than the prior it is approximating.

# Why the unfloored term is unbounded

In the standardised metric `u ~ N(0, I)` and `g_U(u) = log L_U(u) - u'u/2`, so

    integral exp(g_U) du = (2pi)^(d/2) E_{u~N(0,I)}[L_U(u)] <= (2pi)^(d/2) sup_u L_U(u)

For fixed data `L_U` is bounded in `u`, so the *exact* term is finite always.
The Laplace term is not: it is `g_U(uhat) - logdet(M)/2` with
`M = -d2 log L/du du + I`, and `-logdet(M)/2 -> +inf` as an eigenvalue of `M`
goes to zero. So the surrogate diverges where the truth does not, and an
optimiser maximising it is not solving a well posed problem -- measured on a
25-subject model with a random `-log1p_exp(-param)` drift: one unit's smallest
eigenvalue at 2.6e-6 against 664 for its largest, a term 3.1 nats above every
neighbour within 1e-7 of theta, an outer gradient of 1.7e10 that is the true
derivative of a diverging quantity, and an estimate 26.7 nats *above* the
honest optimum. See `CT-SEM/review/LAPLACE-singular-unit-curvature-2026-09-22.md`.

# Why zero is the floor, and not a tuned constant

The mass the approximation claims is `L(uhat) exp(-uhat'uhat/2) (2pi)^(d/2) /
sqrt(det M)`, and the bound above caps the truth at `sup L (2pi)^(d/2)`. Since
`L(uhat) <= sup L` and `exp(-uhat'uhat/2) <= 1`, requiring `det M >= 1` is
sufficient for the approximation to respect that cap. `det M >= 1` is
`logdet M >= 0`, which is this.

The floor therefore has a meaning rather than a calibration. `M >= I` is
exactly "the likelihood is concave in `u`", because the `I` is the prior's own
curvature, and it implies `det M >= 1` -- so where the likelihood is concave,
every well behaved unit, this floor is inactive and nothing changes.

The converse does not hold. `logdet M >= 0` is a statement about the product of
the eigenvalues, so with `d > 1` one eigenvalue can go to zero while the others
keep the total positive: the floor then does not engage, and that direction
still contributes `-log(lambda_small)/2`. What this bounds is the divergence --
the term can no longer exceed `g_U(uhat)` -- not the credit a unit collects by
letting one direction go convex. And an optimiser can climb to the edge of the
floor: on the same model with six observations per subject, converged fits
leave units at eigenvalues like (8.5e-4, 14.9, 79.0), `logdet = -2.5e-10`, each
2.2 to 3.1 nats above its exact integral. `ctsem_laplace_conditioning` reports
such units, and the `:quadrature` floor (`ctsem_set_soft_directions!`) scores them by
quadrature along the soft direction instead. See
`CT-SEM/review/LAPLACE-eigenwise-floor-2026-09-23.md`.

Measured on the model above: at the honest optimum the smallest eigenvalue over
all 25 units is 1.122 and no unit is floored; at the spurious one seven units
are below 0.5 and one is at 2.6e-6.

# What it does not claim

Not that the floored term is closer to the truth, and not that it is a bound on
it -- only that it obeys the same upper bound the exact integral does, so it
cannot diverge, and that where it binds the reported term is a bound rather
than the Laplace value. `ctsem_laplace_check` measures the remaining gap to
the integral, which is the question "how good is this approximation" and is not
this function's to answer.

`max` rather than a smoothed one: the term is `C0` at the crossing, with a kink
where a line search is no worse off than at any other kink, against a jump of
several nats where it is not floored. A smooth blend would need a width, which
is the calibration this avoids.
"""
@inline function _laplace_prior_floor_logdet(logdetM::T) where {T}
    _LAPLACE_PRIOR_FLOOR[] || return logdetM
    return max(logdetM, zero(T))
end

"""
Largest unit dimension `_laplace_min_eigenvalue` decomposes densely for the
reports; a wider unit's smallest eigenvalue is found by bisection on the
inertia instead, since a dense eigendecomposition of a block-sparse curvature
is `O(d^3)` and fills in what the block elimination keeps sparse. The same
number either way, to the bisection's tolerance. The soft-direction quadrature
reads no cap: it takes block factorizations at any width
(`_laplace_soft_quadrature_factored`).
"""
const _LAPLACE_EIGEN_MAXDIM = Ref(64)

"""
    ctsem_set_soft_directions!(laplace, rule; lo, hi)

How this objective scores a unit whose curvature has a direction softer than
the prior's, where plain Laplace would credit it more width than the
integrand has. `:logdet_floor`, the engine's default, floors each unit's
`logdet(M)` at zero (`_laplace_prior_floor_logdet`). `:quadrature`, R's
default, scores a unit whose inner curvature has an eigenvalue below `hi` by
the soft-direction quadrature, blending into plain Laplace between `lo` and
`hi` (defaults 0.2 and 0.7; see `_laplace_soft_quadrature_term`), and handing
off to the Laplace term with its eigenvalues floored as the rule's nodes floor
them as the relative gap between its two smallest eigenvalues closes from
`pair_hi` to `pair_lo` (defaults 0.2 and 0.05; `_laplace_soft_pair_weight`).

The rule belongs to the objective, not to the session, so fitting one model
under `:quadrature` changes nothing about how any other objective evaluates.
From R it is set when the objective is built, from the
`laplace_soft_directions` entry of `optimcontrol`, and travels on the fit's
specification, so every post-fit route that rebuilds the objective evaluates
under the rule the fit used. Returns the previous setting as
`(soft_directions, lo, hi, pair_lo, pair_hi)`.
"""
function ctsem_set_soft_directions!(laplace::CTSEMLaplaceObjective, rule;
    lo::Real=laplace.soft_blend_lo, hi::Real=laplace.soft_blend_hi,
    pair_lo::Real=laplace.soft_pair_lo, pair_hi::Real=laplace.soft_pair_hi)
    f = Symbol(rule)
    f in (:logdet_floor, :quadrature) ||
        throw(ArgumentError("soft_directions must be :quadrature or :logdet_floor"))
    0 < lo < hi || throw(ArgumentError("the gate needs 0 < lo < hi"))
    0 <= pair_lo < pair_hi || throw(ArgumentError("the pair hand-off needs 0 <= lo < hi"))
    previous = (soft_directions=laplace.soft_directions, lo=laplace.soft_blend_lo,
        hi=laplace.soft_blend_hi, pair_lo=laplace.soft_pair_lo,
        pair_hi=laplace.soft_pair_hi)
    laplace.soft_directions = f
    laplace.soft_blend_lo = Float64(lo)
    laplace.soft_blend_hi = Float64(hi)
    laplace.soft_pair_lo = Float64(pair_lo)
    laplace.soft_pair_hi = Float64(pair_hi)
    return previous
end
export ctsem_set_soft_directions!

@inline _laplace_deepvalue(x::Real) = x
@inline _laplace_deepvalue(x::ForwardDiff.Dual) =
    _laplace_deepvalue(ForwardDiff.value(x))

"""
    _laplace_exceeds_identity(M, blocks, shift = 1)

Whether `M - shift I` is positive definite, i.e. every eigenvalue of `M`
exceeds `shift`; at one, the log likelihood is strictly concave in `u` at the
mode. One more block elimination with `M`'s own sparsity, so it costs what the
factorization already did and fills in nothing. A `false` is conservative --
the factorization also refuses a nearly singular `M - shift I` -- and the
callers (the soft-direction quadrature's eigenvalue test, `ctsem_laplace_conditioning`) then decompose
the unit, which gives the exact answer there.
"""
function _laplace_exceeds_identity(M::CTSEMBlockMatrix{T},
    blocks::Vector{CTSEMLaplaceBlock}, shift::Real=1.0;
    shifted::Union{Nothing,CTSEMBlockMatrix{T}}=nothing,
    store::Union{Nothing,_LaplaceFactorStore{T}}=nothing) where {T}
    # `shifted` and `store`: a caller's storage for the shifted copy and its
    # factorization, neither of which outlives this call -- the soft-direction quadrature's
    # gate passes the slot's, once per unit per evaluation.
    if shifted === nothing
        shifted = CTSEMBlockMatrix{T}([copy(d) for d in M.diag],
            [[copy(c) for c in row] for row in M.coupling])
    else
        for b in eachindex(M.diag)
            copyto!(shifted.diag[b], M.diag[b])
            for t in eachindex(M.coupling[b])
                copyto!(shifted.coupling[b][t], M.coupling[b][t])
            end
        end
    end
    for d in shifted.diag
        for i in axes(d, 1); d[i, i] -= shift; end
    end
    ok, _, _, _ = _laplace_block_factor(shifted, blocks; store=store)
    return ok
end

"""
    _laplace_block_ldl(M, blocks, shift)

`M - shift I` eliminated as `_laplace_block_factor` eliminates it, innermost
block first, each pivot decomposed (`_ctsem_symeig`) rather than
Cholesky-factored, so an indefinite matrix factors too: `(pivots, coupling,
logabsdet, negative)`, `pivots[b]` the eigenpairs of block `b`'s eliminated
pivot, `coupling` the couplings as the elimination used them, `negative` how
many eigenvalues of `M` lie below `shift`. The elimination is a congruence with
a block unit-triangular matrix, so by Sylvester's law of inertia `M - shift I`
and its block diagonal of pivots have the same inertia. `nothing` where a pivot
is singular to working precision -- `shift` is an eigenvalue there.
"""
function _laplace_block_ldl(M::CTSEMBlockMatrix{Float64},
    blocks::Vector{CTSEMLaplaceBlock}, shift::Real)
    nb = length(blocks)
    diag = [Matrix{Float64}(d) for d in M.diag]
    for d in diag
        for i in axes(d, 1); d[i, i] -= shift; end
    end
    coupling = [[Matrix{Float64}(c) for c in row] for row in M.coupling]
    pivots = Vector{NamedTuple{(:values, :vectors),Tuple{Vector{Float64},Matrix{Float64}}}}(
        undef, nb)
    negative = 0
    logabsdet = 0.0
    for b in 1:nb
        E = _ctsem_symeig(diag[b])
        scale = max(maximum(abs, E.values; init=0.0), 1.0)
        any(v -> abs(v) <= 1e-13 * scale, E.values) && return nothing
        negative += Base.count(<(0.0), E.values)
        for v in E.values
            logabsdet += log(abs(v))
        end
        pivots[b] = (values=E.values, vectors=E.vectors)
        ancestors = blocks[b].ancestors
        isempty(ancestors) && continue
        Dinv = E.vectors * Diagonal(1 ./ E.values) * transpose(E.vectors)
        W = [Dinv * coupling[b][t] for t in eachindex(ancestors)]
        for t in eachindex(ancestors)
            a = ancestors[t]
            diag[a] .-= _laplace_symmetrise(transpose(coupling[b][t]) * W[t])
            for s in eachindex(ancestors)
                s == t && continue
                slot = findfirst(==(ancestors[s]), blocks[a].ancestors)
                slot === nothing && continue
                coupling[a][slot] .-= transpose(coupling[b][t]) * W[s]
            end
        end
    end
    return (pivots=pivots, coupling=coupling, logabsdet=logabsdet, negative=negative)
end

"""`(M - shift I)^-1 b` from `_laplace_block_ldl`'s factorization `F`: the block
solve's forward and back substitution (`_laplace_block_solve`), each pivot
inverted through its eigenpairs."""
function _laplace_block_ldl_solve(F, blocks::Vector{CTSEMLaplaceBlock}, rhs::AbstractVector)
    nb = length(blocks)
    y = [Vector{Float64}(rhs[(blocks[b].offset + 1):(blocks[b].offset + blocks[b].size)])
        for b in 1:nb]
    for b in 1:nb
        ancestors = blocks[b].ancestors
        isempty(ancestors) && continue
        w = _laplace_ldl_pivot_solve(F.pivots[b], y[b])
        for (t, a) in enumerate(ancestors)
            y[a] .-= transpose(F.coupling[b][t]) * w
        end
    end
    x = [zeros(Float64, blocks[b].size) for b in 1:nb]
    for b in nb:-1:1
        acc = copy(y[b])
        for (t, a) in enumerate(blocks[b].ancestors)
            acc .-= F.coupling[b][t] * x[a]
        end
        x[b] = _laplace_ldl_pivot_solve(F.pivots[b], acc)
    end
    return _laplace_block_gather(x, blocks, Float64)
end

"""A pivot's inverse applied to `x`, through its eigenpairs."""
_laplace_ldl_pivot_solve(P, x::AbstractVector) =
    P.vectors * ((transpose(P.vectors) * x) ./ P.values)

"""
A pivot of `_laplace_block_ldl` by its eigenpairs, which solves (`\\`) and
inverts (`inv`) as a Cholesky pivot of `_laplace_block_factor` does, so the
block solve and selected inverse (`_laplace_block_solve`,
`_laplace_selected_inverse`) take an indefinite elimination as they take a
definite one.
"""
struct _LDLPivot
    values::Vector{Float64}
    vectors::Matrix{Float64}
end
Base.:\(P::_LDLPivot, x::AbstractVector) = _laplace_ldl_pivot_solve(P, x)
Base.:\(P::_LDLPivot, X::AbstractMatrix) =
    P.vectors * ((transpose(P.vectors) * X) ./ P.values)
Base.inv(P::_LDLPivot) = P.vectors * Diagonal(1 ./ P.values) * transpose(P.vectors)

"""
    _soft_node_factor(Mb, blocks)

A soft-direction node's curvature factored for the rule's bordered algebra
(`_laplace_soft_quadrature_factored`): by Cholesky where it is positive definite
(`_soft_shifted_factor`), and otherwise by its indefinite elimination
(`_laplace_block_ldl`) with `_LDLPivot`s, `logdet` then `log |det Mb|`. A node
lies along the soft direction, and `Mb` can turn indefinite along it while its
complement, all the rule reads, stays positive. `nothing` where `Mb` is
singular to working precision.
"""
function _soft_node_factor(Mb::CTSEMBlockMatrix{Float64}, blocks::Vector{CTSEMLaplaceBlock})
    F = _soft_shifted_factor(Mb, blocks, 0.0)
    F === nothing || return F
    Fl = _laplace_block_ldl(Mb, blocks, 0.0)
    Fl === nothing && return nothing
    return (logdet=Fl.logabsdet, factors=[_LDLPivot(p.values, p.vectors) for p in Fl.pivots],
        coupling=Fl.coupling)
end

"""
    _laplace_count_below(M, blocks, shift)

How many eigenvalues of `M` lie below `shift`: the inertia of `M - shift I`
from its block elimination (`_laplace_block_ldl`). `nothing` when a pivot is
singular to working precision -- `shift` is an eigenvalue there, and the caller
treats it as one.
"""
function _laplace_count_below(M::CTSEMBlockMatrix{Float64},
    blocks::Vector{CTSEMLaplaceBlock}, shift::Real)
    F = _laplace_block_ldl(M, blocks, shift)
    return F === nothing ? nothing : F.negative
end

"""Relative precision of the smallest eigenvalue the reports give
(`_laplace_min_eigenvalue`), and how far above one a unit's curvature must
stay for them to report every eigenvalue above one
(`_laplace_report_min_eigenvalue`)."""
const _LAPLACE_EIGEN_RTOL = 1e-4

"""
    _laplace_report_min_eigenvalue(M, blocks, d)

The smallest eigenvalue of a unit's curvature as the reports give it: `Inf`
where every eigenvalue exceeds `1 - _LAPLACE_EIGEN_RTOL`, which the block
elimination of the shifted curvature tells without finding any, else
`_laplace_min_eigenvalue`. A direction no data inform has an eigenvalue of
exactly one (the prior's), and whether an elimination at a shift of exactly one
calls it below is rounding: the dense route then reported it as 1 + 2e-16 and
the bisection as 0.99996, below one, and the fit's print counted it.
"""
function _laplace_report_min_eigenvalue(M::CTSEMBlockMatrix{Float64},
    blocks::Vector{CTSEMLaplaceBlock}, d::Integer)
    _laplace_exceeds_identity(M, blocks, 1 - _LAPLACE_EIGEN_RTOL) && return Inf
    return _laplace_min_eigenvalue(M, blocks, d)
end

"""
    _laplace_min_eigenvalue(M, blocks, d; rtol)

The smallest eigenvalue of a unit's curvature, for the reports. A unit up to
`_LAPLACE_EIGEN_MAXDIM` wide is decomposed densely by `_ctsem_symeig`; a wider
one by bisection on `_laplace_count_below`, which needs only block eliminations
-- no fill-in, `O(sum_b k_b^3)` each, every width -- to relative precision
`rtol`. The bisection halves from 1 until no eigenvalue lies below (doubling
downwards first if one is negative), then narrows geometrically.

Wide units used to be reported as `NaN`, which the fit's print counts as below
the prior's but never as near-singular: on the SNSF pilot a study unit of 93
coordinates reached an eigenvalue of 2.5e-4 while the print said nothing
(`CT-SEM/review/LAPLACE-nested-spike-2026-10-02.md`).
"""
function _laplace_min_eigenvalue(M::CTSEMBlockMatrix{Float64},
    blocks::Vector{CTSEMLaplaceBlock}, d::Integer; rtol::Real=_LAPLACE_EIGEN_RTOL)
    d == 0 && return Inf
    d <= _LAPLACE_EIGEN_MAXDIM[] &&
        return _ctsem_symeig(_laplace_block_dense(M, blocks, d)).values[1]
    below(s) = (c = _laplace_count_below(M, blocks, s); c === nothing || c > 0)
    hi = 1.0
    below(hi) || return Inf
    lo = 0.0
    if below(0.0)
        # An eigenvalue at or below zero: walk down until none is below.
        step = 1.0
        lo = -step
        while below(lo)
            hi = lo
            step *= 2
            lo = -step
            step > 1e12 && return -Inf
        end
    else
        # Halve until nothing is below, so a tiny positive eigenvalue is
        # bracketed in relative terms before the geometric narrowing.
        s = hi / 2
        while below(s)
            hi = s
            s /= 2
            s < 1e-14 && return s
        end
        lo = s
    end
    for _ in 1:200
        (hi - lo) <= rtol * max(abs(hi), abs(lo)) && break
        mid = (lo > 0 && hi > 0) ? sqrt(lo * hi) : (lo + hi) / 2
        below(mid) ? (hi = mid) : (lo = mid)
    end
    return (lo + hi) / 2
end

################################################################################
# The soft-direction quadrature, with an exact gradient
################################################################################
#
# `soft_directions = :quadrature` on the objective (`ctsem_set_soft_directions!`,
# or from R `optimcontrol$laplace_soft_directions = 'quadrature'`). A unit whose inner curvature `M` has
# every eigenvalue above `hi` keeps the plain Laplace term, unfloored, and pays
# one extra block elimination (`M - hi I`) to be told so -- its eigenvalues
# bound the term, and flooring it put a corner at logdet 0 that fits climbed to
# and stalled on (see `_laplace_soft_quadrature_term`). A unit below it gets
#
#     T = T_lap + w(lambda_1) (T_soft - T_lap)
#
# with `w` a C1 smoothstep from one below `lo` to zero at `hi`, and `T_soft` a
# 3-point Gauss-Hermite rule along the smallest eigenvector `v_1` at the
# prior's scale, the other coordinates moved at each node by one Newton step
# with that node's own conditional curvature (each eigenvalue floored at 0.25,
# `_laplace_soft_node_curvature_floor`) and integrated by Laplace there.
# Measured against an exact reference on 16 weak-data configs:
# mean |error| 0.03 to 0.06 per eigenvalue class, where the total floor is off
# by +2.7 on near-singular units; see
# `CT-SEM/review/LAPLACE-eigenwise-floor-2026-09-23.md`, third to fifth addenda.
#
# The gradient of a flagged unit is a reverse pass by hand
# (soft_quadrature_adjoint.jl). Its oracle is ForwardDiff over that unit's term
# alone, with the inner mode's first derivative from `_laplace_dual_unit_mode`
# (the implicit function theorem, exactly as the nested oracle has it) and the
# eigen-quantities differentiated to first order from the primal decomposition:
# eigenvalues as `v' dM v`, the soft eigenvector by the standard perturbation
# sum, and each node's floored curvature by the Daleckii-Krein divided
# differences, which stay finite across a near-degenerate pair. The cost is
# confined to flagged units: every other unit goes through the seeded assembly
# unchanged, and above the gate the gradient is the unfloored Laplace one,
# which is `:logdet_floor`'s wherever `logdet(M) >= 0`.
#
# Scope. Every width, multilevel units whole: by block factorizations where the
# nodes' floor is the identity, densely where it binds (see "by block
# factorizations" below). As the two smallest eigenvalues close, relative to
# the second, the rule hands off to the Laplace term with every eigenvalue
# floored as the nodes floor them (`_laplace_soft_pair_weight`): the soft
# direction is not defined at a tie, and near one it turns as fast as one over
# the gap. On the weak-data study the smallest gap was 0.24, above the hand-off.
#
# Provenance of the constants, as Appendix B of
# `CT-SEM/review/OPTIM-consolidation-plan-2026-09-25.md` sorts them. The band
# (`lo = 0.2`, `hi = 0.7`) and its C1 hand-off, and the rule itself (3 nodes,
# one Newton step for the complement at each), are measured rather than
# derived, and they move where a fit ends. They were set on the weak-data
# families A, B and C -- 40 subjects, a random drift beside random T0MEANS and
# CINT (A), a random diffusion (B), a random measurement error (C) -- against
# the exact per-unit reference (`LAPLACE-eigenwise-floor-2026-09-23.md`,
# `LAPLACE-gated-gaps-2026-09-24.md` section 1). Categorical indicators
# (family D) and nested units (family N) were only checked afterwards, and
# the constants were not refitted there. The pair hand-off's band (relative
# gaps 0.05 to 0.2) is set to leave every weak-data unit as it was and take the
# unit that stalled the SWB timescales fit (relative gap 0.03) off the
# one-direction rule.


"""
    _laplace_eig_first_order(A)

Eigenvalues and eigenvectors of a symmetric matrix, exact to first order in
the dual parts of `A`: the decomposition of the primal part, then
`dlambda_i = v_i' dA v_i` and `dv_i = sum_{k != i} v_k (v_k' dA v_i) /
(lambda_i - lambda_k)`. For a `Float64` matrix this is `_ctsem_symeig`.

Two equal eigenvalues have no term in each other's sum. In their plane the
primal decomposition is any basis, so only what every basis gives alike has a
derivative there, and that needs none of the term: a softest pair at a tie is
handed to the floored Laplace term (`_laplace_soft_pair_weight`), and in a
plane only the prior informs, eigenvalue 1, the integrand is the prior's along
every direction. Divided, a tangent of value zero over a gap of zero made the
eigenvector's value NaN, and the term's with it: forward mode over a nested
unit whose study and persons share an effect, which has such a plane
(`_laplace_nested_gradient`, the tests' oracle), was NaN in every entry
wherever the two eigenvalues came out equal to the last bit.
"""
function _laplace_eig_first_order(A::AbstractMatrix{T}) where {T}
    n = size(A, 1)
    A0 = [Float64(_laplace_deepvalue(A[i, j])) for i in 1:n, j in 1:n]
    E = _ctsem_symeig(A0)
    T === Float64 && return (values=E.values, vectors=E.vectors, primal=E)
    D = A .- A0
    V = E.vectors
    Dt = transpose(V) * D * V
    values = [E.values[i] + Dt[i, i] for i in 1:n]
    vectors = Matrix{T}(undef, n, n)
    for i in 1:n
        col = convert(Vector{T}, V[:, i])
        for k in 1:n
            k == i && continue
            gap = E.values[i] - E.values[k]
            iszero(gap) && continue
            col = col .+ V[:, k] .* (Dt[k, i] / gap)
        end
        vectors[:, i] = col
    end
    return (values=values, vectors=vectors, primal=E)
end

"""
The curvature floor at the soft-direction nodes. Where a unit's curvature has
a soft direction, the soft-direction quadrature integrates along it at three nodes and treats
the other directions at each node by Laplace, from their curvature there
(`_laplace_soft_quadrature_term`). Away from the mode that curvature can turn
indefinite, so each of its eigenvalues is held at this floor or above: the
Newton step and log determinant at the node stay defined, and no direction
claims more than 0.69 nats of width beyond the prior's. Unfloored, four of
1280 September weak-data units read +10 nats.

Floored at 1, the prior's curvature, as it was to juliaFit b10b33d0, it sat
where a weakly identified direction's eigenvalues gather, so the term had a
concave corner wherever one crossed it: on the affect pilot (v3_sub40ns,
iteration 1357) one unit's slopes either side of the point were 3.86 and
4.95, and L-BFGS crept there six hours. At 0.25 it binds rarely, and on 640
rebuilt weak-data units moved no eigenvalue class's mean error by 0.001
(`CT-SEM/review/LAPLACE-gated-corner-2026-10-31.md`).
"""
const _LAPLACE_SOFT_NODE_CURVATURE_FLOOR = 0.25

"""The half-width of the soft-direction nodes' curvature floor's blend, as a
share of the floor: `max(x, c)` made C2 across [c (1 - w), c (1 + w)]."""
const _LAPLACE_SOFT_NODE_CURVATURE_BLEND = 0.2

# One eigenvalue of a soft-direction node's curvature, floored: `max(x, c)`,
# `c` the floor, made C2 across the blend, its slope a cubic smoothstep there
# and its value at most 0.19 c w above the corner's.
@inline function _laplace_soft_node_curvature_floor(x::Float64)
    c, w = _LAPLACE_SOFT_NODE_CURVATURE_FLOOR, _LAPLACE_SOFT_NODE_CURVATURE_BLEND
    x <= c * (1 - w) && return c
    x >= c * (1 + w) && return x
    s = (x - c * (1 - w)) / (2 * c * w)
    return c * (1 + 2 * w * (s^3 - s^4 / 2))
end
@inline function _laplace_soft_node_curvature_floor_slope(x::Float64)
    c, w = _LAPLACE_SOFT_NODE_CURVATURE_FLOOR, _LAPLACE_SOFT_NODE_CURVATURE_BLEND
    x <= c * (1 - w) && return 0.0
    x >= c * (1 + w) && return 1.0
    s = (x - c * (1 - w)) / (2 * c * w)
    return s^2 * (3 - 2s)
end

"""
    _laplace_soft_node_floored_curvature(B)

A soft-direction node's curvature `B` with each eigenvalue floored
(`_laplace_soft_node_curvature_floor`): `V f(Lambda) V'`, exact to first order
in its dual parts by Daleckii-Krein. In the primal eigenbasis the
derivative's `(i, j)` entry is `(f(l_i) - f(l_j)) / (l_i - l_j)` times
`(V' dB V)_ij`, with `f'` on the diagonal and wherever the pair coincides. No
division by a small gap.
"""
function _laplace_soft_node_floored_curvature(B::AbstractMatrix{T}) where {T}
    n = size(B, 1)
    B0 = [Float64(_laplace_deepvalue(B[i, j])) for i in 1:n, j in 1:n]
    E = _ctsem_symeig(B0)
    V = E.vectors
    l = E.values
    f = _laplace_soft_node_curvature_floor
    fp = _laplace_soft_node_curvature_floor_slope
    Dt = transpose(V) * (B .- B0) * V
    C = Matrix{T}(undef, n, n)
    @inbounds for j in 1:n, i in 1:n
        coef = (i == j || abs(l[i] - l[j]) <= 1e-12 * max(1.0, abs(l[i]))) ?
            fp(l[i]) : (f(l[i]) - f(l[j])) / (l[i] - l[j])
        C[i, j] = coef * Dt[i, j] + (i == j ? f(l[i]) : 0.0)
    end
    return V * C * transpose(V)
end

"""
The most a soft-direction node's Newton step is allowed to lose, in nats.
At a node off the mode the rule takes one Newton step on the complement's
floored curvature towards its conditional mode
(`_laplace_soft_quadrature_term`). Where that curvature is indefinite, the floor
makes the step long, and it can land far below the node or where the filter
cannot be evaluated. The conditional maximum is at least the node's own value,
so a step that loses is taken back: the node's value after it is
`_laplace_soft_node_stepped`.

At GitHub #87's data start the complement of one unit's node had eigenvalues
-5.91 and -1.06. Its step was 17.9 prior sds long and reached effects 14.6
prior sds out, where the filter was NaN, so the objective could not be
evaluated there. Every shorter step lost too: 33 nats at length one. Other
units' steps, 35 to 529 sds long, lost hundreds of nats to millions
(`CT-SEM/scripts/gh87/soft_node_probe.jl`).
"""
const _LAPLACE_SOFT_NODE_STEP_LOSS = 0.5

"""
    _laplace_soft_node_outside(h)

Whether a soft-direction node lies where the unit cannot be evaluated: outside
the model's support, so the integrand has no mass there and the rule sums the
other nodes, as the value reference (`_laplace_soft_rule_unit`) always did.
The rule returned `NaN` for the whole unit instead, which stopped fits. On the
Bursti-CT-VAR with `stationary = TRUE` a person's node 1.7 prior sds along a
soft direction made the drift unstable, where no stationary start exists: the
unit's value fell from -88.1 at the mode to -92.8 at 93 per cent of the way
there and was `NaN` from 95 per cent. Near that edge a node's share of the
rule is small, and the term moves by it as the node crosses.
"""
@inline _laplace_soft_node_outside(h) = !isfinite(_laplace_deepvalue(h))

"""
    _laplace_soft_node_stepped(h0, hs)

A soft-direction node's value after its Newton step: `hs`, the value at the
stepped point, where the step gains or loses nothing; `h0 - c`, the node's own
value `h0` less the step's allowed loss `c` (`_LAPLACE_SOFT_NODE_STEP_LOSS`),
where it loses `2c` or more, or where `hs` is not finite; C2 between. Written as
`hs - c t^3 (2 + t)`, with `t` the loss over `2c`, so a step that does not lose
returns `hs` itself. That keeps every unit whose steps do not lose on the rule
it was on, to the last bit.
"""
@inline function _laplace_soft_node_stepped(h0, hs)
    c = _LAPLACE_SOFT_NODE_STEP_LOSS
    isfinite(_laplace_deepvalue(hs)) || return h0 - c
    t = (hs - h0) / (2 * c)
    tv = _laplace_deepvalue(t)
    tv >= 0 && return hs
    tv <= -1 && return h0 - c
    return hs - c * t^3 * (2 + t)
end

"""`_laplace_soft_node_stepped`'s slope in `hs`: the share of the stepped
point's derivative in the node's value. The node's own point takes the rest."""
@inline function _laplace_soft_node_stepped_slope(h0::Float64, hs::Float64)
    isfinite(hs) || return 0.0
    t = (hs - h0) / (2 * _LAPLACE_SOFT_NODE_STEP_LOSS)
    t >= 0 && return 1.0
    t <= -1 && return 0.0
    return 1 - t^2 * (3 + 2 * t)
end

@inline function _laplace_smoothstep_weight(lambda, lo::Real, hi::Real)
    lp = _laplace_deepvalue(lambda)
    lp <= lo && return one(lambda)
    lp >= hi && return zero(lambda)
    s = (lambda - lo) / (hi - lo)
    return 1 - (3 * s^2 - 2 * s^3)
end

"""
The relative gap between a unit's two smallest curvature eigenvalues
(`_laplace_soft_pair_gap`) below which the soft-direction quadrature hands off
to the floored Laplace term (`_laplace_soft_pair_weight`), and above which it is
the one-direction rule unchanged. On the objective (`soft_pair_lo`,
`soft_pair_hi`, `ctsem_set_soft_directions!`); these are the defaults. A
weak-data unit's two smallest eigenvalues, the rule's calibration, were at
least 0.24 apart, a relative gap above 0.25 wherever the rule runs.
"""
const _LAPLACE_SOFT_PAIR_LO = 0.05
const _LAPLACE_SOFT_PAIR_HI = 0.2

"""
    _laplace_soft_pair_gap(lambda1, lambda2, lo)

The gap between a unit's two smallest curvature eigenvalues against the
second, or against the soft band's low end `lo` where the second is below it:
`(lambda2 - lambda1) / max(lambda2, lo)`. Relative, because what the rule
needs is a softest direction that stands apart from the next: a maximum at
its fold has `lambda1` near zero beside a `lambda2` of a few hundredths, an
eigenvector as well defined as any, and the rule integrated along it is what
keeps that maximum's term from crediting the vanishing direction. The floor
`lo` keeps two eigenvalues near zero and near each other a tie.
"""
@inline function _laplace_soft_pair_gap(lambda1, lambda2, lo::Real)
    return (lambda2 - lambda1) / (_laplace_deepvalue(lambda2) > lo ? lambda2 : lo)
end

"""
    _laplace_soft_partner(values)

The index among a curvature's eigenvalues, sorted ascending, of the softest
direction's partner in the pair hand-off (`_laplace_soft_pair_gap`): the second
smallest that is not the prior's own, one to roundoff; 0 where there is none.
A direction the likelihood does not inform -- an effect on an item the subject
never answered -- has the prior's curvature and none across, so it neither
turns the softest eigenvector nor needs the rule. Read as a tie, it handed the
layer's unit off where the hybrid, which integrates those effects in the
filter and holds no coordinate for them, did not.
"""
function _laplace_soft_partner(values::AbstractVector{<:Real})
    for k in 2:length(values)
        abs(Float64(_laplace_deepvalue(values[k])) - 1) > 1e-9 && return k
    end
    return 0
end

"""
    _laplace_soft_pair_weight(r, lo, hi)

The soft-direction quadrature's share of a unit's term against `T_c`, the
Laplace term with each eigenvalue floored as the rule's nodes floor them
(`_laplace_soft_floor_logratio_sum`), `T = T_c + p (T_rule - T_c)`, as a
function of the pair's relative gap `r` (`_laplace_soft_pair_gap`): zero at
and below `lo`, one at and above `hi` (the rule unchanged, to the last bit), the
C1 smoothstep between. The rule integrates along the softest eigenvector, and
near a tie that turns as fast as one over the gap: on the SWB timescales model
(smoke_psm_gesis_orig, 300 people, unit 206; eigenvalues 0.478 and 0.493) a
node's value moved 3 nats for a parameter step of 1e-4 that moved the mode
0.005 prior sds. Continuous, but its curvature along the gradient was -2.4e6
against the floored term's 2.4e4, with bumps at that scale, and every line
search and Newton step the fit took read it as a jump at that unit, hour after
hour. Until then a pair within 1e-3 took the logdet floor at a switch. Handed
off to that floor over an absolute gap instead, a maximum at its fold
(eigenvalues 0.0015 and 0.061) credited its vanishing direction 3 nats, ranked
above the unit's healthy maximum, and its gradient was 7e6.
"""
@inline _laplace_soft_pair_weight(r, lo::Real, hi::Real) =
    1 - _laplace_smoothstep_weight(r, lo, hi)

# `_laplace_soft_pair_weight` at the pair `(lambda1, lambda2)` and its
# derivatives in each, at Float64, for the reverse passes and the factorized
# rule.
function _laplace_soft_pair_slope(lambda1::Float64, lambda2::Float64, blo::Float64,
    lo::Float64, hi::Float64)
    r = _laplace_soft_pair_gap(lambda1, lambda2, blo)
    r <= lo && return (p=0.0, d1=0.0, d2=0.0)
    r >= hi && return (p=1.0, d1=0.0, d2=0.0)
    s = (r - lo) / (hi - lo)
    dp = (6 * s - 6 * s^2) / (hi - lo)
    den = lambda2 > blo ? lambda2 : blo
    return (p=3 * s^2 - 2 * s^3, d1=-dp / den,
        d2=lambda2 > blo ? dp * lambda1 / lambda2^2 : dp / blo)
end

"""
    _laplace_soft_floor_logratio_sum(values)

`sum_k (log f(lambda_k) - log lambda_k)` over a curvature's eigenvalues, `f`
the node floor (`_laplace_soft_node_curvature_floor`): what the floor adds to
`-2` times the Laplace term. Generic in the element type, exact to first order
in the dual parts.
"""
function _laplace_soft_floor_logratio_sum(values::AbstractVector{T}) where {T}
    s = zero(T)
    top = _laplace_soft_node_curvature_floor_top()
    for x in values
        v = Float64(_laplace_deepvalue(x))
        v < top || continue
        s += _soft_floor_logratio(v) + _soft_floor_logratio_slope(v) * (x - v)
    end
    return s
end

# The term handed off at share `p` (`_laplace_soft_pair_weight`): the rule's
# value `R` itself where `p` is one, so a unit off the hand-off keeps its value
# to the last bit.
@inline _laplace_soft_handoff(R, Tc, p) =
    isone(_laplace_deepvalue(p)) ? R : Tc + p * (R - Tc)

"""
    _laplace_soft_quadrature_term(laplace, U, values, Ls, u, aws; M, logdetM, inner)

Unit `U`'s term under the soft-direction quadrature, generic in the element type: returns
`(value, flagged, floor)`. `M`, `logdetM` and `inner` may be passed when the
caller already has them at `u`.

`objective`, `curvature` and `blocks` evaluate the unit somewhere else than its
own coordinates -- `(value, gradient, hlogdet)` and the curvature at a point of
that space, and its block layout. `restrict`, where given, holds the rule's
direction to those coordinates (`_laplace_soft_restricted`): a nested unit's
leaf with its ancestors free (`_laplace_leaf_lifted`). The rule is then taken
densely. With none given, an objective whose filter
integrates deviations (`CTSEMHybrid`) is scored by `_hybrid_soft_quadrature_term`, which
decides on the joint curvature and comes back here in joint coordinates;
`cross` is the `CTSEMHybridCross` a caller read with `M`.

At Float64 the rule is taken from block factorizations wherever the nodes'
floor is the identity (`_laplace_soft_quadrature_factored`), at a nested unit's
cost of its members rather than `d^3`, and densely below otherwise: the same
function either way, at any width.

`floor` says whether the unit still needs the total floor. Only the explicit
fallback does -- a curvature that does not factor at the mode and has a
degenerate soft pair, where no soft direction is defined. Where it factors, a
pair whose relative gap is under `soft_pair_hi` hands the rule off to the
Laplace term with each eigenvalue floored as the nodes floor them
(`_laplace_soft_pair_weight`). Everywhere else the eigenvalue is known, and
it makes the floor unnecessary: above the band (`lambda_min >= hi`) the plain
Laplace term is bounded by `-d log(hi) / 2` and accurate there (+0.015 nats on
units with eigenvalues in 0.7 to 1, against the exact reference), and inside
the band it is blended with the soft rule, which is bounded by construction.

Flooring those units anyway was a kink. A unit with every eigenvalue in (hi,
1) has `logdet(M) < 0`, and `max(logdet, 0)` turns its term into a corner the
optimiser climbs to and then cannot leave: measured on AnomAuth (800 subjects)
from its spurious Laplace maximum, 69 to 77 units sat on it at once and L-BFGS
stopped with |g| = 144 and no ascent step, the continuation then spending an
hour at zero gain.
"""
function _laplace_soft_quadrature_term(laplace::CTSEMLaplaceObjective, U::Integer,
    values::AbstractVector{T}, Ls::Vector{<:AbstractMatrix}, u::AbstractVector{T},
    aws; M=nothing, logdetM=nothing, inner=nothing, cross=nothing, objective=nothing,
    curvature=nothing, blocks=nothing, restrict=nothing, flagged::Bool=false) where {T}
    objective === nothing && _laplace_joint_hybrid(laplace) &&
        return _hybrid_soft_quadrature_term(laplace, U, values, Ls, u, aws; M=M,
            logdetM=logdetM, inner=inner, cross=cross, flagged=flagged)
    objf = objective === nothing ?
        (z -> _laplace_unit_objective_gradient(laplace, U, values, Ls, z, aws)) :
        objective
    curvf = curvature === nothing ?
        (z -> _laplace_unit_curvature(laplace, U, values, Ls, z)) : curvature
    blocks === nothing && (blocks = laplace.units.blocks[U])
    inner === nothing && (inner = objf(u))
    g = inner.value
    (isfinite(g) && !isempty(u)) || return (value=g, flagged=false, logdet_floor=true)
    M === nothing && (M = curvf(u))
    # A curvature that does not factor at the mode -- the inner solve stopped
    # at a point that is not a strict maximum, the primal repaired it, and the
    # repaired Laplace term is unbounded there -- is scored by the soft rule
    # alone (its smallest eigenvalue is below `lo`, so the weight is one). The
    # early returns below then report `flagged = false` with a NaN, and the
    # caller keeps its own term, as it did before this branch existed.
    indefinite = false
    if logdetM === nothing
        ok, logdetM, _, _ = _laplace_block_factor(M, blocks)
        ok || (indefinite = true)
        # Joint, as a caller passing `logdetM` passes it: see `_laplace_unit_term`.
        logdetM += 2 * inner.hlogdet
    end
    # `total` only for the fallbacks, which have no eigenvalue to go on;
    # `lap`, unfloored, wherever there is one. See the docstring.
    total = indefinite ? T(NaN) : g - max(logdetM, zero(logdetM)) / 2
    lap = indefinite ? T(NaN) : g - logdetM / 2
    lo, hi = laplace.soft_blend_lo, laplace.soft_blend_hi
    _laplace_exceeds_identity(M, blocks, hi;
        shifted=_laplace_scratch_blockmatrix!(laplace, T, U, blocks, :gate_shifted),
        store=_laplace_factor_store!(laplace, T, U, blocks)) &&
        return (value=lap, flagged=false, logdet_floor=false)
    d = length(u)
    if T === Float64 && !indefinite && restrict === nothing &&
            _LAPLACE_SOFT_QUADRATURE_FACTORED[]
        factored = _laplace_soft_quadrature_factored(laplace, M, blocks, logdetM, g, u,
            objf, curvf)
        factored === nothing || return factored
    end
    dense = _laplace_block_dense(M, blocks, d)
    restrict === nothing || return _laplace_soft_quadrature_restricted(laplace, dense, restrict,
        g, lap, total, indefinite, u, objf, curvf, blocks)
    E = _laplace_eig_first_order(dense)
    lam = E.primal.values
    # The rule's share against the floored Laplace term `Tc` as the two
    # smallest eigenvalues close (`_laplace_soft_pair_weight`). A curvature
    # that does not factor has no Laplace term to hand off to and keeps the
    # switch to the total floor at a tie.
    k2 = (d > 1 && !indefinite) ? _laplace_soft_partner(lam) : 0
    p = k2 > 0 ? _laplace_soft_pair_weight(
        _laplace_soft_pair_gap(E.values[1], E.values[k2], lo), laplace.soft_pair_lo,
        laplace.soft_pair_hi) : one(T)
    (indefinite && d > 1 && (lam[2] - lam[1]) <= 1e-3 * max(abs(lam[2]), 1.0)) &&
        return (value=total, flagged=false, logdet_floor=true)
    Tc = indefinite ? T(NaN) : lap - _laplace_soft_floor_logratio_sum(E.values) / 2
    iszero(_laplace_deepvalue(p)) && return (value=Tc, flagged=true, logdet_floor=false)
    lam1 = E.values[1]
    w = _laplace_smoothstep_weight(lam1, lo, hi)
    iszero(_laplace_deepvalue(w)) &&
        return (value=_laplace_soft_handoff(lap, Tc, p), flagged=true, logdet_floor=false)
    v1 = E.vectors[:, 1]
    # The other directions as an orthonormal basis of v1's complement, by
    # Gram-Schmidt from the primal eigenvectors. Everything below depends on
    # that subspace only, not on the basis, so a degenerate pair among the
    # stiff directions costs nothing here. In place, in the arithmetic it took
    # when every step allocated three vectors, `d^2` of them a unit.
    Vh = Matrix{T}(undef, d, d - 1)
    c = Vector{T}(undef, d)
    tmp = Vector{T}(undef, d)
    for k in 2:d
        @inbounds for i in 1:d
            c[i] = E.primal.vectors[i, k]
        end
        tmp .= v1 .* c
        s = sum(tmp)
        c .= c .- v1 .* s
        for j in 1:(k - 2)
            vj = view(Vh, :, j)
            tmp .= vj .* c
            s = sum(tmp)
            c .= c .- vj .* s
        end
        tmp .= c .* c
        Vh[:, k - 1] .= c ./ sqrt(sum(tmp))
    end
    lam1c = max(lam1, one(lam1))
    xs, ws = _gauss_hermite(3)
    terms = Vector{T}(undef, length(xs))
    for j in eachindex(xs)
        x = xs[j]
        local h
        if abs(x) < 1e-12 || d == 1
            if d == 1
                ub = u .+ (sqrt(2) * x / sqrt(lam1c)) .* v1
                h = abs(x) < 1e-12 ? g : objf(ub).value
                # Outside the model's support: no mass (`_laplace_soft_node_outside`).
                _laplace_soft_node_outside(h) && (terms[j] = T(-Inf); continue)
            else
                Bc = _laplace_soft_node_floored_curvature(transpose(Vh) * dense * Vh)
                F = _ctsem_cholesky(Matrix(_laplace_symmetrise(Bc)), d - 1)
                h = g - logdet(F) / 2
            end
        else
            ub = u .+ (sqrt(2) * x / sqrt(lam1c)) .* v1
            r = objf(ub)
            _laplace_soft_node_outside(r.value) && (terms[j] = T(-Inf); continue)
            Mb = _laplace_block_dense(curvf(ub), blocks, d)
            Bc = _laplace_soft_node_floored_curvature(transpose(Vh) * Mb * Vh)
            F = _ctsem_cholesky(Matrix(_laplace_symmetrise(Bc)), d - 1)
            issuccess(F) || return (value=T(NaN), flagged=true, logdet_floor=false)
            z = F \ (transpose(Vh) * r.gradient)
            h = _laplace_soft_node_stepped(r.value, objf(ub .+ Vh * z).value) -
                logdet(F) / 2
        end
        terms[j] = h + log(ws[j]) + x^2
    end
    peak = maximum(t -> Float64(_laplace_deepvalue(t)), terms)
    isfinite(peak) || return (value=T(NaN), flagged=true, logdet_floor=false)
    soft = peak + log(sum(exp.(terms .- peak))) - log(lam1c) / 2 - log(pi) / 2
    indefinite && return (value=soft, flagged=true, logdet_floor=false)
    return (value=_laplace_soft_handoff(lap + w * (soft - lap), Tc, p), flagged=true,
        logdet_floor=false)
end

"""
    _laplace_soft_restricted(dense, soft)

A curvature's soft direction held to the coordinates `soft`, the others free:
the eigenpairs of its Schur complement onto them, `K = M_ss - M_sr M_rr^-1
M_rs`, `kappa` the smallest, exact to first order in dual parts. Returns `K`'s
eigenvalues (`values`) and primal eigenvectors (`vectors`), the direction `v1`
(`K`'s first eigenvector on `soft`, zero elsewhere), `vt = kappa M^-1 v1` (the
same direction with the others at their maximum given it, `v1' vt = 1`), and
`Vh`, an orthonormal basis of `v1`'s complement. Along `v1` the profile of a
quadratic with curvature `M` has curvature `1 / (v1' M^-1 v1) = kappa`.
`nothing` where `M` or `M_rr` does not factor.
"""
function _laplace_soft_restricted(dense::AbstractMatrix{T},
    soft::AbstractVector{Int}) where {T}
    d = size(dense, 1)
    schur = _laplace_schur_onto(dense, soft)
    schur === nothing && return nothing
    rest, ns = schur.rest, length(soft)
    E = _laplace_eig_first_order(schur.K)
    v1 = zeros(T, d)
    @inbounds for (i, s) in enumerate(soft)
        v1[s] = E.vectors[i, 1]
    end
    y = _laplace_spd_solve(dense, reshape(v1, d, 1))
    y === nothing && return nothing
    vt = E.values[1] .* y[:, 1]
    # The complement's basis: Gram-Schmidt against `v1` from `K`'s other primal
    # eigenvectors on `soft` and the others' unit vectors, orthogonal to the
    # primal `v1` already.
    Vh = Matrix{T}(undef, d, d - 1)
    c = Vector{T}(undef, d)
    for k in 2:d
        fill!(c, zero(T))
        if k <= ns
            @inbounds for (i, s) in enumerate(soft)
                c[s] = E.primal.vectors[i, k]
            end
        else
            c[rest[k - ns]] = one(T)
        end
        c .= c .- v1 .* sum(v1 .* c)
        for j in 1:(k - 2)
            vj = view(Vh, :, j)
            c .= c .- vj .* sum(vj .* c)
        end
        Vh[:, k - 1] .= c ./ sqrt(sum(c .* c))
    end
    return (values=E.values, vectors=E.primal.vectors, v1=v1, vt=vt, Vh=Vh)
end

"""`V' A V` by loops: no BLAS lock in a unit's rule."""
function _laplace_congruence(V::AbstractMatrix, A::AbstractMatrix)
    n, m = size(V)
    S = promote_type(eltype(V), eltype(A))
    AV = zeros(S, n, m)
    @inbounds for j in 1:m, k in 1:n
        v = V[k, j]
        for i in 1:n
            AV[i, j] += A[i, k] * v
        end
    end
    B = zeros(S, m, m)
    @inbounds for j in 1:m, i in 1:m
        acc = zero(S)
        for k in 1:n
            acc += V[k, i] * AV[k, j]
        end
        B[i, j] = acc
    end
    return B
end

"""
    _laplace_soft_quadrature_restricted(laplace, dense, soft, g, lap, total,
        indefinite, u, objf, curvf, blocks)

`_laplace_soft_quadrature_term`'s rule with its direction held to the
coordinates `soft` (`_laplace_soft_restricted`): the quadrature runs along
`v1` with `kappa` as its eigenvalue, each node starts at `vt` times its
offset, on the same hyperplane, and takes its Newton step on `v1`'s
complement, where the other coordinates follow. The pair hand-off is `K`'s
two smallest eigenvalues, and `T_c` floors `kappa` and the complement's
eigenvalues at the mode, as the centre node does.
"""
function _laplace_soft_quadrature_restricted(laplace::CTSEMLaplaceObjective,
    dense::AbstractMatrix{T}, soft, g, lap, total, indefinite::Bool, u, objf, curvf,
    blocks) where {T}
    indefinite && return (value=total, flagged=false, logdet_floor=true)
    d = length(u)
    lo, hi = laplace.soft_blend_lo, laplace.soft_blend_hi
    R = _laplace_soft_restricted(dense, soft)
    R === nothing && return (value=total, flagged=false, logdet_floor=true)
    lamK = [Float64(_laplace_deepvalue(x)) for x in R.values]
    k2 = length(lamK) > 1 ? _laplace_soft_partner(lamK) : 0
    p = k2 > 0 ? _laplace_soft_pair_weight(
        _laplace_soft_pair_gap(R.values[1], R.values[k2], lo), laplace.soft_pair_lo,
        laplace.soft_pair_hi) : one(T)
    lam1 = R.values[1]
    v1, vt, Vh = R.v1, R.vt, R.Vh
    B0 = d > 1 ? _laplace_symmetrise(_laplace_congruence(Vh, dense)) : zeros(T, 0, 0)
    mu0 = d > 1 ? _laplace_eig_first_order(B0).values : T[]
    Tc = lap - (_laplace_soft_floor_logratio_sum([lam1]) +
        _laplace_soft_floor_logratio_sum(mu0)) / 2
    iszero(_laplace_deepvalue(p)) && return (value=Tc, flagged=true, logdet_floor=false)
    w = _laplace_smoothstep_weight(lam1, lo, hi)
    iszero(_laplace_deepvalue(w)) &&
        return (value=_laplace_soft_handoff(lap, Tc, p), flagged=true, logdet_floor=false)
    lam1c = max(lam1, one(lam1))
    xs, ws = _gauss_hermite(3)
    terms = Vector{T}(undef, length(xs))
    for j in eachindex(xs)
        x = xs[j]
        local h
        if abs(x) < 1e-12
            if d == 1
                h = g
            else
                F = _ctsem_cholesky(Matrix(_laplace_symmetrise(
                    _laplace_soft_node_floored_curvature(B0))), d - 1)
                h = g - logdet(F) / 2
            end
        else
            ub = u .+ (sqrt(2) * x / sqrt(lam1c)) .* vt
            r = objf(ub)
            _laplace_soft_node_outside(r.value) && (terms[j] = T(-Inf); continue)
            if d == 1
                h = r.value
            else
                Mb = _laplace_block_dense(curvf(ub), blocks, d)
                Bc = _laplace_soft_node_floored_curvature(
                    _laplace_symmetrise(_laplace_congruence(Vh, Mb)))
                F = _ctsem_cholesky(Matrix(_laplace_symmetrise(Bc)), d - 1)
                issuccess(F) || return (value=T(NaN), flagged=true, logdet_floor=false)
                z = F \ (transpose(Vh) * r.gradient)
                h = _laplace_soft_node_stepped(r.value, objf(ub .+ Vh * z).value) -
                    logdet(F) / 2
            end
        end
        terms[j] = h + log(ws[j]) + x^2
    end
    peak = maximum(t -> Float64(_laplace_deepvalue(t)), terms)
    isfinite(peak) || return (value=T(NaN), flagged=true, logdet_floor=false)
    softv = peak + log(sum(exp.(terms .- peak))) - log(lam1c) / 2 - log(pi) / 2
    return (value=_laplace_soft_handoff(lap + w * (softv - lap), Tc, p), flagged=true,
        logdet_floor=false)
end

################################################################################
# The soft-direction quadrature by block factorizations
################################################################################
#
# What the rule needs of a unit's curvature is its smallest eigenpair at the
# mode and, at each node off the mode, the logdet of the node's curvature on
# that eigenvector's complement and the Newton step there. Where the nodes'
# floor is the identity none of it needs a dense decomposition:
#
#   * `lambda1` is bracketed by bisection on whether `M - s I` factors, and
#     `v1` taken by inverse iteration on the factor of `M - sigma I` just below
#     it;
#   * at the mode the complement's eigenvalues are `M`'s others, so its logdet
#     is `logdet M - log lambda1`;
#   * at a node with curvature `Mb`, for `q = Mb^-1 v1` and `beta = v1' q`,
#     `logdet(V' Mb V) = logdet Mb + log beta`, and the step on the complement
#     is `Mb^-1 g - q (q' g) / beta`, the bordered solve for `V z`.
#
# Each is a block factorization of the unit's own sparsity, no fill-in, so a
# nested unit costs what its members do rather than `d^3`, and a unit of one
# block a Cholesky where the dense rule took three Jacobi decompositions.
# Where the floor binds, at the centre (`lambda2` under its top,
# `_laplace_soft_node_curvature_floor_top`) or at a node (its complement's
# eigenvalues under it), it changes only the eigenvalues below its top, so
# those eigenpairs, from the blocks too, correct the step and the logdet by
# their low-rank part (`_soft_centre_floor`, `_soft_node_low_pairs`). Where `M`
# or a node's curvature does not factor, the unit takes the dense rule, which
# computes the same function, at any width: until
# 2026-10-31 a unit wider than 64 took the total floor instead, so the
# objective changed at the 65th effect, and a study of 30 people in the SNSF
# pilot over-credited its term by up to 4.6 nats
# (`CT-SEM/review/LAPLACE-nested-spike-2026-10-02.md`).
# `ctsem_set_soft_quadrature_factored!(false)` takes the dense rule
# everywhere: the oracle.

"""
Whether the soft-direction quadrature takes block factorizations where they
serve (`_laplace_soft_quadrature_factored`,
`_laplace_soft_quadrature_reverse_factored`), or the dense rule everywhere.
"""
const _LAPLACE_SOFT_QUADRATURE_FACTORED = Ref(true)

"""
    ctsem_set_soft_quadrature_factored!(on)

Take the soft-direction quadrature from block factorizations where the nodes'
floor is the identity (`true`, the default), or densely everywhere, the same
function at `d^3` (`false`, the oracle). Returns the previous setting.
"""
function ctsem_set_soft_quadrature_factored!(on::Bool)
    previous = _LAPLACE_SOFT_QUADRATURE_FACTORED[]
    _LAPLACE_SOFT_QUADRATURE_FACTORED[] = on
    return previous
end
export ctsem_set_soft_quadrature_factored!

"""The least eigenvalue `_laplace_soft_node_curvature_floor` leaves unchanged:
the top of its blend."""
_laplace_soft_node_curvature_floor_top() =
    _LAPLACE_SOFT_NODE_CURVATURE_FLOOR * (1 + _LAPLACE_SOFT_NODE_CURVATURE_BLEND)

"""
    _soft_shifted_factor(M, blocks, shift)

The block factorization of `M - shift I` (`_laplace_block_factor`), as
`(logdet, factors, coupling)`, or `nothing` where it is not positive definite
-- including numerically singular, as that factorization refuses.
"""
function _soft_shifted_factor(M::CTSEMBlockMatrix{Float64},
    blocks::Vector{CTSEMLaplaceBlock}, shift::Real)
    A = CTSEMBlockMatrix{Float64}([copy(d) for d in M.diag],
        [[copy(c) for c in row] for row in M.coupling])
    if !iszero(shift)
        for d in A.diag
            for i in axes(d, 1)
                d[i, i] -= shift
            end
        end
    end
    ok, logdetA, factors, coupling = _laplace_block_factor(A, blocks)
    ok || return nothing
    return (logdet=logdetA, factors=factors, coupling=coupling)
end

"""`F \\ rhs` for a `_soft_shifted_factor`."""
_soft_solve(F, blocks::Vector{CTSEMLaplaceBlock}, rhs::AbstractVector{Float64}) =
    _laplace_block_solve(F.factors, F.coupling, blocks, collect(Float64, rhs))

"""`M x` for a unit's block curvature, by its blocks and couplings."""
_soft_block_mulvec(M::CTSEMBlockMatrix{Float64}, blocks::Vector{CTSEMLaplaceBlock},
    x::AbstractVector{Float64}) = _soft_block_mulvec!(zeros(Float64, length(x)), M,
    blocks, x)

"""`_soft_block_mulvec` into `y`, which is overwritten."""
function _soft_block_mulvec!(y::AbstractVector{Float64}, M::CTSEMBlockMatrix{Float64},
    blocks::Vector{CTSEMLaplaceBlock}, x::AbstractVector{Float64})
    fill!(y, 0.0)
    @inbounds for (b, block) in enumerate(blocks)
        ob, kb = block.offset, block.size
        Db = M.diag[b]
        for j in 1:kb, i in 1:kb
            y[ob + i] += Db[i, j] * x[ob + j]
        end
        for (t, a) in enumerate(block.ancestors)
            oa = blocks[a].offset
            Cb = M.coupling[b][t]
            for j in axes(Cb, 2), i in axes(Cb, 1)
                c = Cb[i, j]
                y[ob + i] += c * x[oa + j]
                y[oa + j] += c * x[ob + i]
            end
        end
    end
    return y
end

"""Rounds of `_laplace_block_lowest`'s subspace iteration before it declines."""
const _LAPLACE_LOWEST_ROUNDS = 500

"""Whether `_laplace_block_lowest` works from a nested unit's blocks, or
declines so its callers decompose the unit densely."""
const _LAPLACE_BLOCK_EIGEN = Ref(true)

"""
    ctsem_set_block_eigen!(on)

Take a nested unit's softest eigenpairs -- for the mode search's probes and
partner modes and SAEM's start -- from its block storage (`true`, the default),
or from a dense decomposition, the same pairs at `d^3` (`false`, the oracle).
Returns the previous setting.
"""
function ctsem_set_block_eigen!(on::Bool)
    previous = _LAPLACE_BLOCK_EIGEN[]
    _LAPLACE_BLOCK_EIGEN[] = on
    return previous
end
export ctsem_set_block_eigen!

"""
    _laplace_block_lowest(M, blocks, threshold)

The eigenpairs of a unit's curvature `M` whose eigenvalues lie below
`threshold`, as `(values, vectors)`: the values ascending, the vectors
orthonormal columns. A unit of one block is that block, decomposed as it stands
(`_ctsem_symeig`). A unit of nested blocks is never made dense: how many
eigenvalues lie below `threshold` is the inertia of `M - threshold I`
(`_laplace_count_below`), and the pairs come from subspace iteration on `(M -
sigma I)^-1`, `sigma` bisected to just below the least eigenvalue on whether
`M - sigma I` factors, with a Rayleigh-Ritz step each round, and a vector for
every eigenvalue up to half again past `threshold` (`_laplace_lowest_margin`),
as many as half the width allows, so the pairs below it converge at a rate
bounded away from one however their
eigenvalues cluster about it: four vectors past the count left a cluster of
alike leaves straddling it converging at 0.98 a round, and whether it settled
in `_LAPLACE_LOWEST_ROUNDS` turned on the platform's roundoff. Every step is a
block elimination or product with `M`'s own sparsity (`_soft_shifted_factor`,
`_soft_solve`, `_soft_block_mulvec!`), so the cost is linear in the unit's
members. The start is fixed and the vectors signed (`_ctsem_signed_columns!`),
so the result is a function of `M`. `nothing` where a value is not finite, the
count cannot be read, the iteration has not settled in
`_LAPLACE_LOWEST_ROUNDS`, or the vectors needed are over half the unit's
width, where a dense decomposition costs no more; the caller then decomposes
the unit densely.

Dense, a nested unit's decomposition is `O(d^3)` in its width: for a study of
1,000 persons with four effects each (`d` = 4,004), the engine's Jacobi had not
finished one in twelve minutes, and the mode search asked for one at every mode
it found.
"""
function _laplace_block_lowest(M::CTSEMBlockMatrix{Float64},
    blocks::Vector{CTSEMLaplaceBlock}, threshold::Real)
    d = sum(b.size for b in blocks; init=0)
    if length(blocks) <= 1
        d == 0 && return (values=Float64[], vectors=zeros(Float64, 0, 0))
        E = _ctsem_symeig(M.diag[1])
        all(isfinite, E.values) || return nothing
        k = count(<(threshold), E.values)
        return (values=E.values[1:k], vectors=E.vectors[:, 1:k])
    end
    _LAPLACE_BLOCK_EIGEN[] || return nothing
    all(D -> all(isfinite, D), M.diag) || return nothing
    all(row -> all(C -> all(isfinite, C), row), M.coupling) || return nothing
    k = _laplace_count_below(M, blocks, threshold)
    k === nothing && return nothing
    k == 0 && return (values=Float64[], vectors=zeros(Float64, d, 0))
    need = k + max(4, k >> 2)
    2 * need > d && return nothing
    above = _laplace_count_below(M, blocks, _laplace_lowest_margin(threshold))
    p = min(max(need, (above === nothing ? k : above) + 2), d >> 1)
    sh = _laplace_lowest_shift(M, blocks, threshold)
    sh === nothing && return nothing
    F = sh.F
    return _laplace_subspace_lowest(x -> _soft_solve(F, blocks, x),
        x -> _soft_block_mulvec(M, blocks, x), x -> collect(Float64, x), d, k, p,
        threshold)
end

"""
    _laplace_lowest_shift(M, blocks, top)

A factorization of `M - sigma I` (`_soft_shifted_factor`) with `sigma` just
under `M`'s least eigenvalue, which lies below `top`: bisection on whether `M -
s I` factors, from a point where it does up to `top`, where it does not, to a
relative 1e-3, then a bracket's width below it. Subspace iteration on its
inverse converges fastest near the least eigenvalue. `(sigma, F)`, or `nothing`
where no point that factors is found.
"""
function _laplace_lowest_shift(M::CTSEMBlockMatrix{Float64},
    blocks::Vector{CTSEMLaplaceBlock}, top::Real)
    top = Float64(top)
    lo = top - max(1.0, abs(top))
    F = _soft_shifted_factor(M, blocks, lo)
    widen = 0
    while F === nothing
        (widen += 1) > 60 && return nothing
        lo = top - 2 * (top - lo)
        F = _soft_shifted_factor(M, blocks, lo)
    end
    hi = top
    for _ in 1:40
        hi - lo <= 1e-3 * max(abs(hi), 1.0) && break
        mid = (lo + hi) / 2
        Fm = _soft_shifted_factor(M, blocks, mid)
        if Fm === nothing
            hi = mid
        else
            lo, F = mid, Fm
        end
    end
    # A bracket's width below the bracket, so the factor's least pivot is at
    # least that far from singular. At the bracket's lower end the least
    # eigenvalue can sit within roundoff of the shift -- a test unit's lay
    # exactly on a bisection point, factored there on Linux and not on Windows
    # -- and every solve through that factor is noise.
    sigma = lo - (hi - lo)
    Fs = _soft_shifted_factor(M, blocks, sigma)
    Fs === nothing && return nothing
    return (sigma=sigma, F=Fs)
end

"""
    _laplace_subspace_lowest(solve, mul, project, d, k, p, threshold)

The `k` eigenpairs below `threshold` of a symmetric operator on `R^d` or a
subspace of it, by subspace iteration of `p > k` vectors on `solve`, its
shifted inverse, with a Rayleigh-Ritz step on `mul`, the operator, each round;
`project` keeps vectors in the operator's subspace. Settled when the `k`
lowest Ritz pairs' residuals are under 1e-9 of their values (at least 1);
`nothing` where they have not settled in `_LAPLACE_LOWEST_ROUNDS` rounds or the
Ritz values below `threshold` are not `k`. The start is fixed and the vectors
signed (`_ctsem_signed_columns!`), so the result is a function of the operator.
"""
function _laplace_subspace_lowest(solve, mul, project, d::Int, k::Int, p::Int,
    threshold::Real)
    V = Matrix{Float64}(undef, d, p)
    @inbounds for j in 1:p, i in 1:d
        V[i, j] = sin(1.7 * i * j + 0.9 * j) + 0.3 * cos(0.77 * i + 1.1 * j * j)
    end
    for j in 1:p
        copyto!(view(V, :, j), project(view(V, :, j)))
    end
    _laplace_orthonormalise!(V) || return nothing
    W = similar(V)
    AW = similar(V)
    Y = similar(V)
    H = Matrix{Float64}(undef, p, p)
    for _ in 1:_LAPLACE_LOWEST_ROUNDS
        for j in 1:p
            copyto!(view(W, :, j), project(solve(view(V, :, j))))
        end
        _laplace_orthonormalise!(W) || return nothing
        for j in 1:p
            copyto!(view(AW, :, j), mul(view(W, :, j)))
        end
        _ctsem_mulTN!(H, W, AW)
        E = _ctsem_symeig(H)
        all(isfinite, E.values) || return nothing
        _ctsem_mul!(V, W, E.vectors)
        _ctsem_mul!(Y, AW, E.vectors)
        settled = true
        @inbounds for j in 1:k
            r = 0.0
            for i in 1:d
                r += (Y[i, j] - E.values[j] * V[i, j])^2
            end
            if sqrt(r) > 1e-9 * max(1.0, abs(E.values[j]))
                settled = false
                break
            end
        end
        settled || continue
        count(<(threshold), E.values) == k || return nothing
        vectors = V[:, 1:k]
        _ctsem_signed_columns!(vectors)
        return (values=E.values[1:k], vectors=vectors)
    end
    return nothing
end

"""
    _soft_complement_lowest(Mb, blocks, v, threshold)

The eigenpairs below `threshold` of `C = P Mb P` on the complement of the unit
vector `v` (`P = I - v v'`), whose eigenvalues a soft-direction node floors
(`_laplace_soft_quadrature_factored`), from `Mb`'s blocks. How many: the
bordered matrix `[Mb - t I, v; v', 0]` has `C - t`'s inertia plus one of each
sign, and its own is `Mb - t I`'s plus the sign of `-v'(Mb - t I)^-1 v`, so the
count is `Mb - t I`'s negative eigenvalues, plus one where `v'(Mb - t I)^-1 v >
0`, less one (`_laplace_block_ldl`). The pairs: subspace iteration on `C`'s
shifted inverse on the complement, `(Mb - sigma I)^-1 x - q q'x / beta` with
`q = (Mb - sigma I)^-1 v` and `beta = v'q`, `sigma` under `Mb`'s least
eigenvalue (`_laplace_subspace_lowest`). `nothing` where a count, factor or
iteration fails, or the pairs are over half `C`'s width.
"""
function _soft_complement_lowest(Mb::CTSEMBlockMatrix{Float64},
    blocks::Vector{CTSEMLaplaceBlock}, v::Vector{Float64}, threshold::Real)
    d = length(v)
    k = _soft_complement_count(Mb, blocks, v, threshold)
    (k === nothing || k < 0) && return nothing
    k == 0 && return (values=Float64[], vectors=zeros(Float64, d, 0))
    need = k + max(4, k >> 2)
    2 * need > d - 1 && return nothing
    above = _soft_complement_count(Mb, blocks, v, _laplace_lowest_margin(threshold))
    p = min(max(need, (above === nothing ? k : above) + 2), (d - 1) >> 1)
    sh = _laplace_lowest_shift(Mb, blocks, threshold)
    sh === nothing && return nothing
    F = sh.F
    q = _soft_solve(F, blocks, v)
    beta = dot(v, q)
    return _laplace_subspace_lowest(
        x -> _soft_off(_soft_solve(F, blocks, x) .- q .* (dot(q, x) / beta), v),
        x -> _soft_off(_soft_block_mulvec(Mb, blocks, x), v),
        x -> _soft_off(collect(Float64, x), v), d, k, p, threshold)
end

"""How many eigenvalues of `P Mb P` on the unit vector `v`'s complement lie
below `t` (`_soft_complement_lowest`), or `nothing` where `Mb - t I` is
singular or `v'(Mb - t I)^-1 v` vanishes."""
function _soft_complement_count(Mb::CTSEMBlockMatrix{Float64},
    blocks::Vector{CTSEMLaplaceBlock}, v::Vector{Float64}, t::Real)
    Fl = _laplace_block_ldl(Mb, blocks, t)
    Fl === nothing && return nothing
    sv = dot(v, _laplace_block_ldl_solve(Fl, blocks, v))
    (isfinite(sv) && !iszero(sv)) || return nothing
    return Fl.negative + (sv > 0 ? 1 : 0) - 1
end

"""The point up to which `_laplace_block_lowest`'s subspace takes a vector for
every eigenvalue: half again past `threshold`, at least 0.05 past it."""
_laplace_lowest_margin(threshold::Real) =
    Float64(threshold) + max(0.5 * abs(Float64(threshold)), 0.05)

"""`x` less its part along the unit vector `v`, in place."""
function _soft_off(x::Vector{Float64}, v::Vector{Float64})
    c = dot(v, x)
    @inbounds for i in eachindex(x)
        x[i] -= c * v[i]
    end
    return x
end

"""
    _soft_high_solve(Mb, blocks, Z, mu, e)

`(C_H - mu)^-1` applied to `e`'s part in `C_H`'s space: `C = P Mb P` on the
complement of `v`, `C_H` its restriction to the complement of its low
eigenvectors as well, `Z = [v W]` orthonormal (`v` and those eigenvectors), and
`mu` one of the low eigenvalues, so `C_H - mu` is positive definite. The
bordered system `(Mb - mu I) r + Z eta = e`, `Z'r = 0`, by `Mb - mu I`'s
indefinite block elimination (`_laplace_block_ldl`) and its `Z'(Mb - mu I)^-1
Z` Schur complement; what the floor's Daleckii-Krein cross terms between a low
eigenvector and the rest of `C` need. `nothing` where `mu` is an eigenvalue of
`Mb` to working precision or the Schur complement is singular.
"""
function _soft_high_solve(Mb::CTSEMBlockMatrix{Float64}, blocks::Vector{CTSEMLaplaceBlock},
    Z::Matrix{Float64}, mu::Float64, e::Vector{Float64})
    Fl = _laplace_block_ldl(Mb, blocks, mu)
    Fl === nothing && return nothing
    nz = size(Z, 2)
    AZ = Matrix{Float64}(undef, size(Z, 1), nz)
    for i in 1:nz
        AZ[:, i] .= _laplace_block_ldl_solve(Fl, blocks, view(Z, :, i))
    end
    Ae = _laplace_block_ldl_solve(Fl, blocks, e)
    S = _laplace_symmetrise(transpose(Z) * AZ)
    E = _ctsem_symeig(S)
    scale = maximum(abs, E.values; init=0.0)
    (scale > 0 && all(l -> abs(l) > 1e-12 * scale, E.values)) || return nothing
    rhs = transpose(Z) * Ae
    eta = E.vectors * ((transpose(E.vectors) * rhs) ./ E.values)
    r = Ae .- AZ * eta
    r .-= Z * (transpose(Z) * r)
    return r
end

# The node floor's low-rank pieces, `f` its function (`_laplace_soft_node_curvature_floor`),
# for an eigenvalue `mu` of a node's complement below the floor's top, where a
# Laplace term reads `log mu` and a Newton step `1 / mu`:
# `log f - log mu`, its slope, `1 / f - 1 / mu`, and that one's slope.
_soft_floor_logratio(mu::Float64) = log(_laplace_soft_node_curvature_floor(mu)) - log(abs(mu))
_soft_floor_logratio_slope(mu::Float64) =
    _laplace_soft_node_curvature_floor_slope(mu) / _laplace_soft_node_curvature_floor(mu) -
    1 / mu
_soft_floor_inverse_gap(mu::Float64) = 1 / _laplace_soft_node_curvature_floor(mu) - 1 / mu
_soft_floor_inverse_gap_slope(mu::Float64) =
    -_laplace_soft_node_curvature_floor_slope(mu) /
    _laplace_soft_node_curvature_floor(mu)^2 + 1 / mu^2
# Its divided difference between two eigenvalues, the slope where they coincide
# (the dense rule's coincidence test, `_soft_node_floored_curvature_adjoint`).
function _soft_floor_inverse_gap_divided(a::Float64, b::Float64)
    abs(a - b) <= 1e-12 * max(1.0, abs(a)) && return _soft_floor_inverse_gap_slope(a)
    return (_soft_floor_inverse_gap(a) - _soft_floor_inverse_gap(b)) / (a - b)
end

"""
Orthonormalises `V`'s columns in place, by modified Gram-Schmidt twice over;
false where a column has nothing left beside the ones before it.
"""
function _laplace_orthonormalise!(V::AbstractMatrix{Float64})
    n, p = size(V)
    @inbounds for pass in 1:2, j in 1:p
        s0 = 0.0
        for r in 1:n
            s0 += V[r, j]^2
        end
        for i in 1:(j - 1)
            c = 0.0
            for r in 1:n
                c += V[r, i] * V[r, j]
            end
            for r in 1:n
                V[r, j] -= c * V[r, i]
            end
        end
        s = 0.0
        for r in 1:n
            s += V[r, j]^2
        end
        (isfinite(s) && s > 1e-20 * s0 && s > 0) || return false
        s = sqrt(s)
        for r in 1:n
            V[r, j] /= s
        end
    end
    return true
end

"""
    _laplace_block_draw(factors, coupling, blocks, z)

`x` with covariance `M^-1` for standard normal `z`, from `M`'s block
factorization (`_laplace_block_factor`): that elimination writes `M = K K'`,
`K` block lower triangular, and `x = K^-T z`, back substitution alone,
outermost block first. Each block's `K^-T` part is its Cholesky factor's inverse
less what its ancestors' draws carry down through its couplings.

`K = Lbar D^1/2`, `Lbar` the elimination's unit block lower triangle (`B_b' D_b^-1`
below block `b`'s diagonal, `B_b` its couplings to its ancestors after its
descendants' elimination, `D_b = U_b'U_b` its pivot) and `D^1/2` the pivots'
lower factors `U_b'`, so `K' = blockdiag(U_b) Lbar'`. NUTS's map takes
`K'` as a unit's root (`_jmap_unit`), with `_laplace_block_lsolve` and
`_laplace_block_rmul` the rest of its algebra.
"""
function _laplace_block_draw(factors, coupling, blocks::Vector{CTSEMLaplaceBlock},
    z::AbstractVector)
    nb = length(blocks)
    T = promote_type(eltype(factors[1].U), eltype(z))
    x = [zeros(T, blocks[b].size) for b in 1:nb]
    for b in nb:-1:1
        o, k = blocks[b].offset, blocks[b].size
        R = factors[b].U
        w = x[b]
        @inbounds for i in k:-1:1
            t = T(z[o + i])
            for j in (i + 1):k
                t -= R[i, j] * w[j]
            end
            w[i] = t / R[i, i]
        end
        ancestors = blocks[b].ancestors
        isempty(ancestors) && continue
        acc = zeros(T, k)
        for (t, a) in enumerate(ancestors)
            acc .+= coupling[b][t] * x[a]
        end
        w .-= factors[b] \ acc
    end
    return _laplace_block_gather(x, blocks, T)
end

"""
    _laplace_block_lsolve(factors, coupling, blocks, b)

`K^-1 b` for `M = K K'` (`_laplace_block_draw`): the elimination's forward
pass, innermost block first, each block's pivot solved through its lower factor
`U_b'` and what it leaves carried to its ancestors. The transpose of
`_laplace_block_draw`'s map: the gradient's pullback through `x = K^-T z`.
"""
function _laplace_block_lsolve(factors, coupling, blocks::Vector{CTSEMLaplaceBlock},
    b::AbstractVector)
    nb = length(blocks)
    T = promote_type(eltype(factors[1].U), eltype(b))
    y = [T.(b[(blocks[c].offset + 1):(blocks[c].offset + blocks[c].size)]) for c in 1:nb]
    out = [zeros(T, blocks[c].size) for c in 1:nb]
    for c in 1:nb
        k = blocks[c].size
        R = factors[c].U
        t = out[c]
        @inbounds for i in 1:k
            s = y[c][i]
            for j in 1:(i - 1)
                s -= R[j, i] * t[j]
            end
            t[i] = s / R[i, i]
        end
        ancestors = blocks[c].ancestors
        isempty(ancestors) && continue
        # D_c^-1 y_c = U_c^-1 t, then into the ancestors through the couplings.
        wc = similar(t)
        @inbounds for i in k:-1:1
            s = t[i]
            for j in (i + 1):k
                s -= R[i, j] * wc[j]
            end
            wc[i] = s / R[i, i]
        end
        for (s, a) in enumerate(ancestors)
            y[a] .-= transpose(coupling[c][s]) * wc
        end
    end
    return _laplace_block_gather(out, blocks, T)
end

"""
    _laplace_block_rmul(factors, coupling, blocks, x)

`K' x` for `M = K K'` (`_laplace_block_draw`): each block's own part plus its
pivot's inverse applied to what its couplings take from its ancestors, then
its upper factor. `_laplace_block_draw`'s inverse.
"""
function _laplace_block_rmul(factors, coupling, blocks::Vector{CTSEMLaplaceBlock},
    x::AbstractVector)
    nb = length(blocks)
    T = promote_type(eltype(factors[1].U), eltype(x))
    out = [zeros(T, blocks[c].size) for c in 1:nb]
    part(c) = x[(blocks[c].offset + 1):(blocks[c].offset + blocks[c].size)]
    for c in 1:nb
        k = blocks[c].size
        y = T.(part(c))
        ancestors = blocks[c].ancestors
        if !isempty(ancestors)
            acc = zeros(T, k)
            for (s, a) in enumerate(ancestors)
                acc .+= coupling[c][s] * part(a)
            end
            y .+= factors[c] \ acc
        end
        R = factors[c].U
        @inbounds for i in 1:k
            s = zero(T)
            for j in i:k
                s += R[i, j] * y[j]
            end
            out[c][i] = s
        end
    end
    return _laplace_block_gather(out, blocks, T)
end

"""`log det K` for `M = K K'` (`_laplace_block_draw`): half `M`'s log determinant."""
function _laplace_block_halflogdet(factors, blocks::Vector{CTSEMLaplaceBlock})
    total = zero(eltype(factors[1].U))
    for c in eachindex(blocks)
        R = factors[c].U
        @inbounds for i in 1:blocks[c].size
            total += log(R[i, i])
        end
    end
    return total
end

"""Per-block vectors laid out in the unit's coordinates."""
function _laplace_block_gather(parts, blocks::Vector{CTSEMLaplaceBlock}, ::Type{T}) where {T}
    out = zeros(T, sum(b.size for b in blocks; init=0))
    for c in eachindex(blocks)
        out[(blocks[c].offset + 1):(blocks[c].offset + blocks[c].size)] .= parts[c]
    end
    return out
end

"""How many inverse-iteration steps `_soft_smallest_eigenpair` and
`_soft_deflated_solve` take before declining."""
const _SOFT_INVERSE_ITERATIONS = 500

"""
    _soft_smallest_eigenpair(M, blocks, F0)

The smallest eigenvalue of a unit's positive definite curvature `M` and a unit
eigenvector, as `(lambda, v, sigma, F)`, from block factorizations alone; `F0`
is `M`'s own (`_soft_shifted_factor`). Three steps of inverse iteration on `F0`
give a Rayleigh quotient that bounds `lambda` above; bisection on whether `M -
s I` factors brackets it to a relative 1e-3; inverse iteration on the factor
`F` of `M - sigma I`, `sigma` the bracket's lower end, then converges at the
rate `(lambda - sigma) / (lambda2 - sigma)`, and `lambda` is the Rayleigh
quotient of its limit. The start is fixed, so the result is a function of `M`.
`nothing` where the iteration has not converged in `_SOFT_INVERSE_ITERATIONS`
steps.
"""
function _soft_smallest_eigenpair(M::CTSEMBlockMatrix{Float64},
    blocks::Vector{CTSEMLaplaceBlock}, F0)
    d = sum(b.size for b in blocks; init=0)
    x = [1 + 0.5 * sin(1.7 * i) for i in 1:d]
    x ./= sqrt(sum(abs2, x))
    for _ in 1:3
        x = _soft_solve(F0, blocks, x)
        x ./= sqrt(sum(abs2, x))
    end
    up = dot(x, _soft_block_mulvec(M, blocks, x))
    lo, F = 0.0, F0
    while up - lo > 1e-3 * up
        mid = iszero(lo) ? up / 2 : sqrt(lo * up)
        Fm = _soft_shifted_factor(M, blocks, mid)
        if Fm === nothing
            up = mid
        else
            lo, F = mid, Fm
        end
    end
    for _ in 1:_SOFT_INVERSE_ITERATIONS
        y = _soft_solve(F, blocks, x)
        y ./= sqrt(sum(abs2, y))
        dot(y, x) < 0 && (y .= .-y)
        change = maximum(abs.(y .- x))
        x = y
        change <= 1e-13 && return (lambda=dot(x, _soft_block_mulvec(M, blocks, x)), v=x,
            sigma=lo, F=F)
    end
    return nothing
end

"""
    _soft_second_above(M, blocks, v, lambda, s)

Whether `M`'s second smallest eigenvalue exceeds `s`, given its smallest
eigenpair `(lambda, v)`: for a unit of one block, whether `M - s I + (s -
lambda + 1) v v'` is positive definite; otherwise from the inertia of `M - s
I` (`_laplace_count_below`), whose block elimination costs what the
factorization does.
"""
function _soft_second_above(M::CTSEMBlockMatrix{Float64},
    blocks::Vector{CTSEMLaplaceBlock}, v::Vector{Float64}, lambda::Float64, s::Real)
    s <= lambda && return true
    if length(blocks) == 1 && isempty(blocks[1].ancestors)
        A = Matrix{Float64}(M.diag[1])
        c = s - lambda + 1
        n = size(A, 1)
        @inbounds for j in 1:n, i in 1:n
            A[i, j] += c * v[i] * v[j]
        end
        @inbounds for i in 1:n
            A[i, i] -= s
        end
        return issuccess(_ctsem_cholesky(_laplace_symmetrise!(A), n))
    end
    count = _laplace_count_below(M, blocks, s)
    return count !== nothing && count <= 1
end

"""
    _soft_pair(M, blocks, v1, lambda1, blo, lo, hi)

The pair hand-off (`_laplace_soft_pair_weight`) by factorizations: the rule's
share `p`, its derivatives `d1`, `d2` in the two smallest eigenvalues, and the
second eigenvector `v2` where the pair is inside the band, which the reverse
needs for the gap's derivative. A factorization says a second eigenvalue far
enough above `lambda1` leaves the rule as it is; only inside the band are the
two smallest eigenpairs taken from the blocks (`_laplace_block_lowest`).
`nothing` where they cannot be. `blo` is the soft band's low end, which the
gap is measured against below it (`_laplace_soft_pair_gap`).
"""
function _soft_pair(M::CTSEMBlockMatrix{Float64}, blocks::Vector{CTSEMLaplaceBlock},
    v1::Vector{Float64}, lambda1::Float64, blo::Float64, lo::Float64, hi::Float64)
    # The second eigenvalue at which the relative gap reaches `hi`; none where
    # `hi` is one or more, which no relative gap reaches.
    bar = hi >= 1 ? Inf :
        lambda1 + hi * blo <= blo ? lambda1 + hi * blo : lambda1 / (1 - hi)
    _soft_second_above(M, blocks, v1, lambda1, bar) &&
        return (p=1.0, d1=0.0, d2=0.0, v2=Float64[])
    low = _laplace_block_lowest(M, blocks, bar)
    (low === nothing || length(low.values) < 2) && return nothing
    k2 = _laplace_soft_partner(low.values)
    k2 == 0 && return (p=1.0, d1=0.0, d2=0.0, v2=Float64[])
    s = _laplace_soft_pair_slope(lambda1, low.values[k2], blo, lo, hi)
    return (p=s.p, d1=s.d1, d2=s.d2, v2=low.vectors[:, k2])
end

"""
    _soft_deflated_solve(eig, blocks, b)

`(M - lambda1 I)^+ b` for `b` orthogonal to `v1`, `eig` a
`_soft_smallest_eigenpair`: the fixed point of `x = P (M - sigma I)^-1 (b +
(lambda1 - sigma) x)`, `P` the projection off `v1`, which contracts at
`(lambda1 - sigma) / (lambda2 - sigma)`. `nothing` where it has not settled in
`_SOFT_INVERSE_ITERATIONS` steps.
"""
function _soft_deflated_solve(eig, blocks::Vector{CTSEMLaplaceBlock},
    b::Vector{Float64})
    v, F = eig.v, eig.F
    shift = eig.lambda - eig.sigma
    x = zeros(Float64, length(b))
    for _ in 1:_SOFT_INVERSE_ITERATIONS
        y = _soft_solve(F, blocks, b .+ shift .* x)
        y .-= v .* dot(v, y)
        change = maximum(abs.(y .- x))
        x = y
        change <= 1e-13 * max(maximum(abs, x), floatmin(Float64)) && return x
    end
    return nothing
end

"""
The centre node's floored complement (`_laplace_soft_quadrature_factored`):
`M`'s eigenpairs after the smallest, `(lambda1, v1)`, that lie below the
floor's `top`, and the `log f - log lambda` they add to the logdet: none where
the second eigenvalue is at least `top`. `nothing` where they cannot be had
from `M`'s blocks (`_laplace_block_lowest`).
"""
function _soft_centre_floor(M::CTSEMBlockMatrix{Float64}, blocks::Vector{CTSEMLaplaceBlock},
    v1::Vector{Float64}, lam1::Float64, top::Float64)
    d = length(v1)
    _soft_second_above(M, blocks, v1, lam1, top) &&
        return (values=Float64[], vectors=zeros(Float64, d, 0), logratio=0.0)
    low = _laplace_block_lowest(M, blocks, top)
    (low === nothing || length(low.values) < 2) && return nothing
    values = low.values[2:end]
    return (values=values, vectors=low.vectors[:, 2:end],
        logratio=sum(_soft_floor_logratio, values; init=0.0))
end

"""
A node's floored complement: the eigenpairs below the floor's `top` of `Mb`'s
complement to `v1` (`_soft_complement_lowest`), none where `Mb - top I`
factors, since its complement's eigenvalues are then no smaller (interlacing).
"""
function _soft_node_low_pairs(Mb::CTSEMBlockMatrix{Float64},
    blocks::Vector{CTSEMLaplaceBlock}, v1::Vector{Float64}, top::Float64)
    _soft_shifted_factor(Mb, blocks, top) === nothing ||
        return (values=Float64[], vectors=zeros(Float64, length(v1), 0))
    return _soft_complement_lowest(Mb, blocks, v1, top)
end

"""
    _laplace_soft_quadrature_factored(laplace, M, blocks, logdetM, g, u, objf, curvf)

`_laplace_soft_quadrature_term`'s Float64 value, past its gate, by block
factorizations (see the section comment), returned as the term returns it; or
`nothing` where the unit takes the dense rule: `M` not factoring at the mode
or a node's curvature at the node, one coordinate, or an eigenpair not to be
had from the blocks. Where the floor binds -- the centre's complement, `M`'s
eigenvalues after the first, or a node's complement has eigenvalues below its
top -- those eigenpairs carry it (`_soft_centre_floor`, `_soft_node_low_pairs`):
with `mu_k, w_k` the node complement's, the step on the floored complement is
the bordered step plus `sum_k (1 / f(mu_k) - 1 / mu_k) w_k w_k' grad`, and its
logdet the bordered logdet plus `sum_k (log f(mu_k) - log mu_k)`. `objf(z)` and `curvf(z)` are the unit objective and its block
curvature, `logdetM` the term's joint logdet and `g` the objective at `u`.
"""
function _laplace_soft_quadrature_factored(laplace::CTSEMLaplaceObjective,
    M::CTSEMBlockMatrix{Float64}, blocks::Vector{CTSEMLaplaceBlock}, logdetM::Float64,
    g::Float64, u::AbstractVector{Float64}, objf, curvf)
    d = length(u)
    d >= 2 || return nothing
    lo, hi = laplace.soft_blend_lo, laplace.soft_blend_hi
    F0 = _soft_shifted_factor(M, blocks, 0.0)
    F0 === nothing && return nothing
    eig = _soft_smallest_eigenpair(M, blocks, F0)
    eig === nothing && return nothing
    lam1, v1 = eig.lambda, eig.v
    pair = _soft_pair(M, blocks, v1, lam1, lo, laplace.soft_pair_lo, laplace.soft_pair_hi)
    pair === nothing && return nothing
    top = _laplace_soft_node_curvature_floor_top()
    # The centre's complement is M's other eigenpairs, and those below the
    # floor's top are floored: their `log f - log lambda` added to the logdet.
    centre = _soft_centre_floor(M, blocks, v1, lam1, top)
    centre === nothing && return nothing
    lap = g - logdetM / 2
    # The Laplace term floored as the nodes are, which the rule hands off to.
    Tc = lap - ((lam1 < top ? _soft_floor_logratio(lam1) : 0.0) + centre.logratio) / 2
    iszero(pair.p) && return (value=Tc, flagged=true, logdet_floor=false)
    w = _laplace_smoothstep_weight(lam1, lo, hi)
    iszero(w) &&
        return (value=_laplace_soft_handoff(lap, Tc, pair.p), flagged=true,
            logdet_floor=false)
    lam1c = max(lam1, 1.0)
    xs, ws = _gauss_hermite(3)
    terms = zeros(Float64, length(xs))
    for j in eachindex(xs)
        x = xs[j]
        h = if abs(x) < 1e-12
            g - (F0.logdet - log(lam1) + centre.logratio) / 2
        else
            ub = u .+ (sqrt(2) * x / sqrt(lam1c)) .* v1
            r = objf(ub)
            _laplace_soft_node_outside(r.value) && (terms[j] = -Inf; continue)
            Mb = curvf(ub)
            Fb = _soft_node_factor(Mb, blocks)
            Fb === nothing && return nothing
            low = _soft_node_low_pairs(Mb, blocks, v1, top)
            low === nothing && return nothing
            q = _soft_solve(Fb, blocks, v1)
            beta = dot(v1, q)
            y = _soft_solve(Fb, blocks, r.gradient)
            zz = ub .+ y .- q .* (dot(v1, y) / beta)
            ratio = 0.0
            # The floored eigenvalues' share of the step and of the logdet.
            for (k, mu) in enumerate(low.values)
                wk = view(low.vectors, :, k)
                zz .+= wk .* (_soft_floor_inverse_gap(mu) * dot(wk, r.gradient))
                ratio += _soft_floor_logratio(mu)
            end
            _laplace_soft_node_stepped(Float64(r.value), Float64(objf(zz).value)) -
                (Fb.logdet + log(abs(beta)) + ratio) / 2
        end
        terms[j] = h + log(ws[j]) + x^2
    end
    peak = maximum(terms)
    isfinite(peak) || return (value=NaN, flagged=true, logdet_floor=false)
    soft = peak + log(sum(exp.(terms .- peak))) - log(lam1c) / 2 - log(pi) / 2
    return (value=_laplace_soft_handoff(lap + w * (soft - lap), Tc, pair.p),
        flagged=true, logdet_floor=false)
end

"""
    _laplace_unit_reach(laplace, U, theta, Ls)

The raw positions unit `U`'s term can depend on, sorted, or `nothing` if a
member cannot be evaluated: every position some member's log likelihood reads,
from its gradient at the unit's mode -- a position the member's filter never
reads, another study's predictor effect at a predictor value of zero or an
item the member never answers, has a derivative of exactly zero there -- and
every population parameter of the model's levels, which shape the unit's
curvature whatever the gradient at one point says.
"""
function _laplace_unit_reach(laplace::CTSEMLaplaceObjective, U::Integer,
    theta::Vector{Float64}, Ls::Vector{<:AbstractMatrix})
    spec = laplace.spec
    units = laplace.units
    members = units.members[U]
    npar = length(theta)
    reach = fill(false, npar)
    aws = _laplace_workspace!(laplace, Float64, npar)
    grad = _laplace_scratch_vector!(laplace, Float64, npar, :reach_grad)
    shift = _laplace_scratch_vector!(laplace, Float64, npar, :reach_shift)
    u = laplace.modes[U]
    for m in eachindex(members)
        shifted = _laplace_member_values!(shift, theta, spec, Ls, u, units.offsets[U][m])
        loglik = _laplace_subject_value_gradient!(grad,
            laplace.objective.subject_objectives[members[m]], aws, shifted, nothing,
            _HYBRID_FULL)
        isfinite(loglik) || return nothing
        @inbounds for t in 1:npar
            iszero(grad[t]) || (reach[t] = true)
        end
    end
    for l in eachindex(spec.levels), t in _laplace_level_positions(spec, l)
        reach[t] = true
    end
    return findall(reach)
end

"""
    _laplace_soft_quadrature_unit_gradient(laplace, U, theta, curvature)

The gradient of a flagged unit's soft-quadrature term: by its reverse pass
(soft_quadrature_adjoint.jl), at a cost that does not grow with the parameter
count, and where that declines -- a value it reads is not finite -- by central
differences of the unit's term (`_laplace_unit_term_difference!`), at Float64.

What follows them is the oracle both are tested against
(`ctsem_set_soft_quadrature_adjoint!(false)`): ForwardDiff over the term, the inner
mode's first derivative from `_laplace_dual_unit_mode`, along the positions the
unit can depend on (`_laplace_unit_reach`) alone. It runs the whole rule under
a dual type of its own, a compile of the filter and its reverse pass at every
dual width the rule nests, so a fit never takes it (see
`_laplace_unit_gradient_fallback!`).
"""
function _laplace_soft_quadrature_unit_gradient(laplace::CTSEMLaplaceObjective, U::Integer,
    theta::Vector{Float64}, curvature)
    if _LAPLACE_SOFT_QUADRATURE_ADJOINT[]
        adjoint = _laplace_soft_quadrature_unit_adjoint(laplace, U, theta)
        adjoint === nothing || return adjoint
        gradient = zeros(Float64, length(theta))
        _laplace_unit_term_difference!(gradient, laplace, U, theta)
        return gradient
    end
    uhat = laplace.modes[U]
    # A repaired unit's factors are of a shifted curvature, which is not the
    # implicit function theorem's matrix; take the mode's derivative from the
    # unshifted one's eigendecomposition instead (it is nonsingular wherever
    # the mode moves smoothly, whatever its signature).
    # One assignment: `term_of` captures it (a captured local assigned more
    # than once is a `Core.Box`).
    dense_inverse = if laplace.mode_repaired[U]
        Ls0 = _laplace_popchols(theta, laplace.spec)
        E = _ctsem_symeig(_laplace_block_dense(_laplace_unit_curvature(laplace, U,
            theta, Ls0, uhat), laplace.units.blocks[U], length(uhat)))
        E.vectors * Diagonal(1 ./ E.values) * transpose(E.vectors)
    else
        nothing
    end
    term_of = function (x)
        S = eltype(x)
        wsd = _laplace_workspace!(laplace, S, length(x))
        Lsd = _laplace_popchols(x, laplace.spec)
        ud = if dense_inverse === nothing
            _laplace_dual_unit_mode(laplace, U, x, Lsd, uhat, curvature, wsd)
        else
            u0 = convert(Vector{S}, uhat)
            u0 .+ dense_inverse * _laplace_unit_objective_gradient(laplace, U, x,
                Lsd, u0, wsd).gradient
        end
        # `flagged`: the primal already scored this unit by the soft-direction quadrature,
        # so a filter-integrating objective need not decide the gate again.
        return _laplace_soft_quadrature_term(laplace, U, x, Lsd, ud, wsd; flagged=true).value
    end
    reach = _laplace_unit_reach(laplace, U, theta, _laplace_popchols(theta, laplace.spec))
    reach === nothing && return _ctsem_gradient(term_of, theta)
    term_along = function (y)
        S = eltype(y)
        x = Vector{S}(undef, length(theta))
        @inbounds for t in eachindex(theta)
            x[t] = theta[t]
        end
        @inbounds for (k, t) in enumerate(reach)
            x[t] = y[k]
        end
        return term_of(x)
    end
    gradient = zeros(Float64, length(theta))
    isempty(reach) && return gradient
    partial = _ctsem_gradient(term_along, theta[reach])
    @inbounds for (k, t) in enumerate(reach)
        gradient[t] = partial[k]
    end
    return gradient
end

"""
    _laplace_unit_gradient_fallback!(row, laplace, U, theta)

Unit `U`'s gradient where its own route failed -- a factorization the seeded
sweeps need, a sweep that came back non-finite, or the floored term's pass --
written into `row`, which it zeroes; `true` if it is finite.

Where the soft-direction quadrature is on and the unit's term is not the floor's bound, by
the soft-quadrature term's reverse pass (`_laplace_soft_quadrature_unit_adjoint`): for a unit the
rule did not flag, its curvature is above the gate and the pass returns the
plain Laplace term's gradient. It shares only the primal with the seeded
sweeps -- a dense eigendecomposition where they factor blocks -- so it is a
different route, not a retry. Otherwise, or where it declines, by central
differences of the unit's term (`_laplace_unit_term_difference!`).

Both run at types a Laplace fit has compiled, and only the failing unit is
redone. The fallback this replaced, `_laplace_nested_gradient` over every
unit, differentiated the whole objective under a closure's dual type: the
first time any unit failed in a session it compiled the filter and its reverse
pass again at that type and at the curvature's nested in it, and recorded in
the precompile workload (a guessing-asymptote shape whose 40 subjects set it
off once) it took the image's build from 11.8 to 17.0 GB on dev2.
"""
function _laplace_unit_gradient_fallback!(row::Vector{Float64},
    laplace::CTSEMLaplaceObjective, U::Integer, theta::Vector{Float64})
    fill!(row, 0.0)
    if _LAPLACE_PRIOR_FLOOR[] && laplace.soft_directions === :quadrature &&
            !laplace.logdet_floored[U] && !_laplace_block_soft_on(laplace, U)
        g = _laplace_soft_quadrature_unit_adjoint(laplace, U, theta)
        if g !== nothing && all(isfinite, g)
            row .= g
            return true
        end
    end
    return _laplace_unit_term_difference!(row, laplace, U, theta)
end

# The relative step of `_laplace_unit_term_difference!`: the term is found to
# the inner solve's precision, so a central difference at 1e-5 is accurate to
# about 1e-9 of the term's scale, well inside what a fallback needs.
const _LAPLACE_DIFFERENCE_STEP = 1e-5

"""
    _laplace_unit_term_difference!(row, laplace, U, theta)

Unit `U`'s term differentiated by central differences along the positions it
can depend on (`_laplace_unit_reach`; the rest of `row` is zero), `true` if
every difference is finite and `row` all `NaN` otherwise. At each displaced
point the unit's mode is found by Newton from its mode at `theta`, so in the
same basin, and the term scored as the objective scores it
(`_laplace_unit_primal`): `2 length(reach)` mode solves of one unit, at
Float64 -- no dual type, so nothing to compile. The unit's cached curvature is
put back at `theta` afterwards; its mode is never moved.
"""
function _laplace_unit_term_difference!(row::Vector{Float64},
    laplace::CTSEMLaplaceObjective, U::Integer, theta::Vector{Float64})
    fill!(row, 0.0)
    Ls = _laplace_popchols(theta, laplace.spec)
    reach = _laplace_unit_reach(laplace, U, theta, Ls)
    if reach === nothing
        fill!(row, NaN)
        return false
    end
    start = copy(laplace.modes[U])
    x = copy(theta)
    ok = true
    for t in reach
        h = _LAPLACE_DIFFERENCE_STEP * max(1.0, abs(theta[t]))
        x[t] = theta[t] + h
        up = _laplace_unit_term_near(laplace, U, x, start)
        x[t] = theta[t] - h
        down = _laplace_unit_term_near(laplace, U, x, start)
        x[t] = theta[t]
        row[t] = (up - down) / (2 * h)
        if !isfinite(row[t])
            ok = false
            break
        end
    end
    _laplace_unit_primal(laplace, U, theta, Ls, laplace.modes[U],
        _laplace_workspace!(laplace, Float64, length(theta)))
    ok || fill!(row, NaN)
    return ok
end

"""Unit `U`'s term at `x`, its mode found by Newton from `start` (`NaN` if not)."""
function _laplace_unit_term_near(laplace::CTSEMLaplaceObjective, U::Integer,
    x::Vector{Float64}, start::Vector{Float64})
    Ls = _laplace_popchols(x, laplace.spec)
    aws = _laplace_workspace!(laplace, Float64, length(x))
    u = start
    if !isempty(start)
        r = _laplace_newton_unit_mode(laplace, U, x, Ls, aws, start)
        r.converged || return NaN
        u = r.u
    end
    return Float64(_laplace_unit_primal(laplace, U, x, Ls, u, aws).term)
end

"""
    _laplace_unit_term(laplace, U, values, Ls, u, aws)

`g_U(u) - logdet(-d2 g_U/du du) / 2`: unit `U`'s contribution to the
approximated log marginal likelihood.

The `(2*pi)^(d/2)` the Laplace approximation produces cancels the
`(2*pi)^(-d/2)` in the standard-normal density of `u`, so no dimension-dependent
constant appears here whatever the unit's size.
"""
_laplace_unit_term(laplace::CTSEMLaplaceObjective, U::Integer,
    values::AbstractVector{T}, Ls::Vector{<:AbstractMatrix}, u::AbstractVector{T},
    aws) where {T} = _laplace_unit_primal(laplace, U, values, Ls, u, aws).term

"""
One unit's mode and primal into the evaluation's records: its factorization
and curvature, which the gradient phase reads, its flags, and its term -- or,
when the term is not finite, the slot's failure. `false` then. A function of
its own because `aws` is a slot's and untyped, so the call is a dynamic
dispatch: made here once, everything inside is static, where before the mode
solve's and the primal's results each came back boxed through one.
"""
function _laplace_store_unit_primal!(laplace::CTSEMLaplaceObjective, U::Integer,
    theta::Vector{Float64}, Ls, aws, primal_curvature, primal_matrices,
    primal_soft_quadrature, unit_loglik, chunk_ok, chunk_bad; retain::Bool=_LAPLACE_WARM_START[],
    combo=nothing)
    b0 = _laplace_mark()
    # A unit with no coordinate has no mode to solve: the primal is its value.
    given = if laplace.units.dims[U] == 0
        _laplace_record_empty_mode!(laplace, U)
        nothing
    else
        _laplace_solve_unit_mode!(laplace, U, theta, Ls, aws; retain=retain).final
    end
    _laplace_charge!(_LAPLACE_BYTES_MODE, b0)
    _laplace_keep_final!(laplace, U, given)
    U <= length(laplace.mode_values) && (laplace.mode_values[U] = theta)
    primal = _laplace_unit_primal(laplace, U, theta, Ls, laplace.modes[U], aws;
        given=given)
    # A wide nested unit's curvature is the slot's scratch, which scoring its
    # other maxima overwrites: kept for the gradient, it is a copy.
    others = combo !== nothing && isfinite(primal.term) &&
        (!isempty(laplace.alt_modes[U]) || !isempty(laplace.block_modes[U]))
    others && (primal = merge(primal, (M=_laplace_copy_blockmatrix(primal.M),)))
    laplace.mode_repaired[U] = primal.fac.repaired
    primal_curvature[U] = (primal.fac.factors, primal.fac.coupling)
    primal_matrices[U] = primal.M
    laplace.logdet_floored[U] = primal.floored
    primal_soft_quadrature[U] = primal.soft_quadrature
    term = primal.term
    # A unit with other maxima (`alt_modes`) is scored by the sum over them
    # (`_laplace_mode_sum`); its records are the largest term's, and `combo`
    # keeps what the gradient needs where more than one mode is summed.
    top = nothing
    lead = primal
    if others && !isempty(laplace.alt_modes[U])
        s = _laplace_mode_sum(laplace, U, theta, Ls, aws, primal)
        p = s.prims[s.dominant]
        laplace.mode_repaired[U] = p.fac.repaired
        primal_curvature[U] = (p.fac.factors, p.fac.coupling)
        primal_matrices[U] = p.M
        laplace.logdet_floored[U] = p.floored
        primal_soft_quadrature[U] = p.soft_quadrature
        term = s.value
        lead = p
        # Where one share takes the whole term its gradient is that mode's,
        # by the unit's own route.
        count(>(0), s.pi) > 1 && (top = s)
    end
    # A nested unit's blocks then add their own maxima's combinations
    # (`_laplace_block_sums`), against the unit's maximum of largest weight.
    if others && isfinite(term) && !isempty(laplace.block_modes[U]) &&
            !_laplace_joint_hybrid(laplace) && isfinite(lead.term)
        zlead = copy(laplace.modes[U])
        bs = _laplace_block_sums(laplace, U, theta, Ls, aws, zlead, Float64(lead.term),
            lead.M)
        if bs !== nothing
            term += bs.value
            if !isempty(bs.blocks)
                Mf = _laplace_copy_blockmatrix(lead.M)
                for D in Mf.diag
                    _laplace_symmetrise!(D)
                end
                combo[U] = (top=top, blocks=bs.blocks,
                    lead=(z=zlead, M=lead.M, fac=lead.fac,
                        soft_quadrature=lead.soft_quadrature, floored=lead.floored,
                        F=_soft_shifted_factor(Mf, laplace.units.blocks[U], 0.0)))
                top = nothing
            end
        end
    end
    top === nothing || (combo[U] = top)
    # Written either way, so a caller can name the unit whose term failed
    # (`_laplace_point_failure`) rather than read the 0 it started at.
    unit_loglik[U] = term
    if !isfinite(term)
        chunk_ok[_laplace_slot()] = false
        chunk_bad[_laplace_slot()] = term
        return false
    end
    return true
end

"""
    _laplace_unit_primal(laplace, U, values, Ls, u, aws)

Unit `U`'s term at `u` as the objective scores it, and what the gradient reads
from the way there: `(term, M, fac, soft_quadrature, floored)`, the curvature `M` (shifted
in place where `fac` repaired it), its factorization, whether the soft-direction quadrature
scored the unit, and whether the term is the prior floor's bound. The one
definition: the evaluation's primal, `_laplace_unit_term`, and the inner
solve's choice between modes (`_laplace_probe_modes`) all take it from here, so
a unit cannot be scored one way when its mode is chosen and another when it is
summed. They were three before, and the third returned `NaN` for a curvature
the primal repairs and scores by the soft-direction quadrature's soft directions.

Under the soft-direction quadrature, deviations the filter integrates (`CTSEMHybrid`) need the
joint curvature's gate, whose cross terms the same curvature pass gives
(`CTSEMHybridCross`).
"""
function _laplace_unit_primal(laplace::CTSEMLaplaceObjective, U::Integer,
    values::AbstractVector{T}, Ls::Vector{<:AbstractMatrix}, u::AbstractVector{T},
    aws; given=nothing) where {T}
    blocks = laplace.units.blocks[U]
    soft_quadrature_on = _LAPLACE_PRIOR_FLOOR[] && laplace.soft_directions === :quadrature
    b0 = _laplace_mark()
    cross = (soft_quadrature_on && !isempty(u) && _laplace_joint_hybrid(laplace)) ?
        _hybrid_cross!(laplace, T, length(u), length(laplace.units.members[U])) :
        nothing
    # Asserted, as in `_laplace_newton_unit_mode`.
    # `given`: the exact curvature the inner solve formed at `u` to end on
    # (`_laplace_newton_unit_mode`), not when the hybrid's soft-direction quadrature needs its cross
    # terms from the same pass.
    M = isempty(u) ? CTSEMBlockMatrix(T, blocks) :
        (T === Float64 && given !== nothing && cross === nothing) ?
            given::CTSEMBlockMatrix{T} :
        _laplace_unit_curvature(laplace, U, values, Ls, u;
            hook=cross)::CTSEMBlockMatrix{T}
    _laplace_charge!(_LAPLACE_BYTES_CURV, b0)
    fac = _laplace_factor_repaired!(M, blocks)
    ok, logdetM = fac.ok, fac.logdet
    b0 = _laplace_mark()
    # The gradient into the slot's: only this call and the soft-quadrature term below
    # read it, and neither keeps it.
    inner = isempty(u) ?
        _laplace_unit_loglik_value(laplace, U, values, Ls, u, aws,
            _laplace_scratch_vector!(laplace, T, 0, :primal_grad)) :
        _laplace_unit_objective_gradient(laplace, U, values, Ls, u, aws,
            _laplace_scratch_vector!(laplace, T, length(u), :primal_grad))
    _laplace_charge!(_LAPLACE_BYTES_OBJ, b0)
    # The joint curvature's logdet: the profile's plus the filter-integrated
    # deviations' (`CTSEMHybrid`), before the floor or the gate reads it.
    ok && (logdetM += 2 * inner.hlogdet)
    floored = ok && _LAPLACE_PRIOR_FLOOR[] && logdetM < 0
    soft_quadrature = false
    term = if !isfinite(inner.value)
        inner.value
    elseif isempty(u)
        inner.value - inner.hlogdet
    elseif ok
        inner.value - _laplace_prior_floor_logdet(logdetM) / 2
    else
        T(NaN)
    end
    # A nested unit's leaves integrate their own soft directions
    # (laplace_blocksoft.jl); the whole unit's rule below where a piece cannot
    # be scored. Where its curvature does not factor, its pivots are floored
    # instead (`_laplace_pivot_floor_term`): the whole unit's rule would take
    # it densely, at its width cubed.
    if soft_quadrature_on && !isempty(u) && isfinite(inner.value) &&
            _laplace_block_soft_on(laplace, U)
        fac.repaired &&
            return (term=_laplace_pivot_floor_term(laplace, U, values, Ls, u, aws, inner),
                M=M, fac=fac, soft_quadrature=true, floored=false)
        if ok
            bs = _laplace_block_soft_term(laplace, U, values, Ls, u, aws, M, logdetM,
                inner)
            bs === nothing ||
                return (term=bs.term, M=M, fac=fac, soft_quadrature=bs.active,
                    floored=false)
        end
    end
    if soft_quadrature_on && ok && !isempty(u) && isfinite(inner.value)
        # The factorization shifted a repaired `M` in place, so the soft-quadrature term
        # gets the curvature afresh and factors it itself.
        g = fac.repaired ?
            _laplace_soft_quadrature_term(laplace, U, values, Ls, u, aws;
                M=_laplace_unit_curvature(laplace, U, values, Ls, u), inner=inner) :
            _laplace_soft_quadrature_term(laplace, U, values, Ls, u, aws; M=M,
                logdetM=logdetM, inner=inner, cross=cross)
        if g.flagged
            term = g.value
            soft_quadrature = true
            # Scored by the soft-direction quadrature, not floored: the diagnostics count
            # `logdet_floored` as "the term is a bound".
            floored = false
        elseif !g.logdet_floor && !fac.repaired
            # Cleared by the gate: plain Laplace, no floor, and so the ordinary
            # seeded gradient rather than the floored one.
            term = inner.value - logdetM / 2
            floored = false
        end
    end
    return (term=term, M=M, fac=fac, soft_quadrature=soft_quadrature, floored=floored)
end

################################################################################
# The exact outer gradient, in O(members) reverse sweeps per unit
################################################################################
#
# The straightforward way to differentiate the Laplace term is to run
# `ForwardDiff` over the whole of it, which is what `_laplace_nested_gradient`
# below still does. That costs `O(npar * k)` reverse sweeps per unit -- `npar`
# outer forward directions, each carrying `k` more for the inner curvature --
# and it is the dominant cost of a Laplace fit.
#
# It is avoidable, and the identity that avoids it is worth stating plainly.
# Write `M = -H` and `C = inv(M)`, and note that for *fixed* vectors `q_r` with
# `sum_r q_r q_r' = C`,
#
#     tr(C dH/dx) = sum_r  q_r' (dH/dx) q_r  =  sum_r d/dx ( q_r' H q_r )
#
# Holding `q_r` fixed is legitimate: the identity needs `C`'s value at the
# current point, not its derivative. And `q' H q` is a *directional* second
# derivative -- so seeding one direction with a second-order dual and running
# the engine's ordinary reverse pass returns its gradient with respect to every
# parameter at once, because reverse differentiation in the parameters and
# forward differentiation in the seed commute.
#
# With one level that is the whole story. `C` is a `k x k` block per subject,
# `psi := tr(C H) = tr(W A) - tr(C)` for `W = L C L'` and `A` the log
# likelihood's Hessian on the varying positions, and factoring `W = Q Q'` gives
# `k` sweeps along the columns of `Q` plus one more along `L s` for the term
# carrying the mode's own dependence.
#
# Across a *unit* the piece that made that work does not survive unaltered. `C`
# is now the inverse of an arrow matrix and is dense: a direction built from it
# has mass in every member's block, so seeding one would cost a sweep per
# member and the saving would evaporate.
#
# What rescues it is that `dH/dtheta` is block *sparse* even though `C` is not.
# With `A = I - M` the log likelihood's curvature in `u` space,
#
#     psi := tr(C A) = sum_b tr(C[b,b] A[b,b]) + 2 sum_b sum_a tr(C[a,b] A[b,a])
#
# so only the selected entries of `C` appear -- exactly what
# `_laplace_selected_inverse` returns -- and every term involving block `b`
# needs only `b`'s own members. A member outside `b` has no dependence on `u_b`
# at all, so its contribution to both `A[b,b]` and `A[b,a]` is structurally
# zero. Seeding a subject block therefore costs one sweep however large the
# study is, and one level is just the case where every unit is a single block
# with no ancestors and the cross terms vanish.
#
# Summed member by member, the diagonal and cross terms a member reaches are
# one trace, `tr(C_m A_m)` over its chain of blocks (`C_m` the selected
# inverse there), so a factor of `C_m` makes all of them second directional
# derivatives along its columns (`_laplace_member_chain_trace!`), which jets
# (`CTSEMTraceJet`) carry `_CTSEM_JET_WIDTH` a sweep.
#
# Directions are taken in *parameter* space throughout, and that is not a
# detail: a direction in `u` space moves with `L(theta)` while a
# parameter-space one does not, which is what keeps the bookkeeping finite. The
# price is that `L`'s own derivative reappears as an explicit set of trace
# terms, handled at the end of the assembly.

# The seed's tag: the tests' dual oracles seed the first-order sweeps with it
# (test/dual_oracles.jl), where production takes them by hand.
struct _LaplaceSeedInner end

# Their order among other tags, which ForwardDiff asks whenever duals of two
# tags meet (`a ≺ b`: `Dual{b}` goes outside `Dual{a}`). A bare tag type has
# none, so any meeting threw `DualMismatchError`: a categorical row's moment
# Jacobian (`CTSEMNestedTag`) reading a seeded value it did not seed itself,
# in the sweep that gives a Laplace fit's per-unit scores, and the seeds
# inside the forward Jacobian that is that sweep's fallback. The seeds go
# outside an ordinary tag (they perturb a point that tag's differentiation is
# at), inside the nested one (which differentiates within whatever reaches it).
const _LaplaceSeedTag = Type{_LaplaceSeedInner}
ForwardDiff.:≺(::Type{<:ForwardDiff.Tag}, ::_LaplaceSeedTag) = true
ForwardDiff.:≺(::_LaplaceSeedTag, ::Type{<:ForwardDiff.Tag}) = false
ForwardDiff.:≺(::Type{ForwardDiff.Tag{CTSEMNestedTag,V}}, ::_LaplaceSeedTag) where {V} =
    false
ForwardDiff.:≺(::_LaplaceSeedTag, ::Type{ForwardDiff.Tag{CTSEMNestedTag,V}}) where {V} =
    true

"""
    _laplace_run_members(body, laplace, members)

Run `body(c, m)` for every member, over whatever the calling task's pool band
holds. Serial when that band is one slot wide or there is little to divide, in
which case every call uses the caller's own slot and nothing is spawned.
"""
function _laplace_run_members(body, laplace::CTSEMLaplaceObjective, members)
    return _laplace_parallel(laplace, 1:length(members)) do c
        body(c, @inbounds members[c])
    end
end

"""
    _laplace_unit_seeded_gradient(laplace, U, values, Ls, u, members, d1)

One reverse sweep over the given members, each evaluated at *its own* shifted
parameter vector with a seed direction added.

The per-member shift is the whole reason this cannot seed a single shared
vector: members of a unit differ precisely by their random effects. The seed
direction is in raw-parameter space and is the same for every member, which
is what lets one sweep serve them all.

Results are returned *per member* rather than summed, as `npar x length(members)`
matrices whose columns follow `members`. Summing is what the caller usually
wants, but not always: every quantity attached to a block needs the members
under that block and no others, and once summed they cannot be separated again.

`d0` is the ordinary gradient and `d1c` its derivative along `d1`. Second
directional derivatives are the jets' (`_laplace_unit_jet_gradient`).

Given a matrix `D`, the derivatives along each of its first `nd` columns
(at most `_laplace_seeded_lanes`) from the same sweep, a lane each: `d1c` is
then `npar x (nm nd)`, direction `w`'s an `npar x nm` block from column
`(w - 1) nm + 1`. Directions that do not depend on each other's results are
swept together: a sweep's cost is mostly its values, not its lanes.
"""
_laplace_unit_seeded_gradient(laplace::CTSEMLaplaceObjective, U::Integer,
    values::Vector{Float64}, Ls::Vector{Matrix{Float64}}, u::Vector{Float64},
    members, d1::Vector{Float64}) =
    _laplace_unit_seeded_gradient(laplace, U, values, Ls, u, members, reshape(d1, :, 1), 1)

# `mode`: what each member's filter returns for the deviations it integrates
# (`CTSEMHybridBuffers`), their profile by default, as the Laplace gradient
# takes them; a rule placed at every evaluation differentiates their exact
# integral (`_HYBRID_FULL`, `laplace_placed.jl`).
function _laplace_unit_seeded_gradient(laplace::CTSEMLaplaceObjective, U::Integer,
    values::Vector{Float64}, Ls::Vector{Matrix{Float64}}, u::Vector{Float64},
    members, D::AbstractMatrix{Float64}, nd::Int; mode::Int=_laplace_hmode(laplace))
    # The switch folds to a constant, so with counting off this is a plain call
    # and the try/finally below is not compiled at all. It is a sweep: the
    # assembly runs thousands per gradient.
    _LAPLACE_COUNT_BYTES || return _laplace_unit_seeded_gradient_(laplace, U,
        values, Ls, u, members, D, nd, mode)
    bs = _laplace_mark()
    try
        return _laplace_unit_seeded_gradient_(laplace, U, values, Ls, u,
            members, D, nd, mode)
    finally
        _laplace_charge!(_LAPLACE_BYTES_SWEEP, bs)
    end
end

function _laplace_unit_seeded_gradient_(laplace::CTSEMLaplaceObjective, U::Integer,
    values::Vector{Float64}, Ls::Vector{Matrix{Float64}}, u::Vector{Float64},
    members, D::AbstractMatrix{Float64}, nd::Int, mode::Int=_laplace_hmode(laplace))

    # By the hand-coded second order (`_tan_laplace_seeded`).
    return _tan_laplace_seeded(laplace, U, values, Ls, u, members, D, nd; mode=mode)
end

"""How many directions one seeded sweep carries: the curvature context's lanes."""
_laplace_seeded_lanes(laplace::CTSEMLaplaceObjective) =
    ForwardDiff.npartials(_laplace_curvature_dual(laplace))

"""
    _laplace_unit_jet_gradient(laplace, U, values, Ls, u, members, D, ndirs)

One reverse sweep over the given members at `CTSEMTraceJet{W}`, `W` the
width `_ctsem_jet_width(ndirs)`, seeded along the first `ndirs` columns of `D`
(raw-parameter directions, the rest of the width zero): for each member, as
`npar x length(members)` matrices, the gradient (`d0`) and the sum over the
directions of its second directional derivatives (`dS`), in one pass.
"""
_laplace_unit_jet_gradient(laplace::CTSEMLaplaceObjective, U::Integer,
    values::Vector{Float64}, Ls::Vector{Matrix{Float64}}, u::Vector{Float64},
    members, D::Matrix{Float64}, ndirs::Int; mode::Int=_laplace_hmode(laplace)) =
    _ctsem_jet_width(ndirs) == _CTSEM_JET_NARROW ?
        _laplace_unit_jet_gradient(laplace, U, values, Ls, u, members, D, ndirs,
            Val(_CTSEM_JET_NARROW), mode) :
        _laplace_unit_jet_gradient(laplace, U, values, Ls, u, members, D, ndirs,
            Val(_CTSEM_JET_WIDTH), mode)

# `mode` as for `_laplace_unit_seeded_gradient`.
function _laplace_unit_jet_gradient(laplace::CTSEMLaplaceObjective, U::Integer,
    values::Vector{Float64}, Ls::Vector{Matrix{Float64}}, u::Vector{Float64},
    members, D::Matrix{Float64}, ndirs::Int, ::Val{W},
    mode::Int=_laplace_hmode(laplace)) where {W}
    ndirs <= W || throw(ArgumentError("$(ndirs) directions for a jet of width $(W)"))
    _CTSEM_OPCOUNT.sweep_jet[] += length(members)
    # By the hand-coded sweeps with second parts (`_tan_laplace_jet`).
    return _tan_laplace_jet(laplace, U, values, Ls, u, members, D, ndirs,
        CTSEMTraceJet{W}; mode=mode)
end

# Whether one member's pass came out finite, deep. The sweeps' workspace is a
# slot's, which `_laplace_workspace!` cannot type, so the pass is a dynamic call:
# returning its dual log likelihood boxed it, once per member per sweep, where a
# `Bool` comes back as itself.
_laplace_member_pass_finite!(gradient, subject_objective, aws, x) =
    _laplace_finite(_laplace_subject_value_gradient!(gradient, subject_objective,
        aws, x))

# Deep: `isfinite` on a dual tests only its value, and a sweep's whole point
# is the partials. Testing the value alone is what let a NaN derivative travel
# from a unit whose predicted variance had collapsed all the way into the
# assembled gradient, where it was indistinguishable from a bad trial point.
@inline _laplace_finite(x::Real) = isfinite(x)
@inline _laplace_finite(x::ForwardDiff.Dual) = _finite_deep(x)

"""
    _laplace_level_chol_solves(spec, Ls, dL)

`Ls[l] \\ dL[l][t]` for every level `l` and parameter `t`, as
`_laplace_seeded_unit_gradient!` takes it; `nothing` where some level's `L` is
not square (`_laplace_square_roots`), whose units take the other route
(`needV`) there. No unit
changes it, so it is solved once per evaluation: solved by each unit, the
general `\\` was an LAPACK factorization -- and its process-wide lock -- per
unit and parameter, nearly every lock sample left in a Laplace gradient or
Hessian at eight threads (dev1).
"""
_laplace_level_chol_solves(spec, Ls, dL) = !_laplace_square_roots(spec) ? nothing :
    [[Ls[l] \ dL[l][t] for t in eachindex(dL[l])] for l in eachindex(dL)]

# The partitioned inner solve's buffers for a solve that runs none: never
# written, so one of each is enough.
const _LAPLACE_NO_CHAINS = Float64[]
const _LAPLACE_NO_CHAIN_START = Int[]

# `levelsweeps` for a unit that needs none: never written, so one is enough.
const _LAPLACE_NO_LEVELSWEEPS = Vector{Matrix{Float64}}[]

"""
    _laplace_member_chains(blocks, nmem)

Each member's blocks, outermost first: the innermost block holding it (the
first in block order, which puts descendants before ancestors) and that
block's ancestors.
"""
function _laplace_member_chains(blocks::Vector{CTSEMLaplaceBlock}, nmem::Int)
    leaf = zeros(Int, nmem)
    for (b, block) in enumerate(blocks), m in block.members
        leaf[m] == 0 && (leaf[m] = b)
    end
    return [leaf[m] == 0 ? Int[] : sort!(vcat(leaf[m], blocks[leaf[m]].ancestors);
        rev=true) for m in 1:nmem]
end

"""
    _laplace_ti_block(units, U, block)

`(m, layout)` where `block` is member `m`'s own block holding missing TI
values after the subject level's coordinates (`CTSEMMemberLayout`), and
`nothing` for every other block.
"""
@inline function _laplace_ti_block(units::CTSEMLaplaceUnits, U::Integer,
    block::CTSEMLaplaceBlock)
    (block.level == 1 && length(block.members) == 1) || return nothing
    m = block.members[1]
    lay = units.offsets[U][m]
    (_laplace_nti(lay) > 0 && lay[1] == block.offset) || return nothing
    return (m, lay)
end

"""
    _laplace_member_shift!(dir, spec, Ls, blocks, chain, s, layout)

`sum_b L_b s_b` over a member's blocks, scattered onto the raw parameters: the
shift its whole chain imposes along `s`. Levels can move the same parameters
(a drift varying by person and by study), so the blocks add. The member's
missing TI values (`layout`, its `CTSEMMemberLayout`) add theirs at their own
positions.
"""
function _laplace_member_shift!(dir::Vector{Float64}, spec, Ls::Vector{Matrix{Float64}},
    blocks::Vector{CTSEMLaplaceBlock}, chain::Vector{Int}, s::AbstractVector{Float64},
    layout::AbstractVector{Int})
    fill!(dir, 0.0)
    for c in chain
        l = blocks[c].level
        rho = spec.levels[l].re_index
        L = Ls[l]
        off = blocks[c].offset
        # The level's own coordinates: a subject block is wider by the
        # subject's missing TI values, which follow them.
        @inbounds for p in eachindex(rho)
            acc = 0.0
            for q in 1:size(L, 2)
                acc += L[p, q] * s[off + q]
            end
            dir[rho[p]] += acc
        end
    end
    _laplace_ti_direction!(dir, layout, s)
    return dir
end

"""
    _laplace_member_chain_trace!(Pm, llvm, seen, laplace, U, values, Ls, u, blocks,
                                 Cdiag, Ccoup, isactive, chain, m)

Member `m`'s share of `psi = tr(C A)` and its gradient, for a member under nested
blocks (`chain`, outermost first): `tr(C_m A_m)` over the chain's active
coordinates, `C_m` the selected inverse there -- each block's diagonal and its
couplings to its ancestors, which is all the selected inverse holds -- and
`A_m` the member's curvature. Summed over members that is every block's
diagonal term and every cross term at once. With `C_m = U'U` (the engine's
upper factor, the outermost block's coordinates first) the trace is the sum of
second directional derivatives along `U`'s rows in parameter space, a jet's
lanes; ordered so, the innermost block's rows move its own coordinates alone.

Taken block by block with the cross terms by polarisation, as until
2026-11-24, a person under a study took their own block's jets, two more for
each ancestor along directions moving both levels, and a share of each
ancestor's: on the affect pilot's study units the gradient was five times its
people's as single units, the cross jets moving the study's random drift.
"""
function _laplace_member_chain_trace!(Pm::Matrix{Float64}, llvm::Matrix{Float64},
    seen::Vector{Bool}, laplace::CTSEMLaplaceObjective, U::Integer,
    values::Vector{Float64}, Ls::Vector{Matrix{Float64}}, u::Vector{Float64},
    blocks::Vector{CTSEMLaplaceBlock}, Cdiag, Ccoup, isactive::Vector{Bool},
    chain::Vector{Int}, m::Int)
    spec = laplace.spec
    npar = length(values)
    nc = length(chain)
    layout = laplace.units.offsets[U][m]
    # Each chain block's slot among an inner block's ancestors, for the
    # couplings: `slot[i, j]` for chain blocks i inner of j.
    slot = _laplace_scratch_matrix!(laplace, Int, nc, nc, :mc_slot)
    @inbounds for i in 1:nc, j in 1:nc
        slot[i, j] = chain[i] < chain[j] ?
            something(findfirst(==(chain[j]), blocks[chain[i]].ancestors), 0) : 0
    end
    # The chain's active coordinates, outermost first: chain position and
    # position in the block.
    cp = empty!(_laplace_scratch_vector!(laplace, Int, 0, :mc_cp))
    cj = empty!(_laplace_scratch_vector!(laplace, Int, 0, :mc_cj))
    for (i, c) in enumerate(chain)
        off = blocks[c].offset
        for j in 1:blocks[c].size
            isactive[off + j] || continue
            push!(cp, i); push!(cj, j)
        end
    end
    dm = length(cp)
    dm == 0 && return true
    Cm = _laplace_scratch_matrix!(laplace, Float64, dm, dm, :mc_C)
    @inbounds for i2 in 1:dm, i1 in 1:i2
        p1, j1, p2, j2 = cp[i1], cj[i1], cp[i2], cj[i2]
        c1, c2 = chain[p1], chain[p2]
        Cm[i1, i2] = if c1 == c2
            (Cdiag[c1][j1, j2] + Cdiag[c1][j2, j1]) / 2
        elseif c1 < c2
            slot[p1, p2] > 0 || return false
            Ccoup[c1][slot[p1, p2]][j1, j2]
        else
            slot[p2, p1] > 0 || return false
            Ccoup[c2][slot[p2, p1]][j2, j1]
        end
    end
    _ctsem_cholesky!(Cm, dm) || (_LAPLACE_DIAG[] = 11; return false)
    W = _CTSEM_JET_WIDTH
    Dj = _laplace_scratch_matrix!(laplace, Float64, npar, W, :mc_jetdirs)
    mv = _laplace_scratch_vector!(laplace, Int, 1, :mc_member)
    mv[1] = m
    j0 = 0
    while j0 < dm
        nd = min(W, dm - j0)
        fill!(view(Dj, :, 1:nd), 0.0)
        @inbounds for jj in 1:nd
            j = j0 + jj
            for z in j:dm
                w = Cm[j, z]
                iszero(w) && continue
                c = chain[cp[z]]
                l = blocks[c].level
                rho = spec.levels[l].re_index
                L = Ls[l]
                q = cj[z]
                if q > size(L, 2)
                    # One of the member's missing TI values (`CTSEMMemberLayout`).
                    t = q - size(L, 2)
                    Dj[layout.ti_pos[t], jj] += w * layout.ti_sigma[t]
                    continue
                end
                for pp in eachindex(rho)
                    Dj[rho[pp], jj] += w * L[pp, q]
                end
            end
        end
        jpass = _laplace_unit_jet_gradient(laplace, U, values, Ls, u, mv, Dj, nd)
        jpass.ok || (_LAPLACE_DIAG[] = 12; return false)
        (all(isfinite, jpass.dS) && all(isfinite, jpass.d0)) ||
            (_LAPLACE_DIAG[] = 13; return false)
        @inbounds for t in 1:npar
            Pm[t, m] += jpass.dS[t, 1]
            seen[m] || (llvm[t, m] = jpass.d0[t, 1])
        end
        seen[m] = true
        j0 += nd
    end
    return true
end

"""
    _laplace_seeded_unit_gradient!(out, laplace, U, values, Ls, dL, dLsolved, M,
                                   factors, elim)

Accumulate unit `U`'s exact contribution to `dT/dtheta` into `out`, in a number
of sweeps proportional to the unit's members rather than to the parameter count.
`dLsolved` is `_laplace_level_chol_solves(spec, Ls, dL)`.

    dT/dtheta = dg/dtheta + [ dpsi/dtheta + s' B ] / 2

with `psi = tr(C A)`, `s = C dpsi/du` and `B = d2g/du dtheta` carrying the
mode's own dependence through `duhat/dtheta = C B`. The envelope theorem is what
removes `uhat` from the first term and leaves it only inside `psi`.

Two facts make the assembly finite. Directions are taken in *parameter* space,
because a direction in `u` space moves with `L(theta)` and a parameter-space one
does not; the price is that `L`'s own derivative reappears as the explicit terms
at the end. And every quantity that belongs to a block is built from that
block's members alone -- a member outside block `b` has no dependence on `u_b`,
so it contributes nothing to `A[b,b]` or `A[b,a]`, and folding it in is simply
wrong rather than merely wasteful. That is why the sweeps return per-member
results: summed, they could not be taken apart again.

Returns `false` if any sweep or factorization failed, so the caller can fall
back rather than proceed on a partial answer.
"""
function _laplace_seeded_unit_gradient!(out::Vector{Float64},
    laplace::CTSEMLaplaceObjective, U::Integer, values::Vector{Float64},
    Ls::Vector{Matrix{Float64}}, dL::Vector{Vector{Matrix{Float64}}},
    dLsolved, M::CTSEMBlockMatrix{Float64}, factors, elim)

    spec = laplace.spec
    units = laplace.units
    blocks = units.blocks[U]
    npar = length(values)
    d = units.dims[U]
    nmem = length(units.members[U])
    uhat = laplace.modes[U]
    # Every working array below is the calling slot's, cached by shape
    # (`_laplace_scratch_vector!`), or a worker's own where the member loops
    # divide: built afresh, they were most of what a Laplace gradient
    # allocated, once per unit, block and population parameter.
    zerodir = fill!(_laplace_scratch_vector!(laplace, Float64, npar, :sg_zero), 0.0)
    # Inactive coordinates (`CTSEMLaplaceUnits`): nothing depends on them, so
    # their curvature rows are the identity with no coupling, their columns of
    # the factor of C below are basis vectors, and a sweep along one moves only
    # effects no member here can see -- exactly zero, and skipped.
    act = _laplace_active_columns(laplace, U)
    isactive = fill!(_laplace_scratch_vector!(laplace, Bool, d, :sg_active), true)
    if act !== nothing
        fill!(isactive, false)
        @inbounds for c in act
            isactive[c] = true
        end
    end

    # No random effects anywhere in this unit: there is no integral, the term
    # is the plain log likelihood, and one ordinary reverse sweep is the whole
    # gradient. Returning early without it would silently contribute nothing.
    if d == 0
        # With deviations the filter integrates (`CTSEMHybrid`), the term is
        # their integral, so the gradient is the integral's.
        if _hybrid_on(laplace.objective.params.hybrid)
            full = _laplace_hybrid_full_gradients(laplace, U, values, Ls, uhat)
            full === nothing && return false
            @inbounds for m in 1:nmem, t in 1:npar
                out[t] += full[t, m]
            end
            return true
        end
        pass = _laplace_unit_seeded_gradient(laplace, U, values, Ls, uhat,
            1:nmem, zerodir)
        pass.ok || return false
        @inbounds for m in 1:nmem, t in 1:npar
            out[t] += pass.d0[t, m]
        end
        return true
    end

    bsi = _laplace_mark()
    Cdiag, Ccoup = _laplace_selected_inverse_scratch!(laplace, U, factors, elim,
        blocks)
    _laplace_charge!(_LAPLACE_BYTES_SELINV, bsi)
    # The selected inverse of the curvature is where a badly conditioned unit
    # first shows, and every sweep below is scaled by it.
    if !(all(x -> all(isfinite, x), Cdiag) &&
            all(r -> all(x -> all(isfinite, x), r), Ccoup))
        return false
    end
    # A sweep this function runs itself, on its own slot and serially: the
    # parallelism here is one level out, over members.
    sweep = (mm, a1) -> _laplace_unit_seeded_gradient(laplace, U, values, Ls,
        uhat, mm, a1)

    # Members, partitioned across the pool: `mine` says which of the unit's
    # members a worker owns.
    #
    # Partitioning *members* rather than blocks is what makes this safe without
    # a single barrier. Every accumulator here -- `Pm`, `llvm`, `Bsm`, `seen` --
    # is indexed by member, so a worker writes only the columns it owns,
    # whatever block or level the contribution came from. An earlier attempt
    # partitioned blocks instead and had to argue that blocks of one level
    # cover disjoint members, which needs a barrier between levels.
    #
    # The cost of the choice is that every worker walks the whole block list
    # and skips blocks holding none of its members, and that a block spanning
    # many members has its small Cholesky factored once per worker. Both are
    # nothing beside one subject sweep.
    run_by_member! = function (body)
        return _laplace_partition(laplace, nmem) do mine, _w
            body(mine)
        end
    end

    # Scatter a level-space vector onto the raw parameter vector, into `dir`.
    # The local names must not collide with anything in the enclosing scope: a
    # Julia closure rebinds an enclosing local rather than shadowing it, so
    # assigning `out` here would silently replace the caller's accumulator.
    function scatter!(dir::Vector{Float64}, level::Int, w::AbstractVector)
        local rho, p
        fill!(dir, 0.0)
        rho = spec.levels[level].re_index
        @inbounds for p in eachindex(rho); dir[rho[p]] = w[p]; end
        return dir
    end
    # The same for `L w`, a level's loading applied to block coordinates.
    function scatter_loaded!(dir::Vector{Float64}, level::Int, L::AbstractMatrix,
        w::AbstractVector)
        local rho, p, q, acc
        fill!(dir, 0.0)
        rho = spec.levels[level].re_index
        @inbounds for p in eachindex(rho)
            acc = 0.0
            for q in eachindex(w)
                acc += L[p, q] * w[q]
            end
            dir[rho[p]] = acc
        end
        return dir
    end

    # d psi / d v_m, d loglik_m / d v_m, and the member share of s' B.
    Pm = fill!(_laplace_scratch_matrix!(laplace, Float64, npar, nmem, :sg_Pm), 0.0)
    llvm = fill!(_laplace_scratch_matrix!(laplace, Float64, npar, nmem, :sg_llvm), 0.0)
    Bsm = fill!(_laplace_scratch_matrix!(laplace, Float64, npar, nmem, :sg_Bsm), 0.0)
    # `Vector{Bool}`, not `falses`. A `BitVector` packs 64 flags into a word, so
    # `seen[m] = true` is a read-modify-write of that word: two tasks setting
    # *different* members race on it and one write is simply lost.
    seen = fill!(_laplace_scratch_vector!(laplace, Bool, nmem, :sg_seen), false)
    # Each member's blocks, outermost first (`_laplace_member_chains`). A member
    # under one block alone shares that block's directions with the others
    # there; a member under nested blocks takes its trace over all of them at
    # once (`_laplace_member_chain_trace!`).
    chains = _laplace_member_chains(blocks, nmem)

    assemble! = function (mine)
        # `local`, and not for tidiness. Assignment inside a closure binds the
        # *enclosing* function's variable whenever that name is already a local
        # there, and this function assigns `pass`, `dir`, `s`, `b`, `block` and
        # `l` in its own serial parts. Without these declarations all the tasks
        # share one `pass`: the size check above passes, and by the time the
        # loop reads it another task has replaced it with its own block's
        # result. It surfaces as a BoundsError indexing column 7 of a
        # one-column matrix, and would otherwise be a wrong gradient.
        local ownedA, b, block, l, L, k, subsA, FC, Q, j, dir, pass, c, m, t
        local Dj, nd, jpass
        local kparl, la, nb, na, Cba, acta, actb, width, Vcross, e, q, i, tt
        local Cs, dir1, dir2, T1, p, x, y, z, acc, Pc, Qc, wc, npairs
        # This worker's own: `_laplace_scratch_*` is keyed by the calling slot,
        # and every worker of the partition holds a different one.
        ownedA = fill!(_laplace_scratch_vector!(laplace, Bool, nmem, :sg_ownedA), false)
        subsA = _laplace_scratch_vector!(laplace, Int, 0, :sg_subsA)
        dir1 = _laplace_scratch_vector!(laplace, Float64, npar, :sg_dir1)
        dir2 = _laplace_scratch_vector!(laplace, Float64, npar, :sg_dir2)
        @inbounds for m in mine; ownedA[m] = true; end
        for (b, block) in enumerate(blocks)
            l = block.level
            L = Ls[l]
            k = block.size
            k == 0 && continue
            empty!(subsA)
            for m in block.members
                ownedA[m] && length(chains[m]) == 1 && push!(subsA, m)
            end
            isempty(subsA) && continue
        # Diagonal term. tr(C[b,b] A[b,b]) = tr(W H) with W = L C[b,b] L', so a
        # factor of W turns the trace into pure second directional derivatives
        # whose directions live in parameter space.
        #
        # The factor is taken of `C[b,b]`, not of `W`. `W` is parameters by
        # parameters with the rank of the block, so for a reduced level it is
        # singular and a Cholesky of it simply fails -- which returned `false`
        # here and sent every reduced fit to the nested gradient by the silent
        # fallback. `C[b,b]` is block by block and positive definite whatever
        # the rank, and `W = (L Cc)(L Cc)'` exactly, so `Q = L Cc` has one
        # column per block dimension, which is the number of directions the
        # trace needs. At full rank this is the same factorisation of the same
        # matrix, reached without forming it.
        #
        # The engine's own factor, `Cs = U'U` in place, rather than LAPACK's,
        # which took its process-wide lock once per block per unit on every
        # worker (`small_linalg.jl`); and `Q = L U'` by hand rather than a BLAS
        # product, which locks the same way.
        Cs = _laplace_scratch_matrix!(laplace, Float64, k, k, :sg_Cs)
        @inbounds for y in 1:k, x in 1:k
            Cs[x, y] = (Cdiag[b][x, y] + Cdiag[b][y, x]) / 2
        end
        _ctsem_cholesky!(Cs, k) || (_LAPLACE_DIAG[] = 11; return false)
        Q = _laplace_scratch_matrix!(laplace, Float64, size(L, 1), k, :sg_Q)
        # Over the level's coordinates; a subject block's missing TI values,
        # which follow them, are added to each direction below.
        @inbounds for j in 1:k, p in 1:size(L, 1)
            acc = 0.0
            for z in j:size(L, 2)
                acc += L[p, z] * Cs[j, z]
            end
            Q[p, j] = acc
        end
        tib = _laplace_ti_block(units, U, block)
        # One sweep per direction, and it stays that way. This is the only site
        # whose sweep count grows with the number of random effects -- 100k
        # member-sweeps against 100 for every other site on a single-level
        # model -- so it is where the eye goes, and the obvious move is to seed
        # all `k` directions into one pass as `k` partials on each tag, reading
        # the diagonal of the block that comes back.
        #
        # Built and measured. It is correct -- the whole suite passes, oracles
        # included -- and it is slower. A width-`W` nested dual costs `(1 + W)^2`
        # components per scalar operation against `4W` for `W` separate passes,
        # and `(1 + W)^2 - 4W = (W - 1)^2`, so the wide pass always does more
        # arithmetic. Whether that matters depends on how much of a pass is
        # arithmetic rather than tape and control flow, and that depends on the
        # subject. Timing this engine's own filter at both widths, on dev1:
        #
        #                  1 latent, 5 rows      3 latents, 24 rows
        #     W = 2              1.63x                   1.18x
        #     W = 3              1.80                    1.01
        #     W = 4              1.87                    0.97
        #     W = 6              1.80                    0.79
        #
        # On a toy subject the fixed per-pass cost dominates and the wide pass
        # wins by most of a factor of two; on a subject the size anyone fits,
        # the arithmetic dominates and it loses from three directions up. End to
        # end on a 3-latent, 100-subject model the widened version ran 3.6%,
        # 2.5%, 13.8% and 17.7% slower at one, two, four and six random effects.
        #
        # The first probe of this used the one-latent fixture and reported 1.8x,
        # which is why the measurement above names its model. See
        # `review/LAPLACE-where-the-time-goes-2026-09-23.md`.
        #
        # What the trace needs is the *sum* over the directions, and that sum
        # propagates on the directions' first derivatives alone, so a jet
        # (`CTSEMTraceJet`) carries `W` directions in `W + 2` components where
        # the nested dual above carried `(1 + W)^2`: about `4W + 3`
        # multiplies a product against `9W` for `W` hyper-dual sweeps, and one
        # sweep's fixed cost: the directions go `_CTSEM_JET_WIDTH` at a time. A
        # jet sweep is where this fails when it fails: it is a third derivative
        # of the process model once the reverse pass is counted, and a unit
        # whose predicted variance has collapsed can produce a NaN there with a
        # perfectly finite log likelihood and first derivative. Caught here so
        # the caller can take the nested route rather than carry the NaN into
        # the sum.
        Dj = _laplace_scratch_matrix!(laplace, Float64, npar, _CTSEM_JET_WIDTH,
            :sg_jetdirs)
        nd = 0
        for j in 1:k
            if isactive[block.offset + j]
                nd += 1
                scatter!(dir1, l, view(Q, :, j))
                if tib !== nothing
                    # Row `j` of the factor, over the TI coordinates.
                    nl = size(L, 2)
                    lay = tib[2]
                    @inbounds for z in max(j, nl + 1):k
                        dir1[lay.ti_pos[z - nl]] += lay.ti_sigma[z - nl] * Cs[j, z]
                    end
                end
                @inbounds for t in 1:npar
                    Dj[t, nd] = dir1[t]
                end
            end
            (nd == _CTSEM_JET_WIDTH || (j == k && nd > 0)) || continue
            jpass = _laplace_unit_jet_gradient(laplace, U, values, Ls, uhat, subsA,
                Dj, nd)
            nd = 0
            jpass.ok || (_LAPLACE_DIAG[] = 12; return false)
            (all(isfinite, jpass.dS) && all(isfinite, jpass.d0)) ||
                (_LAPLACE_DIAG[] = 13; return false)
            for (c, m) in enumerate(subsA)
                for t in 1:npar
                    Pm[t, m] += jpass.dS[t, c]
                    seen[m] || (llvm[t, m] = jpass.d0[t, c])
                end
                seen[m] = true
            end
        end
    end
    for m in mine
        length(chains[m]) > 1 || continue
        _laplace_member_chain_trace!(Pm, llvm, seen, laplace, U, values, Ls, uhat,
            blocks, Cdiag, Ccoup, isactive, chains[m], m) || return false
    end
    return true
    end
    run_by_member!(assemble!) || return false

    # Any member no block covered, which happens only for empty blocks.
    if !all(seen)
        pass = sweep(1:nmem, zerodir)
        pass.ok || return false
        @inbounds for m in 1:nmem
            seen[m] && continue
            for t in 1:npar; llvm[t, m] = pass.d0[t, m]; end
        end
    end

    # Deviations the filter integrates (`CTSEMHybrid`): the joint logdet holds
    # each member's `logdet(M_m)` beside the profile curvature's, and enters
    # the term as `-1/2` of it, exactly as `-1/2 logdet` of the curvature does
    # through `psi / 2`. So its gradient joins `psi`'s, twice over: half of it
    # is added below as `dpsi/dtheta` is, and its `u` part goes into `s`,
    # carrying the mode's own dependence. The gradient of `-logdet(M_m) / 2` is
    # the full pass's less the profile's (`llvm`).
    if _laplace_joint_hybrid(laplace)
        full = _laplace_hybrid_full_gradients(laplace, U, values, Ls, uhat)
        full === nothing && return false
        @inbounds for m in 1:nmem, t in 1:npar
            Pm[t, m] += 2 * (full[t, m] - llvm[t, m])
        end
    end

    # dpsi/du_b runs through this block's members only, then s = C dpsi/du.
    gradu = fill!(_laplace_scratch_vector!(laplace, Float64, d, :sg_gradu), 0.0)
    for (b, block) in enumerate(blocks)
        l = block.level
        rho = spec.levels[l].re_index
        # `block.size` is the block's width in `u`; `length(rho)` is how many
        # parameters the level moves. Equal for a full-rank level and not
        # otherwise, so the accumulator is built in parameter space and `L'`
        # brings it back to block space.
        k = block.size
        kpar = length(rho)
        k == 0 && continue
        acc = fill!(_laplace_scratch_vector!(laplace, Float64, kpar, :sg_acc), 0.0)
        for m in block.members, p in 1:kpar
            acc[p] += Pm[rho[p], m]
        end
        # The level's coordinates; a subject block's missing TI values follow.
        @inbounds for q in 1:size(Ls[l], 2)
            contribution = 0.0
            for p in 1:kpar
                contribution += Ls[l][p, q] * acc[p]
            end
            gradu[block.offset + q] += contribution
        end
        tib = _laplace_ti_block(units, U, block)
        tib === nothing || _laplace_ti_chain!(gradu, view(Pm, :, tib[1]), tib[2])
    end
    s = _laplace_block_solve!(_laplace_scratch_vector!(laplace, Float64, d, :sg_s),
        factors, elim, blocks, gradu)
    all(isfinite, s) || return false

    # s' B: one sweep per block, along that block's share of L s. Summed over
    # blocks this is one directional derivative per member along the total shift
    # its own block and its ancestors impose, which is what the product needs.
    sB! = function (mine)
        # See the note in `assemble!`: without this the tasks share `pass`.
        local ownedB, b, block, k, subsB, sb, dir, pass, c, m, t
        ownedB = fill!(_laplace_scratch_vector!(laplace, Bool, nmem, :sg_ownedB), false)
        subsB = _laplace_scratch_vector!(laplace, Int, 0, :sg_subsB)
        dir = _laplace_scratch_vector!(laplace, Float64, npar, :sg_dirB)
        @inbounds for m in mine; ownedB[m] = true; end
        for m in mine
            length(chains[m]) > 1 || continue
            _laplace_member_shift!(dir, spec, Ls, blocks, chains[m], s,
                units.offsets[U][m])
            empty!(subsB); push!(subsB, m)
            pass = sweep(subsB, dir)
            pass.ok || (_LAPLACE_DIAG[] = 16; return false)
            all(isfinite, pass.d1c) || (_LAPLACE_DIAG[] = 17; return false)
            @inbounds for t in 1:npar; Bsm[t, m] += pass.d1c[t, 1]; end
        end
        for (b, block) in enumerate(blocks)
            k = block.size
            k == 0 && continue
            empty!(subsB)
            for m in block.members
                ownedB[m] && length(chains[m]) == 1 && push!(subsB, m)
            end
            isempty(subsB) && continue
            sb = view(s, (block.offset + 1):(block.offset + size(Ls[block.level], 2)))
            scatter_loaded!(dir, block.level, Ls[block.level], sb)
            tib = _laplace_ti_block(units, U, block)
            tib === nothing || _laplace_ti_direction!(dir, tib[2], s)
            pass = sweep(subsB, dir)
            pass.ok || (_LAPLACE_DIAG[] = 16; return false)
            all(isfinite, pass.d1c) || (_LAPLACE_DIAG[] = 17; return false)
            size(pass.d1c, 2) == length(subsB) || error(
                "seeded assembly: s'B sweep returned $(size(pass.d1c, 2)) " *
                "columns for $(length(subsB)) members")
            @inbounds for (c, m) in enumerate(subsB)
                for t in 1:npar; Bsm[t, m] += pass.d1c[t, c]; end
            end
        end
        return true
    end
    run_by_member!(sB!) || return false

    # dv/dtheta is the identity away from the population parameters, so for
    # every other parameter the contribution is a plain read-off.
    if !(all(isfinite, llvm) && all(isfinite, Pm) && all(isfinite, Bsm))
        _LAPLACE_DIAG[] = all(isfinite, llvm) ? (all(isfinite, Pm) ? 3 : 2) : 1
        return false
    end
    @inbounds for j in 1:npar
        acc = 0.0
        for m in 1:nmem
            acc += llvm[j, m] + (Pm[j, m] + Bsm[j, m]) / 2
        end
        out[j] += acc
    end

    # The explicit trace terms, written against `dL` rather than against
    # `X = L \ dL`.
    #
    # The `X` form needs no sweeps at all and is kept wherever it is valid, but
    # it exists only for a square `L`: it rewrites `tr(C L' H dL)` as
    # `tr(C L' H L X)`, which is the same thing only because `L X = dL` has a
    # solution. A reduced level's `L` is parameters by rank, so it has none.
    #
    # The other way round, each of the three traces is
    # `<H_{b,x} L_x C[x,b], dL_b>` for `x` over the block, its ancestors and
    # its descendants: one Frobenius product per population parameter against a
    # matrix that does not depend on which parameter it is. `H_{b,x} L_x` is a
    # directional second derivative along a *parameter*-space direction, which
    # is what one order-1 sweep along a column of `L_x` returns -- so this costs
    # one direction per level dimension rather than one per level parameter.
    # The directions depend on nothing the sweeps return, so a sweep carries
    # as many as it has lanes (`_laplace_seeded_lanes`): a sweep's cost is
    # mostly its values, not its lanes. One a sweep, as the dual took them, the
    # affect pilot's units, 58 dimensions wide with their own variances, ran 58
    # sweeps each here against 15 for their jets.
    #
    # `H_{b,x}` runs over the members depending on both blocks, which under
    # strict nesting is the members of whichever is inner.
    #
    # A sweep is read at the effects' positions alone (`HLmatrix`), so it is
    # kept at those rows (`_laplace_sweep_rows!`). Kept at every parameter's,
    # the sweeps were a third of what an evaluation of the affect pilot's
    # synthetic data allocated (48 effects among 819 parameters, 58
    # dimensions a unit: 1.9 GB an evaluation against 1.3 GB).
    nlev = length(spec.levels)
    needV = !_laplace_square_roots(spec)
    rowof = needV ? _laplace_scratch_vector!(laplace, Int, npar, :sg_rowof) :
        _LAPLACE_NO_CHAIN_START
    nrow = needV ? _laplace_sweep_rows!(rowof, spec) : 0
    levelsweeps = needV ? Vector{Vector{Matrix{Float64}}}(undef, nlev) :
        _LAPLACE_NO_LEVELSWEEPS
    if needV
        # The columns are the curvature's at the mode, which the value's pass
        # formed and kept (`CTSEMUnitColumns`); swept here where it kept none.
        kept = _laplace_kept_columns(laplace, U, values, uhat, _laplace_hmode(laplace))
        lanes = _laplace_seeded_lanes(laplace)
        dirsV = _laplace_scratch_matrix!(laplace, Float64, npar, lanes, :sg_dirsV)
        dirV = _laplace_scratch_vector!(laplace, Float64, npar, :sg_dirV)
        for l in 1:nlev
            rl = nlatent(spec.levels[l])
            levelsweeps[l] = Vector{Matrix{Float64}}(undef, rl)
            for q0 in 0:lanes:(rl - 1)
                nd = min(lanes, rl - q0)
                for j in 1:nd
                    scatter!(dirV, l, view(Ls[l], :, q0 + j))
                    @inbounds for t in 1:npar
                        dirsV[t, j] = dirV[t]
                    end
                end
                # Only the members for whom a column is active: for the others
                # its direction moves nothing they can see, and their columns
                # are zero. A sweep takes the members that see any of its
                # columns, and a column a member cannot see is left zero there.
                seeing = Int[]
                for m in 1:nmem
                    sees = false
                    for j in 1:nd
                        sees |= isactive[units.offsets[U][m][l] + q0 + j]
                    end
                    sees && push!(seeing, m)
                end
                if isempty(seeing)
                    for j in 1:nd
                        levelsweeps[l][q0 + j] = zeros(Float64, nrow, nmem)
                    end
                    continue
                end
                kept !== nothing && _laplace_kept_levelsweeps!(levelsweeps[l], kept,
                    laplace, U, l, q0, nd, seeing, isactive, rowof, nrow, nmem) && continue
                pass = _laplace_unit_seeded_gradient(laplace, U, values, Ls, uhat,
                    seeing, dirsV, nd)
                pass.ok || return false
                all(isfinite, pass.d1c) || return false
                ns = length(seeing)
                # Copies, because the sweep's output buffer is reused by the
                # next sweep and these are read after the loop.
                for j in 1:nd
                    swept = zeros(Float64, nrow, nmem)
                    @inbounds for (c, m) in enumerate(seeing)
                        isactive[units.offsets[U][m][l] + q0 + j] || continue
                        for t in 1:npar
                            r = rowof[t]
                            r == 0 && continue
                            swept[r, m] = pass.d1c[t, (j - 1) * ns + c]
                        end
                    end
                    levelsweeps[l][q0 + j] = swept
                end
            end
        end
    end
    # A subject block's missing TI values are its partner coordinates too:
    # their sweeps, along `sigma` at each value's position, for the block's
    # one member.
    tisweeps = needV ? Vector{Vector{Matrix{Float64}}}(undef, length(blocks)) :
        _LAPLACE_NO_LEVELSWEEPS
    if needV
        for (b, block) in enumerate(blocks)
            tib = _laplace_ti_block(units, U, block)
            if tib === nothing
                tisweeps[b] = Matrix{Float64}[]
                continue
            end
            m, lay = tib
            nt = _laplace_nti(lay)
            dirsT = zeros(Float64, npar, nt)
            for t in 1:nt
                dirsT[lay.ti_pos[t], t] = lay.ti_sigma[t]
            end
            pass = _laplace_unit_seeded_gradient(laplace, U, values, Ls, uhat, [m],
                dirsT, nt)
            pass.ok || return false
            all(isfinite, pass.d1c) || return false
            tsw = Vector{Matrix{Float64}}(undef, nt)
            for t in 1:nt
                swept = zeros(Float64, nrow, nmem)
                @inbounds for tt in 1:npar
                    r = rowof[tt]
                    r == 0 && continue
                    swept[r, m] = pass.d1c[tt, t]
                end
                tsw[t] = swept
            end
            tisweeps[b] = tsw
        end
    end

    # `H_{target,partner} L_partner`, in the target level's parameter rows,
    # summed over the given members: the partner block's level coordinates,
    # then the missing TI values a subject block holds after them.
    HLmatrix = function (targetlevel::Int, pb::Int, memberset)
        rho = spec.levels[targetlevel].re_index
        partnerlevel = blocks[pb].level
        rp = nlatent(spec.levels[partnerlevel])
        acc = zeros(Float64, length(rho), blocks[pb].size)
        for q in 1:rp
            D = levelsweeps[partnerlevel][q]
            @inbounds for m in memberset, pp in eachindex(rho)
                acc[pp, q] += D[rowof[rho[pp]], m]
            end
        end
        for (t, D) in enumerate(tisweeps[pb])
            @inbounds for m in memberset, pp in eachindex(rho)
                acc[pp, rp + t] += D[rowof[rho[pp]], m]
            end
        end
        return acc
    end

    if needV
        V = Vector{Matrix{Float64}}(undef, length(blocks))
        for (b, block) in enumerate(blocks)
            V[b] = zeros(Float64,
                length(spec.levels[block.level].re_index), block.size)
        end
        for (b, block) in enumerate(blocks)
            block.size == 0 && continue
            V[b] .+= HLmatrix(block.level, b, block.members) * Cdiag[b]
            # A coupling moves both ends: this block's factor against the
            # ancestor, and the ancestor's factor against this block. Both run
            # over this block's members, it being the inner of the two.
            for (tt, a) in enumerate(block.ancestors)
                blocks[a].size == 0 && continue
                V[b] .+= HLmatrix(block.level, a, block.members) *
                    transpose(Ccoup[b][tt])
                V[a] .+= HLmatrix(blocks[a].level, b, block.members) *
                    Ccoup[b][tt]
            end
        end
    end

    # The population parameters move every member's v through L, and move psi
    # through L explicitly. A[b,b] = I - M.diag[b] and A[b,a] = -M.coupling[b][t]
    # give the curvature blocks with no further sweeps, and writing each trace
    # through A rather than through the v-space Hessian needs only one
    # triangular solve X = L \ dL.
    #
    # Block by block, and everything that does not depend on which population
    # parameter moves -- `G` and `F`, and the one matrix each trace contracts
    # `X` against -- is formed once per block, in the slot's scratch. Formed
    # inside the parameter loop, as it was, each was a few arrays and a BLAS
    # product per parameter per unit: a quarter of what a Laplace gradient
    # allocated, on a one-effect model.
    positions = _laplace_scratch_vector!(laplace, Int, 0, :sg_positions)
    for (b, block) in enumerate(blocks)
        l = block.level
        k = block.size
        if k > 0 && !isempty(dL[l])
            rho = spec.levels[l].re_index
            kpar = length(rho)
            G = fill!(_laplace_scratch_vector!(laplace, Float64, kpar, :sg_G), 0.0)
            F = fill!(_laplace_scratch_vector!(laplace, Float64, kpar, :sg_F), 0.0)
            for m in block.members, p in 1:kpar
                G[p] += llvm[rho[p], m] + (Pm[rho[p], m] + Bsm[rho[p], m]) / 2
                F[p] += llvm[rho[p], m]
            end
            # tr(C[b,b] A[b,b] X) and, for each ancestor, tr(X' A[b,a] C[a,b])
            # -- this block's own factor moving -- as one contraction
            # `sum(X .* W)`, `W = (C[b,b] A[b,b])' + sum_a A[b,a] C[a,b]'`.
            if !needV
                W = _laplace_scratch_matrix!(laplace, Float64, k, k, :sg_W)
                Cb = Cdiag[b]
                Md = M.diag[b]
                @inbounds for y in 1:k, x in 1:k
                    acc = Cb[x, y]
                    for z in 1:k
                        acc -= Cb[x, z] * Md[z, y]
                    end
                    W[y, x] = acc
                end
                for (tt, a) in enumerate(block.ancestors)
                    Mc = M.coupling[b][tt]
                    Cc = Ccoup[b][tt]
                    @inbounds for x in 1:k, y in 1:k
                        acc = 0.0
                        for z in axes(Mc, 2)
                            acc += Mc[y, z] * Cc[x, z]
                        end
                        W[y, x] -= acc
                    end
                end
            end
            _laplace_level_positions!(positions, spec, l)
            for (t, j) in enumerate(positions)
                # `dL` is parameter-by-block, so both shifts land in parameter
                # space where `G` and `F` live.
                D = dL[l][t]
                total = 0.0
                # `dL` moves the level's coordinates alone, never a subject
                # block's missing TI values after them, so these sum over the
                # level's (`kl`) and the rest of the block is read only
                # through `W`'s and `V`'s products.
                kl = size(D, 2)
                @inbounds for q in 1:kl
                    uq = uhat[block.offset + q]
                    sq = s[block.offset + q]
                    for p in 1:kpar
                        total += D[p, q] * (G[p] * uq + F[p] * sq / 2)
                    end
                end
                if needV
                    Vb = V[b]
                    @inbounds for x in axes(Vb, 1), y in 1:kl
                        total += Vb[x, y] * D[x, y]
                    end
                else
                    X = dLsolved[l][t]
                    @inbounds for x in 1:kl, y in 1:kl
                        total += X[y, x] * W[y, x]
                    end
                end
                out[j] += total
            end
        end
        # tr(C[a,b] A[b,a] X): an ancestor's factor moving, in the ancestor's
        # level's parameters, against `Z = -C[a,b] A[b,a]`.
        needV && continue
        for (tt, a) in enumerate(block.ancestors)
            la = blocks[a].level
            isempty(dL[la]) && continue
            ka = blocks[a].size
            Mc = M.coupling[b][tt]
            Cc = Ccoup[b][tt]
            Z = _laplace_scratch_matrix!(laplace, Float64, ka, ka, :sg_Z)
            @inbounds for y in 1:ka, x in 1:ka
                acc = 0.0
                for z in 1:k
                    acc += Cc[z, x] * Mc[z, y]
                end
                Z[x, y] = -acc
            end
            _laplace_level_positions!(positions, spec, la)
            for (t, j) in enumerate(positions)
                X = dLsolved[la][t]
                total = 0.0
                @inbounds for x in 1:ka, y in 1:ka
                    total += Z[x, y] * X[y, x]
                end
                out[j] += total
            end
        end
    end
    return true
end

"""
    _laplace_hybrid_full_gradients(laplace, U, values, Ls, u)

Each of unit `U`'s members' raw gradient at `u` with the deviations its filter
integrates (`CTSEMHybrid`) integrated -- `full`, logdet and all -- as an
`npar x members` matrix, or `nothing` if a member cannot be evaluated. In
parallel over members.
"""
function _laplace_hybrid_full_gradients(laplace::CTSEMLaplaceObjective, U::Integer,
    values::Vector{Float64}, Ls::Vector{Matrix{Float64}}, u::Vector{Float64})
    units = laplace.units
    members = units.members[U]
    npar = length(values)
    # The calling slot's: read by the caller at once, before its next unit.
    out = _laplace_scratch_matrix!(laplace, Float64, npar, length(members), :hybrid_full)
    ok = _laplace_partition(laplace, length(members)) do mine, _w
        local aws, grad, shift, m, shifted, loglik
        aws = _laplace_workspace!(laplace, Float64, npar)
        grad = _laplace_scratch_vector!(laplace, Float64, npar, :hybrid_grad)
        shift = _laplace_scratch_vector!(laplace, Float64, npar, :hybrid_shift)
        for m in mine
            shifted = _laplace_member_values!(shift, values, laplace.spec, Ls, u,
                units.offsets[U][m])
            loglik = _laplace_subject_value_gradient!(grad,
                laplace.objective.subject_objectives[members[m]], aws, shifted,
                nothing, _HYBRID_FULL)
            (isfinite(loglik) && all(isfinite, grad)) || return false
            @inbounds for t in 1:npar
                out[t, m] = grad[t]
            end
        end
        return true
    end
    return ok ? out : nothing
end

"""Raw positions of one level's free population parameters: scales, correlations,
loadings and own variances, whichever it has. A stated entry (index 0) is not a
parameter and has no position."""
_laplace_level_positions(spec::CTSEMLaplaceSpec, l::Integer) =
    _laplace_level_positions!(Int[], spec, l)

"""The same, into `dest`, for a caller that runs once per unit."""
function _laplace_level_positions!(dest::Vector{Int}, spec::CTSEMLaplaceSpec, l::Integer)
    level = spec.levels[l]
    empty!(dest)
    for index in (level.sd_index, level.cor_index, level.load_index, level.unique_index)
        for i in index
            i > 0 && push!(dest, i)
        end
    end
    return dest
end

"""
    _laplace_level_chol_derivatives(values, spec)

`dL_l / d values[p]` for every level `l` and every population parameter `p` of
that level, in the order `_laplace_level_positions` gives them.

Cheap whatever the model: each `L_l` is a small Cholesky built only from that
level's own scales and correlations, with no data in it. Shared by every unit,
so it is computed once per evaluation rather than once per unit.
"""
function _laplace_level_chol_derivatives(values::AbstractVector{Float64},
    spec::CTSEMLaplaceSpec)
    return [_laplace_level_chol_derivatives(values, spec, l) for l in eachindex(spec.levels)]
end

"""
    _laplace_level_roots(laplace, theta)

`_laplace_popchols` and `_laplace_level_chol_derivatives` at `theta`, kept in
the slot's store while `theta` is unchanged: a unit's soft-quadrature setup
(`_laplace_soft_quadrature_setup`) reads them at every unit and every maximum
of an evaluation, and the derivatives are a Jacobian each time.
"""
function _laplace_level_roots(laplace::CTSEMLaplaceObjective, theta::Vector{Float64})
    store = laplace.workspaces[_laplace_slot()]
    held = get(store, :level_roots, nothing)
    if held === nothing || held.theta != theta
        held = (theta=copy(theta), Ls=_laplace_popchols(theta, laplace.spec),
            dL=_laplace_level_chol_derivatives(theta, laplace.spec))
        store[:level_roots] = held
    end
    return held.Ls::Vector{Matrix{Float64}}, held.dL::Vector{Vector{Matrix{Float64}}}
end

"""
    _laplace_level_chol_derivatives(values, spec, l)

Level `l`'s entry of the above alone, for a caller that steps one level's
population parameters (SAEM's centred step).
"""
function _laplace_level_chol_derivatives(values::AbstractVector{Float64},
    spec::CTSEMLaplaceSpec, l::Integer)
    level = spec.levels[l]
    positions = _laplace_level_positions(spec, l)
    k = length(level.re_index)
    r = nlatent(level)
    (isempty(positions) || k == 0 || r == 0) && return Matrix{Float64}[]
    chol_of = function (p)
        v = convert(Vector{eltype(p)}, values)
        @inbounds for (slot, position) in enumerate(positions)
            v[position] = p[slot]
        end
        return vec(_laplace_popchol(v, level))
    end
    J = _ctsem_jacobian(chol_of, values[positions])
    return [Matrix{Float64}(reshape(collect(view(J, :, t)), k, r))
            for t in eachindex(positions)]
end

"""Row `p` of `D * u[base .+ (1:r)]`: a level's `dL` (or second derivative)
against its effects in `u`, which is how one of its effects' shifts moves with
that population parameter at fixed `u`."""
@inline function _laplace_dLu(D::AbstractMatrix, p::Integer, u::AbstractVector,
    base::Integer, r::Integer)
    inner = zero(promote_type(eltype(D), eltype(u)))
    @inbounds for q in 1:r
        inner += D[p, q] * u[base + q]
    end
    return inner
end

"""
    _laplace_chol_chain!(out, grad, spec, dL, positions, u, offsets)

Add into `out` the part of a member's gradient in `theta` that reaches the
population parameters through `L(theta) u` at fixed `u`: for each level and
each of its parameters (`positions`, `dL` in that order),
`sum_p grad[re_index[p]] (dL u)_p`, `grad` being the member's gradient in its
shifted parameters and `offsets` its places in `u`. The one statement of that
chain rule: at the mode (`_laplace_floored_unit_gradient!`) and at a
quadrature node (`_continuation_member!`).
"""
function _laplace_chol_chain!(out::AbstractVector, grad::AbstractVector,
    spec::CTSEMLaplaceSpec, dL, positions, u::AbstractVector, offsets)
    @inbounds for l in eachindex(spec.levels)
        level = spec.levels[l]
        k = nrandomeffects(level)
        r = nlatent(level)
        (k == 0 || r == 0) && continue
        pos = positions[l]
        isempty(pos) && continue
        base = offsets[l]
        for t in eachindex(pos)
            dLt = dL[l][t]
            acc = zero(eltype(out))
            for pp in 1:k
                gp = grad[level.re_index[pp]]
                iszero(gp) && continue
                acc += gp * _laplace_dLu(dLt, pp, u, base, r)
            end
            out[pos[t]] += acc
        end
    end
    return out
end

"""
    _laplace_loading_chain!(acc, grad, spec, Ls, offsets)

Add into `acc` a member's gradient in the unit's coordinates `u`: for each
level, `L' g` over its effects, `g` the member's gradient in its shifted
parameters (`grad[re_index[p]]`) and `offsets` its places in `u`. The `u` half
of the chain rule through `L u`, of which `_laplace_chol_chain!` is the
`theta` half: the unit's log-likelihood gradient
(`_laplace_unit_loglik_gradient`) and the soft-quadrature adjoint's
(`_laplace_unit_theta_gradient`) read it.
"""
function _laplace_loading_chain!(acc::AbstractVector, grad::AbstractVector,
    spec::CTSEMLaplaceSpec, Ls, offsets)
    @inbounds for l in eachindex(spec.levels)
        level = spec.levels[l]
        k = nrandomeffects(level)
        r = nlatent(level)
        (k == 0 || r == 0) && continue
        base = offsets[l]
        L = Ls[l]
        for q in 1:r
            a = zero(promote_type(eltype(L), eltype(grad)))
            for pp in 1:k
                a += L[pp, q] * grad[level.re_index[pp]]
            end
            acc[base + q] += a
        end
    end
    _laplace_ti_chain!(acc, grad, offsets)
    return acc
end

"""
    _laplace_unit_weights(laplace)

Roughly what each unit costs, for load balancing.

A unit's evaluation walks its members once per block of `u`, and the number of
blocks grows with the members, so the cost is superlinear in unit size. Rows
times members captures both without measuring anything: it is a relative
weight, and only its ordering and rough scale matter to the assignment.
"""
function _laplace_unit_weights(laplace::CTSEMLaplaceObjective)
    subjects = laplace.objective.subject_objectives
    return [begin
        members = laplace.units.members[U]
        rows = sum(size(subjects[i].data, 2) for i in members; init=0)
        Float64(rows) * max(1, length(members))
    end for U in eachindex(laplace.units.members)]
end

"""
    CTSEMCoreset(units, weights)

A weighted subset of a Laplace objective's units: an evaluation given one
solves only these units' inner problems and returns the log prior plus
`sum(weights .* terms)` over them, in place of every unit's term. Importance
sampling uses it where a few units' terms, refitted as the draws move, follow
the full sum closely (R's `.ctCoresetLpg()`); `units` index
`laplace.units.members`, and a weight replaces the unit's sampling weight.
"""
struct CTSEMCoreset
    units::Vector{Int}
    weights::Vector{Float64}
end

"""A coreset over `laplace`'s units, checked: distinct units in range, finite
non-negative weights, one per unit."""
function _laplace_coreset(laplace::CTSEMLaplaceObjective, units::AbstractVector,
    weights::AbstractVector)
    nunits = length(laplace.units.members)
    u = Int[Int(x) for x in units]
    w = Float64[Float64(x) for x in weights]
    length(u) == length(w) || throw(ArgumentError(
        "a coreset needs one weight per unit: $(length(u)) units, $(length(w)) weights"))
    isempty(u) && throw(ArgumentError("a coreset needs at least one unit"))
    all(U -> 1 <= U <= nunits, u) || throw(ArgumentError(
        "coreset units must lie in 1:$nunits"))
    allunique(u) || throw(ArgumentError("coreset units must be distinct"))
    all(x -> isfinite(x) && x >= 0, w) || throw(ArgumentError(
        "coreset weights must be finite and non-negative"))
    return CTSEMCoreset(u, w)
end

"""Each unit's weight in the evaluation: the coreset's, zero off it; empty
without a coreset, when `_laplace_unit_weight` decides."""
function _laplace_coreset_weights(coreset::Union{Nothing,CTSEMCoreset}, nunits::Integer)
    coreset === nothing && return Float64[]
    w = zeros(Float64, nunits)
    @inbounds for k in eachindex(coreset.units)
        w[coreset.units[k]] = coreset.weights[k]
    end
    return w
end

"""NaN for every unit, and its subjects, that the coreset did not evaluate."""
function _laplace_coreset_mask!(unit_loglik::Vector{Float64},
    subject_loglik::Vector{Float64}, laplace::CTSEMLaplaceObjective,
    coreset::CTSEMCoreset)
    evaluated = falses(length(unit_loglik))
    evaluated[coreset.units] .= true
    @inbounds for U in eachindex(unit_loglik)
        evaluated[U] && continue
        unit_loglik[U] = NaN
        for i in laplace.units.members[U]
            subject_loglik[i] = NaN
        end
    end
    return nothing
end

"""Whether every evaluated unit's inner mode was found."""
_laplace_converged(laplace::CTSEMLaplaceObjective, coreset::Union{Nothing,CTSEMCoreset}) =
    coreset === nothing ? all(laplace.inner_converged) :
    all(U -> laplace.inner_converged[U], coreset.units)

"""How many units' gradients the seeded route failed on, and the fallback took
(`_laplace_unit_gradient_fallback!`)."""
const _CTSEM_LAPLACE_FALLBACKS = Ref(0)

"""
    ctsem_laplace_evaluate(laplace, values; gradient=true)

The approximated log marginal likelihood, and optionally its gradient.

The inner modes are always found in ordinary `Float64` arithmetic first: they
are the solution of an optimization problem, and an optimizer's iterates carry
no useful derivative information. Only the converged mode does, and it gets it
from `_laplace_dual_mode`.

The gradient differentiates the complete per-subject term, log determinant and
implicit mode dependence included.

`unit_loglik` is each unit's own term -- the approximated log marginal
likelihood of all its members jointly. `subject_loglik` spreads that evenly
over the members, which is exact only when a unit is one subject; anything that
needs a marginal per independent block (leave-one-unit-out, for one) reads
`unit_loglik`.
"""
function ctsem_laplace_evaluate(laplace::CTSEMLaplaceObjective, values::AbstractVector;
    gradient::Bool=true, nested_gradient::Bool=false,
    scores::Union{Nothing,Matrix{Float64}}=nothing,
    coreset::Union{Nothing,CTSEMCoreset}=nothing)
    n = length(values)
    theta = _laplace_extend(laplace, collect(Float64, values))
    length(theta) == n && return _laplace_evaluate(laplace, theta; gradient=gradient,
        nested_gradient=nested_gradient, scores=scores, coreset=coreset)
    # With stated population values (`CTSEMAnchors`) the gradient and the
    # scores are formed over the extended vector and returned over the
    # caller's.
    full = scores === nothing ? nothing : zeros(Float64, size(scores, 1), length(theta))
    r = _laplace_evaluate(laplace, theta; gradient=gradient,
        nested_gradient=nested_gradient, scores=full, coreset=coreset)
    full === nothing || copyto!(scores, view(full, :, 1:n))
    return _laplace_free_result(r, n)
end

"""`ctsem_laplace_evaluate` at a vector already extended (`_laplace_extend`)."""
function _laplace_evaluate(laplace::CTSEMLaplaceObjective, theta::Vector{Float64};
    gradient::Bool=true, nested_gradient::Bool=false,
    scores::Union{Nothing,Matrix{Float64}}=nothing,
    coreset::Union{Nothing,CTSEMCoreset}=nothing, unitloop::Bool=false)
    _laplace_check_indices(laplace, length(theta))
    laplace.last_values = theta
    # Nothing left for the layer: every unit's term is its members' filter
    # integrals, summed as the marginal route sums them. `nested_gradient`
    # keeps the unit loop, which is what the tests compare this with.
    if !nested_gradient && _laplace_filter_only(laplace)
        return _laplace_filter_evaluate(laplace, theta, gradient, coreset, scores)
    end
    # Nothing left but the missing TI values some units integrate: those
    # units take the loop below, the rest the filter's route as above.
    if !nested_gradient && !unitloop && _laplace_filter_split(laplace)
        return _laplace_split_evaluate(laplace, theta, gradient, coreset, scores)
    end
    nsubjects = length(laplace.objective.subject_objectives)
    nunits = length(laplace.units.members)

    # 1. Inner modes and the value at them, in primal arithmetic, each solved
    #    from the origin. Each subject's term is its own approximated log
    #    marginal likelihood, which is the per-subject quantity that means the
    #    same thing here as `subject_loglik` does without random effects.
    #
    #    The curvature is computed once and used three times -- for the
    #    definiteness check, for the log determinant, and as the primal solve in
    #    `_laplace_dual_mode` below. It is the most expensive primal quantity
    #    here, so recomputing it for each of those would be a third of the
    #    primal pass thrown away.
    Ls = _laplace_popchols(theta, laplace.spec)
    # Factorizations rather than dense curvatures. On a study of a few thousand
    # subjects a dense one is over a hundred megabytes, and one is held per unit
    # for the whole evaluation; the factors are kilobytes.
    primal_curvature = Vector{_LaplaceFactorization{Float64}}(undef, nunits)
    # The seeded assembly needs the curvature itself as well as its factors:
    # `A[b,b] = I - M.diag[b]` and `A[b,a] = -M.coupling[b][t]` are where the
    # explicit population-parameter terms come from, and recovering them from
    # the factors would cost more than keeping them. Block form, so this is
    # kilobytes per unit rather than the megabytes a dense one would be.
    primal_matrices = Vector{CTSEMBlockMatrix{Float64}}(undef, nunits)
    # The soft-direction quadrature's per-unit record: which units its rule scored.
    soft_quadrature_on = _LAPLACE_PRIOR_FLOOR[] && laplace.soft_directions === :quadrature
    primal_soft_quadrature = fill(false, nunits)
    unit_loglik = zeros(Float64, nunits)
    subject_loglik = zeros(Float64, nsubjects)
    value = 0.0

    # The subject loop is the parallelism here, and it is the natural one: each
    # subject's mode solve, curvature and value are completely independent, and
    # nothing is shared but the read-only parameter vector. Chunk count comes
    # from `ctsem_set_max_chunks!`, which is what the R side sets from `cores`,
    # so it is the same control the non-Laplace path uses.
    # One piece per unit, and deliberately *not* one per worker.
    #
    # `_ctsem_nchunks` returns `min(max_chunks, nunits)`, which ties the number
    # of pieces to the size of the pool. That is the wrong coupling and it is
    # worst exactly where balance matters most: with thirteen studies and five
    # workers it makes five pieces, each holding two or three studies, so every
    # worker takes one piece and there is nothing left to steal. A worker that
    # draws three small studies finishes and idles while the one holding the
    # big study grinds, and no amount of dynamic pulling can help because the
    # queue is empty.
    #
    # Pieces are for balance and workers are for hardware, so they are sized
    # separately. One unit each is the natural grain here -- units are the
    # outermost thing the integral factorises over, so they are independent by
    # construction -- and `_laplace_parallel` hands them out as workers come
    # free. Cost-weighted chunking is no longer needed for the same reason: the
    # queue does the balancing, and it does it against what the work actually
    # cost rather than against an estimate of it.
    #
    # A coreset (`CTSEMCoreset`) is the same region over its own units only:
    # the rest are neither solved nor summed, so their entries come back NaN.
    ranges = coreset === nothing ? [U:U for U in 1:nunits] : [U:U for U in coreset.units]
    nchunks = length(ranges)
    coreset_w = _laplace_coreset_weights(coreset, nunits)
    _laplace_ensure_pool!(laplace)
    # Per *slot*, not per piece. Pieces are now one per unit so that the queue
    # can balance, and a model whose units are subjects has thousands of them;
    # anything sized by the piece count would then allocate thousands of
    # vectors per evaluation. Workers are bounded by the pool, so keying on the
    # slot bounds this whatever the granularity becomes.
    nslot = _laplace_pool_width()
    chunk_ok = fill(true, nslot)
    chunk_bad = fill(NaN, nslot)
    # Per unit, what the gradient needs where its term is a sum over its
    # maxima (`_laplace_mode_sum`); `nothing` for the rest.
    combo = _LAPLACE_MODE_SUM[] ? Vector{Any}(nothing, nunits) : nothing
    run_primal = function (c)
        aws = _laplace_workspace!(laplace, Float64, length(theta))
        @inbounds for U in ranges[c]
            _laplace_store_unit_primal!(laplace, U, theta, Ls, aws, primal_curvature,
                primal_matrices, primal_soft_quadrature, unit_loglik, chunk_ok, chunk_bad;
                combo=combo) ||
                return nothing
            term = unit_loglik[U]
            # A unit's term is the marginal likelihood of all its subjects
            # jointly, and with a study level it does not decompose over them:
            # the study effect is shared. Attributing it to the first member
            # would be a fiction, so it is spread evenly and the honest
            # per-unit figures are what the diagnostics expose.
            share = term / length(laplace.units.members[U])
            for i in laplace.units.members[U]
                subject_loglik[i] = share
            end
        end
        return nothing
    end
    _laplace_parallel(laplace, 1:nchunks) do c
        run_primal(c)
        return true
    end
    @inbounds for c in 1:nslot
        chunk_ok[c] || return (value=chunk_bad[c],
            gradient=gradient ? fill(NaN, length(theta)) : nothing,
            subject_loglik=subject_loglik, unit_loglik=unit_loglik,
            converged=_laplace_converged(laplace, coreset))
    end
    value = (coreset === nothing ? _laplace_weighted_total(laplace, unit_loglik) :
        sum(coreset.weights[k] * unit_loglik[coreset.units[k]]
            for k in eachindex(coreset.units))) +
        _ctsem_log_prior(laplace.objective, theta)
    coreset === nothing || _laplace_coreset_mask!(unit_loglik, subject_loglik,
        laplace, coreset)
    laplace.soft_quadrature_units = count(primal_soft_quadrature)

    gradient || return (value=value, gradient=nothing,
        subject_loglik=subject_loglik, unit_loglik=unit_loglik,
        converged=_laplace_converged(laplace, coreset))

    # 3. The gradient, by a number of seeded reverse sweeps proportional to a
    #    unit's members rather than to the parameter count.
    #
    # `_laplace_nested_gradient` computes the same thing by running ForwardDiff
    # over the whole per-unit term. It is kept because `test_laplace.jl` checks
    # the two against each other at one, two and three levels: they share the
    # primal and nothing else, so agreement to machine precision is a real
    # check on the seeded assembly, which has a lot of chain rule in it. Set
    # `nested_gradient = true` to use it.
    grad = zeros(Float64, length(theta))
    # One route at every depth. A one-level unit is a single block with no
    # ancestors, so the cross terms and the selected inverse degenerate to
    # nothing and the assembly reduces to the `k + 1` sweeps per subject that
    # the specialised single-level version used to do by hand.
    if !nested_gradient
        dLlevels = _laplace_level_chol_derivatives(theta, laplace.spec)
        dLsolved = _laplace_level_chol_solves(laplace.spec, Ls, dLlevels)
        # One accumulator per slot rather than one shared vector: the unit
        # contributions are a sum, and summing per slot and then across slots
        # is the same sum in a different order.
        #
        # Indexed by `_laplace_slot()` in *both* branches below, never by the
        # piece `c`. There are `nunits` pieces and `nslot` accumulators, so a
        # piece index past the pool width reads beyond the end of `partials`
        # -- under `@inbounds` that is not a BoundsError but a garbage array
        # handed to the floored gradient, and the process dies with
        # EXCEPTION_ACCESS_VIOLATION and no message on the R side. It also
        # races: piece `c` and the worker holding slot `c` would share one
        # accumulator.
        partials = [zeros(Float64, length(theta)) for _ in 1:nslot]
        # Each unit's gradient is formed in a row buffer of the slot's and then
        # added to the slot's sum, times its weight (sampling weights, a
        # coreset's), and with `scores` written to the unit's row: the units'
        # own gradients are the score rows (`ctsem_subject_gradients`). A unit
        # whose route fails leaves its row half-written, so the buffer is what
        # lets that unit alone be redone (`_laplace_unit_gradient_fallback!`).
        rows = [zeros(Float64, length(theta)) for _ in 1:nslot]
        fallbacks = zeros(Int, nslot)
        fill!(chunk_ok, true)
        run_gradient = function (c)
            @inbounds for U in ranges[c]
                # `local` throughout: a name the enclosing function also
                # assigns would be one boxed variable shared by every task.
                local row, good, fell, w
                row = rows[_laplace_slot()]
                if combo !== nothing && combo[U] !== nothing
                    # A nested unit whose blocks combine their own maxima
                    # (`_laplace_block_sums`), or the whole unit's maxima alone.
                    good = haskey(combo[U], :blocks) ?
                        _laplace_unit_combo_gradient!(row, laplace, U, theta, Ls,
                            dLlevels, dLsolved, combo[U]) :
                        _laplace_mode_sum_gradient!(row, laplace, U, theta, Ls,
                            dLlevels, dLsolved, combo[U])
                    fell = false
                else
                    good, fell = _laplace_unit_gradient_route!(row, laplace, U, theta,
                        Ls, dLlevels, dLsolved, primal_soft_quadrature[U], primal_matrices[U],
                        primal_curvature[U])
                end
                fell && (fallbacks[_laplace_slot()] += 1)
                if !good
                    chunk_ok[_laplace_slot()] = false
                    scores === nothing || (scores[U, :] .= NaN)
                    continue
                end
                w = coreset === nothing ? _laplace_unit_weight(laplace, U) : coreset_w[U]
                partials[_laplace_slot()] .+= w .* row
                scores === nothing || (scores[U, :] .= w .* row)
            end
            return nothing
        end
        _laplace_parallel(laplace, 1:nchunks) do c
            run_gradient(c)
            return true
        end
        _CTSEM_LAPLACE_FALLBACKS[] += sum(fallbacks)
        # Not `ok`: `run_primal` assigns that name, and a closure binds an
        # enclosing local rather than shadowing it, so a function-level `ok`
        # here made every concurrent unit share one boxed `ok` between its
        # factorization and its term.
        gradient_ok = all(chunk_ok)
        if gradient_ok
            for w in 1:nslot
                grad .+= partials[w]
            end
            _ctsem_log_prior_gradient!(grad, laplace.objective, theta)
        else
            # A unit no route could differentiate: the gradient is not a
            # partial sum of the others.
            fill!(grad, NaN)
        end
    else
        grad .= _laplace_nested_gradient(laplace, theta, Ls, primal_curvature;
                unitweights=coreset_w)
        scores === nothing || fill!(scores, NaN)
    end
    return (value=value, gradient=grad, subject_loglik=subject_loglik,
        unit_loglik=unit_loglik, converged=_laplace_converged(laplace, coreset))
end

"""
Unit `U`'s gradient into `row`, unweighted, by the route its primal
(`_laplace_store_unit_primal!`) set: the soft-direction quadrature's, the floor's, or the
seeded sweeps', and the fallback where a sweep fails
(`_laplace_unit_gradient_fallback!`). Returns `(good, fell)`: a finite row, and
whether the fallback made it.
"""
function _laplace_unit_gradient_route!(row::Vector{Float64}, laplace::CTSEMLaplaceObjective,
    U::Integer, theta::Vector{Float64}, Ls, dLlevels, dLsolved, soft_quadrature::Bool, M,
    curvature)
    fill!(row, 0.0)
    if soft_quadrature && _laplace_block_soft_on(laplace, U)
        # Scored leaf by leaf (`_laplace_block_soft_term`), or with its pivots
        # floored where its curvature did not factor (`_laplace_pivot_floor_term`);
        # differences of that term where a piece fails.
        good = laplace.mode_repaired[U] ?
            _laplace_pivot_floor_gradient!(row, laplace, U, theta, Ls, dLlevels) :
            _laplace_block_soft_gradient!(row, laplace, U, theta, Ls, dLlevels, dLsolved,
                M, curvature)
        good && return (true, false)
        return (_laplace_unit_term_difference!(row, laplace, U, theta), true)
    end
    if soft_quadrature
        # A unit the soft-direction quadrature scored is differentiated through its own term,
        # its own fallback included; see `_laplace_soft_quadrature_unit_gradient`.
        gg = _laplace_soft_quadrature_unit_gradient(laplace, U, theta, curvature)
        row .= gg
        return (all(isfinite, gg), false)
    end
    good = if laplace.logdet_floored[U]
        # A floored unit is differentiated whole; see
        # `_laplace_floored_unit_gradient!`.
        _laplace_floored_unit_gradient!(row, laplace, U, theta, Ls, dLlevels) &&
            all(isfinite, row)
    else
        factors, elim = curvature
        bg = _laplace_mark()
        # A sweep can return success and still have accumulated a non-finite
        # contribution: it reports whether its factorizations worked, not
        # whether the numbers that came out of them are usable. Rejected whole,
        # 54 of one fit's 267 trial points went that way with good values
        # attached, and the fit stopped 0.14 log units short with a gradient of
        # 3.2; so the unit goes to the fallback instead.
        s = _laplace_seeded_unit_gradient!(row, laplace, U, theta, Ls, dLlevels,
            dLsolved, M, factors, elim)
        _laplace_charge!(_LAPLACE_BYTES_GRAD, bg)
        s && all(isfinite, row)
    end
    good && return (true, false)
    return (_laplace_unit_gradient_fallback!(row, laplace, U, theta), true)
end

"""
    _laplace_filter_only(laplace)

Whether no level holds a coordinate: each level's effects are integrated by the
subject filter (`CTSEMHybrid`), or it has none. A member's values are then the
population vector itself (`_laplace_member_values!` shifts nothing) and a
unit's term is the sum of its members' log likelihoods with the filter's
deviations integrated (`_HYBRID_FULL`): the marginal route's objective, which
`_laplace_filter_evaluate` sums as that route does.
"""
_laplace_filter_only(laplace::CTSEMLaplaceObjective) = !_laplace_has_ti(laplace.spec) &&
    all(l -> nlatent(l) == 0 || nrandomeffects(l) == 0, laplace.spec.levels)

"""
    _laplace_filter_split(laplace)

Whether every level's effects are integrated by the subject filter, or it has
none, and only units holding missing TI values to integrate
(`CTSEMLaplaceTI`) have coordinates: those units take the unit loop, and the
rest, with no coordinate, the filter's route (`_laplace_split_evaluate`).
"""
_laplace_filter_split(laplace::CTSEMLaplaceObjective) = _laplace_has_ti(laplace.spec) &&
    all(l -> nlatent(l) == 0 || nrandomeffects(l) == 0, laplace.spec.levels)

"""
    _laplace_split_evaluate(laplace, theta, gradient, coreset, scores)

`_laplace_evaluate` where only some units hold coordinates, the missing TI
values they integrate (`_laplace_filter_split`): the units with none summed
through the filter's route (`_laplace_filter_evaluate`), as they are without
such values anywhere, and the others through the unit loop, each as a coreset
of its units at their own weights (or the caller's coreset's). Each sum adds
the prior, which is taken off once.
"""
function _laplace_split_evaluate(laplace::CTSEMLaplaceObjective, theta::Vector{Float64},
    gradient::Bool, coreset::Union{Nothing,CTSEMCoreset},
    scores::Union{Nothing,Matrix{Float64}})
    units = laplace.units
    nunits = length(units.members)
    sel = coreset === nothing ? collect(1:nunits) : coreset.units
    w = coreset === nothing ? Float64[_laplace_unit_weight(laplace, U) for U in sel] :
        coreset.weights
    plain = [k for k in eachindex(sel) if units.dims[sel[k]] == 0]
    held = [k for k in eachindex(sel) if units.dims[sel[k]] > 0]
    isempty(plain) && return _laplace_evaluate(laplace, theta; gradient=gradient,
        scores=scores, coreset=coreset, unitloop=true)
    rf = _laplace_filter_evaluate(laplace, theta, gradient,
        CTSEMCoreset(sel[plain], w[plain]), scores)
    isempty(held) && return rf
    ru = _laplace_evaluate(laplace, theta; gradient=gradient, scores=scores,
        coreset=CTSEMCoreset(sel[held], w[held]), unitloop=true)
    objective = laplace.objective
    prior = _ctsem_log_prior(objective, theta)
    value = rf.value + ru.value - prior
    merge_nan(a, b) = [isnan(a[i]) ? b[i] : a[i] for i in eachindex(a)]
    unit_loglik = merge_nan(rf.unit_loglik, ru.unit_loglik)
    subject_loglik = merge_nan(rf.subject_loglik, ru.subject_loglik)
    converged = _laplace_converged(laplace, coreset)
    grad = nothing
    if gradient
        if all(isfinite, rf.gradient) && all(isfinite, ru.gradient)
            pg = zeros(Float64, length(theta))
            _ctsem_log_prior_gradient!(pg, objective, theta)
            grad = rf.gradient .+ ru.gradient .- pg
        else
            grad = fill(NaN, length(theta))
        end
    end
    isfinite(rf.value) && isfinite(ru.value) || (value = isfinite(rf.value) ? ru.value : rf.value)
    return (value=value, gradient=grad, subject_loglik=subject_loglik,
        unit_loglik=unit_loglik, converged=converged)
end

"""
    _laplace_filter_evaluate(laplace, theta, gradient, coreset, scores)

`_laplace_evaluate` for an objective with no coordinate (`_laplace_filter_only`),
through the marginal route's chunk (`_ctsem_adjoint_chunk!`) with the filter's
deviations integrated: one forward and one reverse pass a subject, the
transform layer unwound once a chunk and the exponential's derivative batched
across its subjects where the model allows (`CTSEMAdjointWorkspace`'s
`parameter_layer_shareable` and `defer_frechet`). The unit loop ran a forward
pass for the value and a forward and reverse pass for the gradient, each with
the layer and the derivative per subject, and the mode solve's and the soft-direction
quadrature's machinery around a unit with nothing to solve.

In the Laplace pool, each piece on its slot's own workspace
(`_laplace_workspace!`), so a draw's copy (`_laplace_draw_copy`) and a region
nested in another behave as the unit loop does. A coreset's units only, each
weighted by the coreset in place of its sampling weight; with `scores`, one
piece a unit, so each unit's row is its own.
"""
function _laplace_filter_evaluate(laplace::CTSEMLaplaceObjective, theta::Vector{Float64},
    gradient::Bool, coreset::Union{Nothing,CTSEMCoreset},
    scores::Union{Nothing,Matrix{Float64}})
    units = laplace.units
    nunits = length(units.members)
    objective = laplace.objective
    subjects = objective.subject_objectives
    nsubjects = length(subjects)
    npar = length(theta)
    list = coreset === nothing ? collect(1:nunits) : coreset.units
    # Each evaluated subject's weight: its unit's sampling weight, or the
    # coreset's, which replaces it; zero off the coreset.
    weights = zeros(Float64, nsubjects)
    for (k, U) in enumerate(list)
        w = coreset === nothing ? _laplace_unit_weight(laplace, U) : coreset.weights[k]
        for i in units.members[U]
            weights[i] = w
        end
        # A unit with nothing to solve, recorded as its solve and primal
        # record it.
        _laplace_record_empty_mode!(laplace, U)
        laplace.mode_repaired[U] = false
        laplace.logdet_floored[U] = false
    end
    laplace.soft_quadrature_units = 0
    _laplace_ensure_pool!(laplace)
    nslot = _laplace_pool_width()
    rowwise = gradient && scores !== nothing
    # Pieces: one unit each where each unit's row is wanted; else about four a
    # slot, for the queue to balance, each unwinding the layer once.
    groups = if rowwise
        [[U] for U in list]
    else
        per = max(1, cld(length(list), 4 * nslot))
        [list[a:min(a + per - 1, length(list))] for a in 1:per:length(list)]
    end
    pieces = [reduce(vcat, (units.members[U] for U in g); init=Int[]) for g in groups]
    npieces = length(pieces)
    sink = fill(NaN, nsubjects)
    totals = zeros(Float64, npieces)
    valid = fill(true, npieces)
    bad = fill(NaN, npieces)
    partials = [zeros(Float64, npar) for _ in 1:nslot]
    rows = rowwise ? [zeros(Float64, npar) for _ in 1:nslot] : partials
    _laplace_parallel(laplace, 1:npieces) do c
        local aws, slot, into
        slot = _laplace_slot()
        aws = _laplace_workspace!(laplace, Float64, npar)
        into = rowwise ? fill!(rows[slot], 0.0) : partials[slot]
        _ctsem_adjoint_chunk!(into, totals, valid, bad, c, pieces, subjects, objective,
            aws, theta, _HYBRID_FULL, weights, sink, gradient)
        if rowwise && valid[c]
            U = groups[c][1]
            @inbounds for t in 1:npar
                scores[U, t] = into[t]
                partials[slot][t] += into[t]
            end
        end
        return true
    end
    unit_loglik = zeros(Float64, nunits)
    for U in list
        unit_loglik[U] = sum(sink[i] for i in units.members[U]; init=0.0)
    end
    converged = _laplace_converged(laplace, coreset)
    for c in 1:npieces
        valid[c] && continue
        coreset === nothing || _laplace_coreset_mask!(unit_loglik, sink, laplace, coreset)
        return (value=bad[c], gradient=gradient ? fill(NaN, npar) : nothing,
            subject_loglik=sink, unit_loglik=unit_loglik, converged=converged)
    end
    value = sum(totals) + _ctsem_log_prior(objective, theta)
    coreset === nothing || _laplace_coreset_mask!(unit_loglik, sink, laplace, coreset)
    gradient || return (value=value, gradient=nothing, subject_loglik=sink,
        unit_loglik=unit_loglik, converged=converged)
    grad = zeros(Float64, npar)
    for w in 1:nslot
        grad .+= partials[w]
    end
    _ctsem_log_prior_gradient!(grad, objective, theta)
    return (value=value, gradient=grad, subject_loglik=sink, unit_loglik=unit_loglik,
        converged=converged)
end

"""
    _laplace_floored_unit_gradient!(out, laplace, U, values, Ls, dL)

The gradient of one floored unit's term.

Where the prior floor binds, the term is `g_U(uhat)` and carries no `logdet`,
so two things follow and both of them simplify this. The derivative of
`logdet` is not part of the gradient -- and the seeded assembly's trace terms
*are* that derivative, taken from the selected inverse of a curvature the floor
has just declared untrustworthy. And `dg_U/du = 0` at the mode, so by the
envelope theorem the mode's own movement contributes nothing either: what is
left is the partial derivative at fixed `uhat`.

That is one reverse sweep per member and the `dL/dtheta` chain, against the
`k + 1` sweeps and the selected inverse the seeded route needs -- cheaper than
the path it replaces rather than dearer. Differentiating the term with
ForwardDiff instead is correct and was measured: it costs `O(npar * k)` sweeps
per unit, and since the floor binds at *every* iteration while the optimiser is
in that region, it turned a fit of seconds into 350-480s.

# The chain

`_laplace_member_values!` builds member `m`'s parameter vector as

    shifted = values;  shifted[re_index[p]] += sum_q L_l[p, q] u[base_l + q]

so with `grad = d loglik_m / d shifted` from the reverse sweep,

    d loglik_m / d theta_t  =  grad[t]
        + sum_l sum_p grad[re_index[p]] sum_q (dL_l[p, q] / d theta_t) u[base_l + q]

The first term is every parameter's direct appearance, the TI coefficients
included, because those are entries of `shifted` and the sweep has already
accounted for them. The second is the only other route theta takes into the
term at fixed `u`: through the population Cholesky that scales the random
effects. `-u'u/2` is constant at fixed `u` and contributes nothing.
"""
function _laplace_floored_unit_gradient!(out::Vector{Float64},
    laplace::CTSEMLaplaceObjective, U::Integer, values::Vector{Float64},
    Ls::Vector{Matrix{Float64}}, dL::Vector{Vector{Matrix{Float64}}})
    spec = laplace.spec
    units = laplace.units
    members = units.members[U]
    u = laplace.modes[U]
    npar = length(values)
    aws = _laplace_workspace!(laplace, Float64, npar)
    grad = Vector{Float64}(undef, npar)
    shift = Vector{Float64}(undef, npar)
    # Once per level, not once per member per level: `_laplace_level_positions`
    # allocates, and it depends on the spec alone.
    levelpositions = [_laplace_level_positions(spec, l)
                      for l in eachindex(spec.levels)]
    @inbounds for m in eachindex(members)
        i = members[m]
        offsets = units.offsets[U][m]
        shifted = _laplace_member_values!(shift, values, spec, Ls, u, offsets)
        loglik = _laplace_subject_value_gradient!(grad,
            laplace.objective.subject_objectives[i], aws, shifted)
        isfinite(loglik) || return false
        all(isfinite, grad) || return false
        for t in 1:npar
            out[t] += grad[t]
        end
        _laplace_chol_chain!(out, grad, spec, dL, levelpositions, u, offsets)
    end
    return true
end

"""Unit `U`'s sampling weight: its subjects', which the R side requires to be
one value within a unit; one when the objective has none."""
@inline function _laplace_unit_weight(laplace::CTSEMLaplaceObjective, U::Integer)
    weights = laplace.objective.subject_weights
    isempty(weights) && return 1.0
    members = laplace.units.members[U]
    return isempty(members) ? 1.0 : @inbounds(weights[first(members)])
end

"""The units' terms summed with their sampling weights."""
function _laplace_weighted_total(laplace::CTSEMLaplaceObjective, terms::AbstractVector)
    isempty(laplace.objective.subject_weights) && return sum(terms)
    total = zero(eltype(terms))
    for U in eachindex(terms)
        w = _laplace_unit_weight(laplace, U)
        w == 0 || (total += w * terms[U])
    end
    return total
end

"""
    _laplace_nested_gradient(laplace, theta, Ls, curvature)

The exact outer gradient by ForwardDiff over the whole per-unit term.

`O(npar * k)` reverse sweeps per unit, which is what
`_laplace_seeded_unit_gradient!` exists to avoid. Retained as the oracle the
seeded path is tested against at one, two and three levels
(`nested_gradient = true`), and nothing else: it runs the whole objective
under a closure's dual type, a compile of the filter and its reverse pass, so a
failing unit goes to `_laplace_unit_gradient_fallback!` instead.
"""
function _laplace_nested_gradient(laplace::CTSEMLaplaceObjective,
    theta::Vector{Float64}, Ls::Vector{Matrix{Float64}},
    curvature::AbstractVector; unitweights::Vector{Float64}=Float64[])
    nunits = length(laplace.units.members)
    total_of = function (x)
        S = eltype(x)
        wsd = _laplace_workspace!(laplace, S, length(x))
        Lsd = _laplace_popchols(x, laplace.spec)
        accumulated = zero(S)
        for U in 1:nunits
            w = isempty(unitweights) ? _laplace_unit_weight(laplace, U) :
                unitweights[U]
            w == 0 && continue
            uhat = laplace.modes[U]
            ud = _laplace_dual_unit_mode(laplace, U, x, Lsd, uhat, curvature[U], wsd)
            accumulated += w * _laplace_unit_term(laplace, U, x, Lsd, ud, wsd)
        end
        return accumulated + _ctsem_log_prior(laplace.objective, x)
    end
    return _ctsem_gradient(total_of, theta)
end

"""
    _laplace_shifted_values(laplace, theta, Ls, effect_of)

Every subject's raw vector as a filter is handed it: the population vector
shifted by the random effects of each unit the subject belongs to, and *not*
by its TI-predictor effects. `effect_of(U)` returns unit `U`'s latent vector.

This is the vector the Laplace term itself filters -- `_laplace_member_values`,
then the filter, which adds TI-predictor effects on its first line -- so it is
the one every other filtering consumer on this route must be handed as well:
`ctsem_kalman`, `ctsem_generate`, `ctsem_generate_states`, the effect draws
behind leave-one-row-out, the substep mesh. A filter handed the vector with TI
effects already in it applies them a second time, and nothing fails: the
likelihood, the estimates and the gradients never pass through here, only the
trajectories, residuals and generated data do.

So a subject's vector is built here and nowhere else. The one step taken after
it is `_laplace_add_ti_effects`, for reporting what a subject's parameters are.

A subject no unit reached is `NaN`, so it would filter as not finite rather
than at whatever the allocation held.
"""
function _laplace_shifted_values(laplace::CTSEMLaplaceObjective,
    theta::Vector{Float64}, Ls::Vector{<:AbstractMatrix}, effect_of)
    units = laplace.units
    out = fill(NaN, length(laplace.objective.subject_objectives), length(theta))
    for U in eachindex(units.members)
        u = effect_of(U)
        for (m, i) in enumerate(units.members[U])
            out[i, :] = _laplace_member_values(theta, laplace.spec, Ls, u,
                units.offsets[U][m])
        end
    end
    return out
end

"""
    _laplace_add_ti_effects(laplace, shifted)

`shifted`, one row per subject, with each subject's TI-predictor effects added
by the filter's own `_materialize_subject_values!`: what that subject's raw
parameters are, for pushing through the transforms and reporting. Never for
handing to a filter, which adds them itself; see `_laplace_shifted_values`.
"""
function _laplace_add_ti_effects(laplace::CTSEMLaplaceObjective,
    shifted::AbstractMatrix)
    out = Matrix{Float64}(undef, size(shifted))
    buffer = Float64[]
    for (i, subject) in enumerate(laplace.objective.subject_objectives)
        row = view(shifted, i, :)
        _materialize_subject_values!(buffer, row, subject.params,
            _ctsem_tipred_vector(subject.tipreds, row))
        # Without the TI predictor tail (`EKFParameters.ti_tail`).
        out[i, :] = view(buffer, 1:size(out, 2))
    end
    return out
end

"""
    ctsem_laplace_subject_values(laplace, values; from_level=1, ti_effects=true)

Each subject's own raw parameter vector at the current inner modes: the
population vector shifted by that subject's random effects, and then by its
TI-predictor effects.

Both shifts come from the code that already applies them during fitting --
`_laplace_member_values` and the engine's own `_materialize_subject_values!`
-- rather than being reconstructed by the caller. That matters because the
caller is the R side's subject-parameter reporting, and a second, slightly
different copy of "what parameters does this subject have" is exactly the kind
of divergence that shows up as a summary disagreeing with the fit.

`ti_effects = false` stops before the second shift and returns what a filter is
handed instead, which is what the `subject_values` keyword of `ctsem_kalman`,
`ctsem_generate` and `ctsem_generate_states` takes: the filter adds each
subject's TI-predictor effects itself, so a vector that already carries them
has them twice.

Returns `nsubjects x length(values)`; push a row through the model's transforms
to get that subject's parameter matrices.
"""
function ctsem_laplace_subject_values(laplace::CTSEMLaplaceObjective,
    values::AbstractVector; from_level::Integer=1, ti_effects::Bool=true)
    theta = _laplace_extend(laplace, collect(Float64, values))
    Ls = _laplace_popchols(theta, laplace.spec)
    # Every unit's mode on the pool, as an evaluation solves them: each writes
    # only its own `laplace.modes[U]`, and the slot its task holds. Solved one
    # unit after another, the plug-in Kalman passes an adequacy check makes,
    # two a parameter, ran on one core -- 28 s each on the Fisher example's
    # six-latent, 11-effect model, 97 minutes in all.
    _laplace_parallel(laplace, eachindex(laplace.units.members)) do U
        _laplace_solve_unit_mode!(laplace, U, theta, Ls)
        return true
    end
    shifted = _laplace_shifted_values(laplace, theta, Ls, U ->
        _laplace_restrict_levels(laplace, U, laplace.modes[U], from_level))
    # Deviations the subject filter integrates (`CTSEMHybrid`), at their
    # conditional modes given each subject's whole record and its effects'
    # modes: the subject level's own, so only where that level is kept.
    from_level <= 1 && _hybrid_add_modes!(shifted, laplace, theta, Ls)
    return ti_effects ? _laplace_add_ti_effects(laplace, shifted) : shifted
end

"""
    ctsem_laplace_subject_values(laplace, values, effects; ti_effects=true, from_level=1)

Each subject's own raw parameter vector at the random effects it is *given*,
rather than at the conditional modes solved from the data.

The method above estimates each unit's effects as a mode. That is the right
answer for a fit that integrated them out, and the wrong one for a fit that
sampled them: a sampler already has a draw of every effect, and pairing draw
`s` of the parameters with draw `s` of the effects is what makes a posterior
predictive integrate over the random effects instead of conditioning on a
point estimate of them.

`effects` is one draw's natural deviations as a sampled fit reports them: each
block's `S u` on its level's parameters, in `ctsem_laplace_deviation_layout`'s
layout. Deviations rather than the sampler's coordinates `u`, so a draw means
the same thing whichever square root of the population covariance it was made
under.

Everything after the slicing is shared with the mode method, including what
`ti_effects` and `from_level` mean, so the two cannot drift in how a shifted
parameter vector is built.

Returns `nsubjects x length(values)`.
"""
function ctsem_laplace_subject_values(laplace::CTSEMLaplaceObjective,
    values::AbstractVector, effects::AbstractVector; ti_effects::Bool=true,
    from_level::Integer=1)
    theta = _laplace_extend(laplace, collect(Float64, values))
    shifted = _laplace_shifted_values_from_deviations(laplace, theta, effects;
        from_level=from_level)
    return ti_effects ? _laplace_add_ti_effects(laplace, shifted) : shifted
end

"""
    ctsem_laplace_subject_values(laplace, draws, effects; ti_effects=true, from_level=1)

The method above for a whole sample at once: `draws[s, :]` is one draw of the
parameters and `effects[s, :]` the natural deviations drawn with it, so each
subject's vector at draw `s` is built from the pair. Batched because the caller
is the summary, which has a sample rather than a point, and one call a draw
would cost a bridge round trip each.

Returns `ndraws x nsubjects x npar`, as the linearised method does.
"""
function ctsem_laplace_subject_values(laplace::CTSEMLaplaceObjective,
    draws::AbstractMatrix, effects::AbstractMatrix; ti_effects::Bool=true,
    from_level::Integer=1)
    size(effects, 1) == size(draws, 1) || throw(DimensionMismatch(string(
        "effects has ", size(effects, 1), " draws for ", size(draws, 1),
        " parameter draws")))
    draws = _laplace_extend_rows(laplace, draws)
    ndraws = size(draws, 1)
    nsubjects = length(laplace.objective.subject_objectives)
    out = zeros(Float64, ndraws, nsubjects, size(draws, 2))
    for s in 1:ndraws
        out[s, :, :] = ctsem_laplace_subject_values(laplace,
            collect(Float64, view(draws, s, :)), view(effects, s, :);
            ti_effects=ti_effects, from_level=from_level)
    end
    return out
end

"""
    _laplace_filter_values(laplace, values; from_level, effects, subject_values)

The per-subject matrix a Laplace method hands the wrapped objective's filter:
`subject_values` as the caller supplied it, else the vectors at `effects`, else
at the conditional modes with the levels inside `from_level` left out. Always
before TI-predictor effects (`_laplace_shifted_values`), including a supplied
`subject_values`, which is why the R side asks for those with
`ti_effects = false`.

One function for all three filtering entry points, so that what a filter is
handed on this route is decided once.
"""
function _laplace_filter_values(laplace::CTSEMLaplaceObjective,
    values::AbstractVector; from_level::Integer=1,
    effects::Union{Nothing,AbstractVector}=nothing,
    subject_values::Union{Nothing,AbstractMatrix}=nothing)
    if subject_values !== nothing
        nsubjects = length(laplace.objective.subject_objectives)
        size(subject_values, 1) == nsubjects || throw(ArgumentError(
            "subject_values has $(size(subject_values, 1)) rows for " *
            "$nsubjects subjects."))
        # A subject's vector carries any stated population values
        # (`CTSEMAnchors`) after the free parameters, as every vector this
        # route builds does.
        width = length(values) + _ctsem_anchor_append(laplace.objective.params,
            length(values))
        size(subject_values, 2) == width || throw(ArgumentError(
            "subject_values has $(size(subject_values, 2)) columns for " *
            "$width parameters."))
        return subject_values
    end
    effects === nothing ||
        return ctsem_laplace_subject_values(laplace, values, effects; ti_effects=false)
    return ctsem_laplace_subject_values(laplace, values; from_level=from_level,
        ti_effects=false)
end

export ctsem_laplace_subject_values

"""
    ctsem_auto_substeps(laplace, values; tol, max_substeps, passes, floor_rule, fallback)

The substep mesh for a Laplace objective, with each subject measured at its
conditional random-effect modes at `values`.

A mesh is measured along the state path the filter takes, and on this route
that path depends on the random effects: a subject is filtered at the
population vector shifted by `L u`. Every evaluation of the Laplace term takes
its value and its curvature at the inner mode, so that is where the
linearisation has to be accurate, and that is where the mesh is measured. The
effects at zero would measure the population's system instead, which for a
subject whose effect is not small is a different path -- with a varying
manifest mean, the filter moves the latent state to absorb the subject's
offset -- and not one the fit ever evaluates.

The modes are solved under the mesh the objective already carries, since no
other exists before one is chosen; the R side chooses again at the optimum,
where that mesh is the fit's own. A unit whose inner problem is not finite is
measured at the origin, the population vector, and if the filter is not finite
there either, `finite` says so as it does for any objective. The solve leaves
its modes in `laplace.modes`, as `ctsem_laplace_subject_values` does.

The keywords, and what is returned, are the `CTSEMObjective` method's. Each
subject's shifted vector is one row of the matrix that method takes, before
TI-predictor effects, which the filter adds exactly as it does in the fit.
`cores` is the caller's chunk ceiling for the mode solves
(`_laplace_modes_or_origin`). No mode is solved where no subject's mesh is
measured (`_ctsem_mesh_measured`): the floor is the answer wherever a subject
is filtered.
"""
function ctsem_auto_substeps(laplace::CTSEMLaplaceObjective, values::AbstractVector;
    cores::Integer=0, kwargs...)
    theta = _laplace_extend(laplace, collect(Float64, values))
    Ls = _laplace_popchols(theta, laplace.spec)
    effects = _laplace_modes_or_origin(laplace, theta, Ls;
        solve=_ctsem_mesh_measured(laplace.objective), cores=cores)
    shifted = _laplace_shifted_values(laplace, theta, Ls, U -> effects[U])
    return ctsem_auto_substeps(laplace.objective, shifted; kwargs...)
end

# The plan likewise, each subject at its random-effect modes, and none solved
# where no row iterates: a linear measurement has no plan to learn.
function ctsem_relin_plan(laplace::CTSEMLaplaceObjective, values::AbstractVector;
    cores::Integer=0)
    _ctsem_relin_planned(laplace.objective) || return nothing
    theta = _laplace_extend(laplace, collect(Float64, values))
    Ls = _laplace_popchols(theta, laplace.spec)
    effects = _laplace_modes_or_origin(laplace, theta, Ls; cores=cores)
    shifted = _laplace_shifted_values(laplace, theta, Ls, U -> effects[U])
    return ctsem_relin_plan(laplace.objective, shifted)
end

"""
    _laplace_modes_or_origin(laplace, theta, Ls; solve=true, cores=0)

Each unit's conditional mode at `theta`, the origin for a unit whose inner
problem is not finite there: where a substep mesh or an iteration plan is
measured. Solved on the pool under the chunk ceiling `cores`, as an evaluation
solves them (`ctsem_laplace_subject_values`). One unit after another, as they
were until 2026-11-15, a fit's start searched every unit's mode on one thread
before its first evaluation, and before asking whether any row iterates, so
for a linear measurement too: 18 minutes of each start of the affect pilot's
tied model at sixteen threads (dev2). `solve = false` is the origin for every
unit, for a caller whose answer does not depend on where a subject is filtered.
"""
function _laplace_modes_or_origin(laplace::CTSEMLaplaceObjective,
    theta::Vector{Float64}, Ls; solve::Bool=true, cores::Integer=0)
    units = eachindex(laplace.units.members)
    effects = [zeros(Float64, laplace.units.dims[U]) for U in units]
    solve || return effects
    _ctsem_with_max_chunks(cores) do
        _laplace_parallel(laplace, units) do U
            solved = _laplace_solve_unit_mode!(laplace, U, theta, Ls)
            isfinite(solved.value) && (effects[U] = copy(solved.u))
            return true
        end
    end
    return effects
end

"""
    ctsem_state_dimension(laplace)

How many innovations the design needs. That does not depend on how the random
effects are handled -- it is a property of the subjects, their rows and their
substeps -- so a caller holding a Laplace objective can size an innovation
vector without unwrapping it.
"""
ctsem_state_dimension(laplace::CTSEMLaplaceObjective) =
    ctsem_state_dimension(laplace.objective)

"""
    ctsem_state_layout(laplace)

The inner objective's layout. A Laplace fit's random effects are not carrier
states, so the innovation vector describes the dynamic states alone.
"""
ctsem_state_layout(laplace::CTSEMLaplaceObjective) =
    ctsem_state_layout(laplace.objective)

"""
    ctsem_generate_states(laplace, values, z, base; effects, subject_values)

One dataset with each subject's trajectory drawn from *its own* model.

`values` is the population parameter vector. `effects` is one draw of the
random effects as natural deviations, in `ctsem_laplace_deviation_layout`'s
layout, from which each subject's own parameter vector is built; `subject_values` supplies those vectors directly
instead, before TI-predictor effects as `ctsem_kalman` takes them. Given
neither, each subject is put at its conditional mode, matching what
`ctsem_generate` does.

The states are drawn afresh here -- from the process, at that subject's own
parameters -- and never carried over from anything a fit sampled. What comes
from a fit is the individual differences; the trajectory is regenerated
conditional on the subject-specific model.
"""
function ctsem_generate_states(laplace::CTSEMLaplaceObjective,
    values::AbstractVector, z::AbstractVector, base::AbstractMatrix;
    effects::Union{Nothing,AbstractVector}=nothing,
    subject_values::Union{Nothing,AbstractMatrix}=nothing, kwargs...)
    persubject = _laplace_filter_values(laplace, values; effects=effects,
        subject_values=subject_values)
    return ctsem_generate_states(laplace.objective, persubject, z, base; kwargs...)
end

"""
    _laplace_restrict_levels(laplace, U, u, from_level)

A copy of the unit's latent vector with every level inside `from_level` zeroed.

Naming a level means "this level and everything outside it": `from_level = 1`
keeps all of them, which is the ordinary subject-level answer; a value one past
the last level keeps none, which is the population answer. Zeroing rather than
dropping keeps the vector's layout intact, so nothing downstream has to know a
restriction happened.
"""
function _laplace_restrict_levels(laplace::CTSEMLaplaceObjective, U::Integer,
    u::Vector{Float64}, from_level::Integer)
    from_level <= 1 && return copy(u)
    out = copy(u)
    units = laplace.units
    for (m, _) in enumerate(units.members[U])
        for l in 1:min(from_level - 1, nlevels(laplace.spec))
            k = nlatent(laplace.spec.levels[l])
            k == 0 && continue
            base = units.offsets[U][m][l]
            @inbounds for q in 1:k
                out[base + q] = 0.0
            end
        end
    end
    return out
end

"""
    ctsem_kalman(laplace, values; from_level=1, subject_matrices=true, subject_values=nothing)

Filter a Laplace fit with each subject at its own realized parameters.

`from_level` selects which levels of random effect are included: 1 (the
default) gives each subject its own estimate, 2 gives study-level effects only
so every subject in a study shares its mean trajectory, and one past the last
level gives the population trajectory with no random effects at all.

The random effects used are the *modes* -- estimated from all of a subject's
data at once. That makes these the smoothed-equivalent trajectories, not
filtered ones: an augmented fit's carrier states are updated observation by
observation, so its filtered output shows a random effect being learned, and
this cannot. The R side says so when it is used.

`subject_values` supplies those per-subject vectors instead of solving for them
here, as an `nsubjects x length(values)` matrix in this objective's subject
order. It exists because a prediction call may filter over different rows than
the fit did -- a subset of subjects, an interpolated time grid, observations
withheld -- and a mode re-solved against those rows is not the fitted one. In
the extreme it is not even close: withhold every observation and there is
nothing left to condition on, so the mode collapses to zero and every subject
silently reverts to the population parameters. The caller holds the fitted
objective and can compute the modes against the data they were fitted to, so
that is where they come from.

Those rows are *before* TI-predictor effects --
`ctsem_laplace_subject_values(fitted, values; ti_effects=false)` -- because the
filter adds each subject's effects itself, from this objective's predictors,
exactly as it does in the fit.
"""
function ctsem_kalman(laplace::CTSEMLaplaceObjective, values::AbstractVector;
    from_level::Integer=1, subject_matrices::Bool=true, fields=String[], compact::Bool=false,
    subject_values::Union{Nothing,AbstractMatrix}=nothing, linear::Bool=false)
    persubject = _laplace_filter_values(laplace, values; from_level=from_level,
        subject_values=subject_values)
    return ctsem_kalman(laplace.objective, persubject;
        subject_matrices=subject_matrices, fields=fields, compact=compact, linear=linear)
end

# One draw of `ctsem_kalman_subject_matrices` on the Laplace route.
function _kalman_draw_subject_matrices(laplace::CTSEMLaplaceObjective,
    draws::AbstractMatrix, d::Integer, subject_values, from_level::Integer)
    values = Vector{Float64}(view(draws, d, :))
    rows = subject_values === nothing ? nothing :
        Matrix{Float64}(view(subject_values, d, :, :))
    return ctsem_kalman(laplace, values; from_level=from_level,
        subject_matrices=true, fields=["subject_loglik"],
        subject_values=rows).subject_matrices
end

"""
    _laplace_primal_curvature(laplace, theta, Ls)

Solve every unit's mode and factorize its curvature, returning the factors.

Shared by the places that need a primal solve later -- the nested gradient, the
per-unit scores, the mode Jacobian -- so that "solve the modes, then factorize"
is written once.
"""
function _laplace_primal_curvature(laplace::CTSEMLaplaceObjective,
    theta::Vector{Float64}, Ls::Vector{Matrix{Float64}})
    nunits = length(laplace.units.members)
    out = Vector{_LaplaceFactorization{Float64}}(undef, nunits)

    # Chunked, like the identical work inside `run_primal`.
    #
    # This loop is every unit's mode solve followed by its curvature and
    # factorization -- the same six lines `ctsem_laplace_evaluate` runs across
    # chunks. Here it ran serially, and worse, it omitted the `slot` argument
    # that both inner calls take, so every unit shared adjoint workspace 1.
    # That is what made it unthreadable rather than merely unthreaded:
    # `_laplace_solve_unit_mode!` and `_laplace_unit_curvature` both default
    # `slot` to 1, and two units on one slot corrupt each other's workspace.
    #
    # Its two callers, `ctsem_laplace_mode_jacobian` and
    # `ctsem_subject_gradients`, are top-level entry points rather than
    # anything reached from inside a chunk, so there is no nesting to worry
    # about. Each unit is written by exactly one chunk -- `out[U]`,
    # `laplace.modes[U]`, `laplace.mode_repaired[U]` -- so the only sharing was
    # the workspace, and a slot per chunk removes it.
    nchunks = _ctsem_nchunks(nunits)
    # Slot bands. This function sizes `laplace.workspaces`, so this function is
    # what decides how many slots each chunk may divide: chunk `c` owns
    # `(c-1)*width+1` upward for `width` slots, and hands that band to anything
    # below it that can spend it. Nothing downstream invents a slot, which is why
    # the routes that size this vector themselves -- quadrature, and the
    # sampler's per-chain blocks -- are unaffected by any of it.
    _laplace_ensure_pool!(laplace)
    # Written out rather than held in a closure. `width` is captured by the
    # per-chunk worker either way, and a captured variable that a closure also
    # reads is the shape Julia boxes -- which turns every call that takes it
    # into a dynamic one. Two integers are not worth a closure.
    ranges = nchunks > 1 ?
        _ctsem_chunk_assignment(_laplace_unit_weights(laplace), nchunks) :
        [1:nunits]

    run = function (c)
        @inbounds for U in ranges[c]
            _laplace_solve_unit_mode!(laplace, U, theta, Ls)
            u = laplace.modes[U]
            blocks = laplace.units.blocks[U]
            M = isempty(u) ? CTSEMBlockMatrix(Float64, blocks) :
                _laplace_unit_curvature(laplace, U, theta, Ls, u)
            fac = _laplace_factor_repaired!(M, blocks)
            laplace.mode_repaired[U] = fac.repaired
            out[U] = (fac.factors, fac.coupling)
        end
        return nothing
    end
    _laplace_parallel(laplace, 1:nchunks) do c
        run(c)
        return true
    end
    return out
end

"""
    ctsem_laplace_mode_jacobian(laplace, values)

`dzhat/dtheta` for every unit: how each unit's inner mode moves when the
population parameters move.

The mode is defined implicitly by `dg/dz = 0`, so differentiating that gives
`dzhat/dtheta = M^-1 d2g/dz dtheta`, `M` the curvature at the mode: the unit's
stored factors, as one Newton step from the mode would solve with. Row `a` of
`d2g/dz dtheta` is the derivative along `z_a` of the gradient with respect to
`theta` (`_laplace_unit_theta_gradient`), one seeded reverse pass at the type
the Laplace fit's seeded sweeps run at, giving every parameter's column at
once (`_laplace_mode_cross`).

Costs one such pass per coordinate of each unit, once, which is why it is
worth computing here and reusing across every posterior draw rather than
re-solving a mode per draw. It was forward mode over the parameters, one pass
per chunk of them under a closure's dual type: a compile of the filter and its
reverse pass at a session's first call.

Returns a vector of `dim(u) x npar` matrices, one per unit.

With deviations each member's filter integrates (`CTSEMHybrid`), a unit's rows
are its effects and then, member by member, one per hybrid item in the order
`_laplace_effect_posterior` gives -- each the item's conditional mode, which
moves with the parameters directly and through the effects' mode -- and an
item the member never observes is a row of zeros, its mode the prior's.
"""
function ctsem_laplace_mode_jacobian(laplace::CTSEMLaplaceObjective,
    values::AbstractVector)
    n = length(values)
    J = _laplace_mode_jacobian(laplace,
        _laplace_extend(laplace, collect(Float64, values))).jacobians
    return [size(j, 2) == n ? j : j[:, 1:n] for j in J]
end

"""
    _laplace_mode_jacobian(laplace, theta)

`ctsem_laplace_mode_jacobian`'s Jacobians, and each unit's mode in the same
coordinates (`modes`) at `theta`.
"""
function _laplace_mode_jacobian(laplace::CTSEMLaplaceObjective, theta::Vector{Float64})
    _laplace_check_indices(laplace, length(theta))
    units = laplace.units
    nunits = length(units.members)
    Ls = _laplace_popchols(theta, laplace.spec)
    hessians = _laplace_primal_curvature(laplace, theta, Ls)
    dL = _laplace_level_chol_derivatives(theta, laplace.spec)
    positions = [_laplace_level_positions(laplace.spec, l)
        for l in eachindex(laplace.spec.levels)]
    hyb = laplace.objective.params.hybrid
    nh = _hybrid_on(hyb) ? _hybrid_neff(hyb) : 0
    slot = nh > 0 ? invperm(sortperm(hyb.effect)) : Int[]
    out = Vector{Matrix{Float64}}(undef, nunits)
    modes = Vector{Vector{Float64}}(undef, nunits)
    for U in 1:nunits
        d = units.dims[U]
        nm = length(units.members[U])
        D = d + nh * nm
        if D == 0
            out[U] = zeros(Float64, 0, length(theta))
            modes[U] = Float64[]
            continue
        end
        uhat = laplace.modes[U]
        out[U] = if nh == 0
            _laplace_unit_mode_jacobian(laplace, U, theta, Ls, dL, positions, uhat,
                hessians[U])
        else
            _laplace_hybrid_mode_jacobian(laplace, U, theta, Ls, dL, positions, uhat,
                D, nh, slot)
        end
        if nh == 0
            modes[U] = copy(uhat)
        else
            # The effects' mode as solved, and the deviations' conditional modes
            # given it.
            modes[U] = zeros(Float64, D)
            modes[U][1:d] .= uhat
            hook = _hybrid_member_modes(laplace, U, theta, Ls, copy(uhat),
                _laplace_workspace!(laplace, Float64, length(theta)))
            if hook !== nothing
                for m in 1:nm, (c, k) in enumerate(hook.items[m])
                    modes[U][d + (m - 1) * nh + slot[k]] = hook.dhat[m][c]
                end
            end
        end
    end
    return (jacobians=out, modes=modes)
end

export ctsem_laplace_mode_jacobian

"""
    _laplace_mode_cross(laplace, U, theta, Ls, dL, positions, z, layout)

`d2g/dz dtheta` at `z`, `size(z) x npar`, or `nothing` if a member cannot be
evaluated: row `a` the derivative along `z_a` of the unit objective's gradient
with respect to `theta` (`_laplace_unit_theta_gradient`), one pass seeded in
`z`, at the seed type the soft-direction quadrature's passes and the seeded sweeps use.
`layout` as there: `nothing` for the unit's own coordinates, the joint layout
for `z = (u, d_1, ...)`.
"""
function _laplace_mode_cross(laplace::CTSEMLaplaceObjective, U::Integer,
    theta::Vector{Float64}, Ls::Vector{Matrix{Float64}}, dL, positions,
    z::Vector{Float64}, layout)
    D = length(z)
    npar = length(theta)
    H = zeros(Float64, D, npar)
    # By the hand-coded sweeps, a chunk of coordinates a pass
    # (`_tan_laplace_theta_gradient!`).
    W = last(_CTSEM_CURVATURE_WIDTHS[])
    Gt = zeros(Float64, npar, 1 + W)
    Gz = zeros(Float64, D, 1 + W)
    B = zeros(Float64, D, W)
    for first in 1:W:D
        chunk = first:min(first + W - 1, D)
        fill!(B, 0.0)
        for (w, a) in enumerate(chunk)
            B[a, w] = 1.0
        end
        _tan_laplace_theta_gradient!(Gt, Gz, laplace, U, theta, Ls, dL, positions, z,
            B, length(chunk), layout) || return nothing
        @inbounds for (w, a) in enumerate(chunk), t in 1:npar
            H[a, t] = Gt[t, 1 + w]
        end
    end
    return H
end

"""`_laplace_mode_jacobian`'s rows for a unit of the layer's own coordinates."""
function _laplace_unit_mode_jacobian(laplace::CTSEMLaplaceObjective, U::Integer,
    theta::Vector{Float64}, Ls::Vector{Matrix{Float64}}, dL, positions,
    uhat::Vector{Float64}, curvature)
    npar = length(theta)
    d = length(uhat)
    H = _laplace_mode_cross(laplace, U, theta, Ls, dL, positions, uhat, nothing)
    H === nothing && return fill(NaN, d, npar)
    factors, coupling = curvature
    blocks = laplace.units.blocks[U]
    J = zeros(Float64, d, npar)
    @inbounds for t in 1:npar
        J[:, t] = _laplace_block_solve(factors, coupling, blocks, H[:, t])
    end
    return J
end

"""
`_laplace_mode_jacobian`'s rows for a unit whose members' filters integrate
deviations: in joint coordinates `(u, d_1, ...)`, whose mode is the effects'
mode and each member's deviations' conditional mode given it, by the same
identity on the joint curvature (`_hybrid_joint_curvature`), the rows laid out
as `_laplace_mode_jacobian` documents.
"""
function _laplace_hybrid_mode_jacobian(laplace::CTSEMLaplaceObjective, U::Integer,
    theta::Vector{Float64}, Ls::Vector{Matrix{Float64}}, dL, positions,
    uhat::Vector{Float64}, D::Integer, nh::Integer, slot::Vector{Int})
    npar = length(theta)
    d = length(uhat)
    members = laplace.units.members[U]
    nm = length(members)
    aws = _laplace_workspace!(laplace, Float64, npar)
    hook = _HybridModeHook{Float64}(nm)
    r = _laplace_unit_loglik_gradient(laplace, U, theta, Ls, uhat, aws,
        eachindex(members), nothing, _HYBRID_PROFILE, hook)
    isfinite(r.value) || return fill(NaN, D, npar)
    layout = _hybrid_layout(d, hook.q)
    z0 = zeros(Float64, layout.n)
    z0[1:d] .= uhat
    for m in 1:nm, c in 1:layout.q[m]
        z0[layout.offs[m] + c] = hook.dhat[m][c]
    end
    H = _laplace_mode_cross(laplace, U, theta, Ls, dL, positions, z0, layout)
    H === nothing && return fill(NaN, D, npar)
    M = Matrix{Float64}(_hybrid_joint_curvature(laplace, U, theta, Ls, z0,
        layout).diag[1])
    F = cholesky(Symmetric((M .+ transpose(M)) ./ 2); check=false)
    issuccess(F) || return fill(NaN, D, npar)
    Jz = F \ H
    J = zeros(Float64, D, npar)
    J[1:d, :] .= Jz[1:d, :]
    for m in 1:nm, (c, k) in enumerate(hook.items[m])
        J[d + (m - 1) * nh + slot[k], :] .= Jz[layout.offs[m] + c, :]
    end
    return J
end

"""
    ctsem_laplace_subject_values(laplace, draws, thetahat; tolerance = 0.1)

Each subject's own raw parameter vector at every posterior draw.

Each subject's deviation from the population, `L u` at its mode, is
linearised about `thetahat` on the raw scale, the population root with the
mode:

    L(theta) uhat(theta) ~= Lhat uhat + Lhat J step + dL(step) uhat

with `step = theta - thetahat`, `J` the mode's derivative
(`_laplace_mode_jacobian`) and `dL` the root's
(`_laplace_level_chol_derivatives`). The population vector itself is each
draw's own. The deviation, not the mode's coordinates, is what is linearised:
a person whose data determine its values keeps them when a draw moves a
population sd, while its coordinates go as one over that sd. With the root
rebuilt exactly at each draw and only the coordinates linearised, the
deviation scaled with each draw's sd: on a DDM fit of 17 persons with 1800
trials each, draws of one person's speed effect on the boundary reached 3.8
where the modes re-solved at those draws stayed between -0.18 and -0.12.

The linearisation's error is second order in the step, and the step is a
posterior draw's: on `ctsemtestfit` it was 7 where the values moved 12 over
the draws, and on the DDM fit up to 0.04 for the speed effect on the boundary
and 0.23 on the drift. So each unit's linearisation is checked at each draw
and moved where it is not within `tolerance` of the unit's mode there, in the
Newton decrement `sqrt(g' M^-1 g)`: the distance to the mode in the unit's own
posterior standard deviations (`_laplace_draw_refine`), on each unit's
curvature at the estimate taken to the draw. The check costs a gradient of the
unit at the draw, a tenth of a Newton step's cost on the DDM fit, and so does
each step on that curvature. A raw value
is then within `tolerance` times its conditional posterior sd of its value at
that draw's modes. `tolerance = Inf` keeps the linearisation unchecked, and a
small `tolerance` solves the modes. A unit not brought within `tolerance`
keeps its best point, and the count of such unit draws is warned about.

`ti_effects` and `from_level` mean what they do for the other methods:
`from_level = l` leaves out the effects of the levels inside `l`, so a draw at
a grouping level is that group's own values. A unit's effects are drawn
jointly over its levels and the inner ones then dropped, which leaves a draw
from the group's marginal posterior; the same `seed` at two `from_level`s
makes the same joint draw, so their difference is one level's share of it.

Deviations each member's filter integrates (`CTSEMHybrid`) are at their
conditional modes at the draw given the unit's effects
(`_hybrid_member_modes`), mapped by the draw's `B` (`_hybrid_dev_map`), a
filter pass per member and draw. With `tolerance = Inf` they are linearised as
the effects are, `B` to first order with their coordinates
(`ctsem_laplace_mode_jacobian`).

With `conditional = true` each draw also carries a draw of every unit's
effects from their conditional posterior given its data, `N(0, M^-1)` in the
unit's coordinates (`_laplace_effect_posterior`, deviations included), added
to its values: plausible values, whose spread is the population
parameters' uncertainty and each person's own. Without it the spread is the
population parameters' alone, which for a person with little data is far too
narrow. The posterior's covariance is taken at `thetahat`, as the mode's
Jacobian is, and mapped to the raw scale by the root at `thetahat`. `seed`
makes those draws reproducible from the R side's seed. A
unit whose curvature cannot be factorized keeps its linearised mode, and the
count of such units is warned about.

Returns `ndraws x nsubjects x npar`, NaN at a draw whose population covariance
does not factor (`_laplace_draw_popchols`, and the hybrid's block,
`_hybrid_dev_map`).
"""
function ctsem_laplace_subject_values(laplace::CTSEMLaplaceObjective,
    draws::AbstractMatrix, thetahat::AbstractVector; ti_effects::Bool=true,
    conditional::Bool=false, seed::Integer=1, from_level::Integer=1,
    tolerance::Real=0.1)
    # The Jacobian is computed here rather than handed in: it is a vector of
    # matrices, and round-tripping one through the R bridge only to send it
    # straight back costs two marshalling steps for no gain.
    centre = _laplace_extend(laplace, collect(Float64, thetahat))
    draws = _laplace_extend_rows(laplace, draws)
    linear = _laplace_mode_jacobian(laplace, centre)
    ndraws = size(draws, 1)
    npar = size(draws, 2)
    nsubjects = length(laplace.objective.subject_objectives)
    units = laplace.units
    hyb = laplace.objective.params.hybrid
    nh = _hybrid_on(hyb) ? _hybrid_neff(hyb) : 0
    items = nh > 0 ? sortperm(hyb.effect) : Int[]
    lv = laplace.spec.levels[1]
    factors = conditional ? _laplace_conditional_factors(laplace, centre, linear, nh) :
        nothing
    # The roots at the estimate and their derivatives, and each unit's modes
    # with the levels inside `from_level` left out, for the first-order terms.
    Ls = _laplace_popchols(centre, laplace.spec)
    dL = _laplace_level_chol_derivatives(centre, laplace.spec)
    positions = [_laplace_level_positions(laplace.spec, l)
        for l in eachindex(laplace.spec.levels)]
    modes = [_laplace_restrict_levels(laplace, U, linear.modes[U][1:units.dims[U]],
        from_level) for U in eachindex(units.members)]
    hybrid = nh > 0 && from_level <= 1
    B = hybrid ? _hybrid_dev_map(hyb, lv, centre) : zeros(Float64, 0, 0)
    dB = hybrid ? _ctsem_jacobian(t -> vec(_hybrid_dev_map(hyb, lv, t)), centre) :
        zeros(Float64, 0, 0)
    rng = MersenneTwister(seed)
    out = zeros(Float64, ndraws, nsubjects, npar)
    nunits = length(units.members)
    checked = isfinite(tolerance)
    tol = Float64(tolerance)
    # Each unit's curvature at the estimate, which the check takes to each draw
    # through the roots' pseudo-inverses (`_laplace_draw_curvature`).
    Lpinv = Matrix{Float64}[pinv(L) for L in Ls]
    curvatures = Vector{Union{Nothing,CTSEMBlockMatrix{Float64}}}(nothing, nunits)
    checked && _laplace_parallel(laplace, eachindex(units.members)) do U
        dU = units.dims[U]
        dU == 0 && return true
        Mc = _laplace_unit_curvature(laplace, U, centre, Ls,
            linear.modes[U][1:dU])::CTSEMBlockMatrix{Float64}
        curvatures[U] = _laplace_copy_blockmatrix(Mc)
        return true
    end
    # Draws are checked a batch at a time, every unit of every draw in the batch
    # on the pool at once, so a unit that takes Newton steps holds one worker
    # rather than its whole draw: about 16 units a worker.
    batch = checked ? clamp(cld(16 * _laplace_pool_size(), max(nunits, 1)), 1,
        max(ndraws, 1)) : 1
    unsettled = 0
    for lead in 1:batch:ndraws
        span = lead:min(lead + batch - 1, ndraws)
        nb = length(span)
        thetas = Vector{Vector{Float64}}(undef, nb)
        noises = Vector{Union{Nothing,Vector{Union{Nothing,Vector{Float64}}}}}(nothing, nb)
        rootsets = Vector{Union{Nothing,Vector{Matrix{Float64}}}}(nothing, nb)
        rootsteps = Vector{Vector{Matrix{Float64}}}(undef, nb)
        linears = Vector{Vector{Vector{Float64}}}(undef, nb)
        maps = Vector{Matrix{Float64}}(undef, nb)
        # Each draw's pieces, in draw order, so the effects' stream is drawn as
        # one draw at a time draws it.
        for (j, s) in enumerate(span)
            theta = collect(Float64, view(draws, s, :))
            step = theta .- centre
            thetas[j] = theta
            noises[j] = factors === nothing ? nothing :
                Union{Nothing,Vector{Float64}}[F === nothing ? nothing :
                    F * randn(rng, size(F, 1)) for F in factors]
            # After the effects' draws, so a draw left out does not move the
            # others' stream. A draw outside the support stays NaN: a level's
            # covariance, or the block the filter integrates, does not factor
            # there.
            roots = _laplace_draw_popchols(theta, laplace.spec)
            Bt = nh > 0 ? _hybrid_dev_map(hyb, lv, theta) : zeros(Float64, 0, 0)
            if roots === nothing || any(isnan, Bt)
                out[s, :, :] .= NaN
                continue
            end
            rootsets[j] = roots
            rootsteps[j] = _laplace_root_step(laplace.spec, dL, positions, step)
            linears[j] = [linear.modes[U] .+ linear.jacobians[U] * step
                for U in eachindex(units.members)]
            maps[j] = Bt
        end
        # Each unit's linearisation checked at the draw and moved where it is
        # not within `tolerance` of the mode there, and its values built at the
        # draw from the coordinates checked: at a reduced-rank level the
        # linearised deviation leaves the draw's loadings, and only its part in
        # them is what the check measures. `nothing` keeps the linearised
        # values. The region's locals are named apart from the loop's, which a
        # closure would otherwise share.
        stepped = Matrix{Union{Nothing,Vector{Float64}}}(nothing, nb, nunits)
        hooks = Matrix{Union{Nothing,_HybridModeHook{Float64}}}(nothing, nb, nunits)
        settled = fill(true, nb, nunits)
        if checked
            work = [(j, U) for j in 1:nb if rootsets[j] !== nothing
                for U in eachindex(units.members)]
            _laplace_parallel(laplace, work) do item
                jd, U = item
                slotws = _laplace_workspace!(laplace, Float64, npar)
                Ld = rootsets[jd]::Vector{Matrix{Float64}}
                dU = units.dims[U]
                ustart = dU == 0 ? Float64[] :
                    _laplace_draw_start(laplace, U, linear.modes[U][1:dU],
                        linears[jd][U][1:dU], Ls, rootsteps[jd], Ld)
                if ustart === nothing
                    settled[jd, U] = false
                    return true
                end
                found = dU == 0 ? (u=ustart, how=0) :
                    _laplace_draw_refine(laplace, U, thetas[jd], Ld, Lpinv, ustart,
                        curvatures[U], slotws, tol)
                settled[jd, U] = found.how < 8
                if hybrid
                    hk = _hybrid_member_modes(laplace, U, thetas[jd], Ld, found.u,
                        slotws)
                    hk === nothing && (settled[jd, U] = false)
                    hooks[jd, U] = hk
                    stepped[jd, U] = hk === nothing ? nothing : found.u
                else
                    stepped[jd, U] = found.u
                end
                return true
            end
            unsettled += count(!, settled)
        end
        for (j, s) in enumerate(span)
            rootsets[j] === nothing && continue
            theta = thetas[j]
            step = theta .- centre
            noise = noises[j]
            Lt = rootsets[j]::Vector{Matrix{Float64}}
            dLs = rootsteps[j]
            w = linears[j]
            Bt = maps[j]
            # The linearisation, which a unit within `tolerance` keeps.
            shifted = _laplace_shifted_values(laplace, theta, Ls, U ->
                _laplace_restrict_levels(laplace, U, w[U][1:units.dims[U]], from_level))
            for U in eachindex(units.members), (m, i) in enumerate(units.members[U])
                _laplace_level_shift!(view(shifted, i, :), laplace.spec, dLs, modes[U],
                    units.offsets[U][m])
            end
            # The integrated deviations are the subject level's own.
            if hybrid
                dBs = reshape(dB * step, size(B))
                for U in eachindex(units.members), (m, i) in enumerate(units.members[U])
                    at = units.dims[U] + (m - 1) * nh
                    for (c, k) in enumerate(items), p in axes(B, 1)
                        b = B[p, k] * w[U][at + c] + dBs[p, k] * linear.modes[U][at + c]
                        iszero(b) || (shifted[i, lv.re_index[p]] += b)
                    end
                end
            end
            # The moved units' values, built at the draw.
            for U in eachindex(units.members)
                u1 = stepped[j, U]
                u1 === nothing && continue
                ur = _laplace_restrict_levels(laplace, U, u1, from_level)
                for (m, i) in enumerate(units.members[U])
                    shifted[i, :] = _laplace_member_values(theta, laplace.spec, Lt, ur,
                        units.offsets[U][m])
                    hybrid || continue
                    hook = hooks[j, U]::_HybridModeHook{Float64}
                    for (c, k) in enumerate(hook.items[m]), p in axes(Bt, 1)
                        b = Bt[p, k] * hook.dhat[m][c]
                        iszero(b) || (shifted[i, lv.re_index[p]] += b)
                    end
                end
            end
            # The conditional draws, on the raw scale through the estimate's roots.
            if noise !== nothing
                for U in eachindex(units.members)
                    z = noise[U]
                    z === nothing && continue
                    d = units.dims[U]
                    zr = _laplace_restrict_levels(laplace, U, z[1:d], from_level)
                    for (m, i) in enumerate(units.members[U])
                        row = view(shifted, i, :)
                        _laplace_level_shift!(row, laplace.spec, Ls, zr, units.offsets[U][m])
                        _laplace_ti_direction!(row, units.offsets[U][m], zr)
                        hybrid || continue
                        at = d + (m - 1) * nh
                        for (c, k) in enumerate(items), p in axes(B, 1)
                            b = B[p, k] * z[at + c]
                            iszero(b) || (shifted[i, lv.re_index[p]] += b)
                        end
                    end
                end
            end
            out[s, :, :] = ti_effects ? _laplace_add_ti_effects(laplace, shifted) : shifted
        end
    end
    unsettled > 0 && @warn string("At ", unsettled, " of ", ndraws * nunits,
        " unit draws the subject values could not be brought within ", tolerance,
        " posterior sd of the modes at the draw.")
    return out
end

"""
    _laplace_root_step(spec, dL, positions, step)

Each level's population root's first-order change along `step`,
`sum_t step[positions[l][t]] * dL[l][t]` (`_laplace_level_chol_derivatives`),
`k x r` a level and zero for one without free scales.
"""
function _laplace_root_step(spec::CTSEMLaplaceSpec, dL, positions, step::AbstractVector)
    out = Vector{Matrix{Float64}}(undef, length(spec.levels))
    for l in eachindex(spec.levels)
        level = spec.levels[l]
        D = zeros(Float64, nrandomeffects(level), nlatent(level))
        for (t, position) in enumerate(positions[l])
            t <= length(dL[l]) || break
            D .+= step[position] .* dL[l][t]
        end
        out[l] = D
    end
    return out
end

"""
    _laplace_draw_start(laplace, U, uhat, ulin, Ls, dLs, Lt)

Unit `U`'s coordinates at a draw whose population roots are `Lt`, from the
raw-scale linearisation of its deviation (`ctsem_laplace_subject_values`): a
level block's deviation `Lhat ulin + dL(step) uhat`, with `ulin = uhat + J step`
and `Ls`, `dLs` the roots at the estimate and their change along the step
(`_laplace_root_step`), solved through `Lt` (least squares at a reduced-rank
level). Coordinates past the level blocks (missing TI values) keep `ulin`.
`nothing` where a root at the draw is singular.
"""
function _laplace_draw_start(laplace::CTSEMLaplaceObjective, U::Integer,
    uhat::Vector{Float64}, ulin::Vector{Float64}, Ls::Vector{Matrix{Float64}},
    dLs::Vector{Matrix{Float64}}, Lt::Vector{Matrix{Float64}})
    u0 = copy(ulin)
    units = laplace.units
    for l in eachindex(laplace.spec.levels)
        level = laplace.spec.levels[l]
        r = nlatent(level)
        (nrandomeffects(level) == 0 || r == 0) && continue
        # A block above the members' own is shared by them: solved once.
        seen = Int[]
        for m in eachindex(units.members[U])
            base = units.offsets[U][m][l]
            base in seen && continue
            push!(seen, base)
            block = (base + 1):(base + r)
            deviation = Ls[l] * ulin[block] .+ dLs[l] * uhat[block]
            coords = try
                Lt[l] \ deviation
            catch err
                err isa LinearAlgebra.SingularException || rethrow()
                return nothing
            end
            all(isfinite, coords) || return nothing
            u0[block] .= coords
        end
    end
    return u0
end

"""
    _laplace_draw_curvature(laplace, U, Mhat, Lt, Lpinv)

Unit `U`'s curvature at a posterior draw whose roots are `Lt`, from its
curvature `Mhat` at the estimate, in the draw's own coordinates: the prior's
`I` exactly, and the data's `B' (Mhat - I) B` on each level block, where
`B = pinv(Ls) Lt` (`Lpinv`) takes coordinates at the draw to those at the
estimate that give the same deviation, and is the identity on a block's
missing TI values. The data's part is first order in the step, and exact in
the deviation where `Ls` has full row rank, which a level with more
coordinates than effects has. `nothing` where a map is not finite.
"""
function _laplace_draw_curvature(laplace::CTSEMLaplaceObjective, U::Integer,
    Mhat::CTSEMBlockMatrix{Float64}, Lt::Vector{Matrix{Float64}},
    Lpinv::Vector{Matrix{Float64}})
    blocks = laplace.units.blocks[U]
    maps = Vector{Matrix{Float64}}(undef, length(blocks))
    widths = zeros(Int, length(blocks))
    for (b, block) in enumerate(blocks)
        r = nlatent(laplace.spec.levels[block.level])
        B = Matrix{Float64}(I, block.size, block.size)
        r > 0 && (B[1:r, 1:r] = Lpinv[block.level] * Lt[block.level])
        all(isfinite, B) || return nothing
        maps[b] = B
        widths[b] = r
    end
    M = _laplace_copy_blockmatrix(Mhat)
    for (b, block) in enumerate(blocks)
        D = copy(Mhat.diag[b])
        for j in 1:widths[b]
            D[j, j] -= 1.0
        end
        D = transpose(maps[b]) * D * maps[b]
        for j in 1:widths[b]
            D[j, j] += 1.0
        end
        M.diag[b] = D
        for (t, ancestor) in enumerate(block.ancestors)
            M.coupling[b][t] = transpose(maps[b]) * Mhat.coupling[b][t] * maps[ancestor]
        end
    end
    return M
end

"""
    _laplace_draw_refine(laplace, U, theta, Lt, Lpinv, u0, Mhat, aws, tolerance)

Unit `U`'s effects at a posterior draw `theta`, whose roots are `Lt`, within
`tolerance` of their mode there, from `u0`, the linearisation about the
estimate taken to the draw's coordinates (`_laplace_draw_start`). Distance is
the Newton decrement `sqrt(g' M^-1 g)`, the distance to the mode in the unit's
own posterior standard deviations, so a raw value is within `tolerance` times
its conditional posterior sd of its value at the mode.

The decrement is measured on the curvature at the estimate `Mhat` taken to the
draw (`_laplace_draw_curvature`), so the check costs a gradient. Over
`tolerance`, quasi-Newton steps are taken from that curvature, each a
gradient, while the decrement at least halves: L-BFGS whose initial inverse
Hessian is that curvature's (`_ctsem_lbfgs_hmul`), so the decrement measures
the curvature the steps have met. `how` counts them, 0 keeping `u0`. Failing
that, Newton steps on the exact curvature until its decrement is under
`tolerance` (`how = 7`), or `how = 8` with the best point where none reaches
it. Writes nothing to `laplace` beyond the slot's scratch.
"""
function _laplace_draw_refine(laplace::CTSEMLaplaceObjective, U::Integer,
    theta::Vector{Float64}, Lt::Vector{Matrix{Float64}},
    Lpinv::Vector{Matrix{Float64}}, u0::Vector{Float64},
    Mhat::Union{Nothing,CTSEMBlockMatrix{Float64}}, aws, tolerance::Float64)
    blocks = laplace.units.blocks[U]
    start = _laplace_unit_objective_gradient(laplace, U, theta, Lt, u0, aws)
    isfinite(start.value) || return (u=u0, how=8)
    u = u0
    value = start.value
    gradient = copy(start.gradient)
    Md = Mhat === nothing ? nothing : _laplace_draw_curvature(laplace, U, Mhat, Lt, Lpinv)
    fac = Md === nothing ? nothing : _laplace_factor_repaired!(Md, blocks)
    if fac !== nothing && fac.ok && !fac.repaired
        # The pairs are on the minimised objective, whose gradient is `-gradient`.
        factors = fac.factors
        coupling = fac.coupling
        initial = q -> _laplace_block_solve(factors, coupling, blocks, q)
        pairs = CTSEMLBFGSMemory(6)
        previous = Inf
        for k in 0:6
            direction = _ctsem_lbfgs_hmul(pairs, gradient, 1.0, Float64[], initial)
            decrement = dot(gradient, direction)
            decrement <= tolerance^2 && return (u=u, how=k)
            (k == 6 || !(decrement <= previous / 2)) && break
            previous = decrement
            utry = u .+ direction
            trial = _laplace_unit_objective_gradient(laplace, U, theta, Lt, utry, aws)
            (isfinite(trial.value) && trial.value >= value - 1e-12) || break
            _ctsem_lbfgs_push!(pairs, direction, gradient .- trial.gradient)
            u = utry
            value = trial.value
            gradient = copy(trial.gradient)
        end
    end
    # Newton on the exact curvature, which measures the decrement exactly.
    for _ in 1:20
        _CTSEM_OPCOUNT.inner_curvatures[] += 1
        M = _laplace_unit_curvature(laplace, U, theta, Lt, u)::CTSEMBlockMatrix{Float64}
        exact = _laplace_factor_repaired!(M, blocks)
        (exact.ok && !exact.repaired) || return (u=u, how=8)
        direction = _laplace_block_solve(exact.factors, exact.coupling, blocks, gradient)
        decrement = dot(gradient, direction)
        moved = false
        scale = 1.0
        for _ in 1:20
            utry = u .+ scale .* direction
            trial = _laplace_unit_objective_gradient(laplace, U, theta, Lt, utry, aws)
            if isfinite(trial.value) && trial.value >= value - 1e-12
                u = utry
                value = trial.value
                gradient = copy(trial.gradient)
                moved = true
                break
            end
            scale /= 2
        end
        decrement <= tolerance^2 && return (u=u, how=7)
        moved || return (u=u, how=8)
    end
    return (u=u, how=8)
end

"""
    _laplace_conditional_factors(laplace, theta, linear, nh)

Per unit, the lower Cholesky factor of its effects' conditional posterior
covariance at `theta` (`_laplace_effect_posterior`), in the coordinates of
`_laplace_mode_jacobian`'s modes -- effects, then each member's integrated
deviations -- or `nothing` for a unit with no coordinates, one whose inner
solve did not converge, or one whose curvature could not be factorized; the
last two are warned about once, by count.
"""
function _laplace_conditional_factors(laplace::CTSEMLaplaceObjective,
    theta::Vector{Float64}, linear, nh::Integer)
    units = laplace.units
    Ls = _laplace_popchols(theta, laplace.spec)
    out = Vector{Union{Nothing,Matrix{Float64}}}(nothing, length(units.members))
    failed = 0
    for U in eachindex(units.members)
        d = units.dims[U]
        D = d + nh * length(units.members[U])
        D == 0 && continue
        uhat = collect(Float64, view(linear.modes[U], 1:d))
        post = _laplace_effect_posterior(laplace, U, theta, Ls, uhat, nh)
        if !post.ok || !laplace.inner_converged[U]
            failed += 1
            continue
        end
        F = cholesky(Symmetric((post.cov .+ transpose(post.cov)) ./ 2); check=false)
        if !issuccess(F)
            failed += 1
            continue
        end
        out[U] = Matrix{Float64}(F.L)
    end
    failed > 0 && @warn string(failed, " unit(s) have no conditional draws: their ",
        "curvature could not be factorized or their mode was not found, so their ",
        "draws carry the population parameters' uncertainty only.")
    return out
end

"""
    ctsem_laplace_modes(laplace, values, level=1)

The per-subject random-effect modes at `values`, on both the standardized
`z` scale and the raw parameter scale, with their conditional standard errors.

The conditional covariance of `z_i` is the inverse of the inner precision at
the mode, which is the same matrix the log determinant is taken of, so this
costs nothing that the objective did not already compute. On the raw scale it
is `L * cov * L'`: the same change of variables the model itself applies.
"""
function ctsem_laplace_modes(laplace::CTSEMLaplaceObjective, values::AbstractVector,
    level::Integer=1)
    theta = _laplace_extend(laplace, collect(Float64, values))
    spec = laplace.spec
    lv = spec.levels[level]
    k = nrandomeffects(lv)
    # `z` lives in the block's own space and `raw` in the parameter space the
    # loading maps it to; for a reduced level those have different widths.
    r = nlatent(lv)
    Ls = _laplace_popchols(theta, spec)
    L = Ls[level]
    ngroups = lv.ngroups
    z = zeros(Float64, ngroups, r)
    raw = zeros(Float64, ngroups, k)
    zsd = zeros(Float64, ngroups, r)
    rawsd = zeros(Float64, ngroups, k)
    filled = falses(ngroups)
    # Deviations the subject filter integrates (`CTSEMHybrid`): reported as the
    # layer holding them as coordinates reports them, from the cross curvature
    # read with the unit's own (`_hybrid_add_mode_rows!`).
    hyb = laplace.objective.params.hybrid
    hybrid = level == 1 && _hybrid_on(hyb)
    aws = hybrid ? _laplace_workspace!(laplace, Float64, length(theta)) : nothing
    for U in eachindex(laplace.units.members)
        _laplace_solve_unit_mode!(laplace, U, theta, Ls)
        u = laplace.modes[U]
        blocks = laplace.units.blocks[U]
        cross = nothing
        fac = nothing
        if !isempty(u)
            hybrid && (cross = CTSEMHybridCross{Float64}(length(u),
                length(laplace.units.members[U])))
            M = _laplace_unit_curvature(laplace, U, theta, Ls, u; hook=cross)
            fac = _laplace_factor_repaired!(M, blocks)
        end
        # Assigned once: `conditional` captures both (a captured local assigned
        # more than once is a `Core.Box`).
        factors = fac === nothing ? nothing : fac.factors
        coupling = fac === nothing ? nothing : fac.coupling
        hmodes = hybrid ? _hybrid_member_modes(laplace, U, theta, Ls, u, aws) : nothing
        # Only the diagonal block of the inverse is wanted, so it is solved for
        # a column at a time rather than by inverting the whole curvature --
        # which for a large study would be the dense matrix this file exists to
        # avoid forming.
        conditional = function (slice)
            out = zeros(Float64, length(slice), length(slice))
            for (t, column) in enumerate(slice)
                e = zeros(Float64, length(u)); e[column] = 1.0
                out[:, t] = _laplace_block_solve(factors, coupling, blocks, e)[slice]
            end
            return out
        end
        for (m, i) in enumerate(laplace.units.members[U])
            g = lv.group[i]
            # Several subjects share a group at an outer level; its mode is one
            # vector, not one per subject, so it is written once.
            filled[g] && continue
            filled[g] = true
            # A level with no coordinate of its own still reports deviations
            # the filter integrates.
            (k == 0 || (r == 0 && !hybrid)) && continue
            base = laplace.units.offsets[U][m][level]
            slice = (base + 1):(base + r)
            zi = u[slice]
            z[g, :] = zi
            raw[g, :] = L * zi
            block = conditional(slice)
            zsd[g, :] = sqrt.(max.(diag(block), 0.0))
            rawcov = L * block * transpose(L)
            if hybrid
                _hybrid_add_mode_rows!(raw, rawcov, g, m, slice, laplace, hyb, lv,
                    theta, hmodes, cross, factors, coupling, blocks, length(u))
            end
            rawsd[g, :] = sqrt.(max.(diag(rawcov), 0.0))
        end
    end
    return (z=z, raw=raw, z_sd=zsd, raw_sd=rawsd, parameter=lv.re_index,
        group=lv.group, ngroups=ngroups,
        converged=copy(laplace.inner_converged),
        iterations=copy(laplace.inner_iterations))
end

"""Smallest eigenvalue of `M` below which a unit is reported near-singular."""
const _LAPLACE_NEAR_SINGULAR = 0.05

"""
    ctsem_laplace_conditioning(laplace)

How each unit's inner curvature `M = -d2 log L/du du + I` stands against the
prior's own, at the last evaluation's parameters and modes.

`M >= I` is the likelihood being concave in `u`, where the Laplace term is
well founded. An eigenvalue below one is a direction where it has gone convex:
mildly, which the Gaussian at that curvature still integrates well, or nearly
to zero, where the Gaussian extrapolates across a range the prior forbids and
the term is several nats too high. That second case is invisible otherwise --
the total prior floor does not engage while the other eigenvalues keep
`logdet M` positive, and an optimiser can park a unit exactly at `logdet = 0`
-- so it is counted here. See
`CT-SEM/review/LAPLACE-eigenwise-floor-2026-09-23.md`.

Report-time only, and it changes nothing: it rebuilds each unit's curvature
once, tests `M - (1 - 1e-4) I` with the block factorization (no fill-in), and
finds the smallest eigenvalue only of the units that fail that test, by
`_laplace_min_eigenvalue` -- densely up to `_LAPLACE_EIGEN_MAXDIM`, by
bisection on the inertia above it (`_laplace_report_min_eigenvalue`). Returns

  * `min_eigenvalue`, per unit: the smallest eigenvalue where the test
    failed, `Inf` where it passed (every eigenvalue above one to within
    1e-4, not computed),
    and `NaN` where the curvature is not finite;
  * `below_one`, units with an eigenvalue below one (non-finite ones
    included);
  * `near_singular`, units whose smallest eigenvalue is below 0.05.
"""
function ctsem_laplace_conditioning(laplace::CTSEMLaplaceObjective)
    nunits = length(laplace.units.members)
    mins = fill(Inf, nunits)
    theta = laplace.last_values
    if length(theta) != 0
        Ls = _laplace_popchols(theta, laplace.spec)
        # On the pool, as an evaluation takes the units: each writes its own
        # entry, from its slot's scratch. Every optimiser run ends with this
        # (`_ctsem_optimise_result_extra`), a verbose one twice, and one unit
        # after another it was two to eight minutes on one thread at the end
        # of each stage of the affect pilot's tied fit, sixteen threads idle
        # (2026-11-15, dev2).
        _laplace_parallel(laplace, 1:nunits) do U
            u = laplace.modes[U]
            isempty(u) && return true
            blocks = laplace.units.blocks[U]
            M = _laplace_unit_curvature(laplace, U, theta, Ls, u)
            mins[U] = all(d -> all(isfinite, d), M.diag) ?
                _laplace_report_min_eigenvalue(M, blocks, length(u)) : NaN
            return true
        end
    end
    return (min_eigenvalue=mins,
        below_one=count(x -> isnan(x) || x < 1, mins),
        near_singular=count(x -> x < _LAPLACE_NEAR_SINGULAR, mins))
end

export ctsem_laplace_conditioning

"""
    ctsem_laplace_diagnostics(laplace)

Inner-solve status from the last evaluation, per subject, with the curvature
conditioning `ctsem_laplace_conditioning` reports.
"""
function ctsem_laplace_diagnostics(laplace::CTSEMLaplaceObjective)
    conditioning = ctsem_laplace_conditioning(laplace)
    return (
        iterations=copy(laplace.inner_iterations),
        max_gradient=copy(laplace.inner_gradient),
        converged=copy(laplace.inner_converged),
        hessian_repaired=copy(laplace.hessian_repaired),
        mode_repaired=copy(laplace.mode_repaired),
        logdet_floored=copy(laplace.logdet_floored),
        min_eigenvalue=conditioning.min_eigenvalue,
        below_one=conditioning.below_one,
        near_singular=conditioning.near_singular,
        soft_directions=laplace.soft_directions,
        soft_quadrature_units=laplace.soft_quadrature_units,
    )
end

export ctsem_laplace_diagnostics

"""Per-run state: the fallback counter this route keeps for its own report."""
function _ctsem_optimise_setup!(o::CTSEMLaplaceObjective)
    _CTSEM_LAPLACE_FALLBACKS[] = 0
    # The modes are a warm start *within* one optimisation, where consecutive
    # parameter vectors are close and the Newton solve lands in one or two
    # steps. Between optimisations they are nothing of the kind: R caches this
    # object by a hash of the model spec, so without this the next `ctFit()` of
    # the same model begins at wherever the last one left its units -- and a
    # previous fit that failed leaves them somewhere its successor cannot
    # recover from. Measured on a 40-subject count model: from zeros in a clean
    # session, -1471.584 in 28 iterations; from the same start after a failed
    # laplace fit, -6.4e86 in 2.
    #
    # Zero is what the constructor uses, so this is the state a fit would have
    # had if it were the first one in the session -- which is the property
    # being restored.
    for mode in o.modes
        fill!(mode, 0.0)
    end
    # An interrupted run's anchors, which `_ctsem_anchor_finish!` would have
    # cleared, and the last fit's other maxima.
    o.anchors = Vector{Float64}[]
    o.alt_anchors = Vector{Vector{Float64}}[]
    o.block_anchors = Vector{CTSEMBlockMode}[]
    o.anchor_values = Vector{Float64}[]
    for U in eachindex(o.alt_modes)
        isempty(o.alt_modes[U]) || (o.alt_modes[U] = Vector{Float64}[])
        isempty(o.block_modes[U]) || (o.block_modes[U] = CTSEMBlockMode[])
    end
    # The diagnostics describe the run that is about to happen, and
    # `_ctsem_optimise_verbose_shape` reads `inner_converged` before the first
    # evaluation of it -- so leaving the previous fit's values here reports one
    # fit's inner solve as another's.
    fill!(o.inner_iterations, 0)
    fill!(o.inner_gradient, 0.0)
    fill!(o.inner_converged, false)
    fill!(o.hessian_repaired, false)
    fill!(o.mode_repaired, false)
    fill!(o.logdet_floored, false)
    return nothing
end

_ctsem_optimise_label(::CTSEMLaplaceObjective) = "Laplace"

"""
Why trial points were rejected, counted rather than guessed at.

A fit that stops short of a stationary point almost always did so because its
line search ran out of points it was allowed to accept, and these say which of
the three reasons was doing it.
"""
mutable struct CTSEMLaplaceCallLog
    rejected_nonfinite::Int
    rejected_inner::Int
    rejected_gradient::Int
    accepted::Int
    verbose::Bool
    reported_gradient::Bool
end

_ctsem_optimise_log(::CTSEMLaplaceObjective, verbose::Bool) =
    CTSEMLaplaceCallLog(0, 0, 0, 0, verbose, false)

# The inner mode count is worth tracing and reporting here and not on the
# marginal route: an iteration re-solving every unit's mode from scratch costs
# an order of magnitude more than one warm-starting, and the difference shows up
# as a stall the objective alone does not explain.
_ctsem_optimise_trace_keys(::CTSEMLaplaceObjective) =
    (:objective, :gradient_norm, :inner_converged)
_ctsem_optimise_trace_values(o::CTSEMLaplaceObjective) =
    (count(o.inner_converged),)
function _ctsem_optimise_refusal(o::CTSEMLaplaceObjective)
    failed = findall(!, o.inner_converged)
    isempty(failed) && return ""
    return string(": the inner mode did not converge for unit",
        length(failed) == 1 ? " " : "s ", join(failed, ", "), " of ",
        length(o.inner_converged))
end

_ctsem_optimise_progress_extra(o::CTSEMLaplaceObjective) =
    (@sprintf("inner %d/%d", count(o.inner_converged),
        length(o.inner_converged)),)

# A level of correlations can saturate together here, which the per-cell check
# cannot see. See `_laplace_saturated_parameters`.
_ctsem_saturated_for(o::CTSEMLaplaceObjective, minimizer) =
    _laplace_saturated_parameters(o, minimizer)

_ctsem_scores_supported(o::CTSEMLaplaceObjective) = _ctsem_scores_supported(o.objective)

# The Laplace route's scores come from the same evaluation as its gradient,
# and its units' terms with them.
function _ctsem_optimise_trial_scores(o::CTSEMLaplaceObjective, x, gradient_method,
        limit::Real, log, store::CTSEMScoreStore)
    store.valid = false
    fill!(store.S, 0.0)
    trial = _ctsem_optimise_trial(o, x, true, gradient_method, limit, log;
        scores=store.S)
    if trial.valid && all(isfinite, store.S)
        copyto!(store.x, x); copyto!(store.u, trial.evaluated.unit_loglik)
        store.valid = true
    end
    return trial
end

"""
A trial point on the laplace route, where finite is not the same as usable.

`converged` is the inner solve's verdict, and a point it failed at is invalid
however finite its value: the Laplace term is defined at the mode, so away from
one the number is not the objective. `ctsem_laplace_evaluate` is called rather
than the generic `ctsem_evaluate`, which deliberately drops that flag.

`gradient_method === :nested` is how `nested_gradient` reaches here through the
shared driver's one gradient-method argument. `coreset`, a `CTSEMCoreset`, is a
coreset stage's trial (`CTSEMCoresetTarget`): its units alone, weighted.
"""
function _ctsem_optimise_trial(o::CTSEMLaplaceObjective, x, want_gradient::Bool,
        gradient_method, limit::Real, log; scores=nothing, coreset=nothing)
    evaluated = _ctsem_try_evaluate(() -> ctsem_laplace_evaluate(o, x;
        gradient=want_gradient, nested_gradient=(Symbol(gradient_method) === :nested),
        scores=scores, coreset=coreset))
    value = evaluated === nothing ? NaN : evaluated.value
    finite_value = evaluated !== nothing && isfinite(value)
    inner_ok = evaluated !== nothing && evaluated.converged
    valid = finite_value && inner_ok
    if valid && want_gradient
        valid = _ctsem_gradient_usable(evaluated.gradient, limit)
        if !valid
            log.rejected_gradient += 1
            # Once, and only if asked: the probe prints the whole raw vector
            # and the whole gradient, which is what makes it worth having and
            # what makes it unwelcome on a quiet fit.
            if log.verbose && !log.reported_gradient
                log.reported_gradient = true
                finite_part = filter(isfinite, evaluated.gradient)
                println(_console(), "Laplace probe: first gradient rejection, objective ",
                    value, ", ", count(!isfinite, evaluated.gradient), " of ",
                    length(evaluated.gradient), " entries non-finite, largest finite ",
                    isempty(finite_part) ? 0.0 : maximum(abs, finite_part))
                println(_console(), "Laplace probe: at x = ", collect(x))
                println(_console(), "Laplace probe: gradient = ",
                    collect(evaluated.gradient))
            end
        end
    end
    finite_value || (log.rejected_nonfinite += 1)
    (finite_value && !inner_ok) && (log.rejected_inner += 1)
    valid && (log.accepted += 1)
    return (evaluated=evaluated, valid=valid)
end

"""
A probe point on the laplace route, where finite is not the same as usable.

The same predicate `_ctsem_optimise_trial` applies to a trial point, for the
same reason: the Laplace term is defined at the mode, so a value computed where
a unit's inner Newton did not reach one is not the objective. `_ctsem_overshot`
compares probe values against the estimate's and reports an improvement as
proof that the estimate is not a maximum -- so a number from a failed inner
solve there does not merely add noise, it manufactures that proof.

It is not hypothetical on this route: the probe deliberately evaluates far from
the estimate, pulling coordinates to zero, which is exactly where a warm inner
solve used to fail.
"""
function _ctsem_probe_value(o::CTSEMLaplaceObjective, x)
    evaluated = _ctsem_try_evaluate(() -> ctsem_laplace_evaluate(o, x; gradient=false))
    evaluated === nothing && return -Inf
    (evaluated.converged && isfinite(evaluated.value)) ? evaluated.value : -Inf
end

"""
The gradient counterpart of the laplace `_ctsem_probe_value`, refusing a point
whose inner solve did not converge for the same reason.
"""
function _ctsem_probe_value_gradient(o::CTSEMLaplaceObjective, x)
    evaluated = _ctsem_try_evaluate(() -> ctsem_laplace_evaluate(o, x; gradient=true))
    evaluated === nothing && return (value=-Inf, gradient=nothing)
    ok = evaluated.converged && isfinite(evaluated.value) &&
        all(isfinite, evaluated.gradient)
    return ok ? (value=Float64(evaluated.value), gradient=evaluated.gradient) :
        (value=-Inf, gradient=nothing)
end

"""The laplace route's own result fields, and no `row_loglik`.

The integral is over a whole subject's trajectory, so a single row has no
marginal contribution to report: returning the subject terms and omitting the
row ones is more honest than inventing a decomposition the approximation does
not have.
"""
_ctsem_optimise_result_extra(o::CTSEMLaplaceObjective, final, log) = (
    inner_converged=all(o.inner_converged),
    inner_failures=count(!, o.inner_converged),
    rejected_nonfinite=log.rejected_nonfinite,
    rejected_inner=log.rejected_inner,
    rejected_gradient=log.rejected_gradient,
    accepted_calls=log.accepted,
    inner_worst_gradient=isempty(o.inner_gradient) ? 0.0 :
        maximum(o.inner_gradient),
    inner_iterations=copy(o.inner_iterations),
    hessian_repaired=copy(o.hessian_repaired),
    mode_repaired=copy(o.mode_repaired),
    # At the final evaluation, which is the one just made at the minimizer;
    # flat rather than nested so it crosses the bridge as plain fields.
    unit_min_eigenvalue=ctsem_laplace_conditioning(o).min_eigenvalue,
    soft_directions=String(o.soft_directions),
    soft_quadrature_units=o.soft_quadrature_units,
    # How many units' gradients the seeded route failed on, which the
    # fallback then took (`_laplace_unit_gradient_fallback!`): correct and
    # slower, and invisible, because the answer is right either way. A
    # reduced-rank level once failed on *every* gradient for a structural
    # reason and the only symptom was a fit that crawled. Counted already for
    # the verbose report; carried out here so a caller can see it without
    # asking for one.
    gradient_fallbacks=_CTSEM_LAPLACE_FALLBACKS[])

"""
What is about to be fitted: the sizes that decide what the fit will cost.

The unit and level counts are what a misdeclared grouping shows up as -- one
unit per subject when a study level was meant -- and the chunk and thread counts
are the difference between a run that uses the machine and one that does not.
"""
function _ctsem_optimise_verbose_shape(o::CTSEMLaplaceObjective)
    chunks = ctsem_max_chunks()
    println(_console(), "Laplace: ", length(o.objective.subject_objectives),
        " subjects in ", length(o.units.members), " unit(s), ",
        nlevels(o.spec), " level(s), ", nrandomeffects(o.spec),
        " random effects, ", min(max(chunks.max_chunks == 0 ? chunks.nthreads :
            chunks.max_chunks, 1), length(o.units.members)),
        " chunk(s) over ", chunks.nthreads, " thread(s)")
    return nothing
end

"""
What the run did, for a user who asked.

Two things that are otherwise invisible and both of which explain a fit that
stopped short. The first is why trial points were refused, which is the
difference between a line search that ran out of room and one that was never
offered a usable point. The second is the inner solve: the Laplace term is
defined at each unit's mode, so a run where modes went unconverged or needed
their curvature repaired is one whose objective was approximate in a way the
final numbers do not show.

Asserted in `test-julia-laplace.R`, and that is deliberate -- the engine suite
proves the inner solve works, and this is the only check anywhere that its
status reaches the user who asked for it.
"""
function _ctsem_optimise_verbose_report(o::CTSEMLaplaceObjective,
        log::CTSEMLaplaceCallLog)
    println(_console(), "Laplace: ", log.accepted, " objective evaluations accepted, ",
        log.rejected_nonfinite, " rejected as non-finite, ", log.rejected_inner,
        " for an inner mode solve that did not converge, ",
        log.rejected_gradient, " for the gradient; ",
        _CTSEM_LAPLACE_FALLBACKS[],
        " unit gradient(s) taken by the fallback route")
    nfloored = count(o.logdet_floored)
    nfloored > 0 && println(_console(), "Laplace: the prior floor bound for ",
        nfloored, "/", length(o.logdet_floored), " unit(s) at the last ",
        "evaluation -- their posterior is wider than the prior in some ",
        "direction, so the term reported for them is a bound rather than the ",
        "Laplace value.")
    println(_console(), "Laplace: inner modes ",
        count(o.inner_converged), "/", length(o.inner_converged),
        " converged, max |dg/dz| ",
        isempty(o.inner_gradient) ? 0.0 : maximum(o.inner_gradient),
        ", curvature repaired at the mode for ", count(o.mode_repaired),
        " unit(s) (", count(o.hessian_repaired), " somewhere on the way)")
    conditioning = ctsem_laplace_conditioning(o)
    if conditioning.below_one > 0
        finite = filter(isfinite, conditioning.min_eigenvalue)
        println(_console(), "Laplace: ", conditioning.below_one, "/",
            length(conditioning.min_eigenvalue),
            " unit(s) with curvature below the prior's, ",
            conditioning.near_singular, " near-singular",
            isempty(finite) ? "" : string(" (smallest eigenvalue ",
                round(minimum(finite); sigdigits=3), ")"))
    end
    o.soft_directions === :quadrature && println(_console(),
        "Laplace: soft-direction quadrature, ", o.soft_quadrature_units,
        " unit(s) scored by it at the last evaluation")
    return nothing
end

"""
    ctsem_laplace_optimize(laplace, start; ...)

Maximize a Laplace-approximated multilevel likelihood with L-BFGS.

The Laplace value and the Laplace gradient are a consistent pair, so the line
search behaves and convergence means something.

There used to be a second mode here that maximized the value without its
log-determinant, using the cheaper envelope gradient. It is gone. Dropping the
log-determinant leaves the PQL-shaped objective, which is degenerate in the
variance components -- nothing in it penalises the population scales growing,
so they run away. A nine-replication recovery study put its population sd at
19.6 against a truth of 1.0, and one replication failed outright. It was not a
cheaper route to the same answer, so there is no version of it worth keeping.

The driver is `ctsem_optimize`, which this route used to carry a copy of. The
copy cost three bugs -- the convergence verdict was fixed on one route and left
on the other, the saturation guard had to be copied across afterwards, and
`gap_tol` went into one and killed every fit here with a MethodError -- and what
it differed by is the eleven methods above.

`nested_gradient` travels as `gradient_method`, which is the shared driver's one
name for the same choice.
"""
function ctsem_laplace_optimize(laplace::CTSEMLaplaceObjective,
        start::AbstractVector; nested_gradient::Bool=false, kwargs...)
    ctsem_optimize(laplace, start;
        gradient_method=(nested_gradient ? :nested : :adjoint), kwargs...)
end

"""
    ctsem_laplace_hessian(laplace, values; step)

The outer Hessian of the approximated log marginal likelihood, for population
parameter standard errors.

A central difference of the *exact* outer gradient, not of the value: the
gradient is already third-order accurate, so differencing it once costs `2n`
gradient evaluations and inherits their accuracy, where differencing the value
twice would cost `O(n^2)` and lose half the digits. Nesting `ForwardDiff` once
more would be a fourth derivative of the process model; that is left until
there is evidence the difference matters, and this route is the one whose
error is at least bounded and reportable.

A unit that did not solve at a column's point -- short of its mode, for the
reason `ctsem_laplace_optimize`'s `fg!` gives for rejecting such a point (its
iteration stopped somewhere that is not the objective), or with a term or
score that is not finite -- gives no difference there. A column is a sum of
the units' score differences, so the units that solved keep theirs and those
that failed are taken one-sided against the centre or at an eighth of the
step (`_laplace_column_rescue`), at the cost of those units alone. A column
some unit cannot be taken for at all, because it failed at the centre too, is
`NaN`, and the square matrix takes its entries from the other columns by
symmetry (`_laplace_hessian_symmetric_fill!`), leaving `NaN` only among such
columns. What was done, and why, is said once (`_laplace_hessian_report`).
Until 2026-11-25 one failed point made the whole column `NaN` and blamed the
inner solve, and R then differenced every parameter: four more hours, about
1,200 gradients, after a four-hour Hessian on a 600-parameter fit of 23,000
people, for one column.

Before writing that `NaN`, the inner budget is raised and the point evaluated
again -- see `_laplace_hessian_point`. A whole Hessian of `NaN` columns is not
a usable fallback for anything, and the differencing points are `1e-4` from one
where the modes were found, so a unit that merely ran out of iterations there
will reach its mode given more. `retries` caps that at `4^retries` times the
objective's own budget.

`warm` (the default) starts every differencing point's inner modes from the
modes at `values`, solved there from the origin first, rather than from the
origin. It is the one place a warm start is sound: every point is `1e-4` from
the same base, so the start is fixed and the objective does not depend on the
order points are visited in -- which is what `_laplace_solve_unit_mode!`
refuses a warm start for elsewhere. Measured on dev1: warm and cold Hessians
agree to 1e-8 relative or better, standard errors to 2e-8, including on the
nonlinear fixture whose inner problem is multimodal away from the mode; inner
iterations fall from 3.0-3.7 to 2.0 per unit, the Hessian 1.3-1.6x faster on
ordinal and nonlinear models and unchanged on a linear-Gaussian one, which
already needed two. `warm = false` is the behaviour before, which the
inner-budget escalation test needs.

`localised` (the default) differences each column over the units whose terms
read its parameter, and over no others. A unit that does not read a parameter
runs the same computation at both differencing points, so its share of that
column is exactly zero and evaluating it is waste. Which units read which
parameter comes from their scores (`_laplace_hessian_readers`): a unit's score
in a parameter it never reads is exactly zero -- an item it never answered, a
predictor that is zero for it, a level it is not in. On a 697-parameter model
of 4031 units (affint's joint fit) the columns then need 12 to 20 per cent of
the unit passes. Parameters whose readers do not overlap are moved together,
one pair of points for each such colour (`_ctsem_local_colours`), and each
column is its own readers' score differences: the same unit passes in fewer,
wider evaluations, where a column's few dozen units alone leave most threads
idle behind the slowest. The result differs from `localised = false` only in
rounding.

`localised` also takes a TI-predictor coefficient's column from its target's
(`_laplace_ti_derivable`): where every unit is one subject, a coefficient
`c` on predictor `k` moves a unit only through its target parameter `j`, by
the unit's `x_k`, so `d s_U / d c = x_k d s_U / d theta_j` for every unit's
score `s_U`, and the column is the units' score differences along `j`
weighted by their `x_k`, plus the prior's curvature at `c`. A smooth's
columns then cost nothing past their target's: on a model where a covariate's
spline reaches every varying parameter, most of the columns. The result
differs from differencing along `c` by the difference rule's truncation.

`progress`, when given, is called `(done, total)` after every column with the
gradient evaluations completed so far out of `2n` -- this loop is the one
place a finish or a certification can go quiet for minutes on a wide Laplace
model, so the caller reports through it rather than this function printing
anything itself; see `_progress_fraction` in progress.jl. Where no unit holds
a coordinate the Hessian is the marginal route's (`_laplace_filter_hessian`),
and `progress` is called as `ctsem_hessian` calls it.
"""
function ctsem_laplace_hessian(laplace::CTSEMLaplaceObjective, values::AbstractVector;
    step::Real=1e-4, retries::Integer=2, warm::Bool=true, progress=nothing,
    localised::Bool=true)
    H = _laplace_hessian_columns(laplace, values, 1:length(values); step=step,
        retries=retries, warm=warm, progress=progress, localised=localised)
    _laplace_hessian_symmetric_fill!(H)
    return (H .+ transpose(H)) ./ 2
end

"""
    _laplace_hessian_symmetric_fill!(H)

A square Hessian whose failed columns (`NaN`, `_laplace_hessian_columns`) are
filled where symmetry allows: column `j`'s entry in row `i` is column `i`'s in
row `j`, wherever column `i` was differenced. What stays `NaN` is the failed
columns' entries among themselves, the diagonal included, so a single failed
column leaves its diagonal alone unknown, and the caller still sees that the
matrix is not finite.
"""
function _laplace_hessian_symmetric_fill!(H::AbstractMatrix)
    n = size(H, 1)
    n == size(H, 2) || return H
    good = [all(isfinite, view(H, :, j)) for j in 1:n]
    all(good) && return H
    for j in 1:n
        good[j] && continue
        for i in 1:n
            good[i] && (H[i, j] = H[j, i])
        end
    end
    return H
end

"""
    _laplace_hessian_columns(laplace, values, columns; step, retries, warm,
        progress, localised)

`ctsem_laplace_hessian`'s columns `columns` alone, unsymmetrised, as an `n` by
`length(columns)` matrix: each differenced from the gradient at two points as
there, with the same inner-budget escalation and the units that did not solve
at a point taken another way (`_laplace_column_rescue`), `NaN` for a column
some unit cannot be taken for. With `localised`, a column whose
parameter some units do not read is differenced over the units that do
(`_laplace_hessian_readers`), as a coreset of the objective (`CTSEMCoreset`),
its modes started where the full objective's were. Parameters whose readers do
not overlap share their points (`_ctsem_local_colours`): each is moved by its
own step, the colour's units evaluated with their scores kept, and a column is
its readers' score differences plus the prior's column, differenced alone
(`_laplace_prior_column`), since no unit of one parameter reads another of its
colour. A colour whose points do not both solve is differenced again one
column at a time, so a unit that fails costs only its own parameters' columns.

A unit whose term bends within a column's step has its share of the column
differenced again at smaller steps (`_laplace_bent_redone`), where the
centre's scores are kept (`localised`).
"""
function _laplace_hessian_columns(laplace::CTSEMLaplaceObjective,
    values::AbstractVector, columns; step::Real=1e-4, retries::Integer=2,
    warm::Bool=true, progress=nothing, localised::Bool=true)
    _laplace_filter_only(laplace) &&
        return _laplace_filter_hessian(laplace, values, columns; progress=progress)
    # Over the extended vector (`_laplace_extend`), and returned with the
    # caller's rows.
    nin = length(values)
    x = _laplace_extend(laplace, collect(Float64, values))
    n = length(x)
    cols = collect(Int, columns)
    k = length(cols)
    H = zeros(Float64, n, k)
    k == 0 && return H[1:nin, :]
    budget = laplace.inner_maxiter
    NU = length(laplace.units.members)
    # The modes at `x`, from the origin, which every differencing point then
    # starts from; and, for `localised`, each unit's score there, which says
    # which parameters it reads. Its gradient, and what failed there, are what
    # a column whose one point failed is differenced against instead
    # (`_laplace_column_rescue`).
    scores = localised ? zeros(Float64, NU, n) : nothing
    centre = nothing
    if warm || localised
        previous = ctsem_set_warm_start!(false)
        try
            # Escalated as the points are (`_laplace_hessian_point`): the
            # points start from these modes, and modes a short budget stopped
            # short of sent them along other paths than the full budget's, to
            # other ends within the inner tolerance -- columns 3e-8 apart
            # relative where the escalation should have changed nothing.
            out = ctsem_laplace_evaluate(laplace, x; gradient=true, scores=scores)
            tries = 0
            while !out.converged && tries < retries &&
                    any(>=(laplace.inner_maxiter), laplace.inner_iterations)
                tries += 1
                laplace.inner_maxiter = budget * 4^tries
                out = ctsem_laplace_evaluate(laplace, x; gradient=true, scores=scores)
            end
            centre = (out=out, fail=_laplace_point_failure(laplace, out, 1:NU, scores),
                scores=scores)
        finally
            laplace.inner_maxiter = budget
            ctsem_set_warm_start!(previous)
        end
    end
    base = warm ? _laplace_mode_snapshot(laplace) : nothing
    # Coefficient columns taken from their targets' score differences
    # (`_laplace_ti_derivable`): `derived[c]` is the TI effect entry of
    # column `c`, and the targets are differenced with their units' scores
    # kept, whether or not their own columns were asked for.
    derived = localised ? _laplace_ti_derivable(laplace, cols) : Dict{Int,Int}()
    sp = laplace.objective.params
    targets = sort!(unique([sp.ti_parameter_indices[e] for e in Base.values(derived)]))
    extra = setdiff(targets, cols)
    if length(cols) - length(derived) + length(extra) >= length(cols)
        empty!(derived)
        targets = Int[]
        extra = Int[]
    end
    work = vcat(cols, extra)
    differenced = [c for c in eachindex(work) if !(c <= k && haskey(derived, c))]
    targetscores = Dict{Int,Matrix{Float64}}()
    previous = ctsem_set_warm_start!(warm)
    # Each unit's curvature at the centre's modes, which the points' solves
    # step on first (`_laplace_mode_curvatures`); the objective's own are put
    # back at the end.
    own_curvatures = laplace.curvatures
    warm && (laplace.curvatures = _laplace_mode_curvatures(laplace))
    escalated = Int[]
    # What happened to each column that the central difference did not give:
    # parameter => (how, ...) from `_laplace_column_rescue`.
    rescued = Dict{Int,Any}()
    # The columns in which a unit's share was differenced again at a smaller
    # step, parameter => (units, still) from `_laplace_bent_redone`, and the
    # units a column has shown to have a jump of their term's second
    # derivative within its step, which every later column looks at again.
    redone = Dict{Int,Any}()
    bent = fill(false, NU)
    bentseconds = 0.0
    # Progress, in gradients' worth of unit evaluations: two a column
    # differenced over every unit, and two a colour over its units' share of
    # them. Counted as two a column whatever it was differenced over, the
    # affect pilot's tied fit reported 1256 gradients for a Hessian that took
    # the time of about 420, its first 22 columns an hour and the rest seven.
    done = 0.0
    total = 2.0 * length(differenced)
    try
        # The units each column is differenced over. All units, or none (only
        # the prior reads the parameter), or no reader map, mean the full
        # objective, a column at a time; the rest are coloured.
        readers = scores === nothing ? nothing :
            _laplace_hessian_readers(laplace, x, scores, view(work, differenced),
                budget, retries, base, step)
        full = Int[]
        partial = Int[]
        reads = Vector{Int}[]
        for c in differenced
            r = readers === nothing ? Int[] : findall(view(readers, :, work[c]))
            if isempty(r) || length(r) == NU
                push!(full, c)
            else
                push!(partial, c)
                push!(reads, r)
            end
        end
        # Each colour, as positions in `partial`; one that fails is pushed
        # back as its columns alone.
        pending = reverse(_ctsem_local_colours(reads, NU))
        total = 2.0 * length(full)
        for group in pending
            total += 2.0 * sum(length, view(reads, group); init=0) / NU
        end
        # The units' scores at a colour's two points, rewritten at each: kept
        # for every column, so a unit whose score is not finite there is named
        # (`_laplace_point_failure`).
        splus = zeros(Float64, NU, n)
        sminus = zeros(Float64, NU, n)
        for c in full
            j = work[c]
            h = step * max(1.0, abs(x[j]))
            p = _laplace_column_points(laplace, x, [j], [h], budget, retries, base,
                nothing, splus, sminus)
            (p.plus.tries + p.minus.tries) > 0 && push!(escalated, j)
            # Two gradients just finished, converged or not: a column this
            # function gives up on (NaN, below) still cost the same two inner
            # solves, so it counts here too or the reported total falls
            # behind the real one.
            done += 2.0
            progress !== nothing &&
                progress(round(Int, done), max(1, round(Int, total)))
            if p.solved
                j in targets && (targetscores[j] = (splus .- sminus) ./ (2h))
                c <= k && (H[:, c] = (p.plus.out.gradient .- p.minus.out.gradient) ./ (2h))
                fix = _laplace_bent_redone(laplace, x, [j], [h], [1:NU], budget,
                    retries, base, splus, sminus, centre, bent)
                fix === nothing && continue
                done += fix.cost / NU
                total += fix.cost / NU
                bentseconds += fix.seconds
                (isempty(fix.units[1]) && isempty(fix.still[1])) ||
                    (redone[j] = (units=fix.units[1], still=fix.still[1]))
                for U in fix.units[1]
                    d = fix.change[U]
                    c <= k && (view(H, :, c) .+= d)
                    j in targets && (view(targetscores[j], U, :) .+= d)
                end
                continue
            end
            # The same predicate `fg!` applies to a trial point, applied to the
            # two points this column is differenced from. A gradient at a
            # not-quite-mode is a gradient of a different function, and one
            # that converged to 1e-9 instead of 1e-10 is finite, so nothing
            # downstream would notice. So the units that failed are taken
            # another way, and where none is left the column is NaN, visible to
            # the non-finite fallback callers already have.
            r = _laplace_column_rescue(laplace, x, p, j, h, budget, retries, base,
                nothing, splus, sminus, centre; scores=j in targets)
            rescued[j] = r
            if r.how === :failed
                c <= k && (H[:, c] .= NaN)
                continue
            end
            j in targets && (targetscores[j] = r.scores)
            c <= k && (H[:, c] = r.column)
        end
        while !isempty(pending)
            group = pop!(pending)
            cs = partial[group]
            js = work[cs]
            hs = [step * max(1.0, abs(x[j])) for j in js]
            members = sort!(reduce(vcat, reads[group]; init=Int[]))
            core = _laplace_coreset(laplace, members,
                [_laplace_unit_weight(laplace, U) for U in members])
            p = _laplace_column_points(laplace, x, js, hs, budget, retries, base,
                core, splus, sminus)
            (p.plus.tries + p.minus.tries) > 0 && append!(escalated, js)
            spent = 2.0 * length(members) / NU
            if !p.solved && length(group) > 1
                # Its two points are spent, and its columns cost them again.
                done += spent
                total += spent
                append!(pending, [[g] for g in group])
                continue
            end
            done += spent
            progress !== nothing &&
                progress(round(Int, done), max(1, round(Int, total)))
            if !p.solved
                # A colour of one: its units that failed taken another way.
                r = _laplace_column_rescue(laplace, x, p, js[1], hs[1], budget,
                    retries, base, core, splus, sminus, centre;
                    scores=js[1] in targets)
                rescued[js[1]] = r
                if r.how === :failed
                    cs[1] <= k && (H[:, cs[1]] .= NaN)
                    continue
                end
                js[1] in targets && (targetscores[js[1]] = r.scores)
                cs[1] <= k && (H[:, cs[1]] .= r.column)
                continue
            end
            for (i, g) in enumerate(group)
                c, j, h = cs[i], js[i], hs[i]
                if j in targets
                    D = zeros(Float64, NU, n)
                    for U in reads[g]
                        @inbounds for m in 1:n
                            D[U, m] = (splus[U, m] - sminus[U, m]) / (2h)
                        end
                    end
                    targetscores[j] = D
                end
                c <= k || continue
                column = _laplace_prior_column(laplace.objective, x, j, h)
                for U in reads[g]
                    @inbounds for m in 1:n
                        column[m] += (splus[U, m] - sminus[U, m]) / (2h)
                    end
                end
                H[:, c] .= column
            end
            fix = _laplace_bent_redone(laplace, x, js, hs, view(reads, group), budget,
                retries, base, splus, sminus, centre, bent)
            fix === nothing && continue
            done += fix.cost / NU
            total += fix.cost / NU
            bentseconds += fix.seconds
            for i in eachindex(group)
                c, j = cs[i], js[i]
                (isempty(fix.units[i]) && isempty(fix.still[i])) ||
                    (redone[j] = (units=fix.units[i], still=fix.still[i]))
                for U in fix.units[i]
                    d = fix.change[U]
                    c <= k && (view(H, :, c) .+= d)
                    j in targets && (view(targetscores[j], U, :) .+= d)
                end
            end
        end
        isempty(derived) || _laplace_ti_derived_columns!(H, laplace, x, cols,
            derived, targetscores)
    finally
        # The budget is a field of a mutable objective the caller keeps, so an
        # escalation that threw would otherwise be inherited by every later
        # evaluation of it; the warm-start switch is global, and the same.
        laplace.inner_maxiter = budget
        ctsem_set_warm_start!(previous)
        laplace.curvatures = own_curvatures
        # Where the caller's objective's modes were left: at `x`, as the full
        # objective's last column would have left them near it.
        _laplace_restore_modes!(laplace, base)
    end
    # A count, not a list of indices: on a model with a thousand parameters the
    # list is the whole message and says no more than the count does.
    unique!(escalated)
    isempty(escalated) || @info string("Laplace inner budget raised above ",
        budget, " for ", length(escalated), " of ", k, " Hessian columns.")
    _laplace_hessian_report(laplace, rescued, centre, budget * 4^retries, base)
    _laplace_bent_report(redone, bent, bentseconds)
    return n == nin ? H : H[1:nin, :]
end

"""
    _laplace_hessian_readers(laplace, x, scores, columns, budget, retries,
        base, step)

Which units read each parameter, units by parameters, for the localised
Hessian columns (`_laplace_hessian_columns`): those whose score in it is
nonzero at `x` (`scores`), or at a point beside `x` moved in every coordinate.
A unit can read a parameter and still have an exactly zero score in it at `x`
-- at a point of symmetry, as where every observation of an item equals the
mean it predicts, whose curvature is not zero there -- but not, short of an
accident, at a point moved in every direction. Left out, such a unit's share
of the column is missing, and once colours share their points, another
column's share is added to its colour-mate's. Each coordinate moves by one to
two difference steps, signs alternating, so every unit stays near its basin.

`nothing` where `scores` are not finite: every column is then differenced
over every unit. The moved point is evaluated, one gradient, only where some
of `columns` is read by some units and not others at `x`; where it does not
solve, the pattern at `x` stands alone, as before this check.
"""
function _laplace_hessian_readers(laplace::CTSEMLaplaceObjective, x::Vector{Float64},
    scores::Matrix{Float64}, columns::AbstractVector{Int}, budget::Integer,
    retries::Integer, base, step::Real)
    all(isfinite, scores) || return nothing
    readers = scores .!= 0
    NU = size(scores, 1)
    any(j -> 0 < count(view(readers, :, j)) < NU, columns) || return readers
    y = _laplace_reader_point(x, step)
    moved = zeros(Float64, size(scores))
    p = _laplace_hessian_point(laplace, y, budget, retries; from=base, scores=moved)
    (p.out.converged && all(isfinite, moved)) && (readers .|= moved .!= 0)
    return readers
end

"""
    _laplace_reader_point(x, step)

`x` moved in every coordinate by one to two steps of `step * max(1, |x_j|)`,
signs alternating and no two coordinates by the same step: a point beside `x`
at which a unit that reads a parameter has, short of an accident, a nonzero
score in it (`_laplace_hessian_readers`, `CTSEMProbeScreen`).
"""
function _laplace_reader_point(x::AbstractVector{Float64}, step::Real)
    y = collect(Float64, x)
    for j in eachindex(y)
        # The golden ratio's multiples mod 1: steps no two coordinates share.
        move = step * max(1.0, abs(x[j])) * (1 + mod(j * 0.6180339887498949, 1.0))
        y[j] += isodd(j) ? move : -move
    end
    return y
end

"""
    _laplace_column_points(laplace, x, js, hs, budget, retries, base, coreset,
        splus, sminus)

The two points a colour of Hessian columns is differenced from: `x` with each
parameter `js[i]` moved by `hs[i]`, and by `-hs[i]` (`_laplace_hessian_point`),
over `coreset`'s units (`nothing`: every unit). Where `splus` and `sminus` are
matrices, units by parameters, the evaluated units' scores at the two points
are written to their rows. `solved` where both points solved (`fail.ok`,
`_laplace_point_failure`): every evaluated unit at its mode, and the value, the
gradient and those units' terms and scores finite.

With `atonce`, for a coreset of a few units, the two points are evaluated at
once (`_laplace_column_points_atonce`).
"""
function _laplace_column_points(laplace::CTSEMLaplaceObjective, x::Vector{Float64},
    js::AbstractVector{Int}, hs::AbstractVector{Float64}, budget::Integer,
    retries::Integer, base, coreset::Union{Nothing,CTSEMCoreset},
    splus::Union{Nothing,Matrix{Float64}}, sminus::Union{Nothing,Matrix{Float64}};
    atonce::Bool=false)
    plus = copy(x)
    minus = copy(x)
    for i in eachindex(js)
        plus[js[i]] += hs[i]
        minus[js[i]] -= hs[i]
    end
    splus === nothing || fill!(splus, 0.0)
    sminus === nothing || fill!(sminus, 0.0)
    mode = (atonce && coreset !== nothing) ? _ctsem_batch_mode(laplace, 2) : :serial
    mode === :serial || return _laplace_column_points_atonce(laplace, plus, minus, budget,
        retries, base, coreset, splus, sminus, mode)
    pp = _laplace_hessian_point(laplace, plus, budget, retries; from=base,
        scores=splus, coreset=coreset)
    pm = _laplace_hessian_point(laplace, minus, budget, retries; from=base,
        scores=sminus, coreset=coreset)
    return (plus=pp, minus=pm, solved=pp.fail.ok && pm.fail.ok)
end

"""
    _laplace_column_points_atonce(laplace, plus, minus, budget, retries, base,
        coreset, splus, sminus, mode)

`_laplace_column_points`' two points evaluated at once over `coreset`'s units,
each on a worker's copy of those units' state (`_each_point!`,
`_laplace_draw_copy`), as a coreset batch's draws are. A copy starts from
`base` as the objective does (`_laplace_hessian_point`) and holds the
curvatures the objective holds while a Hessian's points run
(`_laplace_mode_curvatures`, kept as an anchor's are, which a copy shares), so
each point is the evaluation it is one after the other. The objective's own
modes and flags are left as they were.

Why. The units a smaller step takes again (`_laplace_bent_redone`) are a few,
and the slow ones among them: on the affect pilot (1,321 persons of 46
effects, dev1, 10 threads) one point over one such person took 1 to 7 s on one
thread while nine waited, and the next point began when it ended.
"""
function _laplace_column_points_atonce(laplace::CTSEMLaplaceObjective,
    plus::Vector{Float64}, minus::Vector{Float64}, budget::Integer, retries::Integer,
    base, coreset::CTSEMCoreset, splus::Union{Nothing,Matrix{Float64}},
    sminus::Union{Nothing,Matrix{Float64}}, mode::Symbol)
    points = Vector{Any}(nothing, 2)
    _each_point!(laplace, 2, mode; coreset=coreset) do i, L, _
        points[i] = _laplace_hessian_point(L, i == 1 ? plus : minus, budget, retries;
            from=base, scores=(i == 1 ? splus : sminus), coreset=coreset)
    end
    pp = points[1]
    pm = points[2]
    return (plus=pp, minus=pm, solved=pp.fail.ok && pm.fail.ok)
end

"""
    _laplace_point_failure(laplace, out, rows, scores)

What failed at one evaluation a Hessian column is differenced from, over the
units `rows` it evaluated: `short`, the units whose inner solve did not reach
its mode, and `bad`, the units whose term or score came back non-finite
(`out.unit_loglik`, the rows of `scores`), which can happen at a mode reached:
a unit's gradient route failing, its fallback too
(`_laplace_unit_gradient_route!`). `ok` where neither has a unit and the value
and gradient are finite; `worst` is the largest inner gradient over `rows`.
`notes` says of each `bad` unit what failed and on which route
(`_laplace_unit_route_words`), which is what tells a defect in one route from
a model the unit cannot be evaluated in there.
"""
function _laplace_point_failure(laplace::CTSEMLaplaceObjective, out, rows,
    scores::Union{Nothing,Matrix{Float64}})
    short = Int[]
    bad = Int[]
    notes = Dict{Int,String}()
    worst = 0.0
    for U in rows
        laplace.inner_converged[U] || push!(short, U)
        worst = max(worst, laplace.inner_gradient[U])
        term = !isfinite(out.unit_loglik[U])
        if term || (scores !== nothing && !all(isfinite, view(scores, U, :)))
            push!(bad, U)
            route = _laplace_unit_route_words(laplace, U)
            notes[U] = string(term ? "term" : "score",
                isempty(route) ? "" : string(", ", route))
        end
    end
    finite = isfinite(out.value) && out.gradient !== nothing &&
        all(isfinite, out.gradient)
    return (ok=isempty(short) && isempty(bad) && finite, short=short, bad=bad,
        notes=notes, worst=worst, finite=finite)
end

"""What a unit's records say about the route its term and gradient took at
the last evaluation: other maxima summed with its mode (`_laplace_mode_sum`,
whose gradient has no fallback), its blocks' own maxima, a floored log
determinant, a curvature repaired at the mode. Empty for the plain route."""
function _laplace_unit_route_words(laplace::CTSEMLaplaceObjective, U::Integer)
    words = String[]
    nalt = length(laplace.alt_modes[U])
    nalt > 0 && push!(words, string(nalt + 1, " maxima"))
    isempty(laplace.block_modes[U]) || push!(words, "blocks with their own maxima")
    laplace.logdet_floored[U] && push!(words, "log determinant floored")
    laplace.mode_repaired[U] && push!(words, "curvature repaired at the mode")
    return join(words, ", ")
end

"""
    _laplace_column_rescue(laplace, x, p, j, h, budget, retries, base, coreset,
        splus, sminus, centre; scores=false)

A Hessian column, parameter `j` at step `h`, whose two points `p`
(`_laplace_column_points`) did not both solve, completed unit by unit. A
column is the prior's column and a sum of the units' score differences, each
unit's its own: so every unit that solved at both points keeps its central
difference, and only the units that failed are taken another way:

- one-sided, from the point where the unit solved and the centre `x`, where it
  solved too (`centre`, its scores). It costs nothing: both rows are in hand.
  Its error is first order in the step, about `h` times the third derivative,
  well inside what a standard error allows;
- otherwise at an eighth of the step, both sides, over those units alone (a
  coreset of them): a point nearer the centre's modes, which every point
  starts from, takes fewer iterations to its own; and one-sided from that.

So a column a few units failed costs a few units' evaluations, not the
column's again: on the SWB timescales fit with random diffusion, ten to
seventeen units of 3,461 failed 231-243 of 345 columns. A unit that failed at
the centre too fails at any step, and its column is left `:failed`, as is a
point that failed with no unit to blame. Where a point's value was not finite
(a unit's term failed), no unit's score was taken there and every unit is
redone.

Returns `how` (`:units` or `:failed`), `column` (the prior's included),
`scores` (the units' score differences, units by parameters, with `scores`),
the units taken `onesided` and at the `smaller` step, those `left`, the first
attempt `first` and the retry's points (`retry`, or `nothing`).
`splus` and `sminus` are the retry's scratch afterwards.
"""
function _laplace_column_rescue(laplace::CTSEMLaplaceObjective, x::Vector{Float64},
    p, j::Integer, h::Float64, budget::Integer, retries::Integer, base,
    coreset::Union{Nothing,CTSEMCoreset}, splus::Matrix{Float64},
    sminus::Matrix{Float64}, centre; scores::Bool=false)
    NU, n = size(splus)
    rows = coreset === nothing ? collect(1:NU) : collect(coreset.units)
    acc = zeros(Float64, n)
    D = scores ? zeros(Float64, NU, n) : nothing
    onesided = Int[]
    smaller = Int[]
    # A point that failed with no unit named -- the prior, say -- is no unit's
    # to redo.
    named = all(pt -> pt.fail.ok || !isempty(pt.fail.short) || !isempty(pt.fail.bad),
        (p.plus, p.minus))
    left = named ? _laplace_units_central!(acc, D, rows, p, splus, sminus, h, NU) : rows
    named && (left = _laplace_units_one_sided!(acc, D, left, p, splus, sminus, centre,
        h, onesided, NU))
    q = nothing
    sick = _laplace_failed_mask(centre, NU, left)
    if named && !isempty(left) && (centre === nothing || any(U -> !sick[U], left))
        hs = h / 8
        core = _laplace_coreset(laplace, left,
            [_laplace_unit_weight(laplace, U) for U in left])
        q = _laplace_column_points(laplace, x, [j], [hs], budget, retries, base, core,
            splus, sminus)
        stillleft = _laplace_units_central!(acc, D, left, q, splus, sminus, hs, NU)
        rest = fill(false, NU)
        for U in stillleft
            rest[U] = true
        end
        append!(smaller, [U for U in left if !rest[U]])
        left = _laplace_units_one_sided!(acc, D, stillleft, q, splus, sminus, centre,
            hs, smaller, NU)
    end
    isempty(left) || return (how=:failed, column=fill(NaN, n), scores=D,
        onesided=onesided, smaller=smaller, left=left, first=p, retry=q, h=h)
    acc .+= _laplace_prior_column(laplace.objective, x, j, h)
    return (how=:units, column=acc, scores=D, onesided=onesided, smaller=smaller,
        left=left, first=p, retry=q, h=h)
end

"""Units by whether they failed at the point `pt` (short or bad), or `nothing`'s
all failed where it is `nothing` or none of its rows was scored (a value that
is not finite: the gradient phase never ran)."""
function _laplace_failed_mask(pt, NU::Integer, rows)
    mask = fill(false, NU)
    if pt === nothing || !isfinite(pt.out.value)
        for U in rows
            mask[U] = true
        end
        return mask
    end
    for U in pt.fail.short
        mask[U] = true
    end
    for U in pt.fail.bad
        mask[U] = true
    end
    return mask
end

"""The units of `rows` that solved at both of `q`'s points, their central
score differences at step `h` added to `acc` (and their rows of `D`); returns
the rest."""
function _laplace_units_central!(acc::Vector{Float64}, D, rows, q,
    splus::Matrix{Float64}, sminus::Matrix{Float64}, h::Float64, NU::Integer)
    fp = _laplace_failed_mask(q.plus, NU, rows)
    fm = _laplace_failed_mask(q.minus, NU, rows)
    left = Int[]
    for U in rows
        if fp[U] || fm[U]
            push!(left, U)
            continue
        end
        @inbounds for m in eachindex(acc)
            d = (splus[U, m] - sminus[U, m]) / (2h)
            acc[m] += d
            D === nothing || (D[U, m] = d)
        end
    end
    return left
end

"""The units of `left` that solved at the centre and at one of `q`'s points,
their one-sided score differences at step `h` against the centre's added to
`acc` (and `D`) and pushed to `taken`; returns the rest. Nothing where the
centre kept no scores."""
function _laplace_units_one_sided!(acc::Vector{Float64}, D, left, q,
    splus::Matrix{Float64}, sminus::Matrix{Float64}, centre, h::Float64,
    taken::Vector{Int}, NU::Integer)
    (centre === nothing || centre.scores === nothing) && return left
    fc = _laplace_failed_mask(centre, NU, left)
    fp = _laplace_failed_mask(q.plus, NU, left)
    fm = _laplace_failed_mask(q.minus, NU, left)
    S0 = centre.scores
    still = Int[]
    for U in left
        if fc[U] || (fp[U] && fm[U])
            push!(still, U)
            continue
        end
        @inbounds for m in eachindex(acc)
            d = fp[U] ? (S0[U, m] - sminus[U, m]) / h : (splus[U, m] - S0[U, m]) / h
            acc[m] += d
            D === nothing || (D[U, m] = d)
        end
        push!(taken, U)
    end
    return still
end

"""
How far apart a unit's forward and backward score differences in a Hessian
column may be, as a share of the larger of the two, before its share of the
column is differenced at a smaller step (`_laplace_bent_units`). A smooth
term's central difference is then within about a sixth of the share's square
of the unit's own difference, and one whose second derivative jumps inside
the step within half the share.
"""
const _LAPLACE_BENT_SHARE = 0.01

"""
What the second difference of a unit's score over a Hessian column's two
points must exceed before it is read at all (`_laplace_bent_units`): a
thousand of the inner solve's tolerances, which the solves' own differences
stay far under.
"""
_laplace_bent_floor(laplace::CTSEMLaplaceObjective) = 1e3 * laplace.inner_tol

"""How many times `_laplace_bent_redone` takes an eighth of the step."""
const _LAPLACE_BENT_DEPTH = 3

"""
    _laplace_sides_apart(S0, splus, sminus, U)

Unit `U`'s forward score difference over a Hessian column's step, from the
centre's score `S0` to the point above (`splus`), against its backward one
(`sminus`): the largest entry of their difference, which is the second
difference of the score, and the largest entry of either.
"""
function _laplace_sides_apart(S0::Matrix{Float64}, splus::Matrix{Float64},
    sminus::Matrix{Float64}, U::Integer)
    apart = 0.0
    larger = 0.0
    @inbounds for m in axes(S0, 2)
        f = splus[U, m] - S0[U, m]
        b = S0[U, m] - sminus[U, m]
        apart = max(apart, abs(f - b))
        larger = max(larger, abs(f), abs(b))
    end
    return apart, larger
end

"""
    _laplace_bent_units(laplace, centre, splus, sminus, rows, known=nothing)

The units of `rows` whose term bends within a Hessian column's step: the
forward and backward differences of the unit's score (`_laplace_sides_apart`)
are more than `_LAPLACE_BENT_SHARE` of the larger apart, and their difference
is over the floor (`_laplace_bent_floor`). A central difference is right for
a unit whose score is close to a parabola over the step, and its two sides
are then alike. Where the unit's second derivative jumps between the points,
or changes by much over the step, they are not: half their difference is the
most the central difference can be from the derivative on either side.

On the affect pilot (2026-12-27) a person's second maximum had its smallest
curvature eigenvalue at 0.2021, and the soft-direction rule's weight, a
smoothstep whose second derivative jumps at 0.2, gave the person's term a
curvature of -124,000 along one direction on the estimate's side and little
on the other, 4e-5 away. The columns of the parameters that moved the
eigenvalue most were differenced across the jump and the rest inside it, the
person's largest entry coming out at half its size; the symmetrised matrix
had -61,360 in the information along a direction the objective curves down
along, and the fit formed a second Hessian, walked 24 directions and withheld
147 parameters' standard errors
(CT-SEM/review/LAPLACE-hessian-differenced-across-soft-blend-end-2026-12-27.md).
An estimate sits beside such a place whenever the term falls steeply past it.
Six of that fit's 1,321 units had sides over a tenth apart in some column,
and 32 over a hundredth.

A unit in `known`, whose second derivative another column has shown to jump
within its step (`_laplace_bent_jump`), is taken wherever its difference is
over the floor: a jump in its term reaches every column in proportion to the
parameter's part in it, and in a column where the rest of the unit's share is
large that is a small share and still a large error (2,700 in the Hessian's
units under a hundredth apart, there). A smooth unit is not: its central
difference is right wherever its sides are under the share apart. Taken in
every later column once a smaller step had served them in one, 177 of that
fit's units were differenced again in 575 of its 819 columns and the Hessian
took 4 h 14 m where it had taken 2 h 42 m.
Units that failed at the centre are left out, as are all where the centre
kept no scores. `rows` are units both points evaluated.
"""
function _laplace_bent_units(laplace::CTSEMLaplaceObjective, centre,
    splus::Matrix{Float64}, sminus::Matrix{Float64}, rows, known=nothing)
    bent = Int[]
    (centre === nothing || centre.scores === nothing) && return bent
    S0 = centre.scores
    sick = _laplace_failed_mask(centre, size(S0, 1), Int[])
    floor = _laplace_bent_floor(laplace)
    for U in rows
        sick[U] && continue
        apart, larger = _laplace_sides_apart(S0, splus, sminus, U)
        apart > floor || continue
        ((known !== nothing && known[U]) || apart > _LAPLACE_BENT_SHARE * larger) &&
            push!(bent, U)
    end
    return bent
end

"""
    _laplace_bent_jump(second, larger, before, moved)

Whether a smaller step showed a jump of a unit's second derivative within the
step before it, `before`. Half of what the unit's two sides were apart by
over that step (`second`, of the scores) is the most its central difference
there can be from the derivative on either side. A jump the smaller step has
left outside moves the central difference by that half, and one still inside
it, 1/29 of the step from the point or further, by a quarter of the half or
more. A smooth term moves it by its fourth derivative's part, a small share
of the half, which is its third's: on the pilot's fit 0.2% to 2.4% of it in
units 1% to 20% apart, against 68% to 122% in the unit beside the blend's
end. So a jump is a move (`moved`, the largest entry's) of over a quarter of
the half, and of over `_LAPLACE_BENT_SHARE` of the unit's larger side
(`larger`), under which no unit is taken again in the first place. A jump
nearer the point is found at the next smaller step, or is among the units
still apart at the smallest (`_laplace_bent_redone`).
"""
_laplace_bent_jump(second::Real, larger::Real, before::Real, moved::Real) =
    moved > second / (8 * before) && moved > _LAPLACE_BENT_SHARE * larger / before

"""
    _laplace_bent_redone(laplace, x, js, hs, reads, budget, retries, base,
        splus, sminus, centre, known)

The shares of a colour's Hessian columns (parameters `js` at steps `hs`, read
by the units `reads[i]`) that belong to units whose terms bend within the step
(`_laplace_bent_units`), differenced again: those units alone, as a coreset,
at an eighth of the step, and at an eighth of that while their two sides are
still apart, `_LAPLACE_BENT_DEPTH` times at most.

A unit keeps the smallest step its score was still smooth enough to be
differenced at. The second difference of a score falls by the step's factor
squared, 64, where the term is smooth, and by the factor, 8, while a jump of
its second derivative is inside the step. One that falls by less than half
the factor has reached the roughness of the unit's own score, which a smaller
step divides by less: the unit keeps the step before and is taken no further
(on the pilot's fit some units' scores were rough at 3e-4, where a central
difference at a 64th of the step moved by 20 to 100 for nothing, and others
at 1e-12).

`splus` and `sminus` hold the colour's points on entry and are the smaller
steps' scratch afterwards. Returns `nothing` where no unit bends, and
otherwise `change`, for each unit that keeps a smaller step its central
difference there less the one the column holds, `units`, per column those
units, `still`, per column the units whose sides were apart at the smallest
step taken too, `cost`, the unit evaluations spent, and `seconds`, the time
they took. The units a smaller step showed a jump in (`_laplace_bent_jump`),
and those still apart at the smallest, are marked in `known`.
"""
function _laplace_bent_redone(laplace::CTSEMLaplaceObjective, x::Vector{Float64},
    js::AbstractVector{Int}, hs::AbstractVector{Float64}, reads, budget::Integer,
    retries::Integer, base, splus::Matrix{Float64}, sminus::Matrix{Float64}, centre,
    known::Vector{Bool})
    left = Vector{Int}[_laplace_bent_units(laplace, centre, splus, sminus, reads[i], known)
                       for i in eachindex(js)]
    all(isempty, left) && return nothing
    started = time_ns()
    S0 = centre.scores
    NU, n = size(splus)
    floor = _laplace_bent_floor(laplace)
    # Each unit's central difference as the column holds it, and the second
    # difference of its score at the step it has.
    held = Dict{Int,Vector{Float64}}()
    second = Dict{Int,Float64}()
    span = Dict{Int,Float64}()
    for i in eachindex(js), U in left[i]
        held[U] = Float64[(splus[U, m] - sminus[U, m]) / (2 * hs[i]) for m in 1:n]
        second[U], span[U] = _laplace_sides_apart(S0, splus, sminus, U)
    end
    kept = Dict{Int,Vector{Float64}}()
    units = Vector{Int}[Int[] for _ in eachindex(js)]
    cost = 0
    share = 1.0
    for _ in 1:_LAPLACE_BENT_DEPTH
        all(isempty, left) && break
        share /= 8
        members = sort!(reduce(vcat, left; init=Int[]))
        core = _laplace_coreset(laplace, members,
            [_laplace_unit_weight(laplace, U) for U in members])
        steps = hs .* share
        q = _laplace_column_points(laplace, x, js, steps, budget, retries, base, core,
            splus, sminus; atonce=true)
        cost += 2 * length(members)
        fp = _laplace_failed_mask(q.plus, NU, members)
        fm = _laplace_failed_mask(q.minus, NU, members)
        for i in eachindex(js)
            on = Int[]
            for U in left[i]
                (fp[U] || fm[U]) && continue
                a, larger = _laplace_sides_apart(S0, splus, sminus, U)
                a <= second[U] / 4 || continue
                was = haskey(kept, U) ? kept[U] : held[U]
                now = Float64[(splus[U, m] - sminus[U, m]) / (2 * steps[i]) for m in 1:n]
                moved = 0.0
                @inbounds for m in 1:n
                    moved = max(moved, abs(now[m] - was[m]))
                end
                _laplace_bent_jump(second[U], span[U], 8 * steps[i], moved) &&
                    (known[U] = true)
                second[U] = a
                span[U] = larger
                haskey(kept, U) || push!(units[i], U)
                kept[U] = now
                (a > floor && a > _LAPLACE_BENT_SHARE * larger) && push!(on, U)
            end
            left[i] = on
        end
    end
    # Still apart at the smallest step: on a jump, or within 1/512 of the
    # column's step of one.
    for i in eachindex(js), U in left[i]
        known[U] = true
    end
    change = Dict{Int,Vector{Float64}}(U => kept[U] .- held[U] for U in keys(kept))
    return (change=change, units=units, still=left, cost=cost,
        seconds=(time_ns() - started) / 1e9)
end

"""
    _laplace_bent_report(redone, known, seconds)

Says how many units' shares of how many Hessian columns were differenced at a
smaller step because the unit's term bends within a column's step
(`_laplace_bent_redone`), which units, which of them a smaller step showed a
jump of the second derivative in (`known`), and the time it all took
(`seconds`): for whoever asks
(`JULIA_DEBUG=ContinuousTimeSEM`), since a unit with a third derivative of
some size is ordinary. Said to everyone where a unit's two sides were apart
at the smallest step too: it sits on a jump of its term's second derivative,
and the Hessian holds the mean of the two sides there.
"""
function _laplace_bent_report(redone::Dict, known::Vector{Bool}=Bool[],
    seconds::Real=NaN)
    isempty(redone) && return nothing
    columns = sort!(collect(keys(redone)))
    units = sort!(unique(reduce(vcat, (redone[j].units for j in columns); init=Int[])))
    still = sort!(unique(reduce(vcat, (redone[j].still for j in columns); init=Int[])))
    said = string("Laplace Hessian: ", _laplace_count_words(length(units), "unit's share",
            "units' shares"), " of ", _laplace_count_words(length(columns), "column",
            "columns"), " differenced at a smaller step, where the unit's term bends ",
        "within a column's step (unit", length(units) == 1 ? " " : "s ",
        _laplace_listed(units), ")")
    jumps = findall(known)
    isempty(jumps) || (said = string(said, ", its second derivative jumping there in ",
        _laplace_count_words(length(jumps), "unit", "units"), " (",
        _laplace_listed(jumps), ")"))
    isfinite(seconds) && (said = string(said, ", in ", round(seconds; sigdigits=3), " s"))
    if isempty(still)
        @debug string(said, ".")
    else
        @info string(said, "; ", _laplace_count_words(length(still), "unit's", "units'"),
            " two sides apart at the smallest step too (", _laplace_listed(still),
            "), where the Hessian holds the mean of the two.")
    end
    return nothing
end

"""
    _laplace_hessian_report(laplace, rescued, centre, maxbudget, base)

Says what happened to the Hessian columns the central difference did not give
(`_laplace_column_rescue`): those completed unit by unit, as information, and
those left `NaN`, as a warning that says why -- units that did not reach
their modes within `maxbudget` iterations, or units whose term or score was
not finite where they had, and on which route -- which units, and whether
they failed at the centre as well. A unit short of its mode is said to have
had other maxima at the centre where it had (`base`, the snapshot every point
started from): a point past such a maximum's fold starts where no maximum is
any more. Units are numbered as the objective's units are: in the data's
order of ids, one a subject where ids are not nested.
"""
function _laplace_hessian_report(laplace::CTSEMLaplaceObjective, rescued::Dict,
    centre, maxbudget::Integer, base=nothing)
    isempty(rescued) && return nothing
    taken = sort!([j for (j, r) in rescued if r.how !== :failed])
    failed = sort!([j for (j, r) in rescued if r.how === :failed])
    if !isempty(taken)
        onesided = sort!(unique(reduce(vcat, (rescued[j].onesided for j in taken);
            init=Int[])))
        smaller = sort!(unique(reduce(vcat, (rescued[j].smaller for j in taken);
            init=Int[])))
        how = String[]
        isempty(onesided) || push!(how, string(_laplace_count_words(length(onesided),
            "unit's share", "units' shares"), " one-sided"))
        isempty(smaller) || push!(how, string(_laplace_count_words(length(smaller),
            "unit's share", "units' shares"), " at an eighth of the step"))
        @info string("Laplace Hessian: ", _laplace_count_words(length(taken),
            "column", "columns"), " (parameter", length(taken) == 1 ? " " : "s ",
            _laplace_listed(taken), ") completed with ", join(how, " and "),
            ", where a point had ", _laplace_failure_words(
                _laplace_failure_causes(rescued, taken; base=base), maxbudget), ".")
    end
    if !isempty(failed)
        c = _laplace_failure_causes(rescued, failed; base=base)
        sick = _laplace_failed_mask(centre, length(laplace.units.members), Int[])
        atcentre = sort!(unique!([U for U in vcat(c.short, c.bad) if sick[U]]))
        @warn string("Laplace Hessian: ", _laplace_count_words(length(failed),
            "column", "columns"), " (parameter", length(failed) == 1 ? " " : "s ",
            _laplace_listed(failed), ") could not be differenced: ",
            _laplace_failure_words(c, maxbudget), ".",
            isempty(atcentre) ? "" : string(" ", _laplace_count_words(length(atcentre),
                "unit", "units"), " (", _laplace_listed(atcentre),
                ") failed at the estimate itself."))
    end
    return nothing
end

_laplace_listed(v; most::Integer=10, sep::AbstractString=", ") =
    length(v) <= most ? join(v, sep) :
    string(join(v[1:most], sep), " and ", length(v) - most, " more")
_laplace_count_words(m::Integer, one, many) = string(m, " ", m == 1 ? one : many)

"""The units that failed at any point the columns `js` of `rescued` tried, and
the worst inner gradient among those short of their modes."""
function _laplace_failure_causes(rescued::Dict, js; base=nothing)
    short = Int[]
    bad = Int[]
    notes = Dict{Int,String}()
    shortnotes = Dict{Int,String}()
    worst = 0.0
    for j in js
        r = rescued[j]
        for q in (r.first, r.retry)
            q === nothing && continue
            for pt in (q.plus, q.minus)
                append!(short, pt.fail.short)
                append!(bad, pt.fail.bad)
                for (U, note) in pt.fail.notes
                    haskey(notes, U) || (notes[U] = note)
                end
                isempty(pt.fail.short) || (worst = max(worst, pt.fail.worst))
            end
        end
    end
    if base isa _LaplaceModeSnapshot
        for U in short
            words = String[]
            isempty(base.alt[U]) ||
                push!(words, string(length(base.alt[U]) + 1, " maxima at the estimate"))
            isempty(base.blocks[U]) ||
                push!(words, "blocks with their own maxima at the estimate")
            isempty(words) || (shortnotes[U] = join(words, ", "))
        end
    end
    return (short=sort!(unique!(short)), bad=sort!(unique!(bad)), notes=notes,
        shortnotes=shortnotes, worst=worst)
end

function _laplace_failure_words(c, maxbudget::Integer)
    parts = String[]
    isempty(c.short) || push!(parts, string(_laplace_count_words(length(c.short),
        "unit", "units"), " short of ", length(c.short) == 1 ? "its mode" :
        "their modes", " (", _laplace_listed([haskey(c.shortnotes, U) ?
            string(U, ": ", c.shortnotes[U]) : string(U) for U in c.short]; sep="; "),
        "; worst inner gradient ",
        round(c.worst; sigdigits=2), " after up to ", maxbudget, " iterations)"))
    isempty(c.bad) || push!(parts, string(_laplace_count_words(length(c.bad),
        "unit", "units"), " with a non-finite term or score at ",
        length(c.bad) == 1 ? "its mode" : "their modes", " (",
        _laplace_listed([haskey(c.notes, U) ? string(U, ": ", c.notes[U]) : string(U)
            for U in c.bad]; most=5, sep="; "), ")"))
    isempty(parts) &&
        push!(parts, "a non-finite value or gradient with every unit at its mode")
    return join(parts, "; ")
end

"""
    _laplace_prior_column(objective, x, j, h)

The log prior's Hessian column `j` at `x`, extended (`_laplace_extend`), by the
central difference of its gradient at `h` that the objective's columns take:
what a column built from the units' scores, which leave the prior out, adds.
The correlation bound couples a block's parameters, so the column is not only
its diagonal.
"""
function _laplace_prior_column(objective::CTSEMObjective, x::Vector{Float64},
    j::Integer, h::Float64)
    y = copy(x)
    y[j] = x[j] + h
    gp = _ctsem_log_prior_gradient!(zeros(Float64, length(x)), objective, y)
    y[j] = x[j] - h
    gm = _ctsem_log_prior_gradient!(zeros(Float64, length(x)), objective, y)
    return (gp .- gm) ./ (2h)
end

"""
    _laplace_ti_derivable(laplace, cols)

The columns among `cols` that are TI-predictor coefficients whose Hessian
column can be taken from their target's (`_laplace_hessian_columns`), as
column position => TI effect entry: every unit one subject, so a coefficient
moves a unit through its own predictor value; no sampled predictor value,
which would make that value a parameter too; and a coefficient with one
target, not one named effect shared between parameters.
"""
function _laplace_ti_derivable(laplace::CTSEMLaplaceObjective, cols::AbstractVector{<:Integer})
    out = Dict{Int,Int}()
    sp = laplace.objective.params
    isempty(sp.ti_coefficient_indices) && return out
    all(m -> length(m) == 1, laplace.units.members) || return out
    isempty(laplace.objective.ti_missing_parameter) || return out
    all(s -> s.tipreds isa AbstractVector{<:Real},
        laplace.objective.subject_objectives) || return out
    coefficients = sp.ti_coefficient_indices
    for (c, j) in enumerate(cols)
        entries = findall(==(j), coefficients)
        length(entries) == 1 || continue
        e = entries[1]
        # The target's own column must be differenced, not derived.
        sp.ti_parameter_indices[e] in coefficients && continue
        out[c] = e
    end
    return out
end

"""
    _laplace_ti_derived_columns!(H, laplace, x, cols, derived, targetscores)

Fill each derived column of `H` from its target's units' score differences:
`sum_U x_Uk d s_U / d theta_j`, plus the prior's and penalty's curvature at the
coefficient itself. The units' scores carry no prior, which is diagonal in a
coefficient. A target whose differencing failed leaves its columns `NaN`.
"""
function _laplace_ti_derived_columns!(H::AbstractMatrix, laplace::CTSEMLaplaceObjective,
    x::AbstractVector, cols::AbstractVector{<:Integer}, derived::Dict{Int,Int},
    targetscores::Dict{Int,Matrix{Float64}})
    sp = laplace.objective.params
    subjects = laplace.objective.subject_objectives
    members = laplace.units.members
    precision = _ctsem_prior_precision(laplace.objective, length(x))
    for (c, e) in derived
        j = sp.ti_parameter_indices[e]
        k = sp.ti_predictor_indices[e]
        D = get(targetscores, j, nothing)
        if D === nothing
            H[:, c] .= NaN
            continue
        end
        column = zeros(Float64, size(H, 1))
        for U in eachindex(members)
            value = subjects[members[U][1]].tipreds[k]
            iszero(value) && continue
            @inbounds for m in eachindex(column)
                column[m] += value * D[U, m]
            end
        end
        column[cols[c]] -= precision[cols[c]]
        H[:, c] .= column
    end
    return H
end

"""
    _laplace_restore_modes!(laplace, modes)

Put `laplace`'s inner modes back to `modes` (one vector per unit, copied), the
start every differencing point is solved from; nothing when `modes` is
`nothing`. A `_LaplaceModeSnapshot` puts back each unit's other maxima too.
"""
function _laplace_restore_modes!(laplace::CTSEMLaplaceObjective, modes)
    modes === nothing && return nothing
    for U in eachindex(modes)
        laplace.modes[U] = copy(modes[U])
    end
    return nothing
end

"""
Each unit's mode and its other maxima (`modes`, `alt_modes`), copied
(`_laplace_mode_snapshot`): the start every differencing point is solved from
(`_laplace_restore_modes!`), with the other maxima too, so that a warm solve
follows each of them (`_laplace_solve_unit_mode!`) and the differenced
objective is the summed one (`_laplace_mode_sum`). Indexed by a vector of
units, the snapshot of those, for an objective over them alone. `values` are
the parameters each was solved at (`mode_values`).
"""
struct _LaplaceModeSnapshot
    modes::Vector{Vector{Float64}}
    alt::Vector{Vector{Vector{Float64}}}
    blocks::Vector{Vector{CTSEMBlockMode}}
    values::Vector{Vector{Float64}}
end
_laplace_mode_snapshot(laplace::CTSEMLaplaceObjective) =
    _LaplaceModeSnapshot(deepcopy(laplace.modes), deepcopy(laplace.alt_modes),
        deepcopy(laplace.block_modes), copy(laplace.mode_values))
Base.getindex(s::_LaplaceModeSnapshot, units::AbstractVector{<:Integer}) =
    _LaplaceModeSnapshot(s.modes[units], s.alt[units], s.blocks[units], s.values[units])
function _laplace_restore_modes!(laplace::CTSEMLaplaceObjective, s::_LaplaceModeSnapshot)
    for U in eachindex(s.modes)
        laplace.modes[U] = copy(s.modes[U])
        laplace.alt_modes[U] = Vector{Float64}[copy(m) for m in s.alt[U]]
        laplace.block_modes[U] = copy(s.blocks[U])
        laplace.mode_values[U] = s.values[U]
    end
    return nothing
end

"""
    _laplace_hessian_point(laplace, x, budget, retries; from=nothing,
        scores=nothing, coreset=nothing)

One of the two points a Hessian column is differenced from, evaluated with the
inner budget raised rather than the column abandoned. Each attempt starts from
`from`, the warm start (`nothing`: the origin): a retry from where the short
attempt stopped walks another path than the larger budget would have from the
start, so ends elsewhere within the inner tolerance, and the column is not the
one the larger budget gives. With a `coreset`, over its units alone, and what
it reports is theirs.

Retried only while some unit actually *exhausted* its iterations. Every other
way the inner solve reports failure is deterministic from a fixed start -- the
start is the origin, so a repeat evaluation at the same `x` visits the same
points and stops the same way -- and the retry would buy nothing but the cost
of another pass. A unit that ran out of iterations is the one case where a
larger budget changes the answer.

Reports what it reached as well as whether it got there (`fail`,
`_laplace_point_failure`): which units are still short and the largest inner
gradient, which is what tells a caller whether raising `inner_maxiter` would
help, and which units' terms or scores were not finite, which it would not. (R spells that
optimcontrol name `laplace_inner_maxiter`; a bare dollar sign interpolates in a
Julia docstring, which is why it is not written out here.)
"""
function _laplace_hessian_point(laplace::CTSEMLaplaceObjective,
    x::AbstractVector, budget::Integer, retries::Integer; from=nothing,
    scores::Union{Nothing,Matrix{Float64}}=nothing,
    coreset::Union{Nothing,CTSEMCoreset}=nothing)
    # A unit off the coreset keeps whatever an earlier evaluation left.
    which = coreset === nothing ? eachindex(laplace.inner_iterations) : coreset.units
    capped() = any(U -> laplace.inner_iterations[U] >= laplace.inner_maxiter, which)
    laplace.inner_maxiter = budget
    _laplace_restore_modes!(laplace, from)
    out = ctsem_laplace_evaluate(laplace, x; gradient=true, scores=scores,
        coreset=coreset)
    tries = 0
    while !out.converged && capped() && tries < retries
        tries += 1
        laplace.inner_maxiter = budget * 4^tries
        _laplace_restore_modes!(laplace, from)
        out = ctsem_laplace_evaluate(laplace, x; gradient=true, scores=scores,
            coreset=coreset)
    end
    result = (out=out, tries=tries,
        fail=_laplace_point_failure(laplace, out, which, scores))
    laplace.inner_maxiter = budget
    return result
end

"""
    CTSEMLaplaceHVP

Products of the Laplace objective's Hessian with vectors at one point, `x`, by
forward differences of its exact gradient, as `ctsem_laplace_hessian`
differences it by coordinate: the modes at `x` solved from the origin, every
differencing point started from them (warm, which is sound for the reason given
there: every point starts from the same base) and stepping first on the
curvatures kept at them (`_laplace_mode_curvatures`), the inner budget escalated where
a point does not converge (`_laplace_hessian_point`), and no coordinate moved by
more than `step` times `max(1, |x_j|)`, the most a Hessian column moves it. One
gradient a product, where a column costs two. `g0` is the gradient at `x` from
the base modes, of the maximised objective, which the products are too; a
product is `nothing` where its point did not converge. Made by
`_ctsem_hvp_setup`, used by `_ctsem_hvp!`.
"""
mutable struct CTSEMLaplaceHVP
    laplace::CTSEMLaplaceObjective
    x::Vector{Float64}
    g0::Vector{Float64}
    base::_LaplaceModeSnapshot
    curvatures::Vector{CTSEMUnitCurvature}
    budget::Int
    retries::Int
    step::Float64
    products::Int
end

"""
    _ctsem_hvp_setup(objective, x; scores, step, retries)

Hessian-vector products at `x` (`CTSEMLaplaceHVP`), with the objective's
gradient there and, with `scores`, the units' scores (without the prior) for
the products' preconditioner. `nothing` where the objective has no such
products or `x`'s inner solve did not converge.
"""
_ctsem_hvp_setup(objective, x::AbstractVector; kwargs...) = nothing
function _ctsem_hvp_setup(laplace::CTSEMLaplaceObjective, x::AbstractVector;
        scores::Bool=false, step::Real=1e-4, retries::Integer=2)
    _laplace_filter_only(laplace) && return nothing
    xv = collect(Float64, x)
    S = scores ? zeros(Float64, length(laplace.units.members), length(xv)) : nothing
    budget = laplace.inner_maxiter
    previous = ctsem_set_warm_start!(false)
    out = try
        local o = ctsem_laplace_evaluate(laplace, xv; gradient=true, scores=S)
        local tries = 0
        while !o.converged && tries < retries &&
                any(>=(laplace.inner_maxiter), laplace.inner_iterations)
            tries += 1
            laplace.inner_maxiter = budget * 4^tries
            o = ctsem_laplace_evaluate(laplace, xv; gradient=true, scores=S)
        end
        o
    finally
        laplace.inner_maxiter = budget
        ctsem_set_warm_start!(previous)
    end
    (out.converged && all(isfinite, out.gradient)) || return nothing
    (S === nothing || all(isfinite, S)) || (S = nothing)
    ctx = CTSEMLaplaceHVP(laplace, xv, collect(Float64, out.gradient),
        _laplace_mode_snapshot(laplace), _laplace_mode_curvatures(laplace), budget,
        Int(retries), Float64(step), 0)
    return (context=ctx, gradient=ctx.g0, scores=S)
end

"""The displacement `h` along `v` from `x` that moves no coordinate by more
than `step` times `max(1, |x_j|)`."""
function _ctsem_hvp_length(x::AbstractVector, v::AbstractVector, step::Real)
    worst = 0.0
    @inbounds for j in eachindex(v)
        worst = max(worst, abs(v[j]) / max(1.0, abs(x[j])))
    end
    return worst > 0 ? step / worst : 0.0
end

"""`H v` for the Laplace objective at the context's point (`CTSEMLaplaceHVP`),
of the maximised objective; `nothing` where the differencing point did not
converge."""
function _ctsem_hvp!(c::CTSEMLaplaceHVP, v::AbstractVector)
    h = _ctsem_hvp_length(c.x, v, c.step)
    h > 0 || return zeros(length(c.x))
    xp = c.x .+ h .* v
    previous = ctsem_set_warm_start!(true)
    own_curvatures = c.laplace.curvatures
    c.laplace.curvatures = c.curvatures
    p = try
        _laplace_hessian_point(c.laplace, xp, c.budget, c.retries; from=c.base)
    finally
        c.laplace.curvatures = own_curvatures
        ctsem_set_warm_start!(previous)
        _laplace_restore_modes!(c.laplace, c.base)
    end
    c.products += 1
    p.out.converged || return nothing
    Hv = (p.out.gradient .- c.g0) ./ h
    return all(isfinite, Hv) ? Hv : nothing
end

export ctsem_laplace_hessian

################################################################################
# Behaving like the objective it wraps
################################################################################
#
# The R side reaches the engine through a handful of entry points that all take
# "the objective", and a Laplace fit has to answer them too. They split cleanly
# in three.
#
#  1. Questions about the *model* -- its parameter layout, its matrices, which
#     cells are state-dependent. Integrating the random effects out does not
#     change any of them, so these forward to the wrapped objective unchanged.
#
#  2. Questions about the *fit* -- value, gradient, curvature, per-subject
#     scores. These have Laplace counterparts that mean the same thing about
#     the same model, so the generic entry points route to them. That is what
#     makes `ctOptimUncertainty` and the summary work without a Laplace branch
#     on the R side: they ask for the log posterior's curvature, and they get
#     the log *marginal* posterior's curvature, which is the right answer to
#     their question.
#
#  3. Questions that are genuinely not answered yet -- filtering and data
#     generation, both of which need a per-subject parameter vector rather than
#     one shared vector. These throw. Forwarding them to the wrapped objective
#     would run and return the population-level answer, silently, where the
#     caller asked for a subject-level one; a refusal is the honest result
#     until the subject-conditional versions exist.

ctsem_state_dependent_cells(laplace::CTSEMLaplaceObjective, args...; kwargs...) =
    ctsem_state_dependent_cells(laplace.objective, args...; kwargs...)

"""The model matrices' name for level `l`'s population covariance."""
_laplace_popcov_name(l::Integer) = l == 1 ? "rawpopcov" : string("rawpopcov_", l)

"""
    ctsem_parameter_layout(laplace)

The wrapped objective's layout, and after it each level's raw-scale
population covariance (`_laplace_level_covariance`), named `rawpopcov` for the
subject level and `rawpopcov_<l>` above it: the population is a model matrix
on this route as on the augmented one, whose `rawpopcov` is its carrier
block's construction.
"""
function ctsem_parameter_layout(laplace::CTSEMLaplaceObjective)
    base = ctsem_parameter_layout(laplace.objective)
    matrix = copy(base.matrix)
    nrow = copy(base.nrow)
    ncol = copy(base.ncol)
    offset = copy(base.offset)
    position = base.size
    for (l, lv) in enumerate(laplace.spec.levels)
        k = nrandomeffects(lv)
        k == 0 && continue
        push!(matrix, _laplace_popcov_name(l))
        push!(nrow, k)
        push!(ncol, k)
        push!(offset, position)
        position += k * k
    end
    return merge(base, (matrix=matrix, nrow=nrow, ncol=ncol, offset=offset,
        size=position))
end

"""The wrapped objective's model matrices at each column of `values`, and
after them each level's population covariance (`ctsem_parameter_layout`)."""
function ctsem_parameter_matrices(laplace::CTSEMLaplaceObjective, values::AbstractMatrix;
    rows=Int[], kwargs...)
    base = ctsem_parameter_matrices(laplace.objective, values; kwargs...)
    layout = ctsem_parameter_layout(laplace)
    out = zeros(Float64, layout.size, size(values, 2))
    out[1:size(base, 1), :] .= base
    first_slot = length(ctsem_parameter_layout(laplace.objective).matrix)
    for column in axes(values, 2)
        x = _laplace_extend(laplace, collect(Float64, view(values, :, column)))
        slot = first_slot
        for lv in laplace.spec.levels
            nrandomeffects(lv) == 0 && continue
            slot += 1
            Sigma = _laplace_level_covariance(lv, x)
            start = layout.offset[slot] + 1
            out[start:(start + length(Sigma) - 1), column] .= vec(Sigma)
        end
    end
    isempty(rows) && return out
    selected = Int.(rows)
    all(r -> 1 <= r <= layout.size, selected) || throw(BoundsError(out, selected))
    return out[selected, :]
end
ctsem_parameter_matrices(laplace::CTSEMLaplaceObjective, values::AbstractVector; kwargs...) =
    ctsem_parameter_matrices(laplace, reshape(collect(Float64, values), :, 1); kwargs...)

"""The wrapped objective's stationary start at `values`
(`ctsem_stationary_horizon`)."""
ctsem_stationary_horizon(laplace::CTSEMLaplaceObjective, values::AbstractVector) =
    ctsem_stationary_horizon(laplace.objective, values)

"""
Evaluate a Laplace objective through the generic entry point.

Returns the approximated log *marginal* likelihood and its gradient. The
`gradient_method` names the process gradient elsewhere in the engine and has no
meaning here -- the Laplace gradient is a forward sweep over the reverse pass
regardless -- so it is accepted and ignored rather than rejected.

Deliberately without `converged`, which `ctsem_laplace_evaluate` does carry: a
caller through this entry point wants a value and a gradient, and the one thing
that needs the inner solve's verdict is the optimiser's own `fg!`, which calls
`ctsem_laplace_evaluate` directly. Merging the two drivers means giving the
shared one a validity hook rather than smuggling the flag through here.
"""
function ctsem_evaluate(laplace::CTSEMLaplaceObjective, values::AbstractVector;
    gradient::Bool=true, contributions::Bool=false, gradient_method=:adjoint)
    result = ctsem_laplace_evaluate(laplace, values; gradient=gradient)
    contributions || return (value=result.value, gradient=result.gradient)
    # No `row_loglik`: the integral is over a whole subject's trajectory, so a
    # single row has no marginal contribution to report. Returning the subject
    # terms and omitting the row ones is more honest than inventing a
    # decomposition that the approximation does not have.
    return (value=result.value, gradient=result.gradient,
        subject_loglik=result.subject_loglik)
end

"""
    _laplace_filter_hessian(laplace, values, columns; progress)

`_laplace_hessian_columns` for an objective with no coordinate
(`_laplace_filter_only`). Its gradient is the marginal route's adjoint with the
filter's deviations integrated (`_laplace_filter_evaluate`), so its curvature
is that route's: forward mode over the adjoint (`ctsem_hessian`,
`ctsem_hessian_columns`), exact, and about a gradient a column where central
differences take two (`_ctsem_hessian_cost`). Over the extended vector
(`_laplace_extend`), returned with the caller's rows. `progress` is called as
`ctsem_hessian` calls it, `(done, total, "parameters")`.
"""
function _laplace_filter_hessian(laplace::CTSEMLaplaceObjective,
    values::AbstractVector, columns; progress=nothing)
    nin = length(values)
    x = _laplace_extend(laplace, collect(Float64, values))
    cols = collect(Int, columns)
    objective = laplace.objective
    H = cols == 1:length(x) ?
        ctsem_hessian(objective, x; progress=progress, hybrid_mode=_HYBRID_FULL) :
        ctsem_hessian_columns(objective, x, cols; progress=progress,
            hybrid_mode=_HYBRID_FULL)
    return H[1:nin, :]
end

"""The outer Hessian, for the generic curvature entry point. `progress`, when
given, reports the finite-difference loop's gradients as they finish -- see
`ctsem_laplace_hessian`."""
ctsem_hessian(laplace::CTSEMLaplaceObjective, values::AbstractVector;
    chunk::Integer=0, progress=nothing) =
    ctsem_laplace_hessian(laplace, values; progress=progress)

"""The outer Hessian's `columns`, for `ctsem_hessian_columns`."""
ctsem_hessian_columns(laplace::CTSEMLaplaceObjective, values::AbstractVector,
    columns; progress=nothing) =
    _laplace_hessian_columns(laplace, values, columns; progress=progress)

"""
    ctsem_hessian_source(objective)

How `ctsem_hessian` forms this objective's Hessian, in the words a fit
records with it, or `nothing` where it is the marginal objective's, forward
mode over the reverse-mode gradient, which R words itself. A Laplace
objective's is differenced (`_laplace_hessian_columns`) unless no unit holds
a coordinate (`_laplace_filter_hessian`).
"""
ctsem_hessian_source(objective) = nothing
ctsem_hessian_source(laplace::CTSEMLaplaceObjective) =
    _laplace_filter_only(laplace) ? nothing :
    "central differences of the exact gradient, a unit's share at a smaller step where its term bends within the step"
export ctsem_hessian_source

"""The gradient of the approximated log marginal likelihood."""
function ctsem_adjoint_gradient(laplace::CTSEMLaplaceObjective, values::AbstractVector)
    result = ctsem_laplace_evaluate(laplace, values; gradient=true)
    return (value=result.value, gradient=result.gradient)
end

"""
    ctsem_subject_gradients(laplace, values)

Per-subject scores: row `i` is the gradient of subject `i`'s own approximated
log marginal likelihood.

This is the quantity the OPG, sandwich and score-bootstrap uncertainty methods
consume, and for a marginal likelihood it is the marginal score rather than the
joint one -- the two differ by exactly the random-effect terms that have been
integrated out, so using the joint score would understate the uncertainty it is
there to measure.

The rows are the units' own gradients from the evaluation's seeded reverse
sweep (`ctsem_laplace_evaluate`'s `scores`), so they cost one gradient and run
in parallel over units like it, a unit whose seeded sweep fails taking the
evaluation's own fallback (`_laplace_unit_gradient_fallback!`); a unit no route
can differentiate keeps a `NaN` row. They were a forward-mode Jacobian of the
per-unit terms (`_laplace_subject_gradients_forward`, now only a test oracle):
one dual pass per chunk of parameters over every unit, on one thread. The batched
optimiser takes every gradient of a batch stage from here, and on the SNSF
pilot (310 parameters, 493 single-member units) its first iterations then took
5-20 minutes each at one core, against seconds once the batch was full.

`prior = false` leaves each unit's share of the prior out, as for the plain
objective. `sink`, a vector, gets each unit's term.
"""
function ctsem_subject_gradients(laplace::CTSEMLaplaceObjective,
    values::AbstractVector; prior::Bool=true,
    sink::Union{Nothing,AbstractVector}=nothing)
    # Over the extended vector (`_laplace_extend`), and returned with the
    # caller's columns.
    n = length(values)
    theta = _laplace_extend(laplace, collect(Float64, values))
    nunits = length(laplace.units.members)
    S = zeros(Float64, nunits, length(theta))
    r = ctsem_laplace_evaluate(laplace, theta; gradient=true, scores=S)
    sink === nothing || copyto!(sink, r.unit_loglik)
    isfinite(r.value) || return (value=r.value, scores=fill(NaN, nunits, n))
    # Each unit carries its share of the prior, as the forward route's rows do.
    prior && _ctsem_prior_scores!(S, laplace.objective, theta,
        _laplace_unit_of_subject(laplace))
    return (value=r.value, scores=size(S, 2) == n ? S : S[:, 1:n])
end

"""
    _laplace_subject_gradients_forward(laplace, values)

`ctsem_subject_gradients` by a forward-mode Jacobian of the per-unit terms: the
reference its seeded rows are tested against. One sweep, not one per unit: the per-unit terms are assembled into
a vector and differentiated together, so the same forward directions serve
every row.
"""
function _laplace_subject_gradients_forward(laplace::CTSEMLaplaceObjective,
    values::AbstractVector; prior::Bool=true)
    theta = collect(Float64, values)
    nsubjects = length(laplace.objective.subject_objectives)
    nunits = length(laplace.units.members)

    Ls = _laplace_popchols(theta, laplace.spec)
    primal_curvature = _laplace_primal_curvature(laplace, theta, Ls)

    terms_of = function (x)
        S = eltype(x)
        wsd = _laplace_workspace!(laplace, S, length(x))
        Lsd = _laplace_popchols(x, laplace.spec)
        out = Vector{S}(undef, nunits)
        for U in 1:nunits
            uhat = laplace.modes[U]
            ud = _laplace_dual_unit_mode(laplace, U, x, Lsd, uhat, primal_curvature[U], wsd)
            out[U] = _laplace_unit_term(laplace, U, x, Lsd, ud, wsd)
        end
        return out
    end
    # Rows are *units*, and with a study level a unit is a study rather than a
    # subject: the study effect is shared, so the marginal likelihood does not
    # decompose over its members and there is no per-subject score to report.
    scores = _ctsem_jacobian(terms_of, theta)

    # Each unit carries its share of the prior, so the rows still sum to the
    # full posterior gradient -- the same convention `ctsem_subject_gradients`
    # uses without random effects.
    prior && _ctsem_prior_scores!(scores, laplace.objective, theta,
        _laplace_unit_of_subject(laplace))
    aws = _laplace_workspace!(laplace, Float64, length(theta))
    value = sum(_laplace_unit_term(laplace, U, theta, Ls, laplace.modes[U], aws)
                for U in 1:nunits; init=0.0)
    return (value=value + _ctsem_log_prior(laplace.objective, theta), scores=scores)
end

# `ctsem_generate_states` and `ctsem_state_dimension` used to be on this list.
# Both now delegate to the wrapped objective: the first because generating a
# trajectory needs a per-subject parameter vector and there is one to give it,
# the second because the innovation count is a property of the design and not
# of how the random effects are handled. What remains is the state-explicit
# *target*, which really is not implemented for this route -- it would have to
# integrate the random effects and sample the states in one objective.
for (f, what) in ((:ctsem_joint_loglikelihood, "The state-explicit path"),
    (:ctsem_joint_evaluate, "The state-explicit path"))
    @eval function $f(laplace::CTSEMLaplaceObjective, args...; kwargs...)
        throw(ArgumentError(string($what, " is not implemented for the Laplace ",
            "random-effect route yet. It needs a per-subject parameter vector ",
            "rather than one shared vector, and returning the population-level ",
            "answer instead would be a different quantity than the one asked ",
            "for. Use intoverpop=TRUE for this.")))
    end
end

"""
    ctsem_generate(laplace, values, base; effects=nothing, subject_values=nothing, seed=1)

One posterior-predictive dataset from a Laplace fit.

Each subject is generated at its own realized parameters -- the population
vector shifted by that subject's estimated random effects and TI-predictor
effects -- rather than at the shared population vector, using exactly the
per-subject values `ctsem_kalman(laplace, ...)` already computes for
prediction (`_laplace_filter_values`). A Laplace random effect is a
conditional mode estimated from the subject's whole record, not a fresh draw
from the population distribution, so the individual difference in the
generated data is the fitted one: this is the same smoothed-equivalent,
conditional-on-the-subject's-own-data quantity `ctsem_kalman(laplace, ...)`
already reports for residuals and predictions on this route, not a new
statistical convention introduced for generation.

`effects` is one draw of the random effects as natural deviations, for a fit
that sampled them, as `ctsem_generate_states` takes it. `subject_values`
supplies the per-subject vectors instead of solving for them here, before
TI-predictor effects, for the same reason `ctsem_kalman` takes it: a caller
filtering different rows than the fit did needs the fitted modes, not modes
re-solved against rows that may not condition on anything.
"""
function ctsem_generate(laplace::CTSEMLaplaceObjective, values::AbstractVector,
    base::AbstractMatrix; effects::Union{Nothing,AbstractVector}=nothing,
    subject_values::Union{Nothing,AbstractMatrix}=nothing, seed::Integer=1)
    persubject = _laplace_filter_values(laplace, values; effects=effects,
        subject_values=subject_values)
    return ctsem_generate(laplace.objective, persubject, base; seed=seed)
end

# The effects a sampler draws, `u`, are coordinates: each block's deviation of
# its level's parameters is `d = S u` for a square root `S` of the level's
# population covariance, and which root is a choice (the Cholesky here). What a
# fit reports and what generation takes are the deviations, which are the same
# whatever the root and are what a parameter's random effect is.

"""
    _laplace_deviation_offsets(laplace)

Each block's place in the flat vector of natural deviations: a zero-based start
per unit per block (in `units.blocks[U]`'s order), blocks laid out in offset
order and each taking its level's `k` entries -- one per parameter the level
moves. On a full-rank level that is the effects' own layout; a reduced-rank
block is wider, its `rank` effects moving `k` parameters. Returns the starts and
the total length.
"""
function _laplace_deviation_offsets(laplace::CTSEMLaplaceObjective)
    units = laplace.units
    starts = [zeros(Int, length(units.blocks[U])) for U in eachindex(units.members)]
    total = 0
    for U in eachindex(units.members)
        blocks = units.blocks[U]
        for b in sortperm([blk.offset for blk in blocks])
            starts[U][b] = total
            total += nrandomeffects(laplace.spec.levels[blocks[b].level])
        end
    end
    return starts, total
end

"""
    _laplace_deviation_blocks(laplace)

The natural deviations' blocks in their layout's order: each block's
zero-based start and width (its level's `k`). A block is one group's effects at
one level, so sums of products within blocks (`_effect_cross_add!`) give every
group's posterior covariance from a sampler's draws.
"""
function _laplace_deviation_blocks(laplace::CTSEMLaplaceObjective)
    starts, _ = _laplace_deviation_offsets(laplace)
    out = Tuple{Int,Int}[]
    for U in eachindex(laplace.units.members), (b, blk) in enumerate(laplace.units.blocks[U])
        push!(out, (starts[U][b], nrandomeffects(laplace.spec.levels[blk.level])))
    end
    sort!(out; by=first)
    return out
end

"""Length of the packed within-block products for `blocks`."""
_effect_cross_length(blocks) = sum(k * (k + 1) ÷ 2 for (_, k) in blocks; init=0)

"""
    _effect_cross_add!(cross, dev, blocks)

Add one draw's within-block products of the deviations `dev` to `cross`,
packed block by block, each column by column from the diagonal down.
"""
function _effect_cross_add!(cross::AbstractVector{Float64}, dev::AbstractVector,
    blocks::Vector{Tuple{Int,Int}})
    at = 0
    @inbounds for (s, k) in blocks
        for jb in 1:k, ja in jb:k
            at += 1
            cross[at] += dev[s + ja] * dev[s + jb]
        end
    end
    return cross
end

"""
    _effect_cross_index(blocks)

The two deviation positions (one-based) of each packed entry, in packing
order: what pooling covariances from several processes needs for the part
between them.
"""
function _effect_cross_index(blocks::Vector{Tuple{Int,Int}})
    rows = Int[]
    cols = Int[]
    for (s, k) in blocks, jb in 1:k, ja in jb:k
        push!(rows, s + ja)
        push!(cols, s + jb)
    end
    return rows, cols
end

"""
    _effect_cross_cov(cross, mean, n, blocks)

Each block's sample covariance, packed as `cross` is, from the sums of products
over `n` draws and the deviations' means.
"""
function _effect_cross_cov(cross::AbstractVector{Float64}, mean::AbstractVector{Float64},
    n::Integer, blocks::Vector{Tuple{Int,Int}})
    out = zeros(Float64, length(cross))
    at = 0
    for (s, k) in blocks, jb in 1:k, ja in jb:k
        at += 1
        out[at] = (cross[at] / n - mean[s + ja] * mean[s + jb]) * (n / max(n - 1, 1))
    end
    return out
end

"""
    _laplace_deviations!(dest, laplace, Ls, effects, starts)

One draw's natural deviations into `dest` (`_laplace_deviation_offsets`'s
layout) from its effects `effects` (the sampler's layout, unit by unit) and the
population roots `Ls` at that draw's parameters.
"""
function _laplace_deviations!(dest::AbstractVector, laplace::CTSEMLaplaceObjective,
    Ls::Vector{<:AbstractMatrix}, effects::AbstractVector, starts)
    units = laplace.units
    ubase = 0
    @inbounds for U in eachindex(units.members)
        for (b, blk) in enumerate(units.blocks[U])
            L = Ls[blk.level]
            s = starts[U][b]
            for p in axes(L, 1)
                acc = 0.0
                for q in axes(L, 2)
                    acc += L[p, q] * effects[ubase + blk.offset + q]
                end
                dest[s + p] = acc
            end
        end
        ubase += units.dims[U]
    end
    return dest
end

"""
    ctsem_laplace_deviation_layout(laplace)

Where each entry of the flat vector of natural deviations a sampled fit reports
comes from: one entry per position, giving the unit, the level, the block's
first member (as a global subject index), how many members it covers, and which
of the level's parameters (`within`, 1 to `k`) the position is. From these R
attaches a subject or a group label and the parameter's own name, without
reimplementing `_laplace_build_units`.

The vector is laid out unit by unit and, within a unit, by block offset.
`level` is 1 for the subject level and increases outwards. A block covering more
than one member is a grouping block, and belongs to the group those members
share at that level.
"""
function ctsem_laplace_deviation_layout(laplace::CTSEMLaplaceObjective)
    units = laplace.units
    starts, total = _laplace_deviation_offsets(laplace)
    unit = zeros(Int, total); level = zeros(Int, total)
    first_member = zeros(Int, total); nmembers = zeros(Int, total)
    within = zeros(Int, total)
    for U in eachindex(units.members), (b, blk) in enumerate(units.blocks[U])
        for p in 1:nrandomeffects(laplace.spec.levels[blk.level])
            i = starts[U][b] + p
            unit[i] = U
            level[i] = blk.level
            first_member[i] = isempty(blk.members) ? 0 : units.members[U][blk.members[1]]
            nmembers[i] = length(blk.members)
            within[i] = p
        end
    end
    return (position=collect(1:total), unit=unit, level=level,
        first_member=first_member, nmembers=nmembers, within=within)
end

"""
    ctsem_laplace_coordinate_dimension(laplace)

How many standard-normal coordinates `u` one draw of every random effect takes:
the samplers' layout, unit by unit, which on a reduced-rank level is narrower
than the deviations it builds.
"""
ctsem_laplace_coordinate_dimension(laplace::CTSEMLaplaceObjective) =
    sum(laplace.units.dims; init=0)

"""
    ctsem_laplace_population_deviations(laplace, values, u)

Natural deviations `S u` -- each block's deviation of its level's raw
parameters, in `ctsem_laplace_deviation_layout`'s layout -- for coordinates `u`
at the population covariance `values` implies. With `u` independent standard
normals this is a draw of new groups and subjects from the population, which is
what generation from a model, rather than from a fit's subjects, needs. The
deviations go to `ctsem_generate` or `ctsem_generate_states` as their `effects`.

The same construction the samplers report their draws through
(`_laplace_popchols`, `_laplace_deviations!`), so a deviation means one thing
however it was made.
"""
function ctsem_laplace_population_deviations(laplace::CTSEMLaplaceObjective,
    values::AbstractVector, u::AbstractVector)
    n = ctsem_laplace_coordinate_dimension(laplace)
    length(u) == n || throw(DimensionMismatch(string("u has ", length(u),
        " coordinates where the random effects take ", n)))
    theta = _laplace_extend(laplace, collect(Float64, values))
    Ls = _laplace_popchols(theta, laplace.spec)
    starts, ndev = _laplace_deviation_offsets(laplace)
    return _laplace_deviations!(zeros(Float64, ndev), laplace, Ls,
        collect(Float64, u), starts)
end

"""
    _laplace_shifted_values_from_deviations(laplace, theta, deviations; from_level=1)

Every subject's raw parameters before TI-predictor effects, from the population
vector and one draw's natural deviations: each of its blocks' deviations added
to that level's parameters, for the levels from `from_level` outward. No
population root is involved, so this is the same whichever root the draws were
made under.
"""
function _laplace_shifted_values_from_deviations(laplace::CTSEMLaplaceObjective,
    theta::Vector{Float64}, deviations::AbstractVector; from_level::Integer=1)
    units = laplace.units
    spec = laplace.spec
    starts, total = _laplace_deviation_offsets(laplace)
    length(deviations) == total || throw(DimensionMismatch(string(
        "deviations must have ", total, " entries for this design, got ",
        length(deviations))))
    out = fill(NaN, length(laplace.objective.subject_objectives), length(theta))
    for U in eachindex(units.members)
        blocks = units.blocks[U]
        for (m, i) in enumerate(units.members[U])
            shifted = copy(theta)
            for l in eachindex(spec.levels)
                l < from_level && continue
                level = spec.levels[l]
                k = nrandomeffects(level)
                (k == 0 || nlatent(level) == 0) && continue
                offset = units.offsets[U][m][l]
                b = findfirst(blk -> blk.level == l && blk.offset == offset, blocks)
                b === nothing && continue
                s = starts[U][b]
                for p in 1:k
                    shifted[level.re_index[p]] += deviations[s + p]
                end
            end
            out[i, :] = shifted
        end
    end
    return out
end

"""The parameters a saturation check reads, for the wrapped objective."""
_ctsem_params(o::CTSEMLaplaceObjective) = _ctsem_params(o.objective)
