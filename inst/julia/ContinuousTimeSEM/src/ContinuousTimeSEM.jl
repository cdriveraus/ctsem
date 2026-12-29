"""
    ContinuousTimeSEM

Continuous-time structural equation modeling utilities in Julia, with helpers
for integration from R.
"""
module ContinuousTimeSEM

# Imports.
#
# Deliberately narrow, and deliberately not re-exported. This module used to
# `@reexport using ComponentArrays, DataFrames, Distributions, ForwardDiff,
# LinearAlgebra, Optim, StaticArrays`, which forced all of them to load and
# dumped their names into every caller's namespace. Distributions, StaticArrays
# and Reexport had no call sites at all; DataFrames had one, as a row container
# in the R interface, and is now a test-only dependency. The closure went from
# 111 packages to 56, a fresh install from 268 MB to 124 MB, and `using
# ContinuousTimeSEM` from ~8.7 s to ~3.8 s -- paid in every R session.
#
# The first line is the exception, and nothing here uses it. It loads what the
# R bridge's Julia server loads before this module (JuliaConnectoR 1.1.6,
# main.jl: Pkg, then REPL and InteractiveUtils), so that the package image is
# compiled against the method table it will be loaded into. Without it the
# precompile workload bought nothing in any R session. LibGit2, under Pkg,
# defines `cconvert(::Type{Ptr{StrArrayStruct}}, ::Vector)`; the image reaches
# `pointer(::Vector)` through the abstract instances inference makes at the
# engine's function barriers (a workspace from an untyped cache, a boxed
# capture); and loaded into a session that already had LibGit2, 4787 of the
# image's compiled methods failed verification through that one edge and were
# compiled again on first use -- 20 s of the workload's own calls, against
# 0.06 s in a bare session. It costs nothing in R, where these are loaded
# already, about 0.3 s in a bare Julia session, and no download: all three are
# standard libraries. test-julia-precompile.R fails if a first fit through
# the bridge starts compiling again.
import Pkg, REPL, InteractiveUtils
using ComponentArrays, ForwardDiff, LinearAlgebra, SpecialFunctions, Statistics

export hello
"""
    hello()

Print a short message and return `nothing`.

This is a lightweight smoke-test helper for checking that the Julia module is
loaded correctly from R.
"""
function hello()
    println("Hello from Julia")
    return nothing
end

export scalar_square
"""
    scalar_square(x)

Return `x^2`.

This small helper is useful as a scalar round-trip test when calling Julia from
R or other host environments.
"""
function scalar_square(x)
    return x^2
end

# Includes
# First, so that `using Printf` is in scope for every file that reports.
include("progress.jl")
# Checked from progress.jl's per-iteration hooks.
include("interrupt.jl")
include("small_linalg.jl")
include("opcounts.jl")
include("parameters.jl")
include("cov_cache.jl")
include("constrain_cor_sqrt.jl")
include("r_interface.jl")
include("transform_expr.jl")
# Socket options for the R bridge. No engine code depends on it, so it can sit
# anywhere; here it is beside the rest of the R-facing surface.
include("bridge_tuning.jl")
include("helper_functions.jl")
include("trace_jet.jl")
include("square_solve.jl")
include("real_schur.jl")
include("parameter_transforms.jl")
include("buffered_exponential.jl")
include("frechet_exponential.jl")
include("cov_zero.jl")
include("cov_expm.jl")
include("buffered_lyapunov.jl")
include("series_discretization.jl")
include("discrete_time_form.jl")
# The mixture update's settings, buffers and record, before the workspace
# and the tape hold them; its functions after the tape (mixture_update.jl).
include("mixture_types.jl")
# The buffers and record of a row run once per drawn value, likewise
# (drawn_update.jl).
include("drawn_types.jl")
include("categorical_joint_types.jl")
include("sequential_update.jl")
include("workspace_buffers.jl")
include("kalman_filters.jl")
include("ctsem_backend.jl")
include("substep_mesh.jl")
include("adjoint_primitives.jl")
include("adjoint_parameters.jl")
include("reverse_scratch.jl")
# Before adjoint_ekf.jl: the tape holds a vector of binary records, so the
# record type must exist when `CTSEMAdjointTape` is defined.
include("adjoint_binary.jl")
include("adjoint_ekf.jl")
include("mixture_update.jl")
include("drawn_update.jl")
include("hybrid_filter.jl")
include("tangent_primitives.jl")
include("tangent_update.jl")
include("tangent_kernels.jl")
include("tangent_series.jl")
include("tangent_hybrid.jl")
include("tangent_categorical.jl")
include("tangent_sweep.jl")
include("tangent_rows.jl")
include("tangent_scores.jl")
include("tangent_hessian.jl")
include("adjoint.jl")
include("summary_matrices.jl")
include("kalman_trace.jl")
include("laplace.jl")
include("hybrid_joint.jl")
# After hybrid_joint.jl, whose cross curvature it fills.
include("tangent_laplace.jl")
include("soft_quadrature_adjoint.jl")
include("laplace_blocksum.jl")
include("laplace_blocksoft.jl")
include("laplace_sequential.jl")
# After kalman_trace.jl and laplace.jl: it reads the filter trace on one route
# and the unit curvature on the other.
include("effect_information.jl")
# The coreset selection the optimiser, SMC and the importance sampler share.
include("coreset_select.jl")
# What an evaluation costs, as every pricer reads it.
include("cost_model.jl")
# After laplace.jl: the batch subsets both the marginal and the laplace objective.
include("optimiser.jl")
include("quadrature.jl")
include("point_sets.jl")
# After quadrature.jl: the continuation places its fixed rules with the leaf
# rule and the Gauss-Hermite grids defined there, and drives them with
# `ctsem_optimize` from ctsem_backend.jl and optimiser.jl.
include("laplace_continuation.jl")
# After laplace_continuation.jl: the placed objective is built from a
# continuation and keeps its frozen rules.
include("laplace_placed.jl")
# The variational objective, on the Laplace objective's units.
include("variational.jl")
# Readers of its objective per unit (leave-one-out).
include("variational_readers.jl")
# After quadrature.jl: the binary measurement update integrates the
# observation with the Gauss-Hermite rule defined there.
include("binary_measurement.jl")
include("wiener_measurement.jl")
# A manifest's mixture components, over the kinds those two define.
include("component_mixture.jl")
include("categorical_joint_row.jl")
# After binary_measurement.jl and kalman_trace.jl: the predictive distribution
# function of a non-Gaussian observation, taken in the update for the trace.
include("item_pit.jl")
# After binary_measurement.jl: the conditional observation model it defines --
# the log likelihood of one observation at a *known* linear predictor -- is
# exactly what a sampled state supplies, so the state path evaluates the same
# kernels the filter integrates.
include("state_sampling.jl")
include("particle_filter.jl")
# After particle_filter.jl, which brings in Random for the effect draws.
include("laplace_loo.jl")
# The coreset entry points for importance sampling; after laplace.jl, which
# holds `CTSEMCoreset` and the evaluation that takes it.
include("laplace_coreset.jl")
# After laplace_coreset.jl: the importance sampler's coreset evaluates through it.
include("coreset_sampler.jl")
# After laplace_sequential.jl (record truncation) and laplace.jl (the dual mode
# and the member likelihood); nothing on a fitting path calls it.
include("row_scores.jl")
# The sequential predictions of a Laplace fit by importance sampling over the
# random effects: the exact predictive, for misfit tests that need it.
include("laplace_mixture.jl")
include("sample_density.jl")
include("sample_nuts.jl")
include("sample_adapt.jl")
include("sample_run.jl")
include("parallel_points.jl")
include("sample_smc.jl")
include("sample_surrogate.jl")
include("dais.jl")
# After laplace.jl and particle_filter.jl (which brings in Random): SAEM samples
# each unit's random effects over the Laplace route's units and curvature, and
# runs as a phase of `ctsem_optimize` before L-BFGS.
include("saem.jl")
# After saem.jl and sample_run.jl: the joint sampled through a learnt map, on the
# chains, the stopping rule and the hybrid's reporting above it.
include("sample_map.jl")
# Its units' common scale and the members' summaries as functions of theta.
include("sample_map_units.jl")
include("sample_map_cells.jl")
# Its chains on a coreset of the units, where the parameters are all it samples.
include("sample_map_coreset.jl")
# Tempered SMC on the joint target, through the map's refits.
include("sample_smc_joint.jl")
# A climb of a fit's objective from where the sampler's chains are centred
# (`ctsem_map_centre`), for R's check for a higher maximum.
include("higher_maximum.jl")

# Last, because it exercises everything above it.
include("precompile_workload.jl")


# The operation counters in opcounts.jl increment during the precompile
# workload, and a `Ref` inside a `const` keeps whatever value it had when the
# package image was written. Zero them so a session starts counting from its
# own first evaluation, not from the workload's -- and the other diagnostic
# counters the workload moves the same way: the covariance- and expm-cache
# counts, the seeded-assembly refusal code and the Laplace gradient fallbacks.
# The OpenBLAS count is read here for the same reason: it belongs to this
# session, not to the process that wrote the image, and LinearAlgebra's own
# `__init__` has set it by now.
function __init__()
    ctsem_reset_opcounts!()
    ctsem_cov_cache_reset_counts()
    ctsem_cov_expm_reset_counts()
    ctsem_laplace_diag_reset!()
    _CTSEM_LAPLACE_FALLBACKS[] = 0
    _CTSEM_BLAS_START[] = LinearAlgebra.BLAS.get_num_threads()
    return nothing
end

end # module ContinuousTimeSEM
