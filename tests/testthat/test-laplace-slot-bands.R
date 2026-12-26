# The parallel width must not change the answer, and must not leak between
# routes.
#
# The Laplace path divides work on two nested axes -- units, and the members
# inside one unit -- and every task needs an adjoint workspace of its own.
# Those come from `laplace.workspaces`, indexed by a slot. A task holds a
# contiguous *band* of slots and lends disjoint sub-bands to anything it
# spawns, so two live tasks can never name the same one.
#
# Two things went wrong before that band was ambient rather than computed, and
# this file exists for both.
#
# The width leaked between routes. Slots were derived from the global chunk
# count, which the fit tuner *pins* for the rest of the session, so a fit
# followed by a quadrature asked for slots the quadrature route had
# never budgeted. Nothing in the suite caught it, because the quadrature tests
# fit on one core and so never set a width above one.
#
# And the width changed the answer. A missing band at one call site left a
# whole phase serial; a shared local in a closure had two tasks writing one
# variable. Neither errored -- the first was merely slow, the second surfaced
# once as a `BoundsError` inside a spawned task, which the objective wrapper
# turns into a large finite penalty, so the optimiser sees a bad point rather
# than a bug. The assertion that catches both is that the gradient is the same
# serially and in parallel: the pool partitions members, so each worker's
# columns are summed in the same order whatever the width.

.band_model <- function() {
  m <- suppressWarnings(suppressMessages(ctModel(
    type = "ct", manifestNames = c("Y1", "Y2"), latentNames = c("eta1", "eta2"),
    LAMBDA = diag(2), T0MEANS = matrix(paste0("t0_", 1:2), 2, 1),
    T0VAR = diag(2), MANIFESTMEANS = matrix(paste0("mm_", 1:2), 2, 1),
    MANIFESTVAR = "diag", DRIFT = "auto", CINT = matrix(0, 2, 1),
    DIFFUSION = "auto", id = c("subject", "grp"), time = "time",
    tipredDefault = FALSE)))
  m$pars$indvarying <- ifelse(m$pars$matrix == "MANIFESTMEANS", TRUE,
    ifelse(m$pars$matrix == "T0MEANS", "subject", FALSE))
  m
}

.band_data <- function(ngroup = 3L, nperson = 12L) {
  set.seed(4)
  d <- expand.grid(time = c(0, .2, .45, .7), person = seq_len(nperson),
    grp = seq_len(ngroup))
  d <- d[order(d$grp, d$person, d$time), ]
  d$subject <- paste0(d$grp, "_", d$person)
  d$Y1 <- rnorm(nrow(d))
  d$Y2 <- rnorm(nrow(d))
  d
}

test_that("the parallel width does not change the objective or its gradient", {
  skip_without_julia()
  # A session is only as wide as the call that started it, and this needs four
  # threads: at two, units split two ways and the members inside a unit never
  # run in parallel, so the nested axis would go untested and still pass. So
  # the fit restarts a narrower session rather than running at what it finds.
  fit <- withr::with_options(list(ctsem.julia.restart = TRUE),
    suppressWarnings(suppressMessages(ctFit(.band_data(), .band_model(),
      backend = "julia", intoverpop = "laplace", cores = 4, verbose = 0,
      optimcontrol = list(estonly = TRUE, maxiter = 3)))))
  expect_gte(as.integer(ctsem:::.ctJuliaEval("Threads.nthreads()")), 4L)

  at <- as.numeric(fit$estimate$raw)
  lpg <- ctsem:::.ctBackendLpgFunc(fit, gradient = TRUE)
  set_width <- function(n) JuliaConnectoR::juliaCall(
    "ContinuousTimeSEM.ctsem_set_max_chunks!", as.integer(n))
  original <- as.integer(JuliaConnectoR::juliaEval(
    "ContinuousTimeSEM.ctsem_max_chunks().max_chunks"))
  on.exit(set_width(original), add = TRUE)

  set_width(1L)
  serial <- lpg(at)
  set_width(4L)
  wide <- lpg(at)

  # Tight, and not `tolerance = 1e-6`. A difference at this size is a slot
  # collision or a shared local, not rounding -- see the header. The members a
  # worker owns are summed in their own order, so the last bit can move where
  # the partition does, and no more than that.
  expect_equal(as.numeric(wide), as.numeric(serial), tolerance = 1e-12)
  expect_equal(as.numeric(attr(wide, "gradient")),
    as.numeric(attr(serial, "gradient")), tolerance = 1e-10)
  expect_true(all(is.finite(attr(serial, "gradient"))))
})

test_that("a fit's pool width leaves the other routes working", {
  skip_without_julia()
  fit <- suppressWarnings(suppressMessages(ctFit(.band_data(), .band_model(),
    backend = "julia", intoverpop = "laplace", cores = 4, verbose = 0,
    optimcontrol = list(estonly = TRUE, maxiter = 3))))
  expect_true(is.finite(as.numeric(fit$estimate$loglik)))

  # The quadrature route claims its own band out of the pool the fit sized,
  # rather than inheriting a count it never budgeted for. Before the pool this
  # either indexed past the workspace vector or took a slot another chunk was
  # using.
  chk <- .ctLaplaceQuadratureGap(fit, nodes = 3L, correction = FALSE)
  expect_true(all(is.finite(unlist(chk[vapply(chk, is.numeric, logical(1))]))))
})

# A region that starts while every slot is busy runs alone, and slots handed
# back while it runs join it before its next item (`_laplace_pull!`). Taking
# slots only at its start, the refined fit's last few units ran their points
# on one thread each while the rest of the pool waited.
test_that("slots that come free join a region already running", {
  skip_without_julia()
  skip_if(as.integer(ctsem:::.ctJuliaEval("Threads.nthreads()")) < 4L,
    "needs a session of four threads, which the first test starts")
  spec <- suppressMessages(ctFit(.band_data(), .band_model(), backend = "julia",
    intoverpop = "laplace", fit = FALSE, cores = 4))
  obj <- ctsem:::.ctJuliaObjective(spec, layer = TRUE)
  r <- ctsem:::.ctJuliaGet(ctsem:::.ctJuliaEval(paste(
    "o -> ContinuousTimeSEM._ctsem_with_max_chunks(4) do",
    "  C = ContinuousTimeSEM",
    "  C._laplace_ensure_pool!(o)",
    "  held = Int[]",
    "  while true",
    "    s = C._laplace_slot_try_acquire()",
    "    s === nothing && break",
    "    push!(held, s)",
    "  end",
    "  started = Threads.Atomic{Bool}(false)",
    "  giver = Threads.@spawn begin",
    "    while !started[]; yield(); end",
    "    sleep(0.05)",
    "    foreach(C._laplace_slot_release, held)",
    "  end",
    "  slots = fill(0, 40)",
    "  ok = C._laplace_parallel(o, 1:40) do i",
    "    started[] = true",
    "    slots[i] = C._laplace_slot()",
    "    sleep(0.01)",
    "    true",
    "  end",
    "  wait(giver)",
    "  (ok = ok, held = length(held), slots = length(unique(slots)),",
    "   done = all(>(0), slots), free = length(C._LAPLACE_FREE))",
    "end", sep = "\n"))(obj))
  expect_true(isTRUE(r$ok))
  expect_true(isTRUE(r$done))
  expect_equal(r$held, 3)
  # The region's own slot and the three handed back.
  expect_equal(r$slots, 4)
  # Every helper handed its slot back once the items ran out.
  expect_equal(r$free, r$held)
})

# A member under nested blocks takes its trace terms over its whole chain of
# blocks in one factor (`_laplace_member_chain_trace!`): here a person's four
# intercepts and their study's four drift effects, one jet a person, where the
# block-by-block assembly took four.
test_that("a nested unit's trace terms take each person's chain at once", {
  skip_without_julia()
  withr::local_options(ctsem.laplace.hybrid = FALSE)
  spec <- suppressMessages(ctFit(.nested_panel_data(2, 6, 8),
    .nested_panel_model("intercepts"), backend = "julia", intoverpop = "laplace",
    fit = FALSE, cores = 1))
  obj <- ctsem:::.ctJuliaObjective(spec, layer = TRUE)
  x <- rep(0, ctsem:::.ctBackendNpar(spec))
  for (lv in spec$laplace$levels) x[lv$sd_index[lv$sd_index > 0]] <- -1
  r <- ctsem:::.ctJuliaGet(ctsem:::.ctJuliaEval(paste(
    "(o, x) -> ContinuousTimeSEM._ctsem_with_max_chunks(1) do",
    "  C = ContinuousTimeSEM",
    "  C.ctsem_laplace_evaluate(o, x; gradient = false)",
    "  C.ctsem_reset_opcounts!()",
    "  r = C.ctsem_laplace_evaluate(o, x; gradient = true)",
    "  jets = C.ctsem_opcounts().sweep_jet",
    "  f = C._laplace_subject_gradients_forward(o, x)",
    "  theta = C._laplace_extend(o, collect(Float64, x))",
    "  Ls = C._laplace_popchols(theta, o.spec)",
    "  lam = map(eachindex(o.units.members)) do U",
    "    M = C._laplace_copy_blockmatrix(C._laplace_unit_curvature(o, U, theta, Ls, o.modes[U]))",
    "    blocks = o.units.blocks[U]",
    "    C._soft_smallest_eigenpair(M, blocks, C._soft_shifted_factor(M, blocks, 0.0)).lambda",
    "  end",
    "  (g = r.gradient, ref = vec(sum(f.scores; dims = 1)), jets = jets,",
    "   members = sum(length, o.units.members), units = length(o.units.members),",
    "   hard = all(>=(o.soft_blend_hi), lam))",
    "end", sep = "\n"))(obj, ctsem:::.ctJuliaNumericVector(x)))
  expect_equal(r$units, 2)
  # Every unit above the soft-direction quadrature's band, so the plain
  # assembly runs.
  expect_true(isTRUE(r$hard))
  expect_equal(as.numeric(r$g), as.numeric(r$ref), tolerance = 1e-8)
  expect_equal(r$jets, r$members)
})

# A nested unit's leaves integrate their own soft directions
# (`_laplace_block_soft_term`): each person's soft rule on the person's lifted
# problem, the study free, and the whole unit's rule blended in as the study's
# own curvature, its Schur complement, turns soft. These Gaussian persons are never soft below
# the band's usual top (their curvature is the prior's and more), so the top is
# raised to 3 here, which puts every person's rule and the study's blend to
# work; the gradient is checked against forward mode over the term.
test_that("a nested unit's leaves integrate their own soft directions", {
  skip_without_julia()
  withr::local_options(ctsem.laplace.hybrid = FALSE)
  spec <- suppressMessages(ctFit(.nested_panel_data(3, 8, 4),
    .nested_panel_model("drift"), backend = "julia", intoverpop = "laplace",
    fit = FALSE, cores = 1))
  obj <- ctsem:::.ctJuliaObjective(spec, layer = TRUE)
  x <- rep(0, ctsem:::.ctBackendNpar(spec))
  for (lv in spec$laplace$levels) x[lv$sd_index[lv$sd_index > 0]] <- 1.5
  set.seed(1)
  x <- x + rnorm(length(x), 0, 0.5)
  r <- ctsem:::.ctJuliaGet(ctsem:::.ctJuliaEval(paste(
    "(o, x) -> begin",
    "  C = ContinuousTimeSEM",
    "  top = o.soft_blend_hi",
    "  o.soft_blend_hi = 3.0",
    "  try",
    "    theta = C._laplace_extend(o, collect(Float64, x))",
    "    g = C.ctsem_laplace_evaluate(o, x; gradient = true)",
    "    its = copy(o.inner_iterations); closing = copy(o.inner_gradient)",
    "    ended = count(o.inner_converged)",
    "    kept = sum(length, o.alt_modes; init = 0) + sum(length, o.block_modes; init = 0)",
    "    Ls = C._laplace_popchols(theta, o.spec)",
    "    soft = 0; w = Float64[]",
    "    for U in eachindex(o.units.members)",
    "      M = C._laplace_copy_blockmatrix(C._laplace_unit_curvature(o, U, theta, Ls, o.modes[U]))",
    "      blocks = o.units.blocks[U]; leaves = C._laplace_leaves(blocks)",
    "      rs = C._laplace_block_rest(M, blocks, leaves)",
    "      einv = Ref{Union{Nothing,Matrix{Float64}}}(nothing)",
    "      for b in leaves",
    "        st = C._laplace_ancestry(blocks, b)",
    "        lc = C._laplace_leaf_lifted_curvature(M, blocks, b, rs, st, einv)",
    "        C._laplace_leaf_lifted_gate(lc.C, st, o.soft_blend_hi) && (soft += 1)",
    "      end",
    "      push!(w, C._laplace_smoothstep_weight(C._laplace_rest_lowest(M, blocks, leaves).lambda,",
    "        o.soft_blend_lo, o.soft_blend_hi))",
    "    end",
    "    nested = C.ctsem_laplace_evaluate(o, x; gradient = true, nested_gradient = true)",
    "    again = C.ctsem_laplace_evaluate(o, x; gradient = true)",
    "    was = C.ctsem_set_block_soft!(false)",
    "    whole = try C.ctsem_laplace_evaluate(o, x; gradient = false).value finally",
    "      C.ctsem_set_block_soft!(was) end",
    "    (g = g.gradient, value = g.value, nested = nested.gradient, soft = soft, w = w,",
    "     whole = whole, again = again.gradient, its = its, closing = closing, kept = kept,",
    "     ended = ended)",
    "  finally",
    "    o.soft_blend_hi = top",
    "  end",
    "end", sep = "\n"))(obj, ctsem:::.ctJuliaNumericVector(x)))
  # Exercised: soft persons, and the study's blend between its ends.
  expect_gt(r$soft, 0)
  expect_true(any(r$w > 0 & r$w < 1))
  # On GitHub the hand-coded gradient was once 7e-5 from forward mode
  # (juliaFit 1a149f3b, every entry), and on no machine since: not on two dev
  # boxes in fresh sessions or late in a shard's, at 8,000 points beside this
  # one, with the session's free memory filled with NaN, or on 300 fresh
  # objectives at four threads on four cores (CT-SEM
  # scripts/gpu-laplace-units-assessment-2026-12, slot_bands_*). So a failure
  # says what the next reader needs: whether a second evaluation agrees with
  # the first, and how the units' mode searches ended.
  expect_equal(as.numeric(r$g), as.numeric(r$nested), tolerance = 1e-7,
    info = sprintf(paste("a second hand-coded gradient is %.3g from the first and",
      "%.3g from forward mode; the units' searches took %s iterations, %d of them",
      "ending at a maximum, and closed at gradients of %s, keeping %d other maxima;",
      "weights %s"),
      max(abs(r$again - r$g)), max(abs(r$again - r$nested)),
      paste(r$its, collapse = "/"), as.integer(r$ended),
      paste(signif(r$closing, 2), collapse = "/"), as.integer(r$kept),
      paste(signif(r$w, 3), collapse = "/")))
  # The whole unit's rule is the oracle switch's, and another integral.
  expect_gt(abs(r$value - r$whole), 1e-3)
})

# A leaf's soft direction moves the rest of its unit with it where few persons
# fix the rest: two persons a study, each with their own noise under the
# study's, as a couple's few interactions, where a person's smallest eigenvalue
# with the study free is about 0.8 of that given it. Each person's rule
# integrates its direction on its lifted problem, the study free
# (`_laplace_leaf_lifted`). Checked: the lifted curvature against the dense
# curvature's Schur complement, the problem's maximum and curvature at the
# unit's, the weight against a dense reading of the rest's eigenvalue and the
# eigenvalue's slope against central differences along a random curvature
# perturbation, and the objective's gradient against forward mode.
test_that("a nested unit's soft leaf integrates its direction with the rest free", {
  skip_without_julia()
  withr::local_options(ctsem.laplace.hybrid = FALSE)
  m <- .nested_panel_model("drift")
  free <- is.na(m$pars$value)
  m$pars$indvarying <- ifelse(m$pars$matrix == "DIFFUSION" & m$pars$row == m$pars$col &
    free, "id,study", FALSE)
  spec <- suppressMessages(ctFit(.nested_panel_data(3, 2, 8), m, backend = "julia",
    intoverpop = "laplace", fit = FALSE, cores = 1))
  obj <- ctsem:::.ctJuliaObjective(spec, layer = TRUE)
  set.seed(1)
  x <- rnorm(ctsem:::.ctBackendNpar(spec), 0, 0.3)
  sds <- c(id = 1, study = 2)
  for (lv in spec$laplace$levels) {
    i <- lv$sd_index[lv$sd_index > 0]
    x[i] <- sds[[lv$name]] + rnorm(length(i), 0, 0.1)
  }
  r <- ctsem:::.ctJuliaGet(ctsem:::.ctJuliaEval(paste(
    "(o, x) -> begin",
    "  C = ContinuousTimeSEM",
    "  top = o.soft_blend_hi",
    "  o.soft_blend_hi = 5.0",
    "  try",
    "    lo, hi = o.soft_blend_lo, o.soft_blend_hi",
    "    theta = C._laplace_extend(o, collect(Float64, x))",
    "    g = C.ctsem_laplace_evaluate(o, x; gradient = true)",
    "    Ls = C._laplace_popchols(theta, o.spec)",
    "    aws = C._laplace_workspace!(o, Float64, length(theta))",
    "    soft = 0; ratio = Float64[]; cerr = 0.0; merr = 0.0; gerr = 0.0",
    "    w = Float64[]; dense = Float64[]; slope = Float64[]; diff = Float64[]",
    "    rng = C.Random.Xoshiro(2)",
    "    for U in eachindex(o.units.members)",
    "      u = collect(Float64, o.modes[U])",
    "      M = C._laplace_copy_blockmatrix(C._laplace_unit_curvature(o, U, theta, Ls, u))",
    "      blocks = o.units.blocks[U]; leaves = C._laplace_leaves(blocks)",
    "      rest = C._laplace_rest_lowest(M, blocks, leaves)",
    "      push!(w, C._laplace_smoothstep_weight(rest.lambda, lo, hi))",
    "      d = sum(b.size for b in blocks)",
    "      A = C._laplace_block_dense(M, blocks, d); A = (A .+ A') ./ 2",
    "      Ai = inv(A)",
    "      rs = C._laplace_block_rest(M, blocks, leaves)",
    "      einv = Ref{Union{Nothing,Matrix{Float64}}}(nothing)",
    "      inleaf = falses(d)",
    "      for b in leaves",
    "        ib = blocks[b].offset .+ (1:blocks[b].size)",
    "        inleaf[ib] .= true",
    "        st = C._laplace_ancestry(blocks, b)",
    "        lc = C._laplace_leaf_lifted_curvature(M, blocks, b, rs, st, einv)",
    "        J = st.idx",
    "        Cd = inv(Ai[J, J]); Cd = (Cd .+ Cd') ./ 2",
    "        cerr = max(cerr, maximum(abs.(lc.C .- Cd)) / maximum(abs.(Cd)))",
    "        lam = C.eigmin(C.Symmetric(A[ib, ib]))",
    "        kap = 1 / C.eigmax(C.Symmetric((Ai[ib, ib] .+ Ai[ib, ib]') ./ 2))",
    "        push!(ratio, kap / lam)",
    "        C._laplace_leaf_lifted_gate(lc.C, st, hi) || continue",
    "        soft += 1",
    "        lr = C._laplace_leaf_lifted(o, U, theta, Ls, aws, u, st, lc.C)",
    "        Md = C._laplace_block_dense(lr.M, st.sub, length(J))",
    "        merr = max(merr, maximum(abs.(Md .- Cd)) / maximum(abs.(Md)))",
    "        gerr = max(gerr, maximum(abs.(lr.cl.objf(lr.q).gradient)))",
    "      end",
    "      R = findall(.!inleaf); Lf = findall(inleaf)",
    "      E = A[R, R] .- A[R, Lf] * (A[Lf, Lf] \\ A[Lf, R])",
    "      push!(dense, C._laplace_smoothstep_weight(C.eigmin(C.Symmetric((E .+ E') ./ 2)),",
    "        lo, hi))",
    "      # The rest's eigenvalue's slope against central differences along a",
    "      # random perturbation.",
    "      P = C._laplace_copy_blockmatrix(M)",
    "      for b in eachindex(blocks)",
    "        Q = randn(rng, size(P.diag[b])); P.diag[b] .= (Q .+ Q') ./ 2",
    "        for t in eachindex(P.coupling[b])",
    "          P.coupling[b][t] .= randn(rng, size(P.coupling[b][t]))",
    "        end",
    "      end",
    "      dA = C._laplace_block_dense(P, blocks, d); dA = (dA .+ dA') ./ 2",
    "      push!(slope, rest.v' * dA * rest.v)",
    "      h = 1e-6",
    "      shifted(sg) = begin",
    "        S = C._laplace_copy_blockmatrix(M)",
    "        for b in eachindex(blocks)",
    "          S.diag[b] .+= sg * h .* P.diag[b]",
    "          for t in eachindex(S.coupling[b])",
    "            S.coupling[b][t] .+= sg * h .* P.coupling[b][t]",
    "          end",
    "        end",
    "        C._laplace_rest_lowest(S, blocks, leaves).lambda",
    "      end",
    "      push!(diff, (shifted(1) - shifted(-1)) / (2h))",
    "    end",
    "    nested = C.ctsem_laplace_evaluate(o, x; gradient = true, nested_gradient = true)",
    "    was = C.ctsem_set_block_soft!(false)",
    "    whole = try C.ctsem_laplace_evaluate(o, x; gradient = false).value finally",
    "      C.ctsem_set_block_soft!(was) end",
    "    (g = g.gradient, value = g.value, nested = nested.gradient, soft = soft,",
    "     ratio = ratio, cerr = cerr, merr = merr, gerr = gerr, w = w, dense = dense,",
    "     slope = slope, diff = diff, whole = whole)",
    "  finally",
    "    o.soft_blend_hi = top",
    "  end",
    "end", sep = "\n"))(obj, ctsem:::.ctJuliaNumericVector(x)))
  # Exercised: soft persons whose rest moves with them, and the blend between
  # its ends.
  expect_gt(r$soft, 0)
  expect_true(any(r$ratio < 0.9))
  expect_true(any(r$w > 0 & r$w < 1))
  expect_lt(r$cerr, 1e-8)
  expect_lt(r$merr, 1e-8)
  expect_lt(r$gerr, 1e-5)
  expect_equal(as.numeric(r$w), as.numeric(r$dense), tolerance = 1e-8)
  expect_equal(as.numeric(r$slope), as.numeric(r$diff), tolerance = 1e-5)
  expect_equal(as.numeric(r$g), as.numeric(r$nested), tolerance = 1e-7)
  expect_gt(abs(r$value - r$whole), 1e-3)
})

# The rest of a unit enters a leaf's lifted problem as a quadratic, which can
# curve upward: two persons a study, one with noise 50 times the other's, and
# the study's noise held far above the quiet person's, where that person's
# likelihood is convex in it. A node's step then gained along the quadratic
# without bound, up to 9e8 nats on a couples' model. The ancestors' prior and
# the quadratic together are floored as the nodes' curvature is
# (`_laplace_lifted_floored`). Checked: the floor binds on one eigenvalue and
# leaves another where the correction is not zero, nothing lies under it, and
# the gradient agrees with forward mode.
test_that("a nested unit's stand-in quadratic for a leaf's rest is floored", {
  skip_without_julia()
  withr::local_options(ctsem.laplace.hybrid = FALSE)
  m <- .nested_panel_model("drift")
  noise <- m$pars$matrix == "DIFFUSION" & m$pars$row == m$pars$col & is.na(m$pars$value)
  m$pars$indvarying <- ifelse(noise, ifelse(m$pars$row == 1, "id,study", "study"), FALSE)
  nt <- 14
  d <- .nested_panel_data(3, 2, nt)
  persons <- unique(d$id)
  for (k in seq_along(persons)) {
    set.seed(100 + k)
    i <- which(d$id == persons[k])
    d$Y1[i] <- rnorm(nt, 0, if (k %% 2 == 1) 25 else 0.5)
    d$Y2[i] <- rnorm(nt, 0, if (k %% 2 == 1) 5 else 0.5)
  }
  spec <- suppressMessages(ctFit(d, m, backend = "julia", intoverpop = "laplace",
    fit = FALSE, cores = 1))
  obj <- ctsem:::.ctJuliaObjective(spec, layer = TRUE)
  set.seed(2)
  x <- rnorm(ctsem:::.ctBackendNpar(spec), 0, 0.1)
  sds <- c(id = -0.2, study = 1.5)
  for (lv in spec$laplace$levels) x[lv$sd_index[lv$sd_index > 0]] <- sds[[lv$name]]
  r <- ctsem:::.ctJuliaGet(ctsem:::.ctJuliaEval(paste(
    "(o, x) -> begin",
    "  C = ContinuousTimeSEM",
    "  top = o.soft_blend_hi",
    "  o.soft_blend_hi = 5.0",
    "  try",
    "    theta = C._laplace_extend(o, collect(Float64, x))",
    "    g = C.ctsem_laplace_evaluate(o, x; gradient = true)",
    "    Ls = C._laplace_popchols(theta, o.spec)",
    "    aws = C._laplace_workspace!(o, Float64, length(theta))",
    "    floored = 0; S = 0.0; raw = Float64[]; kept = Float64[]",
    "    for U in eachindex(o.units.members)",
    "      u = collect(Float64, o.modes[U])",
    "      M = C._laplace_copy_blockmatrix(C._laplace_unit_curvature(o, U, theta, Ls, u))",
    "      blocks = o.units.blocks[U]; leaves = C._laplace_leaves(blocks)",
    "      rs = C._laplace_block_rest(M, blocks, leaves)",
    "      einv = Ref{Union{Nothing,Matrix{Float64}}}(nothing)",
    "      for b in leaves",
    "        st = C._laplace_ancestry(blocks, b)",
    "        lc = C._laplace_leaf_lifted_curvature(M, blocks, b, rs, st, einv)",
    "        C._laplace_leaf_lifted_gate(lc.C, st, o.soft_blend_hi) || continue",
    "        lr = C._laplace_leaf_lifted(o, U, theta, Ls, aws, u, st, lc.C)",
    "        lr.floored || continue",
    "        floored += 1; S = max(S, abs(lr.S))",
    "        append!(raw, 1 .+ C._ctsem_symeig(Matrix(C._dense_sym(lr.P0))).values)",
    "        append!(kept, 1 .+ C._ctsem_symeig(Matrix(C._dense_sym(lr.P))).values)",
    "      end",
    "    end",
    "    nested = C.ctsem_laplace_evaluate(o, x; gradient = true, nested_gradient = true)",
    "    (g = g.gradient, nested = nested.gradient, floored = floored, S = S, raw = raw,",
    "     kept = kept, floor = C._LAPLACE_SOFT_NODE_CURVATURE_FLOOR)",
    "  finally",
    "    o.soft_blend_hi = top",
    "  end",
    "end", sep = "\n"))(obj, ctsem:::.ctJuliaNumericVector(x)))
  # Exercised: upward-curving quadratics, with an eigenvalue above the floor
  # beside them, on corrections that count.
  expect_gt(r$floored, 0)
  expect_lt(min(r$raw), -1)
  expect_gt(max(r$raw), 1)
  expect_gt(r$S, 1e-3)
  expect_gt(min(r$kept), r$floor - 1e-8)
  expect_equal(as.numeric(r$g), as.numeric(r$nested), tolerance = 1e-7)
})

# A nested unit whose curvature does not factor at its mode floors the pivots
# of its block elimination (`_laplace_pivot_floor_term`) rather than taking the
# whole unit's rule densely, which on the affect pilot's study units took hours
# an evaluation. Here each person's drift varies freely, the gaps are 10 to 30
# time units and the mean drift is positive, and the search is stopped after one
# step, where the study's curvature is indefinite. Left to finish, a search
# finds the mode on one machine and fails on another, by rounding. Checked:
# the route is taken there and its value and gradient are finite; the
# elimination's adjoint against its own dual on the unit's block pattern, and
# against the Cholesky logdet and selected inverse where no pivot is floored;
# the term's gradient against differences at a converged mode, and at fixed
# coordinates where the curvature is indefinite.
test_that("a nested unit whose curvature does not factor floors its pivots", {
  skip_without_julia()
  m <- .nested_panel_model("drift")
  m$pars$transform[m$pars$matrix == "DRIFT" & m$pars$row == m$pars$col] <- "param"
  d <- .nested_panel_data(1, 40, 6)
  d$time <- d$time * 20
  spec <- suppressMessages(ctFit(d, m, backend = "julia", intoverpop = "laplace",
    fit = FALSE, cores = 1))
  obj <- ctsem:::.ctJuliaObjective(spec, layer = TRUE)
  np <- ctsem:::.ctBackendNpar(spec)
  pt <- spec$parameter_table
  diagp <- unique(pt$parnumber[pt$matrix == "DRIFT" & pt$row == pt$col &
    !is.na(pt$parnumber)])
  sdi <- unlist(lapply(spec$laplace$levels, function(lv) lv$sd_index[lv$sd_index > 0]))
  good <- bad <- rep(0, np)
  good[sdi] <- bad[sdi] <- 1
  good[diagp] <- 0.3
  bad[diagp] <- 0.6
  r <- ctsem:::.ctJuliaGet(ctsem:::.ctJuliaEval(paste(
    "(o, good, bad) -> begin",
    "  C = ContinuousTimeSEM",
    "  good = collect(Float64, good); bad = collect(Float64, bad)",
    "  U = 1; blocks = o.units.blocks[U]",
    "  aws = C._laplace_workspace!(o, Float64, length(good))",
    "  dif(f, v, h) = [(f(setindex!(copy(v), v[i] + h, i)) - f(setindex!(copy(v), v[i] - h, i))) /",
    "    (2h) for i in eachindex(v)]",
    "  # The route, where the curvature does not factor.",
    "  budget = o.inner_maxiter; o.inner_maxiter = 1",
    "  foreach(u -> fill!(u, 0.0), o.modes)",
    "  ev = C.ctsem_laplace_evaluate(o, bad; gradient = true)",
    "  o.inner_maxiter = budget",
    "  repaired = count(o.mode_repaired)",
    "  theta = C._laplace_extend(o, bad); Ls = C._laplace_popchols(theta, o.spec)",
    "  inner = C._laplace_unit_objective_gradient(o, U, theta, Ls, o.modes[U], aws)",
    "  F = C._laplace_pivot_floor_elimination(C._laplace_unit_curvature(o, U, theta, Ls,",
    "    o.modes[U]), blocks)",
    "  floored = sum(count(<(C._laplace_soft_node_curvature_floor_top()), p.mu) for p in F.pivots)",
    "  route = ev.unit_loglik[U] - (inner.value - F.logdet / 2)",
    "  # The elimination's adjoint, on the unit's pattern with random entries.",
    "  rng = C.Random.Xoshiro(7)",
    "  function randm(shift, scale)",
    "    A = C.CTSEMBlockMatrix(Float64, blocks)",
    "    for D in A.diag; R = randn(rng, size(D)); D .= (R .+ R') ./ 2; for i in axes(D, 1); D[i, i] += shift; end; end",
    "    for row in A.coupling, c in row; c .= scale .* randn(rng, size(c)); end",
    "    A",
    "  end",
    "  adj = Float64[]; chol = Float64[]",
    "  for (shift, scale) in ((0.2, 0.3), (1.0, 0.2), (8.0, 0.3))",
    "    A = randm(shift, scale); E = randm(0.0, 1.0)",
    "    Fa = C._laplace_pivot_floor_elimination(A, blocks)",
    "    bar = C._laplace_pivot_floor_adjoint(Fa, blocks)",
    "    ip = sum(sum(bar.diag[b] .* E.diag[b]) +",
    "      sum((sum(bar.coupling[b][t] .* E.coupling[b][t]) for t in eachindex(E.coupling[b])); init = 0.0)",
    "      for b in eachindex(blocks))",
    "    Dl = C.ForwardDiff.Dual{Nothing,Float64,1}",
    "    dual = C.ForwardDiff.Dual{Nothing}",
    "    Ad = C.CTSEMBlockMatrix{Dl}([dual.(A.diag[b], E.diag[b]) for b in eachindex(blocks)],",
    "      [[dual.(A.coupling[b][t], E.coupling[b][t]) for t in eachindex(A.coupling[b])]",
    "        for b in eachindex(blocks)])",
    "    push!(adj, minimum(minimum(p.mu) for p in Fa.pivots), ip,",
    "      C.ForwardDiff.partials(C._laplace_pivot_floor_elimination(Ad, blocks).logdet)[1])",
    "    if shift > 1",
    "      ok, ld, fs, cp = C._laplace_block_factor(C._laplace_copy_blockmatrix(A), blocks)",
    "      S = C._laplace_selected_inverse(fs, cp, blocks)",
    "      push!(chol, Fa.logdet - ld, maximum(maximum(abs, bar.diag[b] .- S[1][b]) +",
    "        maximum((maximum(abs, bar.coupling[b][t] ./ 2 .- S[2][b][t])",
    "          for t in eachindex(S[2][b])); init = 0.0) for b in eachindex(blocks)))",
    "    end",
    "  end",
    "  # The term's gradient at a converged mode, the mode solved again either side.",
    "  C.ctsem_laplace_evaluate(o, good; gradient = false)",
    "  converged = all(C._laplace_converged(o, nothing))",
    "  theta = C._laplace_extend(o, good); Ls = C._laplace_popchols(theta, o.spec)",
    "  start = copy(o.modes[U])",
    "  row = zeros(length(theta))",
    "  ok = C._laplace_pivot_floor_gradient!(row, o, U, theta, Ls,",
    "    C._laplace_level_chol_derivatives(theta, o.spec))",
    "  term = function (x)",
    "    Lx = C._laplace_popchols(x, o.spec)",
    "    s = C._laplace_newton_unit_mode(o, U, x, Lx, aws, start)",
    "    s.converged || return NaN",
    "    C._laplace_pivot_floor_term(o, U, x, Lx, s.u, aws,",
    "      C._laplace_unit_objective_gradient(o, U, x, Lx, s.u, aws))",
    "  end",
    "  fd = dif(term, theta, 1e-6)",
    "  # At fixed coordinates where the curvature is indefinite: the trace passes",
    "  # with an indefinite adjoint.",
    "  z = start .+ randn(C.Random.Xoshiro(11), length(start))",
    "  Mz = C._laplace_copy_blockmatrix(C._laplace_unit_curvature(o, U, theta, Ls, z))",
    "  Fz = C._laplace_pivot_floor_elimination(Mz, blocks)",
    "  zfloored = sum(count(<(0.0), p.mu) for p in Fz.pivots)",
    "  bz = C._laplace_pivot_floor_adjoint(Fz, blocks)",
    "  Gamma = C._soft_gamma_entries(-0.5, bz.diag, [[c ./ 2 for c in r] for r in bz.coupling],",
    "    blocks)",
    "  G = C._SoftQuadratureThetaGradient(o, U, theta, Ls, C._laplace_level_chol_derivatives(theta,",
    "    o.spec), [C._laplace_level_positions(o.spec, l) for l in eachindex(o.spec.levels)], nothing)",
    "  tz = zeros(length(theta))",
    "  C._laplace_soft_quadrature_vjp!(tz, G, z, 1.0, nothing, Gamma)",
    "  fixed = function (x)",
    "    Lx = C._laplace_popchols(x, o.spec)",
    "    C._laplace_unit_objective_gradient(o, U, x, Lx, z, aws).value -",
    "      C._laplace_pivot_floor_elimination(C._laplace_unit_curvature(o, U, x, Lx, z),",
    "        blocks).logdet / 2",
    "  end",
    "  fz = dif(fixed, theta, 1e-6)",
    "  (repaired = repaired, value = ev.value, gfinite = all(isfinite, ev.gradient),",
    "   floored = floored, route = route, adj = adj, chol = chol, converged = converged,",
    "   ok = ok, g = row, fd = fd, zfloored = zfloored, tz = tz, fz = fz)",
    "end", sep = "\n"))(obj, ctsem:::.ctJuliaNumericVector(good),
      ctsem:::.ctJuliaNumericVector(bad)))
  # The route: the curvature does not factor, some pivots are floored, and the
  # unit's term is the floored elimination's.
  expect_gte(r$repaired, 1)
  expect_true(is.finite(r$value))
  expect_true(r$gfinite)
  expect_gt(r$floored, 0)
  expect_equal(r$route, 0, tolerance = 1e-9)
  # The adjoint: indefinite and floored pivots in the first two, none in the
  # third, where it is the selected inverse and the logdet Cholesky's.
  adj <- matrix(r$adj, ncol = 3, byrow = TRUE)
  expect_lt(adj[1, 1], 0)
  expect_gt(adj[3, 1], 0.3)
  expect_equal(adj[, 2], adj[, 3], tolerance = 1e-9)
  expect_equal(r$chol, c(0, 0), tolerance = 1e-9)
  # The term's gradient, through the mode's movement and with an indefinite
  # trace adjoint.
  expect_true(r$converged)
  expect_true(r$ok)
  expect_equal(as.numeric(r$g), as.numeric(r$fd), tolerance = 1e-5)
  expect_gt(r$zfloored, 0)
  expect_equal(as.numeric(r$tz), as.numeric(r$fz), tolerance = 1e-5)
  # Further out the members explode, and the unit's curvature is so large
  # that a step from the origin is about 1e-20 prior sds. A mode is called
  # found only where it was measured, and a solve that cannot move at the
  # effects' scale stops, so no probe starts from a point that is no mode and
  # no solve runs to its cap (a value took 114 s and every probe ran to the
  # cap before). A solve that fails is tried again with each limit on its
  # steps, a few iterations each.
  worse <- bad
  worse[diagp] <- 2
  s <- ctsem:::.ctJuliaGet(ctsem:::.ctJuliaEval(paste(
    "(o, x) -> begin",
    "  C = ContinuousTimeSEM",
    "  C.ctsem_reset_opcounts!()",
    "  C.ctsem_laplace_evaluate(o, collect(Float64, x); gradient = false)",
    "  oc = C.ctsem_opcounts()",
    "  (newtons = oc.probe_newtons, iterations = oc.inner_iterations,",
    "   solves = oc.inner_solves, retries = length(C._LAPLACE_RETRY_REACH),",
    "   retrycap = C._LAPLACE_RETRY_MAXITER, cap = o.inner_maxiter, converged = o.inner_converged[1],",
    "   reach = maximum(abs, o.modes[1]))",
    "end", sep = "\n"))(obj, ctsem:::.ctJuliaNumericVector(worse)))
  expect_equal(s$newtons, 0)
  expect_lte(s$solves, 1 + s$retries)
  expect_lt(s$iterations, s$cap + s$retries * s$retrycap)
  expect_true(!s$converged || s$reach < 1e3)
})
