# Network representations of a continuous time model --------------------------
#
# Network psychometrics reads a multivariate time series as two graphs: a
# *temporal* one, the directed lag-1 regression matrix, and a *contemporaneous*
# one, the partial correlations of the innovations. graphicalVAR, mlVAR and
# qgraph all draw those two.
#
# A continuous time model has both, but neither is a fixed object: both are
# functions of the interval you ask about. The temporal network is
# expm(DRIFT * dt) -- one matrix per interval, and its *shape* changes with dt,
# not only its magnitude, because a path that runs a -> b -> c needs time to
# arrive and is invisible at short dt and dominant at long dt. The
# contemporaneous network is the partial correlation structure of the
# innovation covariance accumulated over dt,
#
#     Q(dt) = int_0^dt expm(DRIFT s) DIFFUSIONcov expm(DRIFT s)' ds,
#
# which tends to the partial correlations of DIFFUSIONcov itself as dt -> 0
# (partial correlations are scale free, so the dt factor drops out) and to
# those of the asymptotic covariance as dt -> Inf. So a discrete time VAR's
# two networks are one slice through a one-parameter family, and the slice
# depends on how often that study happened to measure.
#
# That is the whole point of drawing these from a ctsem model rather than from
# a VAR fit, and it is why `dt` is the first argument after the model.
#
# Q(dt) is computed by the Van Loan block-exponential rather than the
# stationary identity asymDIFFUSIONcov - dtDRIFT asymDIFFUSIONcov dtDRIFT',
# because the block form needs no stationarity: a model with an unstable or
# singular DRIFT still has a perfectly well defined innovation covariance over
# a finite interval, and refusing to draw its contemporaneous network would
# refuse exactly the models where the picture is most wanted.

# Partial correlations of a covariance matrix -- the Gaussian graphical model
# every contemporaneous network in the literature is.
#
# A process with no noise of its own (a zero DIFFUSION row, as in the second
# order models where one latent is the derivative of another) makes the
# covariance singular. Those processes are dropped from the inversion and get
# zero edges, rather than the whole matrix failing.
.ctNetworkPcor <- function(cov){
  cov <- as.matrix(cov)
  n <- nrow(cov)
  out <- matrix(0, n, n, dimnames = dimnames(cov))
  if(n == 0) return(out)
  d <- diag(cov)
  keep <- which(is.finite(d) & d > max(c(d, 0), na.rm = TRUE) * 1e-10)
  if(length(keep) < 2) return(out)
  sub <- cov[keep, keep, drop = FALSE]
  prec <- try(solve(sub), silent = TRUE)
  if(inherits(prec, 'try-error')) return(out)
  p <- -prec / sqrt(outer(diag(prec), diag(prec)))
  diag(p) <- 0
  out[keep, keep] <- p
  out
}

# Asymptotic (stationary) within-subject covariance from DRIFT and
# DIFFUSIONcov, for the model-specification path only -- a fit reports
# asymDIFFUSIONcov directly. Returns NULL when the system is not stationary,
# because then there is nothing to return rather than a number to distrust.
.ctNetworkAsym <- function(drift, diffusioncov, continuoustime = TRUE){
  drift <- as.matrix(drift); q <- as.matrix(diffusioncov)
  n <- nrow(drift)
  if(n == 0) return(NULL)
  ev <- try(eigen(drift, only.values = TRUE)$values, silent = TRUE)
  if(inherits(ev, 'try-error')) return(NULL)
  stable <- if(continuoustime) max(Re(ev)) < 0 else max(Mod(ev)) < 1
  if(!stable) return(NULL)
  # vec(DRIFT X + X DRIFT') = (I kron DRIFT + DRIFT kron I) vec(X) in column
  # major order, so the continuous time Lyapunov equation is one linear solve.
  I <- diag(n)
  sol <- if(continuoustime){
    try(solve(kronecker(I, drift) + kronecker(drift, I), -as.vector(q)), silent = TRUE)
  } else try(solve(diag(n * n) - kronecker(drift, drift), as.vector(q)), silent = TRUE)
  if(inherits(sol, 'try-error')) return(NULL)
  x <- matrix(sol, n, n)
  x <- (x + t(x)) / 2
  if(any(!is.finite(diag(x))) || any(diag(x) < 0)) return(NULL)
  dimnames(x) <- dimnames(q)
  x
}

# Innovation (process error) covariance accumulated over an interval.
#
# Continuous time uses Van Loan's block exponential: with
# B = [[DRIFT, Q], [0, -DRIFT']] * dt, the top blocks of expm(B) give
# F11 = expm(DRIFT dt) and F12, and F12 F11' is the integral. No stationarity
# assumption, and correct for a singular DRIFT.
.ctNetworkInnovation <- function(drift, diffusioncov, dt, continuoustime = TRUE){
  drift <- as.matrix(drift); q <- as.matrix(diffusioncov)
  n <- nrow(drift)
  if(n == 0) return(q)
  if(continuoustime){
    B <- rbind(cbind(drift, q), cbind(matrix(0, n, n), -t(drift))) * dt
    E <- as.matrix(expm::expm(B))
    out <- E[1:n, n + (1:n), drop = FALSE] %*% t(E[1:n, 1:n, drop = FALSE])
  } else {
    steps <- as.integer(round(dt))
    if(steps < 1) stop(call. = FALSE,
      'A discrete time model needs dt to be a positive whole number of steps.')
    out <- matrix(0, n, n)
    ak <- diag(n)
    for(k in seq_len(steps)){
      out <- out + ak %*% q %*% t(ak)
      ak <- ak %*% drift
    }
  }
  out <- (out + t(out)) / 2
  dimnames(out) <- dimnames(q)
  out
}

# State dependence ------------------------------------------------------------
#
# A DRIFT, DIFFUSION or LAMBDA cell may be written as an expression referencing
# a latent process, and then there is no such thing as *the* network: what
# ctSummaryMatrices() reports is the system linearised at one point of the state
# space, and the graph drawn from it is that linearisation's graph. Somewhere
# else in the state space it is a different graph -- different edge weights, and
# for a strongly nonlinear model different edges present at all.
#
# The model-specification path handles this by omission: a cell whose label is an
# expression rather than a parameter name is reported and left out, because
# filling it in would draw a model nobody wrote. A fit has no such option -- the
# matrices arrive already evaluated -- so the fit path names the point instead.

# The matrices an edge in these four networks can come from. A state-dependent
# CINT or MANIFESTMEANS is real and worth knowing about, but it cannot move an
# edge here, and naming it would send the reader looking for it in the figure.
#
# DIFFUSION and DIFFUSIONcov are one matrix under two names: the parameter table
# holds the specified DIFFUSION and the summary reports the covariance built from
# it, so either name means the contemporaneous network is conditional.
.ctNetworkEdgeMatrices <- c('DRIFT', 'DIFFUSION', 'DIFFUSIONcov',
  'asymDIFFUSION', 'asymDIFFUSIONcov', 'LAMBDA')

# matsetup's `stateref` column, read as a second and independent source for the
# stan path.
#
# The model writer sets it (R/ctModelWriter.R) for a cell that materialises from
# a state rather than from a parameter, so for the cells it covers it is
# authoritative in a way no expression parser is. It is a supplement rather than
# a replacement: it says nothing about a cell written by `calcs`, nothing about
# dependence arriving through a PARS reference, and nothing on the julia path.
#
# A carrier index is dropped, for the reason set out in R/ctContextDependence.R:
# ctsem carries an individually varying parameter as a latent state, so an
# `intoverpop` model has a `stateref` on every such cell, and reporting those as
# state dependent would tell every multilevel user their network is a
# linearisation when it is not.
.ctNetworkStaterefCells <- function(x){
  matsetup <- x$setup$matsetup
  if(is.null(matsetup)) matsetup <- x$ctstanmodel$modelmats$matsetup
  if(is.null(matsetup) || is.null(matsetup$stateref)) return(NULL)
  codes <- .ctMatricesList()$all
  named <- rep(NA_character_, max(codes))
  named[codes] <- base::names(codes)
  nlatent <- try(.ctFitNlatent(x), silent = TRUE)
  if(inherits(nlatent, 'try-error')) return(NULL)
  hit <- which(matsetup$stateref > 0 & matsetup$stateref <= nlatent &
      named[matsetup$matrix] %in% .ctNetworkEdgeMatrices)
  if(!length(hit)) return(NULL)
  data.frame(matrix = named[matsetup$matrix[hit]],
    row = as.integer(matsetup$row[hit]), col = as.integer(matsetup$col[hit]),
    kind = 'state', stringsAsFactors = FALSE)
}

# Which of the network's own matrices have cells with no single value.
#
# `.ctFitConditionalCells()` does the work: it reads the rewritten expression of
# every cell from the fit's own parameter table -- or, on the stan path, from
# matsetup plus the `calcs` that write cells from outside it -- propagates
# dependence through PARS references to a fixed point, and already excludes
# carrier references. This is a filter over its output plus the stateref union,
# not a second implementation of it.
.ctNetworkStateDependentCells <- function(x){
  cells <- try(.ctFitConditionalCells(x), silent = TRUE)
  if(inherits(cells, 'try-error')) cells <- NULL
  extra <- try(.ctNetworkStaterefCells(x), silent = TRUE)
  if(inherits(extra, 'try-error')) extra <- NULL
  out <- rbind(cells, extra)
  if(is.null(out) || !nrow(out)) return(NULL)
  out <- out[out$matrix %in% .ctNetworkEdgeMatrices, , drop = FALSE]
  if(!nrow(out)) return(NULL)
  out <- unique(out[order(out$matrix, out$row, out$col, out$kind), , drop = FALSE])
  rownames(out) <- NULL
  out
}

# The sentence a state-dependent network says once.
#
# The kinds come from .ctContextKindLabels and the evaluation point from the
# label .ctResolveState() returns, so a network reports where it was evaluated in
# the same words as summary(), ctSummaryMatrices() and ctSubjectPars().
#
# `jacobian` FALSE for a stan fit, whose edges are the cells' values at the
# point: it reports no Jacobians, and a cell nonlinear in the state has a value
# there that is no slope.
.ctNetworkStateNote <- function(cells, label, jacobian = TRUE){
  if(is.null(cells) || !nrow(cells)) return(NULL)
  kinds <- paste0(unique(unname(.ctContextKindLabels[unique(cells$kind)])),
    collapse = ' and ')
  paste0('Cells of ',
    paste0(.ctContextReportableMatrices(cells), collapse = ', '),
    ' depend on the ', kinds, ', so ',
    if(isFALSE(jacobian)) paste0('these edges use their values at ', label,
      ', which for a cell nonlinear in the state is not the model linearised there') else
      paste0('these edges are a linearisation: they hold at ', label),
    ', and the network is different elsewhere in the state space. ',
    'See ctPhasePortrait() and ctStateDependencePlot() for the variation itself.')
}

# The words a caption and a print use for that point.
.ctNetworkEdgeWords <- function(jacobian)
  if(isFALSE(jacobian)) ": edges use the cells' values at " else
    ': edges are the linearisation at '

# What a figure has to carry when it leaves the session, which is the one thing a
# reader cannot recover from the picture: where it was evaluated. Shorter than
# the message, because a subtitle competes with the graph for attention, and
# absent entirely for a linear system, which has nothing to qualify.
.ctNetworkStateCaption <- function(cells, label, jacobian = TRUE){
  if(is.null(cells) || !nrow(cells)) return(NULL)
  paste0('State dependent ',
    paste0(.ctContextReportableMatrices(cells), collapse = '/'),
    .ctNetworkEdgeWords(jacobian), label, '.')
}

# The specification path's counterpart: those cells were omitted, not evaluated,
# so the caveat is about absence rather than about a point.
.ctNetworkOmittedCaption <- function(omitted){
  if(!length(omitted)) return(NULL)
  counts <- table(omitted)
  paste0(paste0(as.integer(counts), ' ', names(counts), collapse = ', '),
    ' cell(s) depend on the latent state and are absent from these edges.')
}


# DRIFT, DIFFUSIONcov, asymDIFFUSIONcov and LAMBDA as point values, from either
# a model specification or a fit on either backend.
#
# The fit path is `ctSummaryMatrices()`, which is one implementation for stan
# and julia and reports the posterior median. The model path has no posterior,
# so a fixed cell is its own value and a free cell is the value the parameter
# takes at a raw value of zero -- which is where ctsem's own optimiser starts,
# and is the only defensible reading of "the model as specified" for something
# nobody has estimated yet.
.ctNetworkInputs <- function(x, state = NULL, quiet = FALSE, ...){
  omitted <- character()
  if(inherits(x, 'ctStanModel')){
    m <- ctModelTransformsToNum(x)
    pars <- m$pars
    # A cell whose label is an expression rather than a plain parameter name is
    # a specification, not a number waiting for one -- a state-dependent DRIFT
    # cell is the usual case. Filling those would draw a graph of a model that
    # was not written, so they are reported and left out.
    reserved <- c(m$latentNames, m$manifestNames, m$TDpredNames, m$TIpredNames)
    label <- !is.na(pars$param) &
      grepl('^[A-Za-z.][A-Za-z0-9._]*$', as.character(pars$param)) &
      !as.character(pars$param) %in% reserved
    # Only the three matrices the networks are built from. Reporting a free
    # T0MEANS or MANIFESTVAR as filled in would be true and useless: it cannot
    # move an edge, and it is most of the parameters in a typical model.
    free <- which(is.na(pars$value) & label &
        as.character(pars$matrix) %in% c('DRIFT', 'DIFFUSION', 'LAMBDA'))
    for(i in free) pars$value[i] <- tform(0, pars$transform[i], pars$multiplier[i],
      pars$meanscale[i], pars$offset[i], pars$inneroffset[i])
    m$pars <- pars
    mats <- listOfMatrices(m$pars)
    tonum <- function(name, nrow, ncol){
      raw <- mats[[name]]
      if(is.null(raw)) return(matrix(0, nrow, ncol))
      v <- suppressWarnings(as.numeric(raw))
      bad <- sum(is.na(v))
      # Recorded as well as reported, so that the figure can carry the same
      # caveat as the message: a saved plot that silently dropped a DRIFT cell
      # is the specification path's version of a linearisation with no label.
      if(bad > 0) omitted <<- c(omitted, rep(name, bad))
      if(bad > 0 && !quiet) message(bad, ' ', name,
        ' cell(s) depend on the latent state or another parameter and are shown as absent; ',
        'fit the model, or see ctPhasePortrait() for what a state dependent system does.')
      v[is.na(v)] <- 0
      matrix(v, nrow(raw), ncol(raw))[seq_len(nrow), seq_len(ncol), drop = FALSE]
    }
    nl <- m$n.latent; nm <- m$n.manifest
    drift <- tonum('DRIFT', nl, nl)
    diffusion <- tonum('DIFFUSION', nl, nl)
    lambda <- tonum('LAMBDA', nm, nl)
    # The model's own construction of a covariance from its cells
    # (R/ctCov.R), with the cells it solves as zero covariances under 'z'. A
    # fit already reports DIFFUSIONcov. Until 2026-11-22 this read the cells
    # as a correlation square root whatever the model's covmattransform.
    construction <- if(is.null(m$covmattransform)) 'rawcorr' else
      sub('_indep$', '', as.character(m$covmattransform)[1])
    diffusioncov <- if(nl == 0) diffusion else .ctCovForward(diffusion, construction,
      if(construction == 'z') .ctCovSolvedCells(m, 'DIFFUSION'))
    if(length(free) && !quiet) message(length(free), ' free ',
      paste(sort(unique(as.character(pars$matrix[free]))), collapse = '/'),
      ' parameter(s) were taken at their untransformed value of zero, which ',
      'is where estimation starts. Fix them in the model, or fit it, for a ',
      'graph of anything else.')
    out <- list(DRIFT = drift, DIFFUSIONcov = diffusioncov,
      asymDIFFUSIONcov = .ctNetworkAsym(drift, diffusioncov, m$continuoustime),
      LAMBDA = lambda, latentNames = m$latentNames[seq_len(nl)],
      manifestNames = m$manifestNames[seq_len(nm)],
      continuoustime = isTRUE(m$continuoustime), source = 'model')
    # No evaluation point on this path: a state-dependent cell is left out
    # rather than linearised, so there is nothing to name.
    out$stateLabel <- NULL
    out$stateDependent <- NULL
  } else if(inherits(x, 'ctStanFit') || inherits(x, 'ctJuliaFit') || inherits(x, 'ctFit')){
    m <- .ctFitModelObject(x)
    # Checked before any work, so the error names the argument rather than
    # surfacing three calls deeper as a missing engine method.
    .ctContextRequireStateSupport(x, state)
    # Resolved once, here, and the resolved *vector* handed on: 'mean' runs the
    # smoother and 'asymptotic' runs a Newton solve, so letting
    # ctSummaryMatrices() resolve the shorthand a second time would pay for both
    # twice and then report the result as 'the supplied state'.
    resolved <- .ctResolveState(x, state)
    nl <- .ctFitNlatent(x)
    # The matrices are computed draw by draw in .ctNetworkDraws(), from the
    # state resolved here.
    out <- list(latentNames = m$latentNames[seq_len(nl)],
      manifestNames = m$manifestNames[seq_len(length(m$manifestNames))],
      continuoustime = isTRUE(m$continuoustime), source = 'fit',
      state = resolved$state)
    out$stateLabel <- resolved$label
    out$stateDependent <- .ctNetworkStateDependentCells(x)
  } else stop(call. = FALSE, paste0('ctNetwork() needs a ctModel(type="ct"/"dt") ',
    'specification or a fit from ctFit(); got ', paste(class(x), collapse = '/'), '.'))

  out$omitted <- omitted
  if(identical(out$source, 'model')){
    ln <- out$latentNames
    dimnames(out$DRIFT) <- dimnames(out$DIFFUSIONcov) <- list(ln, ln)
    if(!is.null(out$asymDIFFUSIONcov)) dimnames(out$asymDIFFUSIONcov) <- list(ln, ln)
    dimnames(out$LAMBDA) <- list(out$manifestNames, ln)
  }
  out
}

# The temporal network at one set of matrices. It goes through
# ctDiscreteParsDrift() rather than a local expm() call, so that `impulseType`
# and `standardise` mean what they mean everywhere else in the package. With
# `asym` NULL (no stationary variance) the standardised network is NA.
.ctNetworkTemporal <- function(drift, diffusioncov, asym, dt, continuoustime,
  impulseType, standardise){
  nl <- nrow(drift)
  if(standardise && is.null(asym)) return(matrix(NA_real_, nl, nl,
    dimnames = dimnames(drift)))
  as4d <- function(mat) array(mat, dim = c(1, 1, dim(mat)))
  ctpars <- list(DRIFT = as4d(drift), DIFFUSIONcov = as4d(diffusioncov),
    asymDIFFUSIONcov = as4d(if(is.null(asym)) diffusioncov else asym))
  temporal <- ctDiscreteParsDrift(ctpars, times = dt, impulseType = impulseType,
    standardise = standardise, cov = FALSE, discreteInput = !continuoustime,
    quiet = TRUE)
  matrix(temporal[1, 1, 1, , ], nl, nl, dimnames = dimnames(drift))
}

# A fit's networks, computed at each of its draws by ctCalcPerDraw() and
# summarised there: medians, with the exact medians it knows, and 2.5% and
# 97.5% quantiles. A network built from a matrix of medians is no draw's
# network and not the network's median.
#
# The edges are the model linearised at the point: the drift's and the
# measurement's Jacobians there (JAx, Jy), which are DRIFT and LAMBDA wherever
# no cell reads the state. A cell nonlinear in the state has a value there
# that is no slope ('a + b*Y' in Y's column has slope a + 2 b Y). A stan fit
# reports no Jacobians; its edges are the cells' values there, and its
# messages say so.
#
# The asymptotic network, the stationary covariance and standardised temporal
# edges are reported only where every draw has a stationary variance: a median
# over the draws that have one would describe a different posterior.
.ctNetworkDraws <- function(x, inputs, dt, impulseType, standardise){
  nl <- length(inputs$latentNames)
  nm <- length(inputs$manifestNames)
  shapes <- list(temporal = c(nl, nl), standardised = c(nl, nl),
    contemporaneous = c(nl, nl), asymptotic = c(nl, nl),
    measurement = c(nm, nl), innovation = c(nl, nl), DRIFT = c(nl, nl),
    DIFFUSIONcov = c(nl, nl), asymDIFFUSIONcov = c(nl, nl))
  sizes <- vapply(shapes, prod, numeric(1))
  ends <- cumsum(sizes)
  index <- function(name) seq_len(sizes[[name]]) + ends[[name]] - sizes[[name]]
  trim <- function(mat, nrow, ncol) as.matrix(mat)[seq_len(nrow), seq_len(ncol),
    drop = FALSE]
  none <- matrix(NA_real_, nl, nl)
  jacobian <- FALSE
  FUN <- function(m){
    jacobian <<- !is.null(m$JAx)
    drift <- trim(if(is.null(m$JAx)) m$DRIFT else m$JAx, nl, nl)
    lambda <- trim(if(is.null(m$Jy)) m$LAMBDA else m$Jy, nm, nl)
    diffusioncov <- trim(m$DIFFUSIONcov, nl, nl)
    asym <- if(!is.null(m$asymDIFFUSIONcov)) trim(m$asymDIFFUSIONcov, nl, nl)
    if(!is.null(asym) && (any(!is.finite(asym)) || any(diag(asym) < 0))) asym <- NULL
    innovation <- .ctNetworkInnovation(drift, diffusioncov, dt, inputs$continuoustime)
    c(.ctNetworkTemporal(drift, diffusioncov, asym, dt, inputs$continuoustime,
        impulseType, FALSE),
      if(standardise) .ctNetworkTemporal(drift, diffusioncov, asym, dt,
        inputs$continuoustime, impulseType, TRUE) else none,
      .ctNetworkPcor(innovation),
      if(is.null(asym)) none else .ctNetworkPcor(asym),
      lambda, innovation, drift, diffusioncov,
      if(is.null(asym)) none else asym)
  }
  draws <- suppressMessages(ctCalcPerDraw(x, FUN, state = inputs$state))
  ndraws <- dim(draws)[1L]
  flat <- matrix(unclass(draws), nrow = ndraws)
  unstationary <- sum(!apply(is.finite(flat[, index('asymDIFFUSIONcov'),
    drop = FALSE]), 1L, all))
  s <- summary(draws)
  ln <- inputs$latentNames
  piece <- function(name, column){
    shape <- shapes[[name]]
    matrix(s[[column]][index(name)], shape[1L], shape[2L],
      dimnames = list(if(name == 'measurement') inputs$manifestNames else ln, ln))
  }
  stationary <- unstationary == 0L
  temporal <- if(standardise && stationary) 'standardised' else 'temporal'
  out <- list(temporal = piece(temporal, '50%'),
    contemporaneous = piece('contemporaneous', '50%'),
    asymptotic = if(stationary) piece('asymptotic', '50%'),
    measurement = piece('measurement', '50%'),
    innovation = piece('innovation', '50%'),
    DRIFT = piece('DRIFT', '50%'), DIFFUSIONcov = piece('DIFFUSIONcov', '50%'),
    asymDIFFUSIONcov = if(stationary) piece('asymDIFFUSIONcov', '50%'))
  bound <- function(column) list(temporal = piece(temporal, column),
    contemporaneous = piece('contemporaneous', column),
    asymptotic = if(stationary) piece('asymptotic', column),
    measurement = piece('measurement', column))
  out$lower <- bound('2.5%')
  out$upper <- bound('97.5%')
  out$jacobian <- jacobian
  out$ndraws <- ndraws
  out$unstationary <- unstationary
  out
}

# Matrix -> tidy edges. `mat[i,j]` is always the effect of column j on row i, so
# an edge runs from the column name to the row name.
.ctNetworkEdges <- function(mat, network, directed, threshold, selfloops = TRUE,
  lower = NULL, upper = NULL){
  if(is.null(mat) || !length(mat)) return(NULL)
  idx <- which(abs(mat) > threshold & is.finite(mat), arr.ind = TRUE)
  if(!nrow(idx)) return(NULL)
  keep <- rep(TRUE, nrow(idx))
  if(!selfloops) keep <- keep & rownames(mat)[idx[, 1]] != colnames(mat)[idx[, 2]]
  # An undirected network is symmetric; one edge per pair, not two.
  if(!directed) keep <- keep & idx[, 1] >= idx[, 2]
  idx <- idx[keep, , drop = FALSE]
  if(!nrow(idx)) return(NULL)
  data.frame(network = network, from = colnames(mat)[idx[, 2]],
    to = rownames(mat)[idx[, 1]], weight = mat[idx],
    lower = if(is.null(lower)) NA_real_ else lower[idx],
    upper = if(is.null(upper)) NA_real_ else upper[idx], directed = directed,
    self = rownames(mat)[idx[, 1]] == colnames(mat)[idx[, 2]],
    stringsAsFactors = FALSE)
}

#' Temporal and contemporaneous networks of a continuous time model
#'
#' @description
#' Computes the directed temporal network and the undirected contemporaneous
#' network used in network psychometrics, from a ctsem model specification or
#' from a fit on either backend.
#'
#' In a continuous time model both networks depend on the time interval, and
#' their shape as well as their scale changes with \code{dt}.
#'
#' @details
#' Three networks over the latent processes, plus the measurement model:
#'
#' \describe{
#'   \item{\code{temporal}}{\code{expm(DRIFT * dt)}, the discrete time
#'     autoregressive and cross-lagged matrix at interval \code{dt}. Directed,
#'     with the autoregressions as self-loops on the diagonal. Cell
#'     \code{[i,j]} is the effect of process \code{j} now on process \code{i}
#'     one interval later, so an edge runs from the column to the row. This is
#'     \code{\link{ctDiscretePars}} at a single interval, with the same
#'     \code{impulseType} and \code{standardise} arguments.}
#'   \item{\code{contemporaneous}}{Partial correlations of the innovation
#'     covariance accumulated over \code{dt},
#'     \code{Q(dt) = int_0^dt expm(DRIFT s) DIFFUSIONcov t(expm(DRIFT s)) ds}.
#'     This is the continuous time counterpart of the graphicalVAR
#'     contemporaneous network. As \code{dt} shrinks it tends to the partial
#'     correlations of \code{DIFFUSIONcov}, and as \code{dt} grows to those of
#'     the asymptotic covariance.}
#'   \item{\code{asymptotic}}{Partial correlations of
#'     \code{asymDIFFUSIONcov}, the long run within-subject covariance. This is
#'     the network a cross-sectional study of a stationary system would find
#'     if subjects did not differ in their parameters. Differences between
#'     subjects add to the covariance a cross-sectional study sees.
#'     \code{NULL} if the system is not stationary.}
#'   \item{\code{measurement}}{\code{LAMBDA}, as a bipartite manifest by latent
#'     graph, directed from latent to manifest.}
#' }
#'
#' From a fit, each network is computed at each of the fit's draws, as
#' \code{\link{ctCalcPerDraw}} does, and the matrices hold the medians over
#' draws. \code{$edges} also gives the 2.5\% and 97.5\% quantiles of each
#' edge. The asymptotic network and standardised temporal edges are reported
#' only when every draw has a stationary variance. From an unfitted specification, a
#' fixed cell takes its value, and a free cell takes the value its transform
#' gives at a raw parameter of zero. The number of DRIFT, DIFFUSION and LAMBDA
#' cells set this way is reported.
#'
#' @section State dependent and nonlinear models:
#' When a DRIFT, DIFFUSION or LAMBDA cell is an expression of a latent process,
#' the network differs across the state space. The networks reported for a fit
#' are those of the system linearised at one point, and elsewhere the edge
#' weights differ, as can which edges are present. The temporal and
#' contemporaneous networks then use the drift's Jacobian at that point
#' (\code{JAx}), and the measurement network uses the measurement Jacobian
#' (\code{Jy}). These differ from DRIFT and LAMBDA where a cell is nonlinear
#' in the state: a cell \code{a + b*Y} in the column of process \code{Y} has
#' slope \code{a + 2*b*Y}. A stan fit has no Jacobians, so its edges are the
#' cells' values at \code{T0MEANS}, with a message saying so.
#'
#' When such cells are present, \code{ctNetwork} gives a message naming the
#' evaluation point, and records the cells in \code{attr(x, 'stateDependent')}.
#' \code{\link{ctNetworkPlot}} puts the point in the plot's subtitle. Use
#' \code{state} to change the point, and \code{\link{ctPhasePortrait}} or
#' \code{\link{ctStateDependencePlot}} to see how the system varies over the
#' state space. For a linear model there is no message.
#'
#' From an unfitted specification such cells are reported and left out.
#'
#' @param x A \code{ctStanModel} from \code{\link{ctModel}}, or a fit from
#'   \code{\link{ctFit}} on either backend.
#' @param dt Time interval for the temporal and contemporaneous networks, a
#'   whole number of steps for a discrete time model. A single value. To
#'   compare intervals, call \code{\link{ctNetworkPlot}} with a vector.
#' @param standardise If TRUE (the default), temporal edges are in standard
#'   deviation units of the processes, using \code{asymDIFFUSIONcov}, so edges
#'   between processes on different scales are comparable. Set to FALSE, with
#'   a message, when the system has no stationary variance.
#' @param state Where state dependent cells are evaluated, when \code{x} is a
#'   fit: \code{'T0MEANS'} (the default, as in \code{\link{ctSummaryMatrices}}),
#'   \code{'mean'} for the mean smoothed latent state, \code{'asymptotic'} for
#'   the system's fixed point, or a numeric state vector. Values other than the
#'   default need \code{backend='julia'} and are an error for a stan fit. No
#'   effect for a linear model or an unfitted specification.
#' @param impulseType What a one unit change in a process brings with it; see
#'   \code{\link{ctDiscretePars}}. \code{'unit'} (the default) changes that
#'   process alone, giving the partial regression.
#' @param threshold Edges with \code{abs(weight)} at or below this are dropped
#'   from \code{$edges} and from any plot. The matrices are not thresholded.
#' @param networks Which networks appear in \code{$edges} and in the plot. Any
#'   of \code{'temporal'}, \code{'contemporaneous'}, \code{'asymptotic'},
#'   \code{'measurement'}. All four matrices are always computed.
#' @param plot If TRUE, returns the \code{\link{ctNetworkPlot}} of the result
#'   instead of the result.
#' @param quiet Suppress the messages about how the numbers were computed.
#' @param ... Passed to \code{\link{ctNetworkPlot}} when \code{plot=TRUE}.
#'
#' @return A list of class \code{ctNetwork}:
#' \describe{
#'   \item{\code{temporal}, \code{contemporaneous}, \code{asymptotic},
#'     \code{measurement}}{Weight matrices with the model's names, in the form
#'     \code{qgraph::qgraph()} takes. \code{asymptotic} may be \code{NULL}.}
#'   \item{\code{edges}}{Data frame with columns \code{network}, \code{from},
#'     \code{to}, \code{weight}, \code{lower}, \code{upper}, \code{directed}
#'     and \code{self}, thresholded and restricted to \code{networks}.
#'     \code{lower} and \code{upper} are the 2.5\% and 97.5\% quantiles over
#'     a fit's draws, and \code{NA} for a specification.}
#'   \item{\code{nodes}}{Data frame of \code{name} and \code{type}
#'     (\code{'latent'} or \code{'manifest'}).}
#'   \item{\code{DRIFT}, \code{DIFFUSIONcov}, \code{asymDIFFUSIONcov},
#'     \code{innovation}}{The matrices the networks were computed from, for a
#'     fit their medians over draws. On a julia fit \code{DRIFT} is the drift's
#'     Jacobian at the evaluation point, which equals DRIFT when no cell depends
#'     on the state.}
#' }
#' With attributes \code{dt}, \code{standardise}, \code{impulseType},
#'   \code{threshold}, \code{networks}, \code{continuoustime}, \code{source},
#'   \code{stateLabel} (the evaluation point, for a fit),
#'   \code{stateDependent} (the state dependent cells, or \code{NULL}) and
#'   \code{ndraws} (the number of draws, for a fit).
#'
#' @seealso \code{\link{ctNetworkPlot}} to draw it,
#'   \code{\link{ctDiscretePars}} for the temporal network over a range of
#'   intervals, \code{\link{ctPhasePortrait}} and
#'   \code{\link{ctStateDependencePlot}} for how a state dependent system
#'   varies away from the evaluation point.
#'
#' @examples
#' # Two processes, b driven by a, drawn at one interval.
#' m <- ctModel(type='ct', n.latent=2, n.manifest=2,
#'   manifestNames=c('y1','y2'), latentNames=c('a','b'),
#'   LAMBDA=diag(2),
#'   DRIFT=matrix(c(-1, 0, .5, -2), 2, 2, byrow=TRUE),
#'   DIFFUSION=matrix(c(1, 0, .3, 1), 2, 2, byrow=TRUE))
#'
#' net <- ctNetwork(m, dt=1, standardise=FALSE)
#' round(net$temporal, 4)          # exp(-1) and exp(-2) on the diagonal
#' round(net$contemporaneous, 4)
#' net$edges
#'
#' @export
ctNetwork <- function(x, dt = 1, state = NULL, standardise = TRUE,
  impulseType = 'unit', threshold = 0,
  networks = c('temporal', 'contemporaneous'), plot = FALSE,
  quiet = FALSE, ...){

  impulseType <- .ctCompanionType(impulseType)

  if(length(dt) != 1 || !is.finite(dt) || dt <= 0) stop(call. = FALSE,
    'dt must be a single positive number. ctNetworkPlot() takes a vector of them.')
  networks <- match.arg(networks,
    c('temporal', 'contemporaneous', 'asymptotic', 'measurement'), several.ok = TRUE)

  dots <- list(...)
  plotargs <- dots[names(dots) %in% names(formals(ctNetworkPlot))]

  inputs <- .ctNetworkInputs(x, state = state, quiet = quiet)
  if(!inputs$continuoustime && abs(dt - round(dt)) > 1e-8) stop(call. = FALSE,
    'This is a discrete time model, so dt must be a whole number of steps.')

  lower <- upper <- list()
  if(identical(inputs$source, 'fit')){
    drawn <- .ctNetworkDraws(x, inputs, dt, impulseType, standardise)
    if(standardise && drawn$unstationary > 0L){
      if(!quiet) message('standardise=TRUE needs a stationary variance to ',
        'standardise by, and ', drawn$unstationary, ' of ', drawn$ndraws,
        ' draws have none; reporting unstandardised temporal edges.')
      standardise <- FALSE
    }
    out <- drawn[c('temporal', 'contemporaneous', 'asymptotic', 'measurement',
      'DRIFT', 'DIFFUSIONcov', 'asymDIFFUSIONcov', 'innovation')]
    lower <- drawn$lower
    upper <- drawn$upper
    inputs$jacobian <- drawn$jacobian
  } else {
    if(standardise && is.null(inputs$asymDIFFUSIONcov)){
      if(!quiet) message('standardise=TRUE needs a stationary variance to standardise by, ',
        'and this system has none; reporting unstandardised temporal edges.')
      standardise <- FALSE
    }
    innovation <- .ctNetworkInnovation(inputs$DRIFT, inputs$DIFFUSIONcov, dt,
      inputs$continuoustime)
    out <- list(temporal = .ctNetworkTemporal(inputs$DRIFT, inputs$DIFFUSIONcov,
        inputs$asymDIFFUSIONcov, dt, inputs$continuoustime, impulseType,
        standardise),
      contemporaneous = .ctNetworkPcor(innovation),
      asymptotic = if(!is.null(inputs$asymDIFFUSIONcov))
        .ctNetworkPcor(inputs$asymDIFFUSIONcov),
      measurement = inputs$LAMBDA, DRIFT = inputs$DRIFT,
      DIFFUSIONcov = inputs$DIFFUSIONcov,
      asymDIFFUSIONcov = inputs$asymDIFFUSIONcov, innovation = innovation)
  }
  if('asymptotic' %in% networks && is.null(out$asymptotic) && !quiet)
    message('The asymptotic network needs a stationary variance, and ',
      if(identical(inputs$source, 'fit')) paste(drawn$unstationary, 'of',
        drawn$ndraws, 'draws have none') else 'this system has none',
      ', so it is not reported.')

  edgesof <- function(network, directed, selfloops = TRUE)
    .ctNetworkEdges(out[[network]], network, directed = directed,
      threshold = threshold, selfloops = selfloops, lower = lower[[network]],
      upper = upper[[network]])
  edges <- do.call(rbind, c(
    if('temporal' %in% networks) list(edgesof('temporal', TRUE)),
    if('contemporaneous' %in% networks) list(edgesof('contemporaneous', FALSE,
      selfloops = FALSE)),
    if('asymptotic' %in% networks) list(edgesof('asymptotic', FALSE,
      selfloops = FALSE)),
    if('measurement' %in% networks) list(edgesof('measurement', TRUE))))
  if(is.null(edges)) edges <- data.frame(network = character(), from = character(),
    to = character(), weight = numeric(), lower = numeric(), upper = numeric(),
    directed = logical(), self = logical(), stringsAsFactors = FALSE)
  rownames(edges) <- NULL
  out$edges <- edges

  out$nodes <- rbind(
    data.frame(name = inputs$latentNames, type = 'latent', stringsAsFactors = FALSE),
    data.frame(name = inputs$manifestNames, type = 'manifest', stringsAsFactors = FALSE))

  attributes(out)$dt <- dt
  attributes(out)$standardise <- standardise
  attributes(out)$impulseType <- impulseType
  attributes(out)$threshold <- threshold
  attributes(out)$networks <- networks
  attributes(out)$continuoustime <- inputs$continuoustime
  attributes(out)$source <- inputs$source
  attributes(out)$stateLabel <- inputs$stateLabel
  attributes(out)$jacobian <- inputs$jacobian
  attributes(out)$stateDependent <- inputs$stateDependent
  attributes(out)$omitted <- inputs$omitted
  if(identical(inputs$source, 'fit')) attributes(out)$ndraws <- drawn$ndraws
  class(out) <- c('ctNetwork', 'list')

  # Said once, after the object exists, so a caller that suppressed the
  # specification path's messages does not also lose this one -- and so that
  # ctNetworkPlot() over a vector of dt says it once rather than per interval.
  if(!quiet){
    note <- .ctNetworkStateNote(inputs$stateDependent, inputs$stateLabel,
      inputs$jacobian)
    if(!is.null(note)) message(note)
  }

  if(plot) return(do.call(ctNetworkPlot, c(list(out), plotargs)))
  out
}

#' @export
print.ctNetwork <- function(x, ...){
  cat('ctNetwork from a ', attributes(x)$source, ', dt = ',
    format(attributes(x)$dt), ', ',
    if(attributes(x)$standardise) 'standardised' else 'unstandardised',
    if(!is.null(attributes(x)$ndraws)) paste0(', medians over ',
      attributes(x)$ndraws, ' draws'), '\n', sep = '')
  cat(sum(x$nodes$type == 'latent'), ' latent processes: ',
    paste(x$nodes$name[x$nodes$type == 'latent'], collapse = ', '), '\n', sep = '')
  if(nrow(x$edges)){
    tab <- table(x$edges$network)
    cat('edges past threshold ', format(attributes(x)$threshold), ': ',
      paste0(names(tab), ' ', as.integer(tab), collapse = ', '), '\n', sep = '')
  } else cat('no edges past threshold ', format(attributes(x)$threshold), '\n', sep = '')
  cat('matrices: temporal, contemporaneous',
    if(!is.null(x$asymptotic)) ', asymptotic' else '',
    ', measurement; edge list in $edges\n', sep = '')
  # A printed network has to say the same thing a plotted one does, because a
  # console transcript is as likely to be what someone reads later as a figure.
  statedep <- attributes(x)$stateDependent
  if(!is.null(statedep) && nrow(statedep)) cat('state dependent ',
    paste0(.ctContextReportableMatrices(statedep), collapse = '/'),
    .ctNetworkEdgeWords(attributes(x)$jacobian), attributes(x)$stateLabel, '\n',
    sep = '')
  invisible(x)
}


# Drawing ---------------------------------------------------------------------
#
# ggplot2 is already a ctsem dependency and qgraph is not, so the default
# renderer is written here rather than adding a dependency for a picture. The
# matrices are returned in the shape qgraph wants, so `engine='qgraph'` is a
# thin passthrough for anyone who has it, and
# `qgraph::qgraph(net$temporal, directed=TRUE)` works without this function at
# all.

# Node coordinates. Latents on a unit circle; each manifest, when the
# measurement network is drawn, just outside the latent it loads most strongly
# on, fanned out when several share one -- so the measurement panel reads as the
# factor structure rather than as two unrelated rings.
.ctNetworkLayout <- function(nodes, lambda = NULL){
  polar <- function(names, radius, ang) data.frame(name = names,
    x = radius * cos(ang), y = radius * sin(ang), angle = ang,
    stringsAsFactors = FALSE)
  latents <- nodes$name[nodes$type == 'latent']
  n <- length(latents)
  # Two nodes go left and right rather than top and bottom, which uses a panel's
  # width instead of fighting it; three or more start at the top.
  start <- if(n == 2) pi else pi / 2
  ang <- if(n == 1) pi / 2 else start - 2 * pi * (seq_len(n) - 1) / n
  out <- polar(latents, 1, ang)
  manifests <- nodes$name[nodes$type == 'manifest']
  if(!length(manifests)) return(out)
  parent <- rep(NA_integer_, length(manifests))
  if(!is.null(lambda) && nrow(lambda)){
    hit <- match(manifests, rownames(lambda))
    for(j in seq_along(manifests)){
      if(is.na(hit[j])) next
      load <- abs(lambda[hit[j], ])
      if(any(load > 0)) parent[j] <- which.max(load)
    }
  }
  mang <- numeric(length(manifests))
  loose <- which(is.na(parent))
  for(k in unique(stats::na.omit(parent))){
    group <- which(parent == k)
    spread <- if(length(group) > 1) seq(-0.4, 0.4, length.out = length(group)) else 0
    mang[group] <- ang[k] + spread
  }
  if(length(loose)) mang[loose] <- pi / 2 - 2 * pi * (seq_along(loose) - 1) / length(loose)
  rbind(out, polar(manifests, 1.7, mang))
}

# Edge endpoints, pulled back from the node centres so an arrowhead lands on the
# node boundary rather than under the label. Self-loops become a short segment
# offset around the node, which geom_curve's curvature closes into a loop.
.ctNetworkEdgeGeom <- function(edges, layout, gap = 0.16, loop = 0.2){
  if(!nrow(edges)) return(edges)
  pos <- layout[match(edges$from, layout$name), c('x', 'y', 'angle')]
  end <- layout[match(edges$to, layout$name), c('x', 'y')]
  out <- edges
  dx <- end$x - pos$x; dy <- end$y - pos$y
  len <- sqrt(dx^2 + dy^2); len[len == 0] <- 1
  out$x <- pos$x + dx / len * gap
  out$y <- pos$y + dy / len * gap
  out$xend <- end$x - dx / len * gap
  out$yend <- end$y - dy / len * gap
  if(any(edges$self)){
    s <- which(edges$self)
    a <- pos$angle[s]
    r <- sqrt(pos$x[s]^2 + pos$y[s]^2) + loop
    spread <- 0.115
    out$x[s] <- r * cos(a - spread); out$y[s] <- r * sin(a - spread)
    out$xend[s] <- r * cos(a + spread); out$yend[s] <- r * sin(a + spread)
  }
  out
}

.ctNetworkGG <- function(edges, nodes, lambda, maxwidth, title, subtitle, arrowsize,
  nodesize, labelsize, poscolour, negcolour, ncol){
  layout <- .ctNetworkLayout(nodes, lambda)
  geom <- .ctNetworkEdgeGeom(edges, layout)
  panels <- levels(droplevels(edges$panel))
  layout$type <- nodes$type[match(layout$name, nodes$name)]
  # A latent process belongs in every panel even with no edges past the
  # threshold -- an isolated node is a finding. A manifest belongs only in a
  # panel that draws the measurement model, or it is decoration.
  nodedf <- do.call(rbind, lapply(panels, function(p){
    used <- unlist(edges[edges$panel %in% p, c('from', 'to')])
    keep <- layout$type %in% 'latent' | layout$name %in% used
    if(!any(keep)) return(NULL)
    cbind(layout[keep, , drop = FALSE], panel = p)
  }))
  nodedf$panel <- factor(nodedf$panel, levels = panels)

  # Three edge layers, because geom_curve takes curvature as a parameter rather
  # than an aesthetic: straight for undirected, gently curved for directed
  # (which separates a -> b from b -> a, since curvature is relative to each
  # segment's own direction), and tightly curved for self-loops.
  head <- ggplot2::arrow(length = ggplot2::unit(arrowsize, 'mm'), type = 'closed')
  layer <- function(rows, curvature, arrow){
    d <- geom[rows, , drop = FALSE]
    if(!nrow(d)) return(NULL)
    ggplot2::geom_curve(data = d, curvature = curvature, arrow = arrow,
      lineend = 'round', alpha = .85, ggplot2::aes(x = .data$x, y = .data$y,
        xend = .data$xend, yend = .data$yend, linewidth = abs(.data$weight),
        colour = .data$weight > 0))
  }
  ggplot2::ggplot() +
    layer(!geom$directed, 0, NULL) +
    layer(geom$directed & !geom$self, 0.13, head) +
    layer(geom$self, -3, head) +
    ggplot2::geom_point(data = nodedf, ggplot2::aes(x = .data$x, y = .data$y,
      shape = .data$type), size = nodesize, fill = 'white', colour = 'grey30',
      stroke = .6, show.legend = FALSE) +
    ggplot2::scale_shape_manual(values = c(latent = 21, manifest = 22)) +
    ggplot2::geom_text(data = nodedf, ggplot2::aes(x = .data$x, y = .data$y,
      label = .data$name), size = labelsize) +
    ggplot2::scale_linewidth_continuous(range = c(.25, maxwidth), name = '|weight|') +
    ggplot2::scale_colour_manual(values = c(`TRUE` = poscolour, `FALSE` = negcolour),
      labels = c(`TRUE` = 'positive', `FALSE` = 'negative'), name = 'sign') +
    ggplot2::facet_wrap(~ panel, ncol = ncol) +
    ggplot2::coord_equal(clip = 'off') +
    ggplot2::expand_limits(x = c(-1.5, 1.5), y = c(-1.5, 1.5)) +
    ggplot2::labs(title = title) +
    # Added rather than passed as NULL, so a linear model's plot object is
    # exactly the one it was before this argument existed, labels list included.
    (if(!is.null(subtitle)) ggplot2::labs(subtitle = subtitle)) +
    ggplot2::theme_void() +
    ggplot2::theme(plot.margin = ggplot2::unit(rep(6, 4), 'pt'))
}

#' Draw the temporal and contemporaneous networks of a continuous time model
#'
#' @description
#' Plots the networks \code{\link{ctNetwork}} computes, in the usual style of
#' network psychometrics: signed edges with width by magnitude, arrowheads and
#' self-loops on the directed temporal network, and no arrowheads on the
#' undirected contemporaneous network.
#'
#' Given more than one \code{dt}, the networks are drawn side by side at each
#' interval, showing how the network a study finds depends on how often it
#' measures.
#'
#' @details
#' Drawn with ggplot2. \code{engine='qgraph'} passes the weight matrix to
#' \code{qgraph::qgraph()} instead, if that package is installed. The matrices
#' from \code{\link{ctNetwork}} can also be passed to qgraph directly, as in
#' \code{qgraph::qgraph(ctNetwork(fit)$temporal, directed=TRUE)}.
#'
#' @param x A \code{ctStanModel}, a fit, or a \code{ctNetwork} from
#'   \code{\link{ctNetwork}}.
#' @param dt One or more time intervals. Ignored, with a message, when \code{x}
#'   is already a \code{ctNetwork}.
#' @param state Where state dependent cells are evaluated; see
#'   \code{\link{ctNetwork}}. Ignored, with a message, when \code{x} is already
#'   a \code{ctNetwork}. For a state dependent system the point appears in the
#'   plot's subtitle. A linear system gets no subtitle.
#' @param networks Which networks to draw; see \code{\link{ctNetwork}}. Each
#'   network and each \code{dt} gets its own panel.
#' @param threshold Edges with \code{abs(weight)} at or below this are not drawn.
#' @param engine \code{'ggplot'} (the default) or \code{'qgraph'}.
#' @param maxwidth Line width of the largest edge drawn.
#' @param arrowsize Arrowhead length in mm.
#' @param nodesize,labelsize Node and label size.
#' @param poscolour,negcolour Colours for positive and negative edges. The
#'   defaults are a colour-blind safe blue and red. For the common green and
#'   red, use \code{'darkgreen'} and \code{'red'}.
#' @param title Panel title, or NULL for none. \code{'auto'} names the source
#'   and the interval.
#' @param ... Passed to \code{\link{ctNetwork}}, or to \code{qgraph::qgraph()}
#'   when \code{engine='qgraph'}.
#'
#' @return A ggplot2 object, which can be modified further or printed. With
#'   \code{engine='qgraph'}, the qgraph object, invisibly, after drawing it.
#'
#' @examples
#' m <- ctModel(type='ct', n.latent=3, n.manifest=3,
#'   manifestNames=c('y1','y2','y3'), latentNames=c('a','b','c'),
#'   LAMBDA=diag(3),
#'   DRIFT=matrix(c(-.4,0,0, .3,-.5,0, 0,.4,-.6), 3, 3, byrow=TRUE),
#'   DIFFUSION=matrix(c(1,0,0, .3,1,0, 0,-.4,1), 3, 3, byrow=TRUE))
#'
#' # The indirect path a -> b -> c is invisible at a short interval and present
#' # at a long one -- the same model, two networks.
#' ctNetworkPlot(m, dt=c(.2, 2), networks='temporal')
#'
#' @export
ctNetworkPlot <- function(x, dt = 1, state = NULL,
  networks = c('temporal', 'contemporaneous'),
  threshold = 0, engine = c('ggplot', 'qgraph'), maxwidth = 3, arrowsize = 2.6,
  nodesize = 10, labelsize = 3.2, poscolour = '#2166AC', negcolour = '#B2182B',
  title = 'auto', ...){

  engine <- match.arg(engine)

  if(inherits(x, 'ctNetwork')){
    if(!missing(dt)) message('dt is ignored when a ctNetwork object is supplied; ',
      'it was built at dt = ', format(attributes(x)$dt), '.')
    # Same reason as dt: the matrices are already evaluated, so honouring
    # state= here would mean relabelling a figure rather than recomputing it.
    if(!missing(state)) message('state is ignored when a ctNetwork object is ',
      'supplied; it was built at ', attributes(x)$stateLabel,
      '. Pass state= to ctNetwork() instead.')
    nets <- list(x)
    dt <- attributes(x)$dt
    if(missing(networks)) networks <- attributes(x)$networks
    if(missing(threshold)) threshold <- attributes(x)$threshold
  } else {
    if(!length(dt) || any(!is.finite(dt)) || any(dt <= 0)) stop(call. = FALSE,
      'dt must be positive.')
    nets <- lapply(seq_along(dt), function(i) ctNetwork(x, dt = dt[i],
      state = state, networks = networks, threshold = threshold,
      quiet = i > 1, ...))
  }
  networks <- match.arg(networks,
    c('temporal', 'contemporaneous', 'asymptotic', 'measurement'), several.ok = TRUE)

  if(engine == 'qgraph'){
    if(!requireNamespace('qgraph', quietly = TRUE)) stop(call. = FALSE,
      paste0("engine='qgraph' needs the qgraph package, which ctsem does not ",
        "depend on: install.packages('qgraph'). The default engine='ggplot' ",
        "needs nothing extra, and ctNetwork(x)$temporal can be passed to ",
        "qgraph::qgraph() directly."))
    mat <- nets[[1]][[networks[1]]]
    if(is.null(mat)) stop(call. = FALSE, 'The ', networks[1],
      ' network is not available for this model.')
    if(length(nets) > 1 || length(networks) > 1) message(
      "engine='qgraph' draws one network; showing ", networks[1], ' at dt = ',
      format(dt[1]), '. Call it once per panel, or use engine="ggplot".')
    return(invisible(qgraph::qgraph(mat, directed = networks[1] %in%
        c('temporal', 'measurement'), diag = networks[1] %in% 'temporal',
      labels = colnames(mat), ...)))
  }

  edges <- do.call(rbind, lapply(seq_along(nets), function(i){
    e <- nets[[i]]$edges
    e <- e[e$network %in% networks & abs(e$weight) > threshold, , drop = FALSE]
    if(!nrow(e)) return(NULL)
    e$panel <- if(length(nets) > 1) paste0(e$network, ', dt = ', format(dt[i])) else
      e$network
    e
  }))
  if(is.null(edges) || !nrow(edges)) stop(call. = FALSE,
    'No edges past threshold = ', format(threshold), ', so there is nothing to draw.')
  # Panels in the order asked for, not alphabetically.
  wanted <- unlist(lapply(seq_along(nets), function(i) vapply(networks, function(n)
    if(length(nets) > 1) paste0(n, ', dt = ', format(dt[i])) else n, character(1))))
  edges$panel <- factor(edges$panel, levels = wanted[wanted %in% edges$panel])

  nodes <- nets[[1]]$nodes
  nodes <- nodes[nodes$type == 'latent' | 'measurement' %in% networks, , drop = FALSE]

  if(!is.null(title) && identical(title, 'auto')) title <- paste0(
    'Model implied networks from a ', attributes(nets[[1]])$source,
    if(length(nets) == 1) paste0(', dt = ', format(dt)) else '')

  # The evaluation point goes in the figure, not only in the session, because a
  # linearisation with no label is exactly as wrong as no warning at all once
  # the plot has been saved. Nothing is added for a linear system, which has
  # nothing to qualify.
  subtitle <- .ctNetworkStateCaption(attributes(nets[[1]])$stateDependent,
    attributes(nets[[1]])$stateLabel, attributes(nets[[1]])$jacobian)
  if(is.null(subtitle)) subtitle <- .ctNetworkOmittedCaption(
    attributes(nets[[1]])$omitted)

  # Panels are ordered interval-major, so one row per interval means as many
  # columns as networks -- unless there is only one network, when the intervals
  # themselves should run across the page.
  .ctNetworkGG(edges, nodes, lambda = nets[[1]]$measurement, maxwidth = maxwidth,
    title = title, subtitle = subtitle, arrowsize = arrowsize,
    nodesize = nodesize, labelsize = labelsize, poscolour = poscolour,
    negcolour = negcolour,
    ncol = if(length(networks) > 1) length(networks) else length(nets))
}
