# One level's population covariance, as labels: `column` is `indvarying` for
# the subject level or `indvarying_<idname>` for a grouping level above it,
# and `label` names the matrix the entries belong to.
ctModelBuildPopCov <- function(ctm,linearise,column='indvarying',label='PCov'){ #for latex
  ctm <- suppressMessages(T0VARredundancies(ctm))
  ctm$pars <- .ctModelCleanctspec(ctm$pars)
  freepars <- .ctSpecHoldsParameter(ctm$pars, ctm$latentNames, ctm$TDpredNames)
  pars <- unique(ctm$pars$param[ctm$pars[[column]] %in% TRUE & freepars])
  d=length(pars)
  m <- matrix(paste0(ifelse(linearise,'','raw'),label,'_',rep(1:d,d),'_',rep(1:d,each=d)),d,d,dimnames = list(pars,pars))
  m[upper.tri(m)]=t(m)[upper.tri(m)]
  return(m)
}

# getPopEffectsFromFit <- function(x,linearise=TRUE,digits=3){
#   # browser()
#   ms=ctMatsetupFreePars(x$setup$matsetup)
#   e=x$stanfit$transformedparsfull#ctExtract(x)
#   if(x$standata$ntipred > 0){
#     if(linearise) timat <- e$linearTIPREDEFFECT
#     if(!linearise) timat <- e$TIPREDEFFECT
#     dimnames(timat) <- list(iter=1:(dim(timat)[1]),param= ms$parname,
#       TIpred= x$ctstanmodel$TIpredNames)
#     timat <- timat[,apply(x$standata$TIPREDEFFECTsetup,1,function(x) any(x!=0)),,drop=FALSE]
#   } else timat <- diag(0,0)
#   
#   if(!is.null(e$rawpopc) && !is.null(e$popcov)){ 
#     if(!linearise) popcov <- matrix(e$rawpopc[1,4,,],dim(e$rawpopc)[3])
#     if(linearise) {
#       popcov <- matrix(e$popcov[1,,],dim(e$popcov)[3])
#       if(x$standata$intoverpop==1){
#         t0index <- ms$indvarying[ms$param > 0 & ms$row <= x$standata$nlatent & ms$matrix %in% 1 & ms$indvarying > 0]
#         popcov[t0index,t0index] <- e$pop_T0VAR[1,
#           t0index,t0index] #is this correct...?
#       }
#     }
#     dimnames(popcov) <- list(#iter=1:(dim(popcov)[1]),
#       ms$parname[as.logical(ms$indvarying)],
#       ms$parname[as.logical(ms$indvarying)] )
#     
#   }
#   return(list(popcov=popcov,tieffects=timat))
# }

ctModelBuildTIeffects <- function(ctm){ #for latex
  ctm$pars <- .ctModelCleanctspec(ctm$pars)
  tieffects <- unique(colnames(ctm$pars)[grep('_effect',colnames(ctm$pars),fixed=TRUE)])
  # Only a cell that holds a parameter carries its effects, as in a fit, and
  # its effects are read there: a cell referring to a PARS label carries none,
  # and read first it showed the parameter without them.
  held <- ctm$pars[.ctSpecHoldsParameter(ctm$pars, ctm$latentNames,
    ctm$TDpredNames),,drop=FALSE]
  pars <- unique(held$param[apply(held[,tieffects,drop=FALSE],1,
      function(r) any(.ctTipredEffectActive(r)))])
  predictors <- sub('_effect$','',tieffects)
  timat <- matrix(0,length(pars),length(tieffects),dimnames = list(pars,predictors))
  for(p in seq_along(pars)){
    row <- held[match(x = pars[p],held$param),tieffects,drop=FALSE]
    # An effect is its value where it is fixed, the name it was given where
    # parameters share it, and otherwise the parameter's name. A name is one
    # coefficient for one predictor (`.ctTipredEffectKey()`).
    value <- .ctTipredEffectValue(row)
    label <- .ctTipredEffectLabel(row)
    label[is.na(label)] <- pars[p]
    timat[p,] <- ifelse(!.ctTipredEffectActive(row), 0,
      ifelse(is.na(value), paste0(label,'_',predictors), value))
  }
  return(timat)
}

# The row of the parameter distribution each process's initial state has: its
# T0MEANS parameter, or a name of its own where the cell holds none, or an
# expression. Processes sharing a parameter share its row where the parameter
# varies (`varying`); otherwise only their mean is shared, and one row between
# them showed one initial variance for all.
ctModelLatexT0Labels <- function(ctm, varying=character()){
  nlatent <- ctm$n.latent
  labels <- paste0('T0MEANS_', ctm$latentNames[seq_len(nlatent)])
  t0pars <- ctm$pars[ctm$pars$matrix %in% 'T0MEANS' &
      ctm$pars$row <= nlatent & ctm$pars$col == 1,,drop=FALSE]
  t0pars <- t0pars[match(seq_len(nlatent), t0pars$row),,drop=FALSE]
  # 'stationary' is a setting several processes can share, not a parameter: as
  # a label it merged their rows into one.
  t0names <- as.character(t0pars$param)
  named <- !is.na(t0names) & nzchar(t0names) & !t0names %in% 'stationary' &
    !grepl('[^A-Za-z0-9_.]', t0names)
  shared <- t0names %in% t0names[named & duplicated(t0names)]
  named <- named & (!shared | t0names %in% varying)
  labels[named] <- t0names[named]
  labels
}

ctModelLatexT0DisplayCov <- function(t0var, covmattransform=NULL){
  t0var <- as.matrix(t0var)
  d <- nrow(t0var)
  if(d < 1) return(matrix(numeric(0), 0, 0))
  tf <- if(is.null(covmattransform)) 'rawcorr' else as.character(covmattransform)[1]
  num <- suppressWarnings(matrix(as.numeric(t0var), nrow=d, ncol=d))
  # Only the diagonal and below are read by the model's construction.
  num[upper.tri(num)] <- 0
  fixedzero <- .ctCovZeroCells(num)

  # Every cell a number: the covariance the model's construction gives them.
  if(!anyNA(num)) return(.ctCovForward(num, tf, fixedzero))

  # Some cells are parameters: a covariance is shown as zero only where the
  # construction makes it zero whatever the parameters are, found by building
  # the covariance at two arbitrary sets of positive values for them.
  free <- is.na(num)
  zero <- matrix(TRUE, d, d)
  for(k in c(1.3, 2.9)){
    cells <- num
    cells[free] <- 0.4 + 0.5 * abs(sin(k * seq_len(sum(free))))
    cov <- .ctCovForward(cells, tf, fixedzero)
    sdprod <- sqrt(outer(diag(cov), diag(cov)))
    zero <- zero & is.finite(cov) & abs(cov) <= 1e-8 * sdprod
  }

  out <- matrix(paste0('T0cov_', pmax(row(zero),col(zero)), '_', pmin(row(zero),col(zero))), d, d)
  # The initial covariance of processes that start from their stationary
  # distribution has no parameters of its own.
  stationary <- diag(t0var) %in% 'stationary'
  out[outer(stationary, stationary, '&')] <- 'stationary'
  out[zero] <- 0
  dimnames(out) <- dimnames(t0var)
  out
}

# The latents that start from their stationary distribution: `mean`, those
# whose T0MEANS cell is 'stationary'; `cov`, the T0VAR cells (lower triangle)
# that are; `full`, every initial condition. A model names the cells; a fit's
# cells hold placeholders, and its model carries the marks ctFit's setup left:
# `stationary` for all of them, `t0stationary` for single cells
# (`.ctStationaryElements()`), whose T0VAR blocks are marked throughout.
.ctLatexStationaryMarks <- function(ctm) {
  nl <- ctm$n.latent
  cov <- matrix(FALSE, nl, nl)
  out <- list(mean = logical(nl), cov = cov, full = FALSE)
  if(!nl) return(out)
  if(isTRUE(as.logical(ctm[['stationary']]))) {
    out$mean[] <- TRUE
    out$cov[lower.tri(cov, diag = TRUE)] <- TRUE
  } else if(!is.null(ctm[['t0stationary']])) {
    s <- ctm[['t0stationary']]
    out$mean <- as.logical(s$means)[seq_len(nl)]
    block <- as.integer(s$block)[seq_len(nl)]
    out$cov <- outer(block, block, '==') & outer(block > 0, block > 0, '&') &
      lower.tri(cov, diag = TRUE)
  } else {
    p <- ctm$pars
    mark <- p$param %in% 'stationary' & p$row <= nl & p$col <= nl
    out$mean[p$row[mark & p$matrix %in% 'T0MEANS']] <- TRUE
    v <- mark & p$matrix %in% 'T0VAR' & p$row >= p$col
    out$cov[cbind(p$row[v], p$col[v])] <- TRUE
  }
  out$mean[is.na(out$mean)] <- FALSE
  out$full <- all(out$mean) && all(out$cov[lower.tri(cov, diag = TRUE)])
  out
}

ctModelLatexAugmentT0 <- function(popmeans, popcov, timat, ctm,
  t0means=NULL, t0cov=NULL, latentPopNames=NULL, t0covIsTotal=FALSE){
  
  nlatent <- ctm$n.latent
  if(nlatent < 1) return(list(popmeans=popmeans, popcov=popcov, timat=timat))
  labels <- ctModelLatexT0Labels(ctm, rownames(popcov))
  if(is.null(t0means)) t0means <- as.matrix(ctm$T0MEANS)[seq_len(nlatent),1]
  if(is.null(t0cov)) t0cov <- ctModelLatexT0DisplayCov(
    as.matrix(ctm$T0VAR)[seq_len(nlatent), seq_len(nlatent), drop=FALSE],
    covmattransform=ctm$covmattransform)
  t0cov <- as.matrix(t0cov)
  
  labelsInPopcov <- labels %in% rownames(popcov)
  
  pars <- unique(c(rownames(popcov), labels))
  newpopcov <- matrix(0, length(pars), length(pars), dimnames=list(pars, pars))
  if(nrow(popcov) > 0) {
    ii <- match(rownames(popcov), rownames(newpopcov))
    newpopcov[ii, ii] <- popcov
  }
  if(t0covIsTotal) {
    newpopcov[labels, labels] <- t0cov[seq_len(nlatent), seq_len(nlatent), drop=FALSE]
  } else if(any(!labelsInPopcov)){
    missingLabels <- labels[!labelsInPopcov]
    missingIndex <- which(!labelsInPopcov)
    newpopcov[missingLabels, missingLabels] <- t0cov[missingIndex, missingIndex, drop=FALSE]
  }
  
  if(!is.null(latentPopNames) && length(latentPopNames) > 0 &&
      nrow(t0cov) >= nlatent + length(latentPopNames)){
    for(pi in seq_along(latentPopNames)){
      pname <- latentPopNames[pi]
      if(pname %in% rownames(newpopcov)){
        newpopcov[labels, pname] <- t0cov[seq_len(nlatent), nlatent + pi]
        newpopcov[pname, labels] <- t0cov[nlatent + pi, seq_len(nlatent)]
      }
    }
  }
  popcov <- newpopcov
  
  if(length(popmeans) > 0){
    newpopmeans <- rep(NA, nrow(popcov))
    names(newpopmeans) <- rownames(popcov)
    oldnames <- names(popmeans)
    if(is.null(oldnames)) oldnames <- rownames(popcov)[seq_along(popmeans)]
    oldmatch <- match(oldnames, names(newpopmeans))
    newpopmeans[oldmatch[!is.na(oldmatch)]] <- popmeans[!is.na(oldmatch)]
    # Only for an initial state without a mean above: where the distribution is
    # on the raw scale a varying one has its raw mean there, beside the raw
    # covariance, and T0MEANS holds the transformed value.
    unset <- is.na(newpopmeans[labels])
    newpopmeans[labels[unset]] <- t0means[unset]
    popmeans <- newpopmeans
  }
  
  if(nrow(timat) > 0){
    newtimat <- matrix(0, nrow(popcov), ncol(timat),
      dimnames=list(rownames(popcov), colnames(timat)))
    newtimat[rownames(timat),] <- timat
    timat <- newtimat
  }
  
  list(popmeans=popmeans, popcov=popcov, timat=timat)
}


texPrep <- function(x){ #replaces certain characters with tex safe versions
  x <- gsub('_', '\\_',x,fixed=TRUE)
  gsub('^', '\\textasciicircum{}',x,fixed=TRUE)
}

# A number as the equations show it: `digits` decimals, or `digits` significant
# digits where it is below 1, so that an estimate does not read as a fixed 0.
# Raw scale covariances are of the order of 0.001 under ctsem's default
# transforms. `digits = NULL` keeps a number as the user wrote it. Text that is
# not a number is returned as it is.
.ctLatexNumber <- function(x, digits=3) {
  out <- as.character(x)
  value <- suppressWarnings(as.numeric(out))
  for(i in which(is.finite(value))) {
    v <- value[i]
    if(!is.null(digits)) {
      if(abs(v) < 1e-9) v <- 0
      v <- if(abs(v) < 1) signif(v, digits) else round(v, digits)
    }
    plain <- format(v, scientific=FALSE, digits=15, trim=TRUE)
    if(v != 0 && abs(v) < 10^-(if(is.null(digits)) 4 else digits)) {
      power <- floor(log10(abs(v)))
      size <- format(signif(v/10^power, if(is.null(digits)) 15 else digits), digits=15)
      plain <- paste0(if(size %in% '-1') '-' else if(!size %in% '1') paste0(size, ' \\cdot '),
        '10^{', power, '}')
      out[i] <- plain
    } else if(!is.null(digits) || grepl('[eE]', out[i])) out[i] <- plain
  }
  if(is.matrix(x)) out <- matrix(out, nrow(x), ncol(x), dimnames=dimnames(x)) else
    names(out) <- names(x)
  out
}

# The symbol an element of a model matrix has in these equations, for a cell
# that refers to one, as the cells `driftScaled` writes refer to DRIFT[1,1].
.ct_latex_matrix_symbols <- c(DRIFT='\\vect{A}', CINT='\\vect{b}',
  TDPREDEFFECT='\\vect{M}', LAMBDA='\\vect{\\Lambda}', MANIFESTMEANS='\\vect{\\tau}')

# An expression as math: function names upright, names as text, products as
# dots, and comparisons and logic as symbols. `known` is a named character
# vector of names that stand for something else, a number or a symbol; the
# latent processes are eta_k, the predictors their own names, by name or by
# place, and a smooth of a state, s(x, k = 10), the function alone, by its
# name where it has one, with a prime for its slope, ds(). Every
# expression the equations show is written here: a model's cells, a fit's, and
# the transforms.
.ctLatexMath <- function(expression, known=character(), latentNames=character(),
  TDpredNames=character(), TIpredNames=character(), digits=NULL) {
  if(length(expression) != 1 || is.na(expression) || !nzchar(expression)) return(expression)
  text <- function(x) paste0('\\text{', texPrep(x), '}')
  parsed <- try(parse(text=expression, keep.source=FALSE), silent=TRUE)
  if(inherits(parsed, 'try-error') || length(parsed) != 1) return(text(expression))
  infix <- c('*'=' \\cdot ', '/'='/', '<'='<', '>'='>', '<='=' \\leq ', '>='=' \\geq ',
    '=='='=', '!='=' \\neq ', '%%'=' \\bmod ', '&&'=' \\wedge ', '&'=' \\wedge ',
    '||'=' \\vee ', '|'=' \\vee ')
  bracket <- function(x, when=TRUE) if(when) paste0('(', x, ')') else x
  negative <- function(x) startsWith(x, '-')
  place <- function(k, names, other) {
    at <- suppressWarnings(as.integer(k))
    if(is.na(at) || at > length(names)) paste0('\\text{', other, '}_{', k, '}') else text(names[at])
  }
  element <- function(of, at) {
    if(of %in% 'state') return(paste0('\\eta_{', at, '}'))
    if(of %in% 'tdpreds') return(place(at[length(at)], TDpredNames, 'TD'))
    if(of %in% 'tipreds') return(place(at[length(at)], TIpredNames, 'TI'))
    symbol <- .ct_latex_matrix_symbols[of]
    paste0(if(is.na(symbol)) text(of) else symbol, '_{', paste(at, collapse=','), '}')
  }
  show <- function(e) {
    # A transform's own constant is never shown as 0, however small.
    if(is.numeric(e)) return(.ctLatexNumber(e, if(abs(e) >= 1e-9) digits))
    if(!is.call(e)) {
      x <- as.character(e)
      if(x %in% names(known)) return(known[[x]])
      if(x %in% latentNames) return(paste0('\\eta_{', match(x, latentNames), '}'))
      return(text(x))
    }
    f <- paste(deparse(e[[1L]], backtick=FALSE), collapse='')
    if(f %in% '[') return(element(deparse(e[[2L]]),
      vapply(as.list(e)[-(1:2)], deparse, character(1))))
    if(f %in% c('s','ds')) {
      named <- e[['name']]
      return(paste0('\\mathrm{', texPrep(if(is.null(named)) 's' else as.character(named)), '}',
        if(f %in% 'ds') "'", '(', if(length(e) > 1L) show(e[[2L]]), ')'))
    }
    x <- vapply(as.list(e)[-1L], show, character(1))
    # An estimate in the place of a name can be negative, or a product with a
    # power of ten, where the name needed no brackets.
    product <- vapply(as.list(e)[-1L], function(a) !is.call(a), TRUE) &
      grepl(' ', x, fixed=TRUE)
    if(f %in% '(') return(bracket(x))
    if(f %in% '!') return(paste0('\\neg ', x))
    if(f %in% c('+','-') && length(x) == 1L)
      return(if(f %in% '+') x else paste0('-', bracket(x, negative(x))))
    if(f %in% '+') return(paste0(x[1L], if(!negative(x[2L])) '+', x[2L]))
    if(f %in% '-') return(paste0(x[1L], '-', bracket(x[2L], negative(x[2L]))))
    if(f %in% '^') {
      power <- e[[3L]]
      while(is.call(power) && identical(power[[1L]], as.name('('))) power <- power[[2L]]
      return(paste0(bracket(x[1L], negative(x[1L]) || product[1L]), '^{', show(power), '}'))
    }
    if(f %in% names(infix)) return(paste0(x[1L], infix[[f]],
      bracket(x[2L], negative(x[2L]) || (f %in% '/' && product[2L]))))
    paste0('\\mathrm{', texPrep(f), '}(', paste(x, collapse=', '), ')')
  }
  show(parsed[[1L]])
}

# A model's cells, with those written as expressions as math. A cell that
# holds a parameter keeps its label, unless the transform reads something
# besides the parameter, which is then part of the model the label hides.
.ctLatexModelCells <- function(mats, model) {
  pars <- model$pars
  variables <- c(model$latentNames, model$TDpredNames, model$TIpredNames)
  for(r in seq_len(nrow(pars))) {
    label <- as.character(pars$param[r])
    if(!is.na(pars$value[r]) || is.na(label)) next
    transform <- as.character(pars$transform[r])
    if(!grepl('[^A-Za-z0-9_.]', label) && !label %in% variables &&
        !any(.ctSpecBareNames(transform) %in% variables) &&
        !grepl('(state|preds)\\s*\\[', transform)) next
    mi <- as.character(pars$matrix[r])
    mats[[mi]][pars$row[r], pars$col[r]] <- .ctLatexMath(
      .ctLatexCellExpression(pars, mi, pars$row[r], pars$col[r]),
      latentNames=model$latentNames, TDpredNames=model$TDpredNames,
      TIpredNames=model$TIpredNames)
  }
  mats
}

# Rendering a fitted model's context-dependent cells ---------------------------
#
# For an ordinary cell, substituting the fitted number is exactly right. For a
# cell written as an expression referencing a latent process or a time dependent
# predictor it is not: collapsing `-log1p(exp(dr11)) * eta2` to a single number
# produces the equation of a *linear* model, and a reader documenting a
# nonlinear fit from this output would publish the wrong model.
#
# So such a cell keeps its structure and loses only its labels: each free
# parameter is replaced by its estimated value, latent references become
# subscripted etas and TD predictor references keep their names. The result
# reads as the model that was fitted -- numbers where the estimates are,
# structure where the structure is.

# The estimated raw value of every free parameter, by name. Raw, not
# transformed: inside a cell expression a parameter appears before its
# transform has been applied, so the transformed value would be wrong there.
.ctLatexRawEstimates <- function(fit, e = NULL) {
  if (inherits(fit, 'ctJuliaFit')) {
    cells <- .ctBackendFreeParameterCells(fit)
    # A stated population mean (R/ctFixedPopMeans.R) is a value the cell
    # reads, past the free parameters.
    values <- .ctBackendRawFull(fit, as.numeric(fit$estimate$raw))[cells$parnumber]
    names(values) <- .ctBackendParameterNames(cells)
    return(values[!is.na(names(values))])
  }
  if (is.null(e)) e <- ctExtract(fit)
  values <- as.numeric(ctCollapse(e$rawpopmeans, 1, mean))
  names(values) <- getparnames(fit)
  values[!is.na(names(values))]
}

# Every model matrix with the fit's estimates in it: a number in each cell,
# except the cells written as expressions over the state or a predictor, which
# keep their structure and lose only their labels.
#
# Shared by the two backend branches of ctModelLatex(). They differ only in
# where the four inputs come from -- the matrices, the pop_* arrays, the
# parameter table and the context cells -- so only that differs, and the
# substitution itself is written once. The numbers of the other cells are left
# as they are: the initial covariance is computed from them.
.ctLatexFillEstimates <- function(ctmodelmats, e, pars, contextcells, estimates,
  latentNames, TDpredNames, digits, TIpredNames=character()) {

  isContextCell <- function(mi,i,j) !is.null(contextcells) &&
    any(contextcells$matrix %in% mi & contextcells$row %in% i & contextcells$col %in% j)

  # A PARS cell in another cell's expression, by name or by place, stands for
  # that cell's value, its own transform applied, which is the PARS matrix's
  # estimate. The raw estimate there showed `jumpsd * shock`, with jumpsd a PARS
  # cell under log1p_exp, as -0.206 times shock where the effect was 0.6 times
  # it. A PARS cell that itself reads a state has no one value.
  if(!is.null(e[['pop_PARS']])){
    parsmean <- as.matrix(ctCollapse(e[['pop_PARS']],1,mean))
    for(r in which(pars$matrix %in% 'PARS')){
      i <- pars$row[r]; j <- pars$col[r]
      if(i > nrow(parsmean) || j > ncol(parsmean) || isContextCell('PARS',i,j)) next
      label <- as.character(pars$param[r])
      if(label %in% names(estimates)) estimates[[label]] <- parsmean[i,j]
      estimates[.ctLatexParsName(i,j)] <- parsmean[i,j]
    }
  }
  known <- .ctLatexNumber(estimates, digits)

  for(mi in names(ctmodelmats)){
    # A matrix the backend does not report leaves its expressions in place,
    # rather than taking the whole document down on a NULL.
    if(is.null(e[[paste0('pop_',mi)]])) next
    mimean <- ctCollapse(e[[paste0('pop_',mi)]],1,mean)
    for(i in 1:nrow(ctmodelmats[[mi]])){
      for(j in 1:ncol(ctmodelmats[[mi]])){
        ctmodelmats[[mi]][i,j] <- if(isContextCell(mi,i,j))
          .ctLatexMath(.ctLatexCellExpression(pars,mi,i,j,names(known)), known,
            latentNames, TDpredNames, TIpredNames) else mimean[i,j]
      }
    }
  }
  ctmodelmats
}

# The name a PARS cell's value goes by in `.ctLatexMath()`.
.ctLatexParsName <- function(i, j) paste0('PARS.', i, '.', j)

# The expression a cell was actually written as.
#
# Two spec syntaxes reach the same place. A bare expression lives in `param`
# and `listOfMatrices` already returns it. A `name | transform` cell keeps only
# the name there, with the expression in `transform` and the name written as
# `param` inside it -- so the expression has to be reassembled before it can be
# rendered, or the cell collapses to a single estimate again.
.ctLatexCellExpression <- function(pars, mi, i, j, known=character()) {
  row <- which(pars$matrix %in% mi & pars$row %in% i & pars$col %in% j)
  if (!length(row)) return(NA_character_)
  row <- row[1L]
  transform <- pars$transform[row]
  written <- !is.na(transform) && nzchar(as.character(transform)) &&
    is.na(suppressWarnings(as.numeric(transform)))
  if (written) return(.ctLatexResolvePARS(gsub('\\bparam\\b',
    as.character(pars$param[row]), as.character(transform), perl = TRUE), pars, known))
  .ctLatexResolvePARS(as.character(pars$param[row]), pars, known)
}

# `PARS[i,j]` referred to by what is in that cell.
#
# A cell may hold a parameter in the PARS matrix and reference it from the
# dynamics, and ctModelStatesAndPARS rewrites the name into that coordinate
# before either backend sees the model -- so a julia fit's parameter table
# spells `dr11 * (1 + 0.2 * eta2)` as `PARS[1,1] * (1 + 0.2 * state[2])`, while
# the stan branch reads the base model and still sees `dr11`. Left alone the
# coordinate renders as the literal text `PARS[1,1]`, which nothing in the
# equations defines.
#
# The cell's value where the fit has one (`known`, by `.ctLatexParsName()`);
# else its label or number; and the expression of a cell that holds one, in
# brackets, whose own references are resolved in turn.
.ctLatexResolvePARS <- function(expression, pars, known=character()) {
  rows <- which(pars$matrix %in% 'PARS')
  for (pass in seq_along(rows)) {
    if (length(expression) != 1 || is.na(expression) ||
        !grepl('\\bPARS\\s*\\[', expression, perl = TRUE)) return(expression)
    for (row in rows) {
      label <- as.character(if (is.na(pars$value[row])) pars$param[row] else pars$value[row])
      value <- .ctLatexParsName(pars$row[row], pars$col[row])
      if (value %in% known) label <- value
      if (is.na(label)) next
      reference <- paste0('\\bPARS\\s*\\[\\s*', pars$row[row], '\\s*,\\s*',
        pars$col[row], '\\s*\\]')
      if (grepl('[^A-Za-z0-9_.]', label) &&
          !grepl(paste0('^\\s*', reference, '\\s*$'), expression, perl = TRUE))
        label <- paste0('(', label, ')')
      expression <- gsub(reference, gsub('\\', '\\\\', label, fixed = TRUE),
        expression, perl = TRUE)
    }
  }
  expression
}

# The cells written as expressions that read a parameter of the parameter
# distribution (`popnames`), as a CINT that `driftScaled` writes reads its
# PARS cell. In a fit they keep their expression, with the estimates in place
# of the parameters: the number alone is the cell at the population-level
# values, and nothing tied it to the parameter's distribution. A cell that is the
# parameter and its transform is a number, as the transforms line ties it.
.ctLatexDistributionCells <- function(pars, popnames) {
  out <- data.frame(matrix = character(), row = integer(), col = integer(),
    kind = character(), stringsAsFactors = FALSE)
  if(!length(popnames) || is.null(pars)) return(out)
  for(r in which(is.na(pars$value) & !is.na(pars$param) & !pars$matrix %in% 'PARS')) {
    expression <- .ctLatexResolvePARS(as.character(pars$param[r]), pars)
    if(!grepl('[^A-Za-z0-9_.]', expression) ||
        !any(.ctSpecBareNames(expression) %in% popnames)) next
    out[nrow(out) + 1L, ] <- list(as.character(pars$matrix[r]), pars$row[r],
      pars$col[r], 'parameter')
  }
  out
}

# The entries of a matrix as math: a name as text, anything that is already
# math, and a number, as it is.
ctModelLatexMathElement <- function(x){
  x <- .ctLatexNumber(x, digits=NULL)
  istext <- is.na(suppressWarnings(as.numeric(x))) & grepl('[A-Za-z]',x) &
    !grepl('\\',x,fixed=TRUE)
  x[istext] <- paste0('\\text{',texPrep(x[istext]),'}')
  x
}

# A named covariance placed into a wider set of parameters, zero elsewhere.
#
# Every source of a covariance here covers some of the parameters and not
# others -- one random-effect level, the covariate effects, the initial state --
# and they are shown as one distribution over the union of them.
.ctLatexExpandCov <- function(cov, pars) {
  out <- matrix(0, length(pars), length(pars), dimnames=list(pars,pars))
  index <- match(rownames(cov), pars)
  keep <- !is.na(index)
  out[index[keep], index[keep]] <- cov[keep, keep, drop=FALSE]
  out
}

# A level's symbolic covariance labelled by where its entries sit in the
# displayed matrix, so `Cov_3_2` is row 3 and column 2 of what the reader sees.
# Only the level's own labels: an initial state's T0VAR entry merged into the
# subject level keeps its own text.
.ctLatexRelabelCov <- function(cov, label) {
  islabel <- matrix(startsWith(as.character(cov), paste0(label, '_')), nrow(cov))
  i <- pmax(row(cov), col(cov)); j <- pmin(row(cov), col(cov))
  cov[islabel] <- paste0(label, '_', i[islabel], '_', j[islabel])
  cov
}

# The parameters a covariance spans: rows with anything other than zero.
.ctLatexNonzeroRows <- function(cov) {
  if(!length(cov)) return(character())
  zero <- matrix(suppressWarnings(as.numeric(cov)) %in% 0, nrow(cov))
  rownames(cov)[rowSums(!zero) > 0]
}

# What tform{} in the parameter distribution does to each of its rows: the
# transform of the parameter's cell in `model`, as written there with `param`
# for the raw value, and `param` alone for a row of `pars` that is not in
# `raw`, an initial state shown on its own scale. Named by parameter. NULL
# where a transform is not an expression, or the model is not there, as in an
# old fit.
.ctLatexTransforms <- function(model, pars, raw) {
  if(is.null(model[['pars']])) return(NULL)
  transform <- rep('param', length(pars))
  israw <- pars %in% raw
  transform[israw] <- as.character(
    model[['pars']]$transform[.ctParamRows(model, pars[israw])])
  if(anyNA(transform) || any(!is.na(suppressWarnings(as.numeric(transform)))))
    return(NULL)
  stats::setNames(transform, pars)
}

# The parameter distribution: the first line of the equations.
#
# One level is a normal over the parameters, as it always was. With grouping
# levels above the subject each level is a term of its own -- a deviation
# vector over the parameters, zero where a parameter does not vary at that
# level -- and a line below gives that level's covariance over the parameters
# it does vary. One covariance per level padded out to every parameter showed
# the levels too, as matrices mostly of zeros in which they were hard to find.
# Subscripts follow the nesting: a parameter is phi_ij for subject i in group
# j, and the group's deviation is u_j. `members` names what each level spans,
# subject first, read before the covariances were widened: an estimated
# variance can round to zero. A parameter with covariate effects and no random
# effect at any level is a function of the covariates, and is shown on a line
# of its own below the distribution, for the same reason. `relabel` numbers a
# model's symbolic entries by their place in the matrix shown.
#
# `transforms`, named by parameter, say what each parameter is of its raw
# value, where the distribution is on the raw scale: `tform` alone does not
# say what the distribution of a parameter is. `shown` places them:
# 'inline' writes each row of phi (or psi) as its transform of the same row of
# phi-tilde, the raw vector the line distributes, so a parameter and its
# transform share a row; 'below' lists them below the distribution of r, the
# parameter's raw
# value, with parameters that share a transform on one line; 'none', or no
# transforms, keeps tform{}. `initial`: whether the initial states are in the
# distribution too.
.ctLatexPopulationBlock <- function(popcov, extracov, popmeans, timat, members,
  ctmodel, linearise, relabel, transforms=NULL, initial=TRUE, shown='inline',
  digits=3) {
  if(linearise) transforms <- NULL
  inline <- !is.null(transforms) && shown %in% 'inline'
  below <- !is.null(transforms) && shown %in% 'below'
  rel <- ifelse(linearise, "\\approx", "\\sim")
  open <- ifelse(linearise || inline, "", "\\textrm{tform}\\left\\{")
  close <- ifelse(linearise || inline, "", "\\right\\}")

  # The parameters with a random effect first, then those the covariates
  # alone give.
  all <- colnames(popcov)
  random <- all[all %in% c(unlist(members),
    unlist(lapply(c(list(popcov), extracov), .ctLatexNonzeroRows)))]
  given <- setdiff(all, random)
  at <- match(c(random, given), all)
  popmeans <- popmeans[at]
  randommeans <- popmeans[seq_along(random)]
  givenmeans <- popmeans[length(random) + seq_along(given)]
  popcov <- popcov[random, random, drop=FALSE]
  extracov <- lapply(extracov, function(cov) cov[random, random, drop=FALSE])

  # Inline: parameters `p`, the vector `name` of \vect{`sym`}, as their
  # transforms of the rows of its raw vector, the same name with a tilde, then
  # that vector and what gives it.
  ofraw <- function(p, sym, name, relation) if(!inline) relation else paste0("= ",
    bmatrix(matrix(vapply(seq_along(p), function(k) .ctLatexMath(transforms[[p[k]]],
      c(param=paste0('\\tilde{', sym, '}_{', k, '}')), digits=digits), character(1))),
      nottext=TRUE), ", \\quad ",
    sub(paste0('\\vect{', sym, '}'), paste0('\\tilde{\\vect{', sym, '}}'), name, fixed=TRUE),
    " ", relation)

  # The covariate effects on `rows`, without the covariates that have none there.
  beta <- function(rows, z) {
    if(!nrow(timat) || !length(rows)) return("")
    b <- timat[rows,,drop=FALSE]
    zero <- matrix(suppressWarnings(as.numeric(b)) %in% 0, nrow(b))
    b <- b[, colSums(!zero) > 0, drop=FALSE]
    if(!ncol(b)) return("")
    paste0(" + \\underbrace{",bmatrix(b),
    "}_{\\vect{",ifelse(linearise,"\\hat",""),"\\beta}}","
  \\underbrace{
    ",bmatrix(matrix(colnames(b))),"}_{\\vect{z}",z,"}")
  }
  head <- paste0("\\parbox{10em}{\\centering{", if(initial) "Initial\\linebreak and subject" else "Subject",
    "\\linebreak parameter\\linebreak distribution:}}
             &")
  # Without transforms listed, a blank row before the next block, as after them.
  tform <- " \\\\"
  if(below){
    listed <- vapply(transforms[c(random, given)], function(tf)
      .ctLatexMath(tf, c(param='r'), digits=digits), character(1))
    groups <- split(names(listed), factor(listed, levels=unique(listed)))
    tform <- paste0(" \\\\
  \\parbox{10em}{\\centering{Parameter\\linebreak transforms:}}
  &\\begin{aligned}", paste0(vapply(groups, function(p)
      paste0('\\text{', texPrep(p), '}', collapse=', '), character(1)),
      " &= ", names(groups), collapse=" \\\\ "), "\\end{aligned} \\\\ \\\\")
  }
  rowNames <- function(p, sub) bmatrix(matrix(paste0('\\text{', texPrep(p), '}_', sub)), nottext=TRUE)
  # The parameters the covariates give, `sub` and `z` the subscripts of the
  # parameters and covariates. After the distribution where there is one.
  givenline <- function(sub, psi, z) if(!length(given)) "" else paste0(
    if(length(random)) " \\\\
  ", "\\parbox{10em}{\\centering{Parameters\\linebreak given by\\linebreak covariates:}}
  &\\underbrace{", rowNames(given, sub), "}_{", psi, "} ",
    ofraw(given, '\\psi', psi, ifelse(linearise, "\\approx", "=")),
    open, " ", bmatrix(givenmeans), beta(given, z), close, " \\\\")

  if(!length(extracov)) return(paste0(
    if(length(random)) paste0(head, "\\underbrace{",
    rowNames(random, 'i'),"
            }_{\\vect{\\phi}(i)} ", ofraw(random, '\\phi', '\\vect{\\phi}(i)', rel),
    open, " \\mathrm{N} \\left(
              ",bmatrix(randommeans),", ", bmatrix(popcov)," \\right) ", beta(random, ""),
      close, " \\\\"),
    givenline('i', "\\vect{\\psi}(i)", ""), tform))

  levels <- c(if(is.null(ctmodel$subjectIDname)) 'subject' else
    as.character(ctmodel$subjectIDname), names(extracov))
  index <- c('i','j','k','l','m','n','o','p')[seq_along(levels)]
  sub <- vapply(seq_along(levels), function(l)
    paste(index[l:length(levels)], collapse = ''), character(1))
  covs <- c(list(popcov), extracov)
  prefix <- paste0(ifelse(linearise, '', 'raw'),
    c('PCov', paste0('Cov', names(extracov))))
  u <- function(p) paste0('u_{\\text{', texPrep(p), '}}')
  terms <- character()
  lines <- character()
  for(l in seq_along(levels)){
    spans <- random[random %in% union(members[[l]], .ctLatexNonzeroRows(covs[[l]]))]
    if(!length(spans)) next
    name <- paste0("\\vect{u}^{\\textrm{", texPrep(levels[l]), "}}_{", sub[l], "}")
    terms <- c(terms, paste0(" + \\underbrace{",
      bmatrix(matrix(ifelse(random %in% spans, u(random), "0")), nottext=TRUE),
      "}_{", name, "}"))
    level <- covs[[l]][spans, spans, drop=FALSE]
    if(relabel) level <- .ctLatexRelabelCov(level, prefix[l])
    lines <- c(lines, paste0("\\underbrace{", bmatrix(matrix(u(spans)), nottext=TRUE),
      "}_{", name, "} \\sim \\mathrm{N} \\left( \\mathbf{0}, ", bmatrix(level),
      " \\right) \\\\"))
  }
  nesting <- paste0(index, "\\textrm{: ", texPrep(levels), "}",
    collapse = "\\textrm{, within }")
  paste0(head, "\\underbrace{", rowNames(random, paste0("{", sub[1], "}")),
    "}_{\\vect{\\phi}_{", sub[1], "}} ", ofraw(random, '\\phi',
      paste0("\\vect{\\phi}_{", sub[1], "}"), if(inline) "=" else rel),
    open, " \\underbrace{",
    bmatrix(randommeans), "}_{\\vect{\\mu}}", paste(terms, collapse = ""),
    beta(random, paste0("_{", sub[1], "}")), close, " \\\\
  \\parbox{10em}{\\centering{Random effects\\linebreak by level:}}
  &", paste(lines, collapse = "
  &"), "
  &", nesting, " \\\\", givenline(paste0("{", sub[1], "}"), paste0("\\vect{\\psi}_{", sub[1], "}"),
    paste0("_{", sub[1], "}")), tform)
}

# The observation error's distribution, with the cells of its covariance
# matrix Theta beside it and `name` under them.
.ctLatexErrorLine <- function(cells, name=NULL) {
  paste0("\\vect{\\epsilon}(t) \\sim \\mathrm{N}\\left(\\mathbf{0}, \\vect{\\Theta}\\right), \\quad \\vect{\\Theta} = ",
    if(is.null(name)) cells else paste0("\\underbrace{", cells, "}_\\textrm{", name, "}"))
}

# A covariance matrix's cells: the covariance itself, or cov{} of the cells as
# specified.
.ctLatexCovCells <- function(cells, covariance) {
  shown <- bmatrix(cells)
  if(covariance) shown else paste0("\\mathrm{cov}\\left\\{", shown, "\\right\\}")
}

bmatrix = function(x, digits=NULL,nottext=FALSE, ...) {
  if(!is.null(x)){
    if(!nottext) x <- ctModelLatexMathElement(x)
    x=as.matrix(x)
    
    out=c()
    for(i in 1:nrow(x)){
      for(j in 1:ncol(x)){
        out=c(out,x[i,j])
        if(j!=ncol(x)) out=c(out,paste0(' & '))
        if(j==ncol(x) & i!=nrow(x)) out=c(out,paste0('\\\\ \n'))
        if(j==ncol(x) & i==nrow(x)) out=c(out, '\n')
      }
    }
    
    out = paste0("\\begin{bmatrix}\n",
      paste0(out,collapse=''),
      "\\end{bmatrix}",collapse='')
  } else out=""
  return(out)
}

# Values drawn at each row (ctModel's TDrandom, R/ctTDrandom.R) ---------------
#
# The model holds a value as a time dependent predictor, and after the values
# one more that marks the rows of the data. The equations show a value where
# it acts: in the cells that read it, by its name, and beside the observed
# predictors where it has an effect on the processes. A value with no such
# effect, and the mark, are not inputs to the dynamics and are left out of
# them. A value that names manifest variables is in their cells of the
# measurement equations, as a value a cell reads is in its cell: with z the
# value, (1 - z) times the cell as specified plus z times what the value
# makes it. A block of its own gives each value's distribution.

# The model with its time dependent predictors as the dynamics show them: those
# with an effect on the processes, observed or drawn. One that only cells of
# other matrices read is shown in those cells. Whether an effect is there is
# the specification's, since an estimate can round to zero.
.ctLatexTDpredShown <- function(ctmodel) {
  names <- ctmodel[['TDpredNames']]
  effect <- ctmodel[['TDPREDEFFECT']]
  if (!length(names) || is.null(effect) || NCOL(effect) != length(names) ||
      is.null(ctmodel[['pars']])) return(ctmodel)
  effect <- as.matrix(effect)
  cells <- ctmodel$pars[ctmodel$pars$matrix %in% 'TDPREDEFFECT', , drop = FALSE]
  acting <- cells$col[is.na(cells$value) | cells$value != 0]
  keep <- seq_along(names) %in% acting & !names %in% .ctTDrandomMarkName
  ctmodel$TDPREDEFFECT <- effect[, keep, drop = FALSE]
  ctmodel$TDpredNames <- names[keep]
  ctmodel$n.TDpred <- sum(keep)
  ctmodel
}

# What the values that name manifest variables make of them, one entry a
# value and variable in the order written: the variable and its type, the
# value's name, the component's body (1 the variable itself with a shifted
# intercept and replaced cells, 2 a uniform density, 3 all mass at `value`),
# `cell`, the text of its shift (body 1) or of the longest response time (a
# choice and response time's uniform), and the cells it replaces with their
# texts, all from the variable's row of MIXTURE. NULL without such values.
.ctLatexComponentParts <- function(ctmodel) {
  values <- .ctTDrandomValues(ctmodel)
  comp <- .ctMixtureComponents(ctmodel)
  if (is.null(values) || is.null(comp) || is.null(ctmodel[['MIXTURE']])) return(NULL)
  cells <- as.matrix(ctmodel[['MIXTURE']])
  lapply(seq_len(nrow(comp)), function(k) {
    i <- comp$manifest[k]
    type <- as.integer(ctmodel$manifesttype[i])
    replaced <- NULL
    if (comp$body[k] == 1L && length(comp$pos[[k]])) {
      allowed <- .ctMixtureCells(type, i)
      r <- allowed[match(comp$pos[[k]], allowed$pos), , drop = FALSE]
      replaced <- data.frame(field = r$field, name = r$name,
        text = as.character(cells[i, comp$col[[k]]]), stringsAsFactors = FALSE)
    }
    list(manifest = i, type = type, body = comp$body[k], value = comp$value[k],
      name = values$name[comp$source[k]],
      cell = if (comp$cellcol[k] > 0L) as.character(cells[i, comp$cellcol[k]]),
      replaced = replaced)
  })
}

# The block for the values drawn at each row: each value's distribution, a
# binary one's proportion from its cell of TDRANDOM. "" without values.
ctModelLatexDrawnBlock <- function(ctmodel, matrixnames=TRUE){
  values <- .ctTDrandomValues(ctmodel)
  if (is.null(values)) return("")
  proportion <- ctmodel[['TDRANDOM']]
  distribution <- vapply(seq_len(nrow(values)), function(v) {
    if (values$distribution[v] %in% 'normal') return('\\mathrm{N}\\left(0,1\\right)')
    p <- if (is.null(proportion) || NROW(proportion) < v) '?' else
      ctModelLatexMathElement(as.character(as.matrix(proportion)[v, 1L]))
    paste0('\\mathrm{Bernoulli}\\left(', p, '\\right)')
  }, character(1))
  shown <- bmatrix(matrix(distribution),nottext=TRUE)
  if (matrixnames) shown <- paste0("\\underbrace{
          ",shown,"
        }_{\\textrm{TDrandom}}")
  paste0("\\parbox{10em}{\\centering{Values drawn\\linebreak at each row:}}
&\\underbrace{
      ",bmatrix(matrix(values$name)),"
      (t)}_{\\vect{z}(t)} \\sim
        ",shown," \\\\ \\\\")
}

ctModelLatexDynamicsBlock <- function(ctmodel, showd, continuoustime, matrixnames=TRUE,
  splitDynamics=TRUE, covform=character()){
  drift <- paste0("\\underbrace{
        ",bmatrix(ctmodel$DRIFT),"
      ",ifelse(!matrixnames,"}_{{", "}_{\\underbrace{"),"\\vect{A}}",ifelse(!matrixnames,"}","_\\textrm{DRIFT}}")," \\underbrace{
        ",bmatrix(matrix(paste0(ctmodel$latentNames)))," 
        \\big(t\\big)
      }_{\\vect{\\eta} (t",ifelse(continuoustime,"","-1"),")}	+ \\underbrace{
        ",bmatrix(ctmodel$CINT),"
      ",ifelse(!matrixnames,"}_{{", "}_{\\underbrace{"),"\\vect{b}}",ifelse(!matrixnames,"}","_\\textrm{CINT}}"),
    if(ctmodel$n.TDpred > 0) paste0( "+ \\underbrace{
        ",bmatrix(ctmodel$TDPREDEFFECT),"
      ",ifelse(!matrixnames,"}_{{", "}_{\\underbrace{"),"\\vect{M}}",ifelse(!matrixnames,"}","_\\textrm{TDPREDEFFECT}}"),"
      \\underbrace{
        ",bmatrix(matrix(ctmodel$TDpredNames))," 
      }_{\\vect{\\chi} (t)}"))
  # An input at an instant: without this line the equation reads as if the
  # predictor acted at a rate, all through the interval.
  impulses <- if(continuoustime && ctmodel$n.TDpred > 0)
    paste0("\\parbox{10em}{\\centering{Time dependent\\linebreak predictors:}}
  &\\vect{\\chi}(t) = \\sum_{u} \\vect{x}(u) \\, \\delta(t-u) \\textrm{, an impulse of the predictors' values } \\vect{x}(u) \\textrm{ at each observation time } u \\\\ \\\\")
  # G is a root of the covariance: of DIFFUSION's covariance where its cells
  # are shown.
  covariance <- 'DIFFUSION' %in% covform
  diffusion <- paste0("\\underbrace{\\mathrm{root}\\left\\{
      ",.ctLatexCovCells(ctmodel$DIFFUSION, covariance),"\\right\\}
    ",ifelse(!matrixnames,"}_{{", "}_{\\underbrace{"),"\\vect{G}}",ifelse(!matrixnames,"}",
      paste0("_\\textrm{",if(covariance) "DIFFUSIONcov" else "DIFFUSION","}}")),"
    \\underbrace{",showd,"
      ",bmatrix(matrix(paste0('W_{',1:ctmodel$n.latent,'}')),nottext=TRUE)," 
      (t)}_{",showd," \\vect{W}(t)}")
  
  if(splitDynamics) return(paste0("\\parbox{10em}{\\centering{Deterministic\\linebreak change:}}
  &\\underbrace{",showd,"
    ",bmatrix(matrix(paste0(ctmodel$latentNames)))," 
    \\big(t\\big)}_{",showd," \\vect{\\eta} (t)}	=  \\left(
      ",drift,"
      \\right) ",ifelse(continuoustime,"\\mathrm{d}t","")," \\quad + \\nonumber \\\\ \\\\
    \\parbox{10em}{\\centering{Random\\linebreak change:}}
    & \\qquad \\qquad \\quad ",diffusion," \\\\ \\\\",impulses))
  
  paste0("\\parbox{10em}{\\centering{Dynamics:}}
  &\\underbrace{",showd,"
    ",bmatrix(matrix(paste0(ctmodel$latentNames)))," 
    \\big(t\\big)}_{",showd," \\vect{\\eta} (t)}	=  \\left(
      ",drift,"
      \\right) ",ifelse(continuoustime,"\\mathrm{d}t","")," \\quad + ",diffusion," \\\\ \\\\",impulses)
}

ctModelLatexMeasurementBlock <- function(ctmodel, matrixnames=TRUE,
  splitMeasurement=TRUE, covform=character()){
  manifesttype <- rep(0, ctmodel$n.manifest)
  if(!is.null(ctmodel$manifesttype)) manifesttype <- as.integer(ctmodel$manifesttype)
  binary <- manifesttype == 1
  ordinal <- manifesttype == 2
  count <- manifesttype == 3
  censored <- manifesttype == 4
  choice <- manifesttype == 5
  manifestNames <- ctmodel$manifestNames
  manifestIndex <- seq_along(manifestNames)
  binaryIndex <- which(binary)
  ordinalIndex <- which(ordinal)
  countIndex <- which(count)
  censoredIndex <- which(censored)
  # A choice and response time is neither a mean plus an error nor a category:
  # it has a block of its own, and no row in the equations of the others.
  valueIndex <- which(!choice)
  
  if(!any(manifesttype != 0)){
    observation <- paste0("\\underbrace{
          ",bmatrix(ctmodel$LAMBDA)," 
        ",ifelse(!matrixnames,"}_{{", "}_{\\underbrace{"),"\\vect{\\Lambda}}",ifelse(!matrixnames,"}","_\\textrm{LAMBDA}}")," \\underbrace{
          ",bmatrix(matrix(ctmodel$latentNames))," 
          (t)}_{\\vect{\\eta}(t)} +
        \\underbrace{
          ",bmatrix(ctmodel$MANIFESTMEANS)," 
        ",ifelse(!matrixnames,"}_{{", "}_{\\underbrace{"),"\\vect{\\tau}}",ifelse(!matrixnames,"}","_\\textrm{MANIFESTMEANS}}"))
    covariance <- 'MANIFESTVAR' %in% covform
    noise <- .ctLatexErrorLine(.ctLatexCovCells(ctmodel$MANIFESTVAR, covariance),
      if(matrixnames) if(covariance) "MANIFESTcov" else "MANIFESTVAR")

    if(splitMeasurement) return(paste0("\\parbox{10em}{\\centering{Observations:}}
&\\underbrace{
      ",bmatrix(matrix(ctmodel$manifestNames),nottext=FALSE),"
      (t)}_{\\vect{Y}(t)} =
        ",observation," + \\vect{\\epsilon}(t) \\\\ \\\\
    \\parbox{10em}{\\centering{Observation\\linebreak error:}}
    & \\qquad \\qquad \\quad  ",noise," \\\\ \\\\"))

    return(paste0("\\parbox{10em}{\\centering{Measurement:}}
&\\underbrace{
      ",bmatrix(matrix(ctmodel$manifestNames),nottext=FALSE),"
      (t)}_{\\vect{Y}(t)} =
        ",observation," + \\vect{\\epsilon}(t), \\quad ",noise," \\\\ \\\\"))
  }
  
  # Values that name variables (ctModel's TDrandom, R/ctTDrandom.R) are
  # written into those variables' cells, as a value a cell reads is in its
  # cell: with z the value, a cell is (1 - z) times what it is as specified
  # plus z times what the value makes it. A shift goes into the intercept
  # here; the predicted observation and the error take theirs below. What no
  # cell of these equations holds keeps a line of its own (`otherLines`).
  parts <- .ctLatexComponentParts(ctmodel)
  value <- function(p) ctModelLatexMathElement(p$name)
  otherLines <- character()
  choiceLines <- character()
  if(length(parts)){
    means <- as.matrix(ctmodel$MANIFESTMEANS)
    for(p in parts) if(p$body == 1L && !is.null(p$cell)){
      own <- as.character(means[p$manifest,1])
      means[p$manifest,1] <- paste0(if(!identical(own,'0'))
        paste0(ctModelLatexMathElement(own),'+'),
        ctModelLatexMathElement(p$cell),' \\cdot ',value(p))
    }
    ctmodel$MANIFESTMEANS <- means
  }

  linearPredictor <- paste0("\\underbrace{
          ",bmatrix(ctmodel$LAMBDA),"
        ",ifelse(!matrixnames,"}_{{", "}_{\\underbrace{"),"\\vect{\\Lambda}}",ifelse(!matrixnames,"}","_\\textrm{LAMBDA}}")," \\underbrace{
          ",bmatrix(matrix(ctmodel$latentNames)),"
          (t)}_{\\vect{\\eta}(t)} +
        \\underbrace{
          ",bmatrix(ctmodel$MANIFESTMEANS),"
        ",ifelse(!matrixnames,"}_{{", "}_{\\underbrace{"),"\\vect{\\tau}}",ifelse(!matrixnames,"}","_\\textrm{MANIFESTMEANS}}"))
  predictorLine <- paste0("\\parbox{10em}{\\centering{Linear\\linebreak predictor:}}
&\\underbrace{",bmatrix(matrix(paste0('\\nu_{',manifestIndex,'}(t)')),nottext=TRUE),"
      }_{\\vect{\\nu}(t)} =
        ",linearPredictor," \\\\ \\\\")
  # Each cell is what it says of the observation (`said`, an ordinal row's
  # cumulative probability) and the quantity (`quantity`).
  said <- rep('', length(manifestIndex))
  quantity <- paste0('\\nu_{',manifestIndex,'}(t)')
  quantity[binary] <- paste0('\\operatorname{logit}^{-1}\\left(\\nu_{',binaryIndex,'}(t)\\right)')
  # Asymptotes: the probability runs from the lower to the upper one.
  asymptotes <- .ctAsymptoteRows(ctmodel[['pars']], manifesttype)
  for(i in which(asymptotes > 0)){
    ends <- ctModelLatexMathElement(as.character(
      as.matrix(ctmodel$ASYMPTOTES)[asymptotes[i],1:2]))
    quantity[i] <- if(ends[1] %in% '0') paste0(ends[2],'\\,',quantity[i]) else
      paste0(ends[1],'+\\left(',ends[2],'-',ends[1],'\\right)',quantity[i])
  }
  # An ordinal row's predicted quantity is a set of cumulative probabilities
  # rather than a single number, so the cell carries the cumulative form and
  # the reader differences adjacent entries to get a category probability.
  said[ordinal] <- paste0('\\Pr\\left(Y_{',ordinalIndex,'}(t)\\leq k\\right)=')
  quantity[ordinal] <- paste0('\\operatorname{logit}^{-1}\\left(\\tau_{',
    ordinalIndex,',k}-\\nu_{',ordinalIndex,'}(t)\\right)')
  # A count's predicted quantity is its rate, and the link is the exponential:
  # the linear predictor is the log rate. Its MANIFESTVAR diagonal is the sd of
  # a normal term on that log rate, written out in a line of its own below.
  dispersion <- diag(as.matrix(ctmodel$MANIFESTVAR))
  dispersed <- count & !suppressWarnings(as.numeric(dispersion)) %in% 0
  quantity[count] <- paste0('\\exp\\left(\\nu_{',countIndex,'}(t)',
    ifelse(dispersed[count],paste0('+\\xi_{',countIndex,'}(t)'),''),'\\right)')
  # A censored variable's predicted quantity is its uncensored mean; what the
  # censoring changes is which values can be recorded, which the note explains
  # rather than the cell.
  quantity[censored] <- paste0('\\nu_{',censoredIndex,'}(t)')
  # A value's fixed density in the cell: all mass at a recorded value, or
  # uniform. The value listed first applies where two are 1, so it is the
  # outermost. `errorScale` is the factor a cell of the error takes where the
  # density leaves none; `uniformLines` say what a censored variable's
  # uniform draw is.
  errorScale <- rep('', length(manifestIndex))
  uniformLines <- character()
  mixed <- asymptotes > 0
  for(p in rev(parts)){
    i <- p$manifest
    if(p$body == 1L) next
    instead <- NULL
    if(p$body == 3L) instead <- if(p$type == 2L) paste0('\\mathbf{1}\\left(k\\geq ',
      format(p$value),'\\right)') else format(p$value)
    if(p$body == 2L) instead <- switch(as.character(p$type),
      '1' = '\\tfrac{1}{2}',
      '2' = paste0('\\tfrac{k}{',format(p$value),'}'),
      '4' = paste0('u_{',i,'}(t)'),
      NULL)
    if(is.null(instead)){
      # A choice and response time's uniform density.
      choiceLines <- c(paste0(ctModelLatexMathElement(manifestNames[i]),
        '(t)\\textrm{: either response, at a time} \\sim \\mathrm{Uniform}\\left(0,',
        if(!is.null(p$cell) && !identical(p$cell,'0')) ctModelLatexMathElement(p$cell) else
          '\\textrm{longest response time}','\\right) \\quad \\textrm{where } ',
        value(p),' = 1'), choiceLines)
      next
    }
    if(p$body == 2L && p$type == 4L) uniformLines <- c(paste0('u_{',i,'}(t) \\sim ',
      '\\mathrm{Uniform}\\left(',format(ctmodel$censormin[i]),',',
      format(ctmodel$censormax[i]),'\\right)'), uniformLines)
    quantity[i] <- paste0('\\left(1-',value(p),'\\right)',
      if(mixed[i]) paste0('\\left[',quantity[i],'\\right]') else quantity[i],
      if(!identical(instead,'0')) paste0('+',value(p),'\\,',instead))
    mixed[i] <- TRUE
    # A count's variance is zero with its rate; any other fixed value, and a
    # censored variable's, leave no error where the value is 1.
    if(p$type == 4L || (p$type == 3L && !identical(instead,'0')))
      errorScale[i] <- paste0('\\left(1-',value(p),'\\right)',errorScale[i])
  }
  yhat <- matrix(paste0(said,quantity)[valueIndex])
  thresholdLine <- .ctLatexThresholdLine(ctmodel, ordinalIndex, matrixnames)
  predictedLine <- if(length(valueIndex)) paste0("\\parbox{10em}{\\centering{Predicted\\linebreak observations:}}
&\\underbrace{",bmatrix(matrix(paste0('\\hat{Y}_{',valueIndex,'}(t)')),nottext=TRUE),"
      }_{\\widehat{\\vect{Y}}(t)} =
        ",bmatrix(yhat,nottext=TRUE),
    if(length(uniformLines)) paste0(" \\\\ \n& ",paste(uniformLines,collapse=" \\\\ \n& ")),
    " \\\\ \\\\")

  # A censored variable's limits, and its response scale where RESPONSE sets one.
  otherLines <- c(otherLines, vapply(censoredIndex, function(i)
    .ctLatexCensoredLine(ctmodel, i), character(1)))
  # The normal term on a count's log rate.
  otherLines <- c(otherLines, vapply(which(dispersed), function(i)
    paste0('\\xi_{',i,'}(t) \\sim \\mathrm{N}\\left(0,\\left[',
      ctModelLatexMathElement(dispersion[i]),'\\right]^2\\right)'), character(1)))

  errorCov <- as.matrix(ctmodel$MANIFESTVAR)
  errorCovNumeric <- suppressWarnings(matrix(as.numeric(errorCov),
    nrow=nrow(errorCov), ncol=ncol(errorCov)))
  diagonalErrorCov <- !any(is.na(errorCovNumeric[row(errorCovNumeric) != col(errorCovNumeric)])) &&
    all(errorCovNumeric[row(errorCovNumeric) != col(errorCovNumeric)] == 0)
  errorCov <- ctModelLatexMathElement(errorCov)
  # Censored keeps the Gaussian form: it is the one non-Gaussian type with a
  # measurement error of its own, and that error is what MANIFESTVAR holds.
  gaussianerror <- !binary & !ordinal & !count & !choice
  # A value's replaced cells: an error sd in its cell of the error, where the
  # variable has one; every other in a line of its own.
  for(p in parts) if(!is.null(p$replaced)) for(r in seq_len(nrow(p$replaced))){
    i <- p$manifest
    if(p$replaced$field[r] %in% 'MANIFESTVAR' && gaussianerror[i]){
      diag(errorCov)[i] <- paste0('\\left(1-',value(p),'\\right)',diag(errorCov)[i],
        '+',value(p),'\\,',ctModelLatexMathElement(p$replaced$text[r]))
    } else {
      line <- paste0(ctModelLatexMathElement(manifestNames[i]),
        '(t)\\textrm{: ',p$replaced$field[r],
        if(nzchar(p$replaced$name[r])) paste0(' ',p$replaced$name[r]),'} = ',
        ctModelLatexMathElement(p$replaced$text[r]),' \\quad \\textrm{where } ',
        value(p),' = 1')
      if(choice[i]) choiceLines <- c(choiceLines, line) else
        otherLines <- c(otherLines, line)
    }
  }
  diag(errorCov)[gaussianerror] <-
    paste0('\\left[',diag(errorCov)[gaussianerror],'\\right]^2')
  diag(errorCov)[binary] <- paste0('\\hat{Y}_{',binaryIndex,'}(t)\\left(1-\\hat{Y}_{',
    binaryIndex,'}(t)\\right)')
  # An ordinal observation has no Gaussian error term at all: the julia filter
  # integrates the categorical likelihood over the latent rather than matching
  # it to a normal, so there is nothing to put in this cell.
  diag(errorCov)[ordinal] <- '\\textrm{--}'
  # A Poisson's variance is its rate, as a binary's follows from its probability.
  diag(errorCov)[count] <- paste0('\\hat{Y}_{',countIndex,'}(t)')
  scaled <- nzchar(errorScale)
  diag(errorCov)[scaled] <- paste0(errorScale[scaled],diag(errorCov)[scaled])
  otherText <- if(length(otherLines)) paste0(" \\\\ \n& ",
    paste(otherLines,collapse=" \\\\ \n& ")) else ""
  observationLine <- if(length(valueIndex)) paste0("\\parbox{10em}{\\centering{Observations:}}
&\\underbrace{
      ",bmatrix(matrix(manifestNames[valueIndex]),nottext=FALSE),"
      (t)}_{\\vect{Y}(t)} =
        \\widehat{\\vect{Y}}(t) + \\vect{\\epsilon}(t)",otherText," \\\\ \\\\")
  errorCovNote <- paste0(
    if(!diagonalErrorCov) paste0(" \\\\
&\\textrm{Note: off-diagonal entries in }\\vect{\\Theta}\\textrm{ are shown as specified; binary diagonal entries are conditional approximations.}") else "",
    if(any(ordinal)) paste0(" \\\\
&\\textrm{Note: ordinal observations carry no measurement error term.}") else "",
    if(any(count)) paste0(" \\\\
&\\textrm{Note: count observations are Poisson with the predicted observation as their rate.}") else "",
    if(any(censored)) paste0(" \\\\
&\\textrm{Note: a censored observation beyond censormin or censormax is recorded at that limit.}") else "")
  errorCov <- errorCov[valueIndex,valueIndex,drop=FALSE]
  # Only where a variable has an error: a choice and response time has none.
  errorText <- if(length(valueIndex)) .ctLatexErrorLine(bmatrix(errorCov,nottext=TRUE),
    if(matrixnames) "effective measurement covariance")
  errorLine <- if(length(valueIndex)) paste0("\\parbox{10em}{\\centering{Observation\\linebreak error:}}
& \\qquad \\qquad \\quad ",errorText,errorCovNote," \\\\ \\\\")

  choiceBlock <- .ctLatexChoiceBlock(ctmodel, which(choice), choiceLines, matrixnames)

  if(splitMeasurement) return(paste0(
    c(predictorLine,predictedLine,thresholdLine,observationLine,errorLine,choiceBlock),
    collapse=""))

  paste0("\\parbox{10em}{\\centering{Measurement:}}
& \\underbrace{",bmatrix(matrix(paste0('\\nu_{',manifestIndex,'}(t)')),nottext=TRUE),"
      }_{\\vect{\\nu}(t)} = ",linearPredictor," \\\\ \\\\
",if(length(valueIndex)) paste0("& \\underbrace{",bmatrix(matrix(manifestNames[valueIndex]),nottext=FALSE),"
      (t)}_{\\vect{Y}(t)} =
      \\widehat{\\vect{Y}}(t) + \\vect{\\epsilon}(t),\\quad
      \\widehat{\\vect{Y}}(t) = ",bmatrix(yhat,nottext=TRUE),
    if(length(uniformLines)) paste0(" \\\\ \n& ",paste(uniformLines,collapse=" \\\\ \n& ")),
    otherText,
    " \\\\ \\\\
& ",errorText,errorCovNote," \\\\ \\\\"),
    thresholdLine,choiceBlock)
}

# The thresholds of the ordinal variables, which THRESHOLDS holds as the first
# threshold and then the gaps between them, a row a variable. The cells past a
# variable's own count are never read and are left empty. "" without ordinal
# variables.
.ctLatexThresholdLine <- function(ctmodel, index, matrixnames=TRUE) {
  if(!length(index) || is.null(ctmodel[['THRESHOLDS']])) return("")
  cells <- as.matrix(ctmodel$THRESHOLDS)[index,,drop=FALSE]
  cells <- matrix(ctModelLatexMathElement(as.character(cells)), nrow(cells))
  cells[col(cells) > ctmodel$ncategories[index] - 1L] <- ''
  gaps <- bmatrix(cells,nottext=TRUE)
  if(matrixnames) gaps <- paste0("\\underbrace{",gaps,"}_{\\textrm{THRESHOLDS}}")
  paste0("\\parbox{10em}{\\centering{Category\\linebreak thresholds:}}
&\\tau_{j,k} = \\sum_{m=1}^{k} \\delta_{j,m}, \\quad ",
    bmatrix(matrix(paste0('\\vect{\\delta}_{',index,'}')),nottext=TRUE)," = ",gaps,
    " \\\\ \\\\")
}

# What a censored variable records: its value within the limits, or with
# RESPONSE the recorded value whose interval on the response scale holds the
# latent one, unbounded at the limits.
.ctLatexCensoredLine <- function(ctmodel, i) {
  name <- ctModelLatexMathElement(ctmodel$manifestNames[i])
  latent <- paste0('\\hat{Y}_{',i,'}(t)+\\epsilon_{',i,'}(t)')
  lower <- ctmodel$censormin[i]
  upper <- ctmodel$censormax[i]
  if(!i %in% .ctResponseRows(ctmodel[['pars']])){
    if(is.finite(lower)) latent <- paste0('\\max\\left(',latent,',',format(lower),'\\right)')
    if(is.finite(upper)) latent <- paste0('\\min\\left(',latent,',',format(upper),'\\right)')
    return(paste0(name,'(t) = ',latent))
  }
  cells <- as.character(as.matrix(ctmodel$RESPONSE)[i,1:2])
  halfwidth <- ctModelLatexMathElement(cells[1])
  # An estimated shape, s() in the power column, read off the model's own cell.
  pars <- ctmodel[['pars']]
  shaped <- grepl('^\\s*s\\(',
    pars$param[pars$matrix %in% 'RESPONSE' & pars$row %in% i & pars$col %in% 2L])
  power <- if(!shaped) ctModelLatexMathElement(cells[2])
  origin <- if(is.finite(lower)) lower else 0
  scale <- function(r) if(cells[2] %in% '1') r else paste0('G\\left(',r,'\\right)')
  recorded <- if(cells[1] %in% '0') paste0(scale('r'),' = ',latent) else
    paste0(scale(paste0('r-',halfwidth)),' < ',latent,' \\leq ',scale(paste0('r+',halfwidth)))
  paste0(name,'(t) = r \\textrm{ if } ',recorded,
    if(shaped) paste0(', \\quad G\\left(',format(origin),'\\right) = ',format(origin),
      ', \\; G \\textrm{ smooth and increasing}') else
    if(!cells[2] %in% '1') paste0(', \\quad G(x) = ',
      if(origin != 0) paste0(format(origin),'+'),'\\tfrac{1}{',power,
      '}\\left(\\left(1+x',if(origin != 0) paste0(ifelse(origin > 0,'-','+'),format(abs(origin))),
      '\\right)^{',power,'}-1\\right)'),
    if(is.finite(lower)) paste0(', \\quad r = ',format(lower),'\\textrm{ for any lower value}'),
    if(is.finite(upper)) paste0(', \\quad r = ',format(upper),'\\textrm{ for any higher value}'))
}

# The choice and response time variables: the decision process whose first
# passage the signed response time records, with the variable's row of WIENER
# and, where the model has them, the trial to trial variability of the drift
# (MANIFESTVAR), nondecision time and start. `lines` are added below, what the
# values drawn at each row make of the variables. "" without such variables.
.ctLatexChoiceBlock <- function(ctmodel, index, lines=character(), matrixnames=TRUE) {
  if(!length(index)) return("")
  blocks <- vapply(index, function(i) {
    at <- function(x) paste0(x,'_{',i,'}(t)')
    cells <- as.character(as.matrix(ctmodel$WIENER)[i,])
    ranged <- c(FALSE, !cells[4:5] %in% '0')
    sv <- as.character(as.matrix(ctmodel$MANIFESTVAR)[i,i])
    drift <- at('\\nu')
    varying <- character()
    if(!sv %in% '0'){
      drift <- paste0('\\left(',drift,'+',at('\\epsilon'),'\\right)')
      varying <- paste0(at('\\epsilon'),' \\sim \\mathrm{N}\\left(0,\\left[',
        ctModelLatexMathElement(sv),'\\right]^2\\right)')
    }
    symbol <- c('a','T','w')
    varying <- c(varying, if(any(ranged)) paste0(at(symbol[ranged]),
      ' \\sim \\mathrm{Uniform}\\left(',at(paste0('\\bar{',symbol[ranged],'}')),
      ' \\pm \\tfrac{1}{2}\\,',ctModelLatexMathElement(cells[3 + which(ranged[-1])]),'\\right)'))
    shown <- ifelse(ranged, paste0('\\bar{',symbol,'}'), symbol)
    values <- bmatrix(matrix(cells[1:3]))
    if(matrixnames) values <- paste0("\\underbrace{",values,"}_{\\textrm{WIENER}}")
    paste0("&",bmatrix(matrix(at(shown)),nottext=TRUE)," = ",values,
      " \\quad \\begin{matrix}\\textrm{boundary separation}\\\\ ",
      "\\textrm{nondecision time}\\\\ \\textrm{relative start point}\\end{matrix}",
      if(length(varying)) paste0(" \\\\ \n& ",paste(varying,collapse=", \\quad ")),
      " \\\\ \n& \\mathrm{d}X(s) = ",drift,"\\,\\mathrm{d}s + \\mathrm{d}B(s), \\quad X(0) = ",
      at('w'),"\\,",at('a'),", \\quad S = \\textrm{time at which } X(s) \\textrm{ first reaches } 0 \\textrm{ or } ",
      at('a')," \\\\ \n& s\\textrm{: time since the decision process started}, \\quad B(s)\\textrm{: standard Brownian motion} \\\\ \n& ",ctModelLatexMathElement(ctmodel$manifestNames[i]),
      "(t) = \\begin{cases} ",at('T'),"+S & \\textrm{if } X(S) = ",at('a'),
      " \\textrm{ (upper boundary)} \\\\ -\\left(",at('T'),
      "+S\\right) & \\textrm{if } X(S) = 0 \\textrm{ (lower boundary)} \\end{cases}")
  }, character(1))
  paste0("\\parbox{10em}{\\centering{Choice and\\linebreak response time:}}
", paste(blocks, collapse=" \\\\ \\\\ \n"),
    if(length(lines)) paste0(" \\\\ \n& ",paste(lines,collapse=" \\\\ \n& ")),
    " \\\\ \\\\")
}

# The structure of a model with the dimensions of its matrices, and no cells:
# ctModelLatex(minimal = TRUE). `ctmodel` is a model with its matrices. Matrices
# that are zero are left out. The table is an array inside a displayed equation,
# since the document shows displayed equations alone.
.ctLatexMinimal <- function(ctmodel, continuoustime) {
  nonzero <- function(name) {
    cells <- ctmodel[[name]]
    length(cells) > 0 && !all(abs(suppressWarnings(as.numeric(cells))) < 1e-3) %in% TRUE
  }
  nu <- ctmodel$n.latent
  nmanifest <- ctmodel$n.manifest
  size <- function(...) paste(c(...), collapse=' \\times ')
  dims <- c('\\eta(t)'=size(nu))
  noise <- character()

  terms <- character()
  if(nonzero('DRIFT')){
    terms <- c(terms, paste0('\\mathbf{A} \\eta(t',if(!continuoustime) '-1',')'))
    dims['\\mathbf{A}'] <- size(nu,nu)
  }
  if(nonzero('CINT')){
    terms <- c(terms, '\\mathbf{b}')
    dims['\\mathbf{b}'] <- size(nu)
  }
  if(ctmodel$n.TDpred > 0 && nonzero('TDPREDEFFECT')){
    terms <- c(terms, '\\mathbf{M} \\chi(t)')
    dims['\\mathbf{M}'] <- size(nu,ctmodel$n.TDpred)
    dims['\\chi(t)'] <- size(ctmodel$n.TDpred)
    if(continuoustime) noise <- '\\chi(t) &= \\sum_{u} \\mathbf{x}(u)\\, \\delta(t-u)'
  }
  change <- paste(terms, collapse='+')
  if(continuoustime && length(terms)) change <- paste0('\\left(',change,'\\right) dt')
  if(nonzero('DIFFUSION')){
    W <- if(continuoustime) 'd\\mathbf{W}(t)' else '\\mathbf{W}(t)'
    change <- paste(c(if(length(terms)) change, paste0('\\mathbf{G} ',W)), collapse='+')
    dims['\\mathbf{G}'] <- size(nu,nu)
    dims[W] <- size(nu)
    noise <- c(noise, if(continuoustime)
      '\\mathbf{W}(t+\\Delta t)-\\mathbf{W}(t) &\\sim N(\\mathbf{0},\\mathrm{diag}(\\Delta t))' else
      '\\mathbf{W}(t) &\\sim N(\\mathbf{0},\\mathbf{I})')
  }
  if(!nzchar(change)) change <- '\\mathbf{0}'
  equations <- paste0(if(continuoustime) 'd', '\\eta(t) &= ', change)

  predictor <- paste0('\\Lambda \\eta(t)', if(nonzero('MANIFESTMEANS')) '+\\tau')
  type <- if(is.null(ctmodel$manifesttype)) rep(0,nmanifest) else as.integer(ctmodel$manifesttype)
  value <- which(type != 5) # a choice and response time has no mean plus error
  if(any(type != 0)) dims['\\nu(t)'] <- size(nmanifest)
  dims['\\Lambda'] <- size(nmanifest,nu)
  if(nonzero('MANIFESTMEANS')) dims['\\tau'] <- size(nmanifest)
  if(length(value)){
    if(any(type != 0)) dims['\\hat{Y}(t)'] <- size(length(value))
    dims[c('\\mathbf{y}(t)','\\epsilon(t)')] <- size(length(value))
    dims['\\Theta'] <- size(length(value),length(value))
    noise <- c(noise, '\\epsilon(t) &\\sim N(\\mathbf{0},\\Theta)')
  }
  if(!any(type != 0)) equations <- c(equations,
    paste0('\\mathbf{y}(t) &= ',predictor,'+\\epsilon(t)')) else {
    nu_i <- paste0('\\nu_{',seq_len(nmanifest),'}(t)')
    binary <- which(type == 1); ordinal <- which(type == 2); count <- which(type == 3)
    disperses <- count[!suppressWarnings(as.numeric(
      diag(as.matrix(ctmodel$MANIFESTVAR))[count])) %in% 0]
    yhat <- nu_i
    yhat[binary] <- paste0('\\operatorname{logit}^{-1}(',nu_i[binary],')')
    yhat[ordinal] <- paste0('\\Pr(y_{',ordinal,'}(t)\\leq k)=\\operatorname{logit}^{-1}(\\tau_{',
      ordinal,',k}-',nu_i[ordinal],')')
    yhat[disperses] <- paste0(nu_i[disperses],'+\\xi_{',disperses,'}(t)')
    yhat[count] <- paste0('\\exp(',yhat[count],')')
    equations <- c(equations, paste0('\\nu(t) &= ',predictor),
      if(length(value)) c(paste0('\\hat{Y}(t) &= \\begin{bmatrix}',
        paste(yhat[value],collapse=' \\\\ '),'\\end{bmatrix}'),
        '\\mathbf{y}(t) &= \\hat{Y}(t) + \\epsilon(t)'),
      sprintf('y_{%1$d}(t) &\\sim \\mathrm{Wiener}(\\textrm{drift }\\nu_{%1$d}(t)\\textrm{; boundary, nondecision time and bias from WIENER})',
        which(type == 5)))
    noise <- c(noise,
      sprintf('\\Theta_{%1$d,%1$d} &= \\hat{Y}_{%1$d}(t)(1-\\hat{Y}_{%1$d}(t))', binary),
      sprintf('\\Theta_{%1$d,%1$d} &= \\hat{Y}_{%1$d}(t)', count),
      if(length(disperses)) sprintf('\\xi_{%1$d}(t) &\\sim N(0,\\textrm{MANIFESTVAR}_{%1$d,%1$d}^2)', disperses))
  }

  paste0('\\begin{equation*}\n\\begin{gathered}\n\\begin{array}{',
    paste(rep('c',length(dims)),collapse='|'),'}\n',
    paste(names(dims),collapse=' & '),' \\\\\n\\hline\n',paste(dims,collapse=' & '),
    '\n\\end{array} \\\\\n\\\\\n\\begin{aligned}\n',
    paste(c(noise,equations),collapse=' \\\\\n'),'\n\\end{aligned}\n\\end{gathered}\n\\end{equation*}')
}

#' Generate and optionally compile latex equation of subject level ctsem model.
#'
#' @details The first equations give the distribution of the parameters that
#' vary between subjects. With \code{linearise = FALSE} it is on the raw scale,
#' and each parameter is written as its transform of its raw value. A
#' parameter with the transform \code{exp(r)} is lognormal.
#' The initial state of a process
#' that does not vary between subjects is in the same distribution. If the
#' mean of an initial state has a covariate effect but no random effect over
#' subjects, the initial states have an equation of their own. Parameters with
#' covariate effects and no random effects are given below the distribution,
#' as functions of the covariates.
#'
#' A time dependent predictor is shown with the dynamics if it has an effect
#' there, and otherwise in the cells that read it. In continuous time it acts as
#' an impulse at each observation time.
#'
#' A cell written as an expression is shown as math, with the latent processes
#' as \eqn{\eta_1, \eta_2, \ldots}{eta_1, eta_2, ...} and references to
#' \code{PARS} replaced by the cells they refer to. Given a fit, a cell that
#' depends on a state, a predictor or a parameter that differs between subjects
#' keeps its expression, with the estimates in place of the parameters. The
#' other cells show their value. These values are the population-level
#' parameters, those of a subject
#' whose random effects are zero and whose covariates are zero. A smooth of a
#' state is shown as \code{s()}.
#'
#' The indicators that are not Gaussian have their own observation equations,
#' with the matrices that belong to them: \code{ASYMPTOTES} for binary,
#' \code{THRESHOLDS} for ordinal, \code{RESPONSE} for censored and
#' \code{WIENER} for choice and response time indicators.
#'
#' Values of \code{TDrandom} (see \code{\link{ctModel}}) are shown in
#' the cells that read them and, where they have an effect on the processes,
#' beside the time dependent predictors. A value that names manifest
#' variables is in the cells of their measurement equations. A separate block
#' gives the distribution of each value.
#'
#' @param x A model from \code{\link{ctModel}}, or a fit from
#' \code{\link{ctFit}} on either backend (\code{ctStanFit} or
#' \code{ctJuliaFit}). Given a fit, the estimates are substituted for the
#' parameter labels.
#' @param matrixnames Logical. If TRUE, includes ctsem matrix names such as DRIFT and DIFFUSION under the matrices.
#' @param digits Number of decimals for estimates. Estimates between -1 and 1 have
#' this number of significant digits.
#' @param linearise Logical. Show the linearised normal approximation for subject parameters and 
#' covariate effects, or the raw parameters? Only relevant where a subject
#' parameter distribution is shown, and not available for a \code{ctJuliaFit},
#' which holds that distribution on the raw scale.
#' @param textsize Standard latex text sizes -- 
#' tiny scriptsize footnotesize small normalsize large Large LARGE huge Huge. 
#' Useful if output overflows page. 
#' @param filename filename, without suffix, to output .tex and .pdf files too.
#' @param folder Character string specifying folder to save to, defaults to temporary directory, use "./" for working directory.
#' @param tex Save .tex file? Otherwise latex is simply returned within R as a string.
#' @param equationonly Logical. If TRUE, output is only the latex relevant to the equation, not a compileable document.
#' @param minimal if TRUE, outputs reduced form version displaying matrix dimensions and equation structure only.
#' Parameters and estimates are not shown.
#' @param splitDynamics Logical. If TRUE, split latent process dynamics across deterministic and random change lines.
#' If FALSE, show the full dynamics equation on one line.
#' @param splitMeasurement Logical. If TRUE, split measurement equations across observation and observation noise lines.
#' If FALSE, show the full measurement equation on one line.
#' @param compile Compile to .pdf? (Depends on \code{tex = TRUE}) 
#' @param open Open after compiling? (Depends on \code{compile = TRUE})
#' @param includeNote Include text describing matrix transformations and subject notation?
#' @param savepng Logical. If TRUE, renders the equation as a png file instead of a pdf, viewing the png in RStudio viewer when available.
#' Saves the .tex file as well.
#' @param covariances Logical. If TRUE, \code{DIFFUSION}, \code{T0VAR} and
#' the \code{MANIFESTVAR} of Gaussian indicators are shown as the covariance
#' matrices they give, wherever all their cells are numbers, as in a fit. If
#' FALSE, they are shown as specified, with standard deviations on the
#' diagonal.
#' @param transforms Where the transform of each parameter in the parameter
#' distribution is shown. \code{'inline'} writes each parameter as its
#' transform of its raw value, in the distribution itself, with a tilde marking
#' the raw values.
#' \code{'below'} lists the transforms below the distribution, with parameters
#' that share a transform on one line, for transforms too long to fit inline.
#' \code{'none'} leaves them out.
#'
#' @return character string of latex code. Side effects include saving a .tex, .pdf, and displaying the pdf. 
#' @export
#' @importFrom tools texi2pdf
#'
#' @examples
#' ctmodel <- ctModel(type='ct', 
#' n.latent=2, n.manifest=1, 
#' manifestNames='sunspots', 
#' latentNames=c('ss_level', 'ss_velocity'),
#' LAMBDA=matrix(c( 1, 'ma1' ), nrow=1, ncol=2),
#' DRIFT=matrix(c(0, 1,   'a21', 'a22'), nrow=2, ncol=2, byrow=TRUE),
#' MANIFESTMEANS=matrix(c('m1'), nrow=1, ncol=1),
#' CINT=matrix(c(0, 0), nrow=2, ncol=1),
#' DIFFUSION=matrix(c(
#'   0, 0,
#'   0, "diffusion"), ncol=2, nrow=2, byrow=TRUE))
#'   
#' l=ctModelLatex(ctmodel,compile=FALSE, open=FALSE)
#' cat(l)
ctModelLatex<- function(x,matrixnames=TRUE,digits=3,linearise=inherits(x,'ctStanFit'),textsize='normalsize',folder=tempdir(),
  filename=paste0('ctsemTex',as.numeric(Sys.time())),tex=TRUE, equationonly=FALSE, compile=TRUE, open=TRUE, includeNote=TRUE,
  minimal=FALSE, splitDynamics=TRUE, splitMeasurement=TRUE, savepng=FALSE,
  covariances=TRUE, transforms=c('inline', 'below', 'none')){
  transforms <- match.arg(transforms)
  #library(ctsem)
  dopopcov <- FALSE
  t0cov <- NULL
  t0means <- NULL
  latentPopNames <- NULL
  # Only a fit can have these; an unfitted model shows its expressions anyway.
  contextcells <- NULL
  # Random-effect levels above the subject. Only the julia backend has them.
  extracov <- list()
  tforms <- NULL
  t0separate <- FALSE
  # The covariance matrices shown as covariances, not as their cells.
  covform <- character()
  isfit <- inherits(x,c('ctStanFit','ctJuliaFit'))

  # `linearise` shows the subject distribution of the *transformed* parameters.
  # Reaching it needs a covariance on that scale, and the julia backend does not
  # have one: it reports the sd of each transformed parameter by quadrature
  # (summary()$popsd) and the correlations on the raw scale, which is not a
  # transformed covariance and cannot be assembled into one. Refused by name
  # rather than quietly ignored.
  if(inherits(x,'ctJuliaFit') && isTRUE(linearise)) stop(call.=FALSE,
    "linearise = TRUE is not available for a backend='julia' fit: it holds the ",
    "subject distribution on the raw scale, and the transformed spread it does ",
    "report (summary()$popsd) is not a covariance to show here. Use ",
    "linearise = FALSE for the raw distribution the model was fitted with.")
  
  # When savepng is TRUE, force compilation settings
  if(savepng) {
    tex <- TRUE
    equationonly <- FALSE
    compile <- TRUE
  }
  
  if('ctStanFit' %in% class(x)){
    ms=ctMatsetupFreePars(x$setup$matsetup)
    e=ctExtract(x)
    if(x$standata$ntipred > 0){
      if(linearise) timat <- ctCollapse(e$linearTIPREDEFFECT,1,mean)
      if(!linearise) timat <- ctCollapse(e$TIPREDEFFECT,1,mean)
      rownames(timat) <- ms$parname
      colnames(timat) <- x$ctstanmodel$TIpredNames
      timat <- timat[apply(x$standata$TIPREDEFFECTsetup,1,function(x) any(x!=0)),,drop=FALSE]
    } else timat <- diag(0,0)
    
    if(!is.null(e$rawpopcov)){ 
      
      # Named, because everything downstream matches these by name: the union
      # with the covariate effects below, and ctModelLatexAugmentT0(). Without
      # the names the union dropped this covariance entirely and the equation
      # showed a subject distribution of zeros.
      if(!linearise) {
        popcov <- ctCollapse(e$rawpopcov,1,mean)
        rownames(popcov) <- colnames(popcov) <- ms$parname[as.logical(ms$indvarying)]
      }
      if(linearise) {
        popcov <- ctCollapse(e$popcov,1,mean)
        if(!is.null(e$pop_T0cov)) t0cov <- ctCollapse(e$pop_T0cov,1,mean)
        if(!is.null(e$pop_T0MEANS)) t0means <- ctCollapse(e$pop_T0MEANS,1,mean)
        if(!is.null(x$ctstanmodel$latentPopNames)) latentPopNames <- x$ctstanmodel$latentPopNames
        if(x$standata$intoverpop==1){
          t0index <- ms$indvarying[ms$param > 0 & ms$row <= x$standata$nlatent & ms$matrix %in% 1 & ms$indvarying > 0]
          popcov[t0index,t0index] <- ctCollapse(e$pop_T0cov,1,mean)[
            t0index,t0index] 
        }
        rownames(popcov) <- ms$parname[as.logical(ms$indvarying)]
        colnames(popcov) <- ms$parname[as.logical(ms$indvarying)]
      }
    } else popcov <- diag(0,0)
    
    # Named for the same reason, and it is the half that was missing: the union
    # orders the parameters by where they first appear, which is not parameter
    # order once a covariance goes in front of the covariate effects, so an
    # unnamed vector was rendered against whichever labels happened to line up.
    popnames <- ms$parname[as.logical(ms$indvarying + ms$tipred)]
    if(!linearise) popmeans <- ctCollapse(e$rawpopmeans,1,mean)[
      as.logical(ms$indvarying + ms$tipred),drop=FALSE]
    if(linearise) {
      popmeans <- ctCollapse(e$popmeans,1,mean)[
        as.logical(ms$indvarying + ms$tipred),drop=FALSE]
      if(x$standata$intoverpop==1){
        popmeans[t0index]<- ctCollapse(e$pop_T0MEANS,1,mean)[
          t0index,1]
      }
    }
    names(popmeans) <- popnames
    
    # parmats <- summary(x,residualcov=FALSE,priorcheck=FALSE,digits=digits)
    # parmats <- data.frame(parmats$parmatrices,matrix=rownames(parmats$parmatrices))
    ctmodelmats <- listOfMatrices((x$ctstanmodelbase$pars))
    ctmodel <- x$ctstanmodelbase
    ####################################################################
    # Cells written as expressions over the state or the TD predictors keep
    # their structure; see .ctLatexFillEstimates above. Detected from the
    # *base* model, so the coordinates match ctmodelmats and so that an
    # intoverpop carrier state -- which is a parameter, not a reference to the
    # dynamics -- is not caught up in it.
    contextcells <- try(.ctFitContextDependentCells(x$ctstanmodelbase), silent = TRUE)
    if(inherits(contextcells,'try-error')) contextcells <- NULL
    contextcells <- rbind(contextcells,
      .ctLatexDistributionCells(x$ctstanmodelbase$pars, popnames))
    estimates <- if(!is.null(contextcells) && nrow(contextcells)){
      try(.ctLatexRawEstimates(x, e), silent = TRUE)
    } else NULL
    if(inherits(estimates,'try-error')) estimates <- numeric()
    ctmodelmats <- .ctLatexFillEstimates(ctmodelmats, e, x$ctstanmodelbase$pars,
      contextcells, estimates, ctmodel$latentNames, ctmodel$TDpredNames, digits)
    ctmodel <- c(ctmodel,ctmodelmats)
    class(ctmodel) <- 'ctStanModel'
  } else if(inherits(x,'ctJuliaFit')){
    ####################################################################
    # The same substitution for the julia backend. Everything it needs is
    # already backend agnostic -- `ctExtract()` has a ctJuliaFit method
    # returning the same pop_* arrays, `.ctFitModelObject()` returns the model
    # they belong to -- so what follows is only the two places the layouts
    # genuinely differ from stan's. Every number is at one parameter vector,
    # the fit's point (its estimate, or a sampled fit's median of each raw
    # coordinate), so the equations are one model: each cell's mean over the
    # draws beside the point's population means was none.
    point <- matrix(as.numeric(x$estimate$raw), nrow = 1L)
    e <- .ctBackendPopArrays(x, samples = point,
      constrained = .ctBackendConstrained(x, point))
    ctmodel <- .ctFitModelObject(x)
    ctmodelmats <- listOfMatrices(ctmodel$pars)

    # First difference: a julia fit carries the model ctFit handed the engine,
    # which for an intoverpop model is written over the *augmented* state. The
    # stan branch above sidesteps that by taking its structure from the base
    # model, and the engine reports pop_* over the real processes either way
    # (.ctBackendTrimAugmented), so the augmented rows and columns come off
    # here and the two backends write the same system out. T0MEANS and T0VAR
    # are trimmed too, which pop_* leaves augmented because a carrier state's
    # T0 moments *are* a parameter's population moments -- reported elsewhere,
    # not part of the equations. The Jacobians are ctStanCalcsList's working
    # matrices rather than anything a reader asked for.
    ctmodelmats <- ctmodelmats[!names(ctmodelmats) %in% .ctBackendJacobianMatrices]
    augmented <- .ctBackendSpec(x)$nlatent_augmented
    if(!is.null(augmented) && !identical(augmented, ctmodel$n.latent)){
      latent <- seq_len(ctmodel$n.latent)
      for(mi in names(ctmodelmats)){
        mat <- ctmodelmats[[mi]]
        rows <- if(mi %in% c(.ctBackendLatentRows,'T0MEANS','T0VAR') &&
            nrow(mat) == augmented) latent else seq_len(nrow(mat))
        cols <- if(mi %in% c(.ctBackendLatentCols,'T0VAR') &&
            ncol(mat) == augmented) latent else seq_len(ncol(mat))
        ctmodelmats[[mi]] <- mat[rows,cols,drop=FALSE]
      }
    }

    # The subject parameter distribution and the covariate effects, on the raw
    # scale -- which is the scale `linearise = FALSE` writes, and the scale this
    # distribution is a normal on. All three pieces are the estimates
    # themselves: .ctBackendRawPopCov() recombines the same level populations
    # the summary's popsd comes from, and a covariate coefficient is a free
    # parameter with its own place in the raw vector.
    levelcovs <- .ctBackendRawPopCov(x, samples = point)
    popcov <- if(length(levelcovs)) levelcovs[[1]]$cov else diag(0,0)
    # Levels above the subject are their own populations -- a study sd is the
    # spread between studies -- so they are shown as their own zero-mean term
    # rather than pooled into one covariance that would describe neither.
    extracov <- list()
    if(length(levelcovs) > 1){
      extracov <- lapply(levelcovs[-1], function(l) l$cov)
      names(extracov) <- vapply(levelcovs[-1],
        function(l) as.character(l$level)[1], character(1))
    }
    timat <- .ctBackendRawTipredEffects(x)
    if(is.null(timat)) timat <- diag(0,0)
    popmeans <- .ctLatexRawEstimates(x)[unique(c(rownames(popcov),
      unlist(lapply(extracov,rownames)), rownames(timat)))]

    # Second difference: which cells keep their structure. `carrier` cells --
    # a CINT written `10*state[3]` because a parameter varies over subjects --
    # are how this backend spells an individual difference, not a dependence
    # on the dynamics, and the stan branch never sees them because the base
    # model spells the same thing `cint1`.
    # Cells that read a covariate keep theirs as well: the engine reports such
    # a cell with the covariates at zero.
    contextcells <- try(.ctFitContextDependentCells(x), silent = TRUE)
    if(inherits(contextcells,'try-error')) contextcells <- NULL else
      contextcells <- contextcells[!contextcells$kind %in% 'carrier',,drop=FALSE]
    contextcells <- rbind(contextcells, .ctLatexDistributionCells(ctmodel$pars,
      unique(c(rownames(popcov), unlist(lapply(extracov,rownames)), rownames(timat)))))
    estimates <- if(!is.null(contextcells) && nrow(contextcells)){
      try(.ctLatexRawEstimates(x), silent = TRUE)
    } else NULL
    if(inherits(estimates,'try-error')) estimates <- numeric()

    # A smooth of a state is shown as the function s() the model wrote; in the
    # fitted model it is the sum of its basis functions.
    cellname <- function(p) paste0(p$matrix,'[',p$row,',',p$col,']')
    written <- .ctFitBaseModel(x)$pars
    smooth <- cellname(ctmodel$pars) %in%
      vapply(ctmodel[['statesmooths']], function(term) term$cell, character(1))
    ctmodel$pars$param[smooth] <- written$param[
      match(cellname(ctmodel$pars)[smooth], cellname(written))]

    ctmodelmats <- .ctLatexFillEstimates(ctmodelmats, e, ctmodel$pars,
      contextcells, estimates, ctmodel$latentNames, ctmodel$TDpredNames, digits,
      TIpredNames = ctmodel$TIpredNames)

    ctmodel <- c(ctmodel,ctmodelmats)
    class(ctmodel) <- 'ctStanModel'
  } else ctmodel <- x
  
  if('ctStanModel' %in% class(ctmodel)) {
    
    if(!isfit){ #construct pop effects
      # The T0VAR cells a random T0MEANS makes redundant are fixed first, as
      # ctFit fixes them: read after, they showed as parameters with covariate
      # effects of their own.
      ctmodel<-T0VARredundancies(ctmodel)
      popcov <- ctModelBuildPopCov(ctmodel,linearise=linearise)
# Each grouping level above the subject is its own population, as it is
      # for a fit below: a zero-mean term of its own, labelled by its id.
      extracov <- list()
      for(g in ctmodel$groupIDnames){
        levelcov <- ctModelBuildPopCov(ctmodel, linearise=linearise,
          column=paste0('indvarying_',g), label=paste0('Cov',g))
        if(nrow(levelcov)) extracov[[g]] <- levelcov
      }
      if(ctmodel$n.TIpred > 0) timat <- ctModelBuildTIeffects(ctmodel) else timat <- diag(0,0)
      # Labels only: an absent effect is a zero and a fixed one its value, not a
      # parameter called raw_0 or raw_0.3.
      if(!linearise){
        islabel <- is.na(suppressWarnings(as.numeric(timat)))
        timat[islabel] <- paste0('raw_',timat[islabel])
      }
      popnames <- unique(c(rownames(popcov),
        unlist(lapply(extracov,rownames)),rownames(timat)))
      popmeans <- paste0(ifelse(linearise,'','raw_'),popnames)
      # A stated population mean is a number.
      stated <- .ctFixedPopMeans(ctmodel)
      at <- match(popnames, stated$param)
      popmeans[!is.na(at)] <- stated[[if(linearise) 'value' else 'raw']][na.omit(at)]
      ctmodel <- c(ctmodel,.ctLatexModelCells(listOfMatrices(ctmodel$pars), ctmodel))
    }

    # The processes that start from their stationary distribution. In a fit
    # their cells hold placeholders. Their initial state is no parameter of
    # the subject's, so it is written beside the distribution, not in it.
    marks <- .ctLatexStationaryMarks(ctmodel)
    anystationary <- any(marks$mean) || any(marks$cov)
    nl <- ctmodel$n.latent
    t0covIsTotal <- !is.null(t0cov)
    if(!t0covIsTotal) {
      t0cov <- ctModelLatexT0DisplayCov(
        as.matrix(ctmodel$T0VAR)[seq_len(nl), seq_len(nl), drop=FALSE],
        covmattransform=ctmodel$covmattransform)
      t0cov[marks$cov | t(marks$cov)] <- 'stationary'
    }
    if(anystationary) {
      t0m <- as.matrix(ctmodel$T0MEANS)
      t0m[which(marks$mean), 1] <- 'stationary'
      ctmodel$T0MEANS <- t0m
      t0v <- as.matrix(ctmodel$T0VAR)
      t0v[seq_len(nl), seq_len(nl)][marks$cov] <- 'stationary'
      ctmodel$T0VAR <- t0v
    }

    dopopcov <- as.logical(nrow(popcov))
    doti <- as.logical(nrow(timat))
    levelmembers <- c(list(rownames(popcov)), lapply(extracov, rownames))

    if(doti || length(extracov)){
pars <- unique(c(rownames(popcov),unlist(lapply(extracov,rownames)),
        rownames(timat)))
      popcov <- .ctLatexExpandCov(popcov, pars)
      extracov <- lapply(extracov, .ctLatexExpandCov, pars=pars)
      if(doti){
        newtimat <- matrix(0,length(pars),ncol(timat),dimnames=list(pars,colnames(timat)))
        newtimat[na.omit(match(rownames(timat),rownames(newtimat))),] <- timat
        timat <- newtimat
      }
      # The union may have given popcov rows it did not have -- a level above
      # the subject can be the only thing that varies -- and the block below
      # tests this before it is recomputed there.
      dopopcov <- as.logical(nrow(popcov))
    }
    
    if(dopopcov || doti){
      # The rows on the raw scale, before the initial states are added.
      rawpars <- rownames(popcov)
      if(!is.null(t0means)) t0means <- as.matrix(t0means)[seq_len(ctmodel$n.latent),1]
      # The initial states are rows of the distribution, unless one has a mean
      # on the raw scale, from a covariate effect or a level above the subject,
      # and beside it a T0VAR of its own, on the scale of the process. They are
      # then a distribution by themselves: as a row, its variance was shown as 0.
      t0labels <- ctModelLatexT0Labels(ctmodel, rawpars)
      ownvariance <- t0labels %in% rawpars & !t0labels %in% levelmembers[[1]] &
        !suppressWarnings(as.numeric(diag(as.matrix(t0cov)))) %in% 0
      t0separate <- (!t0covIsTotal && any(ownvariance)) || anystationary
      if(!t0separate){
        t0aug <- ctModelLatexAugmentT0(popmeans=popmeans, popcov=popcov,
          timat=timat, ctm=ctmodel, t0means=t0means,
          t0cov=t0cov, latentPopNames=latentPopNames, t0covIsTotal=t0covIsTotal)
        popmeans <- t0aug$popmeans
        popcov <- t0aug$popcov
        extracov <- lapply(extracov, .ctLatexExpandCov, pars=rownames(t0aug$popcov))
        timat <- t0aug$timat
      }
      popmeans <- .ctLatexNumber(popmeans, digits)
      popcov <- .ctLatexNumber(popcov, digits)
      extracov <- lapply(extracov, .ctLatexNumber, digits=digits)
      timat <- .ctLatexNumber(timat, digits)
      if(!linearise && !transforms %in% 'none') tforms <- .ctLatexTransforms(
        if(isfit) .ctFitBaseModel(x) else ctmodel,
        rownames(popcov), rawpars)
      dopopcov <- as.logical(nrow(popcov))
      doti <- as.logical(nrow(timat))
    }
    
    dopop <- doti||dopopcov

    # DIFFUSION, T0VAR and a Gaussian MANIFESTVAR as the covariances they give,
    # where every cell they read is a number. Other indicators read their
    # MANIFESTVAR cells as standard deviations, and a T0VAR of 'stationary'
    # cells is a covariance as it stands. A fit's covariance is its own, as
    # summary() reports it: a stan fit's cells are each a mean over draws, and
    # the covariance of those means is not the mean covariance. Not T0cov,
    # which holds the initial states' population variance too.
    if(covariances){
      gaussian <- is.null(ctmodel$manifesttype) || all(as.integer(ctmodel$manifesttype) %in% 0)
      for(mi in c('DIFFUSION', 'T0VAR', if(gaussian) 'MANIFESTVAR')){
        d <- if(mi %in% 'MANIFESTVAR') ctmodel$n.manifest else ctmodel$n.latent
        if(!d || is.null(ctmodel[[mi]])) next
        cells <- as.matrix(ctmodel[[mi]])[seq_len(d), seq_len(d), drop=FALSE]
        if(all(cells[!upper.tri(cells)] %in% 'stationary')){
          ctmodel[[mi]] <- matrix('stationary', d, d)
          covform <- c(covform, mi)
          next
        }
        num <- suppressWarnings(matrix(as.numeric(cells), d, d))
        num[upper.tri(num)] <- 0
        if(anyNA(num)) next
        own <- if(isfit) e[[paste0('pop_', c(DIFFUSION='DIFFUSIONcov',
          MANIFESTVAR='MANIFESTcov', T0VAR='')[[mi]])]]
        cov <- if(!is.null(own)) as.matrix(ctCollapse(own,1,mean))[seq_len(d), seq_len(d), drop=FALSE] else
          .ctCovForward(num, if(is.null(ctmodel$covmattransform)) 'rawcorr' else
            as.character(ctmodel$covmattransform)[1], .ctCovZeroCells(num))
        ctmodel[[mi]] <- if(isfit) cov else .ctLatexNumber(cov, digits)
        covform <- c(covform, mi)
      }
    }
    if(isfit) for(mi in names(ctmodelmats))
      ctmodel[[mi]] <- .ctLatexNumber(as.matrix(ctmodel[[mi]]), digits)

### this section replaced t0var fixed values with params, seemed broken...
    # if(!'ctStanFit' %in% class(x)){ #if a model
    #   
    #   t0index <- unique(ctmodel$pars$row[ctmodel$pars$matrix %in% 'T0MEANS' & 
    #       ctmodel$pars$indvarying & is.na(ctmodel$pars$value)]) #which t0means are indvarying
    #   if(length(t0index)){
    #     t0varpopcov <- matrix(
    #       paste0('Pcorsqrt_',t0index,'_',rep(t0index,each=length(t0index))),
    #       nrow=length(t0index),ncol=length(t0index))
    #     t0varpopcov[upper.tri(t0varpopcov)] <- 0
    #     # ms$indvarying[ms$param > 0 & ms$row <= x$standata$nlatent & ms$matrix %in% 1 & ms$indvarying > 0]
    #     ctmodel$T0VAR[t0index,t0index] <- t0varpopcov
    #   }
    # }
    
    continuoustime <- ctmodel$continuoustime
  } else {
    dopop <- FALSE
    if(! 'ctsemInit' %in% class(ctmodel)) stop('not a ctsem model!')
    continuoustime <- TRUE
  }
  
  if(equationonly) compile <- FALSE

  # Values drawn at each row (ctModel's TDrandom): their block, read off the
  # model as it stands, and then the time dependent predictors as the dynamics
  # show them.
  drawn <- !is.null(.ctTDrandomValues(ctmodel))
  drawnblock <- if(drawn) ctModelLatexDrawnBlock(ctmodel, matrixnames=matrixnames) else ""
  ctmodel <- .ctLatexTDpredShown(ctmodel)
  
  
  
  
  
  
  W <- diag(1,1)
  if(continuoustime) diag(W) <- 't-u'
  
  #out = 'Hello' 
  
  
  out <- ifelse(equationonly,"",paste0("
\\documentclass[a4paper]{article}
\\usepackage{geometry}
\\geometry{paperwidth=\\maxdimen,paperheight=\\maxdimen,margin=1cm}

\\usepackage[fleqn]{amsmath} %for multiple line equations
\\usepackage[active,tightpage,displaymath]{preview}
\\usepackage{bm}
\\newcommand{\\vect}[1]{\\boldsymbol{\\mathbf{#1}}}

\\begin{document}
\\pagenumbering{gobble}
\\begin{",textsize,"}
"))
  
  if (minimal){
    out <- paste0(out, .ctLatexMinimal(ctmodel, continuoustime))
  } else { #end minimal
    showd <- ifelse(continuoustime,"\\mathrm{d}","") #for continuous or discrete system
    
    # if(covMatrices){
    #   if('ctStanFit' %in% class(m)){
    #     cp <- ctSummaryMatrices(m)
    #     ctmodel$T0VAR <- cp$T0COV
    #     ctmodel$DIFFUSION <- cp$DIFFUSIONcov
    #     } else {
    #       ctmodel$T0VAR[upper.tri(ctmodel$T0VAR)] <- t(ctmodel$T0VAR)[upper.tri(ctmodel$T0VAR)]
    #       ctmodel$DIFFUSION[upper.tri(ctmodel$DIFFUSION)] <- t(ctmodel$DIFFUSION)[upper.tri(ctmodel$DIFFUSION)]
    #     }
    # }
    
    
    
    
    # The names the distribution above gives the initial states: a person's
    # initial state is that person's draw from it.
    t0labels <- if(dopop) unname(ctModelLatexT0Labels(ctmodel, rawpars))
    t0mean <- as.matrix(ctmodel$T0MEANS)
    if(t0separate) t0mean[t0labels %in% rawpars,1] <- t0labels[t0labels %in% rawpars]
    initialStateLatex <- if(marks$full) paste0("\\parbox{10em}{\\centering{Initial\\linebreak latent\\linebreak state:}}
  &\\underbrace{",bmatrix(matrix(paste0(ctmodel$latentNames))),"
    \\big(t_0\\big)}_{\\vect{\\eta} (t_0)}	\\sim \\mathrm{N} \\left(\\vect{\\eta}_{\\infty}, \\vect{\\Sigma}_{\\infty}\\right) \\\\ \\\\
") else if(!dopop || t0separate) paste0("\\parbox{10em}{\\centering{Initial\\linebreak latent\\linebreak state:}}
  &\\underbrace{",bmatrix(matrix(paste0(ctmodel$latentNames)))," 
    \\big(t_0\\big)}_{\\vect{\\eta} (t_0)}	\\sim \\mathrm{N} \\left(
              \\underbrace{
        ",bmatrix(t0mean),"}",if(matrixnames) "_\\textrm{T0MEANS}",",
      \\underbrace{","
        ",.ctLatexCovCells(ctmodel$T0VAR, 'T0VAR' %in% covform),"
      ",ifelse(!matrixnames,"}_{{", "}_{\\underbrace{"),"\\vect{Q^{*}}_{t0}}",ifelse(!matrixnames,"}",
        paste0("_\\textrm{",if('T0VAR' %in% covform) "T0cov" else "T0VAR","}}")),"
      \\right) \\\\ \\\\
") else paste0("\\parbox{10em}{\\centering{Initial\\linebreak state:}}
  &\\underbrace{",bmatrix(matrix(ctmodel$latentNames)),
      "\\big(t_0\\big)}_{\\vect{\\eta} (t_0)} = \\underbrace{",
      bmatrix(matrix(t0labels)),"}",
      if(matrixnames) "_\\textrm{T0MEANS}"," \\\\ \\\\
")
    
    equations <- paste0("
 \\setcounter{MaxMatrixCols}{200}
 \\begin{flalign*}
  &\\begin{aligned}
  ",if(dopop) .ctLatexPopulationBlock(popcov, extracov, popmeans, timat,
        levelmembers, ctmodel, linearise,
        relabel = !isfit, transforms = tforms,
        initial = !t0separate, shown = transforms, digits = digits), initialStateLatex,
      ctModelLatexDynamicsBlock(ctmodel=ctmodel, showd=showd,
        continuoustime=continuoustime, matrixnames=matrixnames,
        splitDynamics=splitDynamics, covform=covform),
      ctModelLatexMeasurementBlock(ctmodel=ctmodel, matrixnames=matrixnames,
        splitMeasurement=splitMeasurement, covform=covform),
      drawnblock,
      "\\parbox{10em}{\\centering{System noise\\linebreak distribution per time step:}}
          &",ifelse(continuoustime,'\\Delta ',''),"\\big[W_{j \\in [1,",ctmodel$n.latent,"]}\\big](t",
      ifelse(continuoustime,'-u',''),")   \\sim  \\mathrm{N}(0,",W,") \\\\ \\\\
      \\end{aligned} \\\\")
    holds <- function(text) grepl(text, equations, fixed=TRUE)
    # The smooth functions shown: s(), and the curves named in it.
    curves <- unique(c('s', unlist(lapply(.ctStateSmoothTerms(ctmodel), `[[`, 'name'))))
    curves <- curves[vapply(curves, function(x)
      holds(paste0('\\mathrm{',texPrep(x),'}(')) || holds(paste0('\\mathrm{',texPrep(x),"}'(")), NA)]
    notes <- if(includeNote) paste0(
        if(holds("\\mathrm{cov}")) "&\\mathrm{cov}\\textrm{ gives the covariance from the standard deviations on a matrix's diagonal and the parameters below it,} \\\\
&\\textrm{as the model's covmattransform sets (see ?ctCov).} \\\\",
        if(holds("\\mathrm{root}")) "&\\mathrm{root}\\textrm{ gives a matrix whose product with its own transpose is the matrix in its braces.} \\\\",
        if(holds("\\vect{\\eta}_{\\infty}")) "&\\vect{\\eta}_{\\infty}, \\vect{\\Sigma}_{\\infty}\\textrm{: the mean and covariance the processes settle into given the subject's parameters,} \\\\
&\\vect{A}\\vect{\\eta}_{\\infty} + \\vect{b} = \\vect{0} \\textrm{ and } \\vect{A}\\vect{\\Sigma}_{\\infty} + \\vect{\\Sigma}_{\\infty}\\vect{A}^{\\top} + \\vect{G}\\vect{G}^{\\top} = \\vect{0}\\textrm{, or, where the processes are slow, their distribution} \\\\
&\\textrm{some time after a start at zero (see ?ctFit).} \\\\",
        if(holds("\\text{stationary}")) "&\\textrm{stationary: the processes start from the distribution they settle into given the subject's parameters, or, where they are slow,} \\\\
&\\textrm{from their distribution some time after a start at zero (see ?ctFit).} \\\\",
        if(dopop) paste0(if(length(extracov)) "&\\textrm{The units of each level are subscripted only in the parameter distribution.} \\\\
" else "&\\textrm{Subscript i, the subject, is shown only in the parameter distribution.} \\\\
", if(isfit) paste0("&\\textrm{The other equations show the population-level parameters, those of a subject whose ",
            paste(c(if(length(.ctLatexNonzeroRows(popcov)) || length(unlist(levelmembers)))
              "random effects", if(doti) "covariates"), collapse=" and "), " are zero.} \\\\"),
          if(holds("transforms:}}")) "&r\\textrm{: the parameter's value before its transform, as inside tform}\\{\\}\\textrm{ above.} \\\\",
          if(holds("\\textrm{tform}") && !holds("transforms:}}")) "&\\textrm{tform}\\{\\}\\textrm{ applies each parameter's transform to its raw value.} \\\\",
          if(linearise) "&\\textrm{Linearised approximation of subject parameter distribution shown.} \\\\",
          if(length(extracov)) "&\\textrm{A level's random effects are shared by every subject within the same unit of that level; covariate effects act on each subject.} \\\\"),
        # Only for a model that has such cells: for every other model this line
        # would be a caveat about something the reader cannot see.
        if(isTRUE(nrow(contextcells) > 0)) "&\\textrm{A cell that reads a state, a predictor or a parameter that differs between subjects keeps its expression, with the estimates in place of the parameters.} \\\\",
        if(length(curves)) paste0("&",paste0("\\mathrm{",texPrep(curves),"}()",collapse=", "),
          if(length(curves) > 1L) "\\textrm{ are smooth functions" else "\\textrm{ is a smooth function",
          " estimated from the data.} \\\\"),
        if(holds("log1p\\_exp") && !holds("log1p\\_exp}(x) =")) "&\\mathrm{log1p\\_exp}(x) = \\log\\left(1+e^{x}\\right) \\\\",
        if(drawn) "&\\textrm{The values in }\\vect{z}(t)\\textrm{ are drawn at each row of the data, independently of the processes, of each other and of every other row.} \\\\",
        # A reduced-rank population covariance is a claim about the individual
        # differences, and a figure is read long after the message that
        # announced it. Note only: this branch renders no individual-differences
        # block at all for a julia fit -- full rank or reduced -- so there is
        # nothing here for a matrix to qualify, and saying the dimension count
        # is the honest half of the job that can be done without building that
        # section first.
        if(inherits(x,'ctFit')) .ctPopRegressionLatexNote(x))
    if(length(notes) && nzchar(notes)) notes <- sub("&", "&\\textrm{Note: } ", notes, fixed=TRUE)
    out <- paste0(out, equations, notes,
      "\\end{flalign*}
      ")
  }
  
  if(!equationonly) out <- paste0(out, 
    "  \\end{",textsize,"}
\\end{document}")
  
  
  if(tex) {
    oldwd <- getwd()
    setwd(dir = folder)
    on.exit(setwd(oldwd))
    write(x = out,file = paste0(filename,'.tex'))
    if(compile){
      hastex <- !Sys.which('pdflatex') %in% ''
      a=try(tools::texi2pdf(file=paste0(filename,'.tex'),quiet=FALSE, clean=TRUE))
      if('try-error' %in% class(a)) {
        
        if(!grepl('SunOS',Sys.info()['sysname']) && requireNamespace('tinytex',quietly=TRUE)){
          a=try(tinytex::pdflatex(file=paste0(filename,'.tex'), clean=TRUE))
          if('try-error' %in% class(a)) message('The equations were not compiled. If there is no LaTeX installation, tinytex::install_tinytex() installs one.')
        } else {
          open <- FALSE
          message('Tex compiler not found -- you could install the tinytex package using:\ninstall.packages("tinytex")\ntinytex::install_tinytex()')
        }
      }
      
      # Handle PNG rendering
      if(!'try-error' %in% class(a)) {
        if(requireNamespace('pdftools', quietly=TRUE)) {
          bitmap <- pdftools::pdf_render_page(paste0(filename,'.pdf'), dpi=300)
          
          # Display PNG in RStudio viewer if available
          if(interactive() && requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
            # Write bitmap to temp PNG file for viewer
            temp_png <- tempfile(tmpdir = tempdir(), fileext = ".png")
            png::writePNG(bitmap, temp_png)
            # Use relative path from HTML file
            temp_html <- tempfile(tmpdir = dirname(temp_png), fileext = ".html")
            png_name <- basename(temp_png)
            writeLines(paste0('<img src="', png_name, '" style="max-width:100%; height:auto;">'), temp_html)
            rstudioapi::viewer(temp_html)
          } else if(interactive()) {
            # Fallback to plot device - convert bitmap to raster first
            temp_png <- tempfile(fileext = ".png")
            png::writePNG(bitmap, temp_png)
            img <- png::readPNG(temp_png)
            old_par <- par(mar=c(0,0,0,0))  # Save old settings
            plot(as.raster(img), asp=1)
            par(old_par)  # Restore original settings
            unlink(temp_png)
          }
        } else {
          message('pdftools package required for viewing output within R. Install with: install.packages("pdftools")')
        }
        
        if(savepng){
          if(requireNamespace('pdftools', quietly=TRUE)) {
            # Save the bitmap as a PNG file
            png_filename <- paste0(filename, '.png')
            png::writePNG(bitmap, png_filename)
            message(paste("PNG saved to", png_filename))
          } else {
            stop("pdftools package required for savepng=TRUE. Install with: install.packages('pdftools')")
          }
        }
        
        if(interactive() && open) try(openPDF(paste0(filename,'.pdf')))
      } #end if succcessful compile
    } #end if compile
  }# end if tex
  return(invisible(out))
}

