#to do
# don't need statedep, use whenmat?


ctModel0DRIFT <- function(ctm,continuoustime){
  repval <- ifelse(continuoustime,-1e-6, 1-1e-6)
  checkval <- ifelse(continuoustime,0, 1)
  if(any(ctm$pars$value %in% checkval & ctm$pars$matrix %in% 'DRIFT' & ctm$pars$row == ctm$pars$col)) {
    message('Setting DRIFT diagonals of ',checkval,' to approximate ', checkval,' of ',repval)
    ctm$pars$value[ctm$pars$value %in% checkval & ctm$pars$matrix %in% 'DRIFT' & ctm$pars$row == ctm$pars$col] <- repval
  }
  return(ctm)
}

simpleStateCheck <- function(x){   #checks if system matrix elements that reference states are 'simple' -- don't contain operations
    if(grepl('\\b(state)\\b\\[\\d+\\]',x) & !grepl('tdpreds[',x,fixed=TRUE)){ #if state based and not referencing tdpreds
      refmatches <- gregexpr('\\[(\\d+\\W*\\d*)\\]', x) #within sq brackets, find digits, possibly with non word chars, possibly with more digits.
      simplestate <- refmatches[[1]][1] > 0 && #if state
        length(unique(regmatches(x,refmatches)[[1]])) == 1 #reference 1 state only (possibly multiple times)
  }else simplestate <- FALSE
  return(simplestate) 
}


#' Defunct functions in ctsem
#'
#' These functions were part of ctsem 3.11.1 and have since been removed.
#' Each now stops with a message naming its replacement.
#' \itemize{
#'   \item \code{ctCheckFit}: use \code{\link{ctPostPredPlots}}, whose
#'     \code{'LaggedCovariance'} and \code{'MeanTrajectory'} panels replace it,
#'     or \code{\link{ctFitCheckCov}} for the lagged covariance check alone.
#'   \item \code{ctFitUpdateModel} and \code{ctStanUpdModel}: use
#'     \code{\link{ctFitUpdate}}, which takes new data and new arguments.
#'   \item \code{ctModelCoverage_check}: use \code{\link{ctCoverageCheck}},
#'     with arguments \code{initialData}, \code{fittingModel}, \code{niter},
#'     \code{fitArgs}, \code{targets}, \code{seed} and \code{cores}.
#'   \item \code{ctEmpiricalBayesFit}: fit random effects with
#'     \code{\link{ctFit}}, and get each subject's estimates with
#'     \code{\link{ctSubjectPars}}.
#' }
#'
#' @param ... Ignored.
#' @name ctsem-defunct
#' @aliases ctCheckFit ctFitUpdateModel ctStanUpdModel ctModelCoverage_check
#'   ctEmpiricalBayesFit
#' @keywords internal
#' @export
ctFitUpdateModel <- function(...) .Defunct('ctFitUpdate')

#' @rdname ctsem-defunct
#' @export
ctStanUpdModel <- function(...) .Defunct('ctFitUpdate')

# ctCheckFit was exported in 3.11.1; without this a call written against that
# release would fail with "could not find function" and no pointer onward.
#' @rdname ctsem-defunct
#' @export
ctCheckFit <- function(...) .Defunct('ctPostPredPlots', msg = paste0(
  "'ctCheckFit' is defunct. Use ctPostPredPlots(fit), whose 'LaggedCovariance' ",
  "and 'MeanTrajectory' panels replace it, or ctFitCheckCov() for the lagged ",
  "covariance check alone."))

#' @rdname ctsem-defunct
#' @export
ctModelCoverage_check <- function(...) .Defunct('ctCoverageCheck', msg = paste0(
  "'ctModelCoverage_check' is defunct. Use ctCoverageCheck(), whose arguments ",
  "are initialData, fittingModel, niter, fitArgs, targets, seed and cores."))

#' @rdname ctsem-defunct
#' @export
ctEmpiricalBayesFit <- function(...) .Defunct('ctFit', msg = paste0(
  "'ctEmpiricalBayesFit' is defunct. Fit random effects with ctFit(), and get ",
  "each subject's estimates with ctSubjectPars()."))



ctModelStatesAndPARS <- function(ctspec, statenames,tdprednames,tiprednames=NULL){ #replace latentName and par references with square bracket refs
  #detect state refs
  # 
  ln <- statenames
  for(li in c(1:length(ln))){
    for(ri in grep(paste0('\\b(',ln[li],')\\b'),ctspec$param)){
      ctspec$param[ri] <- gsub(paste0('\\b(',ln[li],')\\b'),paste0('state[',li,']'),ctspec$param[ri])
    }
  }
  
  if(length(tdprednames)>0){
    ln <- tdprednames
    for(li in c(1:length(ln))){
      for(ri in grep(paste0('\\b(',ln[li],')\\b'),ctspec$param)){
        ctspec$param[ri] <- gsub(paste0('\\b(',ln[li],')\\b'),paste0('tdpreds[rowi, ',li,']'),ctspec$param[ri])
      }
    }
  }

  # A time independent predictor named in a cell reads the subject's value of
  # it: one number per subject, as a time dependent predictor is one per row.
  # The julia backend evaluates it (`.ctJuliaTDExpression()`); the stan
  # program has no such reference and ctFit refuses it there.
  if(length(tiprednames)>0){
    ln <- tiprednames
    for(li in c(1:length(ln))){
      for(ri in grep(paste0('\\b(',ln[li],')\\b'),ctspec$param)){
        ctspec$param[ri] <- gsub(paste0('\\b(',ln[li],')\\b'),paste0('tipreds[',li,']'),ctspec$param[ri])
      }
    }
  }
  
  #expand pars
  
  # A blank label is not a parameter. `.ctContextCellTable()` runs this function
  # over a shim whose `param` column holds the *transform* text, so every PARS
  # cell without a transform arrives here as "". Treated as a name, "" matches
  # a word-boundary pattern with nothing between the boundaries -- i.e. every
  # row -- and `parmatch` then picks up every PARS cell at once, which is what
  # produced ~50 copies of "argument 'replacement' has
  # length > 1" on any model with more than one PARS cell. Nothing downstream
  # was wrong (the vectorised replacement was discarded along with the
  # meaningless match), but a name has to be a name for any of this to be
  # meaningful, so blanks are dropped before the loop rather than survived
  # inside it.
  ln <- ctspec$param[ctspec$matrix %in% 'PARS' & !is.na(ctspec$param)] #get extra pars
  ln <- unique(ln[nzchar(trimws(ln))])
  
  for(li in seq_along(ln)){ #for every extra par
    # Repeating one label across PARS cells is ctsem's equality constraint: the
    # cells hold the same parameter, so a reference to it can resolve to any of
    # them and the first is as good as the last. Taking it explicitly keeps the
    # replacement a single string.
    parmatch <- which(ctspec$param %in% ln[li] & ctspec$matrix %in% 'PARS')[1] #which row is the par itself
    # if(grepl('beep2',ln[li])) browser()
    for(ri in grep(paste0('\\b',ln[li],'\\b'),ctspec$param)){ #which rows contain the par
      if(!(ctspec$param[ri] == ln[li] & ctspec$matrix[ri]=='PARS')){ #that are not the par itself in the pars matrix# #removed limitation of referencing within PARS matrices
        # print(ctspec$param[ri])
        # print(ctspec$matrix[ri])
        # print(gsub(paste0('\\b',ln[li],'\\b([^\\[])'), #replace with PARS reference...
        # paste0('PARS[',ctspec$row[parmatch],',',ctspec$col[parmatch],']\\1'),ctspec$param[ri]))
        # browser()
        ctspec$param[ri] <- 
          gsub(paste0('\\b',ln[li],'(\\b([^\\[])|$)'), #replace with PARS reference... 
            paste0('PARS[',ctspec$row[parmatch],',',ctspec$col[parmatch],']\\1'),ctspec$param[ri])
      }
    }
  }
  return(ctspec)
}

# The fitted template of each transform text met in this session
# (`ctModelTransformsToNum()`): the same text always fits the same shape, and
# the grid search over the templates was nearly all of a small fit's R-side
# preparation (0.65 of 0.74 s a ctFit(fit = FALSE), local). Kept as texts
# and rows rather than as names in an environment, whose names are limited to
# 10000 bytes and cannot be empty.
.ct_transform_fits <- new.env(parent = emptyenv())
.ct_transform_fits$text <- character()
.ct_transform_fits$row <- list()

# A transform text read exactly as one of the shapes ctsem's templates take,
# `offset + multiplier * g(param * meanscale + inneroffset)` with `g` one of
# `tformshapes()`'s first six (identity, log1p_exp, exp, inverse logit, cube,
# log1p), or NULL where none reproduces it. The argument of `g` is found in
# the expression -- an argument of a call in it that is affine in `param`, or
# that argument negated, which is how `1/(1+exp(-x))` reads its `x` --
# `meanscale` and `inneroffset` read off it at two points, and `multiplier`
# and `offset` fitted against `g` over a fixed grid; a template is taken only
# where it then reproduces the text at every point of the grid, to rounding.
# Exact where the grid search below is a least-squares approximation: that
# search lost every constant too small to move its residual -- the 1e-10
# floor on a variance -- and took most of a small fit's R-side preparation.
.ctTransformMatch <- function(text) {
  expr <- tryCatch(str2lang(text), error = function(e) NULL)
  if (is.null(expr) || !"param" %in% all.names(expr)) return(NULL)
  # Evaluated where ctsem's own functions (log1p_exp, inv_logit) are found.
  at <- function(e, p) tryCatch(suppressWarnings(as.numeric(
    eval(e, list(param = p), asNamespace("ctsem")))), error = function(err) NULL)
  grid <- c(-2.1, -1.4, -0.85, -0.4, -0.1, 0.15, 0.5, 0.95, 1.5, 2.2)
  y <- at(expr, grid)
  if (length(y) != length(grid)) return(NULL)
  ok <- is.finite(y)
  if (sum(ok) < 6L) return(NULL)
  # Candidate arguments of `g`: every call argument in the expression that
  # holds `param`, each also negated.
  args <- list()
  collect <- function(e) {
    if (!is.call(e)) return(invisible(NULL))
    for (a in as.list(e)[-1]) {
      if ("param" %in% all.names(a)) {
        args[[length(args) + 1L]] <<- a
        collect(a)
      }
    }
    invisible(NULL)
  }
  collect(expr)
  # The numbers the text writes, either sign.
  numbers <- function(e) if (is.numeric(e)) e else if (is.call(e))
    unlist(lapply(as.list(e)[-1], numbers)) else numeric()
  written <- as.numeric(numbers(expr))
  literals <- unique(c(written, -written))
  literals <- literals[is.finite(literals) & literals != 0]
  inners <- list()
  for (a in args) {
    u <- at(a, grid)
    if (length(u) != length(grid) || !all(is.finite(u[ok]))) next
    s <- (u[grid == 0.5] - u[grid == -0.1]) / 0.6
    i <- u[grid == -0.1] + 0.1 * s
    if (!is.finite(s) || abs(s) < 1e-12) next
    if (max(abs(u[ok] - (s * grid[ok] + i))) > 1e-10 * (1 + max(abs(u[ok])))) next
    for (sg in c(1, -1)) inners[[length(inners) + 1L]] <- c(sg * s, sg * i)
  }
  # A positive meanscale first: the inverse logit and the cube each read
  # exactly both ways (1 - inv_logit(-x) is inv_logit(x)), and the
  # templates' own form is the positive one.
  if (length(inners)) inners <- inners[order(vapply(inners, function(v) v[1] < 0,
    logical(1)))]
  shapes <- list(function(x) x, log1p_exp, exp, function(x) 1 / (1 + exp(-x)),
    function(x) x^3, log1p)
  for (type in seq_along(shapes) - 1L) {
    for (inner in if (type == 0L) list(c(1, 0)) else inners) {
      g <- suppressWarnings(shapes[[type + 1L]](inner[1] * grid + inner[2]))
      use <- ok & is.finite(g)
      if (sum(use) < 6L || stats::sd(g[use]) == 0) next
      fit <- stats::lm.fit(cbind(1, g[use]), y[use])
      o <- unname(fit$coefficients[1])
      m <- unname(fit$coefficients[2])
      if (!is.finite(o) || !is.finite(m) || m == 0) next
      if (max(abs(y[use] - (o + m * g[use]))) > 1e-9 * (1 + max(abs(y[use])))) next
      # The offset again where the transform is smallest, where rounding
      # costs least: fitted against values near 5, a floor of 1e-10 kept only
      # its first four figures.
      k <- which(use)[which.min(abs(y[use]))]
      o <- y[k] - m * g[k]
      # The arithmetic's last bits off: a number within a millionth of one the
      # text writes is that number (the floor's 1e-10 itself), any other is
      # kept to 12 figures, which turns 4.999999999999999 into 5.
      snap <- function(x) {
        if (abs(x) < 1e-13 * (1 + abs(m))) return(0)
        near <- literals[abs(x - literals) <= 1e-6 * abs(literals)]
        if (length(near)) near[1] else signif(x, 12)
      }
      return(data.frame(type = type,
        formula = tformshapes(singletext = TRUE)[type + 1L],
        offset = snap(o), inneroffset = if (type == 0L) 0 else snap(inner[2]),
        multiplier = snap(m), meanscale = if (type == 0L) 1 else snap(inner[1]),
        lsfit = 0, exact = TRUE, stringsAsFactors = FALSE))
    }
  }
  NULL
}

ctModelTransformsToNum<-function(ctm){
  
  transformvaluecols <- c('multiplier','offset','meanscale','inneroffset')
  if(all(c('transform', transformvaluecols) %in% colnames(ctm$pars))){
    transformnumeric <- is.na(ctm$pars$transform) |
      !is.na(suppressWarnings(as.numeric(ctm$pars$transform)))
    if(all(transformnumeric)) return(ctm)
  }
  
  fit.eqs = function(e) {
    # print(e)
    # List the types of formulas we might encounter.
    types=c(tformshapes(singletext = TRUE))
    formula.types = data.frame(
      type =0:(length(types)-1),
      formula = types,
      offset = 0,
      inneroffset = -.3, #c(0, rep(0,length(types)-1)),
      multiplier = 1,
      meanscale = 1, #c(1, rep(1,length(types)-1)),
      lsfit = NA,
      stringsAsFactors = FALSE
    )
    formula.types[formula.types$type==0,c('inneroffset','meanscale')] <- NA
    # Get some param values over multiplier wide range, and compute the corresponding y
    # values.
    
    param = c(seq(-2, 2, .1),seq(-10,10,.5),c(rnorm(10)))
    # After the draw, so a fit advances the random stream as it always has:
    # the default starting values are drawn from it next.
    known <- match(e, .ct_transform_fits$text)
    if (!is.na(known)) return(.ct_transform_fits$row[[known]])
    exact <- .ctTransformMatch(e)
    if (!is.null(exact)) {
      .ct_transform_fits$text <- c(.ct_transform_fits$text, e)
      .ct_transform_fits$row <- c(.ct_transform_fits$row, list(exact))
      return(exact)
    }
    y = eval(parse(text=e)) #eval(substitute(substitute(e, list(param = param)), list(e = as.quoted(e)[[1]]))))
    keep <- abs(y) < 1e5 & !is.na(param)
    keep[is.na(keep)] <- FALSE
    param <- param[keep]
    y <- y[keep]
    # plot(param,y)

    # The numbers the expression writes, which seed the search below.
    etmp<-gsub('\\(',' ',e)
    etmp<-gsub('\\)',' ',etmp)
    etmp<- gsub('([^0-9])\\.','\\10.',etmp) #add a zero in front of decimal only numbers
    escn <- unlist(regmatches(etmp, gregexpr('[0-9,.]+e+-?[0-9\\b[0-9]+', etmp))) #replace scientific notation
    escn<- as.numeric(gsub('\\(', '-', gsub(',', '', escn)))
    etmp <- gsub('\\b[0-9,.]+e+-?[0-9\\b[0-9]+','',etmp)
    etmp <- gsub("\\[.*\\]","",etmp)
    exprnumbers <- unlist(regmatches(etmp, gregexpr('\\b[0-9,.]+\\b', etmp)))
    exprnumbers <- suppressWarnings(as.numeric(gsub('\\(', '-', gsub(',', '', exprnumbers))))
    exprnumbers <- c(exprnumbers,escn)
    # A template has four numbers, and the exact reading above takes every
    # expression that is one. An expression writing more is no template, and
    # its numbers' product grid is the size of their count to the fourth: a
    # cell of 200 Wiener series terms asked for 1458 GB. Left as written.
    if (length(setdiff(unique(exprnumbers[!is.na(exprnumbers)]), c(0, 1))) > 4L) {
      none <- formula.types[1, ]
      none$lsfit <- Inf
      none$exact <- FALSE
      .ct_transform_fits$text <- c(.ct_transform_fits$text, e)
      .ct_transform_fits$row <- c(.ct_transform_fits$row, list(none))
      return(none)
    }

    # Try to fit each formula to the data.
    success <- FALSE
    for(tryi in 1:2){ #if no success try with more enthusiasm
      if(success) next
      for(i in 1:nrow(formula.types)) {
        if(i > 1 && any((formula.types$lsfit < .001) %in% TRUE)) next #found the answer already
        tftype <- formula.types$type[i]
        # Parsed once per template, not at every point of the grid.
        tfexpr <- parse(text = formula.types$formula[i])
        
        ff <- function(pars){
          multiplier=pars[1];
          offset=pars[2];
          if(tftype > 0) {
            meanscale=pars[3];
            inneroffset=pars[4]
          } else{
            meanscale=1;inneroffset=0
          }
          yest<- suppressWarnings(eval(tfexpr))
          res <- (sum( ((y-yest)^2)/(abs(y)+.01)))
          if(is.na(res)) res <- 1e100
          return(res)
        }
        
        ffg <- function(pars){
          b=ff(pars)
          g=try(sapply(1:length(pars),function(x) {
            parx=pars
            parx[x]<-pars[x]+1e-12;
            (b-ff(parx))/1e-12
          }))
          if('try-error' %in% class(g)) g <- rnorm(pars)
          if(any(is.na(g))) g[is.na(g)] <- rnorm(sum(is.na(g)))
          return(-g)
        }
        
        if(tryi==1){
          samplestarts <- unique(c(exprnumbers,0,1))#,rep(0,max(0,4-length(samplestarts))))
          samplestarts <- unique(c(samplestarts,-samplestarts))
          teststarts=expand.grid(rep(list(samplestarts), 4))
          if(is.na(formula.types$meanscale[i])) teststarts[,3] <- 1
          if(is.na(formula.types$inneroffset[i])) teststarts[,4] <- 0
          teststarts <- unique(teststarts)
        } else{
          
          gridbase=ifelse(tryi==1,1.5,.5)
          gs=seq(-2,2,gridbase)
          p1g <- p2g <- sort(c(-exp(gs),exp(gs)))
          if(tftype > 0){
            p3g <- p4g <- p1g
          } else {
            p3g <-1
            p4g <-0
          }
          min <- Inf
          
          teststarts <- expand.grid(p1g,p2g,p3g,p4g)
          
          teststarts <- teststarts[teststarts[,3]!=0,]
          teststarts <- teststarts[teststarts[,1]!=0,]
          teststarts <- teststarts[!duplicated(teststarts),]
        } #end try 2 setup
        # 
        res <- apply(teststarts,1,function(x) ff(unlist(x)))
        start.params <- teststarts[which(res == min(res))[1],]
        fit <- list()
        fit$par <- as.numeric(c(start.params))
        fit$f<-res[which(res == min(res))[1]]
        
        
        formula.types$offset[i] = fit$par[2] #round(coef(fit)[["offset"]])
        formula.types$multiplier[i] = fit$par[1] #round(coef(fit)[["multiplier"]])
        
        if(formula.types$type[i] >0) {
          formula.types$meanscale[i] = fit$par[3] #round(coef(fit)[["meanscale"]])
          formula.types$inneroffset[i] = fit$par[4] #round(coef(fit)[["inneroffset"]])
        } else {
          formula.types$meanscale[i] =1
          formula.types$inneroffset[i]=0
        }
        formula.types$lsfit[i] = fit$f #AIC(fit)
      }
      # 
      # if(any(formula.types$lsfit < 1e-6)) success <- TRUE else {
      #   
      #   message('Trying to determine transforms...')#
      # }
      success<-TRUE
    }
    
    best <- formula.types[which(formula.types$lsfit %in% min(formula.types$lsfit,na.rm=TRUE))[1],]
    best$exact <- FALSE
    .ct_transform_fits$text <- c(.ct_transform_fits$text, e)
    .ct_transform_fits$row <- c(.ct_transform_fits$row, list(best))
    return(best)
  }
  
  rownames(ctm$pars)=1:nrow(ctm$pars)
  newrows <- which(!is.na(ctm$pars$transform))
  if(length(newrows) ==0){
    # No transforms means no free parameters. The value columns are still read
    # downstream (.ctModelMatSetup()), and a model of fixed values failed there
    # with "undefined columns selected" -- ctGenerate(fromPriors = TRUE) on it.
    for(cl in setdiff(transformvaluecols, colnames(ctm$pars))) ctm$pars[[cl]] <- NA_real_
    return(ctm)
  } else{
    eqs <- ctm$pars$transform[newrows]
    uniqueeqs <- unique(eqs)
    l=lapply(uniqueeqs,fit.eqs)
    eqmatch <- match(eqs, uniqueeqs)
    df=data.frame(do.call(rbind,l))
    df[1:length(eqmatch),] <- df[eqmatch,]
    # The search's estimates rounded to six places, which its residual cannot
    # resolve beyond; an exact reading kept as it is, floors and all.
    searched <- !as.logical(df$exact)
    df$exact <- NULL
    df[searched,] <- lapply(df[searched, , drop=FALSE],
      function(x) if(is.numeric(x)) return(round(x,6)) else return(x))
    df$formula <- eqs
    df[df$lsfit > .1,c('offset','inneroffset','multiplier','meanscale')]<-NA
    colnames(df)[1] <- 'transform'
    df$transform[df$lsfit > .1] <- eqs[df$lsfit > .1]
    df$lsfit <- NULL
    
    #hack for NA's on unused pars
    df$inneroffset[!is.na(df$offset) & is.na(df$inneroffset)] <- 0
    df$meanscale[!is.na(df$offset) & is.na(df$meanscale)] <- 1
    
    rownames(df) <- newrows
    ctm$pars$transform <- NULL
    
    df <- data.table(Row.Names=as.integer(rownames(df)),df)
    nctspec <- data.table(Row.Names=1:nrow(ctm$pars),ctm$pars)
    nctspec <- data.frame(merge(nctspec,df,all=TRUE,no.dups = FALSE))
    
    nctspec <- nctspec[,c('matrix','row','col','param','value','transform','multiplier',
      'offset','meanscale','inneroffset','indvarying','sdscale',
      colnames(ctm$pars)[grep('_effect',colnames(ctm$pars),fixed=TRUE)],
      # `indvarying_<level>` says which parameters vary at a grouping level
      # above the subject, and is exactly as much a part of the specification as
      # `indvarying` is. Dropping it here silently produced a study level with
      # no random effects in it.
      colnames(ctm$pars)[grep('^indvarying_',colnames(ctm$pars))],
      colnames(ctm$pars)[grep('^sdscale_',colnames(ctm$pars))]) ]
    # 
    if(any(rl(suppressWarnings(as.numeric(nctspec$transform)) >= 6))){ #if any are jacobian calcs length(tformshapes(singletext = TRUE))))) {
      nctspec$transform[rl(suppressWarnings(as.numeric(nctspec$transform)) >= 6)] <- #adjust jacobian gradients
        suppressWarnings(as.numeric(
          nctspec$transform[rl(suppressWarnings(as.numeric(nctspec$transform)) >= 6)])) + 
        (50-6)
    }
    ctm$pars <- nctspec
    
    return(ctm)
  }
  
}


# Shared by both backends -- the julia path calls it from .ctJuliaPrepare to get
# the same state augmentation for individual differences. Do not delete with stan.
.ctModelIntOverPop <- function(m){ 
  if(sum(m$pars$indvarying) < 1) {
    message('No individual variation for .ctModelIntOverPop to work with!')
    return(m)
  } else {
    m$pars <- .ctModelCleanctspec(m$pars)
    t0mvaryingsimple <- m$pars$row[m$pars$indvarying & m$pars$matrix %in% 'T0MEANS'] #which t0means are indvarying
    t0mvaryingnames <- m$pars$param[m$pars$indvarying & m$pars$matrix %in% 'T0MEANS'] #names of t0means that are indvarying
    t0mnotvarying <- m$pars$row[!m$pars$indvarying & m$pars$matrix %in% 'T0MEANS']

    # An indvarying T0MEANS label used on more than one T0MEANS row (an
    # equality constraint between those states -- matsetup already gives them
    # one shared `param` index) must not become one augmented dimension per
    # row: downstream, the population covariance block is sized by unique
    # parameter (nindvarying, from matsetup's deduped indvarying numbering),
    # so a per-row count disagrees with it as soon as a label repeats --
    # that's the "intoverpopindvaryingindex dims declared=(3) found=(4)"
    # mismatch in the generated Stan program, and the equivalent julia-side
    # "augmented state layout" check. Only the first row gets its own
    # augmented state; later rows copy that state directly via the same
    # 'state[n]' rewrite used below for a shared non-T0MEANS parameter, just
    # pointing at an existing latent instead of a newly appended one -- which
    # also forces the duplicate row's value to literally equal the first
    # row's at every draw, rather than merely sharing a prior.
    t0mdupe <- duplicated(t0mvaryingnames)
    if(any(t0mdupe)){
      for(di in which(t0mdupe)){
        dupname <- t0mvaryingnames[di]
        duprow <- t0mvaryingsimple[di]
        srcrow <- t0mvaryingsimple[match(dupname, t0mvaryingnames)] #first occurrence's state row
        pi <- which(m$pars$matrix %in% 'T0MEANS' & m$pars$row == duprow & m$pars$param %in% dupname)
        m$pars$param[pi] <- paste0('state[',srcrow,']')
        m$pars$transform[pi] <- NA
        m$pars$indvarying[pi] <- FALSE
        m$pars[pi,paste0(m$TIpredNames,rep('_effect',m$n.TIpred))] <- 'FALSE'
      }
      t0mvaryingsimple <- t0mvaryingsimple[!t0mdupe]
      t0mvaryingnames <- t0mvaryingnames[!t0mdupe]
    }

    ivnames <- unique(m$pars$param[m$pars$indvarying & !m$pars$param %in% t0mvaryingnames]) #don't need new states for t0means
    m$latentPopNames=ivnames
    ivnamesfull <- c(t0mvaryingnames,ivnames) #for t0var naming
    nindvaryingsmall <- length(ivnames)
    
    if(length(ivnames) > 0){
      #new t0means
      t0m <- m$pars[match(ivnames, m$pars$param),,drop=FALSE]
      t0m$matrix <- 'T0MEANS'
      t0m$col <- 1
      t0m$row <- (m$n.latent+1):(m$n.latent+nindvaryingsmall)
      t0m$transform <- 'param'
      t0m$indvarying <- TRUE
      
      #new t0var
      # Built by copying a template row and assigning by *name*, not by
      # position. The positional form -- c('T0VAR',ri,ci,NA,0,NA,FALSE,1,...) --
      # encoded the column order of `pars` as a literal, so adding any column
      # anywhere before the tipred block silently misaligned every field and
      # rbind warned about a length mismatch rather than failing. Copying the
      # template also inherits whatever columns exist without naming them.
      template <- m$pars[m$pars$matrix %in% 'T0VAR' & m$pars$row==1 & m$pars$col==1,,drop=FALSE]
      newt0v <- list()
      for(ri in 1:(m$n.latent+nindvaryingsmall)){
        for(ci in 1:(m$n.latent+nindvaryingsmall)){
          if(!(ri %in% t0mnotvarying && ci %in% t0mnotvarying)){
            row <- template
            row$matrix <- 'T0VAR'
            row$row <- ri
            row$col <- ci
            row$param <- NA
            row$value <- 0
            row$transform <- NA
            row$indvarying <- FALSE
            row$sdscale <- 1
            if(m$n.TIpred > 0) row[,paste0(m$TIpredNames,'_effect')] <- 'FALSE'
            newt0v[[length(newt0v)+1L]] <- row
            m$pars <- m$pars[!(m$pars$matrix %in% 'T0VAR' & m$pars$row==ri & m$pars$col==ci),,drop=FALSE] #remove old t0var line
          }
        }}
      t0v <- do.call(rbind, newt0v)
      
      
      
      #reference new states
      for(ivi in ivnames){
        m$pars$indvarying[m$pars$param %in% ivi] <- FALSE
        m$pars[m$pars$param %in% ivi,paste0(m$TIpredNames,rep('_effect',m$n.TIpred))] <- 'FALSE'
        m$pars$param[m$pars$param %in% ivi] <- sapply(which(m$pars$param %in% ivi), function(ri){
          gsub('param',paste0( 'state[',m$n.latent+match(ivi,ivnames),']'),m$pars$transform[ri]) 
        })
        m$pars$transform[m$pars$param %in% ivi] <-NA
        
      }
      
      m$pars <- rbind(m$pars, t0m,t0v)#,drift) #
      m$pars[] <- lapply(m$pars, utils::type.convert, as.is = TRUE)
      
    } #finish loop for non simple t0means indvarying
    extralatents <- seq.int(m$n.latent+1,m$n.latent+length(ivnames),length.out=length(ivnames))
    
    m$intoverpopindvaryingindex <- c(t0mvaryingsimple,extralatents)
    return(m)
  }
}




simplifystanfunction<-function(bcalc,simplify=TRUE){ #input text of list of computations, output simplified form
  if(length(bcalc)==0 || !grepl('=',bcalc)) return('')
  bcalc=gsub(' ','',bcalc)
  if(simplify && nchar(bcalc) > 200 && exists('verbose') && as.logical(verbose) ==TRUE ){
    cat(bcalc)
    message('Trying to simplify the additional calculations...')
  }
  
  bcalc=gsub('\n','',bcalc)
  bcalcs=strsplit(bcalc,';')[[1]]
  bcalcs = bcalcs[!nchar(bcalcs)==0]
  bcalcs1=gsub('=.*','',bcalcs)
  bcalcs2=gsub('.*=','',bcalcs)
  bcalcs2 = gsub(",", "___comma___", bcalcs2, fixed = TRUE)
  bcalcs2 = gsub("[", "___leftsquarebracket___", bcalcs2, fixed = TRUE)
  bcalcs2 = gsub("]", "___rightsquarebracket___", bcalcs2, fixed = TRUE)
  
  bcalcs2c=paste0('c(',paste0(bcalcs2,collapse=', '),')')
  # With ctsem's rules for log1p_exp and inv_logit: without one, Deriv inlines
  # the function's body, and log1p_exp's overflow-free body (pmax) fails there
  # with "invalid .Internal() argument", which stopped every stan fit of a
  # model with log1p_exp in a state-dependent cell.
  if(simplify) scalcs2=.ctWithStableDerivRules(Deriv::Deriv(bcalcs2c,nderiv=0))  else scalcs2=bcalcs2c
  if(simplify && !grepl('\\.e',scalcs2)) scalcs2=bcalcs2c #hack to avoid weird leftovers from non reduced simplify
  
  if(scalcs2 == 'NULL') return('') else{
    
    names(scalcs2)=NULL
    scalcs2=gsub(' ','',scalcs2)
    
    scalcs2 = gsub(",", "__eqbreak__=", scalcs2, fixed = TRUE)
    scalcs2 = gsub("___rightsquarebracket___", "]", scalcs2, fixed = TRUE)
    scalcs2 = gsub("___leftsquarebracket___", "[", scalcs2, fixed = TRUE)
    scalcs2 = gsub("___comma___", ",", scalcs2, fixed = TRUE)
    
    scalcs2=gsub('\\.e(\\d+)<-','real e\\1 =',scalcs2)
    scalcs2=gsub('\\.e(\\d+)','e\\1',scalcs2)
    scalcs2=gsub('\\{','',scalcs2) #remove leading curly brace
    
    ec=gsub('\\b(c)\\b\\(.*','',scalcs2) #retain just the simplifications (both lhs and rhs)
    scalcs2=gsub('.*\\b(c)\\b\\(','=',scalcs2) #retain just the rhs equations for the pars, insert first =
    scalcs2=gsub(';','',scalcs2)
    
    scalcs2=gsub('\\}$','',scalcs2) #remove trailing curly ;
    scalcs2=gsub('\\)$',';',scalcs2) #replace trailing bracket close with ;
    # scalcs2=
    #   gsub('\\)*\\){1}$',';',scalcs2) #replace trailing bracket close with ;
    
    scalcs2 = strsplit(scalcs2,'__eqbreak__')[[1]]
    scalcs = paste0(bcalcs1,scalcs2,';\n')
    
    out = paste0('    {\n  ',paste0(ec,collapse='\n  '),'\n',paste0(scalcs,collapse=' '),'  } \n  ',collapse=' ')
    # cat(out)
    return(out)
  }
}



.ctModelCleanctspec <-  function(ctspec){ #clean ctspec structure, non numeric transform style
  tieffects <- colnames(ctspec)[grep('_effect',colnames(ctspec),fixed=TRUE)]
  found=FALSE
  ctspec$indvarying=as.logical(ctspec$indvarying)
  if(any(ctspec$indvarying[ctspec$matrix %in% 'T0VAR'])){
    ctspec$indvarying[ctspec$matrix %in% 'T0VAR'] <- FALSE
    message('Individual variation in T0VAR parameters not possible, removed')
  }
  
  ctspec$row <- as.integer(ctspec$row)
  ctspec$col <- as.integer(ctspec$col)
  ctspec$value=as.numeric(ctspec$value)
  # ctspec$matrix=as.integer(ctspec$matrix)
  ctspec$indvarying = as.logical(ctspec$indvarying)
  ctspec$transform=as.character(ctspec$transform) #ensure consistent type in case custom tforms used
  ctspec$param=gsub(' ','',as.character(ctspec$param)) #remove spaces
  
  
  #values imply nothing happening elsewhere
  fixed <- !is.na(ctspec$value) 
  calc <-  grepl('\\+|\\*|/|-|\\[|\\]', ctspec$param)
  ctspec$indvarying[ fixed | calc ] <- FALSE #remove indvarying for calcs also
  ctspec$param[ fixed ] <- NA
  ctspec$transform[ fixed] <- NA
  if(length(tieffects) > 0)  ctspec[fixed | calc,tieffects] <- 'FALSE'
  if(any(apply(ctspec[,c('value','param')],1,function(x) all(is.na(x))))) stop('Parameters specified as NA ! Needs a value or character label.')
  
  
  #was slow!
  # for(rowi in 1:nrow(ctspec)){ 
  #   if( !is.na(ctspec$value[rowi])) {#fixed value replacement
  #     if(any(c(!is.na(ctspec[rowi,'param']),!is.na(ctspec[rowi,'transform']),ctspec[rowi,'indvarying']))){
  #       if(ctspec[rowi,'value']!=99999) found<-TRUE
  #       ctspec[rowi,c('param','transform','indvarying')]=replacement
  #     }
  #   }
  #   if(grepl('[', ctspec$param[rowi],fixed=TRUE) || !is.na(ctspec$value[rowi])){
  #     if(ctspec$indvarying[rowi]){
  #       # message('Individual variation requested on deterministic parameter ', ctspec$param[rowi],' , setting to FALSE')
  #       ctspec$indvarying[rowi] <- FALSE
  #     }
  #     if((length(tieffects) > 0 && any(as.logical(ctspec[rowi,tieffects]) %in% TRUE)) || !is.na(ctspec$value[rowi])){
  #       # message('TI predictor effects requested on deterministic parameter ', ctspec$param[rowi],' , setting to FALSE')
  #       ctspec[rowi,tieffects] <- FALSE
  #     }
  #   } #end deterministic relations check
  #   if(all(is.na(c(ctspec[rowi,c('value','param')])))) stop('Parameters specified as NA ! Needs a value or character label.')
  # } #end row loop
  # if(found) message('Minor inconsistencies in model found - removing param name, transform and indvarying from any parameters with a value specified')
  return(ctspec)
}

# Shared by both backends, despite living in the stan model writer: the julia
# path reads these codes too (R/ctBackendSummary.R, R/ctJuliaBackend.R). Do not
# delete with stan.
.ctMatricesList <- function(unsafe=FALSE){
  base <- c(PARS=10, T0MEANS=1,LAMBDA=2,DRIFT=3,DIFFUSION=4,MANIFESTVAR=5,MANIFESTMEANS=6, CINT=7,
    T0VAR=8,TDPREDEFFECT=9)
  jacobian = c(JAx=52,Jtd=53,Jy=54) #J0=51,
  asymptotic = c(asymCINT=21,asymDIFFUSIONcov=22)
  extra <- c(DIFFUSIONcov=31,MANIFESTcov=32,T0cov=33)
  # Matrices only the julia engine reads -- ordinal thresholds, binary
  # asymptotes and a censored indicator's response scale, all refused by ctFit
  # on stan. Registered here because
  # parameter numbers come from matsetup, and a matrix missing from this list
  # would fall back to a separate numbering that collides with it; kept out of
  # `base` because the stan programs are generated from `base`
  # (dev/regenerate-stan.R), and would otherwise declare and compute matrices
  # no stan fit can have.
  julia <- c(THRESHOLDS=11, ASYMPTOTES=12, RESPONSE=13, WIENER=14, MIXTURE=15,
    TDRANDOM=16)
  all <- c(base,jacobian,asymptotic, extra, julia)
  mn <- list(base=base, jacobian=jacobian, asymptotic=asymptotic, extra=extra,
    julia=julia, all=all)
  mn$driftcint <- all[names(all) %in% c('DRIFT','CINT')]
  mn$diffusion <- all[names(all) %in% c('DIFFUSION','JAx')]
  mn$tdpred <- all[names(all) %in% c('TDPREDEFFECT','Jtd')]
  mn$measurementMean <- all[names(all) %in% c('LAMBDA','MANIFESTMEANS')]
  mn$measurementCov <- all[names(all) %in% c('MANIFESTVAR','Jy')]
  mn$t0 <- all[names(all) %in% c('T0MEANS','T0VAR')]
  return(mn)
}


# Builds ctm$modelmats: the flat matsetup / matvalues / calcs tables that index
# every parameter. Shared by both backends (R/ctJuliaBackend.R reads matsetup),
# and unrelated to the exported ctModelMatrices() accessor in R/ctStanModel.R.
.ctModelMatSetup <-function(ctm){
  mats <- .ctMatricesList(unsafe=TRUE)
  ctspec <- ctm$pars
  n.TIpred <- ctm$n.TIpred
  freepar <- 0
  freeparcounter <- 0

  indvaryingcounter <- 0
  # One row per free parameter, at most one per cell; trimmed after the loop.
  TIPREDEFFECTsetup <- matrix(0,nrow(ctspec),n.TIpred)
  # Coefficient index by `.ctTipredEffectKey()`, so two parameters given the
  # same effect name reuse one index instead of each taking a fresh one. The
  # julia path keeps the same map in `.ctJuliaTIEffects()`; the two number
  # coefficients differently but must group them identically.
  tipredkeys <- list()
  tipredcounter <- 1
  indvar <- 0
  extratformcounter <- 0
  extratforms <- c()
  calcs<-ctm$calcs

  
  matlist <- listOfMatrices(ctspec) #put back into matrix form
  # matlist <- unfoldmats(matlist) #unfold references to basic state
  ctspecp <- ctModelUnlist(matlist,matnames = names(c(mats$base,mats$jacobian,mats$julia))) #convert back to list
  ctspecp <- ctModelStatesAndPARS(ctspecp,statenames=ctm$latentNames,tdprednames=ctm$TDpredNames) #ensure PARS[,] refs are not replaced by names
  ctspec[order(ctspec$matrix, ctspec$row,ctspec$col),colnames(ctspecp)] <-  
    ctspecp[order(ctspecp$matrix, ctspecp$row,ctspecp$col),] #replace updated columns, free of direct references

  # Filled cell by cell and made into a table once: grown a row at a time by
  # rbind, with a scan of the earlier names for each cell, the table took
  # seconds on a 20-latent model.
  param_v <- indvarying_v <- tipred_v <- matrix_v <- when_v <- stateref_v <- integer(nrow(ctspec))
  matrixname_v <- character(nrow(ctspec))
  firstrow <- new.env(hash = TRUE) #the first cell of each parameter name
  # Each cell's TI effects, read a column at a time. The cells that reach them
  # below are not rewritten by the loop.
  if(n.TIpred > 0) {
    effectcols <- ctspec[paste0(ctm$TIpredNames,'_effect')]
    tifree <- do.call(cbind, lapply(effectcols, .ctTipredEffectFree))
    tilabel <- do.call(cbind, lapply(effectcols, .ctTipredEffectLabel))
  }

  for(i in 1:nrow(ctspec)){
    nm = ctspec$matrix[i]
    m = mats$all[names(mats$all) %in% nm]
    when = 0 #default, static parameter
    parameter = 0 #for fixed values
    stateref = 0 #state index for a cell that materialises from a state, not a parameter -- see matsetup column 10
    dynpar=FALSE
    simplestate <- FALSE
    tipred <- 0L
    if(!is.na(ctspec$param[i])){ #if non fixed parameter,
      
      if(grepl('\\b(state)\\b\\[\\d+\\]',ctspec$param[i])){ #if state based, 
        simplestate <- simpleStateCheck(ctspec$param[i]) #check if only 1 state we can easily handle
        
        if(simplestate){
          
          cpx <- ctspec[i,]
          cpx$transform <- gsub('\\b(state)\\b\\[\\d+\\]','param',cpx$param)
          cpx$multiplier <- cpx$offset <- cpx$meanscale <- cpx$inneroffset <- NULL

          ctspec[i,] <- ctModelTransformsToNum(list(pars=cpx))$pars
          if(is.na(suppressWarnings(as.integer(ctspec$transform[i])))) simplestate <- FALSE  #if couldn't convert to integer tform
        } #if any problems set simplestate FALSE
        
        if(simplestate){
          indvar <- 0
          # The referenced state's index. This used to be written into the
          # `param` column, which everywhere else holds a parameter number --
          # colliding with whichever real parameter happened to share that
          # index. It now goes into its own `stateref` column (matsetup column
          # 10) and `parameter` stays 0, so no parameter lookup can ever match
          # a state-referencing row.
          stateref <- as.integer(gsub('\\[|\\]','',unlist(regmatches(ctspec$param[i], #extract one or more references
            gregexpr(
              paste0('(?=\\[).*?(?<=\\])'),
              ctspec$param[i], perl=TRUE)
          )))[1])
          parameter <- 0
          if(nm %in% c('JAx',names(c(mats$driftcint,mats$diffusion)),'PARS')) when = 2 #included PARS here because they can't change due to dynamics
          if(nm %in% c('PARS')) when = 100 #because needs to be expanded to all whens when computing whenvecs -- find a better way of handling this
          if(nm %in% c('Jtd',names(mats$tdpred))) when = 3
          if(nm %in% c(names(mats$measurementMean),names(mats$measurementCov))) when = 4
          if(nm %in% c('J0',names(mats$t0))) when = 1 #t0 matrices: materialised in the second t0 pass, once PARS-dependent state is available -- see "finish updating state" in the ekf init block
          dynpar=TRUE
        }
        
      }
      
      
      if(!simplestate && grepl('[',ctspec$param[i],fixed=TRUE)){ #if a complex calc par add to list of calcs to be added to stan program
        calcs <- c(calcs, paste0(ctspec$matrix[i],'[',ctspec$row[i], ', ', ctspec$col[i],'] = ',
          ctspec$param[i]))
        when= -999 #never use this row of ctspec during calculations (calc is extracted and placed elsewhere)
        indvar=0
        dynpar=TRUE
      }#end calculation / copy parameters
      
      else if(!grepl('[',ctspec$param[i],fixed=TRUE)){ #if non calculation parameter (consider removing duplication / copyrow checks)
        
        rowmatch <- firstrow[[paste0('p', ctspec$param[i])]]
        if(!is.null(rowmatch)){ #a name an earlier cell has: that cell's parameter
          parameter <- param_v[rowmatch]
          indvar <- indvarying_v[rowmatch]
          tipred <- tipred_v[rowmatch]

        } else { #if not duplicated
          if(ctspec$indvarying[i]) {
            indvaryingcounter <- indvaryingcounter + 1
            indvar <- indvaryingcounter
          } else  indvar <- 0
          
          freeparcounter <- freeparcounter + 1
          freepar <- freeparcounter
          parameter <- freepar
          
          if(is.na(suppressWarnings(as.integer(ctspec$transform[i])))) { #extra tform needed
            # stop('extra transforms presently disabled -- use PARS matrix if necessary')
            # browser()
            extratformcounter <- extratformcounter + 1
            extratforms <- paste0(extratforms,'if(transform==',-10-extratformcounter,') param = ',
              ctspec$transform[i],';')
            ctspec$transform[i] <- -10-extratformcounter
          }
          
          if(n.TIpred > 0) {
            # Only the *free* effects are numbered. A fixed one carries its
            # value rather than a parameter slot, so counting it here would
            # shift every index after it.
            for(ei in which(tifree[i,])){
              key <- .ctTipredEffectKey(predictor = ei, parnumber = freepar, label = tilabel[i,ei])
              if(is.null(tipredkeys[[key]])){
                tipredkeys[[key]] <- tipredcounter
                tipredcounter <- tipredcounter + 1L
              }
              TIPREDEFFECTsetup[freepar,ei] <- tipredkeys[[key]]
            }
            tipred <- as.integer( any(TIPREDEFFECTsetup[freepar,] > 0))
          }
        }#end not duplicated loop
      } #end non calculation parameters
    } #end non fixed value loop

    param_v[i] <- parameter
    indvarying_v[i] <- if(!is.na(ctspec$param[i])) indvar else 0
    tipred_v[i] <- tipred
    matrix_v[i] <- m
    matrixname_v[i] <- nm
    when_v[i] <- when
    stateref_v[i] <- stateref
    # Only plain names are looked up above. A calculation cell's text can run
    # past the 10000 bytes an environment's names allow (the Wiener series on
    # the augmented route was 17583), so it is not recorded.
    if(!is.na(ctspec$param[i]) && !grepl('[', ctspec$param[i], fixed = TRUE) &&
        is.null(firstrow[[paste0('p', ctspec$param[i])]])){
      assign(paste0('p', ctspec$param[i]), i, envir = firstrow)
    }
  }
  # No cell writes its row of ctspec after its own pass, so the columns are
  # read whole here.
  transform_v <- suppressWarnings(as.integer(ctspec$transform))
  matsetup <- data.frame(
    parname=ctspec$param,
    row=ctspec$row,
    col=ctspec$col,
    param=param_v, #freepar reference
    transform=ifelse(is.na(transform_v), -1L, transform_v),
    indvarying=indvarying_v,
    tipred=tipred_v,
    matrix=matrix_v, #matrix reference
    when=when_v, #when to compute
    copyrow=0L, #no cell copies another any more; the column stays because readers, the Stan programs among them, index matsetup by position
    stateref=stateref_v, #state index for a state-referencing cell -- kept out of `param` so nothing can mistake it for a parameter number. Appended last so it lands as the final matsetup column and no existing stan column index shifts.
    row.names = make.unique(matrixname_v, sep = ''), #rows named by matrix
    stringsAsFactors = FALSE)
  TIPREDEFFECTsetup <- TIPREDEFFECTsetup[seq_len(freeparcounter),,drop=FALSE]
  mval <- ctspec[,c('value','multiplier','meanscale','offset','sdscale','inneroffset'),drop=FALSE]
  mval[is.na(mval)] <- 99999

  
  
  matrixdims <- array(0L,dim=c(max(mats$all),2)) #get dims for each matrix
  sapply(mats$all, function(m) {
    matrixdims[m,]<<-as.integer(c(max(c(0,matsetup[matsetup[,'matrix'] %in% m,'row'])),
      max(c(0,matsetup[matsetup[,'matrix'] %in% m,'col']))))
  })
  
  #special matrix adjustments
  matrixdims[mats$all[names(mats$all ) == 'asymDIFFUSIONcov'],] <- 
    matrixdims[mats$all[names(mats$all ) == 'DIFFUSIONcov'],] <- 
    matrixdims[mats$all[names(mats$all ) == 'DIFFUSION'],]
  matrixdims[mats$all[names(mats$all ) == 'asymCINT'],] <- 
    matrixdims[mats$all[names(mats$all ) == 'CINT'],]
  matrixdims[mats$all[names(mats$all ) == 'MANIFESTcov'],] <- 
    matrixdims[mats$all[names(mats$all ) == 'MANIFESTVAR'],]
  matrixdims[mats$all[names(mats$all ) == 'T0cov'],] <- 
    matrixdims[mats$all[names(mats$all ) == 'T0VAR'],]
  
  #set integer types
  matsetup[,!colnames(matsetup) %in% 'parname'] <- lapply(matsetup[,!colnames(matsetup) %in% 'parname'],as.integer)
  #set numeric types
  matvalues <- data.frame(apply(mval,2,as.numeric,.drop=FALSE),stringsAsFactors = FALSE  )
  
  #sort order so PARS are computed first (in case of state dependency in PARS, further dependencies on PARS must happen after)
  matvalues = rbind(matvalues[matsetup$matrix==10,],matvalues[matsetup$matrix!=10,])
  matsetup = rbind(matsetup[matsetup$matrix==10,],matsetup[matsetup$matrix!=10,])
  
  
  return(list(
    matsetup=matsetup,   matvalues=matvalues, 
    extratforms=extratforms,
    TIPREDEFFECTsetup=TIPREDEFFECTsetup,
    matrixdims=matrixdims,
    calcs=calcs))
}



# Shared: ctm$modelmats$calcs is read by .ctPrepareData and ctContextDependence.
.ctCalcsList <- function(ctm, save=FALSE){  #extract any calcs from model into specific lists
  temp <- ctm$modelmats$calcs
  # Backward compatibility for pre-split custom measurement calculations.
  if(is.list(temp) && !is.null(names(temp)) && !is.null(temp$measurement)){
    measurementcalcs <- unlist(temp$measurement, use.names = FALSE)
    lhsclean <- gsub(' ','',gsub('=.*','',measurementcalcs),fixed=TRUE)
    meanidx <- grepl('^(LAMBDA|MANIFESTMEANS)\\[',lhsclean)
    covidx <- grepl('^(MANIFESTVAR|Jy)\\[',lhsclean)
    temp$measurementMean <- c(unlist(temp$measurementMean, use.names = FALSE), measurementcalcs[meanidx])
    temp$measurementCov <- c(unlist(temp$measurementCov, use.names = FALSE), measurementcalcs[covidx])
    if(any(!(meanidx | covidx))){
      # Keep unclassified equations in both groups so no legacy calcs are dropped.
      temp$measurementMean <- c(temp$measurementMean, measurementcalcs[!(meanidx | covidx)])
      temp$measurementCov <- c(temp$measurementCov, measurementcalcs[!(meanidx | covidx)])
    }
    temp$measurement <- NULL
  }
  if(is.list(temp)) temp <- unlist(temp, use.names = FALSE)
  temp <- as.character(temp)
  temp <- temp[nzchar(trimws(temp))]
  names(temp) <- NULL
  mats<-.ctMatricesList()
  
  calcs <- lapply(c(
    list(PARS=c(PARS=10)),
    mats[c('driftcint','diffusion','tdpred','measurementMean','measurementCov','t0')]
  ), function(mlist) { #add custom calculations to correct list of matrices
    out <- temp[unlist(sapply(temp, function(y) any(sapply(names(mlist), function(mli) 
      grepl(mli,gsub('=.*','',y))
    ))))]
    return(out)
  })
  
  if(save){ #if outputting nonlinear computations
    uniqueCounter <- 1
    uniqueNames <- c()
    calcs <- lapply(calcs, function(x){ #get unique equations and save these to output vector if save requested
      whicheqs <- which(!duplicated(gsub('^.* = ','',x)))
      if(length(x)){
        rhs <- gsub('^.* = ','',x)[whicheqs]
        lhs <- gsub(' = .*','',x)[whicheqs]
        neweqs <- paste0('if(si >0) calcs[rowi, ', uniqueCounter:(uniqueCounter+(length(lhs)-1)),'] = ',rhs)
        x <- c(x,neweqs)
        uniqueCounter <<- uniqueCounter+length(lhs)
        uniqueNames <<- c(uniqueNames,lhs)
      }
      return(x)
    })
    
    calcs$calcNames <- uniqueNames
  }
  
  
  ctm$modelmats$calcs <- calcs
  return(ctm)
}

ctStanModelWriter <- function(ctm, gendata, extratforms,matsetup, simplify=TRUE){
  #if arguments change make sure to change ctFit !
  
  mats <- .ctMatricesList()
  # #check when / if PARS needs to be computed
  # for(mlist in names(mats[-1])){
  #   if(any(unlist(lapply(ctm$calcs[[mlist]], function(m) grepl('PARS',m))))) mats[[mlist]]=c(mats[[mlist]],'PARS')
  # }
  
  
  #adjust diffusion calcs to diffusionsqrt
  # ctm$calcs$diffusion <- gsub('DIFFUSION','DIFFUSIONsqrt',ctm$calcs$diffusion)
  # intoverpopdynamiccalcs <- gsub('DIFFUSION','DIFFUSIONsqrt',intoverpopdynamiccalcs)
  
  #save calcs without intoverpop for param intitialisation
  
  
  
  
  
  
  ekfFunc<-function(ppchecking){
    out<-paste0('
  int prevrow=0;
  real prevdt=0;
  real dt=1; //initialise to make sure drift is computed on first pass
  real dtsmall;
  int dtchange=1;
  real prevtime=0;
  int T0check=0;
  matrix[nlatentpop, nlatentpop] etacov; //covariance of latent states

  //measurement 
  vector[nmanifest] err;
  vector[nmanifest] syprior;
  vector[nmanifest] sypred; //storage for predicted values in case of ordinal or binary
  matrix[nlatentpop, nmanifest] K; // kalman gain
  matrix[nmanifest, nmanifest] ypriorcov_sqrt = rep_matrix(0,nmanifest,nmanifest); 
  matrix[nmanifest, nmanifest] ycov; 
  
  matrix[nlatentpop,nlatentpop] eJAx = diag_matrix(rep_vector(1,nlatentpop)); //time evolved jacobian
  array[dosmoother ? ndatapoints : 1] matrix[nlatentpop,nlatentpop] eJAxs; //time evolved jacobian, saved for smoother
    
  row_vector[nlatentpop] state = rep_row_vector(-999,nlatentpop); 
  matrix[nlatentpop,nlatentpop] JAx; //Jacobian for drift
  //matrix[nlatentpop,nlatentpop] J0; //Jacobian for t0
  matrix[nlatentpop,nlatentpop] Jtd;//diag_matrix(rep_vector(1),nlatentpop); //Jacobian for nltdpredeffect
  matrix[ nmanifest,nlatentpop] Jy;//Jacobian for measurement 
  array[dosmoother ? ndatapoints : 0] matrix[ nmanifest,nlatentpop] Jys;//saved Jacobian for measurement smoother
     
  ',if(!is.null(ctm$taylorheun) && ctm$taylorheun==1) paste0('
  matrix[taylorheun ? nlatentpop : 0, taylorheun ? nlatentpop : 0] Kth = rep_matrix(0.0,taylorheun ? nlatentpop : 0, taylorheun ? nlatentpop : 0); 
  matrix[taylorheun ? nlatentpop : 0, taylorheun ? nlatentpop : 0] Mth = Kth;'),'

  //linear continuous time calcs
  vector[nlatent] discreteCINT;
  matrix[nlatent,nlatent] discreteDIFFUSION = rep_matrix(0.0,nlatent,nlatent);

  
  vector[nparams] rawindparams = rawpopmeans;
  vector[nparams] indparams;
  
  array[3,dosmoother ? ndatapoints : 0] matrix[nlatentpop,nlatentpop] etacovb;
  array[3,dosmoother ? ndatapoints : 0] matrix[nmanifest,nmanifest] ycovb;
  array[3,dosmoother ? ndatapoints : 0] vector[nlatentpop] etab;
  array[3,dosmoother ? ndatapoints : 0] vector[nmanifest] yb;
    
  //dynamic system matrices
  ',subjectparaminit(pop=FALSE,smats=TRUE),'
  
  asymDIFFUSIONcov = rep_matrix(0,nlatent,nlatent); //in case of derrindices need to init
  DIFFUSIONcov = rep_matrix(0,nlatent,nlatent);

  for(rowx in 0:(dokalman ? ndatapoints : 0)){
    int rowi = rowx ? rowx : 1;
    if( rowx==0 ||
      (dokalmanrows[rowi] && 
        subject[rowi] >= (firstsub - .1) &&  subject[rowi] <= (lastsub + .1))){ //if doing this row for this subset
    
    int si = rowx ? subject[rowi] : 0;
    int full = (dosmoother==1 || si ==0); //in some cases we need full computations for all observables even when missing
    array[full ? nmanifest : nobs_y[rowi]] int o; //which obs are not missing in this row
    array[full ? size(whichequals(manifesttype,1,1)) : nbinary_y[rowi] ] int o1;
    array[full ? size(whichequals(manifesttype,0,1)) : ncont_y[rowi] ] int o0;
    
    array[nobs_y[rowi]] int od = whichobs_y[rowi,1:nobs_y[rowi]]; //which obs are not missing in this row
    array[nbinary_y[rowi] ] int o1d= whichbinary_y[rowi,1:nbinary_y[rowi]];
    array[ncont_y[rowi] ] int o0d= whichcont_y[rowi,1:ncont_y[rowi]];
    
    if(!full){
      o= whichobs_y[rowi,1:nobs_y[rowi]]; //which obs are not missing in this row
      o1= whichbinary_y[rowi,1:nbinary_y[rowi]];
      o0= whichcont_y[rowi,1:ncont_y[rowi]];
    }
    if(full){ //needed to calculate yprior and yupd ysmooth
      for(mi in 1:nmanifest) o[mi] = mi;
      o1= whichequals(manifesttype,1,1);
      o0= whichequals(manifesttype,0,1);
    }
    
    if(prevrow != 0) T0check = (si==subject[prevrow]) ? (T0check+1) : 0; //if same subject, add one, else zero
    if(T0check > 0){
      dt = time[rowi] - time[prevrow];
      dtchange = continuoustime ? dt!=prevdt : 0; 
      prevdt = dt; //update previous dt store after checking for change
      //prevtime = time[rowi];
    }

    //if(dosmoother && prevrow!=0) eJAx[rowi,,] = eJAx[prevrow,,];
    
    if(T0check == 0) { // calculate initial matrices if this is first row for si
  
  rawindparams=rawpopmeans;
  
  if(si > 0 && nindvarying > 0 && intoverpop==0)  rawindparams[indvaryingindex] += rawpopcovchol * baseindparams[si];

  if(si > 0 &&  ntieffects > 0){
  if(nmissingtipreds > 0) rawindparams[tieffectindices[1:ntieffects]] += 
    TIPREDEFFECT[tieffectindices[1:ntieffects]] *  tipreds[si]\';
    
    if(nmissingtipreds==0) rawindparams[tieffectindices[1:ntieffects]] += 
    TIPREDEFFECT[tieffectindices[1:ntieffects]] *  tipredsdata[si]\';
  }

  // compute individual parameters that are not state dependent, either all (if si=0) or just update indvarying ones.
  indparams[whichequals(whenvecp[si ? 2 : 1], 0, 0)]= 
    parvectform(whichequals(whenvecp[si ? 2 : 1], 0, 0),rawindparams\', 
    0, matsetup, matvalues, si)\';
     
  if(whenmat[1, 5] >= (si ? 1 : 0)) T0MEANS = 
    mcalc(T0MEANS, indparams, state, {0}, 1, matsetup, matvalues, si); // base t0means to init
      
 // for(li in 1:nlatentpop) if(!is_nan(T0MEANS[li,1])) state[li] = T0MEANS[li,1]; //in case of t0 dependencies, may have missingness
  
  state=T0MEANS[,1]\';
    
  ',matcalcs('si',when=0:1, c(PARS=10),basemats=TRUE),' //initialise simple PARS then do complex PARS
  ',simplifystanfunction(paste0(ctm$modelmats$calcs$PARS,';\n\n ',collapse=' '),simplify),'
    
  ',matcalcs('si',when=0:1, mats$t0,basemats=TRUE),'
      
  ',simplifystanfunction(paste0(ctm$modelmats$calcs$t0,';\n\n ',collapse=' '),simplify),'
    for(li in 1:nlatentpop) if(is_nan(state[li])) state[li] = T0MEANS[li,1]; //finish updating state
    
    //init other system matrices (already done PARS, redo t0means in case of PARS dependencies...)
   ',matcalcs('si',when=0,
     matrices = c(mats$base[!mats$base %in% c(1,10)],mats$jacobian),basemats=TRUE),'
    
    if(verbose==2) print("DRIFT = ",DRIFT);
    if(verbose==2) print("indparams = ", indparams);
    
    
 if(si==0 || (sum(whenmat[8,]) + statedep[8]) > 0 ) { // this causes problems but shouldnt -- is t0var being adjusted each iteration when it shouldnt?
    // T0VAR is the model own initial covariance: what is left of a state
    // variance once the random effects of a subject are known. The
    // population covariance is built once, above, from RAWPOPVAR, and the
    // *constructed* block is added below, so the initial covariance over
    // subjects is the sum -- what a fit that does not integrate over the
    // population, and the julia Laplace route, integrate to. ctFit fixes the
    // T0VAR cells an indvarying T0MEANS makes redundant before either backend
    // runs: a floor on the diagonal and zero elsewhere, so an indvarying
    // T0MEANS covaries with a non-indvarying one only where T0VAR is fixed to
    // say so, and with an indvarying CINT through this block.
    T0cov = sdcovsqrt2cov(T0VAR,choleskymats); 

    if(intoverpop && nindvarying > 0){ //adjust cov matrix for transforms
    // The one conversion to state units, here rather than folded into
    // rawpopsd: scaling row i and column j by k_i and k_j is what the
    // carrier states need, and quad_form_diag says so in one line.
    T0cov[intoverpopindvaryingindex, intoverpopindvaryingindex] = T0cov[intoverpopindvaryingindex, intoverpopindvaryingindex] + quad_form_diag(rawpopcov, popstatescale);
    }
 }
  
// if(nt0varstationary > 0) {
//   if(si==0 || (sum(whenmat[8,]) + statedep[8] + sum(whenmat[3,]) + statedep[3] + sum(whenmat[4,]) + statedep[4]) > 0 ){
//     matrix[nlatent,nlatent] stationarycov;
//     stationarycov = ksolve(DRIFT[derrind,derrind], sdcovsqrt2cov(DIFFUSION[derrind,derrind],choleskymats),verbose);
//   for(ri in 1:nt0varstationary){ 
//     T0cov[t0varstationary[ri,1],t0varstationary[ri,2] ] =  stationarycov[t0varstationary[ri,1],t0varstationary[ri,2] ];
//   }
//   }
// }
// 
// if(nt0meansstationary > 0){
//   if(si==0 || //on either pop pars only
//     ( (sum(whenmat[3,])+sum(whenmat[7,])+statedep[3]+statedep[7]) > 0) && savesubjectmatrices ){ // or for each subject
//     
//     if(continuoustime) asymCINT[,1] =  -DRIFT[1:nlatent,1:nlatent] \\ CINT[ ,1 ];
//     if(!continuoustime) asymCINT[,1] =  add_diag(-DRIFT[1:nlatent,1:nlatent],1) \\ CINT[,1 ];
// 
//     if(si==0 || (sum(whenmat[1,]) + statedep[1]) > 0) {
//       for(ri in 1:nt0meansstationary){
//         T0MEANS[t0meansstationary[ri,1]] = 
//           asymCINT[t0meansstationary[ri,1] ];
//       }
//     }
//   }
// }

    etacov=T0cov;
    } //end T0 matrices
',
      # dynamics ----------------------------------------------------------------
      '      
if(verbose > 1) print ("below t0 row ", rowi);

    if(si==0 || (T0check>0)){ //for init or subsequent time steps when observations exist
      vector[nlatent] base;
      vector[nlatent] f0;
      vector[nlatent] affineCINT;
      real intstepi = 0;
      
      dtsmall = dt / ceil(dt / maxtimestep);
      
      while(intstepi < (dt-1e-10)){
        intstepi = intstepi + dtsmall;
        
      {
    array[1] int zeroint;
    row_vector[nlatentpop] basestate = state;
    zeroint[1] = 0;

    // baseline first, then finite diffs
    for(statei in append_array(zeroint, JAxfinite)){ // baseline (0) first
      state = basestate;
      if(statei>0)  state[statei] += Jstep;

      //initialise PARS first, and simple PARS before complex PARS
      if(statedep[10] || whenmat[10,2]) PARS=mcalc(PARS,indparams, state,{2}, 10, matsetup, matvalues, si); 
      ',simplifystanfunction(paste0(ctm$modelmats$calcs$PARS,';\n\n ',collapse=' '),simplify),'
      if(statedep[3] || whenmat[3,2]) DRIFT=mcalc(DRIFT,indparams, state,{2}, 3, matsetup, matvalues, si); 
      if(statedep[7] || whenmat[7,2]) CINT=mcalc(CINT,indparams, state,{2}, 7, matsetup, matvalues, si); 
      ',simplifystanfunction(paste0(ctm$modelmats$calcs$driftcint,';\n\n ',collapse=' '),simplify),'

      // analytic JAx only at baseline (hybrid-safe)
      if(statei==0){
        if(statedep[4] || whenmat[4,2]) DIFFUSION=mcalc(DIFFUSION,indparams, state,{2}, 4, matsetup, matvalues, si); 
        if(statedep[52] || whenmat[52,2]) JAx=mcalc(JAx,indparams, state,{2}, 52, matsetup, matvalues, si); 
        ',simplifystanfunction(paste0(ctm$modelmats$calcs$diffusion,';\n\n ',collapse=' '),simplify),'
      }

      // baseline drift/cint change
      if(statei==0) {
        base = DRIFT * state[1:nlatent]\' + CINT[,1];
        if(verbose>1) print("base = ",base,"    sjaxinit= ",JAx);
      } else {
        // overwrite FD column directly (no scratch + subtract pass)
        JAx[1:nlatent,statei] = (DRIFT * state[1:nlatent]\' + CINT[,1] - base) / Jstep;
        if(verbose>1) print("JAx ",JAx);
      }
    }

    if(verbose>1) print("JAx ",JAx);
    state = basestate;
    }
    
    {
    // Each discrete quantity is refreshed when what it is built from changes:
    // eJAx from JAx and the step, asymDIFFUSIONcov from JAx and DIFFUSIONcov,
    // discreteDIFFUSION from both. A change of DIFFUSION alone must reach the
    // last two: gated on the JAx triggers, a DIFFUSION varying over subjects
    // with a shared DRIFT kept the previous subject discrete covariance
    // wherever the first interval equalled the previous one.
    int JAxchange = si==0 || statedep[3] || statedep[7] || statedep[52] ||
      whenmat[3,2] || whenmat[7,2] || whenmat[52,2] || //if first sub or changing every state
      (T0check == 1 && (whenmat[3,5] || whenmat[7,5] || whenmat[52,5])); //or first time step of new sub with ind difs
    int DIFFUSIONchange = si==0 || statedep[4] || whenmat[4,2] || (T0check == 1 && whenmat[4,5]);

    if(DIFFUSIONchange){
      DIFFUSIONcov[derrind,derrind] = sdcovsqrt2cov(DIFFUSION[derrind,derrind],choleskymats);
      if(!continuoustime) discreteDIFFUSION=DIFFUSIONcov;
    }

    if(continuoustime){
      if(JAxchange || dtchange==1) eJAx = expmSubsets(JAx * dtsmall,JAxsubsets);
      if(JAxchange || DIFFUSIONchange) asymDIFFUSIONcov[derrind,derrind] =
        ksolve(JAx[derrind,derrind], DIFFUSIONcov[derrind,derrind],verbose);
      if(JAxchange || DIFFUSIONchange || dtchange==1) discreteDIFFUSION[derrind,derrind] =
        asymDIFFUSIONcov[derrind,derrind] -
        quad_form_sym( asymDIFFUSIONcov[derrind,derrind], eJAx[derrind,derrind]\' );
    } //end discrete drift / diffusion coef calcs based on ct
    }
          
          
    if(continuoustime){
              // Exact discrete-time transition of local affineized EKF model
      f0 = DRIFT * state[1:nlatent]\' + CINT[,1];
      affineCINT = f0 - JAx[1:nlatent,] * state\';
      discreteCINT = mdivide_left(JAx[1:nlatent,1:nlatent],
        (eJAx[1:nlatent,1:nlatent] - IIlatentpop[1:nlatent,1:nlatent]) * affineCINT);
    state[1:nlatent] = (eJAx[1:nlatent,] * state\' + discreteCINT)\'; 
    }
    if(!continuoustime) state[1:nlatent] *= DRIFT\'; 
    
    if(intoverstates==1 || dosmoother==1){
      if(continuoustime){
        etacov = quad_form_sym(makesym(etacov,verbose,1), eJAx\');
        etacov[derrind,derrind] += discreteDIFFUSION[derrind,derrind]; 
      }
      if(!continuoustime){
        etacov = quad_form_sym(makesym(etacov,verbose,1), JAx\');
        etacov[ derrind, derrind ] += DIFFUSIONcov[ derrind, derrind ]; 
      }
    }
      
    if(continuoustime && dosmoother && intstepi >= (dt-1e-10)) eJAxs[rowi,,] = expmSubsets(JAx * dt,JAxsubsets); //save approximate exponentiated jacobian for smoothing
    if(!continuoustime && dosmoother) eJAxs[rowi,,] = JAx;
    
    if(size(CINTnonzero) && !continuoustime) state[CINTnonzero]+= CINT[CINTnonzero,1]\';
    // end cint section

    } // end time step loop
  } // end non linear time update
    
    if(ntdpred > 0) {
      int nonzerotdpred = 0;
      for(tdi in 1:ntdpred) if(tdpreds[rowi,tdi] != 0.0) nonzerotdpred = 1;
      if(si==0 ||nonzerotdpred){
          
        //initialise PARS first, and simple PARS before complex PARS
        if(statedep[10] || whenmat[10,3]) PARS=mcalc(PARS,indparams, state,{3}, 10, matsetup, matvalues, si); 
        ',simplifystanfunction(paste0(ctm$modelmats$calcs$PARS,';\n\n ',collapse=' '),simplify),'
        
      
        if(statedep[9] || whenmat[9,3]) TDPREDEFFECT=mcalc(TDPREDEFFECT,indparams, state,{3}, 9, matsetup, matvalues, si); 
        if(statedep[53] || whenmat[53,3]) Jtd=mcalc(Jtd,indparams, state,{3}, 53, matsetup, matvalues, si); 

        ',simplifystanfunction(paste0(ctm$modelmats$calcs$tdpred,';\n\n ',collapse=' '),simplify),'

        state[1:nlatent] +=   (TDPREDEFFECT * tdpreds[rowi])\'; //tdpred effect only influences at observed time point','
        etacov = quad_form_sym(makesym(etacov,verbose,1),Jtd\');  //could speed up by detecting if non diagonal Jtd
      }
    }//end nonlinear tdpred

  if(si > 0 && intoverstates==0){ //unused states if intoverpop is specified, consider fixing...
    if(T0check==0) state += (cholesky_decompose(etacov) * etaupdbasestates[(1+(rowi-1)*nlatentpop):(rowi*nlatentpop)])\';
    if(T0check>0) state[derrind] +=  (cholesky_decompose(makesym(discreteDIFFUSION[derrind,derrind],verbose,1)) * 
     (etaupdbasestates[(1+(rowi-1)*nlatentpop):(nlatent+(rowi-1)*nlatentpop)])[derrind])\';
     
   // if(T0check==0) llrow[rowi]+= multi_normal_cholesky_lpdf(
  //     etaupdbasestates[(1+(rowi-1)*nlatent):(rowi*nlatent)] | rep_vector(0,nlatent), etacov);
  //  if(T0check>0) llrow[rowi]+= multi_normal_lpdf(
  //     etaupdbasestates[(1+(rowi-1)*nlatent):(rowi*nlatent)] | rep_vector(0,nlatent), discreteDIFFUSION);
  //  state+=etaupdbasestates[(1+(rowi-1)*nlatent):(rowi*nlatent)];
  }

if(verbose > 1){
  print("etaprior = ", state);
  print("etapriorcov = ", etacov);
}

',if(!ppchecking) 'if(dosmoother){
  etacovb[1,rowi] = etacov; 
  etab[1,rowi] = state\';
}',
  # measurement -------------------------------------------------------------
  '
//measurement update
if(verbose > 1) print("a");
  if(si == 0 || nobs_y[rowi] > 0 || dosmoother){ //measurement init
if(verbose > 1) print("b");
    array[1] int zeroint;
    row_vector[nlatentpop] basestate = state; //needed because we modify state in each finite difference
    vector[nmanifest] sy0; //baseline predicted means (only o used)
    zeroint[1] = 0;

    // baseline first, then finite diffs
    for(statei in append_array(zeroint, Jyfinite)){ //baseline (0) first
      state = basestate; //reset state
      if(statei>0 && (dosmoother + intoverstates) > 0)  state[statei] += Jstep; //if doing finite difference, add step to statei

      //initialise PARS first, and simple PARS before complex PARS
      if(statedep[10] || whenmat[10,4]) PARS=mcalc(PARS,indparams, state,{4}, 10, matsetup, matvalues, si); 
      ',simplifystanfunction(paste0(ctm$modelmats$calcs$PARS,';\n\n ',collapse=' '),simplify),'
      if(statedep[2] || whenmat[2,4]) LAMBDA=mcalc(LAMBDA,indparams, state,{4}, 2, matsetup, matvalues, si); 
      if(statedep[6] || whenmat[6,4]) MANIFESTMEANS=mcalc(MANIFESTMEANS,indparams, state,{4}, 6, matsetup, matvalues, si); 
      ',simplifystanfunction(paste0(ctm$modelmats$calcs$measurementMean,';\n\n ',collapse=' '),simplify),'

      // some matrices only needed at baseline (hybrid-safe)
      if(statei==0){
      if(statedep[5] || whenmat[5,4]) MANIFESTVAR=mcalc(MANIFESTVAR,indparams, state,{4}, 5, matsetup, matvalues, si);
      if(statedep[54] || whenmat[54,4]) Jy=mcalc(Jy,indparams, state,{4}, 54, matsetup, matvalues, si); 
      ',simplifystanfunction(paste0(ctm$modelmats$calcs$measurementCov,';\n\n ',collapse=' '),simplify),'
      }
    
      syprior[o] =  LAMBDA[o] * state[1:nlatent]\' + MANIFESTMEANS[o,1]; //compute new change
      if(statei==0) sypred=syprior;//store expected value for predictor in case of binary or ordinal transform
      if(size(o1)) { //a named copy: StanHeaders 2.39 wraps a temporary argument in a Holder, which Eigen 5 cannot assign under AVX
        vector[size(o1)] syprior1 = syprior[o1];
        syprior[o1] = inv_logit(syprior1);
      }

      // baseline store; FD overwrite columns directly
      if(statei==0) sy0[o] = syprior[o];
      if(statei > 0) Jy[o,statei] = (syprior[o] - sy0[o]) / Jstep;
      
    } //end finite difference and initialization loop
  } //end measurement init
      
  if(si==0 || whenmat[5,5] || whenmat[5,4] || statedep[5]) MANIFESTcov = sdcovsqrt2cov(MANIFESTVAR,choleskymats);

 
  if(si > 0 && (nobs_y[rowi] > 0 || dosmoother)){   //if not just inits...
    if(intoverstates==1 || dosmoother==1) { //classic kalman
      ycov[o,o] = quad_form_sym(makesym(etacov,verbose,1), Jy[o,]\')+ MANIFESTcov[o,o]; // add measurement error; 
      for(mi in 1:nmanifest){ 
        if(manifesttype[mi]==1 && (Y[rowi,mi] != 99999  || dosmoother==1)) ycov[mi,mi] += (1-syprior[mi]) .* (syprior[mi]);
      }
    } //problems in this loop when generating data, because data are not yet generated!
        
    if(intoverstates==0 && ncont_y[rowi] > 0) ypriorcov_sqrt[o,o] = cholesky_decompose(makesym(MANIFESTcov[o,o],verbose,1));
     
'    
  ,if(ppchecking) paste0('
  {
  int skipupd = 0;
        for(vi in 1:nobs_y[rowi]){
            if(abs(syprior[od[vi]]) > 1e10 || is_nan(syprior[od[vi]]) || is_inf(syprior[od[vi]])) {
              skipupd = 1; 
              syprior[od[vi]] =99999;
  if(verbose > 1) print("pp syprior problem! row ", rowi);
            }
          }
        if(skipupd==0){ 
          if(ncont_y[rowi] > 0){
            ypriorcov_sqrt[o0d,o0d]=cholesky_decompose(makesym(ycov[o0d, o0d],verbose,1)); 
            Ygen[ rowi, o0d] = syprior[o0d] + ypriorcov_sqrt[o0d,o0d] * Ygenbase[rowi,o0d];
          }
          if(nbinary_y[rowi] > 0) for(obsi in 1:size(o1d)) Ygen[rowi, o1d[obsi]] = (syprior[o1d[obsi]] > Ygenbase[rowi,o1d[obsi]]) ? 1 : 0; 
          for(vi in 1:nobs_y[rowi]) if(is_nan(Ygen[rowi,od[vi]])) {
            Ygen[rowi,od[vi]] = 99999;
            print("pp ygen problem! row ", rowi);
          }
        err[od] = Ygen[rowi,od] - syprior[od]; // prediction error
        }
}
      '), 
  
  if(!ppchecking) 'err[od] = Y[rowi,od] - syprior[od]; // prediction error','
    
    if(intoverstates==1 && size(od) > 0) {
       if(verbose > 1) print("before K rowi =",rowi, "  si =", si, "  state =",state, "  etacov ",etacov,
        " indparams = ", indparams,
          "  syprior[o] =",syprior[o],"  ycov[o,o] ",ycov[o,o], 
          "  PARS = ", PARS, 
          "  DRIFT =", DRIFT, " DIFFUSION =", DIFFUSION, 
          " CINT =", CINT, "  discreteCINT = ", discreteCINT, "MANIFESTVAR = ",MANIFESTVAR,"  MANIFESTcov ", (MANIFESTcov), "  MANIFESTMEANS ", MANIFESTMEANS, 
          "  T0cov", T0cov,  " T0MEANS ", T0MEANS, "LAMBDA = ", LAMBDA, "  Jy = ",Jy,
          " eJAx[1:nlatent,1:nlatent] = ", eJAx[1:nlatent,1:nlatent], "  discreteDIFFUSION ", discreteDIFFUSION, "  asymDIFFUSIONcov ", asymDIFFUSIONcov, 
          " DIFFUSIONcov = ", DIFFUSIONcov,
          " eJAx = ", eJAx,
          "  rawpopsd ", rawpopsd,  "  rawpopsdbase ", rawpopsdbase, "  rawpopmeans ", rawpopmeans );
       
      K[,od] = mdivide_right_spd(etacov * Jy[od,]\', makesym(ycov[od,od],verbose,1)); // * multiply_lower_tri_self_transpose(ycovi\');// ycov[od,od]; 
      etacov += -K[,od] * Jy[od,] * etacov; //cov update
      state +=  (K[,od] * err[od])\'; //state update
    }
    
    if(dosmoother==1) { //these could be improved by recomputing all state dependent pars, error covariances etc. at each step
      yb[1,rowi,] = syprior[o];
      etab[2,rowi,] = state\';
      ycovb[1,rowi,,] = ycov;
      etacovb[2,rowi,,] = etacov;
      ycovb[2,rowi,,] = quad_form_sym(makesym(etacov,verbose,1), Jy\') + MANIFESTcov;
      yb[2,rowi,o] = MANIFESTMEANS[o,1] + LAMBDA[o,] * state[1:nlatent]\';
      for(manifesti in 1:nmanifest){ // compute new expectations for binary and ordinal variables, but just use predicted covariance
        if(manifesttype[manifesti]==1) yb[2,rowi,manifesti] = inv_logit( yb[2,rowi,manifesti] );
      }
      Jys[rowi,,] = Jy; // approximate smoothed jacobian with predicted jacobian
    }
    if(verbose > 1) print(" After K rowi =",rowi, "  si =", si, "  state =",state,"  etacov ",etacov,"  K[,o] ",K[,o]);
      
//likelihood stuff
    if(nbinary_y[rowi] > 0) llrow[rowi] += sum(log(1e-10+',ifelse(gendata,'Ygen','Y'),'[rowi,o1d] .* (syprior[o1d]) + (1-',ifelse(gendata,'Ygen','Y'),'[rowi,o1d]) .* (1-syprior[o1d]))); 
      
   if(size(o0d) > 0 && (llsinglerow==0 || llsinglerow == rowi)){
    if(intoverstates==1) ypriorcov_sqrt[o0d,o0d]=cholesky_decompose(ycov[o0d,o0d]); //removed makesym
     llrow[rowi] +=  multi_normal_cholesky_lpdf(',ifelse(gendata,'Ygen','Y'),'[rowi,o0d] | syprior[o0d], ypriorcov_sqrt[o0d,o0d]);
     //errtrans[counter:(counter + ncont_y[rowi]-1)] = 
       //mdivide_left_tri_low(ypriorcov_sqrt[o0d,o0d], err[o0d]); //transform pred errors to standard normal dist and collect
     //ll+= -sum(log(diagonal(ypriorcov_sqrt[o0d,o0d]))); //account for transformation of scale in loglik
     //counter += ncont_y[rowi];
    }
    if(verbose > 1) print(llrow[rowi]);
      
    }//end si > 0 nobs > 0 section
    
  ','     // store system matrices
       
    if(si==0 || //on either pop pars only
      (  (sum(whenmat[3,])+sum(whenmat[7,])+statedep[3]+statedep[7]) > 0 && savesubjectmatrices) ){ // or for each subject
      if(continuoustime==1) asymCINT[,1] =  -DRIFT[1:nlatent,1:nlatent] \\ CINT[ ,1 ];
      if(continuoustime==0) asymCINT[,1] =  add_diag(-DRIFT[1:nlatent,1:nlatent],1) \\ CINT[,1 ];
    }

  
  if(!continuoustime){
    if(si==0 || //on either pop pars only
    (  (sum(whenmat[3,])+sum(whenmat[4,])+statedep[3]+statedep[4]) > 0 && savesubjectmatrices) ){ // or for each subject
  
      { //named before negating, as for the binary transform in the filter
        matrix[ndiffusion*ndiffusion, ndiffusion*ndiffusion] JAxkron = sqkron_prod(JAx[ derrind, derrind ], JAx[ derrind, derrind ]);
        asymDIFFUSIONcov[ derrind, derrind ] =
          to_matrix( (add_diag( -JAxkron,1)) \\
            to_vector(DIFFUSIONcov[ derrind, derrind ]), ndiffusion, ndiffusion);
      }
    }
  }', '
      
    
  if(si == 0){
',paste0(collectsubmats(popmats=TRUE),collapse=' '),'
  }

  
  ',if(!ppchecking) paste0('if(si > 0 && dosmoother && (rowi==ndatapoints || subject[rowi+1] != subject[rowi])){ //at subjects last datapoint, smooth
    int sri = rowi;
    while(sri>0 && subject[sri]==si){
      if(sri==rowi) {
        etab[3,sri]=etab[2,sri];
        yb[3,sri]=yb[2,sri];
        etacovb[3,sri]=etacovb[2,sri];
        ycovb[3,sri]=ycovb[2,sri];
      } else{
        matrix[nlatentpop,nlatentpop] smoother;
        smoother = etacovb[2,sri] * eJAxs[sri+1,,]\' / makesym(etacovb[1,sri+1],verbose,1);
        etab[3,sri,]= etab[2,sri,] + smoother * (etab[3,sri+1,] - etab[1,sri+1,]);
        etacovb[3,sri]= etacovb[2,sri] + smoother * ( etacovb[3,sri+1] - etacovb[1,sri+1]) * smoother\';
        yb[3,sri,] = yb[2,sri,] + Jys[sri,,] * (etab[3,sri,] - etab[2,sri,]);
        ycovb[3,sri] = ycovb[2,sri] + Jys[sri,,] * (etacovb[3,sri] - etacovb[2,sri]) * Jys[sri,,]\';
      }
      state=etab[3,sri,]\'; //update for t0means saving
      sri += -1;
      while(sri > 0 && dokalmanrows[sri]==0) sri+= -1; //skip rows if requested

      if(savesubjectmatrices && //if getting subj matrices and 
        (sri ? subject[sri] != subject[sri+1] : 1)){ //no more rows, or change of subject
     ',paste0(collectsubmats(popmats=FALSE),collapse=' '),'
     if(sum(whenmat[1,1:5]) > 0 || statedep[1]) subj_T0MEANS[si,,1] = state\'; //t0means updated, other pars as per final time point
        }
      
    }
  } //end smoother

  '),'
 } // end si loop (includes sub 0)
  
  prevrow = rowx; //update previous row marker only after doing necessary calcs
}//end active rowi

if(savescores){
  ya=yb;
  ycova=ycovb;
  etaa=etab;
  etacova=etacovb;
}
ll+=sum(llrow);','

')
    
    return(out)
  }

matcalcs <- function(subjectid,when, matrices, basemats){
  paste0(sapply(matrices, function(x){
    mn=names(matrices[matrices == x])
    whena=paste0('{',paste0(when,collapse=','),'}')
    whenax=when
    whenax[whenax==0] <- 5
    whenax=paste0('{',paste0(whenax,collapse=','),'}') #remove 0 
    out = paste0(
      'if(',
      ifelse(basemats,'si==0 || ',''),
      paste0('sum(whenmat[',x,',',whenax,']) > 0 )'),
      paste0(mn,'=mcalc(',mn,',indparams, state,',whena,', ',x,', matsetup, matvalues, ',subjectid,'); \n') )
  }),collapse='')
}


subjectparaminit<- function(popmats=FALSE,smats=TRUE,matrices=c(mats$base,31, 32, 33, 21,22)){
  if(smats && popmats) stop('smats and popmats cannot both be TRUE!')
  ma <- .ctMatricesList()$all
  out<-''
  for(mn in matrices){ #removed if(smats) 's',
    m=names(ma)[ma %in% mn]
    out <- paste0(out, 
      if(!smats && !popmats) paste0('array[ (savesubjectmatrices && (sum(whenmat[',mn,',1:5]) || statedep[',mn,'])) ? nsubjects : 0]'),'
      matrix[matrixdims[',mn,', 1], matrixdims[',mn,', 2] ] ',
      if(popmats) 'pop_',
      if(!smats && !popmats) paste0('subj_'),
      m,
      ';')
  }
  
  return(out)
}

collectsubmats <- function(popmats=FALSE,matrices=c(mats$base,31, 32,33,21,22)){ #'DIFFUSIONcov','MANIFESTcov','asymDIFFUSIONcov','asymCINT'
  ma <- .ctMatricesList()$all
  out<-''
  for(mn in matrices){
    m=names(ma)[ma %in% mn]
    if(!popmats) out <- paste0(out, '
    if(sum(whenmat[',mn,',1:5]) > 0 || statedep[',mn,']) subj_',m,'[si] = ',m,';')
    
    if(popmats) out <- paste0(out, 'pop_',m,' = ',m,'; ')
  }
  return(out)
}



# functions ---------------------------------------------------------------


writemodel<-function(){
  paste0('
functions{
  
  array[] int vecequals(array[] int a, int test, int comparison){ //do indices of a match test condition?
      array[size(a)] int check;
    for(i in 1:size(check)) check[i] = comparison ? (test==a[i]) : (test!=a[i]);
    return(check);
  }
  
  // Function: whichequals
  // Parameters:
  //   - b: an array of integers
  //   - test: an integer value representing the test condition
  //   - comparison: an integer value representing the type of comparison (0 for !=, 1 for ==)
  // Returns:
  //   - An array of integers representing the indices of elements in b that match the test condition.
  // Description:
  //   - Returns the indices of elements in array b that match the given test condition.
  array[] int whichequals(array[] int b, int test, int comparison){  //return array of indices of b matching test condition
    array[size(b)] int check = vecequals(b,test,comparison);
    array[sum(check)] int which;
    int counter = 1;
    if(size(b) > 0){
      for(i in 1:size(b)){
        if(check[i] == 1){
          which[counter] = i;
          counter += 1;
        }
      }
    }
    return(which);
  }

  matrix sqkron_prod(matrix mata, matrix matb){
    int d=rows(mata);
    matrix[d*d,d*d] out;
    for (k in 1:d){
      for (l in 1:d){
        for (i in 1:d){
          for (j in 1:d){
            out[ d*(i-1)+k, d*(j-1)+l ] = mata[i, j] * matb[k, l];
          }
        }
      }
    }
    return out;
  }
  
  
  matrix ksolve(matrix A, matrix Q, int verbose){
    int d= rows(A);
    int d2= (d*d-d)%/%2;
    matrix[d+d2,d+d2] O;
    vector[d+d2] triQ;
    matrix[d,d] AQ;
    int z=0; //z is row of output
    for(j in 1:d){//for column reference of solution vector
      for(i in 1:j){ //and row reference...
        if(j >= i){ //if i and j denote a covariance parameter (from upper tri)
          int y=0; //start new output row
          z+=1; //shift current output row down
          
          for(ci in 1:d){//for columns and
            for(ri in 1:d){ //rows of solution
              if(ci >= ri){ //when in upper tri (inc diag)
                y+=1; //move to next column of output
                
                if(i==j){ //if output row is for a diagonal element
                  if(ri==i) O[z,y] = 2*A[ri,ci];
                  if(ci==i) O[z,y] = 2*A[ci,ri];
                }
                
                if(i!=j){ //if output row is not for a diagonal element
                  if(y==z) O[z,y] = A[ri,ri] + A[ci,ci]; //if column of output matches row of output, sum both A diags
                  if(y!=z){ //otherwise...
                    // if solution element we refer to is related to output row...
                    if(ci==ri){ //if solution element is a variance
                      if(ci==i) O[z,y] = A[j,ci]; //if variance of solution corresponds to row of our output
                      if(ci==j) O[z,y] = A[i,ci]; //if variance of solution corresponds to col of our output
                    }
                    if(ci!=ri && (ri==i||ri==j||ci==i||ci==j)){//if solution element is a related covariance
                      //for row 1,2 / 2,1 of output, if solution row ri 1 (match) and column ci 3, we need A[2,3]
                      if(ri==i) O[z,y] = A[j,ci];
                      if(ri==j) O[z,y] = A[i,ci];
                      if(ci==i) O[z,y] = A[j,ri];
                      if(ci==j) O[z,y] = A[i,ri];
                    }
                  }
                }
                if(is_nan(O[z,y])) O[z,y]=0;
              }
            }
          }
        }
      }
    }
    
    z=0; //get upper tri of Q
    for(j in 1:d){
      for(i in 1:j){
        z+=1;
        triQ[z] = Q[i,j];
      }
    }
    triQ=-O \\ triQ; //get upper tri of asymQ
    
    z=0; // put upper tri of asymQ into matrix
    for(j in 1:d){
      for(i in 1:j){
        z+=1;
        AQ[i,j] = triQ[z];
        if(i!=j) AQ[j,i] = triQ[z];
      }
    }
    return AQ;
  }
  
  matrix constraincorsqrt(matrix rawcor) {
    int d = rows(rawcor);
    matrix[d, d] mcholcor = rep_matrix(0, d, d);
    mcholcor[1, 1] = 1;
    if (d > 1) {
      for (coli in 1:d) {
        for (rowi in coli:d) {
          if (coli == 1 && rowi > 1) mcholcor[rowi, coli] = rawcor[rowi, coli];
          if (coli > 1) {
            if (rowi == coli) mcholcor[rowi, coli] = prod(sqrt(1 - rawcor[rowi, 1:(coli - 1)]^2));
            if (rowi > coli) mcholcor[rowi, coli] = rawcor[rowi, coli] * prod(sqrt(1 - rawcor[rowi, 1:(coli - 1)]^2));
          }
        }
      }
    }
    return mcholcor;
  }
  
  matrix constraincorsqrt1(matrix mat){ //converts from unconstrained lower tri matrix to cor
    int d=rows(mat);
    matrix[d,d] o;
    vector[d] ss = rep_vector(0,d);
    vector[d] s = rep_vector(0,d);
    real r;
    real r3;
    real r4;
    real r1;
    // The (-1, 1) map that used to sit on the off-diagonal parameter lives
    // here now, so one model structure works under any covmattransform: this
    // one bounds its own coordinate, z reads the same cell as an unbounded
    // Fisher z, and cholesky as a factor entry. Same expression as the
    // parameter table applied, so the composite is unchanged.
    matrix[d,d] matsq = mat;
    for(coli in 1:d){
      for(rowi in 1:d){
        if(rowi != coli) matsq[rowi,coli] = inv_logit(mat[rowi,coli])*2-1;
      }
    }
    
    for(i in 1:d){
      for(j in 1:d){
        if(j > i) {
          ss[i] +=square(matsq[j,i]);
          s[i] +=matsq[j,i];
        }
        if(j < i){
          ss[i] += square(matsq[i,j]);
          s[i] += matsq[i,j];
        }
      }
      s[i] += 1e-5;
      ss[i] += 1e-5;
    }
    
    
    for(i in 1:d){
      o[i,i]=0;
      r1=sqrt(ss[i]);
      r3=(abs(s[i]))/(r1)-1;
      r4=sqrt(log1p_exp(2*(abs(s[i])-s[i]-1)-4));
      r=(r4*((r3))+1)*r4+1;
      r=(sqrt(ss[i]+r));
      for(j in 1:d){
        if(j > i)  o[i,j]=matsq[j,i]/r;
        if(j < i) o[i,j] = matsq[i,j] /r;
      }
      o[i,i]=sqrt(1-sum(square(o[i,]))+1e-5);
    }
    
    return o;
  }

  // covmattransform z: the diagonal is a standard deviation as usual, and the
  // lower triangle holds the Fisher z of the correlation -- for a lone pair the
  // correlation is exactly tanh(mat[i,j]). Unlike constraincorsqrt1 this is
  // onto the space of correlation matrices, permutation equivariant (so a
  // parameter shared across cells means equal correlations), and unbounded.
  matrix sdcovexpm2cov(matrix mat){
    int d = rows(mat);
    matrix[d,d] A = rep_matrix(0.0, d, d);
    matrix[d,d] Y;
    matrix[d,d] out;
    vector[d] g;
    for(coli in 1:d){
      for(rowi in 1:d){
        if(rowi > coli){
          A[rowi,coli] = mat[rowi,coli];
          A[coli,rowi] = mat[rowi,coli];
        }
      }
    }
    // Shift the diagonal by an upper bound on the largest eigenvalue before
    // exponentiating, so no entry of Y exceeds one. Exact, not a tolerance:
    // the normalisation below divides by sqrt(Y[i,i]*Y[j,j]) and
    // exp(A - c*I) = exp(-c)*exp(A), so the common factor cancels. Without it
    // an unbounded coordinate -- which is what this cell now carries -- can
    // overflow matrix_exp and turn the matrix into NaN. The row-sum norm
    // bounds the spectral radius of a symmetric matrix and costs one pass.
    {
      real shift = 0;
      for(rowi in 1:d){
        real rowsum = 0;
        for(coli in 1:d) rowsum += abs(A[rowi,coli]);
        if(rowsum > shift) shift = rowsum;
      }
      for(rowi in 1:d) A[rowi,rowi] -= shift;
    }
    Y = matrix_exp(A);
    for(i in 1:d) g[i] = mat[i,i] / sqrt(Y[i,i]);
    for(coli in 1:d){
      for(rowi in 1:d){
        out[rowi,coli] = rowi==coli ? square(mat[rowi,rowi]) : g[rowi]*g[coli]*Y[rowi,coli];
      }
    }
    return(out);
  }

  matrix sdcovsqrt2cov(matrix mat, int choleskymats){ //covariance from cholesky or unconstrained cor sq root
    if(rows(mat) == 0) return(mat);
    else {
      if(choleskymats == 2) return(sdcovexpm2cov(mat));
      if(choleskymats< 1) return(tcrossprod(diag_pre_multiply(diagonal(mat),constraincorsqrt1(mat))));
      else return(tcrossprod(mat));
    }
  }
  
  matrix makesym(matrix mat, int verbose, int pd){
    matrix[rows(mat),cols(mat)] out;
    for(coli in 1:cols(mat)){
      //  if(pd ==1 && mat[coli,coli] < 1e-5){
        //   out[coli,coli] = 1e-5;// 
          // } else 
            out[coli,coli] = mat[coli,coli] + 1e-10; 
          for(rowi in 1:rows(mat)){
            if(rowi > coli) {
              out[rowi,coli] = mat[rowi,coli];
              out[coli,rowi] = mat[rowi,coli];
            }
            
          }
    }
    return out;
  }
 
  real tform(real parin, int transform, data real scale, data real meanscale, data real shift, data real innershift){
    real param=parin;
    ',gsub('offset','shift',gsub('multiplier','scale',tformshapes(stan=TRUE))),
    if(length(extratforms) > 0) paste0(extratforms,collapse=" \n"),'
    return param;
  }
  
  // `when == 100` is deliberately NOT accepted here, and that is a fix
  // rather than an omission. 100 is a wildcard meaning "materialise at every
  // when", added in 0a0298ca while this function was polymorphic: it was
  // called once with when = 0 on the parameter vector and five times with
  // when in 1..4 on the *state* vector, and on a state call ms[,3] is a state
  // index, so the wildcard was right. Those state calls moved to mcalc, which
  // branches on `when` and reads the column both ways correctly. What was left
  // here was a wildcard letting a state index answer a parameter lookup.
  //
  // It stayed harmless until db16c43b added the `done` early exit the next
  // day. PARS rows are sorted to the front of matsetup, so first match wins
  // now gives a carrier row the chance to answer for whichever real parameter
  // shares its number, and that parameter loses its own transform: a drift
  // diagonal its negative definiteness, a diffusion diagonal its positivity
  // and its variance floor.
  //
  // Nothing is left unassigned by the removal, because every parameter number
  // that can be requested has its own when == 0 row.
  // NOTE: no apostrophes below or above -- this program is written from a
  // single-quoted R string in R/ctModelWriter.R.
  row_vector parvectform(array[] int which, row_vector rawpar, int when, array[,] int ms, data array[,] real mval, int subi){
    row_vector[size(which)] parout;
    if(size(which)){
      for(whichout in 1:size(which)){
        int done=0; //only want to tform once, may be copies
        for(ri in 1:size(ms)){ //for each row of matrix setup
          if(!done){
            if(ms[ri,8]==when && ms[ri,3] == which[whichout]){ //if correct when and free parameter //,not a copyrow,&& ms[ri,9] < 1
              if(subi ==0 ||  //if population parameter
                (ms[ri,3] > 0 && (ms[ri,5] > 0 || ms[ri,6] > 0 || ms[ri,8] > 0)) //or there is individual variation
              ){ //otherwise repeated values
                
                parout[whichout] = tform(rawpar[ms[ri,3] ], // was: whichequals(outwhen, ms[ri,3],1)[1], which outwhen refers to correct par
                  ms[ri,4], mval[ri,2], mval[ri,3], mval[ri,4], mval[ri,6] ); 
              }
              done=1;
            }
          }
        }
      }
    }
    return parout;
  }
  
  
  matrix mcalc(matrix matin, vector tfpars, row_vector states, array[] int when, int m, array[,] int ms, data array[,] real mval, int subi){
    matrix[rows(matin),cols(matin)] matout;
    int changeMade=0;

    for(ri in 1:size(ms)){ //for each row of matrix setup
      if(m==ms[ri,7] && ( //if correct matrix
        subi ==0 ||  //and need to compute population parameter
        ((ms[ri,3] > 0 || ms[ri,10] > 0) && (ms[ri,5] > 0 || ms[ri,6] > 0 || ms[ri,8] > 0)) //or there is individual variation -- a state reference (col 10) needs this same per-subject recomputation, not only a parameter reference (col 3)
      )){
        int whenyes = (ms[ri,8]==100); //if PARS matrix then need to compute at each kalman step, could improve
        int wi=0;
        while(whenyes==0 && wi < size(when)){
          wi+=1;
          whenyes+= (when[wi]==ms[ri,8]); //does the parameter in this row of ms need to be computed now?
        }
        if(whenyes){ // if correct matrix and when
          changeMade=1;
          if(ms[ri,3] > 0 && ms[ri,8]==0)  matout[ms[ri,1], ms[ri,2] ] = tfpars[ms[ri,3]]; //should be already tformed
          if(ms[ri,10] > 0 && ms[ri,8]>0)  matout[ms[ri,1], ms[ri,2] ] =   //if references a state (col 10), not a parameter
          tform(states[ms[ri,10] ], ms[ri,4], mval[ri,2], mval[ri,3], mval[ri,4], mval[ri,6] );
          if(ms[ri,3] < 1 && ms[ri,10] < 1) matout[ms[ri,1], ms[ri,2] ] = mval[ri, 1]; //fixed value: neither a parameter nor a state reference
        }
      }
    }
    if(changeMade){
      for(ri in 1:rows(matin)){ //fill holes with unchanged input matrix
        for(ci in 1:cols(matin)){
          if(is_nan(matout[ri,ci]) && !is_nan(matin[ri,ci])) matout[ri,ci] = matin[ri,ci];
        }
      }
      return(matout);
    } else return(matin);
  }
  
  matrix expmSubsets(matrix m, array[,] int subsets){
    int nr = rows(m);
    matrix[nr,nr] e = rep_matrix(0,nr,nr);
    for(si in 1:size(subsets)){
      int n=0;
      for(j in 1:nr) n+= subsets[si,j]!=0;
      if(n > 1){
        e[subsets[si,1:n],subsets[si,1:n] ] = matrix_exp(m[subsets[si,1:n],subsets[si,1:n]]);
      } else e[subsets[si,1],subsets[si,1] ] = exp(m[subsets[si,1],subsets[si,1]]);
    }
    return e;
  }
  
}',
    
    # data --------------------------------------------------------------------
    
    '    
data {
  int<lower=0> ndatapoints;
  int<lower=1> nmanifest;
  int<lower=1> nlatent;
  int nlatentpop;
  int nsubjects;
  int<lower=0> ntipred; // number of time independent covariates
  int<lower=0> ntdpred; // number of time dependent covariates
  matrix[ntipred ? nsubjects : 0, ntipred ? ntipred : 0] tipredsdata;
  int nmissingtipreds;
  int ntipredeffects;
  real<lower=0> tipredsimputedscale;
  real<lower=0> tipredeffectscale;
  
  array[ndatapoints] vector[nmanifest] Y;
  int priors;
  array[ndatapoints] vector[ntdpred] tdpreds;
  
  real maxtimestep;
  array[ndatapoints] real time;
  array[ndatapoints] int subject;
  int<lower=0> nparams;
  int continuoustime; // logical indicating whether to incorporate timing information
  int nindvarying; // number of subject level parameters that are varying across subjects
  int nindvaryingoffdiagonals; //number of off diagonal parameters needed for popcov matrix
  vector[nindvarying] sdscale;
  real rawpopcovscale;
  array[nindvarying] int indvaryingindex;
  array[nparams-nindvarying] int notindvaryingindex;
  
  //  int nt0varstationary;
  //  int nt0meansstationary;
  //  int t0varstationary [nt0varstationary, 2];
  //  int t0meansstationary [nt0meansstationary, 2];
  
  array[ndatapoints] int nobs_y;  // number of observed variables per observation
  array[ndatapoints, nmanifest] int whichobs_y; // index of which variables are observed per observation
  int ndiffusion; //number of latents involved in system noise calcs
  array[ndiffusion] int derrind; //index of which latent variables are involved in system noise calculations
  
  array[nmanifest] int manifesttype;
  array[ndatapoints] int nbinary_y;  // number of observed binary variables per observation
  array[ndatapoints, nmanifest] int whichbinary_y; // index of which variables are observed and binary per observation
  array[ndatapoints] int ncont_y;  // number of observed continuous variables per observation
  array[ndatapoints, nmanifest] int whichcont_y; // index of which variables are observed and continuous per observation
 
  int intoverpop;
  array[',max(mats$all),'] int statedep;
  int choleskymats;
  int intoverstates;
  int verbose; //level of printing during model fit
  array[nparams, ntipred] int TIPREDEFFECTsetup;
  int nrowmatsetup;
  array[nrowmatsetup,10] int matsetup; //col 10 is stateref: the state index for a cell that materialises from a state rather than a parameter
  array[nrowmatsetup,6] real matvalues;
  array[',max(mats$all),',5] int whenmat;
  array[2,nparams]int whenvecp;
  array[6,nlatentpop]int whenvecs;
  array[',max(mats$all),',2] int matrixdims;
  int savescores;
  int savesubjectmatrices;
  int dokalman;
  array[ndatapoints] int dokalmanrows;
  int nsubsets;
  real Jstep;
  real priormod;
  array[intoverpop ? nindvarying : 0] int intoverpopindvaryingindex;
  int nJAxfinite;
  array[nJAxfinite] int JAxfinite;
  int nJyfinite;
  array[nJyfinite] int Jyfinite;
  int taylorheun;
  int popcovn;
  int llsinglerow;
  array[nparams] int laplaceprior;
  int laplaceprioronly;
  int laplacetipreds;
  int CINTnonzerosize;
  array[CINTnonzerosize] int CINTnonzero;
  
  int nDRIFTsubsets;
  int nJAxsubsets;
  array[nDRIFTsubsets,nlatent] int DRIFTsubsets;
  array[nJAxsubsets,nlatentpop] int JAxsubsets;
}
',

# transformed data --------------------------------------------------------

'
transformed data{
  matrix[nlatent+nindvarying,nlatent+nindvarying] IIlatentpop = diag_matrix(rep_vector(1,nlatent+nindvarying));
  vector[nlatentpop-nlatent] nlpzerovec = rep_vector(0,nlatentpop-nlatent);
  vector[nlatent+1] nlplusonezerovec = rep_vector(0,nlatent+1);
  array[nparams] int tieffectindices=rep_array(0,nparams);
  int ntieffects = 0;
  int dosmoother = savescores || savesubjectmatrices;
  
  if(ntipred >0){
    for(pi in 1:nparams){
      if(sum(TIPREDEFFECTsetup[pi,]) > .5){
        ntieffects+=1;
        tieffectindices[ntieffects] = pi;
      }
    }
  }
  
}
',

# parameters --------------------------------------------------------------

'
parameters{
  vector[nparams] rawpopmeans; // population level means 
  vector',if(!is.na(ctm$rawpopsdbaselowerbound)) paste0('<lower=',ctm$rawpopsdbaselowerbound[1],'>'),'[nindvarying] rawpopsdbase; //population level std dev
  vector[nindvaryingoffdiagonals] sqrtpcov; // unconstrained basis of correlation parameters
  array [intoverpop ? 0 : nsubjects]vector[intoverpop ? 0 : nindvarying] baseindparams; //vector of subject level deviations, on the raw scale
  vector[ntipredeffects] tipredeffectparams; // effects of time independent covariates
  vector[nmissingtipreds] tipredsimputed;
  
  ',if(!gendata) 'vector[intoverstates ? 0 : nlatentpop*ndatapoints] etaupdbasestates; //sampled latent states posterior','
  vector[(nsubsets > 1) ? 1 : 0] subsetpar;
}
',

# transformed parameters --------------------------------------------------

'
transformed parameters{
  vector[nindvarying] rawpopsd; //population level std dev
  // The state-unit conversion for each carrier, applied once where the
  // population block is written into T0cov. One for an appended
  // carrier, whose T0MEANS uses the identity transform so the
  // consuming cell does the scaling; the cell multiplier*meanscale
  // for an individually varying T0MEANS, whose carrier is the model
  // latent itself and so must hold its covariance in the units of
  // that latent. NOT folded into rawpopsd: that would make a vector called
  // raw mean state units for some of its entries.
  vector[nindvarying] popstatescale = rep_vector(1.0, nindvarying);
  matrix[nindvarying, nindvarying] rawpopcovbase;
  matrix[nindvarying, nindvarying] rawpopcov;
  matrix[nindvarying, nindvarying] rawpopcovchol;
  matrix[nindvarying, nindvarying] rawpopcorr;
  real subset = (nsubsets > 1) ? subsetpar[1] : 1.0;
  real firstsub = round(nsubjects*1.0/nsubsets*(subset-1)+1);
  real lastsub = round(nsubjects*1.0/nsubsets*(subset));
  ',if(!gendata) 'real ll = 0;
',if(!gendata) paste0('
  vector[dokalman ? ndatapoints : 1] llrow = rep_vector(0,dokalman ? ndatapoints : 1);
  array[3,savescores ? ndatapoints : 0] matrix[nlatentpop,nlatentpop] etacova;
  array[3,savescores ? ndatapoints : 0] matrix[nmanifest,nmanifest] ycova;
  array[3,savescores ? ndatapoints : 0] vector[nlatentpop] etaa;
  array[3,savescores ? ndatapoints : 0] vector[nmanifest] ya;
  array[',ifelse(is.null(ctm$modelmats$calcs$calcNames),0,'ndatapoints'),'] vector[',ifelse(is.null(ctm$modelmats$calcs$calcNames),0,length(ctm$modelmats$calcs$calcNames)),'] calcs;
  ',subjectparaminit(pop=TRUE,smats=FALSE),
  subjectparaminit(pop=FALSE,smats=FALSE),
  collapse=''),'

  matrix[ntipred ? (nmissingtipreds ? nsubjects : 0) : 0, ntipred ? (nmissingtipreds ? ntipred : 0) : 0] tipreds; //tipred values to fill from data and, when needed, imputation vector
  matrix[nparams, ntipred] TIPREDEFFECT; //design matrix of individual time independent predictor effects
  
  if(ntipred > 0){ 
    if(nmissingtipreds > 0){
      int counter = 0;
      for(coli in 1:cols(tipreds)){ //insert missing ti predictors
        for(rowi in 1:rows(tipreds)){
          if(tipredsdata[rowi,coli]==99999) {
            counter += 1;
            tipreds[rowi,coli] = tipredsimputed[counter];
          } else tipreds[rowi,coli] = tipredsdata[rowi,coli];
        }
      }
    }
    for(ci in 1:ntipred){ //configure design matrix
      for(ri in 1:nparams){
        if(TIPREDEFFECTsetup[ri,ci] > 0) {
          TIPREDEFFECT[ri,ci] = tipredeffectparams[TIPREDEFFECTsetup[ri,ci]];
        } else {
          TIPREDEFFECT[ri,ci] = 0;
        }
      }
    }
  }

  if(nindvarying > 0){
    int counter =0;
    rawpopsd = ',ctm$rawpopsdtransform, ' + 1e-10; // sqrts of proportions of total variance
    // The state-unit factor for each carrier, recorded here and applied
    // once where the block is placed into T0cov. See the declaration of
    // popstatescale.
    if(intoverpop && nindvarying > 0){
      for(ri in 1:size(matsetup)){
        if(matsetup[ri,7]==1 && matsetup[ri,5]){ //indvarying t0means
          for(j in 1:nindvarying){
            if(intoverpopindvaryingindex[j] == matsetup[ri,1]){
              popstatescale[j] = matvalues[ri,2] * matvalues[ri,3];
            }
          }
        }
      }
    }
    for(j in 1:nindvarying){
      rawpopcovbase[j,j] = rawpopsd[j]; //used with intoverpop
      for(i in 1:nindvarying){
        if(i > j){
          counter += 1;
          rawpopcovbase[i,j]=sqrtpcov[counter]; //squash now inside constraincorsqrt1
          rawpopcovbase[j,i]=0;// needed to avoid nan output;
        }
      }
    }
    // One construction for the population covariance, whatever the
    // transform. rawpopcovbase carries the sds on its diagonal and the
    // off-diagonal coordinates below, which is the layout sdcovsqrt2cov
    // reads, so there is nothing here to special-case.
    //
    // It used to be built with constraincorsqrt1 whatever the setting, while
    // intoverpop separately fed rawpopcovbase into T0VAR where sdcovsqrt2cov
    // applied the chosen construction -- so under z or cholesky the
    // population correlation the model used and the one it reported were two
    // different numbers, measured 0.102 apart on a four-effect model.
    // No jitter on the covariance itself: the floor lives in the diagonal
    // element transform, and makesym adding 1e-10 here put a third one on top
    // -- which is the whole of the 1.0e-10 this used to differ from the julia
    // backend by. sdcovsqrt2cov returns a symmetric matrix, and the
    // factorisation below goes through makesym, which symmetrises as well as
    // guarding, so nothing here needs to.
    rawpopcov = sdcovsqrt2cov(rawpopcovbase, choleskymats);
    for(coli in 1:nindvarying){
      for(rowi in 1:nindvarying){
        rawpopcorr[rowi,coli] = rawpopcov[rowi,coli] /
          sqrt(rawpopcov[rowi,rowi] * rawpopcov[coli,coli]);
      }
    }
    // The jitter belongs to the factorisation, not to the estimand: it is
    // there so a rounding level negative eigenvalue cannot stop a fit.
    rawpopcovchol = cholesky_decompose(makesym(rawpopcov,verbose,1));
  }//end indvarying par setup

  {
',
if(!gendata) ekfFunc(ppchecking=FALSE),'
  }
}
',

# model -------------------------------------------------------------------

'
model{
  real priormod2 = priormod / nsubsets;
  if(intoverpop==0 && nindvarying > 0) target+= multi_normal_cholesky_lpdf(baseindparams | rep_vector(0,nindvarying), IIlatentpop[1:nindvarying,1:nindvarying]);

  if(ntipred > 0){ 
    if(priors && laplacetipreds==0) target+= priormod2 * normal_lpdf(tipredeffectparams / tipredeffectscale| 0, 1);
    if(priors && laplacetipreds==1) for(i in 1:ntipredeffects) target+= priormod2 * double_exponential_lpdf(pow(abs(tipredeffectparams[i]),1+.1/((tipredeffectparams[i]*100)^2+.1)) / tipredeffectscale| 0, 1);
    target+= normal_lpdf(tipredsimputed| 0, tipredsimputedscale); //consider better handling of this when using subset approach
  }

  if(priors){ //if split files over subjects, just compute priors once
    for(i in 1:nparams){
      if(laplaceprior[i]==1) target+= priormod2 * double_exponential_lpdf(pow(abs(rawpopmeans[i]) ,1+.1/((rawpopmeans[i]*100)^2+.1))|0,1);
    }
  }

  if(priors && !laplaceprioronly){ //if split files over subjects, just compute priors once
  for(i in 1:nparams){
    if(laplaceprior[i]==0) target+= priormod2 * normal_lpdf(rawpopmeans[i]|0,1);
  }
  
    if(nindvarying > 0){
      if(nindvarying >1) target+= priormod2 * normal_lpdf(sqrtpcov | 0, 1);
      target+= priormod2 * normal_lpdf(rawpopsdbase | ',gsub('normal(','',ctm$rawpopsdbase,fixed=TRUE),';
    }
  } //end pop priors section
  
  ',if(!gendata) 'if(intoverstates==0) target+= normal_lpdf(etaupdbasestates|0,1);','
  
  ',if(!gendata) 'target+= ll; \n','
  if(verbose > 0) print("lp = ", target());
}
',

# generated quants --------------------------------------------------------
paste0('
  generated quantities{
  vector[nparams] popmeans;
  vector[nindvarying] popsd; // = rep_vector(0,nparams);
  matrix[nindvarying,nindvarying] popcov;
  matrix[nparams,ntipred] linearTIPREDEFFECT;
',if(gendata) paste0('
  real ll = 0;
  vector[ndatapoints] llrow = rep_vector(0,ndatapoints);
  array[3,savescores ? ndatapoints : 0] matrix[nlatentpop,nlatentpop] etacova;
  array[3,savescores ? ndatapoints : 0] matrix[nmanifest,nmanifest] ycova;
  array[3,savescores ? ndatapoints : 0] vector[nlatentpop] etaa;
  array[3,savescores ? ndatapoints : 0] vector[nmanifest] ya;
  array[ndatapoints] vector[nmanifest] Ygen;
  array[',ifelse(is.null(ctm$modelmats$calcs$calcNames),0,'ndatapoints'),'] vector[',ifelse(is.null(ctm$modelmats$calcs$calcNames),0,length(ctm$modelmats$calcs$calcNames)),'] calcs;
  vector[nlatentpop*ndatapoints] etaupdbasestates = to_vector(normal_rng(rep_array(0.0,ndatapoints*nlatentpop),rep_array(1.0,ndatapoints*nlatentpop))); //sampled latent states posterior','
  ',subjectparaminit(pop=FALSE,smats=FALSE),'
  ',subjectparaminit(pop=TRUE,smats=FALSE)
  ,collapse=''),'

  {
    matrix[popcovn, nindvarying] x;
    if(nindvarying){
      for(ri in 1:rows(x)){
        x[ri,] = (rawpopmeans[indvaryingindex] + rawpopcovchol * 
          to_vector(normal_rng(rep_vector(0,nindvarying),rep_vector(1,nindvarying))) )\';
      }
    }
    
    for(pi in 1:nparams){
      int found=0;
      int pr1;
      int pr2;
      real rawpoppar = rawpopmeans[pi];
      while(!found){ //currently seems useless, instead just references last match if multiple
        for(ri in 1:size(matsetup)){
          if(matsetup[ri,3]==pi && matsetup[ri,8]<=0) { //if a free parameter 
            pr1 = ri; 
            pr2=ri;// unless intoverpop, pop matrix row reference is simply current row
            found=1;
            if(intoverpop && matsetup[ri,5]) { //check if shifted
              for(ri2 in 1:size(matsetup)){ //check when state reference param of matsetup corresponds to row of t0means in current matsetup row
                if(matsetup[ri2,8]  && matsetup[ri2,10] == matsetup[ri,1] && 
                matsetup[ri2,10] > nlatent && matsetup[ri2,7] < 20) pr2 = ri2; //if the row references this state (col 10 is stateref) and is not in jacobian
                //print("ri = ",ri, " pr2 = ",pr2, " ri2 = ",ri2);
              }
            }
          }
        }
      }
        
      popmeans[pi] = tform(rawpoppar, matsetup[pr2,4], matvalues[pr2,2], matvalues[pr2,3], matvalues[pr2,4], matvalues[pr2,6] ); 
      if(matsetup[pr1,5]){ //if indvarying, transform random sample
        for(ri in 1:rows(x)){
          x[ri,matsetup[pr1,5]] = tform(x[ri,matsetup[pr1,5]],matsetup[pr2,4],matvalues[pr2,2],matvalues[pr2,3],matvalues[pr2,4],matvalues[pr2,6]);
        }
        x[,matsetup[pr1,5]] += rep_vector(-mean(x[,matsetup[pr1,5]]),rows(x));
      }
      if(ntipred > 0){
      for(tij in 1:ntipred){
        if(TIPREDEFFECTsetup[matsetup[pr1,3],tij] ==0){
          linearTIPREDEFFECT[matsetup[pr1,3],tij] = 0;
        } else {
        linearTIPREDEFFECT[matsetup[pr1,3],tij] = ( //tipred reference is from row pr1, tform reference from row pr2 in case of intoverpop
          tform(rawpoppar + TIPREDEFFECT[matsetup[pr1,3],tij] * .01, matsetup[pr2,4], matvalues[pr2,2], matvalues[pr2,3], matvalues[pr2,4], matvalues[pr2,6] ) -
          tform(rawpoppar - TIPREDEFFECT[matsetup[pr1,3],tij] * .01, matsetup[pr2,4], matvalues[pr2,2], matvalues[pr2,3], matvalues[pr2,4], matvalues[pr2,6] )
          ) /2 * 100;
        }
      }
    }
    } //end nparams loop
  
  if(nindvarying){
    { //both operands named, as for the binary transform in the filter; popcov /= n would be copied by stanc, a temporary again
      matrix[cols(x), cols(x)] xcross = crossprod(x);
      real xdf = rows(x) - 1.0;
      popcov = xcross / xdf;
    }
    popsd = sqrt(diagonal(popcov));
  }
  }

',if(gendata) paste0('
{
  array[ndatapoints] vector[nmanifest] Ygenbase;
  Ygen = rep_array(rep_vector(99999,nmanifest),ndatapoints);
  for(mi in 1:nmanifest){
    if(manifesttype[mi]==0 || manifesttype[mi]==2) {
      Ygenbase[1:ndatapoints,mi] = normal_rng(rep_vector(0,ndatapoints),rep_vector(1,ndatapoints));
    }
    if(manifesttype[mi]==1){
      Ygenbase[1:ndatapoints,mi] =  uniform_rng(rep_vector(0,ndatapoints),rep_vector(1,ndatapoints));
    }
  }
{
',if(gendata) ekfFunc(ppchecking=TRUE),
  '

}}
',collapse=";\n"),'

}
'),collapse='')
}
  m <- writemodel()
  return(m)
}
