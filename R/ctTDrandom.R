# Values drawn at each occasion: ctModel(TDrandom = ), integrated by the julia
# filter (inst/julia/ContinuousTimeSEM/src/drawn_update.jl and
# component_mixture.jl).
#
# A value is a time dependent predictor that is not observed. At each row it
# is drawn anew: 'binary', 1 with probability `proportion` and 0 otherwise, or
# 'normal', standard normal. The model holds it as a time dependent predictor
# (`TDpredNames`, a column of `TDPREDEFFECT`), so a cell reads it by its name
# as it reads any predictor, and its data column is zero
# (`.ctTDrandomData()`); the engine puts the drawn value in its place. Its
# column of `TDPREDEFFECT` is zero unless the value gives its effect on the
# latent processes, which then acts at every row as a predictor's does.
#
# The rows. A model with values has one more time dependent predictor,
# `.ctTDrandomMarkName`, with no effect, read by no cell: its data column is 1
# at every row of the data, and the engine draws the values where it is not
# zero. A function that adds rows for a time grid fills every time dependent
# predictor with zero there (`.ctBackendFillTime()`), this one among them, so
# no value is drawn at an added row and the row changes nothing.
#
# A binary value can also name manifest variables and what they are when it is
# 1, a component: the variable's own density with a shifted intercept or some
# of its cells replaced, or a fixed density that does not involve the latent
# states, 'uniform' or 'point' (all mass at one recorded value). Components of
# one variable are taken in the order written: where two values are 1, the one
# written first decides.
#
# Cells. A value's proportion is its row of the matrix TDRANDOM. A component's
# cells are its variable's row of the matrix MIXTURE, which also holds a copy
# of the proportion, the same text and so the same parameter: the engine mixes
# a value with one observed variable inside that variable's own update, from
# that copy, and runs the row once per value of any other
# (`_ekf_drawn_update!`). Both are ordinary matrices of the parameter table,
# so transforms, random effects and predictors work on them as on any cell.
# `model$TDrandom` holds `values`, one row a value, and `components`, one row
# a value and variable: its body, value, the MIXTURE columns of its proportion
# and of its shift or parameter, and the extras it replaces (as the engine
# assembles a row's extras, `_ordinal_thresholds!`) with the columns that hold
# their values.

# The time dependent predictor that marks the rows values are drawn at.
.ctTDrandomMarkName <- 'TDrandomRow'

.ctTDrandomFields <- c('name', 'distribution', 'proportion', 'TDPREDEFFECT',
  'manifest', 'density', 'at', 'maxrt', 'shift', 'MANIFESTVAR', 'RESPONSE', 'WIENER')

# A component's replaceable cells for a manifest type: the field, the name
# within it ('' for a field of one cell), the engine's extra it replaces, and
# the matrix cell whose default transform a bare parameter name takes.
.ctMixtureCells <- function(type, i) {
  cell <- function(field, name, pos, matrix, row, col) data.frame(field = field,
    name = name, pos = pos, matrix = matrix, row = row, col = col,
    stringsAsFactors = FALSE)
  switch(as.character(type),
    '3' = cell('MANIFESTVAR', '', 1L, 'MANIFESTVAR', i, i),
    '4' = rbind(cell('MANIFESTVAR', '', 3L, 'MANIFESTVAR', i, i),
      cell('RESPONSE', 'halfwidth', 4L, 'RESPONSE', i, 1L),
      cell('RESPONSE', 'power', 5L, 'RESPONSE', i, 2L)),
    '5' = rbind(cell('MANIFESTVAR', '', 1L, 'MANIFESTVAR', i, i),
      cell('WIENER', 'boundary', 2L, 'WIENER', i, 1L),
      cell('WIENER', 'ndt', 3L, 'WIENER', i, 2L),
      cell('WIENER', 'bias', 4L, 'WIENER', i, 3L)),
    cell(character(), character(), integer(), character(), integer(), integer()))
}

# A cell's text as the parameter table reads it: a bare parameter name takes
# `transform`, the default of the cell it stands in for; a number, an
# expression or a cell that states its own fields is kept. With no transform
# the name takes the matrix's own default, a proportion's
# (`.ctModelDefaultFreePar()`).
.ctMixtureCellText <- function(x, transform, where) {
  if (length(x) != 1L || is.na(x)) stop(where, ' needs one value: a parameter ',
    'name, a number or an expression', call. = FALSE)
  x <- trimws(as.character(x))
  if (grepl('^[A-Za-z][A-Za-z0-9_.]*$', x) && !is.null(transform))
    return(paste0(x, '|', transform))
  x
}

#' Check the TDrandom argument and lay its cells out.
#'
#' Returns NULL for no values, otherwise `values`, one row a value;
#' `TDRANDOM`, a character matrix with one row a value, its proportion;
#' `MIXTURE`, a character matrix with one row per manifest variable (NULL
#' where no value has a component); `components`, one row a value and
#' variable in the order written (NULL likewise); and `effects`, a character
#' matrix with one column a value, its effect on each latent process (the
#' value's column of TDPREDEFFECT). `taken` are the names a value cannot have:
#' the model's variables.
#' @noRd
.ctCheckTDrandom <- function(TDrandom, manifesttype, manifestNames,
    ncategories, censormin, censormax, hasresponse, taken = character(),
    latentNames = character()) {
  if (is.null(TDrandom) || (length(TDrandom) == 1L && !is.list(TDrandom) &&
      is.na(TDrandom))) return(NULL)
  example <- 'list(name = "lapse", proportion = "plapse")'
  if (!is.list(TDrandom)) stop('TDrandom is a list of values, each a list such as ',
    example, call. = FALSE)
  # One value given without the outer list.
  if (!is.null(names(TDrandom)) && 'name' %in% names(TDrandom))
    TDrandom <- list(TDrandom)
  if (!length(TDrandom)) return(NULL)
  n <- length(manifestNames)
  cells <- vector('list', n)
  comps <- list()
  vnames <- character()
  vdist <- character()
  vprop <- character()
  veffect <- list()
  for (vi in seq_along(TDrandom)) {
    v <- TDrandom[[vi]]
    where <- paste0('TDrandom value ', vi)
    if (!is.list(v) || is.null(names(v)) || !'name' %in% names(v))
      stop(where, ' must be a list that gives its name, such as ', example,
        call. = FALSE)
    unknown <- setdiff(names(v), .ctTDrandomFields)
    if (length(unknown)) stop(where, ' has ', paste(unknown, collapse = ', '),
      ', which is not one of: ', paste(.ctTDrandomFields, collapse = ', '),
      call. = FALSE)
    vname <- as.character(v$name)
    if (length(vname) != 1L || is.na(vname) || !grepl('^[A-Za-z][A-Za-z0-9_]*$', vname))
      stop(where, ': name is one name of letters, digits and underscores, ',
        'starting with a letter', call. = FALSE)
    where <- paste0('TDrandom value ', vname)
    if (vname %in% c(taken, vnames)) stop(where, ': the name is already that of ',
      'another variable of the model', call. = FALSE)
    dist <- if (is.null(v$distribution)) 'binary' else as.character(v$distribution)
    if (length(dist) != 1L || !dist %in% c('binary', 'normal')) stop(where,
      ": distribution is 'binary' or 'normal'", call. = FALSE)
    cellfields <- intersect(names(v), c('shift', 'MANIFESTVAR', 'RESPONSE', 'WIENER'))
    bodyfields <- intersect(names(v), c('density', 'at', 'maxrt', cellfields))
    # The value's effect on each latent process, zero where not given.
    effect <- rep('0', length(latentNames))
    given <- v$TDPREDEFFECT
    if (!is.null(given)) {
      at <- if (is.null(names(given))) seq_along(given) else match(names(given),
        latentNames)
      if (anyNA(at) || anyDuplicated(at) || (is.null(names(given)) &&
          length(given) != length(latentNames))) stop(where, ': TDPREDEFFECT is the ',
        'effect on each latent process, a vector named by process such as c(',
        latentNames[1], " = 'jump') or one of length ", length(latentNames),
        call. = FALSE)
      for (g in seq_along(given)) effect[at[g]] <- .ctMixtureCellText(given[[g]], NULL,
        paste0(where, ': TDPREDEFFECT'))
    }
    veffect[[length(veffect) + 1L]] <- effect
    if (identical(dist, 'normal')) {
      given <- intersect(names(v), c('proportion', 'manifest', bodyfields))
      if (length(given)) stop(where, ': ', paste(given, collapse = ', '),
        ' go with a binary value; a normal value is read by its name in cells',
        call. = FALSE)
      vnames <- c(vnames, vname)
      vdist <- c(vdist, dist)
      vprop <- c(vprop, '0')
      next
    }
    proportion <- if (is.null(v$proportion)) paste0('proportion_', vname) else
      v$proportion
    proptext <- .ctMixtureCellText(proportion, NULL, paste0(where, ': proportion'))
    # A cell reads a value by its name, so a parameter of that name would be
    # read as the value.
    if (identical(proptext, vname)) stop(where, ': the value and its proportion ',
      'need different names', call. = FALSE)
    fixed <- suppressWarnings(as.numeric(proportion))
    if (!is.na(fixed) && (fixed <= 0 || fixed >= 1)) stop(where,
      ': a fixed proportion lies strictly between 0 and 1', call. = FALSE)
    vnames <- c(vnames, vname)
    vdist <- c(vdist, dist)
    vprop <- c(vprop, proptext)
    if (is.null(v$manifest)) {
      if (length(bodyfields)) stop(where, ': ', paste(bodyfields, collapse = ', '),
        ' say what manifest variables are when the value is 1, and the value ',
        'names none in manifest', call. = FALSE)
      next
    }
    manifests <- as.character(v$manifest)
    is <- match(manifests, manifestNames)
    if (!length(is) || anyNA(is) || anyDuplicated(is)) stop(where, ': manifest ',
      'names ', paste(manifests, collapse = ', '), ', which are not different ',
      'manifest variables of the model', call. = FALSE)
    if (!length(bodyfields)) stop(where, ' names manifest variables and needs ',
      'what they are when it is 1: a density, a shift or replaced cells',
      call. = FALSE)
    for (i in is) {
      at <- paste0(where, ' (', manifestNames[i], ')')
      comp <- .ctMixtureComponent(v, i, at, manifesttype[i], ncategories, censormin,
        censormax, hasresponse, vname)
      put <- function(text) {
        cells[[i]] <<- c(cells[[i]], text)
        length(cells[[i]])
      }
      propcol <- put(proptext)
      cellcol <- if (is.null(comp$celltext)) 0L else put(comp$celltext)
      col <- vapply(comp$coltext, put, integer(1))
      comps[[length(comps) + 1L]] <- list(manifest = i, name = vname, body = comp$body,
        value = comp$value, source = length(vnames), propcol = propcol,
        cellcol = cellcol, pos = comp$pos, col = as.integer(col))
    }
  }
  values <- data.frame(name = vnames, distribution = vdist, stringsAsFactors = FALSE)
  TDRANDOM <- matrix(vprop, length(vnames), 1L, dimnames = list(vnames, 'proportion'))
  effects <- matrix(unlist(veffect), length(latentNames), length(vnames),
    dimnames = list(latentNames, vnames))
  if (!length(comps)) return(list(values = values, TDRANDOM = TDRANDOM, MIXTURE = NULL,
    components = NULL, effects = effects))
  width <- max(lengths(cells))
  MIXTURE <- matrix('0', n, width, dimnames = list(manifestNames, NULL))
  for (i in seq_len(n)) if (length(cells[[i]]))
    MIXTURE[i, seq_along(cells[[i]])] <- cells[[i]]
  components <- data.frame(
    manifest = vapply(comps, `[[`, integer(1), 'manifest'),
    name = vapply(comps, `[[`, character(1), 'name'),
    body = vapply(comps, `[[`, integer(1), 'body'),
    value = vapply(comps, function(x) as.numeric(x$value), numeric(1)),
    source = vapply(comps, `[[`, integer(1), 'source'),
    propcol = vapply(comps, `[[`, integer(1), 'propcol'),
    cellcol = vapply(comps, function(x) as.integer(x$cellcol), integer(1)),
    stringsAsFactors = FALSE)
  components$pos <- lapply(comps, `[[`, 'pos')
  components$col <- lapply(comps, `[[`, 'col')
  list(values = values, TDRANDOM = TDRANDOM, MIXTURE = MIXTURE, components = components,
    effects = effects)
}

# What manifest variable `i` is when the binary value `v` is 1: the
# component's body and value, the text of its shift or parameter cell, and the
# extras it replaces with the text of their cells.
.ctMixtureComponent <- function(v, i, where, type, ncategories, censormin, censormax,
    hasresponse, vname) {
  if (!type %in% 1:5) stop(where, ': a density, a shift and replaced cells are ',
    'for manifest types 1 to 5. For a continuous variable read the value in ',
    "its cells, such as MANIFESTVAR = 'sd + extra * ", vname, "'.", call. = FALSE)
  cellfields <- intersect(names(v), c('shift', 'MANIFESTVAR', 'RESPONSE', 'WIENER'))
  body <- 1L
  value <- 0
  celltext <- NULL
  pos <- integer()
  coltext <- character()
  if (!is.null(v$density)) {
    if (length(cellfields)) stop(where, ' gives a density and ',
      paste(cellfields, collapse = ', '), '; a variable is a fixed density ',
      'or its own density with replaced cells', call. = FALSE)
    density <- as.character(v$density)
    if (length(density) != 1L || !density %in% c('uniform', 'point')) stop(where,
      ": density is 'uniform' or 'point'", call. = FALSE)
    if (identical(density, 'uniform')) {
      body <- 2L
      if (!is.null(v$at)) stop(where, ": at goes with density = 'point'",
        call. = FALSE)
      if (type == 3L) stop(where, ': a count has no uniform density, since ',
        "it has no largest value. For structural zeros use density = 'point' ",
        'with at = 0.', call. = FALSE)
      if (type == 4L && !(is.finite(censormin[i]) && is.finite(censormax[i])))
        stop(where, ': a uniform density lies between censormin and ',
          'censormax, and the variable needs both', call. = FALSE)
      if (type == 1L) value <- 2
      if (type == 2L) value <- ncategories[i]
      if (type == 5L) {
        # The longest time a uniform response can take; 0 is filled from
        # the data when the model is fitted (`.ctMixtureFillMaxrt()`).
        maxrt <- if (is.null(v$maxrt)) 0 else v$maxrt
        # A free one is positive, by the boundary's transform.
        celltext <- .ctMixtureCellText(maxrt,
          .ctModelDefaultFreePar('WIENER', 1L, 1L, TRUE)$transform,
          paste0(where, ': maxrt'))
      }
    } else {
      body <- 3L
      if (!is.null(v$maxrt)) stop(where, ": maxrt goes with density = ",
        "'uniform'", call. = FALSE)
      at <- suppressWarnings(as.numeric(v$at))
      if (length(at) != 1L || is.na(at)) stop(where, ": density = 'point' ",
        'needs at, the recorded value that has all the mass', call. = FALSE)
      ok <- switch(as.character(type),
        '1' = at %in% c(0, 1),
        '2' = at %in% seq_len(ncategories[i]),
        '3' = at >= 0 && at == round(at),
        '4' = at %in% c(censormin[i], censormax[i]),
        FALSE)
      if (!ok) stop(where, ': at = ', at, ' is not a value the density can ',
        'put all its mass on. That is 0 or 1 for a binary variable, a ',
        'category for an ordinal one, a whole number for a count, and ',
        'censormin or censormax for a censored one; a choice and response ',
        'time has none.', call. = FALSE)
      value <- at
    }
  } else {
    if (!is.null(v$at) || !is.null(v$maxrt)) stop(where, ': at and ',
      'maxrt go with a density', call. = FALSE)
    if (!is.null(v$shift)) celltext <- .ctMixtureCellText(v$shift, 'param',
      paste0(where, ': shift'))
    allowed <- .ctMixtureCells(type, i)
    for (field in setdiff(cellfields, 'shift')) {
      rows <- allowed[allowed$field %in% field, , drop = FALSE]
      if (!nrow(rows)) stop(where, ': ', field, ' cannot be replaced for a ',
        'variable of manifesttype ', type,
        if (nrow(allowed)) paste0('; it can replace ',
          paste(unique(allowed$field), collapse = ', ')) else
          '; give the value a shift', call. = FALSE)
      if (identical(field, 'RESPONSE') && !hasresponse) stop(where, ': ',
        'RESPONSE can be replaced where the model has a RESPONSE matrix',
        call. = FALSE)
      given <- v[[field]]
      if (identical(field, 'MANIFESTVAR')) {
        names(given) <- ''
      } else if (is.null(names(given)) || !all(names(given) %in% rows$name)) {
        stop(where, ': ', field, ' is a named vector of the cells to ',
          'replace, of ', paste(rows$name, collapse = ', '), call. = FALSE)
      }
      for (g in seq_along(given)) {
        r <- rows[match(names(given)[g], rows$name), ]
        transform <- .ctModelDefaultFreePar(r$matrix, r$row, r$col, TRUE)$transform
        pos <- c(pos, r$pos)
        coltext <- c(coltext, .ctMixtureCellText(given[[g]], transform,
          paste0(where, ': ', field, if (nzchar(r$name)) paste0(' ', r$name))))
      }
    }
  }
  list(body = body, value = value, celltext = celltext, pos = pos, coltext = coltext)
}

# A model's drawn values, one row a value with its name, distribution and its
# place among the time dependent predictors; NULL for none.
.ctTDrandomValues <- function(model) {
  x <- model[['TDrandom']]
  if (is.null(x) || !is.data.frame(x$values) || !nrow(x$values)) return(NULL)
  values <- x$values
  values$slot <- match(values$name, model[['TDpredNames']])
  values
}

# The time dependent predictors a model observes: all but its drawn values
# and the mark of the rows they are drawn at.
.ctTDobservedNames <- function(model) {
  values <- .ctTDrandomValues(model)
  td <- model[['TDpredNames']]
  if (is.null(values)) td else setdiff(td, c(values$name, .ctTDrandomMarkName))
}

# The place among a model's time dependent predictors of the mark of the rows
# its values are drawn at; 0 for a model without one, whose values are drawn
# at every row.
.ctTDrandomMark <- function(model) {
  if (is.null(.ctTDrandomValues(model))) return(0L)
  at <- match(.ctTDrandomMarkName, model[['TDpredNames']])
  if (is.na(at)) 0L else as.integer(at)
}

# A model's mixture components, NULL for none.
.ctMixtureComponents <- function(model) {
  x <- model[['TDrandom']]$components
  if (is.null(x) || !is.data.frame(x) || !nrow(x)) NULL else x
}

#' Data under a model with drawn values: a column of zeros for each, which is
#' what its time dependent predictor holds wherever the engine has not put a
#' drawn value. A column of the data with a value's name that holds anything
#' else is refused, since the value is not observed. And the mark of the rows
#' the values are drawn at (`.ctTDrandomMarkName`), 1 at every row of data
#' that do not have it yet: a frame a fit kept has it, with zero at the rows
#' a function has added since.
#' @noRd
.ctTDrandomData <- function(model, data) {
  values <- .ctTDrandomValues(model)
  if (is.null(values) || is.null(data)) return(data)
  for (v in intersect(values$name, colnames(data))) {
    x <- suppressWarnings(as.numeric(data[, v]))
    if (any(is.na(x) | x != 0)) stop('The data have a column named ', v,
      ', the name of a TDrandom value. A value drawn at each occasion is not ',
      'observed; rename one of them.', call. = FALSE)
  }
  new <- setdiff(values$name, colnames(data))
  mark <- if (.ctTDrandomMark(model) > 0L) setdiff(.ctTDrandomMarkName, colnames(data))
  if (is.data.frame(data)) {
    for (v in new) data[[v]] <- rep(0, nrow(data))
    for (v in mark) data[[v]] <- rep(1, nrow(data))
  } else if (length(new) || length(mark)) {
    data <- cbind(data, matrix(rep(c(0, 1), c(length(new), length(mark))), nrow(data),
      length(new) + length(mark), byrow = TRUE, dimnames = list(NULL, c(new, mark))))
  }
  data
}

# Whether each value acts on the latent processes: a cell of its column of
# TDPREDEFFECT is free or not zero.
.ctTDrandomEffects <- function(model) {
  values <- .ctTDrandomValues(model)
  if (is.null(values)) return(logical())
  cells <- model$pars[model$pars$matrix %in% 'TDPREDEFFECT', , drop = FALSE]
  vapply(values$slot, function(s) {
    own <- cells[cells$col %in% s, , drop = FALSE]
    any(!is.na(own$param) | (!is.na(own$value) & own$value != 0))
  }, logical(1))
}

# Whether each value's rows are run once per value of it
# (`_ekf_drawn_update!`): one a cell reads, one that names two or more
# manifest variables, or one that acts on the latent processes. Every other
# is mixed inside its one variable's update, or does nothing. `model` is set
# up, its cells' names references.
.ctTDrandomRowValues <- function(model) {
  values <- .ctTDrandomValues(model)
  if (is.null(values)) return(logical())
  comp <- .ctMixtureComponents(model)
  ncomp <- if (is.null(comp)) integer(nrow(values)) else
    tabulate(comp$source, nrow(values))
  text <- .ctJuliaNoNA(as.character(model$pars$param), '')
  read <- vapply(values$slot, function(s) any(grepl(paste0(
    'tdpreds\\s*\\[\\s*rowi\\s*,\\s*', s, '\\s*\\]'), text)), logical(1))
  read | ncomp >= 2L | .ctTDrandomEffects(model)
}

#' The fit-time check of a model's drawn values and components: `pars`,
#' `manifesttype` and the values can each be edited after ctModel().
#' @noRd
.ctCheckMixturePars <- function(model) {
  comp <- .ctMixtureComponents(model)
  values <- .ctTDrandomValues(model)
  r <- model$pars[model$pars$matrix %in% 'MIXTURE', , drop = FALSE]
  if (!is.null(values)) {
    if (anyNA(values$slot)) stop('TDrandom values need their time dependent ',
      'predictors as ctModel() wrote them; rebuild the model with ctModel()',
      call. = FALSE)
    tr <- model$pars[model$pars$matrix %in% 'TDRANDOM', , drop = FALSE]
    if (!nrow(tr) || max(tr$row) != nrow(values)) stop('TDrandom values need the ',
      'matrix TDRANDOM as ctModel() wrote it; rebuild the model with ctModel()',
      call. = FALSE)
  }
  if (is.null(comp)) {
    if (nrow(r) && any(!is.na(r$param))) stop('MIXTURE has free cells but no ',
      'TDrandom value names a manifest variable; rebuild the model with ctModel()',
      call. = FALSE)
    return(invisible(NULL))
  }
  need <- max(comp$propcol, comp$cellcol, unlist(comp$col), 0L)
  if (!nrow(r) || max(r$row) != length(model$manifestNames) || max(r$col) < need)
    stop('TDrandom values that name manifest variables need the matrix MIXTURE ',
      'as ctModel() wrote it; rebuild the model with ctModel()', call. = FALSE)
  if (any(!model$manifesttype[comp$manifest] %in% 1:5)) stop('a TDrandom ',
    'value names manifest variables of types 1 to 5; ', paste(
      model$manifestNames[comp$manifest[!model$manifesttype[comp$manifest] %in% 1:5]],
      collapse = ', '), ' is not', call. = FALSE)
  invisible(NULL)
}

#' A uniform component of a choice and response time gives either response at
#' a time uniform up to its maxrt. Left at 0, that is the largest response
#' time of the variable in the data, filled in here before the model is set
#' up for a fit, so the fit's model holds the value it used.
#' @noRd
.ctMixtureFillMaxrt <- function(model, datalong) {
  comp <- .ctMixtureComponents(model)
  if (is.null(comp)) return(model)
  pars <- model$pars
  for (k in which(comp$body %in% 2L & comp$cellcol > 0L &
      model$manifesttype[comp$manifest] %in% 5L)) {
    i <- which(pars$matrix %in% 'MIXTURE' & pars$row %in% comp$manifest[k] &
      pars$col %in% comp$cellcol[k] & is.na(pars$param) & pars$value %in% 0)
    if (!length(i)) next
    y <- suppressWarnings(abs(as.numeric(
      datalong[[model$manifestNames[comp$manifest[k]]]])))
    y <- y[is.finite(y)]
    if (length(y)) pars$value[i] <- max(y)
  }
  model$pars <- pars
  model
}

#' A uniform component of a choice and response time needs the longest
#' response time it can take.
#' @noRd
.ctMixtureCheckMaxrt <- function(model) {
  comp <- .ctMixtureComponents(model)
  if (is.null(comp)) return(invisible(NULL))
  pars <- model$pars
  for (k in which(comp$body %in% 2L & comp$cellcol > 0L &
      model$manifesttype[comp$manifest] %in% 5L)) {
    unset <- pars$matrix %in% 'MIXTURE' & pars$row %in% comp$manifest[k] &
      pars$col %in% comp$cellcol[k] & is.na(pars$param) & pars$value %in% 0
    if (any(unset)) stop('the TDrandom value ', comp$name[k], ' gives ',
      model$manifestNames[comp$manifest[k]], ' a uniform density, which needs ',
      'the longest response time it can take: give the value maxrt, or give ',
      'datastruct the observed response times', call. = FALSE)
  }
  invisible(NULL)
}

#' The components as the engine takes them (`ekf_from_columns`'s `mixture_*`):
#' one entry a component, with the value it belongs to (`source`), and three
#' numbers a replaced extra: the component, the extra's position and the
#' MIXTURE column of its value. NULL for none.
#' @noRd
.ctMixtureSpec <- function(model) {
  comp <- .ctMixtureComponents(model)
  if (is.null(comp)) return(NULL)
  replace <- unlist(lapply(seq_len(nrow(comp)), function(k)
    as.vector(rbind(rep(k, length(comp$pos[[k]])), comp$pos[[k]], comp$col[[k]]))))
  list(item = as.integer(comp$manifest), body = as.integer(comp$body),
    value = as.numeric(comp$value), proportion = as.integer(comp$propcol),
    cell = as.integer(comp$cellcol), replace = as.integer(replace),
    source = as.integer(comp$source))
}

#' The drawn values as the engine takes them (`ekf_from_columns`'s
#' `drawn_*`): each value's kind, 1 binary and 2 normal, and its place among
#' the row's time dependent predictors, and the place of the mark of the rows
#' they are drawn at (0 for none). NULL for no values.
#' @noRd
.ctTDrandomSpec <- function(model) {
  values <- .ctTDrandomValues(model)
  if (is.null(values)) return(NULL)
  list(kind = ifelse(values$distribution %in% 'normal', 2L, 1L),
    slot = as.integer(values$slot), mark = .ctTDrandomMark(model))
}

# Whether manifest `i` of a model has mixture components.
.ctMixtureManifests <- function(model) {
  comp <- .ctMixtureComponents(model)
  if (is.null(comp)) integer() else unique(comp$manifest)
}

# The matrices whose cells can read a drawn value: those the measurement
# reads at a row, which the engine evaluates at each value of it. Not PARS: a
# PARS cell is evaluated with the dynamics, before the row is run over the
# value, and would read the zero the data hold.
.ctTDrandomReaders <- c('LAMBDA', 'MANIFESTMEANS', 'MANIFESTVAR', 'THRESHOLDS',
  'ASYMPTOTES', 'RESPONSE', 'WIENER', 'MIXTURE', 'Jy')

#' Refuse a drawn value read where the engine does not draw it: the row's
#' measurement is run once per value, and every other cell would read the
#' zero its data column holds. A value's own effect on the processes, a cell
#' of a value's column of TDPREDEFFECT, can read a value too (a jump whose
#' size is another value), and cannot read a latent state. `pars` is the
#' parameter table once names are references (`ctModelStatesAndPARS()`).
#' @noRd
.ctTDrandomCheckReads <- function(model, pars = model$pars) {
  values <- .ctTDrandomValues(model)
  if (is.null(values)) return(invisible(NULL))
  text <- .ctJuliaNoNA(as.character(pars$param), '')
  reads <- function(slot) grepl(paste0('tdpreds\\s*\\[\\s*rowi\\s*,\\s*', slot,
    '\\s*\\]'), text)
  for (k in seq_len(nrow(values))) {
    direct <- reads(values$slot[k])
    # Through PARS: a cell of another matrix that refers to a PARS cell which
    # reads the value reads it too, and is named with it.
    parscells <- which(direct & pars$matrix %in% 'PARS')
    via <- rep(FALSE, length(text))
    for (p in parscells) via <- via | grepl(paste0('PARS\\s*\\[\\s*', pars$row[p],
      '\\s*,\\s*', pars$col[p], '\\s*\\]'), text)
    owneffect <- pars$matrix %in% 'TDPREDEFFECT' & pars$col %in% values$slot
    bad <- which((direct | via) & !pars$matrix %in% .ctTDrandomReaders & !owneffect)
    if (length(bad)) stop('The TDrandom value ', values$name[k], ' is read by ',
      paste(unique(paste0(pars$matrix[bad], '[', pars$row[bad], ',', pars$col[bad],
        ']')), collapse = ', '), '. A value drawn at each occasion can be read ',
      'by the cells of ', paste(setdiff(.ctTDrandomReaders, c('MIXTURE', 'Jy')),
        collapse = ', '), ', which can refer to PARS parameters. Write the ',
      'expression that reads the value in one of those cells.', call. = FALSE)
  }
  statecell <- pars$matrix %in% 'TDPREDEFFECT' & pars$col %in% values$slot &
    grepl('state[', text, fixed = TRUE)
  if (any(statecell)) stop('The effect of the TDrandom value ',
    paste(unique(values$name[match(pars$col[statecell], values$slot)]), collapse = ', '),
    ' on the latent processes reads a latent state, which is not built: its ',
    'TDPREDEFFECT takes parameters, values and other TDrandom values.', call. = FALSE)
  # A row run once per value takes the value's proportion at the predicted
  # state, so a proportion that reads a state is for a value mixed inside its
  # one variable's update, which integrates the state.
  rowvalue <- .ctTDrandomRowValues(model)
  own <- pars$matrix %in% 'TDRANDOM' & pars$col %in% 1L & grepl('state[', text, fixed = TRUE)
  bad <- intersect(pars$row[own], which(rowvalue))
  if (length(bad)) stop('The proportion of the TDrandom value ',
    paste(values$name[bad], collapse = ', '), ' reads a latent state. That is ',
    'built for a value that names one manifest variable and is read by no cell.',
    call. = FALSE)
  invisible(NULL)
}
