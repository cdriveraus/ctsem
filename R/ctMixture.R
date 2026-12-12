# Mixture components of a manifest variable: ctModel(manifestMixture = ),
# integrated by the julia filter
# (inst/julia/ContinuousTimeSEM/src/component_mixture.jl).
#
# A variable's density is a weighted sum of the variable as specified and the
# components given for it. A component is the variable's own density with a
# shifted intercept or some of its cells replaced, or a fixed density that
# does not involve the latent states: 'uniform', or 'point', all mass at one
# recorded value. Components are taken in the order written, and a component's
# proportion is of the observations the components before it did not take.
#
# The components' cells are the variable's row of the matrix MIXTURE, which is
# an ordinary matrix of the parameter table, so transforms, random effects and
# predictors work on them as on any cell. `model$manifestMixture` says what
# each column of a row is: per component its variable, body, value, the
# columns of its proportion and of its shift or parameter, and the extras it
# replaces (as the engine assembles a row's extras, `_ordinal_thresholds!`)
# with the columns that hold their values.

.ctMixtureFields <- c('manifest', 'proportion', 'density', 'at', 'maxrt', 'shift',
  'MANIFESTVAR', 'RESPONSE', 'WIENER', 'name')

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
# the name takes MIXTURE's own default, a proportion's
# (`.ctModelDefaultFreePar()`).
.ctMixtureCellText <- function(x, transform, where) {
  if (length(x) != 1L || is.na(x)) stop(where, ' needs one value: a parameter ',
    'name, a number or an expression', call. = FALSE)
  x <- trimws(as.character(x))
  if (grepl('^[A-Za-z][A-Za-z0-9_.]*$', x) && !is.null(transform))
    return(paste0(x, '|', transform))
  x
}

#' Check the manifestMixture argument and lay its cells out.
#'
#' Returns NULL for no components, otherwise `MIXTURE`, a character matrix
#' with one row per manifest variable, and `components`, one row a component
#' in the order written.
#' @noRd
.ctCheckManifestMixture <- function(manifestMixture, manifesttype, manifestNames,
    ncategories, censormin, censormax, hasresponse) {
  if (is.null(manifestMixture) || (length(manifestMixture) == 1L &&
      !is.list(manifestMixture) && is.na(manifestMixture))) return(NULL)
  if (!is.list(manifestMixture)) stop('manifestMixture is a list of components, ',
    'each a list such as list(manifest = "y", proportion = "p", density = "uniform")',
    call. = FALSE)
  # One component given without the outer list.
  if (!is.null(names(manifestMixture)) && 'manifest' %in% names(manifestMixture))
    manifestMixture <- list(manifestMixture)
  n <- length(manifestNames)
  cells <- vector('list', n)
  comps <- list()
  for (ci in seq_along(manifestMixture)) {
    comp <- manifestMixture[[ci]]
    where <- paste0('manifestMixture component ', ci)
    if (!is.list(comp) || is.null(names(comp)) || !'manifest' %in% names(comp))
      stop(where, ' must be a list that names its variable, such as ',
        'list(manifest = "y", proportion = "p", density = "uniform")', call. = FALSE)
    unknown <- setdiff(names(comp), .ctMixtureFields)
    if (length(unknown)) stop(where, ' has ', paste(unknown, collapse = ', '),
      ', which is not one of: ', paste(.ctMixtureFields, collapse = ', '),
      call. = FALSE)
    i <- match(as.character(comp$manifest), manifestNames)
    if (length(i) != 1L || is.na(i)) stop(where, ' names the variable ',
      paste(comp$manifest, collapse = ', '), ', which is not one manifest ',
      'variable of the model', call. = FALSE)
    where <- paste0(where, ' (', manifestNames[i], ')')
    type <- manifesttype[i]
    if (!type %in% 1:5) stop(where, ': mixture components are for manifest ',
      'types 1 to 5. For a continuous variable use manifesttype 4 with ',
      'censormin and censormax at the limits of its scale.', call. = FALSE)
    if (is.null(comp$proportion)) stop(where, ' needs proportion: the ',
      'proportion of observations it takes, of those not taken by the ',
      'components before it', call. = FALSE)
    put <- function(text) {
      cells[[i]] <<- c(cells[[i]], text)
      length(cells[[i]])
    }
    propcol <- put(.ctMixtureCellText(comp$proportion, NULL,
      paste0(where, ': proportion')))
    fixed <- suppressWarnings(as.numeric(comp$proportion))
    if (!is.na(fixed) && (fixed <= 0 || fixed >= 1)) stop(where,
      ': a fixed proportion lies strictly between 0 and 1', call. = FALSE)
    cellfields <- intersect(names(comp), c('shift', 'MANIFESTVAR', 'RESPONSE',
      'WIENER'))
    body <- 1L
    value <- 0
    cellcol <- 0L
    pos <- integer()
    col <- integer()
    if (!is.null(comp$density)) {
      if (length(cellfields)) stop(where, ' gives a density and ',
        paste(cellfields, collapse = ', '), '; a component is a fixed density ',
        'or the variable\'s own density with replaced cells', call. = FALSE)
      density <- as.character(comp$density)
      if (length(density) != 1L || !density %in% c('uniform', 'point')) stop(where,
        ": density is 'uniform' or 'point'", call. = FALSE)
      if (identical(density, 'uniform')) {
        body <- 2L
        if (!is.null(comp$at)) stop(where, ": at goes with density = 'point'",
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
          maxrt <- if (is.null(comp$maxrt)) 0 else comp$maxrt
          # A free one is positive, by the boundary's transform.
          cellcol <- put(.ctMixtureCellText(maxrt,
            .ctModelDefaultFreePar('WIENER', 1L, 1L, TRUE)$transform,
            paste0(where, ': maxrt')))
        } else if (!is.null(comp$maxrt)) stop(where, ': maxrt is for a choice ',
          'and response time variable', call. = FALSE)
      } else {
        body <- 3L
        if (!is.null(comp$maxrt)) stop(where, ": maxrt goes with density = ",
          "'uniform'", call. = FALSE)
        at <- suppressWarnings(as.numeric(comp$at))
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
      if (!is.null(comp$at) || !is.null(comp$maxrt)) stop(where, ': at and ',
        'maxrt go with a density', call. = FALSE)
      if (!length(cellfields)) stop(where, ' needs a density, a shift or ',
        'replaced cells', call. = FALSE)
      if (!is.null(comp$shift)) cellcol <- put(.ctMixtureCellText(comp$shift, 'param',
        paste0(where, ': shift')))
      allowed <- .ctMixtureCells(type, i)
      for (field in setdiff(cellfields, 'shift')) {
        rows <- allowed[allowed$field %in% field, , drop = FALSE]
        if (!nrow(rows)) stop(where, ': ', field, ' cannot be replaced in a ',
          'component of a variable of manifesttype ', type,
          if (nrow(allowed)) paste0('; it can replace ',
            paste(unique(allowed$field), collapse = ', ')) else
            '; give the component a shift', call. = FALSE)
        if (identical(field, 'RESPONSE') && !hasresponse) stop(where, ': ',
          'RESPONSE can be replaced where the model has a RESPONSE matrix',
          call. = FALSE)
        given <- comp[[field]]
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
          col <- c(col, put(.ctMixtureCellText(given[[g]], transform,
            paste0(where, ': ', field, if (nzchar(r$name)) paste0(' ', r$name)))))
        }
      }
    }
    label <- if (is.null(comp$name)) paste0(manifestNames[i], '_mix',
      sum(vapply(comps, function(x) x$manifest == i, logical(1))) + 1L) else
      as.character(comp$name)
    comps[[length(comps) + 1L]] <- list(manifest = i, name = label, body = body,
      value = value, propcol = propcol, cellcol = cellcol, pos = pos, col = col)
  }
  width <- max(lengths(cells))
  MIXTURE <- matrix('0', n, width, dimnames = list(manifestNames, NULL))
  for (i in seq_len(n)) if (length(cells[[i]]))
    MIXTURE[i, seq_along(cells[[i]])] <- cells[[i]]
  components <- data.frame(
    manifest = vapply(comps, `[[`, integer(1), 'manifest'),
    name = vapply(comps, `[[`, character(1), 'name'),
    body = vapply(comps, `[[`, integer(1), 'body'),
    value = vapply(comps, function(x) as.numeric(x$value), numeric(1)),
    propcol = vapply(comps, `[[`, integer(1), 'propcol'),
    cellcol = vapply(comps, function(x) as.integer(x$cellcol), integer(1)),
    stringsAsFactors = FALSE)
  components$pos <- lapply(comps, `[[`, 'pos')
  components$col <- lapply(comps, `[[`, 'col')
  if (anyDuplicated(components$name)) stop('manifestMixture components need ',
    'different names: ', paste(unique(components$name[duplicated(components$name)]),
      collapse = ', '), call. = FALSE)
  list(MIXTURE = MIXTURE, components = components)
}

# A model's mixture components, NULL for none.
.ctMixtureComponents <- function(model) {
  x <- model[['manifestMixture']]
  if (is.null(x) || !is.data.frame(x) || !nrow(x)) NULL else x
}

#' The fit-time check of a model's mixture components: `pars`, `manifesttype`
#' and the components can each be edited after ctModel().
#' @noRd
.ctCheckMixturePars <- function(model) {
  comp <- .ctMixtureComponents(model)
  r <- model$pars[model$pars$matrix %in% 'MIXTURE', , drop = FALSE]
  if (is.null(comp)) {
    if (nrow(r) && any(!is.na(r$param))) stop('MIXTURE has free cells but the ',
      'model has no manifestMixture components; rebuild the model with ctModel()',
      call. = FALSE)
    return(invisible(NULL))
  }
  need <- max(comp$propcol, comp$cellcol, unlist(comp$col), 0L)
  if (!nrow(r) || max(r$row) != length(model$manifestNames) || max(r$col) < need)
    stop('manifestMixture components need the matrix MIXTURE as ctModel() ',
      'wrote it; rebuild the model with ctModel()', call. = FALSE)
  if (any(!model$manifesttype[comp$manifest] %in% 1:5)) stop('mixture ',
    'components are for manifest types 1 to 5; ', paste(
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
    if (any(unset)) stop('the uniform component ', comp$name[k], ' needs the ',
      'longest response time it can take: give the component maxrt, or give ',
      'datastruct the observed response times', call. = FALSE)
  }
  invisible(NULL)
}

#' The components as the engine takes them (`ekf_from_columns`'s `mixture_*`):
#' one entry a component, and three numbers a replaced extra: the component,
#' the extra's position and the MIXTURE column of its value. NULL for none.
#' @noRd
.ctMixtureSpec <- function(model) {
  comp <- .ctMixtureComponents(model)
  if (is.null(comp)) return(NULL)
  replace <- unlist(lapply(seq_len(nrow(comp)), function(k)
    as.vector(rbind(rep(k, length(comp$pos[[k]])), comp$pos[[k]], comp$col[[k]]))))
  list(item = as.integer(comp$manifest), body = as.integer(comp$body),
    value = as.numeric(comp$value), proportion = as.integer(comp$propcol),
    cell = as.integer(comp$cellcol), replace = as.integer(replace))
}

# Whether manifest `i` of a model has mixture components.
.ctMixtureManifests <- function(model) {
  comp <- .ctMixtureComponents(model)
  if (is.null(comp)) integer() else unique(comp$manifest)
}
