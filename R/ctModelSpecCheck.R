# What a model matrix cell is allowed to say, checked once, where the names are
# still the user's own.
#
# A cell can be four different things, and ctsem tells them apart by what the
# text looks like rather than by anything the user declares:
#
#   a number            fixed, not estimated
#   a bare name         a free parameter; the same name twice is one parameter
#   `name|transform|…`  a free parameter with fields (see R/ctPar.R)
#   an expression       computed from latent states, tdpreds and PARS cells
#
# The classification is silent, so a cell that means one of these and reads as
# another produces a different model without complaint. The checks below are the
# cases where that has happened, or can.
#
# They run from `ctModelConvertOMX()` -- which, despite the name, is where every
# ct/dt model is built: `ctModel()` calls it and `ctStanModel` is an alias for
# it, so it is the one chokepoint every fittable model passes through
# (`ctModel(type='omx')` alone skips it, and that object is not fittable until
# converted). Placed after the field parsing and before the cycle check, while
# `ctspec$param` still holds the text the user wrote: `ctModelStatesAndPARS()`
# rewrites latent and tdpred names into `state[i]` and `tdpreds[rowi, j]` later,
# in ctFit(), by which point the collisions are no longer visible.

# Bare identifiers in a cell's text: names that are not a function call and not
# an indexed reference. Those two are the only other things a name can be in a
# cell, so what is left has to resolve to something the model declares.
#
# Two details are load-bearing. The lookbehind stops a match starting inside a
# number or another identifier, so the `e` of `1e-5` and the `ARS` of `xPARS`
# are not names. And an identifier may not begin with `.`, so the `.5` of
# `0.5*PARS[1,1]` is not one either -- ctsem's own names are validated
# alphanumeric (R/ctModel.R), so nothing legitimate is lost.
.ctSpecNameRE <- '(?<![A-Za-z0-9._])[A-Za-z][A-Za-z0-9._]*[[:space:]]*[([]?'

.ctSpecBareNames <- function(txt) {
  if (is.null(txt) || length(txt) != 1L || is.na(txt) || !nzchar(txt)) {
    return(character(0))
  }
  # A quoted string, and the curve name of s(x, name = f), name no model
  # quantity; nor does a named argument, the k of s(x, k = 6).
  txt <- gsub("'[^']*'|\"[^\"]*\"", "", txt)
  txt <- gsub("(?<![A-Za-z0-9._])name[[:space:]]*=[[:space:]]*[A-Za-z][A-Za-z0-9_]*",
    "", txt, perl = TRUE)
  txt <- gsub("[A-Za-z.][A-Za-z0-9._]*[[:space:]]*=(?!=)", "", txt, perl = TRUE)
  # The value of a logical argument, the TRUE of s(x, monotone = TRUE).
  txt <- gsub("(?<![A-Za-z0-9._])(TRUE|FALSE)(?![A-Za-z0-9._])", "", txt, perl = TRUE)
  got <- regmatches(txt, gregexpr(.ctSpecNameRE, txt, perl = TRUE))[[1]]
  if (!length(got)) return(character(0))
  got <- got[!grepl('[([]$', got)]
  unique(trimws(got))
}

# The labels PARS cells declare. A PARS cell is how a user names a parameter
# that an expression elsewhere can reference, so these are legitimate names in
# any other cell.
.ctSpecParsLabels <- function(ctspec) {
  lab <- ctspec$param[ctspec$matrix %in% 'PARS' & !is.na(ctspec$param)]
  if (!length(lab)) return(character(0))
  lab <- trimws(vapply(lab, function(x) strsplit(x, '|', fixed = TRUE)[[1]][1],
    character(1), USE.NAMES = FALSE))
  unique(lab[nzchar(lab) & !grepl('\\W', lab)])
}

# Which cells hold a parameter of their own. A simple name in a cell is not
# always a parameter name:
#
#   a latent state or tdpred name  is a reference to that state or predictor,
#                                  and several matrices may reference the
#                                  same one -- that is not one parameter
#                                  appearing twice
#   a PARS label, outside PARS     is a reference to the PARS cell that
#                                  declares it; the referencing cell's own
#                                  transform column is discarded when the
#                                  reference is rewritten, so it says nothing
#                                  about the parameter
#   'stationary'                   marks an initial condition ctFit rewrites
#                                  (`.ctStationaryElements`)
#
# and an expression is none. Only the declaring cell holds the parameter, so
# only it carries the parameter's transform, random effect and predictor
# effects: ctModel() gives the other free cells no random or predictor effect,
# and a reference keeps its own matrix's default transform and sdscale, which
# nothing reads -- a parameter's fields are read off the cell that holds it
# (`.ctParamRows()`). Two PARS cells sharing one label are co-holders, which they are --
# that is the equality constraint inside PARS. Exempting every PARS label
# instead, as a first attempt did, hid a disagreement between them.
.ctSpecHoldsParameter <- function(ctspec, latentNames, TDpredNames,
    parslabels = .ctSpecParsLabels(ctspec)) {
  simplename <- !is.na(ctspec$param) & is.na(ctspec$value) &
    !grepl('\\W', gsub('.', '', ctspec$param, fixed = TRUE))
  isref <- ctspec$param %in% c(latentNames, TDpredNames, 'stationary') |
    (ctspec$param %in% parslabels & !(ctspec$matrix %in% 'PARS'))
  simplename & !is.na(isref) & !isref
}

# A free cell that holds no parameter of its own takes no random or predictor
# effect: the cells of the parameters it reads say whether those have them.
# Nothing downstream reads one on it -- `.ctModelMatSetup()` gives such a cell
# none -- so a flag there, whether ctModel()'s default or set by hand, is
# dropped: by ctModel() as it builds the model, and by `.ctResolveLevels()`
# wherever a model is read, so `intoverpop = 'auto'`, RAWPOPVAR and
# T0VARredundancies() see what the filter fits. `columns` are the level
# columns to clear; a predictor column keeps its type, since the augmented
# route's `type.convert` turns them logical. A fixed cell is left as it is:
# every reader already treats it as not varying, and a named parameter given a
# value by hand keeps its flag so the fit can say it cannot vary.
.ctSpecDropNoParameterFlags <- function(ctspec, latentNames, TDpredNames,
    columns = 'indvarying') {
  noparameter <- !is.na(ctspec$param) & is.na(ctspec$value) &
    !.ctSpecHoldsParameter(ctspec, latentNames, TDpredNames)
  if (!any(noparameter)) return(ctspec)
  for (cl in intersect(columns, names(ctspec))) ctspec[[cl]][noparameter] <- FALSE
  for (cl in grep('_effect$', names(ctspec), value = TRUE)) {
    ctspec[[cl]][noparameter] <- if (is.logical(ctspec[[cl]])) FALSE else 'FALSE'
  }
  ctspec
}

# The row of a model's `pars` that holds each named parameter, where its
# transform, sdscale and flags are read. A name sits in more than one cell
# where a PARS label is referred to elsewhere, and matched by name alone the
# cell first in the table answered: a stated mean of 2 on a PARS parameter
# that a MANIFESTMEANS cell refers to came out raw 0.2, through that cell's
# `10 * param`. A name no free cell holds -- a parameter given a value by
# hand, a state -- falls back to its first row, as before.
.ctParamRows <- function(model, names) {
  pars <- model[['pars']]
  held <- which(.ctSpecHoldsParameter(pars, model[['latentNames']],
    model[['TDpredNames']]))
  rows <- held[match(names, pars$param[held])]
  other <- is.na(rows)
  rows[other] <- match(names[other], pars$param)
  rows
}

.ctSpecCellName <- function(ctspec, i) {
  paste0(ctspec$matrix[i], '[', ctspec$row[i], ',', ctspec$col[i], ']')
}

# A transform is a function of `param`, the parameter's raw value, and nothing
# else. `DRIFT = 'dr | -log1p_exp(param) * (1 + eta^2)'` names a state in one,
# and stopped in the search for the transform's shape with `object 'eta' not
# found`. The cell can be written, with the parameter in PARS.
.ctCheckTransformNames <- function(model) {
  pars <- model$pars
  for (i in which(is.na(pars$value) & !is.na(pars$transform))) {
    transform <- as.character(pars$transform[i])
    reads <- setdiff(trimws(sub('[[]$', '', grep('[(]$', unlist(regmatches(transform,
      gregexpr(.ctSpecNameRE, transform, perl = TRUE))), value = TRUE, invert = TRUE))),
      c('param', 'pi', 'rowi'))
    if (!length(reads)) next
    name <- as.character(pars$param[i])
    stop(.ctSpecCellName(pars, i), ': the transform of ', name, ' uses ',
      paste(reads, collapse = ', '), '. A transform can use only param. Name ',
      'the parameter in PARS and write the cell as an expression: PARS = "',
      name, '", ', pars$matrix[i], ' = "', gsub('\\bparam\\b', name, transform,
        perl = TRUE), '".', call. = FALSE)
  }
}

# ---------------------------------------------------------------------------

.ctCheckModelSpec <- function(ctspec, latentNames, manifestNames, TDpredNames,
  TIpredNames) {

  for (i in seq_len(nrow(ctspec))) {
    p <- ctspec$param[i]
    if (is.na(p) || !nzchar(trimws(p))) next
    p <- trimws(p)
    cell <- .ctSpecCellName(ctspec, i)

    # --- a word R reserves, read as a parameter name ----------------------
    #
    # `TRUE` in a cell became a free parameter called TRUE, and FALSE and NULL
    # likewise -- nothing a user writing them could have meant, and not a name
    # an expression can then refer to.
    if (p %in% c('TRUE', 'FALSE', 'NULL')) {
      stop(cell, ' is "', p, '", which is a reserved word in R, not a number ',
        'or a parameter name. Write a number for a fixed cell, or give the ',
        'parameter a name.', call. = FALSE)
    }

    # --- a bare latent or tdpred name -------------------------------------
    #
    # The whole cell is one name and that name belongs to a state or a tdpred.
    # Read as a parameter name it is a free parameter; read as a reference it
    # is that state's current value, and ctsem takes the second reading. The
    # two are entirely different models -- on a one-latent example, 27
    # parameters against 11 -- and nothing said which was built. An expression
    # (`eta1 * dr`) is unambiguous and says nothing here; only a cell that is
    # exactly a name is caught.
    # In PARS the same text is refused outright. A PARS cell is there to
    # declare a parameter, so a bare name reads as the declaration -- taking
    # it as a state reference instead is not a model anyone wants, and the
    # cell's label then collides with the state name everywhere else too.
    inpars <- identical(as.character(ctspec$matrix[i]), 'PARS')
    if (p %in% latentNames) {
      hint <- paste0(cell, ' is the latent state name "', p, '", so the cell ',
        'takes that state\'s value rather than being a free parameter. Write ',
        'state[', match(p, latentNames), '] if that is what you meant',
        if (inpars) ', or as part of an expression' else
          ' -- it builds the same model without this warning',
        ', or give the parameter a name of its own.')
      if (inpars) stop(hint, call. = FALSE) else warning(hint, call. = FALSE)
      next
    }
    if (p %in% TDpredNames) {
      hint <- paste0(cell, ' is the time dependent predictor name "', p,
        '", so the cell takes that predictor\'s value rather than being a ',
        'free parameter. Write tdpreds[rowi, ', match(p, TDpredNames),
        '] if that is what you meant, or give the parameter a name of its own.')
      if (inpars) stop(hint, call. = FALSE) else warning(hint, call. = FALSE)
      next
    }

    # --- a bare name for something a cell cannot reference ----------------
    #
    # A latent or tdpred name at least becomes the reference the user probably
    # wanted. These do not: the cell stays an ordinary free parameter that
    # merely happens to share a name, so the model builds, fits, and reports a
    # parameter called `age` next to a time independent predictor called `age`.
    # Nothing is numerically wrong; nothing asked for is delivered either.
    if (p %in% TIpredNames) {
      hint <- paste0(cell, ' is the time independent predictor name "', p,
        '", so the cell takes that subject\'s value of it rather than being a ',
        'free parameter. Write tipreds[', match(p, TIpredNames),
        '] if that is what you meant; to let "', p, '" predict a parameter ',
        'instead, name it in the cell\'s tipreds field.')
      if (inpars) stop(hint, call. = FALSE) else warning(hint, call. = FALSE)
      next
    }
    if (p %in% manifestNames) {
      warning(cell, ' is "', p, '", which is also a manifest variable of this ',
        'model. The cell is a free parameter of that name, not a reference to ',
        'the observation -- a cell cannot reference one. Reference the latent ',
        'state it loads on instead.', call. = FALSE)
      next
    }
    if (p %in% c('dt', 'time')) {
      warning(cell, ' is "', p, '". The cell is a free parameter of that name; ',
        'the time interval is not available to a matrix cell, so nothing here ',
        'varies with it. Discrete time effects over an interval come from the ',
        'continuous time parameters, not from writing the interval into a ',
        'cell.', call. = FALSE)
      next
    }

    # --- an expression naming something undeclared ------------------------
    #
    # A compound cell becomes a *calculation* in the generated program, and it
    # is resolved by name against the latent states, the time dependent
    # predictors and the PARS cells. Nothing else introduces a name: writing a
    # fresh one inside an expression does not declare it. Measured across the
    # matrices, `DRIFT = matrix('-exp(zz)*eta1')` with no PARS cell for `zz`
    # dies at ctFit() with `object 'zz' not found`, and so do the same shapes
    # in LAMBDA, DIFFUSION, MANIFESTMEANS, CINT and TDPREDEFFECT. The one that
    # does not is worse: `DRIFT = matrix('-log1p(exp(zz))*(1+TD1)')` builds and
    # `zz` is simply not a parameter, so the cell is not what it looks like.
    #
    # Declared in a PARS cell, every one of those works. So the rule is that
    # each name has to be declared, and PARS is where a parameter for an
    # expression gets declared.
    #
    # An expression with no names at all is caught separately, since there is
    # nothing to report as undeclared: `'2/3'` becomes a free parameter whose
    # label is the text and whose transform is built from NA, reaching the
    # backend as the unfinished string "99999 + 99999*".
    if (grepl('\\W', gsub('.', '', p, fixed = TRUE))) {
      declared <- c(latentNames, TDpredNames, TIpredNames,
        .ctSpecParsLabels(ctspec), 'state', 'tdpreds', 'tipreds', 'PARS',
        'param', 'rowi')
      bare <- .ctSpecBareNames(p)
      undeclared <- setdiff(bare, declared)
      if (length(undeclared)) {
        # Some of these are not names a PARS cell could supply. Saying so is
        # the point -- `dt` reads as "scaled by the interval", and a cell has
        # no interval, so telling the user to declare a parameter called dt
        # would send them the wrong way entirely.
        why <- character(0)
        for (nm in undeclared) {
          if (nm %in% c('dt', 'time')) {
            why <- c(why, paste0('"', nm, '" is the time interval, which a ',
              'cell cannot see -- an interval effect comes from the ',
              'continuous time parameters, not from a cell'))
          } else if (nm %in% manifestNames) {
            why <- c(why, paste0('"', nm, '" is a manifest variable, which a ',
              'cell cannot see -- reference the latent state it loads on'))
          }
        }
        fixable <- setdiff(undeclared, c('dt', 'time', manifestNames))
        stop(cell, ' is the expression "', p, '", which uses ',
          paste0('"', undeclared, '"', collapse = ', '),
          if (length(undeclared) > 1) ' -- none of which are declared'
            else ' -- which is not declared',
          ' by this model. Writing a name inside an expression does not ',
          'declare it: a name has to be a latent state, a time dependent or ',
          'time independent predictor, or a parameter given a PARS cell. ',
          if (length(why)) paste0('Note that ',
            paste(why, collapse = ', and '), '. ') else '',
          if (length(fixable)) paste0('Add PARS = c(\'', fixable[1],
            '\') and the expression works as written; to transform a single ',
            'parameter and nothing else, the second field is shorter: "',
            fixable[1], '|-exp(param)".') else '',
          call. = FALSE)
      }
      # s() in RESPONSE is a curve in the item's recorded value, which the
      # cell does not name.
      computable <- grepl('[', p, fixed = TRUE) || length(bare) > 0 ||
        grepl(.CT_STATESMOOTH_RE, p, perl = TRUE)
      if (!computable) {
        # A decimal comma is the likeliest way to get here, and the generic
        # message did not say what was wrong with "0,5".
        comma <- grepl('^[-+]?[0-9]*,[0-9]+$', p)
        stop(cell, ' is the expression "', p, '", which names nothing at all, ',
          'so there is nothing for it to be computed from. For a fixed cell, ',
          'write the number itself',
          if (comma) paste0(' with a decimal point: ', sub(',', '.', p, fixed = TRUE)),
          '.', call. = FALSE)
      }
    }
  }

  # --- an index that is outside the thing it indexes ---------------------
  #
  # `state[9]` in a one-latent model and `PARS[2,2]` against a 1x1 PARS both
  # reported "subscript out of bounds" from inside the matrix unfolding, which
  # names neither the cell nor the bound. The reference is the user's text, so
  # this is the place that can still say where it came from.
  nlatent <- length(latentNames)
  parsrows <- which(ctspec$matrix %in% 'PARS')
  parsdim <- if (length(parsrows)) c(max(ctspec$row[parsrows]),
    max(ctspec$col[parsrows])) else c(0L, 0L)
  for (i in seq_len(nrow(ctspec))) {
    p <- ctspec$param[i]
    if (is.na(p) || !grepl('[', p, fixed = TRUE)) next
    cell <- .ctSpecCellName(ctspec, i)
    for (ref in regmatches(p,
      gregexpr('\\bstate[[:space:]]*\\[[[:space:]]*[0-9]+[[:space:]]*\\]',
        p))[[1]]) {
      k <- as.integer(gsub('[^0-9]', '', ref))
      if (k > nlatent || k < 1L) {
        stop(cell, ' references ', ref, ', but the model has ', nlatent,
          ' latent state', if (nlatent == 1) '' else 's', ' (',
          paste(latentNames, collapse = ', '), ').', call. = FALSE)
      }
    }
    for (ref in regmatches(p,
      gregexpr(paste0('\\bPARS[[:space:]]*\\[[[:space:]]*[0-9]+[[:space:]]*,',
        '[[:space:]]*[0-9]+[[:space:]]*\\]'), p))[[1]]) {
      rc <- as.integer(strsplit(gsub('[^0-9,]', '', ref), ',', fixed = TRUE)[[1]])
      if (!length(parsrows)) {
        stop(cell, ' references ', ref, ', but the model has no PARS matrix. ',
          'Give ctModel() a PARS argument declaring the parameters the ',
          'expression needs, and refer to them by the names you give them.',
          call. = FALSE)
      }
      if (rc[1] > parsdim[1] || rc[2] > parsdim[2]) {
        stop(cell, ' references ', ref, ', but PARS is ', parsdim[1], 'x',
          parsdim[2], '.', call. = FALSE)
      }
    }
  }

  # --- which cells actually hold a parameter -----------------------------
  #
  # The three checks below aggregate over cells that name the same parameter,
  # so they need to know which cells *hold* one (`.ctSpecHoldsParameter()`).
  holds <- .ctSpecHoldsParameter(ctspec, latentNames, TDpredNames)

  # --- one parameter, two different transforms ---------------------------
  #
  # Repeating a name is the equality constraint: the cells hold one parameter,
  # one raw value, one random effect. The transform, though, stays per cell --
  # so two cells naming the same parameter can turn that one raw value into
  # two different numbers, and there is no answer to "what is this parameter's
  # value" or "what does its population sd mean".
  #
  # The reachable ways in are wider than writing two transforms out. Only the
  # first of these states a transform at all:
  #
  #   MANIFESTMEANS = c('mm|exp(param)', 'mm|log(param)')   exp vs log
  #   MANIFESTMEANS = c('mm|exp(param)', 'mm')              exp vs the default
  #   DRIFT = matrix('a', 2, 2)                             the diagonal default
  #                                                         is negative-bounded
  #                                                         and the off-diagonal
  #                                                         is identity
  #   DRIFT[1,1] = 'p' with DIFFUSION[1,1] = 'p'            negative vs positive
  #
  # The third is a plausible thing to write -- "constrain every drift cell to
  # one parameter" -- and it silently produced a negative-bounded number in
  # the diagonal cells and the raw value in the off-diagonal ones.
  #
  # So the rule is about the resolved transform rather than about what was
  # written: cells sharing a name must resolve to the same one. Two drift
  # diagonals sharing a name still work, because their defaults agree, and so
  # does a T0MEANS cell sharing with a MANIFESTMEANS cell.
  for (nm in unique(ctspec$param[holds])) {
    rows <- which(holds & ctspec$param %in% nm)
    if (length(rows) < 2) next
    tf <- ctspec$transform[rows]
    # Compared without whitespace: a default resolved here and the same
    # transform written into a cell by hand -- or copied from model$pars --
    # can differ only in spacing, and are one transform.
    tfn <- gsub('\\s+', '', tf)
    if (length(unique(tfn)) < 2) next

    # One cell per distinct transform, at most two. Showing the first two
    # *cells* instead would often show two that agree -- `DRIFT = matrix('a',
    # 2, 2)` has four cells and two transforms -- which reads as a
    # contradiction of the sentence above it. Two is enough to see the
    # disagreement, and a whole constrained matrix would otherwise fill the
    # message.
    shown <- rows[!duplicated(tfn)][1:2]
    where <- vapply(shown, function(r) paste0(.ctSpecCellName(ctspec, r),
      ' as ', ctspec$transform[r]), character(1))
    ntf <- length(unique(tfn))
    more <- if (length(rows) > 2) paste0('\n  (', length(rows),
      ' cells name it, with ', ntf, ' different transforms)') else ''

    # The worked example uses each shown cell's own transform, with the
    # parameter's name where `param` stood, so it is the transform that cell
    # actually had rather than a plausible-looking stand-in.
    asexpr <- function(r) paste0(.ctSpecCellName(ctspec, r), " = '",
      gsub('\\bparam\\b', nm, ctspec$transform[r]), "'")

    allpars <- all(ctspec$matrix[rows] %in% 'PARS')
    stop('Parameter "', nm, '" is declared by cells that transform it ',
      'differently:\n  ', paste(where, collapse = '\n  '), more,
      '\nThose cells are one parameter -- one raw value and one random ',
      'effect -- so a single transform has to apply to all of them; there is ',
      'otherwise no answer to what the parameter is, or what its population ',
      'standard deviation means. ',
      if (allpars) paste0('Declare "', nm, '" in one PARS cell rather than ',
        'two, and use its name in the cells that need it.') else
      paste0('Either give every cell the same transform explicitly, or ',
        'declare "', nm, '" in one additional PARS cell -- PARS = c(\'', nm,
        '\') -- and then use its name in an expression wherever it is needed, ',
        'e.g. ', asexpr(shown[1]), ' and ', asexpr(shown[2]),
        '. One parameter then serves cells that need different transforms, ',
        'and each transform is stated where it applies.'), call. = FALSE)
  }

  # --- one parameter, two different sdscales -----------------------------
  #
  # Repeating a name is ctsem's equality constraint, so the cells are one
  # parameter and it has one population sd prior. Two cells asking for
  # different scales is resolved by position -- whichever row is reached first
  # -- so the same model with its cells written in the other order gets a
  # different prior, and nothing reports which was used.
  for (nm in unique(ctspec$param[holds])) {
    rows <- which(holds & ctspec$param %in% nm)
    if (length(rows) < 2) next
    scales <- unique(ctspec$sdscale[rows][!is.na(ctspec$sdscale[rows])])
    if (length(scales) > 1) {
      warning('Parameter "', nm, '" is given sdscale ',
        paste(scales, collapse = ' and '), ' by different cells (',
        paste(vapply(rows, function(r) .ctSpecCellName(ctspec, r),
          character(1)), collapse = ', '),
        '). Those cells are one parameter, so it has one prior scale: ',
        ctspec$sdscale[rows[1]], ' is used, from the first cell. Set the same ',
        'sdscale in every cell that names it.', call. = FALSE)
    }
  }

  # --- one parameter, two different sets of predictor effects ------------
  #
  # A predictor effect displaces the *raw* parameter, and `TIPREDEFFECTsetup`
  # is indexed by parameter rather than by cell, so "age affects this cell but
  # not that one" cannot be represented for cells that are one parameter. It
  # was accepted anyway and resolved by position: measured,
  # `MANIFESTMEANS = c('mm||||age', 'mm||||sex')` and the same two cells in the
  # other order produce different sets of estimated effects.
  effectcols <- if (length(TIpredNames)) paste0(TIpredNames, '_effect') else
    character(0)
  effectcols <- intersect(effectcols, names(ctspec))
  if (length(effectcols)) {
    for (nm in unique(ctspec$param[holds])) {
      rows <- which(holds & ctspec$param %in% nm)
      if (length(rows) < 2) next
      stated <- vapply(rows, function(r) paste(
        .ctTipredEffectSpec(ctspec[r, effectcols]), collapse = ', '),
        character(1))
      if (length(unique(stated)) < 2) next
      shown <- rows[!duplicated(stated)][1:2]
      stop('Parameter "', nm, '" is declared by cells that give it different ',
        'time independent predictor effects:\n  ',
        paste(vapply(shown, function(r) paste0(.ctSpecCellName(ctspec, r),
          ' as ', paste0(sub('_effect$', '', effectcols), '=',
            .ctTipredEffectSpec(ctspec[r, effectcols]), collapse = ', ')),
          character(1)), collapse = '\n  '),
        if (length(rows) > 2) paste0('\n  (', length(rows),
          ' cells name it)') else '',
        '\nAn effect displaces the parameter itself, not one cell of it, so ',
        'the cells that are one parameter cannot differ here -- which of them ',
        'was used depended on the order they were written in. State the same ',
        'effects in every cell that names "', nm, '", or give the cells ',
        'different parameter names.', call. = FALSE)
    }
  }

  # --- one effect name, two different transforms -------------------------
  #
  # Naming an effect constrains the parameters that carry it to one
  # coefficient (`.ctTipredEffectKey()`). That coefficient displaces each
  # parameter's raw value equally, so what it does on the natural scale is the
  # same for all of them only when their transforms are the same. Where they
  # differ there is one number and two meanings, and nothing a summary or a
  # plot could report as "the effect".
  if (length(effectcols)) {
    for (ci in seq_along(effectcols)) {
      spec <- .ctTipredEffectSpec(ctspec[[effectcols[ci]]])
      label <- .ctTipredEffectLabel(spec)
      for (nm in unique(label[!is.na(label) & holds])) {
        rows <- which(holds & !is.na(label) & label %in% nm)
        pars <- unique(ctspec$param[rows])
        if (length(pars) < 2) next
        tf <- ctspec$transform[rows][!duplicated(ctspec$param[rows])]
        if (length(unique(tf)) < 2) next
        shown <- rows[!duplicated(ctspec$transform[rows])][1:2]
        stop('The ', sub('_effect$', '', effectcols[ci]), ' effect named "',
          nm, '" is shared by parameters that are transformed differently:\n  ',
          paste(vapply(shown, function(r) paste0('"', ctspec$param[r],
            '" in ', .ctSpecCellName(ctspec, r), ', as ',
            ctspec$transform[r]), character(1)), collapse = '\n  '),
          '\nOne coefficient displaces every parameter that carries it by the ',
          'same amount on the raw scale, so it only means one thing where the ',
          'transforms agree -- here it would mean something different for each, ',
          'and there is no single effect for a summary or a plot to report. ',
          'Share the name only between parameters with the same transform, or ',
          'let each have its own effect by writing a bare predictor name.',
          call. = FALSE)
      }
    }
  }

  # --- sdscale where nothing varies --------------------------------------
  #
  # sdscale multiplies the prior on a population standard deviation, so it
  # means nothing for a parameter that has no population distribution. It was
  # accepted and dropped.
  for (i in which(holds)) {
    sd <- ctspec$sdscale[i]
    if (is.na(sd) || sd == 1) next
    # TRUE or level names vary somewhere; only FALSE, or nothing, does not.
    iv <- toupper(trimws(as.character(ctspec$indvarying[i])))
    anyvary <- !is.na(iv) && nzchar(iv) && !iv %in% c('FALSE', 'F')
    if (!anyvary) {
      warning(.ctSpecCellName(ctspec, i), ' sets sdscale ', sd,
        ' but the parameter does not vary over subjects, so there is no ',
        'population standard deviation for it to scale. Set indvarying (TRUE, ',
        'or the id levels it varies at) as well, or drop the sdscale.', call. = FALSE)
    }
  }

  invisible(NULL)
}
