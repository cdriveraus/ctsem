# A model with time independent predictors and no effect of any of them warns
# (.ctTipredNoEffectsWarning()). Tests whose models carry predictors for some
# other reason, such as the data columns they require, leave that warning out
# and keep any other.
without_tipred_warning <- function(expr) withCallingHandlers(expr,
  ctTipredNoEffects = function(w) invokeRestart('muffleWarning'))
