# The two structure panels added in 4.0.0 when the ctFitCheck() dashboard was
# removed and what was worth keeping in it moved into ctPostPredPlots().
#
# MeanTrajectory restores a panel lost when the two posterior predictive
# functions were merged in 201e8305. Its predecessor grouped by exact Time,
# which gives one observation per group -- and so a zero-width band and a
# "mean" that is the raw data -- for anything but a balanced panel, so the
# restored version bins time.
#
# LaggedCovariance is ctFitCheckCov() rendered as dashboard panels. The point
# of asserting on it here is that the panel and a direct ctFitCheckCov() call
# give the SAME numbers, rather than the panel quietly recomputing something
# adjacent.

test_that("both new panels are in the structure family and in 'all'", {
  expect_true(all(c("MeanTrajectory", "LaggedCovariance") %in%
      ctsem:::.ctPostPredGroups$structure))
  expect_true(all(c("MeanTrajectory", "LaggedCovariance") %in%
      ctsem:::.ctPostPredResolvePanels("all")))
  # And they are addressable individually, which is how a caller skips the
  # lagged covariance computation.
  expect_identical(ctsem:::.ctPostPredResolvePanels("MeanTrajectory"),
    "MeanTrajectory")
})

test_that("MeanTrajectory bands the mean and the data separately, on observed rows only (stan)", {
  skip_on_cran()
  withr::local_pdf(NULL)
  set.seed(3)
  f <- suppressMessages(ctGenerateFromFit(ctstantestfit, nsamples = 20, cores = 1))

  p <- suppressWarnings(suppressMessages(
    ctPostPredPlots(f, panels = "MeanTrajectory", timebins = 10)))
  expect_named(p, "MeanTrajectory")
  d <- data.table::as.data.table(p$MeanTrajectory$data)
  expect_true(all(c("variable", "Bin", "TimeMid", "n", "Observed",
    "MeanLo", "MeanMid", "MeanHi", "ObsLo", "ObsHi") %in% names(d)))

  # Ten bins per variable, or fewer where time has too few distinct values to
  # cut that finely.
  expect_true(all(d[, .N, by = variable]$N <= 10))
  expect_true(all(d[, .N, by = variable]$N >= 2))

  # The two bands are different quantities and the panel is pointless if they
  # are not: the sampling distribution of a bin mean is narrower than the
  # spread of the observations it averages.
  expect_true(all(d$MeanHi - d$MeanLo > 0))
  expect_true(all(d$MeanHi - d$MeanLo <= d$ObsHi - d$ObsLo))
  expect_lt(median(d$MeanHi - d$MeanLo), median(d$ObsHi - d$ObsLo) / 2)

  # Both sides average exactly the rows that were observed. Generated values
  # exist for every row including the missing ones, so a model mean taken over
  # more rows than the observed mean would not be a comparison -- and the
  # per-observation dedup matters too, since the long table holds each observed
  # value once per draw.
  dd <- suppressMessages(ctPostPredData(f))
  nobs <- nrow(unique(dd[is.finite(dd$obsValue), c("variable", "row")]))
  expect_identical(sum(d$n), nobs)

  # The time axis is a property of the observation schedule, not of how many
  # draws the fit carries. dat holds each row once per draw, so binning it
  # directly put the bin edges -- and with them the plotted x positions and the
  # bin counts -- at the mercy of nsamples.
  p6 <- suppressWarnings(suppressMessages(
    ctPostPredPlots(f, panels = "MeanTrajectory", timebins = 10, nsamples = 6)))
  d6 <- data.table::as.data.table(p6$MeanTrajectory$data)
  data.table::setorder(d6, variable, Bin)
  dsorted <- data.table::copy(d); data.table::setorder(dsorted, variable, Bin)
  expect_identical(d6$n, dsorted$n)
  expect_equal(d6$TimeMid, dsorted$TimeMid)
  expect_equal(d6$Observed, dsorted$Observed)

  # The band is on the right scale: for a model fitted to this data most bin
  # means should land inside their own 95% interval. Loose, because it is a
  # sanity check on the reference rather than a calibration test -- that is
  # what the IntervalCoverage and PIT panels are for.
  inside <- d$Observed >= d$MeanLo & d$Observed <= d$MeanHi
  expect_gt(mean(inside), 0.6)
})

test_that("MeanTrajectory's observed means are the data's own, per time bin (stan)", {
  skip_on_cran()
  withr::local_pdf(NULL)
  set.seed(4)
  f <- suppressMessages(ctGenerateFromFit(ctstantestfit, nsamples = 10, cores = 1))
  p <- suppressWarnings(suppressMessages(
    ctPostPredPlots(f, panels = "MeanTrajectory", timebins = 5)))
  d <- data.table::as.data.table(p$MeanTrajectory$data)

  # Recompute the observed side independently, from the fit's own long data
  # rather than from ctPostPredData(), binning the same way. This is the check
  # that would catch the panel averaging generated values into the observed
  # line, or binning one side on a different axis from the other.
  long <- data.table::as.data.table(ctsem:::.ctFitLongData(ctstantestfit))
  tname <- ctstantestfit$ctstanmodelbase$timeName
  for (v in c("Y1", "Y2")) {
    x <- long[is.finite(get(v)), .(t = get(tname), y = get(v))]
    x[, Bin := ctsem:::.ctPostPredBin(t, 5)]
    ref <- x[, .(Observed = mean(y), TimeMid = mean(t), n = .N), by = Bin]
    got <- d[variable == v]
    data.table::setorder(ref, Bin)
    data.table::setorder(got, Bin)
    expect_equal(got$Observed, ref$Observed)
    expect_equal(got$TimeMid, ref$TimeMid)
    expect_identical(got$n, ref$n)
  }
})

test_that("LaggedCovariance panels are ctFitCheckCov's own numbers (stan)", {
  skip_on_cran()
  withr::local_pdf(NULL)
  set.seed(5)
  # Generate once, so the panel and the direct call read the same draws and
  # the comparison is exact rather than approximate.
  f <- suppressMessages(ctGenerateFromFit(ctstantestfit, nsamples = 8, cores = 1))

  p <- suppressWarnings(suppressMessages(
    ctPostPredPlots(f, panels = "LaggedCovariance", lags = 0:3, lagcor = TRUE)))
  expect_setequal(names(p), c("LaggedCovariance_Y1", "LaggedCovariance_Y2"))
  expect_true(all(vapply(p, inherits, logical(1), "ggplot")))

  direct <- suppressWarnings(suppressMessages(ctFitCheckCov(f, cor = TRUE,
    plot = FALSE, lags = 0:3, variables = c("Y1", "Y2"))))
  panel <- data.table::as.data.table(p$LaggedCovariance_Y1$data)
  ref <- data.table::as.data.table(direct)[rowvar == "Y1" & lag <= 3]
  data.table::setorder(panel, colvar, lag)
  data.table::setorder(ref, colvar, lag)
  expect_equal(panel$empirical, ref$empirical)
  expect_equal(panel$q025, ref$q025)
  expect_equal(panel$q975, ref$q975)

  # lagcor=FALSE is covariances, and the axis label says so -- an argument
  # accepted and then ignored is the trap this package has had before.
  pc <- suppressWarnings(suppressMessages(
    ctPostPredPlots(f, panels = "LaggedCovariance", lags = 0:1, lagcor = FALSE)))
  expect_match(pc$LaggedCovariance_Y1$labels$y, "^Covariance with")
  expect_match(p$LaggedCovariance_Y1$labels$y, "^Correlation with")

  # Same colour convention as every other panel in this dashboard -- model
  # blue, observed black. ctFitCovCheckPlot() drew the empirical value in red
  # and the model in black, which is the reverse of it, and the reverse of the
  # panels this one now sits beside.
  built <- ggplot2::ggplot_build(p$LaggedCovariance_Y1)
  drawn <- unique(unlist(lapply(built$data, function(z) as.character(z$colour))))
  expect_true(all(c("#111111", "#2166AC") %in% drawn))

  # A correlation with itself at lag 0 is 1 by construction; a covariance is
  # not. Cheap confirmation that the two calls really differ in the numbers
  # and not only in the label.
  pcd <- data.table::as.data.table(pc$LaggedCovariance_Y1$data)
  expect_equal(panel[colvar == "Y1" & lag == 0]$empirical, 1)
  expect_false(isTRUE(all.equal(pcd[colvar == "Y1" & lag == 0]$empirical, 1)))
})

# ValueByTime and ValueByOccasion: the model's central intervals at each time,
# with the observed mean and outer interval smoothed the same way.

test_that("the panel smoother recovers a known mean and quantiles, to the edges", {
  # A linear trend with normal noise: the mean and quantiles at each x are
  # known. Local linear means and quantiles of the deviations follow the
  # trend to the first and last x, where a local average would bend it.
  set.seed(1)
  x <- rep(0:20, each = 200)
  y <- 2 + .5 * x + rnorm(length(x))
  grid <- seq(0, 20, length.out = 41)
  s <- ctsem:::.ctPostPredSmooth(x, y, grid, h = 1, probs = c(.025, .975))
  expect_equal(s$mean, 2 + .5 * grid, tolerance = .1, scale = 1)
  expect_equal(s$q[, 1], 2 + .5 * grid - 1.96, tolerance = .25, scale = 1)
  expect_equal(s$q[, 2], 2 + .5 * grid + 1.96, tolerance = .25, scale = 1)
  expect_true(all(s$eff > 400)) # about 447 at the edges, 700 inside
})

test_that("ValueByTime shows nested model intervals and the observed lines (stan)", {
  skip_on_cran()
  withr::local_pdf(NULL)
  set.seed(7)
  f <- suppressMessages(ctGenerateFromFit(ctstantestfit, nsamples = 20, cores = 1))
  p <- suppressWarnings(suppressMessages(
    ctPostPredPlots(f, panels = c("ValueByTime", "ValueByOccasion"),
      variables = "Y1")))
  expect_setequal(names(p), c("ValueByTime_Y1", "ValueByOccasion_Y1"))
  built <- ggplot2::ggplot_build(p$ValueByTime_Y1)
  ribbons <- data.table::as.data.table(built$data[[1]])
  expect_true(all(ribbons$ymax >= ribbons$ymin))
  # Three bands, each within the next wider one at every grid value.
  wide <- data.table::dcast(ribbons, x ~ group, value.var = "ymax")
  narrow <- data.table::dcast(ribbons, x ~ group, value.var = "ymin")
  widths <- as.matrix(wide[, -1]) - as.matrix(narrow[, -1])
  expect_equal(ncol(widths), 3L)
  ord <- order(colMeans(widths))
  expect_true(all(widths[, ord[1]] <= widths[, ord[2]] + 1e-12))
  expect_true(all(widths[, ord[2]] <= widths[, ord[3]] + 1e-12))
  # The observed lines are drawn, solid for the mean and dashed for the 95%.
  lines <- data.table::as.data.table(built$data[[3]])
  expect_setequal(unique(lines$linetype), c("solid", "dashed"))
  expect_match(p$ValueByTime_Y1$labels$subtitle, "outside the 95% interval")
})

test_that("the default panel set includes both, and each is skippable (stan)", {
  skip_on_cran()
  withr::local_pdf(NULL)
  set.seed(6)
  f <- suppressMessages(ctGenerateFromFit(ctstantestfit, nsamples = 6, cores = 1))

  all_p <- suppressWarnings(suppressMessages(ctPostPredPlots(f, lags = 0:2)))
  expect_true("MeanTrajectory" %in% names(all_p))
  expect_true(any(grepl("^LaggedCovariance_", names(all_p))))
  expect_true(all(vapply(all_p, inherits, logical(1), "ggplot")))

  # LogLik rides along in MeanTrajectory as it does in Density, since a mean
  # row log-likelihood over time is a quantity like any other.
  expect_true("LogLik" %in% as.character(all_p$MeanTrajectory$data$variable))

  cal <- suppressWarnings(suppressMessages(
    ctPostPredPlots(f, panels = "calibration")))
  expect_false(any(grepl("MeanTrajectory|LaggedCovariance", names(cal))))
})

# A density's bandwidth falls with the number of values, so the generated ones
# drew taller peaks than the observed at the same proportions.
test_that("Density shows a categorical variable as proportions (stan)", {
  skip_on_cran()
  withr::local_pdf(NULL)
  set.seed(6)
  f <- suppressMessages(ctGenerateFromFit(ctstantestfit, nsamples = 6, cores = 1))
  model <- .ctFitModelObject
  table_ <- .ctPostPredTable
  local_mocked_bindings(
    .ctFitModelObject = function(...) {
      m <- model(...)
      m$manifesttype <- c(2L, rep(0L, length(m$manifestNames) - 1L))
      m
    },
    .ctPostPredTable = function(...) {
      d <- table_(...)
      d[as.character(variable) == "Y1",
        `:=`(value = round(value), obsValue = round(obsValue))]
      d
    })
  p <- suppressWarnings(suppressMessages(ctPostPredPlots(f, panels = "Density")))$Density
  geoms <- vapply(p$layers, function(l) class(l$geom)[1], "")
  expect_setequal(geoms, c("GeomDensity", "GeomCol"))
  bars <- p$layers[[which(geoms == "GeomCol")]]$data
  expect_equal(unique(as.character(bars$variable)), "Y1")
  expect_false("Y1" %in% p$layers[[which(geoms == "GeomDensity")]]$data$variable)
  expect_equal(bars[, sum(m), by = DataType]$V1, c(1, 1))
  y <- round(as.numeric(f$data$Y[, "Y1"]))
  y <- y[y < 90]  # 99999 marks a missing value
  want <- prop.table(table(y))
  got <- bars[DataType == "Observed"][order(value)]
  expect_equal(got$m, as.numeric(want))
})


# The extreme-predictive guard (R/ctPlotView.R). A posterior predictive can be
# orders of magnitude wider than the data, and one draw in that tail otherwise
# sets the axis for the whole panel. The tests that matter are that it does
# nothing at all to an ordinary fit, that what it cuts it reports, and that the
# reference values it exists to protect are never the thing cut.

test_that("the view guard does nothing to an ordinary fit", {
  skip_on_cran()
  withr::local_pdf(NULL)
  set.seed(3)
  f <- suppressMessages(ctGenerateFromFit(ctstantestfit, nsamples = 20, cores = 1))
  d <- ctPostPredData(f, nsamples = 20)
  # Nothing to cut: a fit whose model tails sit a little outside its data is
  # left exactly as it was, which is what `slack` is for.
  expect_null(ctsem:::.ctPlotViews(d, "value", "obsValue"))
  # And with no views, every consumer is the identity rather than a no-op that
  # still rebuilds the table differently.
  expect_identical(ctsem:::.ctPlotViewClamp(d, NULL, c("value")), d)
  expect_identical(ctsem:::.ctPlotViewFilter(d, NULL, "value"), d)
  expect_null(ctsem:::.ctPlotViewNote(NULL))
})

test_that("the view guard keeps every reference value and cuts only the tail", {
  # A model column spanning four orders of magnitude against data that does
  # not: the shape a count with a wide linear predictor produces.
  set.seed(11)
  model <- c(rlnorm(4000, 2, 0.6), 4e5, 9e5)
  data <- rlnorm(200, 2, 0.6)
  v <- ctsem:::.ctPlotView(model, data)
  expect_false(is.null(v$limits))
  # The reference values are inside the view. This is the property the guard
  # exists to preserve -- clipping the data would misrepresent the comparison
  # rather than compress it.
  expect_gte(min(data), v$limits[1])
  expect_lte(max(data), v$limits[2])
  # What it cut, it counted, and the reach it reports is the real extreme.
  expect_gt(v$nout, 0)
  expect_equal(v$max, 9e5)
  expect_true(grepl("900,000", ctsem:::.ctPlotViewNote(
    data.table::data.table(variable = "Y1", lo = v$limits[1], hi = v$limits[2],
      nout = v$nout, maxout = v$max, n = v$n)), fixed = TRUE))
})

test_that("the view guard leaves a merely wide model alone", {
  set.seed(12)
  # Wide, but not pathologically so: within `slack`, so nothing is cut. A guard
  # that engaged here would be changing ordinary plots rather than saving
  # extreme ones, which is the line between this and a new default.
  expect_null(ctsem:::.ctPlotView(rnorm(4000, 0, 3), rnorm(200))$limits)
  expect_null(ctsem:::.ctPlotView(rlnorm(4000, 2, 0.6), rlnorm(200, 2, 0.6))$limits)
})

test_that("clamping moves a band to the edge and filtering removes it", {
  views <- data.table::data.table(variable = "Y1", lo = 0, hi = 100,
    nout = 1L, maxout = 5000, n = 10L)
  dt <- data.table::data.table(variable = "Y1", value = c(-20, 50, 5000))
  # Clamp keeps every row, so a point whose band runs off the axis keeps its
  # point; filter removes the row, which is what a density needs so the tail is
  # not piled onto the boundary as a spike the model does not have.
  expect_equal(ctsem:::.ctPlotViewClamp(dt, views, "value")$value, c(0, 50, 100))
  expect_equal(ctsem:::.ctPlotViewFilter(dt, views, "value")$value, 50)
  # A variable with no view is untouched by either.
  other <- data.table::data.table(variable = "Y2", value = c(-20, 5000))
  expect_equal(ctsem:::.ctPlotViewClamp(other, views, "value")$value, c(-20, 5000))
  expect_equal(ctsem:::.ctPlotViewFilter(other, views, "value")$value, c(-20, 5000))
})


# Grouping with by=. A term that reads only the design gives each row one
# group in every dataset. A term that reads an outcome is evaluated again on
# each generated dataset from that dataset's own values, so a generated row
# sits in the group its own value puts it in; copying the observed groups onto
# generated rows would compare, say, generated correct responses with observed
# errors.

.pp_by_stan <- function() fit_cached("postpred-by-stan", {
  set.seed(21)
  suppressMessages(ctGenerateFromFit(ctstantestfit, nsamples = 20, cores = 1))
})

.pp_label <- function(prefix, x) {
  out <- paste0(prefix, x)
  out[is.na(x)] <- NA_character_
  out
}

test_that("by on a design variable gives each row one group in every dataset (stan)", {
  skip_on_cran()
  withr::local_pdf(NULL)
  f <- .pp_by_stan()
  d <- suppressMessages(ctPostPredData(f, by = "TD1"))
  expect_true(all(c("Group", "obsGroup") %in% names(d)))
  expect_identical(d$Group, d$obsGroup)
  td <- ctsem:::.ctFitLongData(f)$TD1
  expect_identical(as.character(d$obsGroup), .pp_label("TD1: ", td[d$row]))
  groups <- levels(d$Group)
  expect_gt(length(groups), 1L)

  p <- suppressWarnings(suppressMessages(ctPostPredPlots(f, by = "TD1",
    variables = "Y1", lags = 0:2, panels = c("Density", "ValueByTime",
      "QuantileProbability", "LaggedCovariance"))))
  expect_setequal(names(p), c("Density", paste0("ValueByTime_Y1_", groups),
    "QuantileProbability_Y1", "LaggedCovariance_Y1"))
  for (g in p) expect_no_error(ggplot2::ggplot_build(g))
  expect_setequal(as.character(unique(p$Density$data$Group)), groups)

  # Each group is its own cell here, so its share is 1, and its observed
  # quantiles are those of its own rows.
  tab <- data.table::as.data.table(p$QuantileProbability_Y1$data)
  expect_true(all(tab$Share == 1))
  y <- ctsem:::.ctFitObservedY(f)[, "Y1"]
  for (g in groups) {
    yg <- y[is.finite(y) & .pp_label("TD1: ", td) %in% g]
    expect_equal(tab[Group == g]$Observed,
      unname(quantile(yg, c(.1, .3, .5, .7, .9))))
    expect_identical(unique(tab[Group == g]$n), length(yg))
  }
  expect_true(all(tab$QLo <= tab$QMid & tab$QMid <= tab$QHi))
})

test_that("a by term that reads an outcome is evaluated on each generated dataset (stan)", {
  skip_on_cran()
  withr::local_pdf(NULL)
  f <- .pp_by_stan()
  d <- suppressMessages(ctPostPredData(f, by = ~ I(Y1 > 5)))
  ctm <- ctsem:::.ctFitModelObject(f)
  gy <- matrix(f$generated$Y[, , which(ctm$manifestNames == "Y1")],
    nrow = dim(f$generated$Y)[1])
  yobs <- ctsem:::.ctFitObservedY(f)[, "Y1"]

  # Every row of a dataset, LogLik and Y2 included, takes the group of that
  # dataset's Y1 on the row; a row whose Y1 was not observed has none.
  above <- gy[cbind(d$sample, d$row)] > 5
  above[is.na(yobs[d$row])] <- NA
  expect_identical(as.character(d$Group), .pp_label("Y1 > 5: ", above))
  expect_identical(as.character(d$obsGroup),
    .pp_label("Y1 > 5: ", yobs[d$row] > 5))
  # The two differ on many rows, so this tells recomputing from copying.
  expect_gt(mean(d$Group != d$obsGroup, na.rm = TRUE), .05)

  # The panel's generated shares and quantiles are each dataset's own.
  p <- suppressWarnings(suppressMessages(ctPostPredPlots(f,
    panels = "QuantileProbability", variables = "Y1", by = ~ I(Y1 > 5))))
  tab <- data.table::as.data.table(p$QuantileProbability_Y1$data)
  seen <- is.finite(yobs)
  hi <- tab[Group == "Y1 > 5: TRUE"]
  expect_equal(unique(hi$Share), mean(yobs[seen] > 5))
  expect_equal(unique(hi$ShareMid), stats::median(rowMeans(gy[, seen] > 5)))
  expect_equal(hi[prob == .5]$QMid, stats::median(apply(gy[, seen], 1,
    function(z) quantile(z[z > 5], .5, names = FALSE))))
  expect_equal(hi[prob == .9]$Observed,
    unname(quantile(yobs[seen & yobs > 5], .9)))
})

test_that("QuantileProbability takes shares within the design's cells (stan)", {
  skip_on_cran()
  withr::local_pdf(NULL)
  f <- .pp_by_stan()
  p <- suppressWarnings(suppressMessages(ctPostPredPlots(f,
    panels = "QuantileProbability", variables = "Y1", by = ~ TD1 + I(Y1 > 5))))
  tab <- data.table::as.data.table(p$QuantileProbability_Y1$data)
  tab[, cell := sub(", Y1 > 5.*$", "", as.character(Group))]
  shares <- unique(tab[, .(cell, Group, Share)])
  expect_equal(shares[, sum(Share, na.rm = TRUE), by = cell]$V1,
    rep(1, data.table::uniqueN(shares$cell)))
  expect_true(all(tab$ShareLo <= tab$ShareMid & tab$ShareMid <= tab$ShareHi))
  expect_match(p$QuantileProbability_Y1$labels$subtitle, "rows with the same TD1")
  expect_identical(p$QuantileProbability_Y1$labels$x, "Share of rows")
})

test_that("bydata adds columns matched by id and time, and by refuses what it cannot group (stan)", {
  skip_on_cran()
  f <- .pp_by_stan()
  ctm <- ctsem:::.ctFitModelObject(f)
  idn <- ctm$subjectIDname
  tn <- ctm$timeName
  long <- ctsem:::.ctFitLongData(f)
  bd <- data.frame(long[[idn]], long[[tn]])
  names(bd) <- c(idn, tn)
  cut <- stats::median(bd[[tn]])
  bd$half <- ifelse(bd[[tn]] > cut, "late", "early")
  set.seed(2)
  bd <- bd[sample(nrow(bd)), ] # matched by id and time, not by order

  d <- suppressMessages(ctPostPredData(f, by = "half", bydata = bd))
  expect_identical(as.character(d$obsGroup),
    paste0("half: ", ifelse(long[[tn]][d$row] > cut, "late", "early")))

  expect_warning(suppressMessages(ctPostPredData(f, by = "half",
    bydata = bd[-1, ])), "have no row in bydata")
  expect_error(ctPostPredData(f, by = "half", bydata = bd[, c(idn, "half")]),
    "id and time")
  expect_error(ctPostPredData(f, by = "nosuch"), "not in the data")
  # A group per value of a continuous outcome is not a grouping.
  expect_error(ctPostPredData(f, by = ~ Y1), "takes [0-9]+ values")
})

# A choice and response time item: the panel splits by the boundary reached
# unless by already reads the item, and shows the response time.

.pp_ddm_data <- function(nsub = 6, ntrial = 50, a = 1.2, tau = 0.25,
    seed = 12) {
  set.seed(seed)
  do.call(rbind, lapply(seq_len(nsub), function(i) {
    x <- sample(c(-0.5, 0.5), ntrial, TRUE)
    v <- stats::rnorm(1, 1, 0.4) + 0.5 * x
    pos <- rep(a / 2, ntrial)
    time <- rep(0, ntrial)
    open <- rep(TRUE, ntrial)
    dt <- 1e-3
    while (any(open)) {
      pos[open] <- pos[open] + v[open] * dt + stats::rnorm(sum(open), 0, sqrt(dt))
      time[open] <- time[open] + dt
      open <- open & pos > 0 & pos < a
    }
    data.frame(id = i, time = seq_len(ntrial), x = x,
      rt = ifelse(pos >= a, 1, -1) * (time + tau))
  }))
}

.pp_ddm_generated <- function() fit_cached("postpred-ddm", {
  fit <- suppressWarnings(suppressMessages(ctFit(.pp_ddm_data(),
    ctModelDDM(name = "rt", drift = ~ x), cores = 2)))
  set.seed(3)
  suppressMessages(ctGenerateFromFit(fit, nsamples = 30))
})

test_that("QuantileProbability splits a choice-RT item by the boundary reached (julia)", {
  skip_without_julia()
  withr::local_pdf(NULL)
  f <- .pp_ddm_generated()
  rt <- ctsem:::.ctFitObservedY(f)[, "rt"]
  x <- ctsem:::.ctFitLongData(f)$x
  probs <- c(.1, .3, .5, .7, .9)

  p <- suppressWarnings(suppressMessages(ctPostPredPlots(f,
    panels = "QuantileProbability")))
  expect_named(p, "QuantileProbability_rt")
  expect_identical(p$QuantileProbability_rt$labels$y, "Response time (rt)")
  tab <- data.table::as.data.table(p$QuantileProbability_rt$data)
  expect_identical(levels(tab$Group), c("lower", "upper"))
  expect_equal(unique(tab[Group == "upper"]$Share), mean(rt > 0))
  expect_equal(tab[Group == "lower"]$Observed,
    unname(quantile(-rt[rt < 0], probs)))
  expect_true(all(tab$QLo > 0))

  # By condition: four groups, shares within each condition.
  p <- suppressWarnings(suppressMessages(ctPostPredPlots(f,
    panels = "QuantileProbability", by = "x")))
  tab <- data.table::as.data.table(p$QuantileProbability_rt$data)
  expect_identical(levels(tab$Group), c("x: -0.5, lower", "x: -0.5, upper",
    "x: 0.5, lower", "x: 0.5, upper"))
  for (xv in c(-0.5, 0.5)) {
    g <- paste0("x: ", xv, ", upper")
    expect_equal(unique(tab[Group == g]$Share), mean(rt[x == xv] > 0))
    expect_equal(tab[Group == g]$Observed,
      unname(quantile(rt[x == xv & rt > 0], probs)))
  }
  expect_match(p$QuantileProbability_rt$labels$subtitle, "rows with the same x")

  # A second condition: a panel for each of its values, the groups labelled
  # without it, shares within both conditions, and each quantile's cross on
  # its own bar, the quantiles side by side around the group's share.
  long <- ctsem:::.ctFitLongData(f)
  bd <- data.frame(id = long$id, time = long$time,
    half = ifelse(long$time > 25, "late", "early"))
  p <- suppressWarnings(suppressMessages(ctPostPredPlots(f,
    panels = "QuantileProbability", by = ~ x + half, bydata = bd)))
  g <- p$QuantileProbability_rt
  tab <- data.table::as.data.table(g$data)
  expect_identical(levels(tab$Panel), c("half: early", "half: late"))
  expect_identical(as.character(tab$Panel),
    sub("^x: [^,]+, (half: [a-z]+), .*$", "\\1", as.character(tab$Group)))
  shares <- unique(tab[, .(Group, Share, cell = sub(", [a-z]+$", "", Group))])
  expect_equal(shares[, sum(Share), by = cell]$V1, rep(1, 4))
  expect_s3_class(g$facet, "FacetWrap")
  text <- ggplot2::layer_data(g, 5)$label
  expect_length(text, nrow(shares))
  expect_false(any(grepl("half", text)))
  bars <- ggplot2::layer_data(g, 3)$x
  expect_equal(bars - ifelse(is.na(tab$Share), tab$ShareMid, tab$Share),
    (match(tab$prob, probs) - 3) * .006)
  crosses <- ggplot2::layer_data(g, 4)
  expect_equal(crosses$x[!is.na(crosses$y)], bars[!is.na(tab$Observed)])

  # A by term that reads the item replaces the split by the boundary.
  p <- suppressWarnings(suppressMessages(ctPostPredPlots(f,
    panels = "QuantileProbability", by = ~ I(rt > 0))))
  tab <- data.table::as.data.table(p$QuantileProbability_rt$data)
  expect_identical(levels(tab$Group), c("rt > 0: FALSE", "rt > 0: TRUE"))
  expect_true(all(tab$Observed > 0))
})

test_that("ctPostPredict() reads unnamed arguments in version 3's order", {
  # 3.11.1's ctPostPredict(fit, diffsize, jitter, wait, probs, datarows,
  # nsamples, resolution, plot): passed on as they stood, a 2 in second place
  # reached ctPostPredPlots() as panels = 2.
  seen <- NULL
  testthat::local_mocked_bindings(ctPostPredPlots = function(fit, panels = 'all',
    diffsize = 1, jitter = 0, wait = FALSE, datarows = 'all', nsamples = NA,
    resolution = 100, plot = FALSE) {
    seen <<- list(panels = panels, diffsize = diffsize, jitter = jitter,
      wait = wait, plot = plot)
    invisible(NULL)
  })
  ctPostPredict(list(), 2, 0.1)
  expect_equal(seen[c('panels', 'diffsize', 'jitter', 'plot')],
    list(panels = 'all', diffsize = 2, jitter = 0.1, plot = TRUE))
  # A named argument takes its own place, and the unnamed fill the rest.
  ctPostPredict(list(), 3, diffsize = 2)
  expect_equal(seen[c('diffsize', 'jitter')], list(diffsize = 2, jitter = 3))
})
