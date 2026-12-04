test_that("thinning restarts per subject and skips rows without outcomes", {
  subject <- c(rep(1, 5), rep(2, 4))
  observed <- c(FALSE, TRUE, FALSE, TRUE, TRUE, FALSE, TRUE, TRUE, TRUE)
  expect_equal(.ctWithheldOccasions(subject, observed, 2), c(4L, 8L))
  expect_equal(.ctWithheldOccasions(subject, observed, 1), integer())
  expect_equal(.ctWithheldOccasions(subject, observed, TRUE), which(observed))
})

for (engine in c("julia", "stan")) local({
  backend <- engine
  test_that(paste("ctPredict thins actual weekly occasions on", backend), {
    if (backend == "julia") skip_without_julia()
    if (backend == "stan") skip_if_not_installed("rstan")
    dat <- expand.grid(time=0:20, id=1:2)
    dat$Y1 <- 2 + sin(dat$time / 3) + dat$id
    dat$Y2 <- dat$Y1 + .25
    dat[dat$id == 2 & dat$time %in% c(0, 3), c("Y1","Y2")] <- NA
    dat$Y1[dat$id == 2 & dat$time == 2] <- NA
    model <- ctModel(type="ct", manifestNames=c("Y1","Y2"), latentNames="x",
      LAMBDA=matrix(1,2,1), T0MEANS=0, T0VAR=1, DRIFT=-.3, CINT=0,
      DIFFUSION=.25, MANIFESTVAR=diag(.2,2), MANIFESTMEANS=c("m",0))
    model$pars$indvarying <- FALSE
    fit <- suppressMessages(ctFit(dat, model, backend=backend, cores=1,
      verbose=0))
    expected <- list(0:4*5, c(1,7,12,17))
    for (step in list("auto", "asdata", .25)) {
      pred <- as.data.frame(suppressMessages(ctPredict(fit, subjects=1:2,
        timestep=step, removeObs=5)))
      prior <- subset(pred, Element=="etaprior")
      updated <- subset(pred, Element=="etaupd")
      expect_equal(prior$Time, updated$Time)
      expect_equal(prior$Subject, updated$Subject)
      changed <- prior[abs(prior$value-updated$value)>1e-7, ]
      for (id in 1:2)
        expect_equal(changed$Time[as.character(changed$Subject)==as.character(id)],
          expected[[id]])
      y <- subset(pred, Element=="y" & Subject=="1" & Time==1)
      expect_equal(sort(y$value), sort(c(dat$Y1[2],dat$Y2[2])))
    }
  })
})
