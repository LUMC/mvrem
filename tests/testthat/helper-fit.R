# Helpers of test-fit.R (fitted models, result tables, predict()).

statCols <- c("mean", "sd", "q0.025", "q0.5", "q0.975")

# Posterior summaries present, SDs non-negative, quantiles ordered.
expectOrderedStats <- function(df, tol = 1e-8) {
  expect_true(all(statCols %in% names(df)))
  expect_true(all(df$sd >= 0))
  expect_true(all(df$q0.025 <= df$q0.5 + tol))
  expect_true(all(df$q0.5 <= df$q0.975 + tol))
}

# Sizes of the fixture data (fxData()$long), from which expected counts are derived.
fxCounts <- function() {
  d <- fxData()$long
  list(rows = nrow(d), subjects = length(unique(d$id)), sites = nlevels(d$site),
       responses = c("k", "cnt", "x1", "x2"))              # the "multi" fixture, in the order passed
}

# Mock INLA out for the rest of the calling test: runInla() records the model it would have
# run (its options and the inla() arguments) and returns the model's current fit, so that
# update() / predict() go through their whole path without an INLA run. The returned
# environment holds `options`, `args` and `model` of the last (mocked) run.
mockInlaRun <- function(env = parent.frame()) {
  cap <- new.env()
  testthat::local_mocked_bindings(runInla = function(x) {
    cap$options <- x$options
    cap$args <- inlaArgumentList(x$inla, x$options)
    cap$model <- x
    x$fit
  }, .package = "mvrem", .env = env)
  cap
}

# A copy of an unfitted model marked as fitted with an empty fit object: only for argument
# checks that run before anything of the fit is used.
stubFitted <- function(m) {
  m$fit <- structure(list(), class = "inla")
  m
}

# Numbers replaced by `#` (not those glued to a letter such as q0.025) and runs of spaces
# collapsed: the snapshots of estimates tables check the layout, not INLA's run-to-run digits
# (which also change the column widths).
maskNumbers <- function(s) {
  s <- gsub("(?<![A-Za-z0-9.])-?[0-9]+(\\.[0-9]+)?(e[-+]?[0-9]+)?", "#", s, perl = TRUE)
  gsub(" +", " ", s)
}

# Survival data of one row per subject (T62, T6): covariates x (numeric) and arm (A / B), times
# from `dist` ("weibull": proportional hazards, log lambda = -1 + 0.5 x + 0.4 armB, alpha 1.5;
# "lognormal" / "loglogistic": AFT, log T = 0.5 + 0.4 x - 0.3 armB + error), uniform censoring.
fxSurvivalOnly <- function(dist, n = 300, seed = 3) {
  set.seed(seed)
  d <- data.frame(id = seq_len(n), x = stats::rnorm(n), arm = sample(c("A", "B"), n, TRUE))
  tt <- switch(dist,
    weibull = (-log(stats::runif(n)) / exp(-1 + 0.5 * d$x + 0.4 * (d$arm == "B")))^(1 / 1.5),
    exp(0.5 + 0.4 * d$x - 0.3 * (d$arm == "B") +
          if (dist == "lognormal") stats::rnorm(n, 0, 0.8) else stats::rlogis(n, 0, 0.6)))
  cens <- stats::runif(n, 0, if (dist == "weibull") 4 else 8)
  d$time <- pmin(tt, cens)
  d$status <- as.integer(tt <= cens)
  d
}
