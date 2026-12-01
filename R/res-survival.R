# Survival curves (E31): Kaplan-Meier of the data and the model's curve, as data; viz-plotSurvival.R draws them.

#' Survival curves of a survival outcome
#'
#' The Kaplan-Meier estimate of the observed survival times and the survival
#' function of the fitted model, averaged over the subjects:
#' \deqn{\bar S(t) = \frac{1}{n} \sum_i S_i(t),}{S(t) = mean_i S_i(t),}
#' with \eqn{S_i} the survival function of the family (see [families]) at the linear predictor
#' of subject \eqn{i} (incl. its random effects and the `scaled()` associations), e.g.
#' \eqn{\exp(-\lambda_i t^\alpha)} with \eqn{\log \lambda_i} the linear predictor for
#' [weibullSurvFamily()] (\eqn{\alpha = 1} for [exponentialSurvFamily()]). Comparing the two curves checks the fit of the
#' baseline hazard and of the covariates together. `plot()` draws them in the
#' panel of a survival response.
#'
#' The model curve is computed at the posterior means of the linear predictors
#' and of the family's shape or precision (plug-in). When the fit keeps INLA's integration points
#' (`jsm(..., keep = "samples")`, see
#' [predict.mvremModel()]) the curve is instead the posterior mean of
#' \eqn{\bar S(t)} over `nsamples` joint posterior draws, with a pointwise 95%
#' credible band.
#'
#' The association uses the marker at the covariate values of the subject's
#' survival row (see [weibullSurvFamily()]), so the curve shows the model as it
#' was fitted, not a current-value joint model.
#'
#' @param x A fitted `jsm` model with at least one survival outcome.
#' @param response Survival responses (default: all of them).
#' @param colorBy `NULL` or the name of a categorical variable of the survival data
#'   (2 to 12 levels, one value per subject; as in [plot.mvremModel()]): one Kaplan-Meier
#'   and one model curve per level (a missing value is the level `"(missing)"`).
#' @param nTimes Number of time points of the model curve (from 0 to the largest
#'   observed time).
#' @param nsamples Number of posterior draws for the band (fits with
#'   `keep = "samples"` only).
#' @param seed Random seed of the draws (`NULL`, the default: the current state), as in
#'   [predict.mvremModel()].
#' @return A data frame of class `mvremSurvival`: `response`, `level` (the level
#'   of `colorBy`, `"all"` without it), `curve` (`"km"` or `"model"`), `time`,
#'   `surv`, `lower`, `upper` (the model's 95% band; for `"km"` the
#'   Greenwood interval on the log(-log) scale), `n.risk`, `n.event`,
#'   `n.censor` (Kaplan-Meier rows: one per distinct observed time, plus time 0).
#' @seealso [plot.mvremModel()], [weibullSurvFamily()], [fittedValues()]
#' @export
survivalCurves <- function(x, response = NULL, colorBy = NULL, nTimes = 101L, nsamples = 200L,
                           seed = NULL) {
  needFit(x)
  checkCount(nTimes, "nTimes", 2L)
  checkCount(nsamples, "nsamples", 2L)
  surv <- survivalResponses(x$inla)
  if (!length(surv)) stop("The model has no survival outcome.", call. = FALSE)
  response <- if (is.null(response)) intersect(modelResponses(x), surv) else selectResponses(x, response)
  bad <- setdiff(response, surv)
  if (length(bad))
    stop("Not a survival response: ", paste(bad, collapse = ", "), ".", call. = FALSE)
  band <- hasConfig(x)
  dr <- NULL
  if (band) {
    if (!is.null(seed)) {
      old <- saveSeed()
      on.exit(restoreSeed(old), add = TRUE)
      set.seed(seed)
    }
    dr <- posteriorDraws(x$fit, nsamples)
  }
  out <- lapply(response, function(r) {
    sdat <- survivalData(x, r, colorBy)
    grid <- seq(0, max(sdat$time), length.out = nTimes)
    do.call(rbind, lapply(levels(sdat$level), function(l) {
      mc <- modelSurvival(x, r, sdat$level == l, grid, dr, nsamples)
      rbind(kmRows(r, l, sdat),
            data.frame(response = r, level = l, curve = "model", time = grid, surv = mc$surv,
                       lower = mc$lower, upper = mc$upper, n.risk = NA_real_, n.event = NA_real_,
                       n.censor = NA_real_, stringsAsFactors = FALSE))
    }))
  })
  res <- do.call(rbind, out)
  rownames(res) <- NULL
  class(res) <- c("mvremSurvival", "data.frame")
  res
}

# The Kaplan-Meier rows of level l of the survival data sdat of response r (survivalCurves()).
kmRows <- function(r, l, sdat) {
  k <- sdat$level == l
  data.frame(response = r, level = l, curve = "km", kaplanMeier(sdat$time[k], sdat$event[k]),
             stringsAsFactors = FALSE)
}

#' @export
print.mvremSurvival <- function(x, ...) {
  print.data.frame(x, ...)
  cat(survivalNote(x), "\n", sep = "")
  invisible(x)
}

# One line on how the model curves `cur` were computed (print, panel note): with a band when
# the model rows have finite bounds.
survivalNote <- function(cur) {
  if (any(is.finite(cur$lower[cur$curve == "model"]))) "model: mean over subjects, 95% band from posterior draws"
  else "model: mean over subjects at posterior means (band: fit with keep = \"samples\")"
}

# The survival data of response r: time, event (0 / 1), subject id, level of `colorBy` (a
# factor with the levels of the data; a missing value is the level "(missing)", B25), in the
# rows of the prepared data (= the observation stack).
survivalData <- function(x, r, colorBy = NULL, group = NA_character_) {
  inl <- x$inla
  st <- inl$stacks[[r]]$main
  df <- plotData(x)[[r]]
  lev <- NULL
  if (!is.null(colorBy)) {
    cand <- groupCandidates(list(df))
    if (!isString(colorBy) || !colorBy %in% cand)
      stop("`colorBy` = '", paste(colorBy, collapse = ", "), "' is not a categorical variable (2 to ",
           maxColorLevels, " levels) of the data of '", r, "'",
           if (length(cand)) paste0("; candidates: ", paste(cand, collapse = ", ")), ".", call. = FALSE)
    v <- df[[colorBy]]
    lev <- if (is.factor(v)) droplevels(v) else factor(v)
    if (anyNA(lev))
      lev <- factor(ifelse(is.na(lev), "(missing)", as.character(lev)), c(levels(lev), "(missing)"))
  }
  data.frame(time = st[[inl$responses[[r]]]], event = st[[inl$inputs[[r]][["event"]]]],
             id = subjectOfRows(df, group, fill = NA_character_),
             level = lev %||% factor(rep("all", nrow(st))),
             stringsAsFactors = FALSE)
}

# Kaplan-Meier estimate: one row per distinct observed time (and time 0) with the survival
# just after it, Greenwood's 95% interval on the log(-log) scale and the counts.
kaplanMeier <- function(time, event) {
  ok <- is.finite(time) & !is.na(event)
  time <- time[ok]; event <- event[ok]
  tt <- sort(unique(time))
  count <- function(t) as.numeric(tabulate(match(t, tt), length(tt)))   # rows per distinct time
  ne <- count(time[event == 1])
  nc <- count(time[event == 0])
  nr <- rev(cumsum(rev(count(time))))                                    # at risk: time >= tt
  s <- cumprod(1 - ne / nr)
  v <- cumsum(ifelse(nr > ne, ne / (nr * (nr - ne)), 0))       # Greenwood: var(log S)
  se <- sqrt(v) / abs(log(s))
  z <- stats::qnorm(0.975)
  lo <- ifelse(s > 0 & s < 1, s^exp(z * se), NA_real_)
  hi <- ifelse(s > 0 & s < 1, s^exp(-z * se), NA_real_)
  data.frame(time = c(0, tt), surv = c(1, s), lower = c(1, lo), upper = c(1, hi),
             n.risk = c(length(time), nr), n.event = c(0, ne), n.censor = c(0, nc))
}

# The model's survival curve averaged over the rows `k` of response r at the times `grid`:
# with posterior draws `dr` the mean and 95% band of the average over draws, else the plug-in
# at the posterior means of the linear predictor and of alpha.
modelSurvival <- function(x, r, k, grid, dr = NULL, nsamples = 0L) {
  inl <- x$inla
  kind <- x$forms$out[[r]]$family$kind
  # the family's shape / precision: INLA's row when estimated, else its fixed value (B26);
  # none for the exponential (alpha = 1)
  h <- switch(kind, weibull = "alpha", loglogistic = "alpha", lognormalsurv = "prec", NULL)
  hName <- NULL
  hFixed <- 1
  if (!is.null(h)) {
    ht <- hyperTable(x)
    hName <- ht$.inla[ht$response == r & ht$type %in% "family" & ht$short %in% h]
    if (!length(hName)) {
      hName <- NULL
      hFixed <- fixedFamilyHyper(x, r, h)
      if (is.null(hFixed)) stop("Internal: no ", h, " found for '", r, "'.", call. = FALSE)
    }
  }
  S <- survivalFunction(kind)
  pt <- function(eta, theta) colMeans(S(eta, theta, grid))      # rows x times, averaged over rows
  if (is.null(dr)) {
    rows <- observationRows(as.character(stackRows(inl)$.block), r)
    eta <- x$fit$summary.linear.predictor$mean[rows][k]
    theta <- if (is.null(hName)) hFixed else x$fit$summary.hyperpar[hName, "mean"]
    return(list(surv = pt(eta, theta), lower = NA_real_, upper = NA_real_))
  }
  smp <- etaSampler(x, inl, dr, nsamples)
  eta <- smp$etaRows(r, inl$stacks[[r]]$main[k, , drop = FALSE])
  theta <- if (is.null(hName)) rep(hFixed, nsamples) else smp$hyperRow(hName, paste("survival", h))
  Sd <- vapply(seq_len(nsamples), function(s) pt(eta[, s], theta[s]), numeric(length(grid)))
  q <- apply(Sd, 1L, stats::quantile, c(0.025, 0.975), names = FALSE)
  list(surv = rowMeans(Sd), lower = q[1L, ], upper = q[2L, ])
}

# The survival function of a survival family (kind): function(eta, theta, t) giving the matrix
# rows (linear predictors eta) x times t; theta = the Weibull / log-logistic shape alpha or the
# log-normal precision tau (ignored for the exponential).
survivalFunction <- function(kind)
  switch(kind,
    weibull = ,
    exponential = function(eta, theta, t) exp(-outer(exp(eta), if (kind == "weibull") t^theta else t)),
    # INLA lognormalsurv: log T ~ N(eta, 1 / tau)
    lognormalsurv = function(eta, theta, t)
      1 - stats::pnorm(outer(-eta, log(pmax(t, .Machine$double.xmin)), `+`) * sqrt(theta)),
    # INLA loglogisticsurv variant 1 with link neglog: S(t) = 1 / (1 + (exp(-eta) t)^alpha)
    loglogistic = function(eta, theta, t) 1 / (1 + outer(exp(-eta), t)^theta),
    stop("Internal: no survival function for family kind '", kind, "'.", call. = FALSE))

# Step-function coordinates of a Kaplan-Meier curve (time, surv), continued to `tmax`.
kmSteps <- function(time, surv, tmax = max(time)) {
  n <- length(time)
  list(x = c(rep(time, each = 2L)[-1L], tmax), y = c(rep(surv, each = 2L)[-2L * n], surv[n]))
}
