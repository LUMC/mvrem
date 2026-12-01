#' Fit a multivariate joint model
#'
#' Wraps the whole pipeline: [collectFormulas()] (formulae and families),
#' [prepareData()] (data), [summarizeData()], [buildInlaFormula()] (INLA
#' formula and stacked data) and, unless `fit = FALSE`, the call of INLA. The
#' user never has to deal with INLA's interface: priors, families and
#' associations are given with the functions of this package and the results are
#' read with [fixedEffects()], [hyperparameters()], [associations()] or
#' `summary()`.
#'
#' See [collectFormulas()] for the formula syntax (`re()`, `scaled()`), the
#' families and priors, and [prepareData()] for the data arguments. Family
#' inputs follow the response on the left-hand side, as in brms:
#' `k | trials(n) ~ ...`, `cnt | exposure(pt) ~ ...`, `time | event(status) ~ ...`
#' and observation weights `x | weights(w) ~ ...` (gaussian, Student-t, gamma,
#' beta: the precision of row i is multiplied by `w[i]`; see [families]).
#'
#' The formulae are given as one list (`form`): outcomes are the formulae with
#' `scaled()` terms (see [splitFormulas()]); an outcome without one is written
#' `outcome(z) ~ ...`. A formula `latent(eta) ~ ...` is an unobserved latent
#' equation linking markers to outcomes (see [latentSpec()]). A single
#' longitudinal formula on its own (`jsm(x ~ t + (1 | id), data = d)`) is a mixed
#' model without outcomes or links, and a single survival formula on its own
#' (`jsm(time | event(status) ~ x, data = d, family = list(time = weibullSurvFamily()))`)
#' a survival model without markers, e.g. the reference for a joint model.
#'
#' @section Advanced: the pipeline steps: `jsm()` runs [collectFormulas()]
#'   (formulae, using [splitFormulas()] and [parseJsmFormula()]), [prepareData()],
#'   [summarizeData()] and [buildInlaFormula()] (with the names of [namingScheme()];
#'   [formatInlaFormula()] prints its result). They can be called one by one to
#'   inspect or change an intermediate result; most users need only `jsm()` and
#'   the functions of its result.
#'
#' @section Scale of the responses: The fit is reliable only when the
#'   responses modelled on their own scale (Gaussian with the identity link,
#'   Student-t) are of order 1: INLA's starting values and numerical steps and
#'   the default priors of the links assume it. In simulations, a marker with
#'   standard deviation above about 12 or below about 0.02, or an association
#'   whose size SD(outcome) / SD(marker) was far from 1, gave wrong estimates
#'   without any error, or INLA failed. `jsm()` therefore warns when such a
#'   response has an SD outside 0.05 to 10, or the ratio is outside 0.1 to 50
#'   (an outcome on a link scale counts as 1). Rescale the response on the
#'   left-hand side, e.g. `I(x1 / 100) ~ 1 + t + (1 | id)`: the response keeps
#'   its name, and its estimates are in the new units.
#'
#' @inheritParams collectFormulas
#' @inheritParams prepareData
#' @param time Name of the time variable (optional): a numeric covariate of at
#'   least one formula. It is the horizontal axis of the plots and is reported by
#'   [timeVariable()]; the model's equations do not depend on it. Default: the
#'   numeric covariate used by most formulae (a message names the other
#'   candidates when there are several).
#' @param keep What INLA should compute beyond the estimates (slower, larger fit objects):
#'   `"criteria"` (DIC, WAIC and CPO, for [modelFit()]) and / or `"samples"` (INLA's
#'   configurations, so that `predict(method = "sample")` and the bands of [survivalCurves()]
#'   draw from the posterior without refitting; the fit object gets 2-5 times larger).
#' @param control Rarely needed settings, a named list:
#'   * `naming`: the naming scheme of the INLA objects, see [namingScheme()] (default
#'     `getOption("mvrem.naming")`, else `namingScheme()`);
#'   * `zeroLogPrec`: the fixed log precision of the zero-equation fields (the copies of the
#'     longitudinal and latent predictors that the links use): small = diffuse, so that they
#'     follow the zero equations. Default `getOption("mvrem.zeroLogPrec")`, else -6 (prior SD
#'     20), for markers of order 1 (see "Scale of the responses"). A latent equation can set its
#'     own with [latentSpec()].
#' @param fit If `FALSE`, the model is only constructed (formulae, data, INLA
#'   formula and stacked data, LaTeX equations are all available); INLA is not
#'   needed. Fit it later with `update(m, fit = TRUE)`.
#' @param verbose Show INLA's progress output.
#' @param threads Threads of the INLA run: `NULL` (default: INLA's choice, all cores unless
#'   `options(mvrem.threads = )` is set), a whole number (outer threads, 1 inner), `"auto"`
#'   (the cores [availableThreads()] finds, which respects container limits, schedulers and
#'   `R CMD check`) or a string `"A:B"` (A threads over the hyperparameter integration points,
#'   B threads inside the solver). Several fits at once: [jsmApply()]. With more than one thread
#'   the results vary slightly between identical runs (INLA's parallel sums); `threads = 1` makes
#'   them repeat exactly.
#' @param inlaOptions Advanced: named list of further arguments of
#'   `INLA::inla()`, e.g. `list(control.inla = list(strategy = "laplace"))`.
#'   The formula, families and data are built by this package and cannot be set;
#'   `keep` is merged under its `control.compute`.
#' @return An object of class `c("jsm", "mvremModel")`. Use the accessors
#'   ([modelFormulas()], [modelData()], [dataSummary()], [inlaFormula()],
#'   [inlaData()], [inlaFit()], [fixedEffects()], [hyperparameters()],
#'   [associations()]), the result functions ([estimatesTable()], [randomEffects()],
#'   [varianceComponents()], [fittedValues()], `residuals()`, [modelFit()],
#'   [survivalCurves()], [predict.mvremModel()], [timeVariable()]), the plots (`plot()`,
#'   [plotResiduals()], [plotRandomEffects()], [plotVarianceComponents()],
#'   [plotEstimates()], [plotModel()]), [latexEquation()],
#'   [formatInlaFormula()], `summary()`, `coef()` and `update()`.
#'
#'   If INLA fails, the model is returned unfitted with a warning (and
#'   `update(m, fit = TRUE)` can be tried again).
#' @examples
#' \dontrun{
#' m <- jsm(
#'   list(y ~ 1 + t + re(1 | id) + scaled(x1),
#'        x1 ~ 1 + t + re(1 + t | id, prior = wishartPrec())),
#'   data   = d,
#'   family = list(y = betaFamily())
#' )
# an outcome without a link to a marker: outcome() on the left-hand side
#' m2 <- update(m, form = list(y ~ 1 + t + re(1 | id) + scaled(x1),
#'                             outcome(z) ~ 1 + t,
#'                             x1 ~ 1 + t + re(1 + t | id, prior = wishartPrec())))
#' summary(m)
#' associations(m)
#' latexEquation(m)
#' }
#' @export
jsm <- function(form = NULL, data = NULL, family = NULL, prior = NULL, time = NULL,
                na.action = stats::na.pass, keep = character(), fit = TRUE, threads = NULL,
                verbose = FALSE, inlaOptions = list(), control = list()) {
  call <- match.call()
  checkNotPairStyle(data, "data")
  ctl <- jsmControl(control)
  # a value taken from options(mvrem.zeroLogPrec) is recorded, so that update() rebuilds the
  # same model in a session without that option
  if (is.null(control$zeroLogPrec) && !identical(ctl$zeroLogPrec, defaultZeroLogPrec))
    call$control <- c(as.list(call$control)[-1L], list(zeroLogPrec = ctl$zeroLogPrec))
  checkFlag(fit, "fit")
  checkFlag(verbose, "verbose")
  keep <- checkKeep(keep)
  checkInlaOptions(inlaOptions, threads)
  if (fit) requireInla()
  forms <- collectFormulas(form, family, prior)
  dat <- prepareData(forms, data, na.action)
  if (fit) checkResponseScales(forms, dat)
  display <- displayColumns(forms, dat, data)   # plots only (E30)
  summ <- summarizeData(forms, data)
  inl <- buildInlaFormula(forms, dat, ctl$naming, ctl$zeroLogPrec)
  tv <- resolveTimeVariable(forms, dat, time)

  x <- structure(
    list(call = call, forms = forms, data = dat, display = display, dataSummary = summ, inla = inl, time = tv,
         options = list(verbose = verbose, threads = threads, inlaOptions = inlaOptions, keep = keep),
         fit = NULL, inlaError = NULL),
    class = c("jsm", "mvremModel"))
  if (fit) x <- fitModel(x)
  x
}

# What `keep` may ask for, and the control.compute entries each one sets.
keepOptions <- list(criteria = list(dic = TRUE, waic = TRUE, cpo = TRUE),
                    samples = list(config = TRUE))

checkKeep <- function(keep) {
  if (is.null(keep)) return(character())
  if (!is.character(keep) || anyNA(keep) || !all(keep %in% names(keepOptions)))
    stop("`keep` must be a subset of ", paste0('"', names(keepOptions), '"', collapse = ", "),
         " (found ", deparse1(keep), ").", call. = FALSE)
  unique(keep)
}

# INLA options of a run: `inlaOptions` with the control.compute entries of `keep` merged under
# it (an explicit inlaOptions entry wins).
keepInlaOptions <- function(keep, inlaOptions) {
  if (!length(keep)) return(inlaOptions)
  cc <- do.call(c, unname(keepOptions[keep]))
  utils::modifyList(list(control.compute = cc), inlaOptions)
}

# `control` of jsm(): a named list of `naming` and `zeroLogPrec`, defaults from the options.
jsmControl <- function(control) {
  if (!is.list(control) || (length(control) && (is.null(names(control)) || any(names(control) == ""))))
    stop("`control` must be a named list, e.g. list(zeroLogPrec = -4).", call. = FALSE)
  bad <- setdiff(names(control), c("naming", "zeroLogPrec"))
  if (length(bad))
    stop("Unknown `control` entr", if (length(bad) == 1L) "y" else "ies", ": ",
         paste(bad, collapse = ", "), " (known: naming, zeroLogPrec).", call. = FALSE)
  utils::modifyList(list(naming = getOption("mvrem.naming", namingScheme()),
                         zeroLogPrec = getOption("mvrem.zeroLogPrec", defaultZeroLogPrec)),
                    control)
}
