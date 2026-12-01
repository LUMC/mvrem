#' Accessing a fitted (or only constructed) model
#'
#' Generic functions to inspect objects of class `mvremModel`, such as the
#' result of [jsm()]. They are generics so that other model types of the package
#' can provide the same interface. No knowledge of INLA is needed to use them.
#'
#' An `mvremModel` is a list with the components `call`, `forms` (result of
#' [collectFormulas()]), `data` (result of [prepareData()]), `display` (categorical
#' columns of the data that no formula uses, kept for colouring / shaping the plots only),
#' `dataSummary`
#' ([summarizeData()]), `inla` (result of [buildInlaFormula()]), `time` (the time variable:
#' `variable`, `source`, `candidates`; see [timeVariable()]), `options` (how
#' INLA is run), `fit` (the INLA result, `NULL` if not fitted) and `inlaError`.
#' Prefer the functions below to `$`.
#'
#' Every result (tables, plots, predictions, data summary) lists the responses
#' in the order in which the formulae were passed to [jsm()] (the order of the
#' list `form`, outcomes and longitudinal responses interleaved as given). A `response` argument of a result function only
#' selects responses; they still come in this order. `modelResponses()` gives it.
#'
#' @param x An `mvremModel`, e.g. from [jsm()].
#' @param n Number of rows of each part of the stacked data (default: all).
#' @param response Names of the responses to show (default: all): `fixedEffects()` and
#'   `hyperparameters()` keep the rows of these responses, `associations()` the links whose
#'   outcome or longitudinal response is one of them.
#' @param ... Further arguments of the methods.
#' @return
#' * `modelFormulas()`: the parsed formulae ([collectFormulas()] result).
#' * `modelData()`: the data of each equation ([prepareData()] result).
#' * `modelResponses()`: the response names in the order the formulae were
#'   passed (also for a [collectFormulas()] result).
#' * `dataSummary()`: rows supplied and complete, groups, missing values and
#'   zero equations ([summarizeData()] result).
#' * `inlaFormula()`: the INLA formula (an R formula); `inlaSpec()`: everything
#'   built for INLA ([buildInlaFormula()] result: families, `control.family`,
#'   terms, stacked data, naming).
#' * `inlaData()`: the stacked data as one data frame with a column `.block`
#'   telling the equation each row belongs to.
#' * `inlaArguments()`: the exact arguments `INLA::inla()` is called with, for
#'   users who want to run INLA themselves.
#' * `inlaFit()`: the result of `INLA::inla()` (`NULL` if the model is not fitted).
#' * `fixedEffects()`: posterior summaries of the fixed effects, one row per
#'   response and term.
#' * `hyperparameters()`: posterior summaries of the hyperparameters (residual
#'   and family parameters, precisions and correlations of random effects,
#'   association coefficients): `response`, `parameter` (a readable name), `type` (`"family"`,
#'   `"random"`, `"association"`, or `NA` for a row mvrem does not recognise) and the posterior
#'   `mean`, `sd`, `q0.025`, `q0.5`, `q0.975`, `mode`; rows grouped by response in the order the
#'   formulae were passed. INLA's parametrisation is used: precisions, not standard deviations.
#' * In all of them `sd` is the posterior standard deviation of the parameter (the Bayesian
#'   counterpart of a standard error, not an SD of the data).
#' * `associations()`: the association coefficients \eqn{\gamma} of the
#'   `scaled()` terms, one row per outcome and longitudinal response.
#' @name mvremModel
NULL

#' @rdname mvremModel
#' @export
modelFormulas <- function(x, ...) UseMethod("modelFormulas")
#' @export
modelFormulas.mvremModel <- function(x, ...) x$forms

#' @rdname mvremModel
#' @export
modelData <- function(x, ...) UseMethod("modelData")
#' @export
modelData.mvremModel <- function(x, ...) x$data

#' @rdname mvremModel
#' @export
dataSummary <- function(x, ...) UseMethod("dataSummary")
#' @export
dataSummary.mvremModel <- function(x, ...) x$dataSummary

#' @rdname mvremModel
#' @export
inlaFormula <- function(x, ...) UseMethod("inlaFormula")
#' @export
inlaFormula.mvremModel <- function(x, ...) x$inla$formula

#' @rdname mvremModel
#' @export
inlaSpec <- function(x, ...) UseMethod("inlaSpec")
#' @export
inlaSpec.mvremModel <- function(x, ...) x$inla

#' @rdname mvremModel
#' @export
inlaData <- function(x, ...) UseMethod("inlaData")
#' @rdname mvremModel
#' @export
inlaData.mvremModel <- function(x, n = Inf, ...) inlaData.default(x$inla, n)
# a buildInlaFormula() result
#' @export
inlaData.default <- function(x, n = Inf, ...) {
  if (!isNumber(n) || n < 0) stop("`n` must be a single number >= 0.", call. = FALSE)
  if (!is.list(x) || is.null(x$stacks))
    stop("`x` must be a model or the result of buildInlaFormula().", call. = FALSE)
  stackRows(x, n)
}

#' @rdname mvremModel
#' @export
inlaArguments <- function(x, ...) UseMethod("inlaArguments")
#' @export
inlaArguments.mvremModel <- function(x, ...) inlaArgumentList(x$inla, x$options)

#' @rdname mvremModel
#' @export
inlaFit <- function(x, ...) UseMethod("inlaFit")
#' @export
inlaFit.mvremModel <- function(x, ...) x$fit

#' @rdname mvremModel
#' @export
fixedEffects <- function(x, ...) UseMethod("fixedEffects")
#' @rdname mvremModel
#' @export
fixedEffects.mvremModel <- function(x, response = NULL, ...) {
  fe <- fixedEffectsTable(x)
  if (is.null(response)) return(fe)
  out <- fe[fe$response %in% selectResponses(x, response), , drop = FALSE]
  rownames(out) <- NULL
  out
}

#' @rdname mvremModel
#' @export
hyperparameters <- function(x, ...) UseMethod("hyperparameters")
#' @rdname mvremModel
#' @export
hyperparameters.mvremModel <- function(x, response = NULL, ...) {
  h <- orderByResponse(x, hyperTable(x))
  if (!is.null(response)) {
    h <- h[h$response %in% selectResponses(x, response), , drop = FALSE]
    rownames(h) <- NULL
  }
  h[setdiff(names(h), hyperInternalColumns)]
}

#' @rdname mvremModel
#' @export
associations <- function(x, ...) UseMethod("associations")
#' @rdname mvremModel
#' @export
associations.mvremModel <- function(x, response = NULL, ...) {
  h <- associationRows(x)
  if (!is.null(response)) {
    r <- selectResponses(x, response)
    h <- h[h$response %in% r | h$link %in% r, , drop = FALSE]
  }
  out <- cbind(outcome = h$response, longitudinal = h$link,
               h[setdiff(names(h), c("response", "parameter", "type", hyperInternalColumns))])
  # optional columns after the two names, shown only when used: the kind of link (E38, with
  # latent equations), the variable of `scaled(x):z`, the values of `at` and the level of `by` (T54)
  latent <- names(latentParts(x$forms))
  opt <- data.frame(level = ifelse(out$outcome %in% latent, "marker -> latent",
                                   ifelse(out$longitudinal %in% latent, "latent -> outcome", "marker -> outcome")),
                    interaction = h$mod, at = h$at, by = h$by, stringsAsFactors = FALSE)
  use <- c(length(latent) > 0L && nrow(out) > 0L, any(!is.na(h$mod)), any(!is.na(h$at)), any(!is.na(h$by)))
  out <- cbind(out[1:2], opt[use], out[-(1:2)])
  rownames(out) <- NULL
  out
}

# The association rows of hyperTable(), outcomes in the order of the model (each outcome's
# scaled() terms in the order written).
associationRows <- function(x) {
  h <- hyperTable(x)
  orderByResponse(x, h[!is.na(h$type) & h$type == "association", , drop = FALSE])
}

# The model fitted with INLA with its stored options (`x$options`): jsm(), update() and predict()
# fit through it. If INLA fails, the model is returned unfitted with a warning and `inlaError`.
fitModel <- function(x) {
  res <- runInla(x)
  if (inherits(res, "error")) {
    x["fit"] <- list(NULL)          # x$fit <- NULL would remove the component from the list
    x$inlaError <- res
    warning("INLA failed: ", firstLine(res),
            "\nThe model was built but not fitted; change the model or the options and use ",
            "update(x, fit = TRUE).", call. = FALSE)
  } else {
    x$fit <- res
    x["inlaError"] <- list(NULL)
  }
  x
}

# Arguments of jsm() that change only INLA's run, not the model: update() with only these fits
# the stored model again instead of rebuilding it.
fitArguments <- c("fit", "verbose", "threads", "inlaOptions", "keep")

#' @rdname mvremModel
#' @param object An `mvremModel`.
#' @param evaluate If `TRUE` (default) the changed call is evaluated, otherwise
#'   it is returned.
#' @details `update()` repeats the call that created the model with the given
#'   arguments replaced (e.g. `update(m, family = list(y = gammaFamily()))`).
#'   When only the arguments of INLA's run change (`fit`, `verbose`, `threads`,
#'   `inlaOptions`, `keep`), the stored model is fitted again without being rebuilt:
#'   `update(m, fit = TRUE)` fits a model built with `fit = FALSE` (or one INLA
#'   failed on), `update(m, keep = "samples")` refits it keeping INLA's
#'   configurations.
#' @export
update.mvremModel <- function(object, ..., evaluate = TRUE) {
  call <- object$call
  if (is.null(call)) stop("The model has no stored call.", call. = FALSE)
  extras <- match.call(expand.dots = FALSE)$...
  # as stats::update.default(): an argument given as NULL is kept in the call (assigning NULL to a
  # missing element of a call is an error)
  existing <- names(extras) %in% names(call)
  for (a in names(extras)[existing]) call[[a]] <- extras[[a]]
  if (any(!existing)) call <- as.call(c(as.list(call), extras[!existing]))
  if (!evaluate) return(call)
  if (!length(extras) || !all(names(extras) %in% fitArguments))
    return(eval(call, parent.frame()))
  # only INLA's run changes: fit the stored model again
  vals <- lapply(extras, eval, parent.frame())
  fit <- vals$fit %||% TRUE
  checkFlag(fit, "fit")
  opts <- object$options          # each argument given replaces the stored one whole, as in the call
  for (a in setdiff(names(vals), "fit")) opts[a] <- list(vals[[a]])
  checkFlag(opts$verbose, "verbose")
  opts$keep <- checkKeep(opts$keep)
  checkInlaOptions(opts$inlaOptions, opts$threads)
  x <- object
  x$call <- call
  x$options <- opts
  if (!fit) {
    x["fit"] <- list(NULL)
    x["inlaError"] <- list(NULL)
    return(x)
  }
  requireInla()
  fitModel(x)
}

#' @export
coef.mvremModel <- function(object, ...) {
  fe <- fixedEffects(object)
  stats::setNames(fe$mean, paste0(fe$response, ": ", fe$term))
}

# ---------------------------------------------------------------------------
# printing

#' @export
print.mvremModel <- function(x, ...) {
  inl <- x$inla
  single <- !length(x$forms$out) && !length(latentParts(x$forms))
  survAlone <- isUnlinkedModel(x$forms) && length(x$forms$out) == 1L   # T62
  cat(if (single) "Mixed model (mvrem; one longitudinal formula, no outcome)" else
        if (survAlone) "Survival model (mvrem; one survival formula, no marker)" else
        "Multivariate joint model (mvrem)", "\n\n", sep = "")
  famText <- function(p) paste0(p$response, " (", p$family$family, ")")
  # a model of one longitudinal formula has no outcomes and no associations: lines left out
  if (length(x$forms$out))
    cat("Outcomes:      ", paste(vapply(x$forms$out, famText, ""), collapse = ", "), "\n", sep = "")
  if (length(x$forms$long))
    cat("Longitudinal:  ", paste(vapply(x$forms$long, famText, ""), collapse = ", "), "\n", sep = "")
  latent <- latentParts(x$forms)
  if (length(latent))
    cat("Latent:        ", paste(names(latent), collapse = ", "), " (no observations)\n", sep = "")
  links <- vapply(c(x$forms$out, latent), function(o) {
    t <- vapply(o$scaled, scaledLabel, "")
    if (length(t)) paste0(o$response, " <- ", paste(t, collapse = ", ")) else NA_character_
  }, "")
  if (any(!is.na(links)))
    cat("Associations:  ", paste(links[!is.na(links)], collapse = "; "), "\n", sep = "")
  # Q3 (E38): the scale and sign of a latent process are fixed only by the priors unless a
  # coefficient of its links is fixed
  free <- names(latent)[vapply(names(latent), function(L) !latentScaleFixed(x$forms, L), NA)]
  if (length(free))
    cat("               (scale and sign of ", paste(free, collapse = ", "), " set only by the priors; ",
        "fix one with scaled(", free[1L], ", coef = 1))\n", sep = "")
  tv <- timeVariable(x)
  if (!is.na(tv))
    cat("Time variable: ", tv, if (identical(x$time$source, "detected"))
      " (detected; set with jsm(time = ))", "\n", sep = "")
  eq <- orderByResponse(x, x$dataSummary$equations)   # (older objects: summary long first)
  cat("Observations:  ", paste0(eq$response, ": ", eq$complete, collapse = ", "), "\n", sep = "")
  used <- vapply(eq$response, function(r) nrow(bothParts(x$data)[[r]]), 0L)
  inc <- eq$rows - eq$complete                    # rows with a missing value
  note <- function(v, what) if (any(v > 0))
    cat("               (", what, ": ", paste0(eq$response[v > 0], ": ", v[v > 0], collapse = ", "),
        ")\n", sep = "")
  note(inc * (used > eq$complete), "rows with missing values, kept")
  note(eq$rows - used, "rows dropped for missing values")
  if (!is.null(x$fit)) {
    cat("\nFitted with INLA. Use summary(x), fixedEffects(x), hyperparameters(x)",
        if (any(!is.na(links))) ", associations(x)", ".\n", sep = "")
  } else if (!is.null(x$inlaError)) {
    cat("\nNot fitted: INLA failed (", firstLine(x$inlaError), "). Use update(x, fit = TRUE).\n", sep = "")
  } else {
    cat("\nNot fitted (use update(x, fit = TRUE)). Available: modelFormulas(x), modelData(x), ",
        "inlaFormula(x), inlaData(x), latexEquation(x).\n", sep = "")
  }
  invisible(x)
}

#' @export
summary.mvremModel <- function(object, ...) {
  needFit(object)
  structure(list(call = object$call, model = object,
                 fixed = fixedEffects(object), hyper = hyperparameters(object),
                 associations = associations(object)),
            class = "summary.mvremModel")
}

#' @export
print.summary.mvremModel <- function(x, digits = 3, ...) {
  show <- function(df) {
    num <- vapply(df, is.numeric, NA)
    df[num] <- lapply(df[num], function(v)
      format(signif(v, digits), scientific = FALSE, trim = TRUE, drop0trailing = TRUE))
    print(df, row.names = FALSE, right = TRUE)
  }
  cat("Call:\n", paste(deparse(x$call, width.cutoff = 100), collapse = "\n"), "\n\n", sep = "")
  cat("Posterior summaries: mean, sd = posterior SD (the Bayesian counterpart of a standard error),\n",
      "quantiles q0.025, q0.5, q0.975.\n\n", sep = "")
  cat("Fixed effects (posterior):\n")
  show(x$fixed[setdiff(names(x$fixed), "mode")])
  if (nrow(x$associations)) {
    cat("\nAssociations (gamma, posterior):\n")
    show(x$associations[setdiff(names(x$associations), "mode")])
  }
  other <- x$hyper[is.na(x$hyper$type) | x$hyper$type != "association", ]
  cat("\nHyperparameters (posterior; precisions):\n")
  show(other[setdiff(names(other), c("type", "mode"))])
  invisible(x)
}
