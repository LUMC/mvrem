# The time variable of a model (E19).
#
# The model itself needs no time variable: zero equations match outcome rows to the
# longitudinal predictor by the values of the long formula's groups and covariates,
# and a survival outcome evaluates the marker at the covariate values of its row.
# The time variable is used by what looks at the data over time: the plots
# (plot(), plotResiduals(), plot() of predictions) and, later, a time-varying
# survival association (E17). jsm(time = ) declares it; without it the numeric
# covariate used by most formulae is chosen when the model is built.

# list(variable, source = "given" / "detected" / "none", candidates) for jsm().
resolveTimeVariable <- function(forms, dat, time = NULL) {
  eqs <- bothParts(forms)
  prep <- bothParts(dat)
  cand <- timeCandidates(eqs, prep)
  if (!is.null(time)) {
    checkTimeColumn(prep, time)
    if (!time %in% cand)
      stop("`time` = '", time, "' is not a numeric covariate of any formula",
           if (length(cand)) paste0(" (candidates: ", paste(cand, collapse = ", "), ")"), ".",
           call. = FALSE)
    return(list(variable = time, source = "given", candidates = cand))
  }
  # a survival model on its own (T62): its covariates are not times (the time is the response)
  if (!length(forms$long) && !length(latentParts(forms))) cand <- character()
  if (!length(cand)) return(list(variable = NA_character_, source = "none", candidates = cand))
  if (length(cand) > 1L)
    message("Time variable: '", cand[1L], "' (the numeric covariate of most formulae; other ",
            "candidates: ", paste(cand[-1L], collapse = ", "), "). Set it with jsm(time = ).")
  list(variable = cand[1L], source = "detected", candidates = cand)
}

#' Time variable of a model
#'
#' The variable on the horizontal axis of [plot()][plot.mvremModel],
#' [plotResiduals()] and the plot of [predictions][predict.mvremModel]: the one
#' given by `jsm(time = )`, else the numeric covariate (including the variables
#' an outcome needs for its links) used by most formulae, chosen when the model
#' is built (ties: the first in the order of the formulae; a message names the
#' other candidates). The `time` argument of each plot function still overrides
#' it for that plot. The model itself does not use it: a longitudinal process is
#' linked to an outcome at the values of all its covariates and groups.
#'
#' @param x An `mvremModel` (e.g. from [jsm()]).
#' @param ... Unused.
#' @return The name of the time variable, `NA` if the model has no numeric
#'   covariate. Attribute `source`: `"given"`, `"detected"` or `"none"`.
#' @examples
#' \dontrun{
#' m <- jsm(list(y ~ t + scaled(x), x ~ t + age + (1 | id)), data = d, time = "t", fit = FALSE)
#' timeVariable(m)
#' }
#' @export
timeVariable <- function(x, ...) UseMethod("timeVariable")

#' @export
timeVariable.mvremModel <- function(x, ...) {
  tv <- x$time
  if (is.null(tv))          # objects built before E19
    tv <- suppressMessages(resolveTimeVariable(x$forms, x$data))
  structure(tv$variable, source = tv$source)
}

# `time` must name one variable of the model's data that is numeric wherever it occurs.
checkTimeColumn <- function(prep, time, arg = "`time`")
  checkColumnName(time, arg, prep, numeric = TRUE)

# The candidate time variables, best first: the numeric covariates (incl. link
# variables) of the equations, ordered by the number of equations using them (ties:
# first appearance in the order of `eqs`).
timeCandidates <- function(eqs, prep) {
  # link variables include the GROUPS of the linked long formulae: not time candidates (B27)
  covariates <- unique(unlist(lapply(eqs, function(p) p$variables$covariate), use.names = FALSE))
  cand <- lapply(eqs, function(p) {
    df <- prep[[p$response]]
    v <- intersect(unique(c(p$variables$covariate, p$linkVariables)), covariates)
    v[vapply(v, function(z) z %in% names(df) && is.numeric(df[[z]]), NA)]
  })
  all <- unlist(cand, use.names = FALSE)
  if (!length(all)) return(character())
  first <- unique(all)
  cnt <- as.vector(table(all)[first])
  first[order(-cnt, seq_along(first))]
}
