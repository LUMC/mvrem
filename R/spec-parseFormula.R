#' Collect information about all formulae of a joint model
#'
#' Parses every outcome and longitudinal formula and returns, per formula, the
#' original formula, its lme4-compatible simplification, and the extra
#' parameters given to `re()` and `scaled()` terms.
#'
#' An outcome is associated with a longitudinal response `x` (a scaled copy of
#' its linear predictor, see [buildInlaFormula()]) only through a `scaled(x, ...)`
#' term in its formula; at least one such term is required in a model of
#' several formulae (otherwise an error). The association is with \eqn{x} at the outcome row's
#' values of the grouping variables and covariates of `x`'s formula (matched by value, so outcome
#' and marker may be measured at different times). `scaled(x, at = list(t = 0))` sets covariates
#' of `x` to other values: a constant (the marker at baseline; the outcome data then need no `t`),
#' or an expression of the outcome's data (`at = list(t = t - 1)`: one visit earlier;
#' `at = list(t = tEntry)` with a column `tEntry`). In outcome and latent formulae, for a longitudinal
#' target; one marker may be named in several `scaled()` terms with different `at`
#' (`scaled(x, at = list(t = 2)) + scaled(x, at = list(t = 6))`: one coefficient per landmark).
#' `scaled(x):z` (outcome formulae, longitudinal targets) adds \eqn{\gamma_z z u}: with `scaled(x)`
#' the association is \eqn{\gamma + \gamma_z z}, varying with the numeric variable `z` of the
#' outcome data (for a categorical one use `by`).
#' `scaled(x, by = arm)` estimates one association coefficient per level of the
#' categorical variable `arm` of the outcome data (each row uses its level's coefficient; with
#' the main effect `arm` in the formula, as an interaction); outcome formulae only. Further arguments of `scaled(x, ...)` set non-default
#' parameters of the association. Every longitudinal response must be named in
#' some `scaled()` term (otherwise an error): all equations are linked. The
#' exception is a model of ONE formula: a longitudinal one is a mixed model without
#' outcomes or links, and one with a survival family (see [families]; written with or without
#' `outcome()`) a survival model without markers.
#'
#' The formulae are given as ONE list (or a single formula): a formula with a
#' `scaled()` term is an outcome, a formula without one is longitudinal and must
#' be the target of some `scaled()` term (see [splitFormulas()]). An outcome
#' without a `scaled()` term is marked on the left-hand side: `outcome(z) ~ ...`
#' (also `outcome(log(z)) ~ ...`, `outcome(k) | trials(n) ~ ...`). A name inside `outcome()`
#' names the response: `outcome(death = time) | event(cause == 1) ~ ...` is the response `death`,
#' a copy of the variable `time`, so that two outcomes may use one variable (competing risks:
#' `outcome(relapse = time) | event(cause == 2) ~ ...` next to it; each is a cause-specific hazard,
#' the other cause censoring it). The name is used wherever a response name is (`data` and `family`
#' lists, results); a column of that name in the data must not contradict it. Within each
#' part the formulae keep the order given; `order` records the order of all
#' formulae as passed, which every result of a model follows (see
#' [modelResponses()]).
#'
#' A formula with `latent(name)` on the left-hand side is a latent equation: an
#' unobserved process with fixed and random effects and `scaled()`
#' terms naming longitudinal responses, to which outcomes link with `scaled(name)`;
#' its options are given as `family = list(name = latentSpec(...))` (see
#' [latentSpec()]). `scaled(x, coef = 1)` fixes a coefficient (e.g. to fix the scale
#' of a latent process).
#'
#' @param form One list of the model's formulae (outcome, longitudinal and
#'   latent, in any order; also a single formula): outcomes are the formulae
#'   with `scaled()` terms or `outcome()` on the left-hand side.
#' @param family Likelihood families of all responses (outcome and
#'   longitudinal): a named list (names = response variables) of family objects
#'   (see [families]), e.g. `list(y = betaFamily(phi = gammaPrec(1, 0.1)))`,
#'   and, for latent equations, [latentSpec()] objects. An
#'   element may also be an INLA likelihood name (`"beta"`; a named character
#'   vector is accepted too), meaning the family's constructor with its
#'   defaults ([inlaFamily()] for likelihoods without a constructor; names are
#'   validated when INLA is installed). Responses not listed get
#'   [gaussianFamily()].
#' @param prior Priors of the fixed effects (T54): a named list (names = responses, also latent
#'   equations) whose elements are a [normalCoef()] (every fixed effect of that response) or a named
#'   list of them, named by term as [fixedEffects()] names the rows (`"(Intercept)"`, `"t"`, `"armB"`),
#'   e.g. `list(y = list(t = normalCoef(0, 1)), x = normalCoef(0, 100))`. Fixed effects without one
#'   keep INLA's default, a normal with mean 0 and precision 0.001 (SD about 31.6).
#' @return A list with elements `out` and `long`, each a list named by response
#'   variable, whose elements are the result of [parseJsmFormula()] with an
#'   added `family` (an `mvremFamily` object; `trials()` / `exposure()` / `event()` / `weights()` on the
#'   left-hand side are checked against it). In outcome elements, `scaled` holds
#'   one association per `scaled()` term of the formula (in the order written;
#'   `target`, `params`, `prior`), and `linkVariables` the grouping variables and
#'   covariates of the linked longitudinal formulae not already used by the
#'   outcome formula (the outcome data must contain them). Also returned:
#'   `variables`, a data frame with one row per variable and role, with columns
#'   `variable`, `role` (`"response"`, `"covariate"`, `"group"` or `"aux"`, the variables of
#'   `trials()` / `exposure()` / `event()` / `weights()`), `part` and
#'   `formula` (response of the formula it occurs in), and `order`, the
#'   response names in the order the formulae were passed.
#' @family pipeline steps
#' @export
collectFormulas <- function(form = NULL, family = NULL, prior = NULL) {
  checkNotPairStyle(family, "family")
  if (is.null(form))
    stop("No model formulae: give `form`, one list of the outcome and longitudinal formulae.",
         call. = FALSE)
  # all formulae parsed, in the order passed; the role comes from the syntax (scaled() terms,
  # `outcome()` / `latent()` on the left-hand side)
  parsed <- splitParsed(form)$parsed
  # T62: one formula with a survival family is a survival model on its own (an outcome without
  # links), written with or without outcome() on the left-hand side
  alone <- isSurvivalAlone(parsed, family)
  if (alone && parsed[[1L]]$part == "long") parsed[[1L]] <- parseJsmFormula(parsed[[1L]]$formula, "out")
  role <- vapply(parsed, `[[`, "", "part")
  byRole <- function(r) {
    p <- parsed[role == r]
    stats::setNames(p, vapply(p, `[[`, "", "response"))
  }
  out <- byRole("out")
  long <- byRole("long")
  latent <- byRole("latent")

  allResp <- vapply(parsed, `[[`, "", "response")
  dup <- unique(allResp[duplicated(allResp)])
  if (length(dup))
    stop("Response(s) defined more than once: ", paste(dup, collapse = ", "), call. = FALSE)

  checkScaledTargets(out, long, latent, alone)
  checkScaledAt(out, long, latent)
  checkOutcomeCovariates(out, long, latent)
  latent <- lapply(latent, addLinkVariables, long = long, latent = latent)
  out <- lapply(out, addLinkVariables, long = long, latent = latent)
  fams <- attachFamilies(out, long, family, latent)
  out <- fams$out
  long <- fams$long
  latent <- fams$latent
  pri <- attachFixedPriors(list(out = out, long = long, latent = latent), prior)
  out <- pri$out
  long <- pri$long
  latent <- pri$latent

  # the order in which the formulae were passed: every result of a model follows it
  # (modelResponses())
  res <- list(out = out, long = long, variables = variableTable(c(out, long, latent)),
              order = allResp)
  if (length(latent)) res$latent <- latent
  res
}

# The latent equations of a collectFormulas() result / model parts (empty list if none; objects
# built before E38 have no `latent`).
latentParts <- function(z) if (is.null(z$latent)) list() else z$latent

# The longitudinal responses an outcome is linked to: the targets of its scaled() terms,
# in the order written (empty for a longitudinal formula or an outcome without scaled()).
scaledTargets <- function(p) vapply(p$scaled, `[[`, "", "target")
# An expression of a parsed formula (its response, a trials() / exposure() / event() / weights()
# input) evaluated in a data frame, with the formula's environment behind it.
evalInData <- function(p, expr, df) eval(expr, df, environment(p$formula))
# The grouping terms of a parsed formula's random-effect blocks (in the order written).
reGroups <- function(p) vapply(p$re, `[[`, "", "group")
# The family of a parsed formula (collectFormulas() attaches one; a standalone parsed formula
# has none: the default Gaussian).
formulaFamily <- function(p) if (is.null(p$family)) defaultFamily() else p$family
# The variables a formula needs in its data: its own (response, covariates, groups, aux) and
# the link variables (an outcome's zero equations); `response = FALSE` leaves the response out.
formulaVariables <- function(p, response = TRUE) {
  v <- p$variables
  if (!response) v <- v[setdiff(names(v), "response")]
  unique(c(unlist(v, use.names = FALSE), p$linkVariables))
}

# collectFormulas(): every scaled() target is a longitudinal response, named once per
# outcome; the model has at least one scaled() term and every longitudinal response is
# the target of one (all equations are linked), unless it is one longitudinal formula
# (a lone `outcome(z) ~` formula: error pointing to that).
checkScaledTargets <- function(out, long, latent = list(), survivalAlone = FALSE) {
  for (o in c(out, latent)) {
    targets <- scaledTargets(o)
    allowed <- if (o$part == "latent") names(long) else c(names(long), names(latent))
    bad <- setdiff(targets, allowed)
    if (length(bad)) {
      if (o$part == "latent" && any(bad %in% names(latent)))
        stop("scaled() in latent(", o$response, ") refers to the latent equation(s) ",
             paste(intersect(bad, names(latent)), collapse = ", "), ": a latent equation can ",
             "only be linked to longitudinal responses.", call. = FALSE)
      stop("scaled() in formula for '", o$response, "' refers to unknown longitudinal ",
           "response(s): ", paste(bad, collapse = ", "), call. = FALSE)
    }
    # T54: one marker may be linked several times with different `at` (two landmark ages)
    keys <- paste(targets, vapply(o$scaled, function(s) deparse1(s$at), ""),
                  vapply(o$scaled, function(s) if (is.null(s$mod)) "" else s$mod, ""))
    dupT <- unique(targets[duplicated(keys)])
    if (length(dupT))
      stop("scaled() in formula for '", o$response, "' is given more than once for: ",
           paste(dupT, collapse = ", "), " (several scaled() terms of one target need different `at`).",
           call. = FALSE)
  }
  if (isSingleLongitudinal(c(out, long, latent)) || survivalAlone) return(invisible())
  if (length(out) == 1L && !length(long) && !length(latent) && !length(out[[1L]]$scaled))
    stop("A model of one formula is a longitudinal model: write it without outcome(), as `",
         out[[1L]]$lhs, " ~ ...`.", call. = FALSE)
  unused <- setdiff(names(latent), unlist(lapply(out, scaledTargets)))
  if (length(unused))
    stop("Latent equation(s) not named in any scaled() term of an outcome: ",
         paste(unused, collapse = ", "), ". Link each to an outcome, e.g. y ~ 1 + scaled(",
         unused[1L], ")", if (!length(out)) " (the model has no outcome formula)", ".",
         call. = FALSE)
  if (!any(vapply(out, function(o) length(o$scaled) > 0L, NA)))
    stop("No scaled() term in the outcome formulae: at least one is required to link an ",
         "outcome to a longitudinal response, e.g. y ~ t + scaled(x1) with x1 ~ t + (1 | id).",
         call. = FALSE)
  unlinked <- setdiff(names(long), unlist(lapply(c(out, latent), scaledTargets)))
  if (length(unlinked))
    stop("Longitudinal response(s) not named in any scaled() term: ",
         paste(unlinked, collapse = ", "), ". Every longitudinal equation must be linked to an ",
         "outcome, e.g. y ~ t + scaled(", unlinked[1L], ").", call. = FALSE)
  invisible()
}

# An outcome must not be a covariate of an equation it is linked to (T54), directly
# (`y ~ scaled(x)` with `x ~ t + y`) or through a latent equation (`y ~ scaled(eta)`,
# `latent(eta) ~ scaled(x)`, `x ~ t + y`): the marker would be explained by the outcome it predicts.
checkOutcomeCovariates <- function(out, long, latent = list()) {
  for (o in out) for (t in scaledTargets(o)) {
    via <- if (t %in% names(latent)) t
    for (f in c(if (is.null(via)) t else c(t, scaledTargets(latent[[t]])))) {
      p <- c(long, latent)[[f]]
      if (is.null(p) || !o$response %in% unlist(p$variables[c("covariate", "group", "aux")])) next
      stop("'", o$response, "' is an outcome linked to '", f, "' (scaled(", t, ")",
           if (!is.null(via) && f != via) paste0(" through latent(", via, ")"), "), so it cannot be ",
           "a covariate of the formula for '", f, "': the equation would be explained by the outcome ",
           "it predicts.", call. = FALSE)
    }
  }
  invisible()
}

# A model of one longitudinal formula (no scaled() term, no outcome() / latent() on the
# left-hand side): a mixed model of its own, without outcomes or links; allowed for
# completeness, while a model of several formulae must link every longitudinal one.
isSingleLongitudinal <- function(parsed)
  length(parsed) == 1L && identical(parsed[[1L]]$part, "long")

# A model of one formula without scaled() terms whose family (in `family`, the argument of
# collectFormulas()) is a survival family (T62): a survival model on its own, without markers or
# links, e.g. the reference model of a joint model. Its formula is an outcome whatever its
# left-hand side (`time | event(status) ~ ...` or `outcome(time) | event(status) ~ ...`).
isSurvivalAlone <- function(parsed, family) {
  if (length(parsed) != 1L || parsed[[1L]]$part == "latent" || length(parsed[[1L]]$scaled))
    return(FALSE)
  f <- checkFamilyList(family, "family")[[parsed[[1L]]$response]]
  if (is.character(f)) f <- familyFromName(f, "family")
  inherits(f, "mvremFamily") && "event" %in% f$aux
}

# A model without links: one longitudinal formula (a mixed model) or one survival outcome (T62).
isUnlinkedModel <- function(forms)
  !length(latentParts(forms)) && length(forms$out) + length(forms$long) == 1L &&
    !any(vapply(forms$out, function(o) length(o$scaled) > 0L, NA))

# The variables a linked formula is evaluated at (its groups and covariates); for a latent
# equation also those of its own targets (its zero rows evaluate them).
linkedVariables <- function(p, long, latent = list()) {
  own <- unlist(p$variables[c("group", "covariate")], use.names = FALSE)
  if (p$part != "latent") return(unique(own))
  # a latent equation is evaluated at its own and its targets' variables; a covariate a target's
  # `at` sets comes from its expression instead (T54)
  tv <- lapply(p$scaled, function(s) {
    v <- linkedVariables(long[[s$target]], long)
    c(setdiff(v, names(s$at)), atVariables(p, s, c(v, own)))
  })
  unique(c(own, unlist(tv, use.names = FALSE)))
}

# An outcome's (or latent equation's) `linkVariables`: the groups and covariates of its
# linked formulae (through a latent equation: also those of the latent's targets) that the
# formula does not use. The outcome data must contain them, because the zero equations of a
# link are evaluated at the outcome rows.
addLinkVariables <- function(o, long, latent = list()) {
  linkVars <- unique(unlist(lapply(o$scaled, function(s) {
    t <- s$target
    v <- linkedVariables(if (t %in% names(latent)) latent[[t]] else long[[t]], long, latent)
    # T54: a covariate set by `at` comes from its expression, not from the outcome's data
    c(setdiff(v, names(s$at)), atVariables(o, s, c(v, unlist(o$variables, use.names = FALSE))), s$by)
  }), use.names = FALSE))
  o$linkVariables <- setdiff(linkVars, unlist(o$variables, use.names = FALSE))
  if (is.null(o$linkVariables)) o$linkVariables <- character()
  o
}

# Each response's family (`family`), checked against the left-hand-side inputs; survival
# families only for outcomes.
attachFamilies <- function(out, long, family, latent = list()) {
  # E38: a latent equation takes a latentSpec() in `family` (its options), never a family
  family <- checkFamilyList(family, "family")
  for (r in names(latent)) {
    spec <- family[[r]]
    if (!is.null(spec) && !inherits(spec, "mvremLatentSpec"))
      stop("'", r, "' is a latent equation (it has no observations): its entry in `family` must ",
           "be latentSpec(...), not a family.", call. = FALSE)
    latent[[r]]$spec <- if (is.null(spec)) latentSpec() else spec
  }
  isSpec <- vapply(family, inherits, NA, "mvremLatentSpec")
  if (any(isSpec[!names(family) %in% names(latent)]))
    stop("latentSpec() in `family` for ", paste(setdiff(names(family)[isSpec], names(latent)), collapse = ", "),
         ", which is not a latent equation (write it as `latent(name) ~ ...`).", call. = FALSE)
  family <- family[!names(family) %in% names(latent)]
  if (!length(family)) family <- NULL

  fams <- resolveFamilies(family, c(names(out), names(long)))
  for (r in names(out)) out[[r]]$family <- fams[[r]]
  for (r in names(long)) long[[r]]$family <- fams[[r]]
  for (p in c(out, long)) checkAux(p)
  survLong <- names(long)[vapply(long, function(p) "event" %in% p$family$aux, NA)]
  if (length(survLong))
    stop("Survival family for longitudinal response(s) ", paste0("'", survLong, "'", collapse = ", "),
         ": survival families are only for outcomes.", call. = FALSE)
  list(out = out, long = long, latent = latent)
}

# The pair style (outcome and longitudinal lists as the first two arguments) was removed in
# 0.3.0: formulae in the second argument (`data` of jsm(), `family` of collectFormulas()) are
# such a call.
# `prior` of collectFormulas() / jsm() (T54): per response a normalCoef() for all its fixed effects
# or a named list of them by term; stored as `fixedPrior` of the parsed formula (the term names
# are checked against the design columns by buildInlaFormula()).
attachFixedPriors <- function(parts, prior) {
  if (is.null(prior)) return(parts)
  isCoef <- function(p) inherits(p, "mvremPrior") && p$target == "coef"
  if (!isNamedList(prior))
    stop("`prior` must be a named list by response, e.g. list(y = list(t = normalCoef(0, 1))).",
         call. = FALSE)
  resp <- unlist(lapply(parts, names), use.names = FALSE)
  bad <- setdiff(names(prior), resp)
  if (length(bad))
    stop("`prior` names do not match any response: ", paste(bad, collapse = ", "), call. = FALSE)
  for (r in names(prior)) {
    pr <- prior[[r]]
    ok <- isCoef(pr) || (isNamedList(pr) && all(vapply(pr, isCoef, NA)))
    if (!ok)
      stop("`prior` for '", r, "' must be normalCoef() (all its fixed effects) or a named list of ",
           "normalCoef() by term, e.g. list(t = normalCoef(0, 1)).", call. = FALSE)
    part <- names(parts)[vapply(parts, function(p) r %in% names(p), NA)][1L]
    parts[[part]][[r]]$fixedPrior <- pr
  }
  parts
}

checkNotPairStyle <- function(x, arg) {
  isForm <- function(f) inherits(f, "formula")
  if (isForm(x) || (is.list(x) && !is.data.frame(x) && length(x) && all(vapply(x, isForm, NA))))
    stop("`", arg, "` is a list of formulae: the pair style (<outcomes>, <longitudinal>) was ",
         "removed. Give all formulae in one list, c(<outcomes>, <longitudinal>); an outcome ",
         "without scaled() is written outcome(z) ~ ....", call. = FALSE)
  invisible()
}

#' Split one list of formulae into outcome and longitudinal formulae
#'
#' A formula with a `scaled()` term or `outcome()` on the left-hand side is an
#' outcome, a formula without either is longitudinal (`latent(name) ~ ...`: a
#' latent equation, in neither part). Used by [collectFormulas()] and [jsm()].
#'
#' Errors: a formula without `scaled()` that no `scaled()` term names (it would
#' be neither linked nor an outcome; mark an outcome without `scaled()` as
#' `outcome(z) ~ ...`; not for a single formula, which is a longitudinal model of
#' its own), and a `scaled()` target that is an outcome. Other problems (unknown targets, duplicated
#' responses, syntax) are reported by [collectFormulas()].
#'
#' @param form A list of formulae (or a single formula).
#' @return `list(out, long)`: the outcome and the longitudinal formulae, each in
#'   the order given.
#' @examples
#' splitFormulas(list(x1 ~ t + (1 | id), y ~ t + scaled(x1)))
#' @family pipeline steps
#' @export
splitFormulas <- function(form) splitParsed(form)[c("out", "long")]

# splitFormulas() with what it parsed: `isOut` per formula and `parsed` (the parsed formulae,
# in the order given), so that collectFormulas() does not parse them again.
splitParsed <- function(form) {
  if (inherits(form, "formula")) form <- list(form)
  if (!is.list(form) || !length(form) ||
      !all(vapply(form, function(f) inherits(f, "formula"), NA)))
    stop("`form` must be a formula or a non-empty list of formulae.", call. = FALSE)
  form <- unname(form)
  # E38: `latent(eta) ~ ...` is a latent equation (it may have scaled() terms too)
  lhsCall <- function(f) if (length(f) == 3L) parseLhs(f[[2L]])$response else NULL
  isLatent <- vapply(form, function(f) isLatentLhs(lhsCall(f)), NA)
  isOut <- !isLatent & vapply(form, function(f)
    isOutcomeLhs(lhsCall(f)) || hasCall(f[[length(f)]], "scaled"), NA)
  parsed <- lapply(seq_along(form), function(i)
    parseJsmFormula(form[[i]], if (isLatent[i]) "latent" else if (isOut[i]) "out" else "long"))
  resp <- vapply(parsed, `[[`, "", "response")
  res <- list(out = form[isOut], long = form[!isOut & !isLatent], latent = form[isLatent],
              isOut = isOut, isLatent = isLatent, parsed = parsed)
  # duplicated responses: reported by collectFormulas()
  if (anyDuplicated(resp)) return(res)
  showForm <- function(i) paste0("`", deparse1(form[[i]]), "`")

  for (i in which(isOut | isLatent)) {
    targets <- scaledTargets(parsed[[i]])
    bad <- intersect(targets, resp[isOut])
    if (length(bad))
      stop(paste0("scaled(", bad, ") in ", showForm(i), " targets ",
                  vapply(match(bad, resp), showForm, ""),
                  ", which is an outcome; a scaled() target must be a ",
                  "longitudinal or latent formula", collapse = "\n"), ".", call. = FALSE)
  }
  targets <- unlist(lapply(parsed[isOut | isLatent], scaledTargets))
  # unknown targets (e.g. a misspelt response): reported by collectFormulas()
  if (!all(targets %in% resp)) return(res)
  unlinked <- which(!isOut & !isLatent & !resp %in% targets)
  # a single longitudinal formula is a model of its own (no outcome, no link)
  if (isSingleLongitudinal(parsed)) unlinked <- integer()
  one <- length(unlinked) == 1L
  if (length(unlinked))
    stop(paste0(vapply(unlinked, showForm, ""), collapse = ", "),
         if (one) " has" else " have", " no scaled() term and ", if (one) "is" else "are",
         " not the target of one: link ", if (one) "it" else "each", " to an outcome with ",
         "scaled(", resp[unlinked[1L]], ") in the outcome's formula, or mark an outcome ",
         "without scaled() as `outcome(", resp[unlinked[1L]], ") ~ ...`.", call. = FALSE)
  res
}

# The likelihood names of INLA (NULL if INLA is not installed).
inlaFamilies <- function() {
  if (!hasInla()) return(NULL)
  names(INLA::inla.models()$likelihood)
}

# Validate a named list / character vector of families (argument `argName`)
# and return it as a list; NULL stays NULL.
checkFamilyList <- function(family, argName) {
  if (is.null(family)) return(NULL)
  if (inherits(family, "mvremFamily"))
    stop("`", argName, "` must be a named list of families, e.g. list(y = ",
         family$kind, "Family()).", call. = FALSE)
  isName <- function(f) is.character(f) && length(f) == 1L && !is.na(f)
  ok <- if (is.character(family)) !anyNA(family) else
    is.list(family) && all(vapply(family, function(f)
      inherits(f, c("mvremFamily", "mvremLatentSpec")) || isName(f), NA))
  if (!ok)
    stop("`", argName, "` must be a named list of family objects (see ?families) or ",
         "INLA likelihood names.", call. = FALSE)
  nms <- names(family)
  if (length(family) && (is.null(nms) || any(nms == "") || anyDuplicated(nms)))
    stop("`", argName, "` must have unique, non-empty names (the response variables).",
         call. = FALSE)
  as.list(family)
}

# Families of the responses `resp`: the default family, replaced by the entries of `family`.
# Elements become mvremFamily objects.
resolveFamilies <- function(family, resp) {
  res <- stats::setNames(lapply(resp, function(r) defaultFamily()), resp)
  family <- checkFamilyList(family, "family")
  unknown <- setdiff(names(family), resp)
  if (length(unknown))
    stop("`family` names do not match any response: ", paste(unknown, collapse = ", "),
         call. = FALSE)
  for (r in names(family)) {
    f <- family[[r]]
    if (inherits(f, "mvremLatentSpec"))
      stop("latentSpec() in `family` is only for latent equations (`latent(name) ~ ...`).",
           call. = FALSE)
    res[[r]] <- if (inherits(f, "mvremFamily")) f else familyFromName(f, "`family`")
  }
  res
}

# trials() / exposure() / event() / weights() on the left-hand side must be used by the family.
checkAux <- function(p) {
  accepted <- c(p$family$aux, if (isTRUE(p$family$weights)) "weights")
  bad <- setdiff(names(p$aux), accepted)
  # B4: one "(it takes ...)" listing the accepted inputs, not one per input; weights()
  # (taken by many families) only when it is itself rejected
  takes <- if ("weights" %in% bad) accepted else p$family$aux
  if (length(bad))
    stop(paste0(bad, "()", collapse = ", "), " on the left-hand side of the formula for '",
         p$response, "' is not used by family '", p$family$family, "'",
         if (length(takes)) paste0(" (it takes ", paste0(takes, "()", collapse = ", "), ")"),
         if ("event" %in% bad) paste0("; event() needs a survival family, e.g. family = list(",
                                      p$response, " = weibullSurvFamily())"),
         ".", call. = FALSE)
  if ("event" %in% p$family$aux && is.null(p$aux$event))
    stop("Survival family '", p$family$family, "' of '", p$response, "' needs the event ",
         "indicator on the left-hand side: `", p$lhs, " | event(status) ~ ...`.", call. = FALSE)
  invisible()
}

# One row per (variable, role, formula) across all parsed formulae.
variableTable <- function(parsed) {
  rows <- lapply(parsed, function(p) {
    v <- p$variables
    n <- lengths(v)
    data.frame(
      variable = unlist(v, use.names = FALSE),
      role = rep(names(v), n),
      part = rep(p$part, sum(n)),
      formula = rep(p$response, sum(n)),
      stringsAsFactors = FALSE
    )
  })
  bindRows(rows, data.frame(variable = character(), role = character(), part = character(),
                            formula = character()))
}

# Data variables used by a formula, by role. all.vars() skips function names,
# so log(y), I(t^2), poly(t, 2), ns(t, df = 3) etc. yield only the variables.
collectVariables <- function(lhs, fixed, re, aux) {
  allVars <- function(exprs) unique(unlist(lapply(exprs, all.vars)))
  vars <- list(
    response = all.vars(lhs),
    covariate = allVars(c(fixed, lapply(re, function(b) b$term[[2L]]))),
    group = allVars(lapply(re, function(b) b$term[[3L]]))
  )
  vars$aux <- if (length(aux)) allVars(aux) else character()
  vars
}

#' Parse a single joint-model formula
#'
#' @param formula A two-sided formula. The left-hand side is the response
#'   (an expression of one variable, e.g. `y` or `log(y)`), optionally
#'   followed by `|` and family inputs (see [families]):
#'   `y | trials(n) ~ ...`, `y | exposure(pt) ~ ...`, `time | event(status) ~ ...` (survival
#'   families: `status` 1 = event at `time`, 0 = right-censored), `y | weights(w) ~ ...`
#'   (observation weights: the precision of row i is multiplied by \eqn{w_i}; gaussian,
#'   Student-t, gamma, beta and [inlaFamily()]). Random effects may be given in lme4
#'   notation, `(1 + t | id)`, or as `re(1 + t | id, ...)` where `...` holds extra
#'   (named) parameters, e.g. `prior = pcSd(u = 1)` (see [priors]); `||` makes the effects
#'   uncorrelated, every design column on its own: also the levels of a factor, `(0 + g || id)`
#'   (lme4 keeps a factor's columns correlated); the group is a variable or an interaction
#'   `site:id` (lme4's nesting `site/id` is an error: write `(1 | site) + (1 | site:id)`). An
#'   effect may appear in one block per group (`(1 | id) + (0 + t | id)`, not
#'   `(1 | id) + (1 + t | id)`). Numeric group levels are in numeric order (relevant for a
#'   structured model such as `re(1 | week, model = "rw1")`, whose k-th level is position k).
#'   With INLA installed, extra arguments of `re()` / `scaled()` that `INLA::f()` does not take
#'   are an error. `.` and the response on its own right-hand side are errors. Data-dependent terms
#'   (`scale(t)`, `poly(t, 2)`, `splines::ns(t, 2)`) keep the centring, scaling and knots of the
#'   response's own data wherever the formula is evaluated (link rows, predictions). Outcome
#'   formulae may contain `scaled(x, ...)` terms, with `prior = normalCoef(...)`
#'   for the association coefficient.
#' @param part Either `"out"` (outcome) or `"long"` (longitudinal).
#' @return A list with elements
#'   * `response`: name of the response variable (e.g. `y` for `log(y) ~ ...`);
#'     used to name formulae, data frames and `scaled()` targets,
#'   * `lhs`: the response expression as written (e.g. `log(y)`, without the
#'     `| trials(n)` part),
#'   * `responseExpr`: the response expression as a call / name,
#'   * `aux`: named list of the family inputs of the left-hand side
#'     (`trials`, `exposure`, `event`, `weights`; expressions), empty if none,
#'   * `part`: `"out"` or `"long"`,
#'   * `formula`: the formula as given by the user,
#'   * `variables`: list with character vectors `response` (variables in the
#'     left-hand side, e.g. `y` for `log(y)`), `covariate` (variables in fixed-effect
#'     terms and on the left of `|` in random-effect terms, e.g. `t` for `I(t^2)`)
#'     `group` (variables on the right of `|`, e.g. `id`, or `a` and `b` for `a:b`)
#'     and `aux` (variables of `trials()` / `exposure()` / `event()` / `weights()`),
#'   * `fixedFormula`: the fixed-effects part only (no random effects, no `scaled()`),
#'   * `lme4Formula`: formula with `re()` replaced by lme4 bar terms and `scaled()` removed,
#'   * `re`: list of random-effect blocks, each with `term` (the lme4 bar expression),
#'     `group` (grouping factor name), `correlated` (`FALSE` for `||`) and
#'     `params` (named list of extra arguments, evaluated in the formula environment)
#'     and `prior` (the `prior` argument, see [priors], or `NULL`),
#'   * `scaled`: (outcome formulae only) list of the formula's `scaled()` terms,
#'     each with `target` (longitudinal response name), `params` and `prior`
#'     (a `normalCoef()` prior of the association coefficient, or `NULL`).
#' @family pipeline steps
#' @export
parseJsmFormula <- function(formula, part = c("out", "long", "latent")) {
  part <- match.arg(part)
  if (!inherits(formula, "formula") || length(formula) != 3L)
    stop("Each model formula must be a two-sided formula.", call. = FALSE)

  env <- environment(formula)
  lhsParts <- parseLhs(formula[[2L]])
  # E38: `latent(eta) ~ ...` is an unobserved latent equation whatever part it was given in
  # (the role is decided by the syntax, as for outcomes and longitudinal formulae)
  if (isLatentLhs(lhsParts$response)) {
    part <- "latent"
    lhsParts <- parseLatentLhs(lhsParts)
  } else if (isOutcomeLhs(lhsParts$response)) {
    # `outcome(z) ~ ...`: an outcome, also without scaled() terms
    if (part == "latent")
      stop("A latent equation needs `latent(name)` on the left-hand side (found '",
           deparse1(formula[[2L]]), "').", call. = FALSE)
    part <- "out"
    lhsParts <- parseOutcomeLhs(lhsParts)
  } else if (part == "latent") {
    stop("A latent equation needs `latent(name)` on the left-hand side (found '",
         deparse1(formula[[2L]]), "').", call. = FALSE)
  }
  responseExpr <- lhsParts$response
  lhs <- deparse1(responseExpr)
  response <- all.vars(responseExpr)
  if (length(response) != 1L)
    stop("The left-hand side of a formula must contain exactly one variable (found '",
         lhs, "').", call. = FALSE)
  # T54: `.` (all other columns) has no meaning when one data frame serves several formulae
  if ("." %in% all.names(formula[[3L]]))
    stop("`.` is not supported (formula for '", response, "'): the data serve several formulae, ",
         "so list the covariates of each.", call. = FALSE)
  terms <- flattenTerms(formula[[3L]])

  keep <- list()
  fixed <- list()
  fixedTerms <- list()
  re <- list()
  scaled <- list()

  for (tm in terms) {
    e <- tm$expr
    # B3: any number of brackets around a bar term is a random-effect block (as in lme4)
    inner <- stripParens(e)
    if (is.call(e) && identical(e[[1L]], quote(re))) {
      blk <- parseRe(e, env, response)
      checkNestedGroup(blk$term, response, e)
      re[[length(re) + 1L]] <- blk
      keep[[length(keep) + 1L]] <- list(expr = call("(", lme4Bar(blk$term)), sign = tm$sign)
    } else if (is.call(e) && identical(e[[1L]], quote(scaled))) {
      if (part == "long")
        stop("scaled() is only allowed in outcome and latent formulae (found in formula for '",
             response, "').", call. = FALSE)
      scaled[[length(scaled) + 1L]] <- parseScaled(e, env, response)
    } else if (!is.null(si <- scaledInteraction(e))) {
      # T54: `scaled(x):z` = an association varying with the numeric variable z (gamma_z * z * u)
      if (part != "out")
        stop("`", deparse1(e), "` is only allowed in outcome formulae (formula for '", response, "').",
             call. = FALSE)
      s <- parseScaled(si$scaled, env, response)
      if (!is.null(s$by))
        stop("`", deparse1(e), "`: `by` and an interaction cannot be combined (formula for '",
             response, "').", call. = FALSE)
      s$mod <- si$mod
      scaled[[length(scaled) + 1L]] <- s
    } else if (isBar(inner)) {
      checkNestedGroup(inner, response)
      re[[length(re) + 1L]] <- makeReBlock(inner, list())
      keep[[length(keep) + 1L]] <- list(expr = call("(", lme4Bar(inner)), sign = tm$sign)
    } else {
      # B2: only nested CALLS re(...) / scaled(...) are errors; a variable named `re` is a covariate
      if (hasCall(e, c("re", "scaled")))
        stop("re() and scaled() must be top-level terms (formula for '", response, "').",
             call. = FALSE)
      # B21: model.matrix() drops offset() terms, so the offset would be lost silently
      if (hasCall(e, "offset"))
        stop("offset() is not supported (formula for '", response, "'): give the exposure of a ",
             "count response on the left-hand side, `", response, " | exposure(e) ~ ...`.",
             call. = FALSE)
      keep[[length(keep) + 1L]] <- tm
      fixed[[length(fixed) + 1L]] <- e
      fixedTerms[[length(fixedTerms) + 1L]] <- tm
    }
  }

  lme4Formula <- buildFormula(responseExpr, keep, env)

  res <- list(
    response = response,
    lhs = lhs,
    responseExpr = responseExpr,
    aux = lhsParts$aux,
    part = part,
    formula = formula,
    lme4Formula = lme4Formula,
    fixedFormula = buildFormula(responseExpr, fixedTerms, env),
    variables = collectVariables(responseExpr, fixed, re, lhsParts$aux),
    re = re
  )
  # the variables of `scaled(x):z` are covariates of the outcome (in its data)
  mods <- unlist(lapply(scaled, `[[`, "mod"))
  res$variables$covariate <- union(res$variables$covariate, mods)
  # T54: `x ~ x`, `x ~ t + (1 | x)`, `x | weights(x) ~ ...`
  self <- intersect(response, unlist(res$variables[c("covariate", "group", "aux")]))
  if (length(self))
    stop("The response '", response, "' is also used on the right-hand side of its own formula (`",
         deparse1(formula), "`).", call. = FALSE)
  checkDuplicateEffects(re, response)
  # T54: `outcome(death = time) ~ ...`: the data column the response `death` is copied from
  if (!is.null(lhsParts$source)) res$source <- lhsParts$source
  # a latent equation has no data column of its own: its "response" is only a name
  if (part == "latent") res$variables$response <- character()
  if (part != "long") res$scaled <- scaled
  res
}

# `scaled(x):z` or `z:scaled(x)` (T54) -> list(scaled = the scaled() call, mod = "z"); NULL for any
# other term.
scaledInteraction <- function(e) {
  if (!is.call(e) || !identical(e[[1L]], quote(`:`)) || length(e) != 3L) return(NULL)
  isS <- function(a) is.call(a) && identical(a[[1L]], quote(scaled))
  if (isS(e[[2L]]) && is.name(e[[3L]])) return(list(scaled = e[[2L]], mod = as.character(e[[3L]])))
  if (isS(e[[3L]]) && is.name(e[[2L]])) return(list(scaled = e[[3L]], mod = as.character(e[[2L]])))
  NULL
}

# `latent(eta)` on the left-hand side of a formula (E38).
isLatentLhs <- function(e) is.call(e) && identical(e[[1L]], quote(latent))

# `outcome(z)` on the left-hand side of a formula: an outcome, with or without scaled() terms.
isOutcomeLhs <- function(e) is.call(e) && identical(e[[1L]], quote(outcome))

# The left-hand side `outcome(expr)` -> `expr` as the response; family inputs may follow outside
# (`outcome(k) | trials(n)`) or inside (`outcome(k | trials(n))`), not both.
parseOutcomeLhs <- function(lhsParts) {
  e <- lhsParts$response
  if (length(e) != 2L)
    stop("outcome() takes exactly one argument, the response, e.g. ",
         "`outcome(z) ~ 1 + t + (1 | id)` or, named, `outcome(death = time) | event(cause == 1) ~ ...` ",
         "(found `", deparse1(e), "`).", call. = FALSE)
  inner <- parseLhs(e[[2L]])
  if (length(inner$aux) && length(lhsParts$aux))
    stop("Family inputs given both inside and after outcome() (found `", deparse1(e), " | ...`).",
         call. = FALSE)
  res <- list(response = inner$response, aux = c(inner$aux, lhsParts$aux))
  # T54: `outcome(death = time)` names the response `death`, a copy of the variable `time` (two
  # outcomes of one variable: competing risks); the name replaces the variable in the expression
  name <- if (is.null(names(e))) "" else names(e)[2L]
  v <- all.vars(res$response)
  if (name == "" || length(v) != 1L || name == v) return(res)
  if (make.names(name) != name)
    stop("The name '", name, "' in `", deparse1(e), "` is not a syntactic name.", call. = FALSE)
  res$response <- eval(call("substitute", res$response, stats::setNames(list(as.name(name)), v)))
  res$source <- v
  res
}

# The left-hand side `latent(name)` -> the name as response; no family inputs.
parseLatentLhs <- function(lhsParts) {
  e <- lhsParts$response
  if (length(lhsParts$aux))
    stop("A latent equation has no observations, so its left-hand side takes no ",
         paste0(names(lhsParts$aux), "()", collapse = ", "), " (found `", deparse1(e), " | ...`).",
         call. = FALSE)
  if (length(e) != 2L || !is.name(e[[2L]]) || (!is.null(names(e)) && names(e)[2L] != ""))
    stop("latent() takes exactly one unnamed argument, the name of the latent process, e.g. ",
         "`latent(eta) ~ 1 + t + (1 | id) + scaled(x1)` (found `", deparse1(e), "`).", call. = FALSE)
  list(response = e[[2L]], aux = list())
}

# Family inputs allowed on the left-hand side: y | trials(n) + exposure(E),
# time | event(status) for survival families, y | weights(w) (observation
# weights: INLA `scale`, families that honour it).
auxTerms <- c("trials", "exposure", "event", "weights")

# Split the left-hand side into the response expression and the family inputs.
parseLhs <- function(e) {
  if (!(is.call(e) && identical(e[[1L]], quote(`|`))))
    return(list(response = e, aux = list()))
  aux <- list()
  for (tm in flattenTerms(e[[3L]])) {
    a <- tm$expr
    fn <- if (is.call(a) && is.name(a[[1L]])) as.character(a[[1L]]) else ""
    if (tm$sign < 0 || !fn %in% auxTerms)
      stop("Unsupported term on the left-hand side after `|`: ", deparse1(a), "; use ",
           paste0(auxTerms, "()", collapse = " or "), ".", call. = FALSE)
    if (length(a) != 2L || (!is.null(names(a)) && names(a)[2L] != ""))
      stop(fn, "() takes exactly one unnamed argument (found ", deparse1(a), ").",
           call. = FALSE)
    if (!is.null(aux[[fn]]))
      stop(fn, "() is given more than once on the left-hand side.", call. = FALSE)
    aux[[fn]] <- a[[2L]]
  }
  list(response = e[[2L]], aux = aux)
}

# Split a RHS expression into additive terms, keeping track of the sign.
flattenTerms <- function(e, sign = 1L) {
  if (is.call(e) && identical(e[[1L]], quote(`+`))) {
    if (length(e) == 2L) return(flattenTerms(e[[2L]], sign))
    return(c(flattenTerms(e[[2L]], sign), flattenTerms(e[[3L]], sign)))
  }
  if (is.call(e) && identical(e[[1L]], quote(`-`))) {
    if (length(e) == 2L) return(flattenTerms(e[[2L]], -sign))
    return(c(flattenTerms(e[[2L]], sign), flattenTerms(e[[3L]], -sign)))
  }
  list(list(expr = e, sign = sign))
}

isBar <- function(e) {
  is.call(e) && (identical(e[[1L]], quote(`|`)) || identical(e[[1L]], quote(`||`)))
}

# Remove any number of enclosing parentheses: ((1 | id)) -> 1 | id.
stripParens <- function(e) {
  while (is.call(e) && identical(e[[1L]], quote(`(`)) && length(e) == 2L) e <- e[[2L]]
  e
}

# TRUE if the expression contains a call to one of `fns` (a variable of that name is not a call).
hasCall <- function(e, fns) {
  if (!is.call(e)) return(FALSE)
  if (is.name(e[[1L]]) && as.character(e[[1L]]) %in% fns) return(TRUE)
  any(vapply(as.list(e), hasCall, NA, fns = fns))
}

# The bar term for lme4: an intercept-only `||` block becomes `|` (the same model), because
# lme4's double-bar expansion of (1 || id) yields the unparsable `(1|id)+(0+|id)` (B1).
lme4Bar <- function(bar) {
  if (!identical(bar[[1L]], quote(`||`))) return(bar)
  lhsTerms <- stats::terms(stats::as.formula(call("~", bar[[2L]])))
  if (length(attr(lhsTerms, "term.labels"))) return(bar)
  bar[[1L]] <- quote(`|`)
  bar
}

# lme4's nesting `(1 | a/b)` (= `(1 | a) + (1 | a:b)`) is not expanded: an error giving the
# blocks to write instead (T54; before, the group became `a:b` alone without a word). `call` = the
# re() call when the block was written as one (the rewrite keeps its arguments).
checkNestedGroup <- function(bar, response, call = NULL) {
  if (!hasCall(bar[[3L]], "/")) return(invisible())
  parts <- function(g) {
    g <- stripParens(g)
    if (is.call(g) && identical(g[[1L]], quote(`/`))) c(parts(g[[2L]]), list(g[[3L]])) else list(g)
  }
  levels <- parts(bar[[3L]])
  groups <- vapply(seq_along(levels), function(i)
    paste(vapply(levels[seq_len(i)], deparse1, ""), collapse = ":"), "")
  blocks <- vapply(groups, function(g) {
    b <- bar
    b[[3L]] <- str2lang(g)
    if (is.null(call)) return(paste0("(", deparse1(b), ")"))
    call[[2L]] <- b
    deparse1(call)
  }, "")
  stop("Nested grouping `", deparse1(bar[[3L]]), "` is not expanded (formula for '", response,
       "'): write one block per level, `", paste(blocks, collapse = " + "), "`.", call. = FALSE)
}

# One random-effect block as the parser stores it: the bar term, its group (deparsed right
# side), `correlated` (`|` vs `||`), the extra f() arguments and the block prior.
makeReBlock <- function(bar, params, prior = NULL) {
  list(
    term = bar,
    group = deparse1(bar[[3L]]),
    correlated = identical(bar[[1L]], quote(`|`)),
    params = params,
    prior = prior
  )
}

# Random-effect blocks of one formula with the same group must not share an effect (T54):
# `(1 | id) + (1 | id)` or `(1 | id) + (1 + t | id)` would give two intercepts per subject that
# only their sum identifies. Effects are compared by term label (`(Intercept)` for the intercept).
checkDuplicateEffects <- function(re, response) {
  seen <- list()
  for (b in re) {
    tt <- stats::terms(stats::as.formula(call("~", b$term[[2L]]), env = emptyenv()))
    eff <- c(if (attr(tt, "intercept") == 1L) "(Intercept)", attr(tt, "term.labels"))
    both <- intersect(eff, seen[[b$group]])
    if (length(both))
      stop("Random effect(s) ", paste0("`", both, "`", collapse = ", "), " of group '", b$group,
           "' given in more than one block (formula for '", response, "'): each effect may ",
           "appear in one block per group, e.g. `(1 + t | id)` or `(1 | id) + (0 + t | id)`.",
           call. = FALSE)
    seen[[b$group]] <- c(seen[[b$group]], eff)
  }
  invisible()
}

# The extra arguments of re() / scaled() are f() arguments (besides mvrem's own `own`): with INLA
# installed, a name f() does not take is an error (T54; INLA would otherwise fail with a message
# about its own internals, or ignore it), with the closest name suggested.
checkFArguments <- function(params, own, what, response) {
  if (!length(params) || !hasInla()) return(invisible())
  known <- c(own, setdiff(names(formals(INLA::f)), "..."))
  bad <- setdiff(names(params), known)
  if (!length(bad)) return(invisible())
  near <- unique(unlist(lapply(bad, function(b) {
    d <- utils::adist(b, known)[1L, ]
    known[d == min(d) & d <= 2 & d < nchar(b) / 2]
  })))
  stop("Unknown argument(s) of ", what, "(): ", paste0("`", bad, "`", collapse = ", "),
       " (formula for '", response, "'). ", what, "() takes ",
       paste0("`", c("prior", own), "`", collapse = ", "),
       " and the arguments of INLA's f() (see ?INLA::f)",
       if (length(near)) paste0("; did you mean ", paste0("`", near, "`", collapse = ", "), "?")
       else ".", call. = FALSE)
}

# Evaluate the extra (named) arguments of an re()/scaled() call.
extraParams <- function(args, env, what, response) {
  if (!length(args)) return(list())
  nms <- names(args)
  if (is.null(nms) || any(nms == ""))
    stop("All extra arguments of ", what, "() must be named (formula for '",
         response, "').", call. = FALSE)
  lapply(args, eval, envir = env)
}

# A `re(bar, ...)` term -> RE block (makeReBlock()): the bar term (any brackets stripped),
# the named extra arguments evaluated in `env` (f() arguments), `prior` taken out of them.
parseRe <- function(e, env, response) {
  args <- as.list(e)[-1L]
  if (length(args)) args[[1L]] <- stripParens(args[[1L]])  # re((1 | id)) as in lme4 (B3)
  if (!length(args) || !isBar(args[[1L]]))
    stop("The first argument of re() must be a random-effects term like `1 + t | id` ",
         "(formula for '", response, "').", call. = FALSE)
  a <- termArguments(args, env, "re", response, priorOk = function(pr) pr$target != "coef",
                     priorMsg = "must be created by a prior constructor (gammaPrec(), pcSd(), halfNormalSd(), halfCauchySd(), wishartPrec())")
  makeReBlock(args[[1L]], a$params, a$prior)
}

# The named extra arguments of a re() / scaled() term (`args` = all its arguments; the first
# must be unnamed): the f() parameters evaluated in `env` and the `prior` taken out of them,
# which must be NULL or an mvremPrior accepted by `priorOk` (else an error with `priorMsg`).
termArguments <- function(args, env, what, response, priorOk, priorMsg, own = character()) {
  if (!is.null(names(args)) && names(args)[1L] != "")
    stop("The first argument of ", what, "() must not be named (formula for '", response, "').",
         call. = FALSE)
  params <- extraParams(args[-1L], env, what, response)
  prior <- params[["prior"]]
  params <- params[names(params) != "prior"]
  if (!length(params)) params <- list()
  checkFArguments(params, own, what, response)
  if (!is.null(prior) && !(inherits(prior, "mvremPrior") && priorOk(prior)))
    stop("`prior` in ", what, "() ", priorMsg, "; raw INLA settings go in `hyper` ",
         "(formula for '", response, "').", call. = FALSE)
  list(params = params, prior = prior)
}

# A `scaled(x, ...)` term -> list(target = "x", params, prior): named extra arguments evaluated
# in `env` (f() arguments of the scaled copy), `prior` (normalCoef() only) taken out of them.
parseScaled <- function(e, env, response) {
  args <- as.list(e)[-1L]
  x <- if (length(args)) args[[1L]] else NULL
  if (!is.name(x))
    stop("The first argument of scaled() must be the name of a longitudinal ",
         "response, e.g. scaled(x1) (formula for '", response, "').", call. = FALSE)
  # T54: `at` is kept unevaluated (its values are expressions of the outcome's data)
  at <- NULL
  if ("at" %in% names(args)) {
    at <- parseAt(args[["at"]], as.character(x), response)
    args <- args[names(args) != "at"]
  }
  # T54: `by` names a variable of the outcome data (one coefficient per level)
  by <- NULL
  if ("by" %in% names(args)) {
    by <- args[["by"]]
    if (!is.name(by))
      stop("`by` in scaled(", as.character(x), ") must be the name of a categorical variable of the ",
           "outcome data, e.g. scaled(", as.character(x), ", by = group) (formula for '", response, "').",
           call. = FALSE)
    by <- as.character(by)
    args <- args[names(args) != "by"]
  }
  a <- termArguments(args, env, "scaled", response, priorOk = function(pr) pr$target == "coef",
                     priorMsg = "must be normalCoef()", own = c("coef", "at", "by"))
  # E38: `coef = c` fixes the association coefficient at c (e.g. to fix the scale of a latent)
  coef <- a$params[["coef"]]
  a$params <- a$params[names(a$params) != "coef"]
  if (!length(a$params)) a$params <- list()
  if (!is.null(coef)) {
    if (!isNumber(coef) || !is.finite(coef))
      stop("`coef` in scaled(", as.character(x), ") must be one finite number (formula for '",
           response, "').", call. = FALSE)
    if (!is.null(a$prior))
      stop("scaled(", as.character(x), ") has both `coef` (a fixed coefficient) and `prior` ",
           "(formula for '", response, "'): give one.", call. = FALSE)
  }
  list(target = as.character(x), params = a$params, prior = a$prior, coef = coef, at = at, by = by)
}

# `at` of scaled(x, at = list(t = 0)) (T54): the values of covariates of x at which the link
# evaluates x, as unevaluated expressions of the outcome's data (`t = 0`, `t = t - 1`, `t = tBase`):
# a named list of expressions.
parseAt <- function(e, target, response) {
  ok <- is.call(e) && identical(e[[1L]], quote(list)) && length(e) > 1L
  nms <- if (ok) names(as.list(e)[-1L]) else NULL
  if (!ok || is.null(nms) || any(nms == "") || anyDuplicated(nms))
    stop("`at` in scaled(", target, ") must be a list of named values, e.g. ",
         "scaled(", target, ", at = list(t = 0)) (formula for '", response, "').", call. = FALSE)
  as.list(e)[-1L]
}

# The outcome rows as a link sees them (T54): the rows of `df` (an outcome's data) with the
# covariates named in `at` of the scaled() term `s` set to their values, computed in the
# original rows (`t = t - 1` uses the outcome's own t); `df` unchanged without `at`.
linkData <- function(o, s, df) {
  if (is.null(s$at)) return(df)
  vals <- lapply(s$at, function(e) rep_len(evalInData(o, e, df), nrow(df)))
  for (v in names(vals)) df[[v]] <- vals[[v]]
  df
}

# A scaled() term for display: its target, with `at` and `by` as written (`x (t = 0)`, `x (by g)`).
scaledLabel <- function(s) {
  opts <- c(if (!is.null(s$at)) atLabel(s), if (!is.null(s$by)) paste("by", s$by))
  lab <- if (!length(opts)) s$target else paste0(s$target, " (", paste(opts, collapse = ", "), ")")
  if (!is.null(s$mod)) paste0(lab, ":", s$mod) else lab
}

# The `at` of a scaled() term for display (`t = 0, arm = "A"`; NA without `at`).
atLabel <- function(s) {
  if (is.null(s$at)) return(NA_character_)
  paste(names(s$at), "=", vapply(s$at, deparse1, ""), collapse = ", ")
}

# The scaled() terms of an outcome / latent equation `o` that target `target` (several with
# different `at`, T54), and the terms' outcome rows with the covariates of their `at` set, bound:
# the rows at which the target's zero field is evaluated for `o`.
scaledTermsOf <- function(o, target) Filter(function(s) s$target == target, o$scaled)
linkDataAll <- function(o, target, df)
  do.call(rbind, lapply(scaledTermsOf(o, target), function(s) linkData(o, s, df)))

# The levels of the `by` variable of a scaled() term in an outcome's data (factor levels present, in
# their order; else the sorted values): one association coefficient each.
byLevels <- function(s, df) {
  v <- df[[s$by]]
  if (is.factor(v)) levels(droplevels(v)) else sort(unique(as.character(v[!is.na(v)])))
}

# The data variables of the `at` expressions of a scaled() term of `o`: the variables known to
# the model (`known`: the outcome's and the target's) and any other that is not a constant of the
# formula's environment (a number defined there, `at = list(t = tBase)`).
atVariables <- function(o, s, known) {
  v <- unique(unlist(lapply(s$at, all.vars), use.names = FALSE))
  env <- environment(o$formula)
  isConst <- vapply(v, function(x) exists(x, envir = env) && !is.function(get(x, envir = env)), NA)
  v[v %in% known | !isConst]
}

# `at` and `by` of the scaled() terms (T54): only in outcome formulae; `at` for a longitudinal
# target, setting covariates of that target.
checkScaledAt <- function(out, long, latent) {
  for (o in out) for (s in o$scaled) if (!is.null(s$mod) && s$target %in% names(latent))
    stop("`scaled(", s$target, "):", s$mod, "` (formula for '", o$response, "'): an interaction is ",
         "available for longitudinal targets only, not for a latent equation (yet).", call. = FALSE)
  for (o in latent) for (s in o$scaled) if (!is.null(s$by))
    stop("`by` in scaled(", s$target, ") is not available in latent equations yet (latent(",
         o$response, ")).", call. = FALSE)
  # `at` in an outcome (longitudinal targets) or, T54, in a latent equation (its points)
  for (o in c(out, latent)) for (s in o$scaled) {
    if (is.null(s$at)) next
    if (s$target %in% names(latent))
      stop("`at` in scaled(", s$target, ") (formula for '", o$response, "'): '", s$target,
           "' is a latent equation, evaluated at its own points; `at` sets covariates of a ",
           "longitudinal response.", call. = FALSE)
    cov <- long[[s$target]]$variables$covariate
    bad <- setdiff(names(s$at), cov)
    if (length(bad))
      stop("`at` in scaled(", s$target, ") (formula for '", o$response, "') sets ",
           paste0("`", bad, "`", collapse = ", "), ", not a covariate of ", s$target,
           if (length(cov)) paste0(" (its covariates: ", paste(cov, collapse = ", "), ")")
           else " (it has none)", ".", call. = FALSE)
  }
  invisible()
}

# A formula `lhs ~ terms` from a list of terms (expr + sign, as the parser collected them),
# in the formula's environment; an empty term list gives `lhs ~ 1`.
buildFormula <- function(lhs, terms, env) {
  rhs <- NULL
  for (tm in terms) {
    if (is.null(rhs)) {
      rhs <- if (tm$sign > 0) tm$expr else call("-", tm$expr)
    } else {
      rhs <- call(if (tm$sign > 0) "+" else "-", rhs, tm$expr)
    }
  }
  if (is.null(rhs)) rhs <- 1
  f <- call("~", lhs, rhs)
  stats::as.formula(f, env = env)
}

# The fixed-effect columns of a response: one per design-matrix column (factor levels expand),
# named by the `fixed` template; `columns` = c(<INLA column name> = <model.matrix column>),
# empty (B22) for a formula without fixed effects (`y ~ 0 + (1 | id)`).
fixedTerms <- function(p, df, nm) {
  f <- p$fixedFormula
  for (v in p$variables$covariate) {         # R's contrasts error would not name the variable
    z <- df[[v]]
    if (!is.numeric(z) && length(unique(z[!is.na(z)])) < 2L)
      stop("Covariate `", v, "` of the formula for '", p$response, "' has a single value",
           if (length(unique(z[!is.na(z)]))) paste0(" ('", unique(z[!is.na(z)]), "')"),
           ": a categorical covariate needs at least two.", call. = FALSE)
  }
  X <- stats::model.matrix(stats::delete.response(stats::terms(f)), df)
  cols <- colnames(X)
  names(cols) <- if (length(cols)) fillName(nm$fixed, resp = p$response, term = inlaTermName(cols, nm))
  list(formula = f, columns = cols)
}
