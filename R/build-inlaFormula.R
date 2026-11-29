#' Naming scheme for INLA formula variables
#'
#' Templates used to name the columns, latent fields and index values of the
#' INLA formula. Placeholders in braces are filled in by [buildInlaFormula()]:
#' `{resp}` response, `{term}` design-matrix term (intercept shown as
#' `intercept`), `{terms}` terms of a random-effect block joined by `sep`,
#' `{group}` grouping term, `{level}` grouping level, `{long}` / `{out}`
#' longitudinal / outcome response, `{vars}` grouping variables and covariates of
#' the longitudinal formula joined by `sep`, `{values}` their values joined by
#' `valueSep`. Names are made syntactic by replacing other characters by `.`.
#' A placeholder a template cannot use is an error. `interceptLabel` is not a
#' template: it is how the intercept is written in result tables and plots
#' (`"(Intercept)"` as base R; the INLA names use `intercept`, default `1`).
#'
#' The default reproduces names like `y_1`, `y_t_id`, `x1_TO_y_id_t`, `y_Ntrials`,
#' `y_FROM_x1_id_t` and index values like `"y|1|S001"`, `"x1|TO|y|S001|0.5"`.
#' The scheme in use can be set globally with `options(mvrem.naming = namingScheme(...))`.
#'
#' @param ... Templates overriding the defaults, e.g. `zeroWeight = "w_{long}"`.
#' @return A named list of templates.
#' @family pipeline steps
#' @export
namingScheme <- function(...) {
  defaults <- list(
    responseObject = "MX",           # response matrix of the INLA model
    levelsObject = "LEVELS",         # list holding the `values` of the f() terms
    response = "{resp}_{resp}",      # response column
    zeroResponse = "{resp}_{resp}_0eq",
    trials = "{resp}_Ntrials",       # trials() column (INLA `Ntrials`)
    exposure = "{resp}_E",           # exposure() column (INLA `E`)
    event = "{resp}_event",          # event() column (status of an `inla.surv` response)
    weights = "{resp}_scale",        # weights() column (INLA `scale`)
    intercept = "1",                 # the intercept in INLA names (`y_1`)
    interceptLabel = "(Intercept)",  # the intercept in result tables and plots (not a template)
    fixed = "{resp}_{term}",         # fixed-effect covariate column (also RE weight)
    reIndex = "{resp}_{term}_{group}",
    reLevels = "{resp}_{terms}_{group}",
    reValue = "{resp}|{term}|{level}",
    zeroIndex = "{long}_TO_{out}_{vars}",
    zeroWeight = "{long}_WEIGHT",
    zeroValue = "{long}|TO|{out}|{values}",
    scaledIndex = "{out}_FROM_{long}_{vars}",
    latentField = "{resp}_LATENT_{vars}",   # field of a latent equation (E38)
    latentValue = "{resp}|LATENT|{values}",
    sep = "_",
    valueSep = "|"
  )
  user <- list(...)
  bad <- setdiff(names(user), names(defaults))
  if (length(bad))
    stop("Unknown naming template(s): ", paste(bad, collapse = ", "), call. = FALSE)
  res <- utils::modifyList(defaults, user)
  for (tpl in names(res)) {
    if (!is.character(res[[tpl]]) || length(res[[tpl]]) != 1L || is.na(res[[tpl]]))
      stop("Naming template `", tpl, "` must be a single string.", call. = FALSE)
    allowed <- templatePlaceholders[[tpl]]
    found <- regmatches(res[[tpl]], gregexpr("\\{[^{}]*\\}", res[[tpl]]))[[1L]]
    unknown <- setdiff(found, paste0("{", allowed, "}"))
    if (length(unknown))
      stop("Unknown placeholder(s) ", paste(unknown, collapse = ", "), " in naming template `", tpl,
           "`", if (length(allowed)) paste0(" (allowed: ", paste0("{", allowed, "}", collapse = ", "), ")"),
           ".", call. = FALSE)
  }
  res
}

# The placeholders each template may use (what fillName() / fillValue() supply for it).
templatePlaceholders <- list(
  response = "resp", zeroResponse = "resp", trials = "resp", exposure = "resp", event = "resp",
  weights = "resp",
  fixed = c("resp", "term"), reIndex = c("resp", "term", "group"), reLevels = c("resp", "terms", "group"),
  reValue = c("resp", "term", "level"), zeroIndex = c("long", "out", "vars"), zeroWeight = "long",
  zeroValue = c("long", "out", "values"), scaledIndex = c("out", "long", "vars"),
  latentField = c("resp", "vars"), latentValue = c("resp", "values")
)

# The label of a random / fixed effect in result tables and plots: the intercept as
# `naming$interceptLabel` (default `(Intercept)`, as base R), other effects as their column.
# The display label of a design column: `interceptLabel` for `(Intercept)`, else the column
# (the only place that spells the intercept's label; its INLA-name piece is inlaTermName()).
effectLabel <- function(e, naming) ifelse(e == "(Intercept)", naming$interceptLabel, e)
# effectLabel() with the naming scheme of a model (or of a buildInlaFormula() result).
modelEffectLabel <- function(x, e) effectLabel(e, if (!is.null(x$inla)) x$inla$naming else x$naming)
# The label "<effects> | <group>" of random effects (several effects joined by ", ").
effectGroupLabel <- function(effects, group, naming)
  paste0(paste(effectLabel(effects, naming), collapse = ", "), " | ", group)
# The label "<long> -> <out>" of an association.
linkLabel <- function(long, out) paste0(long, " -> ", out)

# The level of a `by` coefficient for display (`g = A`; NA without `by`), T54.
byLabel <- function(by, level) if (is.null(by)) NA_character_ else paste0(by, " = ", level)

#' Build the INLA formula of a joint model
#'
#' Translates the parsed formulae ([collectFormulas()]) and the prepared data
#' ([prepareData()]) into a single INLA formula, using the names given by
#' `naming` (see [namingScheme()]). Terms, per response:
#' * **fixed**: one covariate column per design-matrix column (`y_1`, `y_t`);
#' * **random**: per random-effect block; a single effect or uncorrelated
#'   effects (`||`) give one `iid` term per effect, correlated effects (`|`)
#'   give an `iid<k>d` term (`iidkd` for k > 5) for the first effect and `copy`
#'   terms for the others. Slopes use the fixed covariate column as weight.
#'   Indices are labels (`"y|t|S001"`) listed in `LEVELS`;
#' * **zero-equation** (longitudinal responses, one per linked outcome; an outcome
#'   is linked to the longitudinal responses of its `scaled()` terms): latent field `x1_TO_y_id_t` with weight `x1_WEIGHT`
#'   (equation `0 = eta_x1 - u`), indexed by the grouping variables and
#'   covariates of the longitudinal formula at the outcome rows; the precision
#'   of `u` is fixed and small (`initial = -6`, diffuse), so `u` follows the
#'   zero equations;
#' * **scaled** (outcome responses, one per `scaled()` term):
#'   `y_FROM_x1_id_t`, a scaled copy of the corresponding zero-equation field.
#'   The prior of the scaling coefficient is set by `scaled(x1, prior =
#'   normalCoef(...))` (default: `normalCoef(0, 10)`); other parameters by the
#'   further arguments of `scaled(x1, ...)`.
#'
#' A `prior` given in `re(...)` / `scaled(...)` (see [priors]) sets the `hyper`
#' argument of the term. Other parameters given in `re(...)` / `scaled(...)` override
#' the defaults (nested lists such as `hyper` are merged; a warning is given when
#' `hyper` replaces the distribution set by `prior`).
#'
#' The likelihood of each response, its link and hyperparameter priors come
#' from its family (see [families]), giving `families` and `controlFamily`.
#' `trials()` / `exposure()` / `event()` / `weights()` on the left-hand side add
#' a column to the response's stacked data, right after the response.
#'
#' @param forms Result of [collectFormulas()].
#' @param data Result of [prepareData()].
#' @param naming Naming scheme, see [namingScheme()].
#' @param zeroLogPrec Fixed log precision of the zero-equation fields (default -6), see
#'   [jsm()]; a latent equation may set its own ([latentSpec()]).
#' @return A list with elements
#'   * `responses`: response column per response, `zeroResponses` per
#'     longitudinal response,
#'   * `families`: INLA likelihood family per response column (named by the
#'     columns of `responses`, then `zeroResponses`; zero equations are
#'     `"gaussian"`), in the order of the likelihoods of the INLA model,
#'   * `controlFamily`: INLA `control.family`, one entry per element of
#'     `families` (from the family objects, see [families]); zero equations have a fixed
#'     precision (placeholder: log precision 10),
#'   * `inputs`: per response, the stack columns of its family inputs, named
#'     by INLA argument (`c(Ntrials = "y_Ntrials")`, `c(E = "z_E")`,
#'     `c(scale = "x1_scale")` for `weights()`; empty if
#'     none). Rows of other likelihoods (and zero equations) hold `NA` there,
#'     to be replaced by 1 when the INLA arguments are assembled,
#'   * `fixed`: per response, `formula` and `columns` (INLA name -> design-matrix column),
#'   * `random`: per response, a list of blocks with `group`, `lhs` (formula of
#'     the block's effects), `effects`
#'     (design-matrix columns), `index`, `weight` (`NA` for the intercept),
#'     `levels` (name in `LEVELS`), `terms` (`f()` calls) and `prior` (the block's prior,
#'     resolved from the data when it was data-scaled; `NULL` for INLA's default),
#'   * `survival`: per response, `TRUE` for a survival likelihood,
#'   * `groups`: per grouping term, its sorted levels (the order of the random-effect fields),
#'   * `zero`: per (long, out) pair, named `"<long>_<out>"`: `long`, `out`,
#'     `vars`, `index`, `weight`, `levels` and `term`,
#'   * `scaled`: per pair, named `"<out>_<long>"`: `out`, `long`, `index`, `term`,
#'   * `levels`: the `LEVELS` list (index values of all labelled terms),
#'   * `naming`: the naming scheme used,
#'   * `terms`: per response, the terms of its equation(s) in the formula,
#'   * `formulas`: the user's formulae,
#'   * `stacks`: per response, the stacked data with the formula's column names:
#'     `main` (observation rows) and, for longitudinal responses, one element
#'     per outcome (zero-equation rows: one per unique
#'     combination of the long formula's grouping variables and covariates in
#'     the outcome data; the outcome is matched to them by these values),
#'   * `formula`: the INLA formula; its environment holds `LEVELS`.
#' @family pipeline steps
#' @export
buildInlaFormula <- function(forms, data, naming = getOption("mvrem.naming", namingScheme()),
                             zeroLogPrec = defaultZeroLogPrec) {
  nm <- naming
  if (!(isNumber(zeroLogPrec) && is.finite(zeroLogPrec)))
    stop("`zeroLogPrec` must be one finite number (a log precision).", call. = FALSE)
  latent <- latentParts(forms)
  # E38: the evaluation points of the latent equations (from the data of their outcomes)
  points <- latentPoints(forms, data)
  groups <- linkGroupLevels(groupLevels(data), forms, data, latent, points)
  responses <- vapply(bothParts(forms), function(p)
    fillName(nm$response, resp = p$response), "")
  # zero-equation likelihoods for the long responses linked to an outcome or a latent equation,
  # then one per latent equation (its zero rows)
  linked <- unique(unlist(lapply(c(forms$out, latent), scaledTargets), use.names = FALSE))
  zeroResponses <- vapply(c(forms$long[intersect(names(forms$long), linked)], latent), function(p)
    fillName(nm$zeroResponse, resp = p$response), "")

  links <- linkTerms(forms, data, nm, points, zeroLogPrec)
  eqs <- equationTerms(forms, data, groups, nm, links, points)
  inputs <- lapply(bothParts(forms), function(p) {
    a <- names(p$aux)
    stats::setNames(vapply(a, function(x) fillName(nm[[x]], resp = p$response), ""),
                    inputArguments[a])
  })
  checkInlaNames(nm, responses, zeroResponses, eqs$fixed, inputs, eqs$random, links$zero,
                 links$scaled, links$latent)
  lik <- likelihoodSpec(forms, responses, zeroResponses)
  controlFixed <- fixedPriorControl(c(bothParts(forms), latent), eqs$fixed)

  # The f() terms refer to their `values` as LEVELS$<index> (levelsRef()) instead of
  # embedding the level vectors in the formula: the formula stays printable and short,
  # and INLA evaluates LEVELS in the formula's environment, which holds the list.
  levels <- c(links$levels, eqs$levels)
  env <- new.env(parent = globalenv())
  assign(nm$levelsObject, levels, envir = env)
  rhs <- Reduce(function(a, b) call("+", a, b), unlist(eqs$terms, use.names = FALSE), quote(-1))

  res <- list(
    responses = responses,
    zeroResponses = zeroResponses,
    families = lik$families,
    controlFamily = lik$control,
    survival = lik$survival,
    inputs = inputs,
    fixed = eqs$fixed,
    random = eqs$random,
    zero = links$zero,
    scaled = links$scaled,
    levels = levels,
    groups = groups,
    naming = nm,
    zeroLogPrec = zeroLogPrec,
    controlFixed = controlFixed,
    terms = eqs$terms,
    formulas = lapply(c(bothParts(forms), latent), `[[`, "formula"),
    formula = stats::as.formula(call("~", as.name(nm$responseObject), rhs), env = env)
  )
  if (length(latent)) {
    res$latent <- links$latent
    res$latentPoints <- points
  }
  res$stacks <- buildStacks(forms, data, res)
  res
}

# INLA's `control.fixed` for the priors of the fixed effects (`fixedPrior` of the parsed formulae,
# collectFormulas(prior = ), T54): `mean` / `prec` lists by fixed-effect column (INLA name); NULL when
# no prior is set. A term name that is no design column of its response is an error listing them.
fixedPriorControl <- function(parsed, fixed) {
  mean <- list()
  prec <- list()
  for (p in parsed) {
    pr <- p$fixedPrior
    if (is.null(pr)) next
    cols <- fixed[[p$response]]$columns          # names: INLA names, values: terms
    if (inherits(pr, "mvremPrior")) pr <- stats::setNames(rep(list(pr), length(cols)), cols)
    bad <- setdiff(names(pr), cols)
    if (length(bad))
      stop("`prior` for '", p$response, "' names term(s) ", paste0("`", bad, "`", collapse = ", "),
           " that are not fixed effects of its formula (", paste0("`", cols, "`", collapse = ", "), ").",
           call. = FALSE)
    for (term in names(pr)) {
      v <- priorParams(pr[[term]])
      inla <- names(cols)[match(term, cols)]
      mean[[inla]] <- v$mean
      prec[[inla]] <- v$prec
    }
  }
  if (!length(mean)) return(NULL)
  list(mean = mean, prec = prec)
}

# The levels of the grouping terms with those of the rows where an equation is evaluated through a
# link added: a latent equation's own groups and its targets' groups at its evaluation points, a
# marker's groups at the rows of the outcomes linked to it (its zero equations). There the group is
# often only a link variable, not a factor of any data frame (no random effect of the outcome / latent
# on it): a subject of the outcome data without marker observations would otherwise get labels
# outside LEVELS; its random effects are new levels of the marker's fields (prior only).
linkGroupLevels <- function(groups, forms, data, latent, points) {
  add <- function(groups, gs, df) {
    for (g in unique(gs)) groups[[g]] <- sortLevels(union(groups[[g]], unique(groupValues(df, g))))
    groups
  }
  targetGroups <- function(p) unlist(lapply(forms$long[intersect(scaledTargets(p), names(forms$long))],
                                            reGroups), use.names = FALSE)
  for (L in names(latent))
    groups <- add(groups, c(reGroups(latent[[L]]), targetGroups(latent[[L]])), points[[L]])
  for (o in names(forms$out))
    groups <- add(groups, targetGroups(forms$out[[o]]), data$out[[o]])
  groups
}

# The terms of the links, one zero-equation field and one scaled copy per scaled() term
# (= per (outcome, long) pair): list(zero, scaled, levels), `levels` = the zero fields'
# LEVELS entries (unique combinations of the long formula's groups + covariates in the
# outcome data).
linkTerms <- function(forms, data, nm, points = list(), zeroLogPrec = defaultZeroLogPrec) {
  zero <- list()
  scaled <- list()
  levels <- list()
  latent <- latentParts(forms)

  # E38: one field per latent equation, shared by the outcomes linked to it (0 = eta_L - u_L at
  # its evaluation points); `center`: sum-to-zero constraint
  lat <- list()
  for (L in names(latent)) {
    p <- latent[[L]]
    vars <- latentVariables(p, forms$long)
    index <- fillName(nm$latentField, resp = L, vars = paste(syntactic(vars), collapse = nm$sep))
    weight <- fillName(nm$zeroWeight, long = L)
    logPrec <- latentLogPrec(p, zeroLogPrec)
    levels[[index]] <- latentLabels(points[[L]], L, vars, nm)
    lat[[L]] <- list(
      response = L, vars = vars, index = index, weight = weight, levels = index,
      logPrec = logPrec, center = p$spec$center,
      term = fTerm(index, weight,
                   c(list(model = "iid", values = levelsRef(nm, index), hyper = zeroFieldHyper(logPrec)),
                     if (p$spec$center) list(constr = TRUE)),
                   list())
    )
  }

  # the consumers of links: outcomes (evaluated at their data rows) and latent equations
  # (evaluated at their points; their zero fields take the latent's logPrec / centerTargets)
  for (o in c(forms$out, latent)) {
    isLat <- o$part == "latent"
    cdata <- if (isLat) points[[o$response]] else data$out[[o$response]]
    for (s in o$scaled) {
      what <- paste0("scaled(", s$target, ") in the formula for ", o$response)
      if (s$target %in% names(latent)) {
        # an outcome linked to a latent equation: a scaled copy of the latent's field
        lf <- lat[[s$target]]
        scaled <- c(scaled, scaledCopies(o, s, lf$vars, lf$index, cdata, nm, what,
                                         list(latent = TRUE, field = lf$index), k = variantOf(o, s)))
        next
      }
      l <- forms$long[[s$target]]
      vars <- c(l$variables$group, l$variables$covariate)
      varsTxt <- paste(syntactic(vars), collapse = nm$sep)
      index <- fillName(nm$zeroIndex, long = l$response, out = o$response, vars = varsTxt)
      weight <- fillName(nm$zeroWeight, long = l$response)
      logPrec <- if (isLat) latentLogPrec(o, zeroLogPrec) else zeroLogPrec
      constr <- isLat && isTRUE(o$spec$centerTargets)
      # T54: the outcome rows (latent points) with the covariates of `at` set (scaled(x, at = list(t = 0)))
      cd <- linkData(o, s, cdata)
      checkAtTypes(o, s, cd, data$long[[l$response]])
      # several scaled() terms of one target (different `at`, T54) share the zero field: its
      # levels are the union of their rows
      levels[[index]] <- unique(c(levels[[index]], zeroLabels(cd, l$response, o$response, vars, nm)))
      k <- variantOf(o, s)
      scaled <- c(scaled, scaledCopies(o, s, vars, index, cdata, nm, what, k = k))
      if (!is.null(zero[[paste0(l$response, "_", o$response)]])) next
      zero[[paste0(l$response, "_", o$response)]] <- list(
        long = l$response, out = o$response, vars = vars, index = index, weight = weight,
        levels = index, logPrec = logPrec, constr = constr, toLatent = isLat,
        term = fTerm(index, weight,
                     c(list(model = "iid", values = levelsRef(nm, index), hyper = zeroFieldHyper(logPrec)),
                       if (constr) list(constr = TRUE)),
                     list())
      )
    }
  }
  list(zero = zero, scaled = scaled, latent = lat, levels = levels)
}

# The scaled copies of one scaled() term of `o` (a named list of entries of `inl$scaled`): a copy of
# the field `field` (indexed by `vars`) with its coefficient; with `by` (T54) one copy per level of the
# `by` variable in the outcome data `cdata`, each with its own coefficient, used by that level's rows
# (index name with `<by><level>` appended to the vars, as a fixed-effect column; `level`, `by` set).
scaledCopies <- function(o, s, vars, field, cdata, nm, what, extra = list(), k = NULL) {
  varsTxt <- paste(syntactic(vars), collapse = nm$sep)
  # T54: the k-th of several scaled() terms of one target (different `at`): `at<k>` in its names;
  # `scaled(x):z`: `X<z>` and a weight column holding z (gamma_z * z * u)
  if (!is.null(k)) varsTxt <- paste(varsTxt, paste0("at", k), sep = nm$sep)
  if (!is.null(s$mod)) {
    if (!is.numeric(cdata[[s$mod]]))
      stop("`", s$mod, "` in scaled(", s$target, "):", s$mod, " (formula for '", o$response, "') must be ",
           "numeric; for one association per level of a categorical variable use scaled(", s$target,
           ", by = ", s$mod, ").", call. = FALSE)
    varsTxt <- paste(varsTxt, syntactic(paste0("X", s$mod)), sep = nm$sep)
  }
  one <- function(level = NULL) {
    v <- if (is.null(level)) varsTxt else paste(varsTxt, syntactic(paste0(s$by, level)), sep = nm$sep)
    sIndex <- fillName(nm$scaledIndex, long = s$target, out = o$response, vars = v)
    weight <- if (!is.null(s$mod)) paste(sIndex, "W", sep = nm$sep)
    c(list(out = o$response, long = s$target, index = sIndex, prior = s$prior, coef = s$coef,
           by = s$by, level = level, at = atLabel(s), mod = s$mod, weight = weight, spec = s,
           term = fTerm(sIndex, weight, list(copy = field, hyper = copyHyper(s, what)), s$params)), extra)
  }
  key <- paste0(o$response, "_", s$target, if (!is.null(k)) paste0("_at", k),
                if (!is.null(s$mod)) paste0("_X", s$mod))
  if (is.null(s$by)) return(stats::setNames(list(one()), key))
  lev <- byLevels(s, cdata)
  stats::setNames(lapply(lev, one), paste0(key, "_", lev))
}

# The position of the scaled() term `s` among the terms of `o` with the same target, NULL when
# it is the only one (T54: several terms of one marker with different `at`).
variantOf <- function(o, s) {
  same <- Filter(function(z) identical(z$mod, s$mod), scaledTermsOf(o, s$target))
  if (length(same) < 2L) return(NULL)
  which(vapply(same, identical, NA, s))[1L]
}

# The index labels of a scaled copy at the outcome rows `df`: `labels` (the field's labels there),
# NA on the rows of other levels of its `by` variable.
byMask <- function(sc, df, labels) {
  if (is.null(sc$by)) return(labels)
  labels[is.na(df[[sc$by]]) | as.character(df[[sc$by]]) != sc$level] <- NA_character_
  labels
}

# The values `at` gives a covariate must be of its type in the marker's data (a number for a
# numeric covariate).
checkAtTypes <- function(o, s, cd, longData) {
  for (v in names(s$at)) {
    num <- is.numeric(longData[[v]])
    if (num != is.numeric(cd[[v]]))
      stop("`at` in scaled(", s$target, ") (formula for '", o$response, "') gives `", v, "` ",
           if (num) "a value that is not a number" else "a number",
           ", but it is ", if (num) "numeric" else "categorical", " in the data of ", s$target, ".",
           call. = FALSE)
  }
  invisible()
}

# The `hyper` of a scaled copy: its coefficient fixed at `coef` (scaled(x, coef = c)), else
# the prior of the coefficient (normalCoef(): the term's `prior` or defaultCoefPrior()); a
# warning when the user's `hyper` replaces that prior.
copyHyper <- function(s, what) {
  if (!is.null(s$coef)) return(list(beta = list(initial = s$coef, fixed = TRUE)))
  coefPrior <- if (is.null(s$prior)) defaultCoefPrior() else s$prior
  if (!is.null(s$prior)) warnHyperOverride(coefHyper(coefPrior), s$params[["hyper"]], what)
  coefHyper(coefPrior)
}

# Per response the fixed and random terms, and the formula terms in order: fixed columns,
# random f() terms, then the outcome's scaled copies / the marker's zero fields.
# list(fixed, random, terms, levels), `levels` = the random fields' LEVELS entries.
equationTerms <- function(forms, data, groups, nm, links, points = list()) {
  fixed <- list()
  random <- list()
  terms <- list()
  levels <- list()
  for (p in c(bothParts(forms), latentParts(forms))) {
    r <- p$response
    # a latent equation's design is evaluated at its points (E38)
    df <- if (p$part == "latent") points[[r]] else bothParts(data)[[r]]
    if (p$part == "latent") checkLatentPriors(p)
    fixed[[r]] <- fixedTerms(p, df, nm)
    rnd <- randomTerms(p, df, groups, nm)
    for (b in rnd) levels[[b$levels]] <- b$values
    random[[r]] <- lapply(rnd, function(b) b[names(b) != "values"])
    linkCalls <- switch(p$part,
      out = Filter(function(s) s$out == r, links$scaled),
      long = Filter(function(z) z$long == r, links$zero),
      latent = c(Filter(function(s) s$out == r, links$scaled), links$latent[r]))
    terms[[r]] <- unname(c(lapply(names(fixed[[r]]$columns), as.name),
                           unlist(lapply(random[[r]], `[[`, "terms"), recursive = FALSE),
                           lapply(linkCalls, `[[`, "term")))
  }
  list(fixed = fixed, random = random, terms = terms, levels = levels)
}

# A latent equation has no data, so its random effects cannot take a data-scaled prior.
checkLatentPriors <- function(p) {
  for (b in p$re) {
    pr <- b$prior
    if (isScalarDataPrior(pr) || (!is.null(pr) && pr$dist == "wishart" && isData(pr$args$scale)))
      stop("The random effects `", deparse1(b$term), "` of latent(", p$response, ") cannot take ",
           "a prior scaled from the data (a latent equation has no observations): give a fixed ",
           "prior.", call. = FALSE)
  }
  invisible()
}

# Every column / object name the formula and the stacks use must be unique: a collision
# with a response, zero-response or weight column silently overwrote data (B7).
checkInlaNames <- function(nm, responses, zeroResponses, fixed, inputs, random, zero, scaled,
                           latent = list()) {
  zeroWeights <- vapply(zero, `[[`, "", "weight")[!duplicated(vapply(zero, `[[`, "", "long"))]
  allIdx <- c(nm$responseObject, nm$levelsObject, responses, zeroResponses,
              unlist(lapply(fixed, function(f) names(f$columns))),
              unlist(inputs, use.names = FALSE),
              unlist(lapply(random, function(r) lapply(r, `[[`, "index"))),
              vapply(zero, `[[`, "", "index"), unname(zeroWeights),
              vapply(scaled, `[[`, "", "index"), unlist(lapply(scaled, `[[`, "weight")),
              vapply(latent, `[[`, "", "index"), vapply(latent, `[[`, "", "weight"))
  dup <- unique(allIdx[duplicated(allIdx)])
  if (length(dup))
    stop("Naming scheme produces duplicated INLA names: ", paste(dup, collapse = ", "),
         call. = FALSE)
  invisible()
}

# The INLA likelihoods, named by response column: the responses' families, then one
# Gaussian likelihood per zero-response column (fixed high precision, zeroControlFamily).
likelihoodSpec <- function(forms, responses, zeroResponses) {
  fams <- lapply(bothParts(forms), formulaFamily)
  list(
    families = c(stats::setNames(vapply(fams, `[[`, "", "family"), responses),
                 stats::setNames(rep("gaussian", length(zeroResponses)), zeroResponses)),
    control = c(stats::setNames(lapply(fams, controlFamily), responses),
                stats::setNames(rep(list(zeroControlFamily), length(zeroResponses)), zeroResponses)),
    survival = stats::setNames(vapply(fams, function(f) "event" %in% f$aux, NA), names(responses))
  )
}

# Prior of the zero-equation field u: fixed, small precision (diffuse), so that u
# is determined by the zero equations (an estimated precision shrinks u, and with
# it the long predictor, to 0). `logPrec`: the model's `zeroLogPrec` (default -6) or a latent
# equation's latentSpec(logPrec).
zeroFieldHyper <- function(logPrec = defaultZeroLogPrec)
  list(prec = list(initial = logPrec, fixed = TRUE))

# The values of `vars` at the rows of df, joined by the naming scheme's `valueSep`.
valueText <- function(df, vars, nm)
  do.call(paste, c(lapply(vars, function(v) as.character(df[[v]])), sep = nm$valueSep))

# Labels of the zero-equation field at the rows of df.
zeroLabels <- function(df, long, out, vars, nm)
  fillValue(nm$zeroValue, long = long, out = out, values = valueText(df, vars, nm))

# Labels of a latent equation's field at the rows of df (E38).
latentLabels <- function(df, latent, vars, nm)
  fillValue(nm$latentValue, resp = latent, values = valueText(df, vars, nm))

# Values of a grouping term (e.g. "id", "site:id") at the rows of df.
groupValues <- function(df, group) {
  if (!is.null(df[[group]])) return(as.character(df[[group]]))
  vars <- all.vars(str2lang(group))
  do.call(paste, c(lapply(vars, function(v) as.character(df[[v]])), sep = ":"))
}

# Design matrix of the right-hand side of f at the rows of df, with the factor levels and the
# data-dependent terms (scale(), poly(), ns(), bs(): their centring, scaling, knots) taken from
# ref (the rows the formula is fitted on, termRows()), as predict.lm() does (T53: before, they
# were recomputed on the zero-equation, latent and prediction rows).
designMatrix <- function(f, df, ref = df) {
  mf <- stats::model.frame(stats::delete.response(stats::terms(f)), ref)
  tt <- stats::delete.response(attr(mf, "terms"))          # carries `predvars`
  xlev <- stats::.getXlevels(tt, mf)
  stats::model.matrix(tt, stats::model.frame(tt, df, xlev = xlev, na.action = stats::na.pass))
}

# The rows of a response's data its formula is fitted on: those with an observed response
# (predict() appends rows whose response is missing; they must not move the data-dependent terms).
termRows <- function(p, df) {
  y <- df[[p$variables$response]]
  if (is.null(y) || all(is.na(y)) || !anyNA(y)) return(df)
  df[!is.na(y), , drop = FALSE]
}

# Columns of one response's equation at the rows of df: fixed covariates,
# random-effect indices and their weights.
equationColumns <- function(p, inl, df, ref) {
  nm <- inl$naming
  r <- p$response
  X <- designMatrix(p$fixedFormula, df, ref)
  cols <- as.data.frame(X[, inl$fixed[[r]]$columns, drop = FALSE], optional = TRUE)
  names(cols) <- names(inl$fixed[[r]]$columns)
  for (b in inl$random[[r]]) {
    Z <- designMatrix(b$lhs, df, ref)
    g <- groupValues(df, b$group)
    for (e in seq_along(b$effects)) {
      label <- inlaTermName(b$effects[e], nm)
      cols[[b$index[e]]] <- fillValue(nm$reValue, resp = r, term = label, level = g)
      if (!is.na(b$weight[e])) cols[[b$weight[e]]] <- Z[, b$effects[e]]
    }
  }
  cols
}

# Family input columns (trials(), exposure(), event(), weights()) of a response at the rows of df.
inputColumns <- function(p, inl, df) {
  cols <- inl$inputs[[p$response]]
  res <- data.frame(row.names = seq_len(nrow(df)))
  for (a in names(cols)) {
    aux <- p$aux[[names(inputArguments)[inputArguments == a]]]
    res[[cols[[a]]]] <- as.numeric(evalInData(p, aux, df))
  }
  res
}

# Left-hand-side inputs -> names of the stack columns in `inl$inputs` (the
# INLA argument for trials / exposure / weights; `event` is part of the inla.surv response).
inputArguments <- c(trials = "Ntrials", exposure = "E", event = "event", weights = "scale")

# Stacked data of each response's equations, with the column names used in
# the INLA formula. Outcome stacks: response, equation columns and scaled
# indices. Longitudinal stacks: the observation rows followed by the
# zero-equation rows (one set per outcome).
buildStacks <- function(forms, data, inl) {
  nm <- inl$naming
  stacks <- list()
  for (p in forms$out) {
    r <- p$response
    df <- data$out[[r]]
    st <- data.frame(evalInData(p, p$responseExpr, df))
    names(st) <- inl$responses[[r]]
    st <- cbind(st, inputColumns(p, inl, df), equationColumns(p, inl, df, termRows(p, df)))
    for (sc in Filter(function(s) s$out == r, inl$scaled)) {
      # `scaled(x):z` (T54): the weight column holds z
      if (!is.null(sc$weight)) st[[sc$weight]] <- as.numeric(df[[sc$mod]])
      if (isTRUE(sc$latent)) {
        st[[sc$index]] <- byMask(sc, df, latentLabels(df, sc$long, inl$latent[[sc$long]]$vars, nm))
        next
      }
      z <- inl$zero[[paste0(sc$long, "_", r)]]
      st[[sc$index]] <- byMask(sc, df, zeroLabels(linkData(p, sc$spec, df), sc$long, r, z$vars, nm))
    }
    stacks[[r]] <- list(main = st)
  }
  for (p in forms$long) {
    r <- p$response
    ref <- data$long[[r]]
    zs <- Filter(function(z) z$long == r, inl$zero)
    st <- data.frame(evalInData(p, p$responseExpr, ref))
    names(st) <- inl$responses[[r]]
    if (length(zs)) st[[inl$zeroResponses[[r]]]] <- NA_real_
    rows <- termRows(p, ref)
    st <- cbind(st, inputColumns(p, inl, ref), equationColumns(p, inl, ref, rows))
    if (length(zs)) st[[zs[[1L]]$weight]] <- NA_real_
    for (z in zs) st[[z$index]] <- NA_character_
    parts <- list(main = st)
    for (z in zs) {
      # one zero equation per unique combination of the matching variables
      # (groups + covariates of the long formula) present in the outcome data (or at the
      # evaluation points of a latent equation, E38)
      od <- if (isTRUE(z$toLatent)) linkDataAll(forms$latent[[z$out]], r, inl$latentPoints[[z$out]]) else
        linkDataAll(forms$out[[z$out]], r, data$out[[z$out]])
      od <- od[!duplicated(zeroLabels(od, r, z$out, z$vars, nm)), , drop = FALSE]
      zr <- data.frame(NA_real_, 0, row.names = NULL)[rep(1L, nrow(od)), , drop = FALSE]
      names(zr) <- c(inl$responses[[r]], inl$zeroResponses[[r]])
      for (col in inl$inputs[[r]]) zr[[col]] <- NA_real_
      zr <- cbind(zr, equationColumns(p, inl, od, rows))
      zr[[z$weight]] <- -1
      for (z2 in zs) zr[[z2$index]] <- NA_character_
      zr[[z$index]] <- zeroLabels(od, r, z$out, z$vars, nm)
      rownames(zr) <- NULL
      parts[[z$out]] <- zr
    }
    stacks[[r]] <- parts
  }
  # E38: a latent equation has only zero rows, one per evaluation point:
  # 0 = <fixed + random + scaled copies of its targets' zero fields> - u_latent
  # Its data-dependent terms come from the points of the outcomes' observed rows (T53).
  if (length(latentParts(forms))) {
    observed <- data
    observed$out <- lapply(stats::setNames(names(forms$out), names(forms$out)), function(o)
      termRows(forms$out[[o]], data$out[[o]]))
    latentRef <- latentPoints(forms, observed)
  }
  for (p in latentParts(forms)) {
    r <- p$response
    pts <- inl$latentPoints[[r]]
    lf <- inl$latent[[r]]
    zr <- data.frame(rep(0, nrow(pts)))
    names(zr) <- inl$zeroResponses[[r]]
    zr <- cbind(zr, equationColumns(p, inl, pts, latentRef[[r]]))
    for (sc in Filter(function(s) s$out == r, inl$scaled)) {
      z <- inl$zero[[paste0(sc$long, "_", r)]]
      zr[[sc$index]] <- zeroLabels(linkData(p, sc$spec, pts), sc$long, r, z$vars, nm)
    }
    zr[[lf$weight]] <- -1
    zr[[lf$index]] <- latentLabels(pts, r, lf$vars, nm)
    rownames(zr) <- NULL
    stacks[[r]] <- stats::setNames(list(zr), latentStackPart)
  }
  stacks
}

# Union of the levels of each grouping factor over all prepared data frames, in numeric order
# when every level is a number (T54: a group like `week` given a structured model, re(1 | week,
# model = "rw1"), has its levels as neighbours in this order; alphabetically, 10 would come
# between 1 and 2), else alphabetically.
groupLevels <- function(data) {
  res <- list()
  for (df in bothParts(data)) for (g in names(df)[vapply(df, is.factor, TRUE)]) {
    res[[g]] <- union(res[[g]], levels(df[[g]]))
  }
  lapply(res, sortLevels)
}

sortLevels <- function(x) {
  num <- suppressWarnings(as.numeric(x))
  if (length(x) && !anyNA(num)) x[order(num)] else sort(x)
}

levelsRef <- function(nm, name) call("$", as.name(nm$levelsObject), as.name(name))

# The random-effect blocks of a response as INLA terms: per block the effects (design columns
# of the bar term's left side; factor levels expand), their index columns and `values`
# (`LEVELS$...` labels), the prior resolved from the data, and the f() calls: a correlated
# block of k > 1 effects is one iid<k>d (iidkd beyond 5) field on the first index with `copy`
# terms for the others; a single effect or a `||` block gives one iid field per effect.
randomTerms <- function(p, df, groups, nm) {
  r <- p$response
  blocks <- lapply(p$re, function(blk) {
    lhs <- stats::as.formula(call("~", blk$term[[2L]]), env = environment(p$formula))
    effects <- colnames(stats::model.matrix(lhs, df))
    labels <- inlaTermName(effects, nm)
    k <- length(effects)
    lev <- groups[[blk$group]]
    index <- fillName(nm$reIndex, resp = r, term = labels, group = blk$group)
    weight <- ifelse(effects == "(Intercept)", NA_character_,
                     fillName(nm$fixed, resp = r, term = labels))
    valuesOf <- function(e) fillValue(nm$reValue, resp = r, term = labels[e], level = lev)
    checkBlockPrior(blk$prior, k, blk$correlated, blk$term)
    what <- paste0("block `", deparse1(blk$term), "`")

    if (k == 1L || !blk$correlated) {
      # one prior per effect: a data-scaled prior differs between the effects of `||`
      priors <- resolveEffectPriors(blk$prior, p, df, effects, blk)
      hypers <- lapply(priors, function(pr) if (!is.null(pr)) list(hyper = priorHyper(pr, 1L)))
      warnHyperOverride(hypers[[1L]]$hyper, blk$params[["hyper"]], what)
      levName <- vapply(seq_len(k), function(e)
        fillName(nm$reLevels, resp = r, terms = labels[e], group = blk$group), "")
      terms <- lapply(seq_len(k), function(e)
        fTerm(index[e], weight[e],
              c(list(model = "iid", values = levelsRef(nm, levName[e]),
                     n = call("length", levelsRef(nm, levName[e]))), hypers[[e]]),
              blk$params))
      values <- lapply(seq_len(k), valuesOf)
      out <- lapply(seq_len(k), function(e)
        list(group = blk$group, lhs = lhs, effects = effects[e], index = index[e],
             weight = weight[e],
             levels = levName[e], terms = terms[e], values = values[[e]], prior = priors[[e]]))
      return(out)
    }

    prior <- resolveBlockPrior(blk$prior, p, df, effects, blk)
    hyper <- if (!is.null(prior)) list(hyper = priorHyper(prior, k))
    warnHyperOverride(hyper$hyper, blk$params[["hyper"]], what)

    levName <- fillName(nm$reLevels, resp = r, terms = paste(labels, collapse = nm$sep),
                        group = blk$group)
    model <- if (k <= 5L) paste0("iid", k, "d") else "iidkd"
    defaults <- list(model = model)
    if (model == "iidkd") defaults$order <- k
    defaults <- c(defaults, list(values = levelsRef(nm, levName),
                                 n = call("length", levelsRef(nm, levName))), hyper)
    first <- fTerm(index[1L], weight[1L], defaults, blk$params)
    copies <- lapply(seq_len(k)[-1L], function(e)
      fTerm(index[e], weight[e], list(copy = index[1L]), list()))
    list(list(group = blk$group, lhs = lhs, effects = effects, index = index, weight = weight,
              levels = levName, terms = c(list(first), copies),
              # effect-major layout (levels of effect 1, then effect 2, ...): relied on by etaSampler()
              values = unlist(lapply(seq_len(k), valuesOf)), prior = prior))
  })
  unlist(blocks, recursive = FALSE)
}

# f(index, [weight], ...) call; user parameters override defaults by name.
# Values (lists, vectors) are embedded as the calls that build them: terms()
# deparses embedded objects without their names (`list(list("pc.prec", ...))`),
# so INLA would silently ignore e.g. `hyper`.
fTerm <- function(index, weight, defaults, params) {
  args <- utils::modifyList(defaults, params, keep.null = TRUE)
  args <- lapply(args, function(a)
    if (is.language(a) || (is.atomic(a) && length(a) == 1L && is.null(attributes(a)))) a
    else str2lang(deparse1(a)))
  as.call(c(list(quote(f), as.name(index)),
            if (!is.null(weight) && !is.na(weight)) list(as.name(weight)),
            args))
}

# The name of a latent equation's only stack part (its zero rows; E38).
latentStackPart <- ".latent"
