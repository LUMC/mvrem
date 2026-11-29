
# Name of the internal row-key column added to every data frame.
keyColumn <- ".key"

#' Prepare the data of a joint model
#'
#' Matches the outcome and longitudinal data to the parsed formulae (see
#' [collectFormulas()]), checks that all variables used by a formula are
#' present and adds a row-key column `.key`. The rows kept are those of the
#' model frame of the formula (`na.action`); the grouping factors (e.g. `id`,
#' `site:id`) are built from them.
#'
#' @param forms Result of [collectFormulas()].
#' @param data Data for all formulae (outcome and longitudinal): a single data
#'   frame, or a list of data frames named by response (any response of the
#'   model; every response needs one).
#' @param na.action Strategy for rows with missing values in the variables of a
#'   formula: [stats::na.pass()] (default: keep all rows), [stats::na.omit()]
#'   (drop the rows) or [stats::na.fail()] (stop with an error), another
#'   function, or its name as a string. Kept rows may have a missing response
#'   (INLA treats it as a value to predict); a missing covariate, grouping
#'   variable, `trials()` / `exposure()` / `weights()` value or link variable in a kept row is
#'   an error (use `na.omit` to drop such rows).
#' @return A list with elements `out` and `long`, each a list of data frames
#'   named by response. Each data frame contains
#'   * `.key`: character row key, `"K"` followed by the row names of the user's
#'     data frame if it has any (they must be unique), otherwise by the row
#'     number. Rows coming from the same user data frame (or subsets of it) thus
#'     share keys across formulae,
#'   * the variables used by the formula (response, `trials()` / `exposure()` / `event()` / `weights()`
#'     variables, covariates, grouping variables), untransformed; outcome data also contain the `linkVariables`
#'     (variables of all longitudinal formulae, needed for the zero equations),
#'   * one factor column per grouping term, named as the term (e.g. `id`,
#'     `site:id`); a grouping variable is thereby replaced by its factor version.
#'
#'   Only rows kept by `na.action` are returned (all rows by default). The responses (and
#'   `trials()` / `exposure()` values, `weights()` positive and finite) are checked against the support of the
#'   formula's family (see [families]), e.g. a beta response must be in (0, 1).
#' @family pipeline steps
#' @export
prepareData <- function(forms, data = NULL, na.action = stats::na.pass) {
  prepareParts(forms, data, na.action)
}

# prepareData() proper; `allowEmpty` lets summarizeData() count complete rows when a response
# has none (a model cannot be built from it, so prepareData() itself refuses it, B23).
prepareParts <- function(forms, data, na.action, allowEmpty = FALSE) {
  na.action <- match.fun(na.action)
  res <- list(
    out = assignData(resolveData(forms, "out", data), forms$out, na.action, allowEmpty),
    long = assignData(resolveData(forms, "long", data), forms$long, na.action, allowEmpty)
  )
  checkLinkTypes(forms, res)
  res
}

assignData <- function(data, parsed, na.action, allowEmpty = FALSE) {
  argName <- attr(data, "argName")
  res <- lapply(names(parsed), function(r) {
    df <- addKey(data[[r]], argName, r)
    res <- selectData(parsed[[r]], df, na.action)
    if (!allowEmpty && !nrow(res))
      stop("No rows left for response '", r, "': `na.action` dropped all ", nrow(df),
           " rows of its data frame in `", argName, "`.", call. = FALSE)
    checkResponse(parsed[[r]], res)
    res
  })
  stats::setNames(res, names(parsed))
}

# B24: the zero equations match outcome rows to the linked long formula by the values of its
# covariates, so a covariate must be numeric in both data frames or categorical in both.
checkLinkTypes <- function(forms, res) {
  kind <- function(v) if (is.numeric(v)) "numeric" else "categorical"
  for (o in forms$out) for (l in scaledTargets(o)) {
    dOut <- res$out[[o$response]]
    dLong <- res$long[[l]]
    for (v in intersect(forms$long[[l]]$variables$covariate, names(dOut))) {
      if (kind(dOut[[v]]) != kind(dLong[[v]]))
        stop("Variable `", v, "` is ", class(dOut[[v]])[1L], " in the data of '", o$response,
             "' but ", class(dLong[[v]])[1L], " in the data of '", l, "': the link between them ",
             "needs the same type in both.", call. = FALSE)
    }
  }
  invisible()
}

# Data of one part, matched to the part's formulae (see matchData()). A list `data` is named by
# the responses of both parts; the part's elements are used. The result has the name of the
# argument as attribute `argName` (for messages).
resolveData <- function(forms, part, data) {
  argName <- "data"
  parsed <- forms[[part]]
  if (is.null(data))
    stop("No data: give `data`, a data frame or a list of data frames named by response.",
         call. = FALSE)
  if (is.list(data) && !is.data.frame(data)) {
    nms <- names(data)
    if (is.null(nms) || any(nms == "") || anyDuplicated(nms))
      stop("`data` must be a data frame or a list of data frames with ",
           "unique names matching the responses.", call. = FALSE)
    extra <- setdiff(nms, c(names(forms$out), names(forms$long)))
    if (length(extra))
      stop("Data frame(s) in `data` do not correspond to any formula: ",
           paste(extra, collapse = ", "), call. = FALSE)
    data <- data[nms %in% names(parsed)]
  }
  res <- matchData(data, parsed, argName)
  attr(res, "argName") <- argName
  res
}

# Data frame per response (a single data frame is shared), with the
# formula's variables checked to be present.
matchData <- function(data, parsed, argName) {
  resp <- names(parsed)

  if (is.data.frame(data)) {
    data <- stats::setNames(rep(list(data), length(resp)), resp)
  } else if (is.list(data)) {
    nms <- names(data)
    if (is.null(nms) || any(nms == "") || anyDuplicated(nms))
      stop("`", argName, "` must be a data frame or a list of data frames with ",
           "unique names matching the responses.", call. = FALSE)
    missingResp <- setdiff(resp, nms)
    if (length(missingResp))
      stop("No data frame in `", argName, "` for response(s): ",
           paste(missingResp, collapse = ", "), call. = FALSE)
    extra <- setdiff(nms, resp)
    if (length(extra))
      stop("Data frame(s) in `", argName, "` do not correspond to any formula: ",
           paste(extra, collapse = ", "), call. = FALSE)
    notDf <- nms[!vapply(data, is.data.frame, TRUE)]
    if (length(notDf))
      stop("Element(s) of `", argName, "` are not data frames: ",
           paste(notDf, collapse = ", "), call. = FALSE)
    data <- data[resp]
  } else {
    stop("`", argName, "` must be a data frame or a named list of data frames.",
         call. = FALSE)
  }

  data <- lapply(data, plainDataFrame)
  for (r in resp) data[[r]] <- addSourceColumn(data[[r]], parsed[[r]], argName)
  for (r in resp) checkVariables(data[[r]], parsed[[r]], argName)
  data
}

# A named formula (T54, `death = time | event(cause == 1) ~ ...`): its response column (`death`) is
# a copy of the data column it names (`time`); a column of that name already in the data (e.g. the
# prepared data of a fit, which have no `time`) is used if it does not contradict the source.
addSourceColumn <- function(df, p, argName) {
  src <- p$source
  if (is.null(src)) return(df)
  r <- p$variables$response
  if (!src %in% names(df)) {
    if (r %in% names(df)) return(df)
    stop("Variable(s) used in formula for '", p$response, "' not found in `", argName, "`: ", src,
         call. = FALSE)
  }
  if (r %in% names(df) && !identical(df[[r]], df[[src]]))
    stop("The formula named '", r, "' (response `", src, "`) clashes with the column `", r, "` of `",
         argName, "`: give the formula another name.", call. = FALSE)
  df[[r]] <- df[[src]]
  df
}

# A plain data frame: tibbles and other subclasses (no row names, list-like `[`)
# break the row-name based matching of prepareData().
plainDataFrame <- function(d) if (identical(class(d), "data.frame")) d else as.data.frame(d)

# Select the formula's variables and the rows kept by na.action (the rows of the model frame of
# the formula with its bar terms as sums, as lme4 builds it), and add the grouping factors (one per
# grouping term, `site:id` = the interaction); rows are identified by .key.
selectData <- function(p, df, na.action) {
  formula <- p$lme4Formula
  rownames(df) <- df[[keyColumn]]
  # Only the response may stay missing (INLA treats a missing response as a
  # prediction); covariates, grouping variables, trials / exposure and link
  # variables must be complete in the rows that are kept.
  pred <- formulaVariables(p, response = FALSE)
  if (length(pred)) {
    kept <- na.action(df[pred])
    bad <- pred[vapply(pred, function(v) anyNA(kept[[v]]), NA)]
    if (length(bad))
      stop("Missing values in ", paste0("`", bad, "`", collapse = ", "), " (formula of '", p$response,
           "'): only the response may be missing with this `na.action`. Use ",
           "`na.action = na.omit` to drop such rows.", call. = FALSE)
  }
  vars <- formulaVariables(p)
  if (!nrow(na.action(df[vars]))) {
    # no row kept: the caller decides (B23)
    res <- df[0L, c(keyColumn, vars), drop = FALSE]
    for (g in unique(reGroups(p))) res[[g]] <- factor(character())
    rownames(res) <- NULL
    return(res)
  }
  frame <- stats::model.frame(barsAsSums(formula), df, na.action = na.action)
  terms <- unique(reGroups(p))
  groups <- stats::setNames(lapply(terms, groupFactor, frame = frame), terms)
  res <- df[rownames(frame), c(keyColumn, vars), drop = FALSE]
  # the model frame above covers only the variables of the lme4 formula; trials / exposure /
  # weights (aux) and the link variables are not in it, so na.action is applied once more
  # to drop (na.omit) or reject (na.fail) rows missing one of them
  if (length(p$variables$aux) || length(p$linkVariables)) {
    res <- na.action(res)
    attr(res, "na.action") <- NULL
  }
  for (g in names(groups)) res[[g]] <- groups[[g]][rownames(frame) %in% rownames(res)]
  rownames(res) <- NULL
  res
}

# The formula with every random-effect bar term `(a | g)` / `(a || g)` replaced by `(a + g)`: its
# model frame holds the variables of the fixed and random parts (as lme4's model frame).
barsAsSums <- function(f) {
  sub <- function(e) {
    if (!is.call(e)) return(e)
    if (identical(e[[1L]], quote(`|`)) || identical(e[[1L]], quote(`||`)))
      return(call("+", sub(e[[2L]]), sub(e[[3L]])))
    for (i in seq_along(e)[-1L]) e[[i]] <- sub(e[[i]])
    e
  }
  f[[length(f)]] <- sub(f[[length(f)]])
  f
}

# The grouping factor of the term `g` (`id`, or `site:id` = the interaction of its variables,
# levels `a:S01`) at the rows of the model frame; unused levels dropped.
groupFactor <- function(g, frame) {
  vars <- trimws(strsplit(g, ":", fixed = TRUE)[[1L]])
  if (length(vars) == 1L) return(factor(frame[[vars]]))
  f <- lapply(vars, function(v) factor(frame[[v]]))
  factor(do.call(interaction, c(f, list(sep = ":", drop = TRUE, lex.order = TRUE))))
}

# Every variable of the formula (and its link variables) must be a column of its data frame.
checkVariables <- function(df, p, argName) {
  miss <- setdiff(formulaVariables(p), names(df))
  if (length(miss))
    stop("Variable(s) used in formula for '", p$response, "' not found in `",
         argName, "`: ", paste(miss, collapse = ", "), call. = FALSE)
  df
}

# Key = "K" + user-provided row names if present (must be unique), else "K" + row number.
addKey <- function(df, argName, response = NULL) {
  if (keyColumn %in% names(df))
    stop("Column name '", keyColumn, "' is reserved for internal use.", call. = FALSE)
  if (!nrow(df))
    stop("The data frame in `", argName, "`", if (!is.null(response)) paste0(" for response '", response, "'"),
         " has no rows.", call. = FALSE)
  hasRowNames <- .row_names_info(df) > 0L
  ids <- if (hasRowNames) rownames(df) else seq_len(nrow(df))
  if (anyNA(ids) || anyDuplicated(ids))
    stop("Row names of a data frame in `", argName, "` must be unique and not missing.",
         call. = FALSE)
  df[[keyColumn]] <- paste0("K", ids)
  df
}

# Joint models are fitted reliably only when the responses on the scale of their linear predictor
# are of order 1 (2026-11-27, workbench-free experiment: a beta outcome linked to a Gaussian marker
# multiplied by k, and a Gaussian outcome multiplied by k): INLA's starting values and numerical
# steps and mvrem's default priors (zero equations, gamma ~ N(0, 10^2)) assume it. Outside these
# limits the fits were wrong without any warning (gamma 0.46 to -54 x the truth, residual SD up to
# 7 x) or INLA crashed. `sd`: the SD of an identity-scale response (gaussian with the identity link,
# t; not lognormal: rescaling does not change the SD of its log); `ratio`: SD(outcome) / SD(marker),
# the order of gamma (1 for an outcome on a link scale). A standardised zero equation (0 = eta - s u)
# widened the range only about twofold (marker SD 0.012 to 12), so it was not adopted.
scaleLimits <- list(sd = c(0.05, 10), ratio = c(0.1, 50))

# The SD of a response on the scale of its linear predictor when that is the response's own scale
# (NA otherwise: binomial, Poisson, beta, survival, ... are on a link scale of order 1; lognormal).
identityScaleSd <- function(p, df) {
  fam <- formulaFamily(p)
  identityScale <- fam$kind == "t" || (fam$kind == "gaussian" && identical(fam$link, "identity"))
  if (!identityScale) return(NA_real_)
  v <- evalInData(p, p$responseExpr, df)
  v <- v[is.finite(v)]
  if (length(v) < 2L) NA_real_ else stats::sd(v)
}

# A warning for every linked response whose scale is outside scaleLimits$sd, and for every link
# whose SD ratio is outside scaleLimits$ratio, with the rescaling to use (on the left-hand side, so
# that the response keeps its name). Returns the SDs invisibly.
checkResponseScales <- function(forms, data) {
  linked <- unique(unlist(lapply(c(forms$out, latentParts(forms)), scaledTargets), use.names = FALSE))
  parts <- c(forms$out, forms$long[intersect(names(forms$long), linked)])
  dfs <- bothParts(data)
  s <- vapply(parts, function(p) identityScaleSd(p, dfs[[p$response]]), 0)
  rescale <- function(r, v) {
    f <- 10^round(log10(v))
    sprintf("`I(%s %s %s) ~ ...`", lhs(r), if (f > 1) "/" else "*",
            format(if (f > 1) f else 1 / f, scientific = FALSE))
  }
  lhs <- function(r) parts[[r]]$lhs
  for (r in names(s)[!is.na(s) & (s < scaleLimits$sd[1] | s > scaleLimits$sd[2])])
    warning("The response ", lhs(r), " has standard deviation ", numText(s[[r]], 3), ": joint models are ",
            "fitted reliably only for responses of order 1 (SD between ", scaleLimits$sd[1], " and ",
            scaleLimits$sd[2], " on the scale of the linear predictor); the fit may be wrong without ",
            "an error. Rescale it, e.g. ", rescale(r, s[[r]]), " (the response keeps its name).",
            call. = FALSE)
  for (o in forms$out) for (tg in setdiff(scaledTargets(o), names(latentParts(forms)))) {
    so <- if (is.na(s[[o$response]])) 1 else s[[o$response]]
    sx <- s[[tg]]
    if (is.na(sx)) next
    ratio <- so / sx
    if (ratio >= scaleLimits$ratio[1] && ratio <= scaleLimits$ratio[2]) next
    warning("The association gamma (", tg, " -> ", o$response, ") is of order SD(", lhs(o$response), ") / SD(",
            lhs(tg), ") = ", numText(ratio, 3), ": fits are reliable only between ", scaleLimits$ratio[1],
            " and ", scaleLimits$ratio[2], " (the prior of gamma and INLA's numerical steps assume order 1). ",
            "Rescale ", lhs(tg), " so that its SD is closer to ", if (is.na(s[[o$response]])) "1" else
            paste0("that of ", lhs(o$response)), ".", call. = FALSE)
  }
  invisible(s)
}
