#' All estimates of a fitted model in one table
#'
#' `estimatesTable()` joins the fixed effects ([fixedEffects()]), the association
#' coefficients ([associations()]), the standard deviations and correlations of
#' the random effects and the residual standard deviations
#' ([varianceComponents()]) and the other hyperparameters of the likelihoods
#' ([hyperparameters()]) into one data frame, one row per parameter, labelled
#' with the names of the model. It is the table of a paper's results section;
#' `format()` writes it as Markdown or LaTeX.
#'
#' @param x A fitted `mvremModel`, e.g. from [jsm()].
#' @param response Names of the responses to include (default: all).
#' @param style For `format()`: `"text"` (default; aligned columns, as printed),
#'   `"markdown"` (a pipe table), `"latex"` (a `tabular` environment for a LaTeX
#'   document) or `"array"` (the same table as a LaTeX `array`, to be placed in
#'   display math (`$$ ... $$`) of an HTML document: KaTeX and MathJax render it,
#'   `tabular` they do not).
#' @param digits Significant digits in `format()` / `print()`.
#' @param ... Ignored.
#' @return A data frame of class `mvremEstimates` with `response`, `type`
#'   (`"fixed"`, `"association"`, `"sd"`, `"correlation"`, `"residual"`,
#'   `"family"`, or `"other"` for hyperparameters mvrem does not recognise),
#'   `parameter` (e.g. `(Intercept)`, `t`, `gamma (x1 -> y)`, `SD t | id`, `corr (Intercept), t | id`,
#'   `residual SD`, `phi`), and the posterior `mean`, `sd` (the posterior standard deviation:
#'   the Bayesian counterpart of a standard error, not an SD of the data), `q0.025`, `q0.5`,
#'   `q0.975`; rows grouped by response (in the order the formulae were passed to [jsm()]). `format()` returns a
#'   character string (lines separated by newlines) with the posterior mean, its posterior SD and the
#'   95% credible interval per row (the text style: `mean (sd)` and a line explaining `sd`).
#' @examples
#' \dontrun{
#' estimatesTable(m)
#' cat(format(estimatesTable(m), "markdown"))
#' cat(format(estimatesTable(m, "y"), "latex", digits = 2))
#' cat("$$", format(estimatesTable(m), "array"), "$$", sep = "\n")   # in an R Markdown chunk
#' }
#' @export
estimatesTable <- function(x, ...) UseMethod("estimatesTable")

#' @rdname estimatesTable
#' @export
estimatesTable.mvremModel <- function(x, response = NULL, ...) {
  tab <- estimateRows(x, response)
  tab$.marginal <- NULL
  structure(tab, class = c("mvremEstimates", "data.frame"))
}

# The order of the parameter types in estimatesTable() (within a response).
estimateTypes <- c("fixed", "association", "sd", "correlation", "residual", "family", "other")

# The rows of estimatesTable() as a plain data frame, with `.marginal`: a list column, per row the
# posterior density of the parameter (two-column matrix; on the scale of the row: SDs for `sd` /
# `residual`), read only with `marginals = TRUE` (else NULL entries).
estimateRows <- function(x, response = NULL, marginals = FALSE) {
  needFit(x)
  resp <- selectResponses(x, response)
  stats <- c("mean", "sd", "q0.025", "q0.5", "q0.975")
  f <- x$fit
  rows <- function(r, type, parameter, df, marg = NULL) {
    df <- as.data.frame(df)
    out <- cbind(data.frame(response = as.character(r), type = rep(type, nrow(df)),
                            parameter = rep_len(as.character(parameter), nrow(df)), stringsAsFactors = FALSE),
                 df[stats])
    out$.marginal <- if (marginals && length(marg)) unname(marg) else vector("list", nrow(df))
    out
  }
  hyperMarg <- function(nm) f$marginals.hyperpar[nm]
  effLabel <- function(e) modelEffectLabel(x, e)
  out <- list()
  fe <- fixedEffects(x)
  # the INLA name of each fixed-effect row: the rows of a response follow its design columns
  feInla <- unlist(lapply(unique(fe$response), function(r) names(x$inla$fixed[[r]]$columns)))
  out$fixed <- rows(fe$response, "fixed", effLabel(fe$term), fe, f$marginals.fixed[feInla])
  a <- associations(x)
  na <- rep(NA_character_, nrow(a))
  aVar <- variantSuffix(a$at %||% na, a$by %||% na)
  aMod <- modSuffix(a$interaction %||% na)
  out$assoc <- rows(a$outcome, "association", paste0("gamma (", linkLabel(a$longitudinal, a$outcome), aVar, ")", aMod), a,
                    hyperMarg(associationRows(x)$.inla))
  vcs <- varianceComponentsOrNull(x, "the estimates table")
  vc <- vcs$table
  if (!is.null(vc) && nrow(vc)) {
    k <- vc$parameter == "sd" & vc$block != "residual"
    out$sd <- rows(vc$response[k], "sd", paste0("SD ", effLabel(vc$effect[k]), " | ", vc$group[k]), vc[k, ],
                   vcs$marginals[k])
    k <- vc$parameter == "correlation"
    out$cor <- rows(vc$response[k], "correlation",
                    paste0("corr ", effLabel(vc$effect[k]), ", ", effLabel(vc$effect2[k]), " | ", vc$group[k]),
                    vc[k, ], vcs$marginals[k])
    k <- vc$block == "residual"
    out$res <- rows(vc$response[k], "residual", "residual SD", vc[k, ], vcs$marginals[k])
  }
  h <- hyperTable(x)
  fam <- h[h$type %in% "family" & !h$short %in% "prec", ]
  out$fam <- rows(fam$response, "family", fam$parameter, fam, hyperMarg(fam$.inla))
  oth <- h[is.na(h$type), ]
  out$oth <- rows(rep("", nrow(oth)), "other", oth$parameter, oth, hyperMarg(oth$.inla))
  tab <- do.call(rbind, unname(out))
  tab <- tab[tab$response %in% c(resp, ""), , drop = FALSE]
  tab <- orderByResponse(x, tab, then = match(tab$type, estimateTypes))
  rownames(tab) <- NULL
  tab
}

# The line under the printed estimates table that explains its columns.
sdNote <- " sd: posterior SD (the Bayesian counterpart of a standard error); 95% credible interval"

#' @rdname estimatesTable
#' @export
format.mvremEstimates <- function(x, style = c("text", "markdown", "latex", "array"), digits = 3, ...) {
  style <- match.arg(style)
  num <- function(v) numText(v, digits)
  # a zero-row table gives zero rows (paste0() of empty vectors with constants has length 1)
  rowPaste <- function(...) if (nrow(x)) paste0(...) else character()
  est <- rowPaste(num(x$mean), " (", num(x$sd), ")")
  ci <- rowPaste("[", num(x$q0.025), ", ", num(x$q0.975), "]")
  resp <- ifelse(duplicated(x$response), "", x$response)
  if (style == "text") {
    if (!nrow(x)) return(" response type parameter mean (sd) 95% interval\n (no estimates)")
    df <- data.frame(response = resp, type = x$type, parameter = x$parameter,
                     `mean (sd)` = est, `95% interval` = ci, check.names = FALSE)
    # the short header keeps the table within 80 columns; the line below explains it
    return(paste(c(utils::capture.output(print(df, row.names = FALSE, right = FALSE)), sdNote),
                 collapse = "\n"))
  }
  if (style == "markdown") {
    md <- function(v) gsub("|", "\\|", v, fixed = TRUE)
    lines <- c("| response | parameter | mean (posterior SD) | 95% interval |", "|---|---|---|---|",
               rowPaste("| ", md(resp), " | ", md(x$parameter), " | ", est, " | ", ci, " |"))
    return(paste(lines, collapse = "\n"))
  }
  tex <- function(v) gsub("->", "$\\\\to$", gsub("([_&%$#{}])", "\\\\\\1", v))
  if (style == "array") {       # the tabular as display math: KaTeX / MathJax render it
    txt <- function(v) ifelse(nzchar(v), paste0("\\text{", tex(v), "}"), "")
    lines <- c("\\begin{array}{llrr}", "\\hline",
               "\\text{response} & \\text{parameter} & \\text{mean (posterior SD)} & \\text{95\\% interval} \\\\",
               "\\hline",
               rowPaste(txt(resp), " & ", txt(x$parameter), " & ", gsub(" ", "\\\\ ", est), " & ",
                        gsub(" ", "\\\\ ", ci), " \\\\"),
               "\\hline", "\\end{array}")
    return(paste(lines, collapse = "\n"))
  }
  lines <- c("\\begin{tabular}{llrr}", "\\hline",
             "response & parameter & mean (posterior SD) & 95\\% interval \\\\", "\\hline",
             rowPaste(tex(resp), " & ", tex(x$parameter), " & ", est, " & ", ci, " \\\\"),
             "\\hline", "\\end{tabular}")
  paste(lines, collapse = "\n")
}

#' @rdname estimatesTable
#' @export
print.mvremEstimates <- function(x, digits = 3, ...) {
  cat(format(x, "text", digits = digits), "\n", sep = "")
  invisible(x)
}
