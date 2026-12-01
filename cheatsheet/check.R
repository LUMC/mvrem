# Checks the code on the cheatsheet against the package (run by cheatsheet/render.sh from the
# package root; INLA needed only for the f() argument check of re(..., model = "rw1")):
#  1. every function named on the sheet exists (an export of mvrem, a base R function or a
#     formula term of mvrem's syntax);
#  2. every formula and every scaled() / random-effect term on the sheet parses;
#  3. the complete examples build with jsm(fit = FALSE) on simulated data;
# and draws the plotModel() figure of the sheet's example model (cheatsheet/plotModel.png).
# Stops with an error naming the snippets that fail.

suppressMessages(if (file.exists("DESCRIPTION") && requireNamespace("devtools", quietly = TRUE))
  devtools::load_all(".", quiet = TRUE) else library(mvrem))

sheet <- paste(readLines("cheatsheet/mvrem-cheatsheet.typ", warn = FALSE), collapse = "\n")
failures <- character()
fail <- function(what, msg) failures <<- c(failures, sprintf("%s\n    %s", what, msg))

# the code on the sheet: fn("...") / cd("...") / raw("...") strings and ```r blocks
unescape <- function(s) gsub('\\\\"', '"', s)
inline <- regmatches(sheet, gregexpr('(fn|cd|raw)\\("((\\\\"|[^"])*)"\\)', sheet))[[1]]
inline <- unescape(sub('^(fn|cd|raw)\\("(.*)"\\)$', "\\2", inline))
blocks <- regmatches(sheet, gregexpr("```r\n(.*?)```", sheet))[[1]]
blocks <- sub("```$", "", sub("^```r\n", "", blocks))

# 1. function names
formulaTerms <- c("scaled", "re", "outcome", "latent", "trials", "exposure", "event", "weights")
code <- c(inline, blocks)
called <- unique(unlist(regmatches(code, gregexpr("(?<![A-Za-z0-9_.:$])[A-Za-z.][A-Za-z0-9_.]*(?=\\()",
                                                  code, perl = TRUE))))
known <- function(f) f %in% formulaTerms || exists(f, envir = asNamespace("mvrem")) || exists(f)
for (f in called[!vapply(called, known, TRUE)]) fail(paste0(f, "()"), "is not a function of mvrem or R")
exported <- getNamespaceExports("mvrem")
internal <- called[vapply(called, function(f) exists(f, envir = asNamespace("mvrem"), inherits = FALSE) &&
                            !f %in% exported && !exists(f, envir = baseenv()) &&
                            !f %in% c(formulaTerms, "plot", "predict", "summary", "update", "coef",
                                      "residuals"), TRUE)]
for (f in internal) fail(paste0(f, "()"), "is internal to mvrem (not exported)")

# simulated data for the checks
set.seed(1)
n <- 40; visits <- 0:6
d <- data.frame(id = rep(sprintf("S%02d", 1:n), each = length(visits)), t = rep(visits, n))
b <- rnorm(n, 0, 0.5)[match(d$id, unique(d$id))]
d$x1 <- 1 + 0.3 * d$t + b + rnorm(nrow(d), 0, 0.3)
d$x2 <- rpois(nrow(d), exp(0.5 + 0.1 * d$t + b))
d$x <- d$x1
d$y <- plogis(-1 + 0.5 * d$x1 + rnorm(nrow(d), 0, 0.3))
d$arm <- rep(c("A", "B"), length.out = n)[match(d$id, unique(d$id))]
d$age <- round(rnorm(n, 60, 8))[match(d$id, unique(d$id))] / 10
d$site <- paste0("C", (match(d$id, unique(d$id)) - 1) %% 4 + 1)
d$week <- d$t
d$n <- 10; d$k <- rbinom(nrow(d), 10, d$y)
d$pt <- runif(nrow(d), 0.5, 2); d$cnt <- rpois(nrow(d), d$pt * exp(0.2 * d$x1))
d$w <- runif(nrow(d), 0.5, 2); d$z <- rnorm(nrow(d))
surv <- d[d$t == 0, c("id", "arm", "age", "x1")]
surv$time <- rexp(n, exp(-2 + 0.3 * surv$x1)); surv$status <- rbinom(n, 1, 0.7)
surv$cause <- ifelse(surv$status == 1, sample(1:2, n, TRUE), 0)
surv$t <- surv$time


# 2. formulae and terms
try1 <- function(what, expr) tryCatch(expr, error = function(e) fail(what, conditionMessage(e)))
mustFail <- c("x ~ x")                                   # "Not allowed" on the sheet
for (s in unique(inline)) {
  if (grepl("\\.\\.\\.|= \\)|\\(\\)$", s)) next       # placeholders: '...', 'prior = )', 'scaled()'
  s <- sub("^[a-z]+ <- ", "", s)
  if (s %in% mustFail) {
    ok <- tryCatch({ parseJsmFormula(stats::as.formula(s), part = "long"); TRUE }, error = function(e) FALSE)
    if (ok) fail(s, "is shown as not allowed but parses")
  } else if (grepl("^jsm\\(", s)) {
    try1(s, suppressMessages(eval(parse(text = sub("\\)$", ", fit = FALSE)", s)))))
  } else if (grepl("~", s)) {
    try1(s, parseJsmFormula(stats::as.formula(s), part =
      if (grepl("^latent\\(", s)) "latent" else if (grepl("scaled\\(|^outcome\\(", s)) "out" else "long"))
  } else if (grepl("^scaled\\(", s)) {
    try1(s, parseJsmFormula(stats::as.formula(paste("y ~ 1 + age +", s)), part = "out"))
  } else if (grepl("^(re)?\\(.*\\|", s)) {
    try1(s, parseJsmFormula(stats::as.formula(paste("x ~ 1 + t +", s)), part = "long"))
  }
}

build <- function(what, ...) invisible(tryCatch(suppressMessages(suppressWarnings(jsm(..., fit = FALSE))),
                                                error = function(e) { fail(what, conditionMessage(e)); NULL }))

# the example of "Fit a model"
fitBlock <- blocks[grepl("m <- jsm\\(", blocks)]
exprs <- as.list(parse(text = fitBlock))                     # the block's assignment m <- jsm(...)
call <- exprs[vapply(exprs, function(e) is.call(e) && identical(e[[1]], as.name("<-")) &&
                                         identical(e[[2]], as.name("m")), TRUE)][[1]][[3]]
call$fit <- FALSE
m <- tryCatch(suppressMessages(eval(call)), error = function(e) { fail("Fit a model", conditionMessage(e)); NULL })
build("formula roles", list(y ~ t + scaled(x), x ~ t + (1 + t | id), outcome(z) ~ t + (1 | id)), data = d)
build("latent", list(latent(eta) ~ 1 + scaled(x1) + scaled(x2), y ~ 1 + scaled(eta),
                     x1 ~ t + (1 | id), x2 ~ t + (1 | id)),
      data = d, family = list(y = "beta", x2 = "poisson"))
build("left-hand sides", list(log(y) ~ scaled(x1), k | trials(n) ~ scaled(x1), cnt | exposure(pt) ~ scaled(x1),
                              x1 | weights(w) ~ t + (1 | id)),
      data = d, family = list(k = binomialFamily(link = "probit"), cnt = "poisson"))
build("survival", list(time | event(status) ~ 1 + scaled(x1, at = list(t = 0)), x1 ~ t + (1 | id)),
      data = list(time = surv, x1 = d), family = list(time = weibullSurvFamily()))
build("survival alone", time | event(status) ~ arm + age, data = surv,
      family = list(time = weibullSurvFamily()))
build("AFT", list(time | event(status) ~ 1 + scaled(x1, at = list(t = 0)),
                  outcome(t2 = time) | event(status) ~ arm + scaled(x1, at = list(t = 0)), x1 ~ t + (1 | id)),
      data = list(time = surv, t2 = surv, x1 = d),
      family = list(time = lognormalSurvFamily(), t2 = loglogisticSurvFamily()))
build("competing risks", list(outcome(death = time) | event(cause == 1) ~ 1 + scaled(x1, at = list(t = 0)),
                              outcome(relapse = time) | event(cause == 2) ~ 1 + scaled(x1, at = list(t = 0)),
                              x1 ~ t + (1 | id)),
      data = list(death = surv, relapse = surv, x1 = d),
      family = list(death = exponentialSurvFamily(), relapse = exponentialSurvFamily()))
build("random effects", list(y ~ scaled(x1) + scaled(x2) + scaled(x),
                             x1 ~ t + (1 + t || id) + (1 | site) + (1 | site:id),
                             x2 ~ t + (0 + t | id) + (1 | id),
                             if (requireNamespace("INLA", quietly = TRUE))   # f() arguments are checked
                               x ~ t + re(1 + t | id, prior = wishartPrec()) + re(1 | week, model = "rw1")
                             else x ~ t + re(1 + t | id, prior = wishartPrec())),
      data = d, family = list(y = "beta", x2 = "poisson"))
build("associations", list(y ~ 1 + age + scaled(x, prior = normalCoef(0, 1)) + scaled(x):age,
                           z ~ 1 + scaled(x, at = list(t = 2)) + scaled(x, at = list(t = 6)) +
                             scaled(x, at = list(t = t - 1)),
                           k | trials(n) ~ arm + scaled(x, by = arm), cnt ~ scaled(x, coef = 1),
                           x ~ t + (1 + t | id)),
      data = d, family = list(y = "beta", k = "binomial", cnt = "poisson"))
build("priors", list(y ~ t + scaled(x1), x1 ~ t + re(1 + t | id, prior = wishartPrec(scale = "data"))),
      data = d, family = list(y = betaFamily(phi = gammaPrec(1, 0.1))),
      prior = list(x1 = list(t = normalCoef(0, 1)), y = normalCoef(0, 10)))
build("mixed model", x ~ t + (1 | id), data = d)

if (length(failures)) {
  stop("the cheatsheet does not match the package:\n  ", paste(failures, collapse = "\n  "), call. = FALSE)
}

# the figure of plotModel(): the example model, built without INLA
grDevices::png("cheatsheet/plotModel.png", width = 900, height = 420, res = 150, type = "cairo")
graphics::par(mar = c(0, 0, 0, 0))
plotModel(m, cex = 1.25)
invisible(grDevices::dev.off())
cat(sprintf("cheatsheet: %d functions, %d snippets, 12 models checked\n", length(called), length(unique(inline))))
