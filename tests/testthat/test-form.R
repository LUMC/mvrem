# Tests of E18 / T46: one list of formulae (jsm(form) / collectFormulas(form)), splitFormulas(),
# `outcome()` on the left-hand side, the removed pair style and update() of the formulae. The
# reference is the fixture's list in the order outcomes, then longitudinal.

# ---- helpers ---------------------------------------------------------------

# Unfitted jsm() of fixture `name` with the formulae given as `form` (default: longitudinal
# first) and the reference model (outcomes first).
fxBoth <- function(name, form = NULL) {
  s <- fxSpec(name)
  if (is.null(form)) form <- c(s$long, s$out)
  if (is.function(form)) form <- form(s)
  build <- function(f) {
    args <- fxArgs(s)
    args$form <- f
    suppressWarnings(suppressMessages(do.call(jsm, c(args, fit = FALSE))))
  }
  list(comb = build(form), ref = build(c(s$out, s$long)))
}

# A collectFormulas() result without the order the formulae were passed in (`order`).
unordered <- function(f) f[setdiff(names(f), "order")]

# The data summary with its equations / missing rows in the reference order (outcomes, then
# longitudinal), whatever the order the formulae were passed in.
refOrderSummary <- function(m) {
  s <- m$dataSummary
  o <- c(names(m$forms$out), names(m$forms$long))
  for (t in c("equations", "missing")) {
    s[[t]] <- s[[t]][order(match(s[[t]]$response, o), seq_len(nrow(s[[t]]))), , drop = FALSE]
    rownames(s[[t]]) <- NULL
  }
  s
}

# Two models are the same up to the order the formulae were passed in (Q3: the results
# follow it, tested below): parsed formulae, data, data summary, INLA specification
# (stacks, families, terms, ...) and the INLA formula (text and LEVELS; its environment is
# a new one per build).
expectSameModel <- function(a, b) {
  expect_identical(unordered(a$forms), unordered(b$forms))
  expect_identical(a$data, b$data)
  expect_identical(refOrderSummary(a), refOrderSummary(b))
  ia <- a$inla; ib <- b$inla
  expect_identical(ia[setdiff(names(ia), "formula")], ib[setdiff(names(ib), "formula")])
  expect_identical(ia$stacks, ib$stacks)
  expect_identical(deparse(inlaFormula(a)), deparse(inlaFormula(b)))
  expect_identical(environment(inlaFormula(a))$LEVELS, environment(inlaFormula(b))$LEVELS)
  expect_equal(inlaFormula(a), inlaFormula(b))
  expect_identical(a$options, b$options)
}

# The message of the error raised by `expr` (fails if there is none).
errorText <- function(expr) conditionMessage(expect_error(expr))

# ---- reference models: any order gives the same model ------------------------

for (nm in c("beta", "multi", "surv", "priors")) {
  test_that(paste0("jsm(form): longitudinal first gives the reference model (fixture ", nm, ")"), {
    m <- fxBoth(nm)
    expectSameModel(m$comb, m$ref)
    expect_identical(unordered(m$comb$forms), unordered(fxForms(nm)))
    f <- fxForms(nm)
    expect_identical(m$comb$forms$order, c(names(f$long), names(f$out)))
    expect_identical(m$ref$forms$order, c(names(f$out), names(f$long)))
  })
}

test_that("jsm(form): any interleaving keeps the order within each part and gives the same model", {
  orders <- list(
    function(s) c(s$out, s$long),
    function(s) c(s$long, s$out),
    function(s) list(s$long[[1]], s$out[[1]], s$long[[2]], s$out[[2]]),
    function(s) list(s$out[[1]], s$long[[1]], s$out[[2]], s$long[[2]]))
  for (o in orders) {
    m <- fxBoth("multi", o)
    expectSameModel(m$comb, m$ref)
  }
  # the order within a part follows the order given
  m <- fxBoth("multi", function(s) rev(c(s$out, s$long)))
  expect_identical(names(m$comb$forms$out), c("cnt", "k"))
  expect_identical(names(m$comb$forms$long), c("x2", "x1"))
  expect_identical(m$comb$forms$order, c("x2", "x1", "cnt", "k"))
  expect_identical(m$comb$inla$responses, m$ref$inla$responses[c(2, 1, 4, 3)])
})

test_that("jsm(form): names of the list are ignored; the call stores `form`", {
  m <- fxBoth("beta", function(s) list(a = s$long[[1]], b = s$out[[1]]))
  expectSameModel(m$comb, m$ref)
  expect_true("form" %in% names(m$comb$call))
})

test_that("jsm(): the removed pair style is a clear error", {
  s <- fxSpec("beta")
  expect_error(jsm(s$out, s$long, s$data, family = s$family, fit = FALSE),
               "`data` is a list of formulae: the pair style .* was removed")
  expect_error(jsm(s$out, s$long[[1]], fit = FALSE), "the pair style")
  expect_error(jsm(s$out, formLong = s$long, data = s$data, fit = FALSE), "unused argument")
  expect_error(jsm(formOut = s$out, data = s$data, fit = FALSE), "unused argument")
  expect_error(jsm(c(s$out, s$long), data = s$data, dataOut = s$data, fit = FALSE), "unused argument")
  expect_error(collectFormulas(s$out, s$long), "`family` is a list of formulae: the pair style")
})

test_that("jsm(form): a single formula with scaled() but no longitudinal formula fails", {
  expect_error(jsm(y ~ t + scaled(x1), data = fxSmallData(), fit = FALSE),
               "unknown longitudinal response\\(s\\): x1")
})

# ---- single formulae ---------------------------------------------------------

test_that("collectFormulas(form): single formulae", {
  # a single formula as `form` is a one-element list
  expect_identical(splitFormulas(y ~ t + scaled(x)), list(out = list(y ~ t + scaled(x)), long = list()))
  f <- collectFormulas(list(y ~ t + scaled(x), x ~ t + (1 | id)))
  expect_identical(f, collectFormulas(c(y ~ t + scaled(x), x ~ t + (1 | id))))
  expect_identical(f$order, c("y", "x"))
  expect_identical(collectFormulas(list(x ~ t + (1 | id), y ~ t + scaled(x)))$order, c("x", "y"))
  # a single formula without scaled() is a longitudinal model of its own (no outcome, no link)
  one <- collectFormulas(x ~ t + (1 | id))
  expect_identical(names(one$long), "x")
  expect_length(one$out, 0L)
  expect_identical(one$order, "x")
  expect_identical(splitFormulas(x ~ t), list(out = list(), long = list(x ~ t)))
  expect_identical(collectFormulas(list(k ~ t), family = list(k = "poisson"))$long$k$family$family, "poisson")
})

# ---- collectFormulas() directly ----------------------------------------------

test_that("collectFormulas(form): any order gives the same parts, families included", {
  for (nm in c("beta", "multi", "surv", "priors")) {
    s <- fxSpec(nm)
    fl <- collectFormulas(c(s$long, s$out), family = s$family)
    expect_identical(unordered(fl), unordered(fxForms(nm)))
    expect_identical(fl$order, c(names(fl$long), names(fl$out)))
    expect_identical(collectFormulas(form = c(s$out, s$long), family = s$family), fxForms(nm))
  }
  # `family` keys on response names of either part
  f <- collectFormulas(list(x1 ~ t, y ~ scaled(x1)), family = list(y = "beta", x1 = "poisson"))
  expect_equal(f$out$y$family$family, "beta")
  expect_equal(f$long$x1$family$family, "poisson")
  expect_error(collectFormulas(list(x1 ~ t, y ~ scaled(x1)), family = list(q = "poisson")),
               "`family` names do not match any response: q")
})

test_that("splitFormulas(): outcomes are the formulae with scaled() or outcome(), order kept per part", {
  s <- splitFormulas(list(x1 ~ t + (1 | id), y ~ t + scaled(x1), x2 ~ t, z ~ scaled(x2) + scaled(x1)))
  expect_identical(s$out, list(y ~ t + scaled(x1), z ~ scaled(x2) + scaled(x1)))
  expect_identical(s$long, list(x1 ~ t + (1 | id), x2 ~ t))
  # LHS transformations and family inputs count by response variable
  s2 <- splitFormulas(list(k | trials(n) ~ scaled(x), log(x) ~ t))
  expect_length(s2$out, 1L)
  expect_length(s2$long, 1L)
  s3 <- splitFormulas(list(outcome(w) ~ t, y ~ scaled(x), x ~ t))
  expect_identical(s3$out, list(outcome(w) ~ t, y ~ scaled(x)))
  expect_identical(s3$long, list(x ~ t))
})

# ---- outcome() on the left-hand side -----------------------------------------

test_that("outcome(): an outcome without scaled() terms", {
  f <- collectFormulas(list(outcome(w) ~ t + (1 | id), z ~ t + scaled(x1), x1 ~ t + (1 | id)))
  expect_identical(names(f$out), c("w", "z"))
  expect_identical(f$order, c("w", "z", "x1"))
  w <- f$out$w
  expect_identical(w$response, "w")
  expect_identical(w$lhs, "w")
  expect_identical(w$part, "out")
  expect_length(w$scaled, 0L)
  expect_identical(w$linkVariables, character())
  expect_equal(w$lme4Formula, w ~ t + (1 | id), ignore_attr = TRUE)
  # the model is the one built from the parts (an outcome without a link)
  d <- fxSmallData()
  d$w <- d$y
  m <- jsm(list(outcome(w) ~ t + (1 | id), z ~ t + scaled(x), x ~ t + (1 | id)),
           data = transform(d, z = y), fit = FALSE)
  expect_identical(names(m$forms$out), c("w", "z"))
  expect_false("w" %in% vapply(m$inla$scaled, `[[`, "", "out"))
})

test_that("outcome(): transformed responses, family inputs inside or after it, scaled() allowed", {
  p <- parseJsmFormula(outcome(log(w)) ~ t, "long")
  expect_identical(c(p$response, p$lhs, p$part), c("w", "log(w)", "out"))
  p1 <- parseJsmFormula(outcome(k) | trials(n) ~ t, "out")
  p2 <- parseJsmFormula(outcome(k | trials(n)) ~ t, "out")
  expect_identical(p1$aux, list(trials = quote(n)))
  expect_identical(p2$aux, p1$aux)
  expect_identical(p2$response, "k")
  f <- collectFormulas(list(outcome(y) ~ t + scaled(x), x ~ t))
  expect_identical(names(f$out), "y")
  expect_identical(scaledTargets(f$out$y), "x")
})

test_that("outcome(): malformed uses are errors", {
  expect_error(parseJsmFormula(outcome(k | trials(n)) | trials(m) ~ t), "both inside and after outcome\\(\\)")
  expect_error(parseJsmFormula(outcome(a, b) ~ t), "outcome\\(\\) takes exactly one argument")
  # a named argument names the response (T54): outcome(y = a) is the response y, a copy of a
  expect_identical(parseJsmFormula(outcome(y = a) ~ t)$source, "a")
  expect_error(parseJsmFormula(outcome(y) ~ t, "latent"), "needs `latent\\(name\\)`")
  # an outcome() formula is no scaled() target
  expect_error(collectFormulas(list(outcome(w) ~ t, y ~ scaled(w), x ~ t, z ~ scaled(x))),
               "scaled\\(w\\) in `y ~ scaled\\(w\\)` targets `outcome\\(w\\) ~ t`, which is an outcome")
  # still at least one scaled() in the model; a lone outcome() formula is a longitudinal model
  expect_error(collectFormulas(list(outcome(w) ~ t)), "write it without outcome\\(\\), as `w ~ ...`")
  expect_error(collectFormulas(list(outcome(w) ~ t, outcome(v) ~ 1)), "No scaled\\(\\) term")
})

# ---- errors ------------------------------------------------------------------

test_that("errors: a formula without scaled() that is no target is named", {
  msg <- errorText(collectFormulas(list(x1 ~ t, y ~ scaled(x1), z ~ t + (1 | id))))
  expect_match(msg, "`z ~ t + (1 | id)` has no scaled() term and is not the target of one", fixed = TRUE)
  expect_match(msg, "mark an outcome without scaled() as `outcome(z) ~ ...`", fixed = TRUE)
  # all of them are listed
  msg2 <- errorText(collectFormulas(list(x1 ~ t, y ~ scaled(x1), z ~ t, w ~ 1)))
  expect_match(msg2, "`z ~ t`, `w ~ 1` have no scaled() term and are not the target of one", fixed = TRUE)
  # no scaled() at all: every formula is unlinked
  expect_error(collectFormulas(list(y ~ t, x ~ t)), "`y ~ t`, `x ~ t` have no scaled")
  # through jsm()
  expect_error(jsm(list(x ~ t, y ~ scaled(x), z ~ 1), data = fxSmallData(), fit = FALSE),
               "`z ~ 1` has no scaled")
})

test_that("errors: a scaled() target that is an outcome is named", {
  msg <- errorText(collectFormulas(list(x1 ~ t, y ~ scaled(x1), z ~ t + scaled(y))))
  expect_match(msg, "scaled(y) in `z ~ t + scaled(y)` targets `y ~ scaled(x1)`, which is an outcome",
               fixed = TRUE)
  # an outcome naming itself
  expect_error(collectFormulas(list(x ~ t, y ~ scaled(x) + scaled(y))),
               "scaled\\(y\\) in `y ~ scaled\\(x\\) \\+ scaled\\(y\\)` targets `y ~ scaled\\(x\\) \\+ scaled\\(y\\)`")
  expect_error(jsm(list(x ~ t, y ~ scaled(x), k ~ scaled(y)), data = fxSmallData(), fit = FALSE),
               "scaled\\(y\\) in `k ~ scaled\\(y\\)`.*is an outcome")
})

test_that("errors: problems of the parts are reported", {
  # unknown target (reported before the then unlinked formula)
  expect_error(collectFormulas(list(y ~ scaled(x9), x1 ~ t)), "unknown longitudinal response\\(s\\): x9")
  # duplicated responses
  expect_error(collectFormulas(list(y ~ scaled(x), x ~ t, log(x) ~ t)), "more than once: x")
  expect_error(collectFormulas(list(y ~ scaled(x), x ~ t, y ~ 1)), "more than once: y")
  expect_error(collectFormulas(list(y ~ scaled(x), x ~ t, outcome(y) ~ 1)), "more than once: y")
  # repeated target in one formula, nested scaled(), syntax errors
  expect_error(collectFormulas(list(y ~ scaled(x) + scaled(x), x ~ t)), "more than once for: x")
  expect_error(collectFormulas(list(y ~ log(scaled(x)), x ~ t)), "top-level")
  expect_error(collectFormulas(list(y ~ scaled(x), ~ t)), "two-sided")
  expect_error(collectFormulas(list(y ~ scaled(x), cbind(a, b) ~ t)), "exactly one variable")
})

test_that("errors: formula arguments", {
  expect_error(collectFormulas(), "No model formulae")
  expect_error(jsm(data = fxSmallData(), fit = FALSE), "No model formulae")
  expect_error(collectFormulas(list(y ~ scaled(x), "x ~ t")), "formula or a non-empty list of formulae")
  expect_error(collectFormulas(list()), "formula or a non-empty list of formulae")
  expect_error(splitFormulas("y ~ t"), "formula or a non-empty list of formulae")
})

# ---- update() ----------------------------------------------------------------

test_that("update(): `form` replaces all formulae, other arguments keep them", {
  m <- fxBoth("beta")
  cc <- update(m$comb, threads = 2, evaluate = FALSE)
  expect_true("form" %in% names(cc))
  mc <- suppressWarnings(suppressMessages(update(m$comb, family = list(y = "beta", x1 = studentTFamily()))))
  mr <- suppressWarnings(suppressMessages(update(m$ref, family = list(y = "beta", x1 = studentTFamily()))))
  expectSameModel(mc, mr)
  expect_equal(mc$forms$long$x1$family$family, "t")
  newForm <- list(x1 ~ t + (1 | id), y ~ 1 + scaled(x1))
  m1 <- suppressMessages(update(m$comb, form = newForm))
  expect_identical(names(m1$forms$out), "y")
  m3 <- suppressMessages(update(m$comb, form = rev(newForm)))
  expectSameModel(m3, m1)
})
