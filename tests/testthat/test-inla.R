# T51: the INLA internals mvrem relies on. After an INLA upgrade run this file first
# (`Rscript -e 'devtools::test(filter = "inla")'`): a failure names the assumption that broke.
# Without INLA everything here is skipped.

test_that("INLA: the functions mvrem and its tests call exist", {
  skip_if_not_installed("INLA")
  exported <- c("inla", "inla.models", "inla.list.models", "inla.surv", "inla.tmarginal", "inla.zmarginal",
                "inla.posterior.sample")
  for (f in exported) expect_true(is.function(getExportedValue("INLA", f)), info = f)
  # the tests read the f() terms INLA sees (the `hyper` of embedded calls, see buildInlaFormula())
  expect_true(is.function(get("inla.interpret.formula", envir = asNamespace("INLA"))))
  # the inverse links of predict(method = "sample")
  for (l in c("logit", "log", "probit", "cloglog", "identity"))
    expect_true(is.function(getExportedValue("INLA", paste0("inla.link.inv", l))), info = l)
})

test_that("INLA: f() takes the arguments mvrem passes (checkFArguments() reads its formals, T54)", {
  skip_if_not_installed("INLA")
  fa <- names(formals(INLA::f))
  expect_true(all(c("model", "copy", "values", "n", "hyper", "constr", "fixed", "order", "scale.model") %in% fa))
  # mvrem's own arguments of re() / scaled() must not shadow f() arguments
  expect_false(any(c("coef", "at", "by") %in% fa))
})

test_that("INLA: every family constructor names a likelihood, link and hyperparameters INLA knows", {
  skip_if_not_installed("INLA")
  lik <- INLA::inla.models()$likelihood
  fams <- list(gaussianFamily(prec = gammaPrec()), studentTFamily(prec = gammaPrec(), dof = list(initial = 2)),
               lognormalFamily(prec = gammaPrec()), gammaFamily(prec = gammaPrec()), betaFamily(phi = gammaPrec()),
               poissonFamily(), negBinomialFamily(size = gammaPrec()), binomialFamily(),
               betaBinomialFamily(rho = list(initial = 0)), weibullSurvFamily(alpha = list(initial = 0)),
               exponentialSurvFamily(), lognormalSurvFamily(prec = gammaPrec()), loglogisticSurvFamily(alpha = list(initial = 0)),
               zeroInflatedPoissonFamily(type = 0, prob = list(initial = 0)),
               zeroInflatedPoissonFamily(type = 1), zeroInflatedNegBinomialFamily(type = 1, size = gammaPrec(),
                                                                                  prob = list(initial = 0)))
  for (f in fams) {
    expect_true(f$family %in% names(lik), info = f$family)
    l <- lik[[f$family]]
    expect_true(f$link %in% l$link, info = f$family)
    # mvrem writes control.link only when the link is not INLA's default (controlFamily())
    expect_identical(f$linkDefault, setdiff(l$link, "default")[1], info = f$family)
    shorts <- vapply(l$hyper, function(h) if (is.null(h$short.name)) "" else h$short.name, "")
    expect_true(all(names(f$hyper) %in% shorts), info = f$family)
    expect_identical(isTRUE(l$survival), "event" %in% f$aux, info = f$family)
  }
})

test_that("INLA: survival likelihoods list the cure-model coefficients that hyperTable() skips", {
  skip_if_not_installed("INLA")
  for (s in c("weibullsurv", "exponentialsurv", "lognormalsurv", "loglogisticsurv")) {
    shorts <- vapply(INLA::inla.models()$likelihood[[s]]$hyper, `[[`, "", "short.name")
    expect_true(any(grepl("^beta[0-9]+$", shorts)), info = s)
  }
  h <- hyperTable(fxModel("surv"))
  expect_false(anyNA(h$type))
  expect_false(any(grepl("^beta[0-9]+$", h$short)))
})

test_that("INLA: the hyperparameter rows of the fits are named as latentHyperRows() spells them", {
  skip_if_not_installed("INLA")
  for (nm in c("beta", "multi", "surv", "priors")) {
    m <- fxModel(nm)
    known <- latentHyperRows(m$inla)
    rows <- rownames(m$fit$summary.hyperpar)
    expect_true(all(known$.inla %in% rows), info = nm)
    expect_true(all(known$internal[!is.na(known$internal)] %in% names(m$fit$internal.marginals.hyperpar)),
                info = nm)
    expect_true(all(known$.inla %in% names(m$fit$marginals.hyperpar)), info = nm)
    # every row recognised: the likelihood rows by position, the latent ones by name
    expect_false(anyNA(hyperTable(m)$type), info = nm)
    # the fixed-effect rows are the design columns
    expect_setequal(rownames(m$fit$summary.fixed), unlist(lapply(m$inla$fixed, function(f) names(f$columns))))
  }
})

test_that("INLA: an `expression:` prior (halfCauchySd()) is accepted", {
  skip_if_not_installed("INLA")
  m <- fxModel("priors")                                 # x2 ~ ... + re(1 | id, prior = halfCauchySd(1))
  hy <- priorHyper(halfCauchySd(1), 1L)
  expect_match(hy$prec$prior, "^expression:")
  expect_false(is.null(m$fit))
  h <- hyperTable(m)
  expect_true(any(h$response == "x2" & h$type == "random"))
})

test_that("INLA: the configurations of a fit with keep = \"samples\" have the fields the sampler reads", {
  skip_if_not_installed("INLA")
  skip_if_not_installed("Matrix")
  m <- fxModelConfig("multi")
  cs <- m$fit$misc$configs
  expect_true(all(c("config", "contents") %in% names(cs)))
  expect_true(all(c("tag", "start", "length") %in% names(cs$contents)))
  cf <- cs$config[[1]]
  expect_true(all(c("log.posterior", "mean", "Q", "theta") %in% names(cf)))
  expect_length(m$fit$misc$from.theta, nrow(m$fit$summary.hyperpar))
})
