# mvrem 0.5.0

* The cheatsheet shows how to install mvrem (INLA from its own repository first) and has a QR code of the
  README on GitHub.
* The options `mvrem.zeroLogPrec` and `mvrem.naming` are removed: the model comes from the call alone.
  Set them with `jsm(control = list(zeroLogPrec = , naming = ))` (`zeroLogPrec` also per latent
  equation with `latentSpec(logPrec = )`). With `mvrem.zeroLogPrec` set, `update()` could lose a
  `control` given as a variable.
* Fixed: the equation tooltip of the precision of a zero-equation field said "fixed at exp(-6)" also
  when `control = list(zeroLogPrec = )` or `latentSpec(logPrec = )` set another value.
* The warnings of the lme4 fits behind the data-scaled priors come one by one, each prefixed with the
  block it belongs to (they were joined into one warning).
* `predict()` returns a list of class `mvremPredictions`: the predictions are `p$table` (or
  `as.data.frame(p)`), with `p$type`, `p$method`, `p$methodChosen`, `p$nsamples` and `p$model` (the refitted
  model) instead of attributes; `print(p)` and `plot(p)` are unchanged.
* The estimates tables say what `sd` is: the posterior standard deviation (the Bayesian counterpart of a
  standard error). `print()` of `estimatesTable()` adds a line explaining it, `format(.., "markdown" /
  "latex")` writes `mean (posterior SD)`, `summary()` explains it on top, and so do the help pages.
* Documentation (from a statistician's review): binary outcomes (`binomialFamily()` without `trials()`)
  have their own row in the families tables (README, `?families`, cheatsheet, vignette); the README
  explains the family inputs `trials()` / `exposure()` / `event()` / `weights()` in a table and how
  subjects and outcome-marker rows are matched (no `id =` argument; also `?jsm`); the vignette explains
  the ellipses of `plotRandomEffects(type = "pairs")`, whose widget legend uses plainer words.
* No attributes on results any more: `availableThreads()` is named by the limit that decided (was attribute
  `source`), `timeVariable()` returns a plain string (the source is in `m$time$source`), `survivalCurves()`
  has no attributes `band` / `nsamples` / `colorBy` (its note no longer gives the number of draws).
* Internal simplifications (no change of results): no `<<-`, no attribute on the prepared data, base R
  functions instead of hand-written loops, shared helpers instead of duplicated code.

# mvrem 0.4.2

* A survival formula on its own is a model: `jsm(time | event(status) ~ x + arm, data = d,
  family = list(time = weibullSurvFamily()))` fits a survival model without markers (written with or
  without `outcome()`), e.g. the reference for a joint model. `print()` says "Survival model"; the
  plots, `survivalCurves()`, `estimatesTable()` and the equations work as for a joint model.
* Accelerated failure time (AFT) survival outcomes: `lognormalSurvFamily()` (log T normal) and
  `loglogisticSurvFamily()`. Their coefficients, also the association coefficients of `scaled()`, are log
  time ratios (positive = longer survival, the opposite sign to the Weibull and exponential), as
  `survival::survreg()` reports them; checked against it. Survival curves, `plot()` and `latexEquation()`
  support them. Their times must be positive.
* The error for `time | event(status) ~ ...` without a survival family says to give one.
* `latexEquation()` writes link functions and functions of covariates as `\mathrm{logit}`, `\mathrm{ns}`
  (was `\operatorname{}`, which GitHub's math rejects), so its output renders in GitHub Markdown too;
  the README's equations now render on GitHub.
* `CHANGELOG.md`: the main additions of each release in a short list (linked from the README).

# mvrem 0.4.1

* A one-page cheatsheet of the syntax and the functions: `cheatsheet/mvrem-cheatsheet.pdf` (linked from the
  README; its code is checked against the package when it is rendered).

# mvrem 0.4.0

* `fixedEffects()`, `hyperparameters()` and `associations()` take `response` like the other result
  functions (before, `fixedEffects(m, "y")` ignored `"y"`).
* Clear errors for formulae that were accepted silently: `.` on the right-hand side, the response on its
  own right-hand side (`x ~ x`), an effect in two random-effect blocks of one group
  (`(1 | id) + (1 + t | id)`), an outcome used as a covariate of a marker it is linked to, and (with INLA
  installed) an extra argument of `re()` / `scaled()` that `INLA::f()` does not take (`re(1 | id, modle = "rw1")`,
  with the closest name suggested). A latent equation in a model without an outcome says so.
* One marker can be linked several times with different `at`:
  `y ~ scaled(x, at = list(t = 2)) + scaled(x, at = list(t = 6))` estimates one association per
  landmark (labels `gamma (x -> y, t = 2)`; `associations()` has a column `at`).
* `outcome(death = time) | event(cause == 1) ~ ...` names an outcome's response, so that two
  outcomes can use one variable: competing risks as cause-specific hazards
  (`outcome(relapse = time) | event(cause == 2) ~ ...` next to it).
* `jsm(prior = list(y = list(t = normalCoef(0, 1)), x = normalCoef(0, 10)))` sets priors of the
  fixed effects, by response and term (one prior: all fixed effects of the response); without it
  INLA's default stays. Note: `prior` is the fourth argument of `jsm()`, before `time`.
* `y ~ scaled(x) + scaled(x):age` lets the association vary with a numeric variable of the
  outcome data (coefficient `gamma (x -> y):age`; `associations()` has a column `interaction`).
* `at` also works inside a latent equation: `latent(eta) ~ 1 + scaled(x1, at = list(t = 0)) + ...`
  is a latent process made of the markers at baseline.
* Numeric group levels are in numeric order, so a structured random effect such as
  `re(1 | week, model = "rw1")` has weeks 1, 2, ..., 10 as neighbours (before, 10 came between 1 and 2).

# mvrem 0.3.0

Breaking changes to the interface of `jsm()` (before 1.0, without a transition release):

* One list of formulae only: the pair style `jsm(<outcomes>, <longitudinal>, data)` and the
  arguments `formOut`, `formLong`, `dataOut`, `dataLong`, `familyOut` and `familyLong` are removed
  (also from `collectFormulas()`, `prepareData()` and `summarizeData()`). Data for separate
  formulae go in `data` as a list named by response; families in `family`. An old-style call
  gives an error that says how to rewrite it.
* `outcome(z) ~ ...` on the left-hand side marks an outcome without a `scaled()` term (the only
  thing the pair style was still needed for); `outcome(k) | trials(n) ~ ...` and
  `outcome(log(z)) ~ ...` work as for any response.
* `jsm(keep = c("criteria", "samples"))` replaces `criteria = TRUE` and the
  `inlaOptions = list(control.compute = list(config = TRUE))` needed by
  `predict(method = "sample")` and the bands of `survivalCurves()`.
* `naming` and `zeroLogPrec` moved into `jsm(control = list(naming = , zeroLogPrec = ))` (the
  options `mvrem.naming` / `mvrem.zeroLogPrec` still set the defaults).
* `refit()` is removed: `update(m, fit = TRUE)` fits a model built with `fit = FALSE` (or one INLA
  failed on). `update()` with only `fit`, `verbose`, `threads`, `inlaOptions` or `keep` fits the
  stored model again without rebuilding it, e.g. `update(m, keep = "samples")`.
* `plotFixedEffects()` and `plotAssociations()` are replaced by `plotEstimates()`: forest plots
  (or posterior densities, `type = "density"`) of all parameters of `estimatesTable()`, one panel
  per response and kind (fixed effects, associations, standard deviations, correlations, family
  parameters); `which` selects the kinds, e.g. `plotEstimates(m, which = c("fixed", "association"))`.
* `inlaFamilies()` and `controlFamily()` are no longer exported (INLA's likelihoods:
  `INLA::inla.list.models("likelihood")`). The pipeline steps behind `jsm()` (`collectFormulas()`,
  `prepareData()`, `buildInlaFormula()`, ...) are grouped in the help ("pipeline steps").
* `lme4` moved from Imports to Suggests: `prepareData()` builds the grouping factors without it;
  only the data-scaled priors (`wishartPrec(scale = "data")`, `pcSd(u = "data")`, ...) need it, and
  say so when it is missing.
* Internal: a test file of the INLA internals mvrem relies on (`devtools::test(filter = "inla")`
  after an INLA upgrade).

* A model of a single longitudinal formula, `jsm(x ~ t + (1 | id), data = d)`, is allowed: a mixed
  model without outcomes or links, with every result function, plot and prediction method. Two or
  more formulae still need every longitudinal one linked by a `scaled()` term.
* `scaled(x, at = list(t = 0))` links an outcome to the marker at other values of the marker's
  covariates: at baseline (the outcome data then need no time column, e.g. one outcome per
  subject), at a lag (`at = list(t = t - 1)`) or at a time of the outcome's data
  (`at = list(t = tEntry)`). Shown in `print()` and `latexEquation()`.
* `scaled(x, by = arm)` estimates one association per level of a categorical variable of the
  outcome data (e.g. a different effect of the marker per treatment arm); `associations()` gets a
  column `by`, `estimatesTable()` rows `gamma (x -> y, arm = A)`.
* Bug fixed (T53): data-dependent terms of a formula (`scale(t)`, `poly(t, 2)`, `splines::ns(t, 2)`,
  `bs()`) were recomputed on the rows that link a marker to an outcome (and on a latent equation's
  points and the rows of `predict()`), so the outcome saw another marker than the one fitted: with
  `scale(t)` the outcome's intercept was wrong, `predict(method = "sample")` disagreed with
  `"refit"`, and `ns()` failed when the outcome was measured at one time. They now keep their
  centring, scaling and knots from the response's own data, as `predict.lm()` does.
* lme4's nested grouping `(1 | site/id)` is an error giving the blocks to write instead,
  `(1 | site) + (1 | site:id)`; before, it silently became `(1 | site:id)` alone.
* `jsm()` warns when a response modelled on its own scale (Gaussian, Student-t) is far from unit
  scale (SD outside 0.05 to 10), or when the size of an association, SD(outcome) / SD(marker), is
  outside 0.1 to 50. In simulations such models gave wrong estimates without any error (or INLA
  failed); the warning gives the rescaling to use on the left-hand side, e.g. `I(x1 / 100) ~ ...`.
  See `?jsm`, "Scale of the responses".
* `fillValue()`, which builds the INLA labels, is vectorised: building a model with large data is
  several times faster (64,000 stack rows: 9.8 s -> 1.4 s).
* With several threads INLA's results vary slightly between identical runs; `jsm(threads = 1)`
  makes them repeat exactly (documented; the package's tests now fit single-threaded).

* Internal: the source files are grouped by layer (`util-`, `spec-`, `data-`, `build-`, `fit-`, `res-`,
  `viz-`), and a test checks that no layer uses one above it. No change for users.

# mvrem 0.2.0

* Latent equations (E38): `latent(eta) ~ 1 + t + (1 | id) + scaled(x1) + scaled(x2)` is an
  unobserved process combining fixed and random effects with scaled copies of longitudinal
  responses; outcomes link to it with `scaled(eta)` (markers -> latent -> outcomes). Its options
  go in the family list, `family = list(eta = latentSpec(center, centerTargets, logPrec))`. The
  latent is evaluated at the values of its variables in the data of its outcomes, through one
  field shared by all of them. `fittedValues(m, "eta")` gives the latent process at these points;
  `associations()` gets a column `level`. Its scale and sign are identified only by the priors
  unless a coefficient is fixed: `scaled(x, coef = 1)` (new, for any `scaled()`). Checked against
  a hand-written INLA model of the same structure (identical results at the same
  hyperparameters). Not yet: `predict(method = "sample")` (refits instead), latents of latents.
* `jsm(zeroLogPrec = )` sets the fixed log precision of the zero-equation fields (default -6, as
  before; also `options(mvrem.zeroLogPrec = )`); it is kept by `update()` and `predict()`.
* `modelFit()` has a row `observations` (the criteria over the observation rows of all responses)
  before `overall` (INLA's totals, which also count the zero-equation rows: these grow with the
  number of links, so compare models with `observations`).

* Parallel computation (E37): `threads` of `jsm()` / `refit()` / `predict()` also takes `"auto"` (the
  cores `availableThreads()` finds: container CPU quota, SLURM / SGE variables, 2 under `R CMD check`,
  only the performance cores on Apple Silicon) and `"A:B"` (outer : inner INLA threads); `jsmApply()`
  runs independent fits in parallel R processes (forked on Linux and on macOS in a terminal or
  `Rscript`, separate sessions on Windows and in RStudio / Positron / R.app) and divides the core budget.
  The separate sessions attach mvrem and get the workspace variables that `FUN` uses, so `FUN`
  runs as in the caller's session. Tested on Linux and macOS (Apple Silicon); Windows is untested.
* Colour and shape (E30): `plot()`, `plotResiduals()`, `plot()` of predictions and
  `plotRandomEffects(type = "pairs")` take `colorBy` and `shapeBy` (a categorical variable of the
  data, including columns no formula uses); the widget offers all such variables in dropdowns,
  and clicking a level in a legend hides / shows that subset.
* The widget's search box lists the matching subjects in a dropdown and also finds them by a
  subject-level variable (e.g. a clinic).
* `survivalCurves()` arguments renamed before their first release: `colorBy` (was `by`), `nTimes`
  (was `n`), `seed = NULL` (was 1), as in `plot()` / `predict()`; a missing value of `colorBy` is the
  level `"(missing)"`.
* `plotAssociations()` takes `response`; `plot()` of predictions takes `response` and `ids`.
* Arguments are validated up front: `fit`, `verbose`, `criteria` must be TRUE / FALSE, `threads` a
  positive whole number, `"auto"` or `"A:B"`, `inlaOptions` a named list (also with `fit = FALSE`), `n` / `ncol` /
  `nsamples` / `nTimes` whole numbers.
* Bugs fixed: `offset()` in a formula was dropped silently (now an error: give the exposure on the
  left-hand side); a formula without fixed effects (`x ~ 0 + (1 | id)`) failed; a data frame without
  rows, or `na.action = na.omit` dropping every row of a response, failed with an internal error;
  a link variable of different type in the outcome and the longitudinal data failed with an
  internal error; a categorical covariate with one value gave R's contrasts error; a numeric grouping
  variable was offered as a time variable; `survivalCurves()` failed when `colorBy` had missing
  values; the model survival curve of a Weibull outcome with a fixed shape was all `NA`; a subject
  with outcome data but no marker data got marker random-effect labels outside the model's levels
  when the outcome (or latent equation) had no random effect on that group.
* `varianceComponents()$table` has a column `blockId` (the position of the block in the
  formula) next to the display label `block`.

* `plot()` draws a survival outcome as its Kaplan-Meier curve (censored times as open circles,
  linked to the subjects in the widget) with the model's survival curve averaged over the subjects;
  a 95% band when the fit keeps INLA's configurations (`config = TRUE`); one curve per level with
  `colorBy`. The curves are also available as a data frame from the new `survivalCurves()`.
* `plot()` of predictions with `colorBy`: the observations behind the predictions are faint, the
  predicted means and bounds opaque.

# mvrem 0.1.0

First public release. The interface may still change.

* `jsm()` builds and fits multivariate joint models with INLA from lme4-style formulae: several
  longitudinal markers and outcomes, each with its own family, fixed and random effects; an outcome
  is linked to a marker by `scaled(x)` (the marker's linear predictor times an estimated
  coefficient), also when the two are measured at different times.
* Families: Gaussian, Student t, lognormal, gamma, beta, Poisson, negative binomial, binomial,
  beta-binomial, zero-inflated Poisson and negative binomial, Weibull and exponential survival
  (marker evaluated at one time per subject), and any other INLA likelihood via `inlaFamily()`;
  inputs `trials()`, `exposure()`, `event()` and observation `weights()`.
* Priors for random effects (`gammaPrec()`, `pcSd()`, `halfNormalSd()`, `halfCauchySd()`,
  `wishartPrec()`), optionally scaled from an lme4 fit (`"data"`), and `normalCoef()` for
  associations.
* Results with readable names: `summary()`, `estimatesTable()`, `fixedEffects()`, `associations()`,
  `hyperparameters()`, `randomEffects()`, `varianceComponents()`, `fittedValues()`, `residuals()`,
  `modelFit()`; predictions for new subjects and times (`predict()`, by refitting or by sampling the
  posterior).
* Plots, interactive when htmlwidgets is installed: data and fitted values, residuals, random
  effects, variance components, fixed effects, associations, predictions; a model diagram
  (`plotModel()`) and the model equations in LaTeX (`latexEquation()`).
* Not yet: a time-varying ("current value") survival association. The default priors are not final.
