# Changelog

The main additions of each release, newest first. Details: [NEWS.md](NEWS.md).

## 0.5.0 (2026-12-01)

- Breaking: `predict()` returns a list, the predictions are `p$table`; results carry no attributes
  (`timeVariable()` is a plain string, `availableThreads()` is named by its limit).
- Breaking: the options `mvrem.zeroLogPrec` and `mvrem.naming` are removed; use `jsm(control = )`.
- The estimates tables explain `sd`: the posterior SD, the Bayesian counterpart of a standard error.
- Documentation from a statistician's review: binary outcomes, the family inputs, how subjects are matched.
- The cheatsheet shows the installation and a QR code of the README.

## 0.4.2 (2026-11-30)

- A survival formula on its own is a model (survival without markers, e.g. the reference for a joint model).
- Accelerated failure time survival outcomes: `lognormalSurvFamily()`, `loglogisticSurvFamily()`.
- `latexEquation()` output renders in GitHub Markdown (`\mathrm{}` instead of `\operatorname{}`).

## 0.4.1 (2026-11-30)

- A one-page cheatsheet: [cheatsheet/mvrem-cheatsheet.pdf](cheatsheet/mvrem-cheatsheet.pdf).

## 0.4.0 (2026-11-29)

- Several landmarks of one marker: `scaled(x, at = list(t = 2)) + scaled(x, at = list(t = 6))`.
- Named outcomes for competing risks: `outcome(death = time) | event(cause == 1) ~ ...`.
- Priors of fixed effects: `jsm(prior = list(y = list(t = normalCoef(0, 1))))`.
- Associations varying with a covariate: `scaled(x) + scaled(x):age`.
- `at` inside latent equations; numeric group levels in numeric order.
- Clear errors for formulae that were accepted silently.

## 0.3.0 (2026-11-29)

- Breaking: one list of formulae only (the pair style is removed); `outcome(z) ~` marks an outcome
  without a link; `keep`, `control` and `update(m, fit = TRUE)` replace older arguments and `refit()`.
- `plotEstimates()` replaces `plotFixedEffects()` and `plotAssociations()`.
- A single longitudinal formula is a mixed model.
- `scaled(x, at = list(t = 0))`: the marker at other covariate values (baseline, lags).
- `scaled(x, by = arm)`: one association per level of a categorical variable.
- A warning for responses far from unit scale; `lme4` is only suggested.

## 0.2.0 (2026-11-27)

- Latent equations: `latent(eta) ~ ... + scaled(x1) + scaled(x2)`, linked to outcomes by `scaled(eta)`.
- `scaled(x, coef = 1)` fixes an association coefficient.
- Parallel computation: `threads = "auto"` / `"A:B"`, `jsmApply()`.
- Colour and shape by a variable (`colorBy`, `shapeBy`) in the plots and the widget.
- Kaplan-Meier and model survival curves in `plot()`; `survivalCurves()`.

## 0.1.0 (2026-11-20)

- First public release: `jsm()` builds and fits multivariate joint models with INLA from lme4-style
  formulae, with outcomes linked to markers by `scaled()`.
- Families from Gaussian to Weibull survival, priors for random effects and associations.
- Result tables, predictions (refit or posterior sampling), interactive plots, a model diagram and
  the equations in LaTeX.
