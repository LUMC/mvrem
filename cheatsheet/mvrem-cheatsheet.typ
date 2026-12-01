// mvrem cheatsheet: one landscape A4 page in the style of the tidyverse cheatsheets.
// Render with cheatsheet/render.sh: it checks the code against the package (check.R) and
// sets the version. Refresh at every release (CLAUDE.md, "Releases").

#let version = sys.inputs.at("version", default: "development version")
#let date = sys.inputs.at("date", default: datetime.today().display())

// colours: the official LUMC blue of the logo (#1b458f) and Leiden University's supporting colour
// of the Faculty of Medicine / LUMC (#0E67B9, Pantone 7461 C; huisstijl.universiteitleiden.nl);
// the role fills (marker / outcome / latent) are plotModel()'s, so that they match its figure
#let dark = rgb("#1b458f")
#let blue = rgb("#0e67b9")
#let grey = rgb("#5f6b75")
#let body = rgb("#2a2a2a")
#let fillLong = rgb("#dcecf7")
#let fillOut = rgb("#fdebd2")
#let fillLatent = rgb("#e3f1e0")
#let fillCode = blue.lighten(94%)

#set page(paper: "a4", flipped: true, margin: (x: 6mm, top: 5mm, bottom: 8mm),
  footer: context [
    #set text(size: 6pt, fill: grey)
    #line(length: 100%, stroke: 0.4pt + grey)
    #v(-1.2mm)
    mvrem #version · #date · Leiden University Medical Center ·
    Learn more: #raw("vignette(\"mvrem\")"), #raw("?jsm"), #raw("?collectFormulas"), #raw("?families"), #raw("?priors") ·
    github.com/LUMC/mvrem
    #h(1fr) Colours as in #raw("plotModel()"): #box(fill: fillLong, inset: 1pt)[marker] #box(fill: fillOut, inset: 1pt)[outcome] #box(fill: fillLatent, inset: 1pt)[latent]
  ])
#set text(font: ("Helvetica Neue", "DejaVu Sans"), size: 7.5pt, fill: body)
#set par(leading: 0.4em, spacing: 0.5em)
#show raw: set text(font: ("Source Code Pro", "Menlo", "DejaVu Sans Mono"), size: 6.6pt)
// all code bold in the LUMC blue; the R code blocks keep their syntax colours
#show raw: set text(fill: dark, weight: "bold")
#show raw.where(block: true): it => block(fill: fillCode, inset: (x: 3pt, y: 3pt), radius: 2pt, width: 100%, it)
#show math.equation: set text(size: 7.2pt)

// building blocks
#let section(title, sub: none) = {
  v(1.8mm)
  block(below: 1mm, {
    text(size: 9.5pt, weight: "bold", fill: dark, upper(title))
    if sub != none { h(4pt); text(size: 6.6pt, fill: grey, sub) }
  })
  line(length: 100%, stroke: 0.8pt + blue)
  v(-0.4mm)
}
#let fn(s) = text(fill: dark, weight: "bold", raw(s))
#let cd(s) = raw(s)
#let desc(body) = text(fill: rgb("#444444"), body)
// short code + explanation, aligned in two columns
#let entries(..rows, w: 50%) = grid(columns: (w, 1fr), column-gutter: 4pt, row-gutter: 3.4pt,
  ..rows.pos().map(r => (r.at(0), desc(r.at(1)))).flatten())
// long code + explanation, flowing (the explanation follows the code)
#let items(..rows) = for r in rows.pos() {
  block(above: 3.4pt, below: 0pt, par(hanging-indent: 8pt, [#r.at(0) #h(2pt) #desc(r.at(1))]))
}
#let chip(fill, body) = box(fill: fill, inset: (x: 2.5pt, y: 1.6pt), radius: 1.5pt, stroke: 0.4pt + dark,
  text(fill: dark, weight: "bold", size: 6.6pt, body))
#let note(body) = block(above: 3.5pt, text(size: 6.4pt, fill: grey, body))

// hex logo: a marker linked to an outcome
#let hexLogo(size) = {
  let w = size * 0.866
  let pts = range(6).map(k => {
    let a = 90deg + k * 60deg
    (w / 2 + size / 2 * calc.cos(a), size / 2 * (1 - calc.sin(a)))
  })
  box(width: w, height: size, {
    place(polygon(fill: dark, stroke: 1.2pt + blue, ..pts))
    place(center + horizon, block(width: w, align(center, {
      box(fill: fillLong, inset: 2pt, radius: 1pt, text(fill: dark, size: 6pt, weight: "bold")[x])
      text(fill: white, size: 7pt)[ #sym.arrow.r ]
      box(fill: fillOut, inset: 2pt, radius: 1pt, text(fill: dark, size: 6pt, weight: "bold")[y])
      v(-2pt)
      text(fill: white, size: 9.5pt, weight: "bold")[mvrem]
    })))
  })
}

// ---------------------------------------------------------------- header
#grid(columns: (auto, 1fr, auto), column-gutter: 8pt, align: horizon,
  hexLogo(18mm),
  {
    block(below: 2.2mm, {
      text(size: 19pt, weight: "bold", fill: dark)[Multivariate joint models with mvrem :: ]
      text(size: 19pt, weight: "bold", fill: blue)[CHEATSHEET]
    })
    text(size: 7.8pt)[
      *mvrem* fits joint models of several *longitudinal markers* and *outcomes*, each with its own family,
      fixed and random effects, as one Bayesian model estimated with *INLA* (r-inla.org).
      An outcome is linked to a marker through a *scaled copy of the marker's linear predictor*, one estimated
      coefficient $gamma$ per #cd("scaled()") term. The whole model is written as formulae; INLA's interface stays hidden.
    ]
  },
  // installation: INLA is not on CRAN (as in the README)
  block(width: 76mm, {
    block(below: 1mm, {
      text(size: 9.5pt, weight: "bold", fill: dark, upper("Install"))
      h(4pt); text(size: 6.6pt, fill: grey)[INLA first, from its own repository]
    })
    set text(size: 6.2pt)
    show raw: set text(size: 6.2pt)
```r
install.packages("INLA", dep = TRUE,
  repos = c(getOption("repos"),
    INLA = "https://inla.r-inla-download.org/R/stable"))
install.packages(c("remotes", "htmlwidgets"))
remotes::install_github("LUMC/mvrem")
```
  }))
#v(-1.5mm)

#columns(4, gutter: 5mm)[

// ================================================================ column 1
#section("The model")
#align(center, image("plotModel.png", width: 92%))
#v(-2mm)
#align(center, text(size: 6.2pt, fill: grey)[#raw("plotModel(m)") of the model below, before fitting])
*Marker* $x$ (longitudinal), observation $j$ of subject $i$:
$ g_x (E x_(i j)) = eta_x (i, t_(i j)) = bold(X) beta_x + bold(Z) b_(x i) $
*Outcome* $y$, row $k$ of subject $i$ at time $t_k$:
$ g_y (E y_k) = bold(X) beta_y + bold(Z) b_(y i) + gamma_1 eta_(x 1)(i, t_k) + gamma_2 eta_(x 2)(i, t_k) $
#note[A marker enters at the *outcome row's own* subject and covariate values (matched by value),
so outcomes and markers may be measured at different times. The random effects of different
formulae are independent: the links carry the dependence.]

#section("Fit a model")
```r
library(mvrem)
m <- jsm(
  list(y  ~ 1 + t + scaled(x1) + scaled(x2),
       x1 ~ 1 + t + (1 + t | id),
       x2 ~ 1 + t + (1 | id)),
  data   = d,          # id, t, y, x1, x2
  family = list(y  = betaFamily(),
                x2 = "poisson"))
m                      # what was fitted
estimatesTable(m)      # every estimate
```
#entries(w: 31%,
  (fn("form"), [one list of formulae, any order]),
  (fn("data"), [one data frame (long format, one row per visit), or a list named by response]),
  (fn("family"), [named list; unlisted: #cd("gaussianFamily()")]),
  (fn("prior"), [priors of the fixed effects]),
  (fn("time"), [time axis of the plots (detected)]),
  (fn("keep"), [#cd("\"criteria\""): DIC, WAIC, CPO; #cd("\"samples\""): configurations for a fast #cd("predict()")]),
  (fn("threads"), [#cd("\"auto\""), #cd("1") (repeatable), #cd("\"4:2\"")]),
  (fn("fit = FALSE"), [build only (formulae, data, equations); no INLA needed]),
  (fn("control"), [rarely: #cd("list(zeroLogPrec = -6)")]),
  (fn("inlaOptions"), [more #cd("INLA::inla()") arguments]),
)
#note[One formula alone: a longitudinal one is a mixed model, #cd("jsm(x ~ t + (1 | id), d)"); a survival one
(#cd("time | event(status) ~ x")) a survival model without markers.]

#section("Scale of the responses")
A Gaussian marker should have an SD between about 0.05 and 10, and SD(outcome) / SD(marker) should be
between 0.1 and 50; otherwise a fit can be wrong *without an error*. #fn("jsm()") warns; rescale on the
left-hand side: #cd("I(x / 100) ~ ...") (estimates in the new units).

// ================================================================ column 2
#colbreak()
#section("Formulae", sub: "the role is in the syntax")
#items(
  ([#chip(fillOut)[outcome] #cd("y ~ t + scaled(x)")], [has #cd("scaled()") terms: linked to the markers they name]),
  ([#chip(fillLong)[marker] #cd("x ~ t + (1 + t | id)")], [no #cd("scaled()"); named in some #cd("scaled()")]),
  ([#chip(fillOut)[outcome] #cd("outcome(z) ~ t + (1 | id)")], [an outcome without links]),
  ([#chip(fillLatent)[latent] #cd("latent(eta) ~ 1 + scaled(x1) + scaled(x2)")], [an unobserved process between markers and outcomes; outcomes link with #cd("scaled(eta)"); options #cd("latentSpec()")]),
)
#note[Every marker must be linked; a model needs at least one #cd("scaled()"). Not allowed: #cd(".") on the
right, #cd("x ~ x"), an outcome as covariate of the equations linked to it.]

#section("Left-hand side", sub: "one variable; family inputs after |")
#items(
  (cd("log(y) ~ ..."), [transformed; the response is still #cd("y")]),
  (cd("k | trials(n) ~ ..."), [binomial: number of trials (default 1)]),
  (cd("cnt | exposure(pt) ~ ..."), [counts: exposure, mean $"pt" dot e^eta$]),
  (cd("time | event(status) ~ ..."), [survival, one row per subject; #cd("status") 1 = event, 0 = censored]),
  (cd("x | weights(w) ~ ..."), [precision of row $i$ times $w_i$ (gaussian, t, gamma, beta)]),
  (cd("k | trials(n) + weights(w) ~ ..."), [several inputs (#cd("inlaFamily()"))]),
  (cd("outcome(death = time) | event(cause == 1) ~ ..."), [a named copy of #cd("time"): competing risks, one cause-specific hazard per cause (#cd("relapse") with #cd("cause == 2"))]),
)

#section("Random effects", sub: "lme4 notation")
#items(
  (cd("(1 + t | id)"), [correlated intercept and slope, default prior]),
  (cd("(1 + t || id)"), [uncorrelated: each design column its own effect, also each level of a factor]),
  (cd("(0 + t | id) + (1 | id)"), [two independent blocks]),
  (cd("(1 | site) + (1 | site:id)"), [nested groups (#cd("site/id") is an error)]),
  (cd("re(1 + t | id, prior = wishartPrec())"), [#cd("re()") is #cd("( )") with a prior or other arguments]),
  (cd("re(1 | week, model = \"rw1\")"), [a structured INLA model; numeric levels in order, equally spaced]),
)
#note[Named arguments of #cd("re()") / #cd("scaled()") other than #cd("prior") go to #cd("INLA::f()") and are checked against it.
An effect may be in one block per group only.]

#section("Data", sub: "outcome rows meet the marker by value")
#{
  set text(size: 6.3pt)
  let tab(fill, hd, ..cells) = table(columns: 3, inset: (x: 3pt, y: 1.2pt), stroke: none, align: right,
    fill: (_, r) => if r == 0 { fill }, ..hd.map(h => text(weight: "bold", h)), ..cells)
  grid(columns: (auto, auto, 1fr), column-gutter: 5pt, align: top,
    tab(fillLong, ([id], [t], [x]), [1], [0], [1.2], [1], [1], [1.5], [1], [2], [1.9], [2], [0], [0.8]),
    tab(fillOut, ([id], [t], [y]), [1], [1.5], [0.31], [2], [0.5], [0.12]),
    desc[The row (id 1, t 1.5) of #cd("y") uses $eta_x (1, 1.5)$ from #cd("x ~ t + (1 + t | id)"): the marker's
    fit at a time without a visit. The outcome data need every covariate and group of the marker's formula
    (or #cd("at = ")).],
  )
}

// QR code of the README on GitHub (readme-qr.svg: qrcode::qr_code("https://github.com/LUMC/mvrem#readme"))
#v(3mm)
#grid(columns: (auto, 1fr), column-gutter: 6pt, align: horizon,
  image("readme-qr.svg", width: 13mm),
  text(size: 6.8pt)[*README on GitHub*: installation, an example, the syntax \
    #text(fill: dark, size: 6.4pt, raw("github.com/LUMC/mvrem"))])

// ================================================================ column 3
#colbreak()
#section("Associations: scaled()")
#items(
  (cd("scaled(x)"), [$gamma thin eta_x$ at the outcome row's #cd("id"), #cd("t")]),
  (cd("scaled(x, prior = normalCoef(0, 1))"), [prior of $gamma$; default $N(0, 10^2)$]),
  (cd("scaled(x, coef = 1)"), [$gamma$ fixed (e.g. the scale of a latent process)]),
  (cd("scaled(x, at = list(t = 0))"), [the marker at baseline; the outcome data need no #cd("t")]),
  (cd("scaled(x, at = list(t = t - 1))"), [one unit earlier: an expression of the outcome data]),
  (cd("scaled(x, at = list(t = 2)) + scaled(x, at = list(t = 6))"), [two landmarks of one marker, one $gamma$ each]),
  (cd("scaled(x, by = arm)"), [one $gamma$ per level of #cd("arm")]),
  (cd("scaled(x) + scaled(x):age"), [$(gamma + gamma_"age" dot "age") thin eta_x$ for a numeric #cd("age")]),
  (cd("scaled(eta)"), [an outcome linked to a latent equation]),
)

#section("Families", sub: "family = list(y = ..., k = \"binomial\")")
#{
  set text(size: 6.5pt)
  table(columns: (auto, 1fr), inset: (x: 2pt, y: 1.7pt), stroke: none,
    fill: (_, r) => if r == 0 { fillLong } else if calc.even(r) { fillCode },
    table.header([*constructor*], [*response · hyper*]),
    fn("gaussianFamily()"), [real · #cd("prec")],
    fn("studentTFamily()"), [real · #cd("prec"), #cd("dof")],
    fn("lognormalFamily()"), [positive · #cd("prec")],
    fn("gammaFamily()"), [positive · #cd("prec")],
    fn("betaFamily()"), [in (0, 1) · #cd("phi")],
    fn("binomialFamily()"), [0 / 1 (binary); 0, ..., n with #cd("trials(n)")],
    fn("betaBinomialFamily()"), [0, ..., n · #cd("rho")],
    fn("poissonFamily()"), [count],
    fn("negBinomialFamily()"), [count · #cd("size")],
    fn("zeroInflatedPoissonFamily()"), [count · #cd("prob")],
    fn("zeroInflatedNegBinomialFamily()"), [count · #cd("size"), #cd("prob")],
    fn("weibullSurvFamily()"), [time · #cd("alpha")],
    fn("exponentialSurvFamily()"), [time],
    fn("lognormalSurvFamily()"), [time (AFT) · #cd("prec")],
    fn("loglogisticSurvFamily()"), [time (AFT) · #cd("alpha")],
    fn("inlaFamily(\"name\")"), [any INLA · #cd("hyper")],
    fn("latentSpec()"), [latent · #cd("logPrec")],
  )
}
#note[#cd("link = ") in the constructor: #cd("binomialFamily(link = \"probit\")"). An INLA name
(#cd("\"poisson\"")) is the constructor with its defaults. Survival, one row per subject (the marker at
#cd("t") of that row): Weibull / exponential $gamma$ = log hazard ratio; AFT $gamma$ = log time ratio
(positive: longer survival).]

#section("Predict, update, inspect")
#entries(w: 47%,
  (fn("p <- predict(m, newd)"), [new subjects or new times; #fn("plot(p)")]),
  (cd("  method = \"sample\""), [no INLA run, 5-10#sym.times faster; needs #cd("keep = \"samples\"")]),
  (fn("update(m, data = d2)"), [refit with changes]),
  (fn("update(m, fit = TRUE)"), [fit a model built with #cd("fit = FALSE")]),
  (fn("latexEquation(m)"), [the equations; #cd("annotate = \"tooltip\"")]),
  (fn("formatInlaFormula(m)"), [the generated INLA formula]),
  (fn("inlaFit(m)"), [the INLA object; #fn("inlaData(m)")]),
  (fn("jsmApply(X, FUN)"), [several fits in parallel]),
)

// ================================================================ column 4
#colbreak()
#section("Priors", sub: "?priors")
#entries(w: 47%,
  (fn("gammaPrec(shape, rate)"), [precision $tau tilde "Gamma"$]),
  (fn("pcSd(u, alpha)"), [PC prior, $P(sigma > u) = alpha$]),
  (fn("halfNormalSd(scale)"), [$sigma tilde N^+(0, "scale"^2)$]),
  (fn("halfCauchySd(scale)"), [$sigma tilde C^+(0, "scale")$]),
  (fn("wishartPrec(df, scale)"), [precision matrix of a correlated block]),
  (fn("normalCoef(mean, sd)"), [a coefficient: $gamma$ or a fixed effect]),
)
#v(1mm)
*Where:* #cd("re(..., prior = )") a block, #cd("scaled(x, prior = )") a $gamma$,
#cd("betaFamily(phi = gammaPrec(1, 0.1))") a family, and the fixed effects:
```r
jsm(..., prior = list(
  x1 = list(t = normalCoef(0, 1)),  # one term
  y  = normalCoef(0, 10)))          # all of y
```
*From the data* (scale from an lme4 fit): #cd("wishartPrec(scale = \"data\")"),
#cd("pcSd(u = \"data\")"), #cd("halfNormalSd(scale = \"data\")"), #cd("gammaPrec(rate = \"data\")").

#section("Results")
#entries(w: 47%,
  (fn("summary(m)"), [model, estimates, fit criteria]),
  (fn("estimatesTable(m)"), [every estimate in one table]),
  (fn("fixedEffects(m)"), [$beta$ per response; #fn("coef(m)")]),
  (fn("associations(m)"), [the $gamma$ of each #cd("scaled()")]),
  (fn("varianceComponents(m)"), [random-effect SDs, correlations]),
  (fn("hyperparameters(m)"), [all hyperparameters, readable]),
  (fn("randomEffects(m)"), [per subject (group level)]),
  (fn("fittedValues(m)"), [#cd("type = \"mean\"") or #cd("\"linear\"")]),
  (fn("residuals(m)"), [observed minus fitted mean]),
  (fn("modelFit(m)"), [DIC, WAIC, CPO (#cd("keep = \"criteria\""))]),
  (fn("survivalCurves(m)"), [Kaplan-Meier and the model's curve]),
)

#section("Plots", sub: "HTML widgets if htmlwidgets is installed")
#entries(w: 53%,
  (fn("plot(m, colorBy = \"arm\")"), [data and fit, a panel per response]),
  (fn("plotModel(m)"), [the model as a diagram, with estimates]),
  (fn("plotEstimates(m)"), [forest or density plot]),
  (fn("plotRandomEffects(m)"), [caterpillar or pairs]),
  (fn("plotResiduals(m)"), [against time or fitted]),
  (fn("plotVarianceComponents(m)"), [SDs and correlations]),
)


#section("Good to know")
#items(
  ([*Priors of random effects*], [default to INLA's, which shrink small SDs: try #cd("wishartPrec(scale = \"data\")") or #cd("pcSd(u = \"data\")").]),
  ([*Failed fit*], [#fn("jsm()") returns the model unfitted with a warning; #cd("update(m, fit = TRUE)") tries again.]),
  ([*Repeatable numbers*], [with more than one thread INLA's results vary slightly; #cd("threads = 1").]),
)
]
