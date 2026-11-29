# predict(method = "sample"): predictions for new rows from joint posterior draws
# of a fit, without a new INLA run (see ?predict.mvremModel).

# Error unless the fit keeps INLA's integration points (`config = TRUE`).
needConfig <- function(x) {
  if (!hasConfig(x))
    stop("`method = \"sample\"` needs a fit that keeps INLA's configurations. ",
         "Fit the model with `jsm(..., keep = \"samples\")` (or `m <- update(m, keep = \"samples\")`), ",
         "or use `method = \"refit\"`.", call. = FALSE)
  invisible(x)
}

# TRUE if the fit keeps INLA's integration points (`config = TRUE`): predict(method =
# "auto") then samples.
hasConfig <- function(x) !is.null(x$fit$misc$configs)

# Error of a model `method = "sample"` cannot handle (class `mvremSampleUnsupported`):
# predict(method = "auto") falls back to the refit.
sampleUnsupported <- function(...)
  stop(structure(class = c("mvremSampleUnsupported", "error", "condition"),
                 list(message = paste0(...), call = NULL)))

# Joint posterior draws of a fit with config = TRUE: an integration point per draw,
# chosen with probability proportional to its posterior density (as
# INLA::inla.posterior.sample()), then the latent field from INLA's Gaussian
# approximation at that point (improved mean, precision Q; linear constraints
# applied by conditioning). Returns list(latent = matrix (latent x draws, without
# the linear predictor), hyper = matrix (hyperparameters on the user scale, named as
# summary.hyperpar x draws), rows = function(tag) -> rows of `latent`).
posteriorDraws <- function(fit, n) {
  cs <- fit$misc$configs
  ct <- cs$contents
  # in INLA's compact mode (.preopt) the configurations exclude the linear predictor;
  # otherwise it is the first part of the field: it is sampled and not used
  if (isTRUE(cs$.preopt)) {
    keep <- !ct$tag %in% c("APredictor", "Predictor")
    # re-based so that the first kept component starts at row 1 of config$mean / Q
    ct <- list(tag = ct$tag[keep], start = ct$start[keep] - ct$start[keep][1L] + 1L, length = ct$length[keep])
  }
  nx <- length(cs$config[[1L]]$mean)
  hyperNames <- rownames(fit$summary.hyperpar)
  ld <- vapply(cs$config, function(cf) cf$log.posterior, 0)
  idx <- sample.int(length(ld), n, replace = TRUE, prob = exp(ld - max(ld)))
  latent <- matrix(NA_real_, nx, n)
  hyper <- matrix(NA_real_, length(hyperNames), n, dimnames = list(hyperNames, NULL))
  constr <- cs$constr
  for (k in sort(unique(idx))) {
    cols <- which(idx == k)
    cf <- cs$config[[k]]
    Q <- symmetricPrecision(cf$Q)
    ch <- Matrix::Cholesky(Q, LDL = FALSE, perm = TRUE)   # P Q P' = L L'
    z <- matrix(stats::rnorm(nx * length(cols)), nx)
    # x = P' L^-T z ~ N(0, Q^-1)
    x <- as.matrix(Matrix::solve(ch, Matrix::solve(ch, z, system = "Lt"), system = "Pt"))
    if (!is.null(constr) && length(constr$e)) {
      # condition the draw on A x = e: x - Q^-1 A' (A Q^-1 A')^-1 (A x - e), as inla.posterior.sample()
      A <- matrix(constr$A, ncol = nx)
      QiAt <- as.matrix(Matrix::solve(ch, t(A), system = "A"))
      x <- x - QiAt %*% solve(A %*% QiAt, A %*% x - constr$e)
    }
    mu <- if (!is.null(cf$improved.mean)) cf$improved.mean else cf$mean
    latent[, cols] <- x + mu
    if (length(hyperNames)) {
      th <- vapply(seq_along(hyperNames), function(j) fit$misc$from.theta[[j]](cf$theta[[j]]), 0)
      hyper[, cols] <- th
    }
  }
  rows <- function(tag) {
    i <- match(tag, ct$tag)
    if (is.na(i)) stop("Internal: no latent component '", tag, "' in the fit.", call. = FALSE)
    seq.int(ct$start[i], length.out = ct$length[i])
  }
  list(latent = latent, hyper = hyper, rows = rows)
}

# INLA stores one triangle of the symmetric precision matrix of a configuration
# (a full matrix is taken as symmetric).
symmetricPrecision <- function(Q) {
  S <- Matrix::summary(Q)
  uplo <- if (all(S$i >= S$j)) "L" else "U"
  Matrix::forceSymmetric(Q, uplo = uplo)
}

# Inverse link of a family (INLA's link functions; links with parameters are not
# supported).
inverseLink <- function(fam) {
  link <- fam$link
  if (is.null(link) || identical(link, "default")) {
    links <- familyLinks(fam$family)
    link <- if (length(links) > 1L) links[2L] else "identity"
  }
  f <- tryCatch(getExportedValue("INLA", paste0("inla.link.inv", link)), error = function(e) NULL)
  if (is.null(f) || link %in% c("robit", "sn", "gevit", "cgevit", "quantile", "pquantile", "powerlogit",
                                 "logitoffset", "sslogit", "loga"))
    sampleUnsupported("`method = \"sample\"` does not support the link '", link, "'; use `method = \"refit\"`.")
  function(eta) { out <- f(as.vector(eta)); dim(out) <- dim(eta); out }
}

# Summaries of draws (rows = predictions, columns = draws), as the INLA tables.
drawSummary <- function(s) {
  q <- t(apply(s, 1L, stats::quantile, probs = c(0.025, 0.5, 0.975), names = FALSE))
  mode <- apply(s, 1L, function(v) {
    if (!all(is.finite(v)) || stats::sd(v) == 0) return(v[1L])
    d <- stats::density(v)
    d$x[which.max(d$y)]
  })
  data.frame(mean = rowMeans(s), sd = apply(s, 1L, stats::sd), q0.025 = q[, 1L], q0.5 = q[, 2L],
             q0.975 = q[, 3L], mode = mode)
}

# The sampler of linear predictors from the posterior draws `dr` (posteriorDraws()) of the fit
# of `object`: `etaRows(r, st)` = the linear predictor of response r at the rows `st` of a
# stack of `inlNew` (the model rebuilt with new rows, or `object$inla` itself) x draws;
# `hyperRow(name, what)` = the draws of a hyperparameter (INLA's name). Used by
# predictSampled() and survivalCurves().
etaSampler <- function(object, inlNew, dr, nsamples) {
  inlOld <- object$inla
  hyperRow <- function(name, what) {
    if (!name %in% rownames(dr$hyper))
      sampleUnsupported("`method = \"sample\"`: the fit has no estimated ", what, " ('", name, "'); ",
                        "use `method = \"refit\"`.")
    dr$hyper[name, ]
  }

  # random effects of a block at the labels of the rebuilt model (rows) x draws:
  # labels of the fit -> their sampled values; new labels (new groups) -> draws from
  # N(0, Q^-1) with the sampled hyperparameters, one per group level and draw
  known <- latentHyperRows(inlOld)        # INLA's hyperparameter row names, from the model (D1)
  blockCache <- new.env(parent = emptyenv())
  blockDraws <- function(r, i) {
    key <- paste(r, i)
    if (!is.null(blockCache[[key]])) return(blockCache[[key]])
    b <- inlNew$random[[r]][[i]]
    field <- b$index[1L]
    valsNew <- inlNew$levels[[b$levels]]
    valsOld <- inlOld$levels[[inlOld$random[[r]][[i]]$levels]]
    k <- length(b$effects)
    B <- matrix(NA_real_, length(valsNew), nsamples)
    pos <- match(valsNew, valsOld)
    have <- !is.na(pos)
    B[have, ] <- dr$latent[dr$rows(field)[pos[have]], , drop = FALSE]
    if (any(!have)) {
      # a correlated block's field holds k * nlev values, effect-major (all levels of effect 1,
      # then effect 2, ...; randomTerms()): position i = level (i - 1) %% nlev + 1 of effect
      # (i - 1) %/% nlev + 1
      nlev <- length(valsNew) %/% k
      miss <- which(!have)
      lev <- sort(unique((miss - 1L) %% nlev + 1L))   # new group levels (positions)
      hr <- blockHyperRows(known, r, i)
      prec <- hr[hr$short == "prec", , drop = FALSE]
      if (k == 1L) {
        tau <- hyperRow(prec$.inla, "precision")
        B[lev, ] <- matrix(stats::rnorm(length(lev) * nsamples), length(lev)) *
          rep(1 / sqrt(tau), each = length(lev))
      } else {
        if (k > 5L)
          sampleUnsupported("`method = \"sample\"` does not support correlated blocks of more than five ",
                            "effects; use `method = \"refit\"`.")
        tau <- vapply(seq_len(k), function(e) hyperRow(prec$.inla[e], "precision"), numeric(nsamples))
        rho <- list()
        for (j in which(hr$short == "rho")) {
          e1 <- match(hr$effect[j], b$effects); e2 <- match(hr$effect2[j], b$effects)
          rho[[paste(e1, e2)]] <- hyperRow(hr$.inla[j], "correlation")
        }
        z <- array(stats::rnorm(length(lev) * k * nsamples), c(length(lev), k, nsamples))
        for (s in seq_len(nsamples)) {
          R <- diag(k)
          for (e1 in seq_len(k - 1L)) for (e2 in (e1 + 1L):k)
            R[e1, e2] <- R[e2, e1] <- rho[[paste(e1, e2)]][s]
          sdv <- 1 / sqrt(tau[s, ])
          U <- chol(R * outer(sdv, sdv))           # t(U) %*% U = covariance
          v <- z[, , s, drop = FALSE]
          dim(v) <- c(length(lev), k)
          b1 <- v %*% U                            # rows: levels, columns: effects
          for (e in seq_len(k)) B[(e - 1L) * nlev + lev, s] <- b1[, e]
        }
      }
    }
    blockCache[[key]] <- B
    B
  }

  # linear predictor (rows of `st` x draws) of response r at stack rows `st`
  etaRows <- function(r, st) {
    n <- nrow(st)
    eta <- matrix(0, n, nsamples)
    for (col in names(inlNew$fixed[[r]]$columns)) {
      if (!col %in% names(inlOld$fixed[[r]]$columns))
        stop("Internal: fixed-effect column '", col, "' is not in the fit.", call. = FALSE)
      eta <- eta + outer(st[[col]], dr$latent[dr$rows(col), ])
    }
    for (i in seq_along(inlNew$random[[r]])) {
      b <- inlNew$random[[r]][[i]]
      B <- blockDraws(r, i)
      vals <- inlNew$levels[[b$levels]]
      for (e in seq_along(b$index)) {
        w <- if (is.na(b$weight[e])) 1 else st[[b$weight[e]]]
        eta <- eta + w * B[match(st[[b$index[e]]], vals), , drop = FALSE]
      }
    }
    for (sc in Filter(function(s) s$out == r, inlNew$scaled)) {
      z <- inlNew$zero[[paste0(sc$long, "_", r)]]
      zst <- inlNew$stacks[[sc$long]][[r]]
      # rows of other levels of a `by` variable (T54) have no index: no contribution
      used <- !is.na(st[[sc$index]])
      if (!any(used)) next
      zrows <- zst[match(st[[sc$index]][used], zst[[z$index]]), , drop = FALSE]
      gamma <- hyperRow(paste0("Beta for ", sc$index), "association")
      # `scaled(x):z` (T54): the copy is weighted by z
      w <- if (is.null(sc$weight)) 1 else st[[sc$weight]][used]
      eta[used, ] <- eta[used, , drop = FALSE] + w * etaRows(sc$long, zrows) * rep(gamma, each = sum(used))
    }
    eta
  }

  list(etaRows = etaRows, hyperRow = hyperRow)
}

# The state of the random number generator (NULL if none yet) and its restoration: callers
# with a `seed` argument save it, set the seed and restore it on exit.
saveSeed <- function() {
  if (exists(".Random.seed", envir = globalenv(), inherits = FALSE))
    get(".Random.seed", envir = globalenv(), inherits = FALSE)
}
restoreSeed <- function(old) {
  if (is.null(old)) {
    if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) rm(".Random.seed", envir = globalenv())
  } else assign(".Random.seed", old, envir = globalenv())
}

# Predictions by sampling: `inlNew` is buildInlaFormula() of the data with the new
# rows appended (the last rows of each predicted response's observation stack).
predictSampled <- function(object, inlNew, newdata, response, type, nsamples, seed) {
  requireInla()
  # E38: the sampler evaluates one level of links (outcome <- marker), not the chain through a
  # latent equation; "auto" falls back to refitting
  if (length(latentParts(object$forms)))
    sampleUnsupported("`method = \"sample\"` does not support models with latent equations yet; ",
                      "use `method = \"refit\"`.")
  if (!requireNamespace("Matrix", quietly = TRUE))
    stop("`method = \"sample\"` needs the Matrix package.", call. = FALSE)
  if (!is.null(seed)) {
    old <- saveSeed()
    on.exit(restoreSeed(old), add = TRUE)
    set.seed(seed)
  }
  eqs <- bothParts(object$forms)
  links <- lapply(stats::setNames(response, response), function(r)
    if (type == "mean") inverseLink(eqs[[r]]$family))   # checked before sampling
  dr <- posteriorDraws(object$fit, nsamples)
  etaRows <- etaSampler(object, inlNew, dr, nsamples)$etaRows

  lapply(stats::setNames(response, response), function(r) {
    st <- inlNew$stacks[[r]]$main
    n <- nrow(newdata[[r]])
    st <- st[seq.int(nrow(st) - n + 1L, nrow(st)), , drop = FALSE]
    eta <- etaRows(r, st)
    if (type == "mean") eta <- links[[r]](eta)
    drawSummary(eta)
  })
}
