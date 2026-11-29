# Survival curves of survival outcomes (E31): the Kaplan-Meier estimate of the observed data
# and the model's marginal survival function, as a data frame (survivalCurves()) and as the
# panel of a survival response in plot() (survivalPanel(); both renderers).

# The panel of survival response r in plot(): Kaplan-Meier step curves (per level of the
# colour variable `colorBy` when it is a variable of the survival data), the censored times as
# open circles on them (one series per subject: linked to the subject's lines in the other
# panels), and with a fit the model curves and band. Drawn by drawSurvivalPanel() / htmlSurvival().
survivalPanel <- function(x, r, groups, group, haveFit) {
  p <- bothParts(x$forms)[[r]]
  df <- plotData(x)[[r]]
  colorBy <- groups$color
  if (!is.null(colorBy) && is.null(df[[colorBy]])) colorBy <- NULL
  sd <- survivalData(x, r, colorBy, group)
  cur <- if (haveFit) tryCatch(survivalCurves(x, r, colorBy), error = function(e) {
    warning("No model survival curve for '", r, "': ", conditionMessage(e), call. = FALSE)
    NULL
  })
  if (is.null(cur)) cur <- do.call(rbind, lapply(levels(sd$level), function(l) {
    k <- sd$level == l
    data.frame(response = r, level = l, curve = "km", kaplanMeier(sd$time[k], sd$event[k]),
               stringsAsFactors = FALSE)
  }))
  cv <- groupColumns(df, groups)
  # censored subjects: the open circle at the Kaplan-Meier value of its level just after its time
  cens <- which(sd$event == 0)
  ids <- ifelse(is.na(sd$id), paste0("row ", seq_len(nrow(sd))), sd$id)
  censored <- lapply(cens, function(i) {
    km <- cur[cur$curve == "km" & cur$level == as.character(sd$level[i]), ]
    list(id = ids[i], x = sd$time[i], y = km$surv[match(sd$time[i], km$time)],
         cv = if (length(cv)) lapply(cv, function(v) v[i]))
  })
  list(response = r, missing = FALSE, survival = TRUE, title = equationTitle(p),
       xlab = p$lhs, ylab = "survival probability", xlim = c(0, max(sd$time, na.rm = TRUE)),
       ylim = c(0, 1), curves = cur, by = colorBy, censored = censored,
       note = if (haveFit && any(cur$curve == "model"))
         survivalNote(attr(cur, "band"), attr(cur, "nsamples")))
}

# Colour of the curves of level `l` (base graphics): the colour of the level of `by`, black
# for the Kaplan-Meier curve without it, the accent for the model.
survivalColor <- function(groups, by, l, curve) {
  if (!is.null(by)) return(colorOf(l, groups, plotColors$base$mean))
  if (curve == "km") plotColors$base$mean else plotColors$accent
}

# Legend entries of the survival panels (both renderers).
survivalLegend <- function(haveModel, band) {
  c(list(legendEntry("km", "Kaplan-Meier", plotColors$widget$mean, "", plotColors$base$mean, 2, 1),
         legendEntry("censored", "censored", plotColors$widget$mean, "", plotColors$base$mean, 1, 0, pch = 1)),
    if (haveModel) list(legendEntry("surv", "model survival", plotColors$accent, "6 3", plotColors$accent, 2, 2)),
    if (haveModel && band) list(legendEntry("survInt", "95% band", plotColors$widget$accentLight, "2 3",
                                            plotColors$accent, 1, 3)))
}

# The survival legend entries of the panels of plotLinesData() (none without a survival panel).
survivalEntries <- function(d) {
  sv <- Filter(function(pn) isTRUE(pn$survival), d$panels)
  if (!length(sv)) return(list())
  cur <- do.call(rbind, lapply(sv, `[[`, "curves"))
  survivalLegend(any(cur$curve == "model"), any(is.finite(cur$lower[cur$curve == "model"])))
}

# Base graphics: the survival panel `pn` of survivalPanel(), with its own legend (bottom left).
drawSurvivalPanel <- function(pn, groups) {
  panelFrame(pn)
  cur <- pn$curves
  for (l in unique(cur$level)) {
    km <- cur[cur$curve == "km" & cur$level == l, ]
    st <- kmSteps(km$time, km$surv, pn$xlim[2L])
    graphics::lines(st$x, st$y, col = survivalColor(groups, pn$by, l, "km"), lwd = 2)
    md <- cur[cur$curve == "model" & cur$level == l, ]
    if (nrow(md)) {
      col <- survivalColor(groups, pn$by, l, "model")
      graphics::lines(md$time, md$surv, col = col, lwd = 2, lty = 2)
      if (any(is.finite(md$lower))) {
        graphics::lines(md$time, md$lower, col = col, lwd = 1, lty = 3)
        graphics::lines(md$time, md$upper, col = col, lwd = 1, lty = 3)
      }
    }
  }
  for (s in pn$censored) {
    l <- if (is.null(pn$by)) "all" else s$cv[[pn$by]]
    graphics::points(s$x, s$y, pch = 1, cex = 0.7, col = survivalColor(groups, pn$by, l, "km"))
  }
  e <- survivalLegend(any(cur$curve == "model"), any(is.finite(cur$lower[cur$curve == "model"])))
  graphics::legend("bottomleft", bty = "n", cex = 0.75, seg.len = 1.5,
                   legend = vapply(e, `[[`, "", "label"), col = vapply(e, `[[`, "", "col"),
                   lwd = vapply(e, `[[`, 0, "lwd"), lty = vapply(e, `[[`, 0, "lty"),
                   pch = vapply(e, `[[`, 0, "pch"))
}

# Widget: the survival panel `pn` as a widget panel: the curves are hoverable elements (`id`)
# carrying the level of `by` (`cv`: coloured and hidden with it by the colour dropdown), the
# censored times open circles linked to their subjects.
htmlSurvival <- function(pn) {
  cur <- pn$curves
  curves <- list()
  for (l in unique(cur$level)) {
    lab <- if (is.null(pn$by)) "" else paste0(", ", pn$by, " = ", l)
    cv <- if (!is.null(pn$by)) list(cv = stats::setNames(list(l), pn$by), fade = 1)
    km <- cur[cur$curve == "km" & cur$level == l, ]
    st <- kmSteps(km$time, km$surv, pn$xlim[2L])
    curves[[length(curves) + 1L]] <- c(list(id = paste0("Kaplan-Meier", lab), kind = "km",
                                            label = paste0("Kaplan-Meier", lab), color = plotColors$widget$mean,
                                            dash = "", width = 2, x = r5(st$x), y = r5(st$y)), cv)
    md <- cur[cur$curve == "model" & cur$level == l, ]
    if (nrow(md)) {
      curves[[length(curves) + 1L]] <- c(list(id = paste0("model", lab), kind = "surv",
                                              label = paste0("model survival", lab), color = plotColors$accent,
                                              dash = "6 3", width = 2, x = r5(md$time), y = r5(md$surv)), cv)
      if (any(is.finite(md$lower)))
        for (b in c("lower", "upper"))
          curves[[length(curves) + 1L]] <- c(list(id = paste0("model ", b, " 95%", lab), kind = "survInt",
                                                  label = paste0("model survival, ", b, " 95% bound", lab),
                                                  color = plotColors$widget$accentLight, dash = "2 3", width = 1.3,
                                                  x = r5(md$time), y = r5(md[[b]])), cv)
    }
  }
  lines <- lapply(pn$censored, function(s)
    c(list(id = s$id, kind = "censored", x = r5(s$x), y = r5(s$y), color = plotColors$widget$mean,
           hollow = TRUE), if (length(s$cv)) list(cv = s$cv, tint = TRUE)))
  widgetPanel(pn, lines, curves, connect = FALSE)
}
