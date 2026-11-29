# plot() of predictions (mvremPredictions): base graphics and the widget.

#' @rdname predict.mvremModel
#' @param x The result of `predict()`.
#' @param response Responses to plot (default: all predicted ones), in the order of the model.
#' @param time,group Names of the time and grouping (subject) variables; default:
#'   those of [plot.mvremModel()].
#' @param ids Subjects (levels of `group`) to plot; default: all predicted subjects, and at most
#'   `n` observed ones.
#' @param data If `TRUE` (default), the observed data of the model are drawn in
#'   grey behind the predictions (at most `n` subjects).
#' @param n Maximum number of observed subjects drawn (default: 30, and 300 for
#'   the interactive widget).
#' @param ncol Number of panel columns (default: automatic).
#' @param interactive `NULL` (default): an HTML widget with mouse-over
#'   identification if the htmlwidgets package is installed, else base graphics;
#'   `TRUE` / `FALSE` force one of them (see [htmlPlot()]).
#' @param colorBy,shapeBy Name of a categorical variable of the data or the predictions (2 to 12
#'   levels for colour, 2 to 6 for shape) colouring / shaping the observed and predicted
#'   subjects, as in [plot.mvremModel()]; the widget offers all such variables in dropdowns
#'   whenever there are any, and clicking a level in their legends hides / shows that subset.
#' @export
plot.mvremPredictions <- function(x, response = NULL, time = NULL, group = NULL, data = TRUE, n = NULL,
                                  ids = NULL, ncol = NULL, interactive = NULL, colorBy = NULL,
                                  shapeBy = NULL, ...) {
  interactive <- useInteractive(interactive)
  n <- defaultSubjectCount(n, interactive)
  m <- attr(x, "model")
  eqs <- bothParts(m$forms)
  prep <- plotData(m)
  resp <- intersect(selectResponses(m, response, observed = TRUE), x$response)
  if (!length(resp)) stop("No predictions for the response(s) given.", call. = FALSE)
  time <- plotTimeVariable(eqs, prep, time, timeVariable(m))
  group <- plotGroupVariable(eqs, prep, group)
  checkColumnName(time, "`time`", list(x), what = "the predictions")
  linear <- identical(attr(x, "type"), "linear")
  # observed data: the model's rows without the appended prediction rows; not drawn for
  # predictions of the linear predictor, which is on another scale than the data
  obs <- if (isTRUE(data) && !linear) plotLinesData(m, resp, time, group, n, ids, fitted = FALSE)$panels
  # colorBy / shapeBy: the categorical variables of the data and of the new rows (a new clinic is a level)
  groups <- groupSpec(c(prep, list(x[setdiff(names(x), "response")])), colorBy, shapeBy)

  panels <- lapply(seq_along(resp), function(i) {
    r <- resp[i]
    d <- x[x$response == r, , drop = FALSE]
    gg <- subjectOfRows(d, group, fill = "prediction")
    if (!is.null(ids)) {                      # only these subjects' predictions
      d <- d[gg %in% as.character(ids), , drop = FALSE]
      gg <- gg[gg %in% as.character(ids)]
      if (!nrow(d)) return(NULL)
    }
    subjects <- subjectSeries(unique(gg), gg, TRUE, d[[time]],
                              list(mean = d$mean, lo = d$q0.025, hi = d$q0.975),
                              cv = groupColumns(d, groups))
    o <- if (!is.null(obs)) obs[[i]]
    # (subjects without an observed value of this response have empty series: dropped)
    observed <- if (!is.null(o) && !isTRUE(o$missing)) Filter(function(s) length(s$x) > 0L, o$subjects)
    ylab <- if (linear) paste0("linear predictor of ", eqs[[r]]$lhs) else if (!is.null(o) && !isTRUE(o$missing)) o$ylab else eqs[[r]]$lhs
    list(response = r, title = equationTitle(eqs[[r]]), note = if (length(observed)) o$note,
         xlab = time, ylab = ylab, subjects = subjects, observed = observed,
         xlim = range(c(d[[time]], unlist(lapply(observed, `[[`, "x"))), finite = TRUE),
         ylim = range(c(d$q0.025, d$q0.975, unlist(lapply(observed, `[[`, "y"))), finite = TRUE))
  })
  panels <- Filter(Negate(is.null), panels)
  if (!length(panels)) stop("No predictions for the subject(s) in `ids`.", call. = FALSE)
  panels <- shareXlim(panels)
  ncol <- autoNcol(length(panels), ncol)
  legend <- predictionsLegend(!is.null(obs))
  if (isTRUE(interactive)) return(htmlPredictions(panels, ncol, legend, group, groups))

  colData <- plotColors$base$subjectFaint
  colPred <- plotColors$accent
  withPanels(length(panels), ncol, function(i) {
    pn <- panels[[i]]
    panelFrame(pn)
    for (s in pn$observed) {
      sc <- seriesStyle(s, groups, colData, alpha = predictionFade)
      graphics::lines(s$x, s$y, col = sc$line, lwd = 0.8)
      graphics::points(s$x, s$y, col = sc$points, pch = sc$pch, cex = 0.5 * if (is.null(s$size)) 1 else s$size)
    }
    for (s in pn$subjects) {
      sc <- seriesStyle(s, groups, colPred, alpha = 1)
      graphics::lines(s$x, s$lo, col = sc$line, lwd = 1, lty = 3)
      graphics::lines(s$x, s$hi, col = sc$line, lwd = 1, lty = 3)
      graphics::lines(s$x, s$mean, col = sc$line, lwd = 2)
      graphics::points(s$x, s$mean, col = sc$points, pch = sc$pch, cex = 0.6)
    }
    if (i == 1L) { baseLegend(legend); groupLegends(groups) }
  })
  invisible(x)
}

# Legend of plot.mvremPredictions() in both renderers (see legendEntry()).
predictionsLegend <- function(haveObs) {
  w <- plotColors$widget
  c(if (haveObs) list(legendEntry("obs", "observations (subjects)", w$subject, "", plotColors$base$subjectFaint, 1, 1)),
    list(legendEntry("pred", "predicted mean", plotColors$accent, "", plotColors$accent, 2, 1),
         legendEntry("predInt", "95% interval", w$accentLight, "2 3", plotColors$accent, 1, 3)))
}

# widget of plot.mvremPredictions(): observed lines (grey), predicted mean (solid blue) and
# 95% bounds (dotted light blue, without points) per subject, linked by subject id. The
# prediction lines carry their colours, as the widget's defaults are those of observed /
# fitted lines.
htmlPredictions <- function(panels, ncol, legend, group, groups = NULL) {
  ps <- lapply(panels, function(pn) {
    lines <- list()
    for (s in pn$observed)
      lines[[length(lines) + 1L]] <- c(list(id = s$id, kind = "obs", x = r5(s$x), y = r5(s$y)),
                                       if (!is.null(s$size)) list(size = r5(s$size)),
                                       if (length(s$cv)) list(cv = s$cv, fade = predictionFade))   # colorBy / shapeBy
    for (s in pn$subjects) {
      cv <- if (length(s$cv)) list(cv = s$cv, fade = 1)   # predictions: opaque in their colour
      lines[[length(lines) + 1L]] <- c(list(id = s$id, kind = "predInt", color = plotColors$widget$accentLight, dash = "2 3",
                                            points = FALSE, x = r5(s$x), y = r5(s$lo)), cv)
      lines[[length(lines) + 1L]] <- c(list(id = s$id, kind = "predInt", color = plotColors$widget$accentLight, dash = "2 3",
                                            points = FALSE, x = r5(s$x), y = r5(s$hi)), cv)
      lines[[length(lines) + 1L]] <- c(list(id = s$id, kind = "pred", color = plotColors$accent, width = 2,
                                            x = r5(s$x), y = r5(s$mean)), cv)
    }
    widgetPanel(pn, lines)
  })
  subjectWidget(ps, ncol, legend, group, groups)
}

# Opacity of the coloured observations behind predictions (colorBy): faint, so that the predicted
# mean and bounds (opaque) stand out; used by the widget (`fade`) and the base plot.
predictionFade <- 0.2
