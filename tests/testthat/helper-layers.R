# Fixtures of test-layers.R: the package's source as a graph of top-level definitions.
#
#   layerOrder        the layers, bottom to top, = the prefixes of the files in R/
#   sourceDir()       R/ of the source tree (NULL when the tests run without it, e.g. installed)
#   packageGraph()    data frame `name`, `file`, `layer` (0 = util ... 6 = viz) of every top-level
#                     definition, and attribute `uses`: per name, the package objects its value refers
#                     to (all.names() of the body and the argument defaults, so also functions passed
#                     by name and constants)
#   plotApi           the functions of layers util ... res that the plots (viz-plot*, viz-htmlPlot) use

layerOrder <- c("util", "spec", "data", "build", "fit", "res", "viz")

sourceDir <- function() {
  d <- test_path("..", "..", "R")
  # an installed package also has an R/ directory, without the .R sources (covr, R CMD check)
  if (length(list.files(d, "[.]R$"))) d else NULL
}

packageGraph <- function(dir = sourceDir()) {
  defs <- list(); uses <- list()
  for (f in list.files(dir, "[.]R$", full.names = TRUE)) {
    for (e in parse(f, keep.source = FALSE)) {
      if (!(is.call(e) && as.character(e[[1]]) %in% c("<-", "=") && is.name(e[[2]]))) next
      n <- as.character(e[[2]])
      defs[[length(defs) + 1]] <- data.frame(name = n, file = basename(f))
      v <- e[[3]]
      # all.names() skips the default values of a function's arguments: add them
      defaults <- if (is.call(v) && identical(v[[1]], as.name("function"))) lapply(as.list(v[[2]]), all.names)
      uses[[n]] <- unique(c(all.names(v), unlist(defaults)))
    }
  }
  g <- do.call(rbind, defs)
  g$layer <- match(sub("-.*", "", g$file), layerOrder) - 1L
  attr(g, "uses") <- lapply(uses, intersect, g$name)
  g
}

# A new entry is a decision: the plots would need it from the core if they became a package of
# their own (see CLAUDE.md, "Layers").
plotApi <- c("%||%", "associations", "bindRows", "bothParts", "checkColumnName", "checkCount", "checkTimeColumn",
             "effectLabel", "estimateRows", "estimateTypes", "groupCandidates", "groupLevelsOf", "isString",
             "kmRows", "kmSteps", "latentParts", "linkLabel", "maxColorLevels", "modelEffectLabel",
             "namingScheme", "needFit", "observationRows", "observedMean", "plotData", "randomEffects", "reGroups",
             "residualResponses", "scaledTargets", "selectResponses", "stackRows", "subjectOfRows",
             "survivalCurves", "survivalData", "survivalNote", "timeCandidates", "timeVariable",
             "varianceComponents", "varianceComponentsOrNull")
