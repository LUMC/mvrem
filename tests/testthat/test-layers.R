# The layers of the source (CLAUDE.md, "Layers"): every file in R/ starts with its layer, and a
# definition uses only definitions of its own layer and the layers below. Reads the source files,
# so it runs only from the source tree (devtools::test(), CI).

test_that("the files in R/: each starts with a layer, one name per definition", {
  skip_if(is.null(sourceDir()), "the package source is not available")
  g <- packageGraph()
  expect_false(anyNA(g$layer), info = paste(unique(g$file[is.na(g$layer)]), collapse = ", "))
  expect_false(anyDuplicated(g$name) > 0, info = paste(g$name[duplicated(g$name)], collapse = ", "))
})

test_that("layers: nothing uses a definition of a layer above its own", {
  skip_if(is.null(sourceDir()), "the package source is not available")
  g <- packageGraph()
  uses <- attr(g, "uses")
  file <- setNames(g$file, g$name)
  layer <- setNames(g$layer, g$name)
  up <- character()
  for (n in names(uses)) for (u in uses[[n]]) if (layer[[u]] > layer[[n]])
    up <- c(up, sprintf("%s (%s) uses %s (%s)", n, file[[n]], u, file[[u]]))
  # a false alarm is a local variable named like a definition of the package: rename the variable
  expect_identical(up, character())
})

test_that("layers: the plots and the LaTeX equations do not use each other", {
  skip_if(is.null(sourceDir()), "the package source is not available")
  g <- packageGraph()
  uses <- attr(g, "uses")
  plots <- g$name[grepl("^viz-(plot|htmlPlot)", g$file)]
  latex <- g$name[g$file == "viz-latex.R"]
  expect_identical(intersect(unlist(uses[plots]), latex), character())
  expect_identical(intersect(unlist(uses[latex]), plots), character())
})

test_that("layers: the plots use only the core functions of plotApi", {
  skip_if(is.null(sourceDir()), "the package source is not available")
  g <- packageGraph()
  uses <- attr(g, "uses")
  plots <- g$name[grepl("^viz-(plot|htmlPlot)", g$file)]
  used <- sort(setdiff(unique(unlist(uses[plots])), g$name[g$layer == 6L]))
  # new: add it to plotApi (helper-layers.R) if the plots really need it; gone: remove it there
  expect_identical(list(new = setdiff(used, plotApi), gone = setdiff(plotApi, used)),
                   list(new = character(), gone = character()))
})
