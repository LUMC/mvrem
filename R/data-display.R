# The data the displays read: the prepared data plus the user's categorical columns that no formula uses
# (colorBy / shapeBy candidates), and the subject of each row.

maxColorLevels <- 12L

# Display-only columns (E30): per response, the categorical columns (factor, character, logical)
# of the user's data with 2 to maxColorLevels distinct values that the prepared data lacks (no
# formula uses them, e.g. the device behind a weight), row-aligned with the prepared data `dat`
# (rows matched by `.key`). Only the plots use them (colorBy / shapeBy, plotData()); INLA never
# sees them. Same structure as `dat`: list(out, long) of data frames (zero columns when none).
displayColumns <- function(forms, dat, data = NULL) {
  part <- function(p) {
    raw <- resolveData(forms, p, data)
    argName <- attr(raw, "argName")
    stats::setNames(lapply(names(forms[[p]]), function(r) {
      df <- addKey(plainDataFrame(raw[[r]]), argName)
      keep <- names(df)[vapply(df, function(v) {
        (is.factor(v) || is.character(v) || is.logical(v)) &&
          length(unique(v[!is.na(v)])) %in% 2:maxColorLevels
      }, NA)]
      keep <- setdiff(keep, c(names(dat[[p]][[r]]), keyColumn))
      df[match(dat[[p]][[r]][[keyColumn]], df[[keyColumn]]), keep, drop = FALSE]
    }), names(forms[[p]]))
  }
  list(out = part("out"), long = part("long"))
}

# The data of a model as the plots see it: the prepared data of each response with the
# display-only columns of the model (`x$display`, displayColumns()) added. Those are row-aligned
# with the prepared data; rows beyond them (the new rows of a prediction model) get NA.
plotData <- function(x) {
  prep <- bothParts(x$data)
  disp <- bothParts(x$display)
  for (r in intersect(names(prep), names(disp))) {
    df <- prep[[r]]; dd <- disp[[r]]
    for (v in setdiff(names(dd), names(df))) {
      val <- dd[[v]][seq_len(nrow(df))]          # NA beyond the rows of the fit
      if (is.factor(dd[[v]])) val <- factor(as.character(val), levels = levels(dd[[v]]))
      df[[v]] <- val
    }
    prep[[r]] <- df
  }
  prep
}

# The variables a subject plot can be coloured (or shaped) by: categorical columns of the
# model's data with 2 to `maxLevels` distinct values over all responses (so not the subject
# id), in the order of appearance; `.key` excluded.
groupCandidates <- function(prep, maxLevels = maxColorLevels) {
  cand <- unique(unlist(lapply(prep, function(df)
    names(df)[vapply(df, function(v) is.factor(v) || is.character(v) || is.logical(v), NA)])))
  cand <- setdiff(cand, keyColumn)
  ok <- vapply(cand, function(v) {
    n <- length(groupLevelsOf(prep, v))
    n >= 2L && n <= maxLevels
  }, NA)
  cand[ok]
}

# The levels of variable `v` over all data frames: factor levels in their order, else sorted.
groupLevelsOf <- function(prep, v) {
  vals <- lapply(prep, `[[`, v)
  vals <- Filter(Negate(is.null), vals)
  levs <- unique(unlist(lapply(vals, function(x) if (is.factor(x)) levels(droplevels(x)) else character())))
  other <- sort(unique(unlist(lapply(vals, function(x) if (!is.factor(x)) as.character(x)))))
  setdiff(unique(c(levs, other)), NA_character_)
}

# The subject of each row of `df` (as character); all rows one pseudo-subject `fill` without
# a grouping variable.
subjectOfRows <- function(df, group, fill = "all") {
  if (is.na(group) || is.null(df[[group]])) rep(fill, nrow(df)) else as.character(df[[group]])
}
