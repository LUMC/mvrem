# Small helpers used by every layer: argument checks, row binding, the naming-template fill, lme4 control.

# x, or y when x is NULL (in base R from 4.4; the package supports R >= 4.1).
`%||%` <- function(x, y) if (is.null(x)) y else x

# Argument checks: one non-missing string / number.
isString <- function(x) is.character(x) && length(x) == 1L && !is.na(x)

isNumber <- function(x) is.numeric(x) && length(x) == 1L && !is.na(x)

isFlag <- function(x) is.logical(x) && length(x) == 1L && !is.na(x)

checkFlag <- function(x, arg) {
  if (!isFlag(x)) stop("`", arg, "` must be TRUE or FALSE.", call. = FALSE)
  invisible(x)
}

# `arg` must be one whole number >= min (a count such as `n`, `ncol`, `nsamples`); NULL
# passes when `nullOk`. Returns the integer value invisibly.
checkCount <- function(x, arg, min = 0L, nullOk = FALSE) {
  if (is.null(x) && nullOk) return(invisible(NULL))
  if (!isNumber(x) || x != round(x) || x < min)
    stop("`", arg, "` must be a single whole number >= ", min, ".", call. = FALSE)
  invisible(as.integer(x))
}

# A list whose elements all have non-empty names (an empty list passes); `unique`: no repeats.
isNamedList <- function(x, unique = FALSE) {
  if (!is.list(x)) return(FALSE)
  nms <- names(x)
  if (!length(x)) return(TRUE)
  !is.null(nms) && !any(nms == "") && (!unique || !anyDuplicated(nms))
}

# rbind() of a list of data frames (rows collected in a loop), or `template` (the empty data
# frame with the typed columns) when there are none; row names dropped.
bindRows <- function(rows, template) {
  out <- if (length(rows)) do.call(rbind, rows) else template
  rownames(out) <- NULL
  out
}

# The outcome and longitudinal parts of a two-part list (`forms`, `data`, a model's
# `x$forms` / `x$data`) as one list named by response: outcomes first, then the markers.
# This is the internal (structural) order; results follow modelResponses() instead.
bothParts <- function(z) c(z$out, z$long)

# rbind() of data frames with different columns: the union of the columns in the
# order of their first appearance (those in `last` moved to the end), NA where a
# part lacks a column.
rbindFill <- function(parts, last = NULL) {
  cols <- unique(unlist(lapply(parts, names)))
  cols <- c(setdiff(cols, last), intersect(last, cols))
  do.call(rbind, unname(lapply(parts, function(o) {
    for (cn in setdiff(cols, names(o))) o[[cn]] <- rep_len(NA, nrow(o))   # rep_len: zero-row parts
    o[cols]
  })))
}

firstLine <- function(cond) sub("\n.*", "", conditionMessage(cond))

# lme4 control that switches off lme4's sanity checks of the design (observations vs
# levels / random effects, groups with one level): mvrem uses lme4 (Suggests) only for a rough
# covariance behind a data-scaled prior (lme4BlockFit()), where such designs are legitimate (e.g.
# one row per subject). `singular`: also silence the singular-fit check (handled by the caller).
lme4Control <- function(fun = c("glmer", "lmer"), singular = TRUE) {
  fun <- match.arg(fun)
  args <- list(check.nobs.vs.nlev = "ignore", check.nobs.vs.nRE = "ignore", check.nlev.gtr.1 = "ignore")
  if (singular) args$check.conv.singular <- "ignore"
  do.call(if (fun == "lmer") lme4::lmerControl else lme4::glmerControl, args)
}

# Fill {placeholders} of one template; vector arguments give vector results. A placeholder
# without an argument is kept as written; a value containing "{...}" is not filled again.
fillValue <- function(template, ...) {
  args <- lapply(list(...), as.character)
  n <- max(lengths(args), 1L)
  pieces <- regmatches(template, gregexpr("[{][^{}]*[}]", template), invert = NA)[[1L]]
  keys <- sub("^[{](.*)[}]$", "\\1", pieces)
  filled <- seq_along(pieces) %% 2L == 0L & keys %in% names(args)   # even pieces are the {...}
  cols <- lapply(seq_along(pieces), function(i)
    if (filled[i]) rep_len(args[[keys[i]]], n) else pieces[i])
  res <- rep_len(do.call(paste0, cols), n)
  for (k in unique(keys[filled])) res[is.na(rep_len(args[[k]], n))] <- NA_character_  # as gsub() with NA
  res
}

# TRUE if `e` is a call to one of the functions `fns` (by name; a variable of that name is not a call).
isCallTo <- function(e, fns) is.call(e) && is.name(e[[1L]]) && as.character(e[[1L]]) %in% fns

fillName <- function(template, ...) syntactic(fillValue(template, ...))

syntactic <- function(x) gsub("[^A-Za-z0-9_.]+", ".", x)

# The piece of an INLA column / index NAME for a design column: the naming scheme's
# `intercept` for `(Intercept)`, else the column itself (the DISPLAY label is effectLabel()).
inlaTermName <- function(col, nm) ifelse(col == "(Intercept)", nm$intercept, col)

# `value` must be the name of one column of (some of) the data frames `frames` (`allowNA`: NA
# passes, e.g. `group = NA` = no subject lines; `numeric`: the column must be numeric wherever it
# occurs, B10); `what` names the frames in the message. Returns the name.
checkColumnName <- function(value, arg, frames, what = "the model's data", allowNA = FALSE,
                            numeric = FALSE) {
  if (allowNA && length(value) == 1L && is.na(value)) return(NA_character_)
  if (!isString(value)) stop(arg, " must be the name of one variable.", call. = FALSE)
  has <- vapply(frames, function(df) value %in% names(df), NA)
  if (!any(has))
    stop(arg, " = '", value, "' is not a ", if (identical(what, "the predictions")) "column" else "variable",
         " of ", what, ".", call. = FALSE)
  if (numeric && !all(vapply(frames[has], function(df) is.numeric(df[[value]]), NA)))
    stop(arg, " = '", value, "' must be a numeric variable (it is ",
         paste(unique(vapply(frames[has], function(df) class(df[[value]])[1L], "")), collapse = " / "),
         ").", call. = FALSE)
  value
}
