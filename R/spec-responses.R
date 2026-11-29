# The order of the responses (the order the formulae were passed, Q3) and selections in it.

#' @rdname mvremModel
#' @export
modelResponses <- function(x, ...) {
  forms <- if (inherits(x, "mvremModel")) x$forms else x
  if (!is.null(forms$order)) return(forms$order)
  # model objects made before the order was stored: outcomes, then longitudinal
  c(names(forms$out), names(forms$long))
}

# The responses `r` in the order of the model (a selection does not reorder).
orderResponses <- function(x, r) {
  all <- modelResponses(x)
  all[all %in% r]
}

# The responses selected by a `response` argument (NULL = all), checked, in the order of
# the model (the order in which the formulae were passed), whatever the order given.
# `observed = TRUE`: only responses with data (a latent equation, E38, has none): NULL selects
# the observed responses, a latent one named explicitly is an error.
selectResponses <- function(x, response, observed = FALSE) {
  allResp <- modelResponses(x)
  latent <- names(latentParts(if (inherits(x, "mvremModel")) x$forms else x))
  if (observed) allResp <- setdiff(allResp, latent)
  if (is.null(response)) return(allResp)
  if (observed && any(response %in% latent))
    stop("'", intersect(response, latent)[1L], "' is a latent equation: it has no observations.",
         call. = FALSE)
  bad <- setdiff(response, allResp)
  if (length(bad))
    stop("Unknown response(s): ", paste(bad, collapse = ", "), ". Responses of the model: ",
         paste(allResp, collapse = ", "), ".", call. = FALSE)
  orderResponses(x, response)
}

# The rows of a result table grouped by response in the order of the model (stable: the
# order within a response is kept; rows of no response last).
orderByResponse <- function(x, df, col = "response", first = NULL, then = NULL) {
  if (!NROW(df)) return(df)
  out <- df[responseOrder(x, df, col, first, then), , drop = FALSE]
  rownames(out) <- NULL
  out
}

# The permutation behind orderByResponse(): a stable sort by `first` (a key sorted before the
# response, e.g. residual rows last), the response in the model's order (unknown responses last)
# and `then` (a key within a response).
responseOrder <- function(x, df, col = "response", first = NULL, then = NULL) {
  keys <- list(first, match(df[[col]], modelResponses(x)), then, seq_len(nrow(df)))
  do.call(order, c(Filter(Negate(is.null), keys), list(na.last = TRUE)))
}
