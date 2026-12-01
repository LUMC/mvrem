# LaTeX building blocks used by the model language (families, priors) and by latexEquation(): escaping,
# symbols, and the annotation of symbols with estimates (annot(), set up by latexEquation.mvremModel()).

# Escapes every LaTeX special character of a raw string (never already-escaped text).
# `mode` is the mode of the enclosing command: "text" for \text{} (factor levels, inline
# items), "math" for \mathrm{} / \mathit{} (names; not \operatorname{}, which GitHub's math rejects), because KaTeX accepts
# \textasciicircum / \textasciitilde / \textbackslash only in text mode and \backslash only in math mode.
escapeLatex <- function(x, mode = c("math", "text")) {
  mode <- match.arg(mode)
  map <- c("_" = "\\_", "&" = "\\&", "%" = "\\%", "$" = "\\$", "#" = "\\#", "{" = "\\{", "}" = "\\}",
           if (mode == "text") c("^" = "\\textasciicircum{}", "~" = "\\textasciitilde{}", "\\" = "\\textbackslash{}")
           else c("^" = "\\hat{}", "~" = "\\tilde{}", "\\" = "\\backslash{}"))
  # Character by character (not nested gsub): the replacements contain { } and \, which a later
  # substitution would escape again.
  vapply(x, function(s) {
    if (is.na(s)) return(s)
    ch <- strsplit(s, "", fixed = TRUE)[[1L]]
    paste(ifelse(ch %in% names(map), map[ch], ch), collapse = "")
  }, "", USE.NAMES = FALSE)
}

# A symbol annotated with the estimate stored under `key` in latexState$est (see
# estimateLookup()): vectorised over sym / key; without an active lookup, or an unknown key,
# the plain symbol; mode "tooltip" wraps it in \htmlData{}, "inline" (credible-band entries
# only) in \underset{}.
annot <- function(sym, key) {
  est <- latexState$est
  if (is.null(est)) return(sym)
  if (length(sym) > 1L) return(unname(mapply(annot, sym, key)))
  if (is.null(e <- est$keys[[key]])) return(sym)
  if (est$mode == "inline") {
    if (is.null(e$mean) || !isCredible(e)) return(sym)
    return(paste0("\\underset{\\substack{", inlineEstimate(e, est$digits), "}}{", sym, "}"))
  }
  paste0("\\htmlData{", htmlDataString(e, est$digits), "}{", sym, "}")
}

# Keys of the lookup, "<kind>|<part>|...": built by annotKey() on both sides, by
# estimateLookup() (producer) and by the symbol builders (consumers). Kinds and parts:
#   fixed|r|col  assoc|out|long  family|r|short  prec|r|g|effect  block|r|g|eff1|eff2..
#   b|r|g|effect  eps|r  resp|r  mean|r  cov|v  nlev|r|g  u|long|out  utau|long|out
#   D|out|long  dist|<name>
# Vectorised over the parts like paste(); a NULL part counts as "" (a standalone
# formula has no response name).
annotKey <- function(kind, ...) {
  parts <- lapply(list(...), function(x) if (is.null(x)) "" else x)
  do.call(paste, c(list(kind), parts, sep = "|"))
}

distKey <- function(name) annotKey("dist", name)

# R expression -> LaTeX; variables get the observation index obs (NULL: none).
exprLatex <- function(e, obs = "i") {
  if (is.name(e)) return(annot(latexName(as.character(e), obs), annotKey("cov", as.character(e))))
  if (!is.call(e)) return(format(e))
  fn <- as.character(e[[1L]])
  a <- as.list(e)[-1L]
  arg <- function(k) exprLatex(a[[k]], obs)
  paren <- function(x) paste0("\\left(", x, "\\right)")
  switch(fn,
    "(" = paren(arg(1L)),
    "I" = arg(1L),
    "+" = if (length(a) == 1L) arg(1L) else paste(arg(1L), "+", arg(2L)),
    "-" = if (length(a) == 1L) paste0("-", arg(1L)) else paste(arg(1L), "-", arg(2L)),
    "*" = , ":" = paste(arg(1L), "\\cdot", arg(2L)),
    "/" = paste0("\\frac{", arg(1L), "}{", arg(2L), "}"),
    "^" = paste0("{", arg(1L), "}^{", arg(2L), "}"),
    "sqrt" = paste0("\\sqrt{", arg(1L), "}"),
    "abs" = paste0("\\left|", arg(1L), "\\right|"),
    "log" = , "exp" = , "sin" = , "cos" = , "tan" = paste0("\\", fn, paren(arg(1L))),
    paste0("\\mathrm{", escapeLatex(fn), "}",
           paren(paste(vapply(seq_along(a), arg, ""), collapse = ", ")))
  )
}

# Variable name: "t" -> t_{i}, "x1" -> x_{1,i}, "age" -> \mathit{age}_{i}.
latexName <- function(name, idx = NULL) {
  if (grepl("^[A-Za-z]$", name)) {
    base <- name
    sub <- idx
  } else if (grepl("^[A-Za-z][0-9]+$", name)) {
    base <- substr(name, 1L, 1L)
    sub <- paste(c(substring(name, 2L), idx), collapse = ",")
  } else {
    base <- paste0("\\mathit{", escapeLatex(name), "}")
    sub <- idx
  }
  if (length(sub)) paste0(base, "_{", sub, "}") else base
}

# A number with `digits` significant digits as text (NA as `na`); every display of an estimate
# goes through it (estimatesTable(), the LaTeX tooltips, numLatex()).
# The annotated normal-distribution symbol (random effects, u fields, Gaussian priors).
normalSymbol <- function() annot("\\mathcal{N}", distKey("normal"))

# Left-hand side of a random-effect block as a one-sided formula (`~ 1 + t`), and the
# block's design columns (effects) on the data df (term labels without data).
blockLhs <- function(blk, p) stats::as.formula(call("~", blk$term[[2L]]), env = environment(p$formula))

latexState <- new.env(parent = emptyenv())

isCredible <- function(e) identical(e$band, credibleBand)

# Lines of a \substack under the symbol: the mean and "(sd)" on two lines ("SD 0.485" /
# "(0.027)" for a random effect); one line per item ("SD t 0.218 (0.0167)") for a covariance matrix.
inlineEstimate <- function(e, digits = 3) {
  sc <- function(x) paste0("\\scriptstyle ", x)
  num <- function(v) numLatex(v, digits)
  lines <- if (length(e$mean) == 1L) {
    c(sc(paste0(if (!is.null(e$item)) paste0("\\text{", escapeLatex(e$item, "text"), "}\\ "), num(e$mean))),
      if (!is.null(e$sd)) sc(paste0("(", num(e$sd), ")")))
  } else {
    vapply(seq_along(e$mean), function(i) sc(paste0("\\text{", escapeLatex(e$item[i], "text"), "}\\ ",
                                                   num(e$mean[i]),
                                                   if (!is.null(e$sd)) paste0("\\,(", num(e$sd[i]), ")"))), "")
  }
  paste(lines, collapse = " \\\\ ")
}

# key=value pairs for \htmlData: values may not contain commas, braces or "="
# (KaTeX splits on them); vectors are joined with ";" (split again by mvrem-tips.js).
htmlDataString <- function(e, digits) {
  txt <- function(v) {
    v <- gsub("[^][A-Za-z0-9 ():.^+*/|'<>-]", " ", v, perl = TRUE)
    trimws(gsub(" +", " ", v))
  }
  num <- function(v) numText(v, digits)
  pairs <- c(par = txt(e$par))
  if (!is.null(e$item)) pairs["item"] <- paste(txt(e$item), collapse = ";")
  for (f in c("mean", "sd", "lo", "hi")) if (!is.null(e[[f]])) pairs[f] <- paste(num(e[[f]]), collapse = ";")
  if (!is.null(e$lo) && !isCredible(e)) pairs["band"] <- txt(e$band)
  if (!is.null(e$note)) pairs["note"] <- txt(e$note)
  paste0(names(pairs), "=", pairs, collapse = ",")
}

numText <- function(v, digits = 3, na = "NA")
  ifelse(is.na(v), na, trimws(formatC(signif(v, digits), digits = digits, format = "g")))

# The band of an entry with a posterior credible interval [lo, hi]; other entries
# (observed / fitted values) have band "range". Only credible intervals are shown
# inline and their band is implied in tooltips.
credibleBand <- "95%"

# Number with `digits` significant digits; 5e-05 -> 5 \cdot 10^{-5}.
numLatex <- function(x, digits = 3) {
  s <- numText(x, digits)
  s <- trimws(s)
  if (grepl("e", s)) {
    parts <- strsplit(s, "e", fixed = TRUE)[[1L]]
    s <- paste0(if (parts[1L] != "1") paste0(parts[1L], " \\cdot "), "10^{",
                as.integer(parts[2L]), "}")
  }
  s
}
