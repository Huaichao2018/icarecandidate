#' Internal helpers
#'
#' Utility functions used throughout icarecandidate. These are not part of
#' the public API and may change without notice.
#'
#' @name internal
#' @keywords internal
NULL

#' Select numeric columns from a data frame
#'
#' Keeps only columns that are numeric or integer, dropping factors,
#' characters and logicals.
#'
#' @param x A data.frame.
#' @return A data.frame containing only the numeric columns of `x`.
#' @keywords internal
.keep_numeric <- function(x) {
  ok <- vapply(x, function(z) is.numeric(z) || is.integer(z), logical(1))
  x[, ok, drop = FALSE]
}

#' Drop constant and near-constant columns
#'
#' Columns with fewer than two distinct non-missing values, or with a
#' standard deviation of zero, carry no information and are removed. This is
#' also what stops the combinatorial expansion from producing degenerate
#' indicators.
#'
#' @param x A data.frame of numeric columns.
#' @return A data.frame with constant columns removed.
#' @keywords internal
.drop_constant <- function(x) {
  keep <- vapply(x, function(z) {
    zz <- z[is.finite(z)]
    length(unique(zz)) >= 2 && stats::sd(zz) > 0
  }, logical(1))
  x[, keep, drop = FALSE]
}

#' Percentage of missing values in each column
#'
#' @param x A data.frame.
#' @return A named numeric vector of missing proportions in `[0, 1]`.
#' @keywords internal
.miss_rate <- function(x) {
  vapply(x, function(z) mean(!is.finite(z)), numeric(1))
}

#' Join the provenance ledger onto a screening result
#'
#' Screens are sometimes run on data that carries no ledger at all — a
#' combined score, or a matrix the user assembled by hand. Merging against an
#' empty ledger would silently drop every row, so the join is skipped unless
#' the ledger actually has entries, and `all.y` keeps rows whose name is
#' absent from the ledger.
#'
#' @param res A data.frame with a `name` column.
#' @param x The object the screen was run on.
#' @return `res` with the ledger columns prepended when a ledger exists.
#' @keywords internal
.join_book <- function(res, x) {
  book <- try(derive_book(x), silent = TRUE)
  if (inherits(book, "try-error") || !is.data.frame(book) ||
      nrow(book) == 0L || !"name" %in% names(book)) {
    return(res)
  }
  out <- merge(book, res, by = "name", sort = FALSE, all.y = TRUE)
  ## merge() emits book-order rows first and appends the unmatched ones, but
  ## the caller's row order — screening rank, candidate order, covariate rows
  ## first — is part of the result. Restore it. Every row of `res` survives
  ## the join, so the match is exact.
  out[match(res$name, out$name), , drop = FALSE]
}

#' Abbreviate a variable name for use in derived column names
#'
#' Truncates to `n` characters and strips characters that are unsafe inside
#' an R column name.
#'
#' @param x Character vector of names.
#' @param n Integer. Maximum length of each abbreviation.
#' @return A character vector of abbreviated names.
#' @keywords internal
.abbrev <- function(x, n = 12L) {
  y <- gsub("[^A-Za-z0-9_.]", "", x)
  ifelse(nchar(y) > n, substr(y, 1L, n), y)
}

#' Rank-identity key for one candidate column
#'
#' @description
#' Two candidate columns are redundant for the purpose of ranking-based
#' screening when they order the samples identically, or when one order is the
#' exact reverse of the other. Because AUC depends on the sample ordering
#' only, such pairs share an AUC exactly. This function reduces a column to
#' the canonical key of its ordering: the rank vector, or its reversal,
#' whichever sorts first lexicographically.
#'
#' @param v Numeric vector, possibly containing `NA`.
#' @return A length-one character string.
#' @keywords internal
.rank_key <- function(v) {
  r <- rank(v, ties.method = "min", na.last = "keep")
  a <- paste(r, collapse = ",")
  ## reversing the ranks is already a complete reversal of the ordering, so
  ## no rev() here: applying both would cancel out and recover r
  b <- paste(max(r, na.rm = TRUE) + 1 - r, collapse = ",")
  if (isTRUE(a <= b)) a else b
}

#' Drop candidate columns that are rank-redundant
#'
#' @description
#' Removes columns whose sample ordering duplicates that of an earlier
#' column, keeping the first occurrence. This is what stops a catalogue
#' containing several monotone-equivalent operators from inflating the
#' candidate count without adding information: the extra columns would
#' receive identical AUCs while increasing the multiplicity burden of any
#' correction procedure.
#'
#' @param x A data.frame of candidate columns.
#' @return An integer vector of column indices to keep.
#' @keywords internal
.dedupe_rank <- function(x) {
  n <- ncol(x)
  if (n == 0L) return(integer(0))
  seen <- new.env(parent = emptyenv())
  keep <- integer(n)
  k <- 0L
  for (j in seq_len(n)) {
    key <- .rank_key(x[[j]])
    if (exists(key, envir = seen, inherits = FALSE)) next
    assign(key, TRUE, envir = seen)
    k <- k + 1L
    keep[k] <- j
  }
  keep[seq_len(k)]
}

#' Signed logarithm, defined for negative and zero inputs
#'
#' @description
#' `sign(v) * log1p(abs(v))`. Unlike `log()`, this is defined and strictly
#' increasing over the whole real line, which matters because derived
#' indicators routinely contain negative values. It is a monotone
#' transformation, so it leaves any rank-based metric unchanged while
#' compressing heavy tails.
#'
#' @param v Numeric vector.
#' @return A numeric vector.
#' @keywords internal
.signed_log <- function(v) {
  out <- rep(NA_real_, length(v))
  ok <- is.finite(v)
  out[ok] <- sign(v[ok]) * log1p(abs(v[ok]))
  out
}

#' Signed square root, defined for negative inputs
#'
#' @param v Numeric vector.
#' @return A numeric vector.
#' @keywords internal
.signed_sqrt <- function(v) {
  out <- rep(NA_real_, length(v))
  ok <- is.finite(v)
  out[ok] <- sign(v[ok]) * sqrt(abs(v[ok]))
  out
}

#' Apply a monotone rescaling to a derived indicator
#'
#' @description
#' These transformations never change a univariate AUC, because AUC is a rank
#' statistic. They exist because the intended use is not only screening: the
#' distributional shape of a feature governs how it behaves inside a
#' regularised linear model, a distance-based learner, or a tree. Rescaling is
#' how a screened indicator is made fit for that next stage.
#'
#' Each rescaling is a closed form in the single value it is applied to. None
#' of them estimates a centre, a spread or a rank from the cohort, so a
#' rescaled indicator is the same number for a patient whether or not the rest
#' of the cohort accompanies them, and [apply_derived()] can recompute it for
#' one new sample.
#'
#' 1.0.5 makes the names honest. `"log"` and `"sqrt"` were, and remain for
#' backwards compatibility, the **signed** transforms
#' `sign(v) * log1p(abs(v))` and `sign(v) * sqrt(abs(v))`, defined on the whole
#' real line; they are *not* `log(v)` and `sqrt(v)`. Call them by their real
#' names `"signed_log"` / `"signed_sqrt"`, or ask for the genuine
#' `"plain_log"` / `"plain_sqrt"` (which are `NA` off their domain). The
#' ledger stores the canonical name, so [derive_plan()] and [derive_book()]
#' report exactly what was computed.
#'
#' @param v Numeric vector.
#' @param kind One of `"identity"`, `"signed_log"`, `"signed_sqrt"`,
#'   `"plain_log"`, `"plain_sqrt"`, or the deprecated aliases `"log"` and
#'   `"sqrt"`.
#' @return A numeric vector of the same length.
#' @keywords internal
.apply_transform <- function(v, kind = "identity") {
  v <- as.numeric(v)
  plain_log <- function(z) {
    out <- rep(NA_real_, length(z))
    ok <- is.finite(z) & z > 0
    out[ok] <- log(z[ok])
    out
  }
  plain_sqrt <- function(z) {
    out <- rep(NA_real_, length(z))
    ok <- is.finite(z) & z >= 0
    out[ok] <- sqrt(z[ok])
    out
  }
  switch(
    kind,
    identity    = v,
    signed_log  = .signed_log(v),
    log         = .signed_log(v),
    signed_sqrt = .signed_sqrt(v),
    sqrt        = .signed_sqrt(v),
    plain_log   = plain_log(v),
    plain_sqrt  = plain_sqrt(v),
    stop(sprintf("Unknown transform '%s'.", kind), call. = FALSE)
  )
}

#' Canonicalise the names of the rescalings
#'
#' `"log"` and `"sqrt"` are kept as deprecated aliases for the signed
#' transforms; everything stored in a ledger or a plan uses the canonical
#' name so that a formula term can never describe a different variable from
#' the one that was derived.
#'
#' @param transforms Character vector supplied by the user.
#' @return A character vector of canonical transform names.
#' @keywords internal
.normalize_transforms <- function(transforms) {
  choices <- c("identity", "signed_log", "signed_sqrt", "plain_log",
               "plain_sqrt", "log", "sqrt")
  tr <- match.arg(transforms, choices = choices, several.ok = TRUE)
  alias <- c(log = "signed_log", sqrt = "signed_sqrt")
  out <- vapply(tr, function(z) {
    if (z %in% names(alias)) alias[[z]] else z
  }, character(1))
  unname(out)
}

#' Guard a derived column against near-zero denominators
#'
#' @description
#' 1.0.4 removed the absolute `eps` guard because a fixed threshold changes
#' meaning with the unit of the measurement. It left a hole: a divisor of
#' `1e-14` is not exactly zero, so `a / b` produces a huge but *finite* value
#' that `is.finite()` does not catch, and that value then flattens the
#' standardisation of every well-behaved row. 1.0.5 replaces the absolute
#' threshold with a **relative** one: a value more than `max_ratio` times the
#' column's median absolute value is set to `NA`.
#'
#' The resulting absolute limit is stored in the ledger, so
#' [apply_derived()] applies the same limit to a new sample and a candidate
#' still means the same thing for one patient as it did in the cohort. This is
#' the one place where a single cohort-derived scalar travels with the
#' composite; set `guard = Inf` in [derive_candidates()] to disable it and
#' return to a purely closed form, at the cost of re-admitting those outliers.
#'
#' @param v Numeric vector, one derived column before rescaling.
#' @param max_ratio Numeric. Maximum allowed ratio to the median absolute
#'   value; `Inf` disables the guard.
#' @return A list with `value` (the guarded vector) and `limit` (the absolute
#'   limit that was applied, `Inf` if none).
#' @keywords internal
.guard_value <- function(v, max_ratio = 1e8) {
  if (!is.finite(max_ratio) || max_ratio <= 0) {
    return(list(value = v, limit = Inf))
  }
  fin <- is.finite(v)
  if (!any(fin)) return(list(value = v, limit = Inf))
  sc <- stats::median(abs(v[fin]))
  if (!is.finite(sc) || sc <= 0) return(list(value = v, limit = Inf))
  lim <- max_ratio * sc
  v[fin & abs(v) > lim] <- NA_real_
  list(value = v, limit = lim)
}

#' The theme a figure starts from
#'
#' Every `plot_*()` function takes a `theme` argument so that a set of figures
#' can be given one house style without each call being rewritten. The theme
#' is applied *before* the function's own layout adjustments, so the pieces
#' that are structural rather than decorative — the legend position, the blank
#' minor grid, the stripped-down at-risk panel under a Kaplan-Meier curve —
#' survive whatever theme is supplied.
#'
#' The return value is a ggplot2 theme object, so passing it around costs
#' nothing and no package needs to be imported for it to work: a caller who
#' wants a Prism look passes `ggprism::theme_prism()` and ggplot2 handles the
#' rest.
#'
#' @param theme A ggplot2 theme object, or `NULL` for the default.
#' @param default A ggplot2 theme object used when `theme` is `NULL`.
#' @return A ggplot2 theme object.
#' @keywords internal
.plot_theme <- function(theme = NULL, default = NULL) {
  if (!is.null(theme)) return(theme)
  if (!is.null(default)) return(default)
  ggplot2::theme_bw(base_size = 12)
}
