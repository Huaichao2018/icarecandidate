#' The combinations `derive_candidates()` will expand
#'
#' Enumerates every combination of `arity` indicators. There is no
#' restriction: the return value is a function of the number of indicators
#' alone.
#'
#' @param mat Data.frame of numeric indicators.
#' @param arity Integer, 2 or 3.
#' @return A matrix of column indices, `arity` rows.
#' @keywords internal
.select_combos <- function(mat, arity) {
  utils::combn(ncol(mat), arity)
}
