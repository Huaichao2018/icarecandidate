#' A global permutation test for a derivation screen
#'
#' @description
#' Asks the question a per-candidate p-value cannot: *is the best AUC in
#' this whole search space larger than what a label-permuted cohort would
#' produce from the same search?* The statistic is
#' `max_j max(A_j, 1 - A_j)` over every derived candidate, and its null
#' distribution is built by permuting `y` and re-taking that maximum. This
#' prices the search itself, so it controls the family-wise error of the
#' screen rather than the false discovery rate of its individual rows.
#'
#' @details
#' ## Why this is a different number from `p.adjust`
#'
#' `rank_derived()` reports a DeLong p-value for each candidate and a BH
#' adjusted version. Both answer "is *this prespecified score* associated
#' with the outcome?". A screen of a thousand correlated candidates then
#' names the largest of them, and that winner is a maximum, not a
#' prespecified score. On 300 pure-noise cohorts the winner's BH p-value
#' was below 0.05 in 4.3% (FDR behaves as advertised) while its Wald
#' interval excluded 0.5 in **96.3%** of cohorts. A selection-corrected
#' p-value has to come from the joint distribution of the maximum, which is
#' what the permutation does.
#'
#' Because `rank_derived()` orients every score before ranking, the
#' permutation statistic is oriented too, so the null and the observed
#' statistic are computed under exactly the same selection rule. The
#' separate issue that oriented AUCs cannot fall below 0.5 is a property of
#' the point estimate, not of this test; see the `evaluation` topic.
#'
#' ## What is permuted, and what is fixed
#'
#' The candidate matrix is fixed (it is a function of `x` alone), and the
#' labels are permuted as a vector. Each candidate is scored on the rows
#' where it is finite, so the missingness pattern is held fixed; under a
#' null in which missingness itself carries outcome information this test
#' can be conservative or liberal, which is another reason to set
#' `min_coverage` in [derive_candidates()] and to check
#' `coverage_case` / `coverage_control` in [rank_derived()].
#'
#' `p.value` is `(1 + #{null >= observed}) / (n_perm + 1)`, so with
#' `n_perm = 499` the smallest attainable value is 0.002. Raise `n_perm`
#' for a manuscript; the cost is linear in `n_perm` and in the number of
#' candidate columns. Set `seed` for a reproducible number.
#'
#' ## Not a validated estimate
#'
#' A small p-value says the search found *something*; it says nothing about
#' how large the effect is. Quote [validate_derived()]'s nested AUC as the
#' estimate, and this p-value as the evidence against the global null.
#'
#' @param x The result of [derive_candidates()], a `IcareStat` object with
#'   derived data, or any data.frame of candidate scores.
#' @param y Binary outcome, values 0 or 1, the same length as `nrow(x)`.
#' @param n_perm Integer. Number of label permutations. Defaults to `499L`.
#' @param candidates Optional character vector of column names to include.
#'   Defaults to every column of `x`.
#' @param seed Integer or `NULL`. Set it for a reproducible p-value.
#' @param min_group Integer. Minimum case and control count for a candidate
#'   to enter the maximum in any one permutation.
#'
#' @return An object of class `icare_perm`, a list with `statistic` (the
#'   observed maximum oriented AUC), `p.value`, `winner`, `null` (the
#'   permutation maxima), `n_perm`, `n_candidates`, `n_used` and `seed`.
#'
#' @seealso [rank_derived()] for the per-candidate table,
#'   [validate_derived()] for a cross-validated estimate of the winner.
#'
#' @export
#'
#' @examples
#' set.seed(9)
#' n <- 80
#' x <- data.frame(a = rnorm(n), b = rnorm(n), c = rnorm(n))
#' y <- rbinom(n, 1, 0.5)
#' d <- derive_candidates(x, ops = "scale_free", verbose = FALSE)
#' p <- perm_test_derived(d, y, n_perm = 49L, seed = 1)
#' p$p.value
perm_test_derived <- function(x, y, n_perm = 499L, candidates = NULL,
                              seed = NULL, min_group = 10L) {
  d <- if (methods::is(x, "IcareStat")) x@derived.data else as.data.frame(x)
  if (ncol(d) == 0L) {
    stop("No derived indicators to test; run derive_candidates() first.",
         call. = FALSE)
  }
  y <- .as_binary(y)
  if (length(y) != nrow(d)) {
    stop(sprintf("`y` has length %d but the data has %d rows.",
                 length(y), nrow(d)), call. = FALSE)
  }
  ok_y <- y %in% c(0, 1)
  if (sum(ok_y) < 4L) {
    stop("Need at least four observations with a 0/1 outcome.", call. = FALSE)
  }
  n_perm <- as.integer(n_perm)
  min_group <- max(2L, as.integer(min_group))
  if (is.na(n_perm) || n_perm < 1L) {
    stop("`n_perm` must be a positive integer.", call. = FALSE)
  }

  if (is.null(candidates)) candidates <- names(d)
  miss <- setdiff(candidates, names(d))
  if (length(miss)) {
    stop(sprintf("Candidate(s) not found: %s.",
                 paste(sprintf("'%s'", miss), collapse = ", ")),
         call. = FALSE)
  }
  d <- d[, candidates, drop = FALSE]

  ## Midranks of each candidate over the rows usable for that candidate,
  ## with unusable rows set to zero. The AUC is then a cross-product with a
  ## 0/1 label vector, so all `n_perm` permutations cost one matrix product
  ## each instead of `n_perm * n_candidates` separate rank computations.
  n <- nrow(d)
  m <- ncol(d)
  R <- matrix(0, nrow = n, ncol = m)
  F <- matrix(0, nrow = n, ncol = m)
  for (j in seq_len(m)) {
    s <- as.numeric(d[[j]])
    keep <- is.finite(s) & ok_y
    F[keep, j] <- 1
    if (any(keep)) {
      R[keep, j] <- rank(s[keep], ties.method = "average")
    }
  }
  n_fin <- colSums(F)
  keep_col <- n_fin >= 2L * min_group
  if (!any(keep_col)) {
    stop("No candidate has enough usable rows in both outcome groups.",
         call. = FALSE)
  }
  R <- R[, keep_col, drop = FALSE]
  F <- F[, keep_col, drop = FALSE]
  n_fin <- n_fin[keep_col]
  cnames <- candidates[keep_col]
  m <- ncol(R)

  max_auc <- function(yp) {
    n1 <- as.numeric(crossprod(F, yp))
    n0 <- n_fin - n1
    s1 <- as.numeric(crossprod(R, yp))
    A <- (s1 - n1 * (n1 + 1) / 2) / (n1 * n0)
    A[n1 < min_group | n0 < min_group] <- NA_real_
    Ao <- pmax(A, 1 - A)
    if (all(is.na(Ao))) return(NA_real_)
    max(Ao, na.rm = TRUE)
  }

  obs_vec <- function(yp) {
    n1 <- as.numeric(crossprod(F, yp))
    n0 <- n_fin - n1
    s1 <- as.numeric(crossprod(R, yp))
    A <- (s1 - n1 * (n1 + 1) / 2) / (n1 * n0)
    A[n1 < min_group | n0 < min_group] <- NA_real_
    pmax(A, 1 - A)
  }

  y01 <- as.numeric(ok_y & y == 1L)
  obs <- obs_vec(y01)
  stat <- max(obs, na.rm = TRUE)
  winner <- cnames[which.max(obs)]

  if (!is.null(seed)) set.seed(seed)
  null <- numeric(n_perm)
  pool <- which(ok_y)
  for (b in seq_len(n_perm)) {
    yp <- numeric(n)
    yp[pool] <- sample(y01[pool])
    null[b] <- max_auc(yp)
  }
  usable <- null[is.finite(null)]
  if (!length(usable)) {
    stop("No permutation produced a usable maximum; lower `min_group`.",
         call. = FALSE)
  }
  p <- (1 + sum(usable >= stat - 1e-12)) / (length(usable) + 1)

  out <- list(statistic = stat, p.value = p, winner = winner,
              null = null, n_perm = length(usable),
              n_requested = n_perm, n_candidates = m,
              n_used = sum(ok_y), seed = seed, min_group = min_group)
  class(out) <- "icare_perm"
  out
}

#' Print a global permutation test
#'
#' @param x An object of class `icare_perm` from [perm_test_derived()].
#' @param digits Integer. Decimals shown for the observed statistic.
#' @param ... Ignored.
#' @return `x`, invisibly.
#' @export
print.icare_perm <- function(x, digits = 3L, ...) {
  cat(sprintf("Permutation test of the whole derivation screen (%d candidates, %d permutations)\n",
              x$n_candidates, x$n_perm))
  cat(sprintf("Observed max oriented AUC: %.3f  (%s)\n",
              x$statistic, x$winner))
  cat(sprintf("Global p.value: %.4f  (seed = %s)\n",
              x$p.value, if (is.null(x$seed)) "NULL" else as.character(x$seed)))
  cat(paste0("This p-value prices the search; it is not an estimate of the ",
             "winner's AUC. Use validate_derived() for that.\n"))
  invisible(x)
}
