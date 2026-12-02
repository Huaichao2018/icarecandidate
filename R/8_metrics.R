#' More than one number per candidate
#'
#' @description
#' A screen reports an AUC and a p-value. Both are answers to questions that
#' are frequently not the question being asked, and this file supplies the
#' ones that are:
#'
#' - **how many samples was this computed on?** Every screening function
#'   reports `n_used`, `n_case`, `n_control` and `coverage`. A composite whose
#'   parents are missing in one arm is scored on the arm that has them, which
#'   is how a leaderboard can be topped by a measurement that separates
#'   nothing.
#' - **is the composite better than the best single measurement?** Not "is it
#'   better than chance". The p-value a screen attaches to a candidate tests
#'   `AUC = 0.5`; the claim being made is `AUC > AUC of its best parent`, and
#'   those two are different tests. [compare_auc()] runs the second one, with
#'   the paired (DeLong) standard error that accounts for both scores being
#'   computed on the same samples.
#' - **how precise is the estimate?** [auc_ci()] gives a confidence interval
#'   for a single AUC, by the same variance estimator or by stratified
#'   bootstrap.
#'
#' @details
#' ## Why the paired estimator matters
#'
#' Comparing two AUCs by eye, or by whether their separate confidence
#' intervals overlap, is the most common error in this literature. Two scores
#' computed on the same samples are strongly correlated — a composite and its
#' own parent share most of their ranking — and the variance of their
#' *difference* is far smaller than the sum of their variances. The paired
#' estimator is what makes a gain of 0.07 detectable instead of inconclusive.
#'
#' Overlapping confidence intervals is a still weaker test: two intervals can
#' overlap substantially while the difference between the estimates is
#' significant, because the difference has its own, much smaller, standard
#' error.
#'
#' ## Direction is handled explicitly, and the cost is stated
#'
#' An indicator that runs low in the cases separates the groups as sharply as
#' one that runs high. [compare_auc()] therefore orients each score so that
#' its AUC is at least 0.5 before comparing, and reports which scores it had
#' to reverse in the `reversed` columns, so that a comparison of `PDW` with
#' `MPV / PDW` compares discrimination with discrimination rather than
#' confusing a direction with an effect. [auc_ci()], [auc_time()] and
#' [compare_auc_time()] do the same, and every one of them takes
#' `orient = c("auto", "high", "low")` so that the reader who wants the raw
#' direction can have it.
#'
#' The cost of `"auto"` is not zero, and it is worth knowing what it is:
#'
#' - **Single-score AUCs are biased upward.** Under the null -- a score drawn
#'   independently of the outcome -- the reported area is
#'   `E[max(A, 1 - A)]`, not 0.5, and can never fall below 0.5. Over 2000
#'   null cohorts of 120 samples [auc_ci()] averaged 0.543; over 300 pure-noise
#'   scores on one survival cohort [auc_time()] averaged 0.530. "The AUC was
#'   0.53" carries no evidence on its own.
#' - **The interval can only exclude 0.5 from above.** The point estimate is
#'   pinned at 0.5 or higher, so "the lower limit is above 0.5" can happen but
#'   "the upper limit is below 0.5" never can. The two-sided coverage of 0.5
#'   is unchanged -- over those 2000 null cohorts the 95% interval excluded
#'   0.5 in 5.1% of them, against a nominal 5% -- but a reader who uses the
#'   lower limit as a one-sided screen is running it at 5%, not 2.5%. About
#'   half of null cohorts have their score flipped.
#' - **`delta` is a difference of optimised directions.** In
#'   [compare_auc()] and [compare_auc_time()] the difference is between each
#'   score's best direction, not between their signed associations. That is
#'   the right comparison for a composite against its parent; for a protective
#'   marker against a risk marker it reads as "equivalent" when the two are
#'   equally strong in opposite directions. `reversed_a` and `reversed_b` say
#'   which happened.
#'
#' This is the same trade-off [validate_derived()] refuses: there, orienting
#' the held-out rows inflates the estimate by about `E[max(A, 1 - A)]` and
#' turns a cross-validation into a peek at the answer, so that function never
#' does it. Reading a *screening* number and reading a *validated* number are
#' different acts, and the two functions differ because the questions differ,
#' not because one of them is wrong. Pass `orient = "high"` to any of these
#' functions to get the unoriented area, at the price of comparing a marker
#' against 0.5 on whichever side it happens to lie.
#'
#' @name evaluation
#' @keywords internal
NULL

#' DeLong variance components for one or two scores
#'
#' @description
#' The fast DeLong algorithm. For a score the Mann-Whitney AUC equals
#'
#' \deqn{A = \frac{1}{n_1 n_0} \sum_i \sum_j \psi(s_i, s_j)}{%
#' A = mean over cases and controls of psi(s_i, s_j)}
#'
#' and the estimator's variance can be written from two per-sample quantities:
#' the proportion of controls each case beats (`V10`, one value per case) and
#' the proportion of cases each control loses to (`V01`, one value per
#' control). Ties are handled by using midranks, so an ordinal score such as
#' PDW yields the same variance as a continuous one would.
#'
#' @param s List of numeric score vectors, all of the same length, already
#'   subset to rows where every score is finite and the outcome is known.
#' @param y Integer vector of 0/1 outcomes, same length as each element of `s`.
#'
#' @return A list with `auc` (one per score), `v10` and `v01` (matrices, one
#'   column per score) and `n1`, `n0`.
#' @keywords internal
.delong <- function(s, y) {
  n1 <- sum(y == 1L)
  n0 <- sum(y == 0L)
  k <- length(s)
  v10 <- matrix(NA_real_, n1, k)
  v01 <- matrix(NA_real_, n0, k)
  auc <- numeric(k)
  for (j in seq_len(k)) {
    r <- rank(s[[j]])
    r1 <- rank(s[[j]][y == 1L])
    r0 <- rank(s[[j]][y == 0L])
    v10[, j] <- (r[y == 1L] - r1) / n0
    v01[, j] <- 1 - (r[y == 0L] - r0) / n1
    auc[j] <- sum(r[y == 1L]) / (n1 * n0) - (n1 + 1) / (2 * n0)
  }
  list(auc = auc, v10 = v10, v01 = v01, n1 = n1, n0 = n0)
}

#' Orient a score so that its AUC is at least one half
#'
#' `orient = "auto"` decides from the data, `"high"` trusts the caller that a
#' larger score means a case and never flips, and `"low"` flips
#' unconditionally. `"high"` is how a reader who wants the raw area, and not
#' the best of the two directions, gets it.
#'
#' @param s Numeric score.
#' @param y Binary outcome.
#' @param orient One of `"auto"`, `"high"` or `"low"`.
#' @return A list with `score` (possibly negated) and `reversed`.
#' @keywords internal
.orient <- function(s, y, orient = c("auto", "high", "low")) {
  orient <- match.arg(orient)
  if (identical(orient, "low")) return(list(score = -s, reversed = TRUE))
  if (identical(orient, "high")) return(list(score = s, reversed = FALSE))
  keep <- is.finite(s) & y %in% c(0, 1)
  a <- .auc_pair(s[keep], y[keep])
  if (is.finite(a) && a < 0.5) list(score = -s, reversed = TRUE)
  else list(score = s, reversed = FALSE)
}

#' Compare two AUCs computed on the same samples
#'
#' @description
#' Tests whether two candidate scores discriminate a binary outcome
#' differently, using the paired DeLong test. This is the test a derivation
#' screen actually needs: [rank_derived()] attaches a p-value for
#' `AUC = 0.5` to every candidate, but the claim made when a composite is put
#' forward is that it beats the single measurements it was built from, and
#' that claim is a statement about two AUCs estimated on the same rows.
#'
#' @details
#' ## What is compared
#'
#' Both scores are oriented so that each has an AUC of at least 0.5 unless
#' `orient` says otherwise, and the comparison is made on the samples for which
#' **both** are defined — usually fewer than `length(y)`, and reported as
#' `n_used`. That restriction is not
#' incidental: a comparison between a composite defined on 354 samples and a
#' measurement defined on 591 is not a comparison of two scores, it is a
#' comparison of two subsets, and the sample counts in the output are there to
#' make that visible.
#'
#' ## The estimate
#'
#' `delta` is `auc_a - auc_b`, with a confidence interval and a z-test from
#' the DeLong covariance, which accounts for the correlation between the two
#' rankings. `p.value` is two-sided against no difference. If the scores are
#' nested — the composite is a function of the same measurements as the
#' simpler one — the covariance is close to the variance of the simpler score,
#' which is exactly why the paired test is far more sensitive than comparing
#' each to 0.5.
#'
#' @param score1,score2 Numeric vectors of scores, same length as `y`.
#' @param y Binary outcome of 0 and 1.
#' @param labels Optional character vector of two labels for the output.
#' @param conf_level Confidence level for the interval on the difference.
#' @param orient How to orient the two scores: `"auto"` (the default) flips
#'   each one whose AUC is below 0.5, `"high"` takes a larger score to mean a
#'   case and never flips, and `"low"` flips both. See the `evaluation` topic
#'   for what `"auto"` costs. Under `"auto"` the difference is between each
#'   score's better direction: two markers of equal strength pointing opposite
#'   ways give `delta` near zero rather than a large negative one.
#'
#' @return A one-row data.frame with `comparison`, `auc_a`, `auc_b`, `delta`,
#'   `se`, `ci_low`, `ci_high`, `statistic`, `p.value`, `n_used`, `n_case`,
#'   `n_control`, `reversed_a` and `reversed_b`.
#'
#' @seealso [rank_derived()], [auc_ci()]
#'
#' @export
#'
#' @examples
#' set.seed(9)
#' n <- 200
#' parent <- stats::rnorm(n)
#' child  <- parent + stats::rnorm(n, sd = 0.8)
#' y <- as.integer(child + parent > 0)
#'
#' ## the composite beats the parent it was built from ...
#' compare_auc(child, parent, y, labels = c("composite", "parent"))
#'
#' ## ... and a score carrying no extra information does not
#' noise <- stats::rnorm(n)
#' compare_auc(noise, parent, y, labels = c("noise", "parent"))$p.value
compare_auc <- function(score1, score2, y, labels = NULL, conf_level = 0.95,
                        orient = c("auto", "high", "low")) {
  orient <- match.arg(orient)
  if (length(score1) != length(score2) || length(score1) != length(y)) {
    stop("`score1`, `score2` and `y` must have the same length.", call. = FALSE)
  }
  y <- .as_binary(y)
  ok <- y %in% c(0, 1)
  s1 <- as.numeric(score1); s2 <- as.numeric(score2)
  keep <- ok & is.finite(s1) & is.finite(s2)
  yk <- y[keep]; s1 <- s1[keep]; s2 <- s2[keep]

  n1 <- sum(yk == 1L); n0 <- sum(yk == 0L)
  if (n1 < 2L || n0 < 2L) {
    stop(sprintf(paste0("Need at least 2 samples in each outcome group on ",
                        "the rows where both scores are defined; found %d ",
                        "case(s) and %d control(s)."), n1, n0), call. = FALSE)
  }

  o1 <- .orient(s1, yk, orient); o2 <- .orient(s2, yk, orient)
  dz <- .delong(list(o1$score, o2$score), yk)

  v <- (stats::var(dz$v10[, 1]) / n1 + stats::var(dz$v01[, 1]) / n0) +
       (stats::var(dz$v10[, 2]) / n1 + stats::var(dz$v01[, 2]) / n0) -
       2 * (stats::cov(dz$v10[, 1], dz$v10[, 2]) / n1 +
            stats::cov(dz$v01[, 1], dz$v01[, 2]) / n0)
  se <- if (is.finite(v) && v > 0) sqrt(v) else NA_real_
  delta <- dz$auc[1] - dz$auc[2]
  ## two identical scores have a zero difference with zero variance, which is
  ## a p-value of 1 rather than a missing value
  if (!is.finite(se) && isTRUE(all.equal(delta, 0))) se <- 0
  z <- if (is.finite(se)) (if (se > 0) delta / se else 0) else NA_real_
  p <- if (is.finite(z)) 2 * stats::pnorm(-abs(z)) else NA_real_
  half <- if (is.finite(se)) stats::qnorm(1 - (1 - conf_level) / 2) * se else NA_real_

  lab <- if (is.null(labels)) c("score1", "score2") else as.character(labels)
  ## A difference of two AUCs lives in [-1, 1], and so must its interval.
  out <- data.frame(
    comparison = sprintf("%s vs %s", lab[1], lab[2]),
    auc_a = dz$auc[1], auc_b = dz$auc[2], delta = delta,
    se = se, ci_low = pmax(delta - half, -1), ci_high = pmin(delta + half, 1),
    statistic = z, p.value = p,
    n_used = length(yk), n_case = n1, n_control = n0,
    reversed_a = o1$reversed, reversed_b = o2$reversed,
    stringsAsFactors = FALSE
  )
  attr(out, "conf_level") <- conf_level
  attr(out, "labels") <- lab
  out
}

#' Confidence interval for a single AUC
#'
#' @description
#' The precision of one AUC, either from the DeLong standard error — the same
#' estimator [compare_auc()] uses, so the two cannot disagree — or from a
#' stratified bootstrap that resamples cases and controls separately and keeps
#' the group sizes fixed.
#'
#' @details
#' The score is oriented first, so the estimate is a discrimination and never a
#' direction; `reversed` records a flip. The price is in the point estimate,
#' not the interval: under the null the reported area is `E[max(A, 1 - A)]`
#' (0.543 on cohorts of 120), while the interval's two-sided coverage of 0.5
#' stays nominal (5.1% excluded against 5% over 2000 null cohorts) but can
#' only ever exclude from above. Pass `orient = "high"` to keep the score's
#' own direction and get an interval that can sit entirely below 0.5. See the
#' `evaluation` topic.
#'
#' The bootstrap is the more robust choice when the score is heavily tied or
#' the smaller group is small, because it does not rely on the asymptotic
#' normal approximation the closed form uses. It is also slower and, being
#' random, needs a seed to be reproducible.
#'
#' @param score Numeric vector of scores.
#' @param y Binary outcome of 0 and 1.
#' @param conf_level Confidence level.
#' @param method `"delong"` (the default) or `"boot"`.
#' @param n_boot Number of bootstrap replicates, used for `method = "boot"`.
#' @param seed Integer or `NULL`. Set it for a reproducible bootstrap.
#' @param orient One of `"auto"`, `"high"` or `"low"`; see [compare_auc()].
#'
#' @return A one-row data.frame with `auc`, `se`, `ci_low`, `ci_high`,
#'   `method`, `n_used`, `n_case`, `n_control` and `reversed`.
#'
#' @seealso [compare_auc()]
#'
#' @export
#'
#' @examples
#' set.seed(11)
#' s <- c(stats::rnorm(80), stats::rnorm(80, 0.8))
#' y <- rep(c(0L, 1L), each = 80)
#' auc_ci(s, y)
#' auc_ci(s, y, method = "boot", n_boot = 200, seed = 1)
auc_ci <- function(score, y, conf_level = 0.95,
                   method = c("delong", "boot"), n_boot = 2000L,
                   seed = NULL, orient = c("auto", "high", "low")) {
  method <- match.arg(method)
  orient <- match.arg(orient)
  y <- .as_binary(y)
  s <- as.numeric(score)
  if (length(s) != length(y)) {
    stop("`score` and `y` must have the same length.", call. = FALSE)
  }
  keep <- y %in% c(0, 1) & is.finite(s)
  s <- s[keep]; y <- y[keep]
  n1 <- sum(y == 1L); n0 <- sum(y == 0L)
  if (n1 < 2L || n0 < 2L) {
    stop(sprintf("Need at least 2 samples in each outcome group, found %d and %d.",
                 n1, n0), call. = FALSE)
  }
  o <- .orient(s, y, orient)
  a <- .auc_pair(o$score, y)
  aq <- stats::qnorm(1 - (1 - conf_level) / 2)

  if (method == "delong") {
    dz <- .delong(list(o$score), y)
    se <- sqrt(stats::var(dz$v10[, 1]) / n1 + stats::var(dz$v01[, 1]) / n0)
    lo <- a - aq * se; hi <- a + aq * se
  } else {
    n_boot <- as.integer(n_boot)
    if (is.finite(n_boot) && n_boot >= 1L && !is.null(seed)) set.seed(seed)
    idx1 <- which(y == 1L); idx0 <- which(y == 0L)
    vals <- vapply(seq_len(n_boot), function(b) {
      ii <- c(sample(idx1, n1, replace = TRUE), sample(idx0, n0, replace = TRUE))
      .auc_pair(o$score[ii], y[ii])
    }, numeric(1))
    vals <- vals[is.finite(vals)]
    ## the bootstrap distribution is built around the oriented score, so its
    ## endpoints are already on the same side of one half as the estimate
    qs <- stats::quantile(vals, probs = c((1 - conf_level) / 2,
                                          1 - (1 - conf_level) / 2),
                          names = FALSE)
    se <- stats::sd(vals)
    lo <- qs[1]; hi <- qs[2]
  }

  data.frame(auc = a, se = se,
             ci_low = max(lo, 0), ci_high = min(hi, 1),
             method = method, n_used = length(y), n_case = n1, n_control = n0,
             reversed = o$reversed, row.names = NULL)
}
