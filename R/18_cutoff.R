#' Determine an optimal cut point for derived indicators
#'
#' @description
#' Turns a continuous derived indicator into the binary grouping that papers
#' actually report. Two rules are provided: the Youden index for a binary
#' (diagnostic) outcome, and the maximally selected log-rank statistic for a
#' survival (prognostic) outcome.
#'
#' @details
#' ## Why both rules need a permutation p-value
#'
#' A cut point chosen from the data is a *selected* statistic, and the nominal
#' p-value of the test that follows it understates the evidence: you tried many
#' thresholds and kept the best one. Both rules therefore carry two p-values.
#'
#' - `p.value` is the nominal one, computed at the selected cut point as if it
#'   had been specified in advance: Fisher's exact test for
#'   [cutoff_diagnosis()], the log-rank test for [cutoff_survival()].
#' - `p.perm` repeats the whole selection on permuted data and compares the
#'   observed maximum against that null distribution. It is the one to quote
#'   when the cut point came from the same data it is being tested on, which
#'   is the usual situation.
#'
#' The difference is not cosmetic. Under the null hypothesis, with no
#' association between the score and the outcome, the uncorrected diagnostic p
#' rejected at 5% in about a third of simulated cohorts, because the search
#' over roughly a hundred thresholds finds a large Youden index somewhere. The
#' permuted version holds its nominal level. Set `n_perm = 0` to skip the
#' correction, which is only appropriate when the cut point was fixed in
#' advance by a protocol.
#'
#' ## Reading `cutoff` and `direction`
#'
#' `cutoff` is always reported on the original scale of the indicator.
#' `direction` says which side of it carries the risk: `"high"` means
#' values above `cutoff` are positive (or high risk), `"low"` means values
#' below it are. [apply_cutoff()] applies this convention directly.
#'
#' `auc` is reported on the **oriented** scale and is therefore never below
#' 0.5: a marker that runs low in the cases discriminates exactly as well as
#' one that runs high, and `direction` already says which is which. Reporting
#' the raw area instead made a single indicator score 0.84 in [auc_ci()] and
#' 0.16 here, which reads as a contradiction rather than as an orientation.
#'
#' ## Group size floor
#'
#' `min_group_frac` keeps both groups at least a given fraction of the
#' sample. Without it the maximum is often attained at a cut point that
#' splits off two or three patients, which will not replicate.
#'
#' @param x A data.frame (or `IcareStat`) of derived indicators, or a single
#'   numeric vector.
#' @param y Binary outcome: 0/1, logical, or a two-level factor whose second
#'   level is the positive class. Required by [cutoff_diagnosis()].
#' @param time,status Follow-up time and event indicator (0/1). Required by
#'   [cutoff_survival()].
#' @param candidates Optional character vector naming the columns to
#'   process. Defaults to all columns, which is only sensible after the
#'   candidate list has been narrowed down.
#' @param min_group_frac Numeric in `(0, 0.5)`. Smallest admissible group
#'   as a fraction of the sample.
#' @param n_cut Integer number of thresholds to search, or `Inf` (the
#'   default) for all of them. Candidate thresholds are the midpoints between
#'   consecutive distinct values of the indicator, so an indicator with `m`
#'   distinct values offers `m - 1` candidates. The observed search evaluates
#'   them in one pass and costs milliseconds even for `Inf`; it is the
#'   permutation null that pays for grid size, because every replicate
#'   searches the whole grid again (about 14 seconds at 999 permutations on
#'   352 patients with a grid of 100, 38 with `Inf`). A finite `n_cut` thins
#'   the grid to at most `n_cut` evenly spaced thresholds, which can step over
#'   the maximum: on a 352-patient cohort a grid of 40 selected 2.899 where
#'   the maximiser is 2.554. The null is always evaluated on exactly the grid
#'   the observed maximum was found on -- searching a dense grid for the data
#'   and a thin one for the null would make `p.perm` systematically too small,
#'   and the reverse would make it too large -- so thinning affects the cut
#'   point and the p-value together, and a thinned search is not comparable
#'   with an exhaustive one.
#' @param n_perm Integer. Permutations used to correct the maximally
#'   selected statistic. `0` skips the correction and leaves `p.perm` as
#'   `NA`.
#' @param seed Integer or `NULL`. Set for reproducible permutations.
#'
#' @return A data.frame with one row per indicator and columns `name`,
#'   `cutoff`, `direction`, `n_high`, `n_low`, plus either `auc`,
#'   `sensitivity`, `specificity`, `p.value`, `p.perm` (diagnosis) or `hr`,
#'   `hr_low`, `hr_high`, `p.value`, `p.perm` (survival).
#'
#' @name cutoff_derived
#' @export
#'
#' @examples
#' set.seed(5)
#' n <- 120
#' x <- data.frame(a = rlnorm(n), b = rlnorm(n), c = rlnorm(n))
#' y <- as.integer(x$a / x$b > 1)
#' d <- derive_candidates(x, ops = "ratio", verbose = FALSE)
#' cutoff_diagnosis(d, y, candidates = names(d)[1:3], n_perm = 20, seed = 1)
cutoff_diagnosis <- function(x, y, candidates = NULL,
                             min_group_frac = 0.1, n_cut = Inf,
                             n_perm = 100L, seed = NULL) {
  mat <- .candidate_matrix(x, candidates)
  y <- .as_binary(y)
  if (length(y) != nrow(mat)) {
    stop(sprintf("`y` has length %d but the data has %d rows.",
                 length(y), nrow(mat)), call. = FALSE)
  }
  if (!all(y[!is.na(y)] %in% c(0, 1))) {
    stop("`y` must contain only 0 and 1.", call. = FALSE)
  }
  if (!is.null(seed)) set.seed(seed)
  res <- lapply(names(mat), function(nm) {
    .cutoff_youden(mat[[nm]], y, min_group_frac, n_cut, n_perm)
  })
  res <- do.call(rbind, res)
  res$name <- names(mat)
  res <- res[, c("name", setdiff(names(res), "name"))]
  res <- res[order(-res$auc), ]
  ## the per-candidate rows carry whatever row names the internal helper left
  ## behind, and `rbind()` turns those into "g", "g1", "g2" -- which then
  ## prints above every table of cut points
  rownames(res) <- NULL
  res
}

#' @rdname cutoff_derived
#' @export
#'
#' @examples
#' set.seed(6)
#' n <- 120
#' x <- data.frame(a = rlnorm(n), b = rlnorm(n), c = rlnorm(n))
#' lp <- log(x$a / x$b)
#' time <- rexp(n, exp(lp - mean(lp)))
#' status <- rbinom(n, 1, 0.7)
#' d <- derive_candidates(x, ops = "ratio", verbose = FALSE)
#' cutoff_survival(d, time, status, candidates = names(d)[1:3], n_perm = 20)
cutoff_survival <- function(x, time, status, candidates = NULL,
                            min_group_frac = 0.1, n_cut = Inf,
                            n_perm = 100L, seed = NULL) {
  if (!requireNamespace("survival", quietly = TRUE)) {
    stop("Package 'survival' is required for cut point selection.",
         call. = FALSE)
  }
  mat <- .candidate_matrix(x, candidates)
  status <- .as_event(status)
  time <- as.numeric(time)
  if (length(time) != nrow(mat) || length(status) != nrow(mat)) {
    stop(sprintf("`time`/`status` have length %d/%d but the data has %d rows.",
                 length(time), length(status), nrow(mat)), call. = FALSE)
  }
  if (!is.null(seed)) set.seed(seed)
  res <- lapply(names(mat), function(nm) {
    .cutoff_maxstat(mat[[nm]], time, status, min_group_frac, n_cut, n_perm)
  })
  res <- do.call(rbind, res)
  res$name <- names(mat)
  res <- res[, c("name", setdiff(names(res), "name"))]
  res <- res[order(res$p.value), ]
  rownames(res) <- NULL
  res
}

#' Thin a threshold grid to at most `n_cut` evenly spaced points
#'
#' The observed search evaluates every midpoint by default and costs
#' milliseconds; it is the permutation null that pays for grid size, because
#' each replicate searches the whole grid again. Thinning is therefore a speed
#' knob, and it is applied to the observed search and to the null together --
#' see the note in [cutoff_derived()] on why the two must not be mixed.
#'
#' @param th Numeric vector of every midpoint, sorted.
#' @param n_cut Integer number of thresholds to keep, or `Inf` for all.
#' @return A numeric vector of thresholds.
#' @keywords internal
.thin_grid <- function(th, n_cut) {
  if (!is.finite(n_cut)) return(th)
  if (length(n_cut) != 1L || n_cut < 1) {
    stop("`n_cut` must be a single positive number, or `Inf` for every midpoint.",
         call. = FALSE)
  }
  if (length(th) <= n_cut) return(th)
  th[unique(round(seq(1, length(th), length.out = n_cut)))]
}

#' Youden-optimal cut point for one score
#'
#' @param score Numeric vector.
#' @param y Binary outcome, 0/1.
#' @param min_group_frac Numeric. Smallest admissible group fraction.
#' @param n_cut Integer. Number of candidate thresholds, or `Inf` for all of
#'   them.
#' @param n_perm Integer. Permutations for the selection-corrected p-value.
#' @return A one-row data.frame of `cutoff`, `direction`, `n_high`,
#'   `n_low`, `auc`, `sensitivity`, `specificity`, `p.value` and `p.perm`.
#' @keywords internal
.cutoff_youden <- function(score, y, min_group_frac = 0.1, n_cut = Inf,
                           n_perm = 100L) {
  out <- data.frame(cutoff = NA_real_, direction = NA_character_,
                    n_high = NA_integer_, n_low = NA_integer_,
                    auc = NA_real_, sensitivity = NA_real_,
                    specificity = NA_real_, p.value = NA_real_,
                    p.perm = NA_real_, stringsAsFactors = FALSE)
  s <- as.numeric(score)
  keep <- is.finite(s) & !is.na(y) & y %in% c(0, 1)
  if (sum(keep) < 10L) return(out)
  s <- s[keep]; yy <- y[keep]
  n1 <- sum(yy == 1); n0 <- sum(yy == 0)
  if (n1 == 0 || n0 == 0) return(out)
  if (stats::sd(s) == 0) return(out)

  ## evaluate thresholds at the midpoints of distinct sorted values
  auc_all <- .auc_pair(s, yy)
  dir <- if (auc_all >= 0.5) "high" else "low"
  ## orient so that larger score always means "more likely to be 1"
  z <- if (dir == "high") s else -s

  ## The thresholds have to come from the *oriented* score. Taken from the raw
  ## scale they would be compared against `-s` whenever the indicator runs low
  ## in the cases, and no observation would ever clear them, which silently
  ## returned an all-NA row for every such indicator.
  sv <- sort(unique(z))
  if (length(sv) < 3L) return(out)
  th <- .thin_grid((sv[-length(sv)] + sv[-1L]) / 2, n_cut)
  lo <- ceiling(min_group_frac * length(s))
  hi <- floor((1 - min_group_frac) * length(s))
  ng1 <- as.numeric(yy == 1L); ng0 <- as.numeric(yy == 0L)

  ## Every admissible threshold is scored in one pass. `G` holds, for each
  ## threshold, which samples sit above it; the two crossproducts are then the
  ## cell counts of every 2 x 2 table at once, which is what makes the
  ## permutation below affordable.
  G <- outer(z, th, ">")
  ng <- colSums(G)
  ok <- ng >= lo & ng <= hi
  if (!any(ok)) return(out)
  G <- G[, ok, drop = FALSE]
  th <- th[ok]; ng <- ng[ok]
  tp <- as.vector(crossprod(G, ng1))
  fp <- as.vector(crossprod(G, ng0))
  j_all <- tp / n1 - fp / n0
  k <- which.max(j_all)
  best <- list(j = j_all[k], t = th[k], sens = tp[k] / n1,
               spec = 1 - fp[k] / n0, ng = ng[k])

  g <- z > best$t
  p <- try(stats::fisher.test(matrix(c(sum(g & yy == 1), sum(g & yy == 0),
                                       sum(!g & yy == 1), sum(!g & yy == 0)),
                                     nrow = 2))$p.value, silent = TRUE)
  if (inherits(p, "try-error") || !is.finite(p)) p <- NA_real_

  ## The cut point was chosen as the largest of `length(th)` statistics, so the
  ## Fisher p above is the p of a hypothesis that was not the one tested. The
  ## permutation repeats the whole selection -- same score, same grid, same
  ## group-size floor -- against a shuffled outcome. It is the number to quote
  ## whenever the cut came from the data it is being tested on.
  ##
  ## The statistic is the absolute Youden index. `dir` was itself read off the
  ## outcome, so a null that held the orientation fixed would leave that choice
  ## uncorrected and still reject at about twice the nominal rate; |J| is
  ## invariant to it, and taking the absolute value in the null as well puts
  ## the decision inside the procedure being tested.
  p_perm <- NA_real_
  if (n_perm > 0L) {
    stat_obs <- max(abs(j_all))
    jmax <- function(yy2) {
      t2 <- as.vector(crossprod(G, as.numeric(yy2 == 1L))) / n1 -
            as.vector(crossprod(G, as.numeric(yy2 == 0L))) / n0
      max(abs(t2))
    }
    perm <- vapply(seq_len(n_perm), function(b) jmax(sample(yy)), numeric(1))
    p_perm <- (1 + sum(perm >= stat_obs - 1e-12)) / (1 + n_perm)
  }

  data.frame(cutoff = if (dir == "high") best$t else -best$t,
             direction = dir, n_high = best$ng,
             n_low = length(s) - best$ng,
             ## Reported on the oriented scale, the same way auc_ci(),
             ## compare_auc() and rank_derived() report it. A marker that runs
             ## low in the cases discriminates just as well as one that runs
             ## high, and returning 0.16 for PDW here while the rest of the
             ## package returned 0.84 for the same column made the two
             ## results look like a contradiction; `direction` already says
             ## which side is the abnormal one.
             auc = max(auc_all, 1 - auc_all),
             sensitivity = best$sens, specificity = best$spec,
             p.value = p, p.perm = p_perm, stringsAsFactors = FALSE)
}

#' Maximally selected log-rank cut point for one score
#'
#' @param score Numeric vector.
#' @param time,status Follow-up time and event indicator (0/1).
#' @param min_group_frac Numeric. Smallest admissible group fraction.
#' @param n_cut Integer. Number of candidate thresholds, or `Inf` for all of
#'   them.
#' @param n_perm Integer. Permutations for the selection-corrected p-value.
#' @return A one-row data.frame of `cutoff`, `direction`, `n_high`,
#'   `n_low`, `hr`, `hr_low`, `hr_high`, `p.value` and `p.perm`.
#' @keywords internal
.cutoff_maxstat <- function(score, time, status, min_group_frac = 0.1,
                            n_cut = Inf, n_perm = 100L) {
  out <- data.frame(cutoff = NA_real_, direction = NA_character_,
                    n_high = NA_integer_, n_low = NA_integer_,
                    hr = NA_real_, hr_low = NA_real_, hr_high = NA_real_,
                    p.value = NA_real_, p.perm = NA_real_,
                    stringsAsFactors = FALSE)
  s <- as.numeric(score)
  keep <- is.finite(s) & is.finite(time) & !is.na(status)
  if (sum(keep) < 20L) return(out)
  s <- s[keep]; tt <- time[keep]; ev <- status[keep]
  if (sum(ev == 1) < 5L || stats::sd(s) == 0) return(out)

  sv <- sort(unique(s))
  if (length(sv) < 3L) return(out)
  th <- .thin_grid((sv[-length(sv)] + sv[-1L]) / 2, n_cut)
  lo <- max(3L, ceiling(min_group_frac * length(s)))
  hi <- floor((1 - min_group_frac) * length(s))
  if (lo >= hi) return(out)

  obs <- vapply(th, function(t) {
    n <- sum(s > t)
    if (n < lo || n > hi) return(NA_real_)
    .logrank_stat(tt, ev, s > t)
  }, numeric(1))
  keep <- is.finite(obs)
  if (!any(keep)) return(out)
  grid <- th[keep]; obs <- obs[keep]

  k <- which.max(obs)
  if (obs[k] <= 0) return(out)
  cut <- grid[k]
  g_high <- s > cut

  ## orientation: label as "high" whichever group has the worse survival.
  ## The log-rank statistic is symmetric under swapping the two groups, so
  ## the selected cut is unchanged; only the reported HR flips above 1.
  hr_raw <- .hr_two_group(tt, ev, g_high)
  if (is.null(hr_raw)) return(out)
  if (hr_raw$hr < 1) {
    g_high <- !g_high
    hr_raw <- .hr_two_group(tt, ev, g_high)
    if (is.null(hr_raw)) return(out)
    ## internally work on the flipped score so that "larger = higher risk"
    ## holds during the permutation null; the reported cut point stays on the
    ## original scale of the indicator, and `direction` records which side is
    ## the high-risk one
    s_use <- -s
    grid_use <- -grid
    dir <- "low"
  } else {
    s_use <- s
    grid_use <- grid
    dir <- "high"
  }
  stat_obs <- .logrank_stat(tt, ev, g_high)
  if (!is.finite(stat_obs)) return(out)
  p_nom <- stats::pchisq(stat_obs, df = 1, lower.tail = FALSE)

  ## permutation null: repeat the *whole* selection on permuted pairings,
  ## re-using the same oriented score and the same cut point grid
  p_perm <- NA_real_
  if (n_perm > 0L) {
    ## permute survival against the score: shuffle time/status only, keeping
    ## the score column in place, so the pairing is genuinely broken
    perm <- replicate(n_perm, {
      idx <- sample.int(length(tt))
      max(vapply(grid_use, function(t) {
        .logrank_stat(tt[idx], ev[idx], s_use > t)
      }, numeric(1)), na.rm = TRUE)
    })
    perm[!is.finite(perm)] <- -Inf
    p_perm <- (1 + sum(perm >= stat_obs)) / (1 + n_perm)
  }

  data.frame(cutoff = cut, direction = dir,
             n_high = sum(g_high), n_low = sum(!g_high),
             hr = hr_raw$hr, hr_low = hr_raw$low, hr_high = hr_raw$high,
             p.value = p_nom, p.perm = p_perm, stringsAsFactors = FALSE)
}

#' Log-rank chi-square statistic for a two-group split
#'
#' Standard Mantel-Haenszel formulation, matching `survival::survdiff()`.
#'
#' @param time Numeric vector of follow-up times.
#' @param status Integer event indicator, 0/1.
#' @param group Logical, `TRUE` for the group of interest.
#' @return A length-one numeric chi-square statistic, or `NA`.
#' @keywords internal
.logrank_stat <- function(time, status, group) {
  ok <- is.finite(time) & !is.na(status) & !is.na(group)
  tt <- time[ok]; ev <- status[ok]; g <- group[ok]
  n <- length(tt)
  if (n < 4L || sum(ev == 1) < 2L) return(NA_real_)
  if (all(g) || !any(g)) return(NA_real_)

  ## sort by descending time: the first k rows are exactly the risk set of
  ## the k-th row, which turns the risk-set counts into cumulative sums
  ord <- order(tt, decreasing = TRUE)
  ts <- tt[ord]; es <- ev[ord]; gs <- g[ord]
  tie <- cumsum(c(TRUE, ts[-1L] != ts[-n]))       # id of each distinct time
  end <- !duplicated(tie, fromLast = TRUE)        # last row of each tie block

  r_all <- seq_len(n)[end]                        # risk set size per block
  rh_all <- cumsum(as.integer(gs))[end]           # exposed within risk set
  d_all <- as.numeric(rowsum(as.numeric(es), tie, reorder = TRUE))
  dh_all <- as.numeric(rowsum(as.numeric(es & gs), tie, reorder = TRUE))

  k <- d_all > 0 & r_all > 1L
  if (!any(k)) return(NA_real_)
  p_risk <- rh_all[k] / r_all[k]
  O <- sum(dh_all[k])
  E <- sum(d_all[k] * p_risk)
  V <- sum(d_all[k] * p_risk * (1 - p_risk) *
             (r_all[k] - d_all[k]) / (r_all[k] - 1))
  if (!is.finite(V) || V <= 0) return(NA_real_)
  (O - E)^2 / V
}

#' Hazard ratio and confidence interval for a two-group split
#'
#' @param time,status Follow-up time and event indicator (0/1).
#' @param group Logical, `TRUE` for the exposed group.
#' @return A list of `hr`, `low`, `high`, or `NULL` if the fit fails.
#' @keywords internal
.hr_two_group <- function(time, status, group) {
  dat <- data.frame(time = time, status = status,
                    g = as.integer(group))
  fit <- suppressWarnings(
    try(survival::coxph(survival::Surv(time, status) ~ g, data = dat),
        silent = TRUE))
  if (inherits(fit, "try-error")) return(NULL)
  cf <- stats::coef(fit)[1]
  se <- sqrt(stats::vcov(fit)[1, 1])
  if (!is.finite(cf) || !is.finite(se) || se <= 0) return(NULL)
  ci <- exp(cf + c(-1, 1) * stats::qnorm(0.975) * se)
  list(hr = exp(cf), low = ci[1], high = ci[2])
}

#' Coerce the screening input to a numeric data.frame
#'
#' @param x A data.frame, matrix, `IcareStat` object, or numeric vector.
#' @param candidates Optional character vector of column names.
#' @return A data.frame of numeric columns.
#' @keywords internal
.candidate_matrix <- function(x, candidates = NULL) {
  if (is.numeric(x) && is.null(dim(x))) {
    x <- data.frame(score = x)
  }
  if (methods::is(x, "IcareStat")) x <- x@derived.data
  x <- as.data.frame(x, stringsAsFactors = FALSE)
  x <- .keep_numeric(x)
  if (!is.null(candidates)) {
    ## `candidates` names columns of `x`, but the most natural mistake is to
    ## pass the scores themselves. Without this guard the names are compared
    ## against the data and the error message prints the whole vector back,
    ## which is unreadable for anything longer than a toy example.
    if (!is.character(candidates)) {
      stop(paste0("`candidates` must be a character vector of column names.\n",
                  "  Put the scores in `x` (a data.frame, one column per ",
                  "candidate) and name the columns here."), call. = FALSE)
    }
    miss <- setdiff(candidates, names(x))
    if (length(miss)) {
      ## A full "Available:" list is useful up to about a screenful and
      ## unreadable past it: a pool of three thousand composites answers a
      ## typo with 2,500 characters, and the reader has to scroll to find the
      ## one line that says what went wrong. Name the nearest match instead,
      ## and bound the listing.
      near <- vapply(miss, function(m) {
        d <- utils::adist(m, names(x), ignore.case = TRUE)[1L, ]
        names(x)[which.min(d)]
      }, character(1), USE.NAMES = FALSE)
      hint <- if (length(near)) {
        sprintf(" Did you mean %s?",
                paste(sprintf("`%s`", unique(near)), collapse = " or "))
      } else ""
      shown <- utils::head(names(x), 8L)
      more <- if (length(names(x)) > length(shown)) {
        sprintf(" and %d more", length(names(x)) - length(shown))
      } else ""
      stop(sprintf(paste0("Unknown candidate(s): %s.%s\n",
                          "  %d candidates available, beginning with: %s%s."),
                   paste(miss, collapse = ", "), hint, length(names(x)),
                   paste(shown, collapse = ", "), more), call. = FALSE)
    }
    x <- x[, candidates, drop = FALSE]
  }
  if (ncol(x) == 0L) stop("No numeric candidates to process.", call. = FALSE)
  x
}
