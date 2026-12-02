#' Screen derived indicators against a survival outcome
#'
#' @description
#' Fits one univariate Cox proportional hazards model per derived indicator
#' and ranks the candidates by the strength of their association with
#' survival. This is the prognostic counterpart of [rank_derived()], which
#' screens against a binary outcome instead.
#'
#' @details
#' ## What is reported for each candidate
#'
#' * `hr`, `hr_low`, `hr_high` — hazard ratio with its 95% Wald confidence
#'   interval. By default (`standardize = TRUE`) the candidate is scaled to
#'   unit standard deviation before fitting, so `hr` reads as *per one
#'   standard deviation increase*. Raw derived indicators live on wildly
#'   different scales (a ratio sits near 1, a product near 10^5), and an
#'   unstandardised hazard ratio is not comparable across candidates.
#'
#' * `c_index` — Harrell's concordance index, the survival analogue of the
#'   AUC. It is computed from the model's linear predictor.
#'
#' * `p.value` — Wald test p-value by default; `p_method = "score"` gives
#'   the score (log-rank) test and `"lr"` the likelihood ratio test. The
#'   three agree closely in large samples and any of them is defensible in
#'   a paper, but pick one up front and say which.
#'
#' * `p.adjust` — Benjamini-Hochberg adjusted over all candidates screened.
#'   Screening thousands of indicators produces small p-values by chance
#'   alone; this is the number to quote.
#'
#' * `gain` — the candidate's `c_index` minus the best `c_index` achieved by
#'   any single original indicator. Same reading as in [rank_derived()]: a
#'   combination that does not beat its own parents is hard to justify.
#'
#' * `n_used`, `n_events`, `coverage` — the sample and event counts the fit
#'   was based on, and the fraction of the cohort that is. As in
#'   [rank_derived()], a candidate built from a partially observed
#'   measurement is fitted on a subset, and the subset is a different
#'   population when the missingness is not random. `coverage` makes that
#'   visible; `derive_candidates(min_coverage = )` removes such candidates
#'   before they are built.
#'
#' ## The top `c_index` is a maximum, not an estimate
#'
#' Every number in this table comes from the same cohort, and the leading row
#' is the best of however many candidates were screened. A maximum of that
#' many estimates is biased upward, and by more than the individual fits are:
#' on the diagnostic side the gap between the screened AUC and what five-fold
#' re-selection delivers is routinely 0.05 to 0.10 on null data, and the
#' prognostic side has the same mechanism. Two consequences:
#'
#' * Do not quote the leading `c_index` as out-of-sample performance, and do
#'   not quote it beside a validated AUC without saying which is which.
#' * [cox_optimism()] answers a *different* question: how much one fitted
#'   model's apparent C shrinks when refitted. It does not price the search.
#'   This package does not yet offer the prognostic equivalent of
#'   [validate_derived()] -- resample the cohort, rerun `cox_derived()` inside
#'   each replicate, and score the winner on the held-out rows yourself. Until
#'   that exists, say in the paper that the screening C is a maximum.
#'
#' ## Sample size
#'
#' Cox models need events, not samples. Candidates are skipped when fewer
#' than `min_events` events are available (`min_obs` governs rows). The
#' usual rule of thumb is ten events per candidate covariate for a *model*;
#' here each candidate is screened alone, so `min_events` is really a
#' stability floor for that single fit. Leave it at 10 unless you have a
#' reason.
#'
#' @param x A `IcareStat` object whose `derived.data` is populated, or the result
#'   of [derive_candidates()] on a data.frame.
#' @param time Numeric vector of follow-up times, same length as `nrow()`
#'   of the derived data.
#' @param status Numeric or logical vector of event indicators, `1` (or
#'   `TRUE`) for an event and `0` (`FALSE`) for censoring.
#' @param original Optional data.frame of original indicators, used to
#'   compute `gain`. Defaults to the raw data carried by `x`.
#' @param standardize Logical. Scale each candidate to unit standard
#'   deviation before fitting, so that `hr` is per one SD.
#' @param p_method Character. `"wald"` (default), `"score"` or `"lr"`.
#' @param min_obs Integer. Candidates with fewer than this many complete
#'   observations are skipped.
#' @param min_events Integer. Candidates with fewer than this many events
#'   are skipped.
#' @param progress Logical. Report progress on the console while fitting.
#'
#' @return A data.frame with one row per derived indicator and columns
#'   `name`, `expr`, `op`, `arity`, `parents`, `hr`, `hr_low`, `hr_high`,
#'   `c_index`, `statistic`, `p.value`, `p.adjust`, `n_used`, `n_events`,
#'   `coverage` and `gain`, sorted by ascending `p.value`.
#'
#' @export
#'
#' @examples
#' set.seed(4)
#' n <- 80
#' x <- data.frame(neu = rlnorm(n, 1), lym = rlnorm(n, 0),
#'                 plt = rlnorm(n, 5))
#' lp <- log(x$neu / x$lym)
#' time <- rexp(n, exp(lp - mean(lp)))
#' status <- rbinom(n, 1, 0.7)
#' r <- cox_derived(derive_candidates(x, ops = "ratio"), time, status, progress = FALSE)
#' head(r[, c("name", "hr", "p.value", "c_index")], 3)
cox_derived <- function(x, time, status, original = NULL,
                        standardize = TRUE, p_method = c("wald", "score", "lr"),
                        min_obs = 30L, min_events = 10L, progress = TRUE) {
  p_method <- match.arg(p_method)
  if (!requireNamespace("survival", quietly = TRUE)) {
    stop("Package 'survival' is required for prognostic screening.",
         call. = FALSE)
  }
  d <- if (methods::is(x, "IcareStat")) x@derived.data else x
  if (ncol(d) == 0L) {
    stop("No derived indicators to screen; run derive_candidates() first.", call. = FALSE)
  }
  if (length(time) != nrow(d) || length(status) != nrow(d)) {
    stop(sprintf("`time`/`status` have length %d/%d but the data has %d rows.",
                 length(time), length(status), nrow(d)), call. = FALSE)
  }
  status <- .as_event(status)
  time <- as.numeric(time)
  if (any(!is.finite(time) | time < 0)) {
    stop("`time` must be finite and non-negative.", call. = FALSE)
  }

  ncand <- ncol(d)
  if (progress && ncand > 500L) {
    message(sprintf(
      "[cox_derived] fitting %s univariate Cox models (~%s).",
      format(ncand, big.mark = ","),
      .human_time(ncand * 0.004)))
  }

  res <- vector("list", ncand)
  tick <- max(1L, ncand %/% 10L)
  for (k in seq_len(ncand)) {
    res[[k]] <- .cox_one(d[[k]], time, status, standardize = standardize,
                         p_method = p_method, min_obs = min_obs,
                         min_events = min_events)
    if (progress && ncand > 500L && k %% tick == 0L) {
      message(sprintf("  %d / %d", k, ncand))
    }
  }
  res <- do.call(rbind, res)
  res$name <- names(d)
  ## How much of the cohort each candidate was actually fitted on. Cox models
  ## drop rows, and a composite whose parents are missing in part of the
  ## cohort is fitted on a different sample from its neighbour in the table.
  res$coverage <- res$n_used / nrow(d)

  ## ---- baseline: best single original indicator --------------------------
  if (is.null(original)) {
    original <- if (methods::is(x, "IcareStat")) {
      if (nrow(x@clean.data) > 0) x@clean.data else x@raw.data
    } else attr(x, "original")
  }
  baseline <- NA_real_
  if (!is.null(original)) {
    onum <- .keep_numeric(original)
    onum <- onum[, .miss_rate(onum) < 1, drop = FALSE]
    if (ncol(onum) > 0) {
      cs <- vapply(onum, function(z) {
        .cox_one(as.numeric(z), time, status, standardize = standardize,
                 p_method = p_method, min_obs = min_obs,
                 min_events = min_events)$c_index
      }, numeric(1))
      baseline <- max(cs, na.rm = TRUE)
      if (!is.finite(baseline)) baseline <- NA_real_
    }
  }
  res$gain <- res$c_index - baseline
  res$p.adjust <- stats::p.adjust(res$p.value, method = "BH")

  res <- .join_book(res, x)
  res[order(res$p.value, -res$c_index), ]
}

#' Fit a single univariate Cox model
#'
#' @param score Numeric vector, the candidate indicator.
#' @param time,status Follow-up time and event indicator.
#' @param standardize Logical. Scale to unit SD first.
#' @param p_method Character. `"wald"`, `"score"` or `"lr"`.
#' @param min_obs,min_events Integer floors on usable rows and events.
#' @return A one-row data.frame, or a row of `NA` when the fit is not
#'   interpretable (too few events, degenerate score, or a failed fit).
#' @keywords internal
.cox_one <- function(score, time, status, standardize = TRUE,
                     p_method = "wald", min_obs = 30L, min_events = 10L) {
  out <- data.frame(hr = NA_real_, hr_low = NA_real_, hr_high = NA_real_,
                    c_index = NA_real_, statistic = NA_real_,
                    p.value = NA_real_, n_used = NA_integer_,
                    n_events = NA_integer_, stringsAsFactors = FALSE)
  s <- as.numeric(score)
  keep <- is.finite(s) & is.finite(time) & !is.na(status)
  if (sum(keep) < min_obs) return(out)
  tt <- time[keep]; ss <- s[keep]; ev <- status[keep]
  if (sum(ev == 1) < min_events) return(out)
  if (stats::sd(ss) == 0 || !is.finite(stats::sd(ss))) return(out)
  if (standardize) ss <- (ss - mean(ss)) / stats::sd(ss)

  dat <- data.frame(time = tt, status = ev, score = ss)
  fit <- suppressWarnings(try(
    survival::coxph(survival::Surv(time, status) ~ score, data = dat,
                    singular.ok = FALSE),
    silent = TRUE))
  if (inherits(fit, "try-error")) return(out)

  sm <- summary(fit)
  cf <- stats::coef(fit)[1]
  se <- sqrt(stats::vcov(fit)[1, 1])
  if (!is.finite(cf) || !is.finite(se) || se <= 0) return(out)

  z <- cf / se
  p <- switch(p_method,
              wald  = 2 * stats::pnorm(-abs(z)),
              score = as.numeric(sm$sctest["pvalue"]),
              lr    = as.numeric(sm$logtest["pvalue"]))
  if (!is.finite(p)) p <- NA_real_
  ci <- exp(cf + c(-1, 1) * stats::qnorm(0.975) * se)

  ci_idx <- try(as.numeric(survival::concordance(fit)$concordance),
                silent = TRUE)
  if (inherits(ci_idx, "try-error") || length(ci_idx) != 1L) ci_idx <- NA_real_

  data.frame(hr = exp(cf), hr_low = ci[1], hr_high = ci[2],
             c_index = ci_idx, statistic = z, p.value = p,
             n_used = sum(keep), n_events = sum(ev == 1),
             stringsAsFactors = FALSE)
}

#' Coerce a two-level outcome to 0 / 1
#'
#' @description
#' Turns whatever a data frame actually holds into the 0/1 coding the rest of
#' the package works in: a logical, a numeric 0/1 (or 0/2, which
#' `survival::Surv()` also reads as an event), a character vector of `"0"` and
#' `"1"`, or a two-level factor.
#'
#' @details
#' ## Which level becomes 1
#'
#' The **second level** of the factor, which is the convention `glm()`,
#' `survfit()` and `table()` already use, so a factor built as
#' `factor(cohort, levels = c("Control", "UTUC"))` needs no further argument
#' and the positive class is the one the analyst chose. For a character
#' vector the levels are sorted, which is what `factor()` would have done
#' anyway.
#'
#' This matters because `as.numeric()` on a factor returns **codes**, not
#' values: `as.numeric(factor(c("Control", "UTUC")))` is `c(1, 2)`, so the
#' control group silently becomes the negative class and rows coded 2 are
#' then rejected as out of range. Accepting the factor here removes an error
#' that is easy to make and hard to see.
#'
#' @param y The outcome vector.
#' @param what Character. Name used in the error messages, so that a failure
#'   points at the argument the caller actually passed.
#'
#' @return An integer vector of 0s and 1s, with `NA` preserved.
#'
#' @keywords internal
.as_binary <- function(y, what = "y") {
  if (is.null(y)) {
    stop(sprintf("`%s` is missing.", what), call. = FALSE)
  }
  if (is.logical(y)) return(as.integer(y))
  if (is.factor(y)) {
    lv <- levels(y)
    if (length(lv) != 2L) {
      stop(sprintf(paste0("`%s` is a factor with %d levels; a two-level ",
                          "outcome is needed."), what, length(lv)),
           call. = FALSE)
    }
    return(as.integer(as.integer(y) == 2L))
  }
  if (is.character(y)) {
    u <- unique(y[!is.na(y)])
    if (length(u) && all(u %in% c("0", "1"))) {
      return(suppressWarnings(as.integer(y)))
    }
    if (length(u) == 2L) return(as.integer(y == sort(u)[2L]))
    stop(sprintf("`%s` must be 0/1, logical, or a two-level factor.", what),
         call. = FALSE)
  }
  z <- as.numeric(y)
  u <- sort(unique(z[!is.na(z)]))
  if (!all(u %in% c(0, 1))) {
    ## Surv() accepts 1/2 coding with 1 = censored and 2 = event (e.g.
    ## survival::lung). Folding 2 into 1 here would turn every row into an
    ## event without a word, so refuse and make the caller recode.
    if (all(u %in% c(1, 2))) {
      stop(sprintf(paste0("`%s` is coded %s. With 1/2 coding the usual ",
                          "convention is 1 = censored, 2 = event; recode it ",
                          "explicitly, e.g. `%s == 2`."),
                   what, paste(u, collapse = "/"), what), call. = FALSE)
    }
    stop(sprintf("`%s` must contain only 0 and 1; found: %s.",
                 what, paste(u, collapse = ", ")), call. = FALSE)
  }
  as.integer(z)
}

#' Coerce an event indicator to 0 / 1
#'
#' @param status Numeric, logical or factor vector.
#' @return Integer vector of 0 and 1, with `NA` where the input was `NA`.
#' @keywords internal
.as_event <- function(status) .as_binary(status, "status")

#' Format a number of seconds as a rough human-readable duration
#'
#' @param secs Numeric, seconds.
#' @return A character scalar such as `"3s"` or `"2 min"`.
#' @keywords internal
.human_time <- function(secs) {
  if (!is.finite(secs)) return("unknown")
  if (secs < 60) return(sprintf("%.0fs", secs))
  if (secs < 3600) return(sprintf("%.0f min", secs / 60))
  sprintf("%.1f h", secs / 3600)
}

#' Univariate C-index via Harrell's concordance
#'
#' Computes Harrell's C for a single score without fitting a model. Used to
#' establish the baseline from the original indicators and to compare
#' candidates on a common footing.
#'
#' @param score Numeric vector.
#' @param time,status Follow-up time and event indicator (0/1).
#' @return A length-one numeric in `[0, 1]`, or `NA` if undefined.
#' @keywords internal
.cindex_pair <- function(score, time, status) {
  keep <- is.finite(score) & is.finite(time) & !is.na(status)
  if (sum(keep) < 3L) return(NA_real_)
  s <- score[keep]; tt <- time[keep]; ev <- status[keep]
  if (sum(ev == 1) < 1L) return(NA_real_)
  if (stats::sd(s) == 0) return(NA_real_)
  fit <- try(
    survival::coxph(survival::Surv(tt, ev) ~ s, singular.ok = FALSE),
    silent = TRUE)
  if (inherits(fit, "try-error")) return(NA_real_)
  tryCatch(as.numeric(survival::concordance(fit)$concordance),
           error = function(e) NA_real_)
}
