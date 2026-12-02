#' Discrimination of a survival outcome at a fixed horizon
#'
#' @description
#' Harrell's concordance averages a score's ranking ability over the whole of
#' the follow-up, which is not the question a clinician asks. These functions
#' compute the *cumulative / dynamic* time-dependent AUC at a chosen horizon:
#' among the patients who had an event by month 36, what fraction was ranked
#' above the patients who had not. That is the survival analogue of the
#' diagnostic AUC, and it is the number that can be put beside one.
#'
#' @details
#' ## Why the weights
#'
#' An event after the horizon and a censoring before it look alike in the data
#' but not in the estimand: the first is a control at month 36, the second is
#' uninformative. Simply dropping censored patients biases the estimate,
#' because censoring is rarely independent of the score. The standard remedy
#' (Uno et al., *Stat Med* 2007) is inverse probability of censoring
#' weighting: every case is weighted by \eqn{1/\hat G(T_i-)} and every control
#' by \eqn{1/\hat G(t)}, where \eqn{\hat G} is the Kaplan-Meier estimate of
#' the censoring distribution. A patient censored early therefore stands in
#' for the patients like them who were not observed, and drops out of neither
#' group.
#'
#' ## What the number means
#'
#' `auc_time()` reports the weighted Mann-Whitney statistic, with ties counted
#' as one half, on the patients who are cases or controls *at* `at`. It is
#' oriented to be at least 0.5 unless `orient` says otherwise, like the
#' diagnostic AUC, and it falls as the horizon lengthens when the score's
#' separation is concentrated early. Reading it at two or three horizons is
#' more informative than reading one concordance index, because it says *when*
#' the score discriminates.
#'
#' That orientation has a price worth stating: a pure-noise score averages
#' `E[max(A, 1 - A)]` above one half, not 0.5, and can never fall below it.
#' Over 300 noise scores on one cohort the mean was 0.530 and no replicate
#' fell below 0.5, so "the time-dependent AUC was 0.53" is not evidence of
#' anything on its own; read it against the interval, or pass
#' `orient = "high"` and interpret the raw direction. The `evaluation` topic
#' has the same argument for the diagnostic case, and [validate_derived()]
#' explains why cross-validation never orients.
#'
#' ## Comparing two scores
#'
#' `compare_auc_time()` bootstraps the difference between two scores' AUCs,
#' resampling patients rather than cases and controls separately: the
#' case set is defined by the horizon and the weights, so the two groups are
#' not independent samples to be resampled on their own. The interval is the
#' percentile interval of the bootstrap distribution and the p-value is the
#' normal approximation to it, which is the same construction [compare_auc()]
#' uses for the diagnostic case but without a closed-form variance.
#'
#' Under `orient = "auto"` the two scores are oriented once, on the full
#' sample, and those decisions are held fixed across the replicates. Letting
#' each replicate re-decide was the earlier behaviour and it made the interval
#' a mixture of two parameters -- 49% of replicates flipped one of the scores,
#' and the resulting interval (sd 0.054) was narrower than the one for a single
#' fixed contrast (sd 0.075). The difference `delta` is therefore between two
#' fixed orientations, and `reversed_a`/`reversed_b` say what they were.
#'
#' @param score Numeric vector of scores.
#' @param score1,score2 Numeric vectors of two scores to compare, same length.
#' @param time Numeric vector of follow-up times.
#' @param status Event indicator, 0 for censored and 1 for an event.
#' @param at Numeric. The horizon, on the scale of `time`. `auc_time()`
#'   accepts a vector and returns one row per horizon, ordered as given.
#' @param conf_level Confidence level for the interval.
#' @param n_boot Integer. Bootstrap replicates. `0` skips the interval and
#'   leaves it `NA`, which is the right choice when only the point estimate
#'   is wanted.
#' @param seed Integer or `NULL`. Set it for a reproducible bootstrap.
#' @param labels Optional character vector of two labels for the comparison
#'   row.
#' @param orient How to orient the scores: `"auto"` (the default) flips any
#'   score whose AUC is below 0.5, `"high"` treats a larger score as the
#'   higher risk and never flips, `"low"` flips. See the `evaluation` topic.
#'
#' @return
#' `auc_time()` returns a data.frame with one row per element of `at`, and
#' columns `auc`, `se`, `ci_low`, `ci_high`, `at`, `n_case`, `n_control`,
#' `n_used`, `reversed` and `method`. `n_used` is `n_case + n_control`: the
#' patients that actually enter the weighted statistic at that horizon, which
#' excludes those censored before it.
#'
#' `compare_auc_time()` returns a one-row data.frame with `comparison`,
#' `auc_a`, `auc_b`, `delta`, `se`, `ci_low`, `ci_high`, `p.value`, `at`,
#' `n_used`, `n_scored`, `reversed_a`, `reversed_b` and `n_boot`. `n_used`
#' has the same meaning as in `auc_time()` and `n_scored` is how many rows
#' had both scores and a follow-up time, so the two can differ by the
#' patients censored before the horizon.
#'
#' @seealso [plot_roc_time()], [cox_derived()], [plot_km_compare()]
#'
#' @examples
#' set.seed(21)
#' n <- 200
#' x <- stats::rnorm(n)
#' time <- rexp(n, exp(0.9 * x))
#' status <- rbinom(n, 1, 0.8)
#'
#' auc_time(x, time, status, at = 1)
#' auc_time(x, time, status, at = 1, n_boot = 100, seed = 1)
#'
#' compare_auc_time(x, stats::rnorm(n), time, status, at = 1, n_boot = 100,
#'                  seed = 1)
#' @name time_roc
NULL

#' @rdname time_roc
#' @export
auc_time <- function(score, time, status, at, conf_level = 0.95,
                     n_boot = 0L, seed = NULL,
                     orient = c("auto", "high", "low")) {
  if (!requireNamespace("survival", quietly = TRUE)) {
    stop("Package 'survival' is required for a time-dependent AUC.",
         call. = FALSE)
  }
  orient <- match.arg(orient)
  status <- .as_event(status)
  ## `at` is a vector. One horizon is the common case, but a figure that plots
  ## the time-dependent AUC against time asks for several in one call, and
  ## rejecting that would have meant writing the loop in the document rather
  ## than in the function. Each horizon gets its own row.
  at <- as.numeric(at)
  if (!length(at)) {
    stop("`at` must name at least one time point.", call. = FALSE)
  }
  ## A partial-NA `at` used to raise "must name at least one finite time
  ## point", which is untrue when one of them is perfectly finite and sends
  ## the reader looking for the wrong mistake in their call.
  bad_at <- which(!is.finite(at))
  if (length(bad_at)) {
    one <- length(bad_at) == 1L
    stop(sprintf("`at` has %d non-finite value%s (%s %s); supply finite horizons only.",
                 length(bad_at), if (one) "" else "s",
                 if (one) "position" else "positions",
                 paste(bad_at, collapse = ", ")), call. = FALSE)
  }
  rs <- lapply(at, function(a) .td_roc(score, time, status, a, orient))
  bad <- vapply(rs, is.null, logical(1))
  if (any(bad)) {
    stop(sprintf("Too few cases or controls at %s to estimate an AUC.",
                 paste(at[bad], collapse = ", ")), call. = FALSE)
  }
  num <- function(f) vapply(rs, f, numeric(1))
  out <- data.frame(auc = num(function(r) r$auc), se = NA_real_,
                    ci_low = NA_real_, ci_high = NA_real_, at = at,
                    n_case = num(function(r) r$n_case),
                    n_control = num(function(r) r$n_control),
                    n_used = num(function(r) r$n_case + r$n_control),
                    reversed = vapply(rs, function(r) r$reversed, logical(1)),
                    method = "ipcw", row.names = NULL)
  n_boot <- as.integer(n_boot)
  if (n_boot >= 2L) {
    if (!is.null(seed)) set.seed(seed)
    score <- as.numeric(score); time <- as.numeric(time)
    keep <- is.finite(score) & is.finite(time) & !is.na(status)
    score <- score[keep]; time <- time[keep]; status <- status[keep]
    n <- length(score)
    ## The direction is decided once, on the full sample, and then held. A
    ## replicate that re-decided it would estimate the area of a different
    ## parameter whenever the resample disagreed, which is not what an
    ## interval around this point estimate means.
    sgn <- vapply(rs, function(r) if (isTRUE(r$reversed)) -1 else 1, numeric(1))
    s_use <- lapply(seq_along(at), function(j) score * sgn[j])
    ## one matrix, one pass over the resamples, a column per horizon
    vals <- vapply(seq_len(n_boot), function(b) {
      ii <- sample.int(n, n, replace = TRUE)
      vapply(seq_along(at), function(j) {
        z <- .td_roc(s_use[[j]][ii], time[ii], status[ii], at[j],
                     orient = "high")
        if (is.null(z)) NA_real_ else z$auc
      }, numeric(1))
    }, numeric(length(at)))
    ## `vapply` simplifies to a vector when there is one horizon and to a
    ## matrix when there are several; the loop below needs the matrix either
    ## way, with one row per horizon.
    vals <- matrix(vals, nrow = length(at))
    a <- (1 - conf_level) / 2
    for (j in seq_along(at)) {
      vj <- vals[j, ]
      vj <- vj[is.finite(vj)]
      if (length(vj) < 2L) next
      qs <- stats::quantile(vj, probs = c(a, 1 - a), names = FALSE)
      out$se[j] <- stats::sd(vj)
      out$ci_low[j] <- max(0, qs[1L])
      out$ci_high[j] <- min(1, qs[2L])
      out$method[j] <- "ipcw-boot"
    }
  }
  out
}

#' @rdname time_roc
#' @export
compare_auc_time <- function(score1, score2, time, status, at,
                             n_boot = 500L, conf_level = 0.95,
                             seed = NULL, labels = NULL,
                             orient = c("auto", "high", "low")) {
  if (!requireNamespace("survival", quietly = TRUE)) {
    stop("Package 'survival' is required for a time-dependent AUC.",
         call. = FALSE)
  }
  orient <- match.arg(orient)
  if (length(score1) != length(score2) || length(score1) != length(time)) {
    stop("`score1`, `score2` and `time` must have the same length.",
         call. = FALSE)
  }
  status <- .as_event(status)
  s1 <- as.numeric(score1); s2 <- as.numeric(score2)
  time <- as.numeric(time)
  keep <- is.finite(s1) & is.finite(s2) & is.finite(time) & !is.na(status)
  s1 <- s1[keep]; s2 <- s2[keep]; time <- time[keep]; status <- status[keep]

  r1 <- .td_roc(s1, time, status, at, orient)
  r2 <- .td_roc(s2, time, status, at, orient)
  if (is.null(r1) || is.null(r2)) {
    stop(sprintf("Too few cases or controls at %s to compare two AUCs.", at),
         call. = FALSE)
  }
  lab <- if (is.null(labels)) c("score1", "score2") else as.character(labels)
  delta <- r1$auc - r2$auc
  ## `n_used` used to be the number of scored rows, which is not what
  ## `auc_time()` puts in its column of that name: there it counts the
  ## patients that enter the weighted statistic, and patients censored before
  ## the horizon are not among them. Two different quantities under one name
  ## is how a sensitivity analysis ends up weighted by the wrong denominator.
  out <- data.frame(comparison = sprintf("%s vs %s", lab[1L], lab[2L]),
                    auc_a = r1$auc, auc_b = r2$auc, delta = delta,
                    se = NA_real_, ci_low = NA_real_, ci_high = NA_real_,
                    p.value = NA_real_, at = as.numeric(at),
                    n_used = r1$n_case + r1$n_control,
                    n_scored = length(s1),
                    reversed_a = r1$reversed, reversed_b = r2$reversed,
                    n_boot = as.integer(n_boot), row.names = NULL)
  n_boot <- as.integer(n_boot)
  if (n_boot >= 2L) {
    if (!is.null(seed)) set.seed(seed)
    n <- length(s1)
    ## fix each score's direction from the full sample
    s1o <- if (isTRUE(r1$reversed)) -s1 else s1
    s2o <- if (isTRUE(r2$reversed)) -s2 else s2
    vals <- vapply(seq_len(n_boot), function(b) {
      ii <- sample.int(n, n, replace = TRUE)
      a <- .td_roc(s1o[ii], time[ii], status[ii], at, orient = "high")
      bb <- .td_roc(s2o[ii], time[ii], status[ii], at, orient = "high")
      if (is.null(a) || is.null(bb)) NA_real_ else a$auc - bb$auc
    }, numeric(1))
    vals <- vals[is.finite(vals)]
    if (length(vals) >= 2L) {
      a <- (1 - conf_level) / 2
      qs <- stats::quantile(vals, probs = c(a, 1 - a), names = FALSE)
      se <- stats::sd(vals)
      out$se <- se
      ## a difference of two AUCs lives in [-1, 1]; the percentile interval
      ## of a bootstrap inherits that, but the boundary cases are worth
      ## enforcing rather than assuming
      out$ci_low <- max(qs[1L], -1)
      out$ci_high <- min(qs[2L], 1)
      if (is.finite(se) && se > 0) {
        out$p.value <- 2 * stats::pnorm(-abs(delta / se))
      } else if (isTRUE(all.equal(delta, 0))) {
        out$p.value <- 1
      }
    }
  }
  out
}

#' Weighted cumulative/dynamic ROC at one horizon
#'
#' The score is oriented before anything is computed, so that the reported
#' AUC is the discrimination and not the direction: a marker that runs low in
#' the patients who progress separates them just as sharply as one that runs
#' high, and an un-oriented AUC of 0.34 beside a curve below the diagonal
#' would invite the reader to think the marker is worthless rather than
#' reversed. `reversed` says which scores were flipped. `orient = "high"`
#' keeps the score's own direction and `"low"` always flips; the default
#' `"auto"` flips only below 0.5.
#'
#' @param score Numeric vector.
#' @param time Numeric vector of follow-up times.
#' @param status Integer event indicator.
#' @param at The horizon.
#' @param orient How to orient the score; see [auc_time()].
#' @return A list of `curve` (data.frame of `fpr`, `tpr`), `auc`, `reversed`,
#'   `n_case` and `n_control`, or `NULL` when the horizon leaves too few of
#'   either group.
#' @keywords internal
.td_roc <- function(score, time, status, at, orient = c("auto", "high", "low")) {
  orient <- match.arg(orient)
  keep <- is.finite(score) & is.finite(time) & !is.na(status)
  s <- as.numeric(score)[keep]; tt <- as.numeric(time)[keep]
  ev <- as.integer(status)[keep]
  if (length(s) < 10L) return(NULL)

  case <- ev == 1L & tt <= at
  ctl  <- tt > at
  n1 <- sum(case); n0 <- sum(ctl)
  if (n1 < 2L || n0 < 2L) return(NULL)

  g <- .censor_surv(tt, ev)
  g_at <- g(at)
  if (!is.finite(g_at) || g_at <= 0) return(NULL)
  w1 <- 1 / g(tt[case], left = TRUE)
  w0 <- rep(1 / g_at, n0)
  if (any(!is.finite(w1)) || any(!is.finite(w0))) return(NULL)

  W1 <- sum(w1); W0 <- sum(w0)
  if (!is.finite(W1) || !is.finite(W0) || W1 <= 0 || W0 <= 0) return(NULL)

  use <- case | ctl
  wu <- numeric(sum(use))
  wu[case[use]] <- w1
  wu[!case[use]] <- w0
  cu <- case[use]

  ## Everything below is a function of the score's *order*, which is why the
  ## orientation can be decided after the first pass and settled by a second
  ## one without recomputing any weights.
  one_pass <- function(v) {
    ## weighted Mann-Whitney, ties half-counted
    sc <- v[case]; so <- v[ctl]
    oo <- order(so); so <- so[oo]; w0o <- w0[oo]
    cw <- cumsum(w0o)
    cum_at <- function(i) {
      out <- rep(0, length(i))
      ok <- i >= 1L
      if (any(ok)) out[ok] <- cw[pmin(i[ok], length(cw))]
      out
    }
    lower <- cum_at(findInterval(sc, so, left.open = TRUE))
    leq   <- cum_at(findInterval(sc, so))
    auc <- sum(w1 * (lower + 0.5 * (leq - lower))) / (W1 * W0)

    ## the curve, so that the shape can be looked at
    ord <- order(-v[use])
    ss <- v[use][ord]; cs <- cu[ord]; ws <- wu[ord]
    tpr <- cumsum(ws * cs) / W1
    fpr <- cumsum(ws * (!cs)) / W0
    last <- !duplicated(ss, fromLast = TRUE)
    list(auc = auc,
         curve = data.frame(fpr = c(0, fpr[last]), tpr = c(0, tpr[last])))
  }

  r <- one_pass(if (identical(orient, "low")) -s else s)
  reversed <- identical(orient, "low")
  if (identical(orient, "auto") && is.finite(r$auc) && r$auc < 0.5) {
    r <- one_pass(-s)
    reversed <- TRUE
  }
  list(curve = r$curve, auc = r$auc, reversed = reversed,
       n_case = n1, n_control = n0)
}

#' Kaplan-Meier estimate of the censoring distribution
#'
#' Returns a function of time giving \eqn{\hat G}. `left = TRUE` gives the
#' left limit \eqn{\hat G(t-)} — the value just before the largest event time
#' at or below `t` — which is the weight a case needs; `left = FALSE` gives
#' the right-continuous value, which is the weight a control needs.
#'
#' @param time,status Follow-up time and event indicator.
#' @return A function of `at` and `left`.
#' @keywords internal
.censor_surv <- function(time, status) {
  fit <- survival::survfit(survival::Surv(time, 1 - status) ~ 1)
  tt <- as.numeric(fit$time); ss <- as.numeric(fit$surv)
  function(at, left = FALSE) {
    at <- as.numeric(at)
    out <- rep(1, length(at))
    if (!length(tt)) return(out)
    idx <- if (isTRUE(left)) {
      findInterval(at, tt, left.open = TRUE)
    } else {
      findInterval(at, tt)
    }
    ok <- idx >= 1L
    if (any(ok)) out[ok] <- ss[pmin(idx[ok], length(ss))]
    out
  }
}

#' ROC curves at a fixed horizon for a survival outcome
#'
#' @description
#' The prognostic counterpart of [plot_roc()]: cumulative/dynamic ROC curves
#' at one time point, with the time-dependent AUC and its interval in the
#' legend. Putting a composite and the measurements it was built from on the
#' same axes at the same horizon is the only fair way to ask whether the
#' combination ranked patients better than its parts did.
#'
#' @details
#' The curve is drawn on the same weighted case and control sets the AUC is
#' computed from, so the area under the plotted step function and the number
#' in the legend are the same number. With `n_boot = 0` no interval is drawn;
#' the default asks for a percentile bootstrap, which costs
#' `n_boot` re-estimations of the whole curve and is worth it for a figure
#' that will be quoted.
#'
#' @param x A data.frame of candidate scores, or a single numeric vector.
#' @param time Numeric follow-up times, one per row of `x`.
#' @param status Event indicator, 0/1.
#' @param at Numeric horizon, on the scale of `time`.
#' @param candidates Optional character vector naming the columns to draw.
#' @param ci Logical. Put the bootstrap interval in the legend labels.
#' @param n_boot Integer. Bootstrap replicates behind those intervals.
#' @param seed Integer or `NULL`. Set it for reproducible intervals.
#' @param palette Optional character vector of colours, recycled over curves.
#' @param legend Where to put the legend, as in [plot_roc()].
#' @param time_unit Character. Appended to the horizon in the axis and legend
#'   text, e.g. `"months"`.
#' @param theme Optional ggplot2 theme. See [.plot_theme()].
#'
#' @return A `ggplot` object.
#'
#' @seealso [auc_time()], [plot_roc()], [plot_km_compare()]
#'
#' @examples
#' set.seed(22)
#' n <- 220
#' x <- data.frame(a = rnorm(n), b = rnorm(n))
#' lp <- 0.8 * x$a - 0.4 * x$b
#' time <- rexp(n, exp(lp))
#' status <- rbinom(n, 1, 0.8)
#'
#' plot_roc_time(x, time, status, at = 1, n_boot = 0)
#' @export
plot_roc_time <- function(x, time, status, at, candidates = NULL, ci = TRUE,
                          n_boot = 200L, seed = NULL,
                          palette = NULL,
                          legend = c("auto", "inside", "right", "bottom",
                                     "none"),
                          time_unit = "months", theme = NULL) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is required for plotting.", call. = FALSE)
  }
  mat <- .candidate_matrix(x, candidates)
  status <- .as_event(status)
  time <- as.numeric(time)
  if (length(time) != nrow(mat)) {
    stop(sprintf("`time` has length %d but the data has %d rows.",
                 length(time), nrow(mat)), call. = FALSE)
  }

  curves <- list()
  for (nm in names(mat)) {
    r <- .td_roc(as.numeric(mat[[nm]]), time, status, at)
    if (is.null(r)) next
    ## A score that had to be flipped is labelled, for the same reason
    ## [plot_roc()] does it: the figure then compares discrimination and
    ## never quietly compares a marker with its own negative.
    nm_lab <- if (isTRUE(r$reversed)) paste0(nm, ", reversed") else nm
    lab <- nm_lab
    if (isTRUE(ci)) {
      z <- auc_time(as.numeric(mat[[nm]]), time, status, at,
                    n_boot = n_boot, seed = seed)
      if (is.finite(z$ci_low)) {
        lab <- sprintf("%s\ntAUC %.3f (%.3f-%.3f)", nm_lab, z$auc, z$ci_low,
                       z$ci_high)
      } else {
        lab <- sprintf("%s\ntAUC %.3f", nm_lab, z$auc)
      }
    } else {
      lab <- sprintf("%s\ntAUC %.3f", nm_lab, r$auc)
    }
    r$curve$label <- lab
    curves[[nm]] <- r
  }
  if (!length(curves)) {
    stop("No candidate could be evaluated at this horizon.", call. = FALSE)
  }

  dat <- do.call(rbind, lapply(curves, function(z) z$curve))
  dat$label <- factor(dat$label,
                      levels = vapply(curves, function(z) z$curve$label[1L],
                                      character(1)))
  p <- ggplot2::ggplot(dat, ggplot2::aes(x = fpr, y = tpr, colour = label)) +
    ggplot2::geom_abline(intercept = 0, slope = 1, linetype = "dashed",
                         colour = "grey60", linewidth = 0.4) +
    ggplot2::geom_line(linewidth = 0.9, na.rm = TRUE) +
    ggplot2::coord_equal(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
    ggplot2::labs(x = "1 - Specificity", y = "Sensitivity",
                  title = sprintf("Events by %s %s", format(at), time_unit),
                  colour = NULL) +
    .plot_theme(theme) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
                   plot.title = ggplot2::element_text(
                     size = 10, hjust = 0, colour = "grey25"))

  legend <- match.arg(legend)
  if (identical(legend, "auto")) {
    legend <- if (length(curves) <= 3L) "inside" else "right"
  }
  p <- p + switch(
    legend,
    inside = ggplot2::theme(
      legend.position = c(0.985, 0.015),
      legend.justification = c(1, 0),
      legend.background = ggplot2::element_rect(fill = "white",
                                                colour = "grey75",
                                                linewidth = 0.3),
      legend.key.width = grid::unit(1.4, "lines"),
      legend.key.height = grid::unit(1.9, "lines"),
      legend.margin = ggplot2::margin(3, 5, 3, 5)),
    right = ggplot2::theme(legend.position = "right",
                           legend.key.height = grid::unit(1.9, "lines")),
    bottom = ggplot2::theme(legend.position = "bottom",
                            legend.key.height = grid::unit(1.9, "lines")),
    none = ggplot2::theme(legend.position = "none"))

  if (!is.null(palette)) {
    p <- p + ggplot2::scale_colour_manual(
      values = rep(palette, length.out = length(curves)))
  }
  p
}
