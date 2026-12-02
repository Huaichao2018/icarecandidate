#' How stable is the chosen cut point?
#'
#' @description
#' Re-runs the cut point search on bootstrap resamples of the cohort and
#' reports where the cut lands each time. A cut that reappears in most
#' replicates can be reported as a finding; one that scatters across the
#' range is an artefact of this sample and should not become a clinical
#' threshold.
#'
#' @details
#' ## What this adds to the permutation p-value
#'
#' [cutoff_survival()] reports `p.perm`, which corrects the *significance*
#' of the split for having searched over cut points. It does not say how
#' precisely the cut point itself is pinned down, and those are different
#' questions. A split can be highly significant and yet sit anywhere in a
#' two-unit window; the hazard ratio for "high versus low" then looks solid
#' while the threshold it names does not replicate.
#'
#' `share` is the headline number: the fraction of bootstrap replicates whose
#' chosen cut lands inside a window around the full-cohort cut. The window is
#' `tol` times the interquartile range of the indicator, because the
#' candidate cut points are midpoints between observed values and therefore
#' move with the sample — comparing replicate cuts for exact equality would
#' report zero agreement for a cut point that is in fact perfectly stable.
#' `ci_low` to `ci_high` is the percentile interval of the chosen cut across
#' replicates, which is usually wide enough to be a useful caution. Neither
#' is a confidence interval in the usual sense — the cut point is a discrete
#' selection, not a parameter — so report them as a stability summary, not as
#' an estimate with error bars.
#'
#' ## When the cut is unstable
#'
#' The honest responses, in order of preference: keep the marker continuous
#' (a hazard ratio per SD or a spline, which is what [cox_rcs()] is for), use
#' a threshold fixed in advance by clinical convention, or split at a
#' quantile that does not depend on the outcome (median, tertiles). A
#' data-derived cut that only recurs in a third of resamples is none of those
#' things and should not be presented as one.
#'
#' @param score Numeric vector, the candidate indicator.
#' @param time Numeric vector of follow-up times.
#' @param status Event indicator, 0/1.
#' @param n_boot Integer. Bootstrap replicates. 200 is the usual minimum.
#' @param min_group_frac Numeric in `(0, 0.5)`. Smallest admissible group as
#'   a fraction of the sample. Keep this the same as in the original search
#'   or the replicates are not comparable to it.
#' @param n_cut Integer. Candidate cut points evaluated per replicate, or
#'   `Inf` for all midpoints. The replicate searches should use the same grid
#'   as the original one, or the agreement rate compares two different
#'   procedures.
#' @param tol Numeric. Half-width of the agreement window, as a fraction of
#'   the interquartile range of the indicator. `0.1` means a replicate counts
#'   as agreeing when its cut is within one tenth of an IQR of the reported
#'   one.
#' @param conf_level Confidence level for the percentile interval.
#' @param seed Integer or `NULL`, for reproducibility.
#' @param label Optional character label for the indicator.
#'
#' @return A list of class `icare_cutoff` with `cutoff`, `direction`,
#'   `ci_low`, `ci_high`, `cut_median`, `share`, `tol_abs`, `n_boot`,
#'   `cuts` (the replicate values), `n`, `n_events`, `hr`, `hr_low`,
#'   `hr_high` and `label`.
#'
#' @seealso [cutoff_survival()], [plot_cutoff_stability()], [cox_rcs()]
#'
#' @export
#'
#' @examples
#' set.seed(16)
#' n <- 300
#' x <- data.frame(a = rlnorm(n), b = rlnorm(n))
#' r <- x$a / x$b
#' ## a threshold effect at 2: only above it does the hazard climb
#' lp <- 1.2 * pmax(log(r) - log(2), 0)
#' time <- rexp(n, exp(lp - mean(lp)))
#' status <- rbinom(n, 1, 0.7)
#'
#' cs <- cutoff_stability(r, time, status, n_boot = 40, seed = 3)
#' cs
cutoff_stability <- function(score, time, status, n_boot = 200L,
                             min_group_frac = 0.1, n_cut = Inf, tol = 0.1,
                             conf_level = 0.95, seed = NULL, label = NULL) {
  if (!requireNamespace("survival", quietly = TRUE)) {
    stop("Package 'survival' is required for cut point selection.",
         call. = FALSE)
  }
  s <- as.numeric(score)
  tt <- as.numeric(time)
  ev <- .as_event(status)
  n <- length(s)
  if (length(tt) != n || length(ev) != n) {
    stop("`score`, `time` and `status` must have the same length.",
         call. = FALSE)
  }
  keep <- is.finite(s) & is.finite(tt) & tt >= 0 & !is.na(ev)
  s <- s[keep]; tt <- tt[keep]; ev <- ev[keep]
  if (length(s) < 40L || sum(ev == 1L) < 10L) {
    stop("Too few observations or events to search for a cut point.",
         call. = FALSE)
  }

  full <- .cutoff_maxstat(s, tt, ev, min_group_frac, n_cut, n_perm = 0L)
  if (!is.finite(full$cutoff)) {
    stop("No estimable cut point: every candidate split was degenerate.",
         call. = FALSE)
  }

  if (!is.null(seed)) set.seed(seed)
  nb <- max(1L, as.integer(n_boot))
  cuts <- rep(NA_real_, nb)
  for (b in seq_len(nb)) {
    idx <- sample.int(length(s), length(s), replace = TRUE)
    r <- try(.cutoff_maxstat(s[idx], tt[idx], ev[idx], min_group_frac,
                             n_cut, n_perm = 0L), silent = TRUE)
    if (inherits(r, "try-error")) next
    cuts[b] <- r$cutoff
  }
  cuts <- cuts[is.finite(cuts)]
  n_ok <- length(cuts)
  if (n_ok < 10L) {
    warning("Fewer than 10 usable replicates; stability is not estimable.",
            call. = FALSE)
  }
  a <- (1 - conf_level) / 2
  ci <- if (n_ok) unname(stats::quantile(cuts, c(a, 1 - a))) else c(NA, NA)
  iqr <- diff(stats::quantile(s, c(0.25, 0.75), na.rm = TRUE))
  if (!is.finite(iqr) || iqr <= 0) iqr <- stats::sd(s)
  tol_abs <- as.numeric(tol) * iqr
  share <- if (n_ok) mean(abs(cuts - full$cutoff) <= tol_abs) else NA_real_

  structure(list(
    cutoff = full$cutoff,
    direction = full$direction,
    ci_low = ci[1L], ci_high = ci[2L],
    cut_median = if (n_ok) stats::median(cuts) else NA_real_,
    share = share,
    tol = as.numeric(tol),
    tol_abs = tol_abs,
    n_boot = n_ok,
    cuts = cuts,
    n = length(s),
    n_events = sum(ev == 1L),
    hr = full$hr, hr_low = full$hr_low, hr_high = full$hr_high,
    p.perm = full$p.perm,
    conf_level = conf_level,
    label = if (is.null(label)) "Indicator" else label),
    class = "icare_cutoff")
}

#' @rdname cutoff_stability
#' @param x An `icare_cutoff` object.
#' @param ... Ignored.
#' @export
print.icare_cutoff <- function(x, ...) {
  f <- function(v) ifelse(is.finite(v), formatC(v, format = "f", digits = 3), "-")
  cat(sprintf("<icare_cutoff>  %s\n", x$label))
  cat(sprintf("  n = %d, events = %d\n", x$n, x$n_events))
  cat(sprintf("  chosen cut %.3f (risk on the %s side), HR %s (%s-%s)\n",
              x$cutoff, x$direction, f(x$hr), f(x$hr_low), f(x$hr_high)))
  cat(sprintf("  %d%% of %d bootstrap replicates chose a cut within +/-%.2f of it\n",
              round(100 * x$share), x$n_boot, x$tol_abs))
  cat(sprintf("  replicate cuts: %d%% interval %s to %s, median %s\n",
              round(100 * x$conf_level), f(x$ci_low), f(x$ci_high),
              f(x$cut_median)))
  if (isTRUE(x$share < 0.5)) {
    cat("\n  Fewer than half the replicates agree on this cut. Report it as a\n")
    cat("  data-derived split, or keep the marker continuous with cox_rcs().\n")
  }
  invisible(x)
}

#' Plot the bootstrap distribution of a chosen cut point
#'
#' @description
#' Draws the replicates from [cutoff_stability()] as a histogram with the
#' full-cohort cut and its percentile interval marked, so the reader can see
#' whether the threshold is a spike or a smear.
#'
#' @param x An `icare_cutoff` object.
#' @param bins Integer. Histogram bins.
#' @param palette Optional character vector of colours; the first is used for
#'   the bars, the second for the reference lines.
#' @param theme Optional ggplot2 theme applied before the function's own
#'   adjustments.
#'
#' @return A `ggplot` object.
#'
#' @seealso [cutoff_stability()]
#'
#' @export
#'
#' @examples
#' set.seed(16)
#' n <- 300
#' x <- data.frame(a = rlnorm(n), b = rlnorm(n))
#' r <- x$a / x$b
#' lp <- 1.2 * pmax(log(r) - log(2), 0)
#' time <- rexp(n, exp(lp - mean(lp)))
#' status <- rbinom(n, 1, 0.7)
#' cs <- cutoff_stability(r, time, status, n_boot = 40, seed = 3)
#' plot_cutoff_stability(cs)
plot_cutoff_stability <- function(x, bins = 30L, palette = NULL,
                                  theme = NULL) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is required for plotting.", call. = FALSE)
  }
  if (!inherits(x, "icare_cutoff")) {
    stop("`x` must be the output of cutoff_stability().", call. = FALSE)
  }
  cuts <- x$cuts
  if (!length(cuts)) stop("No bootstrap replicates to plot.", call. = FALSE)
  pal <- if (is.null(palette)) c("#01665E", "#8C510A") else palette
  d <- data.frame(cutoff = cuts)

  p <- ggplot2::ggplot(d, ggplot2::aes(x = cutoff)) +
    ggplot2::geom_histogram(bins = as.integer(bins), fill = pal[1L],
                            colour = "white", linewidth = 0.25,
                            alpha = 0.85, na.rm = TRUE) +
    ggplot2::geom_vline(xintercept = x$cutoff, linetype = "solid",
                        linewidth = 0.6, colour = pal[2L]) +
    ggplot2::labs(
      x = "Cut point chosen in each bootstrap replicate", y = "Replicates",
      subtitle = sprintf(
        "chosen cut %.3f; %.0f%% of %d replicates within +/-%.2f of it",
        x$cutoff, 100 * x$share, length(cuts), x$tol_abs)) +
    .plot_theme(theme) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
                   plot.subtitle = ggplot2::element_text(size = 10))

  if (is.finite(x$ci_low) && is.finite(x$ci_high) &&
      x$ci_low < x$ci_high) {
    p <- p + ggplot2::geom_vline(xintercept = c(x$ci_low, x$ci_high),
                                 linetype = "dashed", linewidth = 0.45,
                                 colour = pal[2L])
  }
  p
}
