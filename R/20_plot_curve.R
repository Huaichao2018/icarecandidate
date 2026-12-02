#' Plot a restricted cubic spline dose-response curve
#'
#' @description
#' Draws the hazard ratio curve from [cox_rcs()] against the indicator, with
#' its pointwise confidence band, the reference value and optionally a
#' clinical threshold marked.
#'
#' @details
#' ## What the picture is for
#'
#' A linear fit hides two things a spline shows: a threshold, where the risk
#' is flat until some value and climbs after it, and a U-shape, where both
#' tails are risky. Either makes a single hazard ratio per unit misleading,
#' and both are common in ratios of routine blood counts. The band is what
#' tells the reader how much of a dip or a step is real; where it is wide the
#' curve has no data behind it, and the tick marks along the bottom show
#' exactly where the observations are.
#'
#' ## When the axis needs limiting
#'
#' A ratio of two positive measurements has a long tail towards zero, and the
#' spline's hazard ratio there can reach four or five figures on a handful of
#' patients. Plotted on the natural range that single tail compresses
#' everything else into a flat line at the bottom, which hides the part of
#' the curve the paper is actually about. `ylim` cuts the view without
#' touching the fit: the curve is still drawn in full and simply leaves the
#' panel. Say in the legend that the axis was truncated, and to what, because
#' a reader who is not told will read the visible range as the whole story.
#'
#' The reference value is marked with a dotted line because the curve is a
#' hazard ratio against one point. The default reference is the cohort median,
#' so the axis reads as "relative to a typical patient". Pass `ref` to
#' [cox_rcs()] to move it to a clinical decision value; the picture then
#' reads as "relative to the threshold". The value is printed in the subtitle
#' so the reference is never implicit.
#'
#' @param x An `icare_rcs` object from [cox_rcs()].
#' @param xlab,ylab Axis labels. Defaults name the indicator and the hazard
#'   ratio.
#' @param log_y Logical. Draw the hazard ratio axis on a log scale, which is
#'   how a ratio should be read.
#' @param ylim Optional numeric vector of length two limiting the *view* of
#'   the hazard ratio axis. The curve is still drawn in full and simply
#'   clipped, which is what makes this different from dropping points.
#'   A heavy right tail of the indicator usually needs this: see Details.
#' @param cut Optional numeric value drawn as a vertical dashed line, usually
#'   the cut point that the grouped analysis used, so the two figures agree.
#' @param rug Logical. Draw tick marks showing where the observations lie.
#' @param palette Optional character vector of colours; the first is used for
#'   the line and band, the second for the reference and cut lines.
#' @param theme Optional ggplot2 theme applied before the function's own
#'   adjustments.
#'
#' @return A `ggplot` object.
#'
#' @seealso [cox_rcs()], [plot_km_compare()]
#'
#' @export
#'
#' @examples
#' set.seed(11)
#' n <- 400
#' x <- data.frame(a = rlnorm(n), b = rlnorm(n))
#' r <- x$a / x$b
#' lp <- 1.4 * (log(r) - 1)^2
#' time <- rexp(n, exp(lp - mean(lp)))
#' status <- rbinom(n, 1, 0.7)
#' fit <- cox_rcs(r, time, status, knots = 4, label = "A / B")
#' plot_rcs(fit, ylim = c(0.2, 20))
plot_rcs <- function(x, xlab = NULL, ylab = NULL, log_y = TRUE, ylim = NULL,
                     cut = NULL, rug = TRUE, palette = NULL, theme = NULL) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is required for plotting.", call. = FALSE)
  }
  if (!inherits(x, "icare_rcs")) {
    stop("`x` must be the output of cox_rcs().", call. = FALSE)
  }
  pal <- if (is.null(palette)) c("#01665E", "#8C510A") else palette
  d <- x$pred
  lo <- min(c(d$lower, 1), na.rm = TRUE)
  hi <- max(c(d$upper, 1), na.rm = TRUE)
  if (!is.finite(lo) || !is.finite(hi) || hi <= lo) {
    stop("The curve has no finite range to plot.", call. = FALSE)
  }
  ## a little air at both ends so the ribbon does not touch the panel
  pad <- 0.04 * (hi - lo)
  ylim <- if (is.null(ylim)) c(lo - pad, hi + pad) else
    sort(as.numeric(ylim)[1:2])
  if (isTRUE(log_y) && ylim[1L] <= 0) {
    ylim[1L] <- max(1e-3, ylim[1L])
  }
  if (ylim[2L] <= ylim[1L]) {
    stop("`ylim` must have two increasing values.", call. = FALSE)
  }
  ## a lower confidence bound of zero cannot be drawn on a log axis; pinning
  ## it to the floor of the view is the honest rendering — the band reaches
  ## the axis, it does not stop short of it
  d$lower <- pmax(d$lower, ylim[1L])

  p <- ggplot2::ggplot(d, ggplot2::aes(x = score)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = lower, ymax = upper),
                         fill = pal[1L], alpha = 0.16, colour = NA) +
    ggplot2::geom_line(ggplot2::aes(y = hr), colour = pal[1L],
                       linewidth = 0.85) +
    ggplot2::geom_hline(yintercept = 1, linetype = "dashed",
                        colour = "grey45", linewidth = 0.4) +
    ggplot2::geom_vline(xintercept = x$ref, linetype = "dotted",
                        colour = pal[2L], linewidth = 0.5) +
    ggplot2::labs(x = if (is.null(xlab)) x$label else xlab,
                  y = if (is.null(ylab)) "Hazard ratio (95% CI)" else ylab,
                  subtitle = sprintf(
                    "P overall %s, P non-linear %s (reference %.3g)",
                    .fmt_p_tab(x$p_overall), .fmt_p_tab(x$p_nonlinear),
                    x$ref)) +
    .plot_theme(theme) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
                   plot.subtitle = ggplot2::element_text(size = 10))

  if (!is.null(cut)) {
    cut <- as.numeric(cut)[1L]
    if (is.finite(cut)) {
      p <- p + ggplot2::geom_vline(xintercept = cut, linetype = "dashed",
                                   colour = "grey35", linewidth = 0.4)
    }
  }
  if (isTRUE(rug)) {
    q <- stats::quantile(x$score, seq(0.01, 0.99, length.out = 80),
                         na.rm = TRUE)
    y0 <- ylim[1L]
    y1 <- if (isTRUE(log_y)) y0 * 1.06 else y0 + 0.02 * (ylim[2L] - ylim[1L])
    ## The ticks are drawn as segments rather than with geom_rug() because
    ## the bottom of the panel is a computed value here, not an aesthetic
    ## the data carry.
    p <- p + ggplot2::annotate("segment", x = q, xend = q,
                               y = y0, yend = y1,
                               colour = "grey55", linewidth = 0.25,
                               alpha = 0.8)
  }
  if (isTRUE(log_y)) {
    p <- p + ggplot2::scale_y_log10()
  }
  p + ggplot2::coord_cartesian(ylim = ylim)
}

#' Plot scaled Schoenfeld residuals for a marker model
#'
#' @description
#' Draws the residuals behind the test in [ph_cox()]: one panel per term,
#' residual against transformed time, with a smooth through them. A trend is
#' a hazard ratio that changes over follow-up.
#'
#' @details
#' The smooth is a local regression, drawn to guide the eye; it is not the
#' smoother the test uses, and no confidence band is shown because the band
#' that belongs on these residuals accounts for their correlation structure
#' and a naive one would be misleading. Read the panel as "is there a trend
#' across the x axis", and take the departure from zero from the p-value in
#' the strip label, which is the test that was actually performed.
#'
#' @param x An `icare_ph` object from [ph_cox()].
#' @param term Optional character vector of terms to draw. Defaults to all.
#' @param resid Logical. Draw the individual residuals. With a large cohort
#'   the points dominate the smooth; turn them off for a cleaner trend.
#' @param span Numeric. Span of the local regression smoother.
#' @param palette Optional colour for the smooth and points.
#' @param theme Optional ggplot2 theme applied before the function's own
#'   adjustments.
#'
#' @return A `ggplot` object.
#'
#' @seealso [ph_cox()]
#'
#' @export
#'
#' @examples
#' set.seed(14)
#' n <- 400
#' x <- data.frame(a = rlnorm(n), b = rlnorm(n))
#' r <- x$a / x$b
#' time <- rexp(n, exp(0.6 * scale(log(r))))
#' status <- rbinom(n, 1, 0.7)
#' plot_ph(ph_cox(r, time, status))
plot_ph <- function(x, term = NULL, resid = TRUE, span = 0.7,
                    palette = NULL, theme = NULL) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is required for plotting.", call. = FALSE)
  }
  if (!inherits(x, "icare_ph")) {
    stop("`x` must be the output of ph_cox().", call. = FALSE)
  }
  d <- x$resid
  if (is.null(d) || !nrow(d)) {
    stop("No residuals were stored; refit with ph_cox().", call. = FALSE)
  }
  if (!is.null(term)) {
    term <- intersect(as.character(term), unique(d$term))
    if (!length(term)) stop("None of `term` is in the model.", call. = FALSE)
    d <- d[d$term %in% term, , drop = FALSE]
  }
  pal <- if (is.null(palette)) "#01665E" else palette

  ## the p-value that belongs to each term goes into the strip label, so the
  ## figure and the table cannot disagree
  tab <- x$table
  lab <- vapply(unique(d$term), function(tm) {
    p <- tab$p.value[match(tm, tab$term)]
    ifelse(is.na(p), tm, sprintf("%s  (p %s)", tm, .fmt_p_tab(p)))
  }, character(1))
  names(lab) <- unique(d$term)
  d$panel <- factor(lab[d$term], levels = lab)

  sm <- do.call(rbind, lapply(split(d, d$panel), function(g) {
    g <- g[order(g$tx), , drop = FALSE]
    if (nrow(g) < 12L || length(unique(g$tx)) < 5L) return(NULL)
    grid <- seq(min(g$tx), max(g$tx), length.out = 100L)
    fit <- try(stats::loess(resid ~ tx, data = g, span = span), silent = TRUE)
    if (inherits(fit, "try-error")) return(NULL)
    y <- try(stats::predict(fit, newdata = data.frame(tx = grid)),
             silent = TRUE)
    if (inherits(y, "try-error")) return(NULL)
    data.frame(tx = grid, resid = as.numeric(y), panel = g$panel[1L],
               stringsAsFactors = FALSE)
  }))

  p <- ggplot2::ggplot(d, ggplot2::aes(x = tx, y = resid))
  if (isTRUE(resid)) {
    p <- p + ggplot2::geom_point(size = 0.7, alpha = 0.3, colour = "grey35",
                                 stroke = 0, na.rm = TRUE)
  }
  p <- p +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed",
                        colour = "grey55", linewidth = 0.4)
  if (!is.null(sm) && nrow(sm)) {
    p <- p + ggplot2::geom_line(data = sm, colour = pal, linewidth = 0.9,
                                na.rm = TRUE)
  }
  p +
    ggplot2::facet_wrap(~panel, scales = "free_y", ncol = 1L) +
    ggplot2::labs(x = sprintf("Transformed follow-up time (%s)", x$transform),
                  y = "Scaled Schoenfeld residual") +
    .plot_theme(theme) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
                   strip.background = ggplot2::element_rect(fill = "grey92"),
                   strip.text = ggplot2::element_text(hjust = 0))
}
