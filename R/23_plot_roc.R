#' ROC curves for candidate indicators
#'
#' @description
#' Draws receiver operating characteristic curves for one or more candidate
#' indicators, annotating each with its area under the curve and, optionally,
#' a 95% confidence interval. This is the conventional diagnostic figure, and
#' it is deliberately the whole story: the package ranks candidates by AUC in
#' [rank_derived()], and this function shows the shape that number came from.
#'
#' @details
#' ## How the curve is built
#'
#' Samples are sorted by decreasing score and the cumulative numbers of true
#' and false positives are normalised by the number of cases and controls.
#' Tied scores are collapsed to their last occurrence so that a tie produces a
#' single diagonal step rather than a stair of zero-height segments — the
#' curve is then identical to what a threshold sweep would give, but it is
#' computed in one pass.
#'
#' The area is the Mann-Whitney statistic, the same value [rank_derived()]
#' reports, so the legend and the screening table can never disagree. The
#' interval uses the Hanley-McNeil standard error, which accounts for both
#' curves being estimated from the same patients.
#'
#' ## Marking an operating point
#'
#' Passing the result of [cutoff_diagnosis()] as `cut` adds a dot at each
#' indicator's Youden-optimal threshold. The dot is where the indicator would
#' actually be used, and it is often a long way from the part of the curve
#' that makes the AUC look good; seeing both is the point.
#'
#' @param x A data.frame (or `IcareStat`) of candidate indicators, or a single
#'   numeric score vector.
#' @param y Binary outcome with values of 0 and 1, one element per row of `x`.
#' @param candidates Optional character vector naming the columns to plot.
#' @param top_n Integer. When `candidates` is `NULL` and `x` holds more than
#'   `top_n` candidates, only the `top_n` with the largest AUC are drawn. Set
#'   to `Inf` to draw every column.
#' @param cut Optional data.frame of cut points from [cutoff_diagnosis()],
#'   used to mark the operating point of each plotted indicator.
#' @param ci Logical. Add the 95% confidence interval to the legend labels.
#' @param palette Optional character vector of colours, recycled over the
#'   curves.
#' @param legend Where to put the legend. `"auto"` (the default) places it in
#'   the lower right corner of the panel while there are three curves or fewer,
#'   and moves it beside the panel once the panel would be crowded. The other
#'   values, `"inside"`, `"right"`, `"bottom"` and `"none"`, force a position.
#' @param p_ref Optional character. Name of one of the plotted candidates to
#'   use as the reference. Every other curve then carries the paired DeLong
#'   p-value against that reference under its AUC, which is the comparison
#'   that matters when a composite is put forward against the measurements it
#'   was built from: the question is not whether the AUC differs from 0.5 but
#'   whether it differs from the parent's.
#' @param theme Optional ggplot2 theme applied to the figure. Anything the
#'   function sets for its own layout — the in-panel legend, the square panel —
#'   is applied afterwards and wins. See [.plot_theme()].
#'
#' @return A `ggplot` object. Use `+` to add your own theme or scales.
#'
#' @section The square panel:
#' The panel is kept square. On a rectangle the diagonal reference line would
#' no longer be at 45 degrees, and the eye reads that slant as discriminative
#' ability, so a non-square ROC plot flatters or penalises a curve by accident.
#' Because the panel is square, a legend placed beside it leaves empty space in
#' a landscape figure, which is why the legend defaults to sitting inside the
#' panel; the labels are wrapped over two lines to keep the box narrow.
#'
#' @export
#'
#' @examples
#' set.seed(4)
#' n <- 150
#' x <- data.frame(a = rlnorm(n), b = rlnorm(n), c = rlnorm(n))
#' y <- as.integer(x$a / x$b > 1)
#' d <- derive_candidates(x, ops = "ratio", verbose = FALSE)
#'
#' ## the three best candidates by AUC
#' plot_roc(d, y, top_n = 3)
#'
#' ## one indicator, with its Youden cut point marked
#' ct <- cutoff_diagnosis(d, y, candidates = names(d)[1])
#' plot_roc(d, y, candidates = names(d)[1], cut = ct)
plot_roc <- function(x, y, candidates = NULL, top_n = 5L, cut = NULL,
                     ci = TRUE, p_ref = NULL, palette = NULL,
                     legend = c("auto", "inside", "right", "bottom", "none"),
                     theme = NULL) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is required for plotting.", call. = FALSE)
  }
  mat <- .candidate_matrix(x, candidates)
  y <- .as_binary(y)
  if (length(y) != nrow(mat)) {
    stop(sprintf("`y` has length %d but the data has %d rows.",
                 length(y), nrow(mat)), call. = FALSE)
  }
  if (!all(y[!is.na(y)] %in% c(0, 1))) {
    stop("`y` must contain only 0 and 1.", call. = FALSE)
  }

  if (is.null(candidates) && is.finite(top_n) && ncol(mat) > top_n) {
    a <- vapply(mat, function(z) .auc_pair(as.numeric(z), y), numeric(1))
    a[is.na(a)] <- -Inf
    mat <- mat[, order(-a)[seq_len(top_n)], drop = FALSE]
  }

  curves <- list()
  for (nm in names(mat)) {
    rc <- .roc_curve(as.numeric(mat[[nm]]), y)
    if (is.null(rc)) next
    rc$label <- .roc_label(nm, rc, ci)
    rc$curve$label <- rc$label
    curves[[nm]] <- rc
  }
  if (!length(curves)) stop("No candidate could be plotted.", call. = FALSE)

  ## The paired comparison against a reference is what a derivation claim
  ## actually rests on, so it is offered here rather than left to a separate
  ## table: each legend entry can carry the p-value of its own AUC minus the
  ## reference's, computed on the samples both were defined for.
  if (!is.null(p_ref)) {
    if (!p_ref %in% names(mat)) {
      stop(sprintf("`p_ref` = \"%s\" is not one of the plotted candidates.",
                   p_ref), call. = FALSE)
    }
    for (nm in setdiff(names(curves), p_ref)) {
      pv <- tryCatch(compare_auc(mat[[nm]], mat[[p_ref]], y)$p.value,
                     error = function(e) NA_real_)
      if (is.finite(pv)) {
        lab <- paste0(curves[[nm]]$label, "\np", .fmt_p_vec(pv), " vs ",
                      p_ref)
        curves[[nm]]$label <- lab
        curves[[nm]]$curve$label <- lab
      }
    }
  }

  dat <- do.call(rbind, lapply(curves, function(z) z$curve))
  dat$label <- factor(dat$label, levels = vapply(curves, function(z) z$label,
                                                 character(1)))

  p <- ggplot2::ggplot(dat, ggplot2::aes(x = fpr, y = tpr, colour = label)) +
    ggplot2::geom_abline(intercept = 0, slope = 1, linetype = "dashed",
                         colour = "grey60", linewidth = 0.4) +
    ggplot2::geom_line(linewidth = 0.9, na.rm = TRUE) +
    ggplot2::coord_equal(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
    ggplot2::labs(x = "1 - Specificity (false positive rate)",
                  y = "Sensitivity (true positive rate)",
                  colour = NULL) +
    .plot_theme(theme) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank())

  legend <- match.arg(legend)
  if (identical(legend, "auto")) {
    legend <- if (length(curves) <= 3L) "inside" else "right"
  }
  ## A legend entry is one, two or three lines tall depending on whether the
  ## interval and the paired p-value are shown; the swatch is centred on that
  ## block, so the key has to grow with it or the colours drift away from the
  ## names.
  key_h <- if (is.null(p_ref)) 1.9 else 3.4
  p <- p + switch(
    legend,
    inside = ggplot2::theme(
      legend.position = c(0.985, 0.015),
      legend.justification = c(1, 0),
      legend.background = ggplot2::element_rect(fill = "white",
                                                colour = "grey75",
                                                linewidth = 0.3),
      legend.key.width = grid::unit(1.4, "lines"),
      legend.key.height = grid::unit(key_h, "lines"),
      legend.margin = ggplot2::margin(3, 5, 3, 5)
    ),
    right = ggplot2::theme(
      legend.position = "right",
      legend.key.height = grid::unit(key_h, "lines")
    ),
    bottom = ggplot2::theme(
      legend.position = "bottom",
      legend.key.height = grid::unit(key_h, "lines")
    ),
    none = ggplot2::theme(legend.position = "none")
  )

  if (!is.null(palette)) {
    pal <- rep(palette, length.out = length(curves))
    p <- p + ggplot2::scale_colour_manual(values = pal)
  }

  if (!is.null(cut)) {
    pts <- .roc_points(curves, cut)
    if (nrow(pts)) {
      p <- p + ggplot2::geom_point(data = pts,
                                   ggplot2::aes(x = fpr, y = tpr,
                                                colour = label),
                                   inherit.aes = FALSE, size = 2.5)
    }
  }
  p
}

#' ROC curve, area and standard error for one score
#'
#' @param score Numeric vector.
#' @param y Binary outcome, 0/1.
#' @return A list of `curve` (data.frame of `fpr`, `tpr`), `auc`, `se`,
#'   `n1` and `n0`; `NULL` when the score cannot be evaluated.
#' @keywords internal
.roc_curve <- function(score, y) {
  keep <- is.finite(score) & !is.na(y) & y %in% c(0, 1)
  if (sum(keep) < 2L) return(NULL)
  s <- score[keep]; yy <- y[keep]
  n1 <- sum(yy == 1); n0 <- sum(yy == 0)
  if (n1 == 0 || n0 == 0) return(NULL)

  ## The area must be computed before the scores are permuted below, or the
  ## ranks would be matched against a reordered outcome.
  A <- (sum(rank(s)[yy == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)

  ord <- order(-s)
  s <- s[ord]; yy <- yy[ord]
  tp <- cumsum(yy == 1) / n1
  fp <- cumsum(yy == 0) / n0
  ## collapse ties: keep the last position of each run of equal scores, so a
  ## tie becomes one diagonal step instead of a degenerate stair
  last <- !duplicated(s, fromLast = TRUE)
  curve <- data.frame(fpr = c(0, fp[last]), tpr = c(0, tp[last]))

  q1 <- A / (2 - A)
  q2 <- 2 * A^2 / (1 + A)
  se <- sqrt((A * (1 - A) + (n1 - 1) * (q1 - A^2) + (n0 - 1) * (q2 - A^2)) /
               (n1 * n0))
  list(curve = curve, auc = A, se = se, n1 = n1, n0 = n0)
}

#' Legend label for one ROC curve
#'
#' The name and the area are put on separate lines. A single line of 45
#' characters is wider than the panel it has to fit inside, so the two-line
#' form is what keeps the default in-panel legend from covering the curve.
#'
#' @param nm Character. Indicator name.
#' @param rc List returned by [.roc_curve()].
#' @param ci Logical. Include the confidence interval.
#' @return A length-one character string.
#' @keywords internal
.roc_label <- function(nm, rc, ci = TRUE) {
  if (isTRUE(ci) && is.finite(rc$se) && rc$auc > 0 && rc$auc < 1) {
    lo <- max(0, rc$auc - stats::qnorm(0.975) * rc$se)
    hi <- min(1, rc$auc + stats::qnorm(0.975) * rc$se)
    sprintf("%s\nAUC %.3f (%.3f-%.3f)", nm, rc$auc, lo, hi)
  } else {
    sprintf("%s\nAUC %.3f", nm, rc$auc)
  }
}

#' Operating points implied by a set of cut points
#'
#' @param curves Named list of [.roc_curve()] results.
#' @param cut data.frame with `name`, `cutoff` and `direction`.
#' @return A data.frame of `label`, `fpr` and `tpr`, possibly empty.
#' @keywords internal
.roc_points <- function(curves, cut) {
  cut <- as.data.frame(cut)
  if (!all(c("name", "cutoff", "direction") %in% names(cut))) return(NULL)
  out <- list()
  for (i in seq_len(nrow(cut))) {
    nm <- as.character(cut$name[i])
    rc <- curves[[nm]]
    if (is.null(rc)) next
    ## The score itself is not carried on the curve object, so the operating
    ## point is taken from the sensitivity and specificity that
    ## cutoff_diagnosis() already recorded for this threshold.
    if (!all(c("sensitivity", "specificity") %in% names(cut))) next
    sn <- as.numeric(cut$sensitivity[i])
    sp <- as.numeric(cut$specificity[i])
    if (!is.finite(sn) || !is.finite(sp)) next
    out[[length(out) + 1L]] <- data.frame(
      label = rc$label, fpr = 1 - sp, tpr = sn, stringsAsFactors = FALSE)
  }
  if (!length(out)) {
    return(data.frame(label = character(0), fpr = numeric(0),
                      tpr = numeric(0)))
  }
  do.call(rbind, out)
}
