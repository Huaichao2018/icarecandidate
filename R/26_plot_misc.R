#' Compare candidate indicators between groups
#'
#' @description
#' Draws the group comparison figure that backs a diagnostic claim: the
#' distribution of a candidate indicator in each group, with the rank-test
#' p-value printed over the pair. This is the figure a reader looks at to judge
#' whether a difference in AUC came from a real separation or from a handful
#' of outliers.
#'
#' @details
#' ## What is drawn
#'
#' Boxes hide bimodality, so raw observations are overlaid as jittered points
#' rather than being left to the whiskers. `method = "violin"` adds the
#' density on top: a violin with a narrow box inside is the layout most
#' clinical journals use, because it shows both the shape and the median.
#'
#' With `top_n` left at its default and more candidates than that supplied,
#' the candidates shown are the ones with the smallest group-comparison
#' p-value — the ones worth a figure.
#'
#' ## The p-value
#'
#' The test follows the number of groups: Wilcoxon rank-sum for two,
#' Kruskal-Wallis for more. No normality assumption is made anywhere, which
#' matters because derived indicators are routinely skewed.
#'
#' With two groups and `bracket = TRUE` the p-value sits over a bracket
#' spanning the two boxes, the way it does in a printed figure. With more than
#' two groups there is no single pair to bracket, so the p-value for the
#' overall test is placed above the panel instead.
#'
#' @param x A data.frame (or `IcareStat`) of candidate indicators, or a single
#'   numeric vector.
#' @param group A vector of group labels with one element per observation, or
#'   the name of a column in `x` holding them.
#' @param candidates Optional character vector naming the columns to plot.
#' @param top_n Integer. How many candidates to draw when `candidates` is
#'   `NULL`. Set to `Inf` for all of them.
#' @param method One of `"box"` or `"violin"`.
#' @param add_p Logical. Annotate each panel with its p-value.
#' @param palette Optional character vector of colours, recycled over groups.
#' @param theme Optional ggplot2 theme applied to the figure, before the
#'   function's own grid adjustments. See [.plot_theme()].
#' @param bracket Logical. Draw a significance bracket over the two groups
#'   when there are exactly two. Ignored otherwise.
#' @param ylab Character. Label for the value axis. `""` removes it, which is
#'   what a multi-panel figure usually wants.
#'
#' @return A `ggplot` object, facetted over candidates.
#'
#' @export
#'
#' @examples
#' set.seed(12)
#' n <- 120
#' x <- data.frame(a = rlnorm(n), b = rlnorm(n), c = rlnorm(n))
#' y <- as.integer(x$a / x$b > 1)
#' d <- derive_candidates(x, ops = "ratio", verbose = FALSE)
#'
#' plot_compare(d, ifelse(y == 1, "Case", "Control"), top_n = 2)
#'
#' ## one indicator, drawn as a violin
#' plot_compare(d[[1]], y, method = "violin")
plot_compare <- function(x, group, candidates = NULL, top_n = 4L,
                         method = c("box", "violin"), add_p = TRUE,
                         palette = NULL, theme = NULL, bracket = TRUE,
                         ylab = "Value") {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is required for plotting.", call. = FALSE)
  }
  method <- match.arg(method)

  ## a grouping column that lives inside `x` must not become a candidate
  gname <- NULL
  if (length(group) == 1L && is.character(group) && !is.null(dim(x)) &&
      group %in% names(x)) {
    gname <- group
  }
  if (!is.null(gname)) {
    g <- x[[gname]]
    x <- x[, setdiff(names(x), gname), drop = FALSE]
  } else {
    g <- group
  }

  mat <- .candidate_matrix(x, candidates)
  g <- .km_group(g, nrow(mat))

  if (is.null(candidates) && is.finite(top_n) && ncol(mat) > top_n) {
    pv <- vapply(mat, function(z) {
      suppressWarnings(as.numeric(.p_cont(as.numeric(z), g, "median_iqr")[1]))
    }, numeric(1))
    pv[!is.finite(pv)] <- Inf
    mat <- mat[, order(pv)[seq_len(top_n)], drop = FALSE]
  }

  long <- data.frame(
    value    = unlist(lapply(names(mat), function(z) as.numeric(mat[[z]]))),
    variable = rep(names(mat), times = vapply(names(mat), function(z)
      nrow(mat), integer(1))),
    group    = rep(g, times = ncol(mat)),
    stringsAsFactors = FALSE
  )
  long <- long[is.finite(long$value), , drop = FALSE]
  long$variable <- factor(long$variable, levels = names(mat))

  p0 <- ggplot2::ggplot(long, ggplot2::aes(x = group, y = value))
  pts <- ggplot2::geom_point(
    position = ggplot2::position_jitter(width = 0.08, height = 0, seed = 1L),
    size = 0.85, alpha = 0.45, colour = "grey25", show.legend = FALSE)
  if (method == "box") {
    p0 <- p0 + ggplot2::geom_boxplot(
      ggplot2::aes(fill = group), width = 0.55, alpha = 0.80,
      linewidth = 0.35, colour = "grey25", outlier.shape = NA) + pts
  } else {
    ## The order of the layers is the order the eye should read them in:
    ## density, then the individual samples, then the quartiles. Drawing the
    ## points last buried the box under a mat of dots, and drawing the box in
    ## the violin's own colour made it a darker smear rather than a summary.
    p0 <- p0 +
      ggplot2::geom_violin(ggplot2::aes(fill = group), alpha = 0.45,
                           linewidth = 0.35, colour = "grey30",
                           scale = "width", trim = FALSE) +
      pts +
      ggplot2::geom_boxplot(width = 0.14, fill = "white", alpha = 0.92,
                            linewidth = 0.32, colour = "grey20",
                            outlier.shape = NA, show.legend = FALSE)
  }
  p0 <- p0 +
    ggplot2::labs(x = NULL, y = ylab, fill = NULL) +
    ggplot2::facet_wrap(~ variable, scales = "free_y") +
    .plot_theme(theme) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
                   panel.grid.major.x = ggplot2::element_blank(),
                   strip.background = ggplot2::element_rect(
                     fill = "grey95", colour = NA),
                   strip.text = ggplot2::element_text(face = "bold",
                                                      size = 9.5),
                   legend.position = "none")

  if (is.null(palette)) {
    palette <- c("#3C5488", "#E18727", "#00A087", "#8491B4")
  }
  pal <- rep(palette, length.out = nlevels(g))
  names(pal) <- levels(g)
  p0 <- p0 + ggplot2::scale_fill_manual(values = pal)

  if (isTRUE(add_p)) {
    if (isTRUE(bracket) && nlevels(g) == 2L) {
      br <- .compare_bracket(mat, g, long)
      if (nrow(br$seg)) {
        p0 <- p0 +
          ggplot2::geom_segment(
            data = br$seg,
            ggplot2::aes(x = x, xend = xend, y = y, yend = yend),
            inherit.aes = FALSE, linewidth = 0.35, colour = "grey20") +
          ggplot2::geom_text(
            data = br$txt,
            ggplot2::aes(x = x, y = y, label = label),
            inherit.aes = FALSE, size = 3.0, vjust = 0, colour = "grey15")
      }
    } else {
      pdat <- .compare_pdata(mat, g, long)
      if (nrow(pdat)) {
        p0 <- p0 +
          ggplot2::geom_text(data = pdat,
                             ggplot2::aes(x = xpos, y = ypos, label = label),
                             inherit.aes = FALSE, size = 3.1, vjust = 0)
      }
    }
  }
  p0
}

#' Bracket data for a two-group comparison panel
#'
#' Three segments per panel — a left tick, a horizontal rule and a right tick —
#' plus the label. The rule sits above the tallest observation with enough
#' headroom that the label clears the points.
#'
#' @param mat data.frame of candidates.
#' @param g Factor of group labels.
#' @param long Long-format data.frame used for the panels.
#' @return A list of `seg` (x, xend, y, yend, variable) and `txt` (x, y,
#'   label, variable), possibly with zero rows.
#' @keywords internal
.compare_bracket <- function(mat, g, long) {
  segs <- list(); txts <- list()
  for (nm in names(mat)) {
    z <- long[long$variable == nm, , drop = FALSE]
    if (!nrow(z)) next
    pv <- .p_cont(as.numeric(mat[[nm]]), g, "median_iqr")
    if (!is.finite(as.numeric(pv[1]))) next
    rng <- range(z$value, na.rm = TRUE)
    span <- diff(rng)
    if (!is.finite(span) || span <= 0) span <- 1
    y  <- rng[2] + 0.07 * span
    tk <- 0.022 * span
    v  <- factor(nm, levels = levels(long$variable))
    segs[[nm]] <- data.frame(
      x = c(1, 1, nlevels(g)), xend = c(1, nlevels(g), nlevels(g)),
      y = c(y - tk, y, y - tk), yend = c(y, y, y),
      variable = v, stringsAsFactors = FALSE)
    txts[[nm]] <- data.frame(
      x = (1 + nlevels(g)) / 2, y = y + 0.03 * span,
      label = paste0("p", .fmt_p_vec(as.numeric(pv[1]))),
      variable = v, stringsAsFactors = FALSE)
  }
  empty_seg <- data.frame(x = numeric(0), xend = numeric(0), y = numeric(0),
                          yend = numeric(0),
                          variable = factor(levels = levels(long$variable)))
  empty_txt <- data.frame(x = numeric(0), y = numeric(0), label = character(0),
                          variable = factor(levels = levels(long$variable)))
  list(seg = if (length(segs)) do.call(rbind, segs) else empty_seg,
       txt = if (length(txts)) do.call(rbind, txts) else empty_txt)
}

#' p-value annotations for a facetted comparison plot
#'
#' @param mat data.frame of candidates.
#' @param g Factor of group labels.
#' @param long Long-format data.frame used for the panels.
#' @return A data.frame of `variable`, `xpos`, `ypos` and `label`.
#' @keywords internal
.compare_pdata <- function(mat, g, long) {
  out <- lapply(names(mat), function(nm) {
    z <- long[long$variable == nm, , drop = FALSE]
    if (!nrow(z)) return(NULL)
    pv <- .p_cont(as.numeric(mat[[nm]]), g, "median_iqr")
    if (!is.finite(as.numeric(pv[1]))) return(NULL)
    rng <- stats::quantile(z$value, c(0.02, 0.98), na.rm = TRUE)
    span <- diff(rng)
    if (!is.finite(span) || span <= 0) span <- diff(range(z$value)) * 0.1
    data.frame(variable = factor(nm, levels = levels(long$variable)),
               xpos = (1 + nlevels(g)) / 2,
               ypos = rng[2] + 0.18 * span,
               label = paste0(pv[2], " p", .fmt_p_vec(as.numeric(pv[1]))),
               stringsAsFactors = FALSE)
  })
  out <- out[!vapply(out, is.null, logical(1))]
  if (!length(out)) {
    return(data.frame(variable = factor(character(0)), xpos = numeric(0),
                      ypos = numeric(0), label = character(0)))
  }
  do.call(rbind, out)
}

#' Calibration curve for a predicted probability
#'
#' @description
#' Bins predictions into groups of equal size and plots the mean predicted
#' risk against the risk actually observed, with the diagonal as reference. A
#' model that discriminates well can still be badly miscalibrated, and this
#' is the figure that shows it.
#'
#' @details
#' For a binary outcome the observed risk in each bin is the proportion of
#' events. For a survival outcome it is the Kaplan-Meier estimate of the
#' event probability at the time point `at`, which is the standard way to
#' calibrate a prognostic model at a fixed horizon.
#'
#' Bins are quantiles of the prediction, so they hold roughly equal numbers
#' of patients; with `n_bins = 5` the plot is a decile-free, stable version
#' of the classic calibration figure. Few bins with few patients give wide
#' intervals, and the intervals are drawn so that this is visible rather than
#' hidden.
#'
#' @param pred Numeric vector of predicted probabilities in `[0, 1]`.
#' @param y Binary outcome, 0/1. Supply this for a diagnostic model.
#' @param time,status Follow-up time and event indicator. Supply these for a
#'   prognostic model.
#' @param at Numeric. The horizon at which a prognostic model is calibrated.
#'   Defaults to the median follow-up time.
#' @param n_bins Integer. Number of quantile bins.
#' @param theme Optional ggplot2 theme applied to the figure, before the
#'   function's own grid adjustments. See [.plot_theme()].
#'
#' @return A `ggplot` object.
#'
#' @export
#'
#' @examples
#' set.seed(13)
#' n <- 200
#' lp <- rnorm(n)
#' pr <- plogis(lp)
#' y <- rbinom(n, 1, pr)
#' plot_calibration(pr, y)
#'
#' \donttest{
#' ## survival version, calibrated at the median follow-up
#' time <- rexp(n, exp(lp))
#' status <- rbinom(n, 1, 0.7)
#' plot_calibration(pr, time = time, status = status)
#' }
plot_calibration <- function(pred, y = NULL, time = NULL, status = NULL,
                             at = NULL, n_bins = 5L, theme = NULL) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is required for plotting.", call. = FALSE)
  }
  pred <- as.numeric(pred)
  n_bins <- max(2L, as.integer(n_bins))
  if (all(is.null(y), is.null(time))) {
    stop("Supply either `y` (binary outcome) or `time` and `status`.",
         call. = FALSE)
  }
  if (!is.null(y) && !is.null(time)) {
    stop("Supply `y` or `time`/`status`, not both.", call. = FALSE)
  }
  n <- length(pred)
  if (!is.null(y)) {
    y <- .as_binary(y)
    if (length(y) != n) stop("`y` must match `pred` in length.", call. = FALSE)
  } else {
    if (!requireNamespace("survival", quietly = TRUE)) {
      stop("Package 'survival' is required for survival calibration.",
           call. = FALSE)
    }
    status <- .as_event(status)
    time <- as.numeric(time)
    if (length(time) != n || length(status) != n) {
      stop("`time` and `status` must match `pred` in length.", call. = FALSE)
    }
    if (is.null(at)) at <- stats::median(time, na.rm = TRUE)
  }
  keep <- is.finite(pred)
  if (!is.null(y)) keep <- keep & !is.na(y) & y %in% c(0, 1)
  if (!is.null(time)) keep <- keep & is.finite(time) & !is.na(status)
  pred <- pred[keep]
  if (!is.null(y)) y <- y[keep]
  if (!is.null(time)) { time <- time[keep]; status <- status[keep] }
  if (length(pred) < n_bins * 5L) {
    stop(sprintf("Need at least %d complete observations for %d bins.",
                 n_bins * 5L, n_bins), call. = FALSE)
  }

  bin <- .quantile_bins(pred, n_bins)
  rows <- lapply(seq_len(n_bins), function(b) {
    idx <- which(bin == b)
    if (!length(idx)) return(NULL)
    mp <- mean(pred[idx])
    if (!is.null(y)) {
      obs <- mean(y[idx])
      se <- sqrt(max(obs * (1 - obs), 0) / length(idx))
    } else {
      obs <- .km_event_prob(time[idx], status[idx], at)
      se <- NA_real_
      if (is.finite(obs)) {
        f <- try(survival::survfit(survival::Surv(time[idx], status[idx]) ~ 1),
                 silent = TRUE)
        if (!inherits(f, "try-error")) {
          sm <- try(summary(f, times = at, extend = TRUE), silent = TRUE)
          ## `std.err` is the standard error of -log(surv), so the standard
          ## error of the survival probability itself is surv * std.err
          if (!inherits(sm, "try-error") && is.finite(sm$std.err[1]) &&
              is.finite(sm$surv[1])) {
            se <- sm$surv[1] * sm$std.err[1]
          }
        }
      }
    }
    data.frame(predicted = mp, observed = obs, n = length(idx),
               low = if (is.finite(se)) max(0, obs - 1.96 * se) else NA_real_,
               high = if (is.finite(se)) min(1, obs + 1.96 * se) else NA_real_,
               stringsAsFactors = FALSE)
  })
  rows <- rows[!vapply(rows, is.null, logical(1))]
  d <- do.call(rbind, rows)

  p0 <- ggplot2::ggplot(d, ggplot2::aes(x = predicted, y = observed)) +
    ggplot2::geom_abline(intercept = 0, slope = 1, linetype = "dashed",
                         colour = "grey60", linewidth = 0.4) +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = low, ymax = high), width = 0,
                           linewidth = 0.4, na.rm = TRUE) +
    ggplot2::geom_point(size = 2.4, na.rm = TRUE) +
    ggplot2::geom_line(linewidth = 0.6, na.rm = TRUE) +
    ggplot2::coord_equal(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
    ggplot2::labs(x = "Predicted probability", y = "Observed probability") +
    .plot_theme(theme) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank())
  p0
}

#' Kaplan-Meier event probability at a horizon
#'
#' @param time Numeric vector.
#' @param status Event indicator, 0/1.
#' @param at Numeric horizon.
#' @return A length-one numeric, or `NA`.
#' @keywords internal
.km_event_prob <- function(time, status, at) {
  if (length(time) < 2L) return(NA_real_)
  f <- try(survival::survfit(survival::Surv(time, status) ~ 1), silent = TRUE)
  if (inherits(f, "try-error")) return(NA_real_)
  sm <- try(summary(f, times = at, extend = TRUE), silent = TRUE)
  if (inherits(sm, "try-error")) return(NA_real_)
  s <- sm$surv
  if (!length(s) || !is.finite(s[1L])) return(NA_real_)
  1 - s[1L]
}

#' Bin a vector into quantile groups
#'
#' Equal-count bins rather than equal-width ones, so a skewed prediction does
#' not put almost every patient in the same bin.
#'
#' @param v Numeric vector.
#' @param n Integer number of bins.
#' @return Integer vector of bin indices.
#' @keywords internal
.quantile_bins <- function(v, n) {
  qs <- stats::quantile(v, seq(0, 1, length.out = n + 1L), na.rm = TRUE,
                        names = FALSE, type = 7)
  qs <- unique(qs)
  if (length(qs) < 2L) return(rep(1L, length(v)))
  out <- as.integer(cut(v, breaks = qs, include.lowest = TRUE,
                        labels = FALSE))
  out[is.na(out)] <- 1L
  out
}

#' Decision curve analysis
#'
#' @description
#' Draws a decision curve: net benefit against threshold probability, for the
#' model, for treating everyone, and for treating no one. Net benefit is the
#' only one of the common performance measures that asks whether acting on
#' the prediction helps a patient, because it weighs a false positive against
#' a missed true positive at the threshold where the clinician would actually
#' act.
#'
#' @details
#' For a threshold \eqn{p_t},
#'
#' \deqn{NB = \frac{TP}{n} - \frac{FP}{n}\cdot\frac{p_t}{1-p_t}}{%
#' NB = TP/n - FP/n * pt/(1-pt)}
#'
#' where a patient is counted as positive when the predicted probability
#' reaches \eqn{p_t}. "Treat all" corresponds to calling every patient
#' positive, and "Treat none" is identically zero. A model is only worth
#' using in the range of thresholds where its curve sits above both
#' references — below that range the threshold is so low that treating
#' everyone is preferable, and above it so high that treating no one is.
#'
#' The threshold axis is capped below 1 because the weight
#' \eqn{p_t/(1-p_t)} diverges there.
#'
#' The vertical window is chosen from the model curve and the treat-none line
#' alone. Treat-all plunges towards minus infinity as the threshold approaches
#' one, and a window wide enough to hold it would flatten everything worth
#' looking at onto the zero line, so the reference is simply allowed to leave
#' the frame. Restrict `thresholds` if the clinically plausible range is
#' narrower than the whole axis.
#'
#' @param pred Numeric vector of predicted probabilities in `[0, 1]`.
#' @param y Binary outcome, 0/1.
#' @param thresholds Optional numeric vector of threshold probabilities.
#'   Defaults to 0.01 through 0.99.
#' @param palette Optional named or unnamed character vector of three colours
#'   for `"Model"`, `"Treat all"` and `"Treat none"`. A named vector is matched
#'   by name; an unnamed one is read in that order.
#' @param theme Optional ggplot2 theme applied to the figure, before the
#'   function's own grid adjustments. See [.plot_theme()].
#'
#' @return A `ggplot` object.
#'
#' @export
#'
#' @examples
#' set.seed(14)
#' n <- 200
#' lp <- rnorm(n)
#' pr <- plogis(lp)
#' y <- rbinom(n, 1, pr)
#' plot_dca(pr, y)
plot_dca <- function(pred, y, thresholds = NULL, palette = NULL,
                     theme = NULL) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is required for plotting.", call. = FALSE)
  }
  pred <- as.numeric(pred)
  y <- .as_binary(y)
  if (length(pred) != length(y)) {
    stop("`pred` and `y` must have the same length.", call. = FALSE)
  }
  keep <- is.finite(pred) & !is.na(y) & y %in% c(0, 1)
  pred <- pred[keep]; y <- y[keep]
  if (!length(pred)) stop("No complete observations.", call. = FALSE)
  if (is.null(thresholds)) thresholds <- seq(0.01, 0.99, by = 0.01)
  thresholds <- thresholds[thresholds > 0 & thresholds < 1]
  if (!length(thresholds)) {
    stop("`thresholds` must contain values strictly between 0 and 1.",
         call. = FALSE)
  }

  n <- length(pred)
  prev <- mean(y)
  nb <- vapply(thresholds, function(pt) {
    pos <- pred >= pt
    tp <- sum(pos & y == 1) / n
    fp <- sum(pos & y == 0) / n
    tp - fp * pt / (1 - pt)
  }, numeric(1))
  nb_all <- prev - (1 - prev) * thresholds / (1 - thresholds)

  d <- rbind(
    data.frame(threshold = thresholds, net_benefit = nb,
               model = "Model", stringsAsFactors = FALSE),
    data.frame(threshold = thresholds, net_benefit = nb_all,
               model = "Treat all", stringsAsFactors = FALSE),
    data.frame(threshold = thresholds, net_benefit = rep(0, length(thresholds)),
               model = "Treat none", stringsAsFactors = FALSE)
  )
  d$model <- factor(d$model, levels = c("Model", "Treat all", "Treat none"))

  ## The plotting window is set from the model curve and the treat-none line,
  ## not from all three. Treat-all falls to minus infinity as the threshold
  ## approaches one, and a window that has to contain it squashes the region
  ## the figure exists to show into a flat line along zero; published decision
  ## curves let the reference run out of the frame instead.
  lo <- min(c(nb, 0), na.rm = TRUE)
  hi <- max(c(nb, 0), na.rm = TRUE)
  if (!is.finite(lo) || !is.finite(hi) || hi - lo <= 0) {
    lo <- min(lo, -0.05); hi <- max(hi, 0.05)
  }
  pad <- 0.08 * (hi - lo)
  ylim <- c(lo - pad, hi + pad)

  ## The two reference strategies keep their conventional grey and red unless a
  ## palette says otherwise: they are not competing models, they are the floor
  ## and the ceiling the model has to beat, and dressing them in the same
  ## palette as the model would invite the reader to compare them as equals.
  lv <- levels(d$model)
  cols <- c("Model" = "#1f77b4", "Treat all" = "#7f7f7f",
            "Treat none" = "#d62728")
  if (!is.null(palette)) {
    if (!is.null(names(palette))) {
      cols[names(palette)] <- palette[names(palette)]
    } else {
      cols <- stats::setNames(rep(palette, length.out = length(lv)), lv)
    }
  }

  ggplot2::ggplot(d, ggplot2::aes(x = threshold, y = net_benefit,
                                  colour = model)) +
    ggplot2::geom_line(linewidth = 0.8, na.rm = TRUE) +
    ggplot2::scale_colour_manual(values = cols) +
    ggplot2::coord_cartesian(xlim = c(0, 1), ylim = ylim) +
    ggplot2::labs(x = "Threshold probability", y = "Net benefit",
                  colour = NULL) +
    .plot_theme(theme) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
                   legend.position = "top")
}
