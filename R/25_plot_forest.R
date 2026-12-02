#' Forest plot of hazard or odds ratios
#'
#' @description
#' Draws the forest plot that accompanies a regression table: one row per
#' indicator, a point at the estimate and a horizontal bar through its
#' confidence interval, with a reference line at unity. When the table
#' carries both a univariable and a multivariable fit, the two are drawn side
#' by side so the reader can see what adjustment did to each estimate.
#'
#' @details
#' ## Why the axis is logarithmic
#'
#' A hazard ratio of 2 and a hazard ratio of 0.5 are the same distance from
#' no effect, but on a linear axis the first looks twice as far. `log_scale =
#' TRUE` (the default) puts them symmetrically either side of the reference
#' line, which is how a ratio should be read. Turn it off only for an
#' additive estimate such as a regression coefficient.
#'
#' ## Reading the two panels
#'
#' The univariable panel is what the indicator does on its own; the
#' multivariable panel is what survives adjustment. An indicator whose
#' interval crosses the reference line in the second panel but not the first
#' was explaining something the covariates already explain, and that is worth
#' saying out loud in the text rather than leaving the reader to notice it.
#'
#' @param x A data.frame of estimates. Accepts the output of [cox_derived()]
#'   (`hr`, `hr_low`, `hr_high`, `p.value`), of [cox_table()] (`hr_uni`,
#'   `uni_low`, `uni_high`, `p_uni`, `hr_multi`, `multi_low`, `multi_high`,
#'   `p_multi`), or any frame with `estimate`, `low` and `high` columns.
#' @param log_scale Logical. Draw the x axis on a log scale.
#' @param ref_line Numeric. Position of the reference line, `1` for a ratio
#'   and `0` for an additive effect.
#' @param digits Integer. Decimal places in the printed estimate.
#' @param show_p Logical. Append the p-value to each printed estimate.
#'   Defaults to `FALSE`: the interval is what the picture is for, and the
#'   p-value already has a column in [cox_table()] and
#'   [report_candidates()]. Turning this on makes the labels longer, which
#'   widens the axis — give the figure a generous width if you do.
#' @param estimate,low,high,p Optional column names overriding the defaults
#'   above, for a table that does not follow the package's naming.
#' @param theme Optional ggplot2 theme applied to the figure, before the
#'   function's own grid adjustments. See [.plot_theme()].
#' @param xlab Optional axis label. `NULL` uses "Hazard ratio (95% CI)" at the
#'   reference value of 1, which is right for Cox output; pass
#'   `"Odds ratio (95% CI)"` when the estimates come from `stats::glm()`.
#'
#' @return A `ggplot` object.
#'
#' @export
#'
#' @examples
#' set.seed(10)
#' n <- 150
#' x <- data.frame(a = rlnorm(n), b = rlnorm(n), c = rlnorm(n))
#' d <- derive_candidates(x, ops = "ratio", verbose = FALSE)
#' lp <- as.numeric(scale(log(x$a / x$b)))
#' time <- rexp(n, exp(lp))
#' status <- rbinom(n, 1, 0.7)
#'
#' plot_forest(cox_derived(d, time, status, progress = FALSE))
#'
#' ## univariable against multivariable, side by side
#' ct <- cox_table(d, time, status, data.frame(age = rnorm(n, 60, 10)))
#' plot_forest(ct)
plot_forest <- function(x, log_scale = TRUE, ref_line = 1, digits = 2L,
                        show_p = FALSE, estimate = NULL, low = NULL,
                        high = NULL, p = NULL, theme = NULL, xlab = NULL) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is required for plotting.", call. = FALSE)
  }
  df <- .forest_blocks(as.data.frame(x), estimate, low, high, p)
  if (!nrow(df)) stop("No estimable rows to plot.", call. = FALSE)

  nm_ord <- unique(as.character(df$name))
  df$name <- factor(df$name, levels = rev(nm_ord))
  df$txt <- .forest_label(df$estimate, df$low, df$high, df$p, digits, show_p)
  ## Header rows in a subgroup table (the line that names the stratifier and
  ## carries its interaction p) have no estimate of their own. Printing "not
  ## estimable" against them would read as a failed model rather than as a
  ## heading, so their label is emptied here.
  if ("is_header" %in% names(df)) {
    hdr <- !is.na(df$is_header) & df$is_header
    df$txt[hdr] <- ""
  }

  ok <- df[is.finite(df$estimate) & is.finite(df$low) & is.finite(df$high), ,
           drop = FALSE]
  if (!nrow(ok)) {
    xlim <- c(ref_line / 2, ref_line * 2)
  } else {
    lo <- min(ok$low, ref_line, na.rm = TRUE)
    hi <- max(ok$high, ref_line, na.rm = TRUE)
    ## The right-hand end of the axis is not padding for its own sake: it is
    ## the strip the printed estimates sit in. Its width is derived from how
    ## much text there is to print, assuming a panel of about three inches —
    ## the panel a two-facet figure gets at the width these plots are usually
    ## given — so the estimates never land on top of the intervals they
    ## describe. On a wider figure the strip ends up generous, which is
    ## harmless; on a narrower one, widen the figure rather than shrink the
    ## intervals.
    f_text <- min(0.6, max(nchar(df$txt), na.rm = TRUE) * 0.068 / 3)
    grow <- function(a, b) a + (b - a) / max(0.4, 1 - 1.1 * f_text)
    if (isTRUE(log_scale)) {
      a <- log10(lo / 1.3)
      xlim <- c(10^a, 10^grow(a, log10(hi)))
    } else {
      a <- lo - 0.15 * (hi - lo)
      xlim <- c(a, grow(a, hi))
    }
  }

  ## The annotation has to be a data column rather than a constant `x =`
  ## argument, because a constant is overridden by the layer's inherited
  ## `aes(x = estimate)`. The anchor is a hair inside the right edge rather
  ## than `Inf`, so that the descender of the closing bracket is not shaved
  ## off by the panel clip.
  df$label_x <- if (isTRUE(log_scale)) xlim[2] / 1.02 else
    xlim[2] - 0.02 * (xlim[2] - xlim[1])
  df$label_hjust <- 1

  p0 <- ggplot2::ggplot(df, ggplot2::aes(x = estimate, y = name)) +
    ggplot2::geom_vline(xintercept = ref_line, linetype = "dashed",
                        colour = "grey50", linewidth = 0.4) +
    ggplot2::geom_errorbar(ggplot2::aes(xmin = low, xmax = high),
                           orientation = "y", width = 0.15, linewidth = 0.5,
                           na.rm = TRUE) +
    ggplot2::geom_point(size = 2.2, na.rm = TRUE) +
    ggplot2::geom_text(ggplot2::aes(x = label_x, y = name, label = txt,
                                    hjust = label_hjust),
                       inherit.aes = FALSE, size = 3, na.rm = TRUE) +
    ggplot2::labs(x = if (!is.null(xlab)) xlab else if (ref_line == 1)
      "Hazard ratio (95% CI)" else "Estimate (95% CI)",
                  y = NULL) +
    .plot_theme(theme) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
                   panel.grid.major.y = ggplot2::element_blank())

  if (isTRUE(log_scale)) {
    p0 <- p0 + ggplot2::scale_x_log10()
  }
  ## A subgroup table nests its levels under a heading, and the nesting is
  ## carried by indent characters in the label. Right-aligned axis text
  ## collapses that indent to nothing, so those tables get left-aligned
  ## labels; a flat table of indicators keeps the default.
  if ("is_header" %in% names(df)) {
    p0 <- p0 + ggplot2::theme(axis.text.y = ggplot2::element_text(hjust = 0))
  }
  p0 <- p0 + ggplot2::coord_cartesian(xlim = xlim)

  if (length(unique(df$model)) > 1L) {
    p0 <- p0 + ggplot2::facet_grid(. ~ model) +
      ggplot2::theme(strip.background = ggplot2::element_rect(fill = "grey92"))
  }
  p0
}

#' Reshape a regression table into one row per estimate and panel
#'
#' Recognises the univariable/multivariable layout of [cox_table()] and the
#' single-fit layout of [cox_derived()], and falls back to the generic
#' `estimate`/`low`/`high` columns.
#'
#' @param x data.frame.
#' @param estimate,low,high,p Optional column-name overrides.
#' @return A data.frame of `name`, `model`, `estimate`, `low`, `high`, `p`.
#' @keywords internal
.forest_blocks <- function(x, estimate = NULL, low = NULL, high = NULL,
                           p = NULL) {
  if (!"name" %in% names(x)) {
    if (!is.null(rownames(x)) && any(nzchar(rownames(x)))) {
      x$name <- rownames(x)
    } else {
      stop("`x` needs a `name` column to label the rows.", call. = FALSE)
    }
  }
  ## A caller that went through `cox_table()` or `report_candidates()` has
  ## already chosen human-readable labels; plotting the raw composite name
  ## underneath them would throw that work away.
  if ("label" %in% names(x)) {
    lab <- as.character(x$label)
    x$name <- ifelse(is.na(lab) | !nzchar(lab), as.character(x$name), lab)
  }
  if (!is.null(estimate)) {
    return(data.frame(name = as.character(x$name), model = "Estimate",
                      estimate = as.numeric(x[[estimate]]),
                      low = as.numeric(x[[low]]),
                      high = as.numeric(x[[high]]),
                      p = if (is.null(p)) NA_real_ else as.numeric(x[[p]]),
                      is_header = if ("is_header" %in% names(x))
                        as.logical(x$is_header) else FALSE,
                      stringsAsFactors = FALSE))
  }

  blocks <- list()
  if (all(c("hr_uni", "uni_low", "uni_high") %in% names(x))) {
    blocks[["Univariable"]] <- data.frame(
      estimate = as.numeric(x$hr_uni), low = as.numeric(x$uni_low),
      high = as.numeric(x$uni_high),
      p = if ("p_uni" %in% names(x)) as.numeric(x$p_uni) else NA_real_)
  }
  if (all(c("hr_multi", "multi_low", "multi_high") %in% names(x)) &&
      !all(is.na(as.numeric(x$hr_multi)))) {
    blocks[["Multivariable"]] <- data.frame(
      estimate = as.numeric(x$hr_multi), low = as.numeric(x$multi_low),
      high = as.numeric(x$multi_high),
      p = if ("p_multi" %in% names(x)) as.numeric(x$p_multi) else NA_real_)
  }
  if (!length(blocks) && all(c("hr", "hr_low", "hr_high") %in% names(x))) {
    blocks[["Univariable"]] <- data.frame(
      estimate = as.numeric(x$hr), low = as.numeric(x$hr_low),
      high = as.numeric(x$hr_high),
      p = if ("p.value" %in% names(x)) as.numeric(x$p.value) else NA_real_)
  }
  if (!length(blocks) && all(c("estimate", "low", "high") %in% names(x))) {
    blocks[["Estimate"]] <- data.frame(
      estimate = as.numeric(x$estimate), low = as.numeric(x$low),
      high = as.numeric(x$high),
      p = if ("p.value" %in% names(x)) as.numeric(x$p.value) else NA_real_)
  }
  if (!length(blocks)) {
    stop(paste("Could not find estimate columns. Expected `hr`/`hr_low`/",
               "`hr_high`, `hr_uni`/`uni_low`/`uni_high`, or",
               "`estimate`/`low`/`high`.", sep = " "), call. = FALSE)
  }
  out <- do.call(rbind, lapply(names(blocks), function(m) {
    b <- blocks[[m]]
    data.frame(name = as.character(x$name), model = m, b,
               is_header = if ("is_header" %in% names(x))
                 as.logical(x$is_header) else FALSE,
               stringsAsFactors = FALSE)
  }))
  ## `facet_grid()` sorts the panels, and alphabetically "Multivariable" comes
  ## first. The panels are meant to be read in the order the data are built —
  ## the crude estimate, then the adjusted one — so the order is pinned here.
  out$model <- factor(out$model, levels = intersect(
    c("Univariable", "Multivariable", "Estimate"), unique(out$model)))
  out
}

#' Text annotation for one forest plot row
#'
#' @param est,low,high,p Numeric vectors.
#' @param digits Integer.
#' @param show_p Logical. Append the p-value.
#' @return Character vector of `"est (low-high)"` strings.
#' @keywords internal
.forest_label <- function(est, low, high, p, digits = 2L, show_p = FALSE) {
  f <- function(v) ifelse(is.finite(v), formatC(round(v, digits),
                                                format = "f",
                                                digits = digits), "-")
  out <- paste0(f(est), " (", f(low), "-", f(high), ")")
  if (isTRUE(show_p) && !all(is.na(p))) {
    out <- paste0(out, "  p", .fmt_p_vec(p))
  }
  ifelse(is.finite(est) | is.finite(low), out, "not estimable")
}

#' Format a vector of p-values
#'
#' @param p Numeric vector.
#' @return Character vector.
#' @keywords internal
.fmt_p_vec <- function(p) {
  out <- rep("", length(p))
  ok <- is.finite(p)
  out[ok & p < 0.001] <- "<0.001"
  mid <- ok & p >= 0.001
  out[mid] <- paste0("=", formatC(round(p[mid], 3), format = "f", digits = 3))
  out
}
