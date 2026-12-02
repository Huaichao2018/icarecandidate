#' Confusion matrix for a dichotomised indicator
#'
#' @description
#' Draws the 2 x 2 table behind a sensitivity and a specificity as a figure:
#' observed class down the side, predicted class across the top, each cell
#' carrying its count and its share of the observed row. Sensitivity and
#' specificity are read off the diagonal, and a composite and the
#' measurement it came from can be put side by side to see what the extra
#' arithmetic bought in patients rather than in area.
#'
#' @details
#' ## Why the number in the cell is not enough
#'
#' A cell count means nothing without the row total: 40 false positives is
#' good news out of 400 controls and a disaster out of 60. Each cell
#' therefore prints the count and, underneath, its share of the observed
#' row, and the fill encodes that share rather than the count — so the
#' diagonal is visually the sensitivity and the specificity, not a function
#' of how the cohort happened to be split between the two arms.
#'
#' ## Row and column totals
#'
#' The row totals are the group sizes, and they are what a reader needs to
#' convert a percentage back into a patient count. They are appended to the
#' row labels rather than drawn as a margin cell, because a table with its
#' margins inside it is a spreadsheet, not a figure.
#'
#' @param y Observed binary outcome: 0/1, logical, or a two-level factor, whose
#'   levels become the class labels.
#' @param pred Predicted binary class, 0/1, the same length as `y`. May also
#'   be a data.frame of such columns, in which case one panel is drawn per
#'   column and the column names title the panels.
#' @param labels Character vector of two labels for the classes, negative
#'   first. `NULL`, the default, takes the levels of `y` when it is a
#'   two-level factor and `c("Negative", "Positive")` otherwise.
#' @param row_lab,column_lab Axis titles.
#' @param digits Integer. Decimal places for the percentages.
#' @param palette Optional character vector of two colours, the light end and
#'   the dark end of the fill scale.
#' @param theme Optional ggplot2 theme. See [.plot_theme()].
#'
#' @return A `ggplot` object.
#'
#' @seealso [cutoff_diagnosis()], [plot_roc()]
#'
#' @examples
#' set.seed(41)
#' y <- rbinom(300, 1, 0.4)
#' s <- y + rnorm(300)
#' pred <- as.integer(s > 0.8)
#' plot_confusion(y, pred, labels = c("Control", "Case"))
#'
#' ## two candidates side by side
#' plot_confusion(y, data.frame(score = pred, noise = rbinom(300, 1, 0.4)))
#' @export
plot_confusion <- function(y, pred, labels = NULL,
                           row_lab = "Observed", column_lab = "Predicted",
                           digits = 1L, palette = NULL, theme = NULL) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is required for plotting.", call. = FALSE)
  }
  ## The class names are read off the outcome before it is turned into 0/1:
  ## a reader who passed the cohort factor already named the two classes, and
  ## "Negative / Positive" printed over "Control / UTUC" data would hide
  ## exactly the thing the figure is there to show.
  if (is.null(labels)) {
    labels <- if (is.factor(y) && length(levels(y)) == 2L) {
      levels(y)
    } else {
      c("Negative", "Positive")
    }
  }
  y <- .as_binary(y)
  if (!all(y[!is.na(y)] %in% c(0, 1))) {
    stop("`y` must contain only 0 and 1.", call. = FALSE)
  }
  if (length(labels) != 2L) {
    stop("`labels` must have two elements, negative class first.",
         call. = FALSE)
  }
  if (is.data.frame(pred) || is.matrix(pred)) {
    pred <- as.data.frame(pred)
    nms <- names(pred)
  } else {
    pred <- data.frame(prediction = if (is.numeric(pred)) as.numeric(pred)
                       else .as_binary(pred, "pred"), check.names = FALSE)
    nms <- names(pred)
  }
  if (nrow(pred) != length(y)) {
    stop(sprintf("`pred` has %d rows but `y` has %d values.",
                 nrow(pred), length(y)), call. = FALSE)
  }

  cls <- c(labels[1L], labels[2L])
  rows <- lapply(nms, function(nm) {
    p <- pred[[nm]]
    p <- if (is.numeric(p)) as.numeric(p) else .as_binary(p, nm)
    if (!all(p[!is.na(p)] %in% c(0, 1))) {
      stop(sprintf("Column `%s` of `pred` must contain only 0 and 1.", nm),
           call. = FALSE)
    }
    ok <- !is.na(y) & !is.na(p)
    tab <- table(factor(y[ok], levels = c(0, 1)),
                 factor(p[ok], levels = c(0, 1)))
    ## `as.data.frame()` on a table returns the class codes as characters,
    ## which silently turns every cell into the positive class once they are
    ## used as indices. The grid is built explicitly instead, in the same
    ## column-major order `as.vector()` reads the table out in.
    d <- data.frame(obs = rep(c(0, 1), times = 2L),
                    prd = rep(c(0, 1), each = 2L),
                    n = as.vector(tab), stringsAsFactors = FALSE)
    d$observed <- factor(cls[d$obs + 1L], levels = cls)
    d$predicted <- factor(cls[d$prd + 1L], levels = cls)
    tot <- tapply(d$n, d$observed, sum)
    d$share <- as.numeric(d$n) / as.numeric(tot[as.character(d$observed)])
    d$panel <- nm
    d
  })
  d <- do.call(rbind, rows)

  d$lab <- sprintf("%d\n(%.*f%%)", as.integer(d$n), as.integer(digits),
                   100 * d$share)
  ## dark text on the pale cells, white on the saturated ones, so that the
  ## numbers stay legible across the whole scale
  d$ink <- ifelse(d$share > 0.55, "white", "grey15")

  if (is.null(palette)) palette <- c("#F2F6F5", "#01665E")
  pal <- grDevices::colorRampPalette(palette)(100)

  ## The row totals are the same in every panel, because every panel is
  ## classifying the same patients; they are read off the first one.
  d0 <- d[d$panel == nms[1L], , drop = FALSE]
  n_row <- tapply(d0$n, d0$observed, sum)
  ylab2 <- stats::setNames(
    sprintf("%s (n = %d)", cls, as.integer(n_row[cls])), cls)

  p <- ggplot2::ggplot(d, ggplot2::aes(x = predicted, y = observed,
                                       fill = share)) +
    ggplot2::geom_tile(colour = "white", linewidth = 1.4) +
    ggplot2::geom_text(ggplot2::aes(label = lab, colour = ink), size = 3.1,
                       lineheight = 0.95) +
    ggplot2::scale_colour_identity() +
    ggplot2::scale_fill_gradientn(colours = pal, limits = c(0, 1),
                                  name = "Share of\nobserved row") +
    ggplot2::scale_y_discrete(limits = rev(cls), labels = ylab2) +
    ggplot2::labs(x = column_lab, y = row_lab) +
    ggplot2::coord_equal() +
    .plot_theme(theme) +
    ggplot2::theme(panel.grid = ggplot2::element_blank(),
                   axis.ticks = ggplot2::element_blank(),
                   axis.text = ggplot2::element_text(size = 9.5),
                   legend.position = "none")

  if (length(nms) > 1L) {
    d$panel <- factor(d$panel, levels = nms)
    p <- p + ggplot2::facet_wrap(~ panel) +
      ggplot2::theme(strip.background = ggplot2::element_rect(fill = "grey95",
                                                             colour = NA),
                     strip.text = ggplot2::element_text(face = "bold",
                                                        size = 9.5))
  }
  p
}
