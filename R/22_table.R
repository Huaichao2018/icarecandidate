#' Baseline characteristics table
#'
#' @description
#' Builds the "Table 1" that opens a clinical paper: one row per variable,
#' one column per group, a column of group comparisons, and a column naming
#' the test behind each p-value. Continuous variables are summarised as
#' mean (SD) or median (IQR), categorical variables as count (percentage
#' within the group).
#'
#' @details
#' ## Why the summary statistic is chosen per variable
#'
#' Reporting a mean and a standard deviation for a variable whose
#' distribution is skewed is the single most common way a baseline table
#' misleads its reader: the mean of a log-normal marker sits far above the
#' value most patients have. With `continuous = "auto"` (the default) each
#' variable is tested with a Shapiro-Wilk test and summarised as mean (SD)
#' only when normality is not rejected; otherwise it is summarised as median
#' (IQR). The p-value follows the same choice, so a median row is always
#' accompanied by a rank test rather than a t-test.
#'
#' Read the `test` column before quoting any p-value. Two rows of the same
#' table can legitimately be tested differently, and that is the intended
#' behaviour rather than an inconsistency.
#'
#' ## Categorical variables
#'
#' A column is treated as categorical when it is a factor, a character
#' vector or a logical, and also when it is numeric with fewer than
#' `max_levels` distinct values — a 0/1 stage indicator stored as a number
#' would otherwise be averaged into a meaningless "stage = 0.42". Percentages
#' are computed within each group column, so each column sums to 100%.
#'
#' @param data A data.frame of baseline variables.
#' @param group Either the name of a column in `data` holding the grouping
#'   variable, or a vector of group labels with one element per row of
#'   `data`. `NULL` (the default) produces a single `overall` column.
#' @param vars Optional character vector naming the variables to summarise.
#'   Defaults to every column except the grouping variable.
#' @param digits Integer. Decimal places used for means, standard deviations
#'   and quartiles.
#' @param continuous One of `"auto"` (the default), `"mean_sd"` or
#'   `"median_iqr"`. See Details.
#' @param max_levels Integer. A numeric column with at most this many distinct
#'   values is treated as categorical.
#' @param include_p Logical. Include the `p` and `test` columns. Ignored when
#'   `group` is `NULL`.
#'
#' @return A data.frame with character columns `variable`, `level`,
#'   `overall` (only when `group` is supplied), one column per group level,
#'   and, when applicable, `p` and `test`. Continuous variables occupy a
#'   single row with an empty `level`; categorical variables occupy one row
#'   per level. The result is already formatted for printing, so pass it
#'   straight to `knitr::kable()` or `write.csv()`.
#'
#' @export
#'
#' @examples
#' set.seed(1)
#' n <- 120
#' dat <- data.frame(
#'   age    = rnorm(n, 60, 9),
#'   bmi    = rlnorm(n, log(24), 0.2),
#'   sex    = sample(c("F", "M"), n, TRUE),
#'   stage  = sample(1:2, n, TRUE),
#'   group  = sample(c("Control", "Case"), n, TRUE)
#' )
#' table_one(dat, group = "group")
#'
#' ## one variable, forced onto a single summary statistic
#' table_one(dat, group = "group", vars = "bmi", continuous = "median_iqr")
table_one <- function(data, group = NULL, vars = NULL, digits = 2L,
                      continuous = c("auto", "mean_sd", "median_iqr"),
                      max_levels = 10L, include_p = TRUE) {
  data <- as.data.frame(data, stringsAsFactors = FALSE)
  continuous <- match.arg(continuous)
  digits <- as.integer(digits)
  if (!nrow(data)) stop("`data` has no rows.", call. = FALSE)

  gname <- NULL
  if (!is.null(group)) {
    if (length(group) == 1L && is.character(group) && group %in% names(data)) {
      gname <- group
      g <- data[[group]]
    } else if (length(group) == nrow(data)) {
      g <- group
    } else {
      stop("`group` must name a column of `data` or have one element per row.",
           call. = FALSE)
    }
    g <- as.factor(g)
    grp <- levels(g)
  } else {
    g <- NULL
    grp <- NULL
  }

  if (is.null(vars)) vars <- setdiff(names(data), gname)
  vars <- vars[vars %in% names(data)]
  if (!length(vars)) stop("No variables left to summarise.", call. = FALSE)

  rows <- list()
  for (vn in vars) {
    v <- data[[vn]]
    if (.is_cat(v, max_levels)) {
      rows[[length(rows) + 1L]] <- .table_one_cat(vn, v, g, grp, digits,
                                                  include_p)
    } else {
      rows[[length(rows) + 1L]] <- .table_one_cont(vn, v, g, grp, digits,
                                                   continuous, include_p)
    }
  }
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

#' Is a column categorical?
#'
#' Factors, characters and logicals always are. A numeric column is
#' categorical when it carries few enough distinct values that averaging it
#' would be meaningless — a 0/1 indicator stored as a number, most commonly.
#'
#' @param v A column.
#' @param max_levels Integer. Distinct-value ceiling for numeric columns.
#' @return `TRUE` or `FALSE`.
#' @keywords internal
.is_cat <- function(v, max_levels = 10L) {
  if (is.factor(v) || is.character(v) || is.logical(v)) return(TRUE)
  if (!is.numeric(v)) return(FALSE)
  length(unique(v[!is.na(v)])) <= max_levels
}

#' One Table 1 block for a continuous variable
#'
#' @param vn Character. Variable name.
#' @param v Numeric column.
#' @param g Factor of group labels, or `NULL`.
#' @param grp Character vector of group levels, or `NULL`.
#' @param digits Integer.
#' @param style One of `"auto"`, `"mean_sd"`, `"median_iqr"`.
#' @param include_p Logical.
#' @return A one-row data.frame.
#' @keywords internal
.table_one_cont <- function(vn, v, g, grp, digits, style, include_p) {
  v <- as.numeric(v)
  picked <- .pick_style(v, style)

  cells <- character(0)
  if (!is.null(g)) {
    cells <- c(.cont_cell(v, picked, digits),
               vapply(grp, function(lv) .cont_cell(v[g == lv], picked, digits),
                      character(1)))
  } else {
    cells <- .cont_cell(v, picked, digits)
  }

  row <- data.frame(variable = vn, level = "", stringsAsFactors = FALSE)
  row <- .add_cells(row, cells, if (is.null(g)) "overall" else c("overall", grp))
  if (include_p && !is.null(g)) {
    pv <- .p_cont(v, g, picked)
    row$p <- .fmt_p(pv[1])
    row$test <- pv[2]
  }
  row
}

#' One Table 1 block for a categorical variable
#'
#' @param vn Character. Variable name.
#' @param v Column.
#' @param g Factor of group labels, or `NULL`.
#' @param grp Character vector of group levels, or `NULL`.
#' @param digits Integer. Unused for counts, kept for a uniform signature.
#' @param include_p Logical.
#' @return A data.frame with one row per level of `v`.
#' @keywords internal
.table_one_cat <- function(vn, v, g, grp, digits, include_p) {
  v <- as.factor(v)
  lev <- levels(v)
  if (!length(lev)) lev <- "-"
  n_lev <- length(lev)
  cells <- matrix("", nrow = n_lev,
                  ncol = if (is.null(g)) 1L else length(grp) + 1L)
  for (i in seq_along(lev)) {
    k <- 1L
    cells[i, k] <- .cat_cell(v, lev[i], NULL)
    if (!is.null(g)) {
      for (j in seq_along(grp)) {
        k <- k + 1L
        cells[i, k] <- .cat_cell(v[g == grp[j]], lev[i], NULL)
      }
    }
  }
  row <- data.frame(variable = rep(vn, n_lev), level = lev,
                    stringsAsFactors = FALSE)
  row <- .add_cells(row, split(cells, col(cells)),
                    if (is.null(g)) "overall" else c("overall", grp))
  if (include_p && !is.null(g)) {
    pv <- .p_cat(v, g)
    row$p <- c(.fmt_p(pv[1]), rep("", n_lev - 1L))
    row$test <- c(pv[2], rep("", n_lev - 1L))
  }
  row
}

#' Attach formatted cell columns to a partially built row
#'
#' @param row data.frame of `variable` and `level`.
#' @param cells Character vector, matrix or split list of formatted strings.
#' @param nms Character vector of column names.
#' @return `row` with the cell columns appended.
#' @keywords internal
.add_cells <- function(row, cells, nms) {
  if (is.list(cells)) cells <- as.data.frame(cells, stringsAsFactors = FALSE)
  if (is.matrix(cells)) cells <- as.data.frame(cells, stringsAsFactors = FALSE)
  if (is.character(cells)) {
    cells <- as.data.frame(matrix(rep(cells, each = nrow(row)),
                                  nrow = nrow(row)),
                           stringsAsFactors = FALSE)
  }
  names(cells) <- nms
  cbind(row, cells)
}

#' Mean (SD) or median (IQR) for one vector
#'
#' @param v Numeric vector.
#' @param style One of `"mean_sd"`, `"median_iqr"`.
#' @param digits Integer.
#' @return A length-one character string.
#' @keywords internal
.cont_cell <- function(v, style, digits = 2L) {
  vv <- as.numeric(v)
  vv <- vv[is.finite(vv)]
  if (!length(vv)) return("-")
  if (length(vv) == 1L) return(.num(vv, digits))
  if (style == "mean_sd") {
    sdv <- stats::sd(vv)
    if (!is.finite(sdv)) return(.num(mean(vv), digits))
    sprintf("%s (%s)", .num(mean(vv), digits), .num(sdv, digits))
  } else {
    q <- stats::quantile(vv, c(0.25, 0.5, 0.75), names = FALSE)
    sprintf("%s (%s, %s)", .num(q[2], digits), .num(q[1], digits),
            .num(q[3], digits))
  }
}

#' Count (column percentage) for one level
#'
#' @param v Factor (or coercible) column, already subset if needed.
#' @param lev Character. Level to count.
#' @param unused Placeholder kept for signature symmetry.
#' @return A length-one character string.
#' @keywords internal
.cat_cell <- function(v, lev, unused = NULL) {
  v <- as.character(as.factor(v))
  v <- v[!is.na(v)]
  if (!length(v)) return("0 (0.0%)")
  n <- sum(v == lev)
  sprintf("%d (%.1f%%)", n, 100 * n / length(v))
}

#' Choose a summary style from the data
#'
#' @param v Numeric vector.
#' @param style `"auto"` or an explicit choice.
#' @return `"mean_sd"` or `"median_iqr"`.
#' @keywords internal
.pick_style <- function(v, style) {
  if (style != "auto") return(style)
  vv <- as.numeric(v)
  vv <- vv[is.finite(vv)]
  ## shapiro.test() is only defined for 3 <= n <= 5000
  if (length(vv) < 3L || length(vv) > 5000L) return("median_iqr")
  p <- try(stats::shapiro.test(vv)$p.value, silent = TRUE)
  if (inherits(p, "try-error") || !is.finite(p)) return("median_iqr")
  if (p > 0.05) "mean_sd" else "median_iqr"
}

#' Group comparison p-value for a continuous variable
#'
#' Two groups get a Welch t-test or a Wilcoxon rank-sum test; more than two
#' get one-way ANOVA or Kruskal-Wallis. The choice tracks the summary
#' statistic so that a table row reporting a median is never tested with a
#' test that assumes normality.
#'
#' @param v Numeric vector.
#' @param g Factor of group labels.
#' @param style One of `"mean_sd"`, `"median_iqr"`.
#' @return A length-two character vector: formatted p-value and test name.
#' @keywords internal
.p_cont <- function(v, g, style) {
  ok <- is.finite(v) & !is.na(g)
  v <- v[ok]; gg <- droplevels(as.factor(g[ok]))
  k <- nlevels(gg)
  if (k < 2L || length(v) < 3L) return(c(NA, NA))
  if (style == "mean_sd") {
    if (k == 2L) {
      tt <- try(stats::t.test(v ~ gg, var.equal = FALSE), silent = TRUE)
      if (!inherits(tt, "try-error")) return(c(tt$p.value, "t test"))
    } else {
      a <- try(stats::anova(stats::lm(v ~ gg)), silent = TRUE)
      if (!inherits(a, "try-error")) return(c(a[1L, "Pr(>F)"], "ANOVA"))
    }
  } else {
    if (k == 2L) {
      wt <- try(stats::wilcox.test(v ~ gg), silent = TRUE)
      if (!inherits(wt, "try-error")) return(c(wt$p.value, "Wilcoxon"))
    } else {
      kt <- try(stats::kruskal.test(v ~ gg), silent = TRUE)
      if (!inherits(kt, "try-error")) return(c(kt$p.value, "Kruskal-Wallis"))
    }
  }
  c(NA, NA)
}

#' Group comparison p-value for a categorical variable
#'
#' Chi-square by default, with Fisher's exact test substituted when any
#' expected count falls below five — which is where the chi-square
#' approximation stops being trustworthy.
#'
#' @param v Factor.
#' @param g Factor of group labels.
#' @return A length-two character vector: p-value and test name.
#' @keywords internal
.p_cat <- function(v, g) {
  ok <- !is.na(v) & !is.na(g)
  if (sum(ok) < 2L) return(c(NA, NA))
  tb <- table(droplevels(as.factor(v[ok])), droplevels(as.factor(g[ok])))
  if (nrow(tb) < 2L || ncol(tb) < 2L) return(c(NA, NA))
  ex <- try(stats::chisq.test(tb)$expected, silent = TRUE)
  if (!inherits(ex, "try-error") && any(ex < 5)) {
    ft <- try(stats::fisher.test(tb, workspace = 2e7), silent = TRUE)
    if (!inherits(ft, "try-error")) return(c(ft$p.value, "Fisher"))
  }
  ct <- try(stats::chisq.test(tb), silent = TRUE)
  if (!inherits(ct, "try-error")) return(c(ct$p.value, "Chi-square"))
  c(NA, NA)
}

#' Format a number to fixed decimals
#'
#' @param x Numeric.
#' @param digits Integer.
#' @return Character.
#' @keywords internal
.num <- function(x, digits = 2L) {
  if (!is.finite(x)) return("-")
  formatC(round(x, digits), format = "f", digits = digits)
}

#' Format a p-value the way a paper prints it
#'
#' Anything below 0.001 collapses to "<0.001" rather than being rendered as
#' a string of zeros that nobody reads.
#'
#' @param p Numeric, possibly `NA`.
#' @return Character.
#' @keywords internal
.fmt_p <- function(p) {
  if (is.null(p) || length(p) == 0L || is.na(p)) return("")
  if (!is.finite(p)) return("")
  if (p < 0.001) return("<0.001")
  formatC(round(p, 3), format = "f", digits = 3)
}
