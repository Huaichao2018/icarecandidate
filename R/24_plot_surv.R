#' Kaplan-Meier curves with a numbers-at-risk table
#'
#' @description
#' Draws the survival figure that a prognostic paper reports: step curves per
#' group with optional confidence bands and censoring marks, the log-rank
#' p-value, and, underneath, the number of patients still at risk at a series
#' of follow-up times.
#'
#' @details
#' ## Why the numbers at risk are not optional
#'
#' A Kaplan-Meier curve is only interpretable as far as the data reach. The
#' tail of the curve where five patients remain looks just as confident as
#' the part based on two hundred, and the only thing that tells the reader
#' which is which is the at-risk table underneath. Any paper that reports a
#' survival curve without it is asking the reader to trust the tail on faith.
#'
#' ## About the p-value
#'
#' The p-value comes from `survival::survdiff()`, the Mantel-Haenszel
#' log-rank test. It answers whether the curves differ anywhere, not whether
#' they differ at the time point you care about, and it says nothing about
#' the size of the difference — quote the median survival or the hazard ratio
#' alongside it.
#'
#' @param time Numeric vector of follow-up times.
#' @param status Event indicator, 0 for censored and 1 for an event.
#'   Logical and two-level factors are accepted.
#' @param group A vector of group labels with one element per patient, or a
#'   data.frame whose single column holds them. A numeric score is turned
#'   into a factor, so the integer score from [combine_score()] can be passed
#'   directly.
#' @param conf.int Logical. Draw the 95% confidence band.
#' @param censor Logical. Mark censoring times on the curves.
#' @param risk_table Logical. Draw the numbers-at-risk table beneath the
#'   curves. See Value.
#' @param median_line Logical. Draw a dotted reference line at 50% survival.
#' @param xlab,ylab Axis labels.
#' @param palette Optional character vector of colours, recycled over groups.
#' @param n_risk_breaks Integer. How many follow-up times to tabulate.
#' @param theme Optional ggplot2 theme applied to the figure. It reaches both
#'   panels, so a house style survives the at-risk table underneath the
#'   curves; the stripping of that table's axes and grid is applied afterwards
#'   and cannot be undone by the theme. See [.plot_theme()].
#' @param draw Logical. Draw the combined figure on the current device. Set to
#'   `FALSE` when the figure is being written by `ggplot2::ggsave()` or
#'   composed into a larger layout, so that it is not also painted on whatever
#'   device happens to be open.
#'
#' @return When `risk_table = FALSE`, a `ggplot` object, so the usual
#'   `+ theme()` and `ggplot2::ggsave()` work on it.
#'
#'   When `risk_table = TRUE`, a `grob` holding the two panels, which
#'   `ggplot2::ggsave()` and `grid::grid.draw()` accept exactly like a
#'   ggplot. The at-risk counts and the tests travel with it as attributes:
#'   `n_at_risk` (a data.frame of `time`, `strata` and `n`), `logrank` (a list
#'   of `statistic`, `df` and `p.value`) and `median` (a named numeric vector
#'   of median survival per group, `NA` where the curve never reaches 50%).
#'   It is returned invisibly, so a chunk that only calls the function still
#'   prints the figure once.
#'
#' @export
#'
#' @examples
#' set.seed(8)
#' n <- 180
#' lp <- rnorm(n)
#' time <- rexp(n, exp(lp))
#' status <- rbinom(n, 1, 0.75)
#'
#' ## a plain three-group curve
#' plot_km(time, status, cut(lp, breaks = 3))
#'
#' ## with the numbers at risk underneath
#' res <- plot_km(time, status, cut(lp, breaks = 3), risk_table = TRUE)
#' attr(res, "logrank")$p.value
#' res$median
plot_km <- function(time, status, group, conf.int = TRUE, censor = TRUE,
                    risk_table = FALSE, median_line = FALSE,
                    xlab = NULL, ylab = NULL, palette = NULL,
                    n_risk_breaks = 6L, theme = NULL, draw = TRUE) {
  if (!requireNamespace("survival", quietly = TRUE)) {
    stop("Package 'survival' is required.", call. = FALSE)
  }
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is required for plotting.", call. = FALSE)
  }

  dat <- data.frame(time = as.numeric(time), stringsAsFactors = FALSE)
  dat$status <- .as_event(status)
  dat$strata <- .km_group(group, length(time))
  dat <- dat[is.finite(dat$time) & !is.na(dat$status) & !is.na(dat$strata), ,
             drop = FALSE]
  if (nrow(dat) < 3L) stop("Fewer than three usable patients.", call. = FALSE)
  if (nlevels(dat$strata) < 1L) stop("No groups to plot.", call. = FALSE)

  fit <- survival::survfit(survival::Surv(time, status) ~ strata,
                           data = dat)
  lbl <- sub("^strata=", "", names(fit$strata))

  d <- data.frame(
    time     = fit$time,
    n.risk   = fit$n.risk,
    n.event  = fit$n.event,
    n.censor = fit$n.censor,
    surv     = fit$surv,
    lower    = fit$lower,
    upper    = fit$upper,
    strata   = rep(lbl, times = fit$strata),
    stringsAsFactors = FALSE
  )
  ## every curve starts at t = 0 with survival 1; survfit does not emit that
  ## row, and without it the first step begins mid-air
  n_start <- table(dat$strata)
  d0 <- data.frame(time = 0, n.risk = as.numeric(n_start[lbl]), n.event = 0,
                   n.censor = 0, surv = 1, lower = 1, upper = 1,
                   strata = lbl, stringsAsFactors = FALSE)
  d <- rbind(d0, d)
  d <- d[order(d$strata, d$time), , drop = FALSE]
  d$strata <- factor(d$strata, levels = lbl)

  p <- ggplot2::ggplot(d, ggplot2::aes(x = time, y = surv, colour = strata))
  ## set when a confidence band is actually added; the fill scale below is
  ## only useful -- and ggplot2 only silent -- if some layer maps `fill`
  has_band <- FALSE
  ## Whether a band can be drawn is a question about the intervals, not about
  ## every point: `survfit()` leaves the limits undefined at the last drop of
  ## each curve, because once every patient still at risk has had the event
  ## there is nothing left to estimate the upper tail from. Requiring all
  ## points to be finite therefore switched the band off for every data set
  ## that reached a complete follow-up -- silently, and even though
  ## `conf.int = TRUE` is the default. `.step_ribbon()` skips the undefined
  ## intervals and the band stops where the data do.
  if (isTRUE(conf.int)) {
    rb <- .step_ribbon(d)
    if (nrow(rb)) {
      ## `x` has to be mapped here as well as in the layers that inherit the
      ## plot's aesthetics: with `inherit.aes = FALSE` a ribbon carrying only
      ## `ymin` and `ymax` has no horizontal extent, and ggplot2 refuses to
      ## build it.
      p <- p + ggplot2::geom_ribbon(
        ggplot2::aes(x = time, ymin = lower, ymax = upper, fill = strata),
        data = rb, alpha = 0.15, colour = NA, inherit.aes = FALSE,
        na.rm = TRUE)
      has_band <- TRUE
    }
  }
  p <- p + ggplot2::geom_step(linewidth = 0.9, na.rm = TRUE)

  if (isTRUE(censor)) {
    dc <- d[d$n.censor > 0, , drop = FALSE]
    if (nrow(dc)) {
      p <- p + ggplot2::geom_point(data = dc,
                                   ggplot2::aes(x = time, y = surv,
                                                colour = strata),
                                   shape = 3, size = 1.6, stroke = 0.6,
                                   inherit.aes = FALSE)
    }
  }
  if (isTRUE(median_line)) {
    p <- p + ggplot2::geom_hline(yintercept = 0.5, linetype = "dotted",
                                 colour = "grey50", linewidth = 0.4)
  }
  ## the tick positions are fixed up front, because the at-risk table below
  ## has to be tabulated and drawn on exactly the same grid as the curves
  brk <- .km_breaks(dat$time, n_risk_breaks)
  p <- p +
    ggplot2::scale_y_continuous(limits = c(0, 1), expand = c(0, 0.01)) +
    ggplot2::scale_x_continuous(breaks = brk, expand = c(0, 0)) +
    ggplot2::labs(x = if (is.null(xlab)) "Time" else xlab,
                  y = if (is.null(ylab)) "Survival probability" else ylab,
                  colour = NULL, fill = NULL) +
    .plot_theme(theme) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
                   legend.position = "top")

  if (!is.null(palette)) {
    pal <- rep(palette, length.out = length(lbl))
    names(pal) <- lbl
    p <- p + ggplot2::scale_colour_manual(values = pal)
    ## A fill scale with nothing mapped to `fill` is not merely idle: ggplot2
    ## warns that its names share no levels with the data, which is a real
    ## warning about a non-problem and would send a careful user hunting for
    ## one.
    if (has_band) p <- p + ggplot2::scale_fill_manual(values = pal)
  }

  lr <- .km_logrank(dat)
  med <- .km_median(d)

  if (!isTRUE(risk_table)) {
    attr(p, "logrank") <- lr
    attr(p, "median") <- med
    return(p)
  }

  sm <- summary(fit, times = brk, extend = FALSE)
  nr <- data.frame(time = sm$time, n = sm$n.risk,
                   strata = sub("^strata=", "", as.character(sm$strata)),
                   stringsAsFactors = FALSE)
  nr$strata <- factor(nr$strata, levels = rev(lbl))
  ## the first and last counts sit on the panel edges, so centred text would
  ## spill over the axis; anchor them inside instead
  nr$hj <- ifelse(nr$time <= min(brk), 0, ifelse(nr$time >= max(brk), 1, 0.5))
  pt <- ggplot2::ggplot(nr, ggplot2::aes(x = time, y = strata)) +
    ggplot2::geom_text(ggplot2::aes(label = n, hjust = hj), size = 3.2) +
    ggplot2::scale_x_continuous(breaks = brk, expand = c(0, 0)) +
    ggplot2::labs(x = NULL, y = NULL) +
    .plot_theme(theme, default = ggplot2::theme_bw(base_size = 9)) +
    ## The at-risk table is a bare grid of counts. Anything the theme draws
    ## around it -- a panel border, axis lines, ticks -- would separate it from
    ## the curves it belongs to, so those are removed last and unconditionally.
    ggplot2::theme(panel.grid = ggplot2::element_blank(),
                   panel.border = ggplot2::element_blank(),
                   axis.line = ggplot2::element_blank(),
                   axis.ticks = ggplot2::element_blank(),
                   axis.text.x = ggplot2::element_blank(),
                   axis.text.y = ggplot2::element_text(
                     margin = ggplot2::margin(r = 8)),
                   plot.margin = grid::unit(c(2, 5.5, 2, 5.5), "pt"))

  ## Both panels must line up, and they do not by default: the survival plot
  ## carries a y axis of tick labels that the at-risk table does not, so the
  ## two panels start at different x positions. Widening each gtable to the
  ## maximum of the two column widths restores the alignment.
  g1 <- ggplot2::ggplotGrob(p)
  g2 <- ggplot2::ggplotGrob(pt)
  if (length(g1$widths) == length(g2$widths)) {
    wid <- grid::unit.pmax(g1$widths, g2$widths)
    g1$widths <- wid
    g2$widths <- wid
  }

  ## The two panels are composed into a single grob instead of being drawn
  ## here. Drawn as a side effect, the figure could not be saved with
  ## ggsave(), placed in a patchwork layout, or returned from a function --
  ## the function only worked when called at top level of a script, which is
  ## exactly where one stops calling it once figures move into a report.
  ## `draw = TRUE` still paints it on the current device and leaves the
  ## return value invisible, so a chunk that just calls the function behaves
  ## as it always did.
  wrap <- function(g, row) {
    grid::gTree(children = grid::gList(g),
                vp = grid::viewport(layout.pos.row = row))
  }
  out <- grid::gTree(
    children = grid::gList(wrap(g1, 1L), wrap(g2, 2L)),
    vp = grid::viewport(layout = grid::grid.layout(
      nrow = 2L, ncol = 1L, heights = grid::unit(c(0.78, 0.22), "npc"))),
    name = "km_with_risk_table")
  attr(out, "logrank") <- lr
  attr(out, "median") <- med
  attr(out, "n_at_risk") <- nr

  if (isTRUE(draw)) {
    grid::grid.newpage()
    grid::grid.draw(out)
  }
  invisible(out)
}

#' Coerce a grouping argument to a factor
#'
#' Accepts a plain vector or a one-column data.frame, which is what
#' [apply_cutoff()] and [combine_score()] return.
#'
#' @param group Vector or data.frame.
#' @param n Integer. Expected length.
#' @return A factor.
#' @keywords internal
.km_group <- function(group, n) {
  if (is.data.frame(group)) {
    if (ncol(group) != 1L) {
      stop("`group` must have exactly one column.", call. = FALSE)
    }
    group <- group[[1L]]
  }
  if (is.matrix(group)) {
    if (ncol(group) != 1L) {
      stop("`group` must have exactly one column.", call. = FALSE)
    }
    group <- group[, 1L]
  }
  if (length(group) != n) {
    stop(sprintf("`group` has length %d but there are %d patients.",
                 length(group), n), call. = FALSE)
  }
  as.factor(group)
}

#' Log-rank test across the plotted groups
#'
#' @param dat data.frame of `time`, `status` and `strata`.
#' @return A list of `statistic`, `df` and `p.value`; all `NA` if the test
#'   cannot be run (a single group, or no events).
#' @keywords internal
.km_logrank <- function(dat) {
  out <- list(statistic = NA_real_, df = NA_real_, p.value = NA_real_)
  if (nlevels(dat$strata) < 2L) return(out)
  sd <- try(survival::survdiff(survival::Surv(time, status) ~ strata,
                               data = dat), silent = TRUE)
  if (inherits(sd, "try-error")) return(out)
  chisq <- sd$chisq
  df <- sum(sd$obs > 0) - 1L
  if (!is.finite(chisq) || !is.finite(df) || df < 1L) return(out)
  list(statistic = chisq, df = df,
       p.value = stats::pchisq(chisq, df, lower.tail = FALSE))
}

#' Median survival per group, read off the curve
#'
#' The median is the first time the curve drops to 0.5 or below, which is how
#' `survival::summary.survfit()` defines it and avoids depending on the
#' restricted-mean machinery.
#'
#' @param d data.frame of `time`, `surv` and `strata`.
#' @return A named numeric vector, one element per group.
#' @keywords internal
.km_median <- function(d) {
  lv <- levels(d$strata)
  out <- vapply(lv, function(g) {
    z <- d[d$strata == g, , drop = FALSE]
    z <- z[order(z$time), , drop = FALSE]
    idx <- which(z$surv <= 0.5)
    if (!length(idx)) NA_real_ else z$time[idx[1L]]
  }, numeric(1))
  out
}

#' Follow-up times at which to tabulate the numbers at risk
#'
#' @param time Numeric vector of observed times.
#' @param n Integer. Target number of breaks.
#' @return A numeric vector of break points starting at 0.
#' @keywords internal
.km_breaks <- function(time, n = 6L) {
  mx <- max(time, na.rm = TRUE)
  if (!is.finite(mx) || mx <= 0) return(0)
  brk <- pretty(c(0, mx), n = max(2L, as.integer(n)))
  brk <- brk[brk >= 0 & brk <= mx]
  if (!length(brk) || brk[1L] > 0) brk <- c(0, brk)
  brk
}

#' Turn a step curve into a stepped ribbon
#'
#' A plain `geom_ribbon()` joins consecutive confidence limits with a slanted
#' line, which does not match the step function it is describing. Doubling
#' every point — holding the limit constant until the next time — produces a
#' ribbon whose edges follow the same steps as the curve.
#'
#' @param d data.frame of `time`, `lower`, `upper` and `strata`, sorted.
#' @return A data.frame of `time`, `lower`, `upper` and `strata`, with `strata`
#'   carrying the same levels as the input so that a manual fill scale matches
#'   it.
#' @keywords internal
.step_ribbon <- function(d) {
  lev <- levels(d$strata)
  parts <- lapply(lev, function(g) {
    z <- d[d$strata == g, , drop = FALSE]
    z <- z[order(z$time), , drop = FALSE]
    k <- nrow(z)
    if (k < 2L) return(NULL)
    tt <- numeric(0); lo <- numeric(0); up <- numeric(0)
    for (i in seq_len(k - 1L)) {
      ## An undefined limit at the start of an interval makes the whole
      ## interval undefined; that is the case at the final drop of a curve,
      ## where survfit() cannot estimate the tail.
      if (!is.finite(z$lower[i]) || !is.finite(z$upper[i])) next
      tt <- c(tt, z$time[i], z$time[i + 1L])
      lo <- c(lo, z$lower[i], z$lower[i])
      up <- c(up, z$upper[i], z$upper[i])
    }
    if (!length(tt)) return(NULL)
    data.frame(time = tt, lower = lo, upper = up,
               strata = factor(g, levels = lev), stringsAsFactors = FALSE)
  })
  parts <- parts[!vapply(parts, is.null, logical(1))]
  if (!length(parts)) {
    return(data.frame(time = numeric(0), lower = numeric(0),
                      upper = numeric(0),
                      strata = factor(character(0), levels = lev)))
  }
  do.call(rbind, parts)
}

#' Kaplan-Meier curves for several dichotomised candidates side by side
#'
#' @description
#' Draws one Kaplan-Meier panel per candidate, each split at its own cut
#' point, so that a composite and the measurements it was built from can be
#' compared the way a reader compares them: by looking at the curves. The
#' hazard ratio and the selection-corrected p-value are printed inside each
#' panel, which is the comparison a table of hazard ratios makes in numbers.
#'
#' @details
#' ## Why the panels are separate rather than overlaid
#'
#' Three dichotomised scores give six curves. Overlaid, the figure is a
#' tangle, and the colours would have to encode two things at once. Side by
#' side, each panel keeps the two-colour convention — low risk against high
#' risk — and the reader compares panels rather than within one.
#'
#' ## What is printed in the panel
#'
#' `hr` and its interval come from the cut table, and `p.perm` is preferred
#' over `p.value` when both are present. That choice is deliberate: the cut
#' point was chosen to maximise the log-rank statistic, so the nominal
#' p-value is optimistic and the permutation-corrected one is the number that
#' answers the question. When the table has neither, no annotation is drawn.
#'
#' @param x A data.frame of candidate scores, one column per candidate.
#' @param time Numeric follow-up times, one per row of `x`.
#' @param status Event indicator, 0/1.
#' @param cut A data.frame of cut points, as returned by
#'   [cutoff_survival()]: columns `name`, `cutoff` and `direction`, and
#'   optionally `hr`, `hr_low`, `hr_high`, `p.value` and `p.perm`.
#' @param label Optional named character vector of panel titles, keyed by the
#'   candidate name. Defaults to the name itself.
#' @param nrow Integer. Panels per row.
#' @param xlab,ylab Axis labels.
#' @param palette Optional character vector of two colours for the low and
#'   high group.
#' @param annotate Logical. Print the hazard ratio in each panel.
#' @param theme Optional ggplot2 theme. See [.plot_theme()].
#'
#' @return A `ggplot` object, facetted over candidates.
#'
#' @seealso [plot_km()], [cutoff_survival()], [plot_roc_time()]
#'
#' @examples
#' set.seed(31)
#' n <- 200
#' x <- data.frame(a = rnorm(n), b = rnorm(n))
#' x$ab <- x$a / (abs(x$b) + 1)
#' time <- rexp(n, exp(0.7 * x$a - 0.5 * x$b))
#' status <- rbinom(n, 1, 0.8)
#' ct <- cutoff_survival(x, time, status, n_perm = 20)
#' plot_km_compare(x, time, status, ct, nrow = 1)
#' @export
plot_km_compare <- function(x, time, status, cut, label = NULL, nrow = 1L,
                            xlab = "Time", ylab = "Survival probability",
                            palette = NULL, annotate = TRUE, theme = NULL) {
  if (!requireNamespace("survival", quietly = TRUE)) {
    stop("Package 'survival' is required.", call. = FALSE)
  }
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is required for plotting.", call. = FALSE)
  }
  cut <- as.data.frame(cut, stringsAsFactors = FALSE)
  if (!all(c("name", "cutoff", "direction") %in% names(cut))) {
    ## A named list of thresholds is the natural thing to try, and it is not
    ## enough: without `direction` the function cannot know which side of the
    ## threshold is the high-risk group.
    stop(paste0("`cut` must have columns `name`, `cutoff` and `direction`.\n",
                "  Use the data.frame returned by cutoff_survival(), which ",
                "also carries the\n  hazard ratio and the permutation ",
                "p-value that the panel prints."), call. = FALSE)
  }
  status <- .as_event(status)
  time <- as.numeric(time)
  grp <- apply_cutoff(x, cut)
  if (length(time) != nrow(grp)) {
    stop(sprintf("`time` has length %d but the cut table implies %d rows.",
                 length(time), nrow(grp)), call. = FALSE)
  }

  curves <- list(); notes <- list()
  for (i in seq_len(nrow(cut))) {
    nm <- as.character(cut$name[i])
    g <- factor(grp[[nm]], levels = c(0L, 1L),
                labels = c("Low risk", "High risk"))
    ok <- is.finite(time) & !is.na(status) & !is.na(g)
    if (sum(ok) < 5L || nlevels(droplevels(g[ok])) < 2L) next
    dat <- data.frame(time = time[ok], status = status[ok], g = droplevels(g[ok]))
    fit <- survival::survfit(survival::Surv(time, status) ~ g, data = dat)
    lbl <- sub("^g=", "", names(fit$strata))
    d <- data.frame(time = fit$time, surv = fit$surv,
                    g = rep(lbl, times = fit$strata),
                    stringsAsFactors = FALSE)
    d0 <- data.frame(time = 0, surv = 1, g = lbl, stringsAsFactors = FALSE)
    d <- rbind(d0, d)
    d <- d[order(d$g, d$time), , drop = FALSE]
    d$panel <- nm
    curves[[nm]] <- d

    if (isTRUE(annotate)) {
      txt <- .km_panel_note(cut[i, ])
      if (nzchar(txt)) {
        notes[[nm]] <- data.frame(
          panel = nm, x = max(dat$time, na.rm = TRUE),
          y = 0.045, label = txt, stringsAsFactors = FALSE)
      }
    }
  }
  if (!length(curves)) stop("No candidate could be plotted.", call. = FALSE)

  dd <- do.call(rbind, curves)
  tt <- if (is.null(label)) NULL else unname(label[names(curves)])
  lv <- if (is.null(tt) || any(is.na(tt))) names(curves) else tt
  dd$panel <- factor(dd$panel, levels = names(curves), labels = lv)
  dd$g <- factor(dd$g, levels = c("Low risk", "High risk"))

  p <- ggplot2::ggplot(dd, ggplot2::aes(x = time, y = surv, colour = g)) +
    ggplot2::geom_step(linewidth = 0.85, na.rm = TRUE) +
    ggplot2::scale_y_continuous(limits = c(0, 1), expand = c(0, 0.01)) +
    ggplot2::labs(x = xlab, y = ylab, colour = NULL) +
    ggplot2::facet_wrap(~ panel, nrow = as.integer(nrow)) +
    .plot_theme(theme) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
                   panel.grid.major.x = ggplot2::element_blank(),
                   legend.position = "top",
                   strip.background = ggplot2::element_rect(fill = "grey95",
                                                           colour = NA),
                   strip.text = ggplot2::element_text(face = "bold",
                                                      size = 9.5))

  if (length(notes)) {
    nd <- do.call(rbind, notes)
    nd$panel <- factor(nd$panel, levels = names(curves), labels = lv)
    ## A label on a bare panel is unreadable over the curves, so the
    ## annotation gets its own white card. A zero line width keeps the card
    ## from drawing a border the rest of the figure does not have.
    ## `linewidth` rather than `label.size`, which ggplot2 deprecated in
    ## 3.5.0; both are accepted at runtime but only one is silent.
    lab_args <- list(data = nd,
                     mapping = ggplot2::aes(x = x, y = y, label = label),
                     inherit.aes = FALSE, hjust = 1, vjust = 0, size = 2.9,
                     fill = "white", colour = "grey15",
                     label.padding = grid::unit(0.18, "lines"))
    if (utils::packageVersion("ggplot2") >= "3.5.0") {
      lab_args$linewidth <- 0
    } else {
      lab_args$label.size <- 0
    }
    p <- p + do.call(ggplot2::geom_label, lab_args)
  }

  if (is.null(palette)) palette <- c("#3C5488", "#E18727")
  pal <- rep(palette, length.out = 2L)
  names(pal) <- c("Low risk", "High risk")
  p + ggplot2::scale_colour_manual(values = pal)
}

#' One line of panel annotation for [plot_km_compare()]
#'
#' @param row One row of the cut table.
#' @return A character scalar, `""` when there is nothing to print.
#' @keywords internal
.km_panel_note <- function(row) {
  out <- character(0)
  if (all(c("hr", "hr_low", "hr_high") %in% names(row)) &&
      is.finite(as.numeric(row$hr))) {
    out <- c(out, sprintf("HR %.2f (%.2f-%.2f)",
                          as.numeric(row$hr), as.numeric(row$hr_low),
                          as.numeric(row$hr_high)))
  }
  pv <- NA_real_
  if ("p.perm" %in% names(row) && is.finite(as.numeric(row$p.perm))) {
    pv <- as.numeric(row$p.perm)
  } else if ("p.value" %in% names(row) && is.finite(as.numeric(row$p.value))) {
    pv <- as.numeric(row$p.value)
  }
  if (is.finite(pv)) out <- c(out, paste0("p", .fmt_p_vec(pv)))
  paste(out, collapse = "\n")
}
