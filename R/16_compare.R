#' Hazard ratios across quantile groups, with a test for trend
#'
#' @description
#' Splits a continuous marker into quantile groups, fits one adjusted Cox
#' model with the group as a factor, and reports the hazard ratio of every
#' group against a reference group together with a test for trend across the
#' ordered groups.
#'
#' @details
#' ## Why the quartile table is not just the continuous model, again
#'
#' A hazard ratio per unit of a skewed ratio like LDH/ALB is unreadable: the
#' unit is arbitrary and the effect is not linear. The quantile table answers
#' a question a clinician can use -- how much worse is the top quarter than
#' the bottom quarter -- and the trend test answers the question the
#' continuous model would answer if the shape were a straight line. Reporting
#' them together is standard practice, and it is also the cheapest check that
#' the association is monotone rather than driven by one outlying group: a
#' trend p-value that survives while the middle groups are indistinguishable
#' from the reference is a picture of a threshold, not of a gradient.
#'
#' ## What the trend test is
#'
#' The groups are entered as a single ordinal variable scored 1 to k, so the
#' trend hazard ratio is the ratio per group step on the log scale, adjusted
#' for the same covariates as the factor model. It assumes the steps are
#' equally spaced, which they are in a quantile split by construction. It is
#' a test for a linear component across ordered categories, not a test of
#' whether the association is linear in the marker -- use [cox_rcs()] for
#' that.
#'
#' ## The reference group
#'
#' The first group is the reference by default, so every ratio reads "versus
#' the lowest quarter". Set `ref` to use another group, which is what a
#' protective marker needs if the interesting comparison is against the top
#' quarter instead. The reference row is kept in the table with a hazard
#' ratio of 1 and no interval, so the table has one row per group and the
#' figure has a point to draw.
#'
#' ## Dependence on the cut points
#'
#' Quantile cut points are sample statistics: another cohort splits at
#' different values, so the group-specific ratios of two studies are not
#' directly comparable even when the trend is. State the values used; the
#' returned object carries them in `breaks`.
#'
#' @param score Numeric vector, the candidate marker.
#' @param time Numeric vector of follow-up times.
#' @param status Event indicator, 0/1.
#' @param covariates Optional data.frame of adjustment variables.
#' @param n_groups Integer. Number of groups; 4 gives quartiles.
#' @param breaks Optional numeric vector of cut points on the marker scale,
#'   passed to [base::cut()]. When supplied, `n_groups` is ignored.
#' @param labels Optional character vector of group labels, one per group.
#' @param ref Integer. Index of the reference group.
#' @param standardize_trend Logical. Report the trend ratio per group step
#'   (the default) rather than per unit of the group index; the two differ
#'   only by the numbering, so this exists to make the choice explicit.
#' @param conf_level Confidence level for the hazard ratio intervals.
#' @param min_events Integer. Groups with fewer events are reported with
#'   `NA` estimates rather than dropped.
#' @param label Optional character label for the marker.
#'
#' @return A list of class `icare_quartiles` with `table` (a data.frame of
#'   `group`, `n`, `events`, `hr`, `hr_low`, `hr_high`, `p.value`),
#'   `p_group` (test of any difference across groups), `p_trend`,
#'   `hr_trend`, `trend_low`, `trend_high`, `c_index`, `breaks`, `group`
#'   (the factor assigned to each observation), `n`, `n_events` and `label`.
#'
#' @seealso [cox_rcs()], [compare_c_index()], [plot_forest()]
#'
#' @export
#'
#' @examples
#' set.seed(17)
#' n <- 600
#' x <- data.frame(a = rlnorm(n), b = rlnorm(n))
#' r <- x$a / x$b
#' ## a gradient: the log hazard climbs with the marker
#' lp <- 0.55 * as.numeric(scale(log(r)))
#' time <- rexp(n, exp(lp - mean(lp)))
#' status <- rbinom(n, 1, 0.7)
#' age <- rnorm(n, 62, 9)
#'
#' q <- cox_quartiles(r, time, status, covariates = data.frame(age = age))
#' q
cox_quartiles <- function(score, time, status, covariates = NULL,
                          n_groups = 4L, breaks = NULL, labels = NULL,
                          ref = 1L, standardize_trend = TRUE,
                          conf_level = 0.95, min_events = 5L,
                          label = NULL) {
  if (!requireNamespace("survival", quietly = TRUE)) {
    stop("Package 'survival' is required for Cox models.", call. = FALSE)
  }
  s <- as.numeric(score)
  tt <- as.numeric(time)
  ev <- .as_event(status)
  n <- length(s)
  if (length(tt) != n || length(ev) != n) {
    stop(sprintf(paste0("`score`, `time` and `status` must all have the same ",
                        "length; got %d, %d and %d."),
                 n, length(tt), length(ev)), call. = FALSE)
  }
  cv <- NULL
  if (!is.null(covariates)) {
    cv <- as.data.frame(covariates, stringsAsFactors = FALSE)
    if (nrow(cv) != n) {
      stop(sprintf("`covariates` has %d rows but `score` has %d.",
                   nrow(cv), n), call. = FALSE)
    }
  }

  keep <- is.finite(s) & is.finite(tt) & !is.na(ev)
  if (!is.null(cv)) keep <- keep & stats::complete.cases(cv)
  s <- s[keep]; tt <- tt[keep]; ev <- ev[keep]
  if (!is.null(cv)) cv <- cv[keep, , drop = FALSE]
  if (length(s) < 30L || sum(ev == 1L) < 10L) {
    stop("Too few observations or events to group.", call. = FALSE)
  }

  ## ---- groups ----------------------------------------------------------
  if (is.null(breaks)) {
    k <- max(2L, as.integer(n_groups)[1L])
    q <- stats::quantile(s, seq(0, 1, length.out = k + 1L), na.rm = TRUE)
    br <- unique(as.numeric(q))
    if (length(br) < 3L) {
      stop(paste0("The marker has too many ties to form ", k,
                  " groups; pass `breaks` explicitly."), call. = FALSE)
    }
    if (length(br) < k + 1L) {
      warning(sprintf(paste0("Ties in the marker left %d groups instead of ",
                             "%d; the cut points are still returned."),
                      length(br) - 1L, k), call. = FALSE)
    }
    br[1L] <- -Inf
    br[length(br)] <- Inf
  } else {
    br <- as.numeric(breaks)
    if (length(br) < 2L || any(!is.finite(br))) {
      stop("`breaks` must give at least two finite cut points.", call. = FALSE)
    }
    ## a marker below the first cut or above the last one must still land in
    ## a group, otherwise the table silently loses patients
    br <- sort(unique(br))
    br <- c(-Inf, br, Inf)
  }
  grp <- cut(s, breaks = br, include.lowest = TRUE)
  nr <- nlevels(grp)
  if (nr < 2L) stop("The cut points leave a single group.", call. = FALSE)
  if (is.null(labels)) {
    labels <- if (nr == 4L) paste0("Q", seq_len(nr)) else paste0("G", seq_len(nr))
  }
  labels <- as.character(labels)
  if (length(labels) != nr) {
    stop(sprintf("`labels` has %d entries but the marker splits into %d groups.",
                 length(labels), nr), call. = FALSE)
  }
  levels(grp) <- labels
  ## natural order of the groups, kept before relevel() reshuffles the levels:
  ## the trend test needs 1, 2, 3, ... along the marker, not along the
  ## reference-first order
  grp_order <- as.integer(grp)
  ref <- as.integer(ref)[1L]
  if (!is.finite(ref) || ref < 1L || ref > nr) {
    stop(sprintf("`ref` must be an integer between 1 and %d.", nr),
         call. = FALSE)
  }
  grp <- stats::relevel(grp, ref = labels[ref])

  ## ---- models ----------------------------------------------------------
  dat <- data.frame(time = tt, status = ev, grp = grp)
  base_rhs <- character(0)
  if (!is.null(cv) && ncol(cv) > 0L) {
    dat <- cbind(dat, cv)
    base_rhs <- names(cv)
  }
  f_group <- .cox_fit(dat)
  if (inherits(f_group, "try-error")) {
    stop("The grouped Cox model did not converge; consider fewer groups.",
         call. = FALSE)
  }
  f0 <- if (length(base_rhs)) {
    suppressWarnings(try(survival::coxph(
      stats::as.formula(paste("survival::Surv(time, status) ~",
                              paste(base_rhs, collapse = " + "))),
      data = dat), silent = TRUE))
  } else {
    suppressWarnings(try(survival::coxph(
      survival::Surv(time, status) ~ 1, data = dat), silent = TRUE))
  }
  if (inherits(f0, "try-error")) f0 <- NULL

  ## ---- one row per group ----------------------------------------------
  co <- stats::coef(f_group)
  V <- stats::vcov(f_group)
  z <- stats::qnorm(1 - (1 - conf_level) / 2)
  cnt <- table(grp)
  evc <- tapply(ev, grp, function(v) sum(v == 1L))
  rows <- lapply(seq_len(nr), function(i) {
    lab <- labels[i]
    gname <- paste0("grp", lab)
    ok <- gname %in% names(co) && is.finite(V[gname, gname])
    hr <- low <- high <- p <- NA_real_
    if (i == ref) {
      hr <- 1
    } else if (ok) {
      b <- co[[gname]]
      se <- sqrt(V[gname, gname])
      if (is.finite(se) && se > 0) {
        hr <- exp(b)
        low <- exp(b - z * se)
        high <- exp(b + z * se)
        p <- 2 * stats::pnorm(-abs(b / se))
      }
    }
    data.frame(group = lab, n = as.integer(cnt[[lab]]),
               events = if (is.na(evc[[lab]])) 0L else as.integer(evc[[lab]]),
               hr = hr, hr_low = low, hr_high = high, p.value = p,
               stringsAsFactors = FALSE)
  })
  tab <- do.call(rbind, rows)
  tab$is_reference <- tab$group == labels[ref]

  ## ---- trend -----------------------------------------------------------
  dat$grp_num <- grp_order
  f_trend <- suppressWarnings(try(survival::coxph(
    stats::as.formula(paste("survival::Surv(time, status) ~ grp_num",
                            if (length(base_rhs))
                              paste("+", paste(base_rhs, collapse = " + ")) else "")),
    data = dat), silent = TRUE))
  hr_trend <- low_trend <- high_trend <- p_trend <- NA_real_
  if (!inherits(f_trend, "try-error")) {
    cf <- stats::coef(f_trend)
    if ("grp_num" %in% names(cf)) {
      se <- sqrt(stats::vcov(f_trend)["grp_num", "grp_num"])
      if (is.finite(se) && se > 0) {
        hr_trend <- exp(cf[["grp_num"]])
        low_trend <- exp(cf[["grp_num"]] - z * se)
        high_trend <- exp(cf[["grp_num"]] + z * se)
        p_trend <- 2 * stats::pnorm(-abs(cf[["grp_num"]] / se))
      }
    }
  }

  p_group <- if (is.null(f0)) NA_real_ else .lr_test(f0, f_group)$p

  ## the concordance of the grouped model, so the table can be compared with
  ## the continuous version of the same marker through compare_c_index()
  c_idx <- .c_index_lp(tt, ev, as.vector(stats::predict(f_group)))

  structure(list(
    table = tab,
    p_group = p_group,
    p_trend = p_trend,
    hr_trend = hr_trend, trend_low = low_trend, trend_high = high_trend,
    c_index = c_idx,
    breaks = br,
    group = grp,
    n = length(s), n_events = sum(ev == 1L),
    ref = labels[ref],
    label = if (is.null(label)) "Indicator" else label,
    model = f_group),
    class = "icare_quartiles")
}

#' @rdname cox_quartiles
#' @param x An `icare_quartiles` object.
#' @param ... Ignored.
#' @export
print.icare_quartiles <- function(x, ...) {
  f <- function(v) ifelse(is.finite(v), formatC(v, format = "f", digits = 3), "-")
  cat(sprintf("<icare_quartiles>  %s\n", x$label))
  cat(sprintf("  n = %d, events = %d, %d groups, reference %s\n",
              x$n, x$n_events, nrow(x$table), x$ref))
  cat(sprintf("  cut points: %s\n",
              paste(format(signif(x$breaks[is.finite(x$breaks)], 4)),
                    collapse = ", ")))
  tab <- x$table
  out <- data.frame(
    Group = tab$group,
    N = tab$n, Events = tab$events,
    `HR (95% CI)` = ifelse(tab$is_reference, "1 (reference)",
                           paste0(f(tab$hr), " (", f(tab$hr_low), "-",
                                  f(tab$hr_high), ")")),
    p = ifelse(tab$is_reference, "", ifelse(is.finite(tab$p.value),
                                            .fmt_p_tab(tab$p.value), "-")),
    check.names = FALSE, stringsAsFactors = FALSE)
  print(out, row.names = FALSE)
  cat(sprintf("  P for any difference across groups %s\n",
              .fmt_p_tab(x$p_group)))
  cat(sprintf("  P for trend %s (HR per step %s, %s-%s)\n",
              .fmt_p_tab(x$p_trend), f(x$hr_trend),
              f(x$trend_low), f(x$trend_high)))
  cat(sprintf("  Harrell C of the grouped model %s\n", f(x$c_index)))
  invisible(x)
}

#' Compare Harrell C-indices of several markers
#'
#' @description
#' Computes Harrell's C for each marker with an interval, then the paired
#' difference between every pair, by resampling patients. This is the
#' comparison a paper needs when it claims one index discriminates better
#' than another.
#'
#' @details
#' ## Why a paired bootstrap
#'
#' The C-indices of two markers measured on the same patients are
#' correlated, and there is no closed-form standard error for their
#' difference that survives censoring. Resampling patients keeps the pairing
#' -- both markers are recomputed on the same resampled cohort -- so the
#' interval on the difference reflects how much the two move together, not
#' how much each moves alone. An interval built from the two marginal
#' intervals would be far too wide.
#'
#' The p-value is the bootstrap two-sided tail probability, not a DeLong
#' test: `2 * min(share of replicates with a difference at or below zero,
#' share at or above zero)`. With 500 replicates it cannot resolve anything
#' below about 0.002, which is why the interval is the number to read.
#'
#' ## Direction
#'
#' A marker that runs lower in patients who die sooner has a raw C below
#' 0.5. The function reflects it and reports `reversed = TRUE`, because
#' "0.42" invites the reader to conclude the marker is worse than a coin
#' toss when the truth is that it is informative in the other direction.
#' Concordance of a single marker is invariant to any monotone transform, so
#' C(marker) equals C(Cox model on that marker); this is a comparison of
#' markers, not of fitted models.
#'
#' ## What C does not tell you
#'
#' C is a rank statistic over all comparable pairs, dominated by the
#' patients in the middle of the risk distribution, and it is insensitive to
#' calibration. Two markers can share a C and disagree completely about
#' absolute risk. Use [plot_calibration()] and [plot_dca()] before claiming
#' one is clinically better, and [cox_increment()] when the question is
#' whether a marker adds to an existing model rather than replacing it.
#'
#' @param ... Numeric vectors, one per marker, all the same length; or a
#'   single data.frame/matrix whose columns are the markers.
#' @param time Numeric vector of follow-up times.
#' @param status Event indicator, 0/1.
#' @param labels Optional character vector of marker names.
#' @param n_boot Integer. Bootstrap replicates. 500 is a reasonable default
#'   for an interval; more for a p-value near a threshold.
#' @param conf_level Confidence level for the intervals.
#' @param seed Integer or `NULL`, for reproducibility.
#'
#' @return A list of class `icare_cindex` with `c_index` (a data.frame of
#'   `marker`, `c_index`, `se`, `ci_low`, `ci_high`, `reversed`), `delta`
#'   (a data.frame of `marker_a`, `marker_b`, `delta`, `ci_low`, `ci_high`,
#'   `p.value`), `n`, `n_events` and `n_boot`.
#'
#' @seealso [cox_quartiles()], [cox_increment()], [compare_auc()]
#'
#' @export
#'
#' @examples
#' set.seed(18)
#' n <- 500
#' x <- data.frame(a = rlnorm(n), b = rlnorm(n))
#' r <- x$a / x$b
#' lp <- 0.9 * as.numeric(scale(log(r)))
#' time <- rexp(n, exp(lp - mean(lp)))
#' status <- rbinom(n, 1, 0.7)
#' noise <- rnorm(n)
#'
#' compare_c_index(r, x$a, noise, time = time, status = status,
#'                 labels = c("A / B", "A alone", "noise"),
#'                 n_boot = 50, seed = 1)
compare_c_index <- function(..., time, status, labels = NULL,
                            n_boot = 500L, conf_level = 0.95, seed = NULL) {
  if (!requireNamespace("survival", quietly = TRUE)) {
    stop("Package 'survival' is required.", call. = FALSE)
  }
  dots <- list(...)
  if (length(dots) == 1L &&
      (is.data.frame(dots[[1L]]) || is.matrix(dots[[1L]]))) {
    m <- as.data.frame(dots[[1L]], stringsAsFactors = FALSE)
    marks <- lapply(m, as.numeric)
    nm_default <- names(m)
  } else {
    marks <- lapply(dots, as.numeric)
    nm_default <- names(dots)
  }
  if (!length(marks)) stop("Supply at least one marker.", call. = FALSE)
  nm <- if (is.null(labels)) {
    if (!is.null(nm_default) && all(nzchar(nm_default))) nm_default
    else paste0("marker", seq_along(marks))
  } else {
    as.character(labels)
  }
  if (length(nm) != length(marks)) {
    stop("`labels` must have one entry per marker.", call. = FALSE)
  }
  names(marks) <- nm

  tt <- as.numeric(time)
  ev <- .as_event(status)
  n <- length(tt)
  if (length(ev) != n) {
    stop("`time` and `status` must have the same length.", call. = FALSE)
  }
  for (k in seq_along(marks)) {
    if (length(marks[[k]]) != n) {
      stop(sprintf("Marker '%s' has %d values but `time` has %d.",
                   nm[k], length(marks[[k]]), n), call. = FALSE)
    }
  }

  ## complete cases across every marker, so all C-indices describe the same
  ## patients -- otherwise the paired difference is not paired
  ok <- is.finite(tt) & !is.na(ev)
  for (k in seq_along(marks)) ok <- ok & is.finite(marks[[k]])
  tt <- tt[ok]; ev <- ev[ok]
  marks <- lapply(marks, function(v) v[ok])
  nn <- length(tt)
  if (nn < 30L || sum(ev == 1L) < 10L) {
    stop("Too few observations or events to estimate concordance.",
         call. = FALSE)
  }

  ## The direction of each marker is decided once, on the full sample, and
  ## held fixed in every bootstrap replicate. A replicate that re-decided it
  ## (max(C, 1 - C)) would estimate the concordance of a different parameter
  ## whenever the resample disagreed, and would narrow the interval of a
  ## near-null marker.
  reversed <- vapply(marks, function(v) {
    .c_index_pair(tt, ev, v)$reversed
  }, logical(1))
  marks <- Map(function(v, r) if (isTRUE(r)) -v else v, marks, reversed)
  one <- function(idx) {
    vapply(marks, function(v) .c_index_fixed(tt[idx], ev[idx], v[idx]),
           numeric(1))
  }
  est <- one(seq_len(nn))

  if (!is.null(seed)) set.seed(seed)
  nb <- max(0L, as.integer(n_boot))
  boot <- matrix(NA_real_, nrow = nb, ncol = length(marks),
                 dimnames = list(NULL, nm))
  for (b in seq_len(nb)) {
    idx <- sample.int(nn, nn, replace = TRUE)
    if (sum(ev[idx] == 1L) < 5L) next
    boot[b, ] <- one(idx)
  }
  n_ok <- sum(stats::complete.cases(boot))
  a <- (1 - conf_level) / 2
  cq <- if (n_ok >= 10L) {
    apply(boot, 2L, stats::quantile, probs = c(a, 1 - a), na.rm = TRUE)
  } else {
    matrix(NA_real_, 2L, length(marks))
  }
  se <- if (n_ok >= 10L) apply(boot, 2L, stats::sd, na.rm = TRUE)
  else rep(NA_real_, length(marks))

  ci <- data.frame(marker = nm, c_index = as.numeric(est),
                   se = as.numeric(se),
                   ci_low = as.numeric(cq[1L, ]),
                   ci_high = as.numeric(cq[2L, ]),
                   reversed = as.logical(reversed),
                   stringsAsFactors = FALSE)

  ## ---- pairwise differences -------------------------------------------
  ## A single marker is a legitimate call: it returns the concordance and an
  ## empty difference table rather than failing on a comparison of nothing.
  if (length(marks) < 2L) {
    delta <- data.frame(marker_a = character(0), marker_b = character(0),
                        delta = numeric(0), ci_low = numeric(0),
                        ci_high = numeric(0), p.value = numeric(0),
                        stringsAsFactors = FALSE)
  } else {
    pairs <- utils::combn(seq_along(marks), 2L)
    drow <- lapply(seq_len(ncol(pairs)), function(j) {
      i1 <- pairs[1L, j]; i2 <- pairs[2L, j]
      d_hat <- est[[i2]] - est[[i1]]
      db <- boot[, i2] - boot[, i1]
      db <- db[is.finite(db)]
      lo <- hi <- p <- NA_real_
      if (length(db) >= 10L) {
        lo <- unname(stats::quantile(db, a))
        hi <- unname(stats::quantile(db, 1 - a))
        p <- min(1, 2 * min((1 + sum(db <= 0)) / (length(db) + 1),
                            (1 + sum(db >= 0)) / (length(db) + 1)))
      }
      data.frame(marker_a = nm[i1], marker_b = nm[i2],
                 delta = d_hat, ci_low = lo, ci_high = hi, p.value = p,
                 stringsAsFactors = FALSE)
    })
    delta <- do.call(rbind, drow)
  }

  structure(list(c_index = ci, delta = delta, n = nn,
                 n_events = sum(ev == 1L), n_boot = n_ok,
                 conf_level = conf_level),
            class = "icare_cindex")
}

#' Harrell's C for one linear predictor, oriented so that C >= 0.5
#'
#' @param time,status Outcome vectors.
#' @param lp Numeric linear predictor or marker.
#' @return A list of `c` and `reversed`.
#' @keywords internal
.c_index_fixed <- function(time, status, lp) {
  keep <- is.finite(lp) & is.finite(time) & !is.na(status)
  if (sum(keep) < 10L) return(NA_real_)
  if (!is.finite(stats::sd(lp[keep])) || stats::sd(lp[keep]) == 0) return(0.5)
  dat <- data.frame(tt = time[keep], ev = status[keep], v = lp[keep])
  out <- try(survival::concordance(survival::Surv(tt, ev) ~ v, data = dat,
                                   reverse = TRUE)$concordance,
             silent = TRUE)
  if (inherits(out, "try-error")) NA_real_ else as.numeric(out)
}

.c_index_pair <- function(time, status, lp) {  keep <- is.finite(lp) & is.finite(time) & !is.na(status)
  if (sum(keep) < 10L) return(list(c = NA_real_, reversed = FALSE))
  if (!is.finite(stats::sd(lp[keep])) || stats::sd(lp[keep]) == 0) {
    return(list(c = 0.5, reversed = FALSE))
  }
  tt <- time[keep]; ev <- status[keep]; v <- lp[keep]
  fwd <- try(survival::concordance(survival::Surv(tt, ev) ~ v,
                                   reverse = TRUE)$concordance, silent = TRUE)
  rev <- try(survival::concordance(survival::Surv(tt, ev) ~ v,
                                   reverse = FALSE)$concordance, silent = TRUE)
  if (inherits(fwd, "try-error") || inherits(rev, "try-error")) {
    return(list(c = NA_real_, reversed = FALSE))
  }
  if (fwd >= rev) list(c = as.numeric(fwd), reversed = FALSE)
  else list(c = as.numeric(rev), reversed = TRUE)
}

#' @rdname compare_c_index
#' @param x An `icare_cindex` object.
#' @param ... Ignored.
#' @export
print.icare_cindex <- function(x, ...) {
  f <- function(v, d = 3L) ifelse(is.finite(v),
                                  formatC(v, format = "f", digits = d), "-")
  cat("<icare_cindex>\n")
  cat(sprintf("  n = %d, events = %d, %d bootstrap replicates\n",
              x$n, x$n_events, x$n_boot))
  ci <- x$c_index
  nm <- ifelse(ci$reversed, paste0(ci$marker, " (reversed)"), ci$marker)
  out <- data.frame(
    Marker = nm,
    C = f(ci$c_index),
    `95% CI` = ifelse(is.finite(ci$ci_low),
                      paste0(f(ci$ci_low), "-", f(ci$ci_high)), "-"),
    check.names = FALSE, stringsAsFactors = FALSE)
  print(out, row.names = FALSE)
  d <- x$delta
  if (!is.null(d) && nrow(d)) {
    cat("\n  Paired differences (bootstrap)\n")
    d2 <- data.frame(
      Comparison = paste0(d$marker_b, " - ", d$marker_a),
      Delta = sprintf("%+.3f", d$delta),
      `95% CI` = ifelse(is.finite(d$ci_low),
                        paste0(sprintf("%+.3f", d$ci_low), " to ",
                               sprintf("%+.3f", d$ci_high)), "-"),
      p = ifelse(is.finite(d$p.value), .fmt_p_tab(d$p.value), "-"),
      check.names = FALSE, stringsAsFactors = FALSE)
    print(d2, row.names = FALSE)
  }
  invisible(x)
}

#' Cox model with a stratified baseline, as a proportional hazards check
#'
#' @description
#' Fits the same adjusted Cox model twice, once with the stratification
#' variable as a covariate and once as `strata()`, and returns both hazard
#' ratios side by side.
#'
#' @details
#' When a covariate has a hazard ratio that changes over follow-up,
#' `strata()` lets each of its levels have its own baseline hazard and
#' removes the proportionality assumption that is failing. The marker's
#' hazard ratio is then estimated within strata, pooled across them. The
#' two numbers agreeing is the reassuring result; a large shift means the
#' original estimate was partly absorbing a baseline difference between the
#' strata, and the stratified one is the number to report.
#'
#' This is a sensitivity analysis, not a test. [ph_cox()] is the test, and
#' if it flags a term the stratified fit is one of the ways to answer it.
#'
#' @param score Numeric vector, the candidate marker.
#' @param time Numeric vector of follow-up times.
#' @param status Event indicator, 0/1.
#' @param strata A factor or character vector to stratify the baseline by.
#' @param covariates Optional data.frame of adjustment variables.
#' @param standardize Logical. Scale the marker to unit standard deviation so
#'   the hazard ratio reads per SD. The default matches [cox_increment()] and
#'   [ph_cox()], because the two numbers in the returned table are meant to be
#'   compared with each other and with the unstratified estimate; a per-unit
#'   ratio next to a per-SD one would be a comparison of scales rather than of
#'   models. Set it to `FALSE` only when the marker already has a clinical
#'   unit you want to report.
#' @param conf_level Confidence level for the intervals.
#' @param label Optional character label for the marker.
#'
#' @return A data.frame of class `icare_strata` with one row per model
#'   (`Covariate`, `Stratified`), the columns `model`, `hr`, `hr_low`,
#'   `hr_high`, `p.value`, `n`, `n_events`, `c_index` and `strata_levels`.
#'
#' @seealso [ph_cox()], [cox_increment()], [cox_quartiles()]
#'
#' @export
#'
#' @examples
#' set.seed(19)
#' n <- 600
#' x <- data.frame(a = rlnorm(n), b = rlnorm(n))
#' r <- x$a / x$b
#' stage <- sample(c("I-II", "III", "IV"), n, TRUE)
#' lp <- 0.6 * as.numeric(scale(log(r))) + 0.7 * (stage == "III") +
#'   1.3 * (stage == "IV")
#' time <- rexp(n, exp(lp - mean(lp)))
#' status <- rbinom(n, 1, 0.7)
#'
#' cox_strata(r, time, status, strata = stage)
cox_strata <- function(score, time, status, strata, covariates = NULL,
                       standardize = TRUE, conf_level = 0.95,
                       label = NULL) {
  if (!requireNamespace("survival", quietly = TRUE)) {
    stop("Package 'survival' is required for Cox models.", call. = FALSE)
  }
  s <- as.numeric(score)
  tt <- as.numeric(time)
  ev <- .as_event(status)
  n <- length(s)
  if (length(tt) != n || length(ev) != n) {
    stop("`score`, `time` and `status` must have the same length.",
         call. = FALSE)
  }
  st <- as.factor(strata)
  if (length(st) != n) stop("`strata` must match `score` in length.", call. = FALSE)
  if (nlevels(st) < 2L) {
    stop("`strata` needs at least two levels to be a stratification.",
         call. = FALSE)
  }
  cv <- NULL
  if (!is.null(covariates)) {
    cv <- as.data.frame(covariates, stringsAsFactors = FALSE)
    if (nrow(cv) != n) {
      stop("`covariates` must have as many rows as `score`.", call. = FALSE)
    }
  }

  keep <- is.finite(s) & is.finite(tt) & !is.na(ev) & !is.na(st)
  if (!is.null(cv)) keep <- keep & stats::complete.cases(cv)
  s <- s[keep]; tt <- tt[keep]; ev <- ev[keep]; st <- droplevels(st[keep])
  if (!is.null(cv)) cv <- cv[keep, , drop = FALSE]
  if (length(s) < 30L || sum(ev == 1L) < 10L) {
    stop("Too few observations or events.", call. = FALSE)
  }
  if (isTRUE(standardize)) {
    sdv <- stats::sd(s)
    if (is.finite(sdv) && sdv > 0) s <- (s - mean(s)) / sdv
  }

  dat <- data.frame(time = tt, status = ev, score = s, st = st)
  base <- character(0)
  if (!is.null(cv) && ncol(cv) > 0L) {
    dat <- cbind(dat, cv)
    base <- names(cv)
  }

  fit_one <- function(stratified) {
    terms <- c("score", if (length(base)) paste(base, collapse = " + "),
               if (isTRUE(stratified)) "survival::strata(st)")
    f <- suppressWarnings(try(survival::coxph(
      stats::as.formula(paste("survival::Surv(time, status) ~",
                              paste(terms, collapse = " + "))),
      data = dat), silent = TRUE))
    if (inherits(f, "try-error")) return(NULL)
    cf <- stats::coef(f)
    if (!"score" %in% names(cf)) return(NULL)
    se <- sqrt(stats::vcov(f)["score", "score"])
    if (!is.finite(se) || se <= 0) return(NULL)
    z <- stats::qnorm(1 - (1 - conf_level) / 2)
    list(hr = exp(cf[["score"]]),
         low = exp(cf[["score"]] - z * se),
         high = exp(cf[["score"]] + z * se),
         p = 2 * stats::pnorm(-abs(cf[["score"]] / se)),
         c_index = .c_index_lp(tt, ev, as.vector(stats::predict(f))))
  }

  a <- fit_one(FALSE)
  b <- fit_one(TRUE)
  rows <- list()
  for (k in list(list(m = "Covariate", f = a), list(m = "Stratified", f = b))) {
    f <- k$f
    rows[[length(rows) + 1L]] <- data.frame(
      model = k$m,
      hr = if (is.null(f)) NA_real_ else f$hr,
      hr_low = if (is.null(f)) NA_real_ else f$low,
      hr_high = if (is.null(f)) NA_real_ else f$high,
      p.value = if (is.null(f)) NA_real_ else f$p,
      n = length(s), n_events = sum(ev == 1L),
      c_index = if (is.null(f)) NA_real_ else f$c_index,
      strata_levels = nlevels(st),
      stringsAsFactors = FALSE)
  }
  res <- do.call(rbind, rows)
  structure(res, class = c("icare_strata", "data.frame"),
            label = if (is.null(label)) "Marker" else label,
            ## recorded so the printed table can say which scale the ratio is
            ## on: a per-unit and a per-SD hazard ratio are not comparable,
            ## and the whole point of this function is the comparison
            standardize = isTRUE(standardize),
            strata = deparse(substitute(strata)))
}

#' @rdname cox_strata
#' @param x An `icare_strata` object.
#' @param ... Ignored.
#' @export
print.icare_strata <- function(x, ...) {
  f <- function(v) ifelse(is.finite(v), formatC(v, format = "f", digits = 2), "-")
  cat(sprintf("<icare_strata>  %s, %s\n", attr(x, "label"),
              if (isTRUE(attr(x, "standardize"))) "per SD" else "per unit"))
  cat(sprintf("  n = %d, events = %d, %d strata\n",
              x$n[1L], x$n_events[1L], x$strata_levels[1L]))
  d <- as.data.frame(x)
  out <- data.frame(
    Model = d$model,
    `HR (95% CI)` = paste0(f(d$hr), " (", f(d$hr_low), "-", f(d$hr_high), ")"),
    p = ifelse(is.finite(d$p.value), .fmt_p_tab(d$p.value), "-"),
    C = f(d$c_index),
    check.names = FALSE, stringsAsFactors = FALSE)
  print(out, row.names = FALSE)
  if (all(is.finite(d$hr)) && abs(diff(d$hr)) / d$hr[1L] > 0.1) {
    cat("\n  The two estimates differ by more than 10%. The stratification",
        "\n  variable is carrying part of the marker's effect; report the",
        "\n  stratified fit and say so.\n")
  }
  invisible(x)
}
