#' Build the analysis frame shared by the Cox utilities
#'
#' @description
#' Puts a candidate score, a survival outcome and an optional adjustment set
#' into one complete-case data.frame, and standardises the score when asked.
#' Every function in this file starts here so that they all drop the same
#' rows and report the same `n`.
#'
#' @param score Numeric vector, the candidate indicator.
#' @param time Numeric vector of follow-up times.
#' @param status Event indicator, 0/1 (or logical).
#' @param covariates Optional data.frame of adjustment variables.
#' @param standardize Logical. Rescale the score to unit standard deviation.
#' @param reserved Character vector of column names the frame owns.
#'
#' @return A list of `data` (the frame), `n` and `n_events`.
#' @keywords internal
.cox_frame <- function(score, time, status, covariates = NULL,
                       standardize = TRUE,
                       reserved = c("time", "status", "score")) {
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
    nm <- names(cv)
    if (is.null(nm) || any(!nzchar(nm))) {
      stop("`covariates` must be a data.frame with named columns.",
           call. = FALSE)
    }
    clash <- intersect(nm, reserved)
    if (length(clash)) {
      stop(sprintf(paste0("Covariate name(s) %s are reserved by the model ",
                          "frame; please rename them."),
                   paste(sprintf("'%s'", clash), collapse = ", ")),
           call. = FALSE)
    }
  }
  keep <- is.finite(s) & is.finite(tt) & tt >= 0 & !is.na(ev)
  if (!is.null(cv)) keep <- keep & stats::complete.cases(cv)
  d <- data.frame(time = tt[keep], status = ev[keep], score = s[keep],
                  stringsAsFactors = FALSE)
  if (!is.null(cv)) d <- cbind(d, cv[keep, , drop = FALSE])
  if (isTRUE(standardize)) {
    sdv <- stats::sd(d$score)
    if (is.finite(sdv) && sdv > 0) {
      d$score <- (d$score - mean(d$score)) / sdv
    }
  }
  list(data = d, n = nrow(d), n_events = sum(d$status == 1L))
}

#' Fit a Cox model from a prepared frame
#'
#' @param d A data.frame with `time`, `status` and the terms to include.
#' @return A `coxph` fit, or a `try-error`.
#' @keywords internal
.cox_fit <- function(d) {
  suppressWarnings(try(
    survival::coxph(survival::Surv(time, status) ~ ., data = d),
    silent = TRUE))
}

#' Harrell's C-index from a linear predictor
#'
#' @details
#' `survival::concordance()` defaults to treating *larger* predictor values
#' as *longer* survival, which is the reverse of the Cox convention, so the
#' `reverse` flag has to be set explicitly. Getting this wrong silently
#' turns a C-index of 0.88 into 0.12 while leaving every other number in the
#' output intact, which is a hard error to notice in a table.
#'
#' @param time,status Follow-up time and event indicator (0/1).
#' @param lp Numeric linear predictor; larger means higher risk.
#' @return A length-one numeric, or `NA`.
#' @keywords internal
.c_index_lp <- function(time, status, lp) {
  keep <- is.finite(lp) & is.finite(time) & !is.na(status)
  if (sum(keep) < 10L) return(NA_real_)
  if (stats::sd(lp[keep]) == 0) return(0.5)
  dat <- data.frame(time = time[keep], status = status[keep], lp = lp[keep])
  out <- try(survival::concordance(survival::Surv(time, status) ~ lp,
                                   data = dat, reverse = TRUE),
             silent = TRUE)
  if (inherits(out, "try-error")) return(NA_real_)
  as.numeric(out$concordance)
}

#' Likelihood ratio test between two nested Cox models
#'
#' @param m0,m1 Nested `coxph` fits, `m0` the smaller.
#' @return A list of `chisq`, `df` and `p`.
#' @keywords internal
.lr_test <- function(m0, m1) {
  ll0 <- as.numeric(stats::logLik(m0))
  ll1 <- as.numeric(stats::logLik(m1))
  df <- length(stats::coef(m1)) - length(stats::coef(m0))
  chisq <- 2 * (ll1 - ll0)
  list(chisq = chisq, df = df,
       p = stats::pchisq(chisq, df = df, lower.tail = FALSE))
}

#' Knot positions for a restricted cubic spline
#'
#' @description
#' Harrell's default percentile placements, which are the ones `rms::rcs()`
#' uses, so a curve fitted here has the same knots as one fitted with
#' `rms` and only the parameterisation differs.
#'
#' @param x Numeric vector the knots are taken from.
#' @param k Integer number of knots, 3 to 7.
#' @return A numeric vector of knot positions.
#' @keywords internal
.rcs_knots <- function(x, k) {
  probs <- switch(as.character(k),
                  "3" = c(0.10, 0.50, 0.90),
                  "4" = c(0.05, 0.35, 0.65, 0.95),
                  "5" = c(0.05, 0.275, 0.50, 0.725, 0.95),
                  "6" = c(0.05, 0.23, 0.41, 0.59, 0.77, 0.95),
                  "7" = c(0.025, 0.1833, 0.3417, 0.50, 0.6583, 0.8167, 0.975),
                  NULL)
  if (is.null(probs)) {
    stop("`knots` must be an integer between 3 and 7, or a numeric vector ",
         "of knot positions.", call. = FALSE)
  }
  unname(stats::quantile(x, probs, na.rm = TRUE))
}

#' Restricted cubic spline basis
#'
#' @description
#' Harrell's truncated-power basis. The second derivative is zero beyond the
#' outer knots by construction, which is what makes the fitted curve linear
#' in the tails instead of chasing them.
#'
#' @param x Numeric vector.
#' @param knots Numeric vector of at least three knot positions.
#' @return A matrix with `length(knots) - 1` columns named `rcs1`, `rcs2`, ...
#' @keywords internal
.rcs_basis <- function(x, knots) {
  k <- length(knots)
  if (k < 3L) stop("Need at least three knots.", call. = FALSE)
  t1 <- knots[1L]; tk <- knots[k]; tkm1 <- knots[k - 1L]
  span <- tk - t1
  if (!is.finite(span) || span <= 0) {
    stop("The outer knots are not distinct; the spline is undefined.",
         call. = FALSE)
  }
  b <- matrix(NA_real_, length(x), k - 1L)
  b[, 1L] <- x
  ## k knots give k - 1 columns: the linear term plus k - 2 non-linear ones.
  ## For k = 3 that is one non-linear term, so the loop must run for k >= 3.
  for (j in seq_len(k - 2L)) {
    tj <- knots[j]
    p1 <- pmax(x - tj, 0)^3
    p2 <- pmax(x - tkm1, 0)^3
    p3 <- pmax(x - tk, 0)^3
    b[, j + 1L] <- (p1 - p2 * (tk - tj) / (tk - tkm1) +
                      p3 * (tkm1 - tj) / (tk - tkm1)) / span^2
  }
  colnames(b) <- paste0("rcs", seq_len(ncol(b)))
  b
}

#' Restricted cubic spline dose-response for a candidate indicator
#'
#' @description
#' Fits a Cox model in which the candidate enters as a restricted cubic
#' spline rather than as a straight line, and reports the two tests a
#' prognostic paper needs: whether the indicator is associated with survival
#' at all, and whether that association departs from linearity.
#'
#' @details
#' ## What the two p-values answer
#'
#' `p_overall` tests the whole spline block against a model holding only the
#' adjustment covariates: is there any dose-response? `p_nonlinear` tests the
#' spline against a model that keeps the indicator but as a single linear
#' term, so it answers the narrower question "is the curve more than a
#' straight line?". A marker can be strongly prognostic and perfectly linear
#' (`p_overall` small, `p_nonlinear` large); that is a result, not a failure,
#' and it means a hazard ratio per standard deviation is a fair summary.
#' Reporting only the first test, as a linear fit does, hides the second.
#'
#' ## Why the curve is drawn against a reference value
#'
#' A spline has no natural zero, so the vertical axis is only interpretable
#' relative to a chosen point, `ref`. The default is the median of the
#' indicator, which makes the curve read as "hazard relative to a typical
#' patient". Passing a clinical decision threshold instead makes it read as
#' "hazard relative to the threshold", which is often the more useful
#' picture. The reference is carried in the returned object and drawn on the
#' figure.
#'
#' ## Reading the tail
#'
#' Beyond the outer knots the curve is forced to be linear, and the
#' confidence band widens quickly because few patients live there. Do not
#' interpret a dip at the far right of the plot as a finding; `trim` keeps
#' the plotted range inside the data and the rug shows where the
#' observations actually are.
#'
#' @param score Numeric vector, the candidate indicator on its own scale.
#' @param time Numeric vector of follow-up times.
#' @param status Event indicator, 0/1.
#' @param covariates Optional data.frame of adjustment variables.
#' @param knots Integer number of knots (3 to 7) or a numeric vector of knot
#'   positions. Four is the usual choice for a moderate sample.
#' @param ref Numeric. Value of the indicator the curve is referenced to.
#'   Defaults to the median.
#' @param conf_level Confidence level for the pointwise band.
#' @param n_grid Integer. Number of points the curve is evaluated at.
#' @param trim Numeric in `[0, 0.2)`. Fraction of the indicator trimmed from
#'   each tail of the *plotted* range. The fit always uses every observation.
#' @param label Optional character label for the indicator, carried into the
#'   figure.
#'
#' @return A list of class `icare_rcs` with elements `table` (the test
#'   table), `p_overall`, `p_nonlinear`, `p_linear`, `knots`, `ref`,
#'   `pred` (a data.frame of `score`, `hr`, `lower`, `upper`), `score` (the
#'   observed values, for the rug), `n`, `n_events`, `c_index`, `label` and
#'   `fit`.
#'
#' @seealso [plot_rcs()], [cox_table()], [cox_increment()]
#'
#' @export
#'
#' @examples
#' set.seed(11)
#' n <- 400
#' x <- data.frame(a = rlnorm(n), b = rlnorm(n))
#' r <- x$a / x$b
#' ## a U-shaped association: both tails are risky
#' lp <- 1.4 * (log(r) - 1)^2
#' time <- rexp(n, exp(lp - mean(lp)))
#' status <- rbinom(n, 1, 0.7)
#'
#' fit <- cox_rcs(r, time, status, knots = 4)
#' fit
#' plot_rcs(fit)
cox_rcs <- function(score, time, status, covariates = NULL, knots = 4L,
                    ref = NULL, conf_level = 0.95, n_grid = 120L,
                    trim = 0.01, label = NULL) {
  if (!requireNamespace("survival", quietly = TRUE)) {
    stop("Package 'survival' is required for Cox models.", call. = FALSE)
  }
  fr <- .cox_frame(score, time, status, covariates, standardize = FALSE)
  d <- fr$data
  if (fr$n < 30L) {
    stop(sprintf("Only %d complete observations; a spline needs more.",
                 fr$n), call. = FALSE)
  }
  if (fr$n_events < 10L) {
    stop(sprintf("Only %d events; a spline needs more.", fr$n_events),
         call. = FALSE)
  }
  if (stats::sd(d$score) == 0) {
    stop("`score` is constant; there is no dose-response to model.",
         call. = FALSE)
  }
  kn <- if (length(knots) == 1L) .rcs_knots(d$score, as.integer(knots)) else
    as.numeric(knots)
  if (anyDuplicated(kn) || length(kn) < 3L) {
    stop("`knots` must be at least three distinct positions.", call. = FALSE)
  }
  kn <- sort(kn)

  B <- .rcs_basis(d$score, kn)
  rcs_names <- colnames(B)
  dd <- cbind(d[, c("time", "status"), drop = FALSE], B)
  if (!is.null(covariates)) {
    cv_names <- setdiff(names(d), c("time", "status", "score"))
    dd <- cbind(dd, d[, cv_names, drop = FALSE])
  }
  base_names <- setdiff(names(dd), c("time", "status", rcs_names))

  m_full <- .cox_fit(dd)
  if (inherits(m_full, "try-error")) {
    stop("The spline model did not converge.", call. = FALSE)
  }

  ## reduced models: linear-only, and covariates-only
  m_lin <- .cox_fit(dd[, c("time", "status", rcs_names[1L], base_names),
                       drop = FALSE])
  m_null <- if (length(base_names)) {
    .cox_fit(dd[, c("time", "status", base_names), drop = FALSE])
  } else {
    .cox_fit(dd[, c("time", "status"), drop = FALSE])
  }
  if (inherits(m_lin, "try-error") || inherits(m_null, "try-error")) {
    stop("A reduced model in the spline comparison did not converge.",
         call. = FALSE)
  }

  t_overall <- .lr_test(m_null, m_full)
  t_linear <- .lr_test(m_null, m_lin)
  t_nonlin <- .lr_test(m_lin, m_full)

  tab <- data.frame(
    term = c("Overall association", "Linear component", "Non-linear component"),
    chisq = c(t_overall$chisq, t_linear$chisq, t_nonlin$chisq),
    df = c(t_overall$df, t_linear$df, t_nonlin$df),
    p.value = c(t_overall$p, t_linear$p, t_nonlin$p),
    stringsAsFactors = FALSE)

  ## ---- curve -----------------------------------------------------------
  if (is.null(ref)) ref <- stats::median(d$score)
  ref <- as.numeric(ref)[1L]
  if (!is.finite(ref)) stop("`ref` must be a finite number.", call. = FALSE)
  trim <- max(0, min(0.2, as.numeric(trim)[1L]))
  rng <- stats::quantile(d$score, c(trim, 1 - trim), na.rm = TRUE)
  ## The reference must be a point of the grid, not a point between two of
  ## them: otherwise the curve does not pass exactly through HR = 1 and the
  ## dotted reference line sits a little off the curve it is meant to mark.
  ## One of the `n_grid` positions is spent on it, so the curve still has
  ## the requested number of points.
  inside <- ref >= rng[1L] && ref <= rng[2L]
  gx <- seq(rng[1L], rng[2L],
            length.out = if (inside) max(2L, as.integer(n_grid) - 1L) else
              as.integer(n_grid))
  if (inside) gx <- sort(unique(c(gx, ref)))

  beta <- stats::coef(m_full)[rcs_names]
  V <- stats::vcov(m_full)[rcs_names, rcs_names, drop = FALSE]
  Xg <- .rcs_basis(gx, kn)
  Xr <- .rcs_basis(ref, kn)
  Xd <- sweep(Xg, 2L, as.numeric(Xr), "-")
  lp <- as.vector(Xd %*% beta)
  se <- sqrt(rowSums((Xd %*% V) * Xd))
  z <- stats::qnorm(1 - (1 - conf_level) / 2)
  pred <- data.frame(score = gx, hr = exp(lp),
                     lower = exp(lp - z * se), upper = exp(lp + z * se),
                     stringsAsFactors = FALSE)

  structure(list(
    table = tab,
    p_overall = t_overall$p,
    p_nonlinear = t_nonlin$p,
    p_linear = t_linear$p,
    knots = kn,
    ref = ref,
    pred = pred,
    score = d$score,
    n = fr$n,
    n_events = fr$n_events,
    c_index = .c_index_lp(d$time, d$status, stats::predict(m_full)),
    label = if (is.null(label)) "Indicator" else label,
    conf_level = conf_level,
    fit = m_full),
    class = "icare_rcs")
}

.fmt_p_tab <- function(p) sub("^=", "", .fmt_p_vec(p))

#' @rdname cox_rcs
#' @param x An `icare_rcs` object.
#' @param ... Ignored.
#' @export
print.icare_rcs <- function(x, ...) {
  cat(sprintf("<icare_rcs>  %s\n", x$label))
  cat(sprintf("  n = %d, events = %d, knots at %s (reference %.3g)\n",
              x$n, x$n_events,
              paste(format(signif(x$knots, 4)), collapse = ", "), x$ref))
  cat(sprintf("  Harrell C = %s\n",
              ifelse(is.finite(x$c_index),
                     formatC(x$c_index, format = "f", digits = 3), "-")))
  tab <- x$table
  tab$p.value <- .fmt_p_tab(tab$p.value)
  tab$chisq <- formatC(tab$chisq, format = "f", digits = 2)
  tab$df <- format(tab$df)
  names(tab) <- c("Term", "LR chi-square", "df", "p")
  print(tab, row.names = FALSE)
  cat("\n  A small non-linear p means the curve is more than a straight line;\n")
  cat("  a large one means a hazard ratio per SD is a fair summary.\n")
  invisible(x)
}

#' Added value of an indicator over a base model
#'
#' @description
#' Answers the question a prognostic paper is really asking: does the
#' candidate add anything to what is already known? Fits a base model, adds
#' the candidate, and reports the likelihood ratio test, the change in
#' Harrell's C, and a bootstrap interval for that change.
#'
#' @details
#' ## Why the change in C needs an interval
#'
#' A C-index difference of 0.01 looks like nothing and a difference of 0.05
#' looks like everything, but neither reading is safe without knowing how
#' much the difference moves between samples. The two models are fitted on
#' the same patients, so the difference is paired and its standard error is
#' much smaller than the standard errors of the two C-indices suggest. The
#' bootstrap resamples patients, refits both models in each replicate and
#' records the difference, which is the only assumption-free way to get this
#' interval. `n_boot = 500` is enough for a reportable interval; the
#' percentile method is used, which is what the applied literature expects.
#'
#' ## What the two p-values are
#'
#' `lr_p` is the likelihood ratio test for the added term. It asks whether
#' the coefficient is zero, not whether the model is better at ranking
#' patients, and in a large cohort those two questions can give different
#' answers. `p_boot` is the bootstrap share of replicates in which the
#' difference in C was on the other side of zero, and it will be the more
#' conservative of the two. Quote the one that matches the claim being made.
#'
#' @param score Numeric vector, the candidate indicator.
#' @param time Numeric vector of follow-up times.
#' @param status Event indicator, 0/1.
#' @param base Optional data.frame of the variables the candidate is being
#'   added to. `NULL` compares against no model at all, which degenerates to
#'   the candidate on its own.
#' @param standardize Logical. Scale the candidate to unit SD, so the
#'   adjusted hazard ratio reads per SD.
#' @param n_boot Integer. Bootstrap replicates for the interval on the
#'   difference. `0` skips the bootstrap.
#' @param conf_level Confidence level for the bootstrap interval.
#' @param seed Integer or `NULL`. Set for reproducible bootstrap intervals.
#' @param label Optional character label for the candidate.
#'
#' @return A list of class `icare_increment` with `table` (a two-row
#'   comparison), `c_base`, `c_full`, `delta`, `delta_low`, `delta_high`,
#'   `lr_chisq`, `lr_df`, `lr_p`, `p_boot`, `hr`, `hr_low`, `hr_high`,
#'   `p_hr`, `n`, `n_events` and `n_boot`.
#'
#' @seealso [cox_optimism()], [cox_table()], [plot_forest()]
#'
#' @export
#'
#' @examples
#' set.seed(12)
#' n <- 500
#' x <- data.frame(a = rlnorm(n), b = rlnorm(n))
#' stage <- sample(c("I-II", "III", "IV"), n, TRUE)
#' r <- x$a / x$b
#' lp <- 0.6 * (stage == "III") + 1.2 * (stage == "IV") + 0.5 * scale(log(r))
#' time <- rexp(n, exp(as.numeric(lp) - mean(as.numeric(lp))))
#' status <- rbinom(n, 1, 0.6)
#'
#' cox_increment(r, time, status, data.frame(stage = stage),
#'               n_boot = 50, seed = 1)
cox_increment <- function(score, time, status, base = NULL, standardize = TRUE,
                          n_boot = 500L, conf_level = 0.95, seed = NULL,
                          label = NULL) {
  if (!requireNamespace("survival", quietly = TRUE)) {
    stop("Package 'survival' is required for Cox models.", call. = FALSE)
  }
  fr <- .cox_frame(score, time, status, base, standardize = standardize)
  d <- fr$data
  if (fr$n < 20L || fr$n_events < 5L) {
    stop("Too few observations or events to compare models.", call. = FALSE)
  }
  base_names <- setdiff(names(d), c("time", "status", "score"))
  d0 <- d[, c("time", "status", base_names), drop = FALSE]
  d1 <- d[, c("time", "status", base_names, "score"), drop = FALSE]

  fit_pair <- function(dat) {
    b <- .cox_fit(dat[, c("time", "status", base_names), drop = FALSE])
    f <- .cox_fit(dat[, c("time", "status", base_names, "score"), drop = FALSE])
    list(base = b, full = f)
  }
  fits <- fit_pair(d)
  if (inherits(fits$base, "try-error") || inherits(fits$full, "try-error")) {
    stop("A Cox model did not converge.", call. = FALSE)
  }
  lp0 <- as.vector(stats::predict(fits$base, newdata = d0))
  lp1 <- as.vector(stats::predict(fits$full, newdata = d1))
  c0 <- .c_index_lp(d$time, d$status, lp0)
  c1 <- .c_index_lp(d$time, d$status, lp1)
  lr <- .lr_test(fits$base, fits$full)

  cf <- stats::coef(fits$full)["score"]
  se <- sqrt(stats::vcov(fits$full)["score", "score"])
  z <- stats::qnorm(1 - (1 - conf_level) / 2)
  hr <- exp(cf); hr_lo <- exp(cf - z * se); hr_hi <- exp(cf + z * se)
  p_hr <- 2 * stats::pnorm(-abs(cf / se))

  delta <- c1 - c0
  d_lo <- NA_real_; d_hi <- NA_real_; p_boot <- NA_real_
  n_ok <- 0L
  if (n_boot > 0L) {
    if (!is.null(seed)) set.seed(seed)
    boot <- rep(NA_real_, n_boot)
    for (b in seq_len(n_boot)) {
      idx <- sample.int(nrow(d), nrow(d), replace = TRUE)
      db <- d[idx, , drop = FALSE]
      fb <- try(fit_pair(db), silent = TRUE)
      if (inherits(fb, "try-error")) next
      if (inherits(fb$base, "try-error") || inherits(fb$full, "try-error")) next
      cb0 <- .c_index_lp(db$time, db$status,
                         as.vector(stats::predict(fb$base, newdata = db)))
      cb1 <- .c_index_lp(db$time, db$status,
                         as.vector(stats::predict(fb$full, newdata = db)))
      if (!is.finite(cb0) || !is.finite(cb1)) next
      boot[b] <- cb1 - cb0
    }
    boot <- boot[is.finite(boot)]
    n_ok <- length(boot)
    if (n_ok >= 20L) {
      a <- (1 - conf_level) / 2
      d_lo <- unname(stats::quantile(boot, a))
      d_hi <- unname(stats::quantile(boot, 1 - a))
      p_boot <- min(1, 2 * min(mean(boot <= 0), mean(boot >= 0)))
    }
  }

  tab <- data.frame(
    model = c("Base", "Base + candidate"),
    n = c(fr$n, fr$n),
    events = c(fr$n_events, fr$n_events),
    c_index = c(c0, c1),
    stringsAsFactors = FALSE)

  structure(list(
    table = tab,
    c_base = c0, c_full = c1, delta = delta,
    delta_low = d_lo, delta_high = d_hi,
    lr_chisq = lr$chisq, lr_df = lr$df, lr_p = lr$p,
    p_boot = p_boot,
    hr = hr, hr_low = hr_lo, hr_high = hr_hi, p_hr = p_hr,
    n = fr$n, n_events = fr$n_events, n_boot = n_ok,
    conf_level = conf_level,
    label = if (is.null(label)) "candidate" else label),
    class = "icare_increment")
}

#' @rdname cox_increment
#' @param x An `icare_increment` object.
#' @param ... Ignored.
#' @export
print.icare_increment <- function(x, ...) {
  cat(sprintf("<icare_increment>  %s\n", x$label))
  cat(sprintf("  n = %d, events = %d\n", x$n, x$n_events))
  f <- function(v, d = 3L) ifelse(is.finite(v), formatC(v, format = "f",
                                                        digits = d), "-")
  cat(sprintf("  C-index  base %s  ->  + candidate %s   (%s)\n",
              f(x$c_base), f(x$c_full),
              ifelse(is.na(x$delta), "-",
                     sprintf("%+.3f", x$delta))))
  if (is.finite(x$delta_low)) {
    cat(sprintf("  bootstrap %d%% CI for the change: %+.3f to %+.3f (%d replicates)\n",
                round(100 * x$conf_level), x$delta_low, x$delta_high, x$n_boot))
  }
  cat(sprintf("  LR chi-square = %s, df = %d, p %s\n",
              f(x$lr_chisq, 2L), x$lr_df, .fmt_p_tab(x$lr_p)))
  if (is.finite(x$p_boot)) {
    cat(sprintf("  bootstrap p for the change = %s\n",
                .fmt_p_tab(x$p_boot)))
  }
  cat(sprintf("  adjusted HR = %s (%s-%s), p %s\n",
              f(x$hr, 2L), f(x$hr_low, 2L), f(x$hr_high, 2L),
              .fmt_p_tab(x$p_hr)))
  invisible(x)
}

#' Optimism-corrected C-index by bootstrap
#'
#' @description
#' A model always discriminates its own training data better than new data.
#' This estimates how much better, and reports the corrected C-index that a
#' paper should quote whenever the model was chosen using the same cohort.
#'
#' @details
#' ## The correction
#'
#' Each bootstrap replicate refits the model, measures C on the replicate
#' (`apparent`) and on the original cohort (`tested`). The gap between them
#' is that replicate's optimism; averaging the gaps and subtracting the mean
#' from the C of the original fit is Harrell's correction. The corrected
#' value answers "how well would this model rank a fresh cohort like this
#' one?", which is the question a reader is asking.
#'
#' A note of caution worth carrying into the text: the correction only
#' covers the *fitting* of the model. If the candidate itself was picked out
#' of a large screen on this cohort, that selection is not in the
#' correction, and [validate_derived()] is the function that addresses it
#' (for a binary outcome; [cox_derived()] explains the prognostic gap this
#' package leaves to the caller). Report both when both apply.
#'
#' ## Why `optimism` can come out negative
#'
#' For a single-parameter model the optimism is a few thousandths, and the
#' bootstrap noise around it is of the same size, so roughly half of the
#' replicates average to a small negative number: on 352 patients and 108
#' events, one marker gave `c_apparent` 0.5969, `optimism` -0.0030 and
#' `c_corrected` 0.5998. That is not a correction that improved the model. It
#' means the correction is smaller than its own noise, and the sentence to
#' write is "apparent and corrected discrimination were essentially the same",
#' not "corrected was higher". A `c_corrected` above `c_apparent` is a
#' statement about the bootstrap, never about the marker.
#'
#' @param score Numeric vector, the candidate indicator.
#' @param time Numeric vector of follow-up times.
#' @param status Event indicator, 0/1.
#' @param covariates Optional data.frame of adjustment variables.
#' @param standardize Logical. Scale the candidate to unit SD.
#' @param n_boot Integer. Bootstrap replicates. 200 is the usual minimum.
#' @param seed Integer or `NULL`, for reproducibility.
#' @param label Optional character label for the marker.
#'
#' @return A one-row data.frame of class `icare_optimism` with `c_apparent`,
#'   `optimism`, `c_corrected`, `n_boot`, `n` and `n_events`.
#'
#' @seealso [cox_increment()], [validate_derived()]
#'
#' @export
#'
#' @examples
#' set.seed(13)
#' n <- 300
#' x <- data.frame(a = rlnorm(n), b = rlnorm(n))
#' r <- x$a / x$b
#' time <- rexp(n, exp(0.7 * scale(log(r))))
#' status <- rbinom(n, 1, 0.65)
#' cox_optimism(r, time, status, n_boot = 50, seed = 2)
cox_optimism <- function(score, time, status, covariates = NULL,
                         standardize = TRUE, n_boot = 200L, seed = NULL,
                         label = NULL) {
  if (!requireNamespace("survival", quietly = TRUE)) {
    stop("Package 'survival' is required for Cox models.", call. = FALSE)
  }
  fr <- .cox_frame(score, time, status, covariates, standardize = standardize)
  d <- fr$data
  if (fr$n < 20L || fr$n_events < 5L) {
    stop("Too few observations or events.", call. = FALSE)
  }
  m <- .cox_fit(d)
  if (inherits(m, "try-error")) stop("The Cox model did not converge.", call. = FALSE)
  c_app <- .c_index_lp(d$time, d$status, as.vector(stats::predict(m)))
  if (!is.finite(c_app)) {
    stop("The C-index is undefined for this model.", call. = FALSE)
  }
  if (!is.null(seed)) set.seed(seed)
  opt <- rep(NA_real_, max(0L, as.integer(n_boot)))
  for (b in seq_along(opt)) {
    idx <- sample.int(nrow(d), nrow(d), replace = TRUE)
    db <- d[idx, , drop = FALSE]
    mb <- .cox_fit(db)
    if (inherits(mb, "try-error")) next
    c_boot <- .c_index_lp(db$time, db$status, as.vector(stats::predict(mb)))
    ## the bootstrap model applied to the original cohort
    lp_orig <- try(as.vector(stats::predict(mb, newdata = d)), silent = TRUE)
    if (inherits(lp_orig, "try-error")) next
    c_test <- .c_index_lp(d$time, d$status, lp_orig)
    if (!is.finite(c_boot) || !is.finite(c_test)) next
    opt[b] <- c_boot - c_test
  }
  opt <- opt[is.finite(opt)]
  n_ok <- length(opt)
  if (n_ok < 10L) {
    warning("Fewer than 10 usable bootstrap replicates; the correction is ",
            "not reliable. Increase `n_boot`.", call. = FALSE)
  }
  optimism <- if (n_ok) mean(opt) else NA_real_
  structure(data.frame(c_apparent = c_app,
                       optimism = optimism,
                       c_corrected = c_app - optimism,
                       n_boot = n_ok,
                       n = fr$n,
                       n_events = fr$n_events,
                       stringsAsFactors = FALSE),
            class = c("icare_optimism", "data.frame"),
            label = if (is.null(label)) "Marker" else label)
}

#' @rdname cox_optimism
#' @param x An `icare_optimism` object.
#' @param ... Ignored.
#' @export
print.icare_optimism <- function(x, ...) {
  f <- function(v) ifelse(is.finite(v), formatC(v, format = "f", digits = 3), "-")
  cat(sprintf("<icare_optimism>  %s\n", attr(x, "label")))
  cat(sprintf("  n = %d, events = %d, %d bootstrap replicates\n",
              x$n, x$n_events, x$n_boot))
  cat(sprintf("  apparent C %.3f - optimism %.3f = corrected C %s\n",
              x$c_apparent, x$optimism, f(x$c_corrected)))
  if (is.finite(x$optimism) && x$optimism > 0.02) {
    cat("\n  More than 0.02 of the apparent discrimination does not survive\n")
    cat("  resampling. Quote the corrected value, not the apparent one.\n")
  }
  invisible(x)
}

#' Proportional hazards diagnostics for a fitted marker model
#'
#' @description
#' Runs the scaled Schoenfeld residual test for every term in a Cox model
#' and returns the ordinary table a paper reports, with the residual data
#' kept for plotting.
#'
#' @details
#' A hazard ratio that changes over follow-up makes the whole model a
#' weighted average of things that are not constant, and the p-value in the
#' main table then answers a question nobody asked. The test here is
#' `survival::cox.zph()`, which is what the field uses; `plot_ph()` draws the
#' residuals so a reader can see the shape of a violation rather than only
#' its p-value.
#'
#' A term that fails the test has three standard remedies, in increasing
#' order of effort: stratify on it, add a time interaction, or report the
#' hazard ratio over a restricted window where it is stable. Which one is
#' right depends on the clinical reading, not on the test.
#'
#' @param score Numeric vector, the candidate indicator.
#' @param time Numeric vector of follow-up times.
#' @param status Event indicator, 0/1.
#' @param covariates Optional data.frame of adjustment variables.
#' @param standardize Logical. Scale the candidate to unit SD.
#' @param transform Time transform for the residuals, one of `"km"`
#'   (default, the one the field reports), `"rank"`, `"identity"` or
#'   `"log"`.
#' @param label Optional character label for the marker, used by the printed
#'   output and by [plot_ph()].
#'
#' @return A list of class `icare_ph` with `table` (term, chisq, df,
#'   p.value; the last row `GLOBAL`), `n`, `n_events` and `terms`. The
#'   residual frame used by [plot_ph()] is attached as `resid`, and the
#'   underlying `cox.zph` object as `zph`.
#'
#' @seealso [plot_ph()], [cox_table()]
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
#' ph <- ph_cox(r, time, status)
#' ph
ph_cox <- function(score, time, status, covariates = NULL,
                   standardize = TRUE,
                   transform = c("km", "rank", "identity", "log"),
                   label = NULL) {
  if (!requireNamespace("survival", quietly = TRUE)) {
    stop("Package 'survival' is required for Cox models.", call. = FALSE)
  }
  transform <- match.arg(transform)
  fr <- .cox_frame(score, time, status, covariates, standardize = standardize)
  d <- fr$data
  m <- .cox_fit(d)
  if (inherits(m, "try-error")) stop("The Cox model did not converge.", call. = FALSE)
  zph <- survival::cox.zph(m, transform = transform, terms = TRUE)
  tab <- as.data.frame(zph$table, stringsAsFactors = FALSE)
  tab <- data.frame(term = rownames(tab),
                    chisq = as.numeric(tab$chisq),
                    df = as.integer(tab$df),
                    p.value = as.numeric(tab[[ncol(tab)]]),
                    stringsAsFactors = FALSE, row.names = NULL)

  resid <- NULL
  if (!is.null(zph$y) && length(zph$x)) {
    y <- zph$y
    if (is.null(dim(y))) y <- matrix(y, ncol = 1L)
    resid <- data.frame(
      term = rep(colnames(y), each = nrow(y)),
      tx = rep(as.numeric(zph$x), times = ncol(y)),
      resid = as.vector(y),
      stringsAsFactors = FALSE)
    keep <- is.finite(resid$tx) & is.finite(resid$resid)
    resid <- resid[keep, , drop = FALSE]
  }

  out <- list(table = tab, n = fr$n, n_events = fr$n_events,
              terms = setdiff(tab$term, "GLOBAL"),
              resid = resid, zph = zph, transform = transform,
              label = if (is.null(label)) "Marker" else label)
  class(out) <- "icare_ph"
  out
}

#' @rdname ph_cox
#' @param x An `icare_ph` object.
#' @param ... Ignored.
#' @export
print.icare_ph <- function(x, ...) {
  cat(sprintf("<icare_ph>  %s, cox.zph (transform = \"%s\")\n",
              x$label, x$transform))
  cat(sprintf("  n = %d, events = %d\n", x$n, x$n_events))
  tab <- x$table
  tab$chisq <- ifelse(is.finite(tab$chisq),
                      formatC(tab$chisq, format = "f", digits = 2), "-")
  tab$p.value <- .fmt_p_tab(tab$p.value)
  tab$df <- format(tab$df)
  names(tab) <- c("Term", "chi-square", "df", "p")
  print(tab, row.names = FALSE)
  bad <- x$table$term[x$table$term != "GLOBAL" & is.finite(x$table$p.value) &
                        x$table$p.value < 0.05]
  if (length(bad)) {
    cat(sprintf("\n  Violation at 5%%: %s. Consider strata(), a time\n",
                paste(bad, collapse = ", ")))
    cat("  interaction, or reporting the hazard ratio over a stable window.\n")
  } else {
    cat("\n  No term violates proportionality at the 5% level.\n")
  }
  invisible(x)
}
