#' Univariable and multivariable Cox table for selected indicators
#'
#' @description
#' Builds the two-column hazard ratio table that prognostic papers report:
#' a univariable fit for each indicator on its own, then a multivariable fit
#' that additionally adjusts for the supplied clinical covariates.
#'
#' @details
#' Every indicator is scaled to unit standard deviation before fitting, so
#' the hazard ratios are per one SD and directly comparable with each other.
#' Say so in the table footnote — a reader who assumes "per unit" will
#' misread a ratio whose raw scale runs in the hundreds.
#'
#' Indicators that fail to fit in either model are kept in the table with
#' `NA` results rather than silently dropped, so the row count always matches
#' the number of candidates you asked for.
#'
#' When `covariates` is supplied, the table also carries one row per
#' covariate: the univariable column holds that covariate on its own, and the
#' multivariable column holds its coefficient from one joint model containing
#' every candidate and every covariate. Those rows are what make a forest
#' plot drawn from this table able to show the adjustment it claims.
#'
#' @param x A data.frame (or `IcareStat`) of derived indicators.
#' @param time Numeric vector of follow-up times.
#' @param status Event indicator, 0/1.
#' @param covariates Optional data.frame of clinical covariates to adjust
#'   for (age, stage, and so on). Rows must line up with `x`.
#' @param candidates Optional character vector of columns to report.
#' @param label Optional named character vector mapping column names to
#'   human-readable labels for the table.
#'
#' @return A data.frame with columns `name`, `expr` (when a ledger is
#'   available), `hr_uni`, `uni_low`, `uni_high`, `p_uni`, `hr_multi`,
#'   `multi_low`, `multi_high`, `p_multi`. With covariates, one row per
#'   covariate comes first.
#'
#' @export
#'
#' @examples
#' set.seed(10)
#' n <- 120
#' x <- data.frame(a = rlnorm(n), b = rlnorm(n), c = rlnorm(n))
#' d <- derive_candidates(x, ops = "ratio", verbose = FALSE)
#' lp <- as.numeric(scale(log(x$a / x$b)))
#' time <- rexp(n, exp(lp))
#' status <- rbinom(n, 1, 0.7)
#' covs <- data.frame(age = rnorm(n, 60, 10))
#' cox_table(d, time, status, covs, candidates = names(d)[1:3])
cox_table <- function(x, time, status, covariates = NULL,
                      candidates = NULL, label = NULL) {
  if (!requireNamespace("survival", quietly = TRUE)) {
    stop("Package 'survival' is required.", call. = FALSE)
  }
  mat <- .candidate_matrix(x, candidates)
  status <- .as_event(status)
  time <- as.numeric(time)
  n <- nrow(mat)
  if (length(time) != n || length(status) != n) {
    stop("`time`/`status` must match the number of rows in `x`.",
         call. = FALSE)
  }
  cv <- NULL
  if (!is.null(covariates)) {
    cv <- as.data.frame(covariates, stringsAsFactors = FALSE)
    if (nrow(cv) != n) {
      stop("`covariates` must have the same number of rows as `x`.",
           call. = FALSE)
    }
  }

  res <- lapply(names(mat), function(nm) {
    s <- as.numeric(mat[[nm]])
    keep <- is.finite(s) & is.finite(time) & !is.na(status)
    if (!is.null(cv)) {
      keep <- keep & stats::complete.cases(cv)
    }
    uni <- .cox_fit_table(s[keep], time[keep], status[keep], NULL)
    multi <- if (is.null(cv)) {
      list(hr = NA_real_, low = NA_real_, high = NA_real_, p = NA_real_)
    } else {
      .cox_fit_table(s[keep], time[keep], status[keep], cv[keep, , drop = FALSE])
    }
    data.frame(name = nm,
               hr_uni = uni$hr, uni_low = uni$low, uni_high = uni$high,
               p_uni = uni$p,
               hr_multi = multi$hr, multi_low = multi$low,
               multi_high = multi$high, p_multi = multi$p,
               stringsAsFactors = FALSE)
  })
  res <- do.call(rbind, res)

  ## Covariate rows complete the two-column table: each covariate on its own
  ## in the univariable column, and its coefficient from one joint model that
  ## contains every candidate and every covariate in the multivariable column.
  ## Without these rows a forest plot drawn from the table cannot show what
  ## the adjustment was.
  if (!is.null(cv) && ncol(cv) > 0L) {
    z_all <- lapply(names(mat), function(nm) {
      s <- as.numeric(mat[[nm]])
      sdv <- stats::sd(s, na.rm = TRUE)
      if (!is.finite(sdv) || sdv == 0) return(rep(NA_real_, length(s)))
      (s - mean(s, na.rm = TRUE)) / sdv
    })
    names(z_all) <- names(mat)
    keep <- Reduce("&", lapply(z_all, is.finite)) &
      is.finite(time) & !is.na(status) & stats::complete.cases(cv)
    dat <- cbind(data.frame(time = time, status = status), z_all, cv)
    joint <- suppressWarnings(try(
      survival::coxph(survival::Surv(time, status) ~ .,
                      data = dat[keep, , drop = FALSE], singular.ok = TRUE),
      silent = TRUE))
    cov_rows <- lapply(names(cv), function(v) {
      z <- suppressWarnings(as.numeric(cv[[v]]))
      if (!is.finite(suppressWarnings(mean(z)))) return(NULL)
      k <- is.finite(z) & is.finite(time) & !is.na(status)
      uni <- list(hr = NA_real_, low = NA_real_, high = NA_real_, p = NA_real_)
      multi <- uni
      if (sum(k) >= 10L && sum(status[k] == 1L) >= 5L &&
          stats::sd(z[k]) > 0) {
        f <- suppressWarnings(try(
          survival::coxph(survival::Surv(time[k], status[k]) ~ z[k]),
          silent = TRUE))
        if (!inherits(f, "try-error")) {
          cf <- stats::coef(f)[["z[k]"]]
          se <- try(sqrt(stats::vcov(f)[1L, 1L]), silent = TRUE)
          if (!inherits(se, "try-error") && is.finite(cf) &&
              is.finite(se) && se > 0) {
            uni$hr <- exp(cf)
            uni$low <- exp(cf - stats::qnorm(0.975) * se)
            uni$high <- exp(cf + stats::qnorm(0.975) * se)
            uni$p <- 2 * stats::pnorm(-abs(cf / se))
          }
        }
      }
      if (!inherits(joint, "try-error") && v %in% names(stats::coef(joint))) {
        cf <- stats::coef(joint)[[v]]
        se <- try(sqrt(stats::vcov(joint)[v, v]), silent = TRUE)
        if (!inherits(se, "try-error") && is.finite(cf) &&
            is.finite(se) && se > 0) {
          multi$hr <- exp(cf)
          multi$low <- exp(cf - stats::qnorm(0.975) * se)
          multi$high <- exp(cf + stats::qnorm(0.975) * se)
          multi$p <- 2 * stats::pnorm(-abs(cf / se))
        }
      }
      data.frame(name = v,
                 hr_uni = uni$hr, uni_low = uni$low, uni_high = uni$high,
                 p_uni = uni$p,
                 hr_multi = multi$hr, multi_low = multi$low,
                 multi_high = multi$high, p_multi = multi$p,
                 stringsAsFactors = FALSE)
    })
    cov_rows <- do.call(rbind, cov_rows)
    if (!is.null(cov_rows) && nrow(cov_rows) > 0L) {
      extra <- setdiff(names(res), names(cov_rows))
      for (cl in extra) cov_rows[[cl]] <- NA
      res <- rbind(cov_rows, res[, names(cov_rows)])
    }
  }

  res <- .join_book(res, x)
  if (!is.null(label)) {
    res$label <- ifelse(is.na(label[res$name]), res$name, label[res$name])
  }
  res
}

#' Fit one Cox model and return the HR row
#'
#' @param score Numeric vector, already subset to complete rows.
#' @param time,status Follow-up time and event indicator (0/1).
#' @param covar Optional data.frame of covariates, same length as `score`.
#' @return A list of `hr`, `low`, `high`, `p`; all `NA` if the fit fails.
#' @keywords internal
.cox_fit_table <- function(score, time, status, covar) {
  out <- list(hr = NA_real_, low = NA_real_, high = NA_real_, p = NA_real_)
  if (length(score) < 10L || sum(status == 1, na.rm = TRUE) < 5L) return(out)
  sdv <- stats::sd(score)
  if (!is.finite(sdv) || sdv == 0) return(out)
  z <- (score - mean(score)) / sdv
  dat <- data.frame(time = time, status = status, score = z)
  if (!is.null(covar) && ncol(covar) > 0L) {
    dat <- cbind(dat, covar)
    rhs <- "score + ."
  } else {
    rhs <- "score"
  }
  fit <- suppressWarnings(try(
    survival::coxph(stats::as.formula(paste("survival::Surv(time, status) ~",
                                            rhs)),
                    data = dat, singular.ok = TRUE),
    silent = TRUE))
  if (inherits(fit, "try-error")) return(out)
  cf <- stats::coef(fit)["score"]
  se <- try(sqrt(stats::vcov(fit)["score", "score"]), silent = TRUE)
  if (inherits(se, "try-error") || !is.finite(cf) || !is.finite(se) ||
      se <= 0) return(out)
  ci <- exp(unname(cf) + c(-1, 1) * stats::qnorm(0.975) * unname(se))
  zz <- unname(cf) / unname(se)
  list(hr = exp(unname(cf)), low = ci[1], high = ci[2],
       p = 2 * stats::pnorm(-abs(zz)))
}

#' Assemble a publication-style summary of the top candidates
#'
#' @description
#' Joins the screening result with the provenance ledger and, when cut points
#' are supplied, the cut point and group sizes, producing one table that can
#' go straight into a manuscript.
#'
#' @param r A data.frame returned by [rank_derived()] or [cox_derived()].
#' @param cut Optional data.frame of cut points from [cutoff_diagnosis()] or
#'   [cutoff_survival()].
#' @param top_n Integer. How many rows to keep.
#' @param digits Integer. Number of digits used to format the numeric
#'   columns as character strings in the `ci` column.
#'
#' @return A data.frame with one row per candidate. Numeric columns are kept
#'   numeric; `ci` is a formatted `"HR (95% CI)"` or `"AUC"` string for
#'   pasting into a table.
#'
#' @export
#'
#' @examples
#' set.seed(11)
#' n <- 100
#' x <- data.frame(a = rlnorm(n), b = rlnorm(n), c = rlnorm(n))
#' y <- as.integer(x$a / x$b > 1)
#' d <- derive_candidates(x, ops = "ratio", verbose = FALSE)
#' report_candidates(rank_derived(d, y), top_n = 3)
report_candidates <- function(r, cut = NULL, top_n = 10L, digits = 3L) {
  r <- as.data.frame(r)
  if (nrow(r) == 0L) return(r)
  if (nrow(r) > top_n) r <- r[seq_len(top_n), , drop = FALSE]

  if (!is.null(cut)) {
    cut <- as.data.frame(cut)
    keep <- c("name", "cutoff", "direction")[c("name", "cutoff", "direction") %in%
                                             names(cut)]
    cut <- unique(cut[, keep, drop = FALSE])
    r <- merge(r, cut, by = "name", sort = FALSE, all.x = TRUE)
  }

  fmt <- function(v) ifelse(is.na(v), "", formatC(v, format = "f",
                                                 digits = digits))
  if (all(c("hr", "hr_low", "hr_high") %in% names(r))) {
    r$ci <- paste0(fmt(r$hr), " (", fmt(r$hr_low), "-", fmt(r$hr_high), ")")
  } else if ("auc" %in% names(r)) {
    r$ci <- paste0(fmt(r$auc))
  }
  r
}
