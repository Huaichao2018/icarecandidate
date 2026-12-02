#' One-shot prognostic profile of a candidate indicator
#'
#' @description
#' Runs the whole conventional follow-up battery on a single candidate and
#' returns every result in one object.
#'
#' @details
#' After a candidate has been chosen, a prognostic analysis asks the same
#' nine questions of it, and every one of them needs the same score, the same
#' follow-up vector, the same event vector and the same adjustment set. Hand
#' wiring the individual functions means passing those four arguments eight
#' more times, choosing a seed for each bootstrap separately, and remembering
#' which function calls its outcome `time` and which calls it `status`. This
#' function takes the four arguments once, fixes one seed, and returns a
#' single `icare_profile` object whose `print()`, `summary()` and `plot()`
#' methods present the answers together.
#'
#' The nine components are:
#'
#' \describe{
#'   \item{`hazard`}{Univariable and adjusted hazard ratio per standard
#'     deviation, with the C-index of both models.}
#'   \item{`quartiles`}{Hazard ratios across quantile groups, a test for
#'     trend and a likelihood ratio test for any group difference
#'     ([cox_quartiles()]).}
#'   \item{`rcs`}{Restricted cubic spline dose-response with likelihood ratio
#'     tests for overall, linear and non-linear association ([cox_rcs()]).}
#'   \item{`increment`}{Change in C-index over the base model, a bootstrap
#'     interval for that change and the adjusted hazard ratio ([cox_increment()]).
#'     Requires `covariates`; without a base model there is nothing to add to.}
#'   \item{`optimism`}{Bootstrap optimism-corrected C-index
#'     ([cox_optimism()]).}
#'   \item{`ph`}{`cox.zph` test of proportional hazards, per term and global
#'     ([ph_cox()]).}
#'   \item{`cutoff`}{Maximally selected log-rank cut point with a
#'     permutation-corrected p-value for the selection ([cutoff_survival()]).}
#'   \item{`stability`}{Bootstrap distribution of that cut point
#'     ([cutoff_stability()]).}
#'   \item{`subgroup`}{Stratum-specific hazard ratios and interaction tests
#'     ([cox_subgroup()]). Requires `by`. The cut point from `cutoff` is used
#'     to binarise the marker, so the subgroups are read on the same split as
#'     the rest of the profile.}
#' }
#'
#' A component that cannot be estimated --- too few events, a model that does
#' not converge, a stratifier with a single level --- does not abort the call.
#' It is recorded as `failed` in the `status` slot with the message the
#' underlying function raised, and the remaining components still run. A
#' component that was not requested is recorded as `skipped`. This matters in
#' practice: a marker that passes screening on a large cohort can still have
#' too few events in one sex to fit a stratum-specific model, and losing the
#' other eight tables over that is not a useful outcome.
#'
#' The object can be written with [saveRDS()] and read back later; it holds
#' the fitted models, so `summary()` and `plot()` keep working without the
#' original data.
#'
#' @param x An [IcareStat] object, or a numeric vector holding the candidate
#'   itself.
#' @param time Numeric vector of follow-up times.
#' @param status Event indicator, 0/1, logical, or a two-level factor.
#' @param candidate Character. For an `IcareStat` input, the column of
#'   `x@derived.data` (or `x@raw.data`) to profile. When `NULL` the candidate
#'   with the largest C-index in [cox_derived()] is used, which is the
#'   marker a screening run would have selected.
#' @param covariates Optional data.frame of adjustment variables. Supplying it
#'   enables `increment` and turns the univariable hazard ratio into an
#'   adjusted one.
#' @param by Optional data.frame of stratifiers for `subgroup`. Numeric
#'   columns are rejected by [cox_subgroup()]; cut them into factors first.
#' @param label Character label for the marker. Defaults to the candidate
#'   name, or to `"Marker"` for a bare numeric vector.
#' @param n_boot Integer. Bootstrap replicates for `increment`, `optimism`
#'   and `stability`.
#' @param n_perm Integer. Permutations for the `cutoff` selection p-value.
#'   This is the slowest part of the call; the default of 1000 takes a few
#'   seconds and is the smallest number worth reporting.
#' @param seed Integer. One seed for the whole profile. Every component is
#'   given this same seed, so `cox_profile(seed = 2026)` reproduces exactly
#'   what `cox_increment(..., seed = 2026)` and its siblings produce on their
#'   own: a profile is not a different analysis, only a different way of
#'   running the same nine. Because the seed does not depend on a component's
#'   position, `skip` never changes the numbers of the components that remain.
#' @param knots Integer. Knots for the spline in `rcs`.
#' @param n_groups Integer. Quantile groups in `quartiles`.
#' @param min_group_frac Numeric. Smallest admissible group fraction for the
#'   cut point search. Must be the same for `cutoff` and `stability`, which
#'   is why it lives here rather than in either of them.
#' @param n_cut Integer. Number of candidate cut points to evaluate, passed to
#'   [cutoff_survival()]; `Inf` evaluates every midpoint. The grid is thinned
#'   evenly when the sample supplies more midpoints than this, so a small
#'   `n_cut` can return a cut below the true maximiser -- a grid of 40 put the
#'   cut at 2.899 on the example cohort where 100 and `Inf` both give 2.554.
#' @param standardize Logical. Express the hazard ratio per standard
#'   deviation rather than per unit. Kept `TRUE` throughout so that the
#'   numbers in `hazard`, `increment`, `optimism` and `ph` are on one scale
#'   and can be quoted in the same table.
#' @param conf_level Numeric. Confidence level for all intervals.
#' @param skip Character vector of component names to leave out, for
#'   instance `"subgroup"` when there is no sensible stratifier. Names not
#'   in the list above are an error rather than silently ignored.
#' @param progress Logical. Show the progress bar while screening candidates
#'   when `candidate` is `NULL`.
#'
#' @return An object of class `icare_profile`, a list with:
#' \describe{
#'   \item{`label`, `candidate`, `expr`}{The marker's name, the column it came
#'     from, and its derivation formula when it is a derived indicator.}
#'   \item{`n`, `n_events`}{Size of the analysis set, after dropping rows with
#'     a missing score, a missing or negative time, a missing event indicator
#'     or a missing covariate.}
#'   \item{`data`}{The analysis frame, `time`, `status` and `score` on the
#'     original scale, so a Kaplan-Meier plot can be redrawn from the object.}
#'   \item{`hazard`, `quartiles`, `rcs`, `increment`, `optimism`, `ph`,
#'     `cutoff`, `stability`, `subgroup`}{The nine results, each the object
#'     returned by the corresponding function, or `NULL` when the component
#'     did not run.}
#'   \item{`status`}{A data.frame with `component`, `state` (`"ok"`,
#'     `"skipped"` or `"failed"`) and `message`.}
#'   \item{`settings`}{The arguments the profile was built with, so a methods
#'     section can be written from the object alone.}
#' }
#'
#' @seealso [cox_table()] for the full multivariable table rather than one
#'   marker, [compare_c_index()] to compare two profiles, [report_candidates()]
#'   for the screening stage that precedes this one.
#'
#' @examples
#' data(utuc_plasma)
#'
#' ## the prognostic subset: a follow-up time and an event for every row
#' keep <- !is.na(utuc_plasma$os_months) & !is.na(utuc_plasma$os_event)
#' d <- utuc_plasma[keep, ]
#'
#' blood <- c("WBC", "LYM", "NEU", "MONO", "PLT", "MPV", "PDW",
#'            "HGB", "RDW_CV", "ALB")
#' st <- create_stat(raw.data  = d[, blood],
#'                   info.data = d[, c("id", "os_months", "os_event",
#'                                     "age", "sex")])
#' st <- derive_candidates(st, arity = 2L, verbose = FALSE)
#'
#' ## one candidate, chosen by hand
#' p <- cox_profile(st, time = st@info.data$os_months,
#'                  status = st@info.data$os_event,
#'                  candidate = "NEU_sub_HGB",
#'                  covariates = st@info.data[, c("age", "sex")],
#'                  by = data.frame(sex = st@info.data$sex),
#'                  n_boot = 200, n_perm = 200, seed = 2026)
#' p
#'
#' ## or let the screening stage pick it
#' \dontrun{
#' p2 <- cox_profile(st, st@info.data$os_months, st@info.data$os_event,
#'                   covariates = st@info.data[, c("age", "sex")],
#'                   n_boot = 500, n_perm = 1000, seed = 2026)
#' }
#'
#' @export
cox_profile <- function(x, time, status, candidate = NULL, covariates = NULL,
                        by = NULL, label = NULL, n_boot = 500L,
                        n_perm = 1000L, seed = NULL, knots = 4L,
                        n_groups = 4L, min_group_frac = 0.1, n_cut = Inf,
                        standardize = TRUE, conf_level = 0.95,
                        skip = NULL, progress = TRUE) {
  if (!requireNamespace("survival", quietly = TRUE)) {
    stop("Package 'survival' is required for Cox models.", call. = FALSE)
  }
  if (!is.null(skip)) {
    bad <- setdiff(skip, .profile_components)
    if (length(bad)) {
      stop(sprintf("Unknown component(s) in `skip`: %s.\nAvailable: %s.",
                   paste(sprintf("'%s'", bad), collapse = ", "),
                   paste(.profile_components, collapse = ", ")),
           call. = FALSE)
    }
  }

  ## ---- resolve the marker ----------------------------------------------
  is_stat <- methods::is(x, "IcareStat")
  s_all <- NULL
  if (is_stat) {
    if (is.null(candidate)) {
      candidate <- .profile_pick(x, time, status, progress = progress)
      picked <- "screened"
    } else {
      picked <- "given"
    }
    s_all <- .profile_column(x, candidate)
  } else {
    s_all <- as.numeric(x)
    picked <- "given"
    if (is.null(candidate)) {
      candidate <- if (is.null(label)) "Marker" else as.character(label)[1L]
    }
  }

  expr <- NA_character_
  if (is_stat) expr <- .profile_expr(x, candidate)

  tt_all <- as.numeric(time)
  ev_all <- .as_event(status)
  n_all <- length(s_all)
  if (length(tt_all) != n_all || length(ev_all) != n_all) {
    stop(sprintf(paste0("`x`, `time` and `status` must have the same length; ",
                        "got %d, %d and %d."),
                 n_all, length(tt_all), length(ev_all)), call. = FALSE)
  }

  ## ---- one analysis set for the whole profile ---------------------------
  ## Every component in the battery drops rows with a missing score, a
  ## missing or negative time, or a missing event. Doing it once here means
  ## the n printed in the profile is the n every table was computed on, and
  ## the stratum-specific models are fitted on the same people as the overall
  ## one.
  keep <- is.finite(s_all) & is.finite(tt_all) & tt_all >= 0 & !is.na(ev_all)
  cv <- .profile_frame_arg(covariates, n_all, "covariates")
  byd <- .profile_frame_arg(by, n_all, "by")
  if (!is.null(cv)) keep <- keep & stats::complete.cases(cv)
  if (!is.null(byd)) keep <- keep & stats::complete.cases(byd)
  if (!any(keep)) {
    stop("No complete observations: every row has a missing score, time, ",
         "event or covariate.", call. = FALSE)
  }

  s <- s_all[keep]
  tt <- tt_all[keep]
  ev <- ev_all[keep]
  if (!is.null(cv)) cv <- cv[keep, , drop = FALSE]
  if (!is.null(byd)) byd <- byd[keep, , drop = FALSE]
  n <- length(s)
  n_events <- sum(ev == 1L)
  if (n_events < 5L) {
    stop(sprintf("Only %d events in the analysis set; a follow-up profile ",
                 "needs more.", n_events), call. = FALSE)
  }

  lab <- if (is.null(label)) candidate else as.character(label)[1L]
  sd0 <- if (is.null(seed)) NULL else as.integer(seed)[1L]

  res <- list()
  st <- vector("list", length(.profile_components))
  names(st) <- .profile_components

  grab <- function(key, fun) {
    if (key %in% skip) {
      st[[key]] <<- data.frame(component = key, state = "skipped",
                               message = "not requested",
                               stringsAsFactors = FALSE)
      return(invisible(NULL))
    }
    r <- tryCatch(list(ok = TRUE, value = fun(), msg = NA_character_),
                  error = function(e) list(ok = FALSE, value = NULL,
                                           msg = conditionMessage(e)))
    if (r$ok) {
      res[[key]] <<- r$value
      st[[key]] <<- data.frame(component = key, state = "ok",
                               message = NA_character_,
                               stringsAsFactors = FALSE)
    } else {
      st[[key]] <<- data.frame(component = key, state = "failed",
                               message = r$msg, stringsAsFactors = FALSE)
    }
    invisible(NULL)
  }

  ## A component that was never configured is not a failure. Saying so
  ## matters: "failed" sends the reader looking for a convergence problem
  ## that does not exist.
  mark <- function(key, msg) {
    st[[key]] <<- data.frame(component = key, state = "skipped",
                             message = msg, stringsAsFactors = FALSE)
    invisible(NULL)
  }

  ## 1. univariable and adjusted hazard ratio ----------------------------
  grab("hazard", function() {
    .profile_hazard(s, tt, ev, cv, standardize = standardize,
                    conf_level = conf_level)
  })

  ## 2. quantile groups --------------------------------------------------
  grab("quartiles", function() {
    cox_quartiles(s, tt, ev, covariates = cv, n_groups = n_groups,
                  conf_level = conf_level, label = lab)
  })

  ## 3. dose-response ----------------------------------------------------
  grab("rcs", function() {
    cox_rcs(s, tt, ev, covariates = cv, knots = knots,
            conf_level = conf_level, label = lab)
  })

  ## 4. added value over the base model ----------------------------------
  if (is.null(cv)) {
    mark("increment", paste0("no `covariates`: there is no base model for ",
                             "the marker to add to"))
  } else {
    grab("increment", function() {
      cox_increment(s, tt, ev, base = cv, standardize = standardize,
                    n_boot = n_boot, conf_level = conf_level,
                    seed = sd0, label = lab)
    })
  }

  ## 5. optimism ---------------------------------------------------------
  grab("optimism", function() {
    cox_optimism(s, tt, ev, covariates = cv, standardize = standardize,
                 n_boot = n_boot, seed = sd0, label = lab)
  })

  ## 6. proportional hazards ---------------------------------------------
  grab("ph", function() {
    ph_cox(s, tt, ev, covariates = cv, standardize = standardize,
           label = lab)
  })

  ## 7. cut point --------------------------------------------------------
  grab("cutoff", function() {
    .cutoff_maxstat(s, tt, ev, min_group_frac = min_group_frac,
                    n_cut = n_cut, n_perm = n_perm)
  })

  ## 8. cut point stability ----------------------------------------------
  grab("stability", function() {
    cutoff_stability(s, tt, ev, n_boot = n_boot,
                     min_group_frac = min_group_frac, n_cut = n_cut,
                     conf_level = conf_level, seed = sd0,
                     label = lab)
  })

  ## 9. subgroups --------------------------------------------------------
  ## The split comes from component 7 rather than being recomputed, so the
  ## stratum-specific hazard ratios and the overall split describe the same
  ## two groups. With no cut point available the marker is left continuous.
  if (is.null(byd)) {
    mark("subgroup", "no `by`: there is no stratifier to subgroup on")
  } else {
    grab("subgroup", function() {
      ct <- if (!is.null(res$cutoff) && is.finite(res$cutoff$cutoff[1L])) {
        res$cutoff$cutoff[1L]
      } else NULL
      cox_subgroup(s, tt, ev, by = byd, covariates = cv, cut = ct,
                   standardize = standardize)
    })
  }

  status <- do.call(rbind, st)
  rownames(status) <- NULL

  structure(list(
    call = match.call(),
    label = lab,
    candidate = candidate,
    expr = expr,
    picked = picked,
    n = n,
    n_events = n_events,
    data = data.frame(time = tt, status = ev, score = s,
                      stringsAsFactors = FALSE),
    covariates = if (is.null(cv)) character(0) else names(cv),
    strata = if (is.null(byd)) character(0) else names(byd),
    hazard = res$hazard,
    quartiles = res$quartiles,
    rcs = res$rcs,
    increment = res$increment,
    optimism = res$optimism,
    ph = res$ph,
    cutoff = res$cutoff,
    stability = res$stability,
    subgroup = res$subgroup,
    status = status,
    settings = list(n_boot = as.integer(n_boot), n_perm = as.integer(n_perm),
                    seed = sd0, knots = as.integer(knots),
                    n_groups = as.integer(n_groups),
                    min_group_frac = min_group_frac,
                    n_cut = if (is.finite(n_cut)) as.integer(n_cut) else Inf,
                    standardize = standardize, conf_level = conf_level,
                    skipped = skip)),
    class = "icare_profile")
}

#' Component names of a prognostic profile
#'
#' @description
#' The nine components [cox_profile()] can run, in the order they are
#' reported. Exported as an internal constant only; the names are documented
#' on `cox_profile()` itself.
#'
#' @keywords internal
.profile_components <- c("hazard", "quartiles", "rcs", "increment",
                         "optimism", "ph", "cutoff", "stability", "subgroup")

#' Coerce an optional data.frame argument and check its length
#'
#' @param v The user's argument, or `NULL`.
#' @param n Expected number of rows.
#' @param what Argument name, for the message.
#' @return A data.frame or `NULL`.
#' @keywords internal
.profile_frame_arg <- function(v, n, what) {
  if (is.null(v)) return(NULL)
  d <- as.data.frame(v, stringsAsFactors = FALSE)
  if (nrow(d) != n) {
    stop(sprintf("`%s` has %d rows but the marker has %d values.",
                 what, nrow(d), n), call. = FALSE)
  }
  nm <- names(d)
  if (is.null(nm) || any(!nzchar(nm))) {
    stop(sprintf("`%s` must have named columns.", what), call. = FALSE)
  }
  d
}

#' Pull one column out of an IcareStat, derived or raw
#'
#' @param x An `IcareStat`.
#' @param candidate Column name.
#' @return A numeric vector.
#' @keywords internal
.profile_column <- function(x, candidate) {
  candidate <- as.character(candidate)[1L]
  if (candidate %in% names(x@derived.data)) {
    return(as.numeric(x@derived.data[[candidate]]))
  }
  if (candidate %in% names(x@raw.data)) {
    return(as.numeric(x@raw.data[[candidate]]))
  }
  stop(sprintf(paste0("'%s' is neither a derived nor a raw column; ",
                      "`candidate` must name a column of `derived.data` ",
                      "or `raw.data`."), candidate), call. = FALSE)
}

#' The derivation formula behind a derived column
#'
#' @param x An `IcareStat`.
#' @param candidate Column name.
#' @return A length-one character, or `NA` for a raw column.
#' @keywords internal
.profile_expr <- function(x, candidate) {
  nm <- vapply(x@derived.info, function(z) as.character(z$name)[1L], "")
  i <- match(as.character(candidate)[1L], nm)
  if (is.na(i)) return(NA_character_)
  as.character(x@derived.info[[i]]$expr)[1L]
}

#' Screen every candidate and return the one with the largest C-index
#'
#' @param x An `IcareStat`.
#' @param time,status Outcome vectors.
#' @param progress Logical, passed to [cox_derived()].
#' @return A length-one character.
#' @keywords internal
.profile_pick <- function(x, time, status, progress = TRUE) {
  cx <- cox_derived(x, time, status, progress = progress)
  ci <- suppressWarnings(as.numeric(cx$c_index))
  if (!any(is.finite(ci))) {
    stop("No candidate could be scored on this outcome; pass `candidate` ",
         "explicitly.", call. = FALSE)
  }
  ci[!is.finite(ci)] <- -Inf
  as.character(cx$name[which.max(ci)][1L])
}

#' Univariable and adjusted hazard ratio for one marker
#'
#' @description
#' The one table the battery needs and no exported function provides on its
#' own: [cox_table()] does it for a whole candidate set against an
#' `IcareStat`, and returns a wide table that is awkward to read for a single
#' marker.
#'
#' @param score Numeric marker.
#' @param time,status Outcome vectors.
#' @param covariates Optional data.frame.
#' @param standardize Logical, per standard deviation or per unit.
#' @param conf_level Numeric.
#' @return A one-row data.frame.
#' @keywords internal
.profile_hazard <- function(score, time, status, covariates = NULL,
                            standardize = TRUE, conf_level = 0.95) {
  fr <- .cox_frame(score, time, status, covariates, standardize = standardize)
  d <- fr$data
  if (fr$n < 20L || fr$n_events < 5L) {
    stop("Too few observations or events to fit a Cox model.", call. = FALSE)
  }
  z <- stats::qnorm(1 - (1 - conf_level) / 2)
  one <- function(fit) {
    cf <- stats::coef(fit)
    if (!"score" %in% names(cf)) {
      stop("The coefficient of the marker dropped out of the model.",
           call. = FALSE)
    }
    se <- sqrt(stats::vcov(fit)["score", "score"])
    if (!is.finite(se) || se <= 0) {
      stop("The standard error of the marker coefficient is not estimable.",
           call. = FALSE)
    }
    b <- cf[["score"]]
    c(hr = unname(exp(b)), low = unname(exp(b - z * se)),
      high = unname(exp(b + z * se)),
      p = unname(2 * stats::pnorm(-abs(b / se))))
  }
  base_names <- setdiff(names(d), c("time", "status", "score"))
  f1 <- .cox_fit(d[, c("time", "status", "score"), drop = FALSE])
  if (inherits(f1, "try-error")) {
    stop("The univariable Cox model did not converge.", call. = FALSE)
  }
  h1 <- one(f1)
  c1 <- .c_index_lp(d$time, d$status, as.vector(stats::predict(f1)))
  if (length(base_names)) {
    f2 <- .cox_fit(d)
    if (inherits(f2, "try-error")) {
      stop("The adjusted Cox model did not converge.", call. = FALSE)
    }
    h2 <- one(f2)
    c2 <- .c_index_lp(d$time, d$status, as.vector(stats::predict(f2)))
  } else {
    h2 <- h1
    c2 <- c1
  }
  data.frame(
    n = fr$n, events = fr$n_events,
    hr_uni = h1[["hr"]], uni_low = h1[["low"]], uni_high = h1[["high"]],
    p_uni = h1[["p"]],
    hr_adj = h2[["hr"]], adj_low = h2[["low"]], adj_high = h2[["high"]],
    p_adj = h2[["p"]],
    c_uni = c1, c_adj = c2,
    adjusted = if (length(base_names)) paste(base_names, collapse = ", ")
      else "none",
    stringsAsFactors = FALSE)
}

## ---- formatting helpers -------------------------------------------------

#' @keywords internal
.pf_num <- function(v, d = 2L) {
  ifelse(is.finite(v), formatC(v, format = "f", digits = d), "-")
}

#' @keywords internal
.pf_ci <- function(est, lo, hi, d = 2L) {
  ifelse(is.finite(est), sprintf("%.*f (%.*f-%.*f)", d, est, d, lo, d, hi),
         "-")
}

#' @keywords internal
.pf_p <- function(p) {
  if (!is.finite(p)) return("-")
  if (p < 0.001) return("<0.001")
  sprintf("%.3f", p)
}

#' Format a cut point without losing the decimals that matter
#'
#' @details
#' `%.4g` turns -123.25 into -123.2, which is the one number in the profile a
#' reader is most likely to re-use by hand in another script, so the cut is
#' formatted with six significant digits instead.
#'
#' @param v Numeric vector.
#' @return A character vector.
#' @keywords internal
.pf_cut <- function(v) {
  ifelse(is.finite(v), as.character(signif(v, 6)), "-")
}

#' @keywords internal
.pf_pp <- function(p) paste0("P", .fmt_p_vec(p))

#' @keywords internal
.pf_line <- function(tag, value) {
  cat(sprintf("  %-27s %s\n", tag, value))
}

#' @keywords internal
.pf_pct <- function(v) {
  ifelse(is.finite(v), sprintf("%.0f%%", 100 * v), "-")
}

## ---- methods ------------------------------------------------------------

#' @rdname cox_profile
#' @param ... Ignored.
#' @export
print.icare_profile <- function(x, ...) {
  cat(sprintf("<icare_profile>  %s\n", x$label))
  if (!is.na(x$expr) && !identical(x$expr, x$label)) {
    cat(sprintf("  %s\n", x$expr))
  }
  who <- if (length(x$covariates)) {
    sprintf("adjusted for %s", paste(x$covariates, collapse = ", "))
  } else "unadjusted"
  cat(sprintf("  n = %d, events = %d (%.0f%%)   %s\n",
              x$n, x$n_events, 100 * x$n_events / max(1L, x$n), who))
  if (isTRUE(x$settings$standardize)) cat("  hazard ratios per standard deviation\n")

  h <- x$hazard
  if (!is.null(h)) {
    if (!identical(h$adjusted[1L], "none")) {
      .pf_line("Adjusted HR", sprintf("%s   %s",
                                      .pf_ci(h$hr_adj, h$adj_low, h$adj_high),
                                      .pf_pp(h$p_adj)))
      .pf_line("  univariable", sprintf("%s   %s",
                                        .pf_ci(h$hr_uni, h$uni_low, h$uni_high),
                                        .pf_pp(h$p_uni)))
    } else {
      .pf_line("HR", sprintf("%s   %s",
                             .pf_ci(h$hr_uni, h$uni_low, h$uni_high),
                             .pf_pp(h$p_uni)))
    }
  }

  q <- x$quartiles
  if (!is.null(q)) {
    top <- q$table[nrow(q$table), , drop = FALSE]
    .pf_line(sprintf("Q%d vs Q%d", nrow(q$table), 1L),
             sprintf("%s   trend %s",
                     .pf_ci(top$hr, top$hr_low, top$hr_high),
                     .pf_pp(q$p_trend)))
  }

  r <- x$rcs
  if (!is.null(r)) {
    .pf_line(sprintf("Non-linearity (%d knots)", length(r$knots)),
             sprintf("%s   overall %s", .pf_pp(r$p_nonlinear),
                     .pf_pp(r$p_overall)))
  }

  inc <- x$increment
  if (!is.null(inc)) {
    .pf_line("Increment over base",
             sprintf("dC %+.3f (%+.3f to %+.3f)   LR %s",
                     inc$delta, inc$delta_low, inc$delta_high,
                     .pf_pp(inc$lr_p)))
    if (is.finite(inc$p_boot)) {
      .pf_line("  bootstrap p for dC", .pf_p(inc$p_boot))
    }
  }

  op <- x$optimism
  if (!is.null(op)) {
    .pf_line("Optimism-corrected C",
             sprintf("%s   apparent %s, optimism %s",
                     .pf_num(op$c_corrected[1L], 3L),
                     .pf_num(op$c_apparent[1L], 3L),
                     .pf_num(op$optimism[1L], 3L)))
  }

  ph <- x$ph
  if (!is.null(ph)) {
    g <- ph$table[ph$table$term == "GLOBAL", , drop = FALSE]
    if (nrow(g)) {
      .pf_line("Proportional hazards", sprintf("global %s", .pf_pp(g$p.value[1L])))
    }
  }

  ct <- x$cutoff
  if (!is.null(ct)) {
    .pf_line("Cut point",
             sprintf("%s   %s   HR %s", .pf_cut(ct$cutoff[1L]),
                     .pf_pp(ct$p.perm[1L]),
                     .pf_ci(ct$hr[1L], ct$hr_low[1L], ct$hr_high[1L])))
  }

  sb <- x$stability
  if (!is.null(sb)) {
    .pf_line("Cut stability",
             sprintf("%s of %d replicates within %.2f IQR   range %s to %s",
                     .pf_pct(sb$share), sb$n_boot, sb$tol,
                     .pf_cut(sb$ci_low), .pf_cut(sb$ci_high)))
  }

  sg <- x$subgroup
  if (!is.null(sg)) {
    hd <- sg[!is.na(sg$is_header) & sg$is_header, , drop = FALSE]
    if (nrow(hd)) {
      for (i in seq_len(nrow(hd))) {
        .pf_line(sprintf("Interaction (%s)", hd$variable[i]),
                 .pf_pp(hd$p_interaction[i]))
      }
    }
  }

  notok <- x$status[x$status$state != "ok", , drop = FALSE]
  if (nrow(notok)) {
    cat("\n")
    for (i in seq_len(nrow(notok))) {
      cat(sprintf("  [%s] %s: %s\n", notok$state[i], notok$component[i],
                  notok$message[i]))
    }
  }
  invisible(x)
}

#' Tidy a prognostic profile into a table
#'
#' @description
#' Flattens an `icare_profile` into one long table, one row per number, so
#' that a results section can be assembled by binding rows rather than by
#' copying figures out of the console.
#'
#' @details
#' The `value` column is numeric and the `display` column is the same number
#' formatted the way the `print()` method shows it, so a manuscript table can
#' use `display` for the cells and `value` for anything that still needs
#' arithmetic. Rows carry the `component` they came from, which makes
#' [subset()] the natural way to pull out one block.
#'
#' @param object An `icare_profile` object.
#' @param ... Ignored.
#'
#' @return A data.frame with `component`, `metric`, `value` and `display`.
#'
#' @examples
#' data(utuc_plasma)
#' keep <- !is.na(utuc_plasma$os_months) & !is.na(utuc_plasma$os_event)
#' d <- utuc_plasma[keep, ]
#' st <- create_stat(raw.data  = d[, c("WBC", "LYM", "NEU", "PLT", "HGB")],
#'                   info.data = d[, c("id", "os_months", "os_event")])
#' st <- derive_candidates(st, arity = 2L, verbose = FALSE)
#' p <- cox_profile(st, st@info.data$os_months, st@info.data$os_event,
#'                  candidate = "NEU_sub_HGB", n_boot = 50, n_perm = 50,
#'                  seed = 1, skip = c("subgroup", "increment"))
#' subset(summary(p), component == "rcs")
#'
#' @export
summary.icare_profile <- function(object, ...) {
  rows <- list()
  add <- function(component, metric, value, display) {
    rows[[length(rows) + 1L]] <<- data.frame(
      component = component, metric = metric,
      value = as.numeric(value), display = as.character(display),
      stringsAsFactors = FALSE)
  }

  add("profile", "n", object$n, as.character(object$n))
  add("profile", "events", object$n_events, as.character(object$n_events))

  h <- object$hazard
  if (!is.null(h)) {
    add("hazard", "HR per SD (univariable)", h$hr_uni[1L],
        .pf_ci(h$hr_uni, h$uni_low, h$uni_high))
    add("hazard", "p (univariable)", h$p_uni[1L], .pf_p(h$p_uni))
    if (!identical(h$adjusted[1L], "none")) {
      add("hazard", "HR per SD (adjusted)", h$hr_adj[1L],
          .pf_ci(h$hr_adj, h$adj_low, h$adj_high))
      add("hazard", "p (adjusted)", h$p_adj[1L], .pf_p(h$p_adj))
      add("hazard", "C-index (adjusted model)", h$c_adj[1L], .pf_num(h$c_adj, 3L))
    }
  }

  q <- object$quartiles
  if (!is.null(q)) {
    top <- q$table[nrow(q$table), , drop = FALSE]
    add("quartiles", "HR (top vs bottom group)", top$hr[1L],
        .pf_ci(top$hr, top$hr_low, top$hr_high))
    add("quartiles", "p for trend", q$p_trend, .pf_p(q$p_trend))
    add("quartiles", "p for any group difference", q$p_group, .pf_p(q$p_group))
  }

  r <- object$rcs
  if (!is.null(r)) {
    add("rcs", "p overall", r$p_overall, .pf_p(r$p_overall))
    add("rcs", "p linear", r$p_linear, .pf_p(r$p_linear))
    add("rcs", "p non-linear", r$p_nonlinear, .pf_p(r$p_nonlinear))
  }

  inc <- object$increment
  if (!is.null(inc)) {
    add("increment", "delta C-index", inc$delta,
        sprintf("%+.3f (%+.3f to %+.3f)", inc$delta, inc$delta_low,
                inc$delta_high))
    add("increment", "p (likelihood ratio)", inc$lr_p, .pf_p(inc$lr_p))
    add("increment", "p (bootstrap)", inc$p_boot, .pf_p(inc$p_boot))
    add("increment", "HR per SD (adjusted)", inc$hr[1L],
        .pf_ci(inc$hr, inc$hr_low, inc$hr_high))
  }

  op <- object$optimism
  if (!is.null(op)) {
    add("optimism", "apparent C-index", op$c_apparent[1L], .pf_num(op$c_apparent, 3L))
    add("optimism", "optimism", op$optimism[1L], .pf_num(op$optimism, 3L))
    add("optimism", "corrected C-index", op$c_corrected[1L],
        .pf_num(op$c_corrected, 3L))
  }

  ph <- object$ph
  if (!is.null(ph)) {
    g <- ph$table[ph$table$term == "GLOBAL", , drop = FALSE]
    if (nrow(g)) add("ph", "global p", g$p.value[1L], .pf_p(g$p.value[1L]))
    ## with no covariates the global test *is* the marker's test, and listing
    ## it twice reads like two different results
    if (nrow(ph$table) > 2L) {
      for (i in seq_len(nrow(ph$table))) {
        if (ph$table$term[i] == "GLOBAL") next
        add("ph", sprintf("p for %s", ph$table$term[i]), ph$table$p.value[i],
            .pf_p(ph$table$p.value[i]))
      }
    }
  }

  ct <- object$cutoff
  if (!is.null(ct)) {
    add("cutoff", "cut point", ct$cutoff[1L], .pf_cut(ct$cutoff[1L]))
    add("cutoff", "p (permutation)", ct$p.perm[1L], .pf_p(ct$p.perm[1L]))
    add("cutoff", "HR above cut", ct$hr[1L], .pf_ci(ct$hr, ct$hr_low, ct$hr_high))
  }

  sb <- object$stability
  if (!is.null(sb)) {
    add("stability", "share of replicates", sb$share, .pf_pct(sb$share))
    add("stability", "cut, 2.5th percentile", sb$ci_low,
        .pf_cut(sb$ci_low))
    add("stability", "cut, 97.5th percentile", sb$ci_high,
        .pf_cut(sb$ci_high))
  }

  sg <- object$subgroup
  if (!is.null(sg)) {
    hd <- sg[!is.na(sg$is_header) & sg$is_header, , drop = FALSE]
    for (i in seq_len(nrow(hd))) {
      add("subgroup", sprintf("interaction p (%s)", hd$variable[i]),
          hd$p_interaction[i], .pf_p(hd$p_interaction[i]))
    }
  }

  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  structure(out, label = object$label,
            class = c("icare_profile_summary", "data.frame"))
}

#' Print a tidy profile summary
#'
#' @description
#' Groups the long table by component so that the eleven numbers from a
#' profile read as nine blocks rather than as one undifferentiated column.
#'
#' @param x An `icare_profile_summary` object.
#' @param ... Ignored.
#'
#' @return `x`, invisibly.
#'
#' @export
print.icare_profile_summary <- function(x, ...) {
  d <- as.data.frame(x)
  cat(sprintf("<summary.icare_profile>  %s\n", attr(x, "label")))
  prev <- NULL
  for (i in seq_len(nrow(d))) {
    if (!identical(prev, d$component[i])) {
      if (!is.null(prev)) cat("\n")
      cat(sprintf("  %s\n", d$component[i]))
      prev <- d$component[i]
    }
    cat(sprintf("    %-34s %s\n", d$metric[i], d$display[i]))
  }
  invisible(x)
}

#' @rdname cox_profile
#' @param which Character vector of panels: any of `"rcs"`, `"km"`, `"ph"`,
#'   `"cutoff"`, `"forest"`, or `"all"` (the first four in a 2 by 2 panel).
#'   A single panel is returned rather than drawn, so that it can be saved
#'   with [ggplot2::ggsave()]; note that `"km"` comes back as a grob, not a
#'   ggplot, because the numbers-at-risk table is a two-panel figure (see
#'   [plot_km()]). Two or more panels are drawn on the current device and
#'   `NULL` is returned, because a multi-panel figure needs a device to be of
#'   any use: open one with [png()] and call [grid::grid.draw()] on the
#'   result, or simply call `plot(profile, "all")` inside a device.
#' @param theme A ggplot2 theme, passed to the individual plot functions.
#' @export
plot.icare_profile <- function(x, which = c("rcs", "km", "ph", "cutoff"),
                               theme = NULL, ...) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is required for plotting.", call. = FALSE)
  }
  choices <- c("rcs", "km", "ph", "cutoff", "forest", "all")
  which <- match.arg(which, choices, several.ok = TRUE)
  if ("all" %in% which) which <- c("rcs", "km", "ph", "cutoff")
  which <- unique(which)

  plots <- list()
  for (w in which) {
    p <- switch(
      w,
      rcs = if (is.null(x$rcs)) NULL else plot_rcs(
        x$rcs, cut = if (is.null(x$cutoff)) NULL else x$cutoff$cutoff[1L],
        theme = theme),
      km = {
        if (is.null(x$cutoff) || !is.finite(x$cutoff$cutoff[1L])) {
          g <- x$data$score > stats::median(x$data$score)
          lab <- "Above median"
        } else {
          g <- x$data$score > x$cutoff$cutoff[1L]
          lab <- paste0("Above ", .pf_cut(x$cutoff$cutoff[1L]))
        }
        plot_km(x$data$time, x$data$status,
                factor(ifelse(g, lab, "At or below"),
                       levels = c("At or below", lab)),
                risk_table = TRUE, theme = theme, draw = FALSE)
      },
      ph = if (is.null(x$ph)) NULL else plot_ph(x$ph, theme = theme),
      cutoff = if (is.null(x$stability)) NULL else
        plot_cutoff_stability(x$stability, theme = theme),
      forest = if (is.null(x$subgroup)) NULL else
        plot_forest(x$subgroup, theme = theme)
    )
    if (!is.null(p)) plots[[w]] <- p
  }

  if (!length(plots)) {
    stop("None of the requested panels could be drawn; the profile has no ",
         "estimable component for them.", call. = FALSE)
  }
  if (length(plots) == 1L) return(plots[[1L]])
  .draw_panels(plots)
  invisible(NULL)
}

#' Draw ggplot objects in a grid panel
#'
#' @description
#' Two panels side by side, three or more in a two-column grid. Written
#' against `grid` directly rather than pulling in a patchwork-style
#' dependency for what is a four-line loop.
#'
#' @details
#' `plot_km()` returns a grob rather than a ggplot when it is asked for a
#' numbers-at-risk table, because a two-panel figure with a risk strip cannot
#' be expressed as a single ggplot. Those grobs are drawn as they are; ggplot
#' objects are converted with `ggplotGrob()` first.
#'
#' @param plots A named list of ggplot objects or grobs.
#' @return `NULL`, invisibly. Called for its drawing side effect.
#' @keywords internal
.draw_panels <- function(plots) {
  n <- length(plots)
  nc <- if (n == 1L) 1L else 2L
  nr <- ceiling(n / nc)
  grid::grid.newpage()
  grid::pushViewport(grid::viewport(layout = grid::grid.layout(nr, nc)))
  on.exit(grid::popViewport(), add = TRUE)
  for (i in seq_len(n)) {
    r <- ceiling(i / nc)
    c <- (i - 1L) %% nc + 1L
    grid::pushViewport(grid::viewport(layout.pos.row = r,
                                      layout.pos.col = c))
    g <- plots[[i]]
    if (!inherits(g, "grob")) g <- ggplot2::ggplotGrob(g)
    grid::grid.draw(g)
    grid::popViewport()
  }
  invisible(NULL)
}
