#' Subgroup hazard ratios and interaction tests
#'
#' @description
#' Produces the table behind a subgroup forest plot: one estimate per level
#' of each stratifying variable, holding the same adjustment set, plus the
#' test of whether the marker's effect differs between those levels.
#'
#' @details
#' ## Why this is a function and not fifteen `coxph()` calls
#'
#' The usual hand-written version fits a model per stratum, then types the
#' numbers into a data.frame for the figure. That transcription is where
#' published forest plots go wrong: a confidence interval picked up from the
#' wrong line, a stratum that silently changed its adjustment set, an
#' interaction p-value carried over from an earlier run. Building the table
#' from the models in one step removes the copying.
#'
#' ## The adjustment set inside a stratum
#'
#' A model fitted within "age < 60" cannot also adjust for age. This
#' function removes from the adjustment set (i) any covariate whose name
#' matches the stratifier and (ii) any covariate that is constant inside the
#' stratum. The `adjusted` column of the result records what was actually
#' used for each row, so the table can be checked rather than trusted.
#'
#' A caveat the function cannot fix for you: a stratifier derived from a
#' covariate, such as an `age_group` cut from `age`, does not match `age` by
#' name and `age` is not constant within either group. Drop `age` from
#' `covariates` yourself in that case, or the model will adjust for the
#' variable it is stratifying on.
#'
#' ## Reading the interaction test
#'
#' The interaction p-value asks whether the effect differs across levels. It
#' is not a test of whether the marker works in each subgroup, and a
#' non-significant interaction is not evidence that the effects are the
#' same — the test is badly underpowered in the small strata that subgroup
#' analyses are usually made of. Report the stratum-specific estimates with
#' their intervals and let the interaction test sit beside them as context,
#' not as a gate.
#'
#' ## What the hazard ratio is
#'
#' When `cut` is supplied the comparison is always the group above the cut
#' against the group below it, and the hazard ratio of a protective marker
#' is therefore below 1. That asymmetry is deliberate: relabelling the
#' groups to keep every ratio above 1 would make two markers with opposite
#' directions look alike. Without `cut` the marker stays continuous and the
#' hazard ratio is per standard deviation (`standardize = TRUE`) or per unit.
#'
#' @param score Numeric vector, or a two-level factor/character vector. A
#'   numeric vector is kept continuous unless `cut` is given.
#' @param time Numeric vector of follow-up times.
#' @param status Event indicator, 0/1.
#' @param by A data.frame of stratifying variables. Every column must be a
#'   factor or a character vector; cut numeric variables first.
#' @param covariates Optional data.frame of adjustment variables.
#' @param cut Optional numeric cut point. When supplied, `score` is split
#'   into "Low" (`<= cut`) and "High" (`> cut`).
#' @param standardize Logical. For a continuous marker, scale it to unit
#'   standard deviation so the hazard ratio reads per SD.
#' @param min_events Integer. Strata with fewer events are reported with
#'   `NA` estimates rather than dropped silently.
#'
#' @return A data.frame of class `icare_subgroup` with one row per estimate
#'   and the columns `variable`, `level`, `n`, `events`, `hr`, `hr_low`,
#'   `hr_high`, `p.value`, `p_interaction`, `is_header`, `name`, `label`
#'   and `adjusted`. Header rows carry the interaction p-value and no
#'   estimate. The frame is directly plotable with [plot_forest()], which
#'   reads `label` for the indented row names.
#'
#' @seealso [plot_forest()], [cox_table()], [ph_cox()]
#'
#' @export
#'
#' @examples
#' set.seed(15)
#' n <- 600
#' x <- data.frame(a = rlnorm(n), b = rlnorm(n))
#' r <- x$a / x$b
#' sex <- sample(c("Female", "Male"), n, TRUE)
#' stage <- sample(c("I-II", "III", "IV"), n, TRUE)
#' ## the marker matters more in men -- the interaction should show it
#' eff <- 0.55 * scale(log(r)) * ifelse(sex == "Male", 1.6, 0.5)
#' time <- rexp(n, exp(as.numeric(eff) - mean(as.numeric(eff))))
#' status <- rbinom(n, 1, 0.65)
#'
#' sg <- cox_subgroup(r, time, status,
#'                    by = data.frame(sex = sex, stage = stage),
#'                    covariates = data.frame(age = rnorm(n, 62, 9)),
#'                    cut = 1)
#' sg
cox_subgroup <- function(score, time, status, by, covariates = NULL,
                         cut = NULL, standardize = TRUE, min_events = 5L) {
  if (!requireNamespace("survival", quietly = TRUE)) {
    stop("Package 'survival' is required for Cox models.", call. = FALSE)
  }
  time <- as.numeric(time)
  status <- .as_event(status)
  n <- length(time)
  if (length(status) != n) {
    stop("`time` and `status` must have the same length.", call. = FALSE)
  }

  ## ---- the marker ------------------------------------------------------
  score_label <- "marker"
  if (is.factor(score) || is.character(score)) {
    sc <- factor(score)
    if (nlevels(sc) != 2L) {
      stop("A factor `score` must have exactly two levels.", call. = FALSE)
    }
    if (length(sc) != n) stop("`score` and `time` differ in length.", call. = FALSE)
    ref_lv <- levels(sc)[1L]
    alt_lv <- levels(sc)[2L]
    sc_num <- as.integer(sc == alt_lv)
    score_kind <- "binary"
    score_label <- sprintf("%s vs %s", alt_lv, ref_lv)
  } else {
    sv <- as.numeric(score)
    if (length(sv) != n) stop("`score` and `time` differ in length.", call. = FALSE)
    if (!is.null(cut)) {
      cut <- as.numeric(cut)[1L]
      if (!is.finite(cut)) stop("`cut` must be a finite number.", call. = FALSE)
      sc <- factor(ifelse(sv > cut, "High", "Low"), levels = c("Low", "High"))
      sc_num <- as.integer(sc == "High")
      score_kind <- "binary"
      score_label <- sprintf("High (>%.3g) vs Low", cut)
    } else {
      sc <- sv
      sc_num <- sv
      score_kind <- "continuous"
      score_label <- if (isTRUE(standardize)) "per SD" else "per unit"
    }
  }

  ## ---- the strata ------------------------------------------------------
  if (is.null(by)) stop("`by` is required: at least one stratifying variable.",
                        call. = FALSE)
  by <- as.data.frame(by, stringsAsFactors = FALSE)
  if (nrow(by) != n) {
    stop(sprintf("`by` has %d rows but `time` has %d.", nrow(by), n),
         call. = FALSE)
  }
  bad_num <- names(by)[vapply(by, is.numeric, logical(1))]
  if (length(bad_num)) {
    stop(sprintf(paste0("Stratifying variable(s) %s are numeric. Cut them ",
                        "first, e.g. cut(age, c(-Inf, 60, Inf), ",
                        "c('<60', '>=60')), so that the strata are explicit ",
                        "in the table."),
                 paste(sprintf("'%s'", bad_num), collapse = ", ")),
         call. = FALSE)
  }
  by[] <- lapply(by, function(v) {
    if (is.factor(v)) droplevels(v) else factor(v)
  })
  for (v in names(by)) {
    if (nlevels(by[[v]]) < 2L) {
      stop(sprintf("Stratifying variable '%s' has fewer than two levels.", v),
           call. = FALSE)
    }
  }

  cv <- NULL
  if (!is.null(covariates)) {
    cv <- as.data.frame(covariates, stringsAsFactors = FALSE)
    if (nrow(cv) != n) {
      stop(sprintf("`covariates` has %d rows but `time` has %d.",
                   nrow(cv), n), call. = FALSE)
    }
  }

  keep <- is.finite(time) & !is.na(status) & !is.na(sc_num)
  if (is.null(cut) && score_kind == "continuous") keep <- keep & is.finite(sc)
  if (!is.null(cv)) keep <- keep & stats::complete.cases(cv)
  keep <- keep & stats::complete.cases(by)

  tt <- time[keep]
  ev <- status[keep]
  s_num <- sc_num[keep]
  ## the model column is always numeric: 0/1 for a two-group marker, the
  ## (optionally standardised) value for a continuous one. Keeping it numeric
  ## is what makes the coefficient name `score` in every stratum, which is
  ## what the tabulation below relies on.
  s_val <- if (score_kind == "continuous") as.numeric(sc)[keep] else s_num
  bd <- by[keep, , drop = FALSE]
  cvd <- if (is.null(cv)) NULL else cv[keep, , drop = FALSE]
  nn <- length(tt)

  if (isTRUE(standardize) && score_kind == "continuous") {
    sdv <- stats::sd(s_val)
    if (is.finite(sdv) && sdv > 0) s_val <- (s_val - mean(s_val)) / sdv
  }

  ## the score column is named `score` so that the interaction formula is
  ## independent of whatever the caller called their variable
  fit_one <- function(idx, strat_name) {
    if (length(idx) < 10L) return(NULL)
    dat <- data.frame(time = tt[idx], status = ev[idx],
                      score = s_val[idx], stringsAsFactors = FALSE)
    adj <- character(0)
    if (!is.null(cvd)) {
      cand <- setdiff(names(cvd), strat_name)
      adj <- cand[vapply(cand, function(v) {
        x <- cvd[idx, v]
        length(unique(x[!is.na(x)])) > 1L
      }, logical(1))]
      if (length(adj)) dat <- cbind(dat, cvd[idx, adj, drop = FALSE])
    }
    if (sum(dat$status == 1L) < min_events) return(NULL)
    f <- .cox_fit(dat)
    if (inherits(f, "try-error")) return(NULL)
    cf <- stats::coef(f)
    if (!"score" %in% names(cf)) return(NULL)
    V <- stats::vcov(f)
    se <- sqrt(V["score", "score"])
    if (!is.finite(se) || se <= 0) return(NULL)
    z <- stats::qnorm(0.975)
    list(hr = exp(cf[["score"]]),
         low = exp(cf[["score"]] - z * se),
         high = exp(cf[["score"]] + z * se),
         p = 2 * stats::pnorm(-abs(cf[["score"]] / se)),
         n = nrow(dat), events = sum(dat$status == 1L),
         adjusted = if (length(adj)) paste(adj, collapse = ", ") else "none")
  }

  ## ---- overall row -----------------------------------------------------
  ## One row, not a heading plus a row: the whole-cohort estimate is itself
  ## a line of the figure, and the reference against which the strata are
  ## read.
  all_fit <- fit_one(seq_len(nn), "")
  row_overall <- data.frame(
    variable = "Overall", level = score_label, n = nn, events = sum(ev == 1L),
    hr = if (is.null(all_fit)) NA_real_ else all_fit$hr,
    hr_low = if (is.null(all_fit)) NA_real_ else all_fit$low,
    hr_high = if (is.null(all_fit)) NA_real_ else all_fit$high,
    p.value = if (is.null(all_fit)) NA_real_ else all_fit$p,
    p_interaction = NA_real_, is_header = FALSE,
    name = "Overall", label = "Overall",
    adjusted = if (is.null(all_fit)) "" else all_fit$adjusted,
    stringsAsFactors = FALSE)
  if (!is.null(all_fit)) {
    row_overall$n <- all_fit$n
    row_overall$events <- all_fit$events
  }
  out <- list(row_overall)

  ## ---- one block per stratifier ---------------------------------------
  for (v in names(by)) {
    lv <- levels(bd[[v]])
    ## interaction test on the whole cohort
    p_int <- tryCatch(.subgroup_interaction(tt, ev, s_val, bd[[v]], cvd, v),
                      error = function(e) NA_real_)
    ## The interaction p goes into the heading label as well as its own
    ## column, because a forest plot has no second text strip to put it in
    ## and the heading line is where a reader looks for it.
    hdr_lab <- if (is.finite(p_int)) {
      sprintf("%s   (P interaction %s)", v, .fmt_p_tab(p_int))
    } else v
    out[[length(out) + 1L]] <- data.frame(
      variable = v, level = "", n = NA_integer_, events = NA_integer_,
      hr = NA_real_, hr_low = NA_real_, hr_high = NA_real_,
      p.value = NA_real_, p_interaction = p_int, is_header = TRUE,
      name = v, label = hdr_lab, adjusted = "", stringsAsFactors = FALSE)
    for (l in lv) {
      idx <- which(bd[[v]] == l)
      f <- fit_one(idx, v)
      out[[length(out) + 1L]] <- data.frame(
        variable = v, level = l, n = length(idx),
        events = sum(ev[idx] == 1L),
        hr = if (is.null(f)) NA_real_ else f$hr,
        hr_low = if (is.null(f)) NA_real_ else f$low,
        hr_high = if (is.null(f)) NA_real_ else f$high,
        p.value = if (is.null(f)) NA_real_ else f$p,
        p_interaction = NA_real_, is_header = FALSE,
        name = paste0(v, ": ", l),
        label = paste0("\u00a0\u00a0\u00a0", l),
        adjusted = if (is.null(f)) "" else f$adjusted,
        stringsAsFactors = FALSE)
    }
  }
  res <- do.call(rbind, out)
  rownames(res) <- NULL
  structure(res, class = c("icare_subgroup", "data.frame"),
            score = score_label, n = nn,
            n_events = sum(ev == 1L))
}

#' Likelihood ratio test for a marker by stratum interaction
#'
#' @param time,status Outcome vectors, already restricted to complete cases.
#' @param score Numeric marker (standardised or binary 0/1).
#' @param strat Factor stratifier.
#' @param cv Optional data.frame of adjustment variables.
#' @param strat_name Character name of the stratifier, dropped from `cv`.
#' @return A length-one numeric p-value, or `NA`.
#' @keywords internal
.subgroup_interaction <- function(time, status, score, strat, cv = NULL,
                                  strat_name = "") {
  dat <- data.frame(time = time, status = status, score = score,
                    strat = strat, stringsAsFactors = FALSE)
  adj <- character(0)
  if (!is.null(cv)) {
    cand <- setdiff(names(cv), strat_name)
    adj <- cand[vapply(cand, function(v) {
      x <- cv[[v]]
      length(unique(x[!is.na(x)])) > 1L
    }, logical(1))]
    if (length(adj)) dat <- cbind(dat, cv[, adj, drop = FALSE])
  }
  rhs_main <- paste(c("score", "strat", adj), collapse = " + ")
  rhs_int <- paste(c("score * strat", adj), collapse = " + ")
  f0 <- suppressWarnings(try(
    survival::coxph(stats::as.formula(paste("survival::Surv(time, status) ~",
                                            rhs_main)),
                    data = dat), silent = TRUE))
  f1 <- suppressWarnings(try(
    survival::coxph(stats::as.formula(paste("survival::Surv(time, status) ~",
                                            rhs_int)),
                    data = dat), silent = TRUE))
  if (inherits(f0, "try-error") || inherits(f1, "try-error")) return(NA_real_)
  .lr_test(f0, f1)$p
}

#' @rdname cox_subgroup
#' @param x An `icare_subgroup` object.
#' @param ... Ignored.
#' @param digits Integer. Decimal places for the printed hazard ratio.
#' @export
print.icare_subgroup <- function(x, digits = 2L, ...) {
  d <- as.data.frame(x)
  f <- function(v) ifelse(is.finite(v),
                          formatC(v, format = "f", digits = digits), "-")
  cat(sprintf("<icare_subgroup>  %s\n", attr(x, "score")))
  cat(sprintf("  n = %d, events = %d\n", attr(x, "n"), attr(x, "n_events")))
  lab <- ifelse(d$is_header, d$variable, d$label)
  lab <- gsub("\u00a0", " ", lab)
  hr <- paste0(f(d$hr), " (", f(d$hr_low), "-", f(d$hr_high), ")")
  p <- ifelse(is.finite(d$p.value), .fmt_p_tab(d$p.value), "")
  pi <- ifelse(is.finite(d$p_interaction),
               paste0("P-int ", .fmt_p_tab(d$p_interaction)), "")
  hr[!d$is_header & !is.finite(d$hr)] <- "not estimable"
  out <- data.frame(Subgroup = lab,
                    N = ifelse(is.na(d$n), "", as.character(d$n)),
                    Events = ifelse(is.na(d$events), "", as.character(d$events)),
                    `HR (95% CI)` = ifelse(d$is_header, "", hr),
                    p = ifelse(d$is_header, "", p),
                    `P interaction` = pi,
                    check.names = FALSE, stringsAsFactors = FALSE)
  print(out, row.names = FALSE)
  invisible(x)
}
