#' Binarise derived indicators at their cut points
#'
#' @description
#' Converts continuous derived indicators into 0/1 flags using the cut
#' points produced by [cutoff_diagnosis()] or [cutoff_survival()]. The flag
#' is `1` for the group the cut point labels as positive or high risk.
#'
#' @param x A data.frame (or `IcareStat`) of derived indicators.
#' @param cut A data.frame with columns `name`, `cutoff` and `direction`, as
#'   returned by the `cutoff_*()` functions.
#'
#' @return A data.frame of 0/1 integers, one column per row of `cut`, with
#'   the same row count as `x`. Values are `NA` where the indicator is
#'   missing.
#'
#' @export
#'
#' @examples
#' set.seed(7)
#' n <- 100
#' x <- data.frame(a = rlnorm(n), b = rlnorm(n), c = rlnorm(n))
#' y <- as.integer(x$a / x$b > 1)
#' d <- derive_candidates(x, ops = "ratio", verbose = FALSE)
#' ct <- cutoff_diagnosis(d, y, candidates = names(d)[1:2])
#' head(apply_cutoff(d, ct))
apply_cutoff <- function(x, cut) {
  x <- .candidate_matrix(x)
  if (!all(c("name", "cutoff", "direction") %in% names(cut))) {
    stop("`cut` must have columns `name`, `cutoff` and `direction`.",
         call. = FALSE)
  }
  miss <- setdiff(cut$name, names(x))
  if (length(miss)) {
    stop(sprintf("`cut` names column(s) absent from the data: %s",
                 paste(miss, collapse = ", ")), call. = FALSE)
  }
  out <- lapply(seq_len(nrow(cut)), function(i) {
    s <- as.numeric(x[[cut$name[i]]])
    flag <- if (identical(as.character(cut$direction[i]), "low")) {
      s < cut$cutoff[i]
    } else {
      s > cut$cutoff[i]
    }
    as.integer(flag)
  })
  out <- as.data.frame(out, stringsAsFactors = FALSE)
  names(out) <- cut$name
  out
}

#' Build a combined score from binarised indicators
#'
#' @description
#' Adds up binarised indicators into a single integer score, the construction
#' used by papers that report a "NLR combined with PLR score": each component
#' contributes one point when it is above its own cut point, and the sum
#' stratifies patients into ordered risk groups.
#'
#' @details
#' The combined score is only worth reporting if it beats its own parts, so
#' pass the result back into [rank_derived()] or [cox_derived()] and compare
#' against the individual indicators rather than assuming that more
#' components are better.
#'
#' @param x A data.frame (or `IcareStat`) of derived indicators.
#' @param cut A data.frame of cut points, as returned by the `cutoff_*()`
#'   functions, or a numeric vector of cut points matched to `names`.
#' @param names Optional character vector selecting which indicators to
#'   combine. Defaults to every row of `cut`.
#' @param weights Optional numeric vector of integer weights, one per
#'   component. Defaults to equal weights of one.
#' @param na_action Character. `"omit"` leaves the score `NA` if any
#'   component is missing; `"partial"` sums the available components.
#'
#' @return A data.frame with a single column `score`, holding integers from
#'   `0` to the sum of the weights.
#'
#' @export
#'
#' @examples
#' set.seed(8)
#' n <- 100
#' x <- data.frame(a = rlnorm(n), b = rlnorm(n), c = rlnorm(n))
#' y <- as.integer(x$a / x$b > 1)
#' d <- derive_candidates(x, ops = "ratio", verbose = FALSE)
#' ct <- cutoff_diagnosis(d, y, candidates = names(d)[1:2])
#' sc <- combine_score(d, ct)
#' table(sc$score)
combine_score <- function(x, cut, names = NULL, weights = NULL,
                          na_action = c("omit", "partial")) {
  na_action <- match.arg(na_action)
  if (is.numeric(cut) && is.null(dim(cut))) {
    if (is.null(names)) names <- colnames(.candidate_matrix(x))
    if (length(cut) != length(names)) {
      stop("`cut` and `names` must have the same length.", call. = FALSE)
    }
    cut <- data.frame(name = names, cutoff = cut, direction = "high",
                      stringsAsFactors = FALSE)
  }
  if (!is.null(names)) cut <- cut[cut$name %in% names, , drop = FALSE]
  if (nrow(cut) == 0L) stop("Nothing to combine.", call. = FALSE)
  if (is.null(weights)) weights <- rep(1L, nrow(cut))

  flags <- apply_cutoff(x, cut)
  m <- as.matrix(flags)
  if (na_action == "omit") {
    score <- ifelse(rowSums(is.na(m)) > 0, NA_real_,
                    as.numeric(m %*% weights))
  } else {
    z <- m
    z[is.na(z)] <- 0
    score <- as.numeric(z %*% weights)
  }
  out <- data.frame(score = score, stringsAsFactors = FALSE)
  attr(out, "ledger") <- list(list(
    name = "score",
    expr = paste0("(", paste(cut$name, collapse = " + "), ") score"),
    vars = cut$name,
    op = "combined_score",
    arity = nrow(cut),
    family = "combined",
    transform = "binarise"
  ))
  out
}

#' Summarise survival by group
#'
#' @description
#' Produces the per-group counts, event counts, median follow-up and hazard
#' ratios that go into a baseline table, together with an overall log-rank
#' test.
#'
#' @param time Numeric vector of follow-up times.
#' @param status Event indicator, 0/1.
#' @param group A vector coercible to factor defining the groups. The first
#'   level is used as the reference for the hazard ratios.
#'
#' @return A list of two elements: `groups`, a data.frame with one row per
#'   group (`group`, `n`, `events`, `median_time`), and `logrank`, a
#'   data.frame with the chi-square statistic, degrees of freedom and
#'   p-value of the overall test.
#'
#' @export
#'
#' @examples
#' set.seed(9)
#' n <- 120
#' g <- sample(c("low", "high"), n, TRUE)
#' time <- rexp(n, ifelse(g == "high", 0.2, 0.08))
#' status <- rbinom(n, 1, 0.7)
#' group_survival(time, status, g)
group_survival <- function(time, status, group) {
  if (!requireNamespace("survival", quietly = TRUE)) {
    stop("Package 'survival' is required.", call. = FALSE)
  }
  status <- .as_event(status)
  time <- as.numeric(time)
  g <- as.factor(group)
  if (length(g) != length(time)) {
    stop("`group` and `time` must have the same length.", call. = FALSE)
  }
  ok <- is.finite(time) & !is.na(status) & !is.na(g)
  tt <- time[ok]; ev <- status[ok]; gg <- droplevels(g[ok])

  fit <- survival::survfit(survival::Surv(tt, ev) ~ gg)
  lv <- levels(gg)
  med <- vapply(lv, function(z) {
    sf <- survival::survfit(survival::Surv(tt, ev) ~ 1,
                            subset = gg == z)
    sm <- summary(sf)$table
    if (is.matrix(sm)) as.numeric(sm[1, "median"]) else as.numeric(sm["median"])
  }, numeric(1))

  groups <- data.frame(
    group = lv,
    n = as.integer(vapply(lv, function(z) sum(gg == z), integer(1))),
    events = as.integer(vapply(lv, function(z) sum(gg == z & ev == 1),
                               integer(1))),
    median_time = med,
    stringsAsFactors = FALSE
  )

  sd <- if (nlevels(gg) >= 2L) {
    survival::survdiff(survival::Surv(tt, ev) ~ gg)
  } else NULL
  logrank <- if (is.null(sd)) {
    data.frame(statistic = NA_real_, df = NA_real_, p.value = NA_real_)
  } else {
    data.frame(statistic = as.numeric(sd$chisq), df = length(sd$n) - 1L,
               p.value = stats::pchisq(sd$chisq, df = length(sd$n) - 1L,
                                       lower.tail = FALSE))
  }
  list(groups = groups, logrank = logrank)
}
