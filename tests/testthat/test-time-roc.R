set.seed(2025)

## ---------------------------------------------------------------- data ----
n <- 240
sc <- stats::rnorm(n)
tm <- rexp(n, exp(0.8 * sc))
st <- rbinom(n, 1, 0.85)

## ------------------------------------------------------------- auc_time ----
test_that("with no censoring the weighted AUC is the plain Mann-Whitney", {
  ## every patient has an event, so the censoring survival is 1 everywhere
  ## and every weight is 1: the estimator must reduce to the diagnostic AUC
  ## computed on the patients who are cases or controls at the horizon
  time <- stats::rexp(n)
  status <- rep(1L, n)
  s <- time + stats::rnorm(n)
  at <- stats::median(time)

  z <- auc_time(s, time, status, at = at)
  is_case <- as.integer(time <= at)
  raw <- .auc_pair(s, is_case)
  expect_equal(z$auc, max(raw, 1 - raw), tolerance = 1e-10)
  expect_equal(z$n_case, sum(is_case))
  expect_equal(z$n_control, sum(time > at))
})

test_that("a case censored before the horizon is not counted as a control", {
  time <- c(seq_len(40), 41:60)
  status <- c(rep(0L, 20), rep(1L, 20), rep(0L, 20))
  s <- rev(seq_along(time))
  at <- 45
  z <- auc_time(s, time, status, at = at)
  ## cases are event times at or before 45; nobody censored joins them, and
  ## nobody censored before 45 joins the controls either
  expect_equal(z$n_case, sum(status == 1L & time <= at))
  expect_equal(z$n_control, sum(time > at))
})

test_that("the score is oriented, and `reversed` says when it was", {
  z_up <- auc_time(sc, tm, st, at = 2)
  z_dn <- auc_time(-sc, tm, st, at = 2)
  expect_equal(z_up$auc, z_dn$auc, tolerance = 1e-12)
  expect_false(z_up$reversed)
  expect_true(z_dn$reversed)
  ## an oriented estimate is never on the wrong side of one half
  expect_gte(z_dn$auc, 0.5)
})

test_that("a perfect score at the horizon reaches an AUC of one", {
  ## every case ranks above every control
  time <- c(rep(1, 30), rep(10, 30))
  status <- c(rep(1L, 30), rep(0L, 30))
  s <- time
  z <- auc_time(s, time, status, at = 5)
  expect_equal(z$auc, 1)
})

test_that("the bootstrap interval brackets the estimate", {
  z <- auc_time(sc, tm, st, at = 2, n_boot = 60, seed = 1)
  expect_true(is.finite(z$se))
  expect_lte(z$ci_low, z$auc)
  expect_gte(z$ci_high, z$auc)
  expect_equal(z$method, "ipcw-boot")
})

test_that("auc_time refuses a horizon with too few of either group", {
  expect_error(auc_time(sc, tm, st, at = 1e6), "Too few cases or controls")
})

## ----------------------------------------------------- compare_auc_time ----
test_that("comparing a score with itself gives no difference", {
  ct <- compare_auc_time(sc, sc, tm, st, at = 2, n_boot = 40, seed = 2)
  expect_equal(ct$delta, 0)
  expect_equal(ct$auc_a, ct$auc_b)
  expect_true(is.na(ct$p.value) || ct$p.value > 0.9)
})

test_that("the paired difference carries an interval and labels", {
  ct <- compare_auc_time(sc, stats::rnorm(n), tm, st, at = 2,
                         n_boot = 60, seed = 3,
                         labels = c("marker", "noise"))
  expect_equal(ct$comparison, "marker vs noise")
  expect_equal(ct$delta, ct$auc_a - ct$auc_b, tolerance = 1e-12)
  expect_lte(ct$ci_low, ct$delta)
  expect_gte(ct$ci_high, ct$delta)
  expect_true(is.na(ct$p.value) || (ct$p.value >= 0 && ct$p.value <= 1))
})

## -------------------------------------------------------- plot_roc_time ----
test_that("plot_roc_time draws one curve per candidate and labels the horizon", {
  skip_if_not_installed("ggplot2")
  p <- plot_roc_time(cbind(a = sc, b = -sc), tm, st, at = 2, n_boot = 0)
  expect_equal(nlevels(p$data$label), 2L)
  ## the reversed score is named as such, so the figure compares
  ## discrimination rather than a marker with its negative
  expect_true(any(grepl("reversed", levels(p$data$label))))
  ## every curve starts at the origin and reaches the top right corner
  for (lb in levels(p$data$label)) {
    z <- p$data[p$data$label == lb, ]
    expect_equal(z$fpr[1], 0)
    expect_equal(z$tpr[1], 0)
    expect_equal(z$fpr[nrow(z)], 1)
    expect_equal(z$tpr[nrow(z)], 1)
  }
})

test_that("plot_roc_time can be built with an interval in the legend", {
  skip_if_not_installed("ggplot2")
  p <- plot_roc_time(cbind(a = sc, b = stats::rnorm(n)), tm, st, at = 2,
                     n_boot = 30, seed = 4, legend = "right")
  expect_silent(ggplot2::ggplot_build(p))
  expect_true(any(grepl("tAUC", levels(p$data$label))))
})

## ------------------------------------------------------ plot_km_compare ----
test_that("plot_km_compare draws one panel per candidate", {
  skip_if_not_installed("ggplot2")
  x <- data.frame(a = sc, b = stats::rnorm(n))
  ct <- cutoff_survival(x, tm, st, n_perm = 0)
  p <- plot_km_compare(x, tm, st, ct, nrow = 1)
  expect_equal(nlevels(p$data$panel), nrow(ct))
  ## both risk groups are drawn in every panel
  expect_setequal(unique(as.character(p$data$g)),
                  c("Low risk", "High risk"))
  ## curves start at one
  expect_true(all(p$data$surv[p$data$time == 0] == 1))
})

test_that("the panel annotation carries the hazard ratio and the corrected p", {
  note <- .km_panel_note(data.frame(hr = 2.15, hr_low = 1.54, hr_high = 3.01,
                                    p.value = 1e-5, p.perm = 0.01))
  expect_match(note, "HR 2.15 \\(1.54-3.01\\)")
  ## the permutation p is the one quoted, because the cut point was chosen to
  ## maximise the statistic the nominal p-value refers to
  expect_match(note, "p=0.010")
  expect_equal(.km_panel_note(data.frame(hr = NA_real_)), "")
})

test_that("plot_km_compare honours panel labels", {
  skip_if_not_installed("ggplot2")
  x <- data.frame(a = sc)
  ct <- cutoff_survival(x, tm, st, n_perm = 0)
  p <- plot_km_compare(x, tm, st, ct, label = c(a = "Marker A"))
  expect_equal(levels(p$data$panel), "Marker A")
})

## ----------------------------------------------------- plot_confusion ----
test_that("the confusion cells are the 2 x 2 table", {
  skip_if_not_installed("ggplot2")
  yy <- rbinom(200, 1, 0.4)
  pp <- as.integer(yy + stats::rnorm(200) > 0.7)
  p <- plot_confusion(yy, pp, labels = c("No", "Yes"))
  d <- p$data
  expect_equal(sum(d$n), 200)
  tab <- table(factor(yy, levels = c(0, 1)), factor(pp, levels = c(0, 1)))
  expect_equal(d$n[d$observed == "No" & d$predicted == "No"],
               as.integer(tab[1, 1]))
  expect_equal(d$n[d$observed == "Yes" & d$predicted == "Yes"],
               as.integer(tab[2, 2]))
  ## the share is taken within the observed row, so the two rows each sum to 1
  for (o in c("No", "Yes")) {
    expect_equal(sum(d$share[d$observed == o]), 1, tolerance = 1e-10)
  }
})

test_that("a data.frame of predictions is facetted and the row totals match", {
  skip_if_not_installed("ggplot2")
  yy <- rbinom(300, 1, 0.5)
  pred <- data.frame(a = rbinom(300, 1, 0.5), b = rbinom(300, 1, 0.5))
  p <- plot_confusion(yy, pred, labels = c("Control", "Case"))
  ## `ggplot()` keeps the frame it was handed, so the panel column is still
  ## the character one it was built from
  expect_equal(length(unique(p$data$panel)), 2L)
  expect_true(all(p$data$n >= 0))
  ## both panels classify the same patients
  expect_equal(sum(p$data$n[p$data$panel == "a"]),
               sum(p$data$n[p$data$panel == "b"]))
  expect_setequal(as.character(unique(p$data$observed)), c("Control", "Case"))
})

test_that("plot_confusion insists on a binary prediction", {
  expect_error(plot_confusion(c(0, 1, 1), c(0, 1, 2)), "only 0 and 1")
})

test_that("auc_time takes a vector of horizons", {
  tm <- rexp(140, 0.06); st <- rbinom(140, 1, 0.7)
  sv <- rnorm(140) + 0.4 * st
  r <- auc_time(sv, tm, st, at = c(4, 8, 16), n_boot = 40, seed = 3)
  expect_equal(nrow(r), 3L)
  expect_equal(r$at, c(4, 8, 16))
  ## each row is the same number a single-horizon call returns
  one <- auc_time(sv, tm, st, at = 8, n_boot = 40, seed = 3)
  expect_equal(r$auc[2L], one$auc)
  expect_equal(r$n_case[2L], one$n_case)
  expect_true(all(r$ci_low >= 0 & r$ci_high <= 1, na.rm = TRUE))
})

test_that("auc_time refuses a horizon it cannot estimate", {
  tm <- rexp(120, 0.2); st <- rbinom(120, 1, 0.6)
  ## the message names the horizons that failed rather than the whole vector
  expect_error(auc_time(rnorm(120), tm, st, at = c(1, 1e6)),
               "Too few cases or controls at")
})

test_that("compare_auc_time counts the patients that enter the statistic", {
  ## regression: n_used here was every scored row (300) while auc_time()
  ## reported the patients in the weighted statistic (224). Two quantities
  ## under one name is how a sensitivity analysis ends up with the wrong
  ## denominator.
  set.seed(41)
  n <- 200
  s1 <- stats::rnorm(n)
  s2 <- s1 + stats::rnorm(n, sd = 0.5)
  tt <- stats::rexp(n, 0.1); cc <- stats::rexp(n, 0.05)
  time <- pmin(tt, cc); status <- as.integer(tt <= cc)
  a <- auc_time(s1, time, status, at = 8, n_boot = 0)
  cmp <- compare_auc_time(s1, s2, time, status, at = 8, n_boot = 0)
  expect_equal(cmp$n_used, a$n_case + a$n_control)
  expect_equal(cmp$n_scored, n)
  ## censored before the horizon: scored but not used
  expect_lt(cmp$n_used, cmp$n_scored)
})

test_that("orient pins the direction of a time-dependent AUC", {
  set.seed(42)
  n <- 200
  s <- stats::rnorm(n)
  ## higher score, earlier event: the score runs high in the cases
  tt <- stats::rexp(n, exp(0.8 * s))
  cc <- stats::rexp(n, 0.2)
  time <- pmin(tt, cc); status <- as.integer(tt <= cc)
  at <- stats::median(tt)
  hi <- auc_time(s, time, status, at = at, orient = "high")
  lo <- auc_time(s, time, status, at = at, orient = "low")
  auto <- auc_time(s, time, status, at = at)
  expect_false(hi$reversed)
  expect_true(lo$reversed)
  expect_equal(hi$auc, 1 - lo$auc)
  expect_equal(auto$auc, hi$auc)
  expect_gt(hi$auc, 0.5)
  ## a protective marker read in its own direction reports the area below 0.5
  prot <- -s
  expect_lt(auc_time(prot, time, status, at = at, orient = "high")$auc, 0.5)
  expect_equal(auc_time(prot, time, status, at = at)$auc, hi$auc)
})

test_that("a non-finite horizon is reported by position", {
  ## the old message said "at least one finite time point" even when only
  ## one element was non-finite, which sends the reader looking at the wrong
  ## thing
  tm <- stats::rexp(140, 0.06); st <- rbinom(140, 1, 0.7); sv <- rnorm(140)
  expect_error(auc_time(sv, tm, st, at = c(4, NA)), "position 2")
  expect_error(auc_time(sv, tm, st, at = c(4, Inf, NA)), "positions 2, 3")
  expect_error(auc_time(sv, tm, st, at = numeric(0)), "at least one time point")
})

test_that("the bootstrap does not re-decide orientation inside a replicate", {
  ## regression: each replicate used to orient the two scores for itself.
  ## Here one of the two sits just below 0.5 on the full sample, so the old
  ## code let a replicate flip it and compute a *sum* where another replicate
  ## computed a difference. The interval then mixed two parameters and came
  ## out about half the width of the fixed-orientation one.
  set.seed(43)
  n <- 120
  s1 <- stats::rnorm(n); s2 <- stats::rnorm(n)
  tt <- stats::rexp(n); cc <- stats::rexp(n)
  time <- pmin(tt, cc); status <- as.integer(tt <= cc)
  at <- stats::median(tt)
  r1 <- icarecandidate:::.td_roc(s1, time, status, at, "auto")
  r2 <- icarecandidate:::.td_roc(s2, time, status, at, "auto")
  ## the fixture is only informative when the two scores orient differently
  expect_false(identical(r1$reversed, r2$reversed))
  o1 <- if (r1$reversed) -1 else 1
  o2 <- if (r2$reversed) -1 else 1
  draw <- function(a, b, orient) {
    set.seed(7)
    vapply(seq_len(200), function(i) {
      ii <- sample.int(n, n, replace = TRUE)
      x <- icarecandidate:::.td_roc(a[ii], time[ii], status[ii], at, orient)
      y <- icarecandidate:::.td_roc(b[ii], time[ii], status[ii], at, orient)
      x$auc - y$auc
    }, numeric(1))
  }
  loose  <- stats::sd(draw(s1, s2, "auto"))
  frozen <- stats::sd(draw(s1 * o1, s2 * o2, "high"))
  ## per-replicate re-decision narrows the spread
  expect_lt(loose, 0.7 * frozen)
  ## and the interval the function reports is the frozen one
  one <- compare_auc_time(s1, s2, time, status, at = at, n_boot = 400, seed = 2)
  expect_equal(one$se, frozen, tolerance = 0.2)
  expect_gt(one$se, loose)
})
