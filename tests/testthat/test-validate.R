## Cross-validated validation of a screen. The point of these tests is that
## the function reports a quantity that can actually be non-zero: an earlier
## version reported `optimism` as `auc_full - auc_oof`, which is identically
## zero for closed-form candidates and was read as "no overfitting".

set.seed(2026)
nv <- 160L
xv <- data.frame(a = stats::rnorm(nv), b = stats::rnorm(nv),
                 c = stats::rnorm(nv), d = stats::rnorm(nv))
## no signal at all: the true AUC of every candidate is 0.5
yv <- stats::rbinom(nv, 1, 0.5)

vv <- validate_derived(xv, yv, ops = "advanced", top_n = 3L, folds = 5L,
                       repeats = 2L, seed = 11, verbose = FALSE)

test_that("validate_derived returns the documented pieces", {
  expect_s3_class(vv, "icare_validation")
  expect_named(vv, c("candidates", "nested", "selection_bias", "stability",
                     "per_fold", "top", "design"))
  expect_named(vv$candidates, c("name", "expr", "auc_full", "n_selected"))
  expect_named(vv$nested, c("auc", "sd", "n"))
  expect_named(vv$selection_bias,
               c("estimate", "se", "ci_low", "ci_high"))
  expect_equal(nrow(vv$candidates), 3L)
  expect_equal(nrow(vv$per_fold), 10L)
})

test_that("there is no column that is zero by construction", {
  ## pooling the out-of-fold scores of a fixed candidate reproduces its
  ## in-sample scores, so `auc_oof` equalled `auc_full` exactly and the
  ## difference was always 0. It must not come back.
  expect_false("auc_oof" %in% names(vv$candidates))
  expect_false("optimism" %in% names(vv$candidates))
  expect_false(any(c("auc_oof", "optimism") %in% names(vv)))
})

test_that("selection_bias is the gap between the screen and the procedure", {
  expect_equal(vv$selection_bias[["estimate"]],
               unname(vv$candidates$auc_full[1L] - vv$nested[["auc"]]))
  expect_equal(unname(vv$selection_bias[["ci_low"]]),
               unname(vv$selection_bias[["estimate"]] -
                        stats::qnorm(0.975) * vv$selection_bias[["se"]]))
  expect_true(is.finite(vv$selection_bias[["se"]]))
  expect_gt(vv$selection_bias[["se"]], 0)
})

test_that("the standard error allows for the dependence between folds", {
  ## The fold estimates share most of their training rows, so the naive
  ## sd / sqrt(K) is far too narrow: over 100 null cohorts it covered the
  ## true bias 83% of the time under a nominal 95%, and the Nadeau-Bengio
  ## correction is what turns that into 90%. The ratio is the assertion --
  ## an implementation that reverts to the naive form fails here, and so does
  ## one that corrects but forgets that repeats are not new data.
  us <- vv$per_fold[is.finite(vv$per_fold$auc_test), , drop = FALSE]
  naive <- stats::sd(us$auc_test) / sqrt(nrow(us))
  expect_gt(vv$selection_bias[["se"]], 1.3 * naive)
  nt <- mean(us$n_test)
  expect_equal(vv$selection_bias[["se"]],
               sqrt((1 / nrow(us) + nt / (nv - nt)) * stats::var(us$auc_test)),
               tolerance = 1e-8)
})

test_that("the selection bias is positive on data with no signal", {
  ## the winner of a large screen always looks better than it is; a reported
  ## bias of zero is the failure mode this function exists to avoid
  expect_gt(vv$candidates$auc_full[1L], 0.5)
  expect_gt(vv$selection_bias[["estimate"]], 0.02)
  expect_lt(vv$nested[["auc"]], vv$candidates$auc_full[1L])
})

test_that("the nested estimate sits near chance when there is no signal", {
  ## 0.5, not the ~0.59 that taking max(a, 1 - a) on the held-out rows gives
  expect_lt(abs(vv$nested[["auc"]] - 0.5), 0.15)
  expect_gte(vv$nested[["auc"]], 0)
  expect_lte(vv$nested[["auc"]], 1)
})

test_that("the held-out fold is not oriented with its own outcome", {
  ## the regression: `max(a, 1 - a)` on the test rows made every held-out
  ## AUC at least 0.5 by construction, which is what inflated the estimate
  expect_true(any(vv$per_fold$auc_test < 0.5, na.rm = TRUE))
  expect_true(all(vv$per_fold$direction %in% c("high", "low")))
  ok <- is.finite(vv$per_fold$auc_test)
  expect_true(all(vv$per_fold$auc_test[ok] >= 0 & vv$per_fold$auc_test[ok] <= 1))
})

test_that("min_coverage restricts the validated candidate set", {
  ## a screen that was run with a coverage floor has to be validated with the
  ## same floor, or the folds are asked to score candidates that most of the
  ## cohort cannot compute
  set.seed(31)
  nn <- 200L
  yy <- stats::rbinom(nn, 1, 0.5)
  x <- data.frame(
    a = stats::rnorm(nn), b = stats::rnorm(nn), c = stats::rnorm(nn),
    ## strongly predictive but measured on 70% of the cohort
    d = ifelse(stats::runif(nn) < 0.7, yy * 3 + stats::rnorm(nn), NA_real_)
  )
  d <- derive_candidates(x, ops = "advanced", verbose = FALSE)
  guarded <- validate_derived(x, yy, ops = "advanced", top_n = 1L, folds = 5L,
                              repeats = 1L, seed = 2, min_coverage = 0.95,
                              verbose = FALSE)
  w <- apply_derived(x, d, names = guarded$top)[[1L]]
  expect_gte(mean(is.finite(w)), 0.95)
  expect_equal(guarded$nested[["n"]], 5L)
})

test_that("stability and n_selected describe the same folds", {
  expect_gte(vv$stability, 0)
  expect_lte(vv$stability, 1)
  ## a fold that picked a candidate outside the reported leaders contributes
  ## to no `n_selected`, so the column sums to at most one per fold
  expect_lte(sum(vv$candidates$n_selected), nrow(vv$per_fold))
  expect_equal(vv$candidates$n_selected[1L],
               sum(vv$per_fold$winner == vv$top))
})

test_that("the estimate reproduces under the same seed and moves without one", {
  again <- validate_derived(xv, yv, ops = "advanced", top_n = 3L, folds = 5L,
                            repeats = 2L, seed = 11, verbose = FALSE)
  expect_equal(again$nested, vv$nested)
  expect_equal(again$selection_bias, vv$selection_bias)
  msgs <- testthat::capture_messages(
    validate_derived(xv, yv, ops = "basic", folds = 3L, repeats = 1L,
                     verbose = TRUE)
  )
  expect_true(any(grepl("seed", msgs)))
})

test_that("validate_derived rejects an unusable design", {
  expect_error(validate_derived(xv, yv, folds = 1L), "at least 2")
  expect_error(validate_derived(xv, c(rep(1L, 10L), rep(NA_integer_, nv - 10L)),
                                folds = 3L), "0/1")
})

## ---- ranking a subset of the rows -------------------------------------------

test_that("rank_derived aligns the parents when the rows are a subset", {
  ## `attr(x, "original")` does not follow row subsetting; before the fix a
  ## subset either warned about vector lengths or indexed out of bounds
  set.seed(4)
  x <- data.frame(a = stats::rnorm(120), b = stats::rnorm(120),
                  c = stats::rnorm(120))
  y <- as.integer(x$a / x$b > 1)
  d <- derive_candidates(x, ops = "ratio", verbose = FALSE)
  idx <- 41:100
  auto <- rank_derived(d[idx, ], y[idx])
  expl <- rank_derived(d[idx, ], y[idx], original = x[idx, ])
  expect_equal(auto$auc, expl$auc)
  expect_equal(auto$gain, expl$gain)
  expect_equal(auto$n_used, expl$n_used)
})

test_that("rank_derived refuses to guess when the rows cannot be matched", {
  set.seed(4)
  x <- data.frame(a = stats::rnorm(120), b = stats::rnorm(120),
                  c = stats::rnorm(120))
  y <- as.integer(x$a / x$b > 1)
  d <- derive_candidates(x, ops = "ratio", verbose = FALSE)
  bad <- d[41:100, ]
  rownames(bad) <- NULL          # names no longer identify the rows
  expect_error(rank_derived(bad, y[41:100]), "rows")
})
