# Regression tests for the issues found in the 1.0.2 audit.

test_that("rank_derived does not depend on the column order of the input", {
  set.seed(1)
  x <- data.frame(a = rlnorm(200), b = rlnorm(200))
  y <- rbinom(200, 1, plogis(3 * log(x$b / x$a)))
  r1 <- suppressMessages(rank_derived(derive_candidates(x, ops = "core"), y))
  r2 <- suppressMessages(rank_derived(derive_candidates(x[, 2:1], ops = "core"), y))
  expect_gt(r1$auc[1], 0.9)
  expect_equal(r1$auc[1], r2$auc[1], tolerance = 1e-8)
  expect_true(all(r1$auc >= 0.5, na.rm = TRUE))
  expect_true(all(c("auc_raw", "direction") %in% names(r1)))
})

test_that("status coded 1/2 is refused rather than turned into all events", {
  expect_error(.as_event(c(1, 2, 1, 2)), "coded")
  expect_error(.as_event(c(0, 2, 1)), "only 0 and 1")
  expect_identical(.as_event(c(0L, 1L, 0L)), c(0L, 1L, 0L))
})

test_that("cox_quartiles trend does not depend on the reference group", {
  set.seed(2); n <- 300
  s <- rnorm(n); tm <- rexp(n, exp(.5 * s)); st <- rbinom(n, 1, .7)
  a <- cox_quartiles(s, tm, st, ref = 1)
  b <- cox_quartiles(s, tm, st, ref = 3)
  expect_equal(a$p_trend, b$p_trend)
  expect_equal(a$hr_trend, b$hr_trend)
})

test_that("cox_rcs works with three knots", {
  set.seed(2); n <- 300
  s <- rnorm(n); tm <- rexp(n, exp(.5 * s)); st <- rbinom(n, 1, .7)
  B <- .rcs_basis(s, unname(quantile(s, c(.1, .5, .9))))
  expect_equal(ncol(B), 2L)
  expect_false(anyNA(B))
  fit <- cox_rcs(s, tm, st, knots = 3L)
  expect_s3_class(fit, "icare_rcs")
})

test_that("compare_c_index holds each marker's direction fixed in the bootstrap", {
  set.seed(3); n <- 200
  m1 <- rnorm(n); m2 <- rnorm(n)
  tm <- rexp(n); st <- rbinom(n, 1, .7)
  r <- compare_c_index(m1 = m1, m2 = m2, time = tm, status = st,
                       n_boot = 100, seed = 1)
  expect_s3_class(r, "icare_cindex")
  expect_true(all(is.finite(r$c_index$c_index)))
})
