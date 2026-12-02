set.seed(71)
n <- 160L
mk <- function() {
  x <- data.frame(neu = rlnorm(n, log(4), 0.4),
                  lym = rlnorm(n, log(1.6), 0.4),
                  plt = rlnorm(n, log(180), 0.3))
  lp <- log(x$neu / x$lym)
  lp <- lp - mean(lp)
  time <- rexp(n, rate = 0.1 * exp(lp))
  censor <- rexp(n, rate = 0.04)
  status <- as.integer(time <= censor)
  list(x = x, time = pmin(time, censor), status = status)
}
sim <- mk()
x <- sim$x; time <- sim$time; status <- sim$status

test_that("cox_derived recovers a ratio-driven signal", {
  d <- derive_candidates(x, ops = "core", verbose = FALSE)
  r <- cox_derived(d, time, status, progress = FALSE)
  expect_s3_class(r, "data.frame")
  expect_true(nrow(r) > 0)
  ## the ratio built from the two indicators that drive the hazard should
  ## surface near the top
  top <- head(r$name[!is.na(r$p.value)], 5)
  expect_true("neu_div_lym" %in% top)
})

test_that("cox_derived reports HR per one SD", {
  d <- derive_candidates(x, ops = "ratio", verbose = FALSE)
  r_sd <- cox_derived(d, time, status, standardize = TRUE, progress = FALSE)
  r_raw <- cox_derived(d, time, status, standardize = FALSE, progress = FALSE)
  ## standardising is a linear rescaling: the p-value must be unchanged
  expect_equal(r_sd$p.value, r_raw$p.value, tolerance = 1e-8)
  ## but the hazard ratio must change with the scale
  i <- which.max(!is.na(r_sd$hr) & !is.na(r_raw$hr))
  expect_true(abs(r_sd$hr[i] - r_raw$hr[i]) > 0)
})

test_that("cox_derived computes a gain against the original indicators", {
  d <- derive_candidates(x, ops = "ratio", verbose = FALSE)
  r <- cox_derived(d, time, status, progress = FALSE)
  expect_true("gain" %in% names(r))
  expect_true(any(!is.na(r$gain)))
})

test_that("a matrix with no ledger still returns rows", {
  ## regression: merging against an empty ledger used to drop every row
  z <- data.frame(fake = as.numeric(scale(log(x$neu / x$lym))))
  r <- cox_derived(z, time, status, progress = FALSE)
  expect_equal(nrow(r), 1L)
  expect_true(is.finite(r$p.value[1]))
  expect_false("expr" %in% names(r))
})

test_that("event indicators are coerced from several encodings", {
  expect_identical(.as_event(c(0L, 1L, 0L)), c(0L, 1L, 0L))
  expect_identical(.as_event(c(TRUE, FALSE)), c(1L, 0L))
  expect_error(.as_event(c(0L, 2L)))  # no silent folding of 2 into 1
  expect_error(.as_event(c(0L, 5L, 1L)))
})

test_that("mismatched lengths are rejected", {
  d <- derive_candidates(x, ops = "ratio", verbose = FALSE)
  expect_error(cox_derived(d, time[1:10], status[1:10]), "rows")
})

test_that("the fast log-rank matches survival::survdiff", {
  skip_if_not(requireNamespace("survival", quietly = TRUE))
  for (k in 1:8) {
    tt <- rexp(120, 0.1)
    ev <- rbinom(120, 1, 0.6)
    s <- rnorm(120)
    g <- s > stats::median(s)
    mine <- .logrank_stat(tt, ev, g)
    theirs <- survival::survdiff(survival::Surv(tt, ev) ~ g)$chisq
    expect_equal(mine, theirs, tolerance = 1e-8)
  }
})

test_that("the fast log-rank handles tied survival times", {
  skip_if_not(requireNamespace("survival", quietly = TRUE))
  tt <- round(rexp(150, 0.1) * 8) / 8     # heavy ties
  ev <- rbinom(150, 1, 0.6)
  g <- rnorm(150) > 0
  mine <- .logrank_stat(tt, ev, g)
  theirs <- survival::survdiff(survival::Surv(tt, ev) ~ g)$chisq
  expect_equal(mine, theirs, tolerance = 1e-8)
})

test_that("log-rank is undefined for degenerate groupings", {
  tt <- rexp(50, 0.1); ev <- rbinom(50, 1, 0.6)
  expect_true(is.na(.logrank_stat(tt, ev, rep(TRUE, 50))))
  expect_true(is.na(.logrank_stat(tt, ev, rep(FALSE, 50))))
})

test_that("c_index is computed and lies in [0, 1]", {
  d <- derive_candidates(x, ops = "ratio", verbose = FALSE)
  r <- cox_derived(d, time, status, progress = FALSE)
  cc <- r$c_index[!is.na(r$c_index)]
  expect_true(length(cc) > 0)
  expect_true(all(cc >= 0 & cc <= 1))
})

test_that("cox_table carries covariate rows and keeps candidate rows", {
  d <- derive_candidates(x, ops = "ratio", verbose = FALSE)
  covs <- data.frame(age = rnorm(n, 60, 10),
                     flag = rbinom(n, 1, 0.3))
  ct <- cox_table(d, time, status, covariates = covs,
                  candidates = "neu_div_lym")
  expect_true("neu_div_lym" %in% ct$name)
  expect_true("age" %in% ct$name)
  expect_true("flag" %in% ct$name)
  i_age <- which(ct$name == "age")
  expect_false(is.na(ct$hr_uni[i_age]))
  expect_false(is.na(ct$hr_multi[i_age]))
  ## covariate rows come first, candidate rows keep their provenance
  expect_identical(ct$name[1:2], c("age", "flag"))
  expect_true("expr" %in% names(ct))
  expect_false(is.na(ct$expr[ct$name == "neu_div_lym"]))
})
