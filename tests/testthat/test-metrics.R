## Evaluation beyond a single AUC: the paired comparison, the interval, and
## the sample-count columns that make a table readable.

mk_scores <- function(n = 240, seed = 12) {
  ## `child` carries everything `parent` does and something of its own, and the
  ## outcome depends on both, so the two scores are highly correlated while the
  ## child is the better discriminator. That is the shape of every derivation
  ## result worth testing.
  set.seed(seed)
  parent <- stats::rnorm(n)
  own    <- stats::rnorm(n)
  child  <- parent + 0.8 * own
  y <- as.integer(own + 0.3 * parent + stats::rnorm(n, sd = 0.3) > 0)
  list(parent = parent, child = child, y = y)
}

test_that("compare_auc agrees with a direct DeLong variance calculation", {
  s <- mk_scores()
  res <- compare_auc(s$child, s$parent, s$y, labels = c("child", "parent"))

  ## independent recomputation of the same two-sample statistic
  y <- s$y
  n1 <- sum(y == 1L); n0 <- sum(y == 0L)
  v10 <- function(v) {
    r <- rank(v); r1 <- rank(v[y == 1L])
    (r[y == 1L] - r1) / n0
  }
  v01 <- function(v) {
    r <- rank(v); r0 <- rank(v[y == 0L])
    1 - (r[y == 0L] - r0) / n1
  }
  a <- v10(s$child); b <- v10(s$parent)
  c1 <- v01(s$child); d <- v01(s$parent)
  expected_var <- stats::var(a) / n1 + stats::var(c1) / n0 +
                  stats::var(b) / n1 + stats::var(d) / n0 -
                  2 * (stats::cov(a, b) / n1 + stats::cov(c1, d) / n0)

  expect_equal(res$se, sqrt(expected_var), tolerance = 1e-10)
  expect_equal(res$delta, res$auc_a - res$auc_b)
  expect_true(res$p.value < 0.05)
  expect_true(res$ci_low < res$delta && res$delta < res$ci_high)
  expect_equal(res$n_used, length(s$y))
})

test_that("the paired test is sharper than an unpaired one", {
  ## Because the two scores are computed on the same samples, the variance of
  ## their difference is much smaller than the sum of their variances: the
  ## shared part of the ranking cancels. This is the whole reason the function
  ## exists rather than subtracting two AUCs and reading a confidence interval.
  s <- mk_scores()
  res <- compare_auc(s$child, s$parent, s$y)
  se_unpaired <- sqrt(auc_ci(s$child, s$y)$se^2 + auc_ci(s$parent, s$y)$se^2)
  expect_lt(res$se, se_unpaired)
  expect_lt(res$se, 0.6 * se_unpaired)
  expect_lt(res$p.value, 0.05)
  expect_gt(res$delta, 0)
})

test_that("compare_auc orients its scores and says when it did", {
  s <- mk_scores()
  flipped <- compare_auc(-s$child, s$parent, s$y, labels = c("neg child", "parent"))
  plain   <- compare_auc(s$child, s$parent, s$y, labels = c("child", "parent"))
  expect_true(flipped$reversed_a)
  expect_false(flipped$reversed_b)
  ## reversing a score cannot change how well it discriminates
  expect_equal(flipped$auc_a, plain$auc_a, tolerance = 1e-12)
  expect_equal(flipped$p.value, plain$p.value, tolerance = 1e-12)
})

test_that("an identical comparison is a difference of zero at p = 1", {
  s <- mk_scores()
  res <- compare_auc(s$child, s$child, s$y)
  expect_equal(res$delta, 0)
  expect_equal(res$p.value, 1)
  expect_equal(res$ci_low, 0)
  expect_equal(res$ci_high, 0)
})

test_that("compare_auc compares only the rows where both scores exist", {
  s <- mk_scores(n = 300, seed = 3)
  a <- s$child; b <- s$parent
  a[1:100] <- NA_real_
  res <- compare_auc(a, b, s$y)
  expect_equal(res$n_used, 200L)
  expect_equal(res$n_case,
               sum(s$y[101:300] == 1L))
})

test_that("compare_auc refuses a comparison with a group of one", {
  expect_error(compare_auc(rnorm(10), rnorm(10), c(1L, rep(0L, 9))),
               "at least 2 samples in each outcome group")
})

test_that("auc_ci agrees with the DeLong and bootstrap routes", {
  s <- mk_scores(n = 300, seed = 5)
  a <- auc_ci(s$child, s$y)
  b <- auc_ci(s$child, s$y, method = "boot", n_boot = 400L, seed = 1)
  expect_equal(a$auc, b$auc)
  expect_true(b$ci_low < a$auc && a$auc < b$ci_high)
  expect_lt(abs(b$ci_low - a$ci_low), 0.05)
  expect_lt(abs(b$ci_high - a$ci_high), 0.05)
  expect_equal(a$n_used, 300L)
})

test_that("auc_ci is reproducible when a seed is given", {
  s <- mk_scores(n = 200, seed = 6)
  b1 <- auc_ci(s$child, s$y, method = "boot", n_boot = 100L, seed = 42)
  b2 <- auc_ci(s$child, s$y, method = "boot", n_boot = 100L, seed = 42)
  expect_equal(b1$ci_low, b2$ci_low)
  expect_equal(b1$ci_high, b2$ci_high)
})

test_that("rank_derived reports the sample count behind every candidate", {
  set.seed(21)
  n <- 200
  x <- data.frame(
    a = stats::rnorm(n),
    b = stats::rnorm(n)
  )
  ## `a` is observed for everyone; `b` only for the cases, which is the
  ## structure that makes an AUC meaningless
  y <- c(rep(0L, 100), rep(1L, 100))
  x$a <- c(stats::rnorm(100), stats::rnorm(100, 2))
  x$b <- c(rep(NA_real_, 100), stats::rnorm(100))
  d <- derive_candidates(x, ops = "ratio", verbose = FALSE)
  r <- rank_derived(d, y)

  expect_true(all(c("n_used", "n_case", "n_control", "coverage") %in%
                    names(r)))
  bad <- r[r$name == "a_div_b", ]
  ## a ratio needs both parents, so it survives on the cases alone
  expect_equal(bad$n_used, 100L)
  expect_equal(bad$n_control, 0L)
  expect_equal(bad$coverage, 0.5)
  ## and is therefore not scored at all rather than scored on one group
  expect_true(is.na(bad$auc))
  ## while the parent that everyone has is scored on everyone
  good <- rank_derived(d, y, original = x)
  expect_equal(good$n_used[good$name == "a_div_b"], 100L)
})

test_that("min_group keeps a two-control comparison out of the table", {
  set.seed(22)
  n <- 60
  x <- data.frame(p = stats::rnorm(n), q = stats::rnorm(n), r = stats::rnorm(n))
  y <- c(rep(0L, 30), rep(1L, 30))
  x$p[3:30] <- NA_real_          # only 2 controls have `p`
  d <- derive_candidates(x, ops = c("ratio", "inverse_ratio"), verbose = FALSE)
  book <- derive_book(d)
  strict <- rank_derived(d, y, min_group = 5L)
  loose  <- rank_derived(d, y, min_group = 2L)

  ## a ratio drawn on `p` is defined for 32 samples, 2 of which are controls;
  ## the comparison it would report is 30 cases against 2 men
  ratio_name <- book$name[book$expr == "p / q"]
  expect_length(ratio_name, 1L)
  expect_true(is.na(strict$auc[strict$name == ratio_name]))
  expect_false(is.na(loose$auc[loose$name == ratio_name]))
  expect_equal(loose$n_control[loose$name == ratio_name], 2L)
  expect_equal(loose$coverage[loose$name == ratio_name], 32 / 60)

  ## while a ratio drawn on the two complete indicators is scored on everyone
  ok_name <- book$name[book$expr == "q / r"]
  expect_false(is.na(strict$auc[strict$name == ok_name]))
  expect_equal(strict$n_used[strict$name == ok_name], 60L)
})

test_that("min_coverage removes candidates before they are built", {
  set.seed(23)
  n <- 100
  x <- data.frame(p = stats::rnorm(n), q = stats::rnorm(n), r = stats::rnorm(n))
  x$p[1:60] <- NA_real_
  full <- derive_candidates(x, arity = 2L, ops = "ratio", verbose = FALSE)
  cut  <- derive_candidates(x, arity = 2L, ops = "ratio", min_coverage = 0.9,
                            verbose = FALSE)
  expect_lt(ncol(cut), ncol(full))
  ## everything that survives is defined for at least 90% of the samples
  expect_true(all(vapply(cut, function(z) mean(is.finite(z)) >= 0.9,
                         logical(1))))
  ## and nothing that involved the missing indicator survives
  expect_false(any(grepl("^p_", names(cut)) | grepl("_p_", names(cut))))
})

test_that("orient decides the direction instead of hiding it", {
  set.seed(31)
  n <- 120
  y <- c(rep(0L, 60), rep(1L, 60))
  s <- c(stats::rnorm(60, 0), stats::rnorm(60, 1.2))   # high in the cases
  hi <- auc_ci(s, y, orient = "high")
  lo <- auc_ci(s, y, orient = "low")
  auto <- auc_ci(s, y)
  expect_false(hi$reversed)
  expect_true(lo$reversed)
  ## negating a score maps A to 1 - A exactly, ties included
  expect_equal(hi$auc, 1 - lo$auc)
  expect_equal(auto$auc, hi$auc)
  expect_gt(hi$auc, 0.5)
  ## a protective marker read in its own direction sits below one half, and
  ## so does its interval -- which is the whole point of not orienting
  prot <- -s
  ph <- auc_ci(prot, y, orient = "high")
  expect_lt(ph$auc, 0.5)
  expect_lt(ph$ci_high, 0.5)
  expect_equal(auc_ci(prot, y)$auc, hi$auc)
})

test_that("compare_auc carries the orientation into the difference", {
  set.seed(32)
  n <- 150
  parent <- stats::rnorm(n)
  mirror <- -parent                    # same discrimination, opposite direction
  y <- as.integer(parent + stats::rnorm(n) > 0)
  ## oriented, the two are the same information and the difference is zero
  orient <- compare_auc(parent, mirror, y)
  expect_true(orient$reversed_b)
  expect_equal(orient$delta, 0)
  ## fixed to "high", the difference is between signed associations, which is
  ## what a reader who asked for "high" is asking about
  signed <- compare_auc(parent, mirror, y, orient = "high")
  expect_false(signed$reversed_a || signed$reversed_b)
  expect_equal(signed$delta, signed$auc_a - signed$auc_b)
  expect_gt(abs(signed$delta), 0.2)
})
