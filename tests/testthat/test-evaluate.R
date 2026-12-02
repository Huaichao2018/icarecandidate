set.seed(42)
n <- 80
mk <- function() {
  data.frame(
    neu = stats::rnorm(n, 5, 1),
    lym = stats::rnorm(n, 2, 0.5),
    plt = stats::rnorm(n, 250, 40)
  )
}

test_that("rank_derived recovers the signal it was built from", {
  x <- mk()
  y <- as.integer((x$neu / x$lym) > stats::median(x$neu / x$lym))
  d <- derive_candidates(x, ops = "ratio", verbose = FALSE)
  r <- rank_derived(d, y)
  expect_true(is.data.frame(r))
  expect_identical(r$name[1], "neu_div_lym")
  expect_true(r$auc[1] > 0.9)
})

test_that("rank_derived output is sorted and adjusted", {
  x <- mk()
  y <- stats::rbinom(n, 1, 0.5)
  d <- derive_candidates(x, ops = c("ratio", "product"), verbose = FALSE)
  r <- rank_derived(d, y)
  expect_true(all(diff(r$auc) <= 0))
  expect_true(all(r$p.adjust >= r$p.value - 1e-12))
  expect_true(all(r$p.adjust <= 1))
})

test_that("gain is measured against the best original indicator", {
  x <- mk()
  y <- as.integer((x$neu / x$lym) > stats::median(x$neu / x$lym))
  d <- derive_candidates(x, ops = "ratio", verbose = FALSE)
  r <- rank_derived(d, y, original = x)
  expect_true(r$gain[1] > 0)
})

test_that("select_derived returns a reduced, ledger-consistent matrix", {
  x <- mk()
  y <- as.integer((x$neu / x$lym) > stats::median(x$neu / x$lym))
  d <- derive_candidates(x, ops = c("ratio", "product"), verbose = FALSE)
  s <- select_derived(d, y, top_n = 3L, min_auc = 0)
  expect_lte(ncol(s), 3L)
  expect_identical(names(s), derive_book(s)$name)
})

test_that("rank_derived errors when there is nothing to rank", {
  expect_error(
    rank_derived(data.frame(), c(0, 1, 0, 1)),
    "run derive"
  )
})

test_that("the gain baseline is orientation-free", {
  ## A marker that runs LOW in the cases separates just as sharply as one
  ## that runs high; before the fix the baseline used max(AUC) and credited
  ## composites with a gain their parents had already earned.
  set.seed(7)
  y <- c(rep(0L, 60), rep(1L, 60))
  x <- data.frame(
    hi = c(stats::rnorm(60, 0), stats::rnorm(60, 2)),
    lo = c(stats::rnorm(60, 0), stats::rnorm(60, -2))
  )
  auc1 <- function(s, o) {
    n1 <- sum(o == 1L); n0 <- sum(o == 0L)
    (sum(rank(s)[o == 1L]) - n1 * (n1 + 1) / 2) / (n1 * n0)
  }
  a_hi <- auc1(x$hi, y); a_lo <- auc1(x$lo, y)
  expect_true(a_hi > 0.7)
  expect_true(a_lo < 0.3)
  expected <- max(a_hi, 1 - a_hi, a_lo, 1 - a_lo)
  d <- derive_candidates(x, ops = "advanced", verbose = FALSE)
  r <- rank_derived(d, y)
  expect_equal(r$auc[1] - r$gain[1], expected, tolerance = 1e-10)
})

test_that("the AUC interval stays inside [0, 1]", {
  ## A near-perfect separation on a small sample puts the Wald upper limit
  ## above one: 0.925 with 8 cases and 10 controls reaches 1.08. An interval
  ## that leaves the range of the statistic is not a wider interval, it is a
  ## wrong one, and `auc_ci()` already clamps -- the two must agree.
  set.seed(12)
  n1 <- 8L; n0 <- 10L
  xs <- data.frame(m = c(stats::rnorm(n1, 2.6), stats::rnorm(n0)),
                   q = stats::rnorm(n1 + n0))
  ys <- c(rep(1L, n1), rep(0L, n0))
  r <- rank_derived(derive_candidates(xs, ops = "basic", verbose = FALSE), ys)
  expect_true(all(r$ci_high <= 1 + 1e-12))
  expect_true(all(r$ci_low >= -1e-12))
  expect_equal(r$ci_high[1L], 1)
  ## the clamping is what an unclamped Wald interval would have exceeded
  expect_gt(r$auc[1L] + stats::qnorm(0.975) * r$se[1L], 1)
})

test_that("a one-class outcome is refused with a countable message", {
  ## regression: this used to reach max(..., na.rm = TRUE) on an all-NA
  ## vector, so the user saw "no non-missing arguments to max; returning
  ## -Inf" and a table of NA instead of being told what was wrong
  x <- mk()
  d <- derive_candidates(x, ops = "ratio", verbose = FALSE)
  expect_error(rank_derived(d, rep(1L, n), original = x), "0 control")
  expect_error(rank_derived(d, rep(0L, n)), "0 case")
  expect_error(rank_derived(d, c(1L, rep(0L, n - 1L)), original = x), "1 case")
})

test_that("print honours digits outside the candidate table too", {
  ## regression: .fmt_signed rounded to `digits` and then formatted with a
  ## hard-coded three decimals, so digits = 5 changed nothing visible
  set.seed(33)
  x <- mk()
  y <- as.integer((x$neu / x$lym) > stats::median(x$neu / x$lym))
  v <- validate_derived(x, y, ops = "basic", folds = 3L, repeats = 1L,
                        seed = 1, verbose = FALSE)
  wide <- capture.output(print(v, digits = 5))
  expect_true(any(grepl("AUC \\d\\.\\d{5}", wide)))
  expect_true(any(grepl("Selection bias: \\+0\\.\\d{5}", wide)))
  narrow <- capture.output(print(v, digits = 3))
  expect_true(any(grepl("AUC \\d\\.\\d{3} ", narrow)))
  expect_false(any(grepl("AUC \\d\\.\\d{5}", narrow)))
})
