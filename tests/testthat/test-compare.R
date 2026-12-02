## Quartile tables, C-index comparison and stratified sensitivity.

qc_sim <- function(n = 600, seed = 1) {
  set.seed(seed)
  x <- data.frame(a = rlnorm(n), b = rlnorm(n))
  r <- x$a / x$b
  lp <- 0.55 * as.numeric(scale(log(r)))
  list(score = r, a = x$a, b = x$b,
       time = stats::rexp(n, exp(lp - mean(lp))),
       status = stats::rbinom(n, 1, 0.7),
       age = stats::rnorm(n, 62, 9))
}

test_that("cox_quartiles groups the marker into equal quarters", {
  d <- qc_sim()
  q <- cox_quartiles(d$score, d$time, d$status)
  expect_s3_class(q, "icare_quartiles")
  expect_equal(nrow(q$table), 4L)
  expect_equal(q$table$n, rep(150L, 4L))
  expect_equal(sum(q$table$n), q$n)
  ## the reference row is present, is 1, and has no interval
  expect_equal(q$table$hr[1L], 1)
  expect_true(is.na(q$table$hr_low[1L]))
  expect_true(q$table$is_reference[1L])
})

test_that("cox_quartiles finds the gradient it was built to find", {
  d <- qc_sim(800, 2)
  q <- cox_quartiles(d$score, d$time, d$status,
                     covariates = data.frame(age = d$age))
  expect_lt(q$p_trend, 0.001)
  expect_lt(q$p_group, 0.001)
  ## the trend ratio is per group step, so it sits between a coin toss and
  ## the top-versus-bottom comparison
  expect_gt(q$hr_trend, 1)
  expect_lt(q$hr_trend, q$table$hr[4L])
  ## monotone here: every group above the reference is worse
  expect_true(all(q$table$hr[-1L] > 1))
})

test_that("cox_quartiles honours explicit breaks, labels and a reference", {
  d <- qc_sim(600, 3)
  q <- cox_quartiles(d$score, d$time, d$status,
                     breaks = c(0.5, 1, 2),
                     labels = c("low", "mid", "high", "top"),
                     ref = 4L)
  expect_equal(q$table$group, c("low", "mid", "high", "top"))
  expect_equal(q$table$n, as.integer(table(cut(d$score, c(-Inf, 0.5, 1, 2, Inf)))))
  expect_equal(q$table$hr[4L], 1)
  expect_equal(q$ref, "top")
  ## every observation lands in a group even outside the given range
  expect_equal(sum(q$table$n), q$n)
})

test_that("cox_quartiles rejects input it cannot group", {
  d <- qc_sim(300, 4)
  expect_error(cox_quartiles(rep(1, 300), d$time, d$status), "ties")
  expect_error(cox_quartiles(d$score, d$time, d$status,
                             labels = c("a", "b")), "labels")
  expect_error(cox_quartiles(d$score, d$time, d$status, ref = 9L), "ref")
})

test_that("compare_c_index orients a protective marker and keeps it paired", {
  d <- qc_sim(500, 5)
  set.seed(6)
  noise <- stats::rnorm(500)
  cmp <- compare_c_index(d$score, -d$score, noise,
                         time = d$time, status = d$status,
                         labels = c("pos", "neg", "noise"),
                         n_boot = 40L, seed = 2)
  expect_s3_class(cmp, "icare_cindex")
  expect_equal(cmp$c_index$marker, c("pos", "neg", "noise"))
  ## reversing the sign must not change the reported concordance
  expect_equal(cmp$c_index$c_index[1L], cmp$c_index$c_index[2L],
               tolerance = 1e-10)
  expect_true(cmp$c_index$reversed[2L])
  expect_false(cmp$c_index$reversed[1L])
  ## the noise marker is a coin toss
  expect_lt(abs(cmp$c_index$c_index[3L] - 0.5), 0.06)
  ## three markers give three pairs
  expect_equal(nrow(cmp$delta), 3L)
  expect_true(all(c("marker_a", "marker_b", "delta", "ci_low", "ci_high",
                    "p.value") %in% names(cmp$delta)))
})

test_that("compare_c_index returns the same C as concordance by hand", {
  d <- qc_sim(400, 7)
  cmp <- compare_c_index(d$score, time = d$time, status = d$status,
                         n_boot = 0L)
  dat <- data.frame(time = d$time, status = d$status, s = d$score)
  by_hand <- as.numeric(survival::concordance(
    survival::Surv(time, status) ~ s, data = dat, reverse = TRUE)$concordance)
  expect_equal(cmp$c_index$c_index, by_hand, tolerance = 1e-10)
  ## without replicates there is no interval, and that is reported as NA
  expect_true(is.na(cmp$c_index$ci_low[1L]))
  expect_equal(cmp$n_boot, 0L)
})

test_that("compare_c_index accepts a data.frame and rejects ragged input", {
  d <- qc_sim(300, 8)
  m <- data.frame(one = d$score, two = d$b)
  cmp <- compare_c_index(m, time = d$time, status = d$status, n_boot = 0L)
  expect_equal(cmp$c_index$marker, c("one", "two"))
  expect_error(compare_c_index(d$score[-1], time = d$time, status = d$status),
               "time")
})

test_that("cox_strata returns the covariate and the stratified fit", {
  d <- qc_sim(600, 9)
  set.seed(10)
  stage <- sample(c("I-II", "III", "IV"), 600, TRUE)
  st <- cox_strata(d$score, d$time, d$status, strata = stage,
                   covariates = data.frame(age = d$age))
  expect_s3_class(st, "icare_strata")
  expect_equal(nrow(st), 2L)
  expect_equal(st$model, c("Covariate", "Stratified"))
  expect_true(all(is.finite(st$hr)))
  expect_equal(st$strata_levels, rep(3L, 2L))
  ## the default is per SD, so that the table can be read next to the
  ## unstratified estimate from cox_increment(), which is also per SD
  expect_true(attr(st, "standardize"))
  st2 <- cox_strata(d$score, d$time, d$status, strata = stage,
                    covariates = data.frame(age = d$age),
                    standardize = FALSE)
  expect_false(attr(st2, "standardize"))
  ## scaling the marker rescales the ratio by exactly the SD and leaves the
  ## p-value alone
  expect_lt(abs(log(st$hr[1L]) - stats::sd(d$score) * log(st2$hr[1L])), 1e-6)
  expect_equal(st2$p.value[1L], st$p.value[1L], tolerance = 1e-6)
})

test_that("cox_strata rejects a constant stratifier", {
  d <- qc_sim(300, 11)
  expect_error(cox_strata(d$score, d$time, d$status, strata = rep("A", 300)),
               "two levels")
})

test_that("the new print methods run without error", {
  d <- qc_sim(300, 12)
  expect_output(print(cox_quartiles(d$score, d$time, d$status)), "icare_quartiles")
  expect_output(print(compare_c_index(d$score, time = d$time, status = d$status,
                                      n_boot = 10L, seed = 3)), "icare_cindex")
  set.seed(13)
  expect_output(print(cox_strata(d$score, d$time, d$status,
                                 strata = sample(c("F", "M"), 300, TRUE))),
                "icare_strata")
})
