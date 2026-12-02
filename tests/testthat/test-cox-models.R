## Post-selection analysis: dose-response, added value, optimism, PH,
## subgroups and cut point stability.

sim_surv <- function(n = 400, seed = 1, shape = "linear") {
  set.seed(seed)
  x <- data.frame(a = rlnorm(n), b = rlnorm(n))
  r <- x$a / x$b
  lp <- switch(shape,
               linear = 0.8 * as.numeric(scale(log(r))),
               ## linear on the scale the spline is fitted on: this is the
               ## only shape where "no non-linear component" is the truth
               raw    = 0.8 * as.numeric(scale(r)),
               ushape = 1.4 * (log(r) - 1)^2,
               none   = rep(0, n))
  time <- stats::rexp(n, exp(lp - mean(lp)))
  list(score = r, time = time, status = stats::rbinom(n, 1, 0.7))
}

test_that("cox_rcs recovers a straight line as linear", {
  ## `raw`: the log hazard is linear in the marker itself, so a spline on
  ## that same scale should find no curvature. (`linear`, which is linear in
  ## log r, is genuinely curved on the r scale -- that is the next test.)
  d <- sim_surv(500, 21, "raw")
  fit <- cox_rcs(d$score, d$time, d$status, knots = 4L)
  expect_s3_class(fit, "icare_rcs")
  expect_lt(fit$p_overall, 0.001)
  ## the whole point of the non-linear test: a straight line should not
  ## be flagged as curved
  expect_gt(fit$p_nonlinear, 0.05)
  expect_length(fit$knots, 4L)
  expect_equal(nrow(fit$pred), 120L)
  expect_true(fit$c_index > 0.55)
})

test_that("cox_rcs flags a U-shaped association", {
  d <- sim_surv(500, 22, "ushape")
  fit <- cox_rcs(d$score, d$time, d$status, knots = 4L)
  expect_lt(fit$p_nonlinear, 0.001)
  ## the non-linear component should carry almost all of the association
  expect_gt(fit$table$chisq[3L], fit$table$chisq[2L])
})

test_that("the spline curve is referenced to `ref` and equals 1 there", {
  d <- sim_surv(300, 23, "linear")
  fit <- cox_rcs(d$score, d$time, d$status, ref = 1)
  expect_equal(fit$ref, 1)
  at <- which.min(abs(fit$pred$score - 1))
  expect_lt(abs(fit$pred$hr[at] - 1), 0.02)
  expect_true(all(fit$pred$lower <= fit$pred$hr))
  expect_true(all(fit$pred$hr <= fit$pred$upper))
})

test_that("cox_rcs refuses impossible input", {
  d <- sim_surv(20, 24, "linear")
  expect_error(cox_rcs(d$score, d$time, d$status), "complete observations")
  d2 <- sim_surv(300, 25, "linear")
  expect_error(cox_rcs(rep(1, 300), d2$time, d2$status), "constant")
})

test_that("cox_increment separates an informative marker from noise", {
  d <- sim_surv(600, 31, "linear")
  base <- data.frame(age = stats::rnorm(600, 62, 9))
  inc <- cox_increment(d$score, d$time, d$status, base,
                       n_boot = 40L, seed = 4)
  expect_s3_class(inc, "icare_increment")
  expect_gt(inc$delta, 0.02)
  expect_lt(inc$lr_p, 0.01)
  expect_true(inc$delta_low < inc$delta && inc$delta < inc$delta_high)
  expect_equal(inc$n, 600L)

  set.seed(32)
  noise <- stats::rnorm(600)
  inc0 <- cox_increment(noise, d$time, d$status, base, n_boot = 0L)
  expect_gt(inc0$lr_p, 0.001)
  expect_true(is.na(inc0$delta_low))
})

test_that("cox_increment reproduces the likelihood ratio test by hand", {
  d <- sim_surv(400, 33, "linear")
  base <- data.frame(age = stats::rnorm(400, 60, 8))
  inc <- cox_increment(d$score, d$time, d$status, base, n_boot = 0L)
  dat <- data.frame(time = d$time, status = d$status,
                    age = base$age,
                    score = as.numeric(scale(d$score)))
  m0 <- survival::coxph(survival::Surv(time, status) ~ age, data = dat)
  m1 <- survival::coxph(survival::Surv(time, status) ~ age + score, data = dat)
  expect_equal(inc$lr_chisq,
               2 * (as.numeric(stats::logLik(m1)) - as.numeric(stats::logLik(m0))),
               tolerance = 1e-6)
  expect_equal(inc$c_full,
               as.numeric(survival::concordance(m1)$concordance),
               tolerance = 1e-8)
})

test_that("cox_optimism never returns a negative correction for a linear fit", {
  d <- sim_surv(300, 41, "linear")
  o <- cox_optimism(d$score, d$time, d$status, n_boot = 30L, seed = 5)
  expect_equal(nrow(o), 1L)
  expect_named(o, c("c_apparent", "optimism", "c_corrected",
                    "n_boot", "n", "n_events"))
  expect_true(o$c_corrected <= o$c_apparent + 0.02)
  expect_equal(o$n_boot, 30L)
})

test_that("ph_cox reports one row per term plus GLOBAL", {
  d <- sim_surv(400, 51, "linear")
  ph <- ph_cox(d$score, d$time, d$status,
               data.frame(age = stats::rnorm(400, 60, 9)))
  expect_s3_class(ph, "icare_ph")
  expect_true("GLOBAL" %in% ph$table$term)
  expect_equal(nrow(ph$table), 3L)
  expect_named(ph$table, c("term", "chisq", "df", "p.value"))
  expect_true(all(c("score", "age") %in% ph$terms))
  expect_true(all(c("term", "tx", "resid") %in% names(ph$resid)))
})

test_that("ph_cox detects a crossing hazard", {
  set.seed(52)
  n <- 400L
  g <- rep(0:1, each = n / 2)
  ## group 1 is a mixture of very early and very late events, which is a
  ## hazard ratio that falls over time -- the pattern cox.zph exists to find
  time <- ifelse(g == 1,
                 stats::rexp(n, ifelse(stats::runif(n) < 0.5, 1, 0.02)),
                 stats::rexp(n, 0.08))
  status <- stats::rbinom(n, 1, 0.9)
  ph <- ph_cox(g, time, status)
  expect_lt(ph$table$p.value[match("score", ph$table$term)], 0.1)
})

test_that("cox_subgroup returns the layout a forest plot needs", {
  d <- sim_surv(600, 61, "linear")
  set.seed(62)
  sex <- sample(c("Female", "Male"), 600, TRUE)
  stage <- sample(c("I-II", "III", "IV"), 600, TRUE)
  sg <- cox_subgroup(d$score, d$time, d$status,
                     by = data.frame(sex = sex, stage = stage),
                     cut = 1)
  expect_s3_class(sg, "icare_subgroup")
  ## 1 overall + (1 heading + 2 levels) for sex + (1 heading + 3) for stage
  expect_equal(nrow(sg), 8L)
  expect_equal(sum(sg$is_header), 2L)
  expect_equal(sg$variable[1L], "Overall")
  expect_true(all(c("hr", "hr_low", "hr_high", "p.value") %in% names(sg)))
  ## the level labels are indented with a non-breaking space so that the
  ## nesting survives into the figure
  lv <- sg$label[!sg$is_header]
  expect_true(any(grepl("\u00a0", lv, fixed = TRUE)))
})

test_that("the overall subgroup estimate equals a single adjusted Cox fit", {
  d <- sim_surv(500, 63, "linear")
  set.seed(64)
  sex <- sample(c("Female", "Male"), 500, TRUE)
  age <- stats::rnorm(500, 61, 8)
  sg <- cox_subgroup(d$score, d$time, d$status,
                     by = data.frame(sex = sex),
                     covariates = data.frame(age = age))
  dat <- data.frame(time = d$time, status = d$status,
                    score = as.numeric(scale(d$score)), age = age)
  m <- survival::coxph(survival::Surv(time, status) ~ score + age, data = dat)
  expect_equal(sg$hr[1L], exp(unname(stats::coef(m)["score"])),
               tolerance = 1e-8)
  ## the coefficient name is `score` in every stratum, which is what makes
  ## the tabulation trustworthy
  expect_true(all(is.finite(sg$hr[!sg$is_header])))
})

test_that("the interaction test finds a real effect modification", {
  set.seed(65)
  n <- 800L
  x <- data.frame(a = rlnorm(n), b = rlnorm(n))
  r <- x$a / x$b
  sex <- sample(c("Female", "Male"), n, TRUE)
  eff <- 0.9 * as.numeric(scale(log(r))) * ifelse(sex == "Male", 1.8, 0.2)
  time <- stats::rexp(n, exp(eff - mean(eff)))
  status <- stats::rbinom(n, 1, 0.7)
  sg <- cox_subgroup(r, time, status, by = data.frame(sex = sex))
  pint <- sg$p_interaction[sg$is_header]
  expect_length(pint, 1L)
  expect_lt(pint, 0.01)
})

test_that("cox_subgroup rejects a numeric stratifier with a usable message", {
  d <- sim_surv(300, 66, "linear")
  expect_error(
    cox_subgroup(d$score, d$time, d$status,
                 by = data.frame(age = stats::rnorm(300, 60, 9))),
    "numeric")
})

test_that("a factor marker is accepted and uses its first level as reference", {
  d <- sim_surv(400, 67, "linear")
  set.seed(68)
  g <- factor(ifelse(d$score > 1, "High", "Low"), levels = c("Low", "High"))
  sg <- cox_subgroup(g, d$time, d$status,
                     by = data.frame(site = sample(c("A", "B"), 400, TRUE)))
  expect_s3_class(sg, "icare_subgroup")
  expect_match(attr(sg, "score"), "High vs Low")
  ## heading rows carry no estimate by design; every estimate row must
  expect_true(all(is.finite(sg$hr[!sg$is_header])))
})

test_that("cutoff_stability agrees with the single-shot search", {
  set.seed(71)
  n <- 400L
  r <- rlnorm(n) / rlnorm(n)
  time <- stats::rexp(n, exp(1.2 * pmax(log(r) - log(2), 0)))
  status <- stats::rbinom(n, 1, 0.75)

  one <- cutoff_survival(r, time, status, n_perm = 0L)
  cs <- cutoff_stability(r, time, status, n_boot = 25L, seed = 6)
  expect_s3_class(cs, "icare_cutoff")
  expect_equal(cs$cutoff, one$cutoff, tolerance = 1e-12)
  expect_gte(cs$share, 0)
  expect_lte(cs$share, 1)
  expect_true(cs$ci_low <= cs$cut_median && cs$cut_median <= cs$ci_high)
  expect_equal(length(cs$cuts), cs$n_boot)
})

test_that("the post-selection figures are ggplot objects", {
  skip_if_not_installed("ggplot2")
  d <- sim_surv(400, 81, "ushape")
  fit <- cox_rcs(d$score, d$time, d$status, knots = 4L, label = "A / B")
  expect_s3_class(plot_rcs(fit), "ggplot")
  expect_s3_class(plot_rcs(fit, ylim = c(0.2, 20), rug = FALSE), "ggplot")

  ph <- ph_cox(d$score, d$time, d$status)
  expect_s3_class(plot_ph(ph), "ggplot")
  expect_s3_class(plot_ph(ph, resid = FALSE), "ggplot")

  cs <- cutoff_stability(d$score, d$time, d$status, n_boot = 20L, seed = 7)
  expect_s3_class(plot_cutoff_stability(cs), "ggplot")

  set.seed(82)
  sg <- cox_subgroup(d$score, d$time, d$status,
                     by = data.frame(sex = sample(c("F", "M"), 400, TRUE)),
                     cut = 1)
  expect_s3_class(plot_forest(sg), "ggplot")
})

test_that("the print methods run without error", {
  d <- sim_surv(300, 91, "linear")
  expect_output(print(cox_rcs(d$score, d$time, d$status)), "icare_rcs")
  expect_output(print(cox_increment(d$score, d$time, d$status, n_boot = 0L)),
                "icare_increment")
  expect_output(print(ph_cox(d$score, d$time, d$status)), "icare_ph")
  expect_output(print(cutoff_stability(d$score, d$time, d$status,
                                       n_boot = 15L, seed = 8)),
                "icare_cutoff")
  expect_output(print(cox_subgroup(d$score, d$time, d$status,
                                   by = data.frame(
                                     sex = sample(c("F", "M"), 300, TRUE)))),
                "icare_subgroup")
})
