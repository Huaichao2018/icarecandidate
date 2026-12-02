## The one-shot profile: it has to return every component, survive a
## component that cannot be estimated, and keep the numbers reproducible.

pf_sim <- function(n = 360, seed = 1) {
  set.seed(seed)
  a <- stats::rlnorm(n)
  b <- stats::rlnorm(n)
  score <- a / b
  lp <- 0.7 * as.numeric(scale(log(score)))
  data.frame(
    a = a, b = b, score = score,
    time = stats::rexp(n, exp(lp - 1)),
    status = stats::rbinom(n, 1, 0.85),
    age = stats::rnorm(n, 62, 9),
    sex = rep(c("F", "M"), length.out = n),
    stringsAsFactors = FALSE)
}

pf_fit <- function(d = pf_sim(), ...) {
  cox_profile(d$score, d$time, d$status, label = "a / b",
              n_boot = 25, n_perm = 25, seed = 7, ...)
}

test_that("cox_profile returns every component it was asked for", {
  p <- pf_fit()
  expect_s3_class(p, "icare_profile")
  expect_equal(p$n, nrow(pf_sim()))
  expect_equal(p$status$state[p$status$component == "hazard"], "ok")
  expect_s3_class(p$quartiles, "icare_quartiles")
  expect_s3_class(p$rcs, "icare_rcs")
  expect_s3_class(p$optimism, "icare_optimism")
  expect_s3_class(p$ph, "icare_ph")
  expect_s3_class(p$stability, "icare_cutoff")
  expect_true(is.data.frame(p$cutoff))
  ## the analysis frame holds the marker on its original scale, which is what
  ## a Kaplan-Meier redrawn from the object needs
  expect_equal(p$data$score, pf_sim()$score)
  expect_true(all(p$status$component %in% .profile_components))
  expect_equal(nrow(p$status), length(.profile_components))
})

test_that("a missing covariate set or stratifier is skipped, not failed", {
  p <- pf_fit()
  expect_equal(p$status$state[p$status$component == "increment"], "skipped")
  expect_equal(p$status$state[p$status$component == "subgroup"], "skipped")
  expect_null(p$increment)
  expect_null(p$subgroup)
  ## without covariates the univariable and adjusted columns coincide
  expect_equal(p$hazard$adjusted, "none")
  expect_equal(p$hazard$hr_uni, p$hazard$hr_adj)
  ## and the message says why, rather than reporting a convergence failure
  msg <- p$status$message[p$status$component == "increment"]
  expect_match(msg, "covariates")
})

test_that("skip leaves the other components untouched", {
  d <- pf_sim()
  full <- cox_profile(d$score, d$time, d$status, covariates = data.frame(age = d$age),
                      n_boot = 25, n_perm = 25, seed = 7)
  part <- cox_profile(d$score, d$time, d$status, covariates = data.frame(age = d$age),
                      n_boot = 25, n_perm = 25, seed = 7,
                      skip = "rcs")
  expect_null(part$rcs)
  expect_equal(part$status$state[part$status$component == "rcs"], "skipped")
  ## the seed offsets are fixed rather than positional, so dropping one
  ## component does not reshuffle the bootstrap streams of the others
  expect_equal(part$stability$cutoff, full$stability$cutoff)
  expect_equal(part$stability$share, full$stability$share)
  expect_equal(part$increment$delta, full$increment$delta)
})

test_that("a component that cannot be fitted is reported and the rest survive", {
  d <- pf_sim()
  ## a numeric stratifier is rejected by cox_subgroup()
  p <- cox_profile(d$score, d$time, d$status,
                   by = data.frame(sex = as.numeric(d$sex == "M")),
                   n_boot = 25, n_perm = 25, seed = 7)
  expect_equal(p$status$state[p$status$component == "subgroup"], "failed")
  expect_match(p$status$message[p$status$component == "subgroup"], "numeric")
  expect_null(p$subgroup)
  ## everything else still ran
  expect_equal(sum(p$status$state == "ok"), length(.profile_components) - 2L)
  expect_s3_class(p$rcs, "icare_rcs")
})

test_that("an unknown component name in skip is an error, not a silence", {
  d <- pf_sim()
  expect_error(cox_profile(d$score, d$time, d$status, skip = "quartile"),
               "Unknown component")
  expect_error(cox_profile(d$score, d$time, d$status, skip = c("rcs", "typo")),
               "typo")
})

test_that("cox_profile rejects input that cannot be lined up", {
  d <- pf_sim()
  expect_error(cox_profile(d$score, d$time[-1], d$status), "same length")
  expect_error(cox_profile(d$score, d$time, d$status,
                           covariates = data.frame(age = d$age[-1])),
               "rows")
  expect_error(cox_profile(d$score, d$time, d$status,
                           by = data.frame(sex = d$sex[-1])), "rows")
})

test_that("a profile of a numeric vector needs no IcareStat", {
  d <- pf_sim()
  p <- cox_profile(d$score, d$time, d$status, label = "a / b",
                   n_boot = 25, n_perm = 25, seed = 7)
  expect_equal(p$label, "a / b")
  expect_true(is.na(p$expr))
  expect_equal(p$n, nrow(d))
})

test_that("cox_profile can screen for the candidate itself", {
  d <- pf_sim(300, 3)
  st <- create_stat(raw.data = d[, c("a", "b")],
                    info.data = d[, c("time", "status")])
  st <- derive_candidates(st, arity = 2L, verbose = FALSE)
  cx <- cox_derived(st, d$time, d$status, progress = FALSE)
  best <- cx$name[which.max(cx$c_index)]
  p <- cox_profile(st, d$time, d$status, n_boot = 20, n_perm = 20, seed = 7)
  expect_equal(p$candidate, best)
  expect_equal(p$picked, "screened")
  ## the derivation formula travels with the object
  expect_equal(p$expr, "a / b")
})

test_that("a raw column can be profiled as well as a derived one", {
  d <- pf_sim(300, 4)
  st <- create_stat(raw.data = d[, c("a", "b")],
                    info.data = d[, c("time", "status")])
  p <- cox_profile(st, d$time, d$status, candidate = "a",
                   n_boot = 20, n_perm = 20, seed = 7)
  expect_equal(p$label, "a")
  expect_true(is.na(p$expr))
  expect_error(cox_profile(st, d$time, d$status, candidate = "nope"),
               "neither a derived nor a raw column")
})

test_that("the analysis set drops incomplete rows once, for every component", {
  d <- pf_sim()
  d$score[c(1, 5, 9)] <- NA
  d$time[2] <- NA
  d$status[3] <- NA
  d$age[4] <- NA
  p <- cox_profile(d$score, d$time, d$status,
                   covariates = data.frame(age = d$age),
                   n_boot = 20, n_perm = 20, seed = 7)
  ## six distinct rows are damaged: three scores, one time, one event,
  ## one covariate
  expect_equal(p$n, nrow(d) - 6L)
  expect_equal(nrow(p$data), p$n)
  ## every component was fitted on that same set
  expect_equal(p$rcs$n, p$n)
  expect_equal(p$increment$n, p$n)
  expect_equal(p$ph$n, p$n)
})

test_that("print and summary report the same numbers", {
  d <- pf_sim()
  p <- cox_profile(d$score, d$time, d$status,
                   covariates = data.frame(age = d$age),
                   by = data.frame(sex = d$sex),
                   n_boot = 25, n_perm = 25, seed = 7)
  txt <- utils::capture.output(print(p))
  expect_true(any(grepl("Adjusted HR", txt)))
  expect_true(any(grepl("Interaction \\(sex\\)", txt)))

  s <- summary(p)
  expect_s3_class(s, "icare_profile_summary")
  expect_s3_class(s, "data.frame")
  expect_true(all(c("component", "metric", "value", "display") %in% names(s)))
  ## value is the number, display is the same number formatted
  hr_row <- s[s$component == "hazard" & s$metric == "HR per SD (adjusted)", ]
  expect_equal(hr_row$value, p$hazard$hr_adj)
  expect_match(hr_row$display, "^[0-9.]+ \\([0-9.]+-[0-9.]+\\)$")
  ## the blocks are the components that ran
  expect_setequal(unique(s$component),
                  c("profile", "hazard", "quartiles", "rcs", "increment",
                    "optimism", "ph", "cutoff", "stability", "subgroup"))
  ## printing the summary is grouped, not a raw data.frame dump
  stxt <- utils::capture.output(print(s))
  expect_true(any(grepl("^  rcs$", stxt)))
})

test_that("a profile survives a round trip through saveRDS", {
  d <- pf_sim()
  p <- pf_fit(d, covariates = data.frame(age = d$age))
  f <- tempfile(fileext = ".rds")
  on.exit(unlink(f), add = TRUE)
  saveRDS(p, f)
  q <- readRDS(f)
  expect_s3_class(q, "icare_profile")
  expect_equal(q$label, p$label)
  expect_equal(q$n, p$n)
  expect_equal(summary(q)$value, summary(p)$value)
  ## the stored models are intact, so the plot methods still work
  expect_s3_class(plot(q, "rcs"), "ggplot")
})

test_that("plot returns one panel and draws several", {
  d <- pf_sim()
  p <- pf_fit(d, covariates = data.frame(age = d$age),
              by = data.frame(sex = d$sex))
  expect_s3_class(plot(p, "rcs"), "ggplot")
  expect_s3_class(plot(p, "ph"), "ggplot")
  expect_s3_class(plot(p, "cutoff"), "ggplot")
  expect_s3_class(plot(p, "forest"), "ggplot")
  ## the Kaplan-Meier panel carries a numbers-at-risk strip, which is a grob
  expect_true(inherits(plot(p, "km"), "grob"))

  f <- tempfile(fileext = ".pdf")
  on.exit(unlink(f), add = TRUE)
  grDevices::pdf(f)
  expect_silent(plot(p, "all"))
  grDevices::dev.off()
  expect_gt(file.info(f)$size, 1000)
})

test_that("plot says so when a requested panel has no component", {
  d <- pf_sim()
  p <- pf_fit(d)
  expect_error(plot(p, "forest"), "None of the requested panels")
})

test_that("the settings slot is enough to write a methods paragraph", {
  d <- pf_sim()
  p <- cox_profile(d$score, d$time, d$status, n_boot = 25, n_perm = 30,
                   seed = 99, knots = 5, n_groups = 5)
  expect_equal(p$settings$n_boot, 25L)
  expect_equal(p$settings$n_perm, 30L)
  expect_equal(p$settings$seed, 99L)
  expect_equal(p$settings$knots, 5L)
  expect_equal(p$settings$n_groups, 5L)
  expect_equal(length(p$rcs$knots), 5L)
  expect_equal(nrow(p$quartiles$table), 5L)
})
