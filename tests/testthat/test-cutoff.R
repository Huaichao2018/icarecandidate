set.seed(83)
n <- 200L
neu <- rlnorm(n, log(4.5), 0.4)
lym <- rlnorm(n, log(1.5), 0.4)
plt <- rlnorm(n, log(200), 0.3)
nlr <- neu / lym
plr <- plt / lym

y <- as.integer(log(nlr) > quantile(log(nlr), 0.5))
xd <- data.frame(neu = neu, lym = lym, plt = plt)

lp <- 0.9 * log(nlr) + 0.5 * log(plr)
lp <- lp - mean(lp)
time <- rexp(n, rate = 0.1 * exp(lp))
censor <- rexp(n, rate = 0.04)
status <- as.integer(time <= censor)
time <- pmin(time, censor)

d <- derive_candidates(xd, ops = "core", verbose = FALSE)

test_that("Youden cut point recovers a sensible threshold", {
  ct <- cutoff_diagnosis(d, y, candidates = "neu_div_lym")
  expect_equal(nrow(ct), 1L)
  expect_true(is.finite(ct$cutoff))
  ## a real signal should give an AUC well above chance and groups that are
  ## both populated
  expect_gt(ct$auc, 0.7)
  expect_gt(ct$n_high, 10)
  expect_gt(ct$n_low, 10)
  expect_equal(ct$n_high + ct$n_low, n)
})

test_that("the diagnostic cut point carries a selection-corrected p-value", {
  ct <- cutoff_diagnosis(d, y, candidates = "neu_div_lym", n_perm = 99L,
                         seed = 3L)
  expect_true(all(c("p.value", "p.perm") %in% names(ct)))
  expect_true(is.finite(ct$p.perm))
  expect_gte(ct$p.perm, 1 / (1 + 99))
  expect_lte(ct$p.perm, 1)
  ## a real signal survives the correction
  expect_lt(ct$p.perm, 0.2)
})

test_that("n_perm = 0 leaves the diagnostic correction empty", {
  ct <- cutoff_diagnosis(d, y, candidates = "neu_div_lym", n_perm = 0L)
  expect_true(is.na(ct$p.perm))
  expect_true(is.finite(ct$p.value))
})

test_that("the uncorrected diagnostic p is the one that over-rejects", {
  ## regression: the Fisher p was computed at the cut point that maximised
  ## the Youden index, without allowing for the search. On this null sample it
  ## is significant at 1% while the permuted value is 0.19.
  set.seed(7018)
  s <- stats::rnorm(160)
  z <- stats::rbinom(160, 1, 0.5)
  ct <- cutoff_diagnosis(s, z, n_perm = 199L, seed = 1L)
  expect_lt(ct$p.value, 0.01)
  expect_gt(ct$p.perm, 0.05)
})

test_that("a diagnostic cut point works when the indicator runs low in cases", {
  ## regression: thresholds were taken from the raw scale and then compared
  ## against the negated score, so an indicator whose cases sit on the low
  ## side returned an all-NA row instead of a cut point
  low <- data.frame(inverted = -nlr)
  ct <- cutoff_diagnosis(low, y)
  expect_true(is.finite(ct$cutoff))
  expect_equal(ct$direction, "low")
  expect_gt(ct$sensitivity, 0.5)
  expect_gt(ct$specificity, 0.5)
  expect_equal(ct$n_high + ct$n_low, n)
  ## the rule is "below the cut point", and it actually splits the sample
  flag <- -nlr < ct$cutoff
  expect_equal(sum(flag), ct$n_high)
  expect_gt(sum(flag), 0)
  expect_lt(sum(flag), n)
})

test_that("apply_cutoff produces two non-empty groups", {
  ct <- cutoff_diagnosis(d, y, candidates = "neu_div_lym")
  f <- apply_cutoff(d, ct)
  expect_equal(nrow(f), n)
  expect_equal(sort(unique(f[[1]])), c(0L, 1L))
})

test_that("cutoff and direction agree on the original scale", {
  ## regression: the survival rule used to report a negated cut point for
  ## indicators whose risk sits on the low side, which sent apply_cutoff
  ## looking below a negative threshold for an all-positive indicator and
  ## produced an empty high-risk group
  ct <- cutoff_survival(d, time, status,
                        candidates = c("neu_div_lym", "lym_div_plt"),
                        n_perm = 20L, seed = 1L)
  for (i in seq_len(nrow(ct))) {
    s <- d[[ct$name[i]]]
    expect_true(ct$cutoff[i] >= min(s, na.rm = TRUE) &&
                ct$cutoff[i] <= max(s, na.rm = TRUE))
    flag <- if (ct$direction[i] == "low") s < ct$cutoff[i] else s > ct$cutoff[i]
    expect_gt(sum(flag, na.rm = TRUE), 0)
    expect_lt(sum(flag, na.rm = TRUE), n)
  }
})

test_that("the permutation p-value is below 1 for a strong signal", {
  ## regression: the permutation used to shuffle the score along with time
  ## and status, so the pairing was preserved and p.perm came back as 1
  ct <- cutoff_survival(d, time, status, candidates = "neu_div_lym",
                        n_perm = 40L, seed = 2L)
  expect_true(is.finite(ct$p.perm))
  expect_lt(ct$p.perm, 0.5)
  expect_gte(ct$p.perm, 1 / (1 + 40))
})

test_that("n_perm = 0 skips the correction", {
  ct <- cutoff_survival(d, time, status, candidates = "neu_div_lym",
                        n_perm = 0L)
  expect_true(is.na(ct$p.perm))
  expect_true(is.finite(ct$p.value))
})

test_that("min_group_frac is respected", {
  ct <- cutoff_survival(d, time, status, candidates = "neu_div_lym",
                        min_group_frac = 0.25, n_perm = 0L)
  expect_gte(ct$n_high, 0.25 * n - 1)
  expect_gte(ct$n_low, 0.25 * n - 1)
})

test_that("combine_score builds an ordered score", {
  ct <- cutoff_survival(d, time, status,
                        candidates = c("neu_div_lym", "lym_div_plt"),
                        n_perm = 0L)
  sc <- combine_score(d, ct)
  expect_equal(nrow(sc), n)
  expect_true(all(sc$score %in% 0:2))
  ## with two independent-ish components all three levels should appear
  expect_equal(length(unique(sc$score)), 3L)
})

test_that("combine_score carries a ledger naming its parts", {
  ct <- cutoff_survival(d, time, status, candidates = c("neu_div_lym",
                                                        "lym_div_plt"),
                        n_perm = 0L)
  sc <- combine_score(d, ct)
  bk <- derive_book(sc)
  expect_equal(nrow(bk), 1L)
  expect_true(grepl("neu_div_lym", bk$expr, fixed = TRUE))
})

test_that("a combined score can be screened like any other indicator", {
  ct <- cutoff_survival(d, time, status, candidates = c("neu_div_lym",
                                                        "lym_div_plt"),
                        n_perm = 0L)
  sc <- combine_score(d, ct)
  r <- cox_derived(sc, time, status, progress = FALSE)
  expect_equal(nrow(r), 1L)
  expect_true(is.finite(r$p.value[1]))
  expect_gt(r$c_index[1], 0.5)
})

test_that("group_survival reports per-group counts and a log-rank test", {
  sc <- combine_score(d, cutoff_survival(d, time, status,
                                         candidates = "neu_div_lym",
                                         n_perm = 0L))
  gs <- group_survival(time, status, sc$score)
  expect_equal(nrow(gs$groups), 2L)
  expect_equal(sum(gs$groups$n), n)
  expect_true(is.finite(gs$logrank$p.value))
})

test_that("cox_table returns one row per candidate with both models", {
  covs <- data.frame(age = rnorm(n, 55, 10))
  tb <- cox_table(d, time, status, covs,
                  candidates = c("neu_div_lym", "lym_div_plt"))
  ## two candidate rows plus one row for the age covariate, covariates first
  expect_equal(nrow(tb), 3L)
  expect_identical(tb$name, c("age", "neu_div_lym", "lym_div_plt"))
  expect_true(all(c("hr_uni", "p_uni", "hr_multi", "p_multi") %in% names(tb)))
  expect_true(all(is.finite(tb$hr_uni)))
  expect_true(all(is.finite(tb$hr_multi)))
})

test_that("cox_table keeps rows whose fit fails rather than dropping them", {
  ## a constant column cannot be fitted; it must still appear in the table
  z <- data.frame(good = log(nlr), flat = rep(1, n))
  tb <- cox_table(z, time, status)
  expect_equal(nrow(tb), 2L)
  expect_true(is.na(tb$hr_uni[tb$name == "flat"]))
})

test_that("report_candidates trims and formats a summary", {
  r <- cox_derived(d, time, status, progress = FALSE)
  rp <- report_candidates(r, top_n = 5L)
  expect_lte(nrow(rp), 5L)
  expect_true("ci" %in% names(rp))
  expect_true(all(grepl("-", rp$ci)))
})

test_that("report_candidates merges cut points when supplied", {
  r <- cox_derived(d, time, status, progress = FALSE)
  ct <- cutoff_survival(d, time, status, candidates = "neu_div_lym",
                        n_perm = 0L)
  rp <- report_candidates(r, cut = ct, top_n = 10L)
  expect_true("cutoff" %in% names(rp))
  hit <- rp$name == "neu_div_lym"
  expect_true(is.finite(rp$cutoff[hit]))
})

test_that("a misspelled candidate is answered briefly and with a suggestion", {
  ## listing every available name turned a typo into an error message of a
  ## couple of thousand characters, which buries the one line that matters
  msg <- tryCatch(cutoff_diagnosis(d, y, candidates = "neu_div_lym_typo",
                                   n_perm = 0L),
                  error = function(e) conditionMessage(e))
  expect_lt(nchar(msg), 400L)
  expect_match(msg, "Did you mean")
  expect_match(msg, "candidates available")
})

test_that("the exhaustive cut-point grid is never worse than a thinned one", {
  ## regression: the survival search defaulted to 40 evenly spaced thresholds
  ## while the diagnostic one used 100. Thinning can step over the maximum,
  ## which is the one thing a maximally selected statistic must not do, so the
  ## default is now the exhaustive grid on both sides.
  expect_identical(formals(cutoff_survival)$n_cut, Inf)
  expect_identical(formals(cutoff_diagnosis)$n_cut, Inf)
  expect_identical(formals(cutoff_stability)$n_cut, Inf)

  a40 <- cutoff_survival(d, time, status, candidates = "neu_div_lym",
                         n_cut = 40L, n_perm = 0L)
  all_t <- cutoff_survival(d, time, status, candidates = "neu_div_lym",
                           n_perm = 0L)
  thin <- cutoff_survival(d, time, status, candidates = "neu_div_lym",
                          n_cut = 100L, n_perm = 0L)

  ## the default *is* the exhaustive search, and every finite grid is a
  ## restriction of it, so its statistic cannot be larger -- i.e. its
  ## p-value cannot be smaller
  explicit <- cutoff_survival(d, time, status, candidates = "neu_div_lym",
                              n_cut = Inf, n_perm = 0L)
  expect_equal(all_t$cutoff, explicit$cutoff)
  expect_lte(all_t$p.value, a40$p.value + 1e-12)
  expect_lte(all_t$p.value, thin$p.value + 1e-12)
  expect_true(all_t$cutoff >= min(d$neu_div_lym))
  expect_true(all_t$cutoff <= max(d$neu_div_lym))
  expect_gt(all_t$n_high, 3)

  ## a non-positive grid size is a usage error, not a base-R error from seq()
  expect_error(cutoff_survival(d, time, status, candidates = "neu_div_lym",
                               n_cut = 0L, n_perm = 0L), "n_cut")
  expect_error(cutoff_survival(d, time, status, candidates = "neu_div_lym",
                               n_cut = -5L, n_perm = 0L), "single positive")
})
