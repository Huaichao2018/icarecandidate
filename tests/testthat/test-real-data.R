## End-to-end checks on the cohort the package ships.
##
## Every other test file works on simulated data, where the analyst controls
## the missingness, the factor levels and the follow-up. The defect this file
## exists for is the opposite case: a two-level factor whose levels are words
## rather than 0/1, three patients in the top stage, and a marker with a real
## distribution. Those are the conditions under which `as.numeric()` on a
## factor silently returns codes, and under which a table of cut points
## arrives with row names the user never asked for.

data("utuc_plasma", package = "icarecandidate")

utuc_case <- subset(utuc_plasma, cohort == "UTUC")
utuc_case$lar <- utuc_case$LDH / utuc_case$ALB
diag_all <- subset(utuc_plasma, !is.na(PDW))
diag_all$cls <- factor(diag_all$cohort, levels = c("Control", "UTUC"))

test_that("a two-level factor is read as the outcome, not as its codes", {
  ## levels are words, so as.numeric() would give 1 and 2 and the positive
  ## class would become the controls
  expect_equal(icarecandidate:::.as_binary(diag_all$cls),
               as.integer(diag_all$cls == "UTUC"))
  expect_equal(sum(icarecandidate:::.as_binary(diag_all$cls)), 352L)
  ## a factor whose second level is the control flips the coding, which is
  ## the documented convention and the reason the level order matters
  flipped <- factor(diag_all$cohort, levels = c("UTUC", "Control"))
  expect_equal(sum(icarecandidate:::.as_binary(flipped)), 239L)
})

test_that("the diagnostic screen runs on the shipped data", {
  cm <- cutoff_diagnosis(diag_all$PDW, diag_all$cls)
  expect_s3_class(cm, "data.frame")
  expect_equal(nrow(cm), 1L)
  ## the row names are the package's business, not the reader's
  expect_identical(rownames(cm), "1")
  expect_gt(cm$auc, 0.5)
  expect_true(cm$sensitivity > 0 && cm$specificity > 0)
})

test_that("a confusion matrix accounts for every patient", {
  cm <- cutoff_diagnosis(diag_all$PDW, diag_all$cls)
  pred <- apply_cutoff(diag_all$PDW, cm)
  p <- plot_confusion(diag_all$cls, pred)
  expect_s3_class(p, "ggplot")
  d <- p$data
  expect_equal(sum(d$n), nrow(diag_all))
  expect_equal(sort(unique(as.character(d$observed))), c("Control", "UTUC"))
})

test_that("the proportional hazards figure is drawn from real residuals", {
  fit <- cox_rcs(utuc_case$lar, utuc_case$os_months, utuc_case$os_event,
                 knots = 4, label = "LDH / ALB")
  expect_s3_class(fit, "icare_rcs")
  ## the curve is anchored at the reference, so the hazard ratio there is 1
  at_ref <- fit$pred$hr[which.min(abs(fit$pred$score - fit$ref))]
  expect_lt(abs(at_ref - 1), 0.05)
})

test_that("stratifying changes the scale of the ratio, not its direction", {
  stage <- with(utuc_case,
                ifelse(M_cat %in% "M1", "IV",
                       ifelse(N_cat %in% c("N1", "N2") |
                                T_cat %in% c("T3", "T4"), "III", "I-II")))
  st <- cox_strata(utuc_case$lar, utuc_case$os_months, utuc_case$os_event,
                   strata = factor(stage), label = "LDH / ALB")
  expect_true(attr(st, "standardize"))
  expect_equal(nrow(st), 2L)
  ## both estimates point the same way; a sign change would mean the
  ## stratification removed the effect rather than a baseline difference
  expect_true(all(st$hr > 1))
  ## and the per-SD default is what makes them comparable to cox_increment()
  expect_gt(abs(log(st$hr[1L])), abs(log(1)))
})

test_that("the combined survival figure is a grob that ggsave can write", {
  skip_if_not_installed("ggplot2")
  ct <- cutoff_survival(utuc_case$lar, utuc_case$os_months,
                        utuc_case$os_event, n_perm = 0)
  expect_identical(rownames(ct), "1")
  grp <- apply_cutoff(utuc_case$lar, ct)
  g <- plot_km(utuc_case$os_months, utuc_case$os_event, grp,
               risk_table = TRUE, draw = FALSE)
  expect_true(grid::is.grob(g))
  expect_true(is.data.frame(attr(g, "n_at_risk")))
  f <- tempfile(fileext = ".png")
  on.exit(unlink(f), add = TRUE)
  expect_silent(ggplot2::ggsave(f, g, width = 4, height = 3.5, dpi = 72))
  expect_gt(file.size(f), 1000)
})

test_that("the time-dependent AUC is estimable at a real horizon", {
  a <- auc_time(utuc_case$lar, utuc_case$os_months, utuc_case$os_event,
                at = 36, n_boot = 50, seed = 7)
  expect_true(a$auc > 0.5 && a$auc < 1)
  expect_lt(a$ci_low, a$auc)
  expect_gt(a$ci_high, a$auc)
  expect_gt(a$n_case, 0)
  expect_gt(a$n_control, 0)
})

test_that("the default cut-point grid is exhaustive on a cohort this size", {
  ## regression: with a default of 40 this cohort gave 3.820, the exhaustive
  ## search 3.832, and the permutation p-value differed by a factor of two.
  ## The default is now the exhaustive grid itself, so this invariant is
  ## structural: it breaks only if thinning ever becomes the default again.
  dens <- cutoff_survival(utuc_case$lar, utuc_case$os_months,
                          utuc_case$os_event, n_perm = 0)
  all_t <- cutoff_survival(utuc_case$lar, utuc_case$os_months,
                           utuc_case$os_event, n_cut = Inf, n_perm = 0)
  coarse <- cutoff_survival(utuc_case$lar, utuc_case$os_months,
                            utuc_case$os_event, n_cut = 40L, n_perm = 0)
  expect_equal(dens$cutoff, all_t$cutoff)
  expect_lte(all_t$p.value, coarse$p.value + 1e-12)
  ## and the coarse grid really was a different answer, not a rounding difference
  expect_false(isTRUE(all.equal(coarse$cutoff, all_t$cutoff)))
})
