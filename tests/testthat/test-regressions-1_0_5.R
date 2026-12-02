## Regressions for the 1.0.4 independent audit. Every test below failed (or
## could not even be asked) under 1.0.4.

mk3 <- function(n = 90, seed = 31) {
  set.seed(seed)
  data.frame(
    neu = abs(stats::rnorm(n, 5, 1)) + 0.1,
    lym = abs(stats::rnorm(n, 2, 0.5)) + 0.1,
    plt = abs(stats::rnorm(n, 250, 40)) + 1
  )
}

test_that("A1: the default preset enumerates all divisor roles, independent of column order", {
  x <- mk3()
  p1 <- derive_plan(x, arity = 3L, ops = "advanced")
  p2 <- derive_plan(x[, c("lym", "plt", "neu")], arity = 3L, ops = "advanced")
  ## The readable expression lists the two factors in input order, so its
  ## string changes with column order; the *set of divisor roles* must not.
  den <- function(p) sort(unique(sub(".* / ", "",
                                    p$expr[p$op == "composite_ratio"])))
  expect_setequal(den(p1), den(p2))
  expect_equal(den(p1), c("lym", "neu", "plt"))
  expect_equal(attr(p1, "design")$n_role_assignments,
               attr(p2, "design")$n_role_assignments)
  expect_true(attr(p1, "design")$n_role_assignments > 0L)

  ## the same signal is reachable whichever way the columns happen to arrive
  set.seed(77)
  n <- 160
  A <- stats::rlnorm(n, 1, 0.4)
  B <- stats::rlnorm(n, 0.5, 0.3)
  C <- stats::rlnorm(n, 0, 0.3)
  y <- as.integer(A * C / B > stats::median(A * C / B))
  d1 <- derive_candidates(data.frame(A = A, B = B, C = C), arity = 3L,
                          ops = "basic", verbose = FALSE)
  d2 <- derive_candidates(data.frame(A = A, C = C, B = B), arity = 3L,
                           ops = "basic", verbose = FALSE)
  expect_equal(max(rank_derived(d1, y)$auc, na.rm = TRUE),
               max(rank_derived(d2, y)$auc, na.rm = TRUE), tolerance = 1e-12)
})

test_that("A2: scale_free candidates have the same AUC under a pure unit change", {
  set.seed(81)
  n <- 120
  x <- data.frame(a = stats::rlnorm(n, 1, 0.4), b = stats::rlnorm(n, 0.5, 0.4))
  y <- stats::rbinom(n, 1, 0.5)
  x2 <- x
  x2$b <- x2$b * 1000          # same biology, different units
  d1 <- derive_candidates(x, ops = "scale_free", verbose = FALSE)
  d2 <- derive_candidates(x2, ops = "scale_free", verbose = FALSE)
  a1 <- rank_derived(d1, y)$auc
  a2 <- rank_derived(d2, y)$auc
  expect_equal(max(a1, na.rm = TRUE), max(a2, na.rm = TRUE), tolerance = 1e-12)
  expect_true(all(derive_ops()$scale_invariant[
    derive_ops()$name %in% c("ratio", "product", "composite_ratio")]))
  expect_false(derive_ops()$scale_invariant[derive_ops()$name == "sum"])
  ## power is no longer in the default screen
  expect_equal(derive_ops()$tier[derive_ops()$name == "power"], "extra")
})

test_that("A3: a term describes the rescaled column, not the raw expression", {
  x <- mk3(n = 40)
  for (tr in c("signed_log", "signed_sqrt", "plain_log", "plain_sqrt")) {
    p <- derive_plan(x, arity = 2L, ops = "ratio", transforms = tr)
    hit <- p[p$op == "ratio", ][1L, ]
    expect_equal(hit$transform, tr)
    expect_false(identical(hit$term, sprintf("I(%s)", hit$expr)))
    d <- derive_candidates(x, arity = 2L, ops = "ratio", transforms = tr,
                           verbose = FALSE)
    got <- eval(parse(text = hit$term), envir = as.list(x))
    col <- as.numeric(d[[hit$name]])
    expect_equal(got[is.finite(got) & is.finite(col)],
                 col[is.finite(got) & is.finite(col)], tolerance = 1e-10,
                 info = tr)
  }
  ## the deprecated aliases still work, but the ledger says what they really are
  d <- derive_candidates(x, ops = "ratio", transforms = "log", verbose = FALSE)
  expect_equal(unique(derive_book(d)$transform), "signed_log")
})

test_that("A10: terms parse for column names containing spaces", {
  x <- data.frame(
    "Lymphocyte count" = c(2, 3, 4, 5),
    "Neutrophil count" = c(5, 6, 7, 8),
    check.names = FALSE
  )
  p <- derive_plan(x, arity = 2L, ops = "ratio")
  expect_true(all(grepl("`", p$term)))
  v <- eval(parse(text = p$term[p$op == "ratio"][1L]), envir = as.list(x))
  expect_equal(v, x[["Lymphocyte count"]] / x[["Neutrophil count"]])
})

test_that("A7: near-zero denominators are guarded, and apply_derived agrees", {
  set.seed(91)
  n <- 100
  x <- data.frame(a = stats::rlnorm(n, 1, 0.3), b = stats::rlnorm(n, 0, 0.3))
  x$b[1:10] <- 1e-14
  d <- derive_candidates(x, ops = "ratio", verbose = FALSE)
  s <- as.numeric(d[[1L]])
  expect_false(any(abs(s[is.finite(s)]) > 1e8))
  expect_true(sum(is.na(s)) >= 10L)
  expect_equal(is.na(s), is.na(as.numeric(apply_derived(x, d)[[1L]])))
  ## a purely closed form is still available on request
  d2 <- derive_candidates(x, ops = "ratio", guard = Inf, verbose = FALSE)
  expect_true(any(abs(as.numeric(d2[[1L]])) > 1e8, na.rm = TRUE))
})

test_that("A8: percentage-only columns are refused, not silently divided", {
  x <- data.frame(Neutrophil_pct = c(60, 62, 58),
                  Lymphocyte_pct = c(30, 28, 32))
  expect_error(derive_preset(x, which = "NLR"), "percentage")
  m <- icarecandidate:::.resolve_mapping(c("NEU_pct", "LYM_pct", "PLT"))
  expect_true("Platelet" %in% names(m))
  expect_true(all(c("Neutrophil", "Lymphocyte") %in% attr(m, "pct_only")))
  ## explicit mapping still wins
  d <- derive_preset(x, which = "NLR",
                      mapping = c(Neutrophil = "Neutrophil_pct",
                                  Lymphocyte = "Lymphocyte_pct"))
  expect_equal(d[["NLR"]], x$Neutrophil_pct / x$Lymphocyte_pct)
})

test_that("A5: select_derived keeps the ledger in column order", {
  for (s in 1:12) {
    set.seed(300 + s)
    x <- mk3(n = 60, seed = 300 + s)
    y <- stats::rbinom(nrow(x), 1, 0.5)
    d <- derive_candidates(x, ops = c("ratio", "product", "sum"),
                           verbose = FALSE)
    out <- select_derived(d, y, top_n = 5L, min_auc = 0)
    expect_identical(names(out), derive_book(out)$name)
  }
})

test_that("A9: rank_derived reports coverage per arm", {
  set.seed(101)
  n <- 200
  x <- data.frame(z1 = stats::rnorm(n))
  x$z2 <- stats::rnorm(n)
  x$z2[1:100] <- NA_real_       # missing in the first (case) arm
  y <- c(rep(1L, 100), rep(0L, 100))
  d <- derive_candidates(x, ops = "ratio", verbose = FALSE)
  r <- rank_derived(d, y)
  expect_true(all(c("coverage_case", "coverage_control", "coverage_low")
                   %in% names(r)))
  hit <- r[r$name == names(d)[1L], ]
  expect_true(hit$coverage_low)
  expect_true(hit$coverage_case < 0.9)
  expect_true(hit$coverage_control > 0.9)
})

test_that("A4: a global permutation p-value is available and priced the search", {
  set.seed(202)
  n <- 80
  x <- data.frame(a = stats::rnorm(n), b = stats::rnorm(n),
                  c = stats::rnorm(n))
  y <- stats::rbinom(n, 1, 0.5)
  d <- derive_candidates(x, ops = "scale_free", verbose = FALSE)
  p <- perm_test_derived(d, y, n_perm = 49L, seed = 7L)
  expect_s3_class(p, "icare_perm")
  expect_true(p$p.value >= 1 / (p$n_perm + 1) && p$p.value <= 1)
  expect_true(p$statistic >= 0.5)
  expect_equal(length(p$null), 49L)
  expect_true(all(is.finite(p$null)))
  expect_true(nchar(attr(rank_derived(d, y), "ci_scope")) > 20L)
})
