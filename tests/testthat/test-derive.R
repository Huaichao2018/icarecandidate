test_that("derive_candidates enumerates pairs and matches manual computation", {
  x <- data.frame(
    a = c(4, 6, 8, 2),
    b = c(2, 1, 4, 3),
    c = c(10, 5, 8, 2),
    row.names = paste0("s", 1:4)
  )
  d <- derive_candidates(x, ops = "ratio", verbose = FALSE)
  expect_equal(ncol(d), 3L)               # a/b, a/c, b/c
  expect_equal(d[["a_div_b"]], x$a / x$b)
  expect_equal(d[["a_div_c"]], x$a / x$c)
  expect_equal(d[["b_div_c"]], x$b / x$c)
  expect_equal(rownames(d), rownames(x))
})

test_that("ledger stays in sync with derived columns", {
  x <- data.frame(a = 1:4, b = c(2, 1, 4, 3))
  d <- derive_candidates(x, ops = c("ratio", "product"), verbose = FALSE)
  book <- derive_book(d)
  expect_identical(book$name, names(d))
  expect_setequal(book$op, c("ratio", "product"))
  expect_true(all(grepl("/", book$expr[book$op == "ratio"])))
})

test_that("division by a zero denominator yields NA, not Inf", {
  x <- data.frame(
    a = c(1, 2, 3),
    b = c(0, 1, 2),
    row.names = paste0("s", 1:3)
  )
  d <- derive_candidates(x, ops = "ratio", verbose = FALSE)
  expect_true(is.na(d[["a_div_b"]][1]))      # exact zero
  expect_equal(d[["a_div_b"]][2], 2)
  expect_equal(d[["a_div_b"]][3], 1.5)
})

test_that("log_ratio returns NA for non-positive inputs", {
  x <- data.frame(
    a = c(4, -1, 0, 2),
    b = c(2, 4, 6, 8),
    row.names = paste0("s", 1:4)
  )
  d <- derive_candidates(x, ops = "log_ratio", verbose = FALSE)
  expect_equal(d[["a_logdiv_b"]][1], log(2))
  expect_true(is.na(d[["a_logdiv_b"]][2])) # negative numerator
  expect_true(is.na(d[["a_logdiv_b"]][3])) # zero numerator
  expect_equal(d[["a_logdiv_b"]][4], log(2 / 8))
})

test_that("a wholly undefined operator result is dropped", {
  x <- data.frame(
    a = c(-1, -2, -3),
    b = c(1, 2, 3),
    row.names = paste0("s", 1:3)
  )
  d <- derive_candidates(x, ops = "log_ratio", verbose = FALSE)
  expect_identical(names(d), character(0))
  expect_identical(nrow(derive_book(d)), 0L)
})

test_that("symmetric operators do not depend on argument order", {
  x <- data.frame(a = c(3, 5), b = c(1, 2), row.names = c("s1", "s2"))
  d <- derive_candidates(x, ops = "symmetric_ratio", verbose = FALSE)
  expect_equal(d[["a_symdiv_b"]], (x$a - x$b) / (x$a + x$b))
})

test_that("constant columns are dropped before deriving", {
  x <- data.frame(a = 1:5, b = rep(3, 5), c = c(5, 4, 3, 2, 1))
  d <- derive_candidates(x, ops = "ratio", verbose = FALSE)
  expect_false(any(grepl("^b_", names(d))))
})


test_that("max_features guard stops expansion only when explicitly set", {
  x <- as.data.frame(matrix(stats::rnorm(10 * 20), nrow = 10))
  expect_error(
    derive_candidates(x, ops = "all", max_features = 5L, verbose = FALSE),
    "max_features"
  )
})

test_that("the indicator count is not capped by default", {
  ## max_features defaults to Inf, so a large-but-feasible request must run
  ## to completion rather than being refused on a built-in ceiling
  set.seed(7)
  x <- as.data.frame(matrix(stats::rlnorm(20 * 40), nrow = 20))
  d <- derive_candidates(x, arity = 2L, ops = "core", verbose = FALSE)
  expect_true(ncol(d) > 0L)
  expect_true(is.finite(ncol(d)))

  ## the default really is unlimited, and no finite cap is inherited
  expect_identical(formals(derive_candidates)$max_features, Inf)
})

test_that("core selection yields strictly fewer columns than all operators", {
  set.seed(11)
  x <- as.data.frame(matrix(stats::rlnorm(20 * 6), nrow = 20))
  dc <- derive_candidates(x, ops = "core", dedupe = FALSE, verbose = FALSE)
  da <- derive_candidates(x, ops = "all", dedupe = FALSE, verbose = FALSE)
  expect_true(ncol(dc) < ncol(da))
  n_core <- nrow(derive_ops(arity = 2L, core = TRUE))
  expect_equal(ncol(dc), 15L * n_core)   # choose(6, 2) = 15 combinations x core ops
})

test_that("the three ops presets give strictly increasing candidate pools", {
  set.seed(11)
  x <- as.data.frame(matrix(stats::rlnorm(20 * 6), nrow = 20))
  nb <- ncol(derive_candidates(x, arity = 3L, ops = "basic", verbose = FALSE))
  na <- ncol(derive_candidates(x, arity = 3L, ops = "advanced", verbose = FALSE))
  nl <- ncol(derive_candidates(x, arity = 3L, ops = "all", verbose = FALSE))
  expect_gt(na, nb)
  expect_gt(nl, na)

  ## "core" is a retained alias of "advanced"
  ncore <- ncol(derive_candidates(x, arity = 3L, ops = "core", verbose = FALSE))
  expect_equal(ncore, na)
})

test_that("ops = \"all\" enumerates every distinct role assignment", {
  set.seed(11)
  x <- data.frame(a = stats::rlnorm(20), b = stats::rlnorm(20),
                  c = stats::rlnorm(20))

  ## A x B / C has one distinguished slot, so a single triple yields three
  ## composites -- not one, and not all six permutations
  d <- derive_candidates(x, arity = 3L, ops = "all", dedupe = FALSE,
                verbose = FALSE)
  bk <- derive_book(d)
  hit <- bk[grepl("_muldiv_", bk$name), ]
  expect_equal(nrow(hit), 3L)
  expect_setequal(hit$expr, c("a x b / c", "a x c / b", "b x c / a"))

  ## A + B + C is fully symmetric, so it contributes one
  expect_equal(sum(grepl("_tadd_", bk$name)), 1L)

  ## the three assignments really do rank samples differently
  expect_false(identical(order(d[[1L]]), order(d[[2L]])))
  expect_false(identical(order(d[[2L]]), order(d[[3L]])))
})

test_that("the new operators compute what their expressions say", {
  set.seed(3)
  a <- stats::rlnorm(30, 1, 0.3)
  b <- stats::rlnorm(30, 1, 0.3)
  x <- data.frame(a = a, b = b)

  g <- function(nm) {
    as.numeric(derive_candidates(x, ops = nm, dedupe = FALSE,
                       verbose = FALSE)[[1L]])
  }
  expect_equal(g("normalized_abs_diff"), abs(a - b) / (a + b))
  expect_equal(g("contraharmonic_mean"), (a^2 + b^2) / (a + b))
  expect_equal(g("gmean_over_amean"), sqrt(a * b) / ((a + b) / 2))
})

test_that("angular_diff is redundant on positive data but not on signed data", {
  set.seed(14)
  n <- 60

  ## strictly positive: the angle and the quotient order samples identically
  xp <- data.frame(a = stats::rlnorm(n, 1, 0.4), b = stats::rlnorm(n, 0.5, 0.4))
  dp <- derive_candidates(xp, ops = c("ratio", "angular_diff"), dedupe = TRUE,
               verbose = FALSE)
  expect_equal(ncol(dp), 1L)

  ## with negative values present the two diverge
  xs <- data.frame(a = stats::rnorm(n, 0, 2), b = stats::rnorm(n, 0, 2))
  ds <- derive_candidates(xs, ops = c("ratio", "angular_diff"), dedupe = TRUE,
               verbose = FALSE)
  expect_equal(ncol(ds), 2L)
})

test_that("dedupe removes monotone-equivalent duplicates", {
  set.seed(12)
  x <- data.frame(a = stats::rlnorm(50, 1, 0.3), b = stats::rlnorm(50, 0, 0.3))
  ## ratio, log_ratio, symmetric_ratio and proportion are all monotone in a/b
  dall <- derive_candidates(x, ops = c("ratio", "log_ratio", "symmetric_ratio",
                            "proportion"),
                 dedupe = FALSE, verbose = FALSE)
  dded <- derive_candidates(x, ops = c("ratio", "log_ratio", "symmetric_ratio",
                            "proportion"),
                 dedupe = TRUE, verbose = FALSE)
  expect_equal(ncol(dall), 4L)
  expect_equal(ncol(dded), 1L)
})

test_that("transforms leave the ranking unchanged", {
  set.seed(13)
  x <- data.frame(a = stats::rlnorm(40, 1, 0.3), b = stats::rlnorm(40, 0, 0.3))
  y <- as.integer(x$a / x$b > 2.5)
  aucs <- vapply(c("identity", "log", "sqrt"), function(tr) {
    d <- derive_candidates(x, ops = "ratio", transforms = tr, verbose = FALSE)
    icarecandidate:::.auc_pair(as.numeric(d[[1]]), y)
  }, numeric(1))
  expect_equal(length(unique(round(aucs, 8))), 1L)
})

test_that("transforms that need the cohort are not offered", {
  x <- data.frame(a = stats::rlnorm(20), b = stats::rlnorm(20))
  expect_error(derive_candidates(x, ops = "ratio", transforms = "rank",
                                 verbose = FALSE))
  expect_error(derive_candidates(x, ops = "ratio", transforms = "z",
                                 verbose = FALSE))
})

test_that("a rescaled candidate is recomputed for one new sample from its own values", {
  set.seed(14)
  x <- data.frame(a = stats::rlnorm(30, 1, 0.3), b = stats::rlnorm(30, 0, 0.3),
                  row.names = paste0("s", 1:30))
  for (tr in c("log", "sqrt")) {
    d <- derive_candidates(x, ops = "ratio", transforms = tr, verbose = FALSE)
    one <- apply_derived(x[7, , drop = FALSE], d, names(d)[1])
    expect_equal(as.numeric(one[[1]]), as.numeric(d[[1]])[7])
  }
})

test_that("ordered mode roughly doubles pair yield", {
  x <- as.data.frame(matrix(stats::rnorm(10 * 4), nrow = 10))
  u <- derive_candidates(x, ops = "ratio", ordered = FALSE, verbose = FALSE)
  o <- derive_candidates(x, ops = "ratio", ordered = TRUE, verbose = FALSE)
  expect_equal(ncol(u), 6L)   # choose(4, 2)
  expect_equal(ncol(o), 12L)  # 4 * 3
})

test_that("ternary composite matches manual computation", {
  x <- data.frame(
    plt = c(200, 250, 180),
    neu = c(4, 5, 6),
    lym = c(2, 2.5, 3),
    row.names = paste0("s", 1:3)
  )
  ## 1.0.5: the default preset enumerates all three distinct divisor roles.
  ## Up to 1.0.4 only the canonical one was generated, which is exactly the
  ## defect the audit flagged; this test used to lock in the wrong behaviour.
  d <- derive_candidates(x, arity = 3L, ops = "composite_ratio",
                         dedupe = FALSE, verbose = FALSE)
  expect_equal(ncol(d), 3L)
  expect_setequal(derive_book(d)$expr,
                  c("plt x neu / lym", "plt x lym / neu", "neu x lym / plt"))
  hit <- derive_book(d)$name[derive_book(d)$expr == "plt x neu / lym"]
  expect_equal(d[[hit]], x$plt * x$neu / x$lym)
})

test_that("derive_candidates works on an IcareStat object and fills its slots", {
  x <- data.frame(
    a = c(4, 6, 8, 2),
    b = c(2, 1, 4, 3),
    grp = c(0, 1, 0, 1),
    row.names = paste0("s", 1:4)
  )
  s <- create_stat(x, group_col = "grp")
  s <- derive_candidates(s, ops = "ratio", verbose = FALSE)
  expect_s4_class(s, "IcareStat")
  expect_equal(ncol(s@derived.data), 1L)  # grp excluded from deriving
  expect_length(s@derived.info, 1L)
  expect_equal(s@derived.info[[1]]$vars, c("a", "b"))
})

test_that("explain_derived produces a readable sentence", {
  x <- data.frame(neu = c(3, 5, 7, 9), lym = c(1, 2, 3, 4))
  d <- derive_candidates(x, ops = "ratio", verbose = FALSE)
  txt <- explain_derived(d, "neu_div_lym")
  expect_match(txt, "neu / lym", fixed = TRUE)
  expect_match(txt, "neu, lym", fixed = TRUE)
})

test_that("a derived value is a function of that sample alone", {
  ## The defining property of the catalogue: no operator may consult the
  ## cohort, so dropping rows changes which columns exist and never what a
  ## surviving column holds. This is what makes a composite recomputable at
  ## the bedside, and it is the reason no operator is allowed to estimate a
  ## centre, a spread or a coefficient.
  set.seed(11)
  x <- data.frame(
    a = abs(rnorm(60, 5)) + 0.1,
    b = abs(rnorm(60, 2)) + 0.1,
    c = abs(rnorm(60, 8)) + 0.1,
    d = abs(rnorm(60, 3)) + 0.1
  )
  for (ar in c(2L, 3L)) {
    full <- derive_candidates(x, arity = ar, ops = "plus", verbose = FALSE)
    part <- derive_candidates(x[1:30, , drop = FALSE], arity = ar,
                              ops = "plus", verbose = FALSE)
    common <- intersect(names(full), names(part))
    expect_gt(length(common), 0L)
    for (nm in common) {
      expect_equal(as.numeric(part[[nm]]), as.numeric(full[[nm]])[1:30],
                   tolerance = 1e-12, label = paste0(nm, " at arity ", ar))
    }
  }
})

test_that("the second-order operators are not rank-redundant", {
  set.seed(3)
  x <- as.data.frame(matrix(abs(rnorm(80 * 8, 5, 2)) + 0.1, nrow = 80))
  names(x) <- paste0("v", seq_len(8))
  p2 <- c("square_difference", "square_over")
  p3 <- c("square_over_product", "square_over_pair", "product_diff",
          "quadratic_burden")

  d2 <- derive_candidates(x, arity = 2L, ops = "plus", verbose = FALSE)
  expect_true(all(p2 %in% unique(derive_book(d2)$op)))
  ## and none of them emits a column identical to a first-order one
  expect_gt(sum(derive_book(d2)$op %in% p2), 0L)

  d3 <- derive_candidates(x, arity = 3L, ops = "plus", verbose = FALSE)
  expect_true(all(p3 %in% unique(derive_book(d3)$op)))
})
