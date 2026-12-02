## Planning a search, and applying a candidate to samples that were not in it.

mk3 <- function(n = 90, seed = 31) {
  set.seed(seed)
  data.frame(
    neu = abs(stats::rnorm(n, 5, 1)) + 0.1,
    lym = abs(stats::rnorm(n, 2, 0.5)) + 0.1,
    plt = abs(stats::rnorm(n, 250, 40)) + 1
  )
}

test_that("derive_plan lists exactly what derive_candidates produces", {
  x <- mk3()
  for (ar in c(2L, 3L)) {
    for (op in c("basic", "advanced", "all")) {
      plan <- derive_plan(x, arity = ar, ops = op)
      got  <- derive_candidates(x, arity = ar, ops = op, dedupe = FALSE,
                                verbose = FALSE)
      ## every column that survives the derivation is in the plan, and the
      ## plan's count is the derivation's count before anything is dropped for
      ## being undefined or redundant
      expect_true(all(names(got) %in% plan$name))
      expect_gte(nrow(plan), ncol(got))
    }
  }
})

test_that("the plan needs no arithmetic to be produced", {
  x <- mk3(n = 60)
  plan <- derive_plan(x, arity = 2L, ops = "advanced")
  d <- attr(plan, "design")
  expect_equal(nrow(plan), d$n_candidates)
  expect_equal(d$n_indicators, 3L)
  expect_equal(d$n_combinations, 3L)
  expect_true(d$n_operators > 0L)
  expect_gt(d$bytes, 0)

  ## the plan answers "is this composite in the search space" directly
  expect_true("neu / lym" %in% plan$expr)
  expect_true("I(neu / lym)" %in% plan$term)
})

test_that("every planned term parses and evaluates row for row", {
  x <- mk3(n = 40)
  for (ar in c(2L, 3L)) {
    plan <- derive_plan(x, arity = ar, ops = "all")
    env <- as.list(x)
    for (i in seq_len(nrow(plan))) {
      v <- eval(parse(text = plan$term[i]), envir = env)
      expect_length(v, nrow(x))
      expect_true(is.numeric(v))
    }
  }
})

test_that("every combination is expanded, including a near-duplicate pair", {
  set.seed(32)
  x <- mk3()
  x$dup <- x$neu * 1.0001          # a restatement of `neu`, to the last place
  a <- derive_plan(x, arity = 2L, ops = "product")
  expect_equal(nrow(a), choose(ncol(x), 2L))
  expect_true("neu + dup" %in% a$parents)
})

test_that("apply_derived reproduces the derived column exactly", {
  x <- mk3()
  d <- derive_candidates(x, arity = 2L, ops = "advanced", verbose = FALSE)
  s <- apply_derived(x, d)
  expect_identical(names(s), names(d))
  for (nm in names(d)) {
    expect_equal(as.numeric(s[[nm]]), as.numeric(d[[nm]]),
                 tolerance = 1e-12, info = nm)
  }
})

test_that("apply_derived adds nothing that was not there", {
  x <- mk3()
  d <- derive_candidates(x, arity = 2L, ops = "advanced", verbose = FALSE)
  book <- derive_book(d)
  ## look the columns up by what they compute rather than by their names
  a <- book$name[book$expr == "neu / lym"]
  b <- book$name[book$expr == "neu x plt"]
  expect_length(a, 1L)
  expect_length(b, 1L)

  ## a single new patient, whose composites are computed from their own values
  one <- data.frame(neu = 9.8, lym = 0.7, plt = 410)
  got <- apply_derived(one, d, c(a, b))
  expect_equal(nrow(got), 1L)
  expect_equal(got[[a]], 9.8 / 0.7, tolerance = 1e-12)
  expect_equal(got[[b]], 9.8 * 410, tolerance = 1e-12)

  ## and the same value appears when that patient is one row of a batch: no
  ## cohort statistic enters the computation, which is the whole claim
  batch <- rbind(x, one)
  got2 <- apply_derived(batch, d, c(a, b))
  expect_equal(unname(got2[[a]][nrow(batch)]), unname(got[[a]]),
               tolerance = 1e-12)
  expect_equal(unname(got2[[b]][nrow(batch)]), unname(got[[b]]),
               tolerance = 1e-12)
  ## and it is independent of which other rows were present
  shuffled <- batch[c(nrow(batch), 1:(nrow(batch) - 1L)), ]
  got3 <- apply_derived(shuffled, d, a)
  expect_equal(unname(got3[[a]][1]), unname(got[[a]]), tolerance = 1e-12)
})

test_that("apply_derived refuses a patient with a missing parent", {
  x <- mk3()
  d <- derive_candidates(x, arity = 2L, ops = "advanced", verbose = FALSE)
  expect_error(apply_derived(data.frame(neu = 5), d, "neu_div_lym"),
               "missing the parent indicator")
  expect_error(apply_derived(x, d, "no_such_candidate"),
               "No derived indicator named")
})

test_that("apply_derived returns NA exactly where the derivation did", {
  x <- mk3()
  x$lym[1:3] <- 0            # a zero divisor is undefined, not infinite
  d <- derive_candidates(x, arity = 2L, ops = "ratio", verbose = FALSE)
  s <- apply_derived(x, d)
  expect_true(all(is.na(s$neu_div_lym[1:3])))
  expect_equal(is.na(s$neu_div_lym), is.na(d$neu_div_lym))
})

test_that("apply_derived carries the ledger of what it computed", {
  x <- mk3()
  d <- derive_candidates(x, arity = 3L, ops = "basic", verbose = FALSE)
  s <- apply_derived(x, d, names(d)[1:2])
  led <- attr(s, "ledger")
  expect_length(led, 2L)
  expect_identical(vapply(led, function(z) z$name, character(1)), names(s))
  expect_true(all(vapply(led, function(z) z$arity, integer(1)) == 3L))
})
