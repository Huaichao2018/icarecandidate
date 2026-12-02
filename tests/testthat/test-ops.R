test_that("the tiers are cumulative and cover the catalogue", {
  tab <- derive_ops()
  b <- derive_ops(tier = "basic")
  a <- derive_ops(tier = "advanced")
  x <- derive_ops(tier = "extra")
  p <- derive_ops(tier = "plus")

  expect_setequal(c(b$name, a$name, x$name, p$name), tab$name)
  ## the four tiers partition the catalogue
  expect_equal(nrow(tab), nrow(unique(rbind(b, a, x, p))))

  ## `ops = "basic"` selects the basic tier, `ops = "advanced"` selects
  ## basic + advanced, and that union is exactly what `core = TRUE` returns
  got_b <- vapply(icarecandidate:::.resolve_ops("basic", 2L),
                  function(o) o$name, character(1))
  got_a <- vapply(icarecandidate:::.resolve_ops("advanced", 2L),
                  function(o) o$name, character(1))
  expect_setequal(got_b, derive_ops(arity = 2L, tier = "basic")$name)
  expect_setequal(got_a, derive_ops(arity = 2L, core = TRUE)$name)
  expect_true(all(derive_ops(core = TRUE)$core))
  expect_true(all(!x$core))
  expect_true(all(!p$core))
  ## `plus` is a superset of `advanced`, which is what makes it opt-in
  expect_true(all(a$name %in% derive_ops(tier = c("advanced", "plus"))$name))
})

test_that("the plus tier is the second-order one", {
  p <- derive_ops(tier = "plus")
  expect_setequal(p$name, c("square_difference", "square_over",
                            "square_product", "square_over_product",
                            "square_over_pair", "square_product_over",
                            "product_diff", "quadratic_burden"))
  expect_true(all(p$arity %in% c(2L, 3L)))
  ## and none of them leaks into the default screen
  expect_length(intersect(p$name, derive_ops(tier = c("basic", "advanced"))$name),
                0L)
})

test_that("no second-order form is a rescaling of anything in the default screen", {
  ## A plus operator earns its place only if the ranking it produces is a new
  ## one. If any of them merely re-ordered samples the way a sum, a ratio or a
  ## product already does, it would add a candidate to the multiplicity burden
  ## without adding a candidate to the search.
  set.seed(4)
  n <- 300
  x <- data.frame(
    a  = abs(stats::rnorm(n, 4, 1.5)) + 0.5,
    b  = abs(stats::rnorm(n, 3, 1.2)) + 0.5,
    cc = abs(stats::rnorm(n, 2, 1)) + 0.5
  )
  plus_names <- derive_ops(tier = "plus")$name
  for (ar in c(2L, 3L)) {
    adv <- derive_candidates(x, arity = ar, ops = "advanced", dedupe = FALSE,
                             verbose = FALSE)
    pl <- derive_candidates(x, arity = ar, ops = "plus", dedupe = FALSE,
                            verbose = FALSE)
    book <- derive_book(pl)
    keep <- book$op %in% plus_names
    pl <- pl[, keep, drop = FALSE]
    book <- book[keep, , drop = FALSE]
    expect_true(ncol(pl) > 0L)

    first_order <- vapply(adv, icarecandidate:::.rank_key, character(1))
    second_order <- vapply(pl, icarecandidate:::.rank_key, character(1))
    dup <- book$expr[second_order %in% first_order]
    expect_length(dup, 0L)
  }
})

test_that("no operator is fitted: every one is a closed form", {
  ## The whole catalogue has to be computable from a single sample's own
  ## values, with nothing estimated from the cohort. A `fit` or `fit_note`
  ## field, or an `fn` that wants an argument beyond its parents, would break
  ## that invariant.
  for (op in icarecandidate:::.op_catalogue()) {
    expect_null(op$fit, label = op$name)
    expect_null(op$fit_note, label = op$name)
    expect_equal(length(formals(op$fn)), op$arity, label = op$name)
  }
})

test_that("every operator declares a known symmetry class", {
  for (op in icarecandidate:::.op_env$ops) {
    expect_true(op$sym %in% c("sym", "anti", "slot", "full"),
                label = op$name)
    expect_true(op$slot %in% seq_len(op$arity), label = op$name)
  }
})

test_that("slot operators enumerate exactly one assignment per variable", {
  for (op in icarecandidate:::.op_env$ops) {
    pm <- icarecandidate:::.op_perms(op$arity, op$sym, op$slot)
    if (identical(op$sym, "slot")) {
      expect_length(pm, op$arity)
      ## each variable occupies the distinguished slot exactly once
      expect_setequal(vapply(pm, function(z) z[op$slot], integer(1)),
                      seq_len(op$arity))
    }
    expect_true(all(lengths(pm) == op$arity))
  }
})

test_that("ordered overrides the declared symmetry with every permutation", {
  for (op in icarecandidate:::.op_env$ops) {
    pm <- icarecandidate:::.op_perms(op$arity, op$sym, op$slot, ordered = TRUE)
    expect_length(pm, factorial(op$arity))
  }
})

test_that("operator catalogue has the expected shape", {
  ops <- derive_ops()
  expect_true(is.data.frame(ops))
  expect_named(ops, c("name", "arity", "label", "family", "core",
                      "tier", "scale_invariant", "description"))
  expect_true(all(ops$arity %in% c(2L, 3L)))
})

test_that("arity filtering narrows the catalogue", {
  b <- derive_ops(arity = 2L)
  t <- derive_ops(arity = 3L)
  expect_true(all(b$arity == 2L))
  expect_true(all(t$arity == 3L))
  expect_equal(nrow(b) + nrow(t), nrow(derive_ops()))
  expect_gt(nrow(b), 0L)
  expect_gt(nrow(t), 0L)
})

test_that("each operator carries a description", {
  ops <- derive_ops()
  expect_true(all(nzchar(ops$description)))
  expect_false(any(duplicated(ops$name)))
})

test_that("catalogue covers the families the package advertises", {
  b <- derive_ops(arity = 2L)$name
  expect_true(all(c("ratio", "inverse_ratio", "symmetric_ratio", "product",
                    "sum", "difference", "proportion", "harmonic_mean",
                    "geometric_mean", "log_ratio", "abs_difference",
                    "euclidean", "angular_diff", "pmax_pair",
                    "power") %in% b))
  t <- derive_ops(arity = 3L)$name
  expect_true(all(c("composite_ratio", "pair_over_third",
                    "triple_proportion", "triple_sum",
                    "triple_product", "single_over_pair",
                    "triple_harmonic", "diff_over_third",
                    "pmax_triple") %in% t))
})

test_that("every family outside the plus tier nominates exactly one core operator", {
  for (a in c(2L, 3L)) {
    tab <- derive_ops(arity = a)
    cnt <- tapply(tab$core, tab$family, function(z) sum(z))
    ## no family may hold two cores ...
    expect_true(all(cnt <= 1L))
    ## ... and every family in the default screen holds one, so the plus
    ## families are exactly the ones without
    plus_fam <- unique(tab$family[tab$tier == "plus"])
    ## 1.0.5: `power` (family "exponential") moved out of the default screen
    ## because A ^ B is not even monotone-equivalent under a unit change, so
    ## that family deliberately has no core representative.
    expect_setequal(names(cnt)[cnt == 1L],
                    setdiff(unique(tab$family),
                           c(plus_fam, "exponential")))
  }
})

test_that("operator and family names do not collide", {
  tab <- derive_ops()
  expect_equal(length(intersect(tab$name, tab$family)), 0L)
})

test_that("core selection is a strict subset of the full catalogue", {
  for (a in c(2L, 3L)) {
    alln <- derive_ops(arity = a)$name
    core <- derive_ops(arity = a, core = TRUE)$name
    expect_true(all(core %in% alln))
    expect_true(length(core) < length(alln))
  }
})

test_that("operators can be selected by family name", {
  got <- icarecandidate:::.resolve_ops("multiplicative", 2L)
  expect_setequal(vapply(got, function(o) o$name, character(1)),
                  c("product", "geometric_mean", "log_product"))
})

test_that("an unknown operator name is reported with the valid choices", {
  expect_error(icarecandidate:::.resolve_ops("nope", 2L), "Unknown operator")
})

test_that("every operator can render its human-readable expression", {
  for (op in icarecandidate:::.op_env$ops) {
    vars <- paste0("v", seq_len(op$arity))
    txt <- do.call(op$expr, as.list(vars))
    expect_true(is.character(txt) && length(txt) == 1L && nzchar(txt),
                label = op$name)
    ## every parent must appear in the rendered expression
    for (v in vars) {
      expect_true(grepl(v, txt, fixed = TRUE),
                  label = paste(op$name, "mentions", v))
    }
  }
})

test_that("operator functions match their expressions in arity", {
  for (op in icarecandidate:::.op_env$ops) {
    expect_equal(length(formals(op$fn)), op$arity, label = op$name)
    expect_equal(length(formals(op$expr)), op$arity, label = op$name)
    ## 1.0.4 removed the `eps` argument from every `valid` predicate; the
    ## arity assertion was never updated and produced 48 test failures in the
    ## released tarball. `valid` now takes exactly the parents, like `fn`.
    expect_equal(length(formals(op$valid)), op$arity, label = op$name)
  }
})

test_that("the operator catalogue is reachable from a cold session", {
  ## The catalogue is built lazily; before the fix derive_preset() read it
  ## unconditionally and failed when it was the first call of the session.
  ops <- icarecandidate:::.op_catalogue()
  expect_true(length(ops) > 0L)
  expect_true(all(vapply(ops, function(o) {
    is.character(o$name) && nzchar(o$name)
  }, logical(1))))
  expect_identical(icarecandidate:::.op_catalogue(), ops)
})
