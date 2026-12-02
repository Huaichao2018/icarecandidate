test_that("NLR is computed from absolute counts, not percentages", {
  x <- data.frame(
    Neutrophil_count = c(4, 5, 6, 7),
    Lymphocytes_count = c(2, 2.5, 3, 3.5),
    Lymphocytespc = c(30, 28, 26, 24),
    check.names = FALSE,
    row.names = paste0("s", 1:4)
  )
  d <- derive_preset(x)
  expect_equal(d[["NLR"]], x$Neutrophil_count / x$Lymphocytes_count)
  expect_false(any(grepl("Lymphocytespc", derive_book(d)$vars)))
})

test_that("SII is computed as platelet x neutrophil / lymphocyte", {
  x <- data.frame(
    Platelet_count   = c(200, 250, 300),
    Neutrophil_count = c(4, 5, 6),
    Lymphocyte_count = c(2, 2.5, 3),
    row.names = paste0("s", 1:3)
  )
  d <- derive_preset(x)
  expect_equal(d[["SII"]], x$Platelet_count * x$Neutrophil_count / x$Lymphocyte_count)
})

test_that("explicit mapping overrides automatic matching", {
  x <- data.frame(
    n_abs = c(4, 5, 6),
    l_abs = c(2, 2.5, 3),
    row.names = paste0("s", 1:3)
  )
  d <- derive_preset(x, which = "NLR",
                     mapping = c(Neutrophil = "n_abs", Lymphocyte = "l_abs"))
  expect_equal(d[["NLR"]], x$n_abs / x$l_abs)
})

test_that("unresolvable indices fail loudly with guidance", {
  x <- data.frame(foo = c(1, 2, 3))
  expect_error(derive_preset(x, which = "NLR"), "mapping")
})

test_that("preset ledger records parents and operator", {
  x <- data.frame(
    Neutrophil_count = c(4, 5, 6),
    Lymphocyte_count = c(2, 2.5, 3),
    Platelet_count   = c(200, 250, 300),
    row.names = paste0("s", 1:3)
  )
  d <- derive_preset(x)
  b <- derive_book(d)
  expect_equal(b$op[b$name == "NLR"], "ratio")
  expect_equal(b$op[b$name == "SII"], "composite_ratio")
  expect_equal(b$arity[b$name == "SII"], 3L)
})
