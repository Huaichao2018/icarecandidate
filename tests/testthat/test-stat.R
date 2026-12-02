test_that("create_stat stores raw data and metadata", {
  x <- data.frame(
    a = c(1, 2, 3, 4),
    b = c(2, 5, 1, 8),
    row.names = paste0("s", 1:4)
  )
  inf <- data.frame(grp = c(0, 0, 1, 1), row.names = paste0("s", 1:4))
  s <- create_stat(x, info.data = inf, group_col = "grp")
  expect_s4_class(s, "IcareStat")
  expect_equal(dim(s@raw.data), c(4L, 2L))
  expect_equal(s@group_col, "grp")
  expect_named(s@variable.types,
               c("numeric_vars", "categorical_vars", "vars_to_encode"))
  expect_setequal(s@variable.types$numeric_vars, c("a", "b"))
})

test_that("column names are normalised", {
  x <- data.frame(
    `White blood cell count` = c(1, 2, 3),
    `Age (years)` = c(40, 50, 60),
    check.names = FALSE,
    row.names = paste0("s", 1:3)
  )
  s <- create_stat(x)
  expect_setequal(names(s@raw.data),
                  c("White_blood_cell_count", "Age_years"))
})

test_that("empty row names are rejected", {
  x <- data.frame(a = 1:3, b = 4:6)
  rownames(x)[2] <- ""
  expect_error(create_stat(x), "row names")
})

test_that("mismatched metadata row names are rejected", {
  x <- data.frame(a = 1:3, b = 4:6, row.names = c("x", "y", "z"))
  inf <- data.frame(grp = c(0, 1, 0), row.names = c("p", "q", "r"))
  expect_error(create_stat(x, info.data = inf), "must match")
})

test_that("group_col can be lifted out of raw.data", {
  x <- data.frame(
    a = 1:4, b = 5:8, grp = c(0, 1, 0, 1),
    row.names = paste0("s", 1:4)
  )
  s <- create_stat(x, group_col = "grp")
  expect_true("grp" %in% names(s@info.data))
  expect_false("grp" %in% s@variable.types$numeric_vars)
})

test_that("categorical columns are flagged for encoding", {
  x <- data.frame(
    a = 1:4,
    stage = factor(c("I", "II", "I", "III")),
    row.names = paste0("s", 1:4)
  )
  s <- create_stat(x)
  expect_setequal(s@variable.types$categorical_vars, "stage")
  expect_equal(s@variable.types$vars_to_encode, "stage")
})
