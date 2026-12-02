## The provenance of `utuc_plasma`.
##
## The shipped data frame is a restatement of a published supplementary table,
## and the package claims that a reader can go from one to the other. These
## tests are what makes that claim checkable rather than asserted: they read
## the workbook from `inst/extdata` and rebuild the frame, column by column.

wb <- system.file("extdata", "PMID37633276_TableS1B.xlsx",
                  package = "icarecandidate")
have_wb <- nzchar(wb) && file.exists(wb) &&
  requireNamespace("readxl", quietly = TRUE)

test_that("the source workbook ships with the package", {
  expect_true(nzchar(wb) && file.exists(wb),
              info = "expected the source workbook in inst/extdata")
})

test_that("utuc_plasma restates Table S1B exactly", {
  skip_if_not(have_wb, "source workbook or readxl unavailable")

  ## read with the defaults, which is what makes the literal "NA" cells in the
  ## workbook survive as the level it is in the shipped factors
  S1B <- readxl::read_excel(wb, sheet = "Table S1B")
  expect_equal(nrow(S1B), 611L)
  expect_equal(ncol(S1B), 74L)

  keep <- S1B[["Sample type"]] %in% c("Normal-plasma", "UTUC-plasma")
  src <- S1B[keep, , drop = FALSE]
  expect_equal(nrow(src), 591L)
  expect_setequal(unique(S1B[["Sample type"]]),
                  c("Normal-plasma", "Normal-tissue", "UTUC-plasma",
                    "UTUC-plasma/Tissue"))

  pkg <- utuc_plasma

  ## identifiers and the derived clinical fields
  expect_identical(pkg$id, as.character(src[["Case ID"]]))
  expect_identical(pkg$plasma_id, as.character(src[["Plasma proteome ID"]]))
  expect_identical(pkg$cohort,
                   factor(ifelse(src[["Sample type"]] == "UTUC-plasma",
                                 "UTUC", "Control"),
                          levels = c("Control", "UTUC")))
  expect_identical(pkg$group, as.integer(src[["Sample type"]] == "UTUC-plasma"))
  expect_equal(pkg$os_months,
               suppressWarnings(as.numeric(
                 src[["Combined days to last followup or death"]])))
  expect_identical(pkg$os_event,
                   as.integer(as.character(src[["Vital status"]]) == "Dead"))
  expect_equal(pkg$pfs_months,
               suppressWarnings(as.numeric(
                 src[["Progressive-free survival_Months"]])))

  ## the 52 laboratory columns, in workbook order, values for values
  expect_equal(ncol(pkg), 72L)
  for (j in seq_len(52L)) {
    expect_equal(as.numeric(pkg[[20L + j]]),
                 suppressWarnings(as.numeric(src[[22L + j]])),
                 info = names(pkg)[20L + j])
  }

  ## the two spellings of "Non-papillary" are one category, not two
  expect_identical(levels(pkg$morphology),
                   c("NA", "Non-papillary", "Papillary"))
})

test_that("the completeness of the panel is what the documentation says", {
  cbc <- c("WBC", "LYM_pct", "MONO_pct", "NEU_pct", "EOS_pct", "BASO_pct",
           "LYM", "MONO", "NEU", "EOS", "BASO",
           "RBC", "HGB", "HCT", "MCV", "MCH", "MCHC", "RDW_CV", "RDW_SD",
           "PLT", "MPV", "PCT", "PDW")
  ## the blood-count half is complete for all 591 samples ...
  expect_length(cbc, 23L)
  expect_false(anyNA(utuc_plasma[, cbc]))

  ## ... as are the three liver enzymes, which is why the panel holds 26
  ## complete columns in total
  lab <- names(utuc_plasma)[21:72]
  expect_length(lab, 52L)
  complete <- lab[colSums(is.na(utuc_plasma[, lab])) == 0L]
  expect_length(complete, 26L)
  expect_setequal(complete, c(cbc, "ALP", "ALT", "AST"))

  ## ... and the biochemistry half is close to absent from the healthy arm, in
  ## three different degrees, which is what the vignette turns into a worked
  ## warning about coverage. All three degrees are pinned here, because the
  ## middle one is the one that looks harmless: 172 of 239 controls still
  ## leaves enough controls to compute a standard error from.
  for (v in c("Ca", "P", "Mg", "K", "Na", "Cl", "CO2", "TBIL", "DBIL",
              "PT", "FIB", "APTT", "TT", "INR", "AST_iso")) {
    expect_equal(sum(is.na(utuc_plasma[[v]])), 239L, info = v)
    expect_equal(sum(!is.na(utuc_plasma[[v]]) & utuc_plasma$group == 0L), 0L,
                 info = v)
  }
  for (v in c("TP", "ALB", "GLOB", "A_G_ratio")) {
    expect_equal(sum(is.na(utuc_plasma[[v]])), 237L, info = v)
    expect_equal(sum(!is.na(utuc_plasma[[v]]) & utuc_plasma$group == 0L), 2L,
                 info = v)
  }
  for (v in c("LDH", "GGT", "PA", "Urea", "CREA", "UA")) {
    expect_equal(sum(is.na(utuc_plasma[[v]])), 172L, info = v)
    expect_equal(sum(!is.na(utuc_plasma[[v]]) & utuc_plasma$group == 0L), 67L,
                 info = v)
  }
  expect_equal(sum(is.na(utuc_plasma$CRP)), 447L)
  expect_equal(sum(is.na(utuc_plasma$CRP) & utuc_plasma$group == 0L), 239L)

  ## so a composite built from one of them is scored on patients almost only
  obs <- !is.na(utuc_plasma$TP)
  expect_equal(sum(obs), 354L)
  expect_equal(sum(utuc_plasma$group[obs] == 0L), 2L)
})
