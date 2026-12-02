#' Where the ideas come from, and where they were declined
#'
#' @description
#' A number of R packages automate the construction of combinations — model
#' formulas, interaction terms, polynomial expansions, mined variable sets.
#' This page records which of their ideas the catalogue borrows, which it
#' declines, and on what single criterion, so that a reader can tell an
#' omission from an oversight.
#'
#' @details
#' ## The criterion
#'
#' A composite here is a function of **one sample's own measurements**. It
#' carries no centre, no spread, no coefficient, no reference range, and no
#' dependence on which other samples happen to be in the file. A rule such as
#' "MPV / PDW above 2" has to mean the same thing in the next cohort as it did
#' in the one that produced it, and a rule built from a cohort mean does not.
#'
#' The test is mechanical rather than aesthetic: derive a column from the whole
#' matrix, derive it again from the first `k` rows, and compare. The two must
#' agree value for value. `tests/testthat/test-derive.R` runs exactly that
#' check over the whole catalogue.
#'
#' That one criterion accepts or rejects almost every idea below, and it is
#' worth saying plainly why it is not negotiable. A candidate that is defined
#' relative to its cohort can be made to look excellent by the cohort, and the
#' p-value attached to it is then a statement about the search rather than
#' about the measurement.
#'
#' ## Borrowed
#'
#' \tabular{lll}{
#'   **From** \tab **Idea taken** \tab **Where it lives here** \cr
#'   base R \tab `combn()` and `expand.grid()` enumerate combinations \tab
#'     [derive_candidates()] enumerates pairs and triples; `ordered = TRUE`
#'     exposes the permutations \cr
#'   `lgspline`, `sparseR`, `polyreg` \tab a `k`-order interaction and a
#'     polynomial order are separate dials \tab `arity` is the interaction
#'     order, `tier = "plus"` is the polynomial order \cr
#'   `sparseR` \tab squares and square-times-level terms \tab the `plus`
#'     operators `square_over`, `square_product`, `square_over_product`,
#'     `square_product_over` \cr
#'   `CCI` \tab interaction terms are data columns, not model syntax \tab
#'     every interaction is a column carrying its parents in the ledger \cr
#'   `cvms` \tab enumerate the candidates before fitting anything \tab
#'     [derive_plan()] returns the inventory and its formula terms \cr
#'   `corrselect` \tab keep redundant formulas out of the candidate set \tab
#'     the `family` field, which stops monotone-equivalent operators from
#'     double-counting a candidate \cr
#'   `SSBtools` \tab look for what the data can actually express \tab
#'     `min_coverage`, which removes candidates too few samples can compute \cr
#'   `Formula`, `formulaic`, `mvabund` \tab build the model formula
#'     programmatically \tab the `term` column of [derive_plan()], usable in
#'     `stats::lm()` or `survival::coxph()` \cr
#' }
#'
#' \emph{Note on redundancy.} The `family` apparatus removes redundant
#' formulas for every data set. It is cheap and pays for itself, because a
#' candidate that cannot add information still adds a multiple-testing
#' penalty.
#'
#' ## Declined, and why
#'
#' \tabular{lll}{
#'   **Idea** \tab **From** \tab **Why not** \cr
#'   centred products, deviations, cohort-centred interactions \tab
#'     `sparseR`, `insuRglm`, `recipes::step_interact()` \tab a cohort mean is
#'     estimated, so the value of one patient depends on the others \cr
#'   lasso / ridge selection of interaction terms \tab `sparseR::sparseR()`,
#'     `polyreg::FSR()` \tab fitting is a supervised step; it belongs in a
#'     model, not in the definition of a candidate \cr
#'   mutual-information scores and mined sets \tab `setweaver::pairmi()`,
#'     `CASMI::CASMI.mineCombination()` \tab both consult the outcome, so the
#'     candidate set becomes a function of the endpoint \cr
#'   specification-curve enumeration of fitted models \tab
#'     `speccurvieR::formula_builder()` \tab the enumeration is the same; what
#'     differs is that every formula is fitted and compared, which is
#'     [validate_derived()]'s job \cr
#'   cross-validated model comparison, power analysis for interactions \tab
#'     `cvms`, `InteractionPoweR` \tab about models rather than composites; see
#'     [validate_derived()] for the optimism question this package does answer
#'   \cr
#'   dummy-coding a factor and interacting it with a measurement \tab
#'     `CCI` in mixed mode, `make.product()` \tab an interaction with a factor
#'     is measured against a reference category, which is a modelling choice
#'     rather than a measurement \cr
#'   post-hoc probing and plotting of interactions \tab `interactions`,
#'     `effects` \tab requires a fitted model, and the package's own plotting
#'     functions cover the reporting that follows a screen \cr
#' }
#'
#' ## What that leaves
#'
#' The catalogue is small on purpose. Every operator in it is one a clinician
#' could write down and a colleague could check, and the search is exhaustive
#' within the set rather than clever about which part of it to visit. The
#' packages above are useful precisely because they automate things this
#' package refuses to do; the refusal is what makes a p-value here mean what it
#' says.
#'
#' @name borrowed
#' @keywords internal
NULL
