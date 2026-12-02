#' Derive composite indicators
#'
#' @description
#' Systematically combines the numeric indicators in `x` into new composite
#' indicators. Each unordered pair (`arity = 2L`) or triple (`arity = 3L`) of
#' indicators is passed through every selected operator, and every result is
#' recorded in a provenance ledger so it can be traced back to its parents.
#'
#' @details
#' ## Why the ledger matters
#'
#' A composite indicator is only useful clinically if a reader can tell what
#' went into it. The motivating example is the neutrophil-to-lymphocyte ratio
#' (NLR): its value over individual counts comes precisely from the fact that
#' it is legible — a clinician can reason about "too many neutrophils relative
#' to lymphocytes". A black-box feature with a better AUC and no readable
#' definition is worth less than a slightly worse one that can be explained.
#'
#' Every derived column therefore carries a ledger entry recording its parent
#' indicators and the operator applied. Use [derive_book()] to read the ledger
#' and [explain_derived()] to render one entry as a sentence.
#'
#' ## Diversity, not volume
#'
#' The natural way to get "more combinations" is to add more formulas, but
#' that is largely self-defeating. AUC is a rank statistic, so it is invariant
#' under any strictly increasing transformation. Writing the ratio r = A/B, the four
#' expressions `A / B`, `log(A / B)`, `(A - B) / (A + B)` and `A / (A + B)`
#' are all strictly monotone in `r`, and consequently produce four columns
#' with **identical** AUCs. They differ numerically and rank samples
#' identically, so screening gains nothing, while the multiplicity correction
#' now sees four times as many tests and every genuine signal has a higher
#' bar to clear.
#'
#' Operators are therefore grouped into families of mutual monotone
#' equivalence, with one `core` member per family, and into three cumulative
#' `tier` presets. `ops = "advanced"` (the default) spends the candidate
#' budget on structurally distinct geometries: rays (ratios), hyperbolas
#' (products), straight lines (sums and differences), V-shaped absolute
#' contrasts, circles (Euclidean distance), and angles. Use `ops = "all"` when
#' the output feeds a scale-sensitive model, where `log(A / B)` and `A / B`
#' genuinely behave differently even though they rank identically.
#'
#' Because families are declared by hand, `dedupe` provides a second line of
#' defence: it drops any column whose sample ordering repeats an earlier one,
#' which also catches redundancy that arises from the data rather than from
#' the algebra.
#'
#' ## Roles within a combination
#'
#' A combination is an unordered set of indicators, but most operators are
#' not symmetric in their arguments: `A x B / C` and `A x C / B` are
#' different composites built from the same three indicators. Enumerating
#' only the combination therefore discards most of what `arity = 3L` can
#' express, while enumerating all `arity!` permutations wastes most of the
#' effort, because swapping the two factors of `A x B / C` changes nothing.
#'
#' Each operator therefore declares a symmetry class in `sym`, and
#' `derive_candidates()` enumerates representatives of the distinct role
#' assignments only — `arity` of them when one argument holds a
#' distinguished role, `arity!` when every argument is different, and one
#' otherwise. Pass `ordered = TRUE` to override this and brute-force every
#' ordering.
#'
#' ## Units and scale (a limitation, not a bug that was fixed)
#'
#' Only monomial-type operators (`A / B`, `A x B / C`, `A^2 / B`, their log
#' forms and products) have the same ordering when each parent is rescaled by
#' its own positive unit conversion. Forms containing an addition,
#' subtraction, `max`/`min` or absolute value do not: `A + B` is dominated by
#' whichever measurement uses the larger units, so the *name* of the winner
#' changes when a column is rewritten from 0.1 to 10, even though its AUC
#' barely moves. `A ^ B` was the worst case and has been moved out of the
#' default screen (it is `tier = "extra"` from 1.0.5).
#'
#' For a screening paper, use `ops = "scale_free"` and say so. If the additive
#' geometries are scientifically required, standardise every input **inside
#' the training data**, save the centre/scale with the model, and state plainly
#' that the composite is no longer a closed form in one patient's own
#' measurements (`recipes::step_normalize()`, `caret::preProcess()`). There is
#' no way to have both unit invariance and cohort-free closed forms for those
#' operators; `derive_ops()$scale_invariant` flags which ones are safe.
#'
#' ## Controlling combinatorial growth
#'
#' The number of indicators `p` is whatever you supply; the package imposes
#' no ceiling on it. What grows is the candidate pool:
#' `choose(p, arity) * length(ops) * length(transforms)`, multiplied by the
#' number of distinct role assignments each operator declares.
#'
#' Growth is quadratic for pairs and cubic for triples, so the two regimes
#' differ enormously in practice. Pairs stay comfortable well past
#' `p = 100`. Triples are viable to roughly `p = 50` and become memory-bound
#' beyond that, because `choose(100, 3)` is already 161,700 combinations
#' before any operator is applied. This is arithmetic rather than a policy
#' choice, so `derive_candidates()` reports the projected size and carries on. Set
#' `max_features` yourself only if you want a hard stop.
#'
#' ## The plus tier
#'
#' `ops = "plus"` adds the geometries that are second order in an individual
#' indicator, which nothing in `basic` or `advanced` is:
#'
#' - `A^2 - B^2`, the imbalance weighted by the total;
#' - `A^2 / B` and `A^2 x B`, one indicator weighed twice against, or
#'   multiplied by, another;
#' - `A^2 / (B x C)`, `A^2 / (B + C)` and `A^2 x B / C`, their
#'   three-indicator counterparts, the last being the SII shape with one
#'   factor squared;
#' - `A x (B - C)`, a contrast gated by the level of a third indicator;
#' - `(A^2 + B^2 + C^2) / (A + B + C)`, the three-indicator contraharmonic
#'   mean.
#'
#' Like everything else in the catalogue these are closed forms. They are
#' outside the default screen because they widen the candidate count -- and
#' with it the multiplicity burden -- not because they need anything that is
#' not already in the sample. See [operators()] for why each one earns its
#' place.
#'
#' ## Restricting the search
#'
#' Exhaustive enumeration is the default. The one opt-in restriction is
#' `min_coverage`, and it looks at the data rather than at the outcome:
#'
#' - `min_coverage` drops a derived column that fewer than the given fraction
#'   of samples can compute, which asks whether the result is defined for the
#'   cohort you intend to score. Without it, a panel in which one
#'   measurement is missing in one arm produces a leaderboard that is really
#'   a ranking of how few samples each candidate was computed on.
#'
#' It does not consult `y`, so the set of candidates depends on the indicators
#' and on nothing else and an AUC computed afterwards is not contaminated by
#' the choice of what to compute. A restriction that screened indicators or
#' pruned combinations *by their agreement with the outcome* would make every
#' downstream p-value uninterpretable, and is not available.
#'
#' ## Planning before computing
#'
#' [derive_plan()] returns the same inventory as a data.frame without
#' computing any column, which is the cheapest way to size a search;
#' [apply_derived()] recomputes chosen candidates for new samples from the
#' ledger.
#'
#' ## Undefined values
#'
#' Positions where an operator is not mathematically defined (division by
#' zero, logarithm of a non-positive number) are returned as
#' `NA` rather than `Inf` or `NaN`. Columns that are entirely `NA` are
#' dropped by default. Since 1.0.5 a **relative** guard (see `guard`) also
#' catches the huge finite values produced by a denominator that is small but
#' not exactly zero; `verbose = TRUE` reports how many values it removed.
#'
#' @param x A `IcareStat` object, or a data.frame of numeric indicators with
#'   samples in rows.
#' @param arity Integer, `2L` (pairs) or `3L` (triples). Defaults to `2L`.
#' @param ops Character vector selecting operators, or one of four
#'   cumulative presets. `"basic"` uses the handful of composites that recur
#'   in the clinical literature; `"advanced"` (the default) adds one
#'   representative of every further geometric family; `"plus"` adds the
#'   second-order forms (`A^2 - B^2`, `A^2 / B`, `A^2 x B`, `A^2 / (B x C)`,
#'   `A^2 / (B + C)`, `A^2 x B / C`, `A x (B - C)` and the three-indicator
#'   contraharmonic mean); `"all"` uses every operator of the requested arity,
#'   including the monotone rescalings that share an AUC with their family
#'   representative.
#'   `"core"` is kept as an alias of `"advanced"`. A character vector of
#'   operator names, family names or tier names selects those operators; see
#'   [derive_ops()]. 1.0.5 adds `"scale_free"`, which keeps only the operators
#'   whose ordering is invariant to each indicator's own unit conversion --
#'   the defensible choice when the inputs mix 10^9/L counts, fL volumes and
#'   percentages.
#' @param transforms Character vector of monotone rescalings to apply to each
#'   derived indicator. `"identity"` (the default), `"signed_log"` and
#'   `"signed_sqrt"` are defined on the whole real line; `"plain_log"` and
#'   `"plain_sqrt"` are the genuine `log()` / `sqrt()` and are `NA` off their
#'   domain. The old names `"log"` and `"sqrt"` are deprecated aliases for
#'   the **signed** transforms -- they were never `log(v)` / `sqrt(v)` -- and
#'   are stored in the ledger under their canonical names. None of them
#'   changes a univariate AUC; each is a closed form in the one value it is
#'   applied to, so it can be recomputed for a single new sample by
#'   [apply_derived()]. `derive_plan()$term` now includes the rescaling, so a
#'   model formula and the screened column can no longer disagree.
#' @param dedupe Logical. Drop derived columns whose sample ordering duplicates
#'   that of an earlier column. Defaults to `TRUE`.
#' @param ordered Logical. If `TRUE`, brute-force all `arity!` orderings of
#'   every combination, overriding the operator's declared symmetry class.
#'   This is occasionally useful for checking an enumeration, but it mostly
#'   regenerates duplicates: identical columns for symmetric operators and
#'   reversed ones for antisymmetric operators, whose AUC is the complement
#'   of what is already there.
#' @param max_features Numeric. Optional hard cap on the number of derived
#'   columns. Defaults to `Inf`, i.e. no cap: the number of indicators you
#'   supply is never limited. Set it to a finite value only if you want
#'   `derive_candidates()` to refuse oversized expansions instead of attempting them.
#' @param keep_original Logical. Prepend the original indicators to the
#'   result.
#' @param drop_constant Logical. Drop indicators that are constant or
#'   near-constant before deriving.
#' @param verbose Logical. Report progress.
#' @param min_coverage Numeric in `[0, 1]`. Drop a derived column whose values
#'   are defined for fewer than this fraction of the samples. Defaults to `0`,
#'   which keeps everything, including columns that only a handful of samples
#'   can compute. Set it — `0.9` is a reasonable start — when the input
#'   indicators are not uniformly observed, because a composite built from a
#'   half-missing measurement is scored on the samples it happens to be
#'   defined on, and that subset can be a different population from the cohort.
#'   This looks only at the data, never at the outcome. **For a manuscript,
#'   set `min_coverage = 0.9`**: with structurally missing measurements a
#'   candidate can otherwise be scored on a subpopulation that differs from
#'   the cohort, and `rank_derived()` now reports `coverage_case` and
#'   `coverage_control` so this is visible. See [derive_plan()] to see the
#'   sizes before computing anything.
#' @param guard Numeric. Relative domain guard, defaults to `1e8`. A value
#'   whose magnitude exceeds `guard` times the column's median absolute
#'   value is set to `NA`. This catches the huge but *finite* numbers a
#'   near-zero divisor produces (1.0.4 removed the absolute `eps` guard and
#'   left this hole), without reintroducing a threshold that depends on the
#'   unit of measurement. The resulting absolute limit is stored in the
#'   ledger and reused by [apply_derived()], so a new patient is scored by
#'   the same rule. `guard = Inf` disables it and restores a purely closed
#'   form, at the cost of re-admitting those outliers.
#'
#' @return An object of the same class as `x`: a `IcareStat` with its
#'   `derived.data` and `derived.info` slots filled, or a data.frame of
#'   derived indicators carrying the ledger in `attr(., "ledger")`.
#'
#' @export
#'
#' @examples
#' set.seed(1)
#' x <- data.frame(
#'   neu = rnorm(40, 5, 1),
#'   lym = rnorm(40, 2, 0.5),
#'   plt = rnorm(40, 250, 40)
#' )
#'
#' ## the default screen: one structurally distinct geometry per family
#' d <- derive_candidates(x, arity = 2L)
#' ncol(d)
#'
#' ## the preset groups are cumulative:
#' ##   basic    = the composites that recur in the clinical literature
#' ##   advanced = basic + one representative of every further geometry
#' ##   plus     = advanced + the second-order forms
#' ##   all      = every operator, including monotone rescalings
#' ncol(derive_candidates(x, arity = 2L, ops = "basic", verbose = FALSE))
#' ncol(derive_candidates(x, arity = 2L, ops = "plus", verbose = FALSE))
#' ncol(derive_candidates(x, arity = 3L, ops = "all", verbose = FALSE))
#'
#' ## select by operator, by family, or by tier
#' ncol(derive_candidates(x, ops = c("ratio", "harmonic")))
#' ncol(derive_candidates(x, ops = "extra"))
#' ncol(derive_candidates(x, ops = "quadratic_quotient"))
#'
#' head(derive_book(d)$expr)
#'
#' ## a second-order composite and what it is made of
#' dp <- derive_candidates(x, ops = "square_over", verbose = FALSE)
#' derive_book(dp)$expr
#' explain_derived(dp, names(dp)[1])
#'
#' ## dropping combinations that too few samples can compute
#' ncol(derive_candidates(x, arity = 2L, ops = "advanced",
#'                        min_coverage = 0.9, verbose = FALSE))
#'
#' @seealso [derive_plan()] to size a search before running it,
#'   [apply_derived()] to compute a chosen candidate for new samples,
#'   [derive_ops()] to see the catalogue.
derive_candidates <- function(x,
                   arity = 2L,
                   ops = "core",
                   transforms = "identity",
                   dedupe = TRUE,
                   ordered = FALSE,
                   max_features = Inf,
                   keep_original = FALSE,
                   drop_constant = TRUE,
                   verbose = TRUE,
                   min_coverage = 0,
                   guard = 1e8) {
  prep <- .prepare_derivation(x, arity, ops, transforms, ordered,
                              drop_constant, verbose)
  mat          <- prep$mat
  p            <- prep$p
  arity        <- prep$arity
  selected     <- prep$selected
  transforms   <- prep$transforms
  perms_by_op  <- prep$perms_by_op
  cmb          <- prep$cmb

  ## ---- report projected size; only cap if asked to ----------------------
  ## The indicator count `p` is never limited by default. If the caller did
  ## set a finite `max_features`, honour it as a hard stop.
  n_comb <- ncol(cmb)

  ## Each operator contributes one column per role assignment it declares.
  n_assign <- sum(lengths(perms_by_op))
  est <- n_comb * n_assign * length(transforms)

  if (is.finite(max_features) && est > max_features) {
    stop(sprintf(
      paste0("This would derive about %s columns, above max_features = %s.\n",
             "  Reduce `ops` (currently %d), `transforms` (currently %d),\n",
             "  lower `arity`, set `ordered = FALSE`, or raise\n",
             "  `max_features` deliberately."),
      format(est, big.mark = ","), format(max_features, big.mark = ","),
      length(selected), length(transforms)), call. = FALSE)
  }

  ## Combinatorial growth is quadratic for pairs and cubic for triples, so
  ## large triples get expensive long before anything actually fails. Report
  ## the projection rather than refusing it, and let the caller decide.
  if (verbose && est > 1e5) {
    mb <- est * nrow(mat) * 8 / 1024^2
    message(sprintf(
      paste0("[derive_candidates] projecting %s columns (~%.0f MB for %d samples).\n",
             "  %s combinations x %d operators x %d transforms.\n",
             "  Triples grow cubically; consider `arity = 2`, `ops = \"core\"`\n",
             "  or screening indicators first if this is more than you want."),
      format(est, big.mark = ","), mb, nrow(mat),
      format(n_comb, big.mark = ","), length(selected), length(transforms)))
  }

  ## ---- generate ----------------------------------------------------------
  recipes <- .candidate_recipes(mat, cmb, selected, perms_by_op, transforms)
  cols <- vector("list", length(recipes))
  guard_limit <- numeric(length(recipes))
  n_guarded <- 0L
  for (k in seq_along(recipes)) {
    rc <- recipes[[k]]
    args <- lapply(rc$vars, function(v) mat[[v]])
    ok <- do.call(rc$op$valid, unname(args))
    raw <- rep(NA_real_, nrow(mat))
    if (any(ok)) {
      raw[ok] <- suppressWarnings(do.call(rc$op$fn, lapply(args, `[`, ok)))
    }
    raw[!is.finite(raw)] <- NA_real_
    ## 1.0.5 (A7): a near-zero divisor yields a huge but *finite* number that
    ## `is.finite()` cannot catch. Guard relative to the column's own scale.
    g <- .guard_value(raw, guard)
    n_guarded <- n_guarded + sum(is.na(g$value)) - sum(is.na(raw))
    guard_limit[k] <- g$limit
    cols[[k]] <- .apply_transform(g$value, rc$transform)
  }
  names(cols) <- make.unique(vapply(recipes, function(z) z$name, character(1)))
  ledger <- lapply(seq_along(recipes), function(k) {
    rc <- recipes[[k]]
    list(name = names(cols)[k], expr = rc$expr, vars = rc$vars,
         op = rc$op$name, family = rc$op$family, arity = arity,
         transform = rc$transform, guard_limit = guard_limit[k])
  })

  out <- data.frame(cols, check.names = FALSE, row.names = rownames(mat))
  n_generated <- length(recipes)

  ## ---- drop columns that are entirely undefined -------------------------
  allna <- vapply(out, function(z) all(is.na(z)), logical(1))
  if (any(allna)) {
    keep <- !allna
    out <- out[, keep, drop = FALSE]
    ledger <- ledger[keep]
  }
  n_defined <- ncol(out)

  ## ---- drop columns too few samples can be computed on ------------------
  ## `min_coverage` looks at the missingness of the derived column, which is
  ## fixed by the missingness of its parents, and never at the outcome. It is
  ## how a caller avoids the trap of a leaderboard that ranks candidates by
  ## how few controls they happened to be defined on.
  n_covered <- n_defined
  if (min_coverage > 0) {
    coverage <- vapply(out, function(z) mean(is.finite(as.numeric(z))), numeric(1))
    keep <- coverage >= min_coverage
    if (any(!keep)) {
      out <- out[, keep, drop = FALSE]
      ledger <- ledger[keep]
    }
    n_covered <- ncol(out)
  }

  ## ---- drop columns that merely restate an earlier one -------------------
  n_before <- ncol(out)
  if (dedupe && n_before > 1L) {
    keep <- .dedupe_rank(out)
    out <- out[, keep, drop = FALSE]
    ledger <- ledger[keep]
  }

  if (keep_original) out <- cbind(mat[rownames(out), , drop = FALSE], out)

  if (verbose) {
    msg <- sprintf(paste0("[derive_candidates] %d indicators -> %d combinations -> ",
                          "%d operators -> %d derived columns"),
                   p, ncol(cmb), length(selected), ncol(out))
    if (dedupe && n_before > ncol(out)) {
      msg <- paste0(msg, sprintf(" (%d dropped as rank-redundant)",
                                 n_before - ncol(out)))
    }
    if (n_covered < n_defined) {
      msg <- paste0(msg, sprintf(" (%d dropped as under-covered)",
                                 n_defined - n_covered))
    }
    if (n_defined < n_generated) {
      msg <- paste0(msg, sprintf(" (%d dropped as entirely undefined)",
                                 n_generated - n_defined))
    }
    if (n_guarded > 0L) {
      msg <- paste0(msg, sprintf(" (%d values set to NA by the relative guard)",
                                  n_guarded))
    }
    message(msg)
  }

  if (methods::is(x, "IcareStat")) {
    x@derived.data <- out
    x@derived.info <- ledger
    return(x)
  }
  ## carry the parents along so rank_derived() can still compute `gain`
  ## without the caller having to pass them back in
  attr(out, "ledger") <- ledger
  attr(out, "original") <- mat
  out
}

#' Named presets of the operator catalogue
#'
#' @description
#' The groups are cumulative: `advanced` contains everything in `basic`,
#' `plus` adds the second-order forms, and `all` contains everything.
#'
#' @return A named list mapping a preset name to the tiers it includes.
#' @keywords internal
.op_presets <- list(
  basic    = "basic",
  advanced = c("basic", "advanced"),
  core     = c("basic", "advanced"),
  plus     = c("basic", "advanced", "plus"),
  all      = c("basic", "advanced", "extra", "plus")
)

#' Operators whose ordering survives a change of units
#'
#' @description
#' A composite whose formula is a monomial in its parents (a product of
#' powers, optionally wrapped in a logarithm) changes only by a positive
#' constant when each parent is multiplied by its own positive unit conversion
#' factor. Its ranking, and therefore its AUC and its `gain`, are then the same
#' in every unit system. Anything containing an addition, a subtraction, a
#' `max`/`min`, an absolute value, or an exponent that is itself a variable
#' does **not** have this property: `A + B` is dominated by whichever
#' measurement happens to use the larger units, and `A ^ B` is not even a
#' monotone reparametrisation.
#'
#' This set is what `ops = "scale_free"` selects, and what `derive_ops()` flags
#' with `scale_invariant = TRUE`. It is the defensible default for a screening
#' paper whose inputs mix 10^9/L counts with fL volumes and percentages.
#'
#' @return A character vector of operator names.
#' @keywords internal
.scale_free_ops <- function() {
  c("ratio", "inverse_ratio", "log_ratio", "product", "geometric_mean",
    "log_product",
    "composite_ratio", "single_over_product", "triple_product",
    "triple_geometric",
    "square_over", "square_product", "square_over_product",
    "square_product_over")
}

#' Resolve an operator selection against the catalogue
#'
#' @description
#' Accepts the preset values `"basic"`, `"advanced"`, `"core"` (an alias of
#' `"advanced"`), `"plus"` and `"all"`, or a mix of operator names, family
#' names and tier names, and returns the matching operator descriptors.
#'
#' @param ops Character vector, as documented for [derive_candidates()].
#' @param arity Integer, 2 or 3.
#' @return A list of operator descriptors.
#' @keywords internal
.resolve_ops <- function(ops, arity) {
  if (is.null(ops)) ops <- "advanced"
  tab <- derive_ops(arity = arity)
  all_ops <- .op_catalogue()
  all_ops <- Filter(function(o) identical(o$arity, arity), all_ops)

  if (length(ops) == 1L && ops %in% names(.op_presets)) {
    tiers <- .op_presets[[ops]]
    want <- tab$name[tab$tier %in% tiers]
    return(all_ops[want])
  }

  ## 1.0.5 (A2): a preset that is invariant to each indicator's own unit
  ## conversion. It is a set of operator *names*, not a tier, so it does not
  ## live in .op_presets.
  if (length(ops) == 1L && identical(ops, "scale_free")) {
    want <- intersect(.scale_free_ops(), tab$name)
    return(all_ops[want])
  }

  ok_name   <- ops %in% tab$name
  ok_family <- ops %in% tab$family
  ok_tier   <- ops %in% tab$tier
  miss <- ops[!ok_name & !ok_family & !ok_tier]
  if (length(miss)) {
    stop(sprintf(
      paste0("Unknown operator(s), family/families or tier(s) for arity %d: %s.\n",
             "  Operators: %s\n  Families: %s\n  Tiers: %s\n  Presets: %s"),
      arity, paste(miss, collapse = ", "),
      paste(tab$name, collapse = ", "),
      paste(unique(tab$family), collapse = ", "),
      paste(unique(tab$tier), collapse = ", "),
      paste(names(.op_presets), collapse = ", ")), call. = FALSE)
  }

  want <- tab$name[tab$name %in% ops |
                     tab$family %in% ops |
                     tab$tier %in% ops]
  all_ops[want]
}

#' Read the provenance ledger
#'
#' @description
#' Returns one row per derived indicator, recording which parent indicators
#' went into it and which operator was applied.
#'
#' @param x A `IcareStat` object with derived indicators, or the result of
#'   [derive_candidates()] on a data.frame.
#'
#' @return A data.frame with columns `name`, `expr`, `op`, `family`, `arity`,
#'   `transform` and `parents` (a collapsed, comma-separated list of parent
#'   indicators).
#'
#' @export
#'
#' @examples
#' x <- data.frame(a = c(1, 2, 3, 4), b = c(2, 5, 1, 8))
#' d <- derive_candidates(x, ops = "ratio")
#' derive_book(d)
derive_book <- function(x) {
  led <- .get_ledger(x)
  if (length(led) == 0L) {
    return(data.frame(name = character(), expr = character(), op = character(),
                      family = character(), arity = integer(),
                      transform = character(), parents = character(),
                      stringsAsFactors = FALSE))
  }
  get <- function(f, default) {
    vapply(led, function(z) {
      if (is.null(z[[f]])) default else z[[f]]
    }, default)
  }
  data.frame(
    name      = get("name", character(1)),
    expr      = get("expr", character(1)),
    op        = get("op", character(1)),
    family    = get("family", character(1)),
    arity     = vapply(led, function(z) as.integer(z$arity), integer(1)),
    transform = get("transform", character(1)),
    parents   = vapply(led, function(z) paste(z$vars, collapse = " + "),
                       character(1)),
    stringsAsFactors = FALSE
  )
}

#' Explain a derived indicator in words
#'
#' @description
#' Renders the provenance of one derived indicator as a sentence naming its
#' parents and the operator applied to them.
#'
#' @param x A `IcareStat` object with derived indicators, or the result of
#'   [derive_candidates()] on a data.frame.
#' @param name Character. The name of the derived indicator to explain.
#'
#' @return A length-one character vector.
#'
#' @export
#'
#' @examples
#' x <- data.frame(neu = c(1, 2, 3, 4), lym = c(2, 5, 1, 8))
#' d <- derive_candidates(x, ops = "ratio")
#' nms <- names(d)
#' cat(explain_derived(d, nms[1]))
explain_derived <- function(x, name) {
  led <- .get_ledger(x)
  hit <- Filter(function(z) identical(z$name, name), led)
  if (length(hit) != 1L) {
    stop(sprintf("No derived indicator named '%s'.", name), call. = FALSE)
  }
  e <- hit[[1]]
  msg <- sprintf("'%s' is computed as %s from %d parent indicator(s): %s.",
                 e$name, e$expr, length(e$vars), paste(e$vars, collapse = ", "))
  msg <- paste(msg, sprintf("Operator family: %s.", e$family))
  if (!is.null(e$transform) && e$transform != "identity") {
    msg <- paste(msg, sprintf("Monotone rescaling applied: %s.", e$transform))
  }
  msg <- paste(msg, "Every operator is a closed form, so this can be",
               "recomputed for one sample from its own parents alone.")
  msg
}

#' Retrieve the ledger from either container type
#'
#' @param x A `IcareStat` object or a derived data.frame.
#' @return A list of ledger entries.
#' @keywords internal
.get_ledger <- function(x) {
  if (methods::is(x, "IcareStat")) {
    x@derived.info
  } else {
    led <- attr(x, "ledger")
    if (is.null(led)) list() else led
  }
}

#' Coerce input to a numeric matrix
#'
#' @param x A `IcareStat` object or data.frame.
#' @return A data.frame of numeric columns.
#' @keywords internal
.as_matrix <- function(x) {
  if (methods::is(x, "IcareStat")) {
    d <- if (nrow(x@clean.data) > 0) x@clean.data else x@raw.data
    if (nrow(d) == 0) stop("`x` contains no data.", call. = FALSE)
    d <- .keep_numeric(d)
    if (!is.null(x@group_col)) {
      d <- d[, setdiff(names(d), x@group_col), drop = FALSE]
    }
    return(d)
  }
  if (is.matrix(x)) x <- as.data.frame(x, check.names = FALSE)
  if (!is.data.frame(x)) stop("`x` must be a data.frame, matrix or IcareStat object.",
                              call. = FALSE)
  d <- .keep_numeric(x)
  if (ncol(d) == 0) stop("No numeric columns found in `x`.", call. = FALSE)
  d
}

