#' Enumerating a search before paying for it
#'
#' @description
#' Two functions that separate *what will be derived* from *the derived
#' numbers*:
#'
#' - [derive_plan()] lists the candidates a derivation would produce —
#'   name, expression, parents, operator and an R formula term — without
#'   computing a single column;
#' - [apply_derived()] computes named derived indicators for **new** samples
#'   from the provenance ledger alone.
#'
#' Together they are what makes the package's central restriction usable
#' rather than merely stated. Every operator in the catalogue is a closed form
#' in one sample's own measurements, so a composite can be planned before it
#' is computed and recomputed later for a patient who was not in the cohort.
#' If either of those were untrue, the restriction would be decoration.
#'
#' @details
#' ## Why plan first
#'
#' The candidate count grows as `choose(p, arity)` times the number of
#' operators times the number of distinct argument-role assignments, so it is
#' easy to ask for a search that is far larger than intended: 50 indicators at
#' `arity = 3L` is already 19,600 combinations before an operator is applied.
#' `derive_plan()` answers "how many columns, of what, and at what memory" in
#' the time it takes to enumerate names, which is the moment to notice.
#'
#' The `term` column is the candidate written as an R expression that a model
#' formula can use directly, for example `I(NEU^2 / LYM)`. Terms are vectorised
#' over rows, and `max`/`min` appear as `pmax`/`pmin` for that reason.
#'
#' ## Why apply later
#'
#' A model built on `MPV / PDW` should be usable on next week's patient. The
#' ledger records each candidate's parents and operator, so
#' `apply_derived(newdata, x, "MPV_div_PDW")` recomputes exactly the column the
#' screen ranked, from that patient's own measurements — no cohort, no centring,
#' no coefficient. This is the operational meaning of "closed form", and
#' `tests/testthat/test-derive.R` checks it by rebuilding every candidate from
#' the ledger and comparing it to the column `derive_candidates()` produced.
#'
#' @name planning
#' @keywords internal
NULL

#' Resolve the inputs of a derivation
#'
#' Shared by [derive_candidates()] and [derive_plan()] so that the two cannot
#' disagree about what a derivation would contain. Everything here looks at
#' the indicators and at the requested settings; nothing looks at an outcome.
#'
#' @param x A `IcareStat` object or a data.frame of numeric indicators.
#' @param arity Integer, 2 or 3.
#' @param ops Operator selection, as for [derive_candidates()].
#' @param transforms Monotone rescalings.
#' @param ordered Logical. Brute-force every ordering.
#' @param drop_constant Logical. Drop constant indicators first.
#' @param verbose Logical.
#'
#' @return A list with `mat`, `p`, `arity`, `selected`, `transforms`,
#'   `perms_by_op` and `cmb`.
#' @keywords internal
.prepare_derivation <- function(x, arity, ops, transforms, ordered,
                                drop_constant = TRUE, verbose = FALSE) {
  arity <- as.integer(arity)
  if (!arity %in% c(2L, 3L)) {
    stop("`arity` must be 2 (pairs) or 3 (triples).", call. = FALSE)
  }

  mat <- .as_matrix(x)
  if (drop_constant) mat <- .drop_constant(mat)

  p <- ncol(mat)
  if (p < arity) {
    stop(sprintf("Need at least %d numeric indicators, got %d.", arity, p),
         call. = FALSE)
  }

  selected <- .resolve_ops(ops, arity)
  transforms <- .normalize_transforms(transforms)

  ## 1.0.5: every operator enumerates *all* of its distinct argument-role
  ## assignments by default.  Up to 1.0.4 only `ops = "all"` (and operators
  ## declaring `roles = "all"`) did so; the other presets silently kept a
  ## single canonical assignment for every `slot` operator, which discarded
  ## two thirds of the arity-3 search space -- `A x C / B` and `B x C / A` were
  ## not generated at all -- and made the leaderboard depend on the column
  ## order of the input.  `ops` now selects operators only; it no longer
  ## changes how their arguments are assigned.  `ordered = TRUE` still
  ## brute-forces every permutation on top of this.
  perms_of <- function(o) {
    if (isTRUE(ordered)) return(.all_perms(arity))
    .op_perms(arity, o$sym, o$slot)
  }
  ## Most operators are not symmetric in their arguments, so which indicator
  ## plays which role is a real modelling choice. Enumerating `arity!`
  ## permutations blindly would mostly regenerate duplicates; the operator's
  ## `sym` class says how many assignments are actually distinct.
  perms_by_op <- lapply(selected, perms_of)

  ## ---- which combinations to expand --------------------------------------
  ## Every combination is expanded. Nothing here consults an outcome, so the
  ## candidate set cannot be tuned to the endpoint it will be scored against.
  cmb <- .select_combos(mat, arity)

  list(mat = mat, p = p, arity = arity, selected = selected,
       transforms = transforms, perms_by_op = perms_by_op, cmb = cmb)
}

#' Enumerate the candidate recipes of a derivation
#'
#' A recipe is one candidate before it is computed: the operator, the parent
#' indicators in the order the operator will receive them, the rescaling, the
#' column name and the readable expression. Nothing here touches the values.
#'
#' @param mat Data.frame of numeric indicators.
#' @param cmb Matrix of column indices, one combination per column.
#' @param selected List of operator descriptors.
#' @param perms_by_op List of role assignments, one per operator.
#' @param transforms Character vector of rescalings.
#'
#' @return A list of recipes, each a list with `op`, `vars`, `transform`,
#'   `name` and `expr`.
#' @keywords internal
.candidate_recipes <- function(mat, cmb, selected, perms_by_op, transforms) {
  nms <- colnames(mat)
  out <- vector("list", ncol(cmb) * sum(lengths(perms_by_op)) *
                  length(transforms))
  k <- 0L
  for (j in seq_len(ncol(cmb))) {
    base <- cmb[, j]
    for (oi in seq_along(selected)) {
      op <- selected[[oi]]
      for (pm in perms_by_op[[oi]]) {
        vars <- nms[base[pm]]
        e <- do.call(op$expr, as.list(vars))
        for (tr in transforms) {
          k <- k + 1L
          nm <- paste(c(.abbrev(vars[1L]), op$label, .abbrev(vars[-1L])),
                      collapse = "_")
          if (tr != "identity") nm <- paste0(nm, "_", tr)
          out[[k]] <- list(op = op, vars = vars, transform = tr,
                           name = nm, expr = e)
        }
      }
    }
  }
  if (k < length(out)) out <- out[seq_len(k)]
  out
}

#' Render a candidate as a vectorised R expression
#'
#' The catalogue's `expr` is written for a clinician to read: it uses `x` for
#' multiplication, `|...|` for an absolute value and `max`/`min` for extrema.
#' This rewrites those three conventions into valid, row-wise R so that the
#' result can go straight into a model formula.
#'
#' @param recipe A single recipe from [.candidate_recipes()].
#' @return A length-one character vector such as `"I(NEU^2 / LYM)"`.
#' @keywords internal
.r_term <- function(recipe) {
  txt <- recipe$expr
  txt <- gsub(" x ", " * ", txt, fixed = TRUE)
  txt <- gsub("\\|([^|]*)\\|", "abs(\\1)", txt)
  txt <- gsub("\\bmax\\(", "pmax(", txt)
  txt <- gsub("\\bmin\\(", "pmin(", txt)

  ## 1.0.5 (A10): real column names carry spaces, '#', '%' and '#' signs.
  ## Wrap any name that is not a syntactic R identifier in backticks so the
  ## term parses inside a formula.  Whole-token matching avoids turning the
  ## `abs(` we just introduced into a variable reference.
  vv <- recipe$vars
  reserved <- c("if", "else", "repeat", "while", "function", "for", "in",
                 "next", "break", "TRUE", "FALSE", "NULL", "Inf", "NaN", "NA")
  bad <- vv[!grepl("^[A-Za-z.][A-Za-z0-9._]*$", vv) | vv %in% reserved]
  for (v in bad) {
    pat <- paste0("(?<![A-Za-z0-9._`])\\Q", v, "\\E(?![A-Za-z0-9._`])")
    txt <- gsub(pat, paste0("`", v, "`"), txt, perl = TRUE)
  }

  ## 1.0.5 (A3): a term must describe the column that is actually produced.
  ## Up to 1.0.4 it described the untransformed expression even when the
  ## ledger said `transform = "log"`, so `lm(y ~ term)` fitted a different
  ## variable from the one the screen ranked.
  tr <- recipe$transform
  inner <- txt
  if (tr == "identity") return(sprintf("I(%s)", inner))
  wrap <- switch(tr,
    signed_log  = sprintf("sign(%s) * log1p(abs(%s))", inner, inner),
    signed_sqrt = sprintf("sign(%s) * sqrt(abs(%s))", inner, inner),
    plain_log   = sprintf("ifelse((%s) > 0, log(%s), NA_real_)", inner, inner),
    plain_sqrt  = sprintf("ifelse((%s) >= 0, sqrt(%s), NA_real_)", inner, inner),
    log         = sprintf("sign(%s) * log1p(abs(%s))", inner, inner),
    sqrt        = sprintf("sign(%s) * sqrt(abs(%s))", inner, inner),
    stop(sprintf("Unknown transform '%s'.", tr), call. = FALSE)
  )
  sprintf("I(%s)", wrap)
}

#' Plan a derivation without computing it
#'
#' @description
#' Returns the candidate inventory that [derive_candidates()] would build from
#' the same arguments: one row per candidate, with its name, readable
#' expression, parents, operator, family and — optionally — an R formula term.
#' No derived column is computed, so this is cheap even when the expansion
#' itself is not.
#'
#' @details
#' Use it to answer three questions before committing to a search: how many
#' candidates there are, whether a particular composite is in the search space
#' at all, and what the columns are called.
#'
#' ## What it does not promise
#'
#' Names are made unique exactly as [derive_candidates()] makes them unique,
#' but [derive_candidates()] then drops columns that are entirely undefined,
#' that fall below `min_coverage`, or that merely restate an earlier column's
#' ordering. The plan is therefore an upper bound: every column the derivation
#' returns is in the plan, and the plan may also contain candidates the
#' derivation discarded. The count is exact when nothing is dropped, which is
#' the case a caller is usually planning around.
#'
#' ## The formula term
#'
#' `term` is the candidate as a vectorised R expression, suitable for
#' `stats::lm(y ~ term, data = ...)` once the term is spliced into a formula,
#' or for building a design matrix by hand. Since 1.0.5 it includes the
#' rescaling recorded in `transform` (up to 1.0.4 a `"log"`-rescaled
#' candidate's term still said `I(A / B)`, so a model and the screened column
#' were different variables), and it wraps non-syntactic column names such as
#' `Lymphocyte count` in backticks. Set `term = FALSE` to skip it.
#'
#' @param x A `IcareStat` object, or a data.frame of numeric indicators.
#' @param arity Integer, `2L` (pairs) or `3L` (triples).
#' @param ops Operator selection, as documented for [derive_candidates()].
#'   All presets enumerate every distinct argument-role assignment since
#'   1.0.5; `"scale_free"` selects the unit-invariant subset.
#' @param transforms Monotone rescalings, as for [derive_candidates()].
#'   `"log"` / `"sqrt"` are deprecated aliases and appear in the plan under
#'   their canonical names `signed_log` / `signed_sqrt`.
#' @param ordered Logical. Brute-force every ordering of every combination.
#' @param term Logical. Include the `term` column.
#' @param drop_constant Logical. Drop constant indicators first.
#' @param verbose Logical. Report what the constraints removed.
#'
#' @return A data.frame with columns `name`, `expr`, `op`, `family`,
#'   `parents`, `n_parents`, `transform` and `term`, carrying a `design`
#'   attribute with the counts.
#'
#' @seealso [derive_candidates()] to build the columns,
#'   [apply_derived()] to rebuild one for a new sample.
#'
#' @export
#'
#' @examples
#' x <- data.frame(neu = rnorm(50, 5), lym = rnorm(50, 2), plt = rnorm(50, 250))
#'
#' ## what a pair screen would contain, before computing anything
#' plan <- derive_plan(x, arity = 2L, ops = "basic")
#' head(plan[, c("name", "expr", "term")])
#'
#' ## a triple search is planned just as cheaply
#' nrow(derive_plan(x, arity = 3L, ops = "plus"))
#'
#' ## which candidate will carry a known composite
#' plan$term[plan$expr == "PLT x NEU / LYM"]
derive_plan <- function(x, arity = 2L, ops = "core", transforms = "identity",
                        ordered = FALSE, term = TRUE,
                        drop_constant = TRUE, verbose = FALSE) {
  prep <- .prepare_derivation(x, arity, ops, transforms, ordered,
                              drop_constant, verbose)
  recipes <- .candidate_recipes(prep$mat, prep$cmb, prep$selected,
                                prep$perms_by_op, prep$transforms)
  nm <- vapply(recipes, function(r) r$name, character(1))
  out <- data.frame(
    name      = make.unique(nm),
    expr      = vapply(recipes, function(r) r$expr, character(1)),
    op        = vapply(recipes, function(r) r$op$name, character(1)),
    family    = vapply(recipes, function(r) r$op$family, character(1)),
    parents   = vapply(recipes, function(r) paste(r$vars, collapse = " + "),
                       character(1)),
    n_parents = prep$arity,
    transform = vapply(recipes, function(r) r$transform, character(1)),
    stringsAsFactors = FALSE
  )
  if (term) out$term <- vapply(recipes, .r_term, character(1))

  attr(out, "design") <- list(
    n_indicators        = prep$p,
    n_combinations      = ncol(prep$cmb),
    n_operators         = length(prep$selected),
    n_role_assignments  = sum(lengths(prep$perms_by_op)),
    n_transforms        = length(prep$transforms),
    n_candidates        = nrow(out),
    arity               = prep$arity,
    ops                 = ops,
    transforms          = prep$transforms,
    bytes               = length(recipes) * nrow(prep$mat) * 8
  )
  out
}

#' Compute named composites for new samples
#'
#' @description
#' Rebuilds derived indicators for samples that were not part of the cohort
#' they were screened on, using nothing but the provenance ledger and the new
#' measurements. This is the point of restricting the catalogue to closed
#' forms: a rule of the form "MPV / PDW above 2" has to mean the same thing for
#' next week's patient as it did for the 591 samples it was chosen on, and this
#' function is how that is made operational instead of merely asserted.
#'
#' @details
#' Only the ledger is used — the operator and the parent values. The result
#' does not depend on `newdata`'s other rows: computing one row of a large
#' matrix and computing that row alone give the same answer. Positions where
#' an operator is undefined (a zero divisor, a logarithm of a non-positive
#' value) come back as `NA`, exactly as they do during derivation.
#'
#' **One cohort-derived scalar travels with the candidate since 1.0.5.** The
#' relative domain guard (see [derive_candidates()]'s `guard`) resolves to an
#' absolute limit that is stored in the ledger and reapplied here, so a value
#' that was clipped in the derivation is clipped for a new patient too. It is
#' a threshold, not a fitted parameter: it does not centre, scale or rank the
#' new data. `guard = Inf` in [derive_candidates()] removes even this scalar
#' and restores a strictly closed form.
#'
#' A parent measurement that is absent from `newdata` is an error naming the
#' column, not a silent `NA`: a composite quietly computed from the wrong
#' inputs is worse than one that refuses to compute.
#'
#' @param newdata A data.frame or matrix of new samples, one row per sample,
#'   holding the **original** indicators the candidate was built from.
#' @param x A `IcareStat` object with derived indicators, or the result of
#'   [derive_candidates()], i.e. whatever carries the ledger.
#' @param names Character vector of derived indicators to compute. `NULL`
#'   (the default) computes every candidate in the ledger.
#'
#' @return A data.frame with one column per requested indicator, row order
#'   following `newdata`, carrying the matching ledger entries as its
#'   `"ledger"` attribute.
#'
#' @seealso [derive_plan()], [explain_derived()]
#'
#' @export
#'
#' @examples
#' set.seed(1)
#' x <- data.frame(neu = rnorm(60, 5), lym = rnorm(60, 2))
#' d <- derive_candidates(x, ops = c("ratio", "harmonic_mean"), verbose = FALSE)
#' r <- rank_derived(d, as.integer(x$neu / x$lym > 2.5))
#'
#' ## the winner, recomputed for a single new patient
#' explain_derived(d, r$name[1])
#' apply_derived(data.frame(neu = 9.4, lym = 0.9), d, r$name[1])
#'
#' ## and for a batch, where each row stands alone
#' apply_derived(x[1:3, ], d, r$name[1])
apply_derived <- function(newdata, x, names = NULL) {
  led <- .get_ledger(x)
  if (length(led) == 0L) {
    stop(paste0("`x` carries no provenance ledger, so there is nothing to ",
                "rebuild. Pass the result of derive_candidates()."),
         call. = FALSE)
  }
  led_names <- vapply(led, function(z) z$name, character(1))
  if (is.null(names)) names <- led_names
  names <- as.character(names)
  miss <- setdiff(names, led_names)
  if (length(miss)) {
    stop(sprintf("No derived indicator named %s.",
                 paste(sprintf("'%s'", miss), collapse = ", ")), call. = FALSE)
  }

  d <- as.data.frame(newdata, stringsAsFactors = FALSE)
  ops <- .op_catalogue()
  idx <- match(names, led_names)
  out <- vector("list", length(names))

  for (k in seq_along(names)) {
    e <- led[[idx[k]]]
    op <- ops[[e$op]]
    if (is.null(op)) {
      stop(sprintf("Operator '%s' is not in the catalogue.", e$op),
           call. = FALSE)
    }
    absent <- setdiff(e$vars, names(d))
    if (length(absent)) {
      stop(sprintf("`newdata` is missing the parent indicator(s) %s, needed by '%s'.",
                   paste(sprintf("'%s'", absent), collapse = ", "), names[k]),
           call. = FALSE)
    }
    args <- lapply(e$vars, function(v) as.numeric(d[[v]]))
    ok <- do.call(op$valid, unname(args))
    raw <- rep(NA_real_, nrow(d))
    if (any(ok)) {
      raw[ok] <- suppressWarnings(do.call(op$fn, lapply(args, `[`, ok)))
    }
    raw[!is.finite(raw)] <- NA_real_
    ## Reuse the cohort's relative guard limit, so one new patient is scored
    ## by exactly the same rule as the rows the candidate was derived on.
    lim <- if (is.null(e$guard_limit)) Inf else e$guard_limit
    if (is.finite(lim)) {
      raw[is.finite(raw) & abs(raw) > lim] <- NA_real_
    }
    tr <- if (is.null(e$transform)) "identity" else e$transform
    out[[k]] <- .apply_transform(raw, tr)
  }

  out <- as.data.frame(out, check.names = FALSE)
  names(out) <- names
  if (!is.null(rownames(d))) rownames(out) <- rownames(d)
  attr(out, "ledger") <- led[idx]
  out
}
