#' Operator catalogue
#'
#' @description
#' Every derived indicator is produced by an *operator*, a small descriptor
#' that bundles five things:
#'
#' - `fn`     — how to compute it from its parent indicators;
#' - `expr`   — how to describe it in a form a clinician can read;
#' - `valid`  — where it is mathematically defined;
#' - `family` — which geometric equivalence class it belongs to;
#' - `tier`   — which of the three preset groups it belongs to.
#'
#' Bundling `valid` with `fn` is what keeps the engine honest: rather than
#' producing `Inf` or `NaN` from a zero denominator and letting those
#' values quietly corrupt a downstream model, undefined positions are
#' returned as `NA` at the point of creation.
#'
#' @details
#' ## Why operators carry a family
#'
#' The area under the ROC curve is a rank statistic, so it is invariant to any
#' strictly increasing transformation of a score. That single fact means a
#' large family of apparently different formulas are, for the purpose of
#' screening, **the same indicator wearing different clothes**. Writing
#' the ratio r = A/B, all of the following are strictly monotone functions of `r`
#' over the positive domain and therefore share one AUC exactly:
#'
#' - `A / B`
#' - `log(A / B)`
#' - `(A - B) / (A + B)`     equals `(r - 1) / (r + 1)`
#' - `A / (A + B)`           equals r / (1 + r)
#'
#' Generating all four triples the candidate count while adding no new
#' information, and because multiplicity correction scales with the number of
#' candidates, it actively makes the genuine discoveries harder to surface.
#'
#' Each family nominates one `core` representative. Use `ops = "advanced"` when
#' the goal is screening, so the candidate budget is spent on structurally
#' distinct geometries. Use `ops = "all"` when the output feeds a
#' scale-sensitive model: monotone rescaling is irrelevant to a single-variable
#' AUC but is not irrelevant to a linear model, where `log(A / B)` and `A / B`
#' behave very differently.
#'
#' ## Three preset groups
#'
#' `ops` accepts three progressive presets instead of a hand-written list:
#'
#' - `"basic"`    — the handful of composites that recur in the clinical
#'   literature and follow directly from the four arithmetic operations:
#'   `A / B`, `B / A`, `A + B`, `A - B`, `A x B`, together with their
#'   three-variable counterparts `A x B / C` (the SII / SIRI shape),
#'   `(A + B) / C`, `A + B + C` and `A x B x C`.
#' - `"advanced"` — the `basic` group plus one representative of every
#'   further geometric family: absolute and normalised contrasts, harmonic
#'   and contraharmonic means, Euclidean distance, angles, extrema and
#'   powers. This is the default screen.
#' - `"plus"`    — the `advanced` group plus the second-order forms listed
#'   below, each enumerated over every distinct assignment of indicators to
#'   argument roles.
#' - `"all"`     — every operator in the catalogue, including the monotone
#'   rescalings that share an AUC with their family representative. Since
#'   1.0.5 *every* preset enumerates all mathematically distinct argument
#'   roles; `"all"` no longer differs from `"advanced"` in that respect.
#' - `"scale_free"` — (1.0.5) only the operators whose ordering is invariant
#'   to each indicator's own unit conversion. See [derive_candidates()].
#'
#' ## Every operator is a closed form
#'
#' A derived indicator is a function of the indicators in **that one sample**
#' and of nothing else. No operator estimates a centre, a spread or a
#' regression coefficient from the cohort; none needs a reference range or a
#' training step; none treats a sample differently according to which other
#' samples happen to accompany it. The practical consequence is the one that
#' matters: a column built by [derive_candidates()] can be recomputed for a
#' single new patient from that patient's own values alone, and a rule of the
#' form "MPV / PDW above 2" stays the same rule in every cohort.
#'
#' This is a deliberate restriction on the catalogue rather than an accident
#' of it. Forms that look attractive on paper -- an indicator's distance from
#' the cohort median, a product of two indicators each centred on the cohort
#' mean, the part of an interaction that survives its main effects -- all fail
#' the test, because their definition, and therefore their value for a given
#' patient, changes when the cohort changes. They are not offered.
#'
#' ## The plus geometries
#'
#' `basic` and `advanced` between them supply one representative of every
#' family that is **first order** in each argument: sums, contrasts, ratios
#' and products of two or three indicators, together with a handful of
#' non-monotone functions of `A - B` or `A / B` (`abs_difference`,
#' `normalized_abs_diff`, `gmean_over_amean`, `maxmin_ratio`). What they do
#' not contain is any form that is **second order** in an individual
#' indicator -- a square. That gap leaves out ordinary clinical shapes:
#'
#' - **the imbalance weighted by the total**, `A^2 - B^2 = (A - B)(A + B)`.
#'   A plain contrast cannot distinguish a large gap between two large values
#'   from the same gap between two small ones. It is a saddle, so it is not
#'   monotone in either argument and no first-order form reproduces its
#'   ordering.
#' - **an indicator against the square of another**, `A^2 / B`. A ratio
#'   weighs both indicators equally; `A^2 / B` weighs one twice, which is the
#'   difference between one marker being proportionally and
#'   disproportionately out of line with another.
#' - **a square against a level**, `A^2 x B`. The polynomial interaction term
#'   of degree two in two variables, which is what a model formula writes as
#'   `I(A^2):B`. It is not a rescaling of either `A x B` or `A^2 / B`: the two
#'   variables carry different powers, so the iso-lines differ in shape.
#' - **the same weighting extended to three indicators**, `A^2 / (B x C)`,
#'   `A^2 / (B + C)` and `A^2 x B / C`, the last being the classic
#'   product-over-divisor shape with one factor squared.
#' - **a contrast gated by a third indicator**, `A x (B - C)`: a ratio-like
#'   balance that is amplified or cancelled by the level of something else.
#'   Sign and magnitude both carry information, so it is neither a burden
#'   score nor a ratio.
#' - **the three-indicator contraharmonic mean**,
#'   `(A^2 + B^2 + C^2) / (A + B + C)`: the natural generalisation of the
#'   two-indicator form, sitting between the arithmetic mean and the maximum
#'   and responding to how concentrated the burden is rather than only to how
#'   large it is.
#'
#' Being second order, `A^2 / B` and `B^2 / A` are genuinely different
#' composites, as are the three ways of choosing which indicator carries the
#' square in a triple, so every `plus` operator enumerates all of its distinct
#' argument-role assignments even when the rest of the catalogue does not.
#' The group is outside the default screen for that reason alone -- it widens
#' the candidate count and therefore the multiplicity burden -- and not
#' because it needs anything beyond the sample's own values. Reach for
#' `ops = "plus"` once a first-order screen has been run and you want to know
#' whether a second-order form does better.
#'
#' ## Argument roles, not blind permutations
#'
#' A combination is an unordered set of indicators, but most operators are not
#' symmetric in their arguments: `A x B / C` and `A x C / B` are different
#' composites built from the same three indicators. Enumerating only the
#' combination therefore throws away most of what `arity = 3L` can express,
#' while enumerating all `arity!` permutations wastes most of its effort —
#' swapping the two factors of `A x B / C` changes nothing.
#'
#' Each operator therefore declares a symmetry class in `sym`, and the engine
#' enumerates representatives of the distinct role assignments only:
#'
#' - `sym`  — fully symmetric (`A + B`, `max(A, B)`): one assignment;
#' - `anti` — swapping arguments only reverses the ordering
#'   (`A - B`, `A / B`): one assignment, since the reversed form carries
#'   the complementary AUC and no new information;
#' - `slot` — one argument occupies a distinguished role, the rest are
#'   interchangeable (`A x B / C`, `A / (B + C)`): `arity` assignments;
#' - `full` — every argument plays a distinct role (`A x B / (B + C)`):
#'   `arity!` assignments.
#'
#' Passing `ordered = TRUE` overrides this and brute-forces all `arity!`
#' permutations of every operator, which is occasionally useful for checking
#' but redundant in practice.
#'
#' **1.0.5 correction.** Before 1.0.5 this enumeration was applied only to
#' `ops = "all"` and to operators declaring `roles = "all"`; the default
#' presets kept one canonical assignment for every `slot` operator. That
#' contradicted the paragraph above and dropped `A x C / B` and `B x C / A`
#' from the default triple screen. All presets now use `.op_perms()`.
#'
#' @name operators
#' @keywords internal
NULL

.op_env <- new.env(parent = emptyenv())

#' The operator catalogue, built once per session
#'
#' The catalogue is a few thousand closures and vectors, so it is assembled on
#' first use rather than at load time. Every function that needs it must come
#' through here: reading `.op_env$ops` directly returns `NULL` until something
#' else has happened to build it, which is a failure that depends on the order
#' the user calls things in and is therefore invisible in testing but fatal in
#' the first minute of a real session.
#'
#' @return A named list of operator descriptors, keyed by operator name.
#' @keywords internal
.op_catalogue <- function() {
  if (is.null(.op_env$ops)) {
    op_list <- .build_ops()
    names(op_list) <- vapply(op_list, function(o) o$name, character(1))
    .op_env$ops <- op_list
  }
  .op_env$ops
}

#' Build the operator catalogue
#'
#' @return A named list of operator descriptors.
#' @keywords internal
.build_ops <- function() {
  fin2 <- function(a, b) is.finite(a) & is.finite(b)
  fin3 <- function(a, b, c) is.finite(a) & is.finite(b) & is.finite(c)

  list(
    ## ====================================================================
    ## Binary operators
    ## ====================================================================

    ## ---- family: ratio (iso-lines are rays through the origin) ----------
    list(
      name = "ratio", arity = 2L, label = "div", family = "quotient",
      tier = "basic", core = TRUE, sym = "anti", slot = 2L,
      description = "A / B. Scale-invariant, so iso-lines are rays through the origin. The classic composite form, as in NLR.",
      fn = function(a, b) a / b,
      expr = function(a, b) sprintf("%s / %s", a, b),
      valid = function(a, b) fin2(a, b) & abs(b) > 0
    ),
    list(
      name = "log_ratio", arity = 2L, label = "logdiv", family = "quotient",
      tier = "extra", core = FALSE, sym = "anti", slot = 2L,
      description = "log(A / B). Monotone-equivalent to ratio for ranking, but symmetric around zero and better scaled for linear models.",
      fn = function(a, b) log(a / b),
      expr = function(a, b) sprintf("log(%s / %s)", a, b),
      valid = function(a, b) fin2(a, b) & a > 0 & b > 0
    ),
    list(
      name = "symmetric_ratio", arity = 2L, label = "symdiv", family = "quotient",
      tier = "extra", core = FALSE, sym = "anti", slot = 2L,
      description = "(A - B) / (A + B). Monotone-equivalent to ratio, bounded in [-1, 1] and invariant to argument order.",
      fn = function(a, b) (a - b) / (a + b),
      expr = function(a, b) sprintf("(%s - %s) / (%s + %s)", a, b, a, b),
      valid = function(a, b) fin2(a, b) & abs(a + b) > 0
    ),
    list(
      name = "proportion", arity = 2L, label = "prop", family = "quotient",
      tier = "extra", core = FALSE, sym = "anti", slot = 1L,
      description = "A / (A + B). Monotone-equivalent to ratio, expressed as a share in [0, 1].",
      fn = function(a, b) a / (a + b),
      expr = function(a, b) sprintf("%s / (%s + %s)", a, a, b),
      valid = function(a, b) fin2(a, b) & abs(a + b) > 0
    ),
    list(
      name = "normalized_abs_diff", arity = 2L, label = "normabsdiff",
      family = "norm_contrast", tier = "advanced", core = TRUE, sym = "sym",
      slot = 2L,
      description = "|A - B| / (A + B). A scale-free imbalance index: unlike abs_difference it is invariant to the size of the two indicators, depending only on how far apart they are relative to their sum.",
      fn = function(a, b) abs(a - b) / (a + b),
      expr = function(a, b) sprintf("|%s - %s| / (%s + %s)", a, b, a, b),
      valid = function(a, b) fin2(a, b) & abs(a + b) > 0
    ),

    ## ---- family: quotient_rev (reverse ordering of the quotient family) --
    list(
      name = "inverse_ratio", arity = 2L, label = "invdiv", family = "quotient_rev",
      tier = "basic", core = TRUE, sym = "anti", slot = 2L,
      description = "B / A. Carries the same discriminative content as ratio with the direction reversed; kept because B over A is sometimes the natural phrasing, and because it is defined wherever A is non-zero rather than wherever B is.",
      fn = function(a, b) b / a,
      expr = function(a, b) sprintf("%s / %s", b, a),
      valid = function(a, b) fin2(a, b) & abs(a) > 0
    ),

    ## ---- family: product (iso-lines are rectangular hyperbolas) --------
    list(
      name = "product", arity = 2L, label = "mul", family = "multiplicative",
      tier = "basic", core = TRUE, sym = "sym", slot = 2L,
      description = "A x B. An interaction-style term; iso-lines are hyperbolas, unlike the rays of a ratio.",
      fn = function(a, b) a * b,
      expr = function(a, b) sprintf("%s x %s", a, b),
      valid = function(a, b) fin2(a, b)
    ),
    list(
      name = "geometric_mean", arity = 2L, label = "geom", family = "multiplicative",
      tier = "extra", core = FALSE, sym = "sym", slot = 2L,
      description = "sqrt(A x B). Monotone-equivalent to product, on the scale of the original indicators.",
      fn = function(a, b) sqrt(a * b),
      expr = function(a, b) sprintf("sqrt(%s x %s)", a, b),
      valid = function(a, b) fin2(a, b) & a >= 0 & b >= 0
    ),
    list(
      name = "log_product", arity = 2L, label = "logmul", family = "multiplicative",
      tier = "extra", core = FALSE, sym = "sym", slot = 2L,
      description = "log(A x B) = log A + log B. Monotone-equivalent to product for ranking; additive and scale-free for modelling.",
      fn = function(a, b) log(a * b),
      expr = function(a, b) sprintf("log(%s) + log(%s)", a, b),
      valid = function(a, b) fin2(a, b) & a > 0 & b > 0
    ),

    ## ---- family: sum (iso-lines are straight lines of slope -1) --------
    list(
      name = "sum", arity = 2L, label = "add", family = "additive",
      tier = "basic", core = TRUE, sym = "sym", slot = 2L,
      description = "A + B. A combined-burden term; linear iso-lines.",
      fn = function(a, b) a + b,
      expr = function(a, b) sprintf("%s + %s", a, b),
      valid = function(a, b) fin2(a, b)
    ),
    list(
      name = "mean", arity = 2L, label = "avg", family = "additive",
      tier = "extra", core = FALSE, sym = "sym", slot = 2L,
      description = "(A + B) / 2. Monotone-equivalent to sum, on the scale of the original indicators.",
      fn = function(a, b) (a + b) / 2,
      expr = function(a, b) sprintf("(%s + %s) / 2", a, b),
      valid = function(a, b) fin2(a, b)
    ),
    list(
      name = "log_sum", arity = 2L, label = "logadd", family = "additive",
      tier = "extra", core = FALSE, sym = "sym", slot = 2L,
      description = "log(A + B). Monotone-equivalent to sum over the positive domain; compresses heavy right tails.",
      fn = function(a, b) log(a + b),
      expr = function(a, b) sprintf("log(%s + %s)", a, b),
      valid = function(a, b) fin2(a, b) & (a + b) > 0
    ),

    ## ---- family: difference (iso-lines are straight lines of slope +1) --
    list(
      name = "difference", arity = 2L, label = "sub", family = "contrast",
      tier = "basic", core = TRUE, sym = "anti", slot = 2L,
      description = "A - B. A signed discrepancy term; linear iso-lines of opposite orientation to sum.",
      fn = function(a, b) a - b,
      expr = function(a, b) sprintf("%s - %s", a, b),
      valid = function(a, b) fin2(a, b)
    ),

    ## ---- family: abs_difference (V-shaped iso-lines) --------------------
    list(
      name = "abs_difference", arity = 2L, label = "absdiff",
      family = "abs_contrast", tier = "advanced", core = TRUE, sym = "sym",
      slot = 2L,
      description = "|A - B|. Structurally distinct from difference: it is not monotone in A - B, so it ranks samples differently and can separate cases that a signed difference cannot.",
      fn = function(a, b) abs(a - b),
      expr = function(a, b) sprintf("|%s - %s|", a, b),
      valid = function(a, b) fin2(a, b)
    ),

    ## ---- family: harmonic (reciprocal-mean) ----------------------------
    list(
      name = "harmonic_mean", arity = 2L, label = "harm", family = "harmonic",
      tier = "advanced", core = TRUE, sym = "sym", slot = 2L,
      description = "2AB / (A + B). Dominated by the smaller of the two indicators, giving a geometry distinct from both product and ratio.",
      fn = function(a, b) 2 * a * b / (a + b),
      expr = function(a, b) sprintf("2 x %s x %s / (%s + %s)", a, b, a, b),
      valid = function(a, b) fin2(a, b) & abs(a + b) > 0
    ),

    ## ---- family: contraharmonic -----------------------------------------
    list(
      name = "contraharmonic_mean", arity = 2L, label = "charm",
      family = "contraharmonic", tier = "advanced", core = TRUE, sym = "sym",
      slot = 2L,
      description = "(A^2 + B^2) / (A + B). The counterpart of the harmonic mean: dominated by the larger indicator. It sits between the arithmetic mean and max, a region no other family in the catalogue covers.",
      fn = function(a, b) (a^2 + b^2) / (a + b),
      expr = function(a, b) sprintf("(%s^2 + %s^2) / (%s + %s)", a, b, a, b),
      valid = function(a, b) fin2(a, b) & abs(a + b) > 0
    ),

    ## ---- family: norm_contrast (geometric mean over arithmetic mean) -----
    ## Monotone-equivalent to normalized_abs_diff: writing
    ## t = |A - B| / (A + B), this equals sqrt(1 - t^2), a strictly
    ## decreasing function of t. It is the same ordering inverted, kept as a
    ## separate column only because it is bounded and directly interpretable
    ## as "how evenly matched the two indicators are".
    list(
      name = "gmean_over_amean", arity = 2L, label = "geomdivavg",
      family = "norm_contrast", tier = "extra", core = FALSE, sym = "sym",
      slot = 2L,
      description = "sqrt(A x B) / ((A + B) / 2). Bounded in [0, 1] and equal to 1 only when A = B, so it measures how evenly the two indicators are matched rather than how far apart they are.",
      fn = function(a, b) sqrt(a * b) / ((a + b) / 2),
      expr = function(a, b) sprintf("sqrt(%s x %s) / ((%s + %s) / 2)", a, b, a, b),
      valid = function(a, b) fin2(a, b) & a >= 0 & b >= 0
    ),

    ## ---- family: radial (circular iso-lines) ------------------------
    list(
      name = "euclidean", arity = 2L, label = "eucl", family = "radial",
      tier = "advanced", core = TRUE, sym = "sym", slot = 2L,
      description = "sqrt(A^2 + B^2). Distance from the origin; circular iso-lines give a geometry no affine or ratio form reproduces.",
      fn = function(a, b) sqrt(a^2 + b^2),
      expr = function(a, b) sprintf("sqrt(%s^2 + %s^2)", a, b),
      valid = function(a, b) fin2(a, b)
    ),

    ## ---- family: angular (angle-like, scale-free) ----------------------
    list(
      name = "angular_diff", arity = 2L, label = "angdiff", family = "angular",
      tier = "advanced", core = TRUE, sym = "anti", slot = 2L,
      description = "(A - B) / sqrt(A^2 + B^2). A smooth angle-like function of the pair. On strictly positive data it collapses onto the quotient family, since there it depends only on the angle and is monotone in A / B; it earns its place only where indicators may be negative or zero, because a plain ratio diverges near the origin and this does not.",
      fn = function(a, b) (a - b) / sqrt(a^2 + b^2),
      expr = function(a, b) sprintf("(%s - %s) / sqrt(%s^2 + %s^2)", a, b, a, b),
      valid = function(a, b) fin2(a, b) & sqrt(a^2 + b^2) > 0
    ),

    ## ---- family: maxmin (piecewise-linear iso-lines) -------------------
    list(
      name = "pmax_pair", arity = 2L, label = "pmax", family = "extreme",
      tier = "advanced", core = TRUE, sym = "sym", slot = 2L,
      description = "max(A, B). Selects the dominant indicator; piecewise-linear iso-lines with a kink on the diagonal.",
      fn = function(a, b) pmax(a, b),
      expr = function(a, b) sprintf("max(%s, %s)", a, b),
      valid = function(a, b) fin2(a, b)
    ),
    list(
      name = "pmin_pair", arity = 2L, label = "pmin", family = "extreme",
      tier = "extra", core = FALSE, sym = "sym", slot = 2L,
      description = "min(A, B). The complementary selection; distinct from pmax but correlated with it.",
      fn = function(a, b) pmin(a, b),
      expr = function(a, b) sprintf("min(%s, %s)", a, b),
      valid = function(a, b) fin2(a, b)
    ),
    list(
      name = "maxmin_ratio", arity = 2L, label = "maxdivmin",
      family = "extreme", tier = "extra", core = FALSE, sym = "sym",
      slot = 2L,
      description = "max(A, B) / min(A, B). A scale-free imbalance index, monotone in neither A / B alone.",
      fn = function(a, b) pmax(a, b) / pmin(a, b),
      expr = function(a, b) sprintf("max(%s, %s) / min(%s, %s)", a, b, a, b),
      valid = function(a, b) fin2(a, b) & abs(pmin(a, b)) > 0
    ),

    ## ---- family: exponential (exponential, genuinely non-linear) -------------
    list(
      name = "power", arity = 2L, label = "pow", family = "exponential",
      tier = "extra", core = FALSE, sym = "full", slot = 2L,
      description = "A ^ B. Defined for positive A; produces curvature no polynomial of low degree reproduces. 1.0.5: moved out of the default screen. Scaling A by c turns a^b into c^b * a^b with b itself a variable, so this is not even a monotone reparametrisation of the same score: its AUC changes with the unit of A and values overflow to 1e99. Use it only on explicitly pre-scaled inputs, e.g. after a signed log transform, and never as a screening default.",
      fn = function(a, b) a^b,
      expr = function(a, b) sprintf("%s ^ %s", a, b),
      valid = function(a, b) fin2(a, b) & a > 0
    ),

    ## ====================================================================
    ## Ternary operators
    ## ====================================================================

    ## ---- family: muldiv (the SII / SIRI shape) ------------------------
    list(
      name = "composite_ratio", arity = 3L, label = "muldiv", family = "composite",
      tier = "basic", core = TRUE, sym = "slot", slot = 3L,
      description = "A x B / C. This is the form behind SII (platelet x neutrophil / lymphocyte) and SIRI. The two factors are interchangeable, so choosing which indicator is the divisor is the only real freedom: three distinct composites per triple.",
      fn = function(a, b, c) a * b / c,
      expr = function(a, b, c) sprintf("%s x %s / %s", a, b, c),
      valid = function(a, b, c) fin3(a, b, c) & abs(c) > 0
    ),
    list(
      name = "product_over_pair", arity = 3L, label = "muldivsum",
      family = "composite", tier = "extra", core = FALSE, sym = "full",
      slot = 3L,
      description = "A x B / (B + C): a product tempered by the other two indicators. All three arguments play different roles (numerator-only, shared, denominator-only), so all six assignments are enumerated.",
      fn = function(a, b, c) a * b / (b + c),
      expr = function(a, b, c) sprintf("%s x %s / (%s + %s)", a, b, b, c),
      valid = function(a, b, c) fin3(a, b, c) & abs(b + c) > 0
    ),

    ## ---- family: relative (two indicators against a reference) -----------
    list(
      name = "pair_over_third", arity = 3L, label = "adddiv", family = "relative",
      tier = "basic", core = TRUE, sym = "slot", slot = 3L,
      description = "(A + B) / C: the combined burden of two indicators relative to a third. Choosing the reference gives three distinct composites per triple.",
      fn = function(a, b, c) (a + b) / c,
      expr = function(a, b, c) sprintf("(%s + %s) / %s", a, b, c),
      valid = function(a, b, c) fin3(a, b, c) & abs(c) > 0
    ),

    ## ---- family: solo_over_pair (one against the other two) --------------
    ## Distinct from `relative`, with which earlier versions wrongly shared a
    ## family: (A + B) / C and A / (B + C) are not monotone functions of
    ## one another, so collapsing them into one family silently dropped the
    ## second form from the default screen.
    list(
      name = "single_over_pair", arity = 3L, label = "divadd",
      family = "solo_over_pair", tier = "advanced", core = TRUE, sym = "slot",
      slot = 1L,
      description = "A / (B + C): one indicator measured against the sum of the other two. Choosing the numerator gives three distinct composites per triple.",
      fn = function(a, b, c) a / (b + c),
      expr = function(a, b, c) sprintf("%s / (%s + %s)", a, b, c),
      valid = function(a, b, c) fin3(a, b, c) & abs(b + c) > 0
    ),

    ## ---- family: share (share of one indicator within a triple) -------
    list(
      name = "triple_proportion", arity = 3L, label = "tprop",
      family = "share", tier = "advanced", core = TRUE, sym = "slot",
      slot = 1L,
      description = "A / (A + B + C): the share of A within the triple, bounded in [0, 1] for non-negative inputs. Choosing whose share is taken gives three distinct composites per triple.",
      fn = function(a, b, c) a / (a + b + c),
      expr = function(a, b, c) sprintf("%s / (%s + %s + %s)", a, a, b, c),
      valid = function(a, b, c) fin3(a, b, c) & abs(a + b + c) > 0
    ),

    ## ---- family: reciprocal (one against the product of the others) ----
    list(
      name = "single_over_product", arity = 3L, label = "divmul",
      family = "reciprocal", tier = "advanced", core = TRUE, sym = "slot",
      slot = 1L,
      description = "A / (B x C): one indicator measured against the joint product of the other two, the mirror image of the SII shape. Choosing the numerator gives three distinct composites per triple.",
      fn = function(a, b, c) a / (b * c),
      expr = function(a, b, c) sprintf("%s / (%s x %s)", a, b, c),
      valid = function(a, b, c) fin3(a, b, c) & abs(b * c) > 0
    ),

    ## ---- family: triple_sum -------------------------------------------
    list(
      name = "triple_sum", arity = 3L, label = "tadd", family = "aggregate",
      tier = "basic", core = TRUE, sym = "sym", slot = 3L,
      description = "A + B + C.",
      fn = function(a, b, c) a + b + c,
      expr = function(a, b, c) sprintf("%s + %s + %s", a, b, c),
      valid = function(a, b, c) fin3(a, b, c)
    ),
    list(
      name = "triple_mean", arity = 3L, label = "tavg", family = "aggregate",
      tier = "extra", core = FALSE, sym = "sym", slot = 3L,
      description = "(A + B + C) / 3. Monotone-equivalent to triple_sum, on the scale of the original indicators.",
      fn = function(a, b, c) (a + b + c) / 3,
      expr = function(a, b, c) sprintf("(%s + %s + %s) / 3", a, b, c),
      valid = function(a, b, c) fin3(a, b, c)
    ),

    ## ---- family: triple_product ---------------------------------------
    list(
      name = "triple_product", arity = 3L, label = "tmul",
      family = "joint", tier = "basic", core = TRUE, sym = "sym", slot = 3L,
      description = "A x B x C.",
      fn = function(a, b, c) a * b * c,
      expr = function(a, b, c) sprintf("%s x %s x %s", a, b, c),
      valid = function(a, b, c) fin3(a, b, c)
    ),
    list(
      name = "triple_geometric", arity = 3L, label = "tgeom",
      family = "joint", tier = "extra", core = FALSE, sym = "sym",
      slot = 3L,
      description = "(A x B x C)^(1/3). Monotone-equivalent to triple_product, on the scale of the original indicators.",
      fn = function(a, b, c) (a * b * c)^(1/3),
      expr = function(a, b, c) sprintf("(%s x %s x %s)^(1/3)", a, b, c),
      valid = function(a, b, c) fin3(a, b, c) & a >= 0 & b >= 0 & c >= 0
    ),
    list(
      name = "product_over_total", arity = 3L, label = "tmuldivtadd",
      family = "joint_norm", tier = "advanced", core = TRUE, sym = "sym",
      slot = 3L,
      description = "A x B x C / (A + B + C): the joint product damped by the total burden, a second-order shape the plain product cannot express.",
      fn = function(a, b, c) a * b * c / (a + b + c),
      expr = function(a, b, c) sprintf("%s x %s x %s / (%s + %s + %s)",
                                        a, b, c, a, b, c),
      valid = function(a, b, c) fin3(a, b, c) & abs(a + b + c) > 0
    ),

    ## ---- family: triple_harmonic --------------------------------------
    list(
      name = "triple_harmonic", arity = 3L, label = "tharm",
      family = "harmonic3", tier = "advanced", core = TRUE, sym = "sym",
      slot = 3L,
      description = "3 / (1/A + 1/B + 1/C), equivalently 3ABC / (AB + BC + AC). Dominated by the smallest indicator.",
      fn = function(a, b, c) 3 * a * b * c / (a * b + b * c + a * c),
      expr = function(a, b, c) sprintf("3 x %s x %s x %s / (%s x %s + %s x %s + %s x %s)",
                                        a, b, c, a, b, b, c, a, c),
      valid = function(a, b, c) fin3(a, b, c) &
        abs(a * b + b * c + a * c) > 0
    ),

    ## ---- family: diff_over_third --------------------------------------
    list(
      name = "diff_over_third", arity = 3L, label = "subdiv",
      family = "contrast3", tier = "advanced", core = TRUE, sym = "slot",
      slot = 3L,
      description = "(A - B) / C: a normalised contrast between two indicators. Choosing the reference gives three distinct composites per triple; the reversed contrast is the complement and is not enumerated separately.",
      fn = function(a, b, c) (a - b) / c,
      expr = function(a, b, c) sprintf("(%s - %s) / %s", a, b, c),
      valid = function(a, b, c) fin3(a, b, c) & abs(c) > 0
    ),
    list(
      name = "diff_over_total", arity = 3L, label = "subdivtadd",
      family = "contrast3_norm", tier = "advanced", core = TRUE, sym = "slot",
      slot = 3L,
      description = "(A - B) / (A + B + C): the signed contrast between two indicators expressed as a fraction of the whole triple, so it is bounded and scale-free.",
      fn = function(a, b, c) (a - b) / (a + b + c),
      expr = function(a, b, c) sprintf("(%s - %s) / (%s + %s + %s)",
                                        a, b, a, b, c),
      valid = function(a, b, c) fin3(a, b, c) & abs(a + b + c) > 0
    ),

    ## ---- family: partial_ratio (two partial burdens against each other) ---
    list(
      name = "sum_ratio", arity = 3L, label = "adddivadd",
      family = "partial_ratio", tier = "advanced", core = TRUE, sym = "slot",
      slot = 2L,
      description = "(A + B) / (B + C): two overlapping burdens weighed against each other, with one indicator shared. Choosing the shared indicator gives three distinct composites per triple.",
      fn = function(a, b, c) (a + b) / (b + c),
      expr = function(a, b, c) sprintf("(%s + %s) / (%s + %s)", a, b, b, c),
      valid = function(a, b, c) fin3(a, b, c) & abs(b + c) > 0
    ),

    ## ---- family: pmax3 -------------------------------------------------
    list(
      name = "pmax_triple", arity = 3L, label = "tpmax", family = "extreme3",
      tier = "advanced", core = TRUE, sym = "sym", slot = 3L,
      description = "max(A, B, C): the dominant of the three indicators.",
      fn = function(a, b, c) pmax(a, b, c),
      expr = function(a, b, c) sprintf("max(%s, %s, %s)", a, b, c),
      valid = function(a, b, c) fin3(a, b, c)
    ),
    list(
      name = "pmin_triple", arity = 3L, label = "tpmin", family = "extreme3",
      tier = "extra", core = FALSE, sym = "sym", slot = 3L,
      description = "min(A, B, C): the limiting of the three indicators.",
      fn = function(a, b, c) pmin(a, b, c),
      expr = function(a, b, c) sprintf("min(%s, %s, %s)", a, b, c),
      valid = function(a, b, c) fin3(a, b, c)
    ),

    ## ====================================================================
    ## Plus operators: second-order forms
    ##
    ## Everything above is first order in each of its arguments; here one
    ## indicator enters squared. These are still closed forms -- `fn` sees the
    ## parent values for a single sample and nothing else -- so no constant is
    ## estimated from the cohort and a value can be recomputed for one new
    ## patient from that patient's own measurements.
    ## ====================================================================

    ## ---- family: quadratic_contrast (imbalance weighted by the total) ----
    list(
      name = "square_difference", arity = 2L, label = "sqsub",
      family = "quadratic_contrast",
      tier = "plus", core = FALSE, roles = "all", sym = "anti", slot = 2L,
      description = "A^2 - B^2 = (A - B)(A + B). The signed imbalance between two indicators weighted by their total, so the same absolute gap counts for more when both values are large. A saddle: not monotone in either argument, and no first-order form reproduces its ordering.",
      fn = function(a, b) a^2 - b^2,
      expr = function(a, b) sprintf("%s^2 - %s^2", a, b),
      valid = function(a, b) fin2(a, b)
    ),

    ## ---- family: quadratic_quotient (one indicator weighed twice) --------
    list(
      name = "square_over", arity = 2L, label = "sqdiv",
      family = "quadratic_quotient",
      tier = "plus", core = FALSE, roles = "all", sym = "slot", slot = 2L,
      description = "A^2 / B: one indicator weighed twice against another. A / B and A^2 / B are not monotone functions of one another, so this is a distinct composite rather than a rescaling of the classic ratio. The two argument orders are different composites and both are enumerated.",
      fn = function(a, b) a^2 / b,
      expr = function(a, b) sprintf("%s^2 / %s", a, b),
      valid = function(a, b) fin2(a, b) & abs(b) > 0
    ),

    ## ---- family: quadratic_product (a square times a level) ---------------
    ## The interaction term a model formula writes as A:B when A also enters
    ## squared. It is the one polynomial shape of degree two in two variables
    ## that neither `product` (A x B) nor `square_over` (A^2 / B) can
    ## reproduce: A^2 x B and A x B^2 have different iso-lines because the
    ## two variables carry different powers, and neither is monotone in the
    ## other.
    list(
      name = "square_product", arity = 2L, label = "sqmul",
      family = "quadratic_product",
      tier = "plus", core = FALSE, roles = "all", sym = "slot", slot = 1L,
      description = "A^2 x B: the product of an indicator with the square of another, the two-variable polynomial term that is second order in one variable and first in the other. Which indicator carries the square changes the composite, so both assignments are enumerated.",
      fn = function(a, b) a^2 * b,
      expr = function(a, b) sprintf("%s^2 x %s", a, b),
      valid = function(a, b) fin2(a, b)
    ),

    ## ---- family: quadratic_reciprocal ------------------------------------
    list(
      name = "square_over_product", arity = 3L, label = "sqdivmul",
      family = "quadratic_reciprocal",
      tier = "plus", core = FALSE, roles = "all", sym = "slot", slot = 1L,
      description = "A^2 / (B x C): one indicator weighed twice against the joint product of the other two. Choosing which indicator carries the square gives three distinct composites per triple.",
      fn = function(a, b, c) a^2 / (b * c),
      expr = function(a, b, c) sprintf("%s^2 / (%s x %s)", a, b, c),
      valid = function(a, b, c) fin3(a, b, c) & abs(b * c) > 0
    ),
    list(
      name = "square_over_pair", arity = 3L, label = "sqdivadd",
      family = "quadratic_over_pair",
      tier = "plus", core = FALSE, roles = "all", sym = "slot", slot = 1L,
      description = "A^2 / (B + C): one indicator weighed twice against the combined burden of the other two. Choosing which indicator carries the square gives three distinct composites per triple.",
      fn = function(a, b, c) a^2 / (b + c),
      expr = function(a, b, c) sprintf("%s^2 / (%s + %s)", a, b, c),
      valid = function(a, b, c) fin3(a, b, c) & abs(b + c) > 0
    ),

    ## ---- family: quadratic_composite (the SII shape, one power higher) ----
    list(
      name = "square_product_over", arity = 3L, label = "sqmuldiv",
      family = "quadratic_composite",
      tier = "plus", core = FALSE, roles = "all", sym = "full", slot = 1L,
      description = "A^2 x B / C: the three-indicator composite ratio with one indicator squared, i.e. what the SII / SIRI shape becomes when one measurement is allowed to count twice. All three arguments hold distinct roles -- squared numerator, plain numerator, divisor -- so all six assignments are enumerated.",
      fn = function(a, b, c) a^2 * b / c,
      expr = function(a, b, c) sprintf("%s^2 x %s / %s", a, b, c),
      valid = function(a, b, c) fin3(a, b, c) & abs(c) > 0
    ),

    ## ---- family: crossed_contrast (a contrast gated by a third value) ----
    list(
      name = "product_diff", arity = 3L, label = "muldiff",
      family = "crossed_contrast",
      tier = "plus", core = FALSE, roles = "all", sym = "slot", slot = 1L,
      description = "A x (B - C): the balance between two indicators, amplified or cancelled by the level of a third. Sign and magnitude both carry information, so this is neither a burden score nor a ratio. Choosing which indicator does the gating gives three distinct composites per triple.",
      fn = function(a, b, c) a * (b - c),
      expr = function(a, b, c) sprintf("%s x (%s - %s)", a, b, c),
      valid = function(a, b, c) fin3(a, b, c)
    ),

    ## ---- family: contraharmonic3 (contraharmonic mean of three) ----------
    list(
      name = "quadratic_burden", arity = 3L, label = "tcharm",
      family = "contraharmonic3",
      tier = "plus", core = FALSE, roles = "all", sym = "sym", slot = 3L,
      description = "(A^2 + B^2 + C^2) / (A + B + C): the three-indicator contraharmonic mean, between the arithmetic mean and the maximum. It responds to how concentrated the burden is, which a plain sum cannot express.",
      fn = function(a, b, c) (a^2 + b^2 + c^2) / (a + b + c),
      expr = function(a, b, c) sprintf("(%s^2 + %s^2 + %s^2) / (%s + %s + %s)",
                                        a, b, c, a, b, c),
      valid = function(a, b, c) fin3(a, b, c) & abs(a + b + c) > 0
    )
  )
}

#' All permutations of `1:n`
#'
#' @param n Integer, 2 or 3.
#' @return A list of integer vectors.
#' @keywords internal
.all_perms <- function(n) {
  grid <- expand.grid(rep(list(seq_len(n)), n), KEEP.OUT.ATTRS = FALSE)
  keep <- apply(grid, 1L, function(z) !any(duplicated(z)))
  grid <- grid[keep, , drop = FALSE]
  lapply(seq_len(nrow(grid)), function(i) as.integer(unlist(grid[i, ])))
}

#' Argument-role assignments to enumerate for one operator
#'
#' @description
#' A combination of indicators is unordered, but most operators are not
#' symmetric in their arguments, so which indicator plays which role is
#' itself a modelling choice. Enumerating `arity!` permutations blindly
#' would mostly regenerate duplicates; enumerating none would silently
#' discard most of what the operator can express. Each operator therefore
#' declares a symmetry class and this function returns representatives of
#' the distinct role assignments only.
#'
#' @param arity Integer, 2 or 3.
#' @param sym Character. One of `"sym"` (fully symmetric), `"anti"`
#'   (swapping arguments only reverses the ordering, so the reversed form
#'   carries the complementary AUC and no new information), `"slot"` (one
#'   argument holds a distinguished role, the rest are interchangeable),
#'   or `"full"` (every argument plays a distinct role).
#' @param slot Integer. Which argument position is the distinguished one,
#'   used when `sym = "slot"`.
#' @param ordered Logical. If `TRUE`, override `sym` and return all
#'   `arity!` permutations.
#'
#' @return A list of integer vectors, each a permutation of `1:arity`.
#' @keywords internal
.op_perms <- function(arity, sym, slot = arity, ordered = FALSE) {
  if (isTRUE(ordered)) return(.all_perms(arity))
  switch(sym,
    sym  = list(seq_len(arity)),
    anti = list(seq_len(arity)),
    slot = {
      others <- setdiff(seq_len(arity), slot)
      lapply(seq_len(arity), function(k) {
        p <- integer(arity)
        p[slot]   <- k
        p[others] <- setdiff(seq_len(arity), k)
        p
      })
    },
    full = .all_perms(arity),
    stop("unknown symmetry class '", sym, "'", call. = FALSE)
  )
}

#' List the available derivation operators
#'
#' @description
#' Returns the operator catalogue, optionally restricted by arity or by
#' preset group. Use this to see what [derive_candidates()] will build before
#' running it, which is worth doing when the input has many indicators.
#'
#' @details
#' Operators are grouped into `family` values corresponding to classes of
#' mutual monotone equivalence: within a family every operator ranks samples
#' identically and so yields an identical univariate AUC. They are also
#' grouped into four progressive `tier` presets:
#'
#' - `"basic"`    — the composites that recur in the clinical literature;
#' - `"advanced"` — `"basic"` plus one representative of every further
#'   geometric family;
#' - `"plus"`     — `"advanced"` plus the second-order forms (`A^2 - B^2`,
#'   `A^2 / B`, `A^2 x B`, `A^2 / (B x C)`, `A^2 / (B + C)`, `A^2 x B / C`,
#'   `A x (B - C)` and the three-indicator contraharmonic mean), each
#'   enumerated over every distinct assignment of indicators to argument
#'   roles;
#' - `"extra"`    — monotone rescalings and supplementary geometries, used
#'   only by `ops = "all"`.
#'
#' `core` is `TRUE` for the `"basic"` and `"advanced"` tiers and marks one
#' representative per family. Screening with `ops = "advanced"` therefore
#' spends the candidate budget on structurally distinct geometries, while
#' `ops = "all"` is appropriate when the derived indicators will be fed to a
#' model that is sensitive to scale rather than to ranks alone.
#'
#' The `"plus"` tier holds the second-order forms (`A^2 - B^2`, `A^2 / B`,
#' `A^2 x B` and their three-indicator counterparts). They are as closed-form
#' as everything else, so the only cost of opting in is a wider candidate
#' count; see the [operators()] documentation for what they add. Use
#' [derive_plan()] to see the candidate count before paying for it.
#'
#' @param arity Integer. If `2L`, return binary operators only; if `3L`,
#'   ternary operators only. `NULL` (the default) returns everything.
#' @param core Logical. If `TRUE`, return only the core representative of
#'   each family, i.e. the `"basic"` and `"advanced"` tiers. Defaults to
#'   `FALSE`, which returns every operator.
#' @param tier Character vector. Return only operators in these tiers, one
#'   or more of `"basic"`, `"advanced"`, `"plus"`, `"extra"`. `NULL` (the
#'   default) applies no tier restriction, so `core` alone decides.
#'
#' @return A data.frame with columns `name`, `arity`, `label`, `family`,
#'   `core`, `tier`, `scale_invariant` and `description`. `scale_invariant`
#'   is `TRUE` when the operator's ordering survives an independent positive
#'   rescaling of each parent (see `.scale_free_ops()`); it is the flag that
#'   `ops = "scale_free"` selects on.
#'
#' @export
#'
#' @examples
#' derive_ops()
#' derive_ops(arity = 2L)
#' nrow(derive_ops(arity = 3L))
#'
#' ## the preset groups
#' nrow(derive_ops(tier = "basic"))
#' nrow(derive_ops(tier = "advanced"))
#'
#' ## the second-order forms
#' derive_ops(tier = "plus")[, c("name", "arity", "family")]
#'
#' ## the families show which operators are redundant for ranking
#' unique(derive_ops(arity = 2L)$family)
derive_ops <- function(arity = NULL, core = FALSE, tier = NULL) {
  ops <- .op_catalogue()
  if (!is.null(arity)) {
    arity <- as.integer(arity)
    stopifnot(arity %in% c(2L, 3L))
    ops <- Filter(function(o) identical(o$arity, arity), ops)
  }
  if (!is.null(tier)) {
    tier <- match.arg(tier, choices = c("basic", "advanced", "plus", "extra"),
                      several.ok = TRUE)
    ops <- Filter(function(o) o$tier %in% tier, ops)
  }
  if (core) ops <- Filter(function(o) isTRUE(o$core), ops)
  data.frame(
    name            = vapply(ops, function(o) o$name, character(1)),
    arity           = vapply(ops, function(o) o$arity, integer(1)),
    label           = vapply(ops, function(o) o$label, character(1)),
    family          = vapply(ops, function(o) o$family, character(1)),
    core            = vapply(ops, function(o) isTRUE(o$core), logical(1)),
    tier            = vapply(ops, function(o) o$tier, character(1)),
    scale_invariant = vapply(ops, function(o) o$name %in% .scale_free_ops(),
                              logical(1)),
    description     = vapply(ops, function(o) o$description, character(1)),
    stringsAsFactors = FALSE
  )
}
