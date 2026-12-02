#' Rank derived indicators by discriminative ability
#'
#' @description
#' Scores every derived indicator against a binary outcome and ranks them.
#' The headline metric is the area under the ROC curve (AUC), computed from
#' the Mann-Whitney statistic, so no extra modelling dependency is needed.
#'
#' @details
#' ## How the AUC and its p-value are obtained
#'
#' For a candidate score `s` and outcome `y`, the AUC equals
#'
#' \deqn{A = \frac{R_1 - n_1(n_1+1)/2}{n_1 n_0}}{%
#' A = (R1 - n1(n1+1)/2) / (n1 n0)}
#'
#' where \eqn{R_1} is the sum of ranks of `s` among outcomes with
#' \eqn{y = 1}. This is the Mann-Whitney U statistic rescaled to `[0, 1]`,
#' and it is exactly what a ROC curve integrates.
#'
#' The standard error is the DeLong estimator, which partitions the variance
#' of the U statistic into a case component and a control component,
#'
#' \deqn{V_{10}(i) = \frac{1}{n_0}\sum_j \psi(s_i, s_j), \quad
#'       V_{01}(j) = \frac{1}{n_1}\sum_i \psi(s_i, s_j)}{%
#' V10(i) = mean over controls, V01(j) = mean over cases}
#' \deqn{SE^2 = \frac{\mathrm{var}(V_{10})}{n_1} +
#'             \frac{\mathrm{var}(V_{01})}{n_0}}{%
#' SE^2 = var(V10)/n1 + var(V01)/n0}
#'
#' computed on midranks so that ties — which an ordinal measurement such as
#' PDW produces in abundance — are handled rather than approximated away.
#' The same components give the covariance between two candidates on the
#' same samples, which is what [compare_auc()] uses to test whether a
#' composite is better than the measurement it came from. `ci_low` and
#' `ci_high` are the interval from this standard error.
#'
#' Because thousands of candidates are typically screened at once, p-values
#' are adjusted by the Benjamini-Hochberg procedure.
#'
#' ## Reading the gain column
#'
#' `gain` is the candidate's AUC minus the best AUC achieved by any single
#' original indicator. It answers the question that actually motivates the
#' combination: did putting two indicators together buy anything, or is this
#' just a more complicated way of restating one of them? A derived indicator
#' with no positive gain over its own parents is hard to justify clinically,
#' however small its p-value.
#'
#' The baseline is orientation-free: an indicator is credited with the better
#' of its AUC and `1 - AUC`, because reversing a score turns a poor
#' discriminator into an equally good one the other way round. Taking the
#' larger AUC alone would let a composite claim a gain whenever one of its
#' parents happens to run low in the cases — the normal situation for a marker
#' such as PDW, which falls rather than rises in disease.
#'
#' ## Reading the coverage columns
#'
#' `p.value` tests the candidate's AUC against 0.5, which is almost never the
#' claim being made: the claim is that the composite beats the measurements it
#' was built from, and that comparison is `gain`, tested properly by
#' [compare_auc()]. `coverage` is the other caveat, and it is the one that
#' bites silently. A candidate is scored on the rows where it is defined, so a
#' composite built from a measurement that is missing in one arm is scored on
#' the other arm — on a subset that is not the cohort. `n_case`, `n_control`,
#' `coverage`, and since 1.0.5 `coverage_case` and `coverage_control`, make the
#' subset visible; `coverage_low` flags a candidate that lost more than 10% of
#' either arm, whose `p.value` must not be quoted. `min_group` refuses to
#' score a candidate whose smaller group is too small to compare anything to.
#' [derive_candidates()] can remove such candidates before they are built, via
#' `min_coverage` (use `0.9` for a manuscript).
#'
#' ## The confidence intervals are not the winner's interval
#'
#' `ci_low` / `ci_high` are Wald intervals for one **prespecified** score.
#' They are not selection-corrected intervals for the maximum of a thousand
#' correlated AUCs. On 300 pure-noise cohorts the winner's `ci_low > 0.5` in
#' 96.3% of them, with a mean winner AUC of 0.640 against a truth of 0.50.
#' Do not put these intervals on the winning candidate in a manuscript.
#' Quote [validate_derived()]'s nested AUC as the estimate, and
#' [perm_test_derived()] for a global p-value that prices the search. This
#' caveat is also attached to the returned object as `attr(., "ci_scope")`.
#'
#' ## Ranking a subset of the rows
#'
#' The parent indicators are carried in `attr(x, "original")` so that `gain`
#' needs no second argument. An attribute does not follow row subsetting, so
#' `d[idx, ]` still points at the whole cohort behind it; the rows are matched
#' by name before the baseline is computed, which makes
#' `rank_derived(d[idx, ], y[idx])` correct as written. Pass `original =
#' raw[idx, ]` explicitly when the rows cannot be matched by name.
#'
#' @param x A `IcareStat` object whose `derived.data` is populated, or the result
#'   of [derive_candidates()] on a data.frame.
#' @param y A numeric or logical vector of outcomes with values of 0 or 1,
#'   the same length as `nrow()` of the derived data.
#' @param original Optional data.frame of original indicators, used to
#'   compute `gain`. Defaults to the raw data carried by `x`.
#' @param min_obs Integer. Candidates with fewer than this many non-missing
#'   observations are dropped.
#' @param min_group Integer. Candidates with fewer than this many observations
#'   in either outcome group are not scored. The default of 2 permits the
#'   smallest AUC that a variance can be estimated from; **raise it to 20 or
#'   more for a manuscript**, a two-control comparison is not a comparison
#'   you want in the table, and the DeLong variance is unreliable there.
#' @param method Character. The `stats::p.adjust()` method used for
#'   `p.adjust`. Defaults to `"BH"` (FDR); pass `"holm"` or `"bonferroni"` for
#'   family-wise control of the per-candidate tests. Neither method corrects
#'   for the *selection of the winner*: use [perm_test_derived()] for that.
#'
#' @return A data.frame with one row per derived indicator and columns
#'   `name`, `expr`, `op`, `arity`, `parents`, `auc` (oriented: never below
#'   0.5), `auc_raw` (the area as the column stands), `direction` (`"high"`
#'   when larger values indicate the positive class, `"low"` otherwise),
#'   `se`, `ci_low`,
#'   `ci_high`, `statistic`, `p.value`, `p.adjust`, `n_used`, `n_case`,
#'   `n_control`, `coverage`, `coverage_case`, `coverage_control`,
#'   `coverage_low` and `gain`, sorted by descending `auc`.
#'
#' @seealso [compare_auc()] to test a candidate against its parents,
#'   [auc_ci()] for one AUC on its own, [validate_derived()] for how much of
#'   the winner's AUC is the search that produced it.
#'
#' @export
#'
#' @examples
#' set.seed(2)
#' n <- 60
#' x <- data.frame(a = rnorm(n), b = rnorm(n), c = rnorm(n))
#' y <- as.integer(x$a / pmax(abs(x$b), 0.1) > 0)
#' r <- rank_derived(derive_candidates(x, ops = "ratio"), y)
#' head(r[, c("name", "auc", "p.adjust", "gain")], 3)
#'
#' ## the sample count each candidate was scored on
#' head(r[, c("auc", "ci_low", "ci_high", "n_case", "n_control", "coverage")], 3)
rank_derived <- function(x, y, original = NULL, min_obs = 10L,
                         min_group = 2L, method = "BH") {
  d <- if (methods::is(x, "IcareStat")) x@derived.data else x
  if (ncol(d) == 0L) stop("No derived indicators to rank; run derive_candidates() first.",
                          call. = FALSE)
  y <- .as_binary(y)
  if (length(y) != nrow(d)) {
    stop(sprintf("`y` has length %d but the data has %d rows.",
                 length(y), nrow(d)), call. = FALSE)
  }
  ok_y <- y %in% c(0, 1)
  if (any(!ok_y)) {
    warning(sprintf("Dropping %d sample(s) whose outcome is not 0/1.",
                    sum(!ok_y)))
  }
  min_group <- max(2L, as.integer(min_group))
  ## A cohort with one class in it has no AUC to report, and the old path got
  ## there through `max(..., na.rm = TRUE)` on an all-NA vector: the user saw
  ## "no non-missing arguments to max; returning -Inf" and a table of NA,
  ## which does not say what went wrong. Say it.
  n_case <- sum(ok_y & y == 1L)
  n_control <- sum(ok_y & y == 0L)
  if (n_case < min_group || n_control < min_group) {
    stop(sprintf(paste0("The outcome has %d case(s) and %d control(s); at ",
                        "least %d of each are needed to rank candidates."),
                 n_case, n_control, min_group), call. = FALSE)
  }

  res <- lapply(names(d), function(nm) {
    s <- as.numeric(d[[nm]])
    keep <- is.finite(s) & ok_y
    n_use <- sum(keep)
    blank <- function(n_case = NA_integer_, n_control = NA_integer_) {
      data.frame(name = nm, auc = NA_real_, auc_raw = NA_real_,
                 direction = NA_character_, se = NA_real_,
                 ci_low = NA_real_, ci_high = NA_real_,
                 statistic = NA_real_, p.value = NA_real_,
                 n_used = n_use, n_case = n_case, n_control = n_control,
                 stringsAsFactors = FALSE)
    }
    if (n_use < min_obs) return(blank())
    ss <- s[keep]; yy <- y[keep]
    n1 <- sum(yy == 1L); n0 <- sum(yy == 0L)
    if (min(n1, n0) < min_group) return(blank(n1, n0))

    dz <- .delong(list(ss), yy)
    A_raw <- dz$auc[1]
    ## Orient here, not later: the direction of a score is a parameter of the
    ## analysis, and ranking on the raw area made the leaderboard depend on
    ## which of A / B or B / A (A - B or B - A) the enumeration happened to
    ## emit, i.e. on the column order of the input.
    dir_i <- if (A_raw >= 0.5) "high" else "low"
    A <- max(A_raw, 1 - A_raw)
    se <- sqrt(stats::var(dz$v10[, 1]) / n1 + stats::var(dz$v01[, 1]) / n0)
    z <- if (is.finite(se) && se > 0) (A - 0.5) / se else NA_real_
    p <- if (is.finite(z)) 2 * stats::pnorm(-abs(z)) else NA_real_
    half <- if (is.finite(se)) stats::qnorm(0.975) * se else NA_real_
    ## An AUC lives in [0, 1] and so does its interval. The Wald form does not
    ## know that: a near-perfect separation on a small sample -- 0.925 with 8
    ## cases and 10 controls, say -- puts the upper limit at 1.08. Reporting
    ## 1.08 is not a wider interval, it is a wrong one, and it reads as a bug
    ## in every table it reaches.
    data.frame(name = nm, auc = A, auc_raw = A_raw, direction = dir_i,
               se = se,
               ci_low = pmax(A - half, 0), ci_high = pmin(A + half, 1),
               statistic = z, p.value = p,
               n_used = n_use, n_case = n1, n_control = n0,
               stringsAsFactors = FALSE)
  })
  res <- do.call(rbind, res)
  res$coverage <- res$n_used / nrow(d)
  ## 1.0.5 (A9): overall coverage hides the case where a parent was
  ## measured in one arm only. Report coverage *per arm* and flag a candidate
  ## whose smaller arm has lost more than 10% of its samples; its DeLong
  ## p-value is then computed on a different population from the cohort and
  ## must not be quoted. Set `min_coverage` in derive_candidates(), or raise
  ## `min_group`, to refuse such candidates outright.
  res$coverage_case    <- res$n_case / n_case
  res$coverage_control <- res$n_control / n_control
  arm_min <- pmin(res$coverage_case, res$coverage_control)
  res$coverage_low     <- !is.na(arm_min) & arm_min < 0.9

  ## ---- baseline: best single original indicator --------------------------
  if (is.null(original)) {
    original <- if (methods::is(x, "IcareStat")) {
      if (nrow(x@clean.data) > 0) x@clean.data else x@raw.data
    } else attr(x, "original")
  }
  ## `attr(x, "original")` is written once, at derivation time, and does not
  ## follow row subsetting: taking `d[1:160, ]` leaves all of the parent rows
  ## behind. Reconciling here is what makes a row subset of the derived
  ## columns work, which is the first step of every cross-validation a
  ## reviewer asks for.
  original <- .align_original(original, d)
  baseline <- NA_real_
  if (!is.null(original)) {
    onum <- .keep_numeric(original)
    onum <- onum[, .miss_rate(onum) < 1, drop = FALSE]
    if (ncol(onum) > 0) {
      aucs <- vapply(onum, function(z) .auc_pair(as.numeric(z), y), numeric(1))
      ## The baseline is the best a single indicator can do as a
      ## discriminator, and a discriminator may be used in either direction:
      ## an indicator whose AUC is 0.20 separates the groups just as sharply
      ## as one whose AUC is 0.80, because reversing the score maps A to
      ## 1 - A. Taking max(AUC) alone would therefore credit a composite with
      ## a gain it did not earn whenever one of its parents happens to be
      ## conventionally low in the cases, which is the rule rather than the
      ## exception for markers such as PDW.
      baseline <- max(pmax(aucs, 1 - aucs), na.rm = TRUE)
      if (!is.finite(baseline)) baseline <- NA_real_
    }
  }
  res$gain <- res$auc - baseline

  ## `method` is exposed so a caller can ask for family-wise error control
  ## ("holm", "bonferroni") instead of the FDR default. Neither corrects for
  ## the *selection of the winner* -- see perm_test_derived().
  res$p.adjust <- stats::p.adjust(res$p.value, method = method)

  res <- .join_book(res, x)
  res <- res[order(-res$auc), ]
  ## 1.0.5 (A4): make the caveat travel with the object, not just the manual.
  ## These Wald intervals are single-candidate intervals. On pure noise the
  ## winner of a large screen has ci_low > 0.5 in 96% of cohorts; they are not
  ## selection-corrected intervals for the maximum AUC.
  attr(res, "ci_scope") <- paste0(
    "ci_low/ci_high are single-candidate DeLong intervals, NOT a ",
    "selection-corrected interval for the winning AUC. Use ",
    "validate_derived() (nested AUC) or perm_test_derived() (global ",
    "max-statistic p-value) to quote a selected winner.")
  res
}

#' Keep only the top-ranked derived indicators
#'
#' @description
#' Convenience wrapper around [rank_derived()] that returns a reduced
#' data.frame containing only the selected candidates, with the ledger kept in
#' sync.
#'
#' @param x A `IcareStat` object with derived indicators, or the result of
#'   [derive_candidates()] on a data.frame.
#' @param y Binary outcome vector.
#' @param top_n Integer. How many candidates to keep.
#' @param min_auc Numeric. Candidates must reach at least this AUC.
#' @param min_gain Numeric. Candidates must beat the best single original
#'   indicator by at least this margin. Ignored when `NA`.
#' @param ... Passed to [rank_derived()].
#'
#' @return A data.frame of selected derived indicators.
#'
#' @export
#'
#' @examples
#' set.seed(3)
#' x <- data.frame(a = rnorm(50), b = rnorm(50), c = rnorm(50))
#' y <- as.integer(x$a > 0)
#' s <- select_derived(derive_candidates(x, ops = "ratio"), y, top_n = 2)
#' ncol(s)
select_derived <- function(x, y, top_n = 20L, min_auc = 0.6,
                           min_gain = NA_real_, ...) {
  r <- rank_derived(x, y, ...)
  keep <- !is.na(r$auc) & r$auc >= min_auc
  if (!is.na(min_gain)) keep <- keep & !is.na(r$gain) & r$gain >= min_gain
  r <- r[keep, , drop = FALSE]
  if (nrow(r) > top_n) r <- r[seq_len(top_n), ]
  out <- d <- if (methods::is(x, "IcareStat")) x@derived.data else x
  out <- out[, r$name, drop = FALSE]

  led <- .get_ledger(x)
  ## 1.0.5 (A5): keep the ledger in *column* order. Filtering with `%in%`
  ## kept the original generation order, so `names(s)` and
  ## `derive_book(s)$name` disagreed whenever the ranking reordered the
  ## candidates -- which made every downstream expression-to-column join
  ## wrong. `apply_derived()` looks entries up by name and was never affected;
  ## the report tables were.
  led_names <- vapply(led, function(z) z$name, character(1))
  idx <- match(r$name, led_names)
  idx <- idx[!is.na(idx)]
  attr(out, "ledger") <- led[idx]

  orig <- attr(x, "original")
  if (!is.null(orig)) attr(out, "original") <- orig
  out
}

#' Stratified cross-validation folds
#'
#' Folds are drawn within each outcome group so that a fold cannot end up
#' with no events, which would make its AUC undefined and silently shrink the
#' estimate.
#'
#' @param y Binary outcome, values 0 or 1.
#' @param folds Integer, the number of folds.
#' @param seed Integer or `NULL`.
#' @return An integer vector of fold memberships.
#' @keywords internal
.cv_folds <- function(y, folds, seed = NULL) {
  out <- integer(length(y))
  if (!is.null(seed)) set.seed(seed)
  for (cl in c(0, 1)) {
    idx <- which(y == cl)
    if (length(idx)) {
      out[idx] <- sample(rep(seq_len(folds), length.out = length(idx)))
    }
  }
  out
}

#' How much of a screened winner is the search?
#'
#' @description
#' Repeats the *ranking* inside cross-validation folds and reports what the
#' screen achieves on rows it did not select on. The gap between that and the
#' full-data winner is the part of the headline number that came from having
#' read the outcome before naming a winner.
#'
#' @details
#' ## Why the in-sample number is not an estimate
#'
#' A screen over thousands of candidates is a selection procedure, and the
#' AUC of the winner is not an estimate of anything -- it is the maximum of a
#' large number of correlated statistics, and it is biased upward by
#' construction. The bias is larger the more candidates there are, so it is
#' largest exactly where the package is most useful. Reporting it is not
#' optional.
#'
#' This is what the combination-mining packages do without drawing attention
#' to it: `setweaver::probstat()` evaluates its mined sets under k-fold
#' cross-validation, and `cvms` exists to cross-validate model formulas in
#' the first place. Neither treats the in-sample score as the answer.
#'
#' ## What is, and is not, re-estimated inside a fold
#'
#' Every operator in the catalogue is a closed form, so a derived column does
#' not depend on which other samples accompany it: the derivation is run once,
#' on the full matrix, and each fold reads its training and its test rows out
#' of it. The step that must be redone inside the fold is the one that
#' consults `y` -- choosing which of the thousands of candidates is best --
#' because that is the step that has seen the held-out rows. Reusing a ranking
#' computed on all the data would report a bias far smaller than the real one.
#'
#' A consequence of the closed forms is worth stating plainly, because it is
#' easy to get wrong: for a *fixed named candidate*, pooling the out-of-fold
#' scores reproduces the full-sample score vector exactly, in a different row
#' order. AUC depends on that ordering only, so the pooled out-of-fold AUC is
#' **identically** the in-sample AUC, and a column reporting their difference
#' would be a column of zeros. This function does not report one. Earlier
#' versions did, and the zeros were read as "no overfitting".
#'
#' ## The numbers reported
#'
#' - `auc_full`, in `candidates`, is the leader's AUC on the full data. This
#'   is the number a screen prints, and the one that must not be quoted alone.
#' - `nested` is the mean, over folds, of the AUC that *each fold's own*
#'   winner achieves on that fold's held-out rows, with its spread across
#'   folds. It is the discriminating ability of the procedure, and therefore
#'   what a new cohort can expect. It does not assume the same candidate is
#'   re-selected every time, which is the point: the winner is a draw.
#' - `selection_bias` is the full-data winner's `auc_full` minus `nested`,
#'   with a standard error and an interval. This is how much the headline
#'   overstates. On pure noise it is positive and of the same order as the
#'   selection bias itself -- about 0.10 in the null design described below --
#'   and a value near zero on data carrying no signal means the folds are not
#'   doing their job.
#' - `stability` is the fraction of folds that re-selected the full-data
#'   winner. A low value means the ranking is fragile and the specific
#'   composite should be reported as the best of a family, not as *the*
#'   finding. `n_selected`, in `candidates`, is the same count per leader.
#'   It is not by itself evidence of signal: see the note on its null
#'   distribution below.
#'
#' ## How precise is the gap?
#'
#' The folds are not independent samples. Every fold's training set shares most
#' of its rows with every other fold's, so the fold-to-fold spread has to be
#' corrected before it can be read as a standard error of the mean; this
#' function uses the Nadeau--Bengio form for k-fold cross-validation. Without
#' it the interval is far too narrow -- over 100 null cohorts it covered the
#' truth 83% of the time under a nominal 95%.
#'
#' With it, the same simulation gives 90% at one repeat and 93% with two, which
#' is why `print()` labels the interval `approx.`. The part that is still
#' missing is not recoverable from the folds: how far the selection bias moves
#' from cohort to cohort is a property of the search, not of the partition. Use
#' the gap as a magnitude -- "the headline overstates by about a tenth of an
#' AUC point" -- rather than as the basis of a test of zero.
#'
#' ## What a null cohort looks like
#'
#' The numbers above come from a design worth stating, because they are what
#' "the folds are doing their job" means. Draw 200 patients, 8 markers, eight
#' independent standard normal columns, and a coin-flip outcome; screen 50
#' composites; run this function with 5 folds. The full-data winner reaches an
#' AUC of about 0.61 against a truth of 0.50, the nested estimate returns
#' 0.50, and the gap between them is about 0.10. Under the same design the
#' stability is about 0.46 on average and reaches 0.80 in about a fifth of
#' cohorts, so four folds out of five is what a coin flip produces now and
#' then: quote it next to the nested estimate, not instead of it.
#'
#' `per_fold` carries the raw material: which candidate each fold chose, its
#' AUC on that fold's training rows, its AUC on the held-out rows, and the
#' direction the training rows implied. Put it in a supplement when a reviewer
#' asks to see the folds.
#'
#' ## Orientation is decided on the training rows
#'
#' A derived indicator may run low rather than high in the cases, so a
#' discriminating score can have an AUC below 0.5. Which side is the abnormal
#' one is a parameter of the analysis and has to be estimated from the
#' training rows only. Taking `max(a, 1 - a)` on the held-out rows instead
#' reads the answer off the test set, and it inflates the estimate by about
#' `E[max(A, 1 - A)]` -- roughly 0.08 with 40 held-out rows, even under the
#' null.
#'
#' The screening functions in this package do orient, and default to doing it:
#' [auc_ci()], [compare_auc()], [auc_time()] and [compare_auc_time()] all flip
#' a score below 0.5 unless told `orient = "high"`. That is not a contradiction
#' of the paragraph above but the same fact read from the other side -- an
#' oriented *screen* reports the best direction found on the data in hand, so
#' its number is an upper bound of the same kind; a *validated* estimate must
#' not do it. The `evaluation` topic quantifies the difference: over 2000 null
#' cohorts the oriented single-score AUC averaged 0.543 where 0.5 is the
#' truth, while its interval kept nominal coverage but could only exclude 0.5
#' from above.
#'
#' `rank_derived()` orients every candidate before ranking, so the search is
#' over both readings of every score and the `direction` column of `per_fold`
#' is `"low"` whenever the training rows ranked a candidate's reversed reading
#' first. The direction is still read on the training rows only and applied,
#' unchanged, to the held-out rows. Ranking on the raw area instead would make
#' the winner depend on the column order of the input (which of `A / B` and
#' `B / A`, `A - B` and `B - A` the enumeration emits), because operators
#' declared `anti` are enumerated in one direction only.
#'
#' ## The candidate pool is fixed outside the folds
#'
#' What is re-selected inside a fold is the ranking, not the derivative. Every
#' fold scores the same candidate set, the one `derive_candidates()` produced
#' on the full data. This is deliberate: a closed-form candidate means the same
#' thing in every fold, and re-deriving inside a fold would change the question
#' from "how well does this family of composites generalise" to "how often does
#' the search rediscover the same algebra". The consequence is that
#' `min_coverage`, which decides membership of that family, is a filter applied
#' to all `n` samples and is *not* re-estimated per fold. Pass the value the
#' screen itself was run with.
#'
#' ## Reproducibility
#'
#' With `seed = NULL` the folds are drawn afresh on every call and the numbers
#' move between runs. Set a seed for anything that is going into a manuscript.
#'
#' @param x A data.frame or `IcareStat` object of **original** indicators.
#'   The derivation is rerun internally, so this is what you screened, not
#'   the derived columns.
#' @param y Binary outcome, values 0 or 1.
#' @param arity Integer, passed to [derive_candidates()].
#' @param ops Operator selection, passed to [derive_candidates()].
#' @param transforms Monotone rescalings, passed to [derive_candidates()].
#' @param top_n Integer. How many of the full-data leaders to carry into the
#'   report. Every fold selects its own winner regardless.
#' @param folds Integer. Number of cross-validation folds.
#' @param repeats Integer. How many times to repeat the whole partition.
#' @param seed Integer. Set it for a reproducible estimate.
#' @param min_coverage Numeric in `[0, 1]`, passed to [derive_candidates()].
#'   Pass the value the screen itself was run with: validating a larger
#'   candidate set than the one that produced the winner answers a different
#'   question, and a candidate that only a handful of samples can compute will
#'   be unscoreable on most held-out folds.
#' @param verbose Logical. Report progress.
#'
#' @return An object of class `icare_validation`, a list with
#'
#'   \item{`candidates`}{one row per leader: `name`, `expr`, `auc_full`,
#'     `n_selected`}
#'   \item{`nested`}{named vector `auc`, `sd`, `n`}
#'   \item{`selection_bias`}{named vector `estimate`, `se`, `ci_low`,
#'     `ci_high`; the interval is approximate -- see "How precise is the gap?"}
#'   \item{`stability`}{fraction of folds that re-selected the full-data
#'     winner}
#'   \item{`per_fold`}{one row per usable fold: `repetition`, `fold`, `winner`,
#'     `auc_train`, `auc_test`, `direction`, `n_test`}
#'   \item{`top`}{the full-data winner}
#'   \item{`design`}{the settings the estimate was built with}
#'
#' @export
#'
#' @examples
#' set.seed(5)
#' n <- 120
#' x <- data.frame(a = rnorm(n), b = rnorm(n), c = rnorm(n))
#' y <- as.integer(x$a - x$b > 0)
#' v <- validate_derived(x, y, ops = "basic", folds = 3L, repeats = 1L,
#'                       seed = 1, verbose = FALSE)
#' v$candidates
#' v$nested
#' v$selection_bias
validate_derived <- function(x, y, arity = 2L, ops = "core",
                             transforms = "identity", top_n = 5L,
                             folds = 5L, repeats = 2L, seed = NULL,
                             min_coverage = 0,
                             verbose = TRUE) {
  mat <- .as_matrix(x)
  y <- .as_binary(y)
  if (length(y) != nrow(mat)) {
    stop(sprintf("`y` has length %d but the data has %d rows.",
                 length(y), nrow(mat)), call. = FALSE)
  }
  if (!all(y %in% c(0, 1))) {
    stop("`y` must be coded 0/1 for validation.", call. = FALSE)
  }
  folds <- as.integer(folds)
  repeats <- as.integer(repeats)
  top_n <- as.integer(top_n)
  if (folds < 2L || repeats < 1L || top_n < 1L) {
    stop("`folds` must be at least 2 and `repeats` and `top_n` at least 1.",
         call. = FALSE)
  }
  if (min(sum(y == 1L), sum(y == 0L)) < folds) {
    stop(sprintf(paste0("Only %d observations in the smaller outcome group, ",
                        "not enough for %d folds."),
                 min(sum(y == 1L), sum(y == 0L)), folds), call. = FALSE)
  }
  if (is.null(seed) && verbose) {
    message(paste0("[validate_derived] `seed` is NULL: the folds are drawn ",
                   "afresh on every call,\n  so the estimate moves between ",
                   "runs. Set `seed` for a number you mean to quote."))
  }

  n <- nrow(mat)

  ## Every operator is a closed form, so a derived column does not depend on
  ## which other samples accompany it: the derivation runs once, on the whole
  ## matrix, and each fold reads its rows out of it. What has to be recomputed
  ## inside the fold is the *ranking*, because that is the step that consults
  ## the outcome and therefore the step that leaks.
  d_all <- derive_candidates(mat, arity = arity, ops = ops,
                             transforms = transforms,
                             min_coverage = min_coverage, verbose = FALSE)
  rank_at <- function(d, rows) {
    sub <- d[rows, , drop = FALSE]
    attr(sub, "ledger") <- attr(d, "ledger")
    rank_derived(sub, y[rows], original = mat[rows, , drop = FALSE])
  }

  if (verbose) {
    message(sprintf(paste0("[validate_derived] %d folds x %d repeats: the ",
                           "ranking will be recomputed %d times over %s ",
                           "candidates"),
                    folds, repeats, folds * repeats + 1L,
                    format(ncol(d_all), big.mark = ",")))
  }

  ## ---- the number a screen would report -----------------------------------
  r_all <- rank_at(d_all, seq_len(n))
  r_all <- r_all[!is.na(r_all$auc), , drop = FALSE]
  if (!nrow(r_all)) {
    stop("No candidate could be scored against `y`.", call. = FALSE)
  }
  top <- r_all$name[seq_len(min(top_n, nrow(r_all)))]
  auc_full <- stats::setNames(r_all$auc[r_all$name %in% top], top)[top]

  fold_winner <- character(0)
  fold_auc    <- numeric(0)
  fold_rows   <- list()

  for (rp in seq_len(repeats)) {
    f <- .cv_folds(y, folds, if (is.null(seed)) NULL else seed + rp)
    for (k in seq_len(folds)) {
      te <- which(f == k)
      tr <- which(f != k)
      if (!length(te) || length(unique(y[te])) < 2L) next

      r_tr <- rank_at(d_all, tr)
      r_tr <- r_tr[!is.na(r_tr$auc), , drop = FALSE]
      if (!nrow(r_tr)) next

      win <- r_tr$name[1L]
      ## Which side of the score is the abnormal one is a parameter of the
      ## analysis, so it is read off the *training* rows. `max(a, 1 - a)` on
      ## the held-out rows would answer the question with the test set, and
      ## inflate the estimate by E[max(A, 1 - A)] even when there is nothing
      ## to find.
      dir <- r_tr$direction[1L]
      a_te <- .auc_pair(as.numeric(d_all[[win]])[te], y[te])

      ## The fold is recorded whether or not its winner could be scored: the
      ## ranking did happen, and `stability` is a question about the ranking.
      ## A winner that is undefined on the held-out rows -- typically a
      ## candidate built from a parent that one arm never measured -- leaves
      ## `auc_test` as `NA` and contributes nothing to the nested estimate.
      fold_winner <- c(fold_winner, win)
      row <- data.frame(
        repetition = rp, fold = k, winner = win,
        auc_train = r_tr$auc[1L], auc_test = NA_real_,
        direction = dir, n_test = length(te), stringsAsFactors = FALSE)
      if (is.finite(a_te)) {
        row$auc_test <- if (dir == "high") a_te else 1 - a_te
        fold_auc <- c(fold_auc, row$auc_test)
      }
      fold_rows[[length(fold_rows) + 1L]] <- row
    }
  }

  if (!length(fold_auc)) {
    stop("No fold produced a usable estimate; reduce `folds`.", call. = FALSE)
  }
  ## A fold whose winner cannot be scored on its held-out rows -- typically
  ## because the winning candidate is undefined wherever a parent measurement
  ## is missing -- contributes nothing to the nested estimate. Saying so beats
  ## reporting an estimate built on two folds out of five as if it came from
  ## five.
  if (length(fold_auc) < folds * repeats && verbose) {
    message(sprintf(paste0("[validate_derived] %d of %d folds produced a ",
                           "held-out estimate; in the others\n  the winner ",
                           "could not be scored on the rows it had not ",
                           "selected. `nested$n` counts them."),
                    length(fold_auc), folds * repeats))
  }

  book <- derive_book(d_all)
  cand <- data.frame(
    name       = top,
    expr       = book$expr[match(top, book$name)],
    auc_full   = as.numeric(auc_full),
    n_selected = as.integer(vapply(top, function(nm) sum(fold_winner == nm),
                                   integer(1))),
    stringsAsFactors = FALSE
  )

  nested <- c(auc = mean(fold_auc), sd = stats::sd(fold_auc),
              n = length(fold_auc))
  pf <- do.call(rbind, fold_rows)
  ## The gap between what the screen prints and what the procedure delivers.
  gap <- unname(auc_full[1L] - nested[["auc"]])
  us <- pf[is.finite(pf$auc_test), , drop = FALSE]
  se <- .nested_se(us$auc_test, us$n_test, n = n)
  bias <- c(estimate = gap, se = se,
            ci_low  = gap - stats::qnorm(0.975) * se,
            ci_high = gap + stats::qnorm(0.975) * se)

  out <- list(
    candidates     = cand,
    nested         = nested,
    selection_bias = bias,
    stability      = mean(fold_winner == top[1L]),
    per_fold       = pf,
    top            = top[1L],
    design         = list(arity = as.integer(arity), ops = ops, n = n,
                          folds = folds, repeats = repeats,
                          rankings = folds * repeats + 1L)
  )
  class(out) <- "icare_validation"
  out
}

#' @export
print.icare_validation <- function(x, digits = 3L, ...) {
  d <- x$design
  cat(sprintf("Cross-validated derivation screen  (%d samples, %d folds x %d repeat%s)\n",
              d$n, d$folds, d$repeats, if (identical(d$repeats, 1L)) "" else "s"))
  cat(sprintf("Full-data winner: %s\n\n", x$top))
  z <- x$candidates
  z$auc_full <- round(z$auc_full, digits)
  print(z, row.names = FALSE)
  digits <- as.integer(digits)
  num <- paste0("%.", digits, "f")
  cat(sprintf(paste0("\nNested estimate (each fold's own winner, scored where it ",
                     "did not select):\n  AUC ", num, "  (sd ", num,
                     ", %d folds)\n"),
              x$nested[["auc"]], x$nested[["sd"]], x$nested[["n"]]))
  sb <- x$selection_bias
  se_lab <- if (is.finite(sb[["se"]])) sprintf(num, sb[["se"]]) else "NA"
  cat(sprintf("Selection bias: %s  (SE %s, approx. 95%% CI %s to %s)\n",
              .fmt_signed(sb[["estimate"]], digits), se_lab,
              .fmt_signed(sb[["ci_low"]], digits),
              .fmt_signed(sb[["ci_high"]], digits)))
  cat(sprintf("Stability: %.0f%% of folds re-selected the full-data winner\n",
              100 * x$stability))
  cat(paste0("\n`selection_bias` is how much `auc_full` overstates what a new ",
             "cohort will see.\nQuote the nested AUC, or the headline minus ",
             "this gap, not the headline alone.\n"))
  invisible(x)
}

#' Standard error of the nested estimate under k-fold cross-validation
#'
#' The fold estimates are not independent: every fold's training set shares
#' most of its rows with every other fold's, so `sd / sqrt(K)` understates the
#' spread of their mean. Nadeau and Bengio (2003) give the correction for
#' exactly this design,
#' `var = (1 / K + n_test / n_train) * S^2`, which is what this returns.
#'
#' At five folds the correction is a factor of 1.5 on the standard error, and
#' it is needed: over 100 null cohorts the shipped formula covered the true
#' selection bias 83% of the time under a nominal 95%, and this one 90%. The
#' remainder is not recoverable from the folds -- how far the bias moves
#' between cohorts is a property of the selection, not of the partition -- so
#' the interval is reported as approximate rather than as exact.
#'
#' @param est Numeric vector of held-out AUCs, one per usable fold.
#' @param n_test Numeric vector of held-out row counts, same length.
#' @param n Integer. Total sample size.
#' @return A length-one numeric, or `NA` if it cannot be estimated.
#' @keywords internal
.nested_se <- function(est, n_test, n) {
  if (length(est) < 2L) return(NA_real_)
  s2 <- stats::var(est)
  if (!is.finite(s2) || s2 <= 0) return(NA_real_)
  nt <- mean(n_test)
  ntr <- max(n - nt, 1)
  sqrt((1 / length(est) + nt / ntr) * s2)
}

#' Format a signed number for printing
#'
#' @param v Numeric, possibly `NA`.
#' @param digits Integer. Decimals shown, which is also what `round()` to
#'   `digits` then a fixed three-decimal format used to contradict: the
#'   argument changed the value and not the width, so `digits = 5` printed
#'   three.
#' @return A length-one character vector carrying an explicit sign.
#' @keywords internal
.fmt_signed <- function(v, digits = 3L) {
  if (!is.finite(v)) return("NA")
  digits <- as.integer(digits)
  r <- round(v, digits)
  ## rounding a small negative to zero keeps the sign in R, and "-0.000" reads
  ## as a defect rather than as a number indistinguishable from zero
  if (r == 0) r <- 0
  sprintf(paste0("%+.", digits, "f"), r)
}

#' Univariate AUC via the Mann-Whitney statistic
#'
#' @param score Numeric vector of candidate scores.
#' @param y Binary outcome, values of 0 or 1.
#' @return A length-one numeric in `[0, 1]`, or `NA` if undefined.
#' @keywords internal
.auc_pair <- function(score, y) {
  keep <- is.finite(score) & !is.na(y) & y %in% c(0, 1)
  if (sum(keep) < 2L) return(NA_real_)
  s <- score[keep]; yy <- y[keep]
  n1 <- sum(yy == 1); n0 <- sum(yy == 0)
  if (n1 == 0 || n0 == 0) return(NA_real_)
  r <- rank(s)
  (sum(r[yy == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

#' Reconcile the parent indicators with a row subset of the derived columns
#'
#' @description
#' [derive_candidates()] stores the parent matrix in `attr(x, "original")`,
#' and an attribute does not follow row subsetting. When the derived columns
#' are cut down to a subset of rows -- the first step of any cross-validation
#' -- the attribute still describes the whole cohort, and using it as it
#' stands computes `gain` against a baseline measured on a different sample.
#'
#' Rows are therefore matched by name, which is how a `data.frame` subset
#' records which rows it kept. When that is not possible the function says so
#' and names the argument to pass instead, rather than returning a `gain`
#' computed on mismatched samples.
#'
#' @param original A data.frame of parent indicators, or `NULL`.
#' @param d The derived data.frame the parents must line up with.
#' @return `original` restricted to the rows of `d`, or `NULL`.
#' @keywords internal
.align_original <- function(original, d) {
  if (is.null(original)) return(NULL)
  if (nrow(original) == nrow(d)) return(original)
  rn <- rownames(d)
  on <- rownames(original)
  if (!is.null(rn) && !is.null(on) && !anyDuplicated(rn) && all(rn %in% on)) {
    cand <- original[rn, , drop = FALSE]
    if (.rows_agree(cand, d)) return(cand)
  }
  stop(sprintf(paste0(
    "The parent indicators have %d rows but the derived columns have %d.\n",
    "  `attr(x, \"original\")` does not follow row subsetting. When you take a\n",
    "  subset of the derived columns, pass the matching rows of the raw data:\n",
    "    idx <- <rows you kept>\n",
    "    rank_derived(d[idx, ], y[idx], original = raw[idx, ])"),
    nrow(original), nrow(d)), call. = FALSE)
}

#' Do the parent rows reproduce the derived column?
#'
#' @description
#' A guard for `.align_original()`. Row names are how a subset records which
#' rows it kept, but they can be reset, and a reset leaves names that still
#' look like a valid subset. Recomputing one derived column from the candidate
#' parent rows settles it: if the rows line up, the recomputed values are the
#' stored values.
#'
#' A permissive answer is returned whenever the check cannot run -- no ledger,
#' no operator in the catalogue, a column that cannot be rebuilt -- because
#' this exists to catch a definite disagreement, not to invent new failures.
#'
#' @param original_sub Parent rows selected for `d`.
#' @param d The derived data.frame, carrying its ledger.
#' @return `TRUE` when the rows agree, or when agreement cannot be checked.
#' @keywords internal
.rows_agree <- function(original_sub, d) {
  led <- .get_ledger(d)
  if (!length(led)) return(TRUE)
  nm <- NULL
  for (e in led) {
    if (!is.null(e$name) && e$name %in% names(d)) { nm <- e$name; break }
  }
  if (is.null(nm)) return(TRUE)
  rec <- try(apply_derived(original_sub, d, names = nm)[[1L]], silent = TRUE)
  if (inherits(rec, "try-error") || length(rec) != nrow(d)) return(TRUE)
  r1 <- rank(rec, na.last = "keep")
  r2 <- rank(as.numeric(d[[nm]]), na.last = "keep")
  isTRUE(all.equal(r1, r2, tolerance = 1e-8, check.attributes = FALSE))
}
