#' icarecandidate: Systematic derivation and screening of composite clinical
#' indicators
#'
#' @description
#' Clinical data sets routinely contain a modest number of routine
#' measurements — blood counts, chemistry panels, anthropometrics — that are
#' analysed one at a time. Yet some of the most useful prognostic markers in
#' the literature are *combinations* of these: the neutrophil-to-lymphocyte
#' ratio (NLR) is the best-known example, and it often outperforms either
#' count alone, while remaining simple enough for a clinician to interpret at
#' the bedside.
#'
#' icarecandidate turns that idea into a systematic search. Given a set of
#' numeric indicators it enumerates every unordered pair or triple, applies a
#' catalogue of mathematical operators to each, and returns a pool of
#' candidate composite indicators. Screening utilities then rank the pool
#' against a binary outcome and report how much each candidate actually gains
#' over the best single original indicator.
#'
#' Every derived indicator is accompanied by a provenance record naming its
#' parents and the operator used, so a result that survives screening can
#' still be explained rather than merely reported.
#'
#' @section Typical workflow:
#' \enumerate{
#'   \item Wrap the raw table with [create_stat()].
#'   \item Clean it (existing icare steps, or your own).
#'   \item Expand it with [derive_candidates()].
#'   \item Rank candidates with [rank_derived()] and keep the worthwhile
#'     ones with [select_derived()].
#'   \item Inspect any survivor with [explain_derived()].
#' }
#'
#' @section Design notes:
#' The derivation and screening engine depends only on base R plus
#' `survival`. Combinatorial expansion is memory-hungry by nature, so keeping
#' that part of the dependency surface small keeps it installable and
#' predictable — the engine should never be the reason an analysis cannot be
#' reproduced. The reporting layer in [table_one()] and the `plot_*()`
#' functions is the one place that reaches outside base R, using `ggplot2`
#' and `grid`, because reimplementing publication-quality graphics would be
#' a worse trade than taking the dependency.
#'
#' @docType package
#' @name icarecandidate-package
#' @encoding UTF-8
#' @import methods
#' @importFrom utils combn globalVariables
#' @keywords internal
"_PACKAGE"

## Column names that are used unquoted inside ggplot2::aes(). Declaring them
## keeps `R CMD check` from reporting them as undefined globals; they are
## always taken from a data frame that the plotting functions build
## themselves, never from the calling environment.
utils::globalVariables(c(
  "time", "surv", "lower", "upper", "strata", "n.risk", "n.event",
  "fpr", "tpr", "label", "cutoff", "ypos", "xpos", "variable", "level",
  "group", "value", "score", "name", "hr", "low", "high", "p.value",
  "estimate", "ci_low", "ci_high", "term", "model", "observed",
  "expected", "predicted", "threshold", "net_benefit", "pt", "pn",
  "txt", "n", "label_x", "label_hjust", "hj",
  ## restricted cubic spline and proportional hazards figures
  "resid", "tx", "panel",
  ## confusion matrix tiles
  "share", "lab", "ink",
  ## significance bracket drawn by plot_compare()
  "xend", "y", "yend"
))
