#' Established composite indicators
#'
#' @description
#' A catalogue of published composite indicators, each stored as a list of
#' parent variables plus an operator. These are the combinations that
#' motivated the package — NLR above all — and they serve two purposes: as
#' ready-made features, and as a check that the engine reproduces indices
#' that clinicians already trust.
#'
#' @details
#' ## Matching parent variables to your columns
#'
#' Column naming for blood counts is inconsistent across datasets: the same
#' quantity appears as `Lymphocyte`, `Lymphocytes count`, `LYM#`, or
#' `Lymphocytes%`. Each canonical variable in the catalogue therefore carries
#' a set of regular expressions, and the first column matching any of them is
#' used.
#'
#' Where both an absolute count and a percentage exist for the same cell type
#' (for example `Lymphocytes count` and `Lymphocytes%`), the absolute count
#' wins. This matters: NLR is defined on counts, and silently substituting
#' percentages yields a different, non-comparable index. Since 1.0.5 a
#' canonical variable for which **only** percentage columns exist is not
#' resolved at all: the indices that need it are skipped with a warning (or
#' refused with an error if none can be computed), instead of quietly returning
#' `NLR = pct / pct` (~1.3). Short forms such as `NEU_pct` are recognised as
#' percentages too.
#'
#' Pass an explicit `mapping` to override automatic matching; that is also the
#' way to state that percentages are deliberately what you intend.
#'
#' @name presets
#' @keywords internal
NULL

#' Catalogue of established composite indicators
#'
#' @return A data.frame with columns `name`, `op`, `parents` and `note`.
#'
#' @export
#'
#' @examples
#' derive_presets()
derive_presets <- function() {
  data.frame(
    name    = c("NLR", "PLR", "LMR", "MLR", "NPR", "ELR", "BLR", "SII", "SIRI"),
    op      = c("ratio", "ratio", "ratio", "ratio", "ratio", "ratio", "ratio",
                "composite_ratio", "composite_ratio"),
    parents = c("Neutrophil / Lymphocyte",
                "Platelet / Lymphocyte",
                "Lymphocyte / Monocyte",
                "Monocyte / Lymphocyte",
                "Neutrophil / Platelet",
                "Eosinophil / Lymphocyte",
                "Basophil / Lymphocyte",
                "Platelet x Neutrophil / Lymphocyte",
                "Neutrophil x Monocyte / Lymphocyte"),
    note    = c("Neutrophil-to-lymphocyte ratio; the motivating index",
                "Platelet-to-lymphocyte ratio",
                "Lymphocyte-to-monocyte ratio",
                "Monocyte-to-lymphocyte ratio",
                "Neutrophil-to-platelet ratio",
                "Eosinophil-to-lymphocyte ratio",
                "Basophil-to-lymphocyte ratio",
                "Systemic immune-inflammation index",
                "Systemic inflammation response index"),
    stringsAsFactors = FALSE
  )
}

#' Canonical variables and their name patterns
#'
#' @return A named list of character vectors of regular expressions.
#' @keywords internal
.canonical_vars <- function() {
  list(
    Neutrophil = c("neutrophil", "neut", "^neu$", "neu[_ ]?#",
                   "neu[_ ]?(pct|percent|perc|%)"),
    Lymphocyte = c("lymphocyte", "lymph", "^lym$", "lym[_ ]?#",
                   "lym[_ ]?(pct|percent|perc|%)"),
    Monocyte   = c("monocyte", "mono", "^mon$", "mon[_ ]?#",
                   "mon[_ ]?(pct|percent|perc|%)"),
    Platelet   = c("platelet", "thrombo", "^plt$", "plt[_ ]?#",
                   "plt[_ ]?(pct|percent|perc|%)"),
    Eosinophil = c("eosinophil", "eosin", "^eos$", "eos[_ ]?#",
                   "eos[_ ]?(pct|percent|perc|%)"),
    Basophil   = c("basophil", "baso", "^bas$", "bas[_ ]?#",
                   "bas[_ ]?(pct|percent|perc|%)"),
    Albumin    = c("albumin", "^alb$"),
    Globulin   = c("globulin", "^glob$")
  )
}

#' Does a column name advertise a percentage rather than an absolute count?
#'
#' @param nms Character vector of column names.
#' @return Logical vector.
#' @keywords internal
.is_pct_name <- function(nms) {
  grepl("%|pct|perc|percent|pc$", nms, ignore.case = TRUE)
}

#' Resolve canonical variable names to actual columns
#'
#' @param nms Character vector of column names.
#' @param mapping Named character vector mapping canonical names to columns,
#'   or NULL for automatic matching.
#' @return A named character vector: canonical name -> column name.
#' @keywords internal
.resolve_mapping <- function(nms, mapping = NULL) {
  canon <- .canonical_vars()
  out <- character(0)
  pct_only <- character(0)
  for (cn in names(canon)) {
    if (!is.null(mapping) && cn %in% names(mapping)) {
      tgt <- mapping[[cn]]
      if (!(tgt %in% nms)) {
        stop(sprintf("Mapped column '%s' for '%s' not found in data.", tgt, cn),
             call. = FALSE)
      }
      out[cn] <- tgt
      next
    }
    pats <- canon[[cn]]
    hit <- unique(unlist(lapply(
      pats, function(p) nms[grepl(p, nms, ignore.case = TRUE)])))
    if (length(hit) == 0L) next
    ## Prefer the absolute count over the percentage. A ratio such as NLR is
    ## defined on counts, and a percentage substituted for a count yields a
    ## different, non-comparable index. The percentage is caught either by its
    ## own label (`Lymphocytes%`, `NEU_pct`) or by the count's label
    ## (`Lymphocytes count`, `NEU#`), and which of the two arrives first in
    ## column order is an accident of how the data set was named -- so the
    ## decision cannot be "take the first match".
    cnt <- hit[grepl("count|#|abs", hit, ignore.case = TRUE)]
    is_pct <- .is_pct_name(hit)
    if (length(cnt)) {
      hit <- cnt
    } else {
      ## 1.0.5 (A8): up to 1.0.4, when *every* match was a percentage column
      ## the code kept them and silently computed NLR = pct/pct (~1.3). A
      ## percentage is not a count: refuse the variable and let
      ## derive_preset() say what to do, unless the caller supplied an
      ## explicit mapping for it.
      if (all(is_pct)) {
        pct_only <- c(pct_only, cn)
        next
      }
      hit <- hit[!is_pct]
      if (!length(hit)) next
    }
    ## Of what remains, the shortest name is the bare quantity rather than a
    ## qualifier on it.
    out[cn] <- hit[which.min(nchar(hit))]
  }
  attr(out, "pct_only") <- pct_only
  out
}

#' Compute established composite indicators
#'
#' @description
#' Looks up the requested published indices, matches their canonical parent
#' variables against the columns of `x`, and computes them.
#'
#' @param x A `IcareStat` object or data.frame of numeric indicators.
#' @param which Character vector of index names, or `NULL` for every index
#'   whose parents can all be resolved. See [derive_presets()].
#' @param mapping Named character vector overriding automatic column matching.
#'
#' @return A data.frame of composite indicators. When `x` is a `IcareStat`, its
#'   `derived.data` and `derived.info` slots are also updated. Attributes
#'   `"mapping"` (canonical variable -> actual column used) and `"pct_only"`
#'   (variables that resolved to percentages only) are attached, so the exact
#'   columns and their units can be reported in a manuscript.
#'
#' @export
#'
#' @examples
#' x <- data.frame(
#'   Neutrophil_count = c(4, 5, 6, 7),
#'   Lymphocyte_count = c(2, 1, 3, 1.5),
#'   Platelet_count   = c(200, 250, 180, 300)
#' )
#' derive_preset(x)
derive_preset <- function(x, which = NULL, mapping = NULL) {
  mat <- .as_matrix(x)
  res <- .resolve_mapping(names(mat), mapping)
  pct_only <- attr(res, "pct_only")
  if (is.null(pct_only)) pct_only <- character(0L)

  cat0 <- derive_presets()
  if (!is.null(which)) {
    miss <- setdiff(which, cat0$name)
    if (length(miss)) {
      stop(sprintf("Unknown index/indices: %s", paste(miss, collapse = ", ")),
           call. = FALSE)
    }
    cat0 <- cat0[cat0$name %in% which, , drop = FALSE]
  }

  ops <- .op_catalogue()
  cols   <- list()
  ledger <- list()
  k      <- 0L
  blocked <- character(0L)

  for (i in seq_len(nrow(cat0))) {
    want <- trimws(strsplit(cat0$parents[i], " ?[x/] ?")[[1]])
    ## 1.0.5 (A8): never compute a count-based ratio from percentage
    ## columns. If a canonical variable resolved to percentages only, skip the
    ## indices that need it and say so instead of quietly returning pct/pct.
    if (length(intersect(want, pct_only))) {
      blocked <- c(blocked, cat0$name[i])
      next
    }
    if (!all(want %in% names(res))) next
    if (length(unique(want)) < length(want)) next
    op <- ops[[cat0$op[i]]]
    if (is.null(op)) next

    vars <- unname(res[want])
    args <- lapply(vars, function(v) mat[[v]])

    ok <- do.call(op$valid, unname(args))
    v <- rep(NA_real_, nrow(mat))
    if (any(ok)) {
      v[ok] <- suppressWarnings(do.call(op$fn, lapply(args, `[`, ok)))
    }
    v[!is.finite(v)] <- NA_real_

    k <- k + 1L
    cols[[k]] <- v
    ledger[[k]] <- list(
      name      = cat0$name[i],
      expr      = do.call(op$expr, as.list(want)),
      vars      = vars,
      op        = op$name,
      family    = op$family,
      arity     = op$arity,
      transform = "identity"
    )
  }

  if (k == 0L) {
    if (length(pct_only)) {
      stop(sprintf(paste0(
        "Only percentage columns were found for %s. Composite ratios such as ",
        "NLR are defined on absolute counts; substituting percentages gives ",
        "a different, non-comparable index. Supply absolute counts, or pass ",
        "an explicit `mapping` if percentages are really what you intend."),
        paste(pct_only, collapse = ", ")), call. = FALSE)
    }
    stop("None of the requested indices could be resolved from the data ",
         "columns. Supply an explicit `mapping`.", call. = FALSE)
  }
  if (length(blocked)) {
    warning(sprintf(paste0(
      "Skipped %s: only percentage columns were available for %s. Supply ",
      "absolute counts or an explicit `mapping` to compute them."),
      paste(blocked, collapse = ", "),
      paste(intersect(pct_only, unique(unlist(lapply(
        cat0$parents[cat0$name %in% blocked],
        function(s) trimws(strsplit(s, " ?[x/] ?")[[1]]))))),
        collapse = ", ")), call. = FALSE)
  }

  names(cols) <- vapply(ledger, function(z) z$name, character(1))
  out <- data.frame(cols, check.names = FALSE, row.names = rownames(mat))
  attr(out, "ledger") <- ledger
  ## Record what was actually used, so a manuscript can state the columns
  ## and their units rather than the canonical names.
  attr(out, "mapping") <- res
  attr(out, "pct_only") <- pct_only

  if (methods::is(x, "IcareStat")) {
    x@derived.data <- out
    x@derived.info <- ledger
    return(x)
  }
  out
}
