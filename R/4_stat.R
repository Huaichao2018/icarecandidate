#' IcareStat: container for raw, cleaned and derived indicators
#'
#' @description
#' An S4 container that follows a set of clinical indicators through
#' cleaning and derivation. Three data slots hold successive versions of
#' the numeric matrix, and two bookkeeping slots record what was done.
#'
#' @slot raw.data A data.frame. The original input, never modified after
#'   creation.
#' @slot clean.data A data.frame. The cleaned version (types coerced,
#'   missing values imputed, outliers handled).
#' @slot derived.data A data.frame. Composite indicators derived from
#'   `clean.data`.
#' @slot info.data A data.frame. Per-sample metadata, aligned by row name.
#' @slot derived.info A list. The provenance ledger, one entry per column
#'   of `derived.data`.
#' @slot group_col Character or NULL. The name of the outcome column.
#' @slot variable.types A list with elements `numeric_vars`,
#'   `categorical_vars` and `vars_to_encode`.
#'
#' @return An object of class `IcareStat`.
#' @export
#'
#' @examples
#' x <- data.frame(a = c(1, 2, 3, 4), b = c(2, 5, 1, 8), grp = c(0, 0, 1, 1))
#' s <- create_stat(x, group_col = "grp")
#' s@raw.data
IcareStat <- methods::setClass(
  Class = "IcareStat",
  slots = c(
    raw.data       = "data.frame",
    clean.data     = "data.frame",
    derived.data   = "data.frame",
    info.data      = "data.frame",
    derived.info   = "list",
    group_col      = "ANY",
    variable.types = "list"
  ),
  prototype = list(
    raw.data       = data.frame(),
    clean.data     = data.frame(),
    derived.data   = data.frame(),
    info.data      = data.frame(),
    derived.info   = list(),
    group_col      = NULL,
    variable.types = list()
  ),
  validity = function(object) {
    for (s in c("raw.data", "clean.data", "derived.data", "info.data")) {
      if (!is.data.frame(slot(object, s))) {
        return(sprintf("Slot '%s' must be a data.frame", s))
      }
    }
    if (!is.list(object@derived.info)) return("Slot 'derived.info' must be a list")
    if (!is.list(object@variable.types)) return("Slot 'variable.types' must be a list")

    pairs <- list(
      c("clean.data",   "info.data"),
      c("derived.data", "info.data")
    )
    for (p in pairs) {
      a <- slot(object, p[1]); b <- slot(object, p[2])
      if (nrow(a) > 0 && nrow(b) > 0 && !setequal(rownames(a), rownames(b))) {
        return(sprintf("Row names of '%s' and '%s' must match", p[1], p[2]))
      }
    }
    if (nrow(object@derived.data) > 0 && length(object@derived.info) > 0) {
      if (!setequal(names(object@derived.data),
                    vapply(object@derived.info, function(z) z$name, character(1)))) {
        return("'derived.info' must describe exactly the columns of 'derived.data'")
      }
    }
    TRUE
  }
)

#' Create an IcareStat object
#'
#' @description
#' Wraps a raw data matrix and optional sample metadata into a `IcareStat`
#' object. Column names are normalised (spaces and non-alphanumeric
#' characters become underscores, duplicates are made unique) so that
#' derived indicator names stay syntactically valid.
#'
#' @param raw.data A data.frame or coercible matrix of indicators.
#'   Samples are rows, indicators are columns.
#' @param info.data A data.frame of per-sample metadata, or NULL. Row names
#'   must match those of `raw.data` when supplied.
#' @param group_col Character. Name of the column carrying the outcome of
#'   interest, or NULL.
#'
#' @return An object of class `IcareStat` with `raw.data` populated.
#' @export
#'
#' @examples
#' x <- data.frame(a = c(1, 2, 3, 4), b = c(2, 5, 1, 8), grp = c(0, 0, 1, 1))
#' s <- create_stat(x, group_col = "grp")
#' class(s)
create_stat <- function(raw.data, info.data = NULL, group_col = NULL) {
  if (is.matrix(raw.data)) raw.data <- as.data.frame(raw.data, check.names = FALSE)
  if (!is.data.frame(raw.data)) {
    stop("`raw.data` must be a data.frame or a matrix.", call. = FALSE)
  }
  if (is.null(rownames(raw.data)) || any(rownames(raw.data) == "")) {
    stop("`raw.data` must have non-empty row names identifying each sample.",
         call. = FALSE)
  }
  names(raw.data) <- .normalise_names(names(raw.data))

  if (!is.null(group_col)) group_col <- .normalise_names(group_col)

  if (is.null(info.data)) {
    info.data <- data.frame(row.names = rownames(raw.data))
  } else {
    if (is.matrix(info.data)) info.data <- as.data.frame(info.data, check.names = FALSE)
    names(info.data) <- .normalise_names(names(info.data))
    if (!setequal(rownames(info.data), rownames(raw.data))) {
      stop("Row names of `info.data` must match those of `raw.data`.", call. = FALSE)
    }
  }
  if (!is.null(group_col) && !(group_col %in% names(info.data))) {
    if (group_col %in% names(raw.data)) {
      info.data[[group_col]] <- raw.data[[group_col]]
    } else {
      stop(sprintf("`group_col` ('%s') was not found in `info.data` or `raw.data`.",
                   group_col), call. = FALSE)
    }
  }

  ## The outcome is metadata, not a feature: keep it out of the type ledger so
  ## it is never treated as a candidate parent indicator.
  feat_nms <- setdiff(names(raw.data), group_col)
  types <- .diagnose_types(raw.data[, feat_nms, drop = FALSE])

  methods::new("IcareStat",
               raw.data       = raw.data,
               info.data      = info.data,
               group_col      = group_col,
               variable.types = types)
}

#' Normalise column names to valid R identifiers
#'
#' Replaces spaces with underscores, drops characters outside
#' `[A-Za-z0-9_.]`, and makes duplicates unique.
#'
#' @param x Character vector of names.
#' @return A character vector of normalised names.
#' @keywords internal
.normalise_names <- function(x) {
  y <- gsub(" ", "_", x)
  y <- gsub("[^[:alnum:]_.]", "", y)
  y[is.na(y) | y == ""] <- paste0("V", seq_len(sum(is.na(y) | y == "")))
  make.unique(y)
}

#' Classify columns as numeric or categorical
#'
#' A column is numeric when it is numeric/integer; otherwise it is treated
#' as categorical. Categorical columns with a manageable number of levels
#' are additionally flagged for one-hot encoding.
#'
#' @param x A data.frame.
#' @param max_levels Integer. Categorical columns with no more than this
#'   many distinct levels are flagged in `vars_to_encode`.
#' @return A list with `numeric_vars`, `categorical_vars` and
#'   `vars_to_encode`.
#' @keywords internal
.diagnose_types <- function(x, max_levels = 10L) {
  isnum <- vapply(x, function(z) is.numeric(z) || is.integer(z), logical(1))
  num <- names(x)[isnum]
  cat_vars <- names(x)[!isnum]
  nlev <- vapply(x[cat_vars], function(z) length(unique(z[!is.na(z)])), integer(1))
  list(
    numeric_vars     = num,
    categorical_vars = cat_vars,
    vars_to_encode   = cat_vars[nlev <= max_levels & nlev >= 2L]
  )
}
