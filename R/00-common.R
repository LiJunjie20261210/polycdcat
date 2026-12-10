#' polycdcat: a polytomous toolkit for cognitive diagnostic computerized adaptive testing
#'
#'
#' * `p01_`: dichotomous scoring, parametric (KL / PWKL / MPWKL / GDI / exposure control)
#' * `n01_`: dichotomous scoring, nonparametric (NPC / GNPC frameworks, 8 selection rules)
#' * `ppoly_`: polytomous scoring, parametric (Gao et al. 2019)
#'
#' Four modules share the pattern row order of `cdcat_patterns()` and do not call one another.
#' Parameter estimation and data simulation are delegated to the `GDINA` package.
#' @keywords internal
"_PACKAGE"

# =============================================================================
# 00-common.R  --  package-wide shared utilities (the only file modules may share)
# -----------------------------------------------------------------------------
# Reserved for rules shared by all modules; never for method implementations.
# Holds only the conventions every module must follow; no method code lives here.
# Keep it short (< 60 lines of code): editing this file changes the whole package.
#
# What lives here:
#   %||%                 null coalescing helper
#   .cdcat_abort()       single error path (class cdcat_error)
#   .cdcat_pattern_key() pattern matrix -> row keys
#   cdcat_patterns()     attribute patterns (the row-order authority)
# Contents:
#   %||%                 null default
#   .cdcat_abort()       unified error (class cdcat_error)
#   .cdcat_pattern_key() pattern matrix -> string key
#   cdcat_patterns()     attribute pattern table (single row-order convention)
#   cdcat_pattern_id()   pattern -> row index
#
# [ROW ORDER] All matrix columns (bank p1, IRP, posterior vector post) follow
#   the row order of GDINA::attributepattern(K).
#   Rows are grouped by the number of mastered attributes, lexicographic within a group:
#     for K = 3: 000; 100, 010, 001; 110, 101, 011; 111.
#   for K = 2 that is 00, 10, 01, 11, which is **not** binary counting order (00, 01, 10, 11).
# [ROW ORDER] Every matrix column (bank p1, IRP, posterior post) follows the
#   row order of GDINA::attributepattern(K).
#   For K = 2 that is 00, 10, 01, 11 -- but that is a coincidence: rows are
#   actually grouped by the number of mastered attributes, lexicographic within
#   a group, so for K = 3 the order is 000; 100, 010, 001; 110, 101, 011; 111.
#   It is NOT binary counting order (00, 01, 10, 11). A wrong order silently
#   corrupts every result, so the convention is implemented exactly once here.
# =============================================================================


#' Null default
#'
#' @param x,y Any R objects.
#' @return `x` when it is not `NULL`, else `y`.
#' @param x,y Any values.
#' @return `x` unless it is `NULL`, in which case `y`.
#' @noRd
`%||%` <- function(x, y) if (is.null(x)) y else x


#' Unified error
#'
#' @param ... Message parts; variables are interpolated via `paste0()`.
#' @param call Call recorded on the condition; `NULL` by default.
#' @return No return value; the call always fails with class `cdcat_error`.
#' @param ... Pasted together with `paste0()` to form the message.
#' @param call Call shown in the condition, default `NULL`.
#' @return Never returns; always signals an error of class `cdcat_error`.
#' @noRd
.cdcat_abort <- function(..., call = NULL) {
  stop(structure(class = c("cdcat_error", "error", "condition"),
                 list(message = paste0(...), call = call)))
}


#' Pattern matrix -> string key
#'
#' Collapses each row into a string such as "101"; `match()` on these keys is
#' far faster than comparing patterns column by column.
#'
#' @param m Matrix of patterns, one pattern per row.
#' @return One character key per row of `m`.
#' @param m Pattern matrix, one pattern per row.
#' @return Character vector of length `nrow(m)`.
#' @noRd
.cdcat_pattern_key <- function(m) apply(m, 1L, paste0, collapse = "")


#' Attribute pattern table
#'
#' @param K Dimensionality: the number of attributes.
#' @return Integer matrix of `2^K` rows by `K` columns, columns named `A1`...`AK`,
#'   in the order of [GDINA::attributepattern()].
#' @param K Number of attributes.
#' @return An integer matrix with `2^K` rows and `K` columns, named `A1`...`AK`,
#'   in the order of [GDINA::attributepattern()].
#' @examples
#' ks <- cdcat_patterns(3)
#' head(ks)
#' colSums(ks)                 # times each attribute is mastered
#' ## Row order is a package-wide convention: every module uses this table
#' @export
cdcat_patterns <- function(K) {
  if (!is.numeric(K) || length(K) != 1L || is.na(K) ||
      K < 1L || K != as.integer(K)) {
    .cdcat_abort("`K` must be a single integer >= 1.")
  }
  K <- as.integer(K)
  ks <- GDINA::attributepattern(K)
  ks <- matrix(as.integer(ks), nrow = nrow(ks), ncol = K)
  colnames(ks) <- paste0("A", seq_len(K))
  ks
}


#' Locate attribute patterns in a pattern table
#'
#' @param alpha A single pattern as a vector, or several patterns as a matrix.
#' @param ks The pattern table, typically from [cdcat_patterns()].
#' @return For every row of `alpha`, its row number in `ks`; `NA` when missing.
#' @param alpha One pattern (vector) or several patterns (matrix).
#' @param ks Pattern table, usually from [cdcat_patterns()].
#' @return Integer vector of row indices of `ks`; `NA` where not found.
#' @examples
#' ks <- cdcat_patterns(3)
#' cdcat_pattern_id(c(1, 1, 0), ks)              # one pattern -> row index
#' cdcat_pattern_id(rbind(c(0, 0, 0), c(1, 1, 1)), ks)
#' cdcat_pattern_id(c(9, 9, 9), ks)              # not in the table -> NA
#' @export
cdcat_pattern_id <- function(alpha, ks) {
  if (is.null(dim(alpha))) alpha <- matrix(alpha, nrow = 1L)
  alpha <- as.matrix(alpha)
  ks <- as.matrix(ks)
  storage.mode(alpha) <- "integer"
  storage.mode(ks) <- "integer"
  if (ncol(alpha) != ncol(ks)) {
    .cdcat_abort("`alpha` and `ks` must have the same number of columns ",
                 "(both equal to the number of attributes K).")
  }
  match(.cdcat_pattern_key(alpha), .cdcat_pattern_key(ks))
}
