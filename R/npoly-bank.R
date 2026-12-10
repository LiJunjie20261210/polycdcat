# =============================================================================
#                   polytomous nonparametric item bank
# -----------------------------------------------------------------------------
#
#   eta_c[[j]]   S_j x 2^K     Conjunctive ideal response eta^(c) (from Qc, 0/1)
#   eta_d[[j]]   S_j x 2^K     Disjunctive ideal response eta^(d) (from Qc, 0/1)
#   eta_w[[j]]   S_j x 2^K     Weighted ideal response eta^(w) (calibration output; continuous; may be NULL)
#   irp          J x 2^K       Ideal scores (sequential scoring, 0..m_j)
#
#
# =============================================================================


#' Build a polytomous nonparametric item bank from a category-level Q-matrix
#'
#' A bank is the object every other `npoly_*` function consumes. It stores the
#' Q-matrix, the ideal category responses, the ideal scores and the collapsed
#' classes, all of which follow from `Qc` alone, so building a bank needs no
#' data and no calibration. Only the optional weighted ideal response `eta_w`
#' requires data, and it is produced by [npoly_calibrate()].
#'
#' With `eta_w = NULL` the bank is still fully usable: `MD_NDI` and `RANDOM`
#' read the ideal scores only, so they work out of the box. `GMD_NDI` needs
#' `eta_w`; calling it on an uncalibrated bank raises an error rather than
#' silently falling back to `MD_NDI`, because the two answer different
#' questions.
#'
#' The ideal responses are *sequential*. For step `h`, only the attributes
#' measured by steps `1..h` matter, which makes both `eta^(c)` and `eta^(d)`
#' 0/1 and monotone in `h`: a person who has not completed step `h-1` cannot
#' have completed step `h`.
#'
#' @param Qc Category-level Q-matrix. A numeric matrix with one row per
#'   (item, step) pair, in this column order:
#'   \enumerate{
#'     \item item id, an integer in `1..J`;
#'     \item step id, an integer in `1..S_j` for item `j` (note: the number of
#'       *categories* of an item is `S_j + 1`, so a 3-category item has two
#'       steps and therefore two rows);
#'     \item one 0/1 column per attribute, entry 1 meaning "step `h` measures
#'       this attribute".
#'   }
#'   Rows may be given in any order; they are sorted by (item, step) internally
#'   and the result is stored unnamed. Item ids must be exactly `1..J` and step
#'   ids exactly `1..S_j`; a step with no attribute, `NA`, or a non-whole id
#'   raises an error.
#' @param eta_w Weighted ideal category response; `NULL` (default) means
#'   "not calibrated". A list of length `J` whose `j`-th element is an
#'   `S_j x 2^K` numeric matrix, one row per step and one column per attribute
#'   pattern in the row order of [cdcat_patterns()] (the same order as
#'   `bank$patterns`). Entries lie in `[0, 1]` with no `NA`, and should fall
#'   between `eta^(c)` and `eta^(d)`; `w = 1` reproduces `eta^(c)` and `w = 0`
#'   reproduces `eta^(d)`.
#'   The matrix must be **constant within each collapsed class** of that step,
#'   i.e. patterns that agree on the attributes of steps `1..h` must receive the
#'   same value; otherwise the item would behave as if it measured attributes it
#'   does not measure, and an error is raised that names the item, the step and
#'   the offending within-class range. Use [npoly_calibrate()] to obtain a
#'   valid `eta_w` instead of hand-building one.
#' @param weights Optional weight table, stored for traceability only and never
#'   used in any computation. A list of length `sum(S_j)`: element `idx` belongs
#'   to the `idx`-th (item, step) pair in flattened order and is a named numeric
#'   vector mapping each collapsed-class name to its estimated `w`. This is
#'   exactly the `weights` element of an [npoly_calibrate()] result.
#' @param source Optional free-text note describing where the bank came from
#'   (for example `"calibrated on N = 300"`). Stored and shown by `print()`
#'   only; it never affects computation.
#'
#' @return An object of class `npoly_bank`, a list with elements:
#'   \describe{
#'     \item{`Qc`}{the validated Q-matrix, `sum(S_j) x (K + 2)`, unnamed and
#'       sorted by (item, step).}
#'     \item{`K`, `J`}{number of attributes and number of items, both scalars.}
#'     \item{`items`}{integer vector of length `J`; the item ids, always
#'       `1..J`.}
#'     \item{`max_score`}{integer vector of length `J`; `max_score[j]` is the
#'       number of steps of item `j`, i.e. its maximum score (categories minus
#'       one).}
#'     \item{`patterns`}{the `2^K x K` attribute pattern table from
#'       [cdcat_patterns()]; every matrix below uses these rows as columns.}
#'     \item{`eta_c`, `eta_d`}{lists of length `J`; element `j` is the
#'       conjunctive / disjunctive ideal category response of item `j`, an
#'       `S_j x 2^K` 0/1 matrix that is monotone down its rows. The two are
#'       equal on single-attribute steps.}
#'     \item{`eta_w`}{the argument as supplied (normalized to unnamed
#'       matrices), or `NULL`.}
#'     \item{`irp`}{`J x 2^K` integer matrix of ideal *scores*; row `j` equals
#'       the column sums of `eta_c[[j]]`, so entries run from 0 to
#'       `max_score[j]`. This is what `MD_NDI` and `RANDOM` read.}
#'     \item{`esc`}{`J x 2^K` matrix of expected scores, the column sums of
#'       `eta_w`, or `NULL` when `eta_w` is `NULL`.}
#'     \item{`stack_c`, `stack_d`, `stack_w`}{the lists `eta_c`, `eta_d`,
#'       `eta_w` row-bound into `sum(S_j) x 2^K` matrices (`stack_w` is
#'       `NULL` when uncalibrated); used by the vectorised item-selection code.}
#'     \item{`rows_of`}{list of length `J`; `rows_of[[j]]` gives the rows of
#'       item `j` in the flattened `sum(S_j)` index space, so
#'       `stack_c[rows_of[[j]], ] == eta_c[[j]]`.}
#'     \item{`collapsed`}{list of length `sum(S_j)`; element `idx` is a named
#'       list of integer vectors. Each component is one collapsed class (a set
#'       of pattern rows that agree on the attributes of steps `1..h`) and its
#'       name is the concatenated 0/1 key of those attributes.}
#'     \item{`scen_rows`, `scen_item`}{precomputed flattened row indices and
#'       item indices of all (item, retained scenario) pairs; internal caches
#'       that let [npoly_index()] avoid rebuilding them at every step.}
#'     \item{`weights`, `source`}{the corresponding arguments, stored as-is.}
#'   }
#'   `print()` shows a four-line summary (`Items`, `Attributes`, `Max score`,
#'   `Weighted ideal`) and returns the bank invisibly.
#'
#' @details
#' \strong{What is derived and what is not.} Everything except `eta_w` is a
#' deterministic function of `Qc`, so two calls with the same `Qc` give
#' identical `eta_c`, `eta_d`, `irp` and `collapsed`. `eta_w` is *never*
#' derived from `eta_c`; treating `w = 1` as if it were calibrated would make
#' `GMD_NDI` silently equal `MD_NDI`.
#'
#' \strong{Conjunctive versus disjunctive.} For step `h` with attribute set
#' `A_h`, and writing `D_h = union of A_1..A_h` for the attributes seen so far,
#' \deqn{\eta^{(c)}_{jh}(\alpha) = \prod_{b \le h} 1\{ \alpha_b = 1 \text{ for all } b \in A_b \}}
#' \deqn{\eta^{(d)}_{jh}(\alpha) = \prod_{b \le h} 1\{ \alpha_b = 1 \text{ for some } b \in A_b \}}
#' so `eta^(c) <= eta^(d)` elementwise and both are 0/1. On a step that
#' measures a single attribute the two coincide, which is why banks built mostly
#' from single-attribute steps carry little information about `w`.
#'
#' \strong{The collapsed-class constraint.} Step `h` of item `j` depends on the
#' attributes in `D_h` only, so two patterns that agree on `D_h` are
#' indistinguishable at that step. Requiring `eta_w` to be constant within each
#' such class is therefore not a convenience but a consistency condition; the
#' calibration in [npoly_calibrate()] enforces it by construction.
#'
#' \strong{Cost.} The object stores `2 * sum(S_j) * 2^K` doubles for
#' `eta_c`/`eta_d` plus `J * 2^K` integers for `irp`; for `J = 300`,
#' `K = 5` and three steps per item this is about 30 MB, and construction takes
#' well under a second.
#'
#' @references
#' Li, J., Zheng, H., Kang, C., & Zeng, L. (2023). An efficient non-parametric
#' item selection method for polytomous scoring CD-CAT. \emph{CE-JEME}, 4(4),
#' Article 5. \doi{10.59863/INDP7038}
#'
#' @seealso [npoly_calibrate()] to fill in `eta_w`; [npoly_index()] and
#'   [npoly_run()] to use the bank; [npoly_bank_details()] for a per-item
#'   summary; [cdcat_patterns()] for the pattern order.
#' @family npoly bank
#'
#' @examples
#' ## ---- 1) the smallest possible bank: 2 items, 3 categories (2 steps) each
#' Qc <- rbind(c(1, 1, 1, 0),   # item 1, step 1 -> A1
#'             c(1, 2, 0, 1),   # item 1, step 2 -> A2
#'             c(2, 1, 0, 1),   # item 2, step 1 -> A2
#'             c(2, 2, 1, 1))   # item 2, step 2 -> A1 and A2
#' bank <- npoly_bank(Qc)
#' bank
#' c(J = bank$J, K = bank$K)          # 2 items, 2 attributes
#' bank$max_score                     # 2 steps each, so 3 categories
#' dim(bank$patterns)                 # 4 x 2 = (2^K) x K
#'
#' ## ideal category responses are 0/1 and monotone down the rows
#' bank$eta_c[[1]]                    # 2 x 4
#' bank$eta_d[[1]]
#' bank$irp                           # J x 2^K ideal scores
#'
#' ## ---- 2) an uncalibrated bank still supports the non-calibrated methods
#' is.null(bank$eta_w)                # TRUE
#' npoly_index(bank, "MD_NDI", responses = 1, administered = 1)
#' ## GMD_NDI explains what is missing instead of silently degrading
#' tryCatch(npoly_index(bank, "GMD_NDI", responses = 1, administered = 1),
#'          error = function(e) conditionMessage(e))
#'
#' \donttest{
#' ## ---- 3) calibration supplies eta_w, which switches GMD_NDI on
#' dat <- npoly_gen_data(Qc, N = 300, model = "DINA", gs.parm = c(0.15, 0.15),
#'                      seed = 12)$dat
#' cal <- npoly_calibrate(dat, Qc)
#' dim(cal$eta_w[[1]])                # 2 x 4, same shape as eta_c
#' cal$esc[1, ]                       # expected score = column sums of eta_w
#' cal$source                         # provenance note set by npoly_calibrate()
#' }
#' @export
npoly_bank <- function(Qc, eta_w = NULL, weights = NULL, source = NULL) {
  Qc <- .npoly_check_qc(Qc)
  K  <- ncol(Qc) - 2L
  items <- as.integer(sort(unique(Qc[, 1L])))
  J  <- length(items)
  ks <- cdcat_patterns(K)
  L  <- nrow(ks)

  ## steps per item = maximum score
  max_score <- integer(J)
  for (i in seq_len(J)) max_score[i] <- sum(Qc[, 1L] == items[i])

  eta_c <- vector("list", J)
  eta_d <- vector("list", J)
  for (i in seq_len(J)) {
    rows <- which(Qc[, 1L] == items[i])
    ec <- .npoly_eta(Qc[rows, -(1:2), drop = FALSE], ks, conjunctive = TRUE)
    ed <- .npoly_eta(Qc[rows, -(1:2), drop = FALSE], ks, conjunctive = FALSE)
    ## conjunctive is stricter than disjunctive: elementwise eta^(c) <= eta^(d)
    eta_c[[i]] <- ec
    eta_d[[i]] <- ed
  }

  ## ideal score IRP = sum_h eta^(c)
  irp <- matrix(0L, J, L)
  for (i in seq_len(J)) irp[i, ] <- as.integer(colSums(eta_c[[i]]))

  ## weighted ideal response (optional)
  if (!is.null(eta_w)) {
    if (!is.list(eta_w) || length(eta_w) != J) {
      .cdcat_abort("`eta_w` must be a list of length ", J, ".")
    }
    for (i in seq_len(J)) {
      if (!identical(dim(eta_w[[i]]), c(max_score[i], L))) {
        .cdcat_abort("`eta_w[[", i, "]]` must be a ", max_score[i], " x ", L,
                     " matrix.")
      }
      if (anyNA(eta_w[[i]]) || any(eta_w[[i]] < -1e-8) ||
          any(eta_w[[i]] > 1 + 1e-8)) {
        .cdcat_abort("`eta_w[[", i, "]]` must be in [0, 1] with no NA.")
      }
    }
    eta_w <- lapply(eta_w, unname)
    ## vapply yields L x J; transpose to J x L (also correct when J = 1)
    esc <- t(vapply(seq_len(J), function(i) colSums(eta_w[[i]]), numeric(L)))
  } else {
    esc <- NULL
  }

  ## flattening: compress (item, category) into one row, easing classification and item selection
  rows_of <- vector("list", J)
  start <- 1L
  for (i in seq_len(J)) {
    rows_of[[i]] <- seq.int(start, start + max_score[i] - 1L)
    start <- start + max_score[i]
  }

  ## collapsed classes: the grouping induced by the "attributes of the first h steps"
  collapsed <- .npoly_collapsed(Qc, ks, max_score)

  ## eta_w must be **constant within the same collapsed class**:
  ## step h depends only on the attributes of the first h steps; same-class patterns are indistinguishable here;
  ## differing values within a class would let the item "know" attributes it does not measure.
  if (!is.null(eta_w)) {
    for (j in seq_len(J)) {
      for (h in seq_len(max_score[j])) {
        cls <- collapsed[[rows_of[[j]][h]]]
        v   <- eta_w[[j]][h, ]
        rng <- max(vapply(cls, function(ii) diff(range(v[ii])), numeric(1)))
        if (rng > 1e-8) {
          rows <- which(Qc[, 1L] == j)
          need <- which(colSums(Qc[rows[seq_len(h)], -(1:2), drop = FALSE]) > 0)
          .cdcat_abort("Item ", j, ", step ", h, ": `eta_w` must be constant within a collapsed class (this step measures only attributes ",
                       paste(need, collapse = ","), "; within-class range ", signif(rng, 3),
                       "), so patterns in the same class cannot be distinguished.")
        }
      }
    }
  }

  out <- list(
    Qc        = unname(Qc),
    K         = K,
    J         = J,
    items     = items,
    max_score = as.integer(max_score),
    patterns  = ks,
    eta_c     = lapply(eta_c, unname),
    eta_d     = lapply(eta_d, unname),
    eta_w     = eta_w,
    irp       = unname(irp),
    esc       = unname(esc),
    stack_c   = unname(do.call(rbind, eta_c)),
    stack_d   = unname(do.call(rbind, eta_d)),
    stack_w   = if (is.null(eta_w)) NULL else unname(do.call(rbind, eta_w)),
    rows_of   = rows_of,
    ## precomputed: flattened row indices and item indices of all (item, retained scenario) pairs,
    ## used to vectorize npoly_index() (avoids rebuilding at every selection step)
    scen_rows = .npoly_scen_rows(rows_of, max_score),
    scen_item = .npoly_scen_item(max_score),
    collapsed = collapsed,
    weights   = weights,
    source    = source
  )
  class(out) <- "npoly_bank"
  out
}


#' Per-item summary of a nonparametric bank
#'
#' Collapses a bank to one row per item so that a bank can be inspected at a
#' glance: how many steps and categories each item has, how wide its ideal
#' scores are, how many collapsed classes its steps induce, and whether the
#' bank has been calibrated. Useful for checking a hand-built `Qc` before
#' running a CAT, and for reporting the structure of a bank in a paper.
#'
#' @param bank An `npoly_bank`, typically from [npoly_bank()]. Anything else
#'   raises an error.
#'
#' @return A data frame with one row per item and the columns
#'   \describe{
#'     \item{`item`}{integer item id, `1..J`.}
#'     \item{`n_steps`}{number of steps, equal to `bank$max_score`.}
#'     \item{`n_cat`}{number of categories, `n_steps + 1`.}
#'     \item{`irp_range`}{character, `"min-max"` of that item's ideal scores
#'       across the `2^K` patterns, e.g. `"0-2"`.}
#'     \item{`n_class`}{total number of collapsed classes over all steps of the
#'       item; a larger number means the steps are more informative about the
#'       attribute profile.}
#'     \item{`has_eta_w`}{logical, `TRUE` when the bank is calibrated.}
#'   }
#'   Rows are in item order; `stringsAsFactors` is `FALSE`.
#'
#' @seealso [npoly_bank()], [npoly_run()]
#' @family npoly bank
#'
#' @examples
#' Qc <- rbind(c(1, 1, 1, 0), c(1, 2, 0, 1),
#'             c(2, 1, 0, 1), c(2, 2, 1, 1))
#' npoly_bank_details(npoly_bank(Qc))
#'
#' \donttest{
#' ## after calibration the last column flips to TRUE
#' dat <- npoly_gen_data(Qc, N = 300, model = "DINA", gs.parm = c(0.15, 0.15),
#'                      seed = 12)$dat
#' npoly_bank_details(npoly_calibrate(dat, Qc))
#' }
#' @export
npoly_bank_details <- function(bank) {
  if (!inherits(bank, "npoly_bank")) {
    .cdcat_abort("`bank` must be an npoly_bank.")
  }
  ## collapsed is flattened over "item x category", length = sum S_j; aggregate it per item here
  per_h <- vapply(bank$collapsed, function(cj) length(cj), integer(1))
  n_cls <- vapply(seq_len(bank$J), function(j) {
    idx <- seq.int(sum(bank$max_score[seq_len(j - 1L)]) + 1L,
                   sum(bank$max_score[seq_len(j)]))
    sum(per_h[idx])
  }, integer(1))
  data.frame(
    item      = seq_len(bank$J),
    n_steps   = bank$max_score,
    n_cat     = bank$max_score + 1L,
    irp_range = apply(bank$irp, 1L, function(x) paste0(min(x), "-", max(x))),
    n_class   = n_cls,
    has_eta_w = !is.null(bank$eta_w),
    stringsAsFactors = FALSE
  )
}


#' Print an `npoly_bank`
#'
#' Shows the size of the bank (`Items`, `Attributes`), the range of maximum
#' scores with the corresponding category counts, whether the bank carries a
#' weighted ideal response, and the `source` note when one was supplied.
#'
#' @param x An `npoly_bank`.
#' @param ... Ignored, present for S3 consistency.
#'
#' @return `x`, invisibly.
#' @seealso [npoly_bank()]
#' @family npoly bank
#'
#' @examples
#' Qc <- rbind(c(1, 1, 1, 0), c(1, 2, 0, 1))
#' print(npoly_bank(Qc, source = "built in the example"))
#' @export
print.npoly_bank <- function(x, ...) {
  cat("<npoly_bank>\n")
  cat("  Items         :", x$J, "\n")
  cat("  Attributes    :", x$K, "\n")
  cat("  Max score     :", paste(range(x$max_score), collapse = "-"),
      " (categories ", paste(range(x$max_score + 1L), collapse = "-"), ")\n")
  cat("  Weighted ideal:", if (is.null(x$eta_w)) "not calibrated (eta_w = NULL)" else "calibrated", "\n")
  if (!is.null(x$source)) cat("  Source        :", x$source, "\n")
  invisible(x)
}


# -----------------------------------------------------------------------------

#' Conjunctive / disjunctive ideal category responses
#'
#' Conjunctive: `eta^(c)_jh = prod_{b<=h} 1{all attributes of step b are mastered}`
#' Disjunctive: `eta^(d)_jh = prod_{b<=h} 1{at least one attribute of step b is mastered}`
#' Returns a 0/1 matrix of size `S_j x 2^K`.
#' @noRd
.npoly_eta <- function(qrows, ks, conjunctive = TRUE) {
  m <- nrow(qrows)
  L <- nrow(ks)
  out <- matrix(0, m, L)
  for (a in seq_len(L)) {
    acc <- 1
    for (h in seq_len(m)) {
      need <- which(qrows[h, ] == 1)
      ok <- if (length(need) == 0L) FALSE
            else if (conjunctive) all(ks[a, need] == 1L)
            else any(ks[a, need] == 1L)
      acc <- acc * as.numeric(ok)
      out[h, a] <- acc
    }
  }
  out
}


#' Collapsed attribute classes
#'
#' For every (item, category h) the effective attributes are the **union of the attributes of the first h steps**;
#'
#' @return A list of length `sum S_j`; element `idx` is a named list (class name -> pattern row indices).
#' @noRd
.npoly_collapsed <- function(Qc, ks, max_score) {
  J <- length(max_score)
  out <- vector("list", sum(max_score))
  idx <- 0L
  for (j in seq_len(J)) {
    rows <- which(Qc[, 1L] == j)
    for (h in seq_len(max_score[j])) {
      idx <- idx + 1L
      need <- which(colSums(Qc[rows[seq_len(h)], -(1:2), drop = FALSE]) > 0)
      key <- apply(ks[, need, drop = FALSE], 1L, paste0, collapse = "")
      out[[idx]] <- split(seq_len(nrow(ks)), key)
    }
  }
  out
}
