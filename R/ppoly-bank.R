# =============================================================================
#                   polytomous item bank
# -----------------------------------------------------------------------------
#
#   probs[[j]]  =  (m_j + 1) x 2^K matrix; row b+1 is P(X_j = b | alpha)
#   irp         =  J x 2^K ideal responses, values 0..m_j
#
# Why a list rather than a 3-D array: m_j can differ across items (ragged),
#
# =============================================================================


#' Build a polytomous item bank
#'
#' Validates a category-level Q-matrix and a list of category-probability
#' matrices, then assembles the `ppoly_bank` object that the parametric
#' polytomous module consumes. Works in the CD-CAT framework of Gao et al.
#' (2019), in which each item is described by its full observed-score
#' distribution \eqn{P(X_j = b \mid \alpha_c)}; the constructor stores those
#' distributions and precomputes the ideal scores, the directed KL table and
#' two auxiliary score matrices. No data are needed when `probs` is supplied:
#' [ppoly_fit()] obtains `probs` by fitting a sequential model and
#' [ppoly_bank_from_parms()] derives them from external item parameters, while
#' the ideal responses always follow the sequential rule of Ma and de la Torre
#' (2016). Unlike the bank of the polytomous nonparametric module, which
#' follows from the Q-matrix alone, this bank is meaningless without `probs`.
#'
#' @param Qc Category-level Q-matrix (Qc). A numeric matrix with one row per
#'   (item, step) pair and at least four columns:
#'   \enumerate{
#'     \item item id, an integer in `1..J`;
#'     \item step id, an integer in `1..S_j` for item `j`, where `S_j` is the
#'       number of steps of item `j`, i.e. its maximum score and its number of
#'       categories minus one;
#'     \item one 0/1 column per attribute, entry 1 meaning "step `h` measures
#'       this attribute".
#'   }
#'   Rows may be given in any order: they are sorted by (item, step)
#'   internally, so the row order of the input never reaches the stored object.
#'   Item ids must be exactly `1..J` and the step ids of item `j` exactly
#'   `1..S_j`; an `NA`, a non-whole id, a step that measures no attribute, or a
#'   non-0/1 attribute entry raises an error. The number of rows of item `j`
#'   defines `max_score[j]`, so a 3-category item contributes two rows.
#' @param probs Category probabilities, one matrix per item. A list of length
#'   `J`, element `j` belonging to item `j`; each element is a numeric matrix
#'   (a data frame is accepted and coerced) of dimension `(m_j + 1) x 2^K`,
#'   where `m_j = max_score[j]` is the number of steps of the item. Row `b + 1`
#'   is \eqn{P(X_j = b \mid \alpha_c)}, so rows run over the score categories
#'   `0..m_j` and not over the steps, and column `c` is the attribute pattern
#'   in row `c` of [cdcat_patterns()]. Entries must be finite and in `[0, 1]`,
#'   and every column must sum to 1 (tolerance `1e-6`); a length mismatch, a
#'   wrong shape, a non-numeric element or a column that does not sum to 1
#'   raises an error. Zero entries are allowed: they make some KL entries
#'   infinite, which the selection methods accept as a maximal score.
#' @param K Number of attributes. A single positive whole number, or `NULL`
#'   (default) to infer it as `ncol(Qc) - 2`. The inferred value is the only
#'   one consistent with `Qc`, so an explicit `K` acts as a self-check: a
#'   non-integer, a value below 1 or a value different from `ncol(Qc) - 2`
#'   raises an error. `K` fixes the width of every `probs[[j]]` (`2^K` columns)
#'   and therefore the row order of `bank$patterns`.
#' @param source Optional provenance note. A single character string such as
#'   `"fitted on N = 500"`, or `NULL` (default) for no note. It is stored
#'   verbatim in `bank$source`, shown by `print()` and otherwise unused: it
#'   never enters a computation and is not validated, so any object is
#'   accepted.
#'
#' @return An object of class `ppoly_bank`, a list with elements:
#'   \describe{
#'     \item{`Qc`}{the validated Q-matrix, `sum(S_j) x (K + 2)`, unnamed and
#'       sorted by (item, step).}
#'     \item{`K`, `J`}{number of attributes and number of items, each a
#'       length-one integer.}
#'     \item{`items`}{numeric vector of length `J`; the item ids, always
#'       `1..J`.}
#'     \item{`max_score`}{integer vector of length `J`; `max_score[j]` is the
#'       maximum score of item `j`, i.e. its number of steps and one less than
#'       its number of categories.}
#'     \item{`patterns`}{the `2^K x K` integer attribute-pattern table from
#'       [cdcat_patterns()], columns named `A1`...`AK`; every matrix below has
#'       one column per row of this table.}
#'     \item{`probs`}{the argument as supplied, normalized to unnamed numeric
#'       matrices; element `j` is the `(m_j + 1) x 2^K` matrix of
#'       \eqn{P(X_j = b \mid \alpha_c)}.}
#'     \item{`irp`}{`J x 2^K` integer matrix of ideal scores under the
#'       sequential rule, entries `0..max_score[j]`; row `j` depends on `Qc`
#'       only, not on `probs`.}
#'     \item{`kl`}{`J x 2^K x 2^K` array; `kl[j, d, c]` is
#'       \eqn{KL(\alpha_d \,\|\, \alpha_c)} for item `j`, read by the four
#'       KL-family selection methods.}
#'     \item{`above`}{`J x 2^K` matrix; `above[j, c]` is
#'       \eqn{P(X_j \ge 1 \mid \alpha_c)}, the success probability that the
#'       GDI selection rule scores.}
#'     \item{`esc`}{`J x 2^K` matrix; `esc[j, c]` is
#'       \eqn{E[X_j \mid \alpha_c]}, the expected score used by
#'       [ppoly_score_accuracy()].}
#'     \item{`source`}{the `source` argument, or `NULL`.}
#'   }
#'   `print()` shows the bank size and the maximum-score range, and returns the
#'   bank invisibly. A bank built by [ppoly_fit()] carries two extra elements,
#'   `fit` and `time`, which this constructor never creates.
#'
#' @details
#' \strong{What is supplied and what is derived.} Only `Qc` and `probs` are
#' inputs. `Qc` alone determines `max_score`, `patterns` and `irp`, while
#' `probs` alone determines `kl`, `above` and `esc`. In particular `irp` is
#' *not* read off the category probabilities, so a hand-built bank and a fitted
#' bank that share `Qc` have identical ideal scores even when their `probs`
#' disagree. Nothing is checked about monotonicity or about the sequential
#' structure of `probs`: the constructor is a validating container, not a
#' model. The category probabilities themselves are usually estimated with the
#' GDINA framework of de la Torre (2011), which [ppoly_fit()] wraps.
#'
#' \strong{Ideal scores.} Write \eqn{A_{jh}} for the attribute set of step
#' \eqn{h} of item \eqn{j} (the 1-columns of that row of `Qc`) and
#' \eqn{\alpha_k} for the mastery indicator of pattern \eqn{\alpha}. The ideal
#' score counts the leading steps whose attributes are all mastered:
#' \deqn{IRP_j(\alpha) = \sum_{h=1}^{m_j} \prod_{b=1}^{h}
#'   1\{ \alpha_k = 1 \ \forall k \in A_{jb} \}}
#' so it is the number of completed steps before the first failure, it lies in
#' \eqn{0..m_j}, and it is cumulative: failing step 2 caps the score at 1
#' whatever steps 3 and later measure. This is the ideal response of the
#' sequential model of Ma and de la Torre (2016).
#'
#' \strong{Directed KL table.} For every item the constructor fills
#' \deqn{KL_j(d, c) = \sum_{b=0}^{m_j}
#'   \log \frac{P(X_j = b \mid \alpha_d)}{P(X_j = b \mid \alpha_c)}
#'   \, P(X_j = b \mid \alpha_d),}
#' where \eqn{d} indexes the distribution that does the weighting and \eqn{c}
#' the one it is compared with, so the entry is
#' \eqn{KL(\alpha_d \,\|\, \alpha_c)} and not its reverse. The direction
#' matters: the selection functions fix \eqn{d} at the current pattern estimate
#' and vary \eqn{c} over the patterns, and swapping the two indices changes the
#' ranking. A term with \eqn{P(X_j = b \mid \alpha_d) = 0} contributes 0, so
#' the table never contains `NaN`; a category that pattern \eqn{\alpha_c} rules
#' out but pattern \eqn{\alpha_d} allows sends the entry to `Inf`, which the
#' selection methods accept as a maximal score.
#'
#' \strong{Auxiliary score matrices.} \eqn{P(X_j \ge 1 \mid \alpha_c) =
#' 1 - P(X_j = 0 \mid \alpha_c)} is stored because the GDI rule weights the
#' dispersion of that probability, and
#' \eqn{E[X_j \mid \alpha_c] = \sum_b b \, P(X_j = b \mid \alpha_c)} is stored
#' because score-level accuracy compares expected totals. Both follow from
#' `probs`, so they cost no extra input but save recomputation at every step of
#' a CAT.
#'
#' \strong{Cost.} Construction is \eqn{O(J \, \bar{m} \, 4^K)}, dominated by
#' the `kl` array, which occupies \eqn{8 \, J \, 4^K} bytes. Measured with three
#' categories per item: `J = 100`, `K = 4` takes about 0.2 s and 0.2 MB for the
#' array (0.3 MB for the whole object), and `J = 300`, `K = 5` takes about 2.8 s
#' and 2.3 MB (2.8 MB whole). The array is built once and reused at every step
#' of every examinee, which is why the quadratic-in-\eqn{2^K} cost is paid here
#' rather than inside the selection loop.
#'
#' The function validates its input and raises an error when
#' \itemize{
#'   \item `Qc` is not numeric, contains `NA`, has a non-0/1 attribute entry, a
#'     step that measures no attribute, or item or step ids that are not
#'     consecutive integers starting at 1;
#'   \item `probs` is not a list, or its length differs from the number of
#'     items;
#'   \item an element of `probs` is not a matrix or data frame, is not numeric,
#'     has the wrong shape, contains `NA` or non-finite values, has entries
#'     outside `[0, 1]`, or has a column that does not sum to 1;
#'   \item `K` is not a positive whole number, or disagrees with
#'     `ncol(Qc) - 2`.
#' }
#'
#' @references
#' Gao, X., Wang, D., Cai, Y., & Tu, D. (2019). Cognitive diagnostic
#' computerized adaptive testing for polytomously scored items.
#' \emph{Journal of Classification}, 37(3), 709--729.
#' \doi{10.1007/s00357-019-09357-x}
#'
#' de la Torre, J. (2011). The generalized DINA model framework.
#' \emph{Psychometrika}, 76(2), 179--199.
#' \doi{10.1007/s11336-011-9207-7}
#'
#' Ma, W., & de la Torre, J. (2016). A sequential cognitive diagnosis model for
#' polytomous responses. \emph{British Journal of Mathematical and Statistical
#' Psychology}. \doi{10.1111/bmsp.12070}
#'
#' @seealso [ppoly_bank_details()] for a per-item summary; [ppoly_fit()] and
#'   [ppoly_bank_from_parms()] for the two ways to obtain `probs`;
#'   [ppoly_index()] and [ppoly_run()] to use the bank; [cdcat_patterns()] for
#'   the pattern order.
#' @family ppoly bank
#'
#' @examples
#' ## ---- 1) the smallest useful bank: 2 items, 3 categories, 2 attributes
#' Qc <- rbind(c(1, 1, 1, 0),   # item 1, step 1 -> A1
#'             c(1, 2, 1, 1),   # item 1, step 2 -> A1 and A2
#'             c(2, 1, 0, 1),   # item 2, step 1 -> A2
#'             c(2, 2, 0, 1))   # item 2, step 2 -> A2
#' p1 <- rbind("0" = c(0.8, 0.2, 0.8, 0.2),
#'             "1" = c(0.2, 0.6, 0.2, 0.6),
#'             "2" = c(0.0, 0.2, 0.0, 0.2))
#' bank <- ppoly_bank(Qc, list(p1, p1))
#' bank
#' c(J = bank$J, K = bank$K)        # 2 items, 2 attributes
#' bank$max_score                   # 2 steps each -> 3 categories
#' dim(bank$probs[[1]])             # 3 x 4: categories x 2^K patterns
#' colSums(bank$probs[[1]])         # all 1: a distribution per pattern
#' bank$irp                         # J x 2^K ideal scores
#' dim(bank$kl)                     # 2 x 4 x 4: J x 2^K x 2^K
#' round(bank$above[1, ], 3)        # P(X >= 1 | pattern), item 1
#' round(bank$esc[1, ], 3)          # expected score, item 1
#'
#' ## ---- 2) the usual route: Q-matrix and item parameters, no fitting
#' Qc2 <- ppoly_gen_Qc(J = 6, K = 3, seed = 1)
#' cp  <- ppoly_make_parms(Qc2, quality = "HD", seed = 2)
#' bank2 <- ppoly_bank_from_parms(Qc2, catprob.parm = cp)
#' bank2                            # the source records the provenance
#' ppoly_bank_details(bank2)        # one row per item
#'
#' \donttest{
#' ## the fitting route: GDINA estimates the category probabilities (about 2 s)
#' d <- ppoly_gen_data(Qc2, N = 200, catprob.parm = cp, seed = 3)
#' fit <- ppoly_fit(d$dat, Qc2)
#' fit                              # source shows the model and fit time
#' dim(fit$probs[[1]])              # 3 x 8: the shape the constructor wants
#' }
#'
#' ## ---- 3) edge cases
#' ## zero probabilities are legal: KL becomes Inf, but never NaN
#' Pz <- rbind(c(0.0, 1.0, 0.0, 1.0),
#'             c(0.5, 0.0, 0.5, 0.0),
#'             c(0.5, 0.0, 0.5, 0.0))
#' bz <- ppoly_bank(rbind(c(1, 1, 1, 0), c(1, 2, 0, 1)), list(Pz))
#' anyNA(bz$kl)                     # FALSE
#' any(is.infinite(bz$kl))          # TRUE
#' ## a column that does not sum to 1 is refused ...
#' tryCatch(ppoly_bank(Qc, list(p1, matrix(0.25, 3, 4))),
#'          error = function(e) conditionMessage(e))
#' ## ... and so is a probs vector of the wrong length
#' tryCatch(ppoly_bank(Qc, list(p1)),
#'          error = function(e) conditionMessage(e))
#' @export
ppoly_bank <- function(Qc, probs, K = NULL, source = NULL) {
  Qc <- .ppoly_check_qc(Qc)
  if (is.null(K)) K <- ncol(Qc) - 2L
  if (!is.numeric(K) || length(K) != 1L || is.na(K) || K < 1L ||
      K != as.integer(K)) {
    .cdcat_abort("`K` must be a positive integer.")
  }
  K <- as.integer(K)
  if (K != ncol(Qc) - 2L) {
    .cdcat_abort("`K` (", K, ") does not match the number of attribute columns in `Qc` (", ncol(Qc) - 2L,
                 ").")
  }
  if (!is.list(probs)) {
    .cdcat_abort("`probs` must be a list.")
  }

  items <- sort(unique(Qc[, 1L]))
  J <- length(items)
  if (length(probs) != J) {
    .cdcat_abort("`probs` has length ", length(probs), ", but the bank has ", J,
                 " items.")
  }

  ## score upper bound of each item = number of steps
  max_score <- integer(J)
  ks <- cdcat_patterns(K)
  for (i in seq_len(J)) {
    max_score[i] <- sum(Qc[, 1L] == items[i])
  }

  ## convert everything to a numeric matrix (tolerate data.frame / tibble)
  probs <- lapply(seq_along(probs), function(i) {
    p <- probs[[i]]
    if (is.data.frame(p)) p <- as.matrix(p)
    if (!is.matrix(p)) {
      .cdcat_abort("`probs[[", i, "]]` must be a matrix or a ",
                   "data frame.")
    }
    if (!is.numeric(p)) {
      .cdcat_abort("`probs[[", i, "]]` must be",
                   " numeric.")
    }
    storage.mode(p) <- "double"
    p
  })

  ## the probability matrix of each item must have m_j + 1 rows, and each column (each pattern) must sum to 1
  for (i in seq_len(J)) {
    want <- max_score[i] + 1L
    if (nrow(probs[[i]]) != want || ncol(probs[[i]]) != nrow(ks)) {
      .cdcat_abort("`probs[[", i, "]]` must be a ", want, " x ", nrow(ks),
                   " matrix, with one row per score category and",
                   " one column per attribute pattern.")
    }
    p <- probs[[i]]
    if (anyNA(p) || any(!is.finite(p))) {
      .cdcat_abort("`probs[[", i, "]]` has NA or non-finite",
                   " entries.")
    }
    if (any(p < -1e-8) || any(p > 1 + 1e-8)) {
      .cdcat_abort("`probs[[", i, "]]` must have all entries",
                   " in [0, 1].")
    }
    cs <- colSums(p)
    if (any(abs(cs - 1) > 1e-6)) {
      .cdcat_abort("Every column of `probs[[", i, "]]` must sum to 1;",
                   " observed range [", round(min(cs), 6), ", ", round(max(cs), 6),
                   "].")
    }
  }

  out <- list(
    Qc        = unname(Qc),
    K         = K,
    J         = J,
    items     = items,
    max_score = unname(as.integer(max_score)),
    patterns  = ks,
    probs     = lapply(probs, unname),
    irp       = .ppoly_irp(Qc, K, max_score),
    kl        = .ppoly_kl_array(probs, K),
    above     = .ppoly_above(probs, max_score),
    esc       = .ppoly_esc(probs),
    source    = source
  )
  class(out) <- "ppoly_bank"
  out
}


#' Summarize a polytomous item bank item by item
#'
#' Collapses a `ppoly_bank` to one row per item so that the design of a bank
#' can be inspected at a glance: how many steps and categories each item has,
#' how many distinct attributes it measures and how wide its ideal scores are.
#' Works in the polytomous parametric CD-CAT framework of Gao et al. (2019) and
#' reads only `Qc`, `max_score` and `irp`, so a hand-built bank and a fitted
#' bank are summarized the same way. Nothing is estimated, no random number is
#' consumed and the bank is not modified. Useful for checking a hand-written
#' Q-matrix before running a CAT, and for reporting the structure of a bank in a
#' paper.
#'
#' @param bank A `ppoly_bank`, typically from [ppoly_bank()], [ppoly_fit()] or
#'   [ppoly_bank_from_parms()]. Only `bank$J`, `bank$max_score`, `bank$Qc` and
#'   `bank$irp` are read, so the extra elements [ppoly_fit()] adds cause no
#'   trouble; any object that is not a `ppoly_bank`, including an unclassed list
#'   with the same fields, raises an error.
#'
#' @return A data frame with one row per item, in item order, and five columns:
#'   \describe{
#'     \item{`item`}{integer item id, `1..J`.}
#'     \item{`n_steps`}{integer, number of steps of the item, equal to
#'       `bank$max_score`.}
#'     \item{`n_cat`}{integer, number of score categories, `n_steps + 1`.}
#'     \item{`attrs`}{integer, number of distinct attributes the item measures,
#'       i.e. the size of the union of its step attribute sets; at most `K`.}
#'     \item{`irp_range`}{character, `"min-max"` of the item's ideal scores over
#'       the `2^K` patterns, for example `"0-2"`.}
#'   }
#'   The frame is built with `stringsAsFactors = FALSE`.
#'
#' @details
#' \strong{What each column counts.} For item `j` with step attribute sets
#' \eqn{A_{j1}, \ldots, A_{jm_j}},
#' \deqn{attrs_j = \left| \bigcup_{h=1}^{m_j} A_{jh} \right|}
#' is the number of different attributes the item touches, not the number of 1s
#' in its block of `Qc`: an attribute measured by two steps is counted once,
#' and a two-step item that measures a single attribute (the second item of the
#' first example) reports `attrs = 1`.
#'
#' \strong{Why `irp_range` is always `"0-m_j"`.} The pattern table contains the
#' all-zero pattern, which fails step 1 of every item because every step
#' measures at least one attribute, and the all-one pattern, which completes
#' every step. So the minimum ideal score is 0 and the maximum is `m_j` for
#' every item, and the column acts as a compact consistency check: a value other
#' than `"0-m_j"` would mean that `irp` and `Qc` disagree.
#'
#' \strong{Differences from the nonparametric per-item summary.} The polytomous
#' nonparametric module reports collapsed classes for each step; this bank has
#' no collapsed classes, because its category probabilities are supplied per
#' pattern rather than derived from `Qc`, so no such column exists here.
#'
#' \strong{Cost.} The function walks `Qc` once and reduces `irp` once, i.e.
#' \eqn{O(\sum_j S_j K + J \, 2^K)}: about 0.02 s for `J = 300`, `K = 5`. It
#' has no side effects and raises an error only when `bank` is not a
#' `ppoly_bank`.
#'
#' @references
#' Gao, X., Wang, D., Cai, Y., & Tu, D. (2019). Cognitive diagnostic
#' \emph{Journal of Classification}, 37(3), 709--729.
#' \doi{10.1007/s00357-019-09357-x}
#' \emph{Journal of Classification}. \doi{10.1007/s00357-019-09357-x}
#'
#' Ma, W., & de la Torre, J. (2016). A sequential cognitive diagnosis model for
#' polytomous responses. \emph{British Journal of Mathematical and Statistical
#' Psychology}. \doi{10.1111/bmsp.12070}
#'
#' @seealso [ppoly_bank()] for the object and its fields; [ppoly_fit()] and
#'   [ppoly_bank_from_parms()] for the two producers; [ppoly_run()] for the CAT
#'   that consumes the bank.
#' @family ppoly bank
#'
#' @examples
#' ## ---- 1) structure of a hand-built bank
#' Qc <- rbind(c(1, 1, 1, 0), c(1, 2, 1, 1),
#'             c(2, 1, 0, 1), c(2, 2, 0, 1))
#' p1 <- rbind("0" = c(0.8, 0.2, 0.8, 0.2),
#'             "1" = c(0.2, 0.6, 0.2, 0.6),
#'             "2" = c(0.0, 0.2, 0.0, 0.2))
#' bank <- ppoly_bank(Qc, list(p1, p1))
#' ppoly_bank_details(bank)
#' ## item 2 has two steps but both measure A2, so attrs is 1, not 2
#'
#' ## ---- 2) a bank with 2, 3 and 4 categories
#' Qc2 <- ppoly_gen_Qc(J = 6, K = 3, seed = 2,
#'                     n_categories = c("2" = 2, "3" = 3, "4" = 1))
#' bank2 <- ppoly_bank_from_parms(Qc2,
#'                                catprob.parm = ppoly_make_parms(Qc2, seed = 3))
#' d <- ppoly_bank_details(bank2)
#' d                               # n_cat runs from 2 to 4
#' identical(d$n_cat, bank2$max_score + 1L)   # TRUE
#' d$attrs                         # distinct attributes, at most K = 3
#'
#' ## ---- 3) edge cases
#' one <- ppoly_bank(rbind(c(1, 1, 1, 0), c(1, 2, 0, 1)),
#'                   list(matrix(1 / 3, 3, 4)))
#' ppoly_bank_details(one)         # a one-row frame
#' tryCatch(ppoly_bank_details(unclass(one)),
#'          error = function(e) conditionMessage(e))
#' @export
ppoly_bank_details <- function(bank) {
  if (!inherits(bank, "ppoly_bank")) {
    .cdcat_abort("`bank` must be a ppoly_bank.")
  }
  steps <- lapply(seq_len(bank$J), function(j)
    bank$Qc[bank$Qc[, 1L] == j, -(1:2), drop = FALSE])
  data.frame(
    item      = seq_len(bank$J),
    n_steps   = bank$max_score,
    n_cat     = bank$max_score + 1L,
    attrs     = vapply(steps, function(m) sum(colSums(m) > 0), integer(1)),
    irp_range = apply(bank$irp, 1L, function(x)
      paste0(min(x), "-", max(x))),
    stringsAsFactors = FALSE
  )
}


#' Print a polytomous item bank
#'
#' Displays the four-line summary of a `ppoly_bank`: the number of items and
#' attributes, the range of maximum scores together with the corresponding
#' range of category counts, and the `source` note when one was supplied. It
#' reads only `J`, `K`, `max_score` and `source`, so a hand-built bank and a
#' fitted bank print the same way, and the `fit` and `time` elements that
#' [ppoly_fit()] adds are deliberately not shown. The method has no side
#' effects, consumes no random numbers and returns its argument invisibly.
#'
#' @param x A `ppoly_bank`, usually the value of [ppoly_bank()] or a bank
#'   returned by [ppoly_fit()] or [ppoly_bank_from_parms()]. The method does not
#'   check the class: it reads whatever fields `x` has, so a list that merely
#'   looks like a bank prints a summary, while an atomic vector fails at the
#'   first `$` access.
#' @param ... Ignored. Present because the `print()` generic passes it on.
#'
#' @return `x`, invisibly. `print()` is normally called for its output, so an
#'   assignment still receives the intact bank.
#'
#' @details
#' The output has five lines at most:
#' \enumerate{
#'   \item `"<ppoly_bank>"`, the class tag, with no leading spaces;
#'   \item `"  items     : J"`;
#'   \item `"  attributes: K"`;
#'   \item `"  max score : a-b (categories c-d )"`, where `a` and `b` are the
#'     smallest and largest entries of `max_score` and `c = a + 1`,
#'     `d = b + 1`;
#'   \item `"  source    : ..."`, only when `bank$source` is not `NULL`.
#' }
#' The maximum-score line always shows a range, even for a bank whose items all
#' have the same number of steps: such a bank prints a doubled value such as
#' `"max score : 2-2 (categories 3-3 )"`, while a bank with mixed items prints
#' the extremes, for example `"max score : 1-3 (categories 2-4 )"`. The
#' category range is computed as `range(max_score) + 1`, so it is not the range
#' of the category counts item by item, and the space before the closing
#' parenthesis comes from the `cat()` call that writes the line.
#'
#' The summary answers "how big is the bank and where did it come from", not
#' "what is in it": the number of patterns, the category probabilities and the
#' per-item structure are not shown. Use [ppoly_bank_details()] for one row per
#' item and `str()` for the stored matrices.
#'
#' The method consumes microseconds, uses no random numbers and does not
#' validate `x`; it is the S3 method behind `print()` on a `ppoly_bank`.
#'
#' @seealso [ppoly_bank()] for the constructor and the full field list;
#'   [ppoly_bank_details()] for the per-item table.
#' @family ppoly bank
#'
#' @examples
#' ## ---- 1) a hand-built bank: four lines, no source
#' Qc <- rbind(c(1, 1, 1, 0), c(1, 2, 1, 1),
#'             c(2, 1, 0, 1), c(2, 2, 0, 1))
#' p1 <- rbind("0" = c(0.8, 0.2, 0.8, 0.2),
#'             "1" = c(0.2, 0.6, 0.2, 0.6),
#'             "2" = c(0.0, 0.2, 0.0, 0.2))
#' bank <- ppoly_bank(Qc, list(p1, p1))
#' print(bank)                  # no source line: four lines in total
#' out <- print(bank)           # prints again, and returns the bank
#' identical(out, bank)         # TRUE
#'
#' ## ---- 2) provenance and a range of maximum scores
#' Qc2 <- ppoly_gen_Qc(J = 6, K = 3, seed = 2,
#'                     n_categories = c("2" = 2, "3" = 3, "4" = 1))
#' bank2 <- ppoly_bank_from_parms(Qc2,
#'                                catprob.parm = ppoly_make_parms(Qc2, seed = 3))
#' bank2                        # max score 1-3, categories 2-4, plus source
#'
#' ## ---- 3) the exact output, line by line
#' lines <- capture.output(print(bank2))
#' length(lines)                # 5: the tag, three fields and the source
#' lines[4]                     # the maximum-score line
#' length(capture.output(print(bank)))   # 4: without a source
#' @export
print.ppoly_bank <- function(x, ...) {
  cat("<ppoly_bank>\n")
  cat("  items     :", x$J, "\n")
  cat("  attributes:", x$K, "\n")
  cat("  max score :", paste(range(x$max_score), collapse = "-"),
      "(categories", paste(range(x$max_score + 1L), collapse = "-"), ")\n")
  if (!is.null(x$source)) cat("  source    :", x$source, "\n")
  invisible(x)
}


# -----------------------------------------------------------------------------

#' Validate a category-level Qc matrix
#' @noRd
.ppoly_check_qc <- function(Qc) {
  Qc <- as.matrix(Qc)
  if (!is.numeric(Qc)) {
    .cdcat_abort("`Qc` must be numeric.")
  }
  if (ncol(Qc) < 4L) {
    .cdcat_abort("`Qc` needs at least 4 columns: item id, step id",
                 " and at least one attribute.")
  }
  if (anyNA(Qc)) .cdcat_abort("`Qc` must not contain NA.")
  if (any(!Qc[, -(1:2)] %in% c(0, 1))) {
    .cdcat_abort("The attribute columns of `Qc` must be 0/1.")
  }
  ## item IDs and step IDs must be integers (a value like 1.5 would misalign internal indices)
  if (any(Qc[, 1:2] != round(Qc[, 1:2]))) {
    .cdcat_abort("The item and step ids in `Qc` must be",
                 " integers.")
  }
  ## item IDs are consecutive; the step IDs of each item start at 1 and are consecutive
  items <- sort(unique(Qc[, 1L]))
  if (!identical(as.integer(items), seq_along(items))) {
    .cdcat_abort("`Qc` item ids must be consecutive integers starting at 1.")
  }
  for (j in items) {
    s <- Qc[Qc[, 1L] == j, 2L]
    if (!identical(sort(as.integer(s)), seq_along(s))) {
      .cdcat_abort("step ids of item ", j, " must be consecutive",
                   " integers starting at 1.")
    }
  }
  if (any(rowSums(Qc[, -(1:2), drop = FALSE]) == 0)) {
    .cdcat_abort("Every step needs at least one attribute.")
  }
  ## sort uniformly by (item ID, step ID):
  ## the IRP, the row order of probs, and the step order of GDINA all follow this order.
  ## without sorting, inputs where "row order != step ID" are silently computed incorrectly.
  Qc <- Qc[order(Qc[, 1L], Qc[, 2L]), , drop = FALSE]
  unname(Qc)
}


#' Precompute the per-item KL matrix
#'
#' `KLarr[j, d, c] = sum_y log(P(y|alpha_d)/P(y|alpha_c)) * P(y|alpha_d)`.
#' It **depends only on the items**, not on responses or the posterior, so it is computed once when building the bank.
#' At run time only matrix multiplication is needed, two orders of magnitude faster than recomputing each time.
#' @noRd
.ppoly_kl_array <- function(probs, K) {
  J <- length(probs)
  L <- 2L^K
  arr <- array(0, dim = c(J, L, L))
  for (j in seq_len(J)) {
    P <- probs[[j]]
    for (d in seq_len(L)) {
      pd <- P[, d]
      for (c in seq_len(L)) {
        r <- pd / P[, c]
        arr[j, d, c] <- sum(ifelse(pd > 0 & r > 0, log(r) * pd, 0))
      }
    }
  }
  arr
}


#' P(X_j >= 1 | alpha) for every item and pattern
#'
#' Return a `J x 2^K` matrix. Both GDI and NDBI use it.
#' @noRd
.ppoly_above <- function(probs, max_score) {
  J <- length(probs)
  out <- matrix(0, J, ncol(probs[[1]]))
  for (j in seq_len(J)) {
    m <- max_score[j]
    out[j, ] <- colSums(probs[[j]][seq_len(m + 1L)[-1L], , drop = FALSE])
  }
  out
}


#' Expected score of every item and pattern
#'
#' `E[X_j | alpha] = sum_b b * P(X_j = b | alpha)`, returning a `J x 2^K` matrix.
#' Used by score-level accuracy (`ppoly_score_accuracy()`).
#' @noRd
.ppoly_esc <- function(probs) {
  J <- length(probs)
  out <- matrix(0, J, ncol(probs[[1]]))
  for (j in seq_len(J)) {
    P <- probs[[j]]
    b <- seq_len(nrow(P)) - 1L            # score 0..m_j
    out[j, ] <- as.numeric(crossprod(b, P))
  }
  out
}


#' Ideal response pattern under the seq-DINA rule
#'
#' For each pattern and each item: starting at step 1, a step counts as completed if **all** its required attributes are mastered,
#' then move to the next step; stop at the first incomplete step, and the score equals the number of completed steps.
#' @noRd
.ppoly_irp <- function(Qc, K, max_score) {
  ks <- cdcat_patterns(K)
  J  <- length(max_score)
  out <- matrix(0L, J, nrow(ks))
  for (j in seq_len(J)) {
    rows <- which(Qc[, 1L] == j)
    qj <- Qc[rows, -(1:2), drop = FALSE]
    for (a in seq_len(nrow(ks))) {
      b <- 0L
      for (s in seq_len(nrow(qj))) {
        need <- which(qj[s, ] == 1L)
        if (all(ks[a, need] == 1L)) b <- b + 1L else break
      }
      out[j, a] <- b
    }
  }
  out
}
