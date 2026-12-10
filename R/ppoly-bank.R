# =============================================================================
#                   polytomous item bank
# -----------------------------------------------------------------------------
#
#   probs[[j]]  =  (m_j + 1) x 2^K matrix; row b+1 is P(X_j = b | alpha)
#   irp         =  J x 2^K ideal responses, values 0..m_j
#
# Why a list rather than a 3-D array: m_j can differ across items (ragged),
# so a list keeps every item at its natural height while a 3-D array would
# need padding rows that every consumer would have to skip explicitly.
#
# Conventions that hold throughout this file:
#   * pattern index c in 1..2^K is row c of cdcat_patterns(K); attribute A1
#     varies fastest, so column c of every bank matrix belongs to pattern c;
#   * item index j is the item id, 1..J, because .ppoly_check_qc() has already
#     sorted Qc by (item, step), so the rows of item j form one contiguous
#     block and row s of that block is step s;
#   * score category b runs over 0..m_j while step h runs over 1..m_j, so a
#     category-indexed matrix has one row more than the item has steps.
#
# Layout of the file: the exported constructor ppoly_bank(), the two methods
# ppoly_bank_details() and print.ppoly_bank(), then the internal builders
# .ppoly_check_qc(), .ppoly_kl_array(), .ppoly_above(), .ppoly_esc() and
# .ppoly_irp(). The constructor validates and dispatches only: every derived
# table is built by exactly one internal function and nothing is recomputed.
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
  ## ---- 1) canonical Qc, K, and the length of probs ----
  ## .ppoly_check_qc() does two jobs: it rejects malformed input and it sorts
  ## Qc by (item, step). Every row operation below assumes that canonical
  ## order -- max_score counts rows per item, .ppoly_irp() reads the row block
  ## of an item as consecutive steps -- so it has to run before any row of Qc
  ## is interpreted.
  Qc <- .ppoly_check_qc(Qc)
  ## K is redundant with Qc (it is ncol(Qc) - 2), so it is inferred rather
  ## than required; an explicit K is a self-check. It is validated before being
  ## widened to integer so that NA, a vector and 2.5 are all rejected here and
  ## not inside the 2^K arithmetic later.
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
  ## probs is indexed positionally by item, so it must be a list: a bare matrix
  ## cannot express ragged per-item heights, and a vector would be recycled
  ## silently. Reject the wrong container before looking inside it.
  if (!is.list(probs)) {
    .cdcat_abort("`probs` must be a list.")
  }

  ## .ppoly_check_qc() has already forced the ids to be 1..J, so sort() is a
  ## no-op on the values; it pins the ordering the rest of the function relies
  ## on: position i is item id items[i], list element probs[[i]] and row i of
  ## every J-row matrix. The length check keeps those three indexings aligned.
  items <- sort(unique(Qc[, 1L]))
  J <- length(items)
  if (length(probs) != J) {
    .cdcat_abort("`probs` has length ", length(probs), ", but the bank has ", J,
                 " items.")
  }

  ## ---- 2) the shape of the bank, from Qc alone ----
  ## Qc has exactly one row per (item, step) pair, so counting the rows of
  ## item i counts its steps: that count is the maximum score m_i and, plus
  ## one, the number of score categories, i.e. the row count probs[[i]] must
  ## have. Nothing here reads probs, so a bank's shape never depends on the
  ## probabilities it is given.
  max_score <- integer(J)
  ## Built once and stored in the bank: every derived matrix has one column per
  ## row of ks, so this call fixes the width of kl, above and esc. It is also
  ## the table .ppoly_irp() walks, and its first column is A1.
  ks <- cdcat_patterns(K)
  for (i in seq_len(J)) {
    max_score[i] <- sum(Qc[, 1L] == items[i])
  }

  ## ---- 3) normalize probs to double matrices ----
  ## data frames (and therefore tibbles) reach here with integer or logical
  ## columns; storage.mode() forces double so the helpers below are type-stable
  ## and the stored matrices are all doubles. A factor column survives as
  ## character through as.matrix() and is then rejected by the is.numeric()
  ## test as non-numeric, which is the intended error rather than a silent
  ## conversion to level codes.
  ## lapply() runs over positions rather than elements so the error message can
  ## name the offending item by index and the output keeps the input order.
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

  ## ---- 4) every column must be a distribution ----
  ## Two independent checks share this loop. The shape must be (m_i + 1) x
  ## 2^K: rows are score categories 0..m_i, not steps, and columns are the
  ## attribute patterns in the order of ks. Every column must sum to 1 because
  ## below, and in every selection rule, column c is read as the complete
  ## distribution of pattern c.
  for (i in seq_len(J)) {
    want <- max_score[i] + 1L
    if (nrow(probs[[i]]) != want || ncol(probs[[i]]) != nrow(ks)) {
      .cdcat_abort("`probs[[", i, "]]` must be a ", want, " x ", nrow(ks),
                   " matrix, with one row per score category and",
                   " one column per attribute pattern.")
    }
    ## finiteness first: NaN would make the range test below return NA, so
    ## if() would fail with a missing-value error, and Inf would be reported
    ## as an entry outside [0, 1] instead of a non-finite one; both also
    ## poison colSums() further down
    p <- probs[[i]]
    if (anyNA(p) || any(!is.finite(p))) {
      .cdcat_abort("`probs[[", i, "]]` has NA or non-finite",
                   " entries.")
    }
    ## a slack of 1e-8 at both ends absorbs rounding noise in probabilities
    ## that came from a model fit or from decimal literals; a genuine negative
    ## entry or a value above 1 is far outside that band and still fails
    if (any(p < -1e-8) || any(p > 1 + 1e-8)) {
      .cdcat_abort("`probs[[", i, "]]` must have all entries",
                   " in [0, 1].")
    }
    ## a loose absolute tolerance: the columns may come from a sequential model
    ## (with the step success probabilities multiplied out) or from a parameter
    ## matrix that was rounded, so exact equality would reject legitimate input.
    ## The observed range goes into the message so a user can tell rounding
    ## noise from a column that was never normalized at all.
    cs <- colSums(p)
    if (any(abs(cs - 1) > 1e-6)) {
      .cdcat_abort("Every column of `probs[[", i, "]]` must sum to 1;",
                   " observed range [", round(min(cs), 6), ", ", round(max(cs), 6),
                   "].")
    }
  }

  ## ---- 5) assemble ----
  ## The provenance split is deliberate and is what the documentation
  ## promises: max_score, patterns and irp follow from Qc alone; kl, above and
  ## esc follow from probs alone. Two banks sharing Qc therefore have identical
  ## ideal responses even when their probabilities disagree, and nothing here
  ## checks monotonicity or the sequential structure of probs -- this is a
  ## validating container, not a model.
  ## unname() on Qc, max_score and probs is defensive: the fields are stored
  ## without dimnames so that identical() between a hand-built bank and a
  ## fitted one does not fail on labels alone.
  out <- list(
    Qc        = unname(Qc),
    K         = K,
    J         = J,
    items     = items,
    max_score = unname(as.integer(max_score)),
    patterns  = ks,
    probs     = lapply(probs, unname),
    ## Qc-only field: ideal scores under the sequential rule
    irp       = .ppoly_irp(Qc, K, max_score),
    ## probs-only fields (this one and the two below): three views of the same
    ## distributions, precomputed because selection reads them at every step
    kl        = .ppoly_kl_array(probs, K),
    above     = .ppoly_above(probs, max_score),
    esc       = .ppoly_esc(probs),
    source    = source
  )
  ## the class tag is attached only once every field exists, so a construction
  ## that aborted halfway can never hand back a half-built object that claims
  ## to be a ppoly_bank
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
  ## The class check is the whole validation. Only the fields Qc, J, max_score
  ## and irp are read below, so any list carrying them would work; an unclassed
  ## list silently succeeding is exactly the failure mode this guard closes.
  if (!inherits(bank, "ppoly_bank")) {
    .cdcat_abort("`bank` must be a ppoly_bank.")
  }
  ## one S_j x K 0/1 block per item: -(1:2) drops the item id and step id
  ## columns, leaving only the attribute columns. drop = FALSE keeps a
  ## single-step item as a 1 x K matrix instead of collapsing it to a vector,
  ## which colSums() below needs. Selecting rows by item id rather than by
  ## position is safe because Qc is sorted by (item, step), so item ids
  ## 1..J come out in order and the list index equals the item id.
  steps <- lapply(seq_len(bank$J), function(j)
    bank$Qc[bank$Qc[, 1L] == j, -(1:2), drop = FALSE])
  ## The row order is imposed by seq_len(bank$J), so item j sits in row j and
  ## every vector below can be indexed by item id directly.
  data.frame(
    item      = seq_len(bank$J),
    n_steps   = bank$max_score,
    ## categories, not steps: score 0 is a category too, so this is m_j + 1
    n_cat     = bank$max_score + 1L,
    ## attrs counts distinct attributes, not 1s: colSums() sums each column
    ## over the steps of the item and > 0 folds an attribute measured by two
    ## steps to a single count, which is why a two-step item on one attribute
    ## reports 1 and not 2.
    attrs     = vapply(steps, function(m) sum(colSums(m) > 0), integer(1)),
    ## rows of irp are items, so MARGIN = 1 reduces one item at a time. The
    ## minimum is 0 and the maximum is m_j for every item -- the pattern table
    ## holds the all-zero and the all-one pattern -- so a value other than
    ## "0-m_j" means irp and Qc disagree.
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
  ## The number of lines is part of the documented output: four when source is
  ## NULL, five when it is set. Keep one cat() per line and the source line
  ## last, so that count stays easy to see and to check.
  cat("<ppoly_bank>\n")
  cat("  items     :", x$J, "\n")
  cat("  attributes:", x$K, "\n")
  ## range() of max_score always has length two, even for a bank whose items
  ## all have the same number of steps, hence the doubled value such as "2-2"
  ## rather than a single number. The category range is that same range shifted
  ## by one, which is why it is computed from range(max_score) instead of being
  ## accumulated separately.
  cat("  max score :", paste(range(x$max_score), collapse = "-"),
      "(categories", paste(range(x$max_score + 1L), collapse = "-"), ")\n")
  ## provenance is optional and never validated, so the line is simply omitted
  ## when the constructor was called without a source note
  if (!is.null(x$source)) cat("  source    :", x$source, "\n")
  ## invisible so that print(bank) prints at top level and out <- print(bank)
  ## still receives the intact bank
  invisible(x)
}


# -----------------------------------------------------------------------------

#' Validate a category-level Qc matrix
#' @noRd
.ppoly_check_qc <- function(Qc) {
  ## coerce first so that integer matrices, data frames and tibbles all go
  ## through exactly the same tests; the type test below then only has to
  ## reject genuinely non-numeric input such as a character matrix
  Qc <- as.matrix(Qc)
  if (!is.numeric(Qc)) {
    .cdcat_abort("`Qc` must be numeric.")
  }
  ## two id columns plus at least one attribute column is the minimum that can
  ## describe a step; anything narrower leaves nothing for -(1:2) to strip and
  ## nothing for the rowSums() test below to look at
  if (ncol(Qc) < 4L) {
    .cdcat_abort("`Qc` needs at least 4 columns: item id, step id",
                 " and at least one attribute.")
  }
  ## NA is rejected before the 0/1 test because any() over a comparison that
  ## contains NA returns NA, and if(NA) would fail with a missing-value error
  ## instead of a message that names the problem
  if (anyNA(Qc)) .cdcat_abort("`Qc` must not contain NA.")
  ## the steps are read later with == 1, so an entry of 2 or 0.5 would be
  ## silently treated as "not measured" rather than rejected
  if (any(!Qc[, -(1:2)] %in% c(0, 1))) {
    .cdcat_abort("The attribute columns of `Qc` must be 0/1.")
  }
  ## item IDs and step IDs must be integers (a value like 1.5 would misalign internal indices)
  if (any(Qc[, 1:2] != round(Qc[, 1:2]))) {
    .cdcat_abort("The item and step ids in `Qc` must be",
                 " integers.")
  }
  ## item IDs are consecutive; the step IDs of each item start at 1 and are consecutive
  ## (identical() against seq_along() is the compact way to say "exactly 1..n":
  ## as.integer() puts both sides in the same type and the sort() call makes
  ## the left side ascending, so only a missing id or an id above n can fail)
  items <- sort(unique(Qc[, 1L]))
  if (!identical(as.integer(items), seq_along(items))) {
    .cdcat_abort("`Qc` item ids must be consecutive integers starting at 1.")
  }
  for (j in items) {
    s <- Qc[Qc[, 1L] == j, 2L]
    ## same test per item: the steps of item j must be exactly 1..S_j, because
    ## row s of the item's block is read as step s by .ppoly_irp()
    if (!identical(sort(as.integer(s)), seq_along(s))) {
      .cdcat_abort("step ids of item ", j, " must be consecutive",
                   " integers starting at 1.")
    }
  }
  ## an empty step would make the all() test in .ppoly_irp() vacuously TRUE, so
  ## the step would count as completed for every pattern and inflate the score
  if (any(rowSums(Qc[, -(1:2), drop = FALSE]) == 0)) {
    .cdcat_abort("Every step needs at least one attribute.")
  }
  ## sort uniformly by (item ID, step ID):
  ## the IRP, the row order of probs, and the step order of GDINA all follow this order.
  ## without sorting, inputs where "row order != step ID" are silently computed incorrectly.
  ## (item, step) is unique after the checks above, so this sort is
  ## deterministic.
  ## Note that probs is never reordered: its list order is item-id order, which
  ## the consecutive-id check has already pinned to 1..J, so no permutation of
  ## probs can be needed.
  Qc <- Qc[order(Qc[, 1L], Qc[, 2L]), , drop = FALSE]
  ## no dimnames: the stored matrix should not carry labels that a differently
  ## constructed but otherwise identical Qc would lack
  unname(Qc)
}


#' Precompute the per-item KL matrix
#'
#' `KLarr[j, d, c] = sum_y log(P(y|alpha_d)/P(y|alpha_c)) * P(y|alpha_d)`.
#' It **depends only on the items**, not on responses or the posterior, so it is computed once when building the bank.
#' At run time only matrix multiplication is needed, two orders of magnitude faster than recomputing each time.
#' @noRd
.ppoly_kl_array <- function(probs, K) {
  ## ---- sizes: L = 2^K patterns, so one J x L x L array ----
  ## arr[j, d, c] compares the distribution of pattern d with that of pattern
  ## c, so the last two dimensions are both the pattern axis and the array is
  ## quadratic in 2^K. This is the dominant cost of building a bank, which is
  ## why it is paid once here and not inside the selection loop.
  J <- length(probs)
  L <- 2L^K
  ## zero-filled so every entry holds a valid value from the start; the sweep
  ## then overwrites all of them, and d == c comes out as exactly 0 because the
  ## ratio is 1, so that diagonal needs no branch of its own
  arr <- array(0, dim = c(J, L, L))
  for (j in seq_len(J)) {
    ## column d of P is the whole distribution of pattern d over the scores
    ## 0..m_j, so one column is all a directed KL comparison needs
    P <- probs[[j]]
    ## d is the outer loop because d is the distribution that does the
    ## weighting in KL(alpha_d || alpha_c); writing arr[j, d, ] as one
    ## contiguous run also keeps memory access local
    for (d in seq_len(L)) {
      pd <- P[, d]
      for (c in seq_len(L)) {
        ## r is the ratio P(b | d) / P(b | c) for all categories b at once, so
        ## the sum below runs over b. The division is safe before the guard: a
        ## zero in P[, c] gives Inf, or NaN when pd is also zero, and those are
        ## precisely the terms the guard is there to classify.
        r <- pd / P[, c]
        ## weight by pd, so this is KL(alpha_d || alpha_c) and not the reverse.
        ## A term with P(b | d) = 0 contributes 0 by convention, which is also
        ## what stops a 0/0 entry from becoming NaN. A term with P(b | d) > 0
        ## and P(b | c) = 0 gives log(Inf) = Inf and is meant to stay infinite:
        ## the selection rules read Inf as a maximal score, so a score that d
        ## allows and c rules out makes the item maximally informative about
        ## that pair of patterns.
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
  ## all items share the 2^K columns -- ppoly_bank() checked that -- so the
  ## width of the result can be taken from the first item
  J <- length(probs)
  out <- matrix(0, J, ncol(probs[[1]]))
  for (j in seq_len(J)) {
    m <- max_score[j]
    ## row b + 1 holds P(X = b), so dropping row 1 leaves rows for b = 1..m
    ## and their column sum is P(X >= 1) directly. Summing the tail rather
    ## than computing 1 - P(X = 0) matches the definition and cannot drift
    ## slightly negative under rounding.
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
  ## same width argument as .ppoly_above(): every item has 2^K columns
  J <- length(probs)
  out <- matrix(0, J, ncol(probs[[1]]))
  for (j in seq_len(J)) {
    P <- probs[[j]]
    ## row b + 1 corresponds to the score b, so the weight of row r is r - 1
    b <- seq_len(nrow(P)) - 1L            # score 0..m_j
    ## crossprod(b, P) is sum_b b * P[b, ] for all patterns in one BLAS call
    ## instead of a per-pattern R loop. as.numeric() drops the 1 x L shape and
    ## any dimnames so the row can be assigned into a plain matrix.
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
  ## one row per item and one column per pattern, matching the bank layout; the
  ## zero fill already equals the score of a pattern that completes no step
  ks <- cdcat_patterns(K)
  J  <- length(max_score)
  out <- matrix(0L, J, nrow(ks))
  for (j in seq_len(J)) {
    ## rows of item j are one contiguous block in canonical (item, step) order,
    ## so row s of qj is step s; that order is what makes "stop at the first
    ## failure" produce a cumulative score. -(1:2) drops the two id columns.
    rows <- which(Qc[, 1L] == j)
    qj <- Qc[rows, -(1:2), drop = FALSE]
    for (a in seq_len(nrow(ks))) {
      b <- 0L
      ## sequential rule of Ma and de la Torre (2016): step s is completed only
      ## if every attribute it measures is mastered. break leaves b at the
      ## number of leading completed steps, so failing step 2 caps the score at
      ## 1 whatever steps 3 and later measure.
      for (s in seq_len(nrow(qj))) {
        ## the validator guarantees at least one 1 per step, so need is never
        ## empty and all() below is never vacuously TRUE
        need <- which(qj[s, ] == 1L)
        if (all(ks[a, need] == 1L)) b <- b + 1L else break
      }
      out[j, a] <- b
    }
  }
  out
}
