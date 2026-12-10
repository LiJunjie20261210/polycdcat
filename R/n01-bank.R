# =============================================================================
#                 item bank for the nonparametric 01 module
# -----------------------------------------------------------------------------
# Main difference from p01: a nonparametric bank has **no item parameters**.
#   irp    : conjunctive 0/1 ideal responses implied by Q (used by NPC)
#
#
# [DATA FLOW] calibration sample -> n01_gnpc_fit() or user-computed -> n01_bank(Q, eta_w =)
# =============================================================================


#' Validate a single positive integer count
#'
#' The count validator shared by the count arguments of the module (`K`, `J`,
#' `N`, `k`, `length`, `max_length`), so that every one of them fails with the
#' same wording. A value is accepted when it is numeric, of length one, not
#' `NA`, at least `min` and equal to its own integer cast; a double such as `5`
#' is accepted, `5.5` is not, and the error quotes `name` rather than the
#' expression the caller passed in.
#'
#' @param x Value to check; a length-one numeric.
#' @param name Argument name quoted in the error message, for example `"J"`.
#' @param min Smallest accepted value; a whole number, default `1`.
#'
#' @return An integer scalar, `x` coerced with [as.integer()].
#' @noRd
.n01_check_count <- function(x, name, min = 1L) {
  ## ---- type and length first, so every count argument fails alike ----
  ## These are the cheap checks, and running them before the integer test keeps
  ## the message specific: a vector or an NA is "a single number", not "an
  ## integer". `name` is passed in rather than deparsed from the call so that
  ## the error quotes the argument the reader wrote, e.g. `J`.
  if (!is.numeric(x) || length(x) != 1L || is.na(x)) {
    .cdcat_abort("`", name, "` must be a single number.")
  }
  ## A double is accepted when it equals its own integer cast, so `J = 300` as
  ## typed by a user passes and 5.5 does not; the value is never silently
  ## truncated.
  if (x != as.integer(x)) {
    .cdcat_abort("`", name, "` must be an integer.")
  }
  ## ---- cast, then check the lower bound on the integer ----
  ## The bound is tested after the cast so the comparison cannot be affected by
  ## a fractional representation, and the integer is what the caller gets back.
  x <- as.integer(x)
  if (x < min) .cdcat_abort("`", name, "` must be >= ", min, ".")
  x
}


#' Validate a Q-matrix
#'
#' The structural rules of the module, the same ones the dichotomous parametric
#' module enforces: a numeric matrix (a data frame is coerced), no `NA`, entries
#' only 0 and 1, at least one row and one column, no row of zeros (an item that
#' measures nothing) and no column of zeros (an attribute that no item
#' measures). The returned matrix is unnamed, so the attribute names come from
#' the pattern table alone.
#'
#' @param Q Q-matrix to validate, `J` rows and `K` columns.
#'
#' @return A double matrix of dimension `J x K` with no dimnames.
#' @noRd
.n01_check_Q <- function(Q) {
  ## ---- coerce a data frame, then check the type ----
  ## A data frame is how Q is usually typed in by hand, so it is coerced instead
  ## of refused. A logical matrix is refused on purpose: TRUE/FALSE is an easy
  ## stand-in for 1/0, and the caller must cast it explicitly with as.numeric().
  if (is.data.frame(Q)) Q <- as.matrix(Q)
  if (!is.matrix(Q)) .cdcat_abort("`Q` must be a matrix.")
  if (!is.numeric(Q)) .cdcat_abort("`Q` must be numeric.")
  ## ---- content: no NA, entries strictly 0 or 1 ----
  if (anyNA(Q)) .cdcat_abort("`Q` must not contain NA.")
  if (any(Q != 0 & Q != 1)) {
    .cdcat_abort("`Q` may only contain 0 and 1.")
  }
  ## ---- structure: no empty dimension and no empty row or column ----
  ## An all-zero row is an item that measures nothing, an all-zero column an
  ## attribute that no item measures. Neither can be interpreted: the first
  ## makes its ideal-response row all 1, the second leaves an attribute with no
  ## evidence at all. Both are refused here rather than downstream.
  if (!nrow(Q) || !ncol(Q)) {
    .cdcat_abort("`Q` needs at least one row and one column.")
  }
  if (any(rowSums(Q) == 0)) {
    .cdcat_abort("`Q` must not have an all-zero row (an item that measures no ",
                 "attribute).")
  }
  if (any(colSums(Q) == 0)) {
    .cdcat_abort("`Q` must not have an all-zero column (an attribute that no ",
                 "item measures).")
  }
  ## ---- return an unnamed double matrix ----
  ## as.numeric() drops the dim attribute, so the shape is rebuilt explicitly;
  ## that also casts an integer matrix to the documented double. Any dimnames
  ## the caller supplied are gone after as.numeric(), and the names filled in
  ## here are dropped again by unname(): the bank refers to attributes by
  ## position and by `ks`, never by the Q column names.
  Q <- matrix(as.numeric(Q), nrow(Q), ncol(Q))
  if (is.null(colnames(Q))) colnames(Q) <- paste0("A", seq_len(ncol(Q)))
  ## Drop row names: rowSums / colSums would propagate them and break lookups by name
  unname(Q)
}


#' Conjunctive ideal response implied by Q
#'
#' Entry `[j, a]` is 1 when pattern `a` masters every attribute item `j`
#' measures, and 0 otherwise. The result is 0/1 by construction, because it is
#' derived from the Q-matrix and never from data or from item parameters.
#'
#' @param Q A validated Q-matrix, `J` rows and `K` columns.
#' @param ks Pattern table, `2^K` rows and `K` columns.
#'
#' @return An integer `J x 2^K` 0/1 matrix with no dimnames.
#' @noRd
.n01_irp_conjunctive <- function(Q, ks) {
  J <- nrow(Q)
  ## Integer 0/1 output, J rows by 2^K columns. The values come from Q alone, so
  ## they are exact and one small integer per cell is enough.
  out <- matrix(0L, J, nrow(ks))
  for (j in seq_len(J)) {
    ## Columns of `ks` that item j measures. The constructor guarantees that a
    ## Q-row is never all zero, so `kj` is never empty.
    kj <- which(Q[j, ] == 1L)
    ## Conjunctive rule: pattern a masters item j iff it has a 1 in every column
    ## of `kj`, that is iff the sum over those columns equals their count.
    ## `drop = FALSE` keeps a one-attribute subset a matrix: without it the
    ## subset is a vector, rowSums() returns one scalar, and the assignment
    ## would recycle that scalar across all 2^K patterns.
    out[j, ] <- as.integer(rowSums(ks[, kj, drop = FALSE]) == length(kj))
  }
  out
}


#' Validate the weighted ideal response of a bank
#'
#' Three rules: the shape is `J x 2^K`, the entries lie in `[0, 1]`, and row
#' `j` depends only on the attributes in row `j` of `Q`, so patterns that agree
#' there must receive equal values. The last rule is what makes the GNPC
#' distance a function of the measured attributes alone; a violation is
#' reported with the offending item. Values are compared after rounding to 12
#' decimal places, so numerical noise from an external calibration passes while
#' a real difference does not.
#'
#' @param eta_w Matrix to validate, `J` rows and `2^K` columns.
#' @param Q A validated Q-matrix.
#' @param ks Pattern table, `2^K` rows and `K` columns.
#'
#' @return A double `J x 2^K` matrix, unnamed and free of `NA`.
#' @noRd
.n01_check_eta_w <- function(eta_w, Q, ks) {
  ## ---- shape: one row per item, one column per pattern in the ks order ----
  ## Only dimensions are visible here, so a transposed matrix passes when J
  ## happens to equal 2^K; nothing more can be verified from the shape alone.
  J <- nrow(Q)
  L <- nrow(ks)
  if (is.data.frame(eta_w)) eta_w <- as.matrix(eta_w)
  if (!is.matrix(eta_w) || !is.numeric(eta_w)) {
    .cdcat_abort("`eta_w` must be a numeric matrix.")
  }
  if (!all(dim(eta_w) == c(J, L))) {
    .cdcat_abort("`eta_w` must be a ", J, " x ", L, " matrix (one row per item, ",
                 "one column per attribute pattern); got ", nrow(eta_w), " x ",
                 ncol(eta_w), ".")
  }
  ## ---- values: finite, in [0, 1], which is what the distance expects ----
  if (anyNA(eta_w)) .cdcat_abort("`eta_w` must not contain NA.")
  if (any(eta_w < 0 | eta_w > 1)) {
    .cdcat_abort("`eta_w` values must be in \\[0, 1\\].")
  }
  ## ---- projection: row j depends only on the attributes in Q[j, ] ----
  ## Two patterns that agree on the measured attributes are indistinguishable to
  ## item j, so they must receive the same value; GNPC satisfies this by
  ## construction, and a hand-edited matrix is the usual way to break it.
  for (j in seq_len(J)) {
    kj <- which(Q[j, ] == 1L)
    ## Key each pattern by its values on the measured attributes only, so the
    ## key is identical exactly for the patterns that must share a value.
    key <- .cdcat_pattern_key(ks[, kj, drop = FALSE])
    ## Group the row by that key and count the distinct values per group, after
    ## rounding to 12 decimals: numerical noise from an external calibration
    ## passes, a real difference still shows up as two values.
    n_val <- tapply(eta_w[j, ], key, function(v) length(unique(round(v, 12L))))
    if (any(n_val > 1L)) {
      .cdcat_abort("`eta_w` row ", j, " varies across patterns that agree on the ",
                   "measured attributes; check the column order or the projection.")
    }
  }
  unname(eta_w)          # drop column names so named vectors downstream stay clean
}


#' Build a dichotomous nonparametric item bank
#'
#' Wraps a Q-matrix, the conjunctive ideal response implied by it and,
#' optionally, a weighted ideal response into the object every other function of
#' this module consumes. The bank holds no item parameters and no item response
#' function: nothing is estimated, no response data are needed, and two calls
#' with identical arguments return identical objects. It is the nonparametric
#' counterpart of the dichotomous parametric bank, which stores success
#' probabilities instead. `Q` alone is enough for the NPC framework, whose four
#' selection methods and whose distance-based estimator read `irp` only. The
#' GNPC framework, the generalized one, additionally needs `eta_w`,
#' which is an external input and is never derived from `Q`; without it the four
#' GNPC selection methods refuse to run rather than quietly fall back to their
#' NPC counterparts. Building a bank takes a few milliseconds at `J = 300`,
#' `K = 5`.
#'
#' @param Q Q-matrix. A numeric matrix or data frame with `J` rows (items) and
#'   `K` columns (attributes), entries only 0 and 1; a data frame is coerced
#'   with [as.matrix()]. Every row and every column must contain at least one 1:
#'   an item that measures no attribute and an attribute that no item measures
#'   are both refused, with a message naming the offending row or column. `NA`,
#'   a value other than 0 and 1, and a non-numeric matrix are refused as well,
#'   so a logical matrix must be cast with `as.numeric()` first. `Q` fixes the
#'   size of the bank (`J`, `K`), the pattern table `ks` and the whole ideal
#'   response `irp`; it is the only argument that does so, and it is stored
#'   unnamed.
#' @param eta_w Weighted ideal response; `NULL` (default) means "not
#'   calibrated". A `J x 2^K` numeric matrix, one row per item and one column
#'   per attribute pattern in the row order of [cdcat_patterns()], entries in
#'   `[0, 1]` with no `NA`. Row `j` must be constant across patterns that agree
#'   on the attributes item `j` measures, to within `1e-12`; otherwise an error
#'   names that item and asks whether the column order or the projection is
#'   wrong. This is the matrix [n01_gnpc_fit()] returns; it cannot be computed
#'   from `Q`, so it is an input and not something the constructor derives.
#'   Because the shape check only sees a dimension, a transposed matrix slips
#'   through when `J` happens to equal `2^K`, so verify `dim()` when the matrix
#'   was built by hand. Supplying `eta_w` switches the GNPC methods on and
#'   leaves every NPC method unchanged; `NULL` keeps the bank usable for the NPC
#'   framework only.
#' @param source Provenance note. A character scalar, default `"user"`,
#'   recording where the bank came from, for example `"hand-built"` or `"GNPC
#'   on N = 300"`. It is stored and shown by `print()` and never read
#'   by a computation; it is not validated, so any value, including `NULL`, is
#'   stored as given.
#'
#' @return An object of class `n01_bank`, a list with elements:
#'   \describe{
#'     \item{`Q`}{the validated `J x K` double 0/1 matrix, unnamed: row names
#'       and column names are both dropped, so refer to attributes by position,
#'       in the column order of `Q` and therefore of `ks`.}
#'     \item{`K`, `J`}{integer scalars: the number of attributes and the number
#'       of items.}
#'     \item{`ks`}{the `2^K x K` integer pattern table from
#'       [cdcat_patterns()], with columns `A1`...`AK`; column `a` of `irp` and,
#'       when present, of `eta_w` belongs to row `a` of `ks`.}
#'     \item{`irp`}{`J x 2^K` integer 0/1 matrix, the conjunctive ideal
#'       response implied by `Q`: `irp[j, a]` is 1 when pattern `a` masters
#'       every attribute item `j` measures. Always present, never `NULL`.}
#'     \item{`eta_w`}{the argument as supplied, unnamed, or `NULL`. Its presence
#'       is the single switch that decides whether the GNPC framework is
#'       available; treat it as read-only and never rebuild it from `irp`.}
#'     \item{`source`}{character, the provenance note as given.}
#'     \item{`params`}{the string `"none"`, recording that this bank carries no
#'       item parameters. A parametric bank stores `"estimated"` or `"known"`
#'       there, so the field tells the two kinds of bank apart without guessing
#'       from the class.}
#'   }
#'   `print()` shows five lines and returns the bank invisibly. There is no
#'   `summary()` and no `as.data.frame()` method; use [n01_bank_details()] for
#'   a per-item data frame.
#'
#' @details
#' Write \eqn{J} for the number of items, \eqn{K} for the number of attributes
#' and \eqn{\alpha_a} for row \eqn{a} of [cdcat_patterns()]. The one matrix the
#' constructor derives is the conjunctive ideal response
#' \deqn{\eta_{ja} = \prod_{k:\, q_{jk} = 1} \alpha_{ak},}
#' a 0/1 matrix of dimension \eqn{J \times 2^K}: item \eqn{j} is answered
#' correctly by construction exactly when the pattern masters all of its
#' attributes. This is the ideal response that the nonparametric CD-CAT
#' framework of Li, Zheng and Kang (2022) classifies with, and the matrix that
#' the binary-search item selection strategy of Li and Zheng (2024) scores items
#' against. It is a property of `Q` alone, so two banks with the same `Q` share
#' it even when only one of them also carries `eta_w`.
#'
#' \strong{The two frameworks.} The NPC framework compares a response vector
#' with that 0/1 matrix and counts the disagreements,
#' \deqn{d_a = \sum_{j \in A} |\eta_{ja} - X_j|,}
#' the absolute (Hamming) distance over the administered set \eqn{A}. The GNPC
#' framework replaces the ideal response with the calibrated one and squares the
#' gaps,
#' \deqn{d_a = \sum_{j \in A} (\eta^{(w)}_{ja} - X_j)^2.}
#' [n01_distance()] returns either vector according to its `frame` argument and
#' [n01_weights()] turns a distance vector into pattern weights. The two
#' matrices have the same shape and the same column order but not the same
#' meaning, and they are not interchangeable: a GNPC index computed on `irp` is
#' not a degraded GNPC index, it is the NPC index.
#'
#' \strong{Why `eta_w` must respect the Q-row.} Item \eqn{j} may react only to
#' the attributes with \eqn{q_{jk} = 1}, so two patterns that agree on those
#' attributes are indistinguishable for it and must receive the same value,
#' \deqn{\eta^{(w)}_{ja} = \eta^{(w)}_{jb}}
#' GNPC satisfies this by construction; the constructor checks it because a
#' hand-edited matrix is the usual way to break it, and a broken matrix makes an
#' item look as if it measured an attribute outside its Q-row. The comparison
#' runs per item on values rounded to 12 decimal places, so numerical noise from
#' an external calibration passes while a real difference does not.
#'
#' \strong{Boundaries and cost.} `J = 1` and `K = 1` are both legal: a one-item
#' bank stores a `1 x 2` ideal response, a one-attribute bank has
#' \eqn{2^K = 2} patterns, and no code path treats `K = 1` as a special case.
#' The ideal response costs \eqn{O(J 2^K)} integer writes and the `eta_w` checks
#' the same number of comparisons; memory is \eqn{J 2^K} integers plus, when
#' present, \eqn{J 2^K} doubles, that is about 0.1 MB at `J = 300`, `K = 5`. No
#' random number is drawn and no global state is touched.
#'
#' The function stops when
#' \itemize{
#'   \item `Q` is not a matrix or data frame, is not numeric, contains `NA`,
#'     contains an entry other than 0 and 1, or has a zero row or a zero column;
#'   \item `eta_w` is not a numeric matrix, is not `J x 2^K`, contains `NA`, has
#'     an entry outside `[0, 1]`, or varies across patterns that share the
#'     attributes of an item.
#' }
#'
#' @references
#' Li, J., Zheng, H., & Kang, C. (2022). Termination rules for variable-length
#' nonparametric cognitive diagnostic adaptive testing. \emph{Journal of
#' Jiangxi Normal University (Natural Science Edition)}, 46(6), 617--625.
#'
#' Li, J., & Zheng, H. (2024). Non-parametric CD-CAT item selection strategy
#' and termination rules based on binary search algorithm.
#'
#' @seealso [n01_gnpc_fit()] for the calibration that produces `eta_w`;
#'   [n01_bank_details()] for a per-item summary; [n01_distance()] and
#'   [n01_weights()] for the two quantities the bank feeds;
#'   [n01_index()] and [n01_run()] for the selection methods and the main loop;
#'   [cdcat_patterns()] for the column order of `irp` and `eta_w`.
#' @family n01 bank
#'
#' @examples
#' ## ---- 1) the smallest useful bank: 3 items, 2 attributes, 4 patterns
#' Q    <- rbind(c(1, 0), c(0, 1), c(1, 1))
#' bank <- n01_bank(Q)
#' bank                      # Items 3, Attributes 2, Framework NPC (irp only)
#' dim(bank$irp)             # 3 x 4: one row per item, one column per pattern
#' bank$irp                  # 0/1 conjunctive ideal response
#' bank$irp[3, ]             # 0 0 0 1: item 3 needs both attributes
#' bank$ks                   # 4 x 2 pattern table, columns A1 and A2
#'
#' ## ---- 2) a generated Q, and the same bank read item by item
#' Q2    <- n01_gen_Q(K = 3, J = 7, seed = 1)
#' bank2 <- n01_bank(Q2)
#' c(J = bank2$J, K = bank2$K, patterns = nrow(bank2$ks))   # 7, 3, 8
#' n01_bank_details(bank2)   # one row per item, in item order
#'
#' ## ---- 3) eta_w is what switches the GNPC framework on
#' eta <- rbind(c(0.1, 0.8, 0.1, 0.8),   # item 1 measures A1 only
#'              c(0.1, 0.1, 0.7, 0.7),   # item 2 measures A2 only
#'              c(0.1, 0.3, 0.4, 0.9))   # item 3 measures A1 and A2
#' bank3 <- n01_bank(Q, eta_w = eta, source = "hand-built")
#' bank3                     # Framework: NPC + GNPC (with eta_w)
#' range(bank3$eta_w)        # 0.1 0.9: continuous, unlike the 0/1 irp
#' n01_bank_details(bank3)   # two extra columns, eta_w_min and eta_w_max
#'
#' ## ---- 4) what the validators refuse
#' tryCatch(n01_bank(rbind(c(1, 0), c(1, 0))),
#'          error = function(e) conditionMessage(e))   # all-zero column
#' tryCatch(n01_bank(Q, eta_w = matrix(0.5, 2, 4)),
#'          error = function(e) conditionMessage(e))   # wrong shape
#' bad       <- eta
#' bad[1, 1] <- 0.2   # pattern 00 on item 1, which measures A1 only
#' bad[1, 3] <- 0.7   # pattern 01 must receive the same value
#' tryCatch(n01_bank(Q, eta_w = bad),
#'          error = function(e) conditionMessage(e))
#' @export
n01_bank <- function(Q, eta_w = NULL, source = "user") {
  ## ---- validate the design and read its sizes ----
  ## Q is the only argument that fixes J, K, the pattern table and the ideal
  ## response, so it is validated first and nothing downstream rechecks it.
  Q  <- .n01_check_Q(Q)
  K  <- ncol(Q)
  J  <- nrow(Q)
  ## cdcat_patterns() fixes the column order shared by irp and eta_w: column a
  ## belongs to row a of ks. Building it once here keeps that one order in a
  ## single place for every function of the module.
  ks <- cdcat_patterns(K)
  ## eta_w is external and never derived from Q, so NULL simply stays NULL; only
  ## a supplied matrix is checked. Its absence is what later keeps the four GNPC
  ## methods unavailable.
  if (!is.null(eta_w)) eta_w <- .n01_check_eta_w(eta_w, Q, ks)
  ## ---- assemble the bank; nothing is estimated and no RNG is used ----
  ## irp is derived from Q on the spot; `source` is stored as given -- a note,
  ## not an argument any computation reads -- and params = "none" marks the bank
  ## as parameter-free, which is how the two kinds of bank are told apart.
  structure(
    list(Q = Q, K = K, J = J, ks = ks,
         irp = .n01_irp_conjunctive(Q, ks),
         eta_w = eta_w, source = source, params = "none"),
    class = "n01_bank"
  )
}


#' Summarize a nonparametric bank item by item
#'
#' Collapses a bank to one row per item so that it can be read at a glance: how
#' many attributes each item measures, which ones, how many of the `2^K`
#' patterns its ideal response calls correct, and how widely its weighted ideal
#' response spreads once the bank has been calibrated. It is the data-frame
#' counterpart of the print method: that one describes the bank as a whole, this
#' one describes each item, which is the usual way to check a hand-built
#' Q-matrix before a CAT run and to report the design of a bank in a paper. Both
#' frameworks are covered: the NPC columns are always present, the two GNPC
#' columns appear only when the bank carries `eta_w`. Only `Q`, `irp`, `eta_w`,
#' `J` and `K` are read, so the call is deterministic and draws no random
#' numbers.
#'
#' @param bank A `n01_bank`, typically from [n01_bank()]. It must carry `Q`,
#'   `irp`, `eta_w`, `J` and `K`; every bank built by [n01_bank()] does. Any
#'   other class, including a list that merely looks like a bank, raises
#'   "`bank` must be an n01_bank." before any computation.
#'
#' @return A data frame with one row per item, in item order, and four or six
#'   columns:
#'   \describe{
#'     \item{`item`}{integer item id, `1..J`; row `i` is item `i`.}
#'     \item{`n_attributes`}{integer, the number of attributes item `j`
#'       measures, `rowSums(bank$Q)[j]`, between 1 and `K`.}
#'     \item{`q`}{character, the Q-row concatenated without separators, for
#'       example `"101"`. Read it left to right as `A1`, `A2`, ...; use
#'       `bank$Q` itself when positions are not enough.}
#'     \item{`n_master`}{integer, the number of the `2^K` patterns whose ideal
#'       response on item `j` is 1, `rowSums(bank$irp)[j]`. It counts patterns
#'       and not items, and for the conjunctive ideal response it equals
#'       `2^(K - n_attributes)`.}
#'     \item{`eta_w_min`, `eta_w_max`}{numeric in `[0, 1]`, the smallest and the
#'       largest entry of row `j` of `bank$eta_w`. Present only when the bank
#'       carries `eta_w`; on an uncalibrated bank the two columns are **absent**,
#'       not `NA`, and the frame has four columns instead of six.}
#'   }
#'   Row names are `1..J` and `stringsAsFactors` is `FALSE`. The frame has no
#'   class and no print method of its own.
#'
#' @details
#' For item \eqn{j} write \eqn{K_j} for the set of attributes in its Q-row and
#' \eqn{M_j} for the patterns that master all of them,
#' \deqn{M_j = \{\alpha_a : \alpha_{ak} = 1 \ \mathrm{for\ all}\ k \in K_j\}.}
#' Then `n_master` is
#' \deqn{n_j = \sum_{a=1}^{2^K} \eta_{ja} = |M_j| = 2^{K - |K_j|},}
#' which is why it can be read as a design quantity: it halves each time an item
#' measures one more attribute. In a five-attribute bank a single-attribute item
#' masters 16 of the 32 patterns and an item measuring all five masters exactly
#' 1, whatever the response data say.
#'
#' The two GNPC columns are the extremes of the weighted ideal response,
#' \deqn{\eta^{(w),\min}_j = \min_a \eta^{(w)}_{ja}, \qquad
#'   \eta^{(w),\max}_j = \max_a \eta^{(w)}_{ja}.}
#' Because `eta_w` is constant across patterns that agree on the attributes of
#' item \eqn{j}, row \eqn{j} takes at most \eqn{2^{|K_j|}} distinct values: a
#' single-attribute item can show only two, one for non-masters and one for
#' masters, and a wide gap between them is what an informative calibrated item
#' looks like. A range of exactly 0 means the item separates no pattern at all,
#' which is legal and worth investigating, because it also flattens every GNPC
#' selection index computed on that item.
#'
#' Three readings are useful:
#' \itemize{
#'   \item `n_attributes` and `q` describe the design; a bank built only from
#'     single-attribute items gives `2^K` very similar rows and therefore weak
#'     attribute-level information;
#'   \item `n_master` follows from `Q` alone, so a value that does not match
#'     `2^(K - n_attributes)` means the bank was edited after construction;
#'   \item branch on `"eta_w_min" %in% names(details)` rather than on a missing
#'     value when the bank may be uncalibrated.
#' }
#' Cost is \eqn{O(J 2^K)} for the two extremes, about 1 ms at `J = 300`,
#' `K = 5`, and the remaining columns are vectorised over `J`. The only error is
#' a `bank` that is not an `n01_bank`.
#'
#' @seealso [n01_bank()] for the constructor and the meaning of every field it
#'   stores; [n01_index()] for the selection methods that read these matrices;
#'   [n01_run()] for the loop that consumes the bank; [cdcat_patterns()] for the
#'   column order of `irp` and `eta_w`.
#' @family n01 bank
#'
#' @examples
#' ## ---- 1) three items, two attributes: one row per item
#' Q   <- rbind(c(1, 0), c(0, 1), c(1, 1))
#' det <- n01_bank_details(n01_bank(Q))
#' det
#' ## item 3 measures both attributes, so only 1 of the 4 patterns masters it
#' det$n_master[3]          # 1 = 2^(2 - 2)
#' det$n_master[1]          # 2 = 2^(2 - 1)
#'
#' ## ---- 2) a generated bank: four columns, because there is no eta_w
#' Q2 <- n01_gen_Q(K = 3, J = 7, seed = 1)
#' d2 <- n01_bank_details(n01_bank(Q2))
#' names(d2)                # item, n_attributes, q, n_master
#' table(d2$n_attributes)   # 3 single, 3 double and 1 triple attribute item
#' d2$n_master              # 4 4 4 2 2 2 1 = 2^(3 - n_attributes)
#'
#' ## ---- 3) a calibrated bank adds the two eta_w columns
#' eta <- rbind(c(0.1, 0.8, 0.1, 0.8),
#'              c(0.1, 0.1, 0.7, 0.7),
#'              c(0.1, 0.3, 0.4, 0.9))
#' d3  <- n01_bank_details(n01_bank(Q, eta_w = eta))
#' names(d3)                # six columns now
#' d3[, c("item", "eta_w_min", "eta_w_max")]
#' ## anything that is not a bank is refused
#' tryCatch(n01_bank_details(list(Q = Q)),
#'          error = function(e) conditionMessage(e))
#' @export
n01_bank_details <- function(bank) {
  ## No coercion and no partial matching: a plain list that merely resembles a
  ## bank is refused before any field is read.
  if (!inherits(bank, "n01_bank")) {
    .cdcat_abort("`bank` must be an n01_bank.")
  }
  J <- bank$J
  ## paste0 with collapse concatenates each Q-row in attribute order, so row
  ## c(1, 0, 1) becomes "101"; the letters A1..AK are only the column labels.
  q_str <- apply(bank$Q, 1L, paste0, collapse = "")
  ## The design columns come first and in this order; rowSums() returns a double
  ## even on a 0/1 matrix, so both counts are cast back to integer. The q column
  ## is the row pasted together, read left to right as A1, A2, ...
  out <- data.frame(
    item         = seq_len(J),
    n_attributes = as.integer(rowSums(bank$Q)),
    q            = q_str,
    n_master     = as.integer(rowSums(bank$irp)),
    stringsAsFactors = FALSE
  )
  ## Presence, not NA: an uncalibrated bank gets a four-column frame, so check
  ## names(out) rather than looking for missing values.
  if (!is.null(bank$eta_w)) {
    ## Per-item extremes over the 2^K patterns. A row is constant across the
    ## patterns that agree on the item's attributes, so the two extremes are its
    ## non-master and master values; their gap measures how well it separates.
    out$eta_w_min <- apply(bank$eta_w, 1L, min)
    out$eta_w_max <- apply(bank$eta_w, 1L, max)
  }
  out
}


#' Print a dichotomous nonparametric item bank
#'
#' Shows a one-screen summary of a `n01_bank`: how many items and attributes it
#' has, which framework it supports (whether it carries `eta_w`) and the
#' provenance note. This is a display method and not a summary: it returns `x`
#' invisibly, and [n01_bank_details()] is the function that returns a per-item
#' data frame. It works for both frameworks, needs no data, draws no random
#' numbers and takes constant time, whatever the size of the bank. Nothing is
#' validated here, so an object that carries the class but not the fields is
#' printed with empty fields instead of being refused.
#'
#' @param x A `n01_bank`, normally from [n01_bank()]. No other class is
#'   special-cased: a list without the class is handled by `print.default()`,
#'   while a list with the class is printed as described below whether or not
#'   its fields exist.
#' @param ... Ignored. Present for S3 consistency, so that a call such as
#'   `print(bank, digits = 2)` is accepted rather than failing on an unused
#'   argument; no value passed here changes the output.
#'
#' @return `x`, invisibly. The visible effect is the printed text; the value is
#'   the same object and not a copy, so `identical(print(bank), bank)` is `TRUE`
#'   and the call can stand inside a pipeline.
#'
#' @details
#' The output has one line per quantity, in this fixed order:
#' \enumerate{
#'   \item the class tag `"<n01_bank>"`;
#'   \item `Items`: `x$J`, the number of items;
#'   \item `Attributes`: `x$K`, the number of attributes;
#'   \item `Framework`: `"NPC (irp only)"` when `x$eta_w` is `NULL`, otherwise
#'     `"NPC + GNPC (with eta_w)"`;
#'   \item `Source`: `x$source`, printed verbatim.
#' }
#' The `Framework` line is the one to read before a run: it states which half of
#' the module the bank supports, and it is exactly the condition the GNPC entry
#' points test. A bank that prints `"NPC (irp only)"` makes any GNPC selection
#' method stop with an error asking for `eta_w`, whereas every NPC method runs
#' on it unchanged.
#'
#' The method prints and returns; it never validates and never computes anything
#' from `irp` or `eta_w`, which is why the output is not a check of the matrix
#' contents -- use [n01_bank_details()] for that. A hand-assembled list
#' that carries the class but lacks a field is printed with nothing after that
#' colon, not with `NA` and not with an error, which is convenient while
#' debugging and is the reason this method is no substitute for [n01_bank()].
#' Cost is five `cat()` calls and no arithmetic, that is microseconds at any
#' bank size.
#'
#' @seealso [n01_bank()] for the constructor, its fields and the checks this
#'   method does not repeat; [n01_bank_details()] for the per-item data frame;
#'   [n01_index()] for the selection methods the `Framework` line announces.
#' @family n01 bank
#'
#' @examples
#' ## ---- 1) a bank that carries the 0/1 ideal response only
#' Q <- rbind(c(1, 0), c(0, 1), c(1, 1))
#' print(n01_bank(Q))
#' ## five lines: header, Items 3, Attributes 2, NPC (irp only), Source user
#'
#' ## ---- 2) eta_w flips the framework line; the source note is echoed
#' eta <- rbind(c(0.1, 0.8, 0.1, 0.8),
#'              c(0.1, 0.1, 0.7, 0.7),
#'              c(0.1, 0.3, 0.4, 0.9))
#' print(n01_bank(Q, eta_w = eta, source = "hand-built"))
#' ## Framework: NPC + GNPC (with eta_w)
#'
#' ## ---- 3) the value returned is the bank itself, not NULL
#' bank <- n01_bank(Q)
#' out  <- print(bank)
#' identical(out, bank)     # TRUE: print() returns invisibly
#'
#' ## nothing is validated: a missing field prints as an empty line
#' fake <- structure(list(J = 2, eta_w = NULL), class = "n01_bank")
#' print(fake)              # K and source are blank, but the call succeeds
#' @export
print.n01_bank <- function(x, ...) {
  ## Five fixed lines and no arithmetic: this is a display method, so nothing is
  ## validated here and a list that carries the class but not the fields prints
  ## a blank field instead of failing.
  cat("<n01_bank>\n")
  cat("  Items     :", x$J, "\n")
  cat("  Attributes:", x$K, "\n")
  ## The framework line is exactly the condition the GNPC entry points test, so
  ## it reports whether eta_w is present, not whether the matrices look sane.
  cat("  Framework :",
      if (is.null(x$eta_w)) "NPC (irp only)" else "NPC + GNPC (with eta_w)", "\n")
  cat("  Source    :", x$source, "\n")
  ## Return the bank itself, not NULL, so the call can stand inside a pipeline.
  invisible(x)
}
