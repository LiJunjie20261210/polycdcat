# =============================================================================
#                     responses from a parametric model
# -----------------------------------------------------------------------------
# Nonparametric describes the method, not the data: responses are simulated from DINA / DINO /
# G-DINA / RRUM with externally supplied parameters, passed straight to GDINA::simGDINA().
#
# The nonparametric part is the *method*, not the data. Simulated responses come
# from a parametric model; parameters are supplied from outside and handed to
# GDINA::simGDINA() unchanged. This mirrors the p01 data flow but is implemented
# independently (module isolation).
# =============================================================================


#' Generate a 0/1 Q-matrix for a nonparametric CD-CAT
#'
#' Builds the Q-matrix that [n01_gen_data()] consumes and [n01_bank()] turns
#' into a bank: an integer `J x K` matrix, one row per item and one column per
#' attribute, whose entries say which attributes each item measures. It belongs
#' to the dichotomous nonparametric module, the NPC and GNPC frameworks, but it
#' needs no response data, no item parameters and no calibration, which makes it
#' the natural first step of a simulation study. By default the first `K` items
#' form the identity block -- one attribute each -- and the remaining items split
#' evenly between two- and three-attribute items; `prop_att` replaces those
#' counts and `qid = FALSE` unpins the identity block. Only the attribute
#' allocation is random, so identical arguments and an identical `seed` return an
#' identical matrix. The result is a Q-matrix and nothing else: the bank is built
#' by [n01_bank()] from `Q` and, optionally, a calibrated weighted ideal
#' response.
#'
#' @param K Number of attributes, that is, the number of columns. A single
#'   positive whole number, coerced with [as.integer()]; it fixes the column
#'   count and the column names `A1`...`AK`, and together with `J` it fixes the
#'   default allocation. `K = 1` is allowed and makes every item measure the
#'   single attribute. `J >= K` is required, because the identity block consumes
#'   `K` rows. `NA`, zero, a negative value or a non-whole value such as `2.5`
#'   raises an error: `2.5` gives "`K` must be an integer." and `0` gives
#'   "`K` must be >= 1".
#' @param J Number of items, that is, the number of rows. A single positive
#'   whole number. `J = K` is legal and returns exactly the identity matrix;
#'   `J < K` raises "The number of items J (3) must be at least the number of
#'   attributes K (5)." rather than returning a truncated design. `J` is the
#'   denominator of the default allocation and must equal `sum(prop_att)`
#'   whenever `prop_att` is supplied. `NA` raises "`J` must be a single
#'   number." and zero raises "`J` must be >= 1".
#' @param prop_att Number of items per attribute count; `NULL` (default) means
#'   "use the built-in design". When supplied, a numeric vector of non-negative
#'   whole numbers whose entry `i` is the number of items measuring exactly `i`
#'   attributes, for example `c(3, 0, 7)` for three single-attribute items, no
#'   two-attribute item and seven three-attribute items. It must sum to `J`, and
#'   a positive entry beyond position `K` is refused, so extra entries beyond
#'   position `K` must be zero. With `qid = TRUE`,
#'   `prop_att[1]` must be at least `K`, because the first `K` of those items are
#'   the identity block; with `qid = FALSE` every entry is drawn freely. The
#'   default is `J` when `K = 1`, `c(K, J - K)` when `K = 2`, and
#'   `c(K, floor((J - K) / 2), ceiling((J - K) / 2))` when `K >= 3`, so roughly
#'   half of the non-anchor items measure two attributes and half measure three.
#'   A negative, `NA` or non-whole entry, a sum different from `J`, a positive
#'   count beyond position `K`, or `prop_att[1] < K` under `qid = TRUE` raises an
#'   error that quotes the offending numbers.
#' @param qid Whether to pin the identity block. A single `TRUE` (default) or
#'   `FALSE`. `TRUE` makes rows `1..K` the identity, so item `k` measures
#'   attribute `k` and nothing else: the usual CD-CAT simulation design, and the
#'   reason every attribute is measured at least once. `FALSE` pins nothing, so
#'   the first rows are ordinary items and the single-attribute items are drawn
#'   at random. Its only coupling is with `prop_att`: `qid = TRUE` requires
#'   `prop_att[1] >= K`, and that is the single cross-check between the two, so
#'   `qid = TRUE` with `prop_att[1] < K` is an error. A numeric `0` / `1` is
#'   accepted as `FALSE` / `TRUE`, while `NA` fails with "missing value where
#'   TRUE/FALSE needed".
#' @param seed Random seed. `NULL` (default) leaves the global RNG state alone,
#'   so two calls differ; a single integer is passed to [set.seed()] after the
#'   input checks and before any draw, which reproduces the whole matrix. The
#'   seed is consumed here, so the call advances the stream for everything that
#'   follows in the same session.
#'
#' @param p_attr Optional probability that an item measures a given attribute,
#'   a single number in `(0, 1)`. When supplied, the design switches from
#'   "counts" to "probability": every free row draws its attribute set with
#'   \eqn{K} independent Bernoulli(\code{p_attr}) trials instead of taking a
#'   fixed number of attributes. `NULL` (default) keeps the count design. It
#'   cannot be combined with `prop_att` (supplying both is an error), because
#'   the two decide the same thing in different ways.
#' @param max_attempts Redraw budget used only in probability mode, a positive
#'   whole number, default `20`. A draw that comes out empty is redrawn up to
#'   this many times; if it is still empty the item falls back to a single
#'   uniformly chosen attribute, which is counted in the `"n_fallback"`
#'   attribute of the result. Larger values cost time only.
#' @return An integer matrix with `J` rows and `K` columns:
#'   \describe{
#'     \item{entries}{0/1, where `1` means the item measures the attribute.
#'       Every row holds at least one `1`, so no item measures nothing. In the
#'       count design no item measures more than three attributes under the
#'       default allocation, while an explicit `prop_att` may go up to `K`; in
#'       probability mode an item may measure up to `K` attributes.}
#'     \item{`colnames`}{`"A1"`, ..., `"AK"`, in attribute order. There are no
#'       row names.}
#'     \item{rows}{count design only: non-decreasing number of measured
#'       attributes, the identity block first (when `qid = TRUE`), then the
#'       random single-attribute items, then those with two, three, ...
#'       attributes in increasing group order, so `rowSums()` of the result is
#'       non-decreasing and `table(rowSums())` reads the allocation off
#'       directly. In probability mode the sizes are random and no ordering is
#'       imposed.}
#'     \item{columns}{at least one `1` in every column, that is, every attribute
#'       is measured by at least one item.}
#'     \item{`"n_fallback"` attribute}{probability mode only: how many items
#'       needed the last-resort single-attribute fallback. Always `0` for a
#'       sensible `p_attr`; a large value means `p_attr` is too small.}
#'   }
#'   It is a plain integer matrix, not an `n01_bank`: it carries neither ideal
#'   responses nor a weighted ideal response, and it has no print method.
#'
#' @details
#' Write \eqn{A_j \subseteq \{1, \ldots, K\}} for the attribute set of item `j`
#' and \eqn{n_j = |A_j|} for its size. The matrix is
#' \deqn{Q_{jk} = I(k \in A_j),}
#' where \eqn{I(\cdot)} is the indicator function, and the rows are grouped by
#' \eqn{n_j} in increasing order. The identity block is the
#' special case \eqn{A_j = \{j\}} for \eqn{j \le K}; every other item draws its
#' \eqn{n_j} attributes uniformly without replacement from
#' \eqn{\{1, \ldots, K\}}, independently across items, and that draw is the main
#' source of randomness in the function.
#'
#' \strong{What is random and what is not.} Only the attribute sets are drawn.
#' The row count, the column names, the group sizes and the ordering rule are
#' fixed by `K`, `J`, `prop_att` and `qid`, so two designs with the same
#' arguments differ only in which attributes land in which row, and not at all
#' when `seed` is the same. Nothing is estimated and no data are involved.
#'
#' \strong{Probability mode.} With `p_attr` the item sizes are no longer fixed:
#' row `j` draws \eqn{A_j} with \eqn{K} independent Bernoulli trials of
#' probability \code{p_attr}, conditioning on \eqn{|A_j| \ge 1}. The size is
#' therefore \eqn{n_j \sim \mathrm{Binomial}(K, p)} truncated at 1, with
#' \deqn{E[n_j] = \frac{Kp}{1 - (1-p)^K},}
#' and the number of single-attribute items grows sharply as `p` falls: at
#' \eqn{K = 5}, \eqn{p = 0.2} about 61\% of the items measure one attribute,
#' against \eqn{K/J} for the count design. Use \eqn{p \approx 0.42} at
#' \eqn{K = 5} to reproduce the density of the default count design. The
#' identity block is still pinned when `qid = TRUE`, so the start-up rules keep
#' a guaranteed single-attribute item per attribute.
#'
#' \strong{The last-resort repair.} After the draw, any attribute column that is
#' still all zero receives a `1` in one uniformly chosen row. The repair keeps
#' the invariant that every attribute is measured, at the price that the repaired
#' row then measures one attribute more than its group announces, so
#' `rowSums()` can exceed the group size in that row. With the default design and
#' `qid = TRUE` the identity block already covers every attribute and the repair
#' never fires; with `qid = FALSE` or a sparse `prop_att` it can.
#'
#' \strong{Boundary cases.} `K = 1` returns a single column of ones; `J = K`
#' with `qid = TRUE` returns exactly the identity matrix; `J < K` is refused
#' whatever `qid` says, rather than truncated, because the default design
#' reserves one identity row per attribute; `prop_att` may contain zeros, so a
#' design without any two-attribute item is legal, and it may name a group of
#' four or more attributes when `K` is large enough.
#'
#' \strong{Cost.} Storage is \eqn{O(JK)} integers and the drawing is one
#' `sample.int()` call of at most `K` integers per item: about 0.1 s for
#' `J = 300, K = 5`.
#'
#' The function stops when
#' \itemize{
#'   \item `K` or `J` is not a positive whole number;
#'   \item `J < K`;
#'   \item `prop_att` is not a numeric vector of non-negative whole numbers;
#'   \item `sum(prop_att)` differs from `J`;
#'   \item a positive count sits beyond position `K`;
#'   \item `qid = TRUE` and `prop_att[1] < K`.
#' }
#'
#' @references
#' Li, J., Zheng, H., & Kang, C. (2022). Termination rules for variable-length
#' nonparametric cognitive diagnostic adaptive testing. \emph{Journal of Jiangxi
#' Normal University (Natural Science Edition)}, 46(6), 617--625.
#'
#' @seealso [n01_gen_data()] to simulate responses from the result;
#'   [n01_bank()] to build the nonparametric bank that the CAT reads;
#'   [cdcat_patterns()] for the attribute pattern order used downstream;
#'   [n01_run()] to administer a CAT on the bank.
#' @family n01 generate
#'
#' @examples
#' ## ---- 1) the default design: identity block, then two and three attributes
#' Q <- n01_gen_Q(K = 4, J = 30, seed = 1)
#' dim(Q)                       # 30 4
#' colnames(Q)                  # "A1" "A2" "A3" "A4"
#' unname(Q[1:4, ])             # the identity block: one attribute per item
#' table(rowSums(Q))            # 4 13 13 items measure 1, 2, 3 attributes
#' colSums(Q)                   # 17 18 18 16: every attribute is measured
#'
#' ## ---- 2) explicit counts, and a design without the identity block
#' A <- n01_gen_Q(K = 3, J = 10, prop_att = c(3, 0, 7), seed = 2)
#' table(rowSums(A))            # 3 7: there is no two-attribute item at all
#' B <- n01_gen_Q(K = 3, J = 12, qid = FALSE, seed = 3)
#' table(rowSums(B))            # 3 4 5: the default counts, nothing pinned
#' colSums(B)                   # 9 9 8: single-attribute items are drawn
#'
#' ## ---- 3) boundary cases and the requests that are refused
#' n01_gen_Q(K = 1, J = 5, seed = 4)          # 5 x 1, every entry is 1
#' dim(n01_gen_Q(K = 3, J = 3, seed = 5))     # 3 3: exactly the identity
#' tryCatch(n01_gen_Q(K = 5, J = 3, seed = 6),
#'          error = function(e) conditionMessage(e))
#' ## "The number of items J (3) must be at least the number of attributes K (5)."
#' tryCatch(n01_gen_Q(K = 2, J = 10, prop_att = c(1, 2), seed = 7),
#'          error = function(e) conditionMessage(e))
#' ## "The sum of `prop_att` (3) must equal the number of items J (10)."
#' tryCatch(n01_gen_Q(K = 3, J = 10, prop_att = c(2, 8), seed = 8),
#'          error = function(e) conditionMessage(e))
#' ## "With `qid = TRUE`, `prop_att[1]` must be at least K."
#'
#' ## ---- 5) probability mode: the design follows p_attr, not fixed counts
#' P <- n01_gen_Q(K = 5, J = 300, p_attr = 0.2, seed = 9)
#' dim(P)                       # 300 5
#' table(rowSums(P))            # most items measure a single attribute
#' colSums(P)                   # every attribute is still measured
#' attr(P, "n_fallback")        # 0: no item needed the single-attribute fallback
#' ## a larger p_attr brings the density back towards the count design
#' table(rowSums(n01_gen_Q(K = 5, J = 300, p_attr = 0.42, seed = 9)))
#'
#' \donttest{
#' ## ---- 4) a bank-sized design
#' big <- n01_gen_Q(K = 5, J = 300, seed = 7)
#' dim(big)                     # 300 5
#' table(rowSums(big))          # 5 147 148
#' }
#' @export
n01_gen_Q <- function(K, J, prop_att = NULL, qid = TRUE, seed = NULL,
                      p_attr = NULL, max_attempts = 20L) {
  K <- .n01_check_count(K, "K")
  J <- .n01_check_count(J, "J")
  if (J < K) {
    .cdcat_abort("The number of items J (", J, ") must be at least the number ",
                 "of attributes K (", K, ").")
  }
  if (!is.null(seed)) set.seed(seed)

  ## ---------------------------------------------------------------- mode P
  ## Probability mode, the construction the polytomous modules use for Qc:
  ## every free row draws its attribute set with K independent Bernoulli(p_attr)
  ## trials, so the size is Binomial(K, p_attr) truncated at 1 rather than a
  ## fixed count. The identity block is still pinned when qid = TRUE, because
  ## the start-up rules only trust single-attribute items.
  if (!is.null(p_attr)) {
    ## the two arguments decide the same thing, so accepting both would make the
    ## result depend on argument order -- refuse instead of guessing
    if (!is.null(prop_att)) {
      .cdcat_abort("Supply either `prop_att` or `p_attr`, not both.")
    }
    ## a probability of 0 gives every item an empty set and 1 gives every item
    ## all K attributes; neither is a usable design
    if (!is.numeric(p_attr) || length(p_attr) != 1L || is.na(p_attr) ||
        p_attr <= 0 || p_attr >= 1) {
      .cdcat_abort("`p_attr` must be a single number in (0, 1).")
    }
    max_attempts <- .n01_check_count(max_attempts, "max_attempts")
    qid <- isTRUE(qid)

    Q <- matrix(0L, J, K)
    row <- 0L
    ## the identity block goes first so that attribute k has one guaranteed
    ## single-attribute item, whatever the draws below turn out to be
    if (qid) {
      for (k in seq_len(K)) {
        row <- row + 1L
        Q[row, k] <- 1L
      }
    }
    n_fallback <- 0L
    for (i in seq_len(J - row)) {
      row <- row + 1L
      ## Draw until the set is non-empty. Rejection sampling gives exactly the
      ## Binomial(K, p_attr) distribution conditioned on at least one success,
      ## which is what the design means; clamping an empty draw to one column
      ## instead would pile probability mass on the single-attribute items.
      drawn <- NULL
      for (attempt in seq_len(max_attempts)) {
        cand <- stats::rbinom(K, 1L, p_attr)
        if (sum(cand) >= 1L) {
          drawn <- cand
          break
        }
      }
      ## Very small p_attr can exhaust the budget: fall back to one uniformly
      ## chosen attribute and count it, so a systematically failing design shows
      ## up in attr(Q, "n_fallback") instead of being invisible.
      if (is.null(drawn)) {
        drawn <- integer(K)
        drawn[sample.int(K, 1L)] <- 1L
        n_fallback <- n_fallback + 1L
      }
      Q[row, ] <- drawn
    }
    ## Global coverage: random draws may leave an attribute unmeasured, which
    ## would make its column of every ideal response all zero. One extra 1 in a
    ## uniformly chosen row repairs that; with qid = TRUE the block already
    ## covers every column, so this never fires there.
    for (k in seq_len(K)) {
      if (!any(Q[, k] == 1L)) Q[sample.int(J, 1L), k] <- 1L
    }
    colnames(Q) <- paste0("A", seq_len(K))
    attr(Q, "n_fallback") <- n_fallback
    return(Q)
  }

  ## ---------------------------------------------------------------- mode C
  ## 1. how many attributes each item measures
  if (is.null(prop_att)) {
    rest <- J - K
    if (K == 1L) {
      prop_att <- J
    } else if (K == 2L) {
      prop_att <- c(K, rest)
    } else {
      n2 <- rest %/% 2L
      prop_att <- c(K, n2, rest - n2)
    }
  }
  if (!is.numeric(prop_att) || anyNA(prop_att) || any(prop_att < 0) ||
      any(prop_att != as.integer(prop_att))) {
    .cdcat_abort("`prop_att` must be a vector of non-negative integers.")
  }
  prop_att <- as.integer(prop_att)
  if (sum(prop_att) != J) {
    .cdcat_abort("The sum of `prop_att` (", sum(prop_att),
                 ") must equal the number of items J (", J, ").")
  }
  if (any(prop_att > 0 & seq_along(prop_att) > K)) {
    .cdcat_abort("`prop_att` cannot be longer than the number of attributes K.")
  }
  if (qid && prop_att[1] < K) {
    .cdcat_abort("With `qid = TRUE`, `prop_att[1]` must be at least K.")
  }

  ## 2. identity block, then fill
  Q <- matrix(0L, J, K)
  row <- 0L
  if (qid) {
    for (k in seq_len(K)) {
      row <- row + 1L
      Q[row, k] <- 1L
    }
  }
  counts <- prop_att
  counts[1] <- counts[1] - if (qid) K else 0L
  for (n_att in seq_along(counts)) {
    for (i in seq_len(counts[n_att])) {
      row <- row + 1L
      Q[row, sample.int(K, n_att)] <- 1L
    }
  }

  ## 3. safety net
  for (k in seq_len(K)) {
    if (!any(Q[, k] == 1L)) Q[sample.int(J, 1L), k] <- 1L
  }

  colnames(Q) <- paste0("A", seq_len(K))
  Q
}


#' Check that exactly one parameter form is supplied
#'
#' Validator used before any response is simulated. Exactly one of the three
#' forms must be non-`NULL`; none, or more than one, is an error raised before
#' the GDINA call, so the caller never has to guess which form would have been
#' used.
#'
#' @param gs.parm,delta.parm,catprob.parm The three parameter forms, described in
#'   [n01_gen_data()].
#' @return `TRUE`, invisibly, when exactly one form is supplied; otherwise the
#'   call fails with a `cdcat_error` naming the forms.
#' @noRd
.n01_check_parms <- function(gs.parm, delta.parm, catprob.parm) {
  n <- (!is.null(gs.parm)) + (!is.null(delta.parm)) + (!is.null(catprob.parm))
  if (n == 0L) {
    .cdcat_abort("Item parameters must be supplied from outside: give one of ",
                 "`gs.parm`, `delta.parm` or `catprob.parm`.")
  }
  if (n > 1L) {
    .cdcat_abort("Supply only one of `gs.parm`, `delta.parm` and ",
                 "`catprob.parm`.")
  }
  invisible(TRUE)
}


#' Coerce the guessing and slipping parameters to a `J x 2` matrix
#'
#' Validator used before the GDINA call. A `J x 2` matrix or data frame is kept,
#' a length-2 numeric vector is recycled to `J` rows, a one-row matrix is
#' recycled to `J` rows, and the result is coerced to double with columns named
#' `g` and `s`. This is the only reshaping applied to any parameter form;
#' `delta.parm` and `catprob.parm` are passed through untouched.
#'
#' @param gs.parm Guessing and slipping parameters, as described in
#'   [n01_gen_data()]. `NULL` passes through as `NULL`.
#' @param J Number of items, used to check the row count and to recycle a single
#'   row or a length-2 vector to `J` rows.
#' @return A `J x 2` double matrix with columns `g` and `s`, or `NULL` when
#'   `gs.parm` is `NULL`; a value that is neither a matrix nor a numeric vector
#'   of length 2, a column count other than two, or a row count other than `J`
#'   or one raises an error.
#' @noRd
.n01_as_gs <- function(gs.parm, J) {
  if (is.null(gs.parm)) return(NULL)
  if (is.data.frame(gs.parm)) gs.parm <- as.matrix(gs.parm)
  if (!is.matrix(gs.parm)) {
    if (!is.numeric(gs.parm) || length(gs.parm) != 2L) {
      .cdcat_abort("`gs.parm` must be a J x 2 matrix or a vector of length 2.")
    }
    gs.parm <- matrix(rep(as.numeric(gs.parm), J), nrow = J, byrow = TRUE)
  }
  if (ncol(gs.parm) != 2L) {
    .cdcat_abort("`gs.parm` must have two columns (g and s).")
  }
  if (nrow(gs.parm) == 1L) gs.parm <- gs.parm[rep(1L, J), , drop = FALSE]
  if (nrow(gs.parm) != J) {
    .cdcat_abort("`gs.parm` must have ", J, " rows.")
  }
  storage.mode(gs.parm) <- "double"
  colnames(gs.parm) <- c("g", "s")
  gs.parm
}


#' Simulate 0/1 responses from externally supplied parameters
#'
#' Draws one attribute profile per simulee and one dichotomous response per item,
#' and returns both together with the generating GDINA object. It is the entry
#' point for responses in the dichotomous nonparametric module: the
#' nonparametric part of that module is the estimation and the item selection
#' (NPC and GNPC), never the data, because a nonparametric method supplies no
#' response function and data must come from a parametric model with known
#' parameters. The function takes `Q`, `model` and one of three parameter forms
#' from outside and never reads a bank -- the order in a real study is responses,
#' calibration, bank, CAT -- and hands the parameters straight to
#' [GDINA::simGDINA()], so `"DINA"`, `"DINO"`, `"GDINA"`, `"ACDM"`, `"LLM"` and
#' `"RRUM"` are all available. Nothing is estimated here, and
#' `fit$catprob.parm` is the generating model itself, which makes a data set
#' reproducible from its own output.
#'
#' @param Q The Q-matrix: a `J x K` numeric matrix or data frame with one row per
#'   item and one column per attribute, entries 0/1, no `NA`. A row of zeros (an
#'   item that measures nothing) and a column of zeros (an attribute that no item
#'   measures) both raise an error that says which kind of zero row or column is
#'   at fault. The validated copy is unnamed, so column names of `Q` are dropped
#'   before the GDINA call. Item `j` of `Q` is column `j` of `dat`, and its row
#'   count fixes `J`. A list -- including an `n01_bank`, which is a list rather
#'   than a matrix -- raises "`Q` must be a matrix."; pass `bank$Q` when a bank
#'   already exists. `Q` is checked first, so a malformed matrix is reported
#'   before a bad `N` or a missing parameter form.
#' @param N Number of simulees. A single positive whole number, default `500`;
#'   `N = 1` is allowed and returns matrices with a single row. Unlike the
#'   parametric module, which forwards `N` to GDINA unchecked, this module
#'   validates it: `N = 0` raises "`N` must be >= 1.", `2.5` raises "`N` must be
#'   an integer." and `NA` raises "`N` must be a single number." It is the number
#'   of rows of `dat` and of `attribute` and is passed on to GDINA unchanged.
#' @param model Response function handed to GDINA, default `"DINA"`; one string
#'   such as `"DINO"`, `"GDINA"`, `"ACDM"`, `"LLM"` or `"RRUM"`. It decides how
#'   the parameters become success probabilities and which parameters the model
#'   class needs. The name is not validated here, so a misspelling fails inside
#'   GDINA with an opaque message ("missing value where TRUE/FALSE needed" was
#'   observed for `"DINNA"`) rather than an error that names the argument.
#' @param gs.parm Guessing and slipping parameters: a `J x 2` numeric matrix or
#'   data frame with columns `g` and `s` (one row per item), or a length-2
#'   numeric vector `c(g, s)` recycled to every item, where a one-row matrix is
#'   recycled as well. `g` is the success probability of a simulee who masters
#'   none of the attributes the item measures and `1 - s` that of a simulee who
#'   masters all of them, so `g + s < 1` is required and GDINA refuses a
#'   violation with a message containing "1-s-g<0". Exactly one of the three
#'   parameter forms must be supplied. A value that is neither a matrix nor a
#'   numeric vector of length 2, a column count other than two, or a row count
#'   other than `J` and other than one raises an error before anything is
#'   simulated.
#' @param delta.parm Delta parameters, the low-level form: a list of length `J`
#'   whose element `j` holds the `2^K_j` deltas of item `j`, where `K_j` is the
#'   number of attributes item `j` measures (two entries per item under `"DINA"`
#'   and `"DINO"`, more under the models with intermediate patterns). It is
#'   passed through untouched, so GDINA decides whether the implied probabilities
#'   are legal and reports its own error for a malformed element (for instance
#'   "matrix multiplication: incompatible matrix dimensions"). Mutually exclusive
#'   with the other two forms. It pins the drawn middle of the G-DINA family, so
#'   this form and `catprob.parm` are the deterministic ones.
#' @param catprob.parm Success probabilities, the most transparent form: a list
#'   of length `J` whose element `j` holds `2^K_j` values in `[0, 1]` with no
#'   `NA`, one per pattern of the attributes item `j` measures, in the row order
#'   of [cdcat_patterns()] applied to those attributes (pattern names such as
#'   `"P(00)"` are optional). Passed through untouched, so a wrong length or an
#'   out-of-range value fails inside GDINA. Mutually exclusive with the other two
#'   forms, and the form to use when a data set has to be regenerated from the
#'   `fit$catprob.parm` of an earlier call.
#' @param gs.args List of options forwarded to GDINA and read only when
#'   `gs.parm` is given. The default `list(type = "random", mono.constraint =
#'   TRUE)` draws the parameters of the intermediate patterns of the models that
#'   have them (`"GDINA"`, `"ACDM"`, `"LLM"`, `"RRUM"`), so the `g` and `s` you
#'   supply pin only the two extreme patterns of every item; `type = "equal"`
#'   gives every attribute the same weight and `mono.constraint = TRUE` enforces
#'   monotonicity. Silently ignored when `delta.parm` or `catprob.parm` is given.
#' @param att.dist Attribute distribution, one of `"uniform"` (default),
#'   `"higher.order"`, `"mvnorm"` or `"categorical"`. `"uniform"` draws each of
#'   the `2^K` patterns with probability `1 / 2^K`; the other three read their
#'   parameters from `...` (`higher.order.parm`, `mvnorm.parm` and `att.prior`
#'   respectively). It is used by all three parameter forms and is not validated
#'   here, so an unknown name fails inside GDINA with an opaque message.
#' @param ... Further arguments passed unchanged to [GDINA::simGDINA()], for
#'   example `higher.order.parm`, `mvnorm.parm` or `att.prior` for the
#'   non-uniform distributions, `item.names`, or `attribute`, an `N x K` 0/1
#'   matrix of true profiles that replaces the random draw and is the documented
#'   way to hold the truth fixed across methods. Do not repeat an argument this
#'   function already sets (`N`, `Q`, `model`, the three parameter forms,
#'   `gs.args`, `att.dist`): passing one twice raises "formal argument \"N\"
#'   matched by multiple actual arguments".
#' @param seed Random seed. `NULL` (default) leaves the global RNG state alone,
#'   so two calls differ; a single integer is passed to [set.seed()] immediately
#'   before the GDINA call, after all input checks, which reproduces the profile
#'   draw and the responses of this call together. It does not make the call
#'   independent of the model: with `gs.parm` on a model with intermediate
#'   parameters the same seed reproduces the same drawn parameters, while another
#'   seed describes different items even when `g` and `s` are identical.
#'
#' @return A list of three elements, with no class and no print method:
#'   \describe{
#'     \item{`dat`}{`N x J` integer matrix of responses without column names;
#'       row `i` is examinee `i`, column `j` is item `j`, that is, row `j` of
#'       `Q`, and every entry is 0 or 1.}
#'     \item{`attribute`}{`N x K` numeric 0/1 matrix with column names
#'       `"A1"`...`"AK"`; row `i` is the true profile of examinee `i` and equals
#'       one of the `2^K` rows of [cdcat_patterns()]. It comes from GDINA's
#'       `att.dist` draw, or from `attribute` when that is passed through `...`.
#'       GDINA drops the dimension for `N = 1`; the vector is restored to a
#'       `1 x K` matrix here.}
#'     \item{`fit`}{the raw `simGDINA` object (class `simGDINA`, with GDINA's own
#'       print method), holding `dat`, `Q`, `attribute`, `att.group`,
#'       `catprob.parm`, `delta.parm`, `LCprob.parm`, `higher.order.parm`,
#'       `mvnorm.parm` and `call`. Its `catprob.parm` and `delta.parm` are the
#'       resolved generating model and can be fed back into this function to
#'       regenerate the same items.}
#'   }
#'   Row `i` of `dat` and row `i` of `attribute` always belong to the same
#'   examinee, and column `j` of `dat` always belongs to row `j` of `Q`. Nothing
#'   about the nonparametric bank is returned, because generation never reads or
#'   builds one.
#'
#' @details
#' \strong{Nonparametric method, parametric data.} The NPC and GNPC frameworks
#' estimate an attribute profile by comparing observed responses with ideal
#' responses (NPC) or with a weighted ideal response (GNPC), and neither needs
#' item parameters -- that is what makes the module nonparametric. A response
#' generator cannot be nonparametric all the way: responses have to be produced
#' by some response function, so this function simulates from the G-DINA family
#' of de la Torre (2011) and the nonparametric machinery is applied afterwards,
#' in [n01_bank()] and [n01_run()]. Simulated data for an NPC or GNPC study are
#' therefore parametric data analyzed nonparametrically, which is the usual
#' design of a simulation study of this framework.
#'
#' \strong{The response function.} Under `"DINA"` the probability of a correct
#' answer is
#' \deqn{P(X_{ij} = 1 \mid \alpha) = g_j + (1 - s_j - g_j) \eta_j(\alpha),}
#' where \eqn{\eta_j(\alpha) = 1} when the profile masters every attribute item
#' \eqn{j} measures and 0 otherwise; `"DINO"` replaces \eqn{\eta_j} by the
#' disjunctive indicator, which is 1 as soon as at least one of those attributes
#' is mastered. Models with intermediate patterns write the same quantity as
#' \deqn{P(X_{ij} = 1 \mid \alpha) = \delta_{j0} + \sum_{k} \delta_{jk} \alpha_k
#'   + \sum_{k < k'} \delta_{jkk'} \alpha_k \alpha_{k'} + \cdots
#'   + \delta_{j,12\ldots K_j} \prod_{k} \alpha_k,}
#' where the sums run over the attributes item `j` measures and one delta is
#' attached to every non-empty subset of them (`"ACDM"`, `"LLM"` and `"RRUM"`
#' constrain those deltas instead of freeing them all). \eqn{g_j} is the success
#' probability of a simulee who masters none of the measured attributes and
#' \eqn{1 - s_j} that of one who masters all of them.
#'
#' \strong{The three parameter forms.} Exactly one of `gs.parm`, `delta.parm`
#' and `catprob.parm` must be given; none, or more than one, is an error raised
#' before anything is simulated. All three are indexed by item, never by
#' attribute. `gs.parm` is the only form reshaped here -- a length-2 vector or a
#' one-row matrix is recycled to `J` rows -- while the other two pass through
#' untouched, so GDINA's own checks decide whether they are legal. `gs.args` is
#' read only on the `gs.parm` path.
#'
#' \strong{What the seed fixes.} `seed` is applied immediately before the GDINA
#' call, so it reproduces the profile draw and the responses together; with
#' `gs.parm` on a model with intermediate parameters it also reproduces the drawn
#' middle parameters, because they come from the same seeded stream. It does not
#' turn `g` and `s` into the whole model: they pin only the extreme patterns, so
#' a data set generated with `gs.parm` is one draw from the model class, whereas
#' a data set generated from `delta.parm` or `catprob.parm` is exactly the model
#' those numbers describe. When the generating model has to be held fixed, pass
#' `fit$delta.parm` or `fit$catprob.parm` from an earlier call.
#'
#' \strong{Boundary cases.} `N = 1` is legal: GDINA drops a dimension when it
#' samples a single profile and the vector is restored to a `1 x K` matrix, so
#' `dat` and `attribute` are matrices for every positive `N`. `K = 1` gives a
#' one-column attribute matrix and leaves `dat` unchanged, and a one-item `Q` is
#' accepted, so a minimal design can be simulated. `N = 0` is refused here,
#' which distinguishes this function from the parametric module, where zero rows
#' are simply returned. `dat` has no column names whatever `item.names` says,
#' because the response matrix is taken from GDINA without its names.
#'
#' \strong{Cost.} Dominated by the GDINA call: about 0.02 s for `N = 500`,
#' `J = 9`, `K = 3` under `"DINA"` and under `"GDINA"` on a laptop, linear in
#' `N` and of order \eqn{2^{K_j}} per item for the models with intermediate
#' patterns. Nothing is estimated and no bank is touched.
#'
#' The call stops when
#' \itemize{
#'   \item `Q` is not a matrix or data frame, is not numeric, holds `NA` or a
#'     value other than 0/1, has no row or column, or has an all-zero row or an
#'     all-zero column;
#'   \item `N` is not a single positive whole number;
#'   \item none, or more than one, of the three parameter forms is given;
#'   \item `gs.parm` is neither a `J x 2` matrix / data frame nor a length-2
#'     numeric vector, has a column count other than two, or a row count that is
#'     neither `J` nor one;
#'   \item GDINA rejects the parameters, for instance `g + s >= 1` or a `NA`
#'     entry, or a `delta.parm` / `catprob.parm` element of the wrong shape;
#'   \item `model`, `att.dist` or an extra argument is wrong: a misspelled model
#'     and an unknown distribution surface as GDINA's own errors, and a repeated
#'     formal argument raises "matched by multiple actual arguments".
#' }
#'
#' @references
#' Li, J., Zheng, H., & Kang, C. (2022). Termination rules for variable-length
#' nonparametric cognitive diagnostic adaptive testing. \emph{Journal of Jiangxi
#' Normal University (Natural Science Edition)}, 46(6), 617--625.
#'
#' Li, J., & Zheng, H. (2024). Non-parametric CD-CAT item selection strategy and
#' termination rules based on binary search algorithm.
#'
#' @seealso [n01_gen_Q()] for the Q-matrix this function consumes;
#'   [n01_bank()] for the nonparametric bank that needs only `Q`;
#'   [n01_gnpc_fit()] to calibrate the weighted ideal response from a
#'   calibration sample; [cdcat_patterns()] for the profile row order of
#'   `attribute`; [n01_run()] to administer a CAT on the matching bank.
#' @family n01 generate
#'
#' @examples
#' ## ---- 1) minimal: 12 items, one g and s per item, 100 simulees
#' Q  <- n01_gen_Q(K = 3, J = 12, seed = 1)
#' gs <- cbind(g = rep(0.15, 12), s = rep(0.10, 12))
#' d  <- n01_gen_data(Q, N = 100, model = "DINA", gs.parm = gs, seed = 2)
#' names(d)                          # "dat" "attribute" "fit"
#' dim(d$dat)                        # 100 12
#' dim(d$attribute)                  # 100 3
#' range(d$dat)                      # 0 1
#' round(mean(d$dat), 3)             # 0.388 with this seed
#' round(colMeans(d$attribute), 2)   # 0.57 0.52 0.54: uniform attributes
#'
#' ## ---- 2) the same items said through delta.parm and catprob.parm
#' d2 <- n01_gen_data(Q, N = 100, model = "DINA", seed = 3,
#'                    delta.parm = d$fit$delta.parm)
#' d3 <- n01_gen_data(Q, N = 100, model = "DINA", seed = 4,
#'                    catprob.parm = d$fit$catprob.parm)
#' round(c(gs = mean(d$dat), delta = mean(d2$dat),
#'         catprob = mean(d3$dat)), 3)     # 0.388 0.377 0.393
#'
#' ## ---- 3) boundary cases: one simulee, and what is refused
#' d1 <- n01_gen_data(Q, N = 1, model = "DINA", gs.parm = gs, seed = 5)
#' dim(d1$dat)                       # 1 12: GDINA's vector is made a matrix
#' dim(d1$attribute)                 # 1 3
#' tryCatch(n01_gen_data(Q, N = 10, gs.parm = gs, delta.parm = list()),
#'          error = function(e) conditionMessage(e))
#' ## "Supply only one of `gs.parm`, `delta.parm` and `catprob.parm`."
#' tryCatch(n01_gen_data(Q, N = 10), error = function(e) conditionMessage(e))
#' ## "Item parameters must be supplied from outside: ..."
#' tryCatch(n01_gen_data(Q, N = 0, gs.parm = gs),
#'          error = function(e) conditionMessage(e))
#' ## "`N` must be >= 1."
#'
#' \donttest{
#' ## ---- 4) a bank built from the same Q, and a six-item CAT on the data
#' bank <- n01_bank(Q)
#' out  <- n01_run(bank, d$dat, selection = "DWIR", estimator = "npc",
#'                 termination = n01_stop_fixed(6), truth = d$attribute, seed = 6)
#' out
#' round(n01_indices(out)[c("PMR", "AMR")], 3)   # 0.750 0.883
#' }
#' @export
n01_gen_data <- function(Q, N = 500, model = "DINA",
                         gs.parm = NULL, delta.parm = NULL,
                         catprob.parm = NULL,
                         gs.args = list(type = "random",
                                        mono.constraint = TRUE),
                         att.dist = "uniform", ..., seed = NULL) {
  Q <- .n01_check_Q(Q)
  N <- .n01_check_count(N, "N")
  .n01_check_parms(gs.parm, delta.parm, catprob.parm)
  gs.parm <- .n01_as_gs(gs.parm, nrow(Q))
  if (!is.null(seed)) set.seed(seed)

  sim <- if (!is.null(gs.parm)) {
    GDINA::simGDINA(N = N, Q = Q, model = model, gs.parm = gs.parm,
                    gs.args = gs.args, att.dist = att.dist, ...)
  } else if (!is.null(delta.parm)) {
    GDINA::simGDINA(N = N, Q = Q, model = model, delta.parm = delta.parm,
                    att.dist = att.dist, ...)
  } else {
    GDINA::simGDINA(N = N, Q = Q, model = model, catprob.parm = catprob.parm,
                    att.dist = att.dist, ...)
  }

  dat <- as.matrix(sim$dat)
  storage.mode(dat) <- "integer"
  ## with N = 1 GDINA drops attribute to a vector; restore a 1 x K matrix
  att <- sim$attribute
  if (is.null(dim(att))) att <- matrix(att, nrow = N, ncol = ncol(Q))
  list(dat = dat, attribute = as.matrix(att), fit = sim)
}
