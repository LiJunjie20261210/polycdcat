# =============================================================================
#                      Q-matrix, item bank and response generation
# -----------------------------------------------------------------------------
# [THE ORDER OF THINGS] In real research the sequence is:
#     collect responses  ->  fit item parameters  ->  import them into a bank  ->  run CD-CAT
# Generating responses must therefore never read the bank; instead it takes
# Q, the model and parameters and passes them to GDINA::simGDINA() unchanged.
#
# [THE ORDER OF THINGS] In real research the sequence is:
#     collect responses -> fit item parameters -> import them into a bank
#     -> run the CD-CAT
# Generating responses must therefore never read the bank; it takes Q, the model
# and the parameters from outside and hands them to GDINA::simGDINA() unchanged.
# The bank is built from the very same parameters, so the "true" bank and the
# simulated data agree without inverting the real-world order.
#
# Supported models and parameters (all passed through to GDINA unchanged):
#   models  DINA / DINO / GDINA / ACDM / LLM / RRUM / ...
#   params  gs.parm (J x 2, or a length-2 vector = same values for every item)
#         delta.parm (GDINA's delta form)
#         catprob.parm (one pattern-probability vector per item)
# =============================================================================


#' Generate a 0/1 Q-matrix for a dichotomous CD-CAT
#'
#' Builds the Q-matrix that [p01_gen_bank()] and [p01_gen_data()] consume: an
#' integer `J x K` matrix, one row per item and one column per attribute, whose
#' entries say which attributes each item measures. It works in the dichotomous
#' parametric framework of the G-DINA model family and needs no data, no
#' calibration and no item parameters, which makes it the natural first step of
#' a simulation study. By default the first `K` items form the identity block
#' -- one attribute each -- and the remaining items are split between two- and
#' three-attribute items; `prop_att` replaces those counts and `qid = FALSE`
#' unpins the identity block. Only the attribute allocation is random, so
#' identical arguments and an identical `seed` give an identical matrix. The
#' result is a Q-matrix and nothing else: the item parameters that turn it into
#' a bank are supplied by [p01_gen_bank()], never here.
#'
#' @param K Number of attributes, that is, the number of columns. A single
#'   positive whole number, coerced with [as.integer()]; it fixes the column
#'   count and the column names `A1`...`AK`, and together with `J` it fixes the
#'   default allocation. `K = 1` is allowed and makes every item measure the
#'   single attribute. `J >= K` is required, because the identity block consumes
#'   `K` rows. `NA`, zero, a negative value or a non-whole value such as `2.5`
#'   raises "`K` must be a single integer >= 1".
#' @param J Number of items, that is, the number of rows. A single positive
#'   whole number. `J = K` is legal and returns exactly the identity matrix;
#'   `J < K` raises "There are fewer items (J) than attributes (K)" rather than
#'   returning a truncated design. `J` is the denominator of the default
#'   allocation and must equal `sum(prop_att)` whenever `prop_att` is supplied.
#'   `NA`, zero or a negative value raises "`J` must be a single integer >= 1".
#' @param prop_att Number of items per attribute count; `NULL` (default) means
#'   "use the built-in design". When supplied, a numeric vector of non-negative
#'   whole numbers whose entry `i` is the number of items measuring exactly `i`
#'   attributes, for example `c(3, 0, 7)` for three single-attribute items, no
#'   two-attribute item and seven three-attribute items. It must sum to `J`, and
#'   its length may exceed `K` only if every entry beyond position `K` is zero.
#'   With `qid = TRUE`, `prop_att[1]` must be at least `K`, because the first
#'   `K` of those items are the identity block; with `qid = FALSE` every entry
#'   is drawn freely. The default is `J` when `K = 1`, `c(K, J - K)` when
#'   `K = 2`, and `c(K, floor((J - K) / 2), ceiling((J - K) / 2))` when
#'   `K >= 3`, so roughly half of the non-anchor items measure two attributes
#'   and half measure three. A non-numeric vector, an `NA`, a negative or
#'   non-whole entry, a sum different from `J`, a positive count beyond position
#'   `K`, or `prop_att[1] < K` under `qid = TRUE` raises an error that quotes
#'   the offending numbers.
#' @param qid Whether to pin the identity block. A single `TRUE` (default) or
#'   `FALSE`. `TRUE` makes rows `1..K` the identity, so item `k` measures
#'   attribute `k` and nothing else: the usual CD-CAT simulation design, and the
#'   reason every attribute is measured at least once. `FALSE` pins nothing, so
#'   the first rows are ordinary items and the single-attribute items are drawn
#'   at random. It is read together with `prop_att` only, hence `qid = TRUE`
#'   with `prop_att[1] < K` is an error; `qid = NA` fails with a base R
#'   condition rather than a `cdcat_error`, and a numeric `0` / `1` is accepted
#'   as `FALSE` / `TRUE`.
#' @param seed Random seed. `NULL` (default) leaves the global RNG state alone,
#'   so two calls differ; a single integer is passed to [set.seed()] before any
#'   draw, which reproduces the whole matrix. The seed is consumed here, so the
#'   call advances the stream for everything that follows in the same session.
#'
#' @param p_attr Optional probability that an item measures a given attribute,
#'   a single number in `(0, 1)`. When supplied, the design switches from
#'   "counts" to "probability": every free row draws its attribute set with
#'   \eqn{K} independent Bernoulli(\code{p_attr}) trials instead of taking a
#'   fixed number of attributes. `NULL` (default) keeps the count design. It
#'   cannot be combined with `prop_att` (supplying both is an error), because
#'   the two decide the same thing in different ways. This mirrors the
#'   `p_attr` argument of the polytomous modules, so a dichotomous and a
#'   polytomous design can be built with the same construction.
#' @param max_attempts Redraw budget used only in probability mode, a positive
#'   whole number, default `20`. A draw that comes out empty is redrawn up to
#'   this many times; if it is still empty the item falls back to a single
#'   uniformly chosen attribute, which is counted in the `"n_fallback"`
#'   attribute of the result. Larger values cost time only.
#'
#' @return An integer matrix with `J` rows and `K` columns:
#'   \describe{
#'     \item{entries}{0/1, where `1` means the item measures the attribute.
#'       Every row holds at least one `1`; in the count design at most
#'       `min(3, K)` of them, in probability mode up to `K`. No item measures
#'       nothing.}
#'     \item{`colnames`}{`"A1"`, ..., `"AK"`, in attribute order. There are no
#'       row names.}
#'     \item{rows}{count design only: non-decreasing number of measured
#'       attributes, the identity block first (when `qid = TRUE`), then the
#'       remaining single-attribute items, then the two- and three-attribute
#'       ones, so `table(rowSums())` reads the allocation off directly. In
#'       probability mode the sizes are random and no ordering is imposed.}
#'     \item{columns}{at least one `1` in every column, that is, every attribute
#'       is measured by at least one item.}
#'     \item{`"n_fallback"` attribute}{probability mode only: how many items
#'       needed the last-resort single-attribute fallback. Always `0` for a
#'       sensible `p_attr`; a large value means `p_attr` is too small.}
#'   }
#'   It is a plain integer matrix, not a `p01_bank`: it carries neither item
#'   parameters nor response probabilities, and no print method.
#'
#' @details
#' Write \eqn{A_j \subseteq \{1, \ldots, K\}} for the attribute set of item `j`
#' and \eqn{n_j = |A_j|} for its size. The matrix is
#' \deqn{Q_{jk} = I(k \in A_j),}
#' where \eqn{I(\cdot)} is the indicator function and the groups are the items
#' with \eqn{n_j = 1}, \eqn{n_j = 2} and \eqn{n_j = 3}. The identity block is
#' the special case \eqn{A_j = \{j\}} for \eqn{j \le K}; every other item draws
#' its \eqn{n_j} attributes uniformly without replacement from
#' \eqn{\{1, \ldots, K\}}, independently across items. An item never measures
#' more than three attributes, so a design that needs four-attribute items has
#' to be written by hand.
#'
#' \strong{What is random and what is not.} Only the attribute sets are drawn.
#' The row count, the column names, the group sizes and the ordering rule are
#' fixed by `K`, `J`, `prop_att` and `qid`, so two designs with the same
#' arguments differ only in which attributes land in which row, and not at all
#' when `seed` is the same. Nothing here is estimated, and no data are involved.
#'
#' \strong{Probability mode.} With `p_attr` the item sizes are no longer fixed:
#' row `j` draws \eqn{A_j} with \eqn{K} independent Bernoulli trials of
#' probability \code{p_attr}, conditioning on \eqn{|A_j| \ge 1}. The size is
#' therefore \eqn{n_j \sim \mathrm{Binomial}(K, p)} truncated at 1, with
#' \deqn{E[n_j] = \frac{Kp}{1 - (1-p)^K},}
#' and the share of single-attribute items grows sharply as `p` falls: at
#' \eqn{K = 5}, \eqn{p = 0.2} about 61\% of the items measure one attribute,
#' against \eqn{K/J} for the count design. Use \eqn{p \approx 0.42} at
#' \eqn{K = 5} to reproduce the density of the default count design. Unlike the
#' count design, probability mode imposes no ordering on the rows and no cap of
#' three attributes per item. The identity block is still pinned when
#' `qid = TRUE`, so the start-up rules keep a guaranteed single-attribute item
#' per attribute. The same construction is used by the dichotomous
#' nonparametric module and by the polytomous generators, so the four modules
#' can be given one density.
#'
#' \strong{The last-resort repair.} After the draw, any attribute column that is
#' still all zero receives a `1` in one uniformly chosen row. The repair keeps
#' the invariant that every attribute is measured, at the price that the
#' repaired row then measures one attribute more than its group announces, so
#' `rowSums()` can exceed the group size in that row. With the default design
#' and `qid = TRUE` the identity block already covers every attribute and the
#' repair never fires; with `qid = FALSE` or a sparse `prop_att` it can.
#'
#' \strong{Boundary cases.} `K = 1` returns a single column of ones; `J = K`
#' returns exactly the identity matrix; `J < K` is refused rather than
#' truncated, because a design with fewer items than attributes cannot carry an
#' identity block; `prop_att` may contain zeros, so a design without any
#' two-attribute item is legal.
#'
#' \strong{Cost.} Storage is \eqn{O(JK)} integers and the drawing is one
#' `sample.int()` call of at most three integers per item: about 0.01 s for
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
#' de la Torre, J. (2011). The generalized DINA model framework.
#' \emph{Psychometrika}, 76(2), 179--199. \doi{10.1007/s11336-011-9207-7}
#'
#' @seealso [p01_gen_bank()] to attach item parameters and obtain a bank;
#'   [p01_gen_data()] to simulate responses from the same Q-matrix; [p01_bank()]
#'   for the bank constructor; [cdcat_patterns()] for the attribute pattern
#'   order that `p1` columns follow.
#' @family p01 generate
#'
#' @examples
#' ## ---- 1) the default design: identity block, then two and three attributes
#' Q <- p01_gen_Q(K = 4, J = 30, seed = 1)
#' dim(Q)                        # 30 4
#' colnames(Q)                   # "A1" "A2" "A3" "A4"
#' unname(Q[1:4, ])              # the identity block: one attribute per item
#' table(rowSums(Q))             # 4 13 13 items measure 1, 2, 3 attributes
#' colSums(Q)                    # 17 18 18 16: every attribute is measured
#'
#' ## ---- 2) explicit counts, and a design without the identity block
#' A <- p01_gen_Q(K = 3, J = 10, prop_att = c(3, 0, 7), seed = 2)
#' table(rowSums(A))             # 3 7: there is no two-attribute item at all
#' B <- p01_gen_Q(K = 3, J = 12, qid = FALSE, seed = 3)
#' table(rowSums(B))             # 3 4 5: the default counts, nothing pinned
#' colSums(B)                    # 9 9 8: single-attribute items are drawn
#'
#' ## ---- 3) boundary cases and the requests that are refused
#' p01_gen_Q(K = 1, J = 5, seed = 4)       # 5 x 1, every entry is 1
#' dim(p01_gen_Q(K = 3, J = 3, seed = 5))  # 3 3: exactly the identity matrix
#' tryCatch(p01_gen_Q(K = 5, J = 3, seed = 6),
#'          error = function(e) conditionMessage(e))
#' ## "There are fewer items (3) than attributes (5)."
#' tryCatch(p01_gen_Q(K = 2, J = 10, prop_att = c(1, 2), seed = 7),
#'          error = function(e) conditionMessage(e))
#' ## "`prop_att` sums to 3 but must sum to J (10)."
#' tryCatch(p01_gen_Q(K = 3, J = 10, prop_att = c(2, 8), seed = 8),
#'          error = function(e) conditionMessage(e))
#' ## "`prop_att[1]` must be at least K when `qid = TRUE`."
#'
#' ## ---- 5) probability mode: the design follows p_attr, not fixed counts
#' P <- p01_gen_Q(K = 5, J = 300, p_attr = 0.2, seed = 9)
#' dim(P)                        # 300 5
#' table(rowSums(P))             # most items measure a single attribute
#' colSums(P)                    # every attribute is still measured
#' attr(P, "n_fallback")         # 0: no item needed the single-attribute fallback
#' ## a larger p_attr brings the density back towards the count design
#' table(rowSums(p01_gen_Q(K = 5, J = 300, p_attr = 0.42, seed = 9)))
#'
#' \donttest{
#' ## ---- 4) a bank-sized design
#' big <- p01_gen_Q(K = 5, J = 300, seed = 7)
#' dim(big)                      # 300 5
#' table(rowSums(big))           # 5 147 148
#' }
#' @export
p01_gen_Q <- function(K, J, prop_att = NULL, qid = TRUE, seed = NULL,
                      p_attr = NULL, max_attempts = 20L) {
  K <- .p01_check_count(K, "K")
  J <- .p01_check_count(J, "J")
  if (J < K) .cdcat_abort("There are fewer items (", J, ") than attributes (", K, ").")
  if (!is.null(seed)) set.seed(seed)

  ## ---------------------------------------------------------------- mode P
  ## Probability mode, the same construction as the polytomous generators and
  ## the dichotomous nonparametric module: every free row draws its attribute
  ## set with K independent Bernoulli(p_attr) trials, so the size is
  ## Binomial(K, p_attr) truncated at 1 rather than a fixed count. The identity
  ## block is still pinned when qid = TRUE, because the Q start-up rule only
  ## trusts single-attribute items.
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
    max_attempts <- .p01_check_count(max_attempts, "max_attempts")
    qid <- isTRUE(qid)

    Q <- matrix(0L, J, K)
    idx <- 0L
    ## the identity block goes first so that attribute k has one guaranteed
    ## single-attribute item, whatever the draws below turn out to be
    if (qid) {
      for (k in seq_len(K)) {
        idx <- idx + 1L
        Q[idx, k] <- 1L
      }
    }
    n_fallback <- 0L
    for (i in seq_len(J - idx)) {
      idx <- idx + 1L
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
      Q[idx, ] <- drawn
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
  ##    How many items measure 1 / 2 / 3 attributes. prop_att cannot be longer
  ##    than K: with K = 1 there is only "one attribute", with K = 2 only
  ##    "one / two", and K >= 3 has the third group.
  if (is.null(prop_att)) {
    rest <- J - K
    max_att <- min(3L, K)
    if (max_att == 1L) {
      prop_att <- J
    } else if (max_att == 2L) {
      prop_att <- c(K, rest)
    } else {
      n2 <- rest %/% 2L
      n3 <- rest - n2
      prop_att <- c(K, n2, n3)
    }
  }
  if (!is.numeric(prop_att) || anyNA(prop_att) || any(prop_att < 0) ||
      any(prop_att != as.integer(prop_att))) {
    .cdcat_abort("`prop_att` must be a vector of non-negative integers.")
  }
  prop_att <- as.integer(prop_att)
  if (sum(prop_att) != J) {
    .cdcat_abort("`prop_att` sums to ", sum(prop_att), " but must sum to J (", J, ").")
  }
  if (any(prop_att > 0 & seq_along(prop_att) > K)) {
    .cdcat_abort("`prop_att` cannot be longer than K.")
  }
  if (qid && prop_att[1] < K) {
    .cdcat_abort("`prop_att[1]` must be at least K when `qid = TRUE`.")
  }

  ##    Place the identity block, then fill the remaining rows by count
  Q <- matrix(0L, J, K)
  idx <- 0L
  if (qid) {
    for (k in seq_len(K)) {
      idx <- idx + 1L
      Q[idx, k] <- 1L
    }
  }
  counts <- prop_att
  counts[1] <- counts[1] - if (qid) K else 0L
  for (kj in seq_along(counts)) {
    for (i in seq_len(counts[kj])) {
      idx <- idx + 1L
      Q[idx, sample.int(K, kj)] <- 1L
    }
  }

  ##    Safety net: every attribute must be measured at least once
  for (k in seq_len(K)) {
    if (!any(Q[, k] == 1L)) Q[sample.int(J, 1L), k] <- 1L
  }

  colnames(Q) <- paste0("A", seq_len(K))
  Q
}


#' Check that exactly one parameter form is supplied
#'
#' Validator shared by [p01_gen_data()] and [p01_gen_bank()]. Exactly one of the
#' three forms must be non-`NULL`; none, or more than one, is an error raised
#' before anything is simulated, so the caller never has to guess which form
#' would have been used.
#'
#' @param gs.parm,delta.parm,catprob.parm The three parameter forms, described
#'   in [p01_gen_data()].
#' @return `TRUE` invisibly when exactly one form is supplied; otherwise the
#'   call fails with a `cdcat_error` naming the forms.
#' @noRd
.p01_check_parms <- function(gs.parm, delta.parm, catprob.parm) {
  n <- (!is.null(gs.parm)) + (!is.null(delta.parm)) + (!is.null(catprob.parm))
  if (n == 0L) {
    .cdcat_abort("Supply one of `gs.parm`, `delta.parm` or `catprob.parm`.")
  }
  if (n > 1L) {
    .cdcat_abort("Supply only one of `gs.parm`, `delta.parm` and `catprob.parm`.")
  }
  invisible(TRUE)
}


#' Coerce the guessing/slipping argument to a `J x 2` matrix
#'
#' Validator shared by [p01_gen_data()] and [p01_gen_bank()]. A `J x 2` matrix
#' or data frame is kept, a length-2 vector is recycled to `J` rows, a one-row
#' matrix is recycled to `J` rows, and the result is coerced to double with
#' columns named `g` and `s`. This is the only reshaping applied to any
#' parameter form; `delta.parm` and `catprob.parm` are passed through untouched.
#'
#' @param gs.parm Guessing and slipping parameters, as described in
#'   [p01_gen_data()]. `NULL` is passed through as `NULL`.
#' @param J Number of items, used to check the row count and to recycle a single
#'   row or a length-2 vector to `J` rows.
#' @return A `J x 2` double matrix with columns `g` and `s`, or `NULL` when
#'   `gs.parm` is `NULL`. A non-numeric value, a column count other than two, a
#'   length-2 mismatch or a row count that is neither `J` nor one raises an
#'   error.
#' @noRd
.p01_as_gs <- function(gs.parm, J) {
  if (is.null(gs.parm)) return(NULL)
  if (is.data.frame(gs.parm)) gs.parm <- as.matrix(gs.parm)
  if (!is.matrix(gs.parm)) {
    if (!is.numeric(gs.parm) || length(gs.parm) != 2L) {
      .cdcat_abort("`gs.parm` must be a J x 2 matrix or a vector of length 2.")
    }
    gs.parm <- matrix(rep(as.numeric(gs.parm), J), nrow = J, byrow = TRUE)
  }
  if (ncol(gs.parm) != 2L) {
    .cdcat_abort("`gs.parm` must have two columns (g, s).")
  }
  if (nrow(gs.parm) == 1L) gs.parm <- gs.parm[rep(1L, J), , drop = FALSE]
  if (nrow(gs.parm) != J) {
    .cdcat_abort("`gs.parm` must have ", J, " rows, one per item.")
  }
  storage.mode(gs.parm) <- "double"
  colnames(gs.parm) <- c("g", "s")
  gs.parm
}


#' Simulate 0/1 responses from externally supplied parameters
#'
#' Draws one attribute profile per simulee and then one dichotomous response per
#' item, and returns both. This is the **only** entry point for responses in the
#' dichotomous parametric framework: it takes `Q`, the model and item parameters
#' from outside and never reads a bank, as it must, because in a real study the
#' order is responses, then calibration, then the bank, then the CAT. The
#' parameters go straight to [GDINA::simGDINA()], so `"DINA"`, `"DINO"`,
#' `"GDINA"`, `"ACDM"`, `"LLM"` and `"RRUM"` are all available, and exactly one
#' of the three parameter forms may be given. Nothing is estimated here. The
#' parameters that produce the data also produce the bank in [p01_gen_bank()],
#' so a simulated data set and its bank describe the same items without
#' inverting that order.
#'
#' @param Q The Q-matrix: a `J x K` numeric matrix or data frame with one row
#'   per item and one column per attribute, entries 0/1, no `NA`. A row of zeros
#'   (an item that measures nothing) and a column of zeros (an attribute that no
#'   item measures) both raise an error that names the offending rows or
#'   columns; unnamed columns are named `A1`...`AK`. Item `j` of `Q` is column
#'   `j` of the response matrix. Passing a `p01_bank` -- which is a list, not a
#'   matrix -- raises "`Q` must be a matrix or a data frame", and that is
#'   deliberate: use [p01_gen_bank()] to build a bank from the same parameters.
#' @param N Number of simulees. A single non-negative whole number, default
#'   `500`. `N = 1` is allowed: GDINA drops a dimension when it samples a single
#'   profile, so `dat` and `attribute` are restored to one row each. `N = 0` is
#'   not refused either -- GDINA simply returns zero rows -- although such a
#'   data set is useless. The value is passed through without validation, so a
#'   non-integer or negative `N` surfaces as a GDINA error rather than as a
#'   `cdcat_error`.
#' @param model Model name handed to GDINA, default `"GDINA"`. A single
#'   character string naming the response function in the notation of the G-DINA
#'   framework, for example `"DINA"`, `"DINO"`, `"ACDM"`, `"LLM"` or `"RRUM"`.
#'   It selects which of the three parameter forms is meaningful and how GDINA
#'   resolves it; the name is not checked here, so a misspelling fails inside
#'   GDINA with an opaque message.
#' @param gs.parm Guessing and slipping parameters, a `J x 2` numeric matrix or
#'   data frame with columns `g` and `s` (one row per item), or a length-2
#'   vector `c(g, s)` recycled to every item. A one-row matrix is also recycled
#'   to `J` rows, and the result is coerced to double and column-named `g`, `s`.
#'   `g` is the success probability of a person who masters none of the
#'   attributes the item measures, and `1 - s` that of a person who masters all
#'   of them, so `g + s < 1` is required. Exactly one of `gs.parm`,
#'   `delta.parm` and `catprob.parm` must be given. A non-numeric value, a
#'   length other than 2, a column count other than two, or a row count that is
#'   neither `J` nor one raises an error that quotes the expected shape.
#' @param delta.parm Delta parameters, the low-level form: a list of length `J`
#'   whose element `j` is a numeric vector of length `2^K_j` (`K_j` = attributes
#'   item `j` measures, so `2` entries per item under `"DINA"`/`"DINO"` and
#'   `2^K_j` under `"GDINA"`). It is passed through untouched, so GDINA decides
#'   whether the implied probabilities are legal and reports a boundary error if
#'   they are not. Mutually exclusive with
#'   the other two forms; supplying it removes the random middle parameters, so
#'   the call is then determined by `delta.parm` and `seed` alone.
#' @param catprob.parm Success probabilities, the most transparent form: a list
#'   of length `J` whose element `j` holds `2^K_j` probabilities, one per
#'   pattern of the attributes item `j` measures, in the row order of
#'   [cdcat_patterns()] applied to those attributes (names such as `"P(00)"` are
#'   optional). Entries must lie in `[0, 1]` with no `NA`. Passed through
#'   untouched, so a wrong length or an out-of-range value fails inside GDINA.
#'   Mutually exclusive with the other two forms and also free of random middle
#'   parameters.
#' @param gs.args List of options forwarded to GDINA and read only with
#'   `gs.parm`. The default `list(type = "random", mono.constraint = TRUE)`
#'   draws the parameters of the intermediate patterns of models that have them
#'   (`"GDINA"`, `"ACDM"`, `"LLM"`, `"RRUM"`), so the `g` and `s` you supply pin
#'   only the two extreme patterns; `type = "equal"` gives every attribute the
#'   same weight, and `mono.constraint = TRUE` enforces monotonicity for
#'   `"GDINA"`. Silently ignored when `delta.parm` or `catprob.parm` is given.
#' @param att.dist Attribute distribution, one of `"uniform"` (default),
#'   `"higher.order"`, `"mvnorm"` or `"categorical"`. `"uniform"` draws every
#'   one of the `2^K` patterns with probability `1 / 2^K`; the other three read
#'   their parameters from `...` (`higher.order.parm`, `mvnorm.parm`,
#'   `att.prior`). Used by all three parameter forms. The value is not validated
#'   here: an unknown name fails inside GDINA with a message that does not
#'   mention `att.dist`.
#' @param ... Further arguments passed unchanged to [GDINA::simGDINA()], for
#'   example `higher.order.parm`, `mvnorm.parm`, `att.prior` or `item.names`.
#'   Do not repeat an argument this function already sets (`N`, `Q`, `model`,
#'   the three parameter forms, `gs.args`, `att.dist`): passing one of them
#'   twice raises "formal argument ... matched by multiple actual arguments".
#' @param seed Random seed. `NULL` (default) leaves the current RNG state
#'   untouched; a single integer is passed to [set.seed()] immediately before
#'   the GDINA call, which reproduces the attribute draw and the responses
#'   together. It reproduces this call and nothing else: two calls with the same
#'   seed but different parameters still describe different items.
#'
#' @return A list of three elements, with no class and no print method:
#'   \describe{
#'     \item{`dat`}{`N x J` integer matrix of responses without column names;
#'       row `i` is examinee `i`, column `j` is item `j`, and every entry is 0
#'       or 1.}
#'     \item{`attribute`}{`N x K` numeric 0/1 matrix with column names
#'       `"A1"`...`"AK"`; row `i` is the true profile of examinee `i`, one of the
#'       `2^K` rows of [cdcat_patterns()]. It is supplied by GDINA, drawn from
#'       `att.dist`.}
#'     \item{`fit`}{the raw `simGDINA` object (class `simGDINA`), with elements
#'       `dat`, `Q`, `attribute`, `att.group`, `catprob.parm`, `delta.parm`,
#'       `LCprob.parm`, `higher.order.parm`, `mvnorm.parm` and `call`; its
#'       `catprob.parm` is the resolved parameter set that [p01_gen_bank()]
#'       reuses, so the two can be kept consistent.}
#'   }
#'   Row `i` of `dat` and row `i` of `attribute` always belong to the same
#'   examinee, and column `j` of `dat` belongs to row `j` of `Q`. Nothing about
#'   the bank (`p1`, `irp`, `cache`) is returned, because generation never
#'   builds one.
#'
#' @details
#' \strong{Response function.} Under `"DINA"` the probability of a correct
#' answer is
#' \deqn{P(X_{ij} = 1 \mid \alpha) = g_j + (1 - s_j - g_j)\eta_j(\alpha),}
#' where \eqn{\eta_j(\alpha) = 1} when the profile masters every attribute item
#' `j` measures and 0 otherwise. `"DINO"` replaces \eqn{\eta_j} by the
#' disjunctive indicator, which is 1 as soon as at least one of those attributes
#' is mastered. `g_j` is therefore the success probability of a person who
#' masters none of the measured attributes and \eqn{1 - s_j} that of a person
#' who masters all of them, and the two-parameter form requires
#' \eqn{g_j + s_j < 1}; GDINA refuses a violation with a message containing
#' `1-s-g<0`. `"GDINA"`, `"ACDM"`, `"LLM"` and `"RRUM"` add parameters for the
#' intermediate patterns, which is exactly why `gs.parm` alone does not pin
#' them.
#'
#' \strong{The three forms.} Exactly one of `gs.parm`, `delta.parm` and
#' `catprob.parm` may be given; none, or more than one, is an error raised
#' before anything is simulated. All three are indexed by item, never by
#' attribute. `gs.parm` is the only form reshaped here -- a length-2 vector or a
#' one-row matrix is recycled to `J` rows -- while `delta.parm` and
#' `catprob.parm` are passed through untouched, so GDINA's own checks decide
#' whether they are legal. `gs.args` is read only in the `gs.parm` branch.
#'
#' \strong{What the seed does and does not fix.} `seed` is applied immediately
#' before the GDINA call, so it reproduces the attribute draw and the responses
#' together. With `gs.parm` and a model that has intermediate parameters
#' (`"GDINA"`, `"ACDM"`, `"LLM"`, `"RRUM"`) those parameters are drawn at
#' random, so a bank built by [p01_gen_bank()] from the same `g` and `s` need
#' not describe the same items; pass `delta.parm` or `catprob.parm` when the
#' bank has to be the generating model exactly. Under `"DINA"` and `"DINO"` the
#' parameters are fully determined by `g` and `s` and the two paths agree.
#'
#' \strong{Boundary cases.} `N = 1` is legal and returns `1 x J` / `1 x K`
#' matrices. `K = 1` gives a one-column attribute matrix and leaves `dat`
#' unchanged. A single-item `Q` is accepted here. `N` is not validated, so
#' `N = 0` yields zero rows rather than an error.
#'
#' \strong{Cost.} Dominated by the GDINA call: about 0.05 s for `N = 500`,
#' `J = 30`, `K = 5` under `"DINA"` and about 0.08 s under `"GDINA"`, linear in
#' `N`.
#'
#' The call stops when
#' \itemize{
#'   \item none, or more than one, of the three parameter forms is given;
#'   \item `gs.parm` is neither a `J x 2` matrix / data frame nor a length-2
#'     vector, has a column count other than two, or a row count that is
#'     neither `J` nor one;
#'   \item `Q` is not a matrix or data frame, holds `NA`, a value other than
#'     0/1, an item that measures nothing, or an attribute that no item
#'     measures;
#'   \item GDINA rejects the parameters, for instance `g + s >= 1` or a
#'     probability outside `[0, 1]`;
#'   \item `model` or `att.dist` names something GDINA does not know: those are
#'     GDINA's own errors and do not mention the argument.
#' }
#'
#' @references
#' de la Torre, J. (2011). The generalized DINA model framework.
#' \emph{Psychometrika}, 76(2), 179--199. \doi{10.1007/s11336-011-9207-7}
#'
#' @seealso [p01_gen_Q()] for the Q-matrix this function consumes;
#'   [p01_gen_bank()] for the bank side of the same parameters; [p01_bank()] for
#'   the bank constructor; [cdcat_patterns()] for the profile row order of
#'   `attribute`; [p01_run()] to administer a CAT on the matching bank.
#' @family p01 generate
#'
#' @examples
#' ## ---- 1) minimal: 12 items, one g and s per item, 100 simulees
#' Q  <- p01_gen_Q(K = 3, J = 12, seed = 1)
#' gs <- cbind(g = rep(0.15, 12), s = rep(0.10, 12))
#' d  <- p01_gen_data(Q, N = 100, model = "DINA", gs.parm = gs, seed = 2)
#' names(d)                          # "dat" "attribute" "fit"
#' dim(d$dat)                        # 100 12
#' dim(d$attribute)                  # 100 3
#' range(d$dat)                      # 0 1
#' round(mean(d$dat), 3)             # 0.388 with this seed
#' round(colMeans(d$attribute), 2)   # 0.57 0.52 0.54: uniform attributes
#'
#' ## ---- 2) the same items said through delta.parm and catprob.parm
#' d2 <- p01_gen_data(Q, N = 100, model = "DINA", seed = 3,
#'                    delta.parm = d$fit$delta.parm)
#' d3 <- p01_gen_data(Q, N = 100, model = "DINA", seed = 4,
#'                    catprob.parm = d$fit$catprob.parm)
#' round(c(gs = mean(d$dat), delta = mean(d2$dat),
#'         catprob = mean(d3$dat)), 3)     # 0.388 0.377 0.393
#'
#' ## ---- 3) boundary cases: one simulee, and what is refused
#' d1 <- p01_gen_data(Q, N = 1, model = "DINA", gs.parm = gs, seed = 5)
#' dim(d1$dat)                       # 1 12: GDINA's vector is made a matrix
#' dim(d1$attribute)                 # 1 3
#' tryCatch(p01_gen_data(Q, N = 10, gs.parm = gs, delta.parm = list()),
#'          error = function(e) conditionMessage(e))
#' ## "Supply only one of `gs.parm`, `delta.parm` and `catprob.parm`."
#' tryCatch(p01_gen_data(Q, N = 10), error = function(e) conditionMessage(e))
#' ## "Supply one of `gs.parm`, `delta.parm` or `catprob.parm`."
#'
#' \donttest{
#' ## ---- 4) the matching bank, and a six-item CAT run on it
#' bank <- p01_gen_bank(Q, model = "DINA", gs.parm = gs)
#' out  <- p01_run(bank, d$dat, selection = "PWKL",
#'                 termination = p01_stop_fixed(6), truth = d$attribute,
#'                 seed = 6)
#' round(p01_indices(out)[c("PMR", "AMR")], 2)   # 0.78 0.89
#' }
#' @export
p01_gen_data <- function(Q, N = 500, model = "GDINA",
                         gs.parm = NULL, delta.parm = NULL,
                         catprob.parm = NULL,
                         gs.args = list(type = "random",
                                        mono.constraint = TRUE),
                         att.dist = "uniform", ..., seed = NULL) {
  Q <- .p01_check_Q(Q)
  .p01_check_parms(gs.parm, delta.parm, catprob.parm)
  gs.parm <- .p01_as_gs(gs.parm, nrow(Q))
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
  ## GDINA drops attribute to a vector when N = 1; restore it to N x K
  att <- sim$attribute
  if (is.null(dim(att))) att <- matrix(att, nrow = N, ncol = ncol(Q))
  list(dat = dat, attribute = as.matrix(att), fit = sim)
}


#' Build a dichotomous bank from externally supplied parameters
#'
#' Turns a Q-matrix and one of three parameter forms into a `p01_bank` as if the
#' parameters had been estimated from data, but without any response data and
#' without a calibration step. This is the bank builder of a simulation study,
#' where the item parameters are known by construction; [p01_bank()] and
#' [p01_as_bank()] are the empirical counterparts that start from `p1` or from a
#' fitted model. The arguments are those of [p01_gen_data()] minus the
#' sample-size ones, so a bank and a data set generated with the same parameters
#' and the same `Q` describe the same items. GDINA resolves the parameters into
#' one success probability per item and per pattern of the attributes that item
#' measures, and those probabilities are projected onto the `2^K` patterns to
#' form `p1`. No response is simulated for the user: a single simulee is drawn
#' only because resolving the parameters requires a GDINA call.
#'
#' @param Q The Q-matrix: a `J x K` numeric matrix or data frame with entries
#'   0/1, no `NA`, no all-zero row and no all-zero column; `NULL` (default)
#'   means "draw one with [p01_gen_Q()] from `K` and `J`". Unnamed columns are
#'   named `A1`...`AK` in the bank. Its row count fixes the bank's `J` and its
#'   column count fixes the bank's `K`, whatever `K` and `J` say. A malformed
#'   matrix, a zero row or a zero column raises an error naming the offending
#'   items or attributes.
#' @param model Model name handed to GDINA, default `"GDINA"`; one string such
#'   as `"DINA"`, `"DINO"`, `"ACDM"`, `"LLM"` or `"RRUM"`. It selects the
#'   response function used to resolve the parameters, and it is recorded in
#'   `bank$model` for provenance. It is not validated here, so a misspelling
#'   fails inside GDINA.
#' @param gs.parm Guessing and slipping parameters: a `J x 2` numeric matrix or
#'   data frame with columns `g` and `s` (one row per item), or a length-2
#'   vector `c(g, s)` recycled to every item, where a one-row matrix is recycled
#'   too. `g` is the success probability with none of the item's attributes
#'   mastered and `1 - s` that with all of them mastered, so `g + s < 1` is
#'   required. Exactly one of the three parameter forms must be supplied; a
#'   non-numeric value, a wrong column count or a row count other than `J` or
#'   one raises an error before GDINA is called.
#' @param delta.parm Delta parameters, the low-level form: a list of length `J`
#'   whose element `j` holds the `2^K_j` deltas of item `j` (`2` per item under
#'   `"DINA"`/`"DINO"`). Passed through untouched, so GDINA decides whether the
#'   implied probabilities are legal. Mutually exclusive with the other two
#'   forms, and the deterministic choice: with `delta.parm` or `catprob.parm`
#'   the bank does not depend on the RNG state.
#' @param catprob.parm Success probabilities, the most transparent and the most
#'   deterministic form: a list of length `J` whose element `j` holds `2^K_j`
#'   values in `[0, 1]` with no `NA`, one per pattern of the attributes item `j`
#'   measures, in the row order of [cdcat_patterns()] applied to those
#'   attributes. Passed through untouched, so a wrong length or an out-of-range
#'   value fails inside GDINA. Mutually exclusive with the other two forms.
#' @param gs.args List of options forwarded to the resolving GDINA call and read
#'   only with `gs.parm`. The default
#'   `list(type = "random", mono.constraint = TRUE)` draws the parameters of the
#'   intermediate patterns of `"GDINA"`, `"ACDM"`, `"LLM"` and `"RRUM"`, which
#'   is why such a bank depends on the RNG state; `type = "equal"` gives every
#'   attribute the same weight. Silently ignored when `delta.parm` or
#'   `catprob.parm` is given.
#' @param params Provenance label for the parameters: `"known"` (default) for
#'   true values, `"estimated"` for values fitted to a sample. Matched with
#'   [match.arg()], so abbreviations such as `"est"` are accepted. It is stored
#'   in `bank$params` and printed, and nothing in this module branches on it, so
#'   the two labels produce identical banks. An unknown string raises
#'   "'arg' should be one of ...", and a vector raises "'arg' must be of
#'   length 1".
#' @param source Free-text provenance note, `"generated"` by default, stored in
#'   `bank$source` and shown by `print()`. It never affects computation, so
#'   `"generated"`, `"user"` or `"calibrated on N = 300"` behave alike.
#' @param K Number of attributes used only when `Q = NULL`: a single positive
#'   whole number, default `5`, passed to [p01_gen_Q()]. When `Q` is supplied it
#'   is ignored entirely, so an inconsistent `K` is not detected.
#' @param J Number of items used only when `Q = NULL`: a single positive whole
#'   number, default `100`, passed to [p01_gen_Q()] and hence subject to its
#'   `J >= K` rule. Ignored when `Q` is supplied.
#' @param qid Whether the drawn Q-matrix pins the identity block, used only when
#'   `Q = NULL`; a single `TRUE` (default) or `FALSE`, passed to [p01_gen_Q()].
#'   Ignored when `Q` is supplied.
#' @param seed Random seed for the drawn Q-matrix, used only when `Q = NULL`:
#'   `NULL` (default) leaves the RNG state alone and an integer is passed to
#'   [set.seed()]. **When `Q` is supplied it is ignored**, so it does not make a
#'   `gs.parm` bank on a model with intermediate parameters reproducible; see
#'   Details.
#'
#' @return A `p01_bank`, a list of class `p01_bank` with elements:
#'   \describe{
#'     \item{`Q`}{`J x K` numeric 0/1 matrix, the validated Q-matrix, columns
#'       named `A1`...`AK`.}
#'     \item{`K`, `J`}{integer scalars: the number of attributes and the number
#'       of items.}
#'     \item{`ks`}{the `2^K x K` integer attribute pattern table from
#'       [cdcat_patterns()]; its row order is the column order of `p1` and
#'       `irp`.}
#'     \item{`p1`}{`J x 2^K` numeric matrix, `p1[j, a] = P(X_j = 1 | alpha_a)`,
#'       entries in `[0, 1]`; it is constant across patterns that agree on the
#'       attributes item `j` measures.}
#'     \item{`irp`}{`J x 2^K` numeric 0/1 matrix, the conjunctive ideal response
#'       implied by `Q`: `irp[j, a]` is 1 exactly when pattern `a` masters every
#'       attribute of item `j`.}
#'     \item{`cache`}{list of four precomputed `J x 2^K` matrices `A`, `lg`,
#'       `lg1` and `h`: `p1` clamped into `[1e-12, 1 - 1e-12]`, its two log
#'       tables and the binary entropy term, so that the KL indices never take a
#'       logarithm at selection time.}
#'     \item{`model`, `source`, `params`}{character scalars: the arguments as
#'       supplied, recorded for provenance only.}
#'   }
#'   `print()` shows `Items`, `Attributes`, `Patterns`, the range of `p1`,
#'   whether an ideal response is present, `Model`, `Source` and `Parameters`,
#'   and returns the bank invisibly. Two calls with the same parameters and the
#'   same RNG state return identical banks.
#'
#' @details
#' \strong{How the parameters become `p1`.} GDINA resolves all three parameter
#' forms into one success probability per item and per pattern of the attributes
#' that item measures; the bank needs those probabilities, not the parameters.
#' Writing \eqn{A_j} for the attribute set of item `j` and \eqn{\alpha_{A_j}}
#' for the sub-pattern of \eqn{\alpha} on those attributes,
#' \deqn{p_{ja} = c_j(\alpha_{a, A_j}),}
#' where \eqn{c_j} is the vector GDINA returned for item `j`. Because the value
#' depends on \eqn{\alpha_{a, A_j}} only, `p1` is constant across patterns that
#' agree on the measured attributes -- an invariant that [p01_bank()] re-checks
#' and that catches the most common hand-entry mistake. The ideal response
#' `irp` is *not* taken from GDINA: it is the conjunctive pattern implied by
#' `Q`, which keeps it consistent with the ideal responses of the other modules.
#'
#' \strong{Why a GDINA call and what it costs.} No responses are simulated for
#' the user; GDINA is called with a single simulee only because resolving the
#' parameters requires a call, and that simulated profile is discarded. The call
#' still draws random numbers, and it does so even when `Q` is supplied.
#'
#' \strong{The `seed` trap.} `seed` travels to [p01_gen_Q()] and is read only on
#' the `Q = NULL` path; when `Q` is given it is ignored. Combined with the RNG
#' draw of the resolving call this means that a bank built from `gs.parm` alone
#' on a model with intermediate parameters changes from call to call (observed
#' differences of up to 0.6 in `p1`), whereas a `"DINA"` or `"DINO"` bank does
#' not, because its parameters are fully determined by `g` and `s`. A
#' reproducible bank comes from one of three routes: pass `delta.parm` or
#' `catprob.parm`, call [set.seed()] immediately before this call, or let the
#' function draw `Q` itself with a `seed`.
#'
#' \strong{Agreement with the data.} The same parameters produce the same model
#' in [p01_gen_data()], so a bank and a simulated data set built from one
#' parameter set describe the same items without inverting the research order
#' (responses, calibration, bank, CAT). With a fixed `delta.parm` or
#' `catprob.parm` the agreement is exact up to GDINA's storage precision: on a
#' `"GDINA"` bank the delta round trip differs from the category probabilities
#' by about `5e-05` in `p1`, far below any practical tolerance.
#'
#' \strong{Boundary cases.} `Q = NULL` draws a Q-matrix from `K = 5`,
#' `J = 100` and `qid = TRUE` by default. `K = 1` and `J = 1` are legal, and `J`
#' smaller than `K` is possible only when `Q` is supplied, because
#' [p01_gen_Q()] refuses that case. `params` and `source` are labels: `"known"`
#' and `"estimated"` banks behave identically.
#'
#' \strong{Cost.} One GDINA call with a single simulee plus \eqn{O(J 2^K)} work
#' for `p1`, the ideal response and the log tables: about 0.06 s for `J = 30`,
#' `K = 5`.
#'
#' The call stops when
#' \itemize{
#'   \item none, or more than one, of the three parameter forms is given;
#'   \item `gs.parm` has the wrong shape, or `Q` is malformed;
#'   \item `params` is not a single one of `"estimated"` and `"known"`;
#'   \item GDINA rejects the parameters, for instance `g + s >= 1`;
#'   \item `model` names something GDINA does not know, or `K`, `J` or `qid`
#'     is invalid on the `Q = NULL` path.
#' }
#'
#' @references
#' de la Torre, J. (2011). The generalized DINA model framework.
#' \emph{Psychometrika}, 76(2), 179--199. \doi{10.1007/s11336-011-9207-7}
#'
#' @seealso [p01_gen_data()] to sample responses from the same parameters;
#'   [p01_gen_Q()] for the Q-matrix that fixes `Q`, `K` and `J`; [p01_bank()]
#'   for the constructor that validates `p1` against `Q`; [p01_as_bank()] for a
#'   bank from a fitted model; [p01_bank_details()] for a per-item summary;
#'   [p01_run()] to administer a CAT on the result.
#' @family p01 generate
#'
#' @examples
#' ## ---- 1) a bank from the same parameters the data would use
#' Q  <- p01_gen_Q(K = 3, J = 12, seed = 1)
#' gs <- cbind(g = rep(0.15, 12), s = rep(0.10, 12))
#' bank <- p01_gen_bank(Q, model = "DINA", gs.parm = gs)
#' bank                              # 12 items, 8 patterns, p1 in [0.15, 0.9]
#' names(bank)
#' dim(bank$p1)                      # 12 8: one column per attribute pattern
#' dim(bank$irp)                     # 12 8, entries 0/1
#' c(params = bank$params, source = bank$source)   # "known" "generated"
#'
#' ## ---- 2) p1 depends only on the attributes the item measures
#' bank$p1[1, ]                      # 0.15 0.9 0.15 0.15 0.9 0.9 0.15 0.9
#' p01_bank_details(bank)[1:3, c("item", "n_attributes", "p_master",
#'                               "p_no_master")]
#' ## single-attribute items: 0.9 on mastered, 0.15 on non-mastered patterns
#'
#' ## ---- 3) boundary cases: Q omitted, and what is refused
#' b2 <- p01_gen_bank(K = 3, J = 20, model = "DINA",
#'                    gs.parm = c(0.15, 0.10), seed = 2)
#' dim(b2$p1)                        # 20 8
#' table(rowSums(b2$Q))              # 3 8 9
#' tryCatch(p01_gen_bank(Q), error = function(e) conditionMessage(e))
#' ## "Supply one of `gs.parm`, `delta.parm` or `catprob.parm`."
#' tryCatch(p01_gen_bank(Q, gs.parm = c(0.6, 0.5)),
#'          error = function(e) conditionMessage(e))
#' ## GDINA refuses g + s >= 1: the message contains "1-s-g<0"
#'
#' \donttest{
#' ## ---- 4) `seed` acts only when Q is NULL: G-DINA banks follow the RNG
#' set.seed(1); g1 <- p01_gen_bank(Q, model = "GDINA", gs.parm = gs)
#' set.seed(2); g2 <- p01_gen_bank(Q, model = "GDINA", gs.parm = gs)
#' identical(g1$p1, g2$p1)           # FALSE: the middle parameters are random
#' dg <- p01_gen_data(Q, N = 5, model = "GDINA", gs.parm = gs, seed = 9)
#' b3 <- p01_gen_bank(Q, model = "GDINA", delta.parm = dg$fit$delta.parm)
#' b4 <- p01_gen_bank(Q, model = "GDINA",
#'                    catprob.parm = dg$fit$catprob.parm)
#' round(max(abs(b3$p1 - b4$p1)), 6) # 5e-05: the delta round trip
#' }
#' @export
p01_gen_bank <- function(Q = NULL, model = "GDINA",
                         gs.parm = NULL, delta.parm = NULL,
                         catprob.parm = NULL,
                         gs.args = list(type = "random",
                                        mono.constraint = TRUE),
                         params = "known", source = "generated",
                         K = 5L, J = 100L, qid = TRUE, seed = NULL) {
  if (is.null(Q)) Q <- p01_gen_Q(K = K, J = J, qid = qid, seed = seed)
  Q <- .p01_check_Q(Q)
  .p01_check_parms(gs.parm, delta.parm, catprob.parm)
  gs.parm <- .p01_as_gs(gs.parm, nrow(Q))

  ## N = 1 is only used to obtain catprob.parm; the parameters do not depend on N
  sim <- if (!is.null(gs.parm)) {
    GDINA::simGDINA(N = 1, Q = Q, model = model, gs.parm = gs.parm,
                    gs.args = gs.args)
  } else if (!is.null(delta.parm)) {
    GDINA::simGDINA(N = 1, Q = Q, model = model, delta.parm = delta.parm)
  } else {
    GDINA::simGDINA(N = 1, Q = Q, model = model, catprob.parm = catprob.parm)
  }

  p1 <- .p01_p1_from_catprob(Q, sim$catprob.parm)
  p01_bank(Q, p1, model = model, source = source, params = params)
}
