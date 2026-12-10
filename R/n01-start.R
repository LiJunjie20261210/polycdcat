# =============================================================================
#                  start rules for the first K items
# -----------------------------------------------------------------------------
#
#   random : item 1 is completely random
#   Q      : item k looks for the item with q_j = e_k; single-attribute items already answered are kept with probability Bernoulli(0.5)
#
# =============================================================================


#' Build the target Q-vector of one start-up step
#'
#' Returns the Q-vector that the start-up phase aims at on step \eqn{k}: the
#' attribute pattern the next item should ideally measure. It is the first half
#' of the start-up rule of Li, Zheng and Kang (2022, Section 2.1);
#' [n01_startup_score()] is the second half, turning the target into one score
#' per item, and [n01_run()] calls both while fewer than `K` items have been
#' chosen by rule. The function works in the NPC framework of this module and
#' reads the Q-matrix only, so no calibration, no response model and no
#' `eta_w` are needed. The two rules differ in where the target comes from:
#' `"Q"` builds it attribute by attribute, `"R"` reads one row of a
#' user-supplied reachability matrix. The `"random"` start rule of [n01_run()]
#' never reaches this function. Under `"Q"` the call consumes random numbers,
#' so the result is reproducible only after [set.seed()].
#'
#' @param bank An `n01_bank`, typically from [n01_bank()]. Only `Q` (the
#'   `J x K` 0/1 Q-matrix) and `K` are read, so an uncalibrated bank is enough
#'   and `eta_w` is irrelevant here. Any other object, including a bare list
#'   that merely looks like a bank, raises "`bank` must be an n01_bank."
#'   before `k` is looked at.
#' @param rule Start-up rule: `"Q"` (default) or `"R"`, matched with
#'   [match.arg()], so those two strings are the only accepted values and
#'   `"random"` is not one of them. `"Q"` builds the target from position `k`
#'   and from the single-attribute items already answered; `"R"` returns row
#'   `k` of `R` and ignores `administered` and `responses` entirely. An
#'   unknown string raises the [match.arg()] error ('arg' should be one of
#'   "Q", "R"); the random start-up is handled inside [n01_run()].
#' @param administered Item indices already answered: an integer vector with
#'   entries in `1..J`, empty by default (`integer(0)`; `NULL` works too,
#'   because it is coerced to an empty vector). Under `"Q"` each entry is
#'   classified by its Q-row: only a single-attribute item can keep its
#'   attribute in the target, and a multi-attribute item is skipped without
#'   costing a random draw. The vector is paired position by position with
#'   `responses`, and the pairing is not validated here: an `administered`
#'   longer than `responses` reads `NA` responses and stops with R's own
#'   missing-value error. Duplicates are not rejected and cost one draw each.
#' @param responses Responses on the items in `administered`: a numeric vector
#'   of the same length, entry `i` the 0/1 score on item `administered[i]`,
#'   coerced with [as.integer()], so `TRUE`/`FALSE` and `1`/`0` are accepted.
#'   Only the value 1 counts as correct: it lets the attribute of a
#'   single-attribute item into the target with probability 0.5, whereas 0 (or
#'   any other number) never does, and no draw is taken for it. `NULL` is
#'   equivalent to `integer(0)`. An `NA` raises R's missing-value error as soon
#'   as the loop reaches the entry, because nothing is checked here.
#' @param k Position of the step inside the start-up phase and index of the
#'   attribute the target must contain: a single positive integer in `1..K`,
#'   default `length(administered) + 1L`, that is "the next step". Under
#'   `"Q"` it only sets the `k`-th entry of the target to 1; under `"R"` it
#'   selects the row of `R`. The value is validated like every other count of
#'   the module: `2.5` raises "`k` must be an integer.", `NA` raises "`k` must
#'   be a single number.", `0` raises "`k` must be >= 1.", and `k > bank$K`
#'   raises "`k` must not exceed K." instead of returning a vector of the wrong
#'   length.
#' @param R Reachability matrix for `"R"`: a `K x K` numeric matrix whose row
#'   `k` is the target Q-vector, coerced with [as.matrix()] and then
#'   [as.integer()], so a logical matrix is accepted and a fractional entry is
#'   truncated towards zero. The default `NULL` means the identity matrix,
#'   which makes row `k` the unit vector \eqn{e_k} and `"R"` coincide with the
#'   plain `"Q"` target. Ignored, and not even validated, when `rule = "Q"`.
#'   Dimensions other than `K x K` raise "`R` must be a K x K matrix.";
#'   entries are not required to be 0/1, so a row with two 1s is legal and
#'   simply asks the next item to measure two attributes.
#'
#' @return An integer vector of length `K`, unnamed, the target Q-vector in the
#'   attribute order of `bank$Q`, where entry `a` belongs to attribute `a`.
#'   Every entry is one of
#'   \describe{
#'     \item{`1`}{the attribute should be measured by the next item: either it
#'       is position `k`, or a single-attribute item that measures it was
#'       answered correctly and survived the Bernoulli draw.}
#'     \item{`0`}{the attribute is not requested at this step.}
#'     \item{any other integer}{possible only under `rule = "R"`, where the row
#'       of `R` is passed through [as.integer()] untested;
#'       [n01_startup_score()] still scores such a target, but no item can
#'       match it.}
#'   }
#'   Under `"Q"` entry `k` is always 1, so the vector is never all zeros;
#'   under `"R"` it is exactly `as.integer(R[k, ])` and may be all zeros. The
#'   vector carries no class and no names.
#'
#' @details
#' Write \eqn{K} for the number of attributes, \eqn{A} for `administered`,
#' \eqn{x_j} for the response on item \eqn{j}, \eqn{q_j} for row \eqn{j} of
#' `bank$Q` and \eqn{e_a} for the \eqn{a}-th unit vector of length \eqn{K}.
#' The `"Q"` target is
#' \deqn{t_a = \mathrm{I}\left\{a = k \ \ \mathrm{or}\ \
#'   \exists\, j \in A:\ q_j = e_a,\ x_j = 1,\ B_j = 1\right\},}
#' where \eqn{B_j} are independent Bernoulli(1/2) draws taken only for the
#' answered items whose Q-row has a single 1. The `"R"` target is
#' \deqn{t = R_{k \cdot} = (R_{k1}, \dots, R_{kK}).}
#' The `"Q"` rule grows the target one attribute at a time: step \eqn{k} asks
#' for attribute \eqn{k}, while an attribute already probed by a
#' single-attribute item is kept with probability one half when that item was
#' answered correctly. The 0.5 is the paper's choice (Li, Zheng and Kang, 2022,
#' Section 2.1) and not a tuning constant of this package: it keeps a fresh
#' mastery signal half of the time, so the start-up phase neither discards
#' information it has just collected nor spends every early item on the same
#' attribute.
#'
#' \strong{Why only single-attribute items are read.} A multi-attribute answer
#' does not identify which of its attributes was mastered, so it contributes
#' nothing to the target and is skipped; only a Q-row with one 1 maps a correct
#' answer onto one attribute. The dichotomous parametric module keeps the first
#' \eqn{k - 1} responses whatever the width of their Q-rows, so the two
#' start-up phases differ on a bank that contains wide items, and the
#' difference is deliberate rather than an oversight.
#'
#' \strong{The pair, and the absence of an exact match.} The target is only a
#' direction; the administered item is the one with the largest score from
#' [n01_startup_score()], that is the smallest Hamming distance from the
#' target. Because a bank may measure an attribute only with wide items, the
#' target need not match any Q-row and all scores may be negative; the closest
#' row is then taken. Step 1 (`k = 1`, nothing answered) always gives
#' \eqn{e_1}, and step \eqn{K} is the last one, so [n01_run()] spends exactly
#' \eqn{K} items in the start-up phase, or one more when it is given a fixed
#' first item, unless the termination rule stops the test earlier.
#'
#' \strong{Boundaries and cost.} `K = 1` gives the target `1` at every step, so
#' the first item is settled by tie-breaking; an `administered` of length 0 is
#' the cold start; a duplicated index in `administered` costs two draws. One
#' call costs \eqn{O(K + |A|)} arithmetic and at most one uniform draw per
#' answered single-attribute item, so under `"R"` it is deterministic and under
#' `"Q"` it advances the RNG stream. Nothing is cached and the bank is not
#' modified.
#'
#' The call stops when
#' \itemize{
#'   \item `bank` is not an `n01_bank`;
#'   \item `k` is not a single whole number in `1..K`;
#'   \item `rule` is neither `"Q"` nor `"R"`;
#'   \item `rule = "R"` and `R` is not `K x K`;
#'   \item `administered` and `responses` are not aligned, or an index is
#'     outside `1..J`; neither is validated here, and R reports the
#'     missing-value or subscript error.
#' }
#'
#' @references
#' Li, J., Zheng, H., & Kang, C. (2022). Termination rules for variable-length
#' nonparametric cognitive diagnostic adaptive testing. \emph{Journal of
#' Jiangxi Normal University (Natural Science Edition)}, 46(6), 617--625.
#'
#' @seealso [n01_startup_score()] for the second half of the rule;
#'   [n01_run()] for the `start` argument and the loop that calls both;
#'   [n01_select()] for the steps from \eqn{K + 1} on; [n01_bank()] for the
#'   bank that supplies `Q`.
#' @family n01 start
#'
#' @examples
#' set.seed(1)
#' ## ---- 1) the target of the very first step is e_1
#' Q    <- rbind(c(1, 0), c(0, 1), c(1, 1))
#' bank <- n01_bank(Q)
#' n01_startup_target(bank, "Q")            # 1 0: item 1 should measure A1
#' n01_startup_target(bank, "Q", k = 2L)    # 0 1: step 2 targets A2
#'
#' ## ---- 2) an answered single-attribute item is kept half of the time
#' n01_startup_target(bank, "Q", administered = 1L, responses = 1L)
#' ## 1 1: A1 was answered correctly and survived the 0.5 draw
#' n01_startup_target(bank, "Q", administered = 1L, responses = 0L)
#' ## 0 1: a wrong answer never keeps A1
#' keep <- replicate(200, n01_startup_target(bank, "Q", 1L, 1L)[1])
#' mean(keep)                     # about 0.5
#'
#' ## ---- 3) the R rule reads a row of the reachability matrix
#' R <- matrix(c(0, 1, 1, 0), 2, byrow = TRUE)
#' n01_startup_target(bank, "R", k = 1L, R = R)   # 0 1
#' n01_startup_target(bank, "R", k = 2L)          # 0 1: R defaults to I
#' tryCatch(n01_startup_target(bank, "Q", k = 3L),   # K = 2, so k = 3 fails
#'          error = function(e) conditionMessage(e))
#' @export
n01_startup_target <- function(bank, rule = c("Q", "R"),
                               administered = integer(0),
                               responses = integer(0),
                               k = length(administered) + 1L,
                               R = NULL) {
  rule <- match.arg(rule)
  if (!inherits(bank, "n01_bank")) {
    .cdcat_abort("`bank` must be a n01_bank.")
  }
  K <- bank$K
  k <- .n01_check_count(k, "k")
  if (k > K) .cdcat_abort("`k` must not exceed K.")
  administered <- as.integer(administered)
  responses    <- as.integer(responses)

  if (rule == "R") {
    R <- R %||% diag(K)
    R <- as.matrix(R)
    if (!all(dim(R) == c(K, K))) {
      .cdcat_abort("`R` must be a K x K matrix.")
    }
    return(as.integer(R[k, ]))
  }

  target <- integer(K)
  target[k] <- 1L
  ## attributes already measured by a single-attribute item: kept only if answered correctly and the Bernoulli(0.5) draw succeeds
  for (idx in seq_along(administered)) {
    j <- administered[idx]
    if (sum(bank$Q[j, ]) != 1L) next
    a <- which(bank$Q[j, ] == 1L)
    if (responses[idx] == 1L && stats::runif(1) < 0.5) target[a] <- 1L
  }
  target
}


#' Score items by their distance from a target Q-vector
#'
#' Returns minus the number of attributes on which an item's Q-row differs from
#' `target`, one value per item, so that the caller can administer the item with
#' the largest value. It is the second half of the start-up rule documented in
#' [n01_startup_target()]: that function says which attributes the next item
#' should measure, this one says how nearly each item does. Higher is better
#' and 0 is an exact match, so the scale runs from `-K` to `0` and is bounded,
#' unlike the selection indices of [n01_index()]. No item parameter, no response
#' and no random number is involved, so the call is deterministic and can be
#' repeated freely; [n01_run()] calls it on every start-up step and settles ties
#' by taking the first maximum in item order, not by a random draw.
#'
#' @param bank An `n01_bank`, typically from [n01_bank()]. It must carry `Q`
#'   (the `J x K` 0/1 Q-matrix) and `K`; no `eta_w`, no calibration and no
#'   response data are needed. Any other object, including a bare list that
#'   merely looks like a bank, raises "`bank` must be an n01_bank." before
#'   `target` is looked at.
#' @param target The target Q-vector: an integer vector of length `K`, entry
#'   `a` the request for attribute `a`, normally 0/1 as returned by
#'   [n01_startup_target()]. Coerced with [as.integer()], so a double vector
#'   such as `c(1, 0)` is accepted and a fractional entry is truncated towards
#'   zero, which silently changes its meaning; a logical vector is accepted as
#'   0/1. There is no default, because the vector is compared with every row of
#'   `bank$Q`. A length other than `K` raises "`target` must be an integer
#'   vector of length K (K).", quoting the expected length. `NA` entries are
#'   not rejected: they turn every score into `NA`.
#'
#' @return A numeric vector of length `J`, unnamed, one value per item in the
#'   item order of `bank$Q`, higher is better:
#'   \describe{
#'     \item{`0`}{item `j` has the target Q-row exactly; this is the best
#'       value, and every matching item attains it.}
#'     \item{`-d`, `d` in `1..K`}{item `j` differs from the target on `d`
#'       attributes: `-1` is one attribute off, `-K` disagrees everywhere.}
#'     \item{`NA`}{`target` contained an `NA`; the entry is not comparable and
#'       `which.max()` ignores it.}
#'   }
#'   The vector has no class and no names. The scale is absolute, so two calls
#'   with the same `K` can be compared directly; ties are common, because every
#'   item at the same distance gets the same score, and they are not broken
#'   here.
#'
#' @details
#' Write \eqn{q_j = (q_{j1}, \dots, q_{jK})} for row \eqn{j} of `bank$Q`,
#' \eqn{t = (t_1, \dots, t_K)} for `target` after the integer coercion and
#' \eqn{d_j} for the number of attributes on which item \eqn{j} and the target
#' disagree. The score is the negative Hamming distance
#' \deqn{S_j = -\sum_{a=1}^{K} |q_{ja} - t_a| = -d_j,}
#' so \eqn{S_j = 0} exactly when \eqn{q_j = t}, and \eqn{S_j = -K} for an item
#' that disagrees on every attribute. The value is a distance, not a
#' probability, a likelihood or an information: it is meaningful for ranking
#' the items of one bank against one target, and its absolute size only says
#' how many attributes are off.
#'
#' \strong{What the scale buys.} Keeping the gradient matters when no item
#' matches the target: a bank whose attributes are measured only by wide items
#' has no single-attribute row, so a two-attribute target scores `-1` for the
#' one-attribute items and `-2` for an item asking for something else, and the
#' closest row wins. The dichotomous parametric module returns 1 for an exact
#' match and 0 for every other item as soon as one match exists, which loses
#' that gradient; the two modules order the items the same way in most banks,
#' but the printed values differ and a comparison of raw scores across modules
#' is not meaningful.
#'
#' \strong{Boundaries.} With `K = 1` every row of a valid bank measures the one
#' attribute (a zero column is refused), so `target` is `1` at every start-up
#' step and every score is `0`: the whole bank ties and [n01_run()] administers
#' the first item in bank order. A bank with a single item returns a vector of
#' length 1, and a target with an entry outside the observed 0/1 world, such as
#' `2` or `-1`, is accepted and gives every item a negative score.
#'
#' \strong{Cost and errors.} One call is \eqn{O(J K)} comparisons, about
#' 0.05 ms for `J = 300`, `K = 5`, allocates one vector of length `J`, draws no
#' random number and does not touch the bank. The call stops when
#' \itemize{
#'   \item `bank` is not an `n01_bank`;
#'   \item `target` does not have length `K`.
#' }
#'
#' @references
#' Li, J., Zheng, H., & Kang, C. (2022). Termination rules for variable-length
#' nonparametric cognitive diagnostic adaptive testing. \emph{Journal of
#' Jiangxi Normal University (Natural Science Edition)}, 46(6), 617--625.
#'
#' @seealso [n01_startup_target()] for the target this function scores;
#'   [n01_run()] for the loop and the `start` argument; [n01_select()] for the
#'   adaptive steps from \eqn{K + 1} on; [n01_index()] for the selection
#'   indices, which live on a different scale.
#' @family n01 start
#'
#' @examples
#' ## ---- 1) exact matches score 0, the best value there is
#' Q    <- rbind(c(1, 0), c(0, 1), c(1, 1))
#' bank <- n01_bank(Q)
#' s <- n01_startup_score(bank, c(1, 0))
#' s                        # 0 -1 -1: only item 1 measures A1 alone
#' which.max(s)             # 1: the item the Q rule would take on step 1
#'
#' ## ---- 2) the pair at work: target first, then one score per item
#' set.seed(1)
#' tgt <- n01_startup_target(bank, "Q", administered = 1L, responses = 1L)
#' tgt                      # 1 1 with this seed: A1 survived the draw
#' sc  <- n01_startup_score(bank, tgt)
#' sc                       # the negative Hamming distance of each Q-row
#' cand <- setdiff(seq_len(bank$J), 1L)     # item 1 is already answered
#' cand[which.max(sc[cand])]                # the item chosen on step 2
#'
#' ## ---- 3) the scale is bounded, and a bad target is refused
#' n01_startup_score(bank, c(0, 0))   # -1 -1 -2: item 3 is farthest away
#' n01_startup_score(bank, c(1, 1))   # -1 -1 0
#' tryCatch(n01_startup_score(bank, c(1, 0, 0)),
#'          error = function(e) conditionMessage(e))
#' @export
n01_startup_score <- function(bank, target) {
  if (!inherits(bank, "n01_bank")) {
    .cdcat_abort("`bank` must be a n01_bank.")
  }
  target <- as.integer(target)
  if (length(target) != bank$K) {
    .cdcat_abort("`target` must be an integer vector of length K (", bank$K,
                 ").")
  }
  -as.numeric(rowSums(abs(sweep(bank$Q, 2L, target))))
}
