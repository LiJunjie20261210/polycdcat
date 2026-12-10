# =============================================================================
#                       nonparametric item selection
# -----------------------------------------------------------------------------
#
#   NPS  : candidates = { j : irp_j(alpha_hat) != irp_j(alpha_tilde) }, one item drawn at random from the candidates
#
# The two criteria differ because this is **as in the literature**: NPS only asks "can they be separated" (0/1).
#
# The return value is a "score vector", not a single item number: separable items get 1 (GNPS gives the difference).
# =============================================================================


#' The two most likely attribute patterns
#'
#' `alpha1` is the pattern with the smallest distance; with ties two are drawn at random (what GNPS does).
#'
#' @param d Distance vector.
#' @param two_from_ties Whether to draw two from tied minima when there are ties.
#'   Whether to draw two from the tied minima (GNPS) or to take one minimum and
#'   then the next best (NPS).
#' @return Integer vector of length 2 (pattern row numbers).
#' @noRd
.n01_top_two <- function(d, two_from_ties = FALSE) {
  best <- which(d == min(d))
  if (two_from_ties && length(best) > 1L) {
    pick <- best[sample.int(length(best), 2L)]
    return(pick)
  }
  p1 <- if (length(best) > 1L) best[sample.int(length(best), 1L)] else best
  d2 <- d
  d2[p1] <- Inf
  second <- which(d2 == min(d2))
  p2 <- if (length(second) > 1L) second[sample.int(length(second), 1L)] else second
  c(p1, p2)
}


#' Select items by the NPS index in the NPC framework
#'
#' Scores every item of a dichotomous bank with the nonparametric selection
#' rule NPS: an item gets 1 when its 0/1 ideal response differs between the
#' two most likely attribute patterns, and `-Inf` otherwise, so the result is
#' a candidate set rather than a ranking. Works in the NPC framework of the
#' 0/1 nonparametric module: it reads only the conjunctive ideal response
#' matrix `bank$irp` implied by the Q-matrix, and needs no item parameters, no
#' calibration sample and no posterior. Implements the NPS rule of Section 2.2
#' of Li et al. (2022); [n01_sel_gnps()] is the continuous GNPC variant, and
#' the weighted indices of the same framework average over all \eqn{2^K}
#' patterns instead of comparing two.
#'
#' @param bank An `n01_bank`, typically from [n01_bank()]. It must carry `J`,
#'   `K`, `ks` (the `2^K x K` pattern table) and `irp` (the `J x 2^K` 0/1
#'   conjunctive ideal response matrix); [n01_bank()] builds all four from the
#'   Q-matrix. `bank$eta_w` is ignored even when present, because the NPC rule
#'   is defined on the 0/1 responses. Any other object, including a bare
#'   Q-matrix, raises an error.
#' @param responses Observed scores of the answered items: a numeric or integer
#'   vector of length `length(administered)`, in the same order as
#'   `administered`, every entry equal to 0 or 1. They form the right-hand
#'   side of the Hamming distance, so they decide which two patterns are the
#'   most likely. The empty vector is allowed when `administered` is empty too,
#'   and means "nothing answered yet". `NA`, a value outside 0/1, or a length
#'   different from `length(administered)` raises an error.
#' @param administered Item indices already answered by the examinee: an
#'   integer vector of indices in `1..J`, in the same order as `responses`.
#'   They are the items the distance is summed over, and they are scored
#'   `-Inf` themselves, so an answered item is never a candidate. The empty
#'   vector is allowed. Entries are coerced with [as.integer()]; `NA`, an
#'   index below 1 or above `J`, or a length different from `length(responses)`
#'   raises an error.
#'
#' @return A numeric vector of length `J`, unnamed, one entry per item in bank
#'   order:
#'   \describe{
#'     \item{`1`}{the item is unanswered and separates the two patterns, so it
#'       is a candidate. Every candidate has exactly this score: there is no
#'       second finite value and no larger one.}
#'     \item{`-Inf`}{the item was already administered, or its ideal response
#'       is identical under the two patterns, so it cannot tell them apart.}
#'   }
#'   The attribute `"pair"` is an integer vector of length 2 holding the row
#'   numbers in `bank$ks` of the two compared patterns. Its order is the order
#'   of the comparison and carries no meaning, because the criterion is
#'   symmetric; it is meant for checking a call, not for driving one. When
#'   every item has been answered the result is `-Inf` in all positions, which
#'   is a legitimate "no candidate" answer and not an error.
#'
#' @details
#' Write \eqn{A} for `administered`, \eqn{X_j} for the response to item
#' \eqn{j}, \eqn{r_j(c)} for `bank$irp[j, c]`, and \eqn{\alpha_c} for row
#' \eqn{c} of `bank$ks`. The Hamming distance between the responses and
#' pattern \eqn{c} is
#' \deqn{d_c = \sum_{j \in A} |r_j(c) - X_j|}
#' and the rule compares the two patterns with the smallest distances:
#' \deqn{\hat{c}_1 = \arg\min_c d_c, \qquad
#'   \hat{c}_2 = \arg\min_{c \ne \hat{c}_1} d_c}
#' The candidate set is the unanswered items on which the two ideal responses
#' differ, and the score is 1 on that set and `-Inf` elsewhere. This is the
#' NPS rule of Section 2.2 of Li et al. (2022).
#'
#' The scale is binary by design: the rule asks whether the two patterns can
#' be told apart at all, not how much an item would move the estimate. Two
#' consequences are the usual source of confusion.
#' \itemize{
#'   \item Every candidate ties at 1, so [n01_select()] draws one of them
#'     uniformly at random. NPS is therefore a random draw from the separating
#'     items, not the maximizer of a continuous index: two calls with the same
#'     input and different RNG states may administer different items, and both
#'     are correct.
#'   \item \eqn{\hat{c}_2} is the smallest distance after removing
#'     \eqn{\hat{c}_1}, not necessarily the second-smallest distance level.
#'     When the minimum is tied the second pattern can stay at the minimum,
#'     and it does; [n01_sel_gnps()] resolves the same tie differently, so the
#'     two functions can compare different pairs on the same bank.
#' }
#'
#' Ties are broken uniformly at random with [sample.int()]: one draw when the
#' minimum is tied, one more when the runner-up is tied. A call with unique
#' minima draws nothing and is reproducible without a seed. The comparison is
#' exact because `bank$irp` is 0/1, so no tolerance is involved and no item is
#' ever scored between 0 and 1. The reference implementation draws the item
#' inside its selection routine; this function returns the candidate set and
#' [n01_select()] performs the draw, so a fixed seed consumes random numbers in
#' a different order even though the distribution of the administered item is
#' the same.
#'
#' \strong{Edge cases.} With `administered = integer(0)` all \eqn{2^K}
#' patterns tie at distance 0, the pair is drawn at random, and an item scores
#' 1 exactly when the two drawn patterns differ on it. With `J = 1` the single
#' item is a candidate until it is answered. A bank that carries `eta_w` gives
#' the same answer as the uncalibrated version of the same bank, because the
#' matrix is not read. If every item that separates the pair has been
#' answered, no candidate remains and the vector is all `-Inf`;
#' [n01_select()] then falls back to a random unanswered item.
#'
#' \strong{Cost.} One call is \eqn{O(|A| 2^K + J)} floating-point work: the
#' distance reads the answered rows of `bank$irp`, the comparison reads two
#' columns, and the mask is linear in `J`. Memory is one vector of length `J`.
#' On the three-item example a call takes well under a millisecond.
#'
#' \strong{Errors.} The call stops when
#' \itemize{
#'   \item `bank` is not an `n01_bank`;
#'   \item `responses` and `administered` have different lengths;
#'   \item an entry of `administered` is `NA` or outside `1..J`;
#'   \item `responses` contains `NA` or a value other than 0 or 1.
#' }
#'
#' @references
#' Li, J., Zheng, H., & Kang, C. (2022). Termination rules for variable-length
#' nonparametric cognitive diagnostic adaptive testing. \emph{Journal of
#' Jiangxi Normal University (Natural Science Edition)}, 46(6), 617--625.
#'
#' @seealso [n01_sel_gnps()] for the continuous GNPC variant; [n01_index()]
#'   and [n01_select()] for the next step, which unmasks the candidates and
#'   breaks the ties; [n01_distance()] for the Hamming distance; [n01_bank()]
#'   for the object read here.
#' @family n01 selection
#'
#' @examples
#' ## ---- 1) minimal: which items separate the leading patterns?
#' Q <- rbind(c(1, 0), c(0, 1), c(1, 1))
#' bank <- n01_bank(Q)
#' set.seed(1)
#' s <- n01_sel_nps(bank, responses = 1, administered = 1)
#' s                    # -Inf 1 1: items 2 and 3 are candidates
#' attr(s, "pair")      # 2 4: patterns 10 and 11 are compared
#'
#' ## ---- 2) the caller draws one of the tied candidates
#' set.seed(1)
#' n01_select(bank, "NPS", responses = 1, administered = 1, candidates = 2:3)
#' ## 2 with this seed; seed 9 gives 3, and both are valid
#'
#' ## ---- 3) edge cases: answered items, and two refusals
#' set.seed(1)
#' n01_sel_nps(bank, responses = c(1, 1, 1), administered = 1:3)  # all -Inf
#' tryCatch(n01_sel_nps(bank, responses = 2, administered = 1),
#'          error = function(e) conditionMessage(e))
#' tryCatch(n01_sel_nps(bank, responses = 1, administered = 1:2),
#'          error = function(e) conditionMessage(e))
#'
#' \donttest{
#' ## ---- 4) inside the main loop: one full NPS condition
#' Q3 <- n01_gen_Q(K = 3, J = 12, seed = 1)
#' d  <- n01_gen_data(Q3, N = 30, model = "DINA",
#'                    gs.parm = c(0.2, 0.1), seed = 2)
#' out <- n01_run(n01_bank(Q3), d$dat, selection = "NPS",
#'                estimator = "npc", termination = n01_stop_fixed(6),
#'                truth = d$attribute, seed = 3)
#' range(out$test_length)                        # 6 6
#' round(n01_indices(out)[c("PMR", "AMR")], 3)   # 0.633 and 0.811
#' }
#' @export
n01_sel_nps <- function(bank, responses, administered) {
  ref <- .n01_ref(bank, "npc")
  d   <- n01_distance(bank, responses, administered, frame = "npc")
  pr  <- .n01_top_two(d, two_from_ties = FALSE)

  sep <- abs(ref[, pr[1]] - ref[, pr[2]]) > 0
  score <- ifelse(sep, 1, -Inf)
  score[as.integer(administered)] <- -Inf
  attr(score, "pair") <- pr          # the two patterns compared, for easy checking
  score
}


#' Select items by the GNPS index in the GNPC framework
#'
#' Scores every item of a calibrated dichotomous bank by the absolute
#' difference between the weighted ideal responses `eta_w` of the two most
#' likely attribute patterns, so a larger value means the item separates them
#' better. Works in the GNPC framework of the 0/1 nonparametric module: it
#' needs the `J x 2^K` matrix `bank$eta_w` and a squared distance, and it does
#' not read the 0/1 ideal responses. It is the continuous generalization of
#' the NPS rule of Li et al. (2022): NPS only marks the items that can
#' separate the pair, while GNPS ranks them by how far apart the two patterns
#' are on each item.
#'
#' @param bank An `n01_bank` that carries `eta_w`, typically built by
#'   [n01_bank()] with `eta_w` from [n01_gnpc_fit()] or from another
#'   calibration route. [n01_bank()] validates the matrix: `J x 2^K`, values in
#'   `[0, 1]`, columns in [cdcat_patterns()] order, constant across patterns
#'   that agree on the attributes an item measures. The bank must also carry
#'   `J` and the pattern table `ks`, which every bank has; `irp` is not read
#'   here. A bank whose `eta_w` is `NULL` stops the call with "GNPS needs
#'   `eta_w` in the bank", before any response is looked at.
#' @param responses Observed scores of the answered items: a numeric or integer
#'   vector of length `length(administered)`, in the same order as
#'   `administered`, every entry equal to 0 or 1. They enter the squared GNPC
#'   distance that selects the two patterns; they are not compared with
#'   `eta_w` directly. The empty vector is allowed when `administered` is empty
#'   too, and means "nothing answered yet": every pattern then ties. `NA`, a
#'   value outside 0/1, or a length different from `length(administered)`
#'   raises an error.
#' @param administered Item indices already answered by the examinee: an
#'   integer vector of indices in `1..J`, in the same order as `responses`.
#'   They are the items the distance is summed over, and they are scored
#'   `-Inf` themselves. The empty vector is allowed. Entries are coerced with
#'   [as.integer()]; `NA`, an index below 1 or above `J`, or a length different
#'   from `length(responses)` raises an error.
#'
#' @return A numeric vector of length `J`, unnamed, one entry per item in bank
#'   order:
#'   \describe{
#'     \item{finite, in `[0, 1]`}{the item is unanswered; the value is
#'       \eqn{|\eta^{(w)}_j(\hat{c}_1) - \eta^{(w)}_j(\hat{c}_2)|}, and larger
#'       means the item separates the two patterns better. Exactly 0 means the
#'       two patterns look identical on the item.}
#'     \item{`-Inf`}{the item was already administered, so it is not a
#'       candidate.}
#'   }
#'   The attribute `"pair"` is an integer vector of length 2 holding the row
#'   numbers in `bank$ks` of the two compared patterns, in comparison order;
#'   the order carries no meaning because the absolute difference is
#'   symmetric. Values are comparable only within one call, because they are
#'   differences of `eta_w` entries of the same bank. When every item has been
#'   answered the result is `-Inf` everywhere, which is a legitimate "no
#'   candidate" answer and not an error.
#'
#' @details
#' Write \eqn{A} for `administered`, \eqn{X_j} for the response to item
#' \eqn{j}, and \eqn{\eta^{(w)}_j(c)} for `bank$eta_w[j, c]`, the calibrated
#' weighted ideal response of item \eqn{j} under pattern \eqn{c}. The GNPC
#' frame uses the squared distance of Eq. (6) of the GNPC paper,
#' \deqn{d_c = \sum_{j \in A} (\eta^{(w)}_j(c) - X_j)^2}
#' and, exactly as NPS does on the 0/1 scale, it compares the two patterns
#' with the smallest distances. The index is then
#' \deqn{\Delta_j = |\eta^{(w)}_j(\hat{c}_1) - \eta^{(w)}_j(\hat{c}_2)|}
#' so the largest \eqn{\Delta_j} is the most attractive candidate. This
#' generalizes the NPS rule of Li et al. (2022) from a 0/1 indicator to a
#' magnitude; the GNPC framework itself is that of Chiu and Chang (2021),
#' whose `eta_w` is what the bank stores.
#'
#' \strong{How the pair is chosen.} When the minimum distance is unique,
#' \eqn{\hat{c}_1} is that pattern and \eqn{\hat{c}_2} is the smallest
#' distance after removing it, ties broken at random. When several patterns
#' share the minimum, both are drawn uniformly among the tied minima, so the
#' pair can be any two of the leaders; NPS instead keeps the first draw and
#' lets the second fall to the runner-up. The same input can therefore produce
#' different pairs, and hence different scores, under different RNG states.
#' Unique minima draw nothing and are reproducible without a seed.
#'
#' \strong{What the score does and does not say.} It compares exactly two
#' patterns, so it is not an average over the posterior and not a variance:
#' the weighted-difference and binary-search indices of the same module sum
#' over all \eqn{2^K} patterns and can rank items differently. A value of 0 is
#' common and means that the two patterns agree on every attribute the item
#' measures, in which case the bank invariant forces their `eta_w` entries to
#' be equal; such an item is scored but never preferred. Because `eta_w` is
#' continuous, exact ties at the maximum are rare but possible, and
#' [n01_select()] breaks them uniformly at random.
#'
#' \strong{Deviation from the reference code.} The GNPC distance is squared
#' here, as in Eq. (6); the reference implementation of this family compares
#' absolute deviations instead, so with continuous `eta_w` the two can choose a
#' different pair of patterns and score the items differently. The returned
#' object is the gap of every item under one pair, not a selected item; the
#' draw among the maxima happens in [n01_select()].
#'
#' \strong{Edge cases.} With `administered = integer(0)` all patterns tie at
#' distance 0, two of them are drawn, and the vector ranks the items by their
#' `eta_w` gap. With `J = 1` the single item is scored until it is answered.
#' If every item that separates the pair has been answered, the vector is all
#' `-Inf`; [n01_select()] then falls back to a random unanswered item.
#'
#' \strong{Cost.} One call is \eqn{O(|A| 2^K + J)}: the squared distance reads
#' the answered rows of `bank$eta_w`, and the score is one vectorised
#' difference of two columns plus the mask. Memory is one vector of length
#' `J`. On the three-item example a call takes well under a millisecond.
#'
#' \strong{Errors.} The call stops when
#' \itemize{
#'   \item `bank$eta_w` is `NULL`, with the message quoted under `bank`; this
#'     check runs first, so an uncalibrated bank is reported even when the
#'     responses are invalid as well;
#'   \item `bank` is not an `n01_bank` but does carry a non-NULL `eta_w`; the
#'     class is then rejected by the distance helper, and a bare matrix fails
#'     earlier with base R's "$ operator is invalid for atomic vectors";
#'   \item `responses` and `administered` have different lengths;
#'   \item an entry of `administered` is `NA` or outside `1..J`;
#'   \item `responses` contains `NA` or a value other than 0 or 1.
#' }
#'
#' @references
#' Li, J., Zheng, H., & Kang, C. (2022). Termination rules for variable-length
#' nonparametric cognitive diagnostic adaptive testing. \emph{Journal of
#' Jiangxi Normal University (Natural Science Edition)}, 46(6), 617--625.
#'
#' @seealso [n01_sel_nps()] for the binary rule on the same pair;
#'   [n01_gnpc_fit()] to build `eta_w`; [n01_index()] and [n01_select()] for
#'   the selection step; [n01_bank()] for the object read here.
#' @family n01 selection
#'
#' @examples
#' ## ---- 1) minimal: rank items by the eta_w gap of the leading pair
#' Q <- rbind(c(1, 0), c(0, 1), c(1, 1))
#' eta <- rbind(c(0.1, 0.8, 0.1, 0.8),
#'              c(0.1, 0.1, 0.7, 0.7),
#'              c(0.1, 0.3, 0.4, 0.9))
#' bank <- n01_bank(Q, eta_w = eta)
#' set.seed(1)
#' s <- n01_sel_gnps(bank, responses = 0, administered = 1)
#' round(s, 3)          # -Inf 0.6 0.3: item 2 separates the pair best
#' attr(s, "pair")      # 1 3: patterns 00 and 01 are compared
#' which.max(s)         # 2
#'
#' ## ---- 2) the same pair under NPS: a set, not a ranking
#' set.seed(1)
#' n01_sel_nps(bank, responses = 0, administered = 1)   # -Inf 1 -Inf
#' ## NPS only marks item 2; GNPS scores both and prefers item 2 as well
#'
#' ## ---- 3) errors: an uncalibrated bank, and a bad response
#' tryCatch(n01_sel_gnps(n01_bank(Q), responses = 0, administered = 1),
#'          error = function(e) conditionMessage(e))
#' tryCatch(n01_sel_gnps(bank, responses = 2, administered = 1),
#'          error = function(e) conditionMessage(e))
#' tryCatch(n01_sel_gnps(bank, responses = 1, administered = 1:2),
#'          error = function(e) conditionMessage(e))
#'
#' \donttest{
#' ## ---- 4) inside the main loop: one full GNPS condition
#' d <- n01_gen_data(Q, N = 20, model = "DINA",
#'                   gs.parm = c(0.2, 0.1), seed = 2)
#' out <- n01_run(bank, d$dat, selection = "GNPS", estimator = "gnpc",
#'                termination = n01_stop_fixed(2), truth = d$attribute,
#'                seed = 3)
#' range(out$test_length)                        # 2 2
#' round(n01_indices(out)[c("PMR", "AMR")], 3)   # 0.700 and 0.825
#' }
#' @export
n01_sel_gnps <- function(bank, responses, administered) {
  if (is.null(bank$eta_w)) {
    .cdcat_abort("GNPS needs `eta_w` in the bank. Call ",
                 "`n01_bank(Q, eta_w = ...)` or `n01_gnpc_fit()` first.")
  }
  d  <- n01_distance(bank, responses, administered, frame = "gnpc")
  pr <- .n01_top_two(d, two_from_ties = TRUE)

  score <- abs(bank$eta_w[, pr[1]] - bank$eta_w[, pr[2]])
  score[as.integer(administered)] <- -Inf
  attr(score, "pair") <- pr
  score
}
