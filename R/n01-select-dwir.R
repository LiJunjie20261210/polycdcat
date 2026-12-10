# =============================================================================
#                        distance-weighted ideal response
# -----------------------------------------------------------------------------
#   d(a)   = distance on the answered items (NPC absolute / GNPC squared)
#   d_w(a) = exp(min d - d_a)                     the optimal pattern is always 1
#   D_W(j) = sum_a d_w(a) * | r_j(alpha_hat) - r_j(a) |     r = irp or eta_w
#
# Intuition: |r_j(alpha_hat) - r_j(a)| says "whether this item can separate pattern a from the current estimate".
#
# =============================================================================


#' Score every item by the distance-weighted ideal response
#'
#' Computes the distance-weighted ideal response (DWIR) index of every item of a
#' dichotomous nonparametric bank and returns one score per item, so that the
#' caller can administer the largest finite value. Each of the \eqn{2^K}
#' attribute patterns is weighted by \eqn{d_w(a) = \exp(\min_b d_b - d_a)}, an
#' unnormalized exponential decay in the Hamming distance on the answered items,
#' and item \eqn{j} scores the weighted number of patterns whose ideal response
#' it separates from the current estimate. Works in the NPC framework, which needs
#' no calibration: the reference values are the 0/1 ideal responses `bank$irp`,
#' which follow from the Q-matrix alone. The `"gnpc"` frame uses the calibrated
#' weighted response instead, and [n01_sel_gdwir()] fixes that frame. This is the
#' index of Section 2.3 of Li et al. (2022).
#'
#' Unlike [n01_sel_hd_ndi()], which measures the deviation of the ideal response
#' from its own weighted mean, the gap here is taken against the current
#' estimate; unlike [n01_sel_nps()], which compares only the two most likely
#' patterns, every pattern contributes, with a weight that decays with distance.
#' The call is deterministic unless `est = NULL` leaves the minimum distance
#' tied, in which case the internal estimator breaks the tie at random.
#'
#' @param bank A `n01_bank`, typically from [n01_bank()]. It must carry the
#'   `J x K` 0/1 Q-matrix `Q`, the `2^K x K` pattern table `ks` and the
#'   `J x 2^K` conjunctive ideal response `irp`, all of which every bank built
#'   from a Q-matrix has. `frame = "gnpc"` additionally needs `bank$eta_w`, a
#'   `J x 2^K` matrix in `[0, 1]`; an uncalibrated bank raises an error that
#'   says how to obtain it instead of falling back to the 0/1 index. Any other
#'   object raises "`bank` must be a n01_bank." before any computation.
#' @param responses Responses of the examinee on the answered items: a numeric
#'   or integer vector of length `length(administered)`, each entry 0 or 1 and
#'   aligned **positionally** with `administered`, so the two vectors must be
#'   given in the same order. They enter only through the distance. An empty
#'   vector is allowed and means that nothing has been answered: every distance
#'   is 0 and every weight is 1. The vector is coerced with [as.numeric()], so
#'   `FALSE`/`TRUE` are read as 0/1; `NA`, or a value other than 0 or 1, raises
#'   an error.
#' @param administered Indices of the items the examinee has answered: an
#'   integer vector of length `length(responses)`, entries in `1..J`, in
#'   administration order, with item `administered[i]` answered as
#'   `responses[i]`. They define the distance and are set to `-Inf` in the
#'   result, so they are never candidates. `NA`, 0 or an index above `J` raises
#'   "`administered` item indices are out of range."; duplicates are not
#'   checked and would count the same item twice in every distance.
#' @param est Current attribute estimate: an integer vector of length `K` with
#'   entries 0/1, equal to one row of `bank$ks` (the order of
#'   [cdcat_patterns()]), as returned by [n01_estimate()]. It selects the
#'   reference column \eqn{r_j(\hat\alpha)} from which the gaps are measured.
#'   The default `NULL` estimates it inside the call with [n01_estimate()] in
#'   the same `frame`, that is the minimum-distance pattern with ties broken
#'   uniformly at random. The value is **not** required to minimize the
#'   distance and is not checked against `responses`: a stale estimate is
#'   accepted and changes the ranking. It must, however, be a row of the
#'   pattern table, and values are truncated with [as.integer()], so `1.9`
#'   becomes `1`; a length other than `K` raises "`est` must be an integer
#'   vector of length K", and a pattern that is not in the table, `NA`
#'   included, raises "`est` is not a valid pattern.".
#' @param frame Reference frame: `"npc"` (default) uses the 0/1 ideal response
#'   `bank$irp` and the absolute Hamming distance, `"gnpc"` uses the calibrated
#'   `bank$eta_w` and the squared distance. The value is partially matched with
#'   [match.arg()], so `"n"` and `"g"` work and anything else raises the
#'   `match.arg` error. `"gnpc"` on a bank with `eta_w = NULL` raises an error
#'   rather than falling back to `"npc"`, because the two frames answer
#'   different questions; [n01_sel_gdwir()] is the fixed-frame wrapper for that
#'   case.
#'
#' @return A numeric vector of length `J`, unnamed, one score per item in bank
#'   order; larger is more attractive.
#'   \describe{
#'     \item{finite, `>= 0`}{a candidate item. In the `"npc"` frame the value
#'       is the sum of \eqn{d_w(a)} over the patterns whose 0/1 ideal response
#'       differs from the estimate's, that is a weighted pattern count; in the
#'       `"gnpc"` frame the gaps are continuous, so it is a weighted distance.
#'       Either way it lies in \eqn{[0, 2^K - 1]}.}
#'     \item{`-Inf`}{an item listed in `administered`, which is not a candidate
#'       at this step. If every item has been answered the whole vector is
#'       `-Inf`.}
#'   }
#'   Scores are comparable only within one call: the total weight
#'   \eqn{\sum_a d_w(a)} depends on how many items have been answered and on
#'   the tie structure of the distance. No item is chosen and no tie is broken
#'   here; [n01_select()] does both.
#'
#' @details
#' Write \eqn{A} for `administered`, \eqn{X_j} for the response to item
#' \eqn{j \in A}, \eqn{\alpha_a} for row \eqn{a} of `bank$ks` and
#' \eqn{r_j(a)} for the reference value of item \eqn{j} under pattern
#' \eqn{\alpha_a}: the 0/1 ideal response `bank$irp` in the `"npc"` frame, the
#' calibrated weighted ideal response `bank$eta_w` in the `"gnpc"` frame. The
#' distance of pattern \eqn{a} is
#' \deqn{d_a = \sum_{j \in A} |r_j(a) - X_j|}
#' in the NPC framework and
#' \deqn{d_a = \sum_{j \in A} (r_j(a) - X_j)^2}
#' in the GNPC framework. The weights are
#' \deqn{d_w(a) = \exp(\min_b d_b - d_a)}
#' and the index of item \eqn{j} is
#' \deqn{D_W(j) = \sum_{a=1}^{2^K} d_w(a) |r_j(\hat\alpha) - r_j(a)|}
#' with \eqn{\hat\alpha} the pattern of `est`. This is the index of
#' Section 2.3 of Li et al. (2022).
#'
#' \strong{Why the weights are not normalized.} The paper writes the weight as
#' \eqn{\exp(\max_b d_b - d_a) / \exp(\max_b d_b - \min_b d_b)}, which is
#' algebraically the same as \eqn{d_w(a)}; this package uses the second form
#' because it cannot overflow. Dividing by \eqn{\sum_a d_w(a)}, as
#' [n01_weights()] does for the termination rules and as [n01_sel_hd_ndi()]
#' does for its deviations, would multiply every score by the same constant and
#' leave the ranking unchanged; it is not done here, so the best pattern always
#' has weight exactly 1 and a score can be read as a discounted pattern count.
#'
#' In the `"npc"` frame \eqn{|r_j(\hat\alpha) - r_j(a)|} is 0 or 1, so
#' \eqn{D_W(j)} is exactly the sum of the weights of the patterns that item
#' \eqn{j} tells apart from the estimate, and the term \eqn{a = \hat\alpha}
#' contributes 0. A pattern whose distance exceeds the minimum by 1 contributes
#' \eqn{e^{-1}}, by 2 \eqn{e^{-2}}, so the ranking is dominated by the
#' best-fitting patterns. Since at most \eqn{2^K - 1} patterns can be separated,
#' a finite score lies in \eqn{[0, 2^K - 1]}.
#'
#' \strong{Boundary cases.} With `administered = integer(0)` every distance is
#' 0, every weight is 1 and the score is the plain number of patterns the item
#' separates from `est`; an `est = NULL` is then a uniform draw from all
#' \eqn{2^K} patterns, because they all tie. Duplicates in `administered` are
#' not rejected and count the same item more than once. A one-item bank is
#' allowed, but once that item has been answered the vector is entirely `-Inf`
#' and [n01_select()] refuses to pick because no candidate is left.
#'
#' \strong{No choice and no tie-breaking.} The function scores items, it does
#' not choose one: [n01_select()] applies the candidate set, takes the largest
#' finite score and breaks ties uniformly at random. The only randomness inside
#' this call is the tie-breaking of the internal estimator when `est = NULL`.
#'
#' \strong{Cost.} The distance costs \eqn{O(|A| 2^K)}, the gap matrix
#' \eqn{O(J 2^K)} and the product \eqn{O(J 2^K)}; for `J = 300` and `K = 5`
#' this is 9600 doubles and well under a millisecond per call.
#'
#' The function validates its input and raises an error when
#' \itemize{
#'   \item `bank` is not an `n01_bank`;
#'   \item `frame = "gnpc"` is requested on a bank with `eta_w = NULL`;
#'   \item `responses` and `administered` have different lengths;
#'   \item `administered` contains `NA`, 0 or a value above `J`, or
#'     `responses` contains `NA` or a value other than 0 and 1;
#'   \item `est` is not of length `K`, or is not a row of `bank$ks`.
#' }
#'
#' @references
#' Li, J., Zheng, H., & Kang, C. (2022). Termination rules for variable-length
#' nonparametric cognitive diagnostic adaptive testing. \emph{Journal of
#' Jiangxi Normal University (Natural Science Edition)}, 46(6), 617--625.
#'
#' @seealso [n01_sel_gdwir()] for the calibrated GNPC variant and
#'   [n01_sel_hd_ndi()] for the deviation from the weighted mean;
#'   [n01_distance()] and [n01_weights()] for the two weight scales;
#'   [n01_estimate()] for `est`; [n01_select()] and [n01_index()] for the
#'   surrounding steps; [n01_methods()] for the method registry.
#' @family n01 selection
#'
#' @examples
#' set.seed(1)
#' ## ---- 1) minimal: a three-item bank and one selection step
#' Q <- rbind(c(1, 0), c(0, 1), c(1, 1))
#' bank <- n01_bank(Q)
#' bank$irp                    # 3 x 4: one column per pattern
#' s <- n01_sel_dwir(bank, responses = 1, administered = 1, est = c(1, 0))
#' round(s, 3)                 # -Inf 1.368 1.000
#' which.max(s)                # 2: the item with the largest score
#'
#' ## ---- 2) inside a run: the item is chosen by n01_select()
#' d <- n01_gen_data(Q, N = 20, model = "DINA", gs.parm = c(0.2, 0.1), seed = 2)
#' out <- n01_run(bank, d$dat, selection = "DWIR", estimator = "npc",
#'                termination = n01_stop_fixed(2), truth = d$attribute, seed = 3)
#' out$administered[[1]]       # the two items examinee 1 answered
#' range(out$test_length)      # 2 2: the length is fixed
#' round(n01_indices(out)[c("PMR", "AMR")], 3)   # 0.55 and 0.75 here
#'
#' ## ---- 3) edges: `est` is free, the frame and the bank are not
#' ## `est` only picks the reference column, so a stale one is accepted
#' s11 <- n01_sel_dwir(bank, responses = 1, administered = 2, est = c(1, 1))
#' s00 <- n01_sel_dwir(bank, responses = 1, administered = 2, est = c(0, 0))
#' round(c(s11[3], s00[3]), 3) # 1.736 1.000: item 3 moves with `est`
#' ## the answered item is excluded whatever the other scores are
#' n01_sel_dwir(bank, c(1, 1), 1:2, est = c(1, 1))[1:2]    # -Inf -Inf
#' tryCatch(n01_sel_dwir(bank, 1, 1, est = c(1, 0, 1)),    # wrong length
#'          error = function(e) conditionMessage(e))
#' tryCatch(n01_sel_dwir(bank, 1, 1, est = c(2, 2)),       # not a pattern
#'          error = function(e) conditionMessage(e))
#' tryCatch(n01_sel_dwir(bank, 1, 1, frame = "gnpc"),      # no `eta_w`
#'          error = function(e) conditionMessage(e))
#' @export
n01_sel_dwir <- function(bank, responses, administered, est = NULL,
                         frame = c("npc", "gnpc")) {
  frame <- match.arg(frame)
  ref <- .n01_ref(bank, frame)
  if (is.null(est)) {
    est <- n01_estimate(bank, responses, administered, method = frame)
  }
  est <- as.integer(est)
  if (length(est) != bank$K) {
    .cdcat_abort("`est` must be an integer vector of length K (", bank$K,
                 ").")
  }
  id <- cdcat_pattern_id(est, bank$ks)
  if (is.na(id)) .cdcat_abort("`est` is not a valid pattern.")

  d  <- n01_distance(bank, responses, administered, frame = frame)
  dw <- exp(min(d) - d)

  ## weighted sum of |r_j(alpha_hat) - r_j(a)| over a
  gap   <- abs(ref - ref[, id])
  score <- as.numeric(gap %*% dw)
  score[as.integer(administered)] <- -Inf
  score
}


#' Score every item by the generalized DWIR index
#'
#' Computes the GNPC counterpart of the distance-weighted ideal response index
#' for every item of a calibrated dichotomous nonparametric bank. Both the
#' reference values and the distance come from `bank$eta_w`, the weighted ideal
#' response that [n01_gnpc_fit()] estimates from a calibration sample and that
#' [n01_bank()] stores, and the distance is squared. The weights are the same
#' unnormalized exponential decay as in [n01_sel_dwir()], so a larger score
#' means that the item separates the plausible patterns from the current
#' estimate better. The function is the calibrated variant of that index,
#' abbreviated GDWIR, and is what [n01_index()] dispatches for the method
#' `"GDWIR"`. It needs a calibrated bank: on an uncalibrated one the call stops
#' instead of silently falling back to the 0/1 index.
#'
#' @param bank An `n01_bank` that carries the weighted ideal response: a
#'   `J x 2^K` numeric matrix `bank$eta_w` with entries in `[0, 1]`, one row per
#'   item and one column per attribute pattern in the row order of
#'   [cdcat_patterns()]. [n01_gnpc_fit()] produces it from a calibration
#'   sample; [n01_bank()] validates it, including that a row is constant across
#'   patterns that agree on the attributes the item measures. A bank whose
#'   `eta_w` is `NULL` raises "GDWIR needs `eta_w` in the bank." before
#'   anything else, so the message names the missing calibration rather than
#'   the class; the `n01_bank` check runs afterwards in the shared
#'   implementation.
#' @param responses Responses of the examinee on the answered items: a numeric
#'   or integer vector of length `length(administered)`, each entry 0 or 1 and
#'   aligned **positionally** with `administered`. They enter through the
#'   squared distance. An empty vector means that nothing has been answered and
#'   leaves every distance at 0. The vector is coerced with [as.numeric()], so
#'   `FALSE`/`TRUE` are read as 0/1; `NA`, or a value other than 0 or 1, raises
#'   an error.
#' @param administered Indices of the items the examinee has answered: an
#'   integer vector of length `length(responses)`, entries in `1..J`, in
#'   administration order. They define the distance and are set to `-Inf` in
#'   the result, so they are never candidates. `NA`, 0 or an index above `J`
#'   raises "`administered` item indices are out of range."; duplicates are not
#'   checked and would count the same item twice.
#' @param est Current attribute estimate: an integer vector of length `K` with
#'   entries 0/1, equal to one row of `bank$ks` (the order of
#'   [cdcat_patterns()]). The default `NULL` estimates it with [n01_estimate()]
#'   and `method = "gnpc"`, that is the minimum squared-distance pattern with
#'   ties broken uniformly at random. As in [n01_sel_dwir()] the value only
#'   selects the reference column and need not minimize the distance, but it
#'   must be a valid pattern: a length other than `K` raises "`est` must be an
#'   integer vector of length K", and a pattern outside the table raises
#'   "`est` is not a valid pattern.".
#'
#' @return A numeric vector of length `J`, unnamed, one score per item in bank
#'   order; larger is more attractive.
#'   \describe{
#'     \item{finite, `>= 0`}{a candidate item, a weighted sum of the gaps
#'       between its `eta_w` values and those of the estimate. The entries of
#'       `eta_w` lie in `[0, 1]`, so the score lies in \eqn{[0, 2^K - 1]}; it
#'       is a weighted distance, not a pattern count, and is comparable only
#'       within one call.}
#'     \item{`-Inf`}{an item listed in `administered`, which is not a candidate
#'       at this step.}
#'   }
#'   No item is chosen and no tie is broken here; [n01_select()] does both.
#'
#' @details
#' Write \eqn{\eta^{(w)}_j(a)} for row \eqn{j}, column \eqn{a} of
#' `bank$eta_w`, with columns in the row order of [cdcat_patterns()], and
#' \eqn{X_j} for the 0/1 response to item \eqn{j \in A}, where \eqn{A} is
#' `administered`. The squared distance of pattern \eqn{a} is
#' \deqn{d_a = \sum_{j \in A} (\eta^{(w)}_j(a) - X_j)^2}
#' which is Eq. (6) of the GNPC framework of Li et al. (2025) and the same
#' distance that [n01_estimate()] uses for `method = "gnpc"`. The
#' weights are
#' \deqn{d_w(a) = \exp(\min_b d_b - d_a)}
#' and the index is
#' \deqn{D_W(j) = \sum_{a=1}^{2^K} d_w(a)
#'   |\eta^{(w)}_j(\hat\alpha) - \eta^{(w)}_j(a)|}
#' with \eqn{\hat\alpha} the pattern of `est`. This is the definition of
#' [n01_sel_dwir()] with \eqn{\eta^{(w)}} in place of the 0/1 ideal response:
#' when `eta_w` is 0/1 the formula reduces to the NPC one. See
#' [n01_sel_dwir()] for the properties of the weights and for the boundary
#' cases that both share.
#'
#' \strong{Both terms change.} The GNPC rules are not uniform about where
#' `eta_w` enters: the binary-search rule of [n01_sel_gndbs()] keeps the 0/1
#' ideal score in its numerator and uses `eta_w` only for the distance, while
#' this index uses `eta_w` in both places. The two can therefore rank the items
#' of the same bank differently, and neither is a monotone transform of the
#' other. Because the gaps are continuous, a score is a weighted distance
#' rather than the weighted count that the NPC version produces.
#'
#' \strong{The column order is a convention.} Every function in the package
#' indexes the \eqn{2^K} columns of `eta_w` with the pattern table of
#' [cdcat_patterns()]. A permuted matrix still has entries in `[0, 1]` and is
#' accepted by [n01_bank()], but the scores it produces are meaningless, and no
#' cheap check detects the permutation. What [n01_bank()] does check is the
#' structural condition that a row be constant across patterns agreeing on the
#' attributes the item measures; use [n01_gnpc_fit()] rather than building the
#' matrix by hand.
#'
#' \strong{Boundary cases.} With nothing answered every distance is 0 and every
#' weight is 1, so the score is the plain sum of the gaps over the patterns;
#' with `est = NULL` the estimate is then a uniform draw from the tied
#' patterns. Duplicates in
#' `administered` are counted more than once. The function neither selects an
#' item nor breaks ties.
#'
#' \strong{Cost.} One call is \eqn{O(J 2^K)} time and one \eqn{J \times 2^K}
#' temporary matrix, as in [n01_sel_dwir()].
#'
#' The function validates its input and raises an error when
#' \itemize{
#'   \item `bank$eta_w` is `NULL`;
#'   \item `bank` is not an `n01_bank` (checked after the `eta_w` guard);
#'   \item `responses` and `administered` have different lengths;
#'   \item `administered` is out of range, or `responses` contains `NA` or a
#'     value other than 0 and 1;
#'   \item `est` is not of length `K`, or is not a row of `bank$ks`.
#' }
#'
#' @references
#' Li, J., Zheng, H., & Kang, C. (2022). Termination rules for variable-length
#' nonparametric cognitive diagnostic adaptive testing. \emph{Journal of
#' Jiangxi Normal University (Natural Science Edition)}, 46(6), 617--625.
#'
#' @seealso [n01_sel_dwir()] for the NPC version, its weights and its boundary
#'   cases; [n01_sel_gndbs()] for the binary-search rule, which keeps the 0/1
#'   ideal score in its numerator; [n01_gnpc_fit()] and [n01_bank()] to obtain
#'   a calibrated `eta_w`; [n01_index()] for the dispatch; [n01_select()] to
#'   turn the scores into an item.
#' @family n01 selection
#'
#' @examples
#' set.seed(1)
#' ## ---- 1) minimal: a hand-built `eta_w`, constant within each class
#' Q <- rbind(c(1, 0), c(0, 1), c(1, 1))
#' eta <- rbind(c(0.1, 0.8, 0.1, 0.8),   # A1 only
#'              c(0.1, 0.1, 0.7, 0.7),   # A2 only
#'              c(0.1, 0.3, 0.4, 0.9))   # A1 and A2: all four differ
#' bank <- n01_bank(Q, eta_w = eta)
#' s <- n01_sel_gdwir(bank, responses = 1, administered = 1, est = c(1, 1))
#' round(s, 4)                 # -Inf 0.8778 1.2019
#' which.max(s)                # 3
#'
#' ## ---- 2) inside a run: GDWIR pairs with the GNPC estimator
#' d <- n01_gen_data(Q, N = 20, model = "DINA", gs.parm = c(0.2, 0.1), seed = 2)
#' out <- n01_run(bank, d$dat, selection = "GDWIR", estimator = "gnpc",
#'                termination = n01_stop_fixed(2), truth = d$attribute, seed = 3)
#' out$frame                   # "gnpc"
#' range(out$test_length)      # 2 2
#' round(n01_indices(out)[c("PMR", "AMR")], 3)   # 0.55 and 0.75 here
#'
#' ## ---- 3) edges: the calibration and the estimate are both checked
#' tryCatch(n01_sel_gdwir(n01_bank(Q), 1, 1),      # no `eta_w`
#'          error = function(e) conditionMessage(e))
#' tryCatch(n01_sel_gdwir(bank, 1, 1, est = c(0, 1, 1)),   # wrong length
#'          error = function(e) conditionMessage(e))
#' n01_sel_gdwir(bank, c(1, 1), 1:2, est = c(1, 1))[1:2]   # -Inf -Inf
#'
#' \donttest{
#' ## ---- 4) the long route: data -> GNPC calibration -> bank -> run
#' if (requireNamespace("cdmTools", quietly = TRUE)) {
#'   Q3 <- n01_gen_Q(K = 3, J = 12, seed = 1)
#'   d3 <- n01_gen_data(Q3, N = 200, model = "DINA",
#'                      gs.parm = c(0.2, 0.1), seed = 2)
#'   cal <- n01_gnpc_fit(d3$dat, Q3)
#'   b3 <- n01_bank(Q3, eta_w = cal$eta_w)
#'   out3 <- n01_run(b3, d3$dat, selection = "GDWIR", estimator = "gnpc",
#'                   termination = n01_stop_fixed(5),
#'                   truth = d3$attribute, seed = 3)
#'   round(n01_indices(out3)[c("PMR", "AMR")], 3)   # about 0.655 and 0.847
#' }
#' }
#' @export
n01_sel_gdwir <- function(bank, responses, administered, est = NULL) {
  if (is.null(bank$eta_w)) {
    .cdcat_abort("GDWIR needs `eta_w` in the bank. Call ",
                 "`n01_bank(Q, eta_w = ...)` or `n01_gnpc_fit()` first.")
  }
  n01_sel_dwir(bank, responses, administered, est = est, frame = "gnpc")
}
