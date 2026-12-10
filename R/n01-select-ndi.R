# =============================================================================
#                       nonparametric difference index
# -----------------------------------------------------------------------------
#
#   d(a_c)   = distance on the answered items (NPC Hamming / GNPC squared)
#   w(a_c)   = exp(-d(a_c))/sum exp(-d(a))
#   eta_bar_j = sum_c w(a_c) * r_j(a_c)             expected ideal response of the item
#
#
# [Relation to NDBS] under the 0/1 irp
#   sum_c w(a_c) |r_j(a_c) - eta_bar_j| = 2 * eta_bar_j (1 - eta_bar_j)
# and 2p(1-p) = 0.5 - 2(p-0.5)^2, so **HD_NDI and NDBS give exactly the same ranking**:
# their "optimal item set" is necessarily the same, only the score scale differs
# (NDBS = |p-0.5|, HD_NDI = 2p(1-p)).
# Note: on tied optima the two draw one item each at random with different random-number streams, so **the items actually chosen may differ**,
# hence the PCCR differs slightly -- this is not a method difference but tie handling.
# =============================================================================


#' Compute the HD_NDI item selection index
#'
#' Scores every item of a dichotomous nonparametric bank with the HD_NDI index
#' of Li et al. (2026) and returns one value per item, larger being more
#' attractive, so the caller administers the maximum. The index is the weighted
#' mean absolute deviation of an item's *ideal* response from its own weighted
#' mean, the weights being derived from the pattern distances on the items
#' answered so far. Works in the nonparametric CD-CAT framework for 0/1
#' scoring: `frame = "npc"` (default) reads the conjunctive ideal response
#' `bank$irp` implied by the Q-matrix and needs no calibration, while
#' `frame = "gnpc"` reads the calibrated `bank$eta_w` instead. The function only
#' scores: it does not pick the item, does not break ties and consumes no random
#' numbers, so [n01_select()] can draw uniformly among the maxima and
#' [n01_run()] can call both at every step. Not to be confused with
#' [n01_sel_ndbs()], which ranks items by their distance from 0.5; in the
#' `"npc"` frame the two indices rank items identically.
#'
#' @param bank A `n01_bank`, typically from [n01_bank()]. It must carry the
#'   `J x 2^K` matrix of the frame it is scored with: `bank$irp` for
#'   `frame = "npc"`, `bank$eta_w` for `frame = "gnpc"`, with one row per item
#'   and columns in the row order of [cdcat_patterns()]. Any other object raises
#'   an error before any arithmetic happens.
#' @param responses Observed responses of the answered items: a numeric or
#'   integer vector of length `length(administered)`, in the same order as
#'   `administered`, each entry 0 or 1. It enters the distance only, never the
#'   index formula directly. `numeric(0)` (the opening state, nothing answered)
#'   is allowed and makes every pattern tie, so the weights become uniform. An
#'   `NA`, or a value other than 0 and 1, raises an error.
#' @param administered Item indices already answered by this examinee: an
#'   integer vector of length `length(responses)`, in the same order as
#'   `responses`, entries in `1..bank$J`. Those items receive `-Inf`, so they are
#'   never reported as attractive; `integer(0)` means nothing has been answered
#'   yet. `NA`, an index below 1 or above `J`, or a length different from
#'   `responses` raises an error.
#' @param frame A character scalar selecting which ideal response defines both
#'   the distance and the deviation: `"npc"` (default) uses the 0/1 conjunctive
#'   ideal response `bank$irp` and needs no calibration; `"gnpc"` uses the
#'   continuous `bank$eta_w` and needs a calibrated bank. Matched with
#'   [match.arg()], so an unambiguous abbreviation such as `"g"` is accepted and
#'   any other value raises an error. Requesting `"gnpc"` on a bank with
#'   `eta_w = NULL` raises an error instead of falling back to `"npc"`;
#'   [n01_sel_ghd_ndi()] is the entry point whose message names the method.
#'
#' @return A numeric vector of length `bank$J`, unnamed, one entry per item, in
#'   item order, higher being better:
#'   \describe{
#'     \item{finite value}{the item is still a candidate. In the `"npc"` frame the
#'       value equals \eqn{2 \bar{r}_j (1 - \bar{r}_j)} for \eqn{\bar{r}_j} the
#'       weighted ideal response of the item, hence it lies in `[0, 0.5]`; in the
#'       `"gnpc"` frame it is a true mean absolute deviation, also in `[0, 0.5]`.
#'       The largest finite value is the score of the item that would be
#'       administered next.}
#'     \item{`-Inf`}{the item is listed in `administered`, i.e. already answered,
#'       and is not a candidate at this step. The result is entirely `-Inf` once
#'       every item has been answered.}
#'   }
#'   Values are not probabilities and are comparable only within one call,
#'   because the weights depend on the answers so far.
#'
#' @details
#' Write \eqn{r_j(\alpha_c)} for the ideal response of item \eqn{j} under
#' pattern \eqn{\alpha_c}, \eqn{c = 1, \ldots, 2^K}: row \eqn{j} of `bank$irp`
#' in the `"npc"` frame and of `bank$eta_w` in the `"gnpc"` frame, with columns
#' in the row order of [cdcat_patterns()]. Let \eqn{A} be the set of answered
#' items and \eqn{X_i} the observed 0/1 response of item \eqn{i}. The distance of
#' pattern \eqn{c} is the Hamming distance
#' \deqn{d_c = \sum_{i \in A} \left| r_i(\alpha_c) - X_i \right|}
#' in the `"npc"` frame and the squared distance of Li et al. (2026, Eq. 6)
#' \deqn{d_c = \sum_{i \in A} \left( r_i(\alpha_c) - X_i \right)^2}
#' in the `"gnpc"` frame. Both are turned into the normalized weights of
#' Li et al. (2022),
#' \deqn{w_c = \frac{\exp(-d_c)}{\sum_{b=1}^{2^K} \exp(-d_b)}}
#' and the index of item \eqn{j} is
#' \deqn{v_j = \sum_{c=1}^{2^K} w_c \left| r_j(\alpha_c) - \bar{r}_j \right|,
#'   \qquad \bar{r}_j = \sum_{c=1}^{2^K} w_c \, r_j(\alpha_c)}
#' where \eqn{\bar{r}_j} is the weighted ideal response of the item. This is the
#' HD_NDI rule of Li et al. (2026); [n01_sel_ghd_ndi()] is the same formula with
#' the calibrated weighted ideal response throughout.
#'
#' \strong{Why `"npc"` ranks like NDBS.} `irp` is 0/1, so each term equals
#' \eqn{\bar{r}_j (1 - \bar{r}_j)} twice over and
#' \deqn{v_j = 2 \bar{r}_j (1 - \bar{r}_j) = 0.5 - 2 (\bar{r}_j - 0.5)^2}
#' which is strictly decreasing in \eqn{|\bar{r}_j - 0.5|}, the quantity
#' [n01_sel_ndbs()] minimizes. The optimal item sets therefore coincide and only
#' the scale differs. Ties are also the same in both, but [n01_run()] draws at
#' different points of the random stream for the two methods, so the items
#' actually administered, and hence the reported accuracy, can differ slightly.
#'
#' \strong{Weights.} The stable form `exp(min(d) - d)` is used; after
#' normalization it equals the definition above but cannot underflow when the
#' distances are large. With nothing answered every \eqn{d_c} is 0, so the
#' weights are uniform and the index is the dispersion of the item's ideal
#' response over the \eqn{2^K} patterns. That is a legitimate opening state.
#'
#' \strong{Ties and boundaries.} Equal scores stay equal here; [n01_select()]
#' breaks the tie uniformly at random, and when every candidate is `-Inf` it
#' draws a random candidate so the test can continue. `J = 1`, `K = 1` and
#' `responses = numeric(0)` are all valid. The method belongs to the NPC
#' framework, so [n01_run()] refuses to pair it with `estimator = "gnpc"`.
#'
#' \strong{Cost.} Two \eqn{J \times 2^K} matrix products, i.e.
#' \eqn{O(J 2^K)} floating point operations: about 0.3 ms for `J = 300` and
#' `K = 5`, far below the cost of re-estimating the pattern. Memory is two
#' `J`-vectors plus the distance vector of length \eqn{2^K}.
#'
#' The function validates its input and raises an error when
#' \itemize{
#'   \item `bank` is not an `n01_bank`;
#'   \item `frame = "gnpc"` is requested on a bank with `eta_w = NULL`;
#'   \item `responses` and `administered` differ in length;
#'   \item a response is `NA` or outside 0 and 1;
#'   \item an entry of `administered` is `NA` or outside `1..J`.
#' }
#'
#' @references
#' Li, J., Zheng, H., & Kang, C. (2022). Termination rules for variable-length
#' nonparametric cognitive diagnostic adaptive testing. \emph{Journal of
#' Jiangxi Normal University (Natural Science Edition)}, 46(6), 617--625.
#'
#' @seealso [n01_sel_ghd_ndi()] for the generalized variant; [n01_sel_ndbs()]
#'   for the index it ranks identically to in the NPC frame; [n01_distance()]
#'   and [n01_weights()] for the quantities it computes; [n01_index()] and
#'   [n01_select()] for the method dispatch and the tie-breaking draw;
#'   [n01_bank()] for the object it reads.
#' @family n01 selection
#'
#' @examples
#' ## ---- 1) minimal: three items, two attributes, one answer
#' set.seed(1)                      # the index itself is deterministic
#' Q    <- rbind(c(1, 0), c(0, 1), c(1, 1))
#' bank <- n01_bank(Q)
#' s <- n01_sel_hd_ndi(bank, responses = 1, administered = 1)
#' round(s, 4)      # -Inf 0.5000 0.4638: item 1 is done, item 2 is best
#' which.max(s)     # 2: the item the rule would administer
#'
#' ## ---- 2) the weights inside, and the 2p(1-p) identity of the npc frame
#' dd <- n01_distance(bank, responses = 1, administered = 1)
#' w  <- exp(min(dd) - dd); w <- w / sum(w)      # the normalized weights
#' p  <- as.numeric(bank$irp %*% w)             # weighted ideal response
#' round(2 * p * (1 - p), 4)                    # equals s where finite
#'
#' ## ---- 3) edge cases: uniform weights, refusals, wrong lengths
#' round(n01_sel_hd_ndi(bank, numeric(0), integer(0)), 4)   # 0.500 0.500 0.375
#' tryCatch(n01_sel_hd_ndi(bank, c(1, 0), 1),
#'          error = function(e) conditionMessage(e))
#' tryCatch(n01_sel_hd_ndi(bank, 1, 1, frame = "gnpc"),
#'          error = function(e) conditionMessage(e))
#'
#' \donttest{
#' ## ---- 4) a whole CAT condition that uses this rule at every step
#' gen <- n01_gen_data(Q, N = 200, model = "DINA", gs.parm = c(0.15, 0.10),
#'                     seed = 12)
#' out <- n01_run(bank, gen$dat, selection = "HD_NDI",
#'                termination = n01_stop_fixed(3),
#'                truth = gen$attribute, seed = 3)
#' round(n01_indices(out)[c("PMR", "AMR")], 3)   # 0.765 0.860 with this seed
#' }
#' @export
n01_sel_hd_ndi <- function(bank, responses, administered,
                           frame = c("npc", "gnpc")) {
  frame <- match.arg(frame)
  ref <- .n01_ref(bank, frame)
  d <- n01_distance(bank, responses, administered, frame = frame)
  u <- exp(min(d) - d)
  w <- u / sum(u)

  p_j <- as.numeric(ref %*% w)                     # eta_bar_j: expected ideal response
  gap <- abs(sweep(ref, 1L, p_j))                  # |r_j(a) - eta_bar_j|
  v_j <- as.numeric(gap %*% w)                     # weighted mean absolute deviation
  v_j[as.integer(administered)] <- -Inf
  v_j
}


#' Compute the GHD_NDI item selection index
#'
#' Scores every item of a calibrated dichotomous nonparametric bank with the
#' generalized HD_NDI index of Li et al. (2026) and returns one value per item,
#' larger being more attractive. It is [n01_sel_hd_ndi()] evaluated entirely in
#' the GNPC framework: both the pattern distance and the deviation use the
#' calibrated weighted ideal response `bank$eta_w` instead of the 0/1
#' `bank$irp`, so the score is a genuine mean absolute deviation and no longer
#' collapses to the closed form of the NPC frame. The bank must therefore carry
#' `eta_w`, obtained from [n01_gnpc_fit()] or an equivalent calibration and
#' passed to [n01_bank()]; on a bank with `eta_w = NULL` the function raises an
#' error that names the method instead of silently falling back to the NPC
#' frame. It only scores: it does not pick the item, does not break ties and
#' consumes no random numbers. Unlike [n01_sel_gndbs()], which swaps only the
#' distance and keeps `irp` in the numerator, this function swaps both.
#'
#' @param bank A `n01_bank` whose `eta_w` has been filled in, typically
#'   `n01_bank(Q, eta_w = ...)` or a bank rebuilt from [n01_gnpc_fit()]. Its
#'   `bank$eta_w` must be a `J x 2^K` numeric matrix in `[0, 1]`, one row per
#'   item and columns in the row order of [cdcat_patterns()], and it must be
#'   constant within each collapsed class of an item, which is the consistency
#'   condition [n01_bank()] enforces. A bank without `eta_w` raises an error;
#'   the class is not checked before `eta_w` is read, so pass a real
#'   `n01_bank` rather than a look-alike list.
#' @param responses Observed responses of the answered items: a numeric or
#'   integer vector of length `length(administered)`, in the same order as
#'   `administered`, each entry 0 or 1. The observed value, not the ideal one,
#'   is compared with `eta_w` in the squared distance; the entry never enters
#'   the index formula directly. `numeric(0)` (nothing answered) is allowed and
#'   makes every pattern tie, so the weights become uniform. An `NA`, or a value
#'   other than 0 and 1, raises an error.
#' @param administered Item indices already answered by this examinee: an
#'   integer vector of length `length(responses)`, in the same order as
#'   `responses`, entries in `1..bank$J`. Those items receive `-Inf`, so they are
#'   never reported as attractive; `integer(0)` means nothing has been answered
#'   yet. `NA`, an index below 1 or above `J`, or a length different from
#'   `responses` raises an error.
#'
#' @return A numeric vector of length `bank$J`, unnamed, one entry per item, in
#'   item order, higher being better:
#'   \describe{
#'     \item{finite value}{the item is still a candidate; the value is the
#'       weighted mean absolute deviation of its `eta_w` row from that row's
#'       weighted mean, hence in `[0, 0.5]`. Because `eta_w` is continuous it is
#'       not restricted to the values the `2 p (1 - p)` form can take, and it
#'       generally differs from the NPC score of the same item. The largest
#'       finite value is the score of the item that would be administered next.}
#'     \item{`-Inf`}{the item is listed in `administered`, i.e. already answered,
#'       and is not a candidate at this step. The result is entirely `-Inf` once
#'       every item has been answered.}
#'   }
#'   Values are not probabilities and are comparable only within one call,
#'   because the weights depend on the answers so far.
#'
#' @details
#' The symbols are those of [n01_sel_hd_ndi()], with one substitution: the
#' reference value \eqn{r_j(\alpha_c)} is now the weighted ideal response
#' \eqn{\eta^{(w)}_j(\alpha_c)}, row \eqn{j} of `bank$eta_w`, a continuous
#' number in `[0, 1]` rather than a 0/1 indicator. Consequently *both* halves of
#' the formula change: the distance becomes the squared one of
#' Li et al. (2026, Eq. 6),
#' \deqn{d_c = \sum_{i \in A} \left( \eta^{(w)}_i(\alpha_c) - X_i \right)^2}
#' and the deviation is taken around the weighted mean of \eqn{\eta^{(w)}},
#' \deqn{\bar{\eta}_j = \sum_{c=1}^{2^K} w_c \, \eta^{(w)}_j(\alpha_c), \qquad
#'   v_j = \sum_{c=1}^{2^K} w_c \left| \eta^{(w)}_j(\alpha_c)
#'   - \bar{\eta}_j \right|}
#' with the weights \eqn{w_c = \exp(-d_c) / \sum_b \exp(-d_b)} of
#' Li et al. (2022). This is the GHD_NDI rule of Li et al. (2026).
#'
#' \strong{No closed form.} In the NPC frame the 0/1 nature of `irp` collapses
#' the deviation to \eqn{2 \bar{r}_j (1 - \bar{r}_j)}; here \eqn{\eta^{(w)}} is
#' continuous, so the index has to be summed explicitly and no monotone
#' relation to the NPC score or to the GNDBS score survives. Two consequences
#' are worth knowing: GHD_NDI and GNDBS can rank items differently on the same
#' bank, and the NPC and GNPC scores of one item are not on a common scale, so
#' do not compare them across frames.
#'
#' \strong{Consistency of `eta_w`.} Step \eqn{h} of an item depends only on the
#' attributes measured by steps \eqn{1..h}, so patterns that agree on those
#' attributes are indistinguishable there and `eta_w` must be constant within
#' the resulting collapsed class. [n01_bank()] enforces that condition when the
#' bank is built; a hand-made `eta_w` that violates it is rejected before this
#' function is ever reached, which is what makes the index interpretable.
#'
#' \strong{Framework coupling.} `"GHD_NDI"` belongs to the GNPC framework, so
#' [n01_run()] pairs it only with `estimator = "gnpc"` and refuses the default
#' NPC estimator; [n01_sel_hd_ndi()] is the NPC counterpart and has the mirror
#' constraint. Ties are left to the caller: [n01_select()] draws uniformly among
#' the maxima.
#'
#' \strong{Cost.} Two \eqn{J \times 2^K} matrix products, i.e.
#' \eqn{O(J 2^K)} floating point operations, the same order as the NPC version:
#' about 0.4 ms for `J = 300` and `K = 5`. Memory is one `J`-vector, one
#' `J`-vector for the means, and the distance vector of length \eqn{2^K}.
#'
#' The function validates its input and raises an error when
#' \itemize{
#'   \item `bank$eta_w` is `NULL` (the check runs first, so a look-alike list
#'     that has no `eta_w` component is reported the same way);
#'   \item `responses` and `administered` differ in length;
#'   \item a response is `NA` or outside 0 and 1;
#'   \item an entry of `administered` is `NA` or outside `1..J`.
#' }
#'
#' @references
#' Li, J., Zheng, H., & Kang, C. (2022). Termination rules for variable-length
#' nonparametric cognitive diagnostic adaptive testing. \emph{Journal of
#' Jiangxi Normal University (Natural Science Edition)}, 46(6), 617--625.
#'
#' @seealso [n01_sel_hd_ndi()] for the NPC frame and the full notation;
#'   [n01_sel_gndbs()] for the generalized rule that keeps `irp` in the
#'   numerator; [n01_gnpc_fit()] and [n01_bank()] to obtain and install
#'   `eta_w`; [n01_index()] and [n01_select()] for the dispatch layer.
#' @family n01 selection
#'
#' @examples
#' ## ---- 1) minimal: a hand-built eta_w for three items, two attributes
#' set.seed(1)                      # the index itself is deterministic
#' Q   <- rbind(c(1, 0), c(0, 1), c(1, 1))
#' eta <- rbind(c(0.1, 0.8, 0.1, 0.8),   # measures A1 only
#'              c(0.1, 0.1, 0.7, 0.7),   # measures A2 only
#'              c(0.1, 0.3, 0.4, 0.9))   # measures A1 and A2
#' bank <- n01_bank(Q, eta_w = eta)
#' s <- n01_sel_ghd_ndi(bank, responses = 1, administered = 1)
#' round(s, 4)      # -Inf 0.3000 0.2808: item 2 is best
#' which.max(s)     # 2
#'
#' ## ---- 2) the deviation is taken around the weighted mean of eta_w
#' dg <- n01_distance(bank, responses = 1, administered = 1, frame = "gnpc")
#' wg <- exp(min(dg) - dg); wg <- wg / sum(wg)   # squared distances
#' p  <- as.numeric(eta %*% wg)                  # weighted mean per item
#' gap <- abs(sweep(eta, 1L, p))                 # |eta_j(c) - p_j|
#' round(rowSums(gap * rep(wg, each = 3)), 4)     # item 1 is masked to -Inf
#'
#' ## ---- 3) it is not the NPC score, and an uncalibrated bank is refused
#' round(n01_sel_hd_ndi(bank, responses = 1, administered = 1), 4)  # 0.4638
#' plain <- n01_bank(Q)
#' tryCatch(n01_sel_ghd_ndi(plain, 1, 1), error = function(e) conditionMessage(e))
#' tryCatch(n01_sel_ghd_ndi(bank, 1, 1:2), error = function(e) conditionMessage(e))
#'
#' \donttest{
#' ## ---- 4) a CAT condition: the gnpc framework needs estimator = "gnpc"
#' gen <- n01_gen_data(Q, N = 200, model = "DINA", gs.parm = c(0.15, 0.10),
#'                     seed = 12)
#' out <- n01_run(bank, gen$dat, selection = "GHD_NDI", estimator = "gnpc",
#'                termination = n01_stop_fixed(3),
#'                truth = gen$attribute, seed = 3)
#' round(n01_indices(out)[c("PMR", "AMR")], 3)   # 0.755 0.848 with this seed
#' }
#' @export
n01_sel_ghd_ndi <- function(bank, responses, administered) {
  if (is.null(bank$eta_w)) {
    .cdcat_abort("GHD_NDI needs `eta_w` in the bank. Call ",
                 "`n01_bank(Q, eta_w = ...)` or `n01_gnpc_fit()` first.")
  }
  n01_sel_hd_ndi(bank, responses, administered, frame = "gnpc")
}
