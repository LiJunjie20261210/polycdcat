# =============================================================================
#                        dynamic binary search
# -----------------------------------------------------------------------------
#   w(a)   = exp(-d_a)/sum exp(-d_b)                normalized weights
#   p_j    = sum_a irp_j(a) * w(a)                  weighted expected ideal response of the item
#
#
# GNDBS differs from NDBS only in the distance: GNDBS uses the squared eta_w distance; the numerator **is still irp**
#
# [Settled]
# 1. The numerator uses **IRP** (consistent with the 2024 implementation). The 2026 paper writes eta^(w); treated as a typo.
# 2. The distance is **squared** (uniform GNPC convention, see the n01 formula notes under docs/).
#    The author's code uses abs() for GNDBS, which this package does not -- this is a **known deviation**:
# =============================================================================


#' Compute the NDBS selection index of every item
#'
#' Scores every item of a dichotomous nonparametric bank with the NDBS
#' (dynamic binary search) rule of Li and Zheng (2024) and returns one value
#' per item, so that the caller can administer the largest. The rule searches
#' the pattern space by halves: it weights the \eqn{2^K} attribute patterns by
#' their distance from the responses given so far, and then prefers the item
#' whose weighted expected ideal response is closest to one half, because that
#' item splits the weighted pattern mass most evenly and is therefore the most
#' informative next question. Works in the NPC framework and needs no
#' calibration; [n01_sel_gndbs()] is the same rule with the GNPC distance and
#' a calibration check. Nothing is randomized and no item parameter is
#' estimated.
#'
#' @param bank An `n01_bank`, typically from [n01_bank()]. It must carry `Q`
#'   (the `J x K` 0/1 Q-matrix), `ks` (the `2^K x K` pattern table) and `irp`
#'   (the `J x 2^K` 0/1 conjunctive ideal response); the GNPC frame also reads
#'   `eta_w` (the `J x 2^K` weighted ideal response, in `[0, 1]`). Any other
#'   object raises "`bank` must be an n01_bank." before a score is computed.
#' @param responses Observed responses of the answered items: a numeric vector
#'   of length `length(administered)`, entry `i` the 0/1 score on item
#'   `administered[i]`. Only the answered items enter the distance; the items
#'   being scored are never read. A value other than 0 or 1 raises
#'   "`responses` may only contain 0 and 1.", an `NA` raises "`responses` must
#'   not contain NA.", and a length different from `length(administered)`
#'   raises "`responses` and `administered` must have the same length."
#'   `NULL` is equivalent to `numeric(0)`, that is "nothing answered".
#' @param administered Item indices already answered: an integer vector of
#'   length `length(responses)`, in the same order as `responses`, entries in
#'   `1..J`. They select the rows of the reference matrix that build the
#'   distance, and the same indices are set to `-Inf` in the result, so an
#'   answered item is never offered again. `integer(0)` or `NULL` leaves every
#'   pattern at distance 0 and therefore gives uniform weights. An `NA` or an
#'   index outside `1..J` raises "`administered` item indices are out of
#'   range."; duplicates are not rejected, but the item would then enter the
#'   distance twice.
#' @param frame Reference frame: `"npc"` (default) or `"gnpc"`, abbreviated
#'   through `match.arg()`, so `"n"` and `"g"` are accepted. The frame changes
#'   only the distance: `"npc"` sums absolute differences from the 0/1 `irp`,
#'   `"gnpc"` sums squared differences from `eta_w`; the expected ideal
#'   response that defines the score is always computed from `irp`. `"gnpc"`
#'   on a bank with `eta_w = NULL` raises an error that names the missing
#'   calibration instead of falling back to `"npc"`; any other string raises
#'   the `match.arg()` error. [n01_index()] never passes this argument: method
#'   `"NDBS"` uses the default, and `"GNDBS"` goes through [n01_sel_gndbs()].
#'
#' @return A numeric vector of length `J`, unnamed, higher is better. Every
#'   entry is one of
#'   \describe{
#'     \item{`-Inf`}{item `j` is in `administered`: it was answered and is not
#'       a candidate at this step.}
#'     \item{`0`}{the weighted expected ideal response is exactly one half, so
#'       the item splits the pattern mass perfectly; this is the best score.}
#'     \item{a value in `[-0.5, 0)`}{otherwise; the entry is `-|p_j - 0.5|`,
#'       so `-0.2` means an expected ideal response of 0.3 or 0.7.}
#'   }
#'   The vector has no class and no names. It is a ranking device, not a
#'   probability or an information measure: entries are comparable within one
#'   call only, and any change to `administered` moves all of them because the
#'   weights change. Ties are not broken here; `which.max()` takes the first
#'   maximum in item order, and [n01_select()] draws one of the tied items
#'   uniformly.
#'
#' @details
#' Write \eqn{A} for the set `administered`, \eqn{x_j} for the response on
#' item \eqn{j}, \eqn{r_j(a)} for the ideal response of item \eqn{j} under
#' pattern \eqn{a} (`bank$irp[j, a]`, 0/1) and \eqn{e_j(a)} for its calibrated
#' counterpart (`bank$eta_w[j, a]`, in `[0, 1]`). The two frames differ only in
#' the distance \eqn{d_a} of pattern \eqn{a} from the answers so far:
#' \deqn{d_a = \sum_{j \in A} |r_j(a) - x_j|}
#' in the NPC frame, and
#' \deqn{d_a = \sum_{j \in A} (e_j(a) - x_j)^2}
#' in the GNPC frame; a pattern that reproduces every answer has distance 0.
#' The weights and the index are
#' \deqn{w_a = \frac{\exp(-d_a)}{\sum_{b=1}^{2^K} \exp(-d_b)}, \qquad
#'   p_j = \sum_{a=1}^{2^K} w_a \, r_j(a), \qquad
#'   NDBS_j = -\left| p_j - \frac{1}{2} \right|}
#' with `NDBS_j = -Inf` for \eqn{j \in A}. The code evaluates
#' \eqn{\exp(\min_b d_b - d_a)} before normalizing, which leaves \eqn{w_a}
#' unchanged and keeps the largest weight at 1, so a long test cannot
#' overflow. This is the binary-search strategy of Li and Zheng (2024):
#' \eqn{p_j} is the expected ideal response of item \eqn{j} under the current
#' weights, and \eqn{|p_j - 1/2|} is smallest where the answer is hardest to
#' predict. Minimizing it is the same as maximizing the entropy of a 0/1
#' response, and an item answered correctly with probability one half halves
#' the plausible pattern mass most evenly.
#'
#' \strong{The numerator is always `irp`.} In the GNPC frame only the distance
#' changes: \eqn{p_j} still averages the 0/1 ideal response. The 2026 write-up
#' of the generalized rule prints \eqn{\eta^{(w)}} in the numerator, but the
#' implementation of Li and Zheng (2024) uses the ideal response, and this
#' package follows the implementation: the score stays a split of a 0/1
#' answer. Averaging \eqn{\eta^{(w)}} instead gives a different ranking, which
#' a reimplementation must reproduce deliberately.
#'
#' \strong{Relation to the difference index.} In the NPC frame
#' \deqn{\sum_{a=1}^{2^K} w_a |r_j(a) - p_j| = 2 p_j (1 - p_j)
#'   = \frac{1}{2} - 2 \left( p_j - \frac{1}{2} \right)^2}
#' because \eqn{r_j(a)} is 0/1, so \eqn{NDBS_j} is a strictly increasing
#' function of the weighted mean absolute deviation of this module. The two
#' rules rank the items identically and share their maxima; only the scale
#' differs, this index lying in `[-0.5, 0]` and the deviation index in
#' `[0, 0.5]`. The identity fails in the GNPC frame, where the deviation index
#' also uses \eqn{\eta^{(w)}} while this index keeps \eqn{r_j}.
#'
#' \strong{Degenerate cases.} With nothing answered every distance is 0, all
#' weights equal \eqn{2^{-K}}, and \eqn{p_j} is the proportion of patterns
#' that master item \eqn{j}: a single-attribute item then scores 0 and an item
#' that requires all \eqn{K} attributes scores \eqn{-|2^{-K} - 1/2|}. A
#' one-item bank with that item answered returns a single `-Inf`. Items not in
#' `administered` are never excluded, however poor their score: masking by a
#' candidate set or by a quota belongs to the caller.
#'
#' \strong{Cost.} One call is \eqn{O((|A| + J) \, 2^K)} floating point
#' operations, about 0.3 ms for `J = 150`, `K = 5` and ten answered items.
#' Memory is three vectors of length \eqn{2^K} and two of length `J`; the bank
#' already stores `irp`, and nothing is cached between calls.
#'
#' \strong{Errors.} The call stops when
#' \itemize{
#'   \item `bank` is not an `n01_bank`;
#'   \item `frame = "gnpc"` is requested on a bank with `eta_w = NULL`;
#'   \item `responses` and `administered` differ in length;
#'   \item `administered` contains `NA` or an index outside `1..J`;
#'   \item `responses` contains `NA` or a value other than 0 and 1.
#' }
#'
#' @references
#' Li, J., & Zheng, H. (2024). Non-parametric CD-CAT item selection strategy
#' and termination rules based on binary search algorithm.
#'
#' @seealso [n01_sel_gndbs()] for the GNPC variant; [n01_sel_hd_ndi()] for the
#'   difference index with the same NPC ranking; [n01_distance()] and
#'   [n01_weights()] for the two ingredients; [n01_index()] and [n01_select()]
#'   for the dispatch and the choice; [n01_run()] for the loop.
#' @family n01 selection
#'
#' @examples
#' set.seed(1)
#' ## ---- 1) minimal: three items, one answer, one score per item
#' Q    <- rbind(c(1, 0), c(0, 1), c(1, 1))
#' bank <- n01_bank(Q)
#' s    <- n01_sel_ndbs(bank, responses = 1, administered = 1)
#' round(s, 4)              # -Inf 0.0000 -0.1345
#' which.max(s)             # 2: item 2 is the closest to a 50/50 split
#'
#' ## ---- 2) the ingredients, and the uniform start
#' d <- n01_distance(bank, responses = 1, administered = 1)
#' d                        # 1 0 1 0: distance of each of the four patterns
#' w <- n01_weights(bank, responses = 1, administered = 1)
#' round(w, 4)              # 0.1345 0.3655 0.1345 0.3655
#' round(as.numeric(bank$irp %*% w), 4)   # 0.7311 0.5000 0.3655
#' ## with nothing answered all patterns tie, so items 1 and 2 tie at 0
#' round(n01_sel_ndbs(bank, numeric(0), integer(0)), 4)   # 0.00 0.00 -0.25
#'
#' ## ---- 3) answered items are excluded; bad input is refused
#' n01_sel_ndbs(bank, responses = c(1, 1), administered = 1:2)
#' ## -Inf -Inf -0.03444665: only the third item is left
#' tryCatch(n01_sel_ndbs(bank, responses = 1, administered = 1:2),
#'          error = function(e) conditionMessage(e))
#' tryCatch(n01_sel_ndbs(bank, responses = 1, administered = 1,
#'                       frame = "gnpc"),
#'          error = function(e) conditionMessage(e))
#' @export
n01_sel_ndbs <- function(bank, responses, administered,
                         frame = c("npc", "gnpc")) {
  frame <- match.arg(frame)
  d <- n01_distance(bank, responses, administered, frame = frame)
  u <- exp(min(d) - d)
  w <- u / sum(u)

  p_j   <- as.numeric(bank$irp %*% w)      # length J
  score <- -abs(p_j - 0.5)
  score[as.integer(administered)] <- -Inf
  score
}


#' Compute the GNDBS selection index of every item
#'
#' Scores every item with the generalized NDBS rule: the binary-search
#' selection of Li and Zheng (2024) evaluated in the GNPC framework. It
#' differs from [n01_sel_ndbs()] in one place only, namely the distance that
#' weights the \eqn{2^K} attribute patterns: the squared distance of their
#' calibrated \eqn{\eta^{(w)}} from the responses replaces the absolute
#' distance of the 0/1 ideal response. The expected ideal response whose
#' distance from one half defines the score is still computed from `irp`, so
#' the two rules share their scale and differ in the weighting of the
#' patterns. A calibrated bank is required (`bank$eta_w` non-NULL): run
#' [n01_gnpc_fit()] on a calibration sample and pass its `eta_w` to
#' [n01_bank()]. On an uncalibrated bank the function raises an error instead
#' of silently running the NPC rule.
#'
#' @param bank A calibrated `n01_bank`, that is one built by [n01_bank()] with
#'   an `eta_w` argument, typically the `eta_w` returned by [n01_gnpc_fit()].
#'   It must carry `Q`, `ks`, `irp` and the `J x 2^K` matrix `eta_w` in
#'   `[0, 1]`, whose columns follow the pattern order of [cdcat_patterns()].
#'   A bank with `eta_w = NULL` raises an error that names [n01_bank()] and
#'   [n01_gnpc_fit()] as the remedy, instead of falling back to the NPC rule.
#' @param responses Observed responses of the answered items: a numeric vector
#'   of length `length(administered)`, entry `i` the 0/1 score on item
#'   `administered[i]`, in the same order as `administered`. Only the answered
#'   items enter the distance. A value other than 0 or 1 raises
#'   "`responses` may only contain 0 and 1.", an `NA` raises "`responses` must
#'   not contain NA.", and a length different from `length(administered)`
#'   raises "`responses` and `administered` must have the same length."
#'   `NULL` is equivalent to `numeric(0)`, that is "nothing answered".
#' @param administered Item indices already answered: an integer vector of
#'   length `length(responses)`, entries in `1..J`. They select the rows of
#'   `eta_w` that build the distance, and the same indices are set to `-Inf`
#'   in the result. `integer(0)` or `NULL` gives every pattern distance 0 and
#'   therefore uniform weights, so the scores then equal those of the NPC
#'   rule. An `NA` or an index outside `1..J` raises "`administered` item
#'   indices are out of range."; duplicates are not rejected, but the item
#'   would then enter the distance twice.
#'
#' @return A numeric vector of length `J`, unnamed, higher is better. Every
#'   entry is one of
#'   \describe{
#'     \item{`-Inf`}{item `j` is in `administered`: it was answered and is not
#'       a candidate at this step.}
#'     \item{`0`}{the weighted expected ideal response is exactly one half, so
#'       the item splits the pattern mass perfectly; this is the best score.}
#'     \item{a value in `[-0.5, 0)`}{otherwise; the entry is `-|p_j - 0.5|`,
#'       so `-0.2` means an expected ideal response of 0.3 or 0.7.}
#'   }
#'   The vector has no class and no names and is comparable only within one
#'   call. The scale is the one documented in [n01_sel_ndbs()], so a GNDBS
#'   value and an NDBS value can be read side by side; they are not the same
#'   number because the weights differ. Ties are not broken here;
#'   `which.max()` takes the first maximum in item order, and [n01_select()]
#'   draws one of the tied items uniformly.
#'
#' @details
#' The rule is the one documented in [n01_sel_ndbs()], with the GNPC distance.
#' With \eqn{A} the answered items, \eqn{x_j} the response on item \eqn{j},
#' \eqn{e_j(a)} the calibrated weighted ideal response of item \eqn{j} under
#' pattern \eqn{a} and \eqn{r_j(a)} its 0/1 ideal response,
#' \deqn{d_a = \sum_{j \in A} (e_j(a) - x_j)^2, \qquad
#'   w_a = \frac{\exp(-d_a)}{\sum_{b=1}^{2^K} \exp(-d_b)}}
#' and
#' \deqn{p_j = \sum_{a=1}^{2^K} w_a \, r_j(a), \qquad
#'   GNDBS_j = -\left| p_j - \frac{1}{2} \right|}
#' with `GNDBS_j = -Inf` for \eqn{j \in A}. The item whose expected ideal
#' response is closest to one half is preferred, exactly as in the NPC rule;
#' only the weighting of the patterns differs, and the weights use the same
#' shifted exponential, so the largest weight is 1 before normalization.
#'
#' \strong{Two deliberate deviations.} First, the numerator uses \eqn{r_j},
#' not \eqn{e_j}: the 2026 write-up of the generalized rule prints
#' \eqn{\eta^{(w)}}, the implementation of Li and Zheng (2024) averages the
#' 0/1 ideal response, and this package follows the implementation. Second,
#' the distance is squared, while the author's reference code takes absolute
#' differences for this rule too; squaring is the convention of the GNPC
#' distance elsewhere in the module. Squaring makes one large mismatch count
#' for more than several small ones, so the two versions can weight the
#' patterns differently whenever `eta_w` has intermediate values. Both
#' versions still put the closest pattern at distance 0, and when `eta_w` is
#' 0/1 and equals `irp`, the rule reproduces [n01_sel_ndbs()] exactly.
#'
#' \strong{Degenerate cases.} With nothing answered all weights are uniform,
#' so \eqn{p_j} is again the proportion of patterns that master item \eqn{j};
#' the calibrated distances do not enter and the scores equal those of the NPC
#' rule. Items in `administered` are set to `-Inf` and every other item stays
#' a candidate. Because the calibration check runs first, an object that is
#' not an `n01_bank` but has no `eta_w` element reports the missing
#' calibration rather than the wrong class.
#'
#' \strong{Cost.} One call is \eqn{O((|A| + J) \, 2^K)} floating point
#' operations, the same order as the NPC rule and about 0.3 ms for
#' `J = 150`, `K = 5` and ten answered items. No random number is drawn and
#' nothing is cached between calls.
#'
#' \strong{Errors.} The call stops when
#' \itemize{
#'   \item `bank$eta_w` is `NULL`, i.e. the bank is not calibrated;
#'   \item `responses` and `administered` differ in length;
#'   \item `administered` contains `NA` or an index outside `1..J`;
#'   \item `responses` contains `NA` or a value other than 0 and 1.
#' }
#'
#' @references
#' Li, J., & Zheng, H. (2024). Non-parametric CD-CAT item selection strategy
#' and termination rules based on binary search algorithm.
#'
#' @seealso [n01_sel_ndbs()] for the rule and the common formula;
#'   [n01_distance()] for the squared GNPC distance; [n01_gnpc_fit()] to
#'   calibrate a bank; [n01_index()] and [n01_run()] for the method named
#'   `"GNDBS"`.
#' @family n01 selection
#'
#' @examples
#' set.seed(1)
#' ## ---- 1) minimal: a calibrated bank, one answer, one score per item
#' Q    <- rbind(c(1, 0), c(0, 1), c(1, 1))
#' eta  <- rbind(c(0.1, 0.8, 0.1, 0.8),   # item 1 measures A1 only
#'               c(0.1, 0.1, 0.7, 0.7),   # item 2 measures A2 only
#'               c(0.1, 0.3, 0.4, 0.9))   # item 3 measures A1 and A2
#' bank <- n01_bank(Q, eta_w = eta)
#' s    <- n01_sel_gndbs(bank, responses = 1, administered = 1)
#' round(s, 4)              # -Inf 0.0000 -0.1582
#' which.max(s)             # 2: the most even split under these weights
#'
#' ## ---- 2) the two frames share the scale but not the weights
#' round(n01_sel_ndbs(bank, responses = 1, administered = 1), 4)
#' ## -Inf 0.0000 -0.1345: item 3 moves when the distance changes
#' round(n01_distance(bank, 1, 1, frame = "gnpc"), 2)   # 0.81 0.04 0.81 0.04
#'
#' ## ---- 3) the numerator stays `irp`, so the manual score matches
#' w <- n01_weights(bank, responses = 1, administered = 1, frame = "gnpc")
#' round(w, 4)              # 0.1582 0.3418 0.1582 0.3418
#' p <- as.numeric(bank$irp %*% w)                     # not eta_w %*% w
#' round(p, 4)              # 0.6835 0.5000 0.3418
#' round(-abs(p - 0.5), 4)  # -0.1835 0.0000 -0.1582
#'
#' ## ---- 4) an uncalibrated bank is refused, not silently downgraded
#' plain <- n01_bank(Q)
#' tryCatch(n01_sel_gndbs(plain, responses = 1, administered = 1),
#'          error = function(e) conditionMessage(e))
#' @export
n01_sel_gndbs <- function(bank, responses, administered) {
  if (is.null(bank$eta_w)) {
    .cdcat_abort("GNDBS needs `eta_w` in the bank. Call ",
                 "`n01_bank(Q, eta_w = ...)` or `n01_gnpc_fit()` first.")
  }
  n01_sel_ndbs(bank, responses, administered, frame = "gnpc")
}
