# =============================================================================
#                     distance, weights and attribute estimation
# -----------------------------------------------------------------------------
# The two frameworks differ only in the distance: 0/1 irp (NPC) or continuous eta_w (GNPC).
#
#   NPC : d_a = sum_{j in administered} | irp_j(a) - X_j |
#
# Weights w_a = exp(-d_a)/sum exp(-d_b), shared by termination, NDBS/GNDBS and HD_NDI.
#
# =============================================================================


#' Pick the reference matrix of a nonparametric bank
#'
#' Internal helper shared by the distance, weight and estimation functions of
#' this file. Returns the `J x 2^K` matrix that the requested framework scores
#' with: `bank$eta_w` for the GNPC framework, `bank$irp` otherwise. It validates
#' both the class of `bank` and the availability of `eta_w`, so callers can read
#' the result without a further check.
#'
#' @param bank An `n01_bank`, the only accepted class.
#' @param frame `"npc"` (default) or `"gnpc"`, matched with [match.arg()].
#' @return A `J x 2^K` numeric matrix: `bank$eta_w`, continuous in `[0, 1]`, or
#'   `bank$irp`, integer-valued 0/1.
#' @noRd
.n01_ref <- function(bank, frame) {
  if (!inherits(bank, "n01_bank")) {
    .cdcat_abort("`bank` must be an n01_bank.")
  }
  frame <- match.arg(frame, c("npc", "gnpc"))
  if (frame == "gnpc") {
    if (is.null(bank$eta_w)) {
      .cdcat_abort("This bank has no `eta_w`, so the GNPC framework cannot be ",
                   "used; build it with `n01_bank(Q, eta_w = ...)` or ",
                   "`n01_gnpc_fit()`.")
    }
    return(bank$eta_w)
  }
  bank$irp
}


#' Compute the pattern distance on the answered items
#'
#' Returns one distance per attribute pattern on the items an examinee has
#' already answered: the Hamming distance under the nonparametric
#' classification (NPC) framework, or a sum of squared gaps under its
#' generalized version (GNPC). A small distance means the pattern reproduces
#' the observed responses well, so the vector is the common input of
#' [n01_estimate()], which minimizes it, and of [n01_weights()], which
#' exponentiates it. The two frameworks differ only in the reference matrix:
#' NPC reads the 0/1 ideal response `bank$irp`, which follows from the
#' Q-matrix alone and needs no calibration, while GNPC reads the continuous
#' `bank$eta_w`, which exists only after a calibration sample has been
#' processed. The function is deterministic, consumes no random numbers, has no
#' side effects and costs \eqn{O(m 2^K)} for \eqn{m} answered items.
#'
#' @param bank An `n01_bank`, typically from [n01_bank()]. `frame = "npc"`
#'   reads `bank$irp`, the `J x 2^K` 0/1 conjunctive ideal response, so every
#'   bank is usable; `frame = "gnpc"` reads `bank$eta_w`, a `J x 2^K` numeric
#'   matrix in `[0, 1]` whose columns follow the pattern table `bank$ks` (see
#'   [cdcat_patterns()]). Any other object raises "`bank` must be an
#'   n01_bank."; a bank with `eta_w = NULL` is accepted until the GNPC frame is
#'   requested.
#' @param responses Observed responses on the answered items: a numeric vector
#'   of length `length(administered)`, aligned position by position with
#'   `administered` (entry `i` belongs to item `administered[i]`, not to item
#'   `i`), each entry 0 or 1. The values are compared with the reference matrix
#'   row by row, so `responses` is not a pattern and its length is unrelated to
#'   `bank$K`. `numeric(0)` is allowed when nothing has been answered. A length
#'   that differs from `administered` raises "`responses` and `administered`
#'   must have the same length."; `NA` raises "`responses` must not contain
#'   NA."; any value other than 0 or 1, including 2 and 0.5, raises
#'   "`responses` may only contain 0 and 1.".
#' @param administered Indices of the items already answered: an integer vector
#'   of length `length(responses)` with entries in `1..J`, in the same order as
#'   `responses`. It selects the rows of the reference matrix that enter the
#'   sum, so only these items count and the order is otherwise free.
#'   `integer(0)` means "no item answered yet" and is a valid cold start. `NA`,
#'   0, a negative index or an index above `bank$J` raises "`administered` item
#'   indices are out of range."; a repeated index is not detected, so that item
#'   counts twice.
#' @param frame Which reference matrix defines the distance, matched with
#'   [match.arg()]: `"npc"` (default) uses `bank$irp` and sums absolute gaps,
#'   `"gnpc"` uses `bank$eta_w` and sums squared gaps. Unique prefixes are
#'   accepted and the comparison is case-sensitive. Requesting `"gnpc"` on a
#'   bank with `eta_w = NULL` raises "This bank has no `eta_w`, so the GNPC
#'   framework cannot be used; ..." instead of silently falling back to
#'   `"npc"`, because the two answer different questions.
#'
#' @return A numeric vector of length \eqn{2^K}, unnamed, one entry per row of
#'   the pattern table `bank$ks` in that row order (`00`, `10`, `01`, `11` for
#'   \eqn{K = 2}):
#'   \describe{
#'     \item{`frame = "npc"`}{an integer-valued distance in `[0, m]` with
#'       `m = length(administered)`; it equals the number of answered items
#'       whose ideal response differs from the observed one, so 0 means the
#'       pattern reproduces every response exactly.}
#'     \item{`frame = "gnpc"`}{a distance in `[0, m]` accumulated from `m`
#'       squared gaps, each in `[0, 1]`; it is continuous, so two patterns
#'       rarely tie.}
#'     \item{all zeros}{when `administered` is `integer(0)`, i.e. when every
#'       pattern is equally consistent with no data.}
#'   }
#'   Equal entries mean equally plausible patterns; the function does not break
#'   ties, which is left to the caller. Names are dropped even when `bank$eta_w`
#'   carries column names, so a downstream lookup by name cannot pick up a
#'   stale label.
#'
#' @details
#' Write \eqn{A} for `administered`, \eqn{x_j} for the response to item \eqn{j},
#' \eqn{\alpha_a} for row \eqn{a} of the pattern table and \eqn{r_j(\alpha_a)}
#' for the reference value of item \eqn{j} under the chosen frame. The NPC
#' branch is the Hamming distance
#' \deqn{d_a = \sum_{j \in A} \left| I_j(\alpha_a) - x_j \right|,}
#' where \eqn{I_j(\alpha_a)} is the conjunctive ideal response
#' `bank$irp[j, a]`: 1 when \eqn{\alpha_a} masters every attribute that item
#' \eqn{j} measures and 0 otherwise. The GNPC branch of the generalized
#' framework (Chiu and Chang, 2021) replaces the 0/1 ideal response with the
#' weighted one and squares,
#' \deqn{d_a = \sum_{j \in A} \left( \eta^{(w)}_j(\alpha_a) - x_j \right)^2,}
#' which is Eq. (6) of that framework.
#'
#' Squaring is not cosmetic. Every gap lies in `[0, 1]`, so its square is at
#' most its absolute value: on one and the same reference matrix the squared sum
#' is smaller than the absolute sum, and the relative difference between a large
#' gap and a small one is widened (0.9 against 0.1 becomes 0.81 against 0.01).
#' A continuous reference therefore concentrates the discrimination on the items
#' where a pattern is clearly wrong. The reference code of the framework keeps
#' `abs()` in its distance helper; this package follows Eq. (6) and squares, so
#' GNPC numbers differ from that code although the ranking of patterns is
#' usually close.
#'
#' Both branches are sums of one term per answered item, so the distance is
#' additive: its value on items `1:2` equals its value on item 1 plus the
#' contribution of item 2 alone. Callers can therefore accumulate a distance
#' over a test instead of recomputing it; this package recomputes it from the
#' response history at every step because \eqn{m} is small. Nothing else about a
#' pattern enters the terms, so an attribute that no answered item measures
#' influences the result only through the reference matrix.
#'
#' \strong{Boundaries.} With no answered item the sum is empty and every pattern
#' is at distance 0, which makes the derived weights uniform and the derived
#' estimate random; that is a legitimate cold start, not an error. With
#' \eqn{m = 1} an NPC distance is 0 or 1. A repeated index in `administered` is
#' counted once per occurrence. `frame = "npc"` never looks at `eta_w`, so an
#' uncalibrated and a calibrated bank give identical NPC distances; a `"gnpc"`
#' distance is 0 only when \eqn{\eta^{(w)}_j(\alpha_a) = x_j} on every answered
#' item.
#'
#' The function validates its input and raises an error when
#' \itemize{
#'   \item `bank` is not an `n01_bank`;
#'   \item `frame = "gnpc"` is requested on a bank with `eta_w = NULL`;
#'   \item `responses` and `administered` differ in length;
#'   \item `responses` contains `NA` or a value other than 0 and 1;
#'   \item `administered` contains `NA` or an index outside `1..J`.
#' }
#'
#' \strong{Cost.} One slice of `m` rows by \eqn{2^K} columns and one
#' `colSums()`: microseconds at the \eqn{K \le 6} used in practice, with no
#' allocation beyond that slice. The function is called once per estimate and
#' once per selection step, both of which are dominated by other work.
#'
#' @references
#' Li, J., Zheng, H., & Kang, C. (2022). Termination rules for variable-length
#' nonparametric cognitive diagnostic adaptive testing.
#' \emph{Journal of Jiangxi Normal University (Natural Science Edition)},
#' 46(6), 617--625.
#'
#' @seealso [n01_weights()], which turns the vector into pattern weights;
#'   [n01_estimate()], which turns it into a mastery pattern; [n01_bank()] for
#'   the two reference matrices; [n01_index()] and [n01_run()] for the adaptive
#'   loop that consumes a distance at every step.
#' @family n01 estimation
#'
#' @examples
#' ## ---- 1) minimal: one answered item, K = 2, NPC framework
#' Q    <- rbind(c(1, 0), c(0, 1), c(1, 1))
#' bank <- n01_bank(Q)
#' bank$irp                # 3 x 4: one row per item, one column per pattern
#' set.seed(1)             # nothing here draws random numbers; kept for the run
#' d <- n01_distance(bank, responses = 1, administered = 1)
#' d                       # 1 0 1 0: only A1-mastering patterns are at 0
#' setNames(d, apply(bank$ks, 1, paste0, collapse = ""))
#' ##   00 10 01 11
#' ##    1  0  1  0
#'
#' ## ---- 2) the distance is additive over the answered items
#' d2 <- n01_distance(bank, responses = c(1, 0), administered = 1:2)
#' d2                          # 1 0 2 1
#' d + abs(bank$irp[2, ] - 0)  # 1 0 2 1: item 2 adds its own gaps
#'
#' ## ---- 3) GNPC needs eta_w and squares instead of taking absolutes
#' eta <- rbind(c(0.1, 0.8, 0.1, 0.8),
#'              c(0.1, 0.1, 0.7, 0.7),
#'              c(0.1, 0.3, 0.4, 0.9))
#' bg  <- n01_bank(Q, eta_w = eta)
#' n01_distance(bg, 1, 1)                 # 1 0 1 0: eta_w is ignored
#' n01_distance(bg, 1, 1, frame = "gnpc") # 0.81 0.04 0.81 0.04
#' n01_distance(bg, c(1, 0), 1:2, frame = "gnpc")   # 0.82 0.05 1.30 0.53
#'
#' ## ---- 4) cold start, then the documented errors
#' n01_distance(bank, numeric(0), integer(0))       # 0 0 0 0
#' tryCatch(n01_distance(bank, 1, 1, frame = "gnpc"),
#'          error = function(e) conditionMessage(e))
#' tryCatch(n01_distance(bank, c(1, 0), 1),
#'          error = function(e) conditionMessage(e))
#' tryCatch(n01_distance(bank, 1, 9L),
#'          error = function(e) conditionMessage(e))
#' @export
n01_distance <- function(bank, responses, administered,
                         frame = c("npc", "gnpc")) {
  frame <- match.arg(frame)
  ref <- .n01_ref(bank, frame)
  administered <- as.integer(administered)
  responses <- as.numeric(responses)
  if (length(administered) != length(responses)) {
    .cdcat_abort("`responses` and `administered` must have the same length.")
  }
  if (!length(administered)) return(rep(0, nrow(bank$ks)))
  if (anyNA(administered) || any(administered < 1L) ||
      any(administered > bank$J)) {
    .cdcat_abort("`administered` item indices are out of range.")
  }
  if (anyNA(responses)) .cdcat_abort("`responses` must not contain NA.")
  if (any(responses != 0 & responses != 1)) {
    .cdcat_abort("`responses` may only contain 0 and 1.")
  }
  gap <- ref[administered, , drop = FALSE] - responses
  ## unname: a named reference matrix (e.g. eta_w from cdmTools) would name the
  ## result, and downstream lookups by name (sh[["first"]]) would then fail.
  if (frame == "gnpc") unname(colSums(gap^2)) else unname(colSums(abs(gap)))
}


#' Convert pattern distances into pattern weights
#'
#' Converts the distance vector of the answered items into weights over the
#' \eqn{2^K} attribute patterns. By default the weights are the normalized
#' \eqn{w_a = \exp(-d_a) / \sum_b \exp(-d_b)}, which sum to 1 and can be read
#' as a pseudo-posterior: the pattern that reproduces the responses better
#' receives more weight, and with no data the distribution is uniform. With
#' `normalized = FALSE` the vector is only rescaled, the best pattern receiving
#' exactly 1; that is the \eqn{d_w} of the distance-weighted selection family.
#' The normalized form feeds the termination rules and the weighted or
#' variance-based selection indices, which read the largest weight and weighted
#' expectations as probabilities; the unnormalized form feeds the
#' distance-weighted indices, which divide by the weight of the best pattern.
#' Works in the NPC framework on an uncalibrated bank and in the GNPC framework
#' once `bank$eta_w` is present. The function is deterministic, draws no random
#' numbers and costs one call of [n01_distance()].
#'
#' @param bank An `n01_bank`, typically from [n01_bank()]. It must carry
#'   `bank$irp` for `frame = "npc"` and `bank$eta_w` for `frame = "gnpc"`, the
#'   same two matrices [n01_distance()] reads, because the weights are a
#'   function of its distance and nothing else. Any other object raises
#'   "`bank` must be an n01_bank."; a bank with `eta_w = NULL` is accepted
#'   until the GNPC frame is requested.
#' @param responses Observed responses on the answered items: a numeric vector
#'   of length `length(administered)`, entry `i` being the response to item
#'   `administered[i]`, each entry 0 or 1. The values enter only through the
#'   distance, so a response changes every weight but never the ordering of the
#'   patterns. `numeric(0)` is allowed when nothing has been answered. Every
#'   validation error of [n01_distance()] is passed through unchanged: a length
#'   mismatch with `administered`, `NA`, or a value other than 0 and 1.
#' @param administered Indices of the items already answered: an integer vector
#'   of length `length(responses)` with entries in `1..J`, in the same order as
#'   `responses`. It decides which reference rows are summed. `integer(0)`
#'   means "no item answered yet" and yields a uniform weight vector. `NA`, 0,
#'   a negative index or an index above `bank$J` raises
#'   "`administered` item indices are out of range."; a repeated index is not
#'   detected and counts twice.
#' @param frame Which reference matrix defines the underlying distance, matched
#'   with [match.arg()]: `"npc"` (default) uses the 0/1 `bank$irp` with
#'   absolute gaps, `"gnpc"` uses the continuous `bank$eta_w` with squared gaps.
#'   Unique prefixes are accepted and the comparison is case-sensitive.
#'   `"gnpc"` on a bank with `eta_w = NULL` raises "This bank has no `eta_w`, so
#'   the GNPC framework cannot be used; ..." rather than falling back to
#'   `"npc"`.
#' @param normalized Whether to normalize the weights to sum to 1. A single
#'   logical value, tested with `isTRUE()`: `TRUE` divides by the sum, while
#'   `FALSE`, `NA` and any non-logical value give the unnormalized rescaling.
#'   The default `TRUE` yields a distribution that can be multiplied into ideal
#'   responses and compared with a probability threshold; the default `FALSE`
#'   usage yields the same vector up to a positive constant, with the best
#'   pattern pinned at exactly 1. The choice changes no ranking, only the
#'   scale.
#'
#' @return A numeric vector of length \eqn{2^K}, unnamed, non-negative, one
#'   entry per row of the pattern table `bank$ks`:
#'   \describe{
#'     \item{`normalized = TRUE`}{weights in `(0, 1]` summing to 1 up to
#'       floating-point error; entry `a` is the pseudo-posterior of pattern `a`.
#'       With no answered item every entry is \eqn{1/2^K}.}
#'     \item{`normalized = FALSE`}{weights in `(0, 1]` whose maximum is exactly
#'       1, attained by every pattern at the minimal distance; the ratio of two
#'       entries equals \eqn{\exp(d_b - d_a)}, the same ratio as in the
#'       normalized form.}
#'   }
#'   No entry is `NA` and none is 0 unless a pattern is hundreds of items worse
#'   than the best one, because the minimum is subtracted before exponentiating.
#'   Names are dropped even when `bank$eta_w` carries column names.
#'
#' @details
#' With \eqn{d_a} the distance of pattern \eqn{a} returned by [n01_distance()]
#' on the answered items, the normalized weights are
#' \deqn{w_a = \frac{\exp(-d_a)}{\sum_{b=1}^{2^K} \exp(-d_b)}}
#' and the unnormalized ones are
#' \deqn{\tilde{w}_a = \exp\left(\min_b d_b - d_a\right).}
#' The second is the first multiplied by a positive constant, since
#' \eqn{\tilde{w}_a = w_a \sum_b \exp(-d_b)}; it is the form the paper of
#' Li et al. (2022) writes with two exponentials,
#' \eqn{\exp(\max\{d\} - d_a) / \exp(\max\{d\} - \min\{d\})}, with the
#' \eqn{\max\{d\}} terms canceled. Both are computed by subtracting the minimum
#' before exponentiating, so no ratio overflows and the best pattern is exactly
#' 1 in the unnormalized form.
#'
#' Which form to use is decided by the consumer, not by taste. The normalized
#' weights are a distribution over patterns: they are multiplied into ideal
#' responses to form weighted expectations (\eqn{p_j = \sum_a irp_j(a) w_a}),
#' their largest and second largest entries are read by the variable-length
#' termination rules as the evidence that the test can stop, and they are
#' thresholded like a probability. The unnormalized weights are used where the
#' maximum must be exactly 1 so that a ratio of weights stays well defined at
#' the best pattern; the distance-weighted selection indices divide by it.
#' Feeding the normalized vector to those indices, or the unnormalized one to a
#' termination rule, silently changes every number although the ranking of
#' patterns is untouched. The normalized weights are also the \eqn{w(a)} that
#' the binary-search selection of Li and Zheng (2024) averages ideal responses
#' with.
#'
#' The weights are a strictly decreasing function of the distance, so they rank
#' patterns exactly as the distance does; unlike the estimate of
#' [n01_estimate()] they never break a tie and never consume random numbers, and
#' two patterns at the same distance always receive the same weight.
#'
#' \strong{Boundaries.} No answered item gives all distances 0, hence a uniform
#' distribution in the normalized form and a vector of ones in the
#' unnormalized one. One answered item produces two weight levels, and a
#' complete test produces a peaked distribution. `NA`, `NaN` and `Inf` cannot
#' reach this function through `responses` or `administered` because
#' [n01_distance()] rejects them; a pattern about 745 items worse than the best
#' one underflows to exactly 0, which no realistic test length reaches.
#'
#' The whole validation lives in [n01_distance()], so this function raises
#' exactly the same errors and adds none of its own:
#' \itemize{
#'   \item `bank` is not an `n01_bank`;
#'   \item `frame = "gnpc"` is requested on a bank with `eta_w = NULL`;
#'   \item `responses` and `administered` differ in length, or a response is
#'     `NA` or not 0/1;
#'   \item `administered` contains `NA` or an index outside `1..J`.
#' }
#'
#' \strong{Cost.} One call of [n01_distance()] plus two vector operations of
#' length \eqn{2^K}: microseconds, dominated by the distance itself and
#' negligible against scoring a single item.
#'
#' @references
#' Li, J., Zheng, H., & Kang, C. (2022). Termination rules for variable-length
#' nonparametric cognitive diagnostic adaptive testing.
#' \emph{Journal of Jiangxi Normal University (Natural Science Edition)},
#' 46(6), 617--625.
#'
#' @seealso [n01_distance()], which produces the input; [n01_estimate()], the
#'   other consumer of the same distance; [n01_sel_ndbs()] and [n01_sel_dwir()]
#'   for the two selection families that read the two scales; [n01_stop_mdrm()]
#'   for a termination rule built on the largest weight.
#' @family n01 estimation
#'
#' @examples
#' ## ---- 1) minimal: two answered items, the weights sum to 1
#' Q    <- rbind(c(1, 0), c(0, 1), c(1, 1))
#' bank <- n01_bank(Q)
#' set.seed(1)             # nothing here draws random numbers; kept for the run
#' w <- n01_weights(bank, responses = c(1, 1), administered = 1:2)
#' round(w, 4)             # 0.0723 0.1966 0.1966 0.5344
#' sum(w)                  # 1
#' setNames(round(w, 4), apply(bank$ks, 1, paste0, collapse = ""))
#' ##   00     10     01     11
#' ## 0.0723 0.1966 0.1966 0.5344
#'
#' ## ---- 2) the unnormalized form is the d_w of the weighted family
#' raw <- n01_weights(bank, c(1, 1), 1:2, normalized = FALSE)
#' round(raw, 4)                # 0.1353 0.3679 0.3679 1.0000
#' max(raw)                     # 1: the best pattern is pinned at 1
#' all.equal(w, raw / sum(raw)) # TRUE: same vector on another scale
#'
#' ## ---- 3) no data means a uniform pseudo-posterior
#' n01_weights(bank, numeric(0), integer(0))                    # 0.25 x 4
#' n01_weights(bank, numeric(0), integer(0), normalized = NA)   # 1 1 1 1
#'
#' ## ---- 4) the GNPC frame needs a calibrated bank
#' eta <- rbind(c(0.1, 0.8, 0.1, 0.8),
#'              c(0.1, 0.1, 0.7, 0.7),
#'              c(0.1, 0.3, 0.4, 0.9))
#' bg  <- n01_bank(Q, eta_w = eta)
#' round(n01_weights(bg, 1, 1, frame = "gnpc"), 4)   # 0.1582 0.3418 0.1582 ...
#' tryCatch(n01_weights(bank, 1, 1, frame = "gnpc"),
#'          error = function(e) conditionMessage(e))
#' @export
n01_weights <- function(bank, responses, administered,
                        frame = c("npc", "gnpc"), normalized = TRUE) {
  d <- n01_distance(bank, responses, administered, frame = match.arg(frame))
  u <- exp(min(d) - d)          # stable form: subtract the minimum so the max is 1
  unname(if (isTRUE(normalized)) u / sum(u) else u)
}


#' Estimate the attribute mastery pattern
#'
#' Turns the responses of a test into one 0/1 mastery pattern of length
#' \eqn{K}. Four estimators are available: `"npc"` and `"gnpc"` take the
#' pattern at the minimal distance (absolute or squared, ties broken at
#' random), while `"ppp"` and `"boltzmann"` are smooth per-attribute rules that
#' weight every pattern by a decreasing function of its distance and threshold
#' the weighted marginal of each attribute at 0.5. It is the estimation step of
#' the nonparametric 0/1 module, paired with [n01_distance()]: the distance says
#' how well each pattern fits, this function commits to one pattern, and
#' [n01_run()] calls it after every item to fill the estimate it reports.
#' `"npc"`, `"ppp"` and `"boltzmann"` work on an uncalibrated bank, because all
#' three run on the 0/1 ideal response; only `"gnpc"` needs `bank$eta_w`. The
#' minimum-distance branches consume random numbers when the minimum is tied,
#' so a run is reproducible only with a seed; the two marginal branches are
#' deterministic.
#'
#' @param bank An `n01_bank`, typically from [n01_bank()]. `"gnpc"` requires
#'   `bank$eta_w`, a `J x 2^K` numeric matrix in `[0, 1]` whose columns follow
#'   the pattern table `bank$ks` (see [cdcat_patterns()]); the other three
#'   methods read only the 0/1 `bank$irp`, so an uncalibrated bank is enough.
#'   The bank also supplies `bank$K`, the length of the result. Any other
#'   object raises "`bank` must be an n01_bank.".
#' @param responses Observed responses on the answered items: a numeric vector
#'   of length `length(administered)`, entry `i` being the response to item
#'   `administered[i]`, each entry 0 or 1. It enters only through the distance,
#'   so it decides which patterns are close, not what the pattern looks like.
#'   `numeric(0)` is allowed when nothing has been answered. The validation of
#'   [n01_distance()] is passed through unchanged: a length mismatch with
#'   `administered`, `NA`, or a value other than 0 and 1 raises an error.
#' @param administered Indices of the items already answered: an integer vector
#'   of length `length(responses)` with entries in `1..J`, in the same order as
#'   `responses`. It decides which reference rows are summed. `integer(0)`
#'   means "no item answered yet", in which case all distances are 0 and the
#'   estimators fall back to their cold-start behavior. `NA`, 0, a negative
#'   index or an index above `bank$J` raises "`administered` item indices are
#'   out of range.".
#' @param method Estimator to use, matched with [match.arg()], so unique
#'   prefixes and even the single letters `"n"`, `"g"`, `"p"` and `"b"` are
#'   accepted, while an unknown name raises "'arg' should be one of ...".
#'   `"npc"` (default) minimizes the Hamming distance, `"gnpc"` minimizes the
#'   squared distance on `bank$eta_w`, `"ppp"` is the weighted
#'   pseudo-probability profile and `"boltzmann"` is the same marginal rule with
#'   exponential weights. The choice also fixes the frame: only `"gnpc"` reads
#'   `eta_w`, the other three stay on the 0/1 ideal response even when the bank
#'   is calibrated.
#' @param w Base of the `"ppp"` weights and the only tuning parameter of the
#'   estimator. A single positive number, default 2, which matches the default
#'   of the `NP.args$w` control of the reference implementation `cdcatR`. The
#'   weight of pattern `a` is `w^(max d - d_a)`, so `w > 1` concentrates weight
#'   on the patterns closest to the responses, `w = 1` makes every pattern
#'   equally weighted, and `0 < w < 1` reverses the ranking and favors the
#'   worst-fitting patterns. Ignored, and not validated, by `"npc"`, `"gnpc"`
#'   and `"boltzmann"`; a value of 0 or below produces `NaN` or `Inf` weights
#'   and hence `NA` estimates instead of an error.
#'
#' @return An integer vector of length `bank$K`, unnamed, entries 0/1, in
#'   attribute order (the columns of `bank$ks`):
#'   \describe{
#'     \item{`"npc"`, `"gnpc"`}{a row of `bank$ks` copied verbatim, so the
#'       result is always one of the \eqn{2^K} patterns and 0 means "not
#'       mastered". With a tied minimum the row is drawn uniformly among the
#'       minimizers, so the result depends on the seed.}
#'     \item{`"ppp"`, `"boltzmann"`}{the attribute-wise threshold of the
#'       weighted marginals; it need not be the minimizing pattern and can
#'       differ from the first two branches on the same responses. With no
#'       answered item every marginal is exactly 0.5 and the result is all
#'       ones.}
#'   }
#'   Nothing is attached to the result: no names, no attributes, no class. Call
#'   [cdcat_pattern_id()] to locate the pattern in the table.
#'
#' @details
#' Write \eqn{d_a} for the distance of pattern \eqn{\alpha_a}, computed by
#' [n01_distance()], \eqn{\alpha_{ak}} for its \eqn{k}-th attribute and
#' \eqn{m_k} for the weighted marginal of attribute \eqn{k}. The two
#' minimum-distance branches are
#' \deqn{\hat{\alpha} = \arg\min_{a} d_a,}
#' evaluated with absolute gaps for `"npc"` and with squared gaps for `"gnpc"`.
#' The two marginal branches first turn the distances into weights and then
#' threshold,
#' \deqn{m_k = \sum_{a=1}^{2^K} u_a \, \alpha_{ak}, \qquad
#'   \hat{\alpha}_k = 1\{ m_k \ge 0.5 \},}
#' with \eqn{u_a \propto w^{\max_b d_b - d_a}} for `"ppp"` and
#' \eqn{u_a \propto \exp(-d_a)} for `"boltzmann"`, both normalized to sum to 1.
#' The `"ppp"` branch reproduces the weighted pseudo-probability profile of the
#' reference implementation `cdcatR` (`NP.args$PPP = TRUE` with the base
#' `NP.args$w`), and it is the classification rule that the nonparametric
#' framework of Li et al. (2022) applies between two items.
#'
#' \strong{Argmin versus marginals.} The minimum-distance branches commit to one
#' joint pattern, which is the most probable explanation of the responses but
#' jumps between patterns when two of them tie; the marginal branches decide
#' each attribute separately, so they are continuous in the responses, never
#' need a tie-break, and cannot return a pattern that is very far from the
#' minimizer. They can nevertheless disagree. On the bank of the examples with
#' responses `c(1, 0, 1)` the distances are `(2, 1, 3, 1)`, so patterns `10` and
#' `11` tie at the minimum and `"npc"` returns one of them at random, while the
#' marginals are 0.73 and 0.45 and `"ppp"` returns `(1, 0)` deterministically.
#'
#' \strong{What `w` does.} Because the exponent is `max d - d_a`, the base `w`
#' controls how sharply the weights follow the distances: `w = 2` (the default)
#' gives a smooth profile, a very large `w` approaches the minimum-distance
#' decision, and `w = 1` discards the data entirely, since uniform weights make
#' every marginal equal to the share of patterns mastering that attribute, which
#' is exactly 0.5 for a complete pattern table and therefore returns all ones.
#' Two special bases are worth remembering: `w = exp(1)` makes `"ppp"` identical
#' to `"boltzmann"`, both being proportional to `exp(-d_a)`, and any `w < 1`
#' favors the patterns the responses contradict. `w` is not validated, so 0 or
#' a negative value yields `NaN` or `Inf` and an `NA` estimate.
#'
#' \strong{Ties and random numbers.} The minimum-distance branches compute
#' `which(d == min(d))` and, when more than one pattern attains the minimum,
#' draw one uniformly with [sample.int()]. The draw consumes the RNG state only
#' on ties, so [set.seed()] before a run is what makes a tied estimate
#' reproducible; the marginal branches contain no random component at all.
#'
#' \strong{Cold start and frame coupling.} With no answered item all distances
#' are 0, so every pattern ties: `"npc"` and `"gnpc"` return a uniformly random
#' pattern, while `"ppp"` and `"boltzmann"` return all ones because every
#' marginal is 0.5 and the comparison is inclusive. `"gnpc"` on a bank with
#' `eta_w = NULL` raises the distance's error and never falls back to `"npc"`;
#' conversely `"npc"`, `"ppp"` and `"boltzmann"` ignore `eta_w` on a calibrated
#' bank. [n01_run()] enforces the same pairing and refuses, for example, a GNPC
#' selection method with an `"ppp"` estimator.
#'
#' The function validates its input and raises an error when
#' \itemize{
#'   \item `bank` is not an `n01_bank`;
#'   \item `method` is not one of the four names;
#'   \item `method = "gnpc"` is requested on a bank with `eta_w = NULL`;
#'   \item `responses` and `administered` differ in length;
#'   \item `responses` contains `NA` or a value other than 0 and 1;
#'   \item `administered` contains `NA` or an index outside `1..J`.
#' }
#'
#' \strong{Cost.} One distance of \eqn{O(m 2^K)}, then either a scan for the
#' minimum or a weighted mean of \eqn{O(K 2^K)}: microseconds at the
#' \eqn{K \le 6} used in practice, and negligible against the item selection
#' that precedes it at every step.
#'
#' @references
#' Li, J., Zheng, H., & Kang, C. (2022). Termination rules for variable-length
#' nonparametric cognitive diagnostic adaptive testing.
#' \emph{Journal of Jiangxi Normal University (Natural Science Edition)},
#' 46(6), 617--625.
#'
#' @seealso [n01_distance()] for the vector that all four estimators read;
#'   [n01_weights()] for the normalized and unnormalized weight scales;
#'   [n01_run()] for the adaptive loop that calls this after every item;
#'   [n01_index()] for the selection indices evaluated at the estimate;
#'   [cdcat_pattern_id()] to locate a returned pattern.
#' @family n01 estimation
#'
#' @examples
#' ## ---- 1) minimal: all correct and all wrong, K = 2
#' Q    <- rbind(c(1, 0), c(0, 1), c(1, 1))
#' bank <- n01_bank(Q)
#' set.seed(1)                      # only the tied branches draw numbers
#' n01_estimate(bank, c(1, 1, 1), 1:3)                  # 1 1
#' n01_estimate(bank, c(0, 0, 0), 1:3)                  # 0 0
#' n01_estimate(bank, c(1, 1, 1), 1:3, method = "ppp")  # 1 1
#'
#' ## ---- 2) four estimators on a state where they disagree
#' resp <- c(1, 0, 1)
#' n01_distance(bank, resp, 1:3)                        # 2 1 3 1
#' n01_estimate(bank, resp, 1:3, method = "ppp")        # 1 0
#' n01_estimate(bank, resp, 1:3, method = "boltzmann")  # 1 0
#' set.seed(1)
#' n01_estimate(bank, resp, 1:3)                        # 1 0: tie broken
#' set.seed(4)
#' n01_estimate(bank, resp, 1:3)                        # 1 1: another tie-break
#'
#' ## ---- 3) w decides how sharply the distances are weighted
#' resp <- c(1, 0)
#' n01_estimate(bank, resp, 1:2, method = "ppp", w = 1)    # 1 1: uniform
#' n01_estimate(bank, resp, 1:2, method = "ppp", w = 2)    # 1 0: the default
#' n01_estimate(bank, resp, 1:2, method = "ppp", w = 0.5)  # 0 1: reversed
#' n01_estimate(bank, resp, 1:2, method = "ppp", w = exp(1))
#' n01_estimate(bank, resp, 1:2, method = "boltzmann")     # the same estimate
#'
#' ## ---- 4) the GNPC frame, and the documented errors
#' eta <- rbind(c(0.1, 0.8, 0.1, 0.8),
#'              c(0.1, 0.1, 0.7, 0.7),
#'              c(0.1, 0.3, 0.4, 0.9))
#' bg  <- n01_bank(Q, eta_w = eta)
#' n01_estimate(bg, resp, 1:2, method = "gnpc")         # 1 0
#' tryCatch(n01_estimate(bank, resp, 1:2, method = "gnpc"),
#'          error = function(e) conditionMessage(e))
#' tryCatch(n01_estimate(bank, resp, 1:2, method = "xxx"),
#'          error = function(e) conditionMessage(e))
#'
#' \donttest{
#' ## ---- 5) inside a real adaptive test both styles converge
#' Qbig <- rbind(c(1, 0, 0), c(0, 1, 0), c(0, 0, 1), c(1, 1, 0), c(1, 0, 1),
#'               c(0, 1, 1), c(1, 1, 1), c(1, 1, 0), c(0, 1, 1), c(1, 0, 1),
#'               c(1, 1, 1), c(1, 0, 0))
#' b   <- n01_bank(Qbig)
#' dat <- n01_gen_data(Qbig, N = 100, model = "DINA", gs.parm = c(0.15, 0.15),
#'                     seed = 2)
#' out1 <- n01_run(b, dat$dat, selection = "NPS", estimator = "npc",
#'                 termination = n01_stop_fixed(8), start = "R",
#'                 truth = dat$attribute, seed = 5)
#' out2 <- n01_run(b, dat$dat, selection = "NPS", estimator = "ppp",
#'                 termination = n01_stop_fixed(8), start = "R",
#'                 truth = dat$attribute, seed = 5)
#' round(rbind(npc = n01_indices(out1)[c("PMR", "AMR")],
#'             ppp = n01_indices(out2)[c("PMR", "AMR")]), 3)
#' ## npc 0.83 0.93; ppp 0.77 0.90 with these seeds and 8 items
#' }
#' @export
n01_estimate <- function(bank, responses, administered,
                         method = c("npc", "gnpc", "ppp", "boltzmann"),
                         w = 2) {
  method <- match.arg(method)
  frame <- if (method == "gnpc") "gnpc" else "npc"
  d <- n01_distance(bank, responses, administered, frame = frame)
  K <- bank$K

  if (method %in% c("ppp", "boltzmann")) {
    ## ppp: w^(max d - d); boltzmann: exp(-d). Both are normalized, then averaged.
    u <- if (method == "ppp") {
      w^(max(d) - d)
    } else {
      exp(min(d) - d)
    }
    u <- u / sum(u)
    marginal <- as.numeric(crossprod(u, bank$ks))
    return(as.integer(marginal >= 0.5))
  }

  best <- which(d == min(d))
  if (length(best) > 1L) best <- best[sample.int(length(best), 1L)]
  as.integer(bank$ks[best, ])
}
