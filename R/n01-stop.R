# =============================================================================
#                 termination rules
# -----------------------------------------------------------------------------
#
#   d_1st  = max_a w(a)
#   d_2nd  = second largest w(a)                 <- normalized convention (paper Section 3.4)
#   p_j    = sum_a irp_j(a) * w(a)
#
#   fixed(n) : n items answered
#   MDRM     : d_1st >= t1
#   DRDSM    : d_1st >= t1 and d_2nd <= t2
#
# =============================================================================

.n01_check_prob <- function(x, name, min = 0, max = 1) {
  if (!is.numeric(x) || length(x) != 1L || is.na(x)) {
    .cdcat_abort("`", name, "` must be a single number.")
  }
  if (x < min || x > max) {
    .cdcat_abort("`", name, "` must lie in [", min, ", ", max, "]",
                 ".")
  }
  as.numeric(x)
}


#' Stop after a fixed number of items
#'
#' Builds the fixed-length termination rule of the dichotomous nonparametric
#' 0/1 CD-CAT and returns the object that [n01_run()] and [n01_should_stop()]
#' understand. The length counts administered items, so every examinee answers
#' the same number of items whatever the responses are. That flat behavior is
#' what makes the rule the baseline when selection methods are compared, and it
#' is the only rule of the module whose length is known before the first item
#' is administered. Nothing is calibrated and nothing is randomized: the rule
#' reads no bank, no response and no distance, so it runs unchanged on an
#' uncalibrated bank and adds no simulation error to a run.
#'
#' @param length Test length. A single positive whole number, with no default;
#'   it is stored as an integer. It is the number of administered items, not
#'   the number of score points and not the number of attributes: every item of
#'   this module is scored 0/1 and occupies one position, so `length = 1` is
#'   legal and yields a one-item test, while `length = bank$J` is a full-length
#'   test. It must not exceed the bank size: [n01_run()] raises an error naming
#'   both numbers before the examinee loop instead of truncating, and a
#'   hand-written loop simply never reaches the target. Zero or a negative
#'   value raises "`length` must be >= 1.", a non-whole number such as `2.5`
#'   raises "`length` must be an integer.", and `NA`, a character value or a
#'   vector of length other than one raises "`length` must be a single
#'   number."; omitting the argument is the base missing-argument error,
#'   because there is no default.
#'
#' @return An object of class `n01_stop`, a list with elements:
#'   \describe{
#'     \item{`type`}{character scalar, always `"fixed"`; [n01_should_stop()]
#'       dispatches on this field.}
#'     \item{`length`}{integer scalar, the validated argument.}
#'     \item{`max_length`}{integer scalar, equal to `length`; every rule of
#'       the module stores a hard cap in this slot, so the two fields agree for
#'       a fixed rule.}
#'   }
#'   No field is `NA` or `NULL`. The object has a `print()` method that prints
#'   the class tag, the type and the length on one line and returns the object
#'   invisibly; it is not an `n01_result` and carries no estimate.
#'
#' @details
#' With \eqn{n} the number of administered items, the stop condition is
#' \deqn{n \ge \mathrm{length},}
#' which [n01_should_stop()] evaluates from its `n_administered` argument and
#' never from the responses. Because `max_length` is set equal to `length`,
#' the internal cap check and the rule check always agree, so the rule can
#' neither stop early nor run long. This is what makes a fixed-length test the
#' reference condition of a simulation study: any difference in accuracy or
#' exposure between two runs is then attributable to the selection method, not
#' to a varying number of items.
#'
#' Boundary situations worth knowing:
#' \itemize{
#'   \item `length = 1` is accepted; the pattern estimate then rests on a
#'     single response, and the accuracy of [n01_estimate()] is close to chance
#'     for most banks;
#'   \item `length > bank$J` is rejected by [n01_run()], but
#'     [n01_should_stop()] called directly keeps answering `FALSE` forever,
#'     because the item bank runs out before the count reaches the target;
#'   \item the object depends on nothing but `length`, so one rule can be
#'     reused across banks, selection methods and frameworks; switching
#'     `frame = "npc"` to `"gnpc"` cannot change the length;
#'   \item the rule draws no random numbers, so termination adds no simulation
#'     error; only item selection and the tie-breaks inside [n01_estimate()]
#'     do.
#' }
#' The constructor raises an error when `length` is not a single whole number
#' of at least 1. Cost is O(1) per decision and O(1) memory: the decision is
#' one integer comparison and the object is a three-element list.
#'
#' @references
#' Li, J., Zheng, H., & Kang, C. (2022). Termination rules for variable-length
#' nonparametric cognitive diagnostic adaptive testing.
#' \emph{Journal of Jiangxi Normal University (Natural Science Edition)},
#' 46(6), 617--625.
#'
#' @seealso [n01_stop_mdrm()] for a threshold rule with a cap;
#'   [n01_should_stop()] for the decision itself; [n01_run()] for the main
#'   loop that consumes the object; [n01_indices()] for the accuracy indices
#'   that a fixed length makes comparable across methods.
#' @family n01 termination
#'
#' @examples
#' ## ---- 1) the rule object and its two length fields
#' st <- n01_stop_fixed(3)
#' st                                              # <n01_stop>  Fixed: 3 items
#' c(length = st$length, cap = st$max_length)      # 3 3
#' inherits(st, "n01_stop")                        # TRUE
#'
#' ## ---- 2) the decision counts administered items
#' Q    <- rbind(c(1, 0), c(0, 1), c(1, 1))
#' bank <- n01_bank(Q)
#' n01_should_stop(st, bank, 1, 1)                 # FALSE: one item
#' n01_should_stop(st, bank, c(1, 0), 1:2)         # FALSE: two items
#' n01_should_stop(st, bank, c(1, 0, 1), 1:3)      # TRUE: three items
#'
#' ## ---- 3) whole counts only, and no default length
#' tryCatch(n01_stop_fixed(0), error = function(e) conditionMessage(e))
#' tryCatch(n01_stop_fixed(2.5), error = function(e) conditionMessage(e))
#' tryCatch(n01_stop_fixed(), error = function(e) conditionMessage(e))
#'
#' \donttest{
#' ## ---- 4) a run in which every examinee takes exactly five items
#' Q2  <- n01_gen_Q(K = 3, J = 12, seed = 1)
#' d   <- n01_gen_data(Q2, N = 30, model = "DINA", gs.parm = c(0.2, 0.1),
#'                     seed = 2)
#' out <- n01_run(n01_bank(Q2), d$dat, selection = "NPS",
#'                estimator = "npc", termination = n01_stop_fixed(5),
#'                truth = d$attribute, seed = 3)
#' range(out$test_length)                          # 5 5
#' round(n01_indices(out)[["PMR"]], 3)             # accuracy at five items
#' }
#' @export
n01_stop_fixed <- function(length) {
  length <- .n01_check_count(length, "length")
  structure(list(type = "fixed", length = length, max_length = length),
            class = "n01_stop")
}


#' Stop when the heaviest distance weight reaches a threshold
#'
#' Builds the maximum-distance-ratio (MDRM) termination rule of the
#' dichotomous nonparametric 0/1 CD-CAT. After every item the module turns the
#' distance of each attribute pattern into a Boltzmann weight, and the test
#' stops as soon as the heaviest pattern holds at least `t1` of the total
#' weight. The distance is the one of [n01_distance()]: absolute gaps from the
#' 0/1 ideal response in the NPC frame, squared gaps from `eta_w` in the GNPC
#' frame. No item parameter is involved, so the rule can be paired with any
#' selection method of the same frame, and in the NPC frame a bank built from
#' `Q` alone is enough. The threshold is a share of distance weights and not a
#' posterior probability, so `t1` is not interchangeable with a posterior
#' threshold. This is the MDRM rule of Section 3.3 of Li et al. (2022).
#'
#' @param t1 Lower bound on the heaviest weight share. A single numeric scalar
#'   in `[0, 1]`, default `0.8`. The rule fires when
#'   \eqn{\max_a w_a \ge \mathrm{t1}}, so a smaller `t1` stops earlier; `0` is
#'   accepted and makes the rule fire after the first item, while `1` is
#'   accepted but practically unreachable, because all \eqn{2^K} weights are
#'   strictly positive and a test with `t1 = 1` is ended by `max_length`. A
#'   non-numeric value, a vector, or a value outside the interval raises
#'   "`t1` must be a single number." or "`t1` must lie in `[0, 1]`.".
#' @param max_length Hard cap on test length. A single positive whole number,
#'   default `50`, stored as an integer. It is checked before `t1`, so a test
#'   never runs past it even while the weights stay spread out, and it is the
#'   only exit for examinees whose leading weight never reaches `t1`.
#'   [n01_run()] warns when it exceeds `bank$J`, because the bank then becomes
#'   the effective cap. Zero or a negative value raises
#'   "`max_length` must be >= 1.", a non-whole number raises
#'   "`max_length` must be an integer.", and `NA` or a vector raises
#'   "`max_length` must be a single number.".
#'
#' @return An object of class `n01_stop`, a list with elements:
#'   \describe{
#'     \item{`type`}{character scalar, always `"mdrm"`; [n01_should_stop()]
#'       dispatches on it.}
#'     \item{`t1`}{numeric scalar, the validated share threshold.}
#'     \item{`max_length`}{integer scalar, the validated cap.}
#'   }
#'   No field is `NA` or `NULL`. The object has a `print()` method that shows
#'   the type, `t1` and the cap on one line and returns the object invisibly.
#'
#' @details
#' Write \eqn{A} for the answered items, \eqn{x_j} for the response to item
#' \eqn{j}, \eqn{\alpha_a} for pattern \eqn{a}, and \eqn{r_{ja}} for its
#' reference value on item \eqn{j}: `bank$irp[j, a]` in the NPC frame, or
#' `bank$eta_w[j, a]` in the GNPC frame. The distance and the weight are
#' \deqn{d_a = \sum_{j \in A} |r_{ja} - x_j| \quad \mathrm{or} \quad
#'   d_a = \sum_{j \in A} (r_{ja} - x_j)^2, \qquad
#'   w_a = \frac{\exp(-d_a)}{\sum_{b=1}^{2^K} \exp(-d_b)},}
#' and, writing \eqn{w_{(1)} \ge w_{(2)} \ge \ldots} for the sorted weights,
#' the test stops when
#' \deqn{w_{(1)} \ge \mathrm{t1},}
#' or when the number of answered items reaches `max_length`. The code
#' subtracts \eqn{\min_b d_b} before exponentiating, which cancels in the
#' ratio and keeps the largest unnormalized weight at 1, so a long test cannot
#' overflow.
#'
#' The variable-length framework is the one of Li et al. (2022); the weights
#' are distance-based shares rather than posterior probabilities, so `t1` is a
#' convention and should be chosen by simulation for the bank at hand. Three
#' consequences follow:
#' \itemize{
#'   \item NPC distances are integers, so patterns that agree on the answered
#'     items tie exactly. With \eqn{g} tied patterns the heaviest share is at
#'     most \eqn{1/g}, and a `t1` above that bound can never be met: the test
#'     runs to the cap instead of failing;
#'   \item on an empty test every distance is 0, so all weights equal
#'     \eqn{1/2^K} and the heaviest share is \eqn{1/2^K}; [n01_should_stop()]
#'     still refuses to stop before the first item, and [n01_run()]
#'     administers one item before asking;
#'   \item the weights depend on the frame, so a `t1` chosen in the NPC frame
#'     is not transferable to the GNPC frame: the two weight vectors live on
#'     the same `(0, 1]` scale but concentrate at different rates.
#' }
#' The constructor raises an error when `t1` is outside `[0, 1]` or
#' `max_length` is not a single whole number of at least 1; [n01_run()]
#' additionally rejects an object that is not an `n01_stop` and warns when
#' `max_length > bank$J`. One decision costs \eqn{O(|A| 2^K)} for the distance
#' plus \eqn{O(2^K \log 2^K)} for the sort, which is microseconds at
#' \eqn{K \le 6} and negligible against the selection step.
#'
#' @references
#' Li, J., Zheng, H., & Kang, C. (2022). Termination rules for variable-length
#' nonparametric cognitive diagnostic adaptive testing.
#' \emph{Journal of Jiangxi Normal University (Natural Science Edition)},
#' 46(6), 617--625.
#'
#' @seealso [n01_stop_drdsm()] for the rule that also constrains the
#'   runner-up; [n01_stop_ndbi()] for the rule that reads the items instead of
#'   the weights; [n01_shares()] for the numbers being thresholded;
#'   [n01_should_stop()] for the decision; [n01_run()] for the main loop.
#' @family n01 termination
#'
#' @examples
#' ## ---- 1) the rule object
#' st <- n01_stop_mdrm(t1 = 0.8, max_length = 20)
#' st                                      # MDRM: d_1st >= 0.8, cap 20
#' c(t1 = st$t1, cap = st$max_length)      # 0.8 20.0
#'
#' ## ---- 2) the shares that the threshold reads
#' Q    <- rbind(c(1, 0), c(0, 1), c(1, 1))
#' bank <- n01_bank(Q)
#' round(n01_shares(bank, c(1, 1), 1:2), 4)
#' ## first 0.5344, second 0.1966, ndbi 0.2488
#' n01_should_stop(n01_stop_mdrm(0.8), bank, c(1, 1), 1:2)   # FALSE
#' n01_should_stop(n01_stop_mdrm(0.5), bank, c(1, 1), 1:2)   # TRUE
#'
#' ## ---- 3) t1 = 0 always fires; t1 = 1 is left to the cap
#' n01_should_stop(n01_stop_mdrm(0), bank, 1, 1)             # TRUE
#' n01_should_stop(n01_stop_mdrm(1), bank, c(1, 1), 1:2)     # FALSE
#' n01_should_stop(n01_stop_mdrm(1, max_length = 2), bank,
#'                 c(1, 1), 1:2)                 # TRUE: the cap is checked first
#' tryCatch(n01_stop_mdrm(1.5), error = function(e) conditionMessage(e))
#'
#' \donttest{
#' ## ---- 4) a variable-length run: the cap ends the undecided tests
#' Q2  <- n01_gen_Q(K = 3, J = 20, seed = 1)
#' d   <- n01_gen_data(Q2, N = 50, model = "DINA", gs.parm = c(0.2, 0.1),
#'                     seed = 2)
#' out <- n01_run(n01_bank(Q2), d$dat, selection = "NPS",
#'                estimator = "npc",
#'                termination = n01_stop_mdrm(0.8, 10),
#'                truth = d$attribute, seed = 3)
#' range(out$test_length)                 # 4 10 with this seed
#' }
#' @export
n01_stop_mdrm <- function(t1 = 0.8, max_length = 50L) {
  structure(list(type = "mdrm", t1 = .n01_check_prob(t1, "t1", 0, 1),
                 max_length = .n01_check_count(max_length, "max_length")),
            class = "n01_stop")
}


#' Stop when the top weight also dominates the runner-up
#'
#' Builds the distance-ratio dual-standard (DRDSM) termination rule of the
#' dichotomous nonparametric 0/1 CD-CAT: the MDRM rule of [n01_stop_mdrm()]
#' plus a second condition on the runner-up. The test stops only when the
#' heaviest attribute pattern holds at least `t1` of the Boltzmann weight and
#' the second heaviest holds at most `t2`. The second condition keeps the test
#' running while two patterns are still close on their ideal responses, which
#' the single-threshold rule would already stop. Both numbers are shares of the
#' weight vector produced by [n01_shares()], so `t2` is an absolute share and
#' not a ratio to the leader; the dichotomous parametric module of the package
#' uses a ratio of posterior probabilities for its dual-standard rule, and the
#' two `t2` values are not comparable. This is Section 3.4 of Li et al. (2022),
#' with the second largest weight in the normalized convention.
#'
#' @param t1 Lower bound on the heaviest weight share. A single numeric scalar
#'   in `[0, 1]`, default `0.8`. The first condition is exactly the MDRM
#'   condition, so a smaller `t1` stops earlier; `0` is accepted and makes the
#'   first condition always true, while `1` is accepted but practically
#'   unreachable, because all \eqn{2^K} weights are strictly positive. A
#'   non-numeric value, a vector, or a value outside the interval raises
#'   "`t1` must be a single number." or "`t1` must lie in `[0, 1]`.".
#' @param t2 Upper bound on the second heaviest weight share. A single numeric
#'   scalar in `[0, 1]`, default `0.1`. The second condition is
#'   \eqn{w_{(2)} \le \mathrm{t2}}, so a smaller `t2` is stricter and buys more
#'   items, the opposite direction from `t1`. Because the shares sum to one,
#'   \eqn{w_{(1)} \ge \mathrm{t1}} already forces
#'   \eqn{w_{(2)} \le 1 - \mathrm{t1}}: the condition is vacuous whenever
#'   `t2 >= 1 - t1`, and `t2 = 1` makes the rule observationally identical to
#'   MDRM. `t2 = 0` is accepted but can essentially never be met, because all
#'   \eqn{2^K} weights are strictly positive, so such a test always runs to
#'   `max_length`. `NA`, a vector or a value outside `[0, 1]` raises
#'   "`t2` must be a single number." or "`t2` must lie in `[0, 1]`.".
#' @param max_length Hard cap on test length. A single positive whole number,
#'   default `50`, stored as an integer. It is checked before both thresholds,
#'   so a test never runs past it even when the two leading shares stay close,
#'   and it is the only exit for examinees the thresholds never admit.
#'   [n01_run()] warns when it exceeds `bank$J`, because the bank then becomes
#'   the effective cap. Zero or a negative value raises
#'   "`max_length` must be >= 1.", a non-whole number raises
#'   "`max_length` must be an integer.", and `NA` or a vector raises
#'   "`max_length` must be a single number.".
#'
#' @return An object of class `n01_stop`, a list with elements:
#'   \describe{
#'     \item{`type`}{character scalar, always `"drdsm"`; [n01_should_stop()]
#'       dispatches on it.}
#'     \item{`t1`}{numeric scalar, the validated floor on the heaviest share.}
#'     \item{`t2`}{numeric scalar, the validated ceiling on the second
#'       heaviest share.}
#'     \item{`max_length`}{integer scalar, the validated cap.}
#'   }
#'   No field is `NA` or `NULL`. The object has a `print()` method that shows
#'   both thresholds and the cap on one line and returns the object invisibly.
#'
#' @details
#' With \eqn{w_a}, \eqn{d_a} and \eqn{A} as in [n01_stop_mdrm()], and
#' \eqn{w_{(1)} \ge w_{(2)} \ge \ldots} the sorted weights, the test stops
#' after \eqn{n} items when
#' \deqn{w_{(1)} \ge \mathrm{t1} \quad \mathrm{and} \quad
#'   w_{(2)} \le \mathrm{t2},}
#' or when \eqn{n} reaches `max_length`, whichever comes first. Both thresholds
#' are compared with an absolute share, so the two conditions are on the same
#' scale; this is the difference from a posterior dual-standard rule, where the
#' second threshold applies to the ratio of the two largest probabilities.
#'
#' Two algebraic facts make the rule easy to reason about:
#' \itemize{
#'   \item the weights sum to one, so \eqn{w_{(1)} \ge \mathrm{t1}} implies
#'     \eqn{w_{(2)} \le 1 - \mathrm{t1}}. Whenever `t1 + t2 >= 1` the second
#'     condition is therefore implied by the first and the rule degenerates to
#'     [n01_stop_mdrm()]; the defaults 0.8 and 0.1 keep it binding, and
#'     `t2 = 1` is the explicit way to ask for plain MDRM;
#'   \item a tie at the top gives \eqn{w_{(1)} = w_{(2)}}, so a small `t2`
#'     refuses to stop until the ideal responses separate the two patterns;
#'     because NPC distances are integers, such ties are common, and a strict
#'     `t2` directly buys extra items.
#' }
#' Edge cases: `t2 = 0` can only be met if the runner-up weight underflows to
#' exactly 0, which needs a distance gap of hundreds of items, so in practice
#' the test runs to `max_length`. On an empty test all weights equal
#' \eqn{1/2^K}, but [n01_should_stop()] refuses to stop before the first item
#' and [n01_run()] administers one item before asking. A bank without `eta_w`
#' under `frame = "gnpc"` raises the calibration error instead of falling back
#' to `"npc"`.
#'
#' The constructor raises an error when `t1` or `t2` is outside `[0, 1]`, or
#' when `max_length` is not a single whole number of at least 1. One decision
#' costs \eqn{O(|A| 2^K)} for the distance plus \eqn{O(2^K \log 2^K)} for the
#' sort, the same order as MDRM, and no random number is drawn.
#'
#' @references
#' Li, J., Zheng, H., & Kang, C. (2022). Termination rules for variable-length
#' nonparametric cognitive diagnostic adaptive testing.
#' \emph{Journal of Jiangxi Normal University (Natural Science Edition)},
#' 46(6), 617--625.
#'
#' @seealso [n01_stop_mdrm()] for the single-threshold rule;
#'   [n01_stop_ndbi()] for the rule that reads the items instead of the
#'   weights; [n01_shares()] for `first` and `second`; [n01_should_stop()] for
#'   the decision; [n01_run()] for the main loop.
#' @family n01 termination
#'
#' @examples
#' ## ---- 1) the rule object
#' st <- n01_stop_drdsm(t1 = 0.5, t2 = 0.1)
#' st                                      # DRDSM: d_1st >= 0.5, d_2nd <= 0.1
#' c(t1 = st$t1, t2 = st$t2)               # 0.5 0.1
#'
#' ## ---- 2) the runner-up condition delays the stop
#' Q    <- rbind(c(1, 0), c(0, 1), c(1, 1))
#' bank <- n01_bank(Q)
#' n01_shares(bank, c(1, 1), 1:2)   # first 0.5344, second 0.1966, ndbi 0.2488
#' n01_should_stop(n01_stop_drdsm(0.5, 0.1), bank, c(1, 1), 1:2)   # FALSE
#' n01_should_stop(n01_stop_drdsm(0.5, 0.2), bank, c(1, 1), 1:2)   # TRUE
#' n01_should_stop(n01_stop_mdrm(0.5), bank, c(1, 1), 1:2)         # TRUE
#'
#' ## ---- 3) t2 = 1 reproduces MDRM, t2 = 0 waits for the cap
#' n01_should_stop(n01_stop_drdsm(0.5, 1), bank, c(1, 1), 1:2)     # TRUE
#' n01_should_stop(n01_stop_drdsm(0.5, 0), bank, c(1, 1), 1:2)     # FALSE
#' n01_should_stop(n01_stop_drdsm(0.5, 0, max_length = 2), bank,
#'                 c(1, 1), 1:2)          # TRUE: only the cap ends such a test
#' tryCatch(n01_stop_drdsm(0.8, -0.1), error = function(e) conditionMessage(e))
#'
#' \donttest{
#' ## ---- 4) the runner-up condition on a real run
#' Q2  <- n01_gen_Q(K = 3, J = 20, seed = 1)
#' d   <- n01_gen_data(Q2, N = 50, model = "DINA", gs.parm = c(0.2, 0.1),
#'                     seed = 2)
#' b   <- n01_bank(Q2)
#' a1  <- n01_run(b, d$dat, selection = "NPS", estimator = "npc",
#'                termination = n01_stop_mdrm(0.8, 20), seed = 3)
#' a2  <- n01_run(b, d$dat, selection = "NPS", estimator = "npc",
#'                termination = n01_stop_drdsm(0.8, 0.1, 20), seed = 3)
#' c(mean(a1$test_length), mean(a2$test_length))   # DRDSM is the longer rule
#' }
#' @export
n01_stop_drdsm <- function(t1 = 0.8, t2 = 0.1, max_length = 50L) {
  structure(list(type = "drdsm", t1 = .n01_check_prob(t1, "t1", 0, 1),
                 t2 = .n01_check_prob(t2, "t2", 0, 1),
                 max_length = .n01_check_count(max_length, "max_length")),
            class = "n01_stop")
}


#' Stop when the maximum NDBI drops to a threshold
#'
#' Builds the NDBI termination rule of the dichotomous nonparametric 0/1
#' CD-CAT, the rule of Li and Zheng (2024). After every item the module turns
#' the pattern distances into weights and forms, for each item, the
#' weight-expected ideal response \eqn{p_j = \sum_a w_a r_{ja}}; the index
#' \eqn{p_j (1 - p_j)} is largest when the item splits the weight mass evenly
#' and falls towards zero when the item is almost certainly passed or almost
#' certainly failed. The test stops when the heaviest weight has reached `t1`
#' **and** the largest index in the bank is at most `t2`, or when the cap is
#' reached. With `t1 = 0` the weight gate is disabled and the rule is a pure
#' NDBI rule. The weights follow [n01_weights()] in either frame, while
#' \eqn{p_j} always reads the 0/1 ideal response, so a calibrated bank changes
#' the weighting but not the meaning of the index. This is the rule that asks
#' whether another item could still change the estimate, rather than whether
#' one pattern is already dominant.
#'
#' @param t1 Lower bound on the heaviest weight share. A single numeric scalar
#'   in `[0, 1]`, default `0.8`. It is the gate of the rule: the index
#'   condition is consulted only once the heaviest pattern weight has reached
#'   `t1`, so a smaller value stops earlier; `0` is accepted and disables the
#'   gate entirely, which yields a pure NDBI rule, while `1` is accepted but
#'   practically unreachable because all \eqn{2^K} weights are strictly
#'   positive. A non-numeric value, a vector, or a value outside the interval
#'   raises "`t1` must be a single number." or "`t1` must lie in `[0, 1]`.".
#' @param t2 Upper bound on the NDBI index. A single numeric scalar in
#'   `[0, 1]`, default `0.1`. The rule fires when the largest
#'   \eqn{p_j (1 - p_j)} is at most `t2`; since that index lies in
#'   `[0, 0.25]`, any `t2 >= 0.25` makes the condition vacuous and reduces the
#'   rule to MDRM, and the useful range is therefore `[0, 0.25]`. The
#'   comparison is non-strict, so an index exactly equal to `t2` stops the test
#'   (the nonparametric polytomous module compares strictly). `t2 = 0` is
#'   reachable, but only after the weights have concentrated enough that every
#'   item is a certain pass or a certain failure. `NA`, a vector or a value
#'   outside `[0, 1]` raises "`t2` must be a single number." or "`t2` must lie
#'   in `[0, 1]`.".
#' @param max_length Hard cap on test length. A single positive whole number,
#'   default `50`, stored as an integer. It is checked before both conditions,
#'   so a test never runs past it and it is the only exit when the index stays
#'   high. [n01_run()] warns when it exceeds `bank$J`, because the bank then
#'   becomes the effective cap. Zero or a negative value raises "`max_length`
#'   must be >= 1.", a non-whole number raises "`max_length` must be an
#'   integer.", and `NA` or a vector raises "`max_length` must be a single
#'   number.".
#'
#' @return An object of class `n01_stop`, a list with elements:
#'   \describe{
#'     \item{`type`}{character scalar, always `"ndbi"`; [n01_should_stop()]
#'       dispatches on it.}
#'     \item{`t1`}{numeric scalar, the validated weight floor.}
#'     \item{`t2`}{numeric scalar, the validated NDBI ceiling.}
#'     \item{`max_length`}{integer scalar, the validated cap.}
#'   }
#'   No field is `NA` or `NULL`. The object has a `print()` method that shows
#'   the two thresholds and the cap on one line and returns the object
#'   invisibly.
#'
#' @details
#' With \eqn{A} the answered items, \eqn{d_a} the distance of pattern
#' \eqn{a} from [n01_distance()], \eqn{w_a} the normalized weight of
#' [n01_weights()] and \eqn{r_{ja}} the 0/1 ideal response of item \eqn{j}
#' under pattern \eqn{a}, the quantities of the rule are
#' \deqn{w_a = \frac{\exp(-d_a)}{\sum_{b=1}^{2^K} \exp(-d_b)}, \qquad
#'   p_j = \sum_{a=1}^{2^K} w_a \, r_{ja}, \qquad
#'   \mathrm{NDBI} = \max_{j=1,\ldots,J} p_j (1 - p_j),}
#' and the test stops after \eqn{n} items when
#' \deqn{\max_a w_a \ge \mathrm{t1} \quad \mathrm{and} \quad
#'   \mathrm{NDBI} \le \mathrm{t2},}
#' or when \eqn{n} reaches `max_length`. Because every \eqn{r_{ja}} is 0/1,
#' \eqn{p_j} is the expected score of item \eqn{j} and the index lies in
#' `[0, 0.25]`, the value 0.25 being attained only at \eqn{p_j = 0.5}.
#'
#' Three conventions deserve attention:
#' \itemize{
#'   \item the maximum runs over the whole bank, administered items included.
#'     This package does not restrict it to the items not yet administered, and
#'     the nonparametric polytomous module does. The value is therefore the
#'     largest current index of any item, not of any candidate: an answered
#'     item whose index is still large keeps the test running, and a test can
#'     therefore be longer than a remaining-items-only version would be. The
#'     index of an answered item is not a stale number, because all weights and
#'     all \eqn{p_j} are recomputed from the response history at every step;
#'   \item \eqn{p_j} is a weighted ideal score, not a posterior-predictive
#'     probability, since the weights are \eqn{\exp(-d_a)} on ideal responses.
#'     A threshold calibrated for a posterior-predictive index therefore does
#'     not transfer to this rule;
#'   \item NDBI need not fall monotonically: the weights move as evidence
#'     accumulates, so an item can look informative again after the next
#'     response. The rule is re-evaluated from scratch at every step.
#' }
#' Boundaries: on an empty test all weights equal \eqn{1/2^K}, so \eqn{p_j} is
#' the proportion \eqn{2^{-|K_j|}} of patterns that master item \eqn{j} and the
#' index is \eqn{p (1 - p)} with \eqn{p = 2^{-|K_j|}}; a single-attribute item
#' then reaches the maximum 0.25, while a bank of two-attribute items reaches
#' only 0.1875. [n01_should_stop()] nevertheless refuses to stop before the
#' first item. For \eqn{K = 1} every item has the same ideal response, so
#' \eqn{p_j} is the weight of the mastering pattern for all \eqn{j} and the
#' index equals the product of the two weights, i.e. `first x second` of
#' [n01_shares()]; the rule then reduces to a monotone function of `first`.
#' A bank without `eta_w` under `frame = "gnpc"` raises the calibration error.
#'
#' The constructor raises an error when `t1` or `t2` is outside `[0, 1]`, or
#' when `max_length` is not a single whole number of at least 1. One decision
#' costs \eqn{O(|A| 2^K)} for the distance plus \eqn{O(J 2^K)} for the
#' \eqn{p_j}, about 0.3 ms at `J = 150` and `K = 5`, and no random number is
#' drawn.
#'
#' @references
#' Li, J., & Zheng, H. (2024). Non-parametric CD-CAT item selection strategy
#' and termination rules based on binary search algorithm.
#'
#' @seealso [n01_stop_mdrm()] and [n01_stop_drdsm()] for the weight-only rules;
#'   [n01_shares()] for `first` and `ndbi`; [n01_weights()] for the distances
#'   to weights step; [n01_should_stop()] for the decision; [n01_run()] for the
#'   main loop.
#' @family n01 termination
#'
#' @examples
#' ## ---- 1) the rule object
#' st <- n01_stop_ndbi(t1 = 0.5, t2 = 0.1)
#' st                                      # NDBI: d_1st >= 0.5, NDBI <= 0.1
#' c(t1 = st$t1, t2 = st$t2)               # 0.5 0.1
#'
#' ## ---- 2) both conditions must hold
#' Q    <- rbind(c(1, 0), c(0, 1), c(1, 1))
#' bank <- n01_bank(Q)
#' n01_shares(bank, c(1, 1), 1:2)   # first 0.5344, second 0.1966, ndbi 0.2488
#' n01_should_stop(n01_stop_ndbi(0.5, 0.1), bank, c(1, 1), 1:2)    # FALSE
#' n01_should_stop(n01_stop_ndbi(0.5, 0.25), bank, c(1, 1), 1:2)   # TRUE
#'
#' ## ---- 3) t1 = 0 gives the pure NDBI rule
#' n01_should_stop(n01_stop_ndbi(0, 0.25), bank, c(1, 1), 1:2)     # TRUE
#' n01_should_stop(n01_stop_ndbi(0, 0.24), bank, c(1, 1), 1:2)     # FALSE
#' tryCatch(n01_stop_ndbi(0.8, 1.5), error = function(e) conditionMessage(e))
#'
#' \donttest{
#' ## ---- 4) a run that stops early once no item separates the patterns
#' Q2  <- n01_gen_Q(K = 3, J = 20, seed = 1)
#' d   <- n01_gen_data(Q2, N = 50, model = "DINA", gs.parm = c(0.2, 0.1),
#'                     seed = 2)
#' out <- n01_run(n01_bank(Q2), d$dat, selection = "NPS",
#'                estimator = "npc",
#'                termination = n01_stop_ndbi(0.8, 0.1, 15),
#'                truth = d$attribute, seed = 3)
#' range(out$test_length)                 # the shortest and longest test
#' }
#' @export
n01_stop_ndbi <- function(t1 = 0.8, t2 = 0.1, max_length = 50L) {
  structure(list(type = "ndbi", t1 = .n01_check_prob(t1, "t1", 0, 1),
                 t2 = .n01_check_prob(t2, "t2", 0, 1),
                 max_length = .n01_check_count(max_length, "max_length")),
            class = "n01_stop")
}


#' Compute the three indices behind the termination rules
#'
#' Returns, for a possibly incomplete test, the heaviest and the second
#' heaviest pattern weight and the NDBI index of the item bank. Every
#' termination rule of the dichotomous nonparametric 0/1 module is a comparison
#' against one of these three numbers, so this function is the single place
#' where the stopping quantities are computed and the four rules cannot drift
#' apart; [n01_should_stop()] is a thin dispatch on top of it. The weights are
#' the normalized Boltzmann weights of [n01_weights()], built from the pattern
#' distances of [n01_distance()], and they are recomputed from the response
#' history on every call, so a test is fully described by its two vectors
#' `responses` and `administered`. The function is deterministic, draws no
#' random numbers and works on an uncalibrated bank in the default NPC frame.
#'
#' @param bank An `n01_bank`, typically from [n01_bank()]. The NPC frame reads
#'   `bank$irp`, the `J x 2^K` 0/1 conjunctive ideal response, so every bank is
#'   usable; the GNPC frame reads `bank$eta_w`, a `J x 2^K` numeric matrix in
#'   `[0, 1]` whose columns follow the pattern table `bank$ks` (see
#'   [cdcat_patterns()]). Any other object raises "`bank` must be an
#'   n01_bank."; a bank with `eta_w = NULL` is accepted until the GNPC frame is
#'   requested.
#' @param responses Observed responses on the answered items: a numeric vector
#'   of length `length(administered)`, entry `i` being the 0/1 response to item
#'   `administered[i]`. It enters only through the distance, so it decides how
#'   the weights are spread, not which items are read. `numeric(0)` is allowed
#'   when nothing has been answered. The validation of [n01_distance()] is
#'   passed through unchanged: a length mismatch with `administered`, an `NA`,
#'   or a value other than 0 and 1 raises an error.
#' @param administered Indices of the items already answered: an integer vector
#'   of length `length(responses)`, entries in `1..J`, in the same order as
#'   `responses`. It selects the rows of the reference matrix that build the
#'   distance. `integer(0)` means "no item answered yet" and yields uniform
#'   weights. An `NA`, a 0, a negative index or an index above `bank$J` raises
#'   "`administered` item indices are out of range."; a repeated index is not
#'   detected and counts twice.
#' @param frame Reference frame, matched with [match.arg()]: `"npc"` (default)
#'   uses the 0/1 `bank$irp` with absolute gaps, `"gnpc"` uses the continuous
#'   `bank$eta_w` with squared gaps. Unique prefixes are accepted and the
#'   comparison is case-sensitive. The frame changes the weights and therefore
#'   all three numbers, but `ndbi` always averages the 0/1 `bank$irp`, never
#'   `bank$eta_w`, so the index keeps its meaning across frames even though its
#'   value moves. `"gnpc"` on a bank with `eta_w = NULL` raises the calibration
#'   error of [n01_distance()] instead of falling back to `"npc"`; any other
#'   string raises the `match.arg()` error.
#'
#' @return A named numeric vector of length 3, names `first`, `second` and
#'   `ndbi`, with no class and no print method:
#'   \describe{
#'     \item{`first`}{numeric in `(0, 1)`: the largest normalized pattern
#'       weight, that is the share of the modal attribute pattern.}
#'     \item{`second`}{numeric in `[0, first]`: the second largest normalized
#'       weight. It is positive in practice because all \eqn{2^K} weights are
#'       positive; it is 0 only if the runner-up underflows, which needs a
#'       distance gap of hundreds of items.}
#'     \item{`ndbi`}{numeric in `[0, 0.25]`: the largest
#'       \eqn{p_j (1 - p_j)} over the items of the bank, with \eqn{p_j} the
#'       weight-expected ideal response of item \eqn{j}. It is not restricted
#'       to the items not yet administered.}
#'   }
#'   The three entries satisfy `first + second <= 1` and `first >= second`;
#'   `ndbi` is not part of that sum and is on another scale. Names are always
#'   present, so `sh[["first"]]` is safe; the vector itself has no class.
#'
#' @details
#' Write \eqn{A} for `administered`, \eqn{x_j} for the response to item
#' \eqn{j}, \eqn{r_{ja}} for the reference value of item \eqn{j} under pattern
#' \eqn{a} and \eqn{d_a} for the distance of [n01_distance()],
#' \deqn{d_a = \sum_{j \in A} |r_{ja} - x_j| \quad \mathrm{or} \quad
#'   d_a = \sum_{j \in A} (r_{ja} - x_j)^2,}
#' with absolute gaps in the NPC frame and squared gaps in the GNPC frame. The
#' normalized weight, the two shares and the index are
#' \deqn{w_a = \frac{\exp(-d_a)}{\sum_{b=1}^{2^K} \exp(-d_b)}, \qquad
#'   w_{(1)} \ge w_{(2)} \ge \ldots \ \mathrm{sorted},}
#' \deqn{p_j = \sum_{a=1}^{2^K} w_a \, \mathrm{irp}_{ja}, \qquad
#'   \mathrm{ndbi} = \max_{j=1,\ldots,J} p_j (1 - p_j),}
#' so `first` is \eqn{w_{(1)}}, `second` is \eqn{w_{(2)}} and `ndbi` is the
#' largest index over the whole bank. The exponent is shifted by
#' \eqn{\min_b d_b} before normalizing, which cancels in the ratio and only
#' prevents overflow.
#'
#' Three conventions matter for reading the numbers:
#' \itemize{
#'   \item the weights are distance-based shares, not Bayesian posterior
#'     probabilities. They are not normalized by the number of answered items,
#'     so with informative items they concentrate as the test grows, and a
#'     threshold such as `first >= 0.8` is a convention rather than a
#'     posterior statement;
#'   \item `ndbi` is maximized over every item of the bank, administered items
#'     included; the nonparametric polytomous module of the package restricts
#'     the maximum to the items not yet administered. Here an answered item can
#'     therefore keep `ndbi` high, and a caller who wants a remaining-items
#'     index must mask the items itself;
#'   \item `frame` moves the weights and therefore all three numbers. `ndbi`
#'     nevertheless always averages the 0/1 ideal response, never `eta_w`, so
#'     the index keeps one meaning across frames; `first` and `second` are on
#'     the weight scale and concentrate at different rates in the two frames.
#' }
#' Boundaries: with no answered item every distance is 0, all weights equal
#' \eqn{1/2^K}, so `first` and `second` both equal \eqn{2^{-K}} and `ndbi` is
#' \eqn{\max_j 2^{-|K_j|}(1 - 2^{-|K_j|})}, which is 0.25 for a bank that
#' contains a single-attribute item. For \eqn{K = 1} the bank has two patterns,
#' so `first + second = 1` and `ndbi = first x second`. When every item has
#' been answered nothing changes in the formula: the same weights are used and
#' `ndbi` may stay positive.
#'
#' The call stops when `bank` is not an `n01_bank`, when `frame = "gnpc"` is
#' requested without `eta_w`, when `responses` and `administered` differ in
#' length, when a response is `NA` or not 0/1, or when `administered` contains
#' `NA` or an index outside `1..J`. Cost is one distance,
#' \eqn{O(|A| 2^K)}, plus a sort of length \eqn{2^K} and \eqn{O(J 2^K)} for
#' the \eqn{p_j}: about 0.3 ms at `J = 150`, `K = 5` and ten answered items,
#' and nothing is cached between calls.
#'
#' @references
#' Li, J., Zheng, H., & Kang, C. (2022). Termination rules for variable-length
#' nonparametric cognitive diagnostic adaptive testing.
#' \emph{Journal of Jiangxi Normal University (Natural Science Edition)},
#' 46(6), 617--625.
#'
#' Li, J., & Zheng, H. (2024). Non-parametric CD-CAT item selection strategy
#' and termination rules based on binary search algorithm.
#'
#' @seealso [n01_distance()] and [n01_weights()] for the two ingredients;
#'   [n01_stop_mdrm()], [n01_stop_drdsm()] and [n01_stop_ndbi()] for the rules
#'   that consume the three numbers; [n01_should_stop()] for the decision;
#'   [n01_select()] and [n01_index()] for the selection indices built on the
#'   same weights.
#' @family n01 termination
#'
#' @examples
#' ## ---- 1) the three numbers of a partial test
#' Q    <- rbind(c(1, 0), c(0, 1), c(1, 1))
#' bank <- n01_bank(Q)
#' sh   <- n01_shares(bank, c(1, 1), 1:2)
#' round(sh, 4)                    # first 0.5344, second 0.1966, ndbi 0.2488
#' sh[["first"]] + sh[["second"]] <= 1    # TRUE
#'
#' ## ---- 2) no answer yet: uniform weights, NDBI at its maximum here
#' n01_shares(bank, numeric(0), integer(0))    # 0.25 0.25 0.25
#'
#' ## ---- 3) more evidence concentrates the weights
#' round(n01_shares(bank, c(1, 1, 1), 1:3), 4) # the mass moves to pattern 11
#'
#' ## ---- 4) the GNPC frame reweights; NDBI still averages irp
#' eta <- rbind(c(0.1, 0.8, 0.1, 0.8),
#'              c(0.1, 0.1, 0.7, 0.7),
#'              c(0.1, 0.3, 0.4, 0.9))
#' bg  <- n01_bank(Q, eta_w = eta)
#' round(n01_shares(bg, c(1, 1), 1:2, frame = "gnpc"), 4)
#' ## a different `first`, and an `ndbi` built from the same irp
#' round(n01_shares(bank, c(1, 1), 1:2), 4)
#'
#' ## ---- 5) the documented errors
#' tryCatch(n01_shares(bank, c(1, 1), 1:2, frame = "gnpc"),
#'          error = function(e) conditionMessage(e))
#' tryCatch(n01_shares(bank, 1, 1:2),
#'          error = function(e) conditionMessage(e))
#' tryCatch(n01_shares(bank, 1, 9L),
#'          error = function(e) conditionMessage(e))
#' @export
n01_shares <- function(bank, responses, administered,
                       frame = c("npc", "gnpc")) {
  frame <- match.arg(frame)
  d <- n01_distance(bank, responses, administered, frame = frame)
  u <- exp(min(d) - d)
  w <- u / sum(u)
  srt <- sort(unname(w), decreasing = TRUE)
  second <- if (length(srt) > 1L) srt[2] else 0
  p_j <- as.numeric(bank$irp %*% w)
  c(first = srt[1], second = second, ndbi = max(p_j * (1 - p_j)))
}


#' Decide whether the current test should stop
#'
#' Applies one of the four termination rules of the dichotomous nonparametric
#' 0/1 module to a possibly incomplete test and returns a single logical value.
#' It is the only function [n01_run()] calls to end a test, so the class check,
#' the `max_length` cap and the per-rule dispatch all live here. The decision
#' order is fixed: the class of `stop` is checked first, then the cap, then the
#' fixed-length count, then the guard that refuses to stop before the first
#' item, and only then the three dynamic rules, which read the indices of
#' [n01_shares()]. The function is deterministic, draws no random numbers and
#' works on an uncalibrated bank in the NPC frame.
#'
#' @param stop A termination rule created by [n01_stop_fixed()],
#'   [n01_stop_mdrm()], [n01_stop_drdsm()] or [n01_stop_ndbi()]. Any other
#'   object, including `NULL` and a plain list with a plausible `type`, raises
#'   "`stop` must come from `n01_stop_*()`.". A rule object built by hand and
#'   carrying an unknown `type` passes the class check but raises "Unknown
#'   termination rule." below the cap, while the cap alone can still return
#'   `TRUE` for it.
#' @param bank An `n01_bank`, normally the one being administered. The three
#'   dynamic rules pass it to [n01_shares()], which needs `irp` and, under
#'   `frame = "gnpc"`, `eta_w`; a fixed-length rule returns before inspecting
#'   it, so for a fixed rule a non-bank object is not detected. A bank without
#'   `eta_w` under `frame = "gnpc"` raises the calibration error of
#'   [n01_distance()] instead of falling back to `"npc"`.
#' @param responses Observed responses, a numeric vector aligned with
#'   `administered`: entry `i` is the 0/1 response to item `administered[i]`.
#'   Read only by the dynamic rules; a fixed-length rule ignores it entirely.
#'   `numeric(0)` is allowed and describes the state before the first item. The
#'   validation lives in [n01_distance()]: a length mismatch with
#'   `administered`, an `NA`, or a value other than 0 and 1 raises an error.
#' @param administered Item indices already administered: an integer vector
#'   with entries in `1..J`. Only its length is used by a fixed-length rule;
#'   the dynamic rules forward it to [n01_shares()], which selects the rows of
#'   the reference matrix with it. `integer(0)` is allowed and means "no item
#'   answered yet"; an `NA` or an index outside `1..J` raises an error as soon
#'   as a dynamic rule is evaluated.
#' @param n_administered Number of items answered, used by the cap and by the
#'   fixed-length count. A single non-negative integer, default
#'   `length(administered)`, which is what [n01_run()] relies on. It is not
#'   validated against `administered` and it never reaches the distance, so in
#'   a hand-written loop it must be kept equal to `length(administered)`.
#'   Passing a smaller value mixes two states; passing a value at or above
#'   `stop$max_length` returns `TRUE` whatever the responses are; `0` makes
#'   every dynamic rule return `FALSE` without touching the bank.
#' @param frame Reference frame used by the dynamic rules, matched with
#'   [match.arg()]: `"npc"` (default) reads the 0/1 `irp`, `"gnpc"` the
#'   calibrated `eta_w`. Unique prefixes are accepted and the comparison is
#'   case-sensitive. The string is matched even for a fixed-length rule, so an
#'   invalid value raises the `match.arg()` error before the early return,
#'   although the frame itself has no effect on a fixed length.
#'
#' @return A single logical scalar, `TRUE` when the test should stop and
#'   `FALSE` otherwise; never `NA`, `NULL` or a vector, and with no
#'   attributes. Its value per rule is
#'   \describe{
#'     \item{fixed}{`n_administered >= stop$length`; the cap check is redundant
#'       because the two fields are equal.}
#'     \item{mdrm}{`TRUE` when the cap is reached, otherwise
#'       `first >= stop$t1`.}
#'     \item{drdsm}{`TRUE` when the cap is reached, otherwise
#'       `first >= stop$t1 && second <= stop$t2`.}
#'     \item{ndbi}{`TRUE` when the cap is reached, otherwise
#'       `first >= stop$t1 && ndbi <= stop$t2`.}
#'   }
#'   All comparisons are non-strict, so a value exactly on a threshold stops
#'   the test, the NDBI threshold included.
#'
#' @details
#' Write \eqn{n} for `n_administered`, and \eqn{w_{(1)} \ge w_{(2)}} for the
#' two heaviest weights of [n01_shares()] on the answered items. The decisions,
#' in the order they are evaluated, are
#' \deqn{n \ge \mathrm{cap}, \qquad n \ge \mathrm{length}\ (\mathrm{fixed}),}
#' and, below the cap and with \eqn{n \ge 1},
#' \deqn{w_{(1)} \ge \mathrm{t1}\ (\mathrm{MDRM}), \qquad
#'   w_{(1)} \ge \mathrm{t1},\ w_{(2)} \le \mathrm{t2}\ (\mathrm{DRDSM}),}
#' \deqn{w_{(1)} \ge \mathrm{t1} \quad \mathrm{and} \quad \mathrm{NDBI} \le
#'   \mathrm{t2} \quad (\mathrm{NDBI}),}
#' where \eqn{\mathrm{cap}} is `stop$max_length` and \eqn{\mathrm{length}} is
#' `stop$length`. The cap is unconditional: it stops a test even when the
#' rule's own condition is false, which is why [n01_run()] warns when
#' `max_length > bank$J` (the bank then becomes the effective cap and the rule
#' may never fire).
#'
#' Boundary situations:
#' \itemize{
#'   \item with nothing answered every dynamic rule returns `FALSE` before the
#'     weights are computed, so a `t1` at or below \eqn{1/2^K} cannot end a test
#'     with zero items when this function is called directly; [n01_run()]
#'     administers the first item before asking, so a run never ends empty;
#'   \item a fixed-length rule reads no bank and no response and uses only the
#'     number of answered items; a test with `length = 0` is impossible because
#'     the constructor rejects it;
#'   \item the cap is evaluated against `n_administered`, not against
#'     `length(administered)`, so the two must agree in a hand-written loop;
#'   \item the three dynamic rules need at least one answered item and a bank
#'     with the reference matrix of the chosen frame, so a wrong `bank` or a
#'     missing `eta_w` surfaces only when such a rule is actually evaluated.
#' }
#' The call stops when `stop` is not an `n01_stop`, when `frame` is not a value
#' of `match.arg()`, and, through [n01_shares()], when the bank class is wrong,
#' `eta_w` is missing under `"gnpc"`, the responses do not match the
#' administered items, or an item index is outside `1..J`. Cost is O(1) for a
#' fixed-length rule and \eqn{O(J 2^K)} for a dynamic rule below its cap, the
#' distance dominating.
#'
#' @references
#' Li, J., Zheng, H., & Kang, C. (2022). Termination rules for variable-length
#' nonparametric cognitive diagnostic adaptive testing.
#' \emph{Journal of Jiangxi Normal University (Natural Science Edition)},
#' 46(6), 617--625.
#'
#' Li, J., & Zheng, H. (2024). Non-parametric CD-CAT item selection strategy
#' and termination rules based on binary search algorithm.
#'
#' @seealso [n01_stop_fixed()], [n01_stop_mdrm()], [n01_stop_drdsm()] and
#'   [n01_stop_ndbi()] for the rules; [n01_shares()] for the numbers being
#'   compared; [n01_run()] for the main loop that calls this function after
#'   every item; [n01_indices()] for the accuracy and length summaries of a
#'   finished run.
#' @family n01 termination
#'
#' @examples
#' ## ---- 1) a fixed rule counts administered items
#' Q    <- rbind(c(1, 0), c(0, 1), c(1, 1))
#' bank <- n01_bank(Q)
#' st   <- n01_stop_fixed(2)
#' n01_should_stop(st, bank, 1, 1)                   # FALSE: one item
#' n01_should_stop(st, bank, c(1, 0), 1:2)           # TRUE: two items
#' n01_should_stop(st, bank, numeric(0), integer(0)) # FALSE: empty test
#'
#' ## ---- 2) the three dynamic rules on one and the same state
#' n01_shares(bank, c(1, 1), 1:2)   # first 0.5344, second 0.1966, ndbi 0.2488
#' n01_should_stop(n01_stop_mdrm(0.5), bank, c(1, 1), 1:2)          # TRUE
#' n01_should_stop(n01_stop_drdsm(0.5, 0.1), bank, c(1, 1), 1:2)    # FALSE
#' n01_should_stop(n01_stop_ndbi(0.5, 0.25), bank, c(1, 1), 1:2)    # TRUE
#'
#' ## ---- 3) the cap wins, and n_administered overrides the vector length
#' n01_should_stop(n01_stop_mdrm(0.999, max_length = 2), bank,
#'                 c(1, 1), 1:2)                     # TRUE: cap reached
#' n01_should_stop(n01_stop_mdrm(0.999), bank, c(1, 1), 1:2,
#'                 n_administered = 50)              # TRUE: past the cap
#' n01_should_stop(n01_stop_mdrm(0), bank, numeric(0), integer(0))
#' ## FALSE: nothing answered yet, although t1 = 0
#' tryCatch(n01_should_stop(list(type = "fixed", length = 2), bank, 1, 1),
#'          error = function(e) conditionMessage(e))
#'
#' \donttest{
#' ## ---- 4) two dynamic rules on one data set: lengths and accuracy
#' Q2  <- n01_gen_Q(K = 3, J = 20, seed = 1)
#' d   <- n01_gen_data(Q2, N = 40, model = "DINA", gs.parm = c(0.2, 0.1),
#'                     seed = 2)
#' b   <- n01_bank(Q2)
#' a1  <- n01_run(b, d$dat, selection = "NPS", estimator = "npc",
#'                termination = n01_stop_mdrm(0.8, 20),
#'                truth = d$attribute, seed = 3)
#' a2  <- n01_run(b, d$dat, selection = "NPS", estimator = "npc",
#'                termination = n01_stop_drdsm(0.8, 0.1, 20),
#'                truth = d$attribute, seed = 3)
#' c(mean(a1$test_length), mean(a2$test_length))
#' c(n01_indices(a1)[["PMR"]], n01_indices(a2)[["PMR"]])
#' }
#' @export
n01_should_stop <- function(stop, bank, responses, administered,
                            n_administered = length(administered),
                            frame = c("npc", "gnpc")) {
  if (!inherits(stop, "n01_stop")) {
    .cdcat_abort("`stop` must come from ",
                 "`n01_stop_*()`.")
  }
  frame <- match.arg(frame)
  if (n_administered >= stop$max_length) return(TRUE)
  if (identical(stop$type, "fixed")) return(n_administered >= stop$length)
  if (n_administered < 1L) return(FALSE)

  sh <- n01_shares(bank, responses, administered, frame = frame)
  switch(stop$type,
         mdrm  = sh[["first"]] >= stop$t1,
         drdsm = sh[["first"]] >= stop$t1 && sh[["second"]] <= stop$t2,
         ndbi  = sh[["first"]] >= stop$t1 && sh[["ndbi"]] <= stop$t2,
         .cdcat_abort("Unknown termination rule."))
}


#' @export
print.n01_stop <- function(x, ...) {
  cat("<n01_stop>  ")
  if (identical(x$type, "fixed")) {
    cat("Fixed:", x$length, "items\n")
  } else if (identical(x$type, "mdrm")) {
    cat("MDRM: d_1st >=", x$t1, "(max length", x$max_length, "items)\n")
  } else if (identical(x$type, "drdsm")) {
    cat("DRDSM: d_1st >=", x$t1, "and d_2nd <=", x$t2,
        "(max length", x$max_length, "items)\n")
  } else {
    cat("NDBI: d_1st >=", x$t1, "and NDBI <=", x$t2,
        "(max length", x$max_length, "items)\n")
  }
  invisible(x)
}
