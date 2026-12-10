# =============================================================================
#                   termination rules for polytomous CAT
# -----------------------------------------------------------------------------
#
#   fixed(n)                  fixed length
#   mdrm(t1, max_length)      largest pattern posterior share >= t1
#   drdsm(t1, t2, max_length) largest share >= t1 and second largest <= t2
#
# Polytomous NDBI definition: p_j = E_w[ P(X_j >= 1 | alpha) ] (probability of scoring above zero),
#
# =============================================================================


#' Stop after a fixed number of items
#'
#' Builds the fixed-length termination rule of a polytomously scored CD-CAT and
#' returns the object that [ppoly_run()] and [ppoly_should_stop()] understand.
#' The length counts administered items, not score points: a three-category item
#' occupies one position whatever score it earns. This is the default rule of
#' [ppoly_run()], so a call that does not name a rule administers 20 items,
#' provided the bank holds at least 20. It is also the only rule that accepts an
#' item quota, because a quota describes how a fixed-length test is composed.
#' The rule is deterministic and consumes no random numbers.
#'
#' @param length Test length. A single positive whole number, `20` by default,
#'   coerced to integer. It is the number of items to administer, not the number
#'   of score points: `length = 2` on a bank of three-category items yields two
#'   items and at most four score points. It can never exceed the bank size --
#'   [ppoly_run()] raises an error when `length > bank$J` instead of truncating
#'   the test -- and when `quota` is used, `sum(quota)` must equal it. Zero, a
#'   negative value, a non-whole number such as `2.5`, `NA`, a character value
#'   or a vector of length other than one raises an error.
#'
#' @return An object of class `ppoly_stop`, a list with elements:
#'   \describe{
#'     \item{`type`}{character scalar, always `"fixed"`; [ppoly_run()] and
#'       [ppoly_should_stop()] dispatch on it.}
#'     \item{`length`}{integer scalar, the validated argument.}
#'     \item{`max_length`}{integer scalar, equal to `length`; every rule stores
#'       a hard cap in this slot, so the two fields agree for a fixed rule.}
#'   }
#'   `print()` shows the type on one line, `Fixed length: n` on the next, and
#'   returns the object invisibly.
#'
#' @details
#' With \eqn{n} the number of administered items the stop condition is
#' \deqn{n \ge \mathrm{length},}
#' evaluated by [ppoly_should_stop()] before the bank or the responses are
#' touched, so a fixed rule never inspects either. Because `max_length` is set
#' equal to `length`, the rule has no "at most" reading: it stops on the item
#' that reaches the target and cannot stop earlier. A cap belongs to a dynamic
#' rule such as [ppoly_stop_mdrm()].
#'
#' Three couplings are worth knowing:
#' \itemize{
#'   \item this is the only type that accepts `quota` in [ppoly_run()]; asking
#'     for a quota with any other rule raises an error before the first
#'     examinee is processed, and `sum(quota)` must equal `length`;
#'   \item `length = 1` is legal and yields a one-item test, so the pattern
#'     estimate then rests on a single response;
#'   \item `length > bank$J` is refused rather than shortened, and the message
#'     names both numbers.
#' }
#' Cost is O(1) per decision and the object is a three-element list.
#'
#' @references
#' Gao, X., Wang, D., Cai, Y., & Tu, D. (2019). Cognitive diagnostic
#' computerized adaptive testing for polytomously scored items.
#' \emph{Journal of Classification}, 37(3), 709--729.
#' \doi{10.1007/s00357-019-09357-x}
#'
#' @seealso [ppoly_stop_mdrm()] for a threshold rule with a cap;
#'   [ppoly_should_stop()] for the decision itself; [ppoly_run()] for the main
#'   loop and its `quota` argument; the dichotomous parametric module and the
#'   polytomous nonparametric module for the same rule in the other modules.
#' @family ppoly termination
#'
#' @examples
#' ## ---- 1) the rule object and its two length slots
#' st <- ppoly_stop_fixed(5)
#' st
#' c(length = st$length, max_length = st$max_length)   # 5 5
#'
#' ## ---- 2) the count is items, not score points
#' Qc <- rbind(c(1, 1, 1, 0), c(1, 2, 0, 1),
#'             c(2, 1, 1, 0), c(2, 2, 1, 1))
#' mk <- function(s1, s2) rbind("0" = 1 - s1, "1" = s1 * (1 - s2),
#'                              "2" = s1 * s2)
#' bank <- ppoly_bank(Qc, list(mk(c(0.1, 0.9, 0.1, 0.9),
#'                                c(0.1, 0.1, 0.9, 0.9)),
#'                             mk(c(0.2, 0.8, 0.2, 0.8),
#'                                c(0.3, 0.3, 0.7, 0.7))))
#' st <- ppoly_stop_fixed(2)
#' ppoly_should_stop(st, bank, 2, 1)            # FALSE: one item answered
#' ppoly_should_stop(st, bank, c(2, 1), 1:2)    # TRUE: two items answered
#' sum(bank$max_score[1:2])                     # 4 score points in 2 items
#'
#' \donttest{
#' ## ---- 3) a length beyond the bank is refused, not truncated
#' tryCatch(ppoly_run(bank, matrix(1, 2, 2), termination = ppoly_stop_fixed(9)),
#'          error = function(e) conditionMessage(e))
#'
#' ## ---- 4) a quota needs a fixed rule and must sum to the length
#' Qc6   <- ppoly_gen_Qc(J = 12, K = 3, seed = 1)
#' cp6   <- ppoly_make_parms(Qc6, quality = "HD", seed = 2)
#' bank6 <- ppoly_bank_from_parms(Qc6, model = "GDINA", catprob.parm = cp6)
#' d6    <- ppoly_gen_data(Qc6, N = 60, model = "GDINA",
#'                         catprob.parm = cp6, seed = 3)
#' q   <- c("3" = 6)
#' out <- ppoly_run(bank6, d6$dat, termination = ppoly_stop_fixed(sum(q)),
#'                  quota = q, truth = d6$attribute, seed = 4)
#' out$quota_used[1, ]             # 6: all six items have 3 categories
#' tryCatch(ppoly_run(bank6, d6$dat, termination = ppoly_stop_mdrm(0.8, 6),
#'                    quota = q, seed = 5),
#'          error = function(e) conditionMessage(e))
#' }
#' @export
ppoly_stop_fixed <- function(length = 20L) {
  structure(list(type = "fixed",
                 length = .ppoly_check_count(length, "length"),
                 max_length = .ppoly_check_count(length, "length")),
            class = "ppoly_stop")
}


#' Stop when one attribute pattern dominates the posterior
#'
#' Builds a maximum-distance-ratio (MDRM) rule: after every administered item
#' the posterior distribution over the \eqn{2^K} attribute patterns is
#' recomputed by [ppoly_post()] from the category probabilities in
#' `bank$probs`, and the test stops as soon as the largest posterior probability
#' reaches `t1`. The weights are genuine posterior probabilities of a parametric
#' model, so `t1` is a statement about the posterior, not about a distance; the
#' polytomous nonparametric module applies the same kind of threshold to
#' distance-based weights instead, and the two numbers are not interchangeable.
#' The rule also has a hard cap, `max_length`, checked before the threshold.
#'
#' A typical value of `t1` is 0.8, meaning the modal pattern holds most of the
#' posterior mass; smaller values stop earlier. Unlike [ppoly_stop_drdsm()] the
#' rule ignores the runner-up, and unlike [ppoly_stop_ndbi()] it ignores how much
#' information the remaining items still carry.
#'
#' @param t1 Threshold on the largest posterior probability. A single numeric
#'   scalar in `[1e-8, 1]`, default `0.8`. The rule fires when the largest
#'   posterior probability is at least `t1`, so a smaller value stops earlier
#'   and `t1 = 1` can only be met by a degenerate posterior; an exact zero is
#'   rejected by the validator. `NA`, a non-numeric value such as `"0.8"`, a
#'   vector, or a value outside the interval raises an error naming `t1` and the
#'   accepted interval.
#' @param max_length Hard cap on test length. A single positive whole number,
#'   default `30`, coerced to integer. It is checked before the threshold, so
#'   the test stops once `max_length` items have been administered even if the
#'   posterior is still flat. [ppoly_run()] warns when `max_length` exceeds
#'   `bank$J`, because the bank then becomes the effective cap; zero, a negative
#'   value, a non-whole number or `NA` raises an error.
#'
#' @return An object of class `ppoly_stop`, a list with elements:
#'   \describe{
#'     \item{`type`}{character scalar, always `"mdrm"`; [ppoly_run()] and
#'       [ppoly_should_stop()] dispatch on it.}
#'     \item{`t1`}{numeric scalar, the validated threshold.}
#'     \item{`max_length`}{integer scalar, the validated cap.}
#'   }
#'   `print()` shows the type, `Parameters: t1=0.8` and `Max length: 30`, and
#'   returns the object invisibly.
#'
#' @details
#' Write \eqn{Y_t} for the responses to the first \eqn{t} items and
#' \eqn{\pi(\alpha_c \mid Y_t)} for the posterior probability of pattern
#' \eqn{\alpha_c}, computed by [ppoly_post()] as
#' \deqn{\pi(\alpha_c \mid Y_t) \propto \prod_{j \in A_t}
#'   P(X_j = y_j \mid \alpha_c),}
#' with \eqn{A_t} the administered items, \eqn{y_j} the observed score and
#' \eqn{P(X_j = y \mid \alpha)} row \eqn{y + 1} of `bank$probs[[j]]`; a uniform
#' prior is used, since [ppoly_should_stop()] cannot pass one. The rule stops
#' after \eqn{t} items when
#' \deqn{\max_{c=1}^{2^K} \pi(\alpha_c \mid Y_t) \ge \mathrm{t1},}
#' or when \eqn{t \ge} `max_length`, whichever comes first.
#'
#' Interpretation and traps:
#' \itemize{
#'   \item the quantity thresholded is a probability in `[0, 1]`, so `t1 = 0.8`
#'     reads "the modal pattern has posterior 0.8 or more";
#'   \item a polytomous item contributes its full category likelihood rather
#'     than a dichotomized right/wrong one, so the posterior can concentrate
#'     with fewer items than in a dichotomous test of the same length;
#'   \item on an empty test the posterior is uniform, so
#'     \eqn{\max_c \pi = 1/2^K} and any `t1` at or below that value stops with
#'     zero items when [ppoly_should_stop()] is called directly; [ppoly_run()]
#'     always administers the first item before asking;
#'   \item once `max_length` is reached the threshold is not consulted.
#' }
#' Cost is one call to [ppoly_shares()] per decision, that is one posterior pass
#' over the answered items plus a sort of length \eqn{2^K}.
#'
#' @references
#' de la Torre, J. (2011). The generalized DINA model framework.
#' \emph{Psychometrika}, 76(2), 179--199. \doi{10.1007/s11336-011-9207-7}
#'
#' Gao, X., Wang, D., Cai, Y., & Tu, D. (2019). Cognitive diagnostic
#' \emph{Journal of Classification}, 37(3), 709--729.
#' \doi{10.1007/s00357-019-09357-x}
#' \emph{Journal of Classification}. \doi{10.1007/s00357-019-09357-x}
#'
#' @seealso [ppoly_stop_drdsm()] for the rule that also constrains the
#'   runner-up; [ppoly_stop_ndbi()] for the information-based alternative;
#'   [ppoly_shares()] for the number being thresholded; [ppoly_post()] for the
#'   posterior; [ppoly_run()] for the main loop; the dichotomous parametric
#'   module for the same rule with two response categories.
#' @family ppoly termination
#'
#' @examples
#' ## ---- 1) the rule object
#' mdrm <- ppoly_stop_mdrm(t1 = 0.8, max_length = 10)
#' mdrm                                   # type, threshold, cap
#' mdrm$t1                                # 0.8
#'
#' ## ---- 2) the threshold applies to the largest posterior probability
#' Qc <- ppoly_gen_Qc(J = 12, K = 3, seed = 1)     # 3 categories per item
#' cp <- ppoly_make_parms(Qc, quality = "HD", seed = 2)
#' bank <- ppoly_bank_from_parms(Qc, model = "GDINA", catprob.parm = cp)
#' d <- ppoly_gen_data(Qc, N = 60, model = "GDINA", catprob.parm = cp,
#'                     seed = 3)
#' resp <- d$dat[1, 1:2]                   # examinee 1, items 1 and 2
#' ppoly_shares(bank, resp, 1:2)           # first 0.797, second 0.113
#' ppoly_should_stop(ppoly_stop_mdrm(0.7), bank, resp, 1:2)    # TRUE
#' ppoly_should_stop(ppoly_stop_mdrm(0.8), bank, resp, 1:2)    # FALSE
#'
#' ## ---- 3) the cap is checked before the threshold
#' ppoly_should_stop(ppoly_stop_mdrm(1, max_length = 2), bank, resp, 1:2)
#' ## yes, although t1 = 1 can never be reached
#' ## an empty test has a uniform posterior of 1 / 2^K = 0.125
#' ppoly_should_stop(ppoly_stop_mdrm(0.1), bank, integer(0), integer(0))
#'
#' \donttest{
#' ## ---- 4) a full run: lengths vary between the first item and the cap
#' out <- ppoly_run(bank, d$dat, selection = "PWKL",
#'                  termination = ppoly_stop_mdrm(0.8, 10),
#'                  truth = d$attribute, seed = 5)
#' range(out$test_length)                 # 2 to 10 with this seed
#' round(mean(out$test_length), 2)        # 3.23 items on average
#' }
#' @export
ppoly_stop_mdrm <- function(t1 = 0.8, max_length = 30L) {
  structure(list(type = "mdrm", t1 = .ppoly_check_prob(t1, "t1"),
                 max_length = .ppoly_check_count(max_length, "max_length")),
            class = "ppoly_stop")
}


#' Stop when the top posterior also dominates the runner-up
#'
#' Builds a distance-ratio dual-standard (DRDSM) rule: the test stops when the
#' largest posterior probability over the \eqn{2^K} attribute patterns reaches
#' `t1` **and** the second largest is at or below `t2`. The second condition
#' keeps a test running while two attribute patterns are still plausible, which
#' the single-threshold rule of [ppoly_stop_mdrm()] would already stop. Both
#' numbers are read from [ppoly_shares()], that is from the posterior produced by
#' [ppoly_post()] with the category probabilities of the bank, and `max_length`
#' caps the test whatever the two thresholds say.
#'
#' The pair of thresholds describes two different mistakes: `t1` guards against
#' stopping while the posterior is flat, `t2` against stopping while a close
#' competitor is still alive. Small `t2` is strict and large `t2` is permissive,
#' the opposite direction from the NDBI threshold of [ppoly_stop_ndbi()].
#'
#' @param t1 Threshold on the largest posterior probability. A single numeric
#'   scalar in `[1e-8, 1]`, default `0.8`. The test stops only if the largest
#'   posterior probability is at least `t1`, so smaller values stop earlier and
#'   an exact zero is rejected by the validator. `NA`, a non-numeric value, a
#'   vector, or a value outside the interval raises an error.
#' @param t2 Threshold on the second largest posterior probability. A single
#'   numeric scalar in `[1e-8, 1]`, default `0.1`. The runner-up must be at most
#'   `t2`, i.e. effectively ruled out. Because zero is rejected, an exact zero
#'   cannot be demanded; use a very small positive value such as `0.01` instead.
#'   `t2 = 1` makes the second condition vacuous. `NA`, a non-numeric value, a
#'   vector, or a value outside the interval raises an error naming `t2`.
#' @param max_length Hard cap on test length. A single positive whole number,
#'   default `30`, coerced to integer. It is checked before both thresholds, so
#'   a test never runs past it even when the posterior stays split.
#'   [ppoly_run()] warns when `max_length` exceeds `bank$J`, because the bank
#'   then becomes the effective cap; zero, a negative value, a non-whole number
#'   or `NA` raises an error.
#'
#' @return An object of class `ppoly_stop`, a list with elements:
#'   \describe{
#'     \item{`type`}{character scalar, always `"drdsm"`; [ppoly_run()] and
#'       [ppoly_should_stop()] dispatch on it.}
#'     \item{`t1`}{numeric scalar, the threshold on the largest posterior
#'       probability.}
#'     \item{`t2`}{numeric scalar, the threshold on the second largest posterior
#'       probability.}
#'     \item{`max_length`}{integer scalar, the validated cap.}
#'   }
#'   `print()` shows the type, `Parameters: t1=0.8, t2=0.1` and
#'   `Max length: 30`, and returns the object invisibly.
#'
#' @details
#' With \eqn{\pi_c} the posterior probability of pattern \eqn{\alpha_c} and
#' \eqn{\pi_{(1)} \ge \pi_{(2)} \ge \ldots} its values in decreasing order, the
#' rule stops after \eqn{t} items when
#' \deqn{\pi_{(1)} \ge \mathrm{t1} \qquad \mathrm{and} \qquad
#'   \pi_{(2)} \le \mathrm{t2},}
#' or when \eqn{t \ge} `max_length`. Since the posterior sums to one,
#' \eqn{\pi_{(1)} \ge t_1} already implies \eqn{\pi_{(2)} \le 1 - t_1}, so
#' whenever `t1 + t2 >= 1` the second condition is implied by the first and the
#' rule becomes observationally identical to [ppoly_stop_mdrm()]. The defaults
#' 0.8 and 0.1 keep it binding.
#'
#' Edge cases:
#' \itemize{
#'   \item on an empty test the posterior is uniform, so
#'     \eqn{\pi_{(1)} = \pi_{(2)} = 1/2^K}; the rule can then stop with zero
#'     items when [ppoly_should_stop()] is called directly, provided `t1` admits
#'     \eqn{1/2^K} and `t2` does not exclude it;
#'   \item a `t2` at or above `1 - t1` makes the second condition vacuous, so
#'     the rule fires exactly when MDRM would; a `t2` below every attainable
#'     runner-up makes it never fire below the cap;
#'   \item once `max_length` is reached neither threshold is consulted.
#' }
#' Cost is one call to [ppoly_shares()] per decision, i.e. one posterior pass
#' plus a sort of length \eqn{2^K}.
#'
#' @references
#' \emph{Journal of Classification}, 37(3), 709--729.
#' \doi{10.1007/s00357-019-09357-x}
#' computerized adaptive testing for polytomously scored items.
#' \emph{Journal of Classification}. \doi{10.1007/s00357-019-09357-x}
#'
#' @seealso [ppoly_stop_mdrm()] for the single-threshold rule;
#'   [ppoly_stop_ndbi()] for the information-based rule; [ppoly_shares()] for
#'   `first` and `second`; [ppoly_should_stop()] for the decision; the
#'   polytomous nonparametric module for the same rule on distance-based
#'   weights.
#' @family ppoly termination
#'
#' @examples
#' ## ---- 1) the rule object
#' drdsm <- ppoly_stop_drdsm(t1 = 0.8, t2 = 0.1, max_length = 10)
#' drdsm
#' c(t1 = drdsm$t1, t2 = drdsm$t2)          # 0.8 0.1
#'
#' ## ---- 2) the runner-up condition delays stopping
#' Qc <- ppoly_gen_Qc(J = 12, K = 3, seed = 1)
#' cp <- ppoly_make_parms(Qc, quality = "HD", seed = 2)
#' bank <- ppoly_bank_from_parms(Qc, model = "GDINA", catprob.parm = cp)
#' d <- ppoly_gen_data(Qc, N = 60, model = "GDINA", catprob.parm = cp,
#'                     seed = 3)
#' resp <- d$dat[1, 1:2]                    # examinee 1, items 1 and 2
#' ppoly_shares(bank, resp, 1:2)            # first 0.797, second 0.113
#' ppoly_should_stop(ppoly_stop_drdsm(0.7, 0.2), bank, resp, 1:2)   # TRUE
#' ppoly_should_stop(ppoly_stop_drdsm(0.7, 0.05), bank, resp, 1:2)  # FALSE
#' ppoly_should_stop(ppoly_stop_mdrm(0.7), bank, resp, 1:2)         # TRUE
#'
#' ## ---- 3) a loose t2 makes the two rules agree
#' ppoly_should_stop(ppoly_stop_drdsm(0.8, 0.9), bank, resp, 1:2)   # FALSE
#' ppoly_should_stop(ppoly_stop_mdrm(0.8), bank, resp, 1:2)         # FALSE
#'
#' \donttest{
#' ## ---- 4) t2 = 0 cannot be demanded: the validator floors it at 1e-8
#' tryCatch(ppoly_stop_drdsm(0.8, 0),
#'          error = function(e) conditionMessage(e))
#' ## a full run: the runner-up condition keeps tests a little longer
#' for (s in list(ppoly_stop_mdrm(0.8, 10),
#'                ppoly_stop_drdsm(0.8, 0.1, 10),
#'                ppoly_stop_drdsm(0.8, 0.01, 10))) {
#'   o <- ppoly_run(bank, d$dat, "PWKL", s, truth = d$attribute, seed = 5)
#'   cat(s$type, round(mean(o$test_length), 2), "\n")
#' }
#' }
#' @export
ppoly_stop_drdsm <- function(t1 = 0.8, t2 = 0.1, max_length = 30L) {
  structure(list(type = "drdsm",
                 t1 = .ppoly_check_prob(t1, "t1"),
                 t2 = .ppoly_check_prob(t2, "t2"),
                 max_length = .ppoly_check_count(max_length, "max_length")),
            class = "ppoly_stop")
}


#' Stop when no remaining item can still change the estimate
#'
#' Builds an NDBI rule: the test stops when the largest posterior probability
#' has reached `min_weight` **and** the largest \eqn{p_j (1 - p_j)} among the
#' items not yet administered is below `tau`. Here \eqn{p_j} is the
#' posterior-predictive probability that item \eqn{j} scores at least one point,
#' so \eqn{p_j (1 - p_j)} is largest when the item is a coin flip for the current
#' posterior and falls towards zero for items that are almost certainly failed
#' or almost certainly mastered. The rule therefore asks a different question
#' from [ppoly_stop_mdrm()]: not "is one pattern already dominant?" but "could
#' another item still change the decision?".
#'
#' All three quantities come from [ppoly_shares()], i.e. from the posterior of
#' [ppoly_post()] built on the category probabilities of the bank. `tau` means
#' the same thing as its counterpart in the polytomous nonparametric module,
#' because both define \eqn{p_j} as the expected probability of a non-zero
#' score.
#'
#' @param tau Upper bound on the NDBI index. A single numeric scalar in `[0, 1]`,
#'   default `0.2`. The NDBI condition is a strict inequality, so a larger `tau`
#'   stops earlier and `tau = 0` can never be met (NDBI is non-negative), which
#'   disables the condition and leaves only `min_weight` and `max_length`.
#'   Because \eqn{p(1-p) \le 0.25}, any `tau` above 0.25 fires as soon as the
#'   weight gate is open; the accepted interval is wider than the useful one.
#'   `NA`, a non-numeric value, a vector, or a value outside `[0, 1]` raises an
#'   error naming `tau`.
#' @param min_weight Lower bound on the largest posterior probability. A single
#'   numeric scalar in `[0, 1]`, default `0.5`. The NDBI condition is checked
#'   only after the modal pattern has reached this posterior probability; `0`
#'   gives a pure NDBI rule, and `1` can only be met by a degenerate posterior,
#'   so a test with `min_weight = 1` is normally ended by `max_length` alone.
#'   `NA`, a non-numeric value, a vector, or a value outside `[0, 1]` raises an
#'   error naming `min_weight`.
#' @param max_length Hard cap on test length. A single positive whole number,
#'   default `30`, coerced to integer. It is checked before either condition, so
#'   a test never runs past it. [ppoly_run()] warns when `max_length` exceeds
#'   `bank$J`, because the bank then becomes the effective cap; zero, a negative
#'   value, a non-whole number or `NA` raises an error.
#'
#' @return An object of class `ppoly_stop`, a list with elements:
#'   \describe{
#'     \item{`type`}{character scalar, always `"ndbi"`.}
#'     \item{`tau`}{numeric scalar, the validated NDBI upper bound.}
#'     \item{`min_weight`}{numeric scalar, the validated posterior floor.}
#'     \item{`max_length`}{integer scalar, the validated cap.}
#'   }
#'   `print()` shows the type, `Parameters: tau=0.2, min_weight=0.5` and
#'   `Max length: 30`, and returns the object invisibly.
#'
#' @details
#' Let \eqn{A_t} be the set of administered items and \eqn{\pi_c} the posterior
#' probability of pattern \eqn{\alpha_c}. The index is
#' \deqn{p_j = \sum_{c=1}^{2^K} \pi_c \, P(X_j \ge 1 \mid \alpha_c), \qquad
#'   \mathrm{NDBI} = \max_{j \notin A_t} p_j (1 - p_j),}
#' and the rule stops after \eqn{t} items when
#' \deqn{\max_c \pi_c \ge \mathrm{min\_weight} \qquad \mathrm{and} \qquad
#'   \mathrm{NDBI} < \mathrm{tau},}
#' or when \eqn{t \ge} `max_length`. Since
#' \eqn{P(X_j \ge 1 \mid \alpha) = 1 - P(X_j = 0 \mid \alpha)} is the first row
#' of `bank$probs[[j]]` subtracted from one, \eqn{p_j} is a probability in
#' `[0, 1]` and the index lies in `[0, 0.25]`. That probability is precomputed in
#' the bank as `bank$above`, and it is the polytomous analogue of the probability
#' of a correct answer used by the sequential model of Ma and de la Torre
#' (2016).
#'
#' Interpretation and traps:
#' \itemize{
#'   \item NDBI lies in \eqn{[0, 0.25]}; with the default `tau = 0.2` every
#'     remaining item must have \eqn{p_j < 0.276} or \eqn{p_j > 0.724}, i.e. be
#'     nearly certain to be failed or nearly certain to be passed;
#'   \item the comparison is strict, so `NDBI == tau` does not stop the test and
#'     `tau = 0` never fires;
#'   \item the posterior changes as well as the set of remaining items, so NDBI
#'     need not fall monotonically from one item to the next;
#'   \item when every item has been administered the maximization is over an
#'     empty set and NDBI is 0, so the rule fires as soon as `min_weight` is
#'     met; [ppoly_run()] normally reaches its bank limit first.
#' }
#' Cost is one call to [ppoly_shares()] per decision, i.e. one posterior pass
#' plus \eqn{O(J 2^K)} for the \eqn{p_j}.
#'
#' \emph{Journal of Classification}, 37(3), 709--729.
#' \doi{10.1007/s00357-019-09357-x}
#' Gao, X., Wang, D., Cai, Y., & Tu, D. (2019). Cognitive diagnostic
#' computerized adaptive testing for polytomously scored items.
#' \emph{Journal of Classification}. \doi{10.1007/s00357-019-09357-x}
#'
#' Ma, W., & de la Torre, J. (2016). A sequential cognitive diagnosis model for
#' polytomous responses. \emph{British Journal of Mathematical and Statistical
#' Psychology}. \doi{10.1111/bmsp.12070}
#'
#' @seealso [ppoly_stop_mdrm()] and [ppoly_stop_drdsm()] for the weight-only
#'   rules; [ppoly_shares()] for `first` and `ndbi`; [ppoly_should_stop()] for
#'   the decision; the dichotomous parametric module and the polytomous
#'   nonparametric module for the same index in the other modules.
#' @family ppoly termination
#'
#' @examples
#' ## ---- 1) the rule object
#' ndbi <- ppoly_stop_ndbi(tau = 0.2, min_weight = 0.5, max_length = 10)
#' ndbi
#' c(tau = ndbi$tau, min_weight = ndbi$min_weight)   # 0.2 0.5
#'
#' ## ---- 2) both conditions are needed
#' Qc <- ppoly_gen_Qc(J = 12, K = 3, seed = 1)
#' cp <- ppoly_make_parms(Qc, quality = "HD", seed = 2)
#' bank <- ppoly_bank_from_parms(Qc, model = "GDINA", catprob.parm = cp)
#' d <- ppoly_gen_data(Qc, N = 60, model = "GDINA", catprob.parm = cp,
#'                     seed = 3)
#' resp <- d$dat[1, 1:2]
#' ppoly_shares(bank, resp, 1:2)      # first 0.797, second 0.113, ndbi 0.175
#' ppoly_should_stop(ppoly_stop_ndbi(0.2, 0.5), bank, resp, 1:2)   # TRUE
#' ppoly_should_stop(ppoly_stop_ndbi(0.2, 0.99), bank, resp, 1:2)  # FALSE
#' ppoly_should_stop(ppoly_stop_ndbi(0.1, 0.5), bank, resp, 1:2)   # FALSE
#'
#' ## ---- 3) the two degenerate settings
#' ## tau = 0 disables the NDBI condition: NDBI is never below zero
#' ppoly_should_stop(ppoly_stop_ndbi(0, 0.5), bank, resp, 1:2)     # FALSE
#' ## min_weight = 0 is the pure NDBI rule
#' ppoly_should_stop(ppoly_stop_ndbi(0.2, 0), bank, resp, 1:2)     # TRUE
#'
#' \donttest{
#' ## ---- 4) a full run, and the effect of the threshold
#' run <- function(tau) ppoly_run(bank, d$dat, "PWKL",
#'                                ppoly_stop_ndbi(tau, 0.5, 10),
#'                                truth = d$attribute, seed = 5)
#' range(run(0.2)$test_length)      # 2 4: the rule fires early on this bank
#' range(run(0.05)$test_length)     # 10 10: every test reaches the cap
#' }
#' @export
ppoly_stop_ndbi <- function(tau = 0.2, min_weight = 0.5, max_length = 30L) {
  structure(list(type = "ndbi",
                 tau = .ppoly_check_prob(tau, "tau", 0),
                 min_weight = .ppoly_check_prob(min_weight, "min_weight", 0),
                 max_length = .ppoly_check_count(max_length, "max_length")),
            class = "ppoly_stop")
}


#' @export
print.ppoly_stop <- function(x, ...) {
  cat("<ppoly_stop>", x$type, "\n")
  if (x$type == "fixed") {
    cat("  Fixed length:", x$length, "\n")
  } else {
    cat("  Parameters:",
        paste(names(x)[!names(x) %in% c("type", "max_length")],
              unlist(x[!names(x) %in% c("type", "max_length")]),
              sep = "=", collapse = ", "), "\n")
    cat("  Max length:", x$max_length, "\n")
  }
  invisible(x)
}


#' Compute the three quantities the termination rules compare
#'
#' Returns, for a possibly incomplete polytomous test, the largest and the
#' second largest posterior probability over the \eqn{2^K} attribute patterns
#' and the NDBI index of the remaining items. Every termination rule in this
#' module is a comparison against one of these three numbers, so this function is
#' the single place where the stopping quantities are computed and the four rules
#' stay consistent. The posterior is rebuilt from the responses on every call by
#' [ppoly_post()], which keeps the state of a test down to the two vectors
#' `responses` and `administered`; no calibration, no cached state and no random
#' numbers are involved.
#'
#' @param bank A `ppoly_bank`, typically from [ppoly_bank()],
#'   [ppoly_bank_from_parms()] or [ppoly_fit()]. It must carry the item
#'   probabilities `probs`, `max_score`, `J` and the pattern table `patterns`;
#'   every bank built by one of those functions does. An object of another class
#'   raises an error.
#' @param responses Observed scores of the answered items: an integer vector of
#'   length `length(administered)` and in the same order, with element `i` in
#'   `0..bank$max_score[administered[i]]`. Values are coerced with
#'   [as.integer()], so a non-integer score is truncated rather than rejected.
#'   `integer(0)` is allowed and describes the state before the first item. A
#'   length mismatch, an item index outside `1..J` or a score outside its range
#'   raises an error that names the offending item and its range.
#' @param administered Item indices already administered: an integer vector with
#'   entries in `1..J`, normally distinct and in administration order, which also
#'   fixes the order expected in `responses`. Items not listed are treated as
#'   unanswered and are exactly the items the NDBI maximization runs over, so
#'   omitting an answered item changes `ndbi` but not `first` or `second`.
#'   `integer(0)` is allowed; an out-of-range index raises an error.
#'
#' @return A named numeric vector of length 3, with names `first`, `second` and
#'   `ndbi`, always in that order:
#'   \describe{
#'     \item{`first`}{largest posterior probability, in `(0, 1]`; the share of
#'       the modal attribute pattern.}
#'     \item{`second`}{second largest posterior probability, in `[0, first]`;
#'       it equals `first` when two patterns are tied, and it is 0 only when the
#'       posterior has a single positive entry.}
#'     \item{`ndbi`}{`max_j p_j (1 - p_j)` over the items not in `administered`,
#'       in `[0, 0.25]`; exactly 0 when every item has been administered.}
#'   }
#'   The vector has no class, no attributes and no print method, and
#'   `first + second <= 1` because the posterior sums to one.
#'
#' @details
#' Write \eqn{A_t} for the \eqn{t} administered items and \eqn{y_j} for the
#' observed score of item \eqn{j}. The posterior returned by [ppoly_post()] is
#' \deqn{\pi_c = \frac{L_c}{\sum_{m=1}^{2^K} L_m}, \qquad
#'   L_c = \prod_{j \in A_t} P(X_j = y_j \mid \alpha_c),}
#' where \eqn{P(X_j = y \mid \alpha)} is row \eqn{y + 1} of `bank$probs[[j]]` and
#' the prior is uniform. The first two components are the two leading order
#' statistics of \eqn{\pi},
#' \deqn{\pi_{(1)} = \max_{c=1}^{2^K} \pi_c,}
#' and \eqn{\pi_{(2)}} is the next value in decreasing order, i.e. the runner-up
#' itself rather than a ratio to `first`; when the two leading values are tied,
#' `second` equals `first`.
#'
#' The NDBI component asks how much a further item could still separate the
#' patterns. With \eqn{P(X_j \ge 1 \mid \alpha)} the probability of a non-zero
#' score,
#' \deqn{p_j = \sum_{c=1}^{2^K} \pi_c \, P(X_j \ge 1 \mid \alpha_c)
#'   = 1 - \sum_{c=1}^{2^K} \pi_c \, P(X_j = 0 \mid \alpha_c),}
#' \deqn{\mathrm{NDBI} = \max_{j \notin A_t} p_j (1 - p_j).}
#' Because the sequential ideal score of item \eqn{j} is at least one exactly
#' when its first step is completed, \eqn{p_j} is the posterior-predictive
#' probability of a non-zero score, the polytomous analogue of the probability of
#' a correct answer (Ma & de la Torre, 2016); the bank stores
#' \eqn{P(X_j \ge 1 \mid \alpha_c)} in `bank$above`. Since
#' \eqn{p (1 - p) \le 0.25}, so does `ndbi`.
#'
#' Three conventions are worth knowing:
#' \itemize{
#'   \item the weights are posterior probabilities of a parametric model, not
#'     distance-based shares; thresholds such as `t1 = 0.8` therefore have a
#'     posterior reading here, unlike in the polytomous nonparametric module;
#'   \item with no administered item the posterior is uniform,
#'     \eqn{\pi_c = 1/2^K}, so `first` and `second` are both \eqn{1/2^K} and
#'     `ndbi` is the maximum over the whole bank (0.25 when some item has
#'     \eqn{p_j = 0.5} under the uniform prior);
#'   \item once every item has been administered the maximization is over an
#'     empty set and `ndbi` is 0; `first` and `second` are still defined.
#' }
#' `ndbi` need not fall monotonically as the test grows: the posterior moves as
#' well as the set of remaining items. Cost is one posterior pass over the
#' answered items plus \eqn{O(J 2^K)} for the \eqn{p_j}, i.e. O(J 2^K) for short
#' tests.
#'
#' @references
#' de la Torre, J. (2011). The generalized DINA model framework.
#' \emph{Journal of Classification}, 37(3), 709--729.
#' \doi{10.1007/s00357-019-09357-x}
#'
#' Gao, X., Wang, D., Cai, Y., & Tu, D. (2019). Cognitive diagnostic
#' computerized adaptive testing for polytomously scored items.
#' \emph{Journal of Classification}. \doi{10.1007/s00357-019-09357-x}
#'
#' Ma, W., & de la Torre, J. (2016). A sequential cognitive diagnosis model for
#' polytomous responses. \emph{British Journal of Mathematical and Statistical
#' Psychology}. \doi{10.1111/bmsp.12070}
#'
#' @seealso [ppoly_post()] for the posterior behind `first` and `second`;
#'   [ppoly_stop_mdrm()], [ppoly_stop_drdsm()] and [ppoly_stop_ndbi()] for the
#'   rules that consume the three numbers; [ppoly_should_stop()] for the
#'   decision; [ppoly_bank()] for the object this function reads.
#' @family ppoly termination
#'
#' @examples
#' ## ---- 1) one polytomous response already determines all three numbers
#' Qc <- ppoly_gen_Qc(J = 12, K = 3, seed = 1)      # 3 categories per item
#' cp <- ppoly_make_parms(Qc, quality = "HD", seed = 2)
#' bank <- ppoly_bank_from_parms(Qc, model = "GDINA", catprob.parm = cp)
#' d <- ppoly_gen_data(Qc, N = 60, model = "GDINA", catprob.parm = cp,
#'                     seed = 3)
#' sh1 <- ppoly_shares(bank, responses = d$dat[1, 1], administered = 1)
#' sh1                     # 0.416 0.416 0.249: two patterns are tied
#' isTRUE(all.equal(sh1[["first"]], sh1[["second"]]))      # TRUE
#' sh1[["ndbi"]] <= 0.25                                   # TRUE
#'
#' ## ---- 2) more evidence concentrates the posterior and lowers the NDBI
#' ppoly_shares(bank, d$dat[1, 1:2], 1:2)   # 0.797 / 0.113 / 0.175
#' ppoly_shares(bank, d$dat[1, 1:4], 1:4)   # 0.972 / 0.019 / 0.128
#' ppoly_shares(bank, d$dat[1, ], 1:12)     # 0.997 / 0.002 / 0.000
#'
#' ## ---- 3) the two ends of a test
#' ## no item answered: a uniform posterior over 2^K = 8 patterns
#' ppoly_shares(bank, integer(0), integer(0))              # 0.125 0.125 0.250
#' ## every item answered: nothing left to maximize over
#' ppoly_shares(bank, d$dat[1, ], 1:12)[["ndbi"]]          # 0
#'
#' \donttest{
#' ## ---- 4) the input is validated
#' tryCatch(ppoly_shares(list(), 1, 1), error = function(e) conditionMessage(e))
#' tryCatch(ppoly_shares(bank, 9, 1), error = function(e) conditionMessage(e))
#' tryCatch(ppoly_shares(bank, c(1, 0), 1),
#'          error = function(e) conditionMessage(e))
#' }
#' @export
ppoly_shares <- function(bank, responses, administered) {
  if (!inherits(bank, "ppoly_bank")) {
    .cdcat_abort("`bank` must be a ppoly_bank.")
  }
  administered <- as.integer(administered)
  responses    <- as.integer(responses)
  .ppoly_check_resp(bank, administered, responses)

  post <- ppoly_post(bank, responses, administered)
  srt  <- sort(post, decreasing = TRUE)

  ## Probability of scoring above zero for the remaining items
  remain <- setdiff(seq_len(bank$J), administered)
  ndbi <- 0
  if (length(remain)) {
    pj <- vapply(remain, function(j) {
      m <- bank$max_score[j]
      above <- colSums(bank$probs[[j]][seq_len(m + 1L)[-1L], , drop = FALSE])
      sum(post * above)
    }, numeric(1))
    ndbi <- max(pj * (1 - pj))
  }

  c(first  = srt[1],
    second = if (length(srt) > 1L) srt[2] else 0,
    ndbi   = ndbi)
}


#' Decide whether the current test should stop
#'
#' Applies one of the four `ppoly_stop` rules to a possibly incomplete
#' polytomous test and returns a single logical value. It is the only function
#' [ppoly_run()] calls to end a test, so the class check, the `max_length` cap
#' and the per-rule dispatch all live here and the four rules cannot drift apart.
#' The fixed-length rule is answered from the number of administered items alone;
#' for the three dynamic rules the cap is tested before [ppoly_shares()] is
#' called, and the rule's own thresholds are applied only below the cap. The
#' function is deterministic and consumes no random numbers.
#'
#' @param stop A termination rule created by [ppoly_stop_fixed()],
#'   [ppoly_stop_mdrm()], [ppoly_stop_drdsm()] or [ppoly_stop_ndbi()]. An object
#'   of another class raises an error naming these constructors; `NULL` is not
#'   accepted either. The four `type` values are the only supported ones.
#' @param bank A `ppoly_bank`, normally the one being administered. The three
#'   dynamic rules pass it to [ppoly_shares()], which needs `probs`, `max_score`
#'   and `patterns`. A fixed rule returns before the bank is inspected, so for a
#'   fixed rule only `administered` matters and `bank` may be anything.
#' @param responses Observed scores, an integer vector aligned with
#'   `administered`, with element `i` in `0..bank$max_score[administered[i]]`.
#'   Read only by the dynamic rules, which forward it to [ppoly_shares()]; a
#'   fixed rule ignores it entirely. `integer(0)` is allowed and describes the
#'   state before the first item.
#' @param administered Item indices already administered, an integer vector with
#'   entries in `1..J`. Only its length is used by a fixed rule; the dynamic
#'   rules forward it to [ppoly_shares()], which validates the entries and
#'   treats unlisted items as unanswered. `integer(0)` is allowed; a dynamic rule
#'   may then return `TRUE` if its thresholds admit the uniform empty-test
#'   posterior.
#'
#' @return A single logical scalar, `TRUE` when the test should stop and `FALSE`
#'   otherwise; never `NA`, and the value has no attributes. Which rule was
#'   applied determines what was compared:
#'   \describe{
#'     \item{fixed}{`length(administered) >= stop$length`, nothing else.}
#'     \item{mdrm}{`TRUE` when the cap is reached, otherwise
#'       `first >= stop$t1`.}
#'     \item{drdsm}{`TRUE` when the cap is reached, otherwise
#'       `first >= stop$t1 && second <= stop$t2`.}
#'     \item{ndbi}{`TRUE` when the cap is reached, otherwise
#'       `first >= stop$min_weight && ndbi < stop$tau`.}
#'   }
#'   Every comparison except the NDBI one is non-strict; the NDBI condition is a
#'   strict inequality, so `ndbi == tau` keeps the test running.
#'
#' @details
#' The four rules are, with \eqn{n} the number of administered items,
#' \eqn{\pi_{(1)}} and \eqn{\pi_{(2)}} the two largest posterior probabilities
#' and NDBI the index returned by [ppoly_shares()],
#' \deqn{\mathrm{fixed}: \quad n \ge \mathrm{length},}
#' \deqn{\mathrm{mdrm}: \quad n \ge \mathrm{max\_length} \quad \mathrm{or}
#'   \quad \pi_{(1)} \ge \mathrm{t1},}
#' \deqn{\mathrm{drdsm}: \quad n \ge \mathrm{max\_length} \quad \mathrm{or}
#'   \quad \pi_{(1)} \ge \mathrm{t1} \quad \mathrm{and} \quad
#'   \pi_{(2)} \le \mathrm{t2},}
#' \deqn{\mathrm{ndbi}: \quad n \ge \mathrm{max\_length} \quad \mathrm{or}
#'   \quad \pi_{(1)} \ge \mathrm{min\_weight} \quad \mathrm{and} \quad
#'   \mathrm{NDBI} < \mathrm{tau}.}
#' The cap is therefore an alternative, not a modifier: once it is reached the
#' rule fires whatever its own thresholds say.
#'
#' The decision order is fixed and matters:
#' \enumerate{
#'   \item the class of `stop` is checked first, so a rule object from another
#'     constructor family is rejected instead of being half-understood;
#'   \item a `"fixed"` rule is answered from the count of administered items and
#'     returns without touching the bank or the responses;
#'   \item for the three dynamic rules the cap is tested next, so `max_length`
#'     always wins: a dynamic rule cannot overrun it even when its own condition
#'     is false. This is also why [ppoly_run()] warns when
#'     `max_length > bank$J`, since the bank then becomes the effective cap;
#'   \item only below the cap is [ppoly_shares()] called and the rule's
#'     thresholds applied.
#' }
#' Two boundary situations follow from the definitions in [ppoly_shares()]:
#' \itemize{
#'   \item with no administered item the posterior is uniform, so
#'     `first = 1/2^K`; for example `ppoly_stop_mdrm(0.1)` on a three-attribute
#'     bank returns `TRUE` for an empty test when called directly.
#'     [ppoly_run()] administers the first item before asking, so this only
#'     affects hand-written loops;
#'   \item `ndbi` is 0 once every item has been administered, so an NDBI rule
#'     fires as soon as `min_weight` is met. [ppoly_run()] normally stops at the
#'     bank limit instead.
#' }
#' Only the four types above are supported, which keeps the thresholds
#' comparable with the dichotomous modules. The dynamic rules inherit the
#' validation of [ppoly_shares()], so a length mismatch between `responses` and
#' `administered`, an item index outside `1..J` or a score outside its item's
#' range raises an error from there, and an unrecognized `type` on a hand-built
#' object raises an "unknown termination type" error. Cost is O(1) for a fixed
#' rule and one [ppoly_shares()] call, i.e. O(J 2^K), for a dynamic rule below
#' \emph{Journal of Classification}, 37(3), 709--729.
#' \doi{10.1007/s00357-019-09357-x}
#'
#' @references
#' Gao, X., Wang, D., Cai, Y., & Tu, D. (2019). Cognitive diagnostic
#' computerized adaptive testing for polytomously scored items.
#' \emph{Journal of Classification}. \doi{10.1007/s00357-019-09357-x}
#'
#' @seealso [ppoly_stop_fixed()], [ppoly_stop_mdrm()], [ppoly_stop_drdsm()] and
#'   [ppoly_stop_ndbi()] for the rules; [ppoly_shares()] for the numbers being
#'   compared; [ppoly_run()] for the main loop that calls this function after
#'   every item; the polytomous nonparametric module for the same dispatcher on
#'   a nonparametric bank.
#' @family ppoly termination
#'
#' @examples
#' ## ---- 1) a fixed rule counts administered items
#' Qc <- rbind(c(1, 1, 1, 0), c(1, 2, 0, 1),
#'             c(2, 1, 1, 0), c(2, 2, 1, 1))
#' mk <- function(s1, s2) rbind("0" = 1 - s1, "1" = s1 * (1 - s2),
#'                              "2" = s1 * s2)
#' bank <- ppoly_bank(Qc, list(mk(c(0.1, 0.9, 0.1, 0.9),
#'                                c(0.1, 0.1, 0.9, 0.9)),
#'                             mk(c(0.2, 0.8, 0.2, 0.8),
#'                                c(0.3, 0.3, 0.7, 0.7))))
#' ppoly_should_stop(ppoly_stop_fixed(2), bank, 2, 1)            # FALSE
#' ppoly_should_stop(ppoly_stop_fixed(2), bank, c(2, 1), 1:2)    # TRUE
#'
#' ## ---- 2) a dynamic rule: the threshold, then the cap
#' ppoly_should_stop(ppoly_stop_mdrm(0.9), bank, c(2, 2), 1:2)    # TRUE
#' ppoly_should_stop(ppoly_stop_mdrm(0.99), bank, c(2, 2), 1:2)   # FALSE
#' ppoly_should_stop(ppoly_stop_mdrm(1, max_length = 2), bank, c(2, 2), 1:2)
#' ## the last one is TRUE: the cap is checked before the unreachable t1 = 1
#'
#' ## ---- 3) four rules, one state: only the thresholds differ
#' rules <- list(fixed = ppoly_stop_fixed(3),
#'               mdrm  = ppoly_stop_mdrm(0.9),
#'               drdsm = ppoly_stop_drdsm(0.9, 0.01),
#'               ndbi  = ppoly_stop_ndbi(0.2, 0.99))
#' vapply(rules, ppoly_should_stop, logical(1), bank = bank,
#'        responses = c(2, 2), administered = 1:2)   # F T F F
#'
#' \donttest{
#' ## ---- 4) inputs that are refused
#' tryCatch(ppoly_should_stop(list(type = "fixed", length = 2), bank, 2, 1),
#'          error = function(e) conditionMessage(e))
#' ## "`stop` must be created by ppoly_stop_*()."
#' ## the dynamic rules validate what they forward
#' tryCatch(ppoly_should_stop(ppoly_stop_mdrm(0.8), bank, c(2, 2, 2), 1:2),
#'          error = function(e) conditionMessage(e))
#' ## "`administered` and `responses` must have the same length."
#'
#' ## ---- 5) the decision is the only exit of a run
#' Qc2   <- ppoly_gen_Qc(J = 12, K = 3, seed = 1)
#' cp2   <- ppoly_make_parms(Qc2, quality = "HD", seed = 2)
#' bank2 <- ppoly_bank_from_parms(Qc2, model = "GDINA", catprob.parm = cp2)
#' d2    <- ppoly_gen_data(Qc2, N = 60, model = "GDINA",
#'                         catprob.parm = cp2, seed = 3)
#' stops <- list(ppoly_stop_fixed(8), ppoly_stop_mdrm(0.8, 10),
#'               ppoly_stop_drdsm(0.8, 0.1, 10), ppoly_stop_ndbi(0.2, 0.5, 10))
#' runs  <- lapply(stops, function(s) ppoly_run(bank2, d2$dat, "PWKL", s,
#'                                              truth = d2$attribute, seed = 5))
#' round(vapply(runs, function(o) mean(o$test_length), numeric(1)), 2)
#' ## 8.00 3.23 3.85 2.35: fixed is longest, NDBI shortest
#' }
#' @export
ppoly_should_stop <- function(stop, bank, responses, administered) {
  if (!inherits(stop, "ppoly_stop")) {
    .cdcat_abort("`stop` must be created by ppoly_stop_*().")
  }
  n <- length(administered)
  if (identical(stop$type, "fixed")) return(n >= stop$length)
  if (n >= stop$max_length) return(TRUE)

  sh <- ppoly_shares(bank, responses, administered)
  switch(stop$type,
         mdrm  = sh[["first"]] >= stop$t1,
         drdsm = sh[["first"]] >= stop$t1 && sh[["second"]] <= stop$t2,
         ndbi  = sh[["first"]] >= stop$min_weight && sh[["ndbi"]] < stop$tau,
         .cdcat_abort("Unknown termination type."))
}


# -----------------------------------------------------------------------------

#' Validate a probability-like scalar
#'
#' Checks that `x` is a single number in `[min, 1]` and returns it as a double,
#' so the four constructors can rely on their fields having a known type and
#' range. The lower bound is `1e-8` for the two ratio thresholds, which must be
#' strictly positive, and 0 for the NDBI thresholds, which are allowed to reach
#' their bound. `NA`, a non-numeric value such as `"0.8"`, a vector of length
#' other than one, and a value below `min` or above 1 all raise an error that
#' names the argument through `name` and quotes the accepted interval.
#' @noRd
.ppoly_check_prob <- function(x, name, min = 1e-8) {
  if (!is.numeric(x) || length(x) != 1L || is.na(x) || x < min || x > 1) {
    .cdcat_abort("`", name, "` must be in [", min, ", 1].")
  }
  as.numeric(x)
}
