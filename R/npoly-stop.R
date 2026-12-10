# =============================================================================
#                   termination rules for npoly
# -----------------------------------------------------------------------------
#   fixed(n)                  fixed length
#   mdrm(t1, max_length)      largest weight >= t1
#   drdsm(t1, t2, max_length) largest >= t1 and second largest <= t2
#
#
# NDBI's p_j uses scheme B (consistent with ppoly):
#   p_j = sum_c w_c * 1{ IRP_j(c) >= 1 } = sum_c w_c * eta^(c)_{j,1}(c)
#
# =============================================================================


#' Stop after a fixed number of items
#'
#' Builds the termination rule of a fixed-length test and returns an object that
#' [npoly_run()] and [npoly_should_stop()] understand. The length counts
#' administered items, not score points: a three-category item occupies one
#' position whatever score it earns. This is the default rule of [npoly_run()],
#' so a call that does not name a rule administers 20 items, provided the bank
#' holds at least 20. The rule is deterministic and consumes no random numbers.
#'
#' @param length Test length. A single positive whole number, `20` by default,
#'   coerced to integer. It is the number of items to administer, not the number
#'   of score points, and it can never exceed the bank size: [npoly_run()]
#'   raises an error when `length > bank$J` instead of truncating the test.
#'   Zero, a negative value, a non-whole number, `NA` or a vector of length
#'   other than one raises an error.
#'
#' @return An object of class `npoly_stop`, a list with elements:
#'   \describe{
#'     \item{`type`}{character scalar, always `"fixed"`; [npoly_run()] uses it
#'       to select the stopping branch.}
#'     \item{`length`}{integer scalar, the validated argument.}
#'     \item{`max_length`}{integer scalar, equal to `length`; every rule stores
#'       a hard cap in this slot, so the two fields agree for a fixed rule.}
#'   }
#'   The object has a `print()` method that shows the type and the fixed length
#'   and returns the object invisibly.
#'
#' @details
#' The rule is the plain count `length(administered) >= stop$length`; it never
#' looks at responses, at the weights of [npoly_shares()] or at the bank. This
#' is why a fixed-length test has the same length for every examinee and why
#' accuracy curves plotted against test length are directly comparable across
#' conditions.
#'
#' Because `max_length` is set equal to `length`, a fixed rule has no "at most"
#' reading: it stops on the item that reaches the target and cannot stop
#' earlier. If a cap is what is wanted, use a dynamic rule with
#' `max_length = ...`, for example [npoly_stop_mdrm()].
#'
#' Two boundary cases are worth knowing:
#' \itemize{
#'   \item `length = 1` is legal and yields a one-item test; the pattern
#'     estimate is then based on a single response.
#'   \item `length > bank$J` is rejected by [npoly_run()] before any examinee is
#'     processed, so an impossible request fails loudly rather than being
#'     silently shortened.
#' }
#' Cost is O(1) per decision and the object is a three-element list.
#'
#' @references
#' Li, J., Zheng, H., Kang, C., & Zeng, L. (2023). An efficient non-parametric
#' item selection method for polytomous scoring CD-CAT. \emph{CE-JEME}, 4(4),
#' Article 5. \doi{10.59863/INDP7038}
#'
#' @seealso [npoly_stop_mdrm()] for a threshold rule with a cap;
#'   [npoly_should_stop()] for the decision itself; [npoly_run()] for the main
#'   loop that consumes the object; the parametric module's fixed-length rule and
#'   the dichotomous module's fixed-length rule for the same rule in the other modules.
#' @family npoly termination
#'
#' @examples
#' ## ---- 1) the default rule of npoly_run(): 20 items
#' npoly_stop_fixed()
#' npoly_stop_fixed(5)$length          # 5
#'
#' ## ---- 2) a fixed rule needs only the number of administered items
#' Qc <- rbind(c(1, 1, 1, 0), c(1, 2, 0, 1),
#'             c(2, 1, 0, 1), c(2, 2, 1, 1))
#' bank <- npoly_bank(Qc)
#' stop <- npoly_stop_fixed(2)
#' npoly_should_stop(stop, bank, 1, 1)            # FALSE: one item answered
#' npoly_should_stop(stop, bank, c(1, 0), 1:2)    # TRUE: two items answered
#'
#' \donttest{
#' ## ---- 3) a length longer than the bank is rejected, not truncated
#' tryCatch(npoly_run(bank, matrix(1, 2, 2), termination = npoly_stop_fixed(5)),
#'          error = function(e) conditionMessage(e))
#' }
#' @export
npoly_stop_fixed <- function(length = 20L) {
  structure(list(type = "fixed",
                 length = .npoly_count(length, "length"),
                 max_length = .npoly_count(length, "length")),
            class = "npoly_stop")
}


#' Stop when the largest pattern weight reaches a threshold
#'
#' Builds a maximum-distance-ratio (MDRM) rule: after each item the normalized
#' distance weights over the `2^K` attribute patterns are computed by
#' [npoly_shares()], and the test stops as soon as the largest weight reaches
#' `t1`. The weights come from the Manhattan distance of [npoly_distance()], so
#' the rule works on a bank that has never been calibrated (`frame = "ed"`).
#' The rule also has a hard cap, `max_length`, checked before the threshold.
#'
#' A typical value of `t1` is 0.8, meaning that the modal pattern carries most
#' of the weight; smaller values stop earlier. Unlike [npoly_stop_drdsm()] the
#' rule ignores the second largest weight, and unlike [npoly_stop_ndbi()] it
#' ignores how much information the remaining items still carry.
#'
#' @param t1 Threshold on the largest pattern weight. A single numeric scalar
#'   in `[1e-8, 1]`, default `0.8`. The test stops once the largest weight is at
#'   least `t1`, so a smaller value stops earlier and a larger value stops
#'   later. Zero is rejected by the validator; for a rule without a weight gate
#'   use [npoly_stop_ndbi()] with `min_weight = 0`. `NA`, a vector, or a value
#'   outside the interval raises an error.
#' @param max_length Hard cap on test length. A single positive whole number,
#'   default `30`, coerced to integer. It is checked before the threshold, so
#'   the test stops when the number of administered items reaches `max_length`
#'   even if the largest weight is still below `t1`. [npoly_run()] warns when
#'   `max_length` exceeds `bank$J`, because the bank then becomes the effective
#'   cap. Zero, a negative value, a non-whole number or `NA` raises an error.
#'
#' @return An object of class `npoly_stop`, a list with elements:
#'   \describe{
#'     \item{`type`}{character scalar, always `"mdrm"`; [npoly_run()] and
#'       [npoly_should_stop()] dispatch on it.}
#'     \item{`t1`}{numeric scalar, the validated threshold.}
#'     \item{`max_length`}{integer scalar, the validated cap.}
#'   }
#'   The object has a `print()` method that shows the type, `t1` and the cap,
#'   and returns the object invisibly.
#'
#' @details
#' Write \eqn{d_c} for the Manhattan distance between the observed responses and
#' pattern \eqn{c}, as defined by [npoly_distance()]. The weights are
#' \deqn{w_c = \frac{\exp(-d_c)}{\sum_{m=1}^{2^K} \exp(-d_m)}}
#' and the rule stops after \eqn{n} items when
#' \deqn{\max_c w_c \ge \mathrm{t1}.}
#' The implementation shifts the exponent by \eqn{\min_m d_m} before
#' normalizing; the shift cancels in the ratio and only prevents overflow. By
#' default the distance is on the score scale,
#' \eqn{d_c = \sum_{j \in A} |X_j - s_j(c)|}, where \eqn{A} is the set of
#' administered items and \eqn{s_j(c)} is `irp[j, c]`; with
#' `level = "category"` the distance is the category-level one.
#'
#' The weights are distance-based shares, not posterior probabilities of a
#' Bayesian model: [npoly_post()] is named for convenience. A threshold should
#' therefore be chosen by simulation for the bank at hand, and `t1 = 0.8` is a
#' convention inherited from the `n01` and `ppoly` modules rather than a
#' calibrated posterior statement.
#'
#' Three edge cases matter:
#' \itemize{
#'   \item on an empty test every distance is 0, so all weights equal
#'     \eqn{1 / 2^K}; a `t1` at or below that value stops with zero items when
#'     [npoly_should_stop()] is called directly, although [npoly_run()] always
#'     administers the first item before asking;
#'   \item `t1 = 1` can never be reached, because all \eqn{2^K} weights are
#'     strictly positive and `K >= 2` implies at least four patterns; only
#'     `max_length` ends such a test;
#'   \item once `max_length` is reached the threshold is not consulted.
#' }
#' Cost is one call to [npoly_shares()] per decision, i.e. O(J 2^K).
#'
#' @references
#' Li, J., Zheng, H., Kang, C., & Zeng, L. (2023). An efficient non-parametric
#' item selection method for polytomous scoring CD-CAT. \emph{CE-JEME}, 4(4),
#' Article 5. \doi{10.59863/INDP7038}
#'
#' @seealso [npoly_stop_drdsm()] for the rule that also constrains the
#'   runner-up; [npoly_stop_ndbi()] for the information-based alternative;
#'   [npoly_shares()] for the index being thresholded; [npoly_run()] for the
#'   main loop; the parametric module's MDRM rule for the parametric counterpart.
#' @family npoly termination
#'
#' @examples
#' ## ---- 1) the rule object
#' mdrm <- npoly_stop_mdrm(t1 = 0.8, max_length = 30)
#' mdrm                                   # type, threshold, cap
#' mdrm$t1                                # 0.8
#'
#' ## ---- 2) the threshold is applied to the largest weight
#' Qc <- rbind(c(1, 1, 1, 0), c(1, 2, 0, 1),
#'             c(2, 1, 0, 1), c(2, 2, 1, 1))
#' bank <- npoly_bank(Qc)
#' npoly_shares(bank, c(2, 2), 1:2)                 # first is about 0.895
#' npoly_should_stop(npoly_stop_mdrm(0.8), bank, c(2, 2), 1:2)   # TRUE
#' npoly_should_stop(npoly_stop_mdrm(0.95), bank, c(2, 2), 1:2)  # FALSE
#'
#' ## ---- 3) the cap applies before the threshold
#' npoly_should_stop(npoly_stop_mdrm(1, max_length = 2), bank, c(2, 2), 1:2)
#' ## an empty test has uniform weights, so a low t1 stops at zero items
#' npoly_should_stop(npoly_stop_mdrm(0.2), bank, integer(0), integer(0))
#'
#' \donttest{
#' ## ---- 4) a full run: some examinees reach the cap, some stop earlier
#' Qc2 <- npoly_gen_Qc(J = 20, K = 3, seed = 1)
#' cp  <- lapply(seq_len(nrow(Qc2)), function(s) {
#'   seq(0.1, 0.9, length.out = 2^sum(Qc2[s, -(1:2)]))
#' })
#' d <- npoly_gen_data(Qc2, N = 50, model = "GDINA", catprob.parm = cp, seed = 2)
#' out <- npoly_run(npoly_bank(Qc2), d$dat,
#'                  termination = npoly_stop_mdrm(0.8, 20), seed = 3)
#' range(out$test_length)                 # 3 to 20 with this seed
#' }
#' @export
npoly_stop_mdrm <- function(t1 = 0.8, max_length = 30L) {
  structure(list(type = "mdrm", t1 = .npoly_prob(t1, "t1"),
                 max_length = .npoly_count(max_length, "max_length")),
            class = "npoly_stop")
}


#' Stop when the top weight also dominates the runner-up
#'
#' Builds a distance-ratio dual-standard (DRDSM) rule: the test stops when the
#' largest normalized distance weight reaches `t1` **and** the second largest
#' weight is at or below `t2`. Adding the second condition keeps a test running
#' while two attribute patterns are still plausible, which MDRM alone would
#' stop. Like [npoly_stop_mdrm()] it reads the weights of [npoly_shares()] and
#' needs no calibration with the default `frame = "ed"`, and it is capped by
#' `max_length`.
#'
#' @param t1 Threshold on the largest pattern weight. A single numeric scalar in
#'   `[1e-8, 1]`, default `0.8`. The test stops only if the largest weight is at
#'   least `t1`; smaller values stop earlier. Zero is rejected by the validator.
#'   `NA`, a vector or an out-of-range value raises an error.
#' @param t2 Threshold on the second largest pattern weight. A single numeric
#'   scalar in `[1e-8, 1]`, default `0.1`. The second condition requires the
#'   runner-up weight to be at most `t2`, i.e. the runner-up has been ruled out.
#'   Zero is rejected, so an exact zero cannot be demanded; `t2 = 1` makes the
#'   second condition vacuous. `NA`, a vector or an out-of-range value raises an
#'   error.
#' @param max_length Hard cap on test length. A single positive whole number,
#'   default `30`, coerced to integer. The cap is checked first, so it stops the
#'   test even when both thresholds fail. [npoly_run()] warns when `max_length`
#'   exceeds `bank$J`. Zero, a negative value, a non-whole number or `NA`
#'   raises an error.
#'
#' @return An object of class `npoly_stop`, a list with elements:
#'   \describe{
#'     \item{`type`}{character scalar, always `"drdsm"`.}
#'     \item{`t1`}{numeric scalar, the threshold on the largest weight.}
#'     \item{`t2`}{numeric scalar, the threshold on the second largest weight.}
#'     \item{`max_length`}{integer scalar, the validated cap.}
#'   }
#'   The object has a `print()` method that lists `t1`, `t2` and the cap, and
#'   returns the object invisibly.
#'
#' @details
#' With the weights \eqn{w_c} of [npoly_shares()] and writing \eqn{w_{(1)}} and
#' \eqn{w_{(2)}} for the largest and second largest values, the rule stops after
#' \eqn{n} items when
#' \deqn{w_{(1)} \ge \mathrm{t1}, \qquad w_{(2)} \le \mathrm{t2}.}
#' Since the weights sum to 1, \eqn{w_{(1)} \ge t_1} already implies
#' \eqn{w_{(2)} \le 1 - t_1}. Consequently, whenever `t1 + t2 >= 1` the second
#' condition is implied by the first and the rule degenerates to
#' [npoly_stop_mdrm()]. The defaults 0.8 and 0.1 keep it binding, and
#' `t2 = 0.01` in the examples below shows the difference from MDRM.
#'
#' The thresholds inherit the interpretation of the weights: they are
#' distance-based shares, not posterior probabilities (see the note in
#' [npoly_stop_mdrm()]). A large `t2` is permissive and a small `t2` is strict,
#' the opposite direction from the NDBI threshold of [npoly_stop_ndbi()].
#'
#' Edge cases:
#' \itemize{
#'   \item on an empty test all weights equal \eqn{1 / 2^K}, so `first` and
#'     `second` are both \eqn{1 / 2^K}; the rule can then stop with zero items
#'     when [npoly_should_stop()] is called directly, provided `t1` admits
#'     \eqn{1 / 2^K} and `t2` does not exclude it;
#'   \item when `t1 + t2 >= 1` the rule is observationally identical to MDRM;
#'   \item once `max_length` is reached no threshold is consulted.
#' }
#' Cost is one call to [npoly_shares()] per decision, i.e. O(J 2^K).
#'
#' @references
#' Li, J., Zheng, H., Kang, C., & Zeng, L. (2023). An efficient non-parametric
#' item selection method for polytomous scoring CD-CAT. \emph{CE-JEME}, 4(4),
#' Article 5. \doi{10.59863/INDP7038}
#'
#' @seealso [npoly_stop_mdrm()] for the single-threshold rule;
#'   [npoly_stop_ndbi()] for the information-based rule; [npoly_shares()] for
#'   `first` and `second`; [npoly_should_stop()] for the decision;
#'   the parametric module's DRDSM rule for the parametric counterpart.
#' @family npoly termination
#'
#' @examples
#' ## ---- 1) the rule object
#' drdsm <- npoly_stop_drdsm(t1 = 0.8, t2 = 0.1, max_length = 30)
#' drdsm
#' c(t1 = drdsm$t1, t2 = drdsm$t2)        # 0.8 0.1
#'
#' ## ---- 2) the runner-up condition can delay stopping
#' Qc <- rbind(c(1, 1, 1, 0), c(1, 2, 0, 1),
#'             c(2, 1, 0, 1), c(2, 2, 1, 1))
#' bank <- npoly_bank(Qc)
#' npoly_shares(bank, c(2, 2), 1:2)       # first 0.895, second 0.045
#' npoly_should_stop(npoly_stop_drdsm(0.8, 0.1), bank, c(2, 2), 1:2)
#' npoly_should_stop(npoly_stop_drdsm(0.8, 0.01), bank, c(2, 2), 1:2)
#' npoly_should_stop(npoly_stop_mdrm(0.8), bank, c(2, 2), 1:2)
#'
#' ## ---- 3) the cap applies first, and a loose t2 is redundant
#' npoly_should_stop(npoly_stop_drdsm(1, 0.1, max_length = 2), bank, c(2, 2), 1:2)
#' npoly_should_stop(npoly_stop_drdsm(0.8, 0.2), bank, c(2, 2), 1:2)
#'
#' \donttest{
#' ## ---- 4) a full run
#' Qc2 <- npoly_gen_Qc(J = 20, K = 3, seed = 1)
#' cp  <- lapply(seq_len(nrow(Qc2)), function(s) {
#'   seq(0.1, 0.9, length.out = 2^sum(Qc2[s, -(1:2)]))
#' })
#' d <- npoly_gen_data(Qc2, N = 50, model = "GDINA", catprob.parm = cp, seed = 2)
#' out <- npoly_run(npoly_bank(Qc2), d$dat,
#'                  termination = npoly_stop_drdsm(0.8, 0.1, 20), seed = 3)
#' range(out$test_length)
#' }
#' @export
npoly_stop_drdsm <- function(t1 = 0.8, t2 = 0.1, max_length = 30L) {
  structure(list(type = "drdsm",
                 t1 = .npoly_prob(t1, "t1"),
                 t2 = .npoly_prob(t2, "t2"),
                 max_length = .npoly_count(max_length, "max_length")),
            class = "npoly_stop")
}


#' Stop when no remaining item can still change the estimate
#'
#' Builds an NDBI rule: the test stops when the largest pattern weight has
#' reached `min_weight` **and** the largest \eqn{p_j (1 - p_j)} among the items
#' not yet administered is below `tau`. Here \eqn{p_j} is the weight-expected
#' probability that item \eqn{j} scores at least 1; \eqn{p_j (1 - p_j)} is
#' largest when the item is a coin flip for the current pattern distribution and
#' falls towards 0 for items that are almost certainly mastered or almost
#' certainly failed. The rule therefore asks a different question from
#' [npoly_stop_mdrm()]: not "is one pattern already dominant?" but "could another
#' item still change the decision?".
#'
#' @param tau Upper bound on NDBI. A single numeric scalar in `[0, 1]`, default
#'   `0.2`. The rule fires when NDBI is strictly less than `tau`, so a larger
#'   `tau` stops earlier and `tau = 0` can never be met (NDBI is non-negative),
#'   which disables the NDBI condition and leaves only `min_weight` and
#'   `max_length`. `NA`, a vector or an out-of-range value raises an error.
#' @param min_weight Lower bound on the largest pattern weight. A single numeric
#'   scalar in `[0, 1]`, default `0.5`. The NDBI condition is checked only after
#'   the largest weight has reached `min_weight`; `0` gives a pure NDBI rule and
#'   `1` can never be met with at least four positive weights, so only
#'   `max_length` would stop such a test. `NA`, a vector or an out-of-range
#'   value raises an error.
#' @param max_length Hard cap on test length. A single positive whole number,
#'   default `30`, coerced to integer. It is checked before either condition, so
#'   a test never runs past it. [npoly_run()] warns when `max_length` exceeds
#'   `bank$J`. Zero, a negative value, a non-whole number or `NA` raises an
#'   error.
#'
#' @return An object of class `npoly_stop`, a list with elements:
#'   \describe{
#'     \item{`type`}{character scalar, always `"ndbi"`.}
#'     \item{`tau`}{numeric scalar, the validated NDBI upper bound.}
#'     \item{`min_weight`}{numeric scalar, the validated weight floor.}
#'     \item{`max_length`}{integer scalar, the validated cap.}
#'   }
#'   The object has a `print()` method that lists `tau`, `min_weight` and the
#'   cap, and returns the object invisibly.
#'
#' @details
#' Let \eqn{A} be the set of administered items and \eqn{w_c} the weights of
#' [npoly_shares()]. The NDBI index is
#' \deqn{p_j = \sum_{c=1}^{2^K} w_c \eta^{(c)}_{j,1}(c), \qquad
#'   \mathrm{NDBI} = \max_{j \notin A} p_j (1 - p_j),}
#' where \eqn{\eta^{(c)}_{j,1}(c)} is the first row of the conjunctive ideal
#' response, i.e. the indicator that pattern \eqn{c} masters the attributes of
#' step 1. Because that indicator is 0/1, \eqn{p_j} is the expected probability
#' of scoring at least 1. This is scheme B used by the `n01` and `ppoly`
#' modules (see the dichotomous module's NDBI rule and the parametric module's NDBI rule), chosen so that the
#' same `tau` means the same thing in all three modules. Writing \eqn{\lambda}
#' for `min_weight`, the rule stops after \eqn{n} items when
#' \deqn{\max_c w_c \ge \lambda \qquad \mathrm{and} \qquad
#'   \mathrm{NDBI} < \tau.}
#'
#' Interpretation and traps:
#' \itemize{
#'   \item NDBI lies in \eqn{[0, 0.25]}; with the default `tau = 0.2` every
#'     remaining item must have \eqn{p_j < 0.276} or \eqn{p_j > 0.724}, i.e. be
#'     nearly certain to be failed or nearly certain to be passed;
#'   \item the inequality is strict, so `NDBI == tau` does not stop the test, and
#'     `tau = 0` never fires;
#'   \item `p_j` always uses `eta_c`, even when `frame = "ged"` changes the
#'     weights, so NDBI is comparable across frames while `first` is not;
#'   \item when every item has been administered the maximum is over an empty
#'     set and NDBI is 0, so the rule fires as soon as `min_weight` is met;
#'     [npoly_run()] normally reaches its bank limit first.
#' }
#' Cost is one call to [npoly_shares()] per decision, i.e. O(J 2^K).
#'
#' @references
#' Li, J., Zheng, H., Kang, C., & Zeng, L. (2023). An efficient non-parametric
#' item selection method for polytomous scoring CD-CAT. \emph{CE-JEME}, 4(4),
#' Article 5. \doi{10.59863/INDP7038}
#'
#' @seealso [npoly_stop_mdrm()] and [npoly_stop_drdsm()] for the weight-only
#'   rules; [npoly_shares()] for `first` and `ndbi`; [npoly_should_stop()] for
#'   the decision; the dichotomous module's NDBI rule and the parametric module's NDBI rule for the same index
#'   in the other modules.
#' @family npoly termination
#'
#' @examples
#' ## ---- 1) the rule object
#' ndbi <- npoly_stop_ndbi(tau = 0.2, min_weight = 0.5, max_length = 30)
#' ndbi
#' c(tau = ndbi$tau, min_weight = ndbi$min_weight)
#'
#' ## ---- 2) both conditions are needed
#' Qc <- rbind(c(1, 1, 1, 0), c(1, 2, 0, 1),
#'             c(2, 1, 0, 1), c(2, 2, 1, 1))
#' bank <- npoly_bank(Qc)
#' npoly_shares(bank, c(2, 2), 1:2)     # first 0.895, ndbi 0
#' npoly_should_stop(npoly_stop_ndbi(0.2, 0.5), bank, c(2, 2), 1:2)   # TRUE
#' npoly_should_stop(npoly_stop_ndbi(0.2, 0.99), bank, c(2, 2), 1:2)  # FALSE
#' ## tau = 0 disables the NDBI condition: NDBI is never below zero
#' npoly_should_stop(npoly_stop_ndbi(0, 0.5), bank, c(2, 2), 1:2)     # FALSE
#'
#' \donttest{
#' ## ---- 3) a pure NDBI rule in a full run
#' Qc2 <- npoly_gen_Qc(J = 20, K = 3, seed = 1)
#' cp  <- lapply(seq_len(nrow(Qc2)), function(s) {
#'   seq(0.1, 0.9, length.out = 2^sum(Qc2[s, -(1:2)]))
#' })
#' d <- npoly_gen_data(Qc2, N = 50, model = "GDINA", catprob.parm = cp, seed = 2)
#' out <- npoly_run(npoly_bank(Qc2), d$dat,
#'                  termination = npoly_stop_ndbi(0.2, 0, 20), seed = 4)
#' range(out$test_length)
#' }
#' @export
npoly_stop_ndbi <- function(tau = 0.2, min_weight = 0.5, max_length = 30L) {
  structure(list(type = "ndbi",
                 tau = .npoly_prob(tau, "tau", 0),
                 min_weight = .npoly_prob(min_weight, "min_weight", 0),
                 max_length = .npoly_count(max_length, "max_length")),
            class = "npoly_stop")
}


#' @export
print.npoly_stop <- function(x, ...) {
  cat("<npoly_stop>", x$type, "\n")
  if (x$type == "fixed") {
    cat("  Fixed length:", x$length, "\n")
  } else {
    nm <- setdiff(names(x), c("type", "max_length"))
    cat("  Parameters  :", paste(nm, unlist(x[nm]), sep = "=", collapse = ", "), "\n")
    cat("  Max length  :", x$max_length, "\n")
  }
  invisible(x)
}


#' Compute the three indices used by the termination rules
#'
#' Returns, for a possibly incomplete test, the largest and the second largest
#' normalized distance weight and the NDBI index. Every termination rule in this
#' module is a comparison against one of these three numbers, so this function
#' is the single place where the stopping decisions are computed and all four
#' rules stay consistent. It works on an uncalibrated bank with the default
#' `frame = "ed"`; `frame = "ged"` needs the weighted ideal response produced by
#' [npoly_calibrate()].
#'
#' The weights are not stored anywhere: they are recomputed from the responses
#' on every call, which is cheap and keeps the state of a test limited to its
#' two vectors `responses` and `administered`.
#'
#' @param bank An `npoly_bank`, typically from [npoly_bank()] or
#'   [npoly_calibrate()]. It must contain `eta_c` and `irp` (always true) and,
#'   when `frame = "ged"`, a non-`NULL` `eta_w`. A bank without `eta_w` under
#'   `frame = "ged"` raises an error that points to [npoly_calibrate()]; an
#'   object of another class also raises an error.
#' @param responses Observed scores. An integer vector of the same length as
#'   `administered` and in the same order, with element `i` in
#'   `0..bank$max_score[administered[i]]`. Non-integer values are coerced with
#'   `as.integer()`, i.e. truncated, so pass the observed integer scores. A
#'   length mismatch, an item index outside `1..J` or a score outside its range
#'   raises an error. `integer(0)` is allowed and describes the state before
#'   the first item.
#' @param administered Item indices already administered. An integer vector with
#'   entries in `1..J`, normally distinct and in administration order; the
#'   order also fixes the order expected in `responses`. Items not listed are
#'   treated as not administered and are used in the NDBI maximization.
#'   `integer(0)` is allowed; an out-of-range index raises an error.
#' @param frame Reference used for the distance, and hence for the weights:
#'   `"ed"` (default) uses the conjunctive ideal response `eta_c` and the ideal
#'   scores `irp`; `"ged"` uses the calibrated `eta_w` and the expected scores
#'   `esc`, and therefore requires a calibrated bank. Partially matched; any
#'   other value raises an error. `frame` never changes `p_j`, because NDBI
#'   always reads `eta_c`, so its scale is comparable across frames.
#' @param level Level of the distance: `"score"` (default) compares observed
#'   scores with `irp` (or `esc` under `"ged"`); `"category"` compares the
#'   cumulative category responses with the rows of `eta_c` (or `eta_w`). This
#'   is the score/category distinction of [npoly_distance()]. Partially
#'   matched; it moves the weights only, never `p_j`.
#'
#' @return A named numeric vector of length 3, with names `first`, `second` and
#'   `ndbi`:
#'   \describe{
#'     \item{`first`}{largest weight, in `(0, 1)`; the share of the modal
#'       attribute pattern.}
#'     \item{`second`}{second largest weight, in `[0, first]`; it is 0 only when
#'       the weight vector has a single element, which cannot happen because
#'       `K >= 2` implies at least four patterns.}
#'     \item{`ndbi`}{`max_j p_j (1 - p_j)` over the items not in
#'       `administered`, in `[0, 0.25]`; 0 when every item has been
#'       administered.}
#'   }
#'   The weights sum to 1, so `first >= second` and `first + second <= 1`. The
#'   vector has no class and no print method.
#'
#' @details
#' Write \eqn{A} for the set of administered items and \eqn{d_c} for the
#' distance of pattern \eqn{c}. At the default `level = "score"`,
#' \deqn{d_c = \sum_{j \in A} |X_j - s_j(c)|,}
#' where \eqn{X_j} is the observed score and \eqn{s_j(c)} is `irp[j, c]` for
#' `frame = "ed"` or `esc[j, c]` for `frame = "ged"`. At
#' `level = "category"`,
#' \deqn{d_c = \sum_{j \in A}\sum_{h=1}^{m_j} |y_{jh} - \eta_{jh}(c)|,}
#' with \eqn{y_{jh} = 1\{X_j \ge h\}} the cumulative category response and
#' \eqn{\eta_{jh}(c)} the matching ideal response. The weights are
#' \deqn{w_c = \frac{\exp(-d_c)}{\sum_{m=1}^{2^K} \exp(-d_m)},}
#' and `first` and `second` are the two largest values among them. The code
#' shifts the exponent by \eqn{\min_m d_m} before normalizing, which cancels in
#' the ratio and only avoids overflow.
#'
#' NDBI is computed from the first row of `eta_c`:
#' \deqn{p_j = \sum_{c=1}^{2^K} w_c \eta^{(c)}_{j,1}(c), \qquad
#'   \mathrm{NDBI} = \max_{j \notin A} p_j (1 - p_j).}
#' Since \eqn{\eta^{(c)}_{j,1}(c)} indicates that pattern \eqn{c} masters the
#' attributes of step 1, \eqn{p_j} is the expected probability that item
#' \eqn{j} scores at least 1. This is scheme B of the `n01` and `ppoly` modules
#' (see the dichotomous module's NDBI rule and the parametric module's NDBI rule).
#'
#' Three conventions are worth knowing:
#' \itemize{
#'   \item the weights are distance-based shares, not Bayesian posterior
#'     probabilities; [npoly_post()] is named for convenience, and thresholds
#'     such as `t1 = 0.8` are conventions rather than posterior statements;
#'   \item `frame` and `level` move the weights but never `p_j`, so an NDBI
#'     value is comparable between frames while `first` is not;
#'   \item a larger distance gives a smaller weight, and the distance is not
#'     normalized by the number of items, so with informative items the weights
#'     concentrate as the test grows.
#' }
#'
#' Edge cases: with no administered item every \eqn{d_c} is 0 and all weights
#' equal \eqn{1 / 2^K}, so `first = second = 1 / 2^K` and `ndbi` is the maximum
#' of \eqn{p_j (1 - p_j)} over the whole bank (0.25 when some item has
#' \eqn{p_j = 0.5}). When all items have been administered the maximization is
#' over an empty set and `ndbi` is 0. Cost is O(J 2^K), dominated by the
#' distance; no random numbers are consumed.
#'
#' @references
#' Li, J., Zheng, H., Kang, C., & Zeng, L. (2023). An efficient non-parametric
#' item selection method for polytomous scoring CD-CAT. \emph{CE-JEME}, 4(4),
#' Article 5. \doi{10.59863/INDP7038}
#'
#' @seealso [npoly_post()] and [npoly_distance()] for the two ingredients;
#'   [npoly_stop_mdrm()], [npoly_stop_drdsm()] and [npoly_stop_ndbi()] for the
#'   rules that consume the three numbers; [npoly_should_stop()] for the
#'   decision; [npoly_calibrate()] for a bank usable with `frame = "ged"`.
#' @family npoly termination
#'
#' @examples
#' ## ---- 1) the three numbers that drive the termination rules
#' Qc <- rbind(c(1, 1, 1, 0), c(1, 2, 0, 1),
#'             c(2, 1, 0, 1), c(2, 2, 1, 1))
#' bank <- npoly_bank(Qc)
#' sh <- npoly_shares(bank, responses = 1, administered = 1)
#' sh                                    # first, second, ndbi
#' sh[["first"]] + sh[["second"]] <= 1   # TRUE
#'
#' ## ---- 2) more evidence concentrates the weights
#' npoly_shares(bank, c(2, 2), 1:2)      # first about 0.895, ndbi 0
#' npoly_shares(bank, integer(0), integer(0))   # uniform: 0.25, 0.25, 0.25
#'
#' \donttest{
#' ## ---- 3) frame = "ged" needs a calibrated bank; the error says so
#' tryCatch(npoly_shares(bank, 1, 1, frame = "ged"),
#'          error = function(e) conditionMessage(e))
#' dat <- npoly_gen_data(Qc, N = 300, model = "DINA", gs.parm = c(0.15, 0.15),
#'                       seed = 12)$dat
#' cal <- npoly_calibrate(dat, Qc)
#' npoly_shares(cal, 1, 1, frame = "ged")   # now eta_w drives the weights
#' }
#' @export
npoly_shares <- function(bank, responses, administered,
                         frame = c("ed", "ged"),
                         level = c("score", "category")) {
  frame <- match.arg(frame)
  level <- match.arg(level)
  if (!inherits(bank, "npoly_bank")) {
    .cdcat_abort("`bank` must be an npoly_bank.")
  }
  w <- npoly_post(bank, responses, administered, frame = frame,
                   level = level)
  srt <- sort(unname(w), decreasing = TRUE)
  second <- if (length(srt) > 1L) srt[2] else 0

  remain <- setdiff(seq_len(bank$J), as.integer(administered))
  ndbi <- 0
  if (length(remain)) {
    ## p_j = sum_c w_c * 1{IRP_j(c) >= 1} = sum_c w_c * eta^(c)_{j,1}(c)
    pj <- vapply(remain, function(j) sum(w * bank$eta_c[[j]][1L, ]), numeric(1))
    ndbi <- max(pj * (1 - pj))
  }
  c(first = srt[1], second = second, ndbi = ndbi)
}


#' Decide whether the current test should stop
#'
#' Applies one of the four `npoly_stop` rules to a possibly incomplete test and
#' returns a single logical value. It is the only function [npoly_run()] calls
#' to end a test, so the `max_length` cap, the class check and the per-rule
#' dispatch all live here. The function is deterministic and consumes no random
#' numbers.
#'
#' The decision order is fixed: a fixed-length rule is answered from the number
#' of administered items alone; for the three dynamic rules the cap is checked
#' before [npoly_shares()] is called, and the rule's own thresholds are applied
#' only below the cap.
#'
#' @param stop A termination rule created by [npoly_stop_fixed()],
#'   [npoly_stop_mdrm()], [npoly_stop_drdsm()] or [npoly_stop_ndbi()]. An object
#'   of another class raises an error; `NULL` is not accepted. The four types
#'   are the only supported ones, so rule objects built by hand can also be
#'   rejected below the cap by their unknown `type`.
#' @param bank An `npoly_bank`, normally the one being administered. The three
#'   dynamic rules pass it to [npoly_shares()], which needs `eta_c` and, under
#'   `frame = "ged"`, `eta_w`. A fixed rule returns before inspecting the bank,
#'   so for a fixed rule only `administered` matters.
#' @param responses Observed scores, an integer vector aligned with
#'   `administered`, with element `i` in `0..bank$max_score[administered[i]]`.
#'   Read only by the dynamic rules; a fixed rule ignores it entirely.
#'   `integer(0)` is allowed and describes the state before the first item.
#' @param administered Item indices already administered, an integer vector with
#'   entries in `1..J`. Only its length is used by a fixed rule; the dynamic
#'   rules forward it to [npoly_shares()], which validates it. `integer(0)` is
#'   allowed; a dynamic rule may then return `TRUE` if its thresholds admit the
#'   uniform empty-test weights.
#' @param frame Distance frame used by the dynamic rules: `"ed"` (default) uses
#'   `eta_c` and `irp`, `"ged"` uses the calibrated `eta_w` and `esc`. Ignored
#'   by a fixed rule and by NDBI's `p_j`, which always uses `eta_c`. `"ged"`
#'   without a calibrated bank raises an error.
#' @param level Distance level, `"score"` (default) or `"category"`; the
#'   score/category distinction of [npoly_shares()]. Ignored by a fixed rule.
#'
#' @return A single logical scalar, `TRUE` when the test should stop and `FALSE`
#'   otherwise; never `NA`, and the vector has no attributes. The value is:
#'   \describe{
#'     \item{fixed}{`length(administered) >= stop$length`.}
#'     \item{mdrm}{`TRUE` when the cap is reached, otherwise `first >= t1`.}
#'     \item{drdsm}{`TRUE` when the cap is reached, otherwise
#'       `first >= t1 && second <= t2`.}
#'     \item{ndbi}{`TRUE` when the cap is reached, otherwise
#'       `first >= min_weight && ndbi < tau`.}
#'   }
#'   All comparisons except `ndbi`'s are non-strict; the NDBI condition is a
#'   strict inequality, so `ndbi == tau` keeps the test running.
#'
#' @details
#' The cap is tested before the thresholds, so `max_length` always wins: a
#' dynamic rule cannot overrun it even when its own condition is false. This is
#' also why [npoly_run()] warns when `max_length > bank$J` - the bank becomes
#' the effective cap and the rule may never fire.
#'
#' Two boundary situations follow from the definitions in [npoly_shares()]:
#' \itemize{
#'   \item with no administered item all pattern weights are equal, so
#'     `first = 1 / 2^K`; for example `npoly_stop_mdrm(0.2)` on a
#'     two-attribute bank returns `TRUE` for an empty test when called
#'     directly. [npoly_run()] administers the first item before asking, so this
#'     only affects hand-written loops;
#'   \item `ndbi` is 0 once every item has been administered, so an NDBI rule
#'     fires as soon as `min_weight` is met. [npoly_run()] normally stops at the
#'     bank limit instead.
#' }
#' The repeated-estimate rule of Li et al. (2023) is not one of the supported
#' types; the four rules above are the ones shared with the `n01` and `ppoly`
#' modules, which keeps thresholds comparable across modules.
#' Cost is O(1) for a fixed rule and O(J 2^K) for a dynamic rule below its cap.
#'
#' @references
#' Li, J., Zheng, H., Kang, C., & Zeng, L. (2023). An efficient non-parametric
#' item selection method for polytomous scoring CD-CAT. \emph{CE-JEME}, 4(4),
#' Article 5. \doi{10.59863/INDP7038}
#'
#' @seealso [npoly_stop_fixed()], [npoly_stop_mdrm()], [npoly_stop_drdsm()]
#'   and [npoly_stop_ndbi()] for the rules; [npoly_shares()] for the numbers
#'   being compared; [npoly_run()] for the main loop that calls this function
#'   after every item.
#' @family npoly termination
#'
#' @examples
#' ## ---- 1) a fixed rule counts administered items
#' Qc <- rbind(c(1, 1, 1, 0), c(1, 2, 0, 1),
#'             c(2, 1, 0, 1), c(2, 2, 1, 1))
#' bank <- npoly_bank(Qc)
#' npoly_should_stop(npoly_stop_fixed(2), bank, 1, 1)            # FALSE
#' npoly_should_stop(npoly_stop_fixed(2), bank, c(1, 0), 1:2)    # TRUE
#'
#' ## ---- 2) a dynamic rule combines the threshold with the cap
#' npoly_should_stop(npoly_stop_mdrm(0.8), bank, c(2, 2), 1:2)   # TRUE
#' npoly_should_stop(npoly_stop_mdrm(0.95), bank, c(2, 2), 1:2)  # FALSE
#' npoly_should_stop(npoly_stop_mdrm(1, max_length = 2), bank, c(2, 2), 1:2)
#' ## an empty test has uniform weights of 1 / 2^K
#' npoly_should_stop(npoly_stop_mdrm(0.2), bank, integer(0), integer(0))
#'
#' ## ---- 3) an object that is not a termination rule is rejected
#' tryCatch(npoly_should_stop(list(type = "fixed", length = 2), bank, 1, 1),
#'          error = function(e) conditionMessage(e))
#'
#' \donttest{
#' ## ---- 4) the decision is the only exit of the main loop
#' Qc2 <- npoly_gen_Qc(J = 20, K = 3, seed = 1)
#' cp  <- lapply(seq_len(nrow(Qc2)), function(s) {
#'   seq(0.1, 0.9, length.out = 2^sum(Qc2[s, -(1:2)]))
#' })
#' d <- npoly_gen_data(Qc2, N = 50, model = "GDINA", catprob.parm = cp, seed = 2)
#' out <- npoly_run(npoly_bank(Qc2), d$dat,
#'                  termination = npoly_stop_drdsm(0.8, 0.1, 20), seed = 3)
#' range(out$test_length)
#' }
#' @export
npoly_should_stop <- function(stop, bank, responses, administered,
                              frame = c("ed", "ged"),
                              level = c("score", "category")) {
  frame <- match.arg(frame)
  level <- match.arg(level)
  if (!inherits(stop, "npoly_stop")) {
    .cdcat_abort("`stop` must be created by npoly_stop_*().")
  }
  n <- length(administered)
  if (identical(stop$type, "fixed")) return(n >= stop$length)
  if (n >= stop$max_length) return(TRUE)

  sh <- npoly_shares(bank, responses, administered, frame = frame,
                      level = level)
  switch(stop$type,
         mdrm  = sh[["first"]] >= stop$t1,
         drdsm = sh[["first"]] >= stop$t1 && sh[["second"]] <= stop$t2,
         ndbi  = sh[["first"]] >= stop$min_weight && sh[["ndbi"]] < stop$tau,
         .cdcat_abort("Unknown termination type."))
}


# -----------------------------------------------------------------------------

