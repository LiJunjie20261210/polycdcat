# =============================================================================
# p01-stop.R  --  termination rules
# -----------------------------------------------------------------------------
# Six rules (fixed, dual, MDRM, DRDSM, NDBI, minmax); all return a p01_stop
# object and are judged by one function, .p01_should_stop():
#
#   p01_stop_fixed(n)                fixed length: stop after n items
#   p01_stop_dual(se, second, max)   dual criterion: modal posterior >= se and second/maximum <= second
#   p01_stop_mdrm(t1, max)           maximum distance ratio: share of the largest pattern weight >= t1
#   p01_stop_drdsm(t1, t2, max)      distance-ratio dual criterion: largest share >= t1 and second largest share <= t2
#   p01_stop_ndbi(tau, min_weight, max) NDBI: all remaining items have NDBI < tau
#   p01_stop_fixed(n)                  fixed length: n items
#   p01_stop_dual(se, second, max)     dual standard: mode posterior >= se and
#                                      second / largest <= second
#   p01_stop_mdrm(t1, max)             maximum distance ratio: largest pattern
#                                      weight share >= t1
#   p01_stop_drdsm(t1, t2, max)        distance-ratio dual standard: largest
#                                      share >= t1 and second share <= t2
#   p01_stop_ndbi(tau, min_weight, max) NDBI: every remaining item has
#                                      NDBI < tau
#   p01_stop_minmax(max_post, max)     minmax: mode posterior >= max_post
#                                      (Hsu et al., 2013)
#
# Except for fixed length, every rule has a hard max_length cap, which is
# required.
#
# [What "distance" the last three rules use]
#   MDRM / DRDSM / NDBI do not depend on item parameters, only on the ideal response IRP implied by Q:
#   each pattern's ideal response is compared item by item with the actual responses; the smaller the difference, the larger the weight
#   (Boltzmann weight exp(-d)). These rules are thus inherently nonparametric, which is why they pair naturally with parametric selection.
# [WHICH DISTANCE THE LAST THREE RULES USE]
#   MDRM / DRDSM / NDBI need no item parameters, only the ideal response IRP
#   implied by Q: each pattern's ideal response is compared item by item with
#   the items actually answered, and the smaller the distance the larger the
#   weight (Boltzmann weight exp(-d)). These rules are therefore inherently
#   nonparametric; using them as stopping criteria together with parametric
#   selection is a common combination (Li & Zheng, 2022).
# =============================================================================


#' Stop after a fixed number of items
#'
#' Builds the fixed-length termination rule of the dichotomous parametric
#' CD-CAT and returns the object that [p01_run()] understands. The length counts
#' administered items, so the rule is deterministic, consumes no random numbers
#' and gives every examinee the same test length whatever the responses are.
#' This is the natural baseline when selection methods are compared, and it is
#' the only rule whose length is known before the first item is administered.
#' [p01_run()] validates the request against the bank once, before the examinee
#' loop: a length larger than `bank$J` is a design error and stops the run
#' instead of being truncated.
#'
#' @param length Test length. A single positive whole number, default `20`,
#'   stored as an integer. It is the number of administered items, not the
#'   number of score points or the number of attributes: `length = 1` is legal
#'   and yields a one-item test, and `length = bank$J` is a full-length test.
#'   It must not exceed the bank size; [p01_run()] raises an error naming both
#'   numbers when it does. Zero, a negative value, a non-whole number such as
#'   `2.5`, `NA`, a character value or a vector of length other than one all
#'   raise an error from the constructor.
#'
#' @return An object of class `p01_stop`, a list with elements:
#'   \describe{
#'     \item{`type`}{character scalar, always `"fixed"`; [p01_run()] dispatches
#'       on this field.}
#'     \item{`length`}{integer scalar, the validated argument.}
#'     \item{`max_length`}{integer scalar, equal to `length`. Every rule stores
#'       a hard cap in this slot, so the two fields agree for a fixed rule.}
#'   }
#'   `print()` shows `<p01_stop> fixed: n items` and returns the object
#'   invisibly.
#'
#' @details
#' With \eqn{n} the number of administered items, the stop condition is
#' \deqn{n \ge \mathrm{length},}
#' evaluated before the bank, the posterior or the responses are read. Because
#' `max_length` is set equal to `length`, the two internal checks (the cap
#' first, then the rule) always agree, and the rule can neither stop early nor
#' run long. This flat, response-independent behavior is what makes it the
#' reference for the variable-length rules: any difference in accuracy or test
#' length is then attributable to the rule, not to a varying exposure to items.
#'
#' Boundary situations worth knowing:
#' \itemize{
#'   \item `length = 1` is accepted: the pattern estimate then rests on one
#'     response, so PMR is close to the chance rate for most banks;
#'   \item the rule does not depend on \eqn{K}, on the bank or on the
#'     posterior, so one object can be reused across banks and selection
#'     methods;
#'   \item no ties are resolved and no random numbers are drawn by the rule
#'     itself, so termination adds no Monte Carlo variability to a run.
#' }
#' The constructor raises an error when `length` is not a single whole number
#' of at least 1; [p01_run()] raises an error when `length > bank$J` (for the
#' variable-length rules the same situation is only a warning, because there
#' the cap is a safety net). Cost is O(1) per decision and O(1) memory; the
#' 20-item, 20-examinee run of the example takes about 0.2 s in total.
#'
#' @references
#' Hsu, C.-L., Wang, W.-C., & Chen, S.-Y. (2013). Variable-length computerized
#' adaptive testing based on cognitive diagnosis models. \emph{Applied
#' Psychological Measurement}, 37(7), 563--582.
#' \doi{10.1177/0146621613488642}
#'
#' @seealso [p01_stop_dual()] and [p01_stop_minmax()] for the two
#'   posterior-based variable-length rules; [p01_run()] for the loop that asks
#'   the rule after every item; [p01_indices()] for PMR and AMR. The other
#'   three modules of the package provide the same rule for their own item
#'   types.
#' @family p01 termination
#'
#' @examples
#' ## ---- 1) the rule object
#' st <- p01_stop_fixed(10)
#' st                                     # <p01_stop> fixed: 10 items
#' c(length = st$length, cap = st$max_length)   # 10 10
#' inherits(st, "p01_stop")               # TRUE
#'
#' ## ---- 2) every examinee receives exactly ten items
#' Q  <- p01_gen_Q(K = 3, J = 20, seed = 1)
#' gs <- cbind(g = rep(0.15, 20), s = rep(0.10, 20))
#' bank <- p01_gen_bank(Q, model = "DINA", gs.parm = gs)
#' d  <- p01_gen_data(Q, N = 20, model = "DINA", gs.parm = gs, seed = 2)
#' out <- p01_run(bank, d$dat, selection = "PWKL",
#'                termination = p01_stop_fixed(10),
#'                truth = d$attribute, seed = 3)
#' range(out$test_length)                 # 10 10: no variability
#' round(mean(rowSums(abs(out$est - d$attribute)) == 0), 3)   # 0.65
#'
#' ## ---- 3) whole counts only, and never longer than the bank
#' tryCatch(p01_stop_fixed(0), error = function(e) conditionMessage(e))
#' tryCatch(p01_stop_fixed(2.5), error = function(e) conditionMessage(e))
#' tryCatch(p01_run(bank, d$dat, termination = p01_stop_fixed(99)),
#'          error = function(e) conditionMessage(e))
#' @export
p01_stop_fixed <- function(length = 20L) {
  length <- .p01_check_count(length, "length")
  structure(list(type = "fixed", length = length, max_length = length),
            class = "p01_stop")
}


#' Stop when the modal posterior is high and the runner-up is far behind
#'
#' Builds the dual-standard termination rule of Hsu et al. (2013) for the
#' dichotomous parametric CD-CAT. After every item the posterior over the
#' \eqn{2^K} attribute patterns is updated from the item response functions in
#' `bank$p1`, and the test stops only when the modal posterior reaches `se`
#' **and** the second largest posterior divided by the largest is at most
#' `second`. The first condition guards against stopping while the posterior is
#' flat; the second guards against stopping while a close competitor is still
#' plausible. Both numbers are posterior quantities, so they are not
#' interchangeable with the distance-weight thresholds of the ratio rules in
#' the same module.
#'
#' @param se Lower bound on the modal posterior. A single numeric scalar in
#'   `(0, 1]`, default `0.8`. The rule fires only when
#'   \eqn{\max_m \pi_m \ge \mathrm{se}}, so a smaller `se` stops earlier and `se = 1`
#'   can only be met by a degenerate posterior; an exact zero is rejected by
#'   the validator. `NA`, a non-numeric value, a vector, or a value outside the
#'   interval raises an error naming `se`.
#' @param second Upper bound on the ratio of the second largest posterior to
#'   the largest. A single numeric scalar in `[0, 1]`, default `0.1`. It is a
#'   **ratio**, not an absolute probability: the rule compares
#'   \eqn{\pi_{(2)} / \pi_{(1)}} with it, so with `se = 0.8` and
#'   `second = 0.1` the runner-up must be at most one tenth of the mode (at
#'   most 0.08 when the mode is exactly at the 0.8 floor). `second = 1` makes
#'   the condition vacuous; `second = 0` demands a zero runner-up, which a
#'   posterior with all entries positive never attains. `NA`, a non-numeric
#'   value, a vector, or a value outside `[0, 1]` raises an error naming
#'   `second`.
#' @param max_length Hard cap on test length. A single positive whole number,
#'   default `30`. It is checked before both thresholds, so a test never runs
#'   past it even when the posterior stays split, and it is the only exit for
#'   examinees the thresholds never admit. [p01_run()] warns when it exceeds
#'   `bank$J`, because the bank then becomes the effective cap; zero, a
#'   negative value, a non-whole number or `NA` raises an error.
#'
#' @return An object of class `p01_stop`, a list with elements:
#'   \describe{
#'     \item{`type`}{character scalar, always `"dual"`; [p01_run()] dispatches
#'       on it.}
#'     \item{`se`}{numeric scalar, the validated posterior floor.}
#'     \item{`second`}{numeric scalar, the validated ratio ceiling.}
#'     \item{`max_length`}{integer scalar, the validated cap.}
#'   }
#'   `print()` shows the two thresholds and the cap and returns the object
#'   invisibly.
#'
#' @details
#' Write \eqn{\pi_m} for the posterior probability of pattern \eqn{\alpha_m},
#' \eqn{m = 1..2^K}, in the row order of `bank$ks`, and
#' \eqn{\pi_{(1)} \ge \pi_{(2)} \ge \ldots} for its sorted values. The rule
#' stops after \eqn{t} items when
#' \deqn{\pi_{(1)} \ge \mathrm{se} \quad \mathrm{and} \quad
#'   \frac{\pi_{(2)}}{\pi_{(1)}} \le \mathrm{second},}
#' or when \eqn{t \ge} `max_length`, whichever comes first. The posterior is
#' supplied by the main loop, which updates it with [p01_update()] and starts
#' from a uniform prior unless `prior` was given to [p01_run()]; the rule
#' itself only reads the vector `post` and does not renormalize it.
#'
#' Two consequences of the ratio form are worth stating:
#' \itemize{
#'   \item because the posterior sums to one, \eqn{\pi_{(1)} \ge \mathrm{se}}
#'     already forces \eqn{\pi_{(2)} \le 1 - \mathrm{se}}; the ratio condition
#'     therefore binds only when
#'     \eqn{\mathrm{second} < (1 - \mathrm{se}) / \mathrm{se}}, and is vacuous
#'     above that value. With the defaults (0.8, 0.1) it binds;
#'   \item a tie between the two leading patterns gives a ratio of 1, so any
#'     `second < 1` refuses to stop; a short `second` is thus a tie-breaker
#'     that buys extra items.
#' }
#' On an empty test the posterior is uniform,
#' \eqn{\pi_{(1)} = \pi_{(2)} = 1/2^K}, so the ratio is 1 and only
#' `second = 1` with `se <= 1/2^K` would admit a zero-item stop when the
#' decision is called directly; [p01_run()] always administers the first item
#' before asking, so a run never ends empty. When `max_length` is reached the
#' thresholds are not consulted. The constructor raises an error when `se` is
#' outside `(0, 1]`, when `second` is outside `[0, 1]`, or when `max_length` is
#' not a single whole number of at least 1, and [p01_run()] rejects an object
#' that is not a `p01_stop`. The decision costs \eqn{O(2^K)} plus a sort of
#' length \eqn{2^K}; the whole 20-examinee run of the example takes about 0.2 s.
#'
#' @references
#' Hsu, C.-L., Wang, W.-C., & Chen, S.-Y. (2013). Variable-length computerized
#' adaptive testing based on cognitive diagnosis models. \emph{Applied
#' Psychological Measurement}, 37(7), 563--582.
#' \doi{10.1177/0146621613488642}
#'
#' @seealso [p01_stop_minmax()] for the single-threshold posterior rule;
#'   [p01_stop_drdsm()] for the distance-weight analogue, whose second
#'   threshold is an absolute share rather than a ratio; [p01_update()] for the
#'   posterior update; [p01_run()] for the main loop.
#' @family p01 termination
#'
#' @examples
#' ## ---- 1) the two thresholds and the cap
#' st <- p01_stop_dual(se = 0.8, second = 0.1, max_length = 20)
#' st
#' c(se = st$se, second = st$second, cap = st$max_length)   # 0.8 0.1 20.0
#'
#' ## ---- 2) a run: short when the posterior separates, long when it does not
#' Q  <- p01_gen_Q(K = 3, J = 20, seed = 1)
#' gs <- cbind(g = rep(0.15, 20), s = rep(0.10, 20))
#' bank <- p01_gen_bank(Q, model = "DINA", gs.parm = gs)
#' d  <- p01_gen_data(Q, N = 20, model = "DINA", gs.parm = gs, seed = 2)
#' out <- p01_run(bank, d$dat, selection = "PWKL",
#'                termination = p01_stop_dual(0.8, 0.1, 20),
#'                truth = d$attribute, seed = 3)
#' range(out$test_length)                 # 2 20
#' round(mean(out$test_length), 2)        # 11.95
#' sum(out$test_length == 20)             # 9 of 20 reached the cap
#'
#' ## both conditions hold for every test that stopped early
#' top <- apply(out$post, 1, max)
#' sec <- apply(out$post, 1, function(z) sort(z, decreasing = TRUE)[2])
#' early <- out$test_length < 20
#' all(top[early] >= 0.8)                 # TRUE
#' all((sec / top)[early] <= 0.1)         # TRUE
#'
#' ## ---- 3) `second` is a ratio, not an absolute probability
#' s1 <- sort(out$post[1, ], decreasing = TRUE)
#' c(top = s1[1], second = s1[2], ratio = s1[2] / s1[1])
#' ## 0.95025269 0.02639591 0.02777778: the ratio is what the rule compares
#' tryCatch(p01_stop_dual(se = 0), error = function(e) conditionMessage(e))
#' tryCatch(p01_stop_dual(second = 1.5), error = function(e) conditionMessage(e))
#' @export
p01_stop_dual <- function(se = 0.8, second = 0.1, max_length = 30L) {
  max_length <- .p01_check_count(max_length, "max_length")
  if (!is.numeric(se) || length(se) != 1L || is.na(se) || se <= 0 || se > 1) {
    .cdcat_abort("`se` must be a single number in (0, 1].")
  }
  if (!is.numeric(second) || length(second) != 1L || is.na(second) ||
      second < 0 || second > 1) {
    .cdcat_abort("`second` must be a single number in [0, 1].")
  }
  structure(list(type = "dual", se = se, second = second,
                 max_length = max_length),
            class = "p01_stop")
}


#' Stop when the heaviest distance weight reaches a threshold
#'
#' Builds the maximum-distance-ratio (MDRM) termination rule for the
#' dichotomous parametric CD-CAT. The rule scores every attribute pattern by how
#' well its ideal response reproduces the responses given so far, converts the
#' distance into a Boltzmann weight, and stops as soon as the heaviest pattern
#' holds a share of at least `t1`. No item parameters are involved, only the
#' 0/1 ideal response `bank$irp` implied by the Q-matrix, which is why the rule
#' can be paired with a parametric selection method without a second
#' calibration. The share is a distance weight, not a posterior probability, so
#' `t1` and the posterior threshold of [p01_stop_minmax()] are not
#' interchangeable.
#'
#' @param t1 Lower bound on the largest weight share. A single numeric scalar
#'   in `(0, 1]`, default `0.8`. The rule fires when the heaviest pattern holds
#'   at least this share of the total Boltzmann weight, so a smaller `t1` stops
#'   earlier. An exact zero is rejected by the validator. Because every finite
#'   distance gets a strictly positive weight, `t1 = 1` is practically
#'   unreachable and such a test ends at `max_length`; `NA`, a non-numeric
#'   value, a vector, or a value outside the interval raises an error naming
#'   `t1`.
#' @param max_length Hard cap on test length. A single positive whole number,
#'   default `30`. It is checked before `t1`, so a test never runs past it even
#'   when the share stays below the threshold, and it is the only exit for
#'   examinees whose weights never concentrate. [p01_run()] warns when it
#'   exceeds `bank$J`, because the bank then becomes the effective cap; zero, a
#'   negative value, a non-whole number or `NA` raises an error.
#'
#' @return An object of class `p01_stop`, a list with elements:
#'   \describe{
#'     \item{`type`}{character scalar, always `"mdrm"`; [p01_run()] dispatches
#'       on it.}
#'     \item{`t1`}{numeric scalar, the validated share threshold.}
#'     \item{`max_length`}{integer scalar, the validated cap.}
#'   }
#'   `print()` shows `<p01_stop> MDRM: largest share >= t1` with the cap and
#'   returns the object invisibly.
#'
#' @details
#' Let \eqn{A_t} be the items answered after \eqn{t} items, \eqn{y_j} the
#' observed 0/1 response to item \eqn{j}, and \eqn{\eta_{jm}} the ideal response
#' of pattern \eqn{\alpha_m} on item \eqn{j}, i.e. `bank$irp[j, m]`. The
#' distance and the normalized weight of pattern \eqn{m} are
#' \deqn{d_m = \sum_{j \in A_t} \left| \eta_{jm} - y_j \right|, \qquad
#'   w_m = \frac{\exp(-d_m)}{\sum_{l=1}^{2^K} \exp(-d_l)},}
#' and, writing \eqn{w_{(1)} \ge w_{(2)} \ge \ldots} for the sorted weights, the
#' rule stops when
#' \deqn{w_{(1)} \ge \mathrm{t1},}
#' or when \eqn{t \ge} `max_length`. A pattern whose ideal responses match the
#' observed ones on every answered item has \eqn{d_m = 0} and therefore the
#' largest possible weight.
#'
#' The variable-length framework is that of Hsu et al. (2013); replacing their
#' posterior probabilities by distance weights is this package's
#' nonparametric form of the rule, so `t1` is not one of their thresholds and
#' the two numbers are not comparable.
#'
#' Three properties follow from this definition:
#' \itemize{
#'   \item the distances are integers, so patterns that agree on the attributes
#'     measured by the answered items tie exactly. The heaviest share is then at
#'     most one over the number of tied patterns, and a `t1` above that bound
#'     can never be reached: the test runs to the cap instead of failing;
#'   \item the weights are not a posterior. They depend only on the ideal
#'     responses, not on `bank$p1`, so a bank with flat item response functions
#'     gives the same decisions as a highly discriminating one;
#'   \item the rule reads `bank$irp`. A bank-like object without that field
#'     raises an error instead of falling back to another distance.
#' }
#' On an empty test every \eqn{d_m} is 0, so all weights equal \eqn{1/2^K} and
#' \eqn{w_{(1)} = 1/2^K}; the decision function nevertheless refuses to stop
#' before the first item, and [p01_run()] always administers item 1 first.
#' The constructor raises an error when `t1` is outside `(0, 1]` or
#' `max_length` is not a single whole number of at least 1, and [p01_run()]
#' rejects an object that is not a `p01_stop`. One decision costs
#' \eqn{O(|A_t| 2^K)} for the distances plus \eqn{O(2^K \log 2^K)} for the
#' sort; the 20-examinee run of the example takes about 0.2 s.
#'
#' @references
#' Hsu, C.-L., Wang, W.-C., & Chen, S.-Y. (2013). Variable-length computerized
#' adaptive testing based on cognitive diagnosis models. \emph{Applied
#' Psychological Measurement}, 37(7), 563--582.
#' \doi{10.1177/0146621613488642}
#'
#' @seealso [p01_stop_drdsm()] for the version that also constrains the
#'   runner-up; [p01_stop_ndbi()] for the version that looks at the remaining
#'   items; [p01_stop_minmax()] for the posterior-based single-threshold rule;
#'   [p01_run()] for the main loop.
#' @family p01 termination
#'
#' @examples
#' ## ---- 1) the rule object
#' st <- p01_stop_mdrm(t1 = 0.8, max_length = 20)
#' st
#' c(t1 = st$t1, cap = st$max_length)     # 0.8 20.0
#'
#' ## ---- 2) the run, and the weight vector behind the decision
#' Q  <- p01_gen_Q(K = 3, J = 20, seed = 1)
#' gs <- cbind(g = rep(0.15, 20), s = rep(0.10, 20))
#' bank <- p01_gen_bank(Q, model = "DINA", gs.parm = gs)
#' d  <- p01_gen_data(Q, N = 20, model = "DINA", gs.parm = gs, seed = 2)
#' out <- p01_run(bank, d$dat, selection = "PWKL",
#'                termination = p01_stop_mdrm(0.8, 20),
#'                truth = d$attribute, seed = 3)
#' range(out$test_length)                 # 4 20
#' sum(out$test_length == 20)             # 12 of 20 reached the cap
#'
#' ## reproduce the terminal weights of examinee 1 from the ideal responses
#' items <- out$administered[[1]]
#' resp  <- out$responses[[1]]
#' dist  <- colSums(abs(bank$irp[items, , drop = FALSE] - resp))
#' w     <- exp(-dist); w <- w / sum(w)
#' round(sort(w, decreasing = TRUE)[1:3], 4)   # 0.8052 0.1090 0.0401
#' length(items)                          # 6: the share reached 0.8 here
#'
#' ## ---- 3) t1 = 1 is practically unreachable, so the cap ends every test
#' capped <- p01_run(bank, d$dat, selection = "PWKL",
#'                   termination = p01_stop_mdrm(1, 5),
#'                   truth = d$attribute, seed = 3)
#' range(capped$test_length)              # 5 5
#' tryCatch(p01_stop_mdrm(t1 = 0), error = function(e) conditionMessage(e))
#' tryCatch(p01_stop_mdrm(t1 = 1.2), error = function(e) conditionMessage(e))
#' @export
p01_stop_mdrm <- function(t1 = 0.8, max_length = 30L) {
  max_length <- .p01_check_count(max_length, "max_length")
  if (!is.numeric(t1) || length(t1) != 1L || is.na(t1) || t1 <= 0 || t1 > 1) {
    .cdcat_abort("`t1` must be a single number in (0, 1].")
  }
  structure(list(type = "mdrm", t1 = t1, max_length = max_length),
            class = "p01_stop")
}


#' Stop when the top distance weight dominates and the runner-up is small
#'
#' Builds the distance-ratio dual-standard (DRDSM) termination rule for the
#' dichotomous parametric CD-CAT: the MDRM rule of [p01_stop_mdrm()] plus a
#' second condition on the runner-up. The test stops only when the heaviest
#' attribute pattern holds at least `t1` of the Boltzmann weight **and** the
#' second heaviest holds at most `t2`. The second condition keeps the test
#' running while two patterns are still close on their ideal responses, which
#' the single-threshold rule would already stop. Unlike [p01_stop_dual()],
#' which thresholds the posterior, both numbers here are shares of distance
#' weights computed from `bank$irp`, and `t2` is an absolute share rather than a
#' ratio to the leader.
#'
#' @param t1 Lower bound on the largest weight share. A single numeric scalar
#'   in `(0, 1]`, default `0.8`. The first condition is exactly the MDRM
#'   condition, so smaller values stop earlier; an exact zero is rejected by
#'   the validator. `NA`, a non-numeric value, a vector, or a value outside the
#'   interval raises an error naming `t1`.
#' @param t2 Upper bound on the second largest weight share. A single numeric
#'   scalar in `[0, 1]`, default `0.1`. Because the shares sum to one,
#'   \eqn{w_{(1)} \ge \mathrm{t1}} already forces
#'   \eqn{w_{(2)} \le 1 - \mathrm{t1}}; the second
#'   condition is therefore vacuous when `t2 >= 1 - t1`, and the rule then
#'   behaves exactly like MDRM. `t2 = 0` is accepted but can never be met,
#'   because every pattern has a strictly positive weight, so a test with
#'   `t2 = 0` always runs to `max_length`. `NA`, a non-numeric value, a vector,
#'   or a value outside `[0, 1]` raises an error naming `t2`.
#' @param max_length Hard cap on test length. A single positive whole number,
#'   default `30`. It is checked before both thresholds, so a test never runs
#'   past it even when the two leading shares stay close. [p01_run()] warns
#'   when it exceeds `bank$J`, because the bank then becomes the effective cap;
#'   zero, a negative value, a non-whole number or `NA` raises an error.
#'
#' @return An object of class `p01_stop`, a list with elements:
#'   \describe{
#'     \item{`type`}{character scalar, always `"drdsm"`; [p01_run()] dispatches
#'       on it.}
#'     \item{`t1`}{numeric scalar, the validated floor on the largest share.}
#'     \item{`t2`}{numeric scalar, the validated ceiling on the second
#'       largest share.}
#'     \item{`max_length`}{integer scalar, the validated cap.}
#'   }
#'   `print()` shows both shares and the cap and returns the object invisibly.
#'
#' @details
#' With \eqn{w_m}, \eqn{d_m} and \eqn{A_t} as in [p01_stop_mdrm()], and
#' \eqn{w_{(1)} \ge w_{(2)} \ge \ldots} the sorted weights, the rule stops
#' after \eqn{t} items when
#' \deqn{w_{(1)} \ge \mathrm{t1} \quad \mathrm{and} \quad
#'   w_{(2)} \le \mathrm{t2},}
#' or when \eqn{t \ge} `max_length`, whichever comes first. Both thresholds are
#' compared with an absolute share in `(0, 1]`, so the two conditions are on the
#' same scale; this is the difference from the posterior rule [p01_stop_dual()],
#' where the second threshold applies to \eqn{\pi_{(2)} / \pi_{(1)}}.
#'
#' The variable-length framework is that of Hsu et al. (2013); replacing their
#' posterior probabilities by distance weights is this package's
#' nonparametric form of the rule, so `t1` and `t2` are not their thresholds.
#'
#' Three edge cases follow:
#' \itemize{
#'   \item if `t2 >= 1 - t1` the second condition is implied by the first and
#'     the rule is observationally identical to MDRM. The defaults 0.8 and 0.1
#'     keep it binding;
#'   \item `t2 = 0` can never fire: the distances are finite integers, so every
#'     \eqn{\exp(-d_m)} is strictly positive and so is \eqn{w_{(2)}}. The test
#'     then always reaches `max_length`, which makes `t2 = 0` a compact way to
#'     request a full-length test with an MDRM-style diagnostic;
#'   \item ties are common because the distances are integers; a tie at the top
#'     gives \eqn{w_{(1)} = w_{(2)}}, so a small `t2` keeps the test running
#'     until the ideal responses separate the two patterns.
#' }
#' On an empty test all weights equal \eqn{1/2^K}, but the decision function
#' refuses to stop before the first item, and [p01_run()] always administers
#' item 1 first. A bank-like object without `irp` raises an error. The
#' constructor raises an error when `t1` is outside `(0, 1]`, when `t2` is
#' outside `[0, 1]`, or when `max_length` is not a single whole number of at
#' least 1. One decision costs \eqn{O(|A_t| 2^K)} plus a sort of length
#' \eqn{2^K}; the 20-examinee run of the example takes about 0.2 s.
#'
#' @references
#' Hsu, C.-L., Wang, W.-C., & Chen, S.-Y. (2013). Variable-length computerized
#' adaptive testing based on cognitive diagnosis models. \emph{Applied
#' Psychological Measurement}, 37(7), 563--582.
#' \doi{10.1177/0146621613488642}
#'
#' @seealso [p01_stop_mdrm()] for the single-threshold version;
#'   [p01_stop_ndbi()] for the rule that looks at the remaining items;
#'   [p01_stop_dual()] for the posterior version with a ratio threshold;
#'   [p01_run()] for the main loop.
#' @family p01 termination
#'
#' @examples
#' ## ---- 1) the rule object
#' st <- p01_stop_drdsm(t1 = 0.8, t2 = 0.1, max_length = 20)
#' st
#' c(t1 = st$t1, t2 = st$t2, cap = st$max_length)   # 0.8 0.1 20.0
#'
#' ## ---- 2) the runner-up condition delays the stop by one item
#' Q  <- p01_gen_Q(K = 3, J = 20, seed = 1)
#' gs <- cbind(g = rep(0.15, 20), s = rep(0.10, 20))
#' bank <- p01_gen_bank(Q, model = "DINA", gs.parm = gs)
#' d  <- p01_gen_data(Q, N = 20, model = "DINA", gs.parm = gs, seed = 2)
#' out <- p01_run(bank, d$dat, selection = "PWKL",
#'                termination = p01_stop_drdsm(0.8, 0.1, 20),
#'                truth = d$attribute, seed = 3)
#' range(out$test_length)                 # 4 20
#' shares <- function(items, resp) {
#'   dd <- colSums(abs(bank$irp[items, , drop = FALSE] - resp))
#'   sort(exp(-dd) / sum(exp(-dd)), decreasing = TRUE)
#' }
#' it <- out$administered[[1]]; rs <- out$responses[[1]]
#' round(shares(it[1:6], rs[1:6])[1:2], 4)    # 0.8052 0.1090: t1 holds, t2 not
#' round(shares(it[1:7], rs[1:7])[1:2], 4)    # 0.8679 0.0432: both hold
#' length(it)                                 # 7: stopped at the seventh item
#'
#' ## ---- 3) t2 = 0 is legal but can never be met
#' full <- p01_run(bank, d$dat, selection = "PWKL",
#'                 termination = p01_stop_drdsm(0.8, 0, 20),
#'                 truth = d$attribute, seed = 3)
#' range(full$test_length)                # 20 20: the cap ends every test
#' tryCatch(p01_stop_drdsm(t1 = 0), error = function(e) conditionMessage(e))
#' tryCatch(p01_stop_drdsm(t2 = -0.1), error = function(e) conditionMessage(e))
#' @export
p01_stop_drdsm <- function(t1 = 0.8, t2 = 0.1, max_length = 30L) {
  max_length <- .p01_check_count(max_length, "max_length")
  if (!is.numeric(t1) || length(t1) != 1L || is.na(t1) || t1 <= 0 || t1 > 1) {
    .cdcat_abort("`t1` must be a single number in (0, 1].")
  }
  if (!is.numeric(t2) || length(t2) != 1L || is.na(t2) || t2 < 0 || t2 > 1) {
    .cdcat_abort("`t2` must be a single number in [0, 1].")
  }
  structure(list(type = "drdsm", t1 = t1, t2 = t2,
                 max_length = max_length),
            class = "p01_stop")
}


#' Stop when no remaining item can still separate the patterns
#'
#' Builds an NDBI termination rule for the dichotomous parametric CD-CAT.
#' Using the distance weights of [p01_stop_mdrm()], the expected ideal response
#' of item \eqn{j} is \eqn{p_j = \sum_m w_m \eta_{jm}}, and the item's
#' nonparametric discrimination index is \eqn{p_j (1 - p_j)}: it is largest
#' when the item splits the weight mass evenly and falls towards zero for items
#' the examinee is almost certain to pass or almost certain to fail. The test
#' stops when every remaining item has an index below `tau` **and** the
#' heaviest pattern weight has reached `min_weight`. The rule therefore asks a
#' different question from [p01_stop_mdrm()]: not "is one pattern already
#' dominant?" but "could another item still change the decision?".
#'
#' @param tau Upper bound on the NDBI of the remaining items. A single numeric
#'   scalar in `(0, 0.25]`, default `0.2`; 0.25 is the largest value
#'   \eqn{p(1 - p)} can take, so a threshold above it would fire whenever the
#'   weight condition holds and is rejected. The comparison is strict, so
#'   \eqn{\mathrm{NDBI} = \mathrm{tau}} does not stop the test, and an exact zero is
#'   rejected rather than silently disabling the condition. `NA`, a
#'   non-numeric value, a vector, or a value outside `(0, 0.25]` raises an
#'   error naming `tau`.
#' @param min_weight Lower bound on the heaviest pattern weight. A single
#'   numeric scalar in `[0, 1]`, default `0.5`. The NDBI condition is checked
#'   only after the mode weight has reached this value, so the test cannot stop
#'   while the weights are still spread out even if no remaining item is
#'   informative. The published rule has no such guard; the default 0.5 is
#'   kept for consistency with the reference implementation, `0` gives the
#'   pure NDBI rule, and `1` can only be met by a degenerate weight vector.
#'   This is a distance weight, not a posterior probability. `NA`, a
#'   non-numeric value, a vector, or a value outside `[0, 1]` raises an error
#'   naming `min_weight`.
#' @param max_length Hard cap on test length. A single positive whole number,
#'   default `30`. It is checked before both conditions, so a test never runs
#'   past it. [p01_run()] warns when it exceeds `bank$J`, because the bank then
#'   becomes the effective cap; zero, a negative value, a non-whole number or
#'   `NA` raises an error.
#'
#' @return An object of class `p01_stop`, a list with elements:
#'   \describe{
#'     \item{`type`}{character scalar, always `"ndbi"`; [p01_run()] dispatches
#'       on it.}
#'     \item{`tau`}{numeric scalar, the validated NDBI ceiling.}
#'     \item{`min_weight`}{numeric scalar, the validated weight floor.}
#'     \item{`max_length`}{integer scalar, the validated cap.}
#'   }
#'   `print()` shows `<p01_stop> NDBI: remaining NDBI < tau` with
#'   `min_weight` and the cap, and returns the object invisibly.
#'
#' @details
#' Let \eqn{A_t} be the items answered after \eqn{t} items, \eqn{w_m} the
#' Boltzmann weight of pattern \eqn{\alpha_m} defined in [p01_stop_mdrm()], and
#' \eqn{\eta_{jm}} its ideal response on item \eqn{j}. The index of a remaining
#' item and the rule are
#' \deqn{p_j = \sum_{m=1}^{2^K} w_m \, \eta_{jm}, \qquad
#'   \mathrm{NDBI}_j = p_j (1 - p_j),}
#' \deqn{\max_{j \notin A_t} \mathrm{NDBI}_j < \mathrm{tau} \quad
#'   \mathrm{and} \quad w_{(1)} \ge \mathrm{min\_weight},}
#' or the test stops when \eqn{t \ge} `max_length`. Since \eqn{p_j} is in
#' `[0, 1]`, \eqn{\mathrm{NDBI}_j} is in `[0, 0.25]`, which is why `tau` cannot
#' exceed 0.25.
#'
#' The variable-length framework is that of Hsu et al. (2013); the
#' distance-weight index in place of their posterior is this package's
#' nonparametric form of the rule, so `tau` is not one of their thresholds.
#'
#' Interpretation and traps:
#' \itemize{
#'   \item \eqn{p_j} is a weighted ideal score, not a posterior-predictive
#'     probability: the weights are \eqn{\exp(-d_m)} on ideal responses, not
#'     the posterior over patterns. The same index in the polytomous
#'     parametric module is built on a posterior, and the two numbers are not
#'     interchangeable;
#'   \item the maximization runs over the items not yet administered, so a
#'     large NDBI on an answered item does not keep the test going. Once every
#'     item has been administered the maximum over an empty set is taken as 0
#'     by convention;
#'   \item NDBI need not fall monotonically: the weights move as evidence
#'     accumulates, so an item can look informative again after the next
#'     response. The rule is re-evaluated from scratch at every step;
#'   \item the comparison is strict, so `tau = 0.25` still requires
#'     \eqn{p_j \ne 0.5} for every remaining item.
#' }
#' On an empty test all weights equal \eqn{1/2^K} and \eqn{p_j} is the column
#' mean of the ideal response of item \eqn{j}, but the decision function
#' refuses to stop before the first item and [p01_run()] always administers
#' item 1 first. A bank-like object without `irp` raises an error. The
#' constructor raises an error when `tau` is outside `(0, 0.25]`, when
#' `min_weight` is outside `[0, 1]`, or when `max_length` is not a single whole
#' number of at least 1. One decision costs \eqn{O(|A_t| 2^K)} for the weights
#' plus \eqn{O(J 2^K)} for the \eqn{p_j}; the 20-examinee run of the example
#' takes about 0.2 s.
#'
#' @references
#' Hsu, C.-L., Wang, W.-C., & Chen, S.-Y. (2013). Variable-length computerized
#' adaptive testing based on cognitive diagnosis models. \emph{Applied
#' Psychological Measurement}, 37(7), 563--582.
#' \doi{10.1177/0146621613488642}
#'
#' @seealso [p01_stop_mdrm()] and [p01_stop_drdsm()] for the weight-only
#'   rules; [p01_stop_minmax()] for the posterior rule that ignores the
#'   remaining items; [p01_run()] for the main loop.
#' @family p01 termination
#'
#' @examples
#' ## ---- 1) the rule object
#' st <- p01_stop_ndbi(tau = 0.2, min_weight = 0.5, max_length = 20)
#' st
#' c(tau = st$tau, min_weight = st$min_weight)   # 0.2 0.5
#'
#' ## ---- 2) both parts of the rule at the final state of examinee 1
#' Q  <- p01_gen_Q(K = 3, J = 20, seed = 1)
#' gs <- cbind(g = rep(0.15, 20), s = rep(0.10, 20))
#' bank <- p01_gen_bank(Q, model = "DINA", gs.parm = gs)
#' d  <- p01_gen_data(Q, N = 20, model = "DINA", gs.parm = gs, seed = 2)
#' out <- p01_run(bank, d$dat, selection = "PWKL",
#'                termination = p01_stop_ndbi(0.2, 0.5, 20),
#'                truth = d$attribute, seed = 3)
#' range(out$test_length)                 # 3 20
#' sum(out$test_length == 20)             # 6 of 20 reached the cap
#' items <- out$administered[[1]]; resp <- out$responses[[1]]
#' w <- exp(-colSums(abs(bank$irp[items, , drop = FALSE] - resp)))
#' w <- w / sum(w)
#' pj <- as.numeric(bank$irp %*% w)
#' remain <- setdiff(seq_len(bank$J), items)
#' c(best_weight = round(max(w), 4),
#'   max_ndbi = round(max((pj * (1 - pj))[remain]), 4))
#' ## best_weight 0.7017, max_ndbi 0.1620: both conditions hold at item 5
#' length(items)                          # 5
#'
#' ## ---- 3) tau is bounded by 1/4, and smaller values stop later
#' tryCatch(p01_stop_ndbi(tau = 0.3), error = function(e) conditionMessage(e))
#' tryCatch(p01_stop_ndbi(tau = 0), error = function(e) conditionMessage(e))
#' late <- p01_run(bank, d$dat, selection = "PWKL",
#'                 termination = p01_stop_ndbi(0.05, 0.5, 20),
#'                 truth = d$attribute, seed = 3)
#' range(late$test_length)                # 6 20
#' @export
p01_stop_ndbi <- function(tau = 0.2, min_weight = 0.5, max_length = 30L) {
  max_length <- .p01_check_count(max_length, "max_length")
  if (!is.numeric(tau) || length(tau) != 1L || is.na(tau) ||
      tau <= 0 || tau > 0.25) {
    .cdcat_abort("`tau` must be a single number in (0, 0.25].")
  }
  if (!is.numeric(min_weight) || length(min_weight) != 1L ||
      is.na(min_weight) || min_weight < 0 || min_weight > 1) {
    .cdcat_abort("`min_weight` must be a single number in [0, 1].")
  }
  structure(list(type = "ndbi", tau = tau, min_weight = min_weight,
                 max_length = max_length),
            class = "p01_stop")
}


#' Stop when the modal posterior reaches a threshold
#'
#' Builds the minmax termination rule of Hsu et al. (2013) for the dichotomous
#' parametric CD-CAT: after every item the posterior over the \eqn{2^K}
#' attribute patterns is updated from the item response functions in
#' `bank$p1`, and the test stops as soon as the largest posterior probability
#' reaches `max_post`. It is the simplest of the posterior rules: a single
#' number, no condition on the runner-up and no reference to the remaining
#' items. The threshold is a probability over patterns, so it has a direct
#' reading -- "stop when the modal pattern is this certain" -- and is not
#' interchangeable with the distance-weight threshold of [p01_stop_mdrm()].
#'
#' @param max_post Lower bound on the modal posterior. A single numeric scalar
#'   in `(0, 1]`, default `0.85`. The rule fires when
#'   \eqn{\max_m \pi_m \ge \mathrm{max\_post}}, so a smaller value stops earlier and
#'   `max_post = 1` can only be met by a degenerate posterior; an exact zero is
#'   rejected by the validator. `NA`, a non-numeric value, a vector, or a value
#'   outside the interval raises an error naming `max_post`.
#' @param max_length Hard cap on test length. A single positive whole number,
#'   default `40`. It is checked before the threshold, so a test never runs past
#'   it even when the posterior never concentrates; it is the only exit for
#'   examinees whose modal posterior stays below `max_post`. [p01_run()] warns
#'   when it exceeds `bank$J`, because the bank then becomes the effective cap;
#'   zero, a negative value, a non-whole number or `NA` raises an error.
#'
#' @return An object of class `p01_stop`, a list with elements:
#'   \describe{
#'     \item{`type`}{character scalar, always `"minmax"`; [p01_run()]
#'       dispatches on it.}
#'     \item{`max_post`}{numeric scalar, the validated posterior floor.}
#'     \item{`max_length`}{integer scalar, the validated cap.}
#'   }
#'   `print()` shows `<p01_stop> minmax: mode posterior >= max_post` with the
#'   cap and returns the object invisibly.
#'
#' @details
#' Write \eqn{\pi_m} for the posterior probability of pattern \eqn{\alpha_m},
#' \eqn{m = 1..2^K}, in the row order of `bank$ks`. The rule stops after
#' \eqn{t} items when
#' \deqn{\max_{m=1}^{2^K} \pi_m \ge \mathrm{max\_post},}
#' or when \eqn{t \ge} `max_length`, whichever comes first. The posterior is
#' supplied by the main loop, which updates it with [p01_update()] and starts
#' from a uniform prior unless `prior` was given to [p01_run()]; the rule only
#' reads the vector `post` and does not renormalize it.
#'
#' Because the posterior sums to one, two boundary facts follow:
#' \itemize{
#'   \item \eqn{\max_m \pi_m > 0.5} implies a unique modal pattern: two tied
#'     leaders would each hold at most 0.5. A `max_post` above 0.5 therefore
#'     stops only after the posterior has broken every tie at the top;
#'   \item for \eqn{K = 1} the largest of the two posteriors is at least 0.5 by
#'     construction, so any `max_post <= 0.5` ends the test after the first
#'     item, and only values above 0.5 ask for further evidence.
#' }
#' On an empty test the posterior is uniform,
#' \eqn{\max_m \pi_m = 1/2^K}, so a rule with `max_post <= 1/2^K` would stop at
#' zero items when the decision is called directly; [p01_run()] always
#' administers item 1 before asking, so a run never ends empty. When
#' `max_length` is reached the threshold is not consulted. The constructor
#' raises an error when `max_post` is outside
#' `(0, 1]` or `max_length` is not a single whole number of at least 1, and
#' [p01_run()] rejects an object that is not a `p01_stop`. The decision costs
#' \eqn{O(2^K)} because it only takes a maximum; the 20-examinee run of the
#' example takes about 0.2 s.
#'
#' @references
#' Hsu, C.-L., Wang, W.-C., & Chen, S.-Y. (2013). Variable-length computerized
#' adaptive testing based on cognitive diagnosis models. \emph{Applied
#' Psychological Measurement}, 37(7), 563--582.
#' \doi{10.1177/0146621613488642}
#'
#' @seealso [p01_stop_dual()] for the rule that adds a condition on the
#'   runner-up; [p01_stop_mdrm()] for the distance-weight analogue;
#'   [p01_update()] for the posterior update; [p01_run()] for the main loop.
#' @family p01 termination
#'
#' @examples
#' ## ---- 1) the rule object
#' st <- p01_stop_minmax(max_post = 0.85, max_length = 20)
#' st
#' c(max_post = st$max_post, cap = st$max_length)   # 0.85 20.00
#'
#' ## ---- 2) a run: every early stop meets the threshold
#' Q  <- p01_gen_Q(K = 3, J = 20, seed = 1)
#' gs <- cbind(g = rep(0.15, 20), s = rep(0.10, 20))
#' bank <- p01_gen_bank(Q, model = "DINA", gs.parm = gs)
#' d  <- p01_gen_data(Q, N = 20, model = "DINA", gs.parm = gs, seed = 2)
#' out <- p01_run(bank, d$dat, selection = "PWKL",
#'                termination = p01_stop_minmax(0.85, 20),
#'                truth = d$attribute, seed = 3)
#' range(out$test_length)                 # 4 20
#' round(mean(out$test_length), 2)        # 12.9
#' top <- apply(out$post, 1, max)
#' all(top[out$test_length < 20] >= 0.85) # TRUE
#'
#' ## ---- 3) a stricter threshold keeps more tests at the cap
#' strict <- p01_run(bank, d$dat, selection = "PWKL",
#'                   termination = p01_stop_minmax(0.95, 20),
#'                   truth = d$attribute, seed = 3)
#' round(mean(strict$test_length), 2)     # 13.95
#' sum(strict$test_length == 20)          # 12 of 20
#' tryCatch(p01_stop_minmax(0), error = function(e) conditionMessage(e))
#' tryCatch(p01_stop_minmax(1.5), error = function(e) conditionMessage(e))
#' @export
p01_stop_minmax <- function(max_post = 0.85, max_length = 40L) {
  max_length <- .p01_check_count(max_length, "max_length")
  if (!is.numeric(max_post) || length(max_post) != 1L || is.na(max_post) ||
      max_post <= 0 || max_post > 1) {
    .cdcat_abort("`max_post` must be a single number in (0, 1].")
  }
  structure(list(type = "minmax", max_post = max_post,
                 max_length = max_length),
            class = "p01_stop")
}


#' Boltzmann weights of each pattern given the answered part
#'
#' `d_m` is the sum of absolute differences between the ideal response of pattern m and the responses on the administered items,
#' `d_m` is the absolute difference between pattern m's ideal responses and the
#' observed responses on the items answered so far; the weight is
#'
#' @param irp `J x 2^K` ideal response matrix.
#' @param responses Responses to the administered items (aligned with `administered`).
#' @param administered Administered item IDs.
#' @return A normalized weight vector, length `2^K`.
#' @param irp `J x 2^K` ideal response matrix.
#' @param responses Responses of the answered items (aligned with
#'   `administered`).
#' @param administered Items answered.
#' @return Normalized weight vector of length `2^K`.
#' @noRd
.p01_boltzmann <- function(irp, responses, administered) {
  d <- colSums(abs(irp[administered, , drop = FALSE] - responses))
  w <- exp(-d)
  w / sum(w)
}


#' Weight shares of the largest and second largest patterns
#' @param bank An item bank (requires `irp`).
#' @param ctx Administration context.
#' @return A named vector with `first`, `second`, and `top`.
#' Weight shares of the heaviest and second heaviest pattern
#' @param bank Bank (needs `irp`).
#' @param ctx Administration context.
#' @return Named vector `first`, `second`, `top`.
#' @noRd
.p01_ratio_shares <- function(bank, ctx) {
  if (is.null(bank$irp)) {
    .cdcat_abort("The distance-ratio termination rule needs a bank that carries ideal responses (`irp`).")
  }
  w <- .p01_boltzmann(bank$irp, ctx$responses, ctx$administered)
  s <- sort(w, decreasing = TRUE)
  c(first  = unname(s[1] / sum(w)),
    second = if (length(s) > 1L) unname(s[2] / sum(w)) else 0,
    top    = unname(s[1]))
}


#' Maximum NDBI of the remaining items and the weight of the best pattern
#' @param bank An item bank (requires `irp`).
#' @param ctx Administration context.
#' @return A list; `max` is the largest NDBI among the remaining items and `top_weight` is the largest pattern weight.
#' Largest NDBI among the remaining items and the best pattern's weight
#' @param bank Bank (needs `irp`).
#' @param ctx Administration context.
#' @return A list: `max` is the largest NDBI among remaining items,
#'   `top_weight` is the largest pattern weight.
#' @noRd
.p01_ndbi <- function(bank, ctx) {
  if (is.null(bank$irp)) {
    .cdcat_abort("The NDBI termination rule needs a bank that carries ideal responses (`irp`).")
  }
  w <- .p01_boltzmann(bank$irp, ctx$responses, ctx$administered)
  p <- as.numeric(bank$irp %*% w)
  ndbi <- p * (1 - p)
  remaining <- setdiff(seq_len(bank$J), ctx$administered)
  list(max = if (length(remaining)) max(ndbi[remaining]) else 0,
       top_weight = max(w))
}


#' Should the test stop?
#'
#' The single termination decision. `max_length` is checked first, so no rule can
#' ever exceed it.
#'
#' @param stop A `p01_stop` object.
#' @param post Current posterior.
#' @param n_administered Number of administered items.
#' @param bank An item bank.
#' @param ctx Administration context.
#' @return A logical scalar.
#' @param stop A `p01_stop` object.
#' @param post Current posterior.
#' @param n_administered Number of items answered.
#' @param bank Bank.
#' @param ctx Administration context.
#' @return A logical scalar.
#' @noRd
.p01_should_stop <- function(stop, post, n_administered, bank = NULL,
                             ctx = NULL) {
  if (n_administered >= stop$max_length) return(TRUE)
  if (stop$type == "fixed") return(n_administered >= stop$length)

  if (stop$type == "minmax") return(max(post) >= stop$max_post)

  if (stop$type == "dual") {
    ord <- sort(post, decreasing = TRUE)
    top <- ord[1]
    second <- if (length(ord) > 1L) ord[2] else 0
    return(top >= stop$se && second / top <= stop$second)
  }

  ## the three rules below never stop while nothing has been answered yet
  if (is.null(ctx) || !length(ctx$administered)) return(FALSE)

  if (stop$type %in% c("mdrm", "drdsm")) {
    sh <- .p01_ratio_shares(bank, ctx)
    hit <- sh[["first"]] >= stop$t1
    if (stop$type == "drdsm") hit <- hit && sh[["second"]] <= stop$t2
    return(isTRUE(hit))
  }

  if (stop$type == "ndbi") {
    nd <- .p01_ndbi(bank, ctx)
    return(nd$max < stop$tau && nd$top_weight >= stop$min_weight)
  }

  FALSE
}


#' @export
print.p01_stop <- function(x, ...) {
  if (x$type == "fixed") {
    cat("<p01_stop> fixed:", x$length, "items\n")
  } else if (x$type == "dual") {
    cat("<p01_stop> dual: mode posterior >=", x$se, "with second/max <=", x$second,
        "and max length", x$max_length, "items\n")
  } else if (x$type == "mdrm") {
    cat("<p01_stop> MDRM: largest share >=", x$t1, "with max length", x$max_length, "items\n")
  } else if (x$type == "drdsm") {
    cat("<p01_stop> DRDSM: largest share >=", x$t1, "with second share <=", x$t2,
        "and max length", x$max_length, "items\n")
  } else if (x$type == "ndbi") {
    cat("<p01_stop> NDBI: remaining NDBI <", x$tau, "with best weight >=",
        x$min_weight, "and max length", x$max_length, "items\n")
  } else if (x$type == "minmax") {
    cat("<p01_stop> minmax: mode posterior >=", x$max_post,
        "with max length", x$max_length, "items\n")
  }
  invisible(x)
}
