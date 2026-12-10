# =============================================================================
# p01-estimate.R  --  posterior update and attribute estimation
# -----------------------------------------------------------------------------
# Answering one item does two things:
#   1. p01_update()   multiply the posterior by this item's P(X = 1 | alpha)
# Answering one item does two things:
#   1. p01_update()   multiply the posterior by this item's P(X = 1 | alpha)
#   2. p01_estimate() pick one mastery pattern from the posterior (or likelihood)
#
# The three estimators differ as follows:
#   MAP  pattern with the largest posterior  (needs a prior, robust to extremes)
#   EAP  per-attribute marginal >= 0.5      (attributes need not be coherent)
# The three estimators differ as follows:
#   MAP  pattern with the largest posterior   (needs a prior, robust to extremes)
#   EAP  per-attribute marginal >= 0.5        (attributes need not be coherent)
#   MLE  pattern with the largest likelihood  (no prior, unstable early on)
#
# [TIES] Tied maxima are broken at random. That is what the reference
# implementations do; it avoids always picking 00000 and depends on the seed.
# [TIES] When several patterns have exactly the same posterior one is drawn at
# random. That is what the reference implementations do: it avoids "always
# 00000" and makes results depend on set.seed(), so the main loop must set the
# seed before iterating over examinees.
# =============================================================================


#' Update the posterior with one dichotomous response
#'
#' Applies one step of Bayes' rule to the posterior over the \eqn{2^K}
#' attribute patterns: each pattern's current probability is multiplied by the
#' probability that the pattern gives the observed response, and the product is
#' rescaled to sum to one. It is the update half of the estimation loop of the
#' dichotomous parametric module; [p01_estimate()] is the other half, which
#' collapses the same distribution to a single pattern. The function needs no
#' bank, only the item's success probabilities `p`, which [p01_run()] supplies
#' as `bank$p1[item, ]` after every item. It is deterministic, consumes no
#' random numbers and costs \eqn{O(2^K)}. The catch is that `post` is trusted:
#' the result describes all earlier items only if `post` already does, so a
#' uniform `post` passed halfway through a test yields the posterior of the
#' last item alone.
#'
#' @param post Current posterior over the attribute patterns. A numeric vector
#'   of length \eqn{L = 2^K}, one entry per row of the pattern table (see
#'   [cdcat_patterns()]), in that row order; entries are probabilities in
#'   `[0, 1]` and normally sum to 1. It acts as the prior of this update, and
#'   the argument is required (there is no default). It need not sum to 1: the
#'   result is divided by its own sum, so any positive multiple gives the same
#'   answer and an unnormalized likelihood vector is accepted directly. Entries
#'   are not range-checked, so a negative entry can survive normalization. `NA`
#'   or a non-numeric value fails the class check and raises "`post` must be a
#'   numeric vector."; note that `NA` is reported as a type error, not as a
#'   missing value. Its length must equal `length(p)`, which is checked in the
#'   next step.
#' @param p Success probabilities of the administered item. A numeric vector of
#'   the same length as `post`, \eqn{p_c = P(X = 1 \mid \alpha_c)}, i.e. one
#'   column of the bank's `p1` matrix for a complete bank. Entries should lie in
#'   `[0, 1]` because they are probabilities, but only the length is validated;
#'   `NA` and `Inf` make the weighted sum non-finite and surface as the
#'   "posterior sums to 0" error rather than as a message about `p`, while a
#'   value outside the unit interval is not rejected and can return negative
#'   entries or a result that no longer is a probability vector. A length
#'   mismatch raises "`p` has length ... but the posterior has length ...".
#' @param r The observed response for that item. A single value equal to 0 or
#'   1: 1 multiplies the posterior by `p`, 0 multiplies it by `1 - p`. Any
#'   length-one value that compares equal to 0 or 1 is accepted, so `TRUE` /
#'   `FALSE` and even the string `"1"` work, while `2`, `-1`, `NA` and a vector
#'   of length other than one raise "`r` must be 0 or 1.".
#'
#' @return A numeric vector of the same length as `post`: the normalized
#'   posterior after observing `r`, with entries summing to 1 up to
#'   floating-point error. It stays in `[0, 1]` whenever `post` and `p` do.
#'   Attributes of `post` are carried over by the vectorised arithmetic, so
#'   names are preserved and a matrix `post` yields a matrix. The normalizing
#'   constant is not returned; if the marginal likelihood of the response is
#'   wanted, compute `sum(post * lik)` before the call. The result has no class
#'   and no print method, and it is a distribution, not a pattern estimate.
#'
#' @details
#' Write \eqn{\pi^{(t)}_c} for `post[c]`, \eqn{p_c} for `p[c]` and
#' \eqn{r \in \{0, 1\}} for the response. The update is
#' \deqn{\pi^{(t+1)}_c = \frac{\pi^{(t)}_c \, P(X = r \mid \alpha_c)}
#'   {\sum_{m=1}^{2^K} \pi^{(t)}_m \, P(X = r \mid \alpha_m)},}
#' with \eqn{P(X = 1 \mid \alpha_c) = p_c} and
#' \eqn{P(X = 0 \mid \alpha_c) = 1 - p_c}. The item response function behind
#' `p` is the one of the dichotomous parametric model, i.e. the G-DINA family of
#' de la Torre (2011); for a DINA item \eqn{p_c = 1 - s} on the patterns that
#' master all attributes of the item's Q-row and \eqn{p_c = g} elsewhere.
#'
#' The update is associative: applying it item by item accumulates the product
#' of the likelihood factors, which is why [p01_run()] can keep a single
#' \eqn{2^K} vector and never revisit the response history. Three consequences
#' are worth knowing:
#' \itemize{
#'   \item a pattern with `post[c] == 0` stays at exactly 0 for ever, so a
#'     hard-zero prior cannot be undone by any later response; a prior with
#'     small positive mass everywhere is safer;
#'   \item multiplying `post` by a positive constant does not change the
#'     result, which is why the function renormalizes instead of requiring a
#'     probability vector;
#'   \item skipping an item and then updating a uniform `post` describes only
#'     that item, not the whole test.
#' }
#'
#' \strong{Degenerate states.} If the observed response has probability zero
#' under every pattern that carries positive `post` -- for example `p` all zero
#' and `r` = 1, or `p` all one and `r` = 0 -- the weighted sum is zero and the
#' function raises "The posterior sums to 0: this response is impossible under
#' every attribute pattern." instead of returning `NaN`. A non-finite sum,
#' caused by an `NA` or `Inf` in `p`, triggers the same error because it fails
#' the finiteness test. No random numbers are consumed and no tie can occur.
#'
#' \strong{Cost.} One pass of \eqn{2^K} multiplications, one sum and one
#' division: microseconds for the \eqn{K \le 6} used in practice, and no memory
#' beyond the returned vector. The function is also the building block of
#' [p01_estimate()]: updating and then estimating is one item of the adaptive
#' loop.
#'
#' The function validates its input and raises an error when
#' \itemize{
#'   \item `post` is not numeric or contains `NA`;
#'   \item `p` does not have the same length as `post`;
#'   \item `r` is not a single 0 or 1;
#'   \item the normalized sum is zero or not finite, as described above.
#' }
#'
#' @references
#' de la Torre, J. (2011). The generalized DINA model framework.
#' \emph{Psychometrika}, 76(2), 179--199. \doi{10.1007/s11336-011-9207-7}
#'
#' Li, J., Ma, L., Zeng, P., & Kang, C. (2021). New item selection method
#' accommodating practical constraints in cognitive diagnostic computerized
#' adaptive testing: Maximum deviation and maximum limitation global
#' discrimination indexes. \emph{Frontiers in Psychology}, 12, 619771.
#' \doi{10.3389/fpsyg.2021.619771}
#'
#' @seealso [p01_estimate()] for the collapse of this distribution to one
#'   pattern; [p01_run()] for the loop that calls this after every item;
#'   [p01_bank()] for the bank whose `p1` column supplies `p`;
#'   [cdcat_patterns()] for the row order of `post`.
#' @family p01 estimation
#'
#' @examples
#' ## ---- 1) minimal: one item, one response, K = 2
#' ks   <- cdcat_patterns(2)          # one row per pattern
#' ks                                 # rows: 00, 10, 01, 11
#' post <- rep(0.25, 4)               # uniform prior
#' p    <- c(0.1, 0.9, 0.1, 0.9)      # an item that measures A1
#' p01_update(post, p, 1)             # 0.05 0.45 0.05 0.45
#' p01_update(post, p, 0)             # 0.45 0.05 0.45 0.05
#'
#' ## ---- 2) sequential use: a second item sharpens the distribution
#' p2   <- c(0.1, 0.1, 0.9, 0.9)      # an item that measures A2
#' post <- p01_update(post, p, 1)     # after a correct A1 item
#' post <- p01_update(post, p2, 1)    # after a correct A2 item
#' round(post, 3)                     # 0.01 0.09 0.09 0.81
#' sum(post)                          # 1
#'
#' ## ---- 3) the two error paths a caller is most likely to hit
#' tryCatch(p01_update(post, c(0, 0, 0, 0), 1),
#'          error = function(e) conditionMessage(e))
#' tryCatch(p01_update(post, p, 2),
#'          error = function(e) conditionMessage(e))
#' @export
p01_update <- function(post, p, r) {
  if (!is.numeric(post) || anyNA(post)) .cdcat_abort("`post` must be a numeric vector.")
  if (length(p) != length(post)) {
    .cdcat_abort("`p` has length ", length(p),
                 " but the posterior has length ", length(post), ".")
  }
  if (length(r) != 1L || is.na(r) || !(r %in% c(0, 1))) {
    .cdcat_abort("`r` must be 0 or 1.")
  }
  lik <- if (r == 1L) as.numeric(p) else 1 - as.numeric(p)
  new <- post * lik
  s <- sum(new)
  if (!is.finite(s) || s <= 0) {
    .cdcat_abort("The posterior sums to 0: this response is impossible under every attribute pattern.")
  }
  new / s
}


#' Estimate the attribute pattern by MAP, EAP or MLE
#'
#' Returns one 0/1 attribute pattern from the current state of a dichotomous
#' test. `"MAP"` takes the most probable pattern of the posterior, `"EAP"`
#' thresholds the posterior marginal of every attribute at 0.5, and `"MLE"`
#' takes the pattern with the largest likelihood. It is the estimation step of
#' the dichotomous parametric module, paired with [p01_update()]: the update
#' keeps a distribution, this function collapses it to a decision, and
#' [p01_run()] calls both after every item to fill `out$est`. Only the
#' posterior (or the likelihood) and a pattern table are needed, so no bank and
#' no calibration are involved. The call is cheap but not always deterministic:
#' tied maxima are broken at random.
#'
#' @param post Current posterior over the patterns. A numeric vector of length
#'   `nrow(ks)` (\eqn{2^K} for a complete pattern table), one entry per row of
#'   `ks`, in that row order (see [cdcat_patterns()]); entries are
#'   probabilities, normally in `[0, 1]` and summing to 1. There is no default.
#'   `"MAP"` maximizes it and `"EAP"` uses it as the weights of the
#'   per-attribute marginals;
#'   `"MLE"` reads it only when `lik = NULL`. MAP is invariant to a positive
#'   rescaling, but EAP is not: its 0.5 cut-off assumes a probability vector,
#'   and this function does not rescale, so pass a normalized posterior to EAP.
#'   A length mismatch raises "`post` has length ... but must equal the number
#'   of attribute patterns (...).". `NA` is not rejected and propagates (see
#'   Details).
#' @param ks Pattern table: a matrix with one row per attribute pattern and `K`
#'   columns, entries 0/1, normally `cdcat_patterns(K)` or the `ks` element of
#'   a bank. There is no default. Row order is the contract: `post[c]` must
#'   belong to `ks[c, ]`, and the returned pattern is read from the selected
#'   row. `ks` is coerced with [as.matrix()] and then to integer, so a
#'   fractional entry is truncated silently and a plain vector becomes a
#'   one-column matrix. Only 0/1 tables
#'   are meaningful; row uniqueness and a row count of exactly \eqn{2^K} are
#'   not checked. A subset table is accepted, and then EAP may return a pattern
#'   that is not one of its rows (see Details).
#' @param method Estimator to use. A character scalar, one of `"MAP"` (the
#'   default), `"EAP"` or `"MLE"`, matched with [match.arg()]. The comparison
#'   is case-sensitive and a unique prefix works (`"MA"`, `"E"`, `"ML"`), while
#'   `"M"` is ambiguous and is rejected with "'arg' should be one of ...". MAP
#'   maximizes `post`, EAP thresholds the per-attribute posterior marginals at
#'   0.5, and MLE maximizes `lik`; the choice also decides whether `post` or
#'   `lik` is the objective.
#' @param lik Likelihood of each pattern, for `"MLE"` only. A numeric vector of
#'   length `nrow(ks)`, one likelihood \eqn{L_c} per pattern \eqn{\alpha_c}, in
#'   the row order of `ks`; values need not be normalized and are typically the
#'   accumulated product of the item likelihoods that [p01_run()] keeps
#'   alongside the posterior. The
#'   default `NULL` makes MLE maximize `post` itself, which is a genuine
#'   likelihood only when the prior was uniform, so `method = "MLE"` on a
#'   non-uniform posterior with `lik = NULL` silently returns the MAP pattern.
#'   A wrong length raises "`lik` has length ... but must equal the number of
#'   attribute patterns (...).". MAP and EAP ignore `lik` entirely, including
#'   its length.
#'
#' @return An integer vector of length `ncol(ks)`, unnamed, entries 0/1, in
#'   attribute order (the columns of `ks`, normally `A1`..`AK`). MAP and MLE
#'   return a row of `ks` verbatim, so [cdcat_pattern_id()] can locate it; EAP
#'   returns the pattern implied by the marginals, which is a valid 0/1 vector
#'   but, with a subset table, need not be a row of `ks`. With a uniform `post`
#'   and no data every value ties: MAP and MLE (with `lik = NULL`) draw one
#'   pattern uniformly at random, while EAP returns all ones because every
#'   marginal is exactly 0.5 and 0.5 counts as mastered. The result has no
#'   names, no attributes and no print method.
#'
#' @details
#' Write \eqn{\pi_c} for `post[c]`, \eqn{L(\alpha_c)} for `lik[c]`, and
#' \eqn{\alpha_{ck}} for entry \eqn{(c, k)} of `ks`. The three estimators are
#' \deqn{\hat{\alpha}^{MAP} = \arg\max_{c=1}^{2^K} \pi_c,}
#' \deqn{\hat{\alpha}^{MLE} = \arg\max_{c=1}^{2^K} L(\alpha_c),}
#' \deqn{\hat{\alpha}^{EAP}_k = I\left(\sum_{c=1}^{2^K}
#'   \pi_c \, \alpha_{ck} \ge 0.5\right),}
#' where \eqn{I(\cdot)} is one when its argument is true. In the CD-CAT loop of
#' Li et al. (2021) this classification follows the posterior update and the
#' resulting pattern is what the item-selection indices are evaluated at. MAP
#' is a decision
#' about the joint posterior, EAP a decision about each marginal, and the two
#' can disagree: with `post = c(0.05, 0.45, 0.45, 0.05)` and
#' \eqn{K = 2}, both marginals are exactly 0.5 while no single pattern holds a
#' majority, so EAP returns `(1, 1)` and MAP returns `(1, 0)` or `(0, 1)`
#' depending on the tie-break. An EAP pattern can therefore be a pattern that
#' no single draw of the posterior would produce; it is still a valid 0/1
#' vector, and with the complete \eqn{2^K} table it is always a row of that
#' table.
#'
#' \strong{Ties are broken at random.} MAP and MLE compute
#' `which(v == max(v))` and, when more than one pattern attains the exact
#' maximum, draw one uniformly with [sample.int()]. The draw consumes the RNG
#' state only on ties, so [set.seed()] before a run is what makes a tied
#' estimate reproducible. The all-tie state -- a uniform `post` with no data,
#' or an all-zero vector -- therefore returns a uniformly random pattern rather
#' than always the first row. The polytomous parametric module breaks ties by
#' table order instead, so the two modules can differ on tied states even
#' though their formulas agree.
#'
#' \strong{`post` versus `lik`, and when MLE is really MLE.} `lik` is read only
#' by `"MLE"`; MAP and EAP do not even validate its length, so a stale `lik`
#' cannot corrupt them. Conversely, `lik = NULL` makes MLE maximize `post`, and
#' because a posterior is a likelihood times a prior, that is the MAP estimate
#' unless the prior was uniform. [p01_run()] avoids the confusion by passing
#' the accumulated likelihood explicitly while keeping the normalized posterior
#' for selection, so `"MLE"` there is a genuine maximum-likelihood estimate.
#'
#' \strong{Validation and degenerate input.} `ks` is coerced to integer, so
#' `0.5` becomes `0` without a warning. `NA` in `post` is not rejected: EAP
#' returns `NA` for every attribute, while MAP and MLE compare values with
#' `NA`, find no maximum and return a zero-length vector. Negative `post`
#' entries are also accepted and can reverse the ranking. The function
#' validates its input and raises an error when
#' \itemize{
#'   \item `post` does not have one entry per row of `ks`;
#'   \item `method` is `"MLE"`, `lik` is not `NULL`, and `lik` does not have
#'     one entry per row of `ks`;
#'   \item `method` is not one of the three names, or is an ambiguous
#'     abbreviation such as `"M"`.
#' }
#'
#' \strong{Cost.} MAP and MLE are one scan of length \eqn{2^K}; EAP forms the
#' \eqn{K}-vector of marginals with a matrix product, so \eqn{O(K 2^K)}. One
#' call takes microseconds at the \eqn{K \le 6} used in practice, and the only
#' allocation beyond the result is the integer copy of `ks`. The function is
#' called once per item inside [p01_run()], where item selection dominates the
#' running time by orders of magnitude.
#'
#' @references
#' de la Torre, J. (2011). The generalized DINA model framework.
#' \emph{Psychometrika}, 76(2), 179--199. \doi{10.1007/s11336-011-9207-7}
#'
#' Li, J., Ma, L., Zeng, P., & Kang, C. (2021). New item selection method
#' accommodating practical constraints in cognitive diagnostic computerized
#' adaptive testing: Maximum deviation and maximum limitation global
#' discrimination indexes. \emph{Frontiers in Psychology}, 12, 619771.
#' \doi{10.3389/fpsyg.2021.619771}
#'
#' @seealso [p01_update()] for the posterior that MAP and EAP consume;
#'   [p01_run()] for the adaptive loop that calls this after every item;
#'   [p01_indices()] and [p01_precision_curve()] for the accuracy of the
#'   resulting patterns; [cdcat_pattern_id()] to locate a returned pattern;
#'   [cdcat_patterns()] for the row order of the table.
#' @family p01 estimation
#'
#' @examples
#' ## ---- 1) minimal: one posterior, three estimators, K = 2
#' ks   <- cdcat_patterns(2)          # rows: 00, 10, 01, 11
#' post <- c(0.05, 0.85, 0.05, 0.05)  # pattern 10 dominates
#' set.seed(1)                        # only matters when a maximum is tied
#' p01_estimate(post, ks, "MAP")      # 1 0
#' p01_estimate(post, ks, "EAP")      # 1 0
#' lik  <- c(0.1, 0.1, 0.1, 0.9)
#' p01_estimate(post, ks, "MLE", lik = lik)   # 1 1
#'
#' ## ---- 2) MAP and EAP ask different questions, and MLE is not MAP
#' post <- c(0.05, 0.45, 0.45, 0.05)  # no pattern has a majority
#' p01_estimate(post, ks, "EAP")      # 1 1: both marginals equal 0.5
#' set.seed(1)
#' p01_estimate(post, ks, "MAP")      # 1 0: the tie is broken at random
#' set.seed(4)
#' p01_estimate(post, ks, "MAP")      # 0 1: another seed, another row
#' prior <- c(0.7, 0.1, 0.1, 0.1)
#' lik   <- c(0.02, 0.94, 0.02, 0.02)
#' p01_estimate(prior, ks, "MAP", lik = lik)   # 0 0: lik is ignored
#' p01_estimate(prior, ks, "MLE", lik = lik)   # 1 0: lik is maximized
#' p01_estimate(prior, ks, "MLE")              # 0 0: lik = NULL uses prior
#'
#' \donttest{
#' ## ---- 3) the same estimators inside a real adaptive sequence
#' Q  <- p01_gen_Q(K = 3, J = 12, seed = 1)
#' gs <- cbind(g = rep(0.15, 12), s = rep(0.10, 12))
#' bank <- p01_gen_bank(Q, model = "DINA", gs.parm = gs)
#' d  <- p01_gen_data(Q, N = 1, model = "DINA", gs.parm = gs, seed = 2)
#' post <- rep(1 / 8, 8)                       # 2^K = 8 patterns
#' for (j in 1:6) post <- p01_update(post, bank$p1[j, ], d$dat[1, j])
#' round(post, 3)                              # 0.025 0.151 ... 0.641
#' p01_estimate(post, bank$ks, "MAP")          # 1 1 0
#' p01_estimate(post, bank$ks, "EAP")          # 1 1 0
#' d$attribute[1, ]                            # 1 1 0: the truth
#'
#' ## the documented errors
#' tryCatch(p01_estimate(c(0.5, 0.5), bank$ks),
#'          error = function(e) conditionMessage(e))
#' tryCatch(p01_estimate(post, bank$ks, "MLE", lik = c(1, 2)),
#'          error = function(e) conditionMessage(e))
#' tryCatch(p01_estimate(post, bank$ks, "M"),
#'          error = function(e) conditionMessage(e))
#' }
#' @export
p01_estimate <- function(post, ks, method = c("MAP", "EAP", "MLE"),
                         lik = NULL) {
  method <- match.arg(method)
  ks <- as.matrix(ks)
  storage.mode(ks) <- "integer"
  if (length(post) != nrow(ks)) {
    .cdcat_abort("`post` has length ", length(post),
                 " but must equal the number of attribute patterns (", nrow(ks), ").")
  }

  ## EAP: per-attribute posterior marginal, mastered when >= 0.5
  if (method == "EAP") {
    marg <- as.numeric(crossprod(as.numeric(post), ks))
    return(as.integer(marg >= 0.5))
  }

  ## MAP uses the posterior, MLE uses the likelihood
  v <- if (method == "MLE") (lik %||% post) else post
  if (length(v) != nrow(ks)) {
    .cdcat_abort("`lik` has length ", length(v),
                 " but must equal the number of attribute patterns (", nrow(ks), ").")
  }

  best <- which(v == max(v))
  if (length(best) > 1L) best <- best[sample.int(length(best), 1L)]
  as.integer(ks[best, ])
}
