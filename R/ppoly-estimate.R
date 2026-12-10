# =============================================================================
#                       attribute estimation for polytomous scoring
# -----------------------------------------------------------------------------
# Three estimators (Gao et al. 2019, Eqs. 15-17):
#   MLE  maximum likelihood
#   MAP  maximum a posteriori (uniform prior by default)
#
#
#
# =============================================================================


#' Compute the likelihood of one response vector at a pattern
#'
#' Returns the probability that a single attribute pattern would produce the
#' responses observed so far: the product of that pattern's category
#' probabilities over the answered items. It is the likelihood factor that
#' [ppoly_post()] multiplies by a prior and [ppoly_estimate()] maximizes, and
#' it implements Eq. (7) of Gao et al. (2019) for the parametric polytomous
#' module. The framework is sequential scoring: each item is a chain of steps,
#' and `bank$probs` stores the resulting category probabilities as Eq. (2) of
#' the same paper defines them.
#'
#' The function needs a fully specified `ppoly_bank` and nothing else; it does
#' not calibrate, does not estimate and consumes no random numbers. It
#' evaluates **one** pattern, whereas the estimators evaluate all \eqn{2^K}, so
#' it is the cheap building block of a simulation or a diagnostic check.
#' Unlike [ppoly_post()] it returns an unnormalized likelihood, not a
#' distribution, and it applies no prior.
#'
#' @param bank A `ppoly_bank`, typically from [ppoly_bank()]. Only
#'   `bank$probs`, `bank$patterns`, `bank$K`, `bank$J` and `bank$max_score` are
#'   read; `probs[[j]]` must be a `(m_j + 1)` by \eqn{2^K} matrix whose columns
#'   sum to 1, which [ppoly_bank()] checks when the bank is built. Any object
#'   that does not inherit from `ppoly_bank` raises "`bank` must be a
#'   ppoly_bank.", even an unclassed list with the same elements.
#' @param responses Integer vector of length `L`, the number of answered items:
#'   `responses[i]` is the score observed on item `administered[i]`, in
#'   `0..bank$max_score[administered[i]]`, in the order of `administered`.
#'   Values are coerced with [as.integer()], so `2.9` becomes `2` silently.
#'   `NA` has no dedicated check and surfaces as base R's "missing value where
#'   TRUE/FALSE needed"; the length must equal that of `administered`.
#' @param administered Integer vector of length `L` giving the answered item
#'   indices, each in `1..bank$J`, in the order of `responses`. Repeats are
#'   allowed and each occurrence contributes its own factor, so a repeated item
#'   is treated as if it had been answered twice. `integer(0)`, together with
#'   `responses = integer(0)`, means no data; see the return value.
#' @param pattern The pattern to evaluate: either a numeric vector of length
#'   `bank$K` with entries 0/1, or a single integer in
#'   `1..nrow(bank$patterns)` naming a row of the pattern table (see
#'   [cdcat_patterns()]). A **length-one numeric is always read as a row
#'   index**, never as a pattern, so with `K >= 2` pass the full vector to
#'   address a pattern by value. Values are coerced with [as.integer()]. A
#'   vector of the wrong length raises a message naming K, for example
#'   "`pattern` must have length K (2)."; a vector that matches no row raises
#'   "Pattern not found." A length-one value outside `1..2^K` is not
#'   treated as a missing row: it falls through to the length check and
#'   raises the same length error.
#'
#' @return A single non-negative double, the likelihood
#'   \eqn{L(\alpha) = \prod_i P(X_i = x_i \mid \alpha)}. It lies in `[0, 1]`,
#'   is exactly `1` when nothing was answered (the empty product: no data
#'   favor any pattern) and is `0` when at least one observed response has
#'   probability zero under `pattern`. It is not log-transformed, has no names
#'   and no attributes, and is meaningful only when compared across patterns.
#'
#' @details
#' Write \eqn{A} for the answered items, \eqn{x_i} for the score observed on
#' item \eqn{a_i}, and \eqn{P_j(y \mid \alpha_c)} for the category probabilities
#' stored in `bank$probs[[j]]`. For the pattern \eqn{\alpha} that `pattern`
#' addresses,
#' \deqn{L(\alpha) = \prod_{i=1}^{L} P_{a_i}(x_i \mid \alpha),}
#' the product of one entry per answered item: row \eqn{x_i + 1} and column
#' \eqn{c} of `bank$probs[[a_i]]`. This is Eq. (7) of Gao et al. (2019), and it
#' is also the likelihood half of the posterior computed by [ppoly_post()].
#'
#' \strong{Where the category probabilities come from.} An item with \eqn{m_j}
#' steps has \eqn{m_j + 1} score categories. Their probabilities are not free
#' parameters: in the sequential model of Ma & de la Torre (2016), step
#' \eqn{h} is attempted only after steps \eqn{1..h-1}, and
#' \deqn{P(X_j = b \mid \alpha) = (1 - S_j(b+1 \mid \alpha))
#'   \prod_{h=0}^{b} S_j(h \mid \alpha)}
#' with \eqn{S_j(m_j + 1 \mid \alpha) = 0}. That is Eq. (2) of Gao et al.
#' (2019); `bank$probs` already holds the result, so this function reads the
#' probabilities and never re-derives the step structure. A bank whose
#' `probs` were built by hand is only as meaningful as those numbers.
#'
#' \strong{Underflow and cost.} The product is formed on the probability scale,
#' not the log scale. A very long test, or a model with tiny category
#' probabilities, can underflow to exactly `0`, after which every pattern looks
#' impossible and the MLE of [ppoly_estimate()] refuses to answer. There is no
#' log-likelihood option. One call does `L` multiplications and allocates
#' nothing of length \eqn{2^K}; the estimators cost \eqn{2^K} times as much
#' because they evaluate every pattern. `pattern` is validated even when no
#' item was answered.
#'
#' The function validates its input and raises an error when
#' \itemize{
#'   \item `bank` is not a `ppoly_bank`;
#'   \item `responses` and `administered` differ in length;
#'   \item `administered` contains an index outside `1..J`;
#'   \item a response lies outside `0..max_score` of its item, for example
#'     "Item 1 response (3) is outside 0..2.";
#'   \item `pattern` has the wrong length or matches no row of the table.
#' }
#'
#' @references
#' Gao, X., Wang, D., Cai, Y., & Tu, D. (2019). Cognitive diagnostic
#' computerized adaptive testing for polytomously scored items.
#' \emph{Journal of Classification}, 37(3), 709--729.
#' \doi{10.1007/s00357-019-09357-x}
#'
#' Ma, W., & de la Torre, J. (2016). A sequential cognitive diagnosis model for
#' polytomous responses. \emph{British Journal of Mathematical and Statistical
#' Psychology}, 69(3), 253--275. \doi{10.1111/bmsp.12070}
#'
#' @seealso [ppoly_post()] for the normalized posterior built from these
#'   likelihoods; [ppoly_estimate()] for the estimators that maximize or
#'   average them; [ppoly_bank()] for the category probabilities;
#'   [cdcat_patterns()] for the row order of the pattern table.
#' @family ppoly estimation
#'
#' @examples
#' ## ---- 1) minimal: two items, three categories each, K = 2
#' Qc <- rbind(c(1, 1, 1, 0), c(1, 2, 0, 1),   # item 1: A1, then A2
#'             c(2, 1, 1, 0), c(2, 2, 1, 1))   # item 2: A1, then A1 + A2
#' ## one column per pattern (00, 10, 01, 11); one row per score 0, 1, 2
#' p1 <- rbind("0" = c(0.90, 0.10, 0.90, 0.10),
#'             "1" = c(0.09, 0.81, 0.01, 0.09),
#'             "2" = c(0.01, 0.09, 0.09, 0.81))
#' p2 <- rbind("0" = c(0.80, 0.20, 0.80, 0.20),
#'             "1" = c(0.14, 0.56, 0.06, 0.24),
#'             "2" = c(0.06, 0.24, 0.14, 0.56))
#' bank <- ppoly_bank(Qc, list(p1, p2))
#' ppoly_lik(bank, responses = 2, administered = 1, pattern = c(0, 0))  # 0.01
#' ppoly_lik(bank, responses = 2, administered = 1, pattern = c(1, 1))  # 0.81
#'
#' ## ---- 2) a whole response vector, and the profile over all four patterns
#' ppoly_lik(bank, c(2, 0), 1:2, c(0, 0))     # 0.008
#' ppoly_lik(bank, c(2, 0), 1:2, c(1, 1))     # 0.162
#' lik <- vapply(seq_len(4), function(a) ppoly_lik(bank, c(2, 0), 1:2, a),
#'               numeric(1))
#' lik                                        # 0.008 0.018 0.072 0.162
#' ## a row index and the pattern vector it names give the same number
#' identical(ppoly_lik(bank, c(2, 0), 1:2, 4),
#'           ppoly_lik(bank, c(2, 0), 1:2, c(1, 1)))   # TRUE
#' ## no data: the empty product is 1 for every pattern
#' ppoly_lik(bank, integer(0), integer(0), c(1, 1))   # 1
#'
#' ## ---- 3) repeated items and invalid input
#' ## the same item answered twice contributes its factor twice
#' ppoly_lik(bank, c(1, 1), c(1, 1), c(1, 0))  # 0.81 * 0.81 = 0.6561
#' tryCatch(ppoly_lik(bank, 3, 1, c(0, 0)),
#'          error = function(e) conditionMessage(e))
#' tryCatch(ppoly_lik(bank, 1, 1, c(1, 0, 0)),
#'          error = function(e) conditionMessage(e))
#' tryCatch(ppoly_lik(bank, 1, 1, c(1, 2)),
#'          error = function(e) conditionMessage(e))
#' @export
ppoly_lik <- function(bank, responses, administered, pattern) {
  if (!inherits(bank, "ppoly_bank")) {
    .cdcat_abort("`bank` must be a ppoly_bank.")
  }
  administered <- as.integer(administered)
  responses    <- as.integer(responses)
  .ppoly_check_resp(bank, administered, responses)
  a <- .ppoly_pattern_index(bank, pattern)
  if (!length(administered)) return(1)
  lik <- 1
  for (i in seq_along(administered)) {
    j <- administered[i]
    lik <- lik * bank$probs[[j]][responses[i] + 1L, a]
  }
  lik
}


#' Estimate the attribute pattern by MLE, MAP or EAP
#'
#' Returns one 0/1 attribute pattern per examinee from the responses so far,
#' using maximum likelihood (MLE), maximum a posteriori (MAP) or expected a
#' posteriori (EAP) classification. It is the estimation step of the
#' parametric polytomous module and implements Eqs. (15)--(17) of Gao et al.
#' (2019): every pattern's likelihood is read from the sequential model stored
#' in the bank, and the two Bayesian estimators add `prior` before taking the
#' maximum or the per-attribute marginal.
#'
#' All three estimators need only a complete `ppoly_bank`, so an estimate is
#' available from the first answered item on and no extra calibration step is
#' required. [ppoly_run()] calls this function after every item and stores the
#' result in `out$est`. Unlike [ppoly_post()] it collapses the distribution to
#' one pattern, and unlike [ppoly_lik()] it evaluates all \eqn{2^K} patterns.
#' The function consumes no random numbers, but it breaks ties in a
#' deterministic and asymmetric way; see the tie-breaking rule below.
#'
#' @param bank A `ppoly_bank`, typically from [ppoly_bank()]. It must carry
#'   `bank$probs`, `bank$patterns`, `bank$K`, `bank$J` and `bank$max_score`;
#'   a bank built by [ppoly_bank()] or [ppoly_fit()] always does. Any object
#'   that does not inherit from `ppoly_bank` raises "`bank` must be a
#'   ppoly_bank.".
#' @param responses Integer vector of length `L`, the number of answered items:
#'   `responses[i]` is the score observed on item `administered[i]`, in
#'   `0..bank$max_score[administered[i]]`, in the order of `administered`.
#'   Values are coerced with [as.integer()], so `2.9` becomes `2` silently.
#'   `NA` has no dedicated check and surfaces as base R's "missing value where
#'   TRUE/FALSE needed"; the length must equal that of `administered`.
#' @param administered Integer vector of length `L` giving the answered item
#'   indices, each in `1..bank$J`, in the order of `responses`. Repeats are
#'   allowed and each occurrence contributes its own likelihood factor, so a
#'   repeated item is treated as if it had been answered twice. `integer(0)`,
#'   together with `responses = integer(0)`, means no data; see the return
#'   value for the convention that then applies.
#' @param method Character scalar: the estimator, one of `"MLE"` (the default),
#'   `"MAP"` or `"EAP"`. The value is matched with [match.arg()], so the
#'   comparison is case-sensitive and a unique prefix is accepted (`"ML"`,
#'   `"MA"`, `"EA"`), while `"M"` is ambiguous and is rejected. `"MLE"`
#'   maximizes the likelihood and ignores `prior`; `"MAP"` maximizes likelihood
#'   times prior; `"EAP"` cuts the posterior marginal of each attribute at 0.5.
#' @param prior Prior weights over the \eqn{2^K} patterns: a numeric vector of
#'   length `nrow(bank$patterns)`, in that row order (see
#'   [cdcat_patterns()]), or `NULL` (default) for the uniform vector
#'   `1 / 2^K`. Used by `"MAP"` and `"EAP"` only. It need not sum to 1, because
#'   the posterior is divided by its own sum, and zero entries are allowed.
#'   Negative entries are not rejected and can make the posterior negative, so
#'   supply counts or probabilities. A length other than \eqn{2^K} raises
#'   "`prior` must have length 2^K (4)."; `"MLE"` ignores the values but still
#'   performs that length check. [ppoly_post()] performs no such check.
#' @param min_lik MLE cut-off for declaring the response vector unsupported: a
#'   single number, default `0`, compared with every likelihood. `"MLE"` raises
#'   an error when the largest likelihood is at most `min_lik`, i.e. when no
#'   pattern reaches the threshold; at the default only an all-zero likelihood
#'   vector triggers it. Raise it (for example to `1e-6`) to refuse estimates
#'   built on near-zero likelihoods, or set it negative to disable the guard,
#'   which is safe because likelihoods are non-negative. Ignored by `"MAP"` and
#'   `"EAP"`, which raise their own error when all posterior weights are zero.
#'
#' @return An integer vector of length `bank$K`, unnamed, entries 0/1, in
#'   attribute order: the estimated pattern. `"MLE"` and `"MAP"` return a row of
#'   `bank$patterns` verbatim, which [cdcat_pattern_id()] can locate; `"EAP"`
#'   thresholds the posterior marginals one attribute at a time, so it returns
#'   the pattern implied by those marginals, a valid row of the table but not
#'   necessarily the MAP or the MLE pattern.
#'   With no answered item the result is a convention rather than an estimate:
#'   \describe{
#'     \item{`"MLE"`}{all likelihoods are `1`, so the first row attaining the
#'       maximum is returned: the all-zero pattern.}
#'     \item{`"MAP"`}{all posterior weights are equal under the default uniform
#'       prior, so again the all-zero pattern.}
#'     \item{`"EAP"`}{every marginal is `0.5` under the uniform prior, and
#'       `0.5` counts as mastered, so the all-one pattern is returned.}
#'   }
#'   A non-uniform `prior` changes the `"MAP"` and `"EAP"` answers but never the
#'   `"MLE"` one.
#'
#' @details
#' Write \eqn{y_t} for the responses to the first \eqn{t} items,
#' \eqn{L(\alpha_c)} for the likelihood of pattern \eqn{\alpha_c} (the product
#' computed by [ppoly_lik()], Eq. 7 of Gao et al., 2019), and
#' \eqn{p(\alpha_c)} for `prior`. The three estimators are
#' \deqn{\hat{\alpha}^{MLE} = \arg\max_c L(\alpha_c),}
#' \deqn{\hat{\alpha}^{MAP} = \arg\max_c p(\alpha_c) L(\alpha_c)
#'   = \arg\max_c \pi(\alpha_c \mid y_t),}
#' \deqn{\hat{\alpha}^{EAP}_k = I\left(\sum_{c=1}^{2^K}
#'   \pi(\alpha_c \mid y_t) \alpha_{ck} \ge 0.5\right),}
#' where \eqn{\pi(\alpha_c \mid y_t)} is the posterior of [ppoly_post()] and
#' \eqn{I(\cdot)} is one when its argument is true. These are Eqs. (15)--(17)
#' of Gao et al. (2019). MLE needs neither a prior nor a posterior; MAP and
#' EAP normalize the same product, which is why a uniform prior makes MAP and
#' MLE identical.
#'
#' \strong{Ties are broken by bank order.} MLE and MAP both use [which.max()],
#' which returns the first index attaining the maximum. `bank$patterns` is
#' ordered from the all-zero pattern to the all-one pattern (grouped by the
#' number of mastered attributes, not binary counting order), so a tie is
#' resolved towards fewer mastered attributes. For the example bank, the
#' responses `(0, 0)` give likelihoods `0.72, 0.02, 0.72, 0.02`: rows 1 and 3
#' tie and the MLE is `(0, 0)`. The nonparametric module breaks ties at random
#' instead, so the two modules do not share this small-sample bias.
#'
#' \strong{The prior in this function.} Its length is validated before the
#' method is examined, so even `"MLE"`, which ignores the values, refuses a
#' prior of the wrong length. Its entries may be any numbers: only the sign of
#' their sum is checked, through the error "All posterior weights are zero;
#' cannot estimate.". Negative entries can therefore return a pattern derived
#' from a negative posterior; pass counts or probabilities. This is stricter
#' than [ppoly_post()], which performs no length check at all.
#'
#' \strong{Cost and boundary cases.} Every estimator forms the
#' \eqn{L \times 2^K} likelihood matrix, then MLE scans it, MAP scans the
#' weighted version, and EAP adds an \eqn{O(K 2^K)} marginal step: one call
#' takes microseconds for the sizes used in practice. Because the products are
#' on the probability scale, a very long test can underflow every likelihood to
#' zero; `"MLE"` then raises "MLE is undefined: ..." and `"MAP"` / `"EAP"`
#' raise "All posterior weights are zero; cannot estimate.".
#'
#' The function validates its input and raises an error when
#' \itemize{
#'   \item `bank` is not a `ppoly_bank`;
#'   \item `responses` and `administered` differ in length;
#'   \item `administered` contains an index outside `1..J`;
#'   \item a response lies outside `0..max_score` of its item;
#'   \item `prior` does not have length \eqn{2^K};
#'   \item `method` is unknown or an ambiguous abbreviation;
#'   \item every likelihood is at most `min_lik` (`"MLE"`), or every posterior
#'     weight is zero (`"MAP"` / `"EAP"`).
#' }
#'
#' @references
#' Gao, X., Wang, D., Cai, Y., & Tu, D. (2019). Cognitive diagnostic
#' computerized adaptive testing for polytomously scored items.
#' \emph{Journal of Classification}, 37(3), 709--729.
#' \doi{10.1007/s00357-019-09357-x}
#'
#' @seealso [ppoly_post()] for the posterior that MAP and EAP work from;
#'   [ppoly_lik()] for one pattern's likelihood; [ppoly_run()] for the CAT
#'   loop that calls this after every item; [ppoly_index()] for the next item,
#'   which is chosen from the current estimate; [cdcat_pattern_id()] to locate
#'   the returned pattern.
#' @family ppoly estimation
#'
#' @examples
#' ## ---- 1) minimal: two items, K = 2, one response vector
#' Qc <- rbind(c(1, 1, 1, 0), c(1, 2, 0, 1),   # item 1: A1, then A2
#'             c(2, 1, 1, 0), c(2, 2, 1, 1))   # item 2: A1, then A1 + A2
#' ## one column per pattern (00, 10, 01, 11); one row per score 0, 1, 2
#' p1 <- rbind("0" = c(0.90, 0.10, 0.90, 0.10),
#'             "1" = c(0.09, 0.81, 0.01, 0.09),
#'             "2" = c(0.01, 0.09, 0.09, 0.81))
#' p2 <- rbind("0" = c(0.80, 0.20, 0.80, 0.20),
#'             "1" = c(0.14, 0.56, 0.06, 0.24),
#'             "2" = c(0.06, 0.24, 0.14, 0.56))
#' bank <- ppoly_bank(Qc, list(p1, p2))
#' ppoly_estimate(bank, c(2, 0), 1:2, "MLE")   # 1 1
#' ppoly_estimate(bank, c(2, 0), 1:2, "MAP")   # 1 1
#' ppoly_estimate(bank, c(2, 0), 1:2, "EAP")   # 1 1
#' ## with the default uniform prior MLE and MAP coincide by construction
#' identical(ppoly_estimate(bank, c(2, 0), 1:2, "MLE"),
#'           ppoly_estimate(bank, c(2, 0), 1:2, "MAP"))   # TRUE
#'
#' ## ---- 2) the prior moves the Bayesian estimators, never the MLE
#' pr <- c(25, 1, 1, 1)   # strongly favors the all-zero pattern
#' ppoly_estimate(bank, c(2, 0), 1:2, "MLE", prior = pr)   # 1 1
#' ppoly_estimate(bank, c(2, 0), 1:2, "MAP", prior = pr)   # 0 0
#' ppoly_estimate(bank, c(2, 0), 1:2, "EAP", prior = pr)   # 0 1
#' ## the posterior marginals explain the EAP answer: 0.398 and 0.518
#' round(as.numeric(crossprod(
#'   ppoly_post(bank, c(2, 0), 1:2, prior = pr), bank$patterns)), 3)
#'
#' ## a tie is broken by the first row, hence towards fewer attributes
#' ppoly_lik(bank, c(0, 0), 1:2, 1)            # 0.72
#' ppoly_lik(bank, c(0, 0), 1:2, 3)            # 0.72
#' ppoly_estimate(bank, c(0, 0), 1:2, "MLE")   # 0 0
#'
#' ## ---- 3) edge cases and invalid input
#' ## no data: MLE and MAP fall back to the all-zero row, EAP to all ones
#' ppoly_estimate(bank, integer(0), integer(0), "MLE")   # 0 0
#' ppoly_estimate(bank, integer(0), integer(0), "EAP")   # 1 1
#' ## a unique abbreviation is accepted, an ambiguous one is not
#' ppoly_estimate(bank, 2, 1, "MA")                      # 1 1
#' tryCatch(ppoly_estimate(bank, 2, 1, "M"),
#'          error = function(e) conditionMessage(e))
#' ## a wrong-length prior is refused even by MLE, which ignores the prior
#' tryCatch(ppoly_estimate(bank, 2, 1, "MLE", prior = c(1, 1)),
#'          error = function(e) conditionMessage(e))
#' ## a score no pattern can produce leaves nothing to maximize
#' bad <- ppoly_bank(rbind(c(1, 1, 1, 0), c(1, 2, 0, 1)),
#'                   list(rbind("0" = rep(0.5, 4), "1" = rep(0.5, 4),
#'                              "2" = rep(0, 4))))
#' tryCatch(ppoly_estimate(bad, 2, 1, "MLE"),
#'          error = function(e) conditionMessage(e))
#'
#' \donttest{
#' ## ---- 4) a larger bank: 4 attributes, 12 items, one simulated examinee
#' Qc4   <- ppoly_gen_Qc(J = 12, K = 4, seed = 3)
#' cp4   <- ppoly_make_parms(Qc4, quality = "HD", seed = 4)
#' bank4 <- ppoly_bank_from_parms(Qc4, model = "GDINA", catprob.parm = cp4)
#' d4    <- ppoly_gen_data(Qc4, N = 5, model = "GDINA",
#'                         catprob.parm = cp4, seed = 5)
#' for (m in c("MLE", "MAP", "EAP")) {
#'   cat(m, ":", ppoly_estimate(bank4, d4$dat[1, ], 1:bank4$J, m), "\n")
#' }
#' }
#' @export
ppoly_estimate <- function(bank, responses, administered,
                           method = c("MLE", "MAP", "EAP"), prior = NULL,
                           min_lik = 0) {
  method <- match.arg(method)
  if (!inherits(bank, "ppoly_bank")) {
    .cdcat_abort("`bank` must be a ppoly_bank.")
  }
  administered <- as.integer(administered)
  responses    <- as.integer(responses)
  .ppoly_check_resp(bank, administered, responses)
  L <- nrow(bank$patterns)
  if (is.null(prior)) prior <- rep(1 / L, L)
  if (length(prior) != L) {
    .cdcat_abort("`prior` must have length 2^K (", L, ").")
  }

  ## Likelihood of every pattern
  lik <- rep(1, L)
  for (i in seq_along(administered)) {
    j <- administered[i]
    lik <- lik * bank$probs[[j]][responses[i] + 1L, ]
  }

  if (identical(method, "MLE")) {
    if (all(lik <= min_lik)) {
      .cdcat_abort("MLE is undefined: every pattern has zero likelihood (",
                   length(administered), " items answered).")
    }
    a <- which.max(lik)
    return(as.integer(bank$patterns[a, ]))
  }

  post <- lik * prior
  s <- sum(post)
  if (s <= 0) {
    .cdcat_abort("All posterior weights are zero; cannot estimate.")
  }
  post <- post / s

  if (identical(method, "MAP")) {
    a <- which.max(post)
    return(as.integer(bank$patterns[a, ]))
  }

  ## EAP: take the posterior marginal per attribute; >= 0.5 means mastered
  marg <- as.numeric(crossprod(post, bank$patterns))
  as.integer(marg >= 0.5)
}


#' Compute the posterior distribution over attribute patterns
#'
#' Returns the posterior probability of every attribute pattern given the
#' responses so far: the likelihood of each pattern from [ppoly_lik()],
#' multiplied by the prior and rescaled to sum to 1. It is the posterior
#' \eqn{\pi(\alpha_c \mid y_t)} of Gao et al. (2019) -- Eq. (7) supplies the
#' likelihood -- and it is the quantity that the KL-family selection indices
#' weight patterns with, so [ppoly_run()] computes it after every item.
#'
#' The function needs a complete `ppoly_bank` and makes no method choice: it
#' always returns the whole distribution. It does not classify, does not
#' consume random numbers and has no side effects. The default prior is
#' uniform, so the result is proportional to the likelihood; supply `prior` to
#' inject a population distribution over patterns.
#'
#' @param bank A `ppoly_bank`, typically from [ppoly_bank()]. It must carry
#'   `bank$probs`, `bank$patterns`, `bank$K`, `bank$J` and `bank$max_score`;
#'   a bank built by [ppoly_bank()] or [ppoly_fit()] always does. Any object
#'   that does not inherit from `ppoly_bank` raises "`bank` must be a
#'   ppoly_bank.".
#' @param responses Integer vector of length `L`, the number of answered items:
#'   `responses[i]` is the score observed on item `administered[i]`, in
#'   `0..bank$max_score[administered[i]]`, in the order of `administered`.
#'   Values are coerced with [as.integer()], so `2.9` becomes `2` silently.
#'   `NA` has no dedicated check and surfaces as base R's "missing value where
#'   TRUE/FALSE needed"; the length must equal that of `administered`.
#' @param administered Integer vector of length `L` giving the answered item
#'   indices, each in `1..bank$J`, in the order of `responses`. Repeats are
#'   allowed and each occurrence contributes its own likelihood factor, so a
#'   repeated item is treated as if it had been answered twice. `integer(0)`,
#'   together with `responses = integer(0)`, means no data; the posterior is
#'   then the normalized prior.
#' @param prior Prior weights over the \eqn{2^K} patterns: a numeric vector of
#'   length `nrow(bank$patterns)`, in that row order (see
#'   [cdcat_patterns()]), or `NULL` (default) for the uniform `1 / 2^K`. Only
#'   relative size matters, because the product is divided by its own sum, so
#'   counts and probabilities both work and zero entries are allowed. **The
#'   length is not checked**: any length other than \eqn{2^K} is recycled by
#'   R's rule, silently when the lengths are multiples of each other (a
#'   length-2 prior with \eqn{2^K = 4}, or a length-8 prior) and with a warning
#'   otherwise, so `c(2, 1)` is applied as `c(2, 1, 2, 1)` and a prior of
#'   length 8 returns 8 values. Negative entries are not rejected either and
#'   can produce negative "probabilities". [ppoly_estimate()] does check the
#'   length, so the same prior can be accepted here and refused there.
#' @return A numeric vector of length \eqn{2^K} when `prior` is `NULL` or has
#'   length \eqn{2^K}, unnamed, one entry per row of `bank$patterns`, in that
#'   row order. The entries sum to 1 and are non-negative whenever `prior` is;
#'   larger means the pattern explains the responses better. Entry \eqn{c}
#'   belongs to the pattern in row \eqn{c} of `bank$patterns`, whose order is
#'   the one documented by [cdcat_patterns()] (patterns grouped by the number
#'   of mastered attributes, not binary counting order), so index through
#'   `bank$patterns` rather than a hard-coded row. A longer prior is recycled
#'   into a longer result (see `prior`), which is not a supported use. With no
#'   answered item the result is the normalized prior, uniform `1 / 2^K` by
#'   default. Exact likelihood ties produce exact posterior ties, so
#'   [which.max()] still has to choose among them.
#'
#' @details
#' With \eqn{y_t} the responses to the first \eqn{t} items, \eqn{p(\alpha_c)}
#' the prior and \eqn{L(\alpha_c)} the likelihood of [ppoly_lik()],
#' \deqn{\pi(\alpha_c \mid y_t) = \frac{p(\alpha_c) L(\alpha_c)}
#'   {\sum_{d=1}^{2^K} p(\alpha_d) L(\alpha_d)}.}
#' This is the posterior of Gao et al. (2019), and it is what
#' [ppoly_estimate()] turns into a point estimate: MAP takes its largest entry,
#' EAP cuts its per-attribute marginals at 0.5, and the KL-family indices of
#' [ppoly_index()] weight the patterns with it. [ppoly_run()] also stores it,
#' one row per examinee, in `out$post`.
#'
#' \strong{The prior is weights, not a density.} Only the relative size of the
#' entries matters, because the denominator cancels any common scale:
#' `c(2, 1, 1, 1)` and `c(20, 10, 10, 10)` give the same posterior. The default
#' `NULL` is the uniform vector `1 / 2^K`, so the posterior is then just the
#' normalized likelihood. A prior whose entries are all zero makes the
#' denominator zero and raises "All posterior weights are zero.".
#'
#' \strong{No validation of the prior.} Two gaps must be kept in mind: the
#' length is not checked and negative entries are not rejected.
#' [ppoly_estimate()] does check the length, so the same call can succeed here
#' and fail there. Always pass \eqn{2^K} non-negative weights.
#'
#' \strong{Cost and underflow.} One call multiplies a length-\eqn{2^K} vector
#' once per answered item and normalizes once: \eqn{O(L \cdot 2^K)}
#' multiplications, negligible next to item selection. As in [ppoly_lik()], the
#' products are on the probability scale; if every likelihood underflows to
#' zero there is nothing to normalize and an error is raised.
#'
#' The function validates its input and raises an error when
#' \itemize{
#'   \item `bank` is not a `ppoly_bank`;
#'   \item `responses` and `administered` differ in length;
#'   \item `administered` contains an index outside `1..J`;
#'   \item a response lies outside `0..max_score` of its item;
#'   \item every posterior weight is zero.
#' }
#'
#' @references
#' Gao, X., Wang, D., Cai, Y., & Tu, D. (2019). Cognitive diagnostic
#' computerized adaptive testing for polytomously scored items.
#' \emph{Journal of Classification}, 37(3), 709--729.
#' \doi{10.1007/s00357-019-09357-x}
#'
#' @seealso [ppoly_lik()] for one pattern's likelihood; [ppoly_estimate()] for
#'   MAP and EAP on this distribution; [ppoly_index()] for the selection
#'   indices that weight patterns with it; [ppoly_run()] for the CAT loop that
#'   calls it after every item; [cdcat_patterns()] for the row order.
#' @family ppoly estimation
#'
#' @examples
#' ## ---- 1) minimal: one item answered with a score of 1
#' Qc <- rbind(c(1, 1, 1, 0), c(1, 2, 0, 1),   # item 1: A1, then A2
#'             c(2, 1, 1, 0), c(2, 2, 1, 1))   # item 2: A1, then A1 + A2
#' ## one column per pattern (00, 10, 01, 11); one row per score 0, 1, 2
#' p1 <- rbind("0" = c(0.90, 0.10, 0.90, 0.10),
#'             "1" = c(0.09, 0.81, 0.01, 0.09),
#'             "2" = c(0.01, 0.09, 0.09, 0.81))
#' p2 <- rbind("0" = c(0.80, 0.20, 0.80, 0.20),
#'             "1" = c(0.14, 0.56, 0.06, 0.24),
#'             "2" = c(0.06, 0.24, 0.14, 0.56))
#' bank <- ppoly_bank(Qc, list(p1, p2))
#' post <- ppoly_post(bank, responses = 1, administered = 1)
#' round(post, 4)                        # 0.0900 0.8100 0.0100 0.0900
#' sum(post)                             # 1
#' ## with the uniform prior it is just the likelihood rescaled
#' lik <- vapply(seq_len(4), function(a) ppoly_lik(bank, 1, 1, a), numeric(1))
#' all.equal(post, lik / sum(lik))       # TRUE
#'
#' ## ---- 2) the posterior updates as items are answered
#' ppoly_post(bank, integer(0), integer(0))    # 0.25 0.25 0.25 0.25
#' round(ppoly_post(bank, 2, 1), 4)            # 0.01 0.09 0.09 0.81
#' post2 <- ppoly_post(bank, c(2, 0), 1:2)
#' round(post2, 4)                             # 0.0308 0.0692 0.2769 0.6231
#' ## the marginals are the EAP inputs, and the mode is the MAP
#' round(as.numeric(crossprod(post2, bank$patterns)), 4)   # 0.6923 0.9
#' ppoly_estimate(bank, c(2, 0), 1:2, "EAP")               # 1 1
#' bank$patterns[which.max(post2), ]                       # 1 1
#'
#' ## ---- 3) a non-uniform prior, and the two validation gaps
#' pr <- c(25, 1, 1, 1)   # one prior weight per pattern
#' round(ppoly_post(bank, c(2, 0), 1:2, prior = pr), 4)
#' ## 0.4425 0.0398 0.1593 0.3584
#' ## no length check: a length-2 prior is recycled as c(2, 1, 2, 1)
#' round(ppoly_post(bank, 1, 1, prior = c(2, 1)), 4)
#' ## 0.1636 0.7364 0.0182 0.0818
#' ## whereas ppoly_estimate() refuses the same short prior
#' tryCatch(ppoly_estimate(bank, 1, 1, "MAP", prior = c(2, 1)),
#'          error = function(e) conditionMessage(e))
#' ## an all-zero prior leaves nothing to normalize
#' tryCatch(ppoly_post(bank, 1, 1, prior = rep(0, 4)),
#'          error = function(e) conditionMessage(e))
#' @export
ppoly_post <- function(bank, responses, administered, prior = NULL) {
  if (!inherits(bank, "ppoly_bank")) {
    .cdcat_abort("`bank` must be a ppoly_bank.")
  }
  administered <- as.integer(administered)
  responses    <- as.integer(responses)
  .ppoly_check_resp(bank, administered, responses)
  L <- nrow(bank$patterns)
  if (is.null(prior)) prior <- rep(1 / L, L)
  lik <- rep(1, L)
  for (i in seq_along(administered)) {
    j <- administered[i]
    lik <- lik * bank$probs[[j]][responses[i] + 1L, ]
  }
  post <- lik * prior
  s <- sum(post)
  if (s <= 0) {
    .cdcat_abort("All posterior weights are zero.")
  }
  post / s
}


# -----------------------------------------------------------------------------

.ppoly_check_resp <- function(bank, administered, responses) {
  if (length(administered) != length(responses)) {
    .cdcat_abort("`administered` and `responses` must have the same length.")
  }
  if (length(administered) && any(administered < 1L | administered > bank$J)) {
    .cdcat_abort("`administered` is out of range.")
  }
  if (length(administered)) {
    lim <- bank$max_score[administered]
    if (any(responses < 0L | responses > lim)) {
      bad <- which(responses < 0L | responses > lim)[1]
      .cdcat_abort("Item ", administered[bad], " response (", responses[bad],
                   ") is outside 0..", lim[bad], ".")
    }
  }
  invisible(TRUE)
}


#' Map a pattern (vector or row index) to its row in `bank$patterns`
#' @noRd
.ppoly_pattern_index <- function(bank, pattern) {
  if (length(pattern) == 1L && is.numeric(pattern)) {
    pattern <- as.integer(pattern)
    if (pattern >= 1L && pattern <= nrow(bank$patterns)) return(pattern)
  }
  pattern <- as.integer(pattern)
  if (length(pattern) != bank$K) {
    .cdcat_abort("`pattern` must have length K (", bank$K, ").")
  }
  a <- which(rowSums(abs(sweep(bank$patterns, 2L, pattern))) == 0L)
  if (!length(a)) .cdcat_abort("Pattern not found.")
  a[1]
}
