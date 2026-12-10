# =============================================================================
# p01-select-gdi.R  --  Kaplan's global discrimination index (variance form)
# -----------------------------------------------------------------------------
# GDI_j = posterior variance of the success probability across attribute
# patterns:
#
#     GDI_j = sum_a post_a (p_ja - p_bar_j)^2,   p_bar_j = sum_a post_a p_ja
#
# It does not use KL, so it does not depend on the current estimate. Mind the name trap:
#   * Kaplan et al. (2015) and cdcatR::GDI.M() use the variance form in this file;
# It uses no KL and therefore does not depend on the current estimate. Mind the
# name trap:
#   * Kaplan et al. (2015) and cdcatR::GDI.M() use this variance form;
#   * the "GDI" of Li et al. (2021) is the summed-KL form, called KL here.
# =============================================================================


#' Compute the variance-form GDI selection index
#'
#' Computes the global discrimination index of Kaplan et al. (2015) for every
#' item of a dichotomous bank: the posterior-weighted variance, across the
#' \eqn{2^K} attribute patterns, of the item's success probability. One score
#' per item is returned and the largest is the item the method would
#' administer next, so this is a complete selection rule rather than a helper
#' around one. Works in the dichotomous parametric framework: the bank must
#' carry its \eqn{J x 2^K} matrix of success probabilities, and nothing is
#' estimated, calibrated or randomized here. The index is the variance form of
#' Kaplan et al. (2015), not the summed-KL quantity that Li et al. (2021) also
#' label GDI; in this package that one is [p01_sel_kl()], and the two differ
#' in scale, in bounds and in the ranking they produce.
#'
#' @param bank A `p01_bank`, typically from [p01_bank()], [p01_gen_bank()] or
#'   [p01_as_bank()]. It must contain `ks`, the \eqn{2^K x K} pattern table
#'   whose row order defines what `post` means, and `cache$A`, the
#'   \eqn{J x 2^K} success probabilities \eqn{p_{ja}}; every bank built by the
#'   package has both, and no other field is read. The object is not
#'   re-validated here, because [p01_index()] checks it before dispatching, so
#'   a direct call on the wrong object fails late and obscurely: an atomic
#'   vector raises '$ operator is invalid for atomic vectors', and a list
#'   without a usable `ks` raises 'argument is of length zero'.
#' @param post Numeric vector of length \eqn{2^K}: the posterior weight
#'   \eqn{\pi_a} of every attribute pattern, in the row order of `bank$ks`
#'   (see [cdcat_patterns()]), non-negative and summing to 1. It is the weight
#'   in both the posterior mean and the posterior variance, so it decides how
#'   much each pattern counts at this step. Its length must equal
#'   `nrow(bank$ks)`; a length mismatch, `NULL` included, raises an error
#'   naming the expected length. The values are not rescaled
#'   and not range-checked: weights that do not sum to 1 return a quantity
#'   that is no longer a variance (the examples below give 13.5 instead of
#'   0.135 for `4 * post`), negative entries can return negative scores, and
#'   an `NA` entry propagates and makes the whole result `NA`.
#' @param est Current attribute estimate, normally a 0/1 vector of length `K`
#'   in the row order of `bank$ks`, or `NULL` (default) before the first item.
#'   It is accepted and **never read**: the index does not depend on a point
#'   estimate. The argument exists so that [p01_index()] can call all five
#'   parametric indices with one signature, `(bank, post, est, ctx)`. Any
#'   value is therefore ignored, including a wrong length and `NA`, and no
#'   input here can raise an error. Contrast the KL family, where the same
#'   argument fixes the direction of every divergence.
#' @param ctx Administration context: a list carrying the items already
#'   answered, the matching responses, the cumulative exposure counts, the
#'   number of finished examinees and the test-length cap. `NULL` (default)
#'   means none was supplied. It is ignored here, as by all of the parametric
#'   indices, and is kept for the same uniform signature; the exposure-based
#'   indices of this module are the ones that read it.
#'
#' @return A numeric vector of length `bank$J`, unnamed, one entry per item in
#'   bank order; larger is better and the maximum is the item to administer.
#'   \describe{
#'     \item{finite entry}{the posterior-weighted variance of the item's
#'       success probability. The scale is absolute: for a normalized `post`
#'       the entry lies in \eqn{[0, 0.25]}, with 0.25 the largest dispersion a
#'       probability can have and 0 the smallest.}
#'     \item{`0`}{two frequent causes: `post` is a point mass, so nothing is
#'       uncertain and every item scores 0; or the item has the same success
#'       probability under every pattern (a constant row of `p1`), so it
#'       separates no two patterns.}
#'     \item{negative entry, or above 0.25}{only when `post` does not sum to 1
#'       or holds negative values; it signals a malformed weight vector, not a
#'       numerical accident.}
#'     \item{`NA`}{only when `post` contains `NA`; the value is propagated,
#'       never raised.}
#'   }
#'   No entry is ever `-Inf`: the function scores every item and masks nothing,
#'   which is what [p01_index()] expects. Entries are comparable across items
#'   within one call and across calls, because the index carries no
#'   estimate-dependent offset; they are not comparable with the KL family.
#'
#' @details
#' Write \eqn{p_{ja} = P(X_j = 1 \mid \alpha_a)} for the success probability of
#' item \eqn{j} under attribute pattern \eqn{\alpha_a}, i.e. entry \eqn{[j, a]}
#' of `bank$p1`, and \eqn{\pi_a} for `post[a]`. The posterior mean success
#' probability of the item is
#' \deqn{\bar{p}_j = \sum_{a=1}^{2^K} \pi_a \, p_{ja}}
#' and the index is the posterior variance around that mean,
#' \deqn{GDI_j = \sum_{a=1}^{2^K} \pi_a \, (p_{ja} - \bar{p}_j)^2}
#' Both sums run over attribute patterns, not over items, categories or
#' examinees, and the square is essential: the weighted deviations from their
#' own weighted mean sum to exactly 0, so an unsquared index would be 0 for
#' every item. This is the variance form proposed by Kaplan et al. (2015) for
#' dichotomous CD-CAT.
#'
#' \strong{Weighting.} Kaplan et al. (2015) describe the dispersion of the
#' success probabilities across all \eqn{2^K} patterns; this implementation
#' puts an explicit posterior weight on each pattern, which is what makes the
#' index adaptive. With a uniform `post` the two differ only by the factor
#' \eqn{2^K}: the four-item example returns 0.1406, while the unweighted sum of
#' squared deviations is 0.5625.
#'
#' \strong{Name trap.} Li et al. (2021) use the label GDI for a different
#' quantity, the sum of the KL divergences over all patterns, which is
#' [p01_sel_kl()] here. That index is directed by the current estimate and
#' unbounded above, whereas this one reads no estimate and is bounded by 0.25;
#' on the four-item example the uniform posterior gives 3.1006 for item 1
#' there against 0.1406 here. Do not compare, average or substitute the two.
#'
#' \strong{No estimate is read.} Because neither term involves
#' \eqn{\hat\alpha}, the index is undirected: it rewards an item for spreading
#' the plausible patterns apart, not for separating the current estimate from
#' its neighbors. Hence the score depends on `post` alone, two calls with
#' different `est` return identical vectors, and there is no first-item special
#' case. The price is that an item discriminating well overall is still
#' preferred near the end of a test, when a directed index would look for the
#' patterns still confusable with the estimate.
#'
#' \strong{Clamping.} The probabilities are read from `bank$cache$A`, which is
#' `p1` clamped into \eqn{[10^{-12}, 1 - 10^{-12}]} when the bank is built.
#' Only probabilities that are exactly 0 or 1 differ from `bank$p1`, and the
#' effect on the result is below \eqn{10^{-12}}, far under any reporting
#' precision.
#'
#' \strong{Bounds and degenerate cases.} Each \eqn{p_{ja}} lies in
#' \eqn{[0, 1]}, so a weighted variance cannot exceed 0.25, its value when a
#' probability is 0 on half of the posterior mass and 1 on the other half; the
#' two-item bank of the examples attains exactly 0.25, and its second item,
#' with a constant probability, exactly 0. A point mass posterior returns 0 for
#' every item. `K = 1` and `J = 1` are both allowed: the result is still a
#' length-`J` vector and the formula is unchanged.
#'
#' \strong{Ties.} The function returns the scores and stops there; equal maxima
#' keep bank order if the caller uses [which.max()]. [p01_select()] and
#' [p01_run()] draw uniformly among the tied items, as the papers prescribe,
#' and that draw is the only random step of the selection.
#'
#' \strong{Cost.} One call is \eqn{O(J \, 2^K)}: one `J x 2^K` matrix product
#' for the means plus the same amount of arithmetic for the deviations, about
#' 0.25 ms measured on a 150-item bank with `K = 5`. The bank stores one extra
#' `J x 2^K` matrix for the clamped probabilities, 37.5 KB at that size.
#'
#' \strong{Errors.} The call stops when
#' \itemize{
#'   \item `post` does not have \eqn{2^K} entries, with a message naming the
#'     expected length, e.g. 'post must have length equal to the number of
#'     attribute patterns (4).';
#'   \item `bank` is not a `p01_bank`; the check is delegated to
#'     [p01_index()], so a direct call fails with an obscure message, see
#'     `bank`.
#' }
#'
#' @references
#' Kaplan, M., de la Torre, J., & Barrada, J. R. (2015). New item selection
#' methods for cognitive diagnosis computerized adaptive testing.
#' \emph{Applied Psychological Measurement}.
#' \doi{10.1177/0146621614554650}
#'
#' Li, J., Ma, L., Zeng, P., & Kang, C. (2021). New item selection method
#' accommodating practical constraints in cognitive diagnostic computerized
#' adaptive testing: Maximum deviation and maximum limitation global
#' discrimination indexes. \emph{Frontiers in Psychology}, 12, 619771.
#' \doi{10.3389/fpsyg.2021.619771}
#'
#' @seealso [p01_sel_kl()] for the summed-KL index that Li et al. (2021) call
#'   GDI; [p01_sel_pwkl()] and [p01_sel_mpwkl()] for the rest of the KL family;
#'   [p01_index()] and [p01_methods()] for the registry that dispatches to this
#'   function; [p01_run()] for the loop that consumes the scores, and
#'   [p01_indices()] for the accuracy summaries of a finished run.
#' @family p01 selection
#'
#' @examples
#' ## ---- 1) the smallest informative bank: 4 items, 2 attributes
#' Q    <- p01_gen_Q(K = 2, J = 4, seed = 1)
#' bank <- p01_gen_bank(Q, model = "DINA", gs.parm = c(0.15, 0.10))
#' dim(bank$p1)                 # 4 x 4: J items, 2^K patterns
#' post <- c(0.1, 0.2, 0.3, 0.4)
#' g    <- p01_sel_gdi(bank, post)
#' round(g, 6)                  # 0.135000 0.118125 0.135000 0.135000
#' which.max(g)                 # 1: the first of the three tied maxima
#'
#' ## ---- 2) it is a weighted variance, and the estimate is never read
#' pbar <- as.numeric(bank$p1 %*% post)          # posterior mean per item
#' sum(post * (bank$p1[1, ] - pbar[1])^2)        # 0.135, the value above
#' identical(p01_sel_gdi(bank, post, est = c(1L, 1L)),
#'           p01_sel_gdi(bank, post))            # TRUE: est has no effect
#' p01_sel_gdi(bank, c(1, 0, 0, 0))              # 0 0 0 0: a point mass
#'
#' ## ---- 3) the 0.25 bound, an unnormalized posterior, and the errors
#' Q2 <- rbind(c(1, 0), c(0, 1))                 # patterns: 00, 10, 01, 11
#' p1 <- rbind(c(0, 1, 0, 1), c(0.5, 0.5, 0.5, 0.5))
#' b2 <- p01_bank(Q2, p1, params = "known")
#' p01_sel_gdi(b2, c(0.5, 0.5, 0, 0))            # 0.25 0.00, both extremes
#' round(p01_sel_gdi(bank, 4 * post), 3)         # not rescaled: 13.5 16.875 ...
#' round(p01_sel_gdi(bank, c(-1, 2, 0, 0)), 3)   # -1.125 0 0 0: no check
#' tryCatch(p01_sel_gdi(bank, c(0.5, 0.5)),
#'          error = function(e) conditionMessage(e))
#'
#' \donttest{
#' ## ---- 4) GDI as the selection rule of a whole CAT run
#' Q3  <- p01_gen_Q(K = 3, J = 20, seed = 1)
#' gs  <- cbind(g = rep(0.15, 20), s = rep(0.10, 20))
#' bnk <- p01_gen_bank(Q3, model = "DINA", gs.parm = gs)
#' d   <- p01_gen_data(Q3, N = 50, model = "DINA", gs.parm = gs, seed = 2)
#' out <- p01_run(bnk, d$dat, selection = "GDI",
#'                termination = p01_stop_fixed(10), truth = d$attribute,
#'                seed = 3)
#' p01_indices(out)[c("PMR", "AMR")]   # about 0.82 and 0.93
#' }
#' @export
p01_sel_gdi <- function(bank, post, est = NULL, ctx = NULL) {
  if (length(post) != nrow(bank$ks)) {
    .cdcat_abort("`post` must have length equal to the number of attribute patterns (", nrow(bank$ks), ").")
  }
  A <- bank$cache$A
  mp <- as.numeric(A %*% post)
  unname(rowSums(sweep((A - mp)^2, 2L, post, "*")))
}
