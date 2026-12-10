# =============================================================================
# p01-select-kl.R  --  parametric selection indices (the KL family)
# -----------------------------------------------------------------------------
# All indices share one signature with a fixed order, easy to remember and to
# run in a loop:
#
#     p01_sel_xxx(bank, post, est, ctx = NULL, ...)
#
#   bank  an item bank
#   post  current posterior (length 2^K)
#   est   current attribute estimate (length-K 0/1 vector)
#   ctx   administration context (answered items, exposure counts, etc.); most indices in this file ignore it
#   bank  item bank
#   post  current posterior (length 2^K)
#   est   current attribute estimate (length-K 0/1 vector)
#   ctx   administration context (answered items, exposure counts, ...);
#         most indices here do not use it
#   ...   method-specific constants
#
# Returns a numeric vector of length J; larger means more attractive.
#
# This file contains 3 indices:
#   KL     sum of KL distances over all attribute patterns
#   PWKL   posterior-weighted KL (Cheng, 2009)
# This file holds three indices:
#   KL      summed KL distance over all attribute patterns
#   PWKL    posterior-weighted KL (Cheng, 2009)
#   MPWKL   computes PWKL for every possible estimate, then averages with the
#           posterior (Kaplan et al., 2015)
#
# [Important] Direction of the KL family: KL(P_est || P_a), i.e. how far the response distribution of the current estimate is from pattern a --
# the weights come from the estimate and the log from the pattern. This matches equation (7) of Li et al. (2021), and
# cdcatR::PWKL.M() is consistent with this convention. KL is asymmetric, so reversing it changes the ordering (measured on the paper's 775-item
# RRUM condition, reversing it inflates the PCCR of GDI from 0.66 to 0.81), so the direction is fixed in one place.
# [IMPORTANT] Direction of the KL family: KL(P_est || P_a), "how far the current
# estimate's response distribution is from pattern a" -- the weight is the
# estimate, the log carries the pattern. This agrees with equation (7) of Li
# et al. (2021) and with cdcatR::PWKL.M(). KL is asymmetric, so reversing it
# changes the ranking (measured on the paper's 775-item RRUM pool, reversing it
# inflates GDI's PCCR from 0.66 to 0.81). The direction is implemented once, in
# .p01_kl_for(); everything else calls it.
# =============================================================================


#' KL divergences of every item against every attribute pattern
#'
#' Internal workhorse of the KL family. Returns the \eqn{J x 2^K} matrix whose
#' \eqn{[j, a]} entry is \eqn{KL(\hat\alpha \,\|\, \alpha_a)} for item \eqn{j},
#' evaluated from the log tables and the entropy term that [p01_bank()]
#' precomputed in `bank$cache`, so that no logarithm is taken at call time. The
#' estimate enters as a row index rather than as a pattern: [p01_kl_matrix()]
#' validates the pattern once and then every index of the family reuses this
#' single call. No validation is done here, no random number is consumed, and
#' the only allocation is the result matrix.
#'
#' @param bank A `p01_bank` with a populated `cache`; not validated here.
#' @param est_id Row index of the current estimate in `bank$ks`, a single
#'   integer in `1..2^K`; not validated, and not checked for length.
#' @return A `J x 2^K` numeric matrix, documented in [p01_kl_matrix()].
#' @noRd
.p01_kl_for <- function(bank, est_id) {
  f  <- bank$cache
  he <- f$h[, est_id]          # entropy term taken at the estimate (rows fixed, column follows est_id)
  ae <- f$A[, est_id]          # weights also use the success probabilities of the estimated pattern
  he -
    sweep(f$lg,  1L, ae,       "*") -
    sweep(f$lg1, 1L, 1 - ae,   "*")
}


#' Compute the item-by-pattern KL distance matrix
#'
#' Builds the \eqn{J x 2^K} matrix of directed Kullback-Leibler divergences on
#' which the whole KL family of this module rests: entry \eqn{[j, a]} measures
#' how far the response distribution of item \eqn{j} under the current
#' attribute estimate lies from its distribution under attribute pattern
#' \eqn{\alpha_a}. Works in the dichotomous (0/1) parametric framework; the
#' success probabilities are read from the \eqn{J x 2^K} matrix `p1` of a
#' calibrated bank, normally one fitted in the G-DINA framework (de la Torre,
#' 2011), and nothing is estimated, calibrated or randomized here. The matrix
#' is the summand of the global discrimination index of Li et al. (2021) in its
#' summed-KL form: [p01_sel_kl()] sums it, [p01_sel_pwkl()] averages each of
#' its rows with posterior weights, and [p01_sel_mpwkl()] averages it over
#' every possible estimate.
#'
#' The direction is \eqn{KL(\hat\alpha \,\|\, \alpha_a)}: the weight comes from
#' the estimate, the log ratio from the pattern. KL is asymmetric, so the
#' reversed quantity is a different matrix, and the package fixes the direction
#' once rather than leaving it to the caller. The function is a pure
#' computation: it takes no posterior, consumes no random number and has no
#' side effect, and its only prerequisite is a bank whose log tables were
#' precomputed by [p01_bank()]. One call takes about 1 ms at `J = 300`,
#' `K = 5`.
#'
#' @param bank A `p01_bank`, typically from [p01_bank()], [p01_gen_bank()] or
#'   [p01_as_bank()]. It must contain `ks`, the \eqn{2^K x K} pattern table
#'   whose row order fixes what the columns of the result mean, and the four
#'   \eqn{J x 2^K} matrices of `cache`: `A`, the success probabilities clamped
#'   into \eqn{[10^{-12}, 1 - 10^{-12}]}; `lg` and `lg1`, their logarithms; and
#'   `h`, the binary entropy term. Every bank built by the package has all of
#'   them, because [p01_bank()] computes them once at construction, and no
#'   other field is read. The object is not re-validated here, because the
#'   family is normally entered through [p01_index()], which checks it: a
#'   direct call on a non-bank fails late and obscurely (an atomic vector
#'   raises "$ operator is invalid for atomic vectors", an empty list fails in
#'   the pattern lookup with a message about `data` not being of a vector
#'   type).
#' @param est Current attribute estimate: a 0/1 vector of length `K`, one
#'   entry per attribute, in the row order of `bank$ks` (see
#'   [cdcat_patterns()]). It decides which column of the result is the zero
#'   column, so it is what gives the whole family its direction. The entries
#'   are coerced with integer storage mode, hence a fractional value such as
#'   `0.5` is truncated to `0` rather than rejected, and the resulting pattern
#'   must be a row of `bank$ks`. A pattern that is absent from the table, an
#'   `NA` entry or a value other than 0 and 1 stops with "The current estimate
#'   is not a row of the pattern table."; a vector whose length differs from
#'   `K` stops earlier, in the pattern lookup, with a column-count message; a
#'   matrix holding two or more patterns stops with a condition-length error,
#'   because the lookup returns a single row index and a longer request is not
#'   one pattern any more. There is no default, and the estimate cannot be
#'   inferred from the bank.
#'
#' @return A numeric matrix with `J` rows, one per item in bank order, and
#'   \eqn{2^K} columns, one per attribute pattern in the row order of
#'   `bank$ks`. It carries no dimnames. Larger means further apart.
#'   \describe{
#'     \item{`[j, a]`}{the directed divergence of item `j` between the current
#'       estimate and pattern `a`, in nat, non-negative in exact arithmetic; it
#'       is 0 when the two patterns give the item the same success probability.
#'       It is not a probability and is comparable only within one matrix.}
#'     \item{zero column}{the column whose pattern equals `est`: a distribution
#'       is at distance 0 from itself. In floating point it holds `0` or
#'       residues of order \eqn{10^{-17}}, and up to about \eqn{3 \times
#'       10^{-11}} when `p1` contains an exact 0 or 1 (see Details).}
#'     \item{largest entry}{capped at about 27.63 nat by the clamp that
#'       [p01_bank()] applies, so no entry is ever `Inf` or `NaN`.}
#'   }
#'   The matrix is not symmetric: row `j` compares the estimate with every
#'   pattern, not every pattern with every other pattern.
#'
#' @details
#' Write \eqn{p_{ja} = P(X_j = 1 \mid \alpha_a)} for entry \eqn{[j, a]} of
#' `bank$p1`, \eqn{\hat\alpha} for `est` and \eqn{\hat p_j = p_{j\hat a}} for
#' the success probability of the estimate. The entry is the divergence of two
#' Bernoulli distributions,
#' \deqn{D_{ja} = \sum_{y=0}^{1} P(y \mid \hat\alpha)
#'   \log \frac{P(y \mid \hat\alpha)}{P(y \mid \alpha_a)}
#'   = \hat p_j \log \frac{\hat p_j}{p_{ja}} +
#'   (1 - \hat p_j) \log \frac{1 - \hat p_j}{1 - p_{ja}}.}
#' The sum is not evaluated at call time. The bank stores \eqn{\log p},
#' \eqn{\log(1 - p)} and the entropy term
#' \eqn{h_{ja} = p_{ja} \log p_{ja} + (1 - p_{ja}) \log(1 - p_{ja})}, so the
#' same number comes out of three subtractions and two products,
#' \deqn{D_{ja} = h_{j\hat a} - \hat p_j \log p_{ja}
#'   - (1 - \hat p_j) \log(1 - p_{ja}),}
#' which is why one call is a few sweeps over a \eqn{J x 2^K} matrix rather
#' than a double loop over responses and patterns.
#'
#' \strong{Direction.} The weight \eqn{P(y \mid \hat\alpha)} is the estimate's
#' and the log ratio carries pattern \eqn{\alpha_a}. This is the convention of
#' the global discrimination index of Li et al. (2021) and of the
#' posterior-weighted KL index of the literature; the package implements it
#' once, in the internal helper that this function wraps, and every index of
#' the family inherits it. The reversal matters in practice: on the 775-item
#' RRUM pool of Li et al. (2021) the reversed form \eqn{KL(\alpha_a \,\|\,
#' \hat\alpha)} lifts the pattern recovery rate of the summed index from 0.66
#' to 0.81, so a caller who rebuilds the matrix by hand has to match the
#' argument order of this function.
#'
#' \strong{Clamping.} [p01_bank()] clamps every success probability into
#' \eqn{[10^{-12}, 1 - 10^{-12}]} before taking logarithms, so an item entered
#' with `p1 = 0` or `p1 = 1` yields finite entries instead of `Inf` or `NaN`.
#' Two consequences are visible in the result. First, a divergence cannot
#' exceed about 27.63 nat, the divergence between probabilities at the two
#' clamp boundaries, so the matrix is bounded even though the underlying index
#' is not a probability. Second, for such an item the zero column is no longer
#' exactly 0 but about \eqn{3 \times 10^{-11}}, because the entropy term is
#' built from the raw probability while the logs come from the clamped one. A
#' bank whose probabilities are all strictly inside \eqn{(0, 1)} has a zero
#' column equal to 0 up to floating-point noise.
#'
#' \strong{Degenerate rows.} The entry compares two success probabilities, so
#' an item whose `p1` row is constant across patterns -- a DINA item with
#' `g + s = 1`, for instance -- gives an all-zero row: it cannot separate any
#' two patterns, and no index of the KL family can prefer it. The same happens
#' in the two columns of a pair of patterns that give every item the same
#' probability.
#'
#' \strong{Boundaries.} `K = 1` gives a two-column matrix and `J = 1` a
#' one-row matrix; both are legal. The width \eqn{2^K} grows fast, so at
#' `K = 10` the result already has 1024 columns per item and the matrix is
#' normally consumed row by row by the selection indices rather than kept.
#' An empty bank is impossible, because [p01_bank()] requires at least one row
#' and one column.
#'
#' \strong{Cost.} One call is \eqn{O(J 2^K)} time and allocates one
#' \eqn{J x 2^K} double matrix of workspace; measured at about 1 ms for
#' `J = 300`, `K = 5` (\eqn{2^K = 32}), where the four cached matrices it
#' reads occupy about 0.3 MB. No logarithm is evaluated at call time and no
#' random number is consumed, so repeated calls are deterministic.
#'
#' \strong{Errors.} The call stops when
#' \itemize{
#'   \item `est` is not a row of `bank$ks`, which covers `NA` and any value
#'     other than 0 and 1 ("The current estimate is not a row of the pattern
#'     table.");
#'   \item `est` does not have exactly `K` entries, in which case the pattern
#'     lookup reports a column-count mismatch;
#'   \item `est` holds two or more patterns, which stops with "the condition
#'     has length > 1".
#' }
#' `bank` is not validated; see its description.
#'
#' @references
#' de la Torre, J. (2011). The generalized DINA model framework.
#' \emph{Psychometrika}, 76(2), 179--199. \doi{10.1007/s11336-011-9207-7}
#'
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
#' @seealso [p01_sel_kl()], [p01_sel_pwkl()] and [p01_sel_mpwkl()], which
#'   consume this matrix; [p01_sel_gdi()] for the variance-form index that
#'   reads no estimate; [p01_index()] to score a whole bank by method name;
#'   [p01_bank()] for the object and its cache; [cdcat_patterns()] for the
#'   column order.
#' @family p01 selection
#'
#' @examples
#' ## ---- 1) the 3 x 4 matrix of a two-attribute bank
#' Q  <- rbind(c(1, 0), c(0, 1), c(1, 1))
#' p1 <- rbind(c(0.10, 0.90, 0.10, 0.90),
#'             c(0.10, 0.10, 0.90, 0.90),
#'             c(0.15, 0.45, 0.55, 0.95))
#' bank <- p01_bank(Q, p1, params = "known")
#' D <- p01_kl_matrix(bank, c(0, 0))
#' dim(D)                     # 3 4: one row per item, one column per pattern
#' round(D, 4)
#' ## rows 1 and 2 move only with their own attribute; row 3 moves with both
#'
#' ## ---- 2) reading the matrix: zero column, a far column, row sums
#' cdcat_pattern_id(c(0, 0), bank$ks)   # 1, so column 1 is the estimate itself
#' round(D[, 1], 12)          # 0 0 0: a pattern is at distance 0 from itself
#' round(D[, 4], 4)           # 1.7578 1.7578 2.1314: distance to pattern 11
#' round(rowSums(D), 4)       # 3.5156 3.5156 2.6823, the summed-KL index
#'
#' ## ---- 3) edge case: a pattern outside the table, and p1 at 0 or 1
#' tryCatch(p01_kl_matrix(bank, c(2, 0)),
#'          error = function(e) conditionMessage(e))
#' ## the clamp keeps exact 0 and 1 finite, at the price of a tiny zero column
#' Qx <- rbind(c(1, 0), c(0, 1))
#' bx <- p01_bank(Qx, rbind(c(0, 1, 0, 1), c(0, 0, 1, 1)), params = "known")
#' round(range(p01_kl_matrix(bx, c(0, 0))), 6)   # 0 27.63104
#' @export
p01_kl_matrix <- function(bank, est) {
  est_id <- cdcat_pattern_id(est, bank$ks)
  if (is.na(est_id)) {
    .cdcat_abort("The current estimate is not a row of the pattern table.")
  }
  .p01_kl_for(bank, est_id)
}


#' Select the next item by the summed KL index
#'
#' Sums every row of the KL distance matrix: item \eqn{j} scores
#' \eqn{\sum_a D_{ja}}, the total divergence between the response distribution
#' of the current attribute estimate and the distribution of each of the
#' \eqn{2^K} attribute patterns. This is the KL form of the global
#' discrimination index of Li et al. (2021), the `KL` row of [p01_methods()],
#' and it is the only index of the family that reads a point estimate
#' without any weighting by the posterior: `post` may be `NULL` and passing a
#' posterior changes nothing. Works in the dichotomous (0/1) parametric
#' framework and needs a calibrated bank, normally fitted in the G-DINA
#' framework (de la Torre, 2011); nothing is estimated or calibrated here, and
#' no random number is consumed.
#'
#' The index rewards the item that separates the estimate from the whole
#' pattern table at once, not from the plausible patterns in particular, and it
#' is the unweighted member of the family: [p01_sel_pwkl()] weights the same
#' row by the posterior and [p01_sel_mpwkl()] also averages over the estimate.
#' The function returns one score per item and marks nothing as excluded;
#' masking of administered items and tie-breaking are the caller's job, which
#' [p01_select()] does.
#'
#' @param bank A `p01_bank`, typically from [p01_bank()], [p01_gen_bank()] or
#'   [p01_as_bank()]. It must contain `ks`, the \eqn{2^K x K} pattern table
#'   whose rows are the patterns the sum runs over, and the four
#'   \eqn{J x 2^K} matrices of `cache` (`A`, `lg`, `lg1`, `h`) that [p01_bank()]
#'   precomputes; every bank built by the package has them and no other field
#'   is read. The object is not re-validated here, so a direct call on a
#'   non-bank fails late and obscurely; [p01_index()] checks it before
#'   dispatching.
#' @param post Pattern posterior. Accepted for the uniform signature of the
#'   family, `(bank, post, est, ctx)`, and **ignored**: `NULL` (default) and
#'   any numeric vector give exactly the same result, and the length is not
#'   checked, so a posterior of the wrong length is not refused either. Supply
#'   it when one call site dispatches over the family, or leave it out to make
#'   the reading explicit; it never enters the computation.
#' @param est Current attribute estimate: a 0/1 vector of length `K`, one entry
#'   per attribute, in the row order of `bank$ks` (see [cdcat_patterns()]).
#'   This argument, unlike `post`, is read: it fixes the direction of every
#'   divergence, so two estimates can rank the items differently. It has no
#'   default, hence `p01_sel_kl(bank)` stops with "argument \"est\" is
#'   missing"; pass it by position or by name. Entries are coerced with integer
#'   storage mode, so `0.5` becomes `0`, and the pattern must be a row of
#'   `bank$ks`. A pattern outside the table, an `NA` entry or a value other
#'   than 0 and 1 stops with "The current estimate is not a row of the pattern
#'   table."; a vector of the wrong length stops in the pattern lookup with a
#'   column-count message.
#' @param ctx Administration context, normally supplied by the selection loop:
#'   a list with the items answered by this examinee (`administered`), the
#'   matching `responses`, the cumulative `exposed` counts, the number of
#'   finished examinees (`n_done`), the number of answered items (`t`) and the
#'   test-length cap (`max_len`). `NULL` (default) means none was supplied. It
#'   is ignored here, as by all the KL-family indices of this module; the
#'   exposure-aware indices are the ones that read it.
#'
#' @return A numeric vector of length `bank$J`, unnamed, one entry per item in
#'   bank order, larger is better.
#'   \describe{
#'     \item{finite entry}{the sum of the \eqn{2^K} divergences of that item,
#'       in nat. It lies in \eqn{[0, 2^K \times 27.63]}, the upper end being
#'       about 110 at `K = 2` and about 884 at `K = 5`; the estimate's own term
#'       is 0, so at most \eqn{2^K - 1} terms are positive.}
#'     \item{`0`}{the item gives the same success probability under every
#'       pattern, so it separates nothing (a DINA item with `g + s = 1`, for
#'       instance).}
#'     \item{`NA`}{impossible here: no posterior is read, so there is no weight
#'       to propagate. No entry is ever `-Inf` either; exclusion is applied by
#'       the caller.}
#'   }
#'   The scale is absolute within one bank but not comparable with the other
#'   methods of [p01_methods()]: the variance-form `GDI` of the example below
#'   scores 0.16 where this index scores 3.5156.
#'
#' @details
#' With \eqn{D_{ja}} the entry of [p01_kl_matrix()] and \eqn{\alpha_a} the
#' patterns in the row order of `bank$ks`, the score of item \eqn{j} is
#' \deqn{KL_j = \sum_{a=1}^{2^K} D_{ja}
#'   = \sum_{a=1}^{2^K} \sum_{y=0}^{1} P(y \mid \hat\alpha)
#'   \log \frac{P(y \mid \hat\alpha)}{P(y \mid \alpha_a)},}
#' that is the unweighted mean of the directed divergences between the estimate
#' and every pattern, multiplied by \eqn{2^K}. It is the KL form of the global
#' discrimination index of Li et al. (2021); with a uniform posterior it is
#' exactly \eqn{2^K} times the posterior-weighted index, \eqn{KL_j = 2^K
#' PWKL_j} (3.5156 against 0.8789 on the example bank), which is the cleanest
#' way to see what the weights do.
#'
#' \strong{Name trap.} Li et al. (2021) label this summed-KL quantity GDI,
#' whereas the `GDI` method of [p01_methods()] is the posterior variance of the
#' success probability proposed by Kaplan et al. (2015). They are different
#' quantities on different scales -- 3.5156 against 0.16 on the example bank --
#' and must not be substituted or averaged; the variance form is [p01_sel_gdi()]
#' and reads no estimate at all.
#'
#' \strong{Invariance.} Which pattern is the estimate does not matter as much
#' as one might expect: only through the success probabilities it implies. For
#' an item that measures a single attribute, two estimates that agree on that
#' attribute give the same score, and the example shows the sum moving only for
#' the two-attribute item when the estimate changes from 00 to 11. Items with a
#' constant `p1` row score 0 whatever the estimate.
#'
#' \strong{Cost.} One call is \eqn{O(J 2^K)}: it builds the \eqn{J x 2^K}
#' matrix of [p01_kl_matrix()] and adds each row. Measured at about 1 ms for
#' `J = 300`, `K = 5`. There is no logarithm, no random number and no state, so
#' the same arguments always give the same vector.
#'
#' \strong{Ties.} The function returns scores and stops there. The choice among
#' equal maxima belongs to the caller: [p01_select()] samples uniformly among
#' the items attaining the maximum, which is the only random step of the
#' selection. Two items that duplicate a `Q` row therefore do not systematically
#' favor one of them.
#'
#' \strong{Errors.} The call stops when
#' \itemize{
#'   \item `est` is missing ("argument \"est\" is missing, with no default");
#'   \item `est` is not a row of `bank$ks`, which covers `NA` and any value
#'     other than 0 and 1;
#'   \item `est` does not have exactly `K` entries, reported by the pattern
#'     lookup as a column-count mismatch.
#' }
#' A malformed `post` raises nothing, because `post` is not read; `bank` is not
#' validated either.
#'
#' @references
#' Li, J., Ma, L., Zeng, P., & Kang, C. (2021). New item selection method
#' accommodating practical constraints in cognitive diagnostic computerized
#' adaptive testing: Maximum deviation and maximum limitation global
#' discrimination indexes. \emph{Frontiers in Psychology}, 12, 619771.
#' \doi{10.3389/fpsyg.2021.619771}
#'
#' Kaplan, M., de la Torre, J., & Barrada, J. R. (2015). New item selection
#' methods for cognitive diagnosis computerized adaptive testing.
#' \emph{Applied Psychological Measurement}.
#' \doi{10.1177/0146621614554650}
#'
#' @seealso [p01_sel_pwkl()] for the posterior-weighted version and
#'   [p01_sel_mpwkl()] for the estimate-averaged one; [p01_kl_matrix()] for the
#'   matrix that is summed; [p01_sel_gdi()] for the variance-form index whose
#'   name collides with this one in the literature; [p01_index()] to score a
#'   bank by method name; [p01_select()] for the loop step that masks
#'   administered items and breaks ties.
#' @family p01 selection
#'
#' @examples
#' ## ---- 1) three items, one estimate, three scores
#' Q  <- rbind(c(1, 0), c(0, 1), c(1, 1))
#' p1 <- rbind(c(0.10, 0.90, 0.10, 0.90),
#'             c(0.10, 0.10, 0.90, 0.90),
#'             c(0.15, 0.45, 0.55, 0.95))
#' bank <- p01_bank(Q, p1, params = "known")
#' kl <- p01_sel_kl(bank, NULL, c(0, 0))
#' round(kl, 4)               # 3.5156 3.5156 2.6823
#' which.max(kl)              # 1, the item the method would administer next
#'
#' ## ---- 2) the posterior is ignored, the estimate is not
#' identical(p01_sel_kl(bank, NULL, c(0, 0)),
#'           p01_sel_kl(bank, c(0.5, 0.5), c(0, 0)))        # TRUE
#' round(rbind(est00 = p01_sel_kl(bank, NULL, c(0, 0)),
#'             est11 = p01_sel_kl(bank, NULL, c(1, 1))), 4)
#' ## only the two-attribute item moves: 2.6823 -> 2.6112
#'
#' ## ---- 3) where the numbers come from, and what the other scale looks like
#' round(rowSums(p01_kl_matrix(bank, c(0, 0))), 4)          # the same vector
#' round(p01_sel_gdi(bank, rep(0.25, 4), c(0, 0)), 4)       # 0.1600 0.1600 0.0819
#'
#' \donttest{
#' ## ---- 4) the same index inside a run
#' set.seed(1)
#' Q12   <- p01_gen_Q(K = 3, J = 12, seed = 1)
#' gs    <- cbind(g = seq(0.05, 0.30, length.out = 12),
#'                s = seq(0.05, 0.30, length.out = 12))
#' bank2 <- p01_gen_bank(Q12, model = "DINA", gs.parm = gs)
#' d     <- p01_gen_data(Q12, N = 60, model = "DINA", gs.parm = gs, seed = 2)
#' out   <- p01_run(bank2, d$dat, selection = "KL",
#'                  termination = p01_stop_fixed(6), truth = d$attribute,
#'                  seed = 3)
#' round(p01_indices(out)[c("PMR", "AMR")], 3)              # 0.833 0.944
#'
#' ## an estimate outside the pattern table is refused
#' tryCatch(p01_sel_kl(bank, NULL, c(9, 9)),
#'          error = function(e) conditionMessage(e))
#' }
#' @export
p01_sel_kl <- function(bank, post = NULL, est, ctx = NULL) {
  unname(rowSums(p01_kl_matrix(bank, est)))
}


#' Select the next item by the posterior-weighted KL index
#'
#' Averages the columns of the KL distance matrix with the current posterior as
#' weights: item \eqn{j} scores \eqn{\sum_a \pi_a D_{ja}}, the posterior mean
#' of its divergence from the estimate. Both ingredients are read, `est`
#' anchoring the divergences and `post` supplying the weights, which is exactly
#' the difference from [p01_sel_kl()]: the unweighted index treats every
#' pattern as equally worth separating, while this one spends its effort on the
#' patterns that are still plausible. Works in the dichotomous (0/1) parametric
#' framework and needs a calibrated bank, normally fitted in the G-DINA
#' framework (de la Torre, 2011), plus a posterior over the \eqn{2^K}
#' patterns; nothing is estimated, calibrated or randomized here. It is the
#' weighted member of the family that Kaplan et al. (2015) compare with the
#' multiple-posterior version and with the variance-form global discrimination
#' index.
#'
#' The posterior is normally the last posterior of the running test: one call
#' to [p01_update()] on the previous posterior with the item just answered, or
#' the corresponding row of a finished run. The function returns one score per
#' item, marks nothing as excluded and breaks no ties; masking and tie-breaking
#' belong to [p01_select()].
#'
#' @param bank A `p01_bank`, typically from [p01_bank()], [p01_gen_bank()] or
#'   [p01_as_bank()]. It must contain `ks`, the \eqn{2^K x K} pattern table
#'   whose row order fixes the meaning of `post`, and the four
#'   \eqn{J x 2^K} matrices of `cache` (`A`, `lg`, `lg1`, `h`) that [p01_bank()]
#'   precomputes; every bank built by the package has them, and the
#'   exposure-aware indices of this module additionally read `Q`. The object is
#'   not re-validated here, so a direct call on a non-bank fails late and
#'   obscurely; [p01_index()] checks it before dispatching.
#' @param post Pattern posterior used as weights: a numeric vector of length
#'   \eqn{2^K}, one weight per attribute pattern in the row order of
#'   `bank$ks` (see [cdcat_patterns()]), normally non-negative and summing to
#'   1, and normally the posterior produced by the items answered so far. It is
#'   the weight of each divergence, so it decides which patterns the item is
#'   asked to separate. The length is checked: a mismatch, including `NULL` and
#'   a character vector, stops with "`post` must have length equal to the
#'   number of attribute patterns (L)." The values are **not** rescaled and not
#'   range-checked, so a vector summing to \eqn{s} multiplies every score by
#'   \eqn{s} (the ranking is unchanged), an all-zero vector returns all zeros,
#'   negative entries can return negative scores, and an `NA` entry turns the
#'   whole result into `NA`. There is no default: this index cannot be computed
#'   without weights.
#' @param est Current attribute estimate: a 0/1 vector of length `K`, one entry
#'   per attribute, in the row order of `bank$ks` (see [cdcat_patterns()]).
#'   It fixes the direction of every divergence that is then averaged, so it is
#'   read here, unlike in the multiple-posterior version. It has no default.
#'   Entries are coerced with integer storage mode, so `0.5` becomes `0`, and
#'   the pattern must be a row of `bank$ks`: a pattern outside the table, an
#'   `NA` entry or a value other than 0 and 1 stops with "The current estimate
#'   is not a row of the pattern table.", and a vector of the wrong length
#'   stops in the pattern lookup with a column-count message.
#' @param ctx Administration context, normally supplied by the selection loop:
#'   a list with the items answered by this examinee (`administered`), the
#'   matching `responses`, the cumulative `exposed` counts, the number of
#'   finished examinees (`n_done`), the number of answered items (`t`) and the
#'   test-length cap (`max_len`). `NULL` (default) means none was supplied. It
#'   is not read by this index; the exposure-aware indices of the module are
#'   the ones that use it, which is why the argument is part of the shared
#'   signature.
#'
#' @return A numeric vector of length `bank$J`, unnamed, one entry per item in
#'   bank order, larger is better.
#'   \describe{
#'     \item{finite entry}{the posterior mean of the item's divergences, in nat.
#'       For a normalized `post` it lies in \eqn{[0, 27.63]}, because it is a
#'       convex combination of entries of one row of
#'       [p01_kl_matrix()]; a value near the top of that range means the item
#'       separates the estimate from every plausible pattern.}
#'     \item{`0`}{the posterior is a point mass on the estimate itself, or the
#'       item gives the same success probability under every pattern.}
#'     \item{out of range}{a negative entry or one above 27.63 is possible only
#'       when `post` does not sum to 1 or holds negative values; it signals a
#'       malformed weight vector, not a numerical accident.}
#'     \item{`NA`}{only when `post` contains `NA`; the value is propagated, never
#'       raised. No entry is ever `-Inf`; exclusion is applied by the caller.}
#'   }
#'   Entries are comparable across items within one call and across calls with
#'   different posteriors, but not with the other methods of [p01_methods()],
#'   whose scales differ.
#'
#' @details
#' Write \eqn{\pi_a = post[a]} and \eqn{D_{ja}} for the entry of
#' [p01_kl_matrix()] under the same estimate. The score of item \eqn{j} is
#' \deqn{PWKL_j = \sum_{a=1}^{2^K} \pi_a \, D_{ja}
#'   = \sum_{a=1}^{2^K} \pi_a \sum_{y=0}^{1} P(y \mid \hat\alpha)
#'   \log \frac{P(y \mid \hat\alpha)}{P(y \mid \alpha_a)}.}
#' It reads as the expected divergence between the current estimate and a
#' pattern drawn from the posterior: large when the item separates the estimate
#' from the patterns that are still plausible, small when those patterns
#' already respond like the estimate. The direction of each divergence is the
#' one documented in [p01_kl_matrix()] and is not symmetric; reversing it
#' changes the ranking.
#'
#' \strong{Two identities.} With a point-mass posterior on pattern \eqn{b} the
#' score is column \eqn{b} of the KL matrix itself; with the estimate at 00 and
#' all the mass on pattern 11 the three items of the example score
#' 1.7578 1.7578 2.1314, which is exactly \eqn{D_{j4}}. With a uniform
#' posterior the score is the summed index divided by \eqn{2^K},
#' 0.8789 0.8789 0.6706 against 3.5156 3.5156 2.6823, so a weight vector
#' summing to \eqn{2^K = 4} reproduces the unweighted index exactly. These two
#' cases bracket what the weights can do and are the quickest check that a
#' posterior is aligned with `bank$ks`.
#'
#' \strong{Relation to the other members.} The unweighted index
#' [p01_sel_kl()] is the special case with equal weights, and
#' [p01_sel_mpwkl()] averages this index over every possible estimate. The two
#' weighted versions are not ordered: on the example bank, with a uniform
#' posterior, item 3 scores 0.6706 here and 0.4805 there, because the
#' multiple-posterior version also distances the item from estimates other than
#' the current one.
#'
#' \strong{Cost and determinism.} After the \eqn{J x 2^K} matrix of
#' [p01_kl_matrix()], one matrix-vector product of the same size is needed, so
#' a call is \eqn{O(J 2^K)} time and one vector of workspace; measured at about
#' 0.9 ms for `J = 300`, `K = 5`. No logarithm is taken at call time and no
#' random number is consumed.
#'
#' \strong{Errors.} The call stops when
#' \itemize{
#'   \item `post` is missing ("argument \"post\" is missing, with no default");
#'   \item `post` does not have \eqn{2^K} entries, with the message quoted in
#'     its description;
#'   \item `est` is not a row of `bank$ks`, which covers `NA` and any value
#'     other than 0 and 1, or does not have `K` entries.
#' }
#' A malformed `bank` is not caught; see its description.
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
#' @seealso [p01_sel_kl()] for the unweighted version and [p01_sel_mpwkl()] for
#'   the estimate-averaged one; [p01_kl_matrix()] for the matrix that is
#'   averaged; [p01_update()] and [p01_estimate()] for the posterior and the
#'   estimate normally passed here; [p01_index()] to score a bank by method
#'   name; [p01_select()] for the loop step that consumes the scores.
#' @family p01 selection
#'
#' @examples
#' ## ---- 1) a sharp posterior reorders the items
#' Q  <- rbind(c(1, 0), c(0, 1), c(1, 1))
#' p1 <- rbind(c(0.10, 0.90, 0.10, 0.90),
#'             c(0.10, 0.10, 0.90, 0.90),
#'             c(0.15, 0.45, 0.55, 0.95))
#' bank <- p01_bank(Q, p1, params = "known")
#' post <- c(0.05, 0.85, 0.05, 0.05)   # pattern 10 holds most of the mass
#' pw   <- p01_sel_pwkl(bank, post, c(0, 0))
#' round(pw, 4)                # 1.5820 0.1758 0.2983
#' which.max(pw)               # 1
#'
#' ## ---- 2) two identities that pin the definition down
#' round(p01_sel_pwkl(bank, rep(0.25, 4), c(0, 0)), 4)   # 0.8789 0.8789 0.6706
#' round(p01_sel_kl(bank, NULL, c(0, 0)) / 4, 4)         # the same numbers
#' round(p01_sel_pwkl(bank, 4 * rep(0.25, 4), c(0, 0)), 4)
#' ## a weight vector summing to 2^K = 4 gives the unweighted index back
#' all.equal(p01_sel_pwkl(bank, c(0, 0, 0, 1), c(0, 0)),
#'           p01_kl_matrix(bank, c(0, 0))[, 4])          # TRUE: one column
#'
#' \donttest{
#' ## ---- 3) a real test state, then the length check
#' set.seed(1)
#' Q12   <- p01_gen_Q(K = 3, J = 12, seed = 1)
#' gs    <- cbind(g = seq(0.05, 0.30, length.out = 12),
#'                s = seq(0.05, 0.30, length.out = 12))
#' bank2 <- p01_gen_bank(Q12, model = "DINA", gs.parm = gs)
#' d     <- p01_gen_data(Q12, N = 60, model = "DINA", gs.parm = gs, seed = 2)
#' out   <- p01_run(bank2, d$dat, selection = "PWKL",
#'                  termination = p01_stop_fixed(6), truth = d$attribute,
#'                  seed = 3)
#' pw2 <- p01_sel_pwkl(bank2, out$post[1, ], out$est[1, ])
#' round(max(pw2), 4)          # 0.2606: the item PWKL would administer next
#' which.max(pw2)              # 4
#'
#' tryCatch(p01_sel_pwkl(bank, c(0.5, 0.5), c(0, 0)),
#'          error = function(e) conditionMessage(e))
#' }
#' @export
p01_sel_pwkl <- function(bank, post, est, ctx = NULL) {
  if (length(post) != nrow(bank$ks)) {
    .cdcat_abort("`post` must have length equal to the number of attribute patterns (", nrow(bank$ks), ").")
  }
  as.numeric(p01_kl_matrix(bank, est) %*% post)
}


#' Select the next item by the multiple-posterior KL index
#'
#' Averages the posterior-weighted KL index over every possible estimate:
#' instead of anchoring the divergences at one attribute pattern, it treats
#' each of the \eqn{2^K} patterns as the current estimate in turn, scores the
#' item, and averages the scores with the same posterior as weights. This is
#' the MPWKL index of Kaplan et al. (2015); it removes the dependence on a
#' point estimate, which is why `est` is accepted but never read, and it is the
#' most heavily weighted member of the family: the posterior enters twice, once
#' on the pattern that plays the estimate and once on the pattern that plays the
#' target. Works in the dichotomous (0/1) parametric framework and needs a
#' calibrated bank, normally fitted in the G-DINA framework (de la Torre, 2011),
#' plus a posterior over the \eqn{2^K} patterns; nothing is estimated,
#' calibrated or randomized here.
#'
#' The definition is a double sum over patterns, but the implementation
#' evaluates an algebraically identical closed form, so one call costs the same
#' order as the other indices of the family instead of \eqn{2^K} of them (the
#' algebra is below). The function returns one score per item, marks nothing as
#' excluded and breaks no ties; masking and tie-breaking belong to
#' [p01_select()].
#'
#' @param bank A `p01_bank`, typically from [p01_bank()], [p01_gen_bank()] or
#'   [p01_as_bank()]. It must contain `ks`, the \eqn{2^K x K} pattern table
#'   whose row order fixes the meaning of `post`, and the four
#'   \eqn{J x 2^K} matrices of `cache` (`A`, `lg`, `lg1`, `h`) that [p01_bank()]
#'   precomputes for the KL family; every bank built by the package has them,
#'   and the exposure-aware indices of this module additionally read `Q`. The
#'   object is not re-validated here, so a direct call on a non-bank fails late
#'   and obscurely; [p01_index()] checks it before dispatching.
#' @param post Pattern posterior used as weights: a numeric vector of length
#'   \eqn{2^K}, one weight per attribute pattern in the row order of
#'   `bank$ks` (see [cdcat_patterns()]), normally non-negative and summing to
#'   one. Unlike in [p01_sel_pwkl()] it is normalized internally, by dividing
#'   by `sum(post)`, so a vector summing to any positive \eqn{s} gives the same
#'   answer as its normalized version and the scores stay on one scale. A
#'   vector summing to 0 therefore yields `NaN` for every item instead of an
#'   error, `NA` entries propagate, and negative entries can produce negative
#'   scores. The length is still checked: a mismatch, including `NULL` and a
#'   character vector, stops with "`post` must have length equal to the number
#'   of attribute patterns (L)." There is no default.
#' @param est Current attribute estimate, or `NULL` (default). It is accepted
#'   for the uniform signature of the family and **never inspected**: the index
#'   averages over all patterns, so `NULL`, a valid pattern and even an invalid
#'   one such as `c(9, 9)` give identical results, and no value can raise an
#'   error here. This is the sharpest difference from [p01_sel_pwkl()], where
#'   the same argument is validated and fixes the direction of every
#'   divergence.
#' @param ctx Administration context, normally supplied by the selection loop:
#'   a list with the items answered by this examinee (`administered`), the
#'   matching `responses`, the cumulative `exposed` counts, the number of
#'   finished examinees (`n_done`), the number of answered items (`t`) and the
#'   test-length cap (`max_len`). `NULL` (default) means none was supplied. It
#'   is not read by this index; the exposure-aware indices of the module are
#'   the ones that use it.
#'
#' @return A numeric vector of length `bank$J`, unnamed, one entry per item in
#'   bank order, larger is better.
#'   \describe{
#'     \item{finite entry}{the posterior expectation, over the pattern that
#'       plays the estimate, of the posterior-weighted index of that item, in
#'       nat. For a normalized `post` it is an average of numbers in
#'       \eqn{[0, 27.63]}, hence in the same range; a value near the top means
#'       the item separates almost every plausible pair of patterns.}
#'     \item{`0`}{every item scores 0 when `post` is a point mass: the only
#'       possible estimate coincides with the only possible target, and the
#'       divergence of a pattern from itself is 0. The items cannot be ranked
#'       in that state and [p01_select()] breaks the resulting tie at random.}
#'     \item{residue near 0}{the closed form is a difference of large terms, so
#'       a value of order \eqn{10^{-17}} can come out negative where the exact
#'       value is 0; it is not an error.}
#'     \item{`NaN`}{every entry when `sum(post)` is 0; `NA` when `post` contains
#'       `NA`. No entry is ever `-Inf`; exclusion is applied by the caller.}
#'   }
#'   Entries are comparable across items and across calls, but not with the
#'   other methods of [p01_methods()].
#'
#' @details
#' Write \eqn{D_{j}(a, c)} for the divergence of item \eqn{j} between pattern
#' \eqn{\alpha_a} as the estimate and pattern \eqn{\alpha_c} as the target,
#' that is entry \eqn{[j, c]} of [p01_kl_matrix()] computed with
#' \eqn{\hat\alpha = \alpha_a}, and \eqn{\pi_a = post[a] / \sum_b post[b]}. The
#' index is
#' \deqn{MPWKL_j = \sum_{a=1}^{2^K} \pi_a \sum_{c=1}^{2^K} \pi_c \,
#'   D_{j}(a, c),}
#' which is the definition of Kaplan et al. (2015): a posterior average over
#' both arguments of the divergence. Evaluating it as written costs
#' \eqn{2^K} calls of [p01_kl_matrix()], one per possible estimate, hence
#' \eqn{O(J 4^K)}.
#'
#' \strong{Closed form.} Expanding \eqn{D_j(a, c)} with the entropy term
#' \eqn{h_{ja} = p_{ja} \log p_{ja} + (1 - p_{ja}) \log(1 - p_{ja})} and
#' pulling \eqn{\sum_a \pi_a = 1} through the two log terms gives
#' \deqn{MPWKL_j = H_j - P_j \, G_{1j} - (1 - P_j) \, G_{0j},}
#' with
#' \deqn{H_j = \sum_a \pi_a h_{ja}, \qquad P_j = \sum_a \pi_a p_{ja}, \qquad
#'   G_{1j} = \sum_c \pi_c \log p_{jc}, \qquad
#'   G_{0j} = \sum_c \pi_c \log(1 - p_{jc}).}
#' The four sums are four matrix-vector products against the cached
#' \eqn{J x 2^K} matrices `h`, `A`, `lg` and `lg1`, so one call is
#' \eqn{O(J 2^K)} -- a factor \eqn{2^K} cheaper than the definition, about 150
#' times on the example bank -- and the two forms agree term by term (the
#' package's tests compare them). The implementation uses the closed form only;
#' the definition above is what the index means.
#'
#' \strong{Degenerate posterior.} Because the double sum uses the same weights
#' on both arguments, a point mass collapses the index to the divergence
#' between the point mass and itself, which is 0 for every item. The index is
#' therefore informative exactly when the posterior is spread out; it is not a
#' fallback for a confident state, and a caller that reaches it with a nearly
#' degenerate posterior gets a nearly flat score vector.
#'
#' \strong{Relation to the other members.} [p01_sel_pwkl()] is the special case
#' in which the estimate is held fixed instead of averaged, and [p01_sel_kl()]
#' is the equal-weight case of that. The two weighted versions are not ordered:
#' with a uniform posterior on the example bank item 3 scores 0.4805 here and
#' 0.6706 for the fixed-estimate version, while items 1 and 2 agree at 0.8789.
#'
#' \strong{Cost and determinism.} Four matrix-vector products of size
#' \eqn{J x 2^K} plus a few vector operations: measured at about 0.2 ms for
#' `J = 300`, `K = 5` and about 30 ms for the loop over \eqn{2^K = 32}
#' estimates that the definition would need. No logarithm is taken at call time
#' and no random number is consumed.
#'
#' \strong{Errors.} The call stops when
#' \itemize{
#'   \item `post` is missing ("argument \"post\" is missing, with no default");
#'   \item `post` does not have \eqn{2^K} entries, with the message quoted in
#'     its description.
#' }
#' Nothing else is validated: `est` is ignored, so an invalid estimate raises
#' nothing here, and a malformed `bank` fails late and obscurely.
#'
#' @references
#' Kaplan, M., de la Torre, J., & Barrada, J. R. (2015). New item selection
#' methods for cognitive diagnosis computerized adaptive testing.
#' \emph{Applied Psychological Measurement}.
#' \doi{10.1177/0146621614554650}
#'
#' @seealso [p01_sel_pwkl()] for the fixed-estimate version this one averages;
#'   [p01_sel_kl()] for the unweighted member of the family;
#'   [p01_kl_matrix()] for the divergence that is averaged; [p01_estimate()] and
#'   [p01_update()] for the posterior used here; [p01_methods()] for the table
#'   that names this method `MPWKL`; [p01_index()] to score a bank by method
#'   name; [p01_select()] for the loop step that consumes the scores.
#' @family p01 selection
#'
#' @examples
#' ## ---- 1) no estimate is needed, and the weights enter twice
#' Q  <- rbind(c(1, 0), c(0, 1), c(1, 1))
#' p1 <- rbind(c(0.10, 0.90, 0.10, 0.90),
#'             c(0.10, 0.10, 0.90, 0.90),
#'             c(0.15, 0.45, 0.55, 0.95))
#' bank <- p01_bank(Q, p1, params = "known")
#' mp <- p01_sel_mpwkl(bank, rep(0.25, 4))
#' round(mp, 4)                # 0.8789 0.8789 0.4805
#' which.max(mp)               # 1
#'
#' ## ---- 2) the estimate is ignored, the normalization is not
#' identical(p01_sel_mpwkl(bank, rep(0.25, 4)),
#'           p01_sel_mpwkl(bank, rep(0.25, 4), c(9, 9)))   # TRUE
#' identical(p01_sel_mpwkl(bank, rep(0.25, 4)),
#'           p01_sel_mpwkl(bank, rep(1, 4)))               # TRUE: rescaled
#' ## the fixed-estimate version is a different number for item 3
#' round(p01_sel_pwkl(bank, rep(0.25, 4), c(0, 0)), 4)     # 0.8789 0.8789 0.6706
#'
#' ## ---- 3) the closed form, written out by hand
#' post <- c(0.05, 0.85, 0.05, 0.05)
#' pi   <- post / sum(post)
#' f    <- bank$cache
#' H  <- as.numeric(f$h   %*% pi)
#' P  <- as.numeric(f$A   %*% pi)
#' G1 <- as.numeric(f$lg  %*% pi)
#' G0 <- as.numeric(f$lg1 %*% pi)
#' all.equal(H - P * G1 - (1 - P) * G0, p01_sel_mpwkl(bank, post))  # TRUE
#' round(p01_sel_mpwkl(bank, post), 4)     # 0.3164 0.3164 0.1021
#'
#' \donttest{
#' ## ---- 4) the two degenerate weight vectors
#' round(p01_sel_mpwkl(bank, c(0, 0, 0, 1)), 12)   # 0 0 0: a point mass
#' round(p01_sel_mpwkl(bank, rep(0, 4)), 3)        # NaN NaN NaN: sum is 0
#'
#' ## ---- 5) inside a run, where the posterior comes from
#' set.seed(1)
#' Q12   <- p01_gen_Q(K = 3, J = 12, seed = 1)
#' gs    <- cbind(g = seq(0.05, 0.30, length.out = 12),
#'                s = seq(0.05, 0.30, length.out = 12))
#' bank2 <- p01_gen_bank(Q12, model = "DINA", gs.parm = gs)
#' d     <- p01_gen_data(Q12, N = 60, model = "DINA", gs.parm = gs, seed = 2)
#' out   <- p01_run(bank2, d$dat, selection = "MPWKL",
#'                  termination = p01_stop_fixed(6), truth = d$attribute,
#'                  seed = 3)
#' round(p01_indices(out)[c("PMR", "AMR")], 3)     # 0.850 0.950
#' }
#' @export
p01_sel_mpwkl <- function(bank, post, est = NULL, ctx = NULL) {
  if (length(post) != nrow(bank$ks)) {
    .cdcat_abort("`post` must have length equal to the number of attribute patterns (", nrow(bank$ks), ").")
  }
  f  <- bank$cache
  pi <- post / sum(post)                 # safety: the denominator is already 1
  H  <- as.numeric(f$h   %*% pi)         # expected entropy term
  P  <- as.numeric(f$A   %*% pi)         # expected success probability
  G1 <- as.numeric(f$lg  %*% pi)         # log p expected value
  G0 <- as.numeric(f$lg1 %*% pi)         # log(1 - p) expected value
  H - P * G1 - (1 - P) * G0
}


