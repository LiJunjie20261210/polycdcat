# =============================================================================
#                     five parametric item selection methods
# -----------------------------------------------------------------------------
# Notation (paper, Sections 1.3-1.5):
#   b_j          maximum score of item j
#   y            score category, 0..b_j
#   alpha_c      the c-th pattern (2^K in total)
#   y_t          responses to the first t items
#   alpha_hat_t  current estimate
#
# The four KL-family methods are related by successive weighting:
#   KL      inner KL(alpha_hat_t || alpha_c)
#   PWKL    KL * pi(alpha_c|y_t)
#   HKL     PWKL * 1/d(alpha_c, alpha_hat_t)
#   MPWKL   PWKL with one more posterior weight on d
#
#
# =============================================================================


#' List the polytomous parametric item selection methods
#'
#' Returns the registry of the five item selection methods accepted by
#' [ppoly_index()] and [ppoly_run()], one row per method: its family, whether
#' the index reads only a point estimate or the whole posterior, the direction
#' in which the score is read, and the equation of Gao et al. (2019) that it
#' implements. The table is the single source of truth: `ppoly_index()` looks
#' the method up here and builds its "unknown method" error message from the
#' `method` column, so the order and the spelling of the rows are
#' user-visible. The function needs no bank and no data, has no side effects
#' and consumes no random numbers.
#'
#' @return A data frame with five rows, one per method, in the fixed order
#'   `KL`, `PWKL`, `HKL`, `MPWKL`, `GDI`, and five columns:
#'   \describe{
#'     \item{`method`}{character, the name accepted by `ppoly_index()` and
#'       `ppoly_run()`, matched case-insensitively.}
#'     \item{`family`}{character: `"kl"` for the four KL-family indices,
#'       `"gdi"` for the GDI index, which is outside the KL family.}
#'     \item{`needs`}{character: `"point"` when the index reads only the
#'       current attribute estimate (`KL`), `"post"` when it also weights by
#'       the posterior.}
#'     \item{`direction`}{character, always `"max"`: every method is a
#'       "larger is better" score, none is minimized.}
#'     \item{`reference`}{character, a short provenance label such as
#'       `"Gao et al. (2019) eq.5"`; a mnemonic, not a full citation.}
#'   }
#'   `stringsAsFactors` is `FALSE` and the rows are unnamed.
#'
#' @details
#' The five methods answer the same question -- which item separates the
#' plausible attribute patterns best -- with different weights. Writing
#' \eqn{KL_j(\hat\alpha, \alpha_c)} for the divergence of item \eqn{j}
#' between the current estimate and pattern \eqn{c}, and \eqn{\pi_c} for the
#' posterior weight of pattern \eqn{c}:
#' \itemize{
#'   \item `KL` weights nothing: it sums \eqn{KL_j(\hat\alpha, \alpha_c)}
#'     over all \eqn{2^K} patterns with equal weights (Eq. 4).
#'   \item `PWKL` weights each term by \eqn{\pi_c} (Eq. 5).
#'   \item `HKL` adds a hybrid weight \eqn{1 / d(\alpha_c, \hat\alpha)}, with
#'     \eqn{d} the Euclidean distance between patterns (Eq. 8).
#'   \item `MPWKL` puts a posterior weight on both arguments of the
#'     divergence, i.e. it averages PWKL over every possible estimate
#'     (Eq. 10).
#'   \item `GDI` leaves the KL family: it is the posterior variance of the
#'     probability of scoring above zero (Eq. 14).
#' }
#' The formulas are documented in [ppoly_kl_family()] and [ppoly_gdi()].
#'
#' `needs` describes the index, not the cost of a call: `ppoly_index()`
#' computes the posterior for every method because it also needs it to build
#' the EAP estimate when `est = NULL`. The column is kept because it tells a
#' reader which quantities an index depends on.
#'
#' The table is static and the package keeps one cached copy, so calling this
#' function is cheap (about 0.4 ms) and editing the returned data frame
#' cannot corrupt the cache: every call builds a fresh copy.
#'
#' @references
#' Gao, X., Wang, D., Cai, Y., & Tu, D. (2019). Cognitive diagnostic
#' computerized adaptive testing for polytomously scored items.
#' \emph{Journal of Classification}, 37(3), 709--729.
#' \doi{10.1007/s00357-019-09357-x}
#'
#' @seealso [ppoly_index()] and [ppoly_run()], which consume this table;
#'   [ppoly_kl_family()] and [ppoly_gdi()] for the formulas.
#' @family ppoly selection
#'
#' @examples
#' ## ---- 1) the registry itself
#' tab <- ppoly_methods()
#' tab                          # 5 rows x 5 columns, fixed order
#' tab$method                   # "KL" "PWKL" "HKL" "MPWKL" "GDI"
#' tab$family                   # "kl" "kl" "kl" "kl" "gdi"
#' tab$direction                # every method is maximized
#'
#' ## ---- 2) which methods need a posterior
#' tab$method[tab$needs == "point"]     # "KL": a point estimate suffices
#' tab$method[tab$family == "kl"]       # the four KL-family indices
#'
#' ## ---- 3) the table also drives the error message of ppoly_index()
#' Qc   <- rbind(c(1, 1, 1, 0), c(1, 2, 0, 1),
#'               c(2, 1, 1, 0), c(2, 2, 1, 1))
#' p1   <- matrix(1 / 3, 3, 4)          # a flat, three-category item
#' bank <- ppoly_bank(Qc, list(p1, p1))
#' tryCatch(ppoly_index(bank, "SHE", 1L, 1L, est = c(0L, 0L)),
#'          error = function(e) conditionMessage(e))
#' @export
ppoly_methods <- function() {
  data.frame(
    method    = c("KL", "PWKL", "HKL", "MPWKL", "GDI"),
    family    = c("kl", "kl", "kl", "kl", "gdi"),
    needs     = c("point", "post", "post", "post", "post"),
    direction = c("max", "max", "max", "max", "max"),
    reference = c("Gao et al. (2019) eq.4",
                  "Gao et al. (2019) eq.5",
                  "Gao et al. (2019) eq.8",
                  "Gao et al. (2019) eq.10",
                  "Gao et al. (2019) eq.14"),
    stringsAsFactors = FALSE
  )
}


# ppoly_methods() rebuilds a data.frame on every call (about 0.4 ms) and item selection queries it at every step;
# the registry is static, so cache a copy.
.ppoly_registry <- local({
  tbl <- NULL
  function() {
    if (is.null(tbl)) tbl <<- ppoly_methods()
    tbl
  }
})


#' Compute the four KL-family indices of one candidate item
#'
#' Evaluates the four KL-type item selection indices of Gao et al. (2019) --
#' `KL`, `PWKL`, `HKL` and `MPWKL`, Eqs. (4), (5), (8) and (10) -- for a
#' single candidate item, given the responses so far and the posterior they
#' induce over the \eqn{2^K} attribute patterns. Returning the whole family
#' from one call is cheap because all four read the same \eqn{2^K x 2^K}
#' divergence matrix that the bank stores for the item; the vectorised
#' counterpart that scores every item with one method is [ppoly_index()].
#' Works in the polytomous parametric framework: the bank must carry the
#' category response functions, and nothing is estimated, calibrated or
#' randomized here.
#'
#' @param bank A `ppoly_bank`, typically from [ppoly_bank()], [ppoly_fit()] or
#'   [ppoly_bank_from_parms()]. It must contain `probs` (a list of length `J`
#'   of `(m_j + 1) x 2^K` category probability matrices), `patterns` (the
#'   `2^K x K` table), `max_score` and the precomputed `J x 2^K x 2^K` array
#'   `kl`; every bank built by the package has them, and any other object
#'   raises an error.
#' @param responses Observed scores of the answered items: an integer vector
#'   of length `length(administered)`, in the same order as `administered`,
#'   entry `i` in `0..bank$max_score[administered[i]]`. Used only to build the
#'   posterior when `post = NULL`; with `post` supplied the values are ignored
#'   (they are still coerced with [as.integer()]) and are not validated.
#' @param administered Item indices already answered: an integer vector of
#'   length `length(responses)`, entries in `1..J`, in the same order as
#'   `responses`. The empty vector means "nothing answered yet", which is a
#'   legitimate starting state: the posterior is then uniform.
#' @param item The candidate item: a single integer in `1..J`, the item whose
#'   index is wanted. A vector, `NA`, or an index outside `1..J` raises an
#'   error, and `item` is validated here even when `post` is supplied.
#' @param est Current attribute estimate, used by `KL`, `PWKL` and `HKL`.
#'   Either a 0/1 vector of length `K` in the row order of `bank$patterns`
#'   (see [cdcat_patterns()]) or the row index of such a pattern, given as a
#'   single integer in `1..2^K`. `NULL` (default) uses the EAP pattern: the
#'   posterior marginal of each attribute is compared with 0.5, and a marginal
#'   of exactly 0.5 counts as mastered. `MPWKL` averages over all patterns and
#'   ignores `est`. A pattern that is not a row of the table, a vector of the
#'   wrong length, or `NA` raises an error.
#' @param post Pattern posterior used as weights: a numeric vector of length
#'   \eqn{2^K}, non-negative, in the row order of `bank$patterns`, typically
#'   the value of [ppoly_post()]. `NULL` (default) computes it from
#'   `responses` and `administered`. `KL` ignores it; `PWKL`, `HKL` and
#'   `MPWKL` use it. It is not rescaled and not length-checked here: supply
#'   normalized weights, because a wrong length either raises
#'   "non-conformable arguments" or recycles silently.
#'
#' @return A named numeric vector of length 4, in the fixed order `KL`,
#'   `PWKL`, `HKL`, `MPWKL`, all non-negative; larger is better. It is not a
#'   probability and is comparable only across items within one call.
#'   \describe{
#'     \item{`KL`}{unweighted sum of the divergences between the estimate and
#'       every pattern; reads `est` and not `post`.}
#'     \item{`PWKL`}{the same sum weighted by `post`; reads both.}
#'     \item{`HKL`}{`PWKL` with the extra weight `1 / d`, where `d` is the
#'       Euclidean distance from the estimate; the estimate's own term gets
#'       weight 0.}
#'     \item{`MPWKL`}{double posterior average; independent of `est`.}
#'   }
#'   A zero probability in `probs` can make an entry `Inf`; see Details.
#'
#' @details
#' Write \eqn{P_j(y \mid \alpha_c)} for the probability that item \eqn{j}
#' scores \eqn{y} under pattern \eqn{c}, i.e. row \eqn{y + 1}, column
#' \eqn{c} of `bank$probs[[j]]`, with \eqn{y = 0..m_j}, and \eqn{\pi_c} for
#' `post`. The building block is the directed divergence
#' \deqn{KL_j(\hat\alpha, \alpha_c) = \sum_{y=0}^{m_j}
#'   P_j(y \mid \hat\alpha) \log
#'   \frac{P_j(y \mid \hat\alpha)}{P_j(y \mid \alpha_c)}}
#' where the log is weighted by the response distribution of the *current
#' estimate*, so the direction is \eqn{KL(\hat\alpha \,\|\, \alpha_c)}, not
#' the reverse. KL is asymmetric and reversing it changes the item ranking.
#' The four indices are
#' \deqn{KL = \sum_{c=1}^{2^K} KL_j(\hat\alpha, \alpha_c)}
#' \deqn{PWKL = \sum_{c=1}^{2^K} \pi_c \, KL_j(\hat\alpha, \alpha_c)}
#' \deqn{HKL = \sum_{c=1}^{2^K} \pi_c \,
#'   \frac{KL_j(\hat\alpha, \alpha_c)}{d(\alpha_c, \hat\alpha)}}
#' \deqn{MPWKL = \sum_{m=1}^{2^K} \pi_m \sum_{c=1}^{2^K}
#'   \pi_c \, KL_j(\alpha_m, \alpha_c)}
#' with \eqn{d(\alpha_c, \hat\alpha)} the Euclidean distance between the two
#' patterns. In `HKL` the term \eqn{c = \hat\alpha} has distance 0 and
#' divergence 0, so its weight is set to 0 rather than \eqn{1/0}: that avoids
#' \eqn{0 \times \infty} and changes no other term.
#'
#' These are Eqs. (4), (5), (8) and (10) of Gao et al. (2019). The pattern
#' table follows [cdcat_patterns()], and so do `post` and the columns of
#' `probs`.
#'
#' \strong{Which quantities each index reads.} A useful check when debugging:
#' `KL` does not read `post` and `MPWKL` does not read `est`; `PWKL` and
#' `HKL` read both. The qualification is that the default `est` is itself an
#' EAP summary of `post`, so with `est = NULL` changing the weights can still
#' move `KL`. With a single plausible pattern (`post` a point mass), `PWKL`
#' and `HKL` collapse to the corresponding `KL` terms, up to the distance
#' weight.
#'
#' \strong{Zero probabilities.} If some \eqn{P_j(y \mid \alpha_c) = 0} while
#' \eqn{P_j(y \mid \hat\alpha) > 0}, the log ratio is infinite and the whole
#' vector becomes `Inf`. This is a statement about the bank -- for example a
#' top category that a non-master can never reach -- not a numerical
#' accident, and it is not smoothed. `Inf` is a legitimate score for the
#' caller: [ppoly_index()] ranks such an item as maximally attractive and
#' [ppoly_run()] may administer it. If finite values are needed, smooth the
#' probabilities before building the bank.
#'
#' \strong{Empty state.} With nothing answered, `post` is uniform and every
#' posterior marginal is exactly 0.5, so the default `est` is the
#' all-mastered pattern (the comparison is `>= 0.5`). Pass `est` explicitly
#' to start from a different pattern.
#'
#' \strong{Cost.} After the posterior (about \eqn{O(\sum_a 2^K)} for the
#' answered items) one call is \eqn{O(2^K)}: one row of the precomputed
#' array plus a few vector operations, about 0.2 ms on the two-item example.
#' The array itself is built once by [ppoly_bank()] and costs
#' \eqn{J \times 4^K} doubles, about 1.2 MB at `J = 150`, `K = 5`.
#'
#' \strong{Errors.} The call stops when
#' \itemize{
#'   \item `bank` is not a `ppoly_bank`;
#'   \item `item` is not a single integer in `1..J`;
#'   \item `est` is neither a length-`K` 0/1 vector nor a row index of
#'     `bank$patterns`;
#'   \item `responses` and `administered` differ in length, or a response is
#'     outside its item's score range (only when `post = NULL`);
#'   \item the posterior is identically zero ("All posterior weights are
#'     zero."), which a response with probability zero under every pattern
#'     causes.
#' }
#'
#' @references
#' Gao, X., Wang, D., Cai, Y., & Tu, D. (2019). Cognitive diagnostic
#' computerized adaptive testing for polytomously scored items.
#' \emph{Journal of Classification}, 37(3), 709--729.
#' \doi{10.1007/s00357-019-09357-x}
#'
#' @seealso [ppoly_index()] to score the whole bank at once; [ppoly_gdi()] for
#'   the one index outside the KL family; [ppoly_post()] for `post`;
#'   [ppoly_bank()] for the object read here; [ppoly_run()] for the loop that
#'   consumes these indices.
#' @family ppoly selection
#'
#' @examples
#' set.seed(1)
#' ## ---- 1) a two-item, two-attribute bank with three categories per item
#' Qc <- rbind(c(1, 1, 1, 0), c(1, 2, 0, 1),
#'             c(2, 1, 1, 0), c(2, 2, 1, 1))
#' mk <- function(S1, S2) rbind("0" = 1 - S1, "1" = S1 * (1 - S2),
#'                              "2" = S1 * S2)
#' p1 <- mk(c(0.1, 0.9, 0.1, 0.9), c(0.1, 0.1, 0.9, 0.9))
#' p2 <- mk(c(0.2, 0.8, 0.2, 0.8), c(0.3, 0.3, 0.7, 0.7))
#' bank <- ppoly_bank(Qc, list(p1, p2))
#'
#' ## item 1 was answered 1; score item 2
#' ppoly_kl_family(bank, responses = 1L, administered = 1L, item = 2L)
#' ## KL 2.2058, PWKL 0.1103, HKL 0.1071, MPWKL 0.1949
#'
#' ## ---- 2) what each index reads: the estimate and the weights
#' post <- ppoly_post(bank, 1L, 1L)          # 0.09 0.81 0.01 0.09
#' v1 <- ppoly_kl_family(bank, 1L, 1L, 2L, est = c(1L, 0L))
#' v2 <- ppoly_kl_family(bank, 1L, 1L, 2L, est = c(0L, 0L))
#' round(rbind(v1, v2), 4)
#' ## KL moves 2.2058 -> 1.7991, MPWKL stays 0.1949: it ignores est
#' ## the default path rebuilds exactly the same weights from the responses
#' identical(ppoly_kl_family(bank, 1L, 1L, 2L),
#'           ppoly_kl_family(bank, 1L, 1L, 2L, post = post))   # TRUE
#' round(ppoly_kl_family(bank, 1L, 1L, 2L, est = c(1L, 0L),
#'                       post = rep(0.25, 4)), 4)
#' ## 2.2058 0.5515 0.4707 0.5006: with uniform weights PWKL = KL / 4
#'
#' ## ---- 3) edge cases
#' ## nothing answered: uniform posterior, all-mastered default estimate
#' round(ppoly_kl_family(bank, integer(0), integer(0), 2L), 4)
#' ## 2.2058 0.5515 0.4707 0.5006
#' ## an item index outside 1..J is refused before any computation
#' tryCatch(ppoly_kl_family(bank, 1L, 1L, 99L),
#'          error = function(e) conditionMessage(e))
#' ## a zero probability cell makes every component of the family infinite
#' pz <- rbind("0" = c(0.8, 0.2, 0.8, 0.2),
#'             "1" = c(0.2, 0.6, 0.2, 0.6),
#'             "2" = c(0.0, 0.2, 0.0, 0.2))
#' bz <- ppoly_bank(Qc, list(pz, pz))
#' ppoly_kl_family(bz, 1L, 1L, 1L)           # KL PWKL HKL MPWKL: all Inf
#' @export
ppoly_kl_family <- function(bank, responses, administered, item, est = NULL,
                            post = NULL) {
  if (!inherits(bank, "ppoly_bank")) {
    .cdcat_abort("`bank` must be a ppoly_bank.")
  }
  item <- as.integer(item)
  if (length(item) != 1L || item < 1L || item > bank$J) {
    .cdcat_abort("`item` must be a single integer in 1..J.")
  }
  administered <- as.integer(administered)
  responses    <- as.integer(responses)

  if (is.null(post)) {
    post <- if (length(administered)) {
      ppoly_post(bank, responses, administered)
    } else {
      rep(1 / nrow(bank$patterns), nrow(bank$patterns))
    }
  }

  a_hat <- if (is.null(est)) as.integer(crossprod(post, bank$patterns) >= 0.5)
           else as.integer(bank$patterns[.ppoly_pattern_index(bank, est), ])

  ## Inner KL matrix: computed when the bank is built and stored in `bank$kl[, , ]`.
  ##   KL    = KLmat[alpha_hat, ]
  ##   PWKL  = KLmat[alpha_hat, ] * post
  ##   HKL   = PWKL * 1/d
  ##   MPWKL = pi^T * KLmat * pi
  L <- nrow(bank$patterns)
  KLmat <- bank$kl[item, , ]
  if (is.null(dim(KLmat))) KLmat <- matrix(KLmat, L, L)   # guard against 1-D collapse

  a_idx <- .ppoly_pattern_index(bank, a_hat)
  inner <- as.numeric(KLmat[a_idx, ])           # treat the current estimate as the truth

  KL <- sum(inner)
  PWKL <- sum(inner * post)

  ## Euclidean distance: at d = 0 the pattern is alpha_hat itself and the inner KL is always 0; weight 0 avoids 0 * Inf
  d <- sqrt(rowSums((bank$patterns -
                       matrix(a_hat, L, bank$K, byrow = TRUE))^2))
  inv_d <- ifelse(d > 0, 1 / d, 0)

  HKL <- sum(inner * post * inv_d)

  ## MPWKL: treat every d as the truth once, then weight by the posterior
  MPWKL <- sum(post * as.numeric(KLmat %*% post))

  c(KL = KL, PWKL = PWKL, HKL = HKL, MPWKL = MPWKL)
}


#' Compute the GDI index of one candidate item
#'
#' Computes the GDI index of Gao et al. (2019, Eq. 14) for a single
#' candidate item: the posterior-weighted variance, over the
#' \eqn{2^K} attribute patterns, of the probability that the item scores
#' above zero. It is the only index of this module outside the KL family, and
#' it asks a different question -- how differently the item treats the
#' plausible patterns, i.e. how well it separates masters from non-masters.
#' Works in the polytomous parametric framework and needs the category
#' response functions and a posterior; nothing is estimated, calibrated or
#' randomized here.
#'
#' @param bank A `ppoly_bank`, typically from [ppoly_bank()], [ppoly_fit()] or
#'   [ppoly_bank_from_parms()]. It must contain `probs` (a list of length `J`
#'   of `(m_j + 1) x 2^K` category probability matrices), `max_score`,
#'   `patterns` and the precomputed `J x 2^K` matrix `above` of
#'   \eqn{P(X_j \ge 1 \mid \alpha_c)}; every bank built by the package has
#'   them, and any other object raises an error.
#' @param responses Observed scores of the answered items: an integer vector
#'   of length `length(administered)`, in the same order as `administered`,
#'   entry `i` in `0..bank$max_score[administered[i]]`. Used only to build the
#'   posterior when `post = NULL`; with `post` supplied the values are ignored
#'   (they are still coerced with [as.integer()]) and are not validated.
#' @param administered Item indices already answered: an integer vector of
#'   length `length(responses)`, entries in `1..J`, in the same order as
#'   `responses`. The empty vector means "nothing answered yet", which is a
#'   legitimate starting state: the posterior is then uniform.
#' @param item The candidate item: a single integer in `1..J`, the item whose
#'   index is wanted. It is coerced with [as.integer()] but, unlike in
#'   [ppoly_kl_family()], it is **not** range-checked: an index outside
#'   `1..J` fails later with an obscure subscript error and a vector fails
#'   with "incorrect number of dimensions". Validate it upstream, or call
#'   [ppoly_index()], which checks the whole bank at once.
#' @param post Pattern posterior used as weights: a numeric vector of length
#'   \eqn{2^K}, non-negative, in the row order of `bank$patterns`, typically
#'   the value of [ppoly_post()]. `NULL` (default) computes it from
#'   `responses` and `administered`. It enters both the weighted mean and the
#'   weighted variance. It is not rescaled and not length-checked here: a
#'   wrong length either raises "non-conformable arguments" or recycles
#'   silently.
#'
#' @return A single non-negative numeric scalar. Larger is better. It lies in
#'   `[0, 0.25]`, the largest possible variance of a variable bounded by 0 and
#'   1; `0` means every pattern has the same probability of scoring above
#'   zero, so the item separates nothing. It is not a probability and is
#'   comparable only across items within one call.
#'
#' @details
#' With \eqn{\pi_c} the posterior weight of pattern \eqn{c}, and
#' \eqn{P_j(X_j \ge 1 \mid \alpha_c) = \sum_{y=1}^{m_j}
#' P_j(y \mid \alpha_c) = 1 - P_j(0 \mid \alpha_c)}, the probability that
#' item \eqn{j} scores above zero under that pattern,
#' \deqn{\bar{p}_j = \sum_{c=1}^{2^K} \pi_c \,
#'   P_j(X_j \ge 1 \mid \alpha_c)}
#' \deqn{GDI_j = \sum_{c=1}^{2^K} \pi_c \,
#'   \left( P_j(X_j \ge 1 \mid \alpha_c) - \bar{p}_j \right)^2}
#' This is Eq. (14) of Gao et al. (2019). Both sums are over patterns, not
#' over score categories or examinees: `post` supplies the weights.
#'
#' \strong{What is dispersed.} The paper measures the dispersion of the
#' probability of a score *above zero*, not of the expected score. Using the
#' expected score \eqn{E[X_j \mid \alpha_c]} instead gives a different
#' quantity, which is not GDI; on the two-item example the two differ by a
#' factor of about two (`0.0324` against `0.0665`). The squaring is equally
#' essential: the weighted deviations from the weighted mean sum to zero
#' exactly, so without the square the index would be 0 for every item.
#'
#' \strong{No estimate is read.} GDI depends on the item and on the posterior
#' only, which is why this function has no `est` argument, unlike
#' [ppoly_kl_family()]. Two calls with the same `post` return the same scalar
#' whatever the current attribute estimate is.
#'
#' \strong{Bounds.} Since \eqn{P_j(X_j \ge 1 \mid \alpha_c)} lies in `[0, 1]`
#' and the weights sum to 1, the weighted variance cannot exceed `0.25`. The
#' bound is approached only by a degenerate bank whose success probability is
#' 0 under part of the posterior and 1 under the rest; for a well-behaved
#' item the value is much smaller.
#'
#' \strong{Cost.} After the posterior, one call is \eqn{O(2^K)}: it reads one
#' row of `bank$above` and evaluates two weighted sums, well under a
#' millisecond on the two-item example.
#'
#' \strong{Errors.} The call stops when
#' \itemize{
#'   \item `bank` is not a `ppoly_bank`;
#'   \item `responses` and `administered` differ in length, or a response is
#'     outside its item's score range (only when `post = NULL`);
#'   \item the posterior is identically zero ("All posterior weights are
#'     zero.").
#' }
#' An invalid `item` is not caught here; see the `item` description.
#'
#' @references
#' Gao, X., Wang, D., Cai, Y., & Tu, D. (2019). Cognitive diagnostic
#' computerized adaptive testing for polytomously scored items.
#' \emph{Journal of Classification}, 37(3), 709--729.
#' \doi{10.1007/s00357-019-09357-x}
#'
#' @seealso [ppoly_kl_family()] for the four KL-type indices of the same item;
#'   [ppoly_index()] to score the whole bank with `"GDI"`; [ppoly_post()] for
#'   `post`; [ppoly_methods()] for the registry that names this method.
#' @family ppoly selection
#'
#' @examples
#' set.seed(1)
#' ## ---- 1) the smallest informative bank: 2 items, 3 categories each
#' Qc <- rbind(c(1, 1, 1, 0), c(1, 2, 0, 1),
#'             c(2, 1, 1, 0), c(2, 2, 1, 1))
#' mk <- function(S1, S2) rbind("0" = 1 - S1, "1" = S1 * (1 - S2),
#'                              "2" = S1 * S2)
#' p1 <- mk(c(0.1, 0.9, 0.1, 0.9), c(0.1, 0.1, 0.9, 0.9))
#' p2 <- mk(c(0.2, 0.8, 0.2, 0.8), c(0.3, 0.3, 0.7, 0.7))
#' bank <- ppoly_bank(Qc, list(p1, p2))
#'
#' ## item 1 was answered 1
#' ppoly_gdi(bank, responses = 1L, administered = 1L, item = 2L)   # 0.0324
#' ppoly_gdi(bank, responses = 1L, administered = 1L, item = 1L)   # 0.0576
#' ## both are well inside the [0, 0.25] range of a weighted variance
#'
#' ## ---- 2) recomputing the scalar by hand
#' post  <- ppoly_post(bank, 1L, 1L)   # 0.09 0.81 0.01 0.09
#' above <- bank$above[2L, ]           # 0.2 0.8 0.2 0.8
#' pbar  <- sum(post * above)          # 0.74
#' sum(post * (above - pbar)^2)        # 0.0324, the value printed above
#' ## not the variance of the expected score, which would be 0.0665
#' esc <- bank$esc[2L, ]
#' sum(post * (esc - sum(post * esc))^2)
#'
#' ## ---- 3) edge cases
#' ## nothing answered: uniform posterior, and the item still discriminates
#' ppoly_gdi(bank, integer(0), integer(0), 2L)      # 0.09
#' ## an invalid item is not caught here: the error comes from the subscript
#' tryCatch(ppoly_gdi(bank, 1L, 1L, 99L),
#'          error = function(e) conditionMessage(e))
#' @export
ppoly_gdi <- function(bank, responses, administered, item, post = NULL) {
  if (!inherits(bank, "ppoly_bank")) {
    .cdcat_abort("`bank` must be a ppoly_bank.")
  }
  item <- as.integer(item)
  administered <- as.integer(administered)
  responses    <- as.integer(responses)

  if (is.null(post)) {
    post <- if (length(administered)) {
      ppoly_post(bank, responses, administered)
    } else {
      rep(1 / nrow(bank$patterns), nrow(bank$patterns))
    }
  }

  P  <- bank$probs[[item]]
  m  <- bank$max_score[item]
  ## sum_{y=1}^{b_j} P(Y=y|alpha_c): probability of scoring above zero
  above <- colSums(P[seq_len(m + 1L)[-1L], , drop = FALSE])
  pbar  <- sum(post * above)
  ## The paper asks for the **variance** of the success probabilities, so squared deviations are used; without squaring this is always 0
  sum(post * (above - pbar)^2)
}


#' Score every item in a bank with one selection method
#'
#' The vectorised item-selection entry point of the polytomous parametric
#' module: given the responses so far, it computes the one-step-ahead index
#' of all `J` items under one of the five methods of [ppoly_methods()] and
#' returns one score per item, so the caller can administer the maximum. This
#' is the function [ppoly_run()] calls at every step. The posterior over the
#' \eqn{2^K} patterns is built once and shared by all items; for the same
#' `post` and `est`, the finite entries equal the per-item indices of
#' [ppoly_kl_family()] (the four KL-family entries) and [ppoly_gdi()] (`GDI`).
#' Items already answered, and items excluded by `allowed`, receive `-Inf`.
#' Nothing is calibrated, no random number is consumed and ties are not
#' broken here.
#'
#' @param bank A `ppoly_bank`, typically from [ppoly_bank()], [ppoly_fit()] or
#'   [ppoly_bank_from_parms()]. It must contain `probs`, `patterns`,
#'   `max_score`, the `J x 2^K x 2^K` array `kl` (used by the KL family) and
#'   the `J x 2^K` matrix `above` (used by `GDI`); every bank built by the
#'   package has all of them, and any other object raises an error.
#' @param method Item selection method: a single string, one of `"KL"`,
#'   `"PWKL"`, `"HKL"`, `"MPWKL"` or `"GDI"`, matched case-insensitively
#'   because the value is uppercased internally. An unknown name raises an
#'   error that lists the available methods, in the order of
#'   [ppoly_methods()]. `NA` is reported as an unknown method, `NULL` raises
#'   "argument is of length zero", and a vector of length greater than one
#'   raises "the condition has length > 1".
#' @param responses Observed scores of the answered items: an integer vector
#'   of length `length(administered)`, in the same order as `administered`,
#'   entry `i` in `0..bank$max_score[administered[i]]`. They are passed to
#'   [ppoly_post()], which validates length and range, and then used to build
#'   the posterior; the empty vector means "nothing answered yet" and gives a
#'   uniform posterior.
#' @param administered Item indices already answered: an integer vector of
#'   length `length(responses)`, entries in `1..J`, in the same order as
#'   `responses`. Those items receive `-Inf` in the result and are never
#'   returned as candidates, even when `allowed` lists them again.
#' @param est Current attribute estimate, read by `KL`, `PWKL` and `HKL` and
#'   ignored by `MPWKL` and `GDI`. Either a 0/1 vector of length `K` in the row
#'   order of `bank$patterns` (see [cdcat_patterns()]) or its row index, given
#'   as a single integer in `1..2^K`. `NULL` (default) uses the EAP pattern:
#'   each posterior marginal is compared with 0.5, and a marginal of exactly
#'   0.5 counts as mastered, so with nothing answered the estimate is the
#'   all-mastered pattern. A pattern that is not a row of the table, a vector
#'   of the wrong length, or `NA` raises an error.
#' @param allowed Items that may be selected: an integer vector of indices in
#'   `1..J`, or `NULL` (default) for every item. Items outside `allowed` get
#'   `-Inf`, which is how the quota mechanism of [ppoly_run()] restricts the
#'   candidates; `integer(0)` therefore returns all `-Inf`. The indices are
#'   **not** range-checked: an index above `J` silently extends the result and
#'   fills the new entries with `NA`, not `-Inf`; an `NA` index raises "NAs
#'   are not allowed in subscripted assignments"; `0` masks every item (all
#'   `-Inf`), and a negative index assigns to its complement, so the excluded
#'   positions stay `-Inf`.
#'
#' @return A numeric vector of length `J`, unnamed, higher is better. It is
#'   longer than `J` only when `allowed` holds an index outside `1..J`, in
#'   which case the extra entries are `NA`.
#'   \describe{
#'     \item{finite, `>= 0`}{the item is a candidate. The largest finite value
#'       is the item the method would administer. KL-family values are
#'       unbounded above and can be `Inf` when a probability is exactly zero;
#'       `GDI` lies in `[0, 0.25]`.}
#'     \item{`-Inf`}{item `j` was already administered or is not in `allowed`;
#'       it is not a candidate at this step.}
#'     \item{`NA`}{only when `allowed` contains an index outside `1..J`; it
#'       signals unvalidated input, not a numerical problem.}
#'   }
#'   Values are comparable only within one call and one method: the five
#'   methods are on different scales.
#'
#' @details
#' Write \eqn{KL_j} for the item-level divergence of [ppoly_kl_family()] and
#' \eqn{\pi_c} for the posterior weight of pattern \eqn{c}. For item \eqn{j}
#' the `KL` score is
#' \deqn{s_j = \sum_{c=1}^{2^K} KL_j(\hat\alpha, \alpha_c)}
#' the `PWKL` score is
#' \deqn{s_j = \sum_{c=1}^{2^K} \pi_c \, KL_j(\hat\alpha, \alpha_c)}
#' the `HKL` score is
#' \deqn{s_j = \sum_{c=1}^{2^K} \pi_c \,
#'   \frac{KL_j(\hat\alpha, \alpha_c)}{d(\alpha_c, \hat\alpha)}}
#' and the `MPWKL` score is
#' \deqn{s_j = \sum_{m=1}^{2^K} \pi_m \sum_{c=1}^{2^K}
#'   \pi_c \, KL_j(\alpha_m, \alpha_c)}
#' The `GDI` score, outside the KL family, is the weighted variance of the
#' probability of scoring above zero documented in [ppoly_gdi()]:
#' \deqn{s_j = \sum_{c=1}^{2^K} \pi_c \,
#'   \left( P_j(X_j \ge 1 \mid \alpha_c) - \bar{p}_j \right)^2}
#' These are Eqs. (4), (5), (8), (10) and (14) of Gao et al. (2019).
#'
#' \strong{How one call works.} All items are scored at once. The KL array is
#' sliced at the estimate's row, giving a `J x 2^K` matrix of divergences;
#' `KL` sums its rows, `PWKL` multiplies it by `post`, `HKL` scales each
#' column by the reciprocal distance first and then multiplies by `post`, and
#' `MPWKL` flattens the array to a `(J * 2^K) x 2^K` matrix and applies two
#' matrix products. `GDI` reads `bank$above`, forms the row-wise weighted mean
#' and multiplies the squared deviations by `post`. The items do not interact,
#' so scoring the whole bank and scoring one item at a time give identical
#' finite values.
#'
#' \strong{Masking order.} Administered items are set to `-Inf` first, and
#' `allowed` is applied afterwards by copying the scores into a fresh vector
#' that is `-Inf` everywhere else. Consequently an item that is both answered
#' and allowed stays `-Inf`; the exclusion cannot be undone by the quota
#' mechanism.
#'
#' \strong{Ties.} The function returns the scores and stops there: the choice
#' among equal maxima is the caller's. [ppoly_run()] samples uniformly among
#' the items attaining the maximum, as the paper prescribes; that draw is the
#' only random step of the selection, and it happens outside this function.
#'
#' \strong{Cost.} One call costs \eqn{O(J \, 2^K)} for `KL`, `PWKL` and
#' `GDI`, and \eqn{O(J \, 4^K)} for `HKL` and `MPWKL`, which read the
#' divergence array for each pattern pair; memory is one `J x 2^K` matrix plus
#' the bank. On the two-item example a whole-bank call takes about 0.3 ms; the
#' precomputed array itself costs \eqn{J \times 4^K} doubles, about 1.2 MB at
#' `J = 150`, `K = 5`.
#'
#' \strong{Errors.} The call stops when
#' \itemize{
#'   \item `bank` is not a `ppoly_bank`;
#'   \item `method` is not one of the five methods of [ppoly_methods()];
#'   \item `est` is neither a length-`K` 0/1 vector nor a row index of
#'     `bank$patterns`;
#'   \item `responses` and `administered` differ in length, or a response is
#'     outside its item's score range;
#'   \item the posterior is identically zero ("All posterior weights are
#'     zero.").
#' }
#' `allowed` is not validated; see its description.
#'
#' @references
#' Gao, X., Wang, D., Cai, Y., & Tu, D. (2019). Cognitive diagnostic
#' computerized adaptive testing for polytomously scored items.
#' \emph{Journal of Classification}, 37(3), 709--729.
#' \doi{10.1007/s00357-019-09357-x}
#'
#' @seealso [ppoly_kl_family()] and [ppoly_gdi()] for the per-item formulas;
#'   [ppoly_methods()] for the registry; [ppoly_post()] for the posterior;
#'   [ppoly_run()] for the CAT loop that consumes this vector;
#'   [ppoly_stop_fixed()] for the termination rule of the example run.
#' @family ppoly selection
#'
#' @examples
#' set.seed(1)
#' ## ---- 1) score every item, then take the maximum
#' Qc <- rbind(c(1, 1, 1, 0), c(1, 2, 0, 1),
#'             c(2, 1, 1, 0), c(2, 2, 1, 1))
#' mk <- function(S1, S2) rbind("0" = 1 - S1, "1" = S1 * (1 - S2),
#'                              "2" = S1 * S2)
#' p1 <- mk(c(0.1, 0.9, 0.1, 0.9), c(0.1, 0.1, 0.9, 0.9))
#' p2 <- mk(c(0.2, 0.8, 0.2, 0.8), c(0.3, 0.3, 0.7, 0.7))
#' bank <- ppoly_bank(Qc, list(p1, p2))
#'
#' s <- ppoly_index(bank, "PWKL", responses = 1L, administered = 1L)
#' s                       # -Inf 0.1103: item 1 is out
#' which.max(s)            # 2, the item PWKL would administer next
#'
#' ## ---- 2) the five methods, candidate control and the estimate
#' sapply(c("KL", "PWKL", "HKL", "MPWKL", "GDI"), function(m)
#'   round(ppoly_index(bank, m, integer(0), integer(0)), 3))
#' ## 2 x 5: scales differ, so compare within a column only
#' ppoly_index(bank, "PWKL", 1L, 1L, allowed = 2L)      # only item 2
#' ppoly_index(bank, "PWKL", 1L, 1L, allowed = integer(0))   # all -Inf
#' ppoly_index(bank, "PWKL", 1L, 1L, est = c(1L, 1L))   # -Inf 0.3272
#' ## method names are case-insensitive
#' identical(ppoly_index(bank, "pwkl", 1L, 1L),
#'           ppoly_index(bank, "PWKL", 1L, 1L))                  # TRUE
#'
#' ## ---- 3) errors, then the loop this vector feeds
#' tryCatch(ppoly_index(bank, "SHE", 1L, 1L),
#'          error = function(e) conditionMessage(e))
#' tryCatch(ppoly_index(bank, "PWKL", 1L, 1L, est = c(1L, 1L, 1L)),
#'          error = function(e) conditionMessage(e))
#'
#' \donttest{
#' ## ppoly_index() is what ppoly_run() calls at every step
#' set.seed(3)
#' pat <- sample.int(nrow(bank$patterns), 30L, replace = TRUE)
#' dat <- matrix(0L, 30L, bank$J)
#' for (i in 1:30) for (j in 1:bank$J)
#'   dat[i, j] <- sample.int(3L, 1L, prob = bank$probs[[j]][, pat[i]]) - 1L
#' truth <- bank$patterns[pat, , drop = FALSE]
#' out <- ppoly_run(bank, dat, "PWKL", ppoly_stop_fixed(2L),
#'                  truth = truth, seed = 4)
#' ppoly_indices(out)[c("PMR", "AMR")]   # about 0.767 and 0.883
#' }
#' @export
ppoly_index <- function(bank, method, responses, administered, est = NULL,
                         allowed = NULL) {
  if (!inherits(bank, "ppoly_bank")) {
    .cdcat_abort("`bank` must be a ppoly_bank.")
  }
  method <- toupper(method)
  tab <- .ppoly_registry()
  if (!method %in% tab$method) {
    .cdcat_abort("Unknown item selection method `", method, "`; available: ",
                 paste(tab$method, collapse = ", "), ".")
  }
  administered <- as.integer(administered)
  responses    <- as.integer(responses)

  ## Compute the posterior once
  L <- nrow(bank$patterns)
  post <- if (length(administered)) {
    ppoly_post(bank, responses, administered)
  } else {
    rep(1 / L, L)
  }

  ## Row index of the current estimated pattern (parsed once)
  a_idx <- if (is.null(est)) {
    as.integer(crossprod(post, bank$patterns) >= 0.5)
    .ppoly_pattern_index(bank, as.integer(crossprod(post, bank$patterns) >= 0.5))
  } else {
    .ppoly_pattern_index(bank, est)
  }

  ## Score all items at once (BLAS matrix operations, avoiding J R loops)
  if (identical(method, "GDI")) {
    above <- bank$above                                   # J x L
    pbar  <- as.numeric(above %*% post)                   # length J
    dev2  <- (above - pbar)^2                             # J x L
    s <- as.numeric(dev2 %*% post)
  } else {
    KLarr <- bank$kl                                      # J x L x L
    ## inner_j = KLarr[j, a_idx, ], i.e. J x L
    inner <- KLarr[, a_idx, , drop = FALSE]
    inner <- matrix(inner, nrow = bank$J, ncol = L)
    if (identical(method, "KL")) {
      s <- rowSums(inner)
    } else if (identical(method, "PWKL")) {
      s <- as.numeric(inner %*% post)
    } else if (identical(method, "HKL")) {
      d <- sqrt(rowSums((bank$patterns -
                           matrix(bank$patterns[a_idx, ], L, bank$K,
                                  byrow = TRUE))^2))
      inv_d <- ifelse(d > 0, 1 / d, 0)
      s <- as.numeric((inner * rep(inv_d, each = bank$J)) %*% post)
    } else {                                              # MPWKL
      ## 3-D arrays cannot be used with %*% directly, so flatten to (J*L) x L
      M <- matrix(KLarr, nrow = bank$J * L)
      v <- matrix(as.numeric(M %*% post), nrow = bank$J)  # J x L
      s <- as.numeric(v %*% post)
    }
  }

  s <- as.numeric(s)
  s[administered] <- -Inf
  if (!is.null(allowed)) {
    ## Note: when allowed is empty, s[!integer(0)] changes nothing, so -Inf must be assigned explicitly
    keep <- rep(-Inf, bank$J)
    keep[allowed] <- s[allowed]
    s <- keep
  }
  unname(s)
}
