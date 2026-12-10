# =============================================================================
# p01-select-exposure.R  --  exposure-control family (the GDI family)
# -----------------------------------------------------------------------------
# The family shares one base, the "KL-based GDI":
#
#
# It gives exactly the same values as p01_sel_kl() in p01-select-kl.R; only the name differs (Li et al., 2021).
# It is numerically identical to p01_sel_kl() in p01-select-kl.R; only the name
# differs (Li et al., 2021 keep calling it GDI). **Do not** confuse it with
# p01_sel_gdi() (Kaplan's variance form).
#
# 5 methods:
#   MDGDI      maximum deviation: items whose attribute coverage deviation reaches LB are excluded outright (-Inf)
#   MLGDI      maximum restriction: items with attribute coverage deviation >= LB or exposure rate >= rmax are excluded,
#              the remaining items are scored in a "randomized interval" that narrows as the test progresses
#   MMGDI      attribute balance weights: GDI multiplied by prod_k (LB - used_k) / LB
#   SWDGDI     symmetric weighting: penalizes both under- and over-coverage, then multiplies by the normalized GDI
# Five methods:
#   MDGDI      maximum deviation: items whose coverage deviation is >= LB are
#              excluded outright (-Inf)
#   MLGDI      maximum limitation: items with deviation >= LB or exposure
#              >= rmax are excluded; the rest are scored inside a randomesque
#              interval that narrows as the test proceeds
#   MMGDI      attribute-balance weight: GDI times prod_k (LB - used_k) / LB
#   SWDGDI     symmetric weighting: penalizes both under- and over-coverage,
#              then multiplies the normalized GDI
#   CP_SWDGDI  constrained probability: SWDGDI plus a target exposure rate r and
#              a randomesque interval
#
# [Known behavior, do not "fix" it]
#   MMGDI factor turns negative when used_k > LB, so an item covering two such attributes is boosted,
#   because the two negatives cancel out. This is inherent to the reference algorithm and explains its maximum exposure rate of 1.000.
# [KNOWN BEHAVIOUR, DO NOT "FIX"]
#   The MMGDI factor turns negative once used_k > LB, so an item covering two
#   such attributes gets two negative factors and is boosted instead. That is
#   the reference algorithm's own behavior, and the reason its maximum
#   exposure can reach 1.000. The code deliberately does not clamp it.
# =============================================================================


#' Count how many administered items measure each attribute
#'
#' Sums the columns of the Q-matrix over the administered items, giving the
#' per-attribute coverage used by the balance and deviation rules.
#'
#' @param bank A `p01_bank`; only `Q` and `K` are read.
#' @param administered Integer vector of item indices already answered; the
#'   empty vector is allowed and yields all zeros.
#' @return An integer vector of length `K`; entry `k` is the number of
#'   administered items that measure attribute `k`.
#' @noRd
.p01_attr_used <- function(bank, administered) {
  if (!length(administered)) return(rep(0L, bank$K))
  colSums(bank$Q[administered, , drop = FALSE])
}


#' Rescale a numeric vector to the unit interval
#'
#' Maps the observed range of `x` onto `[0, 1]`. A vector whose entries are
#' all equal, or whose range is not finite, has no scale to map, so it is
#' returned as all ones; callers rely on that convention to mean "no
#' information from this factor".
#'
#' @param x Numeric vector, non-empty.
#' @return A numeric vector of the same length, with the smallest entry 0 and
#'   the largest 1, or all ones in the degenerate case.
#' @noRd
.p01_unit <- function(x) {
  rng <- range(x)
  if (!is.finite(rng[1]) || diff(rng) == 0) return(rep(1, length(x)))
  (x - rng[1]) / diff(rng)
}


#' Validate the researcher's attribute weight vector
#'
#' `W` gives one weight per attribute, so it cannot be omitted and cannot be a
#' scalar: a scalar would force every attribute to share one weight and hide
#' the researcher's policy. The vector form is required even when all weights
#' are equal, e.g. `c(1, 1, 1)`.
#'
#' @param W The weight vector supplied by the researcher; `NULL` is rejected.
#' @param K Number of attributes, a positive integer.
#' @param name Argument name used in the error messages, a character scalar.
#' @return A numeric vector of length `K`, returned as a plain double.
#' @noRd
.p01_check_weights <- function(W, K, name = "W") {
  if (is.null(W)) {
    .cdcat_abort("`", name, "` must be supplied by the researcher: a weight vector of length",
                 " equal to the number of attributes (", K, "), e.g. c(1, 1.2, 1.5, 1.8, 2). ",
                 "It cannot be omitted and cannot be replaced by a single number.")
  }
  if (!is.numeric(W)) .cdcat_abort("`", name, "` must be a numeric vector.")
  if (anyNA(W)) .cdcat_abort("`", name, "` must not contain NA.")
  if (length(W) != K) {
    .cdcat_abort("`", name, "` must have length K = ", K, " (the number of attributes); got ",
                 length(W), ".", if (length(W) == 1L) {
                   " A single value gives every attribute the same weight; supply one weight per attribute."
                 } else "")
  }
  if (any(W <= 0)) {
    .cdcat_abort("`", name, "` must have every element > 0 (weights cannot be negative or zero).")
  }
  as.numeric(W)
}


#' KL-form GDI of every item at one pattern
#'
#' Computes \eqn{GDI_j = \sum_c KL_j(\hat{\alpha} \| \alpha_c)}, the sum of
#' the item-level KL divergences over all patterns, from the log tables cached
#' in the bank. The estimate is supplied as a row index, so the pattern table
#' is not searched again for every item.
#'
#' @param bank A `p01_bank` carrying `cache`.
#' @param est_id Row index of the current estimate in `bank$ks`; a single
#'   integer in `1..2^K`.
#' @return A numeric vector of length `J`, larger is better.
#' @noRd
.p01_gdi_kl <- function(bank, est_id) {
  unname(rowSums(.p01_kl_for(bank, est_id)))
}


#' Prospective attribute coverage spread of every item
#'
#' Adds each item's Q-vector to the current per-attribute coverage counts and
#' returns the spread (maximum minus minimum) of the resulting counts. A small
#' value means the item would even out the coverage; a large value means it
#' would concentrate the test on the attributes it measures.
#'
#' @param bank A `p01_bank`; only `Q` and `K` are read.
#' @param administered Integer vector of item indices already answered; the
#'   empty vector means nothing has been covered yet.
#' @return A numeric vector of length `J`; entry `j` is the spread of
#'   `colSums(Q[administered, ]) + Q[j, ]`, non-negative and at most the
#'   current coverage maximum plus one.
#' @noRd
.p01_coverage_dev <- function(bank, administered) {
  used <- .p01_attr_used(bank, administered)
  cover <- sweep(bank$Q, 2L, used, "+")
  apply(cover, 1L, function(z) max(z) - min(z))
}


#' Validate that an object is a p01 bank
#'
#' The exposure family reads `Q`, `ks`, `K`, `J` and `cache` with no further
#' class checks, so the class is asserted once here and the bank is returned.
#'
#' @param bank Any object.
#' @return `bank`, unchanged, when it inherits from `"p01_bank"`.
#' @noRd
.p01_bank_of <- function(bank) {
  if (!inherits(bank, "p01_bank")) .cdcat_abort("`bank` must be a p01_bank.")
  bank
}


#' Select the next item by maximum-deviation GDI
#'
#' Scores every item of a dichotomous parametric bank with the
#' maximum-deviation GDI rule (MDGDI) of Li et al. (2021) and returns one
#' value per item, so the caller can administer the largest. The base score is
#' the KL-form GDI, the sum of the divergences between the current attribute
#' estimate and the \eqn{2^K} patterns; an item whose prospective attribute
#' coverage spread reaches `LB` is set to `-Inf` and drops out of the
#' candidate set. This is an exposure-control rule in the sense that it
#' spreads the test over the attributes, not over the items: item exposure is
#' not modeled here. The function needs a calibrated bank and a current
#' estimate; it reads no response data and consumes no random numbers.
#'
#' @param bank A `p01_bank`, typically from [p01_bank()], [p01_gen_bank()] or
#'   [p01_as_bank()]. It must carry `Q` (the `J x K` 0/1 matrix), `K`, `J`,
#'   `ks` (the `2^K x K` pattern table) and the precomputed log tables in
#'   `cache`; every bank built by those functions does. Any other object
#'   raises an error (`bank` must be a `p01_bank`).
#' @param post Posterior over the \eqn{2^K} patterns: a numeric vector of
#'   length \eqn{2^K} in the row order of [cdcat_patterns()], normally from
#'   [p01_estimate()] or the main loop. It is **not read** by this rule --
#'   the KL-form GDI depends on `est`, not on the posterior -- and is kept
#'   only so that every selection index shares one signature, so a wrong
#'   length is not detected. [p01_index()] always supplies it.
#' @param est Current attribute estimate: a numeric vector of length `K` with
#'   entries 0/1, i.e. one row of `bank$ks` (see [cdcat_patterns()]). The GDI
#'   is computed from this pattern only. A vector of another length raises an
#'   error from [cdcat_pattern_id()]; a length-`K` vector with a value outside
#'   0/1 is not a row of the table and leaves the GDI `NA`, which propagates
#'   into the returned scores.
#' @param ctx Administration context: a list with the six elements
#'   `administered`, `responses`, `exposed`, `n_done`, `t` and `max_len`,
#'   normally built by the main loop and forwarded by [p01_index()]. `NULL`
#'   (the default) means an empty test with nothing exposed and a 20-item cap:
#'   `administered = integer(0)`, `exposed` all 0, `n_done = t = 0`,
#'   `max_len = 20`. This rule reads `administered` only; `responses`,
#'   `exposed`, `n_done` and `t` are not used, so a hand-built list only needs
#'   `administered` (the main loop always supplies all six). `administered`
#'   must be a vector of item indices in `1..J`.
#' @param LB Coverage-deviation threshold: a single numeric scalar, default
#'   `3`. The deviation of item \eqn{j} is the spread of the attribute
#'   coverage counts **after** adding \eqn{j}, and an item with deviation
#'   `>= LB` is set to `-Inf`. Larger values exclude fewer items; `LB = 0`
#'   excludes every item, `LB = Inf` excludes none, and `NA` silently excludes
#'   none because the comparison yields `NA`. A vector is recycled across
#'   items, which is almost never intended.
#'
#' @return A numeric vector of length `J`, unnamed; entry `j` is the score of
#'   item `j` and larger is better. It is the KL-form GDI, not a probability,
#'   and is comparable only within one call.
#'   \describe{
#'     \item{finite, `>= 0`}{the item is a candidate. The value equals the
#'       [p01_sel_kl()] score of the same item at the same `est`, so the
#'       largest value is the plain-GDI pick among the survivors.}
#'     \item{`-Inf`}{the item's prospective coverage deviation is `>= LB`; it
#'       is not a candidate at this step. If every entry is `-Inf`,
#'       [p01_select()] falls back to a uniformly random candidate.}
#'     \item{`NA`}{`est` is not a row of `bank$ks`; the estimate was not
#'       validated, so the value signals bad input, not a numerical problem.}
#'   }
#'
#' @details
#' Write \eqn{\hat{\alpha}} for `est`, \eqn{\alpha_c} for pattern \eqn{c} of
#' the \eqn{2^K} patterns and \eqn{p_{jc} = P(X_j = 1 \mid \alpha_c)} for the
#' success probability stored in `bank$p1`. The base score is the KL-form GDI
#' \deqn{GDI_j = \sum_{c=1}^{2^K} \sum_{y=0}^{1}
#'   P(y \mid \hat{\alpha}) \log
#'   \frac{P(y \mid \hat{\alpha})}{P(y \mid \alpha_c)},}
#' with \eqn{P(1 \mid \alpha) = p_{jc}} and
#' \eqn{P(0 \mid \alpha) = 1 - p_{jc}}. This is Eq. (7) of Li et al. (2021)
#' and numerically the unweighted KL index of [p01_sel_kl()]; it is **not** the
#' posterior-variance GDI of [p01_sel_gdi()], although both are called GDI in
#' the literature.
#'
#' Coverage is counted per attribute. With \eqn{u_k = \sum_{j \in A_t} Q_{jk}}
#' the number of already administered items that measure attribute \eqn{k},
#' the prospective coverage of item \eqn{j} is \eqn{c_{jk} = u_k + Q_{jk}} and
#' its deviation is
#' \deqn{d_j = \max_k c_{jk} - \min_k c_{jk}.}
#' The deviation is a range across attributes, not a sum, and it is measured
#' **after** adding item \eqn{j}: an item that fills the least covered
#' attribute lowers the spread and survives, an item that widens it is
#' excluded. The score is
#' \deqn{s_j = GDI_j \quad \mathrm{if} \quad d_j < LB, \qquad
#'   s_j = -\infty \quad \mathrm{otherwise}.}
#' This is the MDGDI rule of Li et al. (2021).
#'
#' Boundary cases and cost:
#' \itemize{
#'   \item on an empty test every \eqn{u_k} is 0, so an item that measures all
#'     `K` attributes has \eqn{d_j = 0} and every other item has
#'     \eqn{d_j = 1}; consequently any `LB > 1` leaves the first selection
#'     unaffected, and the default `LB = 3` is not binding there;
#'   \item `LB` is compared with raw counts, so it does not scale with the test
#'     length; a value larger than the largest attainable spread excludes
#'     nothing;
#'   \item the rule controls attribute coverage only. A high-GDI item can still
#'     be administered to every examinee; MLGDI and CP_SWDGDI in this family
#'     are the rules that also use item exposure;
#'   \item one call costs \eqn{O(J 2^K)} for the GDI plus \eqn{O(JK)} for the
#'     deviations, and allocates two length-`J` vectors.
#' }
#' The call stops when `bank` is not a `p01_bank`. `post`, `ctx` and `LB` are
#' used as supplied and are not validated; see their descriptions.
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
#' @seealso [p01_sel_mlgdi()], [p01_sel_mmgdi()], [p01_sel_swdgdi()] and
#'   [p01_sel_cp_swdgdi()] for the rest of the family; [p01_sel_kl()] for the
#'   unweighted index this rule starts from; [p01_sel_gdi()] for the
#'   posterior-variance GDI; [p01_index()] and [p01_run()] for the dispatch
#'   that calls this function.
#' @family p01 selection
#'
#' @examples
#' set.seed(1)
#' ## ---- 1) minimal: one bank, one estimate, one score vector
#' Q    <- p01_gen_Q(K = 3, J = 12, seed = 1)
#' gs   <- cbind(g = rep(0.15, 12), s = rep(0.10, 12))
#' bank <- p01_gen_bank(Q, model = "DINA", gs.parm = gs)
#' post <- rep(1 / nrow(bank$ks), nrow(bank$ks))
#' est  <- c(1, 0, 1)                  # pattern 101, row 6 of bank$ks
#'
#' s <- p01_sel_mdgdi(bank, post, est, LB = 3)
#' length(s)                           # 12, one score per item
#' range(s)                            # 1.550292 8.391461: all survive
#' which.max(s)                        # 5: the largest GDI, same as KL
#' round(head(s, 3), 4)                # 5.5943 6.2012 5.5943
#'
#' ## ---- 2) after four answers coverage is uneven and LB starts to bite
#' ctx <- list(administered = 1:4, responses = c(1L, 0L, 1L, 1L),
#'             exposed      = c(3L, 2L, 1L, rep(0L, 9L)),
#'             n_done = 10L, t = 4L, max_len = 20L)
#' s3 <- p01_sel_mdgdi(bank, post, est, ctx, LB = 3)   # all survive
#' s1 <- p01_sel_mdgdi(bank, post, est, ctx, LB = 1)
#' which(is.finite(s1))                # 3: only the A3 item evens the counts
#'
#' ## ---- 3) an impossible threshold, and the error path
#' s0 <- p01_sel_mdgdi(bank, post, est, LB = 0)
#' all(!is.finite(s0))                 # TRUE: no candidate is left
#' tryCatch(p01_sel_mdgdi(list(), post, est),
#'          error = function(e) conditionMessage(e))
#'
#' \donttest{
#' ## the same rule through the main loop, with the context built for us
#' d <- p01_gen_data(Q, N = 60, model = "DINA", gs.parm = gs, seed = 3)
#' out <- p01_run(bank, d$dat, selection = "MDGDI",
#'                termination = p01_stop_fixed(6),
#'                args = list(LB = 2), truth = d$attribute, seed = 4)
#' round(p01_indices(out)[c("PMR", "AMR")], 3)   # 0.817 0.939
#' round(max(summary(out)$exposure), 3)          # 0.917
#' }
#' @export
p01_sel_mdgdi <- function(bank, post, est, ctx = NULL, LB = 3) {
  bank <- .p01_bank_of(bank)
  ctx  <- ctx %||% .p01_ctx(bank)
  gdi  <- .p01_gdi_kl(bank, cdcat_pattern_id(est, bank$ks))
  dev  <- .p01_coverage_dev(bank, ctx$administered)
  gdi[dev >= LB] <- -Inf
  gdi
}


#' Select the next item by maximum-limitation GDI
#'
#' Scores every item with the maximum-limitation GDI rule (MLGDI) of Li et al.
#' (2021): the KL-form GDI is turned into a randomesque score, and two limits
#' remove items from the candidate set, a coverage-spread limit `LB` and an
#' exposure-rate limit `rmax`. The randomesque interval is widest at the start
#' of the test and collapses onto the plain GDI at the end, so early items are
#' chosen almost at random and late items almost by GDI; that is how the rule
#' spreads item exposure. It needs a calibrated bank, a current estimate and an
#' administration context that carries the exposure counts, and it consumes
#' `J` random numbers per call.
#'
#' @param bank A `p01_bank`, typically from [p01_bank()], [p01_gen_bank()] or
#'   [p01_as_bank()]. It must carry `Q`, `K`, `J`, `ks` and the log tables in
#'   `cache`; every bank built by those functions does. Any other object
#'   raises an error.
#' @param post Posterior over the \eqn{2^K} patterns: a numeric vector of
#'   length \eqn{2^K} in the row order of [cdcat_patterns()]. It is **not
#'   read** by this rule -- the KL-form GDI depends on `est` -- and is kept
#'   only for a uniform signature, so a wrong length is not detected.
#' @param est Current attribute estimate: a numeric vector of length `K` with
#'   entries 0/1, one row of `bank$ks` (see [cdcat_patterns()]). The GDI is
#'   computed from this pattern only. A vector of another length raises an
#'   error from [cdcat_pattern_id()]; a value outside 0/1 leaves the GDI `NA`
#'   and the draws then fail with a warning.
#' @param ctx Administration context: a list with the six elements
#'   `administered`, `responses`, `exposed`, `n_done`, `t` and `max_len`,
#'   normally built by the main loop. `NULL` (the default) means an empty
#'   test with nothing exposed and a 20-item cap: `administered =
#'   integer(0)`, `exposed` all 0, `n_done = t = 0`, `max_len = 20`. This rule
#'   reads `administered` (for the coverage spread), `exposed` and `n_done`
#'   (for the exposure rate), and `t` and `max_len` (for the interval width);
#'   only `responses` is unused, so a hand-built list must supply those five
#'   elements. `exposed` must have one entry per item, and `n_done` and `t`
#'   must be non-negative counts.
#' @param LB Coverage-deviation threshold: a single numeric scalar, default
#'   `3`. An item is excluded when its prospective coverage spread, computed
#'   exactly as in [p01_sel_mdgdi()], is `>= LB`. `LB = Inf` disables this
#'   limit, `LB = 0` excludes every item, and `NA` silently excludes nothing
#'   because the comparison is `NA`.
#' @param rmax Exposure-rate ceiling: a single numeric scalar, default `0.2`.
#'   The rate of item \eqn{j} is `exposed[j] / max(1, n_done + 1)`, the number
#'   of finished examinees who saw the item over the number of finished
#'   examinees plus the one being tested; an item with rate `>= rmax` is
#'   excluded. `rmax = 1` excludes nothing in a normal run, `rmax <= 0`
#'   excludes every item, and `NA` silently excludes nothing. Not validated.
#'
#' @return A numeric vector of length `J`, unnamed; larger is better. The
#'   finite entries are **not** GDI values: each is an independent draw from
#'   the item's own randomesque interval, so two calls with the same state
#'   return different numbers unless the RNG is reset.
#'   \describe{
#'     \item{finite, `>= 0`}{the item is a candidate. The draw normally lies
#'       inside the interval spanned by the smallest and largest finite GDI of
#'       the bank, so it is on the GDI scale but is not that item's GDI.}
#'     \item{`-Inf`}{the item was excluded by `rmax` or by `LB`; it is not a
#'       candidate. If every entry is `-Inf`, [p01_select()] falls back to a
#'       uniformly random candidate.}
#'     \item{`NA`}{`est` is not a row of `bank$ks`; the GDI is missing and the
#'       draws fail with a warning.}
#'   }
#'
#' @details
#' Write \eqn{n =} `ctx$t` for the number of items already answered and
#' \eqn{L_{max} =} `ctx$max_len` for the cap. The GDI is the KL-form one
#' documented in [p01_sel_mdgdi()], \eqn{GDI_j}, and the width of the
#' randomesque interval is
#' \deqn{f = 1 - \frac{n + 1}{\max(1, L_{max})}.}
#' The per-item interval is
#' \deqn{lo_j = GDI_j - f (GDI_j - \min_i GDI_i), \qquad
#'   hi_j = GDI_j + f (\max_i GDI_i - GDI_j),}
#' and the score is one independent draw
#' \eqn{s_j \sim U(\min(lo_j, hi_j), \max(lo_j, hi_j))}. At the first
#' selection \eqn{f = 1 - 1/L_{max}}, so every interval nearly spans the whole
#' GDI range and the choice is almost random; when \eqn{n + 1 = L_{max}} the
#' width is 0 and \eqn{s_j = GDI_j}. A hand-built context with
#' \eqn{n \ge L_{max}} makes \eqn{f} negative, but the `min`/`max` in the draw
#' keep the interval ordered, so the width simply grows again; [p01_run()]
#' never lets that happen because it stops at the cap.
#'
#' Two limits are applied **after** the draw, in this order:
#' \enumerate{
#'   \item exposure: the items with `exposed / max(1, n_done + 1) >= rmax`
#'     become `-Inf`;
#'   \item coverage: the items with prospective spread `>= LB` become `-Inf`.
#' }
#' The drawn values are computed for every item before the exclusions, so a
#' call always advances the RNG by `J` numbers even when most items are
#' excluded.
#'
#' Interpretation and traps:
#' \itemize{
#'   \item never compare the returned values with a GDI; they are random by
#'     design. Reset the seed to reproduce a choice;
#'   \item the exposure rate counts **finished** examinees only
#'     (`ctx$exposed` over `n_done + 1`), so during the first examinee's test
#'     every rate is 0 and `rmax` cannot exclude anything;
#'   \item the cap is only meaningful when the design is feasible: the bank
#'     must be able to supply the required number of administrations without
#'     any item exceeding `rmax`. When `J x rmax` is smaller than the total
#'     number of administrations `N x L`, every item eventually reaches
#'     `rmax`, all candidates are excluded, and the random fallback of
#'     [p01_select()] takes over, so the realized maximum rate can rise well
#'     above `rmax`;
#'   \item in a feasible design the realized maximum rate sits at `rmax`,
#'     because an item at the cap is never selected again;
#'   \item on an empty test with the default `max_len = 20`, \eqn{f = 0.95}
#'     and the first pick is nearly uniform over the GDI range.
#' }
#' Cost is \eqn{O(J 2^K)} for the GDI plus \eqn{O(JK)} for the spreads and
#' `J` uniform draws per call.
#'
#' The call stops when `bank` is not a `p01_bank`. `post`, `ctx`, `LB` and
#' `rmax` are used as supplied and are not validated; see their descriptions.
#'
#' @references
#' Li, J., Ma, L., Zeng, P., & Kang, C. (2021). New item selection method
#' accommodating practical constraints in cognitive diagnostic computerized
#' adaptive testing: Maximum deviation and maximum limitation global
#' discrimination indexes. \emph{Frontiers in Psychology}, 12, 619771.
#' \doi{10.3389/fpsyg.2021.619771}
#'
#' @seealso [p01_sel_mdgdi()] for the same coverage rule without
#'   randomization; [p01_sel_cp_swdgdi()] for the other exposure-aware rule;
#'   [p01_sel_kl()] for the deterministic index this rule starts from;
#'   [p01_select()] for the fallback when every candidate is excluded;
#'   [p01_index()] and [p01_run()] for the dispatch that calls this function.
#' @family p01 selection
#'
#' @examples
#' ## ---- 1) minimal: the score is a draw, so a seed is required
#' Q    <- p01_gen_Q(K = 3, J = 12, seed = 1)
#' gs   <- cbind(g = rep(0.15, 12), s = rep(0.10, 12))
#' bank <- p01_gen_bank(Q, model = "DINA", gs.parm = gs)
#' post <- rep(1 / nrow(bank$ks), nrow(bank$ks))
#' est  <- c(1, 0, 1)
#'
#' set.seed(1)
#' s <- p01_sel_mlgdi(bank, post, est, LB = 3, rmax = 0.2)
#' length(s)                           # 12
#' range(s)                            # 1.951848 8.031900 with this seed
#'
#' ## ---- 2) a mid-test context: the exposure limit now removes items
#' ctx <- list(administered = 1:4, responses = c(1L, 0L, 1L, 1L),
#'             exposed      = c(3L, 2L, 1L, rep(0L, 9L)),
#'             n_done = 10L, t = 4L, max_len = 20L)
#' set.seed(1)
#' s <- p01_sel_mlgdi(bank, post, est, ctx, LB = 3, rmax = 0.2)
#' is.finite(s[1])                     # FALSE: 3 / 11 >= 0.2
#' is.finite(s[2])                     # TRUE:  2 / 11 <  0.2
#' round(s[2:5], 4)                    # 4.6223 5.5005 6.5978 4.2954
#'
#' ## ---- 3) rmax = 0 excludes everything, and the class check fires
#' s0 <- p01_sel_mlgdi(bank, post, est, ctx, LB = 3, rmax = 0)
#' all(!is.finite(s0))                 # TRUE
#' tryCatch(p01_sel_mlgdi(list(), post, est),
#'          error = function(e) conditionMessage(e))
#'
#' \donttest{
#' ## a full run with a feasible cap: the maximum rate lands on rmax
#' d <- p01_gen_data(Q, N = 60, model = "DINA", gs.parm = gs, seed = 3)
#' out <- p01_run(bank, d$dat, selection = "MLGDI",
#'                termination = p01_stop_fixed(6),
#'                args = list(LB = 2, rmax = 0.6),
#'                truth = d$attribute, seed = 4)
#' round(p01_indices(out)[c("PMR", "AMR")], 3)   # 0.717 0.878
#' round(max(summary(out)$exposure), 3)          # 0.6
#' }
#' @export
p01_sel_mlgdi <- function(bank, post, est, ctx = NULL, LB = 3, rmax = 0.2) {
  bank <- .p01_bank_of(bank)
  ctx  <- ctx %||% .p01_ctx(bank)
  gdi  <- .p01_gdi_kl(bank, cdcat_pattern_id(est, bank$ks))
  dev  <- .p01_coverage_dev(bank, ctx$administered)

  ## Interval width frac falls from 1 to 0: 1 - (items answered + 1) / max length
  frac <- 1 - (ctx$t + 1) / max(1, ctx$max_len)
  lo <- gdi - frac * (gdi - min(gdi))
  hi <- gdi + frac * (max(gdi) - gdi)

  ## runif min/max are recycled **elementwise**: the j-th draw uses lo[j] and hi[j],
  ## so this line draws once per item within its own interval (equivalent to the per-item runif loop in the original).
  ## runif recycles min / max **elementwise**: the j-th draw uses lo[j] and hi[j],
  ## so this line draws once inside each item's own interval (equivalent to the
  ## reference implementation's per-item runif loop). Only a degenerate scalar
  ## lo / hi would turn it into one shared interval, which is why the length is
  ## checked above.
  if (length(lo) != bank$J || length(hi) != bank$J) {
    .cdcat_abort("Internal error: the randomesque interval bounds must have one entry per item (", bank$J, ").")
  }
  out <- stats::runif(bank$J, pmin(lo, hi), pmax(lo, hi))

  exposure <- ctx$exposed / max(1, ctx$n_done + 1)
  out[exposure >= rmax] <- -Inf
  out[dev >= LB] <- -Inf
  out
}


#' Select the next item by attribute-balance GDI
#'
#' Scores every item with the attribute-balance GDI rule (MMGDI) of Li et al.
#' (2021): the KL-form GDI is multiplied by a factor that rewards items
#' measuring attributes that have been used rarely and penalizes items
#' measuring attributes already seen often. The factor is a product over the
#' attributes the item measures, so a multi-attribute item is pulled towards
#' the attributes it still lacks. This is the attribute-coverage member of the
#' exposure-control family: it does not use item exposure counts, and its
#' factor is deliberately not clamped, which is why a fully covered attribute
#' can make the factor negative. It needs a calibrated bank and a current
#' estimate; it consumes no random numbers.
#'
#' @param bank A `p01_bank`, typically from [p01_bank()], [p01_gen_bank()] or
#'   [p01_as_bank()]. It must carry `Q`, `K`, `J`, `ks` and the log tables in
#'   `cache`; every bank built by those functions does. Any other object
#'   raises an error.
#' @param post Posterior over the \eqn{2^K} patterns: a numeric vector of
#'   length \eqn{2^K} in the row order of [cdcat_patterns()]. It is **not
#'   read** by this rule -- the KL-form GDI depends on `est` -- and is kept
#'   only for a uniform signature, so a wrong length is not detected.
#' @param est Current attribute estimate: a numeric vector of length `K` with
#'   entries 0/1, one row of `bank$ks` (see [cdcat_patterns()]). The GDI is
#'   computed from this pattern only. A vector of another length raises an
#'   error from [cdcat_pattern_id()]; a value outside 0/1 leaves the GDI `NA`
#'   and the returned scores then become `NA`.
#' @param ctx Administration context: a list with the six elements
#'   `administered`, `responses`, `exposed`, `n_done`, `t` and `max_len`,
#'   normally built by the main loop. `NULL` (the default) means an empty test
#'   with nothing exposed and a 20-item cap: `administered = integer(0)`,
#'   `exposed` all 0, `n_done = t = 0`, `max_len = 20`. This rule reads
#'   `administered` only; the other five elements are unused, so a hand-built
#'   list only needs `administered` (the main loop always supplies all six).
#' @param LB Target coverage count per attribute: a single numeric scalar,
#'   default `3`, or a numeric vector of length `K` for attribute-specific
#'   targets. Used as \eqn{(LB_k - u_k) / LB_k}, so `LB` must be positive;
#'   with `LB = 3` an attribute used three times contributes a factor 0 and an
#'   attribute used more than three times contributes a negative factor. Not
#'   validated: zero makes the factor `NaN` or infinite, `NA` propagates, and
#'   a vector of length other than 1 or `K` is recycled by `rep_len()`.
#'
#' @return A numeric vector of length `J`, unnamed; larger is better. Entries
#'   are `GDI_j` times the balance factor and are not on a probability scale.
#'   \describe{
#'     \item{positive}{the item measures attributes that are still below their
#'       target; the value is at most its GDI and the largest value is the
#'       MMGDI pick. An even number of over-used attributes makes the factor
#'       positive again and can push the value above the GDI; see Details.}
#'     \item{0}{the item measures an attribute already used exactly `LB`
#'       times; the factor is 0 and the item is scored but never preferred
#'       while a positive score exists.}
#'     \item{negative}{the item measures one or more attributes already used
#'       more than `LB` times and an odd number of them; this is the
#'       reference algorithm's own behavior and is not clamped.}
#'     \item{`NA`}{`est` is not a row of `bank$ks`; the input was not
#'       validated.}
#'   }
#'
#' @details
#' With \eqn{u_k = \sum_{j \in A_t} Q_{jk}} the number of administered items
#' that measure attribute \eqn{k}, \eqn{LB_k} the target and \eqn{GDI_j} the
#' KL-form GDI of [p01_sel_mdgdi()], the score is
#' \deqn{a_j = \prod_{k:\, Q_{jk} = 1} \frac{LB_k - u_k}{LB_k}, \qquad
#'   s_j = GDI_j \, a_j.}
#' Attributes the item does not measure contribute a factor 1, so the product
#' runs only over the measured attributes. This is the MMGDI rule of Li et al.
#' (2021).
#'
#' The factor has three regimes, and the third is the one to know about:
#' \itemize{
#'   \item \eqn{u_k < LB_k}: the factor lies in `(0, 1]`, so the item keeps
#'     part of its GDI; the less covered the attribute, the larger the share;
#'   \item \eqn{u_k = LB_k}: the factor is exactly 0;
#'   \item \eqn{u_k > LB_k}: the factor is negative. It is **deliberately not
#'     clamped**, because the reference algorithm does not clamp it. An item
#'     measuring two over-used attributes gets the product of two negative
#'     factors, which is positive: with `LB = 3` and \eqn{u = (4, 4, 0)}, an
#'     A1+A2 item gets \eqn{(-1/3)(-1/3) = +1/9} and is boosted, while an
#'     A1-only item gets \eqn{-1/3} and a negative score. This is why MMGDI
#'     can concentrate all administrations on a few multi-attribute items.
#' }
#' On an empty test every \eqn{u_k} is 0, so every factor is 1 and the score
#' is exactly the KL index of [p01_sel_kl()].
#'
#' \strong{Coverage, not exposure.} The rule balances attribute coverage only
#' and never looks at `exposed`; it can drive the maximum item exposure rate
#' to 1.000. In the package's validation run with `J = 60`, `L = 15` and
#' `LB = 10`, the attribute-coverage range fell from 5.05 to 2.15 (the
#' intended effect) while the maximum exposure rate reached 1.000 (the side
#' effect). Pair it with [p01_sel_mlgdi()] or [p01_sel_cp_swdgdi()] when item
#' security matters.
#'
#' \strong{Cost.} One call is \eqn{O(J 2^K)} for the GDI plus \eqn{O(JK)} for
#' the factors and allocates two length-`J` vectors.
#'
#' @references
#' Li, J., Ma, L., Zeng, P., & Kang, C. (2021). New item selection method
#' accommodating practical constraints in cognitive diagnostic computerized
#' adaptive testing: Maximum deviation and maximum limitation global
#' discrimination indexes. \emph{Frontiers in Psychology}, 12, 619771.
#' \doi{10.3389/fpsyg.2021.619771}
#'
#' @seealso [p01_sel_mdgdi()] and [p01_sel_mlgdi()] for the rules that exclude
#'   items instead of reweighting them; [p01_sel_swdgdi()] for the
#'   researcher-weighted version; [p01_sel_kl()] for the empty-test value;
#'   [p01_index()] and [p01_run()] for the dispatch that calls this function.
#' @family p01 selection
#'
#' @examples
#' set.seed(1)
#' ## ---- 1) minimal: with nothing answered MMGDI is the KL index
#' Q    <- p01_gen_Q(K = 3, J = 12, seed = 1)
#' gs   <- cbind(g = rep(0.15, 12), s = rep(0.10, 12))
#' bank <- p01_gen_bank(Q, model = "DINA", gs.parm = gs)
#' post <- rep(1 / nrow(bank$ks), nrow(bank$ks))
#' est  <- c(1, 0, 1)
#'
#' s <- p01_sel_mmgdi(bank, post, est, LB = 3)
#' identical(s, unname(p01_sel_kl(bank, post, est)))   # TRUE
#' round(head(s, 3), 4)                # 5.5943 6.2012 5.5943
#'
#' ## ---- 2) after four answers the A3-only item keeps the largest share
#' ctx <- list(administered = 1:4, responses = c(1L, 0L, 1L, 1L),
#'             exposed = rep(0L, 12), n_done = 0L, t = 4L, max_len = 20L)
#' s <- p01_sel_mmgdi(bank, post, est, ctx, LB = 3)
#' round(s[1:4], 4)                    # 1.8648 2.0671 3.7295 0.3445
#' which.max(s)                        # 3: A3 has been used once of three
#'
#' ## ---- 3) every attribute is past LB: the factor turns negative
#' ctx8 <- list(administered = c(1L, 4L, 6L, 8L, 9L, 2L, 5L, 7L),
#'              responses = rep(1L, 8), exposed = rep(0L, 12),
#'              n_done = 0L, t = 8L, max_len = 20L)
#' round(p01_sel_mmgdi(bank, post, est, ctx8, LB = 3), 3)
#' ## items 4 and 6 measure two over-used attributes and turn positive
#'
#' \donttest{
#' ## a full run: attribute coverage improves, item exposure does not
#' d <- p01_gen_data(Q, N = 60, model = "DINA", gs.parm = gs, seed = 3)
#' out <- p01_run(bank, d$dat, selection = "MMGDI",
#'                termination = p01_stop_fixed(6),
#'                args = list(LB = 2), truth = d$attribute, seed = 4)
#' round(p01_indices(out)[c("PMR", "AMR")], 3)   # 0.850 0.950
#' round(max(summary(out)$exposure), 3)          # 1.000
#' }
#' @export
p01_sel_mmgdi <- function(bank, post, est, ctx = NULL, LB = 3) {
  bank <- .p01_bank_of(bank)
  ctx  <- ctx %||% .p01_ctx(bank)
  gdi  <- .p01_gdi_kl(bank, cdcat_pattern_id(est, bank$ks))
  used <- .p01_attr_used(bank, ctx$administered)
  LB   <- rep_len(LB, bank$K)

  ## Deliberately not truncated: once used_k > LB the factor is negative, so an item covering two such attributes gains instead,
  ## Deliberately not clamped: once used_k > LB the factor is negative, so an
  ## item covering two such attributes is boosted. That is the reference
  ## algorithm's own behavior (see the file header).
  raw <- (LB - used) / LB
  abi <- rep(1, bank$J)
  for (k in seq_len(bank$K)) {
    abi <- abi * ifelse(bank$Q[, k] == 1L, raw[k], 1)
  }
  gdi * abi
}


#' Select the next item by symmetric weighted GDI
#'
#' Scores every item with the symmetric weighted GDI rule (SWDGDI) of Li et al.
#' (2021): each item receives a weighted coverage penalty, built from a lower
#' bound `LB` and an upper bound `U` on the per-attribute coverage counts, and
#' that penalty is turned into a multiplier on the normalized KL-form GDI.
#' Small deviations earn a multiplier near 1, large deviations near 0, so the
#' item that combines a low deviation with a high GDI wins. Unlike MDGDI and
#' MLGDI the rule never excludes an item: every entry is finite. It needs a
#' calibrated bank, a current estimate and a weight vector `W` supplied by the
#' researcher; it consumes no random numbers. The default convention is
#' `"shortfall"`, which is aggressive; `"excess"` reproduces the published
#' SWDGDI results.
#'
#' @param bank A `p01_bank`, typically from [p01_bank()], [p01_gen_bank()] or
#'   [p01_as_bank()]. It must carry `Q`, `K`, `J`, `ks` and the log tables in
#'   `cache`; every bank built by those functions does. Any other object
#'   raises an error.
#' @param post Posterior over the \eqn{2^K} patterns: a numeric vector of
#'   length \eqn{2^K} in the row order of [cdcat_patterns()]. It is **not
#'   read** by this rule -- the KL-form GDI depends on `est` -- and is kept
#'   only for a uniform signature, so a wrong length is not detected.
#' @param est Current attribute estimate: a numeric vector of length `K` with
#'   entries 0/1, one row of `bank$ks` (see [cdcat_patterns()]). The GDI is
#'   computed from this pattern only. A vector of another length raises an
#'   error from [cdcat_pattern_id()]; a value outside 0/1 leaves the GDI `NA`,
#'   and the function then scores on the coverage factor alone because the
#'   unit rescale of a missing GDI returns ones.
#' @param ctx Administration context: a list with the six elements
#'   `administered`, `responses`, `exposed`, `n_done`, `t` and `max_len`,
#'   normally built by the main loop. `NULL` (the default) means an empty test
#'   with nothing exposed and a 20-item cap: `administered = integer(0)`,
#'   `exposed` all 0, `n_done = t = 0`, `max_len = 20`. This rule reads
#'   `administered` only; the other five elements are unused, so a hand-built
#'   list only needs `administered` (the main loop always supplies all six).
#' @param LB Lower bound on coverage per attribute: a single numeric scalar,
#'   default `3`, or a numeric vector of length `K`. It sets the coverage
#'   level below which the `"shortfall"` term penalizes an item; with
#'   `"excess"` it is the level above which over-coverage starts to count.
#'   Not validated; a value of length other than 1 or `K` is recycled by
#'   `rep_len()`, and `NA` makes the call fail at the range test.
#' @param U Upper bound on coverage per attribute: a single numeric scalar or
#'   a numeric vector of length `K`, default `Inf`, which disables the upper
#'   penalty. A finite `U` adds `max(c - U, 0)` to the penalty, so `U` should
#'   be larger than `LB`; with `U < LB` an item can be penalized for being
#'   both below the lower bound and above the upper bound. Not validated;
#'   `NA` makes the call fail at the range test.
#' @param W Attribute weight vector, **required** and supplied by the
#'   researcher: a numeric vector of length `K`, every element strictly
#'   positive, one weight per attribute. It is a weight, not an on/off switch,
#'   so an element of 0 is rejected; to down-weight an attribute use a small
#'   positive value. The vector form is required even when all weights are
#'   equal (e.g. `c(1, 1, 1)`). `NULL` raises "must be supplied by the
#'   researcher"; a scalar, a wrong length, `NA` or a non-positive element
#'   also raises an error that names `W`.
#' @param devdir Which lower-bound convention to use: `"shortfall"` (default)
#'   or `"excess"`, matched by [match.arg()] so an unambiguous prefix such as
#'   `"sh"` is accepted. `"shortfall"` penalizes `max(LB - c, 0)`, the
#'   distance still missing; `"excess"` penalizes `max(c - LB, 0)`, the
#'   distance already overshot. An unknown value raises an error listing the
#'   two choices.
#'
#' @return A numeric vector of length `J`, unnamed, every entry in `[0, 1]`;
#'   larger is better. It is a product of two rescaled factors, not a GDI and
#'   not a probability, so it is comparable only within one call.
#'   \describe{
#'     \item{`1`}{the item has the smallest weighted deviation and the
#'       largest GDI; it is the best possible score.}
#'     \item{`0`}{the item has the largest weighted deviation, or the
#'       smallest GDI; it is scored but never preferred while a positive
#'       score exists.}
#'     \item{finite in `(0, 1)`}{the item trades deviation against GDI; the
#'       larger the value, the better the trade.}
#'   }
#'   No entry is `-Inf`: the rule reweights items and never removes them.
#'
#' @details
#' Write \eqn{u_k = \sum_{j \in A_t} Q_{jk}} for the number of administered
#' items that measure attribute \eqn{k}, and
#' \eqn{c_{jk} = u_k + Q_{jk}} for the coverage if item \eqn{j} is chosen.
#' The weighted deviation is
#' \deqn{d_{jk} = \max(LB_k - c_{jk}, 0) \quad \mathrm{(shortfall)}, \qquad
#'   d_{jk} = \max(c_{jk} - LB_k, 0) \quad \mathrm{(excess)},}
#' \deqn{o_{jk} = \max(c_{jk} - U_k, 0), \qquad
#'   w_j = \sum_{k=1}^{K} W_k \, (d_{jk} + o_{jk}).}
#' The two factors and the score are
#' \deqn{r_j = \frac{\max_i w_i - w_j}{\max_i w_i - \min_i w_i}, \qquad
#'   g_j = \frac{GDI_j - \min_i GDI_i}{\max_i GDI_i - \min_i GDI_i}, \qquad
#'   s_j = r_j \, g_j,}
#' with the convention that a factor is 1 when its denominator is 0 (all
#' weights or all GDI equal). This is the SWDGDI rule of Li et al. (2021).
#' The direction matters: \eqn{r_j} is 1 for the **smallest** deviation and 0
#' for the largest, so the deviation enters as a penalty, not as a reward.
#'
#' The two conventions are not interchangeable:
#' \itemize{
#'   \item `"shortfall"` (default) is active from the first item, because
#'     every under-covered attribute contributes `LB - c > 0`. It pushes hard
#'     towards multi-attribute items that fill several deficits at once and
#'     therefore tends to raise accuracy at the cost of concentrated
#'     exposure;
#'   \item `"excess"` is inert while every attribute is still below `LB`
#'     (then `d = 0`, and with `U = Inf` also `o = 0`), so early selections
#'     are exactly the normalized GDI. It penalizes over-coverage once
#'     attributes pass `LB`. The results reported by Li et al. (2021) for
#'     SWDGDI agree with this convention: accuracy sits just above plain GDI
#'     and the maximum exposure rate is around 0.57.
#' }
#' The paper's convention is therefore `"excess"`, while the default here is
#' `"shortfall"`; pass `devdir = "excess"` to reproduce the published numbers.
#'
#' \strong{Validity range.} Once every attribute has reached `LB` (and none
#' exceeds `U`) all \eqn{w_j} are 0, \eqn{r_j} is 1 and the method collapses to
#' the normalized GDI. A small `LB` therefore stops acting after the first few
#' items; for the bank sizes used in this package a rough rule of thumb is to
#' set `LB` to at least one third of the test length. With `L = 15`, `K = 4`
#' and `LB = 3` the gain over plain GDI is small, because the lower bound is
#' reached early.
#'
#' \strong{Errors and degeneracies.} The call stops when `bank` is not a
#' `p01_bank`, when `W` fails its checks, or when `devdir` is unknown. `LB` and
#' `U` are not validated: an `NA` in either propagates into `w_j` and the
#' range test then fails with "missing value where TRUE/FALSE needed". With no
#' item answered, every \eqn{u_k} is 0, so an item measuring all `K` attributes
#' has the smallest shortfall and keeps the largest share of its GDI.
#'
#' \strong{Cost.} One call is \eqn{O(J 2^K)} for the GDI plus \eqn{O(JK)} for
#' the deviations, and allocates three length-`J` matrices.
#'
#' @references
#' Li, J., Ma, L., Zeng, P., & Kang, C. (2021). New item selection method
#' accommodating practical constraints in cognitive diagnostic computerized
#' adaptive testing: Maximum deviation and maximum limitation global
#' discrimination indexes. \emph{Frontiers in Psychology}, 12, 619771.
#' \doi{10.3389/fpsyg.2021.619771}
#'
#' @seealso [p01_sel_cp_swdgdi()] for the exposure-aware extension of this
#'   rule; [p01_sel_mmgdi()] for the unweighted balance factor;
#'   [p01_sel_mdgdi()] and [p01_sel_mlgdi()] for the exclusion-based rules;
#'   [p01_sel_kl()] for the GDI part; [p01_index()] and [p01_run()] for the
#'   dispatch that calls this function.
#' @family p01 selection
#'
#' @examples
#' set.seed(1)
#' ## ---- 1) minimal: W is required, and the score is a product in [0, 1]
#' Q    <- p01_gen_Q(K = 3, J = 12, seed = 1)
#' gs   <- cbind(g = rep(0.15, 12), s = rep(0.10, 12))
#' bank <- p01_gen_bank(Q, model = "DINA", gs.parm = gs)
#' post <- rep(1 / nrow(bank$ks), nrow(bank$ks))
#' est  <- c(1, 0, 1)
#' W    <- c(1, 1, 1)                  # one weight per attribute
#'
#' s <- p01_sel_swdgdi(bank, post, est, LB = 3, W = W)
#' range(s)                            # 0.0 0.5: zeros are legitimate
#' which.max(s)                        # 5
#' round(head(s, 4), 4)                # 0.0000 0.0000 0.0000 0.1133
#'
#' ## ---- 2) the two conventions pick different items mid-test
#' ctx6 <- list(administered = 1:6, responses = rep(1L, 6),
#'              exposed = rep(0L, 12), n_done = 0L, t = 6L, max_len = 20L)
#' s_short <- p01_sel_swdgdi(bank, post, est, ctx6, LB = 3, W = W)
#' s_excess <- p01_sel_swdgdi(bank, post, est, ctx6, LB = 3, W = W,
#'                            devdir = "excess")
#' which.max(s_short)                  # 5: fills A3, still short of LB
#' which.max(s_excess)                 # 3: avoids the over-used A1
#' round(s_excess[1:3], 4)             # 0.2956 0.3399 0.5911
#'
#' ## ---- 3) W and devdir are validated; W cannot be a scalar
#' tryCatch(p01_sel_swdgdi(bank, post, est, LB = 3),
#'          error = function(e) conditionMessage(e))     # W is missing
#' tryCatch(p01_sel_swdgdi(bank, post, est, LB = 3, W = 1),
#'          error = function(e) conditionMessage(e))     # scalar W
#' tryCatch(p01_sel_swdgdi(bank, post, est, LB = 3, W = W, devdir = "xxx"),
#'          error = function(e) conditionMessage(e))
#'
#' \donttest{
#' ## a full run: SWDGDI balances attributes but does not cap exposure
#' d <- p01_gen_data(Q, N = 60, model = "DINA", gs.parm = gs, seed = 3)
#' out <- p01_run(bank, d$dat, selection = "SWDGDI",
#'                termination = p01_stop_fixed(6),
#'                args = list(LB = 2, W = c(1, 1.2, 1.5)),
#'                truth = d$attribute, seed = 4)
#' round(p01_indices(out)[c("PMR", "AMR")], 3)   # 0.800 0.933
#' round(max(summary(out)$exposure), 3)          # 0.833
#' }
#' @export
p01_sel_swdgdi <- function(bank, post, est, ctx = NULL, LB = 3, U = Inf,
                           W = NULL, devdir = c("shortfall", "excess")) {
  devdir <- match.arg(devdir)
  bank <- .p01_bank_of(bank)
  ctx  <- ctx %||% .p01_ctx(bank)
  W    <- .p01_check_weights(W, bank$K, "W")
  gdi  <- .p01_gdi_kl(bank, cdcat_pattern_id(est, bank$ks))
  used <- .p01_attr_used(bank, ctx$administered)

  K  <- bank$K
  LB <- rep_len(LB, K)
  U  <- rep_len(U, K)

  cover <- sweep(bank$Q, 2L, used, "+")   # attribute coverage counts after selecting this item

  ## Lower-bound term: the two conventions are described in the roxygen block.
  ## Lower-bound term: see the roxygen above for the two conventions. An item
  ## with a small shortfall (or small excess) gets a high score from inv below.
  dev <- if (devdir == "shortfall") {
    pmax(sweep(-cover, 2L, LB, "+"), 0)    # max(LB - cover, 0)
  } else {
    pmax(sweep(cover, 2L, LB, "-"), 0)     # max(cover - LB, 0)
  }
  over <- pmax(sweep(cover, 2L, U, "-"), 0)  # max(cover - U, 0)
  wd   <- as.numeric((dev + over) %*% W)

  ## The smaller the deviation the larger the weight; all weights are 1 when
  ## every item has the same deviation
  inv <- if (diff(range(wd)) == 0) rep(1, length(wd)) else
    (max(wd) - wd) / (max(wd) - min(wd))

  inv * .p01_unit(gdi)
}


#' Select the next item by constrained-probability SWDGDI
#'
#' Scores every item with the constrained-probability SWDGDI rule
#' (CP_SWDGDI) of Li et al. (2021). It starts from the SWDGDI score, then
#' multiplies it by a target-exposure factor \eqn{r / e_j} and draws the result
#' from one of two random intervals: a whole-range uniform draw early in the
#' test and a randomesque interval around the SWDGDI score late in the test.
#' The exposure factor makes items never seen before score several orders of
#' magnitude above items already used, so this is the strongest exposure
#' control of the family: it pushes the observed exposure rate towards `r`.
#' It needs a calibrated bank, a current estimate, the weight vector `W` and an
#' administration context with the exposure counts, and it consumes `2J`
#' random numbers per call.
#'
#' @inheritParams p01_sel_swdgdi
#' @param ctx Administration context: a list with the six elements
#'   `administered`, `responses`, `exposed`, `n_done`, `t` and `max_len`,
#'   normally built by the main loop. `NULL` (the default) means an empty test
#'   with nothing exposed and a 20-item cap: `administered = integer(0)`,
#'   `exposed` all 0, `n_done = t = 0`, `max_len = 20`. This rule reads
#'   `administered` (through SWDGDI), `exposed` and `n_done` (for the exposure
#'   rate), and `t` and `max_len` (for the two random intervals); only
#'   `responses` is unused. `exposed` must have one entry per item.
#' @param r Target exposure rate: a single numeric scalar, default `0.2`,
#'   normally in `(0, 1)`. It enters the score as the factor \eqn{r / e_j},
#'   so for positive \eqn{r} it scales every score by the same constant and
#'   does not change the ranking; \eqn{r = 0} makes every score 0 (a random
#'   choice among ties) and \eqn{r < 0} reverses the ranking. It is not a hard
#'   cap: nothing prevents an item from ending the run above `r`. Not
#'   validated.
#' @param s Interval shrinkage coefficient: a single numeric scalar, default
#'   `1.6`. It divides the distance from the SWDGDI score to the range
#'   extremes when the randomesque interval is built: larger `s` narrows the
#'   interval, `s = 1` uses the full observed range, `s = Inf` removes the
#'   randomization, and `s < 1` widens the interval beyond the observed
#'   range. Not validated: `s <= 0` divides by zero, the bounds become
#'   infinite, the draws become `NaN`, and every score is then set to 0.
#'
#' @return A numeric vector of length `J`, unnamed, every entry finite and
#'   `>= 0`; larger is better. The values are **not** on the `[0, 1]` scale of
#'   SWDGDI: the exposure factor can push them into the thousands, so they are
#'   comparable only within one call.
#'   \describe{
#'     \item{large}{the item is rarely or never exposed, or the exposure
#'       factor makes the draw large; the largest value is the CP_SWDGDI pick.}
#'     \item{small}{the item has already been exposed at a rate near or above
#'       `r`; it can still be picked when every item is in this regime.}
#'     \item{`0`}{the score was not finite (`s <= 0`), or \eqn{r = 0} made
#'       every score 0.}
#'   }
#'   There is no `-Inf`: the rule never excludes an item.
#'
#' @details
#' Write \eqn{sw_j} for the SWDGDI score of [p01_sel_swdgdi()], which already
#' contains the GDI and the weighted coverage penalty. With \eqn{n =} `ctx$t`
#' the items answered, \eqn{L_{max} =} `ctx$max_len` the cap, and
#' \deqn{e_j = \max\left(\frac{\mathrm{exposed}_j}{\max(1, n_{done} + 1)},
#'   10^{-6}\right), \qquad f = \frac{n}{L_{max}},}
#' the two random components are
#' \deqn{R_j \sim U(0, T), \qquad
#'   R^{I}_j \sim U\left(\min(lo_j, hi_j), \max(lo_j, hi_j)\right),}
#' where \eqn{T = \max_i sw_i},
#' \deqn{lo_j = sw_j - \frac{sw_j - \min_i sw_i}{s}, \qquad
#'   hi_j = sw_j + \frac{T - sw_j}{s},}
#' and the score is
#' \deqn{s_j = \frac{r}{e_j} \left[(1 - f) R_j + f R^{I}_j\right].}
#' In words: at the start (\eqn{f = 0}) the score is a uniform draw over
#' `[0, T]` scaled by the exposure factor, so the method is almost random; as
#' the test proceeds the weight moves to \eqn{R^{I}_j}, a randomesque draw
#' around the SWDGDI score, and at the cap (\eqn{f = 1}) only that draw would
#' remain. The last selection happens at \eqn{f = (L_{max} - 1)/L_{max}}, so
#' by then the draw is already close to that limit. Non-finite scores are set
#' to 0 before returning. This is the CP_SWDGDI rule of Li et al. (2021).
#'
#' \strong{Two deliberate differences from the reference implementation} of
#' Li et al. (2021):
#' \itemize{
#'   \item the reference computes `expose <- aa / i`, where `aa` already
#'     includes the items answered by the current examinee; this package uses
#'     the cumulative counts of finished examinees only (`ctx$exposed`), so
#'     results differ slightly while `i` is small;
#'   \item the reference yields `Inf` when exposure is 0, so unseen items tie
#'     for the maximum and one is picked at random; this package floors
#'     exposure at `1e-6`, so unseen items get a very large but finite score.
#'     Both favor unseen items; they only break the tie differently.
#' }
#'
#' \strong{Interpretation and traps.}
#' \itemize{
#'   \item the exposure factor, not the SWDGDI score, dominates whenever some
#'     items are unseen: an unseen item scores about \eqn{10^6 r} times the
#'     random draw, far above any seen item. Expect the method to use the
#'     whole bank before it starts selecting on information;
#'   \item `r` is only a scale when positive; it does not cap exposure. To cap
#'     it, use [p01_sel_mlgdi()] with `rmax`;
#'   \item the two draws are independent per item and per call, so the result
#'     changes between calls with the same state unless the RNG is reset;
#'     [p01_run()] sets the seed once before the examinee loop;
#'   \item on an empty context every \eqn{e_j} is \eqn{10^{-6}}, so all items
#'     receive the same huge multiplier and the draw, not the index, decides.
#' }
#' \strong{Cost.} One call is one SWDGDI evaluation, \eqn{O(J 2^K + JK)}, plus
#' \eqn{O(J)} arithmetic and `2J` uniform draws.
#'
#' @references
#' Li, J., Ma, L., Zeng, P., & Kang, C. (2021). New item selection method
#' accommodating practical constraints in cognitive diagnostic computerized
#' adaptive testing: Maximum deviation and maximum limitation global
#' discrimination indexes. \emph{Frontiers in Psychology}, 12, 619771.
#' \doi{10.3389/fpsyg.2021.619771}
#'
#' @seealso [p01_sel_swdgdi()] for the deterministic score this rule starts
#'   from; [p01_sel_mlgdi()] for the other exposure-aware rule, which uses a
#'   hard cap; [p01_sel_mdgdi()] and [p01_sel_mmgdi()] for the coverage-only
#'   rules; [p01_index()] and [p01_run()] for the dispatch that calls this
#'   function.
#' @family p01 selection
#'
#' @examples
#' ## ---- 1) minimal: unseen items outscore seen ones by orders of magnitude
#' Q    <- p01_gen_Q(K = 3, J = 12, seed = 1)
#' gs   <- cbind(g = rep(0.15, 12), s = rep(0.10, 12))
#' bank <- p01_gen_bank(Q, model = "DINA", gs.parm = gs)
#' post <- rep(1 / nrow(bank$ks), nrow(bank$ks))
#' est  <- c(1, 0, 1)
#' W    <- c(1, 1, 1)
#' ctx  <- list(administered = 1:4, responses = c(1L, 0L, 1L, 1L),
#'              exposed      = c(3L, 2L, 1L, rep(0L, 9L)),
#'              n_done = 10L, t = 4L, max_len = 20L)
#'
#' set.seed(2)
#' s <- p01_sel_cp_swdgdi(bank, post, est, ctx, LB = 3, W = W,
#'                        devdir = "shortfall", r = 0.2, s = 1.6)
#' round(s[c(1, 4, 5)], 1)             # 0.1 25813.1 95212.1
#' which.max(s)                        # 5: an unseen item, decided by the draw
#'
#' ## ---- 2) r scales the scores but does not change their order
#' set.seed(2)
#' a <- p01_sel_cp_swdgdi(bank, post, est, ctx, LB = 3, W = W, r = 0.2)
#' set.seed(2)
#' b <- p01_sel_cp_swdgdi(bank, post, est, ctx, LB = 3, W = W, r = 0.4)
#' isTRUE(all.equal(b, 2 * a))         # TRUE
#' identical(order(a), order(b))       # TRUE
#'
#' ## ---- 3) r = 0 zeroes every score; W is still required
#' all(p01_sel_cp_swdgdi(bank, post, est, ctx, W = W, r = 0) == 0)   # TRUE
#' tryCatch(p01_sel_cp_swdgdi(bank, post, est, ctx),
#'          error = function(e) conditionMessage(e))
#'
#' \donttest{
#' ## a full run: the target rate spreads the bank over the examinees
#' d <- p01_gen_data(Q, N = 60, model = "DINA", gs.parm = gs, seed = 3)
#' out <- p01_run(bank, d$dat, selection = "CP_SWDGDI",
#'                termination = p01_stop_fixed(6),
#'                args = list(LB = 2, W = c(1, 1.2, 1.5)),
#'                truth = d$attribute, seed = 4)
#' round(p01_indices(out)[c("PMR", "AMR")], 3)   # 0.650 0.861
#' round(max(summary(out)$exposure), 3)          # 0.533
#' }
#' @export
p01_sel_cp_swdgdi <- function(bank, post, est, ctx = NULL, LB = 3, U = Inf,
                              W = NULL, devdir = c("shortfall", "excess"),
                              r = 0.2, s = 1.6) {
  devdir <- match.arg(devdir)
  bank <- .p01_bank_of(bank)
  ctx  <- ctx %||% .p01_ctx(bank)
  W    <- .p01_check_weights(W, bank$K, "W")
  sw   <- p01_sel_swdgdi(bank, post, est, ctx, LB = LB, U = U, W = W,
                         devdir = devdir)

  J        <- bank$J
  exposure <- pmax(ctx$exposed / max(1, ctx$n_done + 1), 1e-6)
  frac     <- if (ctx$max_len > 0) ctx$t / ctx$max_len else 1
  top      <- max(sw)

  ## Two random gates: a whole-item draw first, then a draw inside an "S-shaped" interval, shifting from the former to the latter as the test proceeds.
  ## R is one interval shared by all items; Rji is a per-item interval:
  ## Two random gates: first a whole-item random draw, then a draw inside an
  ## "S-shaped" interval; progress moves weight from the former to the latter.
  ## R is shared by all items, Rji is per item; runif recycles min / max
  ## elementwise, so a vector of length J means one draw per item.
  rand_uniform <- stats::runif(J, 0, top)
  lower <- sw - (sw - min(sw)) / s
  upper <- sw + (top - sw) / s
  if (length(lower) != J || length(upper) != J) {
    .cdcat_abort("Internal error: the randomesque interval bounds must have one entry per item (", J, ").")
  }
  rand_interval <- stats::runif(J, pmin(lower, upper), pmax(lower, upper))

  score <- (r / exposure) * ((1 - frac) * rand_uniform + frac * rand_interval)
  score[!is.finite(score)] <- 0
  score
}
