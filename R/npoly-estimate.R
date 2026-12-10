# =============================================================================
#                       classification and distance for npoly
# -----------------------------------------------------------------------------
#
#   classification (per examinee)  seq-GNPED Eq. (15): Euclidean distance on **category responses**
#
#   item selection (MD/GMD-NDI)  Manhattan distance on **scores**
#
#
# =============================================================================


#' Expand polytomous scores into cumulative category responses
#'
#' Converts every observed score \eqn{X_{ij}} into the cumulative category
#' responses \eqn{y_{ijh} = 1\{X_{ij} \ge h\}}, `h = 1..m_j`, and stacks them
#' over the administered items. This is the response representation that the
#' category-level comparison of seq-GNPED Eq. (15) needs: Eq. (15) compares
#' \eqn{y} with the stacked ideal category responses \eqn{\eta_{jh}(\alpha_c)},
#' so both sides must be expanded on the same (item, step) grid in the same
#' order. [npoly_distance()] and [npoly_estimate()] call this function for that
#' reason; call it directly only to inspect or to reuse the expanded vector.
#'
#' The expansion is a pure data-shaping step: it needs no calibration, no
#' attribute patterns and no response model, only the per-item maximum scores
#' that [npoly_bank()] stores in `bank$max_score`.
#'
#' @param responses Numeric vector of length `L` (the number of administered
#'   items), one observed score per item, in the order of `administered` and in
#'   `0..max_score[administered]`. Values are coerced with `as.integer()`, so a
#'   non-integer such as `1.7` is silently truncated to `1`. `NA` is not
#'   rejected by a dedicated check; it makes the range test `NA` and surfaces
#'   as base R's "missing value where TRUE/FALSE needed".
#' @param administered Integer vector of length `L` giving the item indices
#'   that were answered, in administration order, each in `1..J`. The order is
#'   preserved and repeated indices are allowed, each occurrence contributing
#'   its own rows. Must have the same length as `responses`.
#' @param max_score Integer vector of length `J` holding the maximum score
#'   \eqn{m_j} of every item, i.e. its number of steps and one less than its
#'   number of categories; normally `bank$max_score`. Item `j` is addressed by
#'   position `j`, so the vector must cover every index in `administered`; a
#'   shorter vector fails the range check. Names are ignored.
#'
#' @return A data frame with `sum(max_score[administered])` rows and columns
#'   \describe{
#'     \item{`item`}{integer item index, repeated `m_j` times per administered
#'       item.}
#'     \item{`h`}{integer step, running `1..m_j` within each item.}
#'     \item{`y`}{numeric 0/1 indicator, `1` when the observed score reaches
#'       step `h`, `0` otherwise.}
#'   }
#'   Rows are item-major: every step of `administered[1]`, then every step of
#'   `administered[2]`, and so on. That is exactly the row order of
#'   `bank$stack_c[unlist(bank$rows_of[administered]), ]`, which is the
#'   property the callers rely on. With `administered = integer(0)` the result
#'   has zero rows and the same three columns (`y` is `numeric(0)`).
#'
#' @details
#' \strong{Definition.} For item \eqn{j} with \eqn{m_j} steps, a score
#' \eqn{X_{ij}} in \eqn{0..m_j} becomes
#' \deqn{y_{ijh} = 1\{ X_{ij} \ge h \}, \quad h = 1, \dots, m_j,}
#' so \eqn{y_{ijh}} is non-increasing in \eqn{h} and
#' \eqn{\sum_h y_{ijh} = X_{ij}}: the number of ones is the score itself. The
#' returned data frame is that collection of indicators, one row per
#' (item, step) pair.
#'
#' \strong{Why a score has to be expanded at all.} The ideal category response
#' \eqn{\eta_{jh}(\alpha_c)} is also 0/1 and non-increasing in \eqn{h}, so the
#' category level compares two step functions. Putting both on the same grid is
#' what makes that comparison well defined. The score level never expands: it
#' compares \eqn{X_{ij}} with \eqn{\sum_h \eta_{jh}(\alpha_c)} directly.
#' [npoly_distance()] documents both formulas.
#'
#' \strong{Cost and boundary cases.} The result has \eqn{\sum_{j \in A} m_j}
#' rows, not \eqn{L} rows, so a four-category item always contributes three
#' rows -- even when the observed score is 0, in which case all of them have
#' \eqn{y = 0}. The function loops over the administered items and emits them
#' in order, so its cost is linear in the number of administered steps and is
#' negligible against the \eqn{2^K} pattern loop that consumes it.
#'
#' \strong{Errors.} Three conditions are checked, with these messages:
#' \itemize{
#'   \item length mismatch: "`administered` and `responses` must have the same
#'     length.";
#'   \item an item index outside `1..J`: "`administered` is out of range.";
#'   \item a score outside `0..m_j` for its item: for example
#'     "Item 1: response (3) is outside 0..2.".
#' }
#' The higher-level callers validate the same inputs themselves and word the
#' score error differently ("Response to item 1 (response 3) is outside
#' 0..2."), so do not match on the exact text when both paths are possible.
#'
#' @references
#' Li, J., Zheng, H., Kang, C., & Zeng, L. (2023). An efficient non-parametric
#' item selection method for polytomous scoring CD-CAT. \emph{CE-JEME}, 4(4),
#' Article 5. \doi{10.59863/INDP7038}
#'
#' @seealso [npoly_distance()] for the category-level distance that consumes
#'   the output; [npoly_estimate()] for the Eq. (15) classification;
#'   [npoly_bank()] for `max_score`.
#' @family npoly classification
#'
#' @examples
#' ## ---- 1) minimal: a three-category item (m = 2) answered with score 2
#' npoly_y(responses = 2, administered = 1, max_score = 2)
#' ## both steps completed -> y = (1, 1)
#' npoly_y(responses = 1, administered = 1, max_score = 2)$y   # 1, 0
#'
#' ## ---- 2) two items with different numbers of categories
#' y <- npoly_y(c(2, 1), c(1, 3), c(2, 2, 3))
#' y                                 # 5 rows: 2 for item 1, 3 for item 3
#' table(y$item)                     # item 1 twice, item 3 three times
#' tapply(y$y, y$item, sum)          # reproduces the observed scores
#'
#' ## ---- 3) edge cases: nothing answered, and a score above the maximum
#' nrow(npoly_y(integer(0), integer(0), c(2, 3)))   # 0 rows, 3 columns
#' tryCatch(npoly_y(3, 1, 2), error = function(e) conditionMessage(e))
#' @export
npoly_y <- function(responses, administered, max_score) {
  administered <- as.integer(administered)
  responses    <- as.integer(responses)
  if (length(administered) != length(responses)) {
    .cdcat_abort("`administered` and `responses` must have the same length.")
  }
  if (length(administered) == 0L) {
    return(data.frame(item = integer(0), h = integer(0), y = numeric(0)))
  }
  if (any(administered < 1L | administered > length(max_score))) {
    .cdcat_abort("`administered` is out of range.")
  }
  lim <- max_score[administered]
  if (any(responses < 0L | responses > lim)) {
    bad <- which(responses < 0L | responses > lim)[1]
    .cdcat_abort("Item ", administered[bad], ": response (", responses[bad],
                 ") is outside 0..", lim[bad], ".")
  }
  out <- vector("list", length(administered))
  for (i in seq_along(administered)) {
    j <- administered[i]
    h <- seq_len(max_score[j])
    out[[i]] <- data.frame(item = rep(j, length(h)), h = h,
                           y = as.numeric(responses[i] >= h))
  }
  do.call(rbind, out)
}


#' Compute pattern distances to the observed responses
#'
#' Returns one distance per attribute pattern: how far that pattern's ideal
#' response is from the responses actually observed. This is the engine under
#' the whole npoly module -- not a probability and not an estimate, just a
#' non-negative discrepancy that [npoly_post()] turns into weights,
#' [npoly_estimate()] minimizes, and the dynamic termination rules inspect.
#'
#' Two independent choices define the distance. `frame` selects the reference
#' quantity: `"ed"` uses the conjunctive ideal response `eta^(c)` of the
#' uncalibrated bank, `"ged"` the calibrated weighted ideal response `eta^(w)`,
#' which only exists after [npoly_calibrate()]. `level` selects the scale:
#' `"score"` compares observed scores with the scores a pattern implies,
#' `"category"` compares the cumulative category responses of [npoly_y()] with
#' the ideal category responses, which is the comparison behind seq-GNPED
#' Eq. (15). Both choices must match the ones used for the weights and the
#' estimate of the same test; [npoly_run()] passes a single `dist_level` to
#' all three.
#'
#' @param bank An `npoly_bank`, typically from [npoly_bank()]. `frame = "ed"`
#'   reads only `bank$irp`, `bank$stack_c`, `bank$rows_of` and `bank$patterns`,
#'   which every bank has. `frame = "ged"` also needs `bank$esc` and
#'   `bank$stack_w`, so an uncalibrated bank raises an error instead of
#'   falling back to `"ed"`. Anything that is not an `npoly_bank` raises an
#'   error.
#' @param responses Numeric vector of length `L`, one observed score per
#'   administered item, in the order of `administered`, each in `0..m_j`.
#'   Values are coerced with `as.integer()`, so `1.7` becomes `1` without a
#'   warning. `NA` is not rejected explicitly; it propagates into the range
#'   test and surfaces as base R's "missing value where TRUE/FALSE needed".
#' @param administered Integer vector of length `L` giving the answered item
#'   indices in administration order, each in `1..J`; must have the same length
#'   as `responses`. Indices may repeat, and a repeated item then contributes
#'   twice. Items that are not listed are ignored, which is why the distance
#'   changes as the test proceeds.
#' @param frame Character scalar, one of `"ed"` (default) or `"ged"`; only the
#'   first letter is needed. `"ed"` compares with `eta^(c)`: ideal scores
#'   `bank$irp` at the score level, ideal category responses `bank$stack_c` at
#'   the category level. `"ged"` compares with `eta^(w)`: expected scores
#'   `bank$esc` at the score level, `bank$stack_w` at the category level, and
#'   raises an error naming [npoly_calibrate()] when the bank is not
#'   calibrated.
#' @param level Character scalar, one of `"score"` (default) or `"category"`;
#'   only the first letter is needed. `"score"` sums absolute differences on
#'   the score scale, `"category"` sums absolute differences over the expanded
#'   (item, step) grid of [npoly_y()]. The four combinations are given in the
#'   Details section.
#'
#' @return A numeric vector of length \eqn{2^K}, one entry per row of
#'   `bank$patterns`. Smaller means closer; entries are non-negative sums of
#'   absolute differences, not normalized, and carry no probability meaning.
#'   With `administered = integer(0)` every entry is `0`, the legal "no data"
#'   state. [npoly_post()] normalizes the vector into weights and
#'   [npoly_estimate()] takes its smallest entry at the score level.
#'
#' @details
#' Write \eqn{A} for the administered set, \eqn{X_{ij}} for the observed score
#' of item \eqn{j}, \eqn{m_j} for that item's maximum score, and
#' \eqn{q_j(\alpha_c)} for the score the bank expects from pattern
#' \eqn{\alpha_c}: the ideal score
#' \eqn{irp_j(\alpha_c) = \sum_h \eta^{(c)}_{jh}(\alpha_c)} under `"ed"`, the
#' expected score \eqn{esc_j(\alpha_c) = \sum_h \eta^{(w)}_{jh}(\alpha_c)}
#' under `"ged"`. The score level is
#' \deqn{d_c = \sum_{j \in A} | X_{ij} - q_j(\alpha_c) |,}
#' an \eqn{L_1} sum of score differences; this is the distance of Eq. (3) of
#' Li et al. (2023) behind MD-NDI. The category level expands both sides with
#' \eqn{y_{ijh} = 1\{X_{ij} \ge h\}} and sums over items and steps,
#' \deqn{d_c = \sum_{j \in A} \sum_{h=1}^{m_j}
#'   | y_{ijh} - \eta_{jh}(\alpha_c) |,}
#' with \eqn{\eta} chosen by `frame` in the same way.
#'
#' \strong{`"ed"` versus `"ged"`.} `"ed"` needs no calibration: \eqn{\eta^{(c)}}
#' is 0/1, so `irp` is an integer in \eqn{0..m_j} and the distance counts score
#' units. `"ged"` needs \eqn{\eta^{(w)}} from [npoly_calibrate()]; the expected
#' score is continuous, so the distance is no longer an integer and is only
#' defined on a calibrated bank. The two frames are the polytomous
#' counterparts of `HD_NDI` / `GHD_NDI` in the dichotomous module.
#'
#' \strong{`"score"` versus `"category"`.} Under `"ed"` the two levels return
#' exactly the same numbers: \eqn{y_{ijh}} and \eqn{\eta^{(c)}_{jh}} are both
#' non-increasing 0/1 step functions of \eqn{h}, so they differ on exactly
#' \eqn{|X_{ij} - irp_j|} steps and the double sum collapses to the single sum.
#' Under `"ged"` the levels are different quantities. They still coincide when
#' every answered step measures a single attribute (then
#' \eqn{\eta^{(w)} = \eta^{(c)}}); once a multi-attribute step is answered, the
#' continuous \eqn{\eta^{(w)}} makes the double sum deviate from the score
#' difference. Consequently MD-NDI selection is invariant to `level` while
#' GMD-NDI selection is not.
#'
#' \strong{Ties and the empty test.} No administered item means every pattern is
#' equally far from "no data", so the vector is all zeros. That is a legal
#' initial state: the weights that follow are uniform and [npoly_run()] picks
#' the first item at random. Tied distances are passed on unchanged, and it is
#' [npoly_estimate()] that decides how to break them.
#'
#' \strong{Cost.} Score level: \eqn{O(L \cdot 2^K)} after a vectorised
#' difference, about 0.1 ms for \eqn{L = 20} and \eqn{K = 5}. Category level:
#' \eqn{O(\sum_{j \in A} m_j \cdot 2^K)}, roughly three times as much for
#' four-category items. Both are far below the item-selection loop that calls
#' them.
#'
#' @references
#' Li, J., Zheng, H., Kang, C., & Zeng, L. (2023). An efficient non-parametric
#' item selection method for polytomous scoring CD-CAT. \emph{CE-JEME}, 4(4),
#' Article 5. \doi{10.59863/INDP7038}
#'
#' @seealso [npoly_weights()] and [npoly_post()] to normalize the result;
#'   [npoly_estimate()] for the argmin; [npoly_ed()] and [npoly_index()] for
#'   the item-selection indices built on the same weights; [npoly_y()] for the
#'   category-level expansion.
#' @family npoly classification
#'
#' @examples
#' Qc <- rbind(c(1, 1, 1, 0), c(1, 2, 0, 1),
#'             c(2, 1, 0, 1), c(2, 2, 1, 1))
#' bank <- npoly_bank(Qc)
#'
#' ## ---- 1) minimal: two full scores, four patterns
#' d <- npoly_distance(bank, responses = c(2, 2), administered = 1:2)
#' d                                  # 4 3 3 0
#' which.min(d)                       # row 4 of bank$patterns is (1, 1)
#' bank$patterns[which.min(d), ]
#'
#' ## ---- 2) a tied minimum: A1 and A2 explain the two scores equally well
#' d2 <- npoly_distance(bank, c(1, 1), 1:2)
#' d2                                 # 2 1 1 2
#' sum(abs(c(1, 1) - bank$irp[, 2]))  # equals min(d2)
#'
#' ## ---- 3) at "ed" the levels agree; with no data every distance is 0
#' all.equal(npoly_distance(bank, c(1, 0), 1:2, level = "score"),
#'           npoly_distance(bank, c(1, 0), 1:2, level = "category"))   # TRUE
#' npoly_distance(bank, integer(0), integer(0))                       # zeros
#'
#' ## ---- 4) errors: "ged" without calibration, and a score out of range
#' tryCatch(npoly_distance(bank, c(2, 2), 1:2, frame = "ged"),
#'          error = function(e) conditionMessage(e))
#' tryCatch(npoly_distance(bank, 3, 1), error = function(e) conditionMessage(e))
#'
#' \donttest{
#' ## ---- 5) "ged" on a calibrated bank: continuous expected scores
#' dat   <- npoly_gen_data(Qc, N = 300, model = "DINA",
#'                         gs.parm = c(0.15, 0.15), seed = 1)
#' bankc <- npoly_calibrate(dat$dat, Qc)
#' round(npoly_distance(bankc, c(2, 2), 1:2, frame = "ged"), 3)
#' }
#' @export
npoly_distance <- function(bank, responses, administered,
                           frame = c("ed", "ged"),
                           level = c("score", "category")) {
  frame <- match.arg(frame)
  level <- match.arg(level)
  if (!inherits(bank, "npoly_bank")) {
    .cdcat_abort("`bank` must be an npoly_bank.")
  }
  administered <- as.integer(administered)
  responses    <- as.integer(responses)
  .npoly_check_resp(bank, administered, responses)

  if (length(administered) == 0L) {
    return(rep(0, nrow(bank$patterns)))
  }

  ## ---- Category level: compare category responses per (item, category) ----
  if (identical(level, "category")) {
    stack <- if (identical(frame, "ed")) bank$stack_c else {
      if (is.null(bank$stack_w)) {
        .cdcat_abort("`frame = \"ged\"` requires a calibrated `eta_w`; run `npoly_calibrate()` first.")
      }
      bank$stack_w
    }
    idx <- unlist(bank$rows_of[administered])
    y   <- npoly_y(responses, administered, bank$max_score)$y
    return(colSums(abs(stack[idx, , drop = FALSE] - y)))
  }

  ## ---- Score level (default) ----
  score <- if (identical(frame, "ed")) {
    bank$irp[administered, , drop = FALSE]
  } else {
    if (is.null(bank$esc)) {
      .cdcat_abort("`frame = \"ged\"` requires a calibrated `eta_w`; run `npoly_calibrate()` first.")
    }
    bank$esc[administered, , drop = FALSE]
  }
  ## absolute differences on the score scale, summed over items
  obs <- matrix(as.numeric(responses), nrow(score), ncol(score))
  colSums(abs(score - obs))
}


#' Convert pattern distances into normalized weights
#'
#' Turns a distance vector into non-negative weights that sum to 1, using a
#' numerically stable softmax of the negative distance: the minimum is
#' subtracted before exponentiating, so the closest pattern always gets a
#' manageable exponent even when the distances themselves are huge. In the
#' npoly framework these weights are the stand-in for a posterior, which a
#' nonparametric model does not have: they say how plausible each attribute
#' pattern is given the responses, and they are what MD-NDI / GMD-NDI weight
#' the patterns with and what the dynamic termination rules threshold.
#'
#' The function only normalizes; it does not compute distances. Take them from
#' [npoly_distance()], or use [npoly_post()], which chains the two steps with
#' matching `frame` and `level` arguments.
#'
#' @param d Numeric vector of length \eqn{2^K}, one distance per attribute
#'   pattern, most naturally the output of [npoly_distance()]. Entries must be
#'   finite and free of `NA`; `Inf` raises an error rather than producing
#'   weights of 0 and 1. Negative values are not rejected -- the softmax is
#'   shift invariant, so a constant offset changes nothing -- but a negative
#'   distance has no meaning here and would be a bug in the caller. A vector of
#'   length 1 is allowed and returns `1`.
#'
#' @return A numeric vector of the same length as `d`, unnamed. Entries are
#'   non-negative and sum to 1; smaller distance means larger weight, and equal
#'   distances get exactly equal weights. With `d` from [npoly_distance()] the
#'   order is the row order of `bank$patterns`. An entry can be exactly `0`
#'   when its distance exceeds the minimum by more than about 745 in double
#'   precision.
#'
#' @details
#' With \eqn{d_c} the distance of pattern \eqn{\alpha_c}, the weight is
#' \deqn{w_c = \frac{\exp(-d_c)}{\sum_{c'=1}^{2^K} \exp(-d_{c'})}
#'               = \frac{\exp(-(d_c - d_{\min}))}
#'                      {\sum_{c'} \exp(-(d_{c'} - d_{\min}))},}
#' where the right-hand form is the one implemented. Subtracting
#' \eqn{d_{\min}} leaves the ratio unchanged and makes every exponent
#' non-positive, so no term overflows and the closest weight is 1 before
#' normalization. This matters whenever the distances are large: for
#' \eqn{d = (10^6, 10^6 + 1)} the naive form evaluates
#' \eqn{\exp(-10^6) / \exp(-10^6)}, which underflows to `0/0`, while the stable
#' form returns about 0.731 and 0.269.
#'
#' \strong{What these weights are not.} They are not posterior probabilities:
#' there is no likelihood, no prior, and the temperature is fixed at 1. Three
#' consequences matter in practice.
#' \itemize{
#'   \item With no items answered all distances are 0, so the weights are
#'     uniform at \eqn{1/2^K}. Every CAT therefore starts from a flat weight
#'     vector, and a dynamic rule that thresholds the largest weight cannot
#'     fire before the first item.
#'   \item Adding an answered item adds a term to every distance, so the spread
#'     of the weights grows with test length. There is no temperature to
#'     compensate; the thresholds `t1`, `t2` and `min_weight` of
#'     [npoly_stop_mdrm()], [npoly_stop_drdsm()] and [npoly_stop_ndbi()] are
#'     calibrated for exactly this scaling.
#'   \item Ties survive the transformation: patterns at the same distance get
#'     the same weight, so the weights cannot break a tie that the distance
#'     left open.
#' }
#'
#' \strong{Where the weights go.} [npoly_post()] is this function composed with
#' [npoly_distance()]. The result supplies the pattern weights of the MD-NDI /
#' GMD-NDI index ([npoly_index()]), the first and second largest weights used
#' by the `mdrm` / `drdsm` rules and the NDBI used by the `ndbi` rule
#' ([npoly_shares()]), and the classification weights of the calibration
#' iteration in [npoly_calibrate()].
#'
#' \strong{Errors.} A non-numeric or empty `d` raises "`d` must be a
#' non-empty numeric vector."; an `NA` raises "`d` must not contain NA."; a
#' non-finite entry raises "`d` must be finite."
#'
#' @references
#' Li, J., Zheng, H., Kang, C., & Zeng, L. (2023). An efficient non-parametric
#' item selection method for polytomous scoring CD-CAT. \emph{CE-JEME}, 4(4),
#' Article 5. \doi{10.59863/INDP7038}
#'
#' @seealso [npoly_post()] for distance plus weights in one call;
#'   [npoly_distance()] for the input; [npoly_shares()] and [npoly_index()] for
#'   the consumers.
#' @family npoly classification
#'
#' @examples
#' ## ---- 1) minimal: the closest pattern gets the largest weight
#' w <- npoly_weights(c(0, 1, 2, 3))
#' w                        # 0.644 0.237 0.087 0.032
#' sum(w)                   # 1
#'
#' ## ---- 2) ties give equal weights, and a single pattern gets all of it
#' npoly_weights(c(0, 0, 5))     # the first two tie, the third is far away
#' npoly_weights(c(2, 2, 2, 2))  # uniform
#' npoly_weights(7)              # 1
#'
#' ## ---- 3) edge cases: huge distances are handled, bad input is rejected
#' npoly_weights(c(1e6, 1e6 + 1))    # 0.731 0.269, no overflow
#' tryCatch(npoly_weights(c(NA, 1)), error = function(e) conditionMessage(e))
#' tryCatch(npoly_weights(c(0, Inf)), error = function(e) conditionMessage(e))
#' @export
npoly_weights <- function(d) {
  if (!is.numeric(d) || !length(d)) {
    .cdcat_abort("`d` must be a non-empty numeric vector.")
  }
  if (anyNA(d)) .cdcat_abort("`d` must not contain NA.")
  if (any(!is.finite(d))) {
    .cdcat_abort("`d` must be finite.")
  }
  u <- exp(min(d) - d)
  u / sum(u)
}


#' Estimate the attribute pattern from the observed responses
#'
#' Returns the attribute pattern whose ideal response is closest to what was
#' observed, which is the nonparametric point estimate reported after every
#' item of a CAT. At the score level it is the argmin of [npoly_distance()]; at
#' the category level it applies the Euclidean rule of seq-GNPED Eq. (15) to
#' the cumulative category responses of [npoly_y()]. With `frame = "ed"` no
#' calibration is needed, so an estimate is available from the first item on;
#' `frame = "ged"` uses the calibrated weighted ideal response and therefore
#' requires [npoly_calibrate()].
#'
#' Ties are the rule rather than the exception while a test is still short, and
#' they are a modeling decision, not a detail: several patterns can be exactly
#' equally close, and the pattern table runs from all-zero to all-one, so
#' always taking the first member of the tied set biases the estimate downward
#' -- at L = 2 the mean number of mastered attributes was 1.03 where the true
#' value was 1.81. The default `ties = "random"` breaks ties uniformly at
#' random, and `npoly_run(seed = )` keeps the resulting CAT reproducible.
#'
#' @param bank An `npoly_bank`, typically from [npoly_bank()]. `frame = "ed"`
#'   only needs the ideal scores and ideal category responses, which every bank
#'   has; `frame = "ged"` needs `bank$esc` / `bank$stack_w` and raises an error
#'   on an uncalibrated bank. Anything that is not an `npoly_bank` raises an
#'   error.
#' @param responses Numeric vector of length `L`, one observed score per
#'   administered item, in the order of `administered`, each in `0..m_j`.
#'   Coerced with `as.integer()`, so `1.7` becomes `1` silently. `NA` is not
#'   rejected explicitly and surfaces as base R's "missing value where
#'   TRUE/FALSE needed".
#' @param administered Integer vector of length `L` giving the answered item
#'   indices in administration order, each in `1..J`, same length as
#'   `responses`. Repeats are allowed and counted twice. With length 0 the
#'   all-zero pattern is returned; see the return value.
#' @param frame Character scalar, `"ed"` (default) or `"ged"`; only the first
#'   letter is needed. `"ed"` uses `eta^(c)` and needs no calibration; `"ged"`
#'   uses `eta^(w)`, which requires [npoly_calibrate()], and raises an error on
#'   an uncalibrated bank rather than falling back.
#' @param ties Character scalar, how to break a tie between patterns at the
#'   minimum distance. `"random"` (default) picks one of the tied rows
#'   uniformly at random with R's RNG, `"first"` takes the first tied row of
#'   `bank$patterns` (the side with fewer mastered attributes) and `"last"` the
#'   last (the side with more). Only the first letter is needed; the value is
#'   passed to [max.col()] and an unknown one is rejected by `match.arg()`.
#' @param level Character scalar, `"score"` (default) or `"category"`; only the
#'   first letter is needed. `"score"` minimizes the score-level distance of
#'   [npoly_distance()] with the same `frame`; `"category"` minimizes the
#'   squared distance between [npoly_y()] and the ideal category responses, the
#'   Euclidean rule of Eq. (15). Under `"ed"` the two give the same pattern;
#'   under `"ged"` they need not.
#'
#' @return An integer vector of length `K` with entries 0/1: the estimated
#'   attribute pattern, unnamed, in attribute order. It is always a row of
#'   `bank$patterns`, so it can be located with [cdcat_pattern_id()]. With
#'   `administered = integer(0)` there is nothing to classify and the all-zero
#'   pattern is returned as a fixed convention -- the only case in which the
#'   answer does not depend on the responses.
#'
#' @details
#' \strong{Score level (default).} The estimate is
#' \deqn{\hat{\alpha} = \arg\min_{c} \sum_{j \in A}
#'   | X_{ij} - q_j(\alpha_c) |,}
#' the same quantity as [npoly_distance()] with the same `frame`, where
#' \eqn{q_j} is `bank$irp[j, ]` under `"ed"` and `bank$esc[j, ]` under `"ged"`.
#' With no tie it equals
#' `bank$patterns[which.min(npoly_distance(bank, responses, administered)), ]`.
#'
#' \strong{Category level (Eq. 15).} Both sides are expanded to the (item, step)
#' grid and compared with a Euclidean norm,
#' \deqn{\hat{\alpha} = \arg\min_{c} \sum_{j \in A} \sum_{h=1}^{m_j}
#'   ( y_{ijh} - \eta_{jh}(\alpha_c) )^2,}
#' with \eqn{y_{ijh} = 1\{X_{ij} \ge h\}} and \eqn{\eta} either
#' \eqn{\eta^{(c)}} or \eqn{\eta^{(w)}}. The square root of Eq. (15) is omitted
#' because it does not change the argmin. Under `"ed"` every residual is in
#' \eqn{\{-1, 0, 1\}}, so the squared sum equals the absolute sum behind
#' [npoly_distance()] and the two levels select the same pattern; under `"ged"`
#' the residuals are continuous and the two levels are different criteria.
#'
#' \strong{How ties are broken.} The tied set is the set of pattern rows that
#' attain the minimum. Three facts make its handling a decision rather than a
#' detail:
#' \itemize{
#'   \item ties are common while the test is short, because few items can
#'     separate \eqn{2^K} patterns (about 37% of examinees at L = 10 and about
#'     10% at L = 20 in the simulations behind this package);
#'   \item `bank$patterns` is ordered from all-zero to all-one, so `"first"`
#'     systematically returns the pattern with fewer mastered attributes and
#'     `"last"` the one with more;
#'   \item `"random"` is unbiased across examinees but adds Monte Carlo
#'     variance to the accuracy indices.
#' }
#' `"random"` is the default for that reason. It consumes random numbers, so
#' call `set.seed()` first when you need a reproducible answer outside
#' [npoly_run()], which already sets the seed it is given.
#'
#' \strong{Validation and cost.} The input checks of [npoly_distance()] apply:
#' bank class, equal lengths, item indices in `1..J`, scores in `0..m_j`, and a
#' calibrated bank for `"ged"`. A score outside the range raises, for example,
#' "Response to item 1 (response 3) is outside 0..2."; an unknown `ties` value
#' is rejected by `match.arg()`. A call costs one distance plus an
#' \eqn{O(2^K)} scan for the minimum -- about 0.3 ms at \eqn{K = 5} with 20
#' answered items, so the estimate is never the bottleneck of a CAT.
#'
#' @references
#' Li, J., Zheng, H., Kang, C., & Zeng, L. (2023). An efficient non-parametric
#' item selection method for polytomous scoring CD-CAT. \emph{CE-JEME}, 4(4),
#' Article 5. \doi{10.59863/INDP7038}
#'
#' @seealso [npoly_distance()] for the distance being minimized;
#'   [npoly_post()] for the weights over patterns; [npoly_run()] for the CAT
#'   loop that calls this after every item; [cdcat_pattern_id()] to locate the
#'   returned pattern.
#' @family npoly classification
#'
#' @examples
#' Qc <- rbind(c(1, 1, 1, 0), c(1, 2, 0, 1),
#'             c(2, 1, 0, 1), c(2, 2, 1, 1))
#' bank <- npoly_bank(Qc)
#'
#' ## ---- 1) minimal: full scores on both items -> everything mastered
#' npoly_estimate(bank, responses = c(2, 2), administered = 1:2)   # 1 1
#' ## the level does not change that under "ed"
#' npoly_estimate(bank, c(2, 2), 1:2, level = "category")          # 1 1
#' ## one step of item 1 only -> A1 mastered, A2 not
#' npoly_estimate(bank, c(1, 0), 1:2)                              # 1 0
#' ## a full score on item 2 only -> A2 mastered, A1 not
#' npoly_estimate(bank, c(0, 2), 1:2)                              # 0 1
#'
#' ## ---- 2) ties: two items that measure A1 only, so A2 is unidentified
#' Qc2 <- rbind(c(1, 1, 1, 0), c(2, 1, 1, 0))
#' b2  <- npoly_bank(Qc2)
#' npoly_distance(b2, c(1, 1), 1:2)                   # 2 0 2 0: rows 2, 4 tie
#' npoly_estimate(b2, c(1, 1), 1:2, ties = "first")   # 1 0
#' npoly_estimate(b2, c(1, 1), 1:2, ties = "last")    # 1 1
#' set.seed(1)
#' npoly_estimate(b2, c(1, 1), 1:2)                   # random: 1 1 here
#'
#' ## ---- 3) edge cases: nothing answered, and a score above the maximum
#' npoly_estimate(bank, integer(0), integer(0))       # 0 0
#' tryCatch(npoly_estimate(bank, 3, 1), error = function(e) conditionMessage(e))
#'
#' \donttest{
#' ## ---- 4) "ged": classify against the calibrated weighted ideal response
#' dat   <- npoly_gen_data(Qc, N = 300, model = "DINA",
#'                         gs.parm = c(0.15, 0.15), seed = 1)
#' bankc <- npoly_calibrate(dat$dat, Qc)
#' npoly_estimate(bankc, c(2, 2), 1:2, frame = "ged")              # 1 1
#' npoly_estimate(bankc, c(2, 2), 1:2, frame = "ged",
#'                level = "category")                              # 1 1
#' }
#' @export
npoly_estimate <- function(bank, responses, administered,
                           frame = c("ed", "ged"),
                           ties = c("random", "first", "last"),
                           level = c("score", "category")) {
  frame <- match.arg(frame)
  ties  <- match.arg(ties)
  level <- match.arg(level)
  if (!inherits(bank, "npoly_bank")) {
    .cdcat_abort("`bank` must be an npoly_bank.")
  }
  administered <- as.integer(administered)
  responses    <- as.integer(responses)
  .npoly_check_resp(bank, administered, responses)

  L <- nrow(bank$patterns)
  if (length(administered) == 0L) {
    ## no responses: classification is impossible, return all 0 with clear semantics
    return(rep(0L, bank$K))
  }

  ## ---- Score level: the same distance as npoly_distance(level = "score") ----
  if (identical(level, "score")) {
    d <- npoly_distance(bank, responses, administered,
                        frame = frame, level = "score")
    a <- max.col(matrix(-d, nrow = 1L), ties.method = ties)
    return(as.integer(bank$patterns[a, ]))
  }

  ## ---- Category level: Euclidean distance of Eq. (15) ----
  stack <- if (identical(frame, "ed")) bank$stack_c else {
    if (is.null(bank$stack_w)) {
      .cdcat_abort("`frame = \"ged\"` requires a calibrated `eta_w`.")
    }
    bank$stack_w
  }
  ## y row order matches idx exactly: both follow the order of administered, expanding h within an item
  y  <- npoly_y(responses, administered, bank$max_score)
  idx <- unlist(bank$rows_of[administered])
  d2 <- colSums((stack[idx, , drop = FALSE] - y$y)^2)
  a  <- max.col(matrix(-d2, nrow = 1L), ties.method = ties)
  as.integer(bank$patterns[a, ])
}


#' Compute normalized pattern weights from the responses
#'
#' Chains the two steps the rest of the module keeps using: distance every
#' attribute pattern with [npoly_distance()], then normalize the distances into
#' weights with [npoly_weights()]. The result behaves like a posterior over the
#' \eqn{2^K} patterns even though a nonparametric model has none: patterns that
#' reproduce the observed responses better get larger weights. The `frame` and
#' `level` arguments are passed straight through, so the weights can be built
#' from the conjunctive ideal response (`frame = "ed"`, no calibration) or from
#' the calibrated weighted one (`frame = "ged"`, requires
#' [npoly_calibrate()]).
#'
#' This is the wrapper to call when you need the weights themselves -- for the
#' MD-NDI / GMD-NDI index, for the NDBI and the dynamic termination rules, or
#' simply to inspect which patterns are plausible. Call [npoly_distance()]
#' alone when you need the unnormalized distances.
#'
#' @param bank An `npoly_bank`, typically from [npoly_bank()]. `frame = "ed"`
#'   needs no calibration; `frame = "ged"` needs `bank$esc` / `bank$stack_w`
#'   and raises an error on an uncalibrated bank. Anything that is not an
#'   `npoly_bank` raises an error.
#' @param responses Numeric vector of length `L`, one observed score per
#'   administered item, in the order of `administered`, each in `0..m_j`;
#'   coerced with `as.integer()`. `NA` is not rejected explicitly and surfaces
#'   as base R's "missing value where TRUE/FALSE needed".
#' @param administered Integer vector of length `L` giving the answered item
#'   indices in administration order, each in `1..J`, same length as
#'   `responses`; repeats are counted twice. With length 0 the weights are
#'   uniform.
#' @param frame Character scalar, `"ed"` (default) or `"ged"`; only the first
#'   letter is needed. `"ed"` uses `eta^(c)` and needs no calibration; `"ged"`
#'   uses `eta^(w)` and requires [npoly_calibrate()].
#' @param level Character scalar, `"score"` (default) or `"category"`; only the
#'   first letter is needed. Passed to [npoly_distance()]; see there for the
#'   formulas and for why the level must match the one used for the estimate.
#'
#' @return A numeric vector of length \eqn{2^K}, one weight per row of
#'   `bank$patterns`, non-negative, summing to 1 and unnamed. Smaller distance
#'   means larger weight; with no items answered the weights are uniform at
#'   \eqn{1/2^K}. Use [which.max()] with `bank$patterns` to recover the most
#'   plausible pattern, and note that tied distances give tied weights, so
#'   [which.max()] alone cannot resolve them.
#'
#' @details
#' The computation is a distance followed by a softmax. At the score level
#' \deqn{d_c = \sum_{j \in A} | X_{ij} - q_j(\alpha_c) |,}
#' at the category level
#' \deqn{d_c = \sum_{j \in A} \sum_{h=1}^{m_j}
#'   | y_{ijh} - \eta_{jh}(\alpha_c) |,}
#' and in both cases
#' \deqn{w_c = \frac{\exp(-(d_c - d_{\min}))}
#'               {\sum_{c'} \exp(-(d_{c'} - d_{\min}))}.}
#' Subtracting the minimum is a numerical device that cancels exactly; see
#' [npoly_weights()] for the algebra and for the underflow it prevents.
#'
#' \strong{No prior, no temperature.} There is deliberately no `prior` argument
#' and no temperature: a nonparametric CD-CAT has no item response function to
#' build a likelihood from, and a temperature \eqn{1/T} would silently redefine
#' every threshold of the `mdrm`, `drdsm` and `ndbi` termination rules, which
#' are calibrated for \eqn{T = 1}. To sharpen the weights, answer more items
#' rather than rescaling the distances.
#'
#' \strong{Degenerate cases.} With no administered items every distance is 0,
#' so the weights are exactly uniform and the largest is \eqn{1/2^K}; a
#' threshold above that is unreachable until an item is answered, which is why
#' the dynamic rules always carry a `max_length` guard. When the minimum
#' distance is tied the tied patterns share the weight exactly; that is the
#' case [npoly_estimate()] resolves with its `ties` argument.
#'
#' \strong{Cost.} One [npoly_distance()] call plus an \eqn{O(2^K)} softmax --
#' about the cost of the distance itself. Item selection computes it once per
#' step and reuses it for every candidate item, so it is never the bottleneck.
#'
#' @references
#' Li, J., Zheng, H., Kang, C., & Zeng, L. (2023). An efficient non-parametric
#' item selection method for polytomous scoring CD-CAT. \emph{CE-JEME}, 4(4),
#' Article 5. \doi{10.59863/INDP7038}
#'
#' @seealso [npoly_weights()] and [npoly_distance()] for the two halves;
#'   [npoly_estimate()] for the argmin pattern; [npoly_index()] and
#'   [npoly_shares()] for the consumers.
#' @family npoly classification
#'
#' @examples
#' Qc <- rbind(c(1, 1, 1, 0), c(1, 2, 0, 1),
#'             c(2, 1, 0, 1), c(2, 2, 1, 1))
#' bank <- npoly_bank(Qc)
#'
#' ## ---- 1) minimal: one item answered with score 1
#' w <- npoly_post(bank, responses = 1, administered = 1)
#' round(w, 3)                     # 0.175 0.475 0.175 0.175
#' sum(w)                          # 1
#' bank$patterns[which.max(w), ]   # (1, 0) is the most plausible pattern
#'
#' ## ---- 2) it is exactly softmax(distance), and flat before any item
#' d <- npoly_distance(bank, 1, 1)
#' all.equal(w, npoly_weights(d))  # TRUE
#' npoly_post(bank, integer(0), integer(0))   # 0.25 0.25 0.25 0.25
#'
#' ## ---- 3) "ged" needs a calibrated bank, so this is an error
#' tryCatch(npoly_post(bank, 1, 1, frame = "ged"),
#'          error = function(e) conditionMessage(e))
#'
#' \donttest{
#' ## ---- 4) weights from the calibrated weighted ideal response
#' dat   <- npoly_gen_data(Qc, N = 300, model = "DINA",
#'                         gs.parm = c(0.15, 0.15), seed = 1)
#' bankc <- npoly_calibrate(dat$dat, Qc)
#' round(npoly_post(bankc, c(2, 2), 1:2, frame = "ged"), 3)
#' }
#' @export
npoly_post <- function(bank, responses, administered,
                       frame = c("ed", "ged"),
                       level = c("score", "category")) {
  frame <- match.arg(frame)
  level <- match.arg(level)
  npoly_weights(npoly_distance(bank, responses, administered,
                               frame = frame, level = level))
}


# -----------------------------------------------------------------------------

