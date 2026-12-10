# =============================================================================
#                        Manhattan distance nonparametric difference index
# -----------------------------------------------------------------------------
# Source: Li, Zheng, Kang & Zeng (2023), CE-JEME, 4(4), Article 5.
#
#
#   v^s_j = sum_c w_c * | eta_{j,h_s}(c) - Ibar^s_j |        Ibar^s_j = sum_c w_c * eta_{j,h_s}(c)
#
#
# The three scenarios correspond to three **category indices** h_s:
#   full score  h = m_j
#   any score   h = 1        (coincides with the full score when m_j = 1 and is dropped)
#
# =============================================================================


#' List the nonparametric item selection methods
#'
#' Returns the registry of selection methods accepted by [npoly_index()] and
#' [npoly_run()], one row per method, with the reference frame each method
#' scores items with and whether it needs a calibrated bank. The table is the
#' single source of truth: `npoly_index()` looks the frame up here and builds
#' its "unknown method" error message from the `method` column, so the order
#' and the spelling of the rows are user-visible. Works in the nonparametric
#' CD-CAT framework, needs no data and has no side effects.
#'
#' @return A data frame with three rows, one per method in this fixed order,
#'   and four columns:
#'   \describe{
#'     \item{`method`}{character, the name accepted by `npoly_index()` and
#'       `npoly_run()`: `"MD_NDI"`, `"GMD_NDI"` or `"RANDOM"`.}
#'     \item{`frame`}{character, the reference ideal response the method scores
#'       with: `"ed"` uses `eta^(c)`, `"ged"` uses `eta^(w)`. `NA` for
#'       `"RANDOM"`, which reads no reference at all.}
#'     \item{`needs_calibration`}{logical, `TRUE` only for `"GMD_NDI"`; it
#'       flags the methods that require `bank$eta_w` from
#'       [npoly_calibrate()].}
#'     \item{`reference`}{character, a short provenance label such as
#'       `"Li et al. (2023) eq.10"`; a mnemonic, not a full citation.}
#'   }
#'   `stringsAsFactors` is `FALSE` and the rows are unnamed.
#'
#' @details
#' The three methods differ only in which ideal response enters the
#' nonparametric difference index of Li et al. (2023, Eq. 10):
#' \itemize{
#'   \item `"MD_NDI"` scores items with the conjunctive ideal category
#'     response `eta^(c)`, which is 0/1. It needs nothing beyond the Q-matrix
#'     and is the default.
#'   \item `"GMD_NDI"` scores items with the calibrated weighted ideal
#'     category response `eta^(w)`, whose entries are continuous in `[0, 1]`.
#'     It is the generalized variant and is only defined once
#'     [npoly_calibrate()] has filled in `bank$eta_w`.
#'   \item `"RANDOM"` gives every eligible item the same score 0, so the
#'     caller draws one uniformly. It is the baseline against which the two
#'     selection rules are compared, not a selection rule of its own.
#' }
#'
#' `needs_calibration` is descriptive only: this function never inspects a
#' bank. The check lives in [npoly_index()], which raises an error when
#' `"GMD_NDI"` is requested on a bank with `eta_w = NULL` instead of silently
#' falling back to `"MD_NDI"`.
#'
#' The table is static and the package caches one copy internally, so calling
#' this function is cheap (about 0.4 ms) and modifying the returned data frame
#' cannot corrupt the cache.
#'
#' @references
#' Li, J., Zheng, H., Kang, C., & Zeng, L. (2023). An efficient non-parametric
#' item selection method for polytomous scoring CD-CAT. \emph{CE-JEME}, 4(4),
#' Article 5. \doi{10.59863/INDP7038}
#'
#' @seealso [npoly_index()] and [npoly_run()], which consume this table;
#'   [npoly_scenarios()] for the three scoring scenarios inside the index;
#'   [npoly_calibrate()] to make `"GMD_NDI"` available.
#' @family npoly selection
#'
#' @examples
#' ## ---- 1) the registry itself
#' tab <- npoly_methods()
#' tab                              # 3 rows x 4 columns, fixed order
#' tab$method                       # "MD_NDI" "GMD_NDI" "RANDOM"
#' tab$needs_calibration            # FALSE TRUE FALSE
#'
#' ## RANDOM has no reference frame, hence the NA
#' tab$frame
#' is.na(tab$frame[tab$method == "RANDOM"])      # TRUE
#'
#' ## ---- 2) what an uncalibrated bank can still do
#' tab$method[!tab$needs_calibration]            # "MD_NDI" "RANDOM"
#'
#' ## ---- 3) the table also drives the error message of npoly_index()
#' Qc <- rbind(c(1, 1, 1, 0), c(1, 2, 0, 1),
#'             c(2, 1, 0, 1), c(2, 2, 1, 1))
#' bank <- npoly_bank(Qc)
#' tryCatch(npoly_index(bank, "NDI", responses = 1L, administered = 1L),
#'          error = function(e) conditionMessage(e))
#' ## ... and GMD_NDI is refused while the bank is uncalibrated
#' tryCatch(npoly_index(bank, "GMD_NDI", responses = 1L, administered = 1L),
#'          error = function(e) conditionMessage(e))
#' @export
npoly_methods <- function() {
  data.frame(
    method  = c("MD_NDI", "GMD_NDI", "RANDOM"),
    frame   = c("ed", "ged", NA),
    needs_calibration = c(FALSE, TRUE, FALSE),
    reference = c("Li et al. (2023) eq.10",
                  "Li et al. (2023) eq.10, generalized",
                  "baseline"),
    stringsAsFactors = FALSE
  )
}


# npoly_methods() builds a new data.frame every time (about 0.4 ms) and selection queries it at every step;
# the registry is static, so cache one copy.
.npoly_registry <- local({
  tbl <- NULL
  function() {
    if (is.null(tbl)) tbl <<- npoly_methods()
    tbl
  }
})


#' Category indices of the three scoring scenarios
#'
#' Maps an item's maximum score \eqn{m_j} to the three category indices
#' \eqn{h_s} that the nonparametric difference index of Li et al. (2023,
#' Eq. 10) contrasts: the full-score, any-score and half-score scenarios.
#' Always returns three values, even when they coincide, so for small
#' \eqn{m_j} the result contains duplicates; callers must de-duplicate before
#' summing, otherwise a binary item is counted up to three times. Works in the
#' nonparametric CD-CAT framework; it is a pure index helper with no data
#' requirement.
#'
#' @param m Maximum score of one item, \eqn{m_j}, i.e. its number of steps
#'   (`bank$max_score[j]`); the number of categories is `m + 1`. A single
#'   positive integer with `m >= 1`. A numeric value is coerced with
#'   [as.integer()], so `2.9` is truncated to `2` without a warning. `NA`, a
#'   length other than one, or a value below 1 raises an error.
#'
#' @return An integer vector of length 3, unnamed, in the fixed order
#'   full / any / half:
#'   \describe{
#'     \item{`[1]`}{full score, `h = m`: the top category of the item.}
#'     \item{`[2]`}{any score, always `h = 1`: the first step.}
#'     \item{`[3]`}{half score, `h = ceiling(m / 2)`: the middle step.}
#'   }
#'   For `m = 1` all three entries are 1, for `m = 2` the last two are both 1,
#'   and from `m = 3` on the three are distinct.
#'
#' @details
#' Writing \eqn{IRP_j(c)} for the ideal score of pattern \eqn{c} on item
#' \eqn{j}, which runs from 0 to \eqn{m_j}, the scenario indicators are
#' \deqn{I^{full}_j(c) = 1\{ IRP_j(c) = m_j \}}
#' \deqn{I^{any}_j(c) = 1\{ IRP_j(c) > 0 \}}
#' \deqn{I^{half}_j(c) = 1\{ IRP_j(c) \ge m_j / 2 \}}
#' Because the ideal score counts the leading steps that are completed,
#' \eqn{1\{IRP_j(c) \ge h\} = \eta^{(c)}_{jh}(c)} for every \eqn{h = 1..m_j};
#' the three indicators are therefore the conjunctive ideal category
#' responses of steps \eqn{m_j}, 1 and \eqn{\lceil m_j/2 \rceil}, which is
#' exactly what this function returns. For odd \eqn{m_j},
#' \eqn{\lceil m_j/2 \rceil} is the first step above one half.
#'
#' The reference implementation drops the any-score scenario when
#' \eqn{m_j = 1} and the half-score scenario when \eqn{m_j \le 2}. Returning
#' `c(m, 1, ceiling(m/2))` and applying [unique()] implements the same rule:
#' one scenario for \eqn{m_j = 1}, two for \eqn{m_j = 2}, three for
#' \eqn{m_j \ge 3}. [npoly_ed()] de-duplicates explicitly; [npoly_index()]
#' reads the precomputed `bank$scen_rows`, built with the same rule.
#'
#' The function validates `m` only, has no side effects and takes
#' microseconds.
#'
#' @references
#' Li, J., Zheng, H., Kang, C., & Zeng, L. (2023). An efficient non-parametric
#' item selection method for polytomous scoring CD-CAT. \emph{CE-JEME}, 4(4),
#' Article 5. \doi{10.59863/INDP7038}
#'
#' @seealso [npoly_ed()], which sums the scenarios; [npoly_index()], which
#'   scores every item at once; [npoly_methods()] for the methods that use the
#'   index.
#' @family npoly selection
#'
#' @examples
#' ## ---- 1) the three indices, and the duplication for small m
#' npoly_scenarios(1)   # 1 1 1: one distinct scenario
#' npoly_scenarios(2)   # 2 1 1: two distinct scenarios
#' npoly_scenarios(3)   # 3 1 2: three distinct scenarios
#' npoly_scenarios(6)   # 6 1 3
#'
#' length(npoly_scenarios(1))                    # still 3
#' unique(npoly_scenarios(1))                    # 1
#' unique(npoly_scenarios(2))                    # 2 1
#'
#' ## how many terms the index keeps, by maximum score
#' vapply(1:6, function(m) length(unique(npoly_scenarios(m))), integer(1))
#' ## 1 2 3 3 3 3
#'
#' ## ---- 2) one triple per item, straight from the bank
#' Qc <- rbind(c(1, 1, 1, 0), c(1, 2, 0, 1),
#'             c(2, 1, 0, 1), c(2, 2, 1, 1),
#'             c(3, 1, 1, 1))
#' bank <- npoly_bank(Qc)
#' bank$max_score                  # 2 2 1: categories minus one
#' lapply(bank$max_score, npoly_scenarios)
#'
#' ## ---- 3) edge cases
#' npoly_scenarios(2.9)            # 2 1 1: as.integer() truncates
#' tryCatch(npoly_scenarios(0), error = function(e) conditionMessage(e))
#' tryCatch(npoly_scenarios(c(2, 3)), error = function(e) conditionMessage(e))
#' @export
npoly_scenarios <- function(m) {
  m <- as.integer(m)
  if (length(m) != 1L || is.na(m) || m < 1L) {
    .cdcat_abort("`m` must be a positive integer.")
  }
  ## Category indices of the three fixed scenarios:
  ##   full score h = m
  ##   any score  h = 1
  ##   half       h = ceiling(m/2)
  as.integer(c(m, 1L, (m + 1L) %/% 2L))
}


#' MD-NDI or GMD-NDI index of one candidate item
#'
#' Computes the nonparametric difference index of Li et al. (2023, Eq. 10) for
#' a single candidate item, given the weights of the \eqn{2^K} attribute
#' patterns implied by the responses so far. The index is the weighted mean
#' absolute deviation of the item's ideal category responses from their own
#' weighted mean, summed over the one to three scoring scenarios returned by
#' [npoly_scenarios()]; larger means the item separates the plausible patterns
#' better, so it is a more attractive next item. Works in the nonparametric
#' CD-CAT framework: `frame = "ed"` needs only the Q-matrix while
#' `frame = "ged"` needs a bank calibrated by [npoly_calibrate()].
#'
#' This is the readable one-item implementation. [npoly_index()] scores the
#' whole bank in one vectorised pass and is exactly equivalent to calling this
#' function item by item with a shared `w`, which is what [npoly_run()] does
#' at every step.
#'
#' @param bank An `npoly_bank`, typically from [npoly_bank()]. It must carry
#'   the stacked ideal category responses: `bank$stack_c` for `frame = "ed"`,
#'   `bank$stack_w` for `frame = "ged"`. Any other object raises an error.
#' @param responses Observed scores of the answered items: an integer vector
#'   of length `length(administered)`, in the same order as `administered`,
#'   entry `i` in `0..bank$max_score[administered[i]]`. Used only to build the
#'   pattern weights when `w = NULL`; when `w` is supplied the values are
#'   ignored (they are still coerced with [as.integer()]) and are not
#'   validated.
#' @param administered Item indices already answered by the examinee: an
#'   integer vector of length `length(responses)`, same order as `responses`,
#'   entries in `1..J`. Used only to build the pattern weights when
#'   `w = NULL`; when `w` is supplied it is ignored.
#' @param item The candidate item: a single integer in `1..J`. It selects the
#'   rows of `bank$stack_c` / `bank$stack_w` to score. `NA`, a vector, or an
#'   index outside `1..J` raises an error.
#' @param frame Which ideal response to score with. `"ed"` (default) uses the
#'   conjunctive ideal category response `eta^(c)`, which is 0/1 and needs no
#'   calibration; `"ged"` uses the calibrated `eta^(w)`, which is continuous
#'   in `[0, 1]`. `"ged"` on a bank with `eta_w = NULL` raises an error
#'   instead of falling back to `"ed"`.
#' @param w Optional pattern weights: a numeric vector of length \eqn{2^K},
#'   non-negative and summing to 1, in the row order of `bank$patterns` (see
#'   [cdcat_patterns()]); typically the output of [npoly_post()]. `NULL`
#'   (default) computes them from `responses` and `administered` with the same
#'   `frame` and `level`. Supply it to score many items without recomputing
#'   the weights; matching it to `frame` and `level` is then the caller's job,
#'   and its length is not checked, so a wrong length recycles silently.
#' @param level Level of the Manhattan distance that defines the weights:
#'   `"score"` (default) compares observed and ideal scores, `"category"`
#'   compares cumulative category responses; see [npoly_distance()]. It
#'   matters only when `w = NULL`, since with `w` supplied no distance is
#'   computed, and with `frame = "ed"` the two levels give identical weights
#'   because `eta^(c)` is 0/1. The difference shows up with `frame = "ged"`.
#'
#' @return A single non-negative numeric scalar, the value of the index;
#'   larger is better. Each scenario contributes at most 0.5 (exactly
#'   \eqn{2p(1-p)} in the `ed` frame, a true mean absolute deviation in the
#'   `ged` frame), so the value lies in `[0, 0.5 * n_s]`, where `n_s` is the
#'   number of distinct scenarios (1, 2 or 3). It is not on a probability
#'   scale and is only meaningful for ranking items with the same \eqn{m_j}:
#'   items with different maximum scores sum different numbers of terms.
#'
#' @details
#' Let \eqn{w_c} be the weight of pattern \eqn{c} (`w`) and
#' \eqn{\eta_{jh}(c)} the ideal category response of step \eqn{h} of item
#' \eqn{j} under the chosen frame. For every retained scenario \eqn{s}, with
#' category index \eqn{h_s},
#' \deqn{\bar{I}^s_j = \sum_{c=1}^{2^K} w_c \, \eta_{j,h_s}(c)}
#' \deqn{v^s_j = \sum_{c=1}^{2^K} w_c \,
#'   \left| \eta_{j,h_s}(c) - \bar{I}^s_j \right|}
#' \deqn{v_j = \sum_{s \in S_j} v^s_j}
#' where \eqn{S_j} is `unique(npoly_scenarios(m_j))`, so it holds one, two or
#' three scenarios; [npoly_scenarios()] explains why. This is Eq. (10) of
#' Li et al. (2023). The `ged` variant replaces \eqn{\eta^{(c)}} by
#' \eqn{\eta^{(w)}} and is the generalized index.
#'
#' In the `ed` frame the responses are 0/1, so each term has the closed form
#' \deqn{v^s_j = 2 \bar{I}^s_j (1 - \bar{I}^s_j)}
#' and the index is largest when a scenario splits the weight mass evenly, at
#' \eqn{\bar{I}^s_j = 0.5}. The `ged` frame has no such closed form because
#' \eqn{\eta^{(w)}} is continuous, which is why only the `ed` frame supports
#' the `2p(1-p)` identity used in the tests.
#'
#' When `w = NULL` the weights come from [npoly_post()], i.e. from
#' \eqn{w_c \propto \exp(-d_c)} with \eqn{d_c} the Manhattan distance on the
#' answered items. With no items answered all \eqn{2^K} patterns tie and the
#' weights are uniform, which is a legitimate starting state.
#'
#' The function validates its input and raises an error when
#' \itemize{
#'   \item `bank` is not an `npoly_bank`;
#'   \item `item` is not a single index in `1..J`;
#'   \item `frame = "ged"` is requested on a bank with `eta_w = NULL`;
#'   \item `responses` and `administered` differ in length, or a response lies
#'     outside the item's score range (only when `w = NULL`).
#' }
#'
#' @references
#' Li, J., Zheng, H., Kang, C., & Zeng, L. (2023). An efficient non-parametric
#' item selection method for polytomous scoring CD-CAT. \emph{CE-JEME}, 4(4),
#' Article 5. \doi{10.59863/INDP7038}
#'
#' @seealso [npoly_index()] to score every item at once; [npoly_post()] for
#'   the weights; [npoly_scenarios()] for the scenario indices; [npoly_bank()]
#'   for the bank these functions read.
#' @family npoly selection
#'
#' @examples
#' ## ---- 1) the worked example of Li et al. (2023)
#' Qc <- rbind(c(1, 1, 1, 0), c(1, 2, 0, 1),
#'             c(2, 1, 0, 1), c(2, 2, 1, 1))
#' bank <- npoly_bank(Qc)
#' ## item 1 was answered with 1 point; item 2 has two steps, so two scenarios
#' npoly_ed(bank, responses = 1L, administered = 1L, item = 2L)
#' ## 0.7434441
#'
#' ## ---- 2) a shared weight vector, and why m_j matters for the scale
#' w <- npoly_post(bank, responses = 1L, administered = 1L)
#' npoly_ed(bank, 1L, 1L, 2L)                 # weights rebuilt inside
#' npoly_ed(bank, 1L, 1L, 2L, w = w)          # same value, weights supplied
#'
#' Qc3 <- rbind(c(1, 1, 1, 0), c(1, 2, 0, 1),
#'              c(2, 1, 0, 1), c(2, 2, 1, 1),
#'              c(3, 1, 0, 1), c(3, 2, 1, 0), c(3, 3, 1, 1))
#' b3 <- npoly_bank(Qc3)
#' w3 <- npoly_post(b3, 1L, 1L)
#' vapply(seq_len(b3$J),
#'        function(j) npoly_ed(b3, 1L, 1L, j, w = w3), numeric(1))
#' ## 0.7434441 0.7434441 1.0320351: item 3 has three steps, three terms
#'
#' ## ---- 3) edge cases
#' ## a binary item keeps one scenario, so 0.5 is its largest possible value
#' Q1 <- rbind(c(1, 1, 1, 0), c(2, 1, 0, 1))
#' b1 <- npoly_bank(Q1)
#' npoly_ed(b1, 1L, 1L, 1L, w = rep(0.25, 4))    # 0.5
#' ## GMD_NDI needs eta_w: the error says so instead of degrading silently
#' tryCatch(npoly_ed(bank, 1L, 1L, 2L, frame = "ged"),
#'          error = function(e) conditionMessage(e))
#' tryCatch(npoly_ed(bank, 1L, 1L, item = 99L),
#'          error = function(e) conditionMessage(e))
#'
#' \donttest{
#' ## ---- 4) frame = "ged" needs a calibrated bank
#' dat <- npoly_gen_data(Qc, N = 300, model = "DINA", gs.parm = c(0.15, 0.15),
#'                       seed = 12)$dat
#' bc  <- npoly_calibrate(dat, Qc)
#' wg  <- npoly_post(bc, 1L, 1L, frame = "ged")
#' npoly_ed(bc, 1L, 1L, 2L, frame = "ged", w = wg)   # 0.7364289
#' }
#' @export
npoly_ed <- function(bank, responses, administered, item,
                     frame = c("ed", "ged"), w = NULL,
                     level = c("score", "category")) {
  frame <- match.arg(frame)
  level <- match.arg(level)
  if (!inherits(bank, "npoly_bank")) {
    .cdcat_abort("`bank` must be an npoly_bank.")
  }
  item <- as.integer(item)
  if (length(item) != 1L || is.na(item) || item < 1L || item > bank$J) {
    .cdcat_abort("`item` must be a single integer in 1..J.")
  }
  administered <- as.integer(administered)
  responses    <- as.integer(responses)

  if (is.null(w)) {
    w <- npoly_post(bank, responses, administered, frame = frame,
                     level = level)
  }
  stack <- if (identical(frame, "ed")) bank$stack_c else {
    if (is.null(bank$stack_w)) {
      .cdcat_abort("`frame = \"ged\"` requires a calibrated `eta_w`.")
    }
    bank$stack_w
  }

  m <- bank$max_score[item]
  ## npoly_scenarios() always returns three scenarios; they coincide for small m,
  ## so de-duplicate when summing, otherwise an item with m = 1 is counted 3 times
  hs <- unique(npoly_scenarios(m))
  total <- 0
  for (h in hs) {
    q <- stack[bank$rows_of[[item]][h], ]     # eta_{j,h}(c), length 2^K
    qbar <- sum(w * q)
    total <- total + sum(w * abs(q - qbar))
  }
  total
}


#' Score-scale variant of the MD-NDI index (diagnostic only)
#'
#' Computes the weighted mean absolute deviation on the score scale,
#' \eqn{\sum_c w_c |s_j(c) - \bar{s}_j|} with \eqn{s_j(c)} the ideal score
#' (`bank$irp`) or the expected score (`bank$esc`), instead of the
#' category-level index of Li et al. (2023, Eq. 10) used by [npoly_ed()]. It
#' exists to cross-check the reference code and is deliberately not exported,
#' because it is not the index of the paper.
#'
#' @param bank An `npoly_bank`.
#' @param responses Observed scores, see [npoly_ed()].
#' @param administered Answered item indices, see [npoly_ed()].
#' @param item The candidate item, a single index in `1..J`.
#' @param frame `"ed"` (reads `bank$irp`) or `"ged"` (reads `bank$esc`).
#' @param w Optional pattern weights of length \eqn{2^K}; `NULL` computes
#'   them with [npoly_post()].
#'
#' @return A single non-negative numeric scalar.
#' @seealso [npoly_ed()] for the documented index.
#' @noRd
.npoly_ed_score_scale <- function(bank, responses, administered, item,
                                 frame = c("ed", "ged"), w = NULL) {
  frame <- match.arg(frame)
  if (is.null(w)) w <- npoly_post(bank, responses, administered, frame = frame)
  s <- if (identical(frame, "ed")) bank$irp[item, ] else bank$esc[item, ]
  sbar <- sum(w * s)
  sum(w * abs(s - sbar))
}


#' Selection scores of all items in a bank
#'
#' Scores every item in the bank with the chosen item-selection method and
#' returns one value per item, so the caller can administer the maximum. This
#' is the function [npoly_run()] calls at every step: the score is the
#' nonparametric difference index of Li et al. (2023, Eq. 10) -- MD-NDI with
#' the conjunctive `eta^(c)`, GMD-NDI with the calibrated `eta^(w)` -- or a
#' constant 0 for `"RANDOM"`. Items already answered, and items excluded by
#' `allowed`, receive `-Inf`, which is how the quota mechanism restricts the
#' candidates.
#'
#' The weights of the \eqn{2^K} patterns are computed once and shared by all
#' items, and the (item, scenario) rows are precomputed in the bank, so one
#' call is a few matrix products. The result is exactly equal to calling
#' [npoly_ed()] item by item with the same weights; that equivalence is part
#' of the test suite.
#'
#' @param bank An `npoly_bank`, typically from [npoly_bank()]. It must carry
#'   `bank$stack_c` (and `bank$stack_w` for `"GMD_NDI"`); any other object
#'   raises an error.
#' @param method Item-selection method: `"MD_NDI"`, `"GMD_NDI"` or
#'   `"RANDOM"`, matched case-insensitively because the value is uppercased.
#'   A single string; anything else, or an unknown name, raises an error that
#'   lists the available methods from [npoly_methods()]. `"GMD_NDI"` on a
#'   bank with `eta_w = NULL` also raises an error.
#' @param responses Observed scores of the answered items: an integer vector
#'   of length `length(administered)`, same order as `administered`, entry `i`
#'   in `0..bank$max_score[administered[i]]`. Validated only by the scoring
#'   methods; for `"RANDOM"` the values are ignored, though they are still
#'   coerced with [as.integer()].
#' @param administered Item indices already answered: an integer vector of
#'   length `length(responses)`, entries in `1..J`. Those items are set to
#'   `-Inf` in the result and are never returned as candidates.
#' @param allowed Items that may be selected, or `NULL` (default) for all
#'   items: an integer vector of indices in `1..J`, typically the items whose
#'   quota is not yet exhausted (see [npoly_run()]). Items outside `allowed`
#'   get `-Inf`, so `integer(0)` returns all `-Inf`. The indices are not
#'   checked, so an index outside `1..J` silently grows the result instead of
#'   raising an error.
#' @param level Level of the Manhattan distance used to build the pattern
#'   weights: `"score"` (default) or `"category"`; see [npoly_distance()]. It
#'   changes only the weights, never the index formula, so it has no effect
#'   for `"RANDOM"`, and for `"MD_NDI"` the two levels coincide because
#'   `eta^(c)` is 0/1.
#'
#' @return A numeric vector of length `J`, unnamed, higher is better. Entry
#'   `j` is the index of item `j`:
#'   \describe{
#'     \item{finite, `>= 0`}{the item is a candidate; the largest finite value
#'       is the item the method would administer. A finite 0 means the item
#'       separates no patterns, so it is scored but never preferred.}
#'     \item{`-Inf`}{item `j` was already administered or is not in `allowed`;
#'       it is not a candidate at this step.}
#'     \item{`0` for every candidate}{`"RANDOM"`: all eligible items are
#'       equally attractive and the caller draws one uniformly.}
#'   }
#'   With `"MD_NDI"` and `"GMD_NDI"` the finite values equal the per-item
#'   [npoly_ed()] values at the shared weights and lie in `[0, 0.5 * n_s]`.
#'
#' @details
#' The index is the one documented in [npoly_ed()]:
#' \deqn{v_j = \sum_{s \in S_j} \sum_{c=1}^{2^K} w_c \,
#'   \left| \eta_{j,h_s}(c) - \bar{I}^s_j \right|, \qquad
#'   \bar{I}^s_j = \sum_{c=1}^{2^K} w_c \, \eta_{j,h_s}(c)}
#' where the frame is `"ed"` for `"MD_NDI"` and `"ged"` for `"GMD_NDI"`,
#' \eqn{S_j} is the de-duplicated scenario set of [npoly_scenarios()], and
#' \eqn{w_c} is [npoly_post()] on the answered items. This is Eq. (10) of
#' Li et al. (2023).
#'
#' The steps are:
#' \enumerate{
#'   \item validate `bank`, resolve `method` through [npoly_methods()], and
#'     select the stacked ideal responses of its frame;
#'   \item compute \eqn{w} once with [npoly_post()];
#'   \item read the precomputed `bank$scen_rows` / `bank$scen_item` pairs,
#'     form \eqn{\bar{I}^s_j} and \eqn{v^s_j} for all pairs at once, and sum
#'     the pairs of each item with [rowsum()];
#'   \item set the administered items to `-Inf`, then mask with `allowed`.
#' }
#'
#' For `"RANDOM"` none of that happens: the vector is filled with 0 and only
#' the masking steps run. `"RANDOM"` consumes no random numbers; the draw
#' happens in the caller, which is why a fixed seed still reproduces a run.
#'
#' The function does not break ties: it returns the scores and leaves the
#' choice among equal maxima to the caller. [npoly_run()] samples uniformly
#' among the items attaining the maximum, as the paper prescribes. If every
#' entry is `-Inf` the caller must handle it; [npoly_run()] falls back to a
#' random unanswered item, or raises an error when a quota blocks that too.
#'
#' \strong{Cost.} One call is
#' \eqn{O(2^K (\sum_j n_j + \sum_j S_j))} floating point operations, where
#' \eqn{n_j} is the number of retained scenarios of item \eqn{j}: for `J = 150`,
#' `K = 5` and two steps per item this is a few tens of thousands of
#' operations, far below the cost of classifying an examinee. Memory is one
#' `J`-vector plus the `sum(n_j) x 2^K` slice of the bank.
#'
#' The function validates its input and raises an error when
#' \itemize{
#'   \item `bank` is not an `npoly_bank`;
#'   \item `method` is not one of the methods in [npoly_methods()];
#'   \item `"GMD_NDI"` is requested on a bank with `eta_w = NULL`;
#'   \item `responses` and `administered` differ in length, or a response lies
#'     outside its item's score range (scoring methods only).
#' }
#'
#' @references
#' Li, J., Zheng, H., Kang, C., & Zeng, L. (2023). An efficient non-parametric
#' item selection method for polytomous scoring CD-CAT. \emph{CE-JEME}, 4(4),
#' Article 5. \doi{10.59863/INDP7038}
#'
#' @seealso [npoly_ed()] for the per-item index and the formula;
#'   [npoly_methods()] for the method registry; [npoly_scenarios()] for the
#'   scenario indices; [npoly_run()] and [npoly_calibrate()] for the
#'   end-to-end workflow.
#' @family npoly selection
#'
#' @examples
#' ## ---- 1) score every item, then take the maximum
#' Qc <- rbind(c(1, 1, 1, 0), c(1, 2, 0, 1),
#'             c(2, 1, 0, 1), c(2, 2, 1, 1))
#' bank <- npoly_bank(Qc)
#' s <- npoly_index(bank, "MD_NDI", responses = 1L, administered = 1L)
#' s                      # item 1 is -Inf, item 2 is 0.7434441
#' which.max(s)           # 2: the item the method would administer
#'
#' ## ---- 2) restricting the candidates (how quota control works)
#' npoly_index(bank, "MD_NDI", 1L, 1L, allowed = 2L)          # only item 2
#' npoly_index(bank, "MD_NDI", 1L, 1L, allowed = integer(0))  # nothing left
#'
#' ## ---- 3) baselines and refusals
#' round(npoly_index(bank, "RANDOM", 1L, 1L), 3)   # 0 where still eligible
#' ## the method name is case-insensitive
#' identical(npoly_index(bank, "Md_NDI", 1L, 1L),
#'           npoly_index(bank, "MD_NDI", 1L, 1L))               # TRUE
#' tryCatch(npoly_index(bank, "GMD_NDI", 1L, 1L),
#'          error = function(e) conditionMessage(e))
#' tryCatch(npoly_index(bank, "NDI", 1L, 1L),
#'          error = function(e) conditionMessage(e))
#'
#' \donttest{
#' ## ---- 4) GMD_NDI needs the calibrated bank
#' dat <- npoly_gen_data(Qc, N = 300, model = "DINA", gs.parm = c(0.15, 0.15),
#'                       seed = 12)$dat
#' bc  <- npoly_calibrate(dat, Qc)
#' npoly_index(bc, "GMD_NDI", 1L, 1L)
#' npoly_index(bc, "GMD_NDI", 1L, 1L, level = "category")
#' }
#' @export
npoly_index <- function(bank, method, responses, administered, allowed = NULL,
                        level = c("score", "category")) {
  level <- match.arg(level)
  if (!inherits(bank, "npoly_bank")) {
    .cdcat_abort("`bank` must be an npoly_bank.")
  }
  method <- toupper(method)
  tab <- .npoly_registry()
  if (!method %in% tab$method) {
    .cdcat_abort("Unknown item selection method `", method, "`; available: ",
                 paste(tab$method, collapse = ", "), ".")
  }
  administered <- as.integer(administered)
  responses    <- as.integer(responses)

  out <- rep(-Inf, bank$J)
  if (identical(method, "RANDOM")) {
    out[] <- 0
  } else {
    frame <- tab$frame[tab$method == method]
    ## posterior weights are computed once and shared by all items
    w <- npoly_post(bank, responses, administered, frame = frame,
                     level = level)
    stack <- if (identical(frame, "ed")) bank$stack_c else {
      if (is.null(bank$stack_w)) {
        .cdcat_abort("`frame = \"ged\"` requires a calibrated `eta_w`.")
      }
      bank$stack_w
    }

    ## ---- vectorized: use the (item, retained scenario) index precomputed in the bank ----
    ## equivalent to calling npoly_ed() item by item: contribution of each scenario
    ##   v = sum_c w_c * |q_c - sum_c' w_c' q_c'|
    Q    <- stack[bank$scen_rows, , drop = FALSE]
    qbar <- as.vector(Q %*% w)
    V    <- rowSums(abs(Q - qbar) * rep(w, each = nrow(Q)))
    out[] <- as.vector(rowsum(V, group = bank$scen_item, reorder = TRUE))
  }
  out[administered] <- -Inf
  if (!is.null(allowed)) {
    ## note: when `allowed` is empty, out[!integer(0)] changes nothing, so -Inf must be set explicitly
    keep <- rep(-Inf, bank$J)
    keep[allowed] <- out[allowed]
    out <- keep
  }
  unname(out)
}
