# =============================================================================
#                    test-level indices, aligned with p01
# -----------------------------------------------------------------------------
#
# Accuracy (needs truth): PMR = pattern accuracy (PCCR in the literature), AMR = attribute accuracy
# (AAMR), ACCR1..K = accuracy for each single attribute.
# Test length: mean and standard deviation.
# Exposure: max / mean exposure, items with exposure > 0.2, items never used.
# TOR: (J/L) * S_r^2 + L/J, always with the **approximation**.
# =============================================================================


#' Compute test-level indices of a nonparametric CAT run
#'
#' Collapses an [n01_run()] result into the named numeric vector that a
#' simulation study reports per condition: sample size and test length, four
#' exposure diagnostics, the test overlap rate, a usage-balance statistic and,
#' when true attributes are known, pattern and attribute accuracy. It works in
#' the dichotomous nonparametric framework and reads only `est`, `truth`,
#' `administered`, `test_length` and `bank$J`, so nothing is re-estimated, no
#' per-item record is needed and no random number is consumed. The accuracy keys
#' are the pattern and attribute match rates used to evaluate variable-length
#' nonparametric CAT in Li et al. (2022), and the exposure keys describe item
#' security. Accuracy is appended only when the result carries `truth`; without
#' it the returned vector has ten elements. Exposure is defined over the whole
#' bank, so conditions are comparable only when they share the bank and the mean
#' test length; for accuracy as a function of length use
#' [n01_precision_curve()] instead.
#'
#' @param out An `n01_result`, typically the value of [n01_run()]. Of its fields
#'   only `est` (the `N x K` integer matrix of estimated patterns),
#'   `administered` (list of length `N`, one integer vector of item indices per
#'   examinee), `test_length` (integer vector of length `N`) and `truth` (an
#'   `N x K` 0/1 matrix, or `NULL`) are read; `bank$J` supplies the number of
#'   items and `nrow(est)` the number of examinees. A result produced with
#'   `curve = FALSE` is accepted, because no per-item record is used, whereas
#'   [n01_precision_curve()] needs those records and refuses it. Any object that
#'   does not inherit from `n01_result` raises "`out` must be an `n01_run()`
#'   result.". The class is the only thing checked: a hand-built object must
#'   carry every field named above, or a lower-level error follows, and item
#'   indices outside `1..J` in `administered` are silently dropped by the
#'   tabulation rather than reported.
#' @param over Exposure-rate threshold that defines the `over_XX` count. A
#'   single number, normally in `(0, 1)`; the default `0.2` flags every item
#'   whose exposure rate exceeds 0.2, that is, every item administered to more
#'   than 20 percent of the examinees. The comparison is strict (`r_j > over`),
#'   so an item sitting exactly on the threshold is not counted. The value is
#'   used nowhere else: it only labels one element of the result, `over_02`
#'   while `over` equals 0.2 within `all.equal()` tolerance and `over_` plus the
#'   threshold in whole percent otherwise (`over = 0.5` gives `over_50`). It is
#'   not validated. The percent is formatted with a minimum width of two digits,
#'   so `over = 0.02` also gives `over_02` and collides with the default label;
#'   a vector is recycled in the comparison and only its first element names the
#'   key, with a warning; and `over = NA` gives the key `over_NA` together with
#'   an `NA` count.
#'
#' @return A plain named numeric vector, with unique names in a fixed order and
#'   no class attribute, so `print()`, `sum()` and ordinary arithmetic work as
#'   for any vector. Without `truth` it has 10 elements; with `truth` it has
#'   `12 + K`, because `PMR`, `AMR` and `ACCR1` ... `ACCRK` are appended in
#'   that order. Counts are stored as doubles, since one vector cannot mix
#'   types, so compare them with `==` rather than `identical()`. The entries
#'   are:
#'   \describe{
#'     \item{`n`}{number of examinees, `N`; a whole number.}
#'     \item{`items`}{number of items in the bank, `J`.}
#'     \item{`test_length_mean`}{mean of `out$test_length`, written `L` below.}
#'     \item{`test_length_sd`}{sample standard deviation of the test lengths
#'       (denominator `N - 1`); exactly `0` when `N = 1`, never `NA`, so the key
#'       always exists.}
#'     \item{`exposure_max`}{largest exposure rate, `max_j r_j`, in `[0, 1]`.}
#'     \item{`exposure_mean`}{mean exposure rate; equal to `L / J` up to
#'       floating-point error, because the exposure rates sum to the total
#'       number of administrations.}
#'     \item{`over_02`}{number of items whose exposure rate exceeds `over`; the
#'       name becomes `over_XX` when `over` is not 0.2.}
#'     \item{`unused_items`}{number of items never administered, that is, with
#'       `r_j = 0`.}
#'     \item{`TOR`}{test overlap rate, the approximation
#'       `(J / L) * var(r) + L / J`. It is `NA` when `J = 1`, because the
#'       sample variance of one exposure rate is undefined, and `NaN` when
#'       `L = 0`, which no [n01_run()] result has. It is not a probability and
#'       is not bounded by 1.}
#'     \item{`chi2`}{item-usage balance statistic on exposure rates, `NaN` when
#'       `L = 0`. It is descriptive, not a test statistic.}
#'     \item{`PMR`}{pattern match rate: share of examinees whose estimated
#'       pattern equals the true one. Only when `truth` was supplied.}
#'     \item{`AMR`}{attribute match rate: share of correct cells over all
#'       `N * K` cells. Only when `truth` was supplied.}
#'     \item{`ACCR1` ... `ACCRK`}{per-attribute match rates, `ACCRk` for
#'       attribute `k`. Only when `truth` was supplied; `AMR` is their mean.}
#'   }
#'
#' @details
#' \strong{Exposure.} With \eqn{A_i} the set of items administered to examinee
#' \eqn{i} and \eqn{I(\cdot)} the indicator of a true condition,
#' \deqn{r_j = \frac{1}{N} \sum_{i=1}^{N} I(j \in A_i),}
#' the share of examinees who saw item \eqn{j}, not the share of
#' administrations. Exchanging the two sums gives the identity
#' \deqn{\bar{r} = \frac{1}{J} \sum_{j=1}^{J} r_j = \frac{\bar{L}}{J},}
#' which the first example checks: with equal test lengths, perfect balance
#' would give every item exactly \eqn{L / J}, and `exposure_mean` can never
#' drift away from it however unbalanced the bank is.
#'
#' \strong{Test overlap.} Only the approximation is reported:
#' \deqn{TOR = \frac{J}{\bar{L}} S_r^2 + \frac{\bar{L}}{J},}
#' with \eqn{S_r^2} the sample variance of the `J` exposure rates (denominator
#' `J - 1`). It is a property of the bank and the design, not of a pair of
#' examinees, and it must not be replaced by `sum(r^2)`, the mean squared
#' exposure, which answers a different question. No admissibility guard is
#' applied, so a one-item bank returns `NA` rather than an error, and the first
#' example, two examinees tested on 2 of 3 items, gives 1.167, which is why the
#' value is read as a balance measure and not as a probability. The exact pairwise
#' version needs joint administration frequencies and is not implemented.
#'
#' \strong{Usage balance.} The statistic is
#' \deqn{\chi^2 = \sum_{j=1}^{J} \frac{(r_j - \bar{r})^2}{\bar{r}}.}
#' No distributional claim is attached: it ranks conditions, smaller is more
#' even, and it is not a p-value. It must be computed on rates; on raw usage
#' counts every term would be \eqn{N} times too large. When \eqn{\bar{r} = 0}
#' the denominator vanishes and the entry is `NaN`.
#'
#' \strong{Accuracy.} With \eqn{\hat{\alpha}_i} the estimated and
#' \eqn{\alpha_i} the true pattern of examinee \eqn{i},
#' \deqn{PMR = \frac{1}{N} \sum_{i=1}^{N} I(\hat{\alpha}_i = \alpha_i),}
#' \deqn{AMR = \frac{1}{NK} \sum_{i=1}^{N} \sum_{k=1}^{K}
#'   I(\hat{\alpha}_{ik} = \alpha_{ik}),}
#' and `ACCRk` is the sum over \eqn{i} for attribute \eqn{k} divided by `N`, so
#' `AMR` is the mean of the \eqn{K} per-attribute rates. All three lie in
#' `[0, 1]` and `PMR <= AMR`, because a pattern can only be right when all
#' \eqn{K} attributes are. The literature calls the two rates PCCR and AAMR;
#' this package keeps the shorter names. `truth` is never partially available:
#' [n01_run()] either stores an `N x K` matrix or `NULL`, so the accuracy keys
#' are either present with one value per examinee or absent altogether.
#'
#' \strong{Cost and purity.} One `tabulate()` over the \eqn{N \bar{L}}
#' administered item indices, two \eqn{O(NK)} logical reductions and a few
#' \eqn{O(J)} reductions: well under a millisecond for `N = 300`, `J = 300`, and
#' negligible next to the run that produced `out`. The function is pure and
#' draws no random numbers, so two calls on the same result return identical
#' values and seeding before it changes nothing.
#'
#' The function checks the class of `out` and nothing else, so it raises an
#' error when
#' \itemize{
#'   \item `out` does not inherit from `n01_result`, with the message
#'     "`out` must be an `n01_run()` result.";
#'   \item a hand-built result omits a field the arithmetic reads, such as
#'     `test_length` or `bank$J`;
#'   \item a hand-built `truth` and `est` do not share the same shape, in which
#'     case `==` reports non-conformable arrays.
#' }
#' The last two messages come from base R, not from this function. A zero-length
#' test is the one silent degeneracy: it turns `TOR` and `chi2` into `NaN`
#' instead of raising an error.
#'
#' @references
#' Li, J., Zheng, H., & Kang, C. (2022). Termination rules for variable-length
#' nonparametric cognitive diagnostic adaptive testing.
#' \emph{Journal of Jiangxi Normal University (Natural Science Edition)},
#' 46(6), 617--625.
#'
#' @seealso [n01_run()] for the result summarized here; [n01_precision_curve()]
#'   for the same accuracy as a function of test length; [n01_stop_fixed()] for
#'   the fixed-length rule used in the examples; [n01_bank()] for `bank$J` and
#'   for the bank the exposure rates refer to.
#' @family n01 indices
#'
#' @examples
#' ## ---- 1) minimal: three items, two examinees, fixed length 2
#' set.seed(1)
#' Q    <- rbind(c(1, 0), c(0, 1), c(1, 1))
#' bank <- n01_bank(Q)
#' dat  <- rbind(c(1, 1, 1), c(0, 1, 1))
#' tru  <- rbind(c(1, 1), c(0, 1))
#' out  <- n01_run(bank, dat, termination = n01_stop_fixed(2),
#'                 truth = tru, seed = 1)
#' idx  <- n01_indices(out)
#' length(idx)   # 14 = 10 design keys + PMR, AMR and the K = 2 ACCR keys
#' round(idx, 3)
#' ## exposure_mean is not free: it always equals mean length / bank size
#' all.equal(unname(idx[["exposure_mean"]]),
#'           unname(idx[["test_length_mean"]] / idx[["items"]]))
#'
#' ## ---- 2) a 12-item condition, with a non-default threshold
#' Q2   <- n01_gen_Q(K = 3, J = 12, seed = 1)
#' b2   <- n01_bank(Q2)
#' d2   <- n01_gen_data(Q2, N = 30, model = "DINA", gs.parm = c(0.2, 0.1),
#'                      seed = 2)
#' o2   <- n01_run(b2, d2$dat, selection = "DWIR",
#'                 termination = n01_stop_fixed(5),
#'                 truth = d2$attribute, seed = 3)
#' i2   <- n01_indices(o2)
#' round(i2[c("test_length_mean", "exposure_max", "exposure_mean",
#'            "over_02", "TOR", "PMR", "AMR")], 3)
#' ## 5.000 0.733 0.417 12.000 0.497 0.600 0.822
#' ## a stricter threshold only renames the key and lowers the count
#' i50 <- n01_indices(o2, over = 0.5)
#' names(i50)[7]                                          # over_50
#' c(default = i2[["over_02"]], strict = i50[["over_50"]])   # 12, 3
#'
#' \donttest{
#' ## ---- 3) edge cases: no truth, one examinee, one item, a wrong class
#' o3 <- n01_run(b2, d2$dat, termination = n01_stop_fixed(5), seed = 3)
#' length(n01_indices(o3))       # 10: PMR / AMR / ACCR need `truth`
#'
#' one <- n01_run(b2, d2$dat[1, , drop = FALSE],
#'                termination = n01_stop_fixed(4), seed = 4)
#' n01_indices(one)[c("n", "test_length_sd")]   # n = 1, sd defined as 0
#'
#' ## a one-item result has no exposure variance, so TOR is NA
#' tiny <- structure(list(est = matrix(1L, 2, 1), truth = NULL,
#'                        administered = list(1L, 1L),
#'                        test_length = c(1L, 1L),
#'                        bank = structure(list(J = 1L), class = "n01_bank")),
#'                   class = "n01_result")
#' n01_indices(tiny)[c("items", "TOR", "chi2")]   # 1 NA 0
#'
#' tryCatch(n01_indices(unclass(o2)),
#'          error = function(e) conditionMessage(e))
#' }
#' @export
n01_indices <- function(out, over = 0.2) {
  if (!inherits(out, "n01_result")) {
    .cdcat_abort("`out` must be an `n01_run()` result.")
  }
  J <- out$bank$J
  N <- nrow(out$est)
  len <- out$test_length

  counts <- tabulate(unlist(out$administered), nbins = J)
  er <- counts / N
  rbar <- mean(len) / J

  ## threshold 0.2 keeps the historical name `over_02`; other thresholds become `over_XX`
  over_nm <- if (isTRUE(all.equal(over, 0.2))) "over_02" else
    sprintf("over_%02d", as.integer(round(over * 100)))

  res <- c(
    n                = N,
    items            = J,
    test_length_mean = mean(len),
    test_length_sd   = if (N > 1L) stats::sd(len) else 0,
    exposure_max     = max(er),
    exposure_mean    = mean(er),
    over_ph          = sum(er > over),
    unused_items     = sum(counts == 0L),
    TOR              = (J / mean(len)) * stats::var(er) + mean(len) / J,
    chi2             = sum((er - rbar)^2 / rbar)
  )
  names(res)[names(res) == "over_ph"] <- over_nm

  if (!is.null(out$truth)) {
    est <- out$est
    tru <- out$truth
    acc <- colMeans(est == tru)
    res <- c(res,
             PMR = mean(rowSums(abs(est - tru)) == 0L),
             AMR = mean(est == tru))
    res <- c(res, stats::setNames(acc, paste0("ACCR", seq_len(ncol(est)))))
  }
  res
}
