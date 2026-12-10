# =============================================================================
# p01-indices.R  --  test-level indices
# -----------------------------------------------------------------------------
# The numbers reported at the end of a run go into one named vector, so that
# conditions can be stacked with rbind into a results table.
#
# Accuracy (requires truth):
#   PMR   pattern match rate (= PCCR in the literature)
#   AMR   attribute match rate (= AAMR in the literature)
# Accuracy (requires truth):
#   PMR   pattern match rate (= PCCR in the literature)
#   AMR   attribute match rate (= AAMR in the literature)
#   ACCR1..K  per-attribute match rate
#
# Test length: mean and standard deviation
#
# Exposure:
#   exposure_max / exposure_mean  largest / average exposure rate
#   over_02   number of items with exposure above 0.2
#   unused   number of items never used
#   TOR       test overlap rate, **always the approximation**:
#             TOR = (J/L) * S_r^2 + L/J; S_r^2 is the sample variance of the exposure rates
#             (Chen, Ankenmann & Spray, 2003; used by Li et al., 2021)
# Exposure:
#   exposure_max / exposure_mean  largest / average exposure rate
#   over_02   number of items with exposure above 0.2
#   unused    number of items never used
#   TOR       test overlap rate, **always the approximation**:
#             TOR = (J/L) * S_r^2 + L/J, where S_r^2 is the sample variance of
#             the exposure rates (Chen, Ankenmann & Spray, 2003; used by
#             Li et al., 2021)
#   chi2      item-usage balance, computed on exposure **rates**:
#             sum_j (er_j - L/J)^2 / (L/J)
#
# [TWO EASY MISTAKES]
#   1. TOR is not sum(exposure^2); that quantity is the sum of squared exposure rates,
#      not the probability that two examinees share an item; the exact formula
# [TWO EASY MISTAKES]
#   1. TOR is not sum(exposure^2); that is the sum of squared exposure rates,
#      not the probability that two examinees share an item. p.5 of the paper
#      gives an exact formula as well; this package dropped it and uses only
#      the approximation.
#   2. chi2 must be computed on rates. On raw counts the result is exactly N
#      times too large.
# =============================================================================


#' Test-level indices
#'
#' @param over Exposure threshold, default `0.2`; the returned name follows it.
#'   Exposure threshold; the element name follows it.
#' @param out A `p01_result`.
#'
#' @return A named numeric vector:
#'   * `n`, `items`: examinees and bank size;
#'   * `test_length_mean`, `test_length_sd`: test length;
#'   * `exposure_max`, `exposure_mean`, `over_02`, `unused_items`: exposure diagnostics;
#'   * `TOR`: test overlap rate, approximation `(J/L) * S_r^2 + L/J`;
#'   * `chi2`: item-usage balance chi-square (on exposure rates);
#'   * `PMR`, `AMR`, `ACCR1`...`ACCRk`: only when `truth` is supplied.
#' @return A named numeric vector:
#'   * `n`, `items`: examinees and bank size;
#'   * `test_length_mean`, `test_length_sd`: test length;
#'   * `exposure_max`, `exposure_mean`, `over_02`, `unused_items`: exposure
#'     diagnostics;
#'   * `chi2`: item-usage balance (on exposure rates);
#'   * `PMR`, `AMR`, `ACCR1`...`ACCRk`: only when `truth` is supplied.
#'
#' @examples
#' Q  <- p01_gen_Q(K = 2, J = 10, seed = 1)
#' gs <- cbind(g = rep(0.15, 10), s = rep(0.10, 10))
#' bank <- p01_gen_bank(Q, gs.parm = gs)
#' d  <- p01_gen_data(Q, N = 30, gs.parm = gs, seed = 2)
#' out <- p01_run(bank, d$dat, termination = p01_stop_fixed(8),
#'                truth = d$attribute, seed = 3)
#' p01_indices(out)
#' @export
p01_indices <- function(out, over = 0.2) {
  if (!inherits(out, "p01_result")) .cdcat_abort("`out` must be a p01_result.")

  N <- nrow(out$est)
  J <- out$bank$J
  len <- out$test_length
  L <- mean(len)
  counts <- tabulate(unlist(out$administered), nbins = J)
  er <- counts / N

  ## Keep the historical name `over_02` at 0.2; other thresholds become `over_XX`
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
    TOR              = (J / L) * stats::var(er) + L / J,
    chi2             = sum((er - L / J)^2 / (L / J))
  )
  names(res)[names(res) == "over_ph"] <- over_nm

  if (!is.null(out$truth)) {
    truth <- as.matrix(out$truth)
    est   <- as.matrix(out$est)
    acc   <- colMeans(est == truth)
    res <- c(res,
             PMR = mean(rowSums(abs(est - truth)) == 0),
             AMR = mean(est == truth))
    res <- c(res, stats::setNames(acc, paste0("ACCR", seq_along(acc))))
  }
  res
}
