# =============================================================================
#                      test-level indices for polytomous CAT
# -----------------------------------------------------------------------------
#
#   n, items, test_length_mean, test_length_sd,
#   exposure_max, exposure_mean, over_02, unused_items,
#   TOR, chi2, PMR, AMR, ACCR1..ACCRk
#
# =============================================================================


#' Test-level indices
#'
#' @param out A `ppoly_result`.
#' @param over Exposure-rate threshold, default `0.2`.
#'   The corresponding element name changes with it: `over_02` at the default 0.2,
#'   The element name follows the threshold (`over_02` by default).
#'
#' @return A named numeric vector.
#'
#' @examples
#' \donttest{
#' Qc <- ppoly_gen_Qc(J = 5, K = 3, seed = 1)
#' parms <- ppoly_make_parms(Qc, quality = "HD", seed = 11)
#' d  <- ppoly_gen_data(Qc, N = 200, catprob.parm = parms, seed = 2)
#' bank <- ppoly_fit(d$dat, Qc)
#' out <- ppoly_run(bank, d$dat[1:20, ], selection = "PWKL",
#'                  termination = ppoly_stop_fixed(5), truth = d$attribute[1:20, ])
#' ppoly_indices(out)
#' }
#' @export
ppoly_indices <- function(out, over = 0.2) {
  if (!inherits(out, "ppoly_result")) {
    .cdcat_abort("`out` must be a ppoly_result.")
  }
  N <- nrow(out$est)
  J <- out$bank$J

  usage <- tabulate(unlist(out$administered), nbins = J)
  er    <- usage / N
  L     <- mean(out$test_length)

  over_nm <- if (isTRUE(all.equal(over, 0.2))) "over_02" else
    sprintf("over_%02d", as.integer(round(over * 100)))

  idx <- c(
    n                = N,
    items            = J,
    test_length_mean = L,
    test_length_sd   = if (N > 1L) stats::sd(out$test_length) else 0,
    exposure_max     = max(er),
    exposure_mean    = mean(er),
    over_ph          = sum(er > over),
    unused_items     = sum(usage == 0L),
    TOR              = .ppoly_tor(er, L, J, N),
    chi2             = .ppoly_chi2(er, L, J)
  )
  names(idx)[names(idx) == "over_ph"] <- over_nm

  if (!is.null(out$truth)) {
    ok_pat <- rowSums(out$est == out$truth) == ncol(out$est)
    ok_att <- out$est == out$truth
    idx <- c(idx,
             PMR = mean(ok_pat),
             AMR = mean(ok_att))
    accr <- colMeans(ok_att)
    names(accr) <- paste0("ACCR", seq_along(accr))
    idx <- c(idx, accr)
  }
  idx
}


# -----------------------------------------------------------------------------

#' Test overlap rate (approximation)
#'
#' `TOR = (J/L) * S_r^2 + L/J`, where `S_r^2` is the sample variance of exposure rates.
#' @noRd
.ppoly_tor <- function(er, L, J, N) {
  ## S_r^2 is the **across-item** exposure variance: only J >= 2 is needed, independent of N
  if (J < 2L) return(NA_real_)
  (J / L) * stats::var(er) + L / J
}


#' Chi-square of exposure rates
#'
#' `chi2 = sum_j (er_j - L/J)^2 / (L/J)`.
#' @noRd
.ppoly_chi2 <- function(er, L, J) {
  rbar <- L / J
  if (rbar <= 0) return(NA_real_)
  sum((er - rbar)^2 / rbar)
}
