# =============================================================================
#                        weight calibration for the weighted ideal responses
# -----------------------------------------------------------------------------
# Why this is needed: the weights w_ljh of eta^(w) depend on **the actual responses of examinees within the same collapsed class**,
#
# Iteration (paper 1, Eqs. 14-16):
#   1. Initialization: classify with eta^(c) using Eq. (15)
#   2. Weights:  w_hat = (y_bar - eta^(d)) / (eta^(c) - eta^(d)), estimated per collapsed class
#   3. eta^(w) = w_hat*eta^(c) + (1-w_hat)*eta^(d)
#   4. Reclassify
#
# Three boundary cases (see section 15.3 of the npoly formula manual under docs/):
#   * eta^(c) = eta^(d) (zero denominator) -> w_hat = 1
#   * no examinee in a collapsed class        -> w_hat = 1
#
# =============================================================================


#' Calibrate the weighted ideal category responses
#'
#' Estimates the weights that blend the conjunctive and disjunctive ideal
#' responses into the weighted ideal response \eqn{\eta^{(w)}}, and returns the
#' bank with `eta_w`, `esc` and `stack_w` filled in. It is the only function of
#' the `npoly` module that needs data: a weight is a property of a group of
#' examinees, not of an item, so `Qc` alone cannot supply it.
#'
#' The iteration is Eqs. (14)--(16) of Li et al. (2023): classify with
#' \eqn{\eta^{(c)}}, estimate one weight per (item, step, collapsed class),
#' rebuild \eqn{\eta^{(w)}}, reclassify, and stop once the share of changed
#' patterns falls below `epsilon`. Thereafter `GMD_NDI` and every
#' `frame = "ged"` call in [npoly_index()], [npoly_estimate()] and [npoly_run()]
#' work; before calibration they raise an error. The calibration sample must be
#' independent of the examinees being tested, or their own responses leak into
#' \eqn{\eta^{(w)}}; the procedure is deterministic and uses no random numbers.
#'
#' @param dat Calibration-sample response matrix. An `N x J` numeric matrix (a
#'   data frame is coerced by `as.matrix()`), one row per examinee and one
#'   column per item in the order of the item ids `1..J` of `Qc`; entry
#'   `[i, j]` is the score of examinee `i` on item `j`, an integer in
#'   `0..max_score[j]`, where `max_score[j] = S_j` is the number of steps of
#'   item `j` (its categories minus one). `N` must be at least 2, because a
#'   single examinee cannot define a class mean. An `NA`, a negative or
#'   non-integer entry, a score above the item maximum, or a column count other
#'   than `J` raises an error.
#' @param Qc Category-level Q-matrix. A numeric matrix with one row per
#'   (item, step) pair and three parts per row, in this order: the item id
#'   (`1..J`), the step id (`1..S_j`), then one 0/1 column per attribute, entry
#'   1 meaning "this step measures that attribute"; `K` is `ncol(Qc) - 2`. This
#'   is the object [npoly_bank()] documents and it is handed to it unchanged, so
#'   the returned bank has exactly the structure described there. Rows may come
#'   in any order and are sorted by (item, step) internally; ids that are not
#'   `1..J` / `1..S_j`, a step with no attribute, or a non-numeric entry raises
#'   an error.
#' @param epsilon Convergence threshold for the change rate. A single numeric in
#'   `[0, 1]`; default `1e-3`. The loop stops as soon as the proportion of
#'   examinees whose estimated pattern differs from the previous pass is
#'   strictly below `epsilon`, and every such proportion is kept in
#'   `calibration$change`. `epsilon = 0` disables early stopping (a proportion
#'   is never below 0), so exactly `max_iter` passes run and the convergence
#'   warning is issued; `epsilon = 1` stops after the first pass in almost all
#'   cases. The value is not validated.
#' @param max_iter Maximum number of passes. A single positive integer; default
#'   `50`. One pass estimates every weight, rebuilds `eta_w` and reclassifies.
#'   When the change rate is still at or above `epsilon` after the last pass the
#'   function warns and returns the last state anyway, so `max_iter = 1` only
#'   inspects a single pass. Values below 1 are unsupported: no pass runs,
#'   `eta_w` is never created and the call fails.
#' @param verbose Progress reporting. `0` (default) is silent, `1` or more prints
#'   one line per pass, `Iteration <k>: change rate <p>`, on the console.
#'   Diagnostic only; it changes nothing in the result.
#'
#' @return An object of class `npoly_bank`: the bank [npoly_bank()] builds from
#'   `Qc`, with these fields filled in:
#'   \describe{
#'     \item{`eta_w`}{list of length `J`; element `j` is the `S_j x 2^K`
#'       weighted ideal category response, in `[0, 1]`, trapped between
#'       `eta_c[[j]]` and `eta_d[[j]]`, and constant within every collapsed
#'       class.}
#'     \item{`esc`}{`J x 2^K` matrix of expected scores, the column sums of
#'       `eta_w`; this is the score scale that `frame = "ged"` reads.}
#'     \item{`stack_w`}{`eta_w` row-bound into a `sum(S_j) x 2^K` matrix.}
#'     \item{`weights`}{list of length `sum(S_j)`; element `idx` belongs to the
#'       `idx`-th (item, step) pair in flattened order and is a named numeric
#'       vector whose names are the collapsed-class keys (the same names as in
#'       `bank$collapsed`) and whose values are the estimated weights in
#'       `[0, 1]`. Kept for traceability; no computation reads it.}
#'     \item{`source`}{character provenance note written here, for example
#'       `"seq-GNPED calibration (N=300, 2 iterations)"`.}
#'   }
#'   and one element that [npoly_bank()] never creates:
#'   \describe{
#'     \item{`calibration`}{list of diagnostics: `n` (number of examinees used),
#'       `iterations` (passes actually run), `change` (numeric vector of length
#'       `iterations`, the change rate of every pass), `converged` (logical,
#'       `FALSE` when the pass limit was reached), `n_weights` (total number of
#'       weights, `length(unlist(weights))`), `at_one`, `at_zero` and
#'       `in_between` (shares of weights equal to 1, equal to 0, and strictly
#'       inside `(0, 1)`; the three sum to 1), `mean_w` (mean of all weights)
#'       and `est` (integer vector of length `N`: the row of `bank$patterns`
#'       that each examinee was finally classified into).}
#'   }
#'   `print()` reports `Weighted ideal: calibrated`; `calibration` is not shown.
#'
#' @details
#' \strong{Notation.} For examinee \eqn{i}, item \eqn{j} and step \eqn{h},
#' \eqn{y_{ijh} = 1\{X_{ij} \ge h\}} is the cumulative category response, so a
#' score \eqn{X_{ij}} turns the first \eqn{X_{ij}} steps on and the rest off.
#' \eqn{\ell(\alpha)} is the collapsed class of pattern \eqn{\alpha} at step
#' \eqn{h} of item \eqn{j} (see `bank$collapsed`): the set of patterns that
#' agree on the attributes measured by steps \eqn{1..h}.
#'
#' \strong{One pass.} Given the current classification \eqn{\hat{\alpha}_i},
#' each weight is a class mean pushed onto the
#' \eqn{[\eta^{(d)}, \eta^{(c)}]} scale,
#' \deqn{\hat{w}_{jh\ell} = \frac{\bar{y}_{jh\ell} -
#'   \eta^{(d)}_{jh}(\alpha_\ell)}
#'   {\eta^{(c)}_{jh}(\alpha_\ell) - \eta^{(d)}_{jh}(\alpha_\ell)}}
#' where \eqn{\bar{y}_{jh\ell}} is the mean of \eqn{y_{ijh}} over the examinees
#' currently classified into class \eqn{\ell}. The weighted ideal response is
#' the convex combination
#' \deqn{\eta^{(w)}_{jh}(\alpha) =
#'   \hat{w}_{jh\ell(\alpha)} \eta^{(c)}_{jh}(\alpha) +
#'   (1 - \hat{w}_{jh\ell(\alpha)}) \eta^{(d)}_{jh}(\alpha)}
#' and the reclassification is the category-level Euclidean rule of Eq. (15),
#' \deqn{\hat{\alpha}_i = \arg\min_{m} \sum_{j=1}^{J} \sum_{h=1}^{S_j}
#'   (y_{ijh} - \eta^{(w)}_{jh}(\alpha_m))^2}
#' taken over all \eqn{2^K} patterns and all items. The pass ends with the
#' change rate \eqn{p^{(t)} = N^{-1} \sum_{i=1}^{N}
#' 1\{\hat{\alpha}^{(t)}_i \ne \hat{\alpha}^{(t-1)}_i\}}; the loop stops once
#' \eqn{p^{(t)} < \epsilon} and otherwise goes back to the weight step.
#'
#' \strong{Boundary cases.} Three situations do not follow the formula and are
#' resolved as follows.
#' \itemize{
#'   \item \eqn{\eta^{(c)} = \eta^{(d)}}, which happens on a step measuring
#'     exactly one attribute, makes the denominator zero and \eqn{w}
#'     unidentifiable; it is set to 1, leaving \eqn{\eta^{(w)} = \eta^{(c)}}.
#'   \item a collapsed class with no examinee has no mean; it gets \eqn{w = 1},
#'     the strict conjunctive baseline.
#'   \item the ratio can leave \eqn{[0, 1]} through sampling error; it is
#'     clipped to \eqn{[0, 1]} so that \eqn{\eta^{(w)}} stays a convex
#'     combination and keeps its probability reading.
#' }
#'
#' \strong{Reading the diagnostics.} `calibration$in_between` is the share of
#' weights strictly inside \eqn{(0, 1)} and is the honest measure of what the
#' calibration bought: below 25 percent, \eqn{\eta^{(w)}} is almost
#' \eqn{\eta^{(c)}} and `GMD_NDI` will not beat `MD_NDI`, and with fewer than
#' 100 calibration examinees it can be worse, because empty classes fall back
#' to \eqn{w = 1}. `at_one`, `at_zero` and `mean_w` describe the same vector,
#' and `calibration$est` lets you compare the calibration-time classification
#' with the true patterns when the sample is simulated.
#'
#' \strong{One pass of staleness.} Weights are computed from the classification
#' of the previous pass, whereas `calibration$est` is the classification after
#' the final `eta_w` update. On convergence the two differ for fewer than
#' \eqn{100\epsilon} percent of examinees, and `weights` is exactly the vector
#' that produced the returned `eta_w`.
#'
#' \strong{Cost.} A pass is one `N x sum(S_j)` by `sum(S_j) x 2^K` matrix
#' product plus \eqn{O(N \sum_j S_j)} bookkeeping, so cost grows linearly in
#' `N` and in \eqn{2^K}. Measured: 0.01 s for 6 items and `N = 300`; 0.2 s for
#' 60 items, `sum(S_j) = 110`, `K = 5` and `N = 500`.
#'
#' \strong{Errors and warnings.} An error is raised when
#' \itemize{
#'   \item `dat` has a column count other than `J`, a value outside
#'     `0..max_score[j]`, an `NA`, or a negative or non-integer entry;
#'   \item `dat` has fewer than 2 rows;
#'   \item `Qc` is structurally invalid: item ids not `1..J`, step ids not
#'     `1..S_j`, a step with no attribute, `NA`, or a non-numeric entry.
#' }
#' A warning reports the last change rate when `max_iter` passes finish without
#' convergence; the bank is still returned and `calibration$converged` is
#' `FALSE`.
#'
#' @references
#' Li, J., Zheng, H., Kang, C., & Zeng, L. (2023). An efficient non-parametric
#' item selection method for polytomous scoring CD-CAT. \emph{CE-JEME}, 4(4),
#' Article 5. \doi{10.59863/INDP7038}
#'
#' @seealso [npoly_bank()] for the uncalibrated bank; [npoly_index()] and
#'   [npoly_run()] for the `GMD_NDI` method this unlocks; [npoly_estimate()]
#'   for classification with `eta_w`; [npoly_gen_data()] to build a calibration
#'   sample.
#' @family npoly bank
#'
#' @examples
#' ## ---- 1) minimal: 2 items, 2 attributes, 3 categories each
#' Qc <- rbind(c(1, 1, 1, 0), c(1, 2, 0, 1),
#'             c(2, 1, 0, 1), c(2, 2, 1, 1))
#' dat  <- npoly_gen_data(Qc, N = 100, model = "DINA",
#'                        gs.parm = c(0.15, 0.15), seed = 1)$dat
#' bank <- npoly_calibrate(dat, Qc)
#' bank                       # "Weighted ideal: calibrated"
#' dim(bank$eta_w[[1]])       # 2 4: S_1 steps by 2^K patterns
#' bank$calibration[c("n", "iterations", "converged", "in_between")]
#' ## 1 pass was enough here: the eta_c start is already stable
#'
#' ## eta_w is a convex combination of eta_c and eta_d, so it sits between them
#' all(vapply(seq_len(bank$J), function(j) {
#'   all(bank$eta_w[[j]] >= bank$eta_c[[j]] - 1e-12 &
#'       bank$eta_w[[j]] <= bank$eta_d[[j]] + 1e-12)
#' }, logical(1)))           # TRUE
#'
#' ## ---- 2) a 6-item bank with multi-attribute steps, N = 300
#' Qc2 <- rbind(c(1, 1, 1, 0, 0), c(1, 2, 0, 1, 0),
#'              c(2, 1, 0, 1, 0), c(2, 2, 0, 0, 1),
#'              c(3, 1, 1, 0, 0), c(3, 2, 0, 1, 1),   # step 2: A2 and A3
#'              c(4, 1, 0, 1, 0), c(4, 2, 1, 1, 0),   # step 2: A1 and A2
#'              c(5, 1, 1, 0, 0), c(5, 2, 0, 1, 0),
#'              c(6, 1, 0, 0, 1), c(6, 2, 1, 0, 1))
#' d     <- npoly_gen_data(Qc2, N = 300, model = "DINA",
#'                         gs.parm = c(0.15, 0.15), seed = 2)
#' bank2 <- npoly_calibrate(d$dat, Qc2)
#' cal   <- bank2$calibration
#' round(unlist(cal[c("in_between", "mean_w")]), 3)   # 0.100 and 0.976
#' cal$change                 # 0.0367 then 0: it settled after 2 passes
#' ## in_between 0.10 says most classes ended at w = 1; 6 items cannot populate
#' ## them all, so GMD_NDI gains little here. A larger bank or larger N0 helps.
#'
#' ## calibrated banks answer the "ged" frame; uncalibrated ones refuse
#' round(npoly_index(bank2, "GMD_NDI", responses = 1L, administered = 1L)[-1], 3)
#' tryCatch(npoly_index(npoly_bank(Qc2), "GMD_NDI", responses = 1L,
#'                      administered = 1L),
#'          error = function(e) conditionMessage(e))
#'
#' ## ---- 3) edge cases: an error, a warning, and a switch that never fires
#' ## a column count mismatch names both counts
#' tryCatch(npoly_calibrate(d$dat[, 1:2], Qc2),
#'          error = function(e) conditionMessage(e))
#' ## a single examinee is rejected
#' tryCatch(npoly_calibrate(d$dat[1, , drop = FALSE], Qc2),
#'          error = function(e) conditionMessage(e))
#' ## one pass is not enough, so a "did not converge" warning is issued
#' b1 <- suppressWarnings(npoly_calibrate(d$dat, Qc2, max_iter = 1L))
#' b1$calibration[c("iterations", "converged")]       # 1 and FALSE
#' ## epsilon = 0 can never be reached, so max_iter is always exhausted
#' b0 <- suppressWarnings(npoly_calibrate(d$dat, Qc2, epsilon = 0, max_iter = 3L))
#' b0$calibration[c("iterations", "converged")]       # 3 and FALSE
#'
#' \donttest{
#' ## ---- 4) at scale the diagnostic flips: 60 items, 3 category types, N = 500
#' Qc3 <- npoly_gen_Qc(J = 60, K = 5, p_attr = 0.35,
#'                     n_categories = c("2" = 20, "3" = 30, "4" = 10), seed = 31)
#' d3  <- npoly_gen_data(Qc3, N = 500, model = "DINA",
#'                       gs.parm = c(0.15, 0.15), seed = 32)
#' b3  <- npoly_calibrate(d3$dat, Qc3)
#' round(unlist(b3$calibration[c("in_between", "mean_w")]), 3)   # 0.284, 0.963
#' b3$calibration$iterations                                     # 2
#' }
#' @export
npoly_calibrate <- function(dat, Qc, epsilon = 1e-3, max_iter = 50L,
                            verbose = 0) {
  bank <- npoly_bank(Qc)
  dat  <- .npoly_check_dat(dat, bank)
  N    <- nrow(dat)
  L    <- nrow(bank$patterns)
  n_st <- nrow(bank$stack_c)
  if (N < 2L) {
    .cdcat_abort("Calibration needs at least 2 examinees.")
  }

  ## cumulative category responses Y: N x sum S_j
  Y <- matrix(0, N, n_st)
  for (j in seq_len(bank$J)) {
    rows <- bank$rows_of[[j]]
    for (h in seq_along(rows)) {
      Y[, rows[h]] <- as.numeric(dat[, j] >= h)
    }
  }

  eta_c <- bank$stack_c
  eta_d <- bank$stack_d

  ##
  ## Expansion: ||y_i - e_c||^2 = ||y_i||^2 + ||e_c||^2 - 2*y_i*e_c
  ##   Y2[i]  = ||y_i||^2      depends on the examinee only
  ##   E2[c]  = ||e_c||^2      depends on the pattern only
  ##   YE[i,c]= y_i*e_c        obtained in a single matrix multiplication
  ## So D is a sum/difference of three "broadcast" matrices:
  ##   matrix(Y2, N, L)                  each column is Y2 (replicated by row)
  ##   matrix(E2, N, L, byrow = TRUE)    each row is E2 (replicated by column)
  classify <- function(eta) {
    Y2 <- rowSums(Y * Y)
    E2 <- colSums(eta * eta)
    YE <- Y %*% eta
    D  <- matrix(Y2, N, L) + matrix(E2, N, L, byrow = TRUE) - 2 * YE
    max.col(-D, ties.method = "first")
  }

  est <- classify(eta_c)                       # initialize with the conjunctive version
  change <- numeric(0)

  ## weight container: one named vector per step
  w <- lapply(bank$collapsed, function(cl) {
    v <- rep(1, length(cl)); names(v) <- names(cl); v
  })

  for (it in seq_len(max_iter)) {
    ## ---- 1. Estimate the weights ----
    for (idx in seq_len(n_st)) {
      cl <- bank$collapsed[[idx]]
      ec <- eta_c[idx, ]; ed <- eta_d[idx, ]
      for (nm in names(cl)) {
        g <- cl[[nm]]
        denom <- ec[g[1]] - ed[g[1]]
        mem   <- est %in% g
        n_mem <- sum(mem)
        if (abs(denom) < 1e-9 || n_mem == 0L) {
          w[[idx]][nm] <- 1
        } else {
          num <- mean(Y[mem, idx]) - ed[g[1]]
          w[[idx]][nm] <- min(1, max(0, num / denom))
        }
      }
    }

    ## ---- 2. eta_w ----
    eta_w <- eta_c
    for (idx in seq_len(n_st)) {
      cl <- bank$collapsed[[idx]]
      for (nm in names(cl)) {
        g <- cl[[nm]]
        wl <- w[[idx]][nm]
        eta_w[idx, g] <- wl * eta_c[idx, g] + (1 - wl) * eta_d[idx, g]
      }
    }

    ## ---- 3. Reclassify ----
    est_new <- classify(eta_w)
    chg <- mean(est_new != est)
    change <- c(change, chg)
    if (verbose >= 1) {
      cat(sprintf("  Iteration %d: change rate %.5f\n", it, chg))
    }
    est <- est_new
    if (chg < epsilon) break
  }

  ## ---- 4. Put back into the bank ----
  eta_w_list <- vector("list", bank$J)
  for (j in seq_len(bank$J)) {
    eta_w_list[[j]] <- eta_w[bank$rows_of[[j]], , drop = FALSE]
  }
  out <- npoly_bank(Qc, eta_w = eta_w_list, weights = w,
                    source = paste0("seq-GNPED calibration (N=", N, ", ", length(change),
                                    " iterations)"))

  ## ---- 5. Diagnostics ----
  allw <- unlist(w)
  n_mem <- vapply(seq_len(n_st), function(idx) {
    sum(vapply(bank$collapsed[[idx]], function(g) sum(est %in% g), integer(1)))
  }, integer(1))
  converged <- length(change) < max_iter && change[length(change)] < epsilon
  if (!converged) {
    warning("Calibration did not converge within ", max_iter, " iterations (last change rate ",
            signif(change[length(change)], 3), " > epsilon = ", epsilon,
            "); `eta_w` may be unreliable; increase `max_iter` or check the bank.",
            call. = FALSE)
  }

  out$calibration <- list(
    n = N,
    iterations = length(change),
    change = change,
    converged = converged,
    n_weights = length(allw),
    at_one = mean(allw == 1),
    at_zero = mean(allw == 0),
    in_between = mean(allw > 0 & allw < 1),
    mean_w = mean(allw),
    est = est
  )
  out
}


# -----------------------------------------------------------------------------

