# =============================================================================
#                  fit the sequential model and build category probabilities
# -----------------------------------------------------------------------------
#
# Pipeline:
#   GDINA(dat, Qc, sequential = TRUE)          -> step-level failure probability S_j(b|alpha)
#
# Rows of GDINA's `LC.prob` = steps (Item j Cat s); columns = patterns.
#
# =============================================================================


#' Fit a sequential G-DINA model and build the item bank
#'
#' Calibrates the polytomous bank from a response matrix: every step of every
#' item is fitted as a dichotomous G-DINA model by [GDINA::GDINA()] with
#' `sequential = TRUE`, and the fitted step completion probabilities are
#' assembled into category probabilities with the sequential rule. The result is
#' a ready-to-use `ppoly_bank`, the object that every selection, estimation and
#' run function of the parametric polytomous module consumes. It works in the
#' parametric CD-CAT framework of Gao et al. (2019), implementing the sequential
#' model of Ma and de la Torre (2016) under the item model of de la Torre (2011).
#'
#' This is the calibration half of the workflow: [ppoly_bank_from_parms()] is
#' its mirror image and builds a bank from known parameters without fitting, so
#' the two agree up to estimation error on data generated from those parameters.
#' Fitting needs data in which every item shows at least two distinct categories;
#' with too few examinees, or an item whose responses all fall in one category,
#' GDINA refuses to estimate that item and the call stops with an error.
#'
#' @param dat An `N x J` response matrix: one row per examinee, one column per
#'   item, columns in item order `1..J`; required, there is no default. A
#'   numeric matrix, or a data frame with numeric columns (it is coerced with
#'   [as.matrix()]). Entry `[i, j]` is the observed score of examinee `i` on
#'   item `j`: an integer in `0..m_j`, where `m_j` is the number of steps of
#'   item `j`, i.e. its maximum score and one less than its number of
#'   categories. Values must be whole numbers, but the storage mode may be
#'   double. `NA`, a negative value, a non-integer, a column count different
#'   from the number of items in `Qc`, or a score above the item's maximum score
#'   raises an error before GDINA is called. Every item must show at least two
#'   distinct observed categories, otherwise GDINA stops with "Some items have
#'   only one response category"; in particular `N = 1` always fails, and no
#'   minimum `N` is enforced here.
#' @param Qc Category-level Q-matrix, required (there is no default): a numeric
#'   matrix with one row per (item, step) pair, so `sum(S_j)` rows, where the
#'   item with `m_j + 1` categories has `S_j = m_j` steps. Column 1 holds the
#'   item id, column 2 the step id, and columns 3..`K + 2` the 0/1 attribute
#'   memberships; a step that measures no attribute is invalid. Item ids must be
#'   exactly `1..J` and the step ids of each item exactly `1..S_j`. `NA`, a
#'   non-integer id, an attribute entry other than 0 or 1, and a gap in the
#'   numbering all raise an error. Rows may come in any order and are sorted by
#'   (item, step) internally, so the row order of `Qc` does not have to line up
#'   with `dat`, which has no step dimension. [ppoly_gen_Qc()] always returns a
#'   valid `Qc`.
#' @param model Measurement model fitted to every step, passed to
#'   [GDINA::GDINA()]: a single string, one of `"GDINA"` (default, saturated:
#'   `2^K_j` free parameters per step), `"DINA"`, `"DINO"`, `"ACDM"`, `"LLM"` or
#'   `"RRUM"`, matched by GDINA and therefore case-sensitive. `"GDINA"` needs the
#'   largest sample, because a step measuring `K_j` attributes spends `2^K_j`
#'   parameters, while `"DINA"` and `"DINO"` spend two. The name is not validated
#'   here: an unknown model fails inside GDINA with a low-level message (for
#'   example "missing value where TRUE/FALSE needed") instead of a list of
#'   allowed values. GDINA also accepts one model per item, but `source` is built
#'   by pasting `model`, so supply a scalar.
#' @param mono.constraint Logical scalar, default `TRUE`, passed to
#'   [GDINA::GDINA()]: when `TRUE` the step success probabilities are constrained
#'   to be non-decreasing in attribute mastery, so a pattern that dominates
#'   another componentwise cannot be less likely to complete the step. This is
#'   the substantive monotonicity requirement, not part of the sequential model:
#'   `FALSE` lets a saturated step fit a non-monotone response function. The
#'   constraint changes the estimates without changing the number of parameters.
#'   It usually binds only weakly, and on a high-quality bank the constrained and
#'   free fits nearly coincide, but with few examinees and low-quality items the
#'   two can differ by a large fraction of a probability (0.2 and more in our
#'   experiments), so it is not a no-op. `GDINA::monocheck()` on the returned
#'   `fit` reports violations of the constraint. A non-logical value is passed
#'   through to GDINA, which raises its own error.
#' @param verbose Amount of calibration output, passed to [GDINA::GDINA()]: `0`
#'   (default) prints nothing, `1` prints one line per EM iteration with the
#'   deviance and the largest parameter change, `2` prints more. The output is
#'   written with `cat()`, so [suppressMessages()] does not silence it; wrap the
#'   call in [capture.output()], or keep the default, in scripts. It never
#'   affects the estimate, the bank or the random number stream.
#'
#' @return An object of class `ppoly_bank`, a list with elements:
#'   \describe{
#'     \item{`Qc`}{the validated Q-matrix, `sum(S_j) x (K + 2)`, unnamed and
#'       sorted by (item, step).}
#'     \item{`K`, `J`}{number of attributes and number of items, both scalars.}
#'     \item{`items`}{integer vector of length `J`, always `1..J`.}
#'     \item{`max_score`}{integer vector of length `J`; `max_score[j]` is the
#'       number of steps of item `j`, which equals its maximum score and is one
#'       less than its number of categories.}
#'     \item{`patterns`}{the `2^K x K` attribute pattern table from
#'       [cdcat_patterns()]; every probability matrix below uses these rows as
#'       its columns.}
#'     \item{`probs`}{list of length `J`; `probs[[j]]` is the
#'       `(max_score[j] + 1) x 2^K` category probability matrix of item `j`,
#'       row `b + 1` holding `P(X_j = b | alpha)` for score `b = 0..m_j`.
#'       Entries lie in `[0, 1]` and every column sums to 1.}
#'     \item{`irp`}{`J x 2^K` integer matrix of ideal scores under the
#'       sequential conjunctive rule: the number of leading steps whose
#'       attributes the pattern has all mastered, so entries run from 0 to
#'       `max_score[j]`. Reported by [ppoly_bank_details()]; no estimator in
#'       this module reads it.}
#'     \item{`kl`}{`J x 2^K x 2^K` array; `kl[j, d, c]` is the Kullback-Leibler
#'       divergence `KL(P(.|alpha_d) || P(.|alpha_c))` of item `j`, precomputed
#'       so that the KL-family selection rules are matrix products.}
#'     \item{`above`}{`J x 2^K` matrix with `above[j, c] = P(X_j >= 1 | alpha_c)`,
#'       the probability of scoring above zero; the GDI rule reads it.}
#'     \item{`esc`}{`J x 2^K` matrix of expected scores,
#'       `E[X_j | alpha_c] = sum_b b P(X_j = b | alpha_c)`, read by
#'       [ppoly_score_accuracy()].}
#'     \item{`source`}{character scalar recording the model and the wall-clock
#'       fitting time, for example `"GDINA (sequential, fitted in 0.8 s)"`;
#'       shown by `print()` and used by nothing else.}
#'     \item{`fit`}{the `GDINA` object returned by [GDINA::GDINA()], kept for
#'       diagnostics (`coef()`, `logLik()`, `monocheck()`). No function of this
#'       package reads it, [ppoly_run()] drops it from the bank it stores, and
#'       `bank$fit <- NULL` reclaims the memory.}
#'     \item{`time`}{numeric scalar, seconds spent inside [GDINA::GDINA()]; the
#'       unrounded number that appears in `source`.}
#'   }
#'   `print()` shows the bank size, the range of maximum scores and the `source`
#'   note, and returns the bank invisibly. The object is accepted by every
#'   function of the parametric polytomous module that takes a bank.
#'
#' @details
#' \strong{The model.} Item \eqn{j} has \eqn{m_j} steps and therefore
#' \eqn{m_j + 1} categories with scores \eqn{0, \ldots, m_j}. Step \eqn{h}
#' measures the attribute subset \eqn{A_{jh}} given by row \eqn{(j, h)} of
#' `Qc`, and its completion is a dichotomous response with success probability
#' \eqn{S_{jh}(\alpha) = P(Y_{jh} = 1 \mid \alpha)}. The sequential model of Ma
#' and de la Torre (2016) assumes that the steps are attempted in order and that
#' a person stops at the first failed step, so
#' \deqn{P(X_j = x \mid \alpha) = \prod_{h=1}^{x} S_{jh}(\alpha)
#'   (1 - S_{j,x+1}(\alpha)), \qquad x = 0, \ldots, m_j,}
#' with \eqn{S_{j,m_j+1}(\alpha) := 0}: the last factor is then 1 for the top
#' category, which is why it carries the full product. These are the entries of
#' `probs`, and this is the category-probability form of Eq. (2) in Gao et al.
#' (2019).
#'
#' \strong{What is fitted.} Each step is a dichotomous item with \eqn{K_j}
#' attributes, calibrated with the G-DINA model of de la Torre (2011), i.e. all
#' \eqn{2^{K_j}} success probabilities are free unless `model` names a restricted
#' model. GDINA returns them from `coef(fit, "catprob")` as one vector of length
#' \eqn{2^{K_j}} per step, ordered by (item, step), exactly the row order of
#' `Qc`. Two traps follow:
#' \itemize{
#'   \item these are success probabilities, not the `delta` parameters, so read
#'     them with `what = "catprob"` (or `"itemprob"`);
#'   \item do not read `fit$LC.prob`: its rows are item-category likelihoods over
#'     the reduced patterns, not per-step success probabilities, and assembling
#'     `probs` from it silently produces the wrong bank.
#' }
#' A step depends only on the attributes in \eqn{A_{jh}}, so before assembly it is
#' expanded to the full \eqn{2^K} pattern space by giving every pattern that
#' agrees on \eqn{A_{jh}} the same probability. The product above is then formed
#' pattern by pattern, followed by one renormalization of each column: floating
#' point error can leave a column short of 1, while [ppoly_bank()] checks column
#' sums at \eqn{10^{-6}} and would refuse the result. Renormalization moves the
#' entries by less than \eqn{10^{-12}}.
#'
#' \strong{Determinism and cost.} Estimation is MMLE/EM from fixed starting
#' values, so repeated calls on the same `dat` and `model` return identical
#' `probs`; there is no seed argument and no random number is consumed. Almost
#' all of the cost is GDINA's: about 0.3 s for `J = 5`, `K = 3`, `N = 200` with
#' three categories per item, and about 1 s for `J = 3`, `K = 2`, `N = 200` when
#' the saturated model needs many iterations. Assembling the bank itself is
#' negligible. The returned object keeps the whole `fit`, which holds the
#' `N x 2^K` posterior and is roughly ten times the size of the probability
#' matrices (0.12 MB against 0.01 MB in the `J = 5` example); assign
#' `bank$fit <- NULL` when only the bank is needed.
#'
#' \strong{Errors.} Apart from the `Qc` and `dat` checks listed under the
#' parameters, the call fails when GDINA cannot estimate an item or does not
#' converge, and a mistyped `model` surfaces as a GDINA error rather than a
#' package one. The messages a reader is most likely to meet are
#' \itemize{
#'   \item "`dat` has 1 columns but there are 2 items." -- `dat` does not have
#'     one column per item;
#'   \item "Item 1 has responses above the maximum score 2." -- a score exceeds
#'     the item's number of steps;
#'   \item "Some items have only one response category and cannot be
#'     estimated." -- too few examinees, or an item with no variation;
#'   \item "step ids of item 2 must be consecutive integers starting at 1." --
#'     `Qc` numbers the steps of an item wrongly.
#' }
#'
#' @references
#' Gao, X., Wang, D., Cai, Y., & Tu, D. (2019). Cognitive diagnostic
#' computerized adaptive testing for polytomously scored items.
#' \emph{Journal of Classification}, 37(3), 709--729.
#' \doi{10.1007/s00357-019-09357-x}
#'
#' de la Torre, J. (2011). The generalized DINA model framework.
#' \emph{Psychometrika}, 76, 179--199. \doi{10.1007/s11336-011-9207-7}
#'
#' Ma, W., & de la Torre, J. (2016). A sequential cognitive diagnosis model for
#' polytomous responses. \emph{British Journal of Mathematical and Statistical
#' Psychology}, 69, 253--275. \doi{10.1111/bmsp.12070}
#'
#' @seealso [ppoly_bank()] for the object and its fields;
#'   [ppoly_bank_from_parms()] to assemble a bank from known parameters without
#'   fitting; [ppoly_bank_details()] for a one-row-per-item summary;
#'   [ppoly_gen_Qc()] and [ppoly_gen_data()] for the simulation side;
#'   [ppoly_run()] for the adaptive test that consumes the bank; the polytomous
#'   nonparametric module for the corresponding calibration step without a
#'   parametric item model.
#' @family ppoly bank
#'
#' @examples
#' ## ---- 1) minimal fit: 2 items, 2 attributes, 3 categories each
#' Qc    <- ppoly_gen_Qc(J = 2, K = 2, seed = 1)
#' parms <- ppoly_make_parms(Qc, quality = "HD", seed = 2)
#' dat   <- ppoly_gen_data(Qc, N = 120, catprob.parm = parms, seed = 3)$dat
#' bank  <- ppoly_fit(dat, Qc, model = "DINA")    # DINA is the quickest model
#' bank
#' c(J = bank$J, K = bank$K)                      # 2 items, 2 attributes
#' bank$max_score                                 # 2 2: two steps, 3 categories
#' dim(bank$probs[[1]])                           # 3 x 4: scores x patterns
#' round(colSums(bank$probs[[1]]), 12)            # every pattern sums to 1
#' bank$source                                    # model and fitting time
#' class(bank$fit)                                # "GDINA": kept for checks
#'
#' ## ---- 2) the checks run before GDINA is called
#' tryCatch(ppoly_fit(dat[, 1, drop = FALSE], Qc),     # one column too few
#'          error = function(e) conditionMessage(e))
#' bad <- dat
#' bad[1, 1] <- 99L                                    # above the maximum score
#' tryCatch(ppoly_fit(bad, Qc), error = function(e) conditionMessage(e))
#' bad2 <- dat
#' bad2[1, 1] <- NA
#' tryCatch(ppoly_fit(bad2, Qc), error = function(e) conditionMessage(e))
#'
#' \donttest{
#' ## ---- 3) the default saturated fit, then a short CAT on the bank
#' Qc5 <- ppoly_gen_Qc(J = 5, K = 3, seed = 11)
#' cp5 <- ppoly_make_parms(Qc5, quality = "HD", seed = 12)
#' d5  <- ppoly_gen_data(Qc5, N = 300, catprob.parm = cp5, seed = 13)
#' bnk <- ppoly_fit(d5$dat, Qc5)                  # model = "GDINA"
#' round(bnk$time, 2)                             # seconds spent inside GDINA
#' dim(bnk$probs[[1]])                            # (m_1 + 1) x 2^K
#' range(bnk$probs[[1]])                          # a subset of [0, 1]
#' ppoly_bank_details(bnk)                        # one row per item
#'
#' out <- ppoly_run(bnk, d5$dat, selection = "PWKL",
#'                  termination = ppoly_stop_fixed(4),
#'                  truth = d5$attribute, seed = 14)
#' ppoly_score_accuracy(out)["rmse"]              # about 1.2 with these seeds
#' is.null(out$bank$fit)                          # TRUE: the run drops it
#'
#' ## ---- 4) edge cases that need GDINA
#' ## the constrained fit has no monotonicity violation by construction
#' round(GDINA::monocheck(bnk$fit), 3)            # one 0 per step
#'
#' ## dropping the fit shrinks the bank and changes nothing else
#' bnk$fit <- NULL
#' dim(bnk$probs[[1]])                            # still 3 x 8
#'
#' ## a single examinee leaves one category per item
#' tryCatch(ppoly_fit(d5$dat[1, , drop = FALSE], Qc5),
#'          error = function(e) conditionMessage(e))
#' }
#' @export
ppoly_fit <- function(dat, Qc, model = "GDINA", mono.constraint = TRUE,
                      verbose = 0) {
  Qc  <- .ppoly_check_qc(Qc)
  dat <- .ppoly_check_dat(dat, Qc)
  K   <- ncol(Qc) - 2L

  t0 <- Sys.time()
  fit <- GDINA::GDINA(dat = dat, Q = Qc, model = model, sequential = TRUE,
                      mono.constraint = mono.constraint, verbose = verbose)
  sec <- as.numeric(difftime(Sys.time(), t0, units = "secs"))

  ## Step-level success probabilities: use coef(fit, "catprob"), a list of length = total steps,
  ## one vector of length 2^Kj per step. Do not use fit$LC.prob -- its rows are not step success probabilities.
  cp <- stats::coef(fit, what = "catprob")
  S  <- .ppoly_lcprob(cp, Qc, K)
  probs <- .ppoly_probs_from_S(S, Qc, K)

  out <- ppoly_bank(Qc, probs, K = K,
                    source = paste0(model, " (sequential, fitted in ",
                                    round(sec, 1), " s)"))
  out$fit  <- fit
  out$time <- sec
  out
}


# -----------------------------------------------------------------------------

#' Assemble category probabilities from step-level success probabilities
#'
#' For item j: `P(X = b) = [1 - S(b+1)] * prod_{x=1}^{b} S(x)`, where `S(m+1) = 0`
#' (completing the last step yields the maximum score).
#' @noRd
.ppoly_probs_from_S <- function(S, Qc, K) {
  J <- length(unique(Qc[, 1L]))
  out <- vector("list", J)
  for (j in seq_len(J)) {
    rows <- which(Qc[, 1L] == j)
    m    <- length(rows)                       # number of steps = maximum score
    S_j  <- S[rows, , drop = FALSE]            # m x 2^K, S_j[s, ] = P(completing step s)
    P <- matrix(0, m + 1L, ncol(S_j))
    for (b in seq_len(m + 1L)) {               # b = 1..m+1 maps to score 0..m
      p <- rep(1, ncol(S_j))
      if (b > 1L) p <- p * apply(S_j[seq_len(b - 1L), , drop = FALSE], 2L, prod)
      if (b <= m) p <- p * (1 - S_j[b, ])
      P[b, ] <- p
    }
    ## Numerical error may make a pattern's probabilities not sum exactly to 1
    P <- P / rep(colSums(P), each = nrow(P))
    out[[j]] <- P
  }
  out
}


#' Validate that the response matrix matches the Qc
#' @noRd
.ppoly_check_dat <- function(dat, Qc) {
  dat <- as.matrix(dat)
  if (!is.numeric(dat)) {
    .cdcat_abort("`dat` must be a numeric matrix.")
  }
  if (anyNA(dat)) .cdcat_abort("`dat` must not contain NA.")
  if (any(dat < 0) || any(dat != round(dat))) {
    .cdcat_abort("`dat` must be non-negative integers.")
  }
  J <- length(unique(Qc[, 1L]))
  if (ncol(dat) != J) {
    .cdcat_abort("`dat` has ", ncol(dat), " columns but there are ", J, " items.")
  }
  max_score <- vapply(seq_len(J), function(j) sum(Qc[, 1L] == j), integer(1))
  for (j in seq_len(J)) {
    if (any(dat[, j] > max_score[j])) {
      .cdcat_abort("Item ", j, " has responses above the maximum score ",
                   max_score[j], ".")
    }
  }
  unname(dat)
}
