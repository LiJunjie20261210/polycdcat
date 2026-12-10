# =============================================================================
#                    precision curves for polytomous CAT
# -----------------------------------------------------------------------------
#
# Test lengths differ across examinees, so at length k only those who reached item k are counted,
#
# =============================================================================


#' Compute pattern and attribute accuracy by test length
#'
#' Collapses the per-item hit records of a [ppoly_run()] result into one row per
#' test length, so accuracy can be read as a function of how many items were
#' administered instead of as the single number [ppoly_indices()] reports. It
#' works in the polytomous parametric CD-CAT framework of Gao et al. (2019) and
#' needs a result that was run with `truth` supplied and `curve = TRUE` (the
#' default); it is the counterpart of the curve in the polytomous nonparametric
#' module. Nothing is re-estimated and no random number is consumed. No
#' numbered equation is reproduced: `PMR` and `AMR` are the usual match rates
#' computed from the records the run already stores.
#'
#' The curve is a "reached length" summary, not a per-item one: the row for
#' length \eqn{\ell} pools every examinee whose test had at least \eqn{\ell}
#' items, and `n_at_length` says how many that was. That is the only fair way
#' to read a variable-length condition, where the later rows rest on fewer,
#' longer tests.
#'
#' @param out A `ppoly_result`, typically the value of [ppoly_run()]. It must
#'   carry `truth`, the `N x K` 0/1 matrix of true patterns (`NULL` is refused,
#'   because PMR and AMR are undefined without it), and the per-item records
#'   `hit_pattern` (an `N x Lmax` logical matrix) and `hit_attr` (an
#'   `N x Lmax` integer matrix holding, per cell, how many attributes were
#'   already correct). Both records exist only when the run supplied `truth`
#'   and left `curve = TRUE`; otherwise an error names the missing piece. Of
#'   the remaining fields the function reads `n_steps` (integer vector of
#'   length `N`, the realized test length, identical to `test_length`) and
#'   `est` (only to recover `K`). The result is not modified; `out` is the only
#'   argument and has no default. Any other class raises an error asking for a
#'   `ppoly_result`.
#'
#' @return A plain `data.frame` with `L = max(out$n_steps)` rows, one per test
#'   length in increasing order, and `stringsAsFactors = FALSE`. Row `l`
#'   belongs to length `l`:
#'   \describe{
#'     \item{`test_length`}{integer, the length being summarized, `1..L`.}
#'     \item{`n_at_length`}{integer, number of examinees whose test had at
#'       least `test_length` items; `N` in the first row and non-increasing
#'       down the table, and always at least 1 because `L` is the largest
#'       realized length.}
#'     \item{`n_end`}{integer, number of examinees whose test ended exactly at
#'       `test_length`; the column sums to `N`, since every test ends once, and
#'       in a fixed-length design it is `0` everywhere except in the last row.}
#'     \item{`PMR`}{numeric in `[0, 1]`: share of the `n_at_length` examinees
#'       whose pattern estimate after `test_length` items already equals the
#'       true pattern.}
#'     \item{`AMR`}{numeric in `[0, 1]`: mean number of correct attributes
#'       after `test_length` items over the same examinees, divided by `K`.}
#'   }
#'   `PMR` never exceeds `AMR` in a row, because a correct pattern implies `K`
#'   correct attributes. Neither accuracy column is ever `NA` here: since `L`
#'   is the maximum realized length, at least one examinee reached every
#'   returned row. The object carries no special class, so `print()` shows the
#'   whole table.
#'
#' @details
#' Write \eqn{h_{i\ell}} for the entry of `hit_pattern` in row \eqn{i} and
#' column \eqn{\ell}, \eqn{a_{i\ell}} for the same entry of `hit_attr`, and
#' \eqn{L_i} for `out$n_steps[i]`. Let \eqn{S_\ell} be the set of examinees
#' with \eqn{L_i \ge \ell}. Then
#' \deqn{PMR_\ell = \frac{1}{|S_\ell|} \sum_{i \in S_\ell} h_{i\ell},}
#' \deqn{AMR_\ell = \frac{1}{K |S_\ell|} \sum_{i \in S_\ell} a_{i\ell},}
#' `n_at_length` is \eqn{|S_\ell|}, and `n_end` counts the examinees with
#' \eqn{L_i = \ell}.
#'
#' \strong{The hit records are cumulative.} After every administered item,
#' [ppoly_run()] stores whether the pattern estimate *at that point* already
#' equals the truth, and how many attributes it already gets right. The row for
#' \eqn{\ell} therefore means "accuracy after \eqn{\ell} items", not "accuracy
#' of item \eqn{\ell}". Because \eqn{S_\ell} shrinks as \eqn{\ell} grows, a
#' fall from one row to the next mixes one more item with a different set of
#' examinees: the curve need not be monotone and is not a learning curve.
#'
#' \strong{Reading the two ends.} In a fixed-length design every examinee
#' reaches every length: `n_at_length` is `N` throughout and the last row
#' reproduces the `PMR` and `AMR` of [ppoly_indices()] exactly. In a
#' variable-length design only the last row pools the longest tests, so it does
#' *not* equal the condition-level index, which averages each examinee at their
#' own length. The two numbers must not be substituted for each other.
#'
#' \strong{Differences from the nonparametric curve.} The layout and the
#' arithmetic are identical to those of the polytomous nonparametric module,
#' but the hit records come from this module's estimators. Two curves are
#' comparable only when the conditions share the bank, the selection rule and
#' the termination rule; otherwise compare each curve with its own baseline.
#'
#' \strong{Edge cases and cost.} [ppoly_run()] always administers a first item,
#' so `L >= 1` and the "no item was administered" guard is reachable only for
#' a hand-edited result. The cost is `O(N * L)`: two reductions per length plus
#' one small data frame per row before `rbind()`, a few milliseconds for
#' `N = 300`, `L = 20`, and nothing is cached. The function is pure and
#' consumes no random numbers.
#'
#' The function validates its input and raises an error before building any
#' output when
#' \itemize{
#'   \item `out` is not a `ppoly_result`;
#'   \item `out$truth` is `NULL`, because the run had no truth to compare
#'     against;
#'   \item `out$hit_pattern` or `out$hit_attr` is `NULL`, because the run used
#'     `curve = FALSE` and kept no per-item record;
#'   \item no item was administered, i.e. `max(out$n_steps) < 1`.
#' }
#'
#' @references
#' Gao, X., Wang, D., Cai, Y., & Tu, D. (2019). Cognitive diagnostic
#' computerized adaptive testing for polytomously scored items.
#' \emph{Journal of Classification}, 37(3), 709--729.
#' \doi{10.1007/s00357-019-09357-x}
#'
#' @seealso [ppoly_run()] for `truth` and `curve`; [ppoly_indices()] for the
#'   single test-level summary; [ppoly_score_accuracy()] for total-score
#'   recovery; [ppoly_stop_fixed()] for the fixed-length rule used below.
#' @family ppoly indices
#'
#' @examples
#' ## ---- 1) a fixed-length condition: one row per test length
#' Qc <- ppoly_gen_Qc(J = 10, K = 3, seed = 1)
#' cp <- ppoly_make_parms(Qc, quality = "HD", seed = 2)
#' bank <- ppoly_bank_from_parms(Qc, model = "GDINA", catprob.parm = cp)
#' d <- ppoly_gen_data(Qc, N = 60, model = "GDINA", catprob.parm = cp,
#'                     seed = 3)
#' out <- ppoly_run(bank, d$dat, selection = "PWKL",
#'                  termination = ppoly_stop_fixed(6), truth = d$attribute,
#'                  seed = 4)
#' cv <- ppoly_precision_curve(out)
#' cv                    # 6 rows, one per test length
#' ## PMR runs 0.333 0.633 0.767 0.867 0.883 0.900 with this seed
#' all(cv$n_at_length == 60)   # fixed length: everyone reached every length
#' cv$n_end              # 0 0 0 0 0 60: tests end only at length 6
#' ## the last row is exactly the test-level index
#' all.equal(c(cv$PMR[6], cv$AMR[6]),
#'           unname(ppoly_indices(out)[c("PMR", "AMR")]))
#'
#' ## ---- 2) a variable-length rule: the pool shrinks with the length
#' out_var <- ppoly_run(bank, d$dat, selection = "GDI",
#'                      termination = ppoly_stop_mdrm(t1 = 0.8,
#'                                                    max_length = 8),
#'                      truth = d$attribute, seed = 5)
#' cv_var <- ppoly_precision_curve(out_var)
#' cv_var$n_at_length    # 60 60 50 21 6 1 1
#' cv_var$n_end          # 0 10 29 15 5 0 1
#' sum(cv_var$n_end) == 60              # every test ends exactly once
#' all(diff(cv_var$n_at_length) <= 0)   # and nobody is counted twice
#' ## the last row is NOT the condition-level PMR: 1.00 versus about 0.82
#' c(last_row = cv_var$PMR[nrow(cv_var)],
#'   condition = unname(ppoly_indices(out_var)[["PMR"]]))
#'
#' \donttest{
#' ## ---- 3) the two prerequisites, and what happens without them
#' out_nt <- ppoly_run(bank, d$dat, termination = ppoly_stop_fixed(6),
#'                     seed = 6)
#' tryCatch(ppoly_precision_curve(out_nt),
#'          error = function(e) conditionMessage(e))
#'
#' out_nc <- ppoly_run(bank, d$dat, termination = ppoly_stop_fixed(6),
#'                     truth = d$attribute, curve = FALSE, seed = 7)
#' tryCatch(ppoly_precision_curve(out_nc),
#'          error = function(e) conditionMessage(e))
#' tryCatch(ppoly_precision_curve(list()),
#'          error = function(e) conditionMessage(e))
#' }
#' @export
ppoly_precision_curve <- function(out) {
  if (!inherits(out, "ppoly_result")) {
    .cdcat_abort("`out` must be a ppoly_result.")
  }
  if (is.null(out$truth)) {
    .cdcat_abort("No `truth` in the result; pass `truth = ` to `ppoly_run()`.")
  }
  if (is.null(out$hit_pattern) || is.null(out$hit_attr)) {
    .cdcat_abort("No per-item records; rerun with `curve = TRUE`.")
  }

  n_steps <- out$n_steps
  L <- if (length(n_steps)) max(n_steps) else 0L
  if (L < 1L) .cdcat_abort("No item was administered.")
  K <- ncol(out$est)

  rows <- vector("list", L)
  for (len in seq_len(L)) {
    idx <- which(n_steps >= len)
    rows[[len]] <- data.frame(
      test_length = len,
      n_at_length = length(idx),
      n_end       = sum(n_steps == len),
      PMR         = if (length(idx)) mean(out$hit_pattern[idx, len]) else NA_real_,
      AMR         = if (length(idx)) mean(out$hit_attr[idx, len]) / K else NA_real_,
      stringsAsFactors = FALSE
    )
  }
  do.call(rbind, rows)
}


#' Compute total-score recovery for one polytomous condition
#'
#' Compares two model-based total scores per examinee: the total the bank
#' predicts at the true attribute pattern and the total it predicts at the
#' estimated pattern. Both totals are summed over the **whole bank** from the
#' expected-score matrix `bank$esc`, so the index asks how closely the estimated
#' pattern reproduces a score, which is a different question from the pattern
#' and attribute match rates of [ppoly_indices()]: a wrong pattern can still
#' imply almost the same total. It works in the polytomous parametric CD-CAT
#' framework of Gao et al. (2019), needs a result that supplied `truth`, and
#' never re-estimates anything or consumes a random number. No numbered
#' equation is reproduced: each expected score is the standard mean of an
#' item's category response function, and a total sums those means over the
#' bank.
#'
#' The "true" side is model based, not the observed response: `truth` only
#' selects a column of `bank$esc`, so no response is read. That is the
#' deliberate contrast with the score accuracy of the polytomous nonparametric
#' module, which sums the observed responses over the items each examinee
#' actually answered.
#'
#' @param out A `ppoly_result`, typically the value of [ppoly_run()]. It must
#'   carry `truth`, the `N x K` 0/1 matrix of true patterns (`NULL` is refused,
#'   because there is nothing to compare against), and `est`, the `N x K`
#'   integer matrix of estimated patterns. Through `out$bank` it uses `esc`
#'   (the `J x 2^K` matrix of expected scores) and `patterns` (the `2^K x K`
#'   pattern table). The run does not need `curve = TRUE`, so a result built
#'   with `curve = FALSE` is accepted, and the realized test length is
#'   irrelevant. The result is not modified; `out` is the only argument and has
#'   no default. Any other class raises an error asking for a `ppoly_result`.
#'
#' @return A named numeric vector of length 6, always in this order; all values
#'   are stored as doubles, counts included, so compare them with `==` after
#'   rounding rather than with `identical()`:
#'   \describe{
#'     \item{`n`}{number of examinees, `N`; a whole number.}
#'     \item{`true_mean`}{mean expected total score at the true patterns, in
#'       score points, in `[0, sum(bank$max_score)]`.}
#'     \item{`est_mean`}{mean expected total score at the estimated patterns,
#'       on the same scale and therefore in the same range.}
#'     \item{`cor`}{Pearson correlation between the two totals, in `[-1, 1]`;
#'       `NA` when either total is constant, i.e. has zero standard deviation.}
#'     \item{`mae`}{mean absolute difference, in score points, `>= 0`.}
#'     \item{`rmse`}{root mean squared difference, in score points; always
#'       `>= mae`, and `|est_mean - true_mean| <= mae` by Jensen's inequality.}
#'   }
#'   The names are unique and the order is fixed. When `est` equals `truth` for
#'   every examinee, `mae` and `rmse` are exactly `0` and, provided the totals
#'   are not constant, `cor` is exactly `1`.
#'
#' @details
#' Let \eqn{\alpha_i} be the true pattern of examinee \eqn{i},
#' \eqn{\hat{\alpha}_i} the estimated one, \eqn{J} the bank size and
#' \eqn{m_j} the maximum score of item \eqn{j}. The expected score of item
#' \eqn{j} at pattern \eqn{\alpha} is the mean of its category response
#' function,
#' \deqn{E[X_j \mid \alpha] = \sum_{b=0}^{m_j} b \, P(X_j = b \mid \alpha),}
#' which is the entry `bank$esc[j, a]`, where row \eqn{a} of `bank$patterns`
#' equals \eqn{\alpha}. The two totals are
#' \deqn{T_i = \sum_{j=1}^{J} E[X_j \mid \alpha_i], \qquad
#'   \hat{T}_i = \sum_{j=1}^{J} E[X_j \mid \hat{\alpha}_i],}
#' and the returned values are `n`, the mean of each total, their Pearson
#' correlation, and the MAE and RMSE of \eqn{e_i = \hat{T}_i - T_i} over the
#' `N` examinees.
#'
#' \strong{Scope: the whole bank.} Both sums run over all `J` items, never over
#' the administered subset, and neither total is an observed score. This is the
#' deliberate difference from the score accuracy of the polytomous
#' nonparametric module, which sums the observed responses over the items an
#' examinee actually answered. Two consequences follow. First, `mae` and `rmse`
#' measure how far apart two patterns are *in score units*, not how well the
#' test predicted a response, so they are comparable across test lengths and
#' termination rules; the other definition is not, because its totals shrink
#' with the test length. Second, because the same expected-score matrix feeds
#' both sides, `esc` must be consistent with the model that generated the
#' responses; a bank whose `probs` came from a different calibration produces
#' numbers that look like accuracy but are not.
#'
#' \strong{Why the index can disagree with PMR.} A pattern that differs on an
#' attribute measured by few items can have almost the same expected total, so
#' a high `cor` and a small `mae` coexist with a moderate `PMR`. Report the two
#' together; neither implies the other.
#'
#' \strong{Degenerate cases.} `cor` is `NA` when either total is constant, for
#' example when every examinee has the same true pattern or when `est` is
#' replaced by `truth` and all totals coincide; the other five values are still
#' returned. With `N = 1` the guard that decides whether the correlation is
#' defined cannot be evaluated: `stats::sd()` returns `NA`, the `if` condition
#' becomes `NA`, and base R raises "missing value where TRUE/FALSE needed". Use
#' at least two examinees. After the two lookups the cost is `O(N * J)`, a few
#' milliseconds for `N = 300`, `J = 30`; the `esc` matrix itself is built once,
#' when the bank is constructed.
#'
#' The function validates its input and raises an error before any arithmetic
#' when
#' \itemize{
#'   \item `out` is not a `ppoly_result`;
#'   \item `out$truth` is `NULL`;
#'   \item a row of `out$truth` or `out$est` is not a row of `bank$patterns`,
#'     which can only happen for a hand-edited result ([ppoly_run()] checks the
#'     shape of `truth`, not that its entries are 0/1).
#' }
#'
#' @references
#' Gao, X., Wang, D., Cai, Y., & Tu, D. (2019). Cognitive diagnostic
#' computerized adaptive testing for polytomously scored items.
#' \emph{Journal of Classification}, 37(3), 709--729.
#' \doi{10.1007/s00357-019-09357-x}
#'
#' @seealso [ppoly_indices()] for PMR, AMR and the exposure indices;
#'   [ppoly_precision_curve()] for accuracy by test length; [ppoly_run()];
#'   [ppoly_bank()] for the `esc` matrix the index reads.
#' @family ppoly indices
#'
#' @examples
#' ## ---- 1) score recovery of a fixed-length PWKL condition
#' Qc <- ppoly_gen_Qc(J = 10, K = 3, seed = 1)
#' cp <- ppoly_make_parms(Qc, quality = "HD", seed = 2)
#' bank <- ppoly_bank_from_parms(Qc, model = "GDINA", catprob.parm = cp)
#' d <- ppoly_gen_data(Qc, N = 60, model = "GDINA", catprob.parm = cp,
#'                     seed = 3)
#' out <- ppoly_run(bank, d$dat, selection = "PWKL",
#'                  termination = ppoly_stop_fixed(6), truth = d$attribute,
#'                  seed = 4)
#' sa <- ppoly_score_accuracy(out)
#' round(sa, 3)      # n 60, cor 0.962, mae 0.418, rmse 1.497
#' sa[["true_mean"]] # 8.801: mean expected total over the whole bank
#' sa[["est_mean"]]  # 8.876: the estimated patterns score slightly higher
#' sum(bank$max_score)          # 20: the two totals live in [0, 20]
#'
#' ## ---- 2) total-score recovery and pattern recovery differ
#' pmr <- ppoly_indices(out)[["PMR"]]      # 0.900 with this seed
#' c(PMR = pmr, MAE = sa[["mae"]])
#' ## a wrong pattern can still imply almost the same total: PMR is 0.90
#' ## yet the mean absolute error is well under one score point
#' ## replacing the estimates by the truth drives both errors to exactly 0
#' out0 <- out
#' out0$est <- out0$truth
#' round(ppoly_score_accuracy(out0), 6)
#'
#' \donttest{
#' ## ---- 3) degenerate cases and the missing prerequisite
#' ## a constant true total makes the correlation undefined, not the rest
#' out_flat <- out
#' out_flat$truth[] <- 0L
#' is.na(ppoly_score_accuracy(out_flat)[["cor"]])   # TRUE
#'
#' ## without truth there is nothing to compare against
#' out_nt <- ppoly_run(bank, d$dat, termination = ppoly_stop_fixed(4),
#'                     seed = 5)
#' tryCatch(ppoly_score_accuracy(out_nt),
#'          error = function(e) conditionMessage(e))
#'
#' ## one examinee is not enough: the correlation guard needs an sd
#' one <- ppoly_run(bank, d$dat[1, , drop = FALSE],
#'                  termination = ppoly_stop_fixed(4),
#'                  truth = d$attribute[1, , drop = FALSE], seed = 6)
#' tryCatch(ppoly_score_accuracy(one),
#'          error = function(e) conditionMessage(e))
#' }
#' @export
ppoly_score_accuracy <- function(out) {
  if (!inherits(out, "ppoly_result")) {
    .cdcat_abort("`out` must be a ppoly_result.")
  }
  if (is.null(out$truth)) {
    .cdcat_abort("No `truth` in the result; cannot compute score-level accuracy.")
  }
  bank <- out$bank
  ## Expected-score matrix: J x 2^K
  esc <- bank$esc
  ## Pattern -> row index
  est_idx  <- .ppoly_rows_of(bank, out$est)
  true_idx <- .ppoly_rows_of(bank, out$truth)

  est_total  <- colSums(esc[, est_idx,  drop = FALSE])
  true_total <- colSums(esc[, true_idx, drop = FALSE])
  err <- est_total - true_total

  c(n         = length(err),
    true_mean = mean(true_total),
    est_mean  = mean(est_total),
    cor       = if (stats::sd(est_total) > 0 && stats::sd(true_total) > 0)
                  stats::cor(est_total, true_total) else NA_real_,
    mae       = mean(abs(err)),
    rmse      = sqrt(mean(err^2)))
}


# -----------------------------------------------------------------------------

#' Map every row of a pattern matrix to its row in `bank$patterns`
#' @noRd
.ppoly_rows_of <- function(bank, mat) {
  key   <- .cdcat_pattern_key(bank$patterns)
  mkey  <- .cdcat_pattern_key(unname(mat))
  idx   <- match(mkey, key)
  if (anyNA(idx)) {
    .cdcat_abort("Some patterns are not in the bank.")
  }
  idx
}
