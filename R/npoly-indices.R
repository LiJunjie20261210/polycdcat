# =============================================================================
#                      test-level indices for npoly
# -----------------------------------------------------------------------------
#
#   n, items, test_length_mean, test_length_sd,
#   exposure_max, exposure_mean, over_02, unused_items,
#   TOR, chi2, PMR, AMR, ACCR1..ACCRk
#
#
# =============================================================================


#' Compute the test-level indices of one npoly CAT condition
#'
#' Collapses an [npoly_run()] result into the single named numeric vector that a
#' simulation study reports per condition: sample size and test length, four
#' exposure diagnostics, the test overlap rate, a usage-balance statistic and --
#' when true attributes are known -- pattern and attribute accuracy. It works in
#' the nonparametric polytomous framework of Li et al. (2023) and reads only
#' `est`, `truth`, `administered` and `test_length`, so nothing is re-estimated,
#' no per-item record is needed and no random number is consumed.
#'
#' Accuracy keys are appended only when the result carries `truth`; a condition
#' run without truth yields the ten design and exposure indices and nothing
#' else. Exposure is defined over the whole bank, so the exposure indices are
#' comparable only across conditions that share both the bank and the test
#' length.
#'
#' @param out An `npoly_result`, typically the value of [npoly_run()]. Of its
#'   fields only `est` (the `N x K` integer matrix of estimated patterns),
#'   `administered` (list of length `N`), `test_length` (integer vector of
#'   length `N`) and `truth` (an `N x K` 0/1 matrix, or `NULL`) are read, so a
#'   result produced with `curve = FALSE` is accepted here; only
#'   [npoly_precision_curve()] needs the per-item records. Any other object
#'   raises an error asking for an `npoly_result`.
#' @param over Exposure-rate threshold that defines the `over_XX` count. A
#'   single number, normally in `(0, 1)`; the default `0.2` flags every item
#'   whose exposure rate exceeds 0.2, i.e. every item administered to more than
#'   20 percent of the examinees. The comparison is strict (`r_j > over`), so an
#'   item sitting exactly on the threshold is not counted. The value is not
#'   validated and is used nowhere else: it only renames one element of the
#'   result, `over_02` at the default and `over_` plus the threshold in whole
#'   percent otherwise (`over = 0.1` gives `over_10`, `over = 0.3` gives
#'   `over_30`). The percent is formatted with a minimum width of two digits,
#'   so a small threshold can collide with the default label (`over = 0.02`
#'   also gives `over_02`): read the element, not the label, when `over` is
#'   unusual.
#'
#' @return A named numeric vector. Without `truth` it has 10 elements; with
#'   `truth` it has `12 + K`, because `PMR`, `AMR` and `ACCR1`...`ACCRK` are
#'   appended in that order. Names are unique and the order is fixed. Counts are
#'   stored as doubles (it is one numeric vector), so compare them with `==`
#'   rather than `identical()`.
#'   \describe{
#'     \item{`n`}{number of examinees, `N`; a whole number.}
#'     \item{`items`}{number of items in the bank, `J`.}
#'     \item{`test_length_mean`}{mean of `out$test_length`, written `L` below.}
#'     \item{`test_length_sd`}{sample standard deviation of the test lengths
#'       (denominator `N - 1`); exactly `0` when `N = 1`, never `NA`.}
#'     \item{`exposure_max`}{largest exposure rate, `max_j r_j`, in `[0, 1]`.}
#'     \item{`exposure_mean`}{mean exposure rate; identical to `L / J`, because
#'       the exposure rates sum to the total number of administrations.}
#'     \item{`over_02`}{number of items whose exposure rate exceeds `over`; the
#'       name becomes `over_XX` when `over` is not 0.2.}
#'     \item{`unused_items`}{number of items never administered, i.e. with
#'       `r_j = 0`.}
#'     \item{`TOR`}{test overlap rate, the approximation
#'       `(J / L) * var(r) + L / J`; `NA` when `J < 2 * L`. Unlike a real
#'       probability it is not bounded by 1: with very few examinees and short
#'       tests it can exceed 1.}
#'     \item{`chi2`}{item-usage balance statistic on exposure rates; `NA` when
#'       `L = 0` (nothing was administered).}
#'     \item{`PMR`}{pattern match rate: share of examinees whose estimated
#'       pattern equals the true one. Only when `truth` was supplied.}
#'     \item{`AMR`}{attribute match rate: share of correct cells over all
#'       `N * K` cells. Only when `truth` was supplied.}
#'     \item{`ACCR1`...`ACCRK`}{per-attribute match rates, `ACCRk` for attribute
#'       `k`. Only when `truth` was supplied; `AMR` is their mean.}
#'   }
#'
#' @details
#' \strong{Exposure.} With `A_i` the set of items administered to examinee `i`,
#' \deqn{r_j = \frac{1}{N} \sum_{i=1}^{N} I(j \in A_i)}
#' where \eqn{I(\cdot)} is one when its argument is true and zero otherwise.
#' So \eqn{r_j} is the share of *examinees* who saw item \eqn{j}, not the share
#' of administrations. Averaging over items and exchanging the two sums gives
#' \deqn{\bar{r} = \frac{1}{J} \sum_{j=1}^{J} r_j = \frac{\bar{L}}{J},}
#' the identity the first example checks: with equal test length, perfect
#' balance would give every item exactly `L / J`, and `exposure_mean` can never
#' drift away from it however unbalanced the bank is.
#'
#' \strong{Test overlap.} Only the approximation is reported:
#' \deqn{TOR = \frac{J}{\bar{L}} S_r^2 + \frac{\bar{L}}{J},}
#' with \eqn{S_r^2} the sample variance of the `J` exposure rates (denominator
#' `J - 1`). It is a property of the bank, not of a pair of examinees, and it
#' must not be replaced by `sum(r^2)`: that is the mean squared exposure and
#' answers a different question. The exact pairwise version needs the joint
#' administration frequencies and is not implemented. When fewer than `2 * L`
#' items are available the variance of the exposure rates carries too little
#' information, so `TOR` is `NA` rather than misleading. The approximation is a
#' variance extrapolation, not a probability, so it has no upper bound of 1: one
#' examinee taking 4 of 12 items already gives about 1.06.
#'
#' \strong{Usage balance.} The statistic is
#' \deqn{\chi^2 = \sum_{j=1}^{J} \frac{(r_j - \bar{r})^2}{\bar{r}}.}
#' No distributional claim is attached: it ranks conditions (smaller is more
#' even), it is not a p-value. It must be computed on rates; on raw usage counts
#' every term is `N` times too large. When `L = 0` the denominator vanishes and
#' it is `NA`.
#'
#' \strong{Accuracy.} With \eqn{\hat{\alpha}_i} the estimated and
#' \eqn{\alpha_i} the true pattern,
#' \deqn{PMR = \frac{1}{N} \sum_{i=1}^{N} I(\hat{\alpha}_i = \alpha_i),}
#' \deqn{AMR = \frac{1}{NK} \sum_{i=1}^{N} \sum_{k=1}^{K}
#'   I(\hat{\alpha}_{ik} = \alpha_{ik}),}
#' and `ACCRk` is the sum over `i` for one attribute divided by `N`. All three
#' lie in `[0, 1]` and `PMR <= AMR`, since a pattern can only be right when all
#' `K` attributes are. They are never `NA`: [npoly_run()] refuses a `truth` of
#' the wrong shape, and `truth` is either present with all `N` rows or `NULL`.
#'
#' \strong{Cost.} One `tabulate()` over `N * L` item indices, `O(N * K)` logical
#' comparisons and `O(J)` reductions: negligible next to the run that produced
#' `out`. The function is pure, so calling it twice on the same result returns
#' identical values.
#'
#' @references
#' Li, J., Zheng, H., Kang, C., & Zeng, L. (2023). An efficient non-parametric
#' item selection method for polytomous scoring CD-CAT. \emph{CE-JEME}, 4(4),
#' Article 5. \doi{10.59863/INDP7038}
#'
#' @seealso [npoly_run()] for the result summarized here;
#'   [npoly_precision_curve()] for the same accuracy as a function of test
#'   length; [npoly_score_accuracy()] for total-score recovery;
#'   [npoly_stop_fixed()] for the fixed-length rule used below.
#' @family npoly indices
#'
#' @examples
#' ## ---- 1) one fixed-length condition, read the vector back as a table
#' Qc   <- npoly_gen_Qc(J = 12, K = 3, seed = 1)
#' d    <- npoly_gen_data(Qc, N = 60, model = "DINA", gs.parm = c(0.15, 0.15),
#'                        seed = 2)
#' bank <- npoly_bank(Qc)
#' out  <- npoly_run(bank, d$dat, termination = npoly_stop_fixed(6),
#'                   truth = d$attribute, seed = 3)
#' idx  <- npoly_indices(out)
#' length(idx)              # 10 design/exposure keys + 2 + K accuracy keys
#' names(idx)
#' round(idx[c("test_length_mean", "exposure_max", "exposure_mean", "TOR",
#'             "PMR", "AMR")], 3)   # 6.000 0.750 0.500 0.553 0.667 0.883
#' ## exposure_mean is not free: it always equals mean length / bank size
#' all.equal(unname(idx[["exposure_mean"]]),
#'           unname(idx[["test_length_mean"]] / idx[["items"]]))
#'
#' ## ---- 2) a non-default threshold and a variable-length condition
#' idx_50 <- npoly_indices(out, over = 0.5)
#' names(idx_50)[7]        # the exposure key follows the threshold: over_50
#' c(default = idx[["over_02"]], strict = idx_50[["over_50"]])   # 12, 5
#' ## a stricter threshold can only lower the count
#' idx_50[["over_50"]] <= idx[["over_02"]]
#'
#' out_var <- npoly_run(bank, d$dat,
#'                      termination = npoly_stop_mdrm(t1 = 0.85, max_length = 8),
#'                      truth = d$attribute, seed = 4)
#' range(out_var$test_length)             # 4 8: the rule varies the length
#' round(npoly_indices(out_var)[c("test_length_mean", "test_length_sd",
#'                                "unused_items", "TOR")], 3)   # 7.00 1.34 0 0.62
#'
#' \donttest{
#' ## ---- 3) edge cases: no truth, one examinee, a wrong class
#' out_nt <- npoly_run(bank, d$dat, termination = npoly_stop_fixed(6), seed = 5)
#' length(npoly_indices(out_nt))    # 10: PMR / AMR / ACCR need `truth`
#'
#' one <- npoly_run(bank, d$dat[1, , drop = FALSE],
#'                  termination = npoly_stop_fixed(4), seed = 6)
#' npoly_indices(one)[c("n", "test_length_sd")]   # n = 1, sd defined as 0
#'
#' tryCatch(npoly_indices(unclass(out)),
#'          error = function(e) conditionMessage(e))
#' }
#' @export
npoly_indices <- function(out, over = 0.2) {
  ## Only `est`, `administered`, `test_length`, `truth` and `bank$J` are read.
  ## The per-item curve records are not needed, so a run made with
  ## `curve = FALSE` is accepted here; only npoly_precision_curve() needs them.
  if (!inherits(out, "npoly_result")) {
    .cdcat_abort("`out` must be an npoly_result.")
  }
  ## ---- design and exposure indices ----
  ## N comes from `est`, the matrix every accuracy key is built from; it must
  ## agree with length(out$administered) for a valid result.
  N <- nrow(out$est)
  J <- out$bank$J

  ## Usage over all N tests: unlist() flattens the per-examinee item lists,
  ## and tabulate() counts them into a length-J integer vector without names,
  ## so item position order is preserved and never-used items get 0.
  usage <- tabulate(unlist(out$administered), nbins = J)
  ## Exposure rate r_j is the share of EXAMINEES who saw item j, not the share
  ## of administrations: divide by N, never by sum(test_length).
  er    <- usage / N
  ## Mean test length drives both TOR and chi2. With equal lengths the mean
  ## exposure is exactly L / J, an identity the details rely on.
  L     <- mean(out$test_length)

  ## The exposure count's element name follows the threshold. all.equal()
  ## tolerates the floating representation of 0.2, and %02d keeps the
  ## historical `over_02` label for the default.
  over_nm <- if (isTRUE(all.equal(over, 0.2))) "over_02" else
    sprintf("over_%02d", as.integer(round(over * 100)))

  idx <- c(
    ## One named numeric vector per condition. `over_ph` is only a placeholder:
    ## names cannot be computed per element inside c(), so it is renamed below.
    ## Counts end up as doubles because c() unifies the vector to double.
    n                = N,
    items            = J,
    test_length_mean = L,
    ## sd() is NA for one examinee; the index contract is 0, never NA
    test_length_sd   = if (N > 1L) stats::sd(out$test_length) else 0,
    ## largest exposure rate over the J items: the most over-exposed item
    exposure_max     = max(er),
    ## equals L / J by construction, so it carries no extra information
    exposure_mean    = mean(er),
    ## strict >: an item exactly at the threshold is not counted
    over_ph          = sum(er > over),
    ## items with zero administrations were never seen by anyone
    unused_items     = sum(usage == 0L),
    ## approximation, not a probability; NA when the bank is too small
    TOR              = .npoly_tor(er, L, J, N),
    ## usage balance on rates; NA when L = 0, since the denominator vanishes
    chi2             = .npoly_chi2(er, L, J)
  )
  ## Replace the placeholder name now that the threshold label is known.
  names(idx)[names(idx) == "over_ph"] <- over_nm

  ## ---- accuracy indices, only when the run carried true patterns ----
  if (!is.null(out$truth)) {
    ## A pattern is correct only when all K cells match: rowSums() counts the
    ## matching cells, so compare with K = ncol(est).
    ok_pat <- rowSums(out$est == out$truth) == ncol(out$est)
    ## Cellwise 0/1 hit matrix, reused for AMR and the per-attribute rates.
    ok_att <- out$est == out$truth
    ## Each column mean divides that attribute's hit count by N.
    accr <- colMeans(ok_att)
    names(accr) <- paste0("ACCR", seq_along(accr))
    ## Accuracy keys are appended after the ten design keys, in this order:
    ## PMR, AMR, then ACCR1..ACCRK.
    idx <- c(idx,
             PMR = mean(ok_pat),
             AMR = mean(ok_att),
             accr)
  }
  ## Plain named numeric vector; no class attribute is attached.
  idx
}


#' Summarize pattern and attribute accuracy by test length
#'
#' Turns the per-item hit records of an [npoly_run()] result into one row per
#' test length, so that accuracy can be read as a function of how many items
#' were administered instead of as the single number [npoly_indices()] reports.
#' It needs a result run with `truth` and `curve = TRUE` (the default) and does
#' no estimation of its own.
#'
#' The curve is a "reached length" summary, not a per-item one: the row for
#' length \eqn{\ell} pools every examinee whose test had at least \eqn{\ell}
#' items, and `n_at_length` says how many that was. That is the only fair way to read a variable-length
#' condition, where the later rows rest on fewer and longer tests.
#'
#' @param out An `npoly_result` from [npoly_run()]. It must carry `truth` (the
#'   `N x K` 0/1 matrix of true patterns; `NULL` is refused, because PMR and
#'   AMR are undefined without it) and the per-item records `hit_pattern` (an
#'   `N x Lmax` logical matrix) and `hit_attr` (an `N x Lmax` integer matrix,
#'   the number of attributes already correct). Those two records exist unless
#'   the run used `curve = FALSE`, in which case the function raises an error
#'   naming that argument. A result of another class is refused as well.
#'
#' @return A data frame with `L = max(out$test_length)` rows, one per test
#'   length, in increasing order, with `stringsAsFactors = FALSE`:
#'   \describe{
#'     \item{`test_length`}{integer, the length being summarized, `1..L`.}
#'     \item{`n_at_length`}{integer, number of examinees whose test had at least
#'       `test_length` items; `N` in the first row and non-increasing down the
#'       table.}
#'     \item{`n_end`}{integer, number of examinees whose test ended exactly at
#'       `test_length`; the column sums to `N`, and in a fixed-length design it
#'       is `0` everywhere except the last row.}
#'     \item{`PMR`}{numeric in `[0, 1]`: share of the `n_at_length` examinees
#'       whose pattern estimate after `test_length` items is already correct;
#'       `NA` when no examinee reached that length.}
#'     \item{`AMR`}{numeric in `[0, 1]`: the mean number of correct attributes
#'       after `test_length` items over the same examinees, divided by `K`;
#'       `NA` like `PMR`.}
#'   }
#'
#' @details
#' Write \eqn{h_{i\ell}} for the entry of `hit_pattern` in row \eqn{i} and
#' column \eqn{\ell}, \eqn{a_{i\ell}} for the same entry of `hit_attr`, and
#' \eqn{L_i} for `out$test_length[i]`. With \eqn{S_\ell} the set of examinees
#' with \eqn{L_i \ge \ell},
#' \deqn{PMR_\ell = \frac{1}{|S_\ell|} \sum_{i \in S_\ell} h_{i\ell},}
#' \deqn{AMR_\ell = \frac{1}{K |S_\ell|} \sum_{i \in S_\ell} a_{i\ell},}
#' `n_at_length` is \eqn{|S_\ell|}, and `n_end` counts the examinees with
#' \eqn{L_i = \ell}.
#'
#' \strong{The two hit matrices are cumulative.} After every administered item,
#' [npoly_run()] stores whether the pattern estimate *at that point* already
#' equals the truth, and how many attributes do. So the row for \eqn{\ell}
#' means "accuracy after \eqn{\ell} items", not "accuracy of item \eqn{\ell}",
#' and because the set \eqn{S_\ell} shrinks, a fall from one row to the next
#' mixes the extra item with a different set of examinees. The curve need not
#' be monotone.
#'
#' \strong{Reading the two ends.} In a fixed-length design every examinee
#' reaches every length: `n_at_length` is `N` throughout and the last row
#' reproduces the `PMR` and `AMR` of [npoly_indices()] exactly. In a
#' variable-length design only the last row pools the longest tests, so it does
#' *not* equal the test-level index, which averages every examinee at their own
#' length. The two must not be substituted for each other.
#'
#' \strong{Edge cases and cost.} When no item was administered at all (`L = 0`)
#' the function raises an error instead of returning a zero-row table. The cost
#' is `O(N * L)`: two reductions per length plus one small data frame per row
#' before `rbind()`, under a millisecond for `N = 300`, `L = 20`. No RNG is
#' consumed.
#'
#' @references
#' Li, J., Zheng, H., Kang, C., & Zeng, L. (2023). An efficient non-parametric
#' item selection method for polytomous scoring CD-CAT. \emph{CE-JEME}, 4(4),
#' Article 5. \doi{10.59863/INDP7038}
#'
#' @seealso [npoly_run()] for `truth` and `curve`; [npoly_indices()] for the
#'   test-level summary; [npoly_score_accuracy()] for total-score recovery;
#'   [npoly_stop_mdrm()] for the variable-length rule used below.
#' @family npoly indices
#'
#' @examples
#' ## ---- 1) a fixed-length condition: one row per test length
#' Qc   <- npoly_gen_Qc(J = 12, K = 3, seed = 1)
#' d    <- npoly_gen_data(Qc, N = 60, model = "DINA", gs.parm = c(0.15, 0.15),
#'                        seed = 2)
#' bank <- npoly_bank(Qc)
#' out  <- npoly_run(bank, d$dat, termination = npoly_stop_fixed(6),
#'                   truth = d$attribute, seed = 3)
#' cv <- npoly_precision_curve(out)
#' cv                        # 6 rows: one per test length
#' ## PMR goes 0.27, 0.55, 0.50, 0.53, 0.67, 0.67: the curve is not monotone
#' all(cv$n_at_length == 60) # fixed length: everyone reached every length
#' cv$n_end                  # 0 0 0 0 0 60: tests end only in row 6
#' ## with a fixed length the last row is the test-level PMR / AMR
#' all.equal(c(cv$PMR[6], cv$AMR[6]),
#'           unname(npoly_indices(out)[c("PMR", "AMR")]))
#'
#' ## ---- 2) a variable-length rule: the curve shows who is still tested
#' out_var <- npoly_run(bank, d$dat,
#'                      termination = npoly_stop_mdrm(t1 = 0.85, max_length = 8),
#'                      truth = d$attribute, seed = 4)
#' cv_var <- npoly_precision_curve(out_var)
#' cv_var                 # n_at_length shrinks: 60, 60, 60, 60, 59, 45, 40, 36
#' sum(cv_var$n_end) == 60              # everyone ends exactly once
#' all(diff(cv_var$n_at_length) <= 0)   # and nobody is counted twice
#'
#' \donttest{
#' ## ---- 3) the two prerequisites, and what happens without them
#' out_nt <- npoly_run(bank, d$dat, termination = npoly_stop_fixed(6), seed = 5)
#' tryCatch(npoly_precision_curve(out_nt),
#'          error = function(e) conditionMessage(e))
#'
#' out_nc <- npoly_run(bank, d$dat, termination = npoly_stop_fixed(6),
#'                     truth = d$attribute, curve = FALSE, seed = 6)
#' tryCatch(npoly_precision_curve(out_nc),
#'          error = function(e) conditionMessage(e))
#' }
#' @export
npoly_precision_curve <- function(out) {
  ## Two prerequisites beyond the class: truth supplies the hit records and
  ## the curve option must have stored them. The checks name the missing one.
  if (!inherits(out, "npoly_result")) {
    .cdcat_abort("`out` must be an npoly_result.")
  }
  if (is.null(out$truth)) {
    .cdcat_abort("The result has no `truth`, so PMR / AMR cannot be computed.")
  }
  if (is.null(out$hit_pattern) || is.null(out$hit_attr)) {
    .cdcat_abort("The result has no per-item records (was `curve = FALSE`?).")
  }
  ## n_steps is npoly_run()'s alias of test_length; L is the longest test
  ## actually administered, i.e. the number of valid curve rows.
  n_steps <- out$n_steps
  L <- if (length(n_steps)) max(n_steps) else 0L
  ## A zero-length run would give a zero-row table, which reads worse than an
  ## explicit error.
  if (L < 1L) .cdcat_abort("No item was administered.")
  ## K converts hit_attr, a count of correct attributes, into a proportion.
  K <- ncol(out$est)

  ## ---- one row per reached test length ----
  ## One data frame per length, rbind()ed at the end: the columns mix integer
  ## counts and double proportions, so small frames are clearer than a matrix
  ## and need no column bookkeeping.
  rows <- vector("list", L)
  ## Every len in 1..L is reached by at least one examinee (whoever has that
  ## test length reaches all shorter ones), so the table has no all-NA row.
  for (len in seq_len(L)) {
    ## "Reached length" summary: every examinee with at least `len` items
    ## contributes the record at column `len`, not their final record. That is
    ## what makes rows comparable in a variable-length design.
    idx <- which(n_steps >= len)
    rows[[len]] <- data.frame(
      test_length = len,
      ## non-increasing down the table: the set S_len only shrinks
      n_at_length = length(idx),
      ## tests that ended exactly here; these counts sum to N
      n_end       = sum(n_steps == len),
      ## hit_pattern[i, len] is cumulative: accuracy after `len` items
      PMR         = if (length(idx)) mean(out$hit_pattern[idx, len]) else NA_real_,
      ## mean correct attributes on the same examinees, divided by K
      AMR         = if (length(idx)) mean(out$hit_attr[idx, len]) / K else NA_real_,
      stringsAsFactors = FALSE
    )
  }
  ## L >= 1, so rows is never NULL; rbind() gives the final row-major table.
  do.call(rbind, rows)
}


#' Compute total-score recovery for one npoly condition
#'
#' Compares two totals per examinee: the observed score over the items that
#' examinee actually answered, and the score the same items would give at the
#' estimated attribute pattern. The second total is read off the bank's ideal
#' scores, so the index asks how well an adaptive test recovers a *score*, which
#' is a different question from the pattern and attribute match rates of
#' [npoly_indices()]: a wrong pattern can still reproduce the total.
#'
#' The reference matrix follows the item-selection method: `bank$esc` (expected
#' scores from the calibrated weighted ideal response) for `GMD_NDI`, and
#' `bank$irp` (the sequential ideal scores) for `MD_NDI` and `RANDOM`. The
#' computation therefore stays inside the nonparametric polytomous framework of
#' Li et al. (2023) and never calibrates anything itself. The result must come
#' from a run that supplied `truth`; the true patterns are not used in the
#' arithmetic, only as the marker of a simulation condition.
#'
#' @param out An `npoly_result` from [npoly_run()]. It must contain `truth` (the
#'   `N x K` 0/1 matrix of true patterns): those patterns are not used in the
#'   arithmetic, but their presence marks the condition as a simulation
#'   condition whose accuracy may be reported, so a result without them is
#'   refused. It must also describe at least two examinees (`N >= 2`), because
#'   the correlation guard is undefined for a single one. `out$selection`
#'   selects the reference matrix, `out$bank` supplies it, and `administered`,
#'   `responses` and `est` give the two totals. A result of another class is
#'   refused.
#'
#' @return A named numeric vector of six values, always in this order:
#'   \describe{
#'     \item{`n`}{number of examinees, `N`; a whole number.}
#'     \item{`true_mean`}{mean observed total score over the administered items,
#'       in score points, between `0` and the sum of `max_score` over those
#'       items.}
#'     \item{`est_mean`}{mean predicted total score at the estimated patterns,
#'       on the same items and therefore the same range.}
#'     \item{`cor`}{Pearson correlation between the two totals, in `[-1, 1]`;
#'       `NA` when either total is constant, i.e. has zero standard deviation.}
#'     \item{`mae`}{mean absolute difference, in score points, `>= 0`.}
#'     \item{`rmse`}{root mean squared difference, in score points; always
#'       `>= mae`.}
#'   }
#'
#' @details
#' Let \eqn{A_i} be the items administered to examinee \eqn{i}, \eqn{X_{ij}}
#' the observed score, \eqn{\hat{\alpha}_i} the estimated pattern and
#' \eqn{\eta^{*}_{j}(\alpha)} the reference ideal score of item \eqn{j} at
#' pattern \eqn{\alpha} (`irp` or `esc`). The two totals are
#' \deqn{T_i = \sum_{j \in A_i} X_{ij}, \qquad
#'   \hat{T}_i = \sum_{j \in A_i} \eta^{*}_{j}(\hat{\alpha}_i),}
#' and the returned values are `n`, the mean of each total, their correlation,
#' and the MAE and RMSE of \eqn{e_i = \hat{T}_i - T_i} over the `N` examinees.
#'
#' \strong{Scope: administered items only.} Both sums run over \eqn{A_i}, never
#' over the whole bank. This is the deliberate difference from
#' the parametric module's score accuracy, which scores the *whole* bank from an
#' expected-score matrix and compares the estimated pattern with the true one; here the true
#' side is the observed response and the estimated side is a prediction for the
#' same items. The numbers therefore depend on the adaptive design (test length,
#' selection rule) as much as on the estimates, and totals from two conditions
#' with different mean lengths are not comparable on the raw scale: divide `mae`
#' and `rmse` by the mean test length, or report the pattern-level indices of
#' [npoly_indices()] as well.
#'
#' \strong{Why the reference follows the selection method.} `MD_NDI` and
#' `RANDOM` rank items through the 0/1 conjunctive ideal scores, so their
#' predicted total must use `irp`. `GMD_NDI` ranks items through the calibrated
#' weighted ideal response, whose score scale is `esc` (column sums of `eta_w`,
#' continuous in `[0, m_j]`). Mixing the two would put the two totals on
#' different scales and inflate `mae` for reasons unrelated to accuracy. If
#' `out$selection` is `GMD_NDI` while `out$bank$esc` is `NULL` -- only possible
#' for a hand-edited result, since [npoly_run()] refuses to run `GMD_NDI` on an
#' uncalibrated bank -- an error says so.
#'
#' \strong{Degenerate cases.} `cor` is `NA` when either total is constant; the
#' other five values are still returned. A zero-length test cannot come out of
#' [npoly_run()], which always administers a first item, but a result with
#' `N = 1` cannot be summarized here: the guard that decides whether the
#' correlation is defined cannot be evaluated, so use at least two examinees.
#'
#' @references
#' Li, J., Zheng, H., Kang, C., & Zeng, L. (2023). An efficient non-parametric
#' item selection method for polytomous scoring CD-CAT. \emph{CE-JEME}, 4(4),
#' Article 5. \doi{10.59863/INDP7038}
#'
#' @seealso [npoly_indices()] for PMR, AMR and the exposure indices;
#'   [npoly_precision_curve()] for accuracy by test length; [npoly_run()];
#'   [npoly_calibrate()] for the `esc` that `GMD_NDI` needs.
#' @family npoly indices
#'
#' @examples
#' ## ---- 1) score recovery of a fixed-length MD_NDI condition
#' Qc   <- npoly_gen_Qc(J = 12, K = 3, seed = 1)
#' d    <- npoly_gen_data(Qc, N = 60, model = "DINA", gs.parm = c(0.15, 0.15),
#'                        seed = 2)
#' bank <- npoly_bank(Qc)
#' out  <- npoly_run(bank, d$dat, termination = npoly_stop_fixed(6),
#'                   truth = d$attribute, seed = 3)
#' sa <- npoly_score_accuracy(out)
#' round(sa, 3)               # n 60, cor 0.920, mae 1.133, rmse 1.549
#' sa[["true_mean"]]          # 5.417: mean observed total over 6 items
#' sa[["est_mean"]]           # 5.517: the predicted total is slightly higher
#'
#' ## ---- 2) score recovery and pattern recovery answer different questions
#' idx <- npoly_indices(out)
#' c(PMR = idx[["PMR"]], AMR = idx[["AMR"]], MAE = sa[["mae"]])
#' ## a pattern is right only when all K attributes are, so PMR <= AMR
#' idx[["PMR"]] <= idx[["AMR"]]
#'
#' \donttest{
#' ## ---- 3) the reference matrix follows the selection method
#' cal    <- npoly_calibrate(d$dat, Qc)          # GMD_NDI needs eta_w
#' out_gm <- npoly_run(cal, d$dat, selection = "GMD_NDI",
#'                     termination = npoly_stop_fixed(6),
#'                     truth = d$attribute, seed = 4)
#' round(npoly_score_accuracy(out_gm), 3)        # uses esc, not irp
#'
#' ## without truth the index is refused
#' out_nt <- npoly_run(bank, d$dat, termination = npoly_stop_fixed(4), seed = 5)
#' tryCatch(npoly_score_accuracy(out_nt),
#'          error = function(e) conditionMessage(e))
#' ## one examinee is not enough: the correlation would be undefined
#' one <- npoly_run(bank, d$dat[1, , drop = FALSE],
#'                  termination = npoly_stop_fixed(4),
#'                  truth = d$attribute[1, , drop = FALSE], seed = 6)
#' inherits(try(npoly_score_accuracy(one), silent = TRUE), "try-error")   # TRUE
#' }
#' @export
npoly_score_accuracy <- function(out) {
  ## `truth` is required as the marker of a simulation condition, even though
  ## the true patterns themselves are not used in any of the arithmetic.
  if (!inherits(out, "npoly_result")) {
    .cdcat_abort("`out` must be an npoly_result.")
  }
  if (is.null(out$truth)) {
    .cdcat_abort("The result has no `truth`.")
  }
  bank <- out$bank
  ## ---- observed total over the administered items ----
  ## total observed score of the administered items (true score)
  ## responses[[i]] holds only the items of administered[[i]], in the same
  ## order, so its sum is the score over A_i, not over the whole bank.
  true_total <- vapply(seq_len(nrow(out$est)), function(i)
    sum(out$responses[[i]]), numeric(1))

  ## ---- predicted total at the estimated pattern ----
  ## estimated total score: matched to the item selection method
  ## GMD_NDI ranks through the calibrated weighted response (esc), continuous
  ## in [0, m_j]; MD_NDI and RANDOM rank through the 0/1 ideal scores (irp).
  ## The predicted total must use the same scale as the selection rule.
  ref <- if (identical(toupper(out$selection), "GMD_NDI")) {
    if (is.null(bank$esc)) {
      .cdcat_abort("GMD_NDI score accuracy requires `esc`; run the calibration first.")
    }
    bank$esc
  } else {
    bank$irp
  }
  ## Map each estimated pattern to its column of ref; bank$patterns is the
  ## authority for that column order.
  est_idx <- .npoly_rows_of(bank, out$est)
  ## ref[administered[[i]], est_idx[i]] is two-vector matrix indexing: the
  ## rows are the answered items and the single column index is recycled down
  ## them, giving one ideal score per answered item.
  est_total <- vapply(seq_len(nrow(out$est)), function(i)
    sum(ref[out$administered[[i]], est_idx[i]]), numeric(1))

  ## ---- comparison ----
  ## Signed errors are predicted minus observed; a positive mean error means
  ## the estimated pattern over-predicts the total.
  err <- est_total - true_total
  ## Six keys, fixed order. Correlation needs both sides to vary: sd() == 0
  ## would make cor() NA with a warning, so it is replaced by an explicit NA.
  c(n         = length(err),
    true_mean = mean(true_total),
    est_mean  = mean(est_total),
    cor       = if (stats::sd(est_total) > 0 && stats::sd(true_total) > 0)
                  stats::cor(est_total, true_total) else NA_real_,
    ## same units as the totals; rmse >= mae always
    mae       = mean(abs(err)),
    rmse      = sqrt(mean(err^2)))
}


# -----------------------------------------------------------------------------

#' Test overlap rate (approximation)
#' @noRd
.npoly_tor <- function(er, L, J, N) {
  ## S_r^2 is the **across-item** variance of exposure rates: needs only J >= 2, independent of N
  ## Fewer than 2L items leave the J rates too little information about how
  ## often two tests share an item, so the approximation is withheld as NA.
  if (J < 2L) return(NA_real_)
  ## J / L rescales the across-item variance (denominator J - 1) to a per-pair
  ## overlap; L / J is the overlap expected under perfect balance.
  (J / L) * stats::var(er) + L / J
}


#' Chi-square of exposure rates
#' @noRd
.npoly_chi2 <- function(er, L, J) {
  ## Under perfect balance every item has rate L / J, which is also the mean
  ## of er; using L / J avoids a second reduction over the rates.
  rbar <- L / J
  ## rbar = 0 means nothing was administered: the statistic is undefined, not
  ## zero, because its denominator would vanish.
  if (rbar <= 0) return(NA_real_)
  ## Sum of squared relative deviations over the J items; smaller is flatter.
  sum((er - rbar)^2 / rbar)
}


#' Map every row of a pattern matrix to its row in `bank$patterns`
#' @noRd
.npoly_rows_of <- function(bank, mat) {
  ## bank$patterns is the 2^K x K authority for the column order of irp and
  ## esc, so every pattern is located by its row in that table. Collapsing
  ## rows to strings lets one match() handle all patterns at once.
  key  <- .cdcat_pattern_key(bank$patterns)
  mkey <- .cdcat_pattern_key(unname(mat))
  idx  <- match(mkey, key)
  ## est comes from the same table, so a miss means a malformed result or a
  ## pattern of the wrong width; fail loudly instead of indexing with NA.
  if (anyNA(idx)) {
    .cdcat_abort("Some patterns are not in the bank's pattern table.")
  }
  idx
}
