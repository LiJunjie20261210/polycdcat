# =============================================================================
#                  main loop of a polytomous nonparametric CD-CAT
# -----------------------------------------------------------------------------
# For every examinee:
#   1. item 1 is random (or fixed by `first_item`)
#   2. classify -> compute the selection index -> take the maximum -> administer
#
# Two invariants hold throughout the loop and explain most of its shape:
#   * `used` and `resp` grow together, so position l of the two vectors is the
#     l-th administered item and length(used) is the current test length;
#   * the pattern is re-estimated at the top of every step, so `est[i, ]` and
#     the last hit column always describe exactly the answered items.
#
# This file also holds the result methods (print, summary, as.data.frame) and
# the quota validator; the loop itself is the only place that draws items.
# =============================================================================


#' Run one polytomous nonparametric CD-CAT condition
#'
#' Runs one complete adaptive test for `N` simulees against a single bank and
#' records the per-item trace, in the sequential GNPED framework of the `npoly`
#' module: no item parameters and no calibration are needed unless the
#' calibrated branch (`GMD_NDI`, `estimate_frame = "ged"`) is requested. For
#' every examinee the first item is fixed or drawn at random; the loop then
#' classifies the attribute pattern by minimum distance, evaluates the
#' termination rule, scores every remaining candidate with the chosen index and
#' administers the best one.
#'
#' The classification reference is decoupled from item selection: with the
#' default `estimate_frame = "auto"` a calibrated bank is classified with
#' \eqn{\eta^{(w)}} even when items are selected by `MD_NDI`, because Eq. (15)
#' of the sequential GNPED is
#' \eqn{\hat{\alpha} = \arg\min \|y - \eta^{(w)}\|}. Item selection follows
#' Eq. (10) of Li et al. (2023).
#'
#' Classification ties ([npoly_estimate()] with `ties = "random"`) and selection
#' ties are broken uniformly at random, so a run consumes random numbers at
#' almost every step; pass `seed` for reproducibility. Unlike [npoly_index()],
#' which scores one step for one examinee, this function owns the loop, the
#' quota ledger and the result object.
#'
#' @param bank An `npoly_bank`, typically built by [npoly_bank()] or returned by
#'   [npoly_calibrate()]. The reference responses `eta_c` and `irp` are always
#'   required; `eta_w` is required only for `selection = "GMD_NDI"` or
#'   `estimate_frame = "ged"`, and its absence is an error rather than a silent
#'   fallback to the uncalibrated path. Anything that is not an `npoly_bank`
#'   raises an error.
#' @param data The response matrix of the simulees: an `N x J` numeric matrix or
#'   data frame, `data[i, j]` being the score of examinee `i` on item `j` in
#'   bank order, so column `j` must belong to item `j`. Entries must be whole
#'   numbers in `0..bank$max_score[j]` and must not be `NA`. The matrix has to
#'   cover the whole bank, not only the administered columns; the columns never
#'   administered are simply not read. A wrong number of columns, a negative or
#'   non-integer entry or a score above the item maximum raises an error, and the
#'   message names the offending item.
#' @param selection Item selection method, a character scalar matched
#'   case-insensitively: `"MD_NDI"` (default; reads `eta_c`, no calibration
#'   needed), `"GMD_NDI"` (reads `eta_w`, so the bank must come from
#'   [npoly_calibrate()]) or `"RANDOM"` (every candidate receives the same index,
#'   so the remaining items are sampled uniformly; the baseline). At each step
#'   the next item is the candidate with the largest index; see [npoly_index()]
#'   for the index itself and [npoly_methods()] for the registry. An unknown
#'   value raises an error.
#' @param termination A termination rule created by [npoly_stop_fixed()],
#'   [npoly_stop_mdrm()], [npoly_stop_drdsm()] or [npoly_stop_ndbi()]; anything
#'   else raises an error. A fixed rule administers exactly `length` items and is
#'   validated before the run, so a fixed length above `bank$J` is an error. The
#'   adaptive rules are re-evaluated after every item through
#'   [npoly_should_stop()] and stop at the latest after `max_length` items, where
#'   a `max_length` above `bank$J` only warns: the bank itself caps the test at
#'   `J` items.
#' @param quota Item-type quota for a fixed-length test, or `NULL` (default) for
#'   no restriction. A named integer vector whose names are category counts and
#'   whose values are item counts, for example `c("2" = 2, "3" = 3, "4" = 3)`;
#'   the type of an item is its number of categories, `bank$max_score + 1`. The
#'   sum of `quota` must equal the fixed length, every named category count must
#'   occur in the bank and no value may exceed the number of such items; `quota`
#'   is only valid with a fixed-length rule. The quota is a per-examinee budget:
#'   it is reset for every examinee, the candidate set is restricted to
#'   categories with a positive balance, and a random first item is drawn only
#'   from the covered categories (with `first_item`, an uncovered first item is
#'   an error). Each violation raises its own error.
#' @param truth True attribute patterns, an `N x K` 0/1 matrix with the same rows
#'   as `data`, or `NULL` (default) when they are unknown. `truth` never
#'   influences classification or selection: it is copied into the result and
#'   enables the per-item hit records and, through [npoly_indices()], `PMR`,
#'   `AMR` and `ACCR1` to `ACCRK`. Only its dimensions are checked, so a matrix
#'   that is not 0/1 silently yields meaningless hit records, while a wrong shape
#'   raises an error.
#' @param first_item Integer vector of length `N` giving the item administered
#'   first to each examinee, each in `1..bank$J`, or `NULL` (default) for a
#'   random first item. Holding the first item constant across conditions makes
#'   two runs differ only in their later selection steps. A length other than
#'   `N`, an `NA` or an index outside `1..bank$J` raises an error.
#' @param seed Random seed, an integer or `NULL` (default). `NULL` uses the
#'   current RNG state, so repeated calls differ; an integer calls [set.seed()]
#'   first and makes the whole run reproducible (random first items,
#'   classification ties and selection ties). The RNG state is left changed after
#'   the call.
#' @param curve Logical scalar, default `TRUE`: record the per-item hits
#'   `hit_pattern` and `hit_attr`, which [npoly_precision_curve()] needs. It has
#'   no effect when `truth` is `NULL` (both fields stay `NULL`); set it to
#'   `FALSE` to save `N x Lmax` logicals and `N x Lmax` integers.
#' @param estimate_frame Reference used for classification: `"auto"` (default),
#'   `"ed"` or `"ged"`, partially matched. `"ed"` classifies against the
#'   conjunctive ideal response `eta_c`, `"ged"` against the calibrated `eta_w`,
#'   and `"auto"` resolves to `"ged"` exactly when the bank carries `eta_w` and
#'   to `"ed"` otherwise. The choice is independent of `selection`: a calibrated
#'   bank is classified with `eta_w` even under `MD_NDI`, as Eq. (15)
#'   prescribes. `"ged"` on an uncalibrated bank raises an error. The resolved
#'   value, never `"auto"`, is stored in the result.
#' @param dist_level Level of the distance, `"score"` (default) or `"category"`,
#'   partially matched. `"score"` compares totals over the answered items,
#'   \eqn{|X_{ij} - s_j(\alpha)|} with \eqn{s_j} the ideal score `IRP` (the
#'   expected score `ESC` under `"ged"`). `"category"` compares the cumulative
#'   category responses step by step, \eqn{|y_{ijh} - \eta_{jh}(\alpha)|}, which
#'   is the level of Eq. (15). The same level supplies the pattern weights behind
#'   the selection index and the termination rules, so it moves classification,
#'   selection and stopping together.
#'
#' @return An object of class `npoly_result`, a list with elements, where
#'   `Lmax` below is the fixed length or `termination$max_length`:
#'   \describe{
#'     \item{`est`}{`N x K` integer matrix of 0/1 estimates; row `i` is the
#'       pattern of examinee `i` after the last item that examinee answered.}
#'     \item{`truth`}{the `truth` argument as supplied (coerced to a matrix), or
#'       `NULL`.}
#'     \item{`administered`}{list of length `N`; element `i` is the integer
#'       vector of item indices answered by examinee `i`, in administration order
#'       and without duplicates.}
#'     \item{`responses`}{list of length `N`; element `i` holds the scores of
#'       examinee `i`, aligned with `administered[[i]]`.}
#'     \item{`test_length`}{integer vector of length `N`; element `i` equals
#'       `length(administered[[i]])` and lies between 1 and `bank$J`.}
#'     \item{`hit_pattern`}{`N x Lmax` logical matrix; `[i, l]` is `TRUE` when
#'       the pattern estimate after `l` items already equals `truth[i, ]`.
#'       Columns beyond `test_length[i]` are `NA`. `NULL` when `truth` is `NULL`
#'       or `curve = FALSE`.}
#'     \item{`hit_attr`}{`N x Lmax` integer matrix; `[i, l]` is the number of
#'       attributes already correct after `l` items, in `0..K`; same `NA`
#'       pattern and the same `NULL` rules as `hit_pattern`.}
#'     \item{`n_steps`}{alias of `test_length`, kept for the plotting helpers.}
#'     \item{`bank`}{the input bank with the calibration by-product `weights`
#'       removed to save space; the large matrices are shared with the original
#'       object, which is not modified. Pass this copy to [npoly_indices()] and
#'       [npoly_score_accuracy()].}
#'     \item{`selection`, `termination`, `estimate_frame`, `dist_level`}{the
#'       effective settings: `selection` upper-cased, `estimate_frame` and
#'       `dist_level` resolved by `match.arg()` and `"auto"`, `termination` the
#'       rule object itself.}
#'     \item{`quota`, `quota_used`}{the validated quota (`NULL` when none) and,
#'       when a quota is set, an `N x length(quota)` integer matrix whose column
#'       `k` counts the items of the `k`-th category count used by each examinee;
#'       every row equals `quota` by construction. `quota_used` is `NULL` when
#'       `quota` is `NULL`.}
#'     \item{`first_item`}{the argument as supplied; `NULL` when the first items
#'       were random, in which case the actual first items are the leading
#'       elements of `administered`.}
#'     \item{`time`}{numeric scalar, elapsed wall-clock seconds for the run.}
#'   }
#'   `print()` shows a short header, `summary()` adds the indices of
#'   [npoly_indices()], and `as.data.frame()` gives one row per examinee.
#'
#' @details
#' \strong{The loop.} For each examinee, in this order:
#' \enumerate{
#'   \item administer the first item, `first_item[i]` or a uniform draw from
#'     `1..bank$J` (from the quota-covered categories when `quota` is set), and
#'     record its score;
#'   \item classify the pattern from the items answered so far
#'     ([npoly_estimate()]) and record the hit at the current test length;
#'   \item stop when [npoly_should_stop()] says so, or when all `J` items have
#'     been answered;
#'   \item score every candidate with [npoly_index()], drop the answered items
#'     and, with a quota, the categories whose balance has reached 0, then
#'     administer a candidate with the largest score, breaking ties uniformly at
#'     random.
#' }
#' Step (1) guarantees at least one item per examinee, and the estimate is
#' refreshed before the stop check, so `est[i, ]` is based on exactly
#' `test_length[i]` items and `hit_pattern[i, test_length[i]]` equals
#' `est[i, ] == truth[i, ]`. If the quota leaves no candidate while the target
#' length is not yet reached, the run aborts instead of silently shortening the
#' test; with a feasible quota that state is unreachable.
#'
#' \strong{Classification, Eq. (15).} Writing \eqn{y} for the cumulative
#' category responses and \eqn{d(\alpha)} for the distance of pattern
#' \eqn{\alpha}, the estimate is
#' \deqn{\hat{\alpha} = \arg\min_{\alpha} d(\alpha).}
#' With `dist_level = "score"` the distance is the sum of absolute score
#' deviations,
#' \deqn{d(\alpha) = \sum_{j \in A} |X_{ij} - s_j(\alpha)|,}
#' where \eqn{A} is the set of answered items and \eqn{s_j} is `IRP` (or `ESC`
#' under `"ged"`); with `dist_level = "category"` it is the squared Euclidean
#' distance over the step-by-step responses,
#' \deqn{d(\alpha) = \sum_{j \in A} \sum_{h=1}^{m_j}
#'   (y_{ijh} - \eta_{jh}(\alpha))^2.}
#' The minimum runs over the \eqn{2^K} rows of `bank$patterns`, and exact ties
#' are broken uniformly at random; the score scale uses an L1 distance for both
#' classification and the weights, the category scale uses L2 for classification
#' and L1 for the weights.
#'
#' \strong{Pattern weights.} The index and the termination rules turn distances
#' into weights with a softmax on the negative distance,
#' \deqn{w_\alpha = \exp(d_{\min} - d(\alpha)) \Big/ \sum_{\alpha'}
#'   \exp(d_{\min} - d(\alpha')),}
#' so the closest pattern receives the largest weight and the weights sum to one.
#' `dist_level` selects which distance enters \eqn{w_\alpha}.
#'
#' \strong{Item selection, Eq. (10).} For a candidate item \eqn{j} the index is
#' \deqn{v_j = \sum_{h \in H_j} \sum_{\alpha} w_\alpha
#'   \left|\eta_{jh}(\alpha) - \bar{\eta}_{jh}\right|, \quad
#'   \bar{\eta}_{jh} = \sum_{\alpha} w_\alpha \eta_{jh}(\alpha),}
#' where \eqn{H_j} keeps the distinct elements of
#' \eqn{\{m_j, 1, \lceil m_j/2 \rceil\}} and \eqn{\eta} is `eta_c` for `MD_NDI`
#' and `eta_w` for `GMD_NDI`. The administered item is the candidate with the
#' largest \eqn{v_j}. `RANDOM` gives every candidate the same index, which makes
#' it uniform sampling without replacement.
#'
#' \strong{The quota ledger.} A quota constrains each examinee separately: a
#' fresh balance is taken from `quota` at the start of every examinee, the
#' balance of the administered item's category is decremented, and the next
#' candidate set is restricted to categories with a positive balance. Because the
#' quota must sum to the fixed length, a finished test always uses exactly
#' `quota`, which is what `quota_used` records.
#'
#' \strong{When the calibrated branch pays off.} `GMD_NDI` and
#' `estimate_frame = "ged"` need `eta_w`, whose within-class weights are
#' estimated by [npoly_calibrate()]. The gain over `MD_NDI` depends on the
#' calibration sample size `N0` and on the share of multi-attribute steps in the
#' bank. With `N0` below 100, or with
#' `calibration$in_between` below about 25 percent, `eta_w` stays close to
#' `eta_c`, the two methods nearly coincide and the calibration effort is
#' wasted.
#'
#' \strong{Cost.} Per examinee and step the dominant term is the selection index,
#' which touches up to `3 * J * 2^K` doubles, so a run costs roughly
#' `N * L * J * 2^K` operations plus the classification passes over `L * 2^K`.
#' A run with `J = 120`, `K = 5`, `N = 200` and a test length of 15 takes about
#' 2 seconds on a current laptop; the cost is linear in `N` and in the test
#' length. Memory is dominated by the result: `N * K` integers for `est`, plus
#' `N * Lmax` logicals and `N * Lmax` integers when `curve = TRUE` and `truth` is
#' given.
#'
#' \strong{Errors and warnings.} An error is raised when
#' \itemize{
#'   \item `bank` is not an `npoly_bank`, or `termination` is not an
#'     `npoly_stop` object;
#'   \item `selection` is not a method of [npoly_methods()];
#'   \item `data` is not numeric, contains `NA`, a negative or non-integer
#'     entry, has the wrong number of columns, or holds a score above
#'     `bank$max_score[j]`;
#'   \item `truth` is not `N x K`, or `first_item` has the wrong length, an
#'     `NA` or an index outside `1..bank$J`;
#'   \item a fixed length exceeds `bank$J`;
#'   \item `selection = "GMD_NDI"` or `estimate_frame = "ged"` is combined with
#'     `eta_w = NULL`;
#'   \item `quota` is unnamed or non-numeric, has non-integer names or values,
#'     negative entries or an all-zero sum, names a category count absent from
#'     the bank, asks for more items than the bank has of that type, is combined
#'     with a non-fixed rule, does not sum to the fixed length, or is combined
#'     with a `first_item` whose category count it does not cover.
#' }
#' A warning is issued when the adaptive rule's `max_length` exceeds `bank$J`;
#' the run then caps the test at `J` items instead of failing.
#'
#' @references
#' Li, J., Zheng, H., Kang, C., & Zeng, L. (2023). An efficient non-parametric
#' item selection method for polytomous scoring CD-CAT. \emph{CE-JEME}, 4(4),
#' Article 5. \doi{10.59863/INDP7038}
#'
#' @seealso [npoly_bank()] to build the bank, [npoly_calibrate()] for the
#'   calibrated branch, [npoly_index()] and [npoly_estimate()] for the per-step
#'   pieces, [npoly_stop_fixed()] and [npoly_stop_mdrm()] for the rules,
#'   [npoly_indices()] and [npoly_precision_curve()] for the results.
#' @family npoly run
#'
#' @examples
#' ## ---- 1) minimal condition: 8 items, 3 attributes, fixed length 4
#' Qc   <- npoly_gen_Qc(J = 8, K = 3, p_attr = 0.5, seed = 1)
#' cp   <- lapply(seq_len(nrow(Qc)), function(s) {
#'   seq(0.1, 0.9, length.out = 2^sum(Qc[s, -(1:2)]))
#' })
#' d    <- npoly_gen_data(Qc, N = 30, model = "GDINA", catprob.parm = cp,
#'                        seed = 2)
#' bank <- npoly_bank(Qc)
#' out  <- npoly_run(bank, d$dat, termination = npoly_stop_fixed(4), seed = 3)
#' out                            # examinees, bank, selection, mean length
#' out$test_length[1:5]           # 4 4 4 4 4: the whole condition is fixed
#' out$administered[[1]]          # 5 7 8 4 with this seed: distinct items
#' out$est[1, ]                   # 1 0 0: one pattern per examinee
#'
#' ## ---- 2) with true patterns: PMR/AMR, and the random baseline
#' set.seed(4); first <- sample.int(bank$J, 30, replace = TRUE)
#' md  <- npoly_run(bank, d$dat, selection = "MD_NDI",
#'                  termination = npoly_stop_fixed(4),
#'                  truth = d$attribute, first_item = first, seed = 5)
#' rnd <- npoly_run(bank, d$dat, selection = "RANDOM",
#'                  termination = npoly_stop_fixed(4),
#'                  truth = d$attribute, first_item = first, seed = 5)
#' npoly_indices(md)[c("PMR", "AMR")]     # 0.800 / 0.933 with this seed
#' npoly_indices(rnd)[c("PMR", "AMR")]    # 0.400 / 0.767: the baseline
#' summary(md)                            # the same indices, four decimals
#' df <- as.data.frame(md)
#' head(df[, c("id", "test_length", "pattern", "correct")], 3)
#' all(df$correct == md$hit_pattern[, 4]) # TRUE: last hit is the final estimate
#'
#' ## ---- 3) two settings that must fail loudly
#' tryCatch(npoly_run(bank, d$dat, selection = "GMD_NDI",
#'                    termination = npoly_stop_fixed(4)),
#'          error = function(e) conditionMessage(e))
#' ## "GMD_NDI requires a calibrated eta_w; run npoly_calibrate() first."
#' tryCatch(npoly_run(bank, d$dat, termination = npoly_stop_fixed(99)),
#'          error = function(e) conditionMessage(e))
#' ## "Fixed length (99) exceeds the number of items in the bank (8)."
#'
#' ## ---- 4) a variable-length rule: stop early when the weights are sharp
#' dyn <- npoly_run(bank, d$dat, termination = npoly_stop_mdrm(t1 = 0.8,
#'                                                             max_length = 8),
#'                  truth = d$attribute, seed = 6)
#' range(dyn$test_length)         # 2..8 with this seed, mean well below 8
#'
#' \donttest{
#' ## ---- 5) a quota: a fixed mix of 2-, 3- and 4-category items
#' Qc2 <- npoly_gen_Qc(J = 12, K = 3, seed = 7,
#'                     n_categories = c("2" = 4, "3" = 5, "4" = 3))
#' cp2 <- lapply(seq_len(nrow(Qc2)), function(s) {
#'   seq(0.1, 0.9, length.out = 2^sum(Qc2[s, -(1:2)]))
#' })
#' d2    <- npoly_gen_data(Qc2, N = 100, model = "GDINA", catprob.parm = cp2,
#'                         seed = 8)
#' bank2 <- npoly_bank(Qc2)
#' q     <- c("2" = 2, "3" = 3, "4" = 3)
#' out_q <- npoly_run(bank2, d2$dat, termination = npoly_stop_fixed(sum(q)),
#'                    quota = q, truth = d2$attribute, seed = 9)
#' out_q$quota_used[1:3, ]        # every row is exactly q
#' range(out_q$test_length)       # 8 8: sum(q) items for every examinee
#'
#' ## ---- 6) calibration switches GMD_NDI on and "auto" to eta^(w)
#' cal   <- npoly_calibrate(d2$dat, Qc2)
#' out_g <- npoly_run(cal, d2$dat, selection = "GMD_NDI",
#'                    termination = npoly_stop_fixed(6),
#'                    truth = d2$attribute, seed = 10)
#' out_g$estimate_frame           # "ged": classification now uses eta_w
#' npoly_indices(out_g)[c("PMR", "AMR")]
#' }
#' @export
npoly_run <- function(bank, data, selection = "MD_NDI",
                      termination = npoly_stop_fixed(20L),
                      quota = NULL, truth = NULL, first_item = NULL,
                      seed = NULL, curve = TRUE,
                      estimate_frame = c("auto", "ed", "ged"),
                      dist_level = c("score", "category")) {
  ## ---- argument checks ----
  ## Everything is validated before the first random draw, so a bad argument
  ## fails fast instead of surfacing as an obscure error deep in the loop.
  if (!inherits(bank, "npoly_bank")) {
    .cdcat_abort("`bank` must be an npoly_bank.")
  }
  if (!inherits(termination, "npoly_stop")) {
    .cdcat_abort("`termination` must be created by npoly_stop_*().")
  }
  ## Normalise the settings once so the loop only compares canonical strings:
  ## methods are registered in upper case, and match.arg() resolves partial
  ## matches for the frame and level arguments.
  selection      <- toupper(selection)
  estimate_frame <- match.arg(estimate_frame)
  dist_level     <- match.arg(dist_level)
  ## The registry is the single source of truth for valid methods; checking
  ## against it keeps the run in sync with npoly_index().
  tab <- npoly_methods()
  if (!selection %in% tab$method) {
    .cdcat_abort("Unknown item selection method `", selection, "`.")
  }
  ## `data` is the full N x J response matrix, not just the columns that will
  ## be administered; the validator enforces the shape and the per-item maximum.
  data <- .npoly_check_dat(data, bank)
  ## N is fixed here: every result matrix below has one row per examinee.
  N <- nrow(data)

  ## `truth` is only a yardstick for the hit records and the test indices; it
  ## never enters classification or selection, so only its shape is checked.
  if (!is.null(truth)) {
    truth <- as.matrix(truth)
    if (nrow(truth) != N || ncol(truth) != bank$K) {
      .cdcat_abort("`truth` must be an N x K matrix.")
    }
  }
  ## `first_item` is validated once and stored as integer, so the loop can
  ## index it directly; NA and out-of-range values are rejected here.
  if (!is.null(first_item) && length(first_item) != N) {
    .cdcat_abort("`first_item` must have length N.")
  }
  if (!is.null(first_item)) {
    first_item <- as.integer(first_item)
    if (anyNA(first_item) || any(first_item < 1L | first_item > bank$J)) {
      .cdcat_abort("`first_item` must lie within 1..", bank$J, ".")
    }
  }
  ## Seeding happens before the timer starts: the recorded time is the run
  ## itself, while the seed covers random first items and random tie breaks.
  if (!is.null(seed)) set.seed(seed)
  t_start <- Sys.time()

  ## A fixed length above the bank size is a design error: the test could
  ## never be completed. For an adaptive rule max_length is only a cap, so the
  ## run warns and caps at J instead of refusing to start.
  if (identical(termination$type, "fixed") && termination$length > bank$J) {
    .cdcat_abort("Fixed length (", termination$length, ") exceeds the number of ",
                 "items in the bank (", bank$J, ").")
  }
  if (termination$max_length > bank$J) {
    warning("Maximum test length (", termination$max_length, ") exceeds the number ",
            "of items in the bank (", bank$J, "); at most ", bank$J,
            " items can be administered.", call. = FALSE)
  }

  ## ---- quota checks ----
  ## An item's "category count" is its number of response categories, exactly
  ## max_score + 1; quota names are these counts, never item indices.
  cat_of_item <- bank$max_score + 1L                 # number of categories per item
  ## The validator returns NULL or a named integer vector; the ledger below
  ## records the per-examinee consumption of that budget.
  quota <- .npoly_check_quota(quota, termination, cat_of_item, bank)
  ## Ledger columns keep the quota's names, which is how an administered item
  ## is charged to its category count later in the loop.
  quota_used_mat <- if (is.null(quota)) NULL else
    matrix(0L, N, length(quota), dimnames = list(NULL, names(quota)))

  ## A fixed first item must fall in a category covered by the quota, else the
  ## ledger lookup below would create an unnamed column and the quota would no
  ## longer describe the test.
  if (!is.null(quota) && !is.null(first_item)) {
    ## Collect every offending category count at once, so one run reports all
    ## bad first items rather than only the first.
    cl  <- as.character(cat_of_item[as.integer(first_item)])
    bad <- setdiff(unique(cl), names(quota))
    if (length(bad)) {
      .cdcat_abort("The first item's category count (", paste(bad, collapse = "/"),
                   ") is not covered by `quota` (quota covers only ",
                   paste(names(quota), collapse = "/"), " categories).")
    }
  }

  ## ---- reference frame for classification (seq-GNPED Eq. 15) ----
  ## **decoupled** from the selection method: Eq. (15) is
  ## `alpha_hat = argmin ||y - eta^(w)||`, so a calibrated bank should be
  ## classified with eta^(w) whether selection is MD or GMD.
  ## "auto": use eta^(w) when eta_w exists, else fall back to eta^(c).
  if (identical(estimate_frame, "auto")) {
    estimate_frame <- if (is.null(bank$eta_w)) "ed" else "ged"
  }
  if (identical(estimate_frame, "ged") && is.null(bank$eta_w)) {
    .cdcat_abort("`estimate_frame = \"ged\"` requires a calibrated `eta_w`.")
  }
  ## Selection and classification are separate requirements: GMD_NDI needs
  ## eta_w even when classification would be happy with eta^(c).
  if (identical(selection, "GMD_NDI") && is.null(bank$eta_w)) {
    .cdcat_abort("`GMD_NDI` requires a calibrated `eta_w`; ",
                 "run `npoly_calibrate()` first.")
  }

  ## ---- result storage ----
  ## Everything is preallocated: each examinee owns one row of `est`, one
  ## element of each list and one entry of `n_steps`, so the loop never has to
  ## grow an object (which would copy it at every step).
  est       <- matrix(NA_integer_, N, bank$K)
  ## Item traces are lists because test lengths differ across examinees;
  ## `resp_list[[i]]` is aligned with `admin[[i]]`.
  admin     <- vector("list", N)
  resp_list <- vector("list", N)
  n_steps   <- integer(N)
  ## Fixed rules have a known length; adaptive rules reserve the cap and pad
  ## shorter tests with NA in the hit matrices below.
  max_len   <- if (identical(termination$type, "fixed")) termination$length
               else termination$max_length
  ## Hit records only make sense against `truth`, and `curve = FALSE` turns
  ## them off to save N x max_len logicals and integers per run.
  hit_pat   <- if (curve && !is.null(truth)) matrix(NA, N, max_len) else NULL
  hit_att   <- if (curve && !is.null(truth)) matrix(NA_integer_, N, max_len) else NULL

  ## ---- main loop: one adaptive test per examinee ----
  for (i in seq_len(N)) {
    ## Each examinee starts from the same bank and, with a quota, from the
    ## same budget; only the responses `data[i, ]` and the RNG draws differ.
    ## Copy the quota instead of mutating it: R's copy-on-modify keeps the
    ## original intact for the next examinee and for the `quota_used` report.
    quota_left <- if (is.null(quota)) NULL else quota
    ## `used` holds item indices, `resp` the matching scores; the two vectors
    ## are grown together and passed as a pair to every npoly_* helper.
    used <- integer(0); resp <- integer(0)
    ## ---- first item ----
    ## The first item is administered outside the repeat loop, so the estimate
    ## inside it always has at least one response to work with.
    ## With a quota, a random first item is drawn only from categories that
    ## still have room, so the budget cannot be overspent on step 1.
    first <- if (!is.null(first_item)) {
      as.integer(first_item[i])
    } else if (is.null(quota)) {
      sample.int(bank$J, 1L)
    } else {
      cand <- which(as.character(cat_of_item) %in% names(quota))
      cand[sample.int(length(cand), 1L)]
    }
    ## Record the item and its score immediately: the classification below
    ## reads the (resp, used) pair and expects the first item to be there.
    used <- c(used, first); resp <- c(resp, data[i, first])
    if (!is.null(quota_left)) {
      ## Charge the item to its category count; `cl` is a character scalar, so
      ## the named lookup touches exactly one ledger column.
      cl <- as.character(cat_of_item[first])
      quota_left[cl] <- quota_left[cl] - 1L
    }
    ## `step` is both the current test length and the column index into the
    ## hit matrices; `cur` is a placeholder, overwritten before it is read.
    step <- 1L
    cur  <- rep(0L, bank$K)

    ## ---- one step: classify, check the rule, select ----
    repeat {
      ## Classification, Eq. (15). Re-estimating at the top of every iteration
      ## is what makes `est[i, ]` and the last hit column refer to exactly the
      ## current test length, never to a stale pattern.
      cur <- npoly_estimate(bank, resp, used, frame = estimate_frame,
                            level = dist_level)

      ## Hit bookkeeping for the precision curve. `as.integer()` on both sides
      ## matters because identical() compares types: `truth` may be a double
      ## matrix while `cur` is integer. Line 1 tests the whole 0/1 pattern,
      ## line 2 counts the attributes already correct.
      ## `step` is the test length, so column `step` is the current point.
      if (curve && !is.null(truth)) {
        hit_pat[i, step] <- identical(as.integer(cur), as.integer(truth[i, ]))
        hit_att[i, step] <- sum(as.integer(cur) == as.integer(truth[i, ]))
      }

      ## The rule decides on the refreshed estimate; for a fixed test this is
      ## just length(used) >= termination$length.
      if (npoly_should_stop(termination, bank, resp, used,
                            frame = estimate_frame, level = dist_level)) break
      ## Safety net for adaptive rules: the bank can run out before
      ## max_length is reached, and an item may not be administered twice.
      if (length(used) >= bank$J) break

      ## ---- candidate set ----
      ## With a quota only categories with a positive balance stay eligible;
      ## without one `allowed = NULL` keeps every unanswered item eligible.
      ## A category absent from the quota indexes to NA and `which()` drops
      ## it, so items outside the quota are simply never candidates.
      allowed <- if (is.null(quota_left)) NULL else
        which(quota_left[as.character(cat_of_item)] > 0L)
      ## Eq. (10): one index per item. Answered and disallowed items come back
      ## as -Inf, so a maximum below can never fall on them.
      score <- npoly_index(bank, selection, resp, used, allowed = allowed,
                           level = dist_level)

      ## No finite index means no eligible candidate. Without a quota this is
      ## unreachable (some item is always unused at this point), so the random
      ## fallback is defensive. With a quota it means the remaining budget is
      ## zero while the target length is not reached: abort instead of
      ## silently shortening the test, which would break the quota contract.
      if (all(!is.finite(score))) {
        cand <- setdiff(seq_len(bank$J), used)
        if (is.null(quota_left)) {
          nxt <- cand[sample.int(length(cand), 1L)]
        } else {
          .cdcat_abort("Quota exhausted before the test length was reached (examinee ",
                       i, ", ", length(used), " items answered).")
        }
      } else {
        ## Selection ties are broken uniformly at random; a unique maximum
        ## consumes no RNG, so tie-free runs stay cheap and reproducible.
        best <- which(score == max(score))
        nxt <- if (length(best) > 1L) best[sample.int(length(best), 1L)] else best
      }
      ## Append the chosen item and its score, then charge the ledger; this is
      ## the same bookkeeping as for the first item, kept next to the draw so
      ## an item is never recorded without its response.
      used <- c(used, nxt); resp <- c(resp, data[i, nxt])
      if (!is.null(quota_left)) {
        cl <- as.character(cat_of_item[nxt])
        quota_left[cl] <- quota_left[cl] - 1L
      }
      ## Advance the hit-matrix column only after the response is appended,
      ## so the next iteration classifies from the enlarged pair.
      step <- step + 1L
    }

    ## ---- close the examinee ----
    ## Reuse the last estimate instead of calling npoly_estimate() again: ties
    ## are broken at random, so a second call could return a different pattern
    ## and `est[i, ]` would disagree with the curve's last point.
    est[i, ] <- cur
    ## `used` and `resp` are handed over as-is; `n_steps` stores the same
    ## number as length(used) because the plotting helpers expect a vector.
    admin[[i]] <- used; resp_list[[i]] <- resp
    n_steps[i] <- length(used)
    if (!is.null(quota_used_mat)) {
      ## quota - quota_left is the consumption per category. Both vectors have
      ## the same order, so the subtraction aligns by position; the names are
      ## only carried along for the report.
      quota_used_mat[i, ] <- as.integer(quota - quota_left)
    }
  }

  ## ---- result object ----
  ## `npoly_result` is a plain list plus a class; the fields are documented in
  ## the roxygen block above, so only the non-obvious copying is commented.
  out <- list(
    est = est, truth = truth, administered = admin, responses = resp_list,
    test_length = n_steps, hit_pattern = hit_pat, hit_attr = hit_att,
    n_steps = n_steps,
    ## Drop the calibration by-product `weights` (traceability only, not used
    ## in computation) to shrink the result; `b <- bank` shares the big
    ## matrices until modified, so this copy is cheap.
    bank = { b <- bank; b$weights <- NULL; b },
    selection = selection, termination = termination,
    estimate_frame = estimate_frame, dist_level = dist_level,
    quota = quota,
    quota_used = quota_used_mat,
    first_item = first_item,
    time = as.numeric(difftime(Sys.time(), t_start, units = "secs"))
  )
  ## The class tag is what makes print(), summary() and as.data.frame() below
  ## dispatch on the result.
  class(out) <- "npoly_result"
  out
}


#' Print an `npoly_result`
#'
#' Shows a compact header of a finished CAT run: the number of examinees, the
#' bank size, the selection method, the classification reference, the termination
#' type, the quota when one was set, and the mean test length. The test-level
#' indices are deliberately left out; use [summary.npoly_result()] or
#' [npoly_indices()] for those.
#'
#' @param x An `npoly_result`, typically from [npoly_run()].
#' @param ... Ignored, present for S3 consistency.
#'
#' @return `x`, invisibly.
#'
#' @details
#' The `Frame` line reports the *resolved* classification reference, `"ed"` or
#' `"ged"`, so it can disagree with the selection method: `MD_NDI` on a
#' calibrated bank still prints `ged`. With a quota the header gains a `Quota`
#' line with the requested composition and a `Used` line summarizing
#' `x$quota_used`; that summary is recycled over the whole matrix and is only
#' readable for a single examinee, so read the `quota_used` matrix itself when
#' the per-examinee composition matters. `Mean length` is
#' `round(mean(x$test_length), 1)`.
#'
#' @seealso [npoly_run()], [summary.npoly_result()], [npoly_indices()]
#' @family npoly result
#'
#' @examples
#' Qc   <- npoly_gen_Qc(J = 6, K = 2, seed = 1)
#' bank <- npoly_bank(Qc)
#' set.seed(2)
#' dat  <- matrix(sample(0:2, 20 * 6, replace = TRUE), 20, 6)   # all 3-category
#' out  <- npoly_run(bank, dat, selection = "RANDOM",
#'                   termination = npoly_stop_fixed(2), seed = 3)
#' out                    # seven header lines, no PMR / AMR
#' out$estimate_frame     # "ed": the bank is not calibrated
#' @export
print.npoly_result <- function(x, ...) {
  ## Header only: the test-level indices are deliberately left to summary()
  ## and npoly_indices(), so printing a large result stays cheap.
  cat("<npoly_result>\n")
  cat("  Examinees   :", nrow(x$est), "\n")
  cat("  Bank        :", x$bank$J, " items (", x$bank$K, " attributes)\n")
  cat("  Selection   :", x$selection, "\n")
  ## `estimate_frame` is already resolved, so this line can disagree with the
  ## selection method: MD_NDI on a calibrated bank still prints "ged".
  if (!is.null(x$estimate_frame))
    cat("  Frame       :", x$estimate_frame, " (seq-GNPED Eq. 15)\n")
  cat("  Termination :", x$termination$type, "\n")
  ## The `Used` line pastes the whole N x length(quota) matrix, which paste()
  ## recycles column-wise: it is a one-examinee smoke test, not a report. Read
  ## `x$quota_used` itself when the per-examinee composition matters.
  if (!is.null(x$quota)) {
    cat("  Quota       :", paste(names(x$quota), x$quota, sep = "=", collapse = ", "),
        "\n")
    cat("  Used        :", paste(names(x$quota_used), x$quota_used, sep = "=",
                              collapse = ", "), "\n")
  }
  cat("  Mean length :", round(mean(x$test_length), 1), "\n")
  invisible(x)
}


#' Summarize an `npoly_result`
#'
#' Computes the test-level indices of a finished run with [npoly_indices()] and
#' packages them together with the result, so that `print()` can show one index
#' per line to four decimal places. Nothing beyond the indices is recomputed and
#' the result itself is stored unchanged.
#'
#' @param object An `npoly_result`, typically from [npoly_run()].
#' @param ... Ignored, present for S3 consistency.
#'
#' @return An object of class `summary.npoly_result`, a list with elements:
#'   \describe{
#'     \item{`indices`}{named numeric vector from [npoly_indices()]: `n`,
#'       `items`, `test_length_mean`, `test_length_sd`, `exposure_max`,
#'       `exposure_mean`, `over_02`, `unused_items`, `TOR` and `chi2`, plus
#'       `PMR`, `AMR` and `ACCR1` to `ACCRK` when the result carries `truth`.}
#'     \item{`result`}{the input `npoly_result`, untouched.}
#'   }
#'   Printing the object returns it invisibly.
#'
#' @details
#' The number of indices therefore depends on `truth`: without true patterns only
#' the ten design and exposure indices exist, because `PMR` and `AMR` need
#' something to compare with and would be `NA`. The exposure element is named
#' after the threshold used by [npoly_indices()], `over_02` for the default
#' `over = 0.2`. The precision curve is not part of the summary; use
#' [npoly_precision_curve()] for the length-by-length view.
#'
#' @seealso [npoly_indices()], [npoly_precision_curve()],
#'   [print.summary.npoly_result()], [npoly_run()]
#' @family npoly result
#'
#' @examples
#' Qc   <- npoly_gen_Qc(J = 6, K = 2, seed = 1)
#' cp   <- lapply(seq_len(nrow(Qc)), function(s) {
#'   seq(0.1, 0.9, length.out = 2^sum(Qc[s, -(1:2)]))
#' })
#' d    <- npoly_gen_data(Qc, N = 20, model = "GDINA", catprob.parm = cp,
#'                        seed = 2)
#' bank <- npoly_bank(Qc)
#' out  <- npoly_run(bank, d$dat, termination = npoly_stop_fixed(2),
#'                   truth = d$attribute, seed = 3)
#' s <- summary(out)
#' class(s)                       # "summary.npoly_result"
#' s$indices[c("PMR", "AMR")]     # 0.800 / 0.900 with this seed
#' s                              # 14: ten design ones + PMR + AMR + 2 ACCRs
#' @export
summary.npoly_result <- function(object, ...) {
  ## A thin wrapper: every number comes from npoly_indices(), and `result` is
  ## kept so print() and the data-frame coercion can still reach the raw run.
  structure(list(indices = npoly_indices(object), result = object),
            class = "summary.npoly_result")
}


#' Coerce an `npoly_result` to a data frame
#'
#' Reshapes a finished run into the one-row-per-examinee layout used for
#' reporting and plotting: the estimated pattern as a 0/1 string, the test
#' length, the true pattern and a correctness flag when `truth` is available,
#' and one integer column per attribute with its true counterpart.
#'
#' @param x An `npoly_result`, typically from [npoly_run()].
#' @param ... Ignored, present for S3 consistency.
#'
#' @return A data frame with one row per examinee and the columns
#'   \describe{
#'     \item{`id`}{integer examinee index, `1..N`, in the row order of `est`.}
#'     \item{`test_length`}{integer, the number of items answered.}
#'     \item{`pattern`}{character, the estimated pattern as a `K`-character 0/1
#'       string such as `"101"`.}
#'     \item{`true_pattern`}{character, the same encoding of `truth`; present
#'       only when the result carries `truth`.}
#'     \item{`correct`}{logical, `TRUE` when `pattern` equals `true_pattern`,
#'       i.e. the per-examinee copy of `PMR`; present only with `truth`.}
#'     \item{`est_A1` to `est_AK`}{integer 0/1, one column per attribute of
#'       `est`, named after the attribute number.}
#'     \item{`true_A1` to `true_AK`}{integer 0/1, the corresponding `truth`
#'       columns; only with `truth`. Each one follows its `est_A` partner, so the
#'       attribute columns are interleaved `est_A1`, `true_A1`, `est_A2`, and so
#'       on.}
#'     \item{`selection`, `estimate_frame`, `dist_level`}{character, the
#'       effective settings, repeated on every row.}
#'   }
#'   Column order is `id`, `test_length`, `pattern`, then the truth block when it
#'   is present, then the attribute columns, then the three settings. Row `i`
#'   always describes examinee `i`, and no column is `NA` because every examinee
#'   answers at least one item.
#'
#' @details
#' The coercion is lossless for the pattern but not for the item trace:
#' `administered` and `responses` stay lists and do not become columns, so the
#' frame cannot be used to replay a test. `mean(df$correct)` equals `PMR` from
#' [npoly_indices()] because both are the same per-examinee comparison, and
#' `correct[i]` equals `hit_pattern[i, test_length[i]]`, the last recorded point
#' of the precision curve.
#'
#' @seealso [npoly_indices()], [npoly_precision_curve()], [npoly_run()]
#' @family npoly result
#'
#' @examples
#' Qc   <- npoly_gen_Qc(J = 6, K = 2, seed = 1)
#' cp   <- lapply(seq_len(nrow(Qc)), function(s) {
#'   seq(0.1, 0.9, length.out = 2^sum(Qc[s, -(1:2)]))
#' })
#' d    <- npoly_gen_data(Qc, N = 20, model = "GDINA", catprob.parm = cp,
#'                        seed = 2)
#' bank <- npoly_bank(Qc)
#' out  <- npoly_run(bank, d$dat, termination = npoly_stop_fixed(2),
#'                   truth = d$attribute, seed = 3)
#' df   <- as.data.frame(out)
#' names(df)                      # id, ..., est_A1, true_A1, est_A2, true_A2, ...
#' head(df[, c("id", "pattern", "true_pattern", "correct")], 3)
#' mean(df$correct)               # equals PMR, the row-test accuracy
#' npoly_indices(out)[["PMR"]]
#' @export
as.data.frame.npoly_result <- function(x, ...) {
  ## The estimated pattern becomes a 0/1 string such as "101", which is how
  ## results are reported and compared; collapse = "" joins one row.
  df <- data.frame(
    id          = seq_len(nrow(x$est)),
    test_length = x$test_length,
    pattern     = apply(x$est, 1L, paste0, collapse = ""),
    stringsAsFactors = FALSE
  )
  ## `correct` is the per-examinee form of PMR: comparing the two strings is
  ## the same exact-pattern test as all(est[i, ] == truth[i, ]).
  if (!is.null(x$truth)) {
    df$true_pattern <- apply(x$truth, 1L, paste0, collapse = "")
    df$correct      <- df$pattern == df$true_pattern
  }
  ## Attribute columns are interleaved on purpose: est_A1, true_A1, est_A2,
  ## ... so the estimate and the truth of one attribute sit side by side.
  for (k in seq_len(ncol(x$est))) {
    df[[paste0("est_A", k)]] <- x$est[, k]
    if (!is.null(x$truth)) df[[paste0("true_A", k)]] <- x$truth[, k]
  }
  ## The settings are repeated on every row so a frame written to disk stays
  ## self-describing.
  df$selection      <- x$selection
  df$estimate_frame <- x$estimate_frame
  df$dist_level     <- x$dist_level
  df
}


#' Print a `summary.npoly_result`
#'
#' Prints every index of the summary on its own line, with the name left-aligned
#' and the value given to four decimal places, so that two runs can be compared
#' by diffing their printouts.
#'
#' @param x A `summary.npoly_result`, typically from [summary.npoly_result()].
#' @param ... Ignored, present for S3 consistency.
#'
#' @return `x`, invisibly.
#'
#' @details
#' Each line pads the index name to 18 characters and appends the value to four
#' decimals; the two long names (`test_length_mean`, `test_length_sd`) are not
#' truncated, so their value is pushed to the right. Indices that cannot be
#' computed print as `NA`, which is what `exposure_max`, `TOR` or `chi2` do for
#' degenerate runs such as a single-item bank.
#'
#' @seealso [summary.npoly_result()], [npoly_indices()], [npoly_run()]
#' @family npoly result
#'
#' @examples
#' Qc   <- npoly_gen_Qc(J = 6, K = 2, seed = 1)
#' cp   <- lapply(seq_len(nrow(Qc)), function(s) {
#'   seq(0.1, 0.9, length.out = 2^sum(Qc[s, -(1:2)]))
#' })
#' d    <- npoly_gen_data(Qc, N = 20, model = "GDINA", catprob.parm = cp,
#'                        seed = 2)
#' bank <- npoly_bank(Qc)
#' out  <- npoly_run(bank, d$dat, termination = npoly_stop_fixed(2),
#'                   truth = d$attribute, seed = 3)
#' s <- summary(out)
#' s                              # one index per line, four decimals
#' s$indices[["PMR"]]             # 0.800 with this seed
#' @export
print.summary.npoly_result <- function(x, ...) {
  cat("<summary.npoly_result>\n")
  ## `%-18s` left-aligns the name and pads it to 18 characters; the two long
  ## test-length names do not fit and push their value further right.
  idx <- x$indices
  ## sprintf() renders NA as the string "NA", which marks an index that a
  ## degenerate run (for example a one-item bank) cannot compute.
  for (n in names(idx)) cat(sprintf("  %-18s %.4f\n", n, idx[[n]]))
  invisible(x)
}


# -----------------------------------------------------------------------------

#' Validate the item quota
#'
#' Internal validator for [npoly_run()]. Checks that `quota` is a named integer
#' vector whose names are category counts, that every named category count
#' occurs in the bank with enough items, that the entries are non-negative and
#' not all zero, that `termination` is a fixed-length rule, and that
#' `sum(quota)` equals that fixed length. The input is assumed to come straight
#' from the user and to be unvalidated.
#'
#' @param quota `NULL`, or the user-supplied named vector of item counts.
#' @param termination An `npoly_stop` object; must be of type `"fixed"`.
#' @param cat_of_item Integer vector of length `J`: the number of categories of
#'   each item, `bank$max_score + 1`.
#' @param bank The `npoly_bank`, used only to count the available items per
#'   category count.
#'
#' @return `NULL` when `quota` is `NULL`, otherwise a named integer vector whose
#'   entries sum to `termination$length`.
#' @noRd
.npoly_check_quota <- function(quota, termination, cat_of_item, bank) {
  ## NULL is the common case and means "no restriction".
  if (is.null(quota)) return(NULL)
  ## The names are category counts and the values are item counts; a named
  ## numeric vector is the whole contract, so anything unnamed is rejected.
  if (!is.numeric(quota) || is.null(names(quota))) {
    .cdcat_abort("`quota` must be a named integer vector, e.g. ",
                 "c(\"3\" = 10, \"4\" = 6).")
  }
  ## Coerce both sides to integer so "2" and 2 behave the same; the NA check
  ## catches names that are not numbers at all.
  k <- as.integer(names(quota)); v <- as.integer(quota)
  if (anyNA(k) || anyNA(v)) {
    .cdcat_abort("The names and values of `quota` must be integers.")
  }
  if (any(v < 0L)) .cdcat_abort("`quota` must be non-negative.")
  if (sum(v) == 0L) .cdcat_abort("`quota` must not be all zero.")

  ## Number of bank items available in each category count. `factor()` with
  ## explicit levels keeps the counts named by category, matching `quota`.
  avail <- table(factor(cat_of_item, levels = sort(unique(cat_of_item))))
  ## Reject impossible quotas up front: a request that cannot be filled would
  ## otherwise abort in the middle of a run, after some examinees are done.
  for (i in seq_along(k)) {
    nm <- as.character(k[i])
    if (!nm %in% names(avail)) {
      .cdcat_abort("The bank has no items with ", k[i], " categories.")
    }
    if (v[i] > avail[[nm]]) {
      .cdcat_abort("Quota for ", k[i], " categories (", v[i], ") exceeds the ",
                   "number of such items in the bank (", avail[[nm]], ").")
    }
  }
  ## A quota only makes sense when the test length is known in advance, and
  ## the sum check below is what guarantees the ledger ends at zero.
  if (!identical(termination$type, "fixed")) {
    .cdcat_abort("`quota` is only for fixed-length tests.")
  }
  if (sum(v) != termination$length) {
    .cdcat_abort("The sum of `quota` (", sum(v), ") must equal the fixed length (",
                 termination$length, ").")
  }
  ## Return a fresh named integer vector: npoly_run() mutates copies of it as
  ## a per-examinee ledger, and the validated `quota` must stay pristine.
  out <- as.integer(v); names(out) <- as.character(k)
  out
}
