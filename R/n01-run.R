# =============================================================================
#                main loop and result object
# -----------------------------------------------------------------------------
# The public entry point is n01_run(): one bank, one response matrix, one
# condition. It is a thin driver, so this file mostly sequences four helpers:
#
#   n01_select()   -> n01_index()       score the items, take the maximum
#   n01_estimate() -> n01_distance()    classify from the whole history
#   n01_weights()  -> n01_distance()    final normalized pseudo-posterior
#   n01_should_stop()                   fixed length or a weight-based rule
#
# Differs from p01: no posterior is tracked while the test runs, only
# "distance -> weight -> estimate", and the framework is fixed by `estimator`
# alone ("gnpc" reads the calibrated eta_w, the other three the 0/1 irp).
# =============================================================================


#' Run one dichotomous nonparametric CD-CAT condition
#'
#' Runs one complete adaptive test for `N` simulees against a single bank and
#' records the per-item trace, in the nonparametric framework of Li et al.
#' (2022): no item parameter is estimated, and no calibration is needed unless
#' the generalized (GNPC) half of the module is requested. For every examinee
#' the first item is fixed, drawn at random or chosen by a start-up rule; every
#' following item comes from [n01_select()], every estimate from
#' [n01_estimate()], and the test stops when [n01_should_stop()] says so.
#'
#' Two frameworks share that one loop, and `estimator` alone decides which one
#' the run uses: `"gnpc"` reads the calibrated `eta_w` and squares the
#' distances, while `"npc"`, `"ppp"` and `"boltzmann"` read the 0/1 `irp` that
#' follows from `Q`. `selection` must belong to the same framework, and the
#' pairing is checked before the first item is administered. Classification
#' ties, the pair of patterns compared by the discrimination methods and the
#' selection ties are all broken uniformly at random, so a run is reproducible
#' only with `seed`. A run with `J = 150`, `K = 5`, `N = 200` and a fixed
#' length of 15 takes about 1.5 s.
#'
#' @param bank A `n01_bank`, typically from [n01_bank()]. It must carry `Q`,
#'   `K`, `J`, `ks` and `irp`; the GNPC framework additionally needs `eta_w`,
#'   the `J x 2^K` calibrated matrix in the column order of `ks`. The bank
#'   fixes the candidate items `1..J`, the width `K` of every estimate, the
#'   attribute names `A1`...`AK` of `est` and the row order of `ks`, and a copy
#'   is stored in the result. Any other object, including a bare Q-matrix,
#'   raises "`bank` must be a n01_bank." before any item is administered.
#' @param data Response matrix: an `N x J` numeric matrix or data frame,
#'   coerced with [as.matrix()], where `data[i, j]` is the score of examinee `i`
#'   on item `j` in bank order, so column `j` must belong to item `j`. Only the
#'   administered columns are read, but all `J` of them must be present. Entries
#'   must lie in `[0, 1]` and must not be `NA`, and an administered entry is
#'   truncated with [as.integer()], so a fractional value such as `0.5`
#'   silently becomes 0 instead of raising: supply 0/1 only. `N` is
#'   `nrow(data)` and fixes the rows of `est`, `weights` and the two lists; a
#'   zero-row matrix is not refused and yields an empty result. A non-numeric
#'   value, a wrong column count, an `NA` and an out-of-range value each raise
#'   their own error.
#' @param selection Item selection method: a single character string matched
#'   **exactly** (case-sensitive) against the eight names of [n01_methods()],
#'   default `"DWIR"`. The four NPC names `NPS`, `DWIR`, `NDBS` and `HD_NDI`
#'   pair with an NPC estimator, the four GNPC names `GNPS`, `GDWIR`, `GNDBS`
#'   and `GHD_NDI` require `estimator = "gnpc"`; a mismatch is an error naming
#'   both frameworks. An unknown name raises "Unknown item selection method:
#'   ...", and a non-string or `NA` raises "`method` must be a single method
#'   name.".
#' @param estimator Attribute estimator, matched with [match.arg()] over
#'   `"npc"` (default), `"gnpc"`, `"ppp"` and `"boltzmann"`, so unique prefixes
#'   such as `"b"` are accepted and an unknown value raises "'arg' should be
#'   one of ...". It is called after every item through [n01_estimate()] and
#'   sets the framework of the whole run: `"gnpc"` gives `frame = "gnpc"`, the
#'   other three give `frame = "npc"`. `"ppp"` is the weighted
#'   pseudo-probability profile and `"boltzmann"` the same marginal rule with
#'   exponential weights; both are deterministic and neither needs `eta_w`.
#'   Because the framework comes from `estimator` alone, `estimator = "ppp"`
#'   keeps even a calibrated bank in the NPC framework and refuses the four
#'   GNPC selection methods.
#' @param termination Termination rule from [n01_stop_fixed()],
#'   [n01_stop_mdrm()], [n01_stop_drdsm()] or [n01_stop_ndbi()]; default
#'   `n01_stop_fixed(20)`, which is why a bank with fewer than 20 items needs an
#'   explicit rule. It is evaluated after every item by [n01_should_stop()],
#'   and its `max_length` fixes `Lmax`, the number of columns of the two curve
#'   matrices and the hard cap on the test length. A fixed length above `bank$J`
#'   raises "Fixed length (...) exceeds the bank size (...)."; for a
#'   variable-length rule a `max_length` above `bank$J` only warns, and the bank
#'   size then caps the test. Any other object raises "`termination` must come
#'   from `n01_stop_*()`.".
#' @param start Start-up rule, matched with [match.arg()] over `"random"`
#'   (default), `"Q"` and `"R"`. `"random"` draws item 1 uniformly from the
#'   unanswered items and leaves every later item to `selection`. `"Q"` and
#'   `"R"` choose the first `K` items through [n01_startup_target()] and
#'   [n01_startup_score()]: start-up item `k` takes the unanswered item whose
#'   Q-row is closest to a target vector, which is `e_k` for `"Q"` (with the
#'   Bernoulli(0.5) retention of an already measured attribute, Section 2.1 of
#'   Li et al., 2022) and row `k` of `R` for `"R"`; that choice is
#'   deterministic, by [which.max()] in item order. When the bank holds fewer
#'   than `K` items the start-up phase simply ends with the bank.
#' @param truth True attribute patterns: an `N x K` 0/1 matrix with the same
#'   rows as `data`, or `NULL` (default) when they are unknown. `truth` never
#'   enters selection or estimation; it is coerced with [as.matrix()] and
#'   stored, and it fills `hit_pattern` and `hit_attr`, which [n01_indices()]
#'   turns into `PMR`, `AMR` and `ACCR1` to `ACCRK` and [n01_precision_curve()]
#'   into the length-by-length curve. A wrong shape raises "`truth` must be a
#'   `N` x `K` matrix." and a non-0/1 entry raises "`truth` may only contain 0
#'   and 1.".
#' @param seed Random seed, an integer or `NULL` (default). `NULL` uses the
#'   current RNG state, so repeated calls differ; an integer calls [set.seed()]
#'   first and makes the run reproducible, that is the random first item, the
#'   Bernoulli draws of the `"Q"` start, the classification ties, the NPS pairs
#'   and the selection ties. The RNG state is left changed after the call.
#' @param curve Logical scalar, default `TRUE`: allocate the per-item records
#'   `hit_pattern` and `hit_attr`, which need `truth` to be filled. With
#'   `curve = FALSE` both fields are `NULL`, which saves `N x Lmax` logicals and
#'   `N x Lmax` integers and changes nothing in the items administered. A value
#'   that is not a single `TRUE` or `FALSE` raises "`curve` must be TRUE or
#'   FALSE.".
#' @param R Reachability matrix, read only when `start = "R"` and ignored
#'   otherwise. A `K x K` 0/1 matrix whose row `k` is the target Q-vector of
#'   start-up item `k`; `NULL` (default) means the identity, so `start = "R"`
#'   then reproduces `"Q"` without the Bernoulli retention. Only the shape is
#'   checked, by [n01_startup_target()], which raises "`R` must be a K x K
#'   matrix."; entries are truncated with [as.integer()], so keep them 0/1,
#'   because a larger value inverts the preference of the start-up score.
#' @param first_item Integer vector of length `N` giving the item administered
#'   first to each examinee, each in `1..bank$J`, or `NULL` (default) for a
#'   random or rule-chosen first item. Holding it fixed makes two conditions
#'   differ only in their later steps, which is what a method comparison needs.
#'   With `start = "Q"` or `"R"` the fixed item does not consume a start-up
#'   step, so the start-up phase covers `K` further items, one more than without
#'   it. A length other than `N`, an `NA` and an index outside `1..bank$J` all
#'   raise "`first_item` must be an integer vector of length N with values in
#'   1..J.".
#'
#' @return An object of class `n01_result`, a list with elements, where `Lmax`
#'   is `termination$max_length`:
#'   \describe{
#'     \item{`est`}{`N x K` integer 0/1 matrix of estimates with column names
#'       `A1`...`AK`; row `i` is the pattern of examinee `i` after the last item
#'       that examinee answered, and every row is a row of `bank$ks`.}
#'     \item{`weights`}{`N x 2^K` numeric matrix; row `i` holds the normalized
#'       weights of [n01_weights()] on the final response history, so the row
#'       sums to 1 and column `a` belongs to row `a` of `bank$ks`. No dimnames.}
#'     \item{`administered`}{list of length `N`; element `i` is the integer vector
#'       of item indices answered by examinee `i`, in administration order and
#'       without duplicates.}
#'     \item{`responses`}{list of length `N`; element `i` holds the 0/1 scores of
#'       examinee `i`, aligned with `administered[[i]]`.}
#'     \item{`test_length`}{integer vector of length `N`; element `i` equals
#'       `length(administered[[i]])` and lies between 1 and `min(Lmax, J)`.}
#'     \item{`n_steps`}{alias of `test_length`, kept for the plotting helpers.}
#'     \item{`hit_pattern`}{`N x Lmax` logical matrix; `[i, l]` is `TRUE` when
#'       the estimate after `l` items already equals `truth[i, ]`. Columns beyond
#'       `test_length[i]` are `NA`, every entry is `NA` when `truth` is `NULL`,
#'       and the whole field is `NULL` when `curve = FALSE`.}
#'     \item{`hit_attr`}{`N x Lmax` integer matrix; `[i, l]` is the number of
#'       attributes already correct after `l` items, in `0..K`, with the same
#'       `NA` and `NULL` rules as `hit_pattern`.}
#'     \item{`bank`}{the input bank, unmodified and shared with the caller.}
#'     \item{`truth`}{the `truth` argument as an integer matrix, or `NULL`.}
#'     \item{`selection`, `estimator`, `start`}{character, the effective
#'       settings; `estimator` and `start` are resolved by [match.arg()] and
#'       `selection` is the exact registry name.}
#'     \item{`frame`}{character, `"npc"` or `"gnpc"`: the framework derived from
#'       `estimator`, which is what the selection methods and the termination
#'       rule were evaluated with.}
#'     \item{`first_item`}{the `first_item` argument, or `NULL`.}
#'     \item{`termination`}{the rule object itself, thresholds included.}
#'     \item{`elapsed`, `time`}{numeric scalar, the wall-clock seconds of the
#'       run; `time` is an alias carrying the same value.}
#'     \item{`call`}{the matched call, useful for logging a condition.}
#'   }
#'   `print()` shows a ten-line header, `summary()` adds the indices of
#'   [n01_indices()], and `as.data.frame()` gives one row per examinee.
#'
#' @details
#' \strong{The loop.} For each examinee, in this order:
#' \enumerate{
#'   \item pick the item of step `t`: `first_item[i]` at `t = 1` when it is
#'     given; otherwise the start-up rule for the first `K` steps of `"Q"` or
#'     `"R"`; otherwise one draw from the unanswered items at step 1 of
#'     `"random"`; otherwise the method of `selection` over the unanswered items;
#'   \item append the item and its score to the history, then re-estimate the
#'     pattern from the whole history with [n01_estimate()];
#'   \item record the hit at the current test length when `truth` is given;
#'   \item stop when [n01_should_stop()] says so, or when the bank is exhausted.
#' }
#' Because the stop check runs after the estimate and after the record, a fixed
#' length of `L` administers exactly `L` items and `hit_pattern[i, L]` equals
#' `est[i, ] == truth[i, ]`; with a variable rule the columns beyond
#' `test_length[i]` stay `NA`. Hand the result to [n01_indices()] for the
#' run-level summary and to [n01_precision_curve()] for the length-by-length
#' curve; the latter needs `truth` and `curve = TRUE`.
#'
#' \strong{The step decision.} Let \eqn{C_t} be the unanswered items at step
#' \eqn{t} and \eqn{I_j} the score of item \eqn{j} under the method of
#' `selection`. The administered item is
#' \deqn{j_t = \arg\max_{j \in C_t} I_j,}
#' with ties broken uniformly at random by [n01_select()]. The start-up steps of
#' `"Q"` and `"R"` replace \eqn{I_j} by minus the Hamming distance between the
#' Q-row of item \eqn{j} and the target vector of [n01_startup_target()], and
#' take the first maximum in item order without drawing.
#'
#' \strong{Estimation and the recorded weights.} Write \eqn{A_t} for the items
#' answered up to step \eqn{t}, \eqn{x_j} for the score of item \eqn{j},
#' \eqn{r_j(\alpha_a)} for the reference value of item \eqn{j} under pattern
#' \eqn{\alpha_a} and \eqn{d_a} for the distance of that pattern. The classical
#' framework uses the 0/1 ideal response and absolute gaps,
#' \deqn{d_a = \sum_{j \in A_t} |r_j(\alpha_a) - x_j|,}
#' the generalized one the calibrated \eqn{\eta^{(w)}} and squared gaps,
#' \deqn{d_a = \sum_{j \in A_t} (\eta^{(w)}_j(\alpha_a) - x_j)^2.}
#' The estimate is the minimizing pattern for `"npc"` and `"gnpc"`, and the
#' thresholded attribute marginal for `"ppp"` and `"boltzmann"`; all four rules
#' are written out in [n01_estimate()]. The `weights` field stores, once per
#' examinee and for the final history only, the normalized weight
#' \deqn{w_a = \frac{\exp(-d_a)}{\sum_{b=1}^{2^K} \exp(-d_b)},}
#' the pseudo-posterior that the variable-length rules read while the test runs
#' but that the rest of the result does not otherwise keep.
#'
#' \strong{Boundaries.} A fixed length of 1 is legal: the estimate rests on one
#' item and the curve matrices have one column. A fixed length equal to `bank$J`
#' administers the whole bank. A one-attribute bank gives a `1 x 2` estimate, a
#' one-item bank administers that item and stops under any variable-length rule
#' (a fixed length above 1 is refused before the run), and `start = "Q"` on a
#' bank with fewer than `K` items ends the start-up phase when the bank is
#' exhausted instead of raising. A variable rule with `t1 = 0` can stop after
#' the first item. `N = 0` is not refused: it yields empty `est` and
#' `test_length` fields, and the print method then shows `NaN` for the mean
#' length. A variable rule whose `max_length` exceeds `bank$J` only warns,
#' because the bank itself caps the test.
#'
#' \strong{Cost.} Per examinee and step the dominant term is the selection
#' index, \eqn{O(J 2^K)}, plus an estimate of \eqn{O(t 2^K)}; a run therefore
#' costs about \eqn{O(N L J 2^K)} operations. With `J = 12`, `K = 3`, `N = 30`
#' and five items a run takes about 0.3 s, and with `J = 150`, `K = 5`,
#' `N = 200` and fifteen items about 1.5 s. Memory is dominated by the result:
#' `N x K` integers for `est`, `N x 2^K` doubles for `weights` and, when
#' `curve = TRUE` and `truth` is given, `N x Lmax` logicals plus `N x Lmax`
#' integers.
#'
#' \strong{Errors and warnings.} The call stops when
#' \itemize{
#'   \item `bank` is not an `n01_bank`;
#'   \item `termination` is not an `n01_stop` object, or a fixed length exceeds
#'     `bank$J`;
#'   \item `selection` is not one of the eight names of [n01_methods()], or
#'     belongs to a different framework than `estimator`;
#'   \item `estimator = "gnpc"` is combined with `eta_w = NULL`;
#'   \item `curve` is not a single `TRUE` or `FALSE`;
#'   \item `data` is not numeric, has the wrong number of columns, contains
#'     `NA`, or holds an entry outside `[0, 1]`;
#'   \item `truth` is not `N x K`, or is not 0/1;
#'   \item `first_item` has the wrong length, an `NA`, or an index outside
#'     `1..J`.
#' }
#' A warning is issued when `termination$max_length` exceeds `bank$J`; the run
#' then caps the test at `J` items instead of failing.
#'
#' @section Argument order:
#'   The argument order of `run()` is **not** the same across the modules of
#'   this package: here the estimator comes before the termination rule, while
#'   the two polytomous modules put the termination rule first and add a quota.
#'   Always pass `estimator` and `termination` by name.
#'
#' @references
#' Li, J., Zheng, H., & Kang, C. (2022). Termination rules for variable-length
#' nonparametric cognitive diagnostic adaptive testing. \emph{Journal of
#' Jiangxi Normal University (Natural Science Edition)}, 46(6), 617--625.
#'
#' Li, J., & Zheng, H. (2024). Non-parametric CD-CAT item selection strategy
#' and termination rules based on binary search algorithm.
#'
#' @seealso [n01_bank()] to build the bank, [n01_methods()] for the eight
#'   selection methods, [n01_index()] and [n01_select()] for the per-step
#'   pieces, [n01_estimate()] for the classification, [n01_stop_fixed()] and
#'   [n01_stop_drdsm()] for the rules, [n01_indices()] and
#'   [n01_precision_curve()] for the result, [n01_gnpc_fit()] to calibrate a
#'   bank for the GNPC framework.
#' @family n01 run
#'
#' @examples
#' ## ---- 1) minimal: 12 items, 3 attributes, a fixed length of 5
#' Q    <- n01_gen_Q(K = 3, J = 12, seed = 1)
#' bank <- n01_bank(Q)
#' d    <- n01_gen_data(Q, N = 30, model = "DINA", gs.parm = c(0.2, 0.1),
#'                      seed = 2)
#' out  <- n01_run(bank, d$dat, selection = "DWIR",
#'                 termination = n01_stop_fixed(5), truth = d$attribute,
#'                 seed = 3)
#' out                        # <n01_result>: framework, selection, mean length
#' out$test_length[1:3]       # 5 5 5: the whole condition is fixed
#' out$administered[[1]]      # 5 11 10 9 7 with this seed: distinct items
#' round(n01_indices(out)[c("PMR", "AMR")], 3)   # 0.600 0.822
#'
#' ## ---- 2) a start-up rule, and the two result views
#' a <- n01_run(bank, d$dat, selection = "NDBS", start = "Q",
#'              termination = n01_stop_fixed(5), truth = d$attribute, seed = 5)
#' a$administered[[1]]        # 1 2 8 4 3: items 1 and 2 open the test
#' summary(a)                 # PMR and AMR to four decimals
#' head(as.data.frame(a)[, c("id", "pattern", "correct")], 3)
#' dim(as.data.frame(a))      # 30 rows, one per examinee
#'
#' ## ---- 3) requests that stop the run before item 1
#' tryCatch(n01_run(bank, d$dat), error = function(e) conditionMessage(e))
#' ## "Fixed length (20) exceeds the bank size (12).": the default rule is long
#' tryCatch(n01_run(bank, d$dat, selection = "GNPS", estimator = "npc"),
#'          error = function(e) conditionMessage(e))
#' ## "... belongs to the gnpc framework and does not match estimator npc ..."
#'
#' \donttest{
#' ## ---- 4) a variable-length rule: the test ends when the weights sharpen
#' v <- n01_run(bank, d$dat, selection = "DWIR",
#'              termination = n01_stop_drdsm(0.6, 0.5, max_length = 10),
#'              truth = d$attribute, seed = 6)
#' range(v$test_length)       # 3 10 with this seed, mean about 8.1
#' round(n01_indices(v)[c("PMR", "AMR")], 3)   # 0.600 0.844
#' }
#' @export
n01_run <- function(bank, data,
                    selection = "DWIR",
                    estimator = c("npc", "gnpc", "ppp", "boltzmann"),
                    termination = n01_stop_fixed(20L),
                    start = c("random", "Q", "R"),
                    truth = NULL, seed = NULL,
                    curve = TRUE, R = NULL, first_item = NULL) {
  ## ---- argument checks ----
  ## Everything is validated before the RNG is touched and before any field is
  ## allocated, so a rejected call leaves the RNG stream and the caller's
  ## objects exactly as they were.
  if (!inherits(bank, "n01_bank")) {
    .cdcat_abort("`bank` must be a n01_bank.")
  }
  ## Resolved once here: below, and in the result, `estimator` and `start` are
  ## the full names, so no later comparison has to allow for a prefix.
  estimator <- match.arg(estimator)
  start     <- match.arg(start)
  ## `termination` carries max_length, which sizes the two curve matrices, so a
  ## foreign object cannot be given that contract.
  if (!inherits(termination, "n01_stop")) {
    .cdcat_abort("`termination` must come from ",
                 "`n01_stop_*()`.")
  }
  ## A single non-NA logical: `curve` is used as `if (curve)` and as the
  ## condition for allocating N x max_len fields, so ambiguity is refused.
  if (!is.logical(curve) || length(curve) != 1L || is.na(curve)) {
    .cdcat_abort("`curve` must be TRUE or FALSE.")
  }
  ## Exact registry name, which makes the framework lookup below a single
  ## match; an unknown name fails here with the list of the eight methods.
  selection <- .n01_check_method(selection)

  ## ---- framework pairing ----
  ## The estimator alone decides the framework; the selection method is looked
  ## up in the static registry, where the exact name gives exactly one row, so
  ## `sel_frame` is a length-1 string.
  frame <- if (identical(estimator, "gnpc")) "gnpc" else "npc"
  sel_frame <- n01_methods()$framework[n01_methods()$method == selection]
  ## Run the pairing check before the first item: an n01_sel_gnpc_* function on
  ## a 0/1 irp would score nonsense rather than fail, so the error names the
  ## method, its framework, the estimator and the frame it implies.
  if (!identical(frame, sel_frame)) {
    .cdcat_abort("Selection method ", selection, " belongs to the ", sel_frame,
                 " framework and does not match estimator ", estimator, " (", frame,
                 " framework).")
  }
  ## n01_index() would refuse a missing eta_w too, but only at the first
  ## adaptive step; failing here keeps a GNPC run from starting at all.
  if (identical(frame, "gnpc") && is.null(bank$eta_w)) {
    .cdcat_abort("GNPC framework needs `eta_w` in the bank.")
  }

  ## ---- responses ----
  ## as.matrix() first, so a data frame is accepted, and is.numeric() after it,
  ## so a list column cannot slip through as non-numeric input.
  data <- as.matrix(data)
  if (!is.numeric(data)) .cdcat_abort("`data` must be a numeric matrix.")
  ## Column j must hold the score of item j: the loop indexes data[i, it] by
  ## bank position and never matches columns by name.
  if (ncol(data) != bank$J) {
    .cdcat_abort("`data` has ", ncol(data), " columns but the bank has ", bank$J,
                 " items.")
  }
  ## anyNA() before the range test: an NA would make `any(data < 0 | data > 1)`
  ## NA as well, and `if (NA)` stops with a base R message instead of this one.
  if (anyNA(data)) .cdcat_abort("`data` must not contain NA.")
  ## The check enforces the [0, 1] range only. The administered score is
  ## truncated with as.integer() below, so a value such as 0.5 becomes 0.
  if (any(data < 0 | data > 1)) {
    .cdcat_abort("`data` may only contain 0 and 1.")
  }

  ## Read once and reused by the truth check, the allocation and the main loop,
  ## so the three can never disagree about the number of examinees.
  N <- nrow(data)
  K <- bank$K
  ## ---- true patterns (optional) ----
  ## `truth` never enters selection or estimation; it only fills the two hit
  ## fields and the accuracy indices computed later.
  if (!is.null(truth)) {
    truth <- as.matrix(truth)
    ## Integer storage: the per-step hit test then compares integers, and the
    ## field stored in the result keeps the caller's rows unchanged.
    storage.mode(truth) <- "integer"
    ## Quoting N and K makes a transposed truth distinguishable from one with
    ## the wrong number of examinees.
    if (!all(dim(truth) == c(N, K))) {
      .cdcat_abort("`truth` must be a ", N, " x ", K,
                   " matrix.")
    }
    ## An NA is not caught here: it turns the condition NA and R stops with a
    ## "missing value" error, so the field has to be 0/1 without missing values.
    if (any(truth != 0 & truth != 1)) {
      .cdcat_abort("`truth` may only contain 0 and 1.")
    }
  }

  ## ---- termination bound ----
  ## max_len is read once: it sizes the two curve matrices and bounds the step
  ## loop, and n01_should_stop() applies the same cap again at the end.
  max_len <- termination$max_length
  ## A fixed length beyond the bank is a design error and is reported first.
  ## The max_length of a variable rule is only a safeguard, so exceeding it
  ## warns and the bank size caps the test instead.
  if (identical(termination$type, "fixed") && termination$length > bank$J) {
    .cdcat_abort("Fixed length (", termination$length, ") exceeds the bank size (",
                 bank$J, ").")
  }
  ## call. = FALSE: point at the user's call, not at this line of the package.
  if (max_len > bank$J) {
    warning("The test length cap (", max_len, ") exceeds the bank size (", bank$J,
            "); at most ", bank$J, " items can be administered.", call. = FALSE)
  }
  ## Seeded only after every check above: a rejected call must not move the
  ## caller's RNG stream.
  if (!is.null(seed)) set.seed(seed)
  ## Coerced before the length and range tests, so 3.0 passes and an NA is
  ## caught by anyNA() rather than by a comparison that would give NA.
  if (!is.null(first_item)) {
    first_item <- as.integer(first_item)
    if (length(first_item) != nrow(data) || anyNA(first_item) ||
        any(first_item < 1L | first_item > bank$J)) {
      .cdcat_abort("`first_item` must be an integer vector of length N with values in 1..", bank$J,
                   ".")
    }
  }


  ## ---- result storage ----
  ## est_out takes its column names from bank$ks, so row i stays a row of the
  ## pattern table and its K attributes are addressable as A1..AK.
  est_out  <- matrix(NA_integer_, N, K, dimnames = list(NULL, colnames(bank$ks)))
  ## One weight per row of bank$ks, that is 2^K columns in the same order.
  w_out    <- matrix(NA_real_, N, nrow(bank$ks))
  ## test_len is filled from length(used) and n_steps from the step counter, so
  ## the two agree by construction; n_steps is kept for the plotting helpers.
  test_len <- integer(N)
  n_steps  <- integer(N)
  ## N x max_len and only column t is ever written, so the columns past the
  ## stopping step stay NA: that is the documented shape of both fields.
  hit_pat  <- if (curve) matrix(NA, N, max_len) else NULL
  hit_att  <- if (curve) matrix(NA_integer_, N, max_len) else NULL
  ## Histories are lists, one vector per examinee, because a variable-length
  ## rule gives a different length to every examinee.
  administered <- vector("list", N)
  responses_l  <- vector("list", N)

  ## Started after the allocation, so `elapsed` measures the examinee loop.
  t_begin <- Sys.time()

  ## ---- main loop: one examinee at a time ----
  for (i in seq_len(N)) {
    ## Per-examinee state, reset here: `used` and `given` grow in lockstep, so
    ## used[p] was scored given[p] for every position p.
    k_rule <- 0L        # number of items chosen by the Q/R rule (fixed first item excluded)
    used  <- integer(0)
    given <- integer(0)
    ## NULL means "nothing answered yet": n01_select() rebuilds it when a
    ## method that reads the estimate needs one.
    est   <- NULL

    ## ---- one step ----
    ## The bound mirrors n01_should_stop()'s max_length cap; the test usually
    ## stops earlier, and an exhausted bank can stop it earlier still.
    for (t in seq_len(max_len)) {
      ## Recomputed every step: O(J) work against the O(J 2^K) of the index, and
      ## it keeps the adaptive methods from having to track a used mask.
      cand <- setdiff(seq_len(bank$J), used)
      ## Bank exhausted, which can happen when max_len > bank$J: stop before
      ## asking a method to choose from an empty set.
      if (!length(cand)) break

      ## Item choice, in priority order: fixed first item, start-up rule,
      ## adaptive method. The branches are exclusive, so exactly one item is
      ## appended per step.
      if (t == 1L && !is.null(first_item)) {
        ## Fixed first item: only a common first-item set makes the two runs
        ## comparable item by item.
        it <- first_item[i]
      } else if (start %in% c("Q", "R") && k_rule < K) {
        ## Start-up phase: k_rule counts only rule-chosen items, so the fixed
        ## first item does not use up a step.
        k_rule <- k_rule + 1L
        ## The target is rebuilt from the whole history at every start-up step,
        ## because n01_startup_target() keeps an already measured attribute only
        ## after a correct single-attribute item and a Bernoulli(0.5) draw.
        target <- n01_startup_target(bank, start, used, given, k_rule, R = R)
        ## Score the candidates only, then map the winning position back through
        ## `cand`: which.max() takes the first maximum in item order, so the
        ## start-up choice is deterministic and never draws.
        score  <- n01_startup_score(bank, target)[cand]
        it     <- cand[which.max(score)]
      } else if (t == 1L && identical(start, "random")) {
        ## Uniform over the unanswered items, not over 1..J, so a fixed
        ## first_item or an exhausted bank cannot bias the draw.
        it <- cand[sample.int(length(cand), 1L)]
      } else {
        ## Adaptive step: n01_select() scores, masks the answered items and
        ## breaks ties at random. Passing `est` avoids its internal default-NPC
        ## rebuild, which would contradict `estimator = "gnpc"`.
        it <- n01_select(bank, selection, given, used, est = est,
                         candidates = cand)
      }

      ## Append the item and its score in the same order; data[i, it] is that
      ## item's score because the bank ordered the columns by item.
      used  <- c(used, it)
      given <- c(given, as.integer(data[i, it]))
      ## Classify from the whole history, not incrementally: the two marginal
      ## estimators are not a running update.
      est   <- n01_estimate(bank, given, used, method = estimator)

      ## Written after every item, so a break on this step leaves t as the
      ## observed length; test_len is recomputed from length(used) below.
      n_steps[i] <- t
      ## Only when `curve` and `truth`: hit_pattern is the all-attributes
      ## match, hit_attr the number of correct attributes, that is K minus
      ## the Hamming distance between the estimate and the truth.
      if (curve && !is.null(truth)) {
        hit_pat[i, t] <- all(est == truth[i, ])
        hit_att[i, t] <- sum(est == truth[i, ])
      }
      ## The stop check comes last, so a fixed length of L always records L
      ## items and hit_pattern[i, L] equals est[i, ] == truth[i, ].
      if (n01_should_stop(termination, bank, given, used, t, frame = frame)) break
    }

    ## ---- close the examinee ----
    ## `est` holds the estimate after the last item. The NULL fallback is
    ## defensive only: a non-empty bank makes the inner loop run at least once.
    est_out[i, ]     <- if (is.null(est)) NA_integer_ else est
    ## Weights of the final history, normalized: a row sums to 1 and column a
    ## belongs to row a of bank$ks, which is the documented contract.
    w_out[i, ]       <- n01_weights(bank, given, used, frame = frame)
    ## The paths are stored as grown, in administration order; both vectors are
    ## local to this iteration, so they are not shared with the next examinee.
    administered[[i]] <- used
    responses_l[[i]]  <- given
    ## Equal to n_steps[i] by construction, but recomputed from the history
    ## rather than assumed, so the two cannot drift apart.
    test_len[i]       <- length(used)
  }

  ## ---- result object ----
  ## structure() sets the class without copying the fields: `bank` and `truth`
  ## are shared with the caller, and the matrices are the ones filled above.
  out <- structure(
    list(est = est_out, weights = w_out,
         administered = administered, responses = responses_l,
         test_length = test_len, n_steps = n_steps,
         hit_pattern = hit_pat, hit_attr = hit_att,
         bank = bank, truth = truth,
         selection = selection, estimator = estimator, frame = frame,
         first_item = first_item,
         termination = termination, start = start,
         ## difftime() keeps its unit attached, so as.numeric() is needed to
         ## store a plain number of seconds.
         elapsed = as.numeric(difftime(Sys.time(), t_begin, units = "secs")),
         call = match.call()),
    class = "n01_result"
  )
  ## `elapsed` is the historical name; `time` matches the two multi-stage
  ## modules. Adding the field after the class is set keeps it last, as
  ## documented, and leaves the class untouched.
  out$time <- out$elapsed
  out
}


#' Print a dichotomous nonparametric CAT result
#'
#' Shows a compact header of a finished run: the number of examinees and
#' attributes, the framework, the selection method, the estimator, the start
#' rule, the termination type, the mean and the range of the test lengths, and
#' the elapsed time. The test-level indices are deliberately left out; use
#' [summary.n01_result()] or [n01_indices()] for those. It is a display method:
#' it returns `x` invisibly, validates nothing and takes constant time.
#'
#' @param x A `n01_result`, typically from [n01_run()]. A list that does not
#'   carry the class goes to `print.default()` instead, so an ordinary list is
#'   never hijacked; an object that carries the class is printed whether or not
#'   its fields exist.
#' @param ... Ignored, present for S3 consistency, so that a call such as
#'   `print(out, digits = 2)` is accepted rather than failing on an unused
#'   argument; no value passed here changes the output.
#'
#' @return `x`, invisibly. The visible effect is the printed text; the value is
#'   the same object and not a copy, so `identical(print(out), out)` is `TRUE`
#'   and the call can stand inside a pipeline.
#'
#' @details
#' The output has one line per quantity, in this fixed order:
#' \enumerate{
#'   \item the class tag `"<n01_result>"`;
#'   \item `Examinees`: `nrow(x$est)`;
#'   \item `Attributes`: `ncol(x$est)`, that is `K`;
#'   \item `Framework`: `x$frame`, either `"npc"` or `"gnpc"`;
#'   \item `Selection` and `Estimator`: `x$selection` and `x$estimator`;
#'   \item `Start`: `x$start`;
#'   \item `Termination`: `x$termination$type`, the type only, so `fixed`,
#'     `mdrm`, `drdsm` and `ndbi` are told apart but their thresholds are not
#'     shown;
#'   \item `Length`: `round(mean(x$test_length), 2)` together with the range of
#'     `x$test_length`, in items;
#'   \item `Elapsed`: `round(x$elapsed, 1)`, in seconds.
#' }
#' The `Framework` line cannot contradict the `Estimator` line, because the
#' framework is derived from the estimator when the run is built. `Length`
#' reports the observed test length, which equals the fixed length only for a
#' fixed rule and varies for a variable one. The method reads the fields it
#' prints and validates none of them, so a hand-assembled object with missing
#' fields shows a blank or `NaN` and makes `min()` warn instead of raising a
#' clean error; an empty result, `N = 0`, prints `NaN` for the mean and `Inf`
#' to `-Inf` for the range. Cost is ten `cat()` calls and no arithmetic,
#' microseconds at any bank size.
#'
#' @seealso [n01_run()] for the object printed, [summary.n01_result()] and
#'   [print.summary.n01_result()] for the index view, [n01_indices()] for the
#'   numbers themselves.
#' @family n01 result
#'
#' @examples
#' ## ---- 1) the header of a fixed-length condition
#' Q    <- n01_gen_Q(K = 3, J = 12, seed = 1)
#' bank <- n01_bank(Q)
#' d    <- n01_gen_data(Q, N = 20, model = "DINA", gs.parm = c(0.2, 0.1),
#'                      seed = 2)
#' out  <- n01_run(bank, d$dat, selection = "NDBS",
#'                 termination = n01_stop_fixed(4), truth = d$attribute,
#'                 seed = 3)
#' print(out)                 # ten lines, and no PMR / AMR
#'
#' ## ---- 2) the value returned is the result itself
#' p <- print(out)
#' identical(p, out)          # TRUE: print() returns invisibly
#'
#' ## ---- 3) nothing is validated: a missing field shows as NaN
#' fake <- structure(list(est = matrix(1L, 2, 2), frame = "npc",
#'                        selection = "X", estimator = "npc", start = "random",
#'                        termination = list(type = "fixed"), elapsed = 0.5),
#'                   class = "n01_result")
#' suppressWarnings(print(fake))   # Length NaN, range Inf to -Inf
#' @export
print.n01_result <- function(x, ...) {
  ## Display only: each line reads one field and none is validated, so a
  ## hand-assembled result prints a blank or NaN instead of failing.
  cat("<n01_result>\n")
  cat("  Examinees  :", nrow(x$est), "\n")
  cat("  Attributes :", ncol(x$est), "\n")
  cat("  Framework  :", x$frame, "\n")
  cat("  Selection  :", x$selection, "\n")
  cat("  Estimator  :", x$estimator, "\n")
  cat("  Start      :", x$start, "\n")
  cat("  Termination:", x$termination$type, "\n")
  ## round() is display only: the stored test lengths keep their values. With
  ## N = 0 the mean is NaN and min()/max() warn and return Inf / -Inf.
  cat("  Length     : mean", round(mean(x$test_length), 2),
      "(range", min(x$test_length), "-", max(x$test_length), "items)\n")
  cat("  Elapsed    :", round(x$elapsed, 1), "s\n")
  ## invisible(x) returns the result itself, so print(out) can stand inside a
  ## pipeline without altering the object.
  invisible(x)
}


#' Summarize a dichotomous nonparametric CAT result
#'
#' Computes the test-level indices of a finished run with [n01_indices()] and
#' packages them with a copy of the test lengths and of the settings, so that
#' [print.summary.n01_result()] can show the condition in a few lines. Nothing
#' is re-fitted and the result object itself is not kept: the summary is a
#' view, and `est`, `weights`, `administered` and `responses` stay where the
#' run left them. The number of indices depends on the run: true patterns add
#' `PMR`, `AMR` and the per-attribute `ACCR` block.
#'
#' @param object A `n01_result`, typically from [n01_run()]. It must carry
#'   `est`, `truth`, `test_length`, `selection`, `estimator`, `frame` and
#'   `termination`, which every result of [n01_run()] does. An object that
#'   carries the class but lacks those fields fails inside [n01_indices()] with
#'   an ordinary R error, because the method itself validates nothing; a list
#'   without the class is not summarized here at all and goes to the generic.
#' @param ... Ignored, present for S3 consistency, so that an extra argument is
#'   accepted rather than rejected as unused; no value passed here changes the
#'   summary.
#'
#' @return An object of class `summary.n01_result`, a list with elements:
#'   \describe{
#'     \item{`indices`}{named numeric vector from [n01_indices()] with its
#'       default exposure threshold, so the tenth name is `over_02`: `n`,
#'       `items`, `test_length_mean`, `test_length_sd`, `exposure_max`,
#'       `exposure_mean`, `over_02`, `unused_items`, `TOR` and `chi2`, plus
#'       `PMR`, `AMR` and `ACCR1` to `ACCRK` when the result carries `truth`,
#'       which makes fifteen entries at `K = 3`.}
#'     \item{`test_length`}{integer vector of length `N`: `object$test_length`
#'       copied, one observed test length per examinee.}
#'     \item{`method`}{character scalar, `object$selection`, the selection
#'       method as registered, for example `"DWIR"`.}
#'     \item{`estimator`}{character scalar, `object$estimator`, for example
#'       `"npc"`, `"ppp"` or `"gnpc"`.}
#'     \item{`frame`}{character scalar, `object$frame`, either `"npc"` or
#'       `"gnpc"`.}
#'     \item{`termination`}{character scalar, the type of the rule, so
#'       `"fixed"` for a fixed-length run; the thresholds are not carried.}
#'   }
#'   Printing the object returns it invisibly.
#'
#' @details
#' The number of indices therefore depends on `truth`: without true patterns
#' only the ten design and exposure indices exist, because `PMR` and `AMR` need
#' something to compare with. That is exactly the condition
#' [print.summary.n01_result()] tests, so a run without `truth` prints one
#' "PMR/AMR : truth required" line instead of two values. The exposure entry
#' keeps the name that [n01_indices()] gives it, `over_02` for the default
#' `over = 0.2`; the summary does not expose `over`, so a different threshold
#' means calling [n01_indices()] directly. The per-item curve is not part of
#' the summary either; use [n01_precision_curve()] for the length-by-length
#' view, which needs `truth` and `curve = TRUE` in the run. `method`,
#' `estimator`, `frame` and `termination` are copies of strings, so renaming a
#' result after the summary was built does not change it. Cost is one
#' [n01_indices()] call, `O(N K + J)`, microseconds at any practical size.
#'
#' @seealso [n01_indices()] for the numbers, [print.summary.n01_result()] for
#'   the printout, [n01_precision_curve()] for the curve, [n01_run()] for the
#'   object summarized.
#' @family n01 result
#'
#' @examples
#' ## ---- 1) a run with truth: fifteen indices
#' Q    <- n01_gen_Q(K = 3, J = 12, seed = 1)
#' bank <- n01_bank(Q)
#' d    <- n01_gen_data(Q, N = 30, model = "DINA", gs.parm = c(0.2, 0.1),
#'                      seed = 2)
#' out  <- n01_run(bank, d$dat, selection = "DWIR",
#'                 termination = n01_stop_fixed(5), truth = d$attribute,
#'                 seed = 3)
#' s <- summary(out)
#' class(s)                       # "summary.n01_result"
#' length(s$indices)              # 10 + PMR + AMR + 3 ACCR = 15
#' s$indices[c("PMR", "AMR")]     # 0.600 / 0.822 with this seed
#'
#' ## ---- 2) the same run without truth: ten indices, no accuracy
#' out2 <- n01_run(bank, d$dat, selection = "DWIR",
#'                 termination = n01_stop_fixed(5), seed = 3)
#' s2 <- summary(out2)
#' length(s2$indices)             # 10
#' names(s2$indices)[1:3]         # n, items, test_length_mean
#' s2                             # prints "PMR/AMR  : truth required"
#' @export
summary.n01_result <- function(object, ...) {
  ## All indices come from n01_indices(); this method only packages them with a
  ## copy of the test lengths and the four strings that label the condition.
  idx <- n01_indices(object)
  out <- list(indices = idx, test_length = object$test_length,
              method = object$selection, estimator = object$estimator,
              frame = object$frame, termination = object$termination$type)
  ## A class of its own, so print.summary.n01_result() can dispatch on it while
  ## the run object itself stays untouched.
  class(out) <- "summary.n01_result"
  out
}


#' Print a dichotomous nonparametric CAT summary
#'
#' Prints a `summary.n01_result` as a short block: one line naming the
#' selection method, the framework and the estimator, then the termination
#' type, the mean and the range of the test lengths and, when the run carried
#' true patterns, `PMR` and `AMR` to four decimal places. Without `truth` the
#' last two lines collapse into a single "PMR/AMR : truth required" line. It is
#' a display method: it returns `x` invisibly and recomputes nothing.
#'
#' @param x A `summary.n01_result`, typically from [summary.n01_result()]. It
#'   must carry `method`, `frame`, `estimator`, `termination`, `test_length`
#'   and `indices`; a hand-assembled list with missing fields prints blanks
#'   instead of raising, because nothing is validated here.
#' @param ... Ignored, present for S3 consistency; no value passed here changes
#'   the output.
#'
#' @return `x`, invisibly, so `identical(print(s), s)` is `TRUE` and the call
#'   can stand inside a pipeline.
#'
#' @details
#' The output has this fixed order:
#' \enumerate{
#'   \item the class tag `"<summary.n01_result>"`;
#'   \item `Method`: `x$method`, the frame and `x$estimator` on one line, for
#'     example `DWIR in the npc framework, estimator npc`;
#'   \item `Termination`: `x$termination`, the type string, so the thresholds
#'     of a variable rule are not shown;
#'   \item `Length`: the mean to two decimals and the range of `x$test_length`,
#'     in items;
#'   \item `PMR` and `AMR`: `x$indices[["PMR"]]` and `x$indices[["AMR"]]` to
#'     four decimals, or the single line `PMR/AMR  : truth required` when the
#'     index vector has no `PMR` entry.
#' }
#' Only two indices are printed although `x$indices` holds ten without `truth`
#' and fifteen with it: the design and exposure indices are kept in the vector
#' for the reader who asks for them, and printing all of them would repeat
#' [n01_indices()]. Read `x$indices` for the rest, for example
#' `x$indices[["TOR"]]` or `x$indices[["exposure_max"]]`. Rounding is display
#' only, the stored values are untouched, and an `NA` index prints as `NA`.
#' Cost is a handful of `cat()` calls and no arithmetic.
#'
#' @seealso [summary.n01_result()] for the object, [n01_indices()] for the full
#'   vector, [print.n01_result()] for the header of the run itself.
#' @family n01 result
#'
#' @examples
#' ## ---- 1) a summary with truth prints PMR and AMR
#' Q    <- n01_gen_Q(K = 3, J = 12, seed = 1)
#' bank <- n01_bank(Q)
#' d    <- n01_gen_data(Q, N = 30, model = "DINA", gs.parm = c(0.2, 0.1),
#'                      seed = 2)
#' out  <- n01_run(bank, d$dat, selection = "NDBS",
#'                 termination = n01_stop_fixed(4), truth = d$attribute,
#'                 seed = 3)
#' print(summary(out))            # tag plus five lines, PMR and AMR to 4 dp
#'
#' ## ---- 2) the value returned is the summary itself
#' s <- summary(out)
#' identical(print(s), s)         # TRUE: print() returns invisibly
#'
#' ## ---- 3) without truth the accuracy block is a single line
#' out2 <- n01_run(bank, d$dat, selection = "NDBS",
#'                 termination = n01_stop_fixed(4), seed = 3)
#' print(summary(out2))           # "PMR/AMR  : truth required"
#' @export
print.summary.n01_result <- function(x, ...) {
  ## Same contract as the other print methods: read the fields, validate
  ## nothing, return `x` invisibly.
  cat("<summary.n01_result>\n")
  cat("  Method     :", x$method, "in the", x$frame, "framework, estimator", x$estimator, "\n")
  cat("  Termination:", x$termination, "\n")
  cat("  Length     : mean", round(mean(x$test_length), 2),
      "(range", min(x$test_length), "-", max(x$test_length), "items)\n")
  ## n01_indices() adds PMR and AMR only when the run carried truth, so the
  ## names of the index vector are the test for which block to print.
  if ("PMR" %in% names(x$indices)) {
    ## Four decimals are a display choice, and unname() drops the names that the
    ## two labels on the left already show.
    cat("  PMR      :", round(unname(x$indices[["PMR"]]), 4), "\n")
    cat("  AMR      :", round(unname(x$indices[["AMR"]]), 4), "\n")
  } else {
    cat("  PMR/AMR  : truth required\n")
  }
  invisible(x)
}


#' Coerce a nonparametric CAT result to a data frame
#'
#' Reshapes a finished run into the one-row-per-examinee layout used for
#' reporting and plotting: the estimated pattern as a 0/1 string, the observed
#' test length, the true pattern and a correctness flag when `truth` is
#' available, one integer column per attribute with its true counterpart, and
#' the two settings that label the condition. It reads `est`, `truth`,
#' `test_length`, `selection` and `estimator` and nothing else, so no index is
#' recomputed and no per-item trace is kept.
#'
#' @param x A `n01_result`, typically from [n01_run()]. It must carry `est`
#'   (the `N x K` integer matrix), `test_length`, `selection` and `estimator`,
#'   and it may carry `truth`; that is exactly what [n01_run()] returns. The
#'   width of the result comes from `ncol(x$est)`, not from the bank.
#' @param ... Ignored, present for S3 consistency with the
#'   [as.data.frame()] generic; no value passed here changes the frame.
#'
#' @return A data frame with one row per examinee and the columns, in this
#'   order:
#'   \describe{
#'     \item{`id`}{integer examinee index, `1..N`, in the row order of `est`.}
#'     \item{`test_length`}{integer, the number of items the examinee answered,
#'       `x$test_length`.}
#'     \item{`pattern`}{character, the estimated pattern as a `K`-character 0/1
#'       string such as `"101"`, without separators.}
#'     \item{`true_pattern`}{character, the same encoding of the true pattern;
#'       present only when the result carries `truth`.}
#'     \item{`correct`}{logical, `TRUE` when `pattern` equals `true_pattern`,
#'       that is the per-examinee copy of `PMR`; present only with `truth`.}
#'     \item{`est_A1` to `est_AK`}{integer 0/1, one column per attribute of
#'       `est`, numbered by position.}
#'     \item{`true_A1` to `true_AK`}{integer 0/1, the corresponding columns of
#'       `truth`; only with `truth`. Each one follows its `est_A` partner, so
#'       the attribute block reads `est_A1`, `true_A1`, `est_A2`, and so on.}
#'     \item{`selection`, `estimator`}{character, the effective settings,
#'       repeated on every row.}
#'   }
#'   `stringsAsFactors` is `FALSE`, row `i` always describes examinee `i`, and
#'   no column is `NA` because every examinee answers at least one item.
#'
#' @details
#' The coercion is lossless for the pattern and lossy for the item trace:
#' `administered` and `responses` stay lists and do not become columns, so the
#' frame cannot be used to replay a test, and `weights` is dropped as well. The
#' accuracy columns are the same comparison that [n01_indices()] makes, so
#' `mean(df$correct)` equals `PMR`, and `correct[i]` equals
#' `hit_pattern[i, test_length[i]]`, the last recorded point of the curve, when
#' the run was made with `curve = TRUE` and `truth`. Pattern strings are built
#' with `paste0()` over the columns of `est`, so a `K = 3` run gives strings of
#' exactly three characters and sorting them orders by attribute `A1` first.
#' Column names are numbered by position rather than taken from `colnames(est)`,
#' which the run itself sets to `A1`...`AK`; a hand-assembled result with a
#' narrower `est` therefore yields fewer attribute columns and no error. The
#' frame has `K + 5` columns without `truth` and `2 K + 7` with it, which is
#' eight and thirteen at `K = 3`. Cost is `O(N K)` string work and one loop
#' over `K`, milliseconds at the `N` used in practice.
#'
#' @seealso [n01_run()] for the object, [n01_indices()] for `PMR` and `AMR`,
#'   [n01_precision_curve()] for the per-length view, [summary.n01_result()] for
#'   the printed summary.
#' @family n01 result
#'
#' @examples
#' ## ---- 1) one row per examinee, attribute block interleaved
#' Q    <- n01_gen_Q(K = 3, J = 12, seed = 1)
#' bank <- n01_bank(Q)
#' d    <- n01_gen_data(Q, N = 20, model = "DINA", gs.parm = c(0.2, 0.1),
#'                      seed = 2)
#' out  <- n01_run(bank, d$dat, selection = "DWIR",
#'                 termination = n01_stop_fixed(5), truth = d$attribute,
#'                 seed = 3)
#' df   <- as.data.frame(out)
#' names(df)                      # id, test_length, pattern, true_pattern, ...
#' head(df[, c("id", "pattern", "correct")], 3)
#' dim(df)                        # 20 13: 2 K + 7 columns at K = 3
#'
#' ## ---- 2) the accuracy column is PMR, examinee by examinee
#' mean(df$correct)               # equals PMR, the row-test accuracy
#' n01_indices(out)[["PMR"]]
#'
#' ## ---- 3) without truth there is no accuracy block
#' out2 <- n01_run(bank, d$dat, selection = "DWIR",
#'                 termination = n01_stop_fixed(5), seed = 3)
#' df2  <- as.data.frame(out2)
#' names(df2)                     # 8 columns: 3 + 3 + 2, no truth block
#' @export
as.data.frame.n01_result <- function(x, ...) {
  ## Structurally identical to p01 / ppoly / npoly:
  ## id, length, pattern, true pattern, interleaved attributes, settings.
  ## The width comes from `est`, not from the bank, so a hand-built result with
  ## fewer attribute columns yields a narrower frame instead of failing.
  K <- ncol(x$est)
  ## apply(..., 1L, ...) walks the rows, so row i of the frame still describes
  ## examinee i and `pattern` is a K-character string such as "101".
  out <- data.frame(
    id          = seq_len(nrow(x$est)),
    test_length = x$test_length,
    pattern     = apply(x$est, 1L, paste0, collapse = ""),
    stringsAsFactors = FALSE
  )
  ## The truth block is inserted before the attribute block, which is why the
  ## columns below end up interleaved as est_A1, true_A1, est_A2, ...
  if (!is.null(x$truth)) {
    out$true_pattern <- apply(x$truth, 1L, paste0, collapse = "")
    out$correct <- out$pattern == out$true_pattern
  }
  ## Names are positional and never taken from colnames(x$est); with truth the
  ## true_A partner follows its est_A column immediately.
  for (k in seq_len(K)) {
    out[[paste0("est_A", k)]] <- x$est[, k]
    if (!is.null(x$truth)) out[[paste0("true_A", k)]] <- x$truth[, k]
  }
  ## Repeated scalars: data.frame() recycles a length-1 column to N rows, so
  ## every row carries the settings of its condition.
  out$selection   <- x$selection
  out$estimator   <- x$estimator
  out
}
