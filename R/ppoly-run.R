# =============================================================================
# ppoly-run.R  --  main loop of a polytomous CD-CAT
# -----------------------------------------------------------------------------
# For every examinee:
#   1. the first item is random (or fixed by `first_item`)
#   2. estimate the attributes -> selection index -> take the maximum -> administer
#   3. stop once the termination rule is met
#
# Fixing the first item (needed for replication): pass the same vector as
# `first_item` and all five methods use the same first items, which removes
# the differences caused by drawing different first items.
#
# Isolation from p01: no call to p01_* / n01_* / seqg_*.
# =============================================================================


#' Run one polytomous parametric CD-CAT condition
#'
#' Runs one complete adaptive test for `N` simulees against a single bank and
#' records the per-item trace, in the parametric polytomous framework of
#' Gao et al. (2019): a category-level Q-matrix, a sequential item response
#' model and the five KL / GDI item-selection rules. The bank must carry its
#' category probabilities, so it comes from [ppoly_bank()],
#' [ppoly_bank_from_parms()] or [ppoly_fit()]; this function never calibrates
#' anything and never calls the GDINA package itself.
#'
#' For every examinee the first item is fixed or drawn at random; the loop then
#' updates the posterior over the `2^K` patterns, estimates the attribute
#' pattern with MLE, MAP or EAP, checks the termination rule, scores every
#' remaining candidate with the chosen index and administers the best one.
#' Classification, selection and stopping are separate steps owned by
#' [ppoly_estimate()], [ppoly_index()] and [ppoly_should_stop()], which this
#' function calls in that order. Unlike [ppoly_index()], which scores one step
#' and returns a vector, this function owns the loop, the quota ledger and the
#' result object.
#'
#' Reproducibility needs `seed`: random first items and every selection tie
#' consume random numbers. The default rule fixes the test at 20 items, which is
#' longer than many example banks, so a short bank needs a smaller
#' [ppoly_stop_fixed()] or an adaptive rule.
#'
#' @param bank An `ppoly_bank`, typically built by [ppoly_bank()],
#'   [ppoly_bank_from_parms()] or [ppoly_fit()]. The loop reads `probs` (a list
#'   of length `J` whose element `j` is a `(m_j + 1) x 2^K` probability matrix),
#'   `patterns`, `max_score`, `K`, `J`, and the two selection tables `kl` (a
#'   `J x 2^K x 2^K` array of pattern-to-pattern KL terms) and `above` (a
#'   `J x 2^K` matrix of probabilities of scoring above zero). [ppoly_bank()]
#'   derives all of them from `Qc` and `probs`, so a fitted bank and a
#'   hand-built one both work; anything that is not an `ppoly_bank` raises an
#'   error. The bank is not modified: the result keeps a copy without the heavy
#'   `fit` element.
#' @param data The response matrix of the simulees: an `N x J` numeric matrix or
#'   data frame, `data[i, j]` being the score of examinee `i` on item `j` in
#'   bank order, so column `j` must belong to item `j`. Entries must be whole
#'   numbers in `0..bank$max_score[j]` and must not be `NA`. The matrix has to
#'   cover the whole bank, not only the administered columns; the columns never
#'   administered are simply not read. A wrong number of columns, a negative or
#'   non-integer entry or a score above the item maximum raises an error, and
#'   the message names the offending item.
#' @param selection Item selection method, a character scalar matched
#'   case-insensitively: `"KL"`, `"PWKL"` (default), `"HKL"`, `"MPWKL"` or
#'   `"GDI"`, the five methods of Gao et al. (2019) listed by
#'   [ppoly_methods()]. The first four form the KL family: `"KL"` is the
#'   unweighted inner divergence, and `"PWKL"`, `"HKL"` and `"MPWKL"` reweight
#'   it by the posterior, by an inverse distance or by a second posterior
#'   factor; `"GDI"` instead scores the posterior variance of the indicator that
#'   an item scores above zero. At each step the next item is the candidate
#'   with the largest index of [ppoly_index()]. An unknown value raises an
#'   error that lists the available methods.
#' @param termination A termination rule created by [ppoly_stop_fixed()],
#'   [ppoly_stop_mdrm()], [ppoly_stop_drdsm()] or [ppoly_stop_ndbi()]; anything
#'   else raises an error. A fixed rule administers exactly `length` items and
#'   is validated before the run, so a fixed length above `bank$J` is an error.
#'   The adaptive rules are re-evaluated after every item through
#'   [ppoly_should_stop()] and stop at the latest after `max_length` items, where
#'   a `max_length` above `bank$J` only warns: the bank itself caps the test at
#'   `J` items. Note that the default `ppoly_stop_fixed(20L)` does not fit a
#'   bank with fewer than 20 items.
#' @param quota Item-type quota for a fixed-length test, or `NULL` (default) for
#'   no restriction. A named integer vector whose names are category counts and
#'   whose values are item counts, for example `c("2" = 7, "3" = 7, "4" = 6)`;
#'   the type of an item is its number of categories, `bank$max_score + 1`. The
#'   sum of `quota` must equal the fixed length, every named category count must
#'   occur in the bank and no value may exceed the number of such items; `quota`
#'   is only valid with a fixed-length rule. The quota is a per-examinee budget:
#'   it is reset for every examinee, the candidate set is restricted to
#'   categories with a positive balance, and a random first item is drawn only
#'   from the covered categories (with `first_item`, an uncovered first item is
#'   an error). The realized composition is stored in `quota_used`; the
#'   semantics match `quota` in the nonparametric module. Each violation raises
#'   its own error.
#' @param estimator Attribute estimator, one of `"MLE"`, `"MAP"` or `"EAP"`,
#'   matched by [match.arg()]; the default is `"MLE"`, the first element of the
#'   default vector. It is applied after every item and once more at the end
#'   ([ppoly_estimate()]), so it supplies both the labels in `est` and the
#'   reference pattern of the KL-family indices. With the uniform prior used
#'   here MAP returns the same pattern as MLE, so the two differ only if a prior
#'   is supplied to [ppoly_estimate()] directly; EAP rounds the marginal
#'   posterior of every attribute at 0.5 and often differs on short tests. The
#'   estimator never changes the posterior weights of `post`.
#' @param truth True attribute patterns, an `N x K` 0/1 matrix with the same rows
#'   as `data`, or `NULL` (default) when they are unknown. `truth` never
#'   influences estimation, selection or stopping: it is copied into the result
#'   and enables the per-item hit records and, through [ppoly_indices()], `PMR`,
#'   `AMR` and `ACCR1` to `ACCRK`. Only its dimensions are checked, so a matrix
#'   that is not 0/1 silently yields meaningless hit records, while a wrong
#'   shape raises an error.
#' @param first_item Integer vector of length `N` giving the item administered
#'   first to each examinee, each in `1..bank$J`, or `NULL` (default) for a
#'   random first item. Holding the first item constant across conditions makes
#'   two runs differ only in their later selection steps, which is the only fair
#'   way to compare two selection methods. A length other than `N`, an `NA` or
#'   an index outside `1..bank$J` raises an error, and with a quota the category
#'   count of every supplied first item must be covered by `quota`.
#' @param seed Random seed, an integer or `NULL` (default). `NULL` uses the
#'   current RNG state, so repeated calls differ; an integer calls [set.seed()]
#'   first and makes the whole run reproducible (random first items and
#'   selection ties). The RNG state is left changed after the call.
#' @param curve Logical scalar, default `TRUE`: record the per-item hits
#'   `hit_pattern` and `hit_attr`, which [ppoly_precision_curve()] needs. It has
#'   no effect when `truth` is `NULL` (both fields stay `NULL`); set it to
#'   `FALSE` to save `N x Lmax` logicals and `N x Lmax` integers.
#'
#' @return An object of class `ppoly_result`, a list with elements, where
#'   `Lmax` below is the fixed length or `termination$max_length`:
#'   \describe{
#'     \item{`est`}{`N x K` integer matrix of 0/1 estimates; row `i` is the
#'       pattern of examinee `i` after the last item that examinee answered,
#'       which is also the estimate behind `hit_pattern[i, test_length[i]]`.}
#'     \item{`post`}{`N x 2^K` numeric matrix of posterior weights after the
#'       last item; row `i` sums to 1 and its columns follow the pattern order
#'       of [cdcat_patterns()], i.e. the rows of `bank$patterns`.}
#'     \item{`weights`}{the same matrix as `post`, stored under a second name
#'       for backwards compatibility; it is not a second computation.}
#'     \item{`truth`}{the `truth` argument as supplied, coerced to a matrix, or
#'       `NULL`.}
#'     \item{`administered`}{list of length `N`; element `i` is the integer
#'       vector of item indices answered by examinee `i`, in administration
#'       order and without duplicates, of length `test_length[i]`.}
#'     \item{`responses`}{list of length `N`; element `i` holds the scores of
#'       examinee `i`, aligned with `administered[[i]]`.}
#'     \item{`test_length`}{integer vector of length `N`; element `i` is
#'       `length(administered[[i]])`, equal to the fixed length or at most
#'       `termination$max_length` for the adaptive rules, and never above
#'       `bank$J`.}
#'     \item{`hit_pattern`}{`N x Lmax` logical matrix; `[i, l]` is `TRUE` when
#'       the pattern estimate after `l` items already equals `truth[i, ]`.
#'       Columns beyond `test_length[i]` are `NA`. `NULL` when `truth` is
#'       `NULL` or `curve = FALSE`.}
#'     \item{`hit_attr`}{`N x Lmax` integer matrix; `[i, l]` is the number of
#'       attributes already correct after `l` items, in `0..K`; same `NA`
#'       pattern and the same `NULL` rules as `hit_pattern`.}
#'     \item{`n_steps`}{alias of `test_length`, kept for the curve helpers.}
#'     \item{`bank`}{the input bank with the `fit` element (the GDINA object,
#'       several hundred kilobytes) removed; the remaining matrices are shared
#'       with the original object, which is not modified. This copy is what
#'       [ppoly_indices()] and [ppoly_precision_curve()] read.}
#'     \item{`selection`, `estimator`, `termination`}{the effective settings:
#'       `selection` upper-cased, `estimator` matched by [match.arg()], and the
#'       rule object itself.}
#'     \item{`first_item`}{the argument as supplied, or `NULL` when the first
#'       items were random; in that case the actual first items are the leading
#'       elements of `administered`.}
#'     \item{`quota`, `quota_used`}{the validated quota (`NULL` when none) and,
#'       when a quota was given, an `N x length(quota)` integer matrix whose
#'       column names are the category counts and whose entries count the items
#'       of that type used by each examinee; every row equals `quota` by
#'       construction, and `quota_used` is `NULL` otherwise.}
#'     \item{`time`}{numeric scalar, elapsed wall-clock seconds of the run.}
#'   }
#'   `print()` shows a short header, `summary()` adds the indices of
#'   [ppoly_indices()], and `as.data.frame()` gives one row per examinee.
#'
#' @details
#' \strong{The loop.} For each examinee, in this order:
#' \enumerate{
#'   \item administer the first item, `first_item[i]` or a uniform draw from
#'     `1..bank$J` (from the quota-covered categories when `quota` is set), and
#'     record its score;
#'   \item update the posterior with [ppoly_post()] and the pattern estimate
#'     with [ppoly_estimate()];
#'   \item record the hit at the current test length, only when `truth` is given
#'     and `curve = TRUE`;
#'   \item stop when [ppoly_should_stop()] says so, or when all `J` items have
#'     been answered;
#'   \item score every candidate with [ppoly_index()], drop the answered items
#'     and, with a quota, the categories whose balance has reached 0, then
#'     administer a candidate with the largest score, breaking ties uniformly at
#'     random.
#' }
#' Step (1) guarantees at least one item per examinee, and the estimate is
#' refreshed before the stop check, so `test_length[i]` is at least 1 and the
#' last recorded hit agrees with `est[i, ]`.
#'
#' \strong{The posterior.} With
#' \eqn{\pi_0(\alpha_c) = 2^{-K}} the uniform prior and \eqn{j_1, \dots, j_t}
#' the items answered so far,
#' \deqn{\pi_t(\alpha_c) = \frac{\pi_0(\alpha_c) \prod_{s=1}^{t}
#'   P(X_{j_s} = x_s \mid \alpha_c)}{\sum_{c'=1}^{2^K} \pi_0(\alpha_{c'})
#'   \prod_{s=1}^{t} P(X_{j_s} = x_s \mid \alpha_{c'})},}
#' where \eqn{P(X_j = b \mid \alpha_c)} is row \eqn{b + 1} and column \eqn{c}
#' of `bank$probs[[j]]`, the category probabilities of the sequential model of
#' Ma and de la Torre (2016). Every column of `probs[[j]]` sums to one, so the
#' posterior is a proper distribution whenever the response vector has nonzero
#' likelihood under at least one pattern. The three estimators of Gao et al.
#' (2019, Eqs. 15 to 17) all read this posterior: `est` is its mode for MLE and
#' MAP and its rounded marginals for EAP.
#'
#' \strong{Item selection, Eqs. (4) to (14) of Gao et al. (2019).} The next
#' item is
#' \deqn{j_{t+1} = \arg\max_{j \in C_t} I_j(\hat{\alpha}_t, \pi_t),}
#' where \eqn{C_t} is the set of unanswered items, further restricted by the
#' quota, and \eqn{I_j} is `KL`, `PWKL`, `HKL`, `MPWKL` or `GDI`. The whole bank
#' is scored in one vectorised pass by [ppoly_index()], which marks
#' non-candidates with `-Inf`; [ppoly_methods()] says which pieces each method
#' needs. Exact ties are broken uniformly at random among the maximizers, not in
#' bank order, which is why the RNG state matters even with a fixed first item.
#' For the four KL-family methods the current estimate is the reference pattern,
#' so `estimator` can change which items are administered, not only the final
#' labels; `GDI` reads the posterior only.
#'
#' \strong{The quota ledger.} A quota constrains each examinee separately: a
#' fresh balance is taken from `quota` at the start of every examinee, the
#' balance of the administered item's category is decremented, and the candidate
#' set is restricted to categories with a positive balance. Because the quota
#' must sum to the fixed length, a finished test always uses exactly `quota`,
#' which is what `quota_used` records. With a random first item the draw is
#' restricted to the covered categories, so the ledger can never gain a category
#' outside `quota`; an explicit `first_item` in an uncovered category is an
#' error. If the quota ever left no candidate before the target length the run
#' aborts instead of silently shortening the test; with a feasible quota that
#' state is unreachable.
#'
#' \strong{Cost.} Per examinee and step the posterior costs
#' \eqn{O(2^K L_t)} operations and the selection index \eqn{O(J 2^K)}, so a run
#' is linear in `N` and in the test length. Measured on a current laptop,
#' `J = 6`, `K = 3`, `N = 100` and five items take about 0.4 s, and `J = 30`,
#' `K = 5`, `N = 100` and twenty items about 0.7 s. Memory is dominated by
#' `post`, which is `N x 2^K` doubles, plus `N x Lmax` logicals and integers
#' when the hits are recorded. Data generation and calibration are outside
#' these figures.
#'
#' \strong{Errors and warnings.} An error is raised when
#' \itemize{
#'   \item `bank` is not an `ppoly_bank`, or `termination` is not an
#'     `ppoly_stop` object;
#'   \item `selection` is not a method of [ppoly_methods()];
#'   \item `data` is not numeric, contains `NA`, a negative or non-integer
#'     entry, has the wrong number of columns, or holds a score above
#'     `bank$max_score[j]`;
#'   \item `truth` is not `N x K`, or `first_item` has the wrong length, an
#'     `NA` or an index outside `1..bank$J`;
#'   \item a fixed length exceeds `bank$J`;
#'   \item `quota` is unnamed or non-numeric, has non-integer names or values,
#'     negative entries or an all-zero sum, names a category count absent from
#'     the bank, asks for more items than the bank has of that type, is combined
#'     with a non-fixed rule, does not sum to the fixed length, or is combined
#'     with a `first_item` whose category count it does not cover.
#' }
#' A warning is issued when an adaptive rule's `max_length` exceeds `bank$J`;
#' the run then caps the test at `J` items instead of failing. A response
#' vector that gives zero likelihood to every pattern, which can happen when a
#' fitted bank contains exact zeros, makes [ppoly_estimate()] fail and aborts
#' the whole run; that is a property of the bank, not of `estimator`.
#'
#' @references
#' Gao, X., Wang, D., Cai, Y., & Tu, D. (2019). Cognitive diagnostic
#' computerized adaptive testing for polytomously scored items.
#' \emph{Journal of Classification}, 37(3), 709--729.
#' \doi{10.1007/s00357-019-09357-x}
#'
#' Ma, W., & de la Torre, J. (2016). A sequential cognitive diagnosis model for
#' polytomous responses. \emph{British Journal of Mathematical and Statistical
#' Psychology}. \doi{10.1111/bmsp.12070}
#'
#' @seealso [ppoly_bank_from_parms()] and [ppoly_fit()] for the bank;
#'   [ppoly_methods()], [ppoly_index()] and [ppoly_estimate()] for the per-step
#'   pieces; [ppoly_stop_fixed()] and [ppoly_stop_mdrm()] for the rules;
#'   [ppoly_indices()], [ppoly_precision_curve()] and [ppoly_score_accuracy()]
#'   for the results; [summary.ppoly_result()] for the printed summary.
#' @family ppoly run
#'
#' @examples
#' ## ---- 1) minimal condition: 6 items, 3 attributes, fixed length 5
#' Qc   <- ppoly_gen_Qc(J = 6, K = 3, seed = 1)        # 3 categories each
#' cp   <- ppoly_make_parms(Qc, quality = "HD", seed = 2)
#' bank <- ppoly_bank_from_parms(Qc, model = "GDINA", catprob.parm = cp)
#' d    <- ppoly_gen_data(Qc, N = 100, model = "GDINA",
#'                        catprob.parm = cp, seed = 3)
#' out  <- ppoly_run(bank, d$dat, selection = "PWKL",
#'                   termination = ppoly_stop_fixed(5L),
#'                   truth = d$attribute, seed = 4)
#' out                            # selection PWKL, estimator MLE, length 5
#' all(out$test_length == 5L)     # TRUE: the fixed rule always stops at 5
#' max(abs(rowSums(out$post) - 1))          # 2.2e-16: rows are posteriors
#' round(ppoly_indices(out)[c("PMR", "AMR")], 3)   # 0.850 0.943
#'
#' ## ---- 2) a variable-length rule, and three ways to read the result
#' out2 <- ppoly_run(bank, d$dat, selection = "PWKL",
#'                   termination = ppoly_stop_mdrm(t1 = 0.9, max_length = 6L),
#'                   truth = d$attribute, seed = 5)
#' table(out2$test_length)     # lengths 3..6: 42, 9, 11 and 38 examinees
#' summary(out2)               # 15 indices, PMR 0.870 / AMR 0.953
#' head(as.data.frame(out2), 3)     # one row per examinee, est_A* / true_A*
#' round(ppoly_score_accuracy(out2), 3)    # cor 0.921, mae 0.425
#'
#' ## ---- 3) settings that must fail loudly instead of guessing
#' tryCatch(ppoly_run(bank, d$dat), error = function(e) conditionMessage(e))
#' ## "The fixed test length (20) exceeds the number of items in the bank (6)."
#' tryCatch(ppoly_run(bank, d$dat, termination = ppoly_stop_fixed(5L),
#'                    first_item = rep(99L, 100)),
#'          error = function(e) conditionMessage(e))
#' ## "`first_item` must be within 1..6."
#' tryCatch(ppoly_run(unclass(bank), d$dat),
#'          error = function(e) conditionMessage(e))
#' ## "`bank` must be a ppoly_bank."
#'
#' \donttest{
#' ## ---- 4) a quota, and a first item held constant across two methods
#' Qc2 <- ppoly_gen_Qc(J = 30, K = 5, seed = 11,
#'                     n_categories = c("2" = 10, "3" = 10, "4" = 10))
#' cp2 <- ppoly_make_parms(Qc2, quality = "HD", seed = 12)
#' bank2 <- ppoly_bank_from_parms(Qc2, model = "GDINA", catprob.parm = cp2)
#' d2 <- ppoly_gen_data(Qc2, N = 100, model = "GDINA",
#'                      catprob.parm = cp2, seed = 13)
#' q <- c("2" = 7, "3" = 7, "4" = 6)    # names: categories, values: items
#' out_q <- ppoly_run(bank2, d2$dat, "PWKL", ppoly_stop_fixed(sum(q)),
#'                    quota = q, truth = d2$attribute, seed = 14)
#' out_q$quota_used[1:3, ]         # every row is exactly 7 7 6
#' range(out_q$test_length)        # 20 20
#' colSums(out_q$quota_used) / sum(out_q$quota_used)   # 0.35 0.35 0.30
#'
#' set.seed(21)
#' first <- sample.int(bank2$J, nrow(d2$dat), replace = TRUE)
#' a <- ppoly_run(bank2, d2$dat, "PWKL", ppoly_stop_fixed(10L),
#'                truth = d2$attribute, first_item = first, seed = 22)
#' b <- ppoly_run(bank2, d2$dat, "GDI", ppoly_stop_fixed(10L),
#'                truth = d2$attribute, first_item = first, seed = 22)
#' identical(a$administered[[1]][1], b$administered[[1]][1])   # TRUE
#' c(PWKL = ppoly_indices(a)[["PMR"]], GDI = ppoly_indices(b)[["PMR"]])
#' ## 0.95 and 0.89: comparable now, because the first items are shared
#'
#' ## a quota that does not sum to the fixed length is refused
#' tryCatch(ppoly_run(bank2, d2$dat, "PWKL", ppoly_stop_fixed(20L),
#'                    quota = c("2" = 2, "3" = 2, "4" = 2)),
#'          error = function(e) conditionMessage(e))
#' ## "The sum of `quota` (6) must equal the fixed length (20)."
#' }
#' @export
ppoly_run <- function(bank, data, selection = "PWKL",
                      termination = ppoly_stop_fixed(20L),
                      quota = NULL,
                      estimator = c("MLE", "MAP", "EAP"),
                      truth = NULL, first_item = NULL, seed = NULL,
                      curve = TRUE) {
  ## ---- 1) argument checks ----
  ## No random number is drawn before set.seed() below, so an invalid call
  ## fails here and leaves the RNG state untouched.
  if (!inherits(bank, "ppoly_bank")) {
    .cdcat_abort("`bank` must be a ppoly_bank.")
  }
  if (!inherits(termination, "ppoly_stop")) {
    .cdcat_abort("`termination` must be created by ppoly_stop_*().")
  }
  selection  <- toupper(selection)
  estimator  <- match.arg(estimator)
  if (!selection %in% ppoly_methods()$method) {
    .cdcat_abort("Unknown item selection method `", selection, "`.")
  }
  ## ---- data and dimensions ----
  data <- .ppoly_check_dat(data, bank$Qc)
  N <- nrow(data)
  ## truth is only compared later; it never drives estimation, selection
  ## or stopping, so only its shape is validated here.
  if (!is.null(truth)) {
    truth <- as.matrix(truth)
    if (nrow(truth) != N || ncol(truth) != bank$K) {
      .cdcat_abort("`truth` must be an N x K matrix.")
    }
  }
  ## NULL means a random first item per examinee; an explicit vector is
  ## validated once here, so the loop cannot trip over it mid-run.
  if (!is.null(first_item) && length(first_item) != N) {
    .cdcat_abort("`first_item` must have length N.")
  }
  if (!is.null(first_item)) {
    first_item <- as.integer(first_item)
    if (anyNA(first_item) ||
        any(first_item < 1L | first_item > bank$J)) {
      .cdcat_abort("`first_item` must be within 1..", bank$J, ".")
    }
  }
  ## The seed is set before the clock starts and before the first draw:
  ## random first items and tie-breaks both consume the stream, so it has
  ## to come first for the run to be reproducible.
  if (!is.null(seed)) set.seed(seed)
  t_start <- Sys.time()

  if (identical(termination$type, "fixed") &&
      termination$length > bank$J) {
    .cdcat_abort("The fixed test length (", termination$length,
                 ") exceeds the number of items in the bank (", bank$J, ").")
  }
  ## max_len is also the width of the hit matrices, so it must honour the
  ## rule's upper bound even when the run stops earlier. A value above J
  ## only warns: the loop caps the test at J items anyway.
  max_len <- termination$max_length
  if (max_len > bank$J) {
    warning("The maximum test length (", max_len, ") exceeds the number of items ",
            "in the bank (", bank$J, ").", call. = FALSE)
  }

  ## ---- quota validation ----
  cat_of_item <- bank$max_score + 1L                 # categories per item
  quota <- .ppoly_check_quota(quota, termination, cat_of_item, bank)
  ## The ledger is allocated once at full size; the loop fills row i and
  ## never grows it, so all examinees share the same column set.
  quota_used_mat <- if (is.null(quota)) NULL else
    matrix(0L, N, length(quota), dimnames = list(NULL, names(quota)))

  ## The first item must fall in a category covered by the quota, otherwise the
  ## quota table would gain extra columns.
  if (!is.null(quota) && !is.null(first_item)) {
    cl  <- as.character(cat_of_item[as.integer(first_item)])
    bad <- setdiff(unique(cl), names(quota))
    if (length(bad)) {
      .cdcat_abort("The first item's category count (", paste(bad, collapse = "/"),
                   ") is not covered by `quota` (quota covers only ",
                   paste(names(quota), collapse = "/"), " categories).")
    }
  }

  ## ---- result containers ----
  ## Everything is pre-allocated and row i is overwritten in place, so a
  ## run stays linear in N. The NA entries in the hit matrices mark steps
  ## an examinee never reached and are documented as such.
  est       <- matrix(NA_integer_, N, bank$K)
  post_mat  <- matrix(NA_real_, N, nrow(bank$patterns))
  admin     <- vector("list", N)
  resp_list <- vector("list", N)
  n_steps   <- integer(N)
  hit_pat   <- if (curve && !is.null(truth)) matrix(NA, N, max_len) else NULL
  hit_att   <- if (curve && !is.null(truth)) matrix(NA_integer_, N, max_len) else NULL

  ## ---- 2) one examinee at a time ----
  for (i in seq_len(N)) {
    ## used and resp are parallel: position s of each holds the item and
    ## the score of step s, and both grow in lockstep.
    used <- integer(0)
    quota_left <- quota          # reset for every examinee
    resp <- integer(0)
    ## Step 1 is unconditional, so every examinee answers at least one item
    ## and test_length[i] >= 1; the result has no NA pattern to fall back on,
    ## so this invariant is what it relies on.
    ## With a quota, the random first item is drawn only from the covered
    ## categories; otherwise the quota vector would gain an extra entry.
    first <- if (!is.null(first_item)) {
      as.integer(first_item[i])
    } else if (is.null(quota)) {
      sample.int(bank$J, 1L)
    } else {
      cand <- which(as.character(cat_of_item) %in% names(quota))
      cand[sample.int(length(cand), 1L)]
    }
    used <- c(used, first)
    resp <- c(resp, data[i, first])
    if (!is.null(quota_left)) {
      cl <- as.character(cat_of_item[first])
      quota_left[cl] <- quota_left[cl] - 1L
    }

    ## ---- 3) one step: update -> record -> stop check -> select ----
    ## step is the 1-based test length and the column of the hit matrices;
    ## it advances only after a new item is administered.
    step <- 1L
    repeat {
      ## post and cur are recomputed from used on every pass: a test holds
      ## at most max_len <= J items, so a fresh likelihood product is
      ## cheaper and safer than an incremental one.
      post <- ppoly_post(bank, resp, used)
      cur  <- ppoly_estimate(bank, resp, used, method = estimator)

      ## cur is alpha_hat, the reference pattern of the four KL methods
      ## (Eqs. 4, 5, 8 and 10); GDI reads the posterior only. as.integer() on
      ## both sides is deliberate: truth may be double or logical, and
      ## identical() would otherwise call a numerically equal pattern a miss.
      if (curve && !is.null(truth)) {
        hit_pat[i, step] <- identical(as.integer(cur), as.integer(truth[i, ]))
        hit_att[i, step] <- sum(as.integer(cur) == as.integer(truth[i, ]))
      }

      ## The estimate was just refreshed, so the last recorded hit is the
      ## one stored in est[i, ]. The second break is the hard cap: a bank of J
      ## items cannot supply a J+1-th, which makes a max_len above J safe.
      if (ppoly_should_stop(termination, bank, resp, used)) break
      if (length(used) >= bank$J) break

      ## quota: only categories with a remaining balance are allowed
      ## The mask is per category, not per item: once a balance reaches 0
      ## none of its items may be picked, however well it scores.
      allowed <- if (is.null(quota_left)) NULL else
        which(quota_left[as.character(cat_of_item)] > 0L)
      ## One vectorised pass scores the whole bank; answered and disallowed
      ## items come back as -Inf, leaving only the tie-break to decide.
      score <- ppoly_index(bank, selection, resp, used, est = cur,
                           allowed = allowed)
      ## Defensive branch: no candidate at all. Without a quota that can
      ## only mean every item has been used, so any unused one will do.
      ## With a quota the ledger turned out infeasible, and aborting beats
      ## silently returning a test shorter than the promised length.
      if (all(!is.finite(score))) {
        cand <- setdiff(seq_len(bank$J), used)
        if (is.null(quota_left)) {
          nxt <- cand[sample.int(length(cand), 1L)]
        } else {
          .cdcat_abort("Quota exhausted before the test length was reached ",
                       "(examinee ", i, ", ", length(used), " items answered).")
        }
      } else {
        ## Ties are broken uniformly among the maximizers, not in bank
        ## order; this is why the RNG is consumed even with a fixed first
        ## item.
        best <- which(score == max(score))
        nxt <- if (length(best) > 1L) best[sample.int(length(best), 1L)] else best
      }
      ## Only the winner is appended, and its score is read in the same
      ## place, so used and resp cannot drift apart; the ledger follows the
      ## same order, which is what makes quota_used match the test.
      used <- c(used, nxt)
      if (!is.null(quota_left)) {
        cl <- as.character(cat_of_item[nxt])
        quota_left[cl] <- quota_left[cl] - 1L
      }
      resp <- c(resp, data[i, nxt])
      step <- step + 1L
    }

    ## ---- 4) store the finished test ----
    ## post comes from the last pass and already refers to the final used;
    ## the estimate is recomputed so that est and post follow the same call
    ## pattern even if the loop is ever changed to break earlier.
    post_mat[i, ] <- post
    est[i, ]      <- ppoly_estimate(bank, resp, used, method = estimator)
    admin[[i]]    <- used
    resp_list[[i]] <- resp
    n_steps[i]    <- length(used)
    ## quota - quota_left counts the items of each category actually used.
    if (!is.null(quota_used_mat)) {
      quota_used_mat[i, ] <- as.integer(quota - quota_left)
    }
  }

  ## ---- 5) assemble the result ----
  ## post/weights and test_length/n_steps are the same objects under two
  ## names; the aliases keep older scripts working and cost nothing, since
  ## R copies a vector only once one of the two is modified.
  out <- list(
    est = est, post = post_mat, weights = post_mat,
    truth = truth, administered = admin, responses = resp_list,
    test_length = n_steps,
    hit_pattern = hit_pat, hit_attr = hit_att,
    n_steps = n_steps,
    ## drop the fitted object: it is only for diagnostics and takes 300+ KB
    bank = { b <- bank; b$fit <- NULL; b },
    selection = selection, estimator = estimator,
    termination = termination, first_item = first_item,
    quota = quota,
    quota_used = quota_used_mat,
    time = as.numeric(difftime(Sys.time(), t_start, units = "secs"))
  )
  class(out) <- "ppoly_result"
  out
}


#' Print a `ppoly_result`
#'
#' Shows a compact header of a finished CAT run: the number of examinees, the
#' bank size, the selection method, the estimator, the termination type and the
#' mean test length. The test-level indices are deliberately left out, so a run
#' with and a run without `truth` print the same seven lines; use
#' [summary.ppoly_result()] or [ppoly_indices()] for the indices. The method
#' reads the result only, computes one mean and consumes no random numbers.
#'
#' @param x An `ppoly_result`, typically from [ppoly_run()]. Only the fields
#'   `est`, `bank`, `selection`, `estimator`, `termination` and `test_length`
#'   are read, so a result produced with `curve = FALSE` prints the same
#'   header. An object of another class does not reach this method at all,
#'   because dispatch happens on the class name.
#' @param ... Ignored, present for S3 consistency.
#'
#' @return `x`, invisibly. Printing is called for its side effect, so
#'   `print(out)` displays the header and returns the object, which is why
#'   `withVisible(print(out))$visible` is `FALSE`.
#'
#' @details
#' The layout is fixed at seven lines:
#' \enumerate{
#'   \item `<ppoly_result>`;
#'   \item `Examinees   :` the number of rows of `est`, i.e. `N`;
#'   \item `Bank        :` `bank$J` items and `bank$K` attributes, taken from
#'     the copy stored in the result, which is the input bank without its
#'     GDINA `fit` element;
#'   \item `Selection   :` the upper-cased method actually used;
#'   \item `Estimator   :` `"MLE"`, `"MAP"` or `"EAP"`;
#'   \item `Termination :` `termination$type`, i.e. `"fixed"`, `"mdrm"`,
#'     `"drdsm"` or `"ndbi"`, never the threshold values;
#'   \item `Mean length :` the average test length, rounded to one decimal.
#' }
#' The last line is
#' \deqn{\bar{L} = \frac{1}{N} \sum_{i=1}^{N} L_i,}
#' where \eqn{L_i} is `test_length[i]`. In a fixed-length design it reproduces
#' the fixed length exactly; in an adaptive design it is only the average and
#' says nothing about the spread, which is the separate `test_length_sd` of
#' [ppoly_indices()]. Two settings are not shown on purpose: the quota, even
#' when `x$quota` is set, because its realized composition lives in
#' `x$quota_used`; and the adaptive thresholds, which are readable from
#' `x$termination` directly.
#'
#' The function does not validate its input. A truncated `ppoly_result` prints
#' blank fields and an `NA` mean length, and the mean raises a warning, so a
#' nonsensical header is a sign that the object was hand-edited rather than a
#' bug in the run. The cost is one `mean()` over `N` integers, i.e. microseconds.
#'
#' @seealso [ppoly_run()], [summary.ppoly_result()], [ppoly_indices()]
#' @family ppoly result
#'
#' @examples
#' Qc <- rbind(c(1, 1, 1, 0), c(1, 2, 1, 1),
#'             c(2, 1, 0, 1), c(2, 2, 0, 1))
#' p1 <- rbind("0" = c(0.90, 0.20, 0.90, 0.20),
#'             "1" = c(0.10, 0.60, 0.10, 0.60),
#'             "2" = c(0.00, 0.20, 0.00, 0.20))
#' bank <- ppoly_bank(Qc, list(p1, p1))
#' dat  <- cbind(c(0, 1, 0, 1, 0, 1, 0, 1, 1, 0),
#'               c(1, 0, 1, 0, 0, 1, 1, 0, 0, 0))
#' out  <- ppoly_run(bank, dat, termination = ppoly_stop_fixed(2L), seed = 1)
#' out                    # seven lines: no PMR / AMR, no thresholds
#' out$selection          # "PWKL": the default, upper-cased
#' out$estimator          # "MLE": the default
#' out$test_length[1:5]   # 2 2 2 2 2: the fixed length
#'
#' v <- withVisible(print(out))
#' v$visible              # FALSE: printing returns the object invisibly
#' identical(v$value, out)   # TRUE
#' @export
print.ppoly_result <- function(x, ...) {
  ## Fixed layout of seven lines, so two runs can be compared with diff().
  cat("<ppoly_result>\n")
  cat("  Examinees   :", nrow(x$est), "\n")
  cat("  Bank        :", x$bank$J, " items (", x$bank$K, " attributes)\n")
  cat("  Selection   :", x$selection, "\n")
  cat("  Estimator   :", x$estimator, "\n")
  cat("  Termination :", x$termination$type, "\n")
  cat("  Mean length :", round(mean(x$test_length), 1), "\n")
  ## Only fields every result carries are read, so curve = FALSE prints
  ## the same header.
  invisible(x)
}


#' Summarize a `ppoly_result`
#'
#' Computes the test-level indices of a finished run with [ppoly_indices()] and
#' packages them together with the result, so that printing the summary shows
#' one index per line to four decimal places. Nothing beyond the indices is
#' recomputed and the result itself is stored unchanged, so the summary can be
#' printed repeatedly at no cost. Works in the parametric polytomous framework
#' and reads only `est`, `truth`, `administered` and `test_length`, so a run made
#' with `curve = FALSE` is summarized just as well; only
#' [ppoly_precision_curve()] needs the per-item records.
#'
#' @param object A `ppoly_result`, typically from [ppoly_run()]. It must be a
#'   complete result: `est` gives `N` and `K`, `administered` and `test_length`
#'   give the exposure counts, and `truth` decides whether the accuracy indices
#'   exist. A truncated `ppoly_result` fails inside [ppoly_indices()] instead of
#'   returning a usable summary.
#' @param ... Ignored, present for S3 consistency.
#'
#' @return An object of class `summary.ppoly_result`, a list with elements:
#'   \describe{
#'     \item{`indices`}{named numeric vector from [ppoly_indices()]: `n`,
#'       `items`, `test_length_mean`, `test_length_sd`, `exposure_max`,
#'       `exposure_mean`, `over_02`, `unused_items`, `TOR` and `chi2`, plus
#'       `PMR`, `AMR` and `ACCR1` to `ACCRK` when the result carries `truth`.}
#'     \item{`result`}{the input `ppoly_result`, untouched: no element is
#'       modified, removed or copied.}
#'   }
#'   Printing the object returns it invisibly; see
#'   [print.summary.ppoly_result()].
#'
#' @details
#' The number of indices therefore depends on `truth`: without true patterns only
#' the ten design and exposure indices exist, because `PMR` and `AMR` need
#' something to compare with and no value would be correct in their place. With
#' `truth` the vector grows to `12 + K` entries, `K` of them per-attribute
#' rates, defined as
#' \deqn{PMR = \frac{1}{N} \sum_{i=1}^{N} 1\{\hat{\alpha}_i = \alpha_i\},}
#' \deqn{AMR = \frac{1}{NK} \sum_{i=1}^{N} \sum_{k=1}^{K}
#'   1\{\hat{\alpha}_{ik} = \alpha_{ik}\},}
#' \deqn{ACCR_k = \frac{1}{N} \sum_{i=1}^{N}
#'   1\{\hat{\alpha}_{ik} = \alpha_{ik}\},}
#' where \eqn{\hat{\alpha}_i} is row `i` of `est` and \eqn{\alpha_i} row `i` of
#' `truth`. `PMR` is at most `AMR`, because a pattern can only be right when all
#' `K` attributes are, and `AMR` is the mean of the `ACCR` entries.
#'
#' The exposure element is named after the threshold used by
#' [ppoly_indices()], `over_02` for the default `over = 0.2`. Two indices can be
#' `NA` rather than wrong: `TOR` when the bank has fewer than twice the mean test
#' length available, and `chi2` when nothing was administered. The precision
#' curve is deliberately not part of the summary, because it has one row per
#' length rather than one value per condition; use [ppoly_precision_curve()] for
#' that view.
#'
#' The cost is the cost of [ppoly_indices()], one `tabulate()` over `N * L` item
#' indices and `O(N * K)` comparisons, plus two list slots. The function is pure:
#' two calls on the same result return identical vectors, and no random number is
#' consumed.
#'
#' @references
#' Gao, X., Wang, D., Cai, Y., & Tu, D. (2019). Cognitive diagnostic
#' \emph{Journal of Classification}, 37(3), 709--729.
#' \doi{10.1007/s00357-019-09357-x}
#' \emph{Journal of Classification}. \doi{10.1007/s00357-019-09357-x}
#'
#' @seealso [ppoly_indices()] for the vector itself; [ppoly_precision_curve()]
#'   for accuracy by test length; [print.summary.ppoly_result()] for the
#'   printout; [ppoly_run()] for the result summarized here.
#' @family ppoly result
#'
#' @examples
#' Qc <- rbind(c(1, 1, 1, 0), c(1, 2, 1, 1),
#'             c(2, 1, 0, 1), c(2, 2, 0, 1))
#' p1 <- rbind("0" = c(0.90, 0.20, 0.90, 0.20),
#'             "1" = c(0.10, 0.60, 0.10, 0.60),
#'             "2" = c(0.00, 0.20, 0.00, 0.20))
#' bank <- ppoly_bank(Qc, list(p1, p1))
#' dat  <- cbind(c(0, 1, 0, 1, 0, 1, 0, 1, 1, 0),
#'               c(1, 0, 1, 0, 0, 1, 1, 0, 0, 0))
#' truth <- cbind(c(0, 0, 1, 1, 0, 0, 1, 1, 0, 0),
#'                c(1, 0, 0, 1, 0, 1, 1, 0, 0, 0))
#' out <- ppoly_run(bank, dat, termination = ppoly_stop_fixed(2L),
#'                  truth = truth, seed = 1)
#' s <- summary(out)
#' class(s)                  # "summary.ppoly_result"
#' length(s$indices)         # 14 = 10 design + PMR + AMR + 2 ACCRs
#' s$indices[c("n", "PMR", "AMR")]   # 10.0000 0.4000 0.6000
#' s                         # one line per index, four decimals
#' identical(s$result, out)  # TRUE: the run is stored, not rebuilt
#'
#' out_nt <- ppoly_run(bank, dat, termination = ppoly_stop_fixed(2L), seed = 1)
#' length(summary(out_nt)$indices)   # 10: PMR / AMR need `truth`
#' @export
summary.ppoly_result <- function(object, ...) {
  ## All the work happens in ppoly_indices(); the result is stored
  ## untouched, so the summary is a pure function of the run.
  idx <- ppoly_indices(object)
  structure(list(indices = idx, result = object), class = "summary.ppoly_result")
}


#' Print a `summary.ppoly_result`
#'
#' Prints every index of a [summary.ppoly_result()] on its own line, with the
#' name left-aligned in a fixed-width column and the value given to four decimal
#' places, so two conditions can be compared by diffing their printouts. The
#' method reads `x$indices` and recomputes nothing: no index, no estimate and no
#' random number is produced here.
#'
#' @param x A `summary.ppoly_result`, typically from [summary.ppoly_result()].
#'   Only `x$indices` is read, so a hand-built list with the same class and an
#'   `indices` vector prints as if it came from a run.
#' @param ... Ignored, present for S3 consistency.
#'
#' @return `x`, invisibly, so the printout is a side effect and the summary
#'   object can be stored or printed again.
#'
#' @details
#' The output is a header line, `<summary.ppoly_result>`, followed by one line
#' per index in the order of `names(x$indices)`: two spaces, the name padded on
#' the right to 18 characters, one space, and the value with four decimals.
#' Writing \eqn{\theta_k} for element \eqn{k} of the vector, the number shown is
#' \deqn{\hat{\theta}_k = \mathrm{round}(\theta_k, 4),}
#' so the printout is a coarse view: differences below \eqn{10^{-4}} are
#' invisible. Names longer than 18 characters would push their value to the
#' right instead of being truncated, but none of the indices of
#' [ppoly_indices()] is that long (the longest, `test_length_mean`, has 16
#' characters).
#'
#' Because the indices are stored as one numeric vector, whole-number indices
#' print with four zeros: `n` shows as `10.0000`, and `test_length_sd` shows as
#' `0.0000` for a single-examinee run instead of being suppressed. Indices that
#' cannot be computed print `NA`, which is what `TOR` does when the bank is too
#' small for the overlap approximation. The value printed is exactly the stored
#' one, so editing `x$indices` changes the printout and nothing else.
#'
#' The cost is one formatting call per index, i.e. microseconds for the `12 + K`
#' indices of a full run.
#'
#' @seealso [summary.ppoly_result()] for the object printed here;
#'   [ppoly_indices()] for the values and their definitions; [ppoly_run()] for
#'   the run behind them.
#' @family ppoly result
#'
#' @examples
#' Qc <- rbind(c(1, 1, 1, 0), c(1, 2, 1, 1),
#'             c(2, 1, 0, 1), c(2, 2, 0, 1))
#' p1 <- rbind("0" = c(0.90, 0.20, 0.90, 0.20),
#'             "1" = c(0.10, 0.60, 0.10, 0.60),
#'             "2" = c(0.00, 0.20, 0.00, 0.20))
#' bank <- ppoly_bank(Qc, list(p1, p1))
#' dat  <- cbind(c(0, 1, 0, 1, 0, 1, 0, 1, 1, 0),
#'               c(1, 0, 1, 0, 0, 1, 1, 0, 0, 0))
#' truth <- cbind(c(0, 0, 1, 1, 0, 0, 1, 1, 0, 0),
#'                c(1, 0, 0, 1, 0, 1, 1, 0, 0, 0))
#' out <- ppoly_run(bank, dat, termination = ppoly_stop_fixed(2L),
#'                  truth = truth, seed = 1)
#' s <- summary(out)
#' s                    # header plus one line per index
#' s$indices[["PMR"]]   # 0.4: the value shown on the PMR line
#' names(s$indices)     # the line order
#'
#' ## the printout is exactly what the object stores
#' s2 <- s
#' s2$indices[["PMR"]] <- 1
#' s2                   # only the PMR line changes
#' @export
print.summary.ppoly_result <- function(x, ...) {
  cat("<summary.ppoly_result>\n")
  ## Names are left-aligned in an 18-character field, the longest index
  ## name plus two, and values are fixed at four decimals so printouts can
  ## be diffed line by line; sprintf() pads a longer name, never truncates.
  idx <- x$indices
  ## Iterate over the names to keep the stored order of the vector
  for (n in names(idx)) {
    cat(sprintf("  %-18s %.4f\n", n, idx[[n]]))
  }
  invisible(x)
}


#' Coerce a `ppoly_result` to a data frame
#'
#' Reshapes a finished run into the one-row-per-examinee layout used for
#' reporting and plotting: the estimated pattern as a 0/1 string, the test
#' length, the true pattern and a correctness flag when `truth` is available,
#' and one integer column per attribute with its true counterpart. A simulation
#' study that reports one row per simulee, or that joins the estimates to a
#' covariate file, starts here. The coercion only reformats what the run already
#' stored, so it never re-estimates anything and consumes no random numbers.
#'
#' @param x A `ppoly_result`, typically from [ppoly_run()]. Its `est`,
#'   `test_length`, `selection`, `estimator` and, when present, `truth` are read;
#'   `administered` and `responses` are not, so the item trace is not part of the
#'   frame. An object of another class does not reach this method.
#' @param ... Ignored, present for S3 consistency with
#'   [as.data.frame()]. Arguments such as `row.names` are therefore accepted and
#'   silently dropped, and the row names always stay the default `1..N`.
#'
#' @return A data frame with one row per examinee and the columns
#'   \describe{
#'     \item{`id`}{integer examinee index, `1..N`, in the row order of `est`.}
#'     \item{`test_length`}{integer, the number of items answered, copied from
#'       the result.}
#'     \item{`pattern`}{character, the estimated pattern as a `K`-character 0/1
#'       string such as `"10"`, built by pasting the `K` entries with no
#'       separator.}
#'     \item{`true_pattern`}{character, the same encoding of `truth`; present
#'       only when the result carries `truth`.}
#'     \item{`correct`}{logical, `TRUE` when `pattern` equals `true_pattern`,
#'       i.e. the per-examinee copy of `PMR`; present only with `truth`.}
#'     \item{`est_A1` to `est_AK`}{integer 0/1, one column per attribute of
#'       `est`, named after the attribute number.}
#'     \item{`true_A1` to `true_AK`}{integer 0/1, the corresponding `truth`
#'       columns; only with `truth`. Each one follows its `est_A` partner, so the
#'       attribute block is interleaved `est_A1`, `true_A1`, `est_A2`, and so on.}
#'     \item{`selection`, `estimator`}{character, the effective settings,
#'       repeated on every row.}
#'   }
#'   The column order is `id`, `test_length`, `pattern`, the truth block when it
#'   is present, then the attribute columns, then the two settings. There are
#'   `5 + K` columns without `truth` and `7 + 2K` with it, row `i` always
#'   describes examinee `i`, and no entry is `NA`, because every examinee answers
#'   at least one item.
#'
#' @details
#' The pattern string is the plain concatenation
#' \deqn{\mathrm{pattern}_i = \hat{\alpha}_{i1} \hat{\alpha}_{i2} \cdots
#'   \hat{\alpha}_{iK},}
#' which is unambiguous while every entry is a single 0/1 digit, and its length
#' is always `K`; the correctness flag is
#' \deqn{\mathrm{correct}_i = 1\{\hat{\alpha}_i = \alpha_i\}.}
#' The coercion is lossless for the pattern but not for the item trace:
#' `administered` and `responses` stay lists on the result and do not become
#' columns, so the frame cannot be used to replay a test. Two identities follow
#' from the definitions: `mean(df$correct)` equals `PMR` from [ppoly_indices()],
#' and when the run also recorded hits (`curve = TRUE`) `correct[i]` equals
#' `hit_pattern[i, test_length[i]]`, the last point of the precision curve.
#'
#' The function copies the result, never modifies it, and costs `O(N * K)` work
#' for the attribute columns plus `O(N)` for the strings, i.e. well under a
#' millisecond for `N = 300`. Two calls return equal frames, and the frame has no
#' row names beyond the default sequence.
#'
#' @seealso [ppoly_indices()] for `PMR` and the other test-level indices;
#'   [ppoly_precision_curve()] for accuracy by test length;
#'   [summary.ppoly_result()] for the printed summary; [ppoly_run()].
#' @family ppoly result
#'
#' @examples
#' Qc <- rbind(c(1, 1, 1, 0), c(1, 2, 1, 1),
#'             c(2, 1, 0, 1), c(2, 2, 0, 1))
#' p1 <- rbind("0" = c(0.90, 0.20, 0.90, 0.20),
#'             "1" = c(0.10, 0.60, 0.10, 0.60),
#'             "2" = c(0.00, 0.20, 0.00, 0.20))
#' bank <- ppoly_bank(Qc, list(p1, p1))
#' dat  <- cbind(c(0, 1, 0, 1, 0, 1, 0, 1, 1, 0),
#'               c(1, 0, 1, 0, 0, 1, 1, 0, 0, 0))
#' truth <- cbind(c(0, 0, 1, 1, 0, 0, 1, 1, 0, 0),
#'                c(1, 0, 0, 1, 0, 1, 1, 0, 0, 0))
#' out <- ppoly_run(bank, dat, termination = ppoly_stop_fixed(2L),
#'                  truth = truth, seed = 1)
#' df <- as.data.frame(out)
#' names(df)              # id, ..., est_A1, true_A1, ..., selection, estimator
#' head(df[, c("id", "pattern", "true_pattern", "correct")], 3)
#' ncol(df)               # 11 = 7 + 2 * K with K = 2
#' mean(df$correct)       # 0.4, exactly PMR
#' ppoly_indices(out)[["PMR"]]
#'
#' ## without truth the truth block disappears: 5 + K columns
#' out_nt <- ppoly_run(bank, dat, termination = ppoly_stop_fixed(2L), seed = 1)
#' ncol(as.data.frame(out_nt))   # 7
#' @export
as.data.frame.ppoly_result <- function(x, ...) {
  ## apply(..., 1L, ...) walks the rows, so row i of df describes
  ## examinee i; every entry of est is a single 0/1 digit, which makes the
  ## concatenated pattern unambiguous and exactly K characters long.
  df <- data.frame(
    id         = seq_len(nrow(x$est)),
    test_length = x$test_length,
    pattern    = apply(x$est, 1L, paste0, collapse = ""),
    stringsAsFactors = FALSE
  )
  ## The truth block precedes the per-attribute block and exists only with
  ## truth, hence 5 + K columns without it and 7 + 2K with it.
  if (!is.null(x$truth)) {
    df$true_pattern <- apply(x$truth, 1L, paste0, collapse = "")
    df$correct <- df$pattern == df$true_pattern
  }
  ## One attribute per iteration, estimate then truth, so the interleaved
  ## layout is est_A1, true_A1, est_A2, ... as documented.
  for (k in seq_len(ncol(x$est))) {
    df[[paste0("est_A", k)]] <- x$est[, k]
    if (!is.null(x$truth)) df[[paste0("true_A", k)]] <- x$truth[, k]
  }
  ## The settings are constant per run but repeated on every row, so a
  ## frame that rbind()s several conditions stays self-describing.
  df$selection <- x$selection
  df$estimator <- x$estimator
  df
}

#' Validate and normalize the item quota
#'
#' Internal validator behind the `quota` argument of [ppoly_run()]. Turns the
#' user-supplied named vector of item counts into the integer vector the loop
#' uses, after checking every rule the documentation promises, and accumulates
#' all messages into the same error style as the public functions. It is not
#' exported because a quota is meaningless outside a run: the loop owns the
#' per-examinee ledger, and this function only certifies that the ledger can be
#' built.
#'
#' @param quota The user-supplied quota, `NULL` or a named vector whose names
#'   are category counts and whose values are item counts, indexed as supplied
#'   by the user and not validated yet.
#' @param termination The `ppoly_stop` object of the run. Only its `type` and
#'   `length` are read, to check that a quota is used with a fixed-length rule
#'   and that the counts sum to that length.
#' @param cat_of_item Integer vector of length `J`, the number of categories of
#'   every item, `bank$max_score + 1`. It defines the item type and is used both
#'   to test that a named category count exists and to count how many items the
#'   bank has of that type.
#' @param bank The `ppoly_bank` of the run, used only to compare every requested
#'   count against the number of available items of that type.
#'
#' @return `NULL` when `quota` is `NULL`, otherwise a named integer vector in
#'   the order of the supplied names, with names as character category counts.
#'   Entries are non-negative and sum to `termination$length`.
#'
#' @details
#' The checks run in this order, and each one raises its own error:
#' \itemize{
#'   \item `quota` is numeric and has names;
#'   \item the names and the values are integers (they are coerced with
#'     [as.integer()] and `NA` after coercion is an error);
#'   \item no entry is negative and the entries are not all zero;
#'   \item every named category count occurs in the bank, and the requested
#'     count does not exceed the number of such items available;
#'   \item `termination` is a fixed-length rule;
#'   \item the counts sum to `termination$length`.
#' }
#' The last two checks are the ones a reader is most likely to trip: a quota
#' with an adaptive rule is refused even when its sum happens to equal the
#' maximum length, and a fixed rule of length 20 needs counts summing to 20
#' exactly, not to at most 20. The available items are counted with
#' [table()] over `cat_of_item`, so the bank is inspected but never modified.
#'
#' @seealso [ppoly_run()], which calls this function once per condition
#' @noRd
.ppoly_check_quota <- function(quota, termination, cat_of_item, bank) {
  ## No quota is the common case: the loop keeps its unrestricted set.
  if (is.null(quota)) return(NULL)
  if (!is.numeric(quota) || is.null(names(quota))) {
    .cdcat_abort("`quota` must be a named integer vector, e.g. ",
                 "c(\"3\" = 10, \"4\" = 6).")
  }
  ## k holds the category counts (the names) and v the requested item
  ## counts (the values). as.integer("3.5") is NA, and the NA check below is
  ## what rejects it; suppressWarnings() only hides that expected warning.
  k <- suppressWarnings(as.integer(names(quota)))
  v <- suppressWarnings(as.integer(quota))
  if (anyNA(k) || anyNA(v)) {
    .cdcat_abort("The names and values of `quota` must be integers.")
  }
  if (any(v < 0L)) .cdcat_abort("`quota` must be non-negative.")
  if (sum(v) == 0L) .cdcat_abort("`quota` must not be all zero.")

  ## ---- availability in the bank ----
  ## number of items of each category in the bank
  avail <- table(factor(cat_of_item, levels = sort(unique(cat_of_item))))
  ## table() over a factor with explicit levels keeps one entry per
  ## category present and names them "2", "3", ...; absent categories are
  ## reported first, so avail[[nm]] below can never return NULL.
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
  ## ---- consistency with the termination rule ----
  ## A quota fixes the composition of every test, which only makes sense
  ## for a fixed length; the sum check comes last, once the counts passed.
  if (!identical(termination$type, "fixed")) {
    .cdcat_abort("`quota` is only for fixed-length tests.")
  }
  if (sum(v) != termination$length) {
    .cdcat_abort("The sum of `quota` (", sum(v), ") must equal the fixed length (",
                 termination$length, ").")
  }
  ## Rebuild the vector: integer counts and canonical character names, in
  ## the order supplied, because the loop indexes the ledger by name.
  out <- as.integer(v); names(out) <- as.character(k)
  out
}
