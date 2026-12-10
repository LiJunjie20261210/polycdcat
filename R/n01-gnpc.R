# =============================================================================
#                 GNPC calibration, wrapping cdmTools::GNPC
# -----------------------------------------------------------------------------
#   eta.w <- cdmTools::GNPC(dat = t(orp)[1:n0, ], Q = Q_test_com, verbose = 0)$eta.w
#
# This file is only a **convenience wrapper** around that route. Researchers can compute eta_w
#
# =============================================================================


#' Estimate weighted ideal responses from a calibration sample
#'
#' Runs the generalized nonparametric calibration of the dichotomous 0/1 module
#' on a calibration sample and returns the weighted ideal response matrix
#' \eqn{\eta^{(w)}} that the GNPC framework scores items with. The routine
#' itself lives in the suggested package `cdmTools`; this function checks the
#' inputs, calls [cdmTools::GNPC()] once, and hands back the three pieces a
#' reanalysis needs: the calibrated matrix, the attribute classification its
#' fixed point ended on, and the untouched result object. No item parameter is
#' estimated: `eta_w` is built from the Q-matrix and the sample responses alone,
#' which is what lets the module run without a parametric calibration. Feed the
#' matrix to [n01_bank()], which validates it and is the only route by which the
#' rest of the module ever sees it.
#'
#' The function is deterministic -- the routine draws no random numbers, so the
#' same sample and the same settings always give the same matrix -- and it has
#' one side effect: the routine prints a progress line unless `verbose = 0` is
#' passed through `...`. `cdmTools` is required at run time; without it the call
#' stops and names the package, because silently falling back to the 0/1 ideal
#' response would turn a GNPC analysis into an NPC one.
#'
#' @param dat Calibration responses. A numeric matrix, or a data frame that is
#'   coerced with [as.matrix()], with `N` rows (one per calibration examinee) and
#'   `J` columns (one per item), column `j` belonging to row `j` of `Q`. Entries
#'   must be exactly 0 or 1. `NA` is refused even though the routine would drop a
#'   missing cell from its loss, because a missing cell also distorts the group
#'   means the weights are built from. `N` must be at least 2: `N = 1` fails
#'   inside the routine with "incorrect number of dimensions", and this wrapper
#'   does not repair it. Character and logical data are refused with
#'   "`dat` must be numeric." -- cast a logical matrix with `as.numeric()` first.
#'   The sample size drives `eta_w` more than anything else: with few examinees
#'   many of the pattern groups stay empty and fall back to `initiate`.
#' @param Q Calibration design. A numeric matrix or data frame with `J` rows
#'   (items) and `K` columns (attributes), entries only 0 and 1, no `NA`, and at
#'   least one 1 in every row and every column; a data frame is coerced. These
#'   are the structural rules [n01_bank()] enforces, checked here before the
#'   routine runs, so a design that could not become a bank never reaches the
#'   calibration; a logical matrix must be cast with `as.numeric()`. `Q` fixes
#'   `J`, `K`, the number of patterns \eqn{2^K} and their column order, and it is
#'   passed on unchanged, so its column order is the attribute order of `alpha`
#'   and of the columns of `eta_w`. It must also be usable in practice with
#'   `J >= 2` and `K >= 2`: a one-attribute design fails inside the routine with
#'   "non-conformable arrays" and a one-item design with "'dims' cannot be of
#'   length 0", both before this package sees a result.
#' @param initiate Initial classification rule: `"AND"` (default) or `"OR"`,
#'   matched with [match.arg()], so the unique prefixes `"A"` and `"O"` are
#'   accepted and any other string raises "'arg' should be one of \"AND\",
#'   \"OR\"". The routine starts from a conjunctive (or disjunctive) attribute
#'   classification of the sample, and the same value is also the weight it
#'   substitutes into a pattern group that no examinee falls into: `"AND"` means
#'   "read the empty group as mastered", `"OR"` means "as not mastered". The two
#'   settings can settle on different fixed points -- on a sample of 200 the
#'   largest entry of `eta_w` moved by about 0.28 between them -- so a published
#'   matrix should say which one produced it.
#' @param ... Further arguments handed to [cdmTools::GNPC()] unchanged. The ones
#'   that matter are `min.change` (default `0.001`, the change rate below which
#'   the iteration stops), `maxitr` (default `1000`, the iteration cap) and
#'   `verbose` (default `TRUE`; pass `0` to silence the progress line, which is
#'   what a script or a knitr document should do). The routine has no `...` of
#'   its own, so a name it does not recognize raises "unused argument (name =
#'   value)" after the input checks instead of being ignored.
#'
#' @return A list of three elements, with no class of its own and no print
#'   method:
#'   \describe{
#'     \item{`eta_w`}{`J x 2^K` numeric matrix in `[0, 1]`, the weighted ideal
#'       response: row `j` belongs to item `j`, column `a` to row `a` of
#'       [cdcat_patterns()] for the `K` of `Q`. It keeps the dimnames of the
#'       routine -- row names `"J1"`...`"JJ"`, column names the pattern keys
#'       `"00"`, `"10"`, ..., a vector that itself carries the names
#'       `1`...`2^K` -- and [n01_bank()] strips all of them on the way in. It
#'       never contains `NA`, so it passes the bank's range check as it stands.}
#'     \item{`alpha`}{`N x K` numeric 0/1 matrix of the attribute
#'       classifications the fixed point ended on; row `i` belongs to examinee
#'       `i`, column names are `"A1"`...`"AK"`. These are the labels `eta_w` was
#'       last computed from, not a test estimate: nothing here is adaptive.}
#'     \item{`fit`}{the untouched result of [cdmTools::GNPC()], class `"GNPC"`.
#'       Its fields are `alpha.est` (same as `alpha`), `eta.w` (same as
#'       `eta_w`), `w` (`J x 2^K` within-group weights, which may contain `NA`
#'       where the routine met a 0/0 ratio), `loss.matrix` (`2^K x N` squared
#'       distances, patterns in rows, examinees in columns), `n.ite`
#'       (iterations run), `hist.change` (the change rate of each iteration) and
#'       `specifications` (a list that includes a copy of `dat`, so the object is
#'       as large as the calibration sample).}
#'   }
#'   A paper normally reports `n.ite` and `hist.change`; a simulation that only
#'   needs the matrix should keep `eta_w` and drop `fit`, which retains the data.
#'
#' @details
#' Write \eqn{J} for the number of items, \eqn{K} for the number of attributes,
#' \eqn{A_j = \{k : q_{jk} = 1\}} for the attributes item \eqn{j} measures,
#' \eqn{x_{ij}} for the response of examinee \eqn{i} to item \eqn{j}, and
#' \eqn{g} for one of the \eqn{2^{|A_j|}} groups into which the \eqn{2^K}
#' patterns fall once they are projected onto \eqn{A_j}. For a pattern
#' \eqn{\alpha_a} in group \eqn{g} the routine forms the two DINA ideal responses
#' \deqn{\eta^{(c)}_{jg} = \prod_{k \in A_j} \alpha_{ak}, \qquad
#'   \eta^{(d)}_{jg} = 1 - \prod_{k \in A_j} (1 - \alpha_{ak}),}
#' those expected from a master of all of \eqn{A_j} and from a master of none of
#' it, and interpolates between them with the group mean \eqn{\bar{x}_{jg}}:
#' \deqn{w_{jg} = \frac{\bar{x}_{jg} - \eta^{(d)}_{jg}}
#'   {\eta^{(c)}_{jg} - \eta^{(d)}_{jg}}, \qquad
#'   \eta^{(w)}_{ja} = w_{jg} \, \eta^{(c)}_{jg} +
#'   (1 - w_{jg}) \, \eta^{(d)}_{jg}.}
#' A group that never answers correctly therefore gets \eqn{\eta^{(d)}}, one
#' that always does gets \eqn{\eta^{(c)}}, and the rest fall in between: this is
#' the calibrated counterpart of the 0/1 ideal response the NPC framework
#' compares responses with, and it is neither a probability nor an item response
#' function. An item measuring one attribute has
#' \eqn{\eta^{(c)} = \eta^{(d)} = \alpha_{ak}}, so the ratio is 0/0 and the
#' routine resolves it by the sign of the numerator, leaving that row exactly
#' equal to the 0/1 ideal response; only items measuring two or more attributes
#' take intermediate values -- in the seven-item design of the examples the
#' three single-attribute rows are still exactly 0 and 1.
#'
#' \strong{The fixed point.} The matrix depends on who is classified into each
#' group and the classification depends on the matrix, so the routine alternates
#' between reclassifying every examinee by the minimum squared distance
#' \deqn{\hat{\alpha}_i = \arg\min_{a} \sum_{j=1}^{J}
#'   \left( \eta^{(w)}_{ja} - x_{ij} \right)^2}
#' and recomputing the group means. It stops when fewer than `min.change`
#' (default 0.001) of the examinees change pattern, when the same examinees keep
#' changing, when the change rate has been flat over 5 to 25 iterations, or at
#' `maxitr`. Hitting the cap is not an error and raises no warning, so read
#' `fit$n.ite` and `fit$hist.change` before trusting a matrix. The squared loss
#' is the GNPC convention of the whole module, so the labels the routine ends on
#' are the ones a GNPC estimate would return on the calibration test.
#'
#' \strong{Arithmetic boundaries.} Three cases are settled by arithmetic rather
#' than by the data. A group that masters none of the item's attributes has
#' \eqn{\eta^{(c)} = \eta^{(d)} = 0} with a positive numerator, so the ratio is
#' \eqn{+\infty}, the routine pins \eqn{w = 1} and \eqn{\eta^{(w)} = 0}; the
#' mirror case gives \eqn{-\infty} and \eqn{w = 0}. A group with no examinee
#' gives 0/0, which the routine replaces by `initiate` (1 for `"AND"`, 0 for
#' `"OR"`) and records as `NA` in `fit$w`, so `eta_w` never becomes `NA` that
#' way. A sample in which all examinees answer an item identically produces only
#' these cases, so `eta_w` collapses onto the 0/1 ideal response and the GNPC
#' framework then reproduces the NPC numbers exactly: legal, and a sign that the
#' sample says nothing about that item.
#'
#' \strong{Conventions.} The wrapper checks `dat` and `Q`, calls the routine once
#' and returns its output untouched -- nothing is recomputed, rounded, reordered
#' or renamed, so `eta_w` is bit for bit what [cdmTools::GNPC()] produced. Two
#' deliberate differences: `NA` responses are refused here (the routine would
#' drop the missing cell from its loss but keep it in the group means), and a
#' sample of fewer than two rows or a design with fewer than two items or
#' attributes is not repaired, it fails inside the dependency. The column order
#' of `eta_w` follows [cdcat_patterns()] only because that is the order the
#' routine generates; nothing here verifies it, and [n01_bank()] is the check
#' that does.
#'
#' \strong{Boundaries and cost.} `N = 2` is the smallest working sample and
#' `J = 2` with `K = 2` the smallest working design; everything larger is
#' unconstrained, and nothing depends on the test length used later, so a bank
#' built from a wider `Q` cannot borrow a calibration on seven items. Two
#' matrices calibrated on different samples are not comparable entry by entry.
#' One iteration costs about \eqn{\sum_j 2^{|A_j|} N} comparisons, so the call
#' costs that times `fit$n.ite`: measured 0.09 s at `N = 100`, `J = 3`, `K = 2`
#' and 0.5 s at `N = 200`, `J = 7`, `K = 3`. Memory is \eqn{J 2^K} doubles plus
#' \eqn{N 2^K} for `loss.matrix` plus a copy of `dat` inside
#' `fit$specifications`, the last of which dominates at large `N`.
#'
#' The function stops when
#' \itemize{
#'   \item `cdmTools` is not installed: "`cdmTools` is required to run GNPC
#'     calibration; install it ...", with the alternative of computing `eta_w`
#'     elsewhere and passing it to [n01_bank()];
#'   \item `Q` is not a matrix or data frame, is not numeric, contains `NA`,
#'     contains an entry other than 0 and 1, or has an all-zero row or column;
#'   \item `dat` is not numeric, has a column count different from `nrow(Q)`,
#'     contains `NA`, or contains a value other than 0 and 1;
#'   \item `initiate` is not `"AND"` or `"OR"`, or an argument in `...` is not
#'     one of the routine's own arguments;
#'   \item `N < 2`, `J < 2` or `K < 2`, which fails inside the dependency with
#'     the messages quoted above.
#' }
#'
#' @references
#' Li, J., Zheng, H., & Kang, C. (2022). Termination rules for variable-length
#' nonparametric cognitive diagnostic adaptive testing. \emph{Journal of
#' Jiangxi Normal University (Natural Science Edition)}, 46(6), 617--625.
#'
#' Li, J., & Zheng, H. (2024). Non-parametric CD-CAT item selection strategy
#' and termination rules based on binary search algorithm.
#'
#' @seealso [n01_bank()] for the constructor that validates `eta_w` and stores
#'   it; [n01_distance()] and [n01_weights()] for the squared GNPC distance built
#'   on it; [n01_sel_gndbs()] and [n01_index()] for the selection rules that need
#'   a calibrated bank; [n01_run()] for the adaptive loop that consumes the bank;
#'   [cdcat_patterns()] for the column order of `eta_w`.
#' @family n01 bank
#'
#' @examplesIf requireNamespace("cdmTools", quietly = TRUE)
#' ## ---- 1) minimal: three items, two attributes, one calibration
#' Q <- rbind(c(1, 0), c(0, 1), c(1, 1))
#' d <- n01_gen_data(Q, N = 100, model = "DINA", gs.parm = c(0.2, 0.1), seed = 1)
#' cal <- n01_gnpc_fit(d$dat, Q, verbose = 0)   # verbose = 0 mutes the progress
#' dim(cal$eta_w)          # 3 x 4: one row per item, one column per pattern
#' round(cal$eta_w, 2)
#' ## items 1 and 2 measure one attribute each, so their rows stay exactly 0/1;
#' ## item 3 measures both, so its two mixed patterns sit strictly in between
#' colSums(cal$alpha)      # 54 51: of the 100 examinees, masters of A1 and of A2
#' cal$fit$n.ite          # 3: iterations the fixed point needed
#'
#' ## ---- 2) a three-attribute design, and the matrix a bank needs
#' Q7 <- rbind(c(1, 0, 0), c(0, 1, 0), c(0, 0, 1), c(1, 1, 0),
#'             c(1, 0, 1), c(0, 1, 1), c(1, 1, 1))
#' d7 <- n01_gen_data(Q7, N = 200, model = "DINA", gs.parm = c(0.25, 0.1),
#'                    seed = 2)
#' cal7 <- n01_gnpc_fit(d7$dat, Q7, verbose = 0)
#' unname(colnames(cal7$eta_w))  # 000 100 010 001 110 101 011 111: the patterns
#' round(cal7$eta_w[4:7, ], 2)   # only the multi-attribute items leave 0/1
#' bank <- n01_bank(Q7, eta_w = cal7$eta_w, source = "GNPC N=200")
#' bank                          # Framework: NPC + GNPC (with eta_w)
#'
#' ## ---- 3) the input checks, and a sample that carries no information
#' tryCatch(n01_gnpc_fit(d$dat, Q7),
#'          error = function(e) conditionMessage(e))   # 3 columns, 7 rows
#' bad <- d$dat
#' bad[1, 1] <- NA
#' tryCatch(n01_gnpc_fit(bad, Q),
#'          error = function(e) conditionMessage(e))
#' tryCatch(n01_gnpc_fit(d$dat, Q, initiate = "maybe"),
#'          error = function(e) conditionMessage(e))
#' flat <- n01_gnpc_fit(matrix(0, 20, 3), Q, verbose = 0)
#' identical(unname(flat$eta_w), unname(n01_bank(Q)$irp) * 1.0)   # TRUE
#'
#' \donttest{
#' ## ---- 4) into a real adaptive test, and the two designs that fail
#' dm <- n01_gen_data(Q7, N = 20, model = "DINA", gs.parm = c(0.25, 0.1),
#'                    seed = 7)
#' out <- n01_run(bank, dm$dat, selection = "GNDBS", estimator = "gnpc",
#'                termination = n01_stop_fixed(5), start = "R",
#'                truth = dm$attribute, seed = 8)
#' round(n01_indices(out)[c("PMR", "AMR")], 2)   # 0.75 0.90 with this seed
#' tryCatch(n01_gnpc_fit(d7$dat[1, , drop = FALSE], Q7, verbose = 0),
#'          error = function(e) conditionMessage(e))   # one examinee
#' tryCatch(n01_gnpc_fit(matrix(0, 30, 2), matrix(1, 2, 1), verbose = 0),
#'          error = function(e) conditionMessage(e))   # one attribute
#' }
#' @export
n01_gnpc_fit <- function(dat, Q, initiate = c("AND", "OR"), ...) {
  if (!requireNamespace("cdmTools", quietly = TRUE)) {
    .cdcat_abort("`cdmTools` is required to run GNPC calibration; install it ",
                 "with `install.packages(\"cdmTools\")`, or compute `eta_w` ",
                 "elsewhere and pass it to `n01_bank()`.")
  }
  initiate <- match.arg(initiate)
  Q <- .n01_check_Q(Q)
  dat <- as.matrix(dat)
  if (!is.numeric(dat)) .cdcat_abort("`dat` must be numeric.")
  if (ncol(dat) != nrow(Q)) {
    .cdcat_abort("`dat` has ", ncol(dat), " columns but Q has ", nrow(Q), " rows.")
  }
  if (anyNA(dat)) .cdcat_abort("`dat` must not contain NA.")
  if (any(dat != 0 & dat != 1)) {
    .cdcat_abort("`dat` may only contain 0 and 1.")
  }

  fit <- cdmTools::GNPC(dat = dat, Q = Q, initiate = initiate, ...)
  eta <- fit$eta.w
  # eta.w from cdmTools may have no column names; pattern keys help verify the order
  list(eta_w = eta, alpha = fit$alpha.est, fit = fit)
}
