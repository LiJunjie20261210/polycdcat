# =============================================================================
#                  per-item accuracy curve (PMR / AMR by test length)
# -----------------------------------------------------------------------------
# Same conventions as p01: columns `test_length`, `n_at_length`, `n_end`, `PMR`, `AMR`.
#
# =============================================================================


#' Compute pattern and attribute accuracy by test length
#'
#' Collapses the per-item hit records of an [n01_run()] result into one row per
#' test length, so accuracy can be read as a function of how many items were
#' administered instead of as the single number [n01_indices()] reports. It
#' serves both branches of the dichotomous nonparametric framework, NPC and
#' GNPC, because it reads the stored hit records and never the responses; the
#' framework only decides who produced them. Nothing is re-estimated, no
#' calibration is performed and no random number is consumed.
#'
#' The curve is a "reached length" summary, not a per-item one: the row for
#' length \eqn{\ell} pools every examinee whose test had at least \eqn{\ell}
#' items, and `n_at_length` says how many that was. That is the only fair way
#' to read a variable-length condition, where later rows rest on fewer and
#' longer tests. Both papers cited below assess a condition by the pattern match
#' rate (PMR) and the attribute match rate (AMR); evaluating them at every
#' length is a reporting device of this package, not a numbered equation of
#' either paper.
#'
#' @param out An `n01_result`, typically the value of [n01_run()]. It must carry
#'   `truth` (the `N x K` 0/1 matrix of true patterns; `NULL` is refused,
#'   because there would be nothing to compare with), the per-item records
#'   `hit_pattern` (an `N x Lmax` logical matrix) and `hit_attr` (an `N x Lmax`
#'   integer matrix holding, per cell, how many attributes were already
#'   correct), plus `n_steps` (integer vector of length `N`, the realized test
#'   length, identical to `test_length`) and `est` (read only to recover `K`).
#'   The records exist only when the run supplied `truth` and left
#'   `curve = TRUE`, so a result without them is refused; any other class is
#'   refused as well, before any computation. `out` is the only argument, it
#'   has no default and it is not modified.
#'
#' @return An object of class `n01_curve` that also inherits from `data.frame`,
#'   with `L = max(out$n_steps)` rows, one per test length in increasing order,
#'   and five columns:
#'   \describe{
#'     \item{`test_length`}{integer, the length being summarized, `1..L`.}
#'     \item{`n_at_length`}{integer, the number of examinees whose test had at
#'       least `test_length` items; `N` in the first row, non-increasing down
#'       the table, and always at least 1 because `L` is the largest realized
#'       length.}
#'     \item{`n_end`}{integer, the number of examinees whose test ended exactly
#'       at `test_length`; it sums to `N` over the column, because every test
#'       ends once, and in a fixed-length design it is `0` except in the last
#'       row.}
#'     \item{`PMR`}{numeric in `[0, 1]`: the share of the `n_at_length`
#'       examinees whose pattern estimate after `test_length` items is already
#'       correct.}
#'     \item{`AMR`}{numeric in `[0, 1]`: the mean number of correct attributes
#'       after `test_length` items over the same examinees, divided by `K`.}
#'   }
#'   The attributes `selection`, `estimator`, `frame`, `termination` (the rule's
#'   type), `K` and `n` copy the run's settings and dimensions, and
#'   [print.n01_curve()] reads them; row subsetting keeps them, so `cv[1:3, ]`
#'   still prints the header of the whole run. `PMR` never exceeds `AMR` in a
#'   row, and neither accuracy column is `NA`: since `L` is the maximum realized
#'   length, at least one examinee reached every returned row. The object is a
#'   data frame, so `head()`, `[` and [as.data.frame()] work, and
#'   [as.data.frame()] drops the class but keeps the attributes; the only
#'   method of its own is [print.n01_curve()].
#'
#' @details
#' Write \eqn{h_{i\ell}} for the entry of `hit_pattern` in row \eqn{i} and
#' column \eqn{\ell}, \eqn{a_{i\ell}} for the same entry of `hit_attr`, and
#' \eqn{L_i} for `out$n_steps[i]`. With \eqn{S_\ell} the set of examinees whose
#' test had at least \eqn{\ell} items,
#' \deqn{PMR_\ell = \frac{1}{|S_\ell|} \sum_{i \in S_\ell} h_{i\ell}, \qquad
#'   AMR_\ell = \frac{1}{K\,|S_\ell|} \sum_{i \in S_\ell} a_{i\ell},}
#' `n_at_length` is \eqn{|S_\ell|}, and `n_end` counts the examinees with
#' \eqn{L_i = \ell}.
#'
#' \strong{The records are cumulative.} After every administered item the run
#' stores whether the pattern estimate *at that point* already equals the truth,
#' and how many attributes it already gets right, so the row for \eqn{\ell}
#' means "accuracy after \eqn{\ell} items", not "accuracy of item \eqn{\ell}".
#' Because \eqn{S_\ell} shrinks as \eqn{\ell} grows, a fall from one row to the
#' next mixes one more item with a different set of examinees: the curve need
#' not be monotone and is not a learning curve.
#'
#' \strong{Reading the ends.} In a fixed-length design everyone reaches every
#' length, `n_at_length` is `N` throughout and the last row reproduces the
#' `PMR` and `AMR` of [n01_indices()] exactly. In a variable-length design the
#' last row pools the longest tests only, so it is *not* the condition-level
#' index, which averages each examinee at their own length; with the seeds below
#' the two read `0.609` and `0.700` and must not be substituted for each other.
#'
#' \strong{Edge cases and cost.} [n01_run()] always administers a first item,
#' so \eqn{L \ge 1} and the "no item was administered" guard is reachable only
#' for a hand-edited result. With `N = 1` every row has `n_at_length = 1`,
#' `PMR` is `0` or `1` and `AMR` is a multiple of `1 / K`. The cost is
#' `O(N L)`: two reductions per length plus one small data frame per row, a few
#' milliseconds for `N = 300`, `L = 20`; no random number is consumed.
#'
#' The function stops with an error when
#' \itemize{
#'   \item `out` is not an `n01_result`;
#'   \item `out$truth` is `NULL`, because the run had no truth to compare
#'     against;
#'   \item `out$hit_pattern` or `out$hit_attr` is `NULL`, because the run used
#'     `curve = FALSE` and kept no per-item record;
#'   \item no item was administered, i.e. `max(out$n_steps) < 1`.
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
#' @seealso [n01_run()] for `truth`, `curve` and the hit records;
#'   [n01_indices()] for the single test-level summary;
#'   [print.n01_curve()] for the display; [n01_stop_drdsm()] for the
#'   variable-length rule used below.
#' @family n01 indices
#'
#' @examples
#' set.seed(1)
#' ## ---- 1) a fixed-length condition: one row per test length
#' Q    <- n01_gen_Q(K = 3, J = 12, seed = 1)
#' bank <- n01_bank(Q)
#' d    <- n01_gen_data(Q, N = 30, model = "DINA", gs.parm = c(0.2, 0.1),
#'                      seed = 2)
#' out  <- n01_run(bank, d$dat, selection = "DWIR",
#'                 termination = n01_stop_fixed(6), truth = d$attribute,
#'                 seed = 3)
#' cv   <- n01_precision_curve(out)
#' cv                        # 6 rows, one per test length
#' cv$n_at_length            # 30 30 30 30 30 30: everyone reached every length
#' cv$n_end                  # 0 0 0 0 0 30: every test ends only at length 6
#' round(cv$PMR, 3)          # 0.267 0.367 0.500 0.633 0.567 0.600
#' round(cv$AMR, 3)          # 0.633 0.678 0.789 0.800 0.811 0.811
#' ## with a fixed length the last row is exactly the test-level index
#' all.equal(unname(c(cv$PMR[6], cv$AMR[6])),
#'           unname(n01_indices(out)[c("PMR", "AMR")]))
#'
#' ## ---- 2) a variable-length rule: the pool shrinks as the tests run on
#' out_v <- n01_run(bank, d$dat, selection = "DWIR",
#'                  termination = n01_stop_drdsm(0.8, 0.1, max_length = 10),
#'                  truth = d$attribute, seed = 3)
#' cv_v <- n01_precision_curve(out_v)
#' cv_v$n_at_length          # 30 30 30 30 28 26 26 24 23 23
#' cv_v$n_end                # 0 0 0 2 2 0 2 1 0 23
#' sum(cv_v$n_end)           # 30: every examinee ends exactly once
#' all(diff(cv_v$n_at_length) <= 0)   # TRUE: nobody is counted twice
#' ## the last row is NOT the condition-level PMR: it pools the longest tests
#' round(c(cv_v$PMR[10], n01_indices(out_v)[["PMR"]]), 3)   # 0.609 0.700
#'
#' \donttest{
#' ## ---- 3) the prerequisites, and what happens without them
#' out_nt <- n01_run(bank, d$dat, termination = n01_stop_fixed(6), seed = 4)
#' tryCatch(n01_precision_curve(out_nt),
#'          error = function(e) conditionMessage(e))
#' out_nc <- n01_run(bank, d$dat, termination = n01_stop_fixed(6),
#'                   truth = d$attribute, curve = FALSE, seed = 4)
#' tryCatch(n01_precision_curve(out_nc),
#'          error = function(e) conditionMessage(e))
#' tryCatch(n01_precision_curve(list()),
#'          error = function(e) conditionMessage(e))
#' }
#' @export
n01_precision_curve <- function(out) {
  if (!inherits(out, "n01_result")) {
    .cdcat_abort("`out` must be an `n01_run()` result.")
  }
  if (is.null(out$truth)) {
    .cdcat_abort("No `truth`; pass `truth = ` to `n01_run()`.")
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
  res <- do.call(rbind, rows)
  structure(res,
            class = c("n01_curve", "data.frame"),
            selection = out$selection, estimator = out$estimator,
            frame = out$frame, termination = out$termination$type,
            K = K, n = nrow(out$est))
}


#' Print an accuracy curve by test length
#'
#' Shows the settings stored by [n01_precision_curve()] in a three-line header
#' and then the five-column table, with the two accuracy columns rounded to
#' `digits` decimal places. It is a display method and not a summary: it
#' computes nothing, reads only the attributes and the columns, and returns `x`
#' invisibly. A missing setting does not stop it, because each one falls back to
#' `"?"`, so a hand-built frame that carries the class still prints.
#'
#' @param x An `n01_curve` from [n01_precision_curve()]: a `data.frame` with the
#'   columns `test_length`, `n_at_length`, `n_end`, `PMR` and `AMR` and the
#'   attributes `selection`, `estimator`, `frame`, `termination`, `K` and `n`.
#'   The class alone is not enough, because the table is printed through
#'   [as.data.frame()]: an object that carries the class without being a data
#'   frame prints the header and then fails to coerce. The settings themselves
#'   are optional (see Details). An object of another class is not
#'   special-cased: ordinary S3 dispatch applies.
#' @param ... Ignored, present for S3 consistency. Pass `digits` by name: an
#'   unnamed second argument lands here and has no effect, so `print(cv, 2)`
#'   silently prints with the default 3.
#' @param digits Number of decimal places for `PMR` and `AMR`: a single number,
#'   default `3L`, passed to [round()]. It is not validated and no zero-padding
#'   follows, so `digits = 4` prints `0.2667` and not `0.26670`, while a
#'   negative value rounds to the nearest ten and prints `0`. A non-numeric
#'   value makes [round()] fail after the header has already been printed.
#'
#' @return `x`, invisibly. The visible effect is the printed text; the value is
#'   the same object, not a copy, so `identical(print(cv), cv)` is `TRUE` and
#'   the call can stand at the end of a pipeline.
#'
#' @details
#' The output has a fixed layout:
#' \enumerate{
#'   \item the class tag `"<n01_curve>"`;
#'   \item one line with the selection method, the framework in parentheses and
#'     the termination type;
#'   \item one line with the number of examinees `n` and of attributes `K`;
#'   \item a blank line;
#'   \item the data frame, with row names suppressed and `PMR` and `AMR`
#'     rounded.
#' }
#' Both settings lines describe the whole run and not the rows printed, because
#' they come from the attributes: `print(cv[1, ])` still reports every examinee
#' of the run. Row subsetting keeps the class and the attributes, while
#' [as.data.frame()] drops the class but keeps the attributes.
#'
#' \strong{The `n` fallback.} An object that lacks the attribute `n` is the one
#' place where the `"?"` fallback misfires: `$` partial matching resolves
#' `attributes(x)$n` to `names`, so the column names are printed after
#' `Examinees` instead of `NA`. This affects hand-built objects only, because a
#' curve from [n01_precision_curve()] always carries `n`; build the object with
#' that function rather than by hand when the header matters.
#'
#' Cost is three `cat()` calls, one coercion, two `round()` calls and one
#' `print.data.frame()` call: constant time, whatever the number of rows, and
#' no random number is consumed.
#'
#' @seealso [n01_precision_curve()] for the object printed here;
#'   [n01_indices()] for the same accuracy as one number per condition;
#'   [n01_run()] for the run that produced the records.
#' @family n01 indices
#'
#' @examples
#' set.seed(1)
#' ## ---- 1) the curve of one fixed-length condition, printed in full
#' Q    <- n01_gen_Q(K = 3, J = 12, seed = 1)
#' bank <- n01_bank(Q)
#' d    <- n01_gen_data(Q, N = 30, model = "DINA", gs.parm = c(0.2, 0.1),
#'                      seed = 2)
#' out  <- n01_run(bank, d$dat, selection = "DWIR",
#'                 termination = n01_stop_fixed(6), truth = d$attribute,
#'                 seed = 3)
#' cv   <- n01_precision_curve(out)
#' print(cv)                 # three header lines, a blank line, the table
#'
#' ## ---- 2) digits rounds the two accuracy columns only
#' print(cv, digits = 4)     # 0.2667 0.3667 0.5000 0.6333 0.5667 0.6000 ...
#' print(cv, digits = 1)     # 0.3 0.4 0.5 0.6 0.6 0.6 and 0.6 0.7 0.8 ...
#'
#' ## ---- 3) the return value, the header of a subset, a bare frame
#' value <- print(cv)
#' identical(value, cv)      # TRUE: the curve itself, invisibly
#' print(cv[1, ])            # still Examinees 30: the header describes the run
#' fake <- structure(
#'   data.frame(test_length = 1:2, n_at_length = c(10L, 10L), n_end = c(0L, 10L),
#'              PMR = c(0.4, 0.6), AMR = c(0.7, 0.8)),
#'   class = c("n01_curve", "data.frame"), n = 2L, K = 2L)
#' print(fake)               # the three missing settings print as "?"
#' @export
print.n01_curve <- function(x, ..., digits = 3L) {
  att <- attributes(x)
  cat("<n01_curve>\n")
  cat("  Method     :", att$selection %||% "?", "(", att$frame %||% "?", " framework)",
      "  Termination:", att$termination %||% "?", "\n")
  cat("  Examinees  :", att$n %||% NA_integer_, "  Attributes :", att$K %||% NA_integer_,
      "\n\n")
  d <- as.data.frame(x)
  d$PMR <- round(d$PMR, digits)
  d$AMR <- round(d$AMR, digits)
  print(d, row.names = FALSE)
  invisible(x)
}
