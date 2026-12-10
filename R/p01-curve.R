# =============================================================================
#                  per-item accuracy curve (PMR / AMR by test length)
# -----------------------------------------------------------------------------
# With a fixed 20-item test an examinee has a running estimate after item 1, 2, ...
# With a 20-item test every examinee has a running estimate after item 1, 2, ...;
# comparing each of them with the truth gives the accuracy-by-length curve.
#
# [NAMING] The column is `test_length` (items answered), not `j`; `j` is an item id.
# [NAMING] The column is `test_length` (number of items answered), not `j`: in
# this package `j` is an item id in the bank, while this is a test length. The
# attribute index stays k.
#
# [VARIABLE LENGTH] Test lengths differ, so a length is computed only over examinees
# who reached it (that is `n_at_length`), never over those who already stopped.
# [VARIABLE LENGTH] Test lengths differ, so a given length is computed only over
# the examinees who actually reached it (that is `n_at_length`). Including those
# who already stopped would bias the tail upwards: they stopped because they
# were already right.
# =============================================================================


#' Per-item accuracy curve: PMR / AMR by test length
#'
#' Uses the per-item hit records left by [p01_run()] to build the PMR / AMR curve.
#'
#' Uses the per-item hit records stored by [p01_run()] to compute the pattern
#' match rate (PMR) and attribute match rate (AMR) after 1, 2, ... items, up to
#' termination.
#'
#' The column is `test_length` (items answered), not `j`, because `j` denotes an
#' item id in the bank.
#'
#' **Variable length**: a given length uses only the examinees who reached it;
#' `n_at_length` reports how many that is.
#'
#' @param out A `p01_result` from `p01_run()` with `truth` supplied.
#'   A `p01_result` produced with `truth` supplied and `curve = TRUE`.
#'
#' @return A `p01_curve` (also a data frame), one row per test length:
#'   * `test_length`: items answered;
#'   * `n_at_length`: examinees reaching that length (decreasing if variable);
#'   * `n_end`: examinees stopping exactly there (only the last row is nonzero when fixed);
#'   * `PMR`: pattern accuracy of those examinees at that length;
#'
#'   A `p01_curve` (a data frame), one row per test length: `test_length`,
#'   `n_at_length`, `n_end`, `PMR`, `AMR`.
#'
#' @examples
#' Q  <- p01_gen_Q(K = 3, J = 20, seed = 1)
#' gs <- cbind(g = rep(0.15, 20), s = rep(0.10, 20))
#' bank <- p01_gen_bank(Q, gs.parm = gs)
#' d  <- p01_gen_data(Q, N = 60, gs.parm = gs, seed = 2)
#'
#' out <- p01_run(bank, d$dat, selection = "PWKL", estimator = "MAP",
#'                termination = p01_stop_fixed(10), truth = d$attribute,
#'                seed = 3)
#' p01_precision_curve(out)
#'
#' out2 <- p01_run(bank, d$dat, selection = "PWKL",
#'                 termination = p01_stop_dual(0.8, 0.1, max_length = 15),
#'                 truth = d$attribute, seed = 3)
#' head(p01_precision_curve(out2), 8)
#' @export
p01_precision_curve <- function(out) {
  if (!inherits(out, "p01_result")) {
    .cdcat_abort("`out` must be the result of `p01_run()`.")
  }
  if (is.null(out$truth)) {
    .cdcat_abort("No `truth` in the result; pass `truth = ` to `p01_run()`.")
  }
  if (is.null(out$hit_pattern) || is.null(out$hit_attr)) {
    .cdcat_abort("No per-item records in the result; rerun with the default `curve = TRUE`.")
  }

  n_steps <- out$n_steps
  L <- if (length(n_steps)) max(n_steps) else 0L
  if (L < 1L) .cdcat_abort("No item was administered.")
  K <- ncol(out$est)

  rows <- vector("list", L)
  for (len in seq_len(L)) {
    idx <- which(n_steps >= len)
    rows[[len]] <- data.frame(
      test_length  = len,
      n_at_length  = length(idx),
      n_end        = sum(n_steps == len),
      PMR          = if (length(idx)) mean(out$hit_pattern[idx, len]) else NA_real_,
      AMR          = if (length(idx)) mean(out$hit_attr[idx, len]) / K else NA_real_,
      stringsAsFactors = FALSE
    )
  }
  res <- do.call(rbind, rows)

  structure(res,
            class = c("p01_curve", "data.frame"),
            selection = out$selection,
            estimator = out$estimator,
            termination = out$termination$type,
            K = K,
            n = nrow(out$est))
}


#' Print a per-item accuracy curve
#'
#' @param x A `p01_curve`.
#' @param ... Unused.
#' @param digits Decimal places, default 3.
#' @return The object, invisibly.
#' @export
print.p01_curve <- function(x, ..., digits = 3L) {
  att <- attributes(x)
  cat("<p01_curve>\n")
  cat("  Selection :", att$selection %||% "?", "  Estimator :",
      att$estimator %||% "?", "  Termination :", att$termination %||% "?", "\n")
  cat("  Examinees :", att$n %||% NA_integer_, "  Attributes :", att$K %||% NA_integer_,
      "\n\n")
  d <- as.data.frame(x)
  d$PMR <- round(d$PMR, digits)
  d$AMR <- round(d$AMR, digits)
  print(d, row.names = FALSE)
  invisible(x)
}
