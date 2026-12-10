# =============================================================================
#                     shared validators for the npoly module
# -----------------------------------------------------------------------------
# Small helpers shared by several files live here, so they are not scattered.
#
# =============================================================================

#' Validate a category-level Qc matrix
#' @noRd
.npoly_check_qc <- function(Qc) {
  ## A category-level Qc has one row per (item, step): two integer id columns
  ## (item, step) followed by K 0/1 attribute columns. This is the one shape
  ## the whole npoly module assumes, so it is normalized here once.
  Qc <- as.matrix(Qc)
  ## as.matrix() above turns a data.frame into a plain matrix; a character
  ## column is caught here instead of silently corrupting later arithmetic.
  if (!is.numeric(Qc)) .cdcat_abort("`Qc` must be numeric.")
  ## Four columns means two ids plus K >= 2 attributes; the npoly module is
  ## a multi-attribute CD-CAT and does not support K = 1.
  if (ncol(Qc) < 4L) {
    .cdcat_abort("`Qc` needs at least 4 columns.")
  }
  ## NA would break the id comparisons below and the 0/1 masks that
  ## .npoly_eta() builds from these columns.
  if (anyNA(Qc)) .cdcat_abort("`Qc` must not contain NA.")
  ## Attribute columns become logical masks downstream, so a value that is
  ## not exactly 0 or 1 would silently change eta; reject it here.
  if (any(!Qc[, -(1:2)] %in% c(0, 1))) {
    .cdcat_abort("Attribute columns of `Qc` must be 0/1.")
  }
  ## round() instead of as.integer(): a fractional id like 2.5 must fail
  ## rather than be truncated to 2 and slip through the range checks.
  ## Item and category ids must be whole numbers, or they misalign with 1..J
  if (any(Qc[, 1:2] != round(Qc[, 1:2]))) {
    .cdcat_abort("`Qc` item and category ids must be whole numbers.")
  }
  ## Item ids must be exactly 1..J with no gaps: everything downstream
  ## addresses items by position (max_score[j], rows_of[[j]]), not by id.
  items <- as.integer(sort(unique(Qc[, 1L])))
  if (!identical(as.integer(items), seq_along(items))) {
    .cdcat_abort("`Qc` item ids must be 1..J.")
  }
  ## Step ids restart at 1 for every item and must be contiguous. max_score[j]
  ## is read off the row count, so a gap would desynchronize scores and rows.
  for (j in items) {
    s <- Qc[Qc[, 1L] == j, 2L]
    if (!identical(sort(as.integer(s)), seq_along(s))) {
      .cdcat_abort("Category ids of item ", j, " must be 1..m.")
    }
  }
  ## A step that measures no attribute yields eta = 1 for every pattern and
  ## is therefore uninformative; reject it instead of hiding it.
  if (any(rowSums(Qc[, -(1:2), drop = FALSE]) == 0)) {
    .cdcat_abort("Every category needs >= 1 attribute.")
  }
  ## This sort is the bank's flattening contract: after it, the rows of item j
  ## form one contiguous block, so stack rows and item positions agree.
  ## Sort by (item id, category id); all later code assumes rows are in step order
  Qc <- Qc[order(Qc[, 1L], Qc[, 2L]), , drop = FALSE]
  ## Drop dimnames: the bank stores plain unnamed matrices and downstream
  ## code compares shapes and rows positionally, never by name.
  unname(Qc)
}

#' Validate a positive integer scalar
#' @noRd
.npoly_count <- function(x, name) {
  ## A size must be one whole number >= 1. length() rejects vector input,
  ## x < 1 rejects 0 and negatives, and round() rejects fractions.
  if (!is.numeric(x) || length(x) != 1L || is.na(x) || x < 1 || x != round(x)) {
    .cdcat_abort("`", name, "` must be a positive integer.")
  }
  ## as.integer() is safe once validated and keeps downstream dimensions and
  ## comparisons in integer arithmetic rather than doubles.
  as.integer(x)
}

#' Validate item indices and responses
#' @noRd
.npoly_check_resp <- function(bank, administered, responses) {
  ## `administered` and `responses` are parallel vectors for one examinee:
  ## element k is the bank index of an item and its score, in that order.
  if (length(administered) != length(responses)) {
    .cdcat_abort("`administered` and `responses` must have the same length.")
  }
  ## Item indices are positions 1..J in the bank. An out-of-range index would
  ## silently pick the wrong max_score below, so it is rejected up front.
  if (length(administered) && any(administered < 1L | administered > bank$J)) {
    .cdcat_abort("`administered` has an item index out of range.")
  }
  ## An empty test is legal: there is nothing to score, and the checks below
  ## are skipped rather than evaluated on zero-length vectors.
  if (length(administered)) {
    ## Item j is scored 0..max_score[j] inclusive, where max_score is the
    ## number of steps, i.e. the number of categories minus one.
    lim <- bank$max_score[administered]
    if (any(responses < 0L | responses > lim)) {
      ## Name only the first offender: the message must point at one item and
      ## response, not dump every bad cell.
      bad <- which(responses < 0L | responses > lim)[1]
      .cdcat_abort("Response to item ", administered[bad], " (response ", responses[bad],
                   ") is outside 0..", lim[bad], ".")
    }
  }
  ## Validators are called for their error side effect only.
  invisible(TRUE)
}

#' Validate the response matrix
#' @noRd
.npoly_check_dat <- function(dat, bank) {
  ## `dat` is the complete N x J response matrix: one row per examinee, one
  ## column per item in bank order; there is no item-id column.
  dat <- as.matrix(dat)
  ## Coercion first, as in .npoly_check_qc(): a data.frame works, a character
  ## column does not.
  if (!is.numeric(dat)) .cdcat_abort("`dat` must be numeric.")
  ## NA is not "not administered" here: the adaptive code indexes `dat`
  ## directly and expects a complete, numeric matrix.
  if (anyNA(dat)) .cdcat_abort("`dat` must not contain NA.")
  ## Scores are integer counts in 0..max_score; fractions are errors, not
  ## values to round, because they cannot come from a real response.
  if (any(dat < 0) || any(dat != round(dat))) {
    .cdcat_abort("`dat` must be non-negative integers.")
  }
  ## Column j must be item j of the bank: the per-item bounds below use
  ## bank$max_score without any name matching.
  if (ncol(dat) != bank$J) {
    .cdcat_abort("`dat` has ", ncol(dat), " columns, but the bank has ", bank$J, " items.")
  }
  ## The upper bound varies by item, so it is checked column by column; one
  ## scalar comparison against max(max_score) would accept invalid scores.
  for (j in seq_len(bank$J)) {
    if (any(dat[, j] > bank$max_score[j])) {
      .cdcat_abort("Item ", j, " has responses above its maximum score ",
                   bank$max_score[j], ".")
    }
  }
  ## Same normalization as Qc: return a plain unnamed numeric matrix.
  unname(dat)
}

#' Validate a probability-like scalar
#' @noRd
.npoly_prob <- function(x, name, min = 1e-8) {
  ## A probability-like scalar: one number in [min, 1]. `min` lets a caller
  ## admit 0 (a zero threshold or weight) while the default 1e-8 keeps a true
  ## probability strictly positive.
  if (!is.numeric(x) || length(x) != 1L || is.na(x) || x < min || x > 1) {
    .cdcat_abort("`", name, "` must lie in [", min, ", 1].")
  }
  ## Normalize to double so later arithmetic does not carry integer storage.
  as.numeric(x)
}


#' Stacked row indices of all (item, retained scenario) pairs
#' @noRd
.npoly_scen_rows <- function(rows_of, max_score) {
  ## A retained scenario is one step kept by npoly_scenarios(): the last step
  ## m, the first step 1, and the middle step ceil(m / 2). unique() reduces
  ## these to 1 scenario for m = 1 and 2 for m = 2, which is the reference
  ## implementation's rule; m >= 3 keeps all three.
  ##
  ## The result holds flattened row indices into stack_c / stack_w, appended
  ## in item order. It is consumed with .npoly_scen_item() as a matched
  ## (row, item) pair, so the two functions must apply the same rule. The
  ## number of rows per item varies, so c() growth is fine: this runs once
  ## per bank, not at every selection step.
  out <- integer(0)
  for (j in seq_along(rows_of)) {
    ## Last step first, then 1 and the middle; .npoly_scen_item() only needs
    ## the resulting count, but the order fixes the pair layout.
    hs <- unique(as.integer(c(max_score[j], 1L, (max_score[j] + 1L) %/% 2L)))
    ## rows_of[[j]][h] is the stacked row of item j at step h.
    out <- c(out, rows_of[[j]][hs])
  }
  out
}


#' Item id of each stacked scenario row
#' @noRd
.npoly_scen_item <- function(max_score) {
  ## Item id of each row built by .npoly_scen_rows(), in the same order. Only
  ## the number of retained scenarios matters here; the steps themselves are
  ## irrelevant once the rows are laid out.
  out <- integer(0)
  for (j in seq_along(max_score)) {
    ## Recompute the count with the exact scenario expression: changing one
    ## function without the other would desynchronize rows and item ids.
    n <- length(unique(as.integer(c(max_score[j], 1L, (max_score[j] + 1L) %/% 2L))))
    ## rep.int() is the cheap scalar form of rep().
    out <- c(out, rep.int(j, n))
  }
  out
}
