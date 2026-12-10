# =============================================================================
#                     shared validators for the npoly module
# -----------------------------------------------------------------------------
# Small helpers shared by several files live here, so they are not scattered.
#
# =============================================================================

#' Validate a category-level Qc matrix
#' @noRd
.npoly_check_qc <- function(Qc) {
  Qc <- as.matrix(Qc)
  if (!is.numeric(Qc)) .cdcat_abort("`Qc` must be numeric.")
  if (ncol(Qc) < 4L) {
    .cdcat_abort("`Qc` needs at least 4 columns.")
  }
  if (anyNA(Qc)) .cdcat_abort("`Qc` must not contain NA.")
  if (any(!Qc[, -(1:2)] %in% c(0, 1))) {
    .cdcat_abort("Attribute columns of `Qc` must be 0/1.")
  }
  ## Item and category ids must be whole numbers, or they misalign with 1..J
  if (any(Qc[, 1:2] != round(Qc[, 1:2]))) {
    .cdcat_abort("`Qc` item and category ids must be whole numbers.")
  }
  items <- as.integer(sort(unique(Qc[, 1L])))
  if (!identical(as.integer(items), seq_along(items))) {
    .cdcat_abort("`Qc` item ids must be 1..J.")
  }
  for (j in items) {
    s <- Qc[Qc[, 1L] == j, 2L]
    if (!identical(sort(as.integer(s)), seq_along(s))) {
      .cdcat_abort("Category ids of item ", j, " must be 1..m.")
    }
  }
  if (any(rowSums(Qc[, -(1:2), drop = FALSE]) == 0)) {
    .cdcat_abort("Every category needs >= 1 attribute.")
  }
  ## Sort by (item id, category id); all later code assumes rows are in step order
  Qc <- Qc[order(Qc[, 1L], Qc[, 2L]), , drop = FALSE]
  unname(Qc)
}

#' Validate a positive integer scalar
#' @noRd
.npoly_count <- function(x, name) {
  if (!is.numeric(x) || length(x) != 1L || is.na(x) || x < 1 || x != round(x)) {
    .cdcat_abort("`", name, "` must be a positive integer.")
  }
  as.integer(x)
}

#' Validate item indices and responses
#' @noRd
.npoly_check_resp <- function(bank, administered, responses) {
  if (length(administered) != length(responses)) {
    .cdcat_abort("`administered` and `responses` must have the same length.")
  }
  if (length(administered) && any(administered < 1L | administered > bank$J)) {
    .cdcat_abort("`administered` has an item index out of range.")
  }
  if (length(administered)) {
    lim <- bank$max_score[administered]
    if (any(responses < 0L | responses > lim)) {
      bad <- which(responses < 0L | responses > lim)[1]
      .cdcat_abort("Response to item ", administered[bad], " (response ", responses[bad],
                   ") is outside 0..", lim[bad], ".")
    }
  }
  invisible(TRUE)
}

#' Validate the response matrix
#' @noRd
.npoly_check_dat <- function(dat, bank) {
  dat <- as.matrix(dat)
  if (!is.numeric(dat)) .cdcat_abort("`dat` must be numeric.")
  if (anyNA(dat)) .cdcat_abort("`dat` must not contain NA.")
  if (any(dat < 0) || any(dat != round(dat))) {
    .cdcat_abort("`dat` must be non-negative integers.")
  }
  if (ncol(dat) != bank$J) {
    .cdcat_abort("`dat` has ", ncol(dat), " columns, but the bank has ", bank$J, " items.")
  }
  for (j in seq_len(bank$J)) {
    if (any(dat[, j] > bank$max_score[j])) {
      .cdcat_abort("Item ", j, " has responses above its maximum score ",
                   bank$max_score[j], ".")
    }
  }
  unname(dat)
}

#' Validate a probability-like scalar
#' @noRd
.npoly_prob <- function(x, name, min = 1e-8) {
  if (!is.numeric(x) || length(x) != 1L || is.na(x) || x < min || x > 1) {
    .cdcat_abort("`", name, "` must lie in [", min, ", 1].")
  }
  as.numeric(x)
}


#' Stacked row indices of all (item, retained scenario) pairs
#' @noRd
.npoly_scen_rows <- function(rows_of, max_score) {
  out <- integer(0)
  for (j in seq_along(rows_of)) {
    hs <- unique(as.integer(c(max_score[j], 1L, (max_score[j] + 1L) %/% 2L)))
    out <- c(out, rows_of[[j]][hs])
  }
  out
}


#' Item id of each stacked scenario row
#' @noRd
.npoly_scen_item <- function(max_score) {
  out <- integer(0)
  for (j in seq_along(max_score)) {
    n <- length(unique(as.integer(c(max_score[j], 1L, (max_score[j] + 1L) %/% 2L))))
    out <- c(out, rep.int(j, n))
  }
  out
}
