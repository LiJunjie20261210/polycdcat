# =============================================================================
# p01-bank.R  --  item bank (p01_bank)
# -----------------------------------------------------------------------------
# The p01 module has one kind of bank: dichotomous, parametric. It wraps three
# externally supplied matrices:
#
#   Q   : J x K        attributes measured by each item
#   p1  : J x 2^K      P(X_j = 1 | alpha), one column per attribute pattern
#   Q   : J x K        which attributes each item measures
#   p1  : J x 2^K      P(X_j = 1 | alpha), one column per attribute pattern
#   irp : J x 2^K      ideal response (0/1), used by the termination rules
#
# The constructor validates, checks p1 against Q, and precomputes the KL log tables.
# The constructor does three things: validate, check that p1 agrees with Q, and
# precompute the log tables the KL indices need. If validation fails it stops;
# it never "makes do".
#
# [WHY PRECOMPUTE] Each KL / PWKL selection evaluates J x 2^K values, but log(p1),
# log(1 - p1) and h = p1*log(p1) + (1-p1)*log(1-p1) do not depend on the current estimate,
# [WHY PRECOMPUTE] KL / PWKL evaluate a J x 2^K matrix at every selection, and
# log(p1), log(1 - p1) and h = p1*log(p1) + (1-p1)*log(1-p1) do not depend on
# the current estimate, only on the bank. Stored in bank$cache, the main loop
# never takes a logarithm again.
# =============================================================================


# -----------------------------------------------------------------------------
# Internal validation helpers
# -----------------------------------------------------------------------------

#' Validate a single positive integer count
#'
#' The validator behind every count argument of the module. A value is accepted
#' when it is numeric, of length one, not `NA`, at least `min` and equal to its
#' own integer cast; anything else raises an error that names the argument
#' through `name`. Doubles such as `5` are accepted and returned as integers.
#'
#' @param x Value to check, a length-one numeric.
#' @param name Argument name quoted in the error message, e.g. `"length"`.
#' @param min Smallest accepted value, a whole number, default `1`.
#'
#' @return An integer scalar: `x` coerced with [as.integer()].
#' @noRd
.p01_check_count <- function(x, name, min = 1L) {
  if (!is.numeric(x) || length(x) != 1L || is.na(x) ||
      x < min || x != as.integer(x)) {
    .cdcat_abort("`", name, "` must be a single integer >= ", min, ".")
  }
  as.integer(x)
}

#' Validate a Q-matrix
#'
#' Accepts a matrix or a data frame and enforces the module's structural rules:
#' numeric, no `NA`, entries only 0 and 1, at least one row and one column, no
#' all-zero row (an item measuring nothing) and no all-zero column (an attribute
#' measured by no item). Column names are added as `A1`...`AK` when absent and
#' kept otherwise.
#'
#' @param Q Q-matrix to validate, `J` rows and `K` columns.
#' @return The validated numeric matrix, with column names `A1`...`AK` when the
#'   input had none.
#' @noRd
.p01_check_Q <- function(Q) {
  if (is.data.frame(Q)) Q <- as.matrix(Q)
  if (!is.matrix(Q)) .cdcat_abort("`Q` must be a matrix or a data frame.")
  if (!is.numeric(Q)) .cdcat_abort("`Q` must be numeric.")
  if (anyNA(Q)) .cdcat_abort("`Q` contains NA.")
  if (!all(Q %in% c(0, 1))) .cdcat_abort("`Q` may only contain 0 and 1.")
  if (nrow(Q) < 1L || ncol(Q) < 1L) {
    .cdcat_abort("`Q` must have at least one row and one column.")
  }
  if (any(rowSums(Q) == 0)) {
    .cdcat_abort("`Q` items that measure no attribute: ",
                 paste(which(rowSums(Q) == 0), collapse = ", "), ".")
  }
  if (any(colSums(Q) == 0)) {
    .cdcat_abort("`Q` attributes that no item measures: ",
                 paste(which(colSums(Q) == 0), collapse = ", "), ".")
  }
  if (is.null(colnames(Q))) colnames(Q) <- paste0("A", seq_len(ncol(Q)))
  Q
}

#' Validate an "item x pattern" probability matrix
#'
#' Checks the type, the shape, the missing values and the range of a `J x L`
#' matrix of probabilities. Used for `p1` and for `irp`; the message quotes
#' `what`, so the caller's argument name appears in the error.
#'
#' @param x Matrix to check, `J` rows and `L` columns.
#' @param J Number of items.
#' @param L Number of attribute patterns.
#' @param what Name used in the error message (`"p1"` or `"irp"`).
#' @return A double matrix of dimension `J x L`.
#' @noRd
.p01_check_prob_matrix <- function(x, J, L, what) {
  x <- as.matrix(x)
  if (!is.numeric(x)) .cdcat_abort("`", what, "` must be a numeric matrix.")
  storage.mode(x) <- "double"
  if (!identical(dim(x), c(J, L))) {
    .cdcat_abort("`", what, "` must be a ", J, " x ", L,
                 " matrix (one row per item, one column per attribute pattern), not ",
                 paste(dim(x), collapse = " x "), ".")
  }
  if (anyNA(x)) .cdcat_abort("`", what, "` contains NA.")
  if (any(x < 0 | x > 1)) .cdcat_abort("`", what, "` values must lie in [0, 1].")
  x
}

#' Check that p1 depends only on the attributes an item measures
#'
#' Item `j` may react only to the attributes in its Q-row, so patterns that
#' agree on those attributes are indistinguishable for it and must receive the
#' same success probability. A within-group range above `1e-8` means `p1` and
#' `Q` disagree, which is the most common manual-entry mistake; the error names
#' the item.
#'
#' @param p1 `J x L` matrix of success probabilities.
#' @param Q Q-matrix.
#' @param ks Pattern table.
#' @return `TRUE` invisibly when the check passes.
#' @noRd
.p01_check_p1_depends_on_Q <- function(p1, Q, ks) {
  for (j in seq_len(nrow(Q))) {
    kj <- which(Q[j, ] == 1L)
    key <- .cdcat_pattern_key(ks[, kj, drop = FALSE])
    spread <- tapply(p1[j, ], key, function(z) diff(range(z)))
    if (any(unlist(spread, use.names = FALSE) > 1e-8)) {
      .cdcat_abort("`p1` row ", j, " differs across patterns that share the same measured attributes;",
                   " P(X = 1) may depend only on the attributes measured by item ", j, ".")
    }
  }
  invisible(TRUE)
}

#' Conjunctive ideal response implied by Q
#'
#' Row `j` is 1 for every pattern that masters all the attributes item `j`
#' measures and 0 otherwise. The input is `Q` rather than `p1`, so the result is
#' 0/1 by construction even when the item parameters are noisy.
#'
#' @param Q Q-matrix.
#' @param ks Pattern table.
#' @return A `J x L` integer 0/1 matrix.
#' @noRd
.p01_irp_conjunctive <- function(Q, ks) {
  out <- matrix(0L, nrow(Q), nrow(ks))
  for (j in seq_len(nrow(Q))) {
    kj <- which(Q[j, ] == 1L)
    out[j, ] <- as.integer(rowSums(ks[, kj, drop = FALSE]) == length(kj))
  }
  out
}

#' Project GDINA's per-item parameter vectors onto the full pattern table
#'
#' `coef(fit, what = "catprob")` gives one vector of length `2^K_j` per item,
#' indexed by the attributes that item measures. Each vector is expanded to the
#' `2^K` columns by matching the reduced pattern of the measured attributes,
#' which is exact because GDINA defines the probabilities per reduced pattern.
#'
#' @param Q Q-matrix.
#' @param catprob List of length `J`; element `j` is a numeric vector of length
#'   `2^K_j`, in the row order of `GDINA::attributepattern(K_j)`.
#' @return A `J x 2^K` matrix.
#' @noRd
.p01_p1_from_catprob <- function(Q, catprob) {
  if (!is.list(catprob) || length(catprob) != nrow(Q)) {
    .cdcat_abort("`catprob` must be a list of length ", nrow(Q), " (one entry per item).")
  }
  ks <- cdcat_patterns(ncol(Q))
  out <- matrix(0, nrow(Q), nrow(ks))
  for (j in seq_len(nrow(Q))) {
    kj <- which(Q[j, ] == 1L)
    par <- as.numeric(catprob[[j]])
    if (length(par) != 2L^length(kj)) {
      .cdcat_abort("Item ", j, " has ", length(par), " parameters but measures ",
                   length(kj), " attributes, which needs ", 2L^length(kj), " values.")
    }
    grid <- GDINA::attributepattern(length(kj))
    idx <- match(.cdcat_pattern_key(ks[, kj, drop = FALSE]),
                 .cdcat_pattern_key(grid))
    if (anyNA(idx)) {
      .cdcat_abort("Internal error: attribute pattern order is inconsistent; cannot project item ", j, ".")
    }
    out[j, ] <- par[idx]
  }
  out
}


# -----------------------------------------------------------------------------
# Constructor
# -----------------------------------------------------------------------------

#' Build a dichotomous (0/1) item bank
#'
#' Wraps a Q-matrix and its pattern-level success probabilities into the object
#' every other function of this module consumes. Nothing is estimated here:
#' `p1` is taken as given, so a bank can be built by hand, from true parameters
#' or from a fitted model, without any response data. The one structural
#' requirement is that `p1` agrees with `Q`: an item's success probability may
#' depend only on the attributes that item measures, and a violation is the
#' usual hand-entry mistake, reported with the offending item. `p1` holds the
#' response function \eqn{P(X_j = 1 \mid \alpha_a)} of the G-DINA framework
#' (de la Torre, 2011). [p01_gen_bank()] resolves DINA or G-DINA parameters
#' through GDINA, [p01_as_bank()] imports an existing fit, and both end up
#' calling this constructor. A bank with `J = 300` items and `K = 5` attributes
#' is built in about 0.1 s.
#'
#' @param Q Q-matrix. A numeric matrix or data frame with `J` rows (items) and
#'   `K` columns (attributes), entries only 0 and 1; a data frame is coerced
#'   with [as.matrix()]. Every row and every column must contain at least one 1:
#'   an item that measures no attribute and an attribute that no item measures
#'   are both refused, and the message lists the offending rows or columns.
#'   Column names are kept when present and set to `A1`...`AK` when absent.
#'   `Q` fixes `J`, `K`, the pattern table `ks` and the default `irp`; it is not
#'   used otherwise, because all item information lives in `p1`.
#' @param p1 Matrix of success probabilities. A `J x 2^K` numeric matrix whose
#'   column `a` is \eqn{P(X_j = 1 \mid \alpha_a)} for row `a` of
#'   [cdcat_patterns()] -- the pattern order used everywhere in this package,
#'   which for `K >= 3` is grouped by the number of mastered attributes (`000`,
#'   `100`, `010`, `001`, `110`, ...) and is not binary counting order. Entries
#'   must lie in `[0, 1]` and no `NA` is allowed; 0 and 1 are legal and are
#'   clamped only inside `cache`, never in `p1` itself. Patterns that agree on
#'   the attributes item `j` measures must receive the same value, to within
#'   `1e-8`, otherwise an error names that row. A shape mismatch reports both
#'   the expected and the received dimension.
#' @param irp Ideal response matrix. A `J x 2^K` matrix of 0/1 entries in the
#'   same column order as `p1`, or `NULL` (default) for the conjunctive ideal
#'   response implied by `Q`: item `j` is 1 exactly for the patterns that master
#'   every attribute in row `j` of `Q`. Only 0 and 1 are accepted, so `0.5`,
#'   `NA` or a wrong dimension raise an error. The argument is stored as given,
#'   so a disjunctive (`1 - conjunctive`) or a fitted ideal response can be
#'   supplied; `irp` is read by the distance-based termination rules, not by the
#'   parametric selection indices.
#' @param model Model name. A character scalar recording which model produced
#'   `p1`, default `"DINA"`, for example `"GDINA"` or `"RRUM"`. It is stored and
#'   shown by `print()` only and is never checked against `p1`, so a bank built
#'   from DINO parameters keeps whatever label is passed, without an error.
#' @param source Provenance note. A character scalar, default `"user"`,
#'   describing where the bank came from; the built-in paths write `"GDINA"`,
#'   `"cdcatR"` or `"generated"`. Stored and printed, never used in a
#'   computation and not validated, so any value is accepted and stored as is.
#' @param params Parameter status. One of `"estimated"` (the default) or
#'   `"known"`, matched with [match.arg()], so an abbreviation such as `"est"`
#'   is accepted. It records whether `p1` came from a calibration sample or from
#'   the true generating values, which matters when accuracy indices are
#'   interpreted; nothing in the computation branches on it. Note that
#'   [p01_gen_bank()] defaults to `"known"`, the opposite of this constructor.
#'
#' @return An object of class `p01_bank`, a list with elements:
#'   \describe{
#'     \item{`Q`}{the validated `J x K` numeric 0/1 matrix, with column names
#'       `A1`...`AK` when the input had none.}
#'     \item{`K`, `J`}{integer scalars: the number of attributes and the number
#'       of items.}
#'     \item{`ks`}{the `2^K x K` integer pattern table from
#'       [cdcat_patterns()], columns `A1`...`AK`. Column `a` of every matrix
#'       below belongs to row `a` of `ks`.}
#'     \item{`p1`}{`J x 2^K` numeric matrix of success probabilities, stored
#'       exactly as supplied; `p1[j, a]` is
#'       \eqn{P(X_j = 1 \mid \alpha_a)}.}
#'     \item{`irp`}{`J x 2^K` numeric 0/1 matrix of ideal responses: the
#'       argument when given, otherwise the conjunctive one implied by `Q`.}
#'     \item{`cache`}{a list of four `J x 2^K` numeric matrices derived from
#'       `p1`: `A` is `p1` clamped to `[1e-12, 1 - 1e-12]`, `lg` is `log(A)`,
#'       `lg1` is `log(1 - A)` and `h` is `p1 * lg + (1 - p1) * lg1`. Read by
#'       the KL and GDI selection indices ([p01_sel_kl()], [p01_sel_gdi()]);
#'       treat it as read-only.}
#'     \item{`model`, `source`, `params`}{character scalars, the three
#'       provenance arguments held as supplied.}
#'   }
#'   `print()` shows size, `p1` range and provenance and returns the bank
#'   invisibly. There is no `summary()` or `as.data.frame()` method; use
#'   [p01_bank_details()] for a per-item data frame.
#'
#' @details
#' Write \eqn{J} for the number of items, \eqn{K} for the number of attributes
#' and \eqn{\alpha_a} for row \eqn{a} of [cdcat_patterns()]. A bank is the pair
#' \eqn{(Q, p_1)} plus whatever follows from it. The central matrix is
#' \deqn{p_{ja} = P(X_j = 1 \mid \alpha_a), \qquad a = 1, \ldots, 2^K,}
#' the pattern-level item response function, which is exactly what GDINA
#' reports as `catprob.parm`. For the DINA model it takes the form
#' \deqn{p_{ja} = g_j^{1 - \eta_{ja}} (1 - s_j)^{\eta_{ja}}, \qquad
#'   \eta_{ja} = \prod_{k:\, q_{jk} = 1} \alpha_{ak},}
#' with guessing \eqn{g_j}, slip \eqn{s_j} and conjunctive ideal response
#' \eqn{\eta_{ja}}. This is why `p1` and `irp` are different objects: `p1` comes
#' from the parameters and is probabilistic, `irp` comes from `Q` alone and is
#' 0/1.
#'
#' \strong{Consistency with Q.} The response function of a between-item
#' multidimensional model may depend only on the attributes the item measures,
#' so patterns that share those attributes must share `p1`. GDINA defines
#' `catprob` per reduced pattern, hence every model it fits satisfies the check
#' by construction; the check exists for hand-built matrices, where letting an
#' item "see" an attribute outside its Q-row is the usual mistake. The
#' tolerance is `1e-8` on the within-group range of `p1`, and the error names
#' the item.
#'
#' \strong{The log cache.} Probabilities of exactly 0 or 1 are legal, but their
#' logarithm is not: \eqn{\log 0 = -\infty}, so the constructor clamps `p1` into
#' \eqn{[10^{-12}, 1 - 10^{-12}]} before taking logarithms. The four matrices
#' are the pieces of the KL divergence the selection indices use,
#' \deqn{KL_j(a) = h_j(\hat\alpha) - p_{j\hat\alpha} \log p_{ja}
#'   - (1 - p_{j\hat\alpha}) \log (1 - p_{ja}),}
#' \deqn{h_j(\hat\alpha) = p_{j\hat\alpha} \log p_{j\hat\alpha}
#'   + (1 - p_{j\hat\alpha}) \log (1 - p_{j\hat\alpha}),}
#' so a selection step over the whole bank is three sweeps over a `J x 2^K`
#' matrix and takes no logarithm at all.
#'
#' \strong{Boundaries and cost.} `J = 1` and `K = 1` are both legal: a one-item
#' bank stores a `1 x 2` `p1`, and a one-attribute bank has `2^K = 2` patterns.
#' Because `irp` is derived from `Q` rather than from `p1`, a bank built from a
#' DINO or G-DINA parameter set still carries the conjunctive ideal response
#' unless another one is supplied. Memory is about `4 J 2^K` doubles for the
#' cache plus `J 2^K` for `p1`, i.e. 0.45 MB at `J = 300`, `K = 5`. The
#' constructor consumes no random numbers, and two calls with identical
#' arguments return identical objects.
#'
#' The function raises an error when
#' \itemize{
#'   \item `Q` is not a matrix or data frame, is not numeric, contains `NA`,
#'     contains an entry other than 0 and 1, or has a zero row or a zero column;
#'   \item `p1` is not `J x 2^K`, contains `NA`, or has an entry outside
#'     `[0, 1]`;
#'   \item `p1` differs across patterns that share the attributes of an item,
#'     i.e. it disagrees with `Q`;
#'   \item `irp` is not `J x 2^K` or contains an entry other than 0 and 1;
#'   \item `params` is neither `"estimated"` nor `"known"`.
#' }
#'
#' @references
#' de la Torre, J. (2011). The generalized DINA model framework.
#' \emph{Psychometrika}, 76(2), 179--199. \doi{10.1007/s11336-011-9207-7}
#'
#' @seealso [p01_gen_bank()] and [p01_as_bank()] for the other two ways to
#'   obtain a bank; [p01_bank_details()] for a per-item summary;
#'   [p01_estimate()], [p01_index()] and [p01_run()] for the functions that
#'   consume it; [cdcat_patterns()] for the column order of `p1` and `irp`;
#'   [p01_stop_mdrm()] for a termination rule that reads `irp`.
#' @family p01 bank
#'
#' @examples
#' ## ---- 1) the smallest useful bank: 3 items, 2 attributes, 4 patterns
#' Q  <- rbind(c(1, 0), c(0, 1), c(1, 1))
#' p1 <- rbind(c(0.10, 0.90, 0.10, 0.90),   # item 1 measures A1
#'             c(0.10, 0.10, 0.90, 0.90),   # item 2 measures A2
#'             c(0.10, 0.30, 0.30, 0.90))   # item 3 measures A1 and A2
#' bank <- p01_bank(Q, p1, params = "known")
#' bank                                     # J, K, 2^K, p1 range, provenance
#' dim(bank$p1)                             # 3 x 4: items by 2^K patterns
#' bank$irp[3, ]                            # 0 0 0 1: only 11 masters both
#'
#' ## ---- 2) the cache is built once, so no selection step takes a log
#' all.equal(bank$cache$lg, log(bank$p1))   # TRUE: p1 has no 0 or 1 here
#' all(is.finite(bank$cache$lg))            # TRUE: p1 is clamped inside
#'
#' ## ---- 3) a generated bank, then the first item a selection index picks
#' Q2 <- p01_gen_Q(K = 3, J = 12, seed = 1)
#' g  <- cbind(g = rep(0.10, 12), s = rep(0.10, 12))
#' b2 <- p01_gen_bank(Q2, model = "DINA", gs.parm = g)
#' head(p01_bank_details(b2), 3)
#' post <- rep(1 / nrow(b2$ks), nrow(b2$ks))   # uniform: no answers yet
#' est  <- p01_estimate(post, b2$ks, method = "MAP")
#' which.max(p01_index(b2, "PWKL", post = post, est = est))   # 1: item 1
#'
#' \donttest{
#' ## ---- 4) what the validator refuses
#' bad <- p1
#' bad[1, 2] <- 0.5            # item 1 measures A1 only, so this disagrees
#' tryCatch(p01_bank(Q, bad), error = function(e) conditionMessage(e))
#' tryCatch(p01_bank(Q, matrix(0.5, 3, 3)),
#'          error = function(e) conditionMessage(e))
#' tryCatch(p01_bank(rbind(c(1, 0), c(1, 0)), matrix(0.5, 2, 4)),
#'          error = function(e) conditionMessage(e))
#'
#' ## an explicit ideal response is stored as given: p1 is untouched
#' b3 <- p01_bank(Q, p1, irp = 1L - bank$irp)
#' b3$irp[1, ]                 # 1 0 1 0: the disjunctive reading
#' }
#' @export
p01_bank <- function(Q, p1, irp = NULL, model = "DINA",
                     source = "user", params = c("estimated", "known")) {
  params <- match.arg(params)
  Q  <- .p01_check_Q(Q)
  J  <- nrow(Q)
  K  <- ncol(Q)
  ks <- cdcat_patterns(K)
  L  <- nrow(ks)

  p1  <- .p01_check_prob_matrix(p1,  J, L, "p1")
  .p01_check_p1_depends_on_Q(p1, Q, ks)

  irp <- irp %||% .p01_irp_conjunctive(Q, ks)
  irp <- .p01_check_prob_matrix(irp, J, L, "irp")
  if (any(irp != round(irp))) {
    .cdcat_abort("`irp` may only contain 0 and 1 (ideal response).")
  }

  ## Common part of the KL: clamp the probabilities into (0, 1) before taking
  ## logs, so that log(0) = -Inf never appears.
  eps <- 1e-12
  A   <- pmin(pmax(p1, eps), 1 - eps)
  cache <- list(
    A    = A,                                  # p1 clamped away from 0 and 1
    lg   = log(A),                             # log p1
    lg1  = log(1 - A),                         # log(1 - p1)
    h    = p1 * log(A) + (1 - p1) * log(1 - A) # binary entropy term
  )

  structure(
    list(Q = Q, K = K, J = J, ks = ks, p1 = p1, irp = irp,
         cache = cache, model = model, source = source,
         params = params),
    class = "p01_bank"
  )
}


# -----------------------------------------------------------------------------
# Adapters: turn other objects into a p01_bank
# -----------------------------------------------------------------------------

#' Build a dichotomous bank from another object
#'
#' Converts an object that already carries dichotomous item parameters into the
#' `p01_bank` this module consumes, so a model fitted outside the package can be
#' used without retyping numbers. The generic dispatches on the class of `x`: a
#' `p01_bank` is returned unchanged, a GDINA fit and a `cdcatR` item bank are
#' read and their parameters expanded onto the `2^K` patterns, while a bare
#' Q-matrix or an unknown class is refused with an explanatory message. For a
#' GDINA fit this is the supported way into the module; the result is an
#' ordinary bank and can go straight to [p01_index()] or [p01_run()]. The
#' conversion is deterministic, consumes no random numbers, and takes about
#' 30 ms at `J = 300`, `K = 5`.
#'
#' @param x Object to convert. A `p01_bank` (returned unchanged), a GDINA fit
#'   (the output of `GDINA::GDINA()`, class `"GDINA"`), or a `cdcatR` item bank
#'   (class `"gen.itembank"`). A matrix or data frame is treated as a Q-matrix
#'   and always refused, because it carries no item parameters; any other class
#'   reaches the default method, which names the class and points to
#'   [p01_bank()]. A GDINA fit of a sequential model is refused as well.
#' @param ... Passed on to the methods. None of the current methods uses it; it
#'   is present so that the generic can gain arguments without breaking calls.
#' @param model Model name to record in the new bank. A character scalar, or
#'   `NULL` (default) to copy the model name of the fit, joining several names
#'   with `"/"` when the fit mixes models across items. Recorded only: it is
#'   never checked against the probabilities, so relabeling a DINO fit as
#'   `"DINA"` is accepted silently. Read by the GDINA method only.
#' @param irp Optional ideal response matrix, `J x 2^K` with 0/1 entries, in the
#'   column order of [cdcat_patterns()]. `NULL` (default) lets [p01_bank()]
#'   build the conjunctive ideal response implied by `Q`. Accepted by the GDINA
#'   and `gen.itembank` methods only; a wrong shape or a value other than 0 and
#'   1 raises an error.
#'
#' @return A `p01_bank` (see [p01_bank()] for every field). The method that ran
#'   decides the provenance:
#'   \describe{
#'     \item{`p01_bank`}{`x` itself; no copy is made and `identical()` is
#'       `TRUE`.}
#'     \item{`GDINA`}{a new bank with `params = "estimated"`,
#'       `source = "GDINA"`, and `model` taken from the fit or from the
#'       argument.}
#'     \item{`gen.itembank`}{a new bank with `params = "known"` (a `cdcatR`
#'       bank holds true values), `source = "cdcatR"`, and `model` taken from
#'       the object's specifications.}
#'   }
#'   The `matrix`, `data.frame` and `default` methods never return: they always
#'   raise an error of class `cdcat_error`.
#'
#' @details
#' A bank needs two things: the Q-matrix and, for every item, the probability of
#' a correct answer under each of the `2^K` attribute patterns. A fitted object
#' stores the second in a compressed form. `stats::coef(fit, what = "catprob")`
#' gives one vector \eqn{c_j} per item, of length \eqn{2^{K_j}} with \eqn{K_j}
#' the number of attributes item \eqn{j} measures, and the method expands it to
#' \deqn{p_{ja} = c_{j}\left(\mathrm{key}\left(\alpha_a^{(K_j)}\right)\right),}
#' where \eqn{\alpha_a^{(K_j)}} keeps only the attributes in row \eqn{j} of `Q`
#' and `key` is the matching row of `GDINA::attributepattern(K_j)`. The
#' expansion is exact rather than an approximation, because GDINA defines
#' `catprob` per reduced pattern; consequently the consistency check inside
#' [p01_bank()] always passes for these methods and cannot detect a mismatch
#' between a fit and the Q-matrix, so check that separately.
#'
#' For a GDINA fit the Q-matrix is read from `x$options$Q`, falling back to
#' `GDINA::extract(x, what = "Q")`; for a `cdcatR` bank it is read from `x$simQ`
#' or `x$specifications$Q`, and the probabilities from `x$simcatprob.parm`. A
#' fit of a sequential model (`x$options$sequential` is `TRUE`) is refused,
#' because a dichotomously scored bank cannot carry the \eqn{S_j} category
#' probabilities of an item; refit with a dichotomous model, or use the
#' polytomous parametric module.
#'
#' The refusals are deliberate. A Q-matrix has structure but no parameters, so
#' the `matrix` and `data.frame` methods stop with a message that points to
#' [p01_bank()] and to `GDINA::GDINA()`; silently filling `p1` with 0.5 would
#' produce a bank that runs but means nothing. The default method names the
#' class it received. Cost is one pass over the \eqn{J} `catprob` vectors plus
#' \eqn{J 2^K} writes, i.e. about 30 ms for `J = 300`, `K = 5`.
#'
#' @references
#' de la Torre, J. (2011). The generalized DINA model framework.
#' \emph{Psychometrika}, 76(2), 179--199. \doi{10.1007/s11336-011-9207-7}
#'
#' @seealso [p01_bank()] for the constructor and its consistency checks;
#'   [p01_gen_bank()] to build a bank from parameters rather than from a fit;
#'   [p01_bank_details()] to inspect the result; [p01_index()] and
#'   [p01_run()] for the next step; `GDINA::GDINA()` for the object the GDINA
#'   method reads.
#' @family p01 bank
#'
#' @examples
#' ## ---- 1) a bank that already is a bank is returned unchanged
#' Q    <- p01_gen_Q(K = 3, J = 8, seed = 1)
#' bank <- p01_gen_bank(Q, model = "DINA", gs.parm = c(0.15, 0.15))
#' identical(p01_as_bank(bank), bank)    # TRUE, no copy is made
#' p01_as_bank(bank)$params              # "known", from p01_gen_bank()
#'
#' ## ---- 2) a fitted model: estimated parameters on the 2^K patterns
#' d     <- p01_gen_data(Q, N = 300, model = "DINA", gs.parm = c(0.15, 0.15),
#'                       seed = 2)
#' fit   <- GDINA::GDINA(d$dat, Q = Q, model = "DINA", verbose = 0)
#' est   <- p01_as_bank(fit)
#' est$params                  # "estimated"
#' est$source                  # "GDINA"
#' est$model                   # "DINA", copied from the fit
#' dim(est$p1)                 # 8 x 8: J items by 2^K patterns
#' range(round(est$p1, 2))     # about 0.11 to 0.91 with this seed
#' head(p01_bank_details(est), 3)
#'
#' ## the converted bank is a full citizen of the module
#' post <- rep(1 / nrow(est$ks), nrow(est$ks))   # uniform prior
#' m0   <- p01_estimate(post, est$ks, method = "MAP")
#' round(p01_index(est, "PWKL", post = post, est = m0), 3)
#'
#' ## ---- 3) a Q-matrix alone is refused, not filled with a guess
#' tryCatch(p01_as_bank(Q), error = function(e) conditionMessage(e))
#' tryCatch(p01_as_bank(1:3), error = function(e) conditionMessage(e))
#' @export
p01_as_bank <- function(x, ...) UseMethod("p01_as_bank")

#' @rdname p01_as_bank
#' @export
p01_as_bank.p01_bank <- function(x, ...) x

#' @rdname p01_as_bank
#' @export
p01_as_bank.GDINA <- function(x, model = NULL, irp = NULL, ...) {
  if (isTRUE(x$options$sequential)) {
    .cdcat_abort("This is a sequential (polytomous) fit. `p01_bank` only handles 0/1 scoring.")
  }
  Q <- x$options$Q
  if (is.null(Q)) Q <- GDINA::extract(x, what = "Q")
  Q <- .p01_check_Q(Q)
  catprob <- stats::coef(x, what = "catprob")
  p1 <- .p01_p1_from_catprob(Q, catprob)
  p01_bank(Q, p1, irp = irp,
           model = model %||% paste(unique(x$model), collapse = "/"),
           source = "GDINA", params = "estimated")
}

#' @rdname p01_as_bank
#' @export
p01_as_bank.gen.itembank <- function(x, irp = NULL, ...) {
  Q <- x$simQ
  if (is.null(Q)) Q <- x$specifications$Q
  if (is.null(Q)) {
    .cdcat_abort("This `gen.itembank` object has no Q matrix.")
  }
  Q <- .p01_check_Q(Q)
  p1 <- .p01_p1_from_catprob(Q, x$simcatprob.parm)
  p01_bank(Q, p1, irp = irp,
           model = paste(unique(x$specifications$model), collapse = "/"),
           source = "cdcatR", params = "known")
}

#' @rdname p01_as_bank
#' @export
p01_as_bank.matrix <- function(x, ...) {
  .cdcat_abort("A Q matrix alone carries no item parameters. Supply `p1`,",
               " or fit the bank with GDINA::GDINA() first.")
}

#' @rdname p01_as_bank
#' @export
p01_as_bank.data.frame <- function(x, ...) {
  p01_as_bank.matrix(as.matrix(x), ...)
}

#' @rdname p01_as_bank
#' @export
p01_as_bank.default <- function(x, ...) {
  .cdcat_abort("Cannot convert ", paste(class(x), collapse = "/"),
               " to a 0/1 item bank. Pass `Q` and `p1` directly to `p01_bank()`.")
}


# -----------------------------------------------------------------------------
# Inspect a bank
# -----------------------------------------------------------------------------

#' Per-item summary of a dichotomous bank
#'
#' Collapses a bank to one row per item so that it can be read at a glance: how
#' many attributes each item measures, which ones, how far apart the success
#' probabilities of masters and non-masters lie, and whether the ideal response
#' agrees with that split. It is the data-frame counterpart of `print()`: that
#' method describes the bank as a whole, this one describes each item. Useful
#' for checking a hand-built bank before a CAT run and for reporting the
#' structure of a bank in a paper. Only `Q`, `ks`, `p1`, `irp` and `J` are read,
#' so the function is deterministic and consumes no random numbers.
#'
#' @param bank A `p01_bank`, typically from [p01_bank()], [p01_gen_bank()] or
#'   [p01_as_bank()]. It must carry `Q`, `ks`, `p1`, `irp` and `J`; every bank
#'   built by those functions does. Any other class, including a list that
#'   merely looks like a bank, raises an error naming the expected class.
#'
#' @return A data frame with one row per item, in item order, and the columns
#'   \describe{
#'     \item{`item`}{integer item id, `1..J`.}
#'     \item{`n_attributes`}{integer, the number of attributes item `j`
#'       measures, `rowSums(bank$Q)[j]`, between 1 and `K`.}
#'     \item{`q`}{character, the Q-row concatenated without separators, for
#'       example `"101"`. Read it left to right as `A1`, `A2`, ...; use
#'       `bank$Q` itself when the attribute names matter.}
#'     \item{`p_master`}{numeric in `[0, 1]`, the mean of `p1[j, ]` over the
#'       patterns that master every attribute item `j` measures.}
#'     \item{`p_no_master`}{numeric in `[0, 1]`, the same mean over the
#'       remaining patterns.}
#'     \item{`irp_master`}{numeric in `[0, 1]`, the mean of `irp[j, ]` over the
#'       mastered patterns, i.e. the share of them whose ideal response is 1.
#'       Exactly 1 for the default conjunctive `irp`.}
#'     \item{`irp_no_master`}{numeric in `[0, 1]`, the same share over the
#'       non-mastered patterns; exactly 0 for the default `irp`.}
#'   }
#'   Row names are `1..J` and `stringsAsFactors` is `FALSE`.
#'
#' @details
#' For item \eqn{j} let \eqn{K_j} be the set of attributes in its Q-row and
#' \eqn{M_j} the mastered patterns,
#' \deqn{M_j = \{\alpha_a : \alpha_{ak} = 1 \ \mathrm{for\ all}\ k \in K_j\},}
#' so that with \eqn{p_{ja} = P(X_j = 1 \mid \alpha_a)} the two probability
#' columns are
#' \deqn{\bar{p}^{(M)}_j = \frac{1}{|M_j|} \sum_{a \in M_j} p_{ja}, \qquad
#'   \bar{p}^{(-M)}_j = \frac{1}{2^K - |M_j|} \sum_{a \notin M_j} p_{ja}.}
#' The all-ones pattern always masters every item, so \eqn{M_j} is never empty
#' and \eqn{|M_j| = 2^{K - |K_j|}}; the complement is never empty either,
#' because every item measures at least one attribute. Hence no mean is taken
#' over an empty set, and neither column can be `NaN`.
#'
#' Three readings are useful:
#' \itemize{
#'   \item `p_master - p_no_master` is the item's separation between masters
#'     and non-masters, and should be positive and large for a useful item. It
#'     need not be: [p01_bank()] checks consistency with `Q` but not
#'     monotonicity, so a negative gap is legal and flags a suspect `p1` table
#'     (swapped columns, wrong pattern order, or a mislabeled model);
#'   \item `irp_master = 1` together with `irp_no_master = 0` confirms that
#'     `irp` is the conjunctive ideal response of `Q`. Any other pair means an
#'     `irp` was supplied that is not conjunctive -- disjunctive, or fitted --
#'     which is legal and changes which patterns the distance-based termination
#'     rules treat as close;
#'   \item `n_attributes` and `q` describe the design: single-attribute items
#'     are the weakest for attribute-level diagnosis, and a bank made only of
#'     them gives `2^K` very similar rows.
#' }
#' Cost is O(J 2^K) with one data frame row per item, about 0.5 s for `J = 300`,
#' `K = 5`. The only error is a `bank` that is not a `p01_bank`.
#'
#' @seealso [p01_bank()] for the constructor and the meaning of the components;
#'   [p01_gen_bank()] and [p01_as_bank()] for the other two ways to obtain a
#'   bank; [p01_index()] for the selection indices computed from these
#'   probabilities; [p01_run()] for the CAT loop that consumes the bank.
#' @family p01 bank
#'
#' @examples
#' ## ---- 1) three items, two attributes: one row per item
#' Q  <- rbind(c(1, 0), c(0, 1), c(1, 1))
#' p1 <- rbind(c(0.10, 0.90, 0.10, 0.90),
#'             c(0.10, 0.10, 0.90, 0.90),
#'             c(0.10, 0.30, 0.30, 0.90))
#' det <- p01_bank_details(p01_bank(Q, p1, params = "known"))
#' det
#' ## item 3 measures both attributes, so only pattern 11 counts as mastery
#' round(det$p_master[3] - det$p_no_master[3], 3)   # 0.667
#'
#' ## ---- 2) a generated bank: separation is positive for every item
#' Q2 <- p01_gen_Q(K = 3, J = 12, seed = 1)
#' b2 <- p01_gen_bank(Q2, model = "DINA", gs.parm = c(0.15, 0.10))
#' d2 <- p01_bank_details(b2)
#' head(d2, 3)
#' all(d2$p_master > d2$p_no_master)     # TRUE
#' table(d2$n_attributes)                # 3, 4 and 5 items by design
#'
#' \donttest{
#' ## ---- 3) a disjunctive ideal response shows in the last two columns
#' d3 <- p01_bank_details(p01_bank(Q2, b2$p1, irp = 1L - b2$irp))
#' c(master = mean(d3$irp_master), no_master = mean(d3$irp_no_master))
#' ## 0 and 1: the mirror image of the conjunctive case
#'
#' ## anything that is not a bank is refused
#' tryCatch(p01_bank_details(list(Q = Q2)),
#'          error = function(e) conditionMessage(e))
#' }
#' @export
p01_bank_details <- function(bank) {
  if (!inherits(bank, "p01_bank")) .cdcat_abort("`bank` must be a p01_bank.")
  ks <- bank$ks
  do.call(rbind, lapply(seq_len(bank$J), function(j) {
    kj <- which(bank$Q[j, ] == 1L)
    master <- rowSums(ks[, kj, drop = FALSE]) == length(kj)
    data.frame(
      item          = j,
      n_attributes  = length(kj),
      q             = paste(bank$Q[j, ], collapse = ""),
      p_master      = mean(bank$p1[j, master]),
      p_no_master   = mean(bank$p1[j, !master]),
      irp_master    = mean(bank$irp[j, master]),
      irp_no_master = mean(bank$irp[j, !master]),
      stringsAsFactors = FALSE
    )
  }))
}

#' Print a dichotomous item bank
#'
#' Shows a one-screen summary of a `p01_bank`: how many items and attributes it
#' has, how many attribute patterns, the range of its success probabilities,
#' whether it carries ideal responses, and the recorded model, source and
#' parameter status. This is a display method rather than a summary: it returns
#' `x` invisibly, and [p01_bank_details()] is the function that returns a data
#' frame. Nothing is validated here, so a hand-assembled list with class
#' `p01_bank` is printed with empty fields instead of being refused.
#'
#' @param x A `p01_bank`, normally from [p01_bank()], [p01_gen_bank()] or
#'   [p01_as_bank()].
#' @param ... Ignored. Present for S3 consistency, so that a call such as
#'   `print(bank, digits = 2)` is accepted instead of failing on an unused
#'   argument.
#'
#' @return `x`, invisibly; the visible effect is the printed text. The value is
#'   the same object, not a copy, so it can be piped into another function.
#'
#' @details
#' The output has one line per quantity:
#' \itemize{
#'   \item `Items`, `Attributes`, `Patterns`: the number of items `J`, the
#'     number of attributes `K` and the number of patterns \eqn{2^K}.
#'   \item `p1 range`: the smallest and the largest entry of `p1`, rounded to
#'     three decimals and joined by `" - "`. A range that does not straddle 0.5
#'     usually means the item parameters are extreme or the pattern order is
#'     wrong.
#'   \item `Ideal resp.`: `"yes"` when `irp` is present. Every bank built by
#'     [p01_bank()] has one, because the constructor fills in the conjunctive
#'     ideal response, so `"none"` can only appear on a hand-assembled list
#'     that carries the class without the field.
#'   \item `Model`, `Source`, `Parameters`: the three provenance fields, printed
#'     verbatim and never interpreted.
#' }
#' Cost is O(J 2^K) for the range, i.e. microseconds at any realistic bank size.
#'
#' @seealso [p01_bank()] for the constructor; [p01_bank_details()] for a
#'   per-item data frame; [p01_gen_bank()] and [p01_as_bank()] for the other
#'   ways to obtain a bank.
#' @family p01 bank
#'
#' @examples
#' Q  <- rbind(c(1, 0), c(0, 1), c(1, 1))
#' p1 <- rbind(c(0.10, 0.90, 0.10, 0.90),
#'             c(0.10, 0.10, 0.90, 0.90),
#'             c(0.10, 0.30, 0.30, 0.90))
#' print(p01_bank(Q, p1, model = "DINA", source = "hand-built"))
#' ## header plus seven lines: 3 items, 2 attributes, 4 patterns,
#' ## p1 in 0.1 - 0.9, ideal responses yes, model, source, parameters
#'
#' out <- print(p01_bank(Q, p1))
#' identical(out, p01_bank(Q, p1))   # TRUE: returned invisibly, not NULL
#' @export
print.p01_bank <- function(x, ...) {
  cat("<p01_bank>\n")
  cat("  Items       :", x$J, "\n")
  cat("  Attributes  :", x$K, "\n")
  cat("  Patterns    :", nrow(x$ks), "\n")
  cat("  p1 range    :", paste(round(range(x$p1), 3), collapse = " - "), "\n")
  cat("  Ideal resp. :", if (is.null(x$irp)) "none" else "yes", "\n")
  cat("  Model       :", x$model, "\n")
  cat("  Source      :", x$source, "\n")
  cat("  Parameters  :", x$params, "\n")
  invisible(x)
}
