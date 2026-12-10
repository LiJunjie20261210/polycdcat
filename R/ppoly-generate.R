# =============================================================================
#                        Qc, item parameters and data generation
# -----------------------------------------------------------------------------
# Three things:
#   1. ppoly_gen_Qc()            build Qc (restricted / unrestricted)
#   2. ppoly_gen_data()          generate responses from **external parameters**
#
#
#   gs.parm       matrix of `sum(m_j) x 2` (g, s), or a vector of length 2 (same value for all steps)
#   delta.parm    list of length `sum(m_j)`, 2^Kj values per step (2 for DINA)
#
# This package **does not invent parameters for the user**. To simulate "high/low quality items", call ppoly_make_parms() first.
#
# =============================================================================


#' Generate a category-level Qc matrix for polytomous items
#'
#' Builds the `Qc` matrix that [ppoly_gen_data()], [ppoly_bank_from_parms()] and
#' [ppoly_bank()] consume: one row per (item, step) pair and one 0/1 column per
#' attribute. Works in the parametric polytomous framework of Gao et al. (2019)
#' and needs no data, no calibration and no item parameters, so it is the
#' natural first step of a simulation study. `mode` selects between the
#' restricted design, in which the attributes of an item are partitioned across
#' its steps, and the unrestricted design, in which every step of an item
#' measures the same attribute set. Randomness is fully seeded: identical
#' arguments and an identical `seed` give an identical matrix.
#'
#' @param J Number of items. A single positive integer; `J = 1` is allowed
#'   (provided `K >= 2` for the default 3-category item) and returns a two-row
#'   `Qc`. The result has
#'   `sum(m_j)` rows, where `m_j = n_categories[j] - 1` is the number of steps
#'   of item `j`, i.e. its number of categories minus one.
#' @param K Number of attributes. A single positive integer; it fixes the
#'   number of 0/1 attribute columns, named `A1..AK`. Because an item is built
#'   by partitioning at most `K` attributes, `K` also caps the number of steps
#'   of every item in both modes: with `K = 2` a 4-category item (3 steps)
#'   cannot be built, and the call is refused with an error that names the
#'   first offending item.
#' @param mode Step-attribute design, matched with [match.arg()] and therefore
#'   allowed to be abbreviated. `"restricted"` (default) partitions the
#'   attribute set of each item across its steps, so the steps of one item are
#'   disjoint and none of them is empty. `"unrestricted"` builds that partition
#'   and then replaces every step of the item by the union, so all steps of an
#'   item measure the same attributes.
#' @param p_attr Drawing probability of the attribute allocation. A single
#'   numeric strictly inside `(0, 1)`; the endpoints are rejected because they
#'   make the design degenerate (no attribute ever drawn, or `K` attributes for
#'   every item). An attribute is measured by some step of an item with
#'   probability `1 - (1 - p_attr)^m_j`, so larger values give denser items.
#'   It changes how many attributes an item measures, never how many steps it
#'   has.
#' @param max_attempts Rejection-sampling cap per item. A single positive
#'   integer, default `5`. The attribute count of an item is redrawn until it
#'   reaches the item's number of steps; when all attempts fail, the item falls
#'   back to exactly one attribute per step. The fallback is silent -- unlike
#'   the polytomous nonparametric module, no fallback counter is attached to
#'   the result -- so a sparse design is easiest to spot through
#'   `rowSums(Qc[, -(1:2)])`.
#' @param n_categories Number of response categories of each item, or `NULL`
#'   (default) for three categories everywhere. The number of steps is one
#'   less, so 2 categories means a dichotomous item (one step) and 4 categories
#'   means three steps. Three forms are accepted and cannot be mixed:
#'   \enumerate{
#'     \item an unnamed numeric vector of length 1 (recycled) or `J`, e.g.
#'       `c(2, 3, 3, 4)`;
#'     \item item ranges, where the name is `"lo:hi"` and the value is the
#'       category count, e.g. `c("1:50" = 2, "51:100" = 3)`; the ranges must
#'       cover `1..J` exactly and must not overlap;
#'     \item item counts, where the name is the category count and the value is
#'       the number of items, e.g. `c("2" = 10, "3" = 20)`; the values must sum
#'       to `J`.
#'   }
#'   Values are coerced with [as.integer()] and must be at least 2; each
#'   violation raises an error naming the offending item, range or count.
#' @param seed Random seed, default `NULL`. `NULL` leaves the global RNG state
#'   untouched, so repeated calls differ; a single integer is passed to
#'   [set.seed()] before any draw, which makes the call reproducible.
#'
#' @return An integer matrix with `sum(m_j)` rows and `K + 2` columns:
#'   \describe{
#'     \item{`item`}{first column: item id, `1..J`, non-decreasing down the
#'       rows.}
#'     \item{`step`}{second column: step id inside the item, `1..m_j`; the item
#'       therefore has `m_j + 1` categories.}
#'     \item{`A1` ... `AK`}{0/1 indicators; 1 means the step measures that
#'       attribute. These are the columns every downstream function reads as
#'       the Q-matrix.}
#'   }
#'   Column names are exactly `"item"`, `"step"`, `"A1"`, ..., `"AK"`; rows
#'   are sorted by (item, step); every row has at least one 1, and under
#'   `"restricted"` every attribute column of one item has at most one 1.
#'   Apart from `dim` and `dimnames` the matrix carries no attributes.
#'
#' @details
#' Write `m_j` for the number of steps of item `j` and
#' \deqn{p_{item} = 1 - (1 - p_{attr})^{m_j}}
#' for the probability that a given attribute is drawn by at least one of the
#' item's steps. The construction is
#' \deqn{n_j \sim Binomial(K, p_{item}), \quad n_j \ge m_j,}
#' redrawn at most `max_attempts` times; the item then receives `n_j` distinct
#' attributes, chosen uniformly without replacement, and that set is split
#' uniformly at random into `m_j` non-empty, disjoint steps. Every attribute is
#' therefore measured with probability at least `p_item`, no step is empty,
#' and two steps of one item never share an attribute: the restricted design.
#'
#' The unrestricted mode keeps that partition and then overwrites all steps of
#' the item with the union of the drawn attributes, so the `m_j` rows of an item
#' become identical. It is the control condition in which every step of an item
#' carries the same attribute information. Because the partition is always
#' built first, the bound `m_j <= K` holds in this mode too, even though the
#' union alone would not require it; the error message still speaks of
#' restricted designs for that reason.
#'
#' \strong{What is random and what is not.} Only the attribute allocation is
#' random. The row order, the item and step ids, the column names and the
#' number of rows are fixed by `J`, `K` and `n_categories`; two designs with the
#' same arguments differ only in which attributes land in which step. The
#' function has no side effects besides the RNG, and a non-`NULL` `seed`
#' replaces the global RNG state through [set.seed()].
#'
#' \strong{Cost.} Storage is `sum(m_j) * (K + 2)` integers: about 600 rows for
#' `J = 300` mixed two- to four-category items. Drawing is dominated by the
#' per-item rejection loop, well under 0.1 s for `J = 300, K = 5`.
#'
#' The function validates its input and raises an error when
#' \itemize{
#'   \item `J`, `K` or `max_attempts` is not a positive integer;
#'   \item `p_attr` is not a scalar strictly inside `(0, 1)`;
#'   \item an item needs more steps than there are attributes (`m_j > K`);
#'   \item `n_categories` is not a length-1 or length-`J` vector, mixes item
#'     ranges with item counts, has an unparsable, overlapping, out-of-bounds
#'     or incomplete range, contains a category count below 2, or its item
#'     counts do not sum to `J`.
#' }
#'
#' @references
#' Gao, X., Wang, D., Cai, Y., & Tu, D. (2019). Cognitive diagnostic computerized adaptive
#' testing for polytomously scored items. \emph{Journal of Classification}.
#' \doi{10.1007/s00357-019-09357-x}
#'
#' Ma, W., & de la Torre, J. (2016). A sequential cognitive diagnosis model for
#' polytomous responses. \emph{British Journal of Mathematical and Statistical
#' Psychology}, 69, 253--275. \doi{10.1111/bmsp.12070}
#'
#' @seealso [ppoly_gen_data()] to simulate responses from the result;
#'   [ppoly_bank_from_parms()] to turn a Qc and item parameters into a bank;
#'   [cdcat_patterns()] for the attribute pattern row order used downstream;
#'   [ppoly_bank_details()] for a per-item summary of a bank built on this Qc.
#' @family ppoly generate
#'
#' @examples
#' ## ---- 1) the smallest design: 3 items, 2 attributes, 3 categories each
#' Qc <- ppoly_gen_Qc(J = 3, K = 2, seed = 1)
#' Qc                          # 6 x 4: item, step, A1, A2
#' dim(Qc)                     # 6 4
#' colnames(Qc)                # "item" "step" "A1" "A2"
#' table(Qc[, 1])              # 2 steps per item, i.e. 3 categories
#' rowSums(Qc[, -(1:2)])       # every step measures at least one attribute
#'
#' ## under "restricted" the two steps of an item never share an attribute
#' Qc[Qc[, 1] == 1, -(1:2)]
#'
#' ## ---- 2) mixed category counts, said in three equivalent ways
#' A <- ppoly_gen_Qc(J = 6, K = 3, seed = 2,
#'                   n_categories = c("2" = 2, "3" = 4))
#' table(A[, 1])               # 1 1 2 2 2 2 steps, i.e. 2 2 3 3 3 3
#' B <- ppoly_gen_Qc(J = 6, K = 3, seed = 2,
#'                   n_categories = c(2, 2, 3, 3, 3, 3))
#' C <- ppoly_gen_Qc(J = 6, K = 3, seed = 2,
#'                   n_categories = c("1:2" = 2, "3:6" = 3))
#' identical(A, B)             # TRUE: same design, same seed
#' identical(A, C)             # TRUE
#'
#' ## "unrestricted": every step of an item measures the same attribute set
#' U <- ppoly_gen_Qc(J = 2, K = 3, mode = "unrestricted", seed = 3)
#' U
#'
#' ## ---- 3) edge cases: what the design cannot host is refused
#' tryCatch(ppoly_gen_Qc(J = 3, K = 2, n_categories = c("1" = 3)),
#'          error = function(e) conditionMessage(e))
#' tryCatch(ppoly_gen_Qc(J = 1, K = 2, n_categories = 4),
#'          error = function(e) conditionMessage(e))
#' tryCatch(ppoly_gen_Qc(J = 10, K = 4, n_categories = c("1:6" = 2)),
#'          error = function(e) conditionMessage(e))
#'
#' \donttest{
#' ## ---- 4) a realistic bank: 300 items, 5 attributes, mixed sizes
#' big <- ppoly_gen_Qc(J = 300, K = 5, p_attr = 0.4, seed = 4,
#'                     n_categories = c("1:100" = 2, "101:200" = 3,
#'                                      "201:300" = 4))
#' dim(big)                    # 600 x 7: 100 items of 1, 2 and 3 steps
#' mean(rowSums(big[, -(1:2)]))   # 1.56 attributes per step on average
#' }
#' @export
ppoly_gen_Qc <- function(J, K, mode = c("restricted", "unrestricted"),
                         p_attr = 0.2, max_attempts = 5L,
                         n_categories = NULL, seed = NULL) {
  mode <- match.arg(mode)
  J <- .ppoly_check_count(J, "J")
  K <- .ppoly_check_count(K, "K")
  if (!is.numeric(p_attr) || length(p_attr) != 1L || p_attr <= 0 || p_attr >= 1) {
    .cdcat_abort("`p_attr` must be in (0, 1).")
  }
  max_attempts <- .ppoly_check_count(max_attempts, "max_attempts")
  if (!is.null(seed)) set.seed(seed)

  ## Number of categories per item
  ncat <- .ppoly_expand_ncat(J, n_categories)
  steps <- ncat - 1L
## restricted: every step has at least 1 attribute and steps do not overlap, so the number of steps cannot exceed the number of attributes
if (any(steps > K)) {
  bad <- which(steps > K)[1]
  .cdcat_abort("Item ", bad, " needs ", steps[bad], " steps but only ", K,
               " attributes exist; restricted designs require disjoint and ",
               "non-empty steps, so the number of steps cannot exceed the ",
               "number of attributes.")
}

    out <- NULL
    for (j in seq_len(J)) {
      q <- .ppoly_draw_qc(steps[j], K, p_attr, max_attempts)   # m_j x K
      out <- rbind(out, cbind(j, seq_len(steps[j]), q))
    }

    if (identical(mode, "unrestricted")) {
      ## Union across steps: all steps measure the same attribute set
      for (j in seq_len(J)) {
        rows <- which(out[, 1L] == j)
        union_attrs <- as.integer(colSums(out[rows, -(1:2), drop = FALSE]) > 0)
        out[rows, -(1:2)] <- matrix(rep(union_attrs, length(rows)),
                                    nrow = length(rows), byrow = TRUE)
      }
    }

    colnames(out) <- c("item", "step", paste0("A", seq_len(K)))
    storage.mode(out) <- "integer"
    out
  }


#' Simulate polytomous responses from a sequential model
#'
#' Draws one attribute profile per simulee and then one polytomous response per
#' item under the sequential model, in which an item is scored `0..m_j` by the
#' number of consecutive steps the person completes. Works in the parametric
#' polytomous framework of Gao et al. (2019); generation is delegated to
#' [GDINA::simGDINA()] with `sequential = TRUE`, so no parameter is estimated
#' here and item parameters must be supplied from outside. Exactly one of
#' `gs.parm`, `delta.parm` and `catprob.parm` may be given, and all three are
#' indexed by step (one entry per row of `Qc`), never by item -- the most common
#' mistake with this function. The returned `irp` uses the same sequential
#' ideal scores as [ppoly_bank()], so simulated data and a bank built from the
#' same `Qc` line up item by item.
#'
#' @param Qc Category-level Q-matrix, as built by [ppoly_gen_Qc()]: a numeric
#'   matrix with one row per (item, step) pair and `K + 2` columns (item id,
#'   step id, then one 0/1 column per attribute). Rows may come in any order
#'   and are sorted by (item, step) internally. Item ids must be exactly
#'   `1..J`, step ids exactly `1..m_j`, every row needs at least one 1, and
#'   `NA` is rejected. At least two items are required, because GDINA's
#'   simulator drops a dimension for a single-item `Q`.
#' @param N Number of simulees. A single positive integer, default `500`.
#'   `N = 1` is allowed: two examinees are generated internally and row 1 is
#'   kept, because GDINA drops a dimension when it samples attributes for a
#'   single one; `dat` and `attribute` then have one row each.
#' @param model CDM name passed to GDINA, default `"GDINA"`; `"DINA"`,
#'   `"DINO"`, `"ACDM"`, `"LLM"` and `"RRUM"` are accepted as well. The value
#'   is matched to the rows of `Qc`, i.e. one name per step; a shorter vector
#'   is recycled across steps by GDINA, so a length-`J` vector does not mean
#'   one model per item. The name is not
#'   checked here; an unknown model surfaces as a GDINA error.
#' @param gs.parm Guessing and slipping parameters, the form used by `"DINA"`
#'   and `"DINO"`. A `sum(m_j) x 2` numeric matrix or data frame whose columns
#'   are `g` and `s`, or a length-2 numeric vector `c(g, s)` recycled to every
#'   step. One row per (item, step), never one row per item; entries must lie
#'   in `[0, 1]`. Exactly one of `gs.parm`, `delta.parm` and `catprob.parm`
#'   may be given. With this form `gs.args` is forwarded to GDINA.
#' @param delta.parm Delta parameters, the low-level form. A list of length
#'   `sum(m_j)`; element `s` is the numeric vector of delta parameters of step
#'   `s`, of length `2^K_s` (`2` per step under `"DINA"`). Elements are coerced
#'   to numeric and passed through, so GDINA is the one that checks whether the
#'   implied probabilities stay inside `[0, 1]`; an out-of-range vector is
#'   reported as a boundary error, not as a bad `delta.parm`.
#' @param catprob.parm Completion probabilities, the most transparent form. A
#'   list of length `sum(m_j)`; element `s` holds `2^K_s` probabilities, one
#'   per pattern of the attributes that step `s` measures, in the row order of
#'   [cdcat_patterns()] applied to those attributes. Values must be in `[0, 1]`
#'   with no `NA`, and each element must have exactly `2^K_s` entries;
#'   otherwise an error names the step and the length it expected. This is the
#'   form produced by [ppoly_make_parms()].
#' @param gs.args List of options forwarded to GDINA and used only with
#'   `gs.parm`. Default `list(type = "random", mono.constraint = TRUE)`:
#'   `type = "random"` draws the middle parameters of `"GDINA"`, `"ACDM"`,
#'   `"LLM"` and `"RRUM"` at random, so the `g` and `s` you supply pin the two
#'   extreme patterns only; `type = "equal"` gives every attribute of a step
#'   the same weight. `mono.constraint` enforces monotonicity for `"GDINA"`.
#'   Ignored when `delta.parm` or `catprob.parm` is given.
#' @param att.dist Attribute distribution, one of `"uniform"` (default),
#'   `"higher.order"`, `"mvnorm"` or `"categorical"`. `"uniform"` draws every
#'   pattern with probability `1 / 2^K`; the other three read
#'   `higher.order.parm`, `mvnorm.parm` and `att.prior` respectively, where
#'   `att.prior` -- a vector of `2^K` pattern probabilities in
#'   [cdcat_patterns()] order -- is passed through `...`. The value is not
#'   validated here: an unknown name fails inside GDINA with an error that
#'   does not mention `att.dist`. Ignored when `attribute` is supplied.
#' @param higher.order.parm Parameters of the higher-order model, used when
#'   `att.dist = "higher.order"`. A list with `theta`, a numeric vector of
#'   length `N` holding one higher-order ability per simulee, and `lambda`, a
#'   `K x 2` matrix whose first column holds the slopes and whose second column
#'   the intercepts. The default `list(theta = NULL, lambda = NULL)` is only a
#'   placeholder, and GDINA refuses it. With `N = 1` two examinees are
#'   simulated internally, so `theta` then needs two entries rather than one.
#' @param mvnorm.parm Parameters of the multivariate normal attribute
#'   distribution, used when `att.dist = "mvnorm"`. A list with `mean` (length
#'   `K`), `sigma` (a `K x K` covariance matrix) and `cutoffs` (length `K`);
#'   attribute `k` is 1 when its normal variate exceeds `cutoffs[k]`. The
#'   default `list(mean = NULL, sigma = NULL, cutoffs = NULL)` is only a
#'   placeholder, and GDINA refuses it.
#' @param attribute True attribute patterns supplied directly, an `N x K` 0/1
#'   matrix. When given, `att.dist` and its parameters are ignored and the
#'   returned `attribute` is this matrix, with column names `A1..AK`; the
#'   responses are still drawn from the item parameters. Handy for a fixed
#'   evaluation grid or for reproducing a published design. A matrix with the
#'   wrong number of rows fails inside GDINA with a recycling error.
#' @param ... Further arguments passed unchanged to [GDINA::simGDINA()], for
#'   example `att.prior` or `item.names`. Do not repeat an argument this
#'   function already sets (`N`, `Q`, `model`, `sequential`, `att.dist`,
#'   `higher.order.parm`, `mvnorm.parm`, `attribute`): passing one of them
#'   twice raises `formal argument "N" matched by multiple actual arguments`.
#' @param seed Random seed, default `NULL`. `NULL` leaves the current RNG state
#'   untouched; a single integer is passed to [set.seed()] before the GDINA
#'   call, which reproduces the attribute draw and the responses together.
#'   Random numbers that feed `theta` or `att.prior` must be drawn by the
#'   caller, before the call.
#'
#' @return A list with five elements:
#'   \describe{
#'     \item{`dat`}{`N x J` integer matrix of responses without column names;
#'       row `i` is examinee `i`, column `j` is item `j`, entries run from 0 to
#'       `m_j`.}
#'     \item{`attribute`}{`N x K` numeric 0/1 matrix with column names
#'       `A1..AK`; row `i` is the true pattern of examinee `i`.}
#'     \item{`irp`}{`J x 2^K` integer matrix of sequential ideal scores; row
#'       `j`, column `a` gives the score of pattern `a` on item `j`, and the
#'       matrix equals the `irp` of a bank built from the same `Qc`.}
#'     \item{`p_step`}{`sum(m_j) x 2^K` numeric matrix; row `s` is step `s` in
#'       the row order of `Qc` and column `a` is `P(Y_s = 1 | alpha_a)`, the
#'       completion probability actually used. `NULL` only when the GDINA
#'       object carries no per-step list of the expected length, which cannot
#'       happen with the three documented parameter forms.}
#'     \item{`fit`}{the raw `simGDINA` object, with elements `dat`, `Q`,
#'       `attribute`, `att.group`, `catprob.parm`, `delta.parm`,
#'       `LCprob.parm`, `higher.order.parm`, `mvnorm.parm` and `call`; read it
#'       for anything this function does not surface.}
#'   }
#'   When `N = 1` forced an internal simulation of two examinees, `dat` and
#'   `attribute` are truncated to one row.
#'
#' @details
#' \strong{The sequential model.} Item `j` has `m_j` steps and step `h` is
#' either completed (`Y_{ijh} = 1`) or not. The observed score counts the steps
#' completed before the first failure,
#' \deqn{X_{ij} = \sum_{h=1}^{m_j} \prod_{b=1}^{h} Y_{ijb} \in
#'   \{0, \ldots, m_j\},}
#' so `X_ij >= h` exactly when the first `h` steps are completed. Under
#' `"DINA"` the completion probability of step `h` depends only on that step's
#' conjunctive ideal response,
#' \deqn{P(Y_{ijh} = 1 \mid \alpha) = g_{jh} +
#'   (1 - s_{jh} - g_{jh}) \eta^{(c)}_{jh}(\alpha),}
#' where `eta^(c)_{jh}(alpha) = 1` when every attribute measured by step `h` is
#' mastered;
#' `"DINO"` substitutes the disjunctive indicator (at least one attribute).
#' `catprob.parm` replaces the two-parameter form by a free probability for
#' every reduced pattern and `delta.parm` by a linear predictor, so `p_step`
#' reports the probabilities actually used,
#' \deqn{p_{sa} = P(Y_{is} = 1 \mid \alpha = \alpha_a).}
#'
#' \strong{Step indexing.} All three parameter forms carry one entry per
#' (item, step) row of `Qc`, not one per item: a 3-category item contributes
#' two entries, and a length-`J` `gs.parm` is rejected whenever
#' `sum(m_j) != J`. `p_step` follows the same row order, so its rows are
#' indexed by step, not by item.
#'
#' \strong{Additions to calling GDINA directly.} Three behaviors are added on
#' top of calling `GDINA::simGDINA()` yourself:
#' \itemize{
#'   \item the parameter forms are validated first, so a mis-shaped `gs.parm`
#'     or a wrong-length `catprob.parm` element is reported in terms of steps
#'     and items, not as an internal GDINA error;
#'   \item `N = 1` is simulated as two examinees and then truncated, because
#'     GDINA drops a dimension when it samples attributes for a single
#'     examinee;
#'   \item a single-item `Qc` is refused up front, because GDINA's input check
#'     collapses a dimension and its own error hides the cause.
#' }
#'
#' \strong{Cost.} Generation is linear in `N * sum(m_j) * 2^K`; with `N = 500`,
#' `J = 30`, `K = 5` and two steps per item the call takes about 0.3 s.
#'
#' The call stops when
#' \itemize{
#'   \item none, or more than one, of `gs.parm`, `delta.parm` and
#'     `catprob.parm` is given;
#'   \item `gs.parm` has the wrong number of rows or columns, or an entry
#'     outside `[0, 1]`;
#'   \item a `catprob.parm` element has the wrong length, contains `NA` or
#'     leaves `[0, 1]`;
#'   \item `N` is not a positive integer;
#'   \item `Qc` is malformed, a step has no attribute, or `Qc` holds fewer than
#'     two items;
#'   \item `att.dist` names a distribution whose parameters are missing, or is
#'     unknown: both are GDINA's own errors and do not mention `att.dist`.
#' }
#'
#' @references
#' Gao, X., Wang, D., Cai, Y., & Tu, D. (2019). Cognitive diagnostic computerized adaptive
#' testing for polytomously scored items. \emph{Journal of Classification}.
#' \doi{10.1007/s00357-019-09357-x}
#'
#' de la Torre, J. (2011). The generalized DINA model framework.
#' \emph{Psychometrika}, 76(2), 179--199.
#' \doi{10.1007/s11336-011-9207-7}
#'
#' Ma, W., & de la Torre, J. (2016). A sequential cognitive diagnosis model for
#' polytomous responses. \emph{British Journal of Mathematical and Statistical
#' Psychology}, 69, 253--275. \doi{10.1111/bmsp.12070}
#'
#' @seealso [ppoly_gen_Qc()] for the Q-matrix this function consumes;
#'   [ppoly_make_parms()] for a ready-made `catprob.parm`;
#'   [ppoly_bank_from_parms()] for the bank side of the same parameters;
#'   [ppoly_bank()] for the bank the ideal scores match.
#' @family ppoly generate
#'
#' @examples
#' ## ---- 1) minimal: 3 items, 2 attributes, one g and s for every step
#' Qc <- ppoly_gen_Qc(J = 3, K = 2, seed = 1)
#' d  <- ppoly_gen_data(Qc, N = 200, model = "DINA",
#'                      gs.parm = c(0.15, 0.15), seed = 2)
#' dim(d$dat)                  # 200 3
#' range(d$dat)                # 0 2: three categories, two steps
#' colMeans(d$attribute)       # near 0.5: uniform attributes by default
#' round(sort(unique(d$p_step[1, ])), 2)   # 0.15 0.85: only two values
#' names(d)                    # dat attribute irp p_step fit
#'
#' ## ---- 2) free per-step probabilities and a correlated attribute design
#' cp <- ppoly_make_parms(Qc, quality = "HD", seed = 3)
#' d2 <- ppoly_gen_data(Qc, N = 300, catprob.parm = cp, seed = 4)
#' dim(d2$p_step)              # 6 4: one row per step, one column per pattern
#'
#' set.seed(5)
#' hop <- list(theta = stats::rnorm(300),
#'             lambda = matrix(c(1.5, 1.2, -0.2, -0.1), 2, 2))
#' d3 <- ppoly_gen_data(Qc, N = 300, catprob.parm = cp,
#'                      att.dist = "higher.order",
#'                      higher.order.parm = hop, seed = 6)
#' stats::cor(d3$attribute)[1, 2]   # about 0.28: theta is shared
#'
#' ## ---- 3) edge cases: one simulee, a fixed grid, two hard errors
#' d4 <- ppoly_gen_data(Qc, N = 1, catprob.parm = cp, seed = 7)
#' dim(d4$dat)                 # 1 3: two examinees drawn, row 1 kept
#'
#' att <- matrix(c(0, 0, 1, 0, 0, 1, 1, 1), ncol = 2, byrow = TRUE)
#' d5 <- ppoly_gen_data(Qc, N = 4, catprob.parm = cp,
#'                      attribute = att, seed = 8)
#' unname(d5$attribute)        # the matrix above, in its original row order
#'
#' tryCatch(ppoly_gen_data(Qc, N = 10), error = function(e) conditionMessage(e))
#' tryCatch(ppoly_gen_data(rbind(c(1, 1, 1, 0)), N = 5,
#'                         gs.parm = c(0.15, 0.15)),
#'          error = function(e) conditionMessage(e))
#'
#' \donttest{
#' ## ---- 4) recovery check: the bank probabilities are the ones sampled
#' bank <- ppoly_bank_from_parms(Qc, catprob.parm = cp)
#' d6 <- ppoly_gen_data(Qc, N = 2000, catprob.parm = cp, seed = 9)
#' ## with uniform attributes the marginal P(X = 0) is a row mean of probs
#' mean(d6$dat[, 1] == 0)      # about 0.54
#' mean(bank$probs[[1]][1, ])  # the model value, about 0.53
#' }
#' @export
ppoly_gen_data <- function(Qc, N = 500, model = "GDINA",
                           gs.parm = NULL, delta.parm = NULL,
                           catprob.parm = NULL,
                           gs.args = list(type = "random",
                                          mono.constraint = TRUE),
                           att.dist = "uniform",
                           higher.order.parm = list(theta = NULL, lambda = NULL),
                           mvnorm.parm = list(mean = NULL, sigma = NULL,
                                              cutoffs = NULL),
                           attribute = NULL, ..., seed = NULL) {
  Qc <- .ppoly_check_qc(Qc)
  N  <- .ppoly_check_count(N, "N")
  .ppoly_check_parms(gs.parm, delta.parm, catprob.parm)
  ## GDINA::simGDINA's inputcheck drops a dimension for a single-item Q
  ## (rowSums(Q[, -(1:2)]) becomes a vector), so raise a clear error
  if (length(unique(Qc[, 1L])) < 2L) {
    .cdcat_abort("Data generation needs at least 2 items: simGDINA does not ",
                 "support a single-item Qc; generate with 2 items, then subset.")
  }
  if (!is.null(seed)) set.seed(seed)
  ## GDINA drops a dimension when drawing attributes with N = 1 (att.Prob becomes a vector),
  ## so generate with 2 examinees first and keep row 1 afterwards.
  N_sim <- if (N < 2L && is.null(attribute)) 2L else N

  K <- ncol(Qc) - 2L
  common <- list(N = N_sim, Q = Qc, model = model, att.dist = att.dist,
                 higher.order.parm = higher.order.parm,
                 mvnorm.parm = mvnorm.parm,
                 attribute = attribute,
                 sequential = TRUE, ...)

  sim <- if (!is.null(gs.parm)) {
    do.call(GDINA::simGDINA,
            c(common, list(gs.parm = .ppoly_as_gs(gs.parm, nrow(Qc)),
                           gs.args = gs.args)))
  } else if (!is.null(delta.parm)) {
    do.call(GDINA::simGDINA,
            c(common, list(delta.parm = .ppoly_as_delta(delta.parm, Qc))))
  } else {
    do.call(GDINA::simGDINA,
            c(common, list(catprob.parm = .ppoly_as_catprob(catprob.parm, Qc))))
  }

  dat <- as.matrix(sim$dat)
  storage.mode(dat) <- "integer"
  ## attribute must also be trimmed to N rows
  att <- sim$attribute
  if (is.null(dim(att))) att <- matrix(att, nrow = N_sim, ncol = ncol(Qc))
  if (N_sim != N) att <- att[seq_len(N), , drop = FALSE]
  if (N_sim != N) {
    dat <- dat[seq_len(N), , drop = FALSE]
    sim$dat <- dat
  }
  J <- length(unique(Qc[, 1L]))
  max_score <- tabulate(Qc[, 1L], nbins = J)
  list(dat = dat,
       attribute = as.matrix(att),
       irp = .ppoly_irp(Qc, K, max_score),
       p_step = .ppoly_pstep_from_sim(sim, Qc, K),
       fit = sim)
}


#' Build a polytomous bank from external parameters, without fitting
#'
#' Turns a `Qc` matrix and one of the three parameter forms into a `ppoly_bank`
#' as if the parameters had been estimated from data, but without any response
#' data and without a calibration step. This is the bank builder of a
#' simulation study, where the item parameters are known by construction;
#' [ppoly_fit()] is the empirical counterpart that estimates them from data.
#' The parameters are the ones [ppoly_gen_data()] accepts, minus the
#' sample-size arguments, so a bank and a data set generated with the same
#' parameters and the same `Qc` describe the same items. Works in the
#' parametric polytomous framework of Gao et al. (2019).
#'
#' @param Qc Category-level Q-matrix, as built by [ppoly_gen_Qc()]: a numeric
#'   matrix with one row per (item, step) pair and `K + 2` columns. It must
#'   describe at least two items, because GDINA resolves the parameters through
#'   a two-examinee simulation (see Details); a one-item `Qc` is refused with
#'   the same error as [ppoly_gen_data()]. A malformed matrix raises an error.
#' @param model CDM name passed to GDINA, default `"GDINA"`; `"DINA"`,
#'   `"DINO"`, `"ACDM"` and the other models GDINA recognizes are accepted. One
#'   name per step is the safe form (GDINA recycles a shorter vector across the
#'   rows of `Qc`), so a length-`J` vector is not "one model per item" unless
#'   every item has exactly one step. The name is also written into
#'   `bank$source`; see the note on vector values under Value.
#' @param gs.parm Guessing and slipping parameters, the form used by `"DINA"`
#'   and `"DINO"`: a `sum(m_j) x 2` numeric matrix or data frame with columns
#'   `g` and `s`, or a length-2 vector `c(g, s)` recycled to every step. One row
#'   per (item, step), never one row per item. Exactly one of `gs.parm`,
#'   `delta.parm` and `catprob.parm` must be supplied; none, or more than one,
#'   raises an error before anything is simulated.
#' @param delta.parm Delta parameters: a list of length `sum(m_j)`; element `s`
#'   holds `2^K_s` deltas for step `s` (`2` per step under `"DINA"`). Elements
#'   are coerced to numeric and passed through, so GDINA checks whether the
#'   implied probabilities stay inside `[0, 1]` and reports a boundary error
#'   otherwise.
#' @param catprob.parm Completion probabilities, the most transparent form and
#'   the one [ppoly_make_parms()] produces: a list of length `sum(m_j)` whose
#'   element `s` holds `2^K_s` probabilities in `[0, 1]`, one per pattern of
#'   the attributes step `s` measures, in [cdcat_patterns()] order. A wrong
#'   length, `NA`, or a value outside `[0, 1]` raises an error naming the step.
#' @param att.dist Attribute distribution forwarded to the resolving simulation,
#'   one of `"uniform"` (default), `"higher.order"`, `"mvnorm"` or
#'   `"categorical"`. It does not change `probs`, which depend on the step
#'   probabilities only, so the argument exists to reproduce a
#'   [ppoly_gen_data()] call; a distribution whose parameters are missing is
#'   still refused by GDINA through `...`.
#' @param ... Further arguments passed to [ppoly_gen_data()] and from there to
#'   [GDINA::simGDINA()], for example `gs.args` or `att.prior`. Do not pass `N`
#'   or `seed`: the function sets both itself, and a duplicate raises a
#'   "matched by multiple actual arguments" error. Supplying `attribute` is
#'   harmless but pointless, since the simulated attributes are discarded.
#'
#' @return A `ppoly_bank`, the same object [ppoly_bank()] returns, with
#'   elements:
#'   \describe{
#'     \item{`Qc`, `K`, `J`, `items`}{the validated Q-matrix (sorted by item
#'       and step), the number of attributes, the number of items and the item
#'       ids `1..J`.}
#'     \item{`max_score`}{integer vector of length `J`; the number of steps of
#'       each item, i.e. its maximum score.}
#'     \item{`patterns`}{the `2^K x K` attribute pattern table from
#'       [cdcat_patterns()].}
#'     \item{`probs`}{list of length `J`; element `j` is a
#'       `(m_j + 1) x 2^K` matrix whose row `b + 1` is `P(X_j = b | alpha)`.
#'       Every column sums to 1.}
#'     \item{`irp`}{`J x 2^K` integer ideal scores under the sequential rule.}
#'     \item{`kl`, `above`, `esc`}{the `J x 2^K x 2^K` item-level KL array and
#'       the `J x 2^K` matrices `P(X_j >= 1 | alpha)` and `E[X_j | alpha]`, all
#'       precomputed from `probs` when the bank is built.}
#'     \item{`source`}{character tag `"External parameters (<model>)"`. It is
#'       built with `paste0("External parameters (", model, ")")`, so a
#'       `model` of length greater than one yields a character vector of that
#'       length instead of one string; pass a scalar `model` if you want a
#'       single label.}
#'   }
#'   `print()` shows the item count, the attribute count, the range of maximum
#'   scores and the source, and returns the bank invisibly.
#'
#' @details
#' \strong{From parameters to category probabilities.} GDINA resolves all three
#' parameter forms into one completion probability per reduced pattern, and the
#' bank needs those probabilities, not the parameters. The function therefore
#' calls [ppoly_gen_data()] with `N = 2` (GDINA does not simulate a single
#' examinee) and discards the simulated responses; only `fit$catprob.parm` is
#' read. Writing `S_{jh}(alpha)` for the resulting completion probability of
#' step `h` of item `j`, the category probabilities are the sequential response
#' function
#' \deqn{P(X_j = b \mid \alpha) = \left( \prod_{h=1}^{b} S_{jh}(\alpha)
#'   \right) \left( 1 - S_{j,b+1}(\alpha) \right), \quad b = 0, \ldots, m_j,}
#' with the convention `S_{j,m_j+1} = 0`, so the maximum score is obtained by
#' completing every step. This is the category response function of the
#' sequential model (Eq. 2 of Gao et al., 2019). Columns are renormalized to
#' sum to 1 to absorb floating-point error.
#'
#' \strong{Determinism and the RNG.} The internal two-examinee simulation runs
#' under a fixed seed and the caller's global RNG state is restored afterwards,
#' so the function has no random side effect and two calls with the same
#' arguments return the same bank. With `catprob.parm` or `delta.parm` the
#' result is exactly determined by the parameters. With `gs.parm` and a model
#' whose middle parameters are not pinned by `g` and `s` (see `gs.args` in
#' [ppoly_gen_data()]) they are drawn under that fixed seed, which still makes
#' the call reproducible.
#'
#' \strong{Scope.} The bank is built from parameters alone; no calibration and
#' no data are involved, so `bank$probs` is exactly the generating model. This
#' is what [ppoly_gen_data()] samples from and what [ppoly_run()] adapts on,
#' which is how a simulation study keeps the generating model and the CAT model
#' identical.
#'
#' \strong{Cost.} Two examinees are simulated, so the cost is the fixed
#' overhead of one GDINA call plus `O(J * 2^K * (m_j + 1))` for `probs`; about
#' 0.5 s for `J = 30, K = 5`. The call fails when
#' \itemize{
#'   \item none or more than one of the three parameter forms is given;
#'   \item a `gs.parm` or `catprob.parm` has the wrong shape, or GDINA rejects
#'     the implied probabilities;
#'   \item `Qc` is malformed or describes fewer than two items.
#' }
#'
#' @references
#' Gao, X., Wang, D., Cai, Y., & Tu, D. (2019). Cognitive diagnostic computerized adaptive
#' testing for polytomously scored items. \emph{Journal of Classification}.
#' \doi{10.1007/s00357-019-09357-x}
#'
#' de la Torre, J. (2011). The generalized DINA model framework.
#' \emph{Psychometrika}, 76(2), 179--199.
#' \doi{10.1007/s11336-011-9207-7}
#'
#' @seealso [ppoly_bank()] for the object itself; [ppoly_fit()] to estimate the
#'   same kind of bank from data; [ppoly_gen_data()] to sample responses from
#'   the parameters; [ppoly_make_parms()] to produce a `catprob.parm` without
#'   hand-writing probabilities.
#' @family ppoly generate
#'
#' @examples
#' ## ---- 1) build a bank with no data and no calibration
#' Qc   <- ppoly_gen_Qc(J = 3, K = 2, seed = 1)
#' cp   <- ppoly_make_parms(Qc, quality = "HD", seed = 2)
#' bank <- ppoly_bank_from_parms(Qc, model = "GDINA", catprob.parm = cp)
#' bank                        # source: External parameters (GDINA)
#' names(bank)
#' bank$max_score              # 2 2 2
#' dim(bank$probs[[1]])        # 3 4: categories x attribute patterns
#' colSums(bank$probs[[1]])    # 1 1 1 1
#'
#' ## P(X = 0) for the all-zero pattern is one minus the first step's success
#' bank$probs[[1]][1, 1]
#' 1 - cp[[1]][1]              # the same number
#'
#' ## ---- 2) the bank and the data generated from the same parameters agree
#' d <- ppoly_gen_data(Qc, N = 400, catprob.parm = cp, seed = 3)
#' identical(bank$irp, d$irp)  # TRUE: both are derived from Qc
#' ## the caller's random stream is left exactly as it was
#' set.seed(42)
#' before <- stats::runif(1)
#' set.seed(42)
#' invisible(ppoly_bank_from_parms(Qc, catprob.parm = cp))
#' stats::runif(1) == before   # TRUE
#'
#' ## ---- 3) edge cases: a missing form, a wrong length, a one-item Qc
#' tryCatch(ppoly_bank_from_parms(Qc),
#'          error = function(e) conditionMessage(e))
#' tryCatch(ppoly_bank_from_parms(Qc, catprob.parm = cp[-1]),
#'          error = function(e) conditionMessage(e))
#' tryCatch(ppoly_bank_from_parms(rbind(c(1, 1, 1, 0)),
#'                                catprob.parm = list(c(0.2, 0.8))),
#'          error = function(e) conditionMessage(e))
#'
#' \donttest{
#' ## ---- 4) a gs.parm bank: no catprob needed, GDINA resolves the model
#' bank2 <- ppoly_bank_from_parms(Qc, model = "DINA",
#'                                gs.parm = c(0.15, 0.15))
#' bank2$source
#' ## DINA has only two distinct values for P(X = 0): 0.85 and 0.15
#' length(unique(bank2$probs[[1]][1, ]))
#' }
#' @export
ppoly_bank_from_parms <- function(Qc, model = "GDINA",
                                  gs.parm = NULL, delta.parm = NULL,
                                  catprob.parm = NULL,
                                  att.dist = "uniform", ...) {
  Qc <- .ppoly_check_qc(Qc)
  K  <- ncol(Qc) - 2L
  .ppoly_check_parms(gs.parm, delta.parm, catprob.parm)

  ## Simulate only 2 examinees (GDINA does not accept N = 1) so that GDINA resolves the parameters into step success probabilities
  ## Simulate only 2 examinees (GDINA does not accept N = 1), so that GDINA resolves the parameters into
  ## step-level success probabilities. Wrapped in .ppoly_preserve_seed() so the caller's random stream is unchanged.
  sim <- .ppoly_preserve_seed(
    ppoly_gen_data(Qc, N = 2L, model = model, gs.parm = gs.parm,
                   delta.parm = delta.parm,
                   catprob.parm = catprob.parm,
                   att.dist = att.dist, seed = NULL, ...),
    seed = 1L)

  S <- .ppoly_lcprob(sim$fit$catprob.parm, Qc, K)
  probs <- .ppoly_probs_from_S(S, Qc, K)
  ppoly_bank(Qc, probs, K = K,
             source = paste0("External parameters (", model, ")"))
}


#' Generate item parameters per model and item quality
#'
#' Produces a complete `catprob.parm` list -- one vector of length `2^K_j` per
#' (item, step) row of `Qc` -- from two summary quantities per step, so that a
#' simulation study can describe items by model and quality instead of filling
#' hundreds of probabilities by hand. This is the only function in the ppoly
#' module that invents item parameters; every other function consumes
#' parameters supplied from outside. The result can be passed straight to
#' [ppoly_gen_data()] to simulate responses and to [ppoly_bank_from_parms()] to
#' build the matching bank, and the two then describe the same items. Works in
#' the parametric polytomous framework of Gao et al. (2019); the model names
#' come from the G-DINA framework of de la Torre (2011).
#'
#' @param Qc Category-level Q-matrix, as built by [ppoly_gen_Qc()]. A numeric
#'   matrix with one row per (item, step) pair: column 1 is the item id, column
#'   2 the step id, columns 3.. the 0/1 attribute indicators. Its row count
#'   fixes the length of the result and the attribute columns of each row fix
#'   the length of each element (`2^K_j`). Rows may come in any order; they are
#'   sorted by (item, step) internally and the result follows that order. A
#'   malformed `Qc` (non-numeric, `NA`, a non-0/1 attribute entry, a
#'   non-consecutive id, or a step with no attribute) raises an error.
#' @param model Generating model(s). A character vector of length 1 or `J`,
#'   recycled to one name per item; a name is applied to every step of its
#'   item. One of `"GDINA"` (default, saturated), `"DINA"` (conjunctive),
#'   `"DINO"` (disjunctive) or `"ACDM"` (additive). The match is exact and
#'   case-sensitive; an unknown value raises an error that lists the four
#'   accepted names. Pass a length-`J` vector for a mixed bank, e.g.
#'   `rep(c("DINA", "GDINA"), each = 3)`; any other length is refused.
#' @param quality Item quality, `"HD"` (high, the default) or `"LD"` (low),
#'   recycled to one value per item. It only sets the two drawing intervals:
#'   `"HD"` uses `c(0.05, 0.15)` and `"LD"` uses `c(0.15, 0.25)`, for the
#'   guessing interval and for the slipping interval alike. A vector of length
#'   `J` mixes qualities within one bank. Ignored as soon as `guess` and `slip`
#'   are given; an unknown value, or a length other than 1 or `J`, raises an
#'   error.
#' @param guess Guessing interval, `c(lo, hi)` with `0 <= lo < hi <= 0.5`.
#'   When supplied it overrides `quality` for every step, and `slip` must be
#'   supplied with it. One draw `g ~ U(lo, hi)` is taken from it: the
#'   completion probability of a step when none of its attributes is mastered.
#'   A single numeric vector of length 2, not one value per item; a length
#'   other than 2, an `NA`, or an interval outside the bounds raises an error.
#' @param slip Slipping interval, `c(lo, hi)` with `0 <= lo < hi <= 0.5`, given
#'   together with `guess`. The draw feeds the top of the step: the completion
#'   probability when all of the step's attributes are mastered is
#'   `1 - U(lo, hi)`, so a larger `slip` means a lower maximum probability.
#'   Supplying only one of `guess` and `slip` raises an error.
#' @param seed Random seed, default `NULL`. `NULL` leaves the global RNG state
#'   untouched, so repeated calls differ; a single integer is passed to
#'   [set.seed()] before any draw, which reproduces the whole parameter list.
#'
#' @return A list of length `sum(m_j)`, exactly `nrow(Qc)` and not `J`, in the
#'   (item, step) order of the validated `Qc`:
#'   \describe{
#'     \item{`[[s]]`}{numeric vector of length `2^K_s` for step `s`: the
#'       completion probability of that step under every pattern of the
#'       attributes it measures, in the row order of [cdcat_patterns()] applied
#'       to those attributes. Entries lie in `[0, 1]` and are non-decreasing in
#'       the number of mastered attributes.}
#'   }
#'   The result is exactly the `catprob.parm` argument of [ppoly_gen_data()]
#'   and [ppoly_bank_from_parms()], not a matrix and not a list of length `J`.
#'
#' @details
#' For every step the generator draws one pair
#' \deqn{g \sim U(lo_g, hi_g), \qquad s_1 = 1 - U(lo_s, hi_s),}
#' where `(lo_g, hi_g)` is `guess` and `(lo_s, hi_s)` is `slip` when they are
#' given, and both pairs are the `quality` interval otherwise. `g` is the
#' completion probability with no attribute mastered and `s1` the probability
#' with all of them mastered. Writing `m` for
#' the number of mastered attributes in the step (`0..K_j`), the four models
#' fill the `2^K_j` patterns as follows:
#' \itemize{
#'   \item `"GDINA"`: `p(0) = g`, `p(K_j) = s1`, and the middle values are
#'     drawn uniformly in `[g, s1]` and then made monotone in `m` by a running
#'     maximum;
#'   \item `"DINA"`: `p(m) = s1` only at `m = K_j`, and `g` elsewhere;
#'   \item `"DINO"`: `p(m) = g` only at `m = 0`, and `s1` elsewhere;
#'   \item `"ACDM"`:
#'     \deqn{p(m) = 1 - (1 - g) q^{m / K_j}, \qquad
#'       q = \frac{1 - s_1}{1 - g},}
#'     which interpolates between `g` and `s1` and is the additive model
#'     without interaction terms.
#' }
#' `"GDINA"` and `"ACDM"` therefore vary with `m` across all `K_j + 1` levels,
#' while `"DINA"` and `"DINO"` take two values only; the examples print the
#' difference on a two-attribute step. These are generating probabilities, not
#' estimates: nothing here is calibrated.
#'
#' \strong{Which interval is which.} `"HD"` means `g` and `1 - s1` both in
#' `(0.05, 0.15)`, i.e. correct answers are likely; `"LD"` moves both to
#' `(0.15, 0.25)`. They are the ranges used throughout this package's examples
#' and tests. `guess`/`slip` exist for a study that needs a different range,
#' and they replace `quality` entirely rather than refine it. Quality is
#' assigned per item, but the two intervals are drawn per step, so a 3-category
#' item draws a separate `(g, s1)` for each of its two steps.
#'
#' \strong{Cost.} One uniform pair plus `O(2^K_j)` arithmetic per step; the
#' whole list takes about 0.2 s for `J = 300`, `K = 5` (600 steps), dominated
#' by the R loop over steps. The function consumes random numbers, and a
#' non-`NULL` `seed` replaces the global RNG state.
#'
#' The call stops when
#' \itemize{
#'   \item `model` or `quality` has a length other than 1 or `J`, or holds an
#'     unknown name;
#'   \item exactly one of `guess` and `slip` is given;
#'   \item `guess` or `slip` is not a length-2 numeric vector with
#'     `0 <= lo < hi <= 0.5`;
#'   \item `Qc` is malformed.
#' }
#'
#' @references
#' de la Torre, J. (2011). The generalized DINA model framework.
#' \emph{Psychometrika}, 76(2), 179--199.
#' \doi{10.1007/s11336-011-9207-7}
#'
#' Ma, W., & de la Torre, J. (2016). A sequential cognitive diagnosis model for
#' polytomous responses. \emph{British Journal of Mathematical and Statistical
#' Psychology}, 69, 253--275. \doi{10.1111/bmsp.12070}
#'
#' Gao, X., Wang, D., Cai, Y., & Tu, D. (2019). Cognitive diagnostic computerized adaptive
#' testing for polytomously scored items. \emph{Journal of Classification}.
#' \doi{10.1007/s00357-019-09357-x}
#'
#' @seealso [ppoly_gen_data()] to sample responses from the result;
#'   [ppoly_bank_from_parms()] to build the matching bank;
#'   [ppoly_gen_Qc()] for the Q-matrix that fixes the list layout;
#'   [cdcat_patterns()] for the row order inside every element.
#' @family ppoly generate
#'
#' @examples
#' ## ---- 1) the default: GDINA, high quality, one vector per step
#' Qc <- ppoly_gen_Qc(J = 6, K = 3, p_attr = 0.5, seed = 1)
#' rowSums(Qc[, -(1:2)])       # 1 or 2 attributes per step
#' cp <- ppoly_make_parms(Qc, quality = "HD", seed = 2)
#' length(cp)                  # 12 = number of steps
#' vapply(cp, length, 1L)      # 2 or 4 = 2^K_j per step
#' range(cp[[1]])              # inside [0, 1]
#'
#' ## ---- 2) the four models only differ in the middle patterns
#' two <- which(rowSums(Qc[, -(1:2)]) == 2)[1]   # a two-attribute step
#' for (md in c("GDINA", "DINA", "DINO", "ACDM")) {
#'   v <- ppoly_make_parms(Qc, model = md, seed = 2)[[two]]
#'   cat(sprintf("%-5s %s\n", md, paste(round(v, 3), collapse = " ")))
#' }
#' ## patterns are 00 10 01 11: DINA is flat except on 11, DINO except on 00
#'
#' ## ---- 3) mixed quality, explicit intervals, and the validators
#' hd <- ppoly_make_parms(Qc, quality = "HD", seed = 3)
#' ld <- ppoly_make_parms(Qc, quality = "LD", seed = 3)
#' mean(vapply(hd, function(v) v[1], 1))   # about 0.09
#' mean(vapply(ld, function(v) v[1], 1))   # about 0.19: worse items
#'
#' mixed <- ppoly_make_parms(Qc, quality = rep(c("HD", "LD"), each = 3),
#'                           seed = 4)
#' g <- vapply(mixed, function(v) v[1], 1)
#' tapply(g, Qc[, 1], mean)    # items 1-3 high quality, 4-6 low
#'
#' pe <- ppoly_make_parms(Qc, guess = c(0.02, 0.04),
#'                        slip = c(0.02, 0.04), seed = 5)
#' range(vapply(pe, function(v) v[1], 1))   # inside [0.02, 0.04]
#'
#' tryCatch(ppoly_make_parms(Qc, model = "LLM"),
#'          error = function(e) conditionMessage(e))
#' tryCatch(ppoly_make_parms(Qc, guess = c(0.1, 0.2)),
#'          error = function(e) conditionMessage(e))
#' @export
ppoly_make_parms <- function(Qc, model = "GDINA", quality = "HD",
                             guess = NULL, slip = NULL, seed = NULL) {
  Qc <- .ppoly_check_qc(Qc)
  J  <- length(unique(Qc[, 1L]))

  ## ---- model: scalar or length J ----
  model <- as.character(model)
  if (!length(model) %in% c(1L, J)) {
    .cdcat_abort("`model` must have length 1 or the number of items (", J, ").")
  }
  model <- rep_len(model, J)
  bad_m <- setdiff(unique(model), c("GDINA", "DINA", "DINO", "ACDM"))
  if (length(bad_m)) {
    .cdcat_abort("Unknown `model`: ", paste(bad_m, collapse = ", "),
                 "; available: GDINA / DINA / DINO / ACDM.")
  }

  ## ---- quality: prefer the explicit guess / slip ----
  if (!is.null(guess) || !is.null(slip)) {
    if (is.null(guess) || is.null(slip)) {
      .cdcat_abort("`guess` and `slip` must be given together.")
    }
    for (nm in c("guess", "slip")) {
      v <- get(nm)
      if (!is.numeric(v) || length(v) != 2L || anyNA(v) ||
          v[1] < 0 || v[2] > 0.5 || v[1] >= v[2]) {
        .cdcat_abort("`", nm, "` must be a numeric vector of length 2 with ",
                     "0 <= lo < hi <= 0.5.")
      }
    }
    q_used <- NULL
  } else {
    quality <- as.character(quality)
    if (!length(quality) %in% c(1L, J)) {
      .cdcat_abort("`quality` must have length 1 or the number of items (", J, ").")
    }
    quality <- rep_len(quality, J)
    bad_q <- setdiff(unique(quality), c("HD", "LD"))
    if (length(bad_q)) {
      .cdcat_abort("Unknown `quality`: ", paste(bad_q, collapse = ", "),
                   "; available: HD / LD.")
    }
    q_used <- quality
  }

  if (!is.null(seed)) set.seed(seed)

  item_of_step <- Qc[, 1L]
  out <- vector("list", nrow(Qc))
  for (s in seq_len(nrow(Qc))) {
    j  <- item_of_step[s]
    Kj <- sum(Qc[s, -(1:2)])
    if (is.null(q_used)) {
      rng_g <- guess; rng_s <- slip
    } else if (identical(q_used[j], "HD")) {
      rng_g <- c(0.05, 0.15); rng_s <- c(0.05, 0.15)
    } else {
      rng_g <- c(0.15, 0.25); rng_s <- c(0.15, 0.25)
    }
    g  <- stats::runif(1L, rng_g[1], rng_g[2])
    s1 <- 1 - stats::runif(1L, rng_s[1], rng_s[2])
    out[[s]] <- .ppoly_irp_by_model(model[j], Kj, g, s1)
  }
  out
}


# -----------------------------------------------------------------------------

#' Exactly one of the three parameter forms must be supplied
#' @noRd
.ppoly_check_parms <- function(gs.parm, delta.parm, catprob.parm) {
  n <- (!is.null(gs.parm)) + (!is.null(delta.parm)) + (!is.null(catprob.parm))
  if (n == 0L) {
    .cdcat_abort("Item parameters must be supplied externally: give one of ",
                 "`gs.parm`, `delta.parm` or `catprob.parm`.")
  }
  if (n > 1L) {
    .cdcat_abort("Supply only one of `gs.parm`, `delta.parm` and `catprob.parm`.")
  }
  invisible(TRUE)
}


#' Coerce `gs.parm` to a `sum(m_j) x 2` matrix
#' Coerce `gs.parm` to a `n_steps x 2` matrix
#' @noRd
.ppoly_as_gs <- function(gs.parm, n_steps) {
  if (is.data.frame(gs.parm)) gs.parm <- as.matrix(gs.parm)
  if (is.null(dim(gs.parm))) {
    if (length(gs.parm) != 2L) {
      .cdcat_abort("A vector `gs.parm` must have length 2 (g, s).")
    }
    gs.parm <- matrix(rep(gs.parm, n_steps), n_steps, 2L, byrow = TRUE)
  }
  gs.parm <- as.matrix(gs.parm)
  if (ncol(gs.parm) != 2L) {
    .cdcat_abort("`gs.parm` must have 2 columns (g, s).")
  }
  if (nrow(gs.parm) != n_steps) {
    .cdcat_abort("`gs.parm` has ", nrow(gs.parm), " rows; this must equal the total ",
                 "number of steps (", n_steps, "), not the number of items.")
  }
  if (any(gs.parm < 0 | gs.parm > 1)) {
    .cdcat_abort("g and s in `gs.parm` must be in [0, 1].")
  }
  unname(gs.parm)
}


#' Validate `catprob.parm`
#' @noRd
.ppoly_as_catprob <- function(catprob.parm, Qc) {
  if (!is.list(catprob.parm) || length(catprob.parm) != nrow(Qc)) {
    .cdcat_abort("`catprob.parm` must be a list with one element per step (",
                 nrow(Qc), " steps).")
  }
  K <- ncol(Qc) - 2L
  for (s in seq_len(nrow(Qc))) {
    Kj <- sum(Qc[s, -(1:2)])
    v  <- as.numeric(catprob.parm[[s]])
    if (length(v) != 2^Kj) {
      .cdcat_abort("`catprob` for step ", s, " (", Kj, " attributes) must have ",
                   "length ", 2^Kj, ".")
    }
    if (anyNA(v) || any(v < 0 | v > 1)) {
      .cdcat_abort("`catprob` for step ", s,
                   ": probabilities must be in [0, 1].")
    }
  }
  lapply(catprob.parm, function(v) as.numeric(v))
}


#' Validate `delta.parm`
#' @noRd
.ppoly_as_delta <- function(delta.parm, Qc) {
  if (!is.list(delta.parm)) {
    .cdcat_abort("`delta.parm` must be a list (one vector per step).")
  }
  if (length(delta.parm) != nrow(Qc)) {
    .cdcat_abort("`delta.parm` has length ", length(delta.parm),
                 "; this must equal the total number of steps (", nrow(Qc), ").")
  }
  lapply(delta.parm, function(v) as.numeric(v))
}

#' Step-level success probabilities from a GDINA simulation object
#' @noRd
.ppoly_lcprob <- function(S, Qc, K) {
  n_steps <- nrow(Qc)
  if (!is.list(S) || length(S) != n_steps) {
    .cdcat_abort("`catprob.parm` must be a list with one element per step (",
                 n_steps, " steps).")
  }
  full <- cdcat_patterns(K)
  out  <- matrix(0, n_steps, nrow(full))
  for (s in seq_len(n_steps)) {
    need <- which(Qc[s, -(1:2)] == 1L)
    Kj   <- length(need)
    v    <- as.numeric(S[[s]])
    if (length(v) != 2^Kj) {
      .cdcat_abort("`catprob` for step ", s, " (", Kj, " attributes) needs ",
                   2^Kj, " values.")
    }
    ## Map the step's own sub-patterns into the full 2^K pattern space
    sub   <- cdcat_patterns(Kj)
    keys  <- apply(sub, 1L, paste0, collapse = "")
    fk    <- apply(full[, need, drop = FALSE], 1L, paste0, collapse = "")
    out[s, ] <- v[match(fk, keys)]
  }
  out
}

#' Step-level success probabilities from a simGDINA object
#'
#' Same semantics as the helper of the same name in the polytomous nonparametric module; returns `NULL` when the structure does not match.
#' @noRd
.ppoly_pstep_from_sim <- function(sim, Qc, K) {
  S <- sim$catprob.parm
  if (is.null(S)) return(NULL)
  if (!is.list(S) || length(S) != nrow(Qc)) return(NULL)
  .ppoly_lcprob(S, Qc, K)
}


#' Expand `n_categories` into one category count per item
#'
#' Two accepted forms:
#'
#' 0. **Unnamed integer vector of length J (or 1)**: `c(2, 3, 3, 4)` / `3`.
#' 1. **Item ranges** (names contain `:`, values are category counts):
#'    `c("1:50" = 2, "51:100" = 3)`; the ranges must exactly cover
#'    `1..J` and must not overlap.
#'
#' @noRd
.ppoly_expand_ncat <- function(J, n_categories) {
  if (is.null(n_categories)) return(rep(3L, J))

  ## ---- form 0: unnamed integer vector of length 1 or J ----
  if (is.numeric(n_categories) && is.null(names(n_categories))) {
    v <- suppressWarnings(as.integer(n_categories))
    if (anyNA(v)) {
      .cdcat_abort("`n_categories` must be integers.")
    }
    if (length(v) == 1L) v <- rep(v, J)
    if (length(v) != J) {
      .cdcat_abort("`n_categories` as a vector must have length 1 or J (", J,
                   "), but ", length(v), " values were given.")
    }
    if (any(v < 2L)) {
      i <- which(v < 2L)[1]
      .cdcat_abort("Item ", i, " has ", v[i],
                   " categories; the minimum is 2 (a 0/1 item has 2 categories).")
    }
    return(v)
  }

  if (!is.numeric(n_categories) || is.null(names(n_categories))) {
    .cdcat_abort("`n_categories` accepts three forms: an integer vector of length J; ",
                 "item ranges c(\"1:50\" = 2, \"51:100\" = 3); ",
                 "item counts c(\"2\" = 10, \"3\" = 20).")
  }

  nms  <- names(n_categories)
  vals <- suppressWarnings(as.integer(n_categories))
  if (anyNA(vals)) {
    .cdcat_abort("`n_categories` values must be integers.")
  }

  is_range <- grepl(":", nms, fixed = TRUE)
  if (any(is_range) && !all(is_range)) {
    .cdcat_abort("`n_categories` cannot mix item-range names (containing `:`) ",
                 "with category-count names (names are counts).")
  }
  ## ---- form 1: names are item ranges, values are category counts ----
  if (all(is_range)) {
    out <- rep(NA_integer_, J)
    pat <- "^\\s*(\\d+)\\s*:\\s*(\\d+)\\s*$"
    for (i in seq_along(nms)) {
      mt <- regmatches(nms[i], regexec(pat, nms[i]))[[1]]
      if (length(mt) != 3L) {
        .cdcat_abort("Cannot parse item range `", nms[i],
                     "`; expected a form like \"1:50\".")
      }
      lo <- as.integer(mt[2]); hi <- as.integer(mt[3])
      if (lo < 1L || hi > J || lo > hi) {
        .cdcat_abort("Item range `", nms[i], "` is out of bounds; J = ", J,
                     ", so the range must lie within 1..", J, " with lo <= hi.")
      }
      if (vals[i] < 2L) {
        .cdcat_abort("`", nms[i], "` has ", vals[i],
                     " categories; the minimum is 2 (a 0/1 item has 2 categories).")
      }
      idx <- lo:hi
      if (any(!is.na(out[idx]))) {
        .cdcat_abort("Item range `", nms[i], "` overlaps an earlier range.")
      }
      out[idx] <- vals[i]
    }
    if (anyNA(out)) {
      miss <- which(is.na(out))
      .cdcat_abort("Item ranges do not cover all items; missing item ",
                   paste(utils::head(miss, 5L), collapse = ", "),
                   if (length(miss) > 5L) " etc." else "", ".")
    }
    return(out)
  }

  ## ---- form 2: names are category counts, values are numbers of items ----
  ncat  <- suppressWarnings(as.integer(nms))
  count <- vals
  if (anyNA(ncat)) {
    .cdcat_abort("`n_categories` names must be integers (category counts) or \"lo:hi\" ranges.")
  }
  if (any(ncat < 2L)) {
    bad <- which(ncat < 2L)[1]
    .cdcat_abort("Category count `", nms[bad], "` is ", ncat[bad],
                 "; the minimum is 2 (a 0/1 item has 2 categories).")
  }
  if (sum(count) != J) {
    .cdcat_abort("Counts in `n_categories` sum to ", sum(count),
                 " but must equal J (", J, "); in this form names are category ",
                 "counts and values are item counts. To assign categories per item, ",
                 "use an integer vector of length J or the \"1:50\" range form.")
  }
  rep(ncat, count)
}


#' Draw the Qc of one item
#'
#' Built like the restricted scheme of the polytomous nonparametric module: the attribute set is **partitioned** across steps --
#' each attribute belongs to at most one step (**steps do not overlap**), and **every step has at least 1 attribute**.
#' @noRd
.ppoly_draw_qc <- function(m, K, p_attr, max_attempts) {
  ## Total number of attributes of the item: P(attribute a is chosen by some step) = 1 - (1 - p_attr)^m
  p_item <- 1 - (1 - p_attr)^m
  n_attr <- NA_integer_
  for (attempt in seq_len(max_attempts)) {
    cand <- stats::rbinom(1L, K, p_item)
    if (cand >= m) { n_attr <- as.integer(cand); break }
  }
  if (is.na(n_attr)) n_attr <- m      # fallback: exactly 1 attribute per step
  S   <- sample.int(K, n_attr)
  grp <- .ppoly_partition(n_attr, m)
  q <- matrix(0L, m, K)
  for (i in seq_len(n_attr)) q[grp[i], S[i]] <- 1L
  q
}


#' All non-empty 0/1 subsets
#' @noRd
.ppoly_nonempty_subsets <- function(K) {
  m <- cdcat_patterns(K)
  m[rowSums(m) > 0, , drop = FALSE]
}

#' Evaluate under a fixed seed, then restore the global RNG state
#'
#' Only used for internal operations such as resolving parameters through GDINA, so the caller's random stream is not changed silently.
#' @noRd
.ppoly_preserve_seed <- function(expr, seed = 1L) {
  has <- exists(".Random.seed", envir = globalenv())
  old <- if (has) get(".Random.seed", envir = globalenv()) else NULL
  on.exit({
    if (has) {
      assign(".Random.seed", old, envir = globalenv())
    } else if (exists(".Random.seed", envir = globalenv())) {
      rm(".Random.seed", envir = globalenv())
    }
  }, add = TRUE)
  set.seed(seed)
  force(expr)
}

#' Randomly split `n` elements into `m` non-empty groups
#'
#' Returns a vector of length `n` of group ids (1..m). Consistent with the
#' restricted construction in npoly.
#' @noRd
.ppoly_partition <- function(n, m) {
  if (m == 1L) return(rep(1L, n))
  cuts <- sort(sample.int(n - 1L, m - 1L))
  grp  <- integer(n)
  prev <- 0L
  for (k in seq_len(m)) {
    hi <- if (k < m) cuts[k] else n
    grp[(prev + 1L):hi] <- k
    prev <- hi
  }
  grp
}


#' Build one step's success-probability vector
#'
#' The two ends follow the paper's intervals exactly: none mastered -> `U(lo, hi)`; all mastered -> `1 - U(lo, hi)`.
#' Middle patterns are drawn uniformly in `[S(0), S(1)]` and forced monotone in the number of mastered attributes.
#' @noRd
.ppoly_make_S <- function(Kj, lo, hi) {
  n   <- 2^Kj
  pat <- cdcat_patterns(Kj)
  m   <- rowSums(pat)
  s0  <- stats::runif(1L, lo, hi)
  s1  <- 1 - stats::runif(1L, lo, hi)
  p   <- numeric(n)
  p[m == 0L]  <- s0
  p[m == Kj]  <- s1
  mid <- which(m > 0L & m < Kj)
  if (length(mid)) p[mid] <- stats::runif(length(mid), s0, s1)
  o <- order(m)
  p[o] <- cummax(p[o])
  unname(p)
}


#' Build one step's saturated IRP for a given model
#'
#' All models share the same (g, s1) pair: the completion probabilities at "no attribute mastered" and "all attributes mastered".
#' @param model Model name.
#' @param Kj Number of attributes in this step.
#' @param g Completion probability with no attribute mastered.
#' @param s1 Completion probability with all attributes mastered.
#' @return A numeric vector of length `2^Kj`.
#' @noRd
.ppoly_irp_by_model <- function(model, Kj, g, s1) {
  pat <- cdcat_patterns(Kj)
  cnt <- rowSums(pat)
  switch(
    model,
    DINA  = ifelse(cnt == Kj, s1, g),
    DINO  = ifelse(cnt == 0L, g, s1),
    ACDM  = {
      ## 1 - (1-g) * q^(m/Kj), q = (1-s1)/(1-g); at m = Kj this equals s1
      q <- (1 - s1) / (1 - g)
      1 - (1 - g) * q^(cnt / Kj)
    },
    GDINA = .ppoly_make_S_from(Kj, g, s1),
    .cdcat_abort("Unknown model: ", model, ".")
  )
}


#' Saturated step: endpoints fixed, middle uniform then cummax
#' @noRd
.ppoly_make_S_from <- function(Kj, g, s1) {
  pat <- cdcat_patterns(Kj)
  cnt <- rowSums(pat)
  p <- numeric(length(cnt))
  p[cnt == 0L] <- g
  p[cnt == Kj] <- s1
  mid <- which(cnt > 0L & cnt < Kj)
  if (length(mid)) p[mid] <- stats::runif(length(mid), g, s1)
  o <- order(cnt)
  p[o] <- cummax(p[o])
  unname(p)
}


#' Validate a positive integer scalar
#' @noRd
.ppoly_check_count <- function(x, name) {
  if (!is.numeric(x) || length(x) != 1L || is.na(x) || x < 1 || x != round(x)) {
    .cdcat_abort("`", name, "` must be a positive integer.")
  }
  as.integer(x)
}
