# =============================================================================
#                        category-level Qc and sequential data generation
# -----------------------------------------------------------------------------
# Two things:
#   1. npoly_gen_Qc()    build Qc (category level, K+2 columns)
#
# seq-DINA generation process (consistent with the definition of the ideal responses):
#   starting from step 1, try to complete the item step by step;
#     all attributes required by the step mastered -> completion probability 1 - s
#     otherwise                                   -> completion probability g
#
# =============================================================================


#' Generate a category-level Q-matrix for polytomous items
#'
#' Builds the `Qc` matrix that [npoly_bank()] and [npoly_gen_data()] consume:
#' one row per (item, step) pair and one 0/1 column per attribute. With
#' `restricted = TRUE` (default) the attributes of an item are partitioned
#' across its steps, which is the restricted design of Li et al. (2023); with
#' `restricted = FALSE` every step is drawn independently, so one item may
#' measure the same attribute at two different steps. The result is a plain
#' integer matrix, so it can be edited or read from a file; the only
#' non-standard part is the `"n_fallback"` attribute. Generation is random but
#' fully seeded: identical arguments and an identical `seed` give an identical
#' matrix.
#'
#' @param J Number of items. A single positive integer; `J = 1` is allowed and
#'   returns a one-item `Qc`. The result has `sum(S_j)` rows, where `S_j` is
#'   the number of steps of item `j`, i.e. its number of categories minus one.
#' @param K Number of attributes. A single positive integer; it fixes the
#'   number of 0/1 attribute columns, named `A1..AK`. With `restricted = TRUE`
#'   the steps of an item must be disjoint and non-empty, so `K` also caps the
#'   number of steps of every item: `K = 1` works only with 2-category items,
#'   and asking for more steps raises an error naming the first offending item.
#' @param p_attr Probability that one attribute is measured by *some* step of an
#'   item. A numeric scalar strictly inside `(0, 1)`; the endpoints are
#'   rejected because they make the design degenerate (every step empty, or
#'   every step full). With `restricted = TRUE` the number of attributes an
#'   item measures is drawn as `Binomial(K, 1 - (1 - p_attr)^m)` and redrawn
#'   until it reaches `m` (the item's number of steps); with
#'   `restricted = FALSE` the `m x K` step-attribute cells are independent
#'   `Bernoulli(p_attr)` draws. In both designs the nominal probability that an
#'   attribute is measured by at least one step is `1 - (1 - p_attr)^m`; the
#'   redraw loop of the restricted design can only raise it. Larger values give
#'   denser items, i.e. items whose steps need more attributes.
#' @param restricted Logical scalar, default `TRUE`. `TRUE` partitions each
#'   item's attributes across its steps: no attribute appears in two steps of
#'   the same item and every step has at least one attribute. `FALSE` draws
#'   each step independently, so steps of an item may overlap or repeat; use it
#'   for the "independent steps" control condition. The restricted design of
#'   the paper is `TRUE`.
#' @param max_attempts Rejection-sampling cap per item. A single positive
#'   integer, default `10`. Under `restricted = TRUE` the attribute count of an
#'   item is redrawn until it reaches the number of steps; under
#'   `restricted = FALSE` a step is redrawn until it is non-empty. When the cap
#'   is exhausted a fallback is used instead of another draw: exactly one
#'   attribute per step (`restricted = TRUE`, i.e. a random subset of `m`
#'   attributes placed one per step) or one uniformly chosen attribute forced
#'   into the empty step (`restricted = FALSE`). The number of items built by
#'   the fallback is stored in `attr(Qc, "n_fallback")`.
#' @param n_categories Number of response categories of each item, or `NULL`
#'   (default) for three categories everywhere. The number of steps is one
#'   less, so 2 categories means dichotomous (one step) and 4 categories means
#'   three steps. Three forms are accepted:
#'   \enumerate{
#'     \item an unnamed numeric vector of length 1 (recycled) or `J`, e.g.
#'       `c(2, 3, 3, 4)`;
#'     \item item ranges: the name is `"lo:hi"` and the value is the category
#'       count, e.g. `c("1:50" = 2, "51:100" = 3)` says items 1--50 have 2
#'       categories and items 51--100 have 3;
#'     \item item counts: the name is the category count and the value is the
#'       number of items, e.g. `c("2" = 10, "3" = 20)`.
#'   }
#'   Forms (2) and (3) cannot be mixed. Category counts must be integers of at
#'   least 2, ranges must lie inside `1..J`, must not overlap and must cover
#'   every item, and the counts of form (3) must sum to `J`; each violation
#'   raises an error that names the offending item or range.
#' @param seed Random seed, default `NULL`. `NULL` leaves the current RNG state
#'   untouched, so repeated calls differ; a single integer is passed to
#'   [set.seed()] first, which makes the call reproducible.
#'
#' @return An integer matrix with `sum(S_j)` rows and `K + 2` columns:
#'   \describe{
#'     \item{`item`}{first column, the item id, `1..J`, non-decreasing down
#'       the rows.}
#'     \item{`cat`}{second column, the step id inside the item, `1..S_j`; the
#'       item has `S_j + 1` categories.}
#'     \item{`A1` ... `AK`}{0/1 indicators; 1 means the step measures that
#'       attribute. This is the block every `npoly_*` function reads as the
#'       Q-matrix.}
#'   }
#'   Rows are sorted by (item, step) and the column names are `"item"`,
#'   `"cat"`, `"A1"`, ..., `"AK"`. Every row has at least one 1; with
#'   `restricted = TRUE` every attribute column of an item has at most one 1.
#'   The attribute `"n_fallback"` holds the number of items that needed the
#'   fallback construction; it is dropped by subsetting, so read it before
#'   slicing.
#'
#' @details
#' \strong{The restricted design.} Write `m_j` for the number of steps of item
#' `j` (`m_j = n_categories[j] - 1`) and `p_item = 1 - (1 - p_attr)^{m_j}` for
#' the probability that one attribute survives at least one of the `m_j`
#' draws. The number of attributes the item measures is
#' \deqn{n_j \sim \mathrm{Binomial}(K, p_{item}), \quad n_j \ge m_j,}
#' redrawn until the constraint holds; the item then receives `n_j` distinct
#' attributes chosen uniformly without replacement and partitioned uniformly
#' at random into `m_j` non-empty steps. Every attribute is therefore measured
#' with probability at least `p_item`, no step is empty, and two steps of one
#' item never share an attribute -- the restriction of the paper's simulation
#' design.
#'
#' \strong{The unrestricted design.} Every step is filled on its own,
#' \deqn{q_{jh} \sim \mathrm{Bernoulli}(p_{attr})^{K}, \quad q_{jh} \ne 0,}
#' so the number of attributes per step is `Binomial(K, p_attr)` and steps of
#' the same item may overlap or repeat. This is the control condition in which
#' the steps of an item carry redundant attribute information.
#'
#' \strong{Why the fallback count matters.} Rejection sampling is cheap only
#' while the target is reachable. The per-item success probability is
#' `P(Binomial(K, p_item) >= m_j)`, which collapses as `m_j` approaches `K`:
#' with the default `p_attr = 0.2` and `K = 2` it is only `0.36^2 = 0.1296`,
#' so ten attempts fail for about one two-step item in four (0.25 in practice)
#' and the fallback quietly replaces the intended distribution --
#' every fallback item then measures exactly `m_j` attributes, which correlates
#' the affected items. `attr(Qc, "n_fallback")` is the diagnostic; a non-zero
#' value should be reported, and the usual remedy is a larger `p_attr`, a
#' larger `max_attempts` or a larger `K`.
#'
#' \strong{Cost and side effects.} Storage is negligible (600 rows for
#' `J = 300` three-category items) and construction takes about 0.03 s for
#' `J = 300, K = 5`. Random numbers are consumed, and a non-`NULL` `seed`
#' resets the global RNG state through [set.seed()].
#'
#' \strong{Errors.} Generation stops when
#' \itemize{
#'   \item `J`, `K` or `max_attempts` is not a positive integer;
#'   \item `p_attr` is not a scalar strictly inside `(0, 1)`;
#'   \item an item needs more steps than there are `K` attributes and
#'     `restricted = TRUE`;
#'   \item `n_categories` is neither a length-1 nor a length-`J` numeric
#'     vector, mixes item ranges with item counts, has an unparsable,
#'     overlapping, out-of-bounds or incomplete range, contains a category
#'     count below 2, or its item counts do not sum to `J`.
#' }
#'
#' @references
#' Li, J., Zheng, H., Kang, C., & Zeng, L. (2023). An efficient non-parametric
#' item selection method for polytomous scoring CD-CAT. \emph{CE-JEME}, 4(4),
#' Article 5. \doi{10.59863/INDP7038}
#'
#' @seealso [npoly_gen_data()] to simulate responses from the result;
#'   [npoly_bank()] to turn it into a bank; [cdcat_patterns()] for the
#'   attribute pattern order used everywhere downstream; [npoly_bank_details()]
#'   for a per-item summary of a bank built this way.
#' @family npoly generate
#'
#' @examples
#' ## ---- 1) the smallest useful Qc: 3 items, 2 attributes, 3 categories each
#' Qc <- npoly_gen_Qc(J = 3, K = 2, p_attr = 0.5, seed = 1)
#' Qc
#' dim(Qc)                  # 6 x 4 = 3 items x 2 steps, 2 ids + 2 attributes
#' colnames(Qc)             # "item" "cat" "A1" "A2"
#' table(Qc[, 1])           # 2 steps per item, i.e. 3 categories
#' rowSums(Qc[, -(1:2)])    # every step measures at least one attribute
#' attr(Qc, "n_fallback")   # 0: no item needed the fallback here
#'
#' ## ---- 2) mixed 2-, 3- and 4-category items, then straight into a bank
#' Qc2 <- npoly_gen_Qc(J = 120, K = 5, p_attr = 0.4, seed = 2,
#'                     n_categories = c("1:40" = 2, "41:80" = 3, "81:120" = 4))
#' steps <- as.vector(table(Qc2[, 1]))   # steps per item = categories - 1
#' unique(steps)            # 1 2 3
#' table(steps)             # 40 items of each size
#' bank <- npoly_bank(Qc2)
#' bank
#' bank$max_score[1:3]      # 1 1 1: the first 40 items are dichotomous
#' dim(bank$eta_c[[81]])    # 3 x 32: first 4-category item, 3 steps, 2^5
#'
#' ## ---- 3) edge cases: the validator refuses what the design cannot host
#' ## a 3-step item needs 3 disjoint non-empty steps, so K = 2 cannot host it
#' tryCatch(npoly_gen_Qc(J = 1, K = 2, n_categories = c("4" = 1)),
#'          error = function(e) conditionMessage(e))
#' ## item ranges must cover 1..J exactly, not only part of it
#' tryCatch(npoly_gen_Qc(J = 10, K = 4, n_categories = c("1:5" = 2)),
#'          error = function(e) conditionMessage(e))
#' ## p_attr is a probability strictly inside (0, 1)
#' tryCatch(npoly_gen_Qc(J = 2, K = 3, p_attr = 1),
#'          error = function(e) conditionMessage(e))
#' @export
npoly_gen_Qc <- function(J, K, p_attr = 0.2, restricted = TRUE,
                         max_attempts = 10L, n_categories = NULL, seed = NULL) {
  J <- .npoly_count(J, "J")
  K <- .npoly_count(K, "K")
  if (!is.numeric(p_attr) || length(p_attr) != 1L || p_attr <= 0 || p_attr >= 1) {
    .cdcat_abort("`p_attr` must be in (0, 1).")
  }
  max_attempts <- .npoly_count(max_attempts, "max_attempts")
  if (!is.null(seed)) set.seed(seed)

  ncat  <- .npoly_expand_ncat(J, n_categories)
  steps <- ncat - 1L

  ## restricted: every step has at least 1 attribute and steps are disjoint, so steps cannot exceed attributes
  if (restricted && any(steps > K)) {
    bad <- which(steps > K)[1]
    .cdcat_abort("Item ", bad, " needs ", steps[bad], " steps but only ", K,
                 " attributes exist; restricted designs require disjoint non-empty ",
                 "steps, so the number of steps cannot exceed the number of attributes.")
  }

  out <- NULL
  n_fb <- 0L
  for (j in seq_len(J)) {
    dr <- .npoly_draw_qc(steps[j], K, p_attr, restricted, max_attempts)
    if (dr$fallback) n_fb <- n_fb + 1L
    out <- rbind(out, cbind(j, seq_len(steps[j]), dr$q))
  }
  colnames(out) <- c("item", "cat", paste0("A", seq_len(K)))
  storage.mode(out) <- "integer"
  ## number of items built by the fallback, useful for diagnosing distribution drift
  attr(out, "n_fallback") <- n_fb
  out
}


#' Simulate polytomous responses from a sequential CDM
#'
#' Draws one attribute profile per simulee and then one polytomous response per
#' item under the sequential model, in which an item is scored `0..m_j` by the
#' number of consecutive steps the person completes. Generation is delegated to
#' [GDINA::simGDINA()] with `sequential = TRUE`, so no item parameter is
#' estimated here: exactly one of `gs.parm`, `delta.parm` and `catprob.parm`
#' must be supplied, and all three are indexed by *step* (one entry per row of
#' `Qc`), never by item -- the most common mistake with this function. The
#' returned `irp` uses the same sequential ideal scores as [npoly_bank()], so
#' simulated data and bank line up item by item. Works in the npoly framework
#' and needs no calibration.
#'
#' @param Qc Category-level Q-matrix, as built by [npoly_gen_Qc()]: a numeric
#'   matrix with one row per (item, step) pair and `K + 2` columns (item id,
#'   step id, then one 0/1 column per attribute). Rows may come in any order
#'   and are sorted by (item, step) internally. Item ids must be exactly
#'   `1..J`, step ids exactly `1..S_j`, every row needs at least one 1, and
#'   `NA` is rejected. The matrix must describe at least 2 items, because GDINA
#'   drops a dimension for a single-item `Q`; the call is refused up front with
#'   an explanation instead.
#' @param N Number of simulees. A single positive integer, default `500`.
#'   `N = 1` is allowed -- two examinees are generated internally and row 1 is
#'   kept, because GDINA otherwise drops a dimension when sampling attributes
#'   -- and then `dat` and `attribute` have one row each. When `attribute` is
#'   supplied it must have exactly `N` rows.
#' @param model CDM name passed to GDINA, default `"GDINA"`; `"DINA"`,
#'   `"DINO"`, `"ACDM"`, `"LLM"` and `"RRUM"` are accepted as well, and a
#'   vector sets the model step by step (GDINA matches it to the rows of `Qc`
#'   and recycles a shorter vector, so give one element per step). For `"DINA"`
#'   a step has exactly two completion probabilities, `g` when its attributes
#'   are not all mastered and `1 - s` when they are; `"DINO"` treats the step
#'   as mastered when at least one of its attributes is mastered. The name is
#'   not checked here: GDINA does raise an error for an unknown model, but its
#'   message is not informative, so check the spelling yourself.
#' @param gs.parm Guessing and slipping parameters, the form used by `"DINA"`
#'   and `"DINO"`. A `sum(S_j) x 2` numeric matrix or data frame whose columns
#'   are `g` and `s`, or a length-2 numeric vector `c(g, s)` recycled to every
#'   step. One row per (item, step), never one row per item; entries must lie
#'   in `[0, 1]`. Exactly one of `gs.parm`, `delta.parm` and `catprob.parm`
#'   may be given. With this form `gs.args` is forwarded to GDINA.
#' @param delta.parm Delta parameters, the low-level form. A list of length
#'   `sum(S_j)`; element `s` is the numeric vector of delta parameters of step
#'   `s`, of length `2^K_s` (`2` per step under `"DINA"`). Elements are coerced
#'   to numeric and passed through, so GDINA is the one that checks whether the
#'   implied probabilities stay inside `[0, 1]`; prefer `catprob.parm` when you
#'   want to state probabilities directly.
#' @param catprob.parm Completion probabilities, the most transparent form. A
#'   list of length `sum(S_j)`; element `s` holds `2^K_s` probabilities, one
#'   per pattern of the attributes that step `s` measures, in the row order of
#'   [cdcat_patterns()] applied to those attributes. Values must be in `[0, 1]`
#'   with no `NA`, and each element must have exactly `2^K_s` entries;
#'   otherwise an error names the step and the length it expected.
#' @param gs.args List of options forwarded to GDINA and used only with
#'   `gs.parm`. Default `list(type = "random", mono.constraint = TRUE)`:
#'   `type = "random"` draws the delta parameters of `"GDINA"`, `"ACDM"`,
#'   `"LLM"` and `"RRUM"` at random, so the `g` and `s` you supply do not pin
#'   down `p_step` for those models; `type = "equal"` gives every attribute of
#'   a step the same weight, on the scale that model uses; `mono.constraint`
#'   enforces monotonicity for `"GDINA"`. Ignored when `delta.parm` or
#'   `catprob.parm` is given.
#' @param att.dist Attribute distribution, one of `"uniform"` (default),
#'   `"higher.order"`, `"mvnorm"` or `"categorical"`. `"uniform"` draws every
#'   pattern with probability `1 / 2^K`; the other alternatives read
#'   `higher.order.parm`, `mvnorm.parm` and `att.prior` respectively, where
#'   `att.prior` -- a vector of `2^K` pattern probabilities in
#'   [cdcat_patterns()] order, required by `"categorical"` -- is passed through
#'   `...`. Ignored when `attribute` is supplied.
#' @param higher.order.parm Parameters of the higher-order model, used when
#'   `att.dist = "higher.order"`. A list with `theta`, a numeric vector of
#'   length `N` holding one higher-order ability per simulee, and `lambda`, a
#'   `K x 2` matrix whose first column holds the slopes and whose second column
#'   holds the intercepts. The default `list(theta = NULL, lambda = NULL)` is
#'   only a placeholder. Since `N = 1` is simulated with two examinees
#'   internally, this distribution needs `N >= 2`.
#' @param mvnorm.parm Parameters of the multivariate normal attribute
#'   distribution, used when `att.dist = "mvnorm"`. A list with `mean` (length
#'   `K`), `sigma` (a `K x K` positive-definite covariance matrix) and
#'   `cutoffs` (length `K`); attribute `k` is 1 when the corresponding normal
#'   variate exceeds `cutoffs[k]`. The default `list(mean = NULL, sigma = NULL,
#'   cutoffs = NULL)` is only a placeholder.
#' @param attribute True attribute patterns supplied directly, an `N x K` 0/1
#'   matrix. When it is given, `att.dist` and its parameters are ignored and
#'   the returned `attribute` is this matrix, with column names `A1..AK`; the
#'   responses are still drawn from the item parameters. Handy for a fixed
#'   evaluation grid or for reproducing a published simulation design.
#' @param ... Further arguments passed unchanged to [GDINA::simGDINA()], for
#'   example `att.prior` or `item.names`. Do not repeat an argument this
#'   function already sets (`N`, `Q`, `model`, `sequential`, `att.dist`,
#'   `higher.order.parm`, `mvnorm.parm`, `attribute`): passing it twice raises
#'   `formal argument "N" matched by multiple actual arguments`.
#' @param seed Random seed, default `NULL`. `NULL` leaves the current RNG state
#'   untouched; a single integer is passed to [set.seed()] before the GDINA
#'   call, which reproduces the attribute draw and the responses together.
#'   Random numbers that feed `theta` or `att.prior` must be drawn by the
#'   caller, before the call.
#'
#' @return A list with elements:
#'   \describe{
#'     \item{`dat`}{`N x J` integer matrix of responses without column names;
#'       row `i` is examinee `i`, column `j` is item `j`, and entries run from
#'       0 to `m_j`, the number of steps of that item.}
#'     \item{`attribute`}{`N x K` numeric 0/1 matrix with column names
#'       `A1..AK`; row `i` is the true pattern of examinee `i`.}
#'     \item{`irp`}{`J x 2^K` integer matrix of sequential ideal scores; row
#'       `j`, column `a` gives the score of pattern `a` on item `j`. It is
#'       identical to `npoly_bank(Qc)$irp`, so a bank built from the same `Qc`
#'       matches the data.}
#'     \item{`p_step`}{`sum(S_j) x 2^K` numeric matrix: row `s` is step `s`
#'       (in the row order of `Qc`) and column `a` is
#'       `P(Y_s = 1 | alpha_a)`, the true completion probability of that step
#'       for that pattern. Under `catprob.parm` it reproduces the input, spread
#'       from `2^K_s` to `2^K` columns.}
#'     \item{`fit`}{the raw `simGDINA` object returned by GDINA, including its
#'       reduced-pattern `catprob.parm` and `delta.parm`; read it when you need
#'       something this function does not surface.}
#'   }
#'   `dat` and `attribute` are truncated to `N` rows when `N = 1` forced an
#'   internal simulation of two examinees.
#'
#' @details
#' \strong{The sequential model.} Item `j` has `m_j` steps and step `h` is
#' either completed (`Y_{ijh} = 1`) or not. The observed score counts the steps
#' completed before the first failure,
#' \deqn{X_{ij} = \sum_{h=1}^{m_j} \prod_{b=1}^{h} Y_{ijb} \in
#'   \{0, \ldots, m_j\},}
#' so `X_ij >= h` exactly when the first `h` steps are all completed. Under
#' `"DINA"` the completion probability of step `h` depends only on that step's
#' conjunctive ideal response,
#' \deqn{P(Y_{ijh} = 1 \mid \alpha) = g_{jh} +
#'   (1 - s_{jh} - g_{jh}) \eta^{(c)}_{jh}(\alpha),}
#' where `eta^(c) = 1` when every attribute measured by step `h` is mastered;
#' `"DINO"` substitutes the disjunctive indicator (at least one attribute).
#' `catprob.parm` replaces the two-parameter form by a free probability for
#' every reduced pattern, and `p_step` reports the probabilities actually used,
#' \deqn{p_{sa} = P(Y_{is} = 1 \mid \alpha = \alpha_a).}
#'
#' \strong{Step indexing.} All three parameter forms carry one entry per (item,
#' step) row of `Qc`, not one per item: a 3-category item contributes two
#' entries, and a length-`J` vector is rejected whenever `sum(S_j) != J`.
#' `p_step` follows the same row order.
#'
#' \strong{Differences from calling `GDINA::simGDINA()` yourself.} Three
#' behaviors are added on top of GDINA:
#' \itemize{
#'   \item the parameter forms are validated first, so a mis-shaped `gs.parm`
#'     or a wrong-length `catprob.parm` element is reported in terms of steps
#'     and items, not as an internal GDINA error;
#'   \item `N = 1` is simulated as two examinees and then truncated, because
#'     GDINA drops a dimension when it samples attributes for a single
#'     examinee, so `higher.order.parm` cannot be used then;
#'   \item a single-item `Qc` is refused up front, because GDINA's input check
#'     collapses a dimension and its own error ("must be an array of at least
#'     two dimensions") hides the cause.
#' }
#'
#' \strong{Cost.} Generation is linear in `N * sum(S_j) * 2^K`; with `N = 500`,
#' `J = 30`, `K = 5` and two steps per item the call takes about 0.4 s and
#' `p_step` is `60 x 32` doubles.
#'
#' \strong{Errors.} The call stops when
#' \itemize{
#'   \item none, or more than one, of `gs.parm`, `delta.parm` and
#'     `catprob.parm` is given;
#'   \item `gs.parm` has the wrong number of rows or columns, or an entry
#'     outside `[0, 1]`;
#'   \item a `catprob.parm` element has the wrong length, contains `NA` or
#'     leaves `[0, 1]`;
#'   \item `N` is not a positive integer, or disagrees with `nrow(attribute)`;
#'   \item `Qc` is malformed, a step has no attribute, or `Qc` holds fewer than
#'     two items.
#' }
#'
#' @references
#' de la Torre, J. (2011). The generalized DINA model framework.
#' \emph{Psychometrika}, 76, 179--199.
#'
#' Li, J., Zheng, H., Kang, C., & Zeng, L. (2023). An efficient non-parametric
#' item selection method for polytomous scoring CD-CAT. \emph{CE-JEME}, 4(4),
#' Article 5. \doi{10.59863/INDP7038}
#'
#' Ma, W., & de la Torre, J. (2016). A sequential cognitive diagnosis model for
#' polytomous responses. \emph{British Journal of Mathematical and Statistical
#' Psychology}, 69, 253--275.
#'
#' Ma, W., & de la Torre, J. (2020). GDINA: An R package for cognitive
#' diagnosis modeling. \emph{Journal of Statistical Software}, 93(14), 1--26.
#' \doi{10.18637/jss.v093.i14}
#'
#' @seealso [npoly_gen_Qc()] for the Q-matrix this function consumes;
#'   [npoly_bank()] for the bank side of the same ideal scores;
#'   [npoly_calibrate()] to estimate the weights of the weighted ideal
#'   response from such data; [npoly_run()] to run a CAT on it.
#' @family npoly generate
#'
#' @examples
#' ## ---- 1) minimal: 3 items, 2 attributes, one g and s for every step
#' Qc <- npoly_gen_Qc(J = 3, K = 2, seed = 1)
#' d  <- npoly_gen_data(Qc, N = 200, model = "DINA",
#'                      gs.parm = c(0.15, 0.15), seed = 2)
#' dim(d$dat)                     # 200 x 3
#' colMeans(d$attribute)          # near 0.5: uniform attributes by default
#' range(d$dat)                   # 0..2: three categories, two steps
#' round(sort(unique(d$p_step[1, ])), 2)   # 0.15 0.85: only two values
#' identical(unname(npoly_bank(Qc)$irp), unname(d$irp))   # TRUE
#'
#' ## ---- 2) free per-step probabilities, and two correlated designs
#' cp <- lapply(seq_len(nrow(Qc)), function(s) {
#'   Kj <- sum(Qc[s, -(1:2)])          # attributes measured by this step
#'   seq(0.1, 0.9, length.out = 2^Kj)  # one probability per pattern
#' })
#' d2 <- npoly_gen_data(Qc, N = 300, model = "GDINA", catprob.parm = cp,
#'                      seed = 3)
#' round(d2$p_step[1, ], 3)     # cp[[1]] spread over the 2^K patterns
#'
#' ## higher-order attributes: slopes in column 1, intercepts in column 2
#' set.seed(4)
#' hop <- list(theta = stats::rnorm(300),
#'             lambda = matrix(c(1.5, 1.2, -0.2, -0.1), 2, 2))
#' d3 <- npoly_gen_data(Qc, N = 300, model = "GDINA", catprob.parm = cp,
#'                      att.dist = "higher.order",
#'                      higher.order.parm = hop, seed = 5)
#' stats::cor(d3$attribute)[1, 2]   # about 0.14: theta is shared
#'
#' ## the same idea through a multivariate normal with a 0.6 correlation
#' mnp <- list(mean = c(0, 0), sigma = matrix(c(1, 0.6, 0.6, 1), 2, 2),
#'             cutoffs = c(0, 0))
#' d4 <- npoly_gen_data(Qc, N = 300, model = "GDINA", catprob.parm = cp,
#'                      att.dist = "mvnorm", mvnorm.parm = mnp, seed = 6)
#' stats::cor(d4$attribute)[1, 2]   # about 0.4
#'
#' ## ---- 3) edge cases: one simulee, a fixed grid, and two hard errors
#' ## N = 1: two examinees are drawn internally, row 1 is kept
#' d5 <- npoly_gen_data(Qc, N = 1, model = "DINA", gs.parm = c(0.15, 0.15),
#'                      seed = 7)
#' dim(d5$dat)                    # 1 x 3
#'
#' ## supply the true patterns yourself; att.dist is then ignored
#' att <- matrix(c(0, 0, 1, 0, 0, 1, 1, 1), ncol = 2, byrow = TRUE)
#' d6 <- npoly_gen_data(Qc, N = 4, model = "DINA", gs.parm = c(0.1, 0.1),
#'                      attribute = att, seed = 8)
#' unname(d6$attribute)           # the matrix above
#'
#' \donttest{
#' ## a single-item Qc cannot be simulated through GDINA
#' tryCatch(npoly_gen_data(rbind(c(1, 1, 1, 0)), N = 5, model = "DINA",
#'                         gs.parm = c(0.15, 0.15)),
#'          error = function(e) conditionMessage(e))
#' ## item parameters are mandatory, and only one form may be given
#' tryCatch(npoly_gen_data(Qc, N = 10, model = "DINA"),
#'          error = function(e) conditionMessage(e))
#' }
#' @export
npoly_gen_data <- function(Qc, N = 500, model = "GDINA",
                           gs.parm = NULL, delta.parm = NULL,
                           catprob.parm = NULL,
                           gs.args = list(type = "random",
                                          mono.constraint = TRUE),
                           att.dist = "uniform",
                           higher.order.parm = list(theta = NULL, lambda = NULL),
                           mvnorm.parm = list(mean = NULL, sigma = NULL,
                                              cutoffs = NULL),
                           attribute = NULL, ..., seed = NULL) {
  Qc <- .npoly_check_qc(Qc)
  N  <- .npoly_count(N, "N")
  .npoly_check_parms(gs.parm, delta.parm, catprob.parm)
  ## GDINA::simGDINA's inputcheck drops a dimension for a single-item Q
  ## (rowSums(Q[, -(1:2)]) becomes a vector); give a clear message here,
  ## otherwise it throws "must be an array of at least two dimensions"
  if (length(unique(Qc[, 1L])) < 2L) {
    .cdcat_abort("Data generation needs at least 2 items: ",
                 "GDINA's simGDINA does not support a single-item Qc. ",
                 "To get a single-item bank, generate 2 items and keep one column.")
  }
  if (!is.null(seed)) set.seed(seed)
  ## with N = 1 GDINA drops a dimension when sampling attributes (att.Prob becomes a vector),
  ## so generate with 2 examinees first and keep row 1 afterwards.
  N_sim <- if (N < 2L && is.null(attribute)) 2L else N

  common <- list(N = N_sim, Q = Qc, model = model, att.dist = att.dist,
                 higher.order.parm = higher.order.parm,
                 mvnorm.parm = mvnorm.parm, attribute = attribute,
                 sequential = TRUE, ...)

  sim <- if (!is.null(gs.parm)) {
    do.call(GDINA::simGDINA,
            c(common, list(gs.parm = .npoly_as_gs(gs.parm, nrow(Qc)),
                           gs.args = gs.args)))
  } else if (!is.null(delta.parm)) {
    do.call(GDINA::simGDINA,
            c(common, list(delta.parm = .npoly_as_delta(delta.parm, Qc))))
  } else {
    do.call(GDINA::simGDINA,
            c(common, list(catprob.parm = .npoly_as_catprob(catprob.parm, Qc))))
  }

  dat <- as.matrix(sim$dat)
  storage.mode(dat) <- "integer"
  ## trim `attribute` to N rows as well
  att <- sim$attribute
  if (is.null(dim(att))) att <- matrix(att, nrow = N_sim, ncol = ncol(Qc))
  if (N_sim != N) att <- att[seq_len(N), , drop = FALSE]
  if (N_sim != N) {
    dat <- dat[seq_len(N), , drop = FALSE]
    sim$dat <- dat
  }
  K <- ncol(Qc) - 2L

  list(dat = dat,
       attribute = as.matrix(att),
       irp = .npoly_irp_from_qc(Qc, K),
       p_step = .npoly_pstep_from_sim(sim, Qc, K),
       fit = sim)
}


# -----------------------------------------------------------------------------

#' Exactly one of the three parameter forms must be supplied
#' @noRd
.npoly_check_parms <- function(gs.parm, delta.parm, catprob.parm) {
  n <- (!is.null(gs.parm)) + (!is.null(delta.parm)) + (!is.null(catprob.parm))
  if (n == 0L) {
    .cdcat_abort("Item parameters must be supplied externally: pass one of ",
                 "`gs.parm`, `delta.parm` or `catprob.parm`.")
  }
  if (n > 1L) {
    .cdcat_abort("Supply only one of `gs.parm`, `delta.parm` and ",
                 "`catprob.parm`.")
  }
  invisible(TRUE)
}


#' Coerce `gs.parm` to a `sum S_j x 2` matrix
#' Coerce `gs.parm` to a `n_steps x 2` matrix
#' @noRd
.npoly_as_gs <- function(gs.parm, n_steps) {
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
    .cdcat_abort("`gs.parm` has ", nrow(gs.parm), " rows but must have one row ",
                 "per step (", n_steps, "), not one per item.")
  }
  if (any(gs.parm < 0 | gs.parm > 1)) {
    .cdcat_abort("g and s in `gs.parm` must be in [0, 1].")
  }
  unname(gs.parm)
}


#' Validate `catprob.parm`
#' @noRd
.npoly_as_catprob <- function(catprob.parm, Qc) {
  if (!is.list(catprob.parm) || length(catprob.parm) != nrow(Qc)) {
    .cdcat_abort("`catprob.parm` must be a list of length ", nrow(Qc), ".")
  }
  for (s in seq_len(nrow(Qc))) {
    Kj <- sum(Qc[s, -(1:2)])
    v  <- as.numeric(catprob.parm[[s]])
    if (length(v) != 2^Kj) {
      .cdcat_abort("Step ", s, " (", Kj, " attributes): `catprob` must have ",
                   "length ", 2^Kj, ".")
    }
    if (anyNA(v) || any(v < 0 | v > 1)) {
      .cdcat_abort("Step ", s, ": `catprob` must be in [0, 1].")
    }
  }
  lapply(catprob.parm, function(v) as.numeric(v))
}


#' Validate `delta.parm`
#' @noRd
.npoly_as_delta <- function(delta.parm, Qc) {
  if (!is.list(delta.parm)) {
    .cdcat_abort("`delta.parm` must be a list (one vector per step).")
  }
  if (length(delta.parm) != nrow(Qc)) {
    .cdcat_abort("`delta.parm` has length ", length(delta.parm),
                 " but must equal the number of steps (", nrow(Qc), ").")
  }
  lapply(delta.parm, function(v) as.numeric(v))
}


#' Step-level completion probabilities from the simulation object
#'
#' Spread the `2^Kj` probabilities of every step over the full `2^K` pattern space.
#' @noRd
.npoly_pstep_from_sim <- function(sim, Qc, K) {
  S <- sim$catprob.parm
  if (is.null(S)) {
    .cdcat_abort("The GDINA simulation object carries no `catprob.parm`.")
  }
  pats <- cdcat_patterns(K)
  n_st <- nrow(Qc)
  out  <- matrix(0, n_st, nrow(pats))
  for (idx in seq_len(n_st)) {
    need <- which(Qc[idx, -(1:2)] == 1)
    Kj   <- length(need)
    v    <- as.numeric(S[[idx]])
    sub  <- cdcat_patterns(Kj)
    keys <- apply(sub, 1L, paste0, collapse = "")
    fk   <- apply(pats[, need, drop = FALSE], 1L, paste0, collapse = "")
    out[idx, ] <- v[match(fk, keys)]
  }
  out
}

#' Expand `n_categories` into one category count per item
#'
#'
#' 1. **Item ranges** (names contain `:`, values are category counts): `c("1:50" = 2, "51:100" = 3)`
#'    meaning items 1-50 have 2 categories and items 51-100 have 3; the ranges must exactly cover `1..J` without overlap.
#' 2. **Item counts** (names are category counts, values are item counts): `c("2" = 10, "3" = 20)`
#'
#' @noRd
.npoly_expand_ncat <- function(J, n_categories) {
  if (is.null(n_categories)) return(rep(3L, J))

  ## ---- Form 0: an integer vector of length J (or 1) given directly; hardest to get wrong ----
  if (is.numeric(n_categories) && is.null(names(n_categories))) {
    v <- suppressWarnings(as.integer(n_categories))
    if (anyNA(v)) {
      .cdcat_abort("`n_categories` must be integers.")
    }
    if (length(v) == 1L) v <- rep(v, J)
    if (length(v) != J) {
      .cdcat_abort("`n_categories` must have length 1 or J (", J, "), not ",
                   length(v), ".")
    }
    if (any(v < 2L)) {
      i <- which(v < 2L)[1]
      .cdcat_abort("Item ", i, " has ", v[i], " categories; the number of ",
                   "categories must be at least 2 (a 0/1 item has 2).")
    }
    return(v)
  }

  if (!is.numeric(n_categories) || is.null(names(n_categories))) {
    .cdcat_abort("`n_categories` accepts three forms: an integer vector of ",
                 "length J; item ranges c(\"1:50\" = 2, \"51:100\" = 3); or ",
                 "item counts c(\"2\" = 10, \"3\" = 20).")
  }
  nms  <- names(n_categories)
  vals <- suppressWarnings(as.integer(n_categories))
  if (anyNA(vals)) {
    .cdcat_abort("The values of `n_categories` must be integers.")
  }

  is_range <- grepl(":", nms, fixed = TRUE)
  if (any(is_range) && !all(is_range)) {
    .cdcat_abort("`n_categories` cannot mix item ranges (names containing `:`) ",
                 "with item counts (names are category counts).")
  }

  ## ---- Form 1: names are item ranges, values are category counts ----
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
                     "; ranges must lie within 1..", J, " and satisfy lo <= hi.")
      }
      if (vals[i] < 2L) {
        .cdcat_abort("`", nms[i], "` has ", vals[i], " categories; the number of ",
                     "categories must be at least 2 (a 0/1 item has 2).")
      }
      idx <- lo:hi
      if (any(!is.na(out[idx]))) {
        .cdcat_abort("Item range `", nms[i], "` overlaps an earlier range.")
      }
      out[idx] <- vals[i]
    }
    if (anyNA(out)) {
      miss <- which(is.na(out))
      .cdcat_abort("Item ranges do not cover all items; missing ",
                   paste(utils::head(miss, 5L), collapse = ", "),
                   if (length(miss) > 5L) " ..." else "", ".")
    }
    return(out)
  }

  ## ---- Form 2: names are category counts, values are item counts ----
  ncat  <- suppressWarnings(as.integer(nms))
  count <- vals
  if (anyNA(ncat)) {
    .cdcat_abort("The names of `n_categories` must be integers (category counts) ",
                 "or \"lo:hi\" ranges.")
  }
  if (any(ncat < 2L)) {
    bad <- which(ncat < 2L)[1]
    .cdcat_abort("Category count `", nms[bad], "` is ", ncat[bad],
                 "; the number of categories must be at least 2 (a 0/1 item has 2).")
  }
  if (sum(count) != J) {
    .cdcat_abort("The counts in `n_categories` sum to ", sum(count),
                 " but must equal J (", J, "); here names are category counts and ",
                 "values are item counts. To specify items directly, use a ",
                 "length-J vector or \"1:50\" ranges.")
  }
  rep(ncat, count)
}


#' Draw the Qc of one item
#'
#' `restricted = TRUE`: the attribute set of the item is **partitioned** across the steps --
#'   each attribute belongs to at most one step (steps never overlap) and every step has at least 1 attribute.
#' `restricted = FALSE`: every step is drawn independently, so overlap and repetition are allowed.
#' @noRd
.npoly_draw_qc <- function(m, K, p_attr, restricted, max_attempts) {
  if (!restricted) {
    ## independent draws per step: overlap allowed
    for (attempt in seq_len(max_attempts)) {
      q <- matrix(stats::rbinom(m * K, 1L, p_attr), m, K)
      if (all(rowSums(q) >= 1L)) return(list(q = q, fallback = FALSE))
    }
    q <- matrix(stats::rbinom(m * K, 1L, p_attr), m, K)
    for (b in seq_len(m)) {
      if (sum(q[b, ]) == 0L) q[b, sample.int(K, 1L)] <- 1L
    }
    return(list(q = q, fallback = TRUE))
  }

  ## restricted: first decide how many attributes the item measures, then split them randomly into m steps
  ##   probability that attribute a is picked by "some step" = 1 - (1 - p_attr)^m
  p_item <- 1 - (1 - p_attr)^m
  n_attr <- NA_integer_
  for (attempt in seq_len(max_attempts)) {
    cand <- stats::rbinom(1L, K, p_item)
    if (cand >= m) { n_attr <- as.integer(cand); break }
  }
  fallback <- is.na(n_attr)
  if (fallback) {
    ## fallback: exactly 1 attribute per step (the paper's classic restricted design)
    n_attr <- m
  }
  S   <- sample.int(K, n_attr)
  grp <- .npoly_partition(n_attr, m)
  q <- matrix(0L, m, K)
  for (i in seq_len(n_attr)) q[grp[i], S[i]] <- 1L
  list(q = q, fallback = fallback)
}


#' Randomly split `n` elements into `m` non-empty groups
#'
#' Returns a group index vector of length `n` (1..m).
#' @noRd
.npoly_partition <- function(n, m) {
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


#' Sequential ideal scores from Qc
#' @noRd
.npoly_irp_from_qc <- function(Qc, K) {
  ks <- cdcat_patterns(K)
  J  <- length(unique(Qc[, 1L]))
  out <- matrix(0L, J, nrow(ks))
  for (j in seq_len(J)) {
    rows <- which(Qc[, 1L] == j)
    for (a in seq_len(nrow(ks))) {
      b <- 0L
      for (h in rows) {
        need <- which(Qc[h, -(1:2)] == 1)
        if (length(need) && all(ks[a, need] == 1L)) b <- b + 1L else break
      }
      out[j, a] <- b
    }
  }
  out
}


