# =============================================================================
# p01-select.R  --  method registry, index dispatch, pick one item
# -----------------------------------------------------------------------------
# Three layers:
#   p01_methods()        The method table (single source of truth: name, family, default arguments, reference)
#   p01_index()          Method name -> length-J index vector
# Three layers:
#   p01_methods()        the method table (single source of truth: name, family,
#                        required arguments, reference)
#   p01_index()          method name -> index vector of length J
#   p01_select()         index vector -> one item number (handles the candidate
#                        set, -Inf and ties)
#
# Why a registry: adding a method only touches p01_methods() and the corresponding p01_sel_*(), so the main loop, validation and docs stay unchanged.
# Why a registry: adding a method only touches p01_methods() and the matching
# p01_sel_*(); the main loop, validation and documentation stay as they are.
# When a method name is wrong, p01_index() lists every available method.
# =============================================================================


#' Bank plus current state (administration context)
#'
#' Methods that need "what has been answered and how often items were exposed"
#' read it from here instead of taking extra arguments.
#'
#' @param bank An item bank.
#' @param administered Item IDs this examinee has answered.
#' @param responses Responses of this examinee, aligned one-to-one with `administered`.
#' @param exposed Cumulative administration counts of every item in the bank (across examinees).
#' @param n_done Number of examinees who have finished.
#' @param t Number of items this examinee has answered.
#' @param max_len Maximum test length.
#' @return A list.
#' @param bank Bank.
#' @param administered Items answered by this examinee.
#' @param responses Responses of this examinee, aligned with `administered`.
#' @param exposed Cumulative administration counts per item (across examinees).
#' @param n_done Number of finished examinees.
#' @param t Items answered by this examinee.
#' @param max_len Test-length cap.
#' @return A list.
#' @noRd
.p01_ctx <- function(bank, administered = integer(0),
                     responses = integer(0), exposed = NULL,
                     n_done = 0L, t = 0L, max_len = 20L) {
  list(administered = administered,
       responses    = responses,
       exposed      = exposed %||% rep(0L, bank$J),
       n_done       = as.integer(n_done),
       t            = as.integer(t),
       max_len      = as.integer(max_len))
}


#' List the dichotomous parametric item selection methods
#'
#' Returns the registry of the ten item selection methods, one row per method:
#' its family, the part of the bank it reads, the arguments that the researcher
#' must supply, the implementing function and a short provenance label. The
#' table is the single source of truth: [p01_index()] and [p01_select()] look
#' the method up here, and the "unknown method" error message is built from the
#' `method` column, so the order and the spelling of the rows are
#' user-visible. Works in the dichotomous parametric framework; it needs no
#' bank, no data and no random number, and it has no side effects. Three
#' families are distinguished: one baseline, four KL-type indices that read
#' the posterior, and five exposure-controlled indices built on the KL-based
#' GDI. [p01_run()] passes its `selection` argument through the same check.
#'
#' @return A data frame with ten rows, one per method in the fixed order
#'   `random`, `KL`, `PWKL`, `MPWKL`, `GDI`, `MDGDI`, `MLGDI`, `MMGDI`,
#'   `SWDGDI`, `CP_SWDGDI`, and six columns:
#'   \describe{
#'     \item{`method`}{character, the name accepted by [p01_index()] and
#'       [p01_run()], matched exactly (case-sensitive).}
#'     \item{`family`}{character: `"baseline"` for `random`, `"parametric"` for
#'       the four KL-type indices, `"exposure"` for the five indices that
#'       constrain attribute coverage or item exposure.}
#'     \item{`needs`}{character: `"none"` for `random`, `"p1"` for every other
#'       method, meaning that the bank must carry the success probabilities
#'       `p1`.}
#'     \item{`requires`}{character: `""` when the method has no mandatory
#'       argument, `"W"` for `SWDGDI` and `CP_SWDGDI`, whose attribute weights
#'       the researcher must supply in `args$W` of [p01_index()].}
#'     \item{`fun`}{character, the function that computes the index, or
#'       `"(random selection)"` for `random`, which has no index function.}
#'     \item{`reference`}{character, a short provenance label such as
#'       `"Kaplan et al. (2015)"`; a mnemonic, not a full citation.}
#'   }
#'   `stringsAsFactors` is `FALSE` and the row names are `1:10`. Every call
#'   builds a fresh data frame, so editing the result cannot corrupt the cached
#'   copy that [p01_index()] uses.
#'
#' @details
#' The three families answer different questions and are not interchangeable:
#' \itemize{
#'   \item `random` scores every item with 1, so the caller draws one candidate
#'     uniformly. It is the baseline against which the other methods are
#'     compared, not a selection rule of its own.
#'   \item the parametric family (`KL`, `PWKL`, `MPWKL`, `GDI`) reads the
#'     success probabilities `p1` and, for `PWKL`, `MPWKL` and `GDI`, the
#'     posterior; it asks which item separates the plausible attribute patterns
#'     best. The formulas are in [p01_sel_kl()], [p01_sel_pwkl()],
#'     [p01_sel_mpwkl()] and [p01_sel_gdi()].
#'   \item the exposure family (`MDGDI`, `MLGDI`, `MMGDI`, `SWDGDI`,
#'     `CP_SWDGDI`) ranks items by the KL-based GDI and then perturbs the
#'     ranking with attribute-coverage and item-exposure terms; it needs the
#'     Q-matrix on top of `p1`. See [p01_sel_mdgdi()] and [p01_sel_mlgdi()]
#'     for the two limits, [p01_sel_mmgdi()] for the balance factor, and
#'     [p01_sel_swdgdi()] and [p01_sel_cp_swdgdi()] for the weighted pair.
#' }
#' `requires` is descriptive only: this function never inspects a bank or an
#' argument list. The check lives in [p01_index()], which raises
#' "Method 'SWDGDI' requires the argument `W`" before dispatch instead of
#' silently falling back to an unweighted index.
#'
#' The table is static and the package keeps one cached copy, so calling this
#' function is cheap (about 0.4 ms) and the order of the rows is part of the
#' interface: the cache is built once and reused by [p01_index()] and
#' [p01_run()]. The `reference` labels are deliberately short; the two full
#' sources are under References, and the per-method pages carry the equations.
#'
#' @references
#' Li, J., Ma, L., Zeng, P., & Kang, C. (2021). New item selection method
#' accommodating practical constraints in cognitive diagnostic computerized
#' adaptive testing: Maximum deviation and maximum limitation global
#' discrimination indexes. \emph{Frontiers in Psychology}, 12, 619771.
#' \doi{10.3389/fpsyg.2021.619771}
#'
#' Kaplan, M., de la Torre, J., & Barrada, J. R. (2015). New item selection
#' methods for cognitive diagnosis computerized adaptive testing.
#' \emph{Applied Psychological Measurement}.
#' \doi{10.1177/0146621614554650}
#'
#' @seealso [p01_index()] and [p01_select()], which consume this table;
#'   [p01_run()] for the main loop; [p01_bank()] for the object the indices
#'   read.
#' @family p01 selection
#'
#' @examples
#' set.seed(1)
#' ## ---- 1) the registry: ten methods, six columns
#' tab <- p01_methods()
#' tab[, c("method", "family", "requires")]   # one row per method
#' tab$method   # random KL PWKL MPWKL GDI MDGDI MLGDI MMGDI SWDGDI CP_SWDGDI
#' table(tab$family)               # 1 baseline, 4 parametric, 5 exposure
#'
#' ## ---- 2) which methods need what
#' tab$method[tab$needs == "none"]            # "random": no bank content
#' tab$method[tab$requires != ""]             # "SWDGDI" "CP_SWDGDI" need `W`
#' identical(p01_methods(), p01_methods())    # TRUE: static, no side effects
#'
#' ## ---- 3) the table is what p01_index() quotes for a wrong name
#' bank <- p01_gen_bank(K = 2, J = 4, gs.parm = c(0.15, 0.10), seed = 1)
#' tryCatch(p01_index(bank, "NPS", post = rep(0.25, 4), est = c(0, 0)),
#'          error = function(e) conditionMessage(e))
#' @export
p01_methods <- function() {
  data.frame(
    method = c("random", "KL", "PWKL", "MPWKL", "GDI",
               "MDGDI", "MLGDI", "MMGDI", "SWDGDI", "CP_SWDGDI"),
    family = c("baseline", rep("parametric", 4), rep("exposure", 5)),
    needs  = c("none", rep("p1", 9)),
    requires = c("", "", "", "", "", "", "", "", "W", "W"),
    fun    = c("(random selection)", "p01_sel_kl", "p01_sel_pwkl", "p01_sel_mpwkl",
               "p01_sel_gdi", "p01_sel_mdgdi", "p01_sel_mlgdi",
               "p01_sel_mmgdi", "p01_sel_swdgdi", "p01_sel_cp_swdgdi"),
    reference = c(
      "Baseline; no reference",
      "Cheng (2009)",
      "Cheng (2009)",
      "Kaplan et al. (2015)",
      "Kaplan et al. (2015)",
      "Li et al. (2021), Frontiers in Psychology",
      "Li et al. (2021), Frontiers in Psychology",
      "Cheng (2010)",
      "Lin & Chang (2018)",
      "Lin & Chang (2018)"
    ),
    stringsAsFactors = FALSE
  )
}


# The registry is static, but data.frame() costs about 0.4 ms; item selection looks it up at every step, so it is cached.
# The registry is static, but building the data.frame costs ~0.4 ms and it is
# queried on every item selection; cache it.
.p01_registry <- local({
  tbl <- NULL
  function() {
    if (is.null(tbl)) tbl <<- p01_methods()
    tbl
  }
})


#' Validate a method name
#' @param method A method name.
#' @return The validated method name (character scalar).
#' Validate a method name
#' @param method Method name.
#' @return The validated method name (character scalar).
#' @noRd
.p01_check_method <- function(method) {
  if (!is.character(method) || length(method) != 1L) {
    .cdcat_abort("`selection` must be a single method name (a character string).")
  }
  ok <- .p01_registry()$method
  if (!method %in% ok) {
    .cdcat_abort("Unknown item selection method '", method, "'. Available methods: ",
                 paste(ok, collapse = ", "), ".")
  }
  method
}


#' Compute the selection index of every item
#'
#' The vectorised item-selection entry point of the dichotomous parametric
#' module: given the current posterior and attribute estimate it computes the
#' one-step-ahead index of all `J` items under one of the ten methods of
#' [p01_methods()], and returns one score per item so that the caller can
#' administer the maximum. This is the function [p01_run()] evaluates at every
#' step, through [p01_select()]. The four KL-type indices implement the KL
#' family of Li et al. (2021); the five exposure-controlled indices add
#' attribute-coverage and item-exposure terms on top of the KL-based GDI; `GDI`
#' is the posterior variance of Kaplan et al. (2015). Nothing is calibrated, no
#' item is excluded here and no tie is broken: answered items are removed by
#' the caller.
#'
#' @param bank A `p01_bank`, typically from [p01_bank()], [p01_gen_bank()] or
#'   [p01_as_bank()]. It must carry `Q`, `ks`, `p1`, `K`, `J` and the
#'   precomputed log tables `cache`; every bank built by those functions has
#'   them. Any other object, including a bare Q-matrix, raises
#'   "`bank` must be a p01_bank." before any computation.
#' @param method Item selection method: a single character string, one of the
#'   ten names of [p01_methods()]. Names are matched **exactly**, so `"pwkl"`
#'   is an unknown method; `NA` is reported as unknown, and `NULL`, a vector
#'   longer than one or a non-character value raises "`selection` must be a
#'   single method name". An unknown name raises an error that lists all ten
#'   methods in registry order.
#' @param post Pattern posterior: a numeric vector of length \eqn{2^K},
#'   non-negative, in the row order of `bank$ks` (see [cdcat_patterns()]),
#'   typically the value [p01_update()] returned after the last administered
#'   item. `NULL` (default) uses the uniform posterior \eqn{1/2^K}. It is read
#'   by `PWKL`, `MPWKL` and `GDI` only: `KL` and the five exposure methods
#'   score with the point estimate and never touch it, so any object is
#'   accepted for those six. It is not rescaled, so supply weights that sum to
#'   1: `PWKL` and `GDI` use them as given and `MPWKL` renormalizes them
#'   internally. A length different from \eqn{2^K} raises an error from the
#'   methods that read it.
#' @param est Current attribute estimate: a length-`K` numeric vector of 0/1 in
#'   the row order of `bank$ks`, that is one row of the pattern table, as
#'   returned by [p01_estimate()]. It is read by `KL`, `PWKL` and the five
#'   exposure methods; `MPWKL`, `GDI` and `random` ignore it, so `NULL` is
#'   legal for those three. `NULL` is **not** replaced by a default estimate: a
#'   method that needs it fails inside the pattern lookup with
#'   "'data' must be of a vector type, was 'NULL'". A vector of the wrong
#'   length fails with "`alpha` and `ks` must have the same number of columns";
#'   a vector of the right length that is not a row of the table, or that
#'   contains `NA`, fails with "The current estimate is not a row of the
#'   pattern table."
#' @param ctx Administration context, or `NULL` (default) for an empty one. A
#'   list with six fields: `administered` (integer vector, the items this
#'   examinee has answered, in administration order; it fixes the attribute
#'   coverage counts), `responses` (their 0/1 responses, aligned with
#'   `administered`; no index reads it), `exposed` (integer vector of length
#'   `J`, cumulative administration counts across finished examinees),
#'   `n_done` (number of finished examinees), `t` (items answered by the
#'   current examinee) and `max_len` (planned test length). Only the five
#'   exposure methods read it; the KL family and `GDI` ignore it. The default
#'   context has nothing answered, zero exposure, `t = 0` and `max_len = 20`,
#'   and that last value matters for `MLGDI` and `CP_SWDGDI`, whose random
#'   intervals narrow as `t / max_len` grows: a hand-built call with
#'   `ctx = NULL` therefore differs from a run of another length unless the
#'   context is supplied.
#' @param args List of method constants, or `NULL` (treated as `list()`, which
#'   is also the default). Recognized fields, with their defaults: `LB`
#'   (attribute-coverage bound, 3), `rmax` (exposure cap of `MLGDI`, 0.2), `U`
#'   (upper coverage bound, `Inf`), `W` (attribute weights, length `K`, every
#'   element positive; **required** by `SWDGDI` and `CP_SWDGDI`), `devdir`
#'   (`"shortfall"` or `"excess"`, default `"shortfall"`), `r` (target
#'   exposure of `CP_SWDGDI`, 0.2) and `s` (interval shrinkage of
#'   `CP_SWDGDI`, 1.6). Fields the chosen method does not read are ignored,
#'   and so are misspelled fields: `list(lb = 1)` leaves `LB` at 3 instead of
#'   raising. A non-list value fails when a method that reads a constant looks
#'   one up (the KL family and `GDI` never touch `args`, so they accept
#'   anything). A missing or invalid `W` raises a dedicated error that names
#'   the method and the argument.
#'
#' @return A numeric vector of length `J`, unnamed; larger is better. The ten
#'   methods are on different scales, so values are comparable only within one
#'   call and one method.
#'   \describe{
#'     \item{finite, non-negative}{the item is a candidate. `KL` sums \eqn{2^K}
#'       divergences and is typically of order 1 to 10; `PWKL` is `KL / 2^K`
#'       under a uniform posterior; `MDGDI` is `KL` after masking; `MLGDI` is a
#'       random draw around `KL`; `MMGDI` is `KL` times a coverage factor
#'       (positive while no attribute is over-covered); `SWDGDI` lies in
#'       `[0, 1]`; `GDI` lies in `[0, 0.25]`; `CP_SWDGDI` can reach
#'       \eqn{r \times 10^6} because the exposure rate is floored.}
#'     \item{negative}{only `MMGDI`, whose balance factor is not clamped once
#'       an attribute has been covered more than `LB` times; the largest value
#'       is still the preferred item.}
#'     \item{`-Inf`}{only `MDGDI` and `MLGDI`, which exclude items that violate
#'       a coverage or exposure bound; the other eight methods never return
#'       it.}
#'     \item{1 in every entry}{`random`, which gives all items the same score so
#'       that the caller draws uniformly.}
#'   }
#'
#' @details
#' Write \eqn{\hat\alpha} for `est`, \eqn{\pi_c} for element \eqn{c} of
#' `post`, \eqn{p_{jc}} for row \eqn{j}, column \eqn{c} of `bank$p1` (the
#' probability that item \eqn{j} is answered correctly under pattern \eqn{c}),
#' and \eqn{KL_j(\hat\alpha, \alpha_c)} for the directed divergence of item
#' \eqn{j} between the estimate and pattern \eqn{c}:
#' \deqn{KL_j(\hat\alpha, \alpha_c) = \sum_{y=0}^{1}
#'   P_j(y \mid \hat\alpha) \log
#'   \frac{P_j(y \mid \hat\alpha)}{P_j(y \mid \alpha_c)}}
#' The direction is \eqn{KL(\hat\alpha \,\|\, \alpha_c)}: the weights come
#' from the current estimate and the log from the pattern. This is Eq. (7) of
#' Li et al. (2021), and reversing it changes the item ranking. The four
#' KL-type indices are
#' \deqn{KL_j = \sum_{c=1}^{2^K} KL_j(\hat\alpha, \alpha_c)}
#' \deqn{PWKL_j = \sum_{c=1}^{2^K} \pi_c \, KL_j(\hat\alpha, \alpha_c)}
#' \deqn{MPWKL_j = \sum_{m=1}^{2^K} \pi_m \sum_{c=1}^{2^K} \pi_c \,
#'   KL_j(\alpha_m, \alpha_c)}
#' \deqn{GDI_j = \sum_{c=1}^{2^K} \pi_c \, (p_{jc} - \bar p_j)^2, \qquad
#'   \bar p_j = \sum_{c=1}^{2^K} \pi_c \, p_{jc}}
#' `GDI` is the variance form of Kaplan et al. (2015), not the KL-based GDI of
#' the exposure family: the two share a name and nothing else.
#'
#' The exposure family starts from the KL-based GDI, \eqn{G_j = KL_j}, and
#' perturbs it. Write \eqn{u_k} for the number of administered items that
#' measure attribute \eqn{k}, \eqn{c_{jk} = u_k + Q_{jk}} for the coverage of
#' attribute \eqn{k} if item \eqn{j} is chosen, and
#' \eqn{d_j = \max_k c_{jk} - \min_k c_{jk}} for the coverage spread. Then
#' \deqn{MMGDI_j = KL_j \prod_{k:\,Q_{jk}=1} \frac{LB - u_k}{LB}}
#' \deqn{w_j = \sum_k W_k [ \max(LB_k - c_{jk}, 0)
#'   + \max(c_{jk} - U_k, 0) ]}
#' \deqn{SWDGDI_j = \frac{\max_i w_i - w_j}{\max_i w_i - \min_i w_i} \,
#'   \frac{G_j - \min_i G_i}{\max_i G_i - \min_i G_i}}
#' with both ratios set to 1 when their denominator is 0. `MDGDI` keeps
#' \eqn{KL_j} but returns `-Inf` for every item with \eqn{d_j \ge LB};
#' `MLGDI` returns `-Inf` for those items and for items whose running exposure
#' rate reaches `rmax`, and scores the rest by a uniform draw inside an
#' interval that shrinks around \eqn{G_j} as the test grows; `CP_SWDGDI` masks
#' nothing, multiplies `SWDGDI` by the ratio of the target exposure `r` to the
#' running rate (floored at \eqn{10^{-6}}) and mixes two random gates.
#'
#' \strong{Which arguments each family reads.} `KL` reads `est` only; `PWKL`
#' reads both `est` and `post`; `MPWKL` and `GDI` read `post` only; the five
#' exposure methods read `est` and the coverage and exposure fields of `ctx`
#' but never `post`; `random` reads nothing. A consequence worth knowing when
#' debugging: changing `post` cannot move any exposure-family score, and
#' changing `est` cannot move `MPWKL` or `GDI`.
#'
#' \strong{No masking and no tie-breaking.} Every item is scored, including
#' the ones already administered: this function does not know which those are.
#' Removing answered items, restricting the candidates and breaking ties are
#' the caller's job. [p01_select()] does all three, and [p01_run()] passes it
#' the unanswered items.
#'
#' \strong{Random numbers.} `MLGDI` draws one uniform per item and
#' `CP_SWDGDI` two, so those two calls depend on the RNG state; the other
#' eight methods are deterministic and draw nothing. A fixed `set.seed()`
#' reproduces a call, and the main loop draws from the same stream, so
#' interleaving calls changes the numbers that follow.
#'
#' \strong{Cost.} One call is \eqn{O(J \, 2^K)} floating-point work for every
#' method; `CP_SWDGDI` adds \eqn{O(J)} for its gates and the exposure family
#' adds \eqn{O(J K)} for the coverage counts. Memory is one vector of length
#' `J`, because the divergence matrix is already stored in `bank$cache`. On
#' the four-item example a call takes well under a millisecond.
#'
#' \strong{Errors.} The call stops when
#' \itemize{
#'   \item `bank` is not a `p01_bank`;
#'   \item `method` is not one of the ten names of [p01_methods()], or is not a
#'     single string;
#'   \item `SWDGDI` or `CP_SWDGDI` is requested without `args$W`, or `W` is not
#'     a positive vector of length `K`;
#'   \item a method that reads `est` is called with `est = NULL`, a vector of
#'     the wrong length, or a pattern that is not a row of `bank$ks`;
#'   \item a method that reads `post` is called with a vector whose length is
#'     not \eqn{2^K}.
#' }
#'
#' @references
#' Li, J., Ma, L., Zeng, P., & Kang, C. (2021). New item selection method
#' accommodating practical constraints in cognitive diagnostic computerized
#' adaptive testing: Maximum deviation and maximum limitation global
#' discrimination indexes. \emph{Frontiers in Psychology}, 12, 619771.
#' \doi{10.3389/fpsyg.2021.619771}
#'
#' Kaplan, M., de la Torre, J., & Barrada, J. R. (2015). New item selection
#' methods for cognitive diagnosis computerized adaptive testing.
#' \emph{Applied Psychological Measurement}.
#' \doi{10.1177/0146621614554650}
#'
#' @seealso [p01_select()] for the next step, which turns this vector into one
#'   item; [p01_methods()] for the registry; [p01_run()] for the main loop;
#'   [p01_sel_kl()] and [p01_sel_pwkl()] for the KL family;
#'   [p01_sel_gdi()] for the variance form; [p01_sel_swdgdi()] and
#'   [p01_sel_cp_swdgdi()] for the weighted exposure pair;
#'   [p01_estimate()] for `est`; [p01_bank()] for the object read here.
#' @family p01 selection
#'
#' @examples
#' set.seed(1)
#' ## ---- 1) one score per item, for two of the ten methods
#' bank <- p01_gen_bank(K = 2, J = 4, gs.parm = c(0.15, 0.10), seed = 1)
#' post <- rep(1 / nrow(bank$ks), nrow(bank$ks))   # uniform prior
#' est  <- c(0, 0)                                 # one row of bank$ks
#' round(p01_index(bank, "KL", post, est), 4)      # 3.1006 3.1006 2.6943 3.3373
#' round(p01_index(bank, "PWKL", post, est), 4)    # KL / 4: uniform weights
#' p01_index(bank, "random", post, est)            # 1 1 1 1: all items tie
#'
#' ## ---- 2) method constants live in `args`; the SWDGDI pair needs `W`
#' round(p01_index(bank, "GDI", post), 4)          # 0.1406 0.1406 0.1048 0.0889
#' round(p01_index(bank, "MDGDI", post, est, args = list(LB = 1)), 4)
#' ## -Inf -Inf 2.6943 3.3373: items 1 and 2 break the coverage bound
#' round(p01_index(bank, "SWDGDI", post, est, args = list(W = c(1, 1))), 4)
#' tryCatch(p01_index(bank, "SWDGDI", post, est),   # W is required
#'          error = function(e) conditionMessage(e))
#'
#' ## ---- 3) what is read, and what is refused
#' p01_index(bank, "GDI", post)                   # est is ignored: fine
#' tryCatch(p01_index(bank, "KL", post),          # but KL needs an estimate
#'          error = function(e) conditionMessage(e))
#' tryCatch(p01_index(bank, "pwkl", post, est),   # names are case-sensitive
#'          error = function(e) conditionMessage(e))
#' @export
p01_index <- function(bank, method, post = NULL, est = NULL, ctx = NULL,
                      args = list()) {
  bank   <- .p01_bank_of(bank)
  method <- .p01_check_method(method)
  ctx    <- ctx %||% .p01_ctx(bank)
  post   <- post %||% rep(1 / nrow(bank$ks), nrow(bank$ks))
  args   <- args %||% list()

  if (method == "random") return(rep(1, bank$J))

  ## Check the "required arguments" declared in the registry first, so the error
  ## can name the method and the missing argument
  reg <- .p01_registry()
  required <- reg$requires[match(method, reg$method)]
  if (nzchar(required)) {
    for (a in strsplit(required, ",", fixed = TRUE)[[1]]) {
      if (is.null(args[[a]])) {
        .cdcat_abort("Method '", method, "' requires the argument `", a, "`; supply it in `args`",
                     " (see the `requires` column of `p01_methods()`).")
      }
    }
  }

  switch(
    method,
    "KL"     = p01_sel_kl(bank, post, est, ctx),
    "PWKL"   = p01_sel_pwkl(bank, post, est, ctx),
    "MPWKL"  = p01_sel_mpwkl(bank, post, est, ctx),
    "GDI"    = p01_sel_gdi(bank, post, est, ctx),
    "MDGDI"  = p01_sel_mdgdi(bank, post, est, ctx,
                             LB = args$LB %||% 3),
    "MLGDI"  = p01_sel_mlgdi(bank, post, est, ctx,
                             LB = args$LB %||% 3,
                             rmax = args$rmax %||% 0.2),
    "MMGDI"  = p01_sel_mmgdi(bank, post, est, ctx,
                             LB = args$LB %||% 3),
    "SWDGDI" = p01_sel_swdgdi(bank, post, est, ctx,
                              LB = args$LB %||% 3,
                              U = args$U %||% Inf,
                              W = args$W,
                              devdir = args$devdir %||% "shortfall"),
    "CP_SWDGDI" = p01_sel_cp_swdgdi(bank, post, est, ctx,
                                    LB = args$LB %||% 3,
                                    U = args$U %||% Inf,
                                    W = args$W,
                                    devdir = args$devdir %||% "shortfall",
                                    r = args$r %||% 0.2,
                                    s = args$s %||% 1.6),
    .cdcat_abort("Method '", method, "' has no index implementation.")
  )
}


#' Choose the next item from a candidate set
#'
#' Turns the index vector of [p01_index()] into a single item number: it
#' restricts the index to the candidate set, drops the items scored `-Inf`, and
#' returns one of the maxima. It is the function [p01_run()] calls at every
#' step, after removing the items already answered from the candidates. Three
#' cases bypass the index: the method `"random"`, a missing attribute estimate
#' (`est = NULL`, i.e. before the first item), and a candidate set in which
#' every index is `-Inf`; in all three an item is drawn uniformly instead of
#' raising an error, so that a test can never stall. Ties for the maximum are
#' also broken uniformly at random.
#'
#' @inheritParams p01_index
#' @param bank A `p01_bank`, the bank the index is computed on. It is passed to
#'   [p01_index()], which validates it, whenever an index has to be computed;
#'   with `method = "random"` or `est = NULL` no index is computed, but the
#'   default context is still built from `bank$J`.
#' @param method Item selection method: a single string. The literal value
#'   `"random"` (compared as given, case-sensitive) takes the random branch;
#'   every other value is forwarded to [p01_index()], which validates it
#'   against [p01_methods()]. Because the comparison happens before that
#'   validation, an unknown method combined with `est = NULL` silently returns
#'   a random item instead of raising an error.
#' @param args List of method constants, forwarded to [p01_index()]; use
#'   `list()` when there are none. It has no default, so every call must supply
#'   it, positionally (the signature is `(bank, method, args, candidates, ...)`)
#'   or by name. `NULL` is accepted and means the same as `list()`. It is not
#'   validated here; a missing `W` for the two weighted exposure methods raises
#'   from [p01_index()], after the candidate check.
#' @param candidates Items that may be selected: an integer vector of indices,
#'   in the sense of row numbers of `bank$Q`, normally
#'   `setdiff(seq_len(bank$J), administered)`. It must not be empty: an empty
#'   vector raises "No candidate items are available." The entries are **not**
#'   range-checked: an index outside `1..J`, or `NA`, is scored `-Inf` by the
#'   subscript and is therefore never preferred, but it can still be returned
#'   by the random fallback when every candidate is excluded. Duplicates are
#'   harmless. The returned value is one of the entries, and its type follows
#'   the type of `candidates`.
#' @param est Current attribute estimate, or `NULL` (default) when there is
#'   none yet. It is forwarded to [p01_index()] unchanged; `NULL` is not a
#'   neutral value there but the trigger of this function's random branch, so
#'   `est = NULL` means "draw one candidate at random" whatever the method is.
#'   Once the first item has been answered the main loop passes the value of
#'   [p01_estimate()]; a vector of the wrong length, `NA`, or a pattern that
#'   is not a row of `bank$ks` then raises from [p01_index()].
#'
#' @return A single item index: one of the values of `candidates`, with no
#'   attributes, of the same type as `candidates` (integer for `1:J`, double
#'   for `c(2, 3)`). It is a row number of `bank$Q`, that is the item to
#'   administer next, and it is never an item outside the candidate set. Only
#'   the random branches can return an item whose index is not the maximum,
#'   and only when the set of maxima has at least two elements or when every
#'   candidate was excluded.
#'
#' @details
#' The decision order is fixed and matters:
#' \enumerate{
#'   \item an empty `candidates` stops the call with "No candidate items are
#'     available."; this is the only error raised here, everything else is
#'     forwarded from [p01_index()];
#'   \item the context is resolved: `ctx = NULL` is replaced by the empty
#'     context of [p01_index()], which is why `bank$J` is read even in the
#'     random branch;
#'   \item `method == "random"` or `est = NULL` draws one candidate uniformly
#'     and returns; neither the bank content nor `post` is read;
#'   \item otherwise the index of the **whole** bank is computed and restricted
#'     to `candidates`. Every non-finite entry (the `-Inf` of the exposure
#'     rules, and any `NA` produced by an out-of-range index) becomes `-Inf`;
#'   \item if no candidate is finite, one is drawn uniformly, so a test whose
#'     coverage or exposure rules exclude everything still continues;
#'   \item the maximum is taken with `which()` and, when several candidates
#'     tie, one of them is drawn uniformly.
#' }
#' Steps 3 to 6 are the reason a call can consume random numbers even for a
#' deterministic method such as `PWKL`: the tie-break draws once and the
#' fallback draws once. `MLGDI` and `CP_SWDGDI` additionally draw inside
#' [p01_index()], one and two uniforms per item of the whole bank, so the
#' total is one plus those, and the draws do not depend on the size of the
#' candidate set. A fixed seed therefore reproduces a call only when the calls
#' are made in the same order.
#'
#' The random fallback deliberately returns an item that a rule excluded: near
#' the end of a test the coverage bounds can rule out every remaining item, and
#' returning an unconstrained item is preferable to stalling.
#'
#' \strong{Cost.} One [p01_index()] call over all `J` items,
#' \eqn{O(J \, 2^K)}, even when `candidates` holds a single item, plus
#' \eqn{O(1)} for the choice. The function is called once per item and
#' examinee, so the index computation dominates.
#'
#' \strong{Errors.} The call stops when
#' \itemize{
#'   \item `candidates` is empty ("No candidate items are available.");
#'   \item [p01_index()] raises: unknown method, missing `args$W`, invalid
#'     `est`, or a `post` of the wrong length for a method that reads it.
#' }
#'
#' @references
#' Li, J., Ma, L., Zeng, P., & Kang, C. (2021). New item selection method
#' accommodating practical constraints in cognitive diagnostic computerized
#' adaptive testing: Maximum deviation and maximum limitation global
#' discrimination indexes. \emph{Frontiers in Psychology}, 12, 619771.
#' \doi{10.3389/fpsyg.2021.619771}
#'
#' Kaplan, M., de la Torre, J., & Barrada, J. R. (2015). New item selection
#' methods for cognitive diagnosis computerized adaptive testing.
#' \emph{Applied Psychological Measurement}.
#' \doi{10.1177/0146621614554650}
#'
#' @seealso [p01_index()] for the scores this function maximizes;
#'   [p01_index_table()] for the debugging view of one step;
#'   [p01_methods()] for the registry; [p01_estimate()] for `est`;
#'   [p01_run()] for the loop.
#' @family p01 selection
#'
#' @examples
#' ## ---- 1) the best candidate, and a one-item candidate set
#' bank <- p01_gen_bank(K = 2, J = 4, gs.parm = c(0.15, 0.10), seed = 1)
#' post <- rep(1 / nrow(bank$ks), nrow(bank$ks))
#' set.seed(1)
#' p01_select(bank, "PWKL", list(), 1:4, post = post, est = c(0, 0))
#' ## 4: the item with the largest PWKL
#' p01_select(bank, "PWKL", list(), 3L, post = post, est = c(0, 0))
#' ## 3: a single candidate is returned whatever its index
#'
#' ## ---- 2) ties and the two branches that skip the index
#' set.seed(1)
#' p01_select(bank, "PWKL", list(), 1:2, post, c(0, 0))   # 1: items 1 and 2 tie
#' set.seed(4)
#' p01_select(bank, "PWKL", list(), 1:2, post, c(0, 0))   # 2: drawn again
#' set.seed(3)
#' p01_select(bank, "PWKL", list(), 1:3, post)            # no estimate: random
#' set.seed(4)
#' p01_select(bank, "random", list(), 1:2, post, c(0, 0)) # method random
#'
#' ## ---- 3) a refusal, and the random fallback
#' tryCatch(p01_select(bank, "PWKL", list(), integer(0), post, c(0, 0)),
#'          error = function(e) conditionMessage(e))
#' set.seed(4)
#' p01_select(bank, "MDGDI", list(LB = 0), 1:4, post, c(0, 0))
#' ## LB = 0 excludes every item, so one is drawn at random
#'
#' \donttest{
#' ## ---- 4) inside the loop: p01_run() calls this function per item
#' Q  <- p01_gen_Q(K = 3, J = 20, seed = 1)
#' b2 <- p01_gen_bank(Q, model = "DINA", gs.parm = c(0.15, 0.15))
#' d  <- p01_gen_data(Q, N = 30, model = "DINA",
#'                    gs.parm = c(0.15, 0.15), seed = 2)
#' out <- p01_run(b2, d$dat, selection = "PWKL",
#'                termination = p01_stop_fixed(10),
#'                truth = d$attribute, seed = 3)
#' range(out$test_length)                        # 10 10
#' round(p01_indices(out)[c("PMR", "AMR")], 3)   # 0.767 and 0.889
#' }
#' @export
p01_select <- function(bank, method, args, candidates, post = NULL, est = NULL,
                       ctx = NULL) {
  if (!length(candidates)) .cdcat_abort("No candidate items are available.")
  ctx <- ctx %||% .p01_ctx(bank)

  pick_random <- function(x) x[sample.int(length(x), 1L)]

  if (method == "random" || is.null(est)) return(pick_random(candidates))

  idx <- p01_index(bank, method, post, est, ctx, args)[candidates]
  if (!any(is.finite(idx))) return(pick_random(candidates))

  idx[!is.finite(idx)] <- -Inf
  best <- which(idx == max(idx))
  if (length(best) > 1L) best <- best[sample.int(length(best), 1L)]
  candidates[best]
}


#' Tabulate the index, eligibility and choice of every item
#'
#' The debugging view of one selection step: it calls [p01_index()] and
#' [p01_select()] once each and lays the two results side by side, one row per
#' item, so that a surprising choice can be read off directly -- which items
#' were candidates, which were excluded with `-Inf`, what each index was, and
#' which item was finally taken. Works for every method of [p01_methods()] and
#' takes the same arguments as the two functions it calls. It recomputes the
#' index a second time inside [p01_select()], so for the two methods that draw
#' random numbers (`MLGDI`, `CP_SWDGDI`) the `index` column and the `chosen`
#' column come from different draws and need not agree.
#'
#' @inheritParams p01_index
#' @param candidates Items that may be selected: an integer vector of indices
#'   in `1..J`, or `NULL` (default) for all items. It decides the `candidate`
#'   column and is passed to [p01_select()], so `integer(0)` makes the
#'   selection fail and `chosen` is then `NA` in every row. The entries are not
#'   range-checked here or downstream.
#'
#' @return A data frame with `J` rows, one per item in bank order, and five
#'   columns:
#'   \describe{
#'     \item{`item`}{integer, the item index `1..J`; row `i` is item `i`.}
#'     \item{`index`}{numeric, the value returned by [p01_index()] for that
#'       item, e.g. `-Inf` when an exposure rule excludes it.}
#'     \item{`excluded`}{logical, `!is.finite(index)`, that is `TRUE` exactly
#'       for the items an exposure rule dropped.}
#'     \item{`candidate`}{logical, `TRUE` when the item is in `candidates`.}
#'     \item{`chosen`}{logical, `TRUE` in exactly one row, the item that
#'       [p01_select()] returned. It is `NA` in every row when the selection
#'       failed, that is when `candidates` is empty.}
#'   }
#'   `stringsAsFactors` is `FALSE`. The frame has no class and no print
#'   method.
#'
#' @details
#' The two passes are:
#' \enumerate{
#'   \item `idx <- p01_index(bank, method, post, est, ctx, args)`, once, for
#'     the `index` column;
#'   \item the `chosen` column comes from
#'     `p01_select(bank, method, args, candidates, post, est, ctx)`, guarded
#'     by `tryCatch()` so that a failed selection becomes `NA_integer_`
#'     instead of an error.
#' }
#' The second pass recomputes the index of every item, because [p01_select()]
#' does not accept a precomputed vector. The table therefore costs about twice
#' one [p01_index()] call, which is why it is meant for single calls and never
#' for the main loop.
#'
#' \strong{The two randomizing methods.} For `MLGDI` and `CP_SWDGDI` the
#' `index` column is fixed by the first pass while `chosen` is decided by the
#' second, which draws again. The chosen row can then have an `index` below the
#' table's maximum; the fourth example shows exactly that. For every other
#' method the two passes are deterministic and `index[chosen]` is the maximum
#' among the candidates.
#'
#' \strong{What is not guarded.} The `tryCatch()` wraps the selection only: an
#' invalid `bank`, `method`, `est`, `post` or `args` raises from the first
#' [p01_index()] call, before any table exists. The function sets no seed and
#' restores no RNG state.
#'
#' @references
#' Li, J., Ma, L., Zeng, P., & Kang, C. (2021). New item selection method
#' accommodating practical constraints in cognitive diagnostic computerized
#' adaptive testing: Maximum deviation and maximum limitation global
#' discrimination indexes. \emph{Frontiers in Psychology}, 12, 619771.
#' \doi{10.3389/fpsyg.2021.619771}
#'
#' Kaplan, M., de la Torre, J., & Barrada, J. R. (2015). New item selection
#' methods for cognitive diagnosis computerized adaptive testing.
#' \emph{Applied Psychological Measurement}.
#' \doi{10.1177/0146621614554650}
#'
#' @seealso [p01_index()] for the `index` column, [p01_select()] for the
#'   `chosen` column, [p01_methods()] for the registry, [p01_run()] for the
#'   loop this function is meant to debug.
#' @family p01 selection
#'
#' @examples
#' ## ---- 1) the table of one call
#' bank <- p01_gen_bank(K = 2, J = 4, gs.parm = c(0.15, 0.10), seed = 1)
#' post <- rep(1 / nrow(bank$ks), nrow(bank$ks))
#' set.seed(1)
#' p01_index_table(bank, "PWKL", post = post, est = c(0, 0))
#' ## item 4 has the largest index and is the one chosen
#'
#' ## ---- 2) restricting the candidates moves two columns
#' tab <- p01_index_table(bank, "PWKL", post = post, est = c(0, 0),
#'                        candidates = 2:4)
#' tab$item[tab$candidate]        # 2 3 4
#' tab$item[tab$chosen]           # 4
#'
#' ## ---- 3) excluded items, and a selection that cannot be made
#' set.seed(1)
#' p01_index_table(bank, "MDGDI", post = post, est = c(0, 0),
#'                 args = list(LB = 1))
#' ## items 1 and 2 are excluded by the coverage bound
#' tab0 <- p01_index_table(bank, "PWKL", post = post, est = c(0, 0),
#'                         candidates = integer(0))
#' tab0$chosen                    # NA: the empty candidate set was refused
#'
#' ## ---- 4) the two randomizing methods: the two passes can disagree
#' set.seed(2)
#' tab2 <- p01_index_table(bank, "MLGDI", post = post, est = c(0, 0))
#' which.max(tab2$index)          # 2: best item of the first pass
#' which(tab2$chosen)             # 1: item taken by the second pass
#' @export
p01_index_table <- function(bank, method, post = NULL, est = NULL, ctx = NULL,
                            args = list(), candidates = NULL) {
  bank <- .p01_bank_of(bank)
  ctx  <- ctx %||% .p01_ctx(bank)
  candidates <- candidates %||% seq_len(bank$J)
  idx <- p01_index(bank, method, post, est, ctx, args)
  chosen <- tryCatch(
    p01_select(bank, method, args, candidates, post, est, ctx),
    error = function(e) NA_integer_
  )
  data.frame(
    item      = seq_len(bank$J),
    index     = idx,
    excluded  = !is.finite(idx),
    candidate = seq_len(bank$J) %in% candidates,
    chosen    = seq_len(bank$J) == chosen,
    stringsAsFactors = FALSE
  )
}
