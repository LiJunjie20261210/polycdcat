# =============================================================================
#                   method table, dispatch, pick one item
# -----------------------------------------------------------------------------
# Three layers:
#   n01_methods()   method table (single source of truth: name, framework, family, needs, function, reference)
#   n01_index()     method name -> score vector of length J
#   n01_select()    score vector -> one item (candidate set, -Inf masking, ties)
#
# Why a registry: adding a method touches n01_methods() and one n01_sel_*()
# only, so the dispatch, the validation and the main loop stay as they are.
# A wrong method name is reported together with the full list of accepted names.
#
# n01_index_table() is a debugging view: it runs both layers once and tabulates
# the J rows, which is why it costs about two scoring passes per call.
#
# =============================================================================


#' List the dichotomous nonparametric item selection methods
#'
#' Returns the registry of the eight item selection methods accepted by
#' [n01_index()] and [n01_select()], one row per method: the framework it
#' belongs to, its family, the part of the bank it reads, the function that
#' implements it and a short provenance label. The table is the single source
#' of truth: [n01_index()] validates a method name against the `method` column
#' and builds its "unknown method" error from it, and [n01_run()] pairs the
#' `framework` column with its estimator, so the order and the spelling of the
#' rows are user-visible. Two frameworks appear: `"npc"`, the classical
#' nonparametric framework with 0/1 ideal responses and Hamming distances, and
#' `"gnpc"`, the generalized one with calibrated weighted ideal responses and
#' squared distances. The call needs no bank, no data and no random number,
#' and it has no side effects.
#'
#' @return A data frame with eight rows, one per method, in the fixed order
#'   `NPS`, `DWIR`, `NDBS`, `HD_NDI`, `GNPS`, `GDWIR`, `GNDBS`, `GHD_NDI`, and
#'   seven columns:
#'   \describe{
#'     \item{`method`}{character, the name accepted by [n01_index()],
#'       [n01_select()] and the `selection` argument of [n01_run()]; matched
#'       exactly, so the names are case-sensitive.}
#'     \item{`framework`}{character, `"npc"` for the first four rows and
#'       `"gnpc"` for the last four. It names the reference matrix and the
#'       distance the method reads, and it must agree with the `estimator` of
#'       [n01_run()].}
#'     \item{`family`}{character, the question the method asks:
#'       `"discrimination"` (`NPS`, `GNPS`) whether the item separates the two
#'       most likely patterns, `"weighted"` (`DWIR`, `GDWIR`) how strongly it
#'       separates the distance-weighted patterns from the current estimate,
#'       `"binary"` (`NDBS`, `GNDBS`) how close its expected ideal response is
#'       to 0.5, and `"variance"` (`HD_NDI`, `GHD_NDI`) how much that ideal
#'       response varies across the plausible patterns. Each family appears
#'       twice, once per framework.}
#'     \item{`needs`}{character, `"irp"` when the 0/1 ideal response that
#'       [n01_bank()] derives from `Q` is enough, `"eta_w"` when the method also
#'       needs the calibrated weighted ideal response, which must be supplied
#'       to [n01_bank()] or produced by [n01_gnpc_fit()]. The four `"eta_w"`
#'       rows are exactly the four `"gnpc"` rows.}
#'     \item{`requires`}{character, always `""` in this version: it is reserved
#'       for methods that would need an extra constant from the researcher, and
#'       an empty string means "nothing beyond the bank". It is descriptive
#'       only; no function in this version reads it.}
#'     \item{`fun`}{character, the name of the function that computes the
#'       scores, for example `"n01_sel_nps"`. It is a label, not a callable:
#'       the per-method pages document the formulas.}
#'     \item{`reference`}{character, a short provenance label such as
#'       `"Li et al. (2022) Section 2.2"`; a mnemonic, not a full citation.}
#'   }
#'   `stringsAsFactors` is `FALSE` and the row names are `1:8`. Every call
#'   builds a fresh data frame, so editing the result cannot corrupt the cached
#'   copy that [n01_index()] reads.
#'
#' @details
#' The two frameworks differ in two linked places and nowhere else. Write
#' \eqn{r_j(\alpha)} for the reference value of item \eqn{j} under pattern
#' \eqn{\alpha} and \eqn{X_j} for the observed response. The NPC framework uses
#' the conjunctive ideal response
#' \deqn{irp_j(\alpha) = \prod_{k:\,Q_{jk}=1} \alpha_k}
#' which is 0/1, needs nothing but `Q`, and is computed by [n01_bank()]; it
#' compares a response vector with a pattern through the Hamming distance. The
#' GNPC framework replaces \eqn{irp} by the calibrated weighted ideal response
#' \eqn{\eta_w}, continuous in \eqn{[0, 1]} and estimated from a calibration
#' sample, and the distance by its squared version, Eq. (6) of the GNPC work.
#' Every row therefore has a twin: the four NPC methods and the four GNPC
#' methods apply the same four rules to the two reference matrices, so a bank
#' built from `Q` alone can run the first four and must refuse the last four.
#'
#' The four families answer four different questions with the same weights
#' \eqn{w_a \propto \exp(-d_a)}:
#' \itemize{
#'   \item `"discrimination"`: compare the two patterns nearest the response
#'     vector; `NPS` asks only whether the item's 0/1 ideal response differs
#'     between them, while `GNPS` measures how far the two weighted ideal
#'     responses are apart. The first is a screen, the second a graded score.
#'   \item `"weighted"`: weight every pattern by
#'     \eqn{\exp(\min_b d_b - d_a)} and score the item by how strongly it
#'     separates those weighted patterns from the current estimate. This is
#'     the distance-weighted ideal response of Section 2.3 of Li et al. (2022).
#'   \item `"binary"`: score the item by how close its weighted expected ideal
#'     response is to 0.5, the value at which it divides the plausible
#'     patterns most evenly; the score is negated so that larger is better.
#'   \item `"variance"`: score the item by the weighted mean absolute deviation
#'     of its ideal response from that expectation. With 0/1 entries this
#'     equals two times p times one minus p, a monotone function of the binary
#'     score, so `HD_NDI` and `NDBS` rank the items identically and differ only
#'     in scale.
#' }
#'
#' Two deliberate choices are recorded here because they are visible in the
#' numbers. First, the GNPC distance is squared, as Eq. (6) of the GNPC work
#' prescribes, while some reference code keeps absolute differences. Second,
#' the GNPC twin of the binary rule keeps the 0/1 `irp` in the expected ideal
#' response and uses `eta_w` only in the distance, as the 2024 implementation
#' does; the 2026 write-up puts `eta_w` in both places. Both choices move only
#' the GNPC rows.
#'
#' The table is static and the package keeps one cached copy, so a call costs
#' about 0.4 ms and returns a fresh data frame: editing the result cannot
#' corrupt what [n01_index()] reads. The `reference` labels are short on
#' purpose; the full citations are under References, and the equations are on
#' the per-method pages.
#'
#' @references
#' Li, J., Zheng, H., & Kang, C. (2022). Termination rules for variable-length
#' nonparametric cognitive diagnostic adaptive testing. \emph{Journal of
#' Jiangxi Normal University (Natural Science Edition)}, 46(6), 617--625.
#'
#' Li, J., & Zheng, H. (2024). Non-parametric CD-CAT item selection strategy
#' and termination rules based on binary search algorithm.
#'
#' @seealso [n01_index()] and [n01_select()], which consume this table;
#'   [n01_index_table()] for a per-item view of one selection step;
#'   [n01_bank()] for the object the scores read; [n01_estimate()] for the
#'   attribute estimate; [n01_run()] for the main loop.
#' @family n01 selection
#'
#' @examples
#' ## ---- 1) the registry: eight methods, seven columns
#' tab <- n01_methods()
#' tab[, c("method", "framework", "family")]   # one row per method
#' tab$method   # NPS DWIR NDBS HD_NDI GNPS GDWIR GNDBS GHD_NDI
#' table(tab$framework)                    # 4 npc and 4 gnpc
#' table(tab$family)                       # two methods per family
#'
#' ## ---- 2) the two frameworks, and what each one needs
#' tab$method[tab$needs == "irp"]          # the four NPC methods
#' tab$method[tab$needs == "eta_w"]        # the four GNPC methods
#' identical(n01_methods(), n01_methods()) # TRUE: static, no side effects
#'
#' ## ---- 3) the table drives the dispatch error message
#' Q <- rbind(c(1, 0), c(0, 1), c(1, 1))
#' bank <- n01_bank(Q)
#' tryCatch(n01_index(bank, "NPS2", 1, 1),
#'          error = function(e) conditionMessage(e))
#' @export
n01_methods <- function() {
  ## ---- eight rows, one per method; the columns are positional ----
  ## Entry i of every column describes method i, so the four NPC methods must
  ## stay first and in one block, followed by their four GNPC twins in the same
  ## family order. Reordering one column alone re-labels the methods.
  data.frame(
    method    = c("NPS", "DWIR", "NDBS", "HD_NDI",
                  "GNPS", "GDWIR", "GNDBS", "GHD_NDI"),
    framework = c(rep("npc", 4L), rep("gnpc", 4L)),
    ## The four questions asked twice: entries 1-4 are the NPC family order and
    ## entries 5-8 repeat it for the GNPC methods.
    family    = rep(c("discrimination", "weighted", "binary", "variance"), 2L),
    ## Which reference matrix the method reads: irp for the NPC quartet and
    ## eta_w for the GNPC quartet; n01_index() gates on this before dispatch.
    needs     = c(rep("irp", 4L), rep("eta_w", 4L)),
    requires  = rep("", 8L),        # v1 has no extra researcher-supplied parameters
    ## `fun` names the implementation for the reader only: dispatch is a switch,
    ## so a wrong entry here cannot send a call to the wrong function.
    fun       = c("n01_sel_nps", "n01_sel_dwir", "n01_sel_ndbs",
                  "n01_sel_hd_ndi", "n01_sel_gnps", "n01_sel_gdwir",
                  "n01_sel_gndbs", "n01_sel_ghd_ndi"),
    reference = c("Li et al. (2022) Section 2.2", "Li et al. (2022) Section 2.3",
                  "Li & Zheng (2024)", "Li et al. (2026)",
                  "Chiu & Chang (2021)", "Li et al. (2025)",
                  "Li & Zheng (2024)", "Li et al. (2026)"),
    stringsAsFactors = FALSE
  )
}


# Same as p01: the registry is static, cached so the data.frame is not rebuilt on every selection.
.n01_registry <- local({
  ## `tbl` lives in this local() environment, not in the function below, so it
  ## survives between calls and is shared by every caller of the module.
  tbl <- NULL
  function() {
    ## `<<-` writes to the enclosing environment, which is what makes this a
    ## cache; a plain `<-` would assign a local variable and rebuild every time.
    if (is.null(tbl)) tbl <<- n01_methods()
    ## The cached frame is returned as is: R copies on modification, so a caller
    ## that edits the result cannot corrupt the cache.
    tbl
  }
})


#' Validate a method name
#'
#' @param method Method name.
#' @return The method name (character scalar).
#' @noRd
.n01_check_method <- function(method) {
  tab <- .n01_registry()
  ## ---- type first, so every malformed name gets the specific message ----
  ## A non-character value, NULL, NA or a length > 1 would fail later with a
  ## confusing message -- for NULL, "argument is of length zero" -- so the shape
  ## is checked here and the error stays about the value itself.
  if (!is.character(method) || length(method) != 1L || is.na(method)) {
    .cdcat_abort("`method` must be a single method name.")
  }
  ## ---- membership, exact and case-sensitive: no partial matching ----
  ## The accepted names are listed in registry order, so the reader sees a valid
  ## spelling next to the rejected one; the message is built from the table, so
  ## it can never go stale.
  if (!method %in% tab$method) {
    .cdcat_abort("Unknown item selection method: ", method, ". Available: ",
                 paste(tab$method, collapse = ", "),
                 ". See `n01_methods()`.")
  }
  method
}


#' Score every item with one nonparametric selection method
#'
#' Scores every item of a nonparametric bank with one of the eight methods of
#' [n01_methods()] and returns one value per item, so that the caller can
#' administer the maximum. This is the vectorised workhorse of the module:
#' [n01_select()] calls it at every step to turn the scores into one item, and
#' [n01_run()] drives both. It works in the NPC framework, which reads the 0/1
#' ideal responses `irp` of the bank, and in the GNPC framework, which reads
#' the calibrated weighted ideal responses `eta_w`; the method name decides
#' which, and the four GNPC methods refuse an uncalibrated bank instead of
#' falling back to their NPC twins. No response model is fitted, no candidate
#' set is applied and no item tie is broken here: the answered items are the
#' only items masked, and choosing among the maxima is the caller's job.
#'
#' @param bank A `n01_bank`, typically from [n01_bank()]. It must carry `Q`,
#'   `K`, `J`, `ks` and `irp`; the four GNPC methods additionally need
#'   `eta_w`, the `J x 2^K` calibrated matrix in the column order of
#'   `bank$ks`, which is `NULL` for a bank built from `Q` alone. Any other
#'   object, including a bare Q-matrix, raises "`bank` must be a n01_bank."
#'   before anything is computed. [n01_bank()] validates the shape, the
#'   `[0, 1]` range and the rule that a row of `eta_w` is constant across
#'   patterns that agree on the attributes the item measures.
#' @param method Item selection method: a single character string, one of the
#'   eight names of [n01_methods()]. Names are matched **exactly**, so `"nps"`
#'   is unknown; `NA`, `NULL`, a vector longer than one and a non-character
#'   value raise "`method` must be a single method name.", while an unknown
#'   name raises an error that lists all eight methods in registry order and
#'   points to [n01_methods()].
#' @param responses Observed scores of the answered items: a numeric or integer
#'   vector of length `length(administered)`, in the same order, entry `i`
#'   being the 0/1 score of item `administered[i]`. They are coerced with
#'   [as.numeric()], so `"1"` is accepted and `TRUE` becomes 1. They enter the
#'   distance vector that every method shares; a value other than 0 or 1
#'   raises an error, as does an `NA`. The empty vector together with
#'   `administered = integer(0)` is the legitimate "nothing answered yet"
#'   state, in which every pattern has distance 0.
#' @param administered Item indices already answered: an integer vector of
#'   length `length(responses)`, in the same order, entries in `1..J`. They
#'   define the distance and are the only items that receive `-Inf` here.
#'   `NA`, an index below 1 or above `J`, and a length different from
#'   `responses` raise an error. Duplicates are **not** removed: an item
#'   listed twice contributes twice to the distance, so pass each answered
#'   item once.
#' @param est Current attribute estimate, read by `DWIR` and `GDWIR` only: a
#'   length-`K` numeric or integer 0/1 vector in the row order of `bank$ks`,
#'   that is one row of the pattern table, typically from [n01_estimate()].
#'   Values are truncated with [as.integer()], so `0.7` silently becomes 0, and
#'   a vector that is not a row of the table (for example `c(2, 0)`) raises
#'   "`est` is not a valid pattern."; a length other than `K` raises an error
#'   naming `K`. `NULL` (default) is accepted by every method: the six other
#'   methods ignore `est` entirely, and the two weighted methods recompute it
#'   from `responses` and `administered` with the estimator of their own
#'   framework (`"npc"` or `"gnpc"`), breaking ties among equally close
#'   patterns at random. With nothing answered, that internal estimate is a
#'   uniform draw among all \eqn{2^K} patterns, because every distance is 0.
#'
#' @return A numeric vector of length `J`, unnamed, in bank order; larger is
#'   better. Entry `j` is the one-step-ahead score of item `j`. The eight
#'   methods sit on different scales, so values are comparable only within one
#'   call and one method:
#'   \describe{
#'     \item{`-Inf`}{item `j` was answered (every method) or, for `NPS`, it
#'       does not separate the two patterns that were compared. `-Inf` means
#'       "not a candidate at this step", never "a very bad item".}
#'     \item{`1`}{the `NPS` score of a separable item; every other entry of an
#'       `NPS` vector is `-Inf`.}
#'     \item{`[0, 1]`}{the `GNPS` score, the absolute gap between the two
#'       patterns' weighted ideal responses; 0 means the item cannot separate
#'       them.}
#'     \item{`[0, 2^K]`}{the `DWIR` and `GDWIR` scores, a sum of at most
#'       \eqn{2^K} terms each bounded by 1.}
#'     \item{`[-0.5, 0]`}{the `NDBS` and `GNDBS` scores; 0 is the best possible
#'       value, attained when the expected ideal response is exactly 0.5.}
#'     \item{`[0, 0.5]`}{the `HD_NDI` and `GHD_NDI` scores, a weighted mean
#'       absolute deviation; with 0/1 entries it equals
#'       \eqn{2 p_j (1 - p_j)}.}
#'   }
#'   For `NPS` and `GNPS` the vector carries an attribute `pair`, an integer
#'   vector of length 2 with the row numbers of the two patterns compared; the
#'   other six methods return a bare vector. [n01_index_table()] lays this
#'   vector out as a per-item table.
#'
#' @details
#' Write \eqn{A} for the set of answered items, \eqn{X_j} for the response to
#' item \eqn{j}, \eqn{\alpha_a} for row \eqn{a} of `bank$ks`, and
#' \eqn{r_j(\alpha_a)} for the reference value of item \eqn{j} under pattern
#' \eqn{a}: this is `bank$irp[j, a]` in the NPC framework and
#' `bank$eta_w[j, a]` in the GNPC framework. The distance between the response
#' vector and pattern \eqn{a} is
#' \deqn{d_a = \sum_{j \in A} |r_j(\alpha_a) - X_j|}
#' in the NPC framework and its squared version
#' \deqn{d_a = \sum_{j \in A} (r_j(\alpha_a) - X_j)^2}
#' in the GNPC framework, which is Eq. (6) of the GNPC work. Every score is a
#' function of \eqn{d_a}. The normalized weights are
#' \deqn{w_a = \frac{\exp(-d_a)}{\sum_b \exp(-d_b)}}
#' and the unnormalized distance weight used by the weighted family is
#' \deqn{v_a = \exp(\min_b d_b - d_a)}
#' whose maximum is 1, attained by the closest pattern. The 2022 paper writes
#' the same weight as
#' \eqn{\exp(\max_b d_b - d_a) / \exp(\max_b d_b - \min_b d_b)}, which is
#' algebraically identical to the form above: dividing by that constant scales
#' every weight so that the largest one is 1.
#'
#' Both discrimination methods compare the two nearest patterns, and both draw
#' at random among ties: one pattern is drawn uniformly from those attaining
#' the smallest distance, and the second uniformly from those attaining the
#' smallest distance once the first is removed. With a unique minimum the
#' second pattern is therefore one of the second-best ties; when several
#' patterns share the minimum, the pair consists of two of them. The score is
#' \deqn{g_j = |\eta_{w,j}(\alpha_1) - \eta_{w,j}(\alpha_2)|}
#' for `GNPS`, where \eqn{\alpha_1} and \eqn{\alpha_2} are the two patterns,
#' and 1 or `-Inf` for `NPS`.
#'
#' The weighted family scores an item by how strongly it separates the
#' distance-weighted patterns from the current estimate:
#' \deqn{D_j = \sum_a v_a \, |r_j(\hat\alpha) - r_j(\alpha_a)|}
#' with \eqn{\hat\alpha} the current estimate, that is `est`; this is the
#' distance-weighted ideal response of Section 2.3 of Li et al. (2022). The
#' binary family writes the weighted expected ideal response
#' \deqn{p_j = \sum_a w_a \, irp_j(\alpha_a)}
#' and returns \eqn{-|p_j - 0.5|}, largest when the item divides the plausible
#' patterns most evenly. The variance family returns the weighted mean absolute
#' deviation of the ideal response from that expectation,
#' \deqn{V_j = \sum_a w_a \, |r_j(\alpha_a) - p_j|}
#' which is the index of the 2026 work.
#'
#' \strong{Two scores that coincide in ranking.} In the NPC framework every
#' \eqn{r_j} is 0/1, so the mean absolute deviation has the closed form
#' \deqn{V_j = 2 p_j (1 - p_j) = 0.5 - 2 (p_j - 0.5)^2}
#' which is a monotone decreasing function of \eqn{|p_j - 0.5|}. `HD_NDI` and
#' `NDBS` therefore rank the items identically and differ only in scale: the
#' set of items they would administer is the same, and only the tie-breaking
#' draws can make two runs differ. The identity fails for `GHD_NDI`, whose
#' \eqn{r_j} is continuous, and for `GNDBS`, which keeps `irp` in \eqn{p_j}
#' while its distance already uses `eta_w`.
#'
#' \strong{Which arguments each method reads.} `est` is read by `DWIR` and
#' `GDWIR` only; the six other methods ignore it, so `est = NULL` is legal for
#' all of them and a meaningless value is not detected for them either. No
#' method reads a posterior: the module has none, and every weight above is a
#' function of the distance alone. For debugging, this means that changing
#' `est` cannot move an `NPS`, `GNPS`, `NDBS` or `HD_NDI` score.
#'
#' \strong{Random numbers.} `NPS` and `GNPS` draw whenever the pair of nearest
#' patterns is not unique, as described above; the other six methods are
#' deterministic. A fixed `set.seed()` reproduces a call, and
#' because [n01_select()] draws from the same stream, the numbers that follow a
#' call depend on how many ties it hit.
#'
#' \strong{No candidate set and no item tie-breaking.} Every item is scored,
#' including items the caller will not consider; only the answered items are
#' masked, by the per-method functions themselves. Restricting the candidates,
#' replacing non-finite scores and choosing one item are [n01_select()]'s job,
#' and [n01_run()] passes it the unanswered items.
#'
#' \strong{Cost.} One call is \eqn{O(t \, 2^K)} for the distance and
#' \eqn{O(J \, 2^K)} for the scores, where \eqn{t} is the number of answered
#' items; on a bank with `J = 150` and `K = 5` it takes about 1 ms, and memory
#' is one vector of length `J`. The reference matrix is stored in the bank and
#' built once.
#'
#' \strong{Errors.} The call stops when
#' \itemize{
#'   \item `bank` is not an `n01_bank`;
#'   \item `method` is not a single string or not one of the eight names;
#'   \item a GNPC method is requested on a bank with `eta_w = NULL`, with an
#'     error that names the method and points to [n01_bank()] and
#'     [n01_gnpc_fit()];
#'   \item `responses` and `administered` differ in length, an item index is
#'     out of range, or a response is not 0 or 1;
#'   \item `DWIR` or `GDWIR` is asked for with an `est` of the wrong length or
#'     with a pattern that is not a row of `bank$ks`.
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
#' @seealso [n01_select()] for the next step, which turns this vector into one
#'   item; [n01_methods()] for the registry; [n01_index_table()] for the
#'   debugging view; [n01_estimate()] for `est`; [n01_bank()] for the object
#'   read here; [n01_run()] for the main loop. The per-method pages
#'   [n01_sel_nps()], [n01_sel_dwir()], [n01_sel_ndbs()] and
#'   [n01_sel_hd_ndi()] document the formulas, and their GNPC twins
#'   [n01_sel_gnps()], [n01_sel_gdwir()], [n01_sel_gndbs()] and
#'   [n01_sel_ghd_ndi()] the calibrated versions.
#' @family n01 selection
#'
#' @examples
#' ## ---- 1) one score per item; answer item 1 correctly
#' Q <- rbind(c(1, 0), c(0, 1), c(1, 1))
#' bank <- n01_bank(Q)
#' set.seed(1)
#' round(n01_index(bank, "DWIR", responses = 1, administered = 1,
#'                 est = c(1L, 1L)), 3)      # -Inf 1.368 1.736
#' ## with est = NULL the estimate is a random draw among tied patterns
#' set.seed(1)
#' round(n01_index(bank, "DWIR", responses = 1, administered = 1), 3)
#' ## -Inf 1.368 1.000: a different estimate, so a different score for item 3
#'
#' ## ---- 2) two methods that ignore the estimate
#' round(n01_index(bank, "NDBS", 1, 1), 3)       # -Inf 0.000 -0.134
#' round(n01_index(bank, "HD_NDI", 1, 1), 4)     # -Inf 0.5000 0.4638
#' identical(n01_index(bank, "NDBS", 1, 1, est = c(1L, 1L)),
#'           n01_index(bank, "NDBS", 1, 1))      # TRUE: est is not read
#'
#' ## ---- 3) the GNPC framework needs a calibrated bank
#' eta <- rbind(c(0.1, 0.8, 0.1, 0.8),
#'              c(0.1, 0.1, 0.7, 0.7),
#'              c(0.1, 0.3, 0.4, 0.9))
#' gbank <- n01_bank(Q, eta_w = eta)
#' set.seed(1)
#' round(n01_index(gbank, "GHD_NDI", responses = 1, administered = 1), 4)
#' ## -Inf 0.3000 0.2808
#' tryCatch(n01_index(bank, "GNPS", 1, 1),       # no eta_w: refused
#'          error = function(e) conditionMessage(e))
#' tryCatch(n01_index(bank, "DWIR", c(1, 0), 1), # length mismatch
#'          error = function(e) conditionMessage(e))
#' @export
n01_index <- function(bank, method, responses, administered, est = NULL) {
  ## ---- validate the bank and the method against the registry ----
  if (!inherits(bank, "n01_bank")) {
    .cdcat_abort("`bank` must be a n01_bank.")
  }
  method <- .n01_check_method(method)
  tab <- .n01_registry()
  ## `needs` says which reference matrix the method reads. The GNPC gate sits
  ## here, once, so every per-method function may assume the matrix exists and
  ## no GNPC method can quietly fall back to its NPC twin.
  need <- tab$needs[tab$method == method]
  if (need == "eta_w" && is.null(bank$eta_w)) {
    .cdcat_abort("Build the bank with `n01_bank(Q, eta_w = ...)` or ",
                 "`n01_gnpc_fit()` first: ",
                 method, " needs `eta_w` in the bank.")
  }
  ## ---- dispatch: one branch per method, argument lists differ on purpose ----
  ## Only the two weighted methods read `est`, so it is forwarded to those two
  ## and omitted for the six that ignore it. The final `.cdcat_abort` is
  ## unreachable after .n01_check_method() and exists so that a row added to the
  ## registry without a branch here fails loudly instead of returning NULL.
  switch(method,
         NPS     = n01_sel_nps(bank, responses, administered),
         DWIR    = n01_sel_dwir(bank, responses, administered, est = est),
         NDBS    = n01_sel_ndbs(bank, responses, administered),
         HD_NDI  = n01_sel_hd_ndi(bank, responses, administered),
         GNPS    = n01_sel_gnps(bank, responses, administered),
         GDWIR   = n01_sel_gdwir(bank, responses, administered, est = est),
         GNDBS   = n01_sel_gndbs(bank, responses, administered),
         GHD_NDI = n01_sel_ghd_ndi(bank, responses, administered),
         .cdcat_abort("Internal error: method ", method, " has no dispatch."))
}


#' Choose the next item from a candidate set
#'
#' Turns the score vector of [n01_index()] into one item number: it restricts
#' the scores to the candidate set, treats every non-finite score as excluded,
#' and returns one of the items attaining the maximum, breaking ties uniformly
#' at random. This is the function [n01_run()] calls at every step, after
#' removing the items already answered, so its choices define the test path.
#' It works in both frameworks, the method name deciding which, and the four
#' GNPC methods need a calibrated bank. When every candidate is excluded it
#' draws one at random instead of raising, so a test whose separation rule
#' finds no usable item can still continue; only an empty candidate set is an
#' error here.
#'
#' @param bank A `n01_bank`, typically from [n01_bank()], forwarded to
#'   [n01_index()], which validates it and raises "`bank` must be a n01_bank."
#'   for anything else. Its `J` fixes the default candidate set, and the GNPC
#'   methods additionally need its `eta_w`; a bank built from `Q` alone is
#'   enough for the four NPC methods.
#' @param method Item selection method: a single character string, one of the
#'   eight names of [n01_methods()], matched exactly. It is forwarded to
#'   [n01_index()], which validates it, so an unknown name raises there, after
#'   the candidate set has been checked; a GNPC method on a bank without
#'   `eta_w` also raises there. The name fixes the framework, so in a run it
#'   must belong to the same framework as the `estimator` of [n01_run()].
#' @param responses Observed 0/1 scores of the answered items: a numeric or
#'   integer vector of length `length(administered)`, in the same order, with
#'   entries 0 or 1. They are passed to [n01_index()] and, when `est = NULL`,
#'   to [n01_estimate()] to rebuild the estimate, so a length different from
#'   `length(administered)` or a value outside `{0, 1}` raises an error.
#'   `numeric(0)` together with `administered = integer(0)` means "nothing
#'   answered yet", which is a legitimate starting state.
#' @param administered Item indices already answered: an integer vector of
#'   length `length(responses)`, entries in `1..J`, in the same order. They are
#'   removed from the candidate set and receive `-Inf` from [n01_index()], so
#'   they can never be returned. An out-of-range index, an `NA`, or a length
#'   different from `responses` raises an error.
#' @param est Current attribute estimate, or `NULL` (default) for "none yet".
#'   `NULL` is not a neutral value: when at least one item has been answered
#'   it triggers a rebuild here, `est <- n01_estimate(bank, responses,
#'   administered)`, which uses the **default NPC estimator**, that is Hamming
#'   distance on the 0/1 `irp`, even when `method` is one of the four GNPC
#'   names. Pass `est` yourself, for example from [n01_estimate()] with
#'   `method = "gnpc"`, to keep the framework consistent and to control the
#'   draw that breaks ties among equally close patterns. Only `DWIR` and
#'   `GDWIR` read it; with nothing answered it stays `NULL` and those two
#'   methods compute their own estimate.
#' @param candidates Items that may be selected: an integer vector of indices
#'   in `1..J`, normally `setdiff(seq_len(bank$J), administered)`. `NULL`
#'   (default) means all items; `administered` is removed from the set here, so
#'   passing all items is equivalent to passing only the unanswered ones, and
#'   duplicates are dropped by that same removal. An empty set after the
#'   removal raises "No candidate item (the candidate set is empty or all items
#'   are answered)." The entries are **not** range-checked: an index outside
#'   `1..J` is scored `NA`, which counts as non-finite, so it can win the
#'   random fallback, and mixing it with valid indices can make the call return
#'   `NA`.
#'
#' @return A single item index taken from `candidates`: an integer scalar, a
#'   row number of `bank$Q`, that is the item to administer next. It is never
#'   an item outside the candidate set after `administered` has been removed,
#'   and it is the item with the largest finite score unless (1) several
#'   candidates attain that maximum, in which case one of them is drawn
#'   uniformly, or (2) no candidate has a finite score, in which case one
#'   candidate is drawn uniformly. It carries no attributes. `NA` is returned
#'   only when `candidates` mixes an out-of-range entry with valid ones; a
#'   well-formed candidate set never produces it.
#'
#' @details
#' The decision order is fixed and matters:
#' \enumerate{
#'   \item resolve `candidates`: `NULL` becomes `1..J`, the vector is coerced
#'     with [as.integer()], `administered` is removed with [setdiff()], and an
#'     empty result stops the call;
#'   \item rebuild `est` when it is `NULL` and at least one item has been
#'     answered; when nothing has been answered, every distance is 0 and the
#'     two weighted methods draw their own estimate uniformly among all
#'     \eqn{2^K} patterns;
#'   \item score the **whole** bank with [n01_index()] and set every item
#'     outside the candidate set to `-Inf`;
#'   \item if no candidate is finite, draw one candidate uniformly and return
#'     it;
#'   \item otherwise keep the candidates attaining the maximum finite score
#'     and, when there are several, draw one uniformly.
#' }
#' Steps 3 to 5 are the reason a call can consume random numbers even for a
#' deterministic method such as `NDBS`: the tie-break draws once. `NPS` and
#' `GNPS` may additionally draw inside step 3, when the smallest distance is
#' shared by several patterns, and `DWIR` or `GDWIR` may draw inside step 2,
#' because [n01_estimate()] breaks such ties at random. The total depends on
#' the number of ties, not on the size of the candidate set, and a fixed seed
#' reproduces a call only when the calls are made in the same order.
#'
#' \strong{The random fallback.} Step 4 deliberately returns an item that the
#' method excluded. For `NPS`, `-Inf` can mean "this item cannot separate the
#' two closest patterns", and on a short bank every remaining item can be of
#' that kind; returning an arbitrary unanswered item keeps the test alive. For
#' the other seven methods `-Inf` only marks answered items, which were removed
#' with `administered` already, so with a well-formed candidate set the
#' fallback is reachable only through the `NPS` screen.
#'
#' \strong{The GNPC trap.} Because step 2 uses the default estimator, an
#' automatic estimate under the GNPC framework is an NPC estimate, and the two
#' can disagree. In the three-item example bank, answering item 3 with 0 leaves
#' the NPC distance tied among the three patterns that do not master both
#' attributes of item 3, whereas the squared `eta_w` distance has a unique
#' minimum at the pattern with no attribute mastered; the automatic estimate is
#' then a random draw among three patterns instead of the unique GNPC estimate.
#' [n01_run()] always passes its own estimate, so a run is not affected, but a
#' standalone GNPC call should pass `est` explicitly.
#'
#' \strong{Cost.} One [n01_index()] call over all `J` items,
#' \eqn{O(J \, 2^K)}, even when the candidate set holds a single item, plus
#' \eqn{O(1)} for the choice. It is called once per item and examinee, so the
#' index computation dominates; on `J = 150` and `K = 5` a call takes about
#' 1 ms.
#'
#' \strong{Errors.} The call stops when
#' \itemize{
#'   \item the candidate set is empty after `administered` is removed, with
#'     "No candidate item (the candidate set is empty or all items are
#'     answered).";
#'   \item [n01_index()] raises: unknown method, a GNPC method on an
#'     uncalibrated bank, a response outside 0 and 1, a length mismatch, or an
#'     `est` that is not a valid pattern.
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
#' @seealso [n01_index()] for the scores this function maximizes;
#'   [n01_index_table()] for the debugging view of one step; [n01_methods()]
#'   for the registry; [n01_estimate()] for `est`; [n01_run()] for the loop
#'   that calls this function once per item.
#' @family n01 selection
#'
#' @examples
#' ## ---- 1) the best candidate, and a single-candidate set
#' Q <- rbind(c(1, 0), c(0, 1), c(1, 1))
#' bank <- n01_bank(Q)
#' set.seed(1)
#' n01_select(bank, "DWIR", responses = 1, administered = 1,
#'            est = c(1L, 1L))                  # 3: the largest DWIR score
#' n01_select(bank, "DWIR", responses = 1, administered = 1,
#'            est = c(1L, 1L), candidates = 2L) # 2, whatever its score
#'
#' ## ---- 2) ties are broken at random
#' Qt <- rbind(c(1, 0), c(1, 0), c(0, 1))   # items 1 and 2 are identical
#' bt <- n01_bank(Qt)
#' round(n01_index(bt, "DWIR", 1, 3, est = c(1L, 0L)), 6)  # items 1 and 2 tie
#' set.seed(1)
#' n01_select(bt, "DWIR", 1, 3, est = c(1L, 0L))           # 1
#' set.seed(4)
#' n01_select(bt, "DWIR", 1, 3, est = c(1L, 0L))           # 2
#'
#' ## ---- 3) the NPS fallback and two refusals
#' Qf <- rbind(c(1, 1), c(1, 0))
#' bf <- n01_bank(Qf)
#' set.seed(1)
#' n01_index(bf, "NPS", 0, 1)   # -Inf -Inf: no item separates the two patterns
#' n01_select(bf, "NPS", 0, 1, candidates = 2L)            # 2, drawn at random
#' tryCatch(n01_select(bank, "DWIR", c(1, 1), 1:2, candidates = 1:2),
#'          error = function(e) conditionMessage(e))
#' tryCatch(n01_select(bank, "GNPS", 1, 1),      # no eta_w in the bank
#'          error = function(e) conditionMessage(e))
#'
#' \donttest{
#' ## ---- 4) inside the loop: n01_run() calls this function per item
#' Qr <- n01_gen_Q(K = 3, J = 12, seed = 1)
#' br <- n01_bank(Qr)
#' d  <- n01_gen_data(Qr, N = 30, model = "DINA",
#'                    gs.parm = c(0.2, 0.1), seed = 2)
#' out <- n01_run(br, d$dat, selection = "DWIR", estimator = "npc",
#'                termination = n01_stop_fixed(5), truth = d$attribute, seed = 3)
#' range(out$test_length)                          # 5 5
#' round(n01_indices(out)[c("PMR", "AMR")], 3)     # 0.600 and 0.822
#' }
#' @export
n01_select <- function(bank, method, responses, administered, est = NULL,
                       candidates = NULL) {
  ## ---- resolve the candidate set ----
  ## NULL means "every item". setdiff() then removes the answered items and, as
  ## a side effect, drops duplicates, so a repeated index cannot win twice. An
  ## empty set is the only error raised here; everything else is left to
  ## n01_index() so that the two functions report the same messages.
  candidates <- candidates %||% seq_len(bank$J)
  candidates <- as.integer(candidates)
  candidates <- setdiff(candidates, as.integer(administered))
  if (!length(candidates)) {
    .cdcat_abort("No candidate item (the candidate set is empty or all items are answered).")
  }
  ## ---- rebuild the estimate only when the caller passed none ----
  ## n01_estimate() defaults to the NPC estimator, whatever the method is, so
  ## under GNPC this automatic estimate can disagree with the squared eta_w
  ## distance used below. n01_run() always passes its own estimate and never
  ## reaches this branch; a standalone GNPC call should do the same.
  if (is.null(est) && length(administered)) {
    est <- n01_estimate(bank, responses, administered)
  }
  ## ---- score the whole bank, then mask what is not a candidate ----
  ## The per-method functions score the full bank and mark answered items with
  ## -Inf themselves; this second mask removes the items outside `candidates`.
  ## Both markers end up as the same -Inf, which is exactly what keeps a
  ## non-candidate out of the choice below.
  score <- n01_index(bank, method, responses, administered, est = est)
  score[!seq_along(score) %in% candidates] <- -Inf

  ## ---- choose ----
  ## Random fallback: no candidate has a finite score. NPS can exclude every
  ## usable item on a short bank, and stopping there would end the test; drawing
  ## one candidate keeps it alive and still never returns an answered item.
  if (all(!is.finite(score[candidates]))) {
    return(candidates[sample.int(length(candidates), 1L)])
  }
  ## Maxima are compared exactly on the same vector, so two items tie only when
  ## their scores are bit-identical; the subset keeps candidate order, which is
  ## what makes the draw reproducible under a fixed seed.
  best <- candidates[is.finite(score[candidates]) &
                       score[candidates] == max(score[candidates])]
  ## The `if` is an index expression, not a branch on the result: a tie draws
  ## one position, a unique maximum takes position 1, and either way exactly
  ## one item number is returned.
  best[if (length(best) > 1L) sample.int(length(best), 1L) else 1L]
}


#' Tabulate the index, eligibility and choice of every item
#'
#' The debugging view of one selection step: it calls [n01_index()] and
#' [n01_select()] once each and lays the two results side by side, one row per
#' item, so that a surprising choice can be read off directly -- which items
#' were candidates, which were excluded with `-Inf`, what each score was, and
#' which item was finally taken. It works for the eight methods of
#' [n01_methods()] and takes the same arguments as the two functions it calls,
#' plus a candidate set. Neither pass is seeded and no RNG state is restored,
#' so calls that draw change the stream exactly as the underlying functions do.
#'
#' @inheritParams n01_index
#' @param est Current estimate, forwarded to both passes. `NULL` (default)
#'   means "none yet". When at least one item has been answered, the first pass
#'   lets [n01_index()] compute it in the method's own framework, while the
#'   second pass rebuilds it with the default NPC estimator inside
#'   [n01_select()]. For `GDWIR` the two estimates can differ, and `chosen`
#'   then need not be the row with the largest `index`; pass `est` explicitly
#'   to make the two passes agree.
#' @param candidates Items that may be selected: an integer vector of indices
#'   in `1..J`, or `NULL` (default) for all items. It decides the `candidate`
#'   column and is passed to [n01_select()], which also removes `administered`
#'   from it. `integer(0)` makes the selection fail, so the call raises an error
#'   and no table is returned; the entries are not range-checked.
#'
#' @return A data frame with `J` rows, one per item in bank order, and five
#'   columns:
#'   \describe{
#'     \item{`item`}{integer, the item index `1..J`; row `i` is item `i`.}
#'     \item{`index`}{numeric, the value [n01_index()] returned for that item,
#'       for example `-Inf` for an answered item or, under `NPS`, for an item
#'       that cannot separate the two patterns compared. It is not masked by
#'       `candidates`.}
#'     \item{`excluded`}{logical, `!is.finite(index)`: `TRUE` for every item
#'       the score masked. It is not the complement of `candidate`, because
#'       `NPS` excludes usable candidates as well, and an answered item is
#'       excluded without being a candidate.}
#'     \item{`candidate`}{logical, `TRUE` when the item is in `candidates` and
#'       not in `administered`; it is computed from those two vectors alone.}
#'     \item{`chosen`}{logical, `TRUE` in exactly one row, the item
#'       [n01_select()] returned. All entries are `FALSE` when the selection
#'       returned an index that matches no row (an out-of-range candidate), and
#'       all are `NA` when it returned `NA`.}
#'   }
#'   `stringsAsFactors` is `FALSE`. The frame has no class and no print method.
#'
#' @details
#' The two passes are:
#' \enumerate{
#'   \item `index <- n01_index(bank, method, responses, administered, est)`,
#'     once, for the `index` column;
#'   \item `chosen <- n01_select(bank, method, responses, administered, est,
#'     candidates)`, once, for the `chosen` column.
#' }
#' The second pass recomputes the score of every item, because [n01_select()]
#' does not accept a precomputed vector, so one table costs about twice one
#' [n01_index()] call; that is why it is meant for single calls and never for
#' the main loop. The second pass is **not** guarded: an empty candidate set,
#' an unknown method, a GNPC method on an uncalibrated bank or a malformed
#' response stops the call, and no table is returned.
#'
#' \strong{The two passes can disagree.} Three mechanisms, in increasing order
#' of subtlety:
#' \itemize{
#'   \item `NPS` and `GNPS` draw when the smallest distance is shared by
#'     several patterns, and the selection pass draws again; the `index`
#'     column then shows a tie and `chosen` is one of the tied rows, not
#'     necessarily the one a single call would have produced.
#'   \item `DWIR` and `GDWIR` with `est = NULL`: see the `est` argument.
#'     Passing `est` explicitly removes the effect.
#'   \item the candidate set, not the score, decides `candidate`: an item can
#'     be a candidate and still be excluded, and an item can be excluded
#'     without being a candidate.
#' }
#'
#' \strong{Cost.} Two scoring passes of \eqn{O(J \, 2^K)} each plus the
#' selection, a few milliseconds at `J = 150` and `K = 5`. No seed is set and
#' no state is saved, so a call changes the RNG stream exactly as the two
#' underlying calls would.
#'
#' @references
#' Li, J., Zheng, H., & Kang, C. (2022). Termination rules for variable-length
#' nonparametric cognitive diagnostic adaptive testing. \emph{Journal of
#' Jiangxi Normal University (Natural Science Edition)}, 46(6), 617--625.
#'
#' Li, J., & Zheng, H. (2024). Non-parametric CD-CAT item selection strategy
#' and termination rules based on binary search algorithm.
#'
#' @seealso [n01_index()] for the `index` column, [n01_select()] for the
#'   `chosen` column, [n01_methods()] for the registry, [n01_run()] for the
#'   loop this function is meant to debug.
#' @family n01 selection
#'
#' @examples
#' ## ---- 1) the table of one call
#' Q <- rbind(c(1, 0), c(0, 1), c(1, 1))
#' bank <- n01_bank(Q)
#' set.seed(1)
#' n01_index_table(bank, "NDBS", responses = 1, administered = 1)
#' ## item 2 has the largest index, 0, and is the item chosen
#'
#' ## ---- 2) the candidate set moves two columns, not the index
#' tab <- n01_index_table(bank, "NDBS", responses = 1, administered = 1,
#'                        candidates = 3L)
#' tab$item[tab$candidate]     # 3 only
#' tab$item[tab$chosen]        # 3
#' tab$index                   # unchanged: candidates do not rescore
#'
#' ## ---- 3) a row can be candidate, excluded and chosen at once
#' Qf <- rbind(c(1, 1), c(1, 0))
#' bf <- n01_bank(Qf)
#' set.seed(1)
#' n01_index_table(bf, "NPS", responses = 0, administered = 1,
#'                 candidates = 2L)
#' ## no item separates the two closest patterns, so item 2 is excluded by the
#' ## score and still returned by the random fallback
#' tryCatch(n01_index_table(bank, "NDBS", 1, 1, candidates = integer(0)),
#'          error = function(e) conditionMessage(e))
#' @export
n01_index_table <- function(bank, method, responses, administered, est = NULL,
                            candidates = NULL) {
  ## `administered` is deliberately not removed here: this raw set decides the
  ## `candidate` column, and n01_select() does the removal on its own copy.
  candidates <- as.integer(candidates %||% seq_len(bank$J))
  ## ---- pass 1: the raw score vector, not masked by the candidate set ----
  score <- n01_index(bank, method, responses, administered, est = est)
  ## ---- pass 2: the actual choice, which draws again ----
  ## Two calls mean two independent draws on a tie, so `chosen` need not be the
  ## row with the largest `index` even when the scores are equal.
  chosen <- n01_select(bank, method, responses, administered, est = est,
                       candidates = candidates)
  data.frame(
    item      = seq_len(bank$J),
    index     = score,
    ## -Inf is the "cannot be used at this step" flag; it is not the complement
    ## of `candidate`, because an answered item is excluded without being a
    ## candidate and NPS excludes usable candidates. Only a malformed call
    ## yields NA or NaN.
    excluded  = !is.finite(score),
    ## From the two vectors alone, before n01_select() removes anything:
    ## membership in `candidates` and absence from `administered`.
    candidate = seq_len(bank$J) %in% candidates &
      !seq_len(bank$J) %in% as.integer(administered),
    ## A single item index is compared against all J positions: NA propagates
    ## to every row (never an error) and an out-of-range index leaves every
    ## row FALSE.
    chosen    = seq_len(bank$J) == chosen,
    stringsAsFactors = FALSE
  )
}
