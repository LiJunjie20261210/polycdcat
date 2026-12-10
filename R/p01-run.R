# =============================================================================
# p01-run.R  --  the main loop
# -----------------------------------------------------------------------------
# The flow for one examinee (inner loop):
#
#   select -> observe -> update posterior -> re-estimate -> check termination
#
# Every examinee shares one bank and one set of rules; `exposed` accumulates
# Every examinee shares the same bank and the same rules; `exposed` accumulates
# across examinees and feeds the exposure-aware selection methods.
#
# [START RULES] The first K items may use another rule (indices act from item K+1):
#   "random"  completely random (default)
#   "Q"       Q-optimal: for item k find a Q-vector as close to e_k as possible;
#             attributes already answered are "kept" with probability 0.5
# [START RULES] The first K items may be chosen differently (the selection index
# only starts to matter from item K+1):
#   "random"  completely random (default)
#   "Q"       Q-optimal: for item k find a Q-vector as close to e_k as possible;
#             attributes already answered are "kept" with probability 0.5,
#             which is what the reference implementation does
#   "R"       reachability: for item k take row k of R as the target Q-vector
#             (R = I by default)
#
# [SEED] set.seed() runs before the examinee loop, because tie-breaking and the
# [SEED] set.seed() runs before the examinee loop, because tie-breaking in
# selection and the randomesque intervals of MLGDI / CP_SWDGDI draw from the
# same stream. A fixed seed gives a fixed result.
# =============================================================================


#' Run one CD-CAT condition
#'
#' Administers the test adaptively to every row of `data` (one examinee).
#'
#' @param bank A `p01_bank`.
#' @param data `N x J` 0/1 response matrix; columns must match `bank$Q` rows.
#' @param selection Item selection method, see [p01_methods()].
#' @param estimator Attribute estimator: `"MAP"`, `"EAP"` or `"MLE"`.
#' @param termination Termination rule created by `p01_stop_*()`.
#' @param start Start-up rule: `"random"`, `"Q"` or `"R"`.
#' @param args Method constants, e.g. `list(LB = 3, U = 10, rmax = 0.2)`.
#' @param prior Prior of length `2^K`; uniform when omitted.
#' @param truth True patterns (`N x K`); needed for PMR / AMR in `p01_indices()`.
#' @param first_item Optional fixed first item (length N, in 1..J). When given it
#'   replaces the `start` rule for item 1; **use it to fix item 1 across methods**.
#'   With `first_item` the **K start-up steps of Q/R are still all kept**
#'   (only rule-chosen items are counted), so start-up is one item longer.
#'   Optional fixed first item (length N, in 1..J), overriding `start`.
#' @param R Only for `start = "R"`: a `K x K` 0/1 matrix, row k is item k's target.
#'   Default `NULL` is the identity (item k targets attribute k).
#'   Optional `K x K` matrix for the `"R"` start-up rule.
#' @param seed Random seed.
#' @param curve Whether to accumulate per-item hit records for [p01_precision_curve()] (default
#'   `TRUE`); `FALSE` skips the bookkeeping and saves memory.
#' @param bank A `p01_bank`.
#' @param data `N x J` 0/1 response matrix; column order must match the row
#'   order of `bank$Q`.
#' @param selection Selection method name, see [p01_methods()].
#' @param estimator Attribute estimator: `"MAP"`, `"EAP"` or `"MLE"`.
#' @param termination Termination rule created by `p01_stop_*()`.
#' @param start Start rule: `"random"`, `"Q"` or `"R"`.
#' @param args Method constants, e.g. `list(LB = 3, U = 10, rmax = 0.2)`.
#' @param prior Prior of length `2^K`; uniform when omitted.
#' @param truth True attribute patterns (`N x K`); needed for PMR / AMR in
#'   [p01_indices()].
#' @param seed Random seed.
#' @param curve Whether to accumulate the per-item hit records used by
#'   [p01_precision_curve()] (default `TRUE`). `FALSE` skips the bookkeeping
#'   entirely and saves memory.
#'
#' @section Argument order:
#'   The four modules' `run()` argument orders **differ**: this module is
#'   `(bank, data, selection, estimator, termination, start, ...)`,
#'   the polytomous modules are `(bank, data, selection, termination, quota, estimator, ...)`.
#'   **Always call by argument name**; do not pass `estimator` / `termination` by position.
#' @return A `p01_result` with fields:
#'   * `est`: `N x K` attribute estimates
#'   * `post`: `N x 2^K` final posterior
#'   * `administered`, `responses`: items and responses per examinee
#'   * `test_length`: test length per examinee
#'   * `bank`, `truth`, `selection`, `estimator`, `termination`, `start`
#' @return A `p01_result` with fields:
#'   * `est`: `N x K` attribute estimates
#'   * `post`: `N x 2^K` final posterior
#'   * `administered`, `responses`: items and responses per examinee
#'   * `test_length`: test length per examinee
#'   * `bank`, `truth`, `selection`, `estimator`, `termination`, `start`
#'
#' @examples
#' Q  <- p01_gen_Q(K = 3, J = 20, seed = 1)
#' gs <- cbind(g = rep(0.15, 20), s = rep(0.10, 20))
#' bank <- p01_gen_bank(Q, gs.parm = gs)
#' d  <- p01_gen_data(Q, N = 30, gs.parm = gs, seed = 2)
#' out <- p01_run(bank, d$dat, selection = "PWKL",
#'                termination = p01_stop_fixed(10), truth = d$attribute,
#'                seed = 3)
#' p01_indices(out)
#' @export
p01_run <- function(bank, data,
                    selection = "PWKL",
                    estimator = c("MAP", "EAP", "MLE"),
                    termination = p01_stop_fixed(20L),
                    start = c("random", "Q", "R"),
                    args = list(),
                    prior = NULL, truth = NULL, seed = NULL,
                    first_item = NULL,
                    R = NULL,
                    curve = TRUE) {
  if (!inherits(bank, "p01_bank")) .cdcat_abort("`bank` must be a p01_bank.")
  estimator <- match.arg(estimator)
  start <- match.arg(start)
  if (!inherits(termination, "p01_stop")) {
    .cdcat_abort("`termination` must be created by `p01_stop_*()`.")
  }
  selection <- .p01_check_method(selection)
  if (!is.logical(curve) || length(curve) != 1L || is.na(curve)) {
    .cdcat_abort("`curve` must be TRUE or FALSE.")
  }

  data <- as.matrix(data)
  if (!is.numeric(data)) .cdcat_abort("`data` must be a numeric matrix.")
  if (ncol(data) != bank$J) {
    .cdcat_abort("`data` has ", ncol(data), " columns, but the bank has ", bank$J, " items.")
  }
  if (anyNA(data)) .cdcat_abort("`data` contains NA.")
  if (any(data < 0 | data > 1)) .cdcat_abort("`data` may only contain 0 and 1.")

  if (!is.null(seed)) set.seed(seed)

  N <- nrow(data)
  L <- nrow(bank$ks)
  K <- bank$K

  prior <- prior %||% rep(1 / L, L)
  if (length(prior) != L) {
    .cdcat_abort("`prior` must have one value per attribute pattern (", L, ").")
  }
  prior <- prior / sum(prior)

  if (!is.null(truth)) {
    truth <- as.matrix(truth)
    storage.mode(truth) <- "integer"
    if (!identical(dim(truth), c(N, K))) {
      .cdcat_abort("`truth` must be a ", N, " x ", K, " matrix.")
    }
  }

  if (!is.null(first_item)) {
    first_item <- as.integer(first_item)
    if (length(first_item) != N || anyNA(first_item) ||
        any(first_item < 1L | first_item > bank$J)) {
      .cdcat_abort("`first_item` must be a vector of N integers in 1..", bank$J, ".")
    }
  }

  est          <- matrix(NA_integer_, N, K, dimnames = list(NULL, colnames(bank$ks)))
  post_out     <- matrix(NA_real_, N, L)
  administered <- vector("list", N)
  responses    <- vector("list", N)
  test_length  <- integer(N)

  max_len <- termination$max_length

  ## A fixed length larger than the bank is a design error and stops the run;
  ## for variable-length rules the cap is only a safety net, so a warning is
  ## enough.
  if (termination$type == "fixed" && termination$length > bank$J) {
    .cdcat_abort("The fixed test length (", termination$length,
                 ") exceeds the number of items in the bank (", bank$J, ").")
  }
  if (max_len > bank$J) {
    warning("The maximum test length (", max_len, ") exceeds the number of items in ",
            "the bank (", bank$J, "); at most ", bank$J, " items can be administered.",
            call. = FALSE)
  }

  exposed <- integer(bank$J)
  t_begin <- Sys.time()

  ## Per-item hits: hit_pattern[i, k] is whether examinee i's pattern is exactly
  ## hit_attr[i, k] is the number of correctly estimated attributes. Lengths differ across examinees,
  ## Per-item hit records: hit_pattern[i, k] says whether examinee i's pattern is
  ## exactly right after k items, hit_attr counts the correct attributes. With a
  ## variable length the two examinees differ, so the matrix is padded with NA
  ## beyond each one's test length.
  hit_pat <- if (curve) matrix(NA, N, max_len) else NULL
  hit_att <- if (curve) matrix(NA_integer_, N, max_len) else NULL
  n_steps <- integer(N)

  for (i in seq_len(N)) {
    k_rule <- 0L        # items chosen by the Q/R rule (fixed first item excluded)
    post  <- prior
    lik   <- rep(1, L)
    used  <- integer(0)
    given <- integer(0)
    cur   <- NULL

    for (t in seq_len(max_len)) {
      cand <- setdiff(seq_len(bank$J), used)
      if (!length(cand)) break

      if (t == 1L && !is.null(first_item)) {
        ## Fixed first item: methods are only comparable on the same first items
        it <- first_item[i]
      } else if (start %in% c("Q", "R") && k_rule < K) {
        ## Start-up: pick the item by the target Q-vector.
        ## `k_rule` counts only **rule-chosen** items, so with first_item the
        ## start-up does not lose a step (each of the K attributes is still targeted).
        k_rule <- k_rule + 1L
        ctx <- .p01_ctx(bank, used, given, exposed, i - 1L, t - 1L, max_len)
        target <- p01_startup_target(bank, start, ctx, k_rule, R %||% args$R)
        score  <- p01_startup_score(bank, target)[cand]
        it <- cand[which.max(score)]
      } else if (t == 1L && start == "random") {
        ## The first item is random
        it <- cand[sample.int(length(cand), 1L)]
      } else {
        ctx <- .p01_ctx(bank, used, given, exposed, i - 1L, t - 1L, max_len)
        it <- p01_select(bank, selection, args, cand, post, cur, ctx)
      }

      used  <- c(used, it)
      r     <- as.integer(data[i, it])
      p     <- bank$p1[it, ]
      lik   <- lik * if (r == 1L) p else 1 - p
      post  <- p01_update(post, p, r)
      cur   <- p01_estimate(post, bank$ks, estimator, lik = lik)
      given <- c(given, r)

      n_steps[i] <- t
      if (curve && !is.null(truth)) {
        hit_pat[i, t] <- all(cur == truth[i, ])
        hit_att[i, t] <- sum(cur == truth[i, ])
      }

      ctx_stop <- .p01_ctx(bank, used, given, exposed, i - 1L, t, max_len)
      if (.p01_should_stop(termination, post, t, bank, ctx_stop)) break
    }

    est[i, ]          <- cur
    post_out[i, ]     <- post
    administered[[i]] <- used
    responses[[i]]    <- given
    test_length[i]    <- length(used)
    exposed[used]     <- exposed[used] + 1L
  }

  out <- structure(
    list(est = est, post = post_out,
         administered = administered, responses = responses,
         test_length = test_length, bank = bank, truth = truth,
         selection = selection, estimator = estimator, start = start,
         first_item = first_item,
         R = R,
         termination = termination, args = args, params = bank$params,
         n_steps = n_steps, hit_pattern = hit_pat, hit_attr = hit_att,
         elapsed = as.numeric(difftime(Sys.time(), t_begin, units = "secs")),
         call = match.call()),
    class = "p01_result"
  )
  ## `elapsed` is the historical name; `time` matches the other modules
  out$time <- out$elapsed
  out
}


#' @export
print.p01_result <- function(x, ...) {
  cat("<p01_result>\n")
  cat("  Examinees  :", nrow(x$est), "\n")
  cat("  Attributes :", ncol(x$est), "\n")
  cat("  Selection  :", x$selection, "\n")
  cat("  Estimator  :", x$estimator, "\n")
  cat("  Start rule :", x$start, "\n")
  cat("  Termination:", x$termination$type, "\n")
  cat("  Test length: mean", round(mean(x$test_length), 2),
      ", range", min(x$test_length), "-", max(x$test_length), "\n")
  cat("  Elapsed    :", round(x$elapsed, 1), "s\n")
  invisible(x)
}

#' @export
summary.p01_result <- function(object, ...) {
  s <- list(
    n          = nrow(object$est),
    K          = ncol(object$est),
    selection  = object$selection,
    estimator  = object$estimator,
    start      = object$start,
    stop       = object$termination$type,
    test_length = summary(object$test_length),
    exposure   = tabulate(unlist(object$administered),
                          nbins = object$bank$J) / nrow(object$est)
  )
  if (!is.null(object$truth)) {
    truth <- as.matrix(object$truth)
    s$PMR <- mean(rowSums(abs(object$est - truth)) == 0)
    s$AMR <- mean(object$est == truth)
  }
  class(s) <- "summary.p01_result"
  s
}

#' @export
print.summary.p01_result <- function(x, ...) {
  cat("<summary.p01_result>\n")
  cat("  Examinees ", x$n, ", attributes ", x$K, "; selection ", x$selection,
      ", estimator ", x$estimator, ", termination ", x$stop, "\n")
  cat("  Test length:", paste(names(x$test_length), x$test_length, sep = "=",
                     collapse = "  "), "\n")
  cat("  Exposure: max ", round(max(x$exposure), 3),
      ", items never used ", sum(x$exposure == 0), "\n")
  if (!is.null(x$PMR)) {
    cat("  PMR:", round(x$PMR, 3), "   AMR:", round(x$AMR, 3), "\n")
  }
  invisible(x)
}

#' @export
as.data.frame.p01_result <- function(x, row.names = NULL, optional = FALSE,
                                     ...) {
  ## Same shape as n01 / ppoly / npoly: id, length, pattern, true pattern,
  ## The same shape as the other three modules.
  K  <- ncol(x$est)
  df <- data.frame(
    id          = seq_len(nrow(x$est)),
    test_length = x$test_length,
    pattern     = apply(x$est, 1L, paste0, collapse = ""),
    stringsAsFactors = FALSE
  )
  if (!is.null(x$truth)) {
    df$true_pattern <- apply(x$truth, 1L, paste0, collapse = "")
    df$correct <- df$pattern == df$true_pattern
  }
  for (k in seq_len(K)) {
    df[[paste0("est_A", k)]] <- x$est[, k]
    if (!is.null(x$truth)) df[[paste0("true_A", k)]] <- x$truth[, k]
  }
  df$selection <- x$selection
  df$estimator <- x$estimator
  df
}
