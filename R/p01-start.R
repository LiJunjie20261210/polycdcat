# =============================================================================
# p01-start.R  --  start rules (how the first K items are chosen)
# -----------------------------------------------------------------------------
# The selection index only really matters from item K+1; the first K items may
# follow one of three rules:
#
#   random  fully random (default; handled directly in p01-run.R)
#   Q       Q-optimal: for item k find the item whose Q-vector is closest to e_k;
#           attributes of answered items are kept with probability 0.5 (as in the reference implementation)
#   random  completely random (default; handled in p01-run.R)
#   Q       Q-optimal: for item k find a Q-vector as close to e_k as possible;
#           attributes already answered are kept with probability 0.5
#   R       reachability: for item k take row k of R as the target Q-vector
#           (R = I by default)
#
# Both rules reduce to: compute the target Q-vector, then score every item by
# its distance to that target.
# =============================================================================


#' Start-up "target Q-vector"
#'
#' @param bank An item bank.
#' @param rule `"Q"` or `"R"`.
#' @param ctx Administration context.
#' @param k Current item number (starting from 1).
#' @param R Reachability matrix, used when `rule = "R"`; defaults to the identity matrix.
#' @return A length-K 0/1 integer vector.
#' @param bank Bank.
#' @param rule `"Q"` or `"R"`.
#' @param ctx Administration context.
#' @param k Which item is being chosen (1-based).
#' @param R Reachability matrix, used when `rule = "R"`; identity by default.
#' @return Integer 0/1 vector of length K.
#' @examples
#' Q    <- p01_gen_Q(K = 3, J = 8, seed = 1)
#' bank <- p01_gen_bank(Q, model = "DINA", gs.parm = c(0.15, 0.15))
#' ctx  <- list(administered = integer(0), responses = integer(0),
#'              exposed = rep(0L, bank$J), n_done = 0L, t = 0L, max_len = 10L)
#'
#' p01_startup_target(bank, "Q", ctx, 1L)      # item 1 targets only A1
#' p01_startup_target(bank, "Q", ctx, 1L)      # item 1 targets A1 only
#' p01_startup_target(bank, "R", ctx, 2L,      # custom R matrix
#'                    R = diag(3))
#' p01_startup_target(bank, "random", ctx, 1L) # all zero: random start-up
#' p01_startup_target(bank, "random", ctx, 1L) # all 0: random start-up
#' @export
p01_startup_target <- function(bank, rule, ctx, k, R = NULL) {
  K <- bank$K
  if (rule == "R") {
    R <- R %||% diag(K)
    R <- matrix(as.integer(R), nrow = K, ncol = K)
    return(as.integer(R[k, ]))
  }

  ## "Q" rule: item k targets attribute k alone; earlier responses are kept
  ## with probability 0.5
  target <- integer(K)
  target[k] <- 1L
  if (k > 1L) {
    n_prev <- min(k - 1L, length(ctx$responses))
    if (n_prev > 0L) {
      keep <- as.integer(stats::rbinom(n_prev, 1L, 0.5)) *
        as.integer(ctx$responses[seq_len(n_prev)])
      target[seq_len(n_prev)] <- pmax(target[seq_len(n_prev)], keep)
    }
  }
  target
}


#' Closeness of items to the target Q-vector
#'
#' An exact match scores 1; when nothing matches, items are ranked by the
#' negative number of differing attributes (larger is better).
#'
#' @param bank An item bank.
#' @param target Target Q-vector.
#' @return A numeric vector of length J.
#' @param bank Bank.
#' @param target Target Q-vector.
#' @return Numeric vector of length J.
#' @examples
#' Q    <- p01_gen_Q(K = 3, J = 8, seed = 1)
#' bank <- p01_gen_bank(Q, model = "DINA", gs.parm = c(0.15, 0.15))
#'
#' target <- c(1L, 0L, 0L)
#' s <- p01_startup_score(bank, target)
#' length(s) == bank$J
#' range(s)
#' @export
p01_startup_score <- function(bank, target) {
  gap <- rowSums(abs(sweep(bank$Q, 2L, target, "-")))
  hit <- as.integer(gap == 0)
  if (any(hit == 1L)) return(as.numeric(hit))
  as.numeric(-gap)
}


