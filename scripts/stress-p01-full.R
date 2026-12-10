# =============================================================================
# p01 全量压力测试
#   结构：K ∈ {4,5,6} × 模型 ∈ {DINA, DINO, RRUM, GDINA} = 12 个题库条件
#   每个条件：10 选题 × 3 启动 × 6 终止 = 180 个组合
#   合计 2160 个组合
#   设定：N = 300，J = 10K，g,s ~ U(0.05, 0.15)，LB = 4，U = 10
# =============================================================================
suppressPackageStartupMessages({
  if (requireNamespace("pkgload", quietly = TRUE)) pkgload::load_all(".", quiet = TRUE)
  else library(polycdcat)
})

PILOT <- identical(Sys.getenv("PILOT"), "1")   # PILOT=1 只跑第一个结构条件
WORKER   <- as.integer(Sys.getenv("WORKER", "0"))    # 0 = 不拆分
NWORKERS <- as.integer(Sys.getenv("NWORKERS", "1"))
## 环境变量覆盖：只跑某些 K / 用固定 J / 只跑某些模型
K_ONLY   <- Sys.getenv("K_ONLY", "")
M_ONLY   <- Sys.getenv("MODELS", "")
J_FIXED  <- as.integer(Sys.getenv("J_FIXED", "0"))

CFG <- list(
  Ks      = 4:6,
  models  = c("DINA", "DINO", "RRUM", "GDINA"),
  N       = 300L,
  J_per_K = 10L,
  g_range = c(0.05, 0.15),
  LB      = 4,
  U       = 10,
  rmax    = 0.2,        # MLGDI 的曝光率上限，用默认
  seed_Q  = 100L,
  seed_gs = 200L,
  seed_dt = 300L,
  seed_run = 11L
)
if (nzchar(K_ONLY)) CFG$Ks <- as.integer(strsplit(K_ONLY, ",")[[1]])
if (nzchar(M_ONLY)) CFG$models <- strsplit(M_ONLY, ",")[[1]]
if (J_FIXED > 0L) CFG$J_per_K <- J_FIXED

STARTS  <- c("random", "Q", "R")
METHODS <- p01_methods()$method
STOPS <- list(
  fixed  = p01_stop_fixed(10L),
  MDRM   = p01_stop_mdrm(0.8, max_length = 25L),
  DRDSM  = p01_stop_drdsm(0.8, 0.2, max_length = 25L),
  minmax = p01_stop_minmax(0.85, max_length = 25L),
  dual   = p01_stop_dual(0.8, 0.2, max_length = 25L),
  ndbi   = p01_stop_ndbi(0.2, 0.5, max_length = 25L)
)

ok <- 0L; bad <- 0L
fail_log <- character(0)

chk <- function(out, J, K, max_len, lab) {
  e <- character(0)
  if (!inherits(out, "p01_result")) e <- c(e, "非 p01_result")
  if (any(out$test_length < 1L)) e <- c(e, "题量<1")
  if (any(out$test_length > max_len)) e <- c(e, "超 max_length")
  if (any(out$test_length > J)) e <- c(e, "超题库")
  adm <- unlist(out$administered)
  if (length(adm) && any(adm < 1L | adm > J)) e <- c(e, "题号越界")
  if (any(vapply(out$administered, anyDuplicated, integer(1)) > 0L))
    e <- c(e, "重复施测")
  if (anyNA(out$est) || !all(out$est %in% c(0L, 1L))) e <- c(e, "est 异常")
  if (ncol(out$est) != K) e <- c(e, "est 列数")
  if (anyNA(out$post) || any(abs(rowSums(out$post) - 1) > 1e-8))
    e <- c(e, "post 异常")
  if (length(e)) {
    cat("    !! ", lab, ": ", paste(e, collapse = "; "), "\n", sep = "")
    return(FALSE)
  }
  TRUE
}

out_dir <- "E:/R包开发/cdcat/scripts/results"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
csv <- file.path(out_dir, paste0("stress-p01-full-",
                                 format(Sys.time(), "%Y%m%d-%H%M"),
                                 if (NWORKERS > 1L) paste0("-w", WORKER) else "",
                                 ".csv"))
first_write <- TRUE

structures <- expand.grid(K = CFG$Ks, model = CFG$models, stringsAsFactors = FALSE)
if (PILOT) structures <- structures[1, , drop = FALSE]
if (NWORKERS > 1L && WORKER >= 1L) {
  keep <- ((seq_len(nrow(structures)) - 1L) %% NWORKERS) + 1L == WORKER
  structures <- structures[keep, , drop = FALSE]
  cat("工人 ", WORKER, "/", NWORKERS, " 负责 ", nrow(structures), " 个结构条件\n", sep = "")
}

cat("\n", strrep("=", 74), "\n", sep = "")
cat(" p01 全量压力测试", if (PILOT) "（PILOT）" else "", "\n", sep = "")
cat(" 结构条件 ", nrow(structures), " 个 × 每个 180 组合 = ",
    nrow(structures) * 180L, " 个组合\n", sep = "")
cat(" N = ", CFG$N, "，J = ", CFG$J_per_K, "K，g,s ~ U(",
    CFG$g_range[1], ", ", CFG$g_range[2], ")，LB = ", CFG$LB,
    "，U = ", CFG$U, "\n", sep = "")
cat(strrep("=", 74), "\n", sep = "")

t0_all <- Sys.time()
for (s in seq_len(nrow(structures))) {
  K <- structures$K[s]; mdl <- structures$model[s]
  J <- if (J_FIXED > 0L) J_FIXED else CFG$J_per_K * K
  set.seed(CFG$seed_gs + K)
  Q  <- p01_gen_Q(K = K, J = J, seed = CFG$seed_Q + K)
  gs <- cbind(g = stats::runif(J, CFG$g_range[1], CFG$g_range[2]),
              s = stats::runif(J, CFG$g_range[1], CFG$g_range[2]))
  bank <- p01_gen_bank(Q, model = mdl, gs.parm = gs)
  dat  <- p01_gen_data(Q, N = CFG$N, model = mdl, gs.parm = gs,
                       seed = CFG$seed_dt + K)

  cat("\n[", s, "/", nrow(structures), "] K=", K, " J=", J, " ", mdl,
      " ... ", sep = "")
  t0 <- Sys.time(); n_ok <- 0L
  res <- list()
  for (m in METHODS) {
    for (st in STARTS) {
      for (tn in names(STOPS)) {
        lab <- paste(K, mdl, m, st, tn, sep = "/")
        o <- tryCatch(
          p01_run(bank, dat$dat, selection = m, estimator = "MAP",
                  termination = STOPS[[tn]], start = st,
                  args = list(W = rep(1, K), LB = CFG$LB, U = CFG$U,
                              rmax = CFG$rmax),
                  truth = dat$attribute, seed = CFG$seed_run),
          error = function(e) e)
        if (inherits(o, "error")) {
          bad <- bad + 1L
          fail_log <- c(fail_log, paste0(lab, ": ", conditionMessage(o)))
          next
        }
        if (chk(o, J, K, STOPS[[tn]]$max_length, lab)) { ok <- ok + 1L; n_ok <- n_ok + 1L }
        else bad <- bad + 1L
        idx <- p01_indices(o)
        res[[length(res) + 1L]] <- data.frame(
          K = K, model = mdl, J = J, method = m, start = st, stop = tn,
          mean_len = mean(o$test_length),
          pccr = unname(idx[["PMR"]]), amr = unname(idx[["AMR"]]),
          maxexp = unname(idx[["exposure_max"]]),
          unused = unname(idx[["unused_items"]]),
          chi2 = unname(idx[["chi2"]]), tor = unname(idx[["TOR"]]),
          stringsAsFactors = FALSE)
      }
    }
  }
  res <- do.call(rbind, res)
  cat(n_ok, "/180 通过，用时 ",
      round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 0), " 秒\n", sep = "")

  if (!is.null(res)) {
    utils::write.csv(res, csv, row.names = FALSE, fileEncoding = "UTF-8",
                     append = !first_write)
    first_write <- FALSE
  }
}

cat("\n", strrep("-", 74), "\n", sep = "")
cat("总计通过 ", ok, "，失败 ", bad, "，用时 ",
    round(as.numeric(difftime(Sys.time(), t0_all, units = "mins")), 1), " 分钟\n", sep = "")
if (length(fail_log)) cat(paste("  ", fail_log, collapse = "\n"), "\n")
cat("结果:", csv, "\n", sep = "")
