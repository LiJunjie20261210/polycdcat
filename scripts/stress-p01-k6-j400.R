# =============================================================================
# p01 压力测试（专项）：K = 6，J = 400，模型 RRUM / GDINA
#   其余条件照旧：N = 300，g,s ~ U(0.05, 0.15)，LB = 4，U = 10
#   10 选题 × 3 启动 × 6 终止 = 180 组合/模型
# 用法：Rscript stress-p01-k6-j400.R <MODEL>
# =============================================================================
suppressPackageStartupMessages({
  if (requireNamespace("pkgload", quietly = TRUE)) pkgload::load_all(".", quiet = TRUE)
  else library(polycdcat)
})

## 模型从环境变量 K6MODEL 读取；没设就用命令行参数；都没有则 RRUM
args_cli <- commandArgs(trailingOnly = TRUE)
MODEL <- Sys.getenv("K6MODEL", "")
if (!nzchar(MODEL)) MODEL <- if (length(args_cli) >= 1L) args_cli[1] else "RRUM"
stopifnot(MODEL %in% c("RRUM", "GDINA"))

CFG <- list(
  K = 6L, J = 400L, N = 300L,
  g_range = c(0.05, 0.15),
  LB = 4, U = 10, rmax = 0.2,
  seed_Q = 106L, seed_gs = 206L, seed_dt = 306L, seed_run = 11L
)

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

ok <- 0L; bad <- 0L; fail_log <- character(0)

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

cat("\n", strrep("=", 74), "\n", sep = "")
cat(" K=6 J=400 ", MODEL, "  N=", CFG$N, "  LB=", CFG$LB, "  U=", CFG$U, "\n", sep = "")
cat(" 10 选题 × 3 启动 × 6 终止 = 180 组合\n", sep = "")
cat(strrep("=", 74), "\n", sep = "")

set.seed(CFG$seed_gs)
Q  <- p01_gen_Q(K = CFG$K, J = CFG$J, seed = CFG$seed_Q)
gs <- cbind(g = stats::runif(CFG$J, CFG$g_range[1], CFG$g_range[2]),
            s = stats::runif(CFG$J, CFG$g_range[1], CFG$g_range[2]))
cat("生成题库（", MODEL, "，J=", CFG$J, "）... ", sep = "")
bank <- p01_gen_bank(Q, model = MODEL, gs.parm = gs)
dat  <- p01_gen_data(Q, N = CFG$N, model = MODEL, gs.parm = gs,
                     seed = CFG$seed_dt)
cat("完成\n")
cat("属性覆盖：每题平均测 ", round(mean(rowSums(Q)), 2), " 个属性；",
    "单属性题 ", sum(rowSums(Q) == 1L), " 道\n", sep = "")

out_dir <- "E:/R包开发/cdcat/scripts/results"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
csv <- file.path(out_dir, paste0("stress-p01-k6-j400-", MODEL, "-",
                                 format(Sys.time(), "%Y%m%d-%H%M"), ".csv"))

t0 <- Sys.time()
res <- list()
for (m in METHODS) {
  for (st in STARTS) {
    for (tn in names(STOPS)) {
      lab <- paste(MODEL, m, st, tn, sep = "/")
      o <- tryCatch(
        p01_run(bank, dat$dat, selection = m, estimator = "MAP",
                termination = STOPS[[tn]], start = st,
                args = list(W = rep(1, CFG$K), LB = CFG$LB, U = CFG$U,
                            rmax = CFG$rmax),
                truth = dat$attribute, seed = CFG$seed_run),
        error = function(e) e)
      if (inherits(o, "error")) {
        bad <- bad + 1L; fail_log <- c(fail_log, paste0(lab, ": ", conditionMessage(o)))
        next
      }
      if (chk(o, CFG$J, CFG$K, STOPS[[tn]]$max_length, lab)) ok <- ok + 1L
      else bad <- bad + 1L
      idx <- p01_indices(o)
      res[[length(res) + 1L]] <- data.frame(
        K = CFG$K, model = MODEL, J = CFG$J, method = m, start = st, stop = tn,
        mean_len = mean(o$test_length),
        pccr = unname(idx[["PMR"]]), amr = unname(idx[["AMR"]]),
        maxexp = unname(idx[["exposure_max"]]),
        unused = unname(idx[["unused_items"]]),
        chi2 = unname(idx[["chi2"]]), tor = unname(idx[["TOR"]]),
        stringsAsFactors = FALSE)
    }
  }
  # 每完成一个方法写一次盘，防中断丢结果
  if (length(res)) {
    utils::write.csv(do.call(rbind, res), csv, row.names = FALSE,
                     fileEncoding = "UTF-8")
  }
  cat("  [", m, "] 完成，累计通过 ", ok, "，用时 ",
      round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " 分钟\n", sep = "")
}

cat("\n", strrep("-", 74), "\n", sep = "")
cat("通过 ", ok, "，失败 ", bad, "，总用时 ",
    round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " 分钟\n", sep = "")
if (length(fail_log)) cat(paste("  ", fail_log, collapse = "\n"), "\n")
cat("结果:", csv, "\n", sep = "")
