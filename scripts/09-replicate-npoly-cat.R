# =============================================================================
# 09-replicate-npoly-cat.R  —  npoly 的 CAT 复现（本研究自己的设计）
# -----------------------------------------------------------------------------
# 与 ppoly 的复现分开：那边是参数方法，这边是非参数方法。
#
# 条件：
#   K = 5，J = 150，每题 3 类别（2 步）
#   标定样本 N0 = 200（独立抽样，不参与施测）
#   施测样本 N ∈ {100, 300, 1000}（嵌套：大样本的前 N 行就是小样本）
#   定长 L ∈ {10, 20}
#   方法：MD_NDI / GMD_NDI / RANDOM
#   首题：三种方法固定为同一批
#
# 用法：
#   Rscript scripts/09-replicate-npoly-cat.R
#   NPOLY_FAST=1 Rscript ...     # 只跑 N ∈ {100,300}
# =============================================================================

suppressPackageStartupMessages({
  if (requireNamespace("pkgload", quietly = TRUE)) pkgload::load_all(".", quiet = TRUE)
  else library(polycdcat)
})

FAST <- identical(Sys.getenv("NPOLY_FAST"), "1")

CFG <- list(
  K = 5L, J = 150L, N0 = 200L,
  Ns = if (FAST) c(100L, 300L) else c(100L, 300L, 1000L),
  Ls = c(10L, 20L),
  methods = c("MD_NDI", "GMD_NDI", "RANDOM"),
model = toupper(Sys.getenv("NPOLY_MODEL", "DINA")),
  gs.parm = c(0.15, 0.15),
  seed_qc = 301L, seed_cal = 302L, seed_dat = 303L,
  seed_first = 304L, seed_run = 305L
)

cat("\n", strrep("=", 74), "\n", sep = "")
cat(" npoly CAT 复现：J = ", CFG$J, "，K = ", CFG$K, "，N0 = ", CFG$N0,
    "，N ∈ {", paste(CFG$Ns, collapse = ", "), "}，L ∈ {",
    paste(CFG$Ls, collapse = ", "), "}\n", sep = "")
cat(strrep("=", 74), "\n", sep = "")
cat(" 数据生成模型：", CFG$model, "\n", sep = "")

## ---- 1. 题库 --------------------------------------------------------------
Qc <- npoly_gen_qc <- npoly_gen_Qc(J = CFG$J, K = CFG$K,
                                   restricted = TRUE, seed = CFG$seed_qc)
cat("\n[1] Qc：", nrow(Qc), " 步，每题平均测 ",
    round(mean(rowSums(Qc[, -(1:2)])), 2), " 个属性\n", sep = "")

## 按 CFG$model 生成数据：DINA 用 gs.parm，GDINA 用 catprob.parm
CP <- lapply(seq_len(nrow(Qc)), function(s) {
  Kj <- sum(Qc[s, -(1:2)])
  seq(0.1, 0.9, length.out = 2^Kj)
})
gen <- function(N, seed) {
  if (identical(CFG$model, "GDINA"))
    npoly_gen_data(Qc, N = N, model = "GDINA", catprob.parm = CP, seed = seed)
  else
    npoly_gen_data(Qc, N = N, model = "DINA", gs.parm = CFG$gs.parm, seed = seed)
}

## ---- 2. 标定样本（独立）--------------------------------------------------
t0 <- Sys.time()
d_cal <- gen(CFG$N0, CFG$seed_cal)
bank <- npoly_calibrate(d_cal$dat, Qc)
cal <- bank$calibration
cat("[2] 标定：", cal$iterations, " 轮，",
    round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1), " 秒；权重 ",
    cal$n_weights, " 个（=1 ", sprintf("%.1f%%", 100 * cal$at_one), "，中间 ",
    sprintf("%.1f%%", 100 * cal$in_between), "）\n", sep = "")

## ---- 3. 施测样本（一次生成，按 N 取前若干行）------------------------------
Nmax <- max(CFG$Ns)
d_all <- gen(Nmax, CFG$seed_dat)
set.seed(CFG$seed_first)
FIRST <- sample.int(CFG$J, 1000L, replace = TRUE)   # 固定长度，保证嵌套可复现

## ---- 4. 跑所有组合 --------------------------------------------------------
res <- list()
curves <- list()
for (N in CFG$Ns) {
  dd  <- d_all$dat[seq_len(N), , drop = FALSE]
  tru <- d_all$attribute[seq_len(N), , drop = FALSE]
  fi  <- FIRST[seq_len(N)]
  for (L in CFG$Ls) {
    for (m in CFG$methods) {
      t0 <- Sys.time()
      out <- npoly_run(bank, dd, selection = m,
                       termination = npoly_stop_fixed(L),
                       truth = tru, first_item = fi, seed = CFG$seed_run)
      sec <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
      idx <- npoly_indices(out)
      sa  <- npoly_score_accuracy(out)
      cat(sprintf("  N=%4d L=%2d %-8s %6.1f 秒  PMR=%.4f  AMR=%.4f  cor=%.4f\n",
                  N, L, m, sec, idx[["PMR"]], idx[["AMR"]], sa[["cor"]]))
      res[[length(res) + 1L]] <- data.frame(
        N = N, L = L, method = m,
        PMR = unname(idx[["PMR"]]), AMR = unname(idx[["AMR"]]),
        score_cor = unname(sa[["cor"]]), score_mae = unname(sa[["mae"]]),
        exposure_max = unname(idx[["exposure_max"]]),
        unused_items = unname(idx[["unused_items"]]),
        TOR = unname(idx[["TOR"]]), chi2 = unname(idx[["chi2"]]),
        sec = sec, stringsAsFactors = FALSE)
      cv <- npoly_precision_curve(out)
      cv$N <- N; cv$L <- L; cv$method <- m
      curves[[length(curves) + 1L]] <- cv[, c("N", "L", "method", "test_length",
                                              "n_at_length", "n_end", "PMR", "AMR")]
    }
  }
}
res <- do.call(rbind, res)

## ---- 5. 汇总 --------------------------------------------------------------
cat("\n", strrep("-", 74), "\n", sep = "")
cat("[3] PMR：方法 × 条件\n")
res$cond <- sprintf("N%04d_L%02d", res$N, res$L)
w <- reshape(res[, c("method", "cond", "PMR")],
             idvar = "method", timevar = "cond", direction = "wide")
names(w) <- sub("^PMR\\.", "", names(w))
print(w, row.names = FALSE, digits = 4)

cat("\n[4] 各条件下 PMR 的排序\n")
for (N in CFG$Ns) for (L in CFG$Ls) {
  s <- res[res$N == N & res$L == L, ]
  s <- s[order(-s$PMR), ]
  cat("  N=", N, " L=", L, ": ",
      paste(s$method, sprintf("%.4f", s$PMR), sep = "=", collapse = " > "),
      "\n", sep = "")
}

out_dir <- "scripts/results"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
stamp <- format(Sys.time(), "%Y%m%d-%H%M")
f  <- file.path(out_dir, paste0("replicate-npoly-cat-", stamp, ".csv"))
fc <- file.path(out_dir, paste0("replicate-npoly-cat-", stamp, "-curve.csv"))
utils::write.csv(res, f, row.names = FALSE, fileEncoding = "UTF-8")
utils::write.csv(do.call(rbind, curves), fc, row.names = FALSE,
                 fileEncoding = "UTF-8")
cat("\n  结果已保存 / saved:", f, "\n")
cat("  曲线已保存 / curve:", fc, "\n")

## ---- 6. 自动判定 ----------------------------------------------------------
cat("\n[5] 自动判定\n")
bad <- 0L
for (N in CFG$Ns) for (L in CFG$Ls) {
  s <- res[res$N == N & res$L == L, ]
  md <- s$PMR[s$method == "MD_NDI"]; rd <- s$PMR[s$method == "RANDOM"]
  gm <- s$PMR[s$method == "GMD_NDI"]
  if (md <= rd) { cat("  !! N=", N, " L=", L, " MD_NDI 未优于 RANDOM\n", sep = ""); bad <- bad + 1L }
  if (gm < rd)  { cat("  !! N=", N, " L=", L, " GMD_NDI 低于 RANDOM\n", sep = ""); bad <- bad + 1L }
}
if (bad == 0L) cat("  OK  所有条件下非参数选题均不劣于随机\n")
if (bad > 0L) quit(status = 1L)
