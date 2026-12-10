# =============================================================================
# npoly-smoke.R  —  小规模冒烟复现
#                   small-scale end-to-end smoke run for the npoly module
# -----------------------------------------------------------------------------
# 目的：在真实一点的规模下确认整条链路能跑通、耗时可控，
#       再决定是否跑正式复现（论文 2 的 Study 1 + 自己的 CAT）。
#
# 条件：
#   K = 5，J = 60，每题 3 类别（2 步）
#   标定样本 N0 = 200（独立），施测样本 N = 300
#   定长 L = 10
#   方法：MD_NDI / GMD_NDI / RANDOM
#
# 用法：
#   Rscript scripts/npoly-smoke.R
# =============================================================================

suppressPackageStartupMessages({
  if (requireNamespace("pkgload", quietly = TRUE)) pkgload::load_all(".", quiet = TRUE)
  else library(polycdcat)
})

CFG <- list(K = 5L, J = 60L, N0 = 200L, N = 300L, L = 10L,
            model = "DINA", gs.parm = c(0.15, 0.15),
            seed_qc = 101L, seed_cal = 102L, seed_dat = 103L,
            seed_first = 104L, seed_run = 105L)

cat("\n", strrep("=", 70), "\n", sep = "")
cat(" npoly 冒烟复现：J = ", CFG$J, "，K = ", CFG$K, "，N0 = ", CFG$N0,
    "，N = ", CFG$N, "，L = ", CFG$L, "\n", sep = "")
cat(strrep("=", 70), "\n", sep = "")

## ---- 1. 题库与数据 -------------------------------------------------------
t0 <- Sys.time()
Qc <- npoly_gen_Qc(J = CFG$J, K = CFG$K, seed = CFG$seed_qc)
cat("\n[1] Qc：", nrow(Qc), " 步，每题平均测 ",
    round(mean(rowSums(Qc[, -(1:2)])), 2), " 个属性\n", sep = "")

d_cal <- npoly_gen_data(Qc, N = CFG$N0, model = "DINA", gs.parm = c(CFG$g, CFG$s),
                        seed = CFG$seed_cal)
d_run <- npoly_gen_data(Qc, N = CFG$N, model = "DINA", gs.parm = c(CFG$g, CFG$s),
                        seed = CFG$seed_dat)
cat("[1] 生成：标定 ", CFG$N0, " 人 + 施测 ", CFG$N, " 人，",
    round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1), " 秒\n", sep = "")

## ---- 2. 标定（只用标定样本）---------------------------------------------
t0 <- Sys.time()
bank_raw <- npoly_bank(Qc)
bank <- npoly_calibrate(d_cal$dat, Qc)
cal_sec <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
cal <- bank$calibration
cat("[2] 标定：", cal$iterations, " 轮，", round(cal_sec, 1), " 秒；",
    "权重 ", cal$n_weights, " 个（=1 ", sprintf("%.1f%%", 100 * cal$at_one),
    "，中间 ", sprintf("%.1f%%", 100 * cal$in_between), "）\n", sep = "")

## ---- 3. 三种方法 ---------------------------------------------------------
set.seed(CFG$seed_first)
FIRST <- sample.int(CFG$J, CFG$N, replace = TRUE)

res <- list()
for (m in c("MD_NDI", "GMD_NDI", "RANDOM")) {
  t0 <- Sys.time()
  out <- npoly_run(bank, d_run$dat, selection = m,
                   termination = npoly_stop_fixed(CFG$L),
                   truth = d_run$attribute, first_item = FIRST,
                   seed = CFG$seed_run)
  sec <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  idx <- npoly_indices(out)
  sa  <- npoly_score_accuracy(out)
  cat(sprintf("[3] %-8s %6.1f 秒  PMR=%.4f  AMR=%.4f  分数cor=%.4f\n",
              m, sec, idx[["PMR"]], idx[["AMR"]], sa[["cor"]]))
  res[[m]] <- data.frame(method = m, PMR = idx[["PMR"]], AMR = idx[["AMR"]],
                         score_cor = sa[["cor"]], sec = sec,
                         stringsAsFactors = FALSE)
  if (identical(m, "MD_NDI")) {
    cv_md <- npoly_precision_curve(out)
  }
}
res <- do.call(rbind, res)

cat("\n[4] 精度曲线（MD-NDI）\n")
print(cv_md[, c("test_length", "n_at_length", "PMR", "AMR")],
      row.names = FALSE, digits = 4)

cat("\n[5] 小结\n")
print(res, row.names = FALSE, digits = 4)
cat("\n总耗时：",
    round(as.numeric(difftime(Sys.time(), t0, units = "secs")) +
            sum(res$sec) + cal_sec, 1), " 秒（含标定与本轮）\n")

## 判定
ok <- TRUE
if (res$PMR[res$method == "MD_NDI"] <= res$PMR[res$method == "RANDOM"]) {
  cat("!! MD-NDI 未优于 RANDOM，需要检查\n"); ok <- FALSE
} else {
  cat("OK  MD-NDI 优于 RANDOM\n")
}
if (res$PMR[res$method == "GMD_NDI"] < res$PMR[res$method == "RANDOM"]) {
  cat("!! GMD-NDI 低于 RANDOM，需要检查\n"); ok <- FALSE
} else {
  cat("OK  GMD-NDI 不低于 RANDOM\n")
}
if (!ok) quit(status = 1L)
