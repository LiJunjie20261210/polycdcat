# =============================================================================
# 12-replicate-paper2-study1.R  ——  论文 2 Study 1 的复现
# -----------------------------------------------------------------------------
# 设计（用户指定）：J = 300，每题 6 个类别（m_j = 5，即 5 步），
#                   标定样本 N0 ∈ {100, 300, 500}。
#
# 【关键设计约束】6 类题 = 5 步。若 K = 5，划分要求每题 5 步各占 1 个属性，
#   于是每一步都是单属性步 -> eta_c == eta_d -> w 恒为 1 -> GMD_NDI ≡ MD_NDI。
#   所以 K 必须 >= 7 才能让"步内多属性"出现。默认 K = 10（约 1.9 属性/步）。
#
# 数据生成：seq-GDINA（GMD 的公平检验必须用有真实 w 结构的数据）
# 方法：MD_NDI 与 GMD_NDI（论文 2 的核心对比）
# 定长：L ∈ {10, 20}
#
# 用法：
#   NPOLY_K=10 NPOLY_N=300 Rscript scripts/12-replicate-paper2-study1.R
# =============================================================================

suppressPackageStartupMessages({
  if (requireNamespace("pkgload", quietly = TRUE)) pkgload::load_all(".", quiet = TRUE)
  else library(polycdcat)
})

CFG <- list(
  K    = as.integer(Sys.getenv("NPOLY_K", "10")),
  J    = as.integer(Sys.getenv("NPOLY_J", "300")),
  N    = as.integer(Sys.getenv("NPOLY_N", "300")),
  N0   = c(100L, 300L, 500L),
  L    = c(10L, 20L),
  p_attr = as.numeric(Sys.getenv("NPOLY_PATTR", "0.5")),
  seed_qc = 3301L, seed_par = 3302L, seed_cal = 3303L,
  seed_cat = 3304L, seed_run = 3305L,
  methods = c("MD_NDI", "GMD_NDI")
)

cat("\n", strrep("=", 74), "\n", sep = "")
cat(" 论文 2 Study 1：J = ", CFG$J, "，6 类，K = ", CFG$K,
    "，N = ", CFG$N, "，N0 ∈ {", paste(CFG$N0, collapse = ", "), "}\n", sep = "")
cat(strrep("=", 74), "\n", sep = "")

## ---- 1. 题库与参数 ---------------------------------------------------------
Qc <- npoly_gen_Qc(J = CFG$J, K = CFG$K, p_attr = CFG$p_attr,
                   seed = CFG$seed_qc, n_categories = 6L)
parms <- ppoly_make_parms(Qc, quality = "HD", seed = CFG$seed_par)

n_attr_per_step <- vapply(seq_len(nrow(Qc)),
                          function(i) sum(Qc[i, -(1:2)]), integer(1))
bank0 <- npoly_bank(Qc)
cat(sprintf("\nQc：%d 步，平均每步 %.2f 个属性，多属性步占 %.0f%%\n",
            nrow(Qc), mean(n_attr_per_step), 100 * mean(n_attr_per_step >= 2)))
cat(sprintf("eta_c == eta_d 的步占 %.1f%%（单属性步无法提供 w 信息）\n",
            100 * mean(abs(bank0$stack_c - bank0$stack_d) < 1e-12)))

## ---- 2. 标定样本（与施测样本独立）-----------------------------------------
set.seed(CFG$seed_cal)
cals <- list()
cat("\n【标定】\n")
for (n0 in CFG$N0) {
  d0 <- npoly_gen_data(Qc, N = n0, model = "GDINA", catprob.parm = parms,
                       seed = CFG$seed_cal)
  t0 <- Sys.time()
  cal <- suppressWarnings(npoly_calibrate(d0$dat, Qc, max_iter = 20L))
  cat(sprintf("  N0=%3d  %5.1f 秒  iters=%d  in_between=%.3f  at_one=%.2f\n",
              n0, as.numeric(difftime(Sys.time(), t0, units = "secs")),
              cal$calibration$iterations, cal$calibration$in_between,
              cal$calibration$at_one))
  cals[[as.character(n0)]] <- cal
}

## ---- 3. 施测样本 -----------------------------------------------------------
d_cat <- npoly_gen_data(Qc, N = CFG$N, model = "GDINA", catprob.parm = parms,
                        seed = CFG$seed_cat)
set.seed(CFG$seed_run + 1L)
first_item <- sample.int(CFG$J, CFG$N, replace = TRUE)

## ---- 4. 主循环 -------------------------------------------------------------
res <- list()
k <- 0L
cat("\n【施测】\n")
for (n0 in CFG$N0) {
  bank <- npoly_bank(Qc, eta_w = cals[[as.character(n0)]]$eta_w)
  for (L in CFG$L) {
    for (m in CFG$methods) {
      t0 <- Sys.time()
      o <- npoly_run(bank, d_cat$dat, m, npoly_stop_fixed(L),
                     truth = d_cat$attribute, first_item = first_item,
                     seed = CFG$seed_run)
      idx <- npoly_indices(o)
      sa <- npoly_score_accuracy(o)
      k <- k + 1L
      res[[k]] <- data.frame(
        N0 = n0, L = L, method = m,
        PMR = unname(idx[["PMR"]]), AMR = unname(idx[["AMR"]]),
                             score_cor = unname(sa[["cor"]]),
                             score_mae = unname(sa[["mae"]]),
        exposure_max = unname(idx[["exposure_max"]]),
        TOR = unname(idx[["TOR"]]),
        sec = as.numeric(difftime(Sys.time(), t0, units = "secs")),
        stringsAsFactors = FALSE)
      cat(sprintf("  N0=%3d L=%2d %-8s PMR=%.4f AMR=%.4f 曝光=%.3f %5.1f 秒\n",
                  n0, L, m, res[[k]]$PMR, res[[k]]$AMR,
                  res[[k]]$exposure_max, res[[k]]$sec))
    }
  }
}
res <- do.call(rbind, res)

## ---- 5. 输出 ---------------------------------------------------------------
cat("\n", strrep("-", 74), "\n", sep = "")
cat("【PMR：N0 × L × 方法】\n")
w <- reshape(res[, c("N0", "L", "method", "PMR")],
             idvar = c("N0", "L"), timevar = "method", direction = "wide")
names(w) <- sub("PMR\\.", "", names(w))
print(w, row.names = FALSE)

cat("\n【AMR】\n")
w2 <- reshape(res[, c("N0", "L", "method", "AMR")],
              idvar = c("N0", "L"), timevar = "method", direction = "wide")
names(w2) <- sub("AMR\\.", "", names(w2))
print(w2, row.names = FALSE)

cat("\n【GMD − MD（PMR 差）】\n")
d <- reshape(res[, c("N0", "L", "method", "PMR")],
             idvar = c("N0", "L"), timevar = "method", direction = "wide")
d$diff <- d$PMR.GMD_NDI - d$PMR.MD_NDI
print(d[, c("N0", "L", "PMR.MD_NDI", "PMR.GMD_NDI", "diff")], row.names = FALSE)

cat("\n【总分相关】\n")
ws <- reshape(res[, c("N0", "L", "method", "score_cor")],
              idvar = c("N0", "L"), timevar = "method", direction = "wide")
names(ws) <- sub("score_cor\\.", "", names(ws))
print(ws, row.names = FALSE)
cat("\n【总分 MAE】\n")
wm <- reshape(res[, c("N0", "L", "method", "score_mae")],
              idvar = c("N0", "L"), timevar = "method", direction = "wide")
names(wm) <- sub("score_mae\\.", "", names(wm))
print(wm, row.names = FALSE)

dir.create("output", showWarnings = FALSE)
utils::write.csv(res, "output/paper2-study1.csv", row.names = FALSE)
cat("\n已保存 output/paper2-study1.csv\n")
