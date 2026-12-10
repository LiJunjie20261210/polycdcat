# =============================================================================
# 10-compare-npoly-vs-ppoly.R  —  非参数 vs 参数：同等条件对照
# -----------------------------------------------------------------------------
# 目的：在同一套题库、同一批被试、同一首题、同一题量下，
#       比较 ppoly（参数）与 npoly（非参数）的选题方法。
#
# **生成数据的模型：seq-GDINA**（不是 seq-DINA）
#   每一步的完成概率按"已掌握的属性个数"线性变化：
#     Kj 个属性的步：m 个掌握时 p = lo + (hi − lo) * m / Kj
#   所以多属性步的中间模式有**真正介于两端**的概率，
#   η^(w) 才有可估的成分（否则真模型是纯 DINA，GMD-NDI 注定吃亏）。
#
# 公平性设计：
#   * 同一个 Qc、同一份真实 catprob（两次抽样共用）
#   * **同一个标定样本**（N0）：ppoly 用它拟合，npoly 用它标定
#   * 同一批施测被试、同一条首题向量、同一个定长
#   * 参数方法拟合 `model = "GDINA"`（与真模型一致）
#
# 条件：K = 5，J = 150，每题 3 类别；N0 = 200；N ∈ {100, 300}；L ∈ {10, 20}
#
# 用法：
#   Rscript scripts/10-compare-npoly-vs-ppoly.R
#   CMP_FAST=1 Rscript ...   # 只跑 N = 100
# =============================================================================

suppressPackageStartupMessages({
  if (requireNamespace("pkgload", quietly = TRUE)) pkgload::load_all(".", quiet = TRUE)
  else library(polycdcat)
})

FAST <- identical(Sys.getenv("CMP_FAST"), "1")
QMODE <- Sys.getenv("CMP_QC", "unrestricted")   # unrestricted / restricted

CFG <- list(
  K = 5L, J = 150L, N0 = 200L,
  Ns = if (FAST) 100L else c(100L, 300L),
  Ls = c(10L, 20L),
  par_methods = c("KL", "PWKL", "HKL", "MPWKL", "GDI"),
  np_methods  = c("MD_NDI", "GMD_NDI"),
  lo = 0.10, hi = 0.90,
  seed_qc = 501L, seed_cal = 502L, seed_dat = 503L,
  seed_first = 504L, seed_run = 505L
)

## 真实模型：每步按"掌握个数"线性给概率（seq-GDINA 式的连续结构）
make_true_cp <- function(Qc, lo = 0.1, hi = 0.9) {
  lapply(seq_len(nrow(Qc)), function(idx) {
    need <- which(Qc[idx, -(1:2)] == 1)
    Kj   <- length(need)
    m    <- rowSums(cdcat_patterns(Kj))
    seq(lo, hi, length.out = Kj + 1L)[m + 1L]
  })
}

cat("\n", strrep("=", 78), "\n", sep = "")
cat(" 参数 vs 非参数（真模型 = seq-GDINA）：J = ", CFG$J, "，K = ", CFG$K,
    "，N0 = ", CFG$N0, "，N ∈ {", paste(CFG$Ns, collapse = ", "), "}，L ∈ {",
    paste(CFG$Ls, collapse = ", "), "}\n", sep = "")
cat(strrep("=", 78), "\n", sep = "")
cat(" Qc 模式：", QMODE, "\n", sep = "")

## ---- 1. 题库与真实参数 ----------------------------------------------------
Qc <- npoly_gen_Qc(J = CFG$J, K = CFG$K,
                   restricted = identical(QMODE, "restricted"),
                   seed = CFG$seed_qc)
CP <- make_true_cp(Qc, CFG$lo, CFG$hi)
n_multi <- sum(vapply(seq_len(nrow(Qc)), function(i) sum(Qc[i, -(1:2)]) >= 2L,
                      logical(1)))
cat("\n[1] Qc：", nrow(Qc), " 步，其中 ", n_multi,
    " 步测 2 个以上属性（这些步的中间模式才有非端点概率）\n", sep = "")

d_cal <- npoly_gen_data(Qc, N = CFG$N0, model = "GDINA", catprob.parm = CP,
                        seed = CFG$seed_cal)
Nmax  <- max(CFG$Ns)
d_run <- npoly_gen_data(Qc, N = Nmax, model = "GDINA", catprob.parm = CP,
                        seed = CFG$seed_dat)
set.seed(CFG$seed_first)
FIRST <- sample.int(CFG$J, Nmax, replace = TRUE)

## ---- 2. 两个题库（同一标定样本、同一真模型）------------------------------
t0 <- Sys.time()
bank_np <- npoly_calibrate(d_cal$dat, Qc)
cat("[2] npoly 标定：", bank_np$calibration$iterations, " 轮，",
    round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1), " 秒；",
    "权重 ", bank_np$calibration$n_weights, " 个（=1 ",
    sprintf("%.1f%%", 100 * bank_np$calibration$at_one), "，中间 ",
    sprintf("%.1f%%", 100 * bank_np$calibration$in_between), "）\n", sep = "")

t0 <- Sys.time()
invisible(utils::capture.output(
  bank_pp <- ppoly_fit(d_cal$dat, Qc, model = "GDINA")))
cat("[2] ppoly 拟合（seq-GDINA）：",
    round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1), " 秒\n", sep = "")

## ---- 3. 逐条件施测 --------------------------------------------------------
res <- list()
for (N in CFG$Ns) {
  dd  <- d_run$dat[seq_len(N), , drop = FALSE]
  tru <- d_run$attribute[seq_len(N), , drop = FALSE]
  fi  <- FIRST[seq_len(N)]
  for (L in CFG$Ls) {
    for (m in CFG$par_methods) {
      t0 <- Sys.time()
      out <- ppoly_run(bank_pp, dd, selection = m,
                       termination = ppoly_stop_fixed(L),
                       estimator = "MLE", truth = tru, first_item = fi,
                       seed = CFG$seed_run)
      sec <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
      idx <- ppoly_indices(out)
      sa <- ppoly_score_accuracy(out)
      cat(sprintf("  N=%4d L=%2d %-8s %6.1f 秒  PMR=%.4f  AMR=%.4f  cor=%.4f\n",
                  N, L, m, sec, idx[["PMR"]], idx[["AMR"]], sa[["cor"]]))
      res[[length(res) + 1L]] <- data.frame(
        N = N, L = L, family = "parametric", method = m,
        PMR = unname(idx[["PMR"]]), AMR = unname(idx[["AMR"]]),
        exposure_max = unname(idx[["exposure_max"]]),
        score_cor = unname(sa[["cor"]]), score_mae = unname(sa[["mae"]]),
        sec = sec, stringsAsFactors = FALSE)
    }
    for (m in CFG$np_methods) {
      t0 <- Sys.time()
      out <- npoly_run(bank_np, dd, selection = m,
                       termination = npoly_stop_fixed(L),
                       truth = tru, first_item = fi, seed = CFG$seed_run)
      sec <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
      idx <- npoly_indices(out)
      sa <- npoly_score_accuracy(out)
      cat(sprintf("  N=%4d L=%2d %-8s %6.1f 秒  PMR=%.4f  AMR=%.4f  cor=%.4f\n",
                  N, L, m, sec, idx[["PMR"]], idx[["AMR"]], sa[["cor"]]))
      res[[length(res) + 1L]] <- data.frame(
        N = N, L = L, family = "nonparametric", method = m,
        PMR = unname(idx[["PMR"]]), AMR = unname(idx[["AMR"]]),
        exposure_max = unname(idx[["exposure_max"]]),
        score_cor = unname(sa[["cor"]]), score_mae = unname(sa[["mae"]]),
        sec = sec, stringsAsFactors = FALSE)
    }
    t0 <- Sys.time()
    out <- npoly_run(bank_np, dd, selection = "RANDOM",
                     termination = npoly_stop_fixed(L),
                     truth = tru, first_item = fi, seed = CFG$seed_run)
    sec <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    idx <- npoly_indices(out)
    sa  <- npoly_score_accuracy(out)
    cat(sprintf("  N=%4d L=%2d %-8s %6.1f 秒  PMR=%.4f  AMR=%.4f  cor=%.4f\n",
                N, L, "RANDOM", sec, idx[["PMR"]], idx[["AMR"]], sa[["cor"]]))
    res[[length(res) + 1L]] <- data.frame(
      N = N, L = L, family = "baseline", method = "RANDOM",
      PMR = unname(idx[["PMR"]]), AMR = unname(idx[["AMR"]]),
      exposure_max = unname(idx[["exposure_max"]]),
      score_cor = unname(sa[["cor"]]), score_mae = unname(sa[["mae"]]),
      sec = sec, stringsAsFactors = FALSE)
  }
}
res <- do.call(rbind, res)

## ---- 4. 汇总 --------------------------------------------------------------
cat("\n", strrep("-", 78), "\n", sep = "")
cat("[3] PMR 汇总（真模型 = seq-GDINA）\n")
res$cond <- sprintf("N%04d_L%02d", res$N, res$L)
w <- reshape(res[, c("method", "cond", "PMR")],
             idvar = "method", timevar = "cond", direction = "wide")
names(w) <- sub("^PMR\\.", "", names(w))
w <- w[order(-w[[2]]), ]
print(w, row.names = FALSE, digits = 4)

cat("\n[4] 各条件下最好的三个方法\n")
for (N in CFG$Ns) for (L in CFG$Ls) {
  s <- res[res$N == N & res$L == L, ]
  s <- s[order(-s$PMR), ]
  cat("  N=", N, " L=", L, ": ",
      paste(head(s$method, 3), sprintf("%.4f", head(s$PMR, 3)),
            sep = "=", collapse = " > "), "\n", sep = "")
}

cat("\n[5] 方法族最优值的对比\n")
agg <- aggregate(PMR ~ family + cond, data = res[res$family != "baseline", ],
                 FUN = max)
print(reshape(agg, idvar = "family", timevar = "cond", direction = "wide"),
      row.names = FALSE, digits = 4)

out_dir <- "scripts/results"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
f <- file.path(out_dir, paste0("compare-npoly-vs-ppoly-gdina-",
                               format(Sys.time(), "%Y%m%d-%H%M"), ".csv"))
utils::write.csv(res, f, row.names = FALSE, fileEncoding = "UTF-8")
cat("\n  结果已保存 / saved:", f, "\n")
