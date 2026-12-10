# =============================================================================
# 08-replicate-gao2019-poly.R  —  复现 Gao 等 (2019) 的多级参数 CD-CAT
# -----------------------------------------------------------------------------
# 论文：Gao, Wang, Cai & Tu (2019). Cognitive Diagnostic Computerized Adaptive
#       Testing for Polytomously Scored Items. Journal of Classification.
#
# 本脚本跑的条件（按开发计划 §8）：
#   K = 5，J = 150（论文 600，为控制耗时而缩减），每题 3 个类别（2 步）
#   题目质量 HD：S(0) ~ U(0.05, 0.15)，1−S(1) ~ U(0.05, 0.15)
#   被试 N = 3200，定长 L = 20
#   Qc 两种：restricted（各步不同属性）与 unrestricted（各步相同）
#   方法：KL、PWKL、HKL、MPWKL、GDI
#   参数：GDINA 拟合值（非真值）；首题在所有方法间固定
#
# 【已知偏离】J 从 600 减到 150，L/J 由 0.033 变 0.133，所以
#   TOR / chi2 / 曝光率 **不能与论文的绝对值比**，只能做方法间比较。
#   PMR / AMR 不受 L/J 影响，可以比。
# =============================================================================

suppressPackageStartupMessages({
  if (requireNamespace("pkgload", quietly = TRUE)) pkgload::load_all(".", quiet = TRUE)
  else library(polycdcat)
})

CFG <- list(
  K = 5L, J = 150L, N = 3200L,
  L = as.integer(Sys.getenv("L", "20")),   # 定长，可用环境变量 L 覆盖
  quality = Sys.getenv("QUALITY", "HD"),   # 题目质量：HD / LD
  seed_qc = 2026L, seed_dat = 2027L, seed_first = 2028L, seed_run = 2029L,
  modes = c("restricted", "unrestricted"),
  methods = c("KL", "PWKL", "HKL", "MPWKL", "GDI")
)

cat("\n", strrep("=", 74), "\n", sep = "")
cat(" 复现 Gao 等 (2019)：多级参数 CD-CAT\n")
cat(" K = ", CFG$K, "，J = ", CFG$J, "，N = ", CFG$N, "，定长 ", CFG$L,
    "，质量 ", CFG$quality, "，Qc = ", paste(CFG$modes, collapse = " / "), "\n", sep = "")
cat(strrep("=", 74), "\n", sep = "")

## 首题在所有方法间固定：先抽一次，后续复用
set.seed(CFG$seed_first)
FIRST <- sample.int(CFG$J, CFG$N, replace = TRUE)

res <- list()
curves <- list()
for (mode in CFG$modes) {
  cat("\n【", mode, "】\n", sep = "")

  t0 <- Sys.time()
  Qc <- ppoly_gen_Qc(J = CFG$J, K = CFG$K, mode = mode,
                     p_attr = 0.2, seed = CFG$seed_qc)
  parms <- ppoly_make_parms(Qc, quality = CFG$quality, seed = CFG$seed_dat)
  invisible(utils::capture.output(
    d <- ppoly_gen_data(Qc, N = CFG$N, model = "GDINA",
                        catprob.parm = parms, seed = CFG$seed_dat)))
  t_gen <- as.numeric(difftime(Sys.time(), t0, units = "secs"))

  ## 属性覆盖率：每题平均测几个属性、每题步数
  attrs <- vapply(split(seq_len(nrow(Qc)), Qc[, 1]),
                  function(i) sum(colSums(Qc[i, -(1:2), drop = FALSE]) > 0),
                  integer(1))
  cat("  题库：", nrow(Qc), " 步，每题平均测 ",
      round(mean(attrs), 2), " 个属性（", min(attrs), "-", max(attrs), "）\n", sep = "")
  cat("  生成数据：", round(t_gen, 1), " 秒\n", sep = "")

  t0 <- Sys.time()
  invisible(utils::capture.output(bank <- ppoly_fit(d$dat, Qc, model = "GDINA")))
  cat("  拟合：", round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1),
      " 秒（", bank$J, " 题 × ", bank$max_score[1], " 步）\n", sep = "")

  for (m in CFG$methods) {
    t0 <- Sys.time()
    out <- ppoly_run(bank, d$dat, selection = m,
                     termination = ppoly_stop_fixed(CFG$L),
                     truth = d$attribute, first_item = FIRST,
                     seed = CFG$seed_run)
    sec <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    idx <- ppoly_indices(out)
    sa  <- ppoly_score_accuracy(out)
    cat(sprintf("  %-6s %6.1f 秒  PMR=%.4f  AMR=%.4f  分数cor=%.4f\n",
                m, sec, idx[["PMR"]], idx[["AMR"]], sa[["cor"]]))
    res[[length(res) + 1L]] <- data.frame(
      qc = mode, method = m,
      PMR = unname(idx[["PMR"]]), AMR = unname(idx[["AMR"]]),
      test_length = unname(idx[["test_length_mean"]]),
      exposure_max = unname(idx[["exposure_max"]]),
      unused_items = unname(idx[["unused_items"]]),
      TOR = unname(idx[["TOR"]]), chi2 = unname(idx[["chi2"]]),
      score_cor = unname(sa[["cor"]]), score_mae = unname(sa[["mae"]]),
      score_rmse = unname(sa[["rmse"]]), sec = sec, stringsAsFactors = FALSE)
    ## 精度曲线
    cv <- ppoly_precision_curve(out)
    cv$qc <- mode; cv$method <- m
    curves[[length(curves) + 1L]] <- cv[, c("qc", "method", "test_length",
                                            "n_at_length", "n_end", "PMR", "AMR")]
  }
}

res <- do.call(rbind, res)

## ---- 汇总 ---------------------------------------------------------------
cat("\n", strrep("-", 74), "\n", sep = "")
cat("【PMR：五种方法 × 两种 Qc】\n")
w <- reshape(res[, c("method", "qc", "PMR")], idvar = "method",
             timevar = "qc", direction = "wide")
names(w) <- sub("PMR\\.", "", names(w))
w <- w[order(-w[[2]]), ]
print(w, row.names = FALSE, digits = 4)

cat("\n【AMR】\n")
w2 <- reshape(res[, c("method", "qc", "AMR")], idvar = "method",
              timevar = "qc", direction = "wide")
names(w2) <- sub("AMR\\.", "", names(w2))
print(w2, row.names = FALSE, digits = 4)

cat("\n【测验安全（只做方法间比较，不与论文比）】\n")
print(res[, c("qc", "method", "exposure_max", "unused_items", "TOR", "chi2")],
      row.names = FALSE, digits = 3)

cat("\n【各自条件下的 PMR 排序】\n")
for (md in CFG$modes) {
  s <- res[res$qc == md, ]
  s <- s[order(-s$PMR), ]
  cat("  ", md, ": ",
      paste(s$method, sprintf("%.4f", s$PMR), sep = "=", collapse = " > "),
      "\n", sep = "")
}

out_dir <- "scripts/results"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
f <- file.path(out_dir, paste0("replicate-gao2019-poly-", CFG$quality, "-L", CFG$L, "-",
                               format(Sys.time(), "%Y%m%d-%H%M"), ".csv"))
utils::write.csv(res, f, row.names = FALSE, fileEncoding = "UTF-8")
cat("\n  结果已保存 / saved:", f, "\n", sep = "")

curves <- do.call(rbind, curves)
fc <- sub("\\.csv$", "-curve.csv", f)
utils::write.csv(curves, fc, row.names = FALSE, fileEncoding = "UTF-8")
cat("  精度曲线已保存 / curve saved:", fc, "\n", sep = "")
