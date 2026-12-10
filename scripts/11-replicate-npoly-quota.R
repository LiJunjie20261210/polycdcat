# =============================================================================
# 11-replicate-npoly-quota.R  —  四类记分题各占 25% 配额的复现
# -----------------------------------------------------------------------------
# 设计：题库里同时有 2/3/4/5 个类别的题（即 1/2/3/4 步），
#       定长测验的配额**平均分给四类**，每类恰好 25%。
#
#   类别数:  2      3      4      5
#   步数:    1      2      3      4
#   配额:   25%    25%    25%    25%
#
# 条件：
#   K = 5，J = 120（每类 30 题）
#   数据由 seq-GDINA 生成（真模型里有 η^(w) 可估的成分）
#   标定样本 N0 = 300（独立）
#   施测样本 N ∈ {100, 300}
#   定长 L ∈ {12, 20}（都能被 4 整除）
#   方法：MD_NDI / GMD_NDI / RANDOM
#
# 用法：
#   Rscript scripts/11-replicate-npoly-quota.R
#   Q_FAST=1 Rscript ...       # 只跑 N = 100
#   Q_MODEL=DINA Rscript ...   # 换成 seq-DINA 数据（默认 GDINA）
# =============================================================================

suppressPackageStartupMessages({
  if (requireNamespace("pkgload", quietly = TRUE)) pkgload::load_all(".", quiet = TRUE)
  else library(polycdcat)
})

FAST  <- identical(Sys.getenv("Q_FAST"), "1")
MODEL <- toupper(Sys.getenv("Q_MODEL", "GDINA"))

CFG <- list(
  K = 5L, J = 120L, per_class = 30L, N0 = 300L,
  p_attr = as.numeric(Sys.getenv("Q_PATTR", "0.3")),
  Ns = if (FAST) 100L else c(100L, 300L),
  Ls = c(12L, 20L),
  methods = c("MD_NDI", "GMD_NDI", "RANDOM"),
  classes = c(2L, 3L, 4L, 5L),      # 类别数
  g = 0.15, s = 0.15,
  seed_qc = 601L, seed_cal = 602L, seed_dat = 603L,
  seed_first = 604L, seed_run = 605L
)

cat("\n", strrep("=", 76), "\n", sep = "")
cat(" npoly 配额复现：四类记分题各占 25%\n")
cat(" J = ", CFG$J, "（每类 ", CFG$per_class, " 题），K = ", CFG$K,
    "，数据模型 = ", MODEL, "，p_attr = ", CFG$p_attr, "\n", sep = "")
cat(strrep("=", 76), "\n", sep = "")

## ---- 1. 混合类别的题库 ----------------------------------------------------
ncat <- setNames(rep(CFG$per_class, length(CFG$classes)), CFG$classes)
Qc <- npoly_gen_Qc(J = CFG$J, K = CFG$K, p_attr = CFG$p_attr, restricted = TRUE,
                   n_categories = ncat, seed = CFG$seed_qc)
steps <- as.vector(table(Qc[, 1]))          # 每题的步数
cls   <- steps + 1L                          # 每题的类别数
cat("\n[1] 题库：", CFG$J, " 题，步数分布 ",
    paste(names(table(steps)), table(steps), sep = "步=", collapse = "，"),
    "；平均每步测 ", round(mean(rowSums(Qc[, -(1:2)])), 2), " 个属性\n", sep = "")

CP <- lapply(seq_len(nrow(Qc)), function(s) {
  Kj <- sum(Qc[s, -(1:2)])
  seq(0.1, 0.9, length.out = 2^Kj)
})
gen <- function(N, seed) {
  if (identical(MODEL, "GDINA"))
    npoly_gen_data(Qc, N = N, model = "GDINA", catprob.parm = CP, seed = seed)
  else
    npoly_gen_data(Qc, N = N, model = "DINA", gs.parm = c(CFG$g, CFG$s), seed = seed)
}

## ---- 2. 标定（独立样本）---------------------------------------------------
t0 <- Sys.time()
d_cal <- gen(CFG$N0, CFG$seed_cal)
bank  <- npoly_calibrate(d_cal$dat, Qc)
cal   <- bank$calibration
cat("[2] 标定：", cal$iterations, " 轮，",
    round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1), " 秒；权重 ",
    cal$n_weights, " 个（=1 ", sprintf("%.1f%%", 100 * cal$at_one), "，中间 ",
    sprintf("%.1f%%", 100 * cal$in_between), "）\n", sep = "")

## ---- 3. 施测样本 ----------------------------------------------------------
Nmax <- max(CFG$Ns)
d_all <- gen(Nmax, CFG$seed_dat)
set.seed(CFG$seed_first)
FIRST <- sample.int(CFG$J, 1000L, replace = TRUE)   # 固定长度，保证嵌套可复现

## ---- 4. 跑所有组合 --------------------------------------------------------
qs <- function(L) { v <- rep(L %/% length(CFG$classes), length(CFG$classes))
                    names(v) <- as.character(CFG$classes); v }

res <- list()
for (N in CFG$Ns) {
  dd  <- d_all$dat[seq_len(N), , drop = FALSE]
  tru <- d_all$attribute[seq_len(N), , drop = FALSE]
  fi  <- FIRST[seq_len(N)]
  for (L in CFG$Ls) {
    q <- qs(L)
    for (m in CFG$methods) {
      t0 <- Sys.time()
      out <- npoly_run(bank, dd, selection = m,
                       termination = npoly_stop_fixed(L),
                       quota = q, truth = tru, first_item = fi,
                       seed = CFG$seed_run)
      sec <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
      idx <- npoly_indices(out)
      sa  <- npoly_score_accuracy(out)
      ## 构成检查：每人的四类题数是否恰好 25%
      comp_ok <- all(apply(out$quota_used, 1L, function(r) all(r == q)))
      cat(sprintf("  N=%4d L=%2d %-8s %6.1f 秒  PMR=%.4f  AMR=%.4f  cor=%.4f  构成%s\n",
                  N, L, m, sec, idx[["PMR"]], idx[["AMR"]], sa[["cor"]],
                  if (comp_ok) "✓" else "✗"))
      res[[length(res) + 1L]] <- data.frame(
        N = N, L = L, method = m,
        PMR = unname(idx[["PMR"]]), AMR = unname(idx[["AMR"]]),
        score_cor = unname(sa[["cor"]]), score_mae = unname(sa[["mae"]]),
        exposure_max = unname(idx[["exposure_max"]]),
        unused_items = unname(idx[["unused_items"]]),
        quota_ok = comp_ok, sec = sec, stringsAsFactors = FALSE)
    }
  }
}
res <- do.call(rbind, res)

## ---- 5. 汇总 --------------------------------------------------------------
cat("\n", strrep("-", 76), "\n", sep = "")
cat("[3] PMR 汇总（四类各 25% 配额）\n")
res$cond <- sprintf("N%04d_L%02d", res$N, res$L)
w <- reshape(res[, c("method", "cond", "PMR")], idvar = "method",
             timevar = "cond", direction = "wide")
names(w) <- sub("^PMR\\.", "", names(w))
print(w, row.names = FALSE, digits = 4)

cat("\n[4] 各条件下的排序\n")
for (N in CFG$Ns) for (L in CFG$Ls) {
  s <- res[res$N == N & res$L == L, ]
  s <- s[order(-s$PMR), ]
  cat("  N=", N, " L=", L, ": ",
      paste(s$method, sprintf("%.4f", s$PMR), sep = "=", collapse = " > "), "\n", sep = "")
}

cat("\n[5] 配额构成检查：", if (all(res$quota_ok)) "全部通过（每人恰好 25%/25%/25%/25%）"
    else "有失败", "\n", sep = "")

out_dir <- "scripts/results"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
f <- file.path(out_dir, paste0("replicate-npoly-quota-", MODEL, "-",
                               format(Sys.time(), "%Y%m%d-%H%M"), ".csv"))
utils::write.csv(res, f, row.names = FALSE, fileEncoding = "UTF-8")
cat("\n  结果已保存 / saved:", f, "\n")

## ---- 6. 自动判定 ----------------------------------------------------------
bad <- 0L
for (N in CFG$Ns) for (L in CFG$Ls) {
  s <- res[res$N == N & res$L == L, ]
  md <- s$PMR[s$method == "MD_NDI"]; gm <- s$PMR[s$method == "GMD_NDI"]
  rd <- s$PMR[s$method == "RANDOM"]
  if (md <= rd) { cat("  !! N=", N, " L=", L, " MD_NDI 未优于 RANDOM\n", sep = ""); bad <- bad + 1L }
  if (gm < rd)  { cat("  !! N=", N, " L=", L, " GMD_NDI 低于 RANDOM\n", sep = ""); bad <- bad + 1L }
}
if (bad == 0L) cat("  OK  所有条件下非参数选题均不劣于随机\n")
if (bad > 0L) quit(status = 1L)
