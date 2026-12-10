# =============================================================================
# 03-replicate-2021.R
# -----------------------------------------------------------------------------
# 按 Li et al. (2021, Frontiers in Psychology 12:619771) 的设定重跑 HD-unif 那一格。
# Reproduces the HD-unif cell of Li et al. (2021).
#
# 论文：New Item Selection Method Accommodating Practical Constraints in CD-CAT:
#       Maximum Deviation and Maximum Limitation Global Discrimination Indexes
#
# 【数据流】外部参数 -> 数据；同一套参数 -> 题库。全程不读题库。
# [DATA FLOW] External parameters -> responses; the same parameters -> bank.
# The bank is never read to generate data.
#
# 设计：
#   K = 5；31 个非空 q 向量 x 每个 25 题 = 775 题
#   RRUM：pi* ~ U(.75,.95)，r* 按题库质量取范围（HD: U(.05,.40)）
#   被试：均匀（每个属性独立 0.5），定长 20，首题随机，MAP
#   LB = 3，r = 0.2，s = 1.6
# =============================================================================

if (!requireNamespace("cdcat", quietly = TRUE)) {
  stop("请先安装 cdcat：install.packages('E:/R包开发/cdcat', repos = NULL, ",
       "type = 'source')", call. = FALSE)
}
suppressPackageStartupMessages(library(polycdcat))


## ---- 1. 设定 / settings -----------------------------------------------------
CFG <- list(
  K    = 5L,
  J    = 775L,        # 25 题 x 31 个 q 向量
  N    = 300L,        # 论文 3200；本机 300，PCCR 标准误约 2.9%
  L    = 20L,
  quality = "HD",
  seed_Q   = 2021L,
  seed_par = 2022L,
  seed_amp = 2023L,
  seed_run = 2024L
)

## 论文 Table 1：三种题库的 r* 范围；pi* 都是 U(0.75, 0.95)
R_RANGE <- list(LD = c(0.15, 0.50), HD = c(0.05, 0.40), HyD = c(0.05, 0.50))

## 论文 Table 3/4/5 的 HD-unif 那一行 / the HD-unif row of Tables 3/4/5
PAPER <- data.frame(
  label  = c("GDI（= KL）", "MMGDI", "SWDGDI", "MDGDI", "CP_SWDGDI", "MLGDI"),
  PCCR   = c(0.642, 0.853, 0.688, 0.953, 0.709, 0.911),
  AAMR   = c(0.921, 0.968, 0.935, 0.989, 0.932, 0.979),
  maxexp = c(0.764, 1.000, 0.566, 0.936, 0.030, 0.190),
  TOR    = c(0.187, 0.415, 0.183, 0.448, 0.026, 0.123),
  chi2   = c(125.444, 302.007, 121.937, 326.991, 0.025, 75.726),
  stringsAsFactors = FALSE
)


## ---- 2. 按论文口径生成 Q / 参数 / 模式概率 ---------------------------------
## 这些函数只产出"外部参数"，不碰题库。
## These helpers produce external parameters only; no bank is involved.

.pattern_key <- function(m) apply(m, 1L, paste0, collapse = "")

## Q：每个属性独立以 0.3 为 1，全 0 行重抽（对应 generate_Q_test）
.paper_gen_Q <- function(J, K, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  Q <- matrix(0L, J, K)
  for (j in seq_len(J)) {
    repeat {
      qj <- as.integer(stats::runif(K) < 0.3)
      if (sum(qj) > 0L) break
    }
    Q[j, ] <- qj
  }
  for (k in seq_len(K)) {
    if (!any(Q[, k] == 1L)) Q[sample.int(J, 1L), k] <- 1L
  }
  colnames(Q) <- paste0("A", seq_len(K))
  Q
}

## RRUM：pi* ~ U(.75,.95)，r* 按题库质量取范围；论文四舍五入到 3 位
.paper_gen_par <- function(J, K, quality, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  pi <- round(stats::runif(J, 0.75, 0.95), 3)
  rg <- R_RANGE[[quality]]
  r  <- round(matrix(stats::runif(J * K, rg[1], rg[2]), J, K), 3)
  list(pi = pi, r = r)
}

## P(Y=1|alpha) = pi_j * prod_k r_jk^{(1 - alpha_k) * q_jk}
.paper_p1 <- function(Q, pi, r) {
  ks <- cdcat_patterns(ncol(Q))
  p1 <- matrix(0, nrow(Q), nrow(ks))
  for (j in seq_len(nrow(Q))) {
    kj <- which(Q[j, ] == 1L)
    p1[j, ] <- pi[j] *
      exp(as.numeric(log(r[j, kj]) %*% t(1 - ks[, kj, drop = FALSE])))
  }
  p1
}

## J x 2^K 的 p1 -> GDINA 的 catprob.parm（每题一个"所测属性组合"的向量）
## This is the per-item reduced-pattern form GDINA expects.
.p1_to_catprob <- function(Q, p1) {
  ks <- cdcat_patterns(ncol(Q))
  lapply(seq_len(nrow(Q)), function(j) {
    kj <- which(Q[j, ] == 1L)
    grid <- GDINA::attributepattern(length(kj))
    idx <- match(.pattern_key(grid), .pattern_key(ks[, kj, drop = FALSE]))
    as.numeric(p1[j, idx])
  })
}


## ---- 3. 生成题库与作答数据（同一个 cp，互不依赖） --------------------------
cat("\n")
cat(strrep("=", 78), "\n", sep = "")
cat(" 复现 Li et al. (2021) HD-unif：", CFG$J, " 题 x ", CFG$N, " 人，定长 ",
    CFG$L, " 题\n", sep = "")
cat(strrep("=", 78), "\n", sep = "")

Q  <- .paper_gen_Q(CFG$J, CFG$K, seed = CFG$seed_Q)
pa <- .paper_gen_par(CFG$J, CFG$K, CFG$quality, seed = CFG$seed_par)
p1 <- .paper_p1(Q, pa$pi, pa$r)
cp <- .p1_to_catprob(Q, p1)                     # 外部参数 / external parameters

bank <- p01_gen_bank(Q, model = "RRUM", catprob.parm = cp)   # 题库 <- 同一套参数
d    <- p01_gen_data(Q, N = CFG$N, model = "RRUM",            # 数据 <- 同一套参数
                     catprob.parm = cp, att.dist = "uniform",
                     seed = CFG$seed_amp)

cat("\n【题库】\n")
cat("  Q        : ", CFG$J, " x ", CFG$K, "，每题平均测 ",
    round(mean(rowSums(Q)), 2), " 个属性\n", sep = "")
cat("  pi* 范围 : ", paste(round(range(pa$pi), 3), collapse = " - "), "\n", sep = "")
cat("  r* 范围  : ", paste(round(range(pa$r), 3), collapse = " - "),
    "（", CFG$quality, " 题库）\n", sep = "")
cat("  p1 范围  : ", paste(round(range(bank$p1), 3), collapse = " - "), "\n", sep = "")
cat("  得分率   : ", round(mean(d$dat), 3), "\n", sep = "")
## 题库的 p1 必须与外部 p1 完全一致 / the bank must carry the same p1
stopifnot(isTRUE(all.equal(bank$p1, p1)))


## ---- 4. 跑方法 / run the six methods ---------------------------------------
W1 <- rep(1, CFG$K)   # 论文没提属性权重，按等权重复现

runs <- list(
  list(tag = "GDI（= KL）", paper = "GDI（= KL）", sel = "KL", args = list()),
  list(tag = "MMGDI", paper = "MMGDI", sel = "MMGDI", args = list(LB = 3)),
  list(tag = "MDGDI", paper = "MDGDI", sel = "MDGDI", args = list(LB = 3)),
  list(tag = "MLGDI", paper = "MLGDI", sel = "MLGDI",
       args = list(LB = 3, rmax = 0.19)),   # 论文代码里硬编码 0.19
  list(tag = "SWDGDI", paper = "SWDGDI", sel = "SWDGDI",
       args = list(LB = 3, W = W1, devdir = "shortfall")),
  list(tag = "CP_SWDGDI", paper = "CP_SWDGDI", sel = "CP_SWDGDI",
       args = list(LB = 3, W = W1, devdir = "shortfall", r = 0.2, s = 1.6))
)

res <- vector("list", length(runs))
for (i in seq_along(runs)) {
  r <- runs[[i]]
  cat("   正在跑 / running：", r$tag, " ... ", sep = "")
  t0 <- Sys.time()
  out <- p01_run(bank, d$dat, selection = r$sel, estimator = "MAP",
                 termination = p01_stop_fixed(CFG$L), start = "random",
                 args = r$args, truth = d$attribute, seed = CFG$seed_run + i)
  sec <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  cat("完成（", sprintf("%.0f", sec), " 秒）\n", sep = "")

  idx <- p01_indices(out)
  res[[i]] <- data.frame(
    tag = r$tag, paper = r$paper,
    PCCR = unname(idx[["PMR"]]), AAMR = unname(idx[["AMR"]]),
    maxexp = unname(idx[["exposure_max"]]),
    TOR = unname(idx[["TOR"]]), chi2 = unname(idx[["chi2"]]),
    sec = sec, stringsAsFactors = FALSE
  )
}
res <- do.call(rbind, res)


## ---- 5. 与论文并排 / side by side with the paper ---------------------------
paper_val <- function(col) PAPER[[col]][match(res$paper, PAPER$label)]
fmt <- function(x) ifelse(is.na(x), "  —  ", sprintf("%.3f", x))

cmp <- data.frame(
  "方法"          = res$tag,
  "PCCR(本机)"    = sprintf("%.3f", res$PCCR),
  "PCCR(论文)"    = fmt(paper_val("PCCR")),
  "AAMR(本机)"    = sprintf("%.3f", res$AAMR),
  "AAMR(论文)"    = fmt(paper_val("AAMR")),
  "maxexp(本机)"  = sprintf("%.3f", res$maxexp),
  "maxexp(论文)"  = fmt(paper_val("maxexp")),
  "TOR(本机)"     = sprintf("%.3f", res$TOR),
  "TOR(论文)"     = fmt(paper_val("TOR")),
  "卡方(本机)"    = ifelse(is.na(res$chi2), "  —  ", sprintf("%.2f", res$chi2)),
  "卡方(论文)"    = ifelse(is.na(paper_val("chi2")), "  —  ",
                           sprintf("%.2f", paper_val("chi2"))),
  stringsAsFactors = FALSE, check.names = FALSE
)

cat("\n【与论文 Table 3/4/5（HD-unif）并排】\n")
print(cmp, row.names = FALSE)

cat("\n【PCCR 排序 / ordering】\n")
p_ord <- PAPER[order(-PAPER$PCCR), ]
mine  <- res[order(-res$PCCR), ]
cat("  论文 : ", paste(p_ord$label, sprintf("%.3f", p_ord$PCCR),
                        sep = "=", collapse = " > "), "\n", sep = "")
cat("  本机 : ", paste(mine$tag, sprintf("%.3f", mine$PCCR),
                        sep = "=", collapse = " > "), "\n", sep = "")

cat("\n  注：本机 N = ", CFG$N, "（论文 3200），PCCR 抽样标准误约 ",
    sprintf("%.3f", sqrt(0.25 / CFG$N)),
    "；差值在 2 个标准误内可视为一致。\n", sep = "")


## ---- 6. 保存 / save ---------------------------------------------------------
out_dir <- file.path(getwd(), "results")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
stamp <- format(Sys.time(), "%Y%m%d-%H%M")
f <- file.path(out_dir, paste0("replicate-2021-HD-unif-", stamp, ".csv"))
utils::write.csv(cmp, f, row.names = FALSE, fileEncoding = "UTF-8")
cat("\n  结果已保存 / saved:", f, "\n", sep = "")
