# =============================================================================
# bank-quota-234.R  —  构造「2/3/4 类别题各约三分之一」的题库
# -----------------------------------------------------------------------------
# 用途：定长 20 题、配额 c("2"=7, "3"=7, "4"=6) 的 CAT 研究。
#
#   类别数:   2      3      4
#   步数:     1      2      3
#   题库题数: 10     10     10      (J = 30)
#   配额(L=20): 7    7      6       (合计 20，最接近三等分)
#
# 产物（写在 scripts/results/ 下）：
#   bank-234-Qc.csv        类别级 Qc 矩阵
#   bank-234-params.rds    步级完成概率（catprob.parm）
#   bank-234-bank.rds      ppoly_bank 对象
#   bank-234-ppoly.csv     题库摘要（ppoly_bank_details）
#
# 用法：
#   Rscript scripts/bank-quota-234.R
#   J_PER_CLASS=15 Rscript ...   # 每类 15 题（题库更大，曝光更均匀）
# =============================================================================

suppressPackageStartupMessages({
  if (requireNamespace("pkgload", quietly = TRUE)) pkgload::load_all(".", quiet = TRUE)
  else library(polycdcat)
})

PER   <- as.integer(Sys.getenv("J_PER_CLASS", "10"))   # 每类题数
K     <- 5L
QUAL  <- Sys.getenv("BANK_QUALITY", "HD")              # HD / LD
SEED  <- 20261209L

ncat <- c("2" = PER, "3" = PER, "4" = PER)

cat("\n", strrep("=", 70), "\n", sep = "")
cat(" 题库：2/3/4 类别各 ", PER, " 题（J = ", 3L * PER, "），K = ", K, "\n", sep = "")
cat(strrep("=", 70), "\n", sep = "")

## ---- 1. Qc ---------------------------------------------------------------
Qc <- npoly_gen_qc <- ppoly_gen_Qc(J = 3L * PER, K = K, seed = SEED,
                                   n_categories = ncat)
steps <- as.vector(table(Qc[, 1L]))
cat("\n[1] Qc：", nrow(Qc), " 行（总步数），", ncol(Qc), " 列\n", sep = "")
cat("    每题步数分布：", paste(names(table(steps)), table(steps),
                               sep = "步=", collapse = "，"), "\n", sep = "")
cat("    对应类别数：  ", paste(names(table(steps + 1L)), table(steps + 1L),
                               sep = "类=", collapse = "，"), "\n", sep = "")

## restricted 的两条不变量
A <- Qc[, -(1:2)]
per_item <- split(seq_len(nrow(Qc)), Qc[, 1L])
overlap <- vapply(per_item, function(ii) any(colSums(A[ii, , drop = FALSE]) > 1L),
                  logical(1))
cat("    各步互不重叠：", if (any(overlap)) "否 ✗" else "是 ✓", "\n", sep = "")
cat("    每步至少 1 个属性：", if (all(rowSums(A) >= 1L)) "是 ✓" else "否 ✗", "\n", sep = "")

## ---- 2. 题目参数 ----------------------------------------------------------
cp <- ppoly_make_parms(Qc, quality = QUAL, seed = SEED + 1L)
cat("\n[2] 参数：", length(cp), " 个步级向量（= 总步数），质量 ", QUAL, "\n", sep = "")
cat("    每个向量长度 = 2^(该步属性数)：",
    paste(unique(vapply(cp, length, integer(1))), collapse = "/"), "\n", sep = "")

## ---- 3. 题库：用**估计的**参数 --------------------------------------------
## 现实流程是「一批作答数据 -> 拟合 -> 题库」，所以这里先从真参数抽一个
## 独立的标定样本，用 ppoly_fit() 估计参数，再用估计值建库。
N0 <- as.integer(Sys.getenv("N_CALIB", "1000"))
cat("\n[3] 标定：从真参数抽 N0 =", N0, "的独立样本，再拟合\n")
d_cal <- ppoly_gen_data(Qc, N = N0, model = "GDINA", catprob.parm = cp,
                        seed = SEED + 10L)
t0 <- Sys.time()
bank <- ppoly_fit(d_cal$dat, Qc, model = "GDINA")
fit_sec <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
cat("    拟合完成，", round(fit_sec, 1), " 秒；source = ",
    bank$source, "\n", sep = "")

## 拟合值与真值的差距（诊断用）
bank_true <- ppoly_bank_from_parms(Qc, model = "GDINA", catprob.parm = cp)
gap <- max(vapply(seq_len(bank$J), function(j)
  max(abs(bank$probs[[j]] - bank_true$probs[[j]])), numeric(1)))
cat("    拟合 probs 与真值最大差：", sprintf("%.4f", gap), "\n", sep = "")

cat("\n[3b] 题库：J = ", bank$J, "，K = ", bank$K, "，",
    "kl 数组 ", paste(dim(bank$kl), collapse = "×"), "\n", sep = "")

det <- ppoly_bank_details(bank)
cat("\n    前 6 题：\n")
print(head(det, 6L), row.names = FALSE)
cat("\n    各类别题的题数：\n")
print(table(det$n_cat))

## ---- 4. 配额演示（定长 20）------------------------------------------------
q <- c("2" = 7L, "3" = 7L, "4" = 6L)
cat("\n[4] 配额：", paste(names(q), q, sep = "×", collapse = " + "),
    " = ", sum(q), " 题（2/3/4 各约 1/3）\n", sep = "")

d <- ppoly_gen_data(Qc, N = 100L, model = "GDINA", catprob.parm = cp,
                    seed = SEED + 2L)
out <- ppoly_run(bank, d$dat, selection = "PWKL",
                 termination = ppoly_stop_fixed(20L),
                 quota = q, truth = d$attribute, seed = SEED + 3L)

cat("    每人题数：", paste(unique(out$test_length), collapse = ","), "\n", sep = "")
cat("    前 3 人构成：\n")
print(head(out$quota_used, 3L))
cat("    实际占比：",
    paste(sprintf("%.3f", colSums(out$quota_used) / sum(out$quota_used)),
          collapse = " / "), "\n", sep = "")
cat("    PMR = ", sprintf("%.4f", ppoly_indices(out)[["PMR"]]),
    "，AMR = ", sprintf("%.4f", ppoly_indices(out)[["AMR"]]), "\n", sep = "")

## ---- 5. 保存 --------------------------------------------------------------
out_dir <- "scripts/results"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
utils::write.csv(Qc, file.path(out_dir, "bank-234-Qc.csv"),
                 row.names = FALSE, fileEncoding = "UTF-8")
saveRDS(cp,   file.path(out_dir, "bank-234-params.rds"))
saveRDS(bank,      file.path(out_dir, "bank-234-fit.rds"))      # 估计参数
saveRDS(bank_true, file.path(out_dir, "bank-234-true.rds"))     # 真参数（对照）
utils::write.csv(det, file.path(out_dir, "bank-234-ppoly.csv"),
                 row.names = FALSE, fileEncoding = "UTF-8")

cat("\n  已保存 / saved:\n")
for (f in c("bank-234-Qc.csv", "bank-234-params.rds",
            "bank-234-bank.rds", "bank-234-ppoly.csv")) {
  cat("    ", file.path(out_dir, f), "\n", sep = "")
}

## ---- 6. 复用示例 ----------------------------------------------------------
cat("\n  复用：\n")
cat("    bank <- readRDS('scripts/results/bank-234-bank.rds')\n")
cat("    cp   <- readRDS('scripts/results/bank-234-params.rds')\n")
cat("    d    <- ppoly_gen_data(bank$Qc, N = 500, model = 'GDINA',\n")
cat("                           catprob.parm = cp, seed = 1)\n")
cat("    out  <- ppoly_run(bank, d$dat, 'PWKL', ppoly_stop_fixed(20),\n")
cat("                      quota = c('2' = 7, '3' = 7, '4' = 6),\n")
cat("                      truth = d$attribute, seed = 2)\n")
