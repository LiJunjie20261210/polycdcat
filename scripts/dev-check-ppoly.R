# =============================================================================
# dev-check-ppoly.R  —  多级参数模块（ppoly）的开发期自检
#                       development-time checks for the ppoly module
# -----------------------------------------------------------------------------
# 这不是正式的 testthat 测试（P6 会另写），而是**可手动重跑**的检核脚本，
# 用来证明开发过程中报告过的每一个数字是怎么算出来的。
#
# 用法：
#   Rscript scripts/dev-check-ppoly.R
# 或在 RStudio 里 source()。
#
# 每一节对应开发报告里的一个结论，末尾打印 PASS/FAIL 汇总。
# =============================================================================

suppressPackageStartupMessages({
  if (requireNamespace("pkgload", quietly = TRUE)) {
    pkgload::load_all(".", quiet = TRUE)
  } else {
    library(polycdcat)
  }
})

ok <- 0L; bad <- 0L
chk <- function(label, cond, extra = "") {
  if (isTRUE(cond)) { ok <<- ok + 1L; cat("  ok   ", label, "\n", sep = "") }
  else { bad <<- bad + 1L; cat("  FAIL ", label, "  ", extra, "\n", sep = "") }
}

## ---------------------------------------------------------------------------
## 1. Qc 生成：默认全 3 类别（每题 2 步）
## ---------------------------------------------------------------------------
cat("\n=== 1. Qc：默认全 3 类别 ===\n")
Qc <- ppoly_gen_Qc(J = 6, K = 3, seed = 1)
chk("每题 2 步", all(table(Qc[, 1]) == 2L))
chk("所有步至少 1 个属性", all(rowSums(Qc[, -(1:2)]) >= 1))
chk("各步集合互不相同", all(vapply(split(seq_len(nrow(Qc)), Qc[, 1]),
                                    function(i) nrow(unique(Qc[i, -(1:2), drop = FALSE])) == length(i),
                                    logical(1))))

## ---------------------------------------------------------------------------
## 2. Qc 生成：混合类别数（n_categories）
## ---------------------------------------------------------------------------
cat("\n=== 2. Qc：混合类别数 ===\n")
Qc2 <- ppoly_gen_Qc(J = 6, K = 3, seed = 2,
                    n_categories = c("2" = 2, "3" = 3, "4" = 1))
steps <- as.vector(table(Qc2[, 1]))
chk("前 2 题 1 步", all(steps[1:2] == 1L))
chk("中间 3 题 2 步", all(steps[3:5] == 2L))
chk("最后 1 题 3 步", steps[6] == 3L)

cat("=== 2b. n_categories 数量之和不等于 J 要报错 ===\n")
r <- tryCatch({ ppoly_gen_Qc(J = 5, K = 3, n_categories = c("3" = 2)); "没报错" },
              error = function(e) conditionMessage(e))
chk("数量之和不符时报错", grepl("必须等于", r), substr(r, 1, 40))

## ---------------------------------------------------------------------------
## 3. restricted vs unrestricted
## ---------------------------------------------------------------------------
cat("\n=== 3. restricted / unrestricted ===\n")
Qr <- ppoly_gen_Qc(J = 4, K = 3, mode = "restricted", seed = 3)
Qu <- ppoly_gen_Qc(J = 4, K = 3, mode = "unrestricted", seed = 3)
chk("restricted 各步不同", all(vapply(split(seq_len(nrow(Qr)), Qr[, 1]),
    function(i) nrow(unique(Qr[i, -(1:2), drop = FALSE])) == length(i), logical(1))))
chk("unrestricted 各步相同", all(vapply(split(seq_len(nrow(Qu)), Qu[, 1]),
    function(i) nrow(unique(Qu[i, -(1:2), drop = FALSE])) == 1L, logical(1))))

## ---------------------------------------------------------------------------
## 4. 生成数据 + 拟合 + 概率张量
## ---------------------------------------------------------------------------
cat("\n=== 4. 生成 / 拟合 / 概率张量 ===\n")
Qc3 <- ppoly_gen_Qc(J = 8, K = 4, seed = 11,
                    n_categories = c("2" = 3, "3" = 3, "4" = 2))
invisible(utils::capture.output(d <- ppoly_gen_data(Qc3, N = 600, catprob.parm = ppoly_make_parms(Qc3, seed = 12), seed = 12)))
chk("类别数 2,2,2,3,3,3,4,4",
    all((apply(d$dat, 2, max) + 1L) == c(2, 2, 2, 3, 3, 3, 4, 4)))
invisible(utils::capture.output(bank <- ppoly_fit(d$dat, Qc3, model = "GDINA")))
K <- bank$K
chk("probs 是长度 J 的 list", is.list(bank$probs) && length(bank$probs) == bank$J)
chk("第 j 题的矩阵是 (m_j+1) × 2^K",
    all(vapply(seq_len(bank$J), function(j)
      all(dim(bank$probs[[j]]) == c(bank$max_score[j] + 1L, 2^K)), logical(1))))
chk("每个模式类别概率和为 1",
    all(vapply(bank$probs, function(m) all(abs(colSums(m) - 1) < 1e-8), logical(1))))
chk("IRP 不超过各题满分",
    all(bank$irp <= matrix(bank$max_score, bank$J, ncol(bank$irp))))

## ---------------------------------------------------------------------------
## 5. 似然 / 估计器
## ---------------------------------------------------------------------------
cat("\n=== 5. 似然与三种估计器 ===\n")
adm <- c(1L, 4L); resp <- c(1L, 2L)
lik <- ppoly_lik(bank, resp, adm, 1)
chk("似然落在 (0,1]", lik > 0 && lik <= 1, round(lik, 8))
for (m in c("MLE", "MAP", "EAP")) {
  e <- ppoly_estimate(bank, resp, adm, m)
  chk(paste0(m, " 返回长度 K 的 0/1 向量"),
      length(e) == K && all(e %in% c(0L, 1L)))
}
r <- tryCatch({ ppoly_estimate(bank, 5L, 1L, "MLE"); "没报错" },
              error = function(e) conditionMessage(e))
chk("越界作答应报错", grepl("超出", r), substr(r, 1, 40))

## ---------------------------------------------------------------------------
## 6. KL 与手算一致
## ---------------------------------------------------------------------------
cat("\n=== 6. KL 手算对照（题 8）===\n")
post <- ppoly_post(bank, resp, adm)
a_hat <- as.integer(crossprod(post, bank$patterns) >= 0.5)
P <- bank$probs[[8]]
a_idx <- which(rowSums(abs(sweep(bank$patterns, 2L, a_hat))) == 0)
p_hat <- P[, a_idx]
kl_manual <- sum(vapply(seq_len(ncol(P)), function(c) {
  r <- p_hat / P[, c]
  sum(ifelse(p_hat > 0 & r > 0, log(r) * p_hat, 0))
}, numeric(1)))
kl_fun <- ppoly_kl_family(bank, resp, adm, 8)[["KL"]]
chk("KL 与手算一致", abs(kl_manual - kl_fun) < 1e-10,
    paste(round(kl_manual, 6), "vs", round(kl_fun, 6)))

## ---------------------------------------------------------------------------
## 7. GDI 不是恒为零、MPWKL 不爆炸
## ---------------------------------------------------------------------------
cat("\n=== 7. GDI 与 MPWKL 的数值健全性 ===\n")
g <- ppoly_gdi(bank, resp, adm, 8)
chk("GDI > 0（平方偏差）", g > 0, round(g, 6))
fam <- ppoly_kl_family(bank, resp, adm, 8)
chk("四个分量都是有限值", all(is.finite(fam)),
    paste(round(fam, 4), collapse = ", "))
chk("MPWKL 量级合理（< 1e3）", abs(fam[["MPWKL"]]) < 1e3, round(fam[["MPWKL"]], 4))

## ---------------------------------------------------------------------------
## 8. 五种方法都能给出分数向量
## ---------------------------------------------------------------------------
cat("\n=== 8. 五种选题方法 ===\n")
for (m in ppoly_methods()$method) {
  s <- ppoly_index(bank, m, resp, adm)
  chk(paste0(m, "：长度 J、已答为 -Inf"), length(s) == bank$J && all(is.infinite(s[adm])))
}

## ---------------------------------------------------------------------------
## 9. 主循环 + 四种终止 + 指标个数
## ---------------------------------------------------------------------------
cat("\n=== 9. 主循环与指标 ===\n")
idx_ref <- c("n","items","test_length_mean","test_length_sd","exposure_max",
             "exposure_mean","over_02","unused_items","TOR","chi2","PMR","AMR")
for (m in c("KL", "PWKL", "HKL", "MPWKL", "GDI")) {
  out <- ppoly_run(bank, d$dat[1:60, , drop = FALSE], selection = m,
                   termination = ppoly_stop_fixed(5L),
                   truth = d$attribute[1:60, , drop = FALSE], seed = 1)
  idx <- ppoly_indices(out)
  chk(paste0(m, "：指标个数 = 12 + K"), length(idx) == 12L + K,
      length(idx))
  chk(paste0(m, "：题量精确 5"), all(out$test_length == 5L))
}
out <- ppoly_run(bank, d$dat[1:60, , drop = FALSE], selection = "PWKL",
                 termination = ppoly_stop_fixed(5L),
                 truth = d$attribute[1:60, , drop = FALSE], seed = 1)
idx <- ppoly_indices(out)
chk("指标名与 p01 一致", all(idx_ref %in% names(idx)),
    paste(setdiff(idx_ref, names(idx)), collapse = ","))

## ---------------------------------------------------------------------------
## 10. 首题固定
## ---------------------------------------------------------------------------
cat("\n=== 10. 首题固定 ===\n")
fi <- rep(2L, 60)
o <- ppoly_run(bank, d$dat[1:60, , drop = FALSE], selection = "KL",
               termination = ppoly_stop_fixed(4L), first_item = fi, seed = 5)
chk("所有人的首题都是第 2 题",
    all(vapply(o$administered, function(x) x[1], integer(1)) == 2L))

## ---------------------------------------------------------------------------
cat("\n", strrep("-", 60), "\n", sep = "")
cat("通过 ", ok, " 项，失败 ", bad, " 项\n", sep = "")
if (bad > 0L) quit(status = 1L)
