# =============================================================================
# dev-check-npoly.R  —  多级非参数模块（npoly）的开发期自检
#                       development-time checks for the npoly module
# -----------------------------------------------------------------------------
# 这不是正式测试（那些在 tests/testthat/ 里），而是**可手动重跑**的检核脚本，
# 用来证明开发过程中报告过的每个数字是怎么算出来的。
#
# 用法：
#   Rscript scripts/dev-check-npoly.R
#
# 每一节对应开发报告里的一个结论，末尾打印通过/失败汇总。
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
## 1. Qc 生成
## ---------------------------------------------------------------------------
cat("\n=== 1. Qc 生成 ===\n")
Qc <- npoly_gen_Qc(J = 6, K = 3, seed = 1)
chk("默认全 3 类别", all(table(Qc[, 1]) == 2L))
chk("每步至少 1 个属性", all(rowSums(Qc[, -(1:2)]) >= 1))
chk("各步互不相同", all(vapply(split(seq_len(nrow(Qc)), Qc[, 1]), function(i)
  nrow(unique(Qc[i, -(1:2), drop = FALSE])) == length(i), logical(1))))
Qc2 <- npoly_gen_Qc(J = 6, K = 3, seed = 2, n_categories = c("2" = 2, "3" = 3, "4" = 1))
chk("n_categories 展开", identical(as.vector(table(Qc2[, 1])),
                                   c(1L, 1L, 2L, 2L, 2L, 3L)))
r <- tryCatch({npoly_gen_Qc(J = 5, K = 3, n_categories = c("3" = 2)); "no"},
              error = function(e) conditionMessage(e))
chk("和不等于 J 要报错", grepl("必须等于", r))

## ---------------------------------------------------------------------------
## 2. 题库：IRP 与两个恒等式
## ---------------------------------------------------------------------------
cat("\n=== 2. 题库 ===\n")
Qc_toy <- rbind(c(1, 1, 1, 0), c(1, 2, 0, 1),
                c(2, 1, 0, 1), c(2, 2, 1, 1))
bank <- npoly_bank(Qc_toy)
chk("IRP 题 1 = (0,1,0,2)", identical(as.integer(bank$irp[1, ]), c(0L, 1L, 0L, 2L)))
chk("IRP 题 2 = (0,0,1,2)", identical(as.integer(bank$irp[2, ]), c(0L, 0L, 1L, 2L)))
chk("恒等式 Σ_h eta_c = IRP", all(vapply(seq_len(bank$J), function(j)
  all(as.integer(colSums(bank$eta_c[[j]])) == as.integer(bank$irp[j, ])),
  logical(1))))
chk("eta_c <= eta_d", all(vapply(seq_len(bank$J), function(j)
  all(bank$eta_c[[j]] <= bank$eta_d[[j]]), logical(1))))
chk("坍缩类：单属性 2 类", length(bank$collapsed[[1]]) == 2L)
chk("坍缩类：双属性 4 类", length(bank$collapsed[[2]]) == 4L)

## ---------------------------------------------------------------------------
## 3. MD-NDI 手算值
## ---------------------------------------------------------------------------
cat("\n=== 3. MD-NDI 手算对照 ===\n")
w_manual <- exp(-c(1, 0, 1, 1)) / sum(exp(-c(1, 0, 1, 1)))
chk("权重与手算一致", isTRUE(all.equal(unname(npoly_post(bank, 1L, 1L)),
                                       unname(w_manual), tolerance = 1e-12)))
v <- npoly_ed(bank, 1L, 1L, 2L)
chk("MD-NDI_2 = 0.7434441118", abs(v - 0.7434441118) < 1e-9,
    sprintf("%.10f", v))
## 每一项 = 2p(1-p)
ok2 <- TRUE
for (h in npoly_scenarios(bank$max_score[2])) {
  q <- bank$stack_c[bank$rows_of[[2]][h], ]
  p <- sum(w_manual * q)
  if (abs(sum(w_manual * abs(q - p)) - 2 * p * (1 - p)) > 1e-12) ok2 <- FALSE
}
chk("每项都等于 2p(1-p)", ok2)

## ---------------------------------------------------------------------------
## 4. GMD 的退化与差别
## ---------------------------------------------------------------------------
cat("\n=== 4. GMD-NDI ===\n")
bank_w1 <- npoly_bank(Qc_toy, eta_w = bank$eta_c)
chk("w=1 时 GMD == MD",
    isTRUE(all.equal(unname(npoly_index(bank_w1, "GMD_NDI", 1L, 1L)),
                     unname(npoly_index(bank, "MD_NDI", 1L, 1L)),
                     tolerance = 1e-12)))
r <- tryCatch({npoly_index(bank, "GMD_NDI", 1L, 1L); "no"},
              error = function(e) conditionMessage(e))
chk("无 eta_w 时 GMD 报错", grepl("标定", r))

## ---------------------------------------------------------------------------
## 5. 数据生成与标定
## ---------------------------------------------------------------------------
cat("\n=== 5. 生成与标定 ===\n")
Qc3 <- npoly_gen_Qc(J = 6, K = 3, seed = 3)
d0 <- npoly_gen_data(Qc3, N = 60, model = "DINA", gs.parm = c(0, 0), seed = 4)
pats <- cdcat_patterns(3)
idx  <- match(apply(d0$attribute, 1, paste0, collapse = ""),
              apply(pats, 1, paste0, collapse = ""))
expi <- t(vapply(idx, function(a) d0$irp[, a], integer(nrow(d0$irp))))
chk("g=s=0 时数据 == IRP", identical(unname(expi), unname(d0$dat)))
chk("生成器 IRP == 题库 IRP",
    identical(unname(npoly_bank(Qc3)$irp), unname(d0$irp)))

d <- npoly_gen_data(Qc3, N = 300, model = "DINA", gs.parm = c(0.15, 0.15), seed = 5)
cal <- npoly_calibrate(d$dat, Qc3)
chk("标定收敛", cal$calibration$converged)
allw <- unlist(cal$weights)
chk("权重都在 [0,1]", all(allw >= 0 & allw <= 1))
chk("eta_w 都在 [0,1]", all(vapply(seq_len(cal$J), function(j)
  all(cal$eta_w[[j]] >= -1e-12 & cal$eta_w[[j]] <= 1 + 1e-12), logical(1))))
cat(sprintf("  info: 权重 %d 个，=1 %.1f%%，中间 %.1f%%，均值 %.3f\n",
            cal$calibration$n_weights, 100 * cal$calibration$at_one,
            100 * cal$calibration$in_between, cal$calibration$mean_w))

## ---------------------------------------------------------------------------
## 6. 主循环与配额
## ---------------------------------------------------------------------------
cat("\n=== 6. 主循环 ===\n")
Qc_mix <- npoly_gen_Qc(J = 30, K = 3, seed = 6,
                       n_categories = c("2" = 10, "3" = 12, "4" = 8))
d_mix <- npoly_gen_data(Qc_mix, N = 120, model = "DINA", gs.parm = c(0.15, 0.15), seed = 7)
bank_mix <- npoly_bank(Qc_mix)

out <- npoly_run(bank_mix, d_mix$dat, selection = "MD_NDI",
                 termination = npoly_stop_fixed(8L), truth = d_mix$attribute,
                 seed = 8)
chk("定长 8 题", all(out$test_length == 8L))
chk("无重复施测", all(vapply(out$administered, anyDuplicated, integer(1)) == 0L))

q <- c("2" = 3, "3" = 4, "4" = 3)
outq <- npoly_run(bank_mix, d_mix$dat, selection = "MD_NDI",
                  termination = npoly_stop_fixed(sum(q)), quota = q,
                  truth = d_mix$attribute, seed = 8)
chk("配额：每人构成正确", all(apply(outq$quota_used, 1, function(r)
  all(r == as.integer(q)))))

a <- npoly_run(bank_mix, d_mix$dat, termination = npoly_stop_fixed(6L), seed = 9)
b <- npoly_run(bank_mix, d_mix$dat, termination = npoly_stop_fixed(6L), seed = 9)
chk("同种子可复现", identical(a$administered, b$administered))

## ---------------------------------------------------------------------------
## 7. 指标
## ---------------------------------------------------------------------------
cat("\n=== 7. 指标 ===\n")
idx_out <- npoly_indices(out)
chk("指标个数 = 12 + K", length(idx_out) == 12L + 3L, length(idx_out))
chk("指标名齐全", all(c("n", "items", "test_length_mean", "test_length_sd",
                        "exposure_max", "exposure_mean", "over_02",
                        "unused_items", "TOR", "chi2", "PMR", "AMR",
                        "ACCR1", "ACCR2", "ACCR3") %in% names(idx_out)))
out_nt <- npoly_run(bank_mix, d_mix$dat, termination = npoly_stop_fixed(6L), seed = 9)
chk("无 truth 时 10 个", length(npoly_indices(out_nt)) == 10L)

cv <- npoly_precision_curve(out)
chk("精度曲线行数 = 定长", nrow(cv) == 8L)
sa <- npoly_score_accuracy(out)
chk("分数精度有 cor/mae/rmse",
    all(c("cor", "mae", "rmse") %in% names(sa)) && sa[["cor"]] <= 1 + 1e-12)

## MD 与 random 的对比
out_r <- npoly_run(bank_mix, d_mix$dat, selection = "RANDOM",
                   termination = npoly_stop_fixed(8L), truth = d_mix$attribute,
                   seed = 8)
pmr_md <- npoly_indices(out)[["PMR"]]
pmr_rd <- npoly_indices(out_r)[["PMR"]]
chk("MD-NDI 优于 random", pmr_md > pmr_rd,
    sprintf("MD %.3f vs random %.3f", pmr_md, pmr_rd))

## ---------------------------------------------------------------------------
cat("\n", strrep("-", 60), "\n", sep = "")
cat("通过 ", ok, " 项，失败 ", bad, " 项\n", sep = "")
if (bad > 0L) quit(status = 1L)
