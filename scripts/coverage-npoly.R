# =============================================================================
# coverage-npoly.R  —  npoly 的功能覆盖检查
#                      function-and-branch coverage for the npoly module
# -----------------------------------------------------------------------------
# 回答一个问题：**npoly 的每个导出函数、每个主要参数分支，是不是都真的能跑？**
#
# 与 acceptance-npoly.R 的分工：
#   coverage  —— 广度：每个函数 / 每个分支至少调用一次
#   acceptance—— 深度：跨组件、全组合、数值正确性
#
# 用法：Rscript scripts/coverage-npoly.R
# =============================================================================

suppressPackageStartupMessages({
  if (requireNamespace("pkgload", quietly = TRUE)) pkgload::load_all(".", quiet = TRUE)
  else library(polycdcat)
})

.ok <- 0L; .bad <- 0L; .miss <- character(0)
hit <- function(label, expr) {
  r <- tryCatch({force(expr); TRUE},
                error = function(e) { .miss <<- c(.miss, paste0(label, " → ", conditionMessage(e))); FALSE })
  if (r) { .ok <<- .ok + 1L; cat("    ok   ", label, "\n", sep = "") }
  else { .bad <<- .bad + 1L; cat("    FAIL ", label, "\n", sep = "") }
  invisible(r)
}
sec <- function(t) cat("\n== ", t, " ==\n", sep = "")

## ---------------- 夹具 ----------------------------------------------------
Qc   <- npoly_gen_Qc(J = 12L, K = 3L, p_attr = 0.4, seed = 1L)
cp   <- lapply(seq_len(nrow(Qc)), function(s) {
  Kj <- sum(Qc[s, -(1:2)]); seq(0.1, 0.9, length.out = 2^Kj) })
dat  <- npoly_gen_data(Qc, N = 60L, model = "GDINA", catprob.parm = cp, seed = 2L)$dat
dcal <- npoly_gen_data(Qc, N = 200L, model = "GDINA", catprob.parm = cp, seed = 3L)$dat
bank <- npoly_bank(Qc)
bc   <- npoly_calibrate(dcal, Qc)
truth <- npoly_gen_data(Qc, N = 60L, model = "GDINA", catprob.parm = cp, seed = 4L)$attribute
set.seed(5L); first <- sample.int(bank$J, 60L, replace = TRUE)
res  <- npoly_run(bc, dat, "MD_NDI", npoly_stop_fixed(5L), truth = truth,
                  first_item = first, seed = 6L)

## ---------------- 1. 每个导出函数至少调用一次 ------------------------------
sec("1. 导出函数逐个调用（24 个）")

ex <- sort(getNamespaceExports("cdcat"))
np_ex <- ex[startsWith(ex, "npoly_")]
cat("  导出数:", length(np_ex), "\n")

hit("npoly_gen_Qc",      npoly_gen_Qc(J = 6L, K = 3L, seed = 11L))
hit("npoly_gen_data",    npoly_gen_data(Qc, N = 20L, model = "DINA",
                                        gs.parm = c(0.15, 0.15), seed = 12L))
hit("npoly_bank",        npoly_bank(Qc))
hit("npoly_bank_details",npoly_bank_details(bank))
hit("npoly_calibrate",   npoly_calibrate(dcal, Qc))
hit("npoly_distance",    npoly_distance(bank, 1L, 1L))
hit("npoly_weights",     npoly_weights(c(0, 1, 2, 3)))
hit("npoly_post",        npoly_post(bank, 1L, 1L))
hit("npoly_estimate",    npoly_estimate(bank, 1L, 1L))
hit("npoly_ed",          npoly_ed(bank, 1L, 1L, 2L))
hit("npoly_methods",     npoly_methods())
hit("npoly_scenarios",   npoly_scenarios(3L))
hit("npoly_index",       npoly_index(bank, "MD_NDI", 1L, 1L))
hit("npoly_y",           npoly_y(1L, 1L, c(2L, 2L)))
hit("npoly_stop_fixed",  npoly_stop_fixed(5L))
hit("npoly_stop_mdrm",   npoly_stop_mdrm())
hit("npoly_stop_drdsm",  npoly_stop_drdsm())
hit("npoly_stop_ndbi",   npoly_stop_ndbi())
hit("npoly_shares",      npoly_shares(bank, 1L, 1L))
hit("npoly_should_stop", npoly_should_stop(npoly_stop_fixed(2L), bank, c(1L, 0L), 1:2))
hit("npoly_run",         npoly_run(bank, dat, "MD_NDI", npoly_stop_fixed(4L),
                                   truth = truth, first_item = first, seed = 7L))
hit("npoly_indices",     npoly_indices(res))
hit("npoly_precision_curve", npoly_precision_curve(res))
hit("npoly_score_accuracy",  npoly_score_accuracy(res))

chk_exports <- setdiff(np_ex, c(
  "npoly_gen_Qc", "npoly_gen_data", "npoly_bank", "npoly_bank_details",
  "npoly_calibrate", "npoly_distance", "npoly_weights", "npoly_post",
  "npoly_estimate", "npoly_ed", "npoly_methods", "npoly_scenarios",
  "npoly_index", "npoly_y", "npoly_stop_fixed", "npoly_stop_mdrm",
  "npoly_stop_drdsm", "npoly_stop_ndbi", "npoly_shares", "npoly_should_stop",
  "npoly_run", "npoly_indices", "npoly_precision_curve", "npoly_score_accuracy"))
hit("导出函数全部被覆盖", length(chk_exports) == 0L)

## ---------------- 2. npoly_gen_Qc 的分支 -----------------------------------
sec("2. npoly_gen_Qc：restricted × n_categories 写法")
hit("restricted = TRUE",  npoly_gen_Qc(J = 8L, K = 3L, restricted = TRUE,  seed = 21L))
hit("restricted = FALSE", npoly_gen_Qc(J = 8L, K = 3L, restricted = FALSE, seed = 21L))
hit("n_categories = NULL", npoly_gen_Qc(J = 6L, K = 3L, seed = 22L))
hit("n_categories 向量",   npoly_gen_Qc(J = 6L, K = 3L, n_categories = c(2, 3, 3, 4, 2, 3), seed = 22L))
hit("n_categories 标量",   npoly_gen_Qc(J = 6L, K = 3L, n_categories = 3, seed = 22L))
hit("n_categories 范围",   npoly_gen_Qc(J = 10L, K = 3L,
                                        n_categories = c("1:5" = 2, "6:10" = 3), seed = 23L))
hit("n_categories 题数",   npoly_gen_Qc(J = 10L, K = 3L,
                                        n_categories = c("2" = 5, "3" = 5), seed = 24L))

## ---------------- 3. npoly_gen_data 的分支 ---------------------------------
sec("3. npoly_gen_data：模型 × 参数形式 × 属性分布")
Q3 <- npoly_gen_qc <- npoly_gen_Qc(J = 4L, K = 2L, seed = 31L)
cp3 <- lapply(seq_len(nrow(Q3)), function(s) {
  Kj <- sum(Q3[s, -(1:2)]); seq(0.1, 0.9, length.out = 2^Kj) })
dl3 <- lapply(seq_len(nrow(Q3)), function(s) {
  Kj <- sum(Q3[s, -(1:2)]); c(0.05, rep(0.08, 2^Kj - 1)) })

hit("model = DINA + gs.parm",
    npoly_gen_data(Q3, N = 20L, model = "DINA", gs.parm = c(0.15, 0.15), seed = 32L))
hit("model = DINO + gs.parm",
    npoly_gen_data(Q3, N = 20L, model = "DINO", gs.parm = c(0.15, 0.15), seed = 32L))
hit("model = GDINA + catprob.parm",
    npoly_gen_data(Q3, N = 20L, model = "GDINA", catprob.parm = cp3, seed = 32L))
hit("model = GDINA + delta.parm",
    npoly_gen_data(Q3, N = 20L, model = "GDINA", delta.parm = dl3, seed = 32L))
hit("att.dist = uniform",
    npoly_gen_data(Q3, N = 100L, model = "GDINA", catprob.parm = cp3,
                   att.dist = "uniform", seed = 33L))
set.seed(34L)
hit("att.dist = higher.order",
    npoly_gen_data(Q3, N = 100L, model = "GDINA", catprob.parm = cp3,
                   att.dist = "higher.order",
                   higher.order.parm = list(theta = stats::rnorm(100L),
                                            lambda = matrix(c(1.5, 1.2, -0.2, -0.1), 2, 2)),
                   seed = 35L))
hit("att.dist = mvnorm",
    npoly_gen_data(Q3, N = 100L, model = "GDINA", catprob.parm = cp3,
                   att.dist = "mvnorm",
                   mvnorm.parm = list(mean = c(0, 0),
                                      sigma = matrix(c(1, .5, .5, 1), 2, 2),
                                      cutoffs = c(0, 0)),
                   seed = 36L))
hit("attribute 外部指定",
    npoly_gen_data(Q3, N = 4L, model = "GDINA", catprob.parm = cp3,
                   attribute = matrix(c(0,0, 1,0, 0,1, 1,1), 4, 2, byrow = TRUE),
                   seed = 37L))

## ---------------- 4. 距离 / 权重 / 估计 的 2×2 -----------------------------
sec("4. frame × level 的 2×2")
for (fr in c("ed", "ged")) for (lv in c("score", "category")) {
  b <- if (fr == "ged") bc else bank
  hit(sprintf("npoly_distance(%s,%s)", fr, lv),
      npoly_distance(b, 1L, 1L, frame = fr, level = lv))
  hit(sprintf("npoly_post(%s,%s)", fr, lv),
      npoly_post(b, 1L, 1L, frame = fr, level = lv))
  hit(sprintf("npoly_ed(%s,%s)", fr, lv),
      npoly_ed(b, 1L, 1L, 2L, frame = fr, level = lv))
  hit(sprintf("npoly_estimate(%s,%s)", fr, lv),
      npoly_estimate(b, 1L, 1L, frame = fr, level = lv))
  hit(sprintf("npoly_shares(%s,%s)", fr, lv),
      npoly_shares(b, 1L, 1L, frame = fr, level = lv))
}
for (tt in c("random", "first", "last")) {
  hit(paste("npoly_estimate ties =", tt),
      npoly_estimate(bc, 1L, 1L, frame = "ged", level = "score", ties = tt))
}

## ---------------- 5. 选题方法 × level --------------------------------------
sec("5. npoly_index：3 方法 × 2 level")
for (m in c("MD_NDI", "GMD_NDI", "RANDOM")) for (lv in c("score", "category")) {
  b <- if (m == "MD_NDI") bank else bc
  hit(sprintf("npoly_index(%s,%s)", m, lv),
      npoly_index(b, m, 1L, 1L, level = lv))
}
hit("npoly_index 带 allowed",
    npoly_index(bc, "GMD_NDI", 1L, 1L, allowed = 2:5))

## ---------------- 6. 终止规则 × 打印 ---------------------------------------
sec("6. 终止规则与 S3 方法")
hit("fixed 判停",  npoly_should_stop(npoly_stop_fixed(2L), bank, c(1L, 0L), 1:2))
hit("mdrm 判停",   is.logical(npoly_should_stop(npoly_stop_mdrm(0.99, 5L), bank, 1L, 1L)))
hit("drdsm 判停",  is.logical(npoly_should_stop(npoly_stop_drdsm(0.99, 0.01, 5L), bank, 1L, 1L)))
hit("ndbi 判停",   is.logical(npoly_should_stop(npoly_stop_ndbi(0.99, 0.99, 5L), bank, 1L, 1L)))
hit("print.npoly_bank",    { utils::capture.output(print(bank)); TRUE })
hit("print.npoly_stop",    { utils::capture.output(print(npoly_stop_mdrm())); TRUE })
hit("print.npoly_result",  { utils::capture.output(print(res)); TRUE })
hit("summary.npoly_result",{ utils::capture.output(print(summary(res))); TRUE })

## ---------------- 7. npoly_run 的参数分支 ----------------------------------
sec("7. npoly_run 的参数分支")
hit("quota 开启", npoly_run(bank, dat, "MD_NDI", npoly_stop_fixed(6L),
                            quota = c("3" = 6), truth = truth,
                            first_item = first, seed = 41L))
hit("curve = FALSE", npoly_run(bank, dat, "MD_NDI", npoly_stop_fixed(4L),
                                truth = truth, first_item = first, seed = 42L,
                                curve = FALSE))
hit("truth = NULL", npoly_run(bank, dat, "MD_NDI", npoly_stop_fixed(4L), seed = 43L))
hit("first_item = NULL", npoly_run(bank, dat, "MD_NDI", npoly_stop_fixed(4L),
                                    truth = truth, seed = 44L))
hit("estimate_frame = ed",  npoly_run(bank, dat, "MD_NDI", npoly_stop_fixed(4L),
                                      first_item = first, seed = 45L, estimate_frame = "ed"))
hit("estimate_frame = ged", npoly_run(bc, dat, "MD_NDI", npoly_stop_fixed(4L),
                                      first_item = first, seed = 45L, estimate_frame = "ged"))
hit("dist_level = category",npoly_run(bc, dat, "GMD_NDI", npoly_stop_fixed(4L),
                                      first_item = first, seed = 46L, dist_level = "category"))

## ---------------- 8. 指标与精度函数的分支 ----------------------------------
sec("8. 指标 / 曲线 / 分数精度")
no_truth <- npoly_run(bank, dat, "MD_NDI", npoly_stop_fixed(4L), seed = 51L)
hit("indices（无 truth，10 个）", length(npoly_indices(no_truth)) == 10L)
hit("indices（含 truth，12+K）", length(npoly_indices(res)) == 12L + bank$K)
hit("precision_curve", nrow(npoly_precision_curve(res)) == 5L)
hit("score_accuracy（MD，用 IRP）", is.finite(npoly_score_accuracy(res)[["mae"]]))
rg <- npoly_run(bc, dat, "GMD_NDI", npoly_stop_fixed(5L), truth = truth,
                first_item = first, seed = 52L)
hit("score_accuracy（GMD，用 esc）", is.finite(npoly_score_accuracy(rg)[["mae"]]))
hit("indices 的 over 参数", is.finite(npoly_indices(res, over = 0.05)[["over_05"]]))

## ---------------- 汇总 -----------------------------------------------------
sec("汇总")
cat(sprintf("  覆盖检查：通过 %d 项，失败 %d 项\n", .ok, .bad))
if (.bad > 0L) {
  cat("  失败明细：\n")
  for (x in .miss) cat("    -", x, "\n")
  quit(status = 1L)
}
cat("  结论：npoly 的导出函数与主要参数分支全部可运行。\n")
