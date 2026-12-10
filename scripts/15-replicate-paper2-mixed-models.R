# =============================================================================
# 15-replicate-paper2-mixed-models.R  ——  论文 2：题目随机指定 DINA / GDINA / ACDM
# -----------------------------------------------------------------------------
# 设计（用户指定）：
#   * J = 300：2 类题 100、3 类题 100、4 类题 100
#   * 每道题的生成模型从 {DINA, GDINA, ACDM} 中**随机指派**（各 1/3）
#   * 等配额选题（三类各占 1/3）：L=10 → 4/3/3；L=20 → 7/7/6
#   * K = 5，p_attr = 0.3，HD 质量
#   * 标定 N0 ∈ {100, 300, 500}，施测 N = 300，L ∈ {10, 20}
#   * 方法：非参数 MD_NDI / GMD_NDI；参数 PWKL / GDI / MPWKL
#
# 【关键实现】`ppoly_make_parms(model = )` 按模型造饱和 IRP：
#   DINA 只有两档、DINO 两档、GDINA 饱和单调、ACDM 为 1-(1-g)*q^(m/Kj)，
#   三者共用同一对 (g, s1)（由 quality 决定），保证"HD"在各模型下同义。

suppressPackageStartupMessages({
  if (requireNamespace("pkgload", quietly = TRUE)) pkgload::load_all(".", quiet = TRUE)
  else library(polycdcat)
})

CFG <- list(
  K = 5L, J = 300L, N = 300L,
  n_categories = c("2" = 100L, "3" = 100L, "4" = 100L),
  p_attr = 0.3,
  models = c("DINA", "GDINA", "ACDM"),
  N0 = c(100L, 300L, 500L),
  L  = c(10L, 20L),
  seed_qc = 3601L, seed_par = 3602L, seed_cal = 3603L,
  seed_cat = 3604L, seed_run = 3605L,
  np_methods = c("MD_NDI", "GMD_NDI"),
  pp_methods = c("PWKL", "GDI", "MPWKL")
)

make_quota <- function(L) {
  base <- L %/% 3L; rem <- L %% 3L
  q <- c("2" = base, "3" = base, "4" = base)
  if (rem >= 1L) q["2"] <- q["2"] + 1L
  if (rem >= 2L) q["3"] <- q["3"] + 1L
  q
}


cat("\n", strrep("=", 74), "\n", sep = "")
cat(" 论文 2：题目随机指派 DINA / GDINA / ACDM\n")
cat(strrep("=", 74), "\n", sep = "")

## ---- 1. 题库、模型指派、参数 ----------------------------------------------
Qc <- npoly_gen_Qc(J = CFG$J, K = CFG$K, p_attr = CFG$p_attr,
                   seed = CFG$seed_qc, n_categories = CFG$n_categories)
set.seed(CFG$seed_par)
item_model <- sample(CFG$models, CFG$J, replace = TRUE)
parms <- ppoly_make_parms(Qc, model = item_model, quality = "HD",
                        seed = CFG$seed_par)

b_np0 <- npoly_bank(Qc)
cat_items <- b_np0$max_score + 1L
cat("\n题库：", b_np0$J, " 题，", nrow(Qc), " 步\n", sep = "")
cat("模型指派：", paste(names(table(item_model)), table(item_model),
                       sep = " = ", collapse = "，"), "\n")
cat(sprintf("每步属性数均值 %.2f，多属性步 %.0f%%，eta_c==eta_d 的步 %.1f%%\n",
            mean(vapply(seq_len(nrow(Qc)), function(i) sum(Qc[i, -(1:2)]), integer(1))),
            100 * mean(vapply(seq_len(nrow(Qc)), function(i) sum(Qc[i, -(1:2)]), integer(1)) >= 2),
            100 * mean(abs(b_np0$stack_c - b_np0$stack_d) < 1e-12)))

## 诊断：DINA 题的每步只应有两个不同值
n_dist <- vapply(parms, function(v) length(unique(round(v, 10))), integer(1))
by_model <- tapply(n_dist, item_model[Qc[, 1L]], function(x) paste(range(x), collapse = "-"))
cat("每步 IRP 的不同取值个数（按题目模型）：\n")
for (nm in names(by_model)) cat(sprintf("  %-6s: %s\n", nm, by_model[[nm]]))

## ---- 2. 数据与首题 ---------------------------------------------------------
d_np <- ppoly_gen_data(Qc, N = CFG$N, model = item_model, catprob.parm = parms,
                       seed = CFG$seed_cat)
set.seed(CFG$seed_run + 1L)
first_item <- integer(CFG$N)
for (i in seq_len(CFG$N)) {
  cls <- c("2", "3", "4")[(i - 1L) %% 3L + 1L]
  pool <- which(as.character(cat_items) == cls)
  first_item[i] <- pool[sample.int(length(pool), 1L)]
}

## ---- 3. 标定 ---------------------------------------------------------------
np_banks <- list(); pp_banks <- list()
cat("\n【标定】\n")
for (n0 in CFG$N0) {
  d0 <- ppoly_gen_data(Qc, N = n0, model = item_model, catprob.parm = parms,
                       seed = CFG$seed_cal)
  t0 <- Sys.time()
  cal <- suppressWarnings(npoly_calibrate(d0$dat, Qc, max_iter = 20L))
  t_np <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  np_banks[[as.character(n0)]] <- npoly_bank(Qc, eta_w = cal$eta_w)
  t0 <- Sys.time()
  fit <- suppressWarnings(ppoly_fit(d0$dat, Qc, model = "GDINA"))
  t_pp <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  pp_banks[[as.character(n0)]] <- fit
  cat(sprintf("  N0=%3d  非参数 %5.1f 秒（in_between=%.3f）  参数 %5.1f 秒\n",
              n0, t_np, cal$calibration$in_between, t_pp))
}

## ---- 4. 施测 ---------------------------------------------------------------
res <- list(); k <- 0L
cat("\n【施测】\n")
for (n0 in CFG$N0) {
  for (L in CFG$L) {
    q <- make_quota(L)
    for (m in CFG$np_methods) {
      t0 <- Sys.time()
      o <- npoly_run(np_banks[[as.character(n0)]], d_np$dat, m, npoly_stop_fixed(L),
                     quota = q, truth = d_np$attribute,
                     first_item = first_item, seed = CFG$seed_run)
      idx <- npoly_indices(o); k <- k + 1L
      sa <- npoly_score_accuracy(o)
      res[[k]] <- data.frame(N0 = n0, L = L, family = "非参数", method = m,
                             PMR = unname(idx[["PMR"]]), AMR = unname(idx[["AMR"]]),
                             score_cor = unname(sa[["cor"]]),
                             score_mae = unname(sa[["mae"]]),
                             exposure_max = unname(idx[["exposure_max"]]),
                             TOR = unname(idx[["TOR"]]),
                             sec = as.numeric(difftime(Sys.time(), t0, units = "secs")))
      cat(sprintf("  N0=%3d L=%2d %-6s %-8s PMR=%.4f AMR=%.4f %5.1f 秒\n",
                  n0, L, "非参数", m, res[[k]]$PMR, res[[k]]$AMR, res[[k]]$sec))
    }
    for (m in CFG$pp_methods) {
      t0 <- Sys.time()
      o <- ppoly_run(pp_banks[[as.character(n0)]], d_np$dat, m, ppoly_stop_fixed(L),
                     quota = q, truth = d_np$attribute,
                     first_item = first_item, seed = CFG$seed_run)
      idx <- ppoly_indices(o); k <- k + 1L
      sa <- ppoly_score_accuracy(o)
      res[[k]] <- data.frame(N0 = n0, L = L, family = "参数", method = m,
                             PMR = unname(idx[["PMR"]]), AMR = unname(idx[["AMR"]]),
                             score_cor = unname(sa[["cor"]]),
                             score_mae = unname(sa[["mae"]]),
                             exposure_max = unname(idx[["exposure_max"]]),
                             TOR = unname(idx[["TOR"]]),
                             sec = as.numeric(difftime(Sys.time(), t0, units = "secs")))
      cat(sprintf("  N0=%3d L=%2d %-6s %-8s PMR=%.4f AMR=%.4f %5.1f 秒\n",
                  n0, L, "参数", m, res[[k]]$PMR, res[[k]]$AMR, res[[k]]$sec))
    }
  }
}
res <- do.call(rbind, res)

## ---- 5. 输出 ---------------------------------------------------------------
cat("\n", strrep("-", 74), "\n", sep = "")
cat("【PMR】\n")
w <- reshape(res[, c("N0", "L", "method", "PMR")],
             idvar = c("N0", "L"), timevar = "method", direction = "wide")
names(w) <- sub("PMR\\.", "", names(w)); print(w, row.names = FALSE)

cat("\n【AMR】\n")
w2 <- reshape(res[, c("N0", "L", "method", "AMR")],
              idvar = c("N0", "L"), timevar = "method", direction = "wide")
names(w2) <- sub("AMR\\.", "", names(w2)); print(w2, row.names = FALSE)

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
utils::write.csv(res, "output/paper2-mixed-models.csv", row.names = FALSE)
utils::write.csv(data.frame(item = seq_len(CFG$J), model = item_model),
                 "output/paper2-mixed-models-item-model.csv", row.names = FALSE)
cat("\n已保存 output/paper2-mixed-models.csv\n")
