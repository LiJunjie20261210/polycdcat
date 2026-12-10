# =============================================================================
# 14-replicate-paper2-mixed-params.R  ——  论文 2：混合题型，非参数 vs 参数
# -----------------------------------------------------------------------------
# 设计（用户指定）：
#   * J = 300：2 类题 100、3 类题 100、4 类题 100
#   * 等配额选题（三类各占 1/3）：L=10 → 4/3/3；L=20 → 7/7/6
#   * K = 5，p_attr = 0.3
#   * 数据：seq-GDINA，HD
#   * 标定样本 N0 ∈ {100, 300, 500}（与施测独立），N = 300，L ∈ {10, 20}
#   * 方法：
#       非参数（npoly）：MD_NDI、GMD_NDI
#       参数  （ppoly）：PWKL、GDI、MPWKL
#     两族**共用同一份标定数据**、同一批施测数据、同一批首题。
# =============================================================================

suppressPackageStartupMessages({
  if (requireNamespace("pkgload", quietly = TRUE)) pkgload::load_all(".", quiet = TRUE)
  else library(polycdcat)
})

CFG <- list(
  K = 5L, J = 300L, N = 300L,
  n_categories = c("2" = 100L, "3" = 100L, "4" = 100L),
  p_attr = 0.3,
  N0 = c(100L, 300L, 500L),
  L  = c(10L, 20L),
  seed_qc = 3501L, seed_par = 3502L, seed_cal = 3503L,
  seed_cat = 3504L, seed_run = 3505L,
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
cat(" 论文 2：2/3/4 类各 100 题，K = ", CFG$K, "，p_attr = ", CFG$p_attr,
    "，非参数 vs 参数\n", sep = "")
cat(strrep("=", 74), "\n", sep = "")

## ---- 1. 题库 ---------------------------------------------------------------
Qc <- npoly_gen_Qc(J = CFG$J, K = CFG$K, p_attr = CFG$p_attr,
                   seed = CFG$seed_qc, n_categories = CFG$n_categories)
parms <- ppoly_make_parms(Qc, quality = "HD", seed = CFG$seed_par)
b_np0 <- npoly_bank(Qc)
cat_items <- b_np0$max_score + 1L

n_attr_step <- vapply(seq_len(nrow(Qc)), function(i) sum(Qc[i, -(1:2)]), integer(1))
cat(sprintf("\n题库：%d 题（%s），%d 步，平均每步 %.2f 个属性，多属性步 %.0f%%\n",
            b_np0$J,
            paste(names(table(cat_items)), "类 =", table(cat_items), collapse = "，"),
            nrow(Qc), mean(n_attr_step), 100 * mean(n_attr_step >= 2)))
cat(sprintf("eta_c == eta_d 的步占 %.1f%%\n",
            100 * mean(abs(b_np0$stack_c - b_np0$stack_d) < 1e-12)))

d_np <- ppoly_gen_data(Qc, N = CFG$N, model = "GDINA", catprob.parm = parms,
                       seed = CFG$seed_cat)

set.seed(CFG$seed_run + 1L)
first_item <- integer(CFG$N)
for (i in seq_len(CFG$N)) {
  cls <- c("2", "3", "4")[(i - 1L) %% 3L + 1L]
  pool <- which(as.character(cat_items) == cls)
  first_item[i] <- pool[sample.int(length(pool), 1L)]
}

## ---- 2. 标定：同一份数据，两族各自用 ---------------------------------------
np_banks <- list(); pp_banks <- list()
cat("\n【标定】\n")
for (n0 in CFG$N0) {
  d0 <- ppoly_gen_data(Qc, N = n0, model = "GDINA", catprob.parm = parms,
                       seed = CFG$seed_cal)
  ## 非参数：估 η^(w)
  t0 <- Sys.time()
  cal <- suppressWarnings(npoly_calibrate(d0$dat, Qc, max_iter = 20L))
  t_np <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  np_banks[[as.character(n0)]] <- npoly_bank(Qc, eta_w = cal$eta_w)
  ## 参数：拟合 GDINA 顺序模型
  t0 <- Sys.time()
  fit <- suppressWarnings(ppoly_fit(d0$dat, Qc, model = "GDINA"))
  t_pp <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  pp_banks[[as.character(n0)]] <- fit
  cat(sprintf("  N0=%3d  非参数 %5.1f 秒（in_between=%.3f）  参数 %5.1f 秒\n",
              n0, t_np, cal$calibration$in_between, t_pp))
}

## ---- 3. 施测 ---------------------------------------------------------------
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
      idx <- npoly_indices(o)
      sa <- npoly_score_accuracy(o)
      k <- k + 1L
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
      idx <- ppoly_indices(o)
      sa <- ppoly_score_accuracy(o)
      k <- k + 1L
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

## ---- 4. 输出 ---------------------------------------------------------------
cat("\n", strrep("-", 74), "\n", sep = "")
cat("【PMR】\n")
w <- reshape(res[, c("N0", "L", "method", "PMR")],
             idvar = c("N0", "L"), timevar = "method", direction = "wide")
names(w) <- sub("PMR\\.", "", names(w))
print(w, row.names = FALSE)

cat("\n【AMR】\n")
w2 <- reshape(res[, c("N0", "L", "method", "AMR")],
              idvar = c("N0", "L"), timevar = "method", direction = "wide")
names(w2) <- sub("AMR\\.", "", names(w2))
print(w2, row.names = FALSE)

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
utils::write.csv(res, "output/paper2-mixed-params.csv", row.names = FALSE)
cat("\n已保存 output/paper2-mixed-params.csv\n")
