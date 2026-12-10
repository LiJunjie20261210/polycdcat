# =============================================================================
# 17-calibration-sample-factor.R  ——  标定样本量因子：非参数的最低可行 N0
# -----------------------------------------------------------------------------
# 问题：非参数方法（只要 Qc）到底需要多少标定样本？
#   * MD_NDI 不需要标定样本（只用 Qc 推出的 eta_c / eta_d）
#   * GMD_NDI 需要 N0 来估 eta_w
#   * 参数法需要 N0 来拟合题目参数
#
# 设计：与 scripts/14 完全相同的题库与流程，只改 N0。
#   J = 300（2/3/4 类各 100）、K = 5、p_attr = 0.3、seq-GDINA、HD
#   等配额（L=10 → 4/3/3；L=20 → 7/7/6）
#   N = 300，L ∈ {10, 20}
#   N0 ∈ {30, 50, 100, 300}
#   方法：MD_NDI / GMD_NDI / PWKL / GDI / MPWKL
# =============================================================================

suppressPackageStartupMessages({
  if (requireNamespace("pkgload", quietly = TRUE)) pkgload::load_all(".", quiet = TRUE)
  else library(polycdcat)
})

CFG <- list(
  K = 5L, J = 300L, N = 300L,
  n_categories = c("2" = 100L, "3" = 100L, "4" = 100L),
  p_attr = 0.3,
  N0 = c(30L, 50L, 100L, 300L),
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
cat(" 标定样本量因子：N0 ∈ {", paste(CFG$N0, collapse = ", "), "}\n", sep = "")
cat(strrep("=", 74), "\n", sep = "")

## ---- 1. 题库（与 scripts/14 相同）------------------------------------------
Qc <- npoly_gen_Qc(J = CFG$J, K = CFG$K, p_attr = CFG$p_attr,
                   seed = CFG$seed_qc, n_categories = CFG$n_categories)
parms <- ppoly_make_parms(Qc, quality = "HD", seed = CFG$seed_par)
b_np0 <- npoly_bank(Qc)
cat_items <- b_np0$max_score + 1L
cat(sprintf("\n题库：%d 题，%d 步，平均每步 %.2f 个属性\n",
            b_np0$J, nrow(Qc),
            mean(vapply(seq_len(nrow(Qc)), function(i) sum(Qc[i, -(1:2)]), integer(1)))))

d_np <- ppoly_gen_data(Qc, N = CFG$N, model = "GDINA", catprob.parm = parms,
                       seed = CFG$seed_cat)
set.seed(CFG$seed_run + 1L)
first_item <- integer(CFG$N)
for (i in seq_len(CFG$N)) {
  cls <- c("2", "3", "4")[(i - 1L) %% 3L + 1L]
  pool <- which(as.character(cat_items) == cls)
  first_item[i] <- pool[sample.int(length(pool), 1L)]
}

## ---- 2. 标定 ---------------------------------------------------------------
np_banks <- list(); pp_banks <- list(); cal_info <- list()
cat("\n【标定】\n")
for (n0 in CFG$N0) {
  d0 <- ppoly_gen_data(Qc, N = n0, model = "GDINA", catprob.parm = parms,
                       seed = CFG$seed_cal)
  ## 非参数
  t0 <- Sys.time()
  cal <- suppressWarnings(npoly_calibrate(d0$dat, Qc, max_iter = 20L))
  t_np <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  np_banks[[as.character(n0)]] <- npoly_bank(Qc, eta_w = cal$eta_w)
  ## 参数
  t0 <- Sys.time()
  fit <- tryCatch(suppressWarnings(ppoly_fit(d0$dat, Qc, model = "GDINA")),
                  error = function(e) e)
  t_pp <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  pp_banks[[as.character(n0)]] <- if (inherits(fit, "error")) NULL else fit
  cal_info[[as.character(n0)]] <- c(
    in_between = cal$calibration$in_between,
    at_one = cal$calibration$at_one,
    mean_w = cal$calibration$mean_w,
    iters = cal$calibration$iterations,
    pp_ok = !inherits(fit, "error"),
    t_np = t_np, t_pp = t_pp)
  cat(sprintf("  N0=%3d  非参数 %4.1f s（in_between=%.3f, mean_w=%.3f, iters=%d）  参数 %4.1f s%s\n",
              n0, t_np, cal$calibration$in_between, cal$calibration$mean_w,
              cal$calibration$iterations, t_pp,
              if (inherits(fit, "error")) "  [拟合失败]" else ""))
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
      idx <- npoly_indices(o); sa <- npoly_score_accuracy(o); k <- k + 1L
      res[[k]] <- data.frame(N0 = n0, L = L, family = "非参数", method = m,
                             PMR = unname(idx[["PMR"]]), AMR = unname(idx[["AMR"]]),
                             score_cor = unname(sa[["cor"]]),
                             score_mae = unname(sa[["mae"]]),
                             exposure_max = unname(idx[["exposure_max"]]),
                             TOR = unname(idx[["TOR"]]),
                             sec = as.numeric(difftime(Sys.time(), t0, units = "secs")))
      cat(sprintf("  N0=%3d L=%2d %-6s %-8s PMR=%.4f AMR=%.4f cor=%.4f\n",
                  n0, L, "非参数", m, res[[k]]$PMR, res[[k]]$AMR, res[[k]]$score_cor))
    }
    for (m in CFG$pp_methods) {
      if (is.null(pp_banks[[as.character(n0)]])) {
        k <- k + 1L
        res[[k]] <- data.frame(N0 = n0, L = L, family = "参数", method = m,
                               PMR = NA_real_, AMR = NA_real_, score_cor = NA_real_,
                               score_mae = NA_real_, exposure_max = NA_real_,
                               TOR = NA_real_, sec = NA_real_)
        cat(sprintf("  N0=%3d L=%2d %-6s %-8s [参数拟合失败，跳过]\n", n0, L, "参数", m))
        next
      }
      t0 <- Sys.time()
      o <- ppoly_run(pp_banks[[as.character(n0)]], d_np$dat, m, ppoly_stop_fixed(L),
                     quota = q, truth = d_np$attribute,
                     first_item = first_item, seed = CFG$seed_run)
      idx <- ppoly_indices(o); sa <- ppoly_score_accuracy(o); k <- k + 1L
      res[[k]] <- data.frame(N0 = n0, L = L, family = "参数", method = m,
                             PMR = unname(idx[["PMR"]]), AMR = unname(idx[["AMR"]]),
                             score_cor = unname(sa[["cor"]]),
                             score_mae = unname(sa[["mae"]]),
                             exposure_max = unname(idx[["exposure_max"]]),
                             TOR = unname(idx[["TOR"]]),
                             sec = as.numeric(difftime(Sys.time(), t0, units = "secs")))
      cat(sprintf("  N0=%3d L=%2d %-6s %-8s PMR=%.4f AMR=%.4f cor=%.4f\n",
                  n0, L, "参数", m, res[[k]]$PMR, res[[k]]$AMR, res[[k]]$score_cor))
    }
  }
}
res <- do.call(rbind, res)

## ---- 4. 输出 ---------------------------------------------------------------
cat("\n", strrep("-", 74), "\n", sep = "")
for (v in c("PMR", "score_cor")) {
  cat("\n【", v, "】\n", sep = "")
  w <- reshape(res[, c("N0", "L", "method", v)], idvar = c("N0", "L"),
               timevar = "method", direction = "wide")
  names(w) <- sub(paste0(v, "\\."), "", names(w))
  print(w, row.names = FALSE, digits = 4)
}

cat("\n【GMD − MD】\n")
g <- reshape(res[, c("N0", "L", "method", "PMR")], idvar = c("N0", "L"),
             timevar = "method", direction = "wide")
g$diff <- g$PMR.GMD_NDI - g$PMR.MD_NDI
print(g[, c("N0", "L", "PMR.MD_NDI", "PMR.GMD_NDI", "diff")], row.names = FALSE, digits = 4)

cat("\n【标定诊断】\n")
ci <- do.call(rbind, lapply(names(cal_info), function(nm)
  data.frame(N0 = as.integer(nm), t(cal_info[[nm]]))))
print(ci[, c("N0", "in_between", "mean_w", "iters", "pp_ok", "t_np", "t_pp")],
      row.names = FALSE, digits = 3)

dir.create("output", showWarnings = FALSE)
utils::write.csv(res, "output/paper2-n0-factor.csv", row.names = FALSE)
cat("\n已保存 output/paper2-n0-factor.csv\n")
