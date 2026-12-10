# =============================================================================
# 13-replicate-paper2-quota.R  ——  论文 2：2/3/4 类题各 100 道 + 等配额选题
# -----------------------------------------------------------------------------
# 设计（用户指定）：
#   * J = 300，其中 2 类题 100、3 类题 100、4 类题 100
#   * 选题时**三类题各占 1/3**（quota 等分）
#   * 其余条件与 Study 1 相同：K = 10、p_attr = 0.5、seq-GDINA、HD、
#     N0 ∈ {100, 300, 500}、N = 300、L ∈ {10, 20}、MD_NDI vs GMD_NDI
#
# 定长不能被 3 整除时的分配（余数给信息最多的 2 类题）：
#   L = 10 → 4 / 3 / 3
#   L = 20 → 7 / 7 / 6
#
# 同时跑一个**不做配额**的对照臂（同一题库、同一批被试、同一批首题），
# 用来回答"等配额到底有没有代价"。
#
# 用法：
#   Rscript scripts/13-replicate-paper2-quota.R
# =============================================================================

suppressPackageStartupMessages({
  if (requireNamespace("pkgload", quietly = TRUE)) pkgload::load_all(".", quiet = TRUE)
  else library(polycdcat)
})

CFG <- list(
  K = 10L, J = 300L, N = 300L,
  n_categories = c("2" = 100L, "3" = 100L, "4" = 100L),
  p_attr = 0.5,
  N0 = c(100L, 300L, 500L),
  L  = c(10L, 20L),
  seed_qc = 3401L, seed_par = 3402L, seed_cal = 3403L,
  seed_cat = 3404L, seed_run = 3405L,
  methods = c("MD_NDI", "GMD_NDI")
)

## 等配额的整数分配：余数给 2 类题
make_quota <- function(L) {
  base <- L %/% 3L
  rem  <- L %% 3L
  q <- c("2" = base, "3" = base, "4" = base)
  if (rem >= 1L) q["2"] <- q["2"] + 1L
  if (rem >= 2L) q["3"] <- q["3"] + 1L
  q
}

cat("\n", strrep("=", 74), "\n", sep = "")
cat(" 论文 2：2/3/4 类题各 100 道，等配额选题\n")
cat(strrep("=", 74), "\n", sep = "")

## ---- 1. 题库与参数 ---------------------------------------------------------
Qc <- npoly_gen_Qc(J = CFG$J, K = CFG$K, p_attr = CFG$p_attr,
                   seed = CFG$seed_qc, n_categories = CFG$n_categories)
parms <- ppoly_make_parms(Qc, quality = "HD", seed = CFG$seed_par)
bank0 <- npoly_bank(Qc)

cat_items <- table(bank0$max_score + 1L)
cat(sprintf("\n题库：%d 题（%s），%d 步，平均每步 %.2f 个属性\n",
            bank0$J,
            paste(names(cat_items), "类 =", cat_items, collapse = "，"),
            nrow(Qc),
            mean(vapply(seq_len(nrow(Qc)), function(i) sum(Qc[i, -(1:2)]), integer(1)))))
cat(sprintf("eta_c == eta_d 的步占 %.1f%%\n",
            100 * mean(abs(bank0$stack_c - bank0$stack_d) < 1e-12)))

for (L in CFG$L) {
  q <- make_quota(L)
  cat(sprintf("  L=%2d 的配额：%s（和 = %d）\n", L,
              paste(names(q), q, sep = "类=", collapse = "，"), sum(q)))
}

## ---- 2. 标定 ---------------------------------------------------------------
cals <- list()
cat("\n【标定】\n")
for (n0 in CFG$N0) {
  d0 <- npoly_gen_data(Qc, N = n0, model = "GDINA", catprob.parm = parms,
                       seed = CFG$seed_cal)
  t0 <- Sys.time()
  cal <- suppressWarnings(npoly_calibrate(d0$dat, Qc, max_iter = 20L))
  cat(sprintf("  N0=%3d  %5.1f 秒  iters=%d  in_between=%.3f  at_one=%.2f\n",
              n0, as.numeric(difftime(Sys.time(), t0, units = "secs")),
              cal$calibration$iterations, cal$calibration$in_between,
              cal$calibration$at_one))
  cals[[as.character(n0)]] <- cal
}

## ---- 3. 施测样本与固定首题 -------------------------------------------------
d_cat <- npoly_gen_data(Qc, N = CFG$N, model = "GDINA", catprob.parm = parms,
                        seed = CFG$seed_cat)
cat_of_item <- bank0$max_score + 1L
set.seed(CFG$seed_run + 1L)
## 首题只能取配额覆盖的类别，且要"轮转"三类，避免首题本身破坏配额
first_item <- integer(CFG$N)
for (i in seq_len(CFG$N)) {
  cls <- names(CFG$n_categories)[(i - 1L) %% 3L + 1L]
  pool <- which(as.character(cat_of_item) == cls)
  first_item[i] <- pool[sample.int(length(pool), 1L)]
}

## ---- 4. 主循环：配额臂 + 无配额对照臂 --------------------------------------
res <- list(); k <- 0L
cat("\n【施测】\n")
for (n0 in CFG$N0) {
  bank <- npoly_bank(Qc, eta_w = cals[[as.character(n0)]]$eta_w)
  for (L in CFG$L) {
    q <- make_quota(L)
    for (arm in c("quota", "free")) {
      for (m in CFG$methods) {
        t0 <- Sys.time()
        o <- npoly_run(bank, d_cat$dat, m, npoly_stop_fixed(L),
                       quota = if (arm == "quota") q else NULL,
                       truth = d_cat$attribute, first_item = first_item,
                       seed = CFG$seed_run)
        idx <- npoly_indices(o)
      sa <- npoly_score_accuracy(o)
        k <- k + 1L
        res[[k]] <- data.frame(
          N0 = n0, L = L, arm = arm, method = m,
          PMR = unname(idx[["PMR"]]), AMR = unname(idx[["AMR"]]),
                             score_cor = unname(sa[["cor"]]),
                             score_mae = unname(sa[["mae"]]),
          exposure_max = unname(idx[["exposure_max"]]),
          TOR = unname(idx[["TOR"]]),
          sec = as.numeric(difftime(Sys.time(), t0, units = "secs")),
          stringsAsFactors = FALSE)
        cat(sprintf("  N0=%3d L=%2d %-5s %-8s PMR=%.4f AMR=%.4f 曝光=%.3f %5.1f 秒\n",
                    n0, L, arm, m, res[[k]]$PMR, res[[k]]$AMR,
                    res[[k]]$exposure_max, res[[k]]$sec))
      }
    }
  }
}
res <- do.call(rbind, res)

## ---- 5. 输出 ---------------------------------------------------------------
cat("\n", strrep("-", 74), "\n", sep = "")
cat("【PMR】\n")
w <- reshape(res[, c("N0", "L", "arm", "method", "PMR")],
             idvar = c("N0", "L", "arm"), timevar = "method", direction = "wide")
names(w) <- sub("PMR\\.", "", names(w))
print(w, row.names = FALSE)

cat("\n【配额 vs 无配额（PMR 差：quota − free）】\n")
q <- res[res$arm == "quota", ]; f <- res[res$arm == "free", ]
key <- function(d) paste(d$N0, d$L, d$method)
mq <- q; mf <- f[match(key(q), key(f)), ]
cmp <- data.frame(N0 = mq$N0, L = mq$L, method = mq$method,
                  quota = mq$PMR, free = mf$PMR,
                  diff = mq$PMR - mf$PMR,
                  quota_TOR = mq$TOR, free_TOR = mf$TOR)
print(cmp, row.names = FALSE)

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
utils::write.csv(res, "output/paper2-quota.csv", row.names = FALSE)
cat("\n已保存 output/paper2-quota.csv\n")
