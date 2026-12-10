# =============================================================================
# perf-ppoly.R  —  ppoly 的性能实测
#                 timing of the ppoly pipeline
# -----------------------------------------------------------------------------
# 分三个场景，逐个记录「生成数据 / 拟合 / CAT」的耗时，并给出外推。
#
#   A  小规模   J=30,  K=3, N=300, L=10, 五种方法
#   B  复现规模 J=150, K=5, N=400, L=20, 五种方法
#   C  满规模   J=150, K=5, N=3200, L=20, 只跑 MPWKL（最慢）
#
# 用法：
#   Rscript scripts/perf-ppoly.R          # 只跑 A、B
#   RUN_C=1 Rscript scripts/perf-ppoly.R  # 再加上 C
# =============================================================================

suppressPackageStartupMessages({
  if (requireNamespace("pkgload", quietly = TRUE)) pkgload::load_all(".", quiet = TRUE)
  else library(polycdcat)
})

RUN_C <- identical(Sys.getenv("RUN_C"), "1")
timed <- function(expr) {
  t0 <- Sys.time()
  val <- force(expr)
  list(value = val, sec = as.numeric(difftime(Sys.time(), t0, units = "secs")))
}

scenario <- function(label, J, K, N, L, methods, seed = 1) {
  cat("\n", strrep("=", 66), "\n", sep = "")
  cat(" ", label, "：J=", J, " K=", K, " N=", N, " L=", L, "\n", sep = "")
  cat(strrep("=", 66), "\n", sep = "")

  t_gen <- timed({
    Qc <- ppoly_gen_Qc(J = J, K = K, seed = seed)
    invisible(utils::capture.output(d <- ppoly_gen_data(Qc, N = N, catprob.parm = ppoly_make_parms(Qc, seed = seed + 1), seed = seed + 1)))
    list(Qc = Qc, dat = d$dat, att = d$attribute)
  })
  g <- t_gen$value
  cat(sprintf("  生成数据（%d 步）: %6.1f 秒\n", nrow(g$Qc), t_gen$sec))

  t_fit <- timed({
    invisible(utils::capture.output(
      bank <- ppoly_fit(g$dat, g$Qc, model = "GDINA")))
    bank
  })
  bank <- t_fit$value
  cat(sprintf("  拟合 GDINA      : %6.1f 秒\n", t_fit$sec))

  rows <- list()
  for (m in methods) {
    t_cat <- timed(
      ppoly_run(bank, g$dat, selection = m,
                termination = ppoly_stop_fixed(L),
                truth = g$att, seed = seed + 2))
    out <- t_cat$value
    idx <- ppoly_indices(out)
    rows[[length(rows) + 1L]] <- data.frame(
      method = m, cat_sec = t_cat$sec,
      per_person = t_cat$sec / N,
      pccr = idx[["PMR"]], stringsAsFactors = FALSE)
    cat(sprintf("  CAT %-6s       : %6.1f 秒  （%.1f 毫秒/人，PMR=%.3f）\n",
                m, t_cat$sec, 1000 * t_cat$sec / N, idx[["PMR"]]))
  }
  list(bank = bank, rows = do.call(rbind, rows),
       gen = t_gen$sec, fit = t_fit$sec, N = N)
}

## ---------------------------------------------------------------------------
## A 小规模
## ---------------------------------------------------------------------------
A <- scenario("A 小规模", J = 30L, K = 3L, N = 300L, L = 10L,
              methods = ppoly_methods()$method, seed = 11)

## ---------------------------------------------------------------------------
## B 复现规模
## ---------------------------------------------------------------------------
B <- scenario("B 复现规模", J = 150L, K = 5L, N = 400L, L = 20L,
              methods = ppoly_methods()$method, seed = 21)

## ---------------------------------------------------------------------------
## 外推：把 B 的每人耗时放大到 3200 人
## ---------------------------------------------------------------------------
cat("\n", strrep("-", 66), "\n", sep = "")
cat("外推（按 B 的每人耗时放大到 3200 人）\n")
ext <- B$rows
ext$cat_3200 <- ext$per_person * 3200
ext$total_3200 <- ext$cat_3200 + B$fit
print(ext[, c("method", "per_person", "cat_3200", "total_3200")],
      row.names = FALSE, digits = 3)
cat("\n注：拟合只需一次，CAT 的 3200 人耗时已包含在内。\n")

## ---------------------------------------------------------------------------
## C 满规模（可选）
## ---------------------------------------------------------------------------
if (RUN_C) {
  cat("\n", strrep("=", 66), "\n", sep = "")
  cat(" C 满规模：J=150 K=5 N=3200 L=20，只跑 MPWKL\n")
  cat(strrep("=", 66), "\n", sep = "")
  C <- scenario("C 满规模", J = 150L, K = 5L, N = 3200L, L = 20L,
                methods = "MPWKL", seed = 31)
  cat("\n实测总耗时（含拟合）: ",
      round(C$gen + C$fit + C$rows$cat_sec, 1), " 秒\n", sep = "")
} else {
  cat("\n（未跑 C；要跑请设 RUN_C=1）\n")
}
