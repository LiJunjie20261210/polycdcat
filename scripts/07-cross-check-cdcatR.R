# =============================================================================
# 07-cross-check-cdcatR.R
# -----------------------------------------------------------------------------
# 目的：验证**本包的选题方法实现是否正确**。
#
# 做法：同一套题库、同一批作答数据，分别
#   (1) 用本包 polycdcat::p01_run / n01_run 跑
#   (2) 用 cdcatR::cdcat 跑
# 比较两者的模式判准率（PCCR）与属性判准率（AMR）。若接近，说明选题逻辑一致。
#
# 公平性约定：
#   * 参数法与 GNPS 都用**同一个** GDINA 拟合对象（同一套 catprob / eta_w）；
#   * 两者的第一题都是随机抽的，随机数流不同，所以逐题序列不可能完全一致——
#     这里比的是**统计结果**，不是逐题一致；
#   * 固定长度相同、被试相同、数据相同。
# =============================================================================

if (!requireNamespace("cdcat", quietly = TRUE)) stop("需要 cdcat。")
if (!requireNamespace("cdcatR", quietly = TRUE)) {
  stop("需要 cdcatR：install.packages('cdcatR')")
}
suppressPackageStartupMessages(library(polycdcat))

## ---- 1. 设定 ---------------------------------------------------------------
CFG <- list(
  K     = 4L,
  J     = 60L,
  N     = 200L,        # 施测被试
  N_cal = 500L,        # 标定样本（拟合 GDINA）
  L     = 10L,         # 定长
  model = "GDINA",
  seed_Q   = 12L,
  seed_par = 13L,
  seed_cal = 14L,
  seed_amp = 15L,
  seed_run = 16L
)

## 本包方法名 -> cdcatR 的 itemSelect 名（同名；这里只是显式列出，便于核对）
PARAM_METHODS <- c("MPWKL", "GDI", "KL")
NP_METHODS    <- c("NPS", "GNPS")

## ---- 2. 生成题库与数据 -----------------------------------------------------
set.seed(CFG$seed_Q)
Q <- matrix(stats::rbinom(200L * CFG$K, 1L, 0.5), 200L, CFG$K)
Q <- Q[rowSums(Q) != 0, , drop = FALSE][seq_len(CFG$J), , drop = FALSE]
storage.mode(Q) <- "integer"
colnames(Q) <- paste0("A", seq_len(CFG$K))

set.seed(CFG$seed_par)
gs <- cbind(g = stats::runif(CFG$J, 0.10, 0.20),
            s = stats::runif(CFG$J, 0.10, 0.20))

cal <- n01_gen_data(Q, N = CFG$N_cal, model = CFG$model, gs.parm = gs,
                    seed = CFG$seed_cal)
d   <- n01_gen_data(Q, N = CFG$N, model = CFG$model, gs.parm = gs,
                    seed = CFG$seed_amp)

cat("\n", strrep("=", 74), "\n", sep = "")
cat(" 本包 vs cdcatR 对拍\n", sep = "")
cat(" K = ", CFG$K, "，J = ", CFG$J, "，定长 ", CFG$L,
    "，被试 ", CFG$N, "，标定 ", CFG$N_cal, "\n", sep = "")
cat(strrep("=", 74), "\n", sep = "")

## ---- 3. 共用的拟合对象 -----------------------------------------------------
cat("\n拟合 GDINA（两个包共用）... ")
fit <- GDINA::GDINA(dat = cal$dat, Q = Q, model = CFG$model, verbose = 0)
cat("完成\n")
catprod <- stats::coef(fit, what = "catprob")
np_fit  <- cdmTools::GNPC(dat = cal$dat, Q = Q, verbose = 0)
cat("GNPC 完成\n")

bank_par <- p01_gen_bank(Q, model = CFG$model, catprob.parm = catprod)
bank_npc <- n01_bank(Q)
bank_gnpc <- n01_bank(Q, eta_w = np_fit$eta.w)

## ---- 4. 从 cdcatR 结果里取出最终估计 --------------------------------------
## cdcatR 的估计列名随方法而变：非参数法存在 `alpha`，参数法存在 `MAP`。
cdcatR_est <- function(r, N, K) {
  out <- matrix(NA_integer_, N, K)
  for (i in seq_len(N)) {
    ec <- r$est[[i]]$est.cat
    a <- NULL
    for (nm in c("alpha", "MAP")) {
      if (!is.null(ec[[nm]]) && any(!is.na(ec[[nm]]))) { a <- ec[[nm]]; break }
    }
    if (is.null(a)) next
    a <- a[!is.na(a)]
    if (!length(a)) next
    v <- as.integer(strsplit(as.character(utils::tail(a, 1L)), "")[[1]])
    if (length(v) == K) out[i, ] <- v
  }
  out
}

cmp_row <- function(method, ours, ref, truth) {
  ok_o <- rowSums(!is.na(ours)) == ncol(ours)
  ok_r <- rowSums(!is.na(ref)) == ncol(ref)
  pp_o <- mean(rowSums(ours[ok_o, , drop = FALSE] == truth[ok_o, , drop = FALSE]) ==
                 ncol(ours))
  pp_r <- mean(rowSums(ref[ok_r, , drop = FALSE] == truth[ok_r, , drop = FALSE]) ==
                 ncol(ref))
  a_o  <- mean(ours[ok_o, , drop = FALSE] == truth[ok_o, , drop = FALSE])
  a_r  <- mean(ref[ok_r, , drop = FALSE] == truth[ok_r, , drop = FALSE])
  data.frame(method = method,
             n_ours = sum(ok_o), n_ref = sum(ok_r),
             PCCR_ours = pp_o, PCCR_cdcatR = pp_r, d_PCCR = pp_o - pp_r,
             AMR_ours = a_o,  AMR_cdcatR = a_r,  d_AMR = a_o - a_r,
             stringsAsFactors = FALSE)
}

## ---- 5. 参数法对拍 ---------------------------------------------------------
cat("\n【参数法】\n")
res <- list()
for (m in PARAM_METHODS) {
  cat("  ", sprintf("%-7s", m), " 本包 ... ", sep = "")
  o <- p01_run(bank_par, d$dat, selection = m, estimator = "MAP",
               termination = p01_stop_fixed(CFG$L), start = "random",
               truth = d$attribute, seed = CFG$seed_run)
  cat("cdcatR ... ")
  ref <- tryCatch(
    cdcatR::cdcat(fit = fit, dat = d$dat, itemSelect = m, FIXED.LENGTH = TRUE,
                  MAXJ = CFG$L, n.cores = 1, seed = CFG$seed_run),
    error = function(e) e)
  if (inherits(ref, "error")) { cat("跳过（", conditionMessage(ref), "）\n", sep = ""); next }
  r_est <- cdcatR_est(ref, CFG$N, CFG$K)
  row <- cmp_row(m, o$est, r_est, d$attribute)
  res[[length(res) + 1L]] <- row
  cat("完成\n")
}

## ---- 6. 非参数法对拍 -------------------------------------------------------
cat("\n【非参数法】\n")
for (m in NP_METHODS) {
  cat("  ", sprintf("%-7s", m), " 本包 ... ", sep = "")
  if (m == "NPS") {
    o <- n01_run(bank_npc, d$dat, selection = m, estimator = "npc",
                 termination = n01_stop_fixed(CFG$L), start = "R",
                 truth = d$attribute, seed = CFG$seed_run)
    ref <- tryCatch(
      cdcatR::cdcat(dat = d$dat, itemSelect = "NPS", FIXED.LENGTH = TRUE,
                    MAXJ = CFG$L, n.cores = 1, seed = CFG$seed_run,
                    NP.args = list(Q = Q, gate = "AND", pseudo.prob = TRUE,
                                   w.type = 2)),
      error = function(e) e)
  } else {
    o <- n01_run(bank_gnpc, d$dat, selection = m, estimator = "gnpc",
                 termination = n01_stop_fixed(CFG$L), start = "R",
                 truth = d$attribute, seed = CFG$seed_run)
    ref <- tryCatch(
      cdcatR::cdcat(fit = np_fit, dat = d$dat, itemSelect = "GNPS",
                    FIXED.LENGTH = TRUE, MAXJ = CFG$L, n.cores = 1,
                    seed = CFG$seed_run,
                    NP.args = list(Q = Q, gate = "AND", PPP = TRUE, w.type = 2)),
      error = function(e) e)
  }
  if (inherits(ref, "error")) { cat("跳过（", conditionMessage(ref), "）\n", sep = ""); next }
  cat("cdcatR ... ")
  r_est <- cdcatR_est(ref, CFG$N, CFG$K)
  res[[length(res) + 1L]] <- cmp_row(m, o$est, r_est, d$attribute)
  cat("完成\n")

  ## NPS 再跑一次：把估计器换成 "ppp"（= cdcatR 的 NP.args$PPP）
  if (m == "NPS") {
    o2 <- n01_run(bank_npc, d$dat, selection = "NPS", estimator = "ppp",
                  termination = n01_stop_fixed(CFG$L), start = "R",
                  truth = d$attribute, seed = CFG$seed_run)
    res[[length(res) + 1L]] <- cmp_row("NPS(ppp)", o2$est, r_est, d$attribute)
  }
}

## ---- 7. 汇总 ---------------------------------------------------------------
cat("\n", strrep("-", 74), "\n", sep = "")
if (!length(res)) {
  cat("没有任何方法完成对拍。\n")
} else {
  tab <- do.call(rbind, res)
  print(tab[, c("method", "PCCR_ours", "PCCR_cdcatR", "d_PCCR",
                "AMR_ours", "AMR_cdcatR", "d_AMR")],
        row.names = FALSE, digits = 3)
  cat("\n判读：\n")
  cat("  |d_PCCR| < 0.03  → 两个包的选题结果在统计上一致，实现没问题；\n")
  cat("  0.03 ~ 0.08     → 有差异，但可归因于随机起始题与并列处理；\n")
  cat("  > 0.08          → 需要逐题排查（公式、权重、估计器）。\n")

  out_dir <- file.path(getwd(), "results")
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  f <- file.path(out_dir, paste0("cross-check-cdcatR-",
                                 format(Sys.time(), "%Y%m%d-%H%M"), ".csv"))
  utils::write.csv(tab, f, row.names = FALSE, fileEncoding = "UTF-8")
  cat("\n  已保存:", f, "\n", sep = "")
}
