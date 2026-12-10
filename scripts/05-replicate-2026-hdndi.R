# =============================================================================
# 05-replicate-2026-hdndi.R
# -----------------------------------------------------------------------------
# 复现 Li, Zheng, Kang & Zhang (2026, CEJEME)：
#   Two New Non-parametric Item Selection Methods for CD-CAT（HD-NDI / GHD-NDI）
#
# 【严格按作者的主程序】题库与数据都用 cdcatR 生成：
#   Q      <- 1000 x K 的 Bernoulli(.5) 行，去掉全 0，取前 J 行（随机 Q）
#   bank   <- cdcatR::gen.itembank(Q, mean.IQ = .8, range.IQ = .1, model = "GDINA")
#   simdata<- cdcatR::gen.data(N, item.bank = bank, R = 2)
#   dat.cal<- simdata$simdat[,,1]；dat.val <- simdata$simdat[,,2]
#   att.val<- simdata$simalpha[,,2]
#
#   标定：param_fit <- GDINA(dat.cal[1:n0, ], Q, model = "GDINA")
#         gnpc_fit  <- cdmTools::GNPC(dat.cal[1:n0, ], Q)
#   选题：本包 p01 / n01 的实现；论文的 NPS/GNPS 来自 cdcatR
#
# 【重复次数】reps = 10：每个重复换一套题库 + 一套数据，最后对重复取均值与标准误。
# 每完成一个重复就增量写盘，中途中断也不丢结果。
#
# 论文参考值（HD-HV / uniform / 定长 25）：
#   N0=100 : MPWKL .650  GDI .743  NPS .294  GNPS .832  NDBS .650  GNDBS .791
#            HD-NDI .657  GHD-NDI .840
#   N0=300 : MPWKL .835  GDI .955  NPS .294  GNPS .989  NDBS .638  GNDBS .817
#            HD-NDI .657  GHD-NDI .993
# =============================================================================

if (!requireNamespace("cdcat", quietly = TRUE)) {
  stop("请先安装 cdcat。", call. = FALSE)
}
if (!requireNamespace("cdcatR", quietly = TRUE)) {
  stop("需要 cdcatR 来生成题库与数据（与论文一致）。", call. = FALSE)
}
suppressPackageStartupMessages(library(polycdcat))

## ---- 1. 设定（与作者主程序一致）-------------------------------------------
CFG <- list(
  K       = 5L,
  J       = 300L,
  N_cal   = 3000L,          # 标定/验证数据各 3000（R = 2 两次抽样）
  N0      = c(100L, 300L),
  Ls      = c(5L, 10L, 15L, 20L, 25L),
  Lmax    = 25L,
  model   = "GDINA",
  mean.IQ = 0.8,            # HD-HV
  range.IQ = 0.1,
  include_param = TRUE,
  reps    = 10L,            # 重复次数
  seed    = 12345L,
  seed_run = 2026L
)

N01_METHODS <- c("NPS", "GNPS", "NDBS", "GNDBS", "HD_NDI", "GHD_NDI")
FRAME <- c(NPS = "npc", NDBS = "npc", HD_NDI = "npc",
           GNPS = "gnpc", GNDBS = "gnpc", GHD_NDI = "gnpc")

out_dir <- file.path(getwd(), "results")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
stamp <- format(Sys.time(), "%Y%m%d-%H%M")
csv <- file.path(out_dir, paste0("replicate-2026-hdndi-", stamp, ".csv"))

cat("\n", strrep("=", 78), "\n", sep = "")
cat(" 复现 Li 等 (2026)：HD-NDI / GHD-NDI（uniform，HD-HV）\n", sep = "")
cat(" K = ", CFG$K, "，J = ", CFG$J, "，定长 ", paste(CFG$Ls, collapse = "/"),
    "，N0 = ", paste(CFG$N0, collapse = "/"),
    "，标定/施测各 ", CFG$N_cal, " 人，重复 ", CFG$reps, " 次\n", sep = "")
cat(strrep("=", 78), "\n", sep = "")

## ---- 2. 一个重复 -----------------------------------------------------------
one_rep <- function(r) {
  seed_r <- CFG$seed + r
  set.seed(seed_r)
  Q <- matrix(stats::rbinom(1000L * CFG$K, 1L, 0.5), 1000L, CFG$K)
  Q <- Q[rowSums(Q) != 0, , drop = FALSE][seq_len(CFG$J), , drop = FALSE]
  storage.mode(Q) <- "integer"

  item_bank <- cdcatR::gen.itembank(Q = Q, mean.IQ = CFG$mean.IQ,
                                    range.IQ = CFG$range.IQ,
                                    model = CFG$model, seed = seed_r)
  simdata <- cdcatR::gen.data(N = CFG$N_cal, item.bank = item_bank, R = 2,
                              seed = seed_r)
  dat_cal <- simdata$simdat[, , 1]
  dat_val <- simdata$simdat[, , 2]
  att_val <- simdata$simalpha[, , 2]

  res <- list()
  for (N0 in CFG$N0) {
    cal <- dat_cal[seq_len(N0), , drop = FALSE]

    fit_par <- GDINA::GDINA(dat = cal, Q = Q, model = CFG$model, verbose = 0)
    bank_par <- p01_gen_bank(Q, model = CFG$model,
                             catprob.parm = stats::coef(fit_par, what = "catprob"))

    eta <- n01_gnpc_fit(cal, Q)$eta_w
    bank_npc  <- n01_bank(Q)
    bank_gnpc <- n01_bank(Q, eta_w = eta)

    for (m in N01_METHODS) {
      fr   <- FRAME[[m]]
      bank <- if (fr == "gnpc") bank_gnpc else bank_npc
      out <- n01_run(bank, dat_val, selection = m, estimator = fr,
                     termination = n01_stop_fixed(CFG$Lmax), start = "random",
                     truth = att_val, seed = CFG$seed_run)
      cv <- n01_precision_curve(out)
      idx <- match(CFG$Ls, cv$test_length); idx <- idx[!is.na(idx)]
      res[[length(res) + 1L]] <- data.frame(
        rep = r, N0 = N0, method = m, L = cv$test_length[idx], PCCR = cv$PMR[idx],
        stringsAsFactors = FALSE)
    }

    if (CFG$include_param) {
      for (m in c("MPWKL", "GDI")) {
        out <- p01_run(bank_par, dat_val, selection = m, estimator = "MAP",
                       termination = p01_stop_fixed(CFG$Lmax), start = "random",
                       truth = att_val, seed = CFG$seed_run)
        cv <- p01_precision_curve(out)
        idx <- match(CFG$Ls, cv$test_length); idx <- idx[!is.na(idx)]
        res[[length(res) + 1L]] <- data.frame(
          rep = r, N0 = N0, method = m, L = cv$test_length[idx], PCCR = cv$PMR[idx],
          stringsAsFactors = FALSE)
      }
    }
  }
  do.call(rbind, res)
}

## ---- 3. 主循环（增量写盘）--------------------------------------------------
all_res <- NULL
t_all <- Sys.time()
for (r in seq_len(CFG$reps)) {
  t0 <- Sys.time()
  one <- one_rep(r)
  all_res <- rbind(all_res, one)
  utils::write.csv(all_res, csv, row.names = FALSE, fileEncoding = "UTF-8")
  cat("  重复 ", sprintf("%2d", r), "/", CFG$reps, " 完成，用时 ",
      sprintf("%.0f", as.numeric(difftime(Sys.time(), t0, units = "secs"))),
      " 秒；累计 ", sprintf("%.1f", as.numeric(difftime(Sys.time(), t_all,
                                                       units = "mins"))),
      " 分钟\n", sep = "")
}

## ---- 4. 汇总（10 个重复的均值 ± 标准误）------------------------------------
sub <- all_res[all_res$L == CFG$Lmax, ]
agg <- stats::aggregate(PCCR ~ N0 + method, data = sub, FUN = function(x) {
  c(mean = mean(x), se = stats::sd(x) / sqrt(length(x)))
})
agg <- data.frame(N0 = agg$N0, method = agg$method,
                  mean = agg$PCCR[, "mean"], se = agg$PCCR[, "se"])

cat("\n【定长 ", CFG$Lmax, " 的 PCCR：", CFG$reps, " 次重复的均值（标准误）】\n",
    sep = "")
tab <- reshape(agg[, c("N0", "method", "mean")], idvar = "N0",
               timevar = "method", direction = "wide")
names(tab) <- sub("mean\\.", "", names(tab))
print(tab, row.names = FALSE, digits = 3)

cat("\n【逐方法：本包 vs 论文】\n")
paper <- data.frame(
  N0 = c(100, 100, 100, 100, 100, 100, 100, 100,
         300, 300, 300, 300, 300, 300, 300, 300),
  method = rep(c("MPWKL", "GDI", "NPS", "GNPS", "NDBS", "GNDBS",
                 "HD_NDI", "GHD_NDI"), 2),
  paper = c(.650, .743, .294, .832, .650, .791, .657, .840,
            .835, .955, .294, .989, .638, .817, .657, .993)
)
cmp <- merge(agg, paper, by = c("N0", "method"))
cmp$diff <- cmp$mean - cmp$paper
cmp <- cmp[order(cmp$N0, -cmp$paper), ]
for (i in seq_len(nrow(cmp))) {
  cat(sprintf("  N0=%3d  %-8s 本包 %.3f (%.3f)  论文 %.3f  差 %+.3f\n",
              cmp$N0[i], cmp$method[i], cmp$mean[i], cmp$se[i],
              cmp$paper[i], cmp$diff[i]))
}

f2 <- file.path(out_dir, paste0("replicate-2026-summary-", stamp, ".csv"))
utils::write.csv(cmp, f2, row.names = FALSE, fileEncoding = "UTF-8")
cat("\n  明细:", csv, "\n  汇总:", f2, "\n", sep = "")
