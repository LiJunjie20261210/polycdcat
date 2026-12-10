# =============================================================================
# 04-replicate-2014.R
# -----------------------------------------------------------------------------
# 按 Kaplan, de la Torre & Barrada (2015) 的研究 1 重跑。
# Reproduces Study 1 of Kaplan, de la Torre & Barrada (2015), APM 39(3):167-188.
#
# 论文：New Item Selection Methods for Cognitive Diagnosis Computerized
#       Adaptive Testing（2014 年线上发表）
#
# 【数据流】外部参数 -> 数据；同一套参数 -> 题库。全程不读题库。
# [DATA FLOW] External parameters -> responses; the same parameters -> bank.
# The bank is never read to generate data.
#
# 设计（论文 pp.172-173）：
#   K = 5；31 个非空 q 向量 x 每个 40 题 = 1,240 题
#   题目质量 4 种（Table 2）：HD-LV / HD-HV / LD-LV / LD-HV
#   P(0) 是"一个所测属性都没掌握"时的答对概率，P(1) 是"全部掌握"时的
#   生成模型 DINA / DINO / A-CDM
#   被试 6 个属性向量（掌握 0..5 个）x 每个 N_PER 人
#   终止 定长 10 / 20；minmax 后验 0.85
#   选题 PWKL / MPWKL / GDI
#   指标 CAC（= AMR）、CVC（= PMR），按 1/32 ... 1/32 加权
# =============================================================================

if (!requireNamespace("cdcat", quietly = TRUE)) {
  stop("请先安装 cdcat：install.packages('E:/R包开发/cdcat', repos = NULL, ",
       "type = 'source')", call. = FALSE)
}
suppressPackageStartupMessages(library(polycdcat))


## ---- 1. 设定 / settings -----------------------------------------------------
CFG <- list(
  K         = 5L,
  PER_Q     = 40L,       # 每个 q 向量配多少题（论文 40）
  N_PER     = 60L,       # 每个属性向量多少被试（论文 1000）
  models    = "DINA",    # 可加 "DINO", "ACDM"
  qualities = c("HD-LV", "HD-HV", "LD-LV", "LD-HV"),
  lengths   = c(10L, 20L),
  minmax    = 0.85,
  run_minmax = TRUE,
  seed_par = 2015L,
  seed_dat = 2016L,
  seed_run = 2017L
)

## 论文 Table 2
QUALITY <- list(
  "HD-LV" = list(p0 = c(0.05, 0.15), p1 = c(0.85, 0.95)),
  "HD-HV" = list(p0 = c(0.00, 0.20), p1 = c(0.80, 1.00)),
  "LD-LV" = list(p0 = c(0.15, 0.25), p1 = c(0.75, 0.85)),
  "LD-HV" = list(p0 = c(0.10, 0.30), p1 = c(0.70, 0.90))
)

## 论文 Table 4 的 DINA 三列（CVC）/ the DINA columns of Table 4
PAPER_DINA <- data.frame(
  quality = rep(c("HD-LV", "HD-HV", "LD-LV", "LD-HV"), each = 2),
  J       = rep(c(10L, 20L), 4),
  PWKL    = c(0.752, 0.989, 0.854, 0.999, 0.454, 0.814, 0.569, 0.917),
  MPWKL   = c(0.878, 0.996, 0.979, 1.000, 0.589, 0.892, 0.723, 0.962),
  GDI     = c(0.887, 0.996, 0.981, 1.000, 0.604, 0.890, 0.719, 0.962),
  stringsAsFactors = FALSE
)


## ---- 2. 外部参数 / external parameters --------------------------------------
.pattern_key <- function(m) apply(m, 1L, paste0, collapse = "")

.q_vectors <- function(K) {
  out <- expand.grid(rep(list(0:1), K))
  out <- as.matrix(out[rowSums(out) > 0, , drop = FALSE])
  storage.mode(out) <- "integer"
  out
}

gen_Q_2014 <- function(K, per_q) {
  qv <- .q_vectors(K)
  Q <- qv[rep(seq_len(nrow(qv)), each = per_q), , drop = FALSE]
  colnames(Q) <- paste0("A", seq_len(K))
  Q
}

## DINA：掌握全部所测属性 -> P(1)，否则 P(0)
## DINO：掌握至少一个 -> P(1)，否则 P(0)
## A-CDM：P(0) + (m / K*) * (P(1) - P(0))
gen_p1_2014 <- function(Q, p0, p1, model) {
  ks <- cdcat_patterns(ncol(Q))
  out <- matrix(0, nrow(Q), nrow(ks))
  for (j in seq_len(nrow(Q))) {
    kj <- which(Q[j, ] == 1L)
    m  <- rowSums(ks[, kj, drop = FALSE])
    out[j, ] <- switch(
      model,
      "DINA" = ifelse(m == length(kj), p1[j], p0[j]),
      "DINO" = ifelse(m >= 1L, p1[j], p0[j]),
      "ACDM" = p0[j] + (m / length(kj)) * (p1[j] - p0[j]),
      stop("未知模型 / unknown model: ", model, call. = FALSE)
    )
  }
  out
}

## J x 2^K 的 p1 -> GDINA 的 catprob.parm
.p1_to_catprob <- function(Q, p1) {
  ks <- cdcat_patterns(ncol(Q))
  lapply(seq_len(nrow(Q)), function(j) {
    kj <- which(Q[j, ] == 1L)
    grid <- GDINA::attributepattern(length(kj))
    idx <- match(.pattern_key(grid), .pattern_key(ks[, kj, drop = FALSE]))
    as.numeric(p1[j, idx])
  })
}

## 六个属性向量（掌握 0..5 个，前 l 个为 1）
attr_vectors <- function(K) {
  t(vapply(seq_len(K + 1L) - 1L, function(l) {
    as.integer(seq_len(K) <= l)
  }, integer(K)))
}

## 论文权重：1/32, 5/32, 10/32, 10/32, 5/32, 1/32
pattern_weights <- function(K) choose(K, 0:K) / 2^K


## ---- 3. 由外部 p1 生成作答数据（不经过题库） -------------------------------
## Responses come from the external p1 only; the bank is not involved.
gen_data_2014 <- function(p1, av, n_per, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  J <- nrow(p1)
  ks <- cdcat_patterns(ncol(av))
  parts <- lapply(seq_len(nrow(av)), function(l) {
    id <- match(.pattern_key(av[l, , drop = FALSE]),
                .pattern_key(ks))
    t(matrix(stats::rbinom(J * n_per, 1L, p1[, id]), nrow = J, ncol = n_per))
  })
  list(dat = do.call(rbind, parts),
       truth = av[rep(seq_len(nrow(av)), each = n_per), , drop = FALSE])
}


## ---- 4. 分向量计算 CAC / CVC，再按论文权重加权 -----------------------------
weighted_metrics <- function(out, n_per, w) {
  est <- as.matrix(out$est)
  tru <- as.matrix(out$truth)
  idx <- split(seq_len(nrow(est)), rep(seq_along(w), each = n_per))
  cvc_l <- vapply(idx, function(ii) mean(rowSums(abs(est[ii, , drop = FALSE] -
                                                    tru[ii, , drop = FALSE])) == 0),
                  numeric(1))
  cac_l <- vapply(idx, function(ii) mean(est[ii, , drop = FALSE] ==
                                           tru[ii, , drop = FALSE]), numeric(1))
  c(CVC = sum(w * cvc_l), CAC = sum(w * cac_l))
}


## ---- 5. 主循环 / main loop --------------------------------------------------
cat("\n")
cat(strrep("=", 78), "\n", sep = "")
cat(" 复现 Kaplan et al. (2015) 研究 1：", CFG$K, " 属性，",
    CFG$PER_Q * (2^CFG$K - 1L), " 题，每向量 ", CFG$N_PER, " 人\n", sep = "")
cat(strrep("=", 78), "\n", sep = "")

Q  <- gen_Q_2014(CFG$K, CFG$PER_Q)
av <- attr_vectors(CFG$K)
w  <- pattern_weights(CFG$K)
cat("\n【题库】", nrow(Q), " 题（", 2^CFG$K - 1L, " 个 q 向量 x ",
    CFG$PER_Q, "）；每题平均测 ", round(mean(rowSums(Q)), 2), " 个属性\n", sep = "")
print(data.frame(掌握数 = seq_len(nrow(av)) - 1L,
                 模式 = apply(av, 1L, paste0, collapse = ""),
                 权重 = sprintf("%.4f", w)), row.names = FALSE)

res <- list()
cat("\n")
for (mdl in CFG$models) {
  for (qua in CFG$qualities) {
    qs <- QUALITY[[qua]]
    set.seed(CFG$seed_par)
    p0 <- stats::runif(nrow(Q), qs$p0[1], qs$p0[2])
    p1 <- stats::runif(nrow(Q), qs$p1[1], qs$p1[2])

    pm <- gen_p1_2014(Q, p0, p1, mdl)     # 外部参数算出的模式概率
    cp <- .p1_to_catprob(Q, pm)

    bank <- p01_gen_bank(Q, model = mdl, catprob.parm = cp)  # 题库 <- 同一套参数
    d    <- gen_data_2014(pm, av, CFG$N_PER, seed = CFG$seed_dat)  # 数据 <- 同一套参数
    stopifnot(isTRUE(all.equal(bank$p1, pm)))

    for (L in CFG$lengths) {
      for (m in c("PWKL", "MPWKL", "GDI")) {
        cat("   ", mdl, "|", qua, "| 定长", L, "|", m, " ... ", sep = "")
        t0 <- Sys.time()
        out <- p01_run(bank, d$dat, selection = m, estimator = "MAP",
                       termination = p01_stop_fixed(L),
                       truth = d$truth, seed = CFG$seed_run)
        sec <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
        ii  <- weighted_metrics(out, CFG$N_PER, w)
        cat("CVC=", sprintf("%.3f", ii[["CVC"]]), "（",
            sprintf("%.0f", sec), " 秒）\n", sep = "")
        res[[length(res) + 1L]] <- data.frame(
          model = mdl, quality = qua, stop = paste0("fixed", L), J = L,
          method = m, CVC = ii[["CVC"]], CAC = ii[["CAC"]],
          tl_mean = mean(out$test_length), sec = sec,
          stringsAsFactors = FALSE
        )
      }
    }

    if (CFG$run_minmax) {
      for (m in c("PWKL", "MPWKL", "GDI")) {
        cat("   ", mdl, "|", qua, "| minmax", CFG$minmax, "|", m, " ... ", sep = "")
        t0 <- Sys.time()
        out <- p01_run(bank, d$dat, selection = m, estimator = "MAP",
                       termination = p01_stop_minmax(CFG$minmax, max_length = 40L),
                       truth = d$truth, seed = CFG$seed_run)
        sec <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
        ii  <- weighted_metrics(out, CFG$N_PER, w)
        cat("CVC=", sprintf("%.3f", ii[["CVC"]]), " 平均题量=",
            sprintf("%.1f", mean(out$test_length)), "（",
            sprintf("%.0f", sec), " 秒）\n", sep = "")
        res[[length(res) + 1L]] <- data.frame(
          model = mdl, quality = qua, stop = paste0("minmax", CFG$minmax),
          J = NA_integer_, method = m, CVC = ii[["CVC"]], CAC = ii[["CAC"]],
          tl_mean = mean(out$test_length), sec = sec,
          stringsAsFactors = FALSE
        )
      }
    }
  }
}
res <- do.call(rbind, res)


## ---- 6. 与论文 Table 4 并排 / side by side --------------------------------
cat("\n")
cat(strrep("-", 78), "\n", sep = "")
cat(" 与论文 Table 4（DINA，CVC）并排\n", sep = "")
cat(strrep("-", 78), "\n", sep = "")

fixed_res <- res[res$model == "DINA" & grepl("^fixed", res$stop), ]
fixed_res$J <- as.integer(sub("fixed", "", fixed_res$stop))

for (qua in CFG$qualities) {
  for (J in CFG$lengths) {
    mine <- fixed_res[fixed_res$quality == qua & fixed_res$J == J, ]
    if (!nrow(mine)) next
    pap <- PAPER_DINA[PAPER_DINA$quality == qua & PAPER_DINA$J == J, ]
    cat("\n", qua, "  J = ", J, "\n", sep = "")
    for (m in c("PWKL", "MPWKL", "GDI")) {
      v <- mine$CVC[mine$method == m]
      cat(sprintf("   %-6s 本机 %.3f   论文 %.3f   差 %+.3f\n",
                  m, v, pap[[m]], v - pap[[m]]))
    }
  }
}

cat("\n【全部条件 / all conditions】\n")
print(data.frame(模型 = res$model, 质量 = res$quality, 终止 = res$stop,
                 方法 = res$method, CVC = sprintf("%.3f", res$CVC),
                 CAC = sprintf("%.3f", res$CAC),
                 题量 = sprintf("%.1f", res$tl_mean),
                 秒 = sprintf("%.0f", res$sec)),
      row.names = FALSE)


## ---- 7. 保存 / save ---------------------------------------------------------
out_dir <- file.path(getwd(), "results")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
stamp <- format(Sys.time(), "%Y%m%d-%H%M")
f <- file.path(out_dir, paste0("replicate-2014-study1-", stamp, ".csv"))
utils::write.csv(res, f, row.names = FALSE, fileEncoding = "UTF-8")
cat("\n  结果已保存 / saved:", f, "\n", sep = "")
cat("  总用时 / total:", sprintf("%.0f", sum(res$sec)), " 秒\n", sep = "")
