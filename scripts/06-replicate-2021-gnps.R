# =============================================================================
# 06-replicate-2021-gnps.R
# -----------------------------------------------------------------------------
# 复现 Chiu & Chang (2021, Psychometrika 86:1039-1057)：
#   Advances in CD-CAT: The General Nonparametric Item Selection Method（GNPS）
#
# 【论文设计】（§3.1–3.2，p.11）
#   K = 5；Q 每个元素 Bernoulli(0.5)
#   每个题库 = 100 道 DINA + 100 道 A-CDM + 100 道饱和 G-DINA（共 300 题）
#   g、s ~ Unif(0, 0.15)（HD）；A-CDM 与 G-DINA 的其余参数随机但满足单调性
#   标定样本 N0 = 100 / 30
#   属性分布：uniform（离散均匀）或 MVN（阈值模型）
#   每个条件重复 3 个题库，每个题库 1000 名被试（合计 3000）
#   标定：无论生成模型是什么，都用 **G-DINA** 拟合
#   定长：L = 6K = 30；在 L = K, 2K, ..., 6K（5,10,…,30）报告
#   指标 RR = 属性层面的平均恢复率（不是模式判准率）
#
# 【与 HD-NDI 那篇的区别】这里是"混合模型题库"，所以 NPS（假设 DINA）会被误设，
# 而 GNPS 用标定出来的 eta_w，能适应——这正是论文的核心论点。
# =============================================================================

if (!requireNamespace("cdcat", quietly = TRUE)) {
  stop("请先安装 cdcat。", call. = FALSE)
}
suppressPackageStartupMessages(library(polycdcat))

## ---- 1. 设定 ---------------------------------------------------------------
CFG <- list(
  K      = 5L,
  J      = 300L,            # 100 DINA + 100 A-CDM + 100 G-DINA
  N0     = c(100L, 30L),
  N_per  = 1000L,           # 每个题库的被试
  banks  = 3L,              # 每个条件重复几个题库
  Ls     = c(5L, 10L, 15L, 20L, 25L, 30L),   # K, 2K, ..., 6K
  Lmax   = 30L,
  gs_max = 0.15,            # HD：Unif(0, 0.15)
  dists  = c("uniform", "mvnorm"),
  seed   = 1234L,
  seed_run = 2021L
)

N01_METHODS <- c("NPS", "GNPS")
FRAME <- c(NPS = "npc", GNPS = "gnpc")

## ---- 2. 混合模型题库 -------------------------------------------------------
## 论文：Q 随机 Bern(0.5)；每题属于 DINA / A-CDM / 饱和 G-DINA 之一。
gen_mixed_Q <- function(J, K, seed) {
  set.seed(seed)
  repeat {
    Q <- matrix(stats::rbinom(J * K, 1L, 0.5), J, K)
    if (all(rowSums(Q) > 0) && all(colSums(Q) > 0)) break
  }
  colnames(Q) <- paste0("A", seq_len(K))
  Q
}

## 每题的模式概率。**关键**：概率必须是"本题所测属性的子模式"的函数。
## 早期版本按全部 2^K 个模式加抖动，导致同一子模式对应不同概率——那不是
## 合法的题目反应函数，等于给题库注入不存在的噪声。
## 现在先在 2^Kj 个子模式上生成，再映射到全部 2^K 个模式。
gen_item_p <- function(Qj, g_j, s_j, model, ks) {
  kj <- which(Qj == 1L)
  Kj <- length(kj)
  sub <- as.matrix(expand.grid(rep(list(0:1), Kj)))   # 2^Kj x Kj
  m   <- rowSums(sub)
  if (identical(model, "DINA")) {
    p_sub <- ifelse(m == Kj, 1 - s_j, g_j)
  } else {
    base <- g_j + (m / Kj) * (1 - s_j - g_j)
    if (identical(model, "ACDM")) {
      p_sub <- base
    } else {
      ## 饱和 G-DINA：随机扰动 + 对子模式单调
      p_sub <- pmin(pmax(base + stats::runif(nrow(sub), -0.08, 0.08), 0.01), 0.99)
      o <- order(m)
      p_sub[o] <- cummax(p_sub[o])
    }
  }
  key_sub  <- apply(sub, 1L, paste0, collapse = "")
  key_full <- apply(ks[, kj, drop = FALSE], 1L, paste0, collapse = "")
  list(full = unname(p_sub[match(key_full, key_sub)]), sub = p_sub)
}

make_bank <- function(K, J, gs_max, seed) {
  set.seed(seed)
  Q <- gen_mixed_Q(J, K, seed)
  ks <- cdcat_patterns(K)
  J3 <- J %/% 3L
  models <- c(rep("DINA", J3), rep("ACDM", J3),
              rep("GDINA", J - 2L * J3))
  g <- stats::runif(J, 0, gs_max)
  s <- stats::runif(J, 0, gs_max)
  P <- matrix(0, J, nrow(ks))
  catprob <- vector("list", J)
  for (j in seq_len(J)) {
    r <- gen_item_p(Q[j, ], g[j], s[j], models[j], ks)
    P[j, ] <- r$full
    catprob[[j]] <- r$sub
  }
  list(Q = Q, ks = ks, P = P, catprob = catprob, models = models)
}

## 属性分布：uniform / MVN-0.5（阈值模型，同论文引用的 Chiu et al., 2009）
gen_att <- function(N, K, dist, seed) {
  set.seed(seed)
  if (identical(dist, "uniform")) {
    return(matrix(stats::rbinom(N * K, 1L, 0.5), N, K))
  }
  vcov <- matrix(0.5, K, K); diag(vcov) <- 1
  z <- MASS::mvrnorm(N, rep(0, K), vcov)
  cut <- stats::qnorm(seq_len(K) / (K + 1))
  matrix(as.integer(sweep(z, 2L, cut, ">=")), N, K)
}

## 由模式概率直接抽作答（混合模型，不能直接用 simGDINA）
gen_resp <- function(att, bank, seed) {
  set.seed(seed)
  N <- nrow(att); J <- nrow(bank$Q)
  id <- cdcat_pattern_id(att, bank$ks)
  out <- matrix(0L, N, J)
  for (i in seq_len(N)) {
    out[i, ] <- stats::rbinom(J, 1L, bank$P[, id[i]])
  }
  out
}

## ---- 3. 主循环 -------------------------------------------------------------
cat("\n", strrep("=", 78), "\n", sep = "")
cat(" 复现 Chiu & Chang (2021)：GNPS vs NPS\n", sep = "")
cat(" K = ", CFG$K, "，J = ", CFG$J, "（DINA/A-CDM/G-DINA 混合），定长 ",
    CFG$Lmax, "，N0 = ", paste(CFG$N0, collapse = "/"),
    "，每库 ", CFG$N_per, " 人 x ", CFG$banks, " 库\n", sep = "")
cat(strrep("=", 78), "\n", sep = "")

res <- list()
for (b in seq_len(CFG$banks)) {
  bank_m <- make_bank(CFG$K, CFG$J, CFG$gs_max, CFG$seed + b)
  cat("\n【题库 ", b, "】", nrow(bank_m$Q), " 题（", paste(table(bank_m$models),
      collapse = " / "), "）；每题平均测 ",
      round(mean(rowSums(bank_m$Q)), 2), " 个属性\n", sep = "")

  for (dist in CFG$dists) {
    ## 标定样本与被试分开抽
    att_cal <- gen_att(CFG$N_per, CFG$K, dist, CFG$seed + 100L + b)
    dat_cal <- gen_resp(att_cal, bank_m, CFG$seed + 200L + b)
    att_val <- gen_att(CFG$N_per, CFG$K, dist, CFG$seed + 300L + b)
    dat_val <- gen_resp(att_val, bank_m, CFG$seed + 400L + b)

    for (N0 in CFG$N0) {
      cal <- dat_cal[seq_len(N0), , drop = FALSE]
      eta <- n01_gnpc_fit(cal, bank_m$Q)$eta_w
      bank_npc  <- n01_bank(bank_m$Q)
      bank_gnpc <- n01_bank(bank_m$Q, eta_w = eta)

      for (m in N01_METHODS) {
        fr <- FRAME[[m]]
        bank <- if (fr == "gnpc") bank_gnpc else bank_npc
        cat("   库", b, "|", sprintf("%-7s", dist), "| N0 =", sprintf("%4d", N0),
            "|", sprintf("%-5s", m), " ... ", sep = "")
        t0 <- Sys.time()
        ## 启动用 "R"：cdcatR 的 NPS/GNPS 内建的就是"三角"启动规则，
        ## 用 random 会让 NPS 明显偏低（实测 0.955 vs 0.565）。
        out <- n01_run(bank, dat_val, selection = m, estimator = fr,
                       start = "R",
                       termination = n01_stop_fixed(CFG$Lmax),
                       truth = att_val, seed = CFG$seed_run)
        sec <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
        ## RR = 属性层面的平均恢复率（论文的指标）
        cv  <- n01_precision_curve(out)
        idx <- match(CFG$Ls, cv$test_length); idx <- idx[!is.na(idx)]
        rr  <- cv$AMR[idx]
        cat(paste(sprintf("%.3f", rr), collapse = "/"), "（",
            sprintf("%.0f", sec), " 秒）\n", sep = "")
        res[[length(res) + 1L]] <- data.frame(
          bank = b, dist = dist, N0 = N0, method = m,
          L = cv$test_length[idx], RR = rr,
          stringsAsFactors = FALSE)
      }
    }
  }
}
res <- do.call(rbind, res)

## ---- 4. 汇总（按论文的口径：对 3 个题库取平均）----------------------------
cat("\n【平均 RR（", CFG$banks, " 个题库的均值）】\n", sep = "")
agg <- stats::aggregate(RR ~ dist + N0 + method + L, data = res, FUN = mean)
for (dist in CFG$dists) {
  for (N0 in CFG$N0) {
    cat("\n-- ", dist, " / N0 = ", N0, " --\n", sep = "")
    sub <- agg[agg$dist == dist & agg$N0 == N0, ]
    tab <- reshape(sub[, c("L", "method", "RR")], idvar = "L",
                   timevar = "method", direction = "wide")
    names(tab) <- sub("RR\\.", "", names(tab))
    print(tab, row.names = FALSE, digits = 3)
  }
}

## ---- 5. 保存 ---------------------------------------------------------------
out_dir <- file.path(getwd(), "results")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
stamp <- format(Sys.time(), "%Y%m%d-%H%M")
f <- file.path(out_dir, paste0("replicate-2021-gnps-", stamp, ".csv"))
utils::write.csv(res, f, row.names = FALSE, fileEncoding = "UTF-8")
cat("\n  结果已保存 / saved:", f, "\n", sep = "")
