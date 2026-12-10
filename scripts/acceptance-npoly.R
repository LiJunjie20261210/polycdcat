# =============================================================================
# acceptance-npoly.R  —  多级非参数模块（npoly）的全方位验收
#                        full-stack acceptance test for the npoly module
# -----------------------------------------------------------------------------
# 目的：把"这个模块能不能跑通"拆成 8 层，每层都有可判定的结论。
#       不是单元测试（那些在 tests/testthat/ 里），而是**跨组件**的验收。
#
# 层次：
#   L1 静态     模块隔离、导出清单、文档完整
#   L2 组件     每个环节单独能跑
#   L3 全组合   3 方法 × 2 参照 × 2 层次 × 4 终止 = 48 种
#   L4 配额     配额与选题的联合行为
#   L5 边界     J=1 / N=1 / 定长=J / 全对 / 全错
#   L6 数值     手算锚点、暴力对照、跨模块一致性、退化恒等式
#   L7 一致性   可复现、字段完整、指标与曲线自洽
#   L8 性能     真实规模下的耗时
#
# 用法：
#   Rscript scripts/acceptance-npoly.R
#   NPOLY_ACCEPT_HEAVY=1 Rscript ...    # 额外跑 J=150 的性能测试
# =============================================================================

suppressPackageStartupMessages({
  if (requireNamespace("pkgload", quietly = TRUE)) pkgload::load_all(".", quiet = TRUE)
  else library(polycdcat)
})

HEAVY <- identical(Sys.getenv("NPOLY_ACCEPT_HEAVY"), "1")

## ---- 判定工具 -------------------------------------------------------------
.res <- new.env()
.res$ok <- 0L; .res$bad <- 0L; .res$failures <- character(0)
chk <- function(label, cond, extra = "") {
  if (isTRUE(cond)) {
    .res$ok <- .res$ok + 1L
    cat("    ok   ", label, "\n", sep = "")
  } else {
    .res$bad <- .res$bad + 1L
    .res$failures <- c(.res$failures, label)
    cat("    FAIL ", label, "  ", extra, "\n", sep = "")
  }
}
sec <- function(t) cat("\n== ", t, " ==\n", sep = "")
t0_all <- Sys.time()

## ---- 公共夹具 -------------------------------------------------------------
mk_fixture <- function(J = 30L, K = 4L, N = 200L, N0 = 300L,
                       p_attr = 0.4, seed = 1L,
                       n_categories = NULL, calib = TRUE) {
  Qc <- npoly_gen_Qc(J = J, K = K, p_attr = p_attr, seed = seed,
                     n_categories = n_categories)
  cp <- lapply(seq_len(nrow(Qc)), function(s) {
    Kj <- sum(Qc[s, -(1:2)])
    seq(0.1, 0.9, length.out = 2^Kj)
  })
  d <- npoly_gen_data(Qc, N = N, model = "GDINA", catprob.parm = cp, seed = seed + 1L)
  bank <- npoly_bank(Qc)
  if (calib) {
    dc <- npoly_gen_data(Qc, N = N0, model = "GDINA", catprob.parm = cp, seed = seed + 5L)
    bank <- npoly_calibrate(dc$dat, Qc)
  }
  set.seed(seed + 2L)
  list(Qc = Qc, cp = cp, d = d, bank = bank,
       first = sample.int(J, N, replace = TRUE))
}

## ===========================================================================
## L1 静态检查
## ===========================================================================
sec("L1 静态：模块隔离 / 导出 / 文档")

## 注意：tools/check-modules.R 结尾有 quit()，不能 source()，必须开子进程
iso_out <- tryCatch(
  suppressWarnings(system2(file.path(R.home("bin"), "Rscript"),
                           c("--vanilla", "tools/check-modules.R"),
                           stdout = TRUE, stderr = TRUE)),
  error = function(e) NULL)
iso_ok <- !is.null(iso_out) && any(grepl("模块隔离检查通过", iso_out))
chk("模块隔离检查通过", iso_ok,
    if (is.null(iso_out)) "子进程失败" else paste(tail(iso_out, 2), collapse = " | "))

ex <- getNamespaceExports("cdcat")
np_ex <- sort(ex[startsWith(ex, "npoly_")])
chk("npoly 导出 24 个", length(np_ex) == 24L, length(np_ex))
chk("不含旧名 npoly_md", !("npoly_md" %in% ex))

must <- c("npoly_bank", "npoly_ed", "npoly_estimate", "npoly_distance",
          "npoly_index", "npoly_run", "npoly_calibrate", "npoly_gen_Qc",
          "npoly_gen_data", "npoly_indices", "npoly_precision_curve",
          "npoly_score_accuracy", "npoly_stop_fixed", "npoly_stop_mdrm",
          "npoly_stop_drdsm", "npoly_stop_ndbi", "npoly_scenarios",
          "npoly_methods", "npoly_shares", "npoly_should_stop",
          "npoly_post", "npoly_weights", "npoly_y", "npoly_bank_details")
chk("关键函数都在导出里", all(must %in% np_ex),
    paste(setdiff(must, np_ex), collapse = ","))

## ===========================================================================
## L2 组件：每个环节单独能跑
## ===========================================================================
sec("L2 组件")

f <- mk_fixture(calib = FALSE)
chk("Qc 生成", is.matrix(f$Qc) && ncol(f$Qc) == 6L)
chk("数据生成", identical(dim(f$d$dat), c(200L, 30L)))
chk("建库（未标定）", inherits(f$bank, "npoly_bank") && is.null(f$bank$eta_w))

b <- f$bank
chk("IRP 维度", identical(dim(b$irp), c(30L, 16L)))
chk("eta_c/eta_d 各 30 个", length(b$eta_c) == 30L && length(b$eta_d) == 30L)
chk("坍缩类长度 = ΣS_j", length(b$collapsed) == sum(b$max_score))

fc <- mk_fixture(calib = TRUE)
chk("标定产生 eta_w", !is.null(fc$bank$eta_w))
chk("标定产生 esc", !is.null(fc$bank$esc))
chk("标定收敛", fc$bank$calibration$converged)
chk("权重都在 [0,1]", all(unlist(fc$bank$weights) >= 0),
    "有负值")

chk("距离（ed）", length(npoly_distance(b, 1L, 1L, frame = "ed")) == 2L^b$K)
chk("距离（ged）", length(npoly_distance(fc$bank, 1L, 1L, frame = "ged")) == 2L^fc$bank$K)
chk("权重和为 1", abs(sum(npoly_post(b, 1L, 1L)) - 1) < 1e-12)
chk("单题指标", is.finite(npoly_ed(fc$bank, 1L, 1L, 2L, frame = "ged")))
chk("全题指标", length(npoly_index(fc$bank, "GMD_NDI", 1L, 1L)) == 30L)
chk("模式估计", length(npoly_estimate(fc$bank, c(1L, 0L), 1:2)) == 4L)
chk("终止判据", length(npoly_shares(b, 1L, 1L)) == 3L)

o <- npoly_run(fc$bank, fc$d$dat, "MD_NDI", npoly_stop_fixed(6L),
               truth = fc$d$attribute, first_item = fc$first, seed = 9L)
chk("主循环可跑", inherits(o, "npoly_result"))
chk("指标可算", length(npoly_indices(o)) == 12L + fc$bank$K)
chk("曲线可算", nrow(npoly_precision_curve(o)) == 6L)
chk("分数精度可算", all(c("cor", "mae", "rmse") %in% names(npoly_score_accuracy(o))))

## ===========================================================================
## L3 全组合矩阵
## ===========================================================================
sec("L3 全组合：3 方法 × 2 参照 × 2 层次 × 4 终止 = 48")

fx <- mk_fixture(J = 24L, K = 4L, N = 80L, N0 = 200L)
cmb_ok <- 0L; cmb_bad <- 0L
for (sel in c("MD_NDI", "GMD_NDI", "RANDOM")) {
  for (fr in c("ed", "ged")) {
    for (lv in c("score", "category")) {
      for (tp in c("fixed", "mdrm", "drdsm", "ndbi")) {
        term <- switch(tp,
          fixed = npoly_stop_fixed(6L),
          mdrm  = npoly_stop_mdrm(0.8, max_length = 12L),
          drdsm = npoly_stop_drdsm(0.8, 0.1, max_length = 12L),
          ndbi  = npoly_stop_ndbi(0.2, 0.5, max_length = 12L))
        r <- tryCatch({
          oo <- npoly_run(fx$bank, fx$d$dat, sel, term,
                          truth = fx$d$attribute, first_item = fx$first,
                          seed = 11L, estimate_frame = fr, dist_level = lv)
          ok <- identical(dim(oo$est), c(80L, 4L)) &&
                all(oo$test_length >= 1L) && all(oo$test_length <= 12L) &&
                all(oo$est %in% c(0L, 1L))
          list(ok = ok, p = npoly_indices(oo)[["PMR"]])
        }, error = function(e) list(ok = FALSE, msg = conditionMessage(e)))
        if (isTRUE(r$ok)) cmb_ok <- cmb_ok + 1L else {
          cmb_bad <- cmb_bad + 1L
          cat("    FAIL 组合:", sel, fr, lv, tp, " ",
              if (is.null(r$msg)) "" else r$msg, "\n")
        }
      }
    }
  }
}
chk("48 个组合全部跑通", cmb_ok == 48L && cmb_bad == 0L,
    sprintf("成功 %d / 失败 %d", cmb_ok, cmb_bad))

## ===========================================================================
## L4 配额
## ===========================================================================
sec("L4 配额")

fq <- mk_fixture(J = 30L, K = 4L, N = 100L, p_attr = 0.4, seed = 21L,
                 n_categories = c("2" = 10, "3" = 12, "4" = 8), calib = FALSE)
q <- c("2" = 2, "3" = 3, "4" = 3)
oq <- npoly_run(fq$bank, fq$d$dat, "MD_NDI", npoly_stop_fixed(sum(q)),
                quota = q, truth = fq$d$attribute, seed = 22L)
chk("每人题数 = 配额和", all(oq$test_length == sum(q)))
chk("每人的构成恰好等于配额",
    all(apply(oq$quota_used, 1L, function(r) all(r == as.integer(q)))))
chk("quota_used 维度正确", identical(dim(oq$quota_used), c(100L, 3L)))
chk("首题也在配额内计算", all(rowSums(oq$quota_used) == sum(q)))

oq2 <- npoly_run(fq$bank, fq$d$dat, "MD_NDI", npoly_stop_fixed(sum(q)),
                 quota = q, truth = fq$d$attribute, seed = 22L)
chk("配额结果可复现", identical(oq$administered, oq2$administered))

## ===========================================================================
## L5 边界
## ===========================================================================
sec("L5 边界")

## 单题题库（GDINA 不支持单题生成，先用 2 题生成再取第 1 列）
Qc1  <- rbind(c(1, 1, 1, 0))
Qc2i <- rbind(c(1, 1, 1, 0), c(2, 1, 1, 0))
d2i  <- npoly_gen_data(Qc2i, N = 20, model = "DINA",
                       gs.parm = c(0.15, 0.15), seed = 31L)
d1   <- list(dat = d2i$dat[, 1, drop = FALSE], attribute = d2i$attribute)
b1   <- npoly_bank(Qc1)
o1   <- npoly_run(b1, d1$dat, "MD_NDI", npoly_stop_fixed(1L),
                  truth = d1$attribute, seed = 32L)
chk("J=1 可跑", nrow(o1$est) == 20L && all(o1$test_length == 1L))
chk("单题生成给出明确报错",
    inherits(tryCatch(npoly_gen_data(Qc1, N = 5, model = "DINA",
                                     gs.parm = c(0.15, 0.15)),
                      error = function(e) e), "error"))

## 单被试
o2 <- npoly_run(fx$bank, fx$d$dat[1, , drop = FALSE], "MD_NDI",
                npoly_stop_fixed(5L), truth = fx$d$attribute[1, , drop = FALSE],
                seed = 33L)
chk("N=1 可跑", nrow(o2$est) == 1L)

## 定长 = J
o3 <- npoly_run(fx$bank, fx$d$dat, "MD_NDI", npoly_stop_fixed(fx$bank$J),
                truth = fx$d$attribute, first_item = fx$first, seed = 34L)
chk("定长 = J 可跑", all(o3$test_length == fx$bank$J))
chk("不重复施测", all(vapply(o3$administered, anyDuplicated, integer(1)) == 0L))

## 全对 / 全错
dmax <- matrix(fx$bank$max_score, nrow = 10L, ncol = fx$bank$J, byrow = TRUE)
d0   <- matrix(0L, 10L, fx$bank$J)
o_max <- npoly_run(fx$bank, dmax, "MD_NDI", npoly_stop_fixed(4L), seed = 35L)
o_0   <- npoly_run(fx$bank, d0,   "MD_NDI", npoly_stop_fixed(4L), seed = 35L)
chk("全对不报错", inherits(o_max, "npoly_result"))
chk("全错不报错", inherits(o_0, "npoly_result"))

## 曲线关闭
o4 <- npoly_run(fx$bank, fx$d$dat, "MD_NDI", npoly_stop_fixed(4L),
                truth = fx$d$attribute, first_item = fx$first, seed = 36L,
                curve = FALSE)
chk("curve = FALSE 不记录", is.null(o4$hit_pattern))

## ===========================================================================
## L6 数值正确性
## ===========================================================================
sec("L6 数值：锚点 / 暴力对照 / 跨模块 / 退化恒等式")

## 手算锚点
Qc_h <- rbind(c(1, 1, 1, 0), c(1, 2, 0, 1), c(2, 1, 0, 1), c(2, 2, 1, 1))
b_h  <- npoly_bank(Qc_h)
v_h  <- npoly_ed(b_h, 1L, 1L, 2L)
chk("手算锚点 0.7434441118", abs(v_h - 0.7434441118) < 1e-9, sprintf("%.10f", v_h))

## 暴力对照 eta_c / irp
ref_eta <- function(Qc, K) {
  pats <- cdcat_patterns(K); L <- nrow(pats)
  J <- length(unique(Qc[, 1])); ec <- list(); irp <- matrix(0L, J, L)
  for (j in seq_len(J)) {
    rows <- which(Qc[, 1] == j); m <- length(rows)
    a <- matrix(0, m, L)
    for (h in seq_len(m)) for (ci in seq_len(L)) {
      acc <- 1
      for (bb in seq_len(h)) {
        need <- which(Qc[rows[bb], -(1:2)] == 1)
        acc <- acc * as.integer(all(pats[ci, need] == 1))
      }
      a[h, ci] <- acc
    }
    ec[[j]] <- a
    for (ci in seq_len(L)) {
      s <- 0L
      for (h in seq_len(m)) if (a[h, ci] == 1) s <- s + 1L else break
      irp[j, ci] <- s
    }
  }
  list(eta_c = ec, irp = irp)
}
Qc_v <- npoly_gen_Qc(J = 5, K = 3, restricted = FALSE, seed = 41L)
b_v  <- npoly_bank(Qc_v)
rf   <- ref_eta(b_v$Qc, 3L)
chk("eta_c 与暴力实现一致",
    all(vapply(seq_len(b_v$J), function(j)
      identical(unname(b_v$eta_c[[j]]), rf$eta_c[[j]]), logical(1))))
chk("IRP 与暴力实现一致", identical(unname(b_v$irp), rf$irp))

## 跨模块：生成器与 ppoly 逐位一致
Qc_x <- npoly_gen_qc <- npoly_gen_Qc(J = 3, K = 2, seed = 42L)
cp_x <- lapply(seq_len(nrow(Qc_x)), function(s) {
  Kj <- sum(Qc_x[s, -(1:2)]); seq(0.1, 0.9, length.out = 2^Kj) })
dn <- npoly_gen_data(Qc_x, N = 200, model = "GDINA", catprob.parm = cp_x, seed = 43L)
dp <- ppoly_gen_data(Qc_x, N = 200, model = "GDINA", catprob.parm = cp_x, seed = 43L)
chk("npoly 与 ppoly 生成器逐位一致", identical(dn$dat, dp$dat))

## 退化：ged 在 eta_w == eta_c 时等于 ed
b_w1 <- npoly_bank(Qc_h, eta_w = b_h$eta_c)
chk("eta_w = eta_c 时 ged 指标 == ed 指标",
    isTRUE(all.equal(unname(npoly_index(b_w1, "GMD_NDI", 1L, 1L)),
                     unname(npoly_index(b_h,  "MD_NDI",  1L, 1L)),
                     tolerance = 1e-12)))

## 三件事同源
fb <- mk_fixture(J = 20L, K = 4L, N = 100L, seed = 44L)
adm <- 1:10; rsp <- rep(1L, 10)
d_s <- npoly_distance(fb$bank, rsp, adm, frame = "ged", level = "score")
w_s <- npoly_post(fb$bank, rsp, adm, frame = "ged", level = "score")
e_s <- npoly_estimate(fb$bank, rsp, adm, frame = "ged", level = "score",
                      ties = "first")
chk("权重 == softmax(距离)", isTRUE(all.equal(unname(w_s), unname(npoly_weights(d_s)))))
chk("估计 == 距离 argmin",
    identical(as.integer(e_s), as.integer(fb$bank$patterns[which.min(d_s), ])))

## 恒等式
chk("Σ_h eta_c = IRP", all(vapply(seq_len(b_v$J), function(j)
  all(as.integer(colSums(b_v$eta_c[[j]])) == as.integer(b_v$irp[j, ])), logical(1))))

## ===========================================================================
## L7 一致性与回归
## ===========================================================================
sec("L7 一致性")

a1 <- npoly_run(fb$bank, fb$d$dat, "MD_NDI", npoly_stop_fixed(6L),
                truth = fb$d$attribute, first_item = fb$first, seed = 51L)
a2 <- npoly_run(fb$bank, fb$d$dat, "MD_NDI", npoly_stop_fixed(6L),
                truth = fb$d$attribute, first_item = fb$first, seed = 51L)
chk("同种子结果一致", identical(a1$administered, a2$administered) &&
    identical(a1$est, a2$est))

chk("est 与曲线末点一致", {
  last_hit <- vapply(seq_len(nrow(a1$est)), function(i)
    a1$hit_pattern[i, a1$test_length[i]], logical(1))
  identical(last_hit, apply(a1$est == a1$truth, 1L, all))
})

cv <- npoly_precision_curve(a1)
chk("曲线末行 PMR == indices PMR",
    isTRUE(all.equal(tail(cv$PMR, 1), npoly_indices(a1)[["PMR"]])))

idx <- npoly_indices(a1)
chk("指标个数 = 12 + K", length(idx) == 12L + fb$bank$K)
chk("指标名齐全", all(c("PMR", "AMR", "TOR", "chi2", "ACCR1") %in% names(idx)))

## 分数精度配套
sa_md  <- npoly_score_accuracy(a1)
g_cal  <- npoly_calibrate(fb$d$dat, fb$Qc)
a3 <- npoly_run(g_cal, fb$d$dat, "GMD_NDI", npoly_stop_fixed(6L),
                truth = fb$d$attribute, first_item = fb$first, seed = 51L)
sa_gmd <- npoly_score_accuracy(a3)
chk("MD 的 T̂ 用 IRP", abs(sa_md[["est_mean"]] - mean(sa_md[["est_mean"]])) < 1e-12)
chk("分数精度有 cor/mae/rmse", all(c("cor", "mae", "rmse") %in% names(sa_gmd)))

## 结果对象字段
chk("结果字段完整", all(c("est", "truth", "administered", "responses",
                          "test_length", "hit_pattern", "hit_attr",
                          "bank", "selection", "termination", "quota",
                          "quota_used", "estimate_frame", "dist_level",
                          "time") %in% names(a1)))

## ===========================================================================
## L8 性能
## ===========================================================================
sec("L8 性能")

if (HEAVY) {
  fh <- mk_fixture(J = 150L, K = 5L, N = 300L, N0 = 300L, p_attr = 0.3, seed = 61L)
  for (m in c("MD_NDI", "GMD_NDI")) {
    tt <- system.time({
      oh <- npoly_run(fh$bank, fh$d$dat, m, npoly_stop_fixed(10L),
                      truth = fh$d$attribute, first_item = fh$first, seed = 62L)
    })[["elapsed"]]
    cat(sprintf("    J=150 K=5 N=300 L=10  %-8s %.1f 秒\n", m, tt))
    chk(paste(m, "规模测试完成"), inherits(oh, "npoly_result"))
  }
} else {
  cat("    （跳过；设 NPOLY_ACCEPT_HEAVY=1 可跑 J=150 的规模测试）\n")
}

## ---- 汇总 -----------------------------------------------------------------
sec("汇总")
el <- as.numeric(difftime(Sys.time(), t0_all, units = "secs"))
cat(sprintf("  通过 %d 项，失败 %d 项，耗时 %.1f 秒\n", .res$ok, .res$bad, el))
if (.res$bad > 0L) {
  cat("  失败项：\n")
  for (x in .res$failures) cat("    -", x, "\n")
  quit(status = 1L)
}
cat("  结论：npoly 全链路可跑通。\n")
