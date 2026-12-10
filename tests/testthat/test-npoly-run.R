## 主循环、配额、指标、曲线 / main loop, quota, indices, curve

## 一个共享的小题库与数据（K=3、30 题、2/3/4 类别混排）
npoly_run_fixture <- function(N = 120L, seed = 1L) {
  Qc <- npoly_gen_Qc(J = 30, K = 3, seed = seed,
                     n_categories = c("2" = 10, "3" = 12, "4" = 8))
  d  <- npoly_gen_data(Qc, N = N, model = "DINA", gs.parm = c(0.15, 0.15), seed = seed + 1L)
  list(Qc = Qc, d = d, bank = npoly_bank(Qc))
}

test_that("跑完一个定长条件", {
  f <- npoly_run_fixture()
  out <- npoly_run(f$bank, f$d$dat, selection = "MD_NDI",
                   termination = npoly_stop_fixed(8L),
                   truth = f$d$attribute, seed = 3)
  expect_s3_class(out, "npoly_result")
  expect_equal(dim(out$est), c(120L, 3L))
  expect_true(all(out$test_length == 8L))
  expect_true(all(out$est %in% c(0L, 1L)))
  expect_gte(out$time, 0)
})

test_that("配额：每人的构成恰好等于配额", {
  f <- npoly_run_fixture()
  q <- c("2" = 3, "3" = 4, "4" = 3)
  out <- npoly_run(f$bank, f$d$dat, selection = "MD_NDI",
                   termination = npoly_stop_fixed(sum(q)),
                   quota = q, truth = f$d$attribute, seed = 4)
  expect_true(all(out$test_length == sum(q)))
  expect_equal(dim(out$quota_used), c(120L, 3L))
  expect_true(all(apply(out$quota_used, 1L,
                        function(r) all(r == as.integer(q)))))
})

test_that("不带配额时 quota_used 为 NULL", {
  f <- npoly_run_fixture(N = 40L)
  out <- npoly_run(f$bank, f$d$dat, termination = npoly_stop_fixed(6L), seed = 5)
  expect_null(out$quota)
  expect_null(out$quota_used)
})

test_that("配额的三类报错", {
  f <- npoly_run_fixture(N = 40L)
  ## 和 != 定长
  expect_error(npoly_run(f$bank, f$d$dat, termination = npoly_stop_fixed(10L),
                         quota = c("2" = 4, "3" = 4)), "must equal the fixed length")
  ## 超过题库该类题数
  expect_error(npoly_run(f$bank, f$d$dat, termination = npoly_stop_fixed(20L),
                         quota = c("2" = 11, "3" = 9)), "exceeds the number of such items")
  ## 题库里没有的类别数
  expect_error(npoly_run(f$bank, f$d$dat, termination = npoly_stop_fixed(6L),
                         quota = c("6" = 6)), "has no items with")
  ## 非定长
  expect_error(npoly_run(f$bank, f$d$dat, termination = npoly_stop_mdrm(),
                         quota = c("2" = 3, "3" = 3)), "only for fixed-length tests")
})

test_that("同一种子结果可复现", {
  f <- npoly_run_fixture(N = 40L)
  a <- npoly_run(f$bank, f$d$dat, termination = npoly_stop_fixed(5L), seed = 7)
  b <- npoly_run(f$bank, f$d$dat, termination = npoly_stop_fixed(5L), seed = 7)
  expect_identical(a$administered, b$administered)
  expect_identical(a$est, b$est)
})

test_that("首题固定", {
  f <- npoly_run_fixture(N = 30L)
  out <- npoly_run(f$bank, f$d$dat, termination = npoly_stop_fixed(4L),
                   first_item = rep(3L, 30L), seed = 8)
  expect_true(all(vapply(out$administered, function(x) x[1], integer(1)) == 3L))
})

test_that("同一被试不重复施测", {
  f <- npoly_run_fixture(N = 30L)
  out <- npoly_run(f$bank, f$d$dat, termination = npoly_stop_fixed(8L), seed = 9)
  expect_true(all(vapply(out$administered, anyDuplicated, integer(1)) == 0L))
})

test_that("指标个数 = 12 + K", {
  f <- npoly_run_fixture(N = 60L)
  out <- npoly_run(f$bank, f$d$dat, termination = npoly_stop_fixed(6L),
                   truth = f$d$attribute, seed = 10)
  idx <- npoly_indices(out)
  expect_length(idx, 12L + 3L)
  expect_true(all(c("n", "items", "test_length_mean", "test_length_sd",
                    "exposure_max", "exposure_mean", "over_02",
                    "unused_items", "TOR", "chi2", "PMR", "AMR",
                    "ACCR1", "ACCR2", "ACCR3") %in% names(idx)))
  ## 没有 truth 时只有 10 个
  out2 <- npoly_run(f$bank, f$d$dat, termination = npoly_stop_fixed(6L), seed = 10)
  expect_length(npoly_indices(out2), 10L)
})

test_that("MD-NDI 优于 random（这个题库上）", {
  f <- npoly_run_fixture(N = 200L)
  a <- npoly_run(f$bank, f$d$dat, selection = "MD_NDI",
                 termination = npoly_stop_fixed(8L), truth = f$d$attribute,
                 seed = 11)
  b <- npoly_run(f$bank, f$d$dat, selection = "RANDOM",
                 termination = npoly_stop_fixed(8L), truth = f$d$attribute,
                 seed = 11)
  expect_gt(npoly_indices(a)[["PMR"]], npoly_indices(b)[["PMR"]])
})

test_that("精度曲线", {
  f <- npoly_run_fixture(N = 60L)
  out <- npoly_run(f$bank, f$d$dat, termination = npoly_stop_fixed(6L),
                   truth = f$d$attribute, seed = 12)
  cv <- npoly_precision_curve(out)
  expect_equal(nrow(cv), 6L)
  expect_true(all(cv$n_at_length == 60L))
  expect_equal(cv$n_end, c(0L, 0L, 0L, 0L, 0L, 60L))
})

test_that("分数精度：MD 用 IRP、GMD 用 esc", {
  f <- npoly_run_fixture(N = 80L)
  out <- npoly_run(f$bank, f$d$dat, selection = "MD_NDI",
                   termination = npoly_stop_fixed(6L),
                   truth = f$d$attribute, seed = 13)
  sa <- npoly_score_accuracy(out)
  expect_equal(unname(sa[["n"]]), 80)
  expect_true(sa[["cor"]] <= 1 + 1e-12)

  ## GMD 需要先标定
  expect_error(npoly_run(f$bank, f$d$dat, selection = "GMD_NDI",
                         termination = npoly_stop_fixed(6L), seed = 14),
               "requires a calibrated")
  cal <- npoly_calibrate(f$d$dat, f$Qc)
  out2 <- npoly_run(cal, f$d$dat, selection = "GMD_NDI",
                    termination = npoly_stop_fixed(6L),
                    truth = f$d$attribute, seed = 14)
  sa2 <- npoly_score_accuracy(out2)
  expect_true(sa2[["cor"]] <= 1 + 1e-12)
})

test_that("print / summary", {
  f <- npoly_run_fixture(N = 30L)
  out <- npoly_run(f$bank, f$d$dat, termination = npoly_stop_fixed(5L),
                   truth = f$d$attribute, seed = 15)
  expect_output(print(out), "<npoly_result>")
  s <- summary(out)
  expect_s3_class(s, "summary.npoly_result")
  expect_output(print(s), "PMR")
})

test_that("作答与题库不匹配要报错", {
  f <- npoly_run_fixture(N = 20L)
  expect_error(npoly_run(f$bank, f$d$dat[, 1:3]), "columns")
  bad <- f$d$dat; bad[1, 1] <- 99L
  expect_error(npoly_run(f$bank, bad), "above its maximum score")
  expect_error(npoly_run(f$bank, f$d$dat, selection = "SHE"), "Unknown")
  expect_error(npoly_run(f$bank, f$d$dat, termination = list()), "npoly_stop")
})

test_that("curve = FALSE 时不记录逐题命中", {
  f <- npoly_run_fixture(N = 20L)
  out <- npoly_run(f$bank, f$d$dat, termination = npoly_stop_fixed(4L),
                   truth = f$d$attribute, seed = 16, curve = FALSE)
  expect_null(out$hit_pattern)
  expect_error(npoly_precision_curve(out), "curve")
})

test_that("est 必须与精度曲线的末点一致", {
  f <- npoly_run_fixture(N = 40L)
  out <- npoly_run(f$bank, f$d$dat, termination = npoly_stop_fixed(6L),
                   truth = f$d$attribute, seed = 81)
  last_hit <- vapply(seq_len(nrow(out$est)), function(i)
    out$hit_pattern[i, out$test_length[i]], logical(1))
  est_hit <- apply(out$est == out$truth, 1L, all)
  expect_identical(last_hit, est_hit)
  ## 与 indices / 曲线的末行也对得上
  cv <- npoly_precision_curve(out)
  expect_equal(tail(cv$PMR, 1), npoly_indices(out)[["PMR"]])
})

test_that("first_item 越界要报错", {
  f <- npoly_run_fixture(N = 20L)
  expect_error(npoly_run(f$bank, f$d$dat, termination = npoly_stop_fixed(4L),
                         first_item = rep(999L, 20L)), "must lie within")
  expect_error(npoly_run(f$bank, f$d$dat, termination = npoly_stop_fixed(4L),
                         first_item = rep(0L, 20L)), "must lie within")
})

test_that("首题不在配额覆盖的类别里要报错", {
  Qc <- npoly_gen_Qc(J = 20, K = 4, seed = 82, n_categories = c("2" = 10, "3" = 10))
  bank <- npoly_bank(Qc)
  d <- npoly_gen_data(Qc, N = 20, model = "DINA", gs.parm = c(0.15, 0.15), seed = 83)
  ## 配额只覆盖 3 类别，首题却是 2 类别（第 1 题）
  expect_error(npoly_run(bank, d$dat, termination = npoly_stop_fixed(6L),
                         quota = c("3" = 6), first_item = rep(1L, 20)),
               "not covered by")
  ## 两类都在配额里就没问题
  out <- npoly_run(bank, d$dat, termination = npoly_stop_fixed(8L),
                   quota = c("2" = 4, "3" = 4), first_item = rep(1L, 20), seed = 84)
  expect_true(all(out$test_length == 8L))
})
test_that("分类参照与选题方法解耦（seq-GNPED 式 15）", {
  f <- npoly_run_fixture(N = 60L)
  set.seed(91); fi <- sample.int(f$bank$J, 60L, replace = TRUE)

  ## 未标定 -> auto 退回 md
  o1 <- npoly_run(f$bank, f$d$dat, "MD_NDI", npoly_stop_fixed(6L),
                  truth = f$d$attribute, first_item = fi, seed = 92)
  expect_identical(o1$estimate_frame, "ed")

  ## 标定后 -> auto 用 gmd，即使选题是 MD_NDI
  cal <- npoly_calibrate(f$d$dat, f$Qc)
  o2 <- npoly_run(cal, f$d$dat, "MD_NDI", npoly_stop_fixed(6L),
                  truth = f$d$attribute, first_item = fi, seed = 92)
  expect_identical(o2$estimate_frame, "ged")

  ## 也可以强制回 md
  o3 <- npoly_run(cal, f$d$dat, "MD_NDI", npoly_stop_fixed(6L),
                  truth = f$d$attribute, first_item = fi, seed = 92,
                  estimate_frame = "ed")
  expect_identical(o3$estimate_frame, "ed")

  ## 未标定却强制 gmd -> 报错
  expect_error(npoly_run(f$bank, f$d$dat, "MD_NDI", npoly_stop_fixed(5L),
                         estimate_frame = "ged"), "eta_w")
})
test_that("npoly_run 的 dist_level 同时控制三件事", {
  f <- npoly_run_fixture(N = 40L)
  set.seed(113); fi <- sample.int(f$bank$J, 40L, replace = TRUE)
  cal <- npoly_calibrate(f$d$dat, f$Qc)
  o <- npoly_run(cal, f$d$dat, "GMD_NDI", npoly_stop_fixed(6L),
                 truth = f$d$attribute, first_item = fi, seed = 114,
                 dist_level = "category")
  expect_identical(o$dist_level, "category")
  expect_identical(o$estimate_frame, "ged")
})

test_that("as.data.frame.npoly_result", {
  f <- npoly_run_fixture(N = 30L)
  out <- npoly_run(f$bank, f$d$dat, "MD_NDI", npoly_stop_fixed(5L),
                   truth = f$d$attribute, seed = 131L)
  df <- as.data.frame(out)
  expect_s3_class(df, "data.frame")
  expect_equal(nrow(df), 30L)
  expect_true(all(c("id", "test_length", "pattern", "true_pattern",
                    "correct", "est_A1", "selection", "estimate_frame",
                    "dist_level") %in% names(df)))
  ## correct 的比例应等于 PMR
  expect_equal(mean(df$correct), npoly_indices(out)[["PMR"]])
  ## pattern 与 est 对得上
  expect_identical(df$pattern[1],
                   paste0(out$est[1, ], collapse = ""))

  ## 无 truth 时没有 true_pattern / correct
  out2 <- npoly_run(f$bank, f$d$dat, "MD_NDI", npoly_stop_fixed(4L), seed = 132L)
  df2 <- as.data.frame(out2)
  expect_false("true_pattern" %in% names(df2))
  expect_false("correct" %in% names(df2))
})
test_that("有配额时随机首题只从配额覆盖的类别里抽（npoly）", {
  Qc <- npoly_gen_Qc(J = 30, K = 5, p_attr = 0.5, seed = 251,
                     n_categories = c("2" = 10, "3" = 10, "4" = 10))
  cp <- lapply(seq_len(nrow(Qc)), function(s) {
    Kj <- sum(Qc[s, -(1:2)]); seq(0.1, 0.9, length.out = 2^Kj)
  })
  b <- npoly_bank(Qc)
  d <- npoly_gen_data(Qc, N = 40, model = "GDINA", catprob.parm = cp, seed = 252)
  cat_of <- b$max_score + 1L

  out <- npoly_run(b, d$dat, "MD_NDI", npoly_stop_fixed(4L),
                   quota = c("3" = 4), seed = 253)
  first_cls <- vapply(out$administered, function(a) cat_of[a[1]], integer(1))
  expect_true(all(first_cls == 3L))
  expect_true(all(apply(out$quota_used, 1L, function(r) all(r == 4L))))
})
test_that("结果对象不带标定副产品 weights", {
  Qc <- npoly_gen_Qc(J = 8, K = 3, p_attr = 0.5, seed = 311,
                     n_categories = c("3" = 8))
  cp <- lapply(seq_len(nrow(Qc)), function(s) {
    Kj <- sum(Qc[s, -(1:2)]); seq(0.1, 0.9, length.out = 2^Kj)
  })
  d  <- npoly_gen_data(Qc, N = 200, model = "GDINA", catprob.parm = cp, seed = 312)
  bc <- npoly_calibrate(d$dat, Qc)
  expect_false(is.null(bc$weights))          # 原题库有

  o <- npoly_run(bc, d$dat, "GMD_NDI", npoly_stop_fixed(5L),
                 truth = d$attribute, seed = 313)
  expect_null(o$bank$weights)                # 结果里的副本没有
  expect_true(is.null(bc$weights) == FALSE)  # 原对象不受影响
  ## 结果里的题库仍可用
  expect_s3_class(npoly_bank_details(o$bank), "data.frame")
  expect_true(is.finite(npoly_indices(o)[["PMR"]]))
})