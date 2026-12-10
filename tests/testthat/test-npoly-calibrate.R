## seq-GNPED 的权重标定 / weight calibration

## 自带的 seq-DINA 生成器（不调用其它模块）
npoly_gen_seq_dina <- function(Qc, N, g = 0.15, s = 0.15, seed = 1) {
  set.seed(seed)
  K <- ncol(Qc) - 2L
  J <- length(unique(Qc[, 1L]))
  pats <- cdcat_patterns(K)
  alpha <- pats[sample.int(nrow(pats), N, replace = TRUE), , drop = FALSE]
  dat <- matrix(0L, N, J)
  for (j in seq_len(J)) {
    rows <- which(Qc[, 1L] == j)
    for (i in seq_len(N)) {
      b <- 0L
      for (h in rows) {
        need <- which(Qc[h, -(1:2)] == 1)
        p <- if (all(alpha[i, need] == 1L)) 1 - s else g
        if (stats::runif(1) < p) b <- b + 1L else break
      }
      dat[i, j] <- b
    }
  }
  list(dat = dat, attribute = alpha)
}

## K=3、4 题、每题 3 类别（2 步）；题 1/2 单属性，题 3/4 含多属性步
npoly_cal_qc <- function() {
  rbind(c(1, 1, 1, 0, 0), c(1, 2, 0, 1, 0),
        c(2, 1, 0, 1, 0), c(2, 2, 1, 0, 0),
        c(3, 1, 0, 0, 1), c(3, 2, 1, 0, 1),
        c(4, 1, 1, 1, 0), c(4, 2, 0, 1, 0))
}

test_that("标定能收敛，权重在 [0,1] 内", {
  Qc <- npoly_cal_qc()
  d <- npoly_gen_seq_dina(Qc, N = 300, seed = 3)
  bank <- npoly_calibrate(d$dat, Qc)
  cal <- bank$calibration
  expect_true(cal$converged)
  expect_lte(cal$iterations, 50L)
  expect_true(all(cal$change >= 0))
  allw <- unlist(bank$weights)
  expect_true(all(allw >= 0 & allw <= 1))
  expect_true(all(is.finite(allw)))
})

test_that("eta_w 落在 [0,1] 且不超出 eta_c / eta_d 的凸包", {
  Qc <- npoly_cal_qc()
  d <- npoly_gen_seq_dina(Qc, N = 300, seed = 4)
  bank <- npoly_calibrate(d$dat, Qc)
  for (j in seq_len(bank$J)) {
    expect_true(all(bank$eta_w[[j]] >= -1e-12))
    expect_true(all(bank$eta_w[[j]] <= 1 + 1e-12))
    expect_true(all(bank$eta_w[[j]] >= bank$eta_c[[j]] - 1e-12))
    expect_true(all(bank$eta_w[[j]] <= bank$eta_d[[j]] + 1e-12))
  }
})

test_that("单属性步的 eta_w 必然等于 eta_c", {
  Qc <- npoly_cal_qc()
  d <- npoly_gen_seq_dina(Qc, N = 300, seed = 5)
  bank <- npoly_calibrate(d$dat, Qc)
  ## 题 1、题 2 的每一步都只测一个属性：
  ## 单属性时 eta_c = eta_d，所以 w 取任意值都不改变 eta_w
  for (j in 1:2) {
    expect_equal(unname(bank$eta_w[[j]]), unname(bank$eta_c[[j]]),
                 tolerance = 1e-12)
  }
})

test_that("多属性步上 eta_w 可以偏离 eta_c", {
  Qc <- npoly_cal_qc()
  d <- npoly_gen_seq_dina(Qc, N = 400, seed = 6)
  bank <- npoly_calibrate(d$dat, Qc)
  ## 题 3、题 4 有含两个属性的步，至少一处应偏离
  dev <- max(abs(unlist(bank$eta_w[3:4]) - unlist(bank$eta_c[3:4])))
  expect_gt(dev, 1e-6)
})

test_that("标定后 GMD-NDI 可用且与 MD-NDI 有差别", {
  Qc <- npoly_cal_qc()
  d <- npoly_gen_seq_dina(Qc, N = 400, seed = 7)
  bank <- npoly_calibrate(d$dat, Qc)
  expect_false(is.null(bank$esc))
  sg <- npoly_index(bank, "GMD_NDI", 1L, 1L)
  sm <- npoly_index(bank, "MD_NDI", 1L, 1L)
  expect_true(all(is.finite(sg[-1])))
  ## 已答的第 1 题是 -Inf，-Inf − (-Inf) = NaN，所以只比未答的题
  expect_gt(max(abs(sg[-1] - sm[-1])), 1e-8)
})

test_that("完美数据（g = s = 0）下标定接近纯合取", {
  Qc <- npoly_cal_qc()
  d <- npoly_gen_seq_dina(Qc, N = 200, g = 0, s = 0, seed = 8)
  bank <- npoly_calibrate(d$dat, Qc)
  ## 没有猜测/失误时，理想反应就是完美预言，w 应接近 1
  expect_gt(bank$calibration$mean_w, 0.9)
})

test_that("分类结果与真值的模式一致率不低", {
  Qc <- npoly_cal_qc()
  d <- npoly_gen_seq_dina(Qc, N = 400, seed = 9)
  bank <- npoly_calibrate(d$dat, Qc)
  pats <- cdcat_patterns(3L)
  key  <- apply(pats, 1L, paste0, collapse = "")
  true_key <- apply(d$attribute, 1L, paste0, collapse = "")
  true_idx <- match(true_key, key)
  expect_gt(mean(bank$calibration$est == true_idx), 0.5)
})

test_that("calibration 元信息的字段齐全", {
  Qc <- npoly_cal_qc()
  d <- npoly_gen_seq_dina(Qc, N = 100, seed = 10)
  bank <- npoly_calibrate(d$dat, Qc)
  cal <- bank$calibration
  expect_true(all(c("n", "iterations", "change", "converged", "n_weights",
                    "at_one", "at_zero", "in_between", "mean_w", "est") %in%
                  names(cal)))
  expect_equal(cal$n, 100L)
  expect_equal(length(cal$est), 100L)
})

test_that("报错路径", {
  Qc <- npoly_cal_qc()
  d <- npoly_gen_seq_dina(Qc, N = 50, seed = 11)
  ## 列数不对
  expect_error(npoly_calibrate(d$dat[, 1:2], Qc), "columns")
  ## 超过最高分
  bad <- d$dat; bad[1, 1] <- 99L
  expect_error(npoly_calibrate(bad, Qc), "above its maximum score")
  ## NA
  bad2 <- d$dat; bad2[1, 1] <- NA_integer_
  expect_error(npoly_calibrate(bad2, Qc), "NA")
  ## 被试太少（1 人）
  expect_error(npoly_calibrate(d$dat[1, , drop = FALSE], Qc),
               "at least 2 examinees")
})

test_that("verbose = 1 会打印迭代信息", {
  Qc <- npoly_cal_qc()
  d <- npoly_gen_seq_dina(Qc, N = 100, seed = 12)
  expect_output(npoly_calibrate(d$dat, Qc, verbose = 1), "Iteration")
})

test_that("max_iter 限制生效", {
  Qc <- npoly_cal_qc()
  d <- npoly_gen_seq_dina(Qc, N = 200, seed = 13)
  bank <- npoly_calibrate(d$dat, Qc, epsilon = 0, max_iter = 1L)
  expect_equal(bank$calibration$iterations, 1L)
})

test_that("未收敛时给出 warning，收敛时不给", {
  Qc <- npoly_gen_Qc(J = 10, K = 4, p_attr = 0.5, seed = 301,
                     n_categories = c("2" = 4, "3" = 3, "4" = 3))
  cp <- lapply(seq_len(nrow(Qc)), function(s) {
    Kj <- sum(Qc[s, -(1:2)]); seq(0.1, 0.9, length.out = 2^Kj)
  })
  d <- npoly_gen_data(Qc, N = 300, model = "GDINA", catprob.parm = cp, seed = 302)

  ## max_iter = 1 必然不收敛 -> warning
  expect_warning(npoly_calibrate(d$dat, Qc, max_iter = 1L), "did not converge")

  ## 默认参数应收敛 -> 无 warning
  expect_no_warning(npoly_calibrate(d$dat, Qc))

  ## converged 标记与警告一致
  b1 <- suppressWarnings(npoly_calibrate(d$dat, Qc, max_iter = 1L))
  expect_false(b1$calibration$converged)
  expect_true(npoly_calibrate(d$dat, Qc)$calibration$converged)
})