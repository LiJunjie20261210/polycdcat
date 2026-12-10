## 终止规则 / termination rules

test_that("四条规则的默认值与 ppoly / n01 一致", {
  f <- npoly_stop_fixed()
  expect_equal(f$length, 20L)
  m <- npoly_stop_mdrm()
  expect_equal(c(m$t1, m$max_length), c(0.8, 30L))
  d <- npoly_stop_drdsm()
  expect_equal(c(d$t1, d$t2, d$max_length), c(0.8, 0.1, 30L))
  n <- npoly_stop_ndbi()
  expect_equal(c(n$tau, n$min_weight, n$max_length), c(0.2, 0.5, 30L))
})

test_that("参数校验", {
  expect_error(npoly_stop_fixed(0), "positive integer")
  expect_error(npoly_stop_mdrm(1.5), "must lie in")
  expect_error(npoly_stop_drdsm(0.8, -0.1), "must lie in")
  expect_error(npoly_stop_ndbi("a"), "must lie in")
})

test_that("定长：答满就停", {
  bank <- npoly_bank(npoly_toy_qc <- rbind(c(1, 1, 1, 0), c(1, 2, 0, 1),
                                           c(2, 1, 0, 1), c(2, 2, 1, 1)))
  st <- npoly_stop_fixed(2)
  expect_false(npoly_should_stop(st, bank, 1L, 1L))
  expect_true(npoly_should_stop(st, bank, c(1L, 0L), 1:2))
})

test_that("动态规则：到达上限必停", {
  bank <- npoly_bank(rbind(c(1, 1, 1, 0), c(1, 2, 0, 1),
                           c(2, 1, 0, 1), c(2, 2, 1, 1)))
  for (st in list(npoly_stop_mdrm(0.99, max_length = 2),
                  npoly_stop_drdsm(0.99, 0.01, max_length = 2),
                  npoly_stop_ndbi(0.001, 0.99, max_length = 2))) {
    expect_true(npoly_should_stop(st, bank, c(1L, 0L), 1:2))
  }
})

test_that("npoly_shares 的三个分量", {
  bank <- npoly_bank(rbind(c(1, 1, 1, 0), c(1, 2, 0, 1),
                           c(2, 1, 0, 1), c(2, 2, 1, 1)))
  w <- npoly_post(bank, 1L, 1L)
  sh <- npoly_shares(bank, 1L, 1L)
  srt <- sort(unname(w), decreasing = TRUE)
  expect_equal(unname(sh[["first"]]), srt[1])
  expect_equal(unname(sh[["second"]]), srt[2])
  ## NDBI = max_j p_j(1-p_j)，p_j = Σ_c w_c · 1{IRP >= 1}
  p2 <- sum(w * bank$eta_c[[2]][1, ])
  expect_equal(unname(sh[["ndbi"]]), p2 * (1 - p2))
})

test_that("全部答完时 NDBI 为 0", {
  bank <- npoly_bank(rbind(c(1, 1, 1, 0), c(1, 2, 0, 1),
                           c(2, 1, 0, 1), c(2, 2, 1, 1)))
  sh <- npoly_shares(bank, c(1L, 1L), 1:2)
  expect_equal(unname(sh[["ndbi"]]), 0)
})

test_that("NDBI 的 p_j 与 eta_c 的第一行一致", {
  Qc <- npoly_gen_Qc(J = 5, K = 3, seed = 1)
  bank <- npoly_bank(Qc)
  w <- npoly_post(bank, 1L, 1L)
  ## 手算 p_2
  p_manual <- sum(w * as.numeric(bank$irp[2, ] >= 1))
  p_eta    <- sum(w * bank$eta_c[[2]][1, ])
  expect_equal(p_manual, p_eta)
})

test_that("print 方法", {
  expect_output(print(npoly_stop_fixed(5)), "<npoly_stop>")
  expect_output(print(npoly_stop_mdrm()), "t1")
})

test_that("非 npoly_stop 传给 should_stop 要报错", {
  bank <- npoly_bank(rbind(c(1, 1, 1, 0), c(1, 2, 0, 1)))
  expect_error(npoly_should_stop(list(), bank, 1L, 1L), "npoly_stop")
})
