## 终止规则 / termination rules

test_that("四条终止规则的默认值与 p01 一致", {
  f <- ppoly_stop_fixed()
  expect_equal(f$length, 20L)
  m <- ppoly_stop_mdrm()
  expect_equal(c(m$t1, m$max_length), c(0.8, 30L))
  d <- ppoly_stop_drdsm()
  expect_equal(c(d$t1, d$t2, d$max_length), c(0.8, 0.1, 30L))
  n <- ppoly_stop_ndbi()
  expect_equal(c(n$tau, n$min_weight, n$max_length), c(0.2, 0.5, 30L))
})

test_that("参数校验", {
  expect_error(ppoly_stop_fixed(0), "positive integer")
  expect_error(ppoly_stop_mdrm(1.5), "must be in")
  expect_error(ppoly_stop_drdsm(0.8, -0.1), "must be in")
  expect_error(ppoly_stop_ndbi("a"), "must be in")
})

test_that("定长：答满就停", {
  bank <- ppoly_toy_bank()
  st <- ppoly_stop_fixed(2)
  expect_false(ppoly_should_stop(st, bank, 1L, 1L))
  expect_true(ppoly_should_stop(st, bank, c(1L, 0L), 1:2))
})

test_that("动态规则：到达上限必停", {
  bank <- ppoly_toy_bank()
  for (st in list(ppoly_stop_mdrm(0.99, max_length = 2),
                  ppoly_stop_drdsm(0.99, 0.01, max_length = 2),
                  ppoly_stop_ndbi(0.001, 0.99, max_length = 2))) {
    expect_true(ppoly_should_stop(st, bank, c(1L, 0L), 1:2))
  }
})

test_that("MDRM 随阈值单调", {
  bank <- ppoly_toy_bank()
  resp <- c(2L, 2L); adm <- 1:2
  lo <- ppoly_should_stop(ppoly_stop_mdrm(0.1, max_length = 9), bank, resp, adm)
  hi <- ppoly_should_stop(ppoly_stop_mdrm(0.99, max_length = 9), bank, resp, adm)
  expect_true(lo)
  expect_false(hi)
})

test_that("ppoly_shares() 的三个分量", {
  bank <- ppoly_toy_bank()
  post <- ppoly_post(bank, 2L, 1L)
  sh <- ppoly_shares(bank, 2L, 1L)
  srt <- sort(post, decreasing = TRUE)
  expect_equal(unname(sh[["first"]]), srt[1])
  expect_equal(unname(sh[["second"]]), srt[2])
  ## NDBI = 剩余题 p_j(1-p_j) 的最大值
  p2 <- bank$probs[[2]]
  above <- 1 - p2[1, ]
  pj <- sum(post * above)
  expect_equal(unname(sh[["ndbi"]]), pj * (1 - pj))
})

test_that("三题都答完时 NDBI 为 0", {
  bank <- ppoly_toy_bank()
  sh <- ppoly_shares(bank, c(2L, 2L), 1:2)
  expect_equal(unname(sh[["ndbi"]]), 0)
})

test_that("纯 NDBI：min_weight = 0", {
  bank <- ppoly_toy_bank()
  st <- ppoly_stop_ndbi(0.99, 0, max_length = 9)
  ## tau 很大，NDBI 必然 < tau，所以只要 min_weight 满足就停
  expect_true(ppoly_should_stop(st, bank, 2L, 1L))
})

test_that("print() 认得 ppoly_stop", {
  expect_output(print(ppoly_stop_fixed(5)), "<ppoly_stop>")
  expect_output(print(ppoly_stop_mdrm()), "t1")
})
