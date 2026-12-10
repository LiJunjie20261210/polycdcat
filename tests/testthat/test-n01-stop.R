## 终止规则 / termination rules

make_bank2 <- function() n01_bank(rbind(c(1, 0), c(0, 1), c(1, 1)))

test_that("定长终止", {
  s <- n01_stop_fixed(5)
  expect_s3_class(s, "n01_stop")
  bank <- make_bank2()
  expect_false(n01_should_stop(s, bank, rep(1, 4), 1:4))
  expect_true(n01_should_stop(s, bank, rep(1, 5), 1:5))
  expect_error(n01_stop_fixed(0), ">= 1")
})

test_that("n01_shares() 给三个指标", {
  bank <- make_bank2()
  sh <- n01_shares(bank, c(1, 1), 1:2)
  expect_named(sh, c("first", "second", "ndbi"))
  expect_true(sh[["first"]] >= sh[["second"]])
  expect_true(sh[["first"]] <= 1 && sh[["first"]] > 0)
  ## 没有作答时权重均匀：first = second = 1/4
  sh0 <- n01_shares(bank, numeric(0), integer(0))
  expect_equal(unname(sh0[["first"]]), 0.25)
  expect_equal(unname(sh0[["second"]]), 0.25)
})

test_that("NDBI 是剩余题里最大的 p(1−p)", {
  bank <- make_bank2()
  sh <- n01_shares(bank, c(1, 1), 1:2)
  d <- n01_distance(bank, c(1, 1), 1:2)
  w <- exp(min(d) - d); w <- w / sum(w)
  p <- as.numeric(bank$irp %*% w)
  expect_equal(unname(sh[["ndbi"]]), max(p * (1 - p)))
})

test_that("MDRM：最大距离比例达标就停", {
  bank <- make_bank2()
  ## 全答对 -> 权重集中 -> d_1st 很大
  sh <- n01_shares(bank, c(1, 1), 1:2)
  s_lo <- n01_stop_mdrm(t1 = 0.01)
  s_hi <- n01_stop_mdrm(t1 = 0.999)
  expect_true(n01_should_stop(s_lo, bank, c(1, 1), 1:2))
  expect_false(n01_should_stop(s_hi, bank, c(1, 1), 1:2))
  expect_true(sh[["first"]] > 0.01)
})

test_that("DRDSM：t2 = 1 时与 MDRM 完全一致", {
  bank <- make_bank2()
  resp <- c(1, 1); adm <- 1:2
  for (t1 in c(0.2, 0.6, 0.9)) {
    a <- n01_should_stop(n01_stop_mdrm(t1), bank, resp, adm)
    b <- n01_should_stop(n01_stop_drdsm(t1, 1), bank, resp, adm)
    expect_identical(a, b, info = paste("t1 =", t1))
  }
})

test_that("DRDSM 的第二条判据真的起作用", {
  bank <- make_bank2()
  resp <- c(0, 0); adm <- 1:2      # 全答错 -> 权重集中在 00
  sh <- n01_shares(bank, resp, adm)
  ## 用刚好卡在 second 两侧的 t2
  s_ok <- n01_stop_drdsm(t1 = 0.01, t2 = sh[["second"]] + 1e-9)
  s_no <- n01_stop_drdsm(t1 = 0.01, t2 = sh[["second"]] - 1e-9)
  expect_true(n01_should_stop(s_ok, bank, resp, adm))
  expect_false(n01_should_stop(s_no, bank, resp, adm))
})

test_that("NDBI 规则：t1 = 0 时退化为纯 NDBI", {
  bank <- make_bank2()
  resp <- c(1, 1); adm <- 1:2
  sh <- n01_shares(bank, resp, adm)
  s_ok <- n01_stop_ndbi(0, sh[["ndbi"]] + 1e-9)
  s_no <- n01_stop_ndbi(0, sh[["ndbi"]] - 1e-9)
  expect_true(n01_should_stop(s_ok, bank, resp, adm))
  expect_false(n01_should_stop(s_no, bank, resp, adm))
})

test_that("max_length 优先，且没有作答时不判停", {
  bank <- make_bank2()
  s <- n01_stop_mdrm(0.999, max_length = 3)
  expect_false(n01_should_stop(s, bank, numeric(0), integer(0), 0L))
  expect_true(n01_should_stop(s, bank, c(1, 1, 1), 1:3, 3L))
})

test_that("参数校验与 print", {
  expect_error(n01_stop_mdrm(1.5), "t1")
  expect_error(n01_stop_drdsm(0.8, -0.1), "t2")
  expect_error(n01_should_stop(list(), make_bank2(), 1, 1), "n01_stop")
  expect_output(print(n01_stop_fixed(10)), "Fixed")
  expect_output(print(n01_stop_mdrm()), "MDRM")
  expect_output(print(n01_stop_drdsm()), "DRDSM")
  expect_output(print(n01_stop_ndbi()), "NDBI")
})
