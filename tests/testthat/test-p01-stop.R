## 终止规则

test_that("p01_stop_fixed() 与 .p01_should_stop()", {
  s <- p01_stop_fixed(5)
  expect_s3_class(s, "p01_stop")
  expect_identical(s$length, 5L)
  expect_identical(s$max_length, 5L)
  post <- c(0.25, 0.25, 0.25, 0.25)
  expect_false(.p01_should_stop(s, post, 4L))
  expect_true(.p01_should_stop(s, post, 5L))
  expect_error(p01_stop_fixed(0), ">= 1")
  expect_error(p01_stop_fixed(c(1, 2)), "must be a single integer")
})

test_that("p01_stop_dual() 的判据是众数够大且次大够小", {
  s <- p01_stop_dual(se = 0.8, second = 0.1, max_length = 30)
  expect_false(.p01_should_stop(s, c(0.70, 0.05, 0.15, 0.10), 5L))
  expect_false(.p01_should_stop(s, c(0.85, 0.12, 0.02, 0.01), 5L))
  expect_true(.p01_should_stop(s, c(0.88, 0.05, 0.04, 0.03), 5L))
  ## 题量硬上限优先
  expect_true(.p01_should_stop(s, c(0.25, 0.25, 0.25, 0.25), 30L))
  expect_error(p01_stop_dual(se = 1.5), "se")
  expect_error(p01_stop_dual(second = -0.1), "second")
})

test_that("p01_stop_minmax() 只看众数后验", {
  s <- p01_stop_minmax(0.85, max_length = 40)
  expect_false(.p01_should_stop(s, c(0.80, 0.10, 0.05, 0.05), 5L))
  expect_true(.p01_should_stop(s, c(0.86, 0.06, 0.05, 0.03), 5L))
  expect_error(p01_stop_minmax(0), "max_post")
})

test_that("MDRM / DRDSM 用 Boltzmann 权重占比", {
  bank <- bank_k2()
  ## 三道题的作答恰好等于模式 4（11）的理想反应
  ctx <- .p01_ctx(bank, administered = 1:3, responses = c(1L, 1L, 1L), t = 3L)
  s1 <- p01_stop_mdrm(t1 = 0.6, max_length = 30)
  expect_true(.p01_should_stop(s1, rep(0.25, 4), 3L, bank, ctx))
  ## 次大占比为 0，所以 DRDSM 也会停
  s2 <- p01_stop_drdsm(t1 = 0.6, t2 = 0.3, max_length = 30)
  expect_true(.p01_should_stop(s2, rep(0.25, 4), 3L, bank, ctx))
  ## 没有作答记录时不判停
  expect_false(.p01_should_stop(s1, rep(0.25, 4), 0L, bank, .p01_ctx(bank)))
  expect_error(p01_stop_mdrm(t1 = 0), "t1")
  expect_error(p01_stop_drdsm(t2 = 2), "t2")
})

test_that("NDBI 在剩余题都分不开模式时停", {
  bank <- bank_k2()
  ctx <- .p01_ctx(bank, administered = 1:3, responses = c(1L, 1L, 1L), t = 3L)
  s <- p01_stop_ndbi(tau = 0.2, min_weight = 0.5, max_length = 30)
  expect_true(.p01_should_stop(s, rep(0.25, 4), 3L, bank, ctx))
  expect_error(p01_stop_ndbi(tau = 0.5), "tau")
  expect_error(p01_stop_ndbi(min_weight = 2), "min_weight")
})

test_that("print() 认得每种终止规则", {
  expect_output(print(p01_stop_fixed(10)), "fixed: 10 items")
  expect_output(print(p01_stop_dual()), "dual: mode posterior")
  expect_output(print(p01_stop_mdrm()), "MDRM")
  expect_output(print(p01_stop_drdsm()), "DRDSM")
  expect_output(print(p01_stop_ndbi()), "NDBI")
  expect_output(print(p01_stop_minmax()), "minmax")
})
