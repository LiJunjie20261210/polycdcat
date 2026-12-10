## 测验层面指标

make_fake_result <- function(est, truth, administered, test_length) {
  structure(list(est = est, truth = truth, administered = administered,
                 test_length = test_length,
                 bank = structure(list(J = 2L), class = "p01_bank")),
            class = "p01_result")
}

test_that("PMR / AMR 按定义算", {
  est <- rbind(c(1L, 1L), c(1L, 0L), c(0L, 0L))
  tru <- rbind(c(1L, 1L), c(1L, 1L), c(0L, 0L))
  out <- make_fake_result(est, tru, list(1:2, 1:2, 1:2), c(2L, 2L, 2L))
  idx <- p01_indices(out)
  expect_equal(unname(idx["PMR"]), 2 / 3)   # 两个模式全对
  expect_equal(unname(idx["AMR"]), 5 / 6)   # 5 个属性对
  expect_equal(unname(idx["ACCR1"]), 1)
  expect_equal(unname(idx["ACCR2"]), 2 / 3)
})

test_that("TOR 用近似式 (J/L) S_r^2 + L/J", {
  ## N = 2、J = 2、每人 1 题，且两人都做第 1 题：er = (1, 0)
  out <- make_fake_result(matrix(c(1L, 0L, 1L, 0L), 2), NULL,
                          list(1L, 1L), c(1L, 1L))
  idx <- p01_indices(out)
  er <- c(1, 0)
  expect_equal(unname(idx["TOR"]), (2 / 1) * stats::var(er) + 1 / 2)
  expect_equal(unname(idx["TOR"]), 1.5)
})

test_that("卡方按曝光率算，rbar = L/J", {
  out <- make_fake_result(matrix(c(1L, 0L, 1L, 0L), 2), NULL,
                          list(1L, 1L), c(1L, 1L))
  idx <- p01_indices(out)
  er <- c(1, 0); rbar <- 0.5
  expect_equal(unname(idx["chi2"]), sum((er - rbar)^2 / rbar))
  expect_equal(unname(idx["chi2"]), 1)
})

test_that("曝光诊断字段", {
  out <- make_fake_result(matrix(c(1L, 0L, 1L, 0L), 2), NULL,
                          list(1L, 1L), c(1L, 1L))
  idx <- p01_indices(out)
  expect_equal(unname(idx["exposure_max"]), 1)
  expect_equal(unname(idx["unused_items"]), 1)
  expect_equal(unname(idx["over_02"]), 1)
  expect_equal(unname(idx["n"]), 2)
  expect_equal(unname(idx["items"]), 2)
})

test_that("没有 truth 时不报 PMR", {
  out <- make_fake_result(matrix(c(1L, 0L), 2), NULL, list(1L, 2L), c(1L, 1L))
  idx <- p01_indices(out)
  expect_false("PMR" %in% names(idx))
})

test_that("p01_indices() 要求 p01_result", {
  expect_error(p01_indices(list()), "p01_result")
})
