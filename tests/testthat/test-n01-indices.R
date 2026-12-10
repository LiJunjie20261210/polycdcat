## 测验层面指标 / test-level indices

make_fake_result <- function(est, truth, administered, test_length) {
  structure(list(est = est, truth = truth, administered = administered,
                 test_length = test_length,
                 bank = structure(list(J = 2L), class = "n01_bank")),
            class = "n01_result")
}

test_that("PMR / AMR / ACCR 按定义算", {
  est <- rbind(c(1L, 1L), c(1L, 0L), c(0L, 0L))
  tru <- rbind(c(1L, 1L), c(1L, 1L), c(0L, 0L))
  out <- make_fake_result(est, tru, list(1:2, 1:2, 1:2), c(2L, 2L, 2L))
  idx <- n01_indices(out)
  expect_equal(unname(idx["PMR"]), 2 / 3)
  expect_equal(unname(idx["AMR"]), 5 / 6)
  expect_equal(unname(idx["ACCR1"]), 1)
  expect_equal(unname(idx["ACCR2"]), 2 / 3)
})

test_that("TOR 用近似式 (J/L)·S_r² + L/J", {
  ## N = 2、J = 2、每人 1 题且都做第 1 题：er = (1, 0)，L = 1
  out <- make_fake_result(matrix(c(1L, 0L, 1L, 0L), 2), NULL,
                          list(1L, 1L), c(1L, 1L))
  idx <- n01_indices(out)
  er <- c(1, 0); L <- 1
  expect_equal(unname(idx["TOR"]), (2 / L) * stats::var(er) + L / 2)
  expect_equal(unname(idx["TOR"]), 1.5)
})

test_that("卡方按曝光率算，rbar = L/J", {
  out <- make_fake_result(matrix(c(1L, 0L, 1L, 0L), 2), NULL,
                          list(1L, 1L), c(1L, 1L))
  idx <- n01_indices(out)
  er <- c(1, 0); rbar <- 0.5
  expect_equal(unname(idx["chi2"]), sum((er - rbar)^2 / rbar))
  expect_equal(unname(idx["chi2"]), 1)
})

test_that("曝光诊断字段", {
  out <- make_fake_result(matrix(c(1L, 0L, 1L, 0L), 2), NULL,
                          list(1L, 1L), c(1L, 1L))
  idx <- n01_indices(out)
  expect_equal(unname(idx["exposure_max"]), 1)
  expect_equal(unname(idx["unused_items"]), 1)
  expect_equal(unname(idx["over_02"]), 1)
  expect_equal(unname(idx["n"]), 2)
  expect_equal(unname(idx["items"]), 2)
})

test_that("没有 truth 时不报 PMR", {
  out <- make_fake_result(matrix(c(1L, 0L), 2), NULL, list(1L, 2L), c(1L, 1L))
  idx <- n01_indices(out)
  expect_false("PMR" %in% names(idx))
})

test_that("n01_indices() 要求 n01_result", {
  expect_error(n01_indices(list()), "n01_run")
})

test_that("indices 的 over 参数（n01）", {
  Q  <- n01_gen_Q(K = 3, J = 10, seed = 461)
  gs <- c(0.15, 0.15)
  b  <- n01_bank(Q)
  d  <- n01_gen_data(Q, N = 30, model = "DINA", gs.parm = gs, seed = 462)
  o  <- n01_run(b, d$dat, termination = n01_stop_fixed(4L), seed = 463)

  expect_true("over_02" %in% names(n01_indices(o)))
  expect_true("over_05" %in% names(n01_indices(o, over = 0.05)))
})
