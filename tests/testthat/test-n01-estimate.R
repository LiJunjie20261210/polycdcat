## n01 距离、权重与估计 / distance, weights and estimation

make_bank2 <- function() n01_bank(rbind(c(1, 0), c(0, 1), c(1, 1)))

test_that("NPC 距离是汉明距离 / NPC distance is Hamming", {
  bank <- make_bank2()
  ## 只答第 1 题（测 A1）且答对
  d <- n01_distance(bank, responses = 1, administered = 1)
  ## 模式 00,10,01,11 的 irp[1,] = 0,1,0,1
  expect_equal(d, c(1, 0, 1, 0))
  ## 再答第 2 题（测 A2）答错
  d2 <- n01_distance(bank, responses = c(1, 0), administered = 1:2)
  ## 手算：00->1, 10->0, 01->2, 11->1
  expect_equal(d2, c(1, 0, 2, 1))
})

test_that("没有作答时距离全为 0", {
  bank <- make_bank2()
  expect_equal(n01_distance(bank, numeric(0), integer(0)), rep(0, 4))
})

test_that("GNPC 距离是平方，且需要 eta_w", {
  Q <- rbind(c(1, 0), c(0, 1), c(1, 1))
  eta <- rbind(c(0.1, 0.8, 0.1, 0.8),
               c(0.1, 0.1, 0.7, 0.7),
               c(0.1, 0.3, 0.4, 0.9))
  bank <- n01_bank(Q, eta_w = eta)
  d <- n01_distance(bank, responses = 1, administered = 1, frame = "gnpc")
  expect_equal(d, (eta[1, ] - 1)^2)
  ## 与绝对值的差别：平方会放大远处
  d_abs <- n01_distance(bank, responses = 1, administered = 1, frame = "npc")
  expect_false(isTRUE(all.equal(d, d_abs)))

  ## 没有 eta_w 时给明确报错
  expect_error(n01_distance(make_bank2(), 1, 1, frame = "gnpc"), "eta_w")
})

test_that("权重：归一化后和为 1，未归一化时最优模式为 1", {
  bank <- make_bank2()
  w <- n01_weights(bank, responses = c(1, 1), administered = 1:2)
  expect_equal(sum(w), 1)
  expect_true(all(w >= 0))
  raw <- n01_weights(bank, c(1, 1), 1:2, normalized = FALSE)
  expect_equal(max(raw), 1)
  ## 归一化版就是 raw / sum(raw)
  expect_equal(w, raw / sum(raw))
})

test_that("权重对全部模式相等时是均匀分布", {
  bank <- make_bank2()
  w <- n01_weights(bank, numeric(0), integer(0))
  expect_equal(w, rep(0.25, 4))
})

test_that("估计：全答对落 11，全答错落 00", {
  bank <- make_bank2()
  set.seed(1)
  expect_equal(n01_estimate(bank, c(1, 1, 1), 1:3), c(1L, 1L))
  expect_equal(n01_estimate(bank, c(0, 0, 0), 1:3), c(0L, 0L))
})

test_that("估计：并列时随机，但集合固定", {
  bank <- make_bank2()
  ## 一个都没答时四个模式距离都是 0
  set.seed(2)
  got <- replicate(20, paste0(n01_estimate(bank, numeric(0), integer(0)),
                              collapse = ""))
  expect_true(all(got %in% c("00", "10", "01", "11")))
  expect_gt(length(unique(got)), 1L)
})

test_that("boltzmann 估计器返回 0/1 且长度为 K", {
  bank <- make_bank2()
  set.seed(3)
  est <- n01_estimate(bank, c(1, 1, 1), 1:3, method = "boltzmann")
  expect_length(est, 2L)
  expect_true(all(est %in% c(0L, 1L)))
})

test_that("输入校验", {
  bank <- make_bank2()
  expect_error(n01_distance(bank, c(1, 0), 1), "same length")
  expect_error(n01_distance(bank, c(1, NA), 1:2), "NA")
  expect_error(n01_distance(bank, c(1, 2), 1:2), "only contain 0 and 1")
  expect_error(n01_distance(bank, 1, 9L), "out of range")
  expect_error(n01_estimate(bank, 1, 1, method = "xxx"), "arg")
  expect_error(n01_distance(list(), 1, 1), "n01_bank")
})
