## DWIR / GDWIR 选题 / distance-weighted ideal response

make_bank2 <- function() n01_bank(rbind(c(1, 0), c(0, 1), c(1, 1)))

test_that("DWIR 手算一致", {
  bank <- make_bank2()
  ## 答第 1 题正确 -> 距离 (1,0,1,0)，d_w = (e^-1, 1, e^-1, 1)/...
  s <- n01_sel_dwir(bank, responses = 1, administered = 1, est = c(1, 0))
  d  <- n01_distance(bank, 1, 1)
  dw <- exp(min(d) - d)
  id <- cdcat_pattern_id(c(1, 0), bank$ks)
  manual <- as.numeric(abs(bank$irp - bank$irp[, id]) %*% dw)
  manual[1] <- -Inf
  expect_equal(s, manual)
})

test_that("已答题目被排除为 -Inf", {
  bank <- make_bank2()
  s <- n01_sel_dwir(bank, c(1, 1), 1:2, est = c(1, 1))
  expect_equal(length(s), 3L)
  expect_true(all(is.infinite(s[1:2])))
  expect_true(is.finite(s[3]))
})

test_that("d_w 的最优模式恒为 1", {
  bank <- make_bank2()
  d <- n01_distance(bank, c(1, 0), 1:2)
  dw <- n01_weights(bank, c(1, 0), 1:2, normalized = FALSE)
  expect_equal(max(dw), 1)
  expect_equal(max(dw), exp(min(d) - min(d)))
})

test_that("DWIR 分数 = 加权可区分模式数", {
  ## Q: 1 测 A1，2 测 A2，3 测 A1A2；答第 1 题且答错 -> 估 00
  ## 距离 d = (0, 1, 0, 1)（模式 00,10,01,11），d_w = (1, e^-1, 1, e^-1)
  bank <- make_bank2()
  s <- n01_sel_dwir(bank, responses = 0, administered = 1, est = c(0, 0))
  ## 第 2 题（测 A2）能把 01（权重 1）与 11（权重 e^-1）和 00 分开
  expect_equal(s[2], 1 + exp(-1))
  ## 第 3 题（测 A1A2）只能把 11（权重 e^-1）和 00 分开
  expect_equal(s[3], exp(-1))
})

test_that("est 缺省时自己估", {
  bank <- make_bank2()
  s1 <- n01_sel_dwir(bank, c(1, 1), 1:2)
  s2 <- n01_sel_dwir(bank, c(1, 1), 1:2, est = n01_estimate(bank, c(1, 1), 1:2))
  expect_equal(s1, s2)
})

test_that("est 长度或取值不对时报错", {
  bank <- make_bank2()
  expect_error(n01_sel_dwir(bank, 1, 1, est = c(1, 0, 1)), "vector of length K")
  expect_error(n01_sel_dwir(bank, 1, 1, est = c(2, 2)), "valid pattern")
})

test_that("GDWIR 需要 eta_w，且与 DWIR 数值不同", {
  Q <- rbind(c(1, 0), c(0, 1), c(1, 1))
  expect_error(n01_sel_gdwir(make_bank2(), 1, 1), "eta_w")

  eta <- rbind(c(0.1, 0.8, 0.1, 0.8),
               c(0.1, 0.1, 0.7, 0.7),
               c(0.1, 0.3, 0.4, 0.9))
  bank <- n01_bank(Q, eta_w = eta)
  s_g <- n01_sel_gdwir(bank, c(1, 1), 1:2, est = c(1, 1))
  s_n <- n01_sel_dwir(bank, c(1, 1), 1:2, est = c(1, 1))
  expect_equal(length(s_g), 3L)
  expect_false(isTRUE(all.equal(s_g, s_n)))
})

test_that("GDWIR 手算一致（平方距离 + 绝对值分子）", {
  Q <- rbind(c(1, 0), c(0, 1), c(1, 1))
  eta <- rbind(c(0.1, 0.8, 0.1, 0.8),
               c(0.1, 0.1, 0.7, 0.7),
               c(0.1, 0.3, 0.4, 0.9))
  bank <- n01_bank(Q, eta_w = eta)
  s <- n01_sel_gdwir(bank, c(1, 1), 1:2, est = c(1, 1))
  d  <- n01_distance(bank, c(1, 1), 1:2, frame = "gnpc")
  dw <- exp(min(d) - d)
  id <- cdcat_pattern_id(c(1, 1), bank$ks)
  manual <- as.numeric(abs(eta - eta[, id]) %*% dw)
  manual[1:2] <- -Inf
  expect_equal(s, manual)
})
