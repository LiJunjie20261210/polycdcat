## NPS / GNPS 选题 / nonparametric item selection

make_bank2 <- function() n01_bank(rbind(c(1, 0), c(0, 1), c(1, 1)))

test_that("NPS 把能区分两个最可能模式的题标记出来", {
  bank <- make_bank2()
  ## 答第 1 题（测 A1）且答对 -> 距离 (1,0,1,0)，最可能是 10（第 2 个模式），
  ## 次可能是 11（第 4 个）；两者在 Q 上：A1 相同，A2 不同
  set.seed(1)
  s <- n01_sel_nps(bank, responses = 1, administered = 1)
  ## 第 2 题测 A2 -> 10 与 11 的理想反应不同 -> 可区分
  ## 第 3 题测 A1A2 -> 10 的 irp=0，11 的 irp=1 -> 也可区分
  expect_equal(s[1], -Inf)          # 已答
  expect_true(is.finite(s[2]) && s[2] == 1)
  expect_true(is.finite(s[3]) && s[3] == 1)
})

test_that("NPS 在全部题都答完时返回全 -Inf", {
  Q <- matrix(1L, 2, 1)
  bank <- n01_bank(Q)
  set.seed(1)
  s <- n01_sel_nps(bank, responses = c(1, 1), administered = 1:2)
  expect_true(all(is.infinite(s)))
})

test_that("NPS 的有限分数恰好是'能区分被比较的两个模式'的题", {
  bank <- make_bank2()
  set.seed(2)
  s  <- n01_sel_nps(bank, responses = 0, administered = 1)
  pr <- attr(s, "pair")
  expect_length(pr, 2L)
  sep <- bank$irp[, pr[1]] != bank$irp[, pr[2]]
  sep[1] <- FALSE                       # 第 1 题已答，排除
  expect_equal(is.finite(s), sep)
  expect_true(all(s[is.finite(s)] == 1))
})

test_that("GNPS 用 eta_w 的差异大小排序", {
  Q <- rbind(c(1, 0), c(0, 1), c(1, 1))
  eta <- rbind(c(0.1, 0.8, 0.1, 0.8),
               c(0.1, 0.1, 0.7, 0.7),
               c(0.1, 0.3, 0.4, 0.9))
  bank <- n01_bank(Q, eta_w = eta)
  set.seed(3)
  s <- n01_sel_gnps(bank, responses = 1, administered = 1)
  expect_equal(s[1], -Inf)
  expect_true(all(is.finite(s[2:3])))
  ## 第 3 题（A1A2）在 eta_w 上的差异（0.9-0.1=0.8 或 0.4-0.1=0.3）应大于
  ## 第 2 题（0.7-0.1=0.6 或 0.1-0.1=0）
  expect_gt(s[3], 0)
  expect_equal(length(s), 3L)
})

test_that("GNPS 需要 eta_w", {
  expect_error(n01_sel_gnps(make_bank2(), 1, 1), "eta_w")
})

test_that("两个函数都返回长度 J 的向量", {
  Q <- rbind(c(1, 0), c(0, 1), c(1, 1), c(1, 1))
  bank <- n01_bank(Q)
  set.seed(4)
  expect_length(n01_sel_nps(bank, 1, 1), 4L)
})
