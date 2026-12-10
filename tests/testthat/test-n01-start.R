## 启动规则 / start rules

make_bank2 <- function() n01_bank(rbind(c(1, 0), c(0, 1), c(1, 1)))

test_that("Q 规则：目标向量第 k 位为 1", {
  bank <- make_bank2()
  set.seed(1)
  t2 <- n01_startup_target(bank, "Q", administered = 1L, responses = 1L, k = 2L)
  expect_equal(length(t2), 2L)
  expect_equal(t2[2], 1L)
  ## 第 1 题（测 A1）答对，A1 以 0.5 概率保留
  expect_true(t2[1] %in% c(0L, 1L))
})

test_that("Q 规则：答错时不会保留该属性", {
  bank <- make_bank2()
  for (s in 1:20) {
    set.seed(s)
    t2 <- n01_startup_target(bank, "Q", administered = 1L, responses = 0L, k = 2L)
    expect_equal(t2[1], 0L)
    expect_equal(t2[2], 1L)
  }
})

test_that("Q 规则：答对时保留与否是随机的", {
  bank <- make_bank2()
  out <- vapply(1:40, function(s) {
    set.seed(s)
    n01_startup_target(bank, "Q", 1L, 1L, k = 2L)[1]
  }, integer(1))
  expect_true(all(out %in% c(0L, 1L)))
  expect_gt(length(unique(out)), 1L)
})

test_that("R 规则：取可达矩阵的第 k 行", {
  bank <- make_bank2()
  R <- matrix(c(0L, 1L, 1L, 0L), 2L, byrow = TRUE)
  expect_equal(n01_startup_target(bank, "R", integer(0), integer(0), 1L, R = R),
               c(0L, 1L))
  expect_equal(n01_startup_target(bank, "R", integer(0), integer(0), 2L, R = R),
               c(1L, 0L))
  ## 缺省 R = I
  expect_equal(n01_startup_target(bank, "R", integer(0), integer(0), 2L),
               c(0L, 1L))
})

test_that("启动分数：完全匹配最高", {
  bank <- make_bank2()
  s <- n01_startup_score(bank, c(1, 0))
  expect_equal(max(s), 0)
  expect_equal(which.max(s), 1L)          # 第 1 题测 A1
  expect_true(all(s <= 0))
})

test_that("启动规则校验", {
  bank <- make_bank2()
  expect_error(n01_startup_target(bank, "Q", 1L, 1L, k = 3L), "must not exceed K")
  expect_error(n01_startup_target(bank, "R", 1L, 1L, 2L, R = diag(3)),
               "K x K")
  expect_error(n01_startup_score(bank, c(1, 0, 0)), "length K")
  expect_error(n01_startup_target(list(), "Q", 1L, 1L, 1L), "n01_bank")
})
test_that("参数有默认值：只给 bank 与 rule 就能用", {
  bank <- make_bank2()                     # K = 2
  ## 还没答题 -> 目标是 e1
  expect_equal(n01_startup_target(bank, "Q"), c(1L, 0L))
  ## k 缺省 = 已答题数 + 1；第 2 位必为 1，第 1 位由 Bernoulli(0.5) 决定
  set.seed(1)
  t2 <- n01_startup_target(bank, "Q", 1L, 1L)
  expect_equal(t2[2], 1L)
  expect_true(t2[1] %in% c(0L, 1L))
  ## R 规则：默认单位阵，取第 k 行
  expect_equal(n01_startup_target(bank, "R", k = 2L), c(0L, 1L))
})