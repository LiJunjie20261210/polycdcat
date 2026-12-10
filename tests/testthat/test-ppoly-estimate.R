## 似然、后验与三种估计器 / likelihood, posterior and estimators

test_that("ppoly_lik() 等于手工连乘", {
  bank <- ppoly_toy_bank()
  ## 题 1 答 2 分、题 2 答 0 分
  ##   P(X1=2|00) = 0.01，P(X2=0|00) = 1 - 0.2 = 0.8
  ##   模式 00 的似然 = 0.01 * 0.8 = 0.008
  expect_equal(ppoly_lik(bank, c(2L, 0L), 1:2, c(0, 0)), 0.01 * 0.8)
  ## 模式 11：P(X1=2|11) = 0.81，P(X2=0|11) = 1 - 0.8 = 0.2
  expect_equal(ppoly_lik(bank, c(2L, 0L), 1:2, c(1, 1)), 0.81 * 0.2)
})

test_that("没答题时似然为 1、后验为均匀", {
  bank <- ppoly_toy_bank()
  expect_equal(ppoly_lik(bank, integer(0), integer(0), 1), 1)
  expect_equal(ppoly_post(bank, integer(0), integer(0)), rep(0.25, 4))
})

test_that("后验归一且与似然成正比", {
  bank <- ppoly_toy_bank()
  post <- ppoly_post(bank, c(2L, 0L), 1:2)
  expect_equal(sum(post), 1)
  lik <- vapply(seq_len(4L), function(a)
    ppoly_lik(bank, c(2L, 0L), 1:2, a), numeric(1))
  expect_equal(post, lik / sum(lik), tolerance = 1e-12)
})

test_that("MLE 取似然最大的模式", {
  bank <- ppoly_toy_bank()
  ## (2,0) 在两个模式下：00 的似然 0.008、11 的似然 0.162
  lik <- vapply(seq_len(4L), function(a)
    ppoly_lik(bank, c(2L, 0L), 1:2, a), numeric(1))
  expect_equal(ppoly_estimate(bank, c(2L, 0L), 1:2, "MLE"),
               as.integer(bank$patterns[which.max(lik), ]))
})

test_that("MAP 在均匀先验下与 MLE 相同", {
  bank <- ppoly_toy_bank()
  for (resp in list(c(0L, 0L), c(2L, 2L), c(1L, 0L))) {
    expect_equal(ppoly_estimate(bank, resp, 1:2, "MAP"),
                 ppoly_estimate(bank, resp, 1:2, "MLE"))
  }
})

test_that("EAP 用 0.5 阈值取属性边际", {
  bank <- ppoly_toy_bank()
  post <- ppoly_post(bank, c(2L, 0L), 1:2)
  marg <- as.numeric(crossprod(post, bank$patterns))
  expect_equal(ppoly_estimate(bank, c(2L, 0L), 1:2, "EAP"),
               as.integer(marg >= 0.5))
})

test_that("全对/全错时的估计", {
  bank <- ppoly_toy_bank()
  expect_equal(ppoly_estimate(bank, c(2L, 2L), 1:2, "MLE"), c(1L, 1L))
  expect_equal(ppoly_estimate(bank, c(0L, 0L), 1:2, "MLE"), c(0L, 0L))
})

test_that("越界作答与长度不符都要报错", {
  bank <- ppoly_toy_bank()
  expect_error(ppoly_lik(bank, 5L, 1L, 1), "is outside")
  expect_error(ppoly_post(bank, 1L, 5L), "out of range")
  expect_error(ppoly_post(bank, 3L, 1L), "is outside")
  expect_error(ppoly_estimate(bank, c(1L, 0L), 1L, "MLE"), "same length")
  expect_error(ppoly_estimate(bank, 1L, 3L, "MLE"), "out of range")
})

test_that("MLE 所有似然为 0 时报错", {
  ## 构造一个"得 2 分对任何模式都不可能"的题：P(X=2|α) 全为 0
  Qc <- rbind(c(1, 1, 1, 0), c(1, 2, 0, 1), c(2, 1, 0, 1))
  p1 <- rbind("0" = c(0.5, 0.1, 0.5, 0.1),
              "1" = c(0.5, 0.9, 0.5, 0.9),
              "2" = c(0, 0, 0, 0))
  p2 <- rbind("0" = c(0.5, 0.5, 0.1, 0.1),
              "1" = c(0.5, 0.5, 0.9, 0.9))
  bank <- ppoly_bank(Qc, list(p1, p2))
  ## 题 1 答 2 分 -> 每个模式的似然都是 0
  expect_error(ppoly_estimate(bank, 2L, 1L, "MLE"), "MLE is undefined")
})

test_that("三种估计器都返回长度 K 的 0/1 向量", {
  bank <- ppoly_toy_bank()
  for (m in c("MLE", "MAP", "EAP")) {
    v <- ppoly_estimate(bank, c(1L, 1L), 1:2, m)
    expect_type(v, "integer")
    expect_length(v, bank$K)
    expect_true(all(v %in% c(0L, 1L)))
  }
})
