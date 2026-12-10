## 后验更新与三种估计器

test_that("p01_update() 与手算一致", {
  post <- rep(0.25, 4)
  p <- c(0.1, 0.9, 0.1, 0.9)      # 只测 A1 的题
  out <- p01_update(post, p, 1L)
  expect_equal(out, c(0.1, 0.9, 0.1, 0.9) * 0.25 / sum(c(0.1, 0.9, 0.1, 0.9) * 0.25))
  expect_equal(sum(out), 1)
  out0 <- p01_update(post, p, 0L)
  expect_equal(out0, c(0.9, 0.1, 0.9, 0.1) * 0.25 / sum(c(0.9, 0.1, 0.9, 0.1) * 0.25))
})

test_that("p01_update() 校验输入", {
  expect_error(p01_update(c(0.5, 0.5), c(0.1, 0.2, 0.3), 1L), "has length")
  expect_error(p01_update(c(0.5, 0.5), c(0.1, 0.2), 2L), "must be 0 or 1")
  expect_error(p01_update(c(0.5, 0.5), c(0.1, 0.2), NA), "must be 0 or 1")
  expect_error(p01_update("a", c(0.1, 0.2), 1L), "must be a numeric vector")
})

test_that("p01_update() 在不可能作答时报错", {
  ## 所有模式下答对概率都是 0，却答对了
  expect_error(p01_update(c(0.5, 0.5), c(0, 0), 1L), "sums to 0")
})

test_that("p01_estimate() 三种方法各按定义走", {
  ks <- cdcat_patterns(2)
  post <- c(0.05, 0.85, 0.05, 0.05)
  expect_equal(p01_estimate(post, ks, "MAP"), c(1L, 0L))
  ## EAP：逐个属性取后验边际
  marg <- as.numeric(crossprod(post, ks))
  expect_equal(p01_estimate(post, ks, "EAP"), as.integer(marg >= 0.5))
  ## MLE 用似然而不是后验
  lik <- c(0.1, 0.1, 0.1, 0.9)
  expect_equal(p01_estimate(post, ks, "MLE", lik = lik), c(1L, 1L))
})

test_that("p01_estimate() 的 EAP 与 MAP 可以不同", {
  ks <- cdcat_patterns(2)
  ## 边际两边都过半，但没有哪个模式的概率过半
  post <- c(0.05, 0.45, 0.45, 0.05)
  expect_equal(p01_estimate(post, ks, "EAP"), c(1L, 1L))
  set.seed(1)
  expect_true(sum(p01_estimate(post, ks, "MAP")) == 1L)   # MAP 只能选一个具体模式
})

test_that("p01_estimate() 校验长度与模式表", {
  ks <- cdcat_patterns(2)
  expect_error(p01_estimate(c(0.5, 0.5), ks), "must equal the number of attribute patterns")
  expect_error(p01_estimate(rep(0.25, 4), ks, "MLE", lik = c(1, 2)), "has length")
  expect_error(p01_estimate(rep(0.25, 4), ks, "XXX"), "arg")
})
