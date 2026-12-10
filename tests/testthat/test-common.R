## 共享工具：模式表、模式定位、空值默认、统一报错

test_that("cdcat_patterns() 的行序是 attributepattern 的顺序", {
  ks <- cdcat_patterns(2)
  expect_equal(dim(ks), c(4L, 2L))
  expect_identical(colnames(ks), c("A1", "A2"))
  ## K = 2 时是 00, 10, 01, 11（不是二进制计数序）
  expect_equal(unname(ks), matrix(c(0L, 1L, 0L, 1L,
                            0L, 0L, 1L, 1L), nrow = 4L))
  expect_equal(dim(cdcat_patterns(1)), c(2L, 1L))
  expect_equal(nrow(cdcat_patterns(4)), 16L)
})

test_that("cdcat_patterns() 校验 K", {
  expect_error(cdcat_patterns(0), "single integer >= 1")
  expect_error(cdcat_patterns(2.5), "single integer >= 1")
  expect_error(cdcat_patterns("2"), "single integer >= 1")
  expect_error(cdcat_patterns(c(2, 3)), "single integer >= 1")
})

test_that("cdcat_pattern_id() 能定位向量和矩阵", {
  ks <- cdcat_patterns(2)
  expect_equal(cdcat_pattern_id(c(0, 0), ks), 1L)
  expect_equal(cdcat_pattern_id(c(1, 0), ks), 2L)
  expect_equal(cdcat_pattern_id(c(0, 1), ks), 3L)
  expect_equal(cdcat_pattern_id(c(1, 1), ks), 4L)
  expect_equal(cdcat_pattern_id(rbind(c(1, 1), c(0, 1)), ks), c(4L, 3L))
  ## 维度不一致要报错
  expect_error(cdcat_pattern_id(c(1, 0, 1), ks), "same number of columns")
})

test_that("%||% 是空值默认", {
  expect_identical(NULL %||% 2, 2)
  expect_identical(1 %||% 2, 1)
  expect_identical(NA %||% 2, NA)
})

test_that("统一报错的错误类可以捕获", {
  e <- tryCatch(.cdcat_abort("a", 1, "b"), error = function(e) e)
  expect_s3_class(e, "cdcat_error")
  expect_identical(conditionMessage(e), "a1b")
})
