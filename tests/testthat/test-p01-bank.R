## 题库：校验、缓存、适配器、查看

test_that("p01_bank() 建立题库并缓存对数", {
  bank <- bank_k2()
  expect_s3_class(bank, "p01_bank")
  expect_identical(bank$J, 3L)
  expect_identical(bank$K, 2L)
  expect_equal(dim(bank$p1), c(3L, 4L))
  expect_equal(dim(bank$irp), c(3L, 4L))
  expect_true(all(bank$cache$A > 0 & bank$cache$A < 1))
  expect_equal(bank$cache$lg, log(bank$cache$A))
  expect_identical(bank$params, "known")
})

test_that("p01_bank() 拒绝坏 Q", {
  p1 <- matrix(0.5, 2, 4)
  expect_error(p01_bank("x", p1), "matrix or a data frame")
  expect_error(p01_bank(matrix(c(1, 2, 0, 1), 2), p1), "may only contain 0 and 1")
  expect_error(p01_bank(matrix(c(1, 0, NA, 1), 2), p1), "NA")
  expect_error(p01_bank(rbind(c(0, 0), c(1, 1)), p1), "measure no attribute")
  expect_error(p01_bank(rbind(c(1, 0), c(1, 0)), p1), "no item measures")
})

test_that("p01_bank() 拒绝坏 p1 / irp", {
  Q <- rbind(c(1, 0), c(0, 1))
  expect_error(p01_bank(Q, matrix(0.5, 2, 3)), "2 x 4")
  bad <- matrix(0.5, 2, 4); bad[1, 1] <- NA
  expect_error(p01_bank(Q, bad), "NA")
  big <- matrix(0.5, 2, 4); big[1, 1] <- 1.5
  expect_error(p01_bank(Q, big), "must lie in \\[0, 1\\]")
  irp <- matrix(0L, 2, 4); irp[1, 1] <- 0.5
  expect_error(p01_bank(Q, matrix(0.5, 2, 4), irp = irp), "may only contain 0 and 1")
})

test_that("p1 必须只依赖该题所测的属性", {
  Q <- rbind(c(1, 0), c(0, 1))
  p1 <- matrix(0.5, 2, 4)
  p1[1, ] <- c(0.2, 0.9, 0.3, 0.9)   # 第 1 题测 A1，模式 1、3 的 A1 都是 0
  expect_error(p01_bank(Q, p1), "share the same measured attributes")
})

test_that("理想反应默认按 Q 的合取规则生成，而且只含 0/1", {
  bank <- bank_k2()
  expect_true(all(bank$irp %in% c(0, 1)))
  ## 第 3 题测 A1A2：只有 11 模式是 1
  expect_equal(bank$irp[3, ], c(0L, 0L, 0L, 1L))
  ## 第 1 题测 A1：A1 = 1 的模式（2、4）
  expect_equal(bank$irp[1, ], c(0L, 1L, 0L, 1L))
})

test_that("print() 与 p01_bank_details() 可用", {
  bank <- bank_k2()
  expect_output(print(bank), "<p01_bank>")
  expect_output(print(bank), "Items")
  det <- p01_bank_details(bank)
  expect_equal(nrow(det), 3L)
  expect_true(all(det$p_master >= det$p_no_master))
  expect_error(p01_bank_details(1), "must be a p01_bank")
})

test_that("p01_as_bank() 对裸矩阵报错并给提示", {
  expect_error(p01_as_bank(matrix(0, 2, 2)), "carries no item parameters")
  expect_error(p01_as_bank(data.frame(a = 1)), "carries no item parameters")
  expect_error(p01_as_bank(1:3), "Cannot convert")
  bank <- bank_k2()
  expect_identical(p01_as_bank(bank), bank)
})
