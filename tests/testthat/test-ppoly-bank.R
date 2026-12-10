## 多级题库对象 / polytomous bank object

test_that("题库的模式顺序是 cdcat_patterns(K)", {
  bank <- ppoly_toy_bank()
  expect_equal(unname(bank$patterns),
               rbind(c(0, 0), c(1, 0), c(0, 1), c(1, 1)))
  expect_equal(bank$K, 2L)
  expect_equal(bank$J, 2L)
})

test_that("max_score 等于每题的步数", {
  bank <- ppoly_toy_bank()
  expect_equal(bank$max_score, c(2L, 2L))
})

test_that("IRP 按 seq-DINA 计算", {
  bank <- ppoly_toy_bank()
  ## 题 1：步 1 需 A1、步 2 需 A2
  ##   00 -> 0 步；10 -> 完成步 1、步 2 需 A2 未掌握 -> 1
  ##   01 -> 步 1 就不满足 -> 0；11 -> 2
  expect_equal(as.integer(bank$irp[1, ]), c(0L, 1L, 0L, 2L))
  ## 题 2：步 1 需 A1、步 2 需 A1+A2
  ##   00 -> 0；10 -> 完成步 1，步 2 缺 A2 -> 1；01 -> 0；11 -> 2
  expect_equal(as.integer(bank$irp[2, ]), c(0L, 1L, 0L, 2L))
})

test_that("题库校验：维度不对、行数不对都要报错", {
  Qc <- rbind(c(1, 1, 1, 0), c(1, 2, 0, 1))
  p_good <- matrix(1 / 3, 3, 4)
  expect_s3_class(ppoly_bank(Qc, list(p_good)), "ppoly_bank")

  ## probs 长度与题数不符
  expect_error(ppoly_bank(Qc, list(p_good, p_good)), "`probs` has length 2")
  ## 矩阵行数不是 m_j + 1
  expect_error(ppoly_bank(Qc, list(matrix(0.5, 2, 4))),
               "must be a 3 x 4 matrix")
  ## 列数不是 2^K
  expect_error(ppoly_bank(Qc, list(matrix(0.5, 3, 5))),
               "must be a 3 x 4 matrix")
  ## 列和不为 1
  expect_error(ppoly_bank(Qc, list(matrix(0.25, 3, 4))), "must sum to 1")
})

test_that("Qc 校验：题目号、步骤号、属性列", {
  p <- matrix(0.5, 3, 4)
  ## 题目号不从 1 开始
  expect_error(ppoly_bank(rbind(c(2, 1, 1, 0), c(2, 2, 0, 1)), list(p)),
               "item ids must be consecutive integers")
  ## 步骤号不连续
  expect_error(ppoly_bank(rbind(c(1, 1, 1, 0), c(1, 3, 0, 1)), list(p)),
               "step ids of item 1 must be consecutive")
  ## 某步没测任何属性
  expect_error(ppoly_bank(rbind(c(1, 1, 0, 0), c(1, 2, 0, 1)), list(p)),
               "Every step needs at least one attribute")
  ## 属性列不是 0/1
  expect_error(ppoly_bank(rbind(c(1, 1, 2, 0), c(1, 2, 0, 1)), list(p)), "0/1")
})

test_that("ppoly_bank_details() 给出每题的结构", {
  bank <- ppoly_toy_bank()
  d <- ppoly_bank_details(bank)
  expect_equal(nrow(d), bank$J)
  expect_equal(d$n_steps, c(2L, 2L))
  expect_equal(d$n_cat, c(3L, 3L))
  expect_equal(d$attrs, c(2L, 2L))
  expect_equal(d$irp_range, c("0-2", "0-2"))
})

test_that("print() 认得 ppoly_bank", {
  expect_output(print(ppoly_toy_bank()), "<ppoly_bank>")
})

test_that("Qc 的行序不影响 IRP（会按 题目/步骤 排序）", {
  p  <- matrix(1/3, 3, 4)
  Qc_ok  <- rbind(c(1, 1, 1, 0), c(1, 2, 0, 1))
  Qc_rev <- rbind(c(1, 2, 0, 1), c(1, 1, 1, 0))
  b_ok  <- ppoly_bank(Qc_ok,  list(p))
  b_rev <- ppoly_bank(Qc_rev, list(p))
  expect_identical(b_ok$irp, b_rev$irp)
  ## 排序后的 Qc 就是规范的 (题目, 步骤) 顺序
  expect_identical(as.integer(unname(b_rev$Qc[, 2L])), c(1L, 2L))
})

test_that("Qc 的题目号与步骤号必须是整数", {
  p <- matrix(1/3, 3, 4)
  expect_error(ppoly_bank(rbind(c(1.5, 1, 1, 0), c(1.5, 2, 0, 1)), list(p)),
               "ids in `Qc` must be integers")
  expect_error(ppoly_bank(rbind(c(1, 1.5, 1, 0), c(1, 2, 0, 1)), list(p)),
               "ids in `Qc` must be integers")
})

test_that("probs 可以是数据框，也会拒绝非数值", {
  Qc <- rbind(c(1, 1, 1, 0), c(1, 2, 0, 1), c(2, 1, 0, 1), c(2, 2, 0, 1))
  p  <- matrix(1/3, 3, 4)
  b  <- ppoly_bank(Qc, list(as.data.frame(p), p))
  expect_s3_class(b, "ppoly_bank")
  expect_identical(b$probs[[1]], p)

  expect_error(ppoly_bank(Qc, list(matrix("a", 3, 4), p)), "must be numeric")
  expect_error(ppoly_bank(Qc, list(list(1, 2), p)),
               "must be a matrix or a data frame")
})

test_that("K 必须与 Qc 的属性列数一致", {
  Qc3 <- rbind(c(1, 1, 1, 0, 1), c(1, 2, 0, 1, 0))
  p4  <- matrix(1/3, 3, 4)
  expect_error(ppoly_bank(Qc3, list(p4), K = 2),
               "does not match the number of attribute columns")
  expect_error(ppoly_bank(Qc3, list(p4), K = 0), "must be a positive integer")
  p8 <- matrix(1/3, 3, 8)
  expect_s3_class(ppoly_bank(Qc3, list(p8), K = 3), "ppoly_bank")
})

test_that("含 0 概率的题库：KL 为 Inf 但不产生 NaN", {
  Qc <- rbind(c(1, 1, 1, 0), c(1, 2, 0, 1))
  P  <- rbind(c(0.0, 1.0, 0.0, 1.0),
              c(0.5, 0.0, 0.5, 0.0),
              c(0.5, 0.0, 0.5, 0.0))
  b <- ppoly_bank(Qc, list(P))
  expect_false(anyNA(b$kl))
  expect_true(any(is.infinite(b$kl)))
  ## 五种方法都能给出有限的排序结果（Inf 是合法得分）
  for (m in c("KL", "PWKL", "HKL", "MPWKL", "GDI")) {
    s <- ppoly_index(b, m, integer(0), integer(0))
    expect_length(s, 1L)
    expect_false(anyNA(s))
  }
})