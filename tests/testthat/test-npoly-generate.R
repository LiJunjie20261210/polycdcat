## Qc 生成与 seq-DINA 数据生成 / Qc and data generation

test_that("默认：全 3 类别、各步属性集合互不相同", {
  Qc <- npoly_gen_Qc(J = 8, K = 3, seed = 1)
  expect_equal(nrow(Qc), 16L)
  expect_true(all(table(Qc[, 1]) == 2L))
  expect_equal(colnames(Qc), c("item", "cat", "A1", "A2", "A3"))
  expect_true(all(rowSums(Qc[, -(1:2)]) >= 1L))
  for (j in unique(Qc[, 1])) {
    m <- Qc[Qc[, 1] == j, -(1:2), drop = FALSE]
    expect_equal(nrow(unique(m)), nrow(m))
  }
})

test_that("restricted = FALSE 允许各步相同", {
  Qc <- npoly_gen_Qc(J = 30, K = 3, restricted = FALSE, seed = 2)
  dup <- vapply(split(seq_len(nrow(Qc)), Qc[, 1]), function(i) {
    m <- Qc[i, -(1:2), drop = FALSE]
    nrow(unique(m)) < nrow(m)
  }, logical(1))
  ## 抽 30 题，至少应出现一些重复
  expect_gt(sum(dup), 0)
  expect_true(all(rowSums(Qc[, -(1:2)]) >= 1L))
})

test_that("n_categories 控制各类别的题目数量", {
  Qc <- npoly_gen_Qc(J = 6, K = 3, seed = 3,
                     n_categories = c("2" = 2, "3" = 3, "4" = 1))
  expect_equal(as.vector(table(Qc[, 1])), c(1L, 1L, 2L, 2L, 2L, 3L))
})

test_that("n_categories 的校验", {
  expect_error(npoly_gen_Qc(J = 5, K = 3, n_categories = c("3" = 2)),
               "must equal J")
  expect_error(npoly_gen_Qc(J = 3, K = 3, n_categories = c("1" = 3)),
               "must be at least 2")
  ## 长度为 1 的无名向量 = 全部题都用这个类别数（不再是错误）
  expect_silent(npoly_gen_Qc(J = 3, K = 3, n_categories = c(3)))
})

test_that("restricted 下步数不能超过属性数", {
  ## K = 2 只有 2 个属性，做不出 4 步互不重叠的题
  expect_error(npoly_gen_Qc(J = 1, K = 2, n_categories = c("5" = 1)),
               "cannot exceed the number of attributes")
  ## restricted = FALSE 时不报错（允许重叠与重复）
  expect_silent(npoly_gen_Qc(J = 1, K = 2, restricted = FALSE,
                             n_categories = c("5" = 1)))
})

test_that("p_attr 越大，每题测的属性越多", {
  sparse <- npoly_gen_Qc(J = 200, K = 5, p_attr = 0.05, seed = 4)
  dense  <- npoly_gen_Qc(J = 200, K = 5, p_attr = 0.50, seed = 4)
  expect_lt(mean(rowSums(sparse[, -(1:2)])), mean(rowSums(dense[, -(1:2)])))
})

test_that("生成数据的维度与取值范围", {
  Qc <- npoly_gen_Qc(J = 6, K = 3, seed = 5,
                     n_categories = c("2" = 2, "3" = 2, "4" = 2))
  d <- npoly_gen_data(Qc, N = 300, model = "DINA", gs.parm = c(0.1, 0.1), seed = 6)
  expect_equal(dim(d$dat), c(300L, 6L))
  expect_equal(dim(d$attribute), c(300L, 3L))
  expect_equal(dim(d$irp), c(6L, 8L))
  m <- as.vector(table(Qc[, 1]))
  for (j in seq_len(6L)) {
    expect_true(all(d$dat[, j] >= 0L))
    expect_true(all(d$dat[, j] <= m[j]))
  }
  expect_true(all(d$attribute %in% c(0L, 1L)))
})

test_that("g = s = 0 时，作答应严格等于该模式的 IRP", {
  Qc <- npoly_gen_Qc(J = 4, K = 3, seed = 7)
  d <- npoly_gen_data(Qc, N = 60, model = "DINA", gs.parm = c(0, 0), seed = 8)
  pats <- cdcat_patterns(3L)
  key  <- apply(pats, 1L, paste0, collapse = "")
  idx  <- match(apply(d$attribute, 1L, paste0, collapse = ""), key)
  expect_irp <- t(vapply(idx, function(a) d$irp[, a], integer(nrow(d$irp))))
  expect_identical(unname(expect_irp), unname(d$dat))
})

test_that("生成器与题库的 IRP 完全一致", {
  Qc <- npoly_gen_Qc(J = 5, K = 3, seed = 9)
  d  <- npoly_gen_data(Qc, N = 20, model = "DINA", gs.parm = c(0.1, 0.1), seed = 10)
  bank <- npoly_bank(Qc)
  expect_identical(unname(bank$irp), unname(d$irp))
})

test_that("猜测率越高，平均分越高", {
  Qc <- npoly_gen_Qc(J = 5, K = 3, seed = 11)
  lo <- npoly_gen_data(Qc, N = 500, model = "DINA", gs.parm = c(0.05, 0.15), seed = 12)
  hi <- npoly_gen_data(Qc, N = 500, model = "DINA", gs.parm = c(0.40, 0.15), seed = 12)
  expect_lt(mean(lo$dat), mean(hi$dat))
})

test_that("g / s 可以是按步给的长度 ΣS_j 向量", {
  Qc <- npoly_gen_qc <- npoly_gen_Qc(J = 3, K = 2, seed = 13)
  ns <- nrow(Qc)
  d <- npoly_gen_data(Qc, N = 50, model = "DINA", gs.parm = cbind(rep(0.1, ns), rep(0.1, ns)),
                      seed = 14)
  expect_equal(dim(d$dat), c(50L, 3L))
})

test_that("g / s 的校验", {
  Qc <- npoly_gen_Qc(J = 3, K = 2, seed = 15)
  expect_error(npoly_gen_data(Qc, N = 10, gs.parm = cbind(0.1, 0.2)),
               "one row per step")
  expect_error(npoly_gen_data(Qc, N = 10, gs.parm = c(1.5, 1.5)), "\\[0, 1\\]")
  expect_error(npoly_gen_data(Qc, N = 10, gs.parm = c(0.1, -0.1)), "\\[0, 1\\]")
  expect_error(npoly_gen_data(Qc, N = 0), "positive integer")
})

test_that("生成的 Qc 能直接建库", {
  Qc <- npoly_gen_Qc(J = 10, K = 3, seed = 16)
  bank <- npoly_bank(Qc)
  expect_equal(bank$J, 10L)
  expect_equal(bank$K, 3L)
})

## ---------------------------------------------------------------------------
## 生成模型的三种选择
## ---------------------------------------------------------------------------

test_that("DINA：每步的完成概率只有两个值", {
  Qc <- npoly_gen_Qc(J = 4, K = 3, seed = 20)
  d <- npoly_gen_data(Qc, N = 100, model = "DINA", gs.parm = c(0.15, 0.15), seed = 21)
  for (idx in seq_len(nrow(Qc))) {
    expect_lte(length(unique(round(d$p_step[idx, ], 6))), 2L)
  }
  expect_true(all(d$p_step %in% c(0.15, 0.85)))
})

test_that("DINO：多属性步的概率分布与 DINA 不同", {
  Qc <- npoly_gen_Qc(J = 4, K = 3, seed = 22)
  multi <- which(rowSums(Qc[, -(1:2)]) >= 2L)
  skip_if(length(multi) == 0L)
  d1 <- npoly_gen_data(Qc, N = 50, model = "DINA", gs.parm = c(0.15, 0.15), seed = 23)
  d2 <- npoly_gen_data(Qc, N = 50, model = "DINO", gs.parm = c(0.15, 0.15), seed = 23)
  idx <- multi[1]
  expect_false(identical(round(d1$p_step[idx, ], 6), round(d2$p_step[idx, ], 6)))
  ## DINO 的 "掌握" 集合更大（至少一个即可）
  expect_gte(sum(d2$p_step[idx, ] > 0.5), sum(d1$p_step[idx, ] > 0.5))
})

test_that("GDINA：p_step 等于传入的 catprob.parm", {
  Qc <- npoly_gen_Qc(J = 3, K = 2, seed = 24)
  cp <- lapply(seq_len(nrow(Qc)), function(s) {
    Kj <- sum(Qc[s, -(1:2)])
    seq(0.1, 0.9, length.out = 2^Kj)
  })
  d <- npoly_gen_data(Qc, N = 100, model = "GDINA", catprob.parm = cp, seed = 25)
  for (idx in seq_len(nrow(Qc))) {
    need <- which(Qc[idx, -(1:2)] == 1)
    Kj   <- length(need)
    sub  <- cdcat_patterns(Kj)
    keys <- apply(sub, 1L, paste0, collapse = "")
    fk   <- apply(cdcat_patterns(2)[, need, drop = FALSE], 1L, paste0,
                  collapse = "")
    expect_equal(unname(d$p_step[idx, ]),
                 as.numeric(cp[[idx]][match(fk, keys)]))
  }
})

test_that("GDINA 的报错路径", {
  Qc <- npoly_gen_Qc(J = 3, K = 2, seed = 26)
  expect_error(npoly_gen_data(Qc, N = 10, model = "GDINA"), "catprob")
  cp <- lapply(seq_len(nrow(Qc)), function(s) {
    Kj <- sum(Qc[s, -(1:2)]); seq(0.1, 0.9, length.out = 2^Kj)
  })
  bad <- cp; bad[[1]] <- 0.5
  expect_error(npoly_gen_data(Qc, N = 10, model = "GDINA", catprob.parm = bad),
               "must have length")
  bad2 <- cp; bad2[[1]][1] <- 1.5
  expect_error(npoly_gen_data(Qc, N = 10, model = "GDINA", catprob.parm = bad2),
               "\\[0, 1\\]")
})

test_that("model 参数本身要校验", {
  Qc <- npoly_gen_Qc(J = 3, K = 2, seed = 27)
  expect_error(npoly_gen_data(Qc, N = 10, model = "RRUM"))
})

test_that("g = s = 0 时 DINA 严格等于 IRP；DINO 只会更高", {
  Qc <- npoly_gen_Qc(J = 3, K = 2, seed = 28)
  pats <- cdcat_patterns(2L)
  key  <- apply(pats, 1L, paste0, collapse = "")

  d_dina <- npoly_gen_data(Qc, N = 40, model = "DINA", gs.parm = c(0, 0), seed = 29)
  idx <- match(apply(d_dina$attribute, 1L, paste0, collapse = ""), key)
  expi <- t(vapply(idx, function(a) d_dina$irp[, a], integer(nrow(d_dina$irp))))
  expect_identical(unname(expi), unname(d_dina$dat))

  ## DINO 的完成门槛更松（至少一个属性），所以得分只会 ≥ DINA
  d_dino <- npoly_gen_data(Qc, N = 40, model = "DINO", gs.parm = c(0, 0), seed = 29)
  expect_identical(unname(d_dino$attribute), unname(d_dina$attribute))
  expect_true(all(d_dino$dat >= d_dina$dat))
})
## ---------------------------------------------------------------------------
## restricted Qc：各步互不重叠且非空（论文 Table 1 的形态）
## ---------------------------------------------------------------------------

test_that("restricted：同一题的属性在各步之间互不重叠", {
  for (cfg in list(c(50L, 3L), c(50L, 5L), c(30L, 4L))) {
    Qc <- npoly_gen_Qc(J = cfg[1], K = cfg[2], seed = 31)
    A  <- Qc[, -(1:2), drop = FALSE]
    per <- split(seq_len(nrow(Qc)), Qc[, 1])
    expect_true(all(vapply(per, function(ii)
      all(colSums(A[ii, , drop = FALSE]) <= 1L), logical(1))))
  }
})

test_that("restricted：每个类别至少 1 个属性（不会全 0）", {
  for (p in c(0.05, 0.2, 0.5, 0.8)) {
    Qc <- npoly_gen_Qc(J = 100, K = 5, p_attr = p, seed = 32)
    expect_true(all(rowSums(Qc[, -(1:2)]) >= 1L))
  }
})

test_that("3 步 3 属性时，每题恰好是 A1/A2/A3 的一个排列", {
  Qc <- npoly_gen_Qc(J = 30, K = 3, n_categories = c("4" = 30), seed = 33)
  per <- split(seq_len(nrow(Qc)), Qc[, 1])
  A   <- Qc[, -(1:2), drop = FALSE]
  ## 每步恰好 1 个属性
  expect_true(all(vapply(per, function(ii)
    all(rowSums(A[ii, , drop = FALSE]) == 1L), logical(1))))
  ## 三个属性互不相同
  expect_true(all(vapply(per, function(ii) {
    w <- apply(A[ii, , drop = FALSE] == 1L, 1L, which)
    identical(as.integer(sort(w)), 1:3)
  }, logical(1))))
})

test_that("restricted = FALSE 时允许重叠", {
  Qc  <- npoly_gen_Qc(J = 30, K = 3, restricted = FALSE, seed = 34)
  per <- split(seq_len(nrow(Qc)), Qc[, 1])
  A   <- Qc[, -(1:2), drop = FALSE]
  expect_true(any(vapply(per, function(ii)
    any(colSums(A[ii, , drop = FALSE]) > 1L), logical(1))))
  expect_true(all(rowSums(A) >= 1L))
})

test_that("restricted 下属性数不超过 K，且等于各步行和", {
  Qc <- npoly_gen_Qc(J = 40, K = 4, seed = 35)
  per <- split(seq_len(nrow(Qc)), Qc[, 1])
  A   <- Qc[, -(1:2), drop = FALSE]
  for (ii in per) {
    expect_lte(sum(A[ii, , drop = FALSE]), 4L)
  }
})
## ---------------------------------------------------------------------------
## n_categories 的两种写法
## ---------------------------------------------------------------------------

test_that("n_categories 支持题目范围写法", {
  Qc <- npoly_gen_Qc(J = 150, K = 5,
                     n_categories = c("1:50" = 2, "51:100" = 3, "101:150" = 4),
                     seed = 41)
  steps <- as.vector(table(Qc[, 1]))
  expect_true(all(steps[1:50] == 1L))     # 2 类 -> 1 步
  expect_true(all(steps[51:100] == 2L))   # 3 类 -> 2 步
  expect_true(all(steps[101:150] == 3L))  # 4 类 -> 3 步
  expect_equal(nrow(Qc), 300L)
})

test_that("n_categories 的题数写法仍然可用", {
  Qc <- npoly_gen_Qc(J = 30, K = 4, n_categories = c("2" = 10, "3" = 20),
                     seed = 42)
  steps <- as.vector(table(Qc[, 1]))
  expect_true(all(steps[1:10] == 1L))
  expect_true(all(steps[11:30] == 2L))
})

test_that("n_categories 范围写法的报错", {
  ## 重叠
  expect_error(npoly_gen_Qc(J = 100, K = 5,
                            n_categories = c("1:60" = 2, "51:100" = 3)),
               "overlaps an earlier range")
  ## 没覆盖全
  expect_error(npoly_gen_Qc(J = 100, K = 5, n_categories = c("1:50" = 2)),
               "do not cover all items")
  ## 越界
  expect_error(npoly_gen_Qc(J = 50, K = 5, n_categories = c("1:60" = 2)),
               "out of bounds")
  ## lo > hi
  expect_error(npoly_gen_Qc(J = 50, K = 5, n_categories = c("40:10" = 2)),
               "out of bounds")
  ## 无法解析
  expect_error(npoly_gen_Qc(J = 50, K = 5, n_categories = c("a:b" = 2)),
               "Cannot parse item range")
  ## 混用两种写法
  expect_error(npoly_gen_Qc(J = 50, K = 5,
                            n_categories = c("1:25" = 2, "3" = 25)),
               "cannot mix item ranges")
  ## 类别数 < 2
  expect_error(npoly_gen_Qc(J = 10, K = 5, n_categories = c("1:10" = 1)),
               "must be at least 2")
})

test_that("n_categories 范围的边界：单题、整段", {
  Qc <- npoly_gen_Qc(J = 20, K = 4,
                     n_categories = c("1:1" = 2, "2:20" = 3), seed = 43)
  steps <- as.vector(table(Qc[, 1]))
  expect_equal(steps[1], 1L)
  expect_true(all(steps[2:20] == 2L))
  expect_equal(nrow(Qc), 39L)

  Qc2 <- npoly_gen_Qc(J = 20, K = 4, n_categories = c("1:20" = 3), seed = 44)
  expect_true(all(as.vector(table(Qc2[, 1])) == 2L))
})
test_that("n_categories 支持长度 J 的向量与标量", {
  v <- c(rep(2, 5), rep(3, 3), rep(2, 2))
  Qc <- npoly_gen_Qc(J = 10, K = 5, n_categories = v, seed = 45)
  expect_identical(as.vector(table(Qc[, 1])), c(rep(1L, 5), rep(2L, 3), rep(1L, 2)))

  Qs <- npoly_gen_Qc(J = 10, K = 5, n_categories = 3, seed = 46)
  expect_true(all(as.vector(table(Qs[, 1])) == 2L))

  expect_error(npoly_gen_Qc(J = 10, K = 5, n_categories = c(2, 3, 4)),
               "must have length 1 or J")
  expect_error(npoly_gen_Qc(J = 10, K = 5, n_categories = c(rep(2, 9), 1)),
               "must be at least 2")
})

test_that("n_categories 的报错给出可操作提示", {
  r1 <- tryCatch(npoly_gen_Qc(J = 10, K = 5,
                              n_categories = c("1:5" = 2, "6:8" = 3, "9:10" = 1)),
                 error = function(e) conditionMessage(e))
  expect_match(r1, "must be at least 2")

  r2 <- tryCatch(npoly_gen_Qc(J = 10, K = 5,
                              n_categories = c("2" = 2, "3" = 3, "4" = 1)),
                 error = function(e) conditionMessage(e))
  expect_match(r2, "names are category counts and values are item counts")
})
## ---------------------------------------------------------------------------
## att.dist 的四种属性分布
## ---------------------------------------------------------------------------

test_that("att.dist 支持四种属性分布", {
  Qc <- npoly_gen_qc4 <- npoly_gen_Qc(J = 3, K = 2, seed = 51)
  cp <- lapply(seq_len(nrow(Qc)), function(s) {
    Kj <- sum(Qc[s, -(1:2)])
    seq(0.1, 0.9, length.out = 2^Kj)
  })

  ## ① 均匀
  d1 <- npoly_gen_data(Qc, N = 400, model = "GDINA", catprob.parm = cp,
                       att.dist = "uniform", seed = 52)
  expect_equal(dim(d1$attribute), c(400L, 2L))
  expect_true(all(abs(colMeans(d1$attribute) - 0.5) < 0.12))

  ## ② 高阶
  set.seed(53); theta <- stats::rnorm(400)
  hop <- list(theta = theta,
              lambda = matrix(c(1.5, 1.2, -0.2, -0.1), 2, 2))
  d2 <- npoly_gen_data(Qc, N = 400, model = "GDINA", catprob.parm = cp,
                       att.dist = "higher.order", higher.order.parm = hop,
                       seed = 54)
  expect_equal(dim(d2$attribute), c(400L, 2L))
  expect_gt(stats::cor(d2$attribute)[1, 2], 0.1)

  ## ③ 多元正态
  mnp <- list(mean = c(0, 0), sigma = matrix(c(1, 0.6, 0.6, 1), 2, 2),
              cutoffs = c(0, 0))
  d3 <- npoly_gen_data(Qc, N = 400, model = "GDINA", catprob.parm = cp,
                       att.dist = "mvnorm", mvnorm.parm = mnp, seed = 55)
  expect_equal(dim(d3$attribute), c(400L, 2L))
  expect_gt(stats::cor(d3$attribute)[1, 2], 0.2)

  ## ④ 外部指定
  att <- matrix(c(0, 0, 1, 0, 0, 1, 1, 1), ncol = 2, byrow = TRUE)
  d4 <- npoly_gen_data(Qc, N = 4, model = "GDINA", catprob.parm = cp,
                       attribute = att, seed = 56)
  expect_identical(unname(d4$attribute), unname(att))
  expect_equal(nrow(d4$dat), 4L)
})
test_that("单题 Qc 生成数据要给出明确报错（GDINA 的限制）", {
  Qc1 <- rbind(c(1, 1, 1, 0))
  expect_error(npoly_gen_data(Qc1, N = 5, model = "DINA", gs.parm = c(0.15, 0.15)),
               "needs at least 2 items")
  ## 两题就正常
  Qc2 <- rbind(c(1, 1, 1, 0), c(2, 1, 1, 0))
  expect_silent(npoly_gen_data(Qc2, N = 5, model = "DINA", gs.parm = c(0.15, 0.15)))
})