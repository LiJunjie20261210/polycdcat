## Q 矩阵、题库、作答数据的生成
## Q-matrix, item bank and response generation
##
## 核心约定：生成作答数据只吃外部的 Q + 模型 + 参数，**不读题库**。
## Core convention: responses come from Q + model + external parameters, and
## generation never reads a bank.

Q3 <- rbind(c(1, 0, 0), c(0, 1, 0), c(0, 0, 1), c(1, 1, 0), c(1, 0, 1),
            c(0, 1, 1), c(1, 1, 1))
gs3 <- cbind(g = rep(0.2, 7), s = rep(0.1, 7))

test_that("p01_gen_Q() 生成合法 Q / generates a valid Q", {
  Q <- p01_gen_Q(K = 4, J = 30, seed = 1)
  expect_equal(dim(Q), c(30L, 4L))
  expect_true(all(Q %in% c(0, 1)))
  expect_true(all(rowSums(Q) >= 1))
  expect_true(all(colSums(Q) >= 1))
  ## 前 K 题是单位阵 / the first K items form the identity block
  expect_equal(unname(Q[1:4, ]), diag(4L))
})

test_that("p01_gen_Q() 在 K < 3 时也能自己抽", {
  for (K in 1:3) {
    Q <- p01_gen_Q(K = K, J = 10, seed = 1)
    expect_equal(dim(Q), c(10L, K))
    expect_true(all(colSums(Q) >= 1))
    expect_true(max(rowSums(Q)) <= K)
  }
  expect_equal(p01_gen_Q(K = 1, J = 5, seed = 1),
               matrix(1L, 5, 1, dimnames = list(NULL, "A1")))
})

test_that("p01_gen_Q() 校验参数 / validates its arguments", {
  expect_error(p01_gen_Q(5, 3), "fewer items")
  expect_error(p01_gen_Q(2, 10, prop_att = c(1, 2)), "must sum to J")
  expect_error(p01_gen_Q(3, 10, prop_att = c(1, 2, 3, 4)),
               "cannot be longer than K")
  expect_error(p01_gen_Q(3, 10, prop_att = c(1, 3, 6)),
               "must be at least K")
  expect_error(p01_gen_Q(2, 10, prop_att = c(2.5, 7.5)),
               "non-negative integers")
})

test_that("p01_gen_data() 只用外部参数，第一个参数是 Q 而不是题库", {
  d <- p01_gen_data(Q3, N = 40, model = "DINA", gs.parm = gs3, seed = 1)
  expect_equal(dim(d$dat), c(40L, 7L))
  expect_equal(dim(d$attribute), c(40L, 3L))
  expect_true(all(d$dat %in% c(0L, 1L)))
  ## 传题库会报错（说明它不认题库）/ passing a bank is rejected
  bank <- p01_gen_bank(Q3, gs.parm = gs3)
  expect_error(p01_gen_data(bank, N = 10, gs.parm = gs3), "Q")
})

test_that("p01_gen_data() 支持三种参数形式", {
  d1 <- p01_gen_data(Q3, N = 30, model = "DINA", gs.parm = gs3, seed = 2)
  d2 <- p01_gen_data(Q3, N = 30, model = "DINA", seed = 2,
                     delta.parm = d1$fit$delta.parm)
  d3 <- p01_gen_data(Q3, N = 30, model = "DINA", seed = 2,
                     catprob.parm = d1$fit$catprob.parm)
  expect_equal(dim(d2$dat), c(30L, 7L))
  expect_equal(dim(d3$dat), c(30L, 7L))
  ## 参数等价时，平均得分率应几乎相同 / equivalent parameters, same difficulty
  expect_equal(mean(d1$dat), mean(d2$dat), tolerance = 0.05)
  expect_equal(mean(d1$dat), mean(d3$dat), tolerance = 0.05)
})

test_that("p01_gen_data() 支持多种模型 / supports several models", {
  for (mdl in c("DINA", "DINO", "GDINA", "ACDM", "LLM", "RRUM")) {
    d <- p01_gen_data(Q3, N = 20, model = mdl, gs.parm = gs3, seed = 3)
    expect_equal(dim(d$dat), c(20L, 7L), info = mdl)
    expect_true(all(d$dat %in% c(0L, 1L)), info = mdl)
  }
})

test_that("p01_gen_data() 的 gs.parm 可以是长度 2 的向量", {
  d_vec <- p01_gen_data(Q3, N = 20, gs.parm = c(0.2, 0.1), seed = 4)
  d_mat <- p01_gen_data(Q3, N = 20, gs.parm = gs3, seed = 4)
  expect_identical(d_vec$dat, d_mat$dat)
  ## 一行矩阵也会被循环到 J 行 / a single-row matrix is recycled to J rows
  d_row <- p01_gen_data(Q3, N = 20, gs.parm = cbind(0.2, 0.1), seed = 4)
  expect_identical(d_row$dat, d_mat$dat)
})

test_that("p01_gen_data() 每次只接受一种参数", {
  expect_error(p01_gen_data(Q3, N = 10), "Supply one of `gs.parm`")
  expect_error(p01_gen_data(Q3, N = 10, gs.parm = gs3,
                            delta.parm = list()), "Supply only one of")
  expect_error(p01_gen_data(Q3, N = 10, gs.parm = c(0.2, 0.1, 0.3)),
               "vector of length 2")
  expect_error(p01_gen_data(Q3, N = 10, gs.parm = cbind(0.2, 0.1, 0.3)),
               "must have two columns")
})

test_that("p01_gen_bank() 用同一套参数建题库", {
  bank <- p01_gen_bank(Q3, model = "DINA", gs.parm = gs3)
  expect_s3_class(bank, "p01_bank")
  expect_identical(bank$params, "known")
  expect_equal(dim(bank$p1), c(7L, 8L))
  ## 题库里不再保存 g/s —— 生成数据不依赖题库
  ## the bank no longer keeps g / s; generation does not depend on the bank
  expect_false("gs" %in% names(bank))
  ## 第 1 题测 A1。行序按"掌握属性个数"分组：
  ##   attributepattern(3) = 000,100,010,001,110,101,011,111
  ## 所以 A1 = 1 的是第 2、5、6、8 个模式
  expect_equal(bank$p1[1, ],
               c(0.2, 0.9, 0.2, 0.2, 0.9, 0.9, 0.2, 0.9))
  ## 第 7 题测三个属性：只有 111 模式全掌握
  expect_equal(bank$p1[7, 8], 0.9)
  expect_equal(bank$p1[7, 1], 0.2)
})

test_that("p01_gen_bank() 与 p01_gen_data() 用的是同一份参数", {
  ## 注意：G-DINA / A-CDM / LLM 只给 g/s 时，中间模式的参数由 GDINA 随机生成，
  ## 两次调用会不一样；要完全可复现就传 delta.parm（下面第二段）。
  ## Note: with G-DINA / A-CDM / LLM and only g/s, the intermediate parameters
  ## are drawn randomly by GDINA, so two calls differ. Pass delta.parm for full
  ## control (second block below).
  bank <- p01_gen_bank(Q3, model = "DINA", gs.parm = gs3)
  d    <- p01_gen_data(Q3, N = 10, model = "DINA", gs.parm = gs3, seed = 5)
  ## 把 simGDINA 的 catprob.parm 按 Q 铺开，应与题库的 p1 完全一致
  ## Projecting the simulated catprob.parm onto the patterns must give bank$p1
  expect_equal(p01_bank(Q3, .p01_p1_from_catprob(Q3, d$fit$catprob.parm))$p1,
               bank$p1)

  ## 给了 delta.parm 就一定可复现 / deterministic once delta.parm is given
  dg   <- p01_gen_data(Q3, N = 5, model = "GDINA", gs.parm = gs3, seed = 9)
  bank_g <- p01_gen_bank(Q3, model = "GDINA", delta.parm = dg$fit$delta.parm)
  ## delta.parm 往返有 ~5e-5 的舍入（GDINA 内部保留位数），不是逻辑差异
  ## the delta round trip carries ~5e-5 rounding inside GDINA
  expect_equal(bank_g$p1,
               p01_bank(Q3, .p01_p1_from_catprob(Q3, dg$fit$catprob.parm))$p1,
               tolerance = 1e-4)
})

test_that("p01_gen_bank() 可以不给 Q，自己抽", {
  b <- p01_gen_bank(K = 3, J = 12, gs.parm = c(0.15, 0.10), seed = 1)
  expect_equal(b$J, 12L)
  expect_equal(b$K, 3L)
})

test_that("p01_gen_bank() 也支持 delta.parm / catprob.parm", {
  d  <- p01_gen_data(Q3, N = 5, model = "DINA", gs.parm = gs3, seed = 6)
  b1 <- p01_gen_bank(Q3, model = "DINA", delta.parm = d$fit$delta.parm)
  b2 <- p01_gen_bank(Q3, model = "DINA", catprob.parm = d$fit$catprob.parm)
  expect_equal(b1$p1, b2$p1)
  expect_equal(b1$p1, p01_gen_bank(Q3, model = "DINA", gs.parm = gs3)$p1)
})

test_that("p01_gen_bank() 校验参数", {
  ## g + s >= 1 由 GDINA 拒收 / g + s >= 1 is rejected by GDINA
  expect_error(p01_gen_bank(Q3, gs.parm = c(0.6, 0.5)), "1-s-g<0")
  expect_error(p01_gen_bank(Q3, gs.parm = cbind(0.2, 0.1, 0.3)),
               "must have two columns")
  expect_error(p01_gen_bank(Q3), "Supply one of `gs.parm`")
})

test_that("p01_gen_Q() probability mode: shape, coverage, reproducibility", {
  Q <- p01_gen_Q(K = 5, J = 40, p_attr = 0.25, seed = 11)
  expect_identical(dim(Q), c(40L, 5L))
  expect_identical(colnames(Q), paste0("A", 1:5))
  expect_true(all(rowSums(Q) >= 1L))
  expect_true(all(colSums(Q) >= 1L))
  expect_true(all(Q %in% c(0L, 1L)))
  expect_identical(Q, p01_gen_Q(K = 5, J = 40, p_attr = 0.25, seed = 11))
  expect_false(identical(Q, p01_gen_Q(K = 5, J = 40, p_attr = 0.25, seed = 12)))
  expect_identical(attr(Q, "n_fallback"), 0L)
})

test_that("p01_gen_Q() probability mode: qid still pins the identity block", {
  A <- p01_gen_Q(K = 4, J = 20, p_attr = 0.4, seed = 13)
  ident <- matrix(0L, 4L, 4L)
  diag(ident) <- 1L
  expect_identical(unname(A[1:4, ]), ident)
  B <- p01_gen_Q(K = 4, J = 20, p_attr = 0.4, qid = FALSE, seed = 13)
  expect_true(all(rowSums(B) >= 1L))
  expect_true(any(rowSums(B) == 1L))
})

test_that("p01_gen_Q() probability mode: larger p_attr means denser items", {
  mean_att <- function(p) {
    vapply(1:5,
           function(s) mean(rowSums(p01_gen_Q(K = 5, J = 200, p_attr = p, seed = s))),
           numeric(1))
  }
  expect_lt(mean(mean_att(0.15)), mean(mean_att(0.50)))
  Q <- p01_gen_Q(K = 5, J = 200, p_attr = 0.20, seed = 21)
  expect_gt(mean(rowSums(Q) == 1L), 0.5)
})

test_that("p01_gen_Q() probability mode validates its arguments", {
  expect_error(p01_gen_Q(K = 3, J = 10, prop_att = c(3, 7), p_attr = 0.3),
               "not both")
  expect_error(p01_gen_Q(K = 3, J = 10, p_attr = 0), "p_attr")
  expect_error(p01_gen_Q(K = 3, J = 10, p_attr = 1), "p_attr")
  expect_error(p01_gen_Q(K = 3, J = 10, p_attr = c(0.2, 0.3)), "p_attr")
  expect_error(p01_gen_Q(K = 3, J = 10, p_attr = 0.3, max_attempts = 0),
               "max_attempts")
})
