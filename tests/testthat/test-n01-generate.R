## n01 数据生成：由参数模型生成，参数由外部给出
## n01 data generation: parametric model, external parameters

Q3 <- rbind(c(1, 0, 0), c(0, 1, 0), c(0, 0, 1), c(1, 1, 0), c(1, 0, 1),
            c(0, 1, 1), c(1, 1, 1))
gs3 <- cbind(g = rep(0.2, 7), s = rep(0.1, 7))

test_that("n01_gen_data() 只用外部参数", {
  d <- n01_gen_data(Q3, N = 40, model = "DINA", gs.parm = gs3, seed = 1)
  expect_equal(dim(d$dat), c(40L, 7L))
  expect_equal(dim(d$attribute), c(40L, 3L))
  expect_true(all(d$dat %in% c(0L, 1L)))
  expect_true(!is.null(d$fit))
})

test_that("三种参数形式都支持", {
  d1 <- n01_gen_data(Q3, N = 30, model = "DINA", gs.parm = gs3, seed = 2)
  d2 <- n01_gen_data(Q3, N = 30, model = "DINA", seed = 2,
                     delta.parm = d1$fit$delta.parm)
  d3 <- n01_gen_data(Q3, N = 30, model = "DINA", seed = 2,
                     catprob.parm = d1$fit$catprob.parm)
  expect_equal(mean(d1$dat), mean(d2$dat), tolerance = 0.05)
  expect_equal(mean(d1$dat), mean(d3$dat), tolerance = 0.05)
})

test_that("支持多种模型", {
  for (mdl in c("DINA", "DINO", "GDINA", "ACDM", "LLM", "RRUM")) {
    d <- n01_gen_data(Q3, N = 20, model = mdl, gs.parm = gs3, seed = 3)
    expect_equal(dim(d$dat), c(20L, 7L), info = mdl)
    expect_true(all(d$dat %in% c(0L, 1L)), info = mdl)
  }
})

test_that("gs.parm 的三种写法等价", {
  a <- n01_gen_data(Q3, N = 20, gs.parm = c(0.2, 0.1), seed = 4)
  b <- n01_gen_data(Q3, N = 20, gs.parm = gs3, seed = 4)
  cc <- n01_gen_data(Q3, N = 20, gs.parm = cbind(0.2, 0.1), seed = 4)
  expect_identical(a$dat, b$dat)
  expect_identical(cc$dat, b$dat)
})

test_that("参数校验", {
  expect_error(n01_gen_data(Q3, N = 10), "must be supplied from outside")
  expect_error(n01_gen_data(Q3, N = 10, gs.parm = gs3, delta.parm = list()),
               "Supply only one of")
  expect_error(n01_gen_data(Q3, N = 10, gs.parm = c(0.2, 0.1, 0.3)), "vector of length 2")
  expect_error(n01_gen_data(Q3, N = 10, gs.parm = cbind(0.2, 0.1, 0.3)), "two columns")
  expect_error(n01_gen_data(Q3, N = 0, gs.parm = gs3), "N")
})

test_that("生成的属性真值能对上模式表", {
  d <- n01_gen_data(Q3, N = 30, model = "DINA", gs.parm = gs3, seed = 5)
  ks <- cdcat_patterns(3)
  id <- cdcat_pattern_id(d$attribute[1, ], ks)
  expect_false(is.na(id))
})
test_that("n01_gen_Q() 生成合法 Q", {
  Q <- n01_gen_Q(K = 4, J = 30, seed = 1)
  expect_equal(dim(Q), c(30L, 4L))
  expect_true(all(Q %in% c(0, 1)))
  expect_true(all(rowSums(Q) >= 1))
  expect_true(all(colSums(Q) >= 1))
  expect_equal(unname(Q[1:4, ]), diag(4L))
})

test_that("n01_gen_Q() 在 K < 3 时也能自己抽", {
  for (k in 1:3) {
    Q <- n01_gen_Q(K = k, J = 10, seed = 1)
    expect_equal(dim(Q), c(10L, k))
    expect_true(max(rowSums(Q)) <= k)
  }
})

test_that("n01_gen_Q() 校验参数", {
  expect_error(n01_gen_Q(5, 3), "must be at least")
  expect_error(n01_gen_Q(2, 10, prop_att = c(1, 2)), "The sum of")
  expect_error(n01_gen_Q(3, 10, prop_att = c(1, 2, 3, 4)), "cannot be longer than")
  expect_error(n01_gen_Q(3, 10, prop_att = c(1, 3, 6)), "must be at least K")
})

test_that("数据生成流程：Q -> 数据 -> 题库 -> 标定", {
  Q <- n01_gen_Q(K = 3, J = 9, seed = 1)
  d <- n01_gen_data(Q, N = 60, model = "DINA", gs.parm = c(0.2, 0.1), seed = 2)

  ## 第二步：题库（只有 Q）
  bank <- n01_bank(Q)
  expect_s3_class(bank, "n01_bank")
  expect_null(bank$eta_w)

  ## 第三步：GNPC 标定后补 eta_w
  skip_if_not_installed("cdmTools")
  cal  <- n01_gnpc_fit(d$dat, Q)
  bank2 <- n01_bank(Q, eta_w = cal$eta_w)
  expect_equal(dim(bank2$eta_w), c(9L, 8L))
})

test_that("n01_gen_Q() probability mode: shape, coverage, reproducibility", {
  Q <- n01_gen_Q(K = 5, J = 40, p_attr = 0.25, seed = 11)
  expect_identical(dim(Q), c(40L, 5L))
  expect_identical(colnames(Q), paste0("A", 1:5))
  ## every row measures at least one attribute, every column is measured
  expect_true(all(rowSums(Q) >= 1L))
  expect_true(all(colSums(Q) >= 1L))
  expect_true(all(Q %in% c(0L, 1L)))
  ## same seed reproduces, a different seed does not
  expect_identical(Q, n01_gen_Q(K = 5, J = 40, p_attr = 0.25, seed = 11))
  expect_false(identical(Q, n01_gen_Q(K = 5, J = 40, p_attr = 0.25, seed = 12)))
  ## the fallback counter is recorded and stays at zero for a sensible p_attr
  expect_identical(attr(Q, "n_fallback"), 0L)
})

test_that("n01_gen_Q() probability mode: qid still pins the identity block", {
  A <- n01_gen_Q(K = 4, J = 20, p_attr = 0.4, seed = 13)
  ident <- matrix(0L, 4L, 4L)
  diag(ident) <- 1L
  expect_identical(unname(A[1:4, ]), ident)
  B <- n01_gen_Q(K = 4, J = 20, p_attr = 0.4, qid = FALSE, seed = 13)
  expect_true(all(rowSums(B) >= 1L))
  expect_true(any(rowSums(B) == 1L))
})

test_that("n01_gen_Q() probability mode: larger p_attr means denser items", {
  mean_att <- function(p) {
    vapply(1:5,
           function(s) mean(rowSums(n01_gen_Q(K = 5, J = 200, p_attr = p, seed = s))),
           numeric(1))
  }
  expect_lt(mean(mean_att(0.15)), mean(mean_att(0.50)))
  ## at K = 5, p_attr = 0.2 the share of single-attribute items (about 0.6 in
  ## theory) is far above the count design, which gives K / J = 0.025
  Q <- n01_gen_Q(K = 5, J = 200, p_attr = 0.20, seed = 21)
  expect_gt(mean(rowSums(Q) == 1L), 0.5)
})

test_that("n01_gen_Q() probability mode validates its arguments", {
  expect_error(n01_gen_Q(K = 3, J = 10, prop_att = c(3, 7), p_attr = 0.3),
               "not both")
  expect_error(n01_gen_Q(K = 3, J = 10, p_attr = 0), "p_attr")
  expect_error(n01_gen_Q(K = 3, J = 10, p_attr = 1), "p_attr")
  expect_error(n01_gen_Q(K = 3, J = 10, p_attr = c(0.2, 0.3)), "p_attr")
  expect_error(n01_gen_Q(K = 3, J = 10, p_attr = 0.3, max_attempts = 0),
               "max_attempts")
})
