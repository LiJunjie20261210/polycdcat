## 主循环与结果对象

make_run_data <- function(bank, N = 30, seed = 1) {
  set.seed(seed)
  J <- bank$J
  truth <- bank$ks[sample.int(nrow(bank$ks), N, replace = TRUE), , drop = FALSE]
  dat <- t(vapply(seq_len(N), function(i) {
    id <- cdcat_pattern_id(truth[i, ], bank$ks)
    stats::rbinom(J, 1L, bank$p1[, id])
  }, integer(J)))
  list(dat = dat, truth = truth)
}

test_that("p01_run() 跑完一个定长条件", {
  bank <- bank_k2()
  d <- make_run_data(bank)
  out <- p01_run(bank, d$dat, selection = "PWKL", estimator = "MAP",
                 termination = p01_stop_fixed(3), truth = d$truth, seed = 1)
  expect_s3_class(out, "p01_result")
  expect_equal(dim(out$est), c(30L, 2L))
  expect_equal(dim(out$post), c(30L, 4L))
  expect_equal(out$test_length, rep(3L, 30))
  expect_true(all(vapply(out$administered, length, integer(1)) == 3L))
  expect_equal(rowSums(out$post), rep(1, 30))
  expect_true(all(out$est %in% c(0L, 1L)))
})

test_that("同一个种子给出同样的结果", {
  bank <- bank_k2()
  d <- make_run_data(bank)
  a <- p01_run(bank, d$dat, termination = p01_stop_fixed(3), seed = 42)
  b <- p01_run(bank, d$dat, termination = p01_stop_fixed(3), seed = 42)
  expect_identical(a$administered, b$administered)
  expect_identical(a$est, b$est)
})

test_that("p01_run() 校验数据与规则", {
  bank <- bank_k2()
  d <- make_run_data(bank)
  expect_error(p01_run(list(), d$dat), "p01_bank")
  expect_error(p01_run(bank, d$dat[, 1:2]), "`data` has 2 columns")
  expect_error(p01_run(bank, matrix("a", 2, 3)), "must be a numeric matrix")
  bad <- d$dat; bad[1, 1] <- NA
  expect_error(p01_run(bank, bad), "NA")
  bad2 <- d$dat; bad2[1, 1] <- 2
  expect_error(p01_run(bank, bad2), "may only contain 0 and 1")
  expect_error(p01_run(bank, d$dat, termination = list()), "p01_stop")
  expect_error(p01_run(bank, d$dat, selection = "NPS"),
               "Unknown item selection method")
  expect_error(p01_run(bank, d$dat, estimator = "XXX"), "arg")
  expect_error(p01_run(bank, d$dat, prior = c(1, 1)), "prior")
  expect_error(p01_run(bank, d$dat, truth = d$truth[1:5, ]), "truth")
})

test_that("定长超过题库题数直接报错", {
  bank <- bank_k2()
  d <- make_run_data(bank)
  expect_error(p01_run(bank, d$dat, termination = p01_stop_fixed(99)),
               "exceeds the number of items in the bank")
})

test_that("Q / R 启动规则能跑，并且前 K 题固定", {
  bank <- bank_k2()
  d <- make_run_data(bank)
  set.seed(1)
  out_q <- p01_run(bank, d$dat, selection = "PWKL", start = "Q",
                   termination = p01_stop_fixed(2), seed = 1)
  ## Q 规则下第 1 题的目标是 e1，题库里只有第 1 题恰好测 A1
  expect_true(all(vapply(out_q$administered, `[`, integer(1), 1L) == 1L))
  out_r <- p01_run(bank, d$dat, selection = "PWKL", start = "R",
                   termination = p01_stop_fixed(2), seed = 1)
  expect_s3_class(out_r, "p01_result")
})

test_that("p01_startup_target() / p01_startup_score()", {
  bank <- bank_k2()
  ctx <- .p01_ctx(bank)
  expect_equal(p01_startup_target(bank, "Q", ctx, 1L), c(1L, 0L))
  expect_equal(p01_startup_target(bank, "Q", ctx, 2L), c(0L, 1L))
  expect_equal(p01_startup_target(bank, "R", ctx, 1L), c(1L, 0L))
  R2 <- matrix(c(0L, 1L, 0L, 1L), 2L, byrow = TRUE)
  expect_equal(p01_startup_target(bank, "R", ctx, 2L, R = R2), c(0L, 1L))
  expect_equal(p01_startup_target(bank, "R", ctx, 1L, R = R2), c(0L, 1L))
  expect_equal(p01_startup_score(bank, c(1, 0)), c(1, 0, 0))
  expect_equal(p01_startup_score(bank, c(1, 1)), c(0, 0, 1))
})

test_that("结果对象的方法可用", {
  bank <- bank_k2()
  d <- make_run_data(bank)
  out <- p01_run(bank, d$dat, termination = p01_stop_fixed(3),
                 truth = d$truth, seed = 1)
  expect_output(print(out), "<p01_result>")
  s <- summary(out)
  expect_s3_class(s, "summary.p01_result")
  expect_output(print(s), "PMR")
  df <- as.data.frame(out)
  expect_equal(nrow(df), 30L)
  expect_true("test_length" %in% names(df))
})

test_that("变长规则给出的题量可以不同", {
  bank <- bank_k2()
  d <- make_run_data(bank, N = 20)
  out <- p01_run(bank, d$dat, termination = p01_stop_dual(0.5, 0.5, 3),
                 seed = 1)
  expect_true(all(out$test_length >= 1))
  expect_true(all(out$test_length <= 10))
})

test_that("first_item 固定首题（p01）", {
  Q  <- p01_gen_Q(K = 3, J = 10, seed = 401)
  gs <- c(0.15, 0.15)
  b  <- p01_gen_bank(Q, model = "DINA", gs.parm = gs)
  d  <- p01_gen_data(Q, N = 40, model = "DINA", gs.parm = gs, seed = 402)
  set.seed(403); fi <- sample.int(10, 40, replace = TRUE)

  o <- p01_run(b, d$dat, selection = "PWKL", termination = p01_stop_fixed(4L),
               truth = d$attribute, first_item = fi, seed = 404)
  expect_identical(vapply(o$administered, function(a) a[1], integer(1)),
                   as.integer(fi))
  expect_identical(as.integer(o$first_item), as.integer(fi))

  ## 不同方法用同一批首题 -> 首题相同
  o2 <- p01_run(b, d$dat, selection = "KL", termination = p01_stop_fixed(4L),
                truth = d$attribute, first_item = fi, seed = 404)
  expect_identical(vapply(o$administered, function(a) a[1], integer(1)),
                   vapply(o2$administered, function(a) a[1], integer(1)))

  ## 校验
  expect_error(p01_run(b, d$dat, termination = p01_stop_fixed(3L),
                       first_item = rep(99L, 40)), "1\\.\\.10")
  expect_error(p01_run(b, d$dat, termination = p01_stop_fixed(3L),
                       first_item = 1L), "1\\.\\.10")

  ## 不给时行为不变
  a <- p01_run(b, d$dat, termination = p01_stop_fixed(3L), seed = 405)
  expect_null(a$first_item)

  ## 与 Q 启动共存
  expect_silent(p01_run(b, d$dat, termination = p01_stop_fixed(4L),
                        start = "Q", first_item = fi, seed = 406))
})
test_that("first_item 不会减少 Q/R 的启动步数", {
  Q  <- p01_gen_Q(K = 3, J = 30, seed = 421)
  gs <- c(0.15, 0.15)
  b  <- p01_gen_bank(Q, model = "DINA", gs.parm = gs)
  d  <- p01_gen_data(Q, N = 10, model = "DINA", gs.parm = gs, seed = 422)
  fi <- rep(7L, 10)

  ## 不固定首题：前 K 题各瞄准一个属性
  o0 <- p01_run(b, d$dat, termination = p01_stop_fixed(3L), start = "R",
                args = list(R = diag(3)), seed = 423)
  q0 <- Q[o0$administered[[1]][1:3], , drop = FALSE]
  expect_true(all(colSums(q0) >= 1))          # 三个属性都被覆盖

  ## 固定首题：K 个启动步仍然保留 -> 前 K+1 题里三个属性也都覆盖
  o1 <- p01_run(b, d$dat, termination = p01_stop_fixed(4L), start = "R",
                args = list(R = diag(3)), first_item = fi, seed = 423)
  expect_identical(o1$administered[[1]][1], 7L)
  q1 <- Q[o1$administered[[1]][1:4], , drop = FALSE]
  expect_true(all(colSums(q1) >= 1))
})

test_that("不传 first_item 时 Q 启动仍覆盖全部属性", {
  Q  <- p01_gen_Q(K = 3, J = 30, seed = 431)
  gs <- c(0.15, 0.15)
  b  <- p01_gen_bank(Q, model = "DINA", gs.parm = gs)
  d  <- p01_gen_data(Q, N = 10, model = "DINA", gs.parm = gs, seed = 432)
  o  <- p01_run(b, d$dat, termination = p01_stop_fixed(6L), start = "Q", seed = 433)

  ## 前 K 题的 Q 覆盖全部 K 个属性（Q 规则的定义）
  q <- Q[o$administered[[1]][1:3], , drop = FALSE]
  expect_true(all(colSums(q) >= 1))
  ## 且启动相位恰好 3 题：第 4 题由正常选题接手，不与前 3 题重复
  expect_length(unique(o$administered[[1]][1:4]), 4L)
})

test_that("R 的两种传法等價，结果是 time 与 elapsed 并存", {
  Q  <- p01_gen_Q(K = 3, J = 10, seed = 441)
  gs <- c(0.15, 0.15)
  b  <- p01_gen_bank(Q, model = "DINA", gs.parm = gs)
  d  <- p01_gen_data(Q, N = 20, model = "DINA", gs.parm = gs, seed = 442)

  o1 <- p01_run(b, d$dat, termination = p01_stop_fixed(3L), start = "R",
                R = diag(3), seed = 443)
  o2 <- p01_run(b, d$dat, termination = p01_stop_fixed(3L), start = "R",
                args = list(R = diag(3)), seed = 443)
  expect_identical(o1$administered, o2$administered)

  ## 时间字段：两个名字指向同一个值
  expect_true(!is.null(o1$time) && !is.null(o1$elapsed))
  expect_equal(o1$time, o1$elapsed)
})

test_that("indices 的 over 参数（p01）", {
  Q  <- p01_gen_Q(K = 3, J = 10, seed = 451)
  gs <- c(0.15, 0.15)
  b  <- p01_gen_bank(Q, model = "DINA", gs.parm = gs)
  d  <- p01_gen_data(Q, N = 30, model = "DINA", gs.parm = gs, seed = 452)
  o  <- p01_run(b, d$dat, termination = p01_stop_fixed(4L), seed = 453)

  expect_true("over_02" %in% names(p01_indices(o)))
  expect_true("over_05" %in% names(p01_indices(o, over = 0.05)))
  expect_true("over_30" %in% names(p01_indices(o, over = 0.3)))
})