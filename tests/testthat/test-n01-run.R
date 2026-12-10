## 主循环与结果对象 / main loop and result object

make_gen <- function(N = 30, seed = 1) {
  Q <- n01_gen_Q(K = 3, J = 12, seed = 1)
  d <- n01_gen_data(Q, N = N, model = "DINA", gs.parm = c(0.2, 0.1), seed = seed)
  list(Q = Q, dat = d$dat, truth = d$attribute)
}

test_that("n01_run() 跑完一个定长条件", {
  g <- make_gen()
  bank <- n01_bank(g$Q)
  out <- n01_run(bank, g$dat, selection = "DWIR", estimator = "npc",
                 termination = n01_stop_fixed(5), truth = g$truth, seed = 3)
  expect_s3_class(out, "n01_result")
  expect_equal(dim(out$est), c(30L, 3L))
  expect_equal(out$test_length, rep(5L, 30))
  expect_equal(dim(out$weights), c(30L, 8L))
  expect_true(all(out$est %in% c(0L, 1L)))
  expect_true(all(abs(rowSums(out$weights) - 1) < 1e-8))
})

test_that("同一种子结果可复现", {
  g <- make_gen()
  bank <- n01_bank(g$Q)
  a <- n01_run(bank, g$dat, selection = "DWIR", termination = n01_stop_fixed(5),
               seed = 42)
  b <- n01_run(bank, g$dat, selection = "DWIR", termination = n01_stop_fixed(5),
               seed = 42)
  expect_identical(a$administered, b$administered)
  expect_identical(a$est, b$est)
})

test_that("框架配对：estimator 与 selection 必须一致", {
  g <- make_gen()
  bank <- n01_bank(g$Q)
  expect_error(n01_run(bank, g$dat, selection = "GNPS", estimator = "npc"),
               "does not match estimator")
  ## gnpc 方法 + gnpc 估计器，但题库没有 eta_w
  expect_error(n01_run(bank, g$dat, selection = "GNPS", estimator = "gnpc"),
               "eta_w")
})

test_that("数据与参数校验", {
  g <- make_gen()
  bank <- n01_bank(g$Q)
  expect_error(n01_run(list(), g$dat), "n01_bank")
  expect_error(n01_run(bank, g$dat[, 1:5]), "columns but the bank")
  expect_error(n01_run(bank, matrix("a", 2, 3)), "numeric matrix")
  bad <- g$dat; bad[1, 1] <- NA
  expect_error(n01_run(bank, bad), "NA")
  bad2 <- g$dat; bad2[1, 1] <- 2
  expect_error(n01_run(bank, bad2), "only contain 0 and 1")
  expect_error(n01_run(bank, g$dat, termination = list()), "n01_stop")
  expect_error(n01_run(bank, g$dat, selection = "NPS2"), "Unknown item selection method")
  expect_error(n01_run(bank, g$dat, termination = n01_stop_fixed(99)),
               "exceeds the bank size")
  expect_error(n01_run(bank, g$dat, truth = g$truth[1:3, ]), "truth")
  expect_error(n01_run(bank, g$dat, curve = "yes"), "TRUE")
})

test_that("三种启动规则都能跑", {
  g <- make_gen()
  bank <- n01_bank(g$Q)
  for (st in c("random", "Q", "R")) {
    out <- n01_run(bank, g$dat, selection = "DWIR", start = st,
                   termination = n01_stop_fixed(4), seed = 5)
    expect_s3_class(out, "n01_result")
    expect_true(all(out$test_length == 4L))
  }
})

test_that("变长规则给出不同题量", {
  g <- make_gen(N = 20)
  bank <- n01_bank(g$Q)
  out <- n01_run(bank, g$dat, selection = "DWIR",
                 termination = n01_stop_drdsm(0.6, 0.5, max_length = 10),
                 seed = 6)
  expect_true(all(out$test_length >= 1))
  expect_true(all(out$test_length <= 10))
})

test_that("GNPC 框架能跑（需要 eta_w）", {
  skip_if_not_installed("cdmTools")
  g <- make_gen(N = 40)
  cal <- n01_gnpc_fit(g$dat[1:20, ], g$Q)
  bank <- n01_bank(g$Q, eta_w = cal$eta_w)
  out <- n01_run(bank, g$dat, selection = "GNDBS", estimator = "gnpc",
                 termination = n01_stop_fixed(4), truth = g$truth, seed = 7)
  expect_s3_class(out, "n01_result")
  expect_identical(out$frame, "gnpc")
})

test_that("结果对象的方法可用", {
  g <- make_gen()
  bank <- n01_bank(g$Q)
  out <- n01_run(bank, g$dat, selection = "NDBS",
                 termination = n01_stop_fixed(5), truth = g$truth, seed = 8)
  expect_output(print(out), "<n01_result>")
  s <- summary(out)
  expect_s3_class(s, "summary.n01_result")
  expect_output(print(s), "PMR")
  df <- as.data.frame(out)
  expect_equal(nrow(df), 30L)
  expect_true(all(c("est_A1", "true_A1", "pattern", "correct") %in% names(df)))
})
