## 逐题判准率曲线 / per-item accuracy curve

make_curve_result <- function() {
  ## n_steps = (1, 2, 2)；hit 矩阵按最大题量 2 列开
  ## examinee 1 stops after 1 item, examinees 2 and 3 after 2 items
  structure(
    list(
      est = matrix(0L, 3, 2), post = matrix(0, 3, 4),
      truth = matrix(0L, 3, 2),
      n_steps = c(1L, 2L, 2L),
      hit_pattern = matrix(c(TRUE, FALSE, FALSE,
                             NA, TRUE, FALSE), 3, 2),
      hit_attr = matrix(c(1L, 0L, 1L,
                          NA, 2L, 1L), 3, 2),
      administered = list(1L, 1:2, 1:2),
      responses = list(1L, c(1L, 0L), c(0L, 1L)),
      test_length = c(1L, 2L, 2L),
      bank = structure(list(J = 2L, K = 2L), class = "p01_bank"),
      selection = "PWKL", estimator = "MAP",
      termination = structure(list(type = "fixed"), class = "p01_stop")
    ),
    class = "p01_result"
  )
}

test_that("曲线只在做到第 k 题的人身上计算", {
  out <- make_curve_result()
  cv <- p01_precision_curve(out)
  expect_s3_class(cv, "p01_curve")
  expect_equal(nrow(cv), 2L)
  expect_equal(cv$test_length, 1:2)
  ## 第 1 题：三个人都做了
  expect_equal(cv$n_at_length, c(3L, 2L))
  expect_equal(cv$PMR[1], 1 / 3)
  ## 第 2 题：只有第 2、3 人做到
  expect_equal(cv$n_at_length[2], 2L)
  expect_equal(cv$PMR[2], 1 / 2)
  ## AMR = 判对属性比例（K = 2）
  expect_equal(cv$AMR[1], mean(c(1, 0, 1)) / 2)
  expect_equal(cv$AMR[2], mean(c(2, 1)) / 2)
  ## 恰好在第 k 题终止的人数
  expect_equal(cv$n_end, c(1L, 2L))
  expect_equal(sum(cv$n_end), 3L)
})

test_that("定长测验的每个点都在全体被试上计算", {
  Q  <- p01_gen_Q(K = 3, J = 15, seed = 1)
  gs <- cbind(g = rep(0.15, 15), s = rep(0.10, 15))
  bank <- p01_gen_bank(Q, gs.parm = gs)
  d  <- p01_gen_data(Q, N = 40, gs.parm = gs, seed = 2)
  out <- p01_run(bank, d$dat, selection = "PWKL", estimator = "MAP",
                 termination = p01_stop_fixed(8), truth = d$attribute, seed = 3)
  cv <- p01_precision_curve(out)
  expect_equal(nrow(cv), 8L)
  expect_true(all(cv$n_at_length == 40L))
  expect_equal(cv$n_end[8], 40L)
  expect_true(all(cv$n_end[1:7] == 0L))
  ## 最后一点必须与 p01_indices() 的 PMR / AMR 相等
  idx <- p01_indices(out)
  expect_equal(cv$PMR[8], unname(idx[["PMR"]]))
  expect_equal(cv$AMR[8], unname(idx[["AMR"]]))
})

test_that("变长测验的点数等于最大题量，n_at_length 递减", {
  Q  <- p01_gen_Q(K = 3, J = 15, seed = 1)
  gs <- cbind(g = rep(0.15, 15), s = rep(0.10, 15))
  bank <- p01_gen_bank(Q, gs.parm = gs)
  d  <- p01_gen_data(Q, N = 40, gs.parm = gs, seed = 2)
  out <- p01_run(bank, d$dat, selection = "PWKL",
                 termination = p01_stop_dual(0.8, 0.1, max_length = 12),
                 truth = d$attribute, seed = 3)
  cv <- p01_precision_curve(out)
  expect_equal(nrow(cv), max(out$test_length))
  expect_equal(cv$n_at_length[1], 40L)
  expect_true(all(diff(cv$n_at_length) <= 0L))
  expect_equal(sum(cv$n_end), 40L)
  expect_true(all(cv$PMR >= 0 & cv$PMR <= 1))
  expect_true(all(cv$AMR >= 0 & cv$AMR <= 1))
})

test_that("没有 truth 或没开 curve 时给出明确提示", {
  Q  <- p01_gen_Q(K = 2, J = 6, seed = 1)
  gs <- cbind(g = rep(0.2, 6), s = rep(0.1, 6))
  bank <- p01_gen_bank(Q, gs.parm = gs)
  d  <- p01_gen_data(Q, N = 10, gs.parm = gs, seed = 2)

  out_no <- p01_run(bank, d$dat, termination = p01_stop_fixed(3), seed = 3)
  expect_error(p01_precision_curve(out_no), "truth")

  out_nc <- p01_run(bank, d$dat, termination = p01_stop_fixed(3),
                    truth = d$attribute, seed = 3, curve = FALSE)
  expect_error(p01_precision_curve(out_nc), "curve")

  expect_error(p01_precision_curve(list()), "must be the result of")
})

test_that("curve = FALSE 时结果里不带记录", {
  Q  <- p01_gen_Q(K = 2, J = 6, seed = 1)
  gs <- cbind(g = rep(0.2, 6), s = rep(0.1, 6))
  bank <- p01_gen_bank(Q, gs.parm = gs)
  d  <- p01_gen_data(Q, N = 10, gs.parm = gs, seed = 2)
  out <- p01_run(bank, d$dat, termination = p01_stop_fixed(3),
                 truth = d$attribute, seed = 3, curve = FALSE)
  expect_null(out$hit_pattern)
  expect_null(out$hit_attr)
  expect_equal(out$n_steps, rep(3L, 10))
  expect_error(p01_run(bank, d$dat, termination = p01_stop_fixed(3),
                       curve = "yes"), "TRUE")
})

test_that("print() 认得 p01_curve", {
  cv <- p01_precision_curve(make_curve_result())
  expect_output(print(cv), "<p01_curve>")
  expect_output(print(cv), "PMR")
})
