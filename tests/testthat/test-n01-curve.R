## 逐题判准率曲线 / per-item accuracy curve

make_curve_result <- function() {
  ## n_steps = (1, 2, 2)
  structure(
    list(
      est = matrix(0L, 3, 2), weights = matrix(0.25, 3, 4),
      truth = matrix(0L, 3, 2),
      n_steps = c(1L, 2L, 2L),
      hit_pattern = matrix(c(TRUE, FALSE, FALSE, NA, TRUE, FALSE), 3, 2),
      hit_attr    = matrix(c(1L, 0L, 1L, NA, 2L, 1L), 3, 2),
      administered = list(1L, 1:2, 1:2),
      responses = list(1L, c(1L, 0L), c(0L, 1L)),
      test_length = c(1L, 2L, 2L),
      bank = structure(list(J = 2L), class = "n01_bank"),
      selection = "DWIR", estimator = "npc", frame = "npc",
      termination = structure(list(type = "fixed"), class = "n01_stop")
    ),
    class = "n01_result"
  )
}

test_that("曲线只在做到该题量的人身上计算", {
  cv <- n01_precision_curve(make_curve_result())
  expect_s3_class(cv, "n01_curve")
  expect_equal(nrow(cv), 2L)
  expect_equal(cv$test_length, 1:2)
  expect_equal(cv$n_at_length, c(3L, 2L))
  expect_equal(cv$PMR[1], 1 / 3)
  expect_equal(cv$PMR[2], 1 / 2)
  expect_equal(cv$AMR[1], mean(c(1, 0, 1)) / 2)
  expect_equal(cv$AMR[2], mean(c(2, 1)) / 2)
  expect_equal(cv$n_end, c(1L, 2L))
  expect_equal(sum(cv$n_end), 3L)
})

test_that("定长测验的每个点都在全体被试上计算", {
  Q  <- n01_gen_Q(K = 3, J = 12, seed = 1)
  bank <- n01_bank(Q)
  d  <- n01_gen_data(Q, N = 30, model = "DINA", gs.parm = c(0.2, 0.1), seed = 2)
  out <- n01_run(bank, d$dat, selection = "DWIR",
                 termination = n01_stop_fixed(6), truth = d$attribute, seed = 3)
  cv <- n01_precision_curve(out)
  expect_equal(nrow(cv), 6L)
  expect_true(all(cv$n_at_length == 30L))
  expect_equal(cv$n_end[6], 30L)
  expect_true(all(cv$n_end[1:5] == 0L))
  idx <- n01_indices(out)
  expect_equal(cv$PMR[6], unname(idx[["PMR"]]))
  expect_equal(cv$AMR[6], unname(idx[["AMR"]]))
})

test_that("变长测验的点数等于最大题量，n_at_length 递减", {
  Q  <- n01_gen_Q(K = 3, J = 12, seed = 1)
  bank <- n01_bank(Q)
  d  <- n01_gen_data(Q, N = 30, model = "DINA", gs.parm = c(0.2, 0.1), seed = 2)
  out <- n01_run(bank, d$dat, selection = "DWIR",
                 termination = n01_stop_drdsm(0.6, 0.4, max_length = 10),
                 truth = d$attribute, seed = 3)
  cv <- n01_precision_curve(out)
  expect_equal(nrow(cv), max(out$test_length))
  expect_equal(cv$n_at_length[1], 30L)
  expect_true(all(diff(cv$n_at_length) <= 0L))
  expect_equal(sum(cv$n_end), 30L)
  expect_true(all(cv$PMR >= 0 & cv$PMR <= 1))
})

test_that("没有 truth 或没开 curve 时给明确提示", {
  Q  <- n01_gen_Q(K = 2, J = 6, seed = 1)
  bank <- n01_bank(Q)
  d  <- n01_gen_data(Q, N = 10, model = "DINA", gs.parm = c(0.2, 0.1), seed = 2)

  out_no <- n01_run(bank, d$dat, termination = n01_stop_fixed(3), seed = 3)
  expect_error(n01_precision_curve(out_no), "truth")

  out_nc <- n01_run(bank, d$dat, termination = n01_stop_fixed(3),
                    truth = d$attribute, seed = 3, curve = FALSE)
  expect_error(n01_precision_curve(out_nc), "curve")

  expect_error(n01_precision_curve(list()), "n01_run")
})

test_that("curve = FALSE 时不记录", {
  Q  <- n01_gen_Q(K = 2, J = 6, seed = 1)
  bank <- n01_bank(Q)
  d  <- n01_gen_data(Q, N = 10, model = "DINA", gs.parm = c(0.2, 0.1), seed = 2)
  out <- n01_run(bank, d$dat, termination = n01_stop_fixed(3),
                 truth = d$attribute, seed = 3, curve = FALSE)
  expect_null(out$hit_pattern)
  expect_null(out$hit_attr)
})

test_that("print() 认得 n01_curve", {
  cv <- n01_precision_curve(make_curve_result())
  expect_output(print(cv), "<n01_curve>")
  expect_output(print(cv), "PMR")
})
