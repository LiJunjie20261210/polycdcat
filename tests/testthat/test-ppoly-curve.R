## 精度曲线、分数层面精度、耗时 / curve, score accuracy and timing

## 一个共享的施测结果
make_out <- function(len = 2L, seed = 11L) {
  bank <- ppoly_toy_bank()
  d <- ppoly_toy_data(bank, N = 60, seed = seed)
  ppoly_run(bank, d$dat, selection = "PWKL",
            termination = ppoly_stop_fixed(len), truth = d$attribute,
            seed = seed + 1L)
}

test_that("ppoly_run() 记录耗时", {
  out <- make_out()
  expect_true("time" %in% names(out))
  expect_type(out$time, "double")
  expect_gte(out$time, 0)
})

test_that("精度曲线：定长时每档人数相同", {
  out <- make_out(len = 2L)
  cv <- ppoly_precision_curve(out)
  expect_equal(nrow(cv), 2L)
  expect_equal(cv$test_length, 1:2)
  expect_true(all(cv$n_at_length == 60L))
  expect_equal(cv$n_end, c(0L, 60L))
  expect_true(all(cv$PMR >= 0 & cv$PMR <= 1))
  expect_true(all(cv$AMR >= 0 & cv$AMR <= 1))
  ## 题量越多，PMR 不应下降（用宽松判断：末档 >= 首档）
  expect_gte(cv$PMR[2], cv$PMR[1])
})

test_that("精度曲线：变长时人数逐档递减", {
  bank <- ppoly_toy_bank()
  d <- ppoly_toy_data(bank, N = 60, seed = 21)
  out <- ppoly_run(bank, d$dat, selection = "GDI",
                   termination = ppoly_stop_mdrm(0.5, max_length = 2L),
                   truth = d$attribute, seed = 22)
  cv <- ppoly_precision_curve(out)
  expect_true(all(diff(cv$n_at_length) <= 0))
  expect_equal(sum(cv$n_end), 60L)
})

test_that("精度曲线的报错路径", {
  out <- make_out()
  ## 没有 truth
  bank <- ppoly_toy_bank()
  d <- ppoly_toy_data(bank, N = 20, seed = 31)
  o2 <- ppoly_run(bank, d$dat, termination = ppoly_stop_fixed(2), seed = 32)
  expect_error(ppoly_precision_curve(o2), "truth")
  ## curve = FALSE
  o3 <- ppoly_run(bank, d$dat, termination = ppoly_stop_fixed(2),
                  truth = d$attribute, seed = 33, curve = FALSE)
  expect_error(ppoly_precision_curve(o3), "curve")
  ## 不是 ppoly_result
  expect_error(ppoly_precision_curve(list()), "ppoly_result")
})

test_that("分数层面精度：完全判对时 cor = 1、mae = 0", {
  bank <- ppoly_toy_bank()
  d <- ppoly_toy_data(bank, N = 40, seed = 41)
  out <- ppoly_run(bank, d$dat, termination = ppoly_stop_fixed(2),
                   truth = d$attribute, seed = 42)
  sa <- ppoly_score_accuracy(out)
  expect_equal(unname(sa[["n"]]), 40)
  expect_true(all(sa[["cor"]] <= 1 + 1e-12))
  expect_gte(sa[["mae"]], 0)
  expect_gte(sa[["rmse"]], sa[["mae"]])

  ## 人为把估计设成真值 -> 误差为 0
  out$est <- out$truth
  sa0 <- ppoly_score_accuracy(out)
  expect_equal(unname(sa0[["mae"]]), 0)
  expect_equal(unname(sa0[["rmse"]]), 0)
  expect_equal(unname(sa0[["cor"]]), 1, tolerance = 1e-8)
})

test_that("分数层面精度要求 truth", {
  bank <- ppoly_toy_bank()
  d <- ppoly_toy_data(bank, N = 20, seed = 51)
  out <- ppoly_run(bank, d$dat, termination = ppoly_stop_fixed(2), seed = 52)
  expect_error(ppoly_score_accuracy(out), "truth")
})

test_that("题库里有期望得分矩阵 esc", {
  bank <- ppoly_toy_bank()
  expect_equal(dim(bank$esc), c(bank$J, nrow(bank$patterns)))
  ## 题 1：P(X=b|α) 已给，esc 应等于 0*P0 + 1*P1 + 2*P2
  expect_equal(bank$esc[1, ], as.numeric(1 * bank$probs[[1]][2, ] +
                                         2 * bank$probs[[1]][3, ]),
               tolerance = 1e-12)
  ## 取值范围
  expect_true(all(bank$esc >= 0))
  expect_true(all(bank$esc <= matrix(bank$max_score, bank$J, ncol(bank$esc))))
})
