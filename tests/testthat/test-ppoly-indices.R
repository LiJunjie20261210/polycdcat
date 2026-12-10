## 测验层面指标 / test-level indices

## 造一个假的 ppoly_result，指标可以手算
fake_result <- function() {
  bank <- ppoly_toy_bank()
  est  <- rbind(c(1L, 1L), c(1L, 0L), c(0L, 0L))
  tru  <- rbind(c(1L, 1L), c(1L, 1L), c(0L, 0L))
  structure(list(
    est = est, post = matrix(0.25, 3, 4), weights = matrix(0.25, 3, 4),
    truth = tru,
    administered = list(1L, c(1L, 2L), c(1L, 2L)),
    responses = list(2L, c(2L, 0L), c(0L, 0L)),
    test_length = c(1L, 2L, 2L),
    hit_pattern = NULL, hit_attr = NULL, n_steps = c(1L, 2L, 2L),
    bank = bank, selection = "PWKL", estimator = "MLE",
    termination = ppoly_stop_fixed(2), first_item = NULL
  ), class = "ppoly_result")
}

test_that("PMR / AMR / ACCR 按定义算", {
  idx <- ppoly_indices(fake_result())
  expect_equal(unname(idx[["PMR"]]), 2 / 3)         # 第 1、3 人全对
  expect_equal(unname(idx[["AMR"]]), 5 / 6)         # 6 个属性判对 5 个
  expect_equal(unname(idx[["ACCR1"]]), 1)           # A1 全对
  expect_equal(unname(idx[["ACCR2"]]), 2 / 3)       # A2 对 2 人
})

test_that("规模与题量指标", {
  idx <- ppoly_indices(fake_result())
  expect_equal(unname(idx[["n"]]), 3)
  expect_equal(unname(idx[["items"]]), 2)
  expect_equal(unname(idx[["test_length_mean"]]), 5 / 3)
  expect_equal(unname(idx[["test_length_sd"]]), stats::sd(c(1, 2, 2)))
})

test_that("曝光类指标按使用次数算", {
  idx <- ppoly_indices(fake_result())
  ## 题 1 用了 3 次、题 2 用了 2 次（N = 3）
  expect_equal(unname(idx[["exposure_max"]]), 1)
  expect_equal(unname(idx[["exposure_mean"]]), (1 + 2 / 3) / 2)
  expect_equal(unname(idx[["over_02"]]), 2)
  expect_equal(unname(idx[["unused_items"]]), 0)
})

test_that("chi2 按曝光率算，rbar = L/J", {
  idx <- ppoly_indices(fake_result())
  er <- c(1, 2 / 3)
  L <- 5 / 3
  rbar <- L / 2
  expect_equal(unname(idx[["chi2"]]), sum((er - rbar)^2 / rbar))
})

test_that("TOR 用近似式", {
  idx <- ppoly_indices(fake_result())
  er <- c(1, 2 / 3); L <- 5 / 3; J <- 2; N <- 3
  expect_equal(unname(idx[["TOR"]]), (J / L) * stats::var(er) + L / J)
})

test_that("指标个数 = 12 + K", {
  idx <- ppoly_indices(fake_result())
  expect_length(idx, 12L + 2L)
  expect_true(all(c("n", "items", "test_length_mean", "test_length_sd",
                    "exposure_max", "exposure_mean", "over_02",
                    "unused_items", "TOR", "chi2", "PMR", "AMR",
                    "ACCR1", "ACCR2") %in% names(idx)))
})

test_that("没有 truth 时不给 PMR / AMR / ACCR", {
  r <- fake_result()
  r$truth <- NULL
  idx <- ppoly_indices(r)
  expect_false(any(c("PMR", "AMR", "ACCR1") %in% names(idx)))
  ## 基础 10 项；有 truth 时再加 PMR、AMR 和 K 个 ACCR
  expect_length(idx, 10L)
})

test_that("ppoly_indices() 要求 ppoly_result", {
  expect_error(ppoly_indices(list()), "ppoly_result")
})

test_that("over 的名字随阈值变化", {
  Qc <- ppoly_gen_Qc(J = 10, K = 3, seed = 281)
  cp <- ppoly_make_parms(Qc, quality = "HD", seed = 282)
  b  <- ppoly_bank_from_parms(Qc, model = "GDINA", catprob.parm = cp)
  d  <- ppoly_gen_data(Qc, N = 30, model = "GDINA", catprob.parm = cp, seed = 283)
  o  <- ppoly_run(b, d$dat, "PWKL", ppoly_stop_fixed(5L), seed = 284)

  expect_true("over_02" %in% names(ppoly_indices(o)))               # 默认
  expect_true("over_05" %in% names(ppoly_indices(o, over = 0.05)))
  expect_true("over_30" %in% names(ppoly_indices(o, over = 0.3)))
  ## 阈值越松，超曝光题数越少
  expect_lte(ppoly_indices(o, over = 0.3)[["over_30"]],
             ppoly_indices(o, over = 0.05)[["over_05"]])
})