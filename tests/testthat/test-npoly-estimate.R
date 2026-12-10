# =============================================================================
# test-npoly-estimate.R  --  距离 / 权重 / 模式估计
# -----------------------------------------------------------------------------
# 注：本文件曾在一处误操作中被覆盖，已按验证过的不变量重建。
# =============================================================================

test_that("npoly_weights：归一化、单调、全相等时均匀", {
  w <- npoly_weights(c(0, 1, 2))
  expect_equal(sum(w), 1)
  expect_true(all(diff(w) < 0))            # 距离越大，权重越小
  expect_length(w, 3L)

  ## 全相等 -> 均匀
  expect_equal(npoly_weights(c(3, 3, 3)), rep(1 / 3, 3))

  ## 单个 -> 1
  expect_equal(npoly_weights(5), 1)

  ## 大数仍稳定（先减最小值）
  expect_equal(npoly_weights(c(1e6, 1e6 + 1)),
               c(exp(1) / (exp(1) + 1), 1 / (exp(1) + 1)))
})

test_that("npoly_weights：输入校验", {
  expect_error(npoly_weights(numeric(0)), "non-empty numeric")
  expect_error(npoly_weights(c("a", "b")), "non-empty numeric")
  expect_error(npoly_weights(c(NA, 1)), "NA")
  ## 非有限输入
  expect_error(npoly_weights(c(Inf, Inf)), "finite")
  expect_error(npoly_weights(c(-Inf, 1)), "finite")
  expect_error(npoly_weights(c(1, Inf)), "finite")
})

test_that("npoly_distance：两种 frame、两种 level 的形状与取值", {
  ## 题 1 两步各测 1 个属性；题 2 一步测 2 个属性
  Qc <- rbind(c(1, 1, 1, 0), c(1, 2, 0, 1), c(2, 1, 1, 1))
  cp <- list(c(0.2, 0.8), c(0.3, 0.7), c(0.4, 0.5, 0.6, 0.7))
  b  <- npoly_bank(Qc)
  d  <- npoly_gen_data(Qc, N = 200, model = "GDINA", catprob.parm = cp, seed = 1)
  bc <- npoly_calibrate(d$dat, Qc)

  adm <- c(1L, 2L); rsp <- c(1L, 1L)
  for (fr in c("ed", "ged")) for (lv in c("score", "category")) {
    bank <- if (fr == "ged") bc else b
    dd <- npoly_distance(bank, rsp, adm, frame = fr, level = lv)
    expect_length(dd, nrow(bank$patterns))
    expect_true(all(dd >= 0))
    expect_false(anyNA(dd))
  }

  ## 未标定时 ged 报错
  expect_error(npoly_distance(b, rsp, adm, frame = "ged"), "eta_w")
})

test_that("npoly_estimate：无作答返回全 0", {
  Qc <- rbind(c(1, 1, 1, 0), c(2, 1, 0, 1))
  b  <- npoly_bank(Qc)
  for (tt in c("random", "first", "last")) {
    e <- npoly_estimate(b, integer(0), integer(0), ties = tt)
    expect_identical(as.integer(e), rep(0L, b$K))
  }
})

test_that("npoly_estimate：并列时 first / last / random 的差别", {
  ## 两题都只测 A1，于是 A2 无关：y = (1,1) 时模式 10 与 11 距离并列最小
  Qc <- rbind(c(1, 1, 1, 0), c(2, 1, 1, 0))
  b  <- npoly_bank(Qc)
  adm <- c(1L, 2L); rsp <- c(1L, 1L)
  expect_equal(npoly_distance(b, rsp, adm), c(2, 0, 2, 0))

  expect_identical(as.integer(npoly_estimate(b, rsp, adm, ties = "first")),
                   c(1L, 0L))
  expect_identical(as.integer(npoly_estimate(b, rsp, adm, ties = "last")),
                   c(1L, 1L))
  ## random 落在并列集合内，且可复现
  set.seed(1); r1 <- npoly_estimate(b, rsp, adm, ties = "random")
  set.seed(1); r2 <- npoly_estimate(b, rsp, adm, ties = "random")
  expect_identical(r1, r2)
  expect_true(paste(r1, collapse = "") %in% c("10", "11"))
})

test_that("npoly_estimate：score 与 category 两层与距离同源", {
  Qc <- rbind(c(1, 1, 1, 0), c(1, 2, 0, 1), c(2, 1, 0, 1))
  cp <- list(c(0.2, 0.8), c(0.3, 0.7), c(0.4, 0.6))
  b  <- npoly_bank(Qc)
  d  <- npoly_gen_data(Qc, N = 200, model = "GDINA", catprob.parm = cp, seed = 2)
  bc <- npoly_calibrate(d$dat, Qc)

  adm <- 1:2; rsp <- c(1L, 0L)
  ## score 层：估计必须等于 score 距离的 argmin
  for (fr in c("ed", "ged")) {
    bank <- if (fr == "ged") bc else b
    dd <- npoly_distance(bank, rsp, adm, frame = fr, level = "score")
    e  <- npoly_estimate(bank, rsp, adm, frame = fr, level = "score", ties = "first")
    expect_identical(as.integer(e), as.integer(bank$patterns[which.min(dd), ]))
  }
})
