# =============================================================================
# test-generate-n1.R  --  N = 1 的跨模块一致性
# -----------------------------------------------------------------------------
# GDINA::simGDINA 在 N = 1 时把 `attribute` 降成向量，且抽属性会丢维。
# 四个生成器都要保证 `attribute` 是 1 × K，且 N = 1 的整条流程可用。
# 文件名不带模块前缀，因此不受模块隔离检查约束。
# =============================================================================

test_that("四个生成器在 N = 1 时都返回 1 × K 的 attribute", {
  Q  <- p01_gen_Q(K = 3, J = 10, seed = 501)
  gs <- c(0.15, 0.15)
  Qc <- ppoly_gen_Qc(J = 5, K = 3, seed = 502)
  cp <- ppoly_make_parms(Qc, quality = "HD", seed = 503)

  expect_identical(dim(p01_gen_data(Q, N = 1, model = "DINA", gs.parm = gs,
                                    seed = 504)$attribute), c(1L, 3L))
  expect_identical(dim(n01_gen_data(Q, N = 1, model = "DINA", gs.parm = gs,
                                    seed = 504)$attribute), c(1L, 3L))
  expect_identical(dim(ppoly_gen_data(Qc, N = 1, model = "GDINA",
                                      catprob.parm = cp, seed = 505)$attribute),
                   c(1L, 3L))
  expect_identical(dim(npoly_gen_data(Qc, N = 1, model = "GDINA",
                                      catprob.parm = cp, seed = 505)$attribute),
                   c(1L, 3L))

  ## N = 2 不受影响
  expect_identical(dim(ppoly_gen_data(Qc, N = 2, model = "GDINA",
                                      catprob.parm = cp, seed = 505)$attribute),
                   c(2L, 3L))
})

test_that("N = 1 的整条流程（生成 → 施测 → 指标）可跑通", {
  Q  <- p01_gen_Q(K = 3, J = 10, seed = 511)
  gs <- c(0.15, 0.15)
  Qc <- ppoly_gen_Qc(J = 5, K = 3, seed = 512)
  cp <- ppoly_make_parms(Qc, quality = "HD", seed = 513)

  d1 <- p01_gen_data(Q, N = 1, model = "DINA", gs.parm = gs, seed = 514)
  o1 <- p01_run(p01_gen_bank(Q, model = "DINA", gs.parm = gs), d1$dat,
                termination = p01_stop_fixed(4L), truth = d1$attribute, seed = 515)
  expect_equal(p01_indices(o1)[["test_length_sd"]], 0)

  d2 <- n01_gen_data(Q, N = 1, model = "DINA", gs.parm = gs, seed = 514)
  o2 <- n01_run(n01_bank(Q), d2$dat, termination = n01_stop_fixed(4L),
                truth = d2$attribute, seed = 515)
  expect_equal(n01_indices(o2)[["test_length_sd"]], 0)

  d3 <- ppoly_gen_data(Qc, N = 1, model = "GDINA", catprob.parm = cp, seed = 516)
  o3 <- ppoly_run(ppoly_bank_from_parms(Qc, model = "GDINA", catprob.parm = cp),
                  d3$dat, "PWKL", ppoly_stop_fixed(3L),
                  truth = d3$attribute, seed = 517)
  expect_equal(ppoly_indices(o3)[["test_length_sd"]], 0)
})