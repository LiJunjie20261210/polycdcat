# =============================================================================
# test-cross-module.R  --  跨模块一致性
# -----------------------------------------------------------------------------
# 文件名不带模块前缀，因此不受 tools/check-modules.R 的"测试越界"检查约束。
# 这里专门放"两个模块应当一致"的断言。
# =============================================================================

test_that("ppoly_gen_data 与 npoly_gen_data 完全对齐", {
  Qc <- ppoly_gen_Qc(J = 4, K = 3, p_attr = 0.5, seed = 101,
                     n_categories = c("2" = 2, "3" = 2))
  cp <- ppoly_make_parms(Qc, quality = "HD", seed = 102)

  ## 签名：参数名、顺序、默认值都一致
  expect_identical(names(formals(ppoly_gen_data)),
                   names(formals(npoly_gen_data)))
  fd_p <- sapply(formals(ppoly_gen_data), function(x) paste(deparse(x), collapse = ""))
  fd_n <- sapply(formals(npoly_gen_data), function(x) paste(deparse(x), collapse = ""))
  expect_identical(fd_p, fd_n)

  ## 返回结构
  dp <- ppoly_gen_data(Qc, N = 100, model = "GDINA", catprob.parm = cp, seed = 103)
  dn <- npoly_gen_data(Qc, N = 100, model = "GDINA", catprob.parm = cp, seed = 103)
  expect_identical(names(dp), names(dn))
  expect_identical(dp$dat, dn$dat)
  expect_identical(dp$attribute, dn$attribute)
  expect_identical(dp$irp, dn$irp)
  expect_equal(dp$p_step, dn$p_step, tolerance = 1e-12)
})

test_that("四个模块的 TOR / chi2 用同一套公式", {
  cases <- list(
    list(er = c(0.5, 0.3, 0.2, 0.6, 0.4), L = 2, J = 5, N = 10),
    list(er = rep(0.5, 6),                L = 3, J = 6, N = 20),
    list(er = c(1, 0, 0, 1),              L = 2, J = 4, N = 2),
    list(er = 0.7,                        L = 1, J = 1, N = 1),
    list(er = c(0.2, 0.8),                L = 1, J = 2, N = 1)   # N = 1 也要算得出
  )
  for (cs in cases) {
    p01  <- c(TOR = (cs$J / cs$L) * stats::var(cs$er) + cs$L / cs$J,
              chi2 = sum((cs$er - cs$L / cs$J)^2 / (cs$L / cs$J)))
    poly <- c(TOR  = polycdcat:::.ppoly_tor(cs$er, cs$L, cs$J, cs$N),
              chi2 = polycdcat:::.ppoly_chi2(cs$er, cs$L, cs$J))
    npoly <- c(TOR  = polycdcat:::.npoly_tor(cs$er, cs$L, cs$J, cs$N),
               chi2 = polycdcat:::.npoly_chi2(cs$er, cs$L, cs$J))
    expect_equal(p01[["TOR"]],  poly[["TOR"]])
    expect_equal(p01[["TOR"]],  npoly[["TOR"]])
    expect_equal(p01[["chi2"]], poly[["chi2"]])
    expect_equal(p01[["chi2"]], npoly[["chi2"]])
  }
})
test_that("四个模块的 as.data.frame 列结构一致", {
  Q  <- p01_gen_Q(K = 3, J = 10, seed = 601)
  gs <- c(0.15, 0.15)
  d1 <- p01_gen_data(Q, N = 20, model = "DINA", gs.parm = gs, seed = 602)
  o1 <- p01_run(p01_gen_bank(Q, model = "DINA", gs.parm = gs), d1$dat,
                termination = p01_stop_fixed(4L), truth = d1$attribute, seed = 603)
  o2 <- n01_run(n01_bank(Q), d1$dat, termination = n01_stop_fixed(4L),
                truth = d1$attribute, seed = 603)

  Qc <- ppoly_gen_Qc(J = 8, K = 3, seed = 604)
  cp <- ppoly_make_parms(Qc, quality = "HD", seed = 605)
  dp <- ppoly_gen_data(Qc, N = 20, model = "GDINA", catprob.parm = cp, seed = 606)
  op <- ppoly_run(ppoly_bank_from_parms(Qc, model = "GDINA", catprob.parm = cp),
                  dp$dat, "PWKL", ppoly_stop_fixed(4L), truth = dp$attribute, seed = 607)
  on <- npoly_run(npoly_bank(Qc), dp$dat, "MD_NDI", npoly_stop_fixed(4L),
                  truth = dp$attribute, seed = 607)

  ns <- list(p01 = names(as.data.frame(o1)), n01 = names(as.data.frame(o2)),
             ppoly = names(as.data.frame(op)), npoly = names(as.data.frame(on)))

  ## 公共的 11 列（id / 题量 / 模式 / 真值模式 / 判对 / 逐属性 / 选题方法）
  common <- c("id", "test_length", "pattern", "true_pattern", "correct",
              "est_A1", "true_A1", "est_A2", "true_A2", "est_A3", "true_A3",
              "selection")
  for (nm in names(ns)) {
    expect_identical(ns[[nm]][1:12], common, info = nm)
  }
  ## 0/1 与 ppoly 用 estimator；npoly 用 estimate_frame + dist_level
  for (nm in c("p01", "n01", "ppoly")) {
    expect_identical(ns[[nm]][13], "estimator", info = nm)
    expect_length(ns[[nm]], 13L)
  }
  expect_identical(tail(ns$npoly, 2L), c("estimate_frame", "dist_level"))
  expect_length(ns$npoly, 14L)
})

test_that("the two dichotomous modules build the same probability design", {
  ## p01_gen_Q() and n01_gen_Q() share one probability construction, so the same
  ## arguments must give the same matrix; their count designs are module-specific
  a <- p01_gen_Q(K = 5, J = 60, p_attr = 0.3, seed = 31)
  b <- n01_gen_Q(K = 5, J = 60, p_attr = 0.3, seed = 31)
  expect_identical(unname(a), unname(b))
})
