## KL 族指标：方向、手算、闭式解

test_that("p01_kl_matrix() 与手算 KL(估计 || 模式) 一致", {
  bank <- bank_k2()
  for (est in list(c(0, 0), c(1, 1), c(0, 1))) {
    est_id <- cdcat_pattern_id(est, bank$ks)
    kl <- p01_kl_matrix(bank, est)
    q <- bank$p1[, est_id]
    manual <- q * log(q / bank$p1) +
      (1 - q) * log((1 - q) / (1 - bank$p1))
    expect_equal(kl, manual)
  }
})

test_that("KL 矩阵的对角线为 0（模式和自己的 KL 是 0）", {
  bank <- bank_k2()
  for (a in seq_len(nrow(bank$ks))) {
    expect_equal(p01_kl_matrix(bank, bank$ks[a, ])[, a], rep(0, bank$J))
  }
})

test_that("KL 不是对称的，方向反了结果会变", {
  bank <- bank_k2()
  a <- p01_kl_matrix(bank, c(0, 0))
  b <- p01_kl_matrix(bank, c(1, 1))
  ## KL(00||11) 与 KL(11||00) 不一样（对角线两边都是 0，不参与比较）
  expect_false(isTRUE(all.equal(a[, 4], b[, 1])))
  expect_false(isTRUE(all.equal(a[, 4], 0)))
})

test_that("p01_sel_kl() 是 KL 矩阵的行和", {
  bank <- bank_k2()
  expect_equal(p01_sel_kl(bank, NULL, c(0, 0)),
               unname(rowSums(p01_kl_matrix(bank, c(0, 0)))))
})

test_that("p01_sel_pwkl() 用后验加权", {
  bank <- bank_k2()
  post <- c(0.1, 0.2, 0.3, 0.4)
  expect_equal(p01_sel_pwkl(bank, post, c(1, 0)),
               as.numeric(p01_kl_matrix(bank, c(1, 0)) %*% post))
  ## 点质量后验时等于那一列
  e3 <- c(0, 0, 1, 0)
  expect_equal(p01_sel_pwkl(bank, e3, c(0, 0)),
               p01_kl_matrix(bank, c(0, 0))[, 3])
})

test_that("p01_sel_mpwkl() 的闭式解与逐模式求和等价", {
  bank <- bank_k2()
  post <- c(0.1, 0.2, 0.3, 0.4)
  loop <- numeric(bank$J)
  for (a in seq_len(nrow(bank$ks))) {
    loop <- loop + post[a] *
      as.numeric(p01_kl_matrix(bank, bank$ks[a, ]) %*% post)
  }
  expect_equal(p01_sel_mpwkl(bank, post), loop)
})

test_that("p01_sel_mpwkl() 在点质量后验下等于 PWKL(est = 该模式)", {
  bank <- bank_k2()
  e2 <- c(0, 1, 0, 0)
  expect_equal(p01_sel_mpwkl(bank, e2),
               p01_sel_pwkl(bank, e2, bank$ks[2, ]))
})

test_that("KL 族校验后验长度", {
  bank <- bank_k2()
  expect_error(p01_sel_pwkl(bank, c(0.5, 0.5), c(0, 0)),
               "must have length equal to the number of attribute patterns")
  expect_error(p01_sel_mpwkl(bank, c(0.5, 0.5)),
               "must have length equal to the number of attribute patterns")
  expect_error(p01_sel_kl(bank, NULL, c(9, 9)),
               "not a row of the pattern table")
})
