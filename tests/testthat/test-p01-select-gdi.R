## Kaplan 的方差型 GDI

test_that("p01_sel_gdi() 等于答对概率的后验方差", {
  bank <- bank_k2()
  post <- c(0.1, 0.2, 0.3, 0.4)
  A <- bank$p1
  mp <- as.numeric(A %*% post)
  manual <- unname(rowSums(sweep((A - mp)^2, 2L, post, "*")))
  expect_equal(p01_sel_gdi(bank, post), manual)
})

test_that("p01_sel_gdi() 在点质量后验下为 0", {
  bank <- bank_k2()
  expect_equal(p01_sel_gdi(bank, c(1, 0, 0, 0)), rep(0, bank$J))
})

test_that("GDI 在 [0, 0.25] 内（概率的方差上界）", {
  bank <- bank_k2()
  g <- p01_sel_gdi(bank, rep(0.25, 4))
  expect_true(all(g >= 0 & g <= 0.25 + 1e-12))
})

test_that("GDI 不依赖当前估计（与 est 无关）", {
  bank <- bank_k2()
  post <- c(0.1, 0.2, 0.3, 0.4)
  expect_equal(p01_sel_gdi(bank, post, c(0, 0)),
               p01_sel_gdi(bank, post, c(1, 1)))
})

test_that("GDI 与 KL 是两个不同的指标", {
  bank <- bank_k2()
  post <- rep(0.25, 4)
  expect_false(isTRUE(all.equal(p01_sel_gdi(bank, post),
                                p01_sel_kl(bank, post, c(0, 0)))))
})
