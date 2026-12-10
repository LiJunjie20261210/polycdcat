## 曝光控制族：MDGDI / MLGDI / MMGDI / SWDGDI / CP_SWDGDI

make_big_bank <- function() {
  Q <- rbind(c(1, 0, 0), c(0, 1, 0), c(0, 0, 1),
             c(1, 1, 0), c(1, 0, 1), c(0, 1, 1), c(1, 1, 1))
  make_bank(Q, list(c(0.1, 0.9), c(0.1, 0.9), c(0.1, 0.9),
                    c(0.1, 0.4, 0.4, 0.9),
                    c(0.1, 0.4, 0.4, 0.9),
                    c(0.1, 0.4, 0.4, 0.9),
                    c(0.1, 0.3, 0.3, 0.35, 0.35, 0.35, 0.35, 0.9)))
}

test_that("MDGDI 把覆盖偏差达到 LB 的题排除", {
  bank <- make_big_bank()
  post <- rep(1 / 8, 8)
  ## 已答第 1、2 题：A1、A2 各用掉 1 次
  ctx <- .p01_ctx(bank, administered = c(1L, 2L), responses = c(1L, 1L), t = 2L)
  idx <- p01_sel_mdgdi(bank, post, c(0, 0, 0), ctx, LB = 1)
  ## 覆盖偏差 = max(cover) - min(cover)，LB = 1 时排除所有偏差 >= 1 的题
  cover <- sweep(bank$Q, 2L, c(1L, 1L, 0L), "+")
  dev <- apply(cover, 1L, function(z) max(z) - min(z))
  expect_equal(is.finite(idx), dev < 1)
})

test_that("MMGDI 在没作答时等于 KL（平衡因子全为 1）", {
  bank <- make_big_bank()
  post <- rep(1 / 8, 8)
  ctx <- .p01_ctx(bank)
  expect_equal(p01_sel_mmgdi(bank, post, c(0, 0, 0), ctx),
               p01_sel_kl(bank, post, c(0, 0, 0), ctx))
})

test_that("MMGDI 的平衡因子会随覆盖次数下降，并允许负底数", {
  bank <- make_big_bank()
  post <- rep(1 / 8, 8)
  ctx0 <- .p01_ctx(bank)
  ctx3 <- .p01_ctx(bank, administered = rep(1L, 3L), responses = rep(1L, 3L), t = 3L)
  a <- p01_sel_mmgdi(bank, post, c(0, 0, 0), ctx0, LB = 3)
  b <- p01_sel_mmgdi(bank, post, c(0, 0, 0), ctx3, LB = 3)
  expect_false(isTRUE(all.equal(a, b)))
  ## 用了 3 次 = LB 时因子为 0，第 1 题的 GDI 被压成 0
  expect_equal(b[1], 0)
})

test_that("SWDGDI 的 W 必须由研究者给定，且不能是标量", {
  bank <- make_big_bank()
  post <- rep(1 / 8, 8)
  expect_error(p01_sel_swdgdi(bank, post, c(0, 0, 0), .p01_ctx(bank)),
               "must be supplied by the researcher")
  expect_error(p01_sel_swdgdi(bank, post, c(0, 0, 0), .p01_ctx(bank), W = 1),
               "single value")
  expect_error(p01_sel_swdgdi(bank, post, c(0, 0, 0), .p01_ctx(bank),
                              W = c(1, 2)), "must have length K")
  expect_error(p01_sel_swdgdi(bank, post, c(0, 0, 0), .p01_ctx(bank),
                              W = c(1, -2, 3)), "> 0")
  v <- p01_sel_swdgdi(bank, post, c(0, 0, 0), .p01_ctx(bank), W = c(1, 1.5, 2))
  expect_equal(length(v), bank$J)
  expect_true(all(is.finite(v)))
})

test_that("SWDGDI 的 W 真的起作用", {
  bank <- make_big_bank()
  post <- rep(1 / 8, 8)
  ctx <- .p01_ctx(bank, administered = c(1L, 2L), responses = c(1L, 1L), t = 2L)
  a <- p01_sel_swdgdi(bank, post, c(0, 0, 0), ctx, W = c(1, 1, 1))
  b <- p01_sel_swdgdi(bank, post, c(0, 0, 0), ctx, W = c(1, 1, 5))
  expect_false(isTRUE(all.equal(a, b)))
})

test_that("SWDGDI 的 shortfall 与 excess 是两种口径", {
  bank <- make_big_bank()
  post <- rep(1 / 8, 8)
  ctx <- .p01_ctx(bank, administered = c(1L, 2L), responses = c(1L, 1L), t = 2L)
  a <- p01_sel_swdgdi(bank, post, c(0, 0, 0), ctx, W = c(1, 1, 1),
                      devdir = "shortfall")
  b <- p01_sel_swdgdi(bank, post, c(0, 0, 0), ctx, W = c(1, 1, 1),
                      devdir = "excess")
  expect_false(isTRUE(all.equal(a, b)))
  expect_error(p01_sel_swdgdi(bank, post, c(0, 0, 0), ctx, W = c(1, 1, 1),
                              devdir = "xxx"), "arg")
})

test_that("MLGDI 按曝光率上限排除题目", {
  bank <- make_big_bank()
  post <- rep(1 / 8, 8)
  ## 第 1 题已被 9 个被试用过，曝光率 9/10 = 0.9
  ctx <- .p01_ctx(bank, exposed = c(9L, rep(0L, bank$J - 1L)),
                  n_done = 9L, t = 0L)
  idx <- p01_sel_mlgdi(bank, post, c(0, 0, 0), ctx, LB = 99, rmax = 0.5)
  expect_equal(idx[1], -Inf)
  expect_true(all(is.finite(idx[-1])))
})

test_that("CP_SWDGDI 返回有限、非负的分数", {
  bank <- make_big_bank()
  post <- rep(1 / 8, 8)
  ctx <- .p01_ctx(bank, exposed = c(3L, rep(0L, bank$J - 1L)), n_done = 10L,
                  t = 2L, max_len = 20L)
  v <- p01_sel_cp_swdgdi(bank, post, c(0, 0, 0), ctx, W = c(1, 1, 1))
  expect_equal(length(v), bank$J)
  expect_true(all(is.finite(v)))
  expect_true(all(v >= 0))
})

test_that("曝光族都要求 p01_bank", {
  expect_error(p01_sel_mdgdi(list(), rep(0.5, 4), c(0, 0)), "p01_bank")
})
