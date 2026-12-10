## HD_NDI / GHD_NDI 选题 / weighted mean absolute deviation

make_bank2 <- function() n01_bank(rbind(c(1, 0), c(0, 1), c(1, 1)))

test_that("HD_NDI 是加权平均绝对偏差，手算一致", {
  bank <- make_bank2()
  s <- n01_sel_hd_ndi(bank, responses = 1, administered = 1)
  d <- n01_distance(bank, 1, 1)
  w <- exp(min(d) - d); w <- w / sum(w)
  p <- as.numeric(bank$irp %*% w)
  gap <- abs(sweep(bank$irp, 1L, p))
  manual <- as.numeric(gap %*% w)
  manual[1] <- -Inf
  expect_equal(s, manual)
})

test_that("0/1 的 irp 下，HD_NDI 恒等于 2p(1-p)", {
  bank <- make_bank2()
  s <- n01_sel_hd_ndi(bank, responses = c(1, 0), administered = 1:2)
  d <- n01_distance(bank, c(1, 0), 1:2)
  w <- exp(min(d) - d); w <- w / sum(w)
  p <- as.numeric(bank$irp %*% w)
  expect_equal(s[3], 2 * p[3] * (1 - p[3]))
})

test_that("NPC 框架下 NDBS 与 HD_NDI 的排序完全相同", {
  ## 2p(1-p) = 0.5 - 2(p-0.5)^2，所以"偏差最大"与"离 0.5 最近"是同一个排序
  bank <- make_bank2()
  set.seed(7)
  for (resp in list(1, 0, c(1, 1), c(0, 1), numeric(0))) {
    adm <- seq_along(resp)
    a <- n01_sel_ndbs(bank, resp, adm)
    b <- n01_sel_hd_ndi(bank, resp, adm)
    keep <- is.finite(a)
    if (sum(keep) > 1L) {
      expect_equal(order(a[keep]), order(b[keep]), info = paste(resp, collapse = ""))
    }
  }
})

test_that("已答题目为 -Inf", {
  bank <- make_bank2()
  s <- n01_sel_hd_ndi(bank, c(1, 1), 1:2)
  expect_true(all(is.infinite(s[1:2])))
  expect_true(is.finite(s[3]))
})

test_that("GHD_NDI 需要 eta_w，且与 HD_NDI 不同", {
  Q <- rbind(c(1, 0), c(0, 1), c(1, 1))
  expect_error(n01_sel_ghd_ndi(make_bank2(), 1, 1), "eta_w")

  eta <- rbind(c(0.1, 0.8, 0.1, 0.8),
               c(0.1, 0.1, 0.7, 0.7),
               c(0.1, 0.3, 0.4, 0.9))
  bank <- n01_bank(Q, eta_w = eta)
  s_n <- n01_sel_hd_ndi(bank, 1, 1)
  s_g <- n01_sel_ghd_ndi(bank, 1, 1)
  expect_equal(length(s_g), 3L)
  expect_false(isTRUE(all.equal(s_n, s_g)))
})

test_that("GHD_NDI 用的是 eta_w 的平均绝对偏差", {
  Q <- rbind(c(1, 0), c(0, 1), c(1, 1))
  eta <- rbind(c(0.1, 0.8, 0.1, 0.8),
               c(0.1, 0.1, 0.7, 0.7),
               c(0.1, 0.3, 0.4, 0.9))
  bank <- n01_bank(Q, eta_w = eta)
  s <- n01_sel_ghd_ndi(bank, 1, 1)
  d <- n01_distance(bank, 1, 1, frame = "gnpc")
  w <- exp(min(d) - d); w <- w / sum(w)
  p <- as.numeric(eta %*% w)
  gap <- abs(sweep(eta, 1L, p))
  manual <- as.numeric(gap %*% w)
  manual[1] <- -Inf
  expect_equal(s, manual)
})
