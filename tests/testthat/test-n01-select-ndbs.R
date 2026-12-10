## NDBS / GNDBS 选题 / dynamic binary search

make_bank2 <- function() n01_bank(rbind(c(1, 0), c(0, 1), c(1, 1)))

test_that("NDBS 的手算一致", {
  bank <- make_bank2()
  s <- n01_sel_ndbs(bank, responses = 1, administered = 1)
  d <- n01_distance(bank, 1, 1)
  w <- exp(min(d) - d); w <- w / sum(w)
  p <- as.numeric(bank$irp %*% w)
  manual <- -abs(p - 0.5)
  manual[1] <- -Inf
  expect_equal(s, manual)
})

test_that("NDBS 偏好期望答对概率接近 0.5 的题", {
  bank <- make_bank2()
  s <- n01_sel_ndbs(bank, responses = 1, administered = 1)
  ## 分数越高 => |p-0.5| 越小
  keep <- is.finite(s)
  expect_true(all(abs(s[keep] + 0.5) <= 0.5 + 1e-12))
})

test_that("已答题目为 -Inf", {
  bank <- make_bank2()
  s <- n01_sel_ndbs(bank, c(1, 1), 1:2)
  expect_true(all(is.infinite(s[1:2])))
  expect_true(is.finite(s[3]))
})

test_that("GNDBS 需要 eta_w，且与 NDBS 不同", {
  Q <- rbind(c(1, 0), c(0, 1), c(1, 1))
  expect_error(n01_sel_gndbs(make_bank2(), 1, 1), "eta_w")

  eta <- rbind(c(0.1, 0.8, 0.1, 0.8),
               c(0.1, 0.1, 0.7, 0.7),
               c(0.1, 0.3, 0.4, 0.9))
  bank <- n01_bank(Q, eta_w = eta)
  s_n <- n01_sel_ndbs(bank, 1, 1)
  s_g <- n01_sel_gndbs(bank, 1, 1)
  expect_equal(length(s_g), 3L)
  expect_false(isTRUE(all.equal(s_n, s_g)))
})

test_that("GNDBS 分子仍用 irp（照参考实现）", {
  Q <- rbind(c(1, 0), c(0, 1), c(1, 1))
  eta <- rbind(c(0.1, 0.8, 0.1, 0.8),
               c(0.1, 0.1, 0.7, 0.7),
               c(0.1, 0.3, 0.4, 0.9))
  bank <- n01_bank(Q, eta_w = eta)
  s <- n01_sel_gndbs(bank, 1, 1)
  d <- n01_distance(bank, 1, 1, frame = "gnpc")
  w <- exp(min(d) - d); w <- w / sum(w)
  p <- as.numeric(bank$irp %*% w)    # 分子是 irp
  manual <- -abs(p - 0.5)
  manual[1] <- -Inf
  expect_equal(s, manual)
})
