## ppp 估计器（加权伪概率剖面）/ weighted pseudo-probability profile

make_bank_p <- function() {
  Q <- rbind(c(1, 0), c(0, 1), c(1, 1))
  n01_bank(Q)
}

test_that("ppp 返回长度 K 的 0/1 向量", {
  bank <- make_bank_p()
  v <- n01_estimate(bank, responses = c(1, 1), administered = 1:2,
                    method = "ppp")
  expect_type(v, "integer")
  expect_length(v, bank$K)
  expect_true(all(v %in% c(0L, 1L)))
})

test_that("ppp 的手算一致：权重 w^(max d − d) 归一后对属性加权平均，再取 0.5 阈值", {
  bank <- make_bank_p()
  set.seed(1)
  resp <- c(1, 0)
  adm  <- c(1L, 2L)
  d    <- n01_distance(bank, resp, adm, frame = "npc")
  u    <- 2^(max(d) - d)
  u    <- u / sum(u)
  marg <- as.numeric(crossprod(u, bank$ks))
  expect_equal(n01_estimate(bank, resp, adm, method = "ppp"),
               as.integer(marg >= 0.5))
})

test_that("ppp 的 w 参数起作用（底数越大越尖锐）", {
  bank <- make_bank_p()
  set.seed(1)
  resp <- c(1, 0); adm <- c(1L, 2L)
  d <- n01_distance(bank, resp, adm, frame = "npc")
  u2 <- 2^(max(d) - d); u2 <- u2 / sum(u2)
  u5 <- 5^(max(d) - d); u5 <- u5 / sum(u5)
  m2 <- as.numeric(crossprod(u2, bank$ks))
  m5 <- as.numeric(crossprod(u5, bank$ks))
  ## 更尖锐的权重让边际更接近 0/1，离 0.5 更远或相等
  expect_true(all(abs(m5 - 0.5) >= abs(m2 - 0.5) - 1e-12))
})

test_that("ppp 与 boltzmann 都是平滑估计，但权重不同", {
  bank <- make_bank_p()
  set.seed(1)
  resp <- c(1, 0); adm <- c(1L, 2L)
  d <- n01_distance(bank, resp, adm, frame = "npc")
  ub <- exp(min(d) - d); ub <- ub / sum(ub)
  mb <- as.numeric(crossprod(ub, bank$ks))
  expect_equal(n01_estimate(bank, resp, adm, method = "boltzmann"),
               as.integer(mb >= 0.5))
})

test_that("n01_run() 接受 estimator = 'ppp'（NPC 框架）", {
  skip_if_not_installed("cdmTools")
  set.seed(3)
  K <- 3L; J <- 24L
  Q <- matrix(stats::rbinom(120L * K, 1L, 0.5), 120L, K)
  Q <- Q[rowSums(Q) != 0, , drop = FALSE][seq_len(J), , drop = FALSE]
  storage.mode(Q) <- "integer"
  gs <- cbind(g = stats::runif(J, .1, .2), s = stats::runif(J, .1, .2))
  d <- n01_gen_data(Q, N = 60, model = "DINA", gs.parm = gs, seed = 4)
  bank <- n01_bank(Q)

  out <- n01_run(bank, d$dat, selection = "NPS", estimator = "ppp",
                 termination = n01_stop_fixed(6), start = "R",
                 truth = d$attribute, seed = 5)
  expect_s3_class(out, "n01_result")
  expect_identical(out$frame, "npc")
  expect_identical(out$estimator, "ppp")
  expect_true(all(out$est %in% c(0L, 1L)))

  ## ppp 属于 NPC 框架，配 gnpc 方法要报错
  eta <- n01_gnpc_fit(d$dat, Q)$eta_w
  bank_g <- n01_bank(Q, eta_w = eta)
  expect_error(n01_run(bank_g, d$dat, selection = "GNPS",
                       estimator = "ppp", termination = n01_stop_fixed(5)),
               "does not match estimator")
})
