## 组合有效性：启动规则 × 选题方法，以及四条终止规则
## Combinations: start rules x selection methods, and the four termination rules

make_combo_fixture <- function(N = 60L, seed = 11L) {
  set.seed(seed)
  K <- 3L; J <- 30L
  Q <- matrix(stats::rbinom(150L * K, 1L, 0.5), 150L, K)
  Q <- Q[rowSums(Q) != 0, , drop = FALSE][seq_len(J), , drop = FALSE]
  storage.mode(Q) <- "integer"
  gs <- cbind(g = stats::runif(J, 0.05, 0.15), s = stats::runif(J, 0.05, 0.15))
  d   <- n01_gen_data(Q, N = N, model = "GDINA", gs.parm = gs, seed = seed + 1L)
  cal <- n01_gen_data(Q, N = 120, model = "GDINA", gs.parm = gs, seed = seed + 2L)
  list(Q = Q, dat = d$dat, truth = d$attribute, cal = cal$dat)
}

fx <- make_combo_fixture()

test_that("8 选题 x 3 启动 x 4 终止 = 96 个组合全部跑通", {
  skip_if_not_installed("cdmTools")
  eta <- n01_gnpc_fit(fx$cal, fx$Q)$eta_w
  bank_npc  <- n01_bank(fx$Q)
  bank_gnpc <- n01_bank(fx$Q, eta_w = eta)
  tab <- n01_methods()
  J <- nrow(fx$Q)

  terms <- list(
    fixed = n01_stop_fixed(6),
    MDRM  = n01_stop_mdrm(0.6, max_length = 8),
    DRDSM = n01_stop_drdsm(0.6, 0.2, max_length = 8),
    NDBI  = n01_stop_ndbi(0.6, 0.1, max_length = 8)
  )

  for (i in seq_len(nrow(tab))) {
    bank <- if (tab$framework[i] == "gnpc") bank_gnpc else bank_npc
    for (st in c("random", "Q", "R")) {
      for (tn in names(terms)) {
        lab <- paste(tab$method[i], st, tn)
        out <- n01_run(bank, fx$dat, selection = tab$method[i],
                       estimator = tab$framework[i], start = st,
                       termination = terms[[tn]], truth = fx$truth, seed = 5)
        expect_s3_class(out, "n01_result")
        expect_true(all(out$test_length >= 1L), info = lab)
        expect_true(all(out$test_length <= terms[[tn]]$max_length), info = lab)
        expect_true(all(out$test_length <= J), info = lab)
        expect_true(all(out$est %in% c(0L, 1L)), info = lab)
        expect_false(anyNA(out$est), info = lab)
        expect_true(all(abs(rowSums(out$weights) - 1) < 1e-8), info = lab)
        ## 同一个人不重复施测同一题
        expect_true(all(vapply(out$administered, anyDuplicated, integer(1)) == 0L),
                    info = lab)
      }
    }
  }
})

test_that("边界情况：N=1、全对、全错、t1 取 0 或 1", {
  skip_if_not_installed("cdmTools")
  bank <- n01_bank(fx$Q)
  J <- nrow(fx$Q)

  out1 <- n01_run(bank, fx$dat[1, , drop = FALSE], selection = "DWIR",
                  termination = n01_stop_fixed(5),
                  truth = fx$truth[1, , drop = FALSE], seed = 1)
  expect_equal(length(out1$test_length), 1L)

  out2 <- n01_run(bank, matrix(1L, 10, J), selection = "NDBS",
                  termination = n01_stop_fixed(6))
  expect_true(all(out2$test_length == 6L))

  out3 <- n01_run(bank, matrix(0L, 10, J), selection = "NDBS",
                  termination = n01_stop_fixed(6))
  expect_true(all(out3$test_length == 6L))

  ## t1 = 1：永不触发，跑满上限
  o4 <- n01_run(bank, fx$dat, selection = "DWIR",
                termination = n01_stop_mdrm(1, max_length = 5))
  expect_true(all(o4$test_length == 5L))

  ## t1 = 0：第一题后就满足
  o5 <- n01_run(bank, fx$dat, selection = "DWIR",
                termination = n01_stop_mdrm(0, max_length = 8))
  expect_true(all(o5$test_length == 1L))

  ## 定长 = 题库题数
  o6 <- n01_run(bank, fx$dat, selection = "DWIR",
                termination = n01_stop_fixed(J))
  expect_true(all(o6$test_length == J))
})

test_that("四条终止规则都真的会停，且题量随阈值单调", {
  skip_if_not_installed("cdmTools")
  bank <- n01_bank(fx$Q)
  len <- function(term) {
    out <- n01_run(bank, fx$dat, selection = "HD_NDI", estimator = "npc",
                   start = "random", termination = term, truth = fx$truth,
                   seed = 5)
    mean(out$test_length)
  }

  ## 定长：精确
  expect_equal(len(n01_stop_fixed(6)), 6)

  ## MDRM：阈值越高、停得越晚
  l1 <- len(n01_stop_mdrm(0.95, max_length = 20))
  l2 <- len(n01_stop_mdrm(0.50, max_length = 20))
  l3 <- len(n01_stop_mdrm(0.10, max_length = 20))
  expect_true(l1 >= l2 && l2 >= l3)
  expect_true(l1 > l3)

  ## DRDSM：第二标准越严、停得越晚
  d1 <- len(n01_stop_drdsm(0.5, 0.40, max_length = 20))
  d2 <- len(n01_stop_drdsm(0.5, 0.05, max_length = 20))
  expect_true(d2 >= d1)

  ## NDBI：阈值越小、停得越晚
  n1 <- len(n01_stop_ndbi(0, 0.30, max_length = 20))
  n2 <- len(n01_stop_ndbi(0, 0.05, max_length = 20))
  expect_true(n2 >= n1)

  ## 全部不超上限
  expect_true(max(l1, l2, l3, d1, d2, n1, n2) <= 20)
})

test_that("GNPC 框架下终止规则同样有效（回归：eta_w 带列名的坑）", {
  skip_if_not_installed("cdmTools")
  eta <- n01_gnpc_fit(fx$cal, fx$Q)$eta_w
  colnames(eta) <- apply(cdcat_patterns(3), 1, paste0, collapse = "")  # 故意带列名
  bank <- n01_bank(fx$Q, eta_w = eta)

  ## 题库应当把列名去掉
  expect_null(colnames(bank$eta_w))

  ## n01_shares 的名字必须严格是 first / second / ndbi
  sh <- n01_shares(bank, c(1, 0), 1:2, frame = "gnpc")
  expect_named(sh, c("first", "second", "ndbi"))

  for (term in list(n01_stop_mdrm(0.8, max_length = 20),
                    n01_stop_drdsm(0.8, 0.2, max_length = 20),
                    n01_stop_ndbi(0.8, 0.1, max_length = 20))) {
    out <- n01_run(bank, fx$dat, selection = "GHD_NDI", estimator = "gnpc",
                   start = "random", termination = term, truth = fx$truth,
                   seed = 5)
    expect_s3_class(out, "n01_result")
    expect_true(all(out$test_length >= 1))
    expect_true(all(out$test_length <= 20))
  }
})

test_that("n01_distance 与 n01_weights 不带名字", {
  skip_if_not_installed("cdmTools")
  eta <- n01_gnpc_fit(fx$cal, fx$Q)$eta_w
  colnames(eta) <- paste0("p", seq_len(ncol(eta)))
  bank <- n01_bank(fx$Q, eta_w = eta)
  d <- n01_distance(bank, c(1, 0), 1:2, frame = "gnpc")
  expect_null(names(d))
  w <- n01_weights(bank, c(1, 0), 1:2, frame = "gnpc")
  expect_null(names(w))
})

test_that("first_item 固定首题（n01）", {
  Q  <- n01_gen_Q(K = 3, J = 10, seed = 411)
  gs <- c(0.15, 0.15)
  b  <- n01_bank(Q)
  d  <- n01_gen_data(Q, N = 40, model = "DINA", gs.parm = gs, seed = 412)
  set.seed(413); fi <- sample.int(10, 40, replace = TRUE)

  o <- n01_run(b, d$dat, selection = "NPS", termination = n01_stop_fixed(4L),
               truth = d$attribute, first_item = fi, seed = 414)
  expect_identical(vapply(o$administered, function(a) a[1], integer(1)),
                   as.integer(fi))
  expect_identical(as.integer(o$first_item), as.integer(fi))
  expect_error(n01_run(b, d$dat, termination = n01_stop_fixed(3L),
                       first_item = rep(99L, 40)), "1\\.\\.10")

  on2 <- n01_run(b, d$dat, selection = "DWIR", termination = n01_stop_fixed(4L),
                 first_item = fi, seed = 414)
  expect_identical(vapply(o$administered, function(a) a[1], integer(1)),
                   vapply(on2$administered, function(a) a[1], integer(1)))
})
