## 方法注册表、指标分派、选一题

test_that("p01_methods() 是唯一的注册表", {
  m <- p01_methods()
  expect_equal(nrow(m), 10L)
  expect_true(all(c("method", "family", "needs", "requires", "fun",
                    "reference") %in% names(m)))
  expect_equal(sort(m$method),
               sort(c("random", "KL", "PWKL", "MPWKL", "GDI", "MDGDI",
                      "MLGDI", "MMGDI", "SWDGDI", "CP_SWDGDI")))
  ## 只有 SWDGDI 系需要 W
  expect_equal(m$method[m$requires != ""], c("SWDGDI", "CP_SWDGDI"))
  ## 除 random 外都要 p1
  expect_true(all(m$needs[m$method != "random"] == "p1"))
})

test_that("p01_index() 对每个方法都返回长度 J 的向量", {
  bank <- bank_k2()
  post <- c(0.1, 0.2, 0.3, 0.4)
  set.seed(1)
  for (m in p01_methods()$method) {
    args <- if (m %in% c("SWDGDI", "CP_SWDGDI")) list(W = c(1, 2)) else list()
    v <- p01_index(bank, m, post, c(0, 0), .p01_ctx(bank), args)
    expect_equal(length(v), bank$J, info = m)
    expect_true(is.numeric(v), info = m)
  }
})

test_that("p01_index() 对未知方法报错并列出可用方法", {
  bank <- bank_k2()
  expect_error(p01_index(bank, "NPS", rep(0.25, 4)),
               "Unknown item selection method")
  expect_error(p01_index(bank, "NPS", rep(0.25, 4)), "PWKL")
})

test_that("必填参数缺失时报错点名方法", {
  bank <- bank_k2()
  expect_error(p01_index(bank, "SWDGDI", rep(0.25, 4), c(0, 0)),
               "requires the argument")
})

test_that("p01_select() 在候选集里取最大，并处理并列与 -Inf", {
  bank <- bank_k2()
  post <- c(0.1, 0.2, 0.3, 0.4)
  idx <- p01_index(bank, "PWKL", post, c(0, 0))
  best <- which(idx == max(idx))
  set.seed(1)
  expect_true(p01_select(bank, "PWKL", list(), seq_len(bank$J), post, c(0, 0))
              %in% best)
  ## 只给一个候选，必须选它
  expect_identical(p01_select(bank, "PWKL", list(), 2L, post, c(0, 0)), 2L)
  ## 候选全被排除时随机兜底，不报错
  set.seed(1)
  expect_true(p01_select(bank, "PWKL", list(), 1:2, post, c(0, 0)) %in% 1:2)
  expect_error(p01_select(bank, "PWKL", list(), integer(0), post, c(0, 0)),
               "No candidate items are available")
})

test_that("p01_select() 在没有估计时随机抽题", {
  bank <- bank_k2()
  set.seed(1)
  expect_true(p01_select(bank, "PWKL", list(), 1:3, NULL, NULL) %in% 1:3)
})

test_that("p01_index_table() 给出逐题明细", {
  bank <- bank_k2()
  tab <- p01_index_table(bank, "PWKL", post = rep(0.25, 4), est = c(0, 0))
  expect_equal(nrow(tab), bank$J)
  expect_true(all(c("item", "index", "excluded", "candidate", "chosen") %in%
                    names(tab)))
  expect_equal(sum(tab$chosen), 1L)
})
