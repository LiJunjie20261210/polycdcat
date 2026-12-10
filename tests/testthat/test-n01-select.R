## 方法表、分派、选一题 / method table, dispatch, pick one

Q3 <- rbind(c(1, 0, 0), c(0, 1, 0), c(0, 0, 1), c(1, 1, 0), c(1, 0, 1),
            c(0, 1, 1), c(1, 1, 1))

make_npc_bank <- function() n01_bank(Q3)

make_gnpc_bank <- function() {
  ks <- cdcat_patterns(3)
  eta <- matrix(NA_real_, nrow(Q3), nrow(ks))
  for (j in seq_len(nrow(Q3))) {
    kj <- which(Q3[j, ] == 1L)
    key <- apply(ks[, kj, drop = FALSE], 1, paste0, collapse = "")
    vals <- seq(0.1, 0.9, length.out = length(unique(key)))
    eta[j, ] <- vals[match(key, unique(key))]
  }
  n01_bank(Q3, eta_w = eta)
}

test_that("n01_methods() 是唯一的方法表", {
  m <- n01_methods()
  expect_equal(nrow(m), 8L)
  expect_named(m, c("method", "framework", "family", "needs",
                    "requires", "fun", "reference"))
  expect_equal(sum(m$framework == "npc"), 4L)
  expect_equal(sum(m$framework == "gnpc"), 4L)
  expect_equal(m$method[m$needs == "eta_w"],
               c("GNPS", "GDWIR", "GNDBS", "GHD_NDI"))
})

test_that("n01_index() 对每个方法都返回长度 J 的向量", {
  bank <- make_gnpc_bank()
  set.seed(1)
  for (m in n01_methods()$method) {
    s <- n01_index(bank, m, responses = c(1, 0), administered = 1:2)
    expect_equal(length(s), bank$J, info = m)
    expect_true(is.numeric(s), info = m)
  }
})

test_that("方法名错误时报出可用方法", {
  bank <- make_npc_bank()
  expect_error(n01_index(bank, "NPS2", 1, 1), "Unknown item selection method")
  expect_error(n01_index(bank, "NPS2", 1, 1), "NPS")
})

test_that("gnpc 方法在没有 eta_w 的题库上报错", {
  bank <- make_npc_bank()
  expect_error(n01_index(bank, "GNPS", 1, 1), "eta_w")
  expect_error(n01_index(bank, "GHD_NDI", 1, 1), "eta_w")
})

test_that("n01_select() 在候选集里取最大，并列随机，全 -Inf 时随机兜底", {
  bank <- make_npc_bank()
  set.seed(2)
  s <- n01_select(bank, "DWIR", c(1, 1), 1:2, candidates = 3:7)
  expect_true(s %in% 3:7)

  ## 只给一个候选
  expect_identical(n01_select(bank, "DWIR", c(1, 1), 1:2, candidates = 5L), 5L)

  ## 候选为空
  expect_error(n01_select(bank, "DWIR", c(1, 1), 1:2, candidates = 1:2),
               "No candidate item")
})

test_that("n01_index_table() 给出逐题明细", {
  bank <- make_npc_bank()
  set.seed(3)
  tab <- n01_index_table(bank, "NDBS", responses = 1, administered = 1)
  expect_equal(nrow(tab), bank$J)
  expect_true(all(c("item", "index", "excluded", "candidate", "chosen") %in%
                    names(tab)))
  expect_equal(sum(tab$chosen), 1L)
})
