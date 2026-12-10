## n01 题库 / the nonparametric item bank

Q3 <- rbind(c(1, 0, 0), c(0, 1, 0), c(0, 0, 1), c(1, 1, 0), c(1, 0, 1),
            c(0, 1, 1), c(1, 1, 1))

test_that("n01_bank() 只需要 Q / only Q is required", {
  bank <- n01_bank(Q3)
  expect_s3_class(bank, "n01_bank")
  expect_null(bank$eta_w)
  expect_equal(bank$J, 7L)
  expect_equal(bank$K, 3L)
  expect_equal(dim(bank$ks), c(8L, 3L))
  expect_equal(dim(bank$irp), c(7L, 8L))
  expect_identical(bank$params, "none")
  expect_identical(bank$source, "user")
})

test_that("irp 是合取理想反应 / conjunctive ideal response", {
  Q <- rbind(c(1, 0), c(0, 1), c(1, 1))
  bank <- n01_bank(Q)
  ## 模式表 00, 10, 01, 11
  expect_equal(bank$irp[1, ], c(0L, 1L, 0L, 1L))   # 测 A1
  expect_equal(bank$irp[2, ], c(0L, 0L, 1L, 1L))   # 测 A2
  expect_equal(bank$irp[3, ], c(0L, 0L, 0L, 1L))   # 测 A1A2：只有 11 全掌握
})

test_that("n01_bank() 校验 Q", {
  expect_error(n01_bank("a"), "must be a matrix")
  expect_error(n01_bank(matrix(NA_real_, 2, 2)), "not contain NA")
  expect_error(n01_bank(matrix(c(0, 2, 1, 1), 2, 2)), "only contain 0 and 1")
  expect_error(n01_bank(matrix(0, 2, 2)), "all-zero row")
  expect_error(n01_bank(rbind(c(1, 0), c(0, 0))), "all-zero row")
})

test_that("eta_w 的维度、范围、NA 都会被挡住", {
  bank <- n01_bank(Q3)
  expect_error(n01_bank(Q3, eta_w = matrix(0.5, 6, 8)), "7 x 8")
  bad <- matrix(0.5, 7, 8); bad[1, 1] <- NA
  expect_error(n01_bank(Q3, eta_w = bad), "not contain NA")
  bad2 <- matrix(0.5, 7, 8); bad2[1, 1] <- 1.5
  expect_error(n01_bank(Q3, eta_w = bad2), "values must be in")
  expect_error(n01_bank(Q3, eta_w = "a"), "numeric matrix")
})

test_that("eta_w 必须只依赖所测属性（构造性质，硬校验）", {
  ## 第 1 题测 A1：模式 000 与 010 在该题上相同，取值必须相等
  eta <- matrix(0.5, 7, 8)
  expect_silent(n01_bank(Q3, eta_w = eta))
  eta_bad <- eta
  eta_bad[1, 1] <- 0.2   # 第 1 题、模式 000
  eta_bad[1, 3] <- 0.7   # 第 1 题、模式 010  —— 只依赖 A1，两者必须相等
  expect_error(n01_bank(Q3, eta_w = eta_bad), "varies across patterns")
})

test_that("合法的 eta_w 能通过 / a valid eta_w passes", {
  ## 按题所测属性构造：同格子取同一个值
  ks <- cdcat_patterns(3)
  eta <- matrix(NA_real_, 7, 8)
  for (j in seq_len(7)) {
    kj <- which(Q3[j, ] == 1L)
    key <- apply(ks[, kj, drop = FALSE], 1, paste0, collapse = "")
    vals <- seq(0.1, 0.9, length.out = length(unique(key)))
    eta[j, ] <- vals[match(key, unique(key))]
  }
  bank <- n01_bank(Q3, eta_w = eta)
  expect_equal(dim(bank$eta_w), c(7L, 8L))
  ## 四个测三属性的题之外，测 1 个属性的题每行只有 2 个不同取值
  expect_equal(length(unique(bank$eta_w[1, ])), 2L)
})

test_that("n01_bank_details() 逐题给出信息", {
  bank <- n01_bank(Q3)
  d <- n01_bank_details(bank)
  expect_equal(nrow(d), 7L)
  expect_true(all(c("item", "n_attributes", "q", "n_master") %in% names(d)))
  expect_equal(d$n_attributes, rowSums(Q3))
  expect_equal(d$n_master, rowSums(bank$irp))
  expect_false("eta_w_min" %in% names(d))
})

test_that("print() 说明当前支持哪个框架", {
  bank <- n01_bank(Q3)
  expect_output(print(bank), "NPC")
  expect_output(print(n01_bank(Q3, eta_w = matrix(0.5, 7, 8))), "GNPC")
})
