## 多级非参数题库 / polytomous nonparametric bank

## 手算例：K=2、2 题、每题 3 类别（2 步）
##   题 1：步 1 测 A1，步 2 测 A2
##   题 2：步 1 测 A2，步 2 测 A1+A2
npoly_toy_qc <- function() {
  rbind(c(1, 1, 1, 0), c(1, 2, 0, 1),
        c(2, 1, 0, 1), c(2, 2, 1, 1))
}

test_that("模式顺序是 cdcat_patterns(K)", {
  bank <- npoly_bank(npoly_toy_qc())
  expect_equal(unname(bank$patterns),
               rbind(c(0, 0), c(1, 0), c(0, 1), c(1, 1)))
  expect_equal(bank$K, 2L)
  expect_equal(bank$J, 2L)
  expect_equal(bank$max_score, c(2L, 2L))
})

test_that("理想得分 IRP 与手算一致", {
  bank <- npoly_bank(npoly_toy_qc())
  ## 题 1：步 1 需 A1、步 2 需 A2
  ##   00 -> 0；10 -> 1；01 -> 0；11 -> 2
  expect_equal(as.integer(bank$irp[1, ]), c(0L, 1L, 0L, 2L))
  ## 题 2：步 1 需 A2、步 2 需 A1+A2
  ##   00 -> 0；10 -> 0；01 -> 1；11 -> 2
  expect_equal(as.integer(bank$irp[2, ]), c(0L, 0L, 1L, 2L))
})

test_that("合取理想类别反应 eta_c 与手算一致", {
  bank <- npoly_bank(npoly_toy_qc())
  ## 题 1 类别 1（需 A1）: 0 1 0 1
  ## 题 1 类别 2（需 A1 且 A2）: 0 0 0 1
  expect_equal(unname(bank$eta_c[[1]]),
               rbind(c(0, 1, 0, 1), c(0, 0, 0, 1)))
  ## 题 2 类别 1（需 A2）: 0 0 1 1
  ## 题 2 类别 2（需 A2 且 A1+A2）: 0 0 1 1 —— 步 2 已被 A2 决定
  expect_equal(unname(bank$eta_c[[2]]),
               rbind(c(0, 0, 1, 1), c(0, 0, 0, 1)))
})

test_that("析取理想类别反应 eta_d 与手算一致", {
  bank <- npoly_bank(npoly_toy_qc())
  ## 题 2 类别 2：步 1 需 A2（析取 = A2），步 2 需 A1 或 A2
  ##   => 只有 A2 掌握才能过类别 1；类别 2 也是 A2
  expect_equal(unname(bank$eta_d[[2]]),
               rbind(c(0, 0, 1, 1), c(0, 0, 1, 1)))
})

test_that("两个恒等式", {
  bank <- npoly_bank(npoly_toy_qc())
  for (j in seq_len(bank$J)) {
    ## (1) sum_h eta_c = IRP
    expect_equal(as.integer(colSums(bank$eta_c[[j]])), as.integer(bank$irp[j, ]))
    ## (2) eta_c <= eta_d
    expect_true(all(bank$eta_c[[j]] <= bank$eta_d[[j]]))
  }
})

test_that("坍缩类：单属性类别 2 类，双属性类别 4 类", {
  bank <- npoly_bank(npoly_toy_qc())
  ## collapsed 按 "题 × 类别" 展平，共 4 个
  expect_length(bank$collapsed, 4L)
  ## 题 1 类别 1（只看 A1）-> 2 个类，每类 2 个模式
  expect_equal(sort(unname(vapply(bank$collapsed[[1]], length, integer(1)))), c(2L, 2L))
  ## 题 1 类别 2（A1 与 A2）-> 4 个类，每类 1 个
  expect_equal(sort(unname(vapply(bank$collapsed[[2]], length, integer(1)))),
               rep(1L, 4L))
  ## 类内成员数之和 = 2^K
  for (k in seq_along(bank$collapsed)) {
    expect_equal(sum(vapply(bank$collapsed[[k]], length, integer(1))), 4L)
  }
})

test_that("加 eta_w：esc 维度与取值", {
  bank0 <- npoly_bank(npoly_toy_qc())
  ew <- lapply(seq_len(bank0$J), function(j)
    0.7 * bank0$eta_c[[j]] + 0.3 * bank0$eta_d[[j]])
  bank <- npoly_bank(npoly_toy_qc(), eta_w = ew)
  expect_equal(dim(bank$esc), c(2L, 4L))
  ## esc 是 eta_w 的列和
  for (j in seq_len(2L)) {
    expect_equal(unname(bank$esc[j, ]), colSums(bank$eta_w[[j]]))
  }
  ## 全掌握模式上，esc 应等于 IRP（eta_w 全为 1 时）
  expect_equal(unname(bank$esc[, 4]), as.numeric(bank$irp[, 4]))
  ## 范围
  expect_true(all(bank$esc >= 0))
  expect_true(all(bank$esc <= matrix(bank$max_score, 2L, 4L)))
})

test_that("J = 1 时 esc 也是 1 × 2^K", {
  Qc1 <- rbind(c(1, 1, 1, 0), c(1, 2, 0, 1))
  bank0 <- npoly_bank(Qc1)
  b1 <- npoly_bank(Qc1, eta_w = list(bank0$eta_c[[1]]))
  expect_equal(dim(b1$esc), c(1L, 4L))
})

test_that("Qc 校验的报错路径", {
  expect_error(npoly_bank(rbind(c(2, 1, 1, 0), c(2, 2, 0, 1))),
               "item ids must be 1..J")
  expect_error(npoly_bank(rbind(c(1, 1, 1, 0), c(1, 3, 0, 1))),
               "must be 1..m")
  expect_error(npoly_bank(rbind(c(1, 1, 0, 0), c(1, 2, 0, 1))),
               "needs >= 1 attribute")
  expect_error(npoly_bank(rbind(c(1, 1, 2, 0), c(1, 2, 0, 1))), "0/1")
  expect_error(npoly_bank(matrix(NA_real_, 2, 4)), "NA")
})

test_that("eta_w 校验的报错路径", {
  Qc <- npoly_toy_qc()
  bank0 <- npoly_bank(Qc)
  expect_error(npoly_bank(Qc, eta_w = list(bank0$eta_c[[1]])), "list of length")
  bad <- lapply(seq_len(2L), function(j) bank0$eta_c[[j]])
  bad[[1]] <- matrix(0.5, 1, 4)              # 行数不对
  expect_error(npoly_bank(Qc, eta_w = bad), "matrix")
  bad2 <- lapply(seq_len(2L), function(j) bank0$eta_c[[j]])
  bad2[[1]][1, 1] <- 1.5                     # 超范围
  expect_error(npoly_bank(Qc, eta_w = bad2), "\\[0, 1\\]")
})

test_that("details 与 print", {
  bank <- npoly_bank(npoly_toy_qc())
  d <- npoly_bank_details(bank)
  expect_equal(nrow(d), 2L)
  expect_equal(d$n_steps, c(2L, 2L))
  expect_equal(d$n_cat, c(3L, 3L))
  expect_equal(d$n_class, c(6L, 6L))          # 2 + 4
  expect_false(any(d$has_eta_w))
  expect_output(print(bank), "<npoly_bank>")
  expect_output(print(bank), "not calibrated")
})

test_that("非 npoly_bank 传给 details 要报错", {
  expect_error(npoly_bank_details(list()), "npoly_bank")
})

test_that("题目号与类别号必须是整数（否则 items 与内部下标错位）", {
  expect_error(npoly_bank(rbind(c(1.5, 1, 1, 0), c(1.5, 2, 0, 1))), "whole numbers")
  expect_error(npoly_bank(rbind(c(1, 1.5, 1, 0), c(1, 2.5, 0, 1))), "whole numbers")
  ## 正常情形：items 是整数向量
  bank <- npoly_bank(npoly_toy_qc())
  expect_true(is.integer(bank$items))
  expect_identical(bank$items, 1:2)
})

test_that("重复的 (题, 类别) 组合要报错", {
  expect_error(npoly_bank(rbind(c(1, 1, 1, 0), c(1, 1, 0, 1))), "must be 1..m")
})
test_that("Qc 行序与类别号不一致时，结果应与排序后完全一致", {
  q_ok  <- rbind(c(1, 1, 1, 0), c(1, 2, 0, 1))
  q_rev <- rbind(c(1, 2, 0, 1), c(1, 1, 1, 0))
  b1 <- npoly_bank(q_ok)
  b2 <- npoly_bank(q_rev)
  expect_identical(unname(b2$Qc), unname(b1$Qc))
  expect_identical(unname(b2$eta_c[[1]]), unname(b1$eta_c[[1]]))
  expect_identical(unname(b2$eta_d[[1]]), unname(b1$eta_d[[1]]))
  expect_identical(unname(b2$irp), unname(b1$irp))
})

test_that("多题乱序输入会被统一排序", {
  q3 <- rbind(c(2, 2, 0, 1, 0), c(1, 2, 0, 1, 0),
              c(2, 1, 1, 0, 0), c(1, 1, 1, 0, 0))
  b  <- npoly_bank(q3)
  expect_identical(unname(b$Qc[, 1]), c(1, 1, 2, 2))
  expect_identical(unname(b$Qc[, 2]), c(1, 2, 1, 2))
  b_sorted <- npoly_bank(q3[order(q3[, 1], q3[, 2]), ])
  expect_identical(unname(b$irp), unname(b_sorted$irp))
})

test_that("eta_c 与独立的暴力实现一致", {
  ref_eta <- function(Qc, K) {
    pats <- cdcat_patterns(K); L <- nrow(pats)
    J <- length(unique(Qc[, 1]))
    ec <- list()
    for (j in seq_len(J)) {
      rows <- which(Qc[, 1] == j); m <- length(rows)
      a <- matrix(0, m, L)
      for (h in seq_len(m)) for (ci in seq_len(L)) {
        acc <- 1
        for (b in seq_len(h)) {
          need <- which(Qc[rows[b], -(1:2)] == 1)
          acc <- acc * as.integer(all(pats[ci, need] == 1))
        }
        a[h, ci] <- acc
      }
      ec[[j]] <- a
    }
    ec
  }
  Qc <- npoly_gen_Qc(J = 4, K = 3, restricted = FALSE, seed = 61)
  b  <- npoly_bank(Qc)
  rf <- ref_eta(b$Qc, 3)
  for (j in seq_len(b$J)) {
    expect_identical(unname(b$eta_c[[j]]), rf[[j]])
  }
})

test_that("坍缩类的键等于前 h 步属性的并集", {
  Qc <- npoly_gen_Qc(J = 6, K = 4, restricted = FALSE, seed = 62)
  b  <- npoly_bank(Qc)
  for (j in seq_len(b$J)) {
    rows <- which(b$Qc[, 1] == j)
    for (h in seq_len(b$max_score[j])) {
      need <- which(colSums(b$Qc[rows[seq_len(h)], -(1:2), drop = FALSE]) > 0)
      key  <- apply(b$patterns[, need, drop = FALSE], 1L, paste0, collapse = "")
      idx  <- b$rows_of[[j]][h]
      expect_identical(sort(unique(key)), sort(names(b$collapsed[[idx]])))
    }
  }
})

test_that("eta_w 必须在坍缩类内恒定", {
  ## 题 1 只有 1 步、只测 A1；A2/A3 完全没用到
  Qc <- rbind(c(1, 1, 1, 0, 0), c(2, 1, 0, 1, 0))
  b  <- npoly_bank(Qc)
  cls <- b$collapsed[[b$rows_of[[1]][1]]]
  ii  <- cls[[2]]                       # 同一类（都是 A1 = 1）

  ## 类内恒定：合法
  expect_s3_class(npoly_bank(Qc, eta_w = b$eta_c), "npoly_bank")
  ew <- lapply(seq_len(b$J), function(j) 0.7 * b$eta_c[[j]] + 0.3 * b$eta_d[[j]])
  expect_s3_class(npoly_bank(Qc, eta_w = ew), "npoly_bank")

  ## 类内给不同值：报错
  bad <- lapply(seq_len(b$J), function(j) b$eta_c[[j]])
  bad[[1]][1, ii[1]] <- 0.9
  bad[[1]][1, ii[2]] <- 0.2
  expect_error(npoly_bank(Qc, eta_w = bad), "constant within a collapsed class")

  ## 标定产物天然合法
  cp <- list(c(0.2, 0.8), c(0.3, 0.7))
  d  <- npoly_gen_data(Qc, N = 300, model = "GDINA", catprob.parm = cp, seed = 1)
  expect_s3_class(npoly_calibrate(d$dat, Qc), "npoly_bank")
})
