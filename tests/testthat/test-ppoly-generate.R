## Qc 生成与数据生成 / Qc generation and data simulation

test_that("默认全部 3 个类别（每题 2 步）", {
  Qc <- ppoly_gen_Qc(J = 8, K = 3, seed = 1)
  expect_equal(nrow(Qc), 16L)
  expect_true(all(table(Qc[, 1]) == 2L))
  expect_equal(ncol(Qc), 2L + 3L)
  expect_equal(colnames(Qc), c("item", "step", "A1", "A2", "A3"))
})

test_that("restricted：每步至少 1 个属性、各步互不相同", {
  Qc <- ppoly_gen_Qc(J = 20, K = 4, seed = 3)
  expect_true(all(rowSums(Qc[, -(1:2)]) >= 1L))
  for (j in unique(Qc[, 1])) {
    m <- Qc[Qc[, 1] == j, -(1:2), drop = FALSE]
    expect_equal(nrow(unique(m)), nrow(m), info = paste("item", j))
  }
})

test_that("unrestricted：各步测同一组属性", {
  Qc <- ppoly_gen_Qc(J = 15, K = 4, mode = "unrestricted", seed = 5)
  for (j in unique(Qc[, 1])) {
    m <- Qc[Qc[, 1] == j, -(1:2), drop = FALSE]
    expect_equal(nrow(unique(m)), 1L, info = paste("item", j))
  }
})

test_that("n_categories 控制各类别的题目数量", {
  Qc <- ppoly_gen_Qc(J = 6, K = 3, seed = 2,
                     n_categories = c("2" = 2, "3" = 3, "4" = 1))
  steps <- as.vector(table(Qc[, 1]))
  expect_equal(steps, c(1L, 1L, 2L, 2L, 2L, 3L))
})

test_that("n_categories 的校验", {
  ## 数量之和必须等于 J
  expect_error(ppoly_gen_Qc(J = 5, K = 3, n_categories = c("3" = 2)),
               "must equal J")
  ## 类别数至少为 2
  expect_error(ppoly_gen_Qc(J = 3, K = 3, n_categories = c("1" = 3)),
               "minimum is 2")
  ## 长度为 1 的无名向量 = 全部题都用这个类别数（不再是错误）
  expect_silent(ppoly_gen_Qc(J = 3, K = 3, n_categories = c(3)))
})

test_that("restricted 下步数不能超过属性数", {
  ## K = 2 只有 2 个属性，做不出 4 步互不重叠的题
  expect_error(ppoly_gen_Qc(J = 1, K = 2, n_categories = c("5" = 1)),
               "cannot exceed the number of attributes")
})

test_that("restricted：同一题的属性在各步之间互不重叠", {
  for (cfg in list(c(20L, 4L), c(20L, 5L), c(15L, 3L))) {
    Qc <- ppoly_gen_Qc(J = cfg[1], K = cfg[2], mode = "restricted",
                       p_attr = 0.4, seed = 61)
    A  <- Qc[, -(1:2)]
    per <- split(seq_len(nrow(Qc)), Qc[, 1])
    expect_true(all(vapply(per, function(ii)
      all(colSums(A[ii, , drop = FALSE]) <= 1L), logical(1))))
    expect_true(all(rowSums(A) >= 1L))
  }
})

test_that("restricted：每步恰好是属性集合的一个划分", {
  Qc <- ppoly_gen_Qc(J = 3L, K = 4L, mode = "restricted",
                     n_categories = c("4" = 3), seed = 62)
  per <- split(seq_len(nrow(Qc)), Qc[, 1])
  A   <- Qc[, -(1:2)]
  for (ii in per) {
    M <- A[ii, , drop = FALSE]
    ## 每列最多一个 1（互不重叠），每行至少一个 1（非空）
    expect_lte(max(colSums(M)), 1L)
    expect_true(all(rowSums(M) >= 1L))
    ## 各步互不相同
    expect_equal(nrow(unique(M)), nrow(M))
  }
})

test_that("p_attr 是外部可调参数", {
  ## p_attr 越大，每题测的属性越多（用大样本比较平均属性数）
  small <- ppoly_gen_Qc(J = 200, K = 5, p_attr = 0.05, seed = 7)
  large <- ppoly_gen_Qc(J = 200, K = 5, p_attr = 0.50, seed = 7)
  expect_lt(mean(rowSums(large[, -(1:2)])), 5)
  expect_lt(mean(rowSums(small[, -(1:2)])),
            mean(rowSums(large[, -(1:2)])))
})

test_that("ppoly_gen_data() 生成的作答在 0..m_j 内", {
  skip_if_not_installed("GDINA")
  Qc <- ppoly_gen_Qc(J = 5, K = 3, seed = 11,
                     n_categories = c("2" = 2, "3" = 2, "4" = 1))
  invisible(utils::capture.output(d <- ppoly_gen_data(Qc, N = 300, catprob.parm = ppoly_make_parms(Qc, seed = 12), seed = 12)))
  m <- as.vector(table(Qc[, 1]))
  expect_equal(dim(d$dat), c(300L, 5L))
  expect_equal(dim(d$attribute), c(300L, 3L))
  expect_true(all(d$dat[, 1] <= m[1]))
  expect_true(all(d$dat >= 0))
  for (j in seq_len(5L)) expect_true(all(d$dat[, j] <= m[j]))
  ## 每题的取值应当覆盖 0..m_j 的全部类别（N 足够大）
  for (j in seq_len(5L)) {
    expect_equal(sort(unique(d$dat[, j])), 0:m[j], info = paste("item", j))
  }
})

test_that("quality = 'LD' 让题目更差（同模式下得分更低）", {
  skip_if_not_installed("GDINA")
  Qc <- ppoly_gen_Qc(J = 6, K = 3, seed = 21)
  invisible(utils::capture.output(
    hd <- ppoly_gen_data(Qc, N = 400, model = "DINA",
                         catprob.parm = ppoly_make_parms(Qc, quality = "HD", seed = 22),
                         seed = 22)))
  invisible(utils::capture.output(
    ld <- ppoly_gen_data(Qc, N = 400, model = "DINA",
                         catprob.parm = ppoly_make_parms(Qc, quality = "LD", seed = 22),
                         seed = 22)))
  expect_gt(mean(hd$dat), mean(ld$dat))
})

## ---------------------------------------------------------------------------
## 参数必须从外部导入：三种形式
## ---------------------------------------------------------------------------

test_that("不给参数要报错", {
  Qc <- ppoly_gen_Qc(J = 3, K = 2, seed = 1)
  expect_error(ppoly_gen_data(Qc, N = 20), "must be supplied externally")
})

test_that("三种参数给两种要报错", {
  Qc <- ppoly_gen_Qc(J = 3, K = 2, seed = 1)
  cp <- ppoly_make_parms(Qc, seed = 2)
  expect_error(ppoly_gen_data(Qc, N = 20, gs.parm = c(0.1, 0.1),
                              catprob.parm = cp),
               "Supply only one of")
})

test_that("gs.parm 接受向量、矩阵、数据框三种写法", {
  Qc <- ppoly_gen_Qc(J = 3, K = 2, seed = 3)
  ns <- nrow(Qc)
  ## 向量：所有步同值
  d1 <- ppoly_gen_data(Qc, N = 50, gs.parm = c(0.1, 0.1), seed = 4)
  expect_equal(dim(d1$dat), c(50L, 3L))
  ## 矩阵：每步一行
  gs <- cbind(g = rep(0.1, ns), s = rep(0.1, ns))
  d2 <- ppoly_gen_data(Qc, N = 50, gs.parm = gs, seed = 4)
  expect_equal(dim(d2$dat), c(50L, 3L))
  ## 数据框
  d3 <- ppoly_gen_data(Qc, N = 50, gs.parm = as.data.frame(gs), seed = 4)
  expect_equal(dim(d3$dat), c(50L, 3L))
})

test_that("gs.parm 行数必须等于总步数（不是题目数）", {
  Qc <- ppoly_gen_Qc(J = 4, K = 2, seed = 5)     # 4 题、每题 2 步 -> 8 步
  expect_error(ppoly_gen_data(Qc, N = 20, gs.parm = cbind(g = 0.1, s = 0.1)),
               "number of steps")
})

test_that("delta.parm 能生成数据", {
  Qc <- ppoly_gen_Qc(J = 3, K = 2, seed = 6)
  dl <- lapply(seq_len(nrow(Qc)), function(s) {
    Kj <- sum(Qc[s, -(1:2)])
    c(0.05, rep(0.08, 2^Kj - 1))
  })
  d <- ppoly_gen_data(Qc, N = 100, delta.parm = dl, seed = 7)
  expect_equal(dim(d$dat), c(100L, 3L))
  expect_true(all(d$dat >= 0))
})

test_that("catprob.parm 的长度与范围都要校验", {
  Qc <- ppoly_gen_Qc(J = 3, K = 2, seed = 8)
  cp <- ppoly_make_parms(Qc, seed = 9)
  ## 长度不对
  expect_error(ppoly_gen_data(Qc, N = 20, catprob.parm = cp[-1]), "one element per step")
  ## 某一步的概率个数不对
  bad <- cp; bad[[1]] <- c(0.5, 0.5, 0.5)
  expect_error(ppoly_gen_data(Qc, N = 20, catprob.parm = bad), "must have length")
  ## 超出 [0, 1]
  bad2 <- cp; bad2[[1]] <- rep(1.5, length(bad2[[1]]))
  expect_error(ppoly_gen_data(Qc, N = 20, catprob.parm = bad2), "\\[0, 1\\]")
})

test_that("ppoly_make_parms() 的长度等于总步数且单调", {
  Qc <- ppoly_gen_Qc(J = 5, K = 3, seed = 10)
  cp <- ppoly_make_parms(Qc, quality = "HD", seed = 11)
  expect_length(cp, nrow(Qc))
  for (s in seq_len(nrow(Qc))) {
    Kj <- sum(Qc[s, -(1:2)])
    expect_length(cp[[s]], 2^Kj)
    expect_true(all(cp[[s]] >= 0 & cp[[s]] <= 1))
    ## 按掌握个数单调不减
    m <- rowSums(cdcat_patterns(Kj))
    o <- order(m)
    expect_true(all(diff(cp[[s]][o]) >= -1e-12))
  }
})

test_that("ppoly_bank_from_parms() 不拟合也能建库", {
  Qc <- ppoly_gen_Qc(J = 4, K = 3, seed = 12)
  cp <- ppoly_make_parms(Qc, seed = 13)
  bank <- ppoly_bank_from_parms(Qc, catprob.parm = cp)
  expect_s3_class(bank, "ppoly_bank")
  expect_equal(bank$J, 4L)
  expect_equal(bank$K, 3L)
  for (j in seq_len(4L)) {
    expect_equal(colSums(bank$probs[[j]]), rep(1, 2^3L), tolerance = 1e-8)
  }
  expect_match(bank$source, "External parameters")
})

test_that("同一套参数生成的题库与数据的参数一致", {
  Qc <- ppoly_gen_Qc(J = 3, K = 2, seed = 14)
  cp <- ppoly_make_parms(Qc, seed = 15)
  bank <- ppoly_bank_from_parms(Qc, catprob.parm = cp)
  ## 用大样本核对 P(X=0) 与 1 - S(第 1 步)
  d <- ppoly_gen_data(Qc, N = 4000, catprob.parm = cp, seed = 16)
  for (j in seq_len(3L)) {
    s1 <- cp[[which(bank$Qc[, 1] == j)[1]]]
    ## 模式全 0（第一行）下第 1 步的成功概率
    expect_equal(bank$probs[[j]][1, 1], 1 - s1[1], tolerance = 1e-8)
    expect_lt(abs(mean(d$dat[, j] == 0) - mean(bank$probs[[j]][1, ])), 0.05)
  }
})
test_that("n_categories 支持三种写法（与 npoly 一致）", {
  ## 写法 0：长度 J 的向量
  Qa <- ppoly_gen_Qc(J = 10, K = 4,
                     n_categories = c(2,2,2,3,3,3,3,4,4,4), seed = 71)
  expect_identical(as.vector(table(Qa[, 1])), c(rep(1L,3), rep(2L,4), rep(3L,3)))

  ## 写法 0：标量
  Qs <- ppoly_gen_Qc(J = 8, K = 4, n_categories = 3, seed = 72)
  expect_true(all(as.vector(table(Qs[, 1])) == 2L))

  ## 写法 1：题目范围
  Qb <- ppoly_gen_Qc(J = 10, K = 4, n_categories = c("1:5" = 2, "6:10" = 3), seed = 73)
  expect_identical(as.vector(table(Qb[, 1])), c(rep(1L,5), rep(2L,5)))

  ## 写法 2：题数
  Qc <- ppoly_gen_Qc(J = 10, K = 4, n_categories = c("2" = 5, "3" = 5), seed = 74)
  expect_identical(as.vector(table(Qc[, 1])), c(rep(1L,5), rep(2L,5)))
})

test_that("n_categories 三种写法的报错", {
  expect_error(ppoly_gen_Qc(J = 10, K = 4, n_categories = c(2, 3)),
               "length 1 or J")
  expect_error(ppoly_gen_Qc(J = 10, K = 4, n_categories = c("1:6" = 2, "5:10" = 3)),
               "overlaps an earlier range")
  expect_error(ppoly_gen_Qc(J = 10, K = 4, n_categories = c("1:5" = 2)),
               "do not cover all items")
  expect_error(ppoly_gen_Qc(J = 10, K = 4, n_categories = c("1:5" = 2, "3" = 5)),
               "cannot mix")
  expect_error(ppoly_gen_Qc(J = 10, K = 4, n_categories = c("1:10" = 1)),
               "minimum is 2")
})
test_that("ppoly_bank_from_parms 不扰动调用者的随机流", {
  Qc <- ppoly_gen_Qc(J = 4, K = 3, p_attr = 0.5, seed = 81,
                     n_categories = c("2" = 2, "3" = 2))
  cp <- ppoly_make_parms(Qc, quality = "HD", seed = 82)

  set.seed(999)
  before <- .Random.seed
  invisible(ppoly_bank_from_parms(Qc, model = "GDINA", catprob.parm = cp))
  expect_identical(.Random.seed, before)

  set.seed(999); x1 <- stats::runif(3)
  set.seed(999)
  invisible(ppoly_bank_from_parms(Qc, model = "GDINA", catprob.parm = cp))
  expect_identical(stats::runif(3), x1)
})

test_that("单题 Qc 生成数据时给出明确报错", {
  Qc1 <- rbind(c(1, 1, 1, 0))
  expect_error(ppoly_gen_data(Qc1, N = 10, model = "DINA",
                              gs.parm = c(0.15, 0.15)),
               "at least 2 items")
})

test_that("题库的派生量与 probs 自洽", {
  Qc <- ppoly_gen_Qc(J = 6, K = 3, p_attr = 0.5, seed = 91,
                     n_categories = c("2" = 2, "3" = 2, "4" = 2))
  cp <- ppoly_make_parms(Qc, quality = "HD", seed = 92)
  b  <- ppoly_bank_from_parms(Qc, model = "GDINA", catprob.parm = cp)

  for (j in seq_len(b$J)) {
    P <- b$probs[[j]]
    m <- b$max_score[j]
    ## 每个模式上概率和为 1
    expect_equal(max(abs(colSums(P) - 1)), 0, tolerance = 1e-12)
    ## esc = Σ b·P(X=b)
    expect_equal(b$esc[j, ], as.numeric(colSums((0:m) * P)), tolerance = 1e-12)
    ## above = P(X ≥ 1)
    expect_equal(b$above[j, ], as.numeric(colSums(P[-1, , drop = FALSE])),
                 tolerance = 1e-12)
    ## kl 对角为 0
    expect_equal(max(abs(diag(b$kl[j, , ]))), 0, tolerance = 1e-12)
  }
})

test_that("题库 probs 与数据生成的真实概率一致（大样本）", {
  Qc <- ppoly_gen_Qc(J = 3, K = 2, p_attr = 0.5, seed = 93,
                     n_categories = c("3" = 3))
  cp <- ppoly_make_parms(Qc, quality = "HD", seed = 94)
  b  <- ppoly_bank_from_parms(Qc, model = "GDINA", catprob.parm = cp)
  d  <- ppoly_gen_data(Qc, N = 20000, model = "GDINA", catprob.parm = cp, seed = 95)

  for (j in seq_len(b$J)) {
    emp <- as.numeric(table(factor(d$dat[, j], levels = 0:b$max_score[j]))) / nrow(d$dat)
    truth <- as.numeric(rowMeans(b$probs[[j]]))
    expect_equal(emp, truth, tolerance = 0.03)
  }
})

test_that("ppoly_gen_data 支持四种属性分布", {
  Qc <- ppoly_gen_qc2 <- ppoly_gen_Qc(J = 3, K = 2, seed = 111)
  cp <- lapply(seq_len(nrow(Qc)), function(s) {
    Kj <- sum(Qc[s, -(1:2)]); seq(0.1, 0.9, length.out = 2^Kj)
  })

  d1 <- ppoly_gen_data(Qc, N = 200, model = "GDINA", catprob.parm = cp,
                       att.dist = "uniform", seed = 112)
  expect_equal(nrow(d1$attribute), 200L)

  set.seed(113)
  hop <- list(theta = stats::rnorm(300),
              lambda = matrix(c(1.5, 1.2, -0.2, -0.1), 2, 2))
  d2 <- ppoly_gen_data(Qc, N = 300, model = "GDINA", catprob.parm = cp,
                       att.dist = "higher.order", higher.order.parm = hop,
                       seed = 114)
  expect_gt(stats::cor(d2$attribute)[1, 2], 0.2)

  mnp <- list(mean = c(0, 0), sigma = matrix(c(1, .5, .5, 1), 2, 2),
              cutoffs = c(0, 0))
  d3 <- ppoly_gen_data(Qc, N = 300, model = "GDINA", catprob.parm = cp,
                       att.dist = "mvnorm", mvnorm.parm = mnp, seed = 115)
  expect_gt(stats::cor(d3$attribute)[1, 2], 0.2)

  att <- matrix(c(0, 0, 1, 0, 0, 1, 1, 1), ncol = 2, byrow = TRUE)
  d4 <- ppoly_gen_data(Qc, N = 4, model = "GDINA", catprob.parm = cp,
                       attribute = att, seed = 116)
  expect_identical(unname(d4$attribute), unname(att))
})

test_that("ppoly_make_parms() 能按模型造 IRP", {
  Qc <- ppoly_gen_Qc(J = 12, K = 5, seed = 701,
                     n_categories = c("2" = 4, "3" = 4, "4" = 4))
  mdl <- rep(c("DINA", "GDINA", "DINO", "ACDM"), each = 3)
  cp  <- ppoly_make_parms(Qc, model = mdl, quality = "HD", seed = 702)
  item_m <- mdl[Qc[, 1]]

  ## 两档模型：每一步只有两个不同取值
  for (m in c("DINA", "DINO")) {
    idx <- which(item_m == m)
    expect_true(all(vapply(cp[idx], function(v) length(unique(v)) == 2L, logical(1))),
                info = m)
  }
  ## ACDM：单调、全掌握恰好等于 s1
  for (i in which(item_m == "ACDM")) {
    Kj  <- sum(Qc[i, -(1:2)])
    cnt <- rowSums(cdcat_patterns(Kj))
    v   <- cp[[i]]
    expect_false(is.unsorted(v[order(cnt)]))
    expect_equal(v[which.max(cnt)], 1 - (1 - v[1]) *
                   ((1 - v[which.max(cnt)]) / (1 - v[1])))
  }
  ## 默认仍是 GDINA，且与显式写 GDINA 相同
  expect_identical(ppoly_make_parms(Qc, quality = "HD", seed = 703),
                   ppoly_make_parms(Qc, model = "GDINA", quality = "HD", seed = 703))

  ## 校验
  expect_error(ppoly_make_parms(Qc, model = "RRUM"), "Unknown `model`")
  expect_error(ppoly_make_parms(Qc, model = rep("DINA", 3)), "length 1 or the number of items")
  expect_error(ppoly_make_parms(Qc, quality = rep("HD", 3)), "length 1 or the number of items")
})

test_that("ppoly_make_parms() 支持逐题质量与显式 guess/slip", {
  Qc <- ppoly_gen_Qc(J = 20, K = 5, seed = 711, n_categories = 3L)
  qj <- rep(c("HD", "LD"), each = 10)
  cp <- ppoly_make_parms(Qc, quality = qj, seed = 712)
  g  <- vapply(cp, function(v) v[1], numeric(1))
  expect_gt(mean(g[qj[Qc[, 1]] == "LD"]), mean(g[qj[Qc[, 1]] == "HD"]))

  pe <- ppoly_make_parms(Qc, guess = c(0.02, 0.04), slip = c(0.02, 0.04), seed = 713)
  ge <- vapply(pe, function(v) v[1], numeric(1))
  expect_true(all(ge >= 0.02 & ge <= 0.04))
  expect_lte(max(ge), 0.04)

  expect_error(ppoly_make_parms(Qc, guess = c(0.02, 0.04)), "must be given together")
  expect_error(ppoly_make_parms(Qc, guess = c(0.4, 0.1), slip = c(0.1, 0.2)),
               "0 <= lo < hi")
})

test_that("按模型造的参数生成的数据与标签一致", {
  Qc <- ppoly_gen_Qc(J = 3, K = 5, seed = 721, n_categories = 4L)
  cp <- ppoly_make_parms(Qc, model = rep("DINA", 3), quality = "HD", seed = 722)
  d  <- ppoly_gen_data(Qc, N = 4000, model = rep("DINA", 3),
                       catprob.parm = cp, seed = 723)
  r     <- which(Qc[, 1] == 1)[1]
  attrs <- which(Qc[r, -(1:2)] == 1)
  cnt   <- rowSums(d$attribute[, attrs, drop = FALSE])
  y     <- as.integer(d$dat[, 1] >= 1)
  m     <- tapply(y, cnt, mean)
  ## DINA：未全掌握的各档应当几乎相同，全掌握那一档明显更高
  expect_lt(diff(range(m[names(m) != max(cnt)])), 0.06)
  expect_gt(m[as.character(max(cnt))], 0.8)
})
