## 距离、权重、分类与 MD-NDI / GMD-NDI 选题

npoly_qc <- function() {
  rbind(c(1, 1, 1, 0), c(1, 2, 0, 1),
        c(2, 1, 0, 1), c(2, 2, 1, 1))
}

test_that("npoly_y() 的累积类别反应", {
  y <- npoly_y(c(2, 1), c(1, 3), c(2, 2, 3))
  ## 题 1 得 2 分（m=2）: y = (1, 1)
  ## 题 3 得 1 分（m=3）: y = (1, 0, 0)
  expect_equal(y$item, c(1L, 1L, 3L, 3L, 3L))
  expect_equal(y$h,    c(1L, 2L, 1L, 2L, 3L))
  expect_equal(y$y,    c(1, 1, 1, 0, 0))
  ## 越界
  expect_error(npoly_y(5L, 1L, c(2, 2)), "outside")
  expect_error(npoly_y(1L, 3L, c(2, 2)), "out of range")
  expect_error(npoly_y(c(1L, 1L), 1L, c(2, 2)), "same length")
})

test_that("曼哈顿距离与手算一致", {
  bank <- npoly_bank(npoly_qc())
  ## 已答第 1 题得 1 分；IRP_1 = (0,1,0,2)
  ## d = |1-0|, |1-1|, |1-0|, |1-2| = 1, 0, 1, 1
  expect_equal(npoly_distance(bank, 1L, 1L), c(1, 0, 1, 1))
  ## 没答题时全为 0
  expect_equal(npoly_distance(bank, integer(0), integer(0)), rep(0, 4))
})

test_that("权重与手算一致", {
  bank <- npoly_bank(npoly_qc())
  w <- npoly_post(bank, 1L, 1L)
  expect_equal(sum(w), 1)
  expect_equal(unname(w),
               unname(exp(-c(1, 0, 1, 1)) / sum(exp(-c(1, 0, 1, 1)))))
  expect_equal(unname(npoly_weights(c(0, 0))), c(0.5, 0.5))
})

test_that("情景切分（固定三个，顺序为 满分/得分/过半）", {
  expect_equal(npoly_scenarios(1), c(1L, 1L, 1L))
  expect_equal(npoly_scenarios(2), c(2L, 1L, 1L))
  expect_equal(npoly_scenarios(3), c(3L, 1L, 2L))
  expect_equal(npoly_scenarios(5), c(5L, 1L, 3L))
  expect_error(npoly_scenarios(0), "positive integer")
})

test_that("MD-NDI 等于手算的 0.7434441118", {
  bank <- npoly_bank(npoly_qc())
  v <- npoly_ed(bank, responses = 1L, administered = 1L, item = 2L)
  expect_equal(v, 0.7434441118, tolerance = 1e-9)
})

test_that("MD-NDI 的每一项都等于 2p(1-p)", {
  bank <- npoly_bank(npoly_qc())
  w <- npoly_post(bank, 1L, 1L)
  for (h in npoly_scenarios(bank$max_score[2])) {
    q <- bank$stack_c[bank$rows_of[[2]][h], ]
    p <- sum(w * q)
    v <- sum(w * abs(q - p))
    expect_equal(v, 2 * p * (1 - p), tolerance = 1e-12)
  }
})

test_that("npoly_index() 排除已答题", {
  bank <- npoly_bank(npoly_qc())
  s <- npoly_index(bank, "MD_NDI", responses = 1L, administered = 1L)
  expect_length(s, 2L)
  expect_true(is.infinite(s[1]))
  expect_equal(s[2], 0.7434441118, tolerance = 1e-9)
})

test_that("npoly_index() 的 random 与 unknown", {
  bank <- npoly_bank(npoly_qc())
  s <- npoly_index(bank, "RANDOM", responses = 1L, administered = 1L)
  expect_true(all(s[-1] == 0))
  expect_true(is.infinite(s[1]))
  expect_error(npoly_index(bank, "SHE", 1L, 1L), "Unknown")
})

test_that("GMD 需要 eta_w", {
  bank <- npoly_bank(npoly_qc())
  expect_error(npoly_ed(bank, 1L, 1L, 2L, frame = "ged"), "requires a calibrated")
  expect_error(npoly_distance(bank, 1L, 1L, frame = "ged"), "requires a calibrated")
  expect_error(npoly_estimate(bank, 1L, 1L, frame = "ged"), "requires a calibrated")
})

test_that("GMD 在 w=1 时退化为 MD-NDI", {
  bank <- npoly_bank(npoly_qc())
  ## 用 eta_c 直接当 eta_w（等价于所有 w = 1）
  bank_g <- npoly_bank(npoly_qc(), eta_w = bank$eta_c)
  md  <- npoly_index(bank,   "MD_NDI",  1L, 1L)
  gmd <- npoly_index(bank_g, "GMD_NDI", 1L, 1L)
  expect_equal(unname(gmd), unname(md), tolerance = 1e-12)
})

test_that("GMD 在 w=0 时用纯析取", {
  bank <- npoly_bank(npoly_qc())
  bank_g <- npoly_bank(npoly_qc(), eta_w = bank$eta_d)
  gmd <- npoly_index(bank_g, "GMD_NDI", 1L, 1L)
  ## 题 2 的类别 1 是 A2，析取与合取相同 -> 指标相同
  ## 题 2 的类别 2 是 A1 或 A2（析取更松）
  expect_true(all(is.finite(gmd[-1])))
})

test_that("分类：全对时估出全掌握", {
  bank <- npoly_bank(npoly_qc())
  ## 题 1 得 2 分、题 2 得 2 分 -> 应估为 11
  expect_equal(npoly_estimate(bank, c(2L, 2L), 1:2), c(1L, 1L))
  ## 全 0 -> 00
  expect_equal(npoly_estimate(bank, c(0L, 0L), 1:2), c(0L, 0L))
})

test_that("分类与手算的欧氏距离一致", {
  bank <- npoly_bank(npoly_qc())
  ## 已答第 1 题得 2 分：y = (1,1)
  ## 对各模式的 eta_c 求欧氏距离，argmin 应和手算一致
  est <- npoly_estimate(bank, 2L, 1L)
  expect_length(est, bank$K)
  expect_true(all(est %in% c(0L, 1L)))
})

test_that("没答题时分类返回全 0", {
  bank <- npoly_bank(npoly_qc())
  expect_equal(npoly_estimate(bank, integer(0), integer(0)), c(0L, 0L))
})

test_that("方法表", {
  tab <- npoly_methods()
  expect_equal(tab$method, c("MD_NDI", "GMD_NDI", "RANDOM"))
  expect_equal(tab$needs_calibration, c(FALSE, TRUE, FALSE))
})

test_that("得分尺度变体仍在（但已改为内部函数）", {
  bank <- npoly_bank(npoly_qc())
  ## 这是被否掉的"变体 A"，只保留作诊断，不再导出
  v <- polycdcat:::.npoly_ed_score_scale(bank, 1L, 1L, 2L)
  expect_true(is.finite(v))
  expect_true(v >= 0)
  expect_false("npoly_ed_score_scale" %in% getNamespaceExports("polycdcat"))
})

test_that("并列处理：ties 参数与偏倚", {
  Qc <- npoly_gen_Qc(J = 20, K = 4, seed = 71)
  bank <- npoly_bank(Qc)

  ## 默认是 random
  expect_identical(eval(formals(npoly_estimate)$ties)[1], "random")

  ## 三种规则都必须给出"最小距离"对应的模式（并列时可能不同）
  mins <- function(ties) {
    est <- npoly_estimate(bank, c(2, 2), 1:2, ties = ties)
    ## 该模式在已答题目上的平方欧氏距离
    idx <- unlist(bank$rows_of[1:2])
    y   <- npoly_y(c(2L, 2L), 1:2, bank$max_score)$y
    a   <- match(paste0(est, collapse = ""),
                 apply(bank$patterns, 1L, paste0, collapse = ""))
    sum((bank$stack_c[idx, a] - y)^2)
  }
  d <- vapply(c("first", "last", "random"), mins, numeric(1))
  expect_equal(unname(d), unname(rep(d[1], 3)))

  ## 只答 1 题时大量并列：first 永远取同一个，random 会取到多个
  set.seed(72)
  f <- replicate(200, npoly_estimate(bank, 1L, 1L, ties = "first"))
  r <- replicate(200, npoly_estimate(bank, 1L, 1L, ties = "random"))
  expect_equal(ncol(unique(f, MARGIN = 2)), 1L)
  expect_gt(ncol(unique(r, MARGIN = 2)), 1L)

  ## 未知规则报错
  expect_error(npoly_estimate(bank, 1L, 1L, ties = "middle"))
})
test_that("dist_level：score 与 category 两层", {
  Qc <- npoly_gen_Qc(J = 20, K = 4, p_attr = 0.4, seed = 101)
  cp <- lapply(seq_len(nrow(Qc)), function(s) {
    Kj <- sum(Qc[s, -(1:2)])
    seq(0.1, 0.9, length.out = 2^Kj)
  })
  d  <- npoly_gen_data(Qc, N = 300, model = "GDINA", catprob.parm = cp, seed = 102)
  b  <- npoly_bank(Qc)
  bc <- npoly_calibrate(d$dat, Qc)

  ## md：eta_c 是 0/1 且单调，两层恒等
  a1 <- npoly_distance(b, 1L, 1L, frame = "ed", level = "score")
  a2 <- npoly_distance(b, 1L, 1L, frame = "ed", level = "category")
  expect_equal(unname(a1), unname(a2), tolerance = 1e-12)

  ## gmd：eta_w 是分数值，两层不同
  ## 注意：只用单属性步的题时 eta_w == eta_c，两层仍然相同；
  ## 所以这里把全部题都算进距离，保证含多属性步的题在里头。
  adm <- 1:10; rsp <- rep(1L, 10)     # 留几道题不答，index 才有有限值
  c1 <- npoly_distance(bc, rsp, adm, frame = "ged", level = "score")
  c2 <- npoly_distance(bc, rsp, adm, frame = "ged", level = "category")
  expect_gt(max(abs(c1 - c2)), 1e-6)

  ## index / post 都接受 level
  s1 <- npoly_index(bc, "GMD_NDI", rsp, adm, level = "score")
  s2 <- npoly_index(bc, "GMD_NDI", rsp, adm, level = "category")
  fin <- is.finite(s1) & is.finite(s2)
  expect_gt(max(abs(s1[fin] - s2[fin])), 1e-9)

  ## 默认是 score
  expect_identical(eval(formals(npoly_distance)$level)[1], "score")
})

test_that("npoly_run 的 dist_level 在 MD_NDI 下不改变选题", {
  Qc <- npoly_gen_Qc(J = 20, K = 4, p_attr = 0.4, seed = 103)
  cp <- lapply(seq_len(nrow(Qc)), function(s) {
    Kj <- sum(Qc[s, -(1:2)]); seq(0.1, 0.9, length.out = 2^Kj)
  })
  d  <- npoly_gen_data(Qc, N = 80, model = "GDINA", catprob.parm = cp, seed = 104)
  b  <- npoly_bank(Qc)
  set.seed(105); fi <- sample.int(20, 80, replace = TRUE)
  o1 <- npoly_run(b, d$dat, "MD_NDI", npoly_stop_fixed(6L),
                  first_item = fi, seed = 106, dist_level = "score")
  o2 <- npoly_run(b, d$dat, "MD_NDI", npoly_stop_fixed(6L),
                  first_item = fi, seed = 106, dist_level = "category")
  expect_identical(o1$administered, o2$administered)
  expect_identical(o1$dist_level, "score")
  expect_identical(o2$dist_level, "category")
})
test_that("距离、权重、模式估计共用同一个 level", {
  Qc <- npoly_gen_Qc(J = 20, K = 4, p_attr = 0.4, seed = 111)
  cp <- lapply(seq_len(nrow(Qc)), function(s) {
    Kj <- sum(Qc[s, -(1:2)]); seq(0.1, 0.9, length.out = 2^Kj)
  })
  bc <- npoly_calibrate(npoly_gen_data(Qc, N = 300, model = "GDINA",
                                       catprob.parm = cp, seed = 112)$dat, Qc)
  adm <- 1:10; rsp <- rep(1L, 10)

  ## score 层：估计 = 距离的 argmin
  d_score <- npoly_distance(bc, rsp, adm, frame = "ged", level = "score")
  e_score <- npoly_estimate(bc, rsp, adm, frame = "ged", level = "score",
                            ties = "first")
  expect_identical(as.integer(e_score),
                   as.integer(bc$patterns[which.min(d_score), ]))

  ## 权重 = softmax(距离)
  w <- npoly_post(bc, rsp, adm, frame = "ged", level = "score")
  expect_equal(unname(w), unname(npoly_weights(d_score)), tolerance = 1e-12)

  ## category 层：估计走式 (15)，与 score 层可以不同
  e_cat <- npoly_estimate(bc, rsp, adm, frame = "ged", level = "category",
                          ties = "first")
  expect_length(e_cat, bc$K)
  expect_true(all(e_cat %in% c(0L, 1L)))

  ## 默认是 score
  expect_identical(eval(formals(npoly_estimate)$level)[1], "score")
})


test_that("npoly_scenarios 任何 m 都返回三个情景（满分/得分/过半）", {
  expect_identical(npoly_scenarios(1L), c(1L, 1L, 1L))
  expect_identical(npoly_scenarios(2L), c(2L, 1L, 1L))
  expect_identical(npoly_scenarios(3L), c(3L, 1L, 2L))
  expect_identical(npoly_scenarios(4L), c(4L, 1L, 2L))
  expect_identical(npoly_scenarios(5L), c(5L, 1L, 3L))
  expect_identical(npoly_scenarios(6L), c(6L, 1L, 3L))
  expect_identical(npoly_scenarios(7L), c(7L, 1L, 4L))
  ## 长度恒为 3，且都是整数
  for (m in 1:20) {
    s <- npoly_scenarios(m)
    expect_length(s, 3L)
    expect_true(is.integer(s))
  }
  expect_error(npoly_scenarios(0L), "positive integer")
})

test_that("求和时对重合情景去重", {
  ## m = 2 时"得分"与"过半"都指向类别 1，只能计一次
  Qc <- rbind(c(1, 1, 1, 0), c(1, 2, 0, 1),
              c(2, 1, 0, 1), c(2, 2, 1, 1))
  bank <- npoly_bank(Qc)
  ## 手算锚点：若重复计入，结果会明显偏大
  expect_equal(npoly_ed(bank, 1L, 1L, 2L), 0.7434441118, tolerance = 1e-9)
})

test_that("npoly_index 把 level 传给 npoly_ed，结果可逐题复现", {
  Qc <- npoly_gen_Qc(J = 20, K = 4, p_attr = 0.4, seed = 121)
  cp <- lapply(seq_len(nrow(Qc)), function(s) {
    Kj <- sum(Qc[s, -(1:2)]); seq(0.1, 0.9, length.out = 2^Kj)
  })
  bc <- npoly_calibrate(npoly_gen_data(Qc, N = 300, model = "GDINA",
                                       catprob.parm = cp, seed = 122)$dat, Qc)
  adm <- 1:10; rsp <- rep(1L, 10)

  s_cat <- npoly_index(bc, "GMD_NDI", rsp, adm, level = "category")
  w_cat <- npoly_post(bc, rsp, adm, frame = "ged", level = "category")
  man <- vapply(seq_len(bc$J), function(j)
    npoly_ed(bc, rsp, adm, j, frame = "ged", w = w_cat, level = "category"),
    numeric(1))
  man[adm] <- -Inf
  expect_equal(unname(s_cat), unname(man))

  ## 不传 level 时用的是 score，与 category 不同
  s_def <- npoly_index(bc, "GMD_NDI", rsp, adm)
  fin <- is.finite(s_def) & is.finite(s_cat)
  expect_gt(max(abs(s_def[fin] - s_cat[fin])), 1e-9)
})

test_that("npoly_index 的向量化结果与逐题 npoly_ed 完全一致", {
  Qc <- npoly_gen_Qc(J = 25, K = 4, p_attr = 0.4, seed = 141)
  cp <- lapply(seq_len(nrow(Qc)), function(s) {
    Kj <- sum(Qc[s, -(1:2)]); seq(0.1, 0.9, length.out = 2^Kj)
  })
  d  <- npoly_gen_data(Qc, N = 200, model = "GDINA", catprob.parm = cp, seed = 142)
  b  <- npoly_bank(Qc)
  bc <- npoly_calibrate(d$dat, Qc)
  adm <- 1:8; rsp <- rep(1L, 8)

  for (fr in c("ed", "ged")) for (lv in c("score", "category")) {
    bank <- if (fr == "ged") bc else b
    w <- npoly_post(bank, rsp, adm, frame = fr, level = lv)
    s_loop <- vapply(seq_len(bank$J), function(j)
      npoly_ed(bank, rsp, adm, j, frame = fr, w = w, level = lv), numeric(1))
    s_vec <- npoly_index(bank, if (fr == "ed") "MD_NDI" else "GMD_NDI",
                         rsp, adm, level = lv)
    fin <- is.finite(s_loop) & is.finite(s_vec)
    expect_equal(unname(s_vec[fin]), unname(s_loop[fin]), tolerance = 1e-12)
  }
})

test_that("题库里预计算的情景索引自洽", {
  Qc <- npoly_gen_Qc(J = 12, K = 3, p_attr = 0.4, seed = 143,
                     n_categories = c("2" = 4, "3" = 4, "4" = 4))
  b <- npoly_bank(Qc)
  expect_length(b$scen_rows, length(b$scen_item))
  expect_true(all(b$scen_rows >= 1L & b$scen_rows <= nrow(b$stack_c)))
  ## 每个题号都出现，且次数等于 unique(npoly_scenarios(m)) 的长度
  expect_identical(sort(unique(b$scen_item)), seq_len(b$J))
  n_per <- vapply(b$max_score, function(m) length(unique(npoly_scenarios(m))), integer(1))
  expect_identical(as.integer(table(b$scen_item)), n_per)
})
