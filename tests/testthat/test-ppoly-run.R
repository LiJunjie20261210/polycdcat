## 主循环 / main loop

test_that("跑完一个定长条件", {
  bank <- ppoly_toy_bank()
  d <- ppoly_toy_data(bank, N = 30, seed = 1)
  out <- ppoly_run(bank, d$dat, selection = "PWKL",
                   termination = ppoly_stop_fixed(2L),
                   truth = d$attribute, seed = 3)
  expect_s3_class(out, "ppoly_result")
  expect_equal(dim(out$est), c(30L, 2L))
  expect_true(all(out$test_length == 2L))
  expect_true(all(out$est %in% c(0L, 1L)))
  expect_true(all(abs(rowSums(out$post) - 1) < 1e-8))
})

test_that("五种方法都能跑", {
  bank <- ppoly_toy_bank()
  d <- ppoly_toy_data(bank, N = 20, seed = 2)
  for (m in ppoly_methods()$method) {
    out <- ppoly_run(bank, d$dat, selection = m,
                     termination = ppoly_stop_fixed(2L), seed = 4)
    expect_s3_class(out, "ppoly_result")
    expect_true(all(out$test_length == 2L))
  }
})

test_that("三种估计器都能跑", {
  bank <- ppoly_toy_bank()
  d <- ppoly_toy_data(bank, N = 20, seed = 2)
  for (e in c("MLE", "MAP", "EAP")) {
    out <- ppoly_run(bank, d$dat, selection = "KL",
                     termination = ppoly_stop_fixed(2L), estimator = e, seed = 4)
    expect_s3_class(out, "ppoly_result")
  }
})

test_that("同一种子结果可复现", {
  bank <- ppoly_toy_bank()
  d <- ppoly_toy_data(bank, N = 20, seed = 5)
  a <- ppoly_run(bank, d$dat, termination = ppoly_stop_fixed(2L), seed = 9)
  b <- ppoly_run(bank, d$dat, termination = ppoly_stop_fixed(2L), seed = 9)
  expect_identical(a$administered, b$administered)
  expect_identical(a$est, b$est)
})

test_that("首题固定：所有被试第一题相同", {
  bank <- ppoly_toy_bank()
  d <- ppoly_toy_data(bank, N = 20, seed = 6)
  out <- ppoly_run(bank, d$dat, termination = ppoly_stop_fixed(2L),
                   first_item = rep(2L, 20), seed = 1)
  expect_true(all(vapply(out$administered, function(x) x[1], integer(1)) == 2L))
})

test_that("首题不同：不给 first_item 时每人是随机的（种子不同结果不同）", {
  bank <- ppoly_toy_bank()
  d <- ppoly_toy_data(bank, N = 20, seed = 7)
  a <- ppoly_run(bank, d$dat, termination = ppoly_stop_fixed(2L), seed = 1)
  b <- ppoly_run(bank, d$dat, termination = ppoly_stop_fixed(2L), seed = 2)
  firsts_a <- vapply(a$administered, function(x) x[1], integer(1))
  firsts_b <- vapply(b$administered, function(x) x[1], integer(1))
  expect_false(identical(firsts_a, firsts_b))
})

test_that("同一被试不重复施测同一题", {
  bank <- ppoly_toy_bank()
  d <- ppoly_toy_data(bank, N = 20, seed = 8)
  out <- ppoly_run(bank, d$dat, selection = "GDI",
                   termination = ppoly_stop_mdrm(0.5, max_length = 2L),
                   seed = 3)
  expect_true(all(vapply(out$administered, anyDuplicated, integer(1)) == 0L))
})

test_that("作答与题库不匹配、终止对象不对都要报错", {
  bank <- ppoly_toy_bank()
  d <- ppoly_toy_data(bank, N = 10, seed = 9)
  expect_error(ppoly_run(bank, d$dat[, 1, drop = FALSE]),
               "columns but there are")
  bad <- d$dat; bad[1, 1] <- 9L
  expect_error(ppoly_run(bank, bad), "above the maximum score")
  expect_error(ppoly_run(bank, d$dat, termination = list()), "ppoly_stop")
  expect_error(ppoly_run(bank, d$dat, selection = "SHE"), "Unknown item selection")
  expect_error(ppoly_run(bank, d$dat, termination = ppoly_stop_fixed(9L)),
               "exceeds the number of items in the bank")
})

test_that("print / summary / as.data.frame", {
  bank <- ppoly_toy_bank()
  d <- ppoly_toy_data(bank, N = 15, seed = 10)
  out <- ppoly_run(bank, d$dat, termination = ppoly_stop_fixed(2L),
                   truth = d$attribute, seed = 1)
  expect_output(print(out), "<ppoly_result>")
  s <- summary(out)
  expect_s3_class(s, "summary.ppoly_result")
  expect_output(print(s), "PMR")
  df <- as.data.frame(out)
  expect_equal(nrow(df), 15L)
  expect_true(all(c("pattern", "true_pattern", "correct", "est_A1") %in% names(df)))
})

test_that("curve = FALSE 时不记录逐题命中", {
  bank <- ppoly_toy_bank()
  d <- ppoly_toy_data(bank, N = 10, seed = 11)
  out <- ppoly_run(bank, d$dat, termination = ppoly_stop_fixed(2L),
                   truth = d$attribute, seed = 1, curve = FALSE)
  expect_null(out$hit_pattern)
})

test_that("quota：定长里的题型配额", {
  Qc <- ppoly_gen_Qc(J = 30, K = 5, seed = 201,
                     n_categories = c("2" = 10, "3" = 12, "4" = 8))
  cp <- ppoly_make_parms(Qc, quality = "HD", seed = 202)
  b  <- ppoly_bank_from_parms(Qc, model = "GDINA", catprob.parm = cp)
  d  <- ppoly_gen_data(Qc, N = 40, model = "GDINA", catprob.parm = cp, seed = 203)
  q  <- c("2" = 2, "3" = 3, "4" = 3)

  out <- ppoly_run(b, d$dat, "PWKL", ppoly_stop_fixed(sum(q)), quota = q,
                   truth = d$attribute, seed = 204)
  expect_true(all(out$test_length == sum(q)))
  expect_identical(dim(out$quota_used), c(40L, 3L))
  ## 每人的构成恰好等于配额
  expect_true(all(apply(out$quota_used, 1L, function(r) all(r == as.integer(q)))))
  expect_identical(unname(out$quota), as.integer(q))

  ## 可复现
  out2 <- ppoly_run(b, d$dat, "PWKL", ppoly_stop_fixed(sum(q)), quota = q,
                    truth = d$attribute, seed = 204)
  expect_identical(out$administered, out2$administered)

  ## 不给配额时是 NULL
  out3 <- ppoly_run(b, d$dat, "PWKL", ppoly_stop_fixed(6L), seed = 205)
  expect_null(out3$quota)
  expect_null(out3$quota_used)
})

test_that("quota 的报错路径", {
  Qc <- ppoly_gen_Qc(J = 20, K = 4, seed = 211,
                     n_categories = c("2" = 10, "3" = 10))
  cp <- ppoly_make_parms(Qc, quality = "HD", seed = 212)
  b  <- ppoly_bank_from_parms(Qc, model = "GDINA", catprob.parm = cp)
  d  <- ppoly_gen_data(Qc, N = 20, model = "GDINA", catprob.parm = cp, seed = 213)

  ## 和 != 定长
  expect_error(ppoly_run(b, d$dat, "PWKL", ppoly_stop_fixed(9L),
                         quota = c("2" = 2, "3" = 3)),
               "must equal the fixed length")
  ## 只能配定长
  expect_error(ppoly_run(b, d$dat, "PWKL", ppoly_stop_mdrm(0.9, 12L),
                         quota = c("2" = 2, "3" = 3)),
               "only for fixed-length")
  ## 类别不存在
  expect_error(ppoly_run(b, d$dat, "PWKL", ppoly_stop_fixed(4L),
                         quota = c("5" = 4)),
               "has no items with")
  ## 超过题库题数
  expect_error(ppoly_run(b, d$dat, "PWKL", ppoly_stop_fixed(12L),
                         quota = c("2" = 12)),
               "exceeds the number of such items")
  ## 必须命名
  expect_error(ppoly_run(b, d$dat, "PWKL", ppoly_stop_fixed(4L), quota = c(4)),
               "named integer vector")
  ## 不能为负
  expect_error(ppoly_run(b, d$dat, "PWKL", ppoly_stop_fixed(4L),
                         quota = c("2" = 5, "3" = -1)),
               "non-negative")
})

test_that("ppoly_index 的 allowed 只放行指定题目", {
  Qc <- ppoly_gen_Qc(J = 6, K = 3, seed = 221)
  cp <- ppoly_make_parms(Qc, quality = "HD", seed = 222)
  b  <- ppoly_bank_from_parms(Qc, model = "GDINA", catprob.parm = cp)

  s_all <- ppoly_index(b, "PWKL", 1L, 1L)
  s_sub <- ppoly_index(b, "PWKL", 1L, 1L, allowed = 2:4)
  expect_true(all(is.infinite(s_sub[-c(2:4)])))
  expect_equal(s_sub[2:4], s_all[2:4])

  ## allowed 为空：全部 -Inf（不能是"什么也不改"）
  s_none <- ppoly_index(b, "PWKL", 1L, 1L, allowed = integer(0))
  expect_true(all(is.infinite(s_none)))
})
test_that("quota：2/3/4 类题各占三分之一", {
  ## 题库：2 类、3 类、4 类各 15 题
  Qc <- ppoly_gen_Qc(J = 45, K = 5, seed = 231,
                     n_categories = c("2" = 15, "3" = 15, "4" = 15))
  cp <- ppoly_make_parms(Qc, quality = "HD", seed = 232)
  b  <- ppoly_bank_from_parms(Qc, model = "GDINA", catprob.parm = cp)
  d  <- ppoly_gen_data(Qc, N = 30, model = "GDINA", catprob.parm = cp, seed = 233)

  ## ① 总 20 题：20 不能被 3 整除，最接近的是 7/7/6
  q20 <- c("2" = 7, "3" = 7, "4" = 6)
  o20 <- ppoly_run(b, d$dat, "PWKL", ppoly_stop_fixed(20L), quota = q20,
                   truth = d$attribute, seed = 234)
  expect_true(all(o20$test_length == 20L))
  expect_true(all(apply(o20$quota_used, 1L, function(r) all(r == as.integer(q20)))))
  ## 实际比例 7/20, 7/20, 6/20 —— 这是 20 题能达到的最接近三等分
  expect_equal(colSums(o20$quota_used) / sum(o20$quota_used),
               c("2" = 7/20, "3" = 7/20, "4" = 6/20), tolerance = 1e-12)

  ## ② 总 18 题：可以精确三等分
  q18 <- c("2" = 6, "3" = 6, "4" = 6)
  o18 <- ppoly_run(b, d$dat, "PWKL", ppoly_stop_fixed(18L), quota = q18,
                   truth = d$attribute, seed = 235)
  expect_true(all(o18$test_length == 18L))
  expect_equal(unname(colSums(o18$quota_used) / sum(o18$quota_used)),
               unname(rep(1/3, 3)), tolerance = 1e-12)

  ## ③ 不给配额时构成会明显偏斜（KL 类方法偏爱 4 类别题）
  o_free <- ppoly_run(b, d$dat, "PWKL", ppoly_stop_fixed(20L),
                      truth = d$attribute, seed = 236)
  cls <- b$max_score[unlist(o_free$administered)] + 1L
  share <- table(factor(cls, levels = c(2L, 3L, 4L))) / length(cls)
  expect_gt(max(abs(as.numeric(share) - 1/3)), 0.05)
})

test_that("有配额时随机首题只从配额覆盖的类别里抽", {
  Qc <- ppoly_gen_Qc(J = 30, K = 5, seed = 241,
                     n_categories = c("2" = 10, "3" = 10, "4" = 10))
  cp <- ppoly_make_parms(Qc, quality = "HD", seed = 242)
  b  <- ppoly_bank_from_parms(Qc, model = "GDINA", catprob.parm = cp)
  d  <- ppoly_gen_data(Qc, N = 40, model = "GDINA", catprob.parm = cp, seed = 243)
  cat_of <- b$max_score + 1L

  ## 只给 3 类配额：以前会因为首题是 2 类题而崩溃
  out <- ppoly_run(b, d$dat, "PWKL", ppoly_stop_fixed(4L),
                   quota = c("3" = 4), seed = 244)
  first_cls <- vapply(out$administered, function(a) cat_of[a[1]], integer(1))
  expect_true(all(first_cls == 3L))
  expect_true(all(apply(out$quota_used, 1L, function(r) all(r == 4L))))

  ## 覆盖两类：首题只来自这两类
  out2 <- ppoly_run(b, d$dat, "PWKL", ppoly_stop_fixed(6L),
                    quota = c("2" = 3, "3" = 3), seed = 245)
  f2 <- vapply(out2$administered, function(a) cat_of[a[1]], integer(1))
  expect_true(all(f2 %in% c(2L, 3L)))

  ## 无配额时首题仍从整个题库抽
  out3 <- ppoly_run(b, d$dat, "PWKL", ppoly_stop_fixed(10L), seed = 246)
  f3 <- vapply(out3$administered, function(a) cat_of[a[1]], integer(1))
  expect_gte(length(unique(f3)), 2L)

  ## 显式 first_item 不在配额里 -> 仍然明确报错
  expect_error(ppoly_run(b, d$dat, "PWKL", ppoly_stop_fixed(4L),
                         quota = c("3" = 4), first_item = rep(1L, 40)),
               "quota|配额")
})
test_that("first_item 必须在 1..J 内", {
  Qc <- ppoly_gen_Qc(J = 10, K = 3, seed = 261)
  cp <- ppoly_make_parms(Qc, quality = "HD", seed = 262)
  b  <- ppoly_bank_from_parms(Qc, model = "GDINA", catprob.parm = cp)
  d  <- ppoly_gen_data(Qc, N = 20, model = "GDINA", catprob.parm = cp, seed = 263)

  expect_error(ppoly_run(b, d$dat, "PWKL", ppoly_stop_fixed(4L),
                         first_item = rep(b$J + 5L, 20)), "must be within 1..")
  expect_error(ppoly_run(b, d$dat, "PWKL", ppoly_stop_fixed(4L),
                         first_item = rep(0L, 20)), "must be within 1..")
  expect_error(ppoly_run(b, d$dat, "PWKL", ppoly_stop_fixed(4L),
                         first_item = rep(NA_integer_, 20)), "must be within 1..")
  ## 合法值可用
  o <- ppoly_run(b, d$dat, "PWKL", ppoly_stop_fixed(4L),
                 first_item = rep(3L, 20), seed = 264)
  expect_true(all(vapply(o$administered, function(a) a[1], integer(1)) == 3L))
})

test_that("as.data.frame 带 selection 与 estimator", {
  Qc <- ppoly_gen_Qc(J = 8, K = 3, seed = 265)
  cp <- ppoly_make_parms(Qc, quality = "HD", seed = 266)
  b  <- ppoly_bank_from_parms(Qc, model = "GDINA", catprob.parm = cp)
  d  <- ppoly_gen_data(Qc, N = 20, model = "GDINA", catprob.parm = cp, seed = 267)
  o  <- ppoly_run(b, d$dat, "GDI", ppoly_stop_fixed(4L),
                  estimator = "EAP", truth = d$attribute, seed = 268)
  df <- as.data.frame(o)
  expect_true(all(c("selection", "estimator") %in% names(df)))
  expect_identical(df$selection[1], "GDI")
  expect_identical(df$estimator[1], "EAP")
})

test_that("结果对象里不带 bank$fit（但原题库不受影响）", {
  Qc <- ppoly_gen_Qc(J = 6, K = 3, seed = 269)
  cp <- ppoly_make_parms(Qc, quality = "HD", seed = 270)
  dc <- ppoly_gen_data(Qc, N = 300, model = "GDINA", catprob.parm = cp, seed = 271)
  bf <- ppoly_fit(dc$dat, Qc, model = "GDINA")
  expect_false(is.null(bf$fit))

  d <- ppoly_gen_data(Qc, N = 20, model = "GDINA", catprob.parm = cp, seed = 272)
  o <- ppoly_run(bf, d$dat, "PWKL", ppoly_stop_fixed(4L), seed = 273)
  expect_null(o$bank$fit)
  expect_false(is.null(bf$fit))          # 原对象仍有
  expect_true(is.finite(ppoly_indices(o)[["exposure_max"]]))
})
