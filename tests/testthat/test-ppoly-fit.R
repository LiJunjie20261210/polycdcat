## 拟合与概率张量 / fitting and the category-probability tensor

test_that("ppoly_fit() 返回 ppoly_bank，张量维度正确", {
  skip_if_not_installed("GDINA")
  Qc <- ppoly_gen_Qc(J = 4, K = 3, seed = 31,
                     n_categories = c("2" = 1, "3" = 2, "4" = 1))
  invisible(utils::capture.output(d <- ppoly_gen_data(Qc, N = 400, catprob.parm = ppoly_make_parms(Qc, seed = 32), seed = 32)))
  invisible(utils::capture.output(bank <- ppoly_fit(d$dat, Qc, model = "DINA")))

  expect_s3_class(bank, "ppoly_bank")
  expect_equal(bank$J, 4L)
  expect_equal(bank$K, 3L)
  expect_length(bank$probs, 4L)
  for (j in seq_len(4L)) {
    expect_equal(dim(bank$probs[[j]]), c(bank$max_score[j] + 1L, 2L^3L))
  }
  ## 每个模式的类别概率和为 1
  for (j in seq_len(4L)) {
    expect_equal(colSums(bank$probs[[j]]), rep(1, 2L^3L), tolerance = 1e-8)
  }
})

test_that("概率都是 [0, 1] 内的有限值", {
  skip_if_not_installed("GDINA")
  Qc <- ppoly_gen_Qc(J = 3, K = 2, seed = 41)
  invisible(utils::capture.output(d <- ppoly_gen_data(Qc, N = 300, catprob.parm = ppoly_make_parms(Qc, seed = 42), seed = 42)))
  invisible(utils::capture.output(bank <- ppoly_fit(d$dat, Qc)))
  for (j in seq_len(bank$J)) {
    p <- bank$probs[[j]]
    expect_true(all(is.finite(p)))
    expect_true(all(p >= -1e-12 & p <= 1 + 1e-12))
  }
})

test_that("拟合结果带上模型名与用时", {
  skip_if_not_installed("GDINA")
  Qc <- ppoly_gen_Qc(J = 3, K = 2, seed = 51)
  invisible(utils::capture.output(d <- ppoly_gen_data(Qc, N = 300, catprob.parm = ppoly_make_parms(Qc, seed = 52), seed = 52)))
  invisible(utils::capture.output(bank <- ppoly_fit(d$dat, Qc, model = "DINA")))
  expect_match(bank$source, "DINA")
  expect_true(is.numeric(bank$time) && bank$time >= 0)
})

test_that("作答与 Qc 不匹配时报错", {
  Qc <- ppoly_gen_Qc(J = 2, K = 2, seed = 61)
  m  <- bank_max <- as.vector(table(Qc[, 1]))
  bad <- matrix(0L, 10, 3)                    # 列数不对
  expect_error(ppoly_fit(bad, Qc), "columns but there are")
  bad2 <- matrix(0L, 10, 2); bad2[1, 1] <- 99  # 超过最高分
  expect_error(ppoly_fit(bad2, Qc), "above the maximum score")
  bad3 <- matrix(NA_integer_, 10, 2)
  expect_error(ppoly_fit(bad3, Qc), "NA")
  bad4 <- matrix(-1L, 10, 2)
  expect_error(ppoly_fit(bad4, Qc), "non-negative")
})

test_that("支持 GDINA 包的多种模型", {
  skip_if_not_installed("GDINA")
  Qc <- ppoly_gen_Qc(J = 3, K = 2, seed = 71)
  invisible(utils::capture.output(d <- ppoly_gen_data(Qc, N = 300, catprob.parm = ppoly_make_parms(Qc, seed = 72), seed = 72)))
  for (mdl in c("GDINA", "DINA", "DINO")) {
    invisible(utils::capture.output(
      bank <- ppoly_fit(d$dat, Qc, model = mdl)))
    expect_s3_class(bank, "ppoly_bank")
    expect_equal(bank$J, 3L)
  }
})
