## 五种选题方法 / the five selection methods

## 一个便于手算的状态：题 1 答 2 分
##   P(X1=2|α) = (0.01, 0.09, 0.09, 0.81) —— 恰好归一
ppoly_state <- function() {
  bank <- ppoly_toy_bank()
  adm  <- 1L
  resp <- 2L
  post <- bank$probs[[1]][3, ]            # 就是上面那四个数
  list(bank = bank, adm = adm, resp = resp, post = post)
}

test_that("后验就是 P(X1=2|α)", {
  s <- ppoly_state()
  expect_equal(ppoly_post(s$bank, s$resp, s$adm), s$post)
})

test_that("KL 与逐模式手算一致", {
  s <- ppoly_state()
  a_hat <- c(1L, 1L)                      # EAP 边际 0.9 > 0.5
  P <- s$bank$probs[[2]]
  p_hat <- P[, 4]                         # α = 11
  manual <- 0
  for (c in seq_len(4L)) {
    for (y in seq_len(3L)) {
      r <- p_hat[y] / P[y, c]
      if (p_hat[y] > 0 && r > 0) manual <- manual + log(r) * p_hat[y]
    }
  }
  got <- ppoly_kl_family(s$bank, s$resp, s$adm, item = 2)
  expect_equal(unname(got[["KL"]]), manual, tolerance = 1e-12)
  ## KL 只依赖 α̂，与后验无关
  expect_equal(unname(got[["KL"]]),
               ppoly_kl_family(s$bank, s$resp, s$adm, item = 2,
                               est = a_hat)[["KL"]])
})

test_that("PWKL / HKL / MPWKL 与公式一致", {
  s <- ppoly_state()
  a_hat <- c(1L, 1L)
  P <- s$bank$probs[[2]]
  post <- s$post
  ks <- s$bank$patterns

  ## 逐模式的 KL 矩阵
  K <- matrix(0, 4, 4)
  for (d in 1:4) for (c in 1:4) {
    pd <- P[, d]
    r <- pd / P[, c]
    K[d, c] <- sum(ifelse(pd > 0 & r > 0, log(r) * pd, 0))
  }
  a_idx <- which(rowSums(abs(sweep(ks, 2L, a_hat))) == 0)
  d <- sqrt(rowSums((ks - matrix(a_hat, 4, 2, byrow = TRUE))^2))
  inv_d <- ifelse(d > 0, 1 / d, 0)

  got <- ppoly_kl_family(s$bank, s$resp, s$adm, item = 2)
  expect_equal(unname(got[["PWKL"]]), sum(K[a_idx, ] * post), tolerance = 1e-10)
  expect_equal(unname(got[["HKL"]]),  sum(K[a_idx, ] * post * inv_d),
               tolerance = 1e-10)
  expect_equal(unname(got[["MPWKL"]]), sum(post * (K %*% post)),
               tolerance = 1e-10)
})

test_that("四个分量都是有限非负数", {
  s <- ppoly_state()
  for (j in 1:2) {
    v <- ppoly_kl_family(s$bank, s$resp, s$adm, item = j)
    expect_true(all(is.finite(v)))
    expect_true(all(v >= -1e-12))
  }
})

test_that("GDI 是成功概率的加权方差", {
  s <- ppoly_state()
  P <- s$bank$probs[[2]]
  above <- 1 - P[1, ]                     # 得零分以上的概率
  pbar  <- sum(s$post * above)
  manual <- sum(s$post * (above - pbar)^2)
  expect_equal(ppoly_gdi(s$bank, s$resp, s$adm, 2), manual, tolerance = 1e-12)
  expect_gt(ppoly_gdi(s$bank, s$resp, s$adm, 2), 0)
})

test_that("ppoly_index() 对五种方法都返回长度 J 的向量", {
  s <- ppoly_state()
  for (m in ppoly_methods()$method) {
    v <- ppoly_index(s$bank, m, s$resp, s$adm)
    expect_length(v, s$bank$J)
    ## 已答的题是 -Inf，其余必须有限
    expect_true(is.infinite(v[s$adm]))
    expect_true(all(is.finite(v[-s$adm])))
  }
})

test_that("未知方法要报错", {
  s <- ppoly_state()
  expect_error(ppoly_index(s$bank, "SHE", s$resp, s$adm), "Unknown item selection")
})

test_that("方法表与论文对得上", {
  tab <- ppoly_methods()
  expect_equal(tab$method, c("KL", "PWKL", "HKL", "MPWKL", "GDI"))
  expect_true(all(grepl("Gao et al. (2019)", tab$reference, fixed = TRUE)))
})
