## 测试共用的小工具：按 Q 和"逐题的模式参数"铺出 p1，再建题库。
## 学习参数 parl[[j]] 的长度必须等于 2^（该题所测属性数）。
make_bank <- function(Q, parl) {
  ks <- cdcat_patterns(ncol(Q))
  key_of <- function(m) apply(m, 1L, function(z) paste0(z, collapse = ""))
  p1 <- vapply(seq_len(nrow(Q)), function(j) {
    kj <- which(Q[j, ] == 1L)
    grid <- GDINA::attributepattern(length(kj))
    parl[[j]][match(key_of(ks[, kj, drop = FALSE]), key_of(grid))]
  }, numeric(nrow(ks)))
  p01_bank(Q, t(p1), params = "known")
}

## K = 2 的标准小题库：3 题，分别测 A1、A2、A1A2
bank_k2 <- function() {
  Q <- rbind(c(1, 0), c(0, 1), c(1, 1))
  make_bank(Q, list(c(0.20, 0.90), c(0.10, 0.85), c(0.15, 0.45, 0.55, 0.95)))
}

## 快速跑一个小条件的助手（给隔离测试用）
make_bank_run <- function(bank, N = 10, seed = 1) {
  set.seed(seed)
  J <- bank$J
  truth <- bank$ks[sample.int(nrow(bank$ks), N, replace = TRUE), , drop = FALSE]
  dat <- t(vapply(seq_len(N), function(i) {
    id <- cdcat_pattern_id(truth[i, ], bank$ks)
    stats::rbinom(J, 1L, bank$p1[, id])
  }, integer(J)))
  p01_run(bank, dat, termination = p01_stop_fixed(2), truth = truth, seed = seed)
}
