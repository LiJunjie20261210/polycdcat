## ppoly 测试的公共夹具
## Shared fixtures for the ppoly tests
##
## 用手工构造的题库（不调 GDINA 拟合），这样每个数字都能手算核对。

## K = 2 的玩具题库：2 道题、都是 3 个类别（2 步）
##
## 题 1：步 1 测 A1、步 2 测 A2
## 题 2：步 1 测 A1、步 2 测 A1+A2
##
## 模式顺序由 cdcat_patterns(2) 决定：00, 10, 01, 11
ppoly_toy_bank <- function() {
  Qc <- rbind(c(1, 1, 1, 0),
              c(1, 2, 0, 1),
              c(2, 1, 1, 0),
              c(2, 2, 1, 1))
  mk <- function(S1, S2) {
    rbind("0" = 1 - S1,
          "1" = S1 * (1 - S2),
          "2" = S1 * S2)
  }
  p1 <- mk(c(0.1, 0.9, 0.1, 0.9), c(0.1, 0.1, 0.9, 0.9))
  p2 <- mk(c(0.2, 0.8, 0.2, 0.8), c(0.3, 0.3, 0.7, 0.7))
  ppoly_bank(Qc, list(p1, p2))
}

## 把小题库包装成"整个题库的作答矩阵"，供 ppoly_run 用
## 每人按给定模式生成作答（用真参数抽样，固定种子）
ppoly_toy_data <- function(bank, N = 40L, seed = 1L) {
  set.seed(seed)
  ks <- bank$patterns
  id <- sample.int(nrow(ks), N, replace = TRUE)
  att <- ks[id, , drop = FALSE]
  dat <- matrix(0L, N, bank$J)
  for (i in seq_len(N)) {
    for (j in seq_len(bank$J)) {
      p <- bank$probs[[j]][, id[i]]
      dat[i, j] <- sample.int(length(p), 1L, prob = p) - 1L
    }
  }
  list(dat = dat, attribute = att)
}
