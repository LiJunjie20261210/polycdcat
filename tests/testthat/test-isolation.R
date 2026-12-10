## 模块隔离：任意两个模块之间互不调用
## Module isolation: no two modules may call each other

## 模块前缀白名单（与 tools/check-modules.R 保持一致）
PREFIX <- c(p01 = "p01_", n01 = "n01_", ppoly = "ppoly_", npoly = "npoly_", cdcat = "cdcat_")

test_that("命名空间里只有已声明的模块前缀", {
  nm <- ls(asNamespace("polycdcat"), all.names = TRUE)
  ## 尚未实现的模块前缀不许出现
  reserved <- grep("^(seqg_)", nm, value = TRUE)
  expect_equal(reserved, character(0))
  ## 所有以模块前缀开头的对象都必须属于白名单里的模块
  mod <- grep("^[a-z]+\\d*_", nm, value = TRUE)
  ok <- vapply(mod, function(x) any(startsWith(x, PREFIX)), logical(1))
  expect_equal(mod[!ok], character(0))
})

test_that("对外函数只用模块前缀或共享前缀", {
  nm <- getNamespaceExports("polycdcat")
  bad <- nm[!grepl("^(p01_|n01_|ppoly_|npoly_|cdcat_)", nm)]
  expect_equal(bad, character(0))
})

test_that("p01 的对象齐备", {
  bank <- bank_k2()
  expect_s3_class(bank, "p01_bank")
  d <- make_bank_run(bank)
  expect_s3_class(d, "p01_result")
  expect_s3_class(p01_stop_fixed(5), "p01_stop")
})

test_that("n01 的对象齐备（并与 p01 分开）", {
  Q <- rbind(c(1, 0), c(0, 1), c(1, 1))
  bank <- n01_bank(Q)
  expect_s3_class(bank, "n01_bank")
  expect_false(inherits(bank, "p01_bank"))
  ## 两类题库的字段不同：p01 有 p1，n01 没有
  expect_false("p1" %in% names(bank))
  expect_true(all(c("irp", "eta_w") %in% names(bank)))
})

test_that("n01 的函数文件里不出现 p01 的调用", {
  files <- list.files("../../R", pattern = "^n01-.*[.]R$", full.names = TRUE)
  skip_if(length(files) == 0L, "没有 n01 文件")
  for (f in files) {
    ln <- readLines(f, warn = FALSE)
    code <- ln[!grepl("^\\s*#", ln)]
    code <- sub("#.*$", "", code)
    expect_false(any(grepl("\\bp01_", code)), info = basename(f))
  }
})
