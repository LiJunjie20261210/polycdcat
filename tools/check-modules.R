# =============================================================================
# tools/check-modules.R  ——  模块隔离自检（多模块通用）
# -----------------------------------------------------------------------------
# 硬约束：同一个包里可以有多个模块，但**任意两个模块之间互不调用**。
# 现行模块：p01（01 参数）、n01（01 非参数）、seqg（顺序式，后续开发）。
# 以后加多级记分（ppoly_ / npoly_），只需往 MODULES 里加一行。
#
# 检查四件事：
#   1. 每个模块的 R/ 文件里不许出现**其它模块**的前缀；
#   2. 模块函数只能定义在自己的文件里（或 00-common.R）；
#   3. 每个模块的测试文件里不许出现其它模块的前缀；
#   4. 00-common.R 保持短小（只放全包约定）。
#
# 用法（在包根目录）：
#   Rscript tools/check-modules.R
# 通过时退出码 0，否则 1（可直接接 CI）。
# =============================================================================

## 注意：不要用 `seq_` 作前缀——base R 有 seq_len / seq_along，检查器无法区分。
## 顺序式模块（seq-GNPED）用 `seqg_`。
MODULES <- c(p01 = "p01_", n01 = "n01_", ppoly = "ppoly_", npoly = "npoly_", seqg = "seqg_")

## 尚未实现、但任何文件里都不该出现的保留前缀
RESERVED <- c("md_")

fail <- character(0)
note <- function(...) fail <<- c(fail, paste0(...))

grep_prefix <- function(txt, pfx) {
  unlist(regmatches(txt, gregexpr(paste0("\\b", pfx, "[A-Za-z0-9_.]*"), txt)))
}

## 只检查"代码行 + roxygen 行"，普通注释豁免：
## 规则约束的是**调用**，不是"在注释里说明规则"。
## 但 roxygen 会生成帮助页里的链接（[p01_xxx()]），那属于文档耦合，所以照查。
scan_lines <- function(f) {
  ln  <- readLines(f, warn = FALSE)
  rox <- ln[grepl("^\\s*#'", ln)]
  code <- ln[!grepl("^\\s*#", ln)]
  code <- sub("#.*$", "", code)          # 去掉行尾注释
  c(code, rox)
}

## ---- 1. 每个模块的 R/ 文件里不许出现别人的前缀 ----------------------------
for (mod in names(MODULES)) {
  files <- list.files("R", pattern = paste0("^", mod, "-.*[.]R$"),
                      full.names = TRUE)
  if (!length(files)) next
  others <- c(setdiff(MODULES, MODULES[[mod]]), RESERVED)
  for (f in files) {
    txt <- paste(scan_lines(f), collapse = "\n")
    for (o in others) {
      hit <- grep_prefix(txt, o)
      if (length(hit)) {
        note(basename(f), " 越界：出现了 ", paste(unique(hit), collapse = ", "))
      }
    }
  }
}

## ---- 2. 模块函数只能定义在自己的文件里（或 00-common.R） ------------------
all_r <- list.files("R", pattern = "[.]R$", full.names = TRUE)
for (f in all_r) {
  base <- basename(f)
  if (base == "00-common.R") next
  own <- names(MODULES)[startsWith(base, paste0(names(MODULES), "-"))]
  if (!length(own)) next
  ln <- readLines(f, warn = FALSE)
  for (other in setdiff(names(MODULES), own)) {
    pfx <- MODULES[[other]]
    bad <- grepl(paste0("^", pfx, "[A-Za-z0-9_.]* <- function"), ln)
    if (any(bad)) {
      note(base, " 定义了 ", pfx, " 函数（第 ",
           paste(which(bad), collapse = ", "), " 行）")
    }
  }
}

## ---- 3. 测试文件里不许出现其它模块的前缀 ----------------------------------
tw <- list.files("tests/testthat", pattern = "^test-.*[.]R$", full.names = TRUE)
for (f in tw) {
  base <- basename(f)
  own <- names(MODULES)[startsWith(base, paste0("test-", names(MODULES), "-"))]
  if (!length(own)) next
  txt <- paste(scan_lines(f), collapse = "\n")
  for (other in setdiff(names(MODULES), own)) {
    hit <- grep_prefix(txt, MODULES[[other]])
    if (length(hit)) {
      note(base, " 测试越界：出现了 ", paste(unique(hit), collapse = ", "))
    }
  }
}

## ---- 4. 公共层保持短小 -----------------------------------------------------
common <- readLines("R/00-common.R", warn = FALSE)
code <- common[!grepl("^\\s*#", common) & nzchar(trimws(common))]
if (length(code) > 80L) {
  warning("R/00-common.R 的有效代码行数（", length(code),
          "）偏多，它应该只放全包约定。", call. = FALSE)
}
for (p in RESERVED) {
  if (any(grepl(paste0("^", p, "[A-Za-z0-9_.]* <- function"), code))) {
    note("00-common.R 里出现了保留前缀 ", p)
  }
}

## ---- 汇总 ------------------------------------------------------------------
if (length(fail)) {
  cat("模块隔离检查失败：\n", paste0("  - ", fail, collapse = "\n"), "\n",
      sep = "")
  quit(status = 1L)
}

implemented <- vapply(names(MODULES), function(m) {
  length(list.files("R", pattern = paste0("^", m, "-.*[.]R$")))
}, integer(1))
cat("模块隔离检查通过。\n")
for (m in names(MODULES)) {
  if (implemented[[m]] > 0L) {
    cat("  ", m, ": ", implemented[[m]], " 个文件，前缀 ", MODULES[[m]], "\n",
        sep = "")
  } else {
    cat("  ", m, ": 尚未实现\n", sep = "")
  }
}
cat("  00-common.R 有效代码 ", length(code), " 行\n", sep = "")
quit(status = 0L)
