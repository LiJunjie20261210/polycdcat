# decode-unicode.R  ——  把 R 源码里的 \uXXXX 还原成中文，便于阅读
#
# 用途：R/ 下的源码为了满足 CRAN 的"纯 ASCII"要求，字符串里的中文都写成了
#       \uXXXX 转义（例如 "\u9898\u76EE" 就是 "题目"）。源码可读性会变差，
#       这个脚本把某个文件（或全部）打印成"转义已还原"的样子。
#
# 用法：
#   Rscript tools/decode-unicode.R R/ppoly-generate.R      # 看一个文件
#   Rscript tools/decode-unicode.R R                        # 看整个 R/
#   Rscript tools/decode-unicode.R R > readable.R           # 存成可读副本
#
# 注意：这只是**阅读工具**，不要拿输出覆盖 R/ 下的正式源码，
#       否则源码又变回非 ASCII，CRAN 检查会重新报警。

decode_lines <- function(x) {
  ## \uXXXX -> 对应字符；\U{XXXX} 也一并处理
  x <- gsub("\\\\U\\{([0-9A-Fa-f]+)\\}", "\\\\u\\1", x)
  m <- gregexpr("\\\\u[0-9A-Fa-f]{4}", x)
  regmatches(x, m) <- lapply(regmatches(x, m), function(v) {
    vapply(v, function(s) intToUtf8(strtoi(sub("^\\\\u", "", s), 16L)), character(1))
  })
  x
}

args <- commandArgs(trailingOnly = TRUE)
target <- if (length(args)) args[1] else "R"

if (dir.exists(target)) {
  files <- list.files(target, pattern = "\\.R$", full.names = TRUE)
} else {
  files <- target
}

for (f in files) {
  lines <- readLines(f, warn = FALSE, encoding = "UTF-8")
  out <- decode_lines(lines)
  if (length(files) > 1L) cat("\n######## ", f, " ########\n", sep = "")
  cat(out, sep = "\n")
}
