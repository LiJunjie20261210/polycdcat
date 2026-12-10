# ascii-strings.R  ——  把 R 源码字符串字面量里的非 ASCII 字符转成 \uXXXX
# 只处理**字符串内部**；注释与 roxygen 留给翻译步骤。
# 运行：Rscript tools/ascii-strings.R [--dry]

dry <- "--dry" %in% commandArgs(trailingOnly = TRUE)

is_na <- function(ch) utf8ToInt(ch) > 127L

esc_one <- function(ch) {
  cp <- utf8ToInt(ch)
  if (cp <= 0xFFFF) sprintf("\\u%04X", cp) else sprintf("\\U{%X}", cp)
}

## 逐字符扫描一行：跟踪是否在 ' 或 " 字符串内（处理反斜杠转义）
escape_line <- function(line) {
  chars <- strsplit(line, "", fixed = TRUE)[[1]]
  if (!length(chars)) return(list(line = line, changed = FALSE))
  out <- character(length(chars))
  in_str <- NA_character_   # 当前引号类型，或 NA
  escaped <- FALSE
  changed <- FALSE
  for (i in seq_along(chars)) {
    ch <- chars[i]
    if (!is.na(in_str)) {
      if (escaped) {                 # 上一个字符是反斜杠
        out[i] <- ch; escaped <- FALSE; next
      }
      if (ch == "\\") { out[i] <- ch; escaped <- TRUE; next }
      if (ch == in_str) { out[i] <- ch; in_str <- NA_character_; next }
      if (is_na(ch)) {
        out[i] <- esc_one(ch); changed <- TRUE; next
      }
      out[i] <- ch
      next
    }
    ## 不在字符串里
    if (ch == "#") {                 # 行内注释：原样保留
      out[i:length(chars)] <- chars[i:length(chars)]
      break
    }
    if (ch == '"' || ch == "'") { in_str <- ch; out[i] <- ch; next }
    out[i] <- ch
  }
  res <- paste(out, collapse = "")
  list(line = res, changed = changed)
}

files <- list.files("R", pattern = "\\.R$", full.names = TRUE)
tot_changed <- 0L
for (f in files) {
  l <- readLines(f, warn = FALSE, encoding = "UTF-8")
  new <- character(length(l))
  n_chg <- 0L
  for (i in seq_along(l)) {
    r <- escape_line(l[i])
    new[i] <- r$line
    if (r$changed) n_chg <- n_chg + 1L
  }
  if (n_chg > 0L) {
    cat(sprintf("  %-24s %3d 行含待转义字符串\n", basename(f), n_chg))
    tot_changed <- tot_changed + n_chg
    if (!dry) writeLines(new, f, useBytes = TRUE)
  }
}
cat("\n合计", tot_changed, "行（", if (dry) "试运行，未写入" else "已写入", "）\n", sep = "")

## 复查：R/ 里还剩多少非 ASCII 行、其中注释多少
if (!dry) {
  na <- "[^\\x01-\\x7F]"
  cmt <- 0L; code <- 0L
  for (f in files) {
    l <- readLines(f, warn = FALSE, encoding = "UTF-8")
    hit <- grepl(na, l)
    cmt  <- cmt + sum(hit & grepl("^\\s*#", l))
    code <- code + sum(hit & !grepl("^\\s*#", l))
  }
  cat("剩余非 ASCII：注释行 ", cmt, "，代码行 ", code, "\n", sep = "")
}
