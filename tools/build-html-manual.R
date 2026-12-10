# build-html-manual.R —— 把 man/*.Rd 合成一个单页 HTML 参考手册（CRAN 上 pkg.html 的做法）
# 用法：Rscript tools/build-html-manual.R [输出文件]

args <- commandArgs(trailingOnly = TRUE)
out_file <- if (length(args)) args[1] else "polycdcat-manual.html"

rd <- sort(list.files("man", pattern = "\\.Rd$", full.names = TRUE))
if (!length(rd)) stop("在 man/ 下没找到 .Rd 文件；请在包根目录运行。")

## 每个 Rd 的主题名（第一个 \alias）与标题
topic_of <- function(lines) {
  al <- sub("^\\\\alias\\{", "", grep("^\\\\alias\\{", lines, value = TRUE))
  al <- sub("\\}$", "", al)
  ti <- sub("^\\\\title\\{", "", grep("^\\\\title\\{", lines, value = TRUE))
  ti <- sub("\\}$", "", ti)
  list(alias = if (length(al)) al[1] else NA_character_,
       all_alias = al,
       title = if (length(ti)) ti[1] else "")
}

tmpdir <- tempfile("rdhtml"); dir.create(tmpdir)
entries <- list()
for (f in rd) {
  lines <- readLines(f, warn = FALSE, encoding = "UTF-8")
  info <- topic_of(lines)
  if (is.na(info$alias)) next
  dest <- file.path(tmpdir, paste0(info$alias, ".html"))
  tools::Rd2HTML(f, out = dest, package = "polycdcat",
                 stylesheet = file.path(R.home("doc"), "html", "R.css"))
  html <- paste(readLines(dest, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  body <- sub("^.*<body[^>]*>", "", html)
  body <- sub("</body>.*$", "", body)
  body <- sub("^.*?<h2>", "<h2>", body)
  entries[[length(entries) + 1L]] <- list(alias = info$alias, aliases = info$all_alias,
                                          title = info$title, body = body)
}

## 目录
toc <- vapply(entries, function(e) {
  sprintf("      <li><a href=\"#%s\">%s</a> &mdash; %s</li>",
          e$alias, e$alias, e$title)
}, character(1))

## 正文
sections <- vapply(entries, function(e) {
  body <- e$body
  ## 给第一个标题加锚点
  body <- sub("<(h2|h1)([^>]*)>", sprintf("<\\1\\2><a name=\"%s\"></a>", e$alias), body, perl = TRUE)
  sprintf("    <div class=\"section\">\n%s\n    <p class=\"back\"><a href=\"#top\">back to top</a></p>\n    </div>", body)
}, character(1))

html <- c(
  "<!DOCTYPE html>",
  "<html><head><meta charset=\"utf-8\">",
  "<title>polycdcat: Reference manual</title>",
  "<link rel=\"stylesheet\" href=\"R.css\">",
  "<style>body{max-width:60em;margin:2em auto;padding:0 1em;font-family:sans-serif}",
  "pre{background:#f6f6f6;padding:.6em;overflow:auto}",
  "div.section{border-top:1px solid #ddd;margin-top:2.5em;padding-top:1em}",
  "p.back{font-size:.85em;text-align:right}</style>",
  "</head><body>",
  "<a name=\"top\"></a>",
  "<h1>polycdcat: Reference manual</h1>",
  sprintf("<p>Version %s &mdash; %d topics. Author: Junjie Li.</p>",
          as.character(read.dcf("DESCRIPTION")[1, "Version"]),
          length(entries)),
  "<h2>Contents</h2>",
  "<ul>", toc, "</ul>",
  "<hr>",
  sections,
  "</body></html>")

writeLines(html, out_file, useBytes = TRUE)
cat("已生成", out_file, "（", length(entries), " 个主题，",
    format(file.size(out_file) / 1024, digits = 4), "KB）\n")
