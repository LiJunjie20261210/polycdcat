# R 包开发工作流明细（可复制执行手册）

> 来源：polycdcat 0.5.0 的真实开发过程与返工记录。
> 用法：把本文当作"施工图"。每个阶段都有**目标 → 具体任务 → 产出 → 验收 → 避坑**五件事。
> 验收全部是可执行的命令或脚本判断，不依赖"看起来没问题"。

---

## 0. 阶段总览

| 阶段 | 名称 | 主要产出 | 验收（闸门） | 参考工时 |
|---|---|---|---|---|
| 0 | 立项与骨架 | DESCRIPTION、目录、两份 ignore、git | `R CMD build` 成功 | 0.5 天 |
| 1 | 模块化编码 | R/ 源码、隔离检查脚本 | 隔离检查通过 | 3–5 天 |
| 2 | 文档 | roxygen → man/ | 示例全部可跑 | 与 1 并行 |
| 3 | 测试 | tests/testthat/ | 0 failure | 1 天 |
| 4 | 手册与 vignette | PDF、HTML、Rmd | 无 LaTeX 错误 | 1 天 |
| 5 | 国际化与拼写 | ASCII 源码、WORDLIST | 非 ASCII=0、拼写=0 | 0.5 天 |
| 6 | 检查与修错 | check 日志 | Status: OK | 1–2 天 |
| 7 | 发布材料 | README/NEWS/CITATION/cran-comments | `grep TODO`=0 | 0.5 天 |
| 8 | CI | workflow 文件 | 4/4 全绿 | 0.5 天 |
| 9 | 提交与回应 | CRAN 上的包 | 确认链接已点 | 1–3 天（等待为主） |
| 10 | 维护 | 新版本 | 每次改动都过闸门 | 长期 |

**总原则**：阶段 0 的五个决定（命名、语言、忽略规则、生成物边界、验收方式）一旦定错，
后面每个阶段都要返工。**先把这五件事定死，再写代码。**

---

## 1. 阶段 0：立项与骨架

### 目标
在写第一行业务代码之前，把包的"外壳"和"边界"定下来。

### 任务

#### 0.1 命名查重（30 分钟）

```bash
# 1) CRAN 是否已有同名包
curl -s https://cran.r-project.org/package=<name> -o /dev/null -w "%{http_code}\n"
#   200 = 已存在，必须改名；404 = 可用

# 2) GitHub 是否已有同名仓库
curl -s https://api.github.com/search/repositories?q=<name>+in:name | head -40

# 3) 名字本身要能过 CRAN 的规则
#    - 只用字母、数字、点（不推荐点）
#    - 不能以数字开头
#    - 不能含 R 保留含义的怪词
```

**决策记录**：把候选名与查重结果写进 `docs/命名.md`，避免以后忘记为什么叫这个。

#### 0.2 建目录骨架

```
<pkg>/
├── DESCRIPTION
├── NAMESPACE            # 由 roxygen 生成，不手写
├── NEWS.md
├── README.md
├── .Rbuildignore
├── .gitignore
├── R/
├── man/                 # 由 roxygen 生成，不手改
├── tests/
│   ├── testthat.R
│   └── testthat/
├── vignettes/
├── inst/
│   ├── CITATION
│   └── WORDLIST
├── tools/
│   ├── check-modules.R
│   ├── ascii-strings.R
│   └── build-html-manual.R
├── docs/                # 中文文档，不进包
└── scripts/             # 复现脚本，不进包
```

#### 0.3 写 DESCRIPTION

```r
Package: <pkg>
Type: Package
Title: <标题，Title Case，不写 "R package for">
Version: 0.0.1
Authors@R:
    person("Given", "Family", role = c("aut", "cre"),
           email = "you@example.com")
Description: <一段话：解决什么问题、怎么解决、依据什么方法。
    引用关键文献。以句号结尾。不写 "This package ..."。>
License: GPL-3
Encoding: UTF-8
Language: en-US
Depends:
    R (>= 4.1)
Imports:
    stats
Suggests:
    knitr,
    rmarkdown,
    testthat (>= 3.0.0)
VignetteBuilder:
    knitr
URL: https://github.com/<user>/<pkg>
BugReports: https://github.com/<user>/<pkg>/issues
```

**要点**

| 字段 | 规则 | 常见错误 |
|---|---|---|
| Title | Title Case，结尾不加句号，不写包名 | 写成小写句子 |
| Description | ≥ 2 句，文献用 `Author (year)` 格式 | 只写一句、含 "This package" |
| License | 用标准字符串（`GPL-3`、`MIT + file LICENSE`） | 写 `GPL`、自造 |
| Language | `en-US`（有拼写检查时必须） | 漏写导致拼写检查报错 |
| Imports | 只放**运行必需**的包 | 把 Suggests 写进 Imports（拖慢安装） |
| URL/BugReports | 有仓库就写 | 提交时被问"代码在哪" |

#### 0.4 两份忽略文件

`.Rbuildignore`（决定什么**不进包**）：

```
^\.github$
^\.gitignore$
^\.Rproj\.user$
^\.git$
^README\.Rmd$
^\.tmp$
^scripts$
^docs$
^output$
^Rplots\.pdf$
^<pkg>\.Rcheck$
^<pkg>_.*\.tar\.gz$
^<pkg>_.*\.zip$
^README\.zh\.md$
^NEWS\.zh\.md$
^<pkg>-manual\.pdf$
^<pkg>-manual\.html$
^\.Rd2pdf
^\.pdf\.new$
^cran-comments\.md$
^CRAN-SUBMISSION$
^[0-9]{2}-.*\.md$
```

`.gitignore`（决定什么**不进 Git**）：

```
*.tar.gz
*.zip
*.Rcheck/
.Rd2pdf*/
<pkg>-manual.pdf
<pkg>-manual.html
.Rhistory
.RData
.Rproj.user/
.Ruserdata
Rplots.pdf
```

**规则**：以后每新增一个"不进包"的目录或文件，**当天**加一行。

#### 0.5 许可证文件

- `GPL-3` / `MIT`：标准字符串即可，不需要 LICENSE 文件
- `MIT + file LICENSE`：需要 `LICENSE` 文件，内容两行：

```
YEAR: 2026
COPYRIGHT HOLDER: Given Family
```

#### 0.6 git 初始化

```bash
git init
git add -A
git commit -m "init: package skeleton"
git branch -M main
git remote add origin https://github.com/<user>/<pkg>.git
```

#### 0.7 空包验证

```bash
R CMD build .
R CMD check --no-manual <pkg>_0.0.1.tar.gz
```

### 产出
`DESCRIPTION`、两份 ignore、目录骨架、首次提交。

### 验收

```bash
R CMD build .                                  # 成功
R CMD check --no-manual <pkg>_0.0.1.tar.gz     # Status: OK
```

### 避坑

| 错误 | 后果 | 对策 |
|---|---|---|
| 名字不查重 | 全局返工（改名要动所有文件） | 30 分钟查重 |
| 先写代码后补 ignore | tarball 混入无关文件，反复 NOTE | 第一天写全 |
| `.Rbuildignore` 写成 `.RBuildIgnore` | 完全不生效 | 大小写敏感，用脚本检查 |
| Description 写成一句 | CRAN 会要求补 | 至少两句 + 文献 |
| 把 knitr 写进 Imports | 所有用户被迫安装 | 放 Suggests |

---

## 2. 阶段 1：模块化编码

### 目标
把功能拆成互不依赖的模块，并用脚本保证边界不被破坏。

### 任务

#### 1.1 定模块前缀与边界

```
R/00-common.R        公共工具（无前缀，或统一 .pkg_ 前缀）
R/<modA>-bank.R      模块 A：题库
R/<modA>-select.R    模块 A：选题
R/<modA>-run.R       模块 A：主流程
R/<modA>-indices.R   模块 A：指标
R/<modA>-generate.R  模块 A：数据生成
```

**硬约定**：模块 A 的文件里**不允许出现**模块 B 的前缀。

#### 1.2 公共层只放"真正公共"的东西

- 数值工具（`argmin`、`normalize`）
- 错误构造 `.pkg_abort()`
- 计数器校验 `.pkg_check_count()`
- 属性模式表（若所有模块都用）

**不要**把"看起来相似"的业务逻辑放进公共层——那会把模块隔离破坏掉。

#### 1.3 统一错误构造

```r
.pkg_abort <- function(...) {
  stop(paste0(...), call. = FALSE)
}
```

**规则**：错误消息里必须包含**出错的对象名和实际值**：

```r
.pkg_abort("`K` must be a positive whole number, not ", K, ".")
```

#### 1.4 输入校验的顺序

```
1. 类型（is.numeric / is.matrix / inherits）
2. 长度 / 维度
3. 取值范围
4. 跨参数一致性
5. 业务不变量（例如"每行至少一个 1"）
```

**先类型后取值**：否则 `NULL` 会报 "argument is of length zero"，用户看不懂。

#### 1.5 隔离检查脚本（`tools/check-modules.R`）

```r
## 模块前缀白名单 + 保留前缀
modules <- c("aaa_", "bbb_")
reserved <- c("md_")

files <- c(list.files("R", "\\.R$", full.names = TRUE),
           list.files("tests/testthat", "\\.R$", full.names = TRUE))

violations <- character(0)
for (f in files) {
  lines <- readLines(f, warn = FALSE)
  ## 代码行与 roxygen 行都要扫（文档里的 [other_fn()] 也算越界）
  for (i in seq_along(lines)) {
    for (m in modules) {
      if (grepl(m, lines[i], fixed = TRUE) &&
          !startsWith(basename(f), m) &&
          !startsWith(basename(f), "00-")) {
        violations <- c(violations,
                        sprintf("%s:%d 越界：%s", basename(f), i, m))
      }
    }
    for (r in reserved) {
      if (grepl(r, lines[i], fixed = TRUE)) {
        violations <- c(violations,
                        sprintf("%s:%d 使用了保留前缀 %s", basename(f), i, r))
      }
    }
  }
}

if (length(violations)) {
  cat("模块隔离检查失败：\n")
  cat(paste0("  - ", violations, collapse = "\n"), "\n")
  quit(status = 1L)
}
cat("模块隔离检查通过\n")
```

**挂进测试**：`tests/testthat/test-00-modules.R`

```r
test_that("module isolation holds", {
  res <- system2(file.path("..", "..", "tools", "check-modules.R"))
  expect_equal(res, 0L)
})
```

#### 1.6 命名一致性

| 对象 | 规则 | 例 |
|---|---|---|
| 导出函数 | `<mod>_<动词>` | `p01_gen_Q`、`npoly_run` |
| 内部函数 | `.<mod>_<名字>` | `.npoly_draw_qc` |
| S3 方法 | `print.<class>` | `print.n01_result` |
| 布尔参数 | 动词或形容词 | `qid`、`restricted` |

### 产出
`R/` 下按模块划分的源码、`tools/check-modules.R`。

### 验收

```bash
Rscript tools/check-modules.R                 # 通过
Rscript -e 'for (f in list.files("R", "\\.R$", full.names=TRUE)) parse(f)'
```

### 避坑

| 错误 | 后果 | 对策 |
|---|---|---|
| 隔离只扫代码、不扫 roxygen | `@seealso [other_fn()]` 越界查不出 | 两种行都扫 |
| 公共层塞业务逻辑 | 模块耦合，改一处崩三处 | 公共层只放无业务语义的工具 |
| 错误消息不含实际值 | 用户无法定位 | 模板化：`"... not ", value` |
| 校验顺序颠倒 | `NULL` 触发难懂错误 | 类型 → 长度 → 取值 → 一致性 |
| 用 `T` / `F` | CRAN 检查报错 | 只用 `TRUE` / `FALSE` |

---

## 3. 阶段 2：文档（roxygen）

### 目标
每个导出函数都有：能看懂的参数说明、明确的返回值、可运行的示例。

### 任务

#### 2.1 导出函数的必备标签

```r
#' One-line title in sentence case
#'
#' A paragraph or two: what it does, which model it assumes, what it returns
#' and how it relates to the other functions of the module.
#'
#' @param x What it is, its length, its range, what happens on bad input.
#' @param ... Passed on to [other::fn()] unchanged.
#'
#' @return A list with components
#'   \describe{
#'     \item{alpha}{0/1 matrix, rows ordered as in [cdcat_patterns()].}
#'     \item{index}{numeric vector of length `N`.}
#'   }
#'
#' @details
#' The algorithm in words, with the formula in \deqn{} and the mapping to
#' the reference below. State the invariants and the boundary cases.
#'
#' @references
#' Author, A. (2020). Title. \emph{Journal}, 1(2), 3--4.
#'
#' @seealso [sibling_fn()] for the next step.
#' @family module verbs
#'
#' @examples
#' ## 1) the typical call
#' ...
#' ## 2) a variant
#' ...
#' ## 3) boundary and refused input
#' tryCatch(fn(bad), error = function(e) conditionMessage(e))
#'
#' \donttest{
#' ## 4) the slow, realistic case
#' }
#' @export
```

#### 2.2 每个参数问九个问题

1. 类型是什么？
2. 长度/形状？
3. 取值范围？
4. 缺失值（`NA`）怎么办？
5. 与其他参数的关系？
6. 传错会怎样（**错误消息原文**）？
7. 默认值为什么是它？
8. 它如何影响结果？
9. 什么时候该改它？

#### 2.3 `@return` 的写法

- 返回 list：用 `\describe{}` 逐项写
- 返回矩阵：写清**行是什么、列是什么、有没有行列名**
- 返回 S3 对象：写清 class 和可用的方法
- 不要写 "A list" 就完事

#### 2.4 示例的三段式

| 段 | 内容 | 目的 |
|---|---|---|
| 1 | 最典型的调用 + 打印关键结果 | 让人 5 秒看懂怎么用 |
| 2 | 一个变体（换参数、换方法） | 展示灵活性 |
| 3 | 边界与报错（`tryCatch` + 注释写出错误原文） | 展示健壮性 |

#### 2.5 慢示例与可选依赖

```r
#' \donttest{
#' ## slow but real
#' }
```
```r
#' @examplesIf requireNamespace("optionalpkg", quietly = TRUE)
```

**规则**：
- 单个示例 ≤ 5 秒
- 全部示例（含 donttest）≤ 10 分钟
- 用 Suggests 包的示例，一律 `@examplesIf`

#### 2.6 生成与检查

```r
roxygen2::roxygenise(".")
```

- 有 warning 必须清零
- `man/` 的改动要看 diff，确认只改了预期文件

### 产出
`R/` 里的 `#'` 注释、`man/*.Rd`。

### 验收

```r
# 每个导出函数的示例都能独立跑
for (rd in list.files("man", "\\.Rd$", full.names = TRUE)) {
  tmp <- tempfile(fileext = ".R")
  tools::Rd2ex(rd, out = tmp, commentDonttest = FALSE)
  source(tmp, local = new.env())   # 不能抛错
}
```

### 避坑

| 错误 | 后果 | 对策 |
|---|---|---|
| 手改 `man/*.Rd` | 下次 roxygenise 丢失；Rd 结构损坏 | 只改 `#'` |
| `@export` 写了多行 | roxygen 报 "must be only 1 line long" | 放块尾，单独一行 |
| 示例里有 `\dontrun{}` | CRAN 不鼓励 | 改 `\donttest{}` 或 `@examplesIf` |
| 示例超过 100 字符的行 | CRAN 检查提示 | 拆行 |
| 跨模块 `@seealso` | 隔离检查失败 | 写纯文字描述 |
| 文档里的数字与代码不符 | 审稿人质疑 | 数字用脚本核对 |

---

## 4. 阶段 3：测试

### 目标
每个导出的行为都有断言；每条错误消息都被测到。

### 任务

#### 3.1 文件组织

```
tests/testthat.R                  # 一行 test_check("<pkg>")
tests/testthat/test-<mod>-<topic>.R
```

一个函数一个测试文件，或一个模块一个文件（超过 300 行就拆）。

#### 3.2 五类断言

| 类型 | 例子 |
|---|---|
| 形状 | `expect_identical(dim(x), c(10L, 3L))` |
| 数值 | `expect_equal(res, 0.25, tolerance = 1e-8)` |
| 不变量 | `expect_true(all(rowSums(Q) >= 1L))` |
| **错误消息** | `expect_error(f(K = 0), "`K` must be a positive whole number")` |
| 可复现 | `expect_identical(f(seed = 1), f(seed = 1))` |

#### 3.3 随机性

- 一律传 `seed`
- 测"同种子相同、异种子不同"两件事
- 不要用 `set.seed()` 污染全局：被测函数内部自己设

#### 3.4 可选依赖

```r
skip_if_not_installed("optionalpkg")
```

#### 3.5 覆盖率的底线

| 对象 | 要求 |
|---|---|
| 导出函数 | 至少 1 个正向 + 1 个错误路径 |
| 内部核心算法 | 至少 1 个数值正确性断言 |
| S3 方法 | 至少 1 个输出格式断言 |

### 产出
`tests/testthat/` 下的测试文件。

### 验收

```r
testthat::test_local(".")
# 期望：FAIL 0 / ERROR 0，并记录断言总数
```

### 避坑

| 错误 | 后果 | 对策 |
|---|---|---|
| 只断言"会报错" | 改坏错误消息也发现不了 | 断言消息片段 |
| 测试依赖执行顺序 | 单独跑就挂 | 每个 test_that 自包含 |
| 用随机数据不设种子 | 偶发失败 | 全部传 seed |
| 测试写文件到工作目录 | CRAN 检查报错 | 用 `tempdir()` |
| 测试联网 | 离线/CRAN 失败 | 绝不联网 |

---

## 5. 阶段 4：手册与 vignette

### 目标
产出可离线阅读的 PDF 手册、HTML 手册，以及每个模块一篇 vignette。

### 任务

#### 5.1 PDF 手册

```bash
# 关键：先复制到纯 ASCII 路径，否则 Rd2pdf 会在中文路径上崩溃
cp -r /path/to/pkg /tmp/pkgcopy
cd /tmp
R CMD Rd2pdf --no-preview --no-index -o manual.pdf pkgcopy
```

- `--no-preview`：不打开阅读器
- `--no-index`：没有 `makeindex` 时避免失败

#### 5.2 HTML 手册

```r
files <- list.files("man", "\\.Rd$", full.names = TRUE)
out <- character(0)
for (f in files) {
  h <- tempfile(fileext = ".html")
  tools::Rd2HTML(f, out = h, stylesheet = "R.css")
  out <- c(out, readLines(h, warn = FALSE))
}
writeLines(out, "<pkg>-manual.html")
```

#### 5.3 vignette 结构

```markdown
---
title: "Module <name>"
output: rmarkdown::html_vignette
vignette: >
  %\VignetteIndexEntry{Module <name>}
  %\VignetteEngine{knitr::rmarkdown}
  %\VignetteEncoding{UTF-8}
---

## 1. What this module does
## 2. A minimal example
## 3. The argument table
## 4. Boundary cases
## 5. References
```

**规则**：
- vignette 里的慢代码块用 `eval = FALSE` 或减少迭代次数
- 可选依赖的代码块加 `eval = requireNamespace("pkg", quietly = TRUE)`

### 产出
`<pkg>-manual.pdf`、`<pkg>-manual.html`、`vignettes/*.Rmd`。

### 验收

```bash
R CMD build .        # 日志里 "creating vignettes ... OK"
```

### 避坑

| 错误 | 后果 | 对策 |
|---|---|---|
| 在中文路径下跑 Rd2pdf | 崩溃 | 复制到 ASCII 临时目录 |
| 缺 `makeindex` 仍用默认参数 | 失败 | 加 `--no-index` |
| 手册/HTML 没进 `.Rbuildignore` | 混进 tarball，体积暴增 | 加规则 |
| vignette 依赖 Suggests 却无保护 | CRAN 构建失败 | `eval = requireNamespace(...)` |
| vignette 太慢 | 检查超时 | 降迭代、`eval = FALSE` |

---

## 6. 阶段 5：国际化与拼写

### 目标
源码与文档纯 ASCII；英文表达通过拼写检查。

### 任务

#### 6.1 扫描非 ASCII

```r
for (d in c("R", "man", "vignettes", "inst")) {
  fs <- list.files(d, recursive = TRUE, full.names = TRUE)
  fs <- fs[!dir.exists(fs)]
  n <- sum(vapply(fs, function(f)
    length(tools::showNonASCII(readLines(f, warn = FALSE))), integer(1)))
  cat(d, n, "\n")
}
```

#### 6.2 处理三类非 ASCII

| 来源 | 处理 |
|---|---|
| 中文字符串 | 改成英文；确实要保留的用 `\uXXXX` 转义 |
| 数学符号（η、α、Σ、×、→） | 改成文字：`eta`、`alpha`、`sum`、`x`、`->` |
| 排版符号（—、§、…） | 改成 ASCII：`--`、`Section`、`...` |

#### 6.3 DESCRIPTION 与白名单

```r
Language: en-US
```

`inst/WORDLIST`：一行一个词，放专有名词与术语（人名、缩写、包名）。

#### 6.4 拼写修复的顺序

```
1. 先跑 spell_check_package() 拿到全部 183 个词
2. 按"明显拼错 / 术语 / 人名 / 包名"分类
3. 明显拼错的改代码
4. 术语与人名进 WORDLIST
5. 重跑到 0 词
```

### 产出
纯 ASCII 的 `R/`、`man/`、`vignettes/`、`inst/`；`inst/WORDLIST`。

### 验收

```r
spelling::spell_check_package(".")   # 0 词
# 四个目录非 ASCII 合计 = 0
```

### 避坑

| 错误 | 后果 | 对策 |
|---|---|---|
| 先写中文再整体翻译 | 全量返工 | 第一天定语言 |
| 只改 R/ 不改 vignettes | 构建时暴露 | 四个目录一起查 |
| 把术语全加进 WORDLIST | 掩盖真实拼写错误 | 只加人名/缩写/包名 |
| 漏 `Language: en-US` | 拼写检查行为不一致 | 写进 DESCRIPTION |

---

## 7. 阶段 6：检查与修错

### 目标
`R CMD check` 达到 0 ERROR / 0 WARNING / 0 NOTE。

### 任务

#### 7.1 三种检查模式

```bash
# A. 本地离线（最快，不含 CRAN 联网项）
_R_CHECK_DONTTEST_EXAMPLES_=true _R_CHECK_CRAN_INCOMING_=false \
  R CMD check --no-manual <pkg>_<ver>.tar.gz

# B. 本地联网（含 incoming feasibility）
R CMD check --as-cran <pkg>_<ver>.tar.gz

# C. win-builder（CRAN 的 Windows 环境）
Rscript -e 'devtools::check_win_release(); devtools::check_win_devel()'
```

**Windows PowerShell 写法**：

```powershell
$env:_R_CHECK_DONTTEST_EXAMPLES_ = "true"
$env:_R_CHECK_CRAN_INCOMING_ = "false"
& "C:\Program Files\R\R-4.5.2\bin\x64\R.exe" CMD check --no-manual <pkg>_<ver>.tar.gz
Remove-Item Env:_R_CHECK_DONTTEST_EXAMPLES_, Env:_R_CHECK_CRAN_INCOMING_
```

#### 7.2 读日志

```bash
grep -n "^\* checking" <pkg>.Rcheck/00check.log | grep -v "OK$"
```

- 只看非 OK 的项
- NOTE/WARNING 的**上下文三行**才是关键

#### 7.3 常见问题对照表

| 现象 | 原因 | 对策 |
|---|---|---|
| `checking for hidden files ... NOTE` | 打进了 `.github` 等 | `.Rbuildignore` 加规则 |
| `checking Rd line widths ... NOTE` | Rd 行过长 | roxygen 里拆行 |
| `checking examples ... ERROR` | 示例依赖缺失/太慢 | `@examplesIf` / `\donttest{}` |
| `checking dependencies in R code ... NOTE` | 用了 `::` 但没声明 | 补 DESCRIPTION |
| `checking package namespace ... WARNING` | 导出但没文档 | 补 roxygen |
| `checking for future file timestamps` | 本机时钟 | 提交时无影响 |
| `read.dcf(con) : cannot read` | 断网下用 `--as-cran` | 用普通 check |

#### 7.4 修错顺序

```
1. ERROR（阻断）
2. WARNING
3. NOTE（逐条判断：能消除的消除，环境相关的写进 comments）
```

### 产出
`<pkg>.Rcheck/00check.log`，末行 `Status: OK`。

### 验收

```bash
tail -3 <pkg>.Rcheck/00check.log     # Status: OK
```

### 避坑

| 错误 | 后果 | 对策 |
|---|---|---|
| 只在 RStudio 里点 Check | 参数不同，结果不可比 | 命令行跑 |
| 不设 `_R_CHECK_DONTTEST_EXAMPLES_` | donttest 里的错误查不出 | 显式设 true |
| 每次改完不重跑 | NOTE 累积 | 每改必跑 |
| 为消 NOTE 乱加 `\donttest` | 掩盖真实问题 | 先查原因 |

---

## 8. 阶段 7：发布材料

### 目标
提交材料零占位符、数字与代码一致。

### 任务

#### 8.1 README 结构

```markdown
# <pkg>

[![R-CMD-check](...badge.svg)](...)

一句话说明。

## Installation
## Minimal example
## Methods (表格)
## Conventions
## Development
## License
```

#### 8.2 NEWS 格式

```markdown
# <pkg> <version> (<theme>)

## New in this version
- 用户可见的变化，按"做了什么 + 为什么"写

## Bug fixes
- ...
```

#### 8.3 CITATION

```r
bibentry(
  bibtype  = "Manual",
  key      = "R-<pkg>",
  title    = "{<pkg>}: <Title>",
  author   = person("Given", "Family"),
  year     = "2026",
  note     = paste("R package version", utils::packageVersion("<pkg>")),
  url      = "https://github.com/<user>/<pkg>"
)
```

#### 8.4 cran-comments.md 十节模板

```markdown
## Package
<name and one paragraph>

## R CMD check results
<Status: ...>

## Test environments
| Platform | R version | Result |

## Package contents
- N exported functions ...
- N Rd pages, N vignettes, N unit-test assertions ...

## Dependencies
<说明新增依赖与理由>

## Examples and check time
<说明慢示例放在 donttest 与总耗时>

## Note on the package name
<若与已有包相似，说明关系>

## Source code and bug reports
<仓库链接>

## Downstream dependencies
None.

## Self-checks performed
| check | result |
```

#### 8.5 数字核对脚本

```r
pkg <- "<pkg>"
desc <- read.dcf("DESCRIPTION")
f <- "cran-comments.md"
txt <- readLines(f, warn = FALSE, encoding = "UTF-8")

real <- c(
  exports = length(getNamespaceExports(pkg)),
  rd      = length(list.files("man", "\\.Rd$")),
  vig     = length(list.files("vignettes", "\\.Rmd$")),
  tests   = length(list.files("tests/testthat", "^test-.*\\.R$"))
)
cat("实际值：\n"); print(real)
cat("文件里的数字行：\n")
print(grep("[0-9]{3}", txt, value = TRUE))
cat("剩余 TODO:", sum(grepl("TODO", txt)), "\n")
```

### 产出
README、NEWS、CITATION、cran-comments、workflow。

### 验收

```bash
grep -c TODO cran-comments.md        # 0
# 数字核对脚本输出与实际一致
```

### 避坑

| 错误 | 后果 | 对策 |
|---|---|---|
| 留 TODO 占位符 | 审稿人直接退回 | 提交前 grep |
| 同一数字出现两次、只改一处 | 前后矛盾 | 脚本核对 |
| README 里写死版本号 | 过期 | 用徽章或 `packageVersion()` |
| NEWS 按时间不按版本 | 无法追溯 | 一律按版本倒序 |

---

## 9. 阶段 8：CI

### 目标
每次 push 自动在多个平台跑 `R CMD check --as-cran`。

### 任务

#### 9.1 workflow 模板

```yaml
name: R-CMD-check

on:
  push:
    branches: [main]
  pull_request:
    branches: [main]
  workflow_dispatch:

permissions:
  contents: read

jobs:
  R-CMD-check:
    runs-on: ${{ matrix.config.os }}
    name: ${{ matrix.config.os }} (${{ matrix.config.r }})
    timeout-minutes: 60

    strategy:
      fail-fast: false
      matrix:
        config:
          - {os: windows-latest, r: 'release'}
          - {os: ubuntu-latest,  r: 'devel'}
          - {os: ubuntu-latest,  r: 'release'}
          - {os: ubuntu-latest,  r: 'oldrel-1'}

    env:
      GITHUB_PAT: ${{ secrets.GITHUB_TOKEN }}
      R_KEEP_PKG_SOURCE: yes
      _R_CHECK_DONTTEST_EXAMPLES_: true

    steps:
      - uses: actions/checkout@v4
      - uses: r-lib/actions/setup-pandoc@v2
      - uses: r-lib/actions/setup-r@v2
        with:
          r-version: ${{ matrix.config.r }}
          use-public-rspm: true
      - uses: r-lib/actions/setup-r-dependencies@v2
        with:
          extra-packages: any::rcmdcheck
          needs: check
      - uses: r-lib/actions/check-r-package@v2
        with:
          args: 'c("--no-manual", "--as-cran")'
          error-on: '"error"'
```

#### 9.2 矩阵选择原则

| 组合 | 是否必要 | 理由 |
|---|---|---|
| Windows release | ✅ | 覆盖 Windows 用户 |
| Linux release | ✅ | CRAN 主力环境 |
| Linux devel | ✅ | 提前发现下一个 R 版本的问题 |
| Linux oldrel-1 | ✅ | 覆盖旧版本 |
| **macOS** | ❌ | 免费账户长期拿不到 runner，整轮永远 queued；CRAN 会自己跑 |

#### 9.3 三个必须避免的配置

| 配置 | 后果 |
|---|---|
| `concurrency: cancel-in-progress: true` | 推一次文档就取消已跑完的运行 |
| 放 macOS 到矩阵 | 永远 queued，看不到整体结论 |
| 不设 `timeout-minutes` | 拿不到 runner 时挂数小时 |

### 产出
`.github/workflows/R-CMD-check.yaml`。

### 验收

```bash
# 最新一次运行的 conclusion 必须是 success
curl -s https://api.github.com/repos/<user>/<pkg>/actions/runs?per_page=1
```

### 避坑

| 错误 | 后果 | 对策 |
|---|---|---|
| 首次 push 就 5 平台 | 排队、互相阻塞 | 先 2 个跑通再扩 |
| 忘记 `_R_CHECK_DONTTEST_EXAMPLES_` | CI 比 CRAN 松 | 显式设置 |
| 只看徽章不看 job | 整体绿但单 job 灰 | 看每 job 的 conclusion |

---

## 10. 阶段 9：提交与回应

### 目标
提交成功并在审稿中一次通过。

### 任务

#### 10.1 提交前 13 项闸门

| # | 检查 | 命令 | 期望 |
|---|---|---|---|
| 1 | check | `R CMD check` | Status: OK |
| 2 | 测试 | `testthat::test_local()` | 0 failure |
| 3 | 隔离 | `Rscript tools/check-modules.R` | 通过 |
| 4 | 非 ASCII | `tools::showNonASCII()` | 0 |
| 5 | 拼写 | `spelling::spell_check_package()` | 0 |
| 6 | 示例 | `Rd2ex` + `source` | 全部 OK |
| 7 | vignette | `R CMD build` | OK |
| 8 | 手册 | `R CMD Rd2pdf` | 无错 |
| 9 | tarball 内容 | `untar(list = TRUE)` | 无 docs/scripts/.github |
| 10 | 数字一致 | 核对脚本 | 全对 |
| 11 | TODO | `grep TODO` | 0 |
| 12 | CI | Actions | 全绿 |
| 13 | Git | `git ls-remote` | 本地=远程 |

#### 10.2 提交

1. 打开 https://cran.r-project.org/submit.html
2. 填 Name / Email
3. 上传**源码包** `.tar.gz`（不是 zip）
4. Comments 粘贴 `cran-comments.md` **全文**
5. 勾选 policy
6. Submit
7. **去邮箱点确认链接**（不点 = 未提交）

#### 10.3 审稿回应要点

| 审稿意见 | 回应方式 |
|---|---|
| 要求补文档 | 补 `#'` → roxygenise → 重跑 check |
| 要求改示例 | 改示例并确保 ≤ 5 秒 |
| 问依赖必要性 | 在 comments 里写清"为什么必须" |
| 问与已有包区别 | 逐条列差异 |

#### 10.4 版本号策略

```
0.1.0  首个提交
0.1.1  修 CRAN 反馈的问题（同一批意见内连改多次也递增）
0.2.0  新增功能
```

**规则**：被拒后**必须**升版本号，不能重发同号。

### 产出
CRAN 上的包。

### 验收
`install.packages("<pkg>")` 可用。

### 避坑

| 错误 | 后果 | 对策 |
|---|---|---|
| 不点确认链接 | 几天后被丢弃 | 提交后立刻去邮箱（含垃圾箱） |
| 传 zip | 直接拒 | 只传 .tar.gz |
| 重发同版本号 | 直接拒 | 每次升 patch |
| 不回应审稿 | 超时关闭 | 48 小时内回 |

---

## 11. 阶段 10：维护

### 目标
每次改动都不破坏既有质量。

### 任务

```bash
# 1) 改代码 / 改文档
# 2) 重新生成文档
Rscript -e 'roxygen2::roxygenise(".")'
# 3) 跑测试
Rscript -e 'testthat::test_local(".")'
# 4) 跑检查
R CMD build . && R CMD check --no-manual <pkg>_<ver>.tar.gz
# 5) 升版本号 + 更新 NEWS
# 6) 提交并推送（CI 自动跑）
git add -A && git commit -m "..." && git push
```

### 避坑

| 错误 | 后果 |
|---|---|
| 改完不跑 check 直接 push | CI 红，事后追溯成本高 |
| 不更新 NEWS | 用户不知道改了什么 |
| 不升版本号 | 无法区分新旧 |

---

## 附录 A：命令速查

```bash
# 文档
Rscript -e 'roxygen2::roxygenise(".")'

# 构建与检查
R CMD build .
R CMD check --no-manual <pkg>_<ver>.tar.gz

# 测试
Rscript -e 'testthat::test_local(".")'

# 隔离
Rscript tools/check-modules.R

# 拼写
Rscript -e 'print(spelling::spell_check_package("."))'

# 手册（ASCII 路径）
cp -r . /tmp/pkg && cd /tmp && R CMD Rd2pdf --no-preview --no-index -o m.pdf pkg

# 安装测试（从 GitHub）
Rscript -e 'remotes::install_git("https://github.com/<user>/<pkg>.git")'
```

---

## 附录 B：错误—后果—对策总表

| 错误 | 后果 | 对策 |
|---|---|---|
| 包名不查重 | 全局改名 | 立项第一件事 |
| ignore 后补 | tarball 混入文件 | 第一天写全 |
| 手改 `man/` | 修改丢失、Rd 损坏 | 只改 `#'` |
| 整文件去重/替换 | 内容被误删 | 先备份，逐行处理 |
| 中文路径跑 Rd2pdf | 崩溃 | ASCII 临时目录 |
| `Compress-Archive` 打 zip | 反斜杠条目，zip 非法 | .NET ZipArchive + `/` |
| CI 放 macOS | 永远 queued | 删掉 |
| `cancel-in-progress: true` | 取消好结果 | 去掉 |
| 材料留 TODO | 被退回 | grep |
| 断网跑 `--as-cran` | read.dcf 报错 | 普通 check |
| 新功能改默认 | 全量调用点失效 | 加法式设计 |
| 注释靠自觉 | 注释率长期偏低 | 机器验收"代码未变" |

---

## 附录 C：一页开工清单

```
□ 名字查重（CRAN + GitHub）
□ DESCRIPTION 十一个字段齐全（含 Language）
□ .Rbuildignore / .gitignore 写全
□ git init + 首次提交
□ 模块前缀 + 隔离脚本
□ 公共层只放工具
□ 错误消息含实际值
□ 每个导出函数：9 问 + \value + 三段示例
□ 慢示例 \donttest，可选依赖 @examplesIf
□ 每个导出函数至少 2 条断言（含错误消息）
□ ASCII 化 + WORDLIST
□ 手册（ASCII 路径）
□ check = 0/0/0
□ README / NEWS / CITATION / cran-comments（数字核对）
□ CI 四平台（无 macOS、有 timeout）
□ 13 项闸门逐项打勾
□ 提交 → 点确认链接 → 48 小时内回应审稿
```
