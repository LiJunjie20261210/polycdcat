# GitHub Actions 入门：我这条 CI 是怎么搭起来的

> 对象：想自己维护 `polycdcat` 的 CI、或者想在别的仓库照搬这套的人。
> 本文以仓库里的 `.github/workflows/R-CMD-check.yaml` 为例，逐段拆开讲。

---

## 1. 它解决什么问题

你在自己电脑上跑 `R CMD check`，只能证明**你这台机器**能过。
CRAN 要的是：Linux、macOS、Windows，加上 R-release、R-devel、R-oldrel，**全都能过**。

GitHub Actions 就是"**借用别人的机器**"：你把代码推上去，GitHub 免费给你开几台虚机，
按你写的步骤跑命令，跑完告诉你绿还是红。

免费的额度：

| 系统 | 免费额度（公开仓库） |
|---|---|
| Linux | 无限 |
| Windows | 无限 |
| macOS | 无限（但 runner 紧张，经常排队） |

---

## 2. 三个核心概念

| 概念 | 是什么 | 在我们的文件里 |
|---|---|---|
| **workflow**（工作流） | 一个 `.yaml` 文件，定义"什么事触发、跑什么" | `R-CMD-check.yaml` |
| **job**（任务） | 一个跑在**一台机器**上的任务 | 5 个：每个操作系统/R 版本组合一个 |
| **step**（步骤） | job 里的一条命令或一个预置 action | `checkout` → `setup-r` → `check` … |

一句话：**一个 workflow 含多个 job，一个 job 含多个 step；不同 job 并行，同一 job 的 step 串行。**

---

## 3. 文件放哪

```
你的仓库/
└── .github/
    └── workflows/
        └── R-CMD-check.yaml     ← 就是这个位置，一个字母都不能错
```

规则：
- 目录名必须是 `.github/workflows`（注意前面的点）
- 文件后缀可以是 `.yaml` 或 `.yml`
- **一个文件 = 一个 workflow**，可以放多个文件跑不同的东西

---

## 4. 逐段拆解

### 4.1 名字与触发条件

```yaml
name: R-CMD-check

on:
  push:
    branches: [main]
  pull_request:
    branches: [main]
  workflow_dispatch:
```

| 行 | 含义 |
|---|---|
| `name` | 页面上显示的名字（就是我们看到的 "R-CMD-check"） |
| `push: branches: [main]` | 往 `main` 推代码就触发 |
| `pull_request:` | 有人提 PR 也触发 |
| `workflow_dispatch:` | **允许在网页上手动点"Run workflow"**（调试时很有用） |

> 想只在推 tag 时跑？改成 `on: push: tags: ['v*']`。

### 4.2 权限与并发

```yaml
permissions:
  contents: read

concurrency:
  group: ${{ github.workflow }}-${{ github.ref }}
  cancel-in-progress: true
```

| 作用 | 说明 |
|---|---|
| `permissions: contents: read` | 只读仓库，够用。安全性：默认权限越小越好 |
| `concurrency` | 同一个分支连续推两次，**自动取消**前一次，省额度 |
| `${{ ... }}` | 这是 GitHub 的**表达式语法**，类似模板变量 |

### 4.3 矩阵：一份配置跑多台机器

```yaml
jobs:
  R-CMD-check:
    runs-on: ${{ matrix.config.os }}
    name: ${{ matrix.config.os }} (${{ matrix.config.r }})

    strategy:
      fail-fast: false
      matrix:
        config:
          - {os: macos-latest,   r: 'release'}
          - {os: windows-latest, r: 'release'}
          - {os: ubuntu-latest,  r: 'devel'}
          - {os: ubuntu-latest,  r: 'release'}
          - {os: ubuntu-latest,  r: 'oldrel-1'}
```

这是**整份文件最值钱的部分**。

- `matrix.config` 是一个列表，**列表有几项，就开几个 job**
- 每个 job 里，`${{ matrix.config.os }}` 被替换成对应的值
- `fail-fast: false` 表示"一个挂了，别把其他也取消"——这样你能一次看到**所有平台**的结果

**想加一个平台**：往列表里加一行就行，例如：

```yaml
          - {os: ubuntu-latest,  r: 'oldrel-2'}
```

### 4.4 环境变量

```yaml
    env:
      GITHUB_PAT: ${{ secrets.GITHUB_TOKEN }}
      R_KEEP_PKG_SOURCE: yes
      _R_CHECK_DONTTEST_EXAMPLES_: true
```

| 变量 | 作用 |
|---|---|
| `GITHUB_PAT` | 某些 action 需要 token 才能装包 |
| `R_KEEP_PKG_SOURCE` | 检查时保留源码副本，日志更全 |
| `_R_CHECK_DONTTEST_EXAMPLES_` | **让 `R CMD check` 也跑 `\donttest{}` 里的示例**——这是 CRAN 会做的，必须打开 |

> `${{ secrets.XXX }}` 是密钥，存在仓库 Settings → Secrets 里，不会显示在日志。

### 4.5 步骤（steps）

```yaml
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

逐个讲：

| step | 干什么 | 为什么需要 |
|---|---|---|
| `actions/checkout@v4` | 把仓库代码**拉到这台虚机上** | 不拉代码后面没法干活 |
| `r-lib/actions/setup-pandoc@v2` | 装 pandoc | 编 vignette（`.Rmd` → HTML）需要 |
| `r-lib/actions/setup-r@v2` | 装指定的 R 版本 | `r-version: 'devel'` 就是装 R-devel |
| `r-lib/actions/setup-r-dependencies@v2` | 读 `DESCRIPTION`，**自动装 Imports + Suggests**，并缓存 | 手写 `install.packages()` 又长又慢 |
| `r-lib/actions/check-r-package@v2` | 跑 `R CMD check`，并上传结果 | 核心 |

`r-lib/actions` 是 Posit（RStudio）维护的官方 R 专用 action，R 包的 CI 基本都用它。

`args: 'c("--no-manual", "--as-cran")'` 是传给 `R CMD check` 的参数：
- `--no-manual`：不生成 PDF 手册（省时间，CRAN 自己会生成）
- `--as-cran`：加上 CRAN 的那套额外检查

`error-on: '"error"'`：只有出现 ERROR 才把 job 判红（WARNING/NOTE 只记录不失败）。

---

## 5. 怎么改（你会用到的四种）

### ① 加一个平台

```yaml
        config:
          - {os: macos-latest,   r: 'release'}
+         - {os: macos-latest,   r: 'devel'}
```

### ② 加一条额外命令（比如跑覆盖率）

在最后一个 step 后面加：

```yaml
      - name: Coverage
        run: |
          install.packages("covr")
          covr::package_coverage()
        shell: Rscript {0}
```

### ③ 只在特定条件跑

```yaml
      - name: Upload check results
        if: failure()          # 只有失败时跑
        uses: actions/upload-artifact@v4
        with:
          name: check-results
          path: check/
```

### ④ 手动触发一次（不推代码）

仓库页面 → Actions → 左侧选 **R-CMD-check** → 右边 **Run workflow** 按钮 → 选分支 → Run。

（前提是 `on:` 里写了 `workflow_dispatch:`）

---

## 6. 怎么看结果

### 页面

```
Actions 标签
 └─ R-CMD-check #1
     ├─ ✅ windows-latest (release)      6.8 分钟
     ├─ ✅ ubuntu-latest (release)       6.0 分钟
     ├─ ✅ ubuntu-latest (oldrel-1)      5.7 分钟
     ├─ ⚪ macos-latest (release)        cancelled
     └─ ⏳ ubuntu-latest (devel)         进行中
```

点任意一行 → 展开每个 step 的日志。

### 判断一个 job 为什么红

1. 点那个红叉的 job
2. 左边步骤列表里，**红叉的那一步**就是要看的
3. 展开它的日志，**从下往上**找 `Error` / `ERROR`

R 包的 `R CMD check` 失败通常在最后一步 `check-r-package`，
日志最后会写：

```
── R CMD check results ────────────
1 ERROR
```

### 徽章

README 里那行：

```markdown
[![R-CMD-check](https://github.com/用户/仓库/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/用户/仓库/actions/workflows/R-CMD-check.yaml)
```

`badge.svg` 是这个 workflow 在**默认分支**上最近一次的结论。绿 / 红 / 灰 自动变。

---

## 7. 常见坑

| 现象 | 原因 | 解决 |
|---|---|---|
| 文件推上去了但 Actions 没反应 | 路径不对，或 YAML 语法错 | 确认 `.github/workflows/x.yaml`；在网页上看看有没有报 "Invalid workflow file" |
| 一直 `queued` 十几分钟 | 免费 runner 排队，macOS 尤其严重 | 等，或减少矩阵里的 macOS |
| macOS 显示 `cancelled` 且没有步骤 | 排队超时被自动取消 | 重跑一次；或从矩阵里去掉 macOS |
| `ubuntu devel` 特别慢 | R-devel 没有预编译包，依赖全从源码编 | 正常，20–40 分钟 |
| 缩进报错 | YAML 对缩进敏感，**只能用空格，不能用 Tab** | 用 2 空格对齐 |
| Windows 上脚本失败 | 换行符 CRLF / 路径反斜杠 | 用 `.R` 脚本而不是内联 shell |
| `permissions` 报 403 | 新仓库默认 GITHUB_TOKEN 权限是只读 | 我们已经显式写了 `contents: read`，够用 |

---

## 8. 从零写一个最小例子（学习用）

如果你想先试试水，建一个 `.github/workflows/hello.yaml`：

```yaml
name: hello
on: [push, workflow_dispatch]

jobs:
  say-hi:
    runs-on: ubuntu-latest
    steps:
      - uses: actions/checkout@v4
      - name: Show the files
        run: ls -la
      - name: Show R version
        uses: r-lib/actions/setup-r@v2
      - name: Run R
        run: Rscript -e 'cat("R is", R.version.string, "\n")'
```

推上去 → Actions 页面就能看到它跑。

熟悉之后，把 `steps` 一点点换成真正的 `check-r-package` 即可。

---

## 9. 本地能不能先验证 YAML

能，至少验证语法：

```r
yaml::read_yaml(".github/workflows/R-CMD-check.yaml")
```

不报错就说明括号、缩进没问题。**但语法对不代表逻辑对**——真正的验证只能推上去跑。

---

## 10. 参考

- 官方语法：<https://docs.github.com/actions>
- R 专用 action：<https://github.com/r-lib/actions>
- 别人怎么写：随便找一个 CRAN 包的仓库，看它的 `.github/workflows/`
  比如 `https://github.com/r-lib/actions/tree/v2/examples`

---

## 附：我们这条 workflow 的完整文件

见仓库里的 [`.github/workflows/R-CMD-check.yaml`](../.github/workflows/R-CMD-check.yaml)。
