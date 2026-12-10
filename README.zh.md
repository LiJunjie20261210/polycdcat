# polycdcat（中文说明）

`polycdcat` 是一个**以多级评分为核心**的认知诊断计算机化自适应测验（CD-CAT）R 包。

包按"一个包、多个互不调用的模块"组织：

| 模块 | 前缀 | 记分 | 方法族 | 状态 |
|---|---|---|---|---|
| **多级 参数** | `ppoly_` | 多级 | 参数（Gao et al. 2019） | **核心** |
| **多级 非参数** | `npoly_` | 多级 | 非参数（顺序式 GNPED） | **核心** |
| 01 参数 | `p01_` | 0/1 | 参数 | 对比用 |
| 01 非参数 | `n01_` | 0/1 | 非参数 | 对比用 |

**任意两个模块之间互不调用**：不共享选题、估计、主循环、指标或终止规则。
唯一共享的是 `R/00-common.R` 里的五个小工具（`%||%`、`.cdcat_abort()`、
`.cdcat_pattern_key()`、`cdcat_patterns()`、`cdcat_pattern_id()`）。
加新模块只需新增自己的文件与测试，不动已有模块；`tools/check-modules.R`
按"前缀白名单"逐个检查，任何越界都报错。

## 安装

```r
# 从源码目录
install.packages("local::.", repos = NULL, type = "source")
# 或
pak::pkg_install("local::.")
```

只硬依赖 `GDINA`（取属性模式表、模拟作答）和 `stats`。

## 最小示例

```r
library(polycdcat)

# 外部参数：Q、模型、题目参数（来自标定或已知真值）
Q  <- p01_gen_Q(K = 4, J = 40, seed = 1)
gs <- cbind(g = runif(40, 0.05, 0.20), s = runif(40, 0.05, 0.20))

bank <- p01_gen_bank(Q, model = "DINA", gs.parm = gs)   # 用同一套参数建题库
d    <- p01_gen_data(Q, N = 100, model = "DINA", gs.parm = gs, seed = 2)

out <- p01_run(
  bank, d$dat,
  selection   = "PWKL",
  estimator   = "MAP",
  termination = p01_stop_fixed(10),
  truth       = d$attribute,
  seed        = 3
)
summary(out)
p01_indices(out)
```

> 生成数据只吃外部的 Q + 模型 + 参数，**不读题库**。现实顺序是
> 测数据 → 拟合参数 → 导入题库 → 跑 CD-CAT；`p01_gen_data()` 与
> `p01_gen_bank()` 吃同一份参数，因此真值题库与模拟数据一致。

## 方法

`p01_methods()` 是唯一的方法表，主循环、参数校验和文档都从它出发。

| 方法 | 族 | 说明 |
|---|---|---|
| `KL` | 参数 | KL 距离求和 |
| `PWKL` | 参数 | 后验加权 KL |
| `MPWKL` | 参数 | 对全部可能估计各算一次 PWKL 再加权 |
| `GDI` | 参数 | Kaplan 的方差型判别指数 |
| `MDGDI` `MLGDI` `MMGDI` `SWDGDI` `CP_SWDGDI` | 曝光 | 属性覆盖 + 曝光控制 |

终止规则：`p01_stop_fixed()`、`p01_stop_dual()`、`p01_stop_mdrm()`、
`p01_stop_drdsm()`、`p01_stop_ndbi()`、`p01_stop_minmax()`。

多级两个模块有各自的一套：`ppoly_methods()` / `ppoly_stop_fixed()` 等，
`npoly_methods()` / `npoly_stop_fixed()` 等。

## 几条硬约定

1. **KL 的方向**是 `KL(估计 || 模式)`（权重取估计、对数里取模式）。KL 不对称，
   方向反了选题排序会变。
2. **`W` 必须由研究者给定**：`p01_sel_swdgdi()` 和 `p01_sel_cp_swdgdi()` 要求长度
   等于属性数 K 的权重向量，`W = 1` 会被拒绝。
3. **数据由外部参数生成**：`p01_gen_data(Q, N, model, gs.parm = )`，不读题库；
   题库用同一套参数建（`p01_gen_bank()`），对应"测数据 → 拟合 → 导库"的现实顺序。
4. **TOR** 用近似式 `(J/L) * S_r^2 + L/J`；**卡方**按曝光率算，`rbar = L/J`。
   注意：G-DINA / A-CDM / LLM 只给 `gs.parm` 时，中间模式的参数由 GDINA 按
   `gs.args`（默认随机）生成，同一份 g/s 两次调用会得到不同的 `p1`；要可复现
   请传 `delta.parm` 或 `catprob.parm`。
5. **属性模式行序**：`cdcat_patterns(K)`，按掌握属性个数分组（K=3 时 000; 100,010,001;
   110,101,011; 111；K=2 时 00, 10, 01, 11）。与 `GDINA::attributepattern(K)` 一致，
   是全包约定。

## 开发

```r
# 文档
roxygen2::roxygenise(".")
# 测试
testthat::test_local(".")
# 模块隔离自检
source("tools/check-modules.R")
# 打包检查
# R CMD build . && R CMD check --as-cran polycdcat_0.5.0.tar.gz
```

## License

GPL-3.
