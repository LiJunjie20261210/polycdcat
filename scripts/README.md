# scripts/

按版本在**已安装的 `cdcat` 包**上运行的复现与验证脚本。

| 脚本 | 内容 | 大约用时 |
|---|---|---|
| `03-replicate-2021.R` | Li et al. (2021, Frontiers in Psychology) HD-unif 一格的六种方法 | ~2.5 分钟 |
| `04-replicate-2014.R` | Kaplan, de la Torre & Barrada (2015) 研究 1（DINA 四种题库质量 × 定长 10/20 + minmax） | ~7 分钟 |

## 数据流

两个脚本都遵循同一顺序，**生成作答数据不读题库**：

```
外部参数（论文口径的 pi*/r* 或 P(0)/P(1)）
   │
   ├─ 算出每题的模式概率 p1
   │
   ├─ p1 -> catprob.parm -> p01_gen_bank()   # 题库
   └─ p1 -> catprob.parm -> p01_gen_data()   # 作答数据（2014 脚本因要固定属性向量，
                                             #   直接用外部 p1 抽样，同样不经题库）
   │
   └─ p01_run() 跑条件 -> p01_indices() 汇总
```

脚本里都有 `stopifnot(all.equal(bank$p1, <外部 p1>))`：题库必须与外部参数完全一致，
否则说明某条路径偷用了别处的参数。

## 运行

```r
# 先装包（只需一次）
install.packages("E:/R包开发/cdcat", repos = NULL, type = "source")

# 然后
source("E:/R包开发/cdcat/scripts/03-replicate-2021.R")
source("E:/R包开发/cdcat/scripts/04-replicate-2014.R")
```

结果写在 `scripts/results/*.csv`。

## 与旧目录的关系

`cdcat01/` 是包的**原型**（独立源码 + 旧接口），其中的 `scripts/` 用的是旧接口，
已经被这里的脚本取代。做复现请用本目录。
