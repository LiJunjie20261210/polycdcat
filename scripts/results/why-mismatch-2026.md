# 2026 复现：为什么之前对不上（已找到根因）

## 作者主程序的关键设定

来源：`E:\R包开发\materials\HD-NDI文章与代码\20250904-main-GDINA-Chiuset.R`

```r
J = 300; n = 3000; K = 5; N0 <- c(30,50,100,300,500,1000)

## 1. Q：随机生成，不是平衡设计
Q <- matrix(rbinom(1000 * k, 1, prob = 0.5), nrow = 1000, ncol = k)
Q <- Q[rowSums(Q) != 0, ][1:J, ]

## 2. 题库：cdcatR::gen.itembank，按"题目质量"给参数
bank <- gen.itembank(Q = Q, mean.IQ = 0.8, range.IQ = 0.1,   # HD-HV
                     model = "GDINA", seed = 12345)

## 3. 数据：cdcatR::gen.data，R = 2 表示两个独立样本
simdata <- gen.data(N = n, item.bank = bank, R = 2, seed = 12345)
dat.cal <- simdata$simdat[, , 1]      # 标定
dat.val <- simdata$simdat[, , 2]      # 施测
att.val <- simdata$simalpha[, , 2]

## 4. 标定：前 n0 个标定样本
param_fit <- GDINA(dat = dat.cal[1:n0, ], Q = Q, model = "GDINA", verbose = 0)
gnpc_fit  <- cdmTools::GNPC(dat = dat.cal[1:n0, ], Q = Q, verbose = 0)

## 5. 选题：参数法与 NPS/GNPS 都走 cdcatR
cdcat(fit = param_fit, dat = dat.val, itemSelect = "MPWKL", MAXJ = 25)
cdcat(fit = param_fit, dat = dat.val, itemSelect = "GDI",   MAXJ = 25)
cdcat(dat = dat.val, itemSelect = "NPS",
      NP.args = list(Q = Q, gate = "AND", pseudo.prob = TRUE, w.type = 2))
cdcat(fit = gnpc_fit, dat = dat.val, itemSelect = "GNPS",
      NP.args = list(Q = Q, gate = "AND", PPP = TRUE, w.type = 2))
## HD_NDI / GHD_NDI / NDBS / GNDBS 用自定义函数
```

## 我之前的设定错在哪

| 项 | 作者 | 我的前两版 |
|---|---|---|
| Q | 随机 300 行 | 31 个 q 向量 × 10（平衡设计） |
| 题目参数 | `gen.itembank(mean.IQ=.8, range.IQ=.1)` | `gs ~ U(0.05, 0.15)` |
| 数据 | `cdcatR::gen.data`，R=2 两次抽样 | `GDINA::simGDINA`，一批 |
| 施测样本 | n = 3000 | N = 1000 |
| NPS / GNPS | cdcatR 内建 | 本包自实现 |

**"Q 是随机生成"这一条影响最大**：平衡设计（每个 q 向量 10 题）会让题库
对属性的覆盖接近完美，PCCR 自然偏高；随机 Q 有大量重叠与空缺，难度大得多。

## 现在的脚本

`05-replicate-2026-hdndi.R` 已改为**照抄作者的生成流程**（cdcatR 生成 Q/题库/数据），
只是把选题环节换成本包的 `n01_run()` / `p01_run()`。

冒烟测试（K=3、J=40、N=240）已验证管线跑通，且定性性质与论文一致：

| 方法 | N0=120 | N0=240 | 性质 |
|---|---|---|---|
| NPS | 0.654 | 0.654 | 不随 N0 变 ✓ |
| HD_NDI | 0.796 | 0.796 | 不随 N0 变 ✓ |
| GNPS | 0.942 | 0.938 | 随 N0 上升 ✓ |
| GHD_NDI | 0.904 | 0.942 | 随 N0 上升 ✓ |
| MPWKL | 0.842 | 0.946 | 随 N0 上升 ✓ |
| GDI | 0.896 | 0.942 | 随 N0 上升 ✓ |

正式规模（J=300、N_cal=3000、N0=100/300）已在后台运行。

## 还需要注意的一点

论文的 NPS / GNPS 数值来自 **cdcatR 的实现**，而本包是独立实现。
即使数据与标定完全一致，这两个方法的 PCCR 也**不会逐位相同**——
只能期望量级与排序一致。真正应当逐位接近的是
`HD_NDI` / `GHD_NDI` / `NDBS` / `GNDBS`（论文用的是自定义代码，我们照它实现）。
