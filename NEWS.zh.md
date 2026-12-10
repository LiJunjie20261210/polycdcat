# cdcat 0.5.0（多级非参数模块 npoly；多级参数 ppoly 审查修订）

## 新增模块

**多级记分 × 非参数**（前缀 `npoly_`），以 seq-GNPED 为分类框架，
选题用 MD-NDI（Li, Zheng, Kang & Zeng, 2023）及其广义版 GMD-NDI。
与 p01 / n01 / ppoly 完全隔离，只共享 `R/00-common.R`。

## 命名约定（本版确立）

两个**正交**的维度，改名前后的对照：

| 维度 | 取值 | 含义 | 旧名 |
|---|---|---|---|
| `frame` | **`"ed"`** | 参照量 `IRP = Σ_h η^(c)`（整数） | `"md"` |
| `frame` | **`"ged"`** | 参照量 `esc = Σ_h η^(w)`（连续，需标定） | `"gmd"` |
| `level` | **`"score"`** | 先对 h 求和再比得分 | — |
| `level` | **`"category"`** | 逐 h 比类别响应（式 15 同层） | — |

- 旧值 `"md"` / `"gmd"` 已停用，传入会报 `'arg' should be one of "ed", "ged"`。
- `npoly_md()` 改名为 **`npoly_ed()`**；`R/npoly-select-md.R` 改名为
  `R/npoly-select-ed.R`；内部 `.npoly_md_score_scale()` 改为 `.npoly_ed_score_scale()`。
- 方法名 `MD_NDI` / `GMD_NDI` 不变（沿用论文）。

### 四种组合

| `frame` | `level` | 用途 |
|---|---|---|
| `ed` | `score` | MD-NDI（论文 2 的 MDD 分类） |
| `ed` | `category` | 式 (15) 的无标定版 |
| `ged` | `score` | **GMD-NDI 默认** |
| `ged` | `category` | **seq-GNPED 版** |

`ed` 下两层**恒等**；`ged` 下才有区别。

### 三件事同源

距离、权重、模式估计必须用同一个 `level`。
`npoly_run()` 用一个 `dist_level` 同时控制这三件事；
分类的参照另由 `estimate_frame`（`"auto"` / `"ed"` / `"ged"`）控制，
`"auto"` 在题库标定过时用 `ged`，否则用 `ed`。

## 主要功能

- `npoly_gen_Qc()`：类别级 Qc，`restricted = TRUE` 时各步**互不重叠且非空**
  （论文 Table 1 的形态）；`n_categories` 支持
  `c("1:50" = 2, "51:100" = 3)`、`c(2, 2, 3)`、`c("2" = 10, "3" = 20)` 三种写法。
- `npoly_gen_data()`：委托 `GDINA::simGDINA(sequential = TRUE)`，与 `ppoly_gen_data()`
  接口一致；`att.dist` 支持 uniform / higher.order / mvnorm / 外部 `attribute`。
- `npoly_bank()`：只需 Qc，`η^(c)`、`η^(d)`、`IRP`、坍缩类全部从 Qc 推出；
  `eta_w` 由 `npoly_calibrate()` 产生（`NULL` 表示未标定，GMD 不可用）。
- `npoly_calibrate()`：seq-GNPED 权重迭代（式 14–16），
  空坍缩类与零分母取 `ŵ = 1`，越界截断到 `[0, 1]`。
- 选题：`MD_NDI` / `GMD_NDI` / `RANDOM`；指标 `npoly_index()`、`npoly_ed()`。
- 终止：`npoly_stop_fixed/mdrm/drdsm/ndbi()`（NDBI 用方案 B：
  `p_j = Σ_c w_c·1{IRP_j(c) ≥ 1}`）。
- 配额 `quota`：定长测验里规定每类题各测几道，`sum(quota)` 必须等于定长。
- 主循环 `npoly_run()`：`estimate_frame` / `dist_level` / `quota` / `curve`。
- 指标 `npoly_indices()`（12 + K）、`npoly_precision_curve()`、`npoly_score_accuracy()`
  （分数精度与选题方法配套：MD → `IRP`，GMD → `esc`）。

## 开发期修掉的几处问题

1. **Qc 行序**：若输入矩阵的行序与类别号不一致，`η` 会按错的顺序累积。
   现在在校验里统一按 `(题目号, 类别号)` 排序。
2. **非整数 id**：题目号/类别号写成 1.5 也能通过校验，导致 `items` 与内部
   1..J 下标错位。已加整数校验。
3. **并列处理**：题量少时并列极多（L=10 时约 37%），固定取第一个会让估计
   **系统性偏低**（L=2 时平均掌握属性 1.03，真值 1.81）。默认改为随机断并列，
   `npoly_run(seed=)` 保证可复现。
4. **`est` 与曲线末点不一致**：主循环里重复调了一次 `npoly_estimate()`，
   随机断并列时会得到不同答案。已改为复用循环内最后一次的估计。
5. **配额与首题**：首题若落在配额未覆盖的类别，会报晦涩的维度错误；
   现在给出明确报错。

## 审查轮：ppoly / npoly 的修复（2026-12）

对两个多级模块做了逐文件审查：24 + 24 个导出函数、9 + 9 个源文件，
补了 2 000 余条断言之外的边界与一致性检查。以下按模块列出改动。

### ppoly（多级参数）

| 问题 | 后果 | 处理 |
|---|---|---|
| `first_item` 没有范围校验 | `J+5` 报 `subscript out of bounds`；`0` 报"长度不同" | 加 1..J 校验，与 npoly 同文案 |
| Qc 行序未排序 | IRP 按行序累积，行序颠倒会**静默算错** | 校验器统一按 `(题目, 步骤)` 排序 |
| `restricted` 只保证"不完全相同" | 允许同一题各步**共享属性**（14/20 题有重叠） | 改为**划分**：各步互不重叠且非空，步数上限由 `2^K−1` 收紧为 `K` |
| `n_categories` 只支持"题数"写法 | 与 npoly 不一致 | 补齐三种写法（向量 / `"1:50"` 范围 / 题数） |
| `ppoly_gen_data` 缺参数与返回字段 | 与 npoly 接口不一致 | 补 `higher.order.parm`、`mvnorm.parm`、`attribute`；返回加 `irp`、`p_step` |
| `ppoly_bank_from_parms` 内部 `set.seed(1)` | 悄悄重置调用者的随机流 | 新增 `.ppoly_preserve_seed()`，进出都还原 |
| `ppoly_run` 没有 `quota` | 与 npoly 不一致 | 补 `quota`（语义、校验、报错文案一致），`ppoly_index()` 同步加 `allowed` |
| `K` 与 Qc 属性列不符 | 抛 `subscript out of bounds` | 加一致性校验 |
| `probs` 传 data.frame | 抛 `default method not implemented for type 'list'` | 自动转矩阵；非数值给明确报错 |
| `over` 参数改了数值但名字恒为 `over_02` | 阈值 0.3 时仍叫 `over_02` | 阈值 0.2 保留 `over_02`，其余为 `over_XX` |
| `as.data.frame` 缺标签列 | 与 npoly 不一致 | 补 `selection`、`estimator` |
| 结果携带 `bank$fit` | 每次结果 411 KB | 结果里的副本去掉 `fit`（65 KB），原题库不受影响 |
| 单题 Qc 生成数据 | GDINA 内部丢维崩溃 | 加明确护栏 |

### npoly（多级非参数）

| 问题 | 后果 | 处理 |
|---|---|---|
| `eta_w` 不校验"坍缩类内恒定" | 手工传入违反模型的 `eta_w` 被静默接受，距离与选题失真 | 加校验：类内极差 > 1e-8 即报错，并指明题号、步号、所测属性 |
| 标定未收敛无提示 | `converged = FALSE` 只记录在 `$calibration` 里 | 未收敛时 `warning()`，提示加大 `max_iter` |
| `npoly_weights()` 接受 ±Inf | 返回 `NaN` | 改为报错 `d 不能含 ±Inf` |
| `quota` + 首题随机 | 首题类别不在配额里时，`quota_left[cl] <- ...` 把向量撑长，报 "replacement length" | 有配额时**首题只在配额覆盖的类别里抽** |
| 结果携带标定副产品 `weights` | 结果偏大 | 结果里的副本去掉 `weights`，原题库不受影响 |

### 两个模块现在的一致性

| 项 | 状态 |
|---|---|
| `n_categories` 三种写法 | 一致 |
| `restricted` = 划分（互不重叠 + 非空） | 一致 |
| `*_gen_data` 的签名、默认值、返回字段 | **逐字符、逐位一致** |
| 同参数同种子生成的数据 | 逐位相同 |
| 12 + K 指标的名字 | 一致 |
| `first_item` 校验 | 一致 |
| `quota` 语义与报错 | 一致 |
| `over` 命名规则 | 一致 |

### 验证

| 项 | 结果 |
|---|---|
| 单元测试 | 2 456 条（45 文件），0 失败 |
| 功能覆盖 `scripts/coverage-npoly.R` | 91 项，0 失败 |
| 全链路验收 `scripts/acceptance-npoly.R` | 57 项，0 失败 |
| 模块隔离 | 通过 |
| `R CMD check` | 0 ERROR，1 个非 ASCII 警告 |

### 新增文档

- `docs/npoly-使用前提.md`：三个门槛（数据模型 / `in_between` / `N0`）与决策流程。
- `docs/多级参数与非参数对比.md`：seq-GDINA 数据下 8 种方法 × 4 个条件的对照。
- `vignettes/npoly.Rmd`（10 节）、`docs/npoly-复现报告.md`、`12-多级非参数cdcat-开发总结.md`。
- `scripts/bank-quota-234.R`：2/3/4 类别各 1/3 的题库构造（默认用**拟合**参数建库）。


## 收尾轮：四个模块的接口统一与全局修正（2026-12）

接着上一轮审查，把 `p01` / `n01` 也过了一遍，并把四个模块的接口拉齐。
本轮改动**不改变任何随机结果**（除注明者），只补校验、补参数、修边界与提速。

### p01 / n01（0/1 记分）

| 问题 | 后果 | 处理 |
|---|---|---|
| `p01` 有 20 个导出函数没有 `@examples`（33 个里 60%） | 文档密度明显低于其余三个模块 | 全部补齐，33/33 有示例 |
| `p01_run` / `n01_run` 没有 `first_item` | 方法间对比时无法固定首题 | 新增参数；给定时**覆盖** `start` |
| `first_item` 与 `start = "Q"/"R"` 冲突 | 首题占掉 `t = 1` 的启动槽位，启动步数少 1、少瞄准一个属性 | 新增 `k_rule` 计数器，**只数规则选出的题**，K 个启动步不再减少 |
| `p01_run` 只能用 `args = list(R = ...)` 传启动矩阵 | 与 `n01_run(R = )` 两套写法 | `p01_run` 新增 `R =`，内部按「先 `R`、后 `args$R`」取值，旧写法仍可用 |
| `p01_indices` / `n01_indices` 没有 `over` 参数 | 超曝光阈值固定 0.2 | 新增 `over`；0.2 仍叫 `over_02`，其余为 `over_XX`（与多级模块一致） |
| 结果里只有 `elapsed` | 与多级模块的 `time` 不一致 | 同时给出 `time`，`elapsed` 保留 |
| `p01_run` 的参数顺序与多级模块不同 | 位置调用会把终止对象传给估计器 | 只在 `@section` 里给出警告，**不改顺序**（破坏性） |

### 四个模块的共同修正

| 问题 | 后果 | 处理 |
|---|---|---|
| `ppoly` / `npoly` 的 TOR 守卫写成「`N < 2` 或 `J < 2` 就返回 NA」 | `N = 1` 时错误返回 `NA`（其实 `var(er)` 只需 `J ≥ 2`） | 改为只判 `J < 2L` |
| `as.data.frame` 四模块列结构不一致 | `p01` 只有 4 列（`A1..AK + test_length`），`n01` 缺 `selection`/`estimator` | 统一为 13 列：`id, test_length, pattern, true_pattern, correct, est_A*, true_A*, selection, estimator`；`npoly` 多 `estimate_frame`/`dist_level` |
| `N = 1` 时 `attribute` 被转置 | GDINA 在单被试时把 `attribute` 降成向量，`as.matrix()` 得 `K × 1`，`run(truth = )` 报维度错 | 四个生成器统一补成 `1 × K` |
| `ppoly` / `npoly` 在 `N = 1` 生成数据直接崩 | GDINA 抽属性时 `att.Prob` 丢维 | 先按 2 个被试生成，再保留第 1 行 |
| `N = 1` 时 `test_length_sd = NA` | 与多级模块的 `0` 不一致 | 改为 `if (N > 1) sd else 0` |

### 性能：注册表缓存

四个模块的 `*_index()` 每选一题都会新建一次方法注册表 `data.frame`（约 0.39 ms）。
30 000 次选题就白花 12 秒。改为按模块缓存一份（`.p01_registry()` 等），
对外仍是每次返回新表。

| 模块 | 改前 | 改后 | 提升 |
|---|---|---|---|
| p01（J=300 N=1000 L=30） | 57.3 s | **27.6 s** | **2.07×** |
| n01 | 54.4 s | **22.8 s** | **2.39×** |
| ppoly | 27.2 s | **15.2 s** | **1.79×** |
| npoly | 59.1 s | **40.2 s** | **1.47×** |

### 验证

| 项 | 结果 |
|---|---|
| 单元测试 | **2 520 条（46 文件），0 失败** |
| 模块隔离 `tools/check-modules.R` | 通过 |
| `R CMD check` | 0 ERROR、0 NOTE、1 个非 ASCII 警告 |
| 大题库基准 | `scripts/perf-*`、J=300 K=6 N=1000 L=30，内存峰值 115 MB |

### 文档与公式修正

- `docs/n01-公式.md`：`HD_NDI` 的公式此前误写成平方，**实际是平均绝对偏差**；
  同时修正三处表格里未转义的竖线（`|eta_w|` → `abs(eta_w)`）。
  新增两条已知偏差：`HD_NDI` 口径、`n01_sel_gdwir()` 不传 `est` 时不可复现。
- `docs/poly-复现报告.md`：`ppoly_gen_Qc()` 的 restricted 口径改为**划分**后，
  §2.2、§4.1、§4.2、§5 的全部数字已按新口径重算（GDI 不再夺冠，MPWKL 8 个条件里 7 次第一）。
- `docs/多级参数与非参数对比.md`：新增 §4bis「边界条件：非参数什么时候真的赢」——
  记录 N=100/L=10 时 GMD_NDI 0.8500 > GDI 0.8300 的那一格，并说明为什么后来的
  更大题库实验没有重现（差别在 L=10 时的**总步数**：20 步 vs 39–50 步）。
- 新增 6 份论文 2 实验报告与对应脚本 `scripts/12`–`scripts/16`，
  见 `docs/论文2-*.md`；其中 `docs/论文2-总分精度汇总.md` 单独交代两个模块
  `*_score_accuracy()` 的口径差异（`npoly` 只算已作答题、`ppoly` 按全题库）。

# cdcat 0.4.0（多级参数模块 ppoly）

## 新增模块

**多级记分 × 参数型**（前缀 `ppoly_`），实现 Gao, Wang, Cai & Tu (2019,
*Journal of Classification*) 的 PCD-CAT 框架。与 p01 / n01 完全隔离，只共享
`R/00-common.R`。

- **`ppoly_gen_Qc()`**：类别级 Qc 矩阵（`(题目号, 步号, 属性…)` 共 K+2 列）。
  - `mode = "restricted"`：每步至少 1 个属性、**各步属性集合互不相同**
  - `mode = "unrestricted"`：从 restricted 取并集，各步相同
  - `p_attr` 控制属性入选概率（默认 0.2，外部可调）
  - `n_categories` 控制各类别的题目数量（默认全部 3 类）
- **参数必须从外部导入**（与 p01 的约定一致），三种形式选一种：
  `gs.parm`（`Σm_j × 2`，或长度 2 的向量）、`delta.parm`（每步 `2^Kj` 个）、
  `catprob.parm`（每步 `2^Kj` 个成功概率）。全部以**步**为单位，不是以题为单位。
- **`ppoly_gen_data()`**：用外部参数生成作答；**`ppoly_bank_from_parms()`**：
  用同一套参数直接建库，不拟合、不用数据。
- **`ppoly_make_parms()`**：便利函数，按"高/低质量"造一份 `catprob.parm`
  供模拟用（不是必须的）。
- **`ppoly_fit()`**：委托 `GDINA` 的 `sequential = TRUE` 拟合；
  概率张量存为 list（每题 `(m_j+1) × 2^K`），支持各题类别数不同。
- **五种选题方法**：`KL`、`PWKL`、`HKL`、`MPWKL`、`GDI`（共用同一个 KL 内核）。
- **三种估计器**：`MLE`（无解时报错）、`MAP`、`EAP`。
- **四条终止规则**：`fixed`、`mdrm`、`drdsm`、`ndbi`（阈值与 p01 一致）。
- **指标**：与 p01 相同的 **12 + K** 个，代码独立重写。

## 记录两处公式修正

1. **GDI 必须平方**。按论文式 (14) 的字面写法会恒等于 0（`Σ π_c (A_c−Ā) = 0`），
   原文说的是"成功概率的**方差**"，所以取平方偏差。
2. **MPWKL 的 log 分子用 `α_d`**（不是 `α̂`），否则退化成 KL。

## 其他

- `tools/check-modules.R` 的 `MODULES` 加入 `ppoly_`；`test-isolation.R` 同步。
- 新增 **245 条**断言（8 个测试文件 + 1 个手工夹具），全套 1 733 条。
- `docs/poly-公式.md`：10 节公式手册，含 6 条已知偏差与排查顺序。

# cdcat 0.3.0（01 非参数模块 n01 完成）

## 新增模块：n01（01 记分 × 非参数）

与 p01 完全隔离：`n01-*.R` 里不出现 `p01_` 符号，反之亦然；只共用 `00-common.R`。

### 已完成（N0–N2）

- **N0 骨架**：`R/n01-*.R` 共 14 个文件；`tools/check-modules.R` 重写为
  **多模块白名单**（`p01_` / `n01_` / `seqg_`），代码行与 roxygen 行受检、普通注释豁免。
- **N1 公式手册**：`docs/n01-公式.md`——12 条公式逐条标了论文出处与参考代码位置，
  并列出参考实现的 4 处偏差。
- **N2 数据 → 题库 → 标定**（与实践顺序一致）：
  1. **数据生成**：`n01_gen_Q(K, J)` 造 Q；`n01_gen_data(Q, N, model, gs.parm/...)`
     由**参数模型**生成作答数据，参数由外部给出，原样交给 `GDINA::simGDINA()`。
  2. **题库**：`n01_bank(Q)`——只需 Q，`irp` 由 Q 推出，此时是 NPC 框架；
     `n01_bank_details()`、`print.n01_bank`。
  3. **GNPC 标定**：`n01_gnpc_fit(dat_cal, Q, initiate = "AND")` 从标定样本算 `eta_w`，
     再 `n01_bank(Q, eta_w = ...)` 得到 GNPC 框架题库。`eta_w` 是**外部输入**，
     硬校验"维度 / 取值 / 只依赖所测属性"；不装 `cdmTools` 也能自己算好传进来。

- **N3 估计器**：`n01_distance()`（NPC 汉明 / GNPC 平方）、`n01_weights()`
  （归一化与未归一化两种）、`n01_estimate()`（`"npc"` / `"gnpc"` / `"boltzmann"`）。
- **N4 DWIR / GDWIR**：`D_W(j) = Σ_a d_w(a)·|r_j(α̂) − r_j(a)|`。
- **N5 NPS / GNPS**：NPS 找"能区分两个最可能模式"的题（0/1 判据）；
  GNPS 用 `eta_w` 的差异大小排序。
- **N6 NDBS / GNDBS**：`|E_w[irp] − 0.5|` 最小。
- **N7 HD_NDI / GHD_NDI**：`Var_w[r_j]` 最大。
  注意：NPC 框架下 `Var = p(1−p)`，所以 NDBS 与 HD_NDI 的排序**完全等价**（有测试）。
- **N8 终止**：`n01_stop_fixed/mdrm/drdsm/ndbi()` + `n01_shares()` + `n01_should_stop()`。
  `d_2nd` 按论文的归一化口径；`n01_stop_ndbi(0, tau)` 即纯 NDBI。
- **N9 启动**：`n01_startup_target()` / `n01_startup_score()`，random / Q / R。
- **N10 主循环**：`n01_methods()`（8 个方法、框架配对）、`n01_index()`、
  `n01_select()`、`n01_run()`、`print`/`summary`/`as.data.frame`。
- **N11 指标与曲线**：`n01_indices()`（与 p01 同名同义）、`n01_precision_curve()`。
- **N12 复现脚本**：`scripts/05-replicate-2026-hdndi.R`（K=5、J=300、L=25、
  N0 = 100/300、HD-HV g,s ~ U(0.05,0.15)、DINA/DINO）与
  `scripts/06-replicate-2021-gnps.R`。冒烟测试通过。

### 已知口径分歧（复现时排查用）

1. `d_2nd`：代码未归一化，本包按论文归一化。
2. GNPC 距离：参考 CD-CAT 代码用 `abs()`，本包按论文式 (6) 用平方。
3. **GNDBS 的分子**：已定为 `IRP`（2024 实现口径）。2026 论文写 `η^(w)`，按笔误处理。
4. **HD_NDI 用的是平均绝对偏差**（论文式 Σ w|η − η̄|），不是平方。
   0/1 的 `irp` 下它恒等于 `2p(1−p)`，因此与 `NDBS` 的排序等价（见 §1.3 的说明）。
### 修复与验证（n01）

- **修 bug**：`eta_w` 带列名时（`cdmTools` 的输出就有），`n01_distance()` 的结果会被
  染上名字，导致 `n01_shares()` 返回 `first.000` 这样的名字，`sh[["first"]]` 取不到值——
  **GNPC 框架下的四条终止规则全部失效**。已在 `.n01_check_eta_w()`、`n01_distance()`、
  `n01_weights()`、`n01_shares()` 四层都做了 `unname()`，并加了回归测试。
- **验证**：8 种选题 × 3 种启动（random / Q / R）= 24 个组合全部跑通；
  四条终止规则的题量随阈值单调变化；8 个方法都能配 MDRM / DRDSM / NDBI。
  新增 `tests/testthat/test-n01-combinations.R` 把这一矩阵钉住。
- **决定**：GNPC 统一用**平方**距离，GNDBS 也不例外。作者代码里 GNDBS 用 `abs()`，
  复现时 GNDBS 会偏高约 0.08——这是**已知偏差**，不修改。
### 收尾（n01）

- **版本**：0.2.0 → **0.3.0**（新增一个完整模块）。
- **`vignettes/n01.Rmd`**：八节，覆盖「数据 → 题库 → 标定 → 施测」整条流水线与两条已知偏差。
- **`n01_methods()`** 补回 `requires` 列（第一版全为空串），与计划 §4.7 一致。
- **`.n01_check_Q()`** 现在也 `unname()`：防止行名污染下游的 `rowSums/colSums`。
- **README** 模块表：n01 标为「0.3.0 已实现」。

# cdcat 0.2.0

## 结构

- 包被重新组织成"一个包、四个互不调用的模块"，本版只实现第一个：
  **01 记分 × 参数型**（`p01_` 前缀，题库类 `p01_bank`，结果类 `p01_result`，
  终止类 `p01_stop`）。
- 模块之间不共享选题、估计或主循环；唯一共享的是 `R/00-common.R`
  里的五个小工具：`%||%`、`.cdcat_abort()`、`.cdcat_pattern_key()`、
  `cdcat_patterns()`、`cdcat_pattern_id()`。
- 以后加 `n01`（非参数）、`ppoly` / `npoly`（多级），只需新增
  `R/n01-*.R`、`R/ppoly-*.R` 和对应测试，不动 `p01` 的文件。

## 01 参数模块提供什么

- **题库**：`p01_bank()` 校验 `Q`、`p1`（`J x 2^K`）与理想反应，并预计算
  对数与熵项；`p01_as_bank()` 从 GDINA 拟合或 `cdcatR::gen.itembank()` 导入。
- **估计**：`p01_update()` 更新后验，`p01_estimate()` 给 MAP / EAP / MLE。
- **选题**：`KL`、`PWKL`、`MPWKL`、`GDI`（方差型）、`MDGDI`、`MLGDI`、
  `MMGDI`、`SWDGDI`、`CP_SWDGDI`，外加 `random` 基线。
- **终止**：`p01_stop_fixed()`、`p01_stop_dual()`、`p01_stop_mdrm()`、
  `p01_stop_drdsm()`、`p01_stop_ndbi()`、`p01_stop_minmax()`。
- **启动**：`random` / `Q` / `R` 三条规则。
- **指标**：`p01_indices()` 给 PMR、AMR、逐属性 ACCR、曝光诊断、TOR 与卡方。
- **生成**：`p01_gen_Q()`、`p01_gen_bank()`、`p01_gen_data()`、
  `p01_gen_data_from_p1()`。

## 重要约定

- 属性模式的行序一律是 `GDINA::attributepattern(K)`（K=2 时是 00, 10, 01, 11），
  由 `cdcat_patterns()` 统一提供。
- KL 的方向是 `KL(估计 || 模式)`，权重取估计、对数里取模式。KL 不对称，
  方向反了选题排序会变。
- `SWDGDI` / `CP_SWDGDI` 的属性权重 `W` 必须由研究者给出（长度 = K），
  没有标量默认值；`devdir` 控制下限项是 `max(LB - c, 0)` 还是 `max(c - LB, 0)`。
- `TOR` 用近似式 `(J/L) * S_r^2 + L/J`；卡方按曝光率算，`rbar = L/J`。

## 生成数据的接口（重要变更）

现实顺序是：**测一批数据 -> 拟合出题目参数 -> 把参数导入题库 -> 跑 CD-CAT**。
因此"生成作答数据"不再读题库，而是由外部直接给出 Q、模型和参数。

- `p01_gen_data(Q, N, model, gs.parm =, delta.parm =, catprob.parm =,
  gs.args =, att.dist =, ..., seed =)`：唯一的数据生成入口。参数原样交给
  `GDINA::simGDINA()`，所以 DINA / DINO / G-DINA / A-CDM / LLM / R-RUM 以及
  三种参数形式都支持。返回 `dat`、`attribute` 和 GDINA 的 `fit`。
- `p01_gen_bank()` 吃**同一套**参数：先让 GDINA 把参数折成每题的模式概率，
  再铺到 `2^K` 个模式上构成 `p1`。数据与题库因此共享一份参数，但互不依赖。
- `p01_bank()` 不再保存 `gs`；`p01_gen_data()` 也不再接受题库。
- 删除 `p01_gen_data_from_p1()`：从题库反推作答数据与上述顺序相反。

迁移：

| 旧 | 新 |
|---|---|
| `p01_gen_bank(K = 3, J = 12, gs = c(0.15, 0.10))` | `p01_gen_bank(K = 3, J = 12, gs.parm = c(0.15, 0.10))` |
| `p01_gen_data(bank, N = 100)` | `p01_gen_data(Q, N = 100, gs.parm = gs)` |

另外更正一处文档错误：`GDINA::attributepattern(K)` 的行序是
**按掌握属性个数分组、组内字典序**（K=3 时 000; 100,010,001; 110,101,011; 111），
K=2 时才恰好是 00,10,01,11。之前写成"第一个属性变化最快"只在 K=2 成立。
## 新增：逐题判准率曲线

- `p01_run(..., curve = TRUE)`：主循环顺带记录"每做完一题，临时估计是否判对"，
  存在 `n_steps`、`hit_pattern`、`hit_attr` 三个字段里（默认开启；`curve = FALSE`
  可关掉以省内存）。
- `p01_precision_curve(out)`：返回 `p01_curve` 数据框，一行一个题量：
  `test_length`（已答题数）、`n_at_length`（做到该题量的人数）、`n_end`（恰好在第 k 题终止的人数）、
  `PMR`、`AMR`。
  - 定长：每个点都在全体被试上计算，`n_at_length` 恒等于 N。
  - 变长：第 j 个点只在至少做了 k 题的被试上计算，`n_at_length` 递减。不这样限定，
    尾部会被"早就判对、提前收工"的人系统性抬高。
- 定长测验的最后一行与 `p01_indices()` 的 `PMR` / `AMR` 严格相等（有测试钉住）。
