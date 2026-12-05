<div align="center">

<img src="docs/assets/logo.svg" width="96" alt="bio-rs logo">

<h1>bio-rs</h1>

<p><b>为生物学 Python 生态提供 Rust（PyO3）与线性复杂度加速</b><br>
逐位数值等价 · 334 个库系统分流 · 21 个库实测提速最高 629× · 第一性原理数学与物理推导</p>

<p>
  <a href="docs/LIBRARIES.md"><img alt="目录收录 334 个库" src="https://img.shields.io/badge/%E7%9B%AE%E5%BD%95-334%20%E4%B8%AA%E5%BA%93-0f766e?style=flat-square"></a>
  <a href="#各个库加速总览"><img alt="已加速 21 个包" src="https://img.shields.io/badge/%E5%B7%B2%E5%8A%A0%E9%80%9F-21%20%E4%B8%AA%E5%BA%93-ea580c?style=flat-square"></a>
  <a href="#架构与安全边界"><img alt="15 个 Rust Crate" src="https://img.shields.io/badge/Rust%20Crates-15-c2410c?style=flat-square"></a>
  <a href="docs/MATH_AND_PHYSICS.zh-CN.md"><img alt="IEEE-754 逐位一致" src="https://img.shields.io/badge/%E5%AF%B9%E6%8B%8D-IEEE--754%20%E9%80%90%E4%BD%8D%E4%B8%80%E8%87%B4-15803d?style=flat-square"></a>
  <img alt="Python 3.10 及以上" src="https://img.shields.io/badge/python-3.10%2B-2563eb?style=flat-square">
  <a href=".github/workflows/ci.yml"><img alt="CI 涵盖 Rust、数学与公式检查" src="https://img.shields.io/badge/CI-Rust%20%2B%20%E6%95%B0%E7%90%86%20%2B%20%E5%85%AC%E5%BC%8F%E6%A0%A1%E9%AA%8C-0d9488?style=flat-square"></a>
</p>

<p><a href="README.md">English</a> · <b>简体中文</b></p>

<p>
  <a href="#项目简介">项目简介</a> ·
  <a href="#快速开始">快速开始</a> ·
  <a href="#实测性能全景">性能基准</a> ·
  <a href="#数学与物理原理推导">数学与物理推导</a> ·
  <a href="#架构与安全边界">架构与目录</a> ·
  <a href="#各个库加速总览">库一览 (21 + 28)</a> ·
  <a href="#334-个生物库筛选漏斗">334 库分流</a> ·
  <a href="#逐库工程实现说明">工程细节</a> ·
  <a href="#测试校验与开源许可">测试与许可</a>
</p>

<img src="docs/assets/hero-preview.zh.svg" width="880" alt="bio-rs 总览：左侧为对数坐标实测逐位一致加速倍数前十，右侧为原位热补丁接口与核心数理不变量">

<sub>左图：来自 <code>bench/RESULTS.md</code> 的代表性逐位一致加速倍数（对数坐标，含 Rust/PyO3 内核与 <i>O</i>(<i>n</i>²) → <i>O</i>(<i>n</i>) 算法修复）；右图：零入侵 <code>install()</code> 补丁及经 <code>scripts/verify_math.py</code> 校验的第一性原理不变量。</sub>

</div>

---

## 项目简介

**`bio-rs`** 是 [chem-rs](https://github.com/FelixJiashengFu/chem-rs)、[thermokin-rs](https://github.com/FelixJiashengFu/thermokin-rs) 与 [sno-rs](https://github.com/FelixJiashengFu/sno-rs) 的生物学姊妹项目。它从一份系统梳理的 **334 个生物学 Python 库目录**（[`docs/LIBRARIES.md`](docs/LIBRARIES.md)、[`docs/ROADMAP.md`](docs/ROADMAP.md)）出发，对候选瓶颈逐一剖析，只把真正受限于纯 Python 循环或 $`O(n^2)`$ 算法退化的热点迁往 Rust（`PyO3` + `rayon`）或线性复杂度 Python 实现。

| 使用目的 | 入口 | 提供内容 |
|---|---|---|
| **原地加速现有生物学 Python 代码** | `from bio_rs import <lib>; <lib>.install()` | 16 个宽松许可模块的原位热补丁 + 高速数组新接口 |
| **合规加速 GPL-2.0 / GPL-3.0 库** | [`bio-rs-gpl`](gpl/) (`propy`) · [`bio-rs-gpl3`](gpl3/) (`baltic`, `peptides`, `toytree`, `treeswift`) | 独立纯 Python 适配包，仅调用主包通用内核 |
| **研读完整数学与物理推导** | [`docs/MATH_AND_PHYSICS.zh-CN.md`](docs/MATH_AND_PHYSICS.zh-CN.md) · [`scripts/verify_math.py`](scripts/verify_math.py) | 8 大主题完整证明 + 19 项自动化数值核验 |
| **检索 334 个生物库分级评估** | [`docs/LIBRARIES.md`](docs/LIBRARIES.md) · [`docs/ROADMAP.md`](docs/ROADMAP.md) | 完整 `R/A/B/C/D/E` 分级、6 个批次实测结论 |

三条核心工程准则：

1. **逐位等价对拍**：每个移植都必须在相同输入上与未修改上游库逐一对照——要求**浮点比特、返回顺序、异常类型及 RNG 内部状态完全一致**（[`verify_math.py`](scripts/verify_math.py)、[`tests/`](tests/)）。超出快速路径的边界输入自动透明回退上游原函数。
2. **基于实证的分流筛选**：对 49 个候选/A 级库完成了深度剖析：**21 个**获得显著提速（最高 **629×**），其余 **28 个**经实测确认瓶颈已在 C/C++/Cython/Numba/SciPy 中而刻意保持原样。
3. **严格的许可证与运行时隔离**：主 wheel 严格维持宽松许可；Copyleft 适配层独立置于 `gpl/` 与 `gpl3/`；混合封装通过运行时 SHA-256 AST 源码指纹、微自检与 `fork()` 安全 Rayon 池护航。

---

## 快速开始

```bash
pip install maturin
maturin develop --release        # 在仓库根目录编译安装 bio_rs._core
pip install -e gpl               # 可选 GPL-2.0 适配层（propy3）
pip install -e gpl3              # 可选 GPL-3.0 适配层（baltic, peptides, TreeSwift, toytree）
```

每个模块均提供 `install()` / `uninstall()` 就地替换上游函数，并提供零 Python 字典开销的新数组接口（`dendropy.patristic_matrix`、`pyliftover.LiftOver.lift_array`、`treeswift.distance_matrix_array`）：

```python
from bio_rs import (
    atomium, dendropy, dnachisel, eon, goatools, ihm, laptrack,
    modlamp, newick, obonet, phenograph, pyliftover, pyvcf, pyvolve, sigprofiler, vcfpy,
)

# 系统发育树与本体论解析
dendropy.install()                          # Rust 版 SES-MPD/MNTD 零模型 (217×)
taxa, D = dendropy.patristic_matrix(tree)   # 稠密进化距离矩阵新接口 (629×)
newick.install()                            # Rust 分词与子树拆分 (8.2×)
obonet.install()                            # 与 Python re 严格一致的 OBO 扫描器 (5.4×)

# 传染病动力学与分子进化
eon.install()                               # Rust 版 Gillespie_SIR / Gillespie_SIS (469×–470×)
pyvolve.install()                           # Rust 逐位点演化循环 + 精确 NumPy RNG (8.4×–14×)

# 多肽物理、基因组、单细胞与大分子结构
modlamp.install()                           # 自/互相关、螺旋轮 ARC 与等电点 pI (22×–112×)
goatools.install()                          # 误差界认证 Fisher 检验规划 + get_terms (1.5×–4.1×)
phenograph.install()                        # Rust 并行共享近邻 Jaccard 图构建 (8.9×–42×)
dnachisel.install()                         # 密码子匹配、发夹扫描与标准 k-mer (2.2×–6.2×)
laptrack.install()                          # 无 pandas 行循环的轨迹追踪与树表转换 (6.8×–20×)
atomium.install()                           # 线性时间球邻域查询，省去 N×N 矩阵 (10×–19×)
pyliftover.install()                        # 中心区间树 + 批量/数组坐标转换 (2.2×–19×)
sigprofiler.install()                       # 字典计数表生成 SBS/DBS/ID 矩阵 (5.7×)
ihm.install()                               # Rust mmCIF 循环表行格式化 (2.3×)
pyvcf.install(); vcfpy.install()            # Rust 解析样本列与基因型 (2.1×–3.4×)

# 独立分发的 Copyleft 适配包
from bio_rs_gpl import propy                # GPL-2.0：20×20 查表 PseAAC (50×)
from bio_rs_gpl3 import baltic, peptides, toytree, treeswift  # GPL-3.0
propy.install(); baltic.install(); peptides.install(); toytree.install()
leaves, D = treeswift.distance_matrix_array(tree)
```

---

## 实测性能全景

<div align="center">
<img src="docs/assets/benchmarks-speedup.zh.svg" width="900" alt="bio-rs 全部 21 个已加速库实测性能提升全景图">
</div>

使用 `python bench/run_benchmarks.py` 实测（3 轮交替测试取最优值，Python 3.13.18，NumPy 2.5.5，4 核 Linux x86-64 云虚拟机，Release 编译，2026-11-27）。完整原始输出见 [`bench/RESULTS.md`](bench/RESULTS.md)。

| 库 | 基准任务 | 上游耗时 | `bio-rs` | 加速倍数 |
|---|---|---|---|---|
| **pyliftover 0.4.1** | `convert_coordinate` × 200,000 次查询 | 1.17 s | 0.541 s | **2.2×** |
| | `convert_coordinates` 批量 × 200,000 *(新增)* | 1.33 s | 0.166 s | **8.0×** |
| | `lift_array` NumPy 数组最优命中 × 200,000 *(新增)* | 1.09 s | 0.0577 s | **18.9×** |
| **DendroPy 5.1.3** | `phylogenetic_distance_matrix`，1,500 物种（原样字典） | 8.28 s | 6.28 s | **1.3×** |
| | `patristic_matrix`，1,500 物种 *(新增)* | 8.73 s | 0.0139 s | **629.0×** |
| | SES-MPD 零模型，200 物种 × 3 群落 × 1,000 次重复 | 17.0 s | 0.0785 s | **216.7×** |
| **obonet 1.3** | `get_sections`（`read_obo` 底层），360,126 行 | 1.27 s | 0.234 s | **5.4×** |
| **newick 1.11** | `loads`，20,000 叶节点 | 0.622 s | 0.0758 s | **8.2×** |
| **vcfpy 0.14** | `Reader`，5,000 条记录 × 100 样本 | 2.72 s | 0.796 s | **3.4×** |
| **PyVCF3 1.0.4** | `vcf.Reader`，5,000 条记录 × 100 样本 | 2.11 s | 1.01 s | **2.1×** |
| **Pyvolve 1.1** | `Evolver`，50 物种 × 2,000 核苷酸位点 | 2.11 s | 0.148 s | **14.2×** |
| | `Evolver`，50 物种 × 300 密码子（`GY`, $`\omega=0.5`$） | 0.505 s | 0.0604 s | **8.4×** |
| **modlAMP 4.3.3** | `calculate_crosscorr(7)`，`pepcats`，3,000 条肽段 | 0.451 s | 0.0111 s | **40.7×** |
| | `calculate_crosscorr(7)`，`z5`（上游 4 核 joblib 并行） | 0.422 s | 0.0097 s | **43.3×** |
| | `calculate_autocorr(7)`，`z5`，3,000 条肽段 | 0.150 s | 0.0069 s | **21.6×** |
| | `calculate_arc()`，`peparc`，3,000 条肽段 | 0.700 s | 0.0143 s | **48.9×** |
| | `GlobalDescriptor.isoelectric_point()`，3,000 条肽段 | 0.306 s | 0.0027 s | **111.8×** |
| **PhenoGraph 1.5.7** | `jaccard_kernel`（`n_jobs=1`），20,000 细胞，$`k=30`$ | 4.33 s | 0.104 s | **41.7×** |
| | `parallel_jaccard_kernel`（默认多进程 Pool） | 1.28 s | 0.144 s | **8.9×** |
| **GOATOOLS 1.6.9** | `run_study`，2 万基因，4.455 万 GO ID，400 基因双侧 | 5.68 s | 1.85 s | **3.1×** |
| | `run_study`，400 基因，`alternative='greater'` | 1.75 s | 1.20 s | **1.5×** |
| | `run_study`，2,000 基因双侧检验 | 8.62 s | 2.08 s | **4.1×** |
| | `get_terms`，20,000 基因背景集合 | 1.69 s | 0.862 s | **2.0×** |
| **SigProfilerMG 1.6** | `SigProfilerMatrixGeneratorFunc`，10 样本 × 20 万变异 | 10.7 s | 1.88 s | **5.7×** |
| **DNA Chisel 3.2.16** | `optimize()`，3,000 密码子，`CodonOptimize` + `AvoidHairpins` | 19.3 s | 3.13 s | **6.2×** |
| | `optimize()`，3,000 密码子，`AvoidHairpins` | 3.87 s | 1.67 s | **2.3×** |
| | `optimize()`，3,000 密码子，`UniquifyAllKmers(10)` | 22.8 s | 10.3 s | **2.2×** |
| **LapTrack 0.17.1** | `predict_dataframe`，200 帧 × 150 细胞（28,513 检测点） | 14.2 s | 1.27 s | **11.2×** |
| | `predict`（仅坐标输入），同数据集 | 3.74 s | 0.548 s | **6.8×** |
| | `tree_to_dataframe`，同数据集 | 11.3 s | 0.568 s | **19.9×** |
| **atomium 1.0.11** | `Atom.nearby_atoms(8)` × 5 次，4,152 原子 | 0.360 s | 0.036 s | **10.0×** |
| | `Atom.nearby_atoms(8)` × 5 次，8,303 原子 | 1.46 s | 0.078 s | **18.7×** |
| **python-ihm 2.13** | `dumper.write` 写出 mmCIF，40,000 原子 | 0.777 s | 0.344 s | **2.3×** |
| **EoN 2.0** | `Gillespie_SIR`，10,000 节点 | 12.5 s | 0.0266 s | **468.7×** |
| | `Gillespie_SIS`，2,000 节点，`tmax=5` | 1.85 s | 0.0039 s | **470.4×** |
| **propy3 2.0.1** *(GPL-2)* | `GetALL`，500 残基蛋白 | 3.02 s | 0.0598 s | **50.4×** |
| **TreeSwift 1.1** *(GPL-3)* | `distance_matrix`（字典），2,000 叶节点 | 1.12 s | 0.491 s | **2.3×** |
| | `distance_matrix_array` *(新增)*，2,000 叶节点 | 1.05 s | 0.0245 s | **42.9×** |
| **toytree 3.0** *(GPL-3)* | `toytree.tree(newick)`，20,000 叶节点 | 63.2 s | 0.493 s | **128.3×** |
| **baltic 1.0** *(GPL-3)* | `make_tree`，20,000 叶节点 | 1.02 s | 0.169 s | **6.1×** |
| | `sort_branches`（布局），20,000 叶节点 | 1.82 s | 0.201 s | **9.1×** |
| **peptides 0.5** *(GPL-3)* | `Peptide.descriptors()`，300 条 × 300 残基肽段 | 0.952 s | 0.0235 s | **40.5×** |

---

## 数学与物理原理推导

> **完整专题推导全书**：[**`docs/MATH_AND_PHYSICS.zh-CN.md`**](docs/MATH_AND_PHYSICS.zh-CN.md) 给出了涵盖全部 8 个计算科学领域的逐行定理证明、物理守恒律推导与舍入误差分析，并由 [`scripts/verify_math.py`](scripts/verify_math.py) 执行 19 项自动数值复算。

<div align="center">
<img src="docs/assets/biophysics-derivation-plots.zh.svg" width="920" alt="三联科学计算验证图：多肽质子化静电滴定与涨落方差、α-螺旋轮循环群投影以及超几何分布对数凹性与认证安全带">
</div>

### 1. 传染病主方程、竞争风险与 256 层 Ziggurat（`br-eon`, `br-nprandom`）

设无向接触图 $`G=(V,E)`$ 上活跃感染节点为 $`\mathcal{I}`$、传播前沿边为 $`\mathcal{E}_{SI}=\{(u,v)\in E:\sigma_u=I,\sigma_v=S\}`$，总倾向率 $`\Lambda(\boldsymbol{\sigma})=\gamma\lvert\mathcal{I}\rvert+\tau\lvert\mathcal{E}_{SI}\rvert`$。求解无记忆生存微分方程 $`dS/d(\Delta t)=-\Lambda S`$ 直接导出事件等待时间、竞争风险分支概率以及配置模型基本再生数：

```math
\Delta t \sim \mathrm{Exp}\!\left(\frac{1}{\Lambda}\right), \qquad
\Pr(\text{康复}) = \frac{\gamma\lvert\mathcal{I}\rvert}{\Lambda}, \qquad
R_0^{\mathrm{SIR}} = \frac{\tau}{\tau + \gamma}\frac{\langle k^2\rangle - \langle k\rangle}{\langle k\rangle}.
```

`br-eon` 用 `ListDict` 实现 $`O(1)`$ 尾部交换删除，同时 `br-nprandom` 通过 **256 层指数 Ziggurat**（在 `ZIGGURAT_EXP_R = 7.69711747013105` 处精确满足 $`v=(r+1)e^{-r}`$）与 **Lemire 无除法边界整数采样** 直接推进 NumPy `bitgen_t` 状态，把整场模拟从 $`O(N^2\langle k\rangle)`$ 压降至 $`O(N\langle k\rangle)`$（**469×–470×**）。

### 2. 连续时间马尔可夫链分子进化与细致平衡（`br-pyvolve`）

沿枝长为 $`t`$ 的系统树分支，分子序列遵循 Kolmogorov 前向方程 $`\mathbf{P}(t)=\exp(\mathbf{Q}t)`$（按每单位枝长期望 1 次替换归一化：$`-\sum_i\pi_i Q_{ii}=1`$），时间可逆细致平衡 $`\pi_i Q_{ij}=\pi_j Q_{ji}`$ 保证相似矩阵 $`\mathbf{S}=\boldsymbol{\Pi}^{1/2}\mathbf{Q}\boldsymbol{\Pi}^{-1/2}`$ 实对称。`br-pyvolve` 严格保持自左向右累加顺序抽样 $`\min\{i : \sum_{j=0}^i P_{x_s,j}(t)\ge u\}`$（**8.4×–14.2×**）。

### 3. 多肽质子化涨落–耗散与 α-螺旋群 $`\mathbb{Z}_{18}`$（`br-modlamp`, `propy3`）

将多肽可解离基团视为遵循 `br-modlamp` CRC $`\mathrm{p}K_a`$ 参数的 Fermi–Dirac 巨正则质子位点，对净电荷 $`Q(\mathrm{pH})`$ 求导即得统计物理**涨落–耗散恒等式**：

```math
-\frac{dQ}{d\,\mathrm{pH}} \;=\; (\ln 10)\sum_g n_g\,p_g(\mathrm{pH})\bigl(1 - p_g(\mathrm{pH})\bigr) \;=\; (\ln 10)\,\mathrm{Var}(Q) \;>\; 0,
```

严格保证 $`Q(\mathrm{pH})`$ 单调递减与等电点 $`Q(\mathrm{pI})=0`$ 的存在唯一性（如 Magainin-2 游离端 $`\mathrm{pI}=10.69`$，酰胺化 $`\mathrm{pI}^*=11.16`$，**111.8×**）。在每圈 $`3.6`$ 残基（步进角 $`\Delta\theta=100^\circ`$、$`\gcd(100,360)=20^\circ`$）的 $`\alpha`$-螺旋轮上，求解同余方程 $`5r\equiv m\pmod{18}`$（利用模逆 $`5\cdot 11\equiv 1\pmod{18}`$）即导出 `br-modlamp::ORDER`（$`r\equiv 11m\pmod{18}`$，**48.9×**）。`bio-rs-gpl` 则将 `propy3` 的 PseAAC 因子分解为 $`20\times 20`$ 残基对查表（**50.4×**）。

### 4. 系统发育树度量几何与群落零模型（`br-dendropy`, `br-trees`, `toytree`, `baltic`）

在满足 Buneman 四点条件的树度量上，自底向上后序遍历按最低公共祖先对全部无序叶对实现不重不漏的划分 $`\sum_{k}\sum_{a<b}\lvert L(c_a)\rvert\lvert L(c_b)\rvert = \binom{\lvert L\rvert}{2}`$（`patristic_matrix` **629.0×**）；`br-dendropy::null_model` 以 `next[p[i]] = s[i]` 在 $`O(n)`$ 空间原地复合 $`S_n`$ 置换（**216.7×**）。纯 Python 线性化修复分别消除了 `toytree` 在 `repr(node)` 上的哈希碰撞退化（**128.3×**）与 `baltic` 的切片与布局二次循环（**6.1×–9.1×**）。

### 5. 超几何对数凹性与认证浮点误差界（`br-fisher`, `GOATOOLS`）

超几何分布相邻项比值 $`R(k)=\frac{(n_1-k)(n-k)}{(k+1)(n_2-n+k+1)}`$ 严格递减，证明了分布的严格对数凹性与闭式众数 $`k^*=\lfloor \frac{(n+1)(n_1+1)}{N+2}\rfloor`$。`br-fisher::Ladder` 沿对数比阶梯累加，并动态追踪 Higham 风格舍入误差界（$`u=2^{-52}`$）：

```math
e_j = e_{j-1} + u\bigl(1 + \lvert t_j\rvert\bigr) + u\,\lvert\hat{s}_j\rvert, \qquad
\lvert\hat{s}_j\rvert > 10^{-7} + 2\,e_j \;\implies\; \text{二分搜索零误判}.
```

`verify_math.py` 在 40,166 次对比中实测最大误差仅为理论界的 `0.3215` 倍，成功绕过 Boost `pmf` 探针并保持 p 值与 SciPy 逐位一致（`run_study` **4.1×**）。

### 6. 三维空间邻域、布朗最优传输与逐位算术（`atomium`, `LapTrack`, `PhenoGraph`, `br-core`）

- **三维球域查询 $`B_r(\mathbf{x}_0)`$（`atomium`，18.7×）**：用单点 `cdist(x0[None,:], X)[0]` 取代 `cdist(tile(x0,[N,1]), X)`，内存占用从 $`8N^2`$ 坍缩至 $`8N`$（$`N=41{,}520`$ 时从 `12.84 GiB` 降至 `324.4 KiB`）。
- **布朗运动 LAP（`LapTrack`，19.9×）** 与 **Steinhaus Jaccard 图（`PhenoGraph`，41.7×）**：最大化高斯扩散传播子联合似然严格等价于平方欧氏位移线性分配；有序邻接表双指针扫描在线性时间 $`O(k)`$ 统计共同近邻。
- **逐位算术内核（`br-core`）**：无分支 `PySum` 精确复现 CPython ≥ 3.12 的 Neumaier 补偿与 `int`/`float` 混合算术相变；`numpy_sum` 严格复现 NumPy 8 路成对树求和（$`O(u\log_2 n)`$ 误差）。

---

## 架构与安全边界

```mermaid
flowchart LR
    U["用户代码 · Python 调用<br/>bio_rs / bio_rs_gpl / bio_rs_gpl3"] --> G{"AST 源码指纹与<br/>自检守卫"}
    G -->|"校验通过且处于快速路径域"| R{"调度目标"}
    G -->|"边界输入或上游已被修改"| FB["透明安全回退<br/>执行原始上游函数"]
    R -->|"15 个 crates/br-* (宽松许可)"| RS["Rust PyO3 (_core)<br/>Fork 安全 Rayon + br-core 数值核"]
    R -->|"算法降阶 O(n²) → O(n)"| PY["线性时间纯 Python<br/>atomium · laptrack · sigprofiler"]
    R -->|"隔离的 Copyleft 适配层"| GPL["bio-rs-gpl (GPL-2) &amp; bio-rs-gpl3 (GPL-3)<br/>仅调用通用 br-core / br-trees 内核"]
```

| 路径 | 职责与内容 |
|---|---|
| [`crates/br-*`](crates/) | 15 个独立 Rust crate（`br-core` 共享数值核 + 14 个专用内核），各自保留上游宽松许可证 |
| [`python/`](python/) | PyO3 扩展 `bio_rs._core`（`abi3-py310`）、`fork()` 安全 Rayon 守卫（`par.rs`）与原位补丁模块 |
| [`gpl/`](gpl/) · [`gpl3/`](gpl3/) | 独立的 GPL-2.0（`bio-rs-gpl`）与 GPL-3.0（`bio-rs-gpl3`）纯 Python 适配包；主 wheel 永不导入 |
| [`scripts/`](scripts/) | [`gen_charts.py`](scripts/gen_charts.py)（双语 SVG 绘图）、[`verify_math.py`](scripts/verify_math.py)（19 项数值复算）、[`check_math.mjs`](scripts/check_math.mjs)（MathJax 公式检查） |
| [`tests/`](tests/) · [`bench/`](bench/) | 对照 21 个上游库的逐位一致性测试集 + 基准脚本与原始输出 [`RESULTS.md`](bench/RESULTS.md) |
| [`docs/`](docs/) · [`licenses/`](licenses/) | [`MATH_AND_PHYSICS.zh-CN.md`](docs/MATH_AND_PHYSICS.zh-CN.md)（+ 英文版）、[`LIBRARIES.md`](docs/LIBRARIES.md)、[`ROADMAP.md`](docs/ROADMAP.md) 与上游许可证全文 |

---

## 各个库加速总览

`bio-rs` 深度剖析的 49 个生物学库逐一说明如下；其余 285 个目录库的一句话介绍见 [`docs/LIBRARIES.md`](docs/LIBRARIES.md)。

### 已加速（21）

| 库 | 用途 | `bio-rs` 加速方案 | 加速倍数 |
|---|---|---|---|
| [pyliftover](https://pypi.org/project/pyliftover/) | 利用 UCSC liftOver 链文件在不同基因组版本间转换坐标；纯 Python。 | Rust：重建相同切分点的中心区间树与查询；新增批量与 NumPy 数组接口。 | **2.2–19×** |
| [DendroPy](https://pypi.org/project/DendroPy/) | 读写、模拟与分析系统发育树和群落系统发育（SES-MPD/MNTD）。 | Rust：SES-MPD / SES-MNTD 零模型；新增稠密 `patristic_matrix`。 | **1.3–629×** |
| [obonet](https://pypi.org/project/obonet/) | 将 OBO 格式本体（如基因本体 GO）解析为 NetworkX 图。 | Rust：完全等价于 Python `re` 的标签行扫描器（建图留给 NetworkX）。 | **5.4×** |
| [newick](https://pypi.org/project/newick/) | 读写 Newick 树格式（`python-newick`）。 | Rust：`loads` / `load` / `read` 的词法扫描与子树拆分。 | **8.2×** |
| [vcfpy](https://pypi.org/project/vcfpy/) | 纯 Python 读写 VCF（含 BGZF），字段保留普通 dict。 | Rust：多样本 `FORMAT` 值与基因型列解析。 | **3.4×** |
| [PyVCF3](https://pypi.org/project/PyVCF3/) | Python 3 维护分支 VCF 4.0/4.1 解析器（`import vcf`）。 | Rust：样本列解析（`Reader._parse_samples`）。 | **2.1×** |
| [Pyvolve](https://pypi.org/project/Pyvolve/) | 沿系统树按 CTMC 模拟核苷酸、氨基酸与密码子序列演化。 | Rust：每分支逐位点演化与精确 NumPy 随机数抽样循环。 | **8.4–14×** |
| [modlAMP](https://pypi.org/project/modlamp/) | 多肽/蛋白序列描述符、生成与 QSAR（源于抗菌肽研究）。 | Rust：自/互相关、螺旋轮 ARC 与等电点 pI 计算。 | **22–112×** |
| [PhenoGraph](https://pypi.org/project/PhenoGraph/) | 高维单细胞图聚类：k-NN 建图、Jaccard 加权与社区发现。 | Rust：排序行双指针统计共同近邻与 Jaccard 权重。 | **8.9–42×** |
| [GOATOOLS](https://pypi.org/project/goatools/) | 基因本体富集分析（Fisher 检验 + 多重校正）与 GO DAG 工具。 | Rust：认证误差界 Fisher 分支规划（SciPy 算最终 p 值）与 `get_terms`。 | **1.5–4.1×** |
| [SigProfilerMatrixGenerator](https://pypi.org/project/SigProfilerMatrixGenerator/) | 从突变文件构建 SBS、DBS、ID 突变特征计数矩阵。 | 纯 Python：以字典计数表替代 pandas `.at` 逐标量读写。 | **5.7×** |
| [DNA Chisel](https://pypi.org/project/dnachisel/) | 约束与目标驱动的 DNA 序列优化（密码子、发夹、GC、酶切位点）。 | Rust：密码子频率匹配、发夹扫描与双链标准 k-mer 提取。 | **2.2–6.2×** |
| [LapTrack](https://pypi.org/project/laptrack/) | 基于 LAP 框架跨帧追踪细胞或粒子（间隙闭合、分裂/合并）。 | 纯 Python：数组列表操作取代逐行 pandas 循环与 `tree_to_dataframe`。 | **6.8–20×** |
| [atomium](https://pypi.org/project/atomium/) | 读写 `.pdb`/`.cif`/`.mmtf` 大分子结构及空间邻域查询。 | 纯 Python：`atoms_in_sphere` 消除 $`N\times N`$ 距离矩阵分配。 | **10–19×** |
| [python-ihm](https://pypi.org/project/ihm/) | 读写整合建模（IHM）的 mmCIF 与 BinaryCIF 文件。 | Rust：在 `ihm.dumper.write` 中按列宽换行格式化整行 mmCIF。 | **2.3×** |
| [EoN](https://pypi.org/project/EoN/) | 在网络上模拟 SIR/SIS 传染病并求解 ODE 近似。 | Rust：`Gillespie_SIR` 与 `Gillespie_SIS` 的精密事件循环。 | **469–470×** |
| [propy3](https://pypi.org/project/propy3/) | 计算蛋白序列 PseAAC、自相关、CTD、QSO 描述符（`bio-rs-gpl`, GPL-2）。 | Rust：经 $`20\times 20`$ 残基对查表沿序列按 CPython `sum()` 求和。 | **50×** |
| [baltic](https://pypi.org/project/baltic/) | 解析并绘制带注释 BEAST MCC 系统发育树（`bio-rs-gpl3`, GPL-3）。 | 纯 Python：线性化修复 `make_tree` 切片与 `sort_branches` 布局。 | **6.1–9.1×** |
| [peptides.py](https://pypi.org/project/peptides/) | 计算氨基酸序列的 17 族 102 个理化描述符（`bio-rs-gpl3`, GPL-3）。 | Rust：单次调用按 NumPy 成对顺序求完 102 个标度均值。 | **40×** |
| [toytree](https://pypi.org/project/toytree/) | 解析、绘制与分析大型系统发育树（`bio-rs-gpl3`, GPL-3）。 | 纯 Python：字典改用 `id(node)` 替代冲突严重的 `hash(repr(node))`。 | **128×** |
| [TreeSwift](https://pypi.org/project/treeswift/) | 快速遍历与操作大型有根树（`bio-rs-gpl3`, GPL-3）。 | Rust：成对距离计算并新增稠密 NumPy `distance_matrix_array`。 | **2.3–43×** |

### 实测后保持原样（28）

<details>
<summary>展开全部 28 个实测留存库及其技术判据（均已由 C/C++/Cython/Numba/SciPy 主导或受对象模型限制）</summary>

| 库 | 用途 | 不重写原因 |
|---|---|---|
| [gfapy](https://pypi.org/project/gfapy/) | 解析、编辑和写出 GFA1/GFA2 序列图。 | 耗时在依赖动态 `__getattribute__` 的行对象创建上，Rust 解析无法绕开。 |
| [PhyKIT](https://pypi.org/project/phykit/) | 命令行系统发育基因组比对与树统计工具箱。 | 本身基于 NumPy，每条命令含启动均在 0.3 秒以内。 |
| [ETE Toolkit](https://pypi.org/project/ete3/) | 浏览、注释和可视化系统发育树。 | ETE 4 核心已是 Cython；ETE 3 已无法在 Python 3.13 导入。 |
| [pyfaidx](https://pypi.org/project/pyfaidx/) | 通过 samtools 兼容索引随机读取 FASTA 子序列。 | 本身足够快：建索引约 180 MB/s，随机读取约 10 µs。 |
| [screed](https://pypi.org/project/screed/) | 读取 FASTA/FASTQ 短读段（khmer 项目）。 | 本身足够快：每条 FASTQ 读段约 2.5 µs。 |
| [CAI](https://pypi.org/project/CAI/) | 计算密码子适应指数（Sharp & Li, 1987）。 | 每基因约 0.3 ms 集中在 SciPy `gmean` 包装层；逐位复现需模拟 NumPy SIMD `log`/`exp`。 |
| [Scrublet](https://pypi.org/project/scrublet/) | 单细胞 RNA-seq 双细胞检测。 | 时间主要消耗在 `annoy` 的 C++ 近邻搜索中。 |
| [Scanorama](https://pypi.org/project/scanorama/) | 跨数据集单细胞全景拼接整合。 | `annoy`（C++）、scikit-learn 与 NumPy 占主导；替换 `intervaltree` 整体仅快 1.17×。 |
| [BBKNN](https://pypi.org/project/bbknn/) | 构建批次平衡的 k 近邻图以消除批次效应。 | 时间完全消耗在 `annoy` 的 C++ 近邻搜索中。 |
| [Palantir](https://pypi.org/project/palantir/) | 沿分化轨迹推断伪时间与细胞命运概率。 | 已向量化完成：5,000 细胞仅耗时 1.2 秒。 |
| [CellTypist](https://pypi.org/project/celltypist/) | 用逻辑回归模型注释单细胞类型。 | 计算处于 scikit-learn、Numba 与 Scanpy 内核中。 |
| [gffpandas](https://pypi.org/project/gffpandas/) | 将 GFF3 注释表读入 pandas DataFrame。 | 时间由 pandas 主导：20 万行 GFF 仅耗时 0.2 秒。 |
| [PyDESeq2](https://pypi.org/project/pydeseq2/) | RNA-seq 计数差异表达分析（DESeq2 Python 实现）。 | 每基因约 6 ms 耗在 SciPy L-BFGS-B、LAPACK 与特殊函数上，自带 `n_cpus` 并行。 |
| [pydna](https://pypi.org/project/pydna/) | 双链 DNA 克隆、PCR、酶切与 Gibson 组装模拟。 | 底层依赖 C 扩展 `pydivsufsort` 与 Biopython 正则（5 片段组装 0.06 秒）。 |
| [DnaCauldron](https://pypi.org/project/dnacauldron/) | Golden Gate、Gibson 等 DNA 克隆组装模拟。 | 基于 Biopython 与 NetworkX，单次组装仅耗时 0.06 秒。 |
| [GoldenHinges](https://pypi.org/project/goldenhinges/) | 寻找 Golden Gate 多片段组装兼容粘性末端。 | 核心调用 Numberjack C++ 约束求解器。 |
| [geneblocks](https://pypi.org/project/geneblocks/) | 查找 DNA 序列间的共同与差异区块。 | `DiffBlocks` 与 `CommonBlocks` 调用外部 NCBI BLAST 程序。 |
| [genedom](https://pypi.org/project/genedom/) | 遗传元件标准驯化与合规 PDF 报告生成。 | 封装层调用 DNA Chisel（自动继承本库加速）加 weasyprint/fontTools 排版。 |
| [saboteurs](https://pypi.org/project/saboteurs/) | 从组装成败数据中定位"最薄弱环节"元件。 | 耗时在 SciPy L-BFGS-B 与 scikit-learn，逻辑分析 600 组仅 4 ms。 |
| [trackpy](https://pypi.org/project/trackpy/) | Crocker–Grier 粒子定位与轨迹链接。 | 已采用 Numba/SciPy：链接 6 万点仅需 0.27 秒。 |
| [Skan](https://pypi.org/project/skan/) | 细长网络状物体的骨架图像分支与长度分析。 | 核心已用 Numba 加速：3.8 万骨架像素耗时 0.06 秒。 |
| [Elephant](https://pypi.org/project/elephant/) | 神经电生理峰电位、LFP 与同步度分析。 | 统计、相关、集群检测与 Unitary Events 均在毫秒到亚秒级。 |
| [pingouin](https://pypi.org/project/pingouin/) | 基于 pandas 的方差分析、相关性与效应量统计。 | 每次调用 2–3 ms，仅用于围绕 SciPy 结果组装 pandas 表。 |
| [MedPy](https://pypi.org/project/MedPy/) | 高维医学影像指标与图割分割工具。 | 距离度量调用 SciPy（86 万体素 0.46 秒），图割为已编译扩展。 |
| [PeptideBuilder](https://pypi.org/project/PeptideBuilder/) | 按主/侧链二面角构造肽段三维构象。 | 80% 耗时在 Biopython `Vector.__pow__`（三次 `numpy.linalg.det`），无法跨 CPU 逐位复现 OpenBLAS LU 分解。 |
| [pdbeccdutils](https://pypi.org/project/pdbeccdutils/) | 解析处理 wwPDB 化学组分字典小分子。 | 每个 47 原子组分约 1.75 ms，瓶颈在 RDKit sanitize 与 gemmi。 |
| [DockQ](https://pypi.org/project/dockq/) | 大分子对接复合物界面质量评价指标。 | 界面分析已是 Cython + NumPy（两条 4,152 原子链 0.07 秒）。 |
| [pdb_numpy](https://pypi.org/project/pdb-numpy/) | 基于 NumPy 的 PDB/mmCIF 坐标读写编辑。 | 解析已是 Cython（41,520 原子 0.22 秒），且上游已弃用转推 `pdb_cpp`。 |

</details>

---

## 334 个生物库筛选漏斗

<div align="center">
<img src="docs/assets/catalog-funnel.zh.svg" width="900" alt="334 个生物学 Python 库全景分流筛选图">
</div>

在 [`docs/LIBRARIES.md`](docs/LIBRARIES.md) 收录的全部 **334** 个生物学 Python 库中，**16** 个上游已内置 Rust 核心（如 `sourmash`、`GSEApy`、`SnapATAC2`、`deepTools`、`seqfold`、`polars-bio`），**66** 个核心已编译（外加 5 个实测保留的已编译库），**92** 个受限于外部二进制或 NumPy/Numba，**40** 个属于深度学习/GPU 框架，**71** 个为网络客户端、工作流或薄封装。六批次逐库评审记录见 [`docs/ROADMAP.md`](docs/ROADMAP.md)。

---

## 逐库工程实现说明

<details>
<summary>系统发育树与本体论模块（DendroPy, newick, obonet, TreeSwift, toytree, baltic）</summary>

- **DendroPy**：按原样重填 `PhylogeneticDistanceMatrix` 字典因每次插入均须调用 Python 写的 `Taxon.__hash__`，整体上限为 1.3×；高倍加速来自新接口 `patristic_matrix()`（**629×**）和群落系统发育零模型 SES-MPD/MNTD（**217×**），复用上游 `rng.shuffle` 并精确复现 CPython ≥ 3.12 Neumaier `sum()`，计算结束后的随机数状态完全一致。
- **newick**：词法扫描、子树拆分与 `Node.__init__` 字段提取迁入 Rust；30 万条随机合法与畸形 Newick 字符串产出的树结构或报错与上游完全相同（**8.2×**）。
- **obonet**：手写状态机按 Python `re` 引擎的回溯搜索顺序与 `str.isspace()` 语义扫描标签行，在 46 万行随机输入上模糊测试零差异（**5.4×**）。
- **TreeSwift**（`bio-rs-gpl3`）：2,000 叶节点字典输出本身包含 400 万条键值对（2.3×），新增 NumPy 矩阵接口 `distance_matrix_array` 提速 **42.9×**。
- **toytree**（`bio-rs-gpl3`）：字典改用 `id(node)` 作键取代全相等的 `hash(repr(node))`，消除内部节点哈希链表退化（**128.3×**）。
- **baltic**（`bio-rs-gpl3`）：消除 `make_tree` 每步复制 `data[i:]` 子串与 `sort_branches` 布局二次扫描，在 300 棵含 BEAST 注释与折叠分支的随机树上坐标完全一致（**6.1×–9.1×**）。

</details>

<details>
<summary>传染病随机模拟与序列演化（EoN, Pyvolve）</summary>

- **EoN**：无权 `Gillespie_SIR` 与 `Gillespie_SIS` 在 Rust 内核中维护 `ListDict` 顺序，并通过 `br-nprandom` 直接从用户的 NumPy `Generator`（已验证 PCG64、MT19937、Philox、SFC64）按 Ziggurat 与 Lemire 算法抽样（**469×–470×**）。带权重及 `return_full_data=True` 仍交还 EoN。
- **Pyvolve**：默认 `algorithm=0` 下在 Rust 中完成 `Site` 复制与左向右累加概率抽样，序列结果、祖先状态、替换计数及随机数发生器状态在四种位生成器上均逐位一致（**8.4×–14.2×**）。

</details>

<details>
<summary>多肽物理与序列描述符（modlAMP, propy3, peptides.py）</summary>

- **modlAMP**：精确复现 CPython `sum()` 在 `int`/`float` 混合乘积上的算术相变（在 27 个内置标度与随机混合标度上测试，Python 3.11/3.13 均逐位一致，**21.6×–43.3×**）；`calculate_arc` 遍历 18 格螺旋轮（**48.9×**）；`isoelectric_point` 计数一次后按 `|charge| >= half` 等价复现 `round(charge, 3)` 符号二分（**111.8×**）。
- **propy3**（`bio-rs-gpl`）：对 $`20\times 20`$ 残基对预计算相关性矩阵后由 `br_core::lag_means` 求和（**50.4×**）。
- **peptides.py**（`bio-rs-gpl3`）：一次 Rust 调用按 NumPy 成对树顺序计算 17 族 102 项描述符均值（**40.5×**），若检测到运行后修改表则自动退回原生路径。

</details>

<details>
<summary>单细胞图聚类、富集检验与细胞追踪（PhenoGraph, GOATOOLS, LapTrack）</summary>

- **PhenoGraph**：排序近邻行并用双指针统计共享近邻，配合 `fork()` 安全线程池守卫保持图、聚类和模块度逐位一致（单核 **41.7×**，多进程默认 **8.9×**）。
- **GOATOOLS**：`br-fisher` 通过认证误差界对数比阶梯（$`\lvert s_j\rvert > 10^{-7}+2e_j`$）规划 SciPy 双侧 Fisher 分支与二分落点，并由 SciPy `hypergeom` 向量化计算尾部 p 值（已在 SciPy 1.14/1.16/1.18 实测，**3.1×–4.1×**）；`get_terms` 在 Rust 中按词条去重查表（**2.0×**）。
- **LapTrack**：以 NumPy 数组操作和单遍 `float32` 稀疏 COO 构造替代逐行 pandas 调用及 `tree_to_dataframe` 标量赋值（**6.8×–19.9×**，经 6 项刻意注入缺陷测试检验通过）。

</details>

<details>
<summary>基因组区间、变异解析、合成生物学与大分子结构（pyliftover, vcfpy, PyVCF3, SigProfilerMG, DNA Chisel, atomium, python-ihm）</summary>

- **pyliftover**：按相同切分中点与稳定排序重建中心区间树，保证多链重叠时的命中顺序逐项一致，并新增批量与数组接口（**2.2×–18.9×**）。
- **vcfpy &amp; PyVCF3**：在 Rust 中解析占多样本 VCF 总耗时约 80% 的样本列基因型，将含转义、`nan` 或非法格式的值交还上游以保留原有警告和报错（在 4,300 个随机 VCF 上对拍，**2.1×–3.4×**）。
- **SigProfilerMatrixGenerator**：分类循环内用字典表替换 pandas `.at` 标量读写并在异常处精确抛出相同 `KeyError`（**5.7×**）。
- **DNA Chisel**：将 `CodonOptimize(method="match_codon_usage")`、`AvoidHairpins` 与 `UniquifyAllKmers.localized` 迁入 Rust，同步保持 `np.random.shuffle` 随机状态推进（对 3.2.12–3.2.16 AST 指纹验证，**2.2×–6.2×**）。
- **atomium**：修复 `1.0.11` 中 `atoms_in_sphere` 的 `np.tile` 二次内存缺陷（**10.0×–18.7×**，41,520 原子单次省下 12.84 GiB）。
- **python-ihm**：在 Rust 中完成普通字符串、`repr`、`"%.3f"` / `"%.3g"`、80 列自动折行与 `;` 多行文本域输出，覆盖 2.0–2.13 三种变体并通过上游全部 835 项测试（整次写出 **2.3×**，行格式化 3.4×）。

</details>

---

## 测试、校验与开源许可

```bash
# 1. Rust 工作区单元测试（全部 15 个 br-* crate + PyO3 桥接）
cargo test --workspace

# 2. 数学与物理推导数值验证（19 项自动核验）
python scripts/verify_math.py

# 3. 全部 Markdown 文档 MathJax 语法与宽度校验
node scripts/check_math.mjs README.md README.zh-CN.md docs/MATH_AND_PHYSICS.md docs/MATH_AND_PHYSICS.zh-CN.md

# 4. 对照上游 Python 库的逐位一致性测试套件
pip install pytest pyliftover DendroPy obonet newick vcfpy PyVCF3 Pyvolve modlamp PhenoGraph goatools SigProfilerMatrixGenerator dnachisel laptrack atomium ihm EoN propy3 baltic peptides toytree treeswift
python -m pytest tests
```

- **主包许可证**：`MIT AND Apache-2.0 AND BSD-3-Clause AND BSD-2-Clause AND BSD-2-Clause-Patent AND PSF-2.0` —— 每个 `crates/br-*` 均完整保留各自上游许可与版权声明（见 [`THIRD_PARTY_NOTICES.md`](THIRD_PARTY_NOTICES.md) 与 [`licenses/`](licenses/)）。
- **独立 Copyleft 适配包**：[`bio-rs-gpl`](gpl/) 为 `GPL-2.0-only`，[`bio-rs-gpl3`](gpl3/) 为 `GPL-3.0-only`。
- **贡献者与姊妹项目**：[`CONTRIBUTORS.md`](CONTRIBUTORS.md) · [chem-rs](https://github.com/FelixJiashengFu/chem-rs) · [thermokin-rs](https://github.com/FelixJiashengFu/thermokin-rs) · [sno-rs](https://github.com/FelixJiashengFu/sno-rs)。
