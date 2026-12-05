# `bio-rs` 数学与物理原理推导全书

[English](MATH_AND_PHYSICS.md) · **简体中文** · [← 返回首页 README](../README.zh-CN.md)

`bio-rs` 的每一个内核都在替换高耗时纯 Python 循环的同时，要求输出相对于上游库保持**逐位相同的浮点值、完全一致的顺序、一致的报错类型以及完全同构的伪随机数生成器（PRNG）内部状态**。在随机模拟、分子进化、生物物理、系统发育树几何、统计假设检验与浮点算术中实现逐位等价，并非单纯的工程优化，而是直接建立在精确数学恒等式、物理守恒律与严格数值误差上界之上。

下文中涉及的全部数值结论均可由 [`scripts/verify_math.py`](../scripts/verify_math.py)（19 项自动化校验）独立复算，所有数学公式均经 [`scripts/check_math.mjs`](../scripts/check_math.mjs) 通过 MathJax 语法与渲染宽度校验。

---

## 目录

1. [传染病随机动力学与精确 Gillespie 算法（`br-eon`, `br-nprandom`）](#1-传染病随机动力学与精确-gillespie-算法br-eon-br-nprandom)
2. [连续时间马尔可夫链分子进化（`br-pyvolve`）](#2-连续时间马尔可夫链分子进化br-pyvolve)
3. [多肽静电统计物理与 α-螺旋轮群同构（`br-modlamp`, `propy3`, `peptides.py`）](#3-多肽静电统计物理与-α-螺旋轮群同构br-modlamp-propy3-peptidespy)
4. [系统发育树度量几何与群落零模型（`br-dendropy`, `br-trees`, `baltic`, `toytree`, `TreeSwift`）](#4-系统发育树度量几何与群落零模型br-dendropy-br-trees-baltic-toytree-treeswift)
5. [超几何分布对数凹性与认证浮点误差界（`br-fisher`）](#5-超几何分布对数凹性与认证浮点误差界br-fisher)
6. [单细胞高维流形、三维欧氏邻域与布朗运动最优传输（`br-phenograph`, `atomium`, `LapTrack`）](#6-单细胞高维流形三维欧氏邻域与布朗运动最优传输br-phenograph-atomium-laptrack)
7. [序列生物物理组合优化与中心区间树（`br-dnachisel`, `br-pyliftover`）](#7-序列生物物理组合优化与中心区间树br-dnachisel-br-pyliftover)
8. [逐位可复现的浮点数值分析（`br-core`, `br-modlamp`）](#8-逐位可复现的浮点数值分析br-core-br-modlamp)
9. [理论 ↔ 内核代码 ↔ 自动校验总对照表](#9-理论--内核代码--自动校验总对照表)

---

## 1. 传染病随机动力学与精确 Gillespie 算法（`br-eon`, `br-nprandom`）

### 1.1 接触网络上的化学/传染病主方程

设 $`G=(V,E)`$ 为具有 $`N = \lvert V\rvert`$ 个节点的无向接触网络，`br-eon` 将其存为对称压缩稀疏行（CSR）邻接表并配对存储反向边指针 `rev`。每个个体 $`u\in V`$ 处于离散马尔可夫态 $`\sigma_u(t)\in\{S,I,R\}`$（SIS 模型则为 $`\{S,I\}`$）。在每条感病–易感连边以速率 $`\tau > 0`$ 传播、每个感病节点以速率 $`\gamma > 0`$ 自发康复的泊松过程中，全网构型 $`\boldsymbol{\sigma}(t)`$ 的联合概率分布演化遵循连续时间**主方程（Master Equation）**：

```math
\begin{aligned}
\frac{d}{dt} P(\boldsymbol{\sigma}, t)
&= \sum_{u:\,\sigma_u=R} \gamma\, P(\boldsymbol{\sigma}^{u\leftarrow I}, t)
 + \sum_{(u,v)\in E:\,\sigma_u=I,\,\sigma_v=I} \tau\, P(\boldsymbol{\sigma}^{v\leftarrow S}, t) \\
&\quad - \Bigl(\gamma \lvert \mathcal{I}(\boldsymbol{\sigma})\rvert + \tau \lvert \mathcal{E}_{SI}(\boldsymbol{\sigma})\rvert\Bigr) P(\boldsymbol{\sigma}, t),
\end{aligned}
```

其中 $`\mathcal{I} = \{u\in V : \sigma_u = I\}`$ 为当前活跃感染节点集合，$`\mathcal{E}_{SI} = \{(u,v)\in E : \sigma_u = I,\; \sigma_v = S\}`$ 为所有活跃的 $`I \to S`$ 传播前沿有向边。

### 1.2 生存微分方程、竞争风险与精确指数等待时间

给定当前构型 $`\boldsymbol{\sigma}`$ 及其总倾向率（total propensity）

```math
\Lambda(\boldsymbol{\sigma}) \;=\; a_{\mathrm{rec}} + a_{\mathrm{inf}} \;=\; \gamma\,\lvert \mathcal{I}\rvert + \tau\,\lvert \mathcal{E}_{SI}\rvert,
```

下一次事件发生前的生存概率 $`S(\Delta t) = \Pr(T_{\text{next}} > \Delta t \mid \boldsymbol{\sigma})`$ 满足无记忆衰减常微分方程 $`dS/d(\Delta t) = -\Lambda(\boldsymbol{\sigma})\,S(\Delta t)`$（初值 $`S(0)=1`$），其精确解为指数分布：

```math
S(\Delta t) = e^{-\Lambda(\boldsymbol{\sigma})\Delta t}, \qquad
\Delta t \sim \mathrm{Exp}\!\left(\text{scale} = \frac{1}{\Lambda(\boldsymbol{\sigma})}\right).
```

在 $`t + \Delta t`$ 时刻发生跃迁的条件下，由 $`\lvert\mathcal{I}\rvert + \lvert\mathcal{E}_{SI}\rvert`$ 个独立泊松钟的竞争风险理论（Competing Risks），事件类型的精确分支概率为

```math
\Pr(\text{康复}) = \frac{\gamma\,\lvert\mathcal{I}\rvert}{\Lambda}, \qquad
\Pr(\text{传播}) = \frac{\tau\,\lvert\mathcal{E}_{SI}\rvert}{\Lambda},
```

随后在对应的活跃集合 $`\mathcal{I}`$ 或活跃前沿 $`\mathcal{E}_{SI}`$ 中等概率抽取一个对象。[`crates/br-eon/src/lib.rs`](../crates/br-eon/src/lib.rs) 通过连续数组与下标反查表构成的 `ListDict` 实现 $`O(1)`$ 尾部交换删除（swap-with-last），消除了上游 `EoN` 在每次事件中执行 `rng.choice(list)` 将整张列表转为 NumPy 数组的 $`O(\lvert\mathcal{I}\rvert + \lvert\mathcal{E}_{SI}\rvert)`$ 开销，从而将 $`N`$ 节点模拟总复杂度从 $`O(N^2\langle k\rangle)`$ 降至 $`O(N\langle k\rangle)`$（实测提速 **469×–470×**）。

### 1.3 粒子数守恒律与配置模型流行病阈值

在 SIR 模拟的每一步，状态更新增量满足精确离散守恒律 $`\Delta S + \Delta I + \Delta R = 0 \implies S(t_n)+I(t_n)+R(t_n) = N`$。在度分布为 $`p_k`$ 的无相关配置模型网络上，沿随机连边感染到的节点具有超额余度（excess degree）分布 $`q_{k-1} = k p_k / \langle k\rangle`$，其期望值为 $`\frac{\langle k^2\rangle - \langle k\rangle}{\langle k\rangle}`$。结合单条连边在感染者康复前的传播概率（边传递率）$`T = \tau / (\tau + \gamma)`$，基本再生数为

```math
R_0^{\mathrm{SIR}} \;=\; \frac{\tau}{\tau + \gamma}\,\frac{\langle k^2\rangle - \langle k\rangle}{\langle k\rangle}
\;\xrightarrow{\;\gamma \gg \tau\;}\;
\frac{\tau}{\gamma}\,\frac{\langle k^2\rangle - \langle k\rangle}{\langle k\rangle}.
```

对 Erdős–Rényi 泊松网络（$`\mathrm{Var}(k)=\langle k\rangle`$），上式化简为 $`R_0^{\mathrm{SIR}}=T\langle k\rangle`$；而对度分布服从幂律 $`p_k\propto k^{-\alpha}`$（$`2<\alpha\le 3`$）的无标度网络，二阶矩 $`\langle k^2\rangle`$ 随截断度 $`k_{\max}`$ 发散，导致临界阈值趋于零。对于一般邻接矩阵 $`\mathbf{A}`$ 上的 SIS 模型，平均场流行病阈值则由最大特征值决定：$`\tau\,\lambda_{\max}(\mathbf{A}) / \gamma > 1`$。

### 1.4 256 层指数 Ziggurat 与 Lemire 无偏整除采样（`br-nprandom`）

为了在不回调 Python 的前提下逐位同步推进 NumPy 的 `Generator` 状态，[`crates/br-nprandom`](../crates/br-nprandom/src/lib.rs) 直接读取底层 `bitgen_t` 比特流并严格复现 NumPy 两大采样内核：

1. **256 层指数 Ziggurat。** 对标准指数密度 $`f(x)=e^{-x}`$（$`x\ge 0`$），Marsaglia–Tsang 方法将曲线下面积切分为 $`256`$ 个面积相等的水平条带（面积均为 $`v`$），底层为矩形 $`[0, r]\times[0, e^{-r}]`$ 加上尾部 $`[r,\infty)`$ 的积分。等面积条件导出超越方程

```math
v \;=\; r e^{-r} + \int_r^\infty e^{-x}\,dx \;=\; (r + 1)e^{-r},
```

与自顶向下的层宽递推公式

```math
x_{i-1} \;=\; -\ln\!\left(e^{-x_i} + \frac{v}{x_i}\right), \qquad i = 255, 254, \dots, 1,
```

且底层总宽 $`x_0 = v / e^{-r} = r + 1`$。代码中 `ZIGGURAT_EXP_R = 7.69711747013105`，[`scripts/verify_math.py`](../scripts/verify_math.py) 第 3 项验证由该单一常数递推的全部 256 层边界与 `ziggurat.rs` 中的 `WE_DOUBLE`/`FE_DOUBLE` 硬编码表相对误差低于 $`10^{-13}`$。

2. **Lemire 无除法无偏边界整数采样。** 为从 $`w`$ 位无符号均匀整数 $`r \sim U\{0, 2^w - 1\}`$（$`w\in\{32,64\}`$）生成严格无偏的 $`U\{0, n-1\}`$ 并避开热点整数除法，`br-nprandom::integers` 计算 $`2w`$ 位乘积 $`m = r\cdot n = q\cdot 2^w + \ell`$，其中商 $`q=\lfloor rn/2^w\rfloor\in\{0,\dots,n-1\}`$，余数 $`\ell = (rn)\bmod 2^w`$。当且仅当 $`\ell < (2^w \bmod n)`$ 时拒绝重抽。由于乘 $`n`$ 将模空间步进映射到余数区间，接受域 $`[2^w\bmod n,\; 2^w)`$ 长度为 $`n\lfloor 2^w/n\rfloor`$，恰能被 $`n`$ 整除，每个输出桶的精确概率恒为 $`1/n`$。

---

## 2. 连续时间马尔可夫链分子进化（`br-pyvolve`）

### 2.1 Kolmogorov 前向方程与细致平衡谱对称性

在 `Pyvolve` 中，长度为 $`L`$ 的生物序列（核苷酸 $`\lvert\Sigma\rvert=4`$、氨基酸 $`\lvert\Sigma\rvert=20`$ 或有义密码子 $`\lvert\Sigma\rvert=61`$）沿枝长 $`t\ge 0`$ 的系统树分支按齐次连续时间马尔可夫链（CTMC）独立演化。设瞬时速率矩阵为 $`\mathbf{Q}\in\mathbb{R}^{K\times K}`$（非对角元 $`Q_{ij}\ge 0`$，对角元 $`Q_{ii}=-\sum_{j\neq i}Q_{ij}`$），转移概率矩阵满足 **Kolmogorov 前向微分方程**：

```math
\frac{d}{dt}\mathbf{P}(t) = \mathbf{P}(t)\mathbf{Q}, \qquad \mathbf{P}(0) = \mathbf{I} \quad\Longrightarrow\quad \mathbf{P}(t) = \exp(\mathbf{Q}t),
```

从而严格保持行随机性（$`\mathbf{P}(t)\mathbf{1}=\mathbf{1}`$）与 Chapman–Kolmogorov 半群律 $`\mathbf{P}(s+t)=\mathbf{P}(s)\mathbf{P}(t)`$。

时间可逆替代模型（HKY85、GTR、Goldman–Yang GY94）存在正平稳分布 $`\boldsymbol{\pi} > \mathbf{0}`$ 满足**细致平衡条件（Detailed Balance）**：

```math
\pi_i Q_{ij} = \pi_j Q_{ji} \qquad \Longleftrightarrow \qquad \mathbf{S} := \boldsymbol{\Pi}^{1/2}\mathbf{Q}\boldsymbol{\Pi}^{-1/2} = \mathbf{S}^\top,
```

其中 $`\boldsymbol{\Pi}=\mathrm{diag}(\boldsymbol{\pi})`$。实对称相似变换保证了全部特征值为实数 $`0 = \lambda_1 \ge \lambda_2 \ge \dots \ge \lambda_K`$。若按平衡替换率归一化

```math
-\sum_{i=1}^{K} \pi_i Q_{ii} = 1,
```

则枝长 $`t`$ 具有明确的物理量纲：每个位点的期望累计替换次数。在基准测试使用的 Goldman–Yang 密码子模型（$`\omega = 0.5`$）中，转换速率正比于 $`\kappa\pi_j`$，颠换速率正比于 $`\pi_j`$，非同义替换附加选择压力系数 $`\omega = \mathrm{dN}/\mathrm{dS}`$，而多核苷酸同时突变速率为零。

### 2.2 逆累积分布函数逐位点抽样与算术保序

每条分支只需在 Python 端计算一次矩阵指数 $`\mathbf{P}(t)`$；随后 [`crates/br-pyvolve/src/lib.rs`](../crates/br-pyvolve/src/lib.rs) 对每个位点 $`s`$ 执行与上游 `_generate_prob_from_unif` 完全一致的逐位抽样：从 `Generator` 抽取 $`u \sim U[0,1)`$，再严格从左到右累加行概率直至首次满足

```math
\sum_{j=0}^{i} P_{x_s,\, j}(t) \;\ge\; u.
```

严格保持左向右 IEEE-754 浮点加法顺序，使得诸如 `0.1 + 0.2 == 0.30000000000000004 >= 0.3` 等边界舍入情况在 Rust 与 Python 中触发完全一致的状态跳转与随机数消耗。

---

## 3. 多肽静电统计物理与 α-螺旋轮群同构（`br-modlamp`, `propy3`, `peptides.py`）

### 3.1 质子化巨正则系综与涨落–耗散定理（`br-modlamp`）

水溶液中给定 $`\mathrm{pH}`$ 下，多肽链上每个可解离基团 $`g`$ 构成一个二态巨正则质子结合位点（占有数 $`\nu_g \in \{0,1\}`$），质子化学势为 $`\mu_{\mathrm{H}^+}=-(\ln 10)\,k_B T\,\mathrm{pH}`$，结合自由能为 $`\Delta G_g^\circ=-(\ln 10)\,k_B T\,\mathrm{p}K_{a,g}`$。其 Fermi–Dirac 质子占据概率为

```math
p_g(\mathrm{pH}) \;=\; \frac{1}{1 + 10^{\mathrm{pH} - \mathrm{p}K_{a,g}}} \;=\; \frac{10^{\mathrm{p}K_{a,g} - \mathrm{pH}}}{1 + 10^{\mathrm{p}K_{a,g} - \mathrm{pH}}}.
```

碱性基团（N 端、K、R、H）在质子化时贡献 $`+1`$ 电荷（期望 $`+p_g`$），酸性基团（C 端、D、E、C、Y）在去质子化时贡献 $`-1`$ 电荷（期望 $`-(1-p_g)`$）。对残基计数 $`(1, n_{\mathrm{K}}, n_{\mathrm{R}}, n_{\mathrm{H}}, 1, n_{\mathrm{D}}, n_{\mathrm{E}}, n_{\mathrm{C}}, n_{\mathrm{Y}})`$ 求和即得 `br-modlamp::raw_charge`：

```math
Q(\mathrm{pH}) \;=\; \sum_{b \in \{\text{Nt,K,R,H}\}} n_b\,\frac{10^{\mathrm{p}K_{a,b} - \mathrm{pH}}}{1 + 10^{\mathrm{p}K_{a,b} - \mathrm{pH}}} \;-\; \sum_{a \in \{\text{Ct,D,E,C,Y}\}} n_a\,\frac{10^{\mathrm{pH} - \mathrm{p}K_{a,a}}}{1 + 10^{\mathrm{pH} - \mathrm{p}K_{a,a}}},
```

其 CRC 标准 $`\mathrm{p}K_a`$ 参数直接见于 [`crates/br-modlamp/src/lib.rs`](../crates/br-modlamp/src/lib.rs)：

| 基团 | `N 端` | `K` | `R` | `H` | `C 端`（游离 / 酰胺化） | `D` | `E` | `C` | `Y` |
|---|---|---|---|---|---|---|---|---|---|
| $`\mathrm{p}K_a`$ | `9.38` | `10.67` | `12.10` | `6.04` | `2.15` / `15.0` | `3.71` | `4.15` | `8.14` | `10.10` |

对 $`Q(\mathrm{pH})`$ 求导可立得统计物理中的**涨落–耗散恒等式**：滴定曲线负斜率（即缓冲容量）正比于微观质子化构型上的净电荷方差 $`\mathrm{Var}(Q)`$：

```math
-\frac{dQ}{d\,\mathrm{pH}} \;=\; (\ln 10)\sum_{g} n_g\, p_g(\mathrm{pH})\bigl(1 - p_g(\mathrm{pH})\bigr) \;=\; (\ln 10)\,\mathrm{Var}(Q) \;>\; 0.
```

严格正定的电荷涨落保证了 $`Q(\mathrm{pH})`$ 在全实轴上严格单调递减，从而**等电点 $`\mathrm{pI}`$（$`Q(\mathrm{pI})=0`$）存在且唯一**。在以 $`\mathrm{pH}=7.0`$ 为起点整数定界后，二分法最多仅需 $`\lceil\log_2(10^4)\rceil=14`$ 步即可收敛到误差 `0.0001` 以内；`br-modlamp` 只统计一次残基计数，并用等价阈 $`\lvert Q\rvert \ge \text{half}`$ 精确复现 `round(charge, 3)` 的符号判断，实测提速 **111.8×**。

### 3.2 α-螺旋轮与循环群 $`\mathbb{Z}_{18}`$ 模逆推导（`br-modlamp::arcs`）

标准理想 $`\alpha`$-螺旋每圈包含 $`3.6`$ 个氨基酸残基，因此相邻残基在横截面投影中的方位角增量为

```math
\Delta\theta \;=\; \frac{360^\circ}{3.6} \;=\; 100^\circ.
```

由于 $`\gcd(100, 360) = 20^\circ`$，投影角恰好落入 $`360^\circ / 20^\circ = 18`$ 个等距轮位构成的循环群 $`\mathbb{Z}_{18}`$ 中。第 $`r\in\{0,\dots,17\}`$ 号残基占据第 $`m \equiv 5r \pmod{18}`$ 个轮位（因 $`100^\circ / 20^\circ = 5`$）。由于 $`5 \times 11 = 55 \equiv 1 \pmod{18}`$，轮位顺序 $`m`$ 反解出的序列下标为

```math
r \;\equiv\; 11\,m \pmod{18}, \qquad m = 0, 1, \dots, 17,
```

展开即得 `[0, 11, 4, 15, 8, 1, 12, 5, 16, 9, 2, 13, 6, 17, 10, 3, 14, 7]`——与 [`crates/br-modlamp/src/lib.rs`](../crates/br-modlamp/src/lib.rs) 中硬编码的 `const ORDER: [usize; 18]` 逐元完全吻合。沿循环群 $`\mathbb{Z}_{18}`$ 扫描二值疏水标记连续为 `1` 的最长弧段（每格贡献 $`20^\circ`$），实测提速 **48.9×**。

### 3.3 序列自/互相关与 PseAAC $`20\times 20`$ 算子因子分解（`br-modlamp`, `propy3`, `peptides.py`）

将序列 $`(a_0,\dots,a_{L-1})`$ 映射为 $`d`$ 维物化标度矩阵 $`M_{p,\alpha}`$ 后，间距 $`\delta`$ 的自相关与互相关描述符本质上是一维链上的两点空间关联函数：

```math
C_{\alpha\beta}(\delta) \;=\; \frac{1}{L - \delta}\sum_{p=0}^{L - 1 - \delta} M_{p,\alpha}\, M_{p + \delta, \beta}, \qquad 0 \le \alpha \le \beta < d.
```

同理，`propy3` 的伪氨基酸组成（PseAAC）沿序列累加二元残基对相关函数 $`\Theta(R_p, R_{p+\delta})`$。由于 $`\Theta`$ 仅依赖两个残基的身份 $`(R_p, R_{p+\delta}) \in \Sigma^{2}`$（$`\lvert\Sigma\rvert=20`$），[`gpl/bio_rs_gpl/propy.py`](../gpl/bio_rs_gpl/propy.py) 先用 `propy` 自身函数算好完整的 $`20\times 20 = 400`$ 查找表 $`\mathbf{T}`$，再交由 `br_core::lag_means` 沿序列按 CPython `sum()` 算术求和，将复杂度从 $`O(L\cdot C_{\mathrm{norm}})`$ 降至 $`O(400\,C_{\mathrm{norm}}+L)`$（实测提速 **50.4×**）。

---

## 4. 系统发育树度量几何与群落零模型（`br-dendropy`, `br-trees`, `baltic`, `toytree`, `TreeSwift`）

### 4.1 树加性度量与 Buneman 四点条件

在非负边长 $`w(e)\ge 0`$ 的有根系统发育树 $`T=(V,E,w)`$ 上，任意两叶节点 $`u,v\in L`$ 间的祖先距离（patristic distance）等于穿过最低公共祖先 $`\mathrm{LCA}(u,v)`$ 的唯一路径和：

```math
d(u, v) \;=\; d_r(u) + d_r(v) - 2\, d_r\!\bigl(\mathrm{LCA}(u, v)\bigr),
```

其中 $`d_r(x)`$ 为根到节点 $`x`$ 的累计路径长。由此直接推出树度量的**Buneman 四点条件**：对任意四个叶节点 $`\{a,b,c,d\}`$，三组对角距离和 $`\{d(a,b)+d(c,d),\; d(a,c)+d(b,d),\; d(a,d)+d(b,c)\}`$ 中最大的两项必定严格相等。

### 4.2 后序遍历 LCA 精确划分证明

[`crates/br-trees/src/lib.rs`](../crates/br-trees/src/lib.rs) 与 [`crates/br-dendropy/src/lib.rs`](../crates/br-dendropy/src/lib.rs) 在自底向上的后序遍历中维护各子树叶集合 $`L(c)`$ 及自下而上的累计枝长 $`d_c(u)`$。当访问拥有序子节点 $`c_0,\dots,c_{m-1}`$ 的内节点 $`k`$ 时，任意一对满足 $`a < b`$ 的不同子枝叶对 $`(u,v)\in L(c_a)\times L(c_b)`$ 恰好以 $`k`$ 为最低公共祖先，其精确距离为 $`d(u,v) = \bigl(d_{c_a}(u)+w(c_a)\bigr)+\bigl(d_{c_b}(v)+w(c_b)\bigr)`$。由于无序叶对的 LCA 唯一，遍历访问全部叶对**不重不漏**：

```math
\sum_{k \in V_{\text{int}}} \sum_{0 \le a < b < \deg(k)} \lvert L(c_a)\rvert\,\lvert L(c_b)\rvert \;=\; \binom{\lvert L\rvert}{2},
```

并保持与 DendroPy 完全一致的浮点加法结合括号 `((p1 + e1) + p2) + e2`。用连续稠密矩阵代替两层 Python `Taxon` 哈希字典后，1,500 物种的 `dendropy.patristic_matrix` 提速 **629.0×**（`8.73 s → 13.9 ms`）。

### 4.3 群落系统发育零模型与置换群复合（`br-dendropy`）

对叶距离矩阵为 $`D`$ 的群落物种集合 $`C\subseteq L`$，Webb 平均成对距离（**MPD**）与平均最近分类单元距离（**MNTD**）定义为

```math
\mathrm{MPD}(C) = \frac{1}{\lvert\mathcal{P}_C\rvert} \sum_{(u,v)\in \mathcal{P}_C} \frac{D_{uv}}{\nu}, \qquad
\mathrm{MNTD}(C) = \frac{1}{\lvert C\rvert} \sum_{u \in C} \min_{v \in C \setminus \{u\}} \frac{D_{uv}}{\nu}.
```

标准化效应大小零模型（SES-MPD/MNTD，即 NRI/NTI）需执行 $`R=1{,}000`$ 轮连续的 `shuffle_taxa` 置换 $`\pi_1,\dots,\pi_R\in S_n`$。`br-dendropy::null_model` 不在内存中反复重排整张 $`n\times n`$ 矩阵，而是通过 `next[p[i]] = s[i]` 维护单条 $`O(n)`$ 置换群复合元素 $`\sigma^{(t)} = \pi_t\circ\sigma^{(t-1)}`$，原地读取 $`D_{\sigma^{(t)}(a),\,\sigma^{(t)}(b)}`$，实现 **216.7×** 提速且统计量与 RNG 状态完全一致。

### 4.4 纯 Python 二次退化的线性化修复（`toytree`, `baltic`）

- **`toytree.tree`（128.3×）**：上游 `ToyTree._update` 用 `Node` 作字典键，而 `Node.__hash__` 返回 `hash(repr(node))`；未编号内节点全部返回 `<Node()>` 导致全部内节点退化到同一个哈希桶（$`O(n^2)`$）。改用 `id(node)` 作键立即恢复 $`O(1)`$ 哈希（2 万叶解析从 `63.2 s` 降至 `0.493 s`）。
- **`baltic`（6.1×–9.1×）**：修复了 `make_tree` 对 `data[i:]` 反复切片拷贝及 `sort_branches` 中 `sum(skips[i:])` 与按层全树扫描造成的双重 $`O(n^2)`$ 退化。

---

## 5. 超几何分布对数凹性与认证浮点误差界（`br-fisher`）

### 5.1 相邻项精确比值、严格对数凹性与单峰众数公式

对行和 $`n_1=a+b`$、补集 $`n_2=c+d`$、列和 $`n=a+c`$、总样本数 $`N=n_1+n_2`$ 的 $`2\times 2`$ 列联表 $`\bigl[\begin{smallmatrix} a & b \\ c & d \end{smallmatrix}\bigr]`$，超几何分布质量函数为

```math
P(X = k) \;=\; \frac{\binom{n_1}{k}\binom{n_2}{n - k}}{\binom{N}{n}}.
```

相邻支撑点的比值具有纯有理闭合形式：

```math
R(k) \;:=\; \frac{P(X = k + 1)}{P(X = k)} \;=\; \frac{(n_1 - k)(n - k)}{(k + 1)(n_2 - n + k + 1)}.
```

分子关于 $`k`$ 严格递减而分母关于 $`k`$ 严格递增，故 $`R(k)`$ 严格单调递减，即超几何分布满足**严格对数凹性**：

```math
\frac{P(X = k+1)}{P(X = k)} < \frac{P(X = k)}{P(X = k-1)} \quad\Longleftrightarrow\quad P(X = k)^2 > P(X = k-1)\,P(X = k+1).
```

解不等式 $`R(k) \ge 1`$ 时，二次项 $`k^2`$ 精确相消，直接给出单峰众数的闭式整数公式：

```math
k \;\le\; \frac{(n + 1)(n_1 + 1)}{N + 2} - 1 \quad\Longrightarrow\quad k^* \;=\; \left\lfloor \frac{(n + 1)(n_1 + 1)}{N + 2} \right\rfloor.
```

### 5.2 Higham 风格动态舍入误差上界（`br-fisher::Ladder`）

SciPy 双侧 Fisher 检验将绝大部分算力耗在调用 Boost 超几何 `pmf` 探测众数、端点与二分搜索中点上，而这些值**唯一用途**仅是与 `pexact * (1 + 1e-14)` 比较大小。[`crates/br-fisher/src/lib.rs`](../crates/br-fisher/src/lib.rs) 从观测计数 $`a`$ 出发累积精确对数比值阶梯：

```math
s_j \;=\; \sum_{m=1}^{j} (\pm t_m), \qquad t_m \;=\; \ln\!\left(\frac{(n_1 - k_m)(n - k_m)}{(k_m + 1)(n_2 - n + k_m + 1)}\right).
```

限定 $`N \le \text{MAX\_TOTAL} = 2^{26}`$ 保证了每步整数乘积 $`(n_1-k)(n-k) < 2^{52}`$ 在 IEEE-754 双精度浮点中**零舍入精确表示**。记单位舍入误差 $`u = 2^{-52}`$（`f64::EPSILON`），递推累计误差上界

```math
e_0 = 0, \qquad e_j \;=\; e_{j-1} + u\bigl(1 + \lvert t_j\rvert\bigr) + u\,\lvert \hat{s}_j\rvert
```

对真实对数比与浮点累加值之差提供严格保证 $`\lvert \hat{s}_j - s_j^{\mathrm{exact}}\rvert \le e_j`$。**认证定理**：只要 `Ladder::cmp` 判定 $`\lvert \hat{s}_j\rvert > 10^{-7} + 2\,e_j`$（超出 Boost 与精确值间约 $`10^{-10}`$ 差异 1,000 倍以上），即可在保证**二分搜索零误判**的前提下绕过全部中间 `pmf` 调用；落在安全带内或 $`P(a)<10^{-290}`$ 的表则安全交还 `fisher_exact` 处理。

---

## 6. 单细胞高维流形、三维欧氏邻域与布朗运动最优传输（`br-phenograph`, `atomium`, `LapTrack`）

### 6.1 PhenoGraph Jaccard 核与 Steinhaus 度量（`br-phenograph`）

在高维单细胞表达空间中，欧氏距离易受维度灾难与中心枢纽点（hubness）效应失真。PhenoGraph 先构建每细胞 $`k`$ 近邻集合 $`N_k(i)`$（$`\lvert N_k(i)\rvert = k`$），再以共享近邻的 **Jaccard 相似系数** 赋予图边权：

```math
w_{ij} \;=\; \frac{\lvert N_k(i) \cap N_k(j)\rvert}{\lvert N_k(i) \cup N_k(j)\rvert} \;=\; \frac{s_{ij}}{2k - s_{ij}}, \qquad s_{ij} := \lvert N_k(i) \cap N_k(j)\rvert.
```

其补距离 $`d_J(A,B)=1-w(A,B)`$ 即为严格满足三角不等式 $`d_J(A,C)\le d_J(A,B)+d_J(B,C)`$ 的 **Steinhaus 度量**。[`crates/br-phenograph`](../crates/br-phenograph/src/lib.rs) 预排序近邻行并用双指针在线性时间 $`O(k)`$ 内计数 $`s_{ij}`$，避免 `multiprocessing` 进程间矩阵拷贝，单核提速 **41.7×**。

### 6.2 三维球域邻近查询的内存坍缩（`atomium`）

对大分子结构三维球邻域 $`B_r(\mathbf{x}_0) = \{a_i \in \mathbb{R}^3 : \lVert \mathbf{x}_i - \mathbf{x}_0\rVert_2 \le r\}`$，上游 `atomium 1.0.11` 构造了 $`N\times 3`$ 复制矩阵 `np.tile(x0, [N, 1])` 并计算完整的 $`N\times N`$ 距离矩阵后只取第 0 行。改为单查询点 `cdist(x0[None, :], X)[0]` 执行完全相同的成对内层循环，并将时空复杂度同降 $`N`$ 倍：

```math
\text{内存占用：} 8N^2 \;\longrightarrow\; 8N \qquad (N=41{,}520:\; 12.84\text{ GiB} \;\longrightarrow\; 324.4\text{ KiB}).
```

### 6.3 各向同性布朗传播子极大似然与线性分配（`LapTrack`）

在扩散系数为 $`D`$ 的自由布朗运动下，帧间隔 $`\Delta t`$ 内粒子从 $`\mathbf{x}_i(t)`$ 迁移到 $`\mathbf{x}_j(t+\Delta t)`$ 的高斯传播子为

```math
p\bigl(\mathbf{x}_j(t+\Delta t) \mid \mathbf{x}_i(t)\bigr) \;=\; (4\pi D\,\Delta t)^{-d/2} \exp\!\left(-\frac{\lVert \mathbf{x}_i(t) - \mathbf{x}_j(t+\Delta t)\rVert_2^2}{4 D\,\Delta t}\right).
```

在所有单射匹配 $`\pi \in S_m`$ 上最大化联合对数似然，严格等价于在平方欧氏位移代价矩阵上求解**线性分配问题（LAP）**：

```math
\pi^* \;=\; \arg\max_{\pi \in S_m} \prod_{i=1}^{m} p\bigl(\mathbf{x}_{\pi(i)}(t+\Delta t) \mid \mathbf{x}_i(t)\bigr)
\;=\; \arg\min_{\pi \in S_m} \sum_{i=1}^{m} \lVert \mathbf{x}_i(t) - \mathbf{x}_{\pi(i)}(t+\Delta t)\rVert_2^2.
```

`bio_rs.laptrack` 消除逐行 pandas `iterrows`/`loc` 调用并单遍构建完全相同的 `float32` 稀疏 COO 矩阵，在完整维持 Jaqaman 分裂/合并/断链闭合全局分配解的前提下提速 **6.8×–19.9×**。

---

## 7. 序列生物物理组合优化与中心区间树（`br-dnachisel`, `br-pyliftover`）

### 7.1 总变差密码子匹配目标与标准 $`k`$-mer 对合（`br-dnachisel`）

对出现次数为 $`N_a`$ 的氨基酸 $`a`$，记经验密码子频率分布为 $`\hat{p}_a(c)=n_c/N_a`$，目标表为 $`f^*_a(c)`$，[`crates/br-dnachisel`](../crates/br-dnachisel/src/lib.rs) 计算的 `MatchTargetCodonUsage` 分数等价于加权总变差距离（Total Variation Distance）罚项：

```math
S \;=\; -\sum_{a:\,N_a > 0} \sum_{c \in \mathcal{C}_a} N_a\,\bigl\lvert \hat{p}_a(c) - f^*_a(c)\bigr\rvert \;=\; -\sum_{a:\,N_a > 0} 2\, N_a\, d_{\mathrm{TV}}\bigl(\hat{p}_a,\, f^*_a\bigr).
```

在双链唯一性约束 `UniquifyAllKmers` 中，Watson–Crick 反向互补映射 $`\tau(w)=\overline{w}^{\mathrm{rev}}`$ 构成对合变换（$`\tau^2=\mathrm{id}`$），诱导词典序最小的双链等价类代表元 $`\kappa(w)=\min_{\mathrm{lex}}\{w, \tau(w)\}`$。

### 7.2 中心区间树与 $`2^{53}`$ 整数精确比较边界（`br-pyliftover`）

[`crates/br-pyliftover`](../crates/br-pyliftover/src/lib.rs) 按中点 $`c=(a+b)/2`$ 递归划分 UCSC 链区间 $`[s_i, e_i)`$，跨中点区间分别按起止点稳定排序，实现 $`O(\log M + k)`$ 刺穿查询。常量 `EXACT = 1 << 53` 严格标定了整数到 IEEE-754 `f64` 保持单射、从而确保混合比较与 Python 任意精度整数完全一致的合法边界。

---

## 8. 逐位可复现的浮点数值分析（`br-core`, `br-modlamp`）

### 8.1 Neumaier 补偿求和与 CPython ≥ 3.12 混合算术相变

在单位舍入误差 $`u = 2^{-53}`$（`f64::EPSILON / 2`）的二进制浮点下，朴素求和具有 $`O(nu\sum\lvert x_i\rvert)`$ 误差并易发生灾难性抵消（如 `(1e100 + 1.0) - 1e100 == 0.0`）。CPython ≥ 3.12 的内置 `sum()` 采用 **Neumaier 补偿求和**：

```math
t = s + x_k, \qquad
c \leftarrow c + \begin{cases}
(s - t) + x_k, & \lvert s\rvert \ge \lvert x_k\rvert,\\[4pt]
(x_k - t) + s, & \text{otherwise},
\end{cases}
```

将误差界压低至 $`2u + O(nu^2)`$。针对 `modlAMP` 标度表中特有的 `int` 与 `float` 混合序列，[`br_core::PySum`](../crates/br-core/src/lib.rs) 与 `br_modlamp::term` 以无分支位掩码精确复现 CPython 的**混合算术相变规则**：在遇到第一个浮点项之前精确累加 `i64` 整数乘积，转入浮点后仅对后续浮点项启用 Neumaier 补偿、对后续整数项直接加 `(double)v` 而不更新补偿项 `c`，从而在 Python 3.11 与 3.13 上均实现绝对逐位一致。

### 8.2 NumPy 二叉成对树求和（`br_core::numpy_sum`）

针对 `peptides.py` 的连续 `float64` 数组，[`br_core::numpy_sum`](../crates/br-core/src/lib.rs) 精确复刻 NumPy 的 8 路展开（块长 $`\le 128`$）加递归二分树求和，将求和误差从 $`O(nu)`$ 收敛到 $`O(u\log_2 n)`$ 并产出与 `numpy.sum` 逐位相同的 `float64` 比特流。

### 8.3 运行时 AST 源码指纹与 `fork()` 安全线程池

纯 Python 与混合加速封装在首次启用前计算目标上游函数的归一化 **SHA-256 抽象语法树（AST）指纹** 并运行微型自检；遇到未验证版本或异常输入自动交还上游函数。在 Linux 多进程 `fork()` 下，[`python/src/par.rs`](../python/src/par.rs) 利用 `OnceLock<u32>` 校验进程 PID，确保子进程自动回退为单线程执行而绝不在被截断的 Rayon 线程池上死锁。

---

## 9. 理论 ↔ 内核代码 ↔ 自动校验总对照表

| 领域 | 数学与物理推导核心 | 对应代码实现 | 数值验证脚本项 |
|---|---|---|---|
| **传染病与随机数** | 主方程、$`\Delta t\sim\mathrm{Exp}(\Lambda)`$、$`R_0^{\mathrm{SIR}}`$、256 层 Ziggurat、Lemire 无偏采样 | [`crates/br-eon/src/lib.rs`](../crates/br-eon/src/lib.rs)、[`crates/br-nprandom/src/`](../crates/br-nprandom/src/) | [`verify_math.py`](../scripts/verify_math.py) 第 1–4 项 |
| **分子进化** | Kolmogorov 方程 $`\mathbf{P}(t)=\exp(\mathbf{Q}t)`$、细致平衡、GY 归一化、保序抽样 | [`crates/br-pyvolve/src/lib.rs`](../crates/br-pyvolve/src/lib.rs) | [`verify_math.py`](../scripts/verify_math.py) 第 5 项 |
| **多肽生物物理** | Fermi–Dirac 质子化 $`Q(\mathrm{pH})`$、$`-\frac{dQ}{d\mathrm{pH}}=(\ln 10)\mathrm{Var}(Q)`$、$`\mathbb{Z}_{18}`$ 模逆、$`20\times 20`$ 查表 | [`crates/br-modlamp/src/lib.rs`](../crates/br-modlamp/src/lib.rs)、[`gpl/bio_rs_gpl/propy.py`](../gpl/bio_rs_gpl/propy.py) | [`verify_math.py`](../scripts/verify_math.py) 第 6–8 项 |
| **系统发育树** | Buneman 四点条件、LCA 划分恒等式、$`S_n`$ 群复合、线性化算法修复 | [`crates/br-dendropy/src/lib.rs`](../crates/br-dendropy/src/lib.rs)、[`crates/br-trees/src/lib.rs`](../crates/br-trees/src/lib.rs)、[`gpl3/bio_rs_gpl3/`](../gpl3/bio_rs_gpl3/) | [`verify_math.py`](../scripts/verify_math.py) 第 9–10 项 |
| **GO 富集检验** | 超几何相邻比值、严格对数凹性、众数公式、Higham 动态误差界 $`e_j`$ | [`crates/br-fisher/src/lib.rs`](../crates/br-fisher/src/lib.rs)、[`python/bio_rs/goatools.py`](../python/bio_rs/goatools.py) | [`verify_math.py`](../scripts/verify_math.py) 第 11–12 项 |
| **空间几何与追踪** | Jaccard / Steinhaus 三角不等式、$`B_r(\mathbf{x}_0)`$ $`8N^2\to 8N`$、布朗 MLE 等价 LAP | [`crates/br-phenograph/src/lib.rs`](../crates/br-phenograph/src/lib.rs)、[`atomium.py`](../python/bio_rs/atomium.py)、[`laptrack.py`](../python/bio_rs/laptrack.py) | [`verify_math.py`](../scripts/verify_math.py) 第 13–15 项 |
| **基因组与合成生物** | 加权 $`d_{\mathrm{TV}}`$ 密码子优化、反向互补对合、中心区间树 $`\lvert x\rvert \le 2^{53}`$ | [`crates/br-dnachisel/src/lib.rs`](../crates/br-dnachisel/src/lib.rs)、[`crates/br-pyliftover/src/lib.rs`](../crates/br-pyliftover/src/lib.rs) | [`verify_math.py`](../scripts/verify_math.py) 第 16–17 项 |
| **浮点数值核** | Neumaier 补偿、CPython 混合 `int`/`float` 相变、NumPy 成对求和、目录计数校验 | [`crates/br-core/src/lib.rs`](../crates/br-core/src/lib.rs)、[`python/src/par.rs`](../python/src/par.rs) | [`verify_math.py`](../scripts/verify_math.py) 第 18–19 项 |
