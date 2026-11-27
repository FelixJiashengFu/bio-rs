# bio-rs

**Rust (PyO3) acceleration for the Python biology stack.** · **给 Python 生物学工具库做 Rust 加速。**

bio-rs is the biology companion of [chem-rs](https://github.com/FelixJiashengFu/chem-rs) and
[thermokin-rs](https://github.com/FelixJiashengFu/thermokin-rs). It starts from a catalog of 334
biology Python libraries ([docs/ROADMAP.md](docs/ROADMAP.md)), keeps the ones whose time is
really spent in pure-Python loops, and moves exactly those loops to Rust. Every port is checked
against the upstream library on the same inputs and must give **identical** results (same
values bit for bit, same ordering, same exceptions), unless a README note says otherwise.

bio-rs 是 chem-rs、thermokin-rs 的生物学姊妹项目。它从 334 个生物学 Python 库的目录出发
（见 [docs/ROADMAP.md](docs/ROADMAP.md)），只挑出时间真正耗在纯 Python 循环里的库，把这些循环搬到
Rust。每个移植都在同样的输入上与上游库逐一比对，要求结果**完全一致**（数值逐位相同、顺序相同、
报错相同），例外会在下文写明。

## Install · 安装

```bash
pip install maturin
maturin develop --release        # from the repository root · 在仓库根目录运行
pip install -e gpl               # optional GPL adapters (propy3) · 可选的 GPL 适配层
```

Each module patches its upstream library in place, or offers new faster functions:

```python
from bio_rs import dendropy, obonet, pyliftover
dendropy.install()      # DendroPy SES-MPD/MNTD null models run in Rust
obonet.install()        # obonet.read_obo parses tag lines in Rust
pyliftover.install()    # pyliftover.LiftOver.convert_coordinate uses a Rust index
taxa, D = dendropy.patristic_matrix(tree)   # new: dense patristic distance matrix
```

每个模块提供 `install()` / `uninstall()`，就地替换上游函数；也有上游没有的新接口（例如
`patristic_matrix`、`LiftOver.lift_array`）。超出快速路径的输入（不常见的类型、极端坐标等）会自动
交还给上游原函数，所以行为与报错不变。

## What is accelerated · 加速了什么

Measured with `python bench/run_benchmarks.py` (best of 3 interleaved rounds, Python 3.13, 4-core cloud VM, 2026-11-27):

| Library 库 | What 内容 | upstream | bio-rs | speed-up |
|---|---|---|---|---|
| pyliftover 0.4.1 | `convert_coordinate`, 200k queries | 1.10 s | 0.49 s | 2.2× |
| | `convert_coordinates` batch (new) | 1.28 s | 0.15 s | 8.3× |
| | `lift_array` NumPy best-hit lift (new) | 1.13 s | 0.052 s | 22× |
| DendroPy 5.1.3 | `phylogenetic_distance_matrix`, 1,500 taxa, identical dicts | 8.4 s | 6.2 s | 1.3× |
| | `patristic_matrix` (new), 1,500 taxa | 8.5 s | 0.014 s | 610× |
| | SES-MPD null model, 200 taxa × 3 communities × 1,000 replicates | 16.6 s | 0.081 s | 210× |
| obonet 1.1 | `get_sections` (used by `read_obo`), 360k lines | 1.47 s | 0.27 s | 5.4× |
| propy3 2.0.1 (GPL, `bio-rs-gpl`) | `GetALL`, 500-residue protein | 2.69 s | 0.052 s | 52× |

Raw output: [bench/RESULTS.md](bench/RESULTS.md). `patristic_matrix` is compared with building
DendroPy's full distance matrix, which is how you get all pairwise distances upstream.
`patristic_matrix` 的对照是上游构建完整距离矩阵（上游取得全部两两距离的方式）。

Notes · 说明

- **pyliftover**: the Rust index rebuilds pyliftover's centre-split interval tree with the same split
  points, insertion order and stable sorts, so hits come back in the same order (this matters: hits
  are sorted only by chain score, so ties keep the tree's order). Single calls are bounded by Python
  call overhead; use the batch methods for big jobs.
  pyliftover：Rust 索引按完全相同的切分点、插入顺序和稳定排序重建区间树，多个命中的返回顺序也一致。
- **DendroPy**: rebuilding `PhylogeneticDistanceMatrix`'s dictionaries exactly is limited by
  `Taxon.__hash__`, which is written in Python and called for every dictionary operation, so the drop-in
  only gains 1.3×. The big wins are the new `patristic_matrix()` and the standardized-effect-size null
  models (SES-MPD, SES-MNTD, i.e. NRI/NTI): the random shuffles are still drawn with the same
  `rng.shuffle` calls, and each statistic is summed exactly like CPython's `sum()` (Neumaier
  compensation on Python ≥ 3.12), so results *and* the RNG state afterwards are identical.
  DendroPy：原样重建字典受限于 Python 写的 `Taxon.__hash__`（每次字典操作都要调用），只快 1.3×；
  真正的收益在新接口 `patristic_matrix()` 和群落系统发育的 SES 零模型，结果与随机数状态都完全一致。
- **obonet**: tag lines are parsed by a hand-written scanner that follows the regex engine's search
  order for obonet's `tag_line_pattern` (with Python's definitions of `\s` and `$`); it was
  fuzz-tested against `re` on 460,000 random lines with no difference. Graph construction stays in
  NetworkX.
  obonet：手写匹配器按 Python 正则引擎的搜索顺序工作，与 `re` 在 46 万行随机输入上逐一比对无差异。
- **propy3**: a residue pair's correlation depends only on the two residues, so propy's own pair
  function is evaluated once for the 400 pairs and Rust sums the lookups along the sequence like
  CPython's `sum()`. propy3 is GPL-2.0-only, so its adapter lives in the separate pure-Python
  package `bio-rs-gpl` ([gpl/](gpl/)); the main wheel only contains the generic kernel.
  propy3：残基对相关函数只取决于两个残基，先用 propy 自己的函数算好 20×20 表，再由 Rust 按 CPython
  `sum()` 的方式沿序列求和。propy3 是 GPL-2.0-only，适配层放在独立的 `bio-rs-gpl` 包里。

## What is not accelerated, and why · 哪些不做，为什么

Of the 334 catalogued libraries, 16 already ship Rust (e.g. sourmash, gseapy, SnapATAC2,
deepTools 4.x, seqfold 0.10, polars-bio), 71 have compiled cores (C/C++/Cython/JVM), 92 are
pipelines or frameworks whose time goes to external programs, NumPy/Numba or compiled dependencies,
40 are deep-learning/GPU, and 71 are web clients, workflow engines, viewers or thin file-format
wrappers. Rewriting those would not make them faster. The 44 tier-A libraries are being profiled
and ported in batches; the full list and status are in [docs/ROADMAP.md](docs/ROADMAP.md).

334 个库中：16 个已含 Rust，71 个核心已编译，92 个是时间花在外部程序或已编译依赖上的流程/框架，
40 个是深度学习/GPU，71 个是网络接口、工作流、可视化或薄封装，重写它们不会更快。44 个 A 级库分批实测、
移植，进度见 [docs/ROADMAP.md](docs/ROADMAP.md)。

## Layout · 目录结构

- `crates/br-*`: one Rust crate per upstream library (plus `br-core` shared numerics); each keeps
  its upstream licence. 每个上游库一个 crate，各自沿用上游许可证。
- `python/`: the `bio_rs._core` extension and the `bio_rs` Python package.
- `gpl/`: `bio-rs-gpl`, adapters for GPL-licensed upstreams (never linked into the main wheel).
- `tests/`: comparisons against the upstream libraries; `bench/`: benchmarks.

## Testing · 测试

```bash
pip install pytest pyliftover DendroPy obonet propy3
python -m pytest tests
```

## Licence · 许可

The main wheel is `MIT AND Apache-2.0 AND BSD-3-Clause` (each crate states its own licence;
ported code keeps its upstream copyright, see [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md)).
`bio-rs-gpl` is GPL-2.0-only. Contributors: [CONTRIBUTORS.md](CONTRIBUTORS.md).

主 wheel 为宽松许可；`bio-rs-gpl` 为 GPL-2.0-only。贡献者见 [CONTRIBUTORS.md](CONTRIBUTORS.md)。
