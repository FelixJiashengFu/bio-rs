# bio-rs

[English](README.md) · **简体中文** · [下载 v0.1.0](https://github.com/FelixJiashengFu/bio-rs/releases/tag/v0.1.0) · [操作指南](docs/USAGE.md) · [基准结果](bench/RESULTS.md) · [库目录](docs/LIBRARIES.md)

[![CI](https://github.com/FelixJiashengFu/bio-rs/actions/workflows/ci.yml/badge.svg)](https://github.com/FelixJiashengFu/bio-rs/actions/workflows/ci.yml)

bio-rs 为现有 Python 生物学库中的部分操作提供加速。计算密集的循环和数组处理通过 PyO3 交给 Rust，适合通过算法改进的部分保留纯 Python。多数适配器可以保留上游调用方式，有些也提供独立函数或 NumPy 数组接口。

| 要完成的任务 | 从哪里开始 | 得到什么 |
| --- | --- | --- |
| 读取 Newick 树、计算枝长距离 | [树与本体](docs/USAGE.md#树与本体--trees-and-ontologies) | 解析后的节点，或附带分类单元顺序的距离矩阵 |
| 映射坐标、读取变异记录 | [基因组坐标与变异文件](docs/USAGE.md#基因组坐标与变异文件--coordinates-and-variant-files) | 有序命中、最佳命中数组，或已解析的样本字段 |
| 分析邻居、富集和目标轨迹 | [统计与轨迹](docs/USAGE.md#统计与轨迹--statistics-and-tracking) | Jaccard 权重、Fisher p 值，或轨迹和谱系表 |
| 按结构坐标查找邻居、写入 mmCIF | [结构坐标和 mmCIF](docs/USAGE.md#结构坐标和-mmcif--structure-coordinates-and-mmcif) | 指定半径内的原子，或序列化后的 mmCIF 文本 |

## 下载与安装

[GitHub 发布页](https://github.com/FelixJiashengFu/bio-rs/releases/tag/v0.1.0) 列出了可下载的 wheel、平台标签和校验和。选取匹配的文件，把实际文件名替换进 `python -m pip install /path/to/bio_rs-…whl`。如果没有对应平台的 wheel，可按下文从源码安装。GPL 适配器通过源码安装。

## 从源码安装

需要 **CPython 3.10 或更高版本**、**Rust 1.85 或更高版本**与平台本机链接器。主 wheel 依赖 NumPy ≥1.24。每个适配器的上游包按需安装。下文的 Python 对照测试采用 CPython 3.12，直接依赖版本见 [tests/requirements-parity.txt](tests/requirements-parity.txt)。

```bash
git clone https://github.com/FelixJiashengFu/bio-rs.git
cd bio-rs
python -m venv .venv
source .venv/bin/activate
python -m pip install "maturin>=1.9.4,<2" dendropy newick
maturin develop --release --locked
python -c "import bio_rs; print(bio_rs.__version__)"
```

Windows PowerShell 使用 `.\.venv\Scripts\Activate.ps1` 激活环境。采用 Rust MSVC target 时，安装 MSVC Build Tools。本机生成的 wheel 对应构建平台，可安装到同平台的另一个环境。

```bash
maturin build --release --locked --out dist
python -m pip install dist/bio_rs-*.whl
```

如果 `dist/` 含有多个构建产物，按文件名选取匹配的 wheel。原生扩展采用 CPython 3.10 起的稳定 ABI。NumPy API 和上游行为仍需通过各自的对照测试验证。

GPL 适配器单独分发。先装主包，再按需安装对应的本地目录及上游包。

```bash
python -m pip install ./gpl propy3
python -m pip install ./gpl3 baltic peptides toytree treeswift
```

## 快速开始

直接调用数组接口时，进程中的其他调用仍使用上游实现。下面以路径上的枝长之和检查两对树叶间的距离。

```python
import dendropy
from bio_rs import dendropy as fast

tree = dendropy.Tree.get(data="((A:1,B:2):1,C:4);", schema="newick")
taxa, distances = fast.patristic_matrix(tree)
index = {taxon.label: i for i, taxon in enumerate(taxa)}
assert distances[index["A"], index["B"]] == 3.0
assert distances[index["A"], index["C"]] == 6.0
assert distances.shape == (3, 3)
```

稠密 float64 矩阵的数组本体占 **8 × n²** 字节。10,000 个末端约占 763 MiB。导出时同时保留返回的分类单元顺序，供两条坐标轴使用。

已有代码需要继续调用上游 API 时，可以在进程内安装补丁。

```python
import newick
from bio_rs import newick as fast

text = "(A:1,B:2)Root;"
expected = newick.loads(text)[0].newick
fast.install()
try:
    actual = newick.loads(text)[0].newick
    assert actual == expected
finally:
    fast.uninstall()
```

在应用启动阶段安装补丁，早于启动工作进程或通过 `from newick import loads` 缓存函数引用。安装与还原影响同进程中的其他调用。做对照时，先记录原始结果，再比对应用实际依赖的值、形状、顺序和异常。

### 查看当前环境

运行 `bio-rs info` 查看终端报告，或用 `python -m bio_rs info --json` 生成可用于脚本和问题报告的 JSON。命令读取本地包元数据，无需导入可选的上游库。JSON 中，缺少的可选包为 `null`。判断是否能走加速路径时，查看对应适配器的兼容条件，或调用它提供的 `enabled()`。

## 项目结构与调用路径

```mermaid
flowchart LR
    A["Python 应用"] --> B["直接调用 bio_rs 接口"]
    A --> C["上游库 · 可安装补丁"]
    C --> D["输入与兼容性检查"]
    D --> E["上游实现"]
    D --> F["Python 适配器"]
    B --> F
    F --> G["纯 Python 算法"]
    F --> H["bio_rs._core · PyO3 桥接"]
    H --> I["crates/br-* · Rust 内核"]
    J["可选 GPL 适配器 wheel"] --> H
```

| 路径 | 职责 |
| --- | --- |
| [python/bio_rs/](python/bio_rs/) | 公共包装、按需导入上游库、安装补丁与回退 |
| [python/src/](python/src/) | PyO3 绑定、NumPy 数据转换、Rayon 进程检查 |
| [crates/](crates/) | 15 个 Rust 内核 crate 与算法单元测试 |
| [gpl/](gpl/) 与 [gpl3/](gpl3/) | 单独分发的 GPL 适配器 |
| [tests/](tests/) 与 [bench/](bench/) | 上游对照、边界用例、跑分输入与结果 |

部分适配器通过上游源码指纹或自检启用特定加速路径。其他适配器根据输入类型、形状和选项选择实现。更新上游包前应查看对应适配器，提供 `enabled()` 的模块可用它检查自检状态。父进程已初始化 Rayon 池时，多个并行绑定会在 fork 子进程走串行路径。Python 对照测试覆盖 Linux 上的这一场景。

## 库与功能一览

版本列对应 CPython 3.12 对照测试环境。启用条件和输入覆盖以各入口为准。[操作指南](docs/USAGE.md) 给出了输入和返回值示例。

| 上游发行包 | 对照版本 | 适配器及覆盖范围 |
| --- | --- | --- |
| DendroPy | 5.1.3 | `bio_rs.dendropy`，距离矩阵构建、群落统计及直接调用 patristic_matrix |
| newick | 1.11.0 | `bio_rs.newick`，词法分析和读树 |
| obonet | 1.4.0 | `bio_rs.obonet`，OBO 分段与标签字段解析 |
| pyliftover | 0.4.1 | `bio_rs.pyliftover`，单点查询、批量查询和最佳命中数组 |
| vcfpy | 0.14.2 | `bio_rs.vcfpy`，受支持的 FORMAT 和样本字段解析 |
| PyVCF3 | 1.0.4 | `bio_rs.pyvcf`，上游 vcf 模块的样本字段解析 |
| GOATOOLS | 1.6.9 | `bio_rs.goatools`，注释分组和 Fisher 精确检验辅助函数 |
| PhenoGraph | 1.5.7 | `bio_rs.phenograph`，共享邻居 Jaccard 权重 |
| LapTrack | 0.17.1 | `bio_rs.laptrack`，断轨连接、分裂合并候选和表格转换 |
| atomium | 1.0.11 | `bio_rs.atomium`，符合条件的原子集合半径查询 |
| python-ihm | 2.13 | `bio_rs.ihm`，受支持的文本 mmCIF 行输出 |
| SigProfilerMatrixGenerator | 1.6.0 | `bio_rs.sigprofiler`，受支持的计数表更新 |
| modlAMP | 4.3.3 | `bio_rs.modlamp`，部分描述符计算 |
| propy3 | 2.0.1 | `bio_rs_gpl.propy`，部分描述符计算 |
| peptides | 0.5.0 | `bio_rs_gpl3.peptides`，部分描述符计算 |
| baltic | 1.0.0 | `bio_rs_gpl3.baltic`，树解析和布局 |
| toytree | 3.0.11 | `bio_rs_gpl3.toytree`，内部树更新路径 |
| TreeSwift | 1.1.51 | `bio_rs_gpl3.treeswift`，字典和稠密数组距离 |

主发行包还包含已有的 `bio_rs.dnachisel`、`bio_rs.eon` 和 `bio_rs.pyvolve` 模块。上表对应新增的 Python 对照测试范围。此前的调研分类和筛选记录见 [334 个库的目录](docs/LIBRARIES.md) 与 [路线图](docs/ROADMAP.md)。

### 按工作流选择返回值

| 接口或文件 | 使用时应核对的行为 |
| --- | --- |
| `dendropy.patristic_matrix` | 返回的分类单元顺序对应矩阵两轴。距离为路径枝长之和。 |
| `LiftOver.convert_coordinate` 与 `convert_coordinates` | 使用从零开始的坐标。未知染色体返回 None，已知染色体无命中返回空列表。多个命中按链分数降序排列。 |
| `LiftOver.lift_array` | 名称、位置、链方向、分数和命中数与输入位置逐一对应。用 `n_hits > 0` 筛选已映射的位置。批量接口把输入展平，坐标绝对值须小于 2⁵³。 |
| **VCF 样本字段** | 按上游 header 定义解释 FORMAT。对照自己的文件时应覆盖缺失值、倍性和混合字段类型。 |
| **OBO 图与 mmCIF 文本** | 保留业务已经使用的上游表示。OBO 可核对多重边、废弃术语和按需返回的完整子句，mmCIF 可比对文本或读回结果。 |

## 2026 年 12 月维护更新

- **树。** Newick 保留上游的迭代器消耗和文件游标行为。DendroPy 重新构建已修改树的距离矩阵时清理旧状态，并在遍历前校验原生输入。
- **文件格式。** obonet 1.4 返回上游的 `OboSections`，需要时把子句解析交回上游。mmCIF 和 VCF 适配器修复了自定义转换和特殊 Python 字符串的回退。
- **统计与轨迹。** LapTrack 自检期间保持上游函数绑定，保留不同 pandas 版本的表格行为。Fisher 限制原生递推的工作量，无法可靠判断的情况由 GOATOOLS 适配器交回 SciPy。
- **坐标与计数。** 坐标批处理接受空输入，并在转换前检查整数范围。计数表适配器保留 NumPy 的 `int64` 自增行为，输入共享同一张表时由上游处理。

## 基准与数值行为

下表摘自 **2026-12-10** 在 Linux x86-64、CPython 3.12.14 上的快速基准，比较相同操作的上游与适配器耗时。完整记录共有 16 项，也包含数组接口及其上游基线。[工作负载、环境与复现命令](bench/RESULTS.md)

| 工作负载 | 上游 | bio-rs | 倍率 |
| --- | ---: | ---: | ---: |
| newick 加载 2,000 个叶节点 | 35.07 ms | 3.38 ms | 10.4× |
| vcfpy 读取 500 条记录 × 100 个样本 | 223.5 ms | 59.56 ms | 3.8× |
| LapTrack `predict_dataframe`，4,573 个检测点 | 1.166 s | 0.1197 s | 9.7× |
| atomium 在 2,000 个原子上查询五次 | 82.27 ms | 16.26 ms | 5.1× |
| python-ihm 写出 4,000 个原子的 mmCIF | 61.12 ms | 40.08 ms | 1.5× |

估算本地收益时，核对工作量、返回结构与线程配置。稠密数组和上游字典可以回答同样的距离查询，但两者的物化开销不同。2026 年 11 月的测量值保留在 [历史基准](bench/RESULTS.md) 中。

有些测试比较浮点位模式和固定种子的随机状态，其他测试对照结构、文本、返回值或异常。这些结论对应指定的输入和版本。例如，树内核检查节点对顺序与路径和，Fisher 测试与 SciPy 对照双侧判断及 p 值。推导和适用条件见 [数学与物理说明](docs/MATH_AND_PHYSICS.zh-CN.md)。

## 构建与验证

```bash
cargo test --locked --workspace
python -m pip install -r tests/requirements-parity.txt
python -m pip install ./gpl ./gpl3
python -m pytest -ra tests \
  --ignore=tests/test_dnachisel.py \
  --ignore=tests/test_eon.py \
  --ignore=tests/test_pyvolve.py
```

Python 命令在安装主 wheel 或运行 `maturin develop` 后执行。修改 Rust 源码后重新构建扩展。CI 安装 wheel 后运行 Python 对照测试及 README 和指南中的示例，并在 CPython 3.10、NumPy 1.24 上验证同一 wheel。CI 还在 Rust 1.85 和 stable 上运行工作区单测，并检查数值验证和 SVG 生成。

可下载 [Units of Measurement Ontology v2026-10-12](https://github.com/bio-ontology-research-group/unit-ontology/releases/tag/v2026-10-12) 的 `uo.obo` 复核真实本体文件的解析结果。运行 `BIO_RS_OBO=uo.obo python -m pytest -q tests/test_obonet.py`。该版本文件的 SHA-256 为 `ade7be5a515551d3d653bda8ad256563df322e83c96b41da4f848e8a470c2846`。

```bash
python scripts/verify_math.py
python scripts/gen_charts.py --check
npm ci --prefix scripts
node scripts/check_math.mjs README.md README.zh-CN.md docs/USAGE.md bench/RESULTS.md \
  docs/MATH_AND_PHYSICS.md docs/MATH_AND_PHYSICS.zh-CN.md
```

报告回归时，请附上 Python、NumPy 和上游版本、最小输入，以及问题是否只在调用 `install()` 后出现。[回退与对照检查](docs/USAGE.md#验证结果与定位回退--check-parity-and-fallback)

## 许可与致谢

原创代码采用 [MIT](LICENSE-MIT) 或 [Apache-2.0](LICENSE-APACHE) 双许可。主发行包也包含沿用上游宽松许可条款的移植代码，详见 [第三方声明](THIRD_PARTY_NOTICES.md) 和 [上游许可原文](licenses/)。[bio-rs-gpl](gpl/README.md) 使用 GPL-2.0-only，[bio-rs-gpl3](gpl3/README.md) 使用 GPL-3.0-only。感谢 [项目贡献者](CONTRIBUTORS.md) 和第三方声明中列出的各上游项目。
