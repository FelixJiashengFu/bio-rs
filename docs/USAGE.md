# 使用指南 · User guide

[简体中文 README](../README.zh-CN.md) · [English README](../README.md) · [基准结果](../bench/RESULTS.md)

本页从具体任务出发，给出依赖、可运行输入、预期输出和适用条件。每个 Python 代码块都可以单独运行。示例中的树、轨迹、列联表和文件内容是小型测试数据，便于手工核对结果。

This guide covers installation, patch activation, array-based APIs, and checks against upstream libraries. Each Python example runs independently after installing its listed dependencies.

## 安装与选择入口 · Install and choose an entry point

在仓库根目录使用 Python 3.10 或更新版本创建虚拟环境。源码构建需要 Cargo 和 Rust stable。Windows PowerShell 使用 `.venv\Scripts\Activate.ps1` 激活环境。

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install maturin
maturin develop --release --locked
python -c "import bio_rs; print(bio_rs.__version__)"
```

`maturin develop` 把 Rust 扩展与 Python 模块装入当前虚拟环境。给另一台兼容机器准备 wheel 时，从同一源码运行 `maturin build --release --locked`，再用目标环境中的 `python -m pip install` 安装对应平台、架构和 Python 版本的 wheel。

主包的 Python 运行时依赖是 NumPy。每个适配器仍需要对应的上游 Python 库。按下表安装所需依赖即可。表中列出的版本用于复现明确有版本识别条件的示例。

| 任务 · Task | 安装 · Install | 入口 · Entry point |
| --- | --- | --- |
| 解析 Newick 树和计算叶间距离 | `python -m pip install newick DendroPy` | `bio_rs.newick.loads`、`bio_rs.dendropy.patristic_matrix` |
| 读取 OBO 本体图 | `python -m pip install obonet` | `bio_rs.obonet.install()` + `obonet.read_obo` |
| 批量映射参考组装坐标 | `python -m pip install pyliftover` | `bio_rs.pyliftover.LiftOver` |
| 读取 VCF 样本字段 | `python -m pip install vcfpy` | `bio_rs.vcfpy.install()` + `vcfpy.Reader` |
| 批量计算 Fisher 精确检验 p 值 | `python -m pip install goatools scipy` | `bio_rs.goatools.fisher_pvalues` |
| 给已有近邻表计算 Jaccard 权重 | `python -m pip install PhenoGraph` | `bio_rs.phenograph.jaccard_kernel` |
| 显微图像检测点连成轨迹 | `python -m pip install laptrack==0.17.1` | `bio_rs.laptrack.install()` + `LapTrack.predict_dataframe` |
| 在结构坐标中搜索邻近原子 | `python -m pip install atomium==1.0.11` | `bio_rs.atomium.install()` + `model.atoms_in_sphere` |
| 写出 mmCIF 循环表 | `python -m pip install "ihm==2.13"` | `bio_rs.ihm.install()` + `ihm.format.CifWriter` |
| 用 TreeSwift 生成距离数组 | `python -m pip install -e gpl3`，然后 `python -m pip install treeswift` | `bio_rs_gpl3.treeswift.distance_matrix_array` |

直接调用适配器中的函数或类，可把改动限定在调用处。若希望保留现有的上游调用代码，在进程的初始化阶段调用对应适配器的 `install()`。调用 `uninstall()` 可恢复该适配器保存的上游实现。补丁作用于当前进程中的模块或类，测试中可用 `try` / `finally` 确保恢复。在使用 `from upstream import function` 保存函数引用之前安装补丁。若在工作进程中需要加速，建议在工作进程的初始化代码中明确启用。

## 树与本体 · Trees and ontologies

### Newick 树和叶间距离 · Newick and patristic distances

`newick.loads` 接收 Newick 文本并返回上游 `newick.Node` 的列表。DendroPy 使用自己的树和分类单元类型。需要做 NumPy 分析时，可以直接获取分类单元列表与距离矩阵。

```python
import dendropy
import numpy as np
from bio_rs import dendropy as fast_dendropy
from bio_rs import newick as fast_newick

text = "((A:1,B:2):3,C:4);"
parsed = fast_newick.loads(text)
assert len(parsed) == 1
assert [node.name for node in parsed[0].walk() if node.is_leaf] == ["A", "B", "C"]

tree = dendropy.Tree.get(data=text, schema="newick")
taxa, distances = fast_dendropy.patristic_matrix(tree)
assert [taxon.label for taxon in taxa] == ["A", "B", "C"]
np.testing.assert_array_equal(distances, [[0, 3, 8], [3, 0, 9], [8, 9, 0]])
```

`distances[i, j]` 是两个叶节点之间路径上边长的总和，行列顺序与 `taxa` 一致。缺失边长按零计。稠密 `float64` 矩阵仅数据区就需要约 `8 × n²` 字节。已有代码依赖 DendroPy 距离对象的查询方法时，可以保留 `tree.phylogenetic_distance_matrix()`，由 `bio_rs.dendropy.install()` 接入相应适配器。

### 从 OBO 读取本体图 · Read an OBO ontology

下例用两个自定义条目验证 `is_a` 关系的方向。解析接入点是上游 `obonet.read_obo`。图的遍历和查询仍使用 NetworkX。

```python
from io import StringIO

import obonet
from bio_rs import obonet as fast_obonet

text = """format-version: 1.2
ontology: example

[Term]
id: EX:0001
name: parent term

[Term]
id: EX:0002
name: child term
is_a: EX:0001 ! parent term
"""
fast_obonet.install()
try:
    graph = obonet.read_obo(StringIO(text))
finally:
    fast_obonet.uninstall()

assert graph.nodes["EX:0002"]["name"] == "child term"
assert graph.has_edge("EX:0002", "EX:0001", key="is_a")
```

使用项目自己的本体数据时，可以把 `StringIO(text)` 换成本地 `.obo` 路径。保存数据来源、版本或文件摘要后，再做对照分析，避免本体更新影响结果比较。

### 可选的 TreeSwift 距离矩阵 · Optional TreeSwift arrays

在主包装好后执行上表中的 `gpl3` 安装命令。GPL-2.0 和 GPL-3.0 适配器分别在 [gpl](../gpl/README.md) 和 [gpl3](../gpl3/README.md) 中分发。

```python
import numpy as np
import treeswift
from bio_rs_gpl3 import treeswift as fast_treeswift

tree = treeswift.read_tree_newick("((A:1,B:2):3,C:4);")
leaves, distances = fast_treeswift.distance_matrix_array(tree)
assert [leaf.label for leaf in leaves] == ["A", "B", "C"]
np.testing.assert_array_equal(distances, [[0, 3, 8], [3, 0, 9], [8, 9, 0]])
```

`leaves` 是 TreeSwift 的 `Node` 对象，按树的后序遍历排列。若用标签建立索引，先确认标签唯一。现有代码可通过 `fast_treeswift.install()` 继续使用 `tree.distance_matrix()` 返回的嵌套字典。

## 基因组坐标与变异文件 · Coordinates and variant files

### 映射链文件坐标 · Map coordinates with a chain file

`LiftOver` 的单点与批量列表入口保留全部命中。只需要同一来源染色体上每个点的最高分命中时，可以用 `lift_array`。

```python
from io import BytesIO

import numpy as np
from bio_rs.pyliftover import LiftOver

chain = b"chain 10 chrToy 100 + 5 15 chrTarget 100 + 40 50 1\n10\n"
lift = LiftOver(BytesIO(chain))
positions = np.array([5, 14, 15], dtype=np.int64)

hits = lift.convert_coordinates("chrToy", positions)
assert hits == [[("chrTarget", 40, "+", 10)], [("chrTarget", 49, "+", 10)], []]

best = lift.lift_array("chrToy", positions)
assert best["n_hits"].tolist() == [1, 1, 0]
assert best["chrom"].tolist() == ["chrTarget", "chrTarget", None]
assert best["pos"][best["n_hits"] > 0].tolist() == [40, 49]
```

链文件有方向，加载时应确认来源组装、目标组装和染色体命名规则。`LiftOver` 接收从零开始的坐标。VCF 的 `POS` 从一开始，转换单个 VCF 位置时先减一，输出为 VCF 时再按其坐标约定处理。坐标映射验证的是位置，转换整个变异记录还需根据目标参考组装核验链方向和参考等位基因。

两个批量入口按展平后的输入顺序返回结果，接受绝对值小于 `2**53` 的整数坐标。染色体名可以用 `str` 或 ASCII `bytes`。逐点指定染色体时，名称数需要等于坐标数。`lift_array` 提供 `chrom`、`pos`、`strand`、`score` 与 `n_hits`。用 `n_hits > 0` 筛选有效映射，用 `n_hits > 1` 找到多个链覆盖的位置。未命中的 `chrom` 是 `None`，其余字段中的占位值可以跳过。

在仓库根目录可直接复现下列公共参考组装间的坐标变化。这个文件是 hg17 到 hg18 的历史测试夹具。自己的数据应使用对应参考组装的映射。 [上游对照测试](../tests/test_pyliftover.py) · [公开历史 chain 文件](../tests/data/hg17ToHg18.over.chain.gz)

```python
from pyliftover import LiftOver
from bio_rs.pyliftover import LiftOver as FastLiftOver

path = "tests/data/hg17ToHg18.over.chain.gz"
expected = LiftOver(path).convert_coordinate("chr22", 25900000)
actual = FastLiftOver(path).convert_coordinate("chr22", 25900000)
assert actual == expected == [("chr22", 25905446, "+", 3312501569)]
```

### 读取 VCF 的样本字段 · Read per-sample VCF fields

适配器接管符合条件的 `FORMAT` 样本列解析，继续返回 vcfpy 的 `Record` 和 `Call`。下例用一个样本验证逐字段类型。读取真实文件时，在已有管道中照常使用上游 reader。

```python
from io import StringIO

import vcfpy
from bio_rs import vcfpy as fast_vcfpy

text = (
    "##fileformat=VCFv4.2\n"
    "##contig=<ID=chr1,length=1000>\n"
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
    "chr1\t12\t.\tA\tG\t50\tPASS\t.\tGT:DP\t0/1:18\n"
)

fast_vcfpy.install()
try:
    with vcfpy.Reader.from_stream(StringIO(text)) as reader:
        record = next(reader)
        assert (record.CHROM, record.POS) == ("chr1", 12)
        assert record.calls[0].sample == "S1"
        assert record.calls[0].data == {"GT": "0/1", "DP": 18}
finally:
    fast_vcfpy.uninstall()
```

使用 PyVCF3 的项目安装 `PyVCF3` 并导入 `vcf`。对应的补丁入口是 `bio_rs.pyvcf.install()`。读取压缩文件和索引查询仍由各自上游 reader 处理。评估加速时记录样本数、`FORMAT` 字段、文件压缩方式和读取范围。

## 统计与轨迹 · Statistics and tracking

### Fisher 精确检验 · Fisher exact tests

`fisher_pvalues` 批量处理由四个计数组成的列联表，即 `[[a, b], [c, d]]` 按行展开。直接调用时，每项输出是 p 值或 `None`。对 `None` 项使用 SciPy。使用 GOATOOLS 自身工作流时，适配器会处理回退。

```python
import numpy as np
from scipy.stats import fisher_exact
from bio_rs.goatools import fisher_pvalues

counts = np.array([[6, 2, 1, 4], [5, 5, 2, 8]], dtype=np.int64)
reference = [fisher_exact(row.reshape(2, 2), alternative="two-sided").pvalue for row in counts]
planned = fisher_pvalues(counts, alternative="two-sided")
values = [expected if actual is None else actual for actual, expected in zip(planned, reference)]
np.testing.assert_array_equal(values, reference)
```

输入形状为 `m × 4`，计数须为非负整数。总计数超过 `2**26` 的表会回退。接口支持 `two-sided`、`less` 和 `greater`。进行多个统计比较时，在同一批次的完整 p 值上按分析计划校正。

### 计算 PhenoGraph 边权 · Weight PhenoGraph edges

如果手头已有近邻索引矩阵，可以直接取得边的起点、终点和 Jaccard 权重。每行是一个观测的邻居列表，索引从零开始。

```python
import numpy as np
from bio_rs.phenograph import jaccard_kernel

neighbors = np.array([[1, 2], [0, 2], [0, 1]], dtype=np.int64)
source, target, weight = jaccard_kernel(neighbors)
assert source.tolist() == [0, 0, 1, 1, 2, 2]
assert target.tolist() == [1, 2, 0, 2, 0, 1]
np.testing.assert_array_equal(weight, np.full(6, 1 / 3))
```

已有 `phenograph.cluster(...)` 调用可通过 `bio_rs.phenograph.install()` 接入同一加速。`bio_rs.phenograph.enabled("serial")` 和 `enabled("parallel")` 分别检查两个实现的兼容性。基准中应区分近邻搜索、边权计算和社区划分的时间。

### 显微图像点位追踪 · Track points across frames

数据表需要一列帧号和一组坐标列。下例有两条轨迹，其中一条在第 1 帧缺少检测点。断轨连接跨两帧将该轨迹的两端接起来。`predict_dataframe` 返回轨迹表、分裂表和合并表。

```python
import pandas as pd
from laptrack import LapTrack
from bio_rs import laptrack as fast_laptrack

points = pd.DataFrame({
    "frame": [0, 0, 1, 2, 2],
    "x": [0.0, 10.0, 0.5, 1.0, 11.0],
    "y": [0.0] * 5,
})
tracker = LapTrack(
    metric="euclidean",
    cutoff=2.0,
    gap_closing_metric="euclidean",
    gap_closing_cutoff=2.0,
    gap_closing_max_frame_count=2,
)

baseline = tracker.predict_dataframe(points.copy(), ["x", "y"])
fast_laptrack.install()
try:
    tracks, splits, merges = tracker.predict_dataframe(points.copy(), ["x", "y"])
finally:
    fast_laptrack.uninstall()

assert sorted(tracks.groupby("track_id").size()) == [2, 3]
assert splits.empty and merges.empty
for expected, actual in zip(baseline, (tracks, splits, merges)):
    pd.testing.assert_frame_equal(expected, actual, check_exact=True)
```

阈值与距离度量有关。显式使用 `euclidean` 时，此例的 `cutoff` 与 `x`、`y` 使用相同单位。处理真实图像时，在像素距离和校准后的物理距离中选定一种，并记录帧间隔。`fast_laptrack.enabled("tracking")` 和 `fast_laptrack.enabled("conversion")` 分别检查两个适配层。0.17.0 的轨迹表转换使用另一套实现，文档示例使用 0.17.1。

## 结构坐标和 mmCIF · Structure coordinates and mmCIF

### 球形邻域查询 · Find atoms within a sphere

以 PDB 格式提供三个坐标，在已解析的 `model` 上查询。查询半径和 PDB 坐标使用同一长度单位 Å，边界按上游规则包含。

```python
import atomium
from bio_rs import atomium as fast_atomium

pdb = (
    "ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00  0.00           C\n"
    "ATOM      2  CA  ALA A   2       2.000   0.000   0.000  1.00  0.00           C\n"
    "ATOM      3  CA  ALA A   3       5.000   0.000   0.000  1.00  0.00           C\n"
    "TER\nEND\n"
)
model = atomium.utilities.parse_string(pdb, "example.pdb").model

fast_atomium.install()
try:
    near = model.atoms_in_sphere((0.0, 0.0, 0.0), 2.0)
    assert sorted(atom.id for atom in near) == [1, 2]
finally:
    fast_atomium.uninstall()
```

已有本地结构文件时，使用 `atomium.open(path).model` 获取模型。`fast_atomium.enabled()` 可以检查版本识别和首次自检的结果。在 1.0.11 的普通球形查询中，适配器计算单个查询点到候选原子的距离，减少中间数组所需内存。

### 写入 mmCIF 循环表 · Write mmCIF loop rows

使用 python-ihm 公开的 writer 接口生成少量示例数据，并逐字节比较应用补丁前后的输出。已有 `ihm.dumper.write` 工作流可复用同一适配器。

```python
from io import StringIO

from ihm.format import CifWriter
from bio_rs import ihm as fast_ihm


def write_table():
    out = StringIO()
    writer = CifWriter(out)
    writer.start_block("example")
    with writer.loop("_example", ["id", "value"]) as loop:
        loop.write(id=1, value="two words")
        loop.write(id=2, value=None)
    return out.getvalue().encode("utf-8")


expected = write_table()
fast_ihm.install()
try:
    result = write_table()
finally:
    fast_ihm.uninstall()

assert result == expected
assert b"_example.value" in result and b"two words" in result
```

`fast_ihm.enabled()` 检查当前 writer 版本的快速路径。这个适配器加速纯文本 mmCIF 循环表的行格式化。自定义 writer 和 BinaryCIF 使用上游的对应实现。

## 验证结果与定位回退 · Check parity and fallback

用 `bio-rs info` 查看当前环境，或运行 `python -m bio_rs info --json` 把版本记录附在问题报告中。报告来自安装元数据。上游包有版本记录时，仍需按下面的步骤确认相关快路径是否实际启用。

1. **记录环境。** 保存源码提交、Python 版本和 `python -m pip freeze` 输出。解析外部文件时额外记录数据版本或哈希。SciPy、NumPy 和上游包的版本可能改变行为或性能。
2. **比较同一任务的输出。** 在同一解释器和依赖环境下，分别运行上游原始入口和启用补丁后的入口。使用同一份数据，若 API 会修改输入，就每次传入副本。数组用 `numpy.testing.assert_array_equal` 检查值，用 `dtype` 比较类型。DataFrame 可以用 `pandas.testing.assert_frame_equal(..., check_exact=True)`。对浮点位模式有要求时，也检查 `float64` 数组的 `uint64` 视图。
3. **检查加速路径。** 提供 `enabled()` 的模块可返回兼容性检查结果。得到 `True` 后，具体调用仍须满足输入形状、数据类型等条件。安装补丁后数据相同，说明这个输入通过了输出对照。要区分加速与回退，可以运行对应测试或分开测量目标代码路径。
4. **分别测量准备和运行时间。** 把解析、建立索引、首次自检等一次性工作与后续查询分开计时，同时说明批量大小及返回形状。稠密数组与包含 Python 对象的字典有不同的内存布局和功能，应分别报告。

| 现象 · Symptom | 检查 · Check |
| --- | --- |
| 找不到 `bio_rs` 或 `bio_rs._core` | 用 `python -m pip show bio-rs` 检查当前解释器。激活构建扩展时使用的虚拟环境，或为当前解释器重新构建。 |
| `import bio_rs` 成功，导入适配器时报错 | 检查表中的上游依赖。已安装独立子包时，也运行 `python -m pip check`。 |
| `enabled()` 返回 `False` | 记录上游版本和来源。对照相关模块的版本条件和仓库中的测试。源码分支或自定义补丁可能触发回退。 |
| 同一小样本的测试结果没有变快 | 将自检与输入构建排除在计时区间外。确认输入进入目标路径，再增加样本量并比较相同输出。 |
| VCF 与链文件映射结果相差一个位置 | 核对 VCF 一基坐标和链文件查询的零基坐标，以及来源组装。 |
| 树距离矩阵占用内存过大 | 按叶子数估算 `8 × n²` 字节。只需若干指定点对时，选择上游提供的单对查询接口。 |

从仓库根目录运行所需模块的对照测试。按本页的表安装相应上游依赖后，再运行对应测试文件。未安装可选依赖时，有些模块会跳过，检查 pytest 的汇总以确认测试覆盖情况。

```bash
python -m pip install pytest
python -m pytest -q tests/test_newick.py tests/test_dendropy.py tests/test_obonet.py
python -m pytest -q tests/test_pyliftover.py tests/test_vcfpy.py
python -m pytest -q tests/test_goatools.py tests/test_phenograph.py tests/test_laptrack.py
python -m pytest -q tests/test_atomium.py tests/test_ihm.py tests/test_treeswift_gpl3.py
```

CI 的对照测试直接依赖版本集中记录在清单中。要复现该依赖组合，请在 Python 3.12 环境安装主包和所需的 GPL 子包，再用 `python -m pip install -r tests/requirements-parity.txt` 安装测试依赖。 [CI 工作流](../.github/workflows/ci.yml) · [依赖清单](../tests/requirements-parity.txt)

[适配器与上游库目录](LIBRARIES.md) · [路线图](ROADMAP.md) · [数学与物理推导](MATH_AND_PHYSICS.zh-CN.md) · [历史基准及运行条件](../bench/RESULTS.md)
