# bio-rs

**Rust (PyO3) acceleration for the Python biology stack.** · **给 Python 生物学工具库做 Rust 加速。**

bio-rs is the biology companion of [chem-rs](https://github.com/FelixJiashengFu/chem-rs) and
[thermokin-rs](https://github.com/FelixJiashengFu/thermokin-rs). It starts from a catalog of 334
biology Python libraries (what each one does: [docs/LIBRARIES.md](docs/LIBRARIES.md); tiers and plan:
[docs/ROADMAP.md](docs/ROADMAP.md)), keeps the ones whose time is
really spent in pure-Python loops, and moves exactly those loops to Rust. Every port is checked
against the upstream library on the same inputs and must give **identical** results (same
values bit for bit, same ordering, same exceptions), unless a README note says otherwise.

bio-rs 是 chem-rs、thermokin-rs 的生物学姊妹项目。它从 334 个生物学 Python 库的目录出发
（每个库做什么见 [docs/LIBRARIES.md](docs/LIBRARIES.md)，分级与计划见 [docs/ROADMAP.md](docs/ROADMAP.md)），只挑出时间真正耗在纯 Python 循环里的库，把这些循环搬到
Rust。每个移植都在同样的输入上与上游库逐一比对，要求结果**完全一致**（数值逐位相同、顺序相同、
报错相同），例外会在下文写明。

## Install · 安装

```bash
pip install maturin
maturin develop --release        # from the repository root · 在仓库根目录运行
pip install -e gpl               # optional GPL-2.0 adapters (propy3) · 可选的 GPL 适配层
pip install -e gpl3              # optional GPL-3.0 adapters (baltic, peptides, TreeSwift, toytree)
```

Each module patches its upstream library in place, or offers new faster functions:

```python
from bio_rs import atomium, dendropy, dnachisel, eon, goatools, ihm, laptrack, modlamp, newick, obonet, phenograph, pyliftover, pyvcf, pyvolve, sigprofiler, vcfpy
dendropy.install()      # DendroPy SES-MPD/MNTD null models run in Rust
dnachisel.install()     # DNA Chisel codon-usage matching, hairpin scan and k-mer sets in Rust
eon.install()           # EoN.Gillespie_SIR / Gillespie_SIS run in Rust
goatools.install()      # GOATOOLS classic enrichment: Fisher tests planned in Rust, get_terms in Rust
laptrack.install()      # LapTrack candidate matrices and track tables without pandas row loops
atomium.install()       # atomium: nearby_atoms and friends in linear time (no N x N distance matrix)
ihm.install()           # python-ihm: mmCIF loop rows formatted in Rust
modlamp.install()       # modlAMP auto/cross-correlation, arc and pI descriptors in Rust
newick.install()        # newick.loads / load / read parse in Rust
obonet.install()        # obonet.read_obo parses tag lines in Rust
phenograph.install()    # PhenoGraph builds its Jaccard kNN graph in Rust
pyliftover.install()    # pyliftover.LiftOver.convert_coordinate uses a Rust index
pyvcf.install()         # PyVCF3 (import vcf) parses the sample columns in Rust
pyvolve.install()       # pyvolve.Evolver evolves sites along each branch in Rust
sigprofiler.install()   # SigProfilerMatrixGenerator counts mutations without pandas .at
vcfpy.install()         # vcfpy.Reader parses the sample columns in Rust
taxa, D = dendropy.patristic_matrix(tree)   # new: dense patristic distance matrix

from bio_rs_gpl3 import baltic, peptides, toytree, treeswift    # GPL-3.0 package
baltic.install()        # linear-time baltic.make_tree and tree layout (both were quadratic)
peptides.install()      # Peptide.descriptors() and its 17 descriptor families via Rust
toytree.install()       # linear-time ToyTree._update (parsing big trees was quadratic)
leaves, D = treeswift.distance_matrix_array(tree)
```

每个模块提供 `install()` / `uninstall()`，就地替换上游函数；也有上游没有的新接口（例如
`patristic_matrix`、`LiftOver.lift_array`）。超出快速路径的输入（不常见的类型、极端坐标等）会自动
交还给上游原函数，所以行为与报错不变。

<!-- libraries:begin -->
## Libraries at a glance · 各个库是做什么的

What each of the 49 libraries bio-rs has looked at is for, and what bio-rs does with it. The other 285 libraries of the catalog, one line each, are in [docs/LIBRARIES.md](docs/LIBRARIES.md). Speed-ups are taken from the benchmark table below.

bio-rs 看过的 49 个库各自是做什么的，以及 bio-rs 对它们做了什么。目录里其余 285 个库每个一句话的说明见 [docs/LIBRARIES.md](docs/LIBRARIES.md)。加速倍数取自下面的基准表。

### Accelerated · 已加速（21）

| Library 库 | What it is for · 用途 | What bio-rs does · bio-rs 做了什么 | Speed-up 加速 |
|---|---|---|---|
| [pyliftover](https://pypi.org/project/pyliftover/) | Converts genome coordinates between assemblies using UCSC liftOver chain files (single points only); pure Python.<br>用 UCSC liftOver 链文件在不同基因组版本之间转换坐标（只支持单点）；纯 Python。 | Rust: the chain-file interval index and its lookups; adds batch and NumPy-array calls.<br>Rust：链文件的区间索引与查询；新增批量和 NumPy 数组接口。 | 2.2–19× |
| [DendroPy](https://pypi.org/project/DendroPy/) | Reads, writes, simulates and analyses phylogenetic trees and character data, including community phylogenetics (SES-MPD/MNTD).<br>读写、模拟和分析系统发育树与性状数据，也包括群落系统发育（SES-MPD/MNTD）。 | Rust: SES-MPD / SES-MNTD null models; adds `patristic_matrix`.<br>Rust：SES-MPD / SES-MNTD 零模型；新增 `patristic_matrix`。 | 1.3–630× |
| [obonet](https://pypi.org/project/obonet/) | Loads OBO-format ontologies (such as the Gene Ontology) into a NetworkX graph.<br>把 OBO 格式的本体（如基因本体 GO）读成 NetworkX 图。 | Rust: tag-line parsing (graph building stays in NetworkX).<br>Rust：标签行解析（建图仍由 NetworkX 完成）。 | 5.4× |
| [newick](https://pypi.org/project/newick/) | Reads and writes the Newick tree format (python-newick).<br>读写 Newick 树格式（python-newick）。 | Rust: tokenising and subtree splitting in `loads` / `load` / `read`.<br>Rust：`loads` / `load` / `read` 里的分词和子树拆分。 | 8.2× |
| [vcfpy](https://pypi.org/project/vcfpy/) | Reads and writes VCF files (including BGZF) in pure Python, with INFO and FORMAT fields as plain dicts.<br>纯 Python 读写 VCF（含 BGZF），INFO 和 FORMAT 字段是普通 dict，便于修改。 | Rust: sample-column parsing (`FORMAT` values and genotypes).<br>Rust：样本列（`FORMAT` 值和基因型）的解析。 | 3.4× |
| [PyVCF3](https://pypi.org/project/PyVCF3/) | VCF v4.0/4.1 parser for Python 3; the maintained fork of PyVCF (`import vcf`).<br>Python 3 的 VCF 4.0/4.1 解析器，是 PyVCF 的维护分支（`import vcf`）。 | Rust: sample-column parsing (`Reader._parse_samples`).<br>Rust：样本列解析（`Reader._parse_samples`）。 | 2.1× |
| [Pyvolve](https://pypi.org/project/Pyvolve/) | Simulates nucleotide, amino-acid and codon sequence evolution along a phylogeny under continuous-time Markov models.<br>在系统树上按连续时间马尔可夫模型模拟核苷酸、氨基酸和密码子序列的进化。 | Rust: the per-site evolution loop along each branch.<br>Rust：沿每条分支逐位点演化的循环。 | 8.4–14× |
| [modlAMP](https://pypi.org/project/modlamp/) | Peptide and protein descriptors, sequence generation and in silico peptide design/QSAR, built for antimicrobial peptides.<br>肽和蛋白序列的描述符、序列生成与计算机辅助肽设计/QSAR，最初为抗菌肽而做。 | Rust: auto/cross-correlation, arc and isoelectric-point descriptors.<br>Rust：自相关/互相关、arc 和等电点描述符。 | 22–112× |
| [PhenoGraph](https://pypi.org/project/PhenoGraph/) | Graph-based clustering of high-dimensional single-cell data: k-NN graph, Jaccard weights, then Louvain or Leiden communities.<br>高维单细胞数据的图聚类：先建 k 近邻图，用 Jaccard 加权，再做 Louvain 或 Leiden 社区发现。 | Rust: counting shared neighbours for the Jaccard-weighted graph.<br>Rust：Jaccard 加权图里共同近邻的计数。 | 8.9–42× |
| [GOATOOLS](https://pypi.org/project/goatools/) | Gene Ontology enrichment (Fisher tests with multiple-testing correction) and GO DAG utilities.<br>基因本体富集分析（Fisher 检验加多重检验校正）和 GO 有向无环图工具。 | Rust: the comparisons inside Fisher's exact test (SciPy still computes the p-values), and `get_terms`.<br>Rust：Fisher 精确检验里的大小比较（p 值仍由 SciPy 计算），以及 `get_terms`。 | 1.5–4.1× |
| [SigProfilerMatrixGenerator](https://pypi.org/project/SigProfilerMatrixGenerator/) | Builds the SBS, DBS and ID mutation-count matrices (the input to mutational-signature analysis) from variant files.<br>从变异文件生成 SBS、DBS、ID 突变计数矩阵（突变特征分析的输入）。 | Pure Python: dict-backed count tables instead of pandas `.at` reads and writes.<br>纯 Python：用字典计数表代替 pandas 的 `.at` 标量读写。 | 5.7× |
| [DNA Chisel](https://pypi.org/project/dnachisel/) | Optimises DNA sequences under constraints and objectives (codon optimisation, avoiding sites and hairpins, GC content, ...).<br>在约束与目标下优化 DNA 序列（密码子优化、避开酶切位点和发夹、GC 含量等）。 | Rust: codon-usage matching, hairpin scan and k-mer uniqueness checks.<br>Rust：密码子使用匹配、发夹扫描和 k-mer 唯一性检查。 | 2.2–6.2× |
| [LapTrack](https://pypi.org/project/laptrack/) | Tracks cells or particles across frames with the linear assignment (LAP) framework, including gap closing and track splitting/merging.<br>用线性分配（LAP）框架在帧间追踪细胞或粒子，支持间隙闭合与轨迹分裂/合并。 | Pure Python: array and list code instead of per-row pandas calls in gap closing, split/merge candidates and `tree_to_dataframe`.<br>纯 Python：间隙闭合、分裂/合并候选和 `tree_to_dataframe` 里用数组和列表代替逐行的 pandas 调用。 | 6.8–20× |
| [atomium](https://pypi.org/project/atomium/) | Reads, edits and writes macromolecular structures (.pdb, .cif, .mmtf) as chain, residue and atom objects, with spatial queries.<br>以链、残基、原子对象读取、编辑和写出大分子结构（.pdb、.cif、.mmtf），并支持空间邻近查询。 | Pure Python: `atoms_in_sphere` (behind `nearby_atoms` and friends) without the N×N distance matrix.<br>纯 Python：`atoms_in_sphere`（`nearby_atoms` 等的底层）不再构造 N×N 距离矩阵。 | 10–19× |
| [python-ihm](https://pypi.org/project/ihm/) | Reads and writes mmCIF and BinaryCIF files for integrative/hybrid modelling (IHM).<br>读写整合/杂合建模（IHM）的 mmCIF 与 BinaryCIF 文件。 | Rust: formatting of mmCIF loop rows in `ihm.dumper.write`.<br>Rust：`ihm.dumper.write` 里 mmCIF 循环表行的格式化。 | 2.3× |
| [EoN](https://pypi.org/project/EoN/) | Simulates SIR/SIS (and more general) epidemics on networks and solves the matching ODE approximations, on top of NetworkX.<br>在网络上模拟 SIR/SIS（及更一般的）流行病，并求解对应的常微分方程近似；基于 NetworkX。 | Rust: the event loops of `Gillespie_SIR` and `Gillespie_SIS`.<br>Rust：`Gillespie_SIR` 和 `Gillespie_SIS` 的事件循环。 | 470× |
| [propy3](https://pypi.org/project/propy3/) | Computes protein sequence descriptors: composition, autocorrelation, CTD, quasi-sequence-order and pseudo-amino-acid composition (Python 3 port of propy).<br>计算蛋白序列描述符：组成、自相关、CTD、准序列序和伪氨基酸组成（propy 的 Python 3 版本）。 | Rust: summing the residue-pair look-ups along the sequence in `GetALL` (adapter in the GPL-2.0 package `bio-rs-gpl`).<br>Rust：`GetALL` 里沿序列对残基对查表值求和（适配层在 GPL-2.0 包 `bio-rs-gpl` 里）。 | 50× |
| [baltic](https://pypi.org/project/baltic/) | Parses, manipulates and plots annotated phylogenetic trees, such as BEAST MCC trees.<br>解析、操作并绘制带注释的系统树，例如 BEAST 的 MCC 树。 | Pure Python: linear-time `make_tree` and branch-sorting layout (both were quadratic).<br>纯 Python：线性时间的 `make_tree` 和分支排序布局（原本都是二次的）。 | 6.1–9.1× |
| [peptides.py](https://pypi.org/project/peptides/) | Physicochemical properties, indices and descriptors for amino-acid sequences (a port of the R package Peptides).<br>氨基酸序列的理化性质、指数和描述符（R 包 Peptides 的移植）。 | Rust: all 102 scales of `Peptide.descriptors()` in one call.<br>Rust：`Peptide.descriptors()` 的 102 个标度一次算完。 | 40× |
| [toytree](https://pypi.org/project/toytree/) | Parses, plots and manipulates phylogenetic trees, with numerical and evolutionary analyses.<br>解析、绘制、操作系统发育树，并支持数值与进化分析。 | Pure Python: keys a dict by `id(node)` instead of `hash(repr(node))`, which made tree parsing quadratic.<br>纯 Python：字典改用 `id(node)` 作键，而不是 `hash(repr(node))`（后者让树解析变成二次）。 | 128× |
| [TreeSwift](https://pypi.org/project/treeswift/) | Parses, traverses and manipulates large rooted trees quickly (pure Python).<br>快速解析、遍历和操作大型有根树（纯 Python）。 | Rust: the pairwise distance computation; adds a NumPy-array `distance_matrix_array`.<br>Rust：两两距离的计算；新增返回 NumPy 数组的 `distance_matrix_array`。 | 2.3–43× |

### Measured and left alone · 实测后没有加速（28）

| Library 库 | What it is for · 用途 | Why it was left alone · 为什么没做 |
|---|---|---|
| [gfapy](https://pypi.org/project/gfapy/) | Parses, edits and writes GFA1/GFA2 sequence graphs (assembly, variation and splicing graphs).<br>解析、编辑和写出 GFA1/GFA2 序列图（组装图、变异图、剪接图）。 | Time goes to line objects whose fields are resolved through a dynamic `__getattribute__`; a Rust parser would still build the same objects.<br>时间花在靠动态 `__getattribute__` 取字段的行对象上；Rust 解析也得创建同样的对象。 |
| [PhyKIT](https://pypi.org/project/phykit/) | UNIX shell toolkit for processing and analysing phylogenomic data (alignments and trees).<br>处理和分析系统发育基因组数据（比对和树）的命令行工具集。 | Already uses NumPy: each command takes under 0.3 s.<br>本来就用 NumPy：每条命令不到 0.3 秒。 |
| [ETE Toolkit](https://pypi.org/project/ete3/) | Explores, annotates and visualises phylogenetic trees.<br>浏览、注释和可视化系统发育树。 | ETE 4 already does its tree work in Cython; ETE 3 no longer imports on Python 3.13.<br>ETE 4 的树操作已是 Cython；ETE 3 在 Python 3.13 上已无法导入。 |
| [pyfaidx](https://pypi.org/project/pyfaidx/) | Random access to FASTA subsequences through a samtools-compatible index.<br>通过兼容 samtools 的索引随机读取 FASTA 子序列。 | Already fast: index build 180 MB/s, random fetches about 10 µs.<br>已经够快：建索引约 180 MB/s，随机读取约 10 µs。 |
| [screed](https://pypi.org/project/screed/) | Loads FASTA/FASTQ sequences (short-read utilities from the khmer project).<br>读取 FASTA/FASTQ 序列（khmer 项目的短读段工具）。 | Already fast: 2.5 µs per FASTQ read.<br>已经够快：每条 FASTQ 读段约 2.5 µs。 |
| [CAI](https://pypi.org/project/CAI/) | Computes the Codon Adaptation Index (Sharp and Li, 1987).<br>计算密码子适应指数（Sharp 和 Li，1987）。 | About 0.3 ms per gene, mostly the `gmean` wrapper; a bit-identical replacement would have to reproduce NumPy's SIMD `log`/`exp`. 1.0.3 also no longer installs with current setuptools.<br>每个基因约 0.3 ms，大部分是 `gmean` 包装层；逐位一致得复现 NumPy 的 SIMD `log`/`exp`。1.0.3 也已装不上新版 setuptools。 |
| [Scrublet](https://pypi.org/project/scrublet/) | Detects doublets in single-cell RNA-seq data.<br>检测单细胞 RNA-seq 数据中的双细胞。 | Time is in annoy's C++ neighbour search.<br>时间花在 annoy（C++）的近邻搜索上。 |
| [Scanorama](https://pypi.org/project/scanorama/) | Integrates heterogeneous single-cell datasets by panoramic stitching.<br>用全景拼接整合异质的单细胞数据集。 | annoy (C++), scikit-learn and NumPy dominate; replacing `intervaltree` made `integrate` only 1.17× faster.<br>时间主要在 annoy（C++）、scikit-learn 和 NumPy；换掉 `intervaltree` 只让 `integrate` 快 1.17×。 |
| [BBKNN](https://pypi.org/project/bbknn/) | Builds a batch-balanced k-nearest-neighbour graph for integrating single-cell batches.<br>构建批次平衡的 k 近邻图，用于整合单细胞批次。 | Time is in annoy's C++ neighbour search.<br>时间花在 annoy（C++）的近邻搜索上。 |
| [Palantir](https://pypi.org/project/palantir/) | Infers pseudotime and cell-fate probabilities along differentiation trajectories.<br>沿分化轨迹推断伪时间和细胞命运概率。 | Already vectorised: 5,000 cells in 1.2 s.<br>已经向量化：5,000 个细胞 1.2 秒。 |
| [CellTypist](https://pypi.org/project/celltypist/) | Annotates cell types in scRNA-seq data with logistic-regression models (built-in or custom).<br>用逻辑回归模型（内置或自定义）注释 scRNA-seq 数据的细胞类型。 | Time is in scikit-learn, numba and scanpy.<br>时间花在 scikit-learn、numba 和 scanpy 上。 |
| [gffpandas](https://pypi.org/project/gffpandas/) | Reads GFF3 annotations into pandas data frames.<br>把 GFF3 注释读入 pandas 数据框。 | Time is in pandas: 200,000 GFF lines in 0.2 s.<br>时间在 pandas 里：20 万行 GFF 0.2 秒。 |
| [PyDESeq2](https://pypi.org/project/pydeseq2/) | Differential expression analysis for RNA-seq counts, a Python implementation of DESeq2.<br>RNA-seq 计数数据的差异表达分析，DESeq2 的 Python 实现。 | About 6 ms per gene in SciPy's L-BFGS-B, LAPACK and special functions, which cannot be matched bit for bit; it has its own `n_cpus` parallelism.<br>每个基因约 6 ms 花在 SciPy 的 L-BFGS-B、LAPACK 和特殊函数上，无法逐位复现；它自带 `n_cpus` 并行。 |
| [pydna](https://pypi.org/project/pydna/) | Simulates cloning, PCR, restriction digests and homologous-recombination/Gibson assembly on double-stranded DNA.<br>对双链 DNA 模拟克隆、PCR、酶切以及同源重组/Gibson 组装。 | Assembly uses the C extension `pydivsufsort` and Biopython regexes: a 5-fragment assembly takes 0.06 s.<br>组装用 C 扩展 `pydivsufsort` 和 Biopython 正则：5 片段组装 0.06 秒。 |
| [DnaCauldron](https://pypi.org/project/dnacauldron/) | Simulates Golden Gate, Gibson and other DNA cloning assemblies.<br>模拟 Golden Gate、Gibson 等 DNA 克隆组装。 | Simulates assemblies in 0.06 s on top of Biopython and networkx.<br>组装模拟 0.06 秒，底层是 Biopython 和 networkx。 |
| [GoldenHinges](https://pypi.org/project/goldenhinges/) | Finds sets of compatible overhangs, and the cut points that produce them, for multipart assembly such as Golden Gate.<br>为 Golden Gate 等多片段组装找出相互兼容的粘性末端集合，以及产生它们的切割位置。 | Needs the Numberjack C++ solver.<br>依赖 Numberjack 这个 C++ 求解器。 |
| [geneblocks](https://pypi.org/project/geneblocks/) | Compares DNA sequences: finds common blocks in a group of sequences and the differences between two.<br>比较 DNA 序列：找出一组序列的共同区块，以及两条序列之间的差异。 | `DiffBlocks` and `CommonBlocks` call the external NCBI BLAST program.<br>`DiffBlocks` 和 `CommonBlocks` 要调用外部的 NCBI BLAST 程序。 |
| [genedom](https://pypi.org/project/genedom/) | Domesticates genetic parts: edits their sequences to fit an assembly standard and writes reports.<br>遗传元件“驯化”：修改序列使其符合组装标准，并生成报告。 | Thin wrapper: runs DNA Chisel, then renders PDF reports (weasyprint, tinycss2, fontTools), so it inherits the DNA Chisel speed-up.<br>薄封装：先跑 DNA Chisel 再渲染 PDF 报告（weasyprint、tinycss2、fontTools），自动享受 DNA Chisel 的加速。 |
| [saboteurs](https://pypi.org/project/saboteurs/) | Detects bad elements ("weakest links") from success/failure data, e.g. DNA parts behind failed assemblies.<br>从成功/失败数据中找出有问题的元素（“最薄弱环节”），例如导致组装失败的 DNA 元件。 | Time is in SciPy's L-BFGS-B and scikit-learn; the logical analysis takes 4 ms for 600 groups.<br>时间在 SciPy 的 L-BFGS-B 和 scikit-learn；逻辑分析 600 组只要 4 ms。 |
| [trackpy](https://pypi.org/project/trackpy/) | Locates particles in images and links them into trajectories (Crocker-Grier).<br>在图像中定位粒子并连成轨迹（Crocker-Grier 算法）。 | numba code: `link` takes 0.27 s for 60,000 points; `locate` runs in SciPy and numba.<br>numba 代码：`link` 链接 6 万个点 0.27 秒；`locate` 在 SciPy 和 numba 里。 |
| [Skan](https://pypi.org/project/skan/) | Analyses skeleton images of thin, network-like objects: branches, junctions and lengths.<br>分析细长网络状物体的骨架图像：分支、交点和长度。 | numba: 38,000 skeleton pixels in 0.06 s.<br>numba：3.8 万个骨架像素 0.06 秒。 |
| [Elephant](https://pypi.org/project/elephant/) | Analyses neurophysiological data: spike trains, LFP and analog signals.<br>分析神经电生理数据：峰电位序列、LFP 和模拟信号。 | Statistics, correlations, synchrony and assembly detection take milliseconds to under a second.<br>统计、相关、同步度和细胞集群检测都在毫秒到亚秒级。 |
| [pingouin](https://pypi.org/project/pingouin/) | Statistics on pandas: ANOVA, post-hoc tests, correlations, regression, effect sizes and power.<br>基于 pandas 的统计包：方差分析、事后检验、相关、回归、效应量和功效分析。 | 2-3 ms per call, spent building pandas result tables around SciPy.<br>每次调用 2–3 ms，花在围绕 SciPy 构建 pandas 结果表上。 |
| [MedPy](https://pypi.org/project/MedPy/) | Medical (high-dimensional) image processing, with metrics and graph-cut tools.<br>医学（高维）图像处理，含评价指标与图割工具。 | Distance metrics sit in SciPy's distance transform (0.46 s on 860,000 voxels); the graph cut is a compiled extension.<br>距离度量在 SciPy 的距离变换里（86 万体素 0.46 秒）；图割是已编译的扩展。 |
| [PeptideBuilder](https://pypi.org/project/PeptideBuilder/) | Builds model peptide structures from specified backbone and side-chain geometry (needs Biopython).<br>按指定的主链和侧链几何构建模型肽结构（依赖 Biopython）。 | 80% of the time is Biopython's `Vector.__pow__` (three `numpy.linalg.det` calls per cross product); a bit-identical result would mean reproducing OpenBLAS's LU factorisation on every CPU.<br>80% 的时间在 Biopython 的 `Vector.__pow__`（每个叉积三次 `numpy.linalg.det`）；要逐位一致就得在每种 CPU 上复现 OpenBLAS 的 LU 分解。 |
| [pdbeccdutils](https://pypi.org/project/pdbeccdutils/) | Parses and processes small molecules from the wwPDB chemical component dictionary (PDBe).<br>解析并处理 wwPDB 化学组分字典（PDBe）里的小分子。 | About 1.75 ms per 47-atom component, spent in RDKit sanitisation and gemmi.<br>每个 47 原子的组分约 1.75 ms，花在 RDKit 的 sanitize 和 gemmi 上。 |
| [DockQ](https://pypi.org/project/dockq/) | Quality measure for docking models of proteins, nucleic acids and small molecules.<br>蛋白质、核酸和小分子对接模型的质量评分。 | Interface analysis is Cython plus NumPy: 0.07 s for two 4,152-atom chains.<br>界面分析是 Cython 加 NumPy：两条 4152 原子链 0.07 秒。 |
| [pdb_numpy](https://pypi.org/project/pdb-numpy/) | Reads, edits and writes PDB/mmCIF coordinates with NumPy; deprecated upstream in favour of pdb_cpp.<br>用 NumPy 读取、编辑和写出 PDB/mmCIF 坐标；上游已弃用，改推荐 pdb_cpp。 | Already parses with Cython: 41,520 atoms in 0.22 s.<br>解析已是 Cython：41,520 个原子 0.22 秒。 |
<!-- libraries:end -->

## What is accelerated · 加速了什么

Measured with `python bench/run_benchmarks.py` (best of 3 interleaved rounds, Python 3.13, 4-core cloud VM, 2026-11-27):

| Library 库 | What 内容 | upstream | bio-rs | speed-up |
|---|---|---|---|---|
| pyliftover 0.4.1 | `convert_coordinate`, 200k queries | 1.17 s | 0.54 s | 2.2× |
| | `convert_coordinates` batch (new) | 1.33 s | 0.17 s | 8.0× |
| | `lift_array` NumPy best-hit lift (new) | 1.09 s | 0.058 s | 19× |
| DendroPy 5.1.3 | `phylogenetic_distance_matrix`, 1,500 taxa, identical dicts | 8.3 s | 6.3 s | 1.3× |
| | `patristic_matrix` (new), 1,500 taxa | 8.7 s | 0.014 s | 630× |
| | SES-MPD null model, 200 taxa × 3 communities × 1,000 replicates | 17.0 s | 0.079 s | 220× |
| obonet 1.3 | `get_sections` (used by `read_obo`), 360k lines | 1.27 s | 0.23 s | 5.4× |
| newick 1.11 | `loads`, 20,000 leaves | 0.62 s | 0.076 s | 8.2× |
| vcfpy 0.14 | `Reader`, 5,000 records × 100 samples | 2.72 s | 0.80 s | 3.4× |
| PyVCF3 1.0.4 | `vcf.Reader`, 5,000 records × 100 samples | 2.11 s | 1.01 s | 2.1× |
| Pyvolve 1.1 | `Evolver`, 50 taxa × 2,000 nucleotide sites | 2.11 s | 0.15 s | 14× |
| | `Evolver`, 50 taxa × 300 codons (GY) | 0.50 s | 0.060 s | 8.4× |
| modlAMP 4.3.3 | `calculate_crosscorr(7)`, 3,000 peptides, z5 scale (upstream on 4 cores via joblib) | 0.42 s | 0.0097 s | 43× |
| | `calculate_autocorr(7)`, 3,000 peptides, z5 scale | 0.15 s | 0.0069 s | 22× |
| | `calculate_arc()`, 3,000 peptides, peparc scale | 0.70 s | 0.014 s | 49× |
| | `GlobalDescriptor.isoelectric_point()`, 3,000 peptides | 0.31 s | 0.0027 s | 112× |
| PhenoGraph 1.5.7 | Jaccard graph, 20,000 cells, k=30, default (multiprocessing) | 1.28 s | 0.14 s | 8.9× |
| | Jaccard graph, `n_jobs=1` | 4.33 s | 0.10 s | 42× |
| GOATOOLS 1.6.9 | `run_study`, 20,000 genes, 44,550 GO IDs, 400-gene study, two-sided Fisher | 5.68 s | 1.85 s | 3.1× |
| | `run_study`, 2,000-gene study | 8.62 s | 2.08 s | 4.1× |
| | `run_study`, 400-gene study, `alternative="greater"` | 1.75 s | 1.20 s | 1.5× |
| | `get_terms`, 20,000-gene population (run when a study object is created) | 1.69 s | 0.86 s | 2.0× |
| SigProfilerMatrixGenerator 1.6.0 | `SigProfilerMatrixGeneratorFunc`, 10 samples, 200,000 variants (SBS, DBS, ID matrices) | 10.7 s | 1.88 s | 5.7× |
| DNA Chisel 3.2.16 | `resolve_constraints()` + `optimize()`, 3,000 codons, `CodonOptimize(method="match_codon_usage")` | 19.3 s | 3.13 s | 6.2× |
| | same, 3,000 codons, `AvoidHairpins` as constraint and objective | 3.87 s | 1.67 s | 2.3× |
| | same, 3,000 codons, `UniquifyAllKmers(10)` constraint | 22.8 s | 10.3 s | 2.2× |
| LapTrack 0.17.1 | `predict_dataframe`, 200 frames × 150 cells (28,513 detections), gap closing | 14.2 s | 1.27 s | 11× |
| | `predict` (coordinates only), same data | 3.74 s | 0.55 s | 6.8× |
| | `tree_to_dataframe`, same data | 11.3 s | 0.57 s | 20× |
| atomium 1.0.11 | `Atom.nearby_atoms(8)` × 5 calls, 4,152 atoms | 0.36 s | 0.036 s | 10× |
| | `Atom.nearby_atoms(8)` × 5 calls, 8,303 atoms | 1.46 s | 0.078 s | 19× |
| python-ihm 2.13 | `ihm.dumper.write` to mmCIF, 40,000 atoms | 0.78 s | 0.34 s | 2.3× |
| EoN 2.0 | `Gillespie_SIR`, 10,000 nodes | 12.5 s | 0.027 s | 470× |
| | `Gillespie_SIS`, 2,000 nodes, `tmax=5` | 1.85 s | 0.0039 s | 470× |
| propy3 2.0.1 (GPL-2.0, `bio-rs-gpl`) | `GetALL`, 500-residue protein | 3.02 s | 0.060 s | 50× |
| baltic 1.0 (GPL-3.0, `bio-rs-gpl3`) | `make_tree`, 20,000 tips | 1.02 s | 0.17 s | 6.1× |
| | `sort_branches` (layout), 20,000 tips | 1.82 s | 0.20 s | 9.1× |
| peptides 0.5 (GPL-3.0, `bio-rs-gpl3`) | `Peptide.descriptors()`, 300 peptides × 300 aa | 0.95 s | 0.024 s | 40× |
| toytree 3.0 (GPL-3.0, `bio-rs-gpl3`) | `toytree.tree(newick)`, 20,000 tips | 63.2 s | 0.49 s | 128× |
| TreeSwift 1.1 (GPL-3.0, `bio-rs-gpl3`) | `distance_matrix()` dict, 2,000 leaves | 1.12 s | 0.49 s | 2.3× |
| | `distance_matrix_array` (new), 2,000 leaves | 1.05 s | 0.025 s | 43× |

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

- **newick** (python-newick): the character tokenizer, the subtree splitting and the node
  fields are ported; the `newick.Node` objects are created with exactly the attributes
  `Node.__init__` gives them. 300,000 random strings (valid and broken) gave identical trees
  or identical errors. The remaining time is creating the Python objects.
  newick：分词、拆分子树和节点字段都在 Rust 里完成，再按 `Node.__init__` 的方式创建节点；30 万条随机输入
  （合法和非法）结果或报错与上游完全一致。
- **vcfpy**: the sample columns (`FORMAT` values and genotypes), which take ~80 % of reading
  time for multi-sample VCFs, are parsed in Rust; values Rust cannot be sure about (escapes,
  `nan`, `int(" 5")`, ...) are converted by vcfpy's own function, so warnings and errors are
  unchanged. INFO, ALT and the record itself are still vcfpy's Python code.
  vcfpy：多样本 VCF 约 80% 的时间花在样本列，这部分在 Rust 里解析；没把握的值仍交给 vcfpy 自己转换，
  警告与报错不变。
- **PyVCF3**: same idea for `Reader._parse_samples` (PyVCF3 wheels do not ship its Cython
  helper, so this loop is pure Python). The `CallData` tuples and `_Call` objects are the same;
  numbers Rust is not sure about go through Python's `int`/`float`, and values PyVCF3 would reject
  are handed back to PyVCF3 so it raises its own error. 4,300 random VCFs gave identical
  results. The sample loop itself is 3.5× faster; end to end it is 2.1× because every call
  points back at its record, and collecting those reference cycles costs the same either way.
  PyVCF3：同样把 `Reader._parse_samples` 放进 Rust（PyVCF3 的 wheel 不带 Cython 加速，这段是纯 Python）。
  `CallData` 和 `_Call` 完全相同；没把握的数字交给 Python 的 `int`/`float`，PyVCF3 会报错的值交还给 PyVCF3。
  4300 个随机 VCF 结果一致。样本循环本身快 3.5×；但每个 call 都引用回所属记录，回收这些循环引用的开销
  两边一样，所以整体是 2.1×。
- **Pyvolve**: with the default `algorithm=0`, every site on every branch is
  `deepcopy(site)` plus `_generate_prob_from_unif`, which calls `np.sum` on the matrix row and
  `rng.uniform(0, 1)`. That loop runs in Rust: new `Site` objects are built the way `deepcopy`
  builds them, the uniform numbers come from the `Evolver`'s own NumPy `Generator` with NumPy's
  algorithm, and states are picked with the same running sum, so alignments, ancestral
  sequences, substitution counts and the generator state are identical (checked for all four
  NumPy bit generators). Matrix exponentiation, substitution counting and shuffling are still
  Pyvolve's code; the Gillespie `algorithm=1` is left to Pyvolve.
  Pyvolve：默认算法下，每条枝上的每个位点都要 `deepcopy` 再调用 `_generate_prob_from_unif`
  （其中有 `np.sum` 和 `rng.uniform`）。这段循环放进 Rust：按 `deepcopy` 的方式建新 `Site`，
  直接从 `Evolver` 自己的 NumPy `Generator` 按 NumPy 算法取均匀随机数，用同样的累加顺序选状态，
  所以序列、祖先序列、替换计数和随机数状态都完全一致（四种 NumPy 位生成器都验证过）。
  矩阵指数、替换计数和打乱仍是 Pyvolve 自己的代码；Gillespie 算法（`algorithm=1`）仍走 Pyvolve。
- **modlAMP**: `calculate_autocorr` / `calculate_crosscorr` send each peptide through joblib to
  pure-Python loops that multiply scale values and add them with the builtin `sum()`. Most
  modlAMP scales mix `int` and `float` values, and `sum()` adds int products exactly until the
  first float product, then switches to floats (with Neumaier compensation on Python ≥ 3.12 but
  not for the int products that follow). The Rust kernel follows exactly that arithmetic, checked
  on Python 3.11 and 3.13, on all 27 built-in scales and on random mixed scales, so the
  descriptor arrays are identical bit for bit. `calculate_arc` walks the 18 helical-wheel
  positions with NumPy scalar indexing; Rust takes the same branches. `isoelectric_point`
  recounts the residues for every bisection step; Rust counts once and repeats the same
  bisection, which only needs the sign of `round(charge, 3)` (positive exactly when
  `charge >= 0.0005`). Both the correlation and pI paths run a self-test against modlAMP on
  first use, and anything upstream would reject (window longer than a peptide, unknown residue,
  unusual scale values) is handed back to modlAMP. Sequences run in parallel; every value is
  computed by one thread in upstream's order, so results do not depend on the thread count. The
  thread pool is only used by the process that started it, so code forked by `multiprocessing`
  (the Linux default) runs the same kernels on one thread instead of waiting for threads that
  were not copied.
  modlAMP：自相关/互相关描述符逐条经 joblib 调用纯 Python 循环，标度值相乘后用内置 `sum()` 相加。
  modlAMP 的标度大多是 `int` 和 `float` 混合，`sum()` 会先精确累加整数乘积，遇到第一个浮点乘积后才
  转为浮点（Python ≥ 3.12 对浮点项做 Neumaier 补偿，但之后的整数项不补偿）。Rust 内核严格复现这套算术，
  在 Python 3.11 和 3.13、27 个内置标度和随机混合标度上验证，结果逐位一致。`calculate_arc` 原本用 NumPy
  标量索引遍历螺旋轮的 18 个位置，Rust 走同样的分支。`isoelectric_point` 每一步二分都重新数一遍残基，
  Rust 只数一次、重复同样的二分；二分只看 `round(charge, 3)` 的符号（`charge >= 0.0005` 时恰为正）。
  相关和 pI 两条路径首次使用时都会与 modlAMP 自检；上游会报错的输入（窗口比肽段长、未知残基、特殊标度值）
  交还 modlAMP。多条序列并行计算，但每个值由一个线程按上游顺序算出，结果与线程数无关。线程池只在创建它的进程里使用；`multiprocessing` fork 出的子进程改为单线程计算，不会因线程未被复制而卡住。
- **PhenoGraph**: every kNN edge `i → j` is weighted by `len(set(idx[i]) & set(idx[j]))`, a
  Python generator per edge (`n_jobs=1`) or a `multiprocessing.Pool` that ships the whole
  neighbour matrix with its tasks (the default). Rust counts the shared neighbours on sorted rows
  and does the same divisions, and the patched kernels return the same arrays, list and
  `lil_matrix` round trip, so graphs, communities and modularity are identical. Leiden itself
  (C++) is untouched, so a whole `phenograph.cluster` run on 20,000 cells goes from 6.5 s to 4.8 s
  by default and from 11.7 s to 5.3 s with `n_jobs=1`.
  PhenoGraph：每条 kNN 边都要算 `len(set(idx[i]) & set(idx[j]))`，单进程时是逐边的 Python 生成器，默认则用
  `multiprocessing.Pool`，每个任务都要复制整个近邻矩阵。Rust 在排序后的行上数共同近邻、做同样的除法，
  返回的数组、列表和 `lil_matrix` 往返都与上游相同，所以图、聚类和模块度完全一致。Leiden（C++）不变，
  因此 2 万细胞的完整 `phenograph.cluster` 默认从 6.5 秒降到 4.8 秒，`n_jobs=1` 时从 11.7 秒降到 5.3 秒。
- **GOATOOLS**: `run_study` scores every GO term with `scipy.stats.fisher_exact`. In SciPy's
  two-sided test most of the time goes to Boost's hypergeometric pmf at the mode, at one end of the
  support and at every probe of a binary search, and each of those values is only compared with
  `pmf(a) · (1 + 1e-14)`. The Rust kernel decides the comparisons from the exact term ratios
  `pmf(k+1)/pmf(k)`, summed as logarithms with a running bound on their rounding error, and trusts
  one only when it is clear by 1e-7 plus twice that bound (Boost and the ratios agree to about
  1e-10). It returns which branch SciPy takes and where its search lands; the values the p-value is
  made of (`pmf(a)` and one or two `cdf`/`sf` tails) are then computed by SciPy's own `hypergeom`
  on whole arrays, which gives the bits of SciPy's scalar calls. Near ties and tables with
  `pmf(a) < 1e-290` go to `fisher_exact` itself. The fast path checks that the run uses GOATOOLS'
  own `FisherScipyStats` and that SciPy's code matches the releases it was verified on (1.11 to
  1.18, by source fingerprint; tests pass on 1.14, 1.16 and 1.18), and self-tests once.
  `get_terms` builds the same sets in the same order, but looks each GO ID up once. The `elim`
  algorithm, other p-value functions and odd inputs run GOATOOLS' code.
  GOATOOLS：`run_study` 对每个 GO 词条调用 `scipy.stats.fisher_exact`。SciPy 双侧检验的大部分时间花在
  Boost 超几何 pmf 上：众数处、支撑集一端、二分查找的每一步各算一次，而这些值只用来和
  `pmf(a) · (1 + 1e-14)` 比大小。Rust 内核用精确的相邻项比值 `pmf(k+1)/pmf(k)` 取对数累加，并随时
  跟踪舍入误差上界，只有当差距超过 1e-7 加两倍误差界时才采信比较结果（Boost 与比值法相差约 1e-10）。
  它给出 SciPy 会走哪个分支、二分落在哪里；真正构成 p 值的 `pmf(a)` 和一两个 `cdf`/`sf` 尾部仍由
  SciPy 自己的 `hypergeom` 以整个数组计算，与逐个标量调用的结果逐位相同。接近相等的情形和
  `pmf(a) < 1e-290` 的表交还 `fisher_exact`。快速路径会确认使用的是 GOATOOLS 自带的 `FisherScipyStats`，
  且 SciPy 源码与验证过的版本（1.11–1.18，按源码指纹；在 1.14、1.16、1.18 上跑过测试）一致，并在首次使用时自检。
  `get_terms` 以同样顺序构建同样的集合，只是每个 GO ID 只查一次。`elim` 算法、其他 p 值函数和非常规输入仍走 GOATOOLS。
- **SigProfilerMatrixGenerator**: every SNV, DBS and indel is classified in Python and recorded
  with `matrix.at[mutation_type, sample] += 1` on a pandas DataFrame, and those scalar `.at`
  reads and writes were most of the run. The patch leaves upstream's classification code as it is
  and only hands it count tables whose `.at` is a dict lookup on the same labels (a missing label
  raises `KeyError` exactly where pandas does, so the same mutations are skipped); the counts are
  written back into the original DataFrames, one assignment per sample, when upstream returns or
  raises. Matrices and every output file are identical (checked with `seqInfo`, `chrom_based` and
  `tsb_stat`). This is pure Python: the cost was pandas' scalar access, not arithmetic.
  SigProfilerMatrixGenerator：每个 SNV、DBS 和 indel 在 Python 里分类后，用 `matrix.at[类型, 样本] += 1`
  记到 pandas DataFrame 上，这些标量 `.at` 读写占了大部分时间。补丁不改上游的分类代码，只给它换上以同样
  标签做字典查找的计数表（标签不存在时与 pandas 在同一位置抛 `KeyError`，所以跳过的突变也相同），上游返回或
  抛错时再按样本列一次写回原 DataFrame。矩阵和所有输出文件完全一致（`seqInfo`、`chrom_based`、`tsb_stat`
  都验证过）。这是纯 Python：瓶颈是 pandas 的标量访问，而不是计算。
- **DNA Chisel**: `CodonOptimize(method="match_codon_usage")` is evaluated on the whole window for
  every candidate variant, because the objective cannot be localised, and each evaluation counts
  codons, compares frequencies and builds a `Location` for every over-represented codon with
  Python dicts and lists. `AvoidHairpins` slices and searches two strings at every position, and
  `UniquifyAllKmers.localized` extracts every k-mer outside the window being changed. Those loops
  run in Rust, with the same float operations in the same order, so scores are the same floats
  (the `int` 0 where upstream keeps it) and locations hold the same `numpy.int64` values. While
  the optimisers only need scores, a plain codon-usage objective is scored without building its
  locations, but upstream's `np.random.shuffle` of that list is still made on a list of the same
  length, so the global NumPy random state advances identically. Optimised sequences, every
  evaluation's score, message and locations, and the random state after a run are identical;
  subclasses, patched methods, non-ASCII or non-`str` sequences and tables holding anything but
  plain `float`/`int` run upstream's code, and the upstream version is checked by fingerprinting
  the syntax trees of the functions being reproduced (3.2.12 – 3.2.16 so far).
  DNA Chisel：`CodonOptimize(method="match_codon_usage")` 这个目标无法局部化，每个候选变体都要在整个窗口上
  重新评估，而每次评估都用 Python 的字典和列表统计密码子、比较频率，并为每个过度使用的密码子建一个 `Location`。
  `AvoidHairpins` 在每个位置切片并搜索两条字符串，`UniquifyAllKmers.localized` 则把改动窗口以外的所有 k-mer
  都取一遍。这些循环改在 Rust 里按同样顺序做同样的浮点运算，因此分数是同样的浮点数（上游保持整数 0 的地方也一样），
  位置里仍是同样的 `numpy.int64`。优化器只需要分数时，纯密码子使用目标不再构建位置列表，但上游对该列表的
  `np.random.shuffle` 仍按同样长度调用，所以 NumPy 全局随机状态的推进完全一致。优化后的序列、每项评估的分数、
  说明文字和位置，以及运行结束后的随机数状态都逐位一致；子类、被改过的方法、非 ASCII 或非 `str` 序列，
  以及含非普通 `float`/`int` 的密码子表都走上游代码，上游版本通过被复现函数的语法树指纹确认（目前 3.2.12 – 3.2.16）。
- **LapTrack**: the time is in pandas, not arithmetic. Gap closing and split/merge candidates run
  one `DataFrame.apply` or `iterrows` per track segment, `coo_matrix_builder.append` copies its whole
  array on every call, `sum(list_of_lists, [])` is quadratic, and `tree_to_dataframe` executes
  `track_df.loc[(frame, index), column] = value` once per node. These do the same work on arrays
  and lists: `cdist`, `np.unique`, the cost-matrix builder and the LAP solver are still called as
  upstream calls them, row by row with the same arguments, and each sparse matrix is built in one
  pass from the entries upstream appends one at a time (same order, same `float32` rounding). The
  tree (nodes, edges and neighbours in the same order and with the same element types) and the three
  result tables (values, dtypes, index) are identical, checked on plain, splitting/merging, gap-heavy
  and `connected_edges` problems, other metrics (including a callable), 1–3 dimensions, empty
  frames and mixed dtypes; six deliberately introduced bugs were each caught by the tests. The
  replacements run only on the serial path with an ordinary segment table and one coordinate dtype;
  anything else, and any LapTrack whose source differs from the checked 0.17.0/0.17.1 (the functions are
  fingerprinted), runs upstream's code. `tree_to_dataframe` is replaced on 0.17.1 only (0.17.0 had other
  code). Pure Python, no Rust: what remains is networkx graph construction.
  LapTrack：时间花在 pandas 而不是计算上。间隙闭合与分裂/合并候选对每个轨迹片段做一次 `DataFrame.apply` 或
  `iterrows`，`coo_matrix_builder.append` 每次调用都复制整个数组，`sum(list_of_lists, [])` 是二次的，
  `tree_to_dataframe` 对每个节点执行一次 `track_df.loc[(frame, index), 列] = 值`。这些改成数组与列表上的同样操作：
  `cdist`、`np.unique`、代价矩阵构造器和 LAP 求解器仍按上游的方式逐行、用同样的参数调用，每个稀疏矩阵按上游逐条追加的
  顺序一次建成（`float32` 取整相同）。轨迹树（节点、边与邻居的顺序和元素类型）以及三张结果表（值、dtype、索引）完全一致，
  测试覆盖普通、分裂/合并、多间隙与 `connected_edges` 问题，其他度量（含可调用对象）、1–3 维、空帧和混合 dtype；
  故意引入的 6 种错误都被测试抓到。替换只在串行路径、普通片段表且坐标 dtype 一致时使用，其余情况，
  以及源码与检查过的 0.17.0/0.17.1 不同的 LapTrack（函数做了指纹校验），都走上游代码。`tree_to_dataframe` 只在 0.17.1 上替换
  （0.17.0 的代码不同）。纯 Python、没有 Rust：剩下的时间在 networkx 建图。
- **atomium**: `Atom.nearby_atoms`, `nearby_hets`, `nearby_chains` and everything else that asks "what is near this"
  go through `atoms_in_sphere`, which in atomium 1.0.11 builds `np.tile(location, [N, 1])`, runs `cdist` on two N x 3
  arrays and keeps row 0 of the N x N result. That is 8 N^2 bytes: 8,303 atoms take 0.3 s per call, and a model of 41,520
  atoms asks for 12.8 GiB per call (a `MemoryError` unless that much memory is free) (atomium 1.0.10 and earlier compared atom by atom; the optimised
  distance grid avoids this only if `optimise_distances()` was called). The replacement selects the candidate atoms
  exactly as upstream does and calls `cdist` with the one query point, so every distance is the same pairwise evaluation
  as upstream's row 0 (tested bit for bit over sizes, scales, infinities and nans) and the same atoms come back, including
  atoms exactly at the radius. Odd inputs (no atoms selected, a query point that is not three numbers) and any other
  atomium version run upstream's code (the function and `Atom.location` are fingerprinted). Pure Python, no Rust; a
  41,520-atom model now answers in about 0.1 s. Worth reporting upstream: the fix is one line.
  atomium：`Atom.nearby_atoms`、`nearby_hets`、`nearby_chains` 等所有"附近有什么"的查询都走 `atoms_in_sphere`。
  1.0.11 里它把查询点复制 N 份，对两个 N×3 数组做 `cdist`，只取 N×N 结果的第 0 行，占 8N² 字节：8,303 个原子每次调用 0.3 秒，
  41,520 个原子的模型每次调用要 12.8 GiB，除非机器空闲内存足够，否则直接 `MemoryError`（1.0.10 及更早版本是逐原子比较；只有调用过 `optimise_distances()` 才走距离网格）。
  替换版按上游的方式选出候选原子，再用单个查询点调用 `cdist`，每个距离与上游第 0 行是同一次成对计算（对不同大小、量级、无穷与 NaN
  逐位验证），返回的原子相同，包括恰好落在半径上的原子。异常输入（没有选中原子、查询点不是三个数）以及其他版本的 atomium
  都走上游代码（对该函数和 `Atom.location` 做了指纹校验）。纯 Python、没有 Rust；41,520 原子的模型现在约 0.1 秒答完。值得向上游报告：改动只有一行。
- **python-ihm**: `ihm.dumper.write` sends every row of every table through `_CifLoopWriter.write`, which makes a
  `_LineWriter` per row and then, per value, calls `_repr` (a chain of `isinstance`/`startswith` tests), counts columns and
  calls `fh.write`: about two thirds of the time of a 40,000-atom dump. `br-ihm` builds the text of a whole row in Rust: plain strings as
  they are, other strings through Python's own `repr`, floats as `"%.3f"` (or `"%.3g"` below 1e-3; Rust's correctly rounded
  conversion gives the same digits, ties included), ints, `YES`/`NO`, `.` for `None`, tokens joined by one space and wrapped before
  column 80, strings with a newline as `;` text fields. Anything else (numpy numbers, `ihm.unknown`, ...) is converted by the writer's own
  `_repr`, and a row with a `str` subclass, an invalid string or an exception goes to upstream's code, so it is written, or
  fails, as before. The output is byte for byte upstream's, checked on random floats from every exponent, random strings,
  text fields, wrap boundaries, whole dumps with citations, software and models, the variants of python-ihm 2.0-2.10, 2.11-2.12 and 2.13, and
  python-ihm's own test suite (the same 835 tests pass with and without the patch; the 63 that need data files or a network fail in both). The writer itself is 3.4x faster per row; the whole
  dump is 2.3x because the dumper's own Python (building the row dicts, checking the model) stays.
  python-ihm：`ihm.dumper.write` 把每张表的每一行送进 `_CifLoopWriter.write`：每行新建一个 `_LineWriter`，每个值调用 `_repr`
  （一串 `isinstance`/`startswith` 判断）、计列数、调用 `fh.write`，约占 40,000 原子写出时间的三分之二。`br-ihm` 在 Rust 里一次生成整行文本：
  普通字符串原样输出，其他字符串用 Python 自己的 `repr`，浮点数按 `"%.3f"`（小于 1e-3 时按 `"%.3g"`；Rust 的正确舍入给出相同的数字，
  包括恰好对半的情况），整数、`YES`/`NO`、`None` 写成 `.`，记号之间一个空格、超过 80 列前换行，含换行的字符串写成 `;` 文本域。
  其余类型（numpy 数、`ihm.unknown` 等）由写出器自己的 `_repr` 转换；含 `str` 子类、非法字符串或转换时抛异常的行走上游代码，写出或报错与以前一致。
  输出与上游逐字节相同，验证了各指数的随机浮点数、随机字符串、文本域、换行边界、含引用/软件/模型的完整写出、python-ihm 2.0–2.10、
  2.11–2.12、2.13 三种 `_repr` 变体，以及 python-ihm 自带测试套件（打补丁前后同样 835 项通过，需要数据文件或网络的 63 项两边都失败）。写出器本身每行快 3.4 倍；
  整次写出 2.3 倍，因为 dumper 自己的 Python（构造行字典、检查模型）不变。
- **EoN** (Epidemics on Networks): `Gillespie_SIR` and `Gillespie_SIS` pick the next event
  with `rng.choice(list)`, which converts the whole list of infected nodes or
  infected→susceptible links to an array on every event, so runs are quadratic. The Rust loop
  keeps EoN's lists in the same order and draws every number from your NumPy `Generator`'s own
  bit generator with NumPy's algorithms (`random`, `integers`, `exponential`), so times,
  counts and the generator state afterwards are identical. These draws are checked against
  NumPy for PCG64, MT19937, Philox and SFC64 on first use. Weighted runs and
  `return_full_data=True` still use EoN.
  EoN：上游每个事件都用 `rng.choice(list)` 把整个列表转成数组，模拟是 O(n²)。Rust 版按同样顺序维护
  EoN 的列表，并直接从你的 NumPy `Generator` 的位生成器按 NumPy 的算法取随机数，所以事件时间、计数和
  之后的随机数状态都完全一致；首次使用时会对四种 NumPy 位生成器做自检。带权重和 `return_full_data=True`
  的情况仍走 EoN。
- **baltic**: no Rust needed. `make_tree` matches two regular expressions against `data[i:]`,
  a fresh copy of the rest of the tree string at every step, and the layout puts each tip at
  `sum(skips[i:])` and then sweeps all internal nodes once per tree level; all three are
  quadratic. The patched versions match the same compiled patterns in place, use running sums
  and place each node once, so trees, traits, log messages and every coordinate are the same
  (300 random trees with BEAST annotations, reticulations, labels and quoted names, plus
  collapsed clades and padding). Speed-ups grow with tree size.
  baltic：不需要 Rust。`make_tree` 每一步都对剩余字符串的新副本 `data[i:]` 做正则匹配，布局时每个叶子都要
  `sum(skips[i:])`、内部节点按层反复扫描，三处都是 O(n²)。改为在原字符串上按位置匹配、用累计和、每个节点只放
  一次，树、性状、日志和所有坐标都一致。树越大加速越明显。
- **peptides**: `descriptors()` builds a look-up table per scale (102 scales in 17 families),
  maps the sequence with `numpy.take` and averages it with `numpy.sum`. One Rust call averages
  all 102 scales, summing in NumPy's own pairwise order, so every value is the same
  `numpy.float64` bit for bit; the 17 family methods (`z_scales()`, ...) are patched the same
  way. Tables edited after import go to peptides' own code.
  peptides：`descriptors()` 对 102 个标度逐个建查找表、`numpy.take` 再 `numpy.sum` 求平均。现在一次 Rust
  调用算完全部 102 个，按 NumPy 自己的两两求和顺序相加，每个值都是逐位相同的 `numpy.float64`；
  17 个分族方法（`z_scales()` 等）同样替换。导入后若修改了表，会交还 peptides 自己计算。
- **toytree**: no Rust needed. `ToyTree._update` keys a dict by `Node`, whose hash is
  `hash(repr(node))`, and every unnumbered internal node has the same repr, so the dict
  degrades to a list and parsing is quadratic. Keying by `id(node)` is the same mapping, so all
  heights and coordinates come out identical. Worth reporting upstream.
  toytree：不需要 Rust。上游用 `hash(repr(node))` 做字典键，未编号的内部节点 repr 全部相同，字典退化成
  链表，解析变成 O(n²)；改用 `id(node)` 作键，映射和插入顺序完全相同，结果逐项一致。值得向上游报告。
- **TreeSwift**: the dict-of-dicts output itself (4 million entries for 2,000 leaves) is the
  cost, so the exact drop-in is only 2.3×; `distance_matrix_array` gives the same numbers as a
  NumPy matrix.
  TreeSwift：字典输出本身（2000 个叶子就有 400 万项）就是瓶颈，原样替换只快 2.3×；
  `distance_matrix_array` 以 NumPy 矩阵给出同样的数值。

## What is not accelerated, and why · 哪些不做，为什么

Of the 334 catalogued libraries, 16 already ship Rust (e.g. sourmash, gseapy, SnapATAC2,
deepTools 4.x, seqfold 0.10, polars-bio), 71 have compiled cores (C/C++/Cython/JVM), 92 are
pipelines or frameworks whose time goes to external programs, NumPy/Numba or compiled dependencies,
40 are deep-learning/GPU, and 71 are web clients, workflow engines, viewers or thin file-format
wrappers. Rewriting those would not make them faster. The 44 tier-A libraries are being profiled
and ported in batches; the full list and status are in [docs/ROADMAP.md](docs/ROADMAP.md).
Some tier-A libraries were measured and left alone because they are already fast enough:
pyfaidx (index build 180 MB/s, random fetches about 10 µs) and screed (2.5 µs per FASTQ read).
PhyKIT already does its alignment and tree statistics with NumPy (each command under 0.3 s,
start-up included, on a 200 × 5,000 alignment or a 1,000-tip tree).
gfapy was measured too (4.9 s for 40,000 GFA lines), but the time goes to its line objects, whose
fields are resolved through a dynamic `__getattribute__`; a Rust parser would still have to build
the same objects, so it was left alone.
modlAMP's other descriptors take 0.1 s or less for 3,000 peptides, except `calculate_profile`, whose
time goes to one `scipy.stats.linregress` call per peptide.
ETE 4 already does its tree work in Cython (a 20,000-tip Newick parses in 0.08 s), and ETE 3 no
longer imports on Python 3.13. CAI 1.0.3 no longer installs with current setuptools; it spends
about 0.3 ms per gene, three quarters of it in the `scipy.stats.mstats.gmean` wrapper, and an
exact replacement would have to reproduce NumPy's SIMD `log`/`exp`.
From batch 3 (single-cell and statistics), Scrublet and BBKNN spend their time in annoy's C++
neighbour search, Palantir 1.4 is already vectorised (5,000 cells in 1.2 s), CellTypist in
scikit-learn, numba and scanpy, and gffpandas in pandas (200,000 GFF lines in 0.2 s). PyDESeq2
spends about 6 ms per gene in SciPy's L-BFGS-B, LAPACK and special functions; matching those bit
for bit is not realistic, so it is left to its own `n_cpus` parallelism. Scanorama maps its
nearest-neighbour matches back to datasets with `intervaltree`; replacing that with
`numpy.searchsorted` gives identical tables but only makes `integrate` 1.17× faster, since the
rest is annoy's C++ search driven row by row, scikit-learn and NumPy, so it was left alone.
From batch 4 (synthetic biology), pydna assembles with the C extension `pydivsufsort` and
Biopython regexes (a 5-fragment assembly in 0.06 s), DnaCauldron simulates its assemblies in
0.06 s on top of Biopython and networkx, GeneBlocks' `DiffBlocks` and `CommonBlocks` call the
external NCBI BLAST program, and GoldenHinges needs the Numberjack C++ solver. genedom is a thin
wrapper that runs DNA Chisel and then renders PDF reports (its own time is in weasyprint,
tinycss2 and fontTools), so it inherits the DNA Chisel speed-up; saboteurs spends its time in
SciPy's L-BFGS-B and scikit-learn, and its logical analysis takes 4 ms for 600 groups.

From batch 5 (imaging, neuroscience, biostatistics), trackpy links 60,000 points in 0.27 s once its
numba code is compiled and locates features in SciPy and numba; Skan's skeleton analysis is numba (38,000
skeleton pixels in 0.06 s); Elephant's statistics, correlations, synchrony measures, cell assembly
detection (0.22 s) and Unitary Events (0.47 s) take milliseconds to under a second; pingouin spends 2-3 ms
per call building pandas result tables around SciPy; MedPy's distance metrics sit in SciPy's distance
transform (0.46 s on 860,000 voxels) and its graph cut is a compiled extension.

From batch 6 (structure), DockQ's interface analysis is Cython and NumPy (two 4,152-atom chains in 0.07 s plus 0.13 s to load both
files); pdb_numpy already parses with Cython (41,520 atoms in 0.22 s, a write in 0.5 s of one `str.format` per atom); pdbeccdutils
spends its 1.75 ms per 47-atom component in RDKit sanitisation and gemmi. PeptideBuilder takes 1.8 ms per residue, and 80% of that is
Biopython's `Vector.__pow__`, which computes each cross product from three `numpy.linalg.det` calls; a result identical to the last bit would need
OpenBLAS's LU factorisation and `exp(log(a) + log(b))` reproduced on every CPU, so it was left alone.

一些 A 级库实测后决定不做：pyfaidx、screed、PhyKIT 已经够快；gfapy 的时间主要花在靠动态 `__getattribute__` 取字段
的行对象上，Rust 解析也绕不开创建这些对象。modlAMP 其余描述符 3000 条肽段都在 0.1 秒左右或更少，`calculate_profile`
的时间花在每条肽段一次的 `scipy.stats.linregress` 上。ETE 4 的树操作已是 Cython（2 万叶 Newick 解析 0.08 秒），
ETE 3 在 Python 3.13 上已无法导入；CAI 1.0.3 用新版 setuptools 装不上，每个基因约 0.3 ms，大部分是 scipy `gmean`
包装层开销，逐位一致的替换需要复现 NumPy 的 SIMD `log`/`exp`，因此都不做。第 3 批中，Scrublet 和 BBKNN 的时间在 annoy（C++）近邻搜索，
Palantir 1.4 已向量化，CellTypist 在 scikit-learn/numba/scanpy，gffpandas 在 pandas；PyDESeq2 每个基因约 6 ms 花在
SciPy 的 L-BFGS-B、LAPACK 和特殊函数上，无法逐位复现，交给它自己的 `n_cpus` 并行。Scanorama 用 `intervaltree`
把近邻匹配映射回数据集，换成 `numpy.searchsorted` 结果相同，但 `integrate` 只快 1.17×，其余时间在逐行调用的
annoy（C++）、scikit-learn 和 NumPy 上，因此不做。
第 4 批（合成生物学）中：pydna 的组装用 C 扩展 `pydivsufsort` 和 Biopython 正则（5 片段组装 0.06 秒），
DnaCauldron 的组装模拟 0.06 秒、底层是 Biopython 和 networkx，GeneBlocks 的 `DiffBlocks`/`CommonBlocks`
要调用外部的 NCBI BLAST 程序，GoldenHinges 依赖 Numberjack 这个 C++ 求解器，都不做。genedom 只是先跑
DNA Chisel 再渲染 PDF 报告的薄封装（自身时间在 weasyprint、tinycss2、fontTools 里），自动享受 DNA Chisel 的加速；
saboteurs 的时间在 SciPy 的 L-BFGS-B 和 scikit-learn 上，逻辑分析 600 组只要 4 ms。
第 5 批（成像、神经、生统）中：trackpy 的 `link` 在 numba 代码编译后链接 6 万个点只要 0.27 秒，`locate` 在 SciPy/numba 里；
Skan 的骨架分析是 numba（3.8 万骨架像素 0.06 秒）；Elephant 的统计、相关、同步度、细胞集群检测（0.22 秒）和
Unitary Events（0.47 秒）都在毫秒到亚秒级；pingouin 每次调用 2–3 ms，花在围绕 SciPy 构建 pandas 结果表上；
MedPy 的距离度量在 SciPy 的距离变换里（86 万体素 0.46 秒），图割是已编译的扩展，都不做。
第 6 批（结构）中：DockQ 的界面分析是 Cython 加 NumPy（两条 4152 原子链 0.07 秒，另有 0.13 秒读两个文件）；
pdb_numpy 的解析已是 Cython（41,520 原子 0.22 秒），写出 0.5 秒是每个原子一次 `str.format`；pdbeccdutils 每个 47 原子的组分
1.75 毫秒，花在 RDKit 的 sanitize 和 gemmi 里。PeptideBuilder 每个残基 1.8 毫秒，其中 80% 在 Biopython 的 `Vector.__pow__`：
它用三次 `numpy.linalg.det` 算一个叉积，要逐位相同就得在每种 CPU 上复现 OpenBLAS 的 LU 分解和 `exp(log(a) + log(b))`，所以不做。

334 个库中：16 个已含 Rust，71 个核心已编译，92 个是时间花在外部程序或已编译依赖上的流程/框架，
40 个是深度学习/GPU，71 个是网络接口、工作流、可视化或薄封装，重写它们不会更快。44 个 A 级库分批实测、
移植，进度见 [docs/ROADMAP.md](docs/ROADMAP.md)。

## Layout · 目录结构

- `crates/br-*`: one Rust crate per upstream library (plus `br-core` shared numerics); each keeps
  its upstream licence. 每个上游库一个 crate，各自沿用上游许可证。
- `python/`: the `bio_rs._core` extension and the `bio_rs` Python package.
- `gpl/`: `bio-rs-gpl` (GPL-2.0-only) and `gpl3/`: `bio-rs-gpl3` (GPL-3.0-only), pure-Python
  adapters for GPL-licensed upstreams; the main wheel never imports them.
- `tests/`: comparisons against the upstream libraries; `bench/`: benchmarks.
- `docs/`: [ROADMAP.md](docs/ROADMAP.md) (tiers, batches, results) and
  [LIBRARIES.md](docs/LIBRARIES.md) (what each of the 334 libraries is for).
  `docs/`：分级、批次与结果见 ROADMAP.md；334 个库各自做什么见 LIBRARIES.md。
- `licenses/`: the upstream licence files, reproduced in full. 上游许可证全文。

## Testing · 测试

```bash
pip install pytest pyliftover DendroPy obonet newick vcfpy PyVCF3 Pyvolve modlamp PhenoGraph goatools SigProfilerMatrixGenerator dnachisel laptrack atomium ihm EoN propy3 baltic peptides toytree treeswift
python -m pytest tests
```

## Licence · 许可

The main wheel is `MIT AND Apache-2.0 AND BSD-3-Clause AND BSD-2-Clause AND BSD-2-Clause-Patent AND PSF-2.0` (each crate
states its own licence; ported code keeps its upstream copyright, see
[THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md)). `bio-rs-gpl` is GPL-2.0-only and
`bio-rs-gpl3` is GPL-3.0-only. Contributors: [CONTRIBUTORS.md](CONTRIBUTORS.md).

主 wheel 为宽松许可；`bio-rs-gpl` 为 GPL-2.0-only，`bio-rs-gpl3` 为 GPL-3.0-only。贡献者见 [CONTRIBUTORS.md](CONTRIBUTORS.md)。
