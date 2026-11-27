# 生物 Python 库的 Rust 加速计划 · Rust roadmap for the biology catalog

日期 Date: 2026-11-27 · 负责人 Owner: Fe (@FelixJiashengFu) · 起草 Drafted by Claude

《生物相关 Python 库双语目录》共 334 个库（与化学目录重叠的 30 个不重复）。分级依据是 PyPI 发行文件（纯 Python wheel 还是编译 wheel、源码包里有没有 C/Cython）、对源码结构的了解，以及对候选库的实测。

The catalog lists 334 libraries. Tiers come from each library's release files (pure-Python vs compiled), its source layout, and profiling of the candidates.

每个库做什么见 [LIBRARIES.md](LIBRARIES.md) · What each library is for: [LIBRARIES.md](LIBRARIES.md).

## 分级 Tiers

| 级别 Tier | 含义 Meaning | 数量 Count | 处理 Action |
|---|---|---|---|
| **R** | 已含 Rust / already ships Rust | 16 | 不重做 / nothing to do |
| **A** | 纯 Python/NumPy 的数值或解析热点 / pure-Python hot spots | 44 | 实测后移植热点 + 逐位一致测试 + 基准 / profile, port, exact tests, benchmarks |
| **B** | 核心已是 C/C++/Cython/JVM / compiled core | 71 | 不重写，README 说明 / documented, not rewritten |
| **C** | 流程或框架：时间花在外部程序、NumPy/Numba、pandas 或已编译依赖里 / pipelines and frameworks bound by external tools, NumPy/Numba or compiled deps | 92 | 只在实测发现纯 Python 热点时移植 / port only measured pure-Python hot spots |
| **D** | 深度学习 / GPU / deep learning | 40 | 不做：时间花在张量运算上 / no: time is in tensor kernels |
| **E** | 网络接口、工作流、可视化、文件格式薄封装 / web clients, workflow engines, visualization, thin I/O | 71 | 不做：瓶颈是网络、调度或浏览器 / no: bound by network, scheduler or browser |

## A 级批次 · Tier A batches

| 批次 Batch | 库 Libraries | 状态 Status |
|---|---|---|
| batch 1 | pyliftover, DendroPy, obonet, propy3 (GPL 独立包) | ✅ 完成 done |
| batch 2 (sequence & variants & epidemics) | ✅ EoN, ✅ vcfpy, ✅ PyVCF3, ✅ newick, ⏭ gfapy, ✅ Pyvolve, ✅ TreeSwift, ✅ toytree, ⏭ PhyKIT, ✅ baltic, ⏭ ETE Toolkit, ⏭ pyfaidx, ⏭ screed, ⏭ CAI, ✅ peptides.py, ✅ modlAMP | 完成 done（✅ 已加速 accelerated，⏭ 实测后不做 measured, not worth it） |
| batch 3 (single-cell & genomics stats) | ⏭ Scrublet, ✅ PhenoGraph, ⏭ Scanorama, ⏭ BBKNN, ⏭ Palantir, ⏭ CellTypist, ✅ SigProfilerMatrixGenerator, ⏭ gffpandas, ✅ GOATOOLS, ⏭ PyDESeq2 | 完成 done（✅ 已加速 accelerated，⏭ 实测后不做 measured, not worth it） |
| batch 4 (synthetic biology) | ✅ DNA Chisel, ⏭ pydna, ⏭ DnaCauldron, ⏭ GoldenHinges, ⏭ geneblocks, ⏭ genedom, ⏭ saboteurs | 完成 done（✅ 已加速 accelerated，⏭ 实测后不做 measured, not worth it） |
| batch 5 (imaging, neuro, biostatistics) | ⏭ trackpy, ✅ LapTrack, ⏭ Skan, ⏭ Elephant, ⏭ pingouin, ⏭ MedPy | 完成 done（✅ 已加速 accelerated，⏭ 实测后不做 measured, not worth it） |
| batch 6 (structure) | ✅ atomium, ⏭ PeptideBuilder, ⏭ pdbeccdutils, ⏭ DockQ, ⏭ pdb_numpy, ✅ python-ihm | 完成 done（✅ 已加速 accelerated，⏭ 实测后不做 measured, not worth it） |

**第 1 批结果 · Batch 1 results (2026-11-27)**：数字来自 `bench/RESULTS.md`。pyliftover 区间树逐位一致（单次 2.2×、批量 8×、数组 19×）；DendroPy 距离矩阵新接口 `patristic_matrix` 约 630×，群落系统发育 SES-MPD/MNTD 零模型约 220×（结果与随机数状态都一致），原样构建字典只有 1.3×，因为每次字典操作都要调用 Python 写的 `Taxon.__hash__`；obonet 解析 5.4×（手写匹配器按正则引擎的搜索顺序工作，46 万行模糊测试零差异）；propy3 GetALL 50×（20×20 残基对表 + 精确复现 CPython `sum()`），因 propy3 是 GPL-2.0-only，适配层放在独立的 `bio-rs-gpl` 包里。

**第 2 批结果 · Batch 2 results (2026-11-27)**：toytree 解析大树是 O(n²)，因为节点哈希是 `hash(repr(node))`，未编号的内部节点 repr 全部相同；改用 `id(node)` 作键（纯 Python，不需要 Rust），2 万叶 63 秒 → 0.5 秒，约 128×，结果逐项一致，值得向上游报告。TreeSwift 距离矩阵：字典输出本身是瓶颈，原样替换 2.3×，新的 NumPy 数组接口约 43×。newick（python-newick）解析 8×，30 万条随机输入（含非法输入）结果或报错与上游完全一致。vcfpy 读取 100 样本 VCF 3.4×，样本列在 Rust 里解析，没把握的值仍由 vcfpy 自己转换，所以警告与报错不变。PyVCF3 同理（wheel 不带 Cython 加速）：样本循环 3.5×，但每个 call 都引用回记录，回收循环引用的开销两边相同，整体 2.1×；4300 个随机 VCF 结果一致。Pyvolve 每个位点都 `deepcopy` 再 `np.sum` + `rng.uniform`，这段循环放进 Rust 后（随机数直接取自 Evolver 的 NumPy 生成器）核苷酸模型 14×、密码子模型 8×，序列、计数和随机数状态全部一致。peptides（GPL-3，放 `bio-rs-gpl3`）的 `descriptors()` 对 102 个标度逐个 `numpy.take` + `numpy.sum`，现在一次 Rust 调用按 NumPy 的两两求和顺序算完，约 40×，每个 `numpy.float64` 逐位一致。baltic（GPL-3）解析时每步复制剩余字符串、布局时每个叶子对后面所有叶子求和，都是 O(n²)；纯 Python 改成线性后 2 万叶解析 6×、布局 9×，结果一致。PhyKIT 已用 NumPy 向量化（每个命令连启动都在 0.3 秒内），不做。EoN 的 Gillespie SIR/SIS 每个事件都用 `rng.choice(list)` 把整个列表转成数组，所以是 O(n²)；Rust 版按同样顺序维护 EoN 的列表，并直接从 NumPy 位生成器按 NumPy 的算法取数，1 万节点 12.5 秒 → 0.027 秒，约 470×，事件、计数与随机数状态全部一致（PCG64、MT19937、Philox、SFC64 都验证过）。TreeSwift 与 toytree 的适配层是 GPL-3.0，放在独立的 `bio-rs-gpl3` 包里。pyfaidx（建索引 180 MB/s，随机取序列约 10 µs）和 screed（每条 FASTQ 约 2.5 µs）实测已够快，不做；gfapy（4 万行 GFA 约 4.9 秒）的时间花在靠动态 `__getattribute__` 取字段的行对象上，Rust 解析也绕不开，不做。modlAMP 的自相关/互相关描述符要复现 `sum()` 对 int/float 混合乘积的规则（先精确累加整数，遇到第一个浮点后才转浮点，之后的整数项不做补偿），在 Python 3.11 与 3.13 上都逐位一致，3000 条肽段比上游的 joblib 4 核快 22–43×；`calculate_arc` 49×，等电点 112×（二分法只需 `round(charge, 3)` 的符号）。ETE：ete4 的树、Newick 解析和常用操作已是 Cython（2 万叶解析 0.08 秒），ete3 已停更且在 Python 3.13 上无法导入（依赖已移除的 `cgi`），不做。CAI 1.0.3：用新版 setuptools 已无法安装（`use_2to3`）；每个基因约 0.3 ms，其中约四分之三是 scipy `gmean` 包装层的开销，要逐位一致就得复现 NumPy 的 SIMD log/exp，不做。第 2 批完成。

**第 3 批结果 · Batch 3 results (2026-11-27)**：PhenoGraph 的 Jaccard 图构建（逐边 Python 生成器，默认还用 multiprocessing 复制整个近邻矩阵）移到 Rust 后，2 万细胞默认 8.9×、单进程 42×，图、聚类和模块度逐位一致；完整 `cluster()` 默认 6.5 → 4.8 秒（其余是 Leiden C++）。同时让 Rust 线程池只在创建它的进程中使用，fork 出的子进程改为单线程，避免死锁（已用测试验证去掉这一保护会卡住）。GOATOOLS 的 `run_study` 时间几乎全在 SciPy 双侧 Fisher 检验里反复计算 Boost 超几何 pmf；Rust 内核用带误差界的精确比值判定这些比较，只把构成 p 值的 pmf/cdf/sf 交给 SciPy 按数组计算，2 万基因、4.5 万 GO ID 时 3.1–4.1×，`get_terms` 2.0×，p 值逐位一致（SciPy 1.14、1.16、1.18 均测过）。SigProfilerMatrixGenerator 每个突变都用 pandas `.at[...] += 1` 计数，换成同标签的字典计数表后整次运行 5.7×（10 样本、20 万变异），矩阵与全部输出文件一致。Scanorama 把 intervaltree 换成 searchsorted 结果相同，但 `integrate` 只快 1.17×（其余在 annoy、scikit-learn、NumPy），不做。Scrublet、BBKNN 的时间在 annoy（C++）；Palantir 1.4 已向量化；CellTypist 在 scikit-learn/numba/scanpy；gffpandas 在 pandas；PyDESeq2 每个基因约 6 ms 花在 SciPy 的 L-BFGS-B、LAPACK 和特殊函数上，无法逐位复现。均不做。

**第 4 批结果 · Batch 4 results (2026-11-27)**：DNA Chisel 的 `CodonOptimize(method="match_codon_usage")` 无法局部化，每个候选变体都要在整个窗口上重新统计密码子、比较频率，并为每个过度使用的密码子建一个 `Location`；`AvoidHairpins` 在每个位置切片搜索，`UniquifyAllKmers.localized` 把改动窗口以外的所有 k-mer 取一遍。这三段循环移到 Rust 后，3000 密码子的整次优化（`resolve_constraints()` + `optimize()`）密码子使用匹配 6.2×、AvoidHairpins 2.3×、UniquifyAllKmers(10) 2.2×，优化后的序列、每项评估的分数/说明/位置以及 NumPy 全局随机状态全部一致：优化器只要分数时不再构建位置列表，但仍按同样长度调用上游的 `np.random.shuffle`；k-mer 字符串按序列的改动增量复用，所以 Python 的 `set` 能直接用缓存好的哈希。上游版本用被复现函数的语法树指纹确认（3.2.12–3.2.16 一致）。同批其余库实测后不做：pydna 的组装用 C 扩展 `pydivsufsort` 和 Biopython 正则（5 片段 0.06 秒）；DnaCauldron 的组装模拟 0.06 秒，底层是 Biopython 和 networkx；GeneBlocks 的 `DiffBlocks`/`CommonBlocks` 要调用外部 NCBI BLAST；GoldenHinges 依赖 Numberjack（C++ 求解器，此环境无法安装）；genedom 只是先跑 DNA Chisel 再渲染 PDF 报告的薄封装（自身时间在 weasyprint/tinycss2/fontTools 里），自动享受 DNA Chisel 的加速；saboteurs 的时间在 SciPy 的 L-BFGS-B 和 scikit-learn 上，逻辑分析 600 组只要 4 ms。第 4 批完成。

**第 5 批结果 · Batch 5 results (2026-11-27)**：LapTrack 的时间不在数值计算，而在 pandas：间隙闭合与分裂/合并候选对每个轨迹片段做一次 `DataFrame.apply` / `iterrows`，`coo_matrix_builder.append` 每次调用都复制整个数组，`sum(list_of_lists, [])` 是二次的；`tree_to_dataframe` 对每个节点执行一次 `track_df.loc[(frame, index), 列] = 值`。这些改成数组与列表上的同样操作（`cdist`、`np.unique`、代价矩阵构造器和 LAP 求解器仍按上游的参数逐行调用，稀疏矩阵按同样顺序一次建成），纯 Python、没有 Rust：14.2 秒 → 1.27 秒 的 `predict_dataframe`（28,513 个检测）快 11.2 倍，`predict` 3.74 → 0.55 秒（6.8 倍），`tree_to_dataframe` 11.3 → 0.57 秒（19.9 倍）；图（节点、边、邻居的顺序与元素类型）、三张结果表（值、dtype、索引）与上游完全一致，并用故意引入的 6 种错误验证了测试能抓到。LapTrack 0.17.0 与 0.17.1 的追踪代码指纹相同，`tree_to_dataframe` 只在 0.17.1 上替换。同批其余库实测后不做：trackpy 的 `link` 是 numba + KD 树（6 万个点预热后 0.27 秒），`locate` 在 SciPy/numba；Skan 的骨架分析是 numba（3.8 万像素预热后 0.06 秒）；Elephant 的统计、相关、同步度、CAD（0.22 秒）和 Unitary Events（0.47 秒）都在毫秒到亚秒级；pingouin 每次调用约 2–3 ms，花在 pandas 结果表和 SciPy 上；MedPy 的距离度量在 SciPy 的距离变换里（86 万体素 0.46 秒），图割是已编译扩展。第 5 批完成。

**第 6 批结果 · Batch 6 results (2026-11-27)**：atomium 1.0.11 的 `atoms_in_sphere`（`Atom.nearby_atoms`、`nearby_hets`、`nearby_chains` 都经过它）把查询点复制 N 份，对两个 N×3 数组做 `cdist`，只取 N×N 结果的第 0 行，所以每次调用要 8N² 字节：41,520 个原子要 12.8 GiB，普通机器直接 `MemoryError`。改成只传一个查询点（候选原子的选取、距离的逐对计算、返回的原子都与上游一致，边界上的原子也一样），纯 Python、没有 Rust：4,152 原子 10 倍，8,303 原子 19 倍，4 万原子的模型从无法查询（内存溢出）变成约 0.1 秒；1.0.10 及更早版本是逐原子比较，只有 1.0.11 带这个退化，指纹校验后其他版本走上游代码，值得向上游报告。python-ihm 在目录里按 B 级（读取器是 C 扩展），但写出器 `_CifLoopWriter.write` 是纯 Python：每行新建 `_LineWriter`，每个值调用 `_repr`，约占 4 万原子写出时间的三分之二。`br-ihm` 在 Rust 里一次生成整行（值的转换、`%.3f`/`%.3g`、80 列换行、`;` 文本域），其余类型回到写出器自己的 `_repr`；输出与上游逐字节相同，覆盖 python-ihm 2.0–2.13 三种 `_repr` 变体；python-ihm 自带测试套件打补丁前后结果相同（835 项通过，另 63 项需要数据文件或网络，两边都失败）；写出器每行快 3.4 倍，整次写出 2.3 倍（0.78 秒 → 0.34 秒，dumper 自己的 Python 不变）。同批其余库实测后不做：DockQ 的界面分析是 Cython + NumPy（两条 4152 原子链 0.07 秒）；pdb_numpy 的解析已是 Cython（41,520 原子 0.22 秒）；pdbeccdutils 每个 47 原子的组分 1.75 毫秒，花在 RDKit 和 gemmi 里；PeptideBuilder 每个残基 1.8 毫秒，其中 80% 在 Biopython 的 `Vector.__pow__`，它用三次 `numpy.linalg.det` 算一个叉积，逐位相同需要在每种 CPU 上复现 OpenBLAS 的 LU 分解与 `exp(log(a)+log(b))`，不可移植，所以不做。第 6 批完成。

## R 级：已含 Rust

bed-reader, biobear, deepTools, fastobo, fwdpy11, GSEApy, lightmotif, needletail, oxbow, phylodm, polars-bio, pybigtools, pyskani, seqfold, SnapATAC2, sourmash

## B 级：已编译

AMICI, Antimony, biom-format, Brian2, btrack, centrosome, cooltools, Cutadapt, cyvcf2, dadi, DIPY, dnaio, DockQ, edlib, Elephant, forgi, hail, harmonypy, hic-straw, HTSeq, inmoose, Leiden (leidenalg), libRoadRunner, MACS3, mahotas, mappy, MedPy, moments, MOODS, msprime, ncls, NEURON, pairtools, pandas-plink, parasail, pdb_numpy, Pegasus, primer3-py, pyabpoa, pybedtools, pyBigWig, pyEDFlib, pyfamsa, pyfastani, pyfastx, pyhmmer, pyKVFinder, pyopal, PyProphet, PyRadiomics, pyrodigal, pysam, pysamstats, pystackreg, python-ihm, python-libsbml, pytrimal, pywfa, scikit-allel, scikit-bio, scikit-image, scikit-survival, SimpleITK, simuPOP, Smoldyn, tmtools, TOBIAS, tsinfer, tskit, UMI-tools, ViennaRNA

## C 级：流程/框架

AlphaBase, AlphaPept, AlphaTims, AntroPy, anvi'o, basico, BioCRNpyler, bioframe, boolean.py, CarveMe, CellOracle, CellProfiler, CellRank, CheckM, Chromosight, CNVkit, COBRApy, cooler, Covasim, decoupler, dRep, Dynamo, episcanpy, FaST-LMM, GECCO, gffutils, GillesPy2, Graphein, GTDB-Tk, hgvs, HiCExplorer, infercnvpy, inStrain, LIANA, lifelines, limix, MaBoSS, MAGIC, MASSpy, MEMOTE, MetaPhlAn, methylprep, MNE-Python, modbamtools, ModelSEEDpy, mokapot, MS²Rescore, muon, NeuroKit2, Nextstrain augur, Nilearn, Nipype, optlang, Ostir, PastML, pertpy, PHATE, pronto, psm_utils, pyani, PyBioNetGen, PyDREAM, PyEnsembl, PyHPO, pynapple, PyNN, PyNNDescent, pyPESTO, PyRanges, pyrodigal-gv, pyroe, PySB, pySCENIC, pyslim, RiboCode, sagepy, sbmlutils, Scanpy, scib, scirpy, scVelo, sgkit, SigProfilerExtractor, specparam (FOOOF), SpikeInterface, Squidpy, Starsim, stdpopsim, TreeTime, tsdate, UMAP, YASA

## D 级：深度学习/GPU

AlphaGenome, bio-embeddings, Boltz, bpnet-lite, CAREamics, Casanovo, cell2location, Cellpose, Chai-1, CheckM2, ColabFold, cryoDRGN, DeepLabCut, DeepLC, enformer-pytorch, ESM (fair-esm), ESM3, genomad, Kilosort, Kipoi, micro-sam, MONAI, MS²PIP, OpenFold, ProteinShake, pyclesperanto, PyDSSP, PyHealth, rapids-singlecell, scGPT, scvi-tools, Selene, songbird, SpliceAI, StarDist, suite2p, tangermeme, Tangram, TorchIO, transformers

## E 级：网络/工作流/可视化/薄封装

AllenSDK, AnnData, BioBlend, bioio, Bioregistry, biothings_client, BrainGlobe Atlas API, CoolBox, cwltool, czifile, DNA Features Viewer, emperor, epiweeks, Escher, genomepy, gget, Gosling, HiGlass, igv-notebook, INDRA, intermine, kraken-biom, logomaker, Marsilea, matplotlib-venn, miniwdl, MNE-BIDS, mrcfile, MuData, MultiQC, mygene, NanoPlot, napari, ncbi-datasets-pylib, nd2, Neo, nf-core tools, NiBabel, ome-zarr, OmniPath, ont-fast5-api, peppy, PEtab, Planemo, pod5, pyABF, pybiomart, pyCirclize, PyComplexHeatmap, Pycro-Manager, pydicom, pyGenomeTracks, PyImageJ, pyJASPAR, PyNWB, PyOBO, pyopenms-viz, pypiper, pySBOL2, pySBOL3, pysradb, python-codon-tables, readlif, redun, Snakemake, SpatialData, starfile, tifffile, Toil, unipressed, UpSetPlot
