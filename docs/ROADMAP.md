# 生物 Python 库的 Rust 加速计划 · Rust roadmap for the biology catalog

日期 Date: 2026-11-27 · 负责人 Owner: Fe (@FelixJiashengFu) · 起草 Drafted by Claude

《生物相关 Python 库双语目录》共 334 个库（与化学目录重叠的 30 个不重复）。分级依据是 PyPI 发行文件（纯 Python wheel 还是编译 wheel、源码包里有没有 C/Cython）、对源码结构的了解，以及对候选库的实测。

The catalog lists 334 libraries. Tiers come from each library's release files (pure-Python vs compiled), its source layout, and profiling of the candidates.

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
| batch 2 (sequence & variants & epidemics) | EoN, vcfpy, PyVCF3, newick, gfapy, Pyvolve, TreeSwift, toytree, PhyKIT, baltic, ETE Toolkit, pyfaidx, screed, CAI, peptides.py, modlAMP | 待实测 to profile |
| batch 3 (single-cell & genomics stats) | Scrublet, PhenoGraph, Scanorama, BBKNN, Palantir, CellTypist, SigProfilerMatrixGenerator, gffpandas, GOATOOLS, PyDESeq2 | 待实测 to profile |
| batch 4 (synthetic biology) | DNA Chisel, pydna, DnaCauldron, GoldenHinges, geneblocks, genedom, saboteurs | 待实测 to profile |
| batch 5 (imaging, neuro, biostatistics) | trackpy, LapTrack, Skan, Elephant, pingouin, MedPy | 待实测 to profile |
| batch 6 (structure) | atomium, PeptideBuilder, pdbeccdutils, DockQ, pdb_numpy, python-ihm | 待实测 to profile |

**第 1 批结果 · Batch 1 results (2026-11-27)**：数字来自 `bench/RESULTS.md`。pyliftover 区间树逐位一致（单次 2.2×、批量 8×、数组 21×）；DendroPy 距离矩阵新接口 `patristic_matrix` 约 600×，群落系统发育 SES-MPD/MNTD 零模型约 200×（结果与随机数状态都一致），原样构建字典只有 1.3×，因为每次字典操作都要调用 Python 写的 `Taxon.__hash__`；obonet 解析 5.4×（手写匹配器按正则引擎的搜索顺序工作，46 万行模糊测试零差异）；propy3 GetALL 52×（20×20 残基对表 + 精确复现 CPython `sum()`），因 propy3 是 GPL-2.0-only，适配层放在独立的 `bio-rs-gpl` 包里。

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
