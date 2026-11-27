# 334 个生物 Python 库各自做什么 · What each of the 334 libraries is for

日期 Date: 2026-11-27 · 负责人 Owner: Fe (@FelixJiashengFu) · 起草 Drafted by Claude

按《生物相关 Python 库双语目录》的分类，每个库一句话说明它做什么。bio-rs 实测过的 49 个库（✅ 已加速，⏭ 实测后不做）在 [README](../README.md#libraries-at-a-glance--各个库是做什么的) 里有更详细的说明；其余沿用目录里的一句话，并已逐个对照各项目的 PyPI 摘要（2026-11-27）。最后一列是 [ROADMAP.md](ROADMAP.md) 里的分级。库名链接到 PyPI。

One line per library, grouped as in the bilingual catalog. The 49 libraries bio-rs has profiled (✅ accelerated, ⏭ measured and left alone) have fuller descriptions in the [README](../README.md#libraries-at-a-glance--各个库是做什么的); the others use the catalog's one-line text, checked against each project's PyPI summary on 2026-11-27. The last column is the tier from [ROADMAP.md](ROADMAP.md). Library names link to PyPI.

| 标记 Mark | 含义 Meaning | 数量 Count |
|---|---|---|
| ✅ | bio-rs 已加速 / accelerated by bio-rs | 21 |
| ⏭ | 实测后决定不做 / measured, left alone | 28 |
| R | 已含 Rust / already ships Rust | 16 |
| B | 核心已是 C/C++/Cython/JVM / compiled core | 66 |
| C | 流程或框架 / pipeline or framework bound by external tools, NumPy/Numba or compiled dependencies | 92 |
| D | 深度学习或 GPU / deep learning or GPU | 40 |
| E | 网络接口、工作流、可视化、文件格式薄封装 / web client, workflow engine, visualization or thin I/O wrapper | 71 |

## Sequences, alignment & homology search · 序列处理、比对与同源搜索（28）

| Library 库 | What it does | 它是做什么的 | 级别 |
|---|---|---|---|
| [scikit-bio](https://pypi.org/project/scikit-bio/) | Core bioinformatics data structures: sequences, alignments, distance matrices, diversity, trees. | 生物信息学核心数据结构：序列、比对、距离矩阵、多样性、树。 | B |
| [pyfastx](https://pypi.org/project/pyfastx/) | Fast random access to FASTA/FASTQ, including gzip-compressed files. | 快速随机访问 FASTA/FASTQ（含 gzip 压缩文件）。 | B |
| [pyfaidx](https://pypi.org/project/pyfaidx/) | Random access to FASTA subsequences through a samtools-compatible index. | 通过兼容 samtools 的索引随机读取 FASTA 子序列。 | ⏭ |
| [dnaio](https://pypi.org/project/dnaio/) | Very fast FASTA/FASTQ reading and writing (used by Cutadapt). | 极快的 FASTA/FASTQ 读写（Cutadapt 所用）。 | B |
| [screed](https://pypi.org/project/screed/) | Loads FASTA/FASTQ sequences (short-read utilities from the khmer project). | 读取 FASTA/FASTQ 序列（khmer 项目的短读段工具）。 | ⏭ |
| [needletail](https://pypi.org/project/needletail/) | FASTA/FASTQ parsing and k-mer utilities. | FASTA/FASTQ 解析与 k-mer 工具。 | R |
| [parasail](https://pypi.org/project/parasail/) | SIMD-accelerated pairwise sequence alignment (Smith-Waterman, Needleman-Wunsch). | SIMD 加速的双序列比对（Smith-Waterman、Needleman-Wunsch）。 | B |
| [edlib](https://pypi.org/project/edlib/) | Fast exact edit distance and alignment (Myers bit-vector). | 快速精确编辑距离与比对（Myers 位向量算法）。 | B |
| [pyhmmer](https://pypi.org/project/pyhmmer/) | Cython bindings to HMMER3 for profile HMM searches. | HMMER3 的 Cython 绑定，用于谱隐马尔可夫模型搜索。 | B |
| [pyrodigal](https://pypi.org/project/pyrodigal/) | Cython bindings to Prodigal for prokaryotic gene prediction. | Prodigal 的 Cython 绑定，用于原核基因预测。 | B |
| [pyopal](https://pypi.org/project/pyopal/) | SIMD protein sequence database search (Opal). | SIMD 蛋白序列库搜索（Opal）。 | B |
| [pyfamsa](https://pypi.org/project/pyfamsa/) | Bindings to FAMSA for very large multiple sequence alignments. | FAMSA 的绑定，用于超大规模多序列比对。 | B |
| [pytrimal](https://pypi.org/project/pytrimal/) | Bindings to trimAl for alignment trimming. | trimAl 的绑定，用于比对修剪。 | B |
| [pyabpoa](https://pypi.org/project/pyabpoa/) | Adaptive banded partial-order alignment (abPOA) for consensus calling. | 自适应带状偏序比对（abPOA），用于一致序列。 | B |
| [pywfa](https://pypi.org/project/pywfa/) | Wavefront alignment algorithm (WFA2) bindings. | 波前比对算法 WFA2 的绑定。 | B |
| [mappy](https://pypi.org/project/mappy/) | Python interface to minimap2 for long-read and genome alignment. | minimap2 的 Python 接口，用于长读段与基因组比对。 | B |
| [pyskani](https://pypi.org/project/pyskani/) | Bindings to skani for fast genome ANI estimation. | skani 的绑定，用于快速估算基因组 ANI。 | R |
| [pyfastani](https://pypi.org/project/pyfastani/) | Bindings to FastANI for average nucleotide identity. | FastANI 的绑定，计算平均核苷酸一致性。 | B |
| [lightmotif](https://pypi.org/project/lightmotif/) | SIMD position-weight-matrix motif scanning. | SIMD 加速的位置权重矩阵基序扫描。 | R |
| [MOODS](https://pypi.org/project/MOODS-python/) | Fast motif-occurrence detection with PWMs. | 基于 PWM 的快速基序检测。 | B |
| [Cutadapt](https://pypi.org/project/cutadapt/) | Adapter and quality trimming of sequencing reads. | 测序读段的接头与质量修剪。 | B |
| [primer3-py](https://pypi.org/project/primer3-py/) | Bindings to Primer3 for PCR primer design and thermodynamics. | Primer3 的绑定，用于 PCR 引物设计与热力学计算。 | B |
| [seqfold](https://pypi.org/project/seqfold/) | Minimum free energy prediction of DNA/RNA secondary structure (Rust core since 0.10). | DNA/RNA 二级结构最小自由能预测（0.10 起核心为 Rust）。 | R |
| [CAI](https://pypi.org/project/CAI/) | Computes the Codon Adaptation Index (Sharp and Li, 1987). | 计算密码子适应指数（Sharp 和 Li，1987）。 | ⏭ |
| [python-codon-tables](https://pypi.org/project/python-codon-tables/) | Codon usage tables for many organisms. | 多种生物的密码子使用表。 | E |
| [pyrodigal-gv](https://pypi.org/project/pyrodigal-gv/) | Pyrodigal extension for giant viruses and viruses with an alternative genetic code. | Pyrodigal 扩展，用于巨型病毒和使用替代遗传密码的病毒。 | C |
| [peptides.py](https://pypi.org/project/peptides/) | Physicochemical properties, indices and descriptors for amino-acid sequences (a port of the R package Peptides). | 氨基酸序列的理化性质、指数和描述符（R 包 Peptides 的移植）。 | ✅ |
| [gfapy](https://pypi.org/project/gfapy/) | Parses, edits and writes GFA1/GFA2 sequence graphs (assembly, variation and splicing graphs). | 解析、编辑和写出 GFA1/GFA2 序列图（组装图、变异图、剪接图）。 | ⏭ |

## NGS reads, alignments & genomic intervals · 高通量测序读段、比对文件与基因组区间（20）

| Library 库 | What it does | 它是做什么的 | 级别 |
|---|---|---|---|
| [pysam](https://pypi.org/project/pysam/) | Reading and writing SAM/BAM/CRAM/VCF/BCF via htslib. | 通过 htslib 读写 SAM/BAM/CRAM/VCF/BCF。 | B |
| [HTSeq](https://pypi.org/project/HTSeq/) | Processing of high-throughput sequencing data, incl. read counting per gene. | 高通量测序数据处理，含按基因计数读段。 | B |
| [deepTools](https://pypi.org/project/deeptools/) | Coverage tracks, heatmaps and QC for ChIP-seq/ATAC-seq BAM files. | ChIP-seq/ATAC-seq BAM 的覆盖度轨道、热图与质控。 | R |
| [pyBigWig](https://pypi.org/project/pyBigWig/) | Read and write bigWig/bigBed files. | 读写 bigWig/bigBed 文件。 | B |
| [pybigtools](https://pypi.org/project/pybigtools/) | bigWig/bigBed reading and writing via the bigtools library. | 通过 bigtools 库读写 bigWig/bigBed。 | R |
| [pybedtools](https://pypi.org/project/pybedtools/) | Python wrapper around BEDTools genome arithmetic. | BEDTools 基因组区间运算的 Python 封装。 | B |
| [PyRanges](https://pypi.org/project/pyranges/) | Genomic interval operations on pandas-like tables. | 基于类 pandas 表格的基因组区间运算。 | C |
| [bioframe](https://pypi.org/project/bioframe/) | Genomic interval operations on pandas DataFrames (Open2C). | 在 pandas 数据框上进行基因组区间运算（Open2C）。 | C |
| [ncls](https://pypi.org/project/ncls/) | Nested containment list for fast interval overlap queries. | 嵌套包含列表，用于快速区间重叠查询。 | B |
| [polars-bio](https://pypi.org/project/polars-bio/) | Genomic range operations and file I/O on Polars/DataFusion. | 基于 Polars/DataFusion 的基因组区间运算与文件读写。 | R |
| [biobear](https://pypi.org/project/biobear/) | Read bioinformatics file formats into Arrow/Polars via exon. | 通过 exon 把生信文件格式读成 Arrow/Polars。 | R |
| [oxbow](https://pypi.org/project/oxbow/) | Read genomic file formats into Arrow/pandas/Polars. | 把基因组文件格式读成 Arrow/pandas/Polars。 | R |
| [MultiQC](https://pypi.org/project/multiqc/) | Aggregates bioinformatics QC reports into one HTML report. | 把多种生信质控报告汇总成一个 HTML 报告。 | E |
| [pysamstats](https://pypi.org/project/pysamstats/) | Per-position statistics from BAM files. | 从 BAM 文件计算逐位点统计量。 | B |
| [CNVkit](https://pypi.org/project/CNVkit/) | Copy-number variant detection from targeted DNA sequencing. | 从靶向 DNA 测序中检测拷贝数变异。 | C |
| [pysradb](https://pypi.org/project/pysradb/) | Query and download SRA/ENA sequencing metadata. | 查询与下载 SRA/ENA 测序元数据。 | E |
| [UMI-tools](https://pypi.org/project/umi-tools/) | UMI extraction and deduplication for sequencing reads. | 测序读段的 UMI 提取与去重。 | B |
| [NanoPlot](https://pypi.org/project/nanoplot/) | Plotting and QC for Oxford Nanopore long reads. | Oxford Nanopore 长读段的绘图与质控。 | E |
| [pod5](https://pypi.org/project/pod5/) | Reading and writing Oxford Nanopore POD5 raw-signal files. | 读写 Oxford Nanopore POD5 原始信号文件。 | E |
| [ont-fast5-api](https://pypi.org/project/ont-fast5-api/) | Reading Oxford Nanopore FAST5 files. | 读取 Oxford Nanopore FAST5 文件。 | E |

## Variants, GWAS & population genetics · 变异、全基因组关联与群体遗传学（23）

| Library 库 | What it does | 它是做什么的 | 级别 |
|---|---|---|---|
| [cyvcf2](https://pypi.org/project/cyvcf2/) | Fast VCF/BCF parsing via htslib (Cython). | 基于 htslib 的快速 VCF/BCF 解析（Cython）。 | B |
| [vcfpy](https://pypi.org/project/vcfpy/) | Reads and writes VCF files (including BGZF) in pure Python, with INFO and FORMAT fields as plain dicts. | 纯 Python 读写 VCF（含 BGZF），INFO 和 FORMAT 字段是普通 dict，便于修改。 | ✅ |
| [PyVCF3](https://pypi.org/project/PyVCF3/) | VCF v4.0/4.1 parser for Python 3; the maintained fork of PyVCF (`import vcf`). | Python 3 的 VCF 4.0/4.1 解析器，是 PyVCF 的维护分支（`import vcf`）。 | ✅ |
| [scikit-allel](https://pypi.org/project/scikit-allel/) | Exploratory analysis of large-scale genetic variation data. | 大规模遗传变异数据的探索性分析。 | B |
| [sgkit](https://pypi.org/project/sgkit/) | Scalable statistical genetics on Xarray/Dask. | 基于 Xarray/Dask 的可扩展统计遗传学。 | C |
| [bed-reader](https://pypi.org/project/bed-reader/) | Reads and writes PLINK .bed genotype files. | 读写 PLINK .bed 基因型文件。 | R |
| [pandas-plink](https://pypi.org/project/pandas-plink/) | Reads PLINK files into pandas/Dask. | 把 PLINK 文件读成 pandas/Dask。 | B |
| [FaST-LMM](https://pypi.org/project/fastlmm/) | Fast linear mixed models for GWAS. | 用于 GWAS 的快速线性混合模型。 | C |
| [limix](https://pypi.org/project/limix/) | Genetic association with linear mixed models. | 基于线性混合模型的遗传关联分析。 | C |
| [hail](https://pypi.org/project/hail/) | Scalable genomic data analysis on Spark. | 基于 Spark 的可扩展基因组数据分析。 | B |
| [hgvs](https://pypi.org/project/hgvs/) | Parsing, formatting and mapping HGVS variant nomenclature. | HGVS 变异命名的解析、格式化与坐标映射。 | C |
| [SigProfilerMatrixGenerator](https://pypi.org/project/SigProfilerMatrixGenerator/) | Builds the SBS, DBS and ID mutation-count matrices (the input to mutational-signature analysis) from variant files. | 从变异文件生成 SBS、DBS、ID 突变计数矩阵（突变特征分析的输入）。 | ✅ |
| [SigProfilerExtractor](https://pypi.org/project/SigProfilerExtractor/) | De novo extraction of mutational signatures (NMF). | 从头提取突变特征（NMF）。 | C |
| [msprime](https://pypi.org/project/msprime/) | Coalescent and ancestry simulation producing tree sequences. | 溯祖与祖先模拟，生成树序列。 | B |
| [tskit](https://pypi.org/project/tskit/) | Tree-sequence toolkit for storing and analysing genealogies. | 树序列工具包，存储与分析谱系。 | B |
| [tsinfer](https://pypi.org/project/tsinfer/) | Infers tree sequences from genetic variation data. | 从遗传变异数据推断树序列。 | B |
| [tsdate](https://pypi.org/project/tsdate/) | Dates ancestral nodes in tree sequences. | 为树序列中的祖先节点定年。 | C |
| [pyslim](https://pypi.org/project/pyslim/) | Tools for SLiM-produced tree sequences. | 处理 SLiM 生成的树序列的工具。 | C |
| [stdpopsim](https://pypi.org/project/stdpopsim/) | Community library of standard population-genetic simulation models. | 社区维护的标准群体遗传模拟模型库。 | C |
| [fwdpy11](https://pypi.org/project/fwdpy11/) | Forward-time population genetic simulation. | 正向时间群体遗传模拟。 | R |
| [moments](https://pypi.org/project/moments-popgen/) | Demographic inference from the site frequency spectrum. | 基于位点频率谱的种群历史推断。 | B |
| [dadi](https://pypi.org/project/dadi/) | Diffusion-approximation demographic inference. | 扩散近似的种群历史推断。 | B |
| [simuPOP](https://pypi.org/project/simuPOP/) | Forward-time individual-based population genetics simulator. | 基于个体的正向群体遗传模拟器。 | B |

## Transcriptomics, enrichment & RNA structure · 转录组、富集分析与 RNA 结构（9）

| Library 库 | What it does | 它是做什么的 | 级别 |
|---|---|---|---|
| [PyDESeq2](https://pypi.org/project/pydeseq2/) | Differential expression analysis for RNA-seq counts, a Python implementation of DESeq2. | RNA-seq 计数数据的差异表达分析，DESeq2 的 Python 实现。 | ⏭ |
| [GSEApy](https://pypi.org/project/gseapy/) | Gene set enrichment analysis (GSEA, prerank, Enrichr). | 基因集富集分析（GSEA、prerank、Enrichr）。 | R |
| [GOATOOLS](https://pypi.org/project/goatools/) | Gene Ontology enrichment (Fisher tests with multiple-testing correction) and GO DAG utilities. | 基因本体富集分析（Fisher 检验加多重检验校正）和 GO 有向无环图工具。 | ✅ |
| [inmoose](https://pypi.org/project/inmoose/) | Batch-effect correction (ComBat) and differential expression. | 批次效应校正（ComBat）与差异表达。 | B |
| [pyroe](https://pypi.org/project/pyroe/) | Helpers for alevin-fry/salmon references and outputs. | alevin-fry/salmon 参考与输出的辅助工具。 | C |
| [ViennaRNA](https://pypi.org/project/ViennaRNA/) | RNA secondary-structure prediction and analysis (RNAfold etc.). | RNA 二级结构预测与分析（RNAfold 等）。 | B |
| [forgi](https://pypi.org/project/forgi/) | RNA secondary-structure graphs and 3D coarse-graining. | RNA 二级结构图与三维粗粒化。 | B |
| [RiboCode](https://pypi.org/project/RiboCode/) | Identifies translated ORFs from ribosome-profiling data. | 从核糖体测序数据识别翻译的 ORF。 | C |
| [SpliceAI](https://pypi.org/project/spliceai/) | Deep-learning prediction of splice-altering variants. | 深度学习预测影响剪接的变异。 | D |

## Single-cell & spatial omics · 单细胞与空间组学（35）

| Library 库 | What it does | 它是做什么的 | 级别 |
|---|---|---|---|
| [AnnData](https://pypi.org/project/anndata/) | Annotated data matrices, the standard single-cell container. | 带注释的数据矩阵，单细胞数据的标准容器。 | E |
| [Scanpy](https://pypi.org/project/scanpy/) | Single-cell analysis: preprocessing, clustering, embedding, DE. | 单细胞分析：预处理、聚类、降维、差异表达。 | C |
| [scvi-tools](https://pypi.org/project/scvi-tools/) | Probabilistic deep models for single-cell omics. | 单细胞组学的概率深度模型。 | D |
| [Squidpy](https://pypi.org/project/squidpy/) | Spatial single-cell analysis. | 空间单细胞分析。 | C |
| [SpatialData](https://pypi.org/project/spatialdata/) | Unified data framework for spatial omics. | 空间组学的统一数据框架。 | E |
| [MuData](https://pypi.org/project/mudata/) | Multimodal omics data container. | 多模态组学数据容器。 | E |
| [muon](https://pypi.org/project/muon/) | Multimodal single-cell analysis. | 多模态单细胞分析。 | C |
| [scVelo](https://pypi.org/project/scvelo/) | RNA velocity estimation. | RNA 速度估计。 | C |
| [CellRank](https://pypi.org/project/cellrank/) | Cell-fate mapping with Markov chains. | 基于马尔可夫链的细胞命运映射。 | C |
| [decoupler](https://pypi.org/project/decoupler/) | Footprint-based activity inference for pathways and TFs. | 基于足迹的通路与转录因子活性推断。 | C |
| [pertpy](https://pypi.org/project/pertpy/) | Analysis of perturbation experiments. | 扰动实验分析。 | C |
| [LIANA](https://pypi.org/project/liana/) | Cell-cell communication inference. | 细胞间通讯推断。 | C |
| [CellTypist](https://pypi.org/project/celltypist/) | Annotates cell types in scRNA-seq data with logistic-regression models (built-in or custom). | 用逻辑回归模型（内置或自定义）注释 scRNA-seq 数据的细胞类型。 | ⏭ |
| [Scrublet](https://pypi.org/project/scrublet/) | Detects doublets in single-cell RNA-seq data. | 检测单细胞 RNA-seq 数据中的双细胞。 | ⏭ |
| [harmonypy](https://pypi.org/project/harmonypy/) | Harmony batch integration in Python. | Python 版 Harmony 批次整合。 | B |
| [BBKNN](https://pypi.org/project/bbknn/) | Builds a batch-balanced k-nearest-neighbour graph for integrating single-cell batches. | 构建批次平衡的 k 近邻图，用于整合单细胞批次。 | ⏭ |
| [Scanorama](https://pypi.org/project/scanorama/) | Integrates heterogeneous single-cell datasets by panoramic stitching. | 用全景拼接整合异质的单细胞数据集。 | ⏭ |
| [scib](https://pypi.org/project/scib/) | Benchmarking metrics for single-cell data integration. | 单细胞数据整合的评测指标。 | C |
| [Palantir](https://pypi.org/project/palantir/) | Infers pseudotime and cell-fate probabilities along differentiation trajectories. | 沿分化轨迹推断伪时间和细胞命运概率。 | ⏭ |
| [PhenoGraph](https://pypi.org/project/PhenoGraph/) | Graph-based clustering of high-dimensional single-cell data: k-NN graph, Jaccard weights, then Louvain or Leiden communities. | 高维单细胞数据的图聚类：先建 k 近邻图，用 Jaccard 加权，再做 Louvain 或 Leiden 社区发现。 | ✅ |
| [scirpy](https://pypi.org/project/scirpy/) | Single-cell T/B-cell receptor analysis. | 单细胞 T/B 细胞受体分析。 | C |
| [infercnvpy](https://pypi.org/project/infercnvpy/) | Copy-number inference from single-cell transcriptomes. | 从单细胞转录组推断拷贝数。 | C |
| [SnapATAC2](https://pypi.org/project/snapatac2/) | Single-cell ATAC-seq / epigenomics analysis. | 单细胞 ATAC-seq / 表观组分析。 | R |
| [Dynamo](https://pypi.org/project/dynamo-release/) | Single-cell dynamics: vector fields and RNA velocity. | 单细胞动力学：向量场与 RNA 速度。 | C |
| [MAGIC](https://pypi.org/project/magic-impute/) | Diffusion-based imputation of single-cell data. | 基于扩散的单细胞数据插补。 | C |
| [PHATE](https://pypi.org/project/phate/) | Visualization embedding of trajectory structure. | 展示轨迹结构的降维嵌入。 | C |
| [Pegasus](https://pypi.org/project/pegasuspy/) | Scalable single-cell analysis (Broad). | 可扩展的单细胞分析（Broad 研究所）。 | B |
| [rapids-singlecell](https://pypi.org/project/rapids-singlecell/) | GPU-accelerated Scanpy functions. | GPU 加速的 Scanpy 函数。 | D |
| [CellOracle](https://pypi.org/project/celloracle/) | Gene-regulatory-network based in-silico perturbation. | 基于基因调控网络的计算机模拟扰动。 | C |
| [pySCENIC](https://pypi.org/project/pyscenic/) | Gene regulatory network inference (SCENIC). | 基因调控网络推断（SCENIC）。 | C |
| [Leiden (leidenalg)](https://pypi.org/project/leidenalg/) | Leiden community detection, used for clustering. | Leiden 社区发现算法，用于聚类。 | B |
| [PyNNDescent](https://pypi.org/project/pynndescent/) | Approximate nearest-neighbour graphs (used by Scanpy/UMAP). | 近似最近邻图（Scanpy/UMAP 所用）。 | C |
| [UMAP](https://pypi.org/project/umap-learn/) | Uniform manifold approximation and projection. | 统一流形近似与投影降维。 | C |
| [Tangram](https://pypi.org/project/tangram-sc/) | Maps single-cell data onto spatial data. | 把单细胞数据映射到空间数据上。 | D |
| [cell2location](https://pypi.org/project/cell2location/) | Spatial deconvolution of cell types (Bayesian). | 细胞类型的空间解卷积（贝叶斯）。 | D |

## Epigenomics, chromatin & 3D genome · 表观基因组、染色质与三维基因组（11）

| Library 库 | What it does | 它是做什么的 | 级别 |
|---|---|---|---|
| [MACS3](https://pypi.org/project/MACS3/) | ChIP-seq/ATAC-seq peak calling. | ChIP-seq/ATAC-seq 峰识别。 | B |
| [cooler](https://pypi.org/project/cooler/) | Sparse storage of Hi-C contact matrices (.cool). | Hi-C 接触矩阵的稀疏存储（.cool）。 | C |
| [cooltools](https://pypi.org/project/cooltools/) | Analysis of Hi-C maps: compartments, TADs, dots. | Hi-C 图分析：区室、TAD、环点。 | B |
| [pairtools](https://pypi.org/project/pairtools/) | Processing Hi-C read pairs. | 处理 Hi-C 读段对。 | B |
| [HiCExplorer](https://pypi.org/project/HiCExplorer/) | Hi-C processing, normalisation and TAD calling. | Hi-C 处理、归一化与 TAD 识别。 | C |
| [hic-straw](https://pypi.org/project/hic-straw/) | Reads .hic files (Juicer). | 读取 .hic 文件（Juicer）。 | B |
| [Chromosight](https://pypi.org/project/chromosight/) | Pattern detection (loops, borders) in Hi-C maps. | Hi-C 图中的模式检测（环、边界）。 | C |
| [TOBIAS](https://pypi.org/project/tobias/) | Transcription-factor footprinting from ATAC-seq. | 基于 ATAC-seq 的转录因子足迹分析。 | B |
| [episcanpy](https://pypi.org/project/episcanpy/) | Epigenomic single-cell analysis on Scanpy. | 基于 Scanpy 的单细胞表观组分析。 | C |
| [modbamtools](https://pypi.org/project/modbamtools/) | Tools for modified-base (methylation) BAM files. | 修饰碱基（甲基化）BAM 文件工具。 | C |
| [methylprep](https://pypi.org/project/methylprep/) | Processing Illumina methylation arrays. | 处理 Illumina 甲基化芯片。 | C |

## Proteomics & protein sequence features · 蛋白质组学与蛋白序列特征（14）

| Library 库 | What it does | 它是做什么的 | 级别 |
|---|---|---|---|
| [AlphaPept](https://pypi.org/project/alphapept/) | End-to-end mass-spec proteomics pipeline (Numba). | 端到端质谱蛋白质组流程（Numba）。 | C |
| [AlphaTims](https://pypi.org/project/alphatims/) | Indexing and access of Bruker timsTOF data. | Bruker timsTOF 数据的索引与访问。 | C |
| [AlphaBase](https://pypi.org/project/alphabase/) | Base data structures for the AlphaX proteomics ecosystem. | AlphaX 蛋白质组生态的基础数据结构。 | C |
| [sagepy](https://pypi.org/project/sagepy/) | Python bindings to the Sage proteomics search engine. | Sage 蛋白质组搜索引擎的 Python 绑定。 | C |
| [psm_utils](https://pypi.org/project/psm-utils/) | Common utilities for peptide-spectrum matches. | 肽谱匹配的通用工具。 | C |
| [MS²PIP](https://pypi.org/project/ms2pip/) | Predicts MS2 fragment-ion intensities. | 预测二级质谱碎片离子强度。 | D |
| [DeepLC](https://pypi.org/project/deeplc/) | Retention-time prediction for peptides. | 肽段保留时间预测。 | D |
| [MS²Rescore](https://pypi.org/project/ms2rescore/) | Rescoring PSMs with predicted features. | 用预测特征对 PSM 重新打分。 | C |
| [mokapot](https://pypi.org/project/mokapot/) | Semi-supervised PSM rescoring (Percolator-like). | 半监督 PSM 重打分（类 Percolator）。 | C |
| [PyProphet](https://pypi.org/project/pyprophet/) | Statistical validation of targeted (DIA/SWATH) proteomics. | 靶向（DIA/SWATH）蛋白质组的统计验证。 | B |
| [propy3](https://pypi.org/project/propy3/) | Computes protein sequence descriptors: composition, autocorrelation, CTD, quasi-sequence-order and pseudo-amino-acid composition (Python 3 port of propy). | 计算蛋白序列描述符：组成、自相关、CTD、准序列序和伪氨基酸组成（propy 的 Python 3 版本）。 | ✅ |
| [modlAMP](https://pypi.org/project/modlamp/) | Peptide and protein descriptors, sequence generation and in silico peptide design/QSAR, built for antimicrobial peptides. | 肽和蛋白序列的描述符、序列生成与计算机辅助肽设计/QSAR，最初为抗菌肽而做。 | ✅ |
| [pyopenms-viz](https://pypi.org/project/pyopenms-viz/) | Mass-spec plotting backends (matplotlib/bokeh/plotly). | 质谱绘图后端（matplotlib/bokeh/plotly）。 | E |
| [Casanovo](https://pypi.org/project/casanovo/) | Transformer de novo peptide sequencing. | Transformer 从头肽段测序。 | D |

## Structural biology & cryo-EM · 结构生物学与冷冻电镜（18）

| Library 库 | What it does | 它是做什么的 | 级别 |
|---|---|---|---|
| [Graphein](https://pypi.org/project/graphein/) | Graph and geometric representations of proteins and RNA. | 蛋白与 RNA 的图与几何表示。 | C |
| [PyDSSP](https://pypi.org/project/pydssp/) | DSSP secondary-structure assignment in Python/PyTorch. | Python/PyTorch 版 DSSP 二级结构指认。 | D |
| [tmtools](https://pypi.org/project/tmtools/) | Python bindings to TM-align. | TM-align 的 Python 绑定。 | B |
| [PeptideBuilder](https://pypi.org/project/PeptideBuilder/) | Builds model peptide structures from specified backbone and side-chain geometry (needs Biopython). | 按指定的主链和侧链几何构建模型肽结构（依赖 Biopython）。 | ⏭ |
| [pyKVFinder](https://pypi.org/project/pyKVFinder/) | Cavity detection and characterisation in proteins. | 蛋白质口袋检测与表征。 | B |
| [python-ihm](https://pypi.org/project/ihm/) | Reads and writes mmCIF and BinaryCIF files for integrative/hybrid modelling (IHM). | 读写整合/杂合建模（IHM）的 mmCIF 与 BinaryCIF 文件。 | ✅ |
| [pdbeccdutils](https://pypi.org/project/pdbeccdutils/) | Parses and processes small molecules from the wwPDB chemical component dictionary (PDBe). | 解析并处理 wwPDB 化学组分字典（PDBe）里的小分子。 | ⏭ |
| [mrcfile](https://pypi.org/project/mrcfile/) | Reads and writes MRC/CCP4 density maps. | 读写 MRC/CCP4 电子密度图。 | E |
| [starfile](https://pypi.org/project/starfile/) | Reads and writes RELION STAR files into pandas. | 把 RELION STAR 文件读写为 pandas。 | E |
| [atomium](https://pypi.org/project/atomium/) | Reads, edits and writes macromolecular structures (.pdb, .cif, .mmtf) as chain, residue and atom objects, with spatial queries. | 以链、残基、原子对象读取、编辑和写出大分子结构（.pdb、.cif、.mmtf），并支持空间邻近查询。 | ✅ |
| [ProteinShake](https://pypi.org/project/proteinshake/) | Protein structure datasets for deep learning. | 面向深度学习的蛋白结构数据集。 | D |
| [OpenFold](https://pypi.org/project/openfold/) | Trainable PyTorch reproduction of AlphaFold2. | 可训练的 PyTorch 版 AlphaFold2 复现。 | D |
| [ColabFold](https://pypi.org/project/colabfold/) | Fast, accessible protein structure prediction (AF2/MMseqs2). | 快速易用的蛋白结构预测（AF2/MMseqs2）。 | D |
| [Boltz](https://pypi.org/project/boltz/) | Open biomolecular structure and affinity prediction. | 开源生物大分子结构与亲和力预测。 | D |
| [Chai-1](https://pypi.org/project/chai_lab/) | Multi-modal biomolecular structure prediction. | 多模态生物大分子结构预测。 | D |
| [cryoDRGN](https://pypi.org/project/cryodrgn/) | Neural reconstruction of heterogeneous cryo-EM structures. | 冷冻电镜异质结构的神经网络重建。 | D |
| [DockQ](https://pypi.org/project/dockq/) | Quality measure for docking models of proteins, nucleic acids and small molecules. | 蛋白质、核酸和小分子对接模型的质量评分。 | ⏭ |
| [pdb_numpy](https://pypi.org/project/pdb-numpy/) | Reads, edits and writes PDB/mmCIF coordinates with NumPy; deprecated upstream in favour of pdb_cpp. | 用 NumPy 读取、编辑和写出 PDB/mmCIF 坐标；上游已弃用，改推荐 pdb_cpp。 | ⏭ |

## Phylogenetics, evolution & coalescent simulation · 系统发育、进化与溯祖模拟（12）

| Library 库 | What it does | 它是做什么的 | 级别 |
|---|---|---|---|
| [ETE Toolkit](https://pypi.org/project/ete3/) | Explores, annotates and visualises phylogenetic trees. | 浏览、注释和可视化系统发育树。 | ⏭ |
| [DendroPy](https://pypi.org/project/DendroPy/) | Reads, writes, simulates and analyses phylogenetic trees and character data, including community phylogenetics (SES-MPD/MNTD). | 读写、模拟和分析系统发育树与性状数据，也包括群落系统发育（SES-MPD/MNTD）。 | ✅ |
| [TreeSwift](https://pypi.org/project/treeswift/) | Parses, traverses and manipulates large rooted trees quickly (pure Python). | 快速解析、遍历和操作大型有根树（纯 Python）。 | ✅ |
| [toytree](https://pypi.org/project/toytree/) | Parses, plots and manipulates phylogenetic trees, with numerical and evolutionary analyses. | 解析、绘制、操作系统发育树，并支持数值与进化分析。 | ✅ |
| [PhyKIT](https://pypi.org/project/phykit/) | UNIX shell toolkit for processing and analysing phylogenomic data (alignments and trees). | 处理和分析系统发育基因组数据（比对和树）的命令行工具集。 | ⏭ |
| [Pyvolve](https://pypi.org/project/Pyvolve/) | Simulates nucleotide, amino-acid and codon sequence evolution along a phylogeny under continuous-time Markov models. | 在系统树上按连续时间马尔可夫模型模拟核苷酸、氨基酸和密码子序列的进化。 | ✅ |
| [Nextstrain augur](https://pypi.org/project/nextstrain-augur/) | Pathogen phylodynamics pipeline (Nextstrain). | 病原体系统动力学流程（Nextstrain）。 | C |
| [baltic](https://pypi.org/project/baltic/) | Parses, manipulates and plots annotated phylogenetic trees, such as BEAST MCC trees. | 解析、操作并绘制带注释的系统树，例如 BEAST 的 MCC 树。 | ✅ |
| [PastML](https://pypi.org/project/pastml/) | Ancestral character reconstruction on trees. | 系统树上的祖先性状重建。 | C |
| [TreeTime](https://pypi.org/project/phylo-treetime/) | Maximum-likelihood molecular clock and dating. | 最大似然分子钟与定年。 | C |
| [newick](https://pypi.org/project/newick/) | Reads and writes the Newick tree format (python-newick). | 读写 Newick 树格式（python-newick）。 | ✅ |
| [phylodm](https://pypi.org/project/phylodm/) | Efficient phylogenetic distance matrices. | 高效的系统发育距离矩阵。 | R |

## Metagenomics, microbiome & ecology · 宏基因组、微生物组与生态学（15）

| Library 库 | What it does | 它是做什么的 | 级别 |
|---|---|---|---|
| [sourmash](https://pypi.org/project/sourmash/) | MinHash sketches for genome and metagenome comparison. | MinHash 草图，用于基因组与宏基因组比较。 | R |
| [biom-format](https://pypi.org/project/biom-format/) | Biological Observation Matrix format (QIIME/microbiome tables). | 生物观测矩阵格式（QIIME/微生物组表）。 | B |
| [MetaPhlAn](https://pypi.org/project/metaphlan/) | Taxonomic profiling of metagenomes with marker genes. | 基于标记基因的宏基因组物种组成分析。 | C |
| [CheckM](https://pypi.org/project/checkm-genome/) | Completeness and contamination of microbial genomes. | 微生物基因组的完整度与污染度评估。 | C |
| [CheckM2](https://pypi.org/project/CheckM2/) | ML-based genome quality assessment. | 基于机器学习的基因组质量评估。 | D |
| [GTDB-Tk](https://pypi.org/project/gtdbtk/) | Taxonomic classification against the GTDB. | 基于 GTDB 的物种分类。 | C |
| [dRep](https://pypi.org/project/drep/) | Genome dereplication. | 基因组去冗余。 | C |
| [inStrain](https://pypi.org/project/inStrain/) | Strain-level population genomics from metagenomes. | 宏基因组的菌株水平群体基因组学。 | C |
| [pyani](https://pypi.org/project/pyani/) | Average nucleotide identity for whole genomes. | 全基因组平均核苷酸一致性。 | C |
| [anvi'o](https://pypi.org/project/anvio/) | Interactive platform for meta-'omics. | 交互式宏组学分析平台。 | C |
| [songbird](https://pypi.org/project/songbird/) | Multinomial regression for compositional microbiome data. | 微生物组成数据的多项回归。 | D |
| [emperor](https://pypi.org/project/emperor/) | Interactive ordination plots (QIIME). | 交互式排序图（QIIME）。 | E |
| [kraken-biom](https://pypi.org/project/kraken-biom/) | Converts Kraken reports to BIOM tables. | 把 Kraken 报告转换为 BIOM 表。 | E |
| [genomad](https://pypi.org/project/genomad/) | Identifies plasmids and viruses in sequencing data. | 在测序数据中识别质粒与病毒。 | D |
| [GECCO](https://pypi.org/project/gecco-tool/) | Biosynthetic gene cluster detection with CRFs. | 用条件随机场检测生物合成基因簇。 | C |

## Systems biology & metabolic modelling · 系统生物学与代谢建模（23）

| Library 库 | What it does | 它是做什么的 | 级别 |
|---|---|---|---|
| [COBRApy](https://pypi.org/project/cobra/) | Constraint-based metabolic modelling (FBA, FVA). | 基于约束的代谢建模（FBA、FVA）。 | C |
| [optlang](https://pypi.org/project/optlang/) | Modelling language for optimisation problems (COBRApy backend). | 优化问题建模语言（COBRApy 后端）。 | C |
| [MEMOTE](https://pypi.org/project/memote/) | Quality testing of genome-scale metabolic models. | 基因组尺度代谢模型的质量测试。 | C |
| [Escher](https://pypi.org/project/Escher/) | Pathway map visualization for metabolic models. | 代谢模型的通路图可视化。 | E |
| [MASSpy](https://pypi.org/project/masspy/) | Mass-action kinetic modelling of metabolism. | 代谢的质量作用动力学建模。 | C |
| [ModelSEEDpy](https://pypi.org/project/ModelSEEDpy/) | Metabolic model reconstruction (ModelSEED). | 代谢模型重构（ModelSEED）。 | C |
| [CarveMe](https://pypi.org/project/carveme/) | Automated genome-scale metabolic model reconstruction. | 自动构建基因组尺度代谢模型。 | C |
| [libRoadRunner](https://pypi.org/project/libroadrunner/) | High-performance SBML simulation engine. | 高性能 SBML 模拟引擎。 | B |
| [python-libsbml](https://pypi.org/project/python-libsbml/) | Reading, writing and validating SBML. | SBML 的读写与校验。 | B |
| [Antimony](https://pypi.org/project/antimony/) | Human-readable model definition language for SBML. | 可读的 SBML 模型定义语言。 | B |
| [basico](https://pypi.org/project/copasi-basico/) | Simplified Python interface to COPASI. | COPASI 的简化 Python 接口。 | C |
| [PySB](https://pypi.org/project/pysb/) | Rule-based modelling of biochemical systems. | 生化系统的基于规则建模。 | C |
| [PyBioNetGen](https://pypi.org/project/bionetgen/) | Python interface for BioNetGen rule-based models. | BioNetGen 规则模型的 Python 接口。 | C |
| [GillesPy2](https://pypi.org/project/gillespy2/) | Stochastic simulation (Gillespie SSA) of biochemical systems. | 生化系统的随机模拟（Gillespie SSA）。 | C |
| [pyPESTO](https://pypi.org/project/pypesto/) | Parameter estimation toolbox for systems biology. | 系统生物学参数估计工具箱。 | C |
| [AMICI](https://pypi.org/project/amici/) | ODE simulation and sensitivities for SBML/PySB models. | SBML/PySB 模型的 ODE 模拟与灵敏度分析。 | B |
| [PEtab](https://pypi.org/project/petab/) | Parameter-estimation problem format. | 参数估计问题的标准格式。 | E |
| [BioCRNpyler](https://pypi.org/project/BioCRNpyler/) | Compiles chemical reaction network models of circuits. | 把生物线路编译为化学反应网络模型。 | C |
| [sbmlutils](https://pypi.org/project/sbmlutils/) | Utilities for creating and manipulating SBML. | SBML 创建与操作工具。 | C |
| [PyDREAM](https://pypi.org/project/pydream/) | DREAM(ZS) MCMC sampling for model calibration. | 用于模型标定的 DREAM(ZS) MCMC 采样。 | C |
| [Smoldyn](https://pypi.org/project/smoldyn/) | Particle-based spatial stochastic simulation. | 基于粒子的空间随机模拟。 | B |
| [MaBoSS](https://pypi.org/project/maboss/) | Boolean network stochastic simulation. | 布尔网络随机模拟。 | C |
| [boolean.py](https://pypi.org/project/boolean.py/) | Defines boolean algebras and parses boolean expressions. | 定义布尔代数并解析布尔表达式。 | C |

## Synthetic biology & DNA design · 合成生物学与 DNA 设计（11）

| Library 库 | What it does | 它是做什么的 | 级别 |
|---|---|---|---|
| [pydna](https://pypi.org/project/pydna/) | Simulates cloning, PCR, restriction digests and homologous-recombination/Gibson assembly on double-stranded DNA. | 对双链 DNA 模拟克隆、PCR、酶切以及同源重组/Gibson 组装。 | ⏭ |
| [DNA Chisel](https://pypi.org/project/dnachisel/) | Optimises DNA sequences under constraints and objectives (codon optimisation, avoiding sites and hairpins, GC content, ...). | 在约束与目标下优化 DNA 序列（密码子优化、避开酶切位点和发夹、GC 含量等）。 | ✅ |
| [DnaCauldron](https://pypi.org/project/dnacauldron/) | Simulates Golden Gate, Gibson and other DNA cloning assemblies. | 模拟 Golden Gate、Gibson 等 DNA 克隆组装。 | ⏭ |
| [GoldenHinges](https://pypi.org/project/goldenhinges/) | Finds sets of compatible overhangs, and the cut points that produce them, for multipart assembly such as Golden Gate. | 为 Golden Gate 等多片段组装找出相互兼容的粘性末端集合，以及产生它们的切割位置。 | ⏭ |
| [pySBOL3](https://pypi.org/project/sbol3/) | Synthetic Biology Open Language v3. | 合成生物学开放语言 SBOL3。 | E |
| [pySBOL2](https://pypi.org/project/sbol2/) | Synthetic Biology Open Language v2. | 合成生物学开放语言 SBOL2。 | E |
| [DNA Features Viewer](https://pypi.org/project/dna-features-viewer/) | Plots annotated DNA sequence maps. | 绘制带注释的 DNA 序列图。 | E |
| [genedom](https://pypi.org/project/genedom/) | Domesticates genetic parts: edits their sequences to fit an assembly standard and writes reports. | 遗传元件“驯化”：修改序列使其符合组装标准，并生成报告。 | ⏭ |
| [saboteurs](https://pypi.org/project/saboteurs/) | Detects bad elements ("weakest links") from success/failure data, e.g. DNA parts behind failed assemblies. | 从成功/失败数据中找出有问题的元素（“最薄弱环节”），例如导致组装失败的 DNA 元件。 | ⏭ |
| [geneblocks](https://pypi.org/project/geneblocks/) | Compares DNA sequences: finds common blocks in a group of sequences and the differences between two. | 比较 DNA 序列：找出一组序列的共同区块，以及两条序列之间的差异。 | ⏭ |
| [Ostir](https://pypi.org/project/OSTIR/) | Open-source translation initiation rate (RBS) calculator. | 开源翻译起始速率（RBS）计算器。 | C |

## Neuroscience & electrophysiology · 神经科学与电生理（25）

| Library 库 | What it does | 它是做什么的 | 级别 |
|---|---|---|---|
| [MNE-Python](https://pypi.org/project/mne/) | MEG/EEG analysis and visualization. | MEG/EEG 分析与可视化。 | C |
| [Neo](https://pypi.org/project/neo/) | Data model and I/O for electrophysiology recordings. | 电生理记录的数据模型与读写。 | E |
| [Elephant](https://pypi.org/project/elephant/) | Analyses neurophysiological data: spike trains, LFP and analog signals. | 分析神经电生理数据：峰电位序列、LFP 和模拟信号。 | ⏭ |
| [SpikeInterface](https://pypi.org/project/spikeinterface/) | Unified framework for spike sorting. | 峰电位分选的统一框架。 | C |
| [PyNWB](https://pypi.org/project/pynwb/) | Neurodata Without Borders file format API. | NWB 神经数据格式接口。 | E |
| [Brian2](https://pypi.org/project/Brian2/) | Spiking neural network simulator. | 脉冲神经网络模拟器。 | B |
| [NEURON](https://pypi.org/project/neuron/) | Simulator for neurons and networks of neurons. | 神经元与神经网络模拟器。 | B |
| [PyNN](https://pypi.org/project/PyNN/) | Simulator-independent spiking network description. | 与模拟器无关的脉冲网络描述。 | C |
| [Nilearn](https://pypi.org/project/nilearn/) | Statistical learning on neuroimaging data. | 神经影像数据的统计学习。 | C |
| [NiBabel](https://pypi.org/project/nibabel/) | Reads and writes neuroimaging formats (NIfTI etc.). | 读写神经影像格式（NIfTI 等）。 | E |
| [DIPY](https://pypi.org/project/dipy/) | Diffusion MRI analysis and tractography. | 弥散磁共振分析与纤维追踪。 | B |
| [Nipype](https://pypi.org/project/nipype/) | Neuroimaging pipeline interfaces. | 神经影像流程接口。 | C |
| [AllenSDK](https://pypi.org/project/allensdk/) | Access to Allen Institute brain data. | 访问艾伦研究所的脑数据。 | E |
| [pyABF](https://pypi.org/project/pyabf/) | Reads Axon Binary Format patch-clamp files. | 读取 Axon ABF 膜片钳文件。 | E |
| [NeuroKit2](https://pypi.org/project/neurokit2/) | Physiological signal processing (ECG, EDA, EEG, RSP). | 生理信号处理（ECG、EDA、EEG、呼吸）。 | C |
| [YASA](https://pypi.org/project/yasa/) | Automated sleep staging and sleep analysis. | 自动睡眠分期与睡眠分析。 | C |
| [specparam (FOOOF)](https://pypi.org/project/fooof/) | Parameterising neural power spectra. | 神经功率谱参数化。 | C |
| [pynapple](https://pypi.org/project/pynapple/) | Neural time-series analysis toolbox. | 神经时间序列分析工具箱。 | C |
| [suite2p](https://pypi.org/project/suite2p/) | Calcium-imaging registration, ROI detection and spike extraction. | 钙成像配准、ROI 检测与放电提取。 | D |
| [DeepLabCut](https://pypi.org/project/deeplabcut/) | Markerless pose estimation of animals. | 动物无标记姿态估计。 | D |
| [BrainGlobe Atlas API](https://pypi.org/project/brainglobe-atlasapi/) | Unified access to brain atlases. | 统一访问脑图谱。 | E |
| [pyEDFlib](https://pypi.org/project/pyEDFlib/) | Reads and writes EDF/BDF biosignal files. | 读写 EDF/BDF 生物信号文件。 | B |
| [MNE-BIDS](https://pypi.org/project/mne-bids/) | BIDS organisation of MEG/EEG data. | 按 BIDS 组织 MEG/EEG 数据。 | E |
| [Kilosort](https://pypi.org/project/kilosort/) | GPU spike sorting. | GPU 峰电位分选。 | D |
| [AntroPy](https://pypi.org/project/antropy/) | Entropy and complexity measures for time series (Numba). | 时间序列的熵与复杂度指标（Numba）。 | C |

## Bioimage analysis & microscopy · 生物图像分析与显微成像（24）

| Library 库 | What it does | 它是做什么的 | 级别 |
|---|---|---|---|
| [napari](https://pypi.org/project/napari/) | Multi-dimensional image viewer for Python. | 多维图像查看器。 | E |
| [CellProfiler](https://pypi.org/project/cellprofiler/) | Image-based cell phenotyping pipelines. | 基于图像的细胞表型分析流程。 | C |
| [Cellpose](https://pypi.org/project/cellpose/) | Generalist cell and nucleus segmentation. | 通用细胞与细胞核分割。 | D |
| [StarDist](https://pypi.org/project/stardist/) | Star-convex object detection for nuclei. | 星凸形状的细胞核检测。 | D |
| [tifffile](https://pypi.org/project/tifffile/) | Reads and writes TIFF/OME-TIFF microscopy files. | 读写 TIFF/OME-TIFF 显微图像。 | E |
| [bioio](https://pypi.org/project/bioio/) | Unified reading of microscopy image formats. | 统一读取显微图像格式。 | E |
| [ome-zarr](https://pypi.org/project/ome-zarr/) | OME-NGFF (OME-Zarr) reader and writer. | OME-NGFF（OME-Zarr）读写。 | E |
| [nd2](https://pypi.org/project/nd2/) | Reads Nikon .nd2 files. | 读取尼康 .nd2 文件。 | E |
| [readlif](https://pypi.org/project/readlif/) | Reads Leica .lif files. | 读取徕卡 .lif 文件。 | E |
| [czifile](https://pypi.org/project/czifile/) | Reads Zeiss .czi files. | 读取蔡司 .czi 文件。 | E |
| [pyclesperanto](https://pypi.org/project/pyclesperanto/) | GPU-accelerated image processing (OpenCL). | GPU 加速图像处理（OpenCL）。 | D |
| [trackpy](https://pypi.org/project/trackpy/) | Locates particles in images and links them into trajectories (Crocker-Grier). | 在图像中定位粒子并连成轨迹（Crocker-Grier 算法）。 | ⏭ |
| [btrack](https://pypi.org/project/btrack/) | Bayesian multi-object cell tracking. | 贝叶斯多目标细胞追踪。 | B |
| [LapTrack](https://pypi.org/project/laptrack/) | Tracks cells or particles across frames with the linear assignment (LAP) framework, including gap closing and track splitting/merging. | 用线性分配（LAP）框架在帧间追踪细胞或粒子，支持间隙闭合与轨迹分裂/合并。 | ✅ |
| [PyImageJ](https://pypi.org/project/pyimagej/) | Python bridge to ImageJ/Fiji. | 连接 ImageJ/Fiji 的 Python 桥。 | E |
| [pystackreg](https://pypi.org/project/pystackreg/) | Image stack registration (TurboReg/StackReg). | 图像栈配准（TurboReg/StackReg）。 | B |
| [SimpleITK](https://pypi.org/project/simpleitk/) | Simplified interface to ITK image analysis. | ITK 图像分析的简化接口。 | B |
| [Pycro-Manager](https://pypi.org/project/pycromanager/) | Python control of Micro-Manager microscopes. | 用 Python 控制 Micro-Manager 显微镜。 | E |
| [Skan](https://pypi.org/project/skan/) | Analyses skeleton images of thin, network-like objects: branches, junctions and lengths. | 分析细长网络状物体的骨架图像：分支、交点和长度。 | ⏭ |
| [mahotas](https://pypi.org/project/mahotas/) | Computer vision for bioimage analysis (C++). | 生物图像的计算机视觉（C++）。 | B |
| [CAREamics](https://pypi.org/project/careamics/) | Deep-learning image restoration (CARE, Noise2Void). | 深度学习图像复原（CARE、Noise2Void）。 | D |
| [micro-sam](https://pypi.org/project/micro-sam/) | Segment Anything for microscopy. | 面向显微图像的 Segment Anything。 | D |
| [scikit-image](https://pypi.org/project/scikit-image/) | General image processing widely used in bioimaging. | 通用图像处理，生物成像中广泛使用。 | B |
| [centrosome](https://pypi.org/project/centrosome/) | Image-processing algorithms behind CellProfiler. | CellProfiler 背后的图像处理算法。 | B |

## Biomedical imaging, biostatistics & epidemiology · 医学影像、生物统计与流行病学（13）

| Library 库 | What it does | 它是做什么的 | 级别 |
|---|---|---|---|
| [pydicom](https://pypi.org/project/pydicom/) | Reads and writes DICOM medical images. | 读写 DICOM 医学影像。 | E |
| [MONAI](https://pypi.org/project/monai/) | Deep learning for medical imaging (PyTorch). | 医学影像深度学习（PyTorch）。 | D |
| [TorchIO](https://pypi.org/project/torchio/) | Medical-image loading, augmentation and patching. | 医学影像读取、增强与分块。 | D |
| [PyRadiomics](https://pypi.org/project/pyradiomics/) | Radiomic feature extraction from medical images. | 从医学影像提取影像组学特征。 | B |
| [MedPy](https://pypi.org/project/MedPy/) | Medical (high-dimensional) image processing, with metrics and graph-cut tools. | 医学（高维）图像处理，含评价指标与图割工具。 | ⏭ |
| [lifelines](https://pypi.org/project/lifelines/) | Survival analysis (Kaplan-Meier, Cox). | 生存分析（Kaplan-Meier、Cox）。 | C |
| [scikit-survival](https://pypi.org/project/scikit-survival/) | Survival analysis with scikit-learn API. | 兼容 scikit-learn 接口的生存分析。 | B |
| [Covasim](https://pypi.org/project/covasim/) | Agent-based COVID-19 epidemic model. | 基于个体的新冠疫情模型。 | C |
| [Starsim](https://pypi.org/project/starsim/) | Agent-based disease modelling framework. | 基于个体的疾病建模框架。 | C |
| [EoN](https://pypi.org/project/EoN/) | Simulates SIR/SIS (and more general) epidemics on networks and solves the matching ODE approximations, on top of NetworkX. | 在网络上模拟 SIR/SIS（及更一般的）流行病，并求解对应的常微分方程近似；基于 NetworkX。 | ✅ |
| [epiweeks](https://pypi.org/project/epiweeks/) | CDC/MMWR epidemiological weeks. | CDC/MMWR 流行病学周。 | E |
| [PyHealth](https://pypi.org/project/pyhealth/) | Healthcare deep-learning toolkit (EHR). | 医疗深度学习工具包（电子病历）。 | D |
| [pingouin](https://pypi.org/project/pingouin/) | Statistics on pandas: ANOVA, post-hoc tests, correlations, regression, effect sizes and power. | 基于 pandas 的统计包：方差分析、事后检验、相关、回归、效应量和功效分析。 | ⏭ |

## Biological machine learning & foundation models · 生物机器学习与基础模型（11）

| Library 库 | What it does | 它是做什么的 | 级别 |
|---|---|---|---|
| [ESM (fair-esm)](https://pypi.org/project/fair-esm/) | Evolutionary Scale Modeling protein language models. | 进化尺度蛋白语言模型 ESM。 | D |
| [ESM3](https://pypi.org/project/esm/) | EvolutionaryScale ESM3/ESM C models. | EvolutionaryScale 的 ESM3/ESM C 模型。 | D |
| [Kipoi](https://pypi.org/project/kipoi/) | Model zoo for genomics. | 基因组学模型库。 | D |
| [Selene](https://pypi.org/project/selene-sdk/) | Deep learning for biological sequences. | 生物序列深度学习框架。 | D |
| [enformer-pytorch](https://pypi.org/project/enformer-pytorch/) | Enformer gene-expression prediction from DNA. | 从 DNA 预测基因表达的 Enformer。 | D |
| [tangermeme](https://pypi.org/project/tangermeme/) | Utilities for genomic sequence-to-function models. | 基因组序列到功能模型的工具。 | D |
| [bpnet-lite](https://pypi.org/project/bpnet-lite/) | BPNet/ChromBPNet base-resolution models. | BPNet/ChromBPNet 碱基分辨率模型。 | D |
| [scGPT](https://pypi.org/project/scgpt/) | Single-cell foundation model. | 单细胞基础模型。 | D |
| [bio-embeddings](https://pypi.org/project/bio-embeddings/) | Protein language-model embeddings pipeline. | 蛋白语言模型嵌入流程。 | D |
| [AlphaGenome](https://pypi.org/project/alphagenome/) | Client for DeepMind's AlphaGenome API. | DeepMind AlphaGenome 接口客户端。 | D |
| [transformers](https://pypi.org/project/transformers/) | Hugging Face models, incl. DNA/protein LMs (Nucleotide Transformer, ProtBERT). | Hugging Face 模型库，含 DNA/蛋白语言模型。 | D |

## Annotation, ontologies & databases · 注释、本体与数据库（21）

| Library 库 | What it does | 它是做什么的 | 级别 |
|---|---|---|---|
| [gffutils](https://pypi.org/project/gffutils/) | GFF/GTF annotation database (SQLite). | GFF/GTF 注释数据库（SQLite）。 | C |
| [PyEnsembl](https://pypi.org/project/pyensembl/) | Local access to Ensembl gene annotations. | 本地访问 Ensembl 基因注释。 | C |
| [mygene](https://pypi.org/project/mygene/) | Client for MyGene.info gene annotation. | MyGene.info 基因注释客户端。 | E |
| [biothings_client](https://pypi.org/project/biothings-client/) | Client for BioThings APIs (genes, variants, chemicals). | BioThings 接口客户端（基因、变异、化合物）。 | E |
| [gget](https://pypi.org/project/gget/) | Quick queries of genomic databases from the command line/Python. | 在命令行/Python 中快速查询基因组数据库。 | E |
| [pybiomart](https://pypi.org/project/pybiomart/) | Client for Ensembl BioMart. | Ensembl BioMart 客户端。 | E |
| [genomepy](https://pypi.org/project/genomepy/) | Download and manage genomes and annotations. | 下载与管理基因组及注释。 | E |
| [pyliftover](https://pypi.org/project/pyliftover/) | Converts genome coordinates between assemblies using UCSC liftOver chain files (single points only); pure Python. | 用 UCSC liftOver 链文件在不同基因组版本之间转换坐标（只支持单点）；纯 Python。 | ✅ |
| [pronto](https://pypi.org/project/pronto/) | Ontology library for OBO and OWL (via fastobo). | OBO/OWL 本体库（基于 fastobo）。 | C |
| [fastobo](https://pypi.org/project/fastobo/) | Faultless OBO 1.4 parser. | 严格的 OBO 1.4 解析器。 | R |
| [obonet](https://pypi.org/project/obonet/) | Loads OBO-format ontologies (such as the Gene Ontology) into a NetworkX graph. | 把 OBO 格式的本体（如基因本体 GO）读成 NetworkX 图。 | ✅ |
| [Bioregistry](https://pypi.org/project/bioregistry/) | Registry of biological identifiers and prefixes. | 生物标识符与前缀注册表。 | E |
| [PyOBO](https://pypi.org/project/pyobo/) | Unified access to biological ontologies and nomenclatures. | 统一访问生物本体与命名体系。 | E |
| [pyJASPAR](https://pypi.org/project/pyjaspar/) | Access to JASPAR transcription-factor motifs. | 访问 JASPAR 转录因子基序。 | E |
| [unipressed](https://pypi.org/project/unipressed/) | Client for the UniProt REST API. | UniProt REST 接口客户端。 | E |
| [ncbi-datasets-pylib](https://pypi.org/project/ncbi-datasets-pylib/) | Client for NCBI Datasets. | NCBI Datasets 客户端。 | E |
| [intermine](https://pypi.org/project/intermine/) | Client for InterMine databases (FlyMine etc.). | InterMine 数据库客户端（FlyMine 等）。 | E |
| [PyHPO](https://pypi.org/project/pyhpo/) | Human Phenotype Ontology analysis. | 人类表型本体分析。 | C |
| [OmniPath](https://pypi.org/project/omnipath/) | Client for the OmniPath signalling database. | OmniPath 信号通路数据库客户端。 | E |
| [INDRA](https://pypi.org/project/indra/) | Automated assembly of mechanistic models from literature. | 从文献自动组装机制模型。 | E |
| [gffpandas](https://pypi.org/project/gffpandas/) | Reads GFF3 annotations into pandas data frames. | 把 GFF3 注释读入 pandas 数据框。 | ⏭ |

## Visualization · 可视化（11）

| Library 库 | What it does | 它是做什么的 | 级别 |
|---|---|---|---|
| [pyGenomeTracks](https://pypi.org/project/pyGenomeTracks/) | Publication-quality genome browser tracks. | 出版级基因组浏览器轨道图。 | E |
| [logomaker](https://pypi.org/project/logomaker/) | Sequence logos with matplotlib. | 用 matplotlib 绘制序列标识图。 | E |
| [pyCirclize](https://pypi.org/project/pyCirclize/) | Circos-style circular plots. | Circos 风格的环形图。 | E |
| [UpSetPlot](https://pypi.org/project/UpSetPlot/) | UpSet plots of set intersections. | 集合交集的 UpSet 图。 | E |
| [igv-notebook](https://pypi.org/project/igv-notebook/) | igv.js genome browser in Jupyter. | 在 Jupyter 中使用 igv.js 基因组浏览器。 | E |
| [HiGlass](https://pypi.org/project/higlass-python/) | HiGlass multiscale genomic viewer. | HiGlass 多尺度基因组查看器。 | E |
| [Marsilea](https://pypi.org/project/marsilea/) | Composable visualizations (heatmaps, oncoprints). | 可组合的可视化（热图、肿瘤突变图）。 | E |
| [PyComplexHeatmap](https://pypi.org/project/PyComplexHeatmap/) | Complex annotated heatmaps. | 复杂注释热图。 | E |
| [CoolBox](https://pypi.org/project/coolbox/) | Jupyter-based genomic data visualization. | 基于 Jupyter 的基因组数据可视化。 | E |
| [matplotlib-venn](https://pypi.org/project/matplotlib-venn/) | Area-weighted Venn diagrams. | 面积加权的韦恩图。 | E |
| [Gosling](https://pypi.org/project/gosling/) | Grammar-based interactive genomics visualization. | 基于语法的交互式基因组可视化。 | E |

## Workflows & pipelines · 工作流与流程（10）

| Library 库 | What it does | 它是做什么的 | 级别 |
|---|---|---|---|
| [Snakemake](https://pypi.org/project/snakemake/) | Workflow management system for reproducible analyses. | 可复现分析的工作流管理系统。 | E |
| [nf-core tools](https://pypi.org/project/nf-core/) | Tools for nf-core Nextflow pipelines. | nf-core Nextflow 流程工具。 | E |
| [Toil](https://pypi.org/project/toil/) | Scalable workflow engine (CWL/WDL). | 可扩展的工作流引擎（CWL/WDL）。 | E |
| [cwltool](https://pypi.org/project/cwltool/) | Reference runner for the Common Workflow Language. | 通用工作流语言（CWL）参考执行器。 | E |
| [miniwdl](https://pypi.org/project/miniwdl/) | WDL runner and developer toolkit. | WDL 执行器与开发工具。 | E |
| [BioBlend](https://pypi.org/project/bioblend/) | Client for Galaxy and CloudMan APIs. | Galaxy 与 CloudMan 接口客户端。 | E |
| [Planemo](https://pypi.org/project/planemo/) | Galaxy tool development toolkit. | Galaxy 工具开发套件。 | E |
| [redun](https://pypi.org/project/redun/) | Expressive, incremental workflow framework (Insitro). | 表达力强的增量式工作流框架（Insitro）。 | E |
| [pypiper](https://pypi.org/project/piper/) | Lightweight pipeline framework (PEP). | 轻量级流程框架（PEP）。 | E |
| [peppy](https://pypi.org/project/peppy/) | Portable Encapsulated Projects sample metadata. | PEP 样本元数据格式。 | E |
