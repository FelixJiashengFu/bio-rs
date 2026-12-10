# Benchmark results · 基准结果

## How to read the measurements · 如何解读结果

Speed-up is the minimum upstream elapsed time divided by the minimum bio-rs elapsed time for that specific workload. These are single-machine measurements on generated inputs. Input construction usually happens before timing. Where the row describes a different result representation, such as the DendroPy NumPy matrix, the ratio includes the change in representation. The benchmark runner measures elapsed time. Adapter parity is exercised separately in [`tests/`](../tests/).

加速倍数按同一工作负载的上游最短耗时除以 bio-rs 最短耗时计算。数据来自单台机器上的合成输入，输入构造通常发生在计时前。若一行写明输出表示不同，例如 DendroPy 的 NumPy 矩阵，时间比也包含表示方式的变化。适配器对拍由 [`tests/`](../tests/) 单独覆盖。

## Reproduce a selected run · 复现指定基准

From the repository root in an activated Python environment, build the extension for release and list the independently runnable suites. Use [`tests/requirements-parity.txt`](../tests/requirements-parity.txt) for the recorded versions of the suites' dependencies. `--list-suites` shows which packages each suite uses.

在仓库根目录激活 Python 环境，构建 release 扩展，再列出可单独运行的基准。相关依赖版本见 [`tests/requirements-parity.txt`](../tests/requirements-parity.txt)。用 `--list-suites` 查看各组所需的软件包。

```bash
python -m pip install 'maturin==1.16.0' -r tests/requirements-parity.txt
maturin develop --release --locked
python bench/run_benchmarks.py --list-suites

PYTHONHASHSEED=0 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=4 \
  python bench/run_benchmarks.py --quick --rounds 3 --warmups 1 \
  --suite newick --suite dendropy --suite obonet --suite pyliftover \
  --suite vcfpy --suite pyvcf --suite laptrack --suite atomium --suite ihm
```

`--quick` uses smaller synthetic inputs. `--warmups 1` exercises each path once before timed rounds. The runner alternates which implementation goes first, runs garbage collection before the timer, and prints the installed upstream versions. Where adapters expose a fast-path compatibility check, the runner also reports whether it passed. A disabled path measures the adapter with its fallback behavior.

`--quick` 使用较小的合成样本，`--warmups 1` 在计时前各运行一次。脚本交替安排两个实现的运行顺序，在开始计时前执行垃圾回收，并输出已安装的上游版本。提供快速路径兼容性检查的适配器也会输出检查状态。快速路径禁用时，记录的是适配器使用回退逻辑的耗时。

## December 2026 selected run · 2026 年 12 月抽测

Measured on 2026-12-10 UTC against this checkout after a release rebuild of bio-rs 0.1.0. Linux x86-64 Cloud VM, AMD EPYC 9V74, cgroup CPU quota equivalent to 4 logical CPUs, CPython 3.12.14, Rust 1.100.1, maturin 1.16.0 and NumPy 2.5.5. The command above used an untimed warm-up and three timed rounds per implementation. LapTrack tracking and conversion, atomium, and python-ihm each reported their fast paths enabled.

2026-12-10 UTC 在当前源码重新编译 release 版 bio-rs 0.1.0 后实测。运行平台为 Linux x86-64 云虚拟机，AMD EPYC 9V74，CPU 配额相当于 4 个逻辑 CPU。每个实现预热一次后计时三轮。LapTrack 的轨迹计算和表格转换、atomium 与 python-ihm 都报告快速路径已启用。

| Upstream packages | Versions in this run |
|---|---|
| newick, DendroPy, obonet | 1.11.0, 5.1.3, 1.4.0 |
| pyliftover, vcfpy, PyVCF3 | 0.4.1, 0.14.2, 1.0.4 |
| LapTrack, atomium, ihm | 0.17.1, 1.0.11, 2.13 |
| NetworkX, pandas, SciPy, pytest | 3.7, 3.1.2, 1.18.1, 9.2.0 |

| Benchmark | upstream | bio-rs | speed-up |
|---|---|---|---|
| newick.loads, 2000 leaves | 0.03507 s | 0.003382 s | 10.4× |
| DendroPy phylogenetic_distance_matrix, 400 taxa (exact dicts) | 0.3158 s | 0.1685 s | 1.9× |
| DendroPy patristic_matrix (new), 400 taxa | 0.339 s | 0.0009194 s | 368.7× |
| DendroPy SES-MPD, 200 taxa, 3 communities, 100 replicates | 1.518 s | 0.02307 s | 65.8× |
| obonet get_sections, 45073 lines | 0.138 s | 0.06084 s | 2.3× |
| pyliftover convert_coordinate ×20000 | 0.07058 s | 0.0166 s | 4.3× |
| pyliftover convert_coordinates (batch) ×20000 | 0.07424 s | 0.01235 s | 6.0× |
| pyliftover lift_array ×20000 | 0.0569 s | 0.005542 s | 10.3× |
| vcfpy Reader, 500 records x 100 samples | 0.2235 s | 0.05956 s | 3.8× |
| PyVCF3 Reader, 500 records x 100 samples | 0.1784 s | 0.09302 s | 1.9× |
| LapTrack predict_dataframe, 80 frames x 60 cells (4,573 detections) | 1.166 s | 0.1197 s | 9.7× |
| LapTrack predict (coordinates), 80 frames x 60 cells (4,573 detections) | 0.3603 s | 0.05137 s | 7.0× |
| LapTrack tree_to_dataframe, 80 frames x 60 cells (4,573 detections) | 0.8757 s | 0.04909 s | 17.8× |
| atomium Atom.nearby_atoms(8), 1,000 atoms (5 calls; upstream builds an N x N matrix per call) | 0.0236 s | 0.006623 s | 3.6× |
| atomium Atom.nearby_atoms(8), 2,000 atoms (5 calls; upstream builds an N x N matrix per call) | 0.08227 s | 0.01626 s | 5.1× |
| python-ihm dumper.write to mmCIF, 4,000 atoms (the model's own atom generator is in the time) | 0.06112 s | 0.04008 s | 1.5× |

## November 2026 archive · 2026 年 11 月归档

These 42 rows were recorded on 2026-11-27 and preserved from commit `f486e57`. The original log reports CPython 3.13.18, NumPy 2.5.5, a Linux x86-64 cloud VM with 4 vCPUs, a release build and the minimum of three interleaved rounds. The rows came from several runs on the same machine, using different environments where indicated below.

- The PhenoGraph, GOATOOLS and SigProfilerMatrixGenerator batch recorded scikit-learn 1.9, igraph 1.0, leidenalg 0.12, GOATOOLS 1.6.9, SciPy 1.18.1, SigProfilerMatrixGenerator 1.6.0 and pandas 3.1.1. GOATOOLS used a generated ontology-like DAG and SigProfilerMatrixGenerator used a generated reference fixture.
- The LapTrack 0.17.1 batch used pandas 3 and NetworkX. The atomium 1.0.11 and ihm 2.13 batch used NumPy 1.26.4 and SciPy 1.17.1. Atomium timed five queries on random coordinates. The ihm measurement includes atom generation inside the timed writer call.
- The recorded DNA Chisel version was 3.2.16. The modlAMP worker pool was started outside the measured correlation and arc calls. The GPL rows were measured with the respective separate adapter distributions installed.

```
pyliftover convert_coordinate ×200000: upstream 1.1708 s, bio-rs 0.5413 s, 2.2x
pyliftover convert_coordinates (batch) ×200000: upstream 1.3290 s, bio-rs 0.1657 s, 8.0x
pyliftover lift_array ×200000: upstream 1.0929 s, bio-rs 0.0577 s, 18.9x
DendroPy phylogenetic_distance_matrix, 1500 taxa (exact dicts): upstream 8.2793 s, bio-rs 6.2808 s, 1.3x
DendroPy patristic_matrix (new), 1500 taxa: upstream 8.7280 s, bio-rs 0.0139 s, 629.0x
DendroPy SES-MPD, 200 taxa, 3 communities, 1000 replicates: upstream 17.0074 s, bio-rs 0.0785 s, 216.7x
obonet get_sections, 360126 lines: upstream 1.2693 s, bio-rs 0.2337 s, 5.4x
newick.loads, 20000 leaves: upstream 0.6215 s, bio-rs 0.0758 s, 8.2x
vcfpy Reader, 5000 records x 100 samples: upstream 2.7219 s, bio-rs 0.7959 s, 3.4x
PyVCF3 Reader, 5000 records x 100 samples: upstream 2.1100 s, bio-rs 1.0105 s, 2.1x
Pyvolve Evolver, 50 taxa, 2000 sites, nucleotide: upstream 2.1055 s, bio-rs 0.1483 s, 14.2x
Pyvolve Evolver, 50 taxa, 300 sites, codon (GY, omega=0.5): upstream 0.5049 s, bio-rs 0.0604 s, 8.4x
modlAMP calculate_crosscorr(7), pepcats, 3000 peptides of 10-50 aa: upstream 0.4505 s, bio-rs 0.0111 s, 40.7x
modlAMP calculate_crosscorr(7), z5 (mixed int/float), 3000 peptides of 10-50 aa: upstream 0.4215 s, bio-rs 0.0097 s, 43.3x
modlAMP calculate_autocorr(7), z5, 3000 peptides of 10-50 aa: upstream 0.1495 s, bio-rs 0.0069 s, 21.6x
modlAMP calculate_arc(), peparc, 3000 peptides of 10-50 aa: upstream 0.7003 s, bio-rs 0.0143 s, 48.9x
modlAMP isoelectric_point(), 3000 peptides of 10-50 aa: upstream 0.3064 s, bio-rs 0.0027 s, 111.8x
PhenoGraph jaccard_kernel (n_jobs=1), 20000 cells, k=30: upstream 4.3300 s, bio-rs 0.1039 s, 41.7x
PhenoGraph parallel_jaccard_kernel (default n_jobs=-1, multiprocessing), 20000 cells, k=30: upstream 1.2824 s, bio-rs 0.1442 s, 8.9x
GOATOOLS run_study, 20000 genes, 44550 GO IDs, 400-gene study (two-sided): upstream 5.6778 s, bio-rs 1.8520 s, 3.1x
GOATOOLS run_study, 400-gene study, alternative='greater': upstream 1.7504 s, bio-rs 1.2039 s, 1.5x
GOATOOLS run_study, 20000 genes, 44550 GO IDs, 2000-gene study (two-sided): upstream 8.6236 s, bio-rs 2.0808 s, 4.1x
GOATOOLS get_terms (population), 20000 genes: upstream 1.6867 s, bio-rs 0.8615 s, 2.0x
SigProfilerMatrixGeneratorFunc, 10 samples, 200000 variants (SBS, DBS, ID matrices): upstream 10.6946 s, bio-rs 1.8816 s, 5.7x
DNA Chisel optimize, 3000 codons, CodonOptimize(match_codon_usage) + AvoidHairpins: upstream 19.3004 s, bio-rs 3.1322 s, 6.2x
DNA Chisel optimize, 3000 codons, AvoidHairpins constraint + objective: upstream 3.8725 s, bio-rs 1.6716 s, 2.3x
DNA Chisel optimize, 3000 codons, UniquifyAllKmers(10) constraint: upstream 22.8109 s, bio-rs 10.3195 s, 2.2x
LapTrack predict_dataframe, 200 frames x 150 cells (28,513 detections): upstream 14.2010 s, bio-rs 1.2690 s, 11.2x
LapTrack predict (coordinates), 200 frames x 150 cells (28,513 detections): upstream 3.7366 s, bio-rs 0.5478 s, 6.8x
LapTrack tree_to_dataframe, 200 frames x 150 cells (28,513 detections): upstream 11.2939 s, bio-rs 0.5675 s, 19.9x
atomium Atom.nearby_atoms(8), 4,152 atoms (5 calls; upstream builds an N x N matrix per call): upstream 0.3604 s, bio-rs 0.0360 s, 10.0x
atomium Atom.nearby_atoms(8), 8,303 atoms (5 calls; upstream builds an N x N matrix per call): upstream 1.4581 s, bio-rs 0.0780 s, 18.7x
python-ihm dumper.write to mmCIF, 40,000 atoms (the model's own atom generator is in the time): upstream 0.7773 s, bio-rs 0.3441 s, 2.3x
propy3 GetALL, 500 residues (bio-rs-gpl): upstream 3.0162 s, bio-rs 0.0598 s, 50.4x
TreeSwift distance_matrix (dict), 2000 leaves (bio-rs-gpl3): upstream 1.1217 s, bio-rs 0.4913 s, 2.3x
TreeSwift distance_matrix_array (new), 2000 leaves (bio-rs-gpl3): upstream 1.0520 s, bio-rs 0.0245 s, 42.9x
toytree.tree (parse), 20000 tips (bio-rs-gpl3): upstream 63.2173 s, bio-rs 0.4928 s, 128.3x
baltic make_tree, 20000 tips (bio-rs-gpl3): upstream 1.0193 s, bio-rs 0.1685 s, 6.1x
baltic sort_branches (layout), 20000 tips (bio-rs-gpl3): upstream 1.8226 s, bio-rs 0.2012 s, 9.1x
peptides descriptors(), 300 peptides x 300 aa (bio-rs-gpl3): upstream 0.9522 s, bio-rs 0.0235 s, 40.5x
EoN Gillespie_SIR, 10000 nodes: upstream 12.4549 s, bio-rs 0.0266 s, 468.7x
EoN Gillespie_SIS, 2000 nodes, tmax=5: upstream 1.8544 s, bio-rs 0.0039 s, 470.4x
```

| Benchmark | upstream | bio-rs | speed-up |
|---|---|---|---|
| pyliftover convert_coordinate ×200000 | 1.17 s | 0.541 s | 2.2× |
| pyliftover convert_coordinates (batch) ×200000 | 1.33 s | 0.166 s | 8.0× |
| pyliftover lift_array ×200000 | 1.09 s | 0.0577 s | 18.9× |
| DendroPy phylogenetic_distance_matrix, 1500 taxa (exact dicts) | 8.28 s | 6.28 s | 1.3× |
| DendroPy patristic_matrix (new), 1500 taxa | 8.73 s | 0.0139 s | 629.0× |
| DendroPy SES-MPD, 200 taxa, 3 communities, 1000 replicates | 17 s | 0.0785 s | 216.7× |
| obonet get_sections, 360126 lines | 1.27 s | 0.234 s | 5.4× |
| newick.loads, 20000 leaves | 0.622 s | 0.0758 s | 8.2× |
| vcfpy Reader, 5000 records x 100 samples | 2.72 s | 0.796 s | 3.4× |
| PyVCF3 Reader, 5000 records x 100 samples | 2.11 s | 1.01 s | 2.1× |
| Pyvolve Evolver, 50 taxa, 2000 sites, nucleotide | 2.11 s | 0.148 s | 14.2× |
| Pyvolve Evolver, 50 taxa, 300 sites, codon (GY, omega=0.5) | 0.505 s | 0.0604 s | 8.4× |
| modlAMP calculate_crosscorr(7), pepcats, 3000 peptides of 10-50 aa | 0.451 s | 0.0111 s | 40.7× |
| modlAMP calculate_crosscorr(7), z5 (mixed int/float), 3000 peptides of 10-50 aa | 0.422 s | 0.0097 s | 43.3× |
| modlAMP calculate_autocorr(7), z5, 3000 peptides of 10-50 aa | 0.15 s | 0.0069 s | 21.6× |
| modlAMP calculate_arc(), peparc, 3000 peptides of 10-50 aa | 0.7 s | 0.0143 s | 48.9× |
| modlAMP isoelectric_point(), 3000 peptides of 10-50 aa | 0.306 s | 0.0027 s | 111.8× |
| PhenoGraph jaccard_kernel (n_jobs=1), 20000 cells, k=30 | 4.33 s | 0.104 s | 41.7× |
| PhenoGraph parallel_jaccard_kernel (default n_jobs=-1, multiprocessing), 20000 cells, k=30 | 1.28 s | 0.144 s | 8.9× |
| GOATOOLS run_study, 20000 genes, 44550 GO IDs, 400-gene study (two-sided) | 5.68 s | 1.85 s | 3.1× |
| GOATOOLS run_study, 400-gene study, alternative='greater' | 1.75 s | 1.2 s | 1.5× |
| GOATOOLS run_study, 20000 genes, 44550 GO IDs, 2000-gene study (two-sided) | 8.62 s | 2.08 s | 4.1× |
| GOATOOLS get_terms (population), 20000 genes | 1.69 s | 0.862 s | 2.0× |
| SigProfilerMatrixGeneratorFunc, 10 samples, 200000 variants (SBS, DBS, ID matrices) | 10.7 s | 1.88 s | 5.7× |
| DNA Chisel optimize, 3000 codons, CodonOptimize(match_codon_usage) + AvoidHairpins | 19.3 s | 3.13 s | 6.2× |
| DNA Chisel optimize, 3000 codons, AvoidHairpins constraint + objective | 3.87 s | 1.67 s | 2.3× |
| DNA Chisel optimize, 3000 codons, UniquifyAllKmers(10) constraint | 22.8 s | 10.3 s | 2.2× |
| LapTrack predict_dataframe, 200 frames x 150 cells (28,513 detections) | 14.2 s | 1.27 s | 11.2× |
| LapTrack predict (coordinates), 200 frames x 150 cells (28,513 detections) | 3.74 s | 0.548 s | 6.8× |
| LapTrack tree_to_dataframe, 200 frames x 150 cells (28,513 detections) | 11.3 s | 0.568 s | 19.9× |
| atomium Atom.nearby_atoms(8), 4,152 atoms (5 calls; upstream builds an N x N matrix per call) | 0.36 s | 0.036 s | 10.0× |
| atomium Atom.nearby_atoms(8), 8,303 atoms (5 calls; upstream builds an N x N matrix per call) | 1.46 s | 0.078 s | 18.7× |
| python-ihm dumper.write to mmCIF, 40,000 atoms (the model's own atom generator is in the time) | 0.777 s | 0.344 s | 2.3× |
| propy3 GetALL, 500 residues (bio-rs-gpl) | 3.02 s | 0.0598 s | 50.4× |
| TreeSwift distance_matrix (dict), 2000 leaves (bio-rs-gpl3) | 1.12 s | 0.491 s | 2.3× |
| TreeSwift distance_matrix_array (new), 2000 leaves (bio-rs-gpl3) | 1.05 s | 0.0245 s | 42.9× |
| toytree.tree (parse), 20000 tips (bio-rs-gpl3) | 63.2 s | 0.493 s | 128.3× |
| baltic make_tree, 20000 tips (bio-rs-gpl3) | 1.02 s | 0.169 s | 6.1× |
| baltic sort_branches (layout), 20000 tips (bio-rs-gpl3) | 1.82 s | 0.201 s | 9.1× |
| peptides descriptors(), 300 peptides x 300 aa (bio-rs-gpl3) | 0.952 s | 0.0235 s | 40.5× |
| EoN Gillespie_SIR, 10000 nodes | 12.5 s | 0.0266 s | 468.7× |
| EoN Gillespie_SIS, 2000 nodes, tmax=5 | 1.85 s | 0.0039 s | 470.4× |
