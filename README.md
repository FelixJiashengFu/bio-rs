<div align="center">

<img src="docs/assets/logo.svg" width="96" alt="bio-rs logo">

<h1>bio-rs</h1>

<p><b>Rust (PyO3) and linear-time Python acceleration for the biology stack</b><br>
Bit-exact numerical parity · 334 libraries triaged · 21 accelerated up to 629× · First-principles mathematical &amp; physical derivations</p>

<p>
  <a href="docs/LIBRARIES.md"><img alt="catalog 334 libraries" src="https://img.shields.io/badge/catalog-334%20libraries-0f766e?style=flat-square"></a>
  <a href="#libraries-at-a-glance"><img alt="accelerated 21 packages" src="https://img.shields.io/badge/accelerated-21%20packages-ea580c?style=flat-square"></a>
  <a href="#architecture--safety"><img alt="rust crates 15" src="https://img.shields.io/badge/rust%20crates-15-c2410c?style=flat-square"></a>
  <a href="docs/MATH_AND_PHYSICS.md"><img alt="parity bit-exact IEEE-754" src="https://img.shields.io/badge/parity-bit--exact%20IEEE--754-15803d?style=flat-square"></a>
  <img alt="python 3.10 plus" src="https://img.shields.io/badge/python-3.10%2B-2563eb?style=flat-square">
  <a href=".github/workflows/ci.yml"><img alt="CI rust math lint" src="https://img.shields.io/badge/CI-rust%20%2B%20math%20%2B%20lint-0d9488?style=flat-square"></a>
</p>

<p><b>English</b> · <a href="README.zh-CN.md">简体中文</a></p>

<p>
  <a href="#what-this-is">What This Is</a> ·
  <a href="#quick-start">Quick Start</a> ·
  <a href="#benchmarks-at-a-glance">Benchmarks</a> ·
  <a href="#mathematical--physical-foundations">Math &amp; Physics</a> ·
  <a href="#architecture--safety">Architecture</a> ·
  <a href="#libraries-at-a-glance">Libraries (21 + 28)</a> ·
  <a href="#catalog-triage-334-libraries">Triage (334)</a> ·
  <a href="#per-library-engineering-notes">Notes</a> ·
  <a href="#testing-verification--license">Testing &amp; License</a>
</p>

<img src="docs/assets/hero-preview.svg" width="880" alt="bio-rs overview: top 10 measured bit-exact speed-ups on log10 scale, drop-in install() API, and core mathematical and physical invariants">

<sub>Left: headline bit-exact speed-ups (log₁₀ scale) from <code>bench/RESULTS.md</code> across Rust/PyO3 kernels and <i>O</i>(<i>n</i>²) → <i>O</i>(<i>n</i>) algorithmic fixes. Right: zero-friction <code>install()</code> patching and first-principles invariants verified in <code>scripts/verify_math.py</code>.</sub>

</div>

---

## What This Is

**`bio-rs`** is the biology companion of [chem-rs](https://github.com/FelixJiashengFu/chem-rs), [thermokin-rs](https://github.com/FelixJiashengFu/thermokin-rs), and [sno-rs](https://github.com/FelixJiashengFu/sno-rs). Starting from a systematic catalog of **334 biology Python libraries** ([`docs/LIBRARIES.md`](docs/LIBRARIES.md), [`docs/ROADMAP.md`](docs/ROADMAP.md)), it profiles candidate bottlenecks, isolates the kernels genuinely bound by pure-Python loops or $`O(n^2)`$ pathologies, and accelerates them in Rust (`PyO3` + `rayon`) or linear-time Python.

| What you want to do | Entry point | What it gives you |
|---|---|---|
| **Speed up existing Python biology code in place** | `from bio_rs import <lib>; <lib>.install()` | Drop-in patches + faster array APIs across 16 permissive modules |
| **Accelerate GPL-2.0 / GPL-3.0 libraries cleanly** | [`bio-rs-gpl`](gpl/) (`propy`) · [`bio-rs-gpl3`](gpl3/) (`baltic`, `peptides`, `toytree`, `treeswift`) | Separate pure-Python adapter wheels calling generic permissive kernels |
| **Study the mathematical & physical derivations** | [`docs/MATH_AND_PHYSICS.md`](docs/MATH_AND_PHYSICS.md) · [`scripts/verify_math.py`](scripts/verify_math.py) | Step-by-step proofs for every kernel + 19 automated numerical checks |
| **Browse the full 334-library triage** | [`docs/LIBRARIES.md`](docs/LIBRARIES.md) · [`docs/ROADMAP.md`](docs/ROADMAP.md) | Tier assignments (`R`, `A`, `B`, `C`, `D`, `E`), 6 batches & verdicts |

Three non-negotiable engineering principles:

1. **Bit-exact parity**: Every port is checked against the unmodified upstream library on identical inputs and produces **identical** outputs — same IEEE-754 bits, ordering, exceptions, and PRNG state (`verify_math.py`, `tests/`). Any unsupported edge input falls back transparently to upstream.
2. **Evidence-based triage**: 49 Tier-A/candidate libraries were benchmarked and inspected: **21** were accelerated (up to **629×**), while **28** were intentionally left alone because runtime already sits inside C, C++, Cython, Numba, or SciPy/LAPACK.
3. **Strict license & runtime hygiene**: The main wheel is permissively licensed; copyleft adapters stay isolated in `gpl/` and `gpl3/`; hybrid wrappers guard activation with SHA-256 AST source fingerprints, self-tests, and `fork()`-safe Rayon pool checks.

---

## Quick Start

```bash
pip install maturin
maturin develop --release        # build bio_rs._core from the repository root
pip install -e gpl               # optional GPL-2.0 adapter (propy3)
pip install -e gpl3              # optional GPL-3.0 adapters (baltic, peptides, TreeSwift, toytree)
```

Each module exposes `install()` / `uninstall()` to patch upstream in place, alongside new zero-overhead array entry points (`dendropy.patristic_matrix`, `pyliftover.LiftOver.lift_array`, `treeswift.distance_matrix_array`):

```python
from bio_rs import (
    atomium, dendropy, dnachisel, eon, goatools, ihm, laptrack,
    modlamp, newick, obonet, phenograph, pyliftover, pyvcf, pyvolve, sigprofiler, vcfpy,
)

# Phylogenetics, ontologies & trees
dendropy.install()                          # SES-MPD/MNTD null models in Rust (217x)
taxa, D = dendropy.patristic_matrix(tree)   # dense patristic distance matrix (629x)
newick.install()                            # Rust tokenizer & subtree splitter (8.2x)
obonet.install()                            # exact Python-re OBO tag scanner (5.4x)

# Epidemics & molecular evolution
eon.install()                               # Gillespie_SIR / Gillespie_SIS in Rust (469x-470x)
pyvolve.install()                           # CTMC site-evolution loop + NumPy RNG (8.4x-14x)

# Peptides, genomics, single-cell, variants & structure
modlamp.install()                           # autocorr/crosscorr, arc, isoelectric_point (22x-112x)
goatools.install()                          # certified Fisher plans + Rust get_terms (1.5x-4.1x)
phenograph.install()                        # parallel Jaccard kNN graph in Rust (8.9x-42x)
dnachisel.install()                         # codon usage, hairpins & canonical k-mers (2.2x-6.2x)
laptrack.install()                          # pandas-free tracking & lineage tables (6.8x-20x)
atomium.install()                           # linear-time ball query without N x N matrix (10x-19x)
pyliftover.install()                        # centered interval tree + batch/array lift (2.2x-19x)
sigprofiler.install()                       # dict-backed SBS/DBS/ID count matrices (5.7x)
ihm.install()                               # Rust mmCIF loop row formatter (2.3x)
pyvcf.install(); vcfpy.install()            # Rust FORMAT/genotype sample columns (2.1x-3.4x)

# Isolated copyleft packages
from bio_rs_gpl import propy                # GPL-2.0: 20x20 pair-table PseAAC (50x)
from bio_rs_gpl3 import baltic, peptides, toytree, treeswift  # GPL-3.0
propy.install(); baltic.install(); peptides.install(); toytree.install()
leaves, D = treeswift.distance_matrix_array(tree)
```

---

## Benchmarks at a Glance

<div align="center">
<img src="docs/assets/benchmarks-speedup.svg" width="900" alt="Benchmark speed-up across all 21 accelerated libraries in bio-rs">
</div>

Measured with `python bench/run_benchmarks.py` (best of 3 interleaved rounds, Python 3.13.18, NumPy 2.5.5, 4-vCPU Linux x86-64 VM, `--release` build, 2026-11-27). Raw logs: [`bench/RESULTS.md`](bench/RESULTS.md).

| Library | Benchmark | Upstream | `bio-rs` | Speed-up |
|---|---|---|---|---|
| **pyliftover 0.4.1** | `convert_coordinate` × 200,000 queries | 1.17 s | 0.541 s | **2.2×** |
| | `convert_coordinates` batch × 200,000 *(new)* | 1.33 s | 0.166 s | **8.0×** |
| | `lift_array` NumPy best-hit lift × 200,000 *(new)* | 1.09 s | 0.0577 s | **18.9×** |
| **DendroPy 5.1.3** | `phylogenetic_distance_matrix`, 1,500 taxa (exact dicts) | 8.28 s | 6.28 s | **1.3×** |
| | `patristic_matrix`, 1,500 taxa *(new)* | 8.73 s | 0.0139 s | **629.0×** |
| | SES-MPD null model, 200 taxa × 3 communities × 1,000 reps | 17.0 s | 0.0785 s | **216.7×** |
| **obonet 1.3** | `get_sections` (`read_obo`), 360,126 lines | 1.27 s | 0.234 s | **5.4×** |
| **newick 1.11** | `loads`, 20,000 leaves | 0.622 s | 0.0758 s | **8.2×** |
| **vcfpy 0.14** | `Reader`, 5,000 records × 100 samples | 2.72 s | 0.796 s | **3.4×** |
| **PyVCF3 1.0.4** | `vcf.Reader`, 5,000 records × 100 samples | 2.11 s | 1.01 s | **2.1×** |
| **Pyvolve 1.1** | `Evolver`, 50 taxa × 2,000 nucleotide sites | 2.11 s | 0.148 s | **14.2×** |
| | `Evolver`, 50 taxa × 300 codons (`GY`, $`\omega=0.5`$) | 0.505 s | 0.0604 s | **8.4×** |
| **modlAMP 4.3.3** | `calculate_crosscorr(7)`, `pepcats`, 3,000 peptides | 0.451 s | 0.0111 s | **40.7×** |
| | `calculate_crosscorr(7)`, `z5` (4-core joblib upstream) | 0.422 s | 0.0097 s | **43.3×** |
| | `calculate_autocorr(7)`, `z5`, 3,000 peptides | 0.150 s | 0.0069 s | **21.6×** |
| | `calculate_arc()`, `peparc`, 3,000 peptides | 0.700 s | 0.0143 s | **48.9×** |
| | `GlobalDescriptor.isoelectric_point()`, 3,000 peptides | 0.306 s | 0.0027 s | **111.8×** |
| **PhenoGraph 1.5.7** | `jaccard_kernel` (`n_jobs=1`), 20,000 cells, $`k=30`$ | 4.33 s | 0.104 s | **41.7×** |
| | `parallel_jaccard_kernel` (default multiprocessing) | 1.28 s | 0.144 s | **8.9×** |
| **GOATOOLS 1.6.9** | `run_study`, 20k genes, 44.55k GO IDs, 400-gene (two-sided) | 5.68 s | 1.85 s | **3.1×** |
| | `run_study`, 400-gene study, `alternative='greater'` | 1.75 s | 1.20 s | **1.5×** |
| | `run_study`, 2,000-gene study (two-sided) | 8.62 s | 2.08 s | **4.1×** |
| | `get_terms`, 20,000-gene population | 1.69 s | 0.862 s | **2.0×** |
| **SigProfilerMG 1.6** | `SigProfilerMatrixGeneratorFunc`, 10 samples × 200k variants | 10.7 s | 1.88 s | **5.7×** |
| **DNA Chisel 3.2.16** | `optimize()`, 3,000 codons, `CodonOptimize` + `AvoidHairpins` | 19.3 s | 3.13 s | **6.2×** |
| | `optimize()`, 3,000 codons, `AvoidHairpins` | 3.87 s | 1.67 s | **2.3×** |
| | `optimize()`, 3,000 codons, `UniquifyAllKmers(10)` | 22.8 s | 10.3 s | **2.2×** |
| **LapTrack 0.17.1** | `predict_dataframe`, 200 frames × 150 cells (28,513 detections) | 14.2 s | 1.27 s | **11.2×** |
| | `predict` (coordinates only), same data | 3.74 s | 0.548 s | **6.8×** |
| | `tree_to_dataframe`, same data | 11.3 s | 0.568 s | **19.9×** |
| **atomium 1.0.11** | `Atom.nearby_atoms(8)` × 5 calls, 4,152 atoms | 0.360 s | 0.036 s | **10.0×** |
| | `Atom.nearby_atoms(8)` × 5 calls, 8,303 atoms | 1.46 s | 0.078 s | **18.7×** |
| **python-ihm 2.13** | `dumper.write` to mmCIF, 40,000 atoms | 0.777 s | 0.344 s | **2.3×** |
| **EoN 2.0** | `Gillespie_SIR`, 10,000 nodes | 12.5 s | 0.0266 s | **468.7×** |
| | `Gillespie_SIS`, 2,000 nodes, `tmax=5` | 1.85 s | 0.0039 s | **470.4×** |
| **propy3 2.0.1** *(GPL-2)* | `GetALL`, 500-residue protein | 3.02 s | 0.0598 s | **50.4×** |
| **TreeSwift 1.1** *(GPL-3)* | `distance_matrix` (dict), 2,000 leaves | 1.12 s | 0.491 s | **2.3×** |
| | `distance_matrix_array` *(new)*, 2,000 leaves | 1.05 s | 0.0245 s | **42.9×** |
| **toytree 3.0** *(GPL-3)* | `toytree.tree(newick)`, 20,000 tips | 63.2 s | 0.493 s | **128.3×** |
| **baltic 1.0** *(GPL-3)* | `make_tree`, 20,000 tips | 1.02 s | 0.169 s | **6.1×** |
| | `sort_branches` (layout), 20,000 tips | 1.82 s | 0.201 s | **9.1×** |
| **peptides 0.5** *(GPL-3)* | `Peptide.descriptors()`, 300 peptides × 300 aa | 0.952 s | 0.0235 s | **40.5×** |

---

## Mathematical & Physical Foundations

> **Full Step-by-Step Treatise**: [**`docs/MATH_AND_PHYSICS.md`**](docs/MATH_AND_PHYSICS.md) derives every theorem, physical conservation law, and error bound across all 8 computational domains, backed by 19 automated numerical checks in [`scripts/verify_math.py`](scripts/verify_math.py).

<div align="center">
<img src="docs/assets/biophysics-derivation-plots.svg" width="920" alt="Three-panel computed validation plots: peptide electrostatics and fluctuation variance, alpha-helical wheel Z_18 projection, and hypergeometric log-concavity with certified guard band">
</div>

### 1. Epidemic Master Equation, Competing Risks & 256-Layer Ziggurat (`br-eon`, `br-nprandom`)

On a contact graph $`G=(V,E)`$ with infected set $`\mathcal{I}`$ and active transmission frontier $`\mathcal{E}_{SI} = \{(u,v)\in E : \sigma_u=I,\; \sigma_v=S\}`$, total propensity is $`\Lambda(\boldsymbol{\sigma}) = \gamma\lvert\mathcal{I}\rvert + \tau\lvert\mathcal{E}_{SI}\rvert`$. Solving the memoryless survival ODE $`dS/d(\Delta t) = -\Lambda S`$ gives the exact waiting-time and competing-risks selection laws:

```math
\Delta t \sim \mathrm{Exp}\!\left(\frac{1}{\Lambda}\right), \qquad
\Pr(\text{recovery}) = \frac{\gamma\lvert\mathcal{I}\rvert}{\Lambda}, \qquad
R_0^{\mathrm{SIR}} = \frac{\tau}{\tau + \gamma}\frac{\langle k^2\rangle - \langle k\rangle}{\langle k\rangle}.
```

`br-eon`'s `ListDict` executes $`O(1)`$ swap-with-last removals while `br-nprandom` drives NumPy's `bitgen_t` stream bit-identically via **Marsaglia–Tsang's 256-layer Ziggurat** ($`v = (r+1)e^{-r}`$ at `ZIGGURAT_EXP_R = 7.69711747013105`) and **Lemire's division-free bounded integers**, cutting complexity from $`O(N^2\langle k\rangle)`$ to $`O(N\langle k\rangle)`$ (**469×–470×**).

### 2. CTMC Molecular Evolution & Detailed Balance (`br-pyvolve`)

Along each branch of length $`t`$, nucleotide/codon states evolve under the Kolmogorov forward equation $`\mathbf{P}(t) = \exp(\mathbf{Q}t)`$ normalized to one expected substitution per unit length ($`-\sum_i \pi_i Q_{ii} = 1`$), with time-reversible detailed balance $`\pi_i Q_{ij} = \pi_j Q_{ji}`$ ensuring spectral symmetry $`\mathbf{S} = \boldsymbol{\Pi}^{1/2}\mathbf{Q}\boldsymbol{\Pi}^{-1/2} = \mathbf{S}^\top`$. `br-pyvolve` runs the exact left-to-right cumulative-sum draw $`\min\{i : \sum_{j=0}^i P_{x_s,j}(t) \ge u\}`$ directly on the branch matrix (**8.4×–14.2×**).

### 3. Peptide Electrostatics, Fluctuation–Dissipation & Helical Group $`\mathbb{Z}_{18}`$ (`br-modlamp`, `propy3`)

Treating each ionizable residue as a grand-canonical Fermi–Dirac proton site with `br-modlamp`'s exact CRC $`\mathrm{p}K_a`$ constants, differentiating net charge $`Q(\mathrm{pH})`$ yields the exact statistical-mechanical **fluctuation–dissipation identity**:

```math
-\frac{dQ}{d\,\mathrm{pH}} \;=\; (\ln 10)\sum_g n_g\,p_g(\mathrm{pH})\bigl(1 - p_g(\mathrm{pH})\bigr) \;=\; (\ln 10)\,\mathrm{Var}(Q) \;>\; 0,
```

proving strict monotonicity and uniqueness of the isoelectric point $`Q(\mathrm{pI}) = 0`$ (e.g., Magainin-2 free $`\mathrm{pI}=10.69`$, amidated $`\mathrm{pI}^*=11.16`$, **111.8×**). On an $`\alpha`$-helix with $`\Delta\theta = 360^\circ/3.6 = 100^\circ`$ pitch ($`\gcd(100,360)=20^\circ`$), inverting $`5r \equiv m \pmod{18}`$ via $`5 \cdot 11 \equiv 1 \pmod{18}`$ algebraically derives `br-modlamp::ORDER` ($`r \equiv 11m \pmod{18}`$, **48.9×**). Meanwhile `bio-rs-gpl` factors `propy3` PseAAC sums through a $`20\times 20`$ lookup table (**50.4×**).

### 4. Tree Metric Geometry & Community Null Models (`br-dendropy`, `br-trees`, `toytree`, `baltic`)

On any additive tree metric obeying Buneman's four-point condition, a bottom-up post-order traversal partitions unordered leaf pairs uniquely by their lowest common ancestor $`\sum_{k}\sum_{a<b}\lvert L(c_a)\rvert\lvert L(c_b)\rvert = \binom{\lvert L\rvert}{2}`$ (**629.0×** for `patristic_matrix`), while `br-dendropy::null_model` composes $`S_n`$ taxon permutations in $`O(n)`$ per replicate via `next[p[i]] = s[i]` (**216.7×**). Pure-Python $`O(n^2)\to O(n)`$ fixes eliminate hash collisions on `repr(node)` in `toytree` (**128.3×**) and suffix string copies in `baltic` (**6.1×–9.1×**).

### 5. Hypergeometric Log-Concavity & Certified Error Bounds (`br-fisher`, `GOATOOLS`)

The exact adjacent ratio $`R(k) = \frac{(n_1-k)(n-k)}{(k+1)(n_2-n+k+1)}`$ is strictly decreasing in $`k`$, proving strict log-concavity and exact mode $`k^* = \lfloor \frac{(n+1)(n_1+1)}{N+2}\rfloor`$. `br-fisher::Ladder` accumulates log-ratios with Higham-style running rounding error bound ($`u = 2^{-52}`$):

```math
e_j = e_{j-1} + u\bigl(1 + \lvert t_j\rvert\bigr) + u\,\lvert\hat{s}_j\rvert, \qquad
\lvert\hat{s}_j\rvert > 10^{-7} + 2\,e_j \;\implies\; \text{zero branch flip}.
```

Across 40,166 random comparisons in `verify_math.py`, actual error never exceeded $`0.3215\,e_j`$, avoiding Boost PMF binary-search probes (**4.1×** `run_study`).

### 6. Spatial Queries, Brownian LAP & Bit-Exact Summation (`atomium`, `LapTrack`, `PhenoGraph`, `br-core`)

- **Euclidean ball $`B_r(\mathbf{x}_0)`$ (`atomium`, 18.7×)**: Replacing `cdist(tile(x0, [N,1]), X)` with `cdist(x0[None,:], X)[0]` collapses memory $`8N^2 \to 8N`$ ($`12.84\text{ GiB} \to 324.4\text{ KiB}`$ at $`N=41{,}520`$).
- **Brownian LAP (`LapTrack`, 19.9×)** & **Steinhaus Jaccard (`PhenoGraph`, 41.7×)**: Maximizing isotropic Gaussian propagator likelihood reduces exactly to squared-displacement Linear Assignment; sorted two-pointer merge counts shared $`k`$-NNs for the Steinhaus metric $`w_{ij} = s_{ij}/(2k - s_{ij})`$.
- **Bit-exact arithmetic (`br-core`)**: Branchless `PySum` reproduces CPython ≥ 3.12's Neumaier compensation and mixed `int`/`float` phase transition, while `numpy_sum` mirrors NumPy's 8-lane pairwise tree summation ($`O(u\log_2 n)`$ error).

---

## Architecture & Safety

```mermaid
flowchart LR
    U["User Code · Python Call<br/>bio_rs / bio_rs_gpl / bio_rs_gpl3"] --> G{"AST Fingerprint &amp;<br/>Self-Test Guard"}
    G -->|"Verified &amp; in fast-path domain"| R{"Dispatch Target"}
    G -->|"Edge input / modified upstream"| FB["Transparent Fallback<br/>Original Upstream Function"]
    R -->|"15 crates/br-* (MIT/Apache/BSD)"| RS["Rust PyO3 (_core)<br/>Fork-safe Rayon + br-core numerics"]
    R -->|"Algorithmic O(n²) → O(n)"| PY["Linear-Time Pure Python<br/>atomium · laptrack · sigprofiler"]
    R -->|"Isolated Copyleft Adapters"| GPL["bio-rs-gpl (GPL-2) &amp; bio-rs-gpl3 (GPL-3)<br/>Calls generic br-core / br-trees kernels"]
```

| Path | Role & Contents |
|---|---|
| [`crates/br-*`](crates/) | 15 self-contained Rust crates (`br-core` shared numerics + 14 library kernels), each retaining its upstream permissive licence |
| [`python/`](python/) | PyO3 cdylib `bio_rs._core` (`abi3-py310`), fork-safe Rayon guard (`par.rs`), and drop-in `bio_rs` Python modules |
| [`gpl/`](gpl/) · [`gpl3/`](gpl3/) | Isolated GPL-2.0 (`bio-rs-gpl`) and GPL-3.0 (`bio-rs-gpl3`) pure-Python adapters; never imported by the main wheel |
| [`scripts/`](scripts/) | [`gen_charts.py`](scripts/gen_charts.py) (SVG plots), [`verify_math.py`](scripts/verify_math.py) (19 numerical checks), [`check_math.mjs`](scripts/check_math.mjs) (MathJax linter) |
| [`tests/`](tests/) · [`bench/`](bench/) | Bit-exact parity test suites against all 21 upstreams + reproducible benchmark runner & [`RESULTS.md`](bench/RESULTS.md) |
| [`docs/`](docs/) · [`licenses/`](licenses/) | [`MATH_AND_PHYSICS.md`](docs/MATH_AND_PHYSICS.md) (+ `.zh-CN.md`), [`LIBRARIES.md`](docs/LIBRARIES.md), [`ROADMAP.md`](docs/ROADMAP.md), full upstream licences |

---

<!-- libraries:begin -->
## Libraries at a Glance

What each of the 49 profiled libraries in `bio-rs` does, and what `bio-rs` changed (or why it stayed untouched). The remaining 285 catalogued libraries are documented one line each in [`docs/LIBRARIES.md`](docs/LIBRARIES.md).

### Accelerated (21)

| Library | What it is for | What `bio-rs` does | Speed-up |
|---|---|---|---|
| [pyliftover](https://pypi.org/project/pyliftover/) | Converts genome coordinates between assemblies using UCSC liftOver chain files (single points only); pure Python. | Rust: the chain-file interval index and its lookups; adds batch and NumPy-array calls. | **2.2–19×** |
| [DendroPy](https://pypi.org/project/DendroPy/) | Reads, writes, simulates and analyses phylogenetic trees and character data, including community phylogenetics (SES-MPD/MNTD). | Rust: SES-MPD / SES-MNTD null models; adds dense `patristic_matrix`. | **1.3–629×** |
| [obonet](https://pypi.org/project/obonet/) | Loads OBO-format ontologies (such as the Gene Ontology) into a NetworkX graph. | Rust: tag-line parsing (graph building stays in NetworkX). | **5.4×** |
| [newick](https://pypi.org/project/newick/) | Reads and writes the Newick tree format (`python-newick`). | Rust: tokenising and subtree splitting in `loads` / `load` / `read`. | **8.2×** |
| [vcfpy](https://pypi.org/project/vcfpy/) | Reads and writes VCF files (including BGZF) in pure Python, with `INFO` and `FORMAT` fields as plain dicts. | Rust: sample-column parsing (`FORMAT` values and genotypes). | **3.4×** |
| [PyVCF3](https://pypi.org/project/PyVCF3/) | VCF v4.0/4.1 parser for Python 3; maintained fork of PyVCF (`import vcf`). | Rust: sample-column parsing (`Reader._parse_samples`). | **2.1×** |
| [Pyvolve](https://pypi.org/project/Pyvolve/) | Simulates nucleotide, amino-acid and codon sequence evolution along a phylogeny under continuous-time Markov models. | Rust: the per-site evolution loop along each branch with NumPy-exact RNG. | **8.4–14×** |
| [modlAMP](https://pypi.org/project/modlamp/) | Peptide and protein descriptors, sequence generation and in silico peptide design/QSAR. | Rust: auto/cross-correlation, helical-wheel arc and isoelectric-point descriptors. | **22–112×** |
| [PhenoGraph](https://pypi.org/project/PhenoGraph/) | Graph-based clustering of high-dimensional single-cell data: k-NN graph, Jaccard weights, Louvain/Leiden communities. | Rust: counting shared neighbours for the Jaccard-weighted graph. | **8.9–42×** |
| [GOATOOLS](https://pypi.org/project/goatools/) | Gene Ontology enrichment (Fisher tests with multiple-testing correction) and GO DAG utilities. | Rust: certified Fisher comparison plans (SciPy computes the tail p-values) and `get_terms`. | **1.5–4.1×** |
| [SigProfilerMatrixGenerator](https://pypi.org/project/SigProfilerMatrixGenerator/) | Builds SBS, DBS and ID mutation-count matrices for mutational-signature analysis. | Pure Python: dict-backed count tables instead of pandas `.at` scalar reads and writes. | **5.7×** |
| [DNA Chisel](https://pypi.org/project/dnachisel/) | Optimises DNA sequences under constraints and objectives (codon optimisation, sites, hairpins, GC content). | Rust: codon-usage matching, hairpin scan and canonical k-mer extraction. | **2.2–6.2×** |
| [LapTrack](https://pypi.org/project/laptrack/) | Tracks cells or particles across frames with the LAP framework, including gap closing and split/merge. | Pure Python: array/list code replacing per-row pandas loops in tracking & `tree_to_dataframe`. | **6.8–20×** |
| [atomium](https://pypi.org/project/atomium/) | Reads, edits and writes `.pdb`/`.cif`/`.mmtf` macromolecular structures with spatial queries. | Pure Python: `atoms_in_sphere` (`nearby_atoms`) without constructing an $`N\times N`$ distance matrix. | **10–19×** |
| [python-ihm](https://pypi.org/project/ihm/) | Reads and writes mmCIF and BinaryCIF files for integrative/hybrid modelling (IHM). | Rust: formatting mmCIF loop rows in `ihm.dumper.write`. | **2.3×** |
| [EoN](https://pypi.org/project/EoN/) | Simulates SIR/SIS epidemics on networks and solves ODE approximations on top of NetworkX. | Rust: exact event loops of `Gillespie_SIR` and `Gillespie_SIS`. | **469–470×** |
| [propy3](https://pypi.org/project/propy3/) | Computes protein sequence descriptors: composition, autocorrelation, CTD, QSO and PseAAC (`bio-rs-gpl`, GPL-2.0). | Rust: summing $`20\times 20`$ residue-pair lookups along the sequence via `br-core`. | **50×** |
| [baltic](https://pypi.org/project/baltic/) | Parses, manipulates and plots annotated BEAST MCC phylogenetic trees (`bio-rs-gpl3`, GPL-3.0). | Pure Python: linear-time `make_tree` and branch-sorting layout (both were quadratic). | **6.1–9.1×** |
| [peptides.py](https://pypi.org/project/peptides/) | Physicochemical properties and descriptors for amino-acid sequences (`bio-rs-gpl3`, GPL-3.0). | Rust: all 102 scales of `Peptide.descriptors()` averaged in one NumPy-exact call. | **40×** |
| [toytree](https://pypi.org/project/toytree/) | Parses, plots and manipulates phylogenetic trees (`bio-rs-gpl3`, GPL-3.0). | Pure Python: keys a dict by `id(node)` instead of `hash(repr(node))`. | **128×** |
| [TreeSwift](https://pypi.org/project/treeswift/) | Parses, traverses and manipulates large rooted trees quickly (`bio-rs-gpl3`, GPL-3.0). | Rust: pairwise distance computation + dense NumPy `distance_matrix_array`. | **2.3–43×** |

### Measured and Left Alone (28)

<details>
<summary>Expand all 28 profiled libraries intentionally kept on upstream code (already fast or C/C++/Cython/Numba/SciPy-bound)</summary>

| Library | What it is for | Why it was left alone |
|---|---|---|
| [gfapy](https://pypi.org/project/gfapy/) | Parses, edits and writes GFA1/GFA2 sequence graphs. | Time goes to dynamic `__getattribute__` line objects; a Rust parser would still allocate the same Python objects. |
| [PhyKIT](https://pypi.org/project/phykit/) | UNIX shell toolkit for phylogenomic alignments and trees. | Already uses NumPy: every command takes under 0.3 s. |
| [ETE Toolkit](https://pypi.org/project/ete3/) | Explores, annotates and visualises phylogenetic trees. | ETE 4 already runs its tree core in Cython; ETE 3 no longer imports on Python 3.13. |
| [pyfaidx](https://pypi.org/project/pyfaidx/) | Random access to FASTA subsequences via samtools index. | Already fast: index build ~180 MB/s, random fetches ~10 µs. |
| [screed](https://pypi.org/project/screed/) | Loads FASTA/FASTQ sequences (khmer project). | Already fast: ~2.5 µs per FASTQ read. |
| [CAI](https://pypi.org/project/CAI/) | Computes the Codon Adaptation Index (Sharp & Li, 1987). | ~0.3 ms/gene mostly in SciPy's `gmean` wrapper; bit-exactness requires reproducing NumPy SIMD `log`/`exp`; 1.0.3 fails on modern setuptools. |
| [Scrublet](https://pypi.org/project/scrublet/) | Detects doublets in single-cell RNA-seq data. | Runtime sits in `annoy`'s C++ neighbour search. |
| [Scanorama](https://pypi.org/project/scanorama/) | Integrates heterogeneous scRNA-seq datasets via panoramic stitching. | `annoy` (C++), scikit-learn and NumPy dominate; swapping `intervaltree` gave only 1.17× on `integrate`. |
| [BBKNN](https://pypi.org/project/bbknn/) | Batch-balanced k-NN graph for single-cell batch integration. | Runtime sits in `annoy`'s C++ neighbour search. |
| [Palantir](https://pypi.org/project/palantir/) | Infers pseudotime and cell-fate probabilities along differentiation trajectories. | Already vectorised: 5,000 cells finish in 1.2 s. |
| [CellTypist](https://pypi.org/project/celltypist/) | Annotates scRNA-seq cell types with logistic-regression models. | Runtime sits in scikit-learn, Numba and Scanpy. |
| [gffpandas](https://pypi.org/project/gffpandas/) | Reads GFF3 annotations into pandas DataFrames. | Runtime sits in pandas: 200,000 GFF lines take 0.2 s. |
| [PyDESeq2](https://pypi.org/project/pydeseq2/) | Differential expression analysis for RNA-seq counts (Python DESeq2). | ~6 ms/gene in SciPy L-BFGS-B, LAPACK & special functions; ships its own `n_cpus` parallelism. |
| [pydna](https://pypi.org/project/pydna/) | Simulates cloning, PCR, restriction digests and Gibson assembly. | Uses C extension `pydivsufsort` and Biopython regexes (5-fragment assembly in 0.06 s). |
| [DnaCauldron](https://pypi.org/project/dnacauldron/) | Simulates Golden Gate, Gibson and combinatorial DNA assemblies. | Simulates assemblies in 0.06 s on top of Biopython and NetworkX. |
| [GoldenHinges](https://pypi.org/project/goldenhinges/) | Finds compatible overhangs for multipart Golden Gate assembly. | Delegates solving to the Numberjack C++ solver. |
| [geneblocks](https://pypi.org/project/geneblocks/) | Finds common and differential blocks across DNA sequences. | `DiffBlocks` and `CommonBlocks` invoke the external NCBI BLAST binary. |
| [genedom](https://pypi.org/project/genedom/) | Domesticates genetic parts and generates PDF compliance reports. | Thin wrapper running DNA Chisel (inherits our speedup) plus weasyprint/fontTools PDF rendering. |
| [saboteurs](https://pypi.org/project/saboteurs/) | Detects failing "weakest link" DNA parts from combinatorial assays. | Bound by SciPy L-BFGS-B and scikit-learn; logical analysis takes 4 ms for 600 groups. |
| [trackpy](https://pypi.org/project/trackpy/) | Locates particles in images and links trajectories (Crocker–Grier). | Already Numba/SciPy: links 60,000 points in 0.27 s. |
| [Skan](https://pypi.org/project/skan/) | Analyses skeleton images: branches, junctions and lengths. | Already Numba: 38,000 skeleton pixels finish in 0.06 s. |
| [Elephant](https://pypi.org/project/elephant/) | Analyses neurophysiological spike trains, LFP and synchrony. | Correlations, cell assembly detection and Unitary Events run in milliseconds to sub-second. |
| [pingouin](https://pypi.org/project/pingouin/) | Pandas statistics: ANOVA, post-hoc tests, regressions, effect sizes. | 2–3 ms per call constructing pandas result tables around SciPy. |
| [MedPy](https://pypi.org/project/MedPy/) | High-dimensional medical image processing, metrics and graph cuts. | Distance transforms run in SciPy (0.46 s on 860k voxels); graph cut is compiled C++. |
| [PeptideBuilder](https://pypi.org/project/PeptideBuilder/) | Builds 3D peptide backbones and side chains via Biopython. | 80% of time is Biopython `Vector.__pow__` (`numpy.linalg.det`); reproducing OpenBLAS LU bit-for-bit across CPUs is infeasible. |
| [pdbeccdutils](https://pypi.org/project/pdbeccdutils/) | Parses and processes wwPDB chemical component dictionaries. | ~1.75 ms per 47-atom component in RDKit sanitisation and gemmi. |
| [DockQ](https://pypi.org/project/dockq/) | Interface quality metric for macromolecular docking models. | Already Cython + NumPy: 0.07 s for two 4,152-atom chains. |
| [pdb_numpy](https://pypi.org/project/pdb-numpy/) | Reads, edits and writes PDB/mmCIF coordinates with NumPy. | Already Cython: parses 41,520 atoms in 0.22 s (deprecated upstream for `pdb_cpp`). |

</details>
<!-- libraries:end -->

---

## Catalog Triage (334 Libraries)

<div align="center">
<img src="docs/assets/catalog-funnel.svg" width="900" alt="Systematic triage breakdown of all 334 biology Python libraries">
</div>

Of the **334** catalogued libraries in [`docs/LIBRARIES.md`](docs/LIBRARIES.md), **16** already ship Rust (`sourmash`, `GSEApy`, `SnapATAC2`, `deepTools`, `seqfold`, `polars-bio`, …), **66** have compiled cores (plus **5** profiled compiled libraries), **92** are frameworks bound by external tools or NumPy/Numba, **40** are deep learning / GPU packages, and **71** are web clients, workflow engines, viewers, or thin I/O wrappers. Full batch-by-batch verdicts live in [`docs/ROADMAP.md`](docs/ROADMAP.md).

---

## Per-Library Engineering Notes

<details>
<summary>Phylogenetics, Ontologies &amp; Tree Libraries (DendroPy, newick, obonet, TreeSwift, toytree, baltic)</summary>

- **DendroPy**: Rebuilding `PhylogeneticDistanceMatrix`'s Python dicts is capped at 1.3× by `Taxon.__hash__`. The major wins are the dense NumPy `patristic_matrix()` (**629×**) and community null models (SES-MPD/MNTD, **217×**), which reuse upstream `rng.shuffle` and sum identically to CPython's `sum()` (Neumaier on ≥ 3.12) with identical post-run RNG state.
- **newick (`python-newick`)**: Character tokenizer, subtree splitting and `Node.__init__` field extraction run in Rust; 300,000 random valid and malformed Newick strings produce identical trees or identical upstream exceptions (**8.2×**).
- **obonet**: Hand-written OBO tag scanner follows Python `re`'s exact backtracking search order using Python's `str.isspace()` definition; fuzz-tested against `re` across 460,000 random lines with zero discrepancies (**5.4×**).
- **TreeSwift** (`bio-rs-gpl3`): Exact dict-of-dicts output (`4M` entries at 2,000 leaves) limits drop-in speed-up to 2.3×; `distance_matrix_array` returns the dense NumPy matrix at **42.9×**.
- **toytree** (`bio-rs-gpl3`): Pure-Python fix keying `ToyTree._update` by `id(node)` instead of `hash(repr(node))` eliminates bucket collisions on unnumbered internal nodes (**128.3×**).
- **baltic** (`bio-rs-gpl3`): Eliminates suffix slice copies `data[i:]` in `make_tree` and quadratic tip/level scans in `sort_branches`, matching all BEAST annotations and coordinates across 300 random annotated trees (**6.1×–9.1×**).

</details>

<details>
<summary>Epidemics &amp; Sequence Evolution (EoN, Pyvolve)</summary>

- **EoN**: Unweighted `Gillespie_SIR` and `Gillespie_SIS` maintain `ListDict` order and draw directly from NumPy `Generator`'s `bitgen_t` (PCG64, MT19937, Philox, SFC64 verified on first use) using NumPy's Ziggurat exponential and Lemire bounded-integer algorithms (**469×–470×**). Weighted runs and `return_full_data=True` fall back to EoN.
- **Pyvolve**: For default `algorithm=0`, site-level `deepcopy` and cumulative-sum draws run in Rust directly on the `Evolver`'s NumPy `Generator`, keeping alignments, ancestral sequences, substitution counts, and RNG state bit-identical across all 4 bit generators (**8.4×–14.2×**).

</details>

<details>
<summary>Peptide Biophysics (modlAMP, propy3, peptides.py)</summary>

- **modlAMP**: Replicates CPython's exact mixed `int`/`float` `sum()` semantics (exact `i64` until the first float product, then Neumaier on ≥ 3.12 for floats only) across all 27 built-in scales (**21.6×–43.3×**). `calculate_arc` walks the 18-position helical wheel (**48.9×**), and `isoelectric_point` counts ionizable residues once before bisecting via the exact sign threshold `|charge| >= half` of `round(charge, 3)` (**111.8×**).
- **propy3** (`bio-rs-gpl`): Evaluates propy's own pair correlation function once on the $`20\times 20`$ amino-acid pair matrix and sums lookups in `br_core::lag_means` (**50.4×**).
- **peptides.py** (`bio-rs-gpl3`): Evaluates all 102 scales across 17 descriptor families in one Rust call using NumPy's exact pairwise summation order (**40.5×**); automatically delegates back if `peptides.tables` are mutated after import.

</details>

<details>
<summary>Single-Cell Clustering, Gene Ontology Enrichment &amp; Cell Tracking (PhenoGraph, GOATOOLS, LapTrack)</summary>

- **PhenoGraph**: Pre-sorts neighbour rows and counts shared $`k`$-NNs via two-pointer merge in Rayon with `fork()` safety (`par.rs`), preserving exact `lil_matrix`, graph weights, and Leiden modularity (**41.7×** single-core, **8.9×** vs multiprocessing).
- **GOATOOLS**: `br-fisher` solves SciPy's two-sided Fisher branching and binary-search probes via certified exact log-ratio ladders (`|s_j| > 1e-7 + 2 e_j`) and delegates final `pmf`/`cdf`/`sf` array evaluation to SciPy `hypergeom` (**3.1×–4.1×** `run_study`; verified on SciPy 1.11–1.18, tested on 1.14/1.16/1.18). `get_terms` looks up each GO ID once in Rust (**2.0×**).
- **LapTrack**: Replaces per-row `DataFrame.apply` / `iterrows` and `coo_matrix_builder.append` copies with array operations and single-pass `float32` COO sparse assembly, plus vectorized `tree_to_dataframe` ID assignment (**6.8×–19.9×**; verified against 6 deliberately injected test mutations).

</details>

<details>
<summary>Genomics, Variants, Synthetic Biology &amp; Structural Biology (pyliftover, vcfpy, PyVCF3, SigProfilerMG, DNA Chisel, atomium, python-ihm)</summary>

- **pyliftover**: Rebuilds centre-split interval trees with identical insertion order and stable sorts so tie ordering matches bit-for-bit; adds batch and NumPy array APIs (**2.2×–18.9×**).
- **vcfpy &amp; PyVCF3**: Parse `FORMAT` genotypes and sample columns in Rust (~80% of multi-sample VCF parse time), handing escapes, `nan`, or malformed values back to upstream for identical warnings/exceptions (**2.1×–3.4×**; checked on 4,300 random VCFs).
- **SigProfilerMatrixGenerator**: Replaces pandas `.at[mut, sample] += 1` scalar lookups inside classification with a dict-backed count table raising identical `KeyError`s (**5.7×**; verified with `seqInfo`, `chrom_based`, `tsb_stat`).
- **DNA Chisel**: Moves `CodonOptimize(method="match_codon_usage")`, `AvoidHairpins`, and `UniquifyAllKmers.localized` loops to Rust with identical float evaluation order and `np.random.shuffle` RNG calls (**2.2×–6.2×**; AST-fingerprinted for 3.2.12–3.2.16).
- **atomium**: Fixes $`\Theta(N^2)`$ `np.tile` allocation in `atoms_in_sphere` (`1.0.11`) by calling `cdist` with a single `(1, 3)` query point (**10.0×–18.7×**; saves 12.84 GiB at 41,520 atoms).
- **python-ihm**: Formats entire mmCIF loop rows in Rust (plain tokens, `repr` escapes, `%.3f` / `%.3g` ties, 80-column wrap, `;` multiline fields), matching upstream byte-for-byte across 2.0–2.13 variants and passing the same 835 upstream unit tests (**2.3×** full write, 3.4× per row).

</details>

---

## Testing, Verification & License

```bash
# 1. Rust workspace unit tests (15 br-* crates + Python bridge)
cargo test --workspace

# 2. Mathematical & physical verification (19 numerical checks)
python scripts/verify_math.py

# 3. MathJax syntax & display-width check across all Markdown docs
node scripts/check_math.mjs README.md README.zh-CN.md docs/MATH_AND_PHYSICS.md docs/MATH_AND_PHYSICS.zh-CN.md

# 4. Upstream bit-exact Python parity test suite
pip install pytest pyliftover DendroPy obonet newick vcfpy PyVCF3 Pyvolve modlamp PhenoGraph goatools SigProfilerMatrixGenerator dnachisel laptrack atomium ihm EoN propy3 baltic peptides toytree treeswift
python -m pytest tests
```

- **Main Wheel License**: `MIT AND Apache-2.0 AND BSD-3-Clause AND BSD-2-Clause AND BSD-2-Clause-Patent AND PSF-2.0` — each `crates/br-*` retains its upstream licence and copyright notice ([`THIRD_PARTY_NOTICES.md`](THIRD_PARTY_NOTICES.md), [`licenses/`](licenses/)).
- **Copyleft Packages**: [`bio-rs-gpl`](gpl/) is `GPL-2.0-only` and [`bio-rs-gpl3`](gpl3/) is `GPL-3.0-only`.
- **Contributors & Sister Projects**: [`CONTRIBUTORS.md`](CONTRIBUTORS.md) · [chem-rs](https://github.com/FelixJiashengFu/chem-rs) · [thermokin-rs](https://github.com/FelixJiashengFu/thermokin-rs) · [sno-rs](https://github.com/FelixJiashengFu/sno-rs).
