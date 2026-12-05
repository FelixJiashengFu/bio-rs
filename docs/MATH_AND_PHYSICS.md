# Mathematical and Physical Foundations of `bio-rs`

**English** · [简体中文](MATH_AND_PHYSICS.zh-CN.md) · [← Back to README](../README.md)

Every kernel in `bio-rs` replaces a slow pure-Python loop while preserving **bit-for-bit identical floating-point outputs, ordering, exceptions, and PRNG state** relative to the upstream library. Achieving bit-exact equivalence across stochastic simulation, molecular evolution, biophysics, tree geometry, statistical hypothesis testing, and floating-point arithmetic is not merely a systems-engineering exercise: it rests directly on mathematical identities, physical conservation laws, and rigorous numerical error bounds.

All numerical claims below are independently checked by [`scripts/verify_math.py`](../scripts/verify_math.py) (19 automated checks) and every equation is validated by MathJax via [`scripts/check_math.mjs`](../scripts/check_math.mjs).

---

## Contents

1. [Stochastic Epidemic Dynamics & Exact Gillespie SSA (`br-eon`, `br-nprandom`)](#1-stochastic-epidemic-dynamics--exact-gillespie-ssa-br-eon-br-nprandom)
2. [Continuous-Time Markov Molecular Evolution (`br-pyvolve`)](#2-continuous-time-markov-molecular-evolution-br-pyvolve)
3. [Peptide Electrostatics, Statistical Mechanics & α-Helical Geometry (`br-modlamp`, `propy3`, `peptides.py`)](#3-peptide-electrostatics-statistical-mechanics--α-helical-geometry-br-modlamp-propy3-peptidespy)
4. [Phylogenetic Tree Metric Geometry & Community Null Models (`br-dendropy`, `br-trees`, `baltic`, `toytree`, `TreeSwift`)](#4-phylogenetic-tree-metric-geometry--community-null-models-br-dendropy-br-trees-baltic-toytree-treeswift)
5. [Hypergeometric Log-Concavity & Certified Error Bounds (`br-fisher`)](#5-hypergeometric-log-concavity--certified-error-bounds-br-fisher)
6. [Single-Cell Manifolds, 3D Spatial Geometry & Brownian Optimal Transport (`br-phenograph`, `atomium`, `LapTrack`)](#6-single-cell-manifolds-3d-spatial-geometry--brownian-optimal-transport-br-phenograph-atomium-laptrack)
7. [Sequence Biophysics Combinatorics & Centered Interval Trees (`br-dnachisel`, `br-pyliftover`)](#7-sequence-biophysics-combinatorics--centered-interval-trees-br-dnachisel-br-pyliftover)
8. [Numerical Analysis of Bit-Exact Reproducibility (`br-core`, `br-modlamp`)](#8-numerical-analysis-of-bit-exact-reproducibility-br-core-br-modlamp)
9. [Complete Theory ↔ Code ↔ Verification Map](#9-complete-theory--code--verification-map)

---

## 1. Stochastic Epidemic Dynamics & Exact Gillespie SSA (`br-eon`, `br-nprandom`)

### 1.1 Chemical / Epidemic Master Equation on a Contact Graph

Let $`G=(V,E)`$ be a simple undirected contact network on $`N = \lvert V\rvert`$ hosts, stored in `br-eon` as symmetric Compressed Sparse Row (CSR) adjacency lists with paired reverse-edge pointers `rev`. Each host $`u\in V`$ carries a Markov state $`\sigma_u(t) \in \{S, I, R\}`$ (or $`\{S, I\}`$ for SIS). Under continuous-time Poisson transmission along susceptible–infected directed links at per-contact rate $`\tau > 0`$ and spontaneous recovery at rate $`\gamma > 0`$, the global configuration $`\boldsymbol{\sigma}(t)`$ evolves according to the continuous-time **Master Equation**:

```math
\begin{aligned}
\frac{d}{dt} P(\boldsymbol{\sigma}, t)
&= \sum_{u:\,\sigma_u=R} \gamma\, P(\boldsymbol{\sigma}^{u\leftarrow I}, t)
 + \sum_{(u,v)\in E:\,\sigma_u=I,\,\sigma_v=I} \tau\, P(\boldsymbol{\sigma}^{v\leftarrow S}, t) \\
&\quad - \Bigl(\gamma \lvert \mathcal{I}(\boldsymbol{\sigma})\rvert + \tau \lvert \mathcal{E}_{SI}(\boldsymbol{\sigma})\rvert\Bigr) P(\boldsymbol{\sigma}, t),
\end{aligned}
```

where $`\mathcal{I} = \{u\in V : \sigma_u = I\}`$ is the active infected node set and $`\mathcal{E}_{SI} = \{(u,v)\in E : \sigma_u = I,\; \sigma_v = S\}`$ is the active frontier of $`I \to S`$ transmission edges.

### 1.2 Survival ODE, Competing Risks & Exact Exponential Waiting Time

For a fixed state $`\boldsymbol{\sigma}`$ with total propensity

```math
\Lambda(\boldsymbol{\sigma}) \;=\; a_{\mathrm{rec}} + a_{\mathrm{inf}} \;=\; \gamma\,\lvert \mathcal{I}\rvert + \tau\,\lvert \mathcal{E}_{SI}\rvert,
```

the survival probability $`S(\Delta t) = \Pr(T_{\text{next}} > \Delta t \mid \boldsymbol{\sigma})`$ satisfies the memoryless decay ODE $`dS/d(\Delta t) = -\Lambda(\boldsymbol{\sigma})\,S(\Delta t)`$ with $`S(0)=1`$, yielding the exact inter-event waiting distribution

```math
S(\Delta t) = e^{-\Lambda(\boldsymbol{\sigma})\Delta t}, \qquad
\Delta t \sim \mathrm{Exp}\!\left(\text{scale} = \frac{1}{\Lambda(\boldsymbol{\sigma})}\right).
```

Conditioned on a transition occurring at $`t + \Delta t`$, competing-risks independence of the $`\lvert\mathcal{I}\rvert + \lvert\mathcal{E}_{SI}\rvert`$ Poisson clocks gives exact selection probabilities:

```math
\Pr(\text{recovery}) = \frac{\gamma\,\lvert\mathcal{I}\rvert}{\Lambda}, \qquad
\Pr(\text{infection}) = \frac{\tau\,\lvert\mathcal{E}_{SI}\rvert}{\Lambda},
```

and, conditioned on event type, uniform selection among the active set $`\mathcal{I}`$ or active link frontier $`\mathcal{E}_{SI}`$. In `crates/br-eon/src/lib.rs`, `ListDict` stores both active sets in dense arrays with $`O(1)`$ swap-with-last removal (`pos[k]` index table), eliminating upstream EoN's $`O(\lvert\mathcal{I}\rvert + \lvert\mathcal{E}_{SI}\rvert)`$ list-to-NumPy-array conversion on every single event. This reduces a full $`N`$-node epidemic from $`O(N^2\langle k\rangle)`$ to $`O(N\langle k\rangle)`$ (producing a measured **469×–470×** speed-up).

### 1.3 Network Conservation & Configuration-Model Epidemic Thresholds

At every event $`n`$, the SIR compartment counts obey the discrete conservation law $`S(t_n) + I(t_n) + R(t_n) = N`$, verified directly in `ListDict` updates (`ds + di + dr == 0`). On an uncorrelated configuration-model network with degree distribution $`p_k`$, a newly infected node reached along an edge has excess degree distribution $`q_{k-1} = k p_k / \langle k\rangle`$, whose mean is $`\frac{\langle k^2\rangle - \langle k\rangle}{\langle k\rangle}`$. Since an infected node transmits across each neighbour before recovering with per-edge transmissibility $`T = \tau / (\tau + \gamma)`$, the basic reproduction number is

```math
R_0^{\mathrm{SIR}} \;=\; \frac{\tau}{\tau + \gamma}\,\frac{\langle k^2\rangle - \langle k\rangle}{\langle k\rangle}
\;\xrightarrow{\;\gamma \gg \tau\;}\;
\frac{\tau}{\gamma}\,\frac{\langle k^2\rangle - \langle k\rangle}{\langle k\rangle}.
```

For an Erdős–Rényi Poisson graph ($`\mathrm{Var}(k) = \langle k\rangle`$), $`R_0^{\mathrm{SIR}} = T\langle k\rangle`$; for a scale-free graph $`p_k \propto k^{-\alpha}`$ with $`2 < \alpha \le 3`$, $`\langle k^2\rangle`$ diverges with cutoff $`k_{\max}`$, driving the critical threshold $`T_c \to 0`$. Meanwhile, the mean-field SIS threshold on an arbitrary adjacency matrix $`\mathbf{A}`$ is governed by its spectral radius: $`\tau\,\lambda_{\max}(\mathbf{A}) / \gamma > 1`$.

### 1.4 Marsaglia–Tsang 256-Layer Ziggurat & Lemire Unbiased Rejection (`br-nprandom`)

To advance NumPy's `Generator` bit-for-bit identically without calling into Python, `crates/br-nprandom` implements NumPy's exact `exponential` and `integers` algorithms directly over the raw `bitgen_t` stream:

1. **256-Layer Exponential Ziggurat.** For the standard exponential density $`f(x) = e^{-x}`$ ($`x \ge 0`$), Marsaglia & Tsang's Ziggurat partitions the area under $`f(x)`$ into $`256`$ equal-area horizontal strips of area $`v`$, plus a tail $`x \ge r`$ under $`e^{-x}`$ capped by a base box $`[0, r] \times [0, e^{-r}]`$. Equating the base+tail strip area to $`v`$ yields the transcendental root condition

```math
v \;=\; r e^{-r} + \int_r^\infty e^{-x}\,dx \;=\; (r + 1)e^{-r},
```

and backwards layer recursion

```math
x_{i-1} \;=\; -\ln\!\left(e^{-x_i} + \frac{v}{x_i}\right), \qquad i = 255, 254, \dots, 1,
```

with $`x_0 = v / e^{-r} = r + 1`$. In `crates/br-nprandom/src/lib.rs`, `ZIGGURAT_EXP_R = 7.69711747013105`, which Check 3 of `scripts/verify_math.py` verifies reconstructs `WE_DOUBLE` and `FE_DOUBLE` in `ziggurat.rs` to relative accuracy $`< 10^{-13}`$.

2. **Lemire's Division-Free Bounded Integers.** To sample $`U\{0, n-1\}`$ uniformly from a $`w`$-bit unsigned word $`r \sim U\{0, 2^w - 1\}`$ ($`w \in \{32, 64\}`$) with zero modulo bias and zero division in the hot path, `br-nprandom::integers` computes the $`2w`$-bit product $`m = r \cdot n`$, writing $`m = q \cdot 2^w + \ell`$ with $`q = \lfloor rn / 2^w\rfloor \in \{0,\dots,n-1\}`$ and $`\ell = (rn) \bmod 2^w`$. Rejection occurs if and only if $`\ell < (2^w \bmod n)`$. Because multiplying by $`n`$ maps $`\mathbb{Z}/2^w\mathbb{Z}`$ into residues stepped by $`n`$, the accepted region $`[\,2^w \bmod n,\; 2^w)`$ has length $`n \lfloor 2^w / n\rfloor`$, divisible evenly by $`n`$, giving exact probability $`1/n`$ per bucket.

---

## 2. Continuous-Time Markov Molecular Evolution (`br-pyvolve`)

### 2.1 Kolmogorov Forward Equation & Detailed Balance

In `Pyvolve`, a sequence of $`L`$ sites (nucleotides $`|\Sigma|=4`$, amino acids $`|\Sigma|=20`$, or sense codons $`|\Sigma|=61`$) evolves along each branch of length $`t \ge 0`$ under a homogeneous continuous-time Markov chain (CTMC) with instantaneous rate matrix $`\mathbf{Q} \in \mathbb{R}^{K \times K}`$ ($`Q_{ij} \ge 0`$ for $`i \neq j`$, $`Q_{ii} = -\sum_{j\neq i} Q_{ij}`$). Transition probabilities satisfy the **Kolmogorov forward equation**:

```math
\frac{d}{dt}\mathbf{P}(t) = \mathbf{P}(t)\mathbf{Q}, \qquad \mathbf{P}(0) = \mathbf{I} \quad\Longrightarrow\quad \mathbf{P}(t) = \exp(\mathbf{Q}t),
```

guaranteeing row stochasticity ($`\mathbf{P}(t)\mathbf{1} = \mathbf{1}`$) and the Chapman–Kolmogorov semigroup law $`\mathbf{P}(s+t) = \mathbf{P}(s)\mathbf{P}(t)`$.

Time-reversible substitution models (HKY85, GTR, Goldman–Yang GY94) admit a stationary distribution $`\boldsymbol{\pi} > \mathbf{0}`$ satisfying **detailed balance**:

```math
\pi_i Q_{ij} = \pi_j Q_{ji} \qquad \Longleftrightarrow \qquad \mathbf{S} := \boldsymbol{\Pi}^{1/2}\mathbf{Q}\boldsymbol{\Pi}^{-1/2} = \mathbf{S}^\top,
```

where $`\boldsymbol{\Pi} = \mathrm{diag}(\boldsymbol{\pi})`$. Spectral symmetry guarantees real eigenvalues $`0 = \lambda_1 \ge \lambda_2 \ge \dots \ge \lambda_K`$, so branch length $`t`$ measures expected substitutions per site once $`\mathbf{Q}`$ is scaled by

```math
-\sum_{i=1}^{K} \pi_i Q_{ii} = 1.
```

For the Goldman–Yang codon model benchmarked in `bench/RESULTS.md` ($`\omega = 0.5`$), transitions occur at rate $`\propto \kappa \pi_j`$, transversions at rate $`\propto \pi_j`$, nonsynonymous substitutions carry the $`\mathrm{dN}/\mathrm{dS}`$ multiplier $`\omega`$, and multi-nucleotide jumps are zero.

### 2.2 Inverse-CDF Site Loop & Exact NumPy Arithmetic

Along a branch from parent sequence $`(x_1, \dots, x_L)`$, Pyvolve computes $`\mathbf{P}(t)`$ once per branch, and `crates/br-pyvolve/src/lib.rs` executes the per-site categorical draw bit-for-bit identically to upstream `_generate_prob_from_unif`: draw $`u = \text{low} + (\text{high} - \text{low})\cdot \text{next\_f64}()` with $`u \sim U[0,1)`$, then scan left-to-right to return the smallest index $`i`$ such that

```math
\sum_{j=0}^{i} P_{x_s,\, j}(t) \;\ge\; u.
```

Preserving exact left-to-right IEEE-754 summation order ensures that rounding boundary cases (such as `0.1 + 0.2 == 0.30000000000000004 >= 0.3`, tested directly in `br-pyvolve`) choose the exact same state and leave NumPy's `Generator` state bit-identical.

---

## 3. Peptide Electrostatics, Statistical Mechanics & α-Helical Geometry (`br-modlamp`, `propy3`, `peptides.py`)

### 3.1 Grand-Canonical Protonation & Fluctuation–Dissipation Theorem (`br-modlamp`)

Each ionizable group $`g`$ on a peptide chain in aqueous solution at given $`\mathrm{pH}`$ acts as a two-state grand-canonical proton binding site $`\nu_g \in \{0, 1\}`$ with chemical potential $`\mu_{\mathrm{H}^+} = -(\ln 10)\, k_B T\, \mathrm{pH}`$ and binding free energy $`\Delta G_g^\circ = -(\ln 10)\, k_B T\, \mathrm{p}K_{a,g}`$. Its Fermi–Dirac protonation probability is

```math
p_g(\mathrm{pH}) \;=\; \frac{1}{1 + 10^{\mathrm{pH} - \mathrm{p}K_{a,g}}} \;=\; \frac{10^{\mathrm{p}K_{a,g} - \mathrm{pH}}}{1 + 10^{\mathrm{p}K_{a,g} - \mathrm{pH}}}.
```

Basic groups (N-terminus, K, R, H) carry charge $`+1`$ when protonated ($`+p_g`$), while acidic groups (C-terminus, D, E, C, Y) carry charge $`-1`$ when deprotonated ($`-(1 - p_g)`$). Summing over counts $`(1, n_{\mathrm{K}}, n_{\mathrm{R}}, n_{\mathrm{H}}, 1, n_{\mathrm{D}}, n_{\mathrm{E}}, n_{\mathrm{C}}, n_{\mathrm{Y}})`$ yields `br-modlamp::raw_charge`:

```math
Q(\mathrm{pH}) \;=\; \sum_{b \in \{\text{Nt,K,R,H}\}} n_b\,\frac{10^{\mathrm{p}K_{a,b} - \mathrm{pH}}}{1 + 10^{\mathrm{p}K_{a,b} - \mathrm{pH}}} \;-\; \sum_{a \in \{\text{Ct,D,E,C,Y}\}} n_a\,\frac{10^{\mathrm{pH} - \mathrm{p}K_{a,a}}}{1 + 10^{\mathrm{pH} - \mathrm{p}K_{a,a}}},
```

using the exact CRC $`\mathrm{p}K_a`$ table hardcoded in `crates/br-modlamp/src/lib.rs`:

| Group | `N-term` | `K` | `R` | `H` | `C-term` (free / amidated) | `D` | `E` | `C` | `Y` |
|---|---|---|---|---|---|---|---|---|---|
| $`\mathrm{p}K_a`$ | `9.38` | `10.67` | `12.10` | `6.04` | `2.15` / `15.0` | `3.71` | `4.15` | `8.14` | `10.10` |

Differentiating $`Q(\mathrm{pH})`$ with respect to $`\mathrm{pH}`$ gives the statistical-mechanical **fluctuation–dissipation identity** linking titration slope (buffer capacitance) directly to the variance of net peptide charge $`\mathrm{Var}(Q)`$ across protonation microstates:

```math
-\frac{dQ}{d\,\mathrm{pH}} \;=\; (\ln 10)\sum_{g} n_g\, p_g(\mathrm{pH})\bigl(1 - p_g(\mathrm{pH})\bigr) \;=\; (\ln 10)\,\mathrm{Var}(Q) \;>\; 0.
```

Because $`-\frac{dQ}{d\mathrm{pH}} > 0`$ everywhere on $`\mathbb{R}`$, $`Q(\mathrm{pH})`$ is strictly decreasing, ensuring a **unique isoelectric root** $`\mathrm{pI}`$ with $`Q(\mathrm{pI}) = 0`$. After integer bracketing around $`\mathrm{pH} = 7.0`$, bisection halves the bracket width on each step and converges below `0.0001` in at most $`\lceil \log_2(10^4) \rceil = 14`$ evaluations — while `br-modlamp` counts residues once instead of recounting on every step (**111.8×** speed-up) and checks exact sign equivalence of `round(charge, 3)` via $`\lvert Q\rvert \ge \text{half}`$.

### 3.2 α-Helical Wheel Cyclic Group $`\mathbb{Z}_{18}`$ (`br-modlamp::arcs`)

An ideal $`\alpha`$-helix has $`3.6`$ residues per turn, so successive residues advance in azimuthal angle by

```math
\Delta\theta \;=\; \frac{360^\circ}{3.6} \;=\; 100^\circ.
```

Modulo $`360^\circ`$, the angular spacing lattice is generated by $`\gcd(100, 360) = 20^\circ`$, giving $`360^\circ / 20^\circ = 18`$ discrete wheel positions ($`\mathbb{Z}_{18}`$). Residue index $`r \in \{0,\dots,17\}`$ sits at wheel slot $`m \equiv 5r \pmod{18}`$ (since $`100^\circ / 20^\circ = 5`$). Inverting multiplication by $`5`$ modulo $`18`$ uses $`5 \times 11 = 55 \equiv 1 \pmod{18}`$, so

```math
r \;\equiv\; 11\,m \pmod{18}, \qquad m = 0, 1, \dots, 17,
```

which evaluates directly to `[0, 11, 4, 15, 8, 1, 12, 5, 16, 9, 2, 13, 6, 17, 10, 3, 14, 7]` — matching `const ORDER: [usize; 18]` in `crates/br-modlamp/src/lib.rs` element for element! Walking `ORDER` in cyclic order converts `calculate_arc` into finding the longest contiguous circular run of binary hydrophobic feature `1` (each contributing $`20^\circ`$, with boundary padding $`2`$ handled identically to upstream), giving a **48.9×** speed-up.

### 3.3 Polymer Auto/Cross-Correlation & PseAAC Pair Factorization (`br-modlamp`, `propy3`, `peptides.py`)

For a sequence $`(a_0, \dots, a_{L-1})`$ mapped into a $`d`$-dimensional physicochemical property tensor $`M_{p,\alpha}`$, normalized lag-$`\delta`$ auto- and cross-correlations compute spatial two-point functions along the 1D chain:

```math
C_{\alpha\beta}(\delta) \;=\; \frac{1}{L - \delta}\sum_{p=0}^{L - 1 - \delta} M_{p,\alpha}\, M_{p + \delta, \beta}, \qquad 0 \le \alpha \le \beta < d.
```

Similarly, Chou's Pseudo-Amino Acid Composition (PseAAC) in `propy3` averages an unparameterized pair potential $`\Theta(R_p, R_{p+\delta})`$ along the polymer. Because $`\Theta`$ depends solely on the pair of amino-acid identities $`(R_p, R_{p+\delta}) \in \Sigma^{2}`$ ($`|\Sigma| = 20`$), `bio-rs-gpl` evaluates `propy`'s own $`\Theta`$ once on the $`20 \times 20 = 400`$ pair matrix $`\mathbf{T}`$ and passes $`\mathbf{T}`$ to `br_core::lag_means`, reducing expensive per-pair re-normalization along an $`L`$-residue protein from $`O(L\cdot C_{\mathrm{norm}})`$ to $`O(400\,C_{\mathrm{norm}} + L)`$ (**50.4×** speed-up).

---

## 4. Phylogenetic Tree Metric Geometry & Community Null Models (`br-dendropy`, `br-trees`, `baltic`, `toytree`, `TreeSwift`)

### 4.1 Additive Tree Metrics & Buneman Four-Point Condition

On a rooted tree $`T = (V, E, w)`$ with non-negative edge lengths $`w(e) \ge 0`$, the patristic distance $`d(u, v)`$ between leaves $`u, v \in L`$ equals the unique path sum from $`u`$ up to their lowest common ancestor $`\mathrm{LCA}(u,v)`$ and back down to $`v`$:

```math
d(u, v) \;=\; d_r(u) + d_r(v) - 2\, d_r\!\bigl(\mathrm{LCA}(u, v)\bigr),
```

where $`d_r(x)`$ is the root-to-node path sum. Consequently, any quartet of leaves $`\{a, b, c, d\}`$ satisfies the **Buneman four-point condition**: among the three pairwise sums $`\{d(a,b)+d(c,d),\; d(a,c)+d(b,d),\; d(a,d)+d(b,c)\}`$, the two largest are equal.

### 4.2 Post-Order LCA Pair Partition Proof

In `crates/br-trees/src/lib.rs` and `crates/br-dendropy/src/lib.rs`, a bottom-up post-order traversal maintains each subtree's leaf list $`L(c)`$ along with each leaf's bottom-up accumulated distance $`d_c(u)`$. At internal node $`k`$ with ordered children $`c_0, \dots, c_{m-1}`$, every pair of distinct leaves $`(u, v) \in L(c_a) \times L(c_b)`$ ($`a < b`$) has $`\mathrm{LCA}(u,v) = k`$ and exact distance $`d(u,v) = \bigl(d_{c_a}(u) + w(c_a)\bigr) + \bigl(d_{c_b}(v) + w(c_b)\bigr)`$. Because every distinct unordered leaf pair has a unique LCA, the traversal visits every pair **exactly once**:

```math
\sum_{k \in V_{\text{int}}} \sum_{0 \le a < b < \deg(k)} \lvert L(c_a)\rvert\,\lvert L(c_b)\rvert \;=\; \binom{\lvert L\rvert}{2},
```

while accumulating branch lengths in DendroPy's exact floating-point parenthesization `((p1 + e1) + p2) + e2`. Filling a dense $`\lvert L\rvert \times \lvert L\rvert`$ array instead of nested Python `Taxon`-hashed dicts yields `dendropy.patristic_matrix` at **629.0×** (`8.73 s → 13.9 ms` for 1,500 taxa).

### 4.3 Community Phylogenetics Null Models & Permutation Composition (`br-dendropy`)

For a local species assemblage $`C \subseteq L`$ with pairwise tip matrix $`D`$, Webb's Mean Pairwise Distance (**MPD**) and Mean Nearest-Taxon Distance (**MNTD**) measure phylogenetic clustering:

```math
\mathrm{MPD}(C) = \frac{1}{\lvert\mathcal{P}_C\rvert} \sum_{(u,v)\in \mathcal{P}_C} \frac{D_{uv}}{\nu}, \qquad
\mathrm{MNTD}(C) = \frac{1}{\lvert C\rvert} \sum_{u \in C} \min_{v \in C \setminus \{u\}} \frac{D_{uv}}{\nu}.
```

Standardized Effect Size null models (**SES-MPD / NRI** and **SES-MNTD / NTI**) evaluate $`R = 1{,}000`$ sequential `shuffle_taxa` permutations $`\pi_1, \dots, \pi_R \in S_n`$. Rather than permuting rows and columns of $`D`$ in memory each replicate ($`O(R n^2)`$), `crates/br-dendropy::null_model` maintains a single $`O(n)`$ composed permutation $`\sigma^{(t)} = \pi_t \circ \sigma^{(t-1)}`$ via `next[p[i]] = s[i]`, reading $`D_{\sigma^{(t)}(a),\,\sigma^{(t)}(b)}`$ in place (**216.7×** speed-up, identical statistics and NumPy/Python RNG state).

### 4.4 Quadratic-to-Linear Pure-Python Algorithmic Fixes (`toytree`, `baltic`)

Two GPL-3 tree libraries suffered from $`O(n^2)`$ pure-Python pathologies rather than interpreter overhead:
- **`toytree.tree` (128.3×)**: `ToyTree._update` keyed a Python `dict` by `Node` whose `__hash__` returned `hash(repr(node))`. Because all unnamed internal nodes share the identical `repr` (`<Node()>`), all $`O(n)`$ internal nodes collided into one hash bucket, turning dict insertion/lookup into linear scan ($`O(n^2)`$, `63.2 s → 0.493 s` for 20,000 tips). Keying by `id(node)` restores $`O(1)`$ expected hashing with identical ordering.
- **`baltic` (6.1×–9.1×)**: `make_tree` copied suffix slices `data[i:]` for regex matching ($`\sum_{i=1}^n \Theta(n-i) = \Theta(n^2)`$ bytes copied), and `sort_branches` called `sum(skips[i:])` per tip plus level-wise full-node scans. Index-based regex matching and prefix/suffix cumulative sums drop all three to $`\Theta(n)`$.

---

## 5. Hypergeometric Log-Concavity & Certified Error Bounds (`br-fisher`)

### 5.1 Exact Adjacent Ratio, Log-Concavity & Unimodal Mode

For a $`2 \times 2`$ contingency table $`\bigl[\begin{smallmatrix} a & b \\ c & d \end{smallmatrix}\bigr]`$ with row total $`n_1 = a+b`$, complement $`n_2 = c+d`$, column total $`n = a+c`$, and grand total $`N = n_1 + n_2`$, the hypergeometric probability mass function on support $`[\max(0, n - n_2),\, \min(n_1, n)]`$ is

```math
P(X = k) \;=\; \frac{\binom{n_1}{k}\binom{n_2}{n - k}}{\binom{N}{n}}.
```

Consecutive probabilities obey the exact rational recurrence:

```math
R(k) \;:=\; \frac{P(X = k + 1)}{P(X = k)} \;=\; \frac{(n_1 - k)(n - k)}{(k + 1)(n_2 - n + k + 1)}.
```

Because the numerator decreases strictly in $`k`$ while the denominator increases strictly in $`k`$, $`R(k)`$ is strictly decreasing in $`k`$, proving **strict log-concavity**:

```math
\frac{P(X = k+1)}{P(X = k)} < \frac{P(X = k)}{P(X = k-1)} \quad\Longleftrightarrow\quad P(X = k)^2 > P(X = k-1)\,P(X = k+1).
```

Solving $`R(k) \ge 1`$ yields $`(n_1 - k)(n - k) \ge (k + 1)(N - n_1 - n + k + 1)`$, whose $`k^2`$ terms cancel identically to give the exact unimodal maximum:

```math
k \;\le\; \frac{(n + 1)(n_1 + 1)}{N + 2} - 1 \quad\Longrightarrow\quad k^* \;=\; \left\lfloor \frac{(n + 1)(n_1 + 1)}{N + 2} \right\rfloor.
```

### 5.2 Higham-Style Certified Running Error Bound (`br-fisher::Ladder`)

In SciPy's two-sided `fisher_exact`, most runtime goes to evaluating Boost's hypergeometric PMF at $`k^*`$, the opposite boundary ($`0`$ or $`n`$), and every probe of `_binary_search_for_binom_tst`, purely to test whether $`P(X = x) \le P(X = a)\,(1 + 10^{-14})`$ (`pexact * γ`).

`crates/br-fisher/src/lib.rs` replaces all intermediate Boost PMF calls by accumulating the exact log-ratio ladder from $`a`$ towards the opposite tail:

```math
s_j \;=\; \sum_{m=1}^{j} (\pm t_m), \qquad t_m \;=\; \ln\!\left(\frac{(n_1 - k_m)(n - k_m)}{(k_m + 1)(n_2 - n + k_m + 1)}\right).
```

Restricting $`N \le \text{MAX\_TOTAL} = 2^{26}`$ guarantees that every integer product $`(n_1 - k)(n - k) < 2^{52}`$ is **exact** in IEEE-754 `f64` (53-bit significand). Under IEEE-754 unit roundoff $`u = 2^{-52}`$ (`f64::EPSILON`), propagating rounding errors through division, logarithm ($`\le u`$), and floating addition gives the certified running upper bound on $`\lvert \hat{s}_j - s_j^{\mathrm{exact}}\rvert`$:

```math
e_0 = 0, \qquad e_j \;=\; e_{j-1} + u\bigl(1 + \lvert t_j\rvert\bigr) + u\,\lvert \hat{s}_j\rvert.
```

**Certification theorem:** Whenever `Ladder::cmp` observes $`\lvert \hat{s}_j\rvert > \mathrm{MARGIN} + 2\,e_j`$ with `MARGIN` $`= 10^{-7}`$, the true log-ratio is guaranteed separated from $`0`$ and $`\ln(1 + 10^{-14}) \approx 10^{-14}`$ by over 1,000× the Boost-vs-exact discrepancy ($`\sim 10^{-10}`$), proving **zero binary-search branch flips**. Any table inside the safety band or with $`P(a) < 10^{-290}`$ returns `Plan::Undecided` and delegates cleanly to SciPy; decided tables evaluate only the final `hypergeom.pmf`/`cdf`/`sf` arrays in vectorized SciPy (**4.1×** total `run_study` speed-up, tested on SciPy 1.11–1.18).

---

## 6. Single-Cell Manifolds, 3D Spatial Geometry & Brownian Optimal Transport (`br-phenograph`, `atomium`, `LapTrack`)

### 6.1 PhenoGraph Jaccard Kernel & Steinhaus Metric (`br-phenograph`)

In high-dimensional single-cell transcriptomics, Euclidean distances concentrate and suffer from hubness. PhenoGraph first constructs a directed $`k`$-nearest-neighbour set $`N_k(i)`$ ($`\lvert N_k(i)\rvert = k`$) per cell $`i`$, then defines edge weight $`w_{ij}`$ by the **Jaccard similarity** of shared nearest neighbours:

```math
w_{ij} \;=\; \frac{\lvert N_k(i) \cap N_k(j)\rvert}{\lvert N_k(i) \cup N_k(j)\rvert} \;=\; \frac{s_{ij}}{2k - s_{ij}}, \qquad s_{ij} := \lvert N_k(i) \cap N_k(j)\rvert.
```

Equivalently, $`d_J(A, B) = 1 - w(A, B)`$ is the **Steinhaus metric**, which satisfies the triangle inequality $`d_J(A, C) \le d_J(A, B) + d_J(B, C)`$ for all finite sets $`A, B, C`$. `crates/br-phenograph` pre-sorts each neighbour row once (`O(n k log k)`) and counts $`s_{ij}`$ via a two-pointer merge scan (`O(k)` per edge) in Rayon across a single process without `multiprocessing.Pool` serialization (**41.7×** single-core speed-up; **8.9×** vs multiprocessing).

### 6.2 Euclidean Ball Query Memory Collapse (`atomium`)

To evaluate the 3D spatial ball query $`B_r(\mathbf{x}_0) = \{a_i \in \mathbb{R}^3 : \lVert \mathbf{x}_i - \mathbf{x}_0\rVert_2 \le r\}`$ over $`N`$ candidate atoms, upstream `atomium` 1.0.11 constructed $`\mathbf{T} = \mathrm{tile}(\mathbf{x}_0, [N, 1]) \in \mathbb{R}^{N\times 3}`$ and ran `scipy.spatial.distance.cdist(T, X)` ($`\Theta(N^2)`$ time and $`8 N^2`$ bytes), discarding rows $`1 \dots N-1`$. Passing the $`1 \times 3`$ vector directly via `cdist(x0[None, :], X)[0]` evaluates the exact same pairwise inner loops as row `0` while collapsing time and memory by a factor of $`N`$:

```math
\text{Memory: } 8N^2 \;\longrightarrow\; 8N \qquad (N=41{,}520:\; 12.84\text{ GiB} \;\longrightarrow\; 324.4\text{ KiB}).
```

### 6.3 Brownian Propagator MLE & Linear Assignment (`LapTrack`)

Under isotropic Brownian motion with diffusion coefficient $`D`$ over frame interval $`\Delta t`$, a particle at $`\mathbf{x}_i(t) \in \mathbb{R}^d`$ diffuses according to the Gaussian propagator

```math
p\bigl(\mathbf{x}_j(t+\Delta t) \mid \mathbf{x}_i(t)\bigr) \;=\; (4\pi D\,\Delta t)^{-d/2} \exp\!\left(-\frac{\lVert \mathbf{x}_i(t) - \mathbf{x}_j(t+\Delta t)\rVert_2^2}{4 D\,\Delta t}\right).
```

Maximizing the joint log-likelihood $`\sum_i \ln p(\mathbf{x}_{\pi(i)}(t+\Delta t) \mid \mathbf{x}_i(t))`$ over one-to-one bijections $`\pi \in S_m`$ is mathematically equivalent to solving the **Linear Assignment Problem (LAP)** on squared Euclidean displacements:

```math
\pi^* \;=\; \arg\max_{\pi \in S_m} \prod_{i=1}^{m} p\bigl(\mathbf{x}_{\pi(i)}(t+\Delta t) \mid \mathbf{x}_i(t)\bigr)
\;=\; \arg\min_{\pi \in S_m} \sum_{i=1}^{m} \lVert \mathbf{x}_i(t) - \mathbf{x}_{\pi(i)}(t+\Delta t)\rVert_2^2.
```

LapTrack extends this to a $`(M + N_1 + N_2) \times (M + N_1 + N_2)`$ Jaqaman block matrix coupling gap closing, mitosis/splitting, and merging blocks. Eliminating `iterrows`/`apply`/`loc` row-by-row pandas overhead in favor of single-pass COO sparse matrix construction gives **6.8×–19.9×** speed-up with identical `float32` edge weights and lineage trees.

---

## 7. Sequence Biophysics Combinatorics & Centered Interval Trees (`br-dnachisel`, `br-pyliftover`)

### 7.1 Total-Variation Codon Optimization & Canonical $`k`$-mer Involution (`br-dnachisel`)

For each amino acid $`a`$ appearing $`N_a`$ times with empirical codon distribution $`\hat{p}_{a}(c) = n_c / N_a`$ and host target usage $`f^*_a(c)`$, `crates/br-dnachisel` evaluates `MatchTargetCodonUsage` as

```math
S \;=\; -\sum_{a:\,N_a > 0} \sum_{c \in \mathcal{C}_a} N_a\,\bigl\lvert \hat{p}_a(c) - f^*_a(c)\bigr\rvert \;=\; -\sum_{a:\,N_a > 0} 2\, N_a\, d_{\mathrm{TV}}\bigl(\hat{p}_a,\, f^*_a\bigr),
```

where $`d_{\mathrm{TV}}(p, q) = \frac{1}{2}\sum_c \lvert p_c - q_c\rvert \in [0, 1]`$ is the total-variation statistical distance. For double-stranded DNA uniqueness (`UniquifyAllKmers`), the Watson–Crick reverse-complement map $`\tau(w) = \overline{w}^{\mathrm{rev}}`$ is an involution ($`\tau^2 = \mathrm{id}`$), inducing the canonical $`k`$-mer quotient representative $`\kappa(w) = \min_{\mathrm{lex}}\{w, \tau(w)\}`$ invariant under strand reversal.

### 7.2 Centered Interval Tree & IEEE-754 Exactness (`br-pyliftover`)

To query all UCSC chain intervals $`[s_i, e_i)`$ stabbing coordinate $`x`$, `crates/br-pyliftover` constructs a recursive centered interval tree splitting at midpoint $`c = (a + b) / 2`$, storing intervals crossing $`c`$ in sorted `by_start` / `by_end` arrays and partitioning strictly left ($`e_i \le c`$) or right ($`s_i > c`$) intervals into subtrees, yielding $`O(\log M + k)`$ stabbing query time for $`k`$ hits. Crucially, `EXACT = 1 << 53` ($`2^{53} \approx 9.007 \times 10^{15}`$) bounds the region where `i64` to `f64` conversion is injective and matches Python's arbitrary-precision int-vs-float comparisons identically.

---

## 8. Numerical Analysis of Bit-Exact Reproducibility (`br-core`, `br-modlamp`)

### 8.1 Naive vs. Neumaier Compensated Summation & CPython ≥ 3.12 Mixed Arithmetic

Under standard IEEE-754 binary64 arithmetic with unit roundoff $`u = 2^{-53}`$ ($`\approx 1.11 \times 10^{-16}`$, half machine epsilon `f64::EPSILON`), naive left-to-right summation accumulates worst-case error $`O(n u \sum \lvert x_i\rvert)`$ and suffers catastrophic cancellation (e.g., `(1e100 + 1.0) - 1e100 == 0.0`). **Neumaier's compensated summation** (used by CPython ≥ 3.12 `sum()`) tracks the lost low-order rounding bit $`c`$ via

```math
t = s + x_k, \qquad
c \leftarrow c + \begin{cases}
(s - t) + x_k, & \lvert s\rvert \ge \lvert x_k\rvert,\\[4pt]
(x_k - t) + s, & \text{otherwise},
\end{cases}
```

reducing total error to $`2u + O(n u^2)`$ and recovering `1.0` cleanly on `[1e100, 1.0, -1e100]`. Even subtler is CPython's **mixed `int`/`float` phase transition** encountered in `modlAMP` descriptor tables: CPython's `builtin_sum_impl` accumulates `int` products in exact integer arithmetic until the *first* `float` product converts the running sum, after which subsequent `float` products get Neumaier compensation while subsequent `int` products add `(double)v` *without* updating `c`. `br_core::PySum` and `br_modlamp::term` reproduce this branchless via IEEE-754 bit-masks (`0.0e+00` bit difference on both Python 3.11 and 3.13).

### 8.2 NumPy Pairwise Tree Summation (`br_core::numpy_sum`)

For contiguous `float64` arrays (`peptides.py` 102 scales), `br_core::numpy_sum` replicates NumPy's binary tree pairwise summation (8 unrolled accumulators for block size $`\le 128`$, recursive halving above), compressing the error constant from $`O(n u)`$ down to $`O(u \log_2 n)`$ while preserving the exact IEEE-754 bit pattern of `numpy.sum`.

### 8.3 AST Source Fingerprinting & Fork-Safe Rayon Concurrency

Pure-Python and hybrid wrappers (`goatools`, `atomium`, `laptrack`, `dnachisel`) compute a normalized **SHA-256 AST fingerprint** (stripping docstrings, blank lines, and comments) of upstream methods at runtime and run an embedded self-test before activating any fast path. On Linux `multiprocessing.Pool` (`fork()`), a child inherits Rayon's pool metadata without its worker threads; `python/src/par.rs` records the creating PID in an `OnceLock<u32>` so forked workers automatically compute single-threaded instead of deadlocking.

---

## 9. Complete Theory ↔ Code ↔ Verification Map

| Domain | Mathematical / Physical Result | Kernel Implementation | Automated Check |
|---|---|---|---|
| **Epidemics & PRNG** | Master Eq., $`\Delta t \sim \mathrm{Exp}(\Lambda)`$, $`R_0^{\mathrm{SIR}}`$, 256-layer Ziggurat, Lemire $`U\{0,n-1\}`$ | [`crates/br-eon/src/lib.rs`](../crates/br-eon/src/lib.rs), [`crates/br-nprandom/src/`](../crates/br-nprandom/src/) | Checks 1–4 in [`verify_math.py`](../scripts/verify_math.py) |
| **Molecular Evolution** | Kolmogorov $`\mathbf{P}(t)=\exp(\mathbf{Q}t)`$, detailed balance, GY normalization, exact CDF scan | [`crates/br-pyvolve/src/lib.rs`](../crates/br-pyvolve/src/lib.rs) | Check 5 in [`verify_math.py`](../scripts/verify_math.py) |
| **Peptide Biophysics** | Proton Fermi–Dirac $`Q(\mathrm{pH})`$, $`-\frac{dQ}{d\mathrm{pH}}=(\ln 10)\mathrm{Var}(Q)`$, $`\mathbb{Z}_{18}`$ (`11m mod 18`), $`20\times 20`$ PseAAC | [`crates/br-modlamp/src/lib.rs`](../crates/br-modlamp/src/lib.rs), [`gpl/bio_rs_gpl/propy.py`](../gpl/bio_rs_gpl/propy.py) | Checks 6–8 in [`verify_math.py`](../scripts/verify_math.py) |
| **Phylogenetics** | Buneman 4-point condition, LCA pair partition, $`S_n`$ composition, hash/slice $`O(n^2)\to O(n)`$ | [`crates/br-dendropy/src/lib.rs`](../crates/br-dendropy/src/lib.rs), [`crates/br-trees/src/lib.rs`](../crates/br-trees/src/lib.rs), [`gpl3/bio_rs_gpl3/`](../gpl3/bio_rs_gpl3/) | Checks 9–10 in [`verify_math.py`](../scripts/verify_math.py) |
| **GO Enrichment** | Hypergeometric ratio, strict log-concavity, exact mode $`k^*`$, Higham error bound $`e_j`$ | [`crates/br-fisher/src/lib.rs`](../crates/br-fisher/src/lib.rs), [`python/bio_rs/goatools.py`](../python/bio_rs/goatools.py) | Checks 11–12 in [`verify_math.py`](../scripts/verify_math.py) |
| **Spatial & Tracking** | Jaccard / Steinhaus triangle inequality, $`B_r(\mathbf{x}_0)`$ $`8N^2\to 8N`$, Brownian MLE = LAP | [`crates/br-phenograph/src/lib.rs`](../crates/br-phenograph/src/lib.rs), [`atomium.py`](../python/bio_rs/atomium.py), [`laptrack.py`](../python/bio_rs/laptrack.py) | Checks 13–15 in [`verify_math.py`](../scripts/verify_math.py) |
| **Genomics & SynBio** | Weighted $`d_{\mathrm{TV}}`$ codon penalty, canonical $`k`$-mer involution, interval tree $`\lvert x\rvert \le 2^{53}`$ | [`crates/br-dnachisel/src/lib.rs`](../crates/br-dnachisel/src/lib.rs), [`crates/br-pyliftover/src/lib.rs`](../crates/br-pyliftover/src/lib.rs) | Checks 16–17 in [`verify_math.py`](../scripts/verify_math.py) |
| **Numerical Core** | Neumaier summation, CPython ≥ 3.12 mixed `int`/`float`, NumPy pairwise sum, catalog parity | [`crates/br-core/src/lib.rs`](../crates/br-core/src/lib.rs), [`python/src/par.rs`](../python/src/par.rs) | Checks 18–19 in [`verify_math.py`](../scripts/verify_math.py) |
