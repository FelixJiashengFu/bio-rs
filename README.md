# bio-rs

**English** · [简体中文](README.zh-CN.md) · [Release v0.1.0](https://github.com/FelixJiashengFu/bio-rs/releases/tag/v0.1.0) · [Usage guide](docs/USAGE.md) · [Benchmark results](bench/RESULTS.md) · [Library catalog](docs/LIBRARIES.md)

[![CI](https://github.com/FelixJiashengFu/bio-rs/actions/workflows/ci.yml/badge.svg)](https://github.com/FelixJiashengFu/bio-rs/actions/workflows/ci.yml)

bio-rs accelerates selected operations in existing Python biology libraries. It uses Rust through PyO3 for tight loops and array operations, and pure Python where a better algorithm is enough. Most adapters let you keep calling the upstream library. Several also expose direct functions or NumPy array APIs.

| If you need to… | Start here | What you get |
| --- | --- | --- |
| Read Newick trees or compute distances | [Tree workflows](docs/USAGE.md#树与本体--trees-and-ontologies) | Parsed nodes, or a labeled matrix of branch-length sums |
| Map coordinates or read variant records | [Coordinate and VCF workflows](docs/USAGE.md#基因组坐标与变异文件--coordinates-and-variant-files) | Ordered coordinate hits, best-hit arrays, or decoded sample fields |
| Analyze neighbors, enrichment, or object tracks | [Statistics and tracking](docs/USAGE.md#统计与轨迹--statistics-and-tracking) | Jaccard weights, Fisher p-values, or track and lineage tables |
| Query structure coordinates or write mmCIF | [Structure workflows](docs/USAGE.md#结构坐标和-mmcif--structure-coordinates-and-mmcif) | Atoms within a radius, or serialized mmCIF text |

## Download and install

The [GitHub release](https://github.com/FelixJiashengFu/bio-rs/releases/tag/v0.1.0) lists the available wheel files, platform tags, and checksums. Install the wheel that matches your platform with `python -m pip install /path/to/bio_rs-…whl`, substituting the downloaded filename. Use the source instructions below if a matching wheel is unavailable. The GPL adapters are installed from source.

## Install from source

You need **CPython 3.10 or later**, **Rust 1.85 or later** and the platform's native linker. The main wheel requires NumPy ≥1.24. Install the upstream package for each adapter you use. The Python parity environment below uses CPython 3.12 and the direct dependency versions in [tests/requirements-parity.txt](tests/requirements-parity.txt).

```bash
git clone https://github.com/FelixJiashengFu/bio-rs.git
cd bio-rs
python -m venv .venv
source .venv/bin/activate
python -m pip install "maturin>=1.9.4,<2" dendropy newick
maturin develop --release --locked
python -c "import bio_rs; print(bio_rs.__version__)"
```

On Windows PowerShell, activate with `.\.venv\Scripts\Activate.ps1` and use the MSVC build tools for the Rust MSVC target. The wheel produced by a local build targets its build platform.

To build a wheel for another environment on the same platform:

```bash
maturin build --release --locked --out dist
python -m pip install dist/bio_rs-*.whl
```

Select the matching wheel by filename if `dist/` contains wheels from multiple builds. The native extension uses CPython's stable ABI from 3.10. The NumPy API and upstream package behavior are still checked separately.

The optional adapter distributions are built separately. Install the main package first, then the source directory and upstream packages you need:

```bash
python -m pip install ./gpl propy3
python -m pip install ./gpl3 baltic peptides toytree treeswift
```

## Quickstart

Call the array API directly to keep the rest of the process on the upstream implementation. This example checks a distance against the sum of branch lengths connecting two tips.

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

A dense `float64` result uses `8 × n²` bytes for the array alone. At 10,000 tips that is about 763 MiB. Keep the returned row and column order with the matrix when exporting it.

Use a process-wide patch when existing callers should continue to use the upstream API:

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

Call `install()` during application startup, before starting workers or taking references such as `from newick import loads`. Patch–restore affects other callers in the same process. For a comparison, record the upstream result before installing, then compare the values, shapes, order, and exceptions your application relies on.

### Inspect the installed environment

Run `bio-rs info` for a terminal report or `python -m bio_rs info --json` for a script or issue report. Both commands read local package metadata without importing optional upstream libraries. A missing optional package appears as `null` in JSON. For fast-path availability, check the adapter's compatibility rules or use its `enabled()` function when available.

## How the packages fit together

```mermaid
flowchart LR
    A["Python application"] --> B["Direct bio_rs API"]
    A --> C["Upstream library with optional patch"]
    C --> D["Input and compatibility checks"]
    D --> E["Upstream implementation"]
    D --> F["Python adapter"]
    B --> F
    F --> G["Pure-Python algorithm"]
    F --> H["bio_rs._core · PyO3 bridge"]
    H --> I["crates/br-* · Rust kernels"]
    J["Optional GPL adapter wheels"] --> H
```

| Path | Responsibility |
| --- | --- |
| [`python/bio_rs/`](python/bio_rs/) | Public wrappers, optional upstream imports, patch installation and fallback |
| [`python/src/`](python/src/) | PyO3 bindings, NumPy conversion, and the process check for Rayon |
| [`crates/`](crates/) | 15 Rust kernel crates with algorithm-level tests |
| [`gpl/`](gpl/) and [`gpl3/`](gpl3/) | Separate GPL adapter distributions |
| [`tests/`](tests/) and [`bench/`](bench/) | Upstream comparisons, edge cases, timing fixtures, and measured results |

Some wrappers gate individual fast paths on upstream source fingerprints or parity self-tests. Others dispatch based on types, shapes, or supported options. Check the adapter before upgrading a dependency and use `enabled()` where that adapter provides it. Several Rayon-backed bindings use a serial path in a forked child when the pool was initialized in the parent. The Python parity job includes a fork regression on Linux.

## Libraries at a glance

The version column lists builds from the CPython 3.12 parity environment. Activation and input coverage vary by entry point. Examples and output contracts are in the [usage guide](docs/USAGE.md).

| Upstream package | Tested version | Adapter and scope |
| --- | --- | --- |
| DendroPy | 5.1.3 | `bio_rs.dendropy` — distance-matrix compilation, community statistics, direct `patristic_matrix(tree)` |
| newick | 1.11.0 | `bio_rs.newick` — tokenization and tree loading |
| obonet | 1.4.0 | `bio_rs.obonet` — OBO stanza parsing and tagged fields |
| pyliftover | 0.4.1 | `bio_rs.pyliftover` — scalar lookup, `convert_coordinates`, and `lift_array` |
| vcfpy | 0.14.2 | `bio_rs.vcfpy` — supported FORMAT and sample-field decoding |
| PyVCF3 | 1.0.4 | `bio_rs.pyvcf` — sample decoding in the upstream `vcf` module |
| GOATOOLS | 1.6.9 | `bio_rs.goatools` — annotation grouping and Fisher exact-test helpers |
| PhenoGraph | 1.5.7 | `bio_rs.phenograph` — Jaccard shared-neighbor weights |
| LapTrack | 0.17.1 | `bio_rs.laptrack` — gap closing, split/merge candidates, and tabular conversion |
| atomium | 1.0.11 | `bio_rs.atomium` — radius queries on eligible atom collections |
| python-ihm | 2.13 | `bio_rs.ihm` — supported text mmCIF rows |
| SigProfilerMatrixGenerator | 1.6.0 | `bio_rs.sigprofiler` — supported count-table updates |
| modlAMP | 4.3.3 | `bio_rs.modlamp` — selected descriptor calculations |
| propy3 | 2.0.1 | `bio_rs_gpl.propy` — selected descriptor calculations |
| peptides | 0.5.0 | `bio_rs_gpl3.peptides` — selected descriptor calculations |
| baltic | 1.0.0 | `bio_rs_gpl3.baltic` — tree parsing and layout |
| toytree | 3.0.11 | `bio_rs_gpl3.toytree` — internal tree-update path |
| TreeSwift | 1.1.51 | `bio_rs_gpl3.treeswift` — dictionary and dense array distances |

The main distribution also contains the existing `bio_rs.dnachisel`, `bio_rs.eon`, and `bio_rs.pyvolve` modules. The compatibility table above covers the new Python parity job. The [334-library catalog](docs/LIBRARIES.md) and [roadmap](docs/ROADMAP.md) record the earlier survey and triage decisions.

### Use the result that matches your workflow

| API or format | Contract to check |
| --- | --- |
| `dendropy.patristic_matrix` | Returned taxa define both axes. Distances sum branch lengths along paths. |
| `LiftOver.convert_coordinate` and `convert_coordinates` | Coordinates are zero-based. An unknown chromosome returns `None`. A known chromosome with no match returns `[]`. Multi-hit results are ordered by descending chain score. |
| `LiftOver.lift_array` | Names, positions, strands, scores and hit counts are aligned by input position. Use `n_hits > 0` to select mapped positions. Batch APIs flatten input and reject values outside the exact coordinate range. |
| VCF sample parsing | Use the upstream header definitions to interpret FORMAT values. Include missing values, ploidy, and mixed field types when testing your files. |
| OBO graph and mmCIF text | Keep the upstream representation you already consume. For OBO, check multiedges, obsolete terms, and clauses when requested. For mmCIF, compare text or round-trip through the reader as appropriate. |

## December 2026 maintenance update

- **Trees.** Newick retains upstream iterator and file-cursor behavior. DendroPy clears stale distance bookkeeping when recompiling a changed tree and validates native inputs before traversing them.
- **Formats.** obonet 1.4 returns its upstream `OboSections` structure, with clause parsing delegated to upstream when needed. The mmCIF and VCF adapters preserve upstream behavior for custom conversions and text outside the native fast path.
- **Statistics and tracking.** LapTrack runs its compatibility self-check without rebinding live upstream functions and preserves pandas-version-specific table behavior. Fisher's native planner bounds recurrence work and hands unresolved cases back to SciPy through the GOATOOLS adapter.
- **Coordinates and counts.** Batch coordinate APIs handle empty inputs and reject out-of-range integers before conversion. The count-table adapter preserves NumPy's `int64` increment behavior and defers aliased tables to upstream.

## Performance and numerical behavior

Selected results from the **2026-12-10** quick run on Linux x86-64 with CPython 3.12.14. The table compares matching upstream operations with the adapters. The full run records 16 cases, including array outputs and their upstream baselines. [Workloads, environment, and reproduction commands](bench/RESULTS.md)

| Workload | Upstream | bio-rs | Ratio |
| --- | ---: | ---: | ---: |
| newick loads, 2,000 leaves | 35.07 ms | 3.38 ms | 10.4× |
| vcfpy Reader, 500 records × 100 samples | 223.5 ms | 59.56 ms | 3.8× |
| LapTrack `predict_dataframe`, 4,573 detections | 1.166 s | 0.1197 s | 9.7× |
| atomium, five queries over 2,000 atoms | 82.27 ms | 16.26 ms | 5.1× |
| python-ihm mmCIF write, 4,000 atoms | 61.12 ms | 40.08 ms | 1.5× |

Compare workloads, outputs, and thread configuration when estimating speed-up in your own program. A dense-array result and an upstream dictionary can answer the same distance queries while having different materialization costs. The November 2026 measurements are labeled as historical in the [benchmark archive](bench/RESULTS.md).

Some tests compare floating-point bit patterns and seeded random state. Others compare structures, text, results and exceptions against upstream. These are checks on stated inputs and versions. For example, the tree kernel tests pair ordering and path sums, and the Fisher tests compare the two-sided decisions and p-values with SciPy. Full derivations and their scope are in [Math and Physics](docs/MATH_AND_PHYSICS.md).

## Build and verify

```bash
cargo test --locked --workspace
python -m pip install -r tests/requirements-parity.txt
python -m pip install ./gpl ./gpl3
python -m pytest -ra tests \
  --ignore=tests/test_dnachisel.py \
  --ignore=tests/test_eon.py \
  --ignore=tests/test_pyvolve.py
```

Run the Python commands after installing the main wheel or running `maturin develop`. Rebuild the extension after editing Rust. CI installs the wheel for Python parity and the README and guide examples, smoke-tests the same wheel on CPython 3.10 with NumPy 1.24, runs Rust tests on 1.85 and stable, and checks math and SVG generation.

To compare OBO parsing on a published ontology, download [Units of Measurement Ontology v2026-10-12](https://github.com/bio-ontology-research-group/unit-ontology/releases/tag/v2026-10-12) as `uo.obo` and run `BIO_RS_OBO=uo.obo python -m pytest -q tests/test_obonet.py`. The release's `uo.obo` SHA-256 is `ade7be5a515551d3d653bda8ad256563df322e83c96b41da4f848e8a470c2846`.

```bash
python scripts/verify_math.py
python scripts/gen_charts.py --check
npm ci --prefix scripts
node scripts/check_math.mjs README.md README.zh-CN.md docs/USAGE.md bench/RESULTS.md \
  docs/MATH_AND_PHYSICS.md docs/MATH_AND_PHYSICS.zh-CN.md
```

Use [the usage guide's parity and fallback checklist](docs/USAGE.md#验证结果与定位回退--check-parity-and-fallback) when reporting a regression. Include the upstream version, Python and NumPy versions, a minimal fixture, and whether the failure requires `install()`.

## License and acknowledgments

Original project code is dual-licensed under [MIT](LICENSE-MIT) or [Apache-2.0](LICENSE-APACHE). The main distribution also contains ports under their upstream permissive terms. See [third-party notices](THIRD_PARTY_NOTICES.md) and [upstream license texts](licenses/). [bio-rs-gpl](gpl/README.md) is GPL-2.0-only and [bio-rs-gpl3](gpl3/README.md) is GPL-3.0-only. See [contributors](CONTRIBUTORS.md) and the upstream projects acknowledged in the notices.
