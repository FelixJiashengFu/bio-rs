# Benchmark results · 基准结果

`python bench/run_benchmarks.py`, Python 3.13.18, NumPy 2.5.5, Linux x86-64 cloud VM (4 vCPU), release build, 2026-11-27.
Best of 3 interleaved rounds. Every bio-rs result was checked equal to upstream by the tests in `tests/`.
The EoN, PyVCF3, Pyvolve, modlAMP, PhenoGraph, GOATOOLS, SigProfilerMatrixGenerator, DNA Chisel, LapTrack, atomium, python-ihm, peptides and baltic rows were added later with `bench_eon` / `bench_pyvcf` / `bench_pyvolve` / `bench_modlamp` / `bench_phenograph` / `bench_goatools` / `bench_sigprofiler` / `bench_dnachisel` / `bench_laptrack` / `bench_atomium` / `bench_ihm` / `bench_gpl3` alone on the same machine (PhenoGraph, GOATOOLS and SigProfilerMatrixGenerator in a separate venv with scikit-learn 1.9, igraph 1.0, leidenalg 0.12, goatools 1.6.9, SciPy 1.18.1, SigProfilerMatrixGenerator 1.6.0, pandas 3.1.1, DNA Chisel 3.2.16, LapTrack 0.17.1 with pandas 3 and NetworkX in a fourth venv, atomium 1.0.11 and python-ihm 2.13 with NumPy 1.26.4 and SciPy 1.17.1 in a fifth; GOATOOLS on a synthetic GO-like DAG and SigProfilerMatrixGenerator on a synthetic three-chromosome genome, since the real ontology and genomes could not be downloaded here; atomium on random C-alpha positions at 0.1 atoms per cubic angstrom, the density of a protein, timing five `nearby_atoms` calls, and python-ihm on a synthetic model of 40,000 atoms in 10 asymmetric units, with the model's own atom generator inside the time). modlAMP's own correlation and arc methods use joblib on all 4 cores; its worker pool is started before timing.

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
