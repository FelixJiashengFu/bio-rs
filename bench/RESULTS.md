# Benchmark results · 基准结果

`python bench/run_benchmarks.py`, Python 3.13.18, Linux x86-64 cloud VM (4 vCPU), release build, 2026-11-27.
Best of 3 interleaved rounds. Every bio-rs result was checked equal to upstream by the tests in `tests/`.

```
pyliftover convert_coordinate ×200000: upstream 1.0956 s, bio-rs 0.4946 s, 2.2x
pyliftover convert_coordinates (batch) ×200000: upstream 1.2789 s, bio-rs 0.1534 s, 8.3x
pyliftover lift_array ×200000: upstream 1.1270 s, bio-rs 0.0524 s, 21.5x
DendroPy phylogenetic_distance_matrix, 1500 taxa (exact dicts): upstream 8.3702 s, bio-rs 6.2228 s, 1.3x
DendroPy patristic_matrix (new), 1500 taxa: upstream 8.4881 s, bio-rs 0.0140 s, 607.4x
DendroPy SES-MPD, 200 taxa, 3 communities, 1000 replicates: upstream 16.5992 s, bio-rs 0.0806 s, 205.8x
obonet get_sections, 360126 lines: upstream 1.4723 s, bio-rs 0.2729 s, 5.4x
propy3 GetALL, 500 residues (bio-rs-gpl): upstream 2.6856 s, bio-rs 0.0517 s, 51.9x
```

| Benchmark | upstream | bio-rs | speed-up |
|---|---|---|---|
| pyliftover convert_coordinate ×200000 | 1.1 s | 0.495 s | 2.2× |
| pyliftover convert_coordinates (batch) ×200000 | 1.28 s | 0.153 s | 8.3× |
| pyliftover lift_array ×200000 | 1.13 s | 0.0524 s | 21.5× |
| DendroPy phylogenetic_distance_matrix, 1500 taxa (exact dicts) | 8.37 s | 6.22 s | 1.3× |
| DendroPy patristic_matrix (new), 1500 taxa | 8.49 s | 0.014 s | 607.4× |
| DendroPy SES-MPD, 200 taxa, 3 communities, 1000 replicates | 16.6 s | 0.0806 s | 205.8× |
| obonet get_sections, 360126 lines | 1.47 s | 0.273 s | 5.4× |
| propy3 GetALL, 500 residues (bio-rs-gpl) | 2.69 s | 0.0517 s | 51.9× |
