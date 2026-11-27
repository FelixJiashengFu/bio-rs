# bio-rs-gpl

Adapters that speed up GPL-licensed biology libraries with the generic (MIT/Apache-2.0) Rust kernels
in [bio-rs](../README.md). This package is pure Python and is licensed **GPL-2.0-only**, the licence of
the upstream code it adapts; the main `bio-rs` wheel stays permissively licensed and never imports it.

为 GPL 许可的生物学库提供 Rust 加速适配层，本包为纯 Python，许可 **GPL-2.0-only**（与上游一致）；
主 `bio-rs` wheel 保持宽松许可，不会导入本包。

```bash
pip install -e gpl
```

```python
from bio_rs_gpl import propy
propy.install()   # PseAAC / APseAAC / sequence-order correlation factors, identical results
```

| Upstream | What | Speed-up |
|---|---|---|
| propy3 2.0.1 (GPL-2.0-only) | `GetALL` on a 500-residue protein | about 52× |
