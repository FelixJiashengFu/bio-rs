# bio-rs-gpl3

Adapters that speed up GPL-3.0 biology libraries, on top of the generic (MIT/Apache-2.0) Rust
kernels in [bio-rs](../README.md). Pure Python, licensed **GPL-3.0-only**; the main `bio-rs` wheel
stays permissively licensed and never imports this package.

为 GPL-3.0 许可的生物学库提供加速适配层，纯 Python，许可 **GPL-3.0-only**；主 `bio-rs` wheel 保持宽松许可，
不会导入本包。

```bash
pip install -e gpl3
```

```python
from bio_rs_gpl3 import toytree, treeswift
toytree.install()                      # linear-time ToyTree._update, identical trees
treeswift.install()                    # Tree.distance_matrix built in Rust, identical dicts
leaves, D = treeswift.distance_matrix_array(tree)   # NumPy matrix, same numbers
```

| Upstream | What | Speed-up |
|---|---|---|
| toytree 3.0.11 | `toytree.tree(newick)`, 20,000 tips | about 128× |
| TreeSwift 1.1.51 | `distance_matrix()`, 2,000 leaves | 2.3× (dict) / 43× (array) |

toytree's package metadata says GPLv3 while its LICENSE.txt is BSD-3-Clause; this package follows
the stricter reading.
