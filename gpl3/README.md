# bio-rs-gpl3

Adapters that speed up GPL-3.0 biology libraries, on top of the generic, permissively licensed
Rust kernels in [bio-rs](../README.md). Pure Python, licensed **GPL-3.0-only**; the main `bio-rs` wheel
stays permissively licensed and never imports this package.

为 GPL-3.0 许可的生物学库提供加速适配层，纯 Python，许可 **GPL-3.0-only**；主 `bio-rs` wheel 保持宽松许可，
不会导入本包。

```bash
pip install -e gpl3
```

```python
from bio_rs_gpl3 import baltic, peptides, toytree, treeswift
baltic.install()                       # linear-time make_tree and tree layout, identical trees
peptides.install()                     # Peptide.descriptors() and its 17 families via Rust, identical values
toytree.install()                      # linear-time ToyTree._update, identical trees
treeswift.install()                    # Tree.distance_matrix built in Rust, identical dicts
leaves, D = treeswift.distance_matrix_array(tree)   # NumPy matrix, same numbers
```

| Upstream | What | Speed-up |
|---|---|---|
| baltic 1.0.0 | `make_tree` / `sort_branches`, 20,000 tips | 6× / 9× |
| peptides 0.5.0 | `Peptide.descriptors()`, 300 aa | about 40× |
| toytree 3.0.11 | `toytree.tree(newick)`, 20,000 tips | about 128× |
| TreeSwift 1.1.51 | `distance_matrix()`, 2,000 leaves | 2.3× (dict) / 43× (array) |

toytree's package metadata says GPLv3 while its LICENSE.txt is BSD-3-Clause, and peptides'
metadata carries the GPL-3.0 text while its classifier says MIT; this package follows the stricter
reading in both cases. toytree 的元数据写 GPLv3、LICENSE.txt 却是 BSD-3；peptides 元数据里是 GPL-3.0
全文、分类标签却写 MIT。两者都按更严格的 GPL-3.0 处理。
