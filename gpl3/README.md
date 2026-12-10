# bio-rs-gpl3

Adapters that speed up GPL-3.0 biology libraries, on top of the generic, permissively licensed
Rust kernels in [bio-rs](../README.md). Pure Python, licensed **GPL-3.0-only**; the main `bio-rs` wheel
stays permissively licensed and never imports this package.

为 GPL-3.0 许可的生物学库提供加速适配层，纯 Python，许可 **GPL-3.0-only**；主 `bio-rs` wheel 保持宽松许可，
不会导入本包。

```bash
python -m pip install ./gpl3 baltic peptides toytree treeswift
```

```python
import treeswift as upstream
from bio_rs_gpl3 import treeswift

tree = upstream.read_tree_newick("(A:1,B:2);")
leaves, distances = treeswift.distance_matrix_array(tree)
assert distances[0, 1] == 3.0
```

Run the installation command from the repository root after [installing the main wheel](../README.md#install-from-source). Each adapter exposes `install()` and `uninstall()`. The direct TreeSwift API above needs neither. See the [usage guide](../docs/USAGE.md), [tested versions](../README.md#libraries-at-a-glance), and [benchmark archive](../bench/RESULTS.md).

toytree's package metadata says GPLv3 while its LICENSE.txt is BSD-3-Clause, and peptides'
metadata carries the GPL-3.0 text while its classifier says MIT; this package follows the stricter
reading in both cases. toytree 的元数据写 GPLv3、LICENSE.txt 却是 BSD-3；peptides 元数据里是 GPL-3.0
全文、分类标签却写 MIT。两者都按更严格的 GPL-3.0 处理。
