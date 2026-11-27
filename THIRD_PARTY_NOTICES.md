# Third-party notices

bio-rs contains ports of code from the projects below. Each crate's `license` field states the
licence of the code it ports; the original copyright notices are reproduced here.

| Component | Ported from | Copyright | Licence |
|---|---|---|---|
| `br-pyliftover` | pyliftover 0.4.1 (`IntervalTree`, `convert_coordinate`) | © 2013 Konstantin Tretyakov | MIT |
| `br-dendropy`, `bio_rs.dendropy` | DendroPy 5.1.3 (`PhylogeneticDistanceMatrix.compile_from_tree`, `_calculate_standardized_effect_size`) | © 2010–2015 Jeet Sukumaran and Mark T. Holder | BSD-3-Clause |
| `br-obonet`, `bio_rs.obonet` | obonet 1.1 (`get_sections`, `parse_tag_line`, `tag_line_pattern`) | © Daniel Himmelstein and contributors | BSD-2-Clause-Patent |
| `br-core` | CPython `sum()` float compensation (`Python/bltinmodule.c`) | © Python Software Foundation | PSF-2.0 |
| `bio-rs-gpl` (`gpl/`, separate package) | propy3 2.0.1 (`PseudoAAC`) | © Dongsheng Cao and contributors; maintained by Martin Thoma | GPL-2.0-only |

Test data: `tests/data/hg17ToHg18.over.chain.gz` and `tests/data/mds42.to.mg1655.liftOver` are the
test files distributed with pyliftover (UCSC liftOver chain data, freely redistributable).

The full text of the Apache-2.0 licence is in `LICENSE-APACHE`; MIT in `LICENSE-MIT`.
BSD-3-Clause terms: redistribution and use in source and binary forms, with or without
modification, are permitted provided that (1) redistributions of source code retain the copyright
notice, this list of conditions and the disclaimer; (2) redistributions in binary form reproduce
them in the documentation; (3) neither the name of the copyright holder nor the names of its
contributors may be used to endorse or promote derived products without specific prior written
permission. BSD-2-Clause-Patent adds to the BSD-2-Clause terms an express patent licence from each
contributor. THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND.
