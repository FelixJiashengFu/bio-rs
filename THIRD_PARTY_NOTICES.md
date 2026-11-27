# Third-party notices

bio-rs contains ports of code from the projects below. Each crate's `license` field states the
licence of the code it ports; the original copyright notices are reproduced here.

| Component | Ported from | Copyright | Licence |
|---|---|---|---|
| `br-pyliftover` | pyliftover 0.4.1 (`IntervalTree`, `convert_coordinate`) | © 2013 Konstantin Tretyakov | MIT |
| `br-dendropy`, `bio_rs.dendropy` | DendroPy 5.1.3 (`PhylogeneticDistanceMatrix.compile_from_tree`, `_calculate_standardized_effect_size`) | © 2010–2026 Jeet Sukumaran, Mark T Holder and Matthew Andres Moreno | BSD-3-Clause |
| `br-obonet`, `bio_rs.obonet` | obonet 1.3.0 (`get_sections`, `parse_tag_line`, `tag_line_pattern`) | © 2015–2020 Daniel Himmelstein and contributors | BSD-2-Clause-Patent |
| `br-newick`, `bio_rs.newick` | newick 1.11 (`NewickString`, `loads`, `Node.__init__` fields) | © Robert Forkel and contributors | Apache-2.0 |
| `br-vcfpy`, `bio_rs.vcfpy` | vcfpy 0.14 (`RecordParser._handle_calls`, `parse_field_value`, `Call`) | © 2016 Berlin Institute of Health | MIT |
| `bio_rs.pyvcf` (`python/src/pyvcf.rs`) | PyVCF3 1.0.4 (`Reader._parse_samples`, `_map`, `_Call.__init__`) | © 2011–2012 Population Genetics Technologies Ltd; © 2011 John Dougherty | BSD-3-Clause AND MIT |
| `br-eon`, `bio_rs.eon` | EoN 2.0 (`Gillespie_SIR`, `Gillespie_SIS`, `_ListDict_`) | © 2016 Joel C Miller | MIT |
| `br-pyvolve`, `bio_rs.pyvolve` | Pyvolve 1.1.0 (`Evolver._evolve_branch`, `_generate_prob_from_unif`) | © 2015 Stephanie J. Spielman | BSD-2-Clause |
| `br-modlamp`, `bio_rs.modlamp` | modlAMP 4.3.3 (`_one_autocorr`, `_one_crosscorr`, `_one_arc`, `_charge`, `GlobalDescriptor.isoelectric_point`) | © 2016–2025 ETH Zurich, Switzerland; Alex Müller, Gisela Gabernet, Gisbert Schneider | BSD-3-Clause |
| `br-phenograph`, `bio_rs.phenograph` | PhenoGraph 1.5.7 (`jaccard_kernel`, `calc_jaccard`, `parallel_jaccard_kernel`) | © 2015 Jacob Levine, Columbia University | MIT |
| `br-fisher`, `bio_rs.goatools` (`fisher_pvalues`) | SciPy 1.18 (`fisher_exact` two-sided 2×2 branch, `_binary_search_for_binom_tst`) | © 2001–2002 Enthought, Inc., 2003 SciPy Developers | BSD-3-Clause |
| `bio_rs.goatools` (`python/src/goatools.rs`) | goatools 1.6.9 (`get_terms`, `ClassicAlgorithm.run`, `FisherScipyStats.calc_pvalue`) | © 2010–present H Tang et al. | BSD-2-Clause |
| `br-dnachisel`, `bio_rs.dnachisel` | DNA Chisel 3.2.16 (`MatchTargetCodonUsage.codon_usage_matching_stats`, `compare_frequencies`, `codons_indices_to_locations`, `AvoidHairpins.evaluate`, `UniquifyAllKmers.localized`, `get_kmer_extractor`, `group_nearby_indices`, `group_nearby_segments`) | © 2017 Edinburgh Genome Foundry, University of Edinburgh | MIT |
| `bio_rs.laptrack` (pure Python, `python/bio_rs/laptrack.py`) | LapTrack 0.17.1 (`_get_segment_df`, `LapTrack._get_gap_closing_matrix`, `_get_splitting_merging_candidates`, `_link_gap_split_merge_from_matrix`, `tree_to_dataframe`) | © 2021 Yohsuke T. Fukai | BSD-3-Clause |
| `bio_rs.atomium` (pure Python, `python/bio_rs/atomium.py`) | atomium 1.0.11 (`AtomStructure.atoms_in_sphere`, `Atom.location`) | © 2019 Sam Ireland | MIT |
| `br-ihm`, `bio_rs.ihm` | python-ihm 2.13 (`_write_multiline`, `_LineWriter.write`, `_CifLoopWriter.write`, `CifWriter._repr`; 2.0–2.12 variants of `_repr`) | © 2018–2025 IHM Working Group | MIT |
| `br-nprandom` | NumPy random distributions (`random_bounded_uint64`, `random_standard_exponential`, `random_uniform`, ziggurat tables) | © 2005–2017 NumPy Developers; the ziggurat method is derived from Julia, © 2009–2019 Jeff Bezanson, Stefan Karpinski, Viral B. Shah and contributors | BSD-3-Clause AND MIT |
| `br-core` (`py_sum`, `PySum`) | CPython `sum()` int fast path and float compensation (`Python/bltinmodule.c`) | © Python Software Foundation | PSF-2.0 |
| `br-core` (`numpy_sum`) | NumPy pairwise summation (`pairwise_sum`, `numpy/_core/src/umath/loops_utils.h.src`) | © 2005–2025 NumPy Developers | BSD-3-Clause |
| `bio-rs-gpl` (`gpl/`, separate package) | propy3 2.0.1 (`PseudoAAC`) | © Dongsheng Cao and contributors; maintained by Martin Thoma | GPL-2.0-only |
| `bio-rs-gpl3` (`gpl3/`, separate package) | TreeSwift 1.1 (`Tree.distance_matrix`) | © Niema Moshiri | GPL-3.0-or-later (used as GPL-3.0) |
| `bio-rs-gpl3` (`gpl3/`, separate package) | baltic 1.0.0 (`make_tree`, `Tree._assign_tree_coordinates`) | © Gytis Dudas and contributors | GPL-3.0 |
| `bio-rs-gpl3` (`gpl3/`, separate package) | peptides 0.5.0 (`Peptide.descriptors`, `profile` and the 17 descriptor families) | © Martin Larralde | metadata carries the GPL-3.0 text, classifier says MIT; treated as GPL-3.0 |
| `bio-rs-gpl3` (`gpl3/`, separate package) | toytree 3.0 (`ToyTree._update`) | © Deren Eaton / eaton-lab | metadata GPLv3, LICENSE.txt BSD-3-Clause; treated as GPL-3.0 |

The upstream licence files are reproduced in full in [`licenses/`](licenses/) (and, for the GPL
packages, in `gpl/LICENSE-propy3`, `gpl3/LICENSE-TreeSwift`, `gpl3/LICENSE-toytree`,
`gpl3/LICENSE-peptides` and `gpl3/LICENSE-baltic`).

Test data: `tests/data/hg17ToHg18.over.chain.gz` and `tests/data/mds42.to.mg1655.liftOver` are the
test files distributed with pyliftover (UCSC liftOver chain data, freely redistributable).

The full text of the Apache-2.0 licence is in `LICENSE-APACHE`; MIT in `LICENSE-MIT`; GPL-2.0 in
`gpl/LICENSE`; GPL-3.0 in `gpl3/LICENSE`.
BSD-3-Clause terms: redistribution and use in source and binary forms, with or without
modification, are permitted provided that (1) redistributions of source code retain the copyright
notice, this list of conditions and the disclaimer; (2) redistributions in binary form reproduce
them in the documentation; (3) neither the name of the copyright holder nor the names of its
contributors may be used to endorse or promote derived products without specific prior written
permission. BSD-2-Clause-Patent adds to the BSD-2-Clause terms an express patent licence from each
contributor. THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND.
