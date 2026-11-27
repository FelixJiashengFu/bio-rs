//! Hot loops of DNA Chisel 3.2 (© 2017 Edinburgh Genome Foundry, University of Edinburgh, MIT):
//! `MatchTargetCodonUsage.codon_usage_matching_stats` / `compare_frequencies`,
//! `group_nearby_indices`, and the scan of `AvoidHairpins.evaluate`.
//!
//! Every float is produced by the same operations, in the same order, as the Python code.

/// The codon tables of one `MatchTargetCodonUsage`, flattened.
///
/// * `codons[t]` is the `t`-th codon of `codons_translations` (dict order), `aa_of[t]` the
///   position of its amino acid among the keys of `codon_usage_table`;
/// * `table[a]` lists, in the order of `codon_usage_table[aa]`, each codon's index `t` and its
///   frequency in the table (`usize::MAX` for a codon that does not translate to `aa`).
pub struct CodonTables {
    pub codons: Vec<Vec<u8>>,
    pub aa_of: Vec<usize>,
    pub table: Vec<Vec<(usize, f64)>>,
}

/// `(score, any_term, nonoptimal_codon_indices)` of `codon_usage_matching_stats`, or `None` if
/// a codon of `seq` is not in the table or an amino acid of `seq` lists a codon it does not own
/// (upstream raises `KeyError` in both cases). `any_term` is false when
/// no term was subtracted, in which case upstream's score is still the integer `0`.
pub fn codon_usage_stats(seq: &[u8], t: &CodonTables) -> Option<(f64, bool, Vec<i64>)> {
    let nt = t.codons.len();
    // codon -> t, through a 3-byte key (codons are compared as exact strings upstream)
    let mut lookup: std::collections::HashMap<&[u8], usize> = std::collections::HashMap::with_capacity(nt);
    for (i, c) in t.codons.iter().enumerate() {
        lookup.entry(c.as_slice()).or_insert(i);
    }
    let fast: Option<Vec<u16>> = if t.codons.iter().all(|c| c.len() == 3 && c.iter().all(|b| b"ACGT".contains(b))) {
        let mut tab = vec![u16::MAX; 64];
        let code = |b: u8| match b {
            b'A' => 0,
            b'C' => 1,
            b'G' => 2,
            _ => 3,
        };
        for (i, c) in t.codons.iter().enumerate() {
            let k = code(c[0]) * 16 + code(c[1]) * 4 + code(c[2]);
            if tab[k] == u16::MAX {
                tab[k] = i as u16;
            }
        }
        Some(tab)
    } else {
        None
    };
    let n = seq.len() / 3;
    let mut which = Vec::with_capacity(n);
    for i in 0..n {
        let c = &seq[3 * i..3 * i + 3];
        let idx = match &fast {
            Some(tab) if c.iter().all(|b| b"ACGT".contains(b)) => {
                let code = |b: u8| match b {
                    b'A' => 0usize,
                    b'C' => 1,
                    b'G' => 2,
                    _ => 3,
                };
                let v = tab[code(c[0]) * 16 + code(c[1]) * 4 + code(c[2])];
                if v == u16::MAX {
                    return None;
                }
                v as usize
            }
            _ => *lookup.get(c)?,
        };
        which.push(idx as u32);
    }
    // codons_positions, in sequence order per codon
    let mut count = vec![0usize; nt];
    for &w in &which {
        count[w as usize] += 1;
    }
    let mut start = vec![0usize; nt + 1];
    for i in 0..nt {
        start[i + 1] = start[i] + count[i];
    }
    let mut pos = vec![0i64; which.len()];
    let mut fill = start.clone();
    for (i, &w) in which.iter().enumerate() {
        pos[fill[w as usize]] = i as i64;
        fill[w as usize] += 1;
    }
    // totals per amino acid (all codons of the aa, as upstream sums them)
    let mut total = vec![0usize; t.table.len()];
    for i in 0..nt {
        total[t.aa_of[i]] += count[i];
    }
    let mut score = 0.0f64;
    let mut any = false;
    let mut nonopt = Vec::new();
    for (&aa_total, row) in total.iter().zip(&t.table) {
        if aa_total == 0 {
            continue; // filtered out of the comparisons
        }
        let denom = aa_total.max(1) as f64;
        let tot = aa_total as f64;
        for &(ti, table_freq) in row {
            if ti >= nt {
                return None; // a codon this amino acid does not own (upstream: KeyError)
            }
            let seq_freq = 1.0 * count[ti] as f64 / denom;
            let diff = seq_freq - table_freq;
            score -= tot * diff.abs();
            any = true;
            if seq_freq > table_freq {
                nonopt.extend_from_slice(&pos[start[ti]..start[ti + 1]]);
            }
        }
    }
    Some((score, any, nonopt))
}

/// Start offsets of the groups of `group_nearby_indices(sorted, max_group_spread=spread)`
/// (`sorted` ascending; each group ends where the next starts or at the end).
pub fn group_spread(sorted: &[i64], spread: i64) -> Vec<usize> {
    let mut out = Vec::new();
    if sorted.is_empty() {
        return out;
    }
    out.push(0);
    let mut first = sorted[0];
    for (i, &v) in sorted.iter().enumerate().skip(1) {
        if v - first >= spread {
            out.push(i);
            first = v;
        }
    }
    out
}

/// Python's resolution of a slice bound `v` on a sequence of length `n`.
fn bound(v: i64, n: i64) -> i64 {
    if v < 0 {
        (n + v).max(0)
    } else {
        v.min(n)
    }
}

fn find(hay: &[u8], needle: &[u8]) -> Option<usize> {
    if needle.is_empty() {
        return Some(0);
    }
    if needle.len() > hay.len() {
        return None;
    }
    let first = needle[0];
    (0..=hay.len() - needle.len()).find(|&j| hay[j] == first && &hay[j..j + needle.len()] == needle)
}

/// The hairpins of `AvoidHairpins.evaluate` as `(i, i + window - index - 1)` pairs:
///
/// ```python
/// for i in range(len(sequence) - stem):
///     word = sequence[i : i + stem]
///     rest = reverse[-(i + window) : -(i + stem)]
///     if word in rest:
///         locations.append((i, i + window - rest.index(word) - 1))
/// ```
pub fn hairpins(seq: &[u8], rev: &[u8], stem: i64, window: i64) -> Vec<(i64, i64)> {
    let (n, nr) = (seq.len() as i64, rev.len() as i64);
    let mut out = Vec::new();
    for i in 0..(n - stem).max(0) {
        let (ws, we) = (bound(i, n), bound(i + stem, n));
        let word = if ws < we { &seq[ws as usize..we as usize] } else { &seq[0..0] };
        let (rs, re) = (bound(-(i + window), nr), bound(-(i + stem), nr));
        let rest = if rs < re { &rev[rs as usize..re as usize] } else { &rev[0..0] };
        if let Some(index) = find(rest, word) {
            out.push((i, i + window - index as i64 - 1));
        }
    }
    out
}

/// Groups of `group_nearby_segments(segments, max_start_spread=spread)` for segments sorted by
/// start, each as `(first segment's start, last segment's end)`.
pub fn group_segments(segs: &[(i64, i64)], spread: i64) -> Vec<(i64, i64)> {
    let mut out: Vec<(i64, i64)> = Vec::new();
    let mut first = 0;
    for &(s, e) in segs {
        match out.last_mut() {
            Some(last) if s - first < spread => last.1 = e,
            _ => {
                out.push((s, e));
                first = s;
            }
        }
    }
    out
}

/// UniquifyAllKmers' `extract_kmer(i)`: `min(sequence[i:i+k], rev[L-i-k:L-i])` with
/// `L = len(sequence)`, or `sequence[i:i+k]` without a reverse complement (Python slicing).
pub fn kmer<'a>(seq: &'a [u8], rev: Option<&'a [u8]>, k: i64, i: i64) -> &'a [u8] {
    let slice = |s: &'a [u8], a: i64, b: i64| {
        let n = s.len() as i64;
        let (a, b) = (bound(a, n), bound(b, n));
        if a < b { &s[a as usize..b as usize] } else { &s[0..0] }
    };
    let sub = slice(seq, i, i + k);
    match rev {
        None => sub,
        Some(r) => {
            let l = seq.len() as i64;
            let rc = slice(r, l - i - k, l - i);
            if rc < sub { rc } else { sub }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn groups() {
        assert_eq!(group_spread(&[0, 3, 6, 7, 8, 20], 3), vec![0, 1, 2, 5]);
        assert_eq!(group_spread(&[5, 5, 5], 1), vec![0]);
        assert_eq!(group_spread(&[5, 5, 6], 0), vec![0, 1, 2]);
        assert!(group_spread(&[], 3).is_empty());
    }

    #[test]
    fn slicing_like_python() {
        // "ACGTACGT": reverse complement is the same string; python gives these by hand
        let s = b"AAAACCCCGGGGTTTT";
        let r = b"AAAACCCCGGGGTTTT";
        let hits = hairpins(s, r, 4, 10);
        // i=0: word AAAA, rest = r[-10:-4] = "CCGGGG" -> none; ...
        let naive: Vec<(i64, i64)> = (0..12)
            .filter_map(|i: i64| {
                let word = &s[i as usize..i as usize + 4];
                let a = (16 - (i + 10)).max(0) as usize;
                let b = (16 - (i + 4)) as usize;
                let rest = if a < b { &r[a..b] } else { &r[0..0] };
                find(rest, word).map(|j| (i, i + 10 - j as i64 - 1))
            })
            .collect();
        assert_eq!(hits, naive);
        assert_eq!(hairpins(b"ACGT", b"ACGT", 0, 2)[0], (0, 1)); // empty stem: '' in '' is True
    }

    #[test]
    fn segments_and_kmers() {
        assert_eq!(group_segments(&[(0, 30), (5, 25), (10, 40), (19, 50), (20, 60)], 10), vec![(0, 25), (10, 50), (20, 60)]);
        assert!(group_segments(&[], 10).is_empty());
        let (s, r) = (b"AACGTT".as_slice(), b"AACGTT".as_slice());
        assert_eq!(kmer(s, Some(r), 3, 0), b"AAC");
        assert_eq!(kmer(s, Some(r), 3, 3), b"AAC"); // GTT vs its reverse complement AAC
        assert_eq!(kmer(s, None, 3, 3), b"GTT");
        assert_eq!(kmer(s, Some(r), 3, 5), b"T".as_slice().min(b"".as_slice()));
        assert_eq!(kmer(s, Some(r), 3, -2), b"".as_slice()); // s[-2:1] = "" and r[5:8] = "T"
    }

    #[test]
    fn codon_stats_small() {
        // table: K: AAA 0.7, AAG 0.3; M: ATG 1.0
        let t = CodonTables {
            codons: vec![b"AAA".to_vec(), b"AAG".to_vec(), b"ATG".to_vec()],
            aa_of: vec![0, 0, 1],
            table: vec![vec![(0, 0.7), (1, 0.3)], vec![(2, 1.0)]],
        };
        let (score, any, idx) = codon_usage_stats(b"AAAAAGAAAATG", &t).unwrap();
        // K: total 3, AAA 2/3 vs .7, AAG 1/3 vs .3 ; M: 1/1 vs 1
        let want = 0.0 - 3.0 * (2.0f64 / 3.0 - 0.7).abs() - 3.0 * (1.0f64 / 3.0 - 0.3).abs() - 1.0 * (1.0f64 - 1.0).abs();
        assert!(any);
        assert_eq!(score.to_bits(), want.to_bits());
        assert_eq!(idx, vec![1]);
        assert!(codon_usage_stats(b"AAN", &t).is_none());
    }
}
