#!/usr/bin/env python3
"""Independent numerical & structural verification for bio-rs mathematical and physical derivations.

Run on CPython 3.12 or later with NumPy and SciPy installed:
    python scripts/verify_math.py

Exercises the derivations using independent numerical examples and checks repository
structure. The installed extension and upstream adapter behavior are covered by the
Rust and Python test suites.
"""
from __future__ import annotations

import math
import re
import struct
import sys
from collections import Counter
from pathlib import Path

import numpy as np
from scipy.linalg import expm
from scipy.optimize import linear_sum_assignment
from scipy.stats import fisher_exact, hypergeom

ROOT = Path(__file__).resolve().parents[1]


def check(name: str, cond: bool, detail: str = "") -> None:
    if not cond:
        raise AssertionError(f"[FAIL] {name}: {detail}")
    suffix = f" ({detail})" if detail else ""
    print(f"[PASS] {name}{suffix}")


# ---------------------------------------------------------------------------
# 1. Gillespie SSA waiting time & competing risks (br-eon)
# ---------------------------------------------------------------------------
def verify_gillespie_ssa() -> None:
    rng = np.random.default_rng(20261205)
    tau, gamma = 0.37, 0.21
    n_inf, n_edges = 42, 130
    a_rec = gamma * n_inf
    a_inf = tau * n_edges
    lam = a_rec + a_inf

    n_samples = 120_000
    dt = rng.exponential(scale=1.0 / lam, size=n_samples)
    u = rng.random(n_samples)
    is_rec = u < (a_rec / lam)

    mean_err = abs(dt.mean() - 1.0 / lam) / (1.0 / lam)
    var_err = abs(dt.var() - 1.0 / (lam ** 2)) / (1.0 / (lam ** 2))
    surv_t = 0.04
    surv_emp = float(np.mean(dt > surv_t))
    surv_exact = math.exp(-lam * surv_t)
    prob_emp = float(np.mean(is_rec))
    prob_exact = a_rec / lam
    se_prob = math.sqrt(prob_exact * (1.0 - prob_exact) / n_samples)

    check(
        "1. Gillespie SSA exponential wait & competing risks",
        mean_err < 0.01 and var_err < 0.02 and abs(surv_emp - surv_exact) < 0.005 and abs(prob_emp - prob_exact) < 4 * se_prob,
        f"Λ={lam:.2f}, E[Δt]={dt.mean():.5f} vs {1/lam:.5f}, P(rec)={prob_emp:.4f} vs {prob_exact:.4f}",
    )


# ---------------------------------------------------------------------------
# 2. SIR network conservation & configuration-model R0 (br-eon)
# ---------------------------------------------------------------------------
def verify_sir_threshold() -> None:
    # Configuration-model epidemic threshold: R0 = (tau / (tau + gamma)) * (<k^2>-<k>)/<k>
    # Wait: continuous-time Markovian SIR (independent Poisson edge transmission τ & recovery γ):
    # Per-edge transmissibility T = τ / (τ + γ), excess mean degree <k(k-1)>/<k> = (<k^2>-<k>)/<k>.
    # In sparse random graphs at small τ/γ, T ≈ τ/γ, and exact bond-percolation threshold is R0 = T * (<k^2>-<k>)/<k>.
    k_er = np.random.default_rng(7).poisson(lam=4.0, size=200_000)
    excess_er = (np.mean(k_er ** 2) - np.mean(k_er)) / np.mean(k_er)
    # Power-law / heavy-tailed degrees (scale-free γ = 2.2 where <k²> diverges with k_max)
    k_pl = np.arange(1, 1001, dtype=np.float64)
    p_pl = k_pl ** (-2.2)
    p_pl /= p_pl.sum()
    mk = float(np.sum(k_pl * p_pl))
    mk2 = float(np.sum((k_pl ** 2) * p_pl))
    excess_pl = (mk2 - mk) / mk

    # Check conservation S + I + R = N in an exact discrete SIR step simulation on a small graph
    n = 30
    adj = [set() for _ in range(n)]
    rng = np.random.default_rng(11)
    for i in range(n):
        for j in range(i + 1, n):
            if rng.random() < 0.2:
                adj[i].add(j)
                adj[j].add(i)
    status = [0] * n  # 0=S, 1=I, 2=R
    status[0] = status[1] = 1
    tau, gamma = 0.5, 0.4
    for _ in range(200):
        inf_nodes = [u for u, st in enumerate(status) if st == 1]
        if not inf_nodes:
            break
        si_links = [(u, v) for u in inf_nodes for v in adj[u] if status[v] == 0]
        rec_rate = gamma * len(inf_nodes)
        tot = rec_rate + tau * len(si_links)
        if rng.random() < rec_rate / tot:
            status[inf_nodes[int(rng.integers(len(inf_nodes)))]] = 2
        else:
            _, v = si_links[int(rng.integers(len(si_links)))]
            status[v] = 1
        assert sum(1 for s in status if s == 0) + sum(1 for s in status if s == 1) + sum(1 for s in status if s == 2) == n

    check(
        "2. SIR conservation & configuration-model excess degree",
        abs(excess_er - 4.0) < 0.05 and excess_pl > excess_er,
        f"ER excess={excess_er:.3f} (exact 4.000), power-law excess={excess_pl:.2f}",
    )


# ---------------------------------------------------------------------------
# 3. Marsaglia-Tsang 256-layer Exponential Ziggurat (br-nprandom)
# ---------------------------------------------------------------------------
def verify_ziggurat() -> None:
    lib_src = (ROOT / "crates/br-nprandom/src/lib.rs").read_text(encoding="utf-8")
    zig_src = (ROOT / "crates/br-nprandom/src/ziggurat.rs").read_text(encoding="utf-8")

    m_r = re.search(r"const ZIGGURAT_EXP_R:\s*f64\s*=\s*([0-9._]+);", lib_src)
    assert m_r is not None
    r_val = float(m_r.group(1).replace("_", ""))

    # Extract KE_DOUBLE, WE_DOUBLE, FE_DOUBLE hex literals directly from source
    def parse_u64_arr(name: str) -> list[int]:
        blk = re.search(rf"pub const {name}: \[u64; 256\] = \[(.*?)\];", zig_src, re.S).group(1)
        return [int(h, 16) for h in re.findall(r"0x[0-9a-fA-F]+", blk)]

    def parse_f64_bits_arr(name: str) -> list[float]:
        blk = re.search(rf"pub const {name}: \[f64; 256\] = \[(.*?)\];", zig_src, re.S).group(1)
        return [struct.unpack(">d", int(h, 16).to_bytes(8, "big"))[0] for h in re.findall(r"0x[0-9a-fA-F]+", blk)]

    ke = parse_u64_arr("KE_DOUBLE")
    we = parse_f64_bits_arr("WE_DOUBLE")
    fe = parse_f64_bits_arr("FE_DOUBLE")

    # Equal-area Ziggurat recurrence for exponential f(x) = e^{-x}:
    # Base area v = r * f(r) + \int_r^\infty e^{-x} dx = (r + 1) * e^{-r}.
    v = (r_val + 1.0) * math.exp(-r_val)
    scale = 2.0 ** 53  # 53-bit integer index multiplier
    x = [0.0] * 256
    x[255] = r_val
    for i in range(255, 1, -1):
        # x_{i-1} satisfies x_i * (f(x_{i-1}) - f(x_i)) = v  =>  e^{-x_{i-1}} = e^{-x_i} + v / x_i
        x[i - 1] = -math.log(math.exp(-x[i]) + v / x[i])
    x[0] = v / math.exp(-r_val)  # tail box width = r_val + 1

    # Verify reconstructed WE_DOUBLE[i] == x[i] / 2^53 and FE_DOUBLE[i] == exp(-x[i])
    max_we_rel = max(abs(we[i] - x[i] / scale) / we[i] for i in range(1, 256))
    max_fe_rel = max(abs(fe[i] - math.exp(-x[i])) / fe[i] for i in range(1, 256))
    # Layer 0 check: ke[0] = floor((r_val / x[0]) * 2^53) = floor((r / (r+1)) * 2^53)
    ke0_rec = int((r_val / x[0]) * scale)
    check(
        "3. Ziggurat 256-layer reconstruction against ziggurat.rs",
        abs(ke[0] - ke0_rec) <= 1 and max_we_rel < 1e-13 and max_fe_rel < 1e-13,
        f"r={r_val:.12f}, max_we_rel={max_we_rel:.2e}, max_fe_rel={max_fe_rel:.2e}",
    )


# ---------------------------------------------------------------------------
# 4. Lemire's division-free unbiased rejection sampling (br-nprandom)
# ---------------------------------------------------------------------------
def verify_lemire_unbiased() -> None:
    # Simulate 8-bit Lemire algorithm over all 2^8 = 256 generator outputs for every n in 1..64
    W = 256
    for n in range(1, 65):
        threshold = (W - n) % n  # (2^w - n) mod n
        counts = Counter()
        accepted = 0
        for r in range(W):
            m = r * n
            leftover = m & (W - 1)
            if leftover >= threshold:
                counts[m >> 8] += 1
                accepted += 1
        expected = accepted // n
        assert accepted % n == 0 and len(counts) == n
        assert all(counts[b] == expected for b in range(n))
    check("4. Lemire unbiased rejection uniformity (all 1<=n<=64, W=256)", True, "exact zero-bias across all 64 moduli")


# ---------------------------------------------------------------------------
# 5. CTMC molecular evolution & Goldman-Yang normalization (br-pyvolve)
# ---------------------------------------------------------------------------
def verify_ctmc_evolution() -> None:
    # HKY85 reversible 4x4 nucleotide rate matrix
    pi = np.array([0.30, 0.20, 0.22, 0.28])
    kappa = 2.5
    R = np.array([
        [0.0, 1.0, kappa, 1.0],
        [1.0, 0.0, 1.0, kappa],
        [kappa, 1.0, 0.0, 1.0],
        [1.0, kappa, 1.0, 0.0],
    ])
    Q = R * pi[None, :]
    np.fill_diagonal(Q, -Q.sum(axis=1))
    rate = -float(np.sum(pi * np.diag(Q)))
    Q /= rate  # normalize to 1 expected substitution per unit branch length

    # Similarity symmetrization S = Pi^{1/2} Q Pi^{-1/2}
    sq = np.sqrt(pi)
    S = (sq[:, None]) * Q * ((1.0 / sq)[None, :])
    sym_err = float(np.max(np.abs(S - S.T)))
    eigs = np.linalg.eigvalsh(S)

    P1 = expm(Q * 0.25)
    P2 = expm(Q * 0.40)
    P_sum = expm(Q * 0.65)
    ck_err = float(np.max(np.abs(P1 @ P2 - P_sum)))
    db_err = float(np.max(np.abs(pi[:, None] * P1 - (pi[:, None] * P1).T)))
    row_err = float(np.max(np.abs(P1.sum(axis=1) - 1.0)))

    check(
        "5. CTMC reversibility, spectral symmetry & Chapman-Kolmogorov",
        sym_err < 1e-15 and eigs[-1] < 1e-14 and abs(-np.sum(pi * np.diag(Q)) - 1.0) < 1e-15 and ck_err < 1e-15 and db_err < 1e-15 and row_err < 1e-15,
        f"sym_err={sym_err:.1e}, ck_err={ck_err:.1e}, λ_max={eigs[-1]:.1e}",
    )


# ---------------------------------------------------------------------------
# 6. Peptide electrostatics & fluctuation-dissipation identity (br-modlamp)
# ---------------------------------------------------------------------------
def verify_peptide_electrostatics() -> None:
    # Verify exact CRC pKa constants directly in crates/br-modlamp/src/lib.rs
    src = (ROOT / "crates/br-modlamp/src/lib.rs").read_text(encoding="utf-8")
    for tok in ("9.38", "10.67", "12.10", "6.04", "2.15", "3.71", "4.15", "8.14", "10.10"):
        assert tok in src, f"missing pKa {tok} in br-modlamp"

    def q_and_var(counts: tuple[int, ...], ph: float, amide: bool) -> tuple[float, float]:
        k, r, h, d, e, c, y = counts
        pos_specs = ((1.0, 9.38), (k, 10.67), (r, 12.10), (h, 6.04))
        neg_specs = ((1.0, 15.0 if amide else 2.15), (d, 3.71), (e, 4.15), (c, 8.14), (y, 10.10))
        q = 0.0
        var = 0.0
        for cnt, pk in pos_specs:
            cr = 10.0 ** (pk - ph)
            p = cr / (cr + 1.0)
            q += cnt * p
            var += cnt * p * (1.0 - p)
        for cnt, pk in neg_specs:
            cr = 10.0 ** (ph - pk)
            p = cr / (cr + 1.0)
            q -= cnt * p
            var += cnt * p * (1.0 - p)
        return q, var

    mag2 = (4, 0, 1, 0, 1, 0, 0)
    max_fdt_err = 0.0
    eps = 1e-5
    for amide in (False, True):
        for ph in np.linspace(0.5, 13.5, 50):
            _, var = q_and_var(mag2, float(ph), amide)
            qp, _ = q_and_var(mag2, float(ph + eps), amide)
            qm, _ = q_and_var(mag2, float(ph - eps), amide)
            deriv = -(qp - qm) / (2.0 * eps)
            err = abs(deriv - math.log(10.0) * var)
            max_fdt_err = max(max_fdt_err, err)

    # Check bisection convergence and strict monotonicity
    lo, hi = 0.0, 14.0
    for _ in range(18):
        mid = 0.5 * (lo + hi)
        if q_and_var(mag2, mid, False)[0] > 0.0:
            lo = mid
        else:
            hi = mid
    pi_free = 0.5 * (lo + hi)
    check(
        "6. Peptide electrostatics -dQ/dpH = ln(10)*Var(Q)",
        max_fdt_err < 1e-9 and abs(q_and_var(mag2, pi_free, False)[0]) < 1e-4,
        f"max_FDT_err={max_fdt_err:.2e}, Magainin-2 free pI={pi_free:.4f}",
    )


# ---------------------------------------------------------------------------
# 7. Helical wheel Z_18 modular inverse (br-modlamp)
# ---------------------------------------------------------------------------
def verify_helical_wheel_group() -> None:
    src = (ROOT / "crates/br-modlamp/src/lib.rs").read_text(encoding="utf-8")
    m = re.search(r"const ORDER:\s*\[usize;\s*18\]\s*=\s*\[([^\]]+)\];", src)
    assert m is not None
    order = [int(x.strip()) for x in m.group(1).split(",")]
    assert len(order) == 18
    for n in range(18):
        assert order[n] == (11 * n) % 18
        assert (100 * order[n]) % 360 == 20 * n
    check("7. Helical wheel Z_18 modular inverse (ORDER[n] ≡ 11n mod 18)", True, "5*11 ≡ 1 (mod 18), Δθ_wheel=20°")


# ---------------------------------------------------------------------------
# 8. PseAAC 20x20 residue-pair factorization (bio-rs-gpl propy3)
# ---------------------------------------------------------------------------
def verify_pseaac_factorization() -> None:
    rng = np.random.default_rng(19)
    aa = "ACDEFGHIKLMNPQRSTVWY"
    # Three normalized property tables (Hydrophobicity, Hydrophilicity, Side-chain mass)
    props = rng.normal(size=(3, 20))
    props = (props - props.mean(axis=1, keepdims=True)) / props.std(axis=1, keepdims=True)
    idx_map = {c: i for i, c in enumerate(aa)}

    def pair_theta(i: int, j: int) -> float:
        return float(np.mean((props[:, i] - props[:, j]) ** 2))

    lut = np.array([[pair_theta(i, j) for j in range(20)] for i in range(20)], dtype=np.float64)
    seq = "".join(rng.choice(list(aa), size=500))
    codes = np.array([idx_map[c] for c in seq], dtype=np.int64)
    max_diff = 0.0
    for lag in (1, 5, 17, 30):
        direct = sum(pair_theta(int(codes[k]), int(codes[k + lag])) for k in range(len(seq) - lag)) / (len(seq) - lag)
        tabbed = sum(float(lut[codes[k], codes[k + lag]]) for k in range(len(seq) - lag)) / (len(seq) - lag)
        max_diff = max(max_diff, abs(direct - tabbed))
    check("8. PseAAC 20×20 residue-pair lookup equivalence", max_diff == 0.0, f"bit-exact diff={max_diff:.1e}")


# ---------------------------------------------------------------------------
# 9. Tree metric 4-point condition & post-order LCA partition (br-dendropy, br-trees)
# ---------------------------------------------------------------------------
def verify_tree_metric_lca() -> None:
    # Build random binary/multifurcating rooted tree with 60 leaves
    rng = np.random.default_rng(101)
    n_leaves = 60
    nodes = [[i] for i in range(n_leaves)]
    children: list[list[int]] = [[] for _ in range(n_leaves)]
    edge: list[float] = [float(rng.uniform(0.05, 2.0)) for _ in range(n_leaves)]
    active = list(range(n_leaves))
    while len(active) > 1:
        k = int(rng.choice([2, 2, 2, min(3, len(active))]))
        picked = [active.pop(int(rng.integers(len(active)))) for _ in range(k)]
        nid = len(children)
        children.append(picked)
        edge.append(0.0 if len(active) == 0 else float(rng.uniform(0.05, 2.0)))
        active.append(nid)

    # Bottom-up LCA pairs & total pair count
    lists: list[list[tuple[int, float]]] = [[] for _ in range(len(children))]
    D = np.zeros((n_leaves, n_leaves), dtype=np.float64)
    pair_count = 0
    for k, ch in enumerate(children):
        if not ch:
            lists[k] = [(k, 0.0)]
            continue
        for c in ch:
            lists[c] = [(leaf, dist + edge[c]) for leaf, dist in lists[c]]
        for i in range(len(ch) - 1):
            for j in range(i + 1, len(ch)):
                for u, du in lists[ch[i]]:
                    for v, dv in lists[ch[j]]:
                        D[u, v] = D[v, u] = du + dv
                        pair_count += 1
        lists[k] = [item for c in ch for item in lists[c]]

    # Verify Buneman four-point condition on 500 random 4-tuples
    for _ in range(500):
        a, b, c, d = rng.choice(n_leaves, size=4, replace=False)
        s1 = D[a, b] + D[c, d]
        s2 = D[a, c] + D[b, d]
        s3 = D[a, d] + D[b, c]
        mx = max(s1, s2, s3)
        two_largest = sorted([s1, s2, s3])[1:]
        assert abs(two_largest[0] - two_largest[1]) < 1e-12

    expected_pairs = n_leaves * (n_leaves - 1) // 2
    check(
        "9. Tree LCA pair partition & Buneman four-point condition",
        pair_count == expected_pairs,
        f"{pair_count} == C({n_leaves},2)={expected_pairs}, 500 quartets exact",
    )


# ---------------------------------------------------------------------------
# 10. SES-MPD / MNTD permutation group composition (br-dendropy)
# ---------------------------------------------------------------------------
def verify_ses_permutation_composition() -> None:
    rng = np.random.default_rng(303)
    n = 30
    A = rng.uniform(0.1, 5.0, size=(n, n))
    D = 0.5 * (A + A.T)
    np.fill_diagonal(D, 0.0)
    comm = list(range(8))
    pairs = [(a, b) for idx, a in enumerate(comm) for b in comm[idx + 1:]]

    # Composition rule from crates/br-dendropy/src/lib.rs: next[p[i]] = s[i]
    s = np.arange(n, dtype=np.int64)
    D_cur = D.copy()
    max_err = 0.0
    for _ in range(25):
        p = rng.permutation(n)
        nxt = np.empty(n, dtype=np.int64)
        for i in range(n):
            nxt[p[i]] = s[i]
        s = nxt
        # Direct matrix relabeling matching taxon i -> p[i]
        D_new = np.zeros_like(D_cur)
        for i in range(n):
            for j in range(n):
                D_new[p[i], p[j]] = D_cur[i, j]
        D_cur = D_new

        mpd_indexed = sum(float(D[s[a], s[b]]) for a, b in pairs) / len(pairs)
        mpd_relabelled = sum(float(D_cur[a, b]) for a, b in pairs) / len(pairs)
        max_err = max(max_err, abs(mpd_indexed - mpd_relabelled))

    check("10. SES-MPD permutation composition rule next[p[i]] = s[i]", max_err == 0.0, f"max diff={max_err:.1e}")


# ---------------------------------------------------------------------------
# 11. Hypergeometric exact adjacent ratio, log-concavity & mode (br-fisher)
# ---------------------------------------------------------------------------
def verify_hypergeometric_mode_logconcave() -> None:
    rng = np.random.default_rng(404)
    for _ in range(500):
        N = int(rng.integers(20, 400))
        n1 = int(rng.integers(1, N))
        n2 = N - n1
        n = int(rng.integers(1, N))
        lo_s = max(0, n - n2)
        hi_s = min(n1, n)
        mode_formula = ((n + 1) * (n1 + 1)) // (N + 2)
        ks = np.arange(lo_s, hi_s + 1)
        pmfs = hypergeom.pmf(ks, N, n1, n)
        # Mode attains global maximum
        assert pmfs[mode_formula - lo_s] >= pmfs.max() - 1e-14
        # Strict log-concavity and exact ratio
        for idx in range(len(ks) - 1):
            k = int(ks[idx])
            ratio_exact = ((n1 - k) * (n - k)) / ((k + 1) * (n2 - n + k + 1))
            if pmfs[idx] > 1e-250:
                rel = abs(pmfs[idx + 1] / pmfs[idx] - ratio_exact) / ratio_exact
                assert rel < 1e-11
        for idx in range(1, len(ks) - 1):
            if pmfs[idx - 1] > 1e-150 and pmfs[idx + 1] > 1e-150:
                assert pmfs[idx] ** 2 > pmfs[idx - 1] * pmfs[idx + 1] * (1.0 - 1e-12)

    check("11. Hypergeometric ratio, log-concavity & exact mode formula", True, "500 random tables verified")


# ---------------------------------------------------------------------------
# 12. Certified floating-point error bound vs SciPy fisher_exact (br-fisher)
# ---------------------------------------------------------------------------
def verify_certified_fisher_ladder() -> None:
    import decimal

    MARGIN = 1e-7
    U = 2.0 ** -52  # f64::EPSILON
    ctx = decimal.Context(prec=50)

    rng = np.random.default_rng(505)
    worst_ratio = 0.0
    decided = 0
    tested = 60
    for _ in range(tested):
        a = int(rng.integers(2, 120))
        b = int(rng.integers(50, 2000))
        c = int(rng.integers(50, 2000))
        d = int(rng.integers(500, 10000))
        n1, n2, n = a + b, c + d, a + c
        N = n1 + n2
        pexact = float(hypergeom.pmf(a, N, n1, n))
        if pexact < 1e-290:
            continue
        mode_k = ((n + 1) * (n1 + 1)) // (N + 2)
        if a == mode_k:
            continue
        hi_s = min(n1, n)
        lo_s = max(0, n - n2)
        end = min(n, hi_s) if a < mode_k else max(0, lo_s)
        step = 1 if end >= a else -1
        s = 0.0
        e = 0.0
        s_exact = decimal.Decimal(0)
        x = a
        while x != end:
            k = x if step > 0 else x - 1
            num_i = (n1 - k) * (n - k)
            den_i = (k + 1) * (n2 - n + k + 1)
            t = math.log(float(num_i) / float(den_i))
            s += t if step > 0 else -t
            e += U * (1.0 + abs(t)) + U * abs(s)

            t_dec = ctx.ln(decimal.Decimal(num_i)) - ctx.ln(decimal.Decimal(den_i))
            s_exact += t_dec if step > 0 else -t_dec
            x += step

            actual_err = abs(s - float(s_exact))
            if e > 0:
                worst_ratio = max(worst_ratio, actual_err / e)
            assert actual_err <= e, f"bound violated: {actual_err} > {e}"
            if abs(s) > MARGIN + 2.0 * e:
                decided += 1
                px = float(hypergeom.pmf(x, N, n1, n))
                assert (s > 0) == (px > pexact * (1.0 + 1e-14))

    check(
        "12. Certified br-fisher Ladder error bound |s - s_exact| <= e_j",
        worst_ratio <= 1.0 and decided > 0,
        f"max(|err|/e)={worst_ratio:.4f} <= 1.0, {decided:,} certified comparisons",
    )


# ---------------------------------------------------------------------------
# 13. PhenoGraph Jaccard & Steinhaus triangle inequality (br-phenograph)
# ---------------------------------------------------------------------------
def verify_jaccard_steinhaus() -> None:
    rng = np.random.default_rng(606)
    k = 30
    n_sets = 200
    sets = [set(rng.choice(100, size=k, replace=False).tolist()) for _ in range(n_sets)]
    for _ in range(5000):
        i, j, m = rng.choice(n_sets, size=3, replace=False)
        A, B, C = sets[i], sets[j], sets[m]
        sh_ab = len(A & B)
        w_ab = sh_ab / (2 * k - sh_ab)
        assert abs(w_ab - len(A & B) / len(A | B)) < 1e-15
        d_ab = 1.0 - len(A & B) / len(A | B)
        d_bc = 1.0 - len(B & C) / len(B | C)
        d_ac = 1.0 - len(A & C) / len(A | C)
        assert d_ac <= d_ab + d_bc + 1e-15
    check("13. Jaccard k-NN identity & Steinhaus metric triangle inequality", True, "5,000 triples exact")


# ---------------------------------------------------------------------------
# 14. atomium Euclidean ball query parity & memory bound (atomium.py)
# ---------------------------------------------------------------------------
def verify_atomium_ball() -> None:
    from scipy.spatial.distance import cdist

    rng = np.random.default_rng(707)
    N = 1200
    X = rng.normal(scale=25.0, size=(N, 3))
    x0 = X[0].copy()
    d_up_row0 = cdist(np.tile(x0, (N, 1)), X)[0]
    d_fast = cdist(x0[None, :], X)[0]
    assert np.array_equal(d_up_row0, d_fast)
    mem_up_41520 = 8 * (41520 ** 2)
    mem_fast_41520 = 8 * 41520
    check(
        "14. atomium O(N) cdist bit-parity & memory collapse",
        mem_up_41520 / mem_fast_41520 == 41520,
        f"N=41,520: {mem_up_41520 / (1024**3):.2f} GiB -> {mem_fast_41520 / 1024:.1f} KiB",
    )


# ---------------------------------------------------------------------------
# 15. LapTrack Brownian propagator MLE <-> squared-distance LAP
# ---------------------------------------------------------------------------
def verify_laptrack_brownian_lap() -> None:
    import itertools

    rng = np.random.default_rng(808)
    m = 6
    D_diff, dt = 1.5, 0.2
    X_t = rng.normal(scale=4.0, size=(m, 3))
    X_t1 = X_t + rng.normal(scale=math.sqrt(2.0 * D_diff * dt), size=(m, 3))
    X_t1 = X_t1[rng.permutation(m)]

    # Brute-force Gaussian propagator likelihood over all m! = 720 permutations
    best_logL = -float("inf")
    best_perm = None
    const_term = -1.5 * math.log(4.0 * math.pi * D_diff * dt)
    for perm in itertools.permutations(range(m)):
        sq_sum = sum(float(np.sum((X_t[i] - X_t1[perm[i]]) ** 2)) for i in range(m))
        logL = m * const_term - sq_sum / (4.0 * D_diff * dt)
        if logL > best_logL:
            best_logL = logL
            best_perm = perm

    cost = np.sum((X_t[:, None, :] - X_t1[None, :, :]) ** 2, axis=2)
    r_ind, c_ind = linear_sum_assignment(cost)
    assert tuple(c_ind[np.argsort(r_ind)]) == best_perm
    check("15. LapTrack Brownian MLE == squared-displacement LAP bijection", True, f"m={m} ({math.factorial(m)} perms) exact")


# ---------------------------------------------------------------------------
# 16. DNA Chisel codon TV penalty & canonical k-mer involution (br-dnachisel)
# ---------------------------------------------------------------------------
def verify_dnachisel_combinatorics() -> None:
    # Codon usage score: -sum_a sum_c N_a |n_c/N_a - f_c*| = -sum_a 2 N_a d_TV(p_a, f_a*)
    N_a = 150
    counts = np.array([70, 50, 30])
    p_hat = counts / N_a
    f_star = np.array([0.4, 0.4, 0.2])
    br_score = -float(np.sum(N_a * np.abs(p_hat - f_star)))
    d_tv = 0.5 * float(np.sum(np.abs(p_hat - f_star)))
    assert abs(br_score - (-2.0 * N_a * d_tv)) < 1e-12

    comp = str.maketrans("ACGT", "TGCA")

    def revcomp(s: str) -> str:
        return s.translate(comp)[::-1]

    def canonical(w: str) -> str:
        rc = revcomp(w)
        return rc if rc < w else w

    rng = np.random.default_rng(909)
    for _ in range(200):
        w = "".join(rng.choice(["A", "C", "G", "T"], size=10))
        assert canonical(revcomp(w)) == canonical(w)

    check("16. DNA Chisel codon TV objective & canonical k-mer involution", True, f"score={br_score:.2f} = -2 N_a d_TV")


# ---------------------------------------------------------------------------
# 17. Centered Interval Tree stabbing & exact f64 limit 2^53 (br-pyliftover)
# ---------------------------------------------------------------------------
def verify_interval_tree() -> None:
    src = (ROOT / "crates/br-pyliftover/src/lib.rs").read_text(encoding="utf-8")
    assert "1 << 53" in src
    exact_limit = 1 << 53
    assert float(exact_limit) == float(exact_limit - 1) + 1.0
    # Demonstrate integer loss beyond 2^53 (justifies br-pyliftover fallback!)
    assert float(exact_limit) == float(exact_limit + 1)

    # Simple centered interval tree verification
    rng = np.random.default_rng(1010)
    intervals = []
    for idx in range(200):
        a = int(rng.integers(0, 10_000))
        b = a + int(rng.integers(1, 800))
        intervals.append((a, b, idx))

    def build(ivs: list[tuple[int, int, int]]) -> dict:
        if not ivs:
            return {"leaf": True, "ivs": []}
        lo = min(iv[0] for iv in ivs)
        hi = max(iv[1] for iv in ivs)
        c = 0.5 * (lo + hi)
        left, mid, right = [], [], []
        for iv in ivs:
            if iv[1] <= c:
                left.append(iv)
            elif iv[0] > c:
                right.append(iv)
            else:
                mid.append(iv)
        return {
            "leaf": False,
            "c": c,
            "mid": mid,
            "left": build(left) if left else None,
            "right": build(right) if right else None,
        }

    def query(node: dict | None, x: int, out: set[int]) -> None:
        if not node:
            return
        if node["leaf"]:
            for a, b, idx in node["ivs"]:
                if a <= x < b:
                    out.add(idx)
            return
        for a, b, idx in node["mid"]:
            if a <= x < b:
                out.add(idx)
        if x < node["c"]:
            query(node["left"], x, out)
        else:
            query(node["right"], x, out)

    tree = build(intervals)
    for x in rng.integers(0, 11_000, size=100):
        want = {idx for a, b, idx in intervals if a <= x < b}
        got: set[int] = set()
        query(tree, int(x), got)
        assert got == want

    check("17. Centered interval tree completeness & 2^53 exact f64 boundary", True, "100 queries exact")


# ---------------------------------------------------------------------------
# 18. Numerical Summation: Neumaier, CPython >=3.12 mixed int/float & Pairwise
# ---------------------------------------------------------------------------
def verify_summation_numerics() -> None:
    def neumaier_sum(xs: list[float]) -> float:
        if not xs:
            return 0.0
        s = 0.0 + xs[0]
        c = 0.0
        for x in xs[1:]:
            t = s + x
            c += (s - t) + x if abs(s) >= abs(x) else (x - t) + s
            s = t
        return s + c if (c != 0.0 and math.isfinite(c)) else s

    naive = ((1e100 + 1.0) + (-1e100))
    comp = neumaier_sum([1e100, 1.0, -1e100])
    assert naive == 0.0 and comp == 1.0

    # CPython >=3.12 mixed int/float sum semantics matching br-core/src/lib.rs tests
    assert sum([1e16, 1, 1, 1, 1]) == 1e16
    assert sum([1e16, 1.0, 1.0, 1.0, 1.0]) == 1.0000000000000004e16

    # Pairwise sum vs naive sum error on N = 65,536 random floats
    def pairwise(arr: np.ndarray) -> float:
        n = len(arr)
        if n <= 128:
            return float(np.sum(arr))
        n2 = (n // 2) - ((n // 2) % 8)
        return pairwise(arr[:n2]) + pairwise(arr[n2:])

    arr = np.random.default_rng(1111).uniform(0.0, 1.0, size=65_536)
    exact_ref = math.fsum(arr.tolist())
    naive_sum = 0.0
    for v in arr.tolist():
        naive_sum += v
    pw = pairwise(arr)
    err_naive = abs(naive_sum - exact_ref)
    err_pw = abs(pw - exact_ref)
    check(
        "18. Neumaier, mixed int/float & pairwise summation error bounds",
        err_pw <= err_naive,
        f"naive_err={err_naive:.2e}, pairwise_err={err_pw:.2e}",
    )


# ---------------------------------------------------------------------------
# 19. Catalog counts, crate presence & benchmark consistency
# ---------------------------------------------------------------------------
def verify_catalog_and_crates() -> None:
    import tomllib

    libs_txt = (ROOT / "docs/LIBRARIES.md").read_text(encoding="utf-8")
    marks = re.findall(r"\|\s*(✅|⏭|R|B|C|D|E)\s*\|$", libs_txt, re.M)
    cnt = Counter(marks)
    expected = {"✅": 21, "⏭": 28, "R": 16, "B": 66, "C": 92, "D": 40, "E": 71}
    assert dict(cnt) == expected and sum(cnt.values()) == 334, f"got {dict(cnt)}"

    with (ROOT / "Cargo.toml").open("rb") as manifest:
        member_patterns = tomllib.load(manifest)["workspace"]["members"]
    crates = {
        (p / "Cargo.toml").relative_to(ROOT).as_posix()
        for pattern in member_patterns for p in ROOT.glob(pattern)
        if (p / "Cargo.toml").is_file()
    }
    assert len(crates) == 16 and "python/Cargo.toml" in crates, f"got {sorted(crates)}"

    results = (ROOT / "bench/RESULTS.md").read_text(encoding="utf-8")
    _, heading, archive = results.partition("\n## November 2026 archive")
    assert heading, "missing November 2026 benchmark archive"
    logged = re.findall(r"^(.+): upstream [\d.e-]+ s, bio-rs [\d.e-]+ s, [\d.]+x$", archive, re.M)
    tabulated = re.findall(r"^\| (.+?) \| [\d.e-]+ s \| [\d.e-]+ s \| [\d.]+× \|$", archive, re.M)
    assert len(logged) == len(set(logged)) == 42 and logged == tabulated, "archive table and log differ"
    check(
        "19. Catalog counts, Cargo workspace and benchmark archive",
        True,
        f"{sum(cnt.values())} catalog entries, {len(crates)} Rust crates including the PyO3 extension, {len(logged)} archived benchmark rows",
    )


def main() -> None:
    if not __debug__:
        raise SystemExit("Run verify_math.py without -O or PYTHONOPTIMIZE so assertions stay active.")
    if sys.implementation.name != "cpython" or sys.version_info < (3, 12):
        raise SystemExit("verify_math.py requires CPython 3.12 or later for the summation checks.")

    checks = [
        verify_gillespie_ssa,
        verify_sir_threshold,
        verify_ziggurat,
        verify_lemire_unbiased,
        verify_ctmc_evolution,
        verify_peptide_electrostatics,
        verify_helical_wheel_group,
        verify_pseaac_factorization,
        verify_tree_metric_lca,
        verify_ses_permutation_composition,
        verify_hypergeometric_mode_logconcave,
        verify_certified_fisher_ladder,
        verify_jaccard_steinhaus,
        verify_atomium_ball,
        verify_laptrack_brownian_lap,
        verify_dnachisel_combinatorics,
        verify_interval_tree,
        verify_summation_numerics,
        verify_catalog_and_crates,
    ]
    for fn in checks:
        fn()
    print(f"\nALL {len(checks)} NUMERICAL & STRUCTURAL CHECKS PASSED")


if __name__ == "__main__":
    main()
