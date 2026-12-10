#!/usr/bin/env python3
"""Generate the English and Chinese SVG assets from fixed data and numerical models.

Use --check to verify the committed assets without rewriting them.
"""
from __future__ import annotations

import argparse
import html
import math
from pathlib import Path

import numpy as np
from scipy.stats import hypergeom

ROOT = Path(__file__).resolve().parents[1]
ASSETS = ROOT / "docs" / "assets"

FONT_SANS = "-apple-system, BlinkMacSystemFont, 'PingFang SC', 'Microsoft YaHei', 'Noto Sans CJK SC', 'Segoe UI', sans-serif"
FONT_MONO = "'JetBrains Mono', 'SF Mono', Menlo, Consolas, monospace"


def esc(text: str) -> str:
    return html.escape(text, quote=True)


# ---------------------------------------------------------------------------
# 1. Hero Showcase (hero-preview.svg / hero-preview.zh.svg)
# ---------------------------------------------------------------------------

HERO_ROWS = [
    ("DendroPy · patristic_matrix", "DendroPy · 进化距离矩阵", "8.73 s → 13.9 ms", 629.0, "rust"),
    ("EoN · Gillespie_SIS (2k)", "EoN · Gillespie_SIS (2千节点)", "1.85 s → 3.9 ms", 470.4, "rust"),
    ("EoN · Gillespie_SIR (10k)", "EoN · Gillespie_SIR (1万节点)", "12.5 s → 26.6 ms", 468.7, "rust"),
    ("DendroPy · SES-MPD (1k rep)", "DendroPy · SES-MPD 零模型", "17.0 s → 78.5 ms", 216.7, "rust"),
    ("toytree · tree(newick) 20k", "toytree · 2万叶树解析", "63.2 s → 0.49 s", 128.3, "py"),
    ("modlAMP · isoelectric_point()", "modlAMP · 等电点 pI (3千肽)", "0.31 s → 2.7 ms", 111.8, "rust"),
    ("propy3 · GetALL (GPL-2)", "propy3 · GetALL (GPL-2)", "3.02 s → 59.8 ms", 50.4, "rust"),
    ("modlAMP · calculate_arc()", "modlAMP · 螺旋轮 ARC", "0.70 s → 14.3 ms", 48.9, "rust"),
    ("TreeSwift · distance_matrix_array", "TreeSwift · 距离矩阵数组", "1.05 s → 24.5 ms", 42.9, "rust"),
    ("PhenoGraph · jaccard (n_jobs=1)", "PhenoGraph · Jaccard 图 (单核)", "4.33 s → 0.10 s", 41.7, "rust"),
]


def build_hero_svg(lang: str) -> str:
    zh = lang == "zh"
    title_top = "实测逐位一致加速倍数（对数坐标）" if zh else "Measured Bit-Exact Speed-ups (log₁₀ scale)"
    sub_top = "3 轮交替测试最优值 · 对照未修改上游 · 左侧为 1× 基线" if zh else "Best of 3 interleaved rounds vs. upstream · 1× baseline on left"
    leg_rust = "Rust (PyO3)" if zh else "Rust (PyO3)"
    leg_py = "纯 Python O(n²→n)" if zh else "Pure Python O(n²→n)"

    kpis = [
        ("334", "目录收录库" if zh else "Catalogued"),
        ("49", "实测分析库" if zh else "Profiled"),
        ("21", "已加速库" if zh else "Accelerated"),
        ("15", "Rust Crate" if zh else "Rust Crates"),
        ("Bit-Exact", "逐位对拍验证" if zh else "Exact Parity"),
    ]

    code_title = "原位 Python 热补丁" if zh else "Drop-in Python Patching"
    code_lines = [
        ("#f472b6", "from ", "#e2e8f0", "bio_rs ", "#f472b6", "import ", "#e2e8f0", "eon, dendropy, modlamp, goatools"),
        ("#e2e8f0", "eon.install()       ", "#64748b", "# 469×–470× Gillespie SIR/SIS" if zh else "# 469x–470x Gillespie SIR/SIS"),
        ("#e2e8f0", "dendropy.install()  ", "#64748b", "# 217× SES-MPD / 629× 矩阵" if zh else "# 217x SES-MPD / 629x matrix"),
        ("#e2e8f0", "modlamp.install()   ", "#64748b", "# 112× pI · 49× 螺旋轮" if zh else "# 112x pI · 49x helical arc"),
        ("#e2e8f0", "goatools.install()  ", "#64748b", "# 4.1× 误差界认证 Fisher" if zh else "# 4.1x certified Fisher test"),
        ("#e2e8f0", "atomium.install()   ", "#64748b", "# 19× 线性邻域 (省 12.8 GiB)" if zh else "# 19x linear sphere (no N² mat)"),
    ]
    ver_pills = (
        ["IEEE-754 逐位一致", "RNG 状态严格同构", "边界自动安全回退"]
        if zh
        else ["IEEE-754 Bit-Exact", "Exact RNG State", "Auto Fallback"]
    )

    math_title = "核心数理与物理内核" if zh else "Mathematical & Physical Core"
    math_cards = [
        (
            "Gillespie 主方程 · br-eon" if zh else "Gillespie Master Eq. · br-eon",
            "Δt ~ Exp(γ|I| + τ|E_SI|), 256-layer Ziggurat",
            "#f97316",
        ),
        (
            "质子化统计静电 · br-modlamp" if zh else "Protonation Electrostatics · br-modlamp",
            "Q(pI) = 0,  -dQ/dpH = ln(10)·Var(Q)",
            "#14b8a6",
        ),
        (
            "α-螺旋轮循环群 ℤ₁₈ · br-modlamp" if zh else "α-Helical Group ℤ₁₈ · br-modlamp",
            "ORDER[n] ≡ 11n (mod 18),  Δθ = 100°",
            "#38bdf8",
        ),
        (
            "超几何认证误差界 · br-fisher" if zh else "Certified Fisher Guard · br-fisher",
            "|Δ ln P(k)| > 10⁻⁷ + 2e_k  (zero flip)",
            "#a78bfa",
        ),
    ]

    parts = [
        f'''<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1160 640" role="img" aria-label="{esc(title_top)}">
  <title>{esc(title_top)}</title>
  <defs>
    <linearGradient id="bg-hero" x1="0" y1="0" x2="1" y2="1">
      <stop offset="0%" stop-color="#0b1120"/>
      <stop offset="58%" stop-color="#111827"/>
      <stop offset="100%" stop-color="#0f172a"/>
    </linearGradient>
    <radialGradient id="glow-em" cx="0.18" cy="0.15" r="0.62">
      <stop offset="0%" stop-color="#0d9488" stop-opacity="0.25"/>
      <stop offset="100%" stop-color="#0d9488" stop-opacity="0"/>
    </radialGradient>
    <radialGradient id="glow-cu" cx="0.86" cy="0.82" r="0.58">
      <stop offset="0%" stop-color="#ea580c" stop-opacity="0.22"/>
      <stop offset="100%" stop-color="#ea580c" stop-opacity="0"/>
    </radialGradient>
    <linearGradient id="bar-rust" x1="0" y1="0" x2="1" y2="0">
      <stop offset="0%" stop-color="#c2410c"/>
      <stop offset="100%" stop-color="#fb923c"/>
    </linearGradient>
    <linearGradient id="bar-py" x1="0" y1="0" x2="1" y2="0">
      <stop offset="0%" stop-color="#0f766e"/>
      <stop offset="100%" stop-color="#2dd4bf"/>
    </linearGradient>
    <clipPath id="hero-clip"><rect width="1160" height="640" rx="24"/></clipPath>
  </defs>
  <g clip-path="url(#hero-clip)" font-family="{FONT_SANS}">
    <rect width="1160" height="640" fill="url(#bg-hero)"/>
    <rect width="1160" height="640" fill="url(#glow-em)"/>
    <rect width="1160" height="640" fill="url(#glow-cu)"/>

    <!-- LEFT PANEL -->
    <rect x="28" y="28" width="686" height="584" rx="16" fill="#0f172a" stroke="#1e293b" stroke-width="1.5"/>
    <path d="M28 44 a16 16 0 0 1 16 -16 h654 a16 16 0 0 1 16 16 v28 h-686 z" fill="#162033"/>
    <line x1="28" y1="72" x2="714" y2="72" stroke="#1e293b" stroke-width="1"/>
    <circle cx="50" cy="50" r="5.5" fill="#ef4444" fill-opacity="0.85"/>
    <circle cx="68" cy="50" r="5.5" fill="#f59e0b" fill-opacity="0.85"/>
    <circle cx="86" cy="50" r="5.5" fill="#10b981" fill-opacity="0.85"/>
    <text x="108" y="55" fill="#f1f5f9" font-size="13.5" font-weight="700">{esc(title_top)}</text>

    <!-- Legend -->
    <rect x="492" y="45" width="10" height="10" rx="2.5" fill="#f97316"/>
    <text x="507" y="54" fill="#cbd5e1" font-size="11">{esc(leg_rust)}</text>
    <rect x="582" y="45" width="10" height="10" rx="2.5" fill="#14b8a6"/>
    <text x="597" y="54" fill="#cbd5e1" font-size="11">{esc(leg_py)}</text>

    <text x="48" y="95" fill="#94a3b8" font-size="11.5">{esc(sub_top)}</text>
'''
    ]

    x0 = 296.0
    bw = 230.0  # spans 1x to 1000x (log10 = 0..3)
    for tick in (1, 10, 100, 500):
        tx = x0 + bw * (math.log10(tick) / 3.0)
        parts.append(
            f'    <line x1="{tx:.1f}" y1="118" x2="{tx:.1f}" y2="498" stroke="#1e293b" stroke-width="1" stroke-dasharray="3 3"/>\n'
            f'    <text x="{tx:.1f}" y="113" text-anchor="middle" fill="#64748b" font-family="{FONT_MONO}" font-size="10">{tick}×</text>'
        )

    for idx, (en_lbl, zh_lbl, timing, sp, kind) in enumerate(HERO_ROWS):
        y = 132 + idx * 36.5
        lbl = zh_lbl if zh else en_lbl
        bar_len = bw * (math.log10(sp) / 3.0)
        fill_id = "url(#bar-rust)" if kind == "rust" else "url(#bar-py)"
        pill_bg = "#431407" if kind == "rust" else "#042f2e"
        pill_bd = "#ea580c" if kind == "rust" else "#14b8a6"
        pill_fg = "#fdba74" if kind == "rust" else "#5eead4"
        sp_str = f"{sp:.0f}×" if sp >= 100 else f"{sp:.1f}×"

        parts.append(
            f'    <text x="48" y="{y + 12:.1f}" fill="#e2e8f0" font-size="12" font-weight="500">{esc(lbl)}</text>\n'
            f'    <rect x="{x0:.1f}" y="{y:.1f}" width="{bw:.1f}" height="15" rx="4" fill="#1e293b" fill-opacity="0.5"/>\n'
            f'    <rect x="{x0:.1f}" y="{y:.1f}" width="{bar_len:.1f}" height="15" rx="4" fill="{fill_id}"/>\n'
            f'    <text x="538" y="{y + 11.5:.1f}" fill="#94a3b8" font-family="{FONT_MONO}" font-size="10.2">{esc(timing)}</text>\n'
            f'    <rect x="642" y="{y - 2:.1f}" width="54" height="19" rx="5.5" fill="{pill_bg}" stroke="{pill_bd}" stroke-opacity="0.7" stroke-width="1"/>\n'
            f'    <text x="669" y="{y + 11.2:.1f}" text-anchor="middle" fill="{pill_fg}" font-family="{FONT_MONO}" font-size="11" font-weight="700">{esc(sp_str)}</text>'
        )

    # Bottom KPI row inside Left Panel
    parts.append('    <line x1="48" y1="510" x2="694" y2="510" stroke="#1e293b" stroke-width="1"/>')
    for i, (val, cap) in enumerate(kpis):
        kx = 48 + i * 131
        parts.append(
            f'    <rect x="{kx}" y="524" width="122" height="68" rx="10" fill="#162033" stroke="#1e293b" stroke-width="1"/>\n'
            f'    <text x="{kx + 61}" y="553" text-anchor="middle" fill="#f8fafc" font-family="{FONT_MONO}" font-size="16" font-weight="700">{esc(val)}</text>\n'
            f'    <text x="{kx + 61}" y="576" text-anchor="middle" fill="#94a3b8" font-size="11">{esc(cap)}</text>'
        )

    # RIGHT TOP PANEL: Drop-in Python Patching
    parts.append(
        f'''    <!-- RIGHT TOP PANEL -->
    <rect x="732" y="28" width="400" height="280" rx="16" fill="#0f172a" stroke="#1e293b" stroke-width="1.5"/>
    <path d="M732 44 a16 16 0 0 1 16 -16 h368 a16 16 0 0 1 16 16 v26 h-400 z" fill="#162033"/>
    <line x1="732" y1="70" x2="1132" y2="70" stroke="#1e293b" stroke-width="1"/>
    <text x="750" y="54" fill="#f1f5f9" font-size="13.5" font-weight="700">{esc(code_title)}</text>
    <rect x="1044" y="38" width="72" height="22" rx="6" fill="#042f2e" stroke="#14b8a6" stroke-opacity="0.7" stroke-width="1"/>
    <text x="1080" y="53" text-anchor="middle" fill="#5eead4" font-family="{FONT_MONO}" font-size="11" font-weight="700">install()</text>

    <rect x="748" y="84" width="368" height="162" rx="10" fill="#020617" stroke="#1e293b" stroke-width="1"/>
'''
    )
    # Line 1 (import)
    c_line0 = code_lines[0]
    parts.append(
        f'    <text x="762" y="109" font-family="{FONT_MONO}" font-size="10.8">'
        f'<tspan fill="{c_line0[0]}">{esc(c_line0[1])}</tspan>'
        f'<tspan fill="{c_line0[2]}">{esc(c_line0[3])}</tspan>'
        f'<tspan fill="{c_line0[4]}">{esc(c_line0[5])}</tspan>'
        f'<tspan fill="{c_line0[6]}">{esc(c_line0[7])}</tspan>'
        f'</text>'
    )
    for idx, line in enumerate(code_lines[1:], start=1):
        ly = 109 + idx * 24
        parts.append(
            f'    <text x="762" y="{ly}" font-family="{FONT_MONO}" font-size="10.8">'
            f'<tspan fill="{line[0]}">{esc(line[1])}</tspan>'
            f'<tspan fill="{line[2]}">{esc(line[3])}</tspan>'
            f'</text>'
        )

    for i, vp in enumerate(ver_pills):
        vx = 748 + i * 125
        parts.append(
            f'    <rect x="{vx}" y="260" width="118" height="32" rx="7" fill="#052e16" stroke="#22c55e" stroke-opacity="0.55" stroke-width="1"/>\n'
            f'    <text x="{vx + 59}" y="280" text-anchor="middle" fill="#86efac" font-size="10.5" font-weight="600">{esc(vp)}</text>'
        )

    # RIGHT BOTTOM PANEL: Mathematical & Physical Core
    parts.append(
        f'''    <!-- RIGHT BOTTOM PANEL -->
    <rect x="732" y="326" width="400" height="286" rx="16" fill="#0f172a" stroke="#1e293b" stroke-width="1.5"/>
    <path d="M732 342 a16 16 0 0 1 16 -16 h368 a16 16 0 0 1 16 16 v26 h-400 z" fill="#162033"/>
    <line x1="732" y1="368" x2="1132" y2="368" stroke="#1e293b" stroke-width="1"/>
    <text x="750" y="352" fill="#f1f5f9" font-size="13.5" font-weight="700">{esc(math_title)}</text>
'''
    )
    for idx, (m_head, m_eq, accent) in enumerate(math_cards):
        my = 380 + idx * 56
        parts.append(
            f'    <rect x="748" y="{my}" width="368" height="48" rx="9" fill="#162033" stroke="#1e293b" stroke-width="1"/>\n'
            f'    <rect x="748" y="{my}" width="4" height="48" rx="2" fill="{accent}"/>\n'
            f'    <text x="762" y="{my + 18}" fill="#f1f5f9" font-size="11.5" font-weight="700">{esc(m_head)}</text>\n'
            f'    <text x="762" y="{my + 37}" fill="#cbd5e1" font-family="{FONT_MONO}" font-size="11">{esc(m_eq)}</text>'
        )

    parts.append("  </g>\n</svg>\n")
    return "\n".join(parts)


# ---------------------------------------------------------------------------
# 2. Full 21-Library Benchmarks (benchmarks-speedup.svg / .zh.svg)
# ---------------------------------------------------------------------------

BENCH_GROUPS = [
    (
        "Phylogenetics & Trees",
        "系统发育与树结构",
        [
            ("DendroPy · patristic_matrix (1,500 taxa)", "DendroPy · 进化距离矩阵 (1500 物种)", "8.73 s → 13.9 ms", 629.0, "rust", ""),
            ("toytree · tree(newick) (20k tips)", "toytree · 解析 2 万叶树", "63.2 s → 0.493 s", 128.3, "py", "GPL-3"),
            ("TreeSwift · distance_matrix_array (2k)", "TreeSwift · 距离矩阵数组 (2千叶)", "1.05 s → 24.5 ms", 42.9, "rust", "GPL-3"),
            ("baltic · sort_branches layout (20k)", "baltic · 分支布局排序 (2万叶)", "1.82 s → 0.201 s", 9.1, "py", "GPL-3"),
            ("newick · loads (20k leaves)", "newick · loads 解析 (2万叶)", "0.622 s → 75.8 ms", 8.2, "rust", ""),
        ],
    ),
    (
        "Epidemics & Molecular Evolution",
        "传染病动力学与分子进化",
        [
            ("EoN · Gillespie_SIS (2k nodes; SIR 468.7×)", "EoN · Gillespie_SIS (2千节点; SIR 468.7×)", "1.85 s → 3.9 ms", 470.4, "rust", ""),
            ("Pyvolve · Evolver (50 taxa × 2k nt)", "Pyvolve · Evolver (50 物种 × 2千核苷酸)", "2.11 s → 0.148 s", 14.2, "rust", ""),
        ],
    ),
    (
        "Peptide & Protein Biophysics",
        "多肽与蛋白质生物物理",
        [
            ("modlAMP · isoelectric_point() (3k pep)", "modlAMP · 等电点 pI (3千条肽段)", "0.306 s → 2.7 ms", 111.8, "rust", ""),
            ("propy3 · GetALL (500 residues)", "propy3 · GetALL 伪氨基酸描述符 (500 残基)", "3.02 s → 59.8 ms", 50.4, "rust", "GPL-2"),
            ("peptides.py · descriptors() (300×300)", "peptides.py · 102 标度一次性求和", "0.952 s → 23.5 ms", 40.5, "rust", "GPL-3"),
        ],
    ),
    (
        "Single-Cell, Enrichment & Tracking",
        "单细胞聚类、富集检验与细胞追踪",
        [
            ("PhenoGraph · jaccard_kernel (20k, n_jobs=1)", "PhenoGraph · Jaccard 图构建 (2万细胞, 单核)", "4.33 s → 0.104 s", 41.7, "rust", ""),
            ("LapTrack · tree_to_dataframe (28.5k det)", "LapTrack · 轨迹树转数据框 (2.85万检测)", "11.3 s → 0.568 s", 19.9, "py", ""),
            ("SigProfilerMG · MatrixGen (200k var)", "SigProfilerMG · 突变特征计数矩阵 (20万变异)", "10.7 s → 1.88 s", 5.7, "py", ""),
            ("GOATOOLS · run_study (20k×2k, 2-sided)", "GOATOOLS · run_study 双侧检验 (2千基因)", "8.62 s → 2.08 s", 4.1, "rust", ""),
        ],
    ),
    (
        "Genomic Intervals, Ontologies & Variants",
        "基因组坐标、本体论与变异解析",
        [
            ("pyliftover · lift_array (200k queries)", "pyliftover · 批量坐标转换 (20万位点)", "1.09 s → 57.7 ms", 18.9, "rust", ""),
            ("obonet · get_sections (360k lines)", "obonet · OBO 标签行解析 (36万行)", "1.27 s → 0.234 s", 5.4, "rust", ""),
            ("vcfpy · Reader (5k × 100 samples)", "vcfpy · 样本列解析 (5千行×100样本)", "2.72 s → 0.796 s", 3.4, "rust", ""),
            ("PyVCF3 · Reader (5k × 100 samples)", "PyVCF3 · 样本列解析 (5千行×100样本)", "2.11 s → 1.01 s", 2.1, "rust", ""),
        ],
    ),
    (
        "Structural & Synthetic Biology",
        "结构生物学与合成生物学",
        [
            ("atomium · nearby_atoms(8) (8.3k×5)", "atomium · 空间邻近原子查询 (8303 原子)", "1.46 s → 78.0 ms", 18.7, "py", ""),
            ("DNA Chisel · CodonOptimize (3k codons)", "DNA Chisel · 密码子使用匹配优化 (3千密码子)", "19.3 s → 3.13 s", 6.2, "rust", ""),
            ("python-ihm · dumper.write (40k atoms)", "python-ihm · mmCIF 循环行写出 (4万原子)", "0.777 s → 0.344 s", 2.3, "rust", ""),
        ],
    ),
]


def build_benchmarks_svg(lang: str) -> str:
    zh = lang == "zh"
    title = "2026 年 11 月基准归档" if zh else "November 2026 Benchmark Archive"
    subtitle = (
        "各库历史实测代表值（对数坐标）· 样本规模、软件版本及 42 项归档结果见 bench/RESULTS.md"
        if zh
        else "Selected archived speed-ups (log₁₀ scale) · Workloads, versions and all 42 rows: bench/RESULTS.md"
    )
    leg_rust = "Rust / PyO3 内核" if zh else "Rust / PyO3 Kernel"
    leg_py = "纯 Python 降阶" if zh else "Pure Python O(n²→n) Fix"
    leg_gpl = "GPL 独立适配包" if zh else "Isolated GPL pkg"

    height = 1040
    parts = [
        f'''<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1160 {height}" role="img" aria-label="{esc(title)}">
  <title>{esc(title)}</title>
  <defs>
    <linearGradient id="b-rust" x1="0" y1="0" x2="1" y2="0">
      <stop offset="0%" stop-color="#c2410c"/>
      <stop offset="100%" stop-color="#f97316"/>
    </linearGradient>
    <linearGradient id="b-py" x1="0" y1="0" x2="1" y2="0">
      <stop offset="0%" stop-color="#0f766e"/>
      <stop offset="100%" stop-color="#14b8a6"/>
    </linearGradient>
  </defs>
  <g font-family="{FONT_SANS}">
    <rect width="1160" height="{height}" rx="18" fill="#ffffff" stroke="#e2e8f0" stroke-width="1.5"/>
    <text x="36" y="42" fill="#0f172a" font-size="19" font-weight="800">{esc(title)}</text>
    <text x="36" y="65" fill="#475569" font-size="12.5">{esc(subtitle)}</text>

    <!-- Legend -->
    <rect x="664" y="28" width="12" height="12" rx="3" fill="#ea580c"/>
    <text x="682" y="38.5" fill="#334155" font-size="11.5" font-weight="600">{esc(leg_rust)}</text>
    <rect x="818" y="28" width="12" height="12" rx="3" fill="#0d9488"/>
    <text x="836" y="38.5" fill="#334155" font-size="11.5" font-weight="600">{esc(leg_py)}</text>
    <rect x="1002" y="26" width="16" height="16" rx="4" fill="#eef2ff" stroke="#6366f1" stroke-width="1"/>
    <text x="1024" y="38.5" fill="#4338ca" font-size="11.5" font-weight="600">{esc(leg_gpl)}</text>
'''
    ]

    x0 = 420.0
    bw = 500.0
    max_log = math.log10(800.0)
    y_axis_top = 104
    y_axis_bot = height - 34

    for tick in (1, 3, 10, 30, 100, 300, 629):
        tx = x0 + bw * (math.log10(tick) / max_log)
        parts.append(
            f'    <line x1="{tx:.1f}" y1="{y_axis_top}" x2="{tx:.1f}" y2="{y_axis_bot}" stroke="#e2e8f0" stroke-width="1" stroke-dasharray="3 3"/>\n'
            f'    <text x="{tx:.1f}" y="{y_axis_top - 8}" text-anchor="middle" fill="#64748b" font-family="{FONT_MONO}" font-size="10.5">{tick}×</text>'
        )

    cur_y = 114.0
    for g_en, g_zh, rows in BENCH_GROUPS:
        g_lbl = g_zh if zh else g_en
        parts.append(
            f'    <rect x="32" y="{cur_y:.1f}" width="1096" height="24" rx="5" fill="#f1f5f9"/>\n'
            f'    <text x="42" y="{cur_y + 16:.1f}" fill="#0f766e" font-size="11.5" font-weight="700" letter-spacing="0.4">{esc(g_lbl.upper() if not zh else g_lbl)}</text>'
        )
        cur_y += 30.0
        for r_en, r_zh, timing, sp, kind, lic in rows:
            r_lbl = r_zh if zh else r_en
            bar_w = bw * (math.log10(sp) / max_log)
            fill = "url(#b-rust)" if kind == "rust" else "url(#b-py)"
            pill_bg = "#fff7ed" if kind == "rust" else "#f0fdfa"
            pill_bd = "#fdba74" if kind == "rust" else "#5eead4"
            pill_fg = "#c2410c" if kind == "rust" else "#0f766e"

            parts.append(
                f'    <text x="42" y="{cur_y + 13:.1f}" fill="#1e293b" font-size="12" font-weight="500">{esc(r_lbl)}</text>'
            )
            if lic:
                lx = 360
                parts.append(
                    f'    <rect x="{lx}" y="{cur_y + 1:.1f}" width="46" height="16" rx="4" fill="#eef2ff" stroke="#818cf8" stroke-width="0.9"/>\n'
                    f'    <text x="{lx + 23}" y="{cur_y + 12.2:.1f}" text-anchor="middle" fill="#4338ca" font-family="{FONT_MONO}" font-size="9.5" font-weight="700">{esc(lic)}</text>'
                )
            parts.append(
                f'    <rect x="{x0:.1f}" y="{cur_y + 2:.1f}" width="{bw:.1f}" height="14" rx="3.5" fill="#f8fafc" stroke="#e2e8f0" stroke-width="0.6"/>\n'
                f'    <rect x="{x0:.1f}" y="{cur_y + 2:.1f}" width="{bar_w:.1f}" height="14" rx="3.5" fill="{fill}"/>\n'
                f'    <text x="936" y="{cur_y + 12.8:.1f}" fill="#475569" font-family="{FONT_MONO}" font-size="10.8">{esc(timing)}</text>\n'
                f'    <rect x="1062" y="{cur_y - 0.5:.1f}" width="62" height="19" rx="5.5" fill="{pill_bg}" stroke="{pill_bd}" stroke-width="1"/>\n'
                f'    <text x="1093" y="{cur_y + 12.8:.1f}" text-anchor="middle" fill="{pill_fg}" font-family="{FONT_MONO}" font-size="11" font-weight="700">{sp:.1f}×</text>'
            )
            cur_y += 33.0
        cur_y += 6.0

    footer = (
        "基准环境：Linux x86-64 4 vCPU，Python 3.13.18，NumPy 2.5.5，Release 编译；全部模块经等价对拍测试验证。"
        if zh
        else "Environment: Linux x86-64 4 vCPU, Python 3.13.18, NumPy 2.5.5, --release build; every module passes upstream parity tests."
    )
    parts.append(
        f'    <text x="36" y="{height - 14}" fill="#64748b" font-size="11">{esc(footer)}</text>\n  </g>\n</svg>\n'
    )
    return "\n".join(parts)


# ---------------------------------------------------------------------------
# 3. 334-Library Catalog Triage Funnel (catalog-funnel.svg / .zh.svg)
# ---------------------------------------------------------------------------

CATALOG_CATS = [
    ("Accelerated by bio-rs", "bio-rs 已加速", 21, "#0d9488", "#ffffff"),
    ("Profiled & Left Alone", "实测后决定不做", 28, "#475569", "#ffffff"),
    ("Already Ships Rust", "上游已含 Rust", 16, "#ea580c", "#ffffff"),
    ("Compiled Core (C/C++/Cython)", "核心已编译 (C/C++/Cython)", 66, "#2563eb", "#ffffff"),
    ("Pipelines / NumPy / Numba", "流程或 NumPy/Numba 受限", 92, "#4f46e5", "#ffffff"),
    ("Deep Learning / GPU", "深度学习 / GPU 张量计算", 40, "#7c3aed", "#ffffff"),
    ("Web / Workflow / Vis / Thin I/O", "网络 / 工作流 / 可视化 / 薄封装", 71, "#94a3b8", "#0f172a"),
]


def build_funnel_svg(lang: str) -> str:
    zh = lang == "zh"
    total = sum(c[2] for c in CATALOG_CATS)
    assert total == 334
    title = "334 个生物学 Python 库全景分流筛选" if zh else "Systematic Triage of All 334 Biology Python Libraries"
    subtitle = (
        "基于 PyPI 发行包、源码结构分析与真实热点耗时剖析 —— 只将真正受限于纯 Python 循环的模块迁往 Rust"
        if zh
        else "Categorised from PyPI wheel internals, source AST audits, and real runtime profiling — porting only true pure-Python hot loops"
    )
    bracket_lbl = "49 个 A 级深度实测库（14.7%）：21 已加速 + 28 实测留存" if zh else "49 Profiled in Detail (14.7%): 21 Accelerated + 28 Left Alone"

    parts = [
        f'''<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1160 340" role="img" aria-label="{esc(title)}">
  <title>{esc(title)}</title>
  <g font-family="{FONT_SANS}">
    <rect width="1160" height="340" rx="18" fill="#ffffff" stroke="#e2e8f0" stroke-width="1.5"/>
    <text x="36" y="42" fill="#0f172a" font-size="18.5" font-weight="800">{esc(title)}</text>
    <text x="36" y="65" fill="#475569" font-size="12.5">{esc(subtitle)}</text>
'''
    ]

    bar_x = 40.0
    bar_w = 1080.0
    bar_y = 116.0
    bar_h = 48.0

    # Bracket over first 2 segments (21 + 28 = 49)
    w_prof = (49.0 / total) * bar_w
    parts.append(
        f'    <path d="M {bar_x + 2:.1f} {bar_y - 6:.1f} v -10 h {w_prof - 4:.1f} v 10" fill="none" stroke="#0f766e" stroke-width="2"/>\n'
        f'    <text x="{bar_x:.1f}" y="{bar_y - 22:.1f}" fill="#0f766e" font-size="12" font-weight="700">{esc(bracket_lbl)}</text>'
    )

    cur_x = bar_x
    parts.append(f'    <clipPath id="funnel-bar"><rect x="{bar_x}" y="{bar_y}" width="{bar_w}" height="{bar_h}" rx="10"/></clipPath>')
    parts.append('    <g clip-path="url(#funnel-bar)">')
    for idx, (en_lbl, zh_lbl, count, color, txt_col) in enumerate(CATALOG_CATS):
        seg_w = (count / total) * bar_w
        parts.append(
            f'      <rect x="{cur_x:.2f}" y="{bar_y}" width="{seg_w + 0.5:.2f}" height="{bar_h}" fill="{color}"/>'
        )
        if seg_w >= 42:
            parts.append(
                f'      <text x="{cur_x + seg_w / 2:.1f}" y="{bar_y + 29:.1f}" text-anchor="middle" fill="{txt_col}" font-family="{FONT_MONO}" font-size="13.5" font-weight="800">{count}</text>'
            )
        cur_x += seg_w
    parts.append("    </g>")

    # 7 summary cards in a balanced 4 + 3 grid
    for idx, (en_lbl, zh_lbl, count, color, _) in enumerate(CATALOG_CATS):
        row = idx // 4
        col = idx % 4
        cw = 258
        ch = 56
        if row == 0:
            cx = 40 + col * (cw + 16)
        else:
            cx = 40 + col * (cw + 16)
        cy = 192 + row * 68
        pct = 100.0 * count / total
        lbl = zh_lbl if zh else en_lbl
        parts.append(
            f'    <rect x="{cx}" y="{cy}" width="{cw}" height="{ch}" rx="9" fill="#f8fafc" stroke="#e2e8f0" stroke-width="1"/>\n'
            f'    <rect x="{cx}" y="{cy}" width="6" height="{ch}" rx="3" fill="{color}"/>\n'
            f'    <text x="{cx + 18}" y="{cy + 23}" fill="#0f172a" font-size="12" font-weight="700">{esc(lbl)}</text>\n'
            f'    <text x="{cx + 18}" y="{cy + 43}" fill="#475569" font-family="{FONT_MONO}" font-size="11.5">{count} / {total} ({pct:.1f}%)</text>'
        )

    # 8th total card in row 1 col 3
    tx = 40 + 3 * (258 + 16)
    ty = 192 + 68
    tot_lbl = "目录总计：334 个库" if zh else "Total Catalogued: 334"
    tot_sub = "49 深度实测 (14.7%) · 285 分流归档" if zh else "49 profiled (14.7%) · 285 triaged"
    parts.append(
        f'    <rect x="{tx}" y="{ty}" width="258" height="56" rx="9" fill="#0f172a"/>\n'
        f'    <text x="{tx + 16}" y="{ty + 23}" fill="#f8fafc" font-size="12" font-weight="700">{esc(tot_lbl)}</text>\n'
        f'    <text x="{tx + 16}" y="{ty + 43}" fill="#5eead4" font-family="{FONT_MONO}" font-size="10.4">{esc(tot_sub)}</text>'
    )

    parts.append("  </g>\n</svg>\n")
    return "\n".join(parts)


# ---------------------------------------------------------------------------
# 4. 3-Panel Biophysical & Mathematical Derivation Plots
#    (biophysics-derivation-plots.svg / .zh.svg)
# ---------------------------------------------------------------------------

def raw_charge(counts: tuple[int, ...], ph: float, amide: bool) -> float:
    k, r, h, d, e, c, y = counts
    pos = 0.0
    for cnt, pk in ((1.0, 9.38), (k, 10.67), (r, 12.10), (h, 6.04)):
        cr = 10.0 ** (pk - ph)
        pos += cnt * (cr / (cr + 1.0))
    neg = 0.0
    c_pk = 15.0 if amide else 2.15
    for cnt, pk in ((1.0, c_pk), (d, 3.71), (e, 4.15), (c, 8.14), (y, 10.10)):
        cr = 10.0 ** (ph - pk)
        neg += cnt * (cr / (cr + 1.0))
    return pos - neg


def charge_variance(counts: tuple[int, ...], ph: float, amide: bool) -> float:
    k, r, h, d, e, c, y = counts
    c_pk = 15.0 if amide else 2.15
    var = 0.0
    for cnt, pk in ((1.0, 9.38), (k, 10.67), (r, 12.10), (h, 6.04)):
        cr = 10.0 ** (pk - ph)
        p = cr / (cr + 1.0)
        var += cnt * p * (1.0 - p)
    for cnt, pk in ((1.0, c_pk), (d, 3.71), (e, 4.15), (c, 8.14), (y, 10.10)):
        cr = 10.0 ** (ph - pk)
        p = cr / (cr + 1.0)
        var += cnt * p * (1.0 - p)
    return var


def bisect_pi(counts: tuple[int, ...], amide: bool) -> float:
    lo, hi = 0.0, 14.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if raw_charge(counts, mid, amide) > 0.0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def build_biophysics_svg(lang: str) -> str:
    zh = lang == "zh"
    title = "生物物理与离散数学机理验证图（由源码精确方程实时计算）" if zh else "Computed Biophysical & Numerical Foundations (Generated Directly from Kernel Equations)"

    # Panel A data: Magainin-2 (GIGKFLHSAKKFGKAFVGEIMNS)
    # K=4, R=0, H=1, D=0, E=1, C=0, Y=0
    mag2_counts = (4, 0, 1, 0, 1, 0, 0)
    phs = np.linspace(0.0, 14.0, 281)
    q_free = np.array([raw_charge(mag2_counts, float(ph), False) for ph in phs])
    q_amid = np.array([raw_charge(mag2_counts, float(ph), True) for ph in phs])
    var_free = np.array([charge_variance(mag2_counts, float(ph), False) for ph in phs])
    pi_free = bisect_pi(mag2_counts, False)
    pi_amid = bisect_pi(mag2_counts, True)

    # Panel B data: Magainin-2 first 18 aa on alpha-helical wheel
    mag2_18 = "GIGKFLHSAKKFGKAFVG"
    hydrophobic = set("AFGILMPVW")  # standard nonpolar set; Magainin-2 exhibits crisp amphipathic separation

    # Panel C data: Hypergeometric log-PMF for table [[18, 382], [82, 19518]]
    N_tot, K_pop, n_draw, a_obs = 20000, 400, 100, 18
    ks = np.arange(0, 27)
    log_p = hypergeom.logpmf(ks, N_tot, K_pop, n_draw)
    log_pa = float(hypergeom.logpmf(a_obs, N_tot, K_pop, n_draw))
    delta_ln = log_p - log_pa
    mode_k = int((n_draw + 1) * (K_pop + 1) / (N_tot + 2))  # = 2

    parts = [
        f'''<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1160 440" role="img" aria-label="{esc(title)}">
  <title>{esc(title)}</title>
  <g font-family="{FONT_SANS}">
    <rect width="1160" height="440" rx="18" fill="#ffffff" stroke="#e2e8f0" stroke-width="1.5"/>
    <text x="28" y="34" fill="#0f172a" font-size="16" font-weight="800">{esc(title)}</text>
'''
    ]

    # ---- Panel A: Electrostatics ----
    ax0, ay0, aw, ah = 24, 52, 360, 366
    pa_title = "A. 多肽静电滴定与涨落方差 (br-modlamp)" if zh else "A. Peptide Electrostatics (br-modlamp)"
    pa_sub = "Magainin-2: -dQ/dpH = ln(10)·Var(Q) > 0"
    parts.append(
        f'    <rect x="{ax0}" y="{ay0}" width="{aw}" height="{ah}" rx="12" fill="#f8fafc" stroke="#e2e8f0" stroke-width="1"/>\n'
        f'    <text x="{ax0 + 16}" y="{ay0 + 24}" fill="#0f172a" font-size="13" font-weight="700">{esc(pa_title)}</text>\n'
        f'    <text x="{ax0 + 16}" y="{ay0 + 42}" fill="#475569" font-family="{FONT_MONO}" font-size="10.5">{esc(pa_sub)}</text>'
    )
    px0, pw, py_top, ph_h = ax0 + 48, 290, ay0 + 62, 232
    # map ph in [0,14] -> px0..px0+pw ; Q in [-2.5, 6.5] -> py_top+ph_h .. py_top
    q_min, q_max = -2.5, 6.5

    def map_pa(ph: float, q: float) -> tuple[float, float]:
        return px0 + (ph / 14.0) * pw, py_top + ((q_max - q) / (q_max - q_min)) * ph_h

    # Grid & zero charge line
    for qg in (-2, 0, 2, 4, 6):
        _, gy = map_pa(0.0, float(qg))
        stroke = "#64748b" if qg == 0 else "#e2e8f0"
        dash = 'stroke-dasharray="4 3"' if qg == 0 else ""
        parts.append(
            f'    <line x1="{px0}" y1="{gy:.1f}" x2="{px0 + pw}" y2="{gy:.1f}" stroke="{stroke}" stroke-width="1" {dash}/>\n'
            f'    <text x="{px0 - 7}" y="{gy + 3.5:.1f}" text-anchor="end" fill="#64748b" font-family="{FONT_MONO}" font-size="9.5">{qg:+d}</text>'
        )
    for pht in (0, 2, 4, 6, 8, 10, 12, 14):
        gx, _ = map_pa(float(pht), 0.0)
        parts.append(
            f'    <line x1="{gx:.1f}" y1="{py_top}" x2="{gx:.1f}" y2="{py_top + ph_h}" stroke="#e2e8f0" stroke-width="0.8"/>\n'
            f'    <text x="{gx:.1f}" y="{py_top + ph_h + 15}" text-anchor="middle" fill="#64748b" font-family="{FONT_MONO}" font-size="9.5">{pht}</text>'
        )

    # Shaded Var(Q) scaled nicely from bottom baseline Q=-2.5
    var_pts = [f"{px0:.1f},{py_top + ph_h:.1f}"]
    for ph, v in zip(phs, var_free):
        vx, _ = map_pa(float(ph), 0.0)
        _, vy = map_pa(float(ph), -2.5 + 2.4 * float(v))
        var_pts.append(f"{vx:.1f},{vy:.1f}")
    var_pts.append(f"{px0 + pw:.1f},{py_top + ph_h:.1f}")
    parts.append(f'    <polygon points="{" ".join(var_pts)}" fill="#14b8a6" fill-opacity="0.18"/>')

    # Curves
    pts_free = " ".join(f"{map_pa(float(p), float(q))[0]:.1f},{map_pa(float(p), float(q))[1]:.1f}" for p, q in zip(phs, q_free))
    pts_amid = " ".join(f"{map_pa(float(p), float(q))[0]:.1f},{map_pa(float(p), float(q))[1]:.1f}" for p, q in zip(phs, q_amid))
    parts.append(
        f'    <polyline points="{pts_amid}" fill="none" stroke="#ea580c" stroke-width="2.2" stroke-dasharray="5 3"/>\n'
        f'    <polyline points="{pts_free}" fill="none" stroke="#0f766e" stroke-width="2.5"/>'
    )

    # pI markers
    pif_x, pif_y = map_pa(pi_free, 0.0)
    pia_x, pia_y = map_pa(pi_amid, 0.0)
    parts.append(
        f'    <circle cx="{pif_x:.1f}" cy="{pif_y:.1f}" r="4.5" fill="#0f766e" stroke="#ffffff" stroke-width="1.5"/>\n'
        f'    <circle cx="{pia_x:.1f}" cy="{pia_y:.1f}" r="4.5" fill="#ea580c" stroke="#ffffff" stroke-width="1.5"/>\n'
        f'    <text x="{pif_x - 8:.1f}" y="{pif_y - 10:.1f}" text-anchor="end" fill="#0f766e" font-family="{FONT_MONO}" font-size="9.5" font-weight="700">pI={pi_free:.2f}</text>\n'
        f'    <text x="{pia_x + 4:.1f}" y="{pia_y - 16:.1f}" fill="#ea580c" font-family="{FONT_MONO}" font-size="9.5" font-weight="700">pI*={pi_amid:.2f}</text>\n'
        f'    <text x="{px0 + pw / 2}" y="{py_top + ph_h + 33}" text-anchor="middle" fill="#334155" font-size="10.5" font-weight="600">pH</text>\n'
        f'    <text x="{ax0 + 16}" y="{py_top + ph_h / 2}" transform="rotate(-90 {ax0 + 16} {py_top + ph_h / 2})" text-anchor="middle" fill="#334155" font-size="10.5" font-weight="600">{"净电荷 Q(pH)" if zh else "Net Charge Q(pH)"}</text>'
    )
    leg_a1 = "游离端 (-COO⁻)" if zh else "Free C-term"
    leg_a2 = "酰胺化 (-CONH₂)" if zh else "Amidated"
    leg_a3 = "涨落方差 Var(Q)" if zh else "Var(Q) ~ -dQ/dpH"
    parts.append(
        f'    <line x1="{ax0 + 24}" y1="{ay0 + 347}" x2="{ax0 + 42}" y2="{ay0 + 347}" stroke="#0f766e" stroke-width="2.5"/>\n'
        f'    <text x="{ax0 + 47}" y="{ay0 + 350}" fill="#334155" font-size="10">{esc(leg_a1)}</text>\n'
        f'    <line x1="{ax0 + 140}" y1="{ay0 + 347}" x2="{ax0 + 158}" y2="{ay0 + 347}" stroke="#ea580c" stroke-width="2.2" stroke-dasharray="4 2"/>\n'
        f'    <text x="{ax0 + 163}" y="{ay0 + 350}" fill="#334155" font-size="10">{esc(leg_a2)}</text>\n'
        f'    <rect x="{ax0 + 258}" y="{ay0 + 341}" width="12" height="10" rx="2" fill="#14b8a6" fill-opacity="0.35"/>\n'
        f'    <text x="{ax0 + 274}" y="{ay0 + 350}" fill="#334155" font-size="10">{esc(leg_a3)}</text>'
    )

    # ---- Panel B: Helical Wheel Z_18 ----
    bx0, by0, bw2, bh2 = 398, 52, 364, 366
    pb_title = "B. α-螺旋轮群同构 ℤ₁₈ (br-modlamp)" if zh else "B. α-Helical Wheel Group ℤ₁₈ (br-modlamp)"
    pb_sub = "θ_n = (100°·n) mod 360° · ORDER[m] ≡ 11m (mod 18)"
    parts.append(
        f'    <rect x="{bx0}" y="{by0}" width="{bw2}" height="{bh2}" rx="12" fill="#f8fafc" stroke="#e2e8f0" stroke-width="1"/>\n'
        f'    <text x="{bx0 + 16}" y="{by0 + 24}" fill="#0f172a" font-size="13" font-weight="700">{esc(pb_title)}</text>\n'
        f'    <text x="{bx0 + 16}" y="{by0 + 42}" fill="#475569" font-family="{FONT_MONO}" font-size="10.2">{esc(pb_sub)}</text>'
    )
    wcx, wcy, wr = bx0 + bw2 / 2.0, by0 + 196.0, 108.0
    parts.append(
        f'    <circle cx="{wcx}" cy="{wcy}" r="{wr}" fill="none" stroke="#cbd5e1" stroke-width="1.2" stroke-dasharray="4 3"/>\n'
        f'    <circle cx="{wcx}" cy="{wcy}" r="18" fill="#ffffff" stroke="#cbd5e1" stroke-width="1"/>\n'
        f'    <text x="{wcx}" y="{wcy + 4}" text-anchor="middle" fill="#475569" font-family="{FONT_MONO}" font-size="10" font-weight="700">100°</text>'
    )

    # Compute exact wheel positions for n = 0..17 (angle 0 deg at top, clockwise)
    # Note: ORDER[m] = (11*m)%18 steps around wheel by +20 deg = (100*ORDER[m]) % 360.
    coords_b = []
    for n in range(18):
        ang_deg = (100 * n) % 360
        rad = math.radians(ang_deg - 90.0)
        coords_b.append((wcx + wr * math.cos(rad), wcy + wr * math.sin(rad), ang_deg))

    # Highlight contiguous hydrophobic arc across Magainin-2's hydrophobic face!
    # Check hydrophobic slots on the 18-wheel: slots m in 0..17 correspond to ORDER[m] = (11*m)%18
    order = [(11 * m) % 18 for m in range(18)]
    is_hyd = [mag2_18[order[m]] in hydrophobic for m in range(18)]
    # Find longest contiguous run of True on cyclic Z_18
    best_len, best_start = 0, 0
    for s in range(18):
        ln = 0
        while ln < 18 and is_hyd[(s + ln) % 18]:
            ln += 1
        if ln > best_len:
            best_len, best_start = ln, s
    # Draw arc highlight wedge outside wr
    a_start = best_start * 20.0 - 8.0
    a_end = (best_start + best_len - 1) * 20.0 + 8.0
    r_arc = wr + 20.0
    x_as = wcx + r_arc * math.cos(math.radians(a_start - 90.0))
    y_as = wcy + r_arc * math.sin(math.radians(a_start - 90.0))
    x_ae = wcx + r_arc * math.cos(math.radians(a_end - 90.0))
    y_ae = wcy + r_arc * math.sin(math.radians(a_end - 90.0))
    large_arc = 1 if (a_end - a_start) > 180 else 0
    parts.append(
        f'    <path d="M {x_as:.1f} {y_as:.1f} A {r_arc:.1f} {r_arc:.1f} 0 {large_arc} 1 {x_ae:.1f} {y_ae:.1f}" '
        f'fill="none" stroke="#ea580c" stroke-width="5" stroke-opacity="0.35" stroke-linecap="round"/>'
    )

    # Draw helical backbone chords n -> n+1
    for n in range(17):
        x1, y1, _ = coords_b[n]
        x2, y2, _ = coords_b[n + 1]
        parts.append(
            f'    <line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" stroke="#94a3b8" stroke-opacity="0.45" stroke-width="1"/>'
        )

    # Draw residue nodes
    for n, (nx, ny, ang) in enumerate(coords_b):
        aa = mag2_18[n]
        hyd = aa in hydrophobic
        fill = "#ea580c" if hyd else "#0d9488"
        parts.append(
            f'    <circle cx="{nx:.1f}" cy="{ny:.1f}" r="11.5" fill="{fill}" stroke="#ffffff" stroke-width="1.5"/>\n'
            f'    <text x="{nx:.1f}" y="{ny + 3.5:.1f}" text-anchor="middle" fill="#ffffff" font-family="{FONT_MONO}" font-size="9.5" font-weight="700">{aa}{n + 1}</text>'
        )

    arc_deg = best_len * 20
    leg_b1 = f"疏水残基 (最大连续弧 {arc_deg}°)" if zh else f"Nonpolar (max ARC = {arc_deg}°)"
    leg_b2 = "极性/带电残基 (K, H, S)" if zh else "Polar/Charged (K, H, S)"
    parts.append(
        f'    <circle cx="{bx0 + 34}" cy="{by0 + 346}" r="5" fill="#ea580c"/>\n'
        f'    <text x="{bx0 + 44}" y="{by0 + 350}" fill="#334155" font-size="10">{esc(leg_b1)}</text>\n'
        f'    <circle cx="{bx0 + 216}" cy="{by0 + 346}" r="5" fill="#0d9488"/>\n'
        f'    <text x="{bx0 + 226}" y="{by0 + 350}" fill="#334155" font-size="10">{esc(leg_b2)}</text>'
    )

    # ---- Panel C: Hypergeometric Log-Concavity ----
    cx0, cy0, cw2, ch2 = 776, 52, 360, 366
    pc_title = "C. 超几何对数凹性与误差界 (br-fisher)" if zh else "C. Hypergeometric Log-Concavity (br-fisher)"
    pc_sub = f"N={N_tot}, n₁={K_pop}, n={n_draw}, a={a_obs}, mode k*={mode_k}"
    parts.append(
        f'    <rect x="{cx0}" y="{cy0}" width="{cw2}" height="{ch2}" rx="12" fill="#f8fafc" stroke="#e2e8f0" stroke-width="1"/>\n'
        f'    <text x="{cx0 + 16}" y="{cy0 + 24}" fill="#0f172a" font-size="13" font-weight="700">{esc(pc_title)}</text>\n'
        f'    <text x="{cx0 + 16}" y="{cy0 + 42}" fill="#475569" font-family="{FONT_MONO}" font-size="10.2">{esc(pc_sub)}</text>'
    )

    gx0, gw, gy_top, gh = cx0 + 50, 288, cy0 + 62, 232
    y_min, y_max = -20.0, 42.0

    def map_pc(k: float, v: float) -> tuple[float, float]:
        return gx0 + (k / 26.0) * gw, gy_top + ((y_max - v) / (y_max - y_min)) * gh

    for yv in (-15, 0, 15, 30):
        _, yy = map_pc(0.0, float(yv))
        stroke = "#475569" if yv == 0 else "#e2e8f0"
        dash = 'stroke-dasharray="4 3"' if yv == 0 else ""
        parts.append(
            f'    <line x1="{gx0}" y1="{yy:.1f}" x2="{gx0 + gw}" y2="{yy:.1f}" stroke="{stroke}" stroke-width="1" {dash}/>\n'
            f'    <text x="{gx0 - 7}" y="{yy + 3.5:.1f}" text-anchor="end" fill="#64748b" font-family="{FONT_MONO}" font-size="9.5">{yv:+d}</text>'
        )
    for kv in (0, 5, 10, 15, 20, 25):
        kx, _ = map_pc(float(kv), 0.0)
        parts.append(
            f'    <line x1="{kx:.1f}" y1="{gy_top}" x2="{kx:.1f}" y2="{gy_top + gh}" stroke="#e2e8f0" stroke-width="0.8"/>\n'
            f'    <text x="{kx:.1f}" y="{gy_top + gh + 15}" text-anchor="middle" fill="#64748b" font-family="{FONT_MONO}" font-size="9.5">{kv}</text>'
        )

    # Certified decision guard band around y=0 (visualized schematic width +-1.8 units with explicit note)
    _, y_btop = map_pc(0.0, 2.2)
    _, y_bbot = map_pc(0.0, -2.2)
    parts.append(
        f'    <rect x="{gx0}" y="{y_btop:.1f}" width="{gw}" height="{y_bbot - y_btop:.1f}" fill="#f59e0b" fill-opacity="0.22"/>'
    )

    curve_c = " ".join(f"{map_pc(float(k), float(v))[0]:.1f},{map_pc(float(k), float(v))[1]:.1f}" for k, v in zip(ks, delta_ln))
    parts.append(f'    <polyline points="{curve_c}" fill="none" stroke="#4f46e5" stroke-width="2.5"/>')

    # Mode, observed a=18, and opposite tail crossing k=0
    mx, my = map_pc(float(mode_k), float(delta_ln[mode_k]))
    ox, oy = map_pc(float(a_obs), 0.0)
    zx, zy = map_pc(0.0, float(delta_ln[0]))
    parts.append(
        f'    <circle cx="{mx:.1f}" cy="{my:.1f}" r="4.5" fill="#4f46e5" stroke="#ffffff" stroke-width="1.5"/>\n'
        f'    <text x="{mx + 2:.1f}" y="{my - 12:.1f}" fill="#4338ca" font-family="{FONT_MONO}" font-size="9.5" font-weight="700">mode k*={mode_k}</text>\n'
        f'    <circle cx="{ox:.1f}" cy="{oy:.1f}" r="4.5" fill="#ea580c" stroke="#ffffff" stroke-width="1.5"/>\n'
        f'    <text x="{ox + 7:.1f}" y="{oy - 8:.1f}" fill="#c2410c" font-family="{FONT_MONO}" font-size="9.5" font-weight="700">a={a_obs}</text>\n'
        f'    <circle cx="{zx:.1f}" cy="{zy:.1f}" r="4" fill="#0d9488" stroke="#ffffff" stroke-width="1.2"/>\n'
        f'    <text x="{zx + 8:.1f}" y="{zy + 14:.1f}" fill="#0f766e" font-family="{FONT_MONO}" font-size="9" font-weight="600">k=0 (&gt;a)</text>\n'
        f'    <text x="{gx0 + gw / 2}" y="{gy_top + gh + 33}" text-anchor="middle" fill="#334155" font-size="10.5" font-weight="600">{"超几何计数 k" if zh else "Hypergeometric count k"}</text>\n'
        f'    <text x="{cx0 + 16}" y="{gy_top + gh / 2}" transform="rotate(-90 {cx0 + 16} {gy_top + gh / 2})" text-anchor="middle" fill="#334155" font-size="10.5" font-weight="600">ln P(k) - ln P(a)</text>'
    )
    band_lbl = "安全误差带 ±(10⁻⁷ + 2e_k)（示意放大）" if zh else "Guard band ±(10⁻⁷ + 2e_k) (exaggerated)"
    parts.append(
        f'    <rect x="{cx0 + 36}" y="{cy0 + 341}" width="12" height="10" rx="2" fill="#f59e0b" fill-opacity="0.35"/>\n'
        f'    <text x="{cx0 + 54}" y="{cy0 + 350}" fill="#334155" font-size="10">{esc(band_lbl)}</text>'
    )

    parts.append("  </g>\n</svg>\n")
    return "\n".join(parts)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="fail if a committed SVG differs from the generated output")
    args = parser.parse_args()
    generators = {
        "hero-preview.svg": build_hero_svg("en"),
        "hero-preview.zh.svg": build_hero_svg("zh"),
        "benchmarks-speedup.svg": build_benchmarks_svg("en"),
        "benchmarks-speedup.zh.svg": build_benchmarks_svg("zh"),
        "catalog-funnel.svg": build_funnel_svg("en"),
        "catalog-funnel.zh.svg": build_funnel_svg("zh"),
        "biophysics-derivation-plots.svg": build_biophysics_svg("en"),
        "biophysics-derivation-plots.zh.svg": build_biophysics_svg("zh"),
    }
    if not args.check:
        ASSETS.mkdir(parents=True, exist_ok=True)
    stale = []
    for name, content in generators.items():
        out = ASSETS / name
        data = content.encode("utf-8")
        if args.check:
            if not out.is_file() or out.read_bytes() != data:
                stale.append(str(out.relative_to(ROOT)))
        else:
            out.write_bytes(data)
            print(f"wrote {out.relative_to(ROOT)} ({len(data):,} bytes)")
    if stale:
        raise SystemExit("Stale SVG assets: " + ", ".join(stale))
    if args.check:
        print(f"Verified {len(generators)} generated SVG assets")


if __name__ == "__main__":
    main()
