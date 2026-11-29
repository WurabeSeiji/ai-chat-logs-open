#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Part X（第 3 手：J_3(O) 3 世代連成からの自発的 CP 破れ、PMNS/CKM 2 相分離、
第 2 結合定数 κ_2 の概略値、および第 3 ロック機構の必要性）の日英 TeX 生成スクリプト（目次・2 図付き）。
"""
import sys, pathlib, subprocess, re, shutil

src = pathlib.Path(sys.argv[1]).resolve()
BB = {"ℂ": "$\\mathbb{C}$", "ℍ": "$\\mathbb{H}$", "𝕆": "$\\mathbb{O}$", "𝕊": "$\\mathbb{S}$", "ℤ": "$\\mathbb{Z}$", "ℝ": "$\\mathbb{R}$"}


def bb(s):
    for k, v in BB.items():
        s = s.replace(k, v)
    return s


def prep(name, title, subtitle, author, date_plain, date_fmt, out, figdir):
    text = (src / name).read_text(encoding="utf-8")
    m = re.search(r"Version DOI[：:]\*\*\s*(10\.5281/zenodo\.\d+)", text)
    date = date_fmt % m.group(1) if m else date_plain
    md = text.splitlines()
    assert md[0].startswith("# ") and md[1].startswith("## ")
    sep_idx = md.index("---")
    head = md[2:sep_idx]
    head = [
        l.rstrip() + "\\"
        if l.startswith("**") and i < len(head) - 1 and head[i + 1].startswith("**")
        else l
        for i, l in enumerate(head)
    ]
    body = (
        "\n".join(head + md[sep_idx:])
        .replace("──", "――")
        .replace("ℓ", "$\\ell$")
        .replace("≅", "$\\cong$")
        .replace("→", "$\\to$")
        .replace("↔", "$\\leftrightarrow$")
    )
    pathlib.Path(figdir).mkdir(exist_ok=True)

    def fig(mm):
        cap = mm.group(1).strip()
        rel = mm.group(2).strip()
        png_src = src / rel
        assert png_src.exists(), f"Missing figure: {png_src}"
        png_dst = pathlib.Path(figdir) / png_src.name
        shutil.copy2(png_src, png_dst)
        return "![%s](%s){width=96%%}" % (cap, png_dst)

    body, n = re.subn(r"!\[([^\n]+)\]\(([^)]+\.png)\)", fig, body)
    assert n == 2, f"Expected 2 figures, found {n}"
    body = bb(body)
    yaml = "---\ntitle: '%s'\nsubtitle: '%s'\nauthor: '%s'\ndate: '%s'\n---\n\n" % (
        bb(title),
        bb(subtitle),
        author,
        date,
    )
    pathlib.Path(out).write_text(yaml + body, encoding="utf-8")


prep(
    "三次元正方配列の三角形ループ積におけるJ3O三世代CP破れと第2結合定数_Part10.md",
    "三次元正方配列の三角形ループ積における $J_3(\\mathbb{O})$ 3 世代連成からの自発的 CP 破れ、PMNS/CKM 2 相分離、第 2 結合定数 $\\kappa_2$ の概略値、および第 3 ロック機構の必要性（Part X）",
    "― 純粋実テンソルからの Jarlskog 不変量 $J_{\\mathrm{CP}} \\neq 0$ 創発、$\\kappa = 5/8$ での PMNS／CKM 急転移、Part IX ゲージ共鳴窓との二重拘束一致、および $\\kappa_2 \\approx 0.11\\text{–}0.30$ の定量評価 ―",
    "木原 範昭（株式会社WFシステム）　ORCID 0009-0004-6753-4020",
    "2026年11月29日",
    "2026年11月29日　Version DOI %s",
    "ja.md",
    "figs_ja",
)
prep(
    "triangle_loop_j3o_cp_kappa2_part10_en.md",
    "Spontaneous Complex CP Violation, PMNS/CKM Two-Phase Split, Estimate of the Second Coupling Constant $\\kappa_2$, and the Need for a Third Locking Mechanism in 3-Generation $J_3(\\mathbb{O})$ Triangle-Loop Dynamics (Part X)",
    "― Emergent Jarlskog Invariant $J_{\\mathrm{CP}} \\neq 0$ from a Real 3D Tensor, Sharp PMNS/CKM Transition at $\\kappa = 5/8$, Double-Constraint Overlap with the Part IX Gauge Window, and Quantitative Estimate $\\kappa_2 \\approx 0.11\\text{–}0.30$ ―",
    "Noriaki Kihara (WF System Co., Ltd.)  ORCID 0009-0004-6753-4020",
    "November 29, 2026",
    "November 29, 2026  Version DOI %s",
    "en.md",
    "figs_en",
)

common = [
    "-s",
    "-f",
    "markdown",
    "--toc",
    "--toc-depth=2",
    "--top-level-division=section",
    "-V",
    "papersize=a4",
    "-V",
    "geometry:margin=20mm",
    "-V",
    "mainfont=DejaVu Serif",
    "-V",
    "sansfont=DejaVu Sans",
    "-V",
    "monofont=DejaVu Sans Mono",
    "-V",
    "colorlinks=true",
    "-V",
    "header-includes=\\usepackage{xurl}",
]
subprocess.run(
    ["/opt/homebrew/bin/pandoc", "ja.md", "-o", "ja.tex", "-V", "documentclass=ltjsarticle"] + common,
    check=True,
)
subprocess.run(
    [
        "/opt/homebrew/bin/pandoc",
        "en.md",
        "-o",
        "en.tex",
        "-V",
        "documentclass=article",
        "-V",
        "header-includes=\\usepackage{luatexja}",
    ]
    + common,
    check=True,
)
for fn in ["ja.tex", "en.tex"]:
    s = pathlib.Path(fn).read_text(encoding="utf-8")
    s = re.sub(r"\\begin\{figure\}(\[[^\]]*\])?", r"\\begin{figure}[H]", s)
    if "\\usepackage{float}" not in s:
        s = s.replace("\\usepackage{xurl}", "\\usepackage{xurl}\n\\usepackage{float}")
    pathlib.Path(fn).write_text(s, encoding="utf-8")
print("Generated ja.tex and en.tex successfully.")
