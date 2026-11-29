#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Part XI（第 4 手：248D E_8 と全 5 例外リー群の Tri(f) 厳密結晶定理、普遍固有値 7/5 による選択的 SSB、
無パラメータ SECTOR-LOCK 三重拘束交差窓、および G_2 × F_4 レプトン窓監査）の日英 TeX 生成スクリプト。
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
    "三次元正方配列の三角形ループ積におけるE8厳密結晶定理と三重拘束ロック窓_Part11.md",
    "三次元正方配列の三角形ループ積における 248 次元 $E_8$ の $\\mathrm{Tri}(f)$ 厳密結晶定理、普遍固有値 $7/5$ による選択的自発対称性破れ、無パラメータ SECTOR-LOCK 三重拘束交差窓、および $G_2 \\times F_4$ レプトン窓監査（Part XI）",
    "― 全 5 例外リー群の $\\mathrm{Tri}(f) = -\\frac{h^\\vee}{2} f$ コンプリート、$SO(16)$ 安定 vs $E_6 \\times SU(3)_{\\mathrm{gen}}$・$G_2 \\times F_4$ 不安定の普遍スペクトル、解析臨界 $\\kappa_c = 0.638503$ による極狭三重交差 $\\kappa_q \\in [0.6400, 0.6415]$、および $\\kappa_1 \\in [0.470, 0.497]$ 孤立窓候補 ―",
    "木原 範昭（株式会社WFシステム）　ORCID 0009-0004-6753-4020",
    "2026年11月29日",
    "2026年11月29日　Version DOI %s",
    "ja.md",
    "figs_ja",
)
prep(
    "triangle_loop_e8_crystal_triple_lock_part11_en.md",
    "248D $E_8$ $\\mathrm{Tri}(f)$ Exact Crystal Theorem, Selective Spontaneous Symmetry Breaking via Universal Eigenvalue $7/5$, Parameter-Free SECTOR-LOCK Triple-Constraint Intersection, and $G_2 \\times F_4$ Lepton-Window Audit (Part XI)",
    "― All Five Exceptional Lie Algebras in $\\mathrm{Tri}(f) = -\\frac{h^\\vee}{2} f$, Universal $SO(16)$-Stable vs. $E_6 \\times SU(3)_{\\mathrm{gen}}$ / $G_2 \\times F_4$-Unstable Spectrum, Analytic $\\kappa_c = 0.638503$ Narrow Triple Window $\\kappa_q \\in [0.6400, 0.6415]$, and $\\kappa_1 \\in [0.470, 0.497]$ Candidate ―",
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
