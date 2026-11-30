#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
速報 A・速報 B の日英 TeX / PDF 生成スクリプト（build_tex_summary_20261130.py と同じ方式）。
md → (前処理) → pandoc → LuaLaTeX（2 回）。作業は build_rapidAB/ で行い、完成した .tex/.pdf を
このフォルダへ md と同名でコピーする。

使い方: python3 build_tex_rapidAB.py
"""
import pathlib
import re
import shutil
import subprocess

HERE = pathlib.Path(__file__).resolve().parent
WORK = HERE / "build_rapidAB"
WORK.mkdir(exist_ok=True)
PANDOC = shutil.which("pandoc") or "/opt/homebrew/bin/pandoc"
LUALATEX = shutil.which("lualatex") or "/Library/TeX/texbin/lualatex"
BB = {"ℂ": "$\\mathbb{C}$", "ℍ": "$\\mathbb{H}$", "𝕆": "$\\mathbb{O}$", "𝕊": "$\\mathbb{S}$", "ℤ": "$\\mathbb{Z}$", "ℝ": "$\\mathbb{R}$"}

DOCS = [
    dict(md="三次元正方配列の三角形ループ積におけるシュア・カシミール安定性定理とE8の直積分裂_速報A_20261130.md", lang="ja"),
    dict(md="triangle_loop_schur_casimir_theorem_e8_product_splitting_rapidA_en.md", lang="en"),
    dict(md="三角形ループ積と別の3次自己縮約の比較_四面体テンソル模型・メロン型・216変種_速報B_20261130.md", lang="ja"),
    dict(md="triangle_loop_vs_tetrahedral_melonic_216variants_rapidB_en.md", lang="en"),
]


def bb(s):
    for k, v in BB.items():
        s = s.replace(k, v)
    return s


def prep(doc, stem):
    text = (HERE / doc["md"]).read_text(encoding="utf-8")
    md = text.splitlines()
    assert md[0].startswith("# ") and md[1].startswith("## ")
    title = md[0][2:].strip()
    subtitle = md[1][3:].strip()
    vdoi = re.search(r"Version DOI[：:]\*\*\s*(10\.5281/zenodo\.\d+)", text).group(1)
    if doc["lang"] == "ja":
        author = "木原 範昭（株式会社WFシステム）　ORCID 0009-0004-6753-4020"
        date = "2026年11月30日　Version DOI %s" % vdoi
    else:
        author = "Noriaki Kihara (WF System Co., Ltd.)  ORCID 0009-0004-6753-4020"
        date = "November 30, 2026  Version DOI %s" % vdoi
    sep = md.index("---")
    head = md[2:sep]
    head = [l.rstrip() + "\\" if l.startswith("**") and i < len(head) - 1 and head[i + 1].startswith("**") else l
            for i, l in enumerate(head)]
    body = "\n".join(head + md[sep:])
    for a, b in [("→", "$\\to$"), ("≤", "$\\le$"), ("≥", "$\\ge$"), ("≈", "$\\approx$"), ("×", "$\\times$"),
                 ("⊃", "$\\supset$"), ("⊗", "$\\otimes$"), ("±", "$\\pm$")]:
        body = body.replace(a, b)
    figdir = WORK / f"figs_{doc['lang']}"
    figdir.mkdir(exist_ok=True)

    def fig(m):
        src = HERE / m.group(2).strip()
        assert src.exists(), src
        dst = figdir / src.name
        shutil.copy2(src, dst)
        return "![%s](%s){width=96%%}" % (m.group(1).strip(), dst)

    body, n = re.subn(r"!\[([^\n]+)\]\(([^)]+\.png)\)", fig, body)
    assert n == 2, f"{doc['md']}: expected 2 figures, found {n}"
    yaml = "---\ntitle: '%s'\nsubtitle: '%s'\nauthor: '%s'\ndate: '%s'\n---\n\n" % (
        bb(title).replace("'", "''"), bb(subtitle).replace("'", "''"), author, date)
    (WORK / f"{stem}.md").write_text(yaml + bb(body), encoding="utf-8")


COMMON = ["-s", "-f", "markdown", "--toc", "--toc-depth=2", "--top-level-division=section",
          "-V", "papersize=a4", "-V", "geometry:margin=20mm", "-V", "mainfont=DejaVu Serif",
          "-V", "sansfont=DejaVu Sans", "-V", "monofont=DejaVu Sans Mono", "-V", "colorlinks=true",
          "-V", "header-includes=\\usepackage{xurl}"]

for doc in DOCS:
    stem = pathlib.Path(doc["md"]).stem
    prep(doc, stem)
    extra = (["-V", "documentclass=ltjsarticle"] if doc["lang"] == "ja"
             else ["-V", "documentclass=article", "-V", "header-includes=\\usepackage{luatexja}"])
    subprocess.run([PANDOC, f"{stem}.md", "-o", f"{stem}.tex"] + extra + COMMON, check=True, cwd=WORK)
    tex = (WORK / f"{stem}.tex").read_text(encoding="utf-8")
    tex = re.sub(r"\\begin\{figure\}(\[[^\]]*\])?", r"\\begin{figure}[H]", tex)
    if "\\usepackage{float}" not in tex:
        tex = tex.replace("\\usepackage{xurl}", "\\usepackage{xurl}\n\\usepackage{float}")
    (WORK / f"{stem}.tex").write_text(tex, encoding="utf-8")
    for _ in range(2):
        r = subprocess.run([LUALATEX, "-interaction=nonstopmode", "-halt-on-error", f"{stem}.tex"],
                           cwd=WORK, capture_output=True, text=True)
        if r.returncode != 0:
            print(r.stdout[-3000:])
            raise SystemExit(f"LuaLaTeX failed: {stem}")
    shutil.copy2(WORK / f"{stem}.tex", HERE / f"{stem}.tex")
    shutil.copy2(WORK / f"{stem}.pdf", HERE / f"{stem}.pdf")
    print("built", stem + ".pdf")
