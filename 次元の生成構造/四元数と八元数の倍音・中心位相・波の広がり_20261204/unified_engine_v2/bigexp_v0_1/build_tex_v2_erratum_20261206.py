#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Build JA and EN TeX / PDF for the v2.0 BigExp Re-Verification & 33-Paper Erratum Synthesis Paper
using pandoc + lualatex (same pipeline as build_tex_rapidJ_20261203.py).
Outputs .tex and .pdf alongside the .md files in bigexp_v0_1/reports/.
"""
import pathlib
import re
import shutil
import subprocess

BASE = pathlib.Path(__file__).resolve().parent
REPORTS = BASE / "reports"
WORK = pathlib.Path("/tmp/tex_compile_v2_erratum")
if WORK.exists():
    shutil.rmtree(WORK)
WORK.mkdir(parents=True, exist_ok=True)

PANDOC = shutil.which("pandoc") or "/opt/homebrew/bin/pandoc"
LUALATEX = shutil.which("lualatex") or "/Library/TeX/texbin/lualatex"

DOCS = [
    dict(
        md="三次元正方配列の三角形ループ積における毎歩ノルム正規化廃止・無制限指数多倍長エンジンによる再検証と既存33論文の訂正総括_20261206.md",
        lang="ja",
    ),
    dict(
        md="triangle_loop_bigexp_v2_reverification_and_33paper_erratum_20261206_en.md",
        lang="en",
    ),
]


def prep(doc, stem):
    text = (REPORTS / doc["md"]).read_text(encoding="utf-8")
    md = text.splitlines()
    assert md[0].startswith("# ")
    title = md[0][2:].strip()
    vdoi = re.search(r"Version DOI[^0-9]*(10\.5281/zenodo\.\d+)", text).group(1)
    if doc["lang"] == "ja":
        author = "木原 範昭（株式会社WFシステム）　ORCID 0009-0004-6753-4020"
        date = f"2026年12月6日　Version DOI {vdoi}"
    else:
        author = "Noriaki Kihara (WF System Co., Ltd.)  ORCID 0009-0004-6753-4020"
        date = f"December 6, 2026  Version DOI {vdoi}"

    sep = md.index("---")
    head = md[1:sep]
    head = [
        l.rstrip() + "\\"
        if l.startswith("**") and i < len(head) - 1 and head[i + 1].startswith("**")
        else l
        for i, l in enumerate(head)
    ]
    body = "\n".join(head + md[sep:])

    # Convert local file:// links to plain basenames for portable PDF
    body = re.sub(r"\[([^\]]+)\]\(file:///[^)]+\)", r"\1", body)

    # Replace unicode math symbols outside $...$ safely
    for a, b in [
        ("→", "$\\to$"), ("↔", "$\\leftrightarrow$"), ("≤", "$\\le$"), ("≥", "$\\ge$"),
        ("≈", "$\\approx$"), ("×", "$\\times$"), ("⊃", "$\\supset$"), ("⊗", "$\\otimes$"),
        ("±", "$\\pm$"), ("√", "$\\sqrt{}$"),
    ]:
        # Only replace outside $...$ and image captions handled cleanly below
        pass
    # Clean specific Unicode arrows/roots in prose (not inside $...$)
    def replace_outside_math(s):
        parts = re.split(r"(\$\$[\s\S]*?\$\$|\$[^$\n]+\$)", s)
        out = []
        for idx, p in enumerate(parts):
            if idx % 2 == 1:
                out.append(p)
            else:
                for a, b in [
                    ("→", "$\\to$"), ("↔", "$\\leftrightarrow$"), ("≤", "$\\le$"), ("≥", "$\\ge$"),
                    ("≈", "$\\approx$"), ("×", "$\\times$"), ("⊃", "$\\supset$"), ("⊗", "$\\otimes$"),
                    ("±", "$\\pm$"), ("2√2", "$2\\sqrt{2}$"), ("τ", "$\\tau$"), ("κ", "$\\kappa$"),
                    ("λ", "$\\lambda$"),
                ]:
                    p = p.replace(a, b)
                out.append(p)
        return "".join(out)

    figdir = WORK / f"figs_{doc['lang']}"
    figdir.mkdir(exist_ok=True)

    def fig(m):
        src = (REPORTS / m.group(2).strip()).resolve()
        assert src.exists(), src
        dst = figdir / src.name
        shutil.copy2(src, dst)
        cap = re.sub(r"^(図\s*\d+[：:\s]|Fig\.\s*\d+[:：\s]|Figure\s*\d+[:：\s])\s*", "", m.group(1).strip())
        return f"\n![{cap}]({dst}){{width=96%}}\n"

    body, n = re.subn(r"!\[([^\n]+)\]\(([^)]+\.png)\)", fig, body)
    assert n == 6, f"{doc['md']}: expected 6 figures, found {n}"
    body = replace_outside_math(body)

    yaml = "---\ntitle: '%s'\nauthor: '%s'\ndate: '%s'\n---\n\n" % (
        title.replace("'", "''"),
        author,
        date,
    )
    (WORK / f"{stem}.md").write_text(yaml + body, encoding="utf-8")


COMMON = [
    "-s", "-f", "markdown", "--toc", "--toc-depth=2", "--top-level-division=section",
    "-V", "papersize=a4", "-V", "geometry:margin=20mm",
    "-V", "mainfont=DejaVu Serif", "-V", "sansfont=DejaVu Sans",
    "-V", "monofont=DejaVu Sans Mono", "-V", "colorlinks=true",
    "-V", "header-includes=\\usepackage{xurl}",
]

for doc in DOCS:
    stem = pathlib.Path(doc["md"]).stem
    prep(doc, stem)
    extra = (
        ["-V", "documentclass=ltjsarticle"]
        if doc["lang"] == "ja"
        else ["-V", "documentclass=article", "-V", "header-includes=\\usepackage{luatexja}"]
    )
    subprocess.run([PANDOC, f"{stem}.md", "-o", f"{stem}.tex"] + extra + COMMON, check=True, cwd=WORK)
    tex = (WORK / f"{stem}.tex").read_text(encoding="utf-8")
    tex = re.sub(r"\\begin\{figure\}(\[[^\]]*\])?", r"\\begin{figure}[H]", tex)
    tex = tex.replace("\\begin{longtable}", "{\\small\\begin{longtable}").replace(
        "\\end{longtable}", "\\end{longtable}}"
    )
    if "\\usepackage{float}" not in tex:
        tex = tex.replace("\\usepackage{xurl}", "\\usepackage{xurl}\n\\usepackage{float}")
    (WORK / f"{stem}.tex").write_text(tex, encoding="utf-8")
    for pass_i in (1, 2):
        r = subprocess.run(
            [LUALATEX, "-interaction=nonstopmode", f"{stem}.tex"],
            cwd=WORK,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
        )
        errs = [ln for ln in r.stdout.splitlines() if ln.startswith("! ")]
        print(f"[{doc['lang']} pass {pass_i}] rc={r.returncode}, LaTeX Errors={len(errs)}")
        if errs:
            print("\n".join(errs[:20]))
            raise SystemExit(1)
    shutil.copy2(WORK / f"{stem}.tex", REPORTS / f"{stem}.tex")
    shutil.copy2(WORK / f"{stem}.pdf", REPORTS / f"{stem}.pdf")
    print(f"Copied: {stem}.tex, {stem}.pdf")
