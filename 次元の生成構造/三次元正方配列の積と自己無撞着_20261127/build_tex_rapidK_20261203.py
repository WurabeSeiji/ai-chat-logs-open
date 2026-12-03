#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
速報 K の日英 TeX / PDF 生成スクリプト（build_tex_rapidJ_20261203.py と同方式）。
作業は /tmp/tex_compile_rapidK/ で行い、完成した .tex/.pdf を元フォルダへコピーする。

使い方: /usr/bin/python3 build_tex_rapidK_20261203.py
"""
import pathlib
import re
import shutil
import subprocess

HERE = pathlib.Path(__file__).resolve().parent
WORK = pathlib.Path("/tmp/tex_compile_rapidK")
if WORK.exists():
    shutil.rmtree(WORK)
WORK.mkdir(parents=True, exist_ok=True)

PANDOC = shutil.which("pandoc") or "/opt/homebrew/bin/pandoc"
LUALATEX = shutil.which("lualatex") or "/Library/TeX/texbin/lualatex"
BB = {
    "O₈": "$O_8$", "₈": "$_8$",
    "ℂ": "$\\mathbb{C}$", "ℍ": "$\\mathbb{H}$", "𝕆": "$\\mathbb{O}$",
    "𝕊": "$\\mathbb{S}$", "ℤ": "$\\mathbb{Z}$", "ℝ": "$\\mathbb{R}$",
}

DOCS = [
    dict(
        md="三次元正方配列の三角形ループ積における関係3軸フレーム・2モード脱同期・直交チャネル共存と3層創発_速報K_20261203.md",
        lang="ja",
    ),
    dict(
        md="triangle_loop_relational_3axis_two_mode_desync_orthogonal_slots_3layer_rapidK_en.md",
        lang="en",
    ),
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
        date = "2026年12月3日　Version DOI %s" % vdoi
    else:
        author = "Noriaki Kihara (WF System Co., Ltd.)  ORCID 0009-0004-6753-4020"
        date = "December 3, 2026  Version DOI %s" % vdoi
    sep = md.index("---")
    head = md[2:sep]
    head = [
        l.rstrip() + "\\"
        if l.startswith("**") and i < len(head) - 1 and head[i + 1].startswith("**")
        else l
        for i, l in enumerate(head)
    ]
    body = "\n".join(head + md[sep:])
    for a, b in [
        ("→", "$\\to$"), ("≤", "$\\le$"), ("≥", "$\\ge$"), ("≈", "$\\approx$"),
        ("×", "$\\times$"), ("⊃", "$\\supset$"), ("⊗", "$\\otimes$"), ("±", "$\\pm$"),
    ]:
        # コードスパン外のみ置換せずとも DejaVu Sans Mono は Unicode 記号対応だが、
        # 速報 J と同一規約に揃えるため、バッククォート内を避けて置換する
        parts = body.split("`")
        for idx in range(0, len(parts), 2):
            parts[idx] = parts[idx].replace(a, b)
        body = "`".join(parts)

    figdir = WORK / f"figs_{doc['lang']}"
    figdir.mkdir(exist_ok=True)

    def fig(m):
        src = HERE / m.group(2).strip()
        assert src.exists(), src
        dst = figdir / src.name
        shutil.copy2(src, dst)
        cap = re.sub(r"^(図\s*\d+[：:\s]|Fig\.\s*\d+[:：\s]|Figure\s*\d+[:：\s])\s*", "", m.group(1).strip())
        return "\n![%s](%s){width=96%%}\n" % (cap, dst)

    body, n = re.subn(r"!\[([^\n]+)\]\(([^)]+\.png)\)", fig, body)
    assert n == 3, f"{doc['md']}: expected 3 figures, found {n}"
    yaml = "---\ntitle: '%s'\nsubtitle: '%s'\nauthor: '%s'\ndate: '%s'\n---\n\n" % (
        bb(title).replace("'", "''"),
        bb(subtitle).replace("'", "''"),
        author,
        date,
    )
    (WORK / f"{stem}.md").write_text(yaml + bb(body), encoding="utf-8")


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
    shutil.copy2(WORK / f"{stem}.tex", HERE / f"{stem}.tex")
    shutil.copy2(WORK / f"{stem}.pdf", HERE / f"{stem}.pdf")
    print(f"Copied: {stem}.tex, {stem}.pdf")
