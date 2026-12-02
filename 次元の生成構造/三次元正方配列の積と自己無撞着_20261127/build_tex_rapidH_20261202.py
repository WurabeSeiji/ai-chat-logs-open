#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
速報 H の日英 TeX / PDF 生成スクリプト（build_tex_rapidG_20261201.py と同じ方式）。
md → (前処理) → pandoc → LuaLaTeX（2 回）。作業は /tmp/tex_compile_rapidH/ で行い、
完成した .tex/.pdf をこのフォルダへ md と同名でコピーする。

使い方: python3 build_tex_rapidH_20261202.py
"""
import pathlib
import re
import shutil
import subprocess

HERE = pathlib.Path(__file__).resolve().parent
WORK = pathlib.Path("/tmp/tex_compile_rapidH")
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
        md="三角ループ積の2粒子サンドイッチ展開による3世代質量階層・PhaseI-II自動相分離・多殻自動可換化と単純統一群不可欠性_速報H_20261202.md",
        lang="ja",
    ),
    dict(
        md="triangle_loop_2body_hierarchy_multishell_scaling_rapidH_en.md",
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
        date = "2026年12月2日　Version DOI %s" % vdoi
    else:
        author = "Noriaki Kihara (WF System Co., Ltd.)  ORCID 0009-0004-6753-4020"
        date = "December 2, 2026  Version DOI %s" % vdoi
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
        body = body.replace(a, b)
    # Eq. (2) を 2 行の aligned に折り返して右はみ出しを防止
    body = body.replace(
        r"+ \underbrace{B_H(P_1, P_2)_j",
        r"\\ &\quad + \underbrace{B_H(P_1, P_2)_j",
    )
    body = body.replace(
        r"$$\mathrm{Tri}(H + P_1 + P_2)_j =",
        r"$$\begin{aligned}\mathrm{Tri}(H + P_1 + P_2)_j &=",
    )
    body = body.replace(
        r"3\text{次：直接衝突 }P^3}. \tag{2}$$",
        r"3\text{次：直接衝突 }P^3}. \end{aligned}\tag{2}$$",
    )
    body = body.replace(
        r"3\text{rd: direct collision }P^3}, \tag{2}$$",
        r"3\text{rd: direct collision }P^3}, \end{aligned}\tag{2}$$",
    )
    # Table 1 の 4 列目で数式間のカンマの後に改行できるよう分割
    body = re.sub(r"\\,\s*", "$, $", body) if False else body
    for old_m, new_m in [
        (r"$-1.8978,\ 0\ (\times 4),\ +1\ (\times 4)$", r"$-1.8978$, $0\ (\times 4)$, $+1\ (\times 4)$"),
        (r"$-2.3235,\ 0,\ +1\ (\times 4),\ +2.0737\ (\times 3)$", r"$-2.3235$, $0$, $+1\ (\times 4)$, $+2.0737\ (\times 3)$"),
        (r"$-21/8,\ +33/16\ (\times 8)$", r"$-21/8$, $+33/16\ (\times 8)$"),
        (r"$-25.93,\ 0,\ +1\ (\times 6),\ +28.93$", r"$-25.93$, $0$, $+1\ (\times 6)$, $+28.93$"),
        (r"$-31.19,\ +1\ (\times 4),\ +2.794\ (\times 3),\ +34.23$", r"$-31.19$, $+1\ (\times 4)$, $+2.794\ (\times 3)$, $+34.23$"),
    ]:
        body = body.replace(old_m, new_m)

    figdir = WORK / f"figs_{doc['lang']}"
    figdir.mkdir(exist_ok=True)

    def fig(m):
        src = HERE / m.group(2).strip()
        assert src.exists(), src
        dst = figdir / src.name
        shutil.copy2(src, dst)
        cap = re.sub(r"^(図\s*\d+[：:\s]|Figure\s*\d+[:：\s])\s*", "", m.group(1).strip())
        return "\n![%s](%s){width=96%%}\n" % (cap, dst)

    body, n = re.subn(r"!\[([^\n]+)\]\(([^)]+\.png)\)", fig, body)
    assert n == 6, f"{doc['md']}: expected 6 figures, found {n}"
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

    def _brk(m):
        return m.group(0).replace("\\_", "\\_\\allowbreak{}").replace("/", "/\\allowbreak{}")

    tex = re.sub(r"\\texttt\{(?:\\[{}]|[^{}])*\}", _brk, tex)
    (WORK / f"{stem}.tex").write_text(tex, encoding="utf-8")
    for pass_i in range(2):
        r = subprocess.run(
            [LUALATEX, "-interaction=nonstopmode", "-halt-on-error", f"{stem}.tex"],
            cwd=WORK,
            capture_output=True,
            text=True,
        )
        if r.returncode != 0:
            print(r.stdout[-3000:])
            raise SystemExit(f"LuaLaTeX failed: {stem}")
    log_text = (WORK / f"{stem}.log").read_text(encoding="utf-8", errors="ignore")
    err_cnt = log_text.count("! LaTeX Error")
    print(f"built {stem}.pdf | LaTeX Errors: {err_cnt}")
    assert err_cnt == 0, f"LaTeX Error found in {stem}.log"
    shutil.copy2(WORK / f"{stem}.tex", HERE / f"{stem}.tex")
    shutil.copy2(WORK / f"{stem}.pdf", HERE / f"{stem}.pdf")
