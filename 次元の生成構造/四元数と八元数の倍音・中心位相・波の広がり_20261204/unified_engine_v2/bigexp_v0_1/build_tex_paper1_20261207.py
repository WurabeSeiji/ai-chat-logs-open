#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""第 1 論文（N = 64 の安定背景に外から状態を 1 つ追加する観察）の日本語版・英語版の TeX / PDF と閲覧用 HTML を作る。

手順は訂正総括論文の build_tex_v2_erratum_20261206.py と同じ（pandoc + lualatex、2 回組版）。
- 入力：論文フォルダ（このスクリプトの 3 つ上）の日本語 md と英語 md。
- 出力：同じフォルダに .tex / .pdf / .html。
- 本文は変えない。組版のためだけに次を行う：
  (1) 見出し直後の **著者** などの行を改行でつなぐ、(2) file:// のリンクを文字だけにする、
  (3) 表の行の数式の中の \\| を \\Vert にする（pandoc の表では \\| が | になり ‖ が | に化けるため）、
  (4) 数式の外の τ・κ などを数式にする、(5) 図の数を確かめる（23 枚）。
"""
import pathlib
import re
import shutil
import subprocess

BASE = pathlib.Path(__file__).resolve().parent
PAPER_DIR = BASE.parents[1]
WORK = pathlib.Path("/tmp/tex_compile_paper1_20261207")
N_FIG = 23

PANDOC = shutil.which("pandoc") or "/opt/homebrew/bin/pandoc"
LUALATEX = shutil.which("lualatex") or "/Library/TeX/texbin/lualatex"
CSS = BASE / "paper_view_20261207.css"

DOCS = [
    dict(md="論文1_三角形ループ積N64の安定背景に外から状態を1つ追加する観察_20261207.md", lang="ja"),
    dict(md="paper1_triangle_loop_n64_adding_one_state_to_stable_background_20261207_en.md", lang="en"),
]

MATH = re.compile(r"(\$\$[\s\S]*?\$\$|\$[^$\n]+\$)")


def outside_math(s: str, fn) -> str:
    parts = MATH.split(s)
    return "".join(p if i % 2 else fn(p) for i, p in enumerate(parts))


def prose_symbols(p: str) -> str:
    for a, b in [("→", "$\\to$"), ("↔", "$\\leftrightarrow$"), ("≤", "$\\le$"), ("≥", "$\\ge$"),
                 ("≈", "$\\approx$"), ("≠", "$\\ne$"), ("±", "$\\pm$"), ("τ", "$\\tau$"), ("κ", "$\\kappa$"),
                 ("λ", "$\\lambda$"), ("ε", "$\\varepsilon$"), ("‖", "$\\Vert$")]:
        p = p.replace(a, b)
    return p


def prep(doc: dict, stem: str) -> None:
    text = (PAPER_DIR / doc["md"]).read_text(encoding="utf-8").replace("\r\n", "\n")
    md = text.split("\n")
    assert md[0].startswith("# ") and md[1].startswith("## ")
    title = md[0][2:].strip()
    subtitle = md[1][3:].strip()
    vdoi = re.search(r"Version DOI\*\*[：:]\s*(10\.5281/zenodo\.\d+)", text).group(1)
    if doc["lang"] == "ja":
        author = "木原 範昭（株式会社WFシステム）　ORCID 0009-0004-6753-4020"
        date = f"2026年12月7日　Version DOI {vdoi}"
    else:
        author = "Noriaki Kihara (WF System Co., Ltd.)  ORCID 0009-0004-6753-4020"
        date = f"December 7, 2026  Version DOI {vdoi}"

    sep = md.index("---")
    head = md[2:sep]
    head = [l.rstrip() + "\\" if l.startswith("**") and i < len(head) - 1 and head[i + 1].startswith("**") else l
            for i, l in enumerate(head)]
    body = head + md[sep:]

    out = []
    in_code = False
    for l in body:
        if l.startswith("```"):
            in_code = not in_code
            out.append(l)
            continue
        if in_code:
            out.append(l)
            continue
        l = re.sub(r"\[([^\]]+)\]\(file:///[^)]+\)", r"\1", l)
        if l.lstrip().startswith("|"):
            l = MATH.sub(lambda m: m.group(0).replace("\\|", "\\Vert{}"), l)
        out.append(l)
    body = "\n".join(out)

    figdir = WORK / f"figs_{doc['lang']}"
    figdir.mkdir(exist_ok=True)

    def fig(m):
        src = (PAPER_DIR / m.group(2).strip()).resolve()
        assert src.exists(), src
        dst = figdir / src.name
        shutil.copy2(src, dst)
        cap = m.group(1).strip()  # 論文の図番号（図 6-1 など）をそのまま使う。pandoc の通し番号は消す
        return f"\n![{cap}]({dst}){{width=100%}}\n"

    body, n = re.subn(r"!\[([^\n]+)\]\(([^)]+\.png)\)", fig, body)
    assert n == N_FIG, f"{doc['md']}: expected {N_FIG} figures, found {n}"
    if doc["lang"] == "en":
        assert all("_en.png" in p.name for p in figdir.iterdir()), "English version must use *_en.png figures"
    else:
        assert not any("_en.png" in p.name for p in figdir.iterdir())

    # コード塊の中は変えない
    blocks = re.split(r"(```[\s\S]*?```)", body)
    body = "".join(b if i % 2 else outside_math(b, prose_symbols) for i, b in enumerate(blocks))

    yaml = "---\ntitle: '%s'\nsubtitle: '%s'\nauthor: '%s'\ndate: '%s'\n---\n\n" % (
        title.replace("'", "''"), subtitle.replace("'", "''"), author, date)
    (WORK / f"{stem}.md").write_text(yaml + body, encoding="utf-8")


COMMON = [
    "-s", "-f", "markdown", "--toc", "--toc-depth=2", "--top-level-division=section",
    "-V", "papersize=a4", "-V", "geometry:margin=18mm",
    "-V", "mainfont=DejaVu Serif", "-V", "sansfont=DejaVu Sans",
    "-V", "monofont=DejaVu Sans Mono", "-V", "colorlinks=true",
    "-V", "header-includes=\\usepackage{xurl}",
]


def build_pdf(doc: dict) -> None:
    stem = pathlib.Path(doc["md"]).stem
    prep(doc, stem)
    extra = (["-V", "documentclass=ltjsarticle"] if doc["lang"] == "ja"
             else ["-V", "documentclass=article", "-V", "header-includes=\\usepackage{luatexja}"])
    subprocess.run([PANDOC, f"{stem}.md", "-o", f"{stem}.tex"] + extra + COMMON, check=True, cwd=WORK)
    tex = (WORK / f"{stem}.tex").read_text(encoding="utf-8")
    tex = re.sub(r"\\begin\{figure\}(\[[^\]]*\])?", r"\\begin{figure}[H]", tex)
    tex = tex.replace("\\begin{longtable}", "{\\scriptsize\\begin{longtable}").replace("\\end{longtable}", "\\end{longtable}}")
    tex = tex.replace("\\usepackage{xurl}", "\\usepackage{xurl}\n\\usepackage{caption}\n\\captionsetup[figure]{labelformat=empty}", 1)
    if "\\usepackage{float}" not in tex:
        tex = tex.replace("\\usepackage{xurl}", "\\usepackage{xurl}\n\\usepackage{float}")
    (WORK / f"{stem}.tex").write_text(tex, encoding="utf-8")
    for pass_i in (1, 2):
        r = subprocess.run([LUALATEX, "-interaction=nonstopmode", f"{stem}.tex"], cwd=WORK,
                           stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, errors="replace")
        errs = [ln for ln in r.stdout.splitlines() if ln.startswith("! ")]
        print(f"[{doc['lang']} pass {pass_i}] rc={r.returncode}, LaTeX Errors={len(errs)}")
        if errs:
            print("\n".join(errs[:20]))
            raise SystemExit(1)
    missing = sorted(set(re.findall(r"Missing character: There is no (.+?) in font", (WORK / f"{stem}.log").read_text(errors="replace"))))
    print(f"[{doc['lang']}] missing glyphs: {missing[:20]}")
    shutil.copy2(WORK / f"{stem}.tex", PAPER_DIR / f"{stem}.tex")
    shutil.copy2(WORK / f"{stem}.pdf", PAPER_DIR / f"{stem}.pdf")
    print(f"Copied: {stem}.tex, {stem}.pdf")


def build_html(doc: dict) -> None:
    stem = pathlib.Path(doc["md"]).stem
    text = (PAPER_DIR / doc["md"]).read_text(encoding="utf-8")
    page = re.sub(r"\$", "", text.split("\n")[0][2:].strip())
    subprocess.run([PANDOC, doc["md"], "-s", "--mathjax", "--resource-path", str(PAPER_DIR), "-c", str(CSS),
                    "--metadata", f"pagetitle={page}", "-o", f"{stem}.html"], check=True, cwd=PAPER_DIR)
    print(f"Saved: {stem}.html")


if __name__ == "__main__":
    import sys
    langs = sys.argv[1:] or ["ja", "en"]
    if WORK.exists():
        shutil.rmtree(WORK)
    WORK.mkdir(parents=True)
    for d in DOCS:
        if d["lang"] in langs:
            build_pdf(d)
            build_html(d)
