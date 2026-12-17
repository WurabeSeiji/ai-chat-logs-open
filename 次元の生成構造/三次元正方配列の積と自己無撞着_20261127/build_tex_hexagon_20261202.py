#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Hexagon 論文（特定の初期値における厳密な固定点と引き込みの窓）の日英 TeX / PDF 生成スクリプト。
md → (前処理) → pandoc → 英語版は pdflatex、日本語版は LuaLaTeX（ltjsarticle）で 2 回。
作業は build_hexagon/ で行い、完成した .tex/.pdf をこのフォルダへ md と同名でコピーする。
英語版の .tex は pdflatex でそのまま組める（投稿先が pdflatex を求める場合のため）。
各 PDF について Overfull \\hbox の数を表示する。

使い方: python3 build_tex_hexagon_20261202.py [en|ja]（省略時は両方）
"""
import pathlib
import re
import shutil
import subprocess
import sys

HERE = pathlib.Path(__file__).resolve().parent
WORK = HERE / "build_hexagon"
WORK.mkdir(exist_ok=True)
PANDOC = shutil.which("pandoc") or "/opt/homebrew/bin/pandoc"
TEXBIN = "/Library/TeX/texbin"

DOCS = [
    dict(md="hexagon_tri_specific_initial_data_en_20261202.md", lang="en"),
    dict(md="hexagon_tri_specific_initial_data_ja_20261202.md", lang="ja"),
]


def prep(doc, stem):
    lines = (HERE / doc["md"]).read_text(encoding="utf-8").splitlines()
    assert lines[0].startswith("# ")
    title = lines[0][2:].strip()
    i = 1
    while not lines[i].startswith("## "):
        i += 1
    head = {}
    for ln in lines[1:i]:
        m = re.match(r"\*\*([^*：:]+)[：:]\*\*\s*(.+)", ln)
        if m:
            head[m.group(1).strip()] = m.group(2).strip()
    if doc["lang"] == "ja":
        author = "木原 範昭（株式会社WFシステム）　ORCID 0009-0004-6753-4020"
        date = "%s　Version DOI %s　Concept DOI %s" % (head["日付"], head["Version DOI"], head["Concept DOI"])
    else:
        author = "Noriaki Kihara (WF System Co., Ltd.), ORCID 0009-0004-6753-4020"
        date = "%s; Version DOI %s; Concept DOI %s" % (head["Date"], head["Version DOI"], head["Concept DOI"])
    body = "\n".join(lines[i:])
    figdir = WORK / f"figs_{doc['lang']}"
    figdir.mkdir(exist_ok=True)

    def fig(m):
        src = HERE / m.group(2).strip()
        assert src.exists(), src
        shutil.copy2(src, figdir / src.name)
        cap = re.sub(r"^(図\s*\d+[：:]|Figure\s*\d+[:：])\s*", "", m.group(1).strip())
        return "![%s](%s){width=100%%}" % (cap, figdir / src.name)

    body, nfig = re.subn(r"!\[([^\n]+)\]\(([^)]+\.png)\)", fig, body)
    assert nfig == 6, "%s: expected 6 figures, found %d" % (doc["md"], nfig)
    yaml = "---\ntitle: '%s'\nauthor: '%s'\ndate: '%s'\n---\n\n" % (title.replace("'", "''"), author, date)
    (WORK / f"{stem}.md").write_text(yaml + body, encoding="utf-8")



def references_as_bibitems(tex):
    """英語版の References の節の箇条書き（pandoc の itemize）を thebibliography と \\bibitem に直す。

    Hexagon は tex の \\bibitem から公開ページの References 欄を作る（tools/Hexagon投稿手順.md 2 節）。
    本文の引用の表記（[S]、[13] など）と参考文献の文面は変えない。節の中の itemize だけを対象にする。
    """
    head = "\\subsection{References}\\label{references}"
    assert tex.count(head) == 1, "References heading not found exactly once"
    a = tex.index(head)
    m = re.search(r"\\(?:sub)*section\{", tex[a + len(head):])
    b = a + len(head) + m.start() if m else tex.index("\\end{document}")
    sec = tex[a:b]
    count = [0]

    def conv(mm):
        items = re.split(r"\\item\s*\n", mm.group(1))[1:]
        out, labels = [], []
        for it in items:
            lab = re.match(r"\s*\{\[\}([^{}]+)\{\]\}\s*", it)
            assert lab, "reference without a label: " + it[:60]
            key = "ref-" + re.sub(r"[^A-Za-z0-9]", "", lab.group(1))
            labels.append(lab.group(1))
            out.append("\\bibitem[%s]{%s}\n  %s" % (lab.group(1), key, it[lab.end():].rstrip()))
            count[0] += 1
        widest = max(labels, key=len)
        # 節の見出しは md の「References」をそのまま使うので、thebibliography が自分で出す見出しは消す
        return ("{\\renewcommand{\\section}[2]{}%\n\\begin{thebibliography}{" + widest + "}\n"
                + "\n".join(out) + "\n\\end{thebibliography}}")

    sec2 = re.sub(r"\\begin\{itemize\}\n\\tightlist\n(.*?)\\end\{itemize\}", conv, sec, flags=re.S)
    assert "\\begin{itemize}" not in sec2 and count[0] > 0, "references were not converted"
    print(f"references converted to \\bibitem: {count[0]}")
    return tex[:a] + sec2 + tex[b:]


COMMON = ["-s", "-f", "markdown", "--toc", "--toc-depth=2", "--top-level-division=section",
          "-V", "papersize=a4", "-V", "geometry:margin=20mm", "-V", "colorlinks=true",
          "-V", "header-includes=\\usepackage{xurl}"]

for doc in [d for d in DOCS if len(sys.argv) < 2 or d["lang"] in sys.argv[1:]]:
    stem = pathlib.Path(doc["md"]).stem
    prep(doc, stem)
    if doc["lang"] == "ja":
        extra = ["-V", "documentclass=ltjsarticle", "--pdf-engine=lualatex", "-V", "monofont=DejaVu Sans Mono"]
        engine = TEXBIN + "/lualatex"
    else:
        extra = ["-V", "documentclass=article", "-V", "fontsize=11pt"]
        engine = TEXBIN + "/pdflatex"
    subprocess.run([PANDOC, f"{stem}.md", "-o", f"{stem}.tex"] + extra + COMMON, check=True, cwd=WORK)
    tex = (WORK / f"{stem}.tex").read_text(encoding="utf-8")
    tex = tex.replace("\\begin{longtable}", "{\\footnotesize\\setlength{\\tabcolsep}{4pt}\\begin{longtable}").replace("\\end{longtable}", "\\end{longtable}}")
    tex = re.sub(r"\\begin\{figure\}(\[[^\]]*\])?", r"\\begin{figure}[H]", tex)
    if "\\usepackage{float}" not in tex:
        tex = tex.replace("\\usepackage{xurl}", "\\usepackage{xurl}\n\\usepackage{float}")

    # pandoc の相対列幅（\real{x}）を 0.97 倍して、丸めによる 0.1pt のはみ出しを防ぐ
    tex = re.sub(r"\\real\{([0-9.]+)\}", lambda m: "\\real{%.4f}" % (0.97 * float(m.group(1))), tex)

    def _brk(m):
        return m.group(0).replace("\\_", "\\_\\allowbreak{}").replace("/", "/\\allowbreak{}")
    tex = re.sub(r"\\texttt\{(?:\\[{}]|[^{}])*\}", _brk, tex)
    if doc["lang"] == "en":
        tex = references_as_bibitems(tex)
    (WORK / f"{stem}.tex").write_text(tex, encoding="utf-8")
    for _ in range(2):
        r = subprocess.run([engine, "-interaction=nonstopmode", "-halt-on-error", f"{stem}.tex"],
                           cwd=WORK, capture_output=True, text=True, encoding="utf-8", errors="replace")
        if r.returncode != 0:
            print(r.stdout[-3000:])
            raise SystemExit(f"TeX failed: {stem}")
    log = (WORK / f"{stem}.log").read_text(encoding="utf-8", errors="replace")
    print(f"built {stem}.pdf  ({pathlib.Path(engine).name}); Overfull hbox: {log.count('Overfull')};"
          f" missing characters: {log.count('Missing character')}")
    # 配布する tex では、図をビルド用フォルダの絶対パスではなく、論文フォルダからの相対パス results/ で読む
    figabs = str(WORK / f"figs_{doc['lang']}") + "/"
    rel = tex.replace(figabs, "results/")
    assert str(WORK) not in rel and str(HERE) not in rel, "absolute path left in tex"
    (HERE / f"{stem}.tex").write_text(rel, encoding="utf-8")
    shutil.copy2(WORK / f"{stem}.pdf", HERE / f"{stem}.pdf")
