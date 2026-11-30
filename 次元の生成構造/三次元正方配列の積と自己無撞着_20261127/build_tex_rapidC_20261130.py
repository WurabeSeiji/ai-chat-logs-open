#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
速報 C の日英 TeX / PDF 生成スクリプト。
md → (前処理) → pandoc → LuaLaTeX（2 回）。
作業ディレクトリは /tmp/tex_compile_rapidC_20261130 とし、完成した .tex/.pdf を
このフォルダへ md と同名でコピーする。

使い方: /usr/bin/python3 build_tex_rapidC_20261130.py
"""
import pathlib
import re
import shutil
import subprocess

HERE = pathlib.Path(__file__).resolve().parent
WORK = pathlib.Path("/tmp/tex_compile_rapidC_20261130")
if WORK.exists():
    shutil.rmtree(WORK)
WORK.mkdir(parents=True, exist_ok=True)

PANDOC = shutil.which("pandoc") or "/opt/homebrew/bin/pandoc"
LUALATEX = shutil.which("lualatex") or "/Library/TeX/texbin/lualatex"

BB = {
    "ℂ": "$\\mathbb{C}$",
    "ℍ": "$\\mathbb{H}$",
    "𝕆": "$\\mathbb{O}$",
    "𝕊": "$\\mathbb{S}$",
    "ℤ": "$\\mathbb{Z}$",
    "ℝ": "$\\mathbb{R}$",
}

DOCS = [
    dict(
        md="大統一カスケードのTri独自不安定帯と非線形勝者総取り_速報C_20261130.md",
        lang="ja",
    ),
    dict(
        md="gut_cascade_tri_only_band_and_nonlinear_rapidC_20261130_en.md",
        lang="en",
    ),
]


def bb(s: str) -> str:
    for k, v in BB.items():
        s = s.replace(k, v)
    return s


def replace_unicode_outside_math(text: str) -> str:
    """数式外（$...$ の外）にある Unicode 数学記号を LaTeX に安全置換する。"""
    repl = [
        ("→", "$\\to$"),
        ("↦", "$\\mapsto$"),
        ("≤", "$\\le$"),
        ("≥", "$\\ge$"),
        ("≈", "$\\approx$"),
        ("×", "$\\times$"),
        ("⊃", "$\\supset$"),
        ("⊂", "$\\subset$"),
        ("⊗", "$\\otimes$"),
        ("±", "$\\pm$"),
        ("≠", "$\\neq$"),
        ("∞", "$\\infty$"),
        ("✓", "\\checkmark"),
        ("⚠", "(!)"),
        ("—", "---"),
        ("―", "---"),
    ]
    # Inline/display math spans ($...$, $$...$$) and backtick code spans (`...`) are preserved.
    token_re = re.compile(r"(\$\$[\s\S]*?\$\$|\$[^$\n]+\$|`[^`\n]+`)")
    parts = token_re.split(text)
    out = []
    for i, part in enumerate(parts):
        if i % 2 == 1:
            # Inside math or inline code: only fix bare unicode arrows/minus in code if needed
            if part.startswith("`"):
                part = part.replace("→", "->").replace("↦", "|->").replace("×", "x").replace("−", "-")
            out.append(part)
        else:
            p = bb(part)
            for a, b in repl:
                p = p.replace(a, b)
            out.append(p)
    return "".join(out)


def prep(doc: dict, stem: str) -> None:
    text = (HERE / doc["md"]).read_text(encoding="utf-8")
    md = text.splitlines()
    assert md[0].startswith("# ") and md[1].startswith("## "), f"Header mismatch in {doc['md']}"
    title = md[0][2:].strip()
    subtitle = md[1][3:].strip()
    m_doi = re.search(r"Version DOI[：:]\*\*\s*(10\.5281/zenodo\.\d+)", text)
    assert m_doi, f"Version DOI not found in {doc['md']}"
    vdoi = m_doi.group(1)
    if doc["lang"] == "ja":
        author = "木原 範昭（株式会社WFシステム）　ORCID 0009-0004-6753-4020"
        date = f"2026年11月30日　Version DOI {vdoi}"
    else:
        author = "Noriaki Kihara (WF System Co., Ltd.)  ORCID 0009-0004-6753-4020"
        date = f"November 30, 2026  Version DOI {vdoi}"

    sep = md.index("---")
    head = md[2:sep]
    head = [
        l.rstrip() + "\\"
        if l.startswith("**") and i < len(head) - 1 and head[i + 1].startswith("**")
        else l
        for i, l in enumerate(head)
    ]
    body = "\n".join(head + md[sep:])
    body = replace_unicode_outside_math(body)

    yaml_title = replace_unicode_outside_math(title).replace("'", "''")
    yaml_sub = replace_unicode_outside_math(subtitle).replace("'", "''")
    yaml = (
        f"---\n"
        f"title: '{yaml_title}'\n"
        f"subtitle: '{yaml_sub}'\n"
        f"author: '{author}'\n"
        f"date: '{date}'\n"
        f"---\n\n"
    )
    (WORK / f"{stem}.md").write_text(yaml + body, encoding="utf-8")


COMMON = [
    "-s",
    "-f",
    "markdown",
    "--toc",
    "--toc-depth=2",
    "--top-level-division=section",
    "-V",
    "papersize=a4",
    "-V",
    "geometry:margin=18mm",
    "-V",
    "mainfont=DejaVu Serif",
    "-V",
    "sansfont=DejaVu Sans",
    "-V",
    "monofont=DejaVu Sans Mono",
    "-V",
    "colorlinks=true",
    "-V",
    "header-includes=\\usepackage{xurl}\\usepackage{amssymb}\\usepackage{float}",
]


def main() -> None:
    for doc in DOCS:
        stem = pathlib.Path(doc["md"]).stem
        prep(doc, stem)
        extra = (
            ["-V", "documentclass=ltjsarticle"]
            if doc["lang"] == "ja"
            else ["-V", "documentclass=article", "-V", "header-includes=\\usepackage{luatexja}"]
        )
        subprocess.run(
            [PANDOC, f"{stem}.md", "-o", f"{stem}.tex"] + extra + COMMON,
            check=True,
            cwd=WORK,
        )
        tex = (WORK / f"{stem}.tex").read_text(encoding="utf-8")
        tex = re.sub(r"\\begin\{figure\}(\[[^\]]*\])?", r"\\begin{figure}[H]", tex)
        (WORK / f"{stem}.tex").write_text(tex, encoding="utf-8")
        for run_idx in range(2):
            r = subprocess.run(
                [LUALATEX, "-interaction=nonstopmode", "-halt-on-error", f"{stem}.tex"],
                cwd=WORK,
                capture_output=True,
                text=True,
            )
            if r.returncode != 0:
                print(r.stdout[-3000:])
                raise SystemExit(f"LuaLaTeX failed (pass {run_idx + 1}): {stem}")
        log_text = (WORK / f"{stem}.log").read_text(encoding="utf-8", errors="replace")
        err_lines = [ln for ln in log_text.splitlines() if ln.startswith("!")]
        assert not err_lines, f"LaTeX errors in {stem}.log: {err_lines[:5]}"
        shutil.copy2(WORK / f"{stem}.tex", HERE / f"{stem}.tex")
        shutil.copy2(WORK / f"{stem}.pdf", HERE / f"{stem}.pdf")
        print(f"built {stem}.pdf ({(HERE / f'{stem}.pdf').stat().st_size} bytes)")


if __name__ == "__main__":
    main()
