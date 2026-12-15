#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Build the provisional PDF of the draft paper (2026-12-16).

The Markdown file is the source and is not changed.  A copy is preprocessed only for the PDF:
  (1) pipe tables: the dashes of the separator line are set in proportion to the longest cell of each column,
      so that pandoc gives each column a width that fits its content (equal dashes made columns overlap);
  (2) code spans (in tables, lists and running text) are written as \\texttt with break points after "_" and "/"
      (long file names ran into the next column);
  (3) LaTeX header: figures are placed where they stand (float package, H) so that no text is pushed off the page,
      the automatic figure number is switched off (the captions already carry the numbers of the paper),
      tables are set in a smaller size.
Usage: python3 build_provisional_pdf_of_draft_paper_seed_every_step_20261216.py
"""
import pathlib
import re
import subprocess
import tempfile

HERE = pathlib.Path(__file__).resolve().parent
MD = next(HERE.glob("論文草稿_*_20261215.md"))
OUT = MD.with_name(MD.stem + "_仮.pdf")

HEADER = r"""
\ltjsetparameter{jacharrange={-2,-3,-8}}
\usepackage{float}
\floatplacement{figure}{H}
\usepackage{caption}
\captionsetup[figure]{labelformat=empty,font=small}
\usepackage{etoolbox}
\AtBeginEnvironment{longtable}{\footnotesize}
\setlength{\tabcolsep}{3pt}
\raggedbottom
"""


def visible_length(cell):
    """Width a cell needs.  A cell that is one formula or one number cannot be broken, so it counts in full
    (formula characters are wider than text, factor 1.5).  A cell of Japanese text can be broken into lines,
    so it is capped at 24."""
    t = re.sub(r"\\[a-zA-Z]+", "x", cell)
    t = re.sub(r"[$*`{}\\]", "", t)
    n = sum(2 if ord(ch) > 0x2E7F else 1 for ch in t)
    japanese = sum(1 for ch in t if ord(ch) > 0x2E7F)
    if japanese >= 4:
        return min(n, 24)
    return int(n * 1.5) + 2


def tex_code(m):
    t = m.group(1)
    out = []
    for ch in t:
        if ch in "_#%&$":
            out.append("\\" + ch)
        elif ch == "{" or ch == "}":
            out.append("\\" + ch)
        elif ch == "~":
            out.append(r"\textasciitilde{}")
        elif ch == "^":
            out.append(r"\textasciicircum{}")
        elif ch == "\\":
            out.append(r"\textbackslash{}")
        else:
            out.append(ch)
        if ch in "_/.":
            out.append(r"\allowbreak{}")
    return "`\\texttt{" + "".join(out) + "}`{=latex}"


def split_row(line):
    return [c.strip() for c in line.strip().strip("|").split("|")]


def preprocess(text):
    lines = text.split("\n")
    out = []
    i = 0
    while i < len(lines):
        if lines[i].startswith("|") and i + 1 < len(lines) and re.match(r"^\|[-| :]+\|$", lines[i + 1]):
            j = i
            while j < len(lines) and lines[j].startswith("|"):
                j += 1
            rows = [split_row(l) for k, l in enumerate(lines[i:j]) if k != 1]
            ncol = len(rows[0])
            width = [max(4, max(visible_length(r[c]) for r in rows if c < len(r))) for c in range(ncol)]
            block = lines[i:j]
            block[1] = "|" + "|".join("-" * w for w in width) + "|"
            block = [re.sub(r"`([^`]+)`", tex_code, l) if k != 1 else l for k, l in enumerate(block)]
            out.extend(block)
            i = j
        else:
            # code spans in running text and lists also get break points (long file names ran off the page)
            out.append(lines[i] if lines[i].startswith("![") else re.sub(r"`([^`]+)`", tex_code, lines[i]))
            i += 1
    return "\n".join(out)


def main():
    with tempfile.TemporaryDirectory() as tmp:
        tmp = pathlib.Path(tmp)
        (tmp / "header.tex").write_text(HEADER, encoding="utf-8")
        (tmp / "draft.md").write_text(preprocess(MD.read_text(encoding="utf-8")), encoding="utf-8")
        cmd = ["pandoc", str(tmp / "draft.md"), "-o", str(OUT), "--pdf-engine=lualatex", "--resource-path", str(HERE),
               "-V", "documentclass=ltjsarticle", "-V", "classoption=a4paper", "-V", "geometry:margin=18mm",
               "-V", "mainfont=DejaVu Serif", "-V", "sansfont=DejaVu Sans", "-V", "monofont=DejaVu Sans Mono",
               "-V", "colorlinks=true", "-H", str(tmp / "header.tex")]
        r = subprocess.run(cmd, cwd=HERE, capture_output=True, text=True)
        print("pandoc return code", r.returncode)
        print(r.stderr[-2000:])
    print("wrote", OUT.name)


if __name__ == "__main__":
    main()
