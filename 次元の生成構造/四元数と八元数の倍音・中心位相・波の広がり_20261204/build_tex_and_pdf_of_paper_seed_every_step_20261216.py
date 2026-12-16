#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Build the .tex and .pdf of the paper on the seed at every step, Japanese and English (2026-12-16).

The Markdown files are the source and are not changed.  A copy is preprocessed only for the typesetting:
  (1) pipe tables: the dashes of the separator line are set in proportion to the longest cell of each column,
      so that pandoc gives each column a width that fits its content (equal dashes made columns overlap);
  (2) code spans (in tables, lists and running text) are written as \\texttt with break points after "_" and "/"
      (long file names ran into the next column);
  (3) LaTeX header: figures are placed where they stand (float package, H) so that no text is pushed off the page,
      the automatic figure number is switched off (the captions already carry the numbers of the paper),
      tables are set in a smaller size.
Usage: python3 build_tex_and_pdf_of_paper_seed_every_step_20261216.py        (both languages)
       python3 build_tex_and_pdf_of_paper_seed_every_step_20261216.py ja|en
"""
import pathlib
import re
import subprocess
import sys
import tempfile

HERE = pathlib.Path(__file__).resolve().parent
SOURCES = {"ja": "論文_三角形ループ積の全ての状態に毎歩種を入れ続ける数値実験_8マスへの縮退は止まり残る状態は2x2x2の空間に入る_20261216.md",
           "en": "paper_triangle_loop_seed_on_every_state_at_every_step_degeneration_to_8_cells_stops_state_enters_2x2x2_space_20261216_en.md"}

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
    if "$" not in cell and "`" not in cell and len(t.split()) >= 3:
        return min(n, 30)      # English text of several words can be broken into lines
    return int(n * 1.5) + 2


def token_length(tok):
    """Width of one piece of a cell that cannot be broken into lines (a word, a number, a formula)."""
    if tok.startswith("`"):
        return 12                      # code spans get break points (tex_code), so they can be broken
    t = re.sub(r"\\[a-zA-Z]+", "x", tok)
    t = re.sub(r"[$*`{}\\^_]", "", t)
    if any(ord(ch) > 0x2E7F for ch in t):
        return 12                      # Japanese text can be broken between any two characters
    n = sum(2 if ord(ch) > 0x2E7F else 1 for ch in t)
    return int(n * 1.2) + 1 if tok.startswith("$") else n   # digits and signs in formulas are wider than text


LINE_CHARS = 96    # characters of the table font that fit across the page, after the column gaps


def shown_length(tok):
    """Width of a piece as printed (Japanese characters count 2); used for the text that can be broken."""
    t = re.sub(r"[$*`{}\\^_]", "", re.sub(r"\\[a-zA-Z]+", "x", tok))
    return sum(2 if ord(ch) > 0x2E7F else 1 for ch in t)


def longest_piece(rows, c):
    cells = [r[c] for r in rows if c < len(r)]
    return max([token_length(t) for cell in cells for t in re.findall(r"`[^`]*`\S*|\$[^$]*\$\S*|\S+", cell)] + [3])


def english_column_widths(rows, ncol):
    """Column widths for the English tables.  Each column is at least as wide as its longest unbreakable
    piece (so that neighbouring columns do not run into each other); the rest of the line is shared in
    proportion to the length of the text that can be broken."""
    least, wish = [], []
    for c in range(ncol):
        cells = [r[c] for r in rows if c < len(r)]
        toks = [t for cell in cells for t in re.findall(r"`[^`]*`\S*|\$[^$]*\$\S*|\S+", cell)]
        m = max([token_length(t) for t in toks] + [3]) + 3
        full = max(sum(shown_length(t) + 1 for t in re.findall(r"`[^`]*`\S*|\$[^$]*\$\S*|\S+", cell)) for cell in cells) + 2
        least.append(m)
        wish.append(max(m, int(min(full, 4 * full ** 0.5))))   # longer text gets a wider column, by its square root
    if sum(wish) <= LINE_CHARS or sum(least) >= LINE_CHARS:
        return wish if sum(wish) <= LINE_CHARS else least
    scale = (LINE_CHARS - sum(least)) / (sum(wish) - sum(least))
    return [int(m + (w - m) * scale) for m, w in zip(least, wish)]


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


LANG = "ja"


def preprocess(text):
    lines = text.split("\n")
    # the bibliographic lines at the top (author, ORCID, date, DOI, ...) are one item per line in the md;
    # a backslash at the end of each line keeps them on separate lines in the pdf
    for n in range(min(len(lines) - 1, 20)):
        if lines[n].startswith("**") and lines[n + 1].startswith("**"):
            lines[n] = lines[n] + "\\"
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
            if LANG == "en":
                width = english_column_widths(rows, ncol)
            else:
                # a number or formula that cannot be broken ran into the next column (Table 9-1, Table 5-1)
                width = [max(w, longest_piece(rows, c) + 3) for c, w in enumerate(width)]
                if sum(width) > LINE_CHARS:      # the table is wider than the page: share the line as in English
                    width = english_column_widths(rows, ncol)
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


def build(lang):
    global LANG
    LANG = lang
    md = HERE / SOURCES[lang]
    with tempfile.TemporaryDirectory() as tmp:
        tmp = pathlib.Path(tmp)
        header = HEADER
        if lang == "en":
            # the curly quotes and the apostrophe were set in the Japanese font, with a full-width gap after them
            header += "\\ltjdefcharrange{9}{\"2018-\"201F}\n\\ltjsetparameter{jacharrange={-9}}\n"
        (tmp / "header.tex").write_text(header, encoding="utf-8")
        (tmp / "paper.md").write_text(preprocess(md.read_text(encoding="utf-8")), encoding="utf-8")
        opts = ["--resource-path", str(HERE), "-V", "documentclass=ltjsarticle", "-V", "classoption=a4paper",
                "-V", "geometry:margin=18mm", "-V", "mainfont=DejaVu Serif", "-V", "sansfont=DejaVu Sans",
                "-V", "monofont=DejaVu Sans Mono", "-V", "colorlinks=true", "-H", str(tmp / "header.tex")]
        for ext, extra in ((".tex", ["-s"]), (".pdf", ["--pdf-engine=lualatex"])):
            out = md.with_suffix(ext)
            r = subprocess.run(["pandoc", str(tmp / "paper.md"), "-o", str(out)] + extra + opts, cwd=HERE, capture_output=True, text=True)
            print(lang, ext, "pandoc return code", r.returncode)
            print(r.stderr[-2000:])
            print("wrote", out.name)


def main():
    for lang in (sys.argv[1:] or ["ja", "en"]):
        build(lang)


if __name__ == "__main__":
    main()
