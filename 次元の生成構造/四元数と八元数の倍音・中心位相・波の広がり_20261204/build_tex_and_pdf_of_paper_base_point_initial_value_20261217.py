#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Build the .tex and .pdf of the paper draft of 2026-12-17 (an initial value that can be used as a base point).

Japanese only for now (the English version is made after the Japanese Markdown has been confirmed).
The typesetting (preprocessing of tables and code spans, LaTeX header) is that of
build_tex_and_pdf_of_paper_seed_every_step_20261216.py, used unchanged; only the source file is set here.
The Markdown file is the source and is not changed.
Usage: python3 build_tex_and_pdf_of_paper_base_point_initial_value_20261217.py
"""
import sys

sys.dont_write_bytecode = True
import build_tex_and_pdf_of_paper_seed_every_step_20261216 as B

B.SOURCES = {"ja": "論文_三角形ループ積の基点として使える初期値_2x2x2の符号配列を全区画に敷き詰めた状態は種なしで崩れない_20261217.md"}

if __name__ == "__main__":
    B.build("ja")
