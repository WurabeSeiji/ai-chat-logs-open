#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Build the .tex and .pdf of the paper of 2026-12-17 (an initial value usable as a base point), Japanese and English.

The typesetting (preprocessing of tables and code spans, LaTeX header) is that of
build_tex_and_pdf_of_paper_seed_every_step_20261216.py, used unchanged; only the source files are set here.
The Markdown files are the source and are not changed.
Usage: python3 build_tex_and_pdf_of_paper_base_point_initial_value_20261217.py        (both languages)
       python3 build_tex_and_pdf_of_paper_base_point_initial_value_20261217.py ja|en
"""
import sys

sys.dont_write_bytecode = True
import build_tex_and_pdf_of_paper_seed_every_step_20261216 as B

B.SOURCES = {"ja": "論文_三角形ループ積の基点として使える初期値_2x2x2の符号配列を全区画に敷き詰めた状態は種なしで崩れない_20261217.md",
             "en": "paper_triangle_loop_product_an_initial_value_usable_as_a_base_point_2x2x2_sign_array_in_every_block_does_not_collapse_without_seed_20261217_en.md"}

if __name__ == "__main__":
    B.main()
