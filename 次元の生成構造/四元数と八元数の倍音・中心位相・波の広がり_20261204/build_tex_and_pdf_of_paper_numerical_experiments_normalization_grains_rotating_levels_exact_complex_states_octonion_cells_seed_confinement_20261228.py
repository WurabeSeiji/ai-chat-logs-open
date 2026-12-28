#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Build the .tex and .pdf of the paper of 2026-12-28 (numerical experiments on the triangle-loop product:
normalization, grains, rotating levels, exact complex states, octonion cells, seed confinement), Japanese and English.

The typesetting (preprocessing of tables and code spans, LaTeX header) is that of
build_tex_and_pdf_of_paper_seed_every_step_20261216.py, used unchanged; only the source files are set here.
The Markdown files are the source and are not changed.
Usage: python3 build_tex_and_pdf_of_paper_numerical_experiments_..._20261228.py        (both languages)
       python3 build_tex_and_pdf_of_paper_numerical_experiments_..._20261228.py ja|en
"""
import sys

sys.dont_write_bytecode = True
import build_tex_and_pdf_of_paper_seed_every_step_20261216 as B

B.SOURCES = {"ja": "論文_三次元正方配列の三角形ループ積の数値実験_正規化_粒_回転の段_厳密な複素数の状態_八元数のセル_種の閉じ込め_厳密さと発展はこの演算の形の中で両立しなかった_20261228.md",
             "en": "paper_triangle_loop_product_numerical_experiments_normalization_grains_rotating_levels_exact_complex_states_octonion_cells_seed_confinement_exactness_and_development_did_not_go_together_20261228_en.md"}

if __name__ == "__main__":
    B.main()
