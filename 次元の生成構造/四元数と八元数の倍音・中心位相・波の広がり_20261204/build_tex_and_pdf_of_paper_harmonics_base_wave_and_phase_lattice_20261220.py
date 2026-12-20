#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Build the .tex and .pdf of the paper of 2026-12-20 (localized harmonic structure and base wave in the seedless packed state), Japanese and English.

The typesetting (preprocessing of tables and code spans, LaTeX header) is that of
build_tex_and_pdf_of_paper_seed_every_step_20261216.py, used unchanged; only the source files are set here.
The Markdown files are the source and are not changed.
Usage: python3 build_tex_and_pdf_of_paper_harmonics_base_wave_and_phase_lattice_20261220.py        (both languages)
       python3 build_tex_and_pdf_of_paper_harmonics_base_wave_and_phase_lattice_20261220.py ja|en
"""
import sys

sys.dont_write_bytecode = True
import build_tex_and_pdf_of_paper_seed_every_step_20261216 as B

B.SOURCES = {"ja": "論文_三角形ループ積の種なしの状態にある局在した倍音構造とベース波_背景を置かずに等間隔の格子を位相差で読む_発展方向の長い周期のうなりには種が要る_20261220.md",
             "en": "paper_triangle_loop_product_localized_harmonics_and_base_wave_in_the_seedless_state_equally_spaced_lattice_read_as_phase_differences_without_background_long_period_beat_in_development_direction_needs_a_seed_20261220_en.md"}

if __name__ == "__main__":
    B.main()
