#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Build the .tex and .pdf of the thought-experiment paper of 2026-12-28 (Japanese draft).

The typesetting (preprocessing of tables and code spans, LaTeX header) is that of
次元の生成構造/四元数と八元数の倍音・中心位相・波の広がり_20261204/build_tex_and_pdf_of_paper_seed_every_step_20261216.py,
used unchanged; only the folder and the source file are set here.  The Markdown file is the source and is not changed.
Usage: python3 build_tex_and_pdf_of_the_thought_experiment_paper_..._ja_20261228.py
"""
import pathlib
import sys

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "次元の生成構造" / "四元数と八元数の倍音・中心位相・波の広がり_20261204"))
import build_tex_and_pdf_of_paper_seed_every_step_20261216 as B

B.HERE = HERE
B.SOURCES = {"ja": "論文_思考実験_一般相対性理論と標準理論はなぜ近傍平坦では極めて高精度でなぜ統合できないのか_和は交差項が打ち消し合う自己無撞着な状態では正しいという仮説と三角形ループ積の中断後の方針_20261228.md"}

if __name__ == "__main__":
    B.build("ja")
