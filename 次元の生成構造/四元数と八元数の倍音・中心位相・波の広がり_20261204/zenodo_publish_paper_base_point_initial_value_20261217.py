#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Publish the paper of 2026-12-17 (an initial value usable as a base point for Tri) on Zenodo.

  python3 zenodo_publish_paper_base_point_initial_value_20261217.py reserve   # new deposition; the reserved DOIs are saved
  python3 zenodo_publish_paper_base_point_initial_value_20261217.py zip       # build the attached zip only
  python3 zenodo_publish_paper_base_point_initial_value_20261217.py publish   # upload 7 files, put the metadata, publish

The zip holds the files of the repository that Appendix A and B of the paper name: the engine v0_4 (source, Makefile),
the run scripts and run records of the runs of this paper (N = 8, 64, 512; trajectories, run arguments, summaries),
the readout, check and plot programs, their outputs under results/, the figures, the export script of the viewer,
the analysis record, and the two .md files.
The state files (states/), the initial-value file of N = 512 (29 MB) and the engine binary are not in the repository
and not in the zip.  Where a run record holds an absolute path, the home folder is written as "~" in the zip.
The functions are those of zenodo_publish_paper_seed_every_step_20261216.py; only the file lists are set here.
The token is read from the environment variable ZENODO_TOKEN.
"""
import pathlib
import subprocess
import sys

sys.dont_write_bytecode = True
import zenodo_publish_paper_seed_every_step_20261216 as Z

BASE = pathlib.Path(__file__).resolve().parent
Z.JA_STEM = "論文_三角形ループ積の基点として使える初期値_2x2x2の符号配列を全区画に敷き詰めた状態は種なしで崩れない_20261217"
Z.EN_STEM = "paper_triangle_loop_product_an_initial_value_usable_as_a_base_point_2x2x2_sign_array_in_every_block_does_not_collapse_without_seed_20261217_en"
Z.ZIP_PARTS = [("programs_data_figures_paper_base_point_initial_value_20261217.zip", None)]
Z.DEPOSIT_JSON = BASE / "zenodo_deposit_paper_base_point_initial_value_20261217.json"
Z.META_JSON = BASE / "zenodo_metadata_paper_base_point_initial_value_20261217.json"
Z.RESPONSE_JSON = BASE / "zenodo_publish_response_paper_base_point_initial_value_20261217.json"

V04 = "unified_engine_v2/bigexp_v0_4_sparse_seed_every_step/"
TRACKED = [V04, "unity_tri_state_viewer_20261212/tools", "results/paper_base_point_initial_value_figures_20261217"]
PATTERNS = [
    "check_*_2026121[67].py", "results/check_*_2026121[67].*",
    "readout_n*_period_2_*", "results/readout_n*_period_2_*",
    "readout_inner_8x8x8_factor_tri_decomposition_20261214.py",      # imported by one check program
    "plot_paper_base_point_initial_value_*", "build_tex_and_pdf_of_paper_base_point_initial_value_20261217.py",
    "build_tex_and_pdf_of_paper_seed_every_step_20261216.py",          # the typesetting, imported
    "zenodo_*_paper_base_point_initial_value_20261217.*", "zenodo_publish_paper_seed_every_step_20261216.py",
    "分析記録_読み方によらない自由度の数え上げとTriで保たれる自由度_20261217.md",
]


def tracked_files():
    out = subprocess.run(["git", "-c", "core.quotepath=false", "ls-files", "--"] + TRACKED + PATTERNS,
                         cwd=BASE, capture_output=True, text=True, check=True).stdout
    files = sorted(set(l for l in out.split("\n") if l))
    # of the runs of engine v0_4, only those of this paper (the runs of the paper of 2026-12-16 are in its own record)
    return [f for f in files if not f.startswith(V04 + "runs/") or "_period_2_sign_array" in f]


Z.tracked_files = tracked_files

if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else ""
    if mode == "reserve":
        Z.reserve()
    elif mode == "zip":
        Z.build_zip()
    elif mode == "publish":
        Z.publish()
    else:
        raise SystemExit(__doc__)
