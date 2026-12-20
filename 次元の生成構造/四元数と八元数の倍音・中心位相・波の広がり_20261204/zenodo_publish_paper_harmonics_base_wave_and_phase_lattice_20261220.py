#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Publish the paper of 2026-12-20 (localized harmonic structure and base wave in the seedless packed state of Tri) on Zenodo.

  python3 zenodo_publish_paper_harmonics_base_wave_and_phase_lattice_20261220.py reserve   # new deposition; the reserved DOIs are saved
  python3 zenodo_publish_paper_harmonics_base_wave_and_phase_lattice_20261220.py zip       # build the attached zip only
  python3 zenodo_publish_paper_harmonics_base_wave_and_phase_lattice_20261220.py publish   # upload 7 files, put the metadata, publish

The zip holds the files of the repository that Appendix A and B of the paper name: the engine v0_4 (source, Makefile),
the run scripts and run records of the runs R1 to R9 of the paper (trajectories, run arguments, summaries),
the analysis, readout and figure programs of 2026-12-18 to 2026-12-20, their outputs under results/ (figures, inputs, run records),
the export script of the viewer, the analysis record of 2026-12-18, the notes on the citations, and the two .md files.
Left out of the zip (they are in the repository): the run records of the runs of those days that the paper does not use
(the base-point state of N = 64 and the placements on 32 index pairs; Appendix A.1), and the frame data for the viewer
(results/*_frames/, 47 MB; written by the two readout programs of 2026-12-18 from the states).
The state files (states/) and the engine binary are not in the repository and not in the zip.
Where a run record holds an absolute path, the home folder is written as "~" in the zip.
The functions are those of zenodo_publish_paper_seed_every_step_20261216.py; only the file lists are set here.
The token is read from the environment variable ZENODO_TOKEN.
"""
import pathlib
import re
import subprocess
import sys

sys.dont_write_bytecode = True
import zenodo_publish_paper_seed_every_step_20261216 as Z

BASE = pathlib.Path(__file__).resolve().parent
Z.JA_STEM = "論文_三角形ループ積の種なしの状態にある局在した倍音構造とベース波_背景を置かずに等間隔の格子を位相差で読む_発展方向の長い周期のうなりには種が要る_20261220"
Z.EN_STEM = "paper_triangle_loop_product_localized_harmonics_and_base_wave_in_the_seedless_state_equally_spaced_lattice_read_as_phase_differences_without_background_long_period_beat_in_development_direction_needs_a_seed_20261220_en"
Z.ZIP_PARTS = [("programs_data_figures_paper_harmonics_base_wave_and_phase_lattice_20261220.zip", None)]
Z.DEPOSIT_JSON = BASE / "zenodo_deposit_paper_harmonics_base_wave_and_phase_lattice_20261220.json"
Z.META_JSON = BASE / "zenodo_metadata_paper_harmonics_base_wave_and_phase_lattice_20261220.json"
Z.RESPONSE_JSON = BASE / "zenodo_publish_response_paper_harmonics_base_wave_and_phase_lattice_20261220.json"

V04 = "unified_engine_v2/bigexp_v0_4_sparse_seed_every_step/"
TRACKED = [V04, "unity_tri_state_viewer_20261212/tools"]
PATTERNS = [
    "analysis_*_2026121[89].py", "analysis_*_20261220.py", "readout_*_2026121[89].py", "readout_*_20261220.py",
    "figure_*_2026121[89].py", "figure_*_20261220.py", "paper_figures_harmonics_and_central_phase_common_style_and_saving_20261220.py",
    "results/analysis_*_2026121[89]*", "results/analysis_*_20261220*", "results/readout_*_2026121[89]*", "results/readout_*_20261220*",
    "results/figure_*_2026121[89]*", "results/figure_*_20261220*",
    "build_tex_and_pdf_of_paper_harmonics_base_wave_and_phase_lattice_20261220.py",
    "build_tex_and_pdf_of_paper_seed_every_step_20261216.py",          # the typesetting, imported
    "zenodo_*_paper_harmonics_base_wave_and_phase_lattice_20261220.*", "zenodo_publish_paper_seed_every_step_20261216.py",
    "分析記録_基点の状態と全位置に詰めた状態に変更を1回入れる実験_安定な配列の探索_20261218.md",
    "引用文献の整理_倍音構造と中心位相の論文_自己引用と外部引用_引く箇所と原文が言っていること_20261220.md",
]
DAYS = re.compile(r"_2026121[89]|_20261220")
PAPER_RUNS = ("n8_all_64_positions", "n64_all_32768_positions", "n8_rank_1_state")   # R1 to R9


def tracked_files():
    out = subprocess.run(["git", "-c", "core.quotepath=false", "ls-files", "--"] + TRACKED + PATTERNS,
                         cwd=BASE, capture_output=True, text=True, check=True).stdout
    files = sorted(set(l for l in out.split("\n") if l))
    # of engine v0_4: the run scripts of 2026-12-18 to 2026-12-20 and the run records of R1 to R9 (earlier ones are in the records of [S] and [B])
    def keep(f):
        if f.startswith("results/") and "_frames/" in f:
            return False
        if not f.startswith(V04):
            return True
        rest = f[len(V04):]
        if rest.startswith("runs/"):
            return rest.split("/")[1].startswith(PAPER_RUNS)
        if rest.startswith("run_"):
            return bool(DAYS.search(rest))
        return True
    return [f for f in files if keep(f)]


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
