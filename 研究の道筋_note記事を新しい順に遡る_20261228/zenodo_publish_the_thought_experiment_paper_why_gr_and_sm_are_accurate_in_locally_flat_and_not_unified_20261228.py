#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Publish the thought-experiment paper of 2026-12-28 (why general relativity and the standard theory are
highly accurate in the locally flat regime and why they are not unified) on Zenodo.

  python3 zenodo_publish_the_thought_experiment_paper_..._20261228.py reserve   # new deposition; the reserved DOIs are saved
  python3 zenodo_publish_the_thought_experiment_paper_..._20261228.py list      # print the files of the zip and their sizes
  python3 zenodo_publish_the_thought_experiment_paper_..._20261228.py zip       # build the attached zip only
  python3 zenodo_publish_the_thought_experiment_paper_..._20261228.py publish   # upload the files, put the metadata, publish

The zip holds the git-tracked files of this folder (the reading index of the 96 note articles, the check
records, the figure programs with their tables, figures and logs, the reference checks, the build scripts)
and the two .md of the paper.  The .tex and .pdf of the paper are sent as separate files.
The functions are those of zenodo_publish_paper_seed_every_step_20261216.py in the folder of the numerical
papers (that file is imported, not changed); only the folder and the file lists are set here.
The token is read from the environment variable ZENODO_TOKEN.
"""
import pathlib
import subprocess
import sys

sys.dont_write_bytecode = True
BASE = pathlib.Path(__file__).resolve().parent
SHARED = BASE.parent / "次元の生成構造" / "四元数と八元数の倍音・中心位相・波の広がり_20261204"
sys.path.insert(0, str(SHARED))
import zenodo_publish_paper_seed_every_step_20261216 as Z

TAG = "the_thought_experiment_paper_why_gr_and_sm_are_accurate_in_locally_flat_and_not_unified_20261228"
Z.BASE = BASE
# 2026-12-28: The Japanese files were renamed in the repository because the old name was
# 283 bytes and Linux allows 255 bytes for one file name (GitHub Pages checkout failed).
# The files of Zenodo v1.0 (10.5281/zenodo.25710208) keep the old name:
# "論文_思考実験_一般相対性理論と標準理論はなぜ近傍平坦では極めて高精度でなぜ統合できないのか_和は交差項が打ち消し合う自己無撞着な状態では正しいという仮説と三角形ループ積の中断後の方針_20261228"
Z.JA_STEM = "論文_思考実験_一般相対性理論と標準理論はなぜ近傍平坦で高精度でなぜ統合できないのか_20261228"
Z.EN_STEM = "paper_thought_experiment_why_general_relativity_and_the_standard_theory_are_highly_accurate_in_the_locally_flat_regime_and_not_unified_sums_are_right_on_self_consistent_states_where_cross_terms_cancel_20261228_en"
Z.DEPOSIT_JSON = BASE / f"zenodo_deposit_{TAG}.json"
Z.META_JSON = BASE / f"zenodo_metadata_{TAG}.json"
Z.RESPONSE_JSON = BASE / f"zenodo_publish_response_{TAG}.json"
Z.ZIP_PARTS = [(f"records_programs_data_figures_of_{TAG}.zip", None)]


def tracked_files():
    out = subprocess.run(["git", "-c", "core.quotepath=false", "ls-files", "--", "."],
                         cwd=BASE, capture_output=True, text=True, check=True).stdout
    files = sorted(set(l for l in out.split("\n") if l))
    stems = (Z.JA_STEM, Z.EN_STEM)
    # the two .md of the paper are added by build_zip; .tex and .pdf are sent as separate files; no zip in a zip
    return [f for f in files if not f.startswith(stems) and not f.endswith(".zip")]


Z.tracked_files = tracked_files

if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else ""
    if mode == "reserve":
        Z.reserve()
    elif mode == "list":
        fs = tracked_files()
        print(f"{len(fs)} files, {sum((BASE / f).stat().st_size for f in fs) / 1e6:.1f} MB")
        for f in fs:
            print(f"{(BASE / f).stat().st_size:10d}  {f}")
    elif mode == "zip":
        Z.build_zip()
    elif mode == "publish":
        Z.publish()
    else:
        raise SystemExit(__doc__)
