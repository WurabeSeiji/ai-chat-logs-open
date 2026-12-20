#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Publish version 1.2 of the paper of 2026-12-17 (an initial value usable as a base point for Tri) on Zenodo.

  python3 zenodo_publish_paper_base_point_initial_value_v1_2_20261221.py newversion  # draft of a new version of record 25325975; its DOI is saved
  python3 zenodo_publish_paper_base_point_initial_value_v1_2_20261221.py zip         # build the attached zip
  python3 zenodo_publish_paper_base_point_initial_value_v1_2_20261221.py publish     # remove the files copied from v1.1, upload 7 files, metadata, publish
  python3 zenodo_publish_paper_base_point_initial_value_v1_2_20261221.py verify      # compare the MD5 of the files of the draft (or record) with the local files

The functions are those of zenodo_publish_paper_base_point_initial_value_v1_1_20261217.py.
The zip holds the files of the zip of v1.1 (files of later work, whose path carries a date of 2026-12-18 or later,
and the engine binary are left out) and, added for v1.2:
  - the check of 2026-12-21 (directions moved by changes of reading for n = 1..4) with its output,
  - the analysis record of the runs of 2026-12-18 that Section 4.1 cites ([D6]), the run scripts, run records,
    readouts and plot of the runs it cites in its Sections 2 and 3 (one block changed; one cell times 1 + eps to
    5,000 and 100,000 steps; the rerun of eps = 1/16 to 16,000 steps), without the state files,
  - the publish files of v1.1 and v1.2.
The token is read from the environment variable ZENODO_TOKEN.
"""
import hashlib
import json
import re
import subprocess
import sys

sys.dont_write_bytecode = True
import zenodo_publish_paper_base_point_initial_value_v1_1_20261217 as V11

Z = V11.Z
BASE = V11.BASE
V11.V10_RECORD = 25325975          # the record that the new version is made from (v1.1)
Z.DEPOSIT_JSON = BASE / "zenodo_deposit_paper_base_point_initial_value_v1_2_20261221.json"
Z.META_JSON = BASE / "zenodo_metadata_paper_base_point_initial_value_v1_2_20261221.json"
Z.RESPONSE_JSON = BASE / "zenodo_publish_response_paper_base_point_initial_value_v1_2_20261221.json"

V04 = "unified_engine_v2/bigexp_v0_4_sparse_seed_every_step/"
ADDED_PATTERNS = [
    "check_base_point_state_dimension_of_the_directions_moved_by_changes_of_reading_*_20261221.py",
    "results/check_base_point_state_dimension_of_the_directions_moved_by_changes_of_reading_*_20261221.txt",
    "分析記録_*_20261218.md",                # the analysis record [D6] (the only record of that date)
    V04 + "run_n64_base_point_state_with_the_2x2x2_array_changed_in_one_block_only_*_20261218.py",
    V04 + "run_n64_base_point_state_with_one_cell_times_1_plus_eps_in_one_block_long_run_to_100000_steps_20261218.py",
    V04 + "run_n64_base_point_state_with_one_cell_times_1_plus_1over16_rerun_to_16000_steps_*_20261218.py",
    V04 + "runs/n64_base_point_state_with_the_2x2x2_array_changed_in_one_block_only_20261218",
    V04 + "runs/n64_base_point_state_with_one_cell_times_1_plus_eps_in_one_block_long_run_to_100000_steps_20261218",
    V04 + "runs/n64_base_point_state_with_one_cell_times_1_plus_1over16_rerun_to_16000_every_step_saved_from_15000_to_16000_20261218",
    "readout_n64_base_point_state_with_the_2x2x2_array_changed_in_one_block_only_*_20261218.py",
    "readout_n64_base_point_state_with_one_cell_times_1_plus_eps_long_run_to_100000_steps_*_20261218.py",
    "readout_n64_base_point_one_cell_times_1_plus_1over16_states_before_and_after_the_transition_*_20261218.py",
    "readout_sum_of_squares_step_increment_c_from_trajectory_n64_base_point_one_cell_times_1_plus_eps_*_20261218.py",
    "plot_sum_of_squares_step_increment_c_vs_tau_n64_base_point_one_cell_times_1_plus_eps_*_20261218.py",
    "results/readout_n64_base_point_state_with_the_2x2x2_array_changed_in_one_block_only_*_20261218*",
    "results/readout_n64_base_point_state_with_one_cell_times_1_plus_eps_long_run_to_100000_steps_*_20261218*",
    "results/readout_n64_base_point_one_cell_times_1_plus_1over16_states_before_and_after_the_transition_*_20261218*",
    "results/readout_sum_of_squares_step_increment_c_from_trajectory_n64_base_point_one_cell_times_1_plus_eps_*_20261218*",
    "results/plot_sum_of_squares_step_increment_c_vs_tau_n64_base_point_one_cell_times_1_plus_eps_*_20261218*",
    "zenodo_*_paper_base_point_initial_value_v1_1_20261217.*",
    "zenodo_publish_paper_base_point_initial_value_v1_2_20261221.py",
    "zenodo_metadata_paper_base_point_initial_value_v1_2_20261221.json",
    "zenodo_deposit_paper_base_point_initial_value_v1_2_20261221.json",
]
LATER = re.compile(r"2026121[89]|202612[23]\d")
_files_of_v1_1_lists = Z.tracked_files


def tracked_files():
    files = [f for f in _files_of_v1_1_lists() if not LATER.search(f) and not f.endswith("_engine")]
    out = subprocess.run(["git", "-c", "core.quotepath=false", "ls-files", "--"] + ADDED_PATTERNS,
                         cwd=BASE, capture_output=True, text=True, check=True).stdout
    added = [l for l in out.split("\n") if l]
    return sorted(set(files) | set(added))


Z.tracked_files = tracked_files


def local_files():
    return [BASE / f"{Z.JA_STEM}.{e}" for e in ("md", "tex", "pdf")] + \
           [BASE / f"{Z.EN_STEM}.{e}" for e in ("md", "tex", "pdf")] + [BASE / n for n, _ in Z.ZIP_PARTS]


def verify():
    dep = json.load(open(Z.DEPOSIT_JSON, encoding="utf-8"))
    files = json.loads(Z.curl(f"https://zenodo.org/api/deposit/depositions/{dep['id']}/files"))
    remote = {f["filename"]: f["checksum"] for f in files}
    ok = len(remote) == len(local_files())
    for fp in local_files():
        md5 = hashlib.md5(fp.read_bytes()).hexdigest()
        same = remote.get(fp.name) == md5
        ok &= same
        print("  ", "same" if same else "DIFFERENT", fp.name[:90], md5)
    print("files on Zenodo:", len(remote), "local:", len(local_files()), "all the same:", ok)
    return ok


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else ""
    if mode == "newversion":
        V11.newversion()
    elif mode == "zip":
        Z.build_zip()
    elif mode == "publish":
        V11.remove_copied_files()
        Z.publish()
    elif mode == "verify":
        verify()
    elif mode == "list":
        fs = tracked_files()
        print(len(fs), "files;", sum((BASE / f).stat().st_size for f in fs) / 1e6, "MB")
        print("\n".join(f for f in fs if "2026121" in f and LATER.search(f))[:6000])
    else:
        raise SystemExit(__doc__)
