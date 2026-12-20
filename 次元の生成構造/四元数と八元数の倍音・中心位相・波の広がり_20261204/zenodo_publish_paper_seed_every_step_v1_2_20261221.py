#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Publish version 1.2 of the paper of 2026-12-16 (a seed added to every state at every step) on Zenodo.

  python3 zenodo_publish_paper_seed_every_step_v1_2_20261221.py newversion  # draft of a new version of record 25328245; its DOI is saved
  python3 zenodo_publish_paper_seed_every_step_v1_2_20261221.py zip         # build the 3 attached zips
  python3 zenodo_publish_paper_seed_every_step_v1_2_20261221.py publish     # remove the files copied from v1.1, upload 9 files, metadata, publish
  python3 zenodo_publish_paper_seed_every_step_v1_2_20261221.py verify      # compare the MD5 of the files of the draft (or record) with the local files

The functions are those of zenodo_publish_paper_seed_every_step_v1_1_20261217.py.  No run was added in v1.2.
The zips hold the files of the zips of v1.1 (the engine folders have grown since with runs of later work; files whose
path carries a date of 2026-12-18 or later, and the engine binaries, are left out) and, added for v1.2, the check of
the mantissa bits held by GMP (2026-12-21) with its output and the publish files of v1.1 and v1.2.
The token is read from the environment variable ZENODO_TOKEN.
"""
import re
import sys

sys.dont_write_bytecode = True
import zenodo_publish_paper_seed_every_step_v1_1_20261217 as V11

Z = V11.Z
BASE = Z.BASE
V11.V10_RECORD = 25328245          # the record that the new version is made from (v1.1)
Z.DEPOSIT_JSON = BASE / "zenodo_deposit_paper_seed_every_step_v1_2_20261221.json"
Z.META_JSON = BASE / "zenodo_metadata_paper_seed_every_step_v1_2_20261221.json"
Z.RESPONSE_JSON = BASE / "zenodo_publish_response_paper_seed_every_step_v1_2_20261221.json"
ADDED = [
    "check_gmp_mantissa_bits_held_for_precision_256_512_1024_limbs_and_smallest_increment_kept_by_addition_20261221.cpp",
    "results/check_gmp_mantissa_bits_held_for_precision_256_512_1024_limbs_and_smallest_increment_kept_by_addition_20261221.txt",
    "zenodo_publish_paper_seed_every_step_v1_2_20261221.py",
    "zenodo_metadata_paper_seed_every_step_v1_2_20261221.json",
    "zenodo_deposit_paper_seed_every_step_v1_2_20261221.json",
]
LATER = re.compile(r"2026121[89]|202612[23]\d")
_files_of_v1_1_lists = Z.tracked_files


def tracked_files():
    files = [f for f in _files_of_v1_1_lists() if not LATER.search(f) and not f.endswith("_engine")]
    missing = [f for f in ADDED if not (BASE / f).exists()]
    assert not missing, missing
    return sorted(set(files) | set(ADDED))


Z.tracked_files = tracked_files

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
        V11.verify()
    elif mode == "list":
        print(len(tracked_files()))
    else:
        raise SystemExit(__doc__)
