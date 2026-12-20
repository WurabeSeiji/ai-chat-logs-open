#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Publish version 1.1 of the paper of 2026-12-20 (localized harmonic structure and base wave in the seedless packed state of Tri) on Zenodo.

  python3 zenodo_publish_paper_harmonics_base_wave_and_phase_lattice_v1_1_20261221.py newversion  # draft of a new version of record 25454508; its DOI is saved
  python3 zenodo_publish_paper_harmonics_base_wave_and_phase_lattice_v1_1_20261221.py list        # the files of the zip, compared with the zip of v1.0
  python3 zenodo_publish_paper_harmonics_base_wave_and_phase_lattice_v1_1_20261221.py zip         # build the attached zip
  python3 zenodo_publish_paper_harmonics_base_wave_and_phase_lattice_v1_1_20261221.py publish     # remove the files copied from v1.0, upload 7 files, metadata, publish
  python3 zenodo_publish_paper_harmonics_base_wave_and_phase_lattice_v1_1_20261221.py verify      # compare the MD5 of the files of the draft (or record) with the local files

The file lists are those of zenodo_publish_paper_harmonics_base_wave_and_phase_lattice_20261220.py (v1.0); the functions
newversion and remove_copied_files are those of zenodo_publish_paper_base_point_initial_value_v1_1_20261217.py.
Added to the zip for v1.1: the check of 2026-12-21 (slice sums along each index, the maps that exchange the two halves,
their commuting with Tri) with its output, and the publish files of v1.1.
Left out, as in v1.0: files of the note article for general readers (not part of the paper), state files, the engine binary.
The token is read from the environment variable ZENODO_TOKEN.
"""
import hashlib
import json
import subprocess
import sys

sys.dont_write_bytecode = True
import zenodo_publish_paper_base_point_initial_value_v1_1_20261217 as V11   # functions (it sets the lists of another paper on Z)
import zenodo_publish_paper_harmonics_base_wave_and_phase_lattice_20261220 as H   # sets the lists of this paper on Z

Z = H.Z
BASE = H.BASE
assert V11.Z is Z
V11.V10_RECORD = 25454508          # the record that the new version is made from (v1.0)
Z.DEPOSIT_JSON = BASE / "zenodo_deposit_paper_harmonics_base_wave_and_phase_lattice_v1_1_20261221.json"
Z.META_JSON = BASE / "zenodo_metadata_paper_harmonics_base_wave_and_phase_lattice_v1_1_20261221.json"
Z.RESPONSE_JSON = BASE / "zenodo_publish_response_paper_harmonics_base_wave_and_phase_lattice_v1_1_20261221.json"

ADDED_PATTERNS = [
    "check_array_1_and_packed_n8_state_slice_sums_along_each_index_*_20261221.py",
    "results/check_array_1_and_packed_n8_state_slice_sums_along_each_index_*_20261221.txt",
    "zenodo_publish_paper_harmonics_base_wave_and_phase_lattice_v1_1_20261221.py",
    "zenodo_metadata_paper_harmonics_base_wave_and_phase_lattice_v1_1_20261221.json",
    "zenodo_deposit_paper_harmonics_base_wave_and_phase_lattice_v1_1_20261221.json",
    "zenodo_publish_paper_base_point_initial_value_v1_1_20261217.py",      # imported for its functions
    "zenodo_publish_paper_base_point_initial_value_20261217.py",           # imported by the line above
]
_files_of_v1_0_lists = H.tracked_files


def tracked_files():
    files = [f for f in _files_of_v1_0_lists() if "note_article" not in f and not f.endswith("_engine")]
    out = subprocess.run(["git", "-c", "core.quotepath=false", "ls-files", "--"] + ADDED_PATTERNS,
                         cwd=BASE, capture_output=True, text=True, check=True).stdout
    return sorted(set(files) | set(l for l in out.split("\n") if l))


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


def list_files():
    import zipfile
    fs = tracked_files()
    print(len(fs), "files;", round(sum((BASE / f).stat().st_size for f in fs) / 1e6, 1), "MB")
    zp = BASE / Z.ZIP_PARTS[0][0]
    if zp.exists():
        old = set(zipfile.ZipFile(zp).namelist())
        new = set(fs)
        print("in the existing zip:", len(old))
        print("not in the existing zip (%d):" % len(new - old)); print("\n".join("  + " + f for f in sorted(new - old)))
        print("only in the existing zip (%d):" % len(old - new)); print("\n".join("  - " + f for f in sorted(old - new)))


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
        list_files()
    else:
        raise SystemExit(__doc__)
