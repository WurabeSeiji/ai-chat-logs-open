#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Publish version 1.2 of the paper of 2026-12-20 (localized harmonic structure and base wave in the seedless packed state of Tri) on Zenodo.

  python3 zenodo_publish_paper_harmonics_base_wave_and_phase_lattice_v1_2_20261221.py newversion  # draft of a new version of record 25464092; its DOI is saved
  python3 zenodo_publish_paper_harmonics_base_wave_and_phase_lattice_v1_2_20261221.py metadata    # the metadata file, made from that of the previous version
  python3 zenodo_publish_paper_harmonics_base_wave_and_phase_lattice_v1_2_20261221.py list        # the files of the zip(s), compared with the existing zip(s)
  python3 zenodo_publish_paper_harmonics_base_wave_and_phase_lattice_v1_2_20261221.py zip         # build the attached zip(s)
  python3 zenodo_publish_paper_harmonics_base_wave_and_phase_lattice_v1_2_20261221.py publish     # remove the files copied from the previous version, upload, metadata, publish
  python3 zenodo_publish_paper_harmonics_base_wave_and_phase_lattice_v1_2_20261221.py verify      # compare the MD5 of the files of the draft (or record) with the local files

The file lists and functions are those of zenodo_publish_paper_harmonics_base_wave_and_phase_lattice_v1_1_20261221.py.
No run and no computation was added in v1.2.  Figure 16 was remade by its plotting program, which is already in the zip
(the note of the right panel now gives s = 2, 4, 6).  Added to the zip: the publish files of v1.1 and v1.2.
The token is read from the environment variable ZENODO_TOKEN.
"""
import hashlib
import json
import subprocess
import sys

sys.dont_write_bytecode = True
import zenodo_publish_paper_harmonics_base_wave_and_phase_lattice_v1_1_20261221 as H11

Z = H11.Z
BASE = H11.BASE
H11.V11.V10_RECORD = 25464092      # the record that the new version is made from (v1.1)
Z.DEPOSIT_JSON = BASE / "zenodo_deposit_paper_harmonics_base_wave_and_phase_lattice_v1_2_20261221.json"
Z.META_JSON = BASE / "zenodo_metadata_paper_harmonics_base_wave_and_phase_lattice_v1_2_20261221.json"
Z.RESPONSE_JSON = BASE / "zenodo_publish_response_paper_harmonics_base_wave_and_phase_lattice_v1_2_20261221.json"
PREV_META = BASE / "zenodo_metadata_paper_harmonics_base_wave_and_phase_lattice_v1_1_20261221.json"
PREV_VERSION, VERSION = "v1.1", "v1.2"
NEWVERSION = H11.V11.newversion
REMOVE_COPIED = H11.V11.remove_copied_files
CHANGES = ("<p><b>Changes in v1.2</b> (2026-12-21), after the three AI reviews of v1.1 on XSci. (1) The note in the right panel of Figure 16 wrote the "
           "sets of levels where the difference is taken (1, 2, 1+2) as s; by the definition of Section 2.4 these are s = 2, 4, 6. The plotting program was "
           "corrected and the figure remade; the lines and the numbers are the same. (2) &ldquo;The harmonic structure is determined by the resolution N&rdquo; "
           "of claim 2: it is now stated in the abstract and in claim 2 that what N determines is the number of levels, and that the 8 harmonics and their equal "
           "weights do not depend on N. (3) Section 5.2 now states that the map A used by the derivation for one index exchanges the halves of the first and the "
           "third index at the same time, so the equal spacings of the 3 indices are not shown independently of one another. (4) The abstract now states that the "
           "relation of the sphere held in 0 of 24 cases for the pair phases inside one state (Section 8.3). Appendix E gives the result for every point raised. "
           "Claims 1 to 4 and the numbers are unchanged; no run and no computation was added.</p>")
ADDED_PATTERNS = [
    "zenodo_publish_response_paper_harmonics_base_wave_and_phase_lattice_v1_1_20261221.json",
    "zenodo_publish_paper_harmonics_base_wave_and_phase_lattice_v1_2_20261221.py",
    "zenodo_metadata_paper_harmonics_base_wave_and_phase_lattice_v1_2_20261221.json",
    "zenodo_deposit_paper_harmonics_base_wave_and_phase_lattice_v1_2_20261221.json",
]
_files_of_previous_version = H11.tracked_files


def git_ls(patterns):
    out = subprocess.run(["git", "-c", "core.quotepath=false", "ls-files", "--"] + patterns,
                         cwd=BASE, capture_output=True, text=True, check=True).stdout
    return [l for l in out.split("\n") if l]


def tracked_files():
    added = git_ls(ADDED_PATTERNS)
    assert len(added) >= len(ADDED_PATTERNS), ("a pattern matched nothing (new files must be added to git first)", added)
    return sorted(set(_files_of_previous_version()) | set(added))


Z.tracked_files = tracked_files


def make_metadata():
    """The metadata of the previous version with the version number changed and one paragraph on the changes added."""
    assert not Z.META_JSON.exists(), "already made: " + Z.META_JSON.name
    d = json.load(open(PREV_META, encoding="utf-8"))
    m = d["metadata"]
    assert m["version"] == PREV_VERSION, m["version"]
    m["version"] = VERSION
    m["publication_date"] = "2026-12-21"
    m["description"] = m["description"] + CHANGES
    json.dump(d, open(Z.META_JSON, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    print("written", Z.META_JSON.name, "description", len(m["description"]), "characters")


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
    old = set()
    for n, _ in Z.ZIP_PARTS:
        if (BASE / n).exists():
            old |= set(zipfile.ZipFile(BASE / n).namelist())
    new = set(fs)
    print("in the existing zips:", len(old))
    print("not in the existing zips (%d):" % len(new - old)); print("\n".join("  + " + f for f in sorted(new - old)))
    print("only in the existing zips (%d):" % len(old - new)); print("\n".join("  - " + f for f in sorted(old - new)))


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else ""
    if mode == "newversion":
        NEWVERSION()
    elif mode == "metadata":
        make_metadata()
    elif mode == "zip":
        Z.build_zip()
    elif mode == "publish":
        REMOVE_COPIED()
        Z.publish()
    elif mode == "verify":
        verify()
    elif mode == "list":
        list_files()
    else:
        raise SystemExit(__doc__)
