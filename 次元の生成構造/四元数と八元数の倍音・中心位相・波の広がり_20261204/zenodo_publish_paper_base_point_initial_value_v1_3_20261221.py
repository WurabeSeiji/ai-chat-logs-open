#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Publish version 1.3 of the paper of 2026-12-17 (an initial value usable as a base point for Tri) on Zenodo.

  python3 zenodo_publish_paper_base_point_initial_value_v1_3_20261221.py newversion  # draft of a new version of record 25462879; its DOI is saved
  python3 zenodo_publish_paper_base_point_initial_value_v1_3_20261221.py metadata    # the metadata file, made from that of the previous version
  python3 zenodo_publish_paper_base_point_initial_value_v1_3_20261221.py list        # the files of the zip(s), compared with the existing zip(s)
  python3 zenodo_publish_paper_base_point_initial_value_v1_3_20261221.py zip         # build the attached zip(s)
  python3 zenodo_publish_paper_base_point_initial_value_v1_3_20261221.py publish     # remove the files copied from the previous version, upload, metadata, publish
  python3 zenodo_publish_paper_base_point_initial_value_v1_3_20261221.py verify      # compare the MD5 of the files of the draft (or record) with the local files

The file lists and functions are those of zenodo_publish_paper_base_point_initial_value_v1_2_20261221.py.
Added to the zip for v1.3: the check of 2026-12-21 (the reversal of the sign of a mixed label is the conjugation by the
element E_+; E_+ = +-diag(1,-1) for the 8 stable arrays) with its output, and the publish files of v1.2 and v1.3.
Figure 5 was remade by the plotting program that is already in the zip.
The token is read from the environment variable ZENODO_TOKEN.
"""
import hashlib
import json
import subprocess
import sys

sys.dont_write_bytecode = True
import zenodo_publish_paper_base_point_initial_value_v1_2_20261221 as V12

Z = V12.Z
BASE = V12.BASE
V12.V11.V10_RECORD = 25462879      # the record that the new version is made from (v1.2)
Z.DEPOSIT_JSON = BASE / "zenodo_deposit_paper_base_point_initial_value_v1_3_20261221.json"
Z.META_JSON = BASE / "zenodo_metadata_paper_base_point_initial_value_v1_3_20261221.json"
Z.RESPONSE_JSON = BASE / "zenodo_publish_response_paper_base_point_initial_value_v1_3_20261221.json"
PREV_META = BASE / "zenodo_metadata_paper_base_point_initial_value_v1_2_20261221.json"
PREV_VERSION, VERSION = "v1.2", "v1.3"
NEWVERSION = V12.V11.newversion
REMOVE_COPIED = V12.V11.remove_copied_files
CHANGES = ("<p><b>Changes in v1.3</b> (2026-12-21), after the three AI reviews of v1.2 on XSci. The step that was missing in the "
           "derivation of Section 3.2 was written: reversing the sign of one of the mixed labels is the conjugation of the slices by the "
           "element E<sub>+</sub> on the side whose coefficient is +, so Tri(M)<sub>j</sub> = 4 E<sub>+</sub> M<sub>j</sub> E<sub>+</sub><sup>&minus;1</sup>; "
           "for the 8 stable arrays E<sub>+</sub> = &plusmn;diag(1, &minus;1) (new check program in exact integers over the 256 sign arrays, with an "
           "example whose E<sub>+</sub> is not diagonal). &ldquo;A difference of curvature from place to place&rdquo; in Claim 5 and Section 3.4 was changed to "
           "&ldquo;a difference from block to block&rdquo;; inside one block the cells fall into 4 kinds and the couplings into 2. The abstract now states that the "
           "state with one cell made larger by 1/16 leaves after about 15,400 steps, and Section 4.1 that the 2 runs that did not leave during "
           "100,000 steps do not show the range of attraction. The products in Section 3.3 are written in entries, the values of n compared in "
           "Section 3.4 are stated, and the note of Figure 5 on the growth of the exponent was corrected with the formula for its bit length "
           "(figure remade). The numerical values and the counts do not change; no run was added. The list of changes is Appendix F.</p>")
ADDED_PATTERNS = [
    "check_base_point_2x2x2_sign_arrays_mixed_label_sign_flip_equals_conjugation_by_the_slice_combination_*_20261221.py",
    "results/check_base_point_2x2x2_sign_arrays_mixed_label_sign_flip_equals_conjugation_by_the_slice_combination_*_20261221.txt",
    "zenodo_publish_response_paper_base_point_initial_value_v1_2_20261221.json",
    "zenodo_publish_paper_base_point_initial_value_v1_3_20261221.py",
    "zenodo_metadata_paper_base_point_initial_value_v1_3_20261221.json",
    "zenodo_deposit_paper_base_point_initial_value_v1_3_20261221.json",
]
_files_of_previous_version = V12.tracked_files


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
