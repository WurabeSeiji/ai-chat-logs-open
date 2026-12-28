#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Publish version 1.1 of the thought-experiment paper of 2026-12-28 on Zenodo.

  python3 zenodo_publish_the_thought_experiment_paper_..._v1_1_20261228.py newversion  # draft of a new version of record 25710208; its DOI is saved
  python3 zenodo_publish_the_thought_experiment_paper_..._v1_1_20261228.py metadata    # the metadata file, made from that of v1.0
  python3 zenodo_publish_the_thought_experiment_paper_..._v1_1_20261228.py list        # number of files and size of the zip
  python3 zenodo_publish_the_thought_experiment_paper_..._v1_1_20261228.py zip         # build the attached zip
  python3 zenodo_publish_the_thought_experiment_paper_..._v1_1_20261228.py publish     # remove the files copied from v1.0, upload 7 files, metadata, publish
  python3 zenodo_publish_the_thought_experiment_paper_..._v1_1_20261228.py verify      # compare the MD5 of the files on Zenodo with the local files

v1.1 changes the file name of the Japanese version only.  The name of v1.0 was 283 bytes; Linux allows 255 bytes
for one file name, so the checkout of the repository failed on GitHub (GitHub Pages was not deployed).  The text of
the paper is unchanged except the lines of date, version, Version DOI and the version history.
The file lists are those of the v1.0 script (imported; it now holds the short Japanese name).  The functions
newversion and remove_copied_files are those of zenodo_publish_paper_base_point_initial_value_v1_1_20261217.py
in the folder of the numerical papers (imported, not changed).
The token is read from the environment variable ZENODO_TOKEN.
"""
import hashlib
import json
import pathlib
import sys

sys.dont_write_bytecode = True
BASE = pathlib.Path(__file__).resolve().parent
SHARED = BASE.parent / "次元の生成構造" / "四元数と八元数の倍音・中心位相・波の広がり_20261204"
sys.path.insert(0, str(SHARED))
sys.path.insert(0, str(BASE))
import zenodo_publish_paper_base_point_initial_value_v1_1_20261217 as V11   # functions (it sets the lists of another paper on Z)
import zenodo_publish_the_thought_experiment_paper_why_gr_and_sm_are_accurate_in_locally_flat_and_not_unified_20261228 as P   # sets the lists of this paper on Z

Z = P.Z
assert V11.Z is Z and Z.BASE == BASE
TAG = P.TAG
V11.V10_RECORD = 25710208          # the record that the new version is made from (v1.0)
PREV_META = BASE / f"zenodo_metadata_{TAG}.json"
Z.DEPOSIT_JSON = BASE / f"zenodo_deposit_{TAG[:-9]}_v1_1_20261228.json"
Z.META_JSON = BASE / f"zenodo_metadata_{TAG[:-9]}_v1_1_20261228.json"
Z.RESPONSE_JSON = BASE / f"zenodo_publish_response_{TAG[:-9]}_v1_1_20261228.json"
PREV_VERSION, VERSION = "v1.0", "v1.1"
CHANGES = ("<p><b>Changes in v1.1</b> (2026-12-28). Only the file name of the Japanese version (md, tex, pdf) was shortened. "
           "The name used in v1.0 was 283 bytes long; Linux allows 255 bytes for one file name, so the repository could not be "
           "checked out on GitHub and GitHub Pages was not deployed. The text of the paper is the same as v1.0, except the lines of "
           "date, version and Version DOI and one entry added to the version history. The figures, the hypotheses and the references are unchanged.</p>")


def make_metadata():
    """The metadata of v1.0 with the version number changed and one paragraph on the changes added."""
    assert not Z.META_JSON.exists(), "already made: " + Z.META_JSON.name
    d = json.load(open(PREV_META, encoding="utf-8"))
    m = d["metadata"]
    assert m["version"] == PREV_VERSION, m["version"]
    m["version"] = VERSION
    m["publication_date"] = "2026-12-28"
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


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else ""
    if mode == "newversion":
        V11.newversion()
    elif mode == "metadata":
        make_metadata()
    elif mode == "list":
        fs = P.tracked_files()
        print(f"{len(fs)} files, {sum((BASE / f).stat().st_size for f in fs) / 1e6:.1f} MB")
    elif mode == "zip":
        Z.build_zip()
    elif mode == "publish":
        V11.remove_copied_files()
        Z.publish()
    elif mode == "verify":
        verify()
    else:
        raise SystemExit(__doc__)
