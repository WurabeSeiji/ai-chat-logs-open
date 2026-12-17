#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Publish version 1.1 of the paper of 2026-12-17 (an initial value usable as a base point for Tri) on Zenodo.

  python3 zenodo_publish_paper_base_point_initial_value_v1_1_20261217.py newversion  # draft of a new version of record 25323243; its DOI is saved
  python3 zenodo_publish_paper_base_point_initial_value_v1_1_20261217.py zip         # build the attached zip
  python3 zenodo_publish_paper_base_point_initial_value_v1_1_20261217.py publish     # remove the files copied from v1.0, upload 7 files, metadata, publish

File lists and the zip are those of zenodo_publish_paper_base_point_initial_value_20261217.py (v1.0); the functions are
those of zenodo_publish_paper_seed_every_step_20261216.py.  Only the deposit, metadata and response files differ.
The token is read from the environment variable ZENODO_TOKEN.
Record of 2026-12-17: the first call of "newversion" got an empty answer from Zenodo and no draft was made (checked);
the same request was sent again with curl, the draft 25325975 was made, and its record was saved by hand to the deposit file.
"""
import json
import sys
import time

sys.dont_write_bytecode = True
import zenodo_publish_paper_base_point_initial_value_20261217 as P1   # sets the file lists on Z

Z = P1.Z
BASE = P1.BASE
V10_RECORD = 25323243
Z.DEPOSIT_JSON = BASE / "zenodo_deposit_paper_base_point_initial_value_v1_1_20261217.json"
Z.META_JSON = BASE / "zenodo_metadata_paper_base_point_initial_value_v1_1_20261217.json"
Z.RESPONSE_JSON = BASE / "zenodo_publish_response_paper_base_point_initial_value_v1_1_20261217.json"


def newversion():
    assert not Z.DEPOSIT_JSON.exists(), "already made: " + Z.DEPOSIT_JSON.name
    out = Z.curl("-X", "POST", f"https://zenodo.org/api/deposit/depositions/{V10_RECORD}/actions/newversion")
    d = json.loads(out)
    assert "links" in d, out[:2000]
    if d.get("id") == V10_RECORD:                    # older answer: the published record with a link to the draft
        d = json.loads(Z.curl(d["links"]["latest_draft"]))
    else:                                            # the answer is the draft itself; read it again to have its file list
        d = json.loads(Z.curl(f"https://zenodo.org/api/deposit/depositions/{d['id']}"))
    assert "id" in d and d["id"] != V10_RECORD, out[:2000]
    json.dump(d, open(Z.DEPOSIT_JSON, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    print("draft", d["id"], "version DOI", d["metadata"]["prereserve_doi"]["doi"],
          "concept DOI 10.5281/zenodo." + str(d["conceptrecid"]), "files copied from v1.0:", len(d.get("files", [])))


def remove_copied_files():
    """Remove the files that the draft had when it was made.  Zenodo answered 500 and error bodies on 2026-12-17,
    so the list and each removal are tried again after a wait; the list is read again each time."""
    dep = json.load(open(Z.DEPOSIT_JSON, encoding="utf-8"))
    depid = dep["id"]
    old = {f["id"] for f in dep.get("files", [])}          # the files that the draft had when it was made
    for attempt in range(8):
        out = Z.curl(f"https://zenodo.org/api/deposit/depositions/{depid}/files")
        try:
            files = json.loads(out)
        except ValueError:
            files = None
        if not isinstance(files, list):
            print("  list of files: no list in the answer; waiting", str(out)[:200])
            time.sleep(30)
            continue
        left = [f for f in files if f["id"] in old]
        if not left:
            print("  no copy of v1.0 is left in the draft; files now:", len(files))
            return
        for f in left:
            code = Z.curl("-o", "/dev/null", "-w", "%{http_code}", "-X", "DELETE",
                          f"https://zenodo.org/api/deposit/depositions/{depid}/files/{f['id']}")
            print("  removed from the draft (copy of v1.0):", f["filename"], code)
        time.sleep(20)
    raise SystemExit("copies of v1.0 are still in the draft")


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else ""
    if mode == "newversion":
        newversion()
    elif mode == "zip":
        Z.build_zip()
    elif mode == "publish":
        remove_copied_files()
        Z.publish()
    else:
        raise SystemExit(__doc__)
