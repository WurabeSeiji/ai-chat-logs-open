#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Publish version 1.1 of the paper of 2026-12-16 (a seed added to every state at every step) on Zenodo.

  python3 zenodo_publish_paper_seed_every_step_v1_1_20261217.py newversion  # draft of a new version of record 25260554; its DOI is saved
  python3 zenodo_publish_paper_seed_every_step_v1_1_20261217.py zip         # build the 3 attached zips
  python3 zenodo_publish_paper_seed_every_step_v1_1_20261217.py publish     # remove the files copied from v1.0, upload 9 files, metadata, publish
  python3 zenodo_publish_paper_seed_every_step_v1_1_20261217.py verify      # compare the MD5 of the files of the draft (or record) with the local files

The functions are those of zenodo_publish_paper_seed_every_step_20261216.py (v1.0) and of
zenodo_publish_paper_base_point_initial_value_v1_1_20261217.py (new version, removal of the copied files).
Added to the zips for v1.1: engine v0_5 (seed at every step only on chosen cells) with its checks and runs,
the check of v0_4 against v0_3 for the minus sign, and the readouts of 2026-12-17.  The zip names are those of v1.0.
The state files (states/) and the engine binaries are not in the repository and not in the zips.
The token is read from the environment variable ZENODO_TOKEN.
"""
import hashlib
import json
import sys
import time

sys.dont_write_bytecode = True
import zenodo_publish_paper_seed_every_step_20261216 as Z

BASE = Z.BASE
V10_RECORD = 25260554
Z.DEPOSIT_JSON = BASE / "zenodo_deposit_paper_seed_every_step_v1_1_20261217.json"
Z.META_JSON = BASE / "zenodo_metadata_paper_seed_every_step_v1_1_20261217.json"
Z.RESPONSE_JSON = BASE / "zenodo_publish_response_paper_seed_every_step_v1_1_20261217.json"
Z.TRACKED = Z.TRACKED + ["unified_engine_v2/bigexp_v0_5_sparse_seed_every_step_on_chosen_cells"]
Z.PATTERNS = Z.PATTERNS + [
    "readout_n8_seed_at_every_step_only_on_the_448_cells_*_20261217*",
    "results/readout_n8_seed_at_every_step_only_on_the_448_cells_*_20261217*",
    "zenodo_*_paper_seed_every_step_v1_1_20261217.*",
]


def newversion():
    assert not Z.DEPOSIT_JSON.exists(), "already made: " + Z.DEPOSIT_JSON.name
    out = Z.curl("-X", "POST", f"https://zenodo.org/api/deposit/depositions/{V10_RECORD}/actions/newversion")
    d = json.loads(out)
    assert "links" in d, out[:2000]
    if d.get("id") == V10_RECORD:
        d = json.loads(Z.curl(d["links"]["latest_draft"]))
    else:
        d = json.loads(Z.curl(f"https://zenodo.org/api/deposit/depositions/{d['id']}"))
    assert "id" in d and d["id"] != V10_RECORD, out[:2000]
    json.dump(d, open(Z.DEPOSIT_JSON, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    print("draft", d["id"], "version DOI", d["metadata"]["prereserve_doi"]["doi"],
          "concept DOI 10.5281/zenodo." + str(d["conceptrecid"]), "files copied from v1.0:", len(d.get("files", [])))


def remove_copied_files():
    dep = json.load(open(Z.DEPOSIT_JSON, encoding="utf-8"))
    depid = dep["id"]
    old = {f["id"] for f in dep.get("files", [])}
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
        newversion()
    elif mode == "zip":
        Z.build_zip()
    elif mode == "publish":
        remove_copied_files()
        Z.publish()
    elif mode == "verify":
        sys.exit(0 if verify() else 1)
    else:
        raise SystemExit(__doc__)
