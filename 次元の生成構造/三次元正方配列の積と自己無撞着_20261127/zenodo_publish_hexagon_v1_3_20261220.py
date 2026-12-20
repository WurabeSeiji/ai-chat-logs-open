#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Publish v1.3 of the paper "Symmetry Required by Attraction" (2026-12-02) on Zenodo.

v1.3 (2026-12-20) restates the abstract, Section 1.1, the introduction to Section 11, Sections 11.6 and 11.7 after the
request of the Hexagon moderator on hexagon:2612.00191v2 (list: Appendix B, "Corrections in v1.3").
No theorem, proposition or number changes. The posters are those of v1.1.

  python3 zenodo_publish_hexagon_v1_3_20261220.py newversion   # draft of a new version of the latest record; its DOI is saved
  python3 zenodo_publish_hexagon_v1_3_20261220.py zip          # rebuild the two zips (same file lists as v1.2, plus this script)
  python3 zenodo_publish_hexagon_v1_3_20261220.py upload       # replace the 8 paper files in the draft (the 8 poster files stay)
  python3 zenodo_publish_hexagon_v1_3_20261220.py verify       # MD5 of the files of the draft against the local files
  python3 zenodo_publish_hexagon_v1_3_20261220.py publish      # metadata and publish (only after verify)

The token is read from the environment variable ZENODO_TOKEN.
"""
import hashlib
import json
import os
import subprocess
import sys
import time
import zipfile

HERE = os.path.dirname(os.path.abspath(__file__))
os.chdir(HERE)
LATEST = 25329342          # v1.2
STEMS = ["hexagon_tri_specific_initial_data_en_20261202", "hexagon_tri_specific_initial_data_ja_20261202"]
ZIP_PROGRAMS = "figures_and_programs_hexagon_20261202.zip"
ZIP_SUBMISSION = "hexagon_submission_en_20261202.zip"
CHECK = "check_points_raised_by_the_ai_reviews_of_the_hexagon_paper_single_real_root_for_all_fibonacci_pairs_so8_seed_in_each_of_the_three_35_operator_dimension_20261217"
ADDED = [CHECK + ".py", "results/" + CHECK + ".txt", "zenodo_publish_hexagon_v1_2_20261217.py", "zenodo_publish_hexagon_v1_3_20261220.py"]
PAPER_FILES = [f"{s}.{e}" for s in STEMS for e in ("md", "tex", "pdf")] + [ZIP_PROGRAMS, ZIP_SUBMISSION]
DEPOSIT = "zenodo_deposit_hexagon_v1_3_20261220.json"
META = "zenodo_metadata_hexagon_v1_3_20261220.json"
RESPONSE = "zenodo_publish_response_hexagon_v1_3_20261220.json"
NOTE = ("<p><b>v1.3 (2026-12-20):</b> the abstract, Section 1.1, the introduction to Section 11 and Sections 11.6 and 11.7 are restated so that they "
        "claim no more than the results establish (request of the Hexagon moderator on hexagon:2612.00191v2). What is established is local attraction "
        "of the 54-dimensional crystal within the invariant subspaces of Proposition 11.1. The seed valleys are a statement about the time spent near a "
        "structure (a start that stays n steps lies in a window of width about rho<sup>&minus;n</sup>), not about the set of starts from which a structure "
        "is reached: in Result 6.5 a start at 45 degrees is captured near the orbit of the octonion table. The physical reading of Section 11.6 is marked "
        "as a hypothesis. No theorem, proposition or number changes. The list is in Appendix B. v1.2 (2026-12-17) contained the corrections after three AI "
        "reviews on XSci (DOI: 10.66977/xsci.2612.001g). The posters are those of v1.1 (they show the wording of v1.0).</p>")
OLD_MAIN = ("we find that when an initial state of extremely high symmetry carries an extremely small breaking, the condition for the state to be attracted "
            "back requires, as a result, a specific symmetry. For a 54-dimensional crystal made of su(5) and three copies of 5+5bar, requiring su(5) leaves")
NEW_MAIN = ("we show, for a 54-dimensional crystal made of su(5) and three copies of 5+5bar, that the condition for starts near this highly symmetric crystal "
            "to be attracted back to it locally, within the invariant subspace fixed by the required symmetry, requires, as a result, a specific symmetry. "
            "Requiring su(5) leaves")
OLD_LOCAL = "and the crystal becomes locally attracting for 0 &lt; kappa &lt; 16/29, exactly when"
NEW_LOCAL = "and the crystal becomes locally attracting within that invariant subspace for 0 &lt; kappa &lt; 16/29, exactly when"


def curl(*args):
    r = subprocess.run(["curl", "-s", "--max-time", "1800", "-H", "Authorization: Bearer " + os.environ["ZENODO_TOKEN"], *args],
                       capture_output=True, text=True)
    return r.stdout


def newversion():
    assert not os.path.exists(DEPOSIT), "already made"
    out = curl("-X", "POST", f"https://zenodo.org/api/deposit/depositions/{LATEST}/actions/newversion")
    d = json.loads(out)
    assert "links" in d, out[:2000]
    if d.get("id") == LATEST:
        d = json.loads(curl(d["links"]["latest_draft"]))
    else:
        d = json.loads(curl(f"https://zenodo.org/api/deposit/depositions/{d['id']}"))
    assert d.get("id") and d["id"] != LATEST, out[:2000]
    json.dump(d, open(DEPOSIT, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    print("draft", d["id"], "version DOI", d["metadata"]["prereserve_doi"]["doi"], "files copied:", len(d.get("files", [])))


def build_zips():
    for name, extra in ((ZIP_PROGRAMS, ADDED), (ZIP_SUBMISSION, [])):
        old = [n for n in zipfile.ZipFile(name).namelist() if not n.endswith("/")]
        files = old + [x for x in extra if x not in old]
        tmp = name + ".new"
        with zipfile.ZipFile(tmp, "w", zipfile.ZIP_DEFLATED, compresslevel=6) as zf:
            for rel in files:
                zf.write(rel, rel)
        os.replace(tmp, name)
        print("built", name, len(files), "files", round(os.path.getsize(name) / 1e6, 2), "MB")


def remote_files(depid):
    for _ in range(8):
        try:
            files = json.loads(curl(f"https://zenodo.org/api/deposit/depositions/{depid}/files"))
            if isinstance(files, list):
                return files
        except ValueError:
            pass
        time.sleep(30)
    raise SystemExit("no file list from Zenodo")


def upload():
    dep = json.load(open(DEPOSIT, encoding="utf-8"))
    depid, bucket = dep["id"], dep["links"]["bucket"]
    doi = dep["metadata"]["prereserve_doi"]["doi"]
    for f in PAPER_FILES:
        if f.endswith((".md", ".tex")):
            assert doi in open(f, encoding="utf-8").read(), "DOI not in " + f
    copied = {f["id"] for f in dep.get("files", [])}
    for f in remote_files(depid):
        if f["filename"] in PAPER_FILES and f["id"] in copied:
            code = curl("-o", "/dev/null", "-w", "%{http_code}", "-X", "DELETE",
                        f"https://zenodo.org/api/deposit/depositions/{depid}/files/{f['id']}")
            print("  removed the copy of the earlier version:", f["filename"], code)
    time.sleep(10)
    have = {f["filename"]: f["checksum"] for f in remote_files(depid)}
    for f in PAPER_FILES:
        if have.get(f) == hashlib.md5(open(f, "rb").read()).hexdigest():
            print("  already there:", f)
            continue
        for attempt in range(4):
            code = curl("-o", "/dev/null", "-w", "%{http_code}", "-X", "PUT", f"{bucket}/{f}",
                        "-H", "Content-Type: application/octet-stream", "--data-binary", "@" + f)
            print("  upload", f, code, flush=True)
            if code in ("200", "201"):
                break
            time.sleep(30)


def verify():
    dep = json.load(open(DEPOSIT, encoding="utf-8"))
    remote = {f["filename"]: f["checksum"] for f in remote_files(dep["id"])}
    ok = True
    for f in PAPER_FILES:
        same = remote.get(f) == hashlib.md5(open(f, "rb").read()).hexdigest()
        ok &= same
        print("  ", "same" if same else "DIFFERENT", f)
    old = {f["filename"]: f["checksum"] for f in dep.get("files", [])}
    posters = [n for n in old if n not in PAPER_FILES]
    for n in posters:
        same = remote.get(n) == old[n]
        ok &= same
        print("  ", "kept" if same else "MISSING", n)
    ok &= len(remote) == len(PAPER_FILES) + len(posters)
    print("files in the draft:", len(remote), "all as expected:", ok)
    return ok


def publish():
    assert verify(), "verify failed"
    dep = json.load(open(DEPOSIT, encoding="utf-8"))
    depid = dep["id"]
    meta = json.load(open("zenodo_metadata_hexagon_20261202.json", encoding="utf-8"))
    meta["metadata"]["version"] = "v1.3"
    meta["metadata"]["publication_date"] = "2026-12-20"
    desc = meta["metadata"]["description"]
    for a_, b_ in ((OLD_MAIN, NEW_MAIN), (OLD_LOCAL, NEW_LOCAL)):
        assert desc.count(a_) == 1, a_
        desc = desc.replace(a_, b_)
    meta["metadata"]["description"] = NOTE + desc
    meta["metadata"]["prereserve_doi"] = dep["metadata"]["prereserve_doi"]
    json.dump(meta, open(META, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    out = curl("-X", "PUT", f"https://zenodo.org/api/deposit/depositions/{depid}",
               "-H", "Content-Type: application/json", "--data-binary", "@" + META)
    d = json.loads(out)
    assert "errors" not in d and d.get("id") == depid, out[:2000]
    print("  metadata ok")
    out = curl("-X", "POST", f"https://zenodo.org/api/deposit/depositions/{depid}/actions/publish")
    d = json.loads(out)
    json.dump(d, open(RESPONSE, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    assert d.get("submitted") or d.get("state") == "done", out[:2000]
    print("PUBLISHED doi:", d.get("doi"), "concept:", d.get("conceptdoi"))


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else ""
    fn = {"newversion": newversion, "zip": build_zips, "upload": upload, "verify": verify, "publish": publish}.get(mode)
    if fn is None:
        raise SystemExit(__doc__)
    r = fn()
    sys.exit(0 if r in (None, True) else 1)
