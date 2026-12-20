#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Publish v1.5 of the paper "Symmetry Required by Attraction" (2026-12-02) on Zenodo.

v1.5 (2026-12-21) replaces the two multipliers of Proposition 11.1 by an exact computation in rational arithmetic
(Experiment 11), completes the slope comparisons in the abstract, and extends Section 2.5 (c) on the relation to the
work of Sasakura (2005, 2008, 2010) and Sasakura-Sato (2015); list: Appendix B, "Corrections in v1.5".
No value or claim changes. The posters are those of v1.1.

  python3 zenodo_publish_hexagon_v1_5_20261221.py newversion   # draft of a new version of the latest record; its DOI is saved
  python3 zenodo_publish_hexagon_v1_5_20261221.py zip          # rebuild the two zips (same file lists as v1.4, plus Experiment 11, the new check and this script)
  python3 zenodo_publish_hexagon_v1_5_20261221.py upload       # replace the 8 paper files in the draft (the 8 poster files stay)
  python3 zenodo_publish_hexagon_v1_5_20261221.py verify       # MD5 of the files of the draft against the local files
  python3 zenodo_publish_hexagon_v1_5_20261221.py publish      # metadata and publish (only after verify)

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
LATEST = 25455733          # v1.4
STEMS = ["hexagon_tri_specific_initial_data_en_20261202", "hexagon_tri_specific_initial_data_ja_20261202"]
ZIP_PROGRAMS = "figures_and_programs_hexagon_20261202.zip"
ZIP_SUBMISSION = "hexagon_submission_en_20261202.zip"
CHECK = "check_points_raised_by_the_ai_reviews_of_the_hexagon_paper_single_real_root_for_all_fibonacci_pairs_so8_seed_in_each_of_the_three_35_operator_dimension_20261217"
CHECK2 = "check_relation_to_prior_work_tri_equals_sasakura_cubic_map_on_sym3_and_damped_map_linearisation_equals_shifted_power_method_at_g2_3form_20261221"
EXP11 = "hexagon_exp11_54d_crystal_su5_invariant_subspace_tangent_operator_in_exact_rational_arithmetic_multipliers_33over16_times_8_and_minus_21over8_20261221"
CHECK3 = "check_sasakura_2005_equation_of_motion_triangle_contraction_D_equals_tri_on_sym3_and_on_lambda3_and_su2_structure_constants_solve_it_exact_integers_20261221"
ADDED = [CHECK + ".py", "results/" + CHECK + ".txt", CHECK2 + ".py", "results/" + CHECK2 + ".txt",
         EXP11 + ".py", "results/" + EXP11 + ".txt", CHECK3 + ".py", "results/" + CHECK3 + ".txt",
         "zenodo_publish_hexagon_v1_2_20261217.py", "zenodo_publish_hexagon_v1_3_20261220.py", "zenodo_publish_hexagon_v1_4_20261221.py",
         "zenodo_publish_hexagon_v1_5_20261221.py"]
PAPER_FILES = [f"{s}.{e}" for s in STEMS for e in ("md", "tex", "pdf")] + [ZIP_PROGRAMS, ZIP_SUBMISSION]
DEPOSIT = "zenodo_deposit_hexagon_v1_5_20261221.json"
META = "zenodo_metadata_hexagon_v1_5_20261221.json"
RESPONSE = "zenodo_publish_response_hexagon_v1_5_20261221.json"
NOTE = ("<p><b>v1.5 (2026-12-21):</b> the two multipliers used by Proposition 11.1, 33/16 (eight directions) and &minus;21/8, are now obtained by an "
        "exact computation in rational arithmetic (new Experiment 11: the tangent operator of the 54-dimensional crystal on the 10-dimensional "
        "su(5)-invariant subspace has characteristic polynomial (x&minus;3)(x+21/8)(x&minus;33/16)<sup>8</sup>), so that the proposition holds exactly for real "
        "orthogonal copy groups (point raised by the AI review of v1.4 on XSci). The abstract now lists all five slope comparisons (agreement to within 3.3%). "
        "Section 2.5 (c) on the relation to the work of Sasakura is extended and corrected: the equation of the crystals, Tri(C) = lambda C, is, on totally "
        "symmetric and totally antisymmetric tensors, the equation of motion studied by Sasakura in 2005 (hep-th/0506192), who showed that its solutions can be "
        "constructed from the invariant tensors of Lie groups and related this to the origin of symmetries; the renormalization procedure by the triangle "
        "contraction was proposed by Sasakura in 2008 (arXiv:0710.0696), before the 2010 paper cited in v1.4; the procedure of Sasakura and Sato (2015) is a "
        "different, continuous flow. The multipliers at the crystals, the saddle-type singularities and the symmetry needed for attraction are not in those "
        "papers. No value or claim changes. The list is in Appendix B.</p>")
BASE_META = "zenodo_metadata_hexagon_v1_4_20261221.json"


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
    meta = json.load(open(BASE_META, encoding="utf-8"))
    meta["metadata"]["version"] = "v1.5"
    meta["metadata"]["publication_date"] = "2026-12-21"
    desc = meta["metadata"]["description"]
    assert desc.startswith("<p><b>v1.4 (2026-12-21):</b>"), desc[:60]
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
