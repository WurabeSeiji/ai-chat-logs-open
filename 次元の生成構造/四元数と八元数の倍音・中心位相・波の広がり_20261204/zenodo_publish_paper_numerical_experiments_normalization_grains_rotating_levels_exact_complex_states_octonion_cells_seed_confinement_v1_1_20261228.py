#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Publish version 1.1 of the paper of 2026-12-28 (numerical experiments on the triangle-loop product) on Zenodo.

  python3 zenodo_publish_paper_numerical_experiments_..._v1_1_20261228.py newversion  # draft of a new version of record 25706848; its DOI is saved
  python3 zenodo_publish_paper_numerical_experiments_..._v1_1_20261228.py metadata    # the metadata file, made from that of v1.0
  python3 zenodo_publish_paper_numerical_experiments_..._v1_1_20261228.py list        # number of files and size of each zip
  python3 zenodo_publish_paper_numerical_experiments_..._v1_1_20261228.py zip         # build the attached zips
  python3 zenodo_publish_paper_numerical_experiments_..._v1_1_20261228.py publish     # remove the files copied from v1.0, upload 9 files, metadata, publish
  python3 zenodo_publish_paper_numerical_experiments_..._v1_1_20261228.py verify      # compare the MD5 of the files of the draft (or record) with the local files

v1.1 is the version corrected after the three AI reviews of v1.0 on XSci.  No run was added.  One count from a saved
table was added (the folder check_points_raised_by_the_xsci_ai_reviews_..._v1_20261228) and the panel of the claims
(Figure 1) was drawn again with the wording of claim 6 corrected.  The file lists are those of the v1.0 script
(its patterns take every tracked file and folder whose name ends in a date from 2026-12-22 to 2026-12-28, so the new
folders and this script are taken in once they are added to git).  The functions newversion and remove_copied_files
are those of zenodo_publish_paper_base_point_initial_value_v1_1_20261217.py.
The token is read from the environment variable ZENODO_TOKEN.
"""
import hashlib
import json
import sys

sys.dont_write_bytecode = True
import zenodo_publish_paper_base_point_initial_value_v1_1_20261217 as V11   # functions (it sets the lists of another paper on Z)
import zenodo_publish_paper_numerical_experiments_normalization_grains_rotating_levels_exact_complex_states_octonion_cells_seed_confinement_20261228 as P   # sets the lists of this paper on Z

Z = P.Z
BASE = P.BASE
assert V11.Z is Z
TAG = P.TAG
V11.V10_RECORD = 25706848          # the record that the new version is made from (v1.0)
PREV_META = BASE / f"zenodo_metadata_{TAG}.json"
Z.DEPOSIT_JSON = BASE / f"zenodo_deposit_{TAG[:-9]}_v1_1_20261228.json"
Z.META_JSON = BASE / f"zenodo_metadata_{TAG[:-9]}_v1_1_20261228.json"
Z.RESPONSE_JSON = BASE / f"zenodo_publish_response_{TAG[:-9]}_v1_1_20261228.json"
PREV_VERSION, VERSION = "v1.0", "v1.1"
CHANGES = ("<p><b>Changes in v1.1</b> (2026-12-28), after the three AI reviews of v1.0 on XSci (xPeerd, AI Review by XSci, Reviewer3). "
           "Every point raised was checked against the text, the named programs and the saved data. The 8 claims and the numbers are unchanged; no run was added. "
           "Corrected wording: the &ldquo;6 runs&rdquo; of Claim 6 and of the summary of Section 7 are the 6 tilted runs (Section 7 has 12 runs); "
           "the &ldquo;1 run with a seed&rdquo; is one of the 4 seeded runs; the opening sentence of Appendix A.2; the description of the per-triangle normalization "
           "(each triangle is divided by the lengths of its three sides). "
           "Added definitions: &kappa; = 2<sup>32</sup> in Section 5.5; the 720 directions of one grain are the entries of an array of 5 plates &times; 12 &times; 12; "
           "the reason for fixing two cells in stage B of the 2&times;2&times;2 enumeration; the criterion of the table of the 38 papers; the degree of agreement R<sub>k</sub>; "
           "the matrix C and the three conditions of construction B; the tables R<sub>j</sub> of Section 7.4; what &ldquo;the sum collapses to one term&rdquo; means. "
           "Stated limits: Check 1 does not measure the size of the rounding difference caused by the order of the product; "
           "refutation condition 2 is limited to real, complex and octonion values written in binary (over a finite ring the length is fixed by construction; Tri over finite rings was not computed); "
           "with a fixed length and bounded differences of exponents the shape must repeat, so the content of the first half of the reading is the period 1 or 2. "
           "Table 1 was counted again from the saved table and is correct; two runs fall back to 2<sup>&minus;350</sup> after crossing, which is now written. "
           "The original papers of the tensor models were added to the references. Appendix E gives the result for every point raised, including those not adopted.</p>")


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


def list_files():
    fs = P.tracked_files()
    prefixes = [pre for _, pre in Z.ZIP_PARTS if pre]
    for name, pre in Z.ZIP_PARTS:
        part = [f for f in fs if (f.startswith(pre) if pre else not any(f.startswith(q) for q in prefixes))]
        print(f"{len(part):6d} files {sum((BASE / f).stat().st_size for f in part) / 1e6:9.1f} MB  {name}")


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else ""
    if mode == "newversion":
        V11.newversion()
    elif mode == "metadata":
        make_metadata()
    elif mode == "list":
        list_files()
    elif mode == "zip":
        P.build_zip()
    elif mode == "publish":
        V11.remove_copied_files()
        Z.publish()
    elif mode == "verify":
        verify()
    else:
        raise SystemExit(__doc__)
