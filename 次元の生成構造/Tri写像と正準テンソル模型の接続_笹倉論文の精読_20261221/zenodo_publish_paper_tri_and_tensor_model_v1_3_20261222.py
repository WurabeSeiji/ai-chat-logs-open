#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Publish version 1.3 of the paper on the Tri map and the canonical tensor model (2026-12-22) on Zenodo.

  python3 zenodo_publish_paper_tri_and_tensor_model_v1_3_20261222.py newversion  # draft of a new version of record 25507132 (v1.2); its DOI is saved
  python3 zenodo_publish_paper_tri_and_tensor_model_v1_3_20261222.py readdraft <id>  # only if newversion made the draft but could not read it
  python3 zenodo_publish_paper_tri_and_tensor_model_v1_3_20261222.py metadata    # the metadata file of v1.3 (title, description and version rewritten)
  python3 zenodo_publish_paper_tri_and_tensor_model_v1_3_20261222.py zip         # build the attached zip
  python3 zenodo_publish_paper_tri_and_tensor_model_v1_3_20261222.py publish     # remove the files copied from v1.2, upload 7 files, metadata, publish
  python3 zenodo_publish_paper_tri_and_tensor_model_v1_3_20261222.py verify      # compare the MD5 of the files of the draft (or record) with the local files

The zip and its file list are those of zenodo_publish_paper_tri_and_tensor_model_20261222.py (v1.0): the git-tracked files
of this folder without the paper files, so experiment 8 of v1.3 and the publish files of v1.3 are in it once they
are committed.  The functions newversion and remove_copied_files are those of
zenodo_publish_paper_base_point_initial_value_v1_1_20261217.py (folder B).
The description adds Proposition 5 (the maximality of rank 1 for any N) and the changes of v1.3.
The token is read from the environment variable ZENODO_TOKEN.
"""
import hashlib
import json
import pathlib
import sys

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "四元数と八元数の倍音・中心位相・波の広がり_20261204"))
sys.path.insert(0, str(HERE))
import zenodo_publish_paper_base_point_initial_value_v1_1_20261217 as V11   # functions; it sets the lists of another paper on Z,
import zenodo_publish_paper_tri_and_tensor_model_20261222 as T              # so this paper's lists are set after it

Z = T.Z
assert V11.Z is Z
V11.V10_RECORD = 25507132          # the record that the new version is made from (v1.2)
Z.DEPOSIT_JSON = HERE / "zenodo_deposit_paper_tri_and_tensor_model_v1_3_20261222.json"
Z.META_JSON = HERE / "zenodo_metadata_paper_tri_and_tensor_model_v1_3_20261222.json"
Z.RESPONSE_JSON = HERE / "zenodo_publish_response_paper_tri_and_tensor_model_v1_3_20261222.json"
PREV_META = HERE / "zenodo_metadata_paper_tri_and_tensor_model_v1_2_20261222.json"

TITLE = ("Iteration of the Triangle-Loop Product Tri and Tensor Models: Tri in the Denominator of the Wavefunction of the "
         "Canonical Tensor Model, the Crystal U* and the 2005 Ansatz")

DESCRIPTION = (
    "<p>The author has studied the system that repeatedly applies the triangle-loop product Tri(T)<sub>ijk</sub> = &Sigma; "
    "T<sub>ipq</sub> T<sub>qjr</sub> T<sub>rpk</sub> to a real array with three indices, in which the state and the rule are one "
    "and the same array. On examining the references of the previous paper again, the author realized that a series of works by "
    "N. Sasakura is extremely close: in 2005 an equation of motion of the same form as Tri(C) = &lambda;C with solutions built from "
    "invariant tensors of Lie groups (hep-th/0506192), and in 2007 and 2010 the same triangle contraction proposed as one step of "
    "renormalization (0710.0696, 1005.3088). This paper reads 33 of Sasakura's papers closely and checks the relation by exact "
    "computation. What it shows is an algebraic relation between quantities in the wavefunction of the canonical tensor model and "
    "fixed points of Tri; it does not show what the iteration of Tri corresponds to in the dynamics of the canonical tensor model. "
    "A table at the end of Section 1 separates known results, remarks, new results, correspondences and the hypothesis, with the "
    "range in which each was checked.</p>"
    "<p><b>Claim 1 (the generating function of Tri in the denominator of the wavefunction).</b> For totally symmetric P with "
    "M<sup>(a)</sup><sub>bc</sub> = P<sub>abc</sub>, the denominator B of the N = 2 solution of 1410.2683 is ring &minus; tetrahedron "
    "= &frac12;&Sigma;&#8214;[M<sup>(a)</sup>,M<sup>(b)</sup>]&#8214;<sup>2</sup>, twice the denominator of eq. (74) of 1305.6389, "
    "where the two forms and the simultaneous diagonalization at the zeros are given; the zeros are the orthogonally decomposable "
    "tensors (1512.08031). This paper remarks that the tetrahedral term is &lang;P, Tri(P)&rang;, whose gradient is 4 Tri(P), and that "
    "on B = 0 Tri cubes each weight. New: the full-space multipliers of the fixed points on B = 0 for any N (diagonal in the frame "
    "coordinates: 3, 1 and 0); a single point (rank 1) has no repelling direction, two or more points form a saddle with multiplier 3. "
    "For any N, every fixed point Tri(P) = &lambda;P satisfies &lambda; &le; &#8214;P&#8214;<sup>2</sup>, with equality only at rank 1, "
    "and iterates started close to a rank-1 configuration converge to a rank-1 configuration (Proposition 5). "
    "For N = 2 every Tri fixed point with &lambda; &ne; 0 lies on B = 0 (2 classes under O(2)). For N = 3 on the "
    "S<sub>3</sub>-invariant subspace of 1410.2683 the fixed points with &lambda; &ne; 0 form 4 classes under O(3) (2 on B = 0, 2 with "
    "B &ne; 0), and only rank 1 has no repelling direction in the full space.</p>"
    "<p><b>Claim 2 (the crystal U* and the 2005 ansatz).</b> The ansatz C<sub>iBC</sub> = k(J<sub>i</sub>)<sub>BC</sub> of "
    "hep-th/0511154, placed as it is, is in the kernel of Tri. For su(5) with three copies of the real form of 5 &oplus; 5bar, on the "
    "plane of its totally antisymmetrized block and the block of structure constants, Tri has only 2 real fixed points: the pure Lie "
    "algebra and the 54-dimensional crystal U* of the previous paper (ratio &minus;3 : 5 in the integer basis, &minus;1 : &radic;5 in "
    "orthonormal coordinates). The in-plane multipliers of the normalized map are 0 and &minus;21/8; U* attracts only under the damped "
    "map with 0 &lt; &kappa; &lt; 16/29.</p>"
    "<p><b>Claim 3.</b> For some open problems of the earlier work (whether symmetries are selected, stability of symmetric fixed "
    "points, the principle to choose the action, the antisymmetric side, oscillation, reading a solution as space), the results "
    "obtained in the system of the iteration of Tri are set side by side with them; they are results of another system, not answers "
    "within the canonical tensor model.</p>"
    "<p><b>Hypothesis.</b> In the full space of totally symmetric tensors, the only Tri fixed points with &lambda; &ne; 0 that have no "
    "repelling direction are rank-1 configurations; one fixed point with B &ne; 0 and no repelling direction would refute it.</p>"
    "<p><b>Changes in v1.3</b> (2026-12-22), after three AI reviews of v1.2 on XSci: Proposition 5 is added (the inequality follows a "
    "point raised by AI Review by XSci; the convergence near rank 1 is proved in this version); the remaining sentence of Section 3.1 "
    "that gave the denominator of 1410.2683 as B/2 is corrected (it is B); the basis of Section 4 is written with explicit components "
    "(4f<sub>abc</sub> and &minus;4R<sub>10</sub>(g<sub>a</sub>)<sub>BC</sub>), because the wording of v1.2 did not define it; the sign of "
    "the multipliers for &lambda; &lt; 0 is stated; it is stated that B is a wavefunction denominator only for the N = 2 solution; and the "
    "renormalization-group result of 1501.05078 is cited with what it gives and does not give for the iteration of Tri. Exact experiment "
    "8 was added. Appendices A, B and C answer the points raised in the reviews of v1.0, v1.1 and v1.2.</p>"
    "<p>All computations are exact (symbolic, rational, integer). The deposit contains the Japanese original and the English "
    "translation (md, tex, pdf) and a zip with the programs, their outputs and figures, the bibliography fetched from INSPIRE-HEP, "
    "the one-page handout, and the three programs of the previous paper that experiment 3 imports. The original papers of Sasakura "
    "et al. are not included.</p>")

EXTRA_REFERENCES = ["arXiv:1501.05078"]


def make_metadata():
    assert not Z.META_JSON.exists(), "already made: " + Z.META_JSON.name
    d = json.load(open(PREV_META, encoding="utf-8"))
    m = d["metadata"]
    assert m["version"] == "v1.2", m["version"]
    m["version"] = "v1.3"
    m["publication_date"] = "2026-12-22"
    m["title"] = TITLE
    m["description"] = DESCRIPTION
    have = {r["identifier"] for r in m["related_identifiers"]}
    for a in EXTRA_REFERENCES:
        if a not in have:
            m["related_identifiers"].append({"identifier": a, "relation": "references", "scheme": "arxiv"})
    m["related_identifiers"] = [r for r in m["related_identifiers"] if r["relation"] != "isNewVersionOf"]   # v1.2 pointed to v1.1
    m["related_identifiers"].append({"identifier": "10.5281/zenodo.25507132", "relation": "isNewVersionOf",
                                     "resource_type": "publication-preprint", "scheme": "doi"})
    json.dump(d, open(Z.META_JSON, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    print("written", Z.META_JSON.name, "description", len(DESCRIPTION), "characters")


def read_draft(depid):
    """newversion made the draft on 2026-12-22, but the answer to the second reading was not the draft; read it here."""
    assert not Z.DEPOSIT_JSON.exists(), "already made: " + Z.DEPOSIT_JSON.name
    d = json.loads(Z.curl(f"https://zenodo.org/api/deposit/depositions/{depid}"))
    assert d.get("id") == depid and not d.get("submitted") and str(d["conceptrecid"]) == "25495029", str(d)[:500]
    json.dump(d, open(Z.DEPOSIT_JSON, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    print("draft", d["id"], "version DOI", d["metadata"]["prereserve_doi"]["doi"], "files copied from v1.2:", len(d.get("files", [])))


def local_files():
    return [HERE / f"{Z.JA_STEM}.{e}" for e in ("md", "tex", "pdf")] + \
           [HERE / f"{Z.EN_STEM}.{e}" for e in ("md", "tex", "pdf")] + [HERE / n for n, _ in Z.ZIP_PARTS]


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
    elif mode == "readdraft":
        read_draft(int(sys.argv[2]))
    elif mode == "metadata":
        make_metadata()
    elif mode == "zip":
        T.build_zip()
    elif mode == "publish":
        V11.remove_copied_files()
        Z.publish()
    elif mode == "verify":
        verify()
    else:
        raise SystemExit(__doc__)
