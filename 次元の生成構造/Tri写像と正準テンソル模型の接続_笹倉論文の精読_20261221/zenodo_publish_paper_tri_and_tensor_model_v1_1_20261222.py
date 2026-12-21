#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Publish version 1.1 of the paper on the Tri map and the canonical tensor model (2026-12-22) on Zenodo.

  python3 zenodo_publish_paper_tri_and_tensor_model_v1_1_20261222.py newversion  # draft of a new version of record 25495030 (v1.0); its DOI is saved
  python3 zenodo_publish_paper_tri_and_tensor_model_v1_1_20261222.py metadata    # the metadata file of v1.1 (title, description and version rewritten)
  python3 zenodo_publish_paper_tri_and_tensor_model_v1_1_20261222.py zip         # build the attached zip
  python3 zenodo_publish_paper_tri_and_tensor_model_v1_1_20261222.py publish     # remove the files copied from v1.0, upload 7 files, metadata, publish
  python3 zenodo_publish_paper_tri_and_tensor_model_v1_1_20261222.py verify      # compare the MD5 of the files of the draft (or record) with the local files

The zip and its file list are those of zenodo_publish_paper_tri_and_tensor_model_20261222.py (v1.0): the git-tracked files
of this folder without the paper files, so experiments 5 and 6 of v1.1 and the publish files of v1.1 are in it once they
are committed.  The functions newversion and remove_copied_files are those of
zenodo_publish_paper_base_point_initial_value_v1_1_20261217.py (folder B).
The description of v1.0 stated claims that v1.1 corrects, so the description is written anew here, not appended to.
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
V11.V10_RECORD = 25495030          # the record that the new version is made from (v1.0)
Z.DEPOSIT_JSON = HERE / "zenodo_deposit_paper_tri_and_tensor_model_v1_1_20261222.json"
Z.META_JSON = HERE / "zenodo_metadata_paper_tri_and_tensor_model_v1_1_20261222.json"
Z.RESPONSE_JSON = HERE / "zenodo_publish_response_paper_tri_and_tensor_model_v1_1_20261222.json"
PREV_META = HERE / "zenodo_metadata_paper_tri_and_tensor_model_20261222.json"

TITLE = ("Iteration of the Triangle-Loop Product Tri and Tensor Models: Tri in the Denominator of the Wavefunction of the "
         "Canonical Tensor Model, the Crystal U* and the 2005 Ansatz, and Correspondence with Open Problems of Earlier Work")

DESCRIPTION = (
    "<p>The author has studied the system that repeatedly applies the triangle-loop product Tri(T)<sub>ijk</sub> = &Sigma; "
    "T<sub>ipq</sub> T<sub>qjr</sub> T<sub>rpk</sub> to a real array with three indices, in which the state and the rule are one "
    "and the same array. On examining the references of the previous paper again, the author realized that a series of works by "
    "N. Sasakura is extremely close: in 2005 an equation of motion of the same form as Tri(C) = &lambda;C with solutions built from "
    "invariant tensors of Lie groups (hep-th/0506192), and in 2007 and 2010 the same triangle contraction proposed as one step of "
    "renormalization (0710.0696, 1005.3088). This paper reads 33 of Sasakura's papers closely and checks the relation by exact "
    "computation. What it shows is an algebraic relation between quantities in the wavefunction of the canonical tensor model and "
    "fixed points of Tri; it does not show what the iteration of Tri corresponds to in the dynamics of the canonical tensor model.</p>"
    "<p><b>Claim 1 (Tri in the denominator of the wavefunction).</b> For totally symmetric P with M<sup>(a)</sup><sub>bc</sub> = "
    "P<sub>abc</sub>, the denominator B of the N = 2 wavefunction is ring &minus; tetrahedron = &frac12;&Sigma;&#8214;[M<sup>(a)</sup>,"
    "M<sup>(b)</sup>]&#8214;<sup>2</sup>; these two forms, and the simultaneous diagonalization at its zeros, are in eqs. (74)-(78) of "
    "1305.6389 (the zeros are the orthogonally decomposable tensors, also known from tensor decomposition, 1512.08031). What this "
    "paper adds is that the tetrahedral term is &lang;P, Tri(P)&rang;, whose gradient is 4 Tri(P), so the generating function of Tri "
    "sits in the denominator, and that on B = 0 Tri cubes each weight. For N = 2 every Tri fixed point with &lambda; &ne; 0 lies on "
    "B = 0. For N = 3 on the S<sub>3</sub>-invariant subspace of 1410.2683, the planes 2x<sub>2</sub>+x<sub>3</sub> = 0 and "
    "&minus;x<sub>1</sub>+x<sub>3</sub> = 0, for which that paper found no kinematical characterization, are written by the "
    "contraction with v = (1,1,1): M(v) = &Sigma;v<sub>a</sub>M<sup>(a)</sup> = (x<sub>1</sub>&minus;x<sub>3</sub>)I + "
    "(2x<sub>2</sub>+x<sub>3</sub>)vv<sup>T</sup> is proportional to I on the first and to vv<sup>T</sup> on the second. The three "
    "real points with B = 0 are equal weights on S<sub>3</sub>-closed orthonormal frames, so by symmetry they are Tri fixed points "
    "and lie on these planes (v1.0 stated this as a computed result).</p>"
    "<p><b>Claim 2 (the crystal U* and the 2005 ansatz).</b> The ansatz C<sub>iBC</sub> = k(J<sub>i</sub>)<sub>BC</sub> of "
    "hep-th/0511154, placed as it is, is in the kernel of Tri. On the plane of its totally antisymmetrized block and the block of "
    "structure constants, Tri has only 2 real fixed points: the pure Lie algebra and the 54-dimensional crystal U* of the previous "
    "paper (ratio &minus;3 : 5); the fixed-point condition is y(5x+3y)(5x<sup>2</sup>&minus;8xy+5y<sup>2</sup>) = 0. The in-plane "
    "multipliers of the normalized map are 0 and &minus;21/8; U* attracts only under the damped map with 0 &lt; &kappa; &lt; 16/29.</p>"
    "<p><b>Claim 3.</b> For some open problems of the earlier work (whether symmetries are selected, stability of symmetric fixed "
    "points, the principle to choose the action, the antisymmetric side, oscillation, reading a solution as space), the results "
    "obtained in the system of the iteration of Tri are set side by side with them; they are results of another system, not answers "
    "within the canonical tensor model.</p>"
    "<p><b>Changes in v1.1</b> (2026-12-22), after three AI reviews of v1.0 on XSci and a self-review: the fixed-point property of the "
    "B = 0 points for N = 3 is now stated as a consequence of symmetry; the planes are characterized by the contraction with v; "
    "the forms of the denominator are credited to 1305.6389; the comparison of the equal-weight points with U* is withdrawn; the "
    "rational B &ne; 0 points have 6 repelling directions, not 3; the hypothesis is restricted to totally symmetric tensors (the "
    "pure Lie algebra is a counterexample on the antisymmetric side); known results on orthogonal decomposition are cited; "
    "Section 5 is written as correspondence, not answers. Exact experiments 5 and 6 were added. Appendix A answers every point "
    "raised.</p>"
    "<p>All computations are exact (symbolic, rational, integer). The deposit contains the Japanese original and the English "
    "translation (md, tex, pdf) and a zip with the programs, their outputs and figures, the bibliography fetched from INSPIRE-HEP, "
    "the one-page handout, and the three programs of the previous paper that experiment 3 imports. The original papers of Sasakura "
    "et al. are not included.</p>")

EXTRA_REFERENCES = ["arXiv:1512.08031", "arXiv:1409.6685", "arXiv:1210.7559", "arXiv:0907.2582", "arXiv:1611.08915"]


def make_metadata():
    assert not Z.META_JSON.exists(), "already made: " + Z.META_JSON.name
    d = json.load(open(PREV_META, encoding="utf-8"))
    m = d["metadata"]
    assert m["version"] == "v1.0", m["version"]
    m["version"] = "v1.1"
    m["publication_date"] = "2026-12-22"
    m["title"] = TITLE
    m["description"] = DESCRIPTION
    have = {r["identifier"] for r in m["related_identifiers"]}
    for a in EXTRA_REFERENCES:
        if a not in have:
            m["related_identifiers"].append({"identifier": a, "relation": "references", "scheme": "arxiv"})
    m["related_identifiers"].append({"identifier": "10.5281/zenodo.25495030", "relation": "isNewVersionOf",
                                     "resource_type": "publication-preprint", "scheme": "doi"})
    json.dump(d, open(Z.META_JSON, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    print("written", Z.META_JSON.name, "description", len(DESCRIPTION), "characters")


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
