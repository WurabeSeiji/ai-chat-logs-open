#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Publish version 1.2 of the thought-experiment paper of 2026-12-28 on Zenodo.

  python3 zenodo_publish_..._v1_2_20261228.py newversion  # draft of a new version (made from record 25714735, v1.1); its DOI is saved
  python3 zenodo_publish_..._v1_2_20261228.py metadata    # the metadata file, made from that of v1.1
  python3 zenodo_publish_..._v1_2_20261228.py zip         # build the attached zip
  python3 zenodo_publish_..._v1_2_20261228.py clean       # remove from the draft every file that is not identical (MD5) to a local file
  python3 zenodo_publish_..._v1_2_20261228.py publish     # remove the files copied from v1.1, upload 7 files, metadata, publish
  python3 zenodo_publish_..._v1_2_20261228.py verify      # compare the MD5 of the files in the draft with the local files
  python3 zenodo_publish_..._v1_2_20261228.py published   # exit 0 if the record is public as v1.2 and its 7 files are identical to the local files

v1.2 corrects the text after the 3 AI reviews of XSci (see the version history in the paper and the record
確認記録_XSciのAI査読3本の指摘を本文に照らして確かめた_思考実験論文v1.1_20261228.md).
The file lists are those of the v1.0 script (imported).  The functions newversion and remove_copied_files are those of
zenodo_publish_paper_base_point_initial_value_v1_1_20261217.py in the folder of the numerical papers (imported, not changed).

Zenodo was very slow on 2026-12-28: an upload or a removal was answered 504 after 60 s although it was carried out.
"clean" and "published" exist so that a run can be repeated safely after such answers:
a file that is in the draft is kept only if its MD5 is that of the local file.
The token is read from the environment variable ZENODO_TOKEN.
"""
import hashlib
import json
import pathlib
import subprocess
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
V11.V10_RECORD = 25714735          # the record that the new version is made from (v1.1)
PREV_META = BASE / f"zenodo_metadata_{TAG[:-9]}_v1_1_20261228.json"
Z.DEPOSIT_JSON = BASE / f"zenodo_deposit_{TAG[:-9]}_v1_2_20261228.json"
Z.META_JSON = BASE / f"zenodo_metadata_{TAG[:-9]}_v1_2_20261228.json"
Z.RESPONSE_JSON = BASE / f"zenodo_publish_response_{TAG[:-9]}_v1_2_20261228.json"
PREV_VERSION, VERSION = "v1.1", "v1.2"
CHANGES = ("<p><b>Changes in v1.2</b> (2026-12-28). The points raised by the 3 AI reviews of XSci (xPeerd, AI Review by XSci, Reviewer3) "
           "were checked against the text, and errors and unclear explanations were corrected. The claims have not been weakened. "
           "Section 3.2: the explanation of the identity. Section 3.3: rows 1 and 3 of the table and the condition for the interference term to vanish. "
           "Section 3.4: that the sum of z_n being zero does not follow from the definition of self-consistency of Section 3.1 and is the author's hypothesis. "
           "Section 4.1: the definition of the logarithm of the ratio of magnitudes. Section 4.2: divergence at 1 loop with matter, the meaning of "
           "an equally spaced gauge, and which operations belong to general relativity and which to quantum theory. Section 4.3: a potential that is the same "
           "for all components does not break the zero closure. Sections 5.3, 6.1 and 8.3: small clarifications. Section 8.2: a wrong explanation of the "
           "period 8 of the phase of the whole was withdrawn. The full list is in the version history of the paper.</p>")


def make_metadata():
    """The metadata of v1.1 with the version number changed and one paragraph on the changes added."""
    if Z.META_JSON.exists():
        print("already made:", Z.META_JSON.name)
        return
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


def local_md5():
    return {fp.name: hashlib.md5(fp.read_bytes()).hexdigest() for fp in local_files()}


def draft_files():
    dep = json.load(open(Z.DEPOSIT_JSON, encoding="utf-8"))
    out = Z.curl(f"https://zenodo.org/api/deposit/depositions/{dep['id']}/files")
    files = json.loads(out)
    assert isinstance(files, list), out[:500]
    return dep, files


def verify():
    _, files = draft_files()
    remote = {f["filename"]: f["checksum"] for f in files}
    loc = local_md5()
    ok = len(remote) == len(loc)
    for name, md5 in loc.items():
        same = remote.get(name) == md5
        ok &= same
        print("  ", "same" if same else "DIFFERENT", name[:90], md5)
    print("files in the draft:", len(remote), "local:", len(loc), "all the same:", ok)
    return ok


def clean():
    """Remove from the draft every file that is not identical to a local file (wrong name or wrong MD5)."""
    dep, files = draft_files()
    loc = local_md5()
    bad = [f for f in files if loc.get(f["filename"]) != f["checksum"]]
    print("files in the draft:", len(files), "to remove:", len(bad))
    for f in bad:
        code = Z.curl("-o", "/dev/null", "-w", "%{http_code}", "-X", "DELETE",
                      f"https://zenodo.org/api/deposit/depositions/{dep['id']}/files/{f['id']}")
        print("  removed", f["filename"][:80], code)
    return not bad


def published():
    """True if the record is public as v1.2 with the 7 local files.  Saves the answer of the deposit API if it was not saved."""
    dep = json.load(open(Z.DEPOSIT_JSON, encoding="utf-8"))
    r = subprocess.run(["curl", "-s", "--max-time", "120", "-A", "reference-check-script/1.0",
                        f"https://zenodo.org/api/records/{dep['id']}"], capture_output=True, text=True).stdout
    try:
        d = json.loads(r)
    except ValueError:
        print("public API: no JSON answer")
        return False
    if "metadata" not in d:
        print("public API: the record is not public")
        return False
    loc = local_md5()
    remote = {f["key"]: f["checksum"].split(":")[-1] for f in d.get("files", [])}
    same = remote == loc
    print("public:", d.get("doi"), "version", d["metadata"].get("version"), "files", len(remote), "identical to the local files:", same)
    if same and d["metadata"].get("version") == VERSION and not Z.RESPONSE_JSON.exists():
        out = Z.curl(f"https://zenodo.org/api/deposit/depositions/{dep['id']}")
        json.loads(out)
        open(Z.RESPONSE_JSON, "w", encoding="utf-8").write(out)
        print("saved", Z.RESPONSE_JSON.name, "(read after publication; the answer of the publish action itself was lost)")
    return same and d["metadata"].get("version") == VERSION


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else ""
    if mode == "newversion":
        V11.newversion()
    elif mode == "metadata":
        make_metadata()
    elif mode == "zip":
        Z.build_zip()
    elif mode == "clean":
        clean()
    elif mode == "publish":
        V11.remove_copied_files()
        Z.publish()
    elif mode == "verify":
        sys.exit(0 if verify() else 1)
    elif mode == "published":
        sys.exit(0 if published() else 1)
    else:
        raise SystemExit(__doc__)
