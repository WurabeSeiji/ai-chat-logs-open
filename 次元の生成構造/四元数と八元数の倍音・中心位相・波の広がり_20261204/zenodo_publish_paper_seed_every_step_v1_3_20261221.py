#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Publish version 1.3 of the paper of 2026-12-16 (a seed added to every state at every step) on Zenodo.

  python3 zenodo_publish_paper_seed_every_step_v1_3_20261221.py newversion  # draft of a new version of record 25462875; its DOI is saved
  python3 zenodo_publish_paper_seed_every_step_v1_3_20261221.py metadata    # the metadata file, made from that of the previous version
  python3 zenodo_publish_paper_seed_every_step_v1_3_20261221.py list        # the files of the zip(s), compared with the existing zip(s)
  python3 zenodo_publish_paper_seed_every_step_v1_3_20261221.py zip         # build the attached zip(s)
  python3 zenodo_publish_paper_seed_every_step_v1_3_20261221.py publish     # remove the files copied from the previous version, upload, metadata, publish
  python3 zenodo_publish_paper_seed_every_step_v1_3_20261221.py verify      # compare the MD5 of the files of the draft (or record) with the local files

The file lists and functions are those of zenodo_publish_paper_seed_every_step_v1_2_20261221.py.  No run was added in v1.3.
Added to the zips for v1.3: the check of 2026-12-21 (the support of 64 cells of the octonion table is closed under Tri;
a seed proportional to the table stays in the family of 2 amplitudes) with its output, and the publish files of v1.2 and v1.3.
The token is read from the environment variable ZENODO_TOKEN.
"""
import hashlib
import json
import subprocess
import sys

sys.dont_write_bytecode = True
import zenodo_publish_paper_seed_every_step_v1_2_20261221 as V12

Z = V12.Z
BASE = Z.BASE
V12.V11.V10_RECORD = 25462875      # the record that the new version is made from (v1.2)
Z.DEPOSIT_JSON = BASE / "zenodo_deposit_paper_seed_every_step_v1_3_20261221.json"
Z.META_JSON = BASE / "zenodo_metadata_paper_seed_every_step_v1_3_20261221.json"
Z.RESPONSE_JSON = BASE / "zenodo_publish_response_paper_seed_every_step_v1_3_20261221.json"
PREV_META = BASE / "zenodo_metadata_paper_seed_every_step_v1_2_20261221.json"
PREV_VERSION, VERSION = "v1.2", "v1.3"
NEWVERSION = V12.V11.newversion
REMOVE_COPIED = V12.V11.remove_copied_files
CHANGES = ("<p><b>Changes in v1.3</b> (2026-12-21), after the three AI reviews of v1.2 on XSci. Errors of wording and disagreements were "
           "corrected against the source data. Item 7 of the abstract now gives the breakdown of the 21 runs instead of &ldquo;regardless of the sign, "
           "the seed size, and the precision&rdquo; (&minus;&epsilon; was not run at 256 and 1024 bits; at those precisions only the states at s = 40000 were read). "
           "The c of +&epsilon; at every step, 1/40960000, has not reached a constant value (it rises by 0.0007 during the last 5,000 steps at all 3 precisions). "
           "Of the 16 runs in which the distinction of the pair remains, 8 did not leave the 8-cell state. The seeds proportional to the octonion table or put only "
           "on its 64 cells, which had been given as verifications of the hypothesis, cannot verify it: the support of 64 cells is closed under Tri and a "
           "table-proportional seed stays in a family of 2 amplitudes (new check program in exact integers); the condition on the seed was rewritten. "
           "Section 10.4 was corrected to agree with Eq. (2a): the seed is matched to the largest cell by a power of 2, which plays the role of a normalization. "
           "Tables 4-6 and 8-2, Sections 2.7 and 3, item 12 of the panel of claims and Fact 1 of Section 4.6 were brought into agreement. "
           "No run was added and the numerical values of the results do not change. The list of changes is Appendix H.</p>")
ADDED_PATTERNS = [
    "check_octonion_table_support_of_64_cells_is_closed_under_tri_*_20261221.py",
    "results/check_octonion_table_support_of_64_cells_is_closed_under_tri_*_20261221.txt",
    "zenodo_publish_response_paper_seed_every_step_v1_2_20261221.json",
    "zenodo_publish_paper_seed_every_step_v1_3_20261221.py",
    "zenodo_metadata_paper_seed_every_step_v1_3_20261221.json",
    "zenodo_deposit_paper_seed_every_step_v1_3_20261221.json",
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
