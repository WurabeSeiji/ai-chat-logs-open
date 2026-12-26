#!/usr/bin/env python3
"""Write sha256.tsv: one line 'sha256<TAB>bytes<TAB>path' for every file of this folder except sha256.tsv itself.
Run it after the analysis record (md) is written.  Usage: python3 -B write_sha256_list_20261226.py"""
import hashlib, os
here = os.path.dirname(os.path.abspath(__file__))
rows = []
for d, ds, fs in os.walk(here):
    ds[:] = sorted(x for x in ds if x != "__pycache__")
    for f in sorted(fs):
        p = os.path.join(d, f)
        if f in ("sha256.tsv", ".DS_Store"):
            continue
        b = open(p, "rb").read()
        rows.append(f"{hashlib.sha256(b).hexdigest()}\t{len(b)}\t{os.path.relpath(p, here)}")
open(os.path.join(here, "sha256.tsv"), "w").write("\n".join(sorted(rows, key=lambda r: r.split("\t")[2])) + "\n")
print(len(rows), "files listed")
