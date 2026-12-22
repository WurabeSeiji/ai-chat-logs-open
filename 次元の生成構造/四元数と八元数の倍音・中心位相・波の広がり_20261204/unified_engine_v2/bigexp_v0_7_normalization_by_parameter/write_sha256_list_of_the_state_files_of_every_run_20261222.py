#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""走行の後の片付け（v0_6 と v0_7 の runs/）。数は変えない。2026-12-22
1. Git に入れない状態ファイル（states/*.tri2）の sha256 の一覧を、走行ごとに states_sha256.tsv に書く（もうあれば書かない）。v0_7 は done.json のある走行だけ
2. run_meta.json の init_file の絶対パスを、リポジトリからの相対パスに直す（公開するため）
"""
import hashlib, pathlib
UE = pathlib.Path(__file__).resolve().parent.parent; ROOT = next(p for p in UE.parents if (p / ".git").exists()); n = k = 0
for v in ("bigexp_v0_6_two_systems", "bigexp_v0_7_normalization_by_parameter"):
    for s in sorted((UE / v / "runs").glob("**/states")):
        d = s.parent; f = d / "states_sha256.tsv"; m = d / "run_meta.json"
        if v.startswith("bigexp_v0_7") and not (d / "done.json").exists():
            continue
        if not f.exists():
            q = sorted(s.glob("*.tri2")); n += len(q); f.write_text("file\tsha256\n" + "".join(f"{p.name}\t{hashlib.sha256(p.read_bytes()).hexdigest()}\n" for p in q))
        if m.exists() and str(ROOT) in (t := m.read_text(encoding="utf-8")):
            m.write_text(t.replace(str(ROOT) + "/", ""), encoding="utf-8"); k += 1
print("state files listed now:", n, " run_meta.json changed to relative paths:", k)
