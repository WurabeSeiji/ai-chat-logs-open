#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
速報 A〜F 総括論文の Zenodo 公開（予約済み deposition へ 9 ファイル（論文 6 + zip + ポスター 2）をアップロード → メタデータ → publish）。
使い方: ZENODO_TOKEN=... python3 zenodo_publish_synthAF_20261201.py synthAF
"""
import json
import os
import subprocess
import sys

TOKEN = os.environ["ZENODO_TOKEN"]
FILES = {
    "synthAF": ["三角形ループ積の純粋数学的統一構造_速報A-F総括論文_20261201",
                "triangle_loop_pure_math_unified_structure_synthesis_AF_20261201_en"],
}


def curl(*args):
    r = subprocess.run(["curl", "-s", "--max-time", "600", "-H", f"Authorization: Bearer {TOKEN}", *args],
                       capture_output=True, text=True)
    return r.stdout


def main(tag):
    dep = json.load(open(f"zenodo_deposit_{tag}_20261201.json"))
    depid, bucket = dep["id"], dep["links"]["bucket"]
    stems = FILES[tag]
    files = [f"{s}.{e}" for s in stems for e in ("md", "tex", "pdf")] + [f"figures_and_programs_{tag}_20261201.zip"]
    files += ["ポスター_三角形ループ積の純粋数学構造A-F総括_A0縦_20261201_ja.pdf",
              "poster_triangle_loop_pure_math_AF_synthesis_A0_20261201_en.pdf"]
    have = {x["filename"] for x in json.loads(curl(f"https://zenodo.org/api/deposit/depositions/{depid}/files"))}
    for f in files:
        assert os.path.exists(f), f
        if f in have:
            print(f"  already uploaded {f}")
            continue
        out = curl("-o", "/dev/null", "-w", "%{http_code}", "-X", "PUT", f"{bucket}/{f}",
                   "-H", "Content-Type: application/octet-stream", "--data-binary", f"@{f}")
        print(f"  upload {f} -> {out}")
        assert out in ("200", "201"), "UPLOAD FAILED"
    meta = json.load(open(f"zenodo_metadata_{tag}_20261201.json"))
    meta["metadata"]["prereserve_doi"] = dep["metadata"]["prereserve_doi"]
    json.dump(meta, open(f"_meta_{tag}.json", "w"), ensure_ascii=False)
    out = curl("-X", "PUT", f"https://zenodo.org/api/deposit/depositions/{depid}",
               "-H", "Content-Type: application/json", "--data-binary", f"@_meta_{tag}.json")
    os.remove(f"_meta_{tag}.json")
    d = json.loads(out)
    assert "errors" not in d and d.get("id") == depid, out[:2000]
    print("  metadata ok")
    out = curl("-X", "POST", f"https://zenodo.org/api/deposit/depositions/{depid}/actions/publish")
    d = json.loads(out)
    json.dump(d, open(f"zenodo_publish_response_{tag}_20261201.json", "w"), ensure_ascii=False, indent=1)
    assert d.get("submitted") or d.get("state") == "done", out[:2000]
    print("PUBLISHED", tag, "doi:", d.get("doi"), "concept:", d.get("conceptdoi"), d["links"].get("record_html") or d["links"].get("html"))


if __name__ == "__main__":
    main(sys.argv[1])
