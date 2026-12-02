#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Hexagon 論文の Zenodo 公開（予約済み deposition へ 8 ファイルをアップロード → メタデータ → publish）。
使い方: ZENODO_TOKEN=... python3 zenodo_publish_hexagon_20261202.py
"""
import json
import os
import subprocess

TOKEN = os.environ["ZENODO_TOKEN"]
STEMS = ["hexagon_tri_specific_initial_data_en_20261202", "hexagon_tri_specific_initial_data_ja_20261202"]
ZIPS = ["figures_and_programs_hexagon_20261202.zip", "hexagon_submission_en_20261202.zip"]


def curl(*args):
    r = subprocess.run(["curl", "-s", "--max-time", "600", "-H", f"Authorization: Bearer {TOKEN}", *args],
                       capture_output=True, text=True)
    return r.stdout


def main():
    dep = json.load(open("zenodo_deposit_hexagon_20261202.json"))
    depid, bucket = dep["id"], dep["links"]["bucket"]
    files = [f"{s}.{e}" for s in STEMS for e in ("md", "tex", "pdf")] + ZIPS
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
    meta = json.load(open("zenodo_metadata_hexagon_20261202.json"))
    meta["metadata"]["prereserve_doi"] = dep["metadata"]["prereserve_doi"]
    json.dump(meta, open("_meta_hexagon.json", "w"), ensure_ascii=False)
    out = curl("-X", "PUT", f"https://zenodo.org/api/deposit/depositions/{depid}",
               "-H", "Content-Type: application/json", "--data-binary", "@_meta_hexagon.json")
    os.remove("_meta_hexagon.json")
    d = json.loads(out)
    assert "errors" not in d and d.get("id") == depid, out[:2000]
    print("  metadata ok")
    out = curl("-X", "POST", f"https://zenodo.org/api/deposit/depositions/{depid}/actions/publish")
    d = json.loads(out)
    json.dump(d, open("zenodo_publish_response_hexagon_20261202.json", "w"), ensure_ascii=False, indent=1)
    assert d.get("submitted") or d.get("state") == "done", out[:2000]
    print("PUBLISHED doi:", d.get("doi"), "concept:", d.get("conceptdoi"), d["links"].get("record_html") or d["links"].get("html"))


if __name__ == "__main__":
    main()
