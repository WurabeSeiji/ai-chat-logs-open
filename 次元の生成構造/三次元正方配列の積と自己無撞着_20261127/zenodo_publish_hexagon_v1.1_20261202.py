#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Hexagon 論文の Zenodo v1.1：A0 パネル（日英）を追加する。論文と再現コードは v1.0 と同じ（ファイルは引き継ぐ）。
手順：v1.0 から新しい版の下書き → 追加ファイルをアップロード → メタデータ（version v1.1、説明の冒頭に注記）→ publish。
使い方: ZENODO_TOKEN=... python3 zenodo_publish_hexagon_v1.1_20261202.py
"""
import json
import os
import subprocess

TOKEN = os.environ["ZENODO_TOKEN"]
V10 = 24734462
ADD = [
    "ポスター_引き込みが要求する対称性_A0縦_20261202_ja.pdf",
    "ポスター_引き込みが要求する対称性_A0縦_20261202_ja.tex",
    "poster_symmetry_required_by_attraction_A0_20261202_en.pdf",
    "poster_symmetry_required_by_attraction_A0_20261202_en.tex",
    "results/preview_poster_hexagon_A0_20261202_ja.png",
    "results/preview_poster_hexagon_A0_20261202_en.png",
    "build_poster_hexagon_20261202.py",
    "build_poster_hexagon_assets_20261202.py",
]
NOTE = ("<p><b>v1.1 (2026-12-02):</b> adds the A0 portrait posters (Japanese and English, PDF and LaTeX, with previews "
        "and the scripts that draw the poster figures from the program outputs). The paper files and the program archive "
        "are identical to v1.0; the Version DOI printed in the paper is that of v1.0 (10.5281/zenodo.24734462).</p>")


def curl(*args):
    r = subprocess.run(["curl", "-s", "--max-time", "600", "-H", f"Authorization: Bearer {TOKEN}", *args],
                       capture_output=True, text=True)
    return r.stdout


def main():
    if os.path.exists("zenodo_deposit_hexagon_v1.1_20261202.json"):
        dep = json.load(open("zenodo_deposit_hexagon_v1.1_20261202.json"))
    else:
        out = json.loads(curl("-X", "POST", f"https://zenodo.org/api/deposit/depositions/{V10}/actions/newversion"))
        draft_url = out["links"]["latest_draft"]
        dep = json.loads(curl(draft_url))
        json.dump(dep, open("zenodo_deposit_hexagon_v1.1_20261202.json", "w"), ensure_ascii=False)
    depid, bucket = dep["id"], dep["links"]["bucket"]
    print("draft", depid, "reserved doi", dep["metadata"].get("prereserve_doi", {}).get("doi"))
    have = {x["filename"] for x in json.loads(curl(f"https://zenodo.org/api/deposit/depositions/{depid}/files"))}
    print("  inherited files:", len(have))
    for f in ADD:
        assert os.path.exists(f), f
        name = os.path.basename(f)
        if name in have:
            print(f"  already uploaded {name}")
            continue
        out = curl("-o", "/dev/null", "-w", "%{http_code}", "-X", "PUT", f"{bucket}/{name}",
                   "-H", "Content-Type: application/octet-stream", "--data-binary", f"@{f}")
        print(f"  upload {name} -> {out}")
        assert out in ("200", "201"), "UPLOAD FAILED"
    meta = json.load(open("zenodo_metadata_hexagon_20261202.json"))
    meta["metadata"]["version"] = "v1.1"
    meta["metadata"]["description"] = NOTE + meta["metadata"]["description"]
    meta["metadata"]["prereserve_doi"] = dep["metadata"]["prereserve_doi"]
    json.dump(meta, open("zenodo_metadata_hexagon_v1.1_20261202.json", "w"), ensure_ascii=False, indent=1)
    out = curl("-X", "PUT", f"https://zenodo.org/api/deposit/depositions/{depid}",
               "-H", "Content-Type: application/json", "--data-binary", "@zenodo_metadata_hexagon_v1.1_20261202.json")
    d = json.loads(out)
    assert "errors" not in d and d.get("id") == depid, out[:2000]
    print("  metadata ok")
    out = curl("-X", "POST", f"https://zenodo.org/api/deposit/depositions/{depid}/actions/publish")
    d = json.loads(out)
    json.dump(d, open("zenodo_publish_response_hexagon_v1.1_20261202.json", "w"), ensure_ascii=False, indent=1)
    assert d.get("submitted") or d.get("state") == "done", out[:2000]
    print("PUBLISHED doi:", d.get("doi"), "concept:", d.get("conceptdoi"), d["links"].get("record_html") or d["links"].get("html"))


if __name__ == "__main__":
    main()
