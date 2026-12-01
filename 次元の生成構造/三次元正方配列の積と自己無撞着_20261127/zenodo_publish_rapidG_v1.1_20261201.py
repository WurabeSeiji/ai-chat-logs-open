#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
速報 G v1.1 の Zenodo 公開（newversion で作った下書きから v1.0 の複写ファイルを消し、7 ファイルを上げ直す → メタデータ → publish）。
使い方: ZENODO_TOKEN=... python3 zenodo_publish_rapidG_v1.1_20261201.py
"""
import json
import os
import subprocess

TOKEN = os.environ["ZENODO_TOKEN"]
STEMS = ["行列サンドイッチ表示とVogel普遍分解による速報A-F統一・SU2唯一性・c512_21厳密導出・対称サンドイッチ型の発見_速報G_20261201",
         "triangle_loop_matrix_sandwich_vogel_su2_c512_sym_sandwich_rapidG_en"]


def curl(*args):
    r = subprocess.run(["curl", "-s", "--max-time", "600", "-H", f"Authorization: Bearer {TOKEN}", *args],
                       capture_output=True, text=True)
    return r.stdout


def main():
    dep = json.load(open("zenodo_deposit_rapidG_v1.1_20261201.json"))
    depid, bucket = dep["id"], dep["links"]["bucket"]
    api = f"https://zenodo.org/api/deposit/depositions/{depid}"
    for f in json.loads(curl(f"{api}/files")):
        out = curl("-o", "/dev/null", "-w", "%{http_code}", "-X", "DELETE", f"{api}/files/{f['id']}")
        print(f"  delete old {f['filename']} -> {out}")
        assert out == "204", "DELETE FAILED"
    files = [f"{s}.{e}" for s in STEMS for e in ("md", "tex", "pdf")] + ["figures_and_programs_rapidG_20261201.zip"]
    for f in files:
        assert os.path.exists(f), f
        out = curl("-o", "/dev/null", "-w", "%{http_code}", "-X", "PUT", f"{bucket}/{f}",
                   "-H", "Content-Type: application/octet-stream", "--data-binary", f"@{f}")
        print(f"  upload {f} -> {out}")
        assert out in ("200", "201"), "UPLOAD FAILED"
    meta = json.load(open("zenodo_metadata_rapidG_v1.1_20261201.json"))
    meta["metadata"]["prereserve_doi"] = dep["metadata"]["prereserve_doi"]
    json.dump(meta, open("_meta_G11.json", "w"), ensure_ascii=False)
    out = curl("-X", "PUT", api, "-H", "Content-Type: application/json", "--data-binary", "@_meta_G11.json")
    os.remove("_meta_G11.json")
    d = json.loads(out)
    assert "errors" not in d and d.get("id") == depid, out[:2000]
    print("  metadata ok")
    out = curl("-X", "POST", f"{api}/actions/publish")
    d = json.loads(out)
    json.dump(d, open("zenodo_publish_response_rapidG_v1.1_20261201.json", "w"), ensure_ascii=False, indent=1)
    assert d.get("submitted") or d.get("state") == "done", out[:2000]
    print("PUBLISHED v1.1 doi:", d.get("doi"), "concept:", d.get("conceptdoi"), d["links"].get("record_html") or d["links"].get("html"))


if __name__ == "__main__":
    main()
