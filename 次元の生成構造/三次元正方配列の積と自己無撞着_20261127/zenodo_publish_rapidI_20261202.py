#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
速報 I の Zenodo 公開（予約済み deposition 24753058 へ 7 ファイルをアップロード → メタデータ → publish）。
使い方: ZENODO_TOKEN=... python3 zenodo_publish_rapidI_20261202.py
"""
import json
import os
import subprocess

TOKEN = os.environ["ZENODO_TOKEN"]
STEMS = [
    "三角形ループ積の54D物質存在上限壁・K3完全閉包3系入れ子交差・同時破れレプトン凍結・異種2体SM選択則と512D多殻スペクトル定理_速報I_20261202",
    "triangle_loop_54d_matter_wall_K3_window_sm_selection_512d_spectrum_rapidI_en",
]


def curl(*args):
    r = subprocess.run(
        ["curl", "-s", "--max-time", "600", "-H", f"Authorization: Bearer {TOKEN}", *args],
        capture_output=True,
        text=True,
    )
    return r.stdout


def main():
    dep = json.load(open("zenodo_deposit_rapidI_20261202.json", encoding="utf-8"))
    depid, bucket = dep["id"], dep["links"]["bucket"]
    files = [f"{s}.{e}" for s in STEMS for e in ("md", "tex", "pdf")] + [
        "figures_and_programs_rapidI_20261202.zip"
    ]
    have = {
        x["filename"]
        for x in json.loads(curl(f"https://zenodo.org/api/deposit/depositions/{depid}/files"))
    }
    for f in files:
        assert os.path.exists(f), f
        if f in have:
            print(f"  already uploaded {f}")
            continue
        out = curl(
            "-o", "/dev/null", "-w", "%{http_code}",
            "-X", "PUT", f"{bucket}/{f}",
            "-H", "Content-Type: application/octet-stream",
            "--data-binary", f"@{f}",
        )
        print(f"  upload {f} -> {out}")
        assert out in ("200", "201"), f"UPLOAD FAILED: {f} ({out})"

    meta = json.load(open("zenodo_metadata_rapidI_20261202.json", encoding="utf-8"))
    meta["metadata"]["prereserve_doi"] = dep["metadata"]["prereserve_doi"]
    with open("_meta_I.json", "w", encoding="utf-8") as fp:
        json.dump(meta, fp, ensure_ascii=False)
    out = curl(
        "-X", "PUT", f"https://zenodo.org/api/deposit/depositions/{depid}",
        "-H", "Content-Type: application/json",
        "--data-binary", "@_meta_I.json",
    )
    os.remove("_meta_I.json")
    d = json.loads(out)
    assert "errors" not in d and d.get("id") == depid, out[:2000]
    print("  metadata ok")

    out = curl("-X", "POST", f"https://zenodo.org/api/deposit/depositions/{depid}/actions/publish")
    d = json.loads(out)
    with open("zenodo_publish_response_rapidI_20261202.json", "w", encoding="utf-8") as fp:
        json.dump(d, fp, ensure_ascii=False, indent=1)
    assert d.get("submitted") or d.get("state") == "done", out[:2000]
    print(
        "PUBLISHED I | doi:", d.get("doi"),
        "| concept:", d.get("conceptdoi"),
        "| url:", d["links"].get("record_html") or d["links"].get("html"),
    )


if __name__ == "__main__":
    main()
