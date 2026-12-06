#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Package and publish the v2.0 BigExp Re-Verification & 33-Paper Erratum Synthesis Paper to Zenodo
(deposition 24886184, Concept DOI 10.5281/zenodo.24886183).
"""
import json
import os
import pathlib
import subprocess
import zipfile

BASE = pathlib.Path(__file__).resolve().parent
REPORTS = BASE / "reports"
FIGURES = BASE / "figures"
TOKEN = os.environ["ZENODO_TOKEN"]

JA_STEM = "三次元正方配列の三角形ループ積における毎歩ノルム正規化廃止・無制限指数多倍長エンジンによる再検証と既存33論文の訂正総括_20261206"
EN_STEM = "triangle_loop_bigexp_v2_reverification_and_33paper_erratum_20261206_en"
ZIP_NAME = "figures_and_engine_v2_erratum_20261206.zip"


def curl(*args):
    r = subprocess.run(
        ["curl", "-s", "--max-time", "600", "-H", f"Authorization: Bearer {TOKEN}", *args],
        capture_output=True, text=True,
    )
    return r.stdout


def build_zip(zip_path: pathlib.Path):
    with zipfile.ZipFile(zip_path, "w", zipfile.ZIP_DEFLATED) as zf:
        for f in sorted(FIGURES.iterdir()):
            if f.is_file():
                zf.write(f, f"figures/{f.name}")
        for fname in [
            "tri_bigexp_mp_engine.cpp", "Makefile", "tri_bigexp_io.py",
            "plot_v2_synthesis_figures.py", "build_tex_v2_erratum_20261206.py",
            "設計仕様書_無制限指数多倍長Tri走行エンジン_v0_1.md",
        ]:
            fp = BASE / fname
            if fp.exists():
                zf.write(fp, fname)
        audit_md = REPORTS / "全33論文_統一多倍長エンジンv2_0精読監査およびキャンセル仕分け一覧.md"
        if audit_md.exists():
            zf.write(audit_md, f"reports/{audit_md.name}")


def main():
    zip_path = BASE / ZIP_NAME
    build_zip(zip_path)
    print(f"Built {zip_path.name} ({zip_path.stat().st_size} bytes)", flush=True)

    dep = json.load(open(BASE / "zenodo_deposit_v2_erratum_20261206.json", encoding="utf-8"))
    depid, bucket = dep["id"], dep["links"]["bucket"]

    upload_files = [
        REPORTS / f"{JA_STEM}.{ext}" for ext in ("md", "tex", "pdf")
    ] + [
        REPORTS / f"{EN_STEM}.{ext}" for ext in ("md", "tex", "pdf")
    ] + [zip_path]

    have = {x["filename"] for x in json.loads(curl(f"https://zenodo.org/api/deposit/depositions/{depid}/files"))}
    for fp in upload_files:
        assert fp.exists(), str(fp)
        if fp.name in have:
            print(f"  already uploaded {fp.name}", flush=True)
            continue
        code = curl(
            "-o", "/dev/null", "-w", "%{http_code}", "-X", "PUT", f"{bucket}/{fp.name}",
            "-H", "Content-Type: application/octet-stream", "--data-binary", f"@{fp}"
        )
        print(f"  upload {fp.name} -> {code}", flush=True)
        assert code in ("200", "201"), f"UPLOAD FAILED for {fp.name}: {code}"

    meta = json.load(open(BASE / "zenodo_metadata_v2_erratum_20261206.json", encoding="utf-8"))
    meta["metadata"]["prereserve_doi"] = dep["metadata"]["prereserve_doi"]
    tmp_meta = BASE / "_tmp_meta_v2_erratum.json"
    json.dump(meta, open(tmp_meta, "w", encoding="utf-8"), ensure_ascii=False)
    out = curl(
        "-X", "PUT", f"https://zenodo.org/api/deposit/depositions/{depid}",
        "-H", "Content-Type: application/json", "--data-binary", f"@{tmp_meta}"
    )
    tmp_meta.unlink()
    d = json.loads(out)
    assert "errors" not in d and d.get("id") == depid, out[:2000]
    print("  metadata ok", flush=True)

    out = curl("-X", "POST", f"https://zenodo.org/api/deposit/depositions/{depid}/actions/publish")
    d = json.loads(out)
    json.dump(d, open(BASE / "zenodo_publish_response_v2_erratum_20261206.json", "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    assert d.get("submitted") or d.get("state") == "done", out[:2000]
    print("PUBLISHED doi:", d.get("doi"), "concept:", d.get("conceptdoi"), d["links"].get("record_html") or d["links"].get("html"))


if __name__ == "__main__":
    main()
