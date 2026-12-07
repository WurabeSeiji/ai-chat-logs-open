#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""第 1 論文（N = 64 の安定背景に外から状態を 1 つ追加する観察）を Zenodo に公開する。
（deposition 24932091、Version DOI 10.5281/zenodo.24932091、Concept DOI 10.5281/zenodo.24932090）

  python3 zenodo_publish_paper1_20261207.py zip       # 付属 zip だけを作る（公開しない）
  python3 zenodo_publish_paper1_20261207.py publish   # zip を作り、7 ファイルを上げ、メタデータを入れて公開する

zip には論文 15 節の再現に要るプログラムとデータを入れる。展開したフォルダで 15.2 節の手順がそのまま走る。
"""
import json
import os
import pathlib
import subprocess
import sys
import zipfile

BASE = pathlib.Path(__file__).resolve().parent
PAPER_DIR = BASE.parents[1]
REF_MOD = BASE.parents[2] / "三次元正方配列の積と自己無撞着_20261127" / "bm_product_algebra_tables_v0.py"

JA_STEM = "論文1_三角形ループ積N64の安定背景に外から状態を1つ追加する観察_20261207"
EN_STEM = "paper1_triangle_loop_n64_adding_one_state_to_stable_background_20261207_en"
ZIP_NAME = "programs_data_figures_paper1_20261207.zip"
DEPOSIT_JSON = BASE / "zenodo_deposit_paper1_20261207.json"
META_JSON = BASE / "zenodo_metadata_paper1_20261207.json"
RESPONSE_JSON = BASE / "zenodo_publish_response_paper1_20261207.json"

PROGRAMS = [
    # エンジン
    "tri_bigexp_mp_engine.cpp", "Makefile", "tri_bigexp_mp_engine", "tri_bigexp_io.py",
    "設計仕様書_無制限指数多倍長Tri走行エンジン_v0_1.md",
    # 論文 1 のプログラム（表 15-1）
    "run_paper1_s3_localization_precision_20261207.py", "test_repro_paper1_rev3_vs_v1_20261207.py",
    "readout_paper1_supplement_20261207.py", "plot_paper1_figures_20261207.py",
    "plot_paper1_figures_en_20261207.py", "plot_paper1_figures_en_labels_20261207.py",
    "make_paper1_selfcitation_ledger_20261207.py", "build_tex_paper1_20261207.py",
    "run_and_analyze_h4_asym_imag.py", "bench_large_N_and_i1_pretest_20261206.py",
    "run_and_analyze_n256_vacuum_control.py", "build_n256_init.py",
    # 上のプログラムが読み込む補助モジュール
    "run_and_analyze_n64_stage2_3_probes.py", "run_and_analyze_h4b_plus_even.py",
    "run_and_analyze_localized_asym_imag.py", "analyze_n64_curvature_rt_20261206.py",
    "analyze_xyzt_and_3axis_readings_20261206.py",
]
DATA_DIRS = [  # 論文 15.4 節
    "runs/paper1_s3_precision_v2",
    "runs/paper1_readouts_v1",
    "runs/repro_test_paper1_rev3_vs_v1_20261207",
    "runs/paper1_s3_precision_v1",
    "runs/n64_control_bigexp_500/I1_prec512",
    "runs/n64_control_bigexp_500/I1_prec256",
    "runs/h4_asym_imag_v1",
    "runs/repro_20261206_bench_large_N",
    "runs/n256_vacuum_control_tau400",
    "runs/bench_large_N/run_N512_p256",
]


def build_zip() -> pathlib.Path:
    zp = BASE / ZIP_NAME
    n = 0
    with zipfile.ZipFile(zp, "w", zipfile.ZIP_DEFLATED, compresslevel=6) as zf:
        for fn in PROGRAMS:
            fp = BASE / fn
            assert fp.exists(), fp
            zf.write(fp, fn)
            n += 1
        assert REF_MOD.exists(), REF_MOD
        zf.write(REF_MOD, REF_MOD.name)  # 11/27 のフォルダの積表モジュール（展開先では同じフォルダに置く）
        n += 1
        for d in DATA_DIRS:
            root = BASE / d
            assert root.is_dir(), root
            for fp in sorted(root.rglob("*")):
                if fp.is_file() and fp.name != ".DS_Store" and "__pycache__" not in fp.parts:
                    zf.write(fp, str(fp.relative_to(BASE)))
                    n += 1
        for stem in (JA_STEM, EN_STEM):
            zf.write(PAPER_DIR / f"{stem}.md", f"paper/{stem}.md")
            n += 1
    print(f"Built {zp.name}: {n} files, {zp.stat().st_size / 1e6:.1f} MB")
    return zp


def curl(*args) -> str:
    token = os.environ["ZENODO_TOKEN"]
    r = subprocess.run(["curl", "-s", "--max-time", "3600", "-H", f"Authorization: Bearer {token}", *args],
                       capture_output=True, text=True)
    return r.stdout


def publish() -> None:
    zp = BASE / ZIP_NAME
    assert zp.exists(), "先に zip を作り、展開して再現を確かめる"
    dep = json.load(open(DEPOSIT_JSON, encoding="utf-8"))
    depid, bucket = dep["id"], dep["links"]["bucket"]
    files = [PAPER_DIR / f"{JA_STEM}.{e}" for e in ("md", "tex", "pdf")] + \
            [PAPER_DIR / f"{EN_STEM}.{e}" for e in ("md", "tex", "pdf")] + [zp]
    have = {x["filename"] for x in json.loads(curl(f"https://zenodo.org/api/deposit/depositions/{depid}/files"))}
    for fp in files:
        assert fp.exists(), fp
        if fp.name in have:
            print("  already uploaded", fp.name, flush=True)
            continue
        code = curl("-o", "/dev/null", "-w", "%{http_code}", "-X", "PUT", f"{bucket}/{fp.name}",
                    "-H", "Content-Type: application/octet-stream", "--data-binary", f"@{fp}")
        print(f"  upload {fp.name} -> {code}", flush=True)
        assert code in ("200", "201"), f"UPLOAD FAILED for {fp.name}: {code}"
    meta = json.load(open(META_JSON, encoding="utf-8"))
    meta["metadata"]["prereserve_doi"] = dep["metadata"]["prereserve_doi"]
    tmp = BASE / "_tmp_meta_paper1.json"
    json.dump(meta, open(tmp, "w", encoding="utf-8"), ensure_ascii=False)
    out = curl("-X", "PUT", f"https://zenodo.org/api/deposit/depositions/{depid}",
               "-H", "Content-Type: application/json", "--data-binary", f"@{tmp}")
    tmp.unlink()
    d = json.loads(out)
    assert "errors" not in d and d.get("id") == depid, out[:2000]
    print("  metadata ok", flush=True)
    out = curl("-X", "POST", f"https://zenodo.org/api/deposit/depositions/{depid}/actions/publish")
    d = json.loads(out)
    json.dump(d, open(RESPONSE_JSON, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    assert d.get("submitted") or d.get("state") == "done", out[:2000]
    print("PUBLISHED doi:", d.get("doi"), "concept:", d.get("conceptdoi"), d["links"].get("record_html") or d["links"].get("html"))


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else ""
    if mode == "zip":
        build_zip()
    elif mode == "publish":
        publish()
    else:
        raise SystemExit(__doc__)
