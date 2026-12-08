#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""論文 1 の背景の生成（bigexp_v0_1/run_and_analyze_n64_control.py）と同じ条件を、N = 512 で走らせる（2026-12-08）。

N = 64 との違いは初期状態だけ：
  N = 64 ：--init O8xO8（エンジンの組み込み）
  N = 512：--init-file runs/init_O8xO8xO8_N512_20261208/init_O8xO8xO8_N512.tri2
           （make_init_O8xO8xO8_N512_20261208.py で作成・検算済み。同じ作り方の O8xO8 のファイルは
             論文 1 の背景と 500 歩までバイト単位で一致した）
それ以外の引数（種・精度・歩数・スレッド数・保存する歩）は N = 64 の元のスクリプトと同じ。

  I0_prec256 / I0_prec512：種なし
  I1_prec256 / I1_prec512：種 (0,1,0) = 1/10000
  500 歩、10 スレッド

各走行は /usr/bin/time -l で包み、メモリの最大を記録する。各歩の時間と非零成分数は
エンジンが step_times.tsv に書く。走行の順番も元のスクリプトと同じ。
既に status=completed で終わっている走行は、引数と初期状態の sha256 が同じなら走らせ直さない
（途中で止めて再開したときのため。結果はエンジンが決定的なので変わらない）。

出力：runs/n512_background_20261208/（I0_prec256・I0_prec512・I1_prec256・I1_prec512・summary.json）
"""
import hashlib
import json
import pathlib
import platform
import subprocess
import time

HERE = pathlib.Path(__file__).resolve().parent
ENGINE = HERE / "tri_bigexp_sparse_engine"
INIT = HERE / "runs" / "init_O8xO8xO8_N512_20261208" / "init_O8xO8xO8_N512.tri2"
INIT_SHA256 = "00d8ea15a88b6403147c3ff483b576e08581ae4a55d380cfc7b07083a922928c"
OUT = HERE / "runs" / "n512_background_20261208"

SNAPS_I0 = "0,1,2,10,50,100,200,500"
SNAPS_I1 = "0,1,2,10,36,45,50,60,70,75,100,150,200,300,400,500"
COMMON = ["--init-file", str(INIT)]
RUN_SPECS = [
    ("I0_prec256", COMMON + ["--prec", "256", "--steps", "500", "--threads", "10", "--save-steps", SNAPS_I0]),
    ("I0_prec512", COMMON + ["--prec", "512", "--steps", "500", "--threads", "10", "--save-steps", SNAPS_I0]),
    ("I1_prec256", COMMON + ["--seed", "0,1,0,1/10000", "--prec", "256", "--steps", "500", "--threads", "10",
                             "--save-steps", SNAPS_I1]),
    ("I1_prec512", COMMON + ["--seed", "0,1,0,1/10000", "--prec", "512", "--steps", "500", "--threads", "10",
                             "--save-steps", SNAPS_I1]),
]


def sha256(p: pathlib.Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def read_tsv(p: pathlib.Path) -> list:
    lines = p.read_text(encoding="utf-8").strip().split("\n")
    head = lines[0].split("\t")
    return [dict(zip(head, ln.split("\t"))) for ln in lines[1:]]


def main():
    assert sha256(INIT) == INIT_SHA256, "初期状態のファイルが作成時と違う"
    OUT.mkdir(parents=True, exist_ok=True)
    res = {"python": platform.python_version(), "platform": platform.platform(),
           "engine_sha256": sha256(ENGINE), "init": str(INIT.relative_to(HERE)), "init_sha256": INIT_SHA256,
           "script_sha256": sha256(pathlib.Path(__file__)), "runs": {}}
    for name, args in RUN_SPECS:
        od = OUT / name
        full = args + ["--out-dir", str(od)]
        done = od / "run_args.json"
        meta_p = od / "run_meta.json"
        if done.exists() and meta_p.exists() and json.loads(done.read_text(encoding="utf-8")) == full \
                and json.loads(meta_p.read_text(encoding="utf-8")).get("stopped_reason") == "completed":
            print(f"=== {name}: 完了済み（走らせ直さない） ===", flush=True)
        else:
            print(f"=== Running {name} ===", flush=True)
            t = time.time()
            p = subprocess.run(["/usr/bin/time", "-l", str(ENGINE)] + full, capture_output=True, text=True)
            od.mkdir(parents=True, exist_ok=True)
            (od / "time_l_stderr.txt").write_text(p.stderr, encoding="utf-8")
            (od / "stdout.txt").write_text(p.stdout, encoding="utf-8")
            print(p.stdout.strip(), f"(wall {time.time() - t:.1f} s)", flush=True)
            if p.returncode != 0:
                raise RuntimeError(f"{name} failed: {p.stderr}")
            done.write_text(json.dumps(full, ensure_ascii=False, indent=1), encoding="utf-8")
        err = (od / "time_l_stderr.txt").read_text(encoding="utf-8").splitlines()
        meta = json.loads(meta_p.read_text(encoding="utf-8"))
        steps = read_tsv(od / "step_times.tsv")
        res["runs"][name] = {
            "args": full,
            "stdout": (od / "stdout.txt").read_text(encoding="utf-8").strip(),
            "elapsed_sec": meta.get("elapsed_sec"), "stopped_reason": meta.get("stopped_reason"),
            "max_rss_bytes": next((int(x.split()[0]) for x in err if "maximum resident set size" in x), None),
            "peak_memory_footprint_bytes": next((int(x.split()[0]) for x in err if "peak memory footprint" in x), None),
            "nz_max": max(int(r["nz"]) for r in steps),
            "sec_step_max": max(float(r["sec_step"]) for r in steps),
            "E_final": (od / "E_final.txt").read_text(encoding="utf-8").strip(),
        }
        (OUT / "summary.json").write_text(json.dumps(res, indent=1, ensure_ascii=False), encoding="utf-8")
    print("ALL_DONE", flush=True)


if __name__ == "__main__":
    main()
