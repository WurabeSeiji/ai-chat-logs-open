#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N=512、均一な薄い種の背景生成の走行を τ=5000 まで（2026-12-12）。

初期値：O8 (x) O8 (x) (O8 + eps*E(0,1,0))、eps = 1/640000、全区画に均一。12/10 の走行
（bigexp_v0_2_sparse/run_n512_uniform_thin_seed_tau400_20261210.py）が書いた初期値ファイル
init_uniform_seed.tri2（有理数で厳密に書いた DEC 形式）をそのまま使う。sha256 を 12/10 の記録と照合する。
乱数なし・正規化なし。512 ビット、10 スレッド（12/10 と同じ）。

エンジン：bigexp_v0_3_sparse_fullsave/tri_bigexp_sparse_fullsave_engine（保存で仮数の全ての桁を書き出す版）。
この版では、保存状態から再開した走行が通しの走行とビット単位で一致することを N=64 で確かめてある
（verify_resume_exact_n64_tau5000_20261212.py：τ=400〜5000 の 29 個が丸ごと一致）。

走らせ方（木原さんの指示：まず 400 まで、続けて残り。途中で止めない）：
  段 1：τ=0 → 400。保存する歩は 12/10 の走行と同じ 61 個。
  段 2：段 1 の τ=400 の保存状態から 4,600 歩（τ=5000 まで）。保存する歩は N=64 の 5,000 歩の走行と同じ刻み
        （1,000 まで 50 歩おき、5,000 まで 250 歩おき）の 28 個と、出発点の τ=400。
段 1 が終わったら、そのまま段 2 に進む。

使い方：
  python3 run_n512_uniform_thin_seed_tau5000_20261212.py            # 段 1、段 2 を続けて走らせる
  python3 run_n512_uniform_thin_seed_tau5000_20261212.py --stage2   # 段 1 が済んでいるとき、段 2 だけ
出力：runs/n512_uniform_thin_seed_tau5000_20261212/
  stage1_tau0_to_400/、stage2_tau400_to_5000/（エンジンの出力。states/ は Git に入れない）、progress.txt、summary.json
"""
import hashlib
import json
import pathlib
import subprocess
import sys
import time

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
ENGINE = HERE / "tri_bigexp_sparse_fullsave_engine"
OLD = HERE.parent / "bigexp_v0_2_sparse" / "runs" / "n512_uniform_thin_seed_tau400_20261210"
INIT = OLD / "init_uniform_seed.tri2"
OUT = HERE / "runs" / "n512_uniform_thin_seed_tau5000_20261212"
S1 = OUT / "stage1_tau0_to_400"
S2 = OUT / "stage2_tau400_to_5000"
PREC = 512
THREADS = 10
SAVE1 = ([0, 1, 2, 10, 20] + list(range(30, 61)) + [70, 75, 80, 85, 90, 95] + list(range(100, 201, 10))
         + [225, 250, 275, 300, 325, 350, 375, 400])
SAVE2 = [400] + list(range(450, 1001, 50)) + list(range(1250, 5001, 250))


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def note(msg):
    line = time.strftime("%Y-%m-%d %H:%M:%S ") + msg
    print(line, flush=True)
    with open(OUT / "progress.txt", "a") as f:
        f.write(line + "\n")


def run(d, init, steps, save):
    d.mkdir(parents=True, exist_ok=True)
    args = [str(ENGINE), "--init-file", str(init), "--prec", str(PREC), "--steps", str(steps), "--threads", str(THREADS),
            "--save-steps", ",".join(map(str, save)), "--out-dir", str(d)]
    (d / "run_args.json").write_text(json.dumps([a.replace(str(HERE.parent), "<unified_engine_v2>") for a in args],
                                                ensure_ascii=False, indent=1), encoding="utf-8")
    t0 = time.time()
    with open(d / "stdout.txt", "w") as so, open(d / "stderr.txt", "w") as se:
        r = subprocess.run(args, stdout=so, stderr=se)
    el = round(time.time() - t0, 1)
    note(f"engine rc={r.returncode} elapsed={el}s dir={d.name}")
    if r.returncode != 0:
        raise SystemExit("engine failed")
    return el


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    res = {}
    if (OUT / "summary.json").exists():
        res = json.loads((OUT / "summary.json").read_text())
    if "--stage2" not in sys.argv:
        want = json.loads((OLD / "init_meta.json").read_text())["sha256"]
        got = sha256(INIT)
        if got != want:
            raise SystemExit(f"init file sha256 mismatch: {got} != {want}")
        note(f"init ok sha256={got}")
        res.update({"init_sha256": got, "prec": PREC, "threads": THREADS, "save_stage1": SAVE1, "save_stage2": SAVE2})
        res["sec_stage1"] = run(S1, INIT, 400, SAVE1)
        res["sha256_tau400_stage1"] = sha256(S1 / "states" / "state_tau_000400.tri2")
        (OUT / "summary.json").write_text(json.dumps(res, indent=1), encoding="utf-8")
    src = S1 / "states" / "state_tau_000400.tri2"
    if not src.exists():
        raise SystemExit("stage 1 state at tau=400 not found")
    res["sec_stage2"] = run(S2, src, 4600, SAVE2)
    res["tau400_restart_file_identical"] = sha256(src) == sha256(S2 / "states" / "state_tau_000400.tri2")
    res["states_stage1"] = len(list((S1 / "states").glob("state_tau_*.tri2")))
    res["states_stage2"] = len(list((S2 / "states").glob("state_tau_*.tri2")))
    (OUT / "summary.json").write_text(json.dumps(res, indent=1), encoding="utf-8")
    note("all done")


if __name__ == "__main__":
    main()
