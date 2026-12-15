#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N = 8：毎歩の種の走行を 256 ビットと 1024 ビットで行う（512 ビットの走行と比べるため）。2026-12-15

木原さんの指示（12/15）:「では、不足する図と、分析を実施してください。」
不足していたもの: 論文 1 の図 2-2 の 256 ビットの列、図 2-3（精度の比較）に当たる図。
  論文草稿 11.3 節の判別計算 1 行目「毎歩の種（＋ε、交互）の N = 8 の走行を 256 ビットと 1024 ビットで行う」。

走行（出発点は八元数の表。エンジン v0_4 の --init O8）: 精度 2 通り × 8 本 = 16 本。ほかに対照 1 本。
  no_seed                      種なし、40000 歩
  seed1_once                   (0,1,0) に 1/10000 を 1 回だけ（--seed）、5000 歩（12/14 の N = 8 種 1 と同じ引数）
  plus__eps_<3 通り>            毎歩 ＋ε、40000 歩
  alternating__eps_<3 通り>     ＋ε と −ε を交互（最初が ＋）、40000 歩
  control_p512__plus__eps_1over10000   512 ビットで --init O8 から。既存の 512 ビットの走行（--init-file で表を読んだもの）と
                               軌跡が文字列で一致することを数える（出発点の与え方が違っても同じ走行になることの確認）。
条件: 保存する歩は 512 ビットの走行と同じ。乱数なし。割り算・正規化なし。Tri の計算部分は v0_3 のまま。
  スレッドは 1 本あたり 2（N = 64 の走行が 10 スレッドで動いているため）。結果はスレッド数によらない（和の順序が固定）。
  8 マスの状態（τ = 5000）からの走行は行わない。出発点の状態ファイルが 512 ビットで作られているため。

使い方: python3 run_n8_seed_every_step_precision_256_and_1024_to_40000_20261215.py
出力: runs/n8_seed_every_step_precision_256_and_1024_to_40000_20261215/p<精度>__<走行名>/、progress.txt、summary.json
"""
import concurrent.futures
import json
import subprocess
import sys
import time

sys.dont_write_bytecode = True
import check_n8_v0_4_vs_v0_3_stepwise_runs_20261215 as C  # noqa: E402

OUT = C.HERE / "runs" / "n8_seed_every_step_precision_256_and_1024_to_40000_20261215"
THREADS = 2
SAVE_5000 = sorted(set(C.SAVE1) | set(C.SAVE2))
SAVE_40000 = sorted(set(SAVE_5000) | set(range(5000, 40001, 500)))
REF_512 = C.HERE / "runs" / "check_n8_v0_4_vs_v0_3_stepwise_runs_20261215" / "plus__tau0_table__eps_1over10000"


def note(msg):
    line = time.strftime("%Y-%m-%d %H:%M:%S ") + msg
    print(line, flush=True)
    with open(OUT / "progress.txt", "a", encoding="utf-8") as f:
        f.write(line + "\n")


def run_one(prec, name, extra, steps):
    d = OUT / f"p{prec}__{name}"
    d.mkdir(parents=True)
    save = SAVE_40000 if steps == 40000 else SAVE_5000
    full = [str(C.ENGINE), "--init", "O8"] + extra + ["--steps", str(steps), "--save-steps", ",".join(map(str, save)),
                                                     "--prec", str(prec), "--threads", str(THREADS), "--out-dir", str(d)]
    (d / "run_args.json").write_text(json.dumps([a.replace(str(C.HERE.parent), "<unified_engine_v2>") for a in full],
                                                ensure_ascii=False), encoding="utf-8")
    t0 = time.time()
    with open(d / "stdout.txt", "w") as so, open(d / "stderr.txt", "w") as se:
        rc = subprocess.run(full, stdout=so, stderr=se).returncode
    mp = d / "run_meta.json"
    if mp.exists():
        mp.write_text(mp.read_text(encoding="utf-8").replace(str(C.HERE.parent), "<unified_engine_v2>"), encoding="utf-8")
    res = {"name": d.name, "prec": prec, "steps": steps, "rc": rc, "elapsed_sec": round(time.time() - t0, 1)}
    if rc == 0 and name.startswith("control_p512"):
        mine = C.read_tsv(d / "trajectory.tsv")
        ref = C.read_tsv(REF_512 / "trajectory.tsv")
        res["trajectory_rows_identical_to_existing_512_run"] = [sum(a == b for a, b in zip(mine, ref)), len(ref)]
    return res


def main():
    if OUT.exists():
        raise SystemExit(f"{OUT} already exists. Move it away before running again.")
    OUT.mkdir(parents=True)
    jobs = [(512, "control_p512__plus__eps_1over10000", ["--seed-all-every-step", "1/10000", "--seed-all-sign", "plus"], 40000)]
    for prec in (256, 1024):
        jobs.append((prec, "no_seed", [], 40000))
        jobs.append((prec, "seed1_once", ["--seed", "0,1,0,1/10000"], 5000))
        for sign in ("plus", "alternating"):
            for en, ev in C.EPS.items():
                jobs.append((prec, f"{sign}__eps_{en}", ["--seed-all-every-step", ev, "--seed-all-sign", sign], 40000))
    note(f"start: engine sha256={C.sha256(C.ENGINE)} jobs={len(jobs)} threads_per_job={THREADS}")
    results = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
        for f in concurrent.futures.as_completed([ex.submit(run_one, *j) for j in jobs]):
            r = f.result()
            results.append(r)
            note(f"{r['name']}: rc={r['rc']} {r['elapsed_sec']} s {r.get('trajectory_rows_identical_to_existing_512_run', '')}")
    results.sort(key=lambda r: r["name"])
    (OUT / "summary.json").write_text(json.dumps(
        {"engine_sha256": C.sha256(C.ENGINE), "threads_per_job": THREADS, "all_completed": all(r["rc"] == 0 for r in results),
         "runs": results}, ensure_ascii=False, indent=1), encoding="utf-8")
    note("done")


if __name__ == "__main__":
    main()
