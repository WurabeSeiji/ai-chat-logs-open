#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N = 8：種を入れない対照走行。毎歩の種の走行と同じ条件（出発点・精度・歩数・保存する歩・エンジン）。2026-12-15

木原さんの指示（12/15）:
  「重用なのは、シードをいれていない場合との比較なんですよ」
  「種無しの系もおなじ条件で走行させる必要がありますよね、実行してください。」
目的: 毎歩の種（＋ε、−ε、交互）の走行で起きた反応が種によるものであることを、種だけを抜いた走行と並べて示す。
  違いは「種を入れるか入れないか」だけにする。

走行: 出発点 3 つ × 種なし = 3 本。各 40000 歩。
  tau0_table        … 12/14 の N = 8 種なしの走行の τ = 0（八元数の表）
  tau5000_bg_seed1  … 12/14 の N = 8 種 1 の走行の τ = 5000（8 個の状態）
  tau5000_bg_seed2  … 12/14 の N = 8 種 2 の走行の τ = 5000（8 個の状態）
  出発点の状態ファイルは、毎歩の種の走行が読んだものと同じファイル。
条件: エンジン v0_4（引数 --seed-all-every-step を付けない。付けなければ v0_3 と同じ結果になることは
  check_n8_v0_4_vs_v0_3_stepwise_runs_20261215.py の走行 A で確かめてある）。512 ビット、10 スレッド。
  保存する歩は毎歩の種の走行と同じ（s = 0〜5000 は 12/14 と同じ 89 歩、以後 500 歩ごと）。
  乱数なし。割り算・正規化なし。
確認: tau0_table の最初の 5000 歩は、12/14 の種なしの連続走行（v0_3）と軌跡が文字列で一致するはず。それを数える。

使い方: python3 run_n8_no_seed_controls_same_conditions_as_seed_every_step_to_40000_20261215.py [歩数=40000]
出力: runs/n8_no_seed_controls_same_conditions_as_seed_every_step_to_40000_20261215/<走行名>/、progress.txt、summary.json
"""
import concurrent.futures
import json
import sys
import time

sys.dont_write_bytecode = True
import check_n8_v0_4_vs_v0_3_stepwise_runs_20261215 as C  # noqa: E402  (出発点・保存する歩・エンジンの場所を同じにする)

OUT = C.HERE / "runs" / "n8_no_seed_controls_same_conditions_as_seed_every_step_to_40000_20261215"
REF_TABLE_1214 = C.R14N / "n8_no_seed"


def note(msg):
    line = time.strftime("%Y-%m-%d %H:%M:%S ") + msg
    print(line, flush=True)
    with open(OUT / "progress.txt", "a", encoding="utf-8") as f:
        f.write(line + "\n")


def run_one(sn, steps):
    src, tau0 = C.STARTS[sn]
    name = f"{sn}__no_seed"
    save_rel = sorted(set(C.SAVE1) | set(C.SAVE2) | set(range(5000, 40001, 500)))
    save = [tau0 + s for s in save_rel if s <= steps]
    d, rc, el = C.engine(name, ["--init-file", str(src), "--steps", str(steps), "--save-steps", ",".join(map(str, save))])
    res = {"name": name, "start": sn, "tau0": tau0, "steps": steps, "rc": rc, "elapsed_sec": el,
           "init_file_sha256": C.sha256(src)}
    if rc == 0 and sn == "tau0_table":
        mine = {int(r["tau"]): r for r in C.read_tsv(d / "trajectory.tsv")}
        ref = {int(r["tau"]): r for r in C.read_tsv(REF_TABLE_1214 / "trajectory.tsv")}
        last = min(max(ref), steps)
        same = sum(all(mine[t][k] == ref[t][k] for k in ("k_tri", "E_bitlen", "nz", "norm_log2")) for t in range(1, last + 1))
        res["first_steps_vs_1214_no_seed_run"] = {"compared": last, "identical": same}
    return res


def main():
    steps = int(sys.argv[1]) if len(sys.argv) > 1 else 40000
    if OUT.exists():
        raise SystemExit(f"{OUT} already exists. Move it away before running again.")
    OUT.mkdir(parents=True)
    C.OUT = OUT   # C.engine が書く場所をこの走行のフォルダにする
    note(f"start: engine sha256={C.sha256(C.ENGINE)} steps={steps} prec={C.PREC} threads={C.THREADS}")
    results = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=3) as ex:
        futs = {ex.submit(run_one, sn, steps): sn for sn in C.STARTS}
        for f in concurrent.futures.as_completed(futs):
            r = f.result()
            results.append(r)
            note(f"{r['name']}: rc={r['rc']} {r['elapsed_sec']} s {r.get('first_steps_vs_1214_no_seed_run', '')}")
    results.sort(key=lambda r: r["name"])
    (OUT / "summary.json").write_text(json.dumps(
        {"engine_sha256": C.sha256(C.ENGINE), "prec_bits": C.PREC, "threads": C.THREADS, "steps": steps,
         "all_completed": all(r["rc"] == 0 for r in results), "runs": results}, ensure_ascii=False, indent=1), encoding="utf-8")
    note("done")


if __name__ == "__main__":
    main()
