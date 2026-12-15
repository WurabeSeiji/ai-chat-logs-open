#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N = 64：全部のマス（262,144 個）に毎歩同じ種を足し続ける。毎歩 ＋ε と、＋ε・−ε の交互の 2 本。2026-12-15

木原さんの提案（12/15）:
  「N64 走行テストするなら最後の全セルにシード入れ続けるのと符号を変えながら入れ続けるのだけやってみますか？」
N = 8 で分かったこと: 毎歩 ＋ε（−ε でも同じ種類）では 8 個の状態に寿命が出て別の状態へ移る。交互では −2 の近くに長く留まる。
ここで見ること: N = 64 でも最初の谷が同じ位置に来るか、谷のあと c がどこへ行くか、交互で留まる区間が出るか。

1 歩の中身: 状態 x(τ) の 262,144 マス全部に σ·ε·2^E を足す → Tri を 1 回 → x(τ+1)。
  エンジン v0_4 の引数 --seed-all-every-step / --seed-all-sign で行う（Tri の計算部分は v0_3 のまま）。乱数なし。割り算・正規化なし。
走行（2 本、順に走らせる。全コアを使うので並べない）:
  出発点: 12/14 の N = 64 種なしの τ = 0 の状態（表。4096 個）
  ε = 1/10000（保存単位。N = 8 でいちばん早く動いた値）
  plus        : σ = ＋1（毎歩）
  alternating : σ = ＋1（s が偶数）、−1（s が奇数）。最初の歩は ＋
  歩数: 既定 400（引数で変えられる）。512 ビット、10 スレッド。
  保存する状態（種を足す前）: s = 0, 10, 20, 30, 40, 50, 60, 100, 150, 200, 300, 400（1 個 約 43 MB）。軌跡は毎歩。
見積もり（12/15 の実測: 全マスが埋まった状態の Tri 1 歩が 37 秒）: 400 歩で 1 本 約 4 時間あまり、2 本で 約 8〜9 時間。

前提: N = 8 の対照（check_n8_v0_4_vs_v0_3_stepwise_runs_20261215.py）が全部一致していること。
  runs/check_n8_v0_4_vs_v0_3_stepwise_runs_20261215/summary.json の all_identical が true で、
  そこに記録されたエンジンの sha256 が今のエンジンと同じときだけ走る。そうでなければ何もせずに止まる。
途中で止まった走行のフォルダが残っているときも、消さずに止まる（続きから走らせるかどうかは人が決める）。

使い方: python3 run_n64_seed_on_every_cell_at_every_step_plus_and_alternating_20261215.py [歩数=400]
出力: runs/n64_seed_on_every_cell_at_every_step_plus_and_alternating_20261215/<走行名>/
  trajectory.tsv（種を足す前の量、毎歩）、seed_every_step.tsv（種を足した後の量、毎歩）、step_times.tsv、
  states/（Git に入れない）、run_meta.json、run_args.json、run_done.json、progress.txt、summary.json
"""
import hashlib
import json
import pathlib
import subprocess
import sys
import time

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
V03 = HERE.parent / "bigexp_v0_3_sparse_fullsave"
ENGINE = HERE / "tri_bigexp_sparse_seed_every_step_engine"
CHECK = HERE / "runs" / "check_n8_v0_4_vs_v0_3_stepwise_runs_20261215" / "summary.json"
OUT = HERE / "runs" / "n64_seed_on_every_cell_at_every_step_plus_and_alternating_20261215"
SRC = V03 / "runs" / "n8_n64_no_seed_tau5000_20261214" / "n64_no_seed" / "states" / "state_tau_000000.tri2"
PREC = 512
THREADS = 10
EPS_NAME, EPS = "1over10000", "1/10000"
SIGNS = ("plus", "alternating")
SAVE = [0, 10, 20, 30, 40, 50, 60, 100, 150, 200, 300, 400]


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def note(msg):
    line = time.strftime("%Y-%m-%d %H:%M:%S ") + msg
    print(line, flush=True)
    with open(OUT / "progress.txt", "a", encoding="utf-8") as f:
        f.write(line + "\n")


def main():
    steps = int(sys.argv[1]) if len(sys.argv) > 1 else 400
    if not ENGINE.exists():
        raise SystemExit(f"{ENGINE.name} is not built. Run `make` in {HERE.name} first.")
    if not CHECK.exists():
        raise SystemExit("The N = 8 check has not been run (no summary.json). Not starting.")
    chk = json.loads(CHECK.read_text(encoding="utf-8"))
    esha = sha256(ENGINE)
    if chk.get("all_identical") is not True:
        raise SystemExit("The N = 8 check did not report all_identical = true. Not starting.")
    if chk.get("engine_sha256") != esha:
        raise SystemExit("The engine binary differs from the one the N = 8 check was run with. Not starting.")
    OUT.mkdir(parents=True, exist_ok=True)
    save = sorted(set(s for s in SAVE if s <= steps) | {steps})
    res = {"engine": f"{HERE.name}/{ENGINE.name}", "engine_sha256": esha, "n8_check_steps": chk.get("steps"),
           "start_state": str(SRC.relative_to(HERE.parent)), "start_sha256": sha256(SRC),
           "prec": PREC, "threads": THREADS, "steps": steps, "eps_in_stored_unit": EPS, "runs": []}
    note(f"start: engine sha256={esha} steps={steps}")
    for sign in SIGNS:
        name = f"n64_tau0_table__all_cells_every_step__{sign}__eps_{EPS_NAME}"
        d = OUT / name
        if (d / "run_done.json").exists():
            res["runs"].append(json.loads((d / "run_done.json").read_text(encoding="utf-8")))
            note(f"{name}: already done, skipped")
            continue
        if d.exists():
            raise SystemExit(f"{d} exists without run_done.json (an interrupted run). Not touching it.")
        d.mkdir(parents=True)
        args = [str(ENGINE), "--init-file", str(SRC), "--seed-all-every-step", EPS, "--seed-all-sign", sign,
                "--prec", str(PREC), "--steps", str(steps), "--threads", str(THREADS),
                "--save-steps", ",".join(map(str, save)), "--out-dir", str(d)]
        (d / "run_args.json").write_text(json.dumps([a.replace(str(HERE.parent), "<unified_engine_v2>") for a in args],
                                                    ensure_ascii=False), encoding="utf-8")
        note(f"{name}: started")
        t0 = time.time()
        with open(d / "stdout.txt", "w") as so, open(d / "stderr.txt", "w") as se:
            rc = subprocess.run(args, stdout=so, stderr=se).returncode
        el = round(time.time() - t0, 1)
        if rc != 0:
            note(f"{name}: rc={rc}")
            raise SystemExit(f"engine failed for {name}")
        mp = d / "run_meta.json"
        mp.write_text(mp.read_text(encoding="utf-8").replace(str(HERE.parent), "<unified_engine_v2>"), encoding="utf-8")
        meta = {"name": name, "sign": sign, "elapsed_sec": el,
                "states_saved": len(list((d / "states").glob("state_tau_*.tri2"))),
                "trajectory_rows": sum(1 for _ in open(d / "trajectory.tsv")) - 1,
                "seed_rows": sum(1 for _ in open(d / "seed_every_step.tsv")) - 1}
        (d / "run_done.json").write_text(json.dumps(meta, ensure_ascii=False, indent=1), encoding="utf-8")
        res["runs"].append(meta)
        note(f"{name}: done elapsed={el}s")
        (OUT / "summary.json").write_text(json.dumps(res, ensure_ascii=False, indent=1), encoding="utf-8")
    (OUT / "summary.json").write_text(json.dumps(res, ensure_ascii=False, indent=1), encoding="utf-8")
    note(f"all done: {len(res['runs'])} runs")


if __name__ == "__main__":
    main()
