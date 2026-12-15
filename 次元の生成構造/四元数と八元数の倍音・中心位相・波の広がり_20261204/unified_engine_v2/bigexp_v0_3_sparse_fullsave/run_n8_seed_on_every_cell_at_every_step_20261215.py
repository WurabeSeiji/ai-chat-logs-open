#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N = 8：全部のマスに、毎歩、同じ薄い種を足し続ける。5000 歩。2026-12-15

木原さんの指摘（12/15）:
  「N＝8 でやっていないことがありますよ　むしろ自然なのは全ステップでシードが全実数セルに入り続けることですよ
    これが無名性上は一番自然では無いですか？」
  「厳密にプログラムと結果を再現できるように保存してシードを 3 種類で N＝8 を τ＝5000 まで 10 個してください」
意図: これまでの種は「どのマスに」「どの歩で」を外から選んでいた。特別なマスも特別な歩も無い入れ方は、
  全部のマスに毎歩同じものを入れることだけ。種は最初だけ・閉じた系、という仮定を外す。

1 歩の中身（エンジン・Tri は変えない。乱数なし。割り算・正規化なし）:
  状態 x(τ) の 512 マス全部に ε·2^E を足す（E はエンジンの保存の指数。値 = 保存値 × 2^E。状態を読まずに足せる）
  → Tri を 1 回 → x(τ+1)。これを 5000 回。
  エンジンの呼び方: --init-file <x(τ)> --seed i,j,k,ε を 512 個 --steps 1。毎歩エンジンを起動し直す。
  申告: 保存単位 2^E はエンジンが毎歩決める 2 のべき乗で、いちばん大きいマスの保存値は 1 の前後にある。
        したがって ε は「いちばん大きいマスに対するおおよその比」になる（厳密な比ではない。比は per_step.tsv の
        norm_log2 から読める）。ε = 1/10000 などは 2 進で割り切れないので、エンジンが 512 ビットに丸めて足す。

走行（私の読み。10 本 = 出発点 3 × ε 3 ＋ 対照 1）:
  出発点: tau0_table（12/14 の N = 8 種なしの τ = 0 の状態 = 表）、
          tau5000_bg_seed1 / tau5000_bg_seed2（12/14 の種 1・種 2 の τ = 5000 の状態 = 8 個が残った状態）
  ε     : 1/10000, 1/640000, 1/40960000
  対照  : control_no_seed_stepwise … 12/14 の種 1 の τ = 0 の状態から、種を足さずに 1 歩ずつ起動し直すだけ。
          12/14 の連続走行の軌跡（k_tri と norm_log2 の文字列）と全歩一致するはず。一致を summary.json に記録する。

記録する量（per_step.tsv、毎歩）:
  norm_log2_before_seed(τ): Tri の直後。 norm_log2_after_seed(τ): 種を足した直後。
  c_tri(τ)       = 2·(k_tri(τ) + norm_before(τ) − 3·norm_after(τ−1))   … Tri 1 回ぶん
  c_with_seed(τ) = c_tri(τ) + 2·(norm_after(τ) − norm_before(τ))       … 種を足したあとどうしで測ったもの
保存する状態: 種を足す前の x(τ)（12/14 と同じ 89 歩ぶん）。データ取得条件は 12/14 と同じ（512 ビット、10 スレッド）。

使い方: python3 run_n8_seed_on_every_cell_at_every_step_20261215.py
出力: runs/n8_seed_on_every_cell_at_every_step_20261215/<走行名>/（states/ は Git に入れない）、progress.txt、summary.json
"""
import json
import shutil
import subprocess
import sys
import time

sys.dont_write_bytecode = True
import run_n8_add_seed_again_at_tau5000_all_combinations_20261215 as A  # noqa: E402

OUT = A.HERE / "runs" / "n8_seed_on_every_cell_at_every_step_20261215"
A.OUT = OUT
SAVE_REL = sorted(set(A.SAVE1) | set(A.SAVE2))
EPS = {"1over10000": "1/10000", "1over640000": "1/640000", "1over40960000": "1/40960000"}
ALL = [(i, j, k) for i in range(8) for j in range(8) for k in range(8)]
STARTS = {
    "tau0_table": (A.BACKGROUNDS["noseed"] / "states" / "state_tau_000000.tri2", 0),
    "tau5000_bg_seed1": (A.BACKGROUNDS["seed1"] / "states" / "state_tau_005000.tri2", 5000),
    "tau5000_bg_seed2": (A.BACKGROUNDS["seed2"] / "states" / "state_tau_005000.tri2", 5000),
}
CONTROL_SRC = A.BACKGROUNDS["seed1"]
HEAD = ["tau", "k_tri", "E_bitlen", "nz_before_seed", "norm_log2_before_seed", "nz_after_seed", "norm_log2_after_seed",
        "c_tri", "c_with_seed"]


def read_two_rows(p):
    with open(p, encoding="utf-8") as f:
        head = f.readline().rstrip("\n").split("\t")
        rows = [dict(zip(head, ln.rstrip("\n").split("\t"))) for ln in f if ln.strip()]
    assert len(rows) == 2, rows
    return rows


def run(name, src, tau0, eps, res):
    d = OUT / name
    if (d / "run_done.json").exists():
        res["runs"].append(json.loads((d / "run_done.json").read_text(encoding="utf-8")))
        A.note(f"{name}: already done, skipped")
        return
    if d.exists():
        shutil.rmtree(d)                       # 途中で止まった自分の出力だけを作り直す
    (d / "states").mkdir(parents=True)
    work = d / "_work"
    seeds = []
    if eps is not None:
        for (i, j, k) in ALL:
            seeds += ["--seed", f"{i},{j},{k},{eps}"]
    cur = d / "_current_state.tri2"
    shutil.copyfile(src, cur)
    shutil.copyfile(src, d / "states" / f"state_tau_{tau0:06d}.tri2")
    save = {tau0 + s for s in SAVE_REL}
    template = [str(A.ENGINE), "--init-file", "<x(tau)>"] + seeds + ["--prec", str(A.PREC), "--steps", "1",
                "--threads", str(A.THREADS), "--save-steps", "<tau+1>", "--out-dir", "<work>"]
    (d / "run_args_template.json").write_text(
        json.dumps([a.replace(str(A.HERE.parent), "<unified_engine_v2>") for a in template], ensure_ascii=False),
        encoding="utf-8")
    t0 = time.time()
    prev_after = None
    with open(d / "per_step.tsv", "w", encoding="utf-8") as out:
        out.write("\t".join(HEAD) + "\n")
        pending = None                          # τ の行（種を足す前の量）。種を足したあとの量が分かったら書く
        for s in range(A.STEPS):
            tau = tau0 + s
            if work.exists():
                shutil.rmtree(work)
            args = [str(A.ENGINE), "--init-file", str(cur)] + seeds + ["--prec", str(A.PREC), "--steps", "1",
                    "--threads", str(A.THREADS), "--save-steps", str(tau + 1), "--out-dir", str(work)]
            p = subprocess.run(args, capture_output=True, text=True)
            if p.returncode != 0:
                (d / "failed_stdout_stderr.txt").write_text(p.stdout + "\n---\n" + p.stderr, encoding="utf-8")
                A.note(f"{name}: rc={p.returncode} at tau={tau}")
                raise SystemExit(f"engine failed for {name} at tau={tau}")
            r0, r1 = read_two_rows(work / "trajectory.tsv")
            assert int(r0["tau"]) == tau and int(r1["tau"]) == tau + 1, (r0, r1)
            na = r0["norm_log2"]
            if pending is None:                 # 出発点：種を足す前の量はこの走行では測っていない
                out.write("\t".join([str(tau), "", r0["E_bitlen"], "", "", r0["nz"], na, "", ""]) + "\n")
            else:
                cw = pending["c_tri"] + 2.0 * (float(na) - float(pending["nb"]))
                out.write("\t".join([str(tau), pending["k"], pending["Eb"], pending["nz"], pending["nb"], r0["nz"], na,
                                     repr(pending["c_tri"]), repr(cw)]) + "\n")
            c_tri = 2.0 * (int(r1["k_tri"]) + float(r1["norm_log2"]) - 3.0 * float(na))
            pending = {"k": r1["k_tri"], "Eb": r1["E_bitlen"], "nz": r1["nz"], "nb": r1["norm_log2"], "c_tri": c_tri}
            new = work / "states" / f"state_tau_{tau + 1:06d}.tri2"
            if (tau + 1) in save:
                shutil.copyfile(new, d / "states" / new.name)
            if s == 0:
                shutil.copyfile(work / "run_meta.json", d / "run_meta_first_step.json")
            shutil.move(str(new), str(cur))
        # 最後の歩（種を足す前の量だけ）
        out.write("\t".join([str(tau0 + A.STEPS), pending["k"], pending["Eb"], pending["nz"], pending["nb"], "", "",
                             repr(pending["c_tri"]), ""]) + "\n")
    shutil.rmtree(work)
    cur.unlink()
    el = round(time.time() - t0, 1)
    mp = d / "run_meta_first_step.json"
    mp.write_text(mp.read_text(encoding="utf-8").replace(str(A.HERE.parent), "<unified_engine_v2>"), encoding="utf-8")
    meta = {"name": name, "start_state": str(src.relative_to(A.HERE)), "start_sha256": A.sha256(src), "tau_start": tau0,
            "eps_per_cell_per_step_in_stored_unit": eps, "seed_cells_per_step": len(seeds) // 2, "steps": A.STEPS,
            "elapsed_sec": el, "states_saved": len(list((d / "states").glob("state_tau_*.tri2"))),
            "per_step_rows": sum(1 for _ in open(d / "per_step.tsv")) - 1}
    (d / "run_done.json").write_text(json.dumps(meta, ensure_ascii=False, indent=1), encoding="utf-8")
    res["runs"].append(meta)
    A.note(f"{name}: done elapsed={el}s")


def check_control(res):
    """対照：1 歩ずつ起動し直した軌跡が、12/14 の連続走行と文字列で一致するか。"""
    ref = {}
    with open(CONTROL_SRC / "trajectory.tsv", encoding="utf-8") as f:
        head = f.readline().rstrip("\n").split("\t")
        for ln in f:
            p = dict(zip(head, ln.rstrip("\n").split("\t")))
            ref[int(p["tau"])] = (p["k_tri"], p["norm_log2"], p["nz"])
    n = same = 0
    first_diff = None
    with open(OUT / "control_no_seed_stepwise" / "per_step.tsv", encoding="utf-8") as f:
        head = f.readline().rstrip("\n").split("\t")
        for ln in f:
            p = dict(zip(head, ln.rstrip("\n").split("\t")))
            t = int(p["tau"])
            if t == 0:
                continue
            n += 1
            if (p["k_tri"], p["norm_log2_before_seed"], p["nz_before_seed"]) == ref[t]:
                same += 1
            elif first_diff is None:
                first_diff = t
    res["control"] = {"compared_steps": n, "identical_steps": same, "first_differing_tau": first_diff,
                      "reference": str((CONTROL_SRC / "trajectory.tsv").relative_to(A.HERE))}
    A.note(f"control: {same}/{n} steps identical to the continuous run of 12/14; first difference at tau={first_diff}")


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    res = {"engine": "bigexp_v0_3_sparse_fullsave/tri_bigexp_sparse_fullsave_engine", "engine_sha256": A.sha256(A.ENGINE),
           "prec": A.PREC, "threads": A.THREADS, "steps": A.STEPS, "runs": []}
    A.note(f"start: engine sha256={res['engine_sha256']}")
    run("control_no_seed_stepwise", CONTROL_SRC / "states" / "state_tau_000000.tri2", 0, None, res)
    check_control(res)
    (OUT / "summary.json").write_text(json.dumps(res, ensure_ascii=False, indent=1), encoding="utf-8")
    for sn, (src, tau0) in STARTS.items():
        for en, eps in EPS.items():
            run(f"{sn}__all512_every_step__eps_{en}", src, tau0, eps, res)
            (OUT / "summary.json").write_text(json.dumps(res, ensure_ascii=False, indent=1), encoding="utf-8")
    A.note(f"all done: {len(res['runs'])} runs")


if __name__ == "__main__":
    main()
