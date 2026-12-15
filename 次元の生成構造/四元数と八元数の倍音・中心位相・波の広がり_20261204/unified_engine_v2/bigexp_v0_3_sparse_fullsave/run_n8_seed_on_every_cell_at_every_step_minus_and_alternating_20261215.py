#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N = 8：全部のマスに毎歩足す種の符号を変える（全部マイナス／歩ごとにプラスとマイナスを交互）。s = 40000 まで。2026-12-15

木原さんの提案（12/15）: 「ではプラスではなくマイナスにする　プラスマイナスをステップごとに変えるを試してみますか？」
経緯: 全マスに毎歩 ＋ε·2^E を足す規則では発展したが、毎歩 ε·2^E の刻みに丸める規則では何も発展しなかった。
  発展を駆動していたのは分解能の制限ではなく、全マスに共通の一様な成分が入り続けることだった。
  その成分の向きが効くのかを見る。

1 歩の中身（符号以外は run_n8_seed_on_every_cell_at_every_step_20261215.py と同じ。エンジン・Tri は変えない。乱数なし）:
  状態 x(τ) の 512 マス全部に σ(s)·ε·2^E を足す → Tri を 1 回 → x(τ+1)。s は種を足し始めてからの歩数（0 から）。
  minus                 : σ(s) = −1（毎歩）
  alternating_plus_first: σ(s) = ＋1（s が偶数）、−1（s が奇数）。最初の歩は ＋。ここで決めた取り方。
走行: 符号の取り方 2 × 出発点 3（τ = 0 の表、12/14 の種 1・種 2 の τ = 5000 の 8 個の状態）× ε 3 = 18 本。40000 歩。
対照は取り直さない（1 歩ずつ起動し直す方法が連続走行と一致することは、もとの走行で 5000/5000 歩確かめてある）。
比べる相手: 毎歩 ＋ε の走行（もとの走行と s = 40000 までの延長）。

記録する量・保存する状態はもとの走行と同じ（per_step.tsv。状態は種を足す前、s ≤ 5000 は 89 歩、以後 500 歩ごと）。
512 ビット、10 スレッド。

使い方: python3 run_n8_seed_on_every_cell_at_every_step_minus_and_alternating_20261215.py <minus|alternating_plus_first> <出発点>
出力: runs/n8_seed_on_every_cell_at_every_step_minus_and_alternating_20261215/<走行名>/、progress.txt、summary_<符号>_<出発点>.json
"""
import json
import shutil
import subprocess
import sys
import time

sys.dont_write_bytecode = True
import run_n8_seed_on_every_cell_at_every_step_20261215 as M  # noqa: E402

A = M.A
OUT = A.HERE / "runs" / "n8_seed_on_every_cell_at_every_step_minus_and_alternating_20261215"
A.OUT = OUT
STEPS = 40000
SAVE_REL = sorted(set(A.SAVE1) | set(A.SAVE2) | set(range(5000, STEPS + 1, 500)))
SIGN = {"minus": lambda s: -1, "alternating_plus_first": lambda s: 1 if s % 2 == 0 else -1}


def run(name, src, tau0, eps, sign, res):
    d = OUT / name
    if (d / "run_done.json").exists():
        res["runs"].append(json.loads((d / "run_done.json").read_text(encoding="utf-8")))
        A.note(f"{name}: already done, skipped")
        return
    if d.exists():
        shutil.rmtree(d)                       # 途中で止まった自分の出力だけを作り直す
    (d / "states").mkdir(parents=True)
    work = d / "_work"
    seeds = {}
    for sg, pre in ((1, ""), (-1, "-")):
        seeds[sg] = []
        for (i, j, k) in M.ALL:
            seeds[sg] += ["--seed", f"{i},{j},{k},{pre}{eps}"]
    cur = d / "_current_state.tri2"
    shutil.copyfile(src, cur)
    shutil.copyfile(src, d / "states" / f"state_tau_{tau0:06d}.tri2")
    save = {tau0 + s for s in SAVE_REL}
    t0 = time.time()
    with open(d / "per_step.tsv", "w", encoding="utf-8") as out:
        out.write("\t".join(M.HEAD + ["seed_sign_added_at_this_tau"]) + "\n")
        pending = None
        for s in range(STEPS):
            tau = tau0 + s
            sg = sign(s)
            if work.exists():
                shutil.rmtree(work)
            args = [str(A.ENGINE), "--init-file", str(cur)] + seeds[sg] + ["--prec", str(A.PREC), "--steps", "1",
                    "--threads", str(A.THREADS), "--save-steps", str(tau + 1), "--out-dir", str(work)]
            p = subprocess.run(args, capture_output=True, text=True)
            if p.returncode != 0:
                (d / "failed_stdout_stderr.txt").write_text(p.stdout + "\n---\n" + p.stderr, encoding="utf-8")
                A.note(f"{name}: rc={p.returncode} at tau={tau}")
                raise SystemExit(f"engine failed for {name} at tau={tau}")
            r0, r1 = M.read_two_rows(work / "trajectory.tsv")
            assert int(r0["tau"]) == tau and int(r1["tau"]) == tau + 1, (r0, r1)
            na = r0["norm_log2"]
            if pending is None:
                out.write("\t".join([str(tau), "", r0["E_bitlen"], "", "", r0["nz"], na, "", "", str(sg)]) + "\n")
            else:
                cw = pending["c_tri"] + 2.0 * (float(na) - float(pending["nb"]))
                out.write("\t".join([str(tau), pending["k"], pending["Eb"], pending["nz"], pending["nb"], r0["nz"], na,
                                     repr(pending["c_tri"]), repr(cw), str(sg)]) + "\n")
            c_tri = 2.0 * (int(r1["k_tri"]) + float(r1["norm_log2"]) - 3.0 * float(na))
            pending = {"k": r1["k_tri"], "Eb": r1["E_bitlen"], "nz": r1["nz"], "nb": r1["norm_log2"], "c_tri": c_tri}
            new = work / "states" / f"state_tau_{tau + 1:06d}.tri2"
            if (tau + 1) in save:
                shutil.copyfile(new, d / "states" / new.name)
            if s == 0:
                shutil.copyfile(work / "run_meta.json", d / "run_meta_first_step.json")
            shutil.move(str(new), str(cur))
        out.write("\t".join([str(tau0 + STEPS), pending["k"], pending["Eb"], pending["nz"], pending["nb"], "", "",
                             repr(pending["c_tri"]), "", ""]) + "\n")
    shutil.rmtree(work)
    cur.unlink()
    el = round(time.time() - t0, 1)
    mp = d / "run_meta_first_step.json"
    mp.write_text(mp.read_text(encoding="utf-8").replace(str(A.HERE.parent), "<unified_engine_v2>"), encoding="utf-8")
    meta = {"name": name, "start_state": str(src.relative_to(A.HERE)), "start_sha256": A.sha256(src), "tau_start": tau0,
            "eps_per_cell_per_step_in_stored_unit": eps, "seed_cells_per_step": 512, "steps": STEPS, "elapsed_sec": el,
            "states_saved": len(list((d / "states").glob("state_tau_*.tri2"))),
            "per_step_rows": sum(1 for _ in open(d / "per_step.tsv")) - 1}
    (d / "run_done.json").write_text(json.dumps(meta, ensure_ascii=False, indent=1), encoding="utf-8")
    res["runs"].append(meta)
    A.note(f"{name}: done elapsed={el}s")


def main():
    sign_name, sn = sys.argv[1], sys.argv[2]
    OUT.mkdir(parents=True, exist_ok=True)
    res = {"engine": "bigexp_v0_3_sparse_fullsave/tri_bigexp_sparse_fullsave_engine", "engine_sha256": A.sha256(A.ENGINE),
           "prec": A.PREC, "threads": A.THREADS, "steps": STEPS, "sign": sign_name, "start": sn, "runs": []}
    A.note(f"start {sign_name} {sn}: engine sha256={res['engine_sha256']}")
    src, tau0 = M.STARTS[sn]
    for en, eps in M.EPS.items():
        run(f"{sn}__all512_every_step__{sign_name}__eps_{en}", src, tau0, eps, SIGN[sign_name], res)
        (OUT / f"summary_{sign_name}_{sn}.json").write_text(json.dumps(res, ensure_ascii=False, indent=1), encoding="utf-8")
    A.note(f"{sign_name} {sn}: all done: {len(res['runs'])} runs")


if __name__ == "__main__":
    main()
