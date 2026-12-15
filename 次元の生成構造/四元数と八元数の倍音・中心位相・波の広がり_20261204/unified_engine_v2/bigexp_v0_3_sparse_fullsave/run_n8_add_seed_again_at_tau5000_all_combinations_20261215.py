#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N = 8：τ = 5000 の状態に、もう一度種を足して、さらに 5000 歩走らせる（全ての組み合わせ）。2026-12-15

木原さんの指示（12/15）:
  「N=8 でも充分テストできますよね、τ=5000 の状態に、もう一度おなじシードをたしてみては」
  （種の大きさの取り方をどうするかを聞いたのに対して）「わかりません、全ての組み合わせを試してみては？」
意図: 種を置けるのは最初だけ、という実験の組み方の仮定を外す。発展の途中（落ち着いたあと）で種を足すと何が起こるか。

背景（作り直さない・整えない。12/14 の走行の τ = 5000 の状態ファイルをそのまま読み込む）:
  noseed : runs/n8_n64_no_seed_tau5000_20261214/n8_no_seed                         （表のまま 64 個）
  seed1  : runs/n8_n64_same_form_series_tau5000_20261214/n8_form_of_n64_eps_1over10000   （8 個が残った状態）
  seed2  : runs/n8_n64_same_form_series_tau5000_20261214/n8_form_of_n512_eps_1over640000 （8 個が残った状態）

足す種: 場所は最初と同じ (0,1,0) の 1 か所。組み合わせは 背景 3 × ε 2 × 大きさの取り方 3 × 符号 2 = 36 本。
  ε     : 1/10000（種 1 の値）、1/640000（種 2 の値）
  符号  : ＋、−
  大きさの取り方（τ = 0 では表のマスが 1、R = √Σx² = 8 で、種は ε だった。τ = 5000 の状態は全体が 2^E 倍
  （E は 250 桁あまりの整数）になっているので、ε をそのままの絶対値で足すことは表せないし、足しても分解能の下で消える。
  そこで「同じ種」の取り方を 3 通り試す）:
    unit   : ε × 2^E。エンジンの保存単位（値 = 保存値 × 2^E）で ε を足す。2 のべき乗だけを掛ける取り方。
    maxcell: ε × （いちばん大きいマスの絶対値）。τ = 0 と同じ「表のマスに対する比」。
    R      : ε × R/8。τ = 0 と同じ「R に対する比」。
  申告: maxcell と R は、種の値を作るときに背景の値との掛け算を 1 回入れる（状態は割らない・正規化しない）。
        R は平方根なので 600 ビットに丸めた有理数で渡す。R の和には最大から 4096 ビット以内のマスだけを入れる
        （それより下のマスは 600 ビットの R に届かない）。エンジンは渡された有理数を 512 ビットに丸めて足す。
        (0,1,0) には背景の値が残っていることがある（種ありの背景では最大より 10^43 ビットほど下）。
        エンジンはそこに種を足す。和は 512 ビットでは種の値そのものになる。
  エンジンへの渡し方: --init-file <τ=5000 の状態> --seed 0,1,0,<保存単位での有理数>。エンジン・Tri は変えない。乱数なし。

対照: 背景 noseed は τ = 5000 でも表のままなので、maxcell の取り方で足せば τ = 0 に種を入れた走行と同じ初期値の
  2^E·(表のマスの大きさ) 倍になる。Tri は 3 次の斉次なので c(τ) は 12/14 の種ありの走行と同じになるはず
  （このスクリプトの最後で、毎歩の c を 12/14 の n8 種 1・種 2 の走行と比べる）。

データ取得条件: 12/14 の走行と同じ。エンジン v0_3、512 ビット、10 スレッド、さらに 5000 歩（τ = 5000 → 10000）。
  保存する歩は 12/14 の 89 個に 5000 を足したもの（τ = 5000 は種を足した直後の状態）。軌跡は毎歩。

使い方: python3 run_n8_add_seed_again_at_tau5000_all_combinations_20261215.py
出力: runs/n8_add_seed_again_at_tau5000_all_combinations_20261215/
  <走行名>/（エンジンの出力。states/ は Git に入れない）、progress.txt、summary.json、seed_values.tsv
"""
import hashlib
import json
import math
import pathlib
import subprocess
import sys
import time
from fractions import Fraction

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
BASE = HERE.parent.parent
REPO = BASE.parent.parent
ENGINE = HERE / "tri_bigexp_sparse_fullsave_engine"
OUT = HERE / "runs" / "n8_add_seed_again_at_tau5000_all_combinations_20261215"
R14S = HERE / "runs" / "n8_n64_same_form_series_tau5000_20261214"
R14N = HERE / "runs" / "n8_n64_no_seed_tau5000_20261214"

PREC = 512
THREADS = 10
STEPS = 5000
TAU0 = 5000
SAVE1 = ([0, 1, 2, 10, 20] + list(range(30, 61)) + [70, 75, 80, 85, 90, 95] + list(range(100, 201, 10))
         + [225, 250, 275, 300, 325, 350, 375, 400])
SAVE2 = [400] + list(range(450, 1001, 50)) + list(range(1250, 5001, 250))
SAVE = [TAU0 + s for s in sorted(set(SAVE1) | set(SAVE2))]
SEED_CELL = (0, 1, 0)
R_BITS = 600          # R を有理数にするときのビット数
R_CUT = 4096          # R の和に入れるマス：最大からこのビット数以内

BACKGROUNDS = {
    "noseed": R14N / "n8_no_seed",
    "seed1": R14S / "n8_form_of_n64_eps_1over10000",
    "seed2": R14S / "n8_form_of_n512_eps_1over640000",
}
EPS = {"1over10000": Fraction(1, 10000), "1over640000": Fraction(1, 640000)}
SCALES = ("unit", "maxcell", "R")
SIGNS = {"plus": 1, "minus": -1}
# 対照：背景 noseed・maxcell・＋ は、12/14 のこの走行と c が同じになるはず
CONTROL = {"1over10000": R14S / "n8_form_of_n64_eps_1over10000", "1over640000": R14S / "n8_form_of_n512_eps_1over640000"}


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


def read_stored(path):
    """保存単位の値（値 = 保存値 × 2^E）を {(i,j,k): (m, e)}、保存値 = m·2^e（m は符号つき整数）で返す。"""
    cells = {}
    with open(path, "r", encoding="ascii") as f:
        for line in f:
            if line[0] == "#" or line[0].isalpha():
                continue
            p = line.split()
            tok = p[3]
            neg = tok[0] == "-"
            mant, _, e16 = (tok[1:] if neg else tok).partition("@")
            hx = mant[2:]
            m = int(hx, 16)
            if m:
                cells[(int(p[0]), int(p[1]), int(p[2]))] = (-m if neg else m, 4 * int(e16) + int(p[4]) - 4 * len(hx))
    return cells


def background_scales(path):
    """いちばん大きいマスの絶対値（厳密な有理数）と R/8（R_BITS ビットに丸めた有理数）。どちらも保存単位。"""
    cells = read_stored(path)
    top = lambda me: abs(me[0]).bit_length() + me[1]
    emax = max(top(v) for v in cells.values())
    near = {k: v for k, v in cells.items() if emax - top(v) <= R_CUT}
    big_key = max(near, key=lambda k: abs(Fraction(near[k][0]) * Fraction(2) ** near[k][1]))
    big = abs(Fraction(near[big_key][0]) * Fraction(2) ** near[big_key][1])
    emin = min(e for _, e in near.values())
    s = sum((m << (e - emin)) ** 2 for m, e in near.values())           # Σx² = s·2^(2·emin)
    shift = max(0, 2 * R_BITS - s.bit_length())
    shift += shift & 1
    root = math.isqrt(s << shift)                                       # √(s·2^shift)
    R = Fraction(root) * Fraction(2) ** emin / Fraction(2) ** (shift // 2)
    return {"largest_cell": big_key, "largest_abs": big, "R_over_8": R / 8, "cells_total": len(cells),
            "cells_in_R_sum": len(near), "seed_cell_present": SEED_CELL in cells,
            "seed_cell_bits_below_largest": (emax - top(cells[SEED_CELL])) if SEED_CELL in cells else None}


def load_c(d):
    rows = {}
    with open(d / "trajectory.tsv", encoding="utf-8") as f:
        head = f.readline().rstrip("\n").split("\t")
        ik, inorm = head.index("k_tri"), head.index("norm_log2")
        for line in f:
            q = line.rstrip("\n").split("\t")
            if len(q) >= len(head):
                rows.setdefault(int(q[0]), (int(q[ik]), float(q[inorm])))
    ts = sorted(rows)
    return {t - ts[0]: 2 * (rows[t][0] + rows[t][1] - 3 * rows[t - 1][1]) for t in ts[1:]}


def sanitize_meta(d):
    p = d / "run_meta.json"
    s = p.read_text(encoding="utf-8")
    t = s.replace(str(REPO) + "/", "<repo>/")
    if t != s:
        p.write_text(t, encoding="utf-8")
    return t != s


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    res = {"engine": "bigexp_v0_3_sparse_fullsave/tri_bigexp_sparse_fullsave_engine", "engine_sha256": sha256(ENGINE),
           "prec": PREC, "threads": THREADS, "steps": STEPS, "tau_start": TAU0, "save_steps": SAVE,
           "seed_cell": list(SEED_CELL), "R_bits": R_BITS, "R_cut_bits": R_CUT, "backgrounds": {}, "runs": []}
    note(f"start: engine sha256={res['engine_sha256']}, save steps={len(SAVE)}")
    scales = {}
    for bg, d in BACKGROUNDS.items():
        src = d / "states" / f"state_tau_{TAU0:06d}.tri2"
        sc = background_scales(src)
        scales[bg] = (src, sc)
        res["backgrounds"][bg] = {
            "state_file": str(src.relative_to(HERE)), "sha256": sha256(src), "cells": sc["cells_total"],
            "cells_in_R_sum": sc["cells_in_R_sum"], "largest_cell": list(sc["largest_cell"]),
            "largest_abs_stored_units": float(sc["largest_abs"]), "R_over_8_stored_units": float(sc["R_over_8"]),
            "seed_cell_present": sc["seed_cell_present"],
            "seed_cell_bits_below_largest": (str(sc["seed_cell_bits_below_largest"])
                                             if sc["seed_cell_bits_below_largest"] is not None else None)}
        note(f"background {bg}: cells={sc['cells_total']} largest={sc['largest_cell']} "
             f"|largest|={float(sc['largest_abs']):.12f} R/8={float(sc['R_over_8']):.12f} (stored units)")
    seed_rows = ["run\tbackground\teps\tscale\tsign\tseed_value_stored_units_float\tseed_over_largest_cell\tseed_rational"]
    for bg, (src, sc) in scales.items():
        for en, eps in EPS.items():
            for scale in SCALES:
                for sn, sg in SIGNS.items():
                    name = f"bg_{bg}__eps_{en}__{scale}__{sn}"
                    factor = {"unit": Fraction(1), "maxcell": sc["largest_abs"], "R": sc["R_over_8"]}[scale]
                    val = sg * eps * factor
                    val_str = f"{val.numerator}/{val.denominator}"
                    d = OUT / name
                    d.mkdir(parents=True, exist_ok=True)
                    args = [str(ENGINE), "--init-file", str(src), "--seed", f"0,1,0,{val_str}", "--prec", str(PREC),
                            "--steps", str(STEPS), "--threads", str(THREADS),
                            "--save-steps", ",".join(map(str, SAVE)), "--out-dir", str(d)]
                    (d / "run_args.json").write_text(
                        json.dumps([a.replace(str(HERE.parent), "<unified_engine_v2>") for a in args],
                                   ensure_ascii=False, indent=1), encoding="utf-8")
                    t0 = time.time()
                    with open(d / "stdout.txt", "w") as so, open(d / "stderr.txt", "w") as se:
                        rc = subprocess.run(args, stdout=so, stderr=se).returncode
                    el = round(time.time() - t0, 1)
                    if rc != 0:
                        note(f"{name}: rc={rc}")
                        raise SystemExit(f"engine failed for {name}")
                    ratio = float(abs(val) / sc["largest_abs"])
                    item = {"name": name, "background": bg, "eps": en, "scale": scale, "sign": sn,
                            "seed_value_stored_units": float(val), "seed_over_largest_cell": ratio,
                            "elapsed_sec": el,
                            "states_saved": len(list((d / "states").glob("state_tau_*.tri2"))),
                            "trajectory_rows": sum(1 for _ in open(d / "trajectory.tsv")) - 1,
                            "run_meta_path_replaced": sanitize_meta(d)}
                    if bg == "noseed" and scale == "maxcell" and sn == "plus":
                        c_new, c_old = load_c(d), load_c(CONTROL[en])
                        diffs = {t: abs(c_new[t] - c_old[t]) for t in c_new if t in c_old}
                        first_big = next((t for t in sorted(diffs) if diffs[t] > 1e-9), None)
                        item["control_vs_20261214_run"] = {
                            "reference": CONTROL[en].name, "steps_compared": len(diffs),
                            "max_abs_diff_c_steps_1_to_40": max(diffs[t] for t in range(1, 41)),
                            "max_abs_diff_c_all_steps": max(diffs.values()),
                            "first_step_with_diff_above_1e-9": first_big}
                        note(f"{name}: control {item['control_vs_20261214_run']}")
                    res["runs"].append(item)
                    seed_rows.append(f"{name}\t{bg}\t{en}\t{scale}\t{sn}\t{float(val):.17e}\t{ratio:.17e}\t{val_str}")
                    note(f"{name}: rc=0 elapsed={el}s states={item['states_saved']} rows={item['trajectory_rows']}")
                    (OUT / "summary.json").write_text(json.dumps(res, ensure_ascii=False, indent=1), encoding="utf-8")
    (OUT / "seed_values.tsv").write_text("\n".join(seed_rows) + "\n", encoding="utf-8")
    note(f"all done: {len(res['runs'])} runs")


if __name__ == "__main__":
    main()
