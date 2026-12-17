#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""対照：エンジン v0_5（毎歩の種を「出発点で 0 のマス」だけに足す選択肢を足した版）の確認。N = 8、512 ビット。2026-12-17

v0_5 の変更点: --seed-all-only-cells-zero-at-start（--seed-all-every-step と一緒に使う）。
  Tri の計算部分・和の順序・切り捨ては v0_4 のまま（差分は diff_v0_4_to_v0_5.txt）。
確かめること:
  A. 選択肢を付けないとき、v0_5 は v0_4 と同じ結果を出す。
     表（--init O8）から 毎歩 ＋ε・交互・−ε、ε = 1/10000、400 歩。軌跡（trajectory.tsv、seed_every_step.tsv）の全行が文字列で一致し、
     保存した状態ファイルがバイト単位で一致すること。
  B. 選択肢を付けたとき、最初の STEPS_EXACT 歩が、有理数（Python の Fraction）の厳密計算と一致する。
     厳密計算: 保存値 x(0) を状態ファイルから読み、表で 0 の 448 マスだけに σε を足し、Tri を有理数で計算し、
     エンジンが引いた 2 のべき k_tri（軌跡から読む）を引く。これを毎歩繰り返す（毎歩の状態は厳密計算の側で更新する）。
     エンジンの状態（切り捨てあり）との差を 2 通りに測る。(1) マスごとの相対差の最大、(2) いちばん大きいマスに対する差の最大。
     判定は (2) が 2^-500 より小さいこと、0 でないマスの集合が同じであること。符号 3 通り × ε 3 通り。
     同じ厳密計算を、v0_4 の「全 512 マスに足す」走行にも当てる（B0）。v0_5 の差が v0_4 の差と同じ桁であることを見る。
  判定を変えた記録（12/17）: 最初は (1) が 2^-500 より小さいことを判定にして走らせ、(1) は 2^-499.2（ε = 1/10000）、2^-493.4（1/640000）、
     2^-487.7（1/40960000）で、判定を通らなかった。ε を 64 倍薄くするごとに 6 ビットずつ大きくなる。小さいマス（種の 1 乗・2 乗・3 乗の桁）の
     相対差が、大きい項との足し算の切り捨てで決まるためで、式の誤りなら差は 1 の桁になる。そこで、切り捨ての大きさを測る量として (2) を判定に使い、
     (1) は記録に残す。あわせて v0_4 自身の同じ量（B0）を並べて、v0_5 が v0_4 と同じ桁であることを確かめる形にした。
  C. 選択肢を付けたとき、種を足した後の 0 でないマスの数（seed_every_step.tsv の nz_after_seed）が 1 歩目に 512 であること、
     run_meta.json の seed_all_cells_that_receive_the_seed が 448 であること。
判定: A・B・C が全部通ったときだけ summary.json の all_ok を true にする。走行スクリプトは all_ok が true のときだけ動く。
使い方: （先に make）  python3 このファイル
出力: runs/check_n8_v0_5_20261217/（summary.json、summary.txt、走行ごとのフォルダ）
"""
import filecmp
import hashlib
import json
import pathlib
import subprocess
import sys
from fractions import Fraction

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "bigexp_v0_1"))
import tri_bigexp_io as tbio  # noqa: E402

V04 = HERE.parent / "bigexp_v0_4_sparse_seed_every_step" / "tri_bigexp_sparse_seed_every_step_engine"
V05 = HERE / "tri_bigexp_sparse_seed_every_step_on_chosen_cells_engine"
OUT = HERE / "runs" / "check_n8_v0_5_20261217"
PREC, THREADS, N = 512, 2, 8
STEPS_A, STEPS_EXACT = 400, 4
SAVE_A = "0,1,2,10,20,50,100,200,300,400"
EPS = {"1over10000": Fraction(1, 10000), "1over640000": Fraction(1, 640000), "1over40960000": Fraction(1, 40960000)}
SIGNS = ("plus", "minus", "alternating")


def sha256(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def run(engine, d, extra, steps, save):
    d.mkdir(parents=True, exist_ok=True)
    full = [str(engine), "--init", "O8"] + extra + ["--steps", str(steps), "--save-steps", save,
                                                     "--prec", str(PREC), "--threads", str(THREADS), "--out-dir", str(d)]
    r = subprocess.run(full, capture_output=True, text=True)
    (d / "stdout.txt").write_text(r.stdout[-4000:], encoding="utf-8")
    mp = d / "run_meta.json"
    if mp.exists():
        mp.write_text(mp.read_text(encoding="utf-8").replace(str(HERE.parent), "<unified_engine_v2>"), encoding="utf-8")
    assert r.returncode == 0, r.stderr[-2000:]


def frac_state(path):
    st = tbio.load_bigexp_state_mpmath(str(path), prec_bits=1200)
    out = {}
    for idx, (m, e) in st["entries"].items():
        sign, man, exp, _bc = m._mpf_
        v = Fraction(int(man)) * (Fraction(2) ** int(exp)) * (Fraction(2) ** int(e))
        if v != 0:
            out[idx] = -v if sign else v
    return out


def tri_exact(x):
    """Tri(T)_ijk = Σ_pqr T_ipq T_qjr T_rpk。有理数。"""
    rows = {}
    for (a, b, c), v in x.items():
        rows.setdefault(a, []).append((b, c, v))
    out = {}
    for i in rows:
        for (p, q, v1) in rows[i]:
            for (j, r, v2) in rows.get(q, ()):
                v12 = v1 * v2
                for (p2, k, v3) in rows.get(r, ()):
                    if p2 == p:
                        out[(i, j, k)] = out.get((i, j, k), 0) + v12 * v3
    return {idx: v for idx, v in out.items() if v != 0}


def check_A():
    res = []
    for sign in SIGNS:
        extra = ["--seed-all-every-step", "1/10000", "--seed-all-sign", sign]
        d4, d5 = OUT / f"A_v0_4__{sign}", OUT / f"A_v0_5_without_the_option__{sign}"
        run(V04, d4, extra, STEPS_A, SAVE_A)
        run(V05, d5, extra, STEPS_A, SAVE_A)
        same_traj = all((d4 / f).read_text() == (d5 / f).read_text() for f in ("trajectory.tsv", "seed_every_step.tsv"))
        files = sorted(p.name for p in (d4 / "states").iterdir())
        same_states = sum(filecmp.cmp(d4 / "states" / f, d5 / "states" / f, shallow=False) for f in files)
        res.append({"sign": sign, "trajectories_identical": same_traj, "state_files_identical": same_states,
                    "state_files": len(files), "ok": same_traj and same_states == len(files)})
    return res


def check_B_C(with_option=True):
    res = []
    for sign in SIGNS:
        for en, eps in EPS.items():
            d = OUT / (f"B_v0_5_with_the_option__{sign}__eps_{en}" if with_option else f"B0_v0_4_all_cells__{sign}__eps_{en}")
            extra = ["--seed-all-every-step", f"{eps.numerator}/{eps.denominator}", "--seed-all-sign", sign] + \
                (["--seed-all-only-cells-zero-at-start"] if with_option else [])
            run(V05 if with_option else V04, d, extra, STEPS_EXACT, ",".join(map(str, range(STEPS_EXACT + 1))))
            traj = [l.split("\t") for l in (d / "trajectory.tsv").read_text().splitlines()[1:]]
            k = {int(r[0]): int(r[1]) for r in traj}
            seedrows = [l.split("\t") for l in (d / "seed_every_step.tsv").read_text().splitlines()[1:]]
            meta = json.loads((d / "run_meta.json").read_text())
            x = frac_state(d / "states" / "state_tau_000000.tri2")
            zero_cells = [(i, j, kk) for i in range(N) for j in range(N) for kk in range(N) if (i, j, kk) not in x]
            n_zero = len(zero_cells)
            if not with_option:
                zero_cells = [(i, j, kk) for i in range(N) for j in range(N) for kk in range(N)]   # the seed goes to every cell
            worst, worst_abs, same_support = Fraction(0), Fraction(0), True
            for tau in range(1, STEPS_EXACT + 1):
                s = tau - 1
                sg = 1 if sign == "plus" else -1 if sign == "minus" else (1 if s % 2 == 0 else -1)
                assert int(seedrows[s][1]) == sg
                xp = dict(x)
                for idx in zero_cells:
                    v = xp.get(idx, 0) + sg * eps
                    if v != 0:
                        xp[idx] = v
                    else:
                        xp.pop(idx, None)
                t = tri_exact(xp)
                x = {idx: v / (Fraction(2) ** k[tau]) for idx, v in t.items()}
                eng = frac_state(d / "states" / f"state_tau_{tau:06d}.tri2")
                if set(eng) != set(x):
                    same_support = False
                big = max(abs(v) for v in x.values())
                for idx in set(eng) & set(x):
                    worst = max(worst, abs(eng[idx] - x[idx]) / abs(x[idx]))
                    worst_abs = max(worst_abs, abs(eng[idx] - x[idx]) / big)
            import math
            lg = lambda w: float("-inf") if w == 0 else math.log2(w.numerator) - math.log2(w.denominator)
            wl, wa = lg(worst), lg(worst_abs)
            c_ok = int(seedrows[0][2]) == 512 and (not with_option or (
                meta.get("seed_all_cells_that_receive_the_seed") == 448 and meta.get("seed_all_only_cells_zero_at_start") is True))
            res.append({"sign": sign, "eps": en, "steps_compared": STEPS_EXACT, "zero_cells_at_start": n_zero,
                        "log2_of_largest_difference_relative_to_the_largest_cell": wa,
                        "same_set_of_nonzero_cells": same_support, "log2_of_largest_relative_difference": wl,
                        "nz_after_first_seed": int(seedrows[0][2]),
                        "cells_that_receive_the_seed": meta.get("seed_all_cells_that_receive_the_seed"),
                        "ok": same_support and wa < -500 and c_ok and n_zero == 448})
    return res


def main():
    assert V04.exists() and V05.exists(), "build the engines first (make)"
    OUT.mkdir(parents=True, exist_ok=True)
    a = check_A()
    b = check_B_C(True)
    b0 = check_B_C(False)
    summ = {"v0_4_engine_sha256": sha256(V04), "v0_5_engine_sha256": sha256(V05),
            "v0_5_source_sha256": sha256(HERE / (V05.name + ".cpp")), "prec": PREC,
            "A_without_the_option_same_as_v0_4": a, "B_C_with_the_option_against_exact_rational": b,
            "B0_v0_4_all_cells_against_exact_rational": b0,
            "all_ok": all(r["ok"] for r in a) and all(r["ok"] for r in b) and all(r["ok"] for r in b0)
            and all(abs(x["log2_of_largest_relative_difference"] - y["log2_of_largest_relative_difference"]) < 8 for x, y in zip(b, b0))}
    (OUT / "summary.json").write_text(json.dumps(summ, ensure_ascii=False, indent=1), encoding="utf-8")
    lines = [f"v0_5 の確認（N = 8、{PREC} ビット）  all_ok = {summ['all_ok']}"]
    for r in a:
        lines.append(f"A {r['sign']}: 軌跡が一致 {r['trajectories_identical']}、状態ファイル {r['state_files_identical']}/{r['state_files']}")
    for tag, rr in (("B（v0_5、448 マスだけ）", b), ("B0（v0_4、全 512 マス）", b0)):
      for r in rr:
        lines.append(f"{tag} {r['sign']} {r['eps']}: {r['steps_compared']} 歩、0 でないマスの集合が同じ {r['same_set_of_nonzero_cells']}、"
                     f"いちばん大きいマスに対する差の最大の log2 = {r['log2_of_largest_difference_relative_to_the_largest_cell']:.1f}、"
                     f"マスごとの相対差の最大の log2 = {r['log2_of_largest_relative_difference']:.1f}、種を足した後の nz = {r['nz_after_first_seed']}、"
                     f"種を受けるマス = {r['cells_that_receive_the_seed']}")
    (OUT / "summary.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
