#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""粒 1 つ（位相が動き続け、形が残る）の対照 3 本。正式なエンジン v0_7、正規化なし、粒の外の乱れ 2^-14、6,000 歩、12,288 ビット。2026-12-23
もとの粒は run_6_one_pair_…py と同じ（N = 12、位置 0, 1 に粒、位置 2 は空き。マスの値は有理数）。違うのは次の 1 点ずつ。
  phase0   : 帰りの塊に位相を付けない（cos = 1, sin = 0）。板の単位は 1, i | j, k
  units1   : 板 4 枚とも単位 1（1, 1 | 1, 1）。位相は 3/5 + 4/5 R のまま
  two_pairs: 同じ 2 つの位置に粒 2 つ。板 0..3 と板 4..7（どちらも単位 1, i | j, k）。強さは同じ。位相は 3/5 + 4/5 R と 5/13 + 12/13 R（12/22 午後の 10.4 節 C の axes i,i と同じ）
乱れ: 粒の塊の外に 2^-14 × 4 × cos(√2 n)。n は (板, i, k) の通し番号。使う板は、粒の板と空の板 1 枚（phase0・units1 は 0..4 の 720 マス、two_pairs は 0..8 の 1,296 マス）。
  1 マスあたりの強さは、もとの粒の走行と同じ（粒 1 つの大きさ 4 が基準）。乱数なし。
保存: 0..100、50 歩ごとの 2 歩（t, t+1）、最後の 100 歩（空き容量のため、もとの走行の 10 歩ごとより減らした）。
確認: 0 歩目と 1 歩目の保存した状態を、倍精度の独立な Tri（定義どおりの和）と比べる。
出力: runs/one_pair_3_controls_6000_steps_20261223/none__<名前>/、init_<名前>.tri2、summary.tsv
"""
import hashlib, importlib, json, shutil, subprocess
from fractions import Fraction as F
import mpmath as mp
import numpy as np

R6 = importlib.import_module("run_6_one_pair_with_quaternion_units_none_and_triangle_disturbance_outside_0_2p14_2p10_4096_bit_20261222")
RO = importlib.import_module("readout_five_ways_what_is_left_and_is_it_at_rest_20261222")
OUT = R6.HERE / "runs" / "one_pair_3_controls_6000_steps_20261223"; PREC, STEPS, N, E = 12288, 6000, 12, -14
A, B, NO = (F(3, 5), F(4, 5)), (F(5, 13), F(12, 13)), (F(1), F(0))
CASES = {"phase0": [((0, 1, 2, 3), NO)], "units1": [((0, 0, 0, 0), A)], "two_pairs": [((0, 1, 2, 3), A), ((0, 1, 2, 3), B)]}   # 粒ごとの（板 4 枚の単位、位相）


def cells(case):
    T = {}
    for m, (units, (co, si)) in enumerate(CASES[case]):
        for p, u in enumerate(units):
            for c in range(4):
                v = R6.U[c] if p < 2 else [co * a + si * b for a, b in zip(R6.U[c], R6.qmul(R6.U[c], R6.U[1]))]; w = R6.qmul(R6.U[u], v)
                for r in range(4):
                    if w[r]:
                        T[(r, 4 * m + p, 4 + c) if p < 2 else (4 + r, 4 * m + p, c)] = F(w[r])
    return T


def inside(case, i, j, k):
    return j < 4 * len(CASES[case]) and (i // 4, k // 4) == ((0, 1) if j % 4 < 2 else (1, 0))


def init(case):
    P = cells(case); assert sum(v * v for v in P.values()) == 16 * len(CASES[case]) and all(inside(case, *q) for q in P)
    if case == "phase0":
        assert {k: abs(v) for k, v in P.items()} == {k: 1 for k in P}
    T = {q: mp.mpf(v.numerator) / v.denominator for q, v in P.items()}; a, r2 = mp.ldexp(mp.mpf(4), E), mp.sqrt(2)
    for n in range(144 * (4 * len(CASES[case]) + 1)):
        q = (n // 12 % 12, n // 144, n % 12)
        if not inside(case, *q):
            T[q] = a * mp.cos(r2 * n)
    L = [f"{i} {j} {k} {R6.hexa(v)}" for (i, j, k), v in sorted(T.items())]; p = OUT / f"init_{case}.tri2"
    p.write_text("\n".join(["# TRI_BIGEXP_STATE_V1", "# MANTISSA_FULL_LIMBS 1", f"N {N}", f"PREC_BITS {PREC}", "TAU 0", "E_DEC 0", f"NZ {len(L)}", "FORMAT BIGEXP_HEX"] + L) + "\n", encoding="ascii")
    D = np.zeros((N,) * 3)
    for q, v in T.items():
        D[q] = float(v)
    return p, D


def first_step_check(d, D):
    """保存した 0, 1 歩目と、定義どおりの和との差（大きさ 1 にそろえて比べた最大）"""
    X = np.einsum("ipq,qjr,rpk->ijk", D, D, D, optimize=True); out = []
    for t, Y in ((0, D), (1, X)):
        n, I, s, L, _, _ = RO.load(d / "states" / f"state_tau_{t:06d}.tri2"); T = RO.arr(n, I, s, L); out.append(float(np.abs(T / np.linalg.norm(T) - Y / np.linalg.norm(Y)).max()))
    return out


def main():
    OUT.mkdir(parents=True, exist_ok=True); R6.PREC = PREC; mp.mp.prec = PREC + 128; R = []
    save = sorted(set(range(101)) | {t + d for t in range(100, STEPS, 50) for d in (0, 1)} | set(range(STEPS - 100, STEPS + 1)))
    for c in CASES:
        d = OUT / f"none__{c}"; f = d / "done.json"
        if not f.exists():
            assert shutil.disk_usage(OUT).free > 4e9, "less than 4 GB free"
            p, D = init(c); d.mkdir(exist_ok=True)
            cmd = lambda o, steps, sv: subprocess.run([str(R6.EXE), "--normalize", "none", "--prec", str(PREC), "--steps", str(steps), "--save-steps", sv, "--threads", "8", "--init-file", str(p), "--out-dir", str(o)], capture_output=True, text=True)
            chk = OUT / f"check_first_step__{c}"; r = cmd(chk, 1, "0,1"); assert r.returncode == 0, r.stderr[-500:]
            e = first_step_check(chk, D); print(c, "first step against the definition:", e, flush=True); assert max(e) < 1e-13
            r = cmd(d, STEPS, ",".join(map(str, save))); assert r.returncode == 0, r.stderr[-500:]
            q = json.loads((d / "run_meta.json").read_text())
            rec = dict(normalize="none", case=c, disturbance="2p14", N=N, prec=q["prec_bits_requested"], steps=STEPS, final_tau=q["final_tau"], stopped=q["stopped_reason"], saved=len(list((d / "states").glob("*.tri2"))), check_step_0=e[0], check_step_1=e[1], sec=q["elapsed_sec"], init_sha256=hashlib.sha256(p.read_bytes()).hexdigest(), engine_sha256=hashlib.sha256(R6.EXE.with_suffix(".cpp").read_bytes()).hexdigest())
            f.write_text(json.dumps(rec, indent=1)); print(rec, flush=True)
        R.append(json.loads(f.read_text()))
    (OUT / "summary.tsv").write_text("\t".join(R[0]) + "\n" + "\n".join("\t".join(map(str, r.values())) for r in R) + "\n"); print("ALL DONE", len(R))


if __name__ == "__main__":
    main()
