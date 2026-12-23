#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""位相の軸が直角の粒 2 つを、正式なエンジン v0_7 で走らせる。正規化なし、粒の外の乱れなし、1,000 歩、12,288 ビット、全部の歩を保存。2026-12-24
粒の置き方は run_1_control_two_pairs_…py と同じ（N = 12、同じ 2 つの位置、板 0..3 と 4..7、行きの単位 1, i、帰りの単位 j, k、強さは同じ）。違うのは次の 2 点。
  帰りの塊の位相: 1 つ目 3/5 + 4/5 i、2 つ目 5/13 + 12/13 j（前は 2 つとも軸 i）
  差: 2 つ目の行きの塊の四元数を z_2 = 1 + 2^-52 k にする（行きの板 2 枚とも）
初期値は analysis_how_many_pairs_…py の axis_90deg、2p52 と同じ値。乱数なし。粒の外の席は全部、厳密に 0。
走らせる前の予想（1 歩の厳密な式の繰り返しから）: 49 歩で 2 つの行きの塊が 1° 以上離れ、171..269 歩で 90° に休み、そのあとまた動き出す。
確認: 0・1 歩目を、定義どおりの和（倍精度）と比べる。
出力: runs/two_pairs_perpendicular_axes_every_step_20261224/none__difference_2p52/、init_difference_2p52.tri2
"""
import hashlib, importlib, json, subprocess
from fractions import Fraction as Q
import mpmath as mp
import numpy as np
R3 = importlib.import_module("run_3_controls_of_the_one_pair_phase_zero_all_units_one_two_pairs_on_other_plates_none_2p14_6000_steps_12288_bit_20261223"); R6 = R3.R6; H = R6.HERE; ROOT = next(p for p in H.parents if (p / ".git").exists())
OUT = H / "runs/two_pairs_perpendicular_axes_every_step_20261224"; PREC, STEPS, N, E, CASE = 12288, 1000, 12, 52, "difference_2p52"
Z = [[Q(1), Q(0), Q(0), Q(0)], [Q(1), Q(0), Q(0), Q(1, 2 ** E)]]; W = [[Q(3, 5), Q(4, 5), Q(0), Q(0)], [Q(5, 13), Q(0), Q(12, 13), Q(0)]]; sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()


def cells():
    """{(i, j, k): 分数}。板 4m + p の塊の成分 (r, c) = 単位 e_p × 単位 e_c × z_m（帰りは w_m）の e_r の係数"""
    T = {}
    for m in range(2):
        for p in range(4):
            for c in range(4):
                for r, v in enumerate(R6.qmul(R6.U[p], R6.qmul(R6.U[c], Z[m] if p < 2 else W[m]))):
                    if v:
                        T[(r, 4 * m + p, 4 + c) if p < 2 else (4 + r, 4 * m + p, c)] = Q(v)
    return T


def main():
    d = OUT / f"none__{CASE}"; p = OUT / f"init_{CASE}.tri2"; assert not (d / "done.json").exists(), "already done"; d.mkdir(parents=True, exist_ok=True); R6.PREC = PREC; mp.mp.prec = PREC + 128; P = cells(); assert sum(v * v for v in P.values()) == 32 + 8 * Q(1, 4 ** E)
    T = {q: mp.mpf(v.numerator) / v.denominator for q, v in P.items()}; L = [f"{i} {j} {k} {R6.hexa(v)}" for (i, j, k), v in sorted(T.items())]
    p.write_text("\n".join(["# TRI_BIGEXP_STATE_V1", "# MANTISSA_FULL_LIMBS 1", f"N {N}", f"PREC_BITS {PREC}", "TAU 0", "E_DEC 0", f"NZ {len(L)}", "FORMAT BIGEXP_HEX"] + L) + "\n", encoding="ascii"); D = np.zeros((N,) * 3)
    for q, v in T.items():
        D[q] = float(v)
    r = subprocess.run([str(R6.EXE), "--normalize", "none", "--prec", str(PREC), "--steps", str(STEPS), "--save-steps", ",".join(map(str, range(STEPS + 1))), "--threads", "8", "--init-file", str(p.relative_to(ROOT)), "--out-dir", str(d.relative_to(ROOT))], capture_output=True, text=True, cwd=ROOT); assert r.returncode == 0, r.stderr[-500:]
    e = R3.first_step_check(d, D); assert max(e) < 1e-13, e; q = json.loads((d / "run_meta.json").read_text()); S = sorted((d / "states").glob("*.tri2")); assert len(S) == STEPS + 1 and q["final_tau"] == STEPS
    (d / "states_sha256.tsv").write_text("file\tsha256\n" + "".join(f"{s.name}\t{sha(s)}\n" for s in S))
    rec = dict(normalize="none", case=CASE, disturbance_outside="none", N=N, prec=q["prec_bits_requested"], steps=STEPS, final_tau=q["final_tau"], stopped=q["stopped_reason"], saved=len(S), check_step_0=e[0], check_step_1=e[1], sec=q["elapsed_sec"], init_sha256=sha(p), engine_source_sha256=sha(R6.EXE.with_suffix(".cpp")), engine_sha256=sha(R6.EXE)); (d / "done.json").write_text(json.dumps(rec, indent=1) + "\n"); print(json.dumps(rec, indent=1))


if __name__ == "__main__":
    main()
