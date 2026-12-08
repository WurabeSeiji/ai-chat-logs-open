#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""11/30 総括 §2.3 の「真空固定半径 R0 = 1.592072」を、元の定義のまま（1 つの対で読む）と、
SU(3) で不変な形（3 つの色の対の和）に定義し直した形の両方で、保存済みの状態から計算する（2026-12-08、訂正台帳の検算 1）。

■ 元の定義（11/30 総括 §2.3 式 (2)、読出しのコードは 11/27 フォルダの tri_loop_sr_and_coord_audit_v3.py の
  extract_q_from_64d、v2.0 の再計算は bigexp_v0_1/run_and_analyze_deferred_B_extra.py の B4）
  状態 U（64×64×64、i = 8A + a：外側 A、内側 a）について、外側の真ん中の添字 C = 0..7 ごとに
      blk_C[a, c] = Σ_{A,B} O8[A, C, B] · U[8A + a, 8C + 0, 8B + c]     （内側の真ん中の添字は e0）
  を作り、内側の対 (p, p') = (4, 5) の 2×2 区画から
      c0_C = (blk[p,p] + blk[p',p']) / 2,   cJ_C = (blk[p',p] − blk[p,p']) / 2,   z_C = c0_C + i cJ_C
  とし、R0² = Σ_C |z_C|²、比 = |Σ_C z_C²| / Σ_C |z_C|²（11/30 は比 1.000000、R0 = 1.592072 と報告）。
  状態の大きさの決め方は 11/30 の本文に書かれていない。v2.0 の B4 は ||U||₂ = 1 に規格化して計算した（256 ビットで 0.0、
  512 ビットで 0.92495）。ここでも ||U||₂ = 1 にそろえる（R0 の値そのものより、対の間・精度の間・歩の間の比べ方を見る）。

■ SU(3) で不変な形（ここで定義する）
  種 (0,1,0) は e1 を選び、状態は e1 を固定する SU(3) で不変（今日の分析 7.1）。ℂ³ = {e2,e3}⊕{e4,e5}⊕{e6,e7} の上で
  SU(3) 不変な 2 階の形は δ（単位）と ω（e1 の左掛けが与える複素構造）だけ。そこで 3 つの対の寄与を、ω の向きを
  e1 の左掛け O8[1, p, p'] の符号にそろえて足す：
      z_C^{SU3} = Σ_{P} ( c0_C^P + i σ_P cJ_C^P ),   σ_P = O8[1, p, p'] / O8[1, 4, 5]
  （{4,5} の対の向きは元の定義と同じ）。R_SU3² = Σ_C |z_C^{SU3}|²、比も同じ形で定義する。
  これは「3 つの対の和」で、1 つの対だけを読む元の定義と違い、丸めがどの対を選んだかによらない量になるはず。

■ 読む状態（読むだけ。新しい走行はしない）
  (1) I1（O8⊗O8 + 種 (0,1,0) = 1/10000、論文 1 の背景の生成そのもの）
      bigexp_v0_1/runs/n64_control_bigexp_500/I1_prec256・I1_prec512 の全保存歩（τ = 0〜500）。
      2 精度が一致する範囲は τ ≤ 150（今日の分析 4 節、訂正済み）。τ ≥ 200 は範囲の外として別に示す。
  (2) 論文 1 の背景 H（系列 1B の init_eps000.tri2、I1_prec512 の τ = 400 から取り出した 512 マスの状態）
  (3) v2.0 B4 の析出状態（初期値 O8⊗O8/64 + 1e-4·e(0,1,0)、τ = 200、256 と 512 ビット）
出力：同じフォルダの check_R0_su3_invariant_20261208_output.txt（標準出力）と check_R0_su3_invariant_20261208.json
"""
import json
import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import tri_state_reader_20261208 as rd  # noqa: E402

V2 = HERE.parents[2]                      # .../unified_engine_v2
OLD = V2 / "bigexp_v0_1" / "runs"
REF_DIR = V2.parents[1] / "三次元正方配列の積と自己無撞着_20261127"
sys.path.insert(0, str(REF_DIR))
from bm_product_algebra_tables_v0 import make_mult_table  # noqa: E402

O8 = np.array(make_mult_table(8), dtype=np.float64)
PAIRS = [(2, 3), (4, 5), (6, 7)]
SIGMA = {P: O8[1, P[0], P[1]] / O8[1, 4, 5] for P in PAIRS}


def z_components(U, b_mid=0):
    """各外側 C と各対 P の z_C^P（複素数）を返す。U は ||U||₂ = 1 に規格化済みの 64^3 配列。"""
    U6 = U.reshape(8, 8, 8, 8, 8, 8)       # (A, a, B, b, C, c)
    z = {P: np.zeros(8, dtype=complex) for P in PAIRS}
    for C in range(8):
        blk = np.einsum("AB,AaBc->ac", O8[:, C, :], U6[:, :, C, b_mid, :, :])
        for (p, q) in PAIRS:
            c0 = 0.5 * (blk[p, p] + blk[q, q])
            cJ = 0.5 * (blk[q, p] - blk[p, q])
            z[(p, q)][C] = c0 + 1j * cJ
    return z


def summarize(z):
    out = {}
    for P in PAIRS:
        zz = z[P]
        s2 = float(np.sum(np.abs(zz) ** 2))
        out[f"R_pair{P[0]}{P[1]}"] = float(np.sqrt(s2))
        out[f"ratio_pair{P[0]}{P[1]}"] = float(abs(np.sum(zz ** 2)) / s2) if s2 > 0 else None
    zs = sum(z[P].real + 1j * SIGMA[P] * z[P].imag for P in PAIRS)
    s2 = float(np.sum(np.abs(zs) ** 2))
    out["R_SU3"] = float(np.sqrt(s2))
    out["ratio_SU3"] = float(abs(np.sum(zs ** 2)) / s2) if s2 > 0 else None
    absz = np.abs(zs)
    out["SU3_absz_min_over_max"] = float(absz.min() / absz.max()) if absz.max() > 0 else None
    # 3 つの対が（σ で向きをそろえて）等しいかどうか：対ごとの z の差の最大 / z の最大
    ref = z[(4, 5)]
    m = max(float(np.max(np.abs(z[P]))) for P in PAIRS)
    dif = 0.0
    for P in PAIRS:
        zp = z[P].real + 1j * SIGMA[P] * z[P].imag
        dif = max(dif, float(np.max(np.abs(zp - ref))))
    out["pair_equality_maxdiff_over_max"] = dif / m if m > 0 else None
    out["arg_sum_z2_SU3_rad"] = float(np.angle(np.sum(zs ** 2))) if s2 > 0 else None
    return out


def analyse(path, label):
    st = rd.load_state(path)
    U = rd.dense(st, 64)
    U = U / np.linalg.norm(U)
    res = {"label": label, "file": str(path), "nz_file": len(st["ent"])}
    res["b_mid_e0"] = summarize(z_components(U, 0))
    res["b_mid_e1"] = summarize(z_components(U, 1))
    return res


def fmt(x, w=11):
    if x is None:
        return "—".rjust(w)
    return f"{x:{w}.7f}"


def main():
    print("σ_P（e1 の左掛けの向き、{4,5} 基準）:", {f"{p}{q}": SIGMA[(p, q)] for (p, q) in PAIRS})
    # 確かめ：I1 の τ=0 の外側 (0,0,0) 区画の内側が積表と一致するか（O8 の規約の確認）
    st0 = rd.load_state(OLD / "n64_control_bigexp_500" / "I1_prec512" / "states" / "state_tau_000000.tri2")
    U0 = rd.dense(st0, 64).reshape(8, 8, 8, 8, 8, 8)
    inner0 = U0[0, :, 0, :, 0, :].copy()
    inner0[0, 1, 0] = 0.0  # 種を除く
    print("確認：τ=0 の外側 (0,0,0) 区画の内側 − 積表 O8 の最大差 =", float(np.max(np.abs(inner0 - O8))))

    results = []
    taus = [0, 1, 2, 10, 36, 45, 50, 60, 70, 75, 100, 150, 200, 300, 400, 500]
    for prec in (256, 512):
        for t in taus:
            p = OLD / "n64_control_bigexp_500" / f"I1_prec{prec}" / "states" / f"state_tau_{t:06d}.tri2"
            r = analyse(p, f"I1_prec{prec}_tau{t}")
            r["prec"] = prec
            r["tau"] = t
            r["within_two_precision_range"] = t <= 150
            results.append(r)
    H = analyse(OLD / "paper1_s3_precision_v2" / "series_1B_strong_coupling" / "init_eps000.tri2", "paper1_H_init_eps000")
    results.append(H)
    for prec in (256, 512):
        p = OLD / "deferred_B_supplement" / f"H_precip_p{prec}" / "states" / "state_tau_000200.tri2"
        results.append(analyse(p, f"v2B4_precip_p{prec}_tau200"))

    hdr = (f"{'状態':<28}{'R{2,3}':>11}{'R{4,5}':>11}{'R{6,7}':>11}{'R_SU3':>11}"
           f"{'比{4,5}':>11}{'比SU3':>11}{'対の差':>11}")
    for key, name in (("b_mid_e0", "内側の真ん中の脚 = e0（元の定義と同じ）"), ("b_mid_e1", "内側の真ん中の脚 = e1（補足）")):
        print()
        print("■", name, "  ||U||₂ = 1 に規格化")
        print(hdr)
        for r in results:
            s = r[key]
            tag = "" if r.get("within_two_precision_range", True) else "  ※2 精度の範囲の外"
            print(f"{r['label']:<28}{fmt(s['R_pair23'])}{fmt(s['R_pair45'])}{fmt(s['R_pair67'])}{fmt(s['R_SU3'])}"
                  f"{fmt(s['ratio_pair45'])}{fmt(s['ratio_SU3'])}"
                  f"{(('%11.2e' % s['pair_equality_maxdiff_over_max']) if s['pair_equality_maxdiff_over_max'] is not None else '—'.rjust(11))}{tag}")

    # 2 精度の比べ：同じ歩の R_SU3 の 256 と 512 の差
    print()
    print("■ 2 精度の比べ（内側の真ん中 = e0）：|R_SU3(256) − R_SU3(512)|、|比SU3(256) − 比SU3(512)|、R_SU3 の |z_C| の最小/最大")
    by = {(r.get("prec"), r.get("tau")): r for r in results if "tau" in r}
    for t in taus:
        a = by[(256, t)]["b_mid_e0"]
        b = by[(512, t)]["b_mid_e0"]
        dr = abs(a["R_SU3"] - b["R_SU3"])
        dq = abs((a["ratio_SU3"] or 0) - (b["ratio_SU3"] or 0))
        tag = "" if t <= 150 else "  ※範囲の外"
        print(f"τ={t:4d}  R_SU3 = {b['R_SU3']:.9f}（512）  差 {dr:.2e}   比SU3 = {b['ratio_SU3']:.9f}  差 {dq:.2e}"
              f"   |z|最小/最大(512) = {b['SU3_absz_min_over_max']:.6f}{tag}")

    out = HERE / "check_R0_su3_invariant_20261208.json"
    out.write_text(json.dumps({"sigma": {f"{p}{q}": SIGMA[(p, q)] for (p, q) in PAIRS}, "results": results},
                              ensure_ascii=False, indent=1), encoding="utf-8")
    print()
    print("保存：", out.name)


if __name__ == "__main__":
    main()
