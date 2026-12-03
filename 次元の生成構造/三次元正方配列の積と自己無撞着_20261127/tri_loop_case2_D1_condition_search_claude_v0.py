#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Case 2 の保存済み 6 状態の中から、D1〜D4 の初期値の条件に当たる組み合わせを探す（Claude Code 版 v0）。

考え方
- D1〜D4 は、背景 H に「向き w（外側 8 成分）× 位相 θ（内側 4-5 の面の回転）」の形の粒子を、
  枠 J の別の席（内側 b = 2, 3）に外から足していた。
- ここでは何も足さない。保存済みの状態の中に、同じ形のものがどの席にどう入っているかを、
  D1 の読出しそのもので調べ、D1 の場合分けのどれに当たるかを全部の組み合わせで並べる。
    Case 0 型：向きが無い（完全等方）
    Case 1 型：1 軸だけ（同軸、1+1 次元に退化）
    Case 2 型：3 軸に閉じる（W = 0）
    Case 3 型：3 軸の外にも成分がある（W ≠ 0）
    Case 4 型：実部と虚部の比（t と x の比）

読出し（D1 と同じ形。D1 の関数を無改変で取り込んで使う）
- 席 b（枠 J の内側の添字）ごとに、枠 I・K の内側 2 × 2（p, q）から複素数を取り出す：
      z_b[A, C, B] = (U[A,p;C,b;B,p] + U[A,q;C,b;B,q])/2 + i (U[A,q;C,b;B,p] − U[A,p;C,b;B,q])/2
  関係行列 M_b[C, D] = (1/8) Σ_{A,B} O8[A, D, B] z_b[A, C, B]。
  D1 の extract_relation_matrices は b = 0（背景）と b = 2（粒子）に固定されている。
  ここでは b を 0..7 の全部で回す。b = 0, 2 で D1 の関数と一致することを毎回検算する。
- p, q は枠 I・K で生きている内側の添字からデータで決める（プログラムに書き込まない）。
- 枠（3 軸）は D1 の build_relational_frame_from_M、読出しは D1 の readout_in_frame をそのまま使う。

D1 の読出しが捨てているものも出す（捨てたものを黙って落とさない）
- 2 × 2 のうち複素数に入らない部分（異方的な部分）：
      zs_b = (U[p,p] − U[q,q])/2 + i (U[p,q] + U[q,p])/2
- z_b のうち、積表 O8 への射影 M_b に入らない部分。取り込めた割合 8 Σ|M|^2 / Σ|z|^2 を出す。

組み合わせ
- 生きている席の全ての順序対 (b, b')：b を背景、b' を粒子として D1 の読出しを当てる。
- 対ごとに、振幅の比 ‖M_b'‖/‖M_b‖、位相差 arg Tr(M_b' M_b^†)（D2 の G2 不変な時計の差）、
  軸どうしの関係（1 本目の軸の内積、3 軸の空間どうしの主角の余弦）を出す。

守ること
- 状態は読むだけ。Tri は呼ばない。種・乱数・摂動・粒子の追加は無い。
- 判定のしきい値は D1 の関数の中のもの（tol = 1e-12 など）をそのまま使う。
  しきい値で結果が変わりうるので、固有値 7 個を全部出力する。

入力 : results/tri_loop_n64_tau10000_case2_exact_states.npz
出力 : results/tri_loop_case2_D1_condition_search_claude_v0.txt、同 .json
"""

import hashlib
import json
import os
import time

import numpy as np

from bm_product_algebra_tables_v0 import make_mult_table
from tri_loop_D1_relational_axes_readout_v0 import (
    extract_relation_matrices,
    build_relational_frame_from_M,
    readout_in_frame,
)

NPZ_PATH = "results/tri_loop_n64_tau10000_case2_exact_states.npz"
OUT_TXT = "results/tri_loop_case2_D1_condition_search_claude_v0.txt"
OUT_JSON = "results/tri_loop_case2_D1_condition_search_claude_v0.json"

SNAPSHOTS = [
    ("S0", 0, "U_tau0"),
    ("S1", 100, "U_tau100"),
    ("S2", 1000, "U_tau1000"),
    ("S3", 5000, "U_tau5000"),
    ("S4", 6541, "U_tau6541"),
    ("S5", 10000, "U_tau10000"),
]
SEAT_ALIVE_THR = 1e-24
W_ZERO_THR = 1e-9


def inner_alive(U, slot):
    M = np.moveaxis(U, slot, 0).reshape(64, 4096)
    w = np.sum(M * M, axis=1).reshape(8, 8).sum(axis=0)
    return [int(a) for a in np.where(w > 1e-12)[0]], [float(x) for x in w]


def seat_matrices(U6, O8, b, p, q):
    z = 0.5 * (U6[:, p, :, b, :, p] + U6[:, q, :, b, :, q]) + 1j * 0.5 * (U6[:, q, :, b, :, p] - U6[:, p, :, b, :, q])
    zs = 0.5 * (U6[:, p, :, b, :, p] - U6[:, q, :, b, :, q]) + 1j * 0.5 * (U6[:, p, :, b, :, q] + U6[:, q, :, b, :, p])
    M = np.einsum("ADB,ACB->CD", O8, z) / 8.0
    return z, zs, M


def case_type(fr, rd):
    if fr["rank"] == 0:
        return "Case 0 型（向きなし）"
    if fr["rank"] == 1:
        return "Case 1 型（1 軸）"
    if rd["W2_frac"] < W_ZERO_THR:
        return "Case 2 型（3 軸に閉じる、W = 0）"
    return "Case 3 型（3 軸の外に成分、W ≠ 0）"


def frame_basis(fr):
    if fr["rank"] == 1:
        return fr["e1"].reshape(7, 1)
    if fr["rank"] == 3:
        return np.stack([fr["e1"], fr["e2"], fr["e3"]], axis=1)
    return None


def main():
    t0 = time.time()
    os.makedirs("results", exist_ok=True)
    with open(NPZ_PATH, "rb") as f:
        sha_before = hashlib.sha256(f.read()).hexdigest()
    data = np.load(NPZ_PATH)
    O8 = np.array(make_mult_table(8), dtype=np.float64)

    lines = []

    def log(s=""):
        print(s, flush=True)
        lines.append(s)

    def vec(v, f="{:.6e}"):
        return " ".join(f.format(float(x)) for x in v)

    log("=" * 100)
    log("Case 2 保存済み 6 状態の中から D1〜D4 の初期値の条件に当たる組み合わせを探す（Claude Code 版 v0）")
    log(f"入力: {NPZ_PATH}")
    log(f"入力の SHA-256: {sha_before}")
    log("何も足していない。Tri は呼んでいない。D1 の枠と読出しの関数を無改変で使っている。")
    log("=" * 100)

    result = {"input": NPZ_PATH, "input_sha256": sha_before, "snapshots": {}}

    for snap_id, tau, key in SNAPSHOTS:
        U = data[key]
        U.setflags(write=False)
        log("")
        log("#" * 100)
        log(f"[{snap_id}] 保存キー {key}（更新回数 τ = {tau}）")
        log("#" * 100)
        ai, _ = inner_alive(U, 0)
        aj, wj = inner_alive(U, 1)
        ak, _ = inner_alive(U, 2)
        log(f"  生きている内側の添字: 枠 I {ai}、枠 J {aj}、枠 K {ak}")
        snap = {"tau": tau, "inner_alive": {"I": ai, "J": aj, "K": ak}, "seats": {}, "pairs": []}
        if ai != ak or len(ai) != 2:
            log("  枠 I と K の内側が同じ 2 個ではないので、D1 の形の読出しは行わない。")
            result["snapshots"][snap_id] = snap
            continue
        p, q = ai
        U6 = U.reshape(8, 8, 8, 8, 8, 8)

        # D1 の関数との一致（b = 0, 2）。D1 は p, q = 4, 5 に固定。
        if (p, q) == (4, 5):
            Mb_d1, Mp_d1 = extract_relation_matrices(U, O8)
            d0 = float(np.max(np.abs(seat_matrices(U6, O8, 0, p, q)[2] - Mb_d1)))
            d2 = float(np.max(np.abs(seat_matrices(U6, O8, 2, p, q)[2] - Mp_d1)))
            log(f"  D1 の関数との一致（最大の差）: 席 0 = {d0:.3e}、席 2 = {d2:.3e}")
            snap["d1_check"] = [d0, d2]

        seats = {}
        log("")
        log("  [席ごと] 席 b | Σ|z|^2 | 異方的な部分 Σ|zs|^2 | ‖M‖^2 | O8 への射影に入った割合")
        for b in range(8):
            z, zs, M = seat_matrices(U6, O8, b, p, q)
            ez, ezs = float(np.sum(np.abs(z) ** 2)), float(np.sum(np.abs(zs) ** 2))
            m2 = float(np.sum(np.abs(M) ** 2))
            cap = 8.0 * m2 / ez if ez > 0 else 0.0
            log(f"    席 {b} | {ez:.6e} | {ezs:.6e} | {m2:.6e} | {cap:.6f}")
            rec = {"z_energy": ez, "aniso_energy": ezs, "M_norm_sq": m2, "captured_fraction": cap}
            if m2 > SEAT_ALIVE_THR:
                fr = build_relational_frame_from_M(O8, M)
                rd = readout_in_frame(O8, M, M, fr)
                rec.update({
                    "frame_rank": fr["rank"],
                    "H_im_eigenvalues": [float(x) for x in fr["evals"]],
                    "case_type": case_type(fr, rd),
                    "t2_frac": rd["t2_frac"], "x2_frac": rd["x2_frac"], "W2_frac": rd["W2_frac"],
                    "null": rd["null_pr"],
                    "M00_abs": float(abs(M[0, 0])), "M00_phase_deg": float(np.degrees(np.angle(M[0, 0]))),
                    "e1": [float(x) for x in fr["e1"]] if fr["rank"] >= 1 else None,
                    "e2": [float(x) for x in fr["e2"]] if fr["rank"] == 3 else None,
                    "e3": [float(x) for x in fr["e3"]] if fr["rank"] == 3 else None,
                })
                seats[b] = (M, fr, rd)
            snap["seats"][str(b)] = rec

        for b, (M, fr, rd) in seats.items():
            rec = snap["seats"][str(b)]
            log("")
            log(f"  [席 {b} の中身] {rec['case_type']}（枠の階数 {fr['rank']}）")
            log(f"    虚の 7 × 7 の固有値: {vec(fr['evals'])}")
            log(f"    t²/E = {rd['t2_frac']:.6f}, x²/E = {rd['x2_frac']:.6f}, W²/E = {rd['W2_frac']:.6e}, "
                f"ヌル度 |Tr M²|/Tr M†M = {rd['null_pr']:.6f}")
            log(f"    M[0,0]: 大きさ {rec['M00_abs']:.9f}, 位相 {rec['M00_phase_deg']:+.4f} 度")
            for nm in ("e1", "e2", "e3"):
                if rec[nm] is not None:
                    log(f"    軸 {nm}（虚の単位 1..7）: {vec(rec[nm], '{:+.6f}')}")

        alive = sorted(seats.keys())
        log("")
        log(f"  [席の組み合わせ] 生きている席 {alive}。背景 b → 粒子 b' の順序対を全部当てる。")
        for b in alive:
            for bp in alive:
                if b == bp:
                    continue
                Mb, frb, _ = seats[b]
                Mp, frp, _ = seats[bp]
                rd = readout_in_frame(O8, Mb, Mp, frp)
                nb, np_ = float(np.linalg.norm(Mb)), float(np.linalg.norm(Mp))
                tr = complex(np.trace(Mp @ Mb.conj().T))
                rel = {
                    "bg": b, "pr": bp,
                    "case_type_pr": case_type(frp, rd),
                    "amp_ratio": np_ / nb, "phi_ln_ratio": float(np.log(np_ / nb)),
                    "dtheta_tr_deg": float(np.degrees(np.angle(tr))),
                    "coherence_tr": abs(tr) / (nb * np_),
                    "dtheta_00_deg": float(np.degrees(np.angle(Mp[0, 0] * np.conj(Mb[0, 0]))))
                    if abs(Mp[0, 0]) > 1e-15 and abs(Mb[0, 0]) > 1e-15 else None,
                    "t2_frac": rd["t2_frac"], "x2_frac": rd["x2_frac"], "W2_frac": rd["W2_frac"],
                    "x2_over_Rp2": rd["x2_over_Rp2"] if np.isfinite(rd["x2_over_Rp2"]) else None,
                    "bg_log_x2_frac": rd["bg_log_x2_frac"], "bg_log_norm": rd["bg_log_norm"],
                    "null_pr": rd["null_pr"], "null_bg": rd["null_bg"],
                }
                Bb, Bp = frame_basis(frb), frame_basis(frp)
                if Bb is not None and Bp is not None:
                    rel["e1_dot_e1_abs"] = float(abs(Bb[:, 0] @ Bp[:, 0]))
                    rel["principal_cosines"] = [float(x) for x in np.linalg.svd(Bb.T @ Bp, compute_uv=False)]
                snap["pairs"].append(rel)
                log(f"    背景 席 {b} → 粒子 席 {bp}: {rel['case_type_pr']}")
                log(f"      振幅の比 ‖M_{bp}‖/‖M_{b}‖ = {rel['amp_ratio']:.9f}（φ = ln 比 = {rel['phi_ln_ratio']:+.9f}）")
                d00 = "None" if rel["dtheta_00_deg"] is None else f"{rel['dtheta_00_deg']:+.6f} 度"
                log(f"      位相差 arg Tr(M_{bp} M_{b}†) = {rel['dtheta_tr_deg']:+.6f} 度（可干渉度 {rel['coherence_tr']:.6f}）, "
                    f"[0,0] 成分の位相差 = {d00}")
                log(f"      粒子の t²/E = {rd['t2_frac']:.6f}, x²/E = {rd['x2_frac']:.6f}, W²/E = {rd['W2_frac']:.6e}")
                log(f"      背景の対数歪み: 大きさ {rd['bg_log_norm']:.6e}, 粒子の 3 軸に入る割合 {rd['bg_log_x2_frac']:.6f}")
                if "principal_cosines" in rel:
                    log(f"      軸の関係: 1 本目どうしの内積 {rel['e1_dot_e1_abs']:.9f}, "
                        f"枠どうしの主角の余弦 {vec(rel['principal_cosines'], '{:.9f}')}")
        result["snapshots"][snap_id] = snap

    with open(NPZ_PATH, "rb") as f:
        sha_after = hashlib.sha256(f.read()).hexdigest()
    log("")
    log(f"入力の SHA-256（終了時）: {sha_after} → {'変化なし' if sha_after == sha_before else '変化あり'}")
    log(f"完了（所要時間 {time.time() - t0:.2f} 秒）")
    with open(OUT_TXT, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    with open(OUT_JSON, "w", encoding="utf-8") as f:
        json.dump(result, f, ensure_ascii=False, indent=1)
    print(f"\n出力:\n  {OUT_TXT}\n  {OUT_JSON}")


if __name__ == "__main__":
    main()
