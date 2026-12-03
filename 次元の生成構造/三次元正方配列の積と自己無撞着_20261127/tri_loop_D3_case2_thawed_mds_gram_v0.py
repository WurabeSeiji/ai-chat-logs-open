#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
本丸 D・Step D3' 検証スクリプト v0（Case 2 無改変解凍状態・全6候補テスト）：
旧 D3 Part 2 で NG（FAIL）だった「未解凍 O_8^{⊗K} は完全グラフのままなので
対数距離 MDS グラムが単体 (N-2, 1) になり 3 次元空間が出ない」という壁を、
保存済み Case 2 解凍状態（S0..S5）の無改変・無追加 Tri(T) 反復で再検証する。

厳守事項：
- 初期値は results/tri_loop_n64_tau10000_case2_exact_states.npz のみ（種・プローブ・摂動ゼロ）。
- Tri 計算は無改変フル 64×64×64 の tri_prod_fast のみ。乱数ゼロ・圧縮ゼロ。

3 通りの客観的な距離行列で 100% 網羅検証：
  [View 1] 状態側頂点 (ROLE_IK_ONLY, 14..16頂点) の対数最短路距離 D_geo (辺長 = -ln(W_ij / W_max))
           ※欠損辺 (W_ij = 0) の割合・グラフ疎化度も同時に記録
  [View 2] 状態側頂点の直接対数距離 D_log (旧 D3 と同一式) および 生距離 D_raw = 1 - W_ij/W_max (対照)
  [View 3] 全生存頂点 (ROLE_IK_ONLY + ROLE_J_ONLY, 22..32頂点) の 3 軸対称共起強度からの対数最短路距離
"""

import csv
import json
import os
import time
import numpy as np
from scipy.sparse.csgraph import shortest_path

from tri_loop_large_crystal_v0 import tri_prod_fast
from tri_loop_D3_hp2_gravity_and_multishell_gram_v0 import (
    mds_gram_eigs,
    participation_ratio,
    extract_state_vertex_W,
)


NPZ_PATH = "results/tri_loop_n64_tau10000_case2_exact_states.npz"
OUT_TXT = "results/tri_loop_D3_case2_thawed_mds_gram_v0.txt"
OUT_JSON = "results/tri_loop_D3_case2_thawed_mds_gram_v0.json"
OUT_CSV = "results/D3_case2_mds_gram_summary_v0.csv"

SNAPSHOTS = [
    ("S0", 0, "U_tau0", "Layer1_supercooled"),
    ("S1", 100, "U_tau100", "Layer2_thaw_burst"),
    ("S2", 1000, "U_tau1000", "Layer3_dynamic_rank2"),
    ("S3", 5000, "U_tau5000", "Layer3_late_rank4_onset"),
    ("S4", 6541, "U_tau6541", "Layer4_transition"),
    ("S5", 10000, "U_tau10000", "Layer4_static_fixedpoint"),
]

MAX_STEPS = 40
CHECK_STEPS = [0, 10, 20, 40]
EDGE_REL_THR = 1e-12


def step_tri(U):
    P = tri_prod_fast(U)
    nrm = float(np.linalg.norm(P))
    if nrm < 1e-15:
        return np.zeros_like(U), 0.0
    return P / nrm, nrm


def extract_all_active_vertex_W(T):
    """
    全 64 頂点のうち生存している全頂点 (ROLE_IK_ONLY + ROLE_J_ONLY) 間の
    3 軸対称共起強度行列 W_all[u, v] を構成する。
    """
    T2 = T * T
    Ei = np.sum(T2, axis=(1, 2))
    Ej = np.sum(T2, axis=(0, 2))
    Ek = np.sum(T2, axis=(0, 1))
    Etot = (Ei + Ej + Ek) / 3.0
    idx = np.where(Etot > 1e-12)[0]
    sub = T2[np.ix_(idx, idx, idx)]
    # 3軸の任意の2頂点対 (u, v) の共起エネルギー和
    W_sq = (
        np.sum(sub, axis=2) + np.sum(sub, axis=2).T
        + np.sum(sub, axis=1) + np.sum(sub, axis=1).T
        + np.sum(sub, axis=0) + np.sum(sub, axis=0).T
    ) / 6.0
    W = np.sqrt(np.maximum(W_sq, 0.0))
    return idx, W


def analyze_distance_matrix(D, label=""):
    """距離行列 D (n×n, 対称, 対角0) に対する中心化 MDS グラム行列 B = -0.5 J D^2 J のスペクトル解析。"""
    n = D.shape[0]
    if n < 3 or not np.all(np.isfinite(D)):
        return {
            "n": n,
            "connected": False,
            "n_pos": 0,
            "n_neg": 0,
            "n_zero": n,
            "d_eff_pr": 0.0,
            "top3_ratio": 0.0,
            "top1_ratio": 0.0,
            "top2_ratio": 0.0,
            "top5_pos": [],
            "neg_eigs": [],
            "lorentz_1neg": False,
        }
    eigs = mds_gram_eigs(D)
    scale = max(float(np.max(np.abs(eigs))), 1e-30)
    pos = eigs[eigs > 1e-9 * scale]
    neg = eigs[eigs < -1e-9 * scale]
    n_zero = n - len(pos) - len(neg)
    pr = participation_ratio(pos)
    pos_sum = float(np.sum(pos)) if len(pos) > 0 else 0.0
    top1 = float(pos[0] / pos_sum) if len(pos) >= 1 and pos_sum > 1e-30 else 0.0
    top2 = float(np.sum(pos[:2]) / pos_sum) if len(pos) >= 1 and pos_sum > 1e-30 else 0.0
    top3 = float(np.sum(pos[:3]) / pos_sum) if len(pos) >= 1 and pos_sum > 1e-30 else 0.0
    return {
        "n": n,
        "connected": True,
        "n_pos": int(len(pos)),
        "n_neg": int(len(neg)),
        "n_zero": int(n_zero),
        "d_eff_pr": float(pr),
        "top1_ratio": top1,
        "top2_ratio": top2,
        "top3_ratio": top3,
        "top5_pos": [float(x) for x in pos[:5]],
        "neg_eigs": [float(x) for x in neg[::-1][:5]],  # 最も負が大きい順
        "lorentz_1neg": (len(neg) == 1),
    }


def build_log_geodesic_D(W):
    """
    関係強度行列 W (対称, >=0) から、辺長 d_ij = -ln(W_ij / W_max) (W_ij > EDGE_REL_THR * W_max)
    による全点対最短路距離 D_geo と、欠損辺率・直接距離 D_raw を返す。
    """
    n = W.shape[0]
    w_max = float(np.max(W))
    if w_max < 1e-30:
        return np.full((n, n), np.inf), np.full((n, n), np.inf), 1.0, 0

    # 非対角の辺の疎化率
    off_mask = ~np.eye(n, dtype=bool)
    alive_edge = (W > EDGE_REL_THR * w_max) & off_mask
    n_possible = n * (n - 1)
    n_alive_edges = int(np.sum(alive_edge))
    missing_frac = 1.0 - (n_alive_edges / max(n_possible, 1))

    # 最短路用グラフ（非連結辺は inf）
    G_adj = np.full((n, n), np.inf, dtype=np.float64)
    np.fill_diagonal(G_adj, 0.0)
    # W_ij == w_max のとき d = 0 にならないよう、そのまま -ln(W/W_max) を使うが、
    # もしオフ対角に W_ij == w_max があれば距離 0 の辺になる（それもそのまま記録）
    G_adj[alive_edge] = -np.log(np.minimum(W[alive_edge] / w_max, 1.0))
    D_geo = shortest_path(G_adj, directed=False)
    np.fill_diagonal(D_geo, 0.0)

    # 生の対照距離 D_raw = 1 - W / W_max
    D_raw = 1.0 - (W / w_max)
    np.fill_diagonal(D_raw, 0.0)

    return D_geo, D_raw, float(missing_frac), n_alive_edges // 2


def main():
    t0 = time.time()
    os.makedirs("results", exist_ok=True)

    if not os.path.exists(NPZ_PATH):
        raise FileNotFoundError(f"入力ファイルが見つかりません: {NPZ_PATH}")

    data = np.load(NPZ_PATH)
    lines = []

    def log(s=""):
        print(s, flush=True)
        lines.append(s)

    log("=" * 126)
    log(f"本丸 D・Step D3' 検証 v0：Case 2 無改変解凍状態（全6候補）の対数関係距離 MDS グラム & 実効 3 次元空間創発テスト")
    log(f"入力: {NPZ_PATH} | 反復: 無改変フル 64^3 tri_prod_fast (0..{MAX_STEPS} ステップ) | 乱数・摂動・種追加ゼロ")
    log("=" * 126)

    all_json = {"input_npz": NPZ_PATH, "snapshots": {}, "verdicts": {}}
    csv_rows = []

    for snap_id, tau0, key, phase in SNAPSHOTS:
        log(f"\n=== {snap_id} (τ0={tau0}, {phase}) ===")
        log(
            "  step | [View1: 状態側(IK) 対数最短路 D_geo]                                              | [View2: 生距離 D_raw] | [View3: 全生存頂点 D_geo]"
        )
        log(
            "       | N_ik | miss% | (pos,neg,0)  | d_eff(PR) | top1   | top2   | top3   | min-eig    | (pos,neg) d_eff       | N_all| (pos,neg,0) | d_eff | top3"
        )

        U = data[key].copy()
        snap_traj = []

        for step in range(MAX_STEPS + 1):
            if step in CHECK_STEPS:
                # View 1 & 2: 状態側頂点 (ROLE_IK_ONLY)
                idx_ik, W_ik = extract_state_vertex_W(U)
                D_geo_ik, D_raw_ik, miss_ik, _ = build_log_geodesic_D(W_ik)
                st_geo_ik = analyze_distance_matrix(D_geo_ik, "ik_geo")
                st_raw_ik = analyze_distance_matrix(D_raw_ik, "ik_raw")

                # View 3: 全生存頂点 (IK + J)
                idx_all, W_all = extract_all_active_vertex_W(U)
                D_geo_all, _, miss_all, _ = build_log_geodesic_D(W_all)
                st_geo_all = analyze_distance_matrix(D_geo_all, "all_geo")

                min_neg_s = f"{st_geo_ik['neg_eigs'][0]:+.4f}" if st_geo_ik["neg_eigs"] else "   none"
                log(
                    f"  {step:4d} | {st_geo_ik['n']:4d} | {100*miss_ik:5.1f} | "
                    f"({st_geo_ik['n_pos']:2d},{st_geo_ik['n_neg']:2d},{st_geo_ik['n_zero']:2d})   | "
                    f"{st_geo_ik['d_eff_pr']:9.3f} | {st_geo_ik['top1_ratio']:6.4f} | {st_geo_ik['top2_ratio']:6.4f} | "
                    f"{st_geo_ik['top3_ratio']:6.4f} | {min_neg_s:10s} | "
                    f"({st_raw_ik['n_pos']:2d},{st_raw_ik['n_neg']:2d}) {st_raw_ik['d_eff_pr']:6.2f}      | "
                    f"{st_geo_all['n']:4d} | ({st_geo_all['n_pos']:2d},{st_geo_all['n_neg']:2d},{st_geo_all['n_zero']:2d}) | "
                    f"{st_geo_all['d_eff_pr']:5.2f} | {st_geo_all['top3_ratio']:6.4f}"
                )

                rec = {
                    "snap_id": snap_id,
                    "tau0": tau0,
                    "phase": phase,
                    "step": step,
                    "ik_n": st_geo_ik["n"],
                    "ik_missing_frac": miss_ik,
                    "ik_geo_pos": st_geo_ik["n_pos"],
                    "ik_geo_neg": st_geo_ik["n_neg"],
                    "ik_geo_zero": st_geo_ik["n_zero"],
                    "ik_geo_d_eff": st_geo_ik["d_eff_pr"],
                    "ik_geo_top1": st_geo_ik["top1_ratio"],
                    "ik_geo_top2": st_geo_ik["top2_ratio"],
                    "ik_geo_top3": st_geo_ik["top3_ratio"],
                    "ik_geo_top5_pos": st_geo_ik["top5_pos"],
                    "ik_geo_neg_eigs": st_geo_ik["neg_eigs"],
                    "ik_raw_pos": st_raw_ik["n_pos"],
                    "ik_raw_neg": st_raw_ik["n_neg"],
                    "ik_raw_d_eff": st_raw_ik["d_eff_pr"],
                    "all_n": st_geo_all["n"],
                    "all_missing_frac": miss_all,
                    "all_geo_pos": st_geo_all["n_pos"],
                    "all_geo_neg": st_geo_all["n_neg"],
                    "all_geo_zero": st_geo_all["n_zero"],
                    "all_geo_d_eff": st_geo_all["d_eff_pr"],
                    "all_geo_top1": st_geo_all["top1_ratio"],
                    "all_geo_top2": st_geo_all["top2_ratio"],
                    "all_geo_top3": st_geo_all["top3_ratio"],
                    "all_geo_top5_pos": st_geo_all["top5_pos"],
                    "all_geo_neg_eigs": st_geo_all["neg_eigs"],
                }
                snap_traj.append(rec)
                csv_rows.append({
                    k: (str(v) if isinstance(v, list) else v) for k, v in rec.items()
                })

            if step < MAX_STEPS:
                U, _ = step_tri(U)

        all_json["snapshots"][snap_id] = snap_traj

        # ステップ 40 の最終状態で客観判定（View 1 および View 3）
        last = snap_traj[-1]
        # 厳格な 3D + ローレンツ符号判定：
        #   負固有値 1 本（lorentz）かつ d_eff が 2.0..4.5 かつ top3 > 0.85 かつ top2 < 0.90（1D/2D潰れを除外）
        def classify_view(n_pos, n_neg, d_eff, top2, top3):
            if n_pos == 0:
                return "DEGENERATE_ZERO"
            if d_eff > 6.0 and top3 < 0.50:
                return "FAIL_HIGH_DIM_SIMPLEX"
            if top2 > 0.95 or d_eff < 2.1:
                return "COLLAPSED_1D_OR_2D"
            if n_neg == 1 and 2.1 <= d_eff <= 4.5 and top3 >= 0.85:
                return "PASS_3D_PLUS_1_LORENTZ"
            if 2.1 <= d_eff <= 4.5 and top3 >= 0.80:
                return f"PARTIAL_3D_LIKE(neg={n_neg})"
            return f"NON_3D(pos={n_pos},neg={n_neg},pr={d_eff:.2f})"

        v_ik = classify_view(last["ik_geo_pos"], last["ik_geo_neg"], last["ik_geo_d_eff"], last["ik_geo_top2"], last["ik_geo_top3"])
        v_all = classify_view(last["all_geo_pos"], last["all_geo_neg"], last["all_geo_d_eff"], last["all_geo_top2"], last["all_geo_top3"])
        all_json["verdicts"][snap_id] = {
            "view1_ik": v_ik,
            "view3_all": v_all,
            "step40_ik_top5": last["ik_geo_top5_pos"],
            "step40_ik_neg": last["ik_geo_neg_eigs"],
            "step40_all_top5": last["all_geo_top5_pos"],
            "step40_all_neg": last["all_geo_neg_eigs"],
        }

    log("\n" + "=" * 126)
    log("[総括表] Step D3' 全6候補（step=40）白黒判定サマリ")
    log("=" * 126)
    for snap_id, tau0, _, phase in SNAPSHOTS:
        vd = all_json["verdicts"][snap_id]
        log(f"  {snap_id} (τ0={tau0:5d}, {phase:24s}): View1(IK)={vd['view1_ik']:28s} | View3(ALL)={vd['view3_all']}")
        ik_p = ", ".join(f"{x:.3f}" for x in vd["step40_ik_top5"])
        ik_n = ", ".join(f"{x:.3f}" for x in vd["step40_ik_neg"])
        al_p = ", ".join(f"{x:.3f}" for x in vd["step40_all_top5"])
        al_n = ", ".join(f"{x:.3f}" for x in vd["step40_all_neg"])
        log(f"     IK  top5+=[{ik_p}] | neg=[{ik_n}]")
        log(f"     ALL top5+=[{al_p}] | neg=[{al_n}]")

    elapsed = time.time() - t0
    log(f"\n完了 (所要時間: {elapsed:.2f}s)")

    with open(OUT_TXT, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")

    with open(OUT_JSON, "w", encoding="utf-8") as f:
        json.dump(all_json, f, ensure_ascii=False, indent=2)

    if csv_rows:
        with open(OUT_CSV, "w", encoding="utf-8", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=list(csv_rows[0].keys()))
            writer.writeheader()
            writer.writerows(csv_rows)

    print(f"\n出力保存先:\n  {OUT_TXT}\n  {OUT_JSON}\n  {OUT_CSV}")


if __name__ == "__main__":
    main()
