#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Case 2 厳密保存状態（U_tau0, U_tau100, U_tau1000, U_tau5000, U_tau6541, U_tau10000）に対する
「神の目・全状態地図（All-States Atlas）およびインデックス分類」スクリプト。

目的:
- 「都合の良い粒子候補だけを探す」確証バイアスを排除するため、
  64×64×64 配列の全成分・全64頂点・全SVDモード・全3軸グラム固有モード・全内側チャネルを
  100%（エネルギー合計 = 1.000000）漏れなく棚卸しし、一意な神の目インデックス番号を振る。
- すでに速報1・速報2で確認済みの溶解・再結合パターン（O8骨格、8マス複素回転、
  ヌル・カイラル I±σy、スピン2的 σx/σz、Fano/H4部分代数、rank-2単一時計ロック、
  rank-4ベル4重縮退・3重外積など）との客観的照合タグを付与し、
  既知パターンに当てはまらない成分もそのまま「未分類/残存」として全記録する。

厳守事項:
- 新しい種・摂動・乱数・配列圧縮は一切入れない。
- 動的分類（Map 5）はフル 64×64×64 の無改変 tri_prod_fast のみを用いる。
"""

import csv
import json
import os
import time
from collections import deque
import numpy as np

from bm_product_algebra_tables_v0 import make_mult_table
from tri_loop_large_crystal_v0 import tri_prod_fast, proj_dist


NPZ_PATH = "results/tri_loop_n64_tau10000_case2_exact_states.npz"
OUT_TXT = "results/tri_loop_case2_all_states_atlas_v0.txt"
OUT_JSON = "results/tri_loop_case2_all_states_atlas_v0.json"
OUT_CSV_IJK = "results/atlas_entries_ijk_v0.csv"
OUT_CSV_VERT = "results/atlas_vertices_v0.csv"
OUT_CSV_SVD = "results/atlas_svd_modes_v0.csv"
OUT_CSV_CHAN = "results/atlas_inner_channels_v0.csv"

SNAPSHOTS = [
    ("S0", 0, "U_tau0", "Layer1_supercooled"),
    ("S1", 100, "U_tau100", "Layer2_thaw_burst"),
    ("S2", 1000, "U_tau1000", "Layer3_dynamic_rank2"),
    ("S3", 5000, "U_tau5000", "Layer3_late_rank4_onset"),
    ("S4", 6541, "U_tau6541", "Layer4_transition"),
    ("S5", 10000, "U_tau10000", "Layer4_static_fixedpoint"),
]

# 閾値定数
NZ_THR = 1e-5       # 既存ログと同一の非ゼロ判定閾値
ALIVE_THR = 1e-12   # 生存/死滅の厳密判定閾値
SVD_THR = 1e-12     # SVD モード記録閾値
GRAM_THR = 1e-10    # 3軸グラム行列固有値記録閾値
DYN_STEPS = 20      # Map 5 無摂動追跡ステップ数


def step_tri(U):
    P = tri_prod_fast(U)
    nrm = float(np.linalg.norm(P))
    if nrm < 1e-15:
        return np.zeros_like(U), 0.0
    return P / nrm, nrm


def build_fano_lines(O8):
    """O8積表そのものから虚数単位 {1..7} の7本の Fano 直線（四元数部分代数）を抽出する。"""
    lines = set()
    for a in range(1, 8):
        for b in range(a + 1, 8):
            c_idx = np.where(np.abs(O8[a, b, :]) > 0.5)[0]
            if len(c_idx) == 1 and c_idx[0] > 0:
                lines.add(tuple(sorted((a, b, int(c_idx[0])))))
    return sorted(lines)


def cluster_tiers(values, rel_tol=1e-3, zero_thr=ALIVE_THR):
    """
    降順エネルギー値から離散階層 ID (E_TIER_01, ...) を自動付与する。
    zero_thr 未満は E_TIER_00_DEAD。
    """
    indexed = [(idx, val) for idx, val in enumerate(values)]
    alive = [(idx, val) for idx, val in indexed if val >= zero_thr]
    alive.sort(key=lambda x: -x[1])

    tier_map = {idx: "E_TIER_00_DEAD" for idx in range(len(values))}
    if not alive:
        return tier_map, []

    clusters = []
    cur_rep = alive[0][1]
    cur_members = [alive[0]]
    for idx, val in alive[1:]:
        if abs(val - cur_rep) <= rel_tol * max(cur_rep, 1e-15):
            cur_members.append((idx, val))
        else:
            clusters.append(cur_members)
            cur_rep = val
            cur_members = [(idx, val)]
    clusters.append(cur_members)

    tier_summary = []
    for t_i, members in enumerate(clusters, start=1):
        tid = f"E_TIER_{t_i:02d}"
        vals = [v for _, v in members]
        for idx, _ in members:
            tier_map[idx] = tid
        tier_summary.append({
            "tier_id": tid,
            "count": len(members),
            "e_mean": float(np.mean(vals)),
            "e_min": float(np.min(vals)),
            "e_max": float(np.max(vals)),
            "vertices": [int(idx) for idx, _ in members],
        })
    return tier_map, tier_summary


def find_connected_components(U, thr=NZ_THR):
    """
    |U[i,j,k]| > thr の全非ゼロ成分が張る無向ハイパーグラフ（i,j,kを辺で結ぶ）の
    連結成分 CC01, CC02, ... を抽出する。孤立頂点は CC00_ISOLATED。
    """
    mask = np.abs(U) > thr
    adj = [set() for _ in range(64)]
    active_verts = set()
    nz_coords = np.argwhere(mask)
    for i, j, k in nz_coords:
        ii, jj, kk = int(i), int(j), int(k)
        active_verts.update((ii, jj, kk))
        adj[ii].update((jj, kk))
        adj[jj].update((ii, kk))
        adj[kk].update((ii, jj))

    visited = set()
    comps = []
    for v in range(64):
        if v not in active_verts or v in visited:
            continue
        q = deque([v])
        visited.add(v)
        comp = []
        while q:
            cur = q.popleft()
            comp.append(cur)
            for nxt in adj[cur]:
                if nxt not in visited:
                    visited.add(nxt)
                    q.append(nxt)
        comps.append(sorted(comp))

    # サイズ降順、同サイズなら最小頂点番号昇順
    comps.sort(key=lambda c: (-len(c), c[0]))
    cc_map = {v: "CC00_ISOLATED" for v in range(64)}
    cc_summary = []
    for c_i, verts in enumerate(comps, start=1):
        cid = f"CC{c_i:02d}"
        vset = set(verts)
        for v in verts:
            cc_map[v] = cid
        # この連結成分に属する非ゼロ成分数とエネルギー
        sub_mask = np.zeros(64, dtype=bool)
        sub_mask[verts] = True
        in_cc = mask & sub_mask[:, None, None] & sub_mask[None, :, None] & sub_mask[None, None, :]
        e_cc = float(np.sum(U[in_cc] ** 2))
        cc_summary.append({
            "cc_id": cid,
            "n_vertices": len(verts),
            "nz_entries": int(np.sum(in_cc)),
            "energy": e_cc,
            "vertices": [int(v) for v in verts],
        })
    return cc_map, cc_summary


def analyze_entries_ijk(U):
    """
    Map 0 (主台帳): 生のデータ配列インデックス (i, j, k) をそのまま神の目インデックスとして
    全非ゼロ成分 (|U[i,j,k]| > NZ_THR) を100%抽出する。
    """
    mask_nz = np.abs(U) > NZ_THR
    coords = np.argwhere(mask_nz)
    entries = []
    e_nz = 0.0
    for i, j, k in coords:
        ii, jj, kk = int(i), int(j), int(k)
        val = float(U[ii, jj, kk])
        en = val * val
        e_nz += en
        entries.append({
            "i": ii, "j": jj, "k": kk,
            "A": ii // 8, "B": jj // 8, "C": kk // 8,
            "a": ii % 8, "b": jj % 8, "c": kk % 8,
            "value": val,
            "energy": en,
        })
    # (i, j, k) 辞書順（argwhere は既に辞書順だが明示的に保証）
    e_total = float(np.sum(U * U))
    n_alive_weak = int(np.sum((np.abs(U) > ALIVE_THR) & (~mask_nz)))
    e_below_nz = float(e_total - e_nz)
    return {
        "n_nz_entries": len(entries),
        "n_weak_entries_between_alive_and_nz": n_alive_weak,
        "energy_nz": e_nz,
        "energy_below_nz_thr": e_below_nz,
        "energy_total_check": e_total,
        "entries": entries,
    }


def analyze_vertices(U):
    """Map 1: 全64頂点 (V00..V63) の完全棚卸し。"""
    U2 = U * U
    Ei = np.sum(U2, axis=(1, 2))  # shape (64,)
    Ej = np.sum(U2, axis=(0, 2))
    Ek = np.sum(U2, axis=(0, 1))
    Etot = (Ei + Ej + Ek) / 3.0

    tier_map, tier_summary = cluster_tiers(Etot)
    cc_map, cc_summary = find_connected_components(U, thr=NZ_THR)

    verts = []
    role_counts = {}
    for idx in range(64):
        A, a = divmod(idx, 8)
        ei, ej, ek, et = float(Ei[idx]), float(Ej[idx]), float(Ek[idx]), float(Etot[idx])
        ai = ei >= ALIVE_THR
        aj = ej >= ALIVE_THR
        ak = ek >= ALIVE_THR
        if not (ai or aj or ak):
            role = "ROLE_DEAD"
        elif ai and ak and not aj:
            role = "ROLE_IK_ONLY"
        elif aj and not ai and not ak:
            role = "ROLE_J_ONLY"
        elif ai and aj and ak:
            role = "ROLE_BOTH_IK_J"
        elif ai and not ak:
            role = "ROLE_ASYM_I"
        else:
            role = "ROLE_ASYM_K"
        role_counts[role] = role_counts.get(role, 0) + 1
        verts.append({
            "idx": idx,
            "outer_A": A,
            "inner_a": a,
            "E_i": ei,
            "E_j": ej,
            "E_k": ek,
            "E_tot": et,
            "role": role,
            "energy_tier": tier_map[idx],
            "cc_id": cc_map[idx],
        })

    return {
        "energy_sum_check": float(np.sum(Etot)),
        "role_counts": role_counts,
        "tiers": tier_summary,
        "connected_components": cc_summary,
        "vertices": verts,
    }


def pauli_decompose_inner_tensor(v8):
    """
    内側 8×8×8 テンソル v8 (||v8||=1) の全 j 軸スライス b=0..7 について、
    主要 2×2 ペア {(0,1),(2,3),(4,5),(6,7)} 上でのパウリ分解エネルギーを集計する。
    (I, iσy) = 複素スカラー回転成分 vs (σx, σz) = スピン2的異方性成分。
    """
    e_rot = 0.0    # c0^2 + cy^2 (I, iσy)
    e_aniso = 0.0  # cx^2 + cz^2 (σx, σz)
    e_outside_2x2 = 0.0
    total_e = float(np.sum(v8 * v8))
    if total_e < 1e-30:
        return {
            "rot_frac": 0.0,
            "aniso_frac": 0.0,
            "outside_2x2_frac": 0.0,
            "null_sum_u2_abs": 0.0,
        }

    pairs = [(0, 1), (2, 3), (4, 5), (6, 7)]
    covered = np.zeros((8, 8), dtype=bool)
    for p, q in pairs:
        covered[p, p] = True
        covered[p, q] = True
        covered[q, p] = True
        covered[q, q] = True
        for b in range(8):
            m00 = v8[p, b, p]
            m01 = v8[p, b, q]
            m10 = v8[q, b, p]
            m11 = v8[q, b, q]
            c0 = 0.5 * (m00 + m11)
            cz = 0.5 * (m00 - m11)
            cx = 0.5 * (m01 + m10)
            cy = 0.5 * (m01 - m10)
            # Frobenius norm^2 of 2x2 = 2*(c0^2 + cx^2 + cy^2 + cz^2)
            e_rot += 2.0 * (c0 * c0 + cy * cy)
            e_aniso += 2.0 * (cx * cx + cz * cz)

    for b in range(8):
        sl = v8[:, b, :]
        e_outside_2x2 += float(np.sum((sl[~covered]) ** 2))

    # 実テンソルに対する 2乗和は常に >=0 なので、複素構造 J を入れた 2x2 固有値比ではなく
    # 「各スライス b での m00*m11 - m01*m10 (det) と trace^2 の比」や
    # 速報1の null 判定（c0^2 = cy^2 かつ cx^2 = cz^2 等、実数版 I±σy は m00=m11=0 ではなく
    # det=0 / ランク1 になる点）も併記する。
    rank1_null_score = 0.0
    for p, q in pairs:
        for b in range(8):
            blk = np.array([[v8[p, b, p], v8[p, b, q]],
                            [v8[q, b, p], v8[q, b, q]]])
            bn = float(np.sum(blk * blk))
            if bn > 1e-12:
                s = np.linalg.svd(blk, compute_uv=False)
                # ランク1（I±σx, I±σz 等の特異行列）度合い
                rank1_null_score += bn * float((s[0] ** 2 - s[1] ** 2) / (s[0] ** 2 + s[1] ** 2))

    return {
        "rot_frac": float(e_rot / total_e),
        "aniso_frac": float(e_aniso / total_e),
        "outside_2x2_frac": float(e_outside_2x2 / total_e),
        "block_rank1_index": float(rank1_null_score / total_e),
    }


def tensor_gram_top_eigs(T):
    """3階テンソル T (shape N×N×N) の 3軸グラム行列の最大固有値を返す。"""
    n = T.shape[0]
    Gi = T.reshape(n, n * n) @ T.reshape(n, n * n).T
    Gj = T.transpose(1, 0, 2).reshape(n, n * n) @ T.transpose(1, 0, 2).reshape(n, n * n).T
    Gk = T.transpose(2, 0, 1).reshape(n, n * n) @ T.transpose(2, 0, 1).reshape(n, n * n).T
    li = float(np.linalg.eigvalsh(Gi)[-1])
    lj = float(np.linalg.eigvalsh(Gj)[-1])
    lk = float(np.linalg.eigvalsh(Gk)[-1])
    return li, lj, lk


def analyze_svd_modes(U, O8, fano_lines, snap_id):
    """Map 2: 外側 (8^3) × 内側 (8^3) の全SVDモードを100%棚卸し・タグ付けする。"""
    U6 = U.reshape(8, 8, 8, 8, 8, 8).transpose(0, 2, 4, 1, 3, 5).reshape(512, 512)
    Uu, sv, Vtv = np.linalg.svd(U6, full_matrices=False)

    O8_n = O8 / np.linalg.norm(O8)
    fano_set = set(fano_lines)

    # 縮退クラスタリング (相対差 1e-2 以内)
    alive_idx = [m for m, s in enumerate(sv) if s > SVD_THR]
    deg_groups = {}
    deg_sizes = {}
    g_id = 0
    i = 0
    while i < len(alive_idx):
        g_id += 1
        base = sv[alive_idx[i]]
        members = [alive_idx[i]]
        j = i + 1
        while j < len(alive_idx) and abs(sv[alive_idx[j]] - base) <= 1e-2 * max(base, 1e-15):
            members.append(alive_idx[j])
            j += 1
        for m in members:
            deg_groups[m] = f"DEG_{g_id:02d}"
            deg_sizes[m] = len(members)
        i = j

    modes = []
    e_sum = 0.0
    for m in alive_idx:
        s_val = float(sv[m])
        e_val = s_val * s_val
        e_sum += e_val

        u8 = Uu[:, m].reshape(8, 8, 8)
        v8 = Vtv[m, :].reshape(8, 8, 8)

        # 外側 u8 解剖
        nz_out = int(np.sum(np.abs(u8) > NZ_THR))
        ipr_out = float(np.sum(u8 ** 4))
        neff_out = (1.0 / ipr_out) if ipr_out > 0 else 0.0
        d_O8 = float(proj_dist(u8, O8_n))

        # 外側8軸のエネルギー分布 (3軸平均)
        u2 = u8 * u8
        ax_out = (np.sum(u2, axis=(1, 2)) + np.sum(u2, axis=(0, 2)) + np.sum(u2, axis=(0, 1))) / 3.0
        real_axis_frac = float(ax_out[0])
        imag_order = sorted(range(1, 8), key=lambda a: -ax_out[a])
        top3_imag = tuple(sorted(imag_order[:3]))
        top3_imag_frac = float(sum(ax_out[a] for a in imag_order[:3]))
        is_fano = top3_imag in fano_set

        # i <-> k 対称/反対称比
        u_sym = 0.5 * (u8 + u8.transpose(2, 1, 0))
        u_asym = 0.5 * (u8 - u8.transpose(2, 1, 0))
        sym_frac_out = float(np.sum(u_sym * u_sym))
        asym_frac_out = float(np.sum(u_asym * u_asym))

        # 外側 3軸グラム最大固有値（テンソルランク1度）
        li_o, lj_o, lk_o = tensor_gram_top_eigs(u8)
        rank1_out = min(li_o, lj_o, lk_o)

        # 内側 v8 解剖
        nz_in = int(np.sum(np.abs(v8) > NZ_THR))
        v2 = v8 * v8
        in_i = [int(x) for x in np.where(np.sum(v2, axis=(1, 2)) > ALIVE_THR)[0]]
        in_j = [int(x) for x in np.where(np.sum(v2, axis=(0, 2)) > ALIVE_THR)[0]]
        in_k = [int(x) for x in np.where(np.sum(v2, axis=(0, 1)) > ALIVE_THR)[0]]
        pauli = pauli_decompose_inner_tensor(v8)
        li_i, lj_i, lk_i = tensor_gram_top_eigs(v8)
        rank1_in = min(li_i, lj_i, lk_i)

        # 客観タグ付与（複数可、決め打ちなし）
        tags = []
        if d_O8 < 1e-3:
            tags.append("TAG_O8_CRYSTAL")
        if nz_in == 8 and pauli["rot_frac"] > 0.999 and pauli["aniso_frac"] < 1e-4:
            tags.append("TAG_C_ROTOR_8CELL")
        if pauli["aniso_frac"] > 1e-3:
            tags.append("TAG_SPIN2_ANISO")
        if pauli["outside_2x2_frac"] > 1e-3:
            tags.append("TAG_CROSS_2X2_INNER")
        if rank1_out > 0.999:
            tags.append("TAG_OUTER_RANK1_TRIPLE")
        if rank1_in > 0.999:
            tags.append("TAG_INNER_RANK1_TRIPLE")
        if deg_sizes[m] == 2 and abs(s_val - 1.0 / np.sqrt(2.0)) < 1e-2:
            tags.append("TAG_LOCKED_PAIR_RANK2")
        if deg_sizes[m] == 4 and abs(s_val - 0.5) < 1e-2:
            tags.append("TAG_BELL_QUARTET_RANK4")
        if top3_imag_frac > 0.70:
            if is_fano:
                tags.append("TAG_FANO_H4_3AXES")
            else:
                tags.append("TAG_NON_FANO_3AXES")
        if e_val < 1e-3:
            tags.append("TAG_MINOR_RESIDUAL")
        if not tags:
            tags.append("TAG_UNCLASSIFIED_NEW")

        modes.append({
            "mode_id": f"{snap_id}-M{m+1:02d}",
            "rank_index": m + 1,
            "sigma": s_val,
            "energy": e_val,
            "deg_group": deg_groups[m],
            "deg_size": deg_sizes[m],
            "nz_out": nz_out,
            "neff_out": neff_out,
            "d_O8": d_O8,
            "outer_real_A0_frac": real_axis_frac,
            "outer_top3_imag": list(imag_order[:3]),
            "outer_top3_imag_frac": top3_imag_frac,
            "outer_top3_is_fano": is_fano,
            "outer_sym_frac": sym_frac_out,
            "outer_asym_frac": asym_frac_out,
            "outer_rank1_min_eig": rank1_out,
            "nz_in": nz_in,
            "inner_axes_ijk": [in_i, in_j, in_k],
            "inner_rot_frac": pauli["rot_frac"],
            "inner_aniso_frac": pauli["aniso_frac"],
            "inner_outside_2x2_frac": pauli["outside_2x2_frac"],
            "inner_block_rank1_index": pauli["block_rank1_index"],
            "inner_rank1_min_eig": rank1_in,
            "tags": tags,
        })

    return {
        "n_alive_modes": len(modes),
        "energy_sum_check": float(e_sum),
        "energy_residual_below_thr": float(1.0 - e_sum),
        "modes": modes,
    }


def analyze_full_grams(U, snap_id):
    """Map 3: 64×64 の3軸グラム行列 Gi, Gj, Gk の全非ゼロ固有値スペクトル。"""
    out = {}
    for axis_name, mat in [
        ("GI", U.reshape(64, 4096)),
        ("GJ", U.transpose(1, 0, 2).reshape(64, 4096)),
        ("GK", U.transpose(2, 0, 1).reshape(64, 4096)),
    ]:
        G = mat @ mat.T
        evals = np.linalg.eigvalsh(G)[::-1]
        alive = []
        for idx, val in enumerate(evals):
            if val > GRAM_THR:
                alive.append({
                    "gram_id": f"{snap_id}-{axis_name}{idx+1:02d}",
                    "eigenvalue": float(val),
                })
        out[axis_name] = {
            "n_alive": len(alive),
            "trace_check": float(np.sum(evals)),
            "top_eigs": alive,
        }
    return out


def analyze_inner_channels(U, snap_id):
    """
    Map 4: 内側 (a, b, c) in {0..7}^3 の全512チャネルのエネルギー完全集計。
    背景チャネル (a,c in {4,5}, b in {0,1}) 以外の直交セクターに成分が存在するか100%確認。
    """
    U6 = U.reshape(8, 8, 8, 8, 8, 8)  # (Ai, ai, Aj, aj, Ak, ak)
    # 外側 (Ai, Aj, Ak) にわたって二乗和
    ch_energy = np.sum(U6 * U6, axis=(0, 2, 4))  # shape (8, 8, 8) indexed by (ai, aj, ak)
    ch_nz = np.sum(np.abs(U6) > NZ_THR, axis=(0, 2, 4))

    entries = []
    for a in range(8):
        for b in range(8):
            for c in range(8):
                e = float(ch_energy[a, b, c])
                if e > ALIVE_THR:
                    in_bg_sector = (a in (4, 5)) and (c in (4, 5)) and (b in (0, 1))
                    sector = "SEC_BG_45_01_45" if in_bg_sector else (
                        "SEC_IK_45_ORTHO_J" if (a in (4, 5) and c in (4, 5)) else "SEC_OTHER_OUTSIDE_45"
                    )
                    entries.append({
                        "a": a, "b": b, "c": c,
                        "energy": e,
                        "nz_outer_blocks": int(ch_nz[a, b, c]),
                        "sector": sector,
                    })

    entries.sort(key=lambda x: -x["energy"])
    sector_sums = {}
    for item in entries:
        item["channel_abc"] = f"({item['a']},{item['b']},{item['c']})"
        sec = item["sector"]
        sector_sums[sec] = sector_sums.get(sec, 0.0) + item["energy"]

    return {
        "n_alive_channels": len(entries),
        "energy_sum_check": float(np.sum(ch_energy)),
        "sector_energy_sums": sector_sums,
        "channels": entries,
    }


def analyze_dynamics(U_init, snap_id, steps=DYN_STEPS):
    """
    Map 5: 一切の摂動・種を加えず、無改変フル 64×64×64 tri_prod_fast で
    steps ステップだけ追跡し、全64頂点と上位SVDモードの動的挙動を分類する。
    """
    U = U_init.copy()
    vert_E_hist = np.zeros((steps + 1, 64), dtype=np.float64)
    d1_hist = []
    nrm_hist = []

    # 初期状態の SVD 基底
    def get_svd(arr, k=8):
        U6 = arr.reshape(8, 8, 8, 8, 8, 8).transpose(0, 2, 4, 1, 3, 5).reshape(512, 512)
        Uu, sv, Vtv = np.linalg.svd(U6, full_matrices=False)
        return Uu[:, :k], sv[:k], Vtv[:k, :]

    prev_Uu, prev_sv, prev_Vtv = get_svd(U, k=8)
    sv_hist = [prev_sv.copy()]
    out_d1_hist = []
    in_d1_hist = []

    def vert_etot(arr):
        a2 = arr * arr
        return (np.sum(a2, axis=(1, 2)) + np.sum(a2, axis=(0, 2)) + np.sum(a2, axis=(0, 1))) / 3.0

    vert_E_hist[0] = vert_etot(U)
    init_nz_mask = np.abs(U) > NZ_THR
    ever_nz_mask = init_nz_mask.copy()
    max_abs_diff_ijk = np.zeros_like(U, dtype=np.float64)

    for t in range(1, steps + 1):
        U_next, nrm = step_tri(U)
        d1 = float(proj_dist(U, U_next))
        d1_hist.append(d1)
        nrm_hist.append(nrm)
        max_abs_diff_ijk = np.maximum(max_abs_diff_ijk, np.abs(U_next - U))
        ever_nz_mask |= (np.abs(U_next) > NZ_THR)
        U = U_next
        vert_E_hist[t] = vert_etot(U)

        cur_Uu, cur_sv, cur_Vtv = get_svd(U, k=8)
        sv_hist.append(cur_sv.copy())
        od = []
        id_ = []
        for m in range(8):
            if cur_sv[m] > 1e-6 and prev_sv[m] > 1e-6:
                od.append(float(proj_dist(prev_Uu[:, m], cur_Uu[:, m])))
                id_.append(float(proj_dist(prev_Vtv[m, :], cur_Vtv[m, :])))
            else:
                od.append(0.0)
                id_.append(0.0)
        out_d1_hist.append(od)
        in_d1_hist.append(id_)
        prev_Uu, prev_sv, prev_Vtv = cur_Uu, cur_sv, cur_Vtv

    # 全64頂点の動的クラス分類
    vert_dyn = []
    dyn_counts = {}
    for idx in range(64):
        series = vert_E_hist[:, idx]
        e_mean = float(np.mean(series))
        e_std = float(np.std(series))
        e_drift = float(series[-1] - series[0])
        rel_std = e_std / max(e_mean, 1e-15)
        if e_mean < ALIVE_THR:
            cls = "DYN_DEAD"
        elif e_std < 1e-10 and abs(e_drift) < 1e-10:
            cls = "DYN_STATIC"
        elif abs(e_drift) > 0.5 * e_std and abs(e_drift) > 1e-6:
            cls = "DYN_DRIFT_UP" if e_drift > 0 else "DYN_DRIFT_DOWN"
        else:
            cls = "DYN_OSCILLATING"
        dyn_counts[cls] = dyn_counts.get(cls, 0) + 1
        vert_dyn.append({
            "idx": idx,
            "e_mean": e_mean,
            "e_std": e_std,
            "rel_std": float(rel_std),
            "e_drift": e_drift,
            "dyn_class": cls,
        })

    sv_arr = np.array(sv_hist)
    out_d1_arr = np.array(out_d1_hist)
    in_d1_arr = np.array(in_d1_hist)
    mode_dyn = []
    for m in range(8):
        s_mean = float(np.mean(sv_arr[:, m]))
        if s_mean < 1e-10:
            continue
        od_mean = float(np.mean(out_d1_arr[:, m]))
        id_mean = float(np.mean(in_d1_arr[:, m]))
        s_drift = float(sv_arr[-1, m] - sv_arr[0, m])
        if od_mean < 1e-8 and id_mean < 1e-8 and abs(s_drift) < 1e-8:
            mcls = "MODE_STATIC"
        elif od_mean < 1e-4 and id_mean >= 1e-4:
            mcls = "MODE_OUTER_STATIC_INNER_ROT"
        elif od_mean >= 1e-4 and id_mean >= 1e-4:
            mcls = "MODE_COUPLED_DYNAMIC"
        else:
            mcls = "MODE_OUTER_DYNAMIC_INNER_STATIC"
        mode_dyn.append({
            "mode_id": f"{snap_id}-M{m+1:02d}",
            "sigma_start": float(sv_arr[0, m]),
            "sigma_end": float(sv_arr[-1, m]),
            "sigma_drift": s_drift,
            "outer_d1_mean": od_mean,
            "inner_d1_mean": id_mean,
            "mode_dyn_class": mcls,
        })

    final_nz_mask = np.abs(U) > NZ_THR
    ijk_born = int(np.sum((~init_nz_mask) & final_nz_mask))
    ijk_died = int(np.sum(init_nz_mask & (~final_nz_mask)))
    ijk_persisted = int(np.sum(init_nz_mask & final_nz_mask))
    ijk_moving = int(np.sum(ever_nz_mask & (max_abs_diff_ijk > 1e-8)))
    ijk_static = int(np.sum(ever_nz_mask & (max_abs_diff_ijk <= 1e-8)))

    return {
        "steps": steps,
        "global_d1_min": float(np.min(d1_hist)),
        "global_d1_max": float(np.max(d1_hist)),
        "global_d1_mean": float(np.mean(d1_hist)),
        "nrm_start": float(nrm_hist[0]),
        "nrm_end": float(nrm_hist[-1]),
        "ijk_summary": {
            "init_nz": int(np.sum(init_nz_mask)),
            "final_nz": int(np.sum(final_nz_mask)),
            "persisted": ijk_persisted,
            "born": ijk_born,
            "died": ijk_died,
            "moving_entries": ijk_moving,
            "static_entries": ijk_static,
        },
        "vertex_dyn_counts": dyn_counts,
        "vertex_dynamics": vert_dyn,
        "mode_dynamics": mode_dyn,
    }


def main():
    t0 = time.time()
    os.makedirs("results", exist_ok=True)

    if not os.path.exists(NPZ_PATH):
        raise FileNotFoundError(f"入力ファイルが見つかりません: {NPZ_PATH}")

    data = np.load(NPZ_PATH)
    O8 = np.array(make_mult_table(8), dtype=np.float64)
    fano_lines = build_fano_lines(O8)

    lines = []

    def log(s=""):
        print(s, flush=True)
        lines.append(s)

    log("=" * 90)
    log("Case 2 全状態地図（God's-Eye All-States Atlas）およびインデックス分類レポート")
    log(f"入力: {NPZ_PATH}")
    log(f"Fano 直線 (O8積表から自動抽出, 7本): {fano_lines}")
    log("=" * 90)

    atlas = {
        "input_npz": NPZ_PATH,
        "fano_lines": [list(x) for x in fano_lines],
        "snapshots": {},
        "dynamics": {},
    }

    csv_ijk_rows = []
    csv_vert_rows = []
    csv_svd_rows = []
    csv_chan_rows = []
    ijk_presence = {}  # (i, j, k) -> list of snap_ids where |U| > NZ_THR

    for snap_id, tau, key, phase_name in SNAPSHOTS:
        U = data[key]
        norm_check = float(np.linalg.norm(U))
        nz = int(np.sum(np.abs(U) > NZ_THR))
        ipr = float(np.sum(U ** 4))
        neff = (1.0 / ipr) if ipr > 0 else 0.0

        log("")
        log("#" * 90)
        log(f"[{snap_id}] τ = {tau} ({phase_name}) | ||U||={norm_check:.12f}, nz={nz}, N_eff={neff:.2f}")
        log("#" * 90)

        # Map 0 (主台帳): 生の (i, j, k) 全非ゼロ成分
        m0 = analyze_entries_ijk(U)
        log(f"\n[Map 0: 主台帳・生 (i,j,k) 全非ゼロ成分] nz={m0['n_nz_entries']} "
            f"(微弱 {ALIVE_THR:.0e}..{NZ_THR:.0e}: {m0['n_weak_entries_between_alive_and_nz']}個), "
            f"E_nz={m0['energy_nz']:.12f}, 閾値未満残差={m0['energy_below_nz_thr']:.3e}")
        for ent in m0["entries"]:
            coord = (ent["i"], ent["j"], ent["k"])
            ijk_presence.setdefault(coord, []).append(snap_id)
            csv_ijk_rows.append({
                "snap_id": snap_id, "tau": tau, "phase": phase_name, **ent
            })

        # Map 1: 全64頂点 (インデックス 0..63)
        m1 = analyze_vertices(U)
        log(f"\n[Map 1: 全64頂点アトラス (idx=0..63)] エネルギー和検算 = {m1['energy_sum_check']:.12f}")
        log(f"  役割別頂点数 (計64): {m1['role_counts']}")
        log(f"  連結成分数: {len(m1['connected_components'])}")
        for cc in m1["connected_components"]:
            v_str = ",".join(str(v) for v in cc["vertices"][:12])
            log(f"    {cc['cc_id']}: 頂点数={cc['n_vertices']:2d}, nz={cc['nz_entries']:5d}, "
                f"E={cc['energy']:.6f}, idx={v_str}"
                f"{'...' if len(cc['vertices']) > 12 else ''}")
        log(f"  エネルギー階層 (生存階層数={len(m1['tiers'])}):")
        for tr in m1["tiers"]:
            v_str = ",".join(str(v) for v in tr["vertices"])
            log(f"    {tr['tier_id']}: 個数={tr['count']:2d}, E_mean={tr['e_mean']:.6f} "
                f"[{tr['e_min']:.6f}..{tr['e_max']:.6f}], idx={v_str}")
        dead_vs = [str(v["idx"]) for v in m1["vertices"] if v["role"] == "ROLE_DEAD"]
        log(f"    E_TIER_00_DEAD: 個数={len(dead_vs):2d}, idx={','.join(dead_vs)}")

        for v in m1["vertices"]:
            csv_vert_rows.append({
                "snap_id": snap_id, "tau": tau, "phase": phase_name, **v
            })

        # Map 2 (補助要約): 全SVDモード
        m2 = analyze_svd_modes(U, O8, fano_lines, snap_id)
        log(f"\n[Map 2 (補助要約): 外側×内側 全SVDモード] 生存モード数={m2['n_alive_modes']}, "
            f"Σσ^2={m2['energy_sum_check']:.12f} (閾値未満残差={m2['energy_residual_below_thr']:.3e})")
        for md in m2["modes"]:
            log(f"  {md['mode_id']} ({md['deg_group']}×{md['deg_size']}): "
                f"σ={md['sigma']:.6f}, E={md['energy']:.6f} | "
                f"out(nz={md['nz_out']:3d}, dO8={md['d_O8']:.4f}, A0={md['outer_real_A0_frac']:.4f}, "
                f"top3={md['outer_top3_imag']}:{md['outer_top3_imag_frac']:.4f}/Fano={md['outer_top3_is_fano']}, "
                f"r1={md['outer_rank1_min_eig']:.4f}) | "
                f"in(nz={md['nz_in']:2d}, rot={md['inner_rot_frac']:.4f}, aniso={md['inner_aniso_frac']:.4f}, "
                f"out2x2={md['inner_outside_2x2_frac']:.4f}, r1={md['inner_rank1_min_eig']:.4f}) | "
                f"tags={','.join(md['tags'])}")
            csv_svd_rows.append({
                "snap_id": snap_id, "tau": tau, "phase": phase_name,
                **{k: (";".join(v) if isinstance(v, list) and k == "tags" else str(v) if isinstance(v, list) else v)
                   for k, v in md.items()}
            })

        # Map 3 (補助要約): 3軸グラム行列スペクトル
        m3 = analyze_full_grams(U, snap_id)
        log("\n[Map 3 (補助要約): 64×64 3軸グラム行列固有スペクトル]")
        for ax in ("GI", "GJ", "GK"):
            top_str = ", ".join(f"{x['gram_id']}={x['eigenvalue']:.6f}" for x in m3[ax]["top_eigs"][:8])
            log(f"  {ax}: 生存固有値数={m3[ax]['n_alive']:2d}, trace={m3[ax]['trace_check']:.12f} | 上位: {top_str}")

        # Map 4: 内側 (a,b,c) 全512チャネル台帳
        m4 = analyze_inner_channels(U, snap_id)
        log(f"\n[Map 4: 内側チャネル (a,b,c) 台帳] 生存チャネル数={m4['n_alive_channels']}, "
            f"エネルギー和検算={m4['energy_sum_check']:.12f}")
        log(f"  セクター別エネルギー和: { {k: round(v, 10) for k, v in m4['sector_energy_sums'].items()} }")
        for ch in m4["channels"][:16]:
            log(f"    (a={ch['a']},b={ch['b']},c={ch['c']}): "
                f"E={ch['energy']:.8f}, nz_out={ch['nz_outer_blocks']:3d}, {ch['sector']}")
        if len(m4["channels"]) > 16:
            log(f"    ... (残り {len(m4['channels']) - 16} チャネルは CSV/JSON に全記録)")
        for ch in m4["channels"]:
            csv_chan_rows.append({
                "snap_id": snap_id, "tau": tau, "phase": phase_name, **ch
            })

        atlas["snapshots"][snap_id] = {
            "tau": tau,
            "phase": phase_name,
            "norm_check": norm_check,
            "nz": nz,
            "n_eff": neff,
            "map0_ijk_summary": {k: v for k, v in m0.items() if k != "entries"},
            "map1_vertices": m1,
            "map2_svd_modes": m2,
            "map3_full_grams": m3,
            "map4_inner_channels": m4,
        }

    # スナップショット横断 (i,j,k) 生存パターン集計
    pattern_counts = {}
    for coord, sids in ijk_presence.items():
        pat = ",".join(sids)
        pattern_counts[pat] = pattern_counts.get(pat, 0) + 1
    atlas["ijk_cross_snapshot_patterns"] = {
        "total_unique_ijk_ever_nz": len(ijk_presence),
        "pattern_counts": dict(sorted(pattern_counts.items(), key=lambda x: -x[1])),
    }
    log("")
    log("=" * 90)
    log(f"[横断サマリー: 生 (i,j,k) 生存パターン] 全6スナップショットで1度でも非ゼロのユニーク座標数 = {len(ijk_presence)}")
    log("=" * 90)
    for pat, cnt in sorted(pattern_counts.items(), key=lambda x: -x[1]):
        log(f"  {pat:24s}: {cnt:5d} 個")

    # Map 5: 全6スナップショットの無摂動・厳密フル64^3ダイナミクス分類 (候補選定用)
    log("")
    log("=" * 90)
    log(f"[Map 5: 全6状態 無摂動・厳密フル64^3ダイナミクス比較 ({DYN_STEPS} ステップ)]")
    log("=" * 90)
    for snap_id, tau, key, phase_name in SNAPSHOTS:
        dyn = analyze_dynamics(data[key], snap_id, steps=DYN_STEPS)
        atlas["dynamics"][snap_id] = dyn
        ijks = dyn["ijk_summary"]
        log(f"\n  --- {snap_id} (τ={tau}, {phase_name}) ---")
        log(f"  全体 d1: min={dyn['global_d1_min']:.6f}, mean={dyn['global_d1_mean']:.6f}, max={dyn['global_d1_max']:.6f}")
        log(f"  ||P||: {dyn['nrm_start']:.6f} -> {dyn['nrm_end']:.6f}")
        log(f"  生 (i,j,k) 挙動: init={ijks['init_nz']}, final={ijks['final_nz']}, "
            f"継続={ijks['persisted']}, 新生={ijks['born']}, 消滅={ijks['died']} | "
            f"変動={ijks['moving_entries']}, 静止={ijks['static_entries']}")
        log(f"  全64頂点の動的クラス数: {dyn['vertex_dyn_counts']}")
        for md in dyn["mode_dynamics"]:
            log(f"    {md['mode_id']}: σ={md['sigma_start']:.6f}->{md['sigma_end']:.6f} "
                f"(drift={md['sigma_drift']:+.2e}), d1_out={md['outer_d1_mean']:.6f}, "
                f"d1_in={md['inner_d1_mean']:.6f} -> {md['mode_dyn_class']}")

    elapsed = time.time() - t0
    log("")
    log(f"完了 (所要時間: {elapsed:.2f}s)")

    with open(OUT_TXT, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")

    with open(OUT_JSON, "w", encoding="utf-8") as f:
        json.dump(atlas, f, ensure_ascii=False, indent=2)

    def write_csv(path, rows):
        if not rows:
            return
        with open(path, "w", encoding="utf-8", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
            writer.writeheader()
            writer.writerows(rows)

    write_csv(OUT_CSV_IJK, csv_ijk_rows)
    write_csv(OUT_CSV_VERT, csv_vert_rows)
    write_csv(OUT_CSV_SVD, csv_svd_rows)
    write_csv(OUT_CSV_CHAN, csv_chan_rows)

    print(f"\n出力保存先:\n  {OUT_TXT}\n  {OUT_JSON}\n  {OUT_CSV_IJK}\n  {OUT_CSV_VERT}\n  {OUT_CSV_SVD}\n  {OUT_CSV_CHAN}")


if __name__ == "__main__":
    main()
