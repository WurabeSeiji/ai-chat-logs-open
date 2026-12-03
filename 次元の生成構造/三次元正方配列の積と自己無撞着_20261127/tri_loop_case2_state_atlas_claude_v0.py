#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Case 2（N=64、τ=10,000）の保存済み 6 状態の「全状態の地図」（Claude Code 版 v0）。

Antigravity の tri_loop_case2_all_states_atlas_v0.py とは別に作った。あちらは変更していない。

この版の決まり
- 何がどこにあるかを全数で記録するだけにする。既知のパターン（O8 骨格、回転、Fano 直線、
  スピン 2 など）との照合・タグ付けは一切しない。照合は地図ができた後の別の段で行う。
- 番号は、分け方によらないものにだけ振る。
    第 A 層：非ゼロ成分 (i, j, k) そのもの。番号 n = 4096 i + 64 j + k（神の目線の添字）。
    第 B 層：頂点 0..63。
    第 C 層：特異値が揃った「組」（部分空間）。組の中の 1 本ごとの性質は書かない。
            組について書くのは、多重度・特異値・エネルギー・射影の対角（どの添字に
            どれだけ乗っているか）だけで、どれも組の中の基底の取り方によらない。
- 小さい成分・小さい組も、大きいものと同じ扱いで台帳に載せる。「残差」として片づけない。
- 64 を割らない読み（第 C1 層）を基準にする。64 = p × q に割った読み（第 C2 層）は
  「この割り方での見え方」として、2|32、4|16、8|8、16|4、32|2 を同じ扱いで並べる。
  状態を組み立てたときの添字は idx = 8 A + a（tensor_prod_3d）なので、8|8 が
  組み立てに使った割り方に当たる。
- 状態は読むだけで、書き換えない。Tri は 1 回も呼ばない（この版に動的な追跡は無い）。
  種・乱数・摂動・規格化のやり直しは無い。エネルギーは U の二乗和をそのまま使い、
  和が 1 になるかは検算として表示する（割って合わせることはしない）。
- スナップショットの番号 S0..S5 は保存した順の名前で、τ は更新の回数。時間とは読まない。

しきい値（結果を隠さないよう、分布そのものも出力する）
- LEDGER_THR = 1e-12 : 成分の台帳に載せる下限。これより下は個数と二乗和を別に表示する。
- SPEC_FLOOR = 1e-12 : 特異値を記録する下限。これより下は本数と二乗和を別に表示する。
- 組の判定は 2 通り：厳密（相対差 1e-6 以内）と広い（相対差 1e-2 以内）。両方を出す。

入力 : results/tri_loop_n64_tau10000_case2_exact_states.npz
出力 : results/tri_loop_case2_state_atlas_claude_v0.txt
       results/tri_loop_case2_state_atlas_claude_v0.json
       results/state_atlas_claude_v0_components.csv   （第 A 層の全台帳）
       results/state_atlas_claude_v0_persistence.csv  （成分がどの状態で生きているか）
       results/state_atlas_claude_v0_vertices.csv     （第 B 層）
       results/state_atlas_claude_v0_groups.csv       （第 C 層）
"""

import csv
import hashlib
import itertools
import json
import os
import time

import numpy as np

NPZ_PATH = "results/tri_loop_n64_tau10000_case2_exact_states.npz"
OUT_TXT = "results/tri_loop_case2_state_atlas_claude_v0.txt"
OUT_JSON = "results/tri_loop_case2_state_atlas_claude_v0.json"
OUT_CSV_COMP = "results/state_atlas_claude_v0_components.csv"
OUT_CSV_PERS = "results/state_atlas_claude_v0_persistence.csv"
OUT_CSV_VERT = "results/state_atlas_claude_v0_vertices.csv"
OUT_CSV_GRP = "results/state_atlas_claude_v0_groups.csv"

SNAPSHOTS = [
    ("S0", 0, "U_tau0"),
    ("S1", 100, "U_tau100"),
    ("S2", 1000, "U_tau1000"),
    ("S3", 5000, "U_tau5000"),
    ("S4", 6541, "U_tau6541"),
    ("S5", 10000, "U_tau10000"),
]
# 引き継ぎ文書にある、元のログの非ゼロ成分数（|U| > 1e-5）。読み込みの確認に使う。
EXPECTED_NZ_1E5 = {"S0": 512, "S1": 1608, "S2": 1564, "S3": 1588, "S4": 2536, "S5": 2534}

N = 64
LEDGER_THR = 1e-12
SPEC_FLOOR = 1e-12
TOL_STRICT = 1e-6
TOL_WIDE = 1e-2
LEVEL_TOL = 1e-6
COUNT_THRS = [1e-300, 1e-16, 1e-12, 1e-8, 1e-5, 1e-3]
SPLITS = [(2, 32), (4, 16), (8, 8), (16, 4), (32, 2)]
SLOTS = ["I", "J", "K"]


def fmt(x):
    return f"{float(x):.17e}"


def group_desc(vals, tol):
    """降順の値の列を、先頭との相対差が tol 以内のものでまとめる。[(開始, 終了), ...]"""
    groups = []
    i = 0
    n = len(vals)
    while i < n:
        j = i + 1
        while j < n and (vals[i] - vals[j]) <= tol * vals[i]:
            j += 1
        groups.append((i, j))
        i = j
    return groups


class UnionFind:
    def __init__(self, n):
        self.p = list(range(n))

    def find(self, x):
        while self.p[x] != x:
            self.p[x] = self.p[self.p[x]]
            x = self.p[x]
        return x

    def union(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra != rb:
            self.p[max(ra, rb)] = min(ra, rb)


# ---------------------------------------------------------------- 第 A 層：成分
def layer_a_components(U, snap_id):
    absU = np.abs(U)
    total_e = float(np.sum(U * U))
    n_all = U.size
    n_zero = int(np.sum(absU == 0.0))

    # 大きさの分布（10 倍ごと）。しきい値で何を切り落としたかが分かるように全部出す。
    nzmask = absU > 0.0
    exps = np.floor(np.log10(absU[nzmask])).astype(int)
    sq = (U * U)[nzmask]
    hist = []
    for e in sorted(set(exps.tolist()), reverse=True):
        sel = exps == e
        hist.append({"decade": int(e), "count": int(np.sum(sel)), "energy": float(np.sum(sq[sel]))})

    counts = {f">{t:g}": int(np.sum(absU > t)) for t in COUNT_THRS}

    coords = np.argwhere(absU >= LEDGER_THR)  # (i, j, k) の辞書順
    vals = U[coords[:, 0], coords[:, 1], coords[:, 2]]
    ledger_e = float(np.sum(vals * vals))

    # 大きさの段（同じ大きさの成分をまとめる）。符号は別に数える。
    order = np.argsort(-np.abs(vals), kind="stable")
    sorted_abs = np.abs(vals)[order]
    level_of = np.zeros(len(vals), dtype=int)
    levels = []
    for li, (a, b) in enumerate(group_desc(sorted_abs, LEVEL_TOL), start=1):
        idx = order[a:b]
        level_of[idx] = li
        v = vals[idx]
        levels.append({
            "level_id": f"{snap_id}-L{li:04d}",
            "count": int(b - a),
            "abs_max": float(sorted_abs[a]),
            "abs_min": float(sorted_abs[b - 1]),
            "n_positive": int(np.sum(v > 0)),
            "n_negative": int(np.sum(v < 0)),
            "energy": float(np.sum(v * v)),
        })

    rows = []
    for r in range(len(vals)):
        i, j, k = (int(x) for x in coords[r])
        n = 4096 * i + 64 * j + k
        rows.append({
            "snap_id": snap_id,
            "comp_id": f"C{n:06d}",
            "n": n, "i": i, "j": j, "k": k,
            "value": fmt(vals[r]),
            "abs": fmt(abs(vals[r])),
            "level_id": f"{snap_id}-L{level_of[r]:04d}",
        })

    return {
        "total_energy": total_e,
        "norm": float(np.sqrt(total_e)),
        "n_all": n_all,
        "n_exact_zero": n_zero,
        "counts_above": counts,
        "decade_histogram": hist,
        "ledger_count": len(rows),
        "ledger_energy": ledger_e,
        "below_ledger_count": int(n_all - n_zero - len(rows)),
        "below_ledger_energy": float(total_e - ledger_e),
        "n_levels": len(levels),
        "levels": levels,
    }, rows, coords


# ---------------------------------------------------------------- 第 B 層：頂点
def layer_b_vertices(U, coords, snap_id):
    U2 = U * U
    E = [np.sum(U2, axis=(1, 2)), np.sum(U2, axis=(0, 2)), np.sum(U2, axis=(0, 1))]
    cnt = [np.bincount(coords[:, s], minlength=N) for s in range(3)]

    # 連結成分 2 通り
    # (1) 添字 0..63 を 3 つの枠で同じものとみなす（64 点）。
    # (2) 枠ごとに別のものとみなす（3 × 64 = 192 点）。同一視を仮定しない読み。
    uf64 = UnionFind(N)
    uf192 = UnionFind(3 * N)
    for i, j, k in coords:
        i, j, k = int(i), int(j), int(k)
        uf64.union(i, j)
        uf64.union(i, k)
        uf192.union(i, N + j)
        uf192.union(i, 2 * N + k)

    def label_components(uf, n_nodes, active):
        roots = {}
        for x in range(n_nodes):
            if active[x]:
                roots.setdefault(uf.find(x), []).append(x)
        comps = sorted(roots.values(), key=lambda c: (-len(c), c[0]))
        lab = {}
        for ci, members in enumerate(comps, start=1):
            for x in members:
                lab[x] = ci
        return comps, lab

    active64 = [(cnt[0][v] + cnt[1][v] + cnt[2][v]) > 0 for v in range(N)]
    active192 = [cnt[s][v] > 0 for s in range(3) for v in range(N)]
    comps64, lab64 = label_components(uf64, N, active64)
    comps192, lab192 = label_components(uf192, 3 * N, active192)

    def comp_energy64(members):
        m = np.zeros(N, dtype=bool)
        m[members] = True
        return float(np.sum(U2[np.ix_(m, m, m)]))

    cc64 = [{"cc_id": f"{snap_id}-CC{ci:02d}", "n_vertices": len(c),
             "energy": comp_energy64(c), "vertices": [f"V{v:02d}" for v in c]}
            for ci, c in enumerate(comps64, start=1)]

    cc192 = []
    for ci, c in enumerate(comps192, start=1):
        per = [[x - s * N for x in c if s * N <= x < (s + 1) * N] for s in range(3)]
        mi = np.zeros(N, dtype=bool)
        mj = np.zeros(N, dtype=bool)
        mk = np.zeros(N, dtype=bool)
        mi[per[0]] = True
        mj[per[1]] = True
        mk[per[2]] = True
        cc192.append({"cc_id": f"{snap_id}-TC{ci:02d}",
                      "n_I": len(per[0]), "n_J": len(per[1]), "n_K": len(per[2]),
                      "energy": float(np.sum(U2[np.ix_(mi, mj, mk)])),
                      "I": per[0], "J": per[1], "K": per[2]})

    rows = []
    pattern_counts = {}
    for v in range(N):
        pat = "".join(SLOTS[s] if cnt[s][v] > 0 else "-" for s in range(3))
        pattern_counts[pat] = pattern_counts.get(pat, 0) + 1
        rows.append({
            "snap_id": snap_id,
            "vertex_id": f"V{v:02d}",
            "v": v,
            "split8x8_A": v // 8,
            "split8x8_a": v % 8,
            "E_I": fmt(E[0][v]), "E_J": fmt(E[1][v]), "E_K": fmt(E[2][v]),
            "n_I": int(cnt[0][v]), "n_J": int(cnt[1][v]), "n_K": int(cnt[2][v]),
            "slot_pattern": pat,
            "cc64": f"{snap_id}-CC{lab64[v]:02d}" if v in lab64 else "none",
            "tc192_I": f"{snap_id}-TC{lab192[v]:02d}" if v in lab192 else "none",
            "tc192_J": f"{snap_id}-TC{lab192[N + v]:02d}" if (N + v) in lab192 else "none",
            "tc192_K": f"{snap_id}-TC{lab192[2 * N + v]:02d}" if (2 * N + v) in lab192 else "none",
        })

    return {
        "slot_energy_sums": [float(np.sum(e)) for e in E],
        "slot_pattern_counts": pattern_counts,
        "components_64": cc64,
        "components_192": cc192,
    }, rows


# ---------------------------------------------------------------- 第 C 層：組
def subspace_groups(sv, left, right, tol, id_prefix, left_shape, right_shape):
    """
    特異値 sv（降順）、左の基底 left（行数 × 本数）、右の基底 right（本数 × 列数）。
    組ごとに、組の中の基底の取り方によらない量だけを返す。
    left_shape / right_shape は射影の対角を添字ごとに畳むための形。
    """
    r = int(np.sum(sv > SPEC_FLOOR))
    out = []
    for gi, (a, b) in enumerate(group_desc(sv[:r], tol), start=1):
        s = sv[a:b]
        wl = np.sum(left[:, a:b] ** 2, axis=1).reshape(left_shape)   # 和 = 多重度
        wr = np.sum(right[a:b, :] ** 2, axis=0).reshape(right_shape)
        g = {
            "group_id": f"{id_prefix}{gi:03d}",
            "first": a + 1, "last": b,
            "multiplicity": int(b - a),
            "sigma_max": float(s[0]), "sigma_min": float(s[-1]),
            "energy": float(np.sum(s * s)),
            "left_support": int(np.sum(wl > 1e-12)),
            "right_support": int(np.sum(wr > 1e-12)),
        }
        if len(left_shape) == 1:
            g["left_weight"] = [float(x) for x in wl]
        else:
            g["left_marginals"] = [
                [float(x) for x in np.sum(wl, axis=tuple(t for t in range(3) if t != ax))]
                for ax in range(3)]
        if len(right_shape) == 2:
            g["right_marginals"] = [
                [float(x) for x in np.sum(wr, axis=1)],
                [float(x) for x in np.sum(wr, axis=0)]]
        else:
            g["right_marginals"] = [
                [float(x) for x in np.sum(wr, axis=tuple(t for t in range(3) if t != ax))]
                for ax in range(3)]
        out.append(g)
    return out, r


def layer_c1_unfoldings(U, snap_id):
    """64 を割らない読み。枠 I, J, K それぞれで 64 × 4096 に開く。"""
    res = {}
    bases = {}
    for s, name in enumerate(SLOTS):
        M = np.moveaxis(U, s, 0).reshape(N, N * N)
        L, sv, R = np.linalg.svd(M, full_matrices=False)
        strict, r = subspace_groups(sv, L, R, TOL_STRICT, f"{snap_id}-U{name}-s", (N,), (N, N))
        wide, _ = subspace_groups(sv, L, R, TOL_WIDE, f"{snap_id}-U{name}-w", (N,), (N, N))
        res[name] = {
            "singular_values": [float(x) for x in sv],
            "n_alive": r,
            "sum_sq_alive": float(np.sum(sv[:r] ** 2)),
            "sum_sq_below_floor": float(np.sum(sv[r:] ** 2)),
            "groups_strict": strict,
            "groups_wide": wide,
        }
        bases[name] = (L, strict)
    return res, bases


def layer_c2_splits(U, snap_id):
    """64 = p × q に割った読み。idx = q_size * P + Q（P は 0..p-1、Q は 0..q-1）。"""
    res = {}
    for p, q in SPLITS:
        M = U.reshape(p, q, p, q, p, q).transpose(0, 2, 4, 1, 3, 5).reshape(p ** 3, q ** 3)
        L, sv, R = np.linalg.svd(M, full_matrices=False)
        key = f"{p}x{q}"
        strict, r = subspace_groups(sv, L, R, TOL_STRICT, f"{snap_id}-P{key}-s", (p, p, p), (q, q, q))
        wide, _ = subspace_groups(sv, L, R, TOL_WIDE, f"{snap_id}-P{key}-w", (p, p, p), (q, q, q))
        res[key] = {
            "n_values": int(len(sv)),
            "n_alive": r,
            "singular_values_alive": [float(x) for x in sv[:r]],
            "sum_sq_alive": float(np.sum(sv[:r] ** 2)),
            "sum_sq_below_floor": float(np.sum(sv[r:] ** 2)),
            "groups_strict": strict,
            "groups_wide": wide,
        }
    return res


def slot_permutation_symmetry(U):
    """枠の入れ替えに対する対称・反対称の度合い（基底の取り方によらない）。"""
    out = []
    for perm in itertools.permutations(range(3)):
        if perm == (0, 1, 2):
            continue
        V = U.transpose(perm)
        out.append({
            "perm": "".join(SLOTS[x] for x in perm),
            "norm_U_minus_perm": float(np.linalg.norm(U - V)),
            "norm_U_plus_perm": float(np.linalg.norm(U + V)),
        })
    return out


def subspace_overlaps(bases_a, bases_b):
    """隣り合う状態の組どうしの重なり tr(P_a P_b)。組の中の基底の取り方によらない。"""
    out = {}
    for name in SLOTS:
        La, ga = bases_a[name]
        Lb, gb = bases_b[name]
        items = []
        for x in ga:
            A = La[:, x["first"] - 1:x["last"]]
            for y in gb:
                B = Lb[:, y["first"] - 1:y["last"]]
                ov = float(np.sum((A.T @ B) ** 2))
                if ov > 1e-9:
                    items.append({"from": x["group_id"], "to": y["group_id"], "overlap": ov,
                                  "mult_from": x["multiplicity"], "mult_to": y["multiplicity"]})
        out[name] = items
    return out


# ---------------------------------------------------------------- 出力
def write_csv(path, rows):
    if not rows:
        return
    with open(path, "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)


def main():
    t0 = time.time()
    os.makedirs("results", exist_ok=True)
    if not os.path.exists(NPZ_PATH):
        raise FileNotFoundError(f"入力ファイルが見つかりません: {NPZ_PATH}")

    with open(NPZ_PATH, "rb") as f:
        sha_before = hashlib.sha256(f.read()).hexdigest()
    data = np.load(NPZ_PATH)

    lines = []

    def log(s=""):
        print(s, flush=True)
        lines.append(s)

    log("=" * 96)
    log("Case 2 保存済み 6 状態の全状態の地図（Claude Code 版 v0）")
    log(f"入力: {NPZ_PATH}")
    log(f"入力の SHA-256: {sha_before}")
    log("既知のパターンとの照合・タグ付けはしていない。Tri は呼んでいない。状態は読むだけ。")
    log(f"台帳の下限 {LEDGER_THR:g}、特異値の下限 {SPEC_FLOOR:g}、"
        f"組の判定 厳密 {TOL_STRICT:g}／広い {TOL_WIDE:g}（相対差）")
    log("=" * 96)

    atlas = {"input": NPZ_PATH, "input_sha256": sha_before, "snapshots": {}, "overlaps": {}}
    comp_rows_all, vert_rows_all, grp_rows_all = [], [], []
    masks, values, prev_bases, prev_id = {}, {}, None, None

    for snap_id, tau, key in SNAPSHOTS:
        U = data[key]
        U.setflags(write=False)

        log("")
        log("#" * 96)
        log(f"[{snap_id}] 保存キー {key}（更新回数 τ = {tau}）")
        log("#" * 96)

        # ---- 第 A 層
        a, comp_rows, coords = layer_a_components(U, snap_id)
        comp_rows_all.extend(comp_rows)
        masks[snap_id] = np.abs(U) >= LEDGER_THR
        values[snap_id] = U
        nz5 = int(np.sum(np.abs(U) > 1e-5))
        ipr = float(np.sum(U ** 4))
        log("")
        log("[第 A 層：成分]")
        log(f"  二乗和 = {a['total_energy']:.15f}（ノルム {a['norm']:.15f}）")
        log(f"  全 {a['n_all']} 成分のうち、厳密に 0 のもの {a['n_exact_zero']}")
        log("  大きさが次を超える成分の数: " + ", ".join(f"{k}: {v}" for k, v in a["counts_above"].items()))
        log(f"  元のログとの照合（|U| > 1e-5 の数）: {nz5}、引き継ぎ文書の値 {EXPECTED_NZ_1E5[snap_id]}"
            f" → {'一致' if nz5 == EXPECTED_NZ_1E5[snap_id] else '不一致'}")
        log(f"  参加数 1/ΣU^4 = {1.0 / ipr:.2f}")
        log("  大きさの分布（10 のべきごと、個数と二乗和）:")
        for h in a["decade_histogram"]:
            log(f"    1e{h['decade']:+04d} 台: {h['count']:7d} 個, 二乗和 {h['energy']:.6e}")
        log(f"  台帳に載せた成分 {a['ledger_count']} 個、二乗和 {a['ledger_energy']:.15f}")
        log(f"  台帳の下限より小さく 0 でない成分 {a['below_ledger_count']} 個、"
            f"二乗和 {a['below_ledger_energy']:.3e}")
        log(f"  大きさの段（相対差 {LEVEL_TOL:g} 以内を同じ段）: {a['n_levels']} 段")
        show = a["levels"][:60]
        for lv in show:
            log(f"    {lv['level_id']}: {lv['count']:5d} 個（正 {lv['n_positive']}、負 {lv['n_negative']}）, "
                f"|値| = {lv['abs_max']:.12e} .. {lv['abs_min']:.12e}, 二乗和 {lv['energy']:.6e}")
        if a["n_levels"] > len(show):
            log(f"    ...（残り {a['n_levels'] - len(show)} 段は JSON に全記録）")

        # ---- 第 B 層
        b, vert_rows = layer_b_vertices(U, coords, snap_id)
        vert_rows_all.extend(vert_rows)
        log("")
        log("[第 B 層：頂点 0..63]")
        log("  枠ごとの二乗和の合計（I, J, K）: " + ", ".join(f"{x:.15f}" for x in b["slot_energy_sums"]))
        log(f"  どの枠に現れるかの型と頂点の数: {b['slot_pattern_counts']}")
        log(f"  連結成分（3 つの枠の添字を同じものとみなす、64 点）: {len(b['components_64'])} 個")
        for c in b["components_64"]:
            log(f"    {c['cc_id']}: 頂点 {c['n_vertices']:2d} 個, 二乗和 {c['energy']:.12f}, "
                f"{','.join(c['vertices'])}")
        log(f"  連結成分（枠ごとに別のものとみなす、192 点）: {len(b['components_192'])} 個")
        for c in b["components_192"]:
            log(f"    {c['cc_id']}: I {c['n_I']:2d} 個, J {c['n_J']:2d} 個, K {c['n_K']:2d} 個, "
                f"二乗和 {c['energy']:.12f}")
            log(f"        I={c['I']}")
            log(f"        J={c['J']}")
            log(f"        K={c['K']}")
        log("  頂点の台帳（v, 8|8 の割り方での (A,a), 枠ごとの二乗和, 枠ごとの成分数, 型, 連結成分）:")
        for r in vert_rows:
            log(f"    {r['vertex_id']} ({r['split8x8_A']},{r['split8x8_a']}): "
                f"E_I={float(r['E_I']):.6e} E_J={float(r['E_J']):.6e} E_K={float(r['E_K']):.6e} | "
                f"n=({r['n_I']:4d},{r['n_J']:4d},{r['n_K']:4d}) {r['slot_pattern']} "
                f"{r['cc64']} / {r['tc192_I']},{r['tc192_J']},{r['tc192_K']}")

        # ---- 第 C1 層
        c1, bases = layer_c1_unfoldings(U, snap_id)
        log("")
        log("[第 C1 層：64 を割らない読み。枠ごとに 64 × 4096 に開いた特異値と組]")
        for name in SLOTS:
            d = c1[name]
            log(f"  枠 {name}: 下限を超える特異値 {d['n_alive']} 本, "
                f"二乗和 {d['sum_sq_alive']:.15f}, 下限未満の二乗和 {d['sum_sq_below_floor']:.3e}")
            log("    特異値（全 64 本）: " + " ".join(f"{x:.6e}" for x in d["singular_values"]))
            for label, gkey in (("厳密", "groups_strict"), ("広い", "groups_wide")):
                log(f"    組（{label}）: {len(d[gkey])} 組")
                for g in d[gkey]:
                    sup = [f"V{v:02d}" for v, w in enumerate(g["left_weight"]) if w > 1e-12]
                    log(f"      {g['group_id']}: 多重度 {g['multiplicity']:2d}, "
                        f"σ = {g['sigma_max']:.12e} .. {g['sigma_min']:.12e}, 二乗和 {g['energy']:.6e}, "
                        f"乗っている頂点 {g['left_support']} 個")
                    log(f"          {','.join(sup)}")
                    grp_rows_all.append({
                        "snap_id": snap_id, "reading": f"unfold_{name}", "tolerance": label,
                        "group_id": g["group_id"], "multiplicity": g["multiplicity"],
                        "sigma_max": fmt(g["sigma_max"]), "sigma_min": fmt(g["sigma_min"]),
                        "energy": fmt(g["energy"]),
                        "left_support": g["left_support"], "right_support": g["right_support"],
                    })

        # ---- 第 C2 層
        c2 = layer_c2_splits(U, snap_id)
        log("")
        log("[第 C2 層：64 = p × q に割った読み（割り方ごとの見え方。8x8 が組み立てに使った割り方）]")
        for key2, d in c2.items():
            log(f"  割り方 {key2}: 特異値 {d['n_values']} 本のうち下限を超えるもの {d['n_alive']} 本, "
                f"二乗和 {d['sum_sq_alive']:.15f}, 下限未満の二乗和 {d['sum_sq_below_floor']:.3e}")
            for label, gkey in (("厳密", "groups_strict"), ("広い", "groups_wide")):
                log(f"    組（{label}）: {len(d[gkey])} 組")
                for g in d[gkey]:
                    log(f"      {g['group_id']}: 多重度 {g['multiplicity']:3d}, "
                        f"σ = {g['sigma_max']:.12e} .. {g['sigma_min']:.12e}, 二乗和 {g['energy']:.6e}, "
                        f"台の大きさ 左 {g['left_support']} / 右 {g['right_support']}")
                    if label == "厳密":
                        for side, mk in (("左", "left_marginals"), ("右", "right_marginals")):
                            for ax in range(3):
                                log(f"          {side} 枠 {SLOTS[ax]} の重み: "
                                    + " ".join(f"{x:.4f}" for x in g[mk][ax]))
                    grp_rows_all.append({
                        "snap_id": snap_id, "reading": f"split_{key2}", "tolerance": label,
                        "group_id": g["group_id"], "multiplicity": g["multiplicity"],
                        "sigma_max": fmt(g["sigma_max"]), "sigma_min": fmt(g["sigma_min"]),
                        "energy": fmt(g["energy"]),
                        "left_support": g["left_support"], "right_support": g["right_support"],
                    })

        # ---- 枠の入れ替え
        sym = slot_permutation_symmetry(U)
        log("")
        log("[枠の入れ替えに対する対称性]（‖U − 入れ替え‖ が 0 なら対称、‖U + 入れ替え‖ が 0 なら反対称）")
        for srow in sym:
            log(f"  (I,J,K)→({srow['perm']}): ‖U − 入れ替え‖ = {srow['norm_U_minus_perm']:.6e}, "
                f"‖U + 入れ替え‖ = {srow['norm_U_plus_perm']:.6e}")

        # ---- 前の状態の組との重なり
        if prev_bases is not None:
            ov = subspace_overlaps(prev_bases, bases)
            atlas["overlaps"][f"{prev_id}->{snap_id}"] = ov
            log("")
            log(f"[{prev_id} の組と {snap_id} の組の重なり]（第 C1 層の厳密な組。0.01 以上を表示、全部は JSON）")
            for name in SLOTS:
                for it in ov[name]:
                    if it["overlap"] >= 0.01:
                        log(f"  {it['from']}（多重度 {it['mult_from']}）→ {it['to']}（多重度 {it['mult_to']}）: "
                            f"{it['overlap']:.6f}")
        prev_bases, prev_id = bases, snap_id

        atlas["snapshots"][snap_id] = {
            "tau": tau, "key": key,
            "layer_A_components": a,
            "layer_B_vertices": b,
            "layer_C1_unfoldings": c1,
            "layer_C2_splits": c2,
            "slot_permutation_symmetry": sym,
        }

    # ---- 成分がどの状態で生きているか
    ids = [s[0] for s in SNAPSHOTS]
    union = np.zeros((N, N, N), dtype=bool)
    for sid in ids:
        union |= masks[sid]
    ucoords = np.argwhere(union)
    pers_rows = []
    pattern_counts = {}
    for i, j, k in ucoords:
        i, j, k = int(i), int(j), int(k)
        pat = "".join("1" if masks[sid][i, j, k] else "0" for sid in ids)
        pattern_counts[pat] = pattern_counts.get(pat, 0) + 1
        n = 4096 * i + 64 * j + k
        row = {"comp_id": f"C{n:06d}", "n": n, "i": i, "j": j, "k": k, "alive_S0_to_S5": pat}
        for sid in ids:
            row[f"value_{sid}"] = fmt(values[sid][i, j, k])
        pers_rows.append(row)
    atlas["persistence_pattern_counts"] = pattern_counts
    log("")
    log("=" * 96)
    log(f"[成分がどの状態で生きているか]（|U| ≥ {LEDGER_THR:g} を 1。左から S0..S5）")
    log(f"  どれかの状態で生きている成分: {len(pers_rows)} 個")
    for pat, c in sorted(pattern_counts.items(), key=lambda x: (-x[1], x[0])):
        log(f"    {pat}: {c:6d} 個")

    with open(NPZ_PATH, "rb") as f:
        sha_after = hashlib.sha256(f.read()).hexdigest()
    log("")
    log(f"入力の SHA-256（終了時）: {sha_after} → {'変化なし' if sha_after == sha_before else '変化あり'}")
    log(f"完了（所要時間 {time.time() - t0:.2f} 秒）")

    with open(OUT_TXT, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    with open(OUT_JSON, "w", encoding="utf-8") as f:
        json.dump(atlas, f, ensure_ascii=False, indent=1)
    write_csv(OUT_CSV_COMP, comp_rows_all)
    write_csv(OUT_CSV_PERS, pers_rows)
    write_csv(OUT_CSV_VERT, vert_rows_all)
    write_csv(OUT_CSV_GRP, grp_rows_all)

    print("\n出力:")
    for p in (OUT_TXT, OUT_JSON, OUT_CSV_COMP, OUT_CSV_PERS, OUT_CSV_VERT, OUT_CSV_GRP):
        print(f"  {p}")


if __name__ == "__main__":
    main()
