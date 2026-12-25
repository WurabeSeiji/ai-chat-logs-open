#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""その 8：午前の四元数版の保存済みの走行（N = 8、240 歩、毎歩保存）を、S³ の上の位置の読出し（lr_7 と同じ定義）で読む。走行はしない。2026-12-25
対象: runs/quaternion_level_20261225/ の HE・HS・HL × c14 と、HT・HC・HE・HS・HL × none（どれも N = 8、1,024 ビット）。
     状態の組み方は 配列 1（最下位の 1 ビット）⊗ 四元数の段（上の 2 ビット）。板は四元数の左掛け L(q_j) で置いた（左に枠・右に位相の置き方ではない）。
区画: 四元数の段の添字 (i_H, k_H) についての 4×4 の行列。固定するのは j_H（4 通り）と、配列 1 の側の 3 つのビット（8 通り）。区画は 32 個。
読むもの: lr_7 の s3 と同じ（回転の形として読める分の割合 rot_share、左の四元数 a・右の四元数 u の内積の 2 乗・4 乗の重みつき平均 m2・m4、Σ W v vᵀ の固有値、|内積| の分布、|実数成分| の分布）。
  あわせて、区画の大きさの割合の上位 4 つ（w1..w4、32 個のうち）と、実質の個数 1 ÷ Σ(割合)²（blocks）。
  めやす: 全部が 1 点なら m2 = m4 = 1。直交する 4 点に等しい重みなら 1/4 と 1/4。S³ に一様なら 1/4 と 1/8。
  置いた形（板 = L(q_j)）では右の四元数 u は全部 1（1 点）で、位置を持つのは左の a = q_j の向きである。
選択が入っている箇所: lr_7 と同じ（桁の分け方、j を板の番号にしていること、重み）。倍精度で読む。
出力: runs/quaternion_level_20261225/s3_readout/s3_<走行>.tsv、summary.txt
使い方: python3 <このファイル>
"""
import importlib
from multiprocessing import Pool
import numpy as np
L7 = importlib.import_module("lr_7_readout_positions_on_s3_blocks_of_4x4_as_left_and_right_quaternions_distribution_of_their_mutual_inner_products_20261225"); PK = L7.PK; QL = L7.LR.QL
SRC = QL.OUT; OUT = SRC / "s3_readout"; RUNS = [f"{s}__n8__c14__1024bit" for s in ("HE", "HS", "HL")] + [f"{s}__n8__none__1024bit" for s in ("HT", "HC", "HE", "HS", "HL")]


def blocks8(A):
    """8×8×8 → 32 個の 4×4。軸は (i_H, i_A, j_H, j_A, k_H, k_A)。i_H と k_H を最後に回す"""
    return np.transpose(A.reshape(4, 2, 4, 2, 4, 2), (1, 2, 3, 5, 0, 4)).reshape(-1, 4, 4)


def numbers(A):
    B = blocks8(A); w = (B ** 2).sum(axis=(1, 2)); t = np.einsum("rcik,nik->nrc", L7.BASIS, B) / 4; U, S, Vt = np.linalg.svd(t); q = np.where(w > 0, S[:, 0] ** 2 / np.maximum((S ** 2).sum(axis=1), 1e-300), 0.0)
    a, u = U[:, :, 0], Vt[:, 0, :]; wq = w * q; W = wq / wq.sum(); ws = np.sort(w / w.sum())[::-1]; row = dict(rot_share=f"{wq.sum() / w.sum():.12g}", blocks=f"{1 / (ws ** 2).sum():.9g}"); row.update({f"w{i + 1}": f"{ws[i]:.9g}" for i in range(4)})
    for nm, V in (("u", u), ("a", a)):
        m2, m4, hist = L7.pair_stats(V, W); e = np.sort(np.linalg.eigvalsh((V * W[:, None]).T @ V))[::-1]; real = np.bincount(np.minimum((np.abs(V[:, 0]) * 10).astype(int), 9), weights=W, minlength=10)
        row[f"m2_{nm}"] = f"{m2:.12g}"; row[f"m4_{nm}"] = f"{m4:.12g}"; row.update({f"y_{nm}{i + 1}": f"{e[i]:.9g}" for i in range(4)}); row[f"hist_{nm}"] = " ".join(f"{(b + 1) / 20:.2f}:{h:.6g}" for b, h in enumerate(hist)); row[f"real_{nm}"] = " ".join(f"{(b + 1) / 10:.1f}:{h:.6g}" for b, h in enumerate(real))
    return row


def one(args):
    run, tau = args; row = dict(tau=tau); row.update(numbers(L7.to_double(PK.read_state(SRC / run / "states" / f"state_tau_{tau:06d}.tri2", 128)))); return row


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True); txt = []
    for run in RUNS:
        with Pool(6) as pool:
            rows = pool.map(one, [(run, t) for t in range(241)], chunksize=8)
        H = list(rows[0]); (OUT / f"s3_{run}.tsv").write_text("\t".join(H) + "\n" + "\n".join("\t".join(str(r[h]) for h in H) for r in rows) + "\n"); g = lambda k: np.array([float(r[k]) for r in rows])
        txt.append(f"{run}:"); txt.append("   tau: rot_share | m2_a m4_a | m2_u m4_u | blocks | y_a1..4")
        for t in (0, 5, 10, 12, 14, 16, 18, 20, 25, 30, 40, 60, 100, 150, 200, 239, 240):
            r = rows[t]; txt.append(f"   {t:3d}: {float(r['rot_share']):.6f} | {float(r['m2_a']):.4f} {float(r['m4_a']):.4f} | {float(r['m2_u']):.4f} {float(r['m4_u']):.4f} | {float(r['blocks']):.3f} | " + " ".join(f"{float(r[f'y_a{i}']):.4f}" for i in range(1, 5)))
        txt.append(f"   steps 40 to 240: rot_share from {g('rot_share')[40:].min():.6f} to {g('rot_share')[40:].max():.6f}; m4_a from {g('m4_a')[40:].min():.4f} to {g('m4_a')[40:].max():.4f} (mean {g('m4_a')[40:].mean():.4f}); m4_u from {g('m4_u')[40:].min():.4f} to {g('m4_u')[40:].max():.4f} (mean {g('m4_u')[40:].mean():.4f}); blocks from {g('blocks')[40:].min():.3f} to {g('blocks')[40:].max():.3f}")
    print("\n".join(txt)); (OUT / "summary.txt").write_text("\n".join(txt) + "\n")
