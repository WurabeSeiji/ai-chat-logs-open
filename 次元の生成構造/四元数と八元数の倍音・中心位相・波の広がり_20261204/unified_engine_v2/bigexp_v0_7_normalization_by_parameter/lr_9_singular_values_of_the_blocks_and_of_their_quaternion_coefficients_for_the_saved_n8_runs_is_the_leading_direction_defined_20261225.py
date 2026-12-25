#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""その 9：lr_8 の読出しが形の変わった後でも意味を持つかの確認。保存済みの N = 8 の走行（lr_8 と同じ 8 本、毎歩）について、区画の特異値を直接読む。走行はしない。2026-12-25
理由: lr_8 は 4×4 の区画 B を Σ t[r][c] L(e_r) R(e_c) と書いた係数 t（4×4）の先頭の特異ベクトルを「S³ の上の位置」とした。
     t の特異値が縮退する（先頭が複数等しい）と先頭の向きは一意でなく、その位置から作った m2・m4・固有値は読出しの都合の数になる。
読むもの（区画の重み w = 区画の成分の 2 乗和。重みつき平均）:
  ts1..ts4 : t の特異値の 2 乗の割合（大きい順）。回転の形なら 1,0,0,0。
  bs1..bs4 : 区画 B 自身の特異値の 2 乗の割合（大きい順）。直交行列の倍数なら 1/4 ずつ、階数 1 なら 1,0,0,0。
  k        : t の特異値のうち先頭の 1/2 以上の 2 乗を持つものの個数の重みつき平均（先頭の向きが決まるのは k = 1 のときだけ）。
  pa1..pa4, pu1..pu4 : 先頭の k 本が張る空間への射影を重みで平均した 4×4 行列の固有値（和は k の平均）。縮退していても決まる量。
     全部の区画が同じ空間を持てば 1 が k 個と 0。ばらばらなら k/4 ずつ。
出力: runs/quaternion_level_20261225/s3_readout/sv_<走行>.tsv、summary_sv.txt
使い方: python3 <このファイル>
"""
import importlib
from multiprocessing import Pool
import numpy as np
L8 = importlib.import_module("lr_8_readout_positions_on_s3_for_the_saved_n8_runs_of_the_quaternion_version_blocks_of_the_quaternion_level_20261225"); L7 = L8.L7; PK = L8.PK; SRC = L8.SRC; OUT = L8.OUT; RUNS = L8.RUNS


def one(args):
    run, tau = args; B = L8.blocks8(L7.to_double(PK.read_state(SRC / run / "states" / f"state_tau_{tau:06d}.tri2", 128))); w = (B ** 2).sum(axis=(1, 2)); W = w / w.sum()
    t = np.einsum("rcik,nik->nrc", L7.BASIS, B) / 4; U, S, Vt = np.linalg.svd(t); ts = S ** 2 / np.maximum((S ** 2).sum(axis=1, keepdims=True), 1e-300); bs = np.linalg.svd(B, compute_uv=False) ** 2; bs = bs / np.maximum(bs.sum(axis=1, keepdims=True), 1e-300)
    keep = (ts >= 0.5 * ts[:, :1]).astype(float); Pa = np.einsum("n,nik,nk,njk->ij", W, U, keep, U); Pu = np.einsum("n,nki,nk,nkj->ij", W, Vt, keep, Vt)
    row = dict(tau=tau, k=f"{(W * keep.sum(axis=1)).sum():.9g}"); row.update({f"ts{i + 1}": f"{(W * ts[:, i]).sum():.9g}" for i in range(4)}); row.update({f"bs{i + 1}": f"{(W * bs[:, i]).sum():.9g}" for i in range(4)})
    for nm, P in (("pa", Pa), ("pu", Pu)):
        e = np.sort(np.linalg.eigvalsh(P))[::-1]; row.update({f"{nm}{i + 1}": f"{e[i]:.9g}" for i in range(4)})
    return row


if __name__ == "__main__":
    txt = []
    for run in RUNS:
        with Pool(6) as pool:
            rows = pool.map(one, [(run, t) for t in range(241)], chunksize=8)
        H = list(rows[0]); (OUT / f"sv_{run}.tsv").write_text("\t".join(H) + "\n" + "\n".join("\t".join(str(r[h]) for h in H) for r in rows) + "\n")
        txt.append(f"{run}:"); txt.append("   tau: k | ts1..4 | bs1..4 | pa1..4 | pu1..4")
        for t in (0, 10, 12, 14, 16, 18, 20, 25, 40, 100, 240):
            r = rows[t]; f = lambda p: " ".join(f"{float(r[f'{p}{i}']):.4f}" for i in range(1, 5)); txt.append(f"   {t:3d}: {float(r['k']):.4f} | {f('ts')} | {f('bs')} | {f('pa')} | {f('pu')}")
    print("\n".join(txt)); (OUT / "summary_sv.txt").write_text("\n".join(txt) + "\n")
