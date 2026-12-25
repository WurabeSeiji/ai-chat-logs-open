#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""その 7：保存済みの状態（N = 64）から、S³ の上の位置を読む。4×4 の区画を「左の四元数 a と右の四元数 u」に分け、その互いの内積の分布を取る。走行はしない。2026-12-25
計画: 実験計画_四元数の十字型_…_20261225.md（変更の記録に、この読出しを足した経緯と定義を書く）
問い: 複素数のインフレーション実験では位相が S¹ の上にばらけ、十字の 4 点に山が残った。四元数では位相が S³ の上に分布するか。
定義:
  添字を 2 ビットずつ 3 桁に分ける（i = (i3, i2, i1)、下の桁が i1。j, k も同じ）。桁 l（1, 2, 3）について、ほかの 6 つの桁と j_l を固定した 4×4 の行列
     B[i_l, k_l] = T[i, j, k]
  を「区画」と呼ぶ。区画は桁ごとに 4,096 × 4 = 16,384 個。状態が段の掛け算（段 ⊗ 段 ⊗ 段）なら、桁 l の区画は全部、その段の板 M_{j_l} の定数倍である。
  4×4 の行列は Σ_rc t[r][c] L(e_r) R(e_c) と一通りに書ける（16 個の L(e_r) R(e_c) は直交する。lr_1 の項目 9）。t[r][c] = tr((L(e_r) R(e_c))ᵀ B) / 4。
  B が x ↦ a x u（4 次元の回転の定数倍）なら t = a uᵀ で、階数 1。t の特異値を s1 ≥ s2 ≥ …、特異ベクトルを a（左）、u（右）とする（大きさ 1。a と u を同時に反転しても同じ区画）。
  区画ごと:  重み w = Σ B²、 回転の形の割合 q = s1² / Σ s²（1 なら a x u の形）、 a、u、 角 = acos(|a の実数成分|)、acos(|u の実数成分|)
読むもの（桁 l ごと。重みは w × q、つまり区画のうち a x u の形にあたる分。全部の区画についての和。割り算・平方根・逆余弦はここだけ）:
  rot_share        Σ w q ÷ Σ w（状態のうち、区画が回転の定数倍として読める分の割合）
  m2_u, m4_u       Σ_pq W_p W_q <u_p, u_q>² と <u_p, u_q>⁴（W は和が 1 になるようにした重み）。a についても同じ（m2_a, m4_a）
                   めやす: 全部が 1 点なら m2 = m4 = 1。直交する 4 点に等しい重みなら m2 = m4 = 1/4。S³ に一様なら m2 = 1/4、m4 = 1/8。
                   m2 は 4×4 の行列 Σ W u uᵀ の成分の二乗和に等しい。m4 が十字（1/4）と一様（1/8）を分ける
  y_u1..4, y_a1..4 Σ W u uᵀ（4×4）の固有値（大きい順。和は 1）。a も同じ
  hist_u, hist_a   |<u_p, u_q>| の分布：0 から 1 を 20 に分けた区間ごとの、W_p W_q の和（"0.05:… 0.10:…"。区間の右端で表す）
  real_u, real_a   |実数成分| の分布：0 から 1 を 10 に分けた区間ごとの W の和
取り替えとの関係: 添字 i, k の一斉の直交の取り替えのうち、桁の分け方を保つもの（各桁の 4 次元の回転）では、a と u は一斉に回るだけで、内積の分布と m2・m4 は変わらない。
  実数成分の分布は、L と R を入れ替えない取り替え（x ↦ g x h）のうち共役（h = g^-1）で変わらない。
選択が入っている箇所: 桁の分け方（エンジンの座標の下の桁から 2 ビットずつ）。j を板の番号にしていること。区画を固定する側の添字の座標。重みを w × q にしていること。
精度: 倍精度（大きさ 1 にそろえてから倍精度に直す。1 より十分小さい量を読む読出しではない）。
モード:
  check                      式の状態（lr_2 の段を 3 つ掛けたもの。0・12・240 歩目）で、区画から読んだ値を、位相 4 つから直接計算した値と比べる
  read <走行> [procs=6]      保存済みの状態を読む（走行の途中でも使える。読んだ歩は rows_s3/ に残す）。出力 readout_s3.tsv
"""
import importlib, json, sys, time
from multiprocessing import Pool
import mpmath as mp
import numpy as np
PK = importlib.import_module("packed_lib_product_states_of_2x2x2_levels_state_files_engine_and_readout_20261225"); LR = importlib.import_module("lr_lib_quaternion_level_left_frame_of_the_table_and_right_phase_of_each_plate_states_step_readouts_20261225")
L6 = importlib.import_module("lr_6_cross_n64_three_levels_of_left_frame_right_phase_long_run_with_and_without_seed_engine_and_readout_20261225"); OUT = L6.OUT; N = 64
BASIS = np.array([[np.array(LR.QL.L(LR.UNIT[r]), dtype=float) @ np.array(LR.R(LR.UNIT[c]), dtype=float) for c in range(4)] for r in range(4)])      # [r, c, i, k]


def blocks(A, l):
    """N×N×N（倍精度）→ 桁 l の区画 (16384, 4, 4)。軸 (i3,i2,i1,j3,j2,j1,k3,k2,k1) のうち i_l, k_l を最後に回す"""
    X = A.reshape((4,) * 9); il, kl = 3 - l, 9 - l; rest = [a for a in range(9) if a not in (il, kl)]; return np.transpose(X, rest + [il, kl]).reshape(-1, 4, 4)


def pair_stats(V, W):
    """単位ベクトル V（n×4）と重み W（和 1）→ m2, m4, |内積| の 20 区間の分布"""
    m2 = m4 = 0.0; hist = np.zeros(20)
    for s in range(0, len(V), 2048):
        C = np.abs(V[s:s + 2048] @ V.T); WW = W[s:s + 2048, None] * W[None, :]; C2 = C * C; m2 += (WW * C2).sum(); m4 += (WW * C2 * C2).sum(); hist += np.bincount(np.minimum((C * 20).astype(int), 19).ravel(), weights=WW.ravel(), minlength=20)
    return m2, m4, hist


def s3_numbers(A):
    row = {}
    for l in (1, 2, 3):
        B = blocks(A, l); w = (B ** 2).sum(axis=(1, 2)); t = np.einsum("rcik,nik->nrc", BASIS, B) / 4; U, S, Vt = np.linalg.svd(t); q = np.where(w > 0, S[:, 0] ** 2 / np.maximum((S ** 2).sum(axis=1), 1e-300), 0.0)
        a, u = U[:, :, 0], Vt[:, 0, :]; wq = w * q; W = wq / wq.sum(); row[f"d{l}_rot_share"] = f"{wq.sum() / w.sum():.12g}"
        for nm, V in (("u", u), ("a", a)):
            m2, m4, hist = pair_stats(V, W); e = np.sort(np.linalg.eigvalsh((V * W[:, None]).T @ V))[::-1]; real = np.bincount(np.minimum((np.abs(V[:, 0]) * 10).astype(int), 9), weights=W, minlength=10)
            row[f"d{l}_m2_{nm}"] = f"{m2:.12g}"; row[f"d{l}_m4_{nm}"] = f"{m4:.12g}"; row.update({f"d{l}_y_{nm}{i + 1}": f"{e[i]:.9g}" for i in range(4)})
            row[f"d{l}_hist_{nm}"] = " ".join(f"{(b + 1) / 20:.2f}:{h:.6g}" for b, h in enumerate(hist)); row[f"d{l}_real_{nm}"] = " ".join(f"{(b + 1) / 10:.1f}:{h:.6g}" for b, h in enumerate(real))
    return row


def to_double(T):
    mp.mp.prec = 128; n = mp.sqrt(mp.fsum(v * v for v in T.flat)); return np.array([float(v / n) for v in T.flat]).reshape(T.shape)


def read_one(args):
    name, tau = args; d = OUT / name; rp = d / "rows_s3" / f"tau_{tau:06d}.json"
    if rp.exists():
        return json.loads(rp.read_text())
    row = dict(tau=tau); row.update(s3_numbers(to_double(PK.read_state(d / "states" / f"state_tau_{tau:06d}.tri2", 128)))); rp.write_text(json.dumps(row)); return row


def read(name, procs):
    d = OUT / name; (d / "rows_s3").mkdir(parents=True, exist_ok=True); now = time.time(); done = (d / "done.json").exists()
    taus = sorted(int(p.stem.split("_")[-1]) for p in (d / "states").glob("*.tri2") if done or now - p.stat().st_mtime > 120)
    with Pool(procs) as pool:
        rows = pool.map(read_one, [(name, t) for t in taus], chunksize=1)
    H = list(rows[0]); (d / "readout_s3.tsv").write_text("\t".join(H) + "\n" + "\n".join("\t".join(str(r[h]) for h in H) for r in rows) + "\n"); print(name, "read", len(rows), "states; last tau", taus[-1], flush=True)


def check():
    """式の状態で確かめる：区画から読んだ rot_share, m2, m4 と、位相 4 つから直接計算した値"""
    D = OUT / "check_of_the_s3_readout"; D.mkdir(parents=True, exist_ok=True); txt = []; bad = 0; Us = L6.formula_levels("BS", 240, 640)
    for tau in (0, 12, 240):
        mp.mp.prec = 640; U = Us[tau]; H = L6.level_of(U); A = to_double(L6.Q3.product([H, H, H])); r = s3_numbers(A)
        w = np.array([float(mp.fsum(c * c for c in u)) for u in U]); w = w / w.sum(); V = np.array([[float(c) for c in u] for u in U]); V = V / np.linalg.norm(V, axis=1)[:, None]; C = V @ V.T
        want = dict(m2_u=(np.outer(w, w) * C ** 2).sum(), m4_u=(np.outer(w, w) * C ** 4).sum(), m2_a=(w ** 2).sum(), m4_a=(w ** 2).sum())
        for l in (1, 2, 3):
            dif = max(abs(float(r[f"d{l}_{k}"]) - v) for k, v in want.items()); rs = abs(float(r[f"d{l}_rot_share"]) - 1); ok = dif < 1e-9 and rs < 1e-9; bad += not ok
            txt.append(f"{'OK ' if ok else 'NG '} BS tau {tau} digit {l}: rot_share - 1 = {rs:.2g}; m2_u {r[f'd{l}_m2_u']} m4_u {r[f'd{l}_m4_u']} m2_a {r[f'd{l}_m2_a']} m4_a {r[f'd{l}_m4_a']}; largest difference from the values computed from the four phases {dif:.2g} (wanted m2_u {want['m2_u']:.12g}, m4_u {want['m4_u']:.12g}, m2_a = m4_a {want['m2_a']:.12g})")
    rng_free = np.array([[np.cos(0.1 * n + 0.3 * c * n) for c in range(4)] for n in range(1, 4001)]); rng_free /= np.linalg.norm(rng_free, axis=1)[:, None]; m2, m4, _ = pair_stats(rng_free, np.full(4000, 1 / 4000))
    txt.append(f"   for reference only (not a check): 4,000 unit vectors from cosines of fixed arguments (no random numbers), equal weights: m2 {m2:.6f}, m4 {m4:.6f} (uniform on S3 would give 0.25 and 0.125)")
    txt.append("ALL PASSED" if not bad else f"FAILED: {bad}"); print("\n".join(txt)); (D / "check.txt").write_text("\n".join(txt) + "\n"); sys.exit(1 if bad else 0)


if __name__ == "__main__":
    if sys.argv[1] == "check":
        check()
    assert sys.argv[1] == "read"; read(sys.argv[2], next((int(a[6:]) for a in sys.argv[3:] if a.startswith("procs=")), 6))
