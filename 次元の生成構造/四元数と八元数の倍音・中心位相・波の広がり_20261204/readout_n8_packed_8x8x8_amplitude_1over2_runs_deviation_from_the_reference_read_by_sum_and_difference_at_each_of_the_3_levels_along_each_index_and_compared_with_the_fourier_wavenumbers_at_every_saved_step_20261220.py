#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""読出し：ギチギチ 8×8×8（振幅 1/2）の走行の、基準走行からのずれを、フーリエ変換を使わずに「2×2×2 を 1×1×1 と読む」段ごとの和と差で読み、
同じずれを添字方向のフーリエ変換で読んだ値（12/20 午後の読出しと同じ量）と並べて、どこが同じでどこが違うかを全ての保存歩で出す。2026-12-20

段ごとの読み（私が置いた定義。木原さんの「2×2×2 を 1 つの 1×1×1 と読む繰り返し」を 1 本の添字に当てたもの）:
  添字 n = 0〜7 を n = b0 + 2 b1 + 4 b2 と書く。段 0 = 隣り合う 2 マス（2×2×2 の中）、段 1 = 隣り合う 2 つの 2×2×2（4×4×4 の中）、段 2 = 2 つの 4×4×4。
  各段で「和」か「差」を取る。1 本の添字で 2³ = 8 通り。成分の名前 s = s0 + 2 s1 + 4 s2（s_L = 1 なら段 L で差）。係数は ±1 だけ（(−1)^(b0 s0 + b1 s1 + b2 s2)）。
  3 本の添字で 8³ = 512 成分 W(si, sj, sk)。実数で、位相を持たない。円周も「配列全体を 1 周期とする波」も置かない。
  Q_d(s) = 添字 d の成分 s について、ほかの 2 本の成分で W² を足した量。割り算（正規化）はしない。
フーリエの読み（午後の読出しと同じ）: 3 本の添字を長さ 8 の 1 周期として離散フーリエ変換した F の、P_d(k) = ほかの 2 本の波数で |F|² を足した量。
比べ方: 差を取る一番上の段でまとめると、どちらの読みも同じ部分空間になる（式の上で等しい）。
     まとめ方: 差なし = {s = 0} ↔ {k = 0}、段 0 だけ = {s = 1} ↔ {k = 4}、段 1 が一番上 = {s = 2, 3} ↔ {k = 2, 6}、段 2 が一番上 = {s = 4..7} ↔ {k = 1, 3, 5, 7}。
     違いが出るのは、まとめの中の分け方（s = 2 と 3、s = 4〜7 ／ k = 1 と 3 など）だけ。
読む量: ずれ d_c = r_c（種あり）− r_c（同じ歩の基準）。r_c = 物差しのマス (7,7,7) との比（午後の読出しと同じ。1024 ビットで引いてから倍精度）。
  割り算（物差しのマスとの比）、和と差、フーリエ変換、2 乗和はこの読出しの中だけで使う。状態には何も入れない。乱数は使わない。走行はしない。
使い方:
  python3 このファイル test   基準の走行（τ = 0, 1, 2000, 4000）で 0 でない成分が s = 0, 1 だけの 4 個であること、マス 1 つだけのずれで 512 成分が全部同じ大きさになること、
                              種ありの τ = 0, 1000, 3000 でまとめの値が 2 つの読みで一致することを確かめる。出力: results/<このファイル名>_test.txt
  python3 このファイル run    種ありの 2 本を全ての保存歩で読む。出力: results/<このファイル名>_equal_eps.tsv、_different_eps.tsv、.txt
"""
import hashlib, importlib.util, pathlib, sys, time
import numpy as np
sys.set_int_max_str_digits(0)
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
_spec = importlib.util.spec_from_file_location("readout_afternoon", HERE / "readout_n8_packed_8x8x8_amplitude_1over2_runs_to_40000_wavenumbers_along_the_indices_of_the_deviation_from_the_reference_run_and_phases_of_all_262144_pairs_of_cells_sum_on_the_8_lattice_points_at_every_saved_step_20261220.py")
A = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(A)
OUT = HERE / "results" / pathlib.Path(__file__).stem
N = 8
H = np.array([[(-1) ** bin(s & n).count("1") for n in range(N)] for s in range(N)], dtype=float)   # 段ごとの和と差（係数は ±1）
GROUPS = {"none": ([0], [0]), "level0_only": ([1], [4]), "level1_top": ([2, 3], [2, 6]), "level2_top": ([4, 5, 6, 7], [1, 3, 5, 7])}   # (s の組, k の組)


def nested(X):
    """W(si, sj, sk) と Q_d(s)。"""
    W = np.einsum("ai,bj,ck,ijk->abc", H, H, H, X)
    W2 = W ** 2
    return {"i": W2.sum(axis=(1, 2)), "j": W2.sum(axis=(0, 2)), "k": W2.sum(axis=(0, 1))}, W


def fourier(X):
    F2 = np.abs(np.fft.fftn(X)) ** 2
    return {"i": F2.sum(axis=(1, 2)), "j": F2.sum(axis=(0, 2)), "k": F2.sum(axis=(0, 1))}


def grouped(Q, P):
    return {d: {g: (float(Q[d][s].sum()), float(P[d][k].sum())) for g, (s, k) in GROUPS.items()} for d in "ijk"}


def deviation(name, tau, ref=None):
    ref = ref or A.ratios(A.REF, tau)
    r = A.ratios(name, tau)
    return A.to_array({c: r[c] - ref[c] for c in A.CELLS})


def test():
    txt = []; ok = True
    txt.append("TEST 1: reference run without seed, the state itself (not a deviation)")
    for tau in (0, 1, 2000, 4000):
        Q, W = nested(A.to_array(A.ratios(A.REF, tau)))
        nz = sorted(map(tuple, np.argwhere(np.abs(W) > 1e-9).tolist()))
        good = len(nz) == 4 and all(max(t) <= 1 for t in nz)
        ok = ok and good
        txt.append(f"   tau = {tau}: nonzero components {len(nz)} of 512 at (si, sj, sk) = {nz}, values {[float(W[t]) for t in nz]}   only levels 0: {good}")
    txt.append("TEST 2: deviation in one cell only (built here, value 1/16 at cell (3, 5, 6)): all 512 components have the same magnitude in both readings")
    X = np.zeros((N, N, N)); X[3, 5, 6] = 1 / 16
    Q, W = nested(X); P = fourier(X)
    good = np.allclose(np.abs(W), 1 / 16) and all(np.allclose(P[d], P[d][0]) for d in "ijk") and np.allclose(Q["i"], P["i"])
    ok = ok and good
    txt.append(f"   |W| all equal to 1/16: {bool(np.allclose(np.abs(W), 1 / 16))}   Q_i(s) = {Q['i'].tolist()}   P_i(k) = {[round(float(v), 12) for v in P['i']]}   passed: {bool(good)}")
    txt.append("TEST 3: seeded runs, the sums over the groups agree between the two readings (relative difference)")
    for name in A.SEEDED:
        for tau in (0, 1000, 3000):
            X = deviation(name, tau); Q, _ = nested(X); G = grouped(Q, fourier(X))
            worst = max(abs(q - p) / max(abs(q), 1e-300) for d in "ijk" for q, p in G[d].values() if max(abs(q), abs(p)) > 0)
            pars = abs(sum(Q["i"]) - 512 * float((X ** 2).sum())) / sum(Q["i"])
            good = worst < 1e-9 and pars < 1e-12; ok = ok and good
            txt.append(f"   {name} tau = {tau}: largest relative difference of a group sum {worst:.2g}   sum of all W^2 against 512 x sum of d^2: {pars:.2g}   passed: {good}")
    txt.append("ALL TESTS PASSED: " + str(bool(ok)))
    pathlib.Path(str(OUT) + "_test.txt").write_text("\n".join(txt) + "\n", encoding="utf-8")
    print("\n".join(txt))


def run():
    t0 = time.time()
    taus = A.taus_saved(A.REF)
    head = ["tau"] + [f"Q_{d}_{s}" for d in "ijk" for s in range(8)] + [f"P_{d}_{k}" for d in "ijk" for k in range(8)] + ["largest_relative_difference_of_group_sums"]
    files = {name: open(str(OUT) + "_" + A.SHORT[name] + ".tsv", "w", encoding="utf-8") for name in A.SEEDED}
    for f in files.values():
        f.write("\t".join(head) + "\n")
    worst_all = {name: 0.0 for name in A.SEEDED}
    for n, tau in enumerate(taus):
        ref = A.ratios(A.REF, tau)
        for name in A.SEEDED:
            if tau not in SAVED[name]:
                continue
            X = deviation(name, tau, ref); Q, _ = nested(X); P = fourier(X); G = grouped(Q, P)
            worst = max((abs(q - p) / abs(q) for d in "ijk" for q, p in G[d].values() if abs(q) > 0), default=0.0)
            worst_all[name] = max(worst_all[name], worst)
            files[name].write("\t".join([str(tau)] + [f"{Q[d][s]:.12e}" for d in "ijk" for s in range(8)] + [f"{P[d][k]:.12e}" for d in "ijk" for k in range(8)] + [f"{worst:.3e}"]) + "\n")
        if n % 500 == 0:
            print(f"tau {tau}  {time.time() - t0:.0f} s", flush=True)
    for f in files.values():
        f.close()
    txt = [f"saved steps read: {len(taus)} (tau = {taus[0]}..{taus[-1]})", "columns: " + ", ".join(head),
           "component s of the nested reading: s = s0 + 2 s1 + 4 s2, s_L = 1 means the difference is taken at level L (level 0 = neighbouring cells, level 1 = neighbouring 2x2x2, level 2 = the two 4x4x4)",
           "groups (s | k): " + "; ".join(f"{g}: {s} | {k}" for g, (s, k) in GROUPS.items())]
    txt += [f"largest relative difference of a group sum between the two readings over all steps, {name}: {w:.3g}" for name, w in worst_all.items()]
    txt += ["", "program sha256: " + hashlib.sha256(pathlib.Path(__file__).read_bytes()).hexdigest(), time.strftime("run at %Y-%m-%d %H:%M:%S") + f", {time.time() - t0:.0f} s"]
    pathlib.Path(str(OUT) + ".txt").write_text("\n".join(txt) + "\n", encoding="utf-8")
    print("\n".join(txt))


if __name__ == "__main__":
    if sys.argv[1] == "run":
        SAVED = {name: set(A.taus_saved(name)) for name in A.SEEDED}
    {"test": test, "run": run}[sys.argv[1]]()
