#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""解析：全位置に詰めた状態に種を入れたとき、2 歩ごとにたまる遅いずれは、2×2×2 の塊の位相を回しているのか、形を崩しているのか。2026-12-22
新しい走行はしない。12/19 の遅い流れの式（64 変数の縮約、2 次の項）と、12/19 の保存済みの N = 8 の走行（偶数歩だけ）を使う。乱数は使わない。

読み方（この解析で置いた定義。選択であって、導出ではない）:
  塊の回転 ＝ 塊の 3 つの添字の対 (0,1) を、それぞれ角 α（i）、β（j）、γ（k）だけ直交回転させること。大きさと形は変わらない。
  形の崩れ ＝ 大きさの変更でも、この 3 つの回転でもない残り。
A. 厳密（整数）：配列 1 = (-1)^(i+ij+jk)。変位 u（T = 配列 1 × (1+u)）を 8 つの符号模様 (-1)^(S) に展開すると、
   大きさ = 1、回転 i・j・k = それぞれ 1 つの模様、崩れ = 残りの 4 つの模様、に直交して分かれることを確かめる。
   28 対の位相が 45° の奇数倍であること、3 マスの対の次数の和の偶奇から、全対の位相が次数に比例して動く（m δ）ことは δ = 0 でしか成り立たないことを確かめる。
B. 式：dA/ds = J Q(A)（12/19）を解き、塊の 8 つの型（各添字の対が、対 0 か、ほかの対か）ごとに、s = 0 からの変化を回転と崩れに分ける。
   一方向に進むか（向きを変えた回数）、回転の割合（二乗和の比）、背景の塊（型 ooo）との差を書く。m = 3, 31。
   全体の読み方の取り替え（全体の基底の取り替え gl(4) × so(4) と大きさ）の方向への成分と、残りも書く。
C. 走行：N = 8 の保存済みの状態で、各塊に「回転させた配列 1」を最もよく重ねる角 α β γ を求め（角 0 から始める交互の閉じた式、歩の順に前の答えから続ける）、
   重なり（1 なら回転だけ、1 未満は形の崩れ）と、角の歩ごとの変化を書く。
D. 集計：塊どうしの差が動くか、角の動く幅。
割り算：重なりの計算の大きさの比と、変位の定義だけ。
出力: results/<このファイル名>.txt、_flow_m<m>_<種>.tsv、_run_<種>.tsv
"""
import importlib.util, itertools, pathlib, sys
import numpy as np

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / "results" / pathlib.Path(__file__).stem


def mod(name, fn):
    sp = importlib.util.spec_from_file_location(name, HERE / fn)
    m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m)
    return m


SF = mod("slowflow", "analysis_packed_state_with_seeds_on_pair_0_slow_flow_from_the_quadratic_term_of_the_two_step_map_on_the_19_unchanged_directions_predicted_beat_period_and_blow_up_for_m_3_31_255_20261219.py")
RED = SF.A0
Q = RED.Q
BITS = list(itertools.product((0, 1), repeat=3))
A1 = np.array(RED.ARRAY1).reshape(2, 2, 2)
GEN = np.array([[0, -1], [1, 0]])                      # d/dθ of [[cos,-sin],[sin,cos]] at 0
TYPES = list(itertools.product((0, 1), repeat=3))      # 0: 対 0、1: ほかの対
TN = {t: "".join("so"[x] for x in t) for t in TYPES}   # s = 対 0、o = ほか


def act(M, T, ax):
    return np.moveaxis(np.tensordot(M, T, axes=(1, ax)), 0, ax)


CHI = {S: np.array([(-1) ** (S[0] * i + S[1] * j + S[2] * k) for i, j, k in BITS]).reshape(2, 2, 2) for S in BITS}
ROT = [act(GEN, A1, ax) * A1 for ax in range(3)]       # 回転の変位 u（A1 = ±1 なので割り算と掛け算は同じ）
lab = lambda S: "".join(n for n, b in zip("ijk", S) if b) or "1"


def part_a(txt):
    ok = all(A1[i, j, k] == (-1) ** (i + i * j + j * k) for i, j, k in BITS)
    txt.append(f"A. array 1 = (-1)^(i+ij+jk): {ok}")
    rs = {}
    for ax, u in enumerate(ROT):
        co = {S: int((CHI[S] * u).sum()) for S in BITS}
        nz = {S: v for S, v in co.items() if v}
        rs[ax] = nz
        txt.append(f"   rotation of index {'ijk'[ax]}: u = " + ", ".join(f"{v // 8:+d} x (-1)^({'+'.join(lab(S))})" for S, v in nz.items()))
    used = {S for d in rs.values() for S in d} | {(0, 0, 0)}
    global DEF
    DEF = [S for S in BITS if S not in used]
    txt.append("   size: pattern 1;  change of shape: patterns " + ", ".join("+".join(lab(S)) for S in DEF) + f"  (1 + 3 + {len(DEF)} = 8, orthogonal)")
    f = A1.ravel()
    odd = {(1, 1): 1, (-1, 1): 3, (-1, -1): 5, (1, -1): 7}
    ms = {(a, b): odd[f[a], f[b]] for a, b in itertools.combinations(range(8), 2)}
    bad = sum((ms[a, b] + ms[b, c] - ms[a, c]) % 2 == 0 for a, b, c in itertools.combinations(range(8), 3))
    dl = lambda a, b: f[a] * f[b]      # dφ_ab = (T_a T_b)(u_b - u_a)/2 → u_b - u_a = 2 m δ T_a T_b
    M = []
    for a, b in ms:
        row = np.zeros(9, int); row[b], row[a], row[8] = 1, -1, -2 * ms[a, b] * dl(a, b)
        M.append(row)
    import sympy as sp
    ns = sp.Matrix(M).nullspace()
    txt.append(f"   28 pair phases are odd multiples of 45 deg; triples of cells for which the orders could add up (even defect): {bad} of 56;"
               f"  solutions of 'every pair phase moves by order x delta' (u, delta): dimension {len(ns)}, with delta = {[str(v[8]) for v in ns]}")


def split(u):                                           # u: 2×2×2 → 大きさ、角 3 つ、崩れ 4 つ
    c = np.array([(u * CHI[(0, 0, 0)]).sum() / 8] + [(u * r).sum() / 8 for r in ROT] + [(u * CHI[S]).sum() / 8 for S in DEF])
    return c


def block_u(vec, t):
    g = np.zeros((2, 2, 2))
    for i, j, k in BITS:
        key = (2 * t[0] + i, 2 * t[1] + j, 2 * t[2] + k)
        g[i, j, k] = 0.0 if key == RED.RULER else vec[SF.POS[key]]
    return g


def gauge_basis(m):
    w = np.sqrt(np.array([1, 1, m, m], float))
    y0 = np.zeros((4, 4, 4))
    for k, v in RED.base().items():
        y0[k] = v
    cols = [np.ones((4, 4, 4))]
    W = w[:, None, None] * w[None, :, None] * w[None, None, :]
    z = y0 * W                                          # 重み込みの普通の 4×4×4 の配列
    for a in range(4):
        for b in range(4):
            X = np.zeros((4, 4)); X[a, b] = 1
            cols.append((act(X, z, 0) - act(X.T, z, 2)) / z)
            if a < b:
                cols.append(act(X - X.T, z, 1) / z)
    G = np.array([(c - c[RED.RULER]) for c in cols[1:]])  # 物差しのマスで u = 0
    M = np.array([[g[k] for k in SF.FREE] for g in G]).T
    U, S, _ = np.linalg.svd(M, full_matrices=False)
    return U[:, S > 1e-9 * S[0]]


def turns(x):
    d = np.diff(x); tol = 1e-9 * max(np.abs(x).max(), 1e-300)
    s = np.sign(d[np.abs(d) > tol * 1e-3])
    return int((s[1:] != s[:-1]).sum())


def part_b(txt):
    for m in (3, 31):
        J, E, B, rank = SF.build(m)
        G = gauge_basis(m)
        in19 = np.linalg.matrix_rank(np.hstack([E, G]), tol=1e-7)
        txt.append(f"\nB. m = {m} (N = {2 * m + 2}): directions unchanged by the linear part {rank}; changes of reading of the whole (basis changes) {G.shape[1]}; rank of both together {in19}")
        for name, v3 in SF.DIRS.items():
            sol = SF.flow(E, J, B, v3, 2000.0 * (m / 3) ** 3)
            send = sol.t[-1]
            ss = np.linspace(0, send, 40001)
            A = E @ sol.sol(ss)
            w = A[SF.POS[(2, 3, 2)]]
            tn = [n for n in range(1, len(ss) - 1) if (w[n] - w[n - 1]) * (w[n + 1] - w[n]) < 0]
            nT = tn[1]
            marks = [("s_T/2", tn[0]), ("s_T", nT), ("0.9 s*", int(.9 * 40000)), ("0.99 s*", int(.99 * 40000))]
            txt.append(f"  seed {name}: s_T = {ss[nT]:.4f}, s* = {send:.4f}.  A = u/eps; angles in units of eps rad; change from s = 0")
            D = A - A[:, :1]
            for l, n in marks:
                d = D[:, n]; g = G @ (G.T @ d)
                txt.append(f"    whole state at {l:8s}: |change| = {np.linalg.norm(d):.5e}, part along changes of reading of the whole {np.linalg.norm(g)**2/np.linalg.norm(d)**2:.4f}, rest {1-np.linalg.norm(g)**2/np.linalg.norm(d)**2:.4f}")
            C = {}
            step = 40
            for t in TYPES:
                C[t] = np.array([split(block_u(A[:, n], t)) for n in range(0, 40001, step)])
            with open(f"{OUT}_flow_m{m}_{name}.tsv", "w", encoding="utf-8") as f:
                f.write("s\tblock\tsize\trot_i\trot_j\trot_k\t" + "\t".join("shape_" + lab(S) for S in DEF) + "\n")
                for t in TYPES:
                    for n, c in enumerate(C[t]):
                        f.write(f"{ss[n*step]:.6f}\t{TN[t]}\t" + "\t".join(f"{x:.9e}" for x in c) + "\n")
            txt.append("    block | rotation share of (rotation + shape) change at " + ", ".join(l for l, _ in marks) + " | angles (i,j,k) at s = 0 ; change at s_T ; at 0.99 s* | turning points of the angles up to s_T ; up to 0.99 s* | same for the 4 shape patterns")
            for t in TYPES:
                c = C[t]; d = c - c[0]
                sh = []
                for _, n in marks:
                    x = d[n // step]; r, q = (x[1:4] ** 2).sum(), (x[4:] ** 2).sum()
                    sh.append(f"{r/(r+q):.3f}" if r + q > 1e-20 else "-")
                iT, i9 = nT // step, 990
                fm = lambda v: "(" + ", ".join(f"{x:+.4f}" for x in v) + ")"
                txt.append(f"    {TN[t]} | {' '.join(sh)} | {fm(c[0][1:4])} ; {fm(d[iT][1:4])} ; {fm(d[i9][1:4])} | {[turns(c[:iT+1, q]) for q in (1,2,3)]} ; {[turns(c[:i9+1, q]) for q in (1,2,3)]} | {[turns(c[:iT+1, q]) for q in (4,5,6,7)]} ; {[turns(c[:i9+1, q]) for q in (4,5,6,7)]}")
        print(f"B m={m} done", flush=True)


def rot(th):
    return np.array([[np.cos(th), -np.sin(th)], [np.sin(th), np.cos(th)]])


def fit(X, ang):
    ang = list(ang); n = np.linalg.norm(X)
    for it in range(20000):
        old = tuple(ang)
        for ax in range(3):
            Y = A1.astype(float)
            for b in range(3):
                if b != ax:
                    Y = act(rot(ang[b]), Y, b)
            P, S = (X * Y).sum(), (X * act(GEN, Y, ax)).sum()
            new = np.arctan2(S, P)
            ang[ax] = new + 2 * np.pi * round((ang[ax] - new) / (2 * np.pi))
        if max(abs(a - b) for a, b in zip(ang, old)) < 1e-14:
            break
    Y = A1.astype(float)
    for b in range(3):
        Y = act(rot(ang[b]), Y, b)
    return ang, (X * Y).sum() / (n * np.sqrt(8)), it


def part_c(txt):
    R = Q.RUNS_DIR
    L = R / "n8_all_64_positions_filled_reference_and_three_neighbours_of_cell_000_times_1_plus_eps_different_or_equal_along_i_j_k_long_run_to_40000_steps_20261219"
    runs = {"reference": ("reference_no_change", 4000), "equal": ("equal_eps_1over16_on_i_j_k", 4000), "different": ("different_eps_i_1over16__j_1over32__k_1over64", 8400)}
    for name, (d, last) in runs.items():
        fs = {int(p.stem[-6:]): p for p in (L / d / "states").glob("state_tau_*.tri2")}
        taus = sorted(t for t in fs if t % 2 == 0 and t <= last and (t % 20 == 0 or t < 10))
        ang = {t: (0., 0., 0.) for t in TYPES}
        rec = {t: [] for t in TYPES}
        with open(f"{OUT}_run_{name}.tsv", "w", encoding="utf-8") as f:
            f.write("tau\tblock\talpha_deg\tbeta_deg\tgamma_deg\toverlap\titerations\n")
            for tau in taus:
                st, _, _ = Q.load(fs[tau])
                for t in TYPES:
                    X = np.array([float(st.get((2 * t[0] + i, 2 * t[1] + j, 2 * t[2] + k), 0)) for i, j, k in BITS]).reshape(2, 2, 2)
                    ang[t], ov, it = fit(X, ang[t])
                    rec[t].append([tau, *np.degrees(ang[t]), ov, it])
                    f.write(f"{tau}\t{TN[t]}\t" + "\t".join(f"{x:.9f}" for x in rec[t][-1][1:4]) + f"\t{ov:.12f}\t{it}\n")
        txt.append(f"\nC. run {name}, even steps {taus[0]}..{taus[-1]} ({len(taus)} states)   block | tau: (alpha, beta, gamma) deg, overlap")
        T = {"reference": 1920, "equal": 1920, "different": 4880}[name]
        stop = {"reference": 3840, "equal": 3840, "different": 8240}[name]
        pick = sorted({0, T // 40 * 20, T, int(stop * .9) // 20 * 20, stop - 100, stop, last})
        for t in TYPES:
            r = np.array(rec[t]); row = {int(x[0]): x for x in r}
            txt.append(f"  {TN[t]} | " + "  ".join(f"{p}: ({row[p][1]:+.3f}, {row[p][2]:+.3f}, {row[p][3]:+.3f}) {row[p][4]:.6f}" for p in pick if p in row))
        print("C", name, "done", flush=True)


def part_d(txt):
    """D. 集計：B・C で書いた tsv を読み直す。塊どうしの差が動くか、角の動く幅、符号を変える位置。"""
    import csv
    txt.append("\nD. summary read back from the tsv files")
    for m in (3, 31):
        for name in SF.DIRS:
            rows = list(csv.reader(open(f"{OUT}_flow_m{m}_{name}.tsv", encoding="utf-8"), delimiter="\t"))[1:]
            s = np.array([float(r[0]) for r in rows if r[1] == "sss"])
            C = {t: np.array([[float(x) for x in r[2:]] for r in rows if r[1] == TN[t]]) for t in TYPES}
            d = {t: C[t] - C[t][0] for t in TYPES}
            n9 = 990
            spread = max(np.abs(d[t][:n9 + 1, 1:] - d[(1, 1, 1)][:n9 + 1, 1:]).max() for t in TYPES)
            ref = np.abs(d[(1, 1, 1)][:n9 + 1, 1:]).max(axis=0)
            a = d[(1, 1, 1)][:, 1]; nlow = int(a[:n9].argmin()); cr = [float(s[n]) for n in range(1, n9) if a[n] * a[n + 1] < 0]
            txt.append(f"  flow m = {m}, {name}: change from s = 0 (rotation i,j,k; shape {', '.join('+'.join(lab(S)) for S in DEF)}), up to 0.99 s*: largest |change| in block ooo = "
                       + ", ".join(f"{x:.3e}" for x in ref) + f";  largest difference of the change between any block and ooo = {spread:.2e};  angle i: lowest {a[nlow]:+.4e} at s/s* = {s[nlow]/s[-1]:.4f}, crosses 0 at s/s* = {[round(c/s[-1],4) for c in cr]}, at 0.99 s* {a[n9]:+.4e};  angle i + angle k: largest |.| = {np.abs(d[(1,1,1)][:n9+1,1]+d[(1,1,1)][:n9+1,3]).max():.1e}")
    for name, end in (("equal", 3740), ("different", 8140)):
        rows = list(csv.reader(open(f"{OUT}_run_{name}.tsv", encoding="utf-8"), delimiter="\t"))[1:]
        R = {t: np.array([[float(r[0])] + [float(x) for x in r[2:6]] for r in rows if r[1] == TN[t] and 2 <= int(r[0]) <= end]) for t in TYPES}
        o = R[(1, 1, 1)]
        dm = max(np.ptp(R[t][:, q] - o[:, q]) for t in TYPES for q in (1, 2, 3))
        txt.append(f"  run {name}, even steps 2..{end}: range (max - min) of the angles in block ooo = {np.ptp(o[:,1]):.5f}, {np.ptp(o[:,2]):.5f}, {np.ptp(o[:,3]):.5f} deg;  largest range of the angle difference between any block and ooo = {dm:.6f} deg;  smallest overlap over all blocks = {min(R[t][:,4].min() for t in TYPES):.7f}")


def main():
    txt = []
    part_a(txt); print("\n".join(txt), flush=True)
    part_b(txt)
    part_c(txt)
    part_d(txt)
    pathlib.Path(str(OUT) + ".txt").write_text("\n".join(txt) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
