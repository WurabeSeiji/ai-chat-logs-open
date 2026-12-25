#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""その 11：N = 8 のギチギチの背景（配列 1 ⊗ 全部 1 ⊗ 全部 1、512 成分、成分は ±1）の上で、背景に対する大きさを変えずに残る向き（倍率 1）を厳密に求め、
基底の取り替えにすぎない向きを除き、残った向きの上の 2 次の流れを書く。エンジンの走行はしない。整数と有理数だけ。乱数は使わない。2026-12-25
背景: T0 = packed_lib の product([level(A1), 全部 1 の 2×2×2, 全部 1 の 2×2×2])。12/19〜12/20 に N = 8 で走らせたギチギチの状態と同じ形（配列 1 が最下位の桁）。
式: τ(A, B, C)_ijk = Σ_pqr A_ipq B_qjr C_rpk、Tri(T) = τ(T, T, T)。T1 = Tri(T0)、F = Tri∘Tri、F(T0) = κ T0（確かめる）。
  1 次: D_T u = τ(u,T,T) + τ(T,u,T) + τ(T,T,u)。J = D_T1 D_T0（512×512 の整数の行列）。J / κ の固有値が 2 歩ぶんの倍率。T0 自身は 9。
  2 次: H_T(u, v) = u・v・T を 3 か所のうち 2 か所に置く 6 通りの和。F(T0 + u) = κ T0 + J u + Q2(u, u) / 2 + …、Q2(u, v) = D_T1 H_T0(u, v) + H_T1(D_T0 u, D_T0 v)。
段階（引数）:
  spectrum  J の固有値（倍精度）で値の種類を見たうえで、J (J − κ)(J − 9κ) = 0 を整数の行列の積で確かめる（成り立てば J / κ は対角化でき、固有値は 0・1・9 だけ）。
            本数は跡から厳密に決まる：tr(J/κ) = m1 + 9 m9、tr((J/κ)²) = m1 + 81 m9。
            （最初の版は 512×512 の有理数の消去で核の次元を数えたが、遅すぎて止めた。記録は logs/spectrum_first_version_stopped_too_slow.txt）
            基底の取り替えの向き：Tri は添字 i・k の直交の取り替え O と j の直交の取り替え P で形を保つ。その 1 次の向き 56 個（反対称な 8×8 の基本 28 個ずつ）g について J g = κ g を確かめ、張る次元を数える。
            出力 exact/basis.json（倍率 1 の向きの整数の基底。先頭に取り替えの向き、あとに残り）、summary_spectrum.txt
  flow      倍率 1 の空間 V（次元 d）の上の 2 次の流れ a → a + B(a, a)、B = P Q2 / (2κ)（P は V への射影 −J (J − 9κ) / (8κ²)。J が 0・κ・9κ だけを固有値に持ち対角化できるとき）。
            B の係数を有理数で exact/flow.json に書く。確かめること：取り替えの向きだけでは流れない（B(g, g) = 0）。
            読むこと：流れが 0 でない向きがあるか。流れが大きさ（成分の 2 乗和）を変えないか（a・B(a, a) が恒等的に 0 か）。
使い方: python3 <このファイル> spectrum | flow
"""
import importlib, json, sys, time
from fractions import Fraction
import numpy as np
import sympy as sp
from sympy.polys.matrices import DomainMatrix
from sympy import QQ
PK = importlib.import_module("packed_lib_product_states_of_2x2x2_levels_state_files_engine_and_readout_20261225"); LR = importlib.import_module("lr_lib_quaternion_level_left_frame_of_the_table_and_right_phase_of_each_plate_states_step_readouts_20261225")
OUT = LR.OUT.parent / "neutral_directions_on_the_n8_packed_background_20261225"; N = 8; n = N ** 3; TXT = []


def say(s):
    TXT.append(s); print(s, flush=True)


tau = lambda A, B, C: np.einsum("ipq,qjr,rpk->ijk", A, B, C)
D = lambda T, u: tau(u, T, T) + tau(T, u, T) + tau(T, T, u)
H = lambda T, u, v: tau(u, v, T) + tau(v, u, T) + tau(u, T, v) + tau(v, T, u) + tau(T, u, v) + tau(T, v, u)


def background():
    one = PK.level([1] * 8); T0 = PK.product([PK.level(PK.A1), one, one]).astype(np.int64); T1 = tau(T0, T0, T0); F = tau(T1, T1, T1); i0 = np.flatnonzero(T0)[0]; kappa = int(F.flat[i0]) // int(T0.flat[i0])
    assert (F == kappa * T0).all() and np.abs(F).max() < 2 ** 50; return T0, T1, kappa


def jacobian(T0, T1):
    J = np.zeros((n, n), dtype=np.int64)
    for c in range(n):
        e = np.zeros(n, dtype=np.int64); e[c] = 1; J[:, c] = D(T1, D(T0, e.reshape(N, N, N))).ravel()
    return J


PRIME = 2147483629


def rank_mod(M, want_pivots=False):
    """素数 PRIME を法とした階数（行の消去）。法 p で独立なら有理数でも独立なので、階数の下からの評価になる。使った列の番号も返せる"""
    A = np.array(M, dtype=object) % PRIME; A = A.astype(np.int64); r = 0; piv = []
    for c in range(A.shape[1]):
        nz = np.flatnonzero(A[r:, c])
        if not len(nz):
            continue
        A[[r, r + nz[0]]] = A[[r + nz[0], r]]; A[r] = (A[r] * pow(int(A[r, c]), PRIME - 2, PRIME)) % PRIME
        for i in np.flatnonzero(A[:, c]):
            if i != r:
                A[i] = (A[i] - A[i, c] * A[r]) % PRIME
        piv.append(c); r += 1
        if r == A.shape[0]:
            break
    return (r, piv) if want_pivots else r


def rank_exact(M):
    """小さい行列（行が 100 以下）の階数を有理数で厳密に"""
    return DomainMatrix([[QQ(int(v)) for v in row] for row in M], M.shape, QQ).rank()


def gauge(T0):
    G = []
    for a in range(N):
        for b in range(a + 1, N):
            X = np.zeros((N, N), dtype=np.int64); X[a, b] = 1; X[b, a] = -1; G.append((np.einsum("ia,ajk->ijk", X, T0) + np.einsum("ka,ija->ijk", X, T0)).ravel()); G.append(np.einsum("ja,iak->ijk", X, T0).ravel())
    return np.array(G)


def spectrum():
    (OUT / "exact").mkdir(parents=True, exist_ok=True); T0, T1, kappa = background(); J = jacobian(T0, T1); assert np.abs(J).max() < 2 ** 40; g = int(np.gcd.reduce(np.abs(J).ravel())); assert kappa % g == 0; Jr = (J // g).astype(object); kr = kappa // g
    say(f"N = {N}; kappa (F(T0) = kappa T0) = {kappa}; max |J| = {np.abs(J).max()}; common divisor of the entries of J = {g}; kappa / g = {kr}")
    ev = np.linalg.eigvals(J.astype(float)) / kappa; vals = {}
    for z in ev:
        k = (round(z.real, 6) + 0.0, round(abs(z.imag), 6)); vals[k] = vals.get(k, 0) + 1
    say("eigenvalues of J / kappa in double precision (real part, |imaginary part|): count"); [say(f"   {float(k[0])}, {float(k[1])}: {c}") for k, c in sorted(vals.items(), reverse=True)]
    I = np.eye(n, dtype=object); A = Jr @ (Jr - 9 * kr * I); P = A @ (Jr - kr * I); z = not np.any(P); say(f"J (J - kappa)(J - 9 kappa) = 0 exactly (product of integer matrices): {z}"); assert z
    t1 = Fraction(int(np.trace(Jr)), kr); t2 = Fraction(int(np.trace(Jr @ Jr)), kr * kr); m9 = (t2 - t1) / 72; m1 = t1 - 9 * m9; m0 = n - m1 - m9
    say(f"so J / kappa is diagonalizable with eigenvalues 0, 1, 9 only; from the traces (tr = {t1}, tr of the square = {t2}): multiplicity of 9 = {m9}, of 1 = {m1}, of 0 = {m0}"); d = int(m1); assert m1 == d and m9 == 1
    G = gauge(T0); okg = all((J @ x == kappa * x).all() for x in G); rg = rank_exact(G.astype(object)); say(f"changes of basis: 56 generators; J g = kappa g for all: {okg}; dimension they span (exact): {rg}"); assert okg
    # 倍率 1 の空間 = A = J (J − 9κ) の列が張る空間。取り替えの向きを先に置き、A の列から独立なものを足して d 本にする（独立性は法 PRIME で確かめる。d は跡から厳密に分かっている）
    rows = np.array(list(G.astype(object)) + [A[:, c] for c in range(n)], dtype=object); r, piv = rank_mod(rows.T, True); assert r == d, r; B = [[int(x) for x in rows[i]] for i in piv]; ng = sum(1 for i in piv if i < len(G)); assert ng == rg
    assert all((Jr @ np.array(b, dtype=object) == kr * np.array(b, dtype=object)).all() for b in B)
    say(f"directions with factor 1: {d}; of these changes of basis: {rg}; the rest: {d - rg}")
    (OUT / "exact" / "basis.json").write_text(json.dumps(dict(N=N, kappa=kappa, multiplicities={"9": int(m9), "1": d, "0": int(m0)}, gauge_dimension=rg, basis=B)))
    (OUT / "summary_spectrum.txt").write_text("\n".join(TXT) + "\n")


def intvec(v):
    m = sp.ilcm(*[sp.Rational(x).q for x in v]); w = [int(sp.Rational(x) * m) for x in v]; g = int(np.gcd.reduce(np.abs(np.array(w, dtype=object)).astype(object))) or 1; return [x // g for x in w]


def flow():
    T0, T1, kappa = background(); J = jacobian(T0, T1); g = int(np.gcd.reduce(np.abs(J).ravel())); Jr = (J // g).astype(object); kr = kappa // g; I = np.eye(n, dtype=object); A = Jr @ (Jr - 9 * kr * I)
    bj = json.loads((OUT / "exact" / "basis.json").read_text()); E0 = np.array([intvec(b) for b in bj["basis"]], dtype=object); d = len(E0); ng = bj["gauge_dimension"]
    # 残りの向きを、取り替えの向き全部と直交するように取り直す（成分の内積で。取り替えは直交の取り替えなので、この取り方は基底によらない）
    M = sp.Matrix((E0 @ E0.T).tolist()); X = M[:ng, :].nullspace(); assert len(X) == d - ng; R = np.array([intvec(list(sum((x[i] * sp.Matrix(E0[i].tolist()) for i in range(d)), sp.zeros(n, 1)))) for x in X], dtype=object)
    E = np.array(list(E0[:ng]) + list(R), dtype=object); assert not np.any(E[:ng] @ R.T) and all((Jr @ v == kr * v).all() for v in E); say(f"basis: {ng} changes of basis + {d - ng} directions orthogonal to all of them; largest entry {max(abs(int(x)) for x in E.flat)}")
    r, piv = rank_mod(E, True); assert r == d; Einv = sp.Matrix(E[:, piv].T.tolist()).inv(); Ei = E.astype(np.int64); DE = [D(T0, e.reshape(N, N, N)) for e in Ei]; pairs = [(i, j) for i in range(d) for j in range(i, d)]; Q = np.empty((len(pairs), n), dtype=object); big = 0.0
    for c, (i, j) in enumerate(pairs):
        h = H(T0, Ei[i].reshape(N, N, N), Ei[j].reshape(N, N, N)); q = D(T1, h) + H(T1, DE[i], DE[j]); big = max(big, float(np.abs(q).max()), float(np.abs(h).max()) * 3 * 64 * float(np.abs(T1).max()) ** 2, 6 * 64 * float(np.abs(T1).max()) * float(np.abs(DE[i]).max()) * float(np.abs(DE[j]).max())); Q[c] = q.ravel().astype(object)
    assert big < 2 ** 62, big; say(f"second-order terms of {len(pairs)} pairs computed in 64-bit integers (bound on intermediate values {big:.3g})")
    PQ = -(Q @ A[piv, :].T)                                   # −A Q2 の、選んだ行の成分。P Q2 / (2κ) = −A Q2 / (16 kr² κ)
    den = 16 * kr * kr * kappa; Bc = {}                       # Bc[(i, j)] = B(e_i, e_j) の座標（有理数 d 個）
    for c, (i, j) in enumerate(pairs):
        v = Einv * sp.Matrix([sp.Rational(int(x), den) for x in PQ[c]]); Bc[(i, j)] = list(v)
        back = sum((v[k] * sp.Matrix(E[k].tolist()) for k in range(d)), sp.zeros(n, 1)); chk = (A @ Q[c]); assert all(back[t] * den == -int(chk[t]) for t in range(0, n, 37))
    (OUT / "exact" / "flow.json").write_text(json.dumps(dict(N=N, gauge_dimension=ng, d=d, basis=[[int(x) for x in e] for e in E], B={f"{i},{j}": [str(x) for x in v] for (i, j), v in Bc.items()})))
    gg = all(x == 0 for (i, j), v in Bc.items() if j < ng for x in v); say(f"changes of basis alone do not flow (B(g, g') = 0 for all pairs of the {ng}): {gg}")
    rr = {(i - ng, j - ng): v for (i, j), v in Bc.items() if i >= ng}; m = d - ng; nz_r = sum(1 for v in rr.values() if any(x != 0 for x in v[ng:])); nz_g = sum(1 for v in rr.values() if any(x != 0 for x in v[:ng]))
    say(f"the {m} other directions: pairs (i <= j) {len(rr)}; pairs whose flow has a part along the {m} directions: {nz_r}; pairs whose flow has a part along changes of basis: {nz_g}")
    say(f"single directions e_i with B(e_i, e_i) = 0 along the {m}: {sum(1 for i in range(m) if all(x == 0 for x in rr[(i, i)][ng:]))} of {m}")
    Bt = lambda i, j: rr[(min(i, j), max(i, j))][ng:]        # 残りの向きの上に落とした流れ
    Gm = sp.Matrix((R @ R.T).tolist()); trip = [(i, j, k) for i in range(m) for j in range(i, m) for k in range(j, m)]
    def cubic(Hm):                                           # a・H・B(a, a) の、単項式 a_i a_j a_k の係数
        HB = {(i, j): Hm * sp.Matrix(Bt(i, j)) for i in range(m) for j in range(i, m)}; hb = lambda i, j: HB[(min(i, j), max(i, j))]; out = []
        for i, j, k in trip:
            s = 0
            for a, b, c in set([(i, min(j, k), max(j, k)), (j, min(i, k), max(i, k)), (k, min(i, j), max(i, j))]):      # a が外、(b, c) が B の中。同じ組は 1 回だけ
                s += hb(b, c)[a] * (1 if b == c else 2)
            out.append(s)
        return out
    cz = cubic(Gm); say(f"the flow keeps the sum of squares of the components (a . B(a, a) = 0 identically on the {m} directions): {all(x == 0 for x in cz)} ({sum(1 for x in cz if x != 0)} of {len(cz)} coefficients are not 0)")
    lin = sp.Matrix([[Bt(i, j)[k] for k in range(m)] for i in range(m) for j in range(i, m)]); rk = lin.rank(); say(f"dimension spanned by the flow along the {m} directions: {rk} (so {m - rk} linear combinations of the {m} never change at this order)")
    # 2 次式の保存量：対称な H で a・H・B(a, a) = 0。未知数 m(m+1)/2、式は単項式の数
    unk = [(a, b) for a in range(m) for b in range(a, m)]; rowsM = []
    for (a, b) in unk:
        Hm = sp.zeros(m, m); Hm[a, b] = 1; Hm[b, a] = 1; rowsM.append(cubic(Hm))
    # 列が未知数、行が式。核が保存される 2 次式（最初の版は転置を忘れて 921 と出した。logs/flow_first_version_wrong_transpose.txt）
    NS = DomainMatrix.from_Matrix(sp.Matrix(rowsM).T).to_field().nullspace().to_Matrix().T; say(f"quadratic forms kept by the flow (a . H . B(a, a) = 0): dimension {NS.cols} of {len(unk)}"); forms = []
    for r in range(NS.cols):
        Hm = np.zeros((m, m))
        for c, (a, b) in enumerate(unk):
            Hm[a, b] = Hm[b, a] = float(NS[c, r])
        forms.append(Hm)
    (OUT / "exact" / "kept_quadratic_forms.json").write_text(json.dumps(dict(m=m, unknowns=unk, forms=[[str(NS[c, r]) for c in range(NS.rows)] for r in range(NS.cols)])))
    for r, Hm in enumerate(forms[:12]):
        e = np.linalg.eigvalsh(Hm); say(f"   form {r}: eigenvalues positive {int((e > 1e-9 * abs(e).max()).sum())}, negative {int((e < -1e-9 * abs(e).max()).sum())}, zero {int((abs(e) <= 1e-9 * abs(e).max()).sum())}")
    # 流れが向かう空間 W（次元 rk）の中身：W の基底、W の上の流れ B(w, w')、残りの向き e_i が W に及ぼす 1 次の作用 L_i（w → 2 B(e_i, w) の W 成分）
    Wb = lin.T.columnspace(); Wm = sp.Matrix.hstack(*Wb); cw = lambda v: list((Wm.T * Wm).inv() * Wm.T * sp.Matrix(v)); Bv = lambda u, v: sum((u[i] * v[j] * sp.Matrix(Bt(i, j)) for i in range(m) for j in range(m) if u[i] != 0 and v[j] != 0), sp.zeros(m, 1))
    say(f"the space W the flow points into (dimension {len(Wb)}), basis in the coordinates of the {m} directions:"); [say("   " + " ".join(str(x) for x in w)) for w in Wb]
    say("flow inside W: coordinates in W of B(w_a, w_b)"); [say(f"   B(w{a}, w{b}) = {cw(Bv(list(Wb[a]), list(Wb[b])))}") for a in range(len(Wb)) for b in range(a, len(Wb))]
    say(f"action of each of the {m} directions on W: matrix of w -> 2 B(e_i, w) in the basis of W; its eigenvalues; and the drift B(e_i, e_i)")
    for i in range(m):
        e = [1 if t == i else 0 for t in range(m)]; L = sp.Matrix([[2 * x for x in cw(Bv(e, list(w)))] for w in Wb]).T; ev = np.linalg.eigvals(np.array(L.tolist(), dtype=float)) if any(L) else []
        say(f"   e{i}: L = {L.tolist()} eigenvalues {[complex(round(z.real, 6), round(z.imag, 6)) for z in ev]} drift {cw(Bt(i, i))}")
    (OUT / "exact" / "space_w.json").write_text(json.dumps(dict(m=m, W=[[str(x) for x in w] for w in Wb])))
    (OUT / "summary_flow.txt").write_text("\n".join(TXT) + "\n")


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True); t0 = time.time()
    if sys.argv[1] == "spectrum":
        spectrum()
    else:
        assert sys.argv[1] == "flow"; flow()
    print(f"{time.time() - t0:.0f} s")
