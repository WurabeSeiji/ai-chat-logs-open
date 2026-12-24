#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""山が戻るか崩れるかの分析の準備: 形の変化 104 個を実数の座標 r に直し、2 次の係数を位相で平均し、走行 4 本の r_n を作る。新しい走行はしない。2026-12-24
もとの値: 向き E_red, F_red は exact_1 の分数、c_n は exact_2 が読んだ多倍長の値。ここから先は倍精度（丸めは下の確かめに書く）。
1 実数の座標: 状態の乱れは x = Re(E_red(φ) c)（虚部は付け替えの向きだけ。exact_2 と同じ扱い）。そこから読める c は 104 次元の実数の空間。その基底を、大きさ（付け替え・位相・大きさの向きを除いた残り ÷ |P|、の 2 乗を位相で平均したもの）が r の長さの 2 乗になるように取る。1 次の符号 Λ = ±1 は、b_n = Λ^n c_n として取り除く。
2 種類: 1 歩の式を変えない符号の付け替えは、板 4 の符号と、席 8..11 の符号の 2 つ。どちらの符号が変わるかで r を 4 種類に分ける。種類をまたいで長さが混ざらないことを確かめる。
3 平均した 2 次の係数: r_(n+1) = r_n + Q(r_n, r_n)。Q は F_red(3φ) q(φ; E_red(φ) r) の位相の平均。u の多項式なので、等間隔の点の和が厳密な平均になる（点の数 2 通りで確かめる）。Λ の符号は、偶数歩と奇数歩の平均。
出力: runs/exact_one_pair_20261224/slow/ の prepared.npz（大きいので Git に入れない。このプログラムで作り直せる）、prepared_checks.txt
"""
import gzip, hashlib, importlib, json, pathlib, sys, time
import numpy as np
X = importlib.import_module("exact_lib_one_pair_fixed_point_20261224"); NP, N, D, NPAR = X.NP, X.N, X.D, X.NPAR; OUT = X.H / "runs/exact_one_pair_20261224"; SLOW = OUT / "slow"; RUNS = ["2p14", "2p12", "2p11", "2p10"]; KS = np.arange(-9, 10); TXT = []; T0 = time.time()


def say(s): TXT.append(s); print(s, f"({time.time() - T0:.0f} s)", flush=True)


L = X.Lib(128); fl = lambda v: np.array([L.fl(q) for q in np.asarray(v, object).ravel()]).reshape(np.shape(v))


def tensor(p, shape):
    """疎な多項式の行列 -> [行, 列, 倍音]"""
    keys = np.repeat(np.arange(len(p["st"])), np.diff(np.r_[p["st"], len(p["k"])])); T = np.zeros((*shape, 19), complex); assert abs(p["k"]).max() <= 9; T[p["r"][keys], p["c"][keys], p["k"] + 9] = fl(p["a"]) + 1j * fl(p["b"]); return T


TE, TF = tensor(L.E, (D, L.M)), tensor(L.F, (L.M, D)); LAM = np.array([int(v) for v in L.lam]); E = lambda f: TE @ np.exp(1j * f * KS); F = lambda f: TF @ np.exp(1j * f * KS); RI = L.Ri.astype(float); LL = [m.astype(float) for m in L.L]


def pair(f): g = np.cos(4 * f) * np.eye(4) + np.sin(4 * f) * RI; P = np.zeros((NP, N, N)); P[0, 0:4, 4:8], P[1, 0:4, 4:8], P[2, 4:8, 0:4], P[3, 4:8, 0:4] = LL[0], LL[1], LL[2] @ g, LL[3] @ g; return P


def frame(f): q = np.eye(N); q[0:4, 0:4] = np.cos(8 * f) * np.eye(4) + np.sin(8 * f) * RI; return q[X.PERM]


def gauge(f):
    """付け替え・位相・大きさの向き（列）"""
    C, S = np.cos(L.V["k"] * f), np.sin(L.V["k"] * f); v = np.add.reduceat(VA * C - VB * S, L.V["st"]); o = np.zeros((D, NPAR)); o[L.V["r"], L.V["c"]] = v; return o


VA, VB = fl(L.V["a"]), fl(L.V["b"])


def off_gauge(f, Y): u, s, _ = np.linalg.svd(gauge(f), full_matrices=False); u = u[:, s > 1e-9 * s[0]]; return Y - u @ (u.T @ Y)


def coordinates():
    P = 512; H = 0; C0 = None; w1 = w2 = 0.
    for a in range(P): f = 2 * np.pi * (a + .5) / P; e = E(f); C = F(f) @ e.conj(); y = off_gauge(f, e); H = H + y.conj().T @ y / P / 16; C0 = C if C0 is None else C0; w1 = max(w1, abs(C - C0).max()); z = e @ C - e.conj(); w2 = max(w2, abs(off_gauge(f, z)).max())
    assert w1 < 1e-12 and w2 < 1e-11, (w1, w2); say(f"1 conj(E_red) = E_red C + changes of basis, C the same at every phase: errors {w1:.1e}, {w2:.1e}"); C = C0; I = np.eye(L.M); W = np.hstack([I + C, 1j * (I - C)]); j = np.arange(NP) == 4; k = np.arange(N) >= 8; kind = lambda s: (int(j[s // 144]), int(k[s % 144 // 12]) ^ int(k[s % 12])); par = []
    for m in range(L.M): q = {kind(s) for s in np.flatnonzero(abs(TE[:, m]).max(1) > 0)}; assert len(q) == 1; par.append(q.pop())
    U, lab = [], []
    for q in ((0, 0), (0, 1), (1, 0), (1, 1)):
        for lam in (1, -1):
            m = np.array([p == q for p in par]) & (LAM == lam); w = W * m[:, None]; g = (w.conj().T @ H @ w).real; s, v = np.linalg.eigh((g + g.T) / 2); ok = s > 1e-9 * max(s[-1], 1e-300); n = int(m.sum()); assert ok.sum() == n, (q, lam, ok.sum(), n); U.append((w @ v[:, ok] / np.sqrt(s[ok]))) if n else None; lab += [(*q, lam)] * n
    U = np.hstack(U); g = (U.conj().T @ H @ U).real; say(f"1 real coordinates: {U.shape[1]}; the averaged size is the length of r: error {abs(g - np.eye(len(g))).max():.1e}; smallest and largest singular value of the change of coordinates {np.linalg.svd(np.vstack([U.real, U.imag]), compute_uv=False)[[-1, 0]].round(3)}"); return U, np.array(lab)


def quad_all(x, P, f):
    """2 次の項の対称な 2 つ組の表 [a, b, 席]。q(x) = Σ r_a r_b 表"""
    M = len(x); yP = np.einsum("bjst,ptk->psbjk", x, P); Py = np.einsum("pia,bjas->pibjs", P, x); r1 = np.einsum("apis,psbjk->abjik", x, yP, optimize=True)
    xP = np.einsum("apis,jst->apijt", x, P); r2 = np.einsum("apijt,bptk->abjik", xP, x, optimize=True); r3 = np.einsum("piajs,bpsk->abjik", Py, x, optimize=True); r = r1 + r2 + r3; r = (r + r.transpose(1, 0, 2, 3, 4)) / 2; q = frame(f); r = q @ r @ q.T / 2; r[:, :, 0] *= -1; return r.reshape(M, M, D)


def average(U, K):
    Q = 0; Ui = np.linalg.pinv(np.vstack([U.real, U.imag]))
    for a in range(K):
        f = 2 * np.pi * (a + .3) / K; e = E(f) @ U; T = quad_all(e.real.T.reshape(-1, NP, N, N), pair(f), f); k = np.tensordot(T, F(3 * f), axes=(2, 1)); r = np.concatenate([k.real, k.imag], axis=2) @ Ui.T; Q = Q + r / K
    return Q


def main():
    SLOW.mkdir(exist_ok=True); U, lab = coordinates(); lam = lab[:, 2]; Ui = np.linalg.pinv(np.vstack([U.real, U.imag])); names = {(0, 0): "neither", (0, 1): "seats 8-11", (1, 0): "plate 4", (1, 1): "both"}
    say("2 kinds (which sign changes): " + ", ".join(f"{names[q]}: {sum((lab[:, :2] == q).all(1))} (factor +1: {sum(((lab[:, :2] == q).all(1)) & (lam == 1))}, -1: {sum(((lab[:, :2] == q).all(1)) & (lam == -1))})" for q in names))
    rng = np.arange(1, 105); r = np.cos(np.sqrt(2) * rng) * 1e-3; f = .37; x = (E(f) @ U @ r).real; t = L.trig(L.fix(f)); xi = np.array([L.fix(v) for v in x], object).reshape(NP, N, N); a = fl(L.post(L.quad(xi, L.pair(t)), t)).ravel(); b = np.einsum("a,b,abs->s", r, r, quad_all((E(f) @ U).real.T.reshape(-1, NP, N, N), pair(f), f)); assert abs(a - b).max() < 1e-12 * 1e-2, abs(a - b).max(); say(f"3 the second-order term here against the fixed-point library: difference {abs(a - b).max():.1e} of {abs(a).max():.1e}")
    A1, A2 = average(U, 128), average(U, 150); sg = (lam[None, None, :] + lam[:, None, None] * lam[None, :, None]) / 2; Q = A1 * sg; say(f"  averaged coefficients with 128 and 150 points: largest difference {abs(A1 - A2).max():.1e}; largest coefficient {abs(Q).max():.4f}; not zero {(abs(Q) > 1e-12).sum()} of {Q.size}")
    par = lab[:, :2]; mix = [(par[a] + par[b] + par[c]) % 2 for a, b, c in zip(*np.nonzero(abs(Q) > 1e-12))]; assert not np.any(mix); say("  every coefficient keeps the two signs: the kind 'neither' alone never makes the other kinds")
    d = dict(U=U, lab=lab, Q=Q)
    for nm in RUNS:
        c = []; w = 0.
        for p in sorted((OUT / f"read_{nm}_B256").glob("changes_of_form_*.tsv.gz")):
            for l in gzip.open(p, "rt"): _, a, b = l.rstrip("\n").split("\t"); c.append([int(v, 16) / 2 ** 256 for v in a.split()] + [int(v, 16) / 2 ** 256 for v in b.split()])
        c = np.array(c); r = c @ Ui.T; w = abs(r @ np.vstack([U.real, U.imag]).T - c).max(); r[1::2] *= lam; d[nm] = r; say(f"4 {nm}: {len(r)} steps; c read back from r: largest difference {w:.1e}")
    np.savez_compressed(SLOW / "prepared.npz", **d); src = [pathlib.Path(__file__).resolve(), pathlib.Path(X.__file__), X.BASIS]; TXT.append("sha256: " + json.dumps({q.name: hashlib.sha256(q.read_bytes()).hexdigest() for q in src})); (SLOW / "prepared_checks.txt").write_text("\n".join(TXT) + "\n")


if __name__ == "__main__": main()
