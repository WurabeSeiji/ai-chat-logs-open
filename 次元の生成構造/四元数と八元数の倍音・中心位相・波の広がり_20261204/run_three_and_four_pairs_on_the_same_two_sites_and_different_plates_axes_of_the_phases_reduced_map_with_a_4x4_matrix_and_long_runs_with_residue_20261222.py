#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""解析と走行：板（2 番目の添字）だけを分けた粒 K 個。位相の軸の組み合わせで、強さの比と位相の動きがどうなるか。2026-12-22
粒 n：同じ 2 つの位置、行きの塊 E_p R(x_n)（p = 1, i）、帰りの塊 E_p R(y_n)（p = j, k）。R は右掛け、x_n, y_n は四元数（大きさ込み）。
縮約（手の導出）: E_p E_b E_p は行きと帰りの組では +E_b。ただし p = j, k、b = 1 のときだけ −E_b で、単位 1 の板の符号が 2 歩に 1 回変わる。
  符号は板の中の共通の因子で、G には効かない。読出しは符号の変わらない板（i, j, k）から取る。（最初の版は 1 と i の板を平均していて、打ち消し合っていた。）
     y_m → 2 Σ_n x_n * y_m * x_n、  x_m → 2 Σ_n y_n * x_m * y_n      （* は右掛けの合成の順）
  四元数の恒等式 x y x = 2 Re(xy) x − |x|² ȳ から
     y_m → 2 (2 G_x − tr G_x) ȳ_m、 G_x = Σ_n x_n x_nᵀ （4×4）        … (1)
  全部の粒に同じ線形写像がかかる。粒の数や個別の値は G_x, G_y にしか入らない。G の固有値を g_1..g_4 とすると、写像の伸びは |2 g_i − tr G|。
     1 方向だけ（g,0,0,0）: 伸びが全部等しい → 比も角も変わらない（1 次では中立）
     2 方向が同じ（g,g,0,0）: その 2 方向の伸びが 0、残り 2 方向だけが残る
     3 方向が同じ（g,g,g,0）: 残る 1 方向の伸びが 3 倍
     4 方向が同じ（g,g,g,g）: 伸びが全部等しい。ただし等方からのずれ δ は、行きと帰りで逆向きの成分が 1 歩で 3 倍になる
A. (1) と、もとの Tri の照合。
B. 走行（減衰なし、最大 20,000 歩、位置は 2 つ＋空の 1 つ、板は 4K＋空の 1 枚）。
   軸の組: iii（全部同じ）、iij、ijk、120deg（同じ平面で 120° ずつ）、ijk+fwd（行きの塊にも別の軸の位相）、four（x_n = 1, i, j, k、y_n = その共役。4 個）、pair_ij（2 個、対照）
   強さ: 等しい、1 : 1.1 : 1.2 (: 1.3)。 残り: none、中だけ 2^-10、中だけ 2^-14、外だけ 2^-14。模様 cos(√a n)、a = 2, 3, 5（none は 1 本）。
読出し: 始めの比から 5%（または外 0.02）外れた最初の歩、終わりの動き（1 歩で同じ = static、2 歩で同じ = two、どちらでもない = moving）、
   残った粒の数（強さの割合が最大の 1/100 より大きい）、終わりの 500 歩での粒どうしの角の動く幅、G_x の固有値の割合。乱数なし。
出力: results/<このファイル名>.txt、.tsv
"""
import importlib.util, itertools, multiprocessing as mpx, os, pathlib, sys
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("VECLIB_MAXIMUM_THREADS", "1")
import numpy as np

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sp = importlib.util.spec_from_file_location("t", HERE / "run_three_pairs_of_blocks_with_quaternion_unit_plates_on_a_triangle_a_chain_or_apart_two_body_and_three_body_phases_with_and_without_damping_20261222.py")
R = importlib.util.module_from_spec(sp); sp.loader.exec_module(R)
RM = np.array([[R.qmul(R.U[c], R.U[n]) for c in range(4)] for n in range(4)]).transpose(0, 2, 1)   # 右掛け
right = lambda q: np.einsum("n,nij->ij", q, RM)
CJ = np.diag([1., -1, -1, -1])
STEPS = 20000
u = lambda ax, c, s: np.array([c, *(s * np.array(ax, float) / np.linalg.norm(ax))])
ONE = np.array([1., 0, 0, 0]); T3 = np.sqrt(3) / 2
P = [(3/5, 4/5), (5/13, 12/13), (8/17, 15/17)]
AX = {"iii": [(1, 0, 0)] * 3, "iij": [(1, 0, 0), (1, 0, 0), (0, 1, 0)], "ijk": [(1, 0, 0), (0, 1, 0), (0, 0, 1)],
      "120deg": [(1, 0, 0), (-.5, T3, 0), (-.5, -T3, 0)]}
CONF = {k: ([ONE] * 3, [u(a, *p) for a, p in zip(v, P)]) for k, v in AX.items()}
CONF["ijk+fwd"] = ([u(a, *p) for a, p in zip([(0, 1, 1), (1, 0, 1), (1, 1, 0)], P[::-1])], CONF["ijk"][1])
CONF["four"] = (list(np.eye(4)), [CJ @ e for e in np.eye(4)])
CONF["pair_ij"] = ([ONE] * 2, [u((1, 0, 0), *P[0]), u((0, 1, 0), *P[1])])


def build(xs, ys, amp):
    K = len(xs); M = np.zeros((4 * K + 1, 12, 12))
    for n in range(K):
        for p in (0, 1):
            M[4*n+p, 0:4, 4:8] = amp[n] * R.E[p] @ right(xs[n])
        for p in (2, 3):
            M[4*n+p, 4:8, 0:4] = amp[n] * R.E[p] @ right(ys[n])
    return M


def tri(M):
    return np.einsum("pbij,pjk->bik", M[:, None] @ M[None, :], M, optimize=True)


def quats(M, t):
    """右掛けの四元数の成分。t が偶数なら行きは板 0,1、奇数なら板 2,3"""
    K = (len(M) - 1) // 4; f, b = ((1,), (2, 3)) if t % 2 == 0 else ((2, 3), (1,)); X, Y = [], []
    for n in range(K):
        g = lambda ps, a, c: np.mean([[np.sum((R.E[p] @ RM[m]) * M[4*n+p, a:a+4, c:c+4]) / 4 for m in range(4)] for p in ps], axis=0)
        X.append(g(f, 0, 4)); Y.append(g(b, 4, 0))
    return np.array(X), np.array(Y)


def check():
    M = build(*CONF["ijk+fwd"], (1, 1.1, 1.2)); x, y = quats(M, 0); err = 0
    for t in range(1, 7):
        M = tri(M); Gx, Gy = x.T @ x, y.T @ y
        # 板 j,k が次の行き、板 1,i が次の帰り
        x, y = (2 * (2 * Gx - np.trace(Gx) * np.eye(4)) @ CJ @ y.T).T, (2 * (2 * Gy - np.trace(Gy) * np.eye(4)) @ CJ @ x.T).T
        a, b = quats(M, t); s = np.abs(M).max(); err = max(err, np.abs(a - x).max() / s, np.abs(b - y).max() / s)
        M, x, y = M / s, x / s, y / s
    return err


def one(job):
    name, amps, place, lev, form = job
    xs, ys = CONF[name]; K = len(xs); amp = (1,) * K if amps == "equal" else (1, 1.1, 1.2, 1.3)[:K]
    M = build(xs, ys, amp); M /= np.linalg.norm(M); K4 = 4 * K
    ins = np.zeros(M.shape, bool)
    for p in range(K4):
        a, b = (0, 4) if p % 4 < 2 else (4, 0); ins[p, a:a+4, b:b+4] = True
    if place != "none":
        M = M + 2.0 ** -lev * np.cos(np.sqrt(form) * np.arange(M.size)).reshape(M.shape) * (ins if place == "in" else ~ins)
        M /= np.linalg.norm(M)
    def share(M):
        return np.array([(M[4*n:4*n+4, 0:4, 4:8] ** 2).sum() + (M[4*n:4*n+4, 4:8, 0:4] ** 2).sum() for n in range(K)])
    s0 = share(M); life, lastmove, angs = None, None, []
    for t in range(STEPS + 1):
        s = share(M); o = 1 - s.sum()
        if life is None and (o > .02 or np.abs(np.log(np.maximum(s / s.sum(), 1e-300) / (s0 / s0.sum()))).max() > .1):
            life = t
        x = tri(M); x /= np.linalg.norm(x); y = tri(x); y /= np.linalg.norm(y)
        d1, d2 = R.dist(x, M), R.dist(y, M)
        if t > STEPS - 500 and t % 2 == 0:
            X, Y = quats(M, t); un = lambda A: A / np.maximum(np.linalg.norm(A, axis=1, keepdims=True), 1e-300)
            angs.append([np.degrees(np.arccos(np.clip(abs(un(A)[a] @ un(A)[b]), 0, 1))) for A in (X, Y) for a, b in itertools.combinations(range(K), 2)])
        if d2 < 1e-10 and t > (life or 0) + 200:
            break
        if t < STEPS:
            M = x
    kind = "static" if d1 < 1e-9 else ("two" if d2 < 1e-9 else "moving")
    X, Y = quats(M, t); G = np.linalg.eigvalsh(X.T @ X)[::-1]; G = G / max(G.sum(), 1e-300)
    H = np.linalg.eigvalsh(Y.T @ Y)[::-1]; H = H / max(H.sum(), 1e-300)
    w = float(np.ptp(np.array(angs), axis=0).max()) if angs else 0.0
    return (*job, -1 if life is None else life, t, kind, int((s > s.max() / 100).sum()), f"{1 - s.sum():.3f}", f"{w:.2f}", "/".join(f"{v:.2f}" for v in s / s.sum()), "/".join(f"{v:.2f}" for v in G), "/".join(f"{v:.2f}" for v in H))


def slow(c, a, pl, l, f):
    """D. 落ち着くまでの 2 歩ごとの変化。動き続けていたのか、ゆっくり止まったのか"""
    xs, ys = CONF[c]; K = len(xs); M = build(xs, ys, (1,) * K if a == "equal" else (1, 1.1, 1.2, 1.3)[:K]); M /= np.linalg.norm(M)
    ins = np.zeros(M.shape, bool)
    for p in range(4 * K):
        i, j = (0, 4) if p % 4 < 2 else (4, 0); ins[p, i:i+4, j:j+4] = True
    M = M + 2.0 ** -l * np.cos(np.sqrt(f) * np.arange(M.size)).reshape(M.shape) * (ins if pl == "in" else ~ins); M /= np.linalg.norm(M)
    v = []
    for t in range(12001):
        x = tri(M); x /= np.linalg.norm(x)
        if t in (4, 10, 20, 50, 100, 200, 400, 800, 1600, 3200, 6400, 12000):
            y = tri(x); y /= np.linalg.norm(y); v.append(f"{t}: {R.dist(y, M):.1e}")
        M = x
    return f"  {c} {a} {pl} 2^-{l} form {f}: " + ", ".join(v)


def main():
    out = [f"A. reduced map (1) against Tri, 3 pairs, 6 steps: largest relative difference {check():.1e}"]
    jobs = [(c, a, pl, l, f) for c in CONF for a in ("equal", "graded") for pl, l, fs in (("none", 0, (0,)), ("in", 10, (2, 3, 5)), ("in", 14, (2, 3, 5)), ("out", 14, (2, 3, 5))) for f in fs]
    with mpx.Pool(max(1, os.cpu_count() - 2)) as p:
        rows = p.map(one, jobs, chunksize=1)
    base = str(HERE / "results" / pathlib.Path(__file__).stem)
    head = "axes\tstrengths\tplace\tlevel\tform\tleaves_start\tlast_step\tfinal\tpairs_left\toutside\tangle_range_last500\tshares\tG_forward\tG_back"
    pathlib.Path(base + ".tsv").write_text(head + "\n" + "\n".join("\t".join(map(str, r)) for r in rows) + "\n", encoding="utf-8")
    out.append("B. axes strengths residue | leaves the start at step (-1: never) | final motion | pairs left | outside | shares | eigenvalues of G forward ; back | range of the angles between pairs in the last 500 steps (deg, only if still moving at 20000)")
    for r in rows:
        out.append(f"  {r[0]:8s} {r[1]:6s} {r[2]:4s} {('2^-' + str(r[3])) if r[3] else '':5s} {r[4]} | {r[5]:6d} | {r[7]:6s} at {r[6]:5d} | {r[8]} | {r[9]} | {r[11]} | {r[12]} ; {r[13]} | {r[10]}")
    out.append("\nC. counts over the 3 forms: axes strengths | residue | leaves start (median; -1 never) | static/two/moving | last step (median)")
    for c in CONF:
        for a in ("equal", "graded"):
            for pl, l in (("none", 0), ("in", 10), ("in", 14), ("out", 14)):
                q = [r for r in rows if r[:4] == (c, a, pl, l)]; md = lambda v: sorted(v)[len(v) // 2]
                out.append(f"  {c:8s} {a:6s} | {pl:4s} {l:2d} | {md([r[5] if r[5] >= 0 else STEPS + 1 for r in q]):6d} | " + "/".join(str(sum(r[7] == k for r in q)) for k in ("static", "two", "moving")) + f" | {md([r[6] for r in q])}")
    out.append("\nD. change over 2 steps at chosen steps")
    out += [slow("ijk+fwd", "equal", "in", 14, 3), slow("ijk+fwd", "graded", "out", 14, 2), slow("ijk", "graded", "in", 14, 2), slow("four", "equal", "in", 14, 2), slow("four", "equal", "out", 14, 2), slow("iii", "equal", "in", 14, 2)]
    print("\n".join(out)); pathlib.Path(base + ".txt").write_text("\n".join(out) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
