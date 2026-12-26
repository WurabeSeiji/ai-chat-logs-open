#!/usr/bin/env python3
"""2×2×2 の数え上げ（走行系は使わない、整数だけ）。2026-12-26

マスの値は i^a (1+i)^n （a = 0..3、n は整数）だけ。これは「8 通りの位相 × 2 の累乗（√2 を含む）」で、
掛け算は (a, n) の足し算になり、仮数部は実部・虚部とも 1 ビットで足りる。
Tri_ijk = Σ_pqr T_ipq T_qjr T_rpk（共役なし）を当てたあと、全マスがまたこの形（か 0）に戻る状態を数える。
戻らないマスが 1 つでも出たら、その歩で「外れ」とする。

 段 A: 8 マスとも位相 8 通り（a = 0..3、n = 0, 1）。8^8 = 16,777,216 通り全部。
 段 B: T_000 = T_001 = 1 に固定し、残り 6 マスを a = 0..3、n = -2..2 の 20 通り。20^6 = 64,000,000 通り全部。
       （全体の定数倍と、1 番目・3 番目の添字の対角の取り替え T_ijk → d_i T_ijk / d_k でこの形に寄せられる、という前提。
         その前提（Tri がこの取り替えと両立すること）は selfcheck で厳密に確かめる。）

各状態について STEPS 歩まで進め、次を記録する。
 fail_step   : 初めて形から外れた歩（外れなければ -1）
 zeros_final : 最後の歩で 0 のマスの数（8 なら全部 0）
 period      : 形（全体の定数倍を除いた状態）が最後に繰り返している周期（見つからなければ -1）。
               -2 は、形には戻り続けるが基準のマスとの大きさの比が 2 の 30 乗（n の差 60）を超えたので打ち切った状態（そのとき preperiod は打ち切った歩）
 preperiod   : その周期に入った歩
 real_equiv  : 0 歩目の状態が、全体の定数倍と上の対角の取り替えで実数だけの状態に直せるか（1 = 直せる）
 g8_tail     : 基準のマス（0 でない最初のマス）の位相（1/8 回転の何倍か）の最後の 8 歩

使い方:  python3 このファイル selfcheck | test | run（run は端末から切り離して動く。記録は logs/）"""
import itertools, os, sys, time, collections
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent; OUT = HERE / "results"; LOGS = HERE / "logs"
STEPS = 40; BATCH = 100_000; ZERO_CODE = -1_000_000_000; SPREAD_LIMIT = 60
CELLS = list(itertools.product(range(2), repeat=3)); FLAT = {c: n for n, c in enumerate(CELLS)}
I1 = np.zeros((8, 8), dtype=np.int64); I2 = I1.copy(); I3 = I1.copy()
for (i, j, k) in CELLS:
    for t, (p, q, r) in enumerate(CELLS):
        I1[FLAT[(i, j, k)], t] = FLAT[(i, p, q)]; I2[FLAT[(i, j, k)], t] = FLAT[(q, j, r)]; I3[FLAT[(i, j, k)], t] = FLAT[(r, p, k)]

def pow2(v): return (v > 0) & ((v & (v - 1)) == 0)
def log2_exact(v):  # v は 2 の累乗（そうでない所の値は使わない）
    return (np.frexp(np.maximum(v, 1).astype(np.float64))[1] - 1).astype(np.int64)

def tri_step(A, N, Z):
    """A, N, Z: (B, 8)。戻り値: A2, N2, Z2, fail(B,), range_exceeded(B,)。N2 は絶対値（正規化前）。"""
    ta = A[:, I1] + A[:, I2] + A[:, I3]; tn = N[:, I1] + N[:, I2] + N[:, I3]; tz = Z[:, I1] | Z[:, I2] | Z[:, I3]
    big = np.int64(1) << 40
    nmin = np.where(tz, big, tn).min(axis=2); nmin = np.where(nmin == big, 0, nmin)  # (B, 8): 出力のマスごと
    m = np.where(tz, 0, tn - nmin[:, :, None]); exceeded = (m > 100).any(axis=(1, 2)); m = np.minimum(m, 100)
    h = m >> 1; odd = (m & 1).astype(bool); rot = (ta + h) & 3; mag = np.left_shift(np.int64(1), h)
    x0 = mag; y0 = np.where(odd, mag, 0)
    x = np.select([rot == 0, rot == 1, rot == 2], [x0, -y0, -x0], y0); y = np.select([rot == 0, rot == 1, rot == 2], [y0, x0, -y0], -x0)
    x = np.where(tz, 0, x); y = np.where(tz, 0, y); X = x.sum(axis=2); Y = y.sum(axis=2)
    ax = np.abs(X); ay = np.abs(Y); Z2 = (X == 0) & (Y == 0)
    real = (Y == 0) & pow2(ax); imag = (X == 0) & pow2(ay); diag = (ax == ay) & pow2(ax)
    fail = ~(Z2 | real | imag | diag).all(axis=1)
    N2 = np.where(real, 2 * log2_exact(ax), np.where(imag, 2 * log2_exact(ay), np.where(diag, 2 * log2_exact(ax) + 1, 0))) + nmin
    A2 = np.where(real, np.where(X > 0, 0, 2), np.where(imag, np.where(Y > 0, 1, 3),
         np.where((X > 0) & (Y > 0), 0, np.where((X < 0) & (Y > 0), 1, np.where((X < 0) & (Y < 0), 2, 3)))))
    L = np.where(real | diag, log2_exact(ax), np.where(imag, log2_exact(ay), 0))  # 2^L = (1+i)^(2L) (-i)^L なので位相を L だけ戻す
    A2 = (A2 - L) & 3
    A2 = np.where(Z2, 0, A2); N2 = np.where(Z2, 0, N2)
    return A2.astype(np.int64), N2.astype(np.int64), Z2, fail, exceeded

def normalize(A, N, Z):
    """基準のマス（0 でない最初のマス）で割る。戻り値: A, N, 基準のマスの位相（1/8 回転の倍数、全部 0 なら 0）。"""
    ref = np.argmax(~Z, axis=1); rows = np.arange(len(A)); ar = A[rows, ref]; nr = N[rows, ref]; dead = Z.all(axis=1)
    A2 = np.where(Z, 0, (A - ar[:, None]) & 3); N2 = np.where(Z, 0, N - nr[:, None])
    return A2, N2, np.where(dead, 0, (nr + 2 * ar) & 7)

def codes(A, N, Z): return np.where(Z, ZERO_CODE, A + 4 * N).astype(np.int64)

def real_equivalent(A, N):
    """0 歩目（全マス 0 でない）: T_000 で割り、T_001 が 1 になるよう 1・3 番目の添字の対角の取り替えをしたとき全マスが実数か。"""
    a = A - A[:, [0]]; n = N - N[:, [0]]; wa = a[:, [1]].copy(); wn = n[:, [1]].copy()
    for (i, j, k) in CELLS:
        c = FLAT[(i, j, k)]
        if i == 0 and k == 1: a[:, [c]] -= wa; n[:, [c]] -= wn
        if i == 1 and k == 0: a[:, [c]] += wa; n[:, [c]] += wn
    canon = codes(a & 3, n, np.zeros_like(a, dtype=bool))
    return ((n & 1) == 0).all(axis=1) & (((a + (n >> 1)) & 1) == 0).all(axis=1), canon

def stage_states(stage, start, stop):
    s = np.arange(start, stop, dtype=np.int64); A = np.zeros((len(s), 8), dtype=np.int64); N = np.zeros_like(A)
    if stage == "A":
        for c in range(8): v = (s // 8 ** (7 - c)) % 8; A[:, c] = v >> 1; N[:, c] = v & 1
    else:
        for d, c in enumerate(range(2, 8)): v = (s // 20 ** (5 - d)) % 20; A[:, c] = v % 4; N[:, c] = v // 4 - 2
    return s, A, N
TOTAL = {"A": 8 ** 8, "B": 20 ** 6}

def run_batch(stage, start, stop, summary, keep):
    s, A, N = stage_states(stage, start, stop); Z = np.zeros_like(A, dtype=bool)
    req, canon = real_equivalent(A.copy(), N.copy()); A, N, g8 = normalize(A, N, Z)
    hist = [codes(A, N, Z)]; g8h = [g8]; alive = np.arange(len(s))
    for t in range(1, STEPS + 1):
        A2, N2, Z2, fail, exceeded = tri_step(A, N, Z)
        for b in np.nonzero(exceeded)[0]: A2[b], N2[b], Z2[b], fail[b] = py_step(A[b], N[b], Z[b])
        for r in (0, 1):
            cnt = int((fail & (req[alive] == r)).sum())
            if cnt: summary[(stage, t, -1, -1, -1, r, "")] += cnt
        ok = ~fail; A, N, Z = A2[ok], N2[ok], Z2[ok]; alive = alive[ok]; hist = [h[ok] for h in hist]; g8h = [g[ok] for g in g8h]
        if len(alive) == 0: return
        A, N, gstep = normalize(A, N, Z); g8h.append((3 * g8h[-1] + gstep) & 7); hist.append(codes(A, N, Z))
        wide = np.abs(N).max(axis=1) > SPREAD_LIMIT  # 基準のマスとの大きさの比が 2 の 30 乗を超えた（n の差が 60 超）: 打ち切る
        if wide.any():
            for r in (0, 1):
                cnt = int((wide & (req[alive] == r)).sum())
                if cnt: summary[(stage, -1, -1, -2, t, r, "")] += cnt
            ok = ~wide; A, N, Z = A[ok], N[ok], Z[ok]; alive = alive[ok]; hist = [h[ok] for h in hist]; g8h = [g[ok] for g in g8h]
            if len(alive) == 0: return
    H = np.stack(hist, axis=1); G = np.stack(g8h, axis=1); B = len(alive)
    period = np.full(B, -1); pre = np.full(B, -1)
    for p in range(1, STEPS + 1):
        hit = (period == -1) & (H[:, STEPS] == H[:, STEPS - p]).all(axis=1); period[hit] = p
    for b in range(B):
        p = period[b]
        if p > 0:
            for t in range(0, STEPS - p + 1):
                if (H[b, t] == H[b, t + p]).all(): pre[b] = t; break
    zf = (H[:, STEPS] == ZERO_CODE).sum(axis=1)
    for b in range(B):
        tail = "".join(str(int(v)) for v in G[b, -8:]); r = int(req[alive[b]])
        summary[(stage, -1, int(zf[b]), int(period[b]), int(pre[b]), r, tail)] += 1
        if not r and zf[b] < 8:
            keep.append((stage, int(s[alive[b]]), int(zf[b]), int(period[b]), int(pre[b]), tail, " ".join(str(int(v)) for v in H[b, 0]), " ".join(str(int(v)) for v in canon[alive[b]])))

def py_step(a, n, z):
    """1 状態の 1 歩を python の整数で（項どうしの n の差が 100 を超えたときだけ使う）。"""
    T = {}
    nz = [int(n[c]) for c in range(8) if not z[c]]; base = min(nz) if nz else 0
    for c in CELLS:
        f = FLAT[c]; T[c] = (0, 0) if z[f] else g_cell(int(a[f]), int(n[f]) - base)
    U = g_tri(T); A2 = np.zeros(8, dtype=np.int64); N2 = np.zeros(8, dtype=np.int64); Z2 = np.zeros(8, dtype=bool)
    for c in CELLS:
        f = FLAT[c]; x, y = U[c]
        if not g_in_set((x, y)): return A2, N2, Z2, True
        if x == 0 and y == 0: Z2[f] = True; continue
        L = max(abs(x), abs(y)).bit_length() - 1
        if y == 0: aa, nn = (0 if x > 0 else 2), 2 * L
        elif x == 0: aa, nn = (1 if y > 0 else 3), 2 * L
        else: aa, nn = (0 if x > 0 and y > 0 else 1 if x < 0 and y > 0 else 2 if x < 0 else 3), 2 * L + 1
        A2[f] = (aa - L) & 3; N2[f] = nn + 3 * base
    return A2, N2, Z2, False

# ---- 確かめ（python の整数だけ、numpy の計算とは別の書き方）----
def g_mul(u, v): return (u[0] * v[0] - u[1] * v[1], u[0] * v[1] + u[1] * v[0])
def g_cell(a, n):  # i^a (1+i)^n、n >= 0
    v = (1, 0)
    for _ in range(a): v = g_mul(v, (0, 1))
    for _ in range(n): v = g_mul(v, (1, 1))
    return v
def g_tri(T):
    U = {}
    for (i, j, k) in CELLS:
        sr = si = 0
        for (p, q, r) in CELLS:
            v = g_mul(g_mul(T[(i, p, q)], T[(q, j, r)]), T[(r, p, k)]); sr += v[0]; si += v[1]
        U[(i, j, k)] = (sr, si)
    return U
def g_in_set(v):
    x, y = abs(v[0]), abs(v[1]); p2 = lambda w: w > 0 and w & (w - 1) == 0
    return (x == 0 and y == 0) or (y == 0 and p2(x)) or (x == 0 and p2(y)) or (x == y and p2(x))
def selfcheck(out):
    # 1. numpy の 1 歩が python の整数の Tri と同じ判定・同じ値になるか（段 A の状態を 9,973 個おき、3 歩）
    bad = n_states = 0
    for s0 in range(0, 8 ** 8, 9973):
        s, A, N = stage_states("A", s0, s0 + 1); Z = np.zeros_like(A, dtype=bool)
        T = {c: g_cell(int(A[0, FLAT[c]]), int(N[0, FLAT[c]])) for c in CELLS}; n_states += 1
        for t in range(3):
            A, N, Z, fail, _ = tri_step(A, N, Z); T = g_tri(T); ok_py = all(g_in_set(v) for v in T.values())
            if ok_py != (not fail[0]): bad += 1; break
            if not ok_py: break
            nmin = min(int(N[0, c]) for c in range(8) if not Z[0, c]) if not Z[0].all() else 0
            for c in CELLS:
                f = FLAT[c]; mine = (0, 0) if Z[0, f] else g_cell(int(A[0, f]), int(N[0, f]))
                if mine != T[c]: bad += 1
    print(f"selfcheck 1: numpy step against python integers, {n_states} states of stage A, up to 3 steps: mismatches {bad}", file=out)
    # 2. Tri(d_i e_k T_ijk) = c^2 d_i e_k Tri(T)_ijk（d_i e_i = c）
    bad2 = n2 = 0
    for d, e, c in (((1, 0), (1, 1)), ((2, 0), (1, -1)), (2, 0)), (((0, 1), (1, 1)), ((0, -4), (2, -2)), (4, 0)), (((1, 1), (0, 2)), ((2, -2), (0, -2)), (4, 0)):
        assert g_mul(d[0], e[0]) == c and g_mul(d[1], e[1]) == c
        for s0 in range(0, 8 ** 8, 104729):
            s, A, N = stage_states("A", s0, s0 + 1); T = {cc: g_cell(int(A[0, FLAT[cc]]), int(N[0, FLAT[cc]])) for cc in CELLS}
            T2 = {(i, j, k): g_mul(g_mul(d[i], e[k]), T[(i, j, k)]) for (i, j, k) in CELLS}; U = g_tri(T); U2 = g_tri(T2); n2 += 1
            for (i, j, k) in CELLS:
                if U2[(i, j, k)] != g_mul(g_mul(g_mul(c, c), g_mul(d[i], e[k])), U[(i, j, k)]): bad2 += 1
    print(f"selfcheck 2: Tri(d_i e_k T) = c^2 d_i e_k Tri(T) with d_i e_i = c, {n2} cases: mismatches {bad2}", file=out)
    return bad == 0 and bad2 == 0

def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else ""
    if mode == "selfcheck": sys.exit(0 if selfcheck(sys.stdout) else 1)
    if mode == "test":
        summary = collections.Counter(); keep = []; t0 = time.time(); run_batch("A", 0, BATCH, summary, keep); t1 = time.time(); run_batch("B", 0, BATCH, summary, keep)
        print("seconds per batch A, B:", round(t1 - t0, 2), round(time.time() - t1, 2)); print(sorted(summary.items())[:20]); print(len(keep), keep[:3]); return
    if mode != "run": print(__doc__); return
    LOGS.mkdir(exist_ok=True); OUT.mkdir(exist_ok=True); child = os.fork()
    if child > 0: print("started; pid of the child that goes on:", child, flush=True); os._exit(0)
    os.setsid(); log = open(LOGS / "run_log.txt", "w", buffering=1); os.dup2(log.fileno(), 1); os.dup2(log.fileno(), 2)
    print("pid", os.getpid(), "parent pid", os.getppid(), "started", time.strftime("%Y-%m-%d %H:%M:%S"), flush=True)
    if not selfcheck(sys.stdout): print("selfcheck failed; stopped"); sys.exit(1)
    summary = collections.Counter(); keep = []
    for stage in ("A", "B"):
        for start in range(0, TOTAL[stage], BATCH):
            run_batch(stage, start, min(start + BATCH, TOTAL[stage]), summary, keep)
            if (start // BATCH) % 20 == 0: print(stage, start, time.strftime("%H:%M:%S"), "kept", len(keep), flush=True)
    with open(OUT / "summary_counts.tsv", "w") as f:
        f.write("stage\tfail_step\tzeros_final\tperiod\tpreperiod\treal_equiv\tg8_tail\tcount\n")
        for key, cnt in sorted(summary.items()): f.write("\t".join(str(v) for v in key) + f"\t{cnt}\n")
    with open(OUT / "states_kept_never_fail_not_all_zero_not_real_equivalent.tsv", "w") as f:
        f.write("stage\tstate_index\tzeros_final\tperiod\tpreperiod\tg8_tail\tcodes_step0_normalized(a+4n per cell 000..111)\tcodes_canonical(gauge fixed)\n")
        for row in keep: f.write("\t".join(str(v) for v in row) + "\n")
    print("finished", time.strftime("%Y-%m-%d %H:%M:%S"), "kept", len(keep), flush=True)
main()
