#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
速報 H・I の影響分析（06_速報H_I.md）のための軽い確認計算（Claude Code, 2026-12-04）。乱数なし。

既存のファイルは変更しない。既存の検証スクリプトと同じ構成・同じ初期値・同じ写像を使い、
「丸めの入り方だけ」を変えて結果が変わるかを見る。新しい割り算・規格化は入れない
（既存の F(T) = Tri(T)/||Tri(T)|| と G_κ の normalize だけ）。

  [A] 検証 T（K=3、内部 7 次元閉包）の再現。更新式を
        orig： X ← (1−κ) X + κ·sgn·Tri(X)/||Tri(X)||          （検証 T と同じ書き方）
        alt ： X ← X + κ·(sgn·Tri(X)/||Tri(X)|| − X)          （代数的には同じ。丸めだけが違う）
      の 2 通りで回し、n=600 の生存・崩壊、|Q|/|R|、外部 3 殻の入れ替え（S_3）に対する非対称を比べる。
  [B] 検証 P（54D の 2 行写像、1 次元の部分空間）の再現。倍精度と mpmath（50 桁）で同じ初期値から回し、
      n=1000 での崩壊・生存を比べる。
  [C] 検証 K（54D 直接反復、80 段）で、読み捨てられている「10 変数の空間の外への漏れ」を表示する。
      既存スクリプトの本文を読み込み、出力先と 1 行だけを置き換えて実行する（元のファイルは書き換えない）。

実行：三次元正方配列の積と自己無撞着_20261127/ をカレントにして
  PYTHONDONTWRITEBYTECODE=1 /usr/bin/python3 <このファイル>
出力：このファイルと同じフォルダの 06_速報H_I_確認計算.txt
"""
import itertools
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.abspath(os.path.join(HERE, "..", "..", "三次元正方配列の積と自己無撞着_20261127"))
sys.path.insert(0, SRC)
os.chdir(SRC)

OUT = os.path.join(HERE, "06_速報H_I_確認計算.txt")
_lines = []


def log(s=""):
    print(s, flush=True)
    _lines.append(str(s))


# ----------------------------------------------------------------------------- [A]
def part_A():
    from bm_product_algebra_tables_v0 import make_mult_table
    import hexagon_exp6_54d_kappa_v0 as m54
    import hexagon_exp10_54d_symmetry_restricted_v0 as e10
    from tri_loop_o8_multishell_dynamics_v0 import sandwich_8d

    log("=" * 100)
    log("[A] 検証 T の再現（K=3、内部 7 次元閉包、1 ステップ G_κ、n=600）：更新式の書き方だけを変える")
    log("=" * 100)
    O8_raw = np.array(make_mult_table(8), dtype=np.float64)
    E4 = []
    for g in ([0], [1, 2, 3], [4], [5, 6, 7]):
        P = np.zeros((8, 8, 8))
        for j in g:
            P[:, j, :] = O8_raw[:, j, :]
        E4.append(P / np.linalg.norm(P))
    M4 = np.zeros((4, 4))
    for a in range(4):
        for b in range(4):
            M4[a, b] = float(np.vdot(sandwich_8d(E4[a], E4[b], E4[a]), E4[b]))

    Bf = e10.base_f()
    Bcc = [e10.base_cd(c, c, False) for c in range(3)]
    basis = [Bf / np.linalg.norm(Bf)] + [B / np.linalg.norm(B) for B in Bcc]
    for _ in range(3):
        d_cur = len(basis)
        added = 0
        for al in range(d_cur):
            for be in range(d_cur):
                for ga in range(al, d_cur):
                    S1 = m54.sandwich(basis[al], basis[be], basis[ga])
                    S = S1 if al == ga else 0.5 * (S1 + m54.sandwich(basis[ga], basis[be], basis[al]))
                    R = S.copy()
                    for b in basis:
                        R = R - float(np.vdot(R, b)) * b
                    nR, nS = float(np.linalg.norm(R)), float(np.linalg.norm(S))
                    if nS > 1e-13 and nR / nS > 1e-10:
                        for b in basis:
                            R = R - float(np.vdot(R, b)) * b
                        basis.append(R / float(np.linalg.norm(R)))
                        added += 1
        if added == 0:
            break
    d_int = len(basis)
    assert d_int == 7
    D_ex = np.zeros((d_int,) * 4)
    for al in range(d_int):
        for be in range(d_int):
            for ga in range(al, d_int):
                S1 = m54.sandwich(basis[al], basis[be], basis[ga])
                S = S1 if al == ga else 0.5 * (S1 + m54.sandwich(basis[ga], basis[be], basis[al]))
                co = np.array([float(np.vdot(S, basis[de])) for de in range(d_int)])
                D_ex[al, be, ga, :] = co
                D_ex[ga, be, al, :] = co

    u_int = np.zeros(d_int)
    u_int[0] = (-np.sqrt(5.0) / 60.0) * np.sqrt(120.0)
    for c in range(3):
        u_int[1 + c] = (np.sqrt(5.0) / 12.0) * np.sqrt(8.0)
    u_int = u_int / np.linalg.norm(u_int)
    phi = 0.25 * np.pi
    d_gen = sorted([np.cos(2.0 * np.pi * k / 3.0 + phi) for k in range(3)], reverse=True)
    u_pert = u_int.copy()
    for c in range(3):
        u_pert[1 + c] *= (1.0 + 1e-3 * d_gen[c])
    u_pert = u_pert / np.linalg.norm(u_pert)
    u1 = np.array([1.0, np.sqrt(3.0), 1.0, np.sqrt(3.0)]) / np.sqrt(8.0)
    u3 = np.einsum("i,j,k->ijk", u1, u1, u1)
    eR3 = np.zeros((4, 4, 4)); eR3[2, 2, 2] = 1.0
    eQ3 = np.zeros((4, 4, 4)); eQ3[3, 3, 3] = 1.0
    u3p = u3 + 1e-3 * (eR3 + eQ3)
    u3p = u3p / np.linalg.norm(u3p)
    X0 = np.multiply.outer(u3p, u_pert)
    X0 = X0 / float(np.linalg.norm(X0))

    def tri_K3(X):
        P = np.zeros((d_int, d_int, 4, 4, 4))
        for al in range(d_int):
            for ga in range(al, d_int):
                y = X[..., al] * X[..., ga]
                y = np.tensordot(y, M4, axes=([0], [0]))
                y = np.tensordot(y, M4, axes=([0], [0]))
                y = np.tensordot(y, M4, axes=([0], [0]))
                P[al, ga] = y
                P[ga, al] = y
        Q = np.einsum("abgd,agi->bdi", D_ex, P.reshape(d_int, d_int, 64))
        return np.einsum("ib,bdi->id", X.reshape(64, d_int), Q).reshape(4, 4, 4, d_int)

    perms = [p for p in itertools.permutations(range(3)) if p != (0, 1, 2)]

    def asym(X):
        """外部 3 殻の入れ替えに対する非対称（最大成分で割った相対値。読出しのための量で、力学には入れない）。"""
        return max(float(np.max(np.abs(X - np.transpose(X, p + (3,))))) for p in perms) / float(np.max(np.abs(X)))

    def run(kap, n_steps, variant, trace=None):
        X = X0.copy()
        tr = []
        for n in range(n_steps):
            if trace and n in trace:
                tr.append((n, asym(X), float(np.linalg.norm(X[..., 1:4]))))
            TX = tri_K3(X)
            nT = float(np.linalg.norm(TX))
            if nT < 1e-30:
                break
            sgn = 1.0 if float(np.sum(TX * X)) >= 0 else -1.0
            if variant == "orig":
                Xn = (1.0 - kap) * X + kap * (sgn * TX / nT)
            else:
                Xn = X + kap * (sgn * TX / nT - X)
            X = Xn / float(np.linalg.norm(Xn))
        yl3 = float(np.linalg.norm(X[..., 1:4]))
        nR, nQ = float(np.linalg.norm(X[2, 2, 2])), float(np.linalg.norm(X[3, 3, 3]))
        idx = np.unravel_index(np.argmax(np.abs(X)), X.shape)
        if trace:
            tr.append((n_steps, asym(X), yl3))
        return yl3, nQ / max(nR, 1e-15), asym(X), idx, tr

    log(f"    初期値の S_3 非対称 = {asym(X0):.2e}（厳密には 0）")
    log("    [A1] 検証 T の精密走査と同じ 43 点（0.500〜0.710、0.005 刻み）、n=600")
    log(f"   {'κ':>6} | {'orig |Y_Λ3|':>11} {'|Q|/|R|':>8} {'S3 非対称':>9} {'最大成分':>10} | "
        f"{'alt |Y_Λ3|':>11} {'|Q|/|R|':>8} {'S3 非対称':>9} {'最大成分':>10} | 生死が一致")
    n_diff = 0
    alive_o, alive_a = [], []
    for kap in np.round(np.arange(0.500, 0.7101, 0.005), 4):
        yo, qo, ao, io, _ = run(float(kap), 600, "orig")
        ya, qa, aa, ia, _ = run(float(kap), 600, "alt")
        same = (yo > 0.1) == (ya > 0.1)
        n_diff += (not same)
        if yo > 0.1:
            alive_o.append(float(kap))
        if ya > 0.1:
            alive_a.append(float(kap))
        log(f"   {kap:6.4f} | {yo:11.6f} {qo:8.5f} {ao:9.2e} {str(tuple(int(v) for v in io)):>10} | "
            f"{ya:11.6f} {qa:8.5f} {aa:9.2e} {str(tuple(int(v) for v in ia)):>10} | {'一致' if same else '★不一致'}")
    log(f"    生死が食い違った点の数 = {n_diff} / 43")
    log(f"    orig の生存点：{alive_o}")
    log(f"    alt  の生存点：{alive_a}")
    log("    [A2] κ=0.6450（帯の中心）と κ=0.6300（崩壊側）での S_3 非対称と |Y_Λ3| の推移（orig）")
    for kap in (0.6450, 0.6300):
        _, _, _, _, tr = run(kap, 600, "orig", trace=(0, 10, 20, 30, 40, 50, 75, 100, 150, 200, 300, 400, 500))
        log(f"      κ={kap:.4f}: " + "、".join(f"n={n}: {a:.1e} / {y:.4f}" for n, a, y in tr))
    log("    [A3] 帯の中の 3 点を n=3000 まで延ばす（検証 T は n=600 まで）。S_3 非対称 / |Y_Λ3| / |Q|/|R| / 最大成分")
    marks = (600, 800, 1000, 1200, 1400, 1600, 1800, 2000, 2500, 3000)
    for kap in (0.6350, 0.6450, 0.6550):
        for variant in ("orig", "alt"):
            X = X0.copy()
            out = []
            for n in range(1, 3001):
                TX = tri_K3(X)
                nT = float(np.linalg.norm(TX))
                sgn = 1.0 if float(np.sum(TX * X)) >= 0 else -1.0
                if variant == "orig":
                    Xn = (1.0 - kap) * X + kap * (sgn * TX / nT)
                else:
                    Xn = X + kap * (sgn * TX / nT - X)
                X = Xn / float(np.linalg.norm(Xn))
                if n in marks:
                    nR, nQ = float(np.linalg.norm(X[2, 2, 2])), float(np.linalg.norm(X[3, 3, 3]))
                    idx = tuple(int(v) for v in np.unravel_index(np.argmax(np.abs(X)), X.shape))
                    out.append(f"n={n}: {asym(X):.1e} / {float(np.linalg.norm(X[..., 1:4])):.6f} / {nQ / max(nR, 1e-300):.5g} / {idx}")
            log(f"      κ={kap:.4f} {variant:>4}: " + "；".join(out))


# ----------------------------------------------------------------------------- [B]
def part_B():
    import mpmath as mp
    mp.mp.dps = 50
    log("\n" + "=" * 100)
    log("[B] 検証 P の再現（2 行写像の 1 次元部分空間、n=1000）：倍精度と mpmath 50 桁の比較")
    log("=" * 100)

    def r_fixed(k):
        rts = np.roots([2.5, -5.0 / 6.0, 1.0 / 90.0, k / 54.0])
        return float([z.real for z in rts if abs(z.imag) < 1e-12][0])

    def run_f(k, kap, n):
        a = r_fixed(k) * (1.0 + 1e-3); y = 1.0
        nv = np.sqrt(120.0 * a * a + 8.0 * k * y * y); a, y = a / nv, y / nv
        ys = []
        for i in range(n):
            ap = -2.5 * a**3 - k * y**3 / 54.0
            yp = (-5.0 / 6.0) * a * y * y + y**3 / 90.0
            nt = np.sqrt(120.0 * ap * ap + 8.0 * k * yp * yp)
            an = (1.0 - kap) * a + kap * ap / nt
            yn = (1.0 - kap) * y + kap * yp / nt
            nn = np.sqrt(120.0 * an * an + 8.0 * k * yn * yn)
            a, y = an / nn, yn / nn
            if i >= n - 200:
                ys.append(abs(y))
        return max(ys), a / y if y != 0 else float("inf")

    def run_m(k, kap, n):
        kap = mp.mpf(repr(kap))
        a = mp.mpf(r_fixed(k)) * (1 + mp.mpf("1e-3")); y = mp.mpf(1)
        nv = mp.sqrt(120 * a * a + 8 * k * y * y); a, y = a / nv, y / nv
        ys = []
        for i in range(n):
            ap = -mp.mpf(5) / 2 * a**3 - k * y**3 / 54
            yp = -mp.mpf(5) / 6 * a * y * y + y**3 / 90
            nt = mp.sqrt(120 * ap * ap + 8 * k * yp * yp)
            an = (1 - kap) * a + kap * ap / nt
            yn = (1 - kap) * y + kap * yp / nt
            nn = mp.sqrt(120 * an * an + 8 * k * yn * yn)
            a, y = an / nn, yn / nn
            if i >= n - 200:
                ys.append(abs(y))
        return float(max(ys)), float(a / y) if y != 0 else float("inf")

    for k, label, kaps in (
        (1, "階数 1 (1,0,0)：物質の上限の壁の付近", [0.6890, 0.6900, 0.6905, 0.6910, 0.6915, 0.6920, 0.6925, 0.69275, 0.6930, 0.6935, 0.6940, 0.6950]),
        (3, "A4 部分空間 (1,1,1)：周期 2 の窓の両端と崩壊の境", [0.6150, 0.6195, 0.6200, 0.6205, 0.6430, 0.6655, 0.6660, 0.6665, 0.6680, 0.6690, 0.6695, 0.6700]),
    ):
        log(f"    --- {label} ---")
        log(f"   {'κ':>8} | {'倍精度 max|y|(終わり 200 段)':>26} {'r(1000)':>12} | {'50 桁 max|y|':>14} {'r(1000)':>12} | 崩壊の判定（max|y| < 1e-10）")
        for kap in kaps:
            yf, rf = run_f(k, kap, 1000)
            ym, rm = run_m(k, kap, 1000)
            cf, cm = yf < 1e-10, ym < 1e-10
            log(f"   {kap:8.5f} | {yf:26.4e} {rf:+12.5g} | {ym:14.4e} {rm:+12.5g} | "
                f"倍精度 {'崩壊' if cf else '生存'}、50 桁 {'崩壊' if cm else '生存'}{'' if cf == cm else '  ★不一致'}")


# ----------------------------------------------------------------------------- [C]
def part_C():
    log("\n" + "=" * 100)
    log("[C] 検証 K（54D 直接反復、80 段）：10 変数の空間の外への漏れを表示（元のスクリプトでは読み捨て）")
    log("=" * 100)
    path = os.path.join(SRC, "tri_loop_54d_su5_to_sm_breaking_v0.py")
    src = open(path, encoding="utf-8").read()
    old_out = 'OUT = "results/tri_loop_54d_su5_to_sm_breaking_v0.txt"'
    old_line = "c, _ = proj10(T)"
    assert src.count(old_out) == 1 and src.count(old_line) == 1
    tmp_out = os.path.join(HERE, "06_速報H_I_確認計算_検証K漏れつき.txt")
    src = src.replace(old_out, f"OUT = {tmp_out!r}")
    src = src.replace(old_line, "c, _lk = proj10(T); log(f'        [確認] n={n}: 10 変数の空間の外への漏れ = {_lk:.3e}')")
    ns = {"__name__": "__main__", "__file__": path}
    import io
    import contextlib
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        exec(compile(src, path, "exec"), ns)
    keep = False
    for ln in buf.getvalue().splitlines():
        if ln.startswith("[3]"):
            keep = True
        if keep and not ln.startswith("Saved"):
            log("    " + ln)


def main():
    t0 = time.time()
    log("速報 H・I の影響分析のための確認計算（Claude Code, 2026-12-04）。乱数なし。")
    log(f"Python {sys.version.split()[0]}、numpy {np.__version__}")
    part_A()
    part_B()
    part_C()
    log(f"\n所要時間 {time.time() - t0:.1f} s")
    with open(OUT, "w", encoding="utf-8") as f:
        f.write("\n".join(_lines) + "\n")


if __name__ == "__main__":
    main()
