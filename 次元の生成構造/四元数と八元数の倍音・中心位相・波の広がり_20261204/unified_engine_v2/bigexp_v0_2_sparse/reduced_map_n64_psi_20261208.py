#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N = 64（O8⊗O8）の種 (0,1,0) の走行（I1）を、対称性で縮めた 110 係数の写像で再現し、
Ψ の方向（外側の S 奇の組 ⊗ 内側の Ψ）の係数が τ ≈ 36 で最大になってから減る理由を調べる（2026-12-08）。

縮約：
  状態は外側の G2 不変な 3 階テンソル U（5 本）と内側の su(3) 不変な 3 階テンソル V（22 本）の積 U⊗V の
  110 次元に厳密に入る（check_seed_state_symmetry / invariant_subspace で確認済み）。
  基底はすべて整数の成分（±1）で、互いに台が重ならないように作る：
    外側 U：A = e0e0e0、B1 = Σ_j e0⊗e_j⊗e_j、B2 = Σ_j e_j⊗e0⊗e_j、B3 = Σ_j e_j⊗e_j⊗e0、Φ = 積表の 3 形式（j,k,l ≥ 1）
    内側 V：(a) e_s⊗e_t⊗e_u（s,t,u ∈ {0,1}）の 8 本
            (b) 1 本の脚が e_s（s ∈ {0,1}、位置 3 通り）で、残り 2 本が ℂ³ = span{e2..e7} の δ または ω の 12 本
                （ω_ab = C[1,a,b]：e1 による左乗法）
            (c) ℂ³ の 3 本の脚の 3 形式 2 本：Re = C[a,b,c]（a,b,c ≥ 2）、Ψ = Σ_d C[a,b,d] ω[d,c]
  Tri は外側と内側に分かれる：Tri(u1⊗v1, u2⊗v2, u3⊗v3) = Tri(u1,u2,u3) ⊗ Tri(v1,v2,v3)。
  そこで外側の表 Ot[a,b,c] = Tri(U_a,U_b,U_c) と内側の表 It[α,β,γ] = Tri(V_α,V_β,V_γ) を整数で計算し、基底で
  厳密に展開する（展開の残りが 0 であることを確かめる）。
  縮めた写像：y[d,δ] = Σ x[a,α] x[b,β] x[c,γ] · Ot[a,b,c → d] · It[α,β,γ → δ]
  1024 ビット（mpmath）で 1 歩ずつ回し、毎歩、係数の最大の絶対値で割る（2 の冪で割るエンジンとは倍率だけが違う）。
確かめ：保存済みの 512 ビットの状態（τ = 0,1,2,10,36,45,50,60,70,75,100,150）を、同じ基底の代表のマスから
  係数に読み、最大で割ったものと比べる。
調べること：
  - Ψ の方向の係数 x[B1,Ψ]、x[B3,Ψ] を全部の歩で出す。
  - 1 歩の Ψ の方向の新しい値を、3 つの因子のうち Ψ の方向が何個入っている項から来たか（0〜3 個）に分ける。
    0 個の項は背景から Ψ の方向を生む「源」、1 個の項は Ψ の方向を背景が増幅・減衰する「線形の乗数」。
  - 背景の主な係数の推移。
出力：runs/reduced_map_n64_psi_20261208/（summary.json、psi_series.tsv、validation.tsv、background_series.tsv）
"""
import json
import pathlib
import sys
from fractions import Fraction

import mpmath as mp
import numpy as np

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
REF_DIR = HERE.parents[2] / "三次元正方配列の積と自己無撞着_20261127"
sys.path.insert(0, str(REF_DIR))
from bm_product_algebra_tables_v0 import make_mult_table  # noqa: E402

OLD = HERE.parent / "bigexp_v0_1" / "runs"
STATES = OLD / "n64_control_bigexp_500" / "I1_prec512" / "states"
OUT = HERE / "runs" / "reduced_map_n64_psi_20261208"
STEPS = 150
mp.mp.prec = 1024


def table():
    T = make_mult_table(8)
    C = np.zeros((8, 8, 8), dtype=np.int64)
    for i in range(8):
        for j in range(8):
            for k in range(8):
                C[i, j, k] = int(T[i][j][k])
    return C


def outer_basis(C):
    names, B = [], []
    A = np.zeros((8, 8, 8), dtype=np.int64); A[0, 0, 0] = 1
    B1 = np.zeros_like(A); B2 = np.zeros_like(A); B3 = np.zeros_like(A)
    for j in range(1, 8):
        B1[0, j, j] = 1; B2[j, 0, j] = 1; B3[j, j, 0] = 1
    Phi = np.zeros_like(A)
    Phi[1:, 1:, 1:] = C[1:, 1:, 1:]
    for n, t in (("A", A), ("B1", B1), ("B2", B2), ("B3", B3), ("Phi", Phi)):
        names.append(n); B.append(t)
    return names, B


def inner_basis(C):
    six = list(range(2, 8))
    delta = np.zeros((8, 8), dtype=np.int64)
    omega = np.zeros((8, 8), dtype=np.int64)
    for a in six:
        delta[a, a] = 1
        for b in six:
            omega[a, b] = C[1, a, b]
    names, B = [], []
    for s in (0, 1):
        for t in (0, 1):
            for u in (0, 1):
                T = np.zeros((8, 8, 8), dtype=np.int64); T[s, t, u] = 1
                names.append(f"p{s}{t}{u}"); B.append(T)
    for s in (0, 1):
        for pos in range(3):
            for fn, F in (("delta", delta), ("omega", omega)):
                T = np.zeros((8, 8, 8), dtype=np.int64)
                for a in six:
                    for b in six:
                        if F[a, b]:
                            idx = [a, b]; idx.insert(pos, s)
                            T[tuple(idx)] = F[a, b]
                names.append(f"e{s}@{pos}x{fn}"); B.append(T)
    Re = np.zeros((8, 8, 8), dtype=np.int64)
    Re[2:, 2:, 2:] = C[2:, 2:, 2:]
    Psi = np.zeros((8, 8, 8), dtype=np.int64)
    for a in six:
        for b in six:
            for c in six:
                Psi[a, b, c] = sum(C[a, b, d] * omega[d, c] for d in six)
    names += ["Re", "Psi"]; B += [Re, Psi]
    return names, B


def tri3(a, b, c):
    return np.einsum("ipq,qjr,rpk->ijk", a, b, c)


def expand(R, basis):
    """台が重ならない ±1 の基底で R を展開する。残りが 0 でなければ例外。"""
    coef = []
    rest = R.copy()
    for Bm in basis:
        idx = tuple(np.argwhere(Bm != 0)[0])
        c = Fraction(int(R[idx]), int(Bm[idx]))
        coef.append(c)
        rest = rest - Bm * c.numerator // c.denominator if c.denominator == 1 else None
        if rest is None:
            raise ValueError("non-integer coefficient")
    if np.any(rest != 0):
        raise ValueError("residual outside the basis")
    return [int(c) for c in coef]


def build_tables(basis):
    n = len(basis)
    tab = []
    for a in range(n):
        for b in range(n):
            ab = np.einsum("ipq,qjr->ipjr", basis[a], basis[b])
            for c in range(n):
                R = np.einsum("ipjr,rpk->ijk", ab, basis[c])
                if not R.any():
                    continue
                for d, v in enumerate(expand(R, basis)):
                    if v:
                        tab.append((a, b, c, d, v))
    return tab


def check_disjoint_and_independent(basis):
    sup = np.zeros((8, 8, 8), dtype=np.int64)
    for Bm in basis:
        sup += (Bm != 0)
    return int(sup.max()) <= 1


def load_exact(path):
    vals = {}
    fmt = None
    with open(path) as f:
        for ln in f:
            s = ln.split()
            if not s:
                continue
            if s[0] == "FORMAT":
                fmt = s[1]; continue
            if fmt != "BIGEXP_HEX":
                continue
            neg = s[3].startswith("-")
            body, _, ex = s[3].lstrip("-").partition("@")
            ex = int(ex) if ex else 0
            ip, _, fp = body.partition(".")
            num = int((ip or "0") + fp, 16)
            v = mp.mpf(num) * mp.power(16, ex - len(fp)) * mp.power(2, int(s[4]))
            vals[(int(s[0]), int(s[1]), int(s[2]))] = -v if neg else v
    return vals


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    C = table()
    on, U = outer_basis(C)
    inn, V = inner_basis(C)
    res = {"outer_basis": on, "inner_basis": inn,
           "outer_disjoint": check_disjoint_and_independent(U), "inner_disjoint": check_disjoint_and_independent(V)}
    Ot = build_tables(U)
    It = build_tables(V)
    res["outer_table_nonzeros"] = len(Ot)
    res["inner_table_nonzeros"] = len(It)
    print(res, flush=True)
    iPsi = inn.index("Psi")
    iB1, iB3 = on.index("B1"), on.index("B3")

    # 初期値：積表 C = A + B1 + B2 − B3 + Φ（外側）、内側も同じ式を V で書く。種は A ⊗ p010 × 1/10000。
    Cout = expand(C, U)
    Cin = expand(C, V)
    x = {}
    for a, ca in enumerate(Cout):
        for al, cal in enumerate(Cin):
            if ca and cal:
                x[(a, al)] = mp.mpf(ca * cal)
    seed_key = (on.index("A"), inn.index("p010"))
    x[seed_key] = x.get(seed_key, mp.mpf(0)) + mp.mpf(1) / 10000
    res["initial_outer_coeffs"] = dict(zip(on, Cout))
    res["initial_inner_coeffs"] = {n: c for n, c in zip(inn, Cin) if c}

    # 代表のマス（係数を状態から読むため）
    def rep(Bm):
        return tuple(int(v) for v in np.argwhere(Bm != 0)[0])
    reps = {}
    for a in range(len(U)):
        ra = rep(U[a]); va = int(U[a][ra])
        for al in range(len(V)):
            rv = rep(V[al]); vv = int(V[al][rv])
            cell = tuple(8 * ra[t] + rv[t] for t in range(3))
            reps[(a, al)] = (cell, va * vv)

    def normalize(d):
        m = max(abs(v) for v in d.values()) if d else mp.mpf(1)
        return {k: v / m for k, v in d.items()}, m

    def step(xn):
        """戻り値：新しい係数と、Ψ の方向の項を Ψ 因子の数で分けたもの。"""
        y = {}
        parts = {(d, k): [mp.mpf(0)] * 4 for d in (iB1, iB3) for k in (0,)}
        for (a, b, c, d, vo) in Ot:
            for (al, be, ga, de, vi) in It:
                xa = xn.get((a, al)); xb = xn.get((b, be)); xc = xn.get((c, ga))
                if xa is None or xb is None or xc is None:
                    continue
                term = xa * xb * xc * (vo * vi)
                key = (d, de)
                y[key] = y.get(key, mp.mpf(0)) + term
                if de == iPsi and d in (iB1, iB3):
                    npsi = (al == iPsi) + (be == iPsi) + (ga == iPsi)
                    parts[(d, 0)][npsi] += term
        return y, parts

    x, _ = normalize(x)
    series = []
    saved = {}
    for tau in range(0, STEPS + 1):
        saved[tau] = x
        if tau == STEPS:
            break
        y, parts = step(x)
        xn, m = normalize(y)
        psi_old = x.get((iB1, iPsi), mp.mpf(0))
        psi_new = xn.get((iB1, iPsi), mp.mpf(0))
        p = parts[(iB1, 0)]
        series.append({
            "tau": tau + 1,
            "psi_B1": mp.nstr(psi_new, 12), "psi_B3": mp.nstr(xn.get((iB3, iPsi), mp.mpf(0)), 12),
            "log2_abs_psi": float(mp.log(abs(psi_new), 2)) if psi_new != 0 else None,
            "norm_factor_log2": float(mp.log(m, 2)),
            "src0_log2": float(mp.log(abs(p[0]) / m, 2)) if p[0] != 0 else None,
            "lin1_log2": float(mp.log(abs(p[1]) / m, 2)) if p[1] != 0 else None,
            "quad2_log2": float(mp.log(abs(p[2]) / m, 2)) if p[2] != 0 else None,
            "cub3_log2": float(mp.log(abs(p[3]) / m, 2)) if p[3] != 0 else None,
            "lin_multiplier": (mp.nstr(p[1] / m / psi_old, 10) if psi_old != 0 else None),
            "src_sign": (1 if p[0] > 0 else -1) if p[0] != 0 else 0,
            "lin_sign": (1 if p[1] > 0 else -1) if p[1] != 0 else 0,
        })
        x = xn

    # 確かめ：保存済みの状態との比較
    val_rows = []
    for tau in (0, 1, 2, 10, 36, 45, 50, 60, 70, 75, 100, 150):
        f = STATES / f"state_tau_{tau:06d}.tri2"
        if not f.exists() or tau not in saved:
            continue
        st = load_exact(f)
        coeffs = {k: st.get(cell, mp.mpf(0)) / sgn for k, (cell, sgn) in reps.items()}
        cn, _ = normalize({k: v for k, v in coeffs.items() if v != 0})
        xr = saved[tau]
        worst = mp.mpf(0)
        keys = set(cn) | set(xr)
        for k in keys:
            worst = max(worst, abs(cn.get(k, 0) - xr.get(k, 0)))
        # 状態のうち基底で表せない部分（全成分を基底から再構成して比べる）
        recon_err = mp.mpf(0)
        top = max(abs(v) for v in st.values())
        for (a, al), c in coeffs.items():
            pass
        psi_saved = cn.get((iB1, iPsi), mp.mpf(0))
        val_rows.append({"tau": tau, "max_abs_coeff_diff_log2": float(mp.log(worst, 2)) if worst > 0 else -9999,
                         "psi_saved": mp.nstr(psi_saved, 12), "psi_reduced": mp.nstr(xr.get((iB1, iPsi), mp.mpf(0)), 12)})
        print("validate", val_rows[-1], flush=True)
    res["validation"] = val_rows

    # 背景の主な係数
    bg_keys = sorted({k for t in (0, 10, 36, 50, 100, 150) for k, v in saved[t].items() if abs(v) > mp.mpf(2) ** -30})
    bg = []
    for tau in range(0, STEPS + 1):
        bg.append({"tau": tau, **{f"{on[a]}|{inn[al]}": mp.nstr(saved[tau].get((a, al), mp.mpf(0)), 8)
                                  for (a, al) in bg_keys}})
    with open(OUT / "background_series.tsv", "w") as f:
        hdr = list(bg[0].keys())
        f.write("\t".join(hdr) + "\n")
        for r in bg:
            f.write("\t".join(str(r[h]) for h in hdr) + "\n")
    with open(OUT / "psi_series.tsv", "w") as f:
        hdr = list(series[0].keys())
        f.write("\t".join(hdr) + "\n")
        for r in series:
            f.write("\t".join(str(r[h]) for h in hdr) + "\n")
    with open(OUT / "validation.tsv", "w") as f:
        hdr = list(val_rows[0].keys())
        f.write("\t".join(hdr) + "\n")
        for r in val_rows:
            f.write("\t".join(str(r[h]) for h in hdr) + "\n")
    res["psi_series_head"] = series[:5]
    (OUT / "summary.json").write_text(json.dumps(res, indent=1, ensure_ascii=False, default=str), encoding="utf-8")
    for r in series:
        if r["tau"] in (1, 2, 3, 5, 10, 20, 30, 34, 35, 36, 37, 38, 40, 45, 50, 60, 70, 80, 100, 120, 150):
            print(r, flush=True)


def detail():
    """縮めた写像を回し直し、選んだ歩で (1) 外側の型ごと・内側の型ごとの係数の最大、(2) Ψ の方向の源（Ψ 因子 0 個の項）を
    寄与の大きい順に、どの 3 つの係数の積から来たかで並べる。出力：runs/reduced_map_n64_psi_20261208/detail.json"""
    C = table()
    on, U = outer_basis(C)
    inn, V = inner_basis(C)
    Ot = build_tables(U)
    It = build_tables(V)
    iPsi = inn.index("Psi"); iB1 = on.index("B1")
    Cout = expand(C, U); Cin = expand(C, V)
    x = {(a, al): mp.mpf(ca * cal) for a, ca in enumerate(Cout) for al, cal in enumerate(Cin) if ca and cal}
    key0 = (on.index("A"), inn.index("p010"))
    x[key0] = x.get(key0, mp.mpf(0)) + mp.mpf(1) / 10000
    m0 = max(abs(v) for v in x.values()); x = {k: v / m0 for k, v in x.items()}
    pick = {1, 2, 3, 10, 20, 30, 33, 34, 35, 36, 37, 40, 45, 50, 60, 80, 100, 150}
    out = {}
    for tau in range(0, 151):
        if tau in pick:
            grp_out = {}
            grp_in = {}
            for (a, al), v in x.items():
                lv = float(mp.log(abs(v), 2)) if v != 0 else -1e9
                grp_out[on[a]] = max(grp_out.get(on[a], -1e9), lv)
                grp_in[inn[al]] = max(grp_in.get(inn[al], -1e9), lv)
            out.setdefault(tau, {}).update({"outer_max_log2": {k: round(v, 1) for k, v in grp_out.items()},
                                            "inner_max_log2": {k: round(v, 1) for k, v in grp_in.items()}})
        y = {}
        src = {}
        for (a, b, c, d, vo) in Ot:
            for (al, be, ga, de, vi) in It:
                xa = x.get((a, al)); xb = x.get((b, be)); xc = x.get((c, ga))
                if xa is None or xb is None or xc is None:
                    continue
                t = xa * xb * xc * (vo * vi)
                y[(d, de)] = y.get((d, de), mp.mpf(0)) + t
                if tau + 1 in pick and d == iB1 and de == iPsi and iPsi not in (al, be, ga):
                    lab = f"{on[a]}|{inn[al]} * {on[b]}|{inn[be]} * {on[c]}|{inn[ga]}"
                    src[lab] = src.get(lab, mp.mpf(0)) + t
        m = max(abs(v) for v in y.values())
        x = {k: v / m for k, v in y.items()}
        if tau + 1 in pick and src:
            tot = sum(src.values())
            top = sorted(src.items(), key=lambda kv: -abs(kv[1]))[:8]
            out.setdefault(tau + 1, {})["psi_source_total_log2"] = round(float(mp.log(abs(tot) / m, 2)), 2) if tot != 0 else None
            out[tau + 1]["psi_source_top"] = [(lab, round(float(mp.log(abs(v) / m, 2)), 2), 1 if v > 0 else -1) for lab, v in top]
    for tau in sorted(out):
        print(tau, json.dumps(out[tau], ensure_ascii=False)[:1400], flush=True)
    (OUT / "detail.json").write_text(json.dumps(out, indent=1, ensure_ascii=False), encoding="utf-8")


def phase_mismatch():
    """Ψ の源の主項は (B1|e_s@1·δ)(Φ|Re)(Φ|e_s@1·ω) − (B1|e_s@1·ω)(Φ|Re)(Φ|e_s@1·δ) の形（s = 0, 1）。
    そこで外側の B1 と Φ のそれぞれで、内側の「中の脚が e_s」の δ と ω の係数を複素数 δ + iω とみて、
    2 つの組の位相のずれ D_s = x[B1,δ]·x[Φ,ω] − x[B1,ω]·x[Φ,δ]（2×2 の行列式、外積）を毎歩出し、Ψ と並べる。
    出力：runs/reduced_map_n64_psi_20261208/phase_mismatch.tsv"""
    C = table()
    on, U = outer_basis(C)
    inn, V = inner_basis(C)
    Ot = build_tables(U); It = build_tables(V)
    iPsi = inn.index("Psi"); iB1 = on.index("B1"); iPhi = on.index("Phi"); iRe = inn.index("Re")
    Cout = expand(C, U); Cin = expand(C, V)
    x = {(a, al): mp.mpf(ca * cal) for a, ca in enumerate(Cout) for al, cal in enumerate(Cin) if ca and cal}
    k0 = (on.index("A"), inn.index("p010"))
    x[k0] = x.get(k0, mp.mpf(0)) + mp.mpf(1) / 10000
    m0 = max(abs(v) for v in x.values()); x = {k: v / m0 for k, v in x.items()}
    rows = []
    for tau in range(0, 151):
        r = {"tau": tau}
        for sidx in (0, 1):
            dl = inn.index(f"e{sidx}@1xdelta"); om = inn.index(f"e{sidx}@1xomega")
            bd, bo = x.get((iB1, dl), 0), x.get((iB1, om), 0)
            pd, po = x.get((iPhi, dl), 0), x.get((iPhi, om), 0)
            D = bd * po - bo * pd
            r[f"D{sidx}_log2"] = round(float(mp.log(abs(D), 2)), 3) if D != 0 else None
            r[f"phase_B1_e{sidx}"] = round(float(mp.atan2(bo, bd)), 12) if (bd or bo) else None
            r[f"phase_Phi_e{sidx}"] = round(float(mp.atan2(po, pd)), 12) if (pd or po) else None
        ps = x.get((iB1, iPsi), 0)
        r["psi_log2"] = round(float(mp.log(abs(ps), 2)), 3) if ps != 0 else None
        r["PhiRe_log2"] = round(float(mp.log(abs(x.get((iPhi, iRe), 0)), 2)), 3) if x.get((iPhi, iRe), 0) else None
        rows.append(r)
        y = {}
        for (a, b, c, d, vo) in Ot:
            for (al, be, ga, de, vi) in It:
                xa = x.get((a, al)); xb = x.get((b, be)); xc = x.get((c, ga))
                if xa is None or xb is None or xc is None:
                    continue
                y[(d, de)] = y.get((d, de), mp.mpf(0)) + xa * xb * xc * (vo * vi)
        m = max(abs(v) for v in y.values())
        x = {k: v / m for k, v in y.items()}
    with open(OUT / "phase_mismatch.tsv", "w") as f:
        hdr = list(rows[0].keys())
        f.write("\t".join(hdr) + "\n")
        for r in rows:
            f.write("\t".join(str(r[h]) for h in hdr) + "\n")
    for r in rows:
        if r["tau"] in (0, 2, 3, 10, 20, 30, 33, 34, 35, 36, 37, 40, 45, 50, 60, 80, 100, 120, 150):
            print(r, flush=True)


def long_run(steps: int, prec: int):
    """縮めた写像を長く回し（steps 歩、prec ビット）、位相の差・D_s・Ψ と、Ψ の源を s = 0（中の脚 e0 の δ・ω を含む項）と
    s = 1（e1）に分けた値を毎歩出す。2 つの精度で回して、値が精度によらないこと（丸めの偽像でないこと）を確かめるため。
    出力：runs/reduced_map_n64_psi_20261208/long_series_p{prec}.tsv"""
    mp.mp.prec = prec
    C = table()
    on, U = outer_basis(C)
    inn, V = inner_basis(C)
    Ot = build_tables(U); It = build_tables(V)
    comb = [((a, al), (b, be), (c, ga), (d, de), vo * vi) for (a, b, c, d, vo) in Ot for (al, be, ga, de, vi) in It]
    iPsi = inn.index("Psi"); iB1 = on.index("B1"); iPhi = on.index("Phi")
    mid = {0: (inn.index("e0@1xdelta"), inn.index("e0@1xomega")), 1: (inn.index("e1@1xdelta"), inn.index("e1@1xomega"))}
    Cout = expand(C, U); Cin = expand(C, V)
    x = {(a, al): mp.mpf(ca * cal) for a, ca in enumerate(Cout) for al, cal in enumerate(Cin) if ca and cal}
    k0 = (on.index("A"), inn.index("p010"))
    x[k0] = x.get(k0, mp.mpf(0)) + mp.mpf(1) / 10000
    m0 = max(abs(v) for v in x.values()); x = {k: v / m0 for k, v in x.items()}
    psi_key = (iB1, iPsi)

    def lg(v):
        return round(float(mp.log(abs(v), 2)), 4) if v != 0 else None

    rows = []
    for tau in range(0, steps + 1):
        r = {"tau": tau}
        for sidx, (dl, om) in mid.items():
            bd, bo = x.get((iB1, dl), mp.mpf(0)), x.get((iB1, om), mp.mpf(0))
            pd, po = x.get((iPhi, dl), mp.mpf(0)), x.get((iPhi, om), mp.mpf(0))
            r[f"D{sidx}_log2"] = lg(bd * po - bo * pd)
            dphi = mp.atan2(bo * pd - bd * po, bd * pd + bo * po)   # B1 の位相 − Φ の位相
            r[f"dphase{sidx}"] = mp.nstr(dphi, 15)
            r[f"dphase{sidx}_log2"] = lg(dphi)
        r["psi_log2"] = lg(x.get(psi_key, mp.mpf(0)))
        r["psi_sign"] = (1 if x.get(psi_key, 0) > 0 else -1) if x.get(psi_key, 0) != 0 else 0
        y = {}
        src = {0: mp.mpf(0), 1: mp.mpf(0), "other": mp.mpf(0)}
        for ka, kb, kc, kd, v in comb:
            xa = x.get(ka); xb = x.get(kb); xc = x.get(kc)
            if xa is None or xb is None or xc is None:
                continue
            t = xa * xb * xc * v
            y[kd] = y.get(kd, mp.mpf(0)) + t
            if kd == psi_key and iPsi not in (ka[1], kb[1], kc[1]):
                ins = {ka[1], kb[1], kc[1]}
                if ins & set(mid[0]):
                    src[0] += t
                elif ins & set(mid[1]):
                    src[1] += t
                else:
                    src["other"] += t
        m = max(abs(v) for v in y.values())
        r["src_s0_log2"] = lg(src[0] / m)
        r["src_s1_log2"] = lg(src[1] / m)
        r["src_other_log2"] = lg(src["other"] / m)
        r["src_s0_over_s1"] = mp.nstr(src[0] / src[1], 15) if src[1] != 0 else None
        r["norm_log2"] = round(float(mp.log(m, 2)), 6)
        rows.append(r)
        if tau % 5000 == 0 and tau > 0:
            print("progress", prec, tau, r["dphase0_log2"], r["psi_log2"], flush=True)
        x = {k: v / m for k, v in y.items()}
    fname = f"long_series_p{prec}.tsv" if steps == 3000 else f"long_series_p{prec}_s{steps}.tsv"
    with open(OUT / fname, "w") as f:
        hdr = list(rows[0].keys())
        f.write("\t".join(hdr) + "\n")
        for r in rows:
            f.write("\t".join(str(r[h]) for h in hdr) + "\n")
    for r in rows:
        if r["tau"] in (50, 100, 150, 200, 300, 500, 750, 1000, 1500, 2000, 3000, 5000, 7500, 10000, 15000, 20000,
                        30000, 40000, 50000, 60000, 70000, 80000, 90000, 100000) or r["tau"] == steps:
            print(prec, {k: r[k] for k in ("tau", "dphase0_log2", "dphase1_log2", "D0_log2", "D1_log2", "psi_log2",
                                            "src_s0_log2", "src_s1_log2", "src_other_log2", "src_s0_over_s1")}, flush=True)


def compare_precisions(fa: str, fb: str, label: str):
    """長い走行の 2 つの精度の出力（long_series_*.tsv）を比べ、(1) 位相の差 dphase0 が相対 1e-6 を超えて食い違う最初の歩、
    (2) 50 歩ごとの相対差の log2、(3) 食い違いの前後の値、(4) 共通の歩での Ψ と源の比、を出す。
    出力：runs/reduced_map_n64_psi_20261208/compare_{label}.json"""
    import csv
    import math

    def rd(f):
        with open(OUT / f) as h:
            return {int(r["tau"]): r for r in csv.DictReader(h, delimiter="\t")}
    a = rd(fa); b = rd(fb)
    common = sorted(set(a) & set(b))
    first = None
    rel = {}
    for t in common:
        x, y = float(a[t]["dphase0"]), float(b[t]["dphase0"])
        d = abs(x - y) / abs(y) if y != 0 else 0.0
        if t % 50 == 0:
            rel[t] = round(math.log2(d), 2) if d > 0 else None
        if first is None and d > 1e-6:
            first = t
    around = {}
    if first is not None:
        for t in (first - 50, first - 10, first, first + 10, first + 50, first + 200):
            if t in a and t in b:
                around[t] = {"dphase0_a": a[t]["dphase0"], "dphase0_b": b[t]["dphase0"],
                             "norm_log2_a": a[t]["norm_log2"], "norm_log2_b": b[t]["norm_log2"]}
    pick = {t: {"psi_log2": (a[t]["psi_log2"], b[t]["psi_log2"]),
                "src_s0_over_s1": (a[t]["src_s0_over_s1"], b[t]["src_s0_over_s1"]),
                "dphase0_log2": (a[t]["dphase0_log2"], b[t]["dphase0_log2"])}
            for t in common if t in (100, 500, 1000, 2000, 3000, 5000, 10000, 20000)}
    res = {"files": [fa, fb], "common_steps": len(common), "first_tau_dphase0_rel_diff_gt_1e-6": first,
           "rel_diff_log2_every_50": rel, "around_first": around, "selected": pick}
    (OUT / f"compare_{label}.json").write_text(json.dumps(res, indent=1, ensure_ascii=False), encoding="utf-8")
    print(json.dumps({k: res[k] for k in ("common_steps", "first_tau_dphase0_rel_diff_gt_1e-6")}), flush=True)
    for t, v in around.items():
        print("  around", t, v, flush=True)
    for t, v in pick.items():
        print("  ", t, v, flush=True)


if __name__ == "__main__":
    if sys.argv[1:2] == ["compare"]:
        compare_precisions(sys.argv[2], sys.argv[3], sys.argv[4])
    elif sys.argv[1:2] == ["long"]:
        long_run(int(sys.argv[2]), int(sys.argv[3]))
    elif sys.argv[1:] == ["phase"]:
        phase_mismatch()
    elif sys.argv[1:] == ["detail"]:
        detail()
    else:
        main()
