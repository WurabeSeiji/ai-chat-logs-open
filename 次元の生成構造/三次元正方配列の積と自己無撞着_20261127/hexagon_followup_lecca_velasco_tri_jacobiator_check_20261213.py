#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Hexagon 調査メモ（2026-12-13）の確認と検算（乱数なし・完全決定論）

対象：Lecca・Velasco「Algebra-Valued Yang-Mills-Type Theories: Polynomial Obstructions and Holonomy
Reductions」（hexagon:2611.00413v2、PDF の sha256 は出力に記録）の G2 の箇所と、三角形ループ積
Tri(T)_{ijk} = Σ_{p,q,r} T_{ipq} T_{qjr} T_{rpk} の関係。

A. 論文の規約そのまま（p.23 の「standard Fano-plane convention」）で、整数の厳密計算：
   A1. 印刷された ∗φ0 が、印刷された φ0 のホッジ双対（向き e1…e7）に一致するか。
   A2. p.22 の恒等式 φ_{eab} φ_{ecd} = δ_{ac}δ_{bd} − δ_{ad}δ_{bc} − (∗φ)_{abcd} の 4 形式の項の符号。
   A3. p.21 の恒等式 φ_{abc} (∗φ)_{bcde} = 4 φ_{ade} の符号。
   A4. ‖φ‖² と Tri(φ)。メモの分け方（δδ の項と ∗φ の項）での各項。
   A5. 八元数の虚部で Jac(x,y,z) = 6 Assoc(x,y,z)（p.9、[x,y] = xy − yx）と、結合子と ∗φ の関係。
   A6. 既存スクリプトの φ（ケーリー＝ディクソン表の虚部、cmp_ops_g2_phi_spectrum_v0.g2_phi）でも同じか。

B. 一般の恒等式（完全反対称な f について、導出はこのファイルの下の注）：
       Tri(f) = −(1/2) K·f + (1/2) C(f)
       K_{ir} = f_{ipq} f_{rpq}、 (K·f)_{ijk} = K_{ir} f_{rjk}、
       J_{abcd} = f_{abe} f_{ecd} + f_{bce} f_{ead} + f_{cae} f_{ebd}（ヤコビエーターの成分）、
       C(f)_{ijk} = f_{ipq} J_{qjpk}
   を su(2)、φ、su(5)、54 次元結晶（フィボナッチ族 (N,k) = (5,3)）で確かめる。

C. 54 次元結晶 U*（hexagon_exp6_54d_kappa_v0.build_54、‖U‖ = 1）：
   グラムが平坦（K = I/54）なら、Tri(U) = λU は C(U) = (2λ + 1/54) U と同じ。λ = 1/162 なら 5/162。
   C(U) が U に比例するか、比例定数、ヤコビエーターの大きさを計算する。
   あわせて、同じ作り方の族 T(x) = x f_{su(5)} + T_{su(5)∧3(5+5bar)} を x の数点で調べる。

注（B の導出）：f_{ipq} J_{qjpk} の 3 項は
   f_{ipq} f_{qjr} f_{rpk} = Tri(f)_{ijk}、
   f_{ipq} f_{jpr} f_{rqk} = Tri(f)_{ijk}（p と q を入れ替え、反対称性を 2 回使う）、
   f_{ipq} f_{pqr} f_{rjk} = K_{ir} f_{rjk}。
   よって C = 2 Tri + K·f。
"""
import hashlib
import itertools
import json
import sys
import time
from fractions import Fraction
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT_TXT = HERE / "results" / "hexagon_followup_lecca_velasco_tri_jacobiator_check_20261213.txt"
OUT_JSON = HERE / "results" / "hexagon_followup_lecca_velasco_tri_jacobiator_check_20261213.json"

_lines = []
RES = {}


def log(s=""):
    print(s, flush=True)
    _lines.append(str(s))


def perm_sign(p):
    p = list(p)
    s = 1
    for i in range(len(p)):
        while p[i] != i:
            j = p[i]
            p[i], p[j] = p[j], p[i]
            s = -s
    return s


def form_from_terms(terms, deg, n=7, dtype=np.int64):
    """terms: [(符号, (1 始まりの添字...))]。完全反対称な成分の配列を返す。"""
    T = np.zeros((n,) * deg, dtype=dtype)
    for sgn, idx in terms:
        idx0 = [i - 1 for i in idx]
        for p in itertools.permutations(range(deg)):
            T[tuple(idx0[k] for k in p)] = sgn * perm_sign(p)
    return T


def hodge_3_to_4(phi):
    """(∗φ)_{abcd} = (1/3!) ε_{abcdefg} φ_{efg}、向きは e1∧…∧e7。"""
    n = 7
    psi = np.zeros((n,) * 4, dtype=phi.dtype)
    for abcd in itertools.permutations(range(n), 4):
        rest = [i for i in range(n) if i not in abcd]
        acc = 0
        for efg in itertools.permutations(rest):
            acc += perm_sign(list(abcd) + list(efg)) * phi[efg]
        psi[abcd] = acc // 6 if np.issubdtype(phi.dtype, np.integer) else acc / 6
    return psi


def tri(T):
    return np.einsum("ipq,qjr,rpk->ijk", T, T, T, optimize=True)


def gram(T):
    return np.einsum("ipq,rpq->ir", T, T, optimize=True)


def jacobiator(f):
    A = np.einsum("abe,ecd->abcd", f, f, optimize=True)
    return A + A.transpose(2, 0, 1, 3) + A.transpose(1, 2, 0, 3)


def c_term(f, J):
    return np.einsum("ipq,qjpk->ijk", f, J, optimize=True)


def ratio_and_residual(X, U):
    """X ≈ c U の c と、‖X − cU‖/‖U‖。"""
    c = float(np.sum(X * U) / np.sum(U * U))
    return c, float(np.linalg.norm(X - c * U) / np.linalg.norm(U))


def check_general_identity(name, f):
    f = np.asarray(f, dtype=np.float64)
    T3 = tri(f)
    K = gram(f)
    Kf = np.einsum("ir,rjk->ijk", K, f, optimize=True)
    J = jacobiator(f)
    C = c_term(f, J)
    err = float(np.max(np.abs(T3 - (-0.5 * Kf + 0.5 * C))))
    scale = float(np.max(np.abs(T3))) or 1.0
    lam, lam_res = ratio_and_residual(T3, f)
    lie, lie_res = ratio_and_residual(-0.5 * Kf, f)
    jac, jac_res = ratio_and_residual(0.5 * C, f)
    kd = np.diag(K)
    kflat = float(np.max(np.abs(K - np.mean(kd) * np.eye(K.shape[0]))))
    out = {
        "N": int(f.shape[0]), "norm2": float(np.sum(f * f)),
        "identity_max_abs_error": err, "identity_relative_error": err / scale,
        "jacobiator_norm": float(np.linalg.norm(J)),
        "tri_ratio": lam, "tri_residual": lam_res,
        "lie_term_ratio": lie, "lie_term_residual": lie_res,
        "jacobiator_term_ratio": jac, "jacobiator_term_residual": jac_res,
        "gram_mean_diag": float(np.mean(kd)), "gram_flatness_max_abs_error": kflat,
    }
    log(f"  [{name}] N={out['N']}  ‖f‖²={out['norm2']:.12g}")
    log(f"     恒等式 Tri = −K·f/2 + C/2 の誤差：最大 {err:.3e}（相対 {err / scale:.3e}）")
    log(f"     ヤコビエーター ‖J‖ = {out['jacobiator_norm']:.12g}")
    log(f"     Tri(f) ≈ {lam:+.12f} f（残差 {lam_res:.2e}）")
    log(f"     リー項 −K·f/2 ≈ {lie:+.12f} f（残差 {lie_res:.2e}）")
    log(f"     ヤコビエーター項 C/2 ≈ {jac:+.12f} f（残差 {jac_res:.2e}）")
    log(f"     グラム K：対角の平均 {out['gram_mean_diag']:.12g}、平坦からのずれ 最大 {kflat:.2e}")
    return out


def frac(x, maxden=2000):
    return str(Fraction(x).limit_denominator(maxden))


def part_a(pdf_sha):
    log("=" * 96)
    log("A. 論文の規約そのままでの厳密計算（整数）")
    log("=" * 96)
    log(f"  PDF sha256: {pdf_sha}")
    # p.23: φ0 = e123 + e145 + e167 + e246 − e257 − e347 − e356
    phi = form_from_terms([(+1, (1, 2, 3)), (+1, (1, 4, 5)), (+1, (1, 6, 7)), (+1, (2, 4, 6)),
                           (-1, (2, 5, 7)), (-1, (3, 4, 7)), (-1, (3, 5, 6))], 3)
    # p.23: ∗φ0 = e4567 + e2367 + e2345 + e1357 − e1346 − e1256 − e1247
    psi_printed = form_from_terms([(+1, (4, 5, 6, 7)), (+1, (2, 3, 6, 7)), (+1, (2, 3, 4, 5)), (+1, (1, 3, 5, 7)),
                                   (-1, (1, 3, 4, 6)), (-1, (1, 2, 5, 6)), (-1, (1, 2, 4, 7))], 4)
    psi_hodge = hodge_3_to_4(phi)
    a1 = bool(np.array_equal(psi_hodge, psi_printed))
    a1m = bool(np.array_equal(psi_hodge, -psi_printed))
    log(f"  A1. 印刷された ∗φ0 = φ0 のホッジ双対（向き e1…e7）：{a1}（符号が逆なら {a1m}）")
    psi = psi_printed

    d = np.eye(7, dtype=np.int64)
    lhs = np.einsum("eab,ecd->abcd", phi, phi)
    dd = np.einsum("ac,bd->abcd", d, d) - np.einsum("ad,bc->abcd", d, d)
    a2_minus = bool(np.array_equal(lhs, dd - psi))
    a2_plus = bool(np.array_equal(lhs, dd + psi))
    log(f"  A2. φ_eab φ_ecd = δδ − δδ − (∗φ)_abcd（印刷どおり）：{a2_minus}")
    log(f"      φ_eab φ_ecd = δδ − δδ + (∗φ)_abcd（符号が逆）  ：{a2_plus}")

    con = np.einsum("abc,bcde->ade", phi, psi)
    a3_plus = bool(np.array_equal(con, 4 * phi))
    a3_minus = bool(np.array_equal(con, -4 * phi))
    log(f"  A3. φ_abc (∗φ)_bcde = +4 φ_ade（印刷どおり）：{a3_plus}")
    log(f"      φ_abc (∗φ)_bcde = −4 φ_ade（符号が逆）  ：{a3_minus}")

    norm2 = int(np.sum(phi * phi))
    T3 = tri(phi)
    a4 = bool(np.array_equal(T3, 3 * phi))
    log(f"  A4. ‖φ‖² = {norm2}、Tri(φ) = 3φ：{a4}")
    # メモの分け方：φ_{qjr} φ_{rpk} = δ_{qp}δ_{jk} − δ_{qk}δ_{jp} + s (∗φ)_{qjpk}、s は A2 で決まった符号
    s = -1 if a2_minus else (+1 if a2_plus else 0)
    t1 = np.einsum("ipq,qp,jk->ijk", phi, d, d)
    t2 = -np.einsum("ipq,qk,jp->ijk", phi, d, d)
    t3 = s * np.einsum("ipq,qjpk->ijk", phi, psi)
    log(f"      メモの分け方（A2 で成り立った符号 s = {s:+d} を使用）")
    log(f"        δ_qp δ_jk の項 = 0：{bool(not t1.any())}")
    log(f"        −δ_qk δ_jp の項 = −φ：{bool(np.array_equal(t2, -phi))}")
    log(f"        s (∗φ) の項 = +4φ：{bool(np.array_equal(t3, 4 * phi))}")
    log(f"        3 項の和 = Tri(φ)：{bool(np.array_equal(t1 + t2 + t3, T3))}")
    log(f"      正規化 U = φ/√{norm2}：Tri(U) = (3/{norm2}) U = {Fraction(3, norm2)} U")

    # A5. 八元数：e_a e_b = −δ_ab e_0 + φ_abc e_c（a,b,c = 1..7）
    M = np.zeros((8, 8, 8), dtype=np.int64)   # M[x,y,z]：e_x e_y の e_z 成分
    for x in range(8):
        M[0, x, x] = 1
        M[x, 0, x] = 1
    for a in range(7):
        M[a + 1, a + 1, 0] = -1
        for b in range(7):
            for c in range(7):
                if phi[a, b, c]:
                    M[a + 1, b + 1, c + 1] = phi[a, b, c]
    assoc = np.einsum("xyu,uzw->xyzw", M, M) - np.einsum("yzu,xuw->xyzw", M, M)    # (xy)z − x(yz)
    comm = M - M.transpose(1, 0, 2)                                                   # [x,y] = xy − yx
    jac = (np.einsum("xyu,uzw->xyzw", comm, comm) + np.einsum("yzu,uxw->xyzw", comm, comm)
           + np.einsum("zxu,uyw->xyzw", comm, comm))
    im = slice(1, 8)
    a5 = bool(np.array_equal(jac[im, im, im, :], 6 * assoc[im, im, im, :]))
    log(f"  A5. Im(O) で Jac(x,y,z) = 6 Assoc(x,y,z)（[x,y] = xy − yx）：{a5}")
    as_im = assoc[im, im, im, im]
    a5b_p = bool(np.array_equal(as_im, 2 * psi))
    a5b_m = bool(np.array_equal(as_im, -2 * psi))
    log(f"      Assoc(e_a,e_b,e_c) の e_d 成分 = +2 (∗φ)_abcd：{a5b_p}、= −2 (∗φ)_abcd：{a5b_m}"
        f"（実部の成分は全て 0：{bool(not assoc[im, im, im, 0].any())}）")
    nucleus_unit = bool(not assoc[0].any() and not assoc[:, 0].any() and not assoc[:, :, 0].any())
    log(f"      単位元を含む結合子は全て 0：{nucleus_unit}")

    # A6. 既存スクリプトの φ
    sys.path.insert(0, str(HERE))
    from cmp_ops_g2_phi_spectrum_v0 import g2_phi
    phi_repo = np.rint(g2_phi()).astype(np.int64)
    same = bool(np.array_equal(phi_repo, phi))
    T3r = tri(phi_repo)
    psi_r = hodge_3_to_4(phi_repo)
    lhs_r = np.einsum("eab,ecd->abcd", phi_repo, phi_repo)
    log(f"  A6. 既存の φ（ケーリー＝ディクソン表）：論文の φ0 と成分が同じ = {same}、‖φ‖² = {int(np.sum(phi_repo ** 2))}、"
        f"Tri(φ) = 3φ：{bool(np.array_equal(T3r, 3 * phi_repo))}")
    log(f"      自分のホッジ双対 ψ に対して φφ = δδ − δδ + ψ：{bool(np.array_equal(lhs_r, dd + psi_r))}、"
        f"− ψ：{bool(np.array_equal(lhs_r, dd - psi_r))}")

    RES["A"] = {
        "pdf_sha256": pdf_sha,
        "A1_printed_psi_equals_hodge_dual": a1, "A1_equals_minus_hodge_dual": a1m,
        "A2_identity_with_minus_psi_as_printed": a2_minus, "A2_identity_with_plus_psi": a2_plus,
        "A3_contraction_plus4_as_printed": a3_plus, "A3_contraction_minus4": a3_minus,
        "A4_norm2": norm2, "A4_tri_phi_equals_3phi": a4, "A4_lambda_normalised": str(Fraction(3, norm2)),
        "A4_memo_split": {"sign_s_used": s, "term_dd1_zero": bool(not t1.any()),
                          "term_dd2_minus_phi": bool(np.array_equal(t2, -phi)),
                          "term_psi_plus4phi": bool(np.array_equal(t3, 4 * phi))},
        "A5_jac_equals_6_assoc": a5, "A5_assoc_equals_plus2psi": a5b_p, "A5_assoc_equals_minus2psi": a5b_m,
        "A6_repo_phi_same_components": same, "A6_repo_tri_equals_3phi": bool(np.array_equal(T3r, 3 * phi_repo)),
    }
    return phi


def part_b_c(phi):
    import hexagon_exp6_54d_kappa_v0 as m
    from cmp_ops_common_v0 import su2_f

    log()
    log("=" * 96)
    log("B. 一般の恒等式 Tri(f) = −(1/2) K·f + (1/2) C(f) の確認")
    log("=" * 96)
    RES["B"] = {}
    RES["B"]["su2"] = check_general_identity("su(2)：f = ε", su2_f())
    RES["B"]["phi"] = check_general_identity("G2 の 3 形式 φ（論文の規約）", phi)
    U = m.build_54()
    f5 = U[:24, :24, :24]
    RES["B"]["su5"] = check_general_identity("su(5)：54 次元結晶の su(5) ブロックだけ", f5)
    RES["B"]["U54"] = check_general_identity("54 次元結晶 U*（‖U‖ = 1）", U)

    log()
    log("=" * 96)
    log("C. 54 次元結晶：結晶条件とヤコビエーター項")
    log("=" * 96)
    b = RES["B"]["U54"]
    lam = b["tri_ratio"]
    cm = float(np.max(np.abs(tri(U) - m.tri(U))))
    log(f"  このファイルの Tri と hexagon_exp6_54d_kappa_v0.tri の差：最大 {cm:.2e}")
    log(f"  λ = {lam:+.15f}（1/162 = {1 / 162:+.15f}、差 {abs(lam - 1 / 162):.2e}）")
    log(f"  グラム K = I/54 からのずれ：最大 {float(np.max(np.abs(gram(U) - np.eye(54) / 54))):.2e}")
    c_ratio = 2 * b["jacobiator_term_ratio"]
    log(f"  C(U) ≈ {c_ratio:+.15f} U（残差 {b['jacobiator_term_residual'] * 2:.2e}）")
    log(f"     予想 2λ + 1/54 = 5/162 = {5 / 162:+.15f}、差 {abs(c_ratio - 5 / 162):.2e}")
    log(f"  リー項 −K·U/2 ≈ {b['lie_term_ratio']:+.15f} U（−1/108 = {-1 / 108:+.15f}）")
    log(f"  ヤコビエーター項 C/2 ≈ {b['jacobiator_term_ratio']:+.15f} U（5/324 = {5 / 324:+.15f}）")
    # ヤコビエーターがどのブロックにあるか
    J = jacobiator(U)
    H = np.zeros(54, bool)
    H[:24] = True
    V = ~H
    tot = float(np.sum(J * J))
    sect = {}
    for nh in range(5):
        acc = 0.0
        for pat in itertools.product([True, False], repeat=4):
            if sum(pat) != nh:
                continue
            ix = np.ix_(*[H if p else V for p in pat])
            acc += float(np.sum(J[ix] ** 2))
        sect[f"su5_legs_{nh}"] = acc / tot if tot else 0.0
    log(f"  ‖J‖² = {tot:.12g}。su(5) の脚の本数ごとの割合：" + ", ".join(f"{k[-1]} 本 {v:.6f}" for k, v in sect.items()))
    RES["C"] = {"lambda": lam, "C_ratio": c_ratio, "C_ratio_expected_5_over_162": 5 / 162,
                "tri_vs_exp6_tri_max_abs_diff": cm, "jacobiator_norm2": tot, "jacobiator_sector_share": sect}

    log()
    log("  同じ作り方の族 T(x) = x f_su(5) + T_{su(5)∧3(5+5bar)}（‖T‖ = 1 に正規化）")
    log("     x        ‖J‖        Tri の比        Tri の残差   C の比          C の残差     グラムの平坦からのずれ")
    fam = []
    for num, den in [(-1, 1), (-3, 5), (-1, 2), (0, 1), (1, 2), (3, 5), (1, 1)]:
        x = num / den
        T = m.build_54(x=x, y=1.0)
        T3 = tri(T)
        J = jacobiator(T)
        C = c_term(T, J)
        K = gram(T)
        tr, tres = ratio_and_residual(T3, T)
        cr, cres = ratio_and_residual(C, T)
        kf = float(np.max(np.abs(K - np.eye(54) / 54)))
        ident = float(np.max(np.abs(T3 - (-0.5 * np.einsum("ir,rjk->ijk", K, T) + 0.5 * C))))
        fam.append({"x": f"{num}/{den}", "jacobiator_norm": float(np.linalg.norm(J)), "tri_ratio": tr, "tri_residual": tres,
                    "C_ratio": cr, "C_residual": cres, "gram_flatness_max_abs_error": kf, "identity_max_abs_error": ident})
        log(f"     {num:+d}/{den}   {np.linalg.norm(J):.6e}  {tr:+.10f}  {tres:.2e}   {cr:+.10f}  {cres:.2e}   {kf:.2e}")
    RES["C"]["family_x_scan"] = fam


def main():
    t0 = time.time()
    pdf = sys.argv[1] if len(sys.argv) > 1 else None
    pdf_sha = hashlib.sha256(Path(pdf).read_bytes()).hexdigest() if pdf else "(PDF を引数で渡していない)"
    phi = part_a(pdf_sha)
    part_b_c(phi)
    log()
    log(f"Elapsed: {time.time() - t0:.1f} s")
    OUT_TXT.parent.mkdir(parents=True, exist_ok=True)
    OUT_TXT.write_text("\n".join(_lines) + "\n", encoding="utf-8")
    OUT_JSON.write_text(json.dumps(RES, ensure_ascii=False, indent=1) + "\n", encoding="utf-8")
    print(f"Saved -> {OUT_TXT.name}, {OUT_JSON.name}")


if __name__ == "__main__":
    main()
