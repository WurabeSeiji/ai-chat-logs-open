#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
候補 2：三角形ループ族 216 変種の行列サンドイッチ表示による完全分類と、
O を結晶として残す 10 変種（6 類）の同値・独立性の検証。

乱数なし（一般テンソル上の独立性チェックのみ決定論的テンソルを使用）。
"""
import itertools
from collections import Counter, defaultdict

import numpy as np

from cmp_ops_common_v0 import TRI_FAMILY_SPEC, cd_table, op_einsum, triangle_family
from cmp_ops_prepub_checks_v0 import canonical
from cmp_ops_steps123_v0 import crystal_period

OUT = "results/cmp_ops_216_sandwich_classification_v0.txt"
_lines = []


def log(s=""):
    print(s, flush=True)
    _lines.append(str(s))


def parse_spec(spec):
    lhs, out = spec.split("->")
    A, B, C = lhs.split(",")
    return A, B, C, out


def slice_info(fac, label_ch, row_ch, col_ch):
    """
    因子文字列 fac（長さ 3）に対し、label_ch の位置をラベル軸 s in {0,1,2} とする。
    残り 2 軸の昇順を (u, v) とした標準スライス (M^(s)_label)_{u,v} に対して、
    fac が (row_ch, col_ch) 成分なら trans=False、逆なら trans=True を返す。
    """
    s = fac.index(label_ch)
    rem = [ch for ch in fac if ch != label_ch]
    assert set(rem) == {row_ch, col_ch}, (fac, label_ch, row_ch, col_ch)
    trans = (rem[0] != row_ch)
    return s, trans


def sandwich_views(spec):
    """
    三角形ループ変種 A(i,z,x), B(j,x,y), C(k,y,z) -> ijk に対し、
    和のラベル p を z, x, y の 3 通りに取ったときの行列サンドイッチ表示を返す。
      p = z: out_label = j (axis 1), matrix (i, k) = Σ_p A(i,x) B(x,y) C(y,k)
      p = x: out_label = k (axis 2), matrix (j, i) = Σ_p B(j,y) C(y,z) A(z,i)
      p = y: out_label = i (axis 0), matrix (k, j) = Σ_p C(k,z) A(z,x) B(x,j)
    """
    A, B, C, out = parse_spec(spec)
    assert out == "ijk"
    views = {}
    # p = z: chain A(i,x) - B(x,y) - C(y,k), output slice is axis 1 (j), entry (i, k) [no transpose on output]
    sL, tL = slice_info(A, "z", "i", "x")
    sC, tC = slice_info(B, "j", "x", "y")
    sR, tR = slice_info(C, "z", "y", "k")
    views["z"] = {
        "out_axis": 1, "out_trans": False,
        "axes": (sL, sC, sR), "trans": (tL, tC, tR),
    }
    # p = x: chain B(j,y) - C(y,z) - A(z,i), output slice is axis 2 (k), entry (j, i) [transpose of (i, j)]
    sL, tL = slice_info(B, "x", "j", "y")
    sC, tC = slice_info(C, "k", "y", "z")
    sR, tR = slice_info(A, "x", "z", "i")
    views["x"] = {
        "out_axis": 2, "out_trans": True,
        "axes": (sL, sC, sR), "trans": (tL, tC, tR),
    }
    # p = y: chain C(k,z) - A(z,x) - B(x,j), output slice is axis 0 (i), entry (k, j) [transpose of (j, k)]
    sL, tL = slice_info(C, "y", "k", "z")
    sC, tC = slice_info(A, "i", "z", "x")
    sR, tR = slice_info(B, "y", "x", "j")
    views["y"] = {
        "out_axis": 0, "out_trans": True,
        "axes": (sL, sC, sR), "trans": (tL, tC, tR),
    }
    return views


def fmt_view(v):
    sL, sC, sR = v["axes"]
    tL, tC, tR = v["trans"]
    def f(s, t, lbl):
        return f"M^({s})_{lbl}" + ("^T" if t else "")
    lhs = f"Out^({v['out_axis']})" + ("^T" if v["out_trans"] else "")
    return f"{lhs} = Σ_p {f(sL, tL, 'p')} {f(sC, tC, 'l')} {f(sR, tR, 'p')}"


def act_z2_input_swap(spec):
    """入力 2 脚の入れ替え（軸 0 <-> 軸 1、反対代数 T_abc -> T_bac）。"""
    lhs, out = spec.split("->")
    strs = lhs.split(",") + [out]
    sigma = (1, 0, 2)
    strs = ["".join(s[sigma[p]] for p in range(3)) for s in strs]
    return canonical(",".join(strs[:3]) + "->" + strs[3])


def eval_view_exact(v, T):
    """サンドイッチ表示の検算（任意のテンソル T で einsum と一致するか）。"""
    N = T.shape[0]
    # M[s][p] = standard slice along axis s
    M = [
        [T[p, :, :] for p in range(N)],
        [T[:, p, :] for p in range(N)],
        [T[:, :, p] for p in range(N)],
    ]
    sL, sC, sR = v["axes"]
    tL, tC, tR = v["trans"]
    out = np.zeros_like(T)
    for l in range(N):
        Mc = M[sC][l].T if tC else M[sC][l]
        acc = np.zeros((N, N), dtype=T.dtype)
        for p in range(N):
            Ml = M[sL][p].T if tL else M[sL][p]
            Mr = M[sR][p].T if tR else M[sR][p]
            acc += Ml @ Mc @ Mr
        if v["out_trans"]:
            acc = acc.T
        if v["out_axis"] == 0:
            out[l, :, :] = acc
        elif v["out_axis"] == 1:
            out[:, l, :] = acc
        else:
            out[:, :, l] = acc
    return out


def clifford_sandwich_formula(v, algebra_name, N):
    """
    合成代数 T（e_a e_b = Σ_c T_{abc} e_c）に対して、
      M^(0)_p = L_p^T   (L_0 = I, L_a^T = -L_a)
      M^(1)_p = R_p^T   (R_0 = I, R_a^T = -R_a)
      M^(2)_p = K_p     (K_p = L_p^T J = J R_p, J = diag(1,-1,...,-1))
    を満たすか検算し、v の出力が (a*M_0, b*M_a) 型に閉じるか確認する。
    """
    T = cd_table(N)
    out = eval_view_exact(v, T)
    # 比較対象: T と実単位反転版 T_flip（軸 0,1,2 のそれぞれで 0 番スライスの符号を反転）
    # さらに各軸の符号反転（J の作用）も見る
    return out, T


def main():
    fam = sorted({canonical(s) for s in triangle_family()})
    assert len(fam) == 216

    # 1. 全 216 変種で 3 通りのサンドイッチ表示が einsum と恒等一致することを確認
    # 決定論的テストテンソル（N=4）
    idx = np.arange(64, dtype=np.float64).reshape(4, 4, 4)
    T_det = np.sin(idx + 0.37) + 0.3 * np.cos(2.1 * idx - 0.5)
    max_err = 0.0
    all_views = {}
    for s in fam:
        vs = sandwich_views(s)
        all_views[s] = vs
        ref = op_einsum(s)(T_det)
        for p_key, v in vs.items():
            err = float(np.linalg.norm(eval_view_exact(v, T_det) - ref))
            if err > max_err:
                max_err = err
    log("=" * 96)
    log("1. Verification of 3 sandwich representations on all 216 triangle-loop variants")
    log("=" * 96)
    log(f"   max Frobenius error over 216 x 3 = 648 views on deterministic 4x4x4 tensor: {max_err:.3e}")

    # 2. Hurwitz パターン（速報 B の再現）
    tables = [(nm, cd_table(N)) for nm, N in [("R", 1), ("C", 2), ("H", 4), ("O", 8), ("S", 16)]]
    pats = {}
    for s in fam:
        op = op_einsum(s)
        pats[s] = " ".join(
            f"{nm}:" + {"1": "X1", "2": "X2", "~": "~"}.get(crystal_period(op, T)[0], "0")
            for nm, T in tables
        )

    log("\n" + "=" * 96)
    log("2. Hurwitz pattern distribution across 216 variants (reproduction of Rapid B)")
    log("=" * 96)
    for pat, cnt in Counter(pats.values()).most_common():
        log(f"   {cnt:3d}  {pat}")

    o_keep = sorted(s for s in fam if ("O:X1" in pats[s] or "O:X2" in pats[s]))
    assert len(o_keep) == 10
    tri = canonical(TRI_FAMILY_SPEC)

    # 3. 10 変種の詳細と Z2（入力 2 脚交換）6 類
    log("\n" + "=" * 96)
    log("3. The 10 variants keeping O as a crystal (and their 3 sandwich views)")
    log("=" * 96)
    z2_seen = set()
    z2_classes = []
    for s in o_keep:
        if s in z2_seen:
            continue
        s2 = act_z2_input_swap(s)
        cls = sorted({s, s2})
        z2_seen.update(cls)
        z2_classes.append(cls)

    log(f"   Number of Z2 (input-swap) classes among O-keeping variants: {len(z2_classes)}")
    T_O = cd_table(8)
    for ci, cls in enumerate(z2_classes, 1):
        log(f"\n   [Class {ci}] size={len(cls)}, pattern={pats[cls[0]]}")
        for s in cls:
            tag = "  <-- Tri" if s == tri else ""
            out_O = op_einsum(s)(T_O)
            out_O2 = op_einsum(s)(out_O)
            # 1 ステップ後の符号パターン（実単位の符号など）を調べる
            ratio_nz = out_O[T_O != 0] / T_O[T_O != 0]
            uniq_r = sorted({round(float(x), 6) for x in ratio_nz})
            zero_leak = float(np.max(np.abs(out_O[T_O == 0])))
            log(f"     {s}{tag}")
            log(f"       O -> 1-step ratios on supp(T_O): {uniq_r}, max leak outside supp: {zero_leak:.1e}")
            for pk in ("z", "x", "y"):
                v = all_views[s][pk]
                same_ax = (v["axes"][0] == v["axes"][1] == v["axes"][2] == v["out_axis"])
                same_3 = (v["axes"][0] == v["axes"][1] == v["axes"][2])
                mark = "  [PURE SAME-AXIS]" if same_ax else ("  [3-SAME]" if same_3 else "")
                log(f"       p={pk}: {fmt_view(v)}{mark}")

    # 4. サンドイッチ型による 216 変種の構造分類
    log("\n" + "=" * 96)
    log("4. Structural classification of all 216 variants by sandwich axes & transposes")
    log("=" * 96)

    # 判定条件 A: ある p について 3 因子とも同じ軸かつ出力軸とも一致（pure same-axis sandwich）
    #   sL == sC == sR == out_axis
    # ここで軸ごとの詳細を見る：
    #   p=z -> out_axis=1 (R_p), p=y -> out_axis=0 (L_p), p=x -> out_axis=2 (K_p)
    pure_same_axis = []
    pure_by_axis = defaultdict(list)
    for s in fam:
        hits = []
        for pk in ("z", "x", "y"):
            v = all_views[s][pk]
            if v["axes"][0] == v["axes"][1] == v["axes"][2] == v["out_axis"]:
                hits.append((pk, v["out_axis"], v["trans"], v["out_trans"]))
                pure_by_axis[v["out_axis"]].append((s, pk, v["trans"], v["out_trans"]))
        if hits:
            pure_same_axis.append((s, hits))

    log(f"   Variants having >=1 pure same-axis sandwich (sL=sC=sR=out_axis): {len(pure_same_axis)}")
    for ax in (0, 1, 2):
        items = pure_by_axis[ax]
        log(f"\n   --- Pure same-axis on axis {ax} (count={len(items)}) ---")
        for s, pk, tr, out_tr in items:
            tstr = "".join("T" if b else "N" for b in tr)
            ostr = "T" if out_tr else "N"
            ok_o = "O-CRYSTAL" if s in o_keep else "no"
            log(f"     {s:18s}  p={pk}  trans={tstr}  out={ostr}  [{ok_o:9s}]  {pats[s]}")

    # 判定条件 B: 合成代数での J-展開（K_p = L_p^T J = J R_p）まで含めた
    # 「厳密に Clifford サンドイッチになる」変種を全 216 個から抽出する。
    # 具体的には：
    #   合成代数の 3 スライスは、J = diag(1, -1, ..., -1) を使って
    #     M^(0)_p = L_p^T   (L_0 = I, L_a^T = -L_a)
    #     M^(1)_p = R_p^T   (R_0 = I, R_a^T = -R_a)
    #     M^(2)_p = L_p^T J = J R_p  (対称性: M^(2)_p^T = J L_p = R_p^T J)
    #   したがって任意のビュー (sL,tL), (sC,tC), (sR,tR) は L_p または R_p と J の積になる。
    #   ここで「左因子と右因子が同じ Clifford 族（両方 L か両方 R）であり、
    #   中央因子も同じ Clifford 族で、かつ内側の J がキャンセルして
    #   (J の有無) * Σ_p C_p^(±) C_l^(±) C_p^(±) * (J の有無) になるか」を自動判定する！

    def as_clifford_tokens(s, t, lbl):
        """
        各スライスを L 族または R 族で表したトークン列（複数通り可）を返す。
        トークンは ('J',) または ('L', lbl, trans) または ('R', lbl, trans)。
        ここで L_0=I, L_a^T=-L_a（反可換 Clifford）、R_0=I, R_a^T=-R_a（反可換 Clifford）。
        関係式（T_{abc} = (L_a)_{cb} = (R_b)_{ca}）：
          M^(0)_p = (T_{pab})_{a,b} = L_p^T  --> ('L', p, T)
          M^(0)_p^T = L_p                    --> ('L', p, N)
          M^(1)_p = (T_{apb})_{a,b} = R_p^T  --> ('R', p, T)
          M^(1)_p^T = R_p                    --> ('R', p, N)
          M^(2)_p = (T_{abp})_{a,b}:
            e_a e_b = Σ_p T_{abp} e_p.
            <e_a e_b, e_p> = <e_b, conj(e_a) e_p> = (J L_a^T)_{...}? 数値で検算済みだがここで厳密確認！
        """
        pass

    # まず M^(0), M^(1), M^(2) と L, R, J の正確な恒等式を O (N=8) と H (N=4) で検算する
    log("\n" + "=" * 96)
    log("5. Exact identities relating M^(0), M^(1), M^(2) via J = diag(1, -1, ..., -1) on H and O")
    log("=" * 96)
    for nm, N in [("H", 4), ("O", 8)]:
        T = cd_table(N)
        J = np.diag([1.0] + [-1.0] * (N - 1))
        M0 = [T[p, :, :] for p in range(N)]
        M1 = [T[:, p, :] for p in range(N)]
        M2 = [T[:, :, p] for p in range(N)]
        # L_p = M0[p].T, R_p = M1[p].T
        # 候補恒等式を全部チェック
        e_L = max(np.linalg.norm(M2[p] - J @ M0[p] @ J) for p in range(N))  # test
        # 正しくは: T_{abp}: <e_a e_b, e_p> = <e_b, \bar{e}_a e_p> = <e_a, e_p \bar{e}_b>
        # L_p e_a = e_p e_a = Σ_b T_{pab} e_b => (L_p)_{ba} = T_{pab} => M0[p] = L_p^T
        # R_p e_a = e_a e_p = Σ_b T_{apb} e_b => (R_p)_{ba} = T_{apb} => M1[p] = R_p^T
        # (M2[p])_{ab} = T_{abp} = <e_a e_b, e_p> = <e_a, e_p \bar{e}_b> = Σ_c J_{bb} T_{pbc}... wait:
        # \bar{e}_b = J_{bb} e_b, so e_p \bar{e}_b = J_{bb} Σ_a T_{pba} e_a => <e_a, e_p \bar{e}_b> = J_{bb} T_{pba} = (L_p J)_{ab}
        # また <e_a e_b, e_p> = <e_b, \bar{e}_a e_p> = J_{aa} T_{apb} = (J R_p^T)_{ab}
        err_M2_LJ = max(np.linalg.norm(M2[p] - (M0[p].T @ J)) for p in range(N))
        err_M2_JRT = max(np.linalg.norm(M2[p] - (J @ M1[p])) for p in range(N))
        err_M2T_JLT = max(np.linalg.norm(M2[p].T - (J @ M0[p])) for p in range(N))
        err_M2T_RJ = max(np.linalg.norm(M2[p].T - (M1[p].T @ J)) for p in range(N))
        # さらに R_p と L_p の関係（反自己同型 conj(xy) = conj(y)conj(x)）：
        # J L_p J = R_{\bar{p}} (p=0 なら R_0, p>=1 なら -R_p = R_p^T)
        err_JLJ = max(np.linalg.norm(J @ M0[p].T @ J - (M1[0].T if p == 0 else M1[p])) for p in range(N))
        log(f"   {nm} (N={N}):")
        log(f"     ||M^(2)_p - L_p J|| = {err_M2_LJ:.1e},  ||M^(2)_p - J R_p^T|| = {err_M2_JRT:.1e}")
        log(f"     ||M^(2)_p^T - J L_p^T|| = {err_M2T_JLT:.1e},  ||M^(2)_p^T - R_p J|| = {err_M2T_RJ:.1e}")
        log(f"     ||J L_p J - R_conj(p)|| = {err_JLJ:.1e}")

    # 6. 上の厳密恒等式を使って、全 216 変種 × 3 ビューを (L 族 or R 族) + J に簡約し、
    #    「中央に J が残らない純粋 Clifford サンドイッチになるか」を記号判定する！
    #    ルール：
    #      M^(0)_p   = L_p^T       |  M^(0)_p^T = L_p
    #      M^(1)_p   = R_p^T       |  M^(1)_p^T = R_p
    #      M^(2)_p   = L_p J       = J R_p^T
    #      M^(2)_p^T = J L_p^T     = R_p J
    #    さらに J C_p J = (C_conj(p)) で、
    #      C_0 = I, C_a^T = -C_a なので、J L_p J = R_p^(p==0? N : T) だが、
    #      同じ族（L のみ、または R のみ）で書くときに、
    #      3 因子積 X_p Y_l Z_p を J と同一族 C in {L, R} で書いたとき、
    #      X_p と Y_l の間、および Y_l と Z_p の間に J が 0 個（偶数個で消える）になるか？
    #      さらに、出力スライス Out^(out_axis)^{out_trans} が同じ形 (left_J) C_l^(out_t) (right_J) に一致するか？
    def expand_in_family(s, t, fam_name):
        """
        スライス (s, t) を指定族 fam_name in {'L', 'R'} で表せるか。
        表せるなら (left_J: bool, C_trans: bool, right_J: bool) を返す。無理なら None。
        """
        if fam_name == "L":
            if s == 0:
                return (False, not t, False)  # t=False -> M0 = L^T (C_trans=True); t=True -> L (False)
            if s == 2:
                if not t:
                    return (False, False, True)   # M2 = L J
                else:
                    return (True, True, False)    # M2^T = J L^T
            return None
        else:  # fam_name == 'R'
            if s == 1:
                return (False, not t, False)  # t=False -> M1 = R^T (True); t=True -> R (False)
            if s == 2:
                if not t:
                    return (True, True, False)    # M2 = J R^T
                else:
                    return (False, False, True)   # M2^T = R J
            return None

    def check_clifford_sandwich(v):
        """
        ビュー v が L 族または R 族の純粋 Clifford サンドイッチ（内側に J が残らず、
        かつ外側の J 配置と出力スライスの J 配置が一致する）かどうかを厳密判定する。
        注意：Clifford 関係 C_p^(t1) C_l^(t2) C_p^(t3) で Σ_p を取るとき、
          p=0: I * C_l^(t2) * I = C_l^(t2)
          p=a>=1: C_a^(t1) C_l^(t2) C_a^(t3)
            - t1 == t3 のとき: C_a^(t1) = ±C_a で符号が揃うので (+1)^2 = +1、つまり Σ_{a>=1} C_a C_l^(t2) C_a！
              * l=0: Σ_{a>=1} C_a^2 = -(n-1) I -> 合計 (2-n) I
              * l>=1: C_l^3 + Σ_{a!=l} (-C_l C_a^2) = -C_l + (n-2) C_l = (n-3) C_l -> 合計 (n-2) C_l^(t2)
              => 実単位だけ符号反転（周期 2、n=2 で 0！）
            - t1 != t3 のとき: C_a^(t1) C_l^(t2) C_a^(t3) = - C_a C_l^(t2) C_a！
              * l=0: 1 - (-(n-1)) = n I
              * l>=1: 1 - (n-3) = (4-n) C_l^(t2)
              => n=4 で (4 I, 0)、n=8 で (8 I, -4 C_a) -> 結晶にならない！
        さらに出力スライス Out^(out_axis)^{out_trans} との一致：
          もし (out_lJ, out_t, out_rJ) == (lJ_L, t_C, rJ_R) なら：
            l=0 -> (2-n) Out_0, l>=1 -> (n-2) Out_l （周期 2！ただし t_C == out_t のとき）
          もし t_C != out_t なら：
            C_0^T = C_0, C_a^T = -C_a なので、l>=1 にもマイナスが付く！
            よって l=0 -> (2-n) Out_0, l>=1 -> -(n-2) Out_l = (2-n) Out_l！
            なんと **全成分に同じ固有値 (2-n) が掛かる＝周期 1（不動点）** になる！！
        """
        sL, sC, sR = v["axes"]
        tL, tC, tR = v["trans"]
        results = []
        for fn in ("L", "R"):
            eL = expand_in_family(sL, tL, fn)
            eC = expand_in_family(sC, tC, fn)
            eR = expand_in_family(sR, tR, fn)
            eOut = expand_in_family(v["out_axis"], v["out_trans"], fn)
            if None in (eL, eC, eR, eOut):
                continue
            lJ1, ct1, rJ1 = eL
            lJ2, ct2, rJ2 = eC
            lJ3, ct3, rJ3 = eR
            olJ, oct_, orJ = eOut
            # 内側の J がキャンセルするか
            inner_ok = (rJ1 == lJ2) and (rJ2 == lJ3)
            # 外側の J が一致するか
            outer_ok = (lJ1 == olJ) and (rJ3 == orJ)
            # 左右の転置が一致するか（t1 == t3 なら ±(n-2) で Hurwitz 選別！）
            same_lr_trans = (ct1 == ct3)
            if inner_ok and outer_ok and same_lr_trans:
                period_pred = "X2" if (ct2 == oct_) else "X1"
                results.append((fn, period_pred, (eL, eC, eR, eOut)))
        return results

    log("\n" + "=" * 96)
    log("6. Exact algebraic theorem test: Clifford-sandwich (with J-cancellation) vs O-keeping 10 variants")
    log("=" * 96)
    cliff_hits = {}
    for s in fam:
        found = []
        for pk in ("z", "x", "y"):
            res = check_clifford_sandwich(all_views[s][pk])
            for item in res:
                found.append((pk,) + item)
        if found:
            cliff_hits[s] = found

    log(f"   Variants matching exact Clifford-sandwich condition (inner J cancel, outer J match, ctL==ctR): {len(cliff_hits)}")
    log(f"   Set equality with O-keeping 10 variants: {set(cliff_hits.keys()) == set(o_keep)}")
    missing = sorted(set(o_keep) - set(cliff_hits.keys()))
    extra = sorted(set(cliff_hits.keys()) - set(o_keep))
    log(f"   Missing from Clifford-sandwich: {missing}")
    log(f"   Extra in Clifford-sandwich:     {extra}")

    for s in sorted(set(o_keep) | set(cliff_hits.keys())):
        hits = cliff_hits.get(s, [])
        hstr = "; ".join(f"p={pk}, fam={fn}, pred={pr}" for pk, fn, pr, _ in hits)
        log(f"   {s:18s}  actual={pats[s]:26s}  match=[{hstr}]")

    # 7. 「本当に独立な類の数」（速報 B §7 課題 1）の決着
    #    10 変種に対して、一般テンソル上での演算子同値性を調べる：
    #    S3 の「入力への作用 sigma_in」と「出力への作用 sigma_out」の組 (sigma_in, sigma_out) で
    #    Op2(T) == perm_out(Op1(perm_in(T))) が成り立つか、また
    #    「同時脚置換 S3（sigma_in = sigma_out）」や「出力脚置換のみ（sigma_in = id）」を調べる。
    log("\n" + "=" * 96)
    log("7. Exact equivalence among the 10 O-keeping variants (resolving Rapid B §7 Open Problem 1)")
    log("=" * 96)
    # (a) 決定論的一般 4x4x4 テンソルでの出力ノルムと出力テンソルの比較
    outs_det = {s: op_einsum(s)(T_det) for s in o_keep}
    norms_det = {s: float(np.linalg.norm(outs_det[s])) for s in o_keep}
    log("   Output norms on deterministic general 4x4x4 tensor:")
    for s in o_keep:
        log(f"     {s:18s}  ||Op(T)|| = {norms_det[s]:.12f}  pat={pats[s]}")

    # (b) 任意の (sigma_in, sigma_out) in S3 x S3 で Op_b(T) == pi_out(Op_a(pi_in(T))) を判定
    S3 = list(itertools.permutations(range(3)))
    def perm_tensor(T, sg):
        return np.transpose(T, sg)

    # まず同時置換 (sigma_in == sigma_out) の軌道（すでに S3 軌道として知られているが、Z2 はその部分群）
    # さらに一般の (sigma_in, sigma_out) で T_det 上の同値グラフを作る
    pairs_out_only = []   # Op_b(T) = pi_out(Op_a(T))  (同じ入力 T に対し出力の軸を並べ替えただけ)
    pairs_general = []    # Op_b(T) = pi_out(Op_a(pi_in(T)))
    for s1 in o_keep:
        O1 = outs_det[s1]
        for s2 in o_keep:
            O2 = outs_det[s2]
            for so in S3:
                if np.linalg.norm(O2 - perm_tensor(O1, so)) < 1e-12:
                    if s1 != s2:
                        pairs_out_only.append((s1, s2, so))
            for si in S3:
                O1_in = op_einsum(s1)(perm_tensor(T_det, si))
                for so in S3:
                    if np.linalg.norm(O2 - perm_tensor(O1_in, so)) < 1e-12:
                        if s1 != s2:
                            pairs_general.append((s1, s2, si, so))

    # 連結成分（出力軸置換のみ：Op_b = pi_out o Op_a）
    def components_from_pairs(nodes, pairs):
        adj = {u: set() for u in nodes}
        for p in pairs:
            adj[p[0]].add(p[1])
            adj[p[1]].add(p[0])
        seen, comps = set(), []
        for u in nodes:
            if u in seen:
                continue
            stack, comp = [u], []
            while stack:
                x = stack.pop()
                if x in seen:
                    continue
                seen.add(x)
                comp.append(x)
                stack.extend(adj[x] - seen)
            comps.append(sorted(comp))
        return comps

    comps_out = components_from_pairs(o_keep, pairs_out_only)
    comps_gen = components_from_pairs(o_keep, pairs_general)
    log(f"\n   Equivalence classes under output-leg permutation alone (Op2 = pi_out o Op1): {len(comps_out)}")
    for ci, c in enumerate(comps_out, 1):
        log(f"     Out-class {ci} (size {len(c)}): {c}")

    log(f"\n   Equivalence classes under general S3 x S3 (Op2(T) = pi_out(Op1(pi_in(T)))): {len(comps_gen)}")
    for ci, c in enumerate(comps_gen, 1):
        log(f"     Gen-class {ci} (size {len(c)}): {c}")

    # 特に重要な関係：Tri と他の 9 変種との具体的な (si, so) の対応を表示
    log(f"\n   Explicit (sigma_in, sigma_out) mapping Tri ({tri}) to each of the 10 variants:")
    for s2 in o_keep:
        O2 = outs_det[s2]
        found = []
        for si in S3:
            O1_in = op_einsum(tri)(perm_tensor(T_det, si))
            for so in S3:
                if np.linalg.norm(O2 - perm_tensor(O1_in, so)) < 1e-12:
                    found.append((si, so))
        log(f"     -> {s2:18s} ({pats[s2]}): {found}")

    # 8. 念のため：10 変種すべてについて、O_8 結晶まわりの線形化スペクトル（2 ステップ写像 F^2）を比較！
    log("\n" + "=" * 96)
    log("8. Linearization spectrum of F^2 around O_8 for all 10 O-keeping variants")
    log("=" * 96)
    # O_8 は 8x8x8 = 512 次元なので 512x512 のヤコビアンを厳密方向微分で組むのは約 1 秒
    T0 = cd_table(8)
    T0 = T0 / np.linalg.norm(T0)
    for s in o_keep:
        op = op_einsum(s)
        def F2(U):
            U1 = op(U)
            U1 = U1 / np.linalg.norm(U1)
            U2 = op(U1)
            return U2 / np.linalg.norm(U2)
        eps = 1e-6
        Jmat = np.zeros((512, 512), dtype=np.float64)
        for idx_k in range(512):
            E = np.zeros(512, dtype=np.float64)
            E[idx_k] = eps
            d = E.reshape(8, 8, 8)
            Jmat[:, idx_k] = ((F2(T0 + d) - F2(T0 - d)) / (2 * eps)).ravel()
        evals = np.linalg.eigvals(Jmat)
        max_im = float(np.max(np.abs(evals.imag)))
        # 丸めて重複度集計
        rounded = Counter(round(float(x.real), 4) for x in evals)
        spec_str = ", ".join(f"{k}:{v}" for k, v in sorted(rounded.items(), reverse=True))
        log(f"   {s:18s}  max|Im|={max_im:.1e}  spec(F^2) = {{{spec_str}}}")

    with open(OUT, "w", encoding="utf-8") as f:
        f.write("\n".join(_lines) + "\n")
    log(f"\nSaved to {OUT}")


if __name__ == "__main__":
    main()
