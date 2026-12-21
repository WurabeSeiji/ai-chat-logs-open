#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""実験 3（2026-12-21）：54 次元の結晶 U* と、笹倉の 2005 年の解の形（群の生成子を表現の上に置く）の照合

笹倉 hep-th/0511154 の式 (22)(23) は、添字の集合を「表現 R の添字」と「群 G の生成子の添字」に分け、
    C_{i B C} = k (J_i)_{BC}   （i は G の側、B, C は R の側。それ以外は 0）
という形の解を置いた。笹倉 hep-th/0506192 の運動方程式 (4.8) C - g D = 0（D は三角形の縮約）は、Tri(C) = lam C と同じ
形である。

木原『引き込みが要求する対称性』[K1] の 54 次元の結晶 U* は、添字の集合を su(5) の随伴（24）と、5 ⊕ 5bar を実にした
10 次元の表現の 3 つの複製（30）に分ける。実験 11 の基底では
    U0 = -3 B_f + 5 (B_11 + B_22 + B_33)
で、B_f は su(5) の構造定数のブロック、B_cc は複製 c の上の生成子のブロック -R10(g_a) を全反対称化したものである。

このプログラムは、[K1] の実験 11 のプログラムの整数の基底をそのまま使い（import する）、整数・有理数の厳密計算で次を確かめる。
乱数・浮動小数点・規格化は使わない。固有ベクトルかどうかの判定は、コーシー＝シュワルツの等号
⟨Tri(C), C⟩^2 = ⟨Tri(C), Tri(C)⟩⟨C, C⟩（重みつきの内積、整数）で行う。この判定は割り算を使わない。

  [1] B_cc の成分のうち (随伴, 複製 c, 複製 c) の部分が、笹倉の形 (23) の k (J_i)_{BC} そのもの（J_i = -R10(g_i)）であること。
  [2] 笹倉の形 (23) をそのまま（全反対称化せず、1 つの複製、構造定数のブロックなし）置いたテンソル C_S は、
      Tri の固有ベクトルか（Tri(C_S) = lam C_S か）。
  [3] 全反対称化した生成子のブロックだけ（sum_c B_cc、x = 0）は Tri の固有ベクトルか。
  [4] 構造定数のブロックだけ（B_f）は Tri の固有ベクトルか。
  [5] 平面 x B_f + y sum_c B_cc の上で Tri(T) = lam T となる (x : y) を全て求める（射影的に、有理数の上で厳密に）。
  [6] U* がどの成分をもつか：構造定数のブロック、生成子のブロックとその添字の置換、それ以外が 0 であること。
出力：results/<このファイル名>.txt
"""
import hashlib, os, pathlib, sys, time
import numpy as np
import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
K1DIR = HERE.parent / "三次元正方配列の積と自己無撞着_20261127"
sys.path.insert(0, str(K1DIR))
import hexagon_exp11_54d_crystal_su5_invariant_subspace_tangent_operator_in_exact_rational_arithmetic_multipliers_33over16_times_8_and_minus_21over8_20261221 as e11

OUT = HERE / "results" / (pathlib.Path(__file__).stem + ".txt")
LOG = []


def say(s=""):
    if __name__ == "__main__":
        print(s, flush=True)
    LOG.append(s)


def is_eigen(T):
    """Tri(T) = lam T か。重みつき内積の整数でコーシー＝シュワルツの等号を判定する。lam を有理数で返す。"""
    TT = e11.tri_w(T)                                   # = 120^3 Tri'(T)
    a = e11.inner_w(TT, T)
    b = e11.inner_w(TT, TT)
    c = e11.inner_w(T, T)
    eig = (a * a == b * c)
    lam = sp.Rational(a, c) / 120 ** 3 if c else None   # lam = <Tri T, T>/<T, T>（固有ベクトルのときだけ意味をもつ）
    return eig, lam, sp.Rational(a * a, b * c) if b * c else None


t0 = time.time()
say("実験 3：54 次元の結晶 U* と、笹倉の 2005 年の解の形 (hep-th/0511154 式 (23)) の照合")
say(f"python {sys.version.split()[0]}, numpy {np.__version__}, sympy {sp.__version__}")
say(f"使う基底：{K1DIR.name}/{e11.__name__}.py（[K1] の実験 11）")
say("=" * 78)

Bf = e11.base_f_int()
Bcc = [e11.base_cd_int(c, c, False) for c in range(3)]
U0 = -3 * Bf + 5 * (Bcc[0] + Bcc[1] + Bcc[2])

# [1] 生成子のブロック
blk0 = e11.blk(0)
ok = True
for a in range(24):
    ok = ok and np.array_equal(Bcc[0][a, blk0, blk0], -2 * e11.R2[a])   # antisym6 で 2 倍（(a,B,C) と (a,C,B)→ R2 は反対称）
say("[1] B_11 の (随伴 a, 複製 1, 複製 1) の成分 = -2 x 2 R10(g'_a)（= 笹倉の形 (23) の k (J_a)_BC、J_a = -R10(g_a)）: " + str(ok))
nz_other = 0
for (s1, s2, s3) in [(slice(0, 24), slice(0, 24), slice(0, 24)), (slice(0, 24), slice(0, 24), blk0), (blk0, blk0, blk0)]:
    nz_other += int(np.count_nonzero(Bcc[0][s1, s2, s3]))
say(f"    B_11 の (随伴,随伴,随伴)・(随伴,随伴,複製)・(複製,複製,複製) の成分の非ゼロの数: {nz_other}")

# [2] 笹倉の形 (23) をそのまま
CS = np.zeros((54, 54, 54), dtype=np.int64)
for a in range(24):
    CS[a, blk0, blk0] = -e11.R2[a]
TT = e11.tri_w(CS)
say(f"[2] 笹倉の形 (23) そのもの（全反対称化なし、複製 1 つ、構造定数なし）: Tri(C_S) の非ゼロ成分の数 = {int(np.count_nonzero(TT))}"
    f"（C_S の非ゼロ成分の数 = {int(np.count_nonzero(CS))}）")
say("    → Tri(C_S) = 0（Tri の核、lam = 0）。Tri_ijk = C_ipq C_qjr C_rpk では、C_ipq の 3 番目の添字 q が次の C_qjr の 1 番目に入る。"
    "形 (23) では 1 番目は G の側、3 番目は R の側にしか値をもたないので、輪がつながらない。")

# [3] 生成子のブロックだけ（全反対称化、3 つの複製）
Y = Bcc[0] + Bcc[1] + Bcc[2]
eig, lam, cos2 = is_eigen(Y)
say(f"[3] 全反対称化した生成子のブロックだけ（sum_c B_cc）: Tri の固有ベクトル = {eig}, cos^2 = {cos2}")
eig, lam, cos2 = is_eigen(Bcc[0])
say(f"    複製 1 つだけ（B_11）: Tri の固有ベクトル = {eig}, cos^2 = {cos2}")

# [4] 構造定数のブロックだけ
eig, lam, cos2 = is_eigen(Bf)
say(f"[4] 構造定数のブロックだけ（B_f）: Tri の固有ベクトル = {eig}, lam = {lam}")

# [5] 平面 x B_f + y sum B_cc の上の固定点
x, y = sp.symbols("x y")
# Tri は 3 次なので、Tri(x Bf + y Y) = sum x^i y^(3-i) M_i。M_i を整数で作り、基底 (Bf, Y) の座標で表す。
mix = {
    (3, 0): e11.tri_w(Bf),
    (0, 3): e11.tri_w(Y),
    (2, 1): e11.sandwich_w(Y, Bf, Bf) + e11.sandwich_w(Bf, Y, Bf) + e11.sandwich_w(Bf, Bf, Y),
    (1, 2): e11.sandwich_w(Bf, Y, Y) + e11.sandwich_w(Y, Bf, Y) + e11.sandwich_w(Y, Y, Bf),
}
G = sp.Matrix([[e11.inner_w(Bf, Bf), e11.inner_w(Bf, Y)], [e11.inner_w(Y, Bf), e11.inner_w(Y, Y)]])
say(f"[5] 平面 x B_f + y sum B_cc。内積の行列（120^3 倍、整数） = {G.tolist()}")
cx, cy = 0, 0
resid_max = 0
for (i, j), M in mix.items():
    rhs = sp.Matrix([e11.inner_w(M, Bf), e11.inner_w(M, Y)])
    c = G.LUsolve(rhs)                                     # 平面の上の座標（有理数）
    den = sp.ilcm(*[sp.fraction(v)[1] for v in c])
    lhs = e11.obj(M) * int(den)
    rt = int(c[0] * den) * e11.obj(Bf) + int(c[1] * den) * e11.obj(Y)
    resid_max = max(resid_max, int(np.abs(lhs - rt).max()))
    cx += c[0] * x ** i * y ** j
    cy += c[1] * x ** i * y ** j
say(f"    Tri(x B_f + y Y) は平面の中にある（平面の外の残差の最大 = {resid_max}、厳密な整数）")
cx, cy = sp.factor(cx / 120 ** 3), sp.factor(cy / 120 ** 3)
say(f"    Tri の B_f 成分 = {cx}")
say(f"    Tri の Y 成分   = {cy}")
cond = sp.factor(sp.expand(cx * y - cy * x))               # 比例の条件（2×2 の行列式）
say(f"    固定点の条件 x * (Y 成分) - y * (B_f 成分) = 0 : {sp.factor(-cond)} = 0")
roots = []
for fac, _ in sp.factor_list(cond)[1]:
    if fac.free_symbols == {x}:
        roots.append((0, 1, "x = 0（固定点でない場合は cond に x が出る）"))
    elif fac.free_symbols == {y}:
        roots.append((1, 0, ""))
    else:
        for r in sp.Poly(fac.subs(y, 1), x).real_roots():
            roots.append((r, 1, ""))
for xr, yr, _ in roots:
    T = None
    lamv = sp.simplify(cx.subs({x: xr, y: yr}) / xr) if xr != 0 else sp.simplify(cy.subs({x: xr, y: yr}) / yr)
    say(f"    固定点 (x : y) = ({xr} : {yr}), lam = {lamv}")

# [6] U* の成分の内訳
say("[6] U0 = -3 B_f + 5 sum B_cc の成分の内訳（非ゼロの数）")
A = slice(0, 24)
parts = {"(随伴,随伴,随伴)": U0[A, A, A]}
for c in range(3):
    b = e11.blk(c)
    parts[f"(随伴,複製{c+1},複製{c+1}) とその置換"] = np.concatenate([U0[A, b, b].ravel(), U0[b, A, b].ravel(), U0[b, b, A].ravel()])
total = int(np.count_nonzero(U0))
listed = sum(int(np.count_nonzero(v)) for v in parts.values())
for k, v in parts.items():
    say(f"    {k}: {int(np.count_nonzero(v))}")
say(f"    U0 の非ゼロ成分の総数 = {total}、上の内訳の合計 = {listed}（一致すれば、ほかの成分は全て 0）")
eig, lam, cos2 = is_eigen(U0)
say(f"    U0 は Tri の固有ベクトル = {eig}, lam（重みつき、実験 11 の lambda0 と同じ規約） = {lam}")

sha = hashlib.sha256(pathlib.Path(__file__).read_bytes()).hexdigest()
say("")
say("program sha256: " + sha)
say("imported exp11 sha256: " + hashlib.sha256(pathlib.Path(e11.__file__).read_bytes()).hexdigest())
say(time.strftime("run at %Y-%m-%d %H:%M:%S") + f", {time.time() - t0:.1f} s")
if __name__ == "__main__":                 # 作図のプログラムから読み込まれたときは、結果のファイルを書き換えない
    OUT.parent.mkdir(exist_ok=True)
    OUT.write_text("\n".join(LOG) + "\n", encoding="utf-8")
