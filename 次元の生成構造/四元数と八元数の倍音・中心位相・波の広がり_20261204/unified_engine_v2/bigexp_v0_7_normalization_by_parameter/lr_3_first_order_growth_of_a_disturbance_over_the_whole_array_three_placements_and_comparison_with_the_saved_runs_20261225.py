#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""その 3：配列全体での乱れの 1 次の計算。3 つの置き方（複素数版・四元数の左掛け・左に枠と右に位相）を同じ方法で調べ、保存済みの走行と突き合わせる。新しい走行はしない。2026-12-25
目的: 置いた形の中だけで 1 次の計算をすると、形の外へ出る乱れが見えない（四元数版が崩れたのは形の外へ出る乱れだった）。
     ここでは配列の全成分（N = 4 で 64、N = 8 で 512）を対象にし、定義どおりの Tri の微分から 1 歩の変換を作る。
     新しい置き方に使う前に、同じプログラムが (1) 複素数版の既知の値（RA の最大 2.532526）と (2) 今日崩れた HE・HS・HL の走行を再現するかを確かめる。
置き方と状態:
  C 複素数版    R0、RA（packed_lib。形の中の向き = 全体の大きさ、回転の段の角。packed_3 と同じ）
  L 四元数の左掛け  HT、HC、HE、HS、HL（quat_lib。板 = L(q_j)。形の中の向き = 板 4 枚の四元数の 16 成分）
  B 左に枠・右に位相  BT、BC、BE、BS、BL（lr_lib。板 = L(e_j) R(u_j)。形の中の向き = 位相 4 つの 16 成分）
  N = 4 は段だけ（C は配列 1 ⊗ 回転の段）。N = 8 は走行と同じ組み方：L と B は配列 1（最下位の桁）⊗ 四元数の段、C は配列 1 ⊗ 回転 ⊗ 全部 1。
状態の進め方: C は式（packed_3 の basis）。L と B は証明済みの式（Q′ = (2S − t) C Q、u_j′ = Σ_p s_pj u_p u_j u_p）を 2,048 ビットで進め、毎歩 2 のべきで割ったもの。
     毎歩その値から配列を作り直して倍精度に直すので、状態の誤差は積み重ならない。配列 1 は奇数歩で板が入れ替わる。
1 歩の変換（packed_3 と同じ）: 大きさ 1 の状態 T_t のまわりで K_t δ = [τ(δ, T, T) + τ(T, δ, T) + τ(T, T, δ)] / |Tri(T)|。状態の大きさに対する乱れの比が 1 歩でどう変わるかを表す。
形の中と外: L と B では、置いた形は配列の中の 16 次元の線形の部分空間 S_t で、Tri はこれを自分の中へ移す（証明済み）。K_t も S_t を S_{t+1} の中へ移す（毎歩、外へ出る成分の最大を測る）。
  形の外: Π_t = S_t に直交する成分への射影。G_t = Π_t K_{t-1} … K_0 Π_0 の特異値。最大の σ1(t) は「形の外へ出る乱れが、t 歩で、状態の大きさに対して最大何倍になるか」。
  形の中: K_t を S_t の中に限った 16×16（C は 1×1 か 2×2）の積の特異値。全体の大きさの向きは必ず 1 歩に 3 倍になる（3 次の式だから）。それ以外がどう育つかを見る。
  特異値は log2 で保存する（0 は -inf）。倍精度なので、σ1 の 2^-40 倍より小さい特異値は信用しない（表にはそのまま書く）。
  本数の列は 2 つ：σ1 の 2^-40 倍以上の本数（信用できる）と、1 より大きい本数（σ1 が 2^52 を超えると丸めで埋まり、信用できない。成分の数より多く出ることもある）。
  経過：最初の版のまとめは後者を印字していて「512 of 496」のような値が出た。まとめの印字を前者に替えた（表の列は両方残す）。厳密な本数は lr_4（整数の固有値）と b（多倍長）で数える。
        また c のまとめは「予測した形の外の成分が 2^-6 より小さい歩」を 1 次が使える範囲としていたが、複素数版では形の中の角が先に大きくなる（3 倍則）ので、
        範囲を「予測した乱れ全体が 2^-6 より小さい歩」に替えた。
        第 2 版のまとめは、形の中の σ2〜σ4 を、σ1 の 2^-40 倍より小さい歩でもそのまま印字していた（BE・BS で 35 歩目から 3 倍で育つように見えたが、σ1 = 3^t の 2^-53 倍の丸めだった）。
        第 3 版（これ）は、σ1 の 2^-40 倍より小さい値を「below resolution」と印字する。第 2 版のまとめとログは first_order/second_version_of_the_summaries_…/ に残した。最初の版のまとめとログは first_order/first_version_of_the_summaries_…/ に残した。表の数値は同じ。
モード:
  a n=4,8 [steps=240]            3 つの置き方の全状態。出力 growth_<状態>_n<N>.tsv、summary_a_*.txt
  b <状態> [steps=240]           N = 4 の多倍長（600 ビット）による確認。K は 3 次の式の恒等式 Df(T)e = [f(T + e) − f(T − e)] / 2 − f(e) で、定義どおりの和 packed_lib の tri から作る。
                                 形の外の G_t を多倍長で作り、30 歩ごとに特異値を a と比べる。出力 check_n4_<状態>_multiprecision.tsv
  c [steps=40]                   保存済みの走行（N = 8、乱れ c14、1,024 ビット）との突き合わせ。走行と同じ式で作った乱れ δ_0 を K で進めた予測 Π_t δ_t と、
                                 エンジンが保存した状態から取った実際の形の外の成分 Π_t T_t / |T_t| を、大きさ（log2）と向きの一致（内積 ÷ 大きさの積）で比べる。
                                 対象: RA（複素数版）、HE・HS・HL（四元数の左掛け）。出力 compare_<走行>.tsv、summary_c.txt
出力先: runs/left_frame_right_phase_20261225/first_order/
乱数は使わない。割り算は K の定義（|Tri(T)|）と読出しの中だけ。
"""
import importlib, sys
import mpmath as mp
import numpy as np
PK = importlib.import_module("packed_lib_product_states_of_2x2x2_levels_state_files_engine_and_readout_20261225"); P3 = importlib.import_module("packed_3_first_order_growth_of_a_small_disturbance_around_the_packed_states_with_rotating_levels_20261225")
QL = importlib.import_module("quat_lib_quaternion_level_plates_as_left_multiplication_states_and_the_step_of_four_plates_20261225"); LR = importlib.import_module("lr_lib_quaternion_level_left_frame_of_the_table_and_right_phase_of_each_plate_states_step_readouts_20261225")
OUT = LR.OUT / "first_order"; TXT = []; FAM = {"R0": "C", "RA": "C", **{k: "L" for k in QL.STATES}, **{k: "B" for k in LR.STATES}}; TRAJ = {}
lg = lambda x: "-inf" if x <= 0 else f"{np.log2(x):.9f}"


def say(s):
    TXT.append(s); print(s, flush=True)


def traj(name, steps):
    """L・B の状態を式で進めた列（2,048 ビット、毎歩 2 のべきで割る）。四元数 4 つのリストを 0 歩目から steps 歩目まで"""
    if (name, steps) not in TRAJ:
        mp.mp.prec = 2048; X = QL.plates(name, 2048) if FAM[name] == "L" else LR.phases(name, 2048); f = QL.step if FAM[name] == "L" else LR.step; R = [X]
        for _ in range(steps):
            X = f(X); m = max(abs(v) for q in X for v in q); k = int(mp.floor(mp.log(m, 2))); X = [[mp.ldexp(v, -k) for v in q] for q in X]; R.append(X)
        TRAJ[(name, steps)] = R
    return TRAJ[(name, steps)]


def level(fam, X):
    """四元数 4 つ → 4×4×4 の段（リストの入れ子 [i][j][k]。成分は X と同じ型）"""
    M = [QL.L(X[j]) if fam == "L" else LR.plate(j, X[j]) for j in range(4)]; return [[[M[j][i][k] for k in range(4)] for j in range(4)] for i in range(4)]


def tangent_levels(fam):
    """形の中の向き 16 個（板 j の四元数の成分 c だけが 1）。整数の 4×4×4。互いに直交し、二乗和はどれも 4"""
    R = []
    for j in range(4):
        for c in range(4):
            X = [[0, 0, 0, 0] for _ in range(4)]; X[j][c] = 1; R.append(np.array(level(fam, X), dtype=float))
    return R


TAN = {f: tangent_levels(f) for f in ("L", "B")}; A1 = np.array(PK.level(PK.A1).tolist(), dtype=float)


def embed(H, N, tau):
    """4×4×4 の段 → N×N×N。N = 8 は配列 1（最下位の桁。奇数歩は板を入れ替え）⊗ 段"""
    if N == 4:
        return H
    assert N == 8; a = A1[:, ::-1, :] if tau % 2 else A1; return np.einsum("abc,ijk->aibjck", H, a).reshape(8, 8, 8)


def frame(name, N, tau, steps):
    """倍精度：大きさ 1 の状態 T と、形の中の向きの正規直交な基底 B（列）"""
    fam = FAM[name]
    if fam == "C":
        return P3.basis(name, N, tau)
    H = np.array([[[float(v) for v in r] for r in p] for p in level(fam, traj(name, steps)[tau])]); T = embed(H, N, tau); T = T / np.linalg.norm(T)
    B = np.array([embed(X, N, tau).ravel() for X in TAN[fam]]).T; return T, B / np.linalg.norm(B, axis=0)


def growth(name, N, steps):
    n = N ** 3; T, B = frame(name, N, 0, steps); G = np.eye(n) - B @ B.T; Gin = np.eye(B.shape[1]); rows = []; leak = 0.0; orth = np.abs(B.T @ B - np.eye(B.shape[1])).max()
    for t in range(steps):
        K = P3.K_of(T); T, B1 = frame(name, N, t + 1, steps); Pi1 = np.eye(n) - B1 @ B1.T; KB = K @ B
        leak = max(leak, np.abs(Pi1 @ KB).max()); Gin = (B1.T @ KB) @ Gin; G = Pi1 @ K @ G; B = B1
        s = np.linalg.svd(G, compute_uv=False); si = np.linalg.svd(Gin, compute_uv=False); si = np.concatenate([si, np.zeros(6)])[:6]
        rows.append([t + 1] + [lg(v) for v in s[:6]] + [int((s >= s[0] * 2.0 ** -40).sum()) if s[0] > 0 else 0, int((s > 1).sum())] + [lg(v) for v in si])
    H = ["step"] + [f"log2_outside_sigma{i}" for i in range(1, 7)] + ["number_outside_within_2^-40_of_sigma1", "number_outside_above_1"] + [f"log2_inside_sigma{i}" for i in range(1, 7)]
    (OUT / f"growth_{name}_n{N}_{steps}_steps.tsv").write_text("\t".join(H) + "\n" + "\n".join("\t".join(map(str, r)) for r in rows) + "\n")
    o = np.array([float(r[1]) for r in rows]); ins = np.array([[float(v) for v in r[9:15]] for r in rows]); pick = [t for t in (1, 2, 4, 8, 15, 30, 60, 120, 240) if t <= steps]; half = steps // 2
    rate = lambda a: (a[-1] - a[half - 1]) / (steps - half)
    say(f"a {name} N = {N}: directions inside the placement: {B.shape[1]} (basis orthonormal to {orth:.1g}); K maps them inside: largest component outside {leak:.2g}")
    say(f"   OUTSIDE: log2 of the largest factor after t steps: " + ", ".join(f"t={t}: {o[t - 1]:.4f}" for t in pick) + f"; largest over all steps {o.max():.4f} (factor {2 ** min(o.max(), 1000):.6g}) at t={int(o.argmax()) + 1}; mean rate over the last {steps - half} steps {rate(o):.5f} bits per step; number within 2^-40 of the largest at the last step: {rows[-1][7]} of {n - B.shape[1]}")
    res = lambda row, i: f"{row[i]:.4f}" if row[i] >= row[0] - 40 else "below resolution"
    say(f"   INSIDE:  log2 sigma1..4 at the last step: " + ", ".join(res(ins[-1], i) for i in range(4)) + f" (3^t would be {steps * np.log2(3):.4f}); log2 sigma2 at t = " + ", ".join(f"{t}: {res(ins[t - 1], 1)}" for t in pick) + "; log2 sigma3 at t = " + ", ".join(f"{t}: {res(ins[t - 1], 2)}" for t in pick))
    return rows


def mnorm(v):
    return mp.sqrt(mp.fsum(x * x for x in v))


def check_mp(name, steps):
    """N = 4、600 ビット。L・B の形の中の向きは歩によらない（整数の配列の半分が正規直交）ので、射影は厳密"""
    prec = 600; N = 4; n = 64; fam = FAM[name]; assert fam in ("L", "B"); X = traj(name, steps); mp.mp.prec = prec
    Bm = mp.matrix(n, 16)
    for c, V in enumerate(TAN[fam]):
        for r, v in enumerate(V.ravel()):
            Bm[r, c] = mp.mpf(int(v)) / 2
    Pi = mp.eye(n) - Bm * Bm.T; G = Pi.copy(); rows = []; worst = 0.0; A = {int(l.split("\t")[0]): l.split("\t") for l in (OUT / f"growth_{name}_n4_{steps}_steps.tsv").read_text().splitlines()[1:]}

    def state(tau):
        mp.mp.prec = prec; T = np.array(level(fam, X[tau]), dtype=object); return T / mnorm(list(T.flat))

    T = state(0)
    for t in range(steps):
        g = mnorm(list(PK.tri(T).flat)); K = mp.zeros(n)
        for c in range(n):
            e = np.empty(n, dtype=object); e.fill(mp.mpf(0)); e[c] = mp.mpf(1); e = e.reshape(N, N, N); col = (PK.tri(T + e) - PK.tri(T - e)) / 2 - PK.tri(e)
            for r, v in enumerate(col.flat):
                K[r, c] = v / g
        T = state(t + 1); G = Pi * K * G
        if (t + 1) % 30 == 0:
            s = sorted(mp.svd_r(G, compute_uv=False), reverse=True); L2 = [float(mp.log(v, 2)) if v > 0 else float("-inf") for v in s]; a = [float(v) for v in A[t + 1][1:7]]
            d = max(abs(x - y) for x, y in zip(L2[:3], a[:3]) if np.isfinite(x) and np.isfinite(y)); worst = max(worst, d); top = L2[0]; near = sum(v >= top - 40 for v in L2); above = sum(v > 0 for v in L2)
            rows.append([t + 1] + [f"{v:.9f}" for v in L2[:12]] + [near, above, f"{d:.3g}"])
            say(f"b {name} N = 4, {prec} bit, t = {t + 1}: log2 sigma1..6 = " + ", ".join(f"{v:.4f}" for v in L2[:6]) + f"; within 2^-40 of sigma1: {near}; above 1: {above} of 48; largest difference from a in log2 sigma1..3: {d:.3g}")
    (OUT / f"check_n4_{name}_multiprecision_{steps}_steps.tsv").write_text("step\t" + "\t".join(f"log2_outside_sigma{i}" for i in range(1, 13)) + "\tnumber_within_2^-40_of_sigma1\tnumber_above_1\tlargest_difference_from_double_in_log2_sigma1..3\n" + "\n".join("\t".join(map(str, r)) for r in rows) + "\n")
    say(f"b {name}: largest difference between multiprecision and double in log2 sigma1..3 over the checked steps: {worst:.3g}")


RUNS = [("RA", PK.OUT / "RA__n8__c14__1024bit"), ("HE", QL.OUT / "HE__n8__c14__1024bit"), ("HS", QL.OUT / "HS__n8__c14__1024bit"), ("HL", QL.OUT / "HL__n8__c14__1024bit")]


def formula_mp(name, wp):
    """0 歩目の式の状態（N = 8、多倍長）。走行の初期値を作ったのと同じ手順"""
    if FAM[name] == "C":
        return PK.product(PK.factors(PK.spec(name, 3), 0, wp))
    Q3 = importlib.import_module("quat_3_run_the_engine_and_read_every_saved_step_quaternion_level_in_the_packed_state_20261225"); return Q3.product(Q3.factors(8, 0, QL.plates(name, wp), wp))


def compare(name, d, steps):
    N = 8; wp = 1024 + 128; mp.mp.prec = wp; T0 = formula_mp(name, wp); Td = PK.disturb(T0, "c14", wp); mp.mp.prec = wp; n0 = mnorm(list(T0.flat))
    delta = np.array([float((a - b) / n0) for a, b in zip(Td.flat, T0.flat)]); T, B = frame(name, N, 0, steps); rows = []; off = None
    ro = {int(l.split("\t")[0]): l.split("\t") for l in (d / "readout.tsv").read_text().splitlines()[1:]}; head = (d / "readout.tsv").read_text().splitlines()[0].split("\t")
    oc = head.index("log2_off_left_multiplication") if "log2_off_left_multiplication" in head else None; sc = head.index("log2_share_outside_the_product") if "log2_share_outside_the_product" in head else None
    for t in range(steps + 1):
        E = PK.read_state(d / "states" / f"state_tau_{t:06d}.tri2", wp); mp.mp.prec = wp; ne = mnorm(list(E.flat)); v = np.array([float(x / ne) for x in E.flat]); sgn = np.sign(v @ T.ravel())
        Pi = np.eye(N ** 3) - B @ B.T; act = Pi @ (sgn * v); pre = Pi @ delta; na, npr = np.linalg.norm(act), np.linalg.norm(pre); cos = float(act @ pre / (na * npr)) if na > 0 and npr > 0 else float("nan")
        rows.append([t, lg(npr), lg(na), f"{np.log2(na) - np.log2(npr):.6f}" if na > 0 and npr > 0 else "none", f"{cos:.9f}", lg(np.linalg.norm(delta)), int(sgn), ro[t][oc] if oc is not None else "none", ro[t][sc] if sc is not None else "none"])
        if t < steps:
            K = P3.K_of(T); delta = K @ delta; T, B = frame(name, N, t + 1, steps)
    H = ["step", "log2_predicted_outside", "log2_actual_outside", "log2_actual_minus_log2_predicted", "cosine_between_them", "log2_predicted_whole_disturbance", "sign_of_the_engine_state_against_the_formula", "readout_log2_off_left_multiplication", "readout_log2_share_outside_the_product"]
    (OUT / f"compare_{d.name}.tsv").write_text("\t".join(H) + "\n" + "\n".join("\t".join(map(str, r)) for r in rows) + "\n"); a = np.array([float(r[2]) for r in rows]); p = np.array([float(r[1]) for r in rows]); c = np.array([float(r[4]) for r in rows]); w = np.array([float(r[5]) for r in rows])
    last = next((t for t in range(steps + 1) if w[t] >= -6), steps + 1) - 1; first = next((t for t in range(steps + 1) if p[t] >= -2), None)
    say(f"c {d.name}: predicted outside part (log2) at t = 0, 4, 8, 12, 16, 20: " + ", ".join(f"{p[t]:.3f}" for t in (0, 4, 8, 12, 16, 20) if t <= steps) + "; actual: " + ", ".join(f"{a[t]:.3f}" for t in (0, 4, 8, 12, 16, 20) if t <= steps))
    say(f"   while the predicted whole disturbance is below 2^-6 (steps 0 to {last}): largest |log2 actual - log2 predicted| = {np.abs(a[:last + 1] - p[:last + 1]).max():.4g}; smallest cosine = {c[:last + 1].min():.9f}; first step where the predicted outside part reaches 2^-2: {first}")


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True); mode = sys.argv[1]; arg = lambda key, dflt: next((a[len(key) + 1:] for a in sys.argv[2:] if a.startswith(key + "=")), dflt)
    if mode == "a":
        steps = int(arg("steps", 240)); ns = [int(x) for x in arg("n", "4,8").split(",")]; names = arg("states", ",".join(FAM)).split(","); say(f"steps = {steps}; sizes N = {ns}; states = {names}")
        for N in ns:
            for name in names:
                growth(name, N, steps)
        (OUT / f"summary_a_n{'_'.join(map(str, ns))}_{steps}_steps{'' if len(names) == len(FAM) else '_' + '_'.join(names)}.txt").write_text("\n".join(TXT) + "\n")
    elif mode == "b":
        name = sys.argv[2]; steps = int(arg("steps", 240)); check_mp(name, steps); (OUT / f"summary_b_check_n4_{name}_{steps}_steps.txt").write_text("\n".join(TXT) + "\n")
    else:
        assert mode == "c"; steps = int(arg("steps", 40))
        for name, d in RUNS:
            compare(name, d, steps)
        (OUT / f"summary_c_{steps}_steps.txt").write_text("\n".join(TXT) + "\n")
