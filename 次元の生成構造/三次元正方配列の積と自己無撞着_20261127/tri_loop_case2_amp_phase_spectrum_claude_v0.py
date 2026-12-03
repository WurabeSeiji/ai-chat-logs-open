#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Case 2（N=64、τ=10,000）の保存済み 6 状態から、振幅と位相を読み、スペクトルを取る（Claude Code 版 v0）。

読み方（ここが選択である。読み方を変えれば結果は変わる）
- 添字 idx = 8 A + a（A：外側 0..7、a：内側 0..7）。状態を組み立てたときの割り方。
- 枠 s（I, J, K）ごとに、64 × 64 のグラム行列 G_s = M M^T（M は枠 s で 64 × 4096 に開いた行列）
  を作る。G_s は特異ベクトルの取り方によらず、符号の不定も無い。階数が 1 なら G = v v^T。
- 枠 s で生きている内側の添字がちょうど 2 個（p < q）のとき、
      x_A = v[A, p],  y_A = v[A, q]   （外側 8 成分の実ベクトル 2 本 = 八元数 2 個）
  を二つの状態とする。内側の 2 個がどれかはデータから決め、プログラムには書き込まない。
  2 個でない場合は内側の重みだけ報告し、以下の読みは行わない。
- 読み 1（10/23 の関係）：八元数の積表で  w = conj(x) y  を作る。
      実部 = x・y、虚部 = 7 成分。 |y|/|x| = A（φ = ln A）、θ = atan2(|虚部|, 実部)、n = 虚部/|虚部|。
  w は G から直接作る（階数が 2 以上なら、各成分の w の和になる）。割る前の w も出力する。
- 読み 2（複素数）：z_A = x_A + i y_A。ρ_AB = Σ z_A conj(z_B)（エルミート 8 × 8）と
  κ_AB = Σ z_A z_B を G から作る。ρ_AA が振幅の二乗、arg ρ_AB が A と B の位相差。
  位相は必ず差として読む（全体の位相は G に無い）。tr κ = Σ z^2 が 0 なら零（ヌル）。
  p と q を入れ替えると z は複素共役になり、スペクトルは k → −k に映る。
- 読み 3（スペクトル）：ρ を、外側 8 成分への 3 通りの群の変換で対角に読む。
    (a) Z8：A = 0..7 をこの番号順に並べた巡回の離散フーリエ変換（番号順は約束にすぎない）。
    (b) Z2^3：ウォルシュ・アダマール変換。この積表は e_a e_b = ± e_(a xor b) なので、
        積表が自分で持っている次数付けに沿った読み（2+2+2+2、4+4 の読みに当たる）。
    (c) 1+7：実軸 A=0 を別にし、虚の 7 単位を「積が巡回で閉じる順番と符号」に並べた Z7 の
        離散フーリエ変換。条件  ε_m e_σ(m) ・ ε_(m+1) e_σ(m+1) = ε_(m+3) e_σ(m+3)（添字は mod 7）
        を満たす並べ方 (σ, ε) を積表から全数で探し、並べ方ごとのスペクトルを全部出す。
  どれも和は tr ρ（= 1）になる。検算として表示する。
- 読み 4（枠 I と枠 K の関係）：X_ik = Σ_{j,m} U_ijm U_mjk（Tri の中にある縮約と同じ形）。
  階数 1 の状態 a⊗b⊗c では X = (a・c)|b|^2 a c^T、tr X = (a・c)^2 |b|^2。
  複素の重なり Σ_A z^a_A conj(z^c_A) を X から作り、大きさと位相を出す。

- 読み 5（倍音探し。位置を読むには局在が要り、局在には倍音が要る）：
  円周は位相の円周とする（外側の添字 A を円周上の点とはみなさない）。
  8 個の z_A の位相 θ_A（基準成分との差、ρ から取る）を円周上に置き、重み |z_A|^2 の分布を作る。
      c_n = Σ_A |z_A|^2 exp(−i n θ_A)   （分布の n 倍音。n = 1..24）
      s_n = Σ_A z_A^n                    （振幅も n 乗する倍音。n = 1..8。s_2 は tr κ に当たる）
  |c_n| が多くの n で大きく、ψ_n = arg c_n − n arg c_1 が 0 に揃っていれば、円周上に局在している。
  そのとき位置は arg c_1（基準成分から測った角度）、広がりは 1 − |c_1|。
  |c_m| = 1 となる m があれば、位相は 360/m 度刻みの格子に乗っている（離散）。
  基準成分との可干渉度 |ρ_A,ref| / sqrt(ρ_AA ρ_ref,ref) も出す（階数 1 なら 1）。

守ること
- 状態は読むだけ。Tri は呼ばない。種・乱数・摂動は無い。
- 割り算をするのは、比 A = |y|/|x|、軸 n、角度だけで、割る前の量も必ず出力する。
- τ は更新の回数で、時間とは読まない。τ 方向のスペクトルはこの版には無い
  （保存してあるのは 6 時点だけで、毎ステップの記録が無いため）。

入力 : results/tri_loop_n64_tau10000_case2_exact_states.npz
出力 : results/tri_loop_case2_amp_phase_spectrum_claude_v0.txt
       results/tri_loop_case2_amp_phase_spectrum_claude_v0.json
"""

import hashlib
import itertools
import json
import os
import time

import numpy as np

from bm_product_algebra_tables_v0 import make_mult_table

NPZ_PATH = "results/tri_loop_n64_tau10000_case2_exact_states.npz"
OUT_TXT = "results/tri_loop_case2_amp_phase_spectrum_claude_v0.txt"
OUT_JSON = "results/tri_loop_case2_amp_phase_spectrum_claude_v0.json"

SNAPSHOTS = [
    ("S0", 0, "U_tau0"),
    ("S1", 100, "U_tau100"),
    ("S2", 1000, "U_tau1000"),
    ("S3", 5000, "U_tau5000"),
    ("S4", 6541, "U_tau6541"),
    ("S5", 10000, "U_tau10000"),
]
SLOTS = ["I", "J", "K"]
N = 64
INNER_ALIVE_THR = 1e-12


def find_z7_arrangements(O8):
    """
    虚の 7 単位の並べ方 (σ, ε) で、ε_m e_σ(m) ・ ε_(m+1) e_σ(m+1) = ε_(m+3) e_σ(m+3) (mod 7) を
    満たすものを全数で探す。回転の重複を除くため σ(0) = 1 に固定する。
    """
    found = []
    for rest in itertools.permutations(range(2, 8)):
        sig = (1,) + rest
        coef = []
        ok = True
        for m in range(7):
            c = O8[sig[m]][sig[(m + 1) % 7]][sig[(m + 3) % 7]]
            if c == 0:
                ok = False
                break
            coef.append(c)
        if not ok:
            continue
        for eps in itertools.product((1, -1), repeat=7):
            if all(coef[m] * eps[m] * eps[(m + 1) % 7] * eps[(m + 3) % 7] == 1 for m in range(7)):
                found.append((sig, eps))
    return found


def transforms():
    A = np.arange(8)
    F8 = np.exp(-2j * np.pi * np.outer(A, A) / 8) / np.sqrt(8)
    W8 = np.array([[(-1) ** bin(k & a).count("1") for a in range(8)] for k in range(8)], dtype=float) / np.sqrt(8)
    m = np.arange(7)
    F7 = np.exp(-2j * np.pi * np.outer(m, m) / 7) / np.sqrt(7)
    return F8, W8, F7


def power(F, rho):
    return [float(x) for x in np.real(np.diag(F @ rho @ F.conj().T))]


def read_slot(G, O8f, sgn, F8, W8, F7, z7_list):
    """枠ごとの読み。G は 64 × 64 のグラム行列。"""
    G4 = G.reshape(8, 8, 8, 8)  # [A, a, B, b]
    inner_w = np.array([np.trace(G4[:, a, :, a]) for a in range(8)])
    outer_w = np.array([np.trace(G4[A, :, A, :]) for A in range(8)])
    alive = [int(a) for a in np.where(inner_w > INNER_ALIVE_THR)[0]]
    out = {
        "trace_G": float(np.trace(G)),
        "inner_weights": [float(x) for x in inner_w],
        "outer_weights": [float(x) for x in outer_w],
        "inner_alive": alive,
    }
    if len(alive) != 2:
        out["pair_readout"] = None
        return out
    p, q = alive
    xx = G4[:, p, :, p]
    yy = G4[:, q, :, q]
    xy = G4[:, p, :, q]  # Σ x_A y_B

    # 読み 1：w = conj(x) y
    w = np.einsum("a,ab,abc->c", sgn, xy, O8f)
    nx2, ny2, xdoty = float(np.trace(xx)), float(np.trace(yy)), float(np.trace(xy))
    im = w[1:]
    im_norm = float(np.linalg.norm(im))
    r1 = {
        "p": p, "q": q,
        "x_norm_sq": nx2, "y_norm_sq": ny2, "x_dot_y": xdoty,
        "w_raw": [float(v) for v in w],
        "w_real": float(w[0]), "w_imag_norm": im_norm,
        "amp_ratio_y_over_x": float(np.sqrt(ny2 / nx2)) if nx2 > 0 else None,
        "phi_ln_ratio": float(0.5 * np.log(ny2 / nx2)) if nx2 > 0 and ny2 > 0 else None,
        "theta_deg": float(np.degrees(np.arctan2(im_norm, w[0]))),
        "axis_n": [float(v) for v in (im / im_norm)] if im_norm > 1e-14 else None,
        "norm_check_w_vs_xy": [float(np.linalg.norm(w)), float(np.sqrt(nx2 * ny2))],
    }

    # 読み 2：複素数
    rho = (xx + yy) + 1j * (xy.T - xy)
    kap = (xx - yy) + 1j * (xy + xy.T)
    amp2 = np.real(np.diag(rho))
    ref = int(np.argmax(amp2))
    r2 = {
        "trace_rho": float(np.real(np.trace(rho))),
        "trace_kappa_abs": float(abs(np.trace(kap))),
        "kappa_frobenius": float(np.linalg.norm(kap)),
        "rho_eigenvalues": [float(v) for v in np.linalg.eigvalsh(rho)[::-1]],
        "amp_sq_by_outer": [float(v) for v in amp2],
        "phase_ref_outer": ref,
        "phase_deg_rel_ref": [float(np.degrees(np.angle(rho[A, ref]))) if abs(rho[A, ref]) > 1e-14 else None
                              for A in range(8)],
        "coherence_abs_rel_ref": [float(abs(rho[A, ref])) for A in range(8)],
    }

    # 読み 5：位相の円周の上の倍音
    use = [A for A in range(8) if amp2[A] > 1e-24 and abs(rho[A, ref]) > 1e-14]
    th = np.array([np.angle(rho[A, ref]) for A in use])
    wt = np.array([amp2[A] for A in use])
    coh = [float(abs(rho[A, ref]) / np.sqrt(amp2[A] * amp2[ref])) if amp2[A] > 1e-24 else None for A in range(8)]
    cn = [complex(np.sum(wt * np.exp(-1j * n * th))) for n in range(1, 25)]
    sn = [complex(np.sum(np.sqrt(wt) ** n * np.exp(1j * n * th))) for n in range(1, 9)]
    a1 = np.angle(cn[0])
    psi = []
    for n in range(1, 25):
        if abs(cn[n - 1]) > 1e-9 and abs(cn[0]) > 1e-9:
            d = np.angle(cn[n - 1]) - n * a1
            psi.append(float(np.degrees((d + np.pi) % (2 * np.pi) - np.pi)))
        else:
            psi.append(None)
    r5 = {
        "components_used": use,
        "weight_used": float(np.sum(wt)),
        "coherence_with_ref": coh,
        "c_abs": [abs(v) for v in cn],
        "c_phase_deg": [float(np.degrees(np.angle(v))) if abs(v) > 1e-12 else None for v in cn],
        "psi_deg": psi,
        "s_abs": [abs(v) for v in sn],
        "position_deg": float(np.degrees(a1)) if abs(cn[0]) > 1e-9 else None,
        "spread_1_minus_c1": float(1.0 - abs(cn[0])),
    }
    out["harmonics"] = r5

    # 読み 3：スペクトル
    spec = {"Z8": power(F8, rho), "Z2^3": power(W8, rho), "real_axis": float(amp2[0])}
    z7 = {}
    for sig, eps in z7_list:
        idx = list(sig)
        D = np.diag(np.array(eps, dtype=float))
        sub = D @ rho[np.ix_(idx, idx)] @ D
        pw = power(F7, sub)
        key = tuple(round(v, 10) for v in pw)
        z7.setdefault(key, {"power": pw, "count": 0, "example_sigma": list(sig), "example_eps": list(eps)})
        z7[key]["count"] += 1
    spec["Z7_distinct"] = sorted(z7.values(), key=lambda d: -max(d["power"]))
    spec["sum_checks"] = {
        "Z8": float(sum(spec["Z8"])), "Z2^3": float(sum(spec["Z2^3"])),
        "real+Z7(first)": float(amp2[0] + sum(spec["Z7_distinct"][0]["power"])) if spec["Z7_distinct"] else None,
    }
    out["pair_readout"] = r1
    out["complex_readout"] = r2
    out["spectra"] = spec
    return out


def read_cross_IK(U, slot_res):
    A1 = U.reshape(N, N * N)                       # [i, (j, m)]
    B = U.transpose(1, 0, 2).reshape(N * N, N)     # [(j, m), k]
    X = A1 @ B
    out = {"trace_X": float(np.trace(X))}
    ai, ak = slot_res["I"]["inner_alive"], slot_res["K"]["inner_alive"]
    if len(ai) == 2 and len(ak) == 2:
        X4 = X.reshape(8, 8, 8, 8)
        p, q = ai
        pp, qq = ak
        rho_ac = (X4[:, p, :, pp] + X4[:, q, :, qq]) + 1j * (X4[:, q, :, pp] - X4[:, p, :, qq])
        ov = complex(np.trace(rho_ac))
        out["complex_overlap_real"] = ov.real
        out["complex_overlap_imag"] = ov.imag
        out["complex_overlap_abs"] = abs(ov)
        out["complex_overlap_phase_deg"] = float(np.degrees(np.angle(ov)))
        out["per_outer_real"] = [float(v) for v in np.real(np.diag(rho_ac))]
        out["per_outer_imag"] = [float(v) for v in np.imag(np.diag(rho_ac))]
    return out


def main():
    t0 = time.time()
    os.makedirs("results", exist_ok=True)
    with open(NPZ_PATH, "rb") as f:
        sha_before = hashlib.sha256(f.read()).hexdigest()
    data = np.load(NPZ_PATH)

    O8 = make_mult_table(8)
    O8f = np.array(O8, dtype=float)
    xor_ok = all(O8[a][b][a ^ b] in (1, -1) for a in range(8) for b in range(8))
    sgn = np.array([1.0] + [-1.0] * 7)
    F8, W8, F7 = transforms()
    z7_list = find_z7_arrangements(O8)

    lines = []

    def log(s=""):
        print(s, flush=True)
        lines.append(s)

    def vec(v, f="{:+.6f}"):
        return " ".join("   None  " if x is None else f.format(x) for x in v)

    log("=" * 96)
    log("Case 2 保存済み 6 状態の振幅・位相・スペクトルの読出し（Claude Code 版 v0）")
    log(f"入力: {NPZ_PATH}")
    log(f"入力の SHA-256: {sha_before}")
    log("読み方は選択である（プログラム冒頭の説明を参照）。Tri は呼んでいない。状態は読むだけ。")
    log(f"積表の確認: e_a e_b = ± e_(a xor b) が全 64 組で成立 → {xor_ok}")
    log(f"Z7 の並べ方（積が巡回で閉じる順番と符号、σ(0)=1 に固定）: {len(z7_list)} 通り")
    log("=" * 96)

    result = {"input": NPZ_PATH, "input_sha256": sha_before, "xor_grading": xor_ok,
              "n_z7_arrangements": len(z7_list), "snapshots": {}}

    for snap_id, tau, key in SNAPSHOTS:
        U = data[key]
        U.setflags(write=False)
        log("")
        log("#" * 96)
        log(f"[{snap_id}] 保存キー {key}（更新回数 τ = {tau}）")
        log("#" * 96)
        slot_res = {}
        for s, name in enumerate(SLOTS):
            M = np.moveaxis(U, s, 0).reshape(N, N * N)
            G = M @ M.T
            r = read_slot(G, O8f, sgn, F8, W8, F7, z7_list)
            slot_res[name] = r
            log("")
            log(f"--- 枠 {name} ---（tr G = {r['trace_G']:.15f}）")
            log(f"  内側の重み a=0..7: {vec(r['inner_weights'], '{:.6f}')}")
            log(f"  外側の重み A=0..7: {vec(r['outer_weights'], '{:.6f}')}")
            log(f"  生きている内側の添字: {r['inner_alive']}")
            if r["pair_readout"] is None:
                log("  内側がちょうど 2 個ではないので、この枠では x, y の読みを行わない。")
                continue
            r1, r2, sp = r["pair_readout"], r["complex_readout"], r["spectra"]
            log(f"  [読み 1] x = 内側 {r1['p']}、y = 内側 {r1['q']} の外側 8 成分。w = conj(x) y")
            log(f"    |x|^2 = {r1['x_norm_sq']:.12f}, |y|^2 = {r1['y_norm_sq']:.12f}, x・y = {r1['x_dot_y']:+.12e}")
            log(f"    割る前の w（実部, 虚部 7 成分）: {vec(r1['w_raw'], '{:+.8f}')}")
            log(f"    |w| = {r1['norm_check_w_vs_xy'][0]:.12f}、|x||y| = {r1['norm_check_w_vs_xy'][1]:.12f}"
                "（階数 1 なら一致する）")
            log(f"    振幅の比 A = |y|/|x| = {r1['amp_ratio_y_over_x']:.9f}, φ = ln A = {r1['phi_ln_ratio']:+.9f}")
            log(f"    θ = {r1['theta_deg']:.6f} 度")
            if r1["axis_n"] is not None:
                log(f"    軸 n（虚の単位 1..7 の成分）: {vec(r1['axis_n'])}")
            log("  [読み 2] z_A = x_A + i y_A")
            log(f"    tr ρ = {r2['trace_rho']:.15f}, |tr κ| = |Σ z^2| = {r2['trace_kappa_abs']:.3e}, "
                f"‖κ‖ = {r2['kappa_frobenius']:.6e}")
            log(f"    ρ の固有値: {vec(r2['rho_eigenvalues'], '{:.6e}')}")
            log(f"    振幅の二乗 |z_A|^2: {vec(r2['amp_sq_by_outer'], '{:.6f}')}")
            log(f"    位相差（基準 A = {r2['phase_ref_outer']}、度）: {vec(r2['phase_deg_rel_ref'], '{:+9.3f}')}")
            h = r["harmonics"]
            log("  [読み 5] 位相の円周の上の倍音")
            log(f"    使った成分 A: {h['components_used']}（重みの和 {h['weight_used']:.12f}）")
            log(f"    基準との可干渉度: {vec(h['coherence_with_ref'], '{:.6f}')}")
            log(f"    |c_n| n= 1..12: {vec(h['c_abs'][:12], '{:.6f}')}")
            log(f"    |c_n| n=13..24: {vec(h['c_abs'][12:], '{:.6f}')}")
            log(f"    ψ_n  n= 1..12（度）: {vec(h['psi_deg'][:12], '{:+8.2f}')}")
            log(f"    ψ_n  n=13..24（度）: {vec(h['psi_deg'][12:], '{:+8.2f}')}")
            log(f"    |s_n| n=1..8: {vec(h['s_abs'], '{:.6e}')}")
            pos = "None" if h["position_deg"] is None else f"{h['position_deg']:+.6f} 度"
            log(f"    位置 arg c_1 = {pos}, 広がり 1 − |c_1| = {h['spread_1_minus_c1']:.6f}")
            log("  [読み 3] スペクトル（パワー）")
            log(f"    Z8 （k=0..7）: {vec(sp['Z8'], '{:.6f}')}  和 {sp['sum_checks']['Z8']:.12f}")
            log(f"    Z2^3（k=0..7）: {vec(sp['Z2^3'], '{:.6f}')}  和 {sp['sum_checks']['Z2^3']:.12f}")
            log(f"    1+7：実軸 {sp['real_axis']:.6f}、Z7 のスペクトルは並べ方で {len(sp['Z7_distinct'])} 通りに分かれる")
            for d in sp["Z7_distinct"][:12]:
                log(f"      k=0..6: {vec(d['power'], '{:.6f}')}  （並べ方 {d['count']} 通り、例 σ={d['example_sigma']} ε={d['example_eps']}）")
            if len(sp["Z7_distinct"]) > 12:
                log(f"      ...（残り {len(sp['Z7_distinct']) - 12} 通りは JSON に全記録）")

        cross = read_cross_IK(U, slot_res)
        log("")
        log("--- 枠 I と枠 K の関係（読み 4）---")
        log(f"  tr X = Σ U_ijm U_mji = {cross['trace_X']:.12f}（階数 1 なら (a・c)^2 |b|^2）")
        if "complex_overlap_abs" in cross:
            log(f"  複素の重なり Σ_A z^a_A conj(z^c_A)（X から。係数 (a・c)|b|^2 を含む）: "
                f"{cross['complex_overlap_real']:+.12f} {cross['complex_overlap_imag']:+.12f} i")
            log(f"    大きさ {cross['complex_overlap_abs']:.12f}, 位相 {cross['complex_overlap_phase_deg']:+.6f} 度")
            log(f"    外側 A ごとの実部: {vec(cross['per_outer_real'])}")
            log(f"    外側 A ごとの虚部: {vec(cross['per_outer_imag'])}")
        result["snapshots"][snap_id] = {"tau": tau, "slots": slot_res, "cross_IK": cross}

    with open(NPZ_PATH, "rb") as f:
        sha_after = hashlib.sha256(f.read()).hexdigest()
    log("")
    log(f"入力の SHA-256（終了時）: {sha_after} → {'変化なし' if sha_after == sha_before else '変化あり'}")
    log(f"完了（所要時間 {time.time() - t0:.2f} 秒）")

    with open(OUT_TXT, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    with open(OUT_JSON, "w", encoding="utf-8") as f:
        json.dump(result, f, ensure_ascii=False, indent=1)
    print(f"\n出力:\n  {OUT_TXT}\n  {OUT_JSON}")


if __name__ == "__main__":
    main()
