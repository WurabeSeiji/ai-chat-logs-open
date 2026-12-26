#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""部品：2×2×2 の段の掛け算で置く状態（ギチギチ）、状態ファイル、正式なエンジン v0_7 の呼び出し、読出し。2026-12-25 【2026-12-26 の版（bitexact_v1_1 用）】元: ../bigexp_v0_7_normalization_by_parameter/packed_lib_product_states_of_2x2x2_levels_state_files_engine_and_readout_20261225.py（元は書き換えていない）。変えたのは 3 行だけ: この行（この注記を足した。呼び出すエンジンは下の EXE のとおり bitexact_v1_1）、16 行（EXE を bitexact_v1_1 の実行ファイルの名前に）、98 行（hexa の keep = prec + 64 を keep = prec に。元の版は 512 と指定すると最大 576 ビットの仮数を書き、見出しには PREC_BITS 512 と書いていた）。この版は、指定したビット数より長い仮数を書かない。元との差分: diff_packed_lib_20261225_to_keep_equals_prec_20261226.txt
計画: 実験計画_ギチギチの段に回転を入れた状態_角23over124_…_20261225.md（2 節・3 節・5 節の定義をそのまま書いたもの）
状態: N = 2^L。T[i, j, k] = Π_l F_l[i_l, j_l, k_l]。i_1 は最下位の桁。
段:   配列 1 = (+1,+1,+1,−1,−1,−1,+1,−1)（(i,j,k) = 000 から。過去の走行と同じ）、全部 1、回転（板 2 枚とも cos θ・1 + sin θ・J、J = [[0,1],[−1,0]]）
角:   A = 1 周の 23/124、B = 3/16、C = cos 3/5・sin 4/5。式の角は、A と B は分子を 3 倍して分母で割った余り、C は複素数 (3 + 4i)/5 の 3 乗の繰り返し。
乱れ: c14 = 全部のマスに 2^-14 × m × cos(√2 n)、n = (i N + j) N + k、m = マスの値の二乗平均の平方根。s16 = マス (1,0,0)(0,1,0)(0,0,1) を 17/16 倍。
乱数は使わない。割り算は読出しの中だけ。
"""
import hashlib, json, pathlib, subprocess
from fractions import Fraction as Q
import mpmath as mp
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent; EXE = HERE / "tri_bitexact_complex_normalization_by_parameter_engine"; OUT = HERE / "runs" / "packed_rotating_levels_20261225"
A1 = [1, 1, 1, -1, -1, -1, 1, -1]; ANGLES = {"A": (23, 124), "B": (3, 16)}; KNUM = [23, 69, 83, 1]      # 23 × 3^m を 124 で割った余り
sha = lambda p: hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()


def level(v):
    """8 個の値（(i,j,k) = 000, 001, …, 111 の順）→ 2×2×2 の配列"""
    return np.array(v, dtype=object).reshape(2, 2, 2)


def rot(c, s):
    return level([c, s, c, s, -s, c, -s, c])       # [i][j][k]：板 j = 0, 1 とも [[c, s], [−s, c]]


def swap(F):
    return F[:, ::-1, :].copy()                    # 板 0 と板 1 の入れ替え


def cs(kind, tau, prec):
    """式の角の (cos, sin)。tau 歩目。A・B は分子 × 3^tau を分母で割った余り、C は (3 + 4i)/5 を tau 回 3 乗"""
    mp.mp.prec = prec
    if isinstance(kind, tuple) or kind in ANGLES:
        n, d = kind if isinstance(kind, tuple) else ANGLES[kind]; a = 2 * mp.pi * (n * pow(3, tau, d) % d) / d; return mp.cos(a), mp.sin(a)
    assert kind == "C"; z = mp.mpc(mp.mpf(3) / 5, mp.mpf(4) / 5)
    for _ in range(tau):
        z = z * z * z
    return z.real, z.imag


def spec(name, L):
    """状態の名前 → 段の種類の並び（第 1 段から）。R0、RA、RB、RC、RA2、RA3、RA4"""
    S = ["A1"] + ["ONE"] * (L - 1)
    if name in ("RA", "RB", "RC"):
        S[1] = name[1]
    elif name.startswith("RA"):
        for m in range(int(name[2:])):
            S[1 + m] = (KNUM[m], 124)
    else:
        assert name == "R0"
    return S


def factors(S, tau, prec):
    """式で tau 歩進めた段の配列（共通の倍率は除く）。配列 1 は奇数歩で板が入れ替わる"""
    mp.mp.prec = prec; one = mp.mpf(1); F = []
    for k in S:
        F.append((swap(level(A1)) if tau % 2 else level(A1)) * one if k == "A1" else level([one] * 8) if k == "ONE" else rot(*cs(k, tau, prec)))
    return F


def product(F):
    """段の配列の掛け算 → N×N×N（object の配列）。第 1 段が最下位の桁"""
    T = F[0]
    for G in F[1:]:
        n = T.shape[0]; T = np.einsum("abc,ijk->aibjck", G, T).reshape(2 * n, 2 * n, 2 * n)
    return T


def tri(T):
    """定義どおり: Tri(T)_ijk = Σ_pqr T_ipq T_qjr T_rpk。板 M_j[i, k] = T[i, j, k] で M_j' = Σ_p M_p M_j M_p"""
    N = T.shape[0]; M = [T[:, j, :] for j in range(N)]; R = np.empty_like(T)
    for j in range(N):
        R[:, j, :] = sum(M[p].dot(M[j]).dot(M[p]) for p in range(N))
    return R


def disturb(T, kind, prec):
    mp.mp.prec = prec; T = T.copy(); N = T.shape[0]
    if kind == "c14":
        m = mp.sqrt(sum(v * v for v in T.flat) / T.size); a, r2 = mp.ldexp(m, -14), mp.sqrt(2)
        for n in range(N ** 3):
            T.flat[n] = T.flat[n] + a * mp.cos(r2 * n)          # flat の順は (i N + j) N + k
    elif kind == "s16":
        for q in ((1, 0, 0), (0, 1, 0), (0, 0, 1)):
            T[q] = T[q] * mp.mpf(17) / 16
    else:
        assert kind == "none"
    return T


def hexa(x, prec):
    """mpf → 0.H@0 e（x = 0.H × 2^e）"""
    s, m, e, bc = mp.mpf(x)._mpf_; m = int(m); keep = prec
    if bc > keep:
        m >>= bc - keep; e += bc - keep; bc = keep
    w = -(-bc // 4) * 4; h = f"{m << (w - bc):0{w // 4}x}".rstrip("0"); return ("-" if s else "") + f"0.{h}@0 {e + bc}"


def write_state(p, T, prec):
    N = T.shape[0]; L = [f"{i} {j} {k} {hexa(T[i, j, k], prec)}" for i in range(N) for j in range(N) for k in range(N) if T[i, j, k] != 0]
    p.write_text("\n".join(["# TRI_BIGEXP_STATE_V1", "# MANTISSA_FULL_LIMBS 1", f"N {N}", f"PREC_BITS {prec}", "TAU 0", "E_DEC 0", f"NZ {len(L)}", "FORMAT BIGEXP_HEX"] + L) + "\n", encoding="ascii")


def read_state(p, prec):
    """状態ファイル → N×N×N（object の配列、mpf）。全体の倍率 2^E は掛けない（比だけを読む）"""
    mp.mp.prec = prec; T = None
    for l in open(p, encoding="ascii"):
        a = l.split()
        if l[0] == "#" or not a:
            continue
        if a[0] == "N":
            N = int(a[1]); T = np.empty((N, N, N), dtype=object); T.fill(mp.mpf(0))
        elif len(a) == 5 and "@" in a[3]:
            t = a[3]; s = t[0] == "-"; h = t.lstrip("-")[2:].split("@")[0]; m = int(h, 16)
            T[int(a[0]), int(a[1]), int(a[2])] = mp.mpf((1 if s else 0, m, int(a[4]) - 4 * len(h), m.bit_length())) if m else mp.mpf(0)
    return T


def run_engine(init, d, prec, steps, threads=8):
    """正式なエンジンを 1 本走らせる。全部の歩を保存。終わっていれば走らせない。状態ファイルの SHA-256 の一覧を書く"""
    f = d / "done.json"
    if not f.exists():
        d.mkdir(parents=True, exist_ok=True)
        r = subprocess.run([str(EXE), "--normalize", "none", "--prec", str(prec), "--steps", str(steps), "--save-steps", f"0..{steps}", "--threads", str(threads), "--init-file", str(init), "--out-dir", str(d)], capture_output=True, text=True)
        (d / "engine_stdout.txt").write_text(r.stdout[-20000:]); (d / "engine_stderr.txt").write_text(r.stderr[-20000:]); assert r.returncode == 0, r.stderr[-800:]
        q = json.loads((d / "run_meta.json").read_text()); st = sorted((d / "states").glob("*.tri2")); assert len(st) == steps + 1 and q["final_tau"] == steps, (len(st), q["final_tau"])
        (d / "states_sha256.tsv").write_text("file\tsha256\n" + "\n".join(f"{p.name}\t{sha(p)}" for p in st) + "\n")
        f.write_text(json.dumps(dict(N=q["N"], prec=q["prec_bits_requested"], steps=steps, final_tau=q["final_tau"], stopped=q["stopped_reason"], threads=threads, sec=q["elapsed_sec"], init_sha256=sha(init), engine_sha256=sha(EXE.with_suffix(".cpp"))), indent=1))
    return json.loads(f.read_text())


def bits(T, L):
    """N×N×N → 添字を桁に分けた 3L 本の軸。軸の順は (i_L..i_1, j_L..j_1, k_L..k_1)"""
    return T.reshape((2,) * (3 * L))


def take_level(T, F, l):
    """状態 T から第 l 段（1 から数える）の 2×2×2 を取り出す：ほかの段の配列 F と掛けて和をとる"""
    L = len(F); B = bits(T, L); ax = {m: [L - m, 2 * L - m, 3 * L - m] for m in range(1, L + 1)}        # 第 m 段の (i, j, k) の軸
    for m in sorted((m for m in range(1, L + 1) if m != l), reverse=True):                           # 上位の段から消す（軸の番号が詰まるので数え直す）
        left = sorted(x for mm in range(1, L + 1) if mm in ax for x in ax[mm]); pos = [left.index(x) for x in ax[m]]
        B = np.tensordot(B, F[m - 1], axes=(pos, [0, 1, 2])); del ax[m]
    return B                                                                                         # 残った軸は (i_l, j_l, k_l)


def plate_parts(G):
    """2×2×2 → 板ごとの (e, b, x, y)。M = e・1 + b・J + x・Z + y・X"""
    R = []
    for j in (0, 1):
        M = G[:, j, :]; R.append(((M[0, 0] + M[1, 1]) / 2, (M[0, 1] - M[1, 0]) / 2, (M[0, 0] - M[1, 1]) / 2, (M[0, 1] + M[1, 0]) / 2))
    return R


def angle(e, b, x, y):
    """基底の取り替えで変わらない角（1 周に対する割合、0 以上 1 未満）。cos θ = tr M / (2 √det M)、符号は b の符号。det ≤ 0 または b² < x² + y² なら None"""
    q = b * b - x * x - y * y
    if q <= 0:
        return None
    a = mp.atan2(mp.sign(b) * mp.sqrt(q), e) / (2 * mp.pi); return a % 1


def overlap(A, B):
    """向きの一致：内積 ÷ 大きさの積"""
    a, b = list(A.flat), list(B.flat); return mp.fsum(x * y for x, y in zip(a, b)) / mp.sqrt(mp.fsum(x * x for x in a) * mp.fsum(y * y for y in b))
