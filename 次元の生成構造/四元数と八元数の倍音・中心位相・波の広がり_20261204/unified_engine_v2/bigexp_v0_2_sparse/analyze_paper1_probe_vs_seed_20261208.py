#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""論文 1 で外から足した状態（粒子想定の状態）と、種から内部で育った状態を、今日の分析の観点で比べる（2026-12-08）。

比べる状態（読むだけ）：
  H      ：論文 1 の背景（系列 1B の init_eps000.tri2 = 背景だけ）。
  P      ：外から足した状態の型。init_eps016.tri2 − init_eps000.tri2 を 0.16 で割ったもの（H4 の外側 × 内側の型）。
  I1(τ)  ：種 (0,1,0) から育った N = 64 の状態（bigexp_v0_1/runs/n64_control_bigexp_500/I1_prec512、τ = 10, 36, 100, 400）。
観点：
  (1) XOR の次数 d = i⊕j⊕k ごとの重み（全体 64 の添字、外側 8 と内側 8 に分けたもの）。
  (2) 内側の 3 本の脚がどの「e1 と組の対」（{0,1},{2,3},{4,5},{6,7}）にあるかの型ごとの重み。
  (3) 内側の su(3)（e1 を固定する g2 の部分）の作用でのずれ（不変なら 0）と、外側の g2 の作用でのずれ。
  (4) 内側の Ψ（ℂ³ の 3 形式の虚部）方向の成分と、ℂ³ の 3 形式の実部 Re の成分。
重みは成分の 2 乗の和の割合。値は倍精度に直して扱う（状態の最大に対して 2^-1000 未満は 0 とする）。
出力：runs/paper1_probe_vs_seed_20261208/summary.json
"""
import importlib.util
import json
import pathlib
import sys
from collections import defaultdict

import mpmath as mp
import numpy as np

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("sym", HERE / "check_seed_state_symmetry_20261208.py")
sym = importlib.util.module_from_spec(spec)
spec.loader.exec_module(sym)
spec2 = importlib.util.spec_from_file_location("red", HERE / "reduced_map_n64_psi_20261208.py")
red = importlib.util.module_from_spec(spec2)
spec2.loader.exec_module(red)

P1 = HERE.parent / "bigexp_v0_1" / "runs" / "paper1_s3_precision_v2" / "series_1B_strong_coupling"
I1 = HERE.parent / "bigexp_v0_1" / "runs" / "n64_control_bigexp_500" / "I1_prec512" / "states"
OUT = HERE / "runs" / "paper1_probe_vs_seed_20261208"
mp.mp.prec = 700


def load_dec(path: pathlib.Path) -> dict:
    vals = {}
    fmt = None
    with open(path) as f:
        for ln in f:
            s = ln.split()
            if not s:
                continue
            if s[0] == "FORMAT":
                fmt = s[1]; continue
            if fmt is None:
                continue
            if fmt == "DEC":
                vals[(int(s[0]), int(s[1]), int(s[2]))] = mp.mpf(s[3])
            else:
                neg = s[3].startswith("-")
                body, _, ex = s[3].lstrip("-").partition("@")
                ex = int(ex) if ex else 0
                ip, _, fp = body.partition(".")
                v = mp.mpf(int((ip or "0") + fp, 16)) * mp.power(16, ex - len(fp)) * mp.power(2, int(s[4]))
                vals[(int(s[0]), int(s[1]), int(s[2]))] = -v if neg else v
    return vals


def to_array(vals: dict) -> np.ndarray:
    top = max(abs(v) for v in vals.values())
    M = np.zeros((64, 64, 64))
    for (i, j, k), v in vals.items():
        r = v / top
        if abs(r) > mp.power(2, -1000):
            M[i, j, k] = float(r)
    return M


def profile(M: np.ndarray, gens_in, gens_out, psi8, re8) -> dict:
    tot = float(np.sum(M ** 2))
    idx = np.nonzero(M)
    w = M[idx] ** 2 / tot
    i, j, k = idx
    d_all = defaultdict(float); d_in = defaultdict(float); d_out = defaultdict(float); pairs = defaultdict(float)
    for a, b, c, ww in zip(i, j, k, w):
        d_all[int(a ^ b ^ c)] += ww
        d_in[int((a & 7) ^ (b & 7) ^ (c & 7))] += ww
        d_out[int((a >> 3) ^ (b >> 3) ^ (c >> 3))] += ww
        pairs[f"{(a & 7) // 2}{(b & 7) // 2}{(c & 7) // 2}"] += ww
    keep = lambda d: {str(k_): round(v, 6) for k_, v in sorted(d.items(), key=lambda kv: -kv[1]) if v > 1e-12}
    I8 = np.eye(8)
    viol_in = max(np.linalg.norm(sym.act(np.kron(I8, D), M)) / (np.linalg.norm(np.kron(I8, D)) * np.sqrt(tot))
                  for D in gens_in)
    viol_out = max(np.linalg.norm(sym.act(np.kron(D, I8), M)) / (np.linalg.norm(np.kron(D, I8)) * np.sqrt(tot))
                   for D in gens_out)
    # 内側の Ψ・Re の成分：外側の各 (A,B,C) ごとに内側 8^3 の射影を取り、重みを足す
    M6 = M.reshape(8, 8, 8, 8, 8, 8).transpose(0, 2, 4, 1, 3, 5)  # (A,B,C, a,b,c)
    psi_w = float(np.sum(np.einsum("ABCabc,abc->ABC", M6, psi8) ** 2) / tot)
    re_w = float(np.sum(np.einsum("ABCabc,abc->ABC", M6, re8) ** 2) / tot)
    return {"weight_by_d_all": keep(d_all), "weight_by_d_inner": keep(d_in), "weight_by_d_outer": keep(d_out),
            "weight_by_inner_pair_pattern(I_J_K)": dict(list(keep(pairs).items())[:12]),
            "inner_su3_violation": float(viol_in), "outer_g2_violation": float(viol_out),
            "inner_psi_weight": psi_w, "inner_Re_weight": re_w}


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    C = sym.octonion_table()
    g2 = sym.derivations(C)
    su3 = sym.restrict(g2, [1])
    Ci = red.table()
    _, V = red.inner_basis(Ci)
    names, _ = red.inner_basis(Ci)
    psi8 = V[names.index("Psi")].astype(float); psi8 /= np.linalg.norm(psi8)
    re8 = V[names.index("Re")].astype(float); re8 /= np.linalg.norm(re8)

    H = load_dec(P1 / "init_eps000.tri2")
    T = load_dec(P1 / "init_eps016.tri2")
    P = {k: (T.get(k, 0) - H.get(k, 0)) / mp.mpf("0.16") for k in set(T) | set(H)}
    P = {k: v for k, v in P.items() if abs(v) > mp.power(10, -150)}
    res = {}
    for name, vals in (("H_background_paper1", H), ("P_added_state_paper1", P)):
        res[name] = profile(to_array(vals), su3, g2, psi8, re8)
        res[name]["nz"] = len(vals)
        print(name, json.dumps(res[name], ensure_ascii=False)[:900], flush=True)
    for tau in (10, 36, 100, 400):
        vals = load_dec(I1 / f"state_tau_{tau:06d}.tri2")
        res[f"I1_seed_grown_tau{tau}"] = profile(to_array(vals), su3, g2, psi8, re8)
        print(f"I1 tau{tau}", json.dumps(res[f"I1_seed_grown_tau{tau}"], ensure_ascii=False)[:900], flush=True)
    (OUT / "summary.json").write_text(json.dumps(res, indent=1, ensure_ascii=False), encoding="utf-8")


if __name__ == "__main__":
    main()
