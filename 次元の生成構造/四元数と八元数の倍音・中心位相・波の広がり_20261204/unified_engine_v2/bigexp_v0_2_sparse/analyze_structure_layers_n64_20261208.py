#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""種 (0,1,0) から育つ N = 64（O8⊗O8）の系の構造を、層ごとの状態の数・比率・分類として整理し、
それぞれが粒子的（局在）か場的（一様）かを調べる（2026-12-08）。新しいエンジンの走行はしない。

A. 保存状態から（bigexp_v0_1/runs/n64_control_bigexp_500/I1_prec512・I1_prec256、τ = 0, 1, 2, 10, 36, 45, 50, 60, 100, 150）
   層 L0：添字の全体 64³ = 262,144
   層 L1：XOR の次数 d = i⊕j⊕k が {0, 1}（種が生成する部分群）の位置 = 2·64² = 8,192
   層 L2：2 精度で一致する本物の非零（各状態を自分の最大で割り、同じ位置・同じ符号・log2 の差 64 ビット以内）
   層 L3：状態の最大から 20 ビット以内（大きさが O(1)）の成分
   分類（内側の 3 本の脚の色の対 I = (添字の内側)//2、0 = ℂ = {e0,e1}、1〜3 = ℂ³ の 3 つの色）：
     pureC   ：3 本とも ℂ（000）
     edgeC   ：ℂ の脚が端（第 1 か第 3）で、残り 2 本が同じ色（0II、II0）
     midC    ：ℂ の脚が真ん中で、端の 2 本が同じ色（I0I）
     eps     ：3 本とも違う色（ε 型。d=0 が Re、d=1 が Ψ）
     other   ：それ以外（現れないはず）
   外側の型（外側の 3 本の添字 A,B,C）：A0（000）、B1（0jj）、B2（j0j）、B3（jj0）、Phi（3 本とも違う虚単位）
   場的か粒子的か：
     外側の参加率 PR_out = (Σ_c w_c)² / Σ_c w_c²（w_c は外側の位置 (A,B,C) ごとの重み）。積表の台 64 か所に一様なら 64。
     色の参加率 PR_color = 3 つの色の重みの参加率（1 重項なら 3、1 色なら 1）。
   比べるもの：論文 1 の背景 H（系列 1B の init_eps000）と、外から足した状態 P（init_eps016 − init_eps000）。
B. 縮約写像（reduced_map_n64_psi_20261208.py の 110 係数、1024 ビット）を 150 歩回し、独立な方向（外側 5 × 内側 22）の
   うち、生きている（≠0）もの、τ = 150 で状態の最大から 2^-30 以内に残るもの、その後に減る速さ（τ = 100〜150 の
   1 歩あたりの log2 の変化）を出す。
出力：runs/structure_layers_n64_20261208/（summary.json、layers.tsv、classes.tsv、directions.tsv、実行記録）
"""
import importlib.util
import json
import pathlib
import sys
from collections import defaultdict

import mpmath as mp

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("red", HERE / "reduced_map_n64_psi_20261208.py")
red = importlib.util.module_from_spec(spec)
spec.loader.exec_module(red)

OLD = HERE.parent / "bigexp_v0_1" / "runs"
I1 = {512: OLD / "n64_control_bigexp_500" / "I1_prec512" / "states",
      256: OLD / "n64_control_bigexp_500" / "I1_prec256" / "states"}
P1 = OLD / "paper1_s3_precision_v2" / "series_1B_strong_coupling"
OUT = HERE / "runs" / "structure_layers_n64_20261208"
TAUS = (0, 1, 2, 10, 36, 45, 50, 60, 100, 150)


def load_log(path):
    """位置 → (符号, |値| の log2)。BIGEXP_HEX と DEC の両方を読む。"""
    out = {}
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
            key = (int(s[0]), int(s[1]), int(s[2]))
            if fmt == "DEC":
                v = mp.mpf(s[3])
                if v == 0:
                    continue
                out[key] = (v < 0, float(mp.log(abs(v), 2)))
            else:
                neg = s[3].startswith("-")
                body, _, ex = s[3].lstrip("-").partition("@")
                ex = int(ex) if ex else 0
                ip, _, fp = body.partition(".")
                lead = (ip or "0") + fp[:14]
                mant = int(lead, 16) / 16 ** (len(lead) - len(ip or "0"))
                out[key] = (neg, float(mp.log(mant, 2)) + 4 * ex + int(s[4]))
    return out


def inner_class(a, b, c):
    I, J, K = a // 2, b // 2, c // 2
    if I == J == K == 0:
        return "pureC"
    if J == 0 and I == K and I != 0:
        return "midC"
    if (I == 0 and J == K and J != 0) or (K == 0 and I == J and I != 0):
        return "edgeC"
    if min(I, J, K) > 0 and len({I, J, K}) == 3:
        return "eps_Re" if (a ^ b ^ c) == 0 else "eps_Psi"
    return "other"


def outer_class(A, B, C):
    if A == B == C == 0:
        return "A0"
    if A == 0 and B == C and B != 0:
        return "B1"
    if B == 0 and A == C and A != 0:
        return "B2"
    if C == 0 and A == B and A != 0:
        return "B3"
    if min(A, B, C) > 0 and len({A, B, C}) == 3:
        return "Phi"
    return "other"


def profile(vals: dict, only=None) -> dict:
    """重みは 2^(2·(log2|v| − top)) の和。only は数える位置の集合（None なら全部）。"""
    top = max(lg for (neg, lg) in vals.values())
    w_cls = defaultdict(float); n_cls = defaultdict(int)
    w_out = defaultdict(float); w_outcls = defaultdict(float); w_color = defaultdict(float)
    w_pos = defaultdict(lambda: defaultdict(float))
    n_o1 = defaultdict(int)
    tot = 0.0
    for (i, j, k), (neg, lg) in vals.items():
        if only is not None and (i, j, k) not in only:
            continue
        rel = lg - top
        w = 2.0 ** (2 * rel) if rel > -500 else 0.0
        a, b, c = i % 8, j % 8, k % 8
        A, B, C = i // 8, j // 8, k // 8
        ic = inner_class(a, b, c); oc = outer_class(A, B, C)
        w_cls[ic] += w; n_cls[ic] += 1
        w_outcls[(oc, ic)] += w
        w_pos[ic][(A, B, C)] += w
        if ic == "midC":
            w_color[a // 2] += w
        if rel >= -20:
            n_o1[ic] += 1
        tot += w
    pr = lambda ws: (sum(ws) ** 2 / sum(x * x for x in ws)) if ws and sum(x * x for x in ws) > 0 else 0.0
    return {
        "count_by_class": dict(n_cls),
        "O1_count_by_class": dict(n_o1),
        "weight_share_by_class": {k: round(v / tot, 6) for k, v in sorted(w_cls.items(), key=lambda kv: -kv[1])},
        "weight_share_outer_x_inner": {f"{o}|{c}": round(v / tot, 6) for (o, c), v in sorted(w_outcls.items(),
                                       key=lambda kv: -kv[1]) if v / tot > 1e-9},
        "outer_participation_by_class": {k: round(pr(list(d.values())), 3) for k, d in w_pos.items()},
        "outer_positions_by_class": {k: len(d) for k, d in w_pos.items()},
        "color_participation_midC": round(pr(list(w_color.values())), 4),
        "color_weights_midC": {str(k): round(v / sum(w_color.values()), 6) for k, v in sorted(w_color.items())}
        if w_color else {},
    }


def real_set(v512: dict, v256: dict) -> set:
    t512 = max(lg for (n, lg) in v512.values()); t256 = max(lg for (n, lg) in v256.values())
    return {x for x in v512 if x in v256 and v512[x][0] == v256[x][0]
            and abs((v512[x][1] - t512) - (v256[x][1] - t256)) <= 64}


def part_a():
    res = {}
    rows = []
    for tau in TAUS:
        v512 = load_log(I1[512] / f"state_tau_{tau:06d}.tri2")
        v256 = load_log(I1[256] / f"state_tau_{tau:06d}.tri2")
        real = real_set(v512, v256)
        top = max(lg for (n, lg) in v512.values())
        o1 = {x for x, (n, lg) in v512.items() if lg - top >= -20 and x in real}
        L1 = sum(1 for x in v512 if (x[0] ^ x[1] ^ x[2]) in (0, 1))
        rows.append({"tau": tau, "L0_all_cells": 64 ** 3, "L1_xor_allowed_positions": 2 * 64 * 64,
                     "engine_nonzero": len(v512), "engine_nonzero_in_L1": L1,
                     "L2_real_nonzero": len(real), "L3_O1": len(o1)})
        res[f"I1_tau{tau}"] = {"layers": rows[-1], "profile_real": profile(v512, only=real)}
        print(tau, rows[-1], flush=True)
        print("   ", json.dumps(res[f"I1_tau{tau}"]["profile_real"], ensure_ascii=False)[:700], flush=True)
    H = load_log(P1 / "init_eps000.tri2")
    T = load_log(P1 / "init_eps016.tri2")
    # P = (T − H)/0.16 を倍精度の log で作る（同じ位置は差、ない位置はそのまま）
    mp.mp.prec = 600
    Hm = {}; Tm = {}
    for path, d in ((P1 / "init_eps000.tri2", Hm), (P1 / "init_eps016.tri2", Tm)):
        fmt = None
        with open(path) as f:
            for ln in f:
                s = ln.split()
                if not s:
                    continue
                if s[0] == "FORMAT":
                    fmt = s[1]; continue
                if fmt == "DEC":
                    d[(int(s[0]), int(s[1]), int(s[2]))] = mp.mpf(s[3])
    Pm = {k: (Tm.get(k, 0) - Hm.get(k, 0)) / mp.mpf("0.16") for k in set(Tm) | set(Hm)}
    P = {k: (v < 0, float(mp.log(abs(v), 2))) for k, v in Pm.items() if abs(v) > mp.power(10, -150)}
    res["paper1_H"] = {"nonzero": len(H), "profile": profile(H)}
    res["paper1_P"] = {"nonzero": len(P), "profile": profile(P)}
    print("paper1 H", json.dumps(res["paper1_H"], ensure_ascii=False)[:700], flush=True)
    print("paper1 P", json.dumps(res["paper1_P"], ensure_ascii=False)[:700], flush=True)
    return res, rows


def part_b():
    mp.mp.prec = 1024
    C = red.table()
    on, U = red.outer_basis(C)
    inn, V = red.inner_basis(C)
    Ot = red.build_tables(U); It = red.build_tables(V)
    comb = [((a, al), (b, be), (c, ga), (d, de), vo * vi) for (a, b, c, d, vo) in Ot for (al, be, ga, de, vi) in It]
    Cout = red.expand(C, U); Cin = red.expand(C, V)
    x = {(a, al): mp.mpf(ca * cal) for a, ca in enumerate(Cout) for al, cal in enumerate(Cin) if ca and cal}
    k0 = (on.index("A"), inn.index("p010"))
    x[k0] = x.get(k0, mp.mpf(0)) + mp.mpf(1) / 10000
    m0 = max(abs(v) for v in x.values()); x = {k: v / m0 for k, v in x.items()}
    hist = {}
    alive = {}
    for tau in range(0, 151):
        hist[tau] = {k: (float(mp.log(abs(v), 2)) if v != 0 else None) for k, v in x.items()}
        alive[tau] = sum(1 for v in x.values() if v != 0)
        y = {}
        for ka, kb, kc, kd, vv in comb:
            xa = x.get(ka); xb = x.get(kb); xc = x.get(kc)
            if xa is None or xb is None or xc is None:
                continue
            y[kd] = y.get(kd, mp.mpf(0)) + xa * xb * xc * vv
        m = max(abs(v) for v in y.values())
        x = {k: v / m for k, v in y.items() if v != 0}
    keys = sorted({k for t in hist for k in hist[t]})
    dirs = []
    for k in keys:
        l100 = hist[100].get(k); l150 = hist[150].get(k); l36 = hist[36].get(k); l10 = hist[10].get(k)
        rate = (l150 - l100) / 50 if (l100 is not None and l150 is not None) else None
        dirs.append({"outer": on[k[0]], "inner": inn[k[1]], "log2_tau10": l10, "log2_tau36": l36,
                     "log2_tau100": l100, "log2_tau150": l150,
                     "decay_bits_per_step_100_150": round(rate, 4) if rate is not None else None,
                     "survives_at_150(>2^-30)": (l150 is not None and l150 > -30)})
    surv = [d for d in dirs if d["survives_at_150(>2^-30)"]]
    res = {"total_directions": len(on) * len(inn), "alive_by_tau": {t: alive[t] for t in TAUS},
           "survivors_at_150": [(d["outer"], d["inner"], round(d["log2_tau150"], 3)) for d in surv],
           "n_survivors": len(surv)}
    print("B total", res["total_directions"], "alive", res["alive_by_tau"], "survivors", len(surv), flush=True)
    for d in surv:
        print("   survivor", d["outer"], d["inner"], round(d["log2_tau150"], 3), flush=True)
    return res, dirs


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    a, rows = part_a()
    b, dirs = part_b()
    (OUT / "summary.json").write_text(json.dumps({"A": a, "B": b}, indent=1, ensure_ascii=False, default=str),
                                      encoding="utf-8")
    with open(OUT / "layers.tsv", "w") as f:
        hdr = list(rows[0].keys())
        f.write("\t".join(hdr) + "\n")
        for r in rows:
            f.write("\t".join(str(r[h]) for h in hdr) + "\n")
    with open(OUT / "directions.tsv", "w") as f:
        hdr = list(dirs[0].keys())
        f.write("\t".join(hdr) + "\n")
        for r in dirs:
            f.write("\t".join(str(r[h]) for h in hdr) + "\n")


if __name__ == "__main__":
    main()
