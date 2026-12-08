#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""run_n64_symmetry_breaking_seeds_20261208.py の走行を分析する（2026-12-08）。

各条件（base・C4・C8・L4・CL4）・保存した各歩で、256 と 512 ビットで一致する本物の成分だけを使う
（各状態を自分の最大で割り、同じ位置・同じ符号・log2 の差 64 ビット以内）。重みは成分の 2 乗の和の割合。
内側の分類（3 本の脚の色の対 I = a // 2、0 = ℂ = {e0,e1}）：
  1 重項の型：pureC（000）、edgeC（0II・II0）、midC（I0I）、eps（3 本とも違う色）
  色を持つ型：Plike（I J I で J ≠ 0、J ≠ I。論文 1 の追加状態 P と同じ型＝真ん中の脚が別の色）、
              otherColored（それ以外。例：I I J、0 I J など）
外側の分類（3 本の脚 A, B, C）：G2 不変の型 A0（000）・B1（0jj）・B2（j0j）・B3（jj0）・Phi（3 本とも違う虚単位）と、
  それ以外 outerOther（G2 を破った型）。
出すもの：
  - XOR の次数 d の重み
  - 内側の分類の重み、midC の 3 つの色の重み（色の参加率、1 重項なら 3）
  - 外側の位置 (A,B,C) ごとの重みの参加率 PR_out（積表の台に一様なら 64）、外側の分類の重み
  - 色を持つ型（Plike＋otherColored）の重みと、その外側の参加率（局在していれば小さい）
  - 「粒子的」な成分：色を持ち、かつ外側の分類が outerOther のもの の重み
出力：runs/n64_symmetry_breaking_seeds_20261208/analysis.json と analysis_series.tsv
"""
import json
import math
import pathlib
from collections import defaultdict

HERE = pathlib.Path(__file__).resolve().parent
RUN = HERE / "runs" / "n64_symmetry_breaking_seeds_20261208"
CONDS = ("base", "C4", "C8", "L4", "CL4")


def load(path):
    """位置 → (符号, |値| の log2)。log2 は状態の中の相対値として使う。長い走行では 2 進の指数が 10^308 を超える桁になり
    倍精度に入らないので、まず全成分の指数（整数）を読み、その状態の最大の指数 emax を引いてから倍精度に直す
    （2026-12-08 修正。最初は最初の成分の指数を基準にしていたが、それが極端に小さい成分だと大きい成分が頭打ちになる誤りが
    あったので、最大を基準に改めた）。emax からの差が −10^6 ビットより小さい成分は −10^6 とする（重みとしては 0）。"""
    raw = []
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
            lead = (ip or "0") + fp[:14]
            mant = int(lead, 16) / 16 ** (len(lead) - len(ip or "0"))
            raw.append(((int(s[0]), int(s[1]), int(s[2])), neg, math.log2(mant), int(s[4]) + 4 * ex))
    if not raw:
        return {}
    emax = max(e for (_, _, _, e) in raw)
    out = {}
    for key, neg, ml, e in raw:
        de = e - emax
        de = -10 ** 6 if de < -10 ** 6 else de
        out[key] = (neg, ml + float(de))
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
        return "eps"
    if I == K and J != 0 and J != I:
        return "Plike"
    return "otherColored"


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
    return "outerOther"


def pr(ws):
    s1 = sum(ws); s2 = sum(w * w for w in ws)
    return s1 * s1 / s2 if s2 > 0 else 0.0


def analyze(v512, v256):
    t5 = max(lg for (n, lg) in v512.values()); t2 = max(lg for (n, lg) in v256.values())
    real = [x for x in v512 if x in v256 and v512[x][0] == v256[x][0]
            and abs((v512[x][1] - t5) - (v256[x][1] - t2)) <= 64]
    W = {}
    for x in real:
        rel = v512[x][1] - t5
        W[x] = 2.0 ** (2 * rel) if rel > -500 else 0.0
    tot = sum(W.values())
    # 値の一致：両精度の状態を自分の最大で割った値の差の最大（log2）。台の一致とは別に、結果が精度によらない範囲を判定する
    keys = set(v512) | set(v256)
    def val(v, x, t):
        if x not in v:
            return 0.0
        rel = v[x][1] - t
        return (-1.0 if v[x][0] else 1.0) * (2.0 ** rel if rel > -1000 else 0.0)
    vdiff = max(abs(val(v512, x, t5) - val(v256, x, t2)) for x in keys)
    value_agree_log2 = math.log2(vdiff) if vdiff > 0 else -1100.0
    d_w = defaultdict(float); ic_w = defaultdict(float); oc_w = defaultdict(float); color = defaultdict(float)
    pos_all = defaultdict(float); pos_col = defaultdict(float); particle = 0.0
    for (i, j, k), w in W.items():
        a, b, c = i % 8, j % 8, k % 8
        A, B, C = i // 8, j // 8, k // 8
        ic = inner_class(a, b, c); oc = outer_class(A, B, C)
        d_w[i ^ j ^ k] += w; ic_w[ic] += w; oc_w[oc] += w
        pos_all[(A, B, C)] += w
        if ic == "midC":
            color[a // 2] += w
        if ic in ("Plike", "otherColored"):
            pos_col[(A, B, C)] += w
            if oc == "outerOther":
                particle += w
    f = lambda d: {str(k): v / tot for k, v in sorted(d.items(), key=lambda kv: -kv[1]) if v / tot > 0}
    colored = (ic_w["Plike"] + ic_w["otherColored"]) / tot
    return {
        "n_real": len(real), "n_engine": len(v512), "value_agree_log2": value_agree_log2,
        "weight_by_d": f(d_w), "inner_class": f(ic_w), "outer_class": f(oc_w),
        # midC の重みがすべて 2^-1000 未満（倍精度で 0）になる歩では空にする（2026-12-09、グリッドの分析で 0 除算が出たため）
        "color_weights_midC": ({str(k): v / sum(color.values()) for k, v in sorted(color.items())}
                               if sum(color.values()) > 0 else {}),
        "PR_color_midC": pr(list(color.values())),
        "PR_out_all": pr(list(pos_all.values())), "n_outer_positions": len(pos_all),
        "colored_weight": colored,
        "PR_out_colored": pr(list(pos_col.values())), "n_outer_positions_colored": len(pos_col),
        "particle_like_weight(colored_and_outerOther)": particle / tot,
    }


def main():
    res = {}
    rows = []
    for name in CONDS:
        d5 = RUN / f"{name}_p512" / "states"; d2 = RUN / f"{name}_p256" / "states"
        if not d5.exists() or not d2.exists():
            continue
        for f in sorted(d5.glob("state_tau_*.tri2")):
            tau = int(f.stem.split("_")[-1])
            g = d2 / f.name
            if not g.exists():
                continue
            r = analyze(load(f), load(g))
            res[f"{name}_tau{tau}"] = r
            row = {"cond": name, "tau": tau, "n_real": r["n_real"], "value_agree_log2": round(r["value_agree_log2"], 1),
                   "colored_weight": f"{r['colored_weight']:.3e}",
                   "PR_out_all": round(r["PR_out_all"], 3), "PR_color_midC": round(r["PR_color_midC"], 4),
                   "PR_out_colored": round(r["PR_out_colored"], 3),
                   "particle_like": f"{r['particle_like_weight(colored_and_outerOther)']:.3e}",
                   "outerOther": f"{r['outer_class'].get('outerOther', 0):.3e}",
                   "Plike": f"{r['inner_class'].get('Plike', 0):.3e}"}
            rows.append(row)
            print(row, flush=True)
    (RUN / "analysis.json").write_text(json.dumps(res, indent=1, ensure_ascii=False), encoding="utf-8")
    if rows:
        with open(RUN / "analysis_series.tsv", "w") as f:
            hdr = list(rows[0].keys())
            f.write("\t".join(hdr) + "\n")
            for r in rows:
                f.write("\t".join(str(r[h]) for h in hdr) + "\n")


if __name__ == "__main__":
    main()
