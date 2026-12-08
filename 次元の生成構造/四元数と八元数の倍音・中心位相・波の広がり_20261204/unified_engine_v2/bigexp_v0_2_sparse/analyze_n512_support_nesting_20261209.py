#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N = 512（O8⊗O8⊗O8）の背景生成の走行（run_n512_background_20261208.py）を、256 と 512 ビットの比較で分析する
（2026-12-09）。

添字 i = 64·A + 8·B + a（外側 A、中間 B、内側 a）。種 (0,1,0) は内側 e1。N = 64 では i = 8·B + a。

1. 本物の成分（各状態を自分の最大で割り、同じ位置・同じ符号・log2 の差 64 ビット以内）を XOR の次数 d ごとに数える。
   値の一致 value_agree_log2（両精度を自分の最大で割った値の差の最大の log2）も出す。
2. 入れ子の検定：N = 512 の本物の台 S512 が、
      外側の積表の台 S_O8 = {(A,B,C) : C = A⊕B}（64 組）と、同じ歩の N = 64 の本物の台 S64 の直積
   に等しいかを見る（|S512|、64·|S64|、共通部分、片方だけの数）。N = 64 の走行は bigexp_v0_1 の
   n64_control_bigexp_500（I1・I0、256・512 ビット、同じ初期の作り方）。
3. 対称性の指標（本物の成分の 2 乗の重み）：外側・中間それぞれの G2 不変の 5 型以外の重み、外側の位置 (A,B,C) の
   参加率（一様なら 64）、中間の位置の参加率（64）、内側の型の重み（analyze_n64_symmetry_breaking_seeds の分類）、
   midC の 3 色の参加率（1 重項なら 3）。I0 では内側も G2 不変の 5 型以外の重みを出す。
   さらに「重みが外側 × (中間・内側) に分かれるか」を、外側の位置ごとの (中間・内側) の重みの分け方が外側の位置に
   よらないかで見る（外側の位置ごとに正規化した分布の、全体の分布からの全変動距離の最大）。
使い方：python3 analyze_n512_support_nesting_20261209.py [I1|I0|all]
出力：runs/n512_background_20261208/analysis_nesting_20261209.json、analysis_nesting_20261209.tsv
"""
import importlib.util
import json
import math
import pathlib
import sys
from collections import defaultdict

HERE = pathlib.Path(__file__).resolve().parent
R512 = HERE / "runs" / "n512_background_20261208"
R64 = HERE.parent / "bigexp_v0_1" / "runs" / "n64_control_bigexp_500"
spec = importlib.util.spec_from_file_location("sb", HERE / "analyze_n64_symmetry_breaking_seeds_20261208.py")
sb = importlib.util.module_from_spec(spec)
spec.loader.exec_module(sb)

S_O8 = {(A, B, A ^ B) for A in range(8) for B in range(8)}


def real_support(pa, pb):
    """2 精度の状態 → (本物の成分の dict {位置: 最大との log2 の差}, value_agree_log2)。pb を高い精度とする。"""
    a = sb.load(pa); b = sb.load(pb)
    ta = max(lg for (n, lg) in a.values()); tb = max(lg for (n, lg) in b.values())
    real = {}
    for x, (nb, lb) in b.items():
        if x in a and a[x][0] == nb and abs((lb - tb) - (a[x][1] - ta)) <= 64:
            real[x] = lb - tb
    vd = 0.0
    for x in set(a) | set(b):
        va = ((-1.0 if a[x][0] else 1.0) * 2.0 ** (a[x][1] - ta)) if x in a and a[x][1] - ta > -1000 else 0.0
        vb = ((-1.0 if b[x][0] else 1.0) * 2.0 ** (b[x][1] - tb)) if x in b and b[x][1] - tb > -1000 else 0.0
        vd = max(vd, abs(va - vb))
    return real, (math.log2(vd) if vd > 0 else -1100.0), len(a), len(b)


def tv_max(groups):
    """groups: 外側の位置 → {(中間・内側の位置): 重み}。各外側の位置で正規化した分布と全体の分布との全変動距離の最大。"""
    tot = defaultdict(float)
    for g in groups.values():
        for k, w in g.items():
            tot[k] += w
    s = sum(tot.values())
    if s == 0:
        return None
    p = {k: w / s for k, w in tot.items()}
    worst = 0.0
    for g in groups.values():
        sg = sum(g.values())
        if sg == 0:
            continue
        keys = set(p) | set(g)
        worst = max(worst, 0.5 * sum(abs(g.get(k, 0.0) / sg - p.get(k, 0.0)) for k in keys))
    return worst


def analyze(cond):
    d256 = R512 / f"{cond}_prec256" / "states"; d512 = R512 / f"{cond}_prec512" / "states"
    e256 = R64 / f"{cond}_prec256" / "states"; e512 = R64 / f"{cond}_prec512" / "states"
    taus = sorted(int(f.stem.split("_")[-1]) for f in d512.glob("state_tau_*.tri2") if (d256 / f.name).exists())
    rows = []
    for tau in taus:
        name = f"state_tau_{tau:06d}.tri2"
        real, vag, na, nb = real_support(d256 / name, d512 / name)
        row = {"cond": cond, "tau": tau, "value_agree_log2": round(vag, 1), "engine_nz_256": na, "engine_nz_512": nb,
               "real": len(real)}
        for d in range(8):
            c = sum(1 for (i, j, k) in real if ((i ^ j ^ k) & 7) == d and ((i ^ j ^ k) >> 3) == 0)
            if c:
                row[f"real_d{d}"] = c
        row["real_d_outside_inner"] = sum(1 for (i, j, k) in real if (i ^ j ^ k) >> 3)
        # 入れ子の検定
        if (e512 / name).exists() and (e256 / name).exists():
            r64, vag64, _, _ = real_support(e256 / name, e512 / name)
            S64 = set(r64)
            pred = {(64 * A + p, 64 * B + q, 64 * C + r) for (A, B, C) in S_O8 for (p, q, r) in S64}
            S = set(real)
            row.update({"N64_real": len(S64), "N64_value_agree_log2": round(vag64, 1), "pred_64xS64": len(pred),
                        "common": len(S & pred), "only_N512": len(S - pred), "only_pred": len(pred - S)})
        # 対称性の指標
        W = {x: (2.0 ** (2 * lg) if lg > -500 else 0.0) for x, lg in real.items()}
        tot = sum(W.values())
        if tot == 0:
            # 2 精度で一致する成分が 1 つもない（または全部が最大から 500 ビット以上小さい）歩。値の一致の外なので記録だけ残す
            rows.append(row)
            print(json.dumps(row, ensure_ascii=False), flush=True)
            continue
        pos_o = defaultdict(float); pos_m = defaultdict(float); ic = defaultdict(float); color = defaultdict(float)
        oc_o = defaultdict(float); oc_m = defaultdict(float); oc_i = defaultdict(float)
        groups = defaultdict(lambda: defaultdict(float))
        for (i, j, k), w in W.items():
            A, B, C = i >> 6, j >> 6, k >> 6
            P, Q, R = (i >> 3) & 7, (j >> 3) & 7, (k >> 3) & 7
            a, b, c = i & 7, j & 7, k & 7
            pos_o[(A, B, C)] += w; pos_m[(P, Q, R)] += w
            oc_o[sb.outer_class(A, B, C)] += w; oc_m[sb.outer_class(P, Q, R)] += w; oc_i[sb.outer_class(a, b, c)] += w
            cl = sb.inner_class(a, b, c); ic[cl] += w
            if cl == "midC":
                color[a // 2] += w
            groups[(A, B, C)][(P, Q, R, a, b, c)] += w
        row.update({"PR_outer": round(sb.pr(list(pos_o.values())), 3), "PR_middle": round(sb.pr(list(pos_m.values())), 3),
                    "outer_nonG2": oc_o["outerOther"] / tot, "middle_nonG2": oc_m["outerOther"] / tot,
                    "inner_nonG2": oc_i["outerOther"] / tot,
                    "PR_color_midC": round(sb.pr(list(color.values())), 4),
                    "colored": (ic["Plike"] + ic["otherColored"]) / tot,
                    "inner_class": {k: round(v / tot, 6) for k, v in sorted(ic.items()) if v / tot > 1e-30},
                    "factorization_TV_max": tv_max(groups)})
        rows.append(row)
        print(json.dumps({k: v for k, v in row.items() if k != "inner_class"}, ensure_ascii=False), flush=True)
    return rows


def top_cells():
    """診断（2026-12-09 追加）：I1・512 ビットの各歩で、状態の最大からの log2 の差のヒストグラム（10 ビット幅、−200 まで）と、
    大きい順の 24 成分（位置、外側・中間・内側の型、XOR の次数）を出す。τ ≈ 50 以降に重みが少数の成分に集まる
    （value_agree が −880 以下になり、midC の重みが 0 になる）ことの中身を見るため。
    出力：runs/n512_background_20261208/top_cells_20261209.json"""
    out = {}
    d512 = R512 / "I1_prec512" / "states"
    for f in sorted(d512.glob("state_tau_*.tri2")):
        tau = int(f.stem.split("_")[-1])
        s = sb.load(f)
        top = max(lg for (n, lg) in s.values())
        hist = defaultdict(int)
        for (n, lg) in s.values():
            r = lg - top
            hist[max(-200, int(math.floor(r / 10)) * 10)] += 1
        best = sorted(s.items(), key=lambda kv: -kv[1][1])[:24]
        cells = []
        for (i, j, k), (neg, lg) in best:
            A, B, C = i >> 6, j >> 6, k >> 6
            P, Q, R = (i >> 3) & 7, (j >> 3) & 7, (k >> 3) & 7
            a, b, c = i & 7, j & 7, k & 7
            cells.append({"ijk": [i, j, k], "outer": [A, B, C], "middle": [P, Q, R], "inner": [a, b, c],
                          "outer_cls": sb.outer_class(A, B, C), "middle_cls": sb.outer_class(P, Q, R),
                          "inner_cls": sb.inner_class(a, b, c), "rel_log2": round(lg - top, 3), "neg": neg})
        out[tau] = {"n": len(s), "hist_rel_log2_bin10": dict(sorted(hist.items(), reverse=True)), "top24": cells}
        print(tau, len(s), dict(sorted(hist.items(), reverse=True)), flush=True)
        for c in cells[:8]:
            print("   ", c, flush=True)
    (R512 / "top_cells_20261209.json").write_text(json.dumps(out, indent=1, ensure_ascii=False), encoding="utf-8")


def plateau(cond="I1"):
    """診断（2026-12-09 追加）：各歩で、状態の最大から 20 ビット以内の成分（「主な成分」）の形を数える。
    各精度（256・512）それぞれで出し、主な成分の集合が 2 精度で同じかも見る。
    数えるもの：主な成分の数、中の脚 j の値の種類、j の外側・中間・内側の桁の種類、i⊕k の種類、
    (外側の型, 中間の型, 内側の型) の組ごとの数、外側の位置 (A,B,C) の種類の数、中間の位置の種類の数、内側の位置の種類。
    出力：runs/n512_background_20261208/plateau_<cond>_20261209.json"""
    out = {}
    d = {p: R512 / f"{cond}_prec{p}" / "states" for p in (256, 512)}
    taus = sorted(int(f.stem.split("_")[-1]) for f in d[512].glob("state_tau_*.tri2") if (d[256] / f.name).exists())
    for tau in taus:
        row = {}
        sets = {}
        for p in (256, 512):
            s = sb.load(d[p] / f"state_tau_{tau:06d}.tri2")
            top = max(lg for (n, lg) in s.values())
            main_ = [x for x, (n, lg) in s.items() if lg - top > -20]
            sets[p] = set(main_)
            cls = defaultdict(int)
            for (i, j, k) in main_:
                cls[f"{sb.outer_class(i >> 6, j >> 6, k >> 6)}|{sb.outer_class((i >> 3) & 7, (j >> 3) & 7, (k >> 3) & 7)}|"
                    f"{sb.inner_class(i & 7, j & 7, k & 7)}"] += 1
            row[f"p{p}"] = {
                "n_main": len(main_),
                "j_values": sorted({j for (i, j, k) in main_})[:20], "n_j_values": len({j for (i, j, k) in main_}),
                "i_xor_k_values": sorted({i ^ k for (i, j, k) in main_})[:20],
                "n_outer_pos": len({(i >> 6, j >> 6, k >> 6) for (i, j, k) in main_}),
                "n_middle_pos": len({((i >> 3) & 7, (j >> 3) & 7, (k >> 3) & 7) for (i, j, k) in main_}),
                "inner_pos": sorted({(i & 7, j & 7, k & 7) for (i, j, k) in main_})[:40],
                "class_counts": dict(sorted(cls.items(), key=lambda kv: -kv[1])),
            }
        row["same_main_set"] = sets[256] == sets[512]
        out[tau] = row
        print(tau, json.dumps(row, ensure_ascii=False)[:900], flush=True)
    (R512 / f"plateau_{cond}_20261209.json").write_text(json.dumps(out, indent=1, ensure_ascii=False, default=str),
                                                        encoding="utf-8")


def main():
    which = sys.argv[1] if len(sys.argv) > 1 else "all"
    if which == "top":
        return top_cells()
    if which in ("plateauI1", "plateauI0"):
        return plateau(which[-2:])
    conds = ["I1", "I0"] if which == "all" else [which]
    res = {}
    for c in conds:
        res[c] = analyze(c)
    outj = R512 / "analysis_nesting_20261209.json"
    old = json.loads(outj.read_text(encoding="utf-8")) if outj.exists() else {}
    old.update(res)
    outj.write_text(json.dumps(old, indent=1, ensure_ascii=False), encoding="utf-8")
    rows = [r for c in old for r in old[c]]
    keys = []
    for r in rows:
        for k in r:
            if k != "inner_class" and k not in keys:
                keys.append(k)
    with open(R512 / "analysis_nesting_20261209.tsv", "w") as f:
        f.write("\t".join(keys) + "\n")
        for r in rows:
            f.write("\t".join(str(r.get(k, "")) for k in keys) + "\n")


if __name__ == "__main__":
    main()
