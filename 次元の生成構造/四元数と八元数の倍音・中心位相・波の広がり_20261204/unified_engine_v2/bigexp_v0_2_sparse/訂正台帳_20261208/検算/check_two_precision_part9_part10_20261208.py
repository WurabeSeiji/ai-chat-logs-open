#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Part IX（64D、κ 混合）と Part X（J3(O)、κ 混合）について、v2.0（12/6）で保存された 256 ビットと 512 ビットの走行が、
どの歩まで一致しているかを確かめる（2026-12-08、訂正台帳の検算 2）。比べのために I1・I0（N = 64、純粋な Tri）も同じ方法で見る。

■ 注意（実行して分かったこと）：純粋な Tri（κ = 1）では Tri(cM) = c³ Tri(M) なので、状態の「全体の大きさ」の丸めの差は
  1 歩で厳密に 3 倍になる（log2 で 1 歩 log2 3 ≈ 1.585 ビット）。norm_log2 と k_tri は全体の大きさを含む量なので、
  純粋な Tri ではこの差が先に見える。状態の「形」（自分の最大で割った値）が一致しているかは、保存状態の比べ (b) で見る。
  走行記録の差の 1 歩あたりの倍率（中央値）が 3.000 なら、その差は全体の大きさの差である。

■ 方法（新しい走行はしない。保存済みのものを読むだけ）
  (a) 走行記録 trajectory.tsv（各歩）：エンジンは毎歩、状態を 2 の冪で割って最大の成分の指数を 0 にそろえてから保存・記録する。
      記録の norm_log2 は「最大の成分を 2^0 の桁にそろえた状態」の log2 ||M||₂ で、状態の大きさの付け方によらない
      （各状態を自分の最大で割って比べるのと同じ考え方の 1 つの数）。256 と 512 の norm_log2 の差 |Δ| を各歩で求め、
      |Δ| が 1e-12・1e-6・1e-2 を初めて超える歩と、2 の冪の倍率 k_tri（κ 混合では k_mix も）が初めて食い違う歩を出す。
      norm_log2 は倍精度で書かれているので、|Δ| は 1e-15 程度より下は読めない。
  (b) 保存状態（ある歩だけ）：各状態を自分の最大の |値| で割ってから、成分ごとに比べる（tri_state_reader_20261208.compare_relative）。
      今日の分析 truerel と同じ判定（同じ位置・同じ符号・最大との log2 の差が 64 ビット以内）を満たす成分の数と、
      倍精度で読める値の差（相対 L2）を出す。
■ 対象
  - I1：bigexp_v0_1/runs/n64_control_bigexp_500/I1_prec256・512（τ = 0〜500、保存状態は 16 歩）
  - Part IX フル 64D：bigexp_v0_1/runs/n64_groupB/part9_64d_k{0.6340,0.6395,0.6440}_p{256,512}
      （O8⊗O8 + 種 (0,1,0) = 5/100、κ 混合、200 歩。保存状態は τ = 0, 199, 200。Part IX 本文の τ = 800 の走行は保存されていない）
  - Part X：bigexp_v0_1/runs/deferred_A3_part10_cp/gen1_{u,d}_k*_p{256,512}（τ = 60、保存状態は τ = 60）と
      gen3_u_k*_p{256,512}（τ = 400、保存状態は τ = 400。κ = 0.50 は 512 ビットの走行が無い）
出力：check_two_precision_part9_part10_20261208_output.txt（標準出力）、check_two_precision_part9_part10_20261208.json
"""
import json
import math
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import tri_state_reader_20261208 as rd  # noqa: E402

V2 = HERE.parents[2]
OLD = V2 / "bigexp_v0_1" / "runs"
THRESH = (1e-12, 1e-6, 1e-2)


def traj_compare(da, db):
    ta = rd.load_traj(da / "trajectory.tsv")
    tb = rd.load_traj(db / "trajectory.tsv")
    taus = sorted(set(ta) & set(tb))
    first = {str(t): None for t in THRESH}
    first_k = None
    series = []
    maxd = 0.0
    for t in taus:
        a, b = ta[t], tb[t]
        try:
            na, nb = float(a["norm_log2"]), float(b["norm_log2"])
        except ValueError:
            continue
        d = abs(na - nb) if (math.isfinite(na) and math.isfinite(nb)) else float("inf")
        maxd = max(maxd, d)
        kd = (a["k_tri"] != b["k_tri"]) or (a.get("k_mix") != b.get("k_mix"))
        if kd and first_k is None:
            first_k = t
        for th in THRESH:
            if first[str(th)] is None and d > th:
                first[str(th)] = t
        series.append((t, d))
    # |Δ| の育ち方：|Δ| が初めて 1e-2 を超える歩より前で、1e-14 < |Δ| < 1e-3 の点について
    # log10|Δ| を τ に対して直線で当てはめた傾き（桁/歩）。離れた後のゆらぎは当てはめに入れない。
    t_end = first[str(1e-2)] if first[str(1e-2)] is not None else float("inf")
    pts = [(t, math.log10(d)) for (t, d) in series if 1e-14 < d < 1e-3 and t < t_end]
    slope = None
    if len(pts) >= 3:
        n = len(pts)
        mx = sum(p[0] for p in pts) / n
        my = sum(p[1] for p in pts) / n
        sxx = sum((p[0] - mx) ** 2 for p in pts)
        if sxx > 0:
            slope = sum((p[0] - mx) * (p[1] - my) for p in pts) / sxx
    # 1 歩あたりの倍率：|Δ(τ+1)| / |Δ(τ)|（同じ区間）の中央値。純粋な Tri（κ = 1）は 3 次の斉次式なので、
    # 全体の大きさ（スケール）の丸めの差は 1 歩で厳密に 3 倍になる（Tri(cM) = c³ Tri(M) → log2 の差は 3 倍）。
    # この倍率が 3 なら、記録の差は「形」ではなく「全体の大きさ」の差である。
    dmap = dict(series)
    ratios = sorted(dmap[t + 1] / dmap[t] for (t, d) in series
                    if t + 1 in dmap and 1e-14 < d < 1e-3 and dmap[t + 1] > 0 and t < t_end)
    ratio_median = ratios[len(ratios) // 2] if ratios else None
    return {
        "tau_last": taus[-1] if taus else None,
        "step_ratio_median": ratio_median,
        "first_tau_absdiff_gt": first,
        "first_tau_k_differs": first_k,
        "max_absdiff_norm_log2": maxd,
        "growth_log10_per_step": slope,
        "growth_bits_per_step": (slope * math.log2(10)) if slope is not None else None,
        "fit_points": len(pts),
        "absdiff_at": {str(t): d for (t, d) in series if t in (10, 20, 30, 40, 50, 60, 80, 100, 120, 140, 150, 160, 170,
                                                              180, 190, 199, 200, 250, 300, 350, 400, 500)},
    }


def state_compare(da, db):
    out = {}
    sa_dir, sb_dir = da / "states", db / "states"
    if not sa_dir.exists() or not sb_dir.exists():
        return out
    names = sorted(f.name for f in sa_dir.glob("state_tau_*.tri2") if (sb_dir / f.name).exists())
    for nm in names:
        t = int(nm.split("_")[-1].split(".")[0])
        c = rd.compare_relative(rd.load_state(sa_dir / nm), rd.load_state(sb_dir / nm))
        out[str(t)] = c
    return out


def show(label, tr, sc):
    f = tr["first_tau_absdiff_gt"]
    g = tr["growth_bits_per_step"]
    print(f"{label:<26} 歩数 {tr['tau_last']:>4}  k が初めて食い違う歩 {str(tr['first_tau_k_differs']):>5}  "
          f"|Δnorm_log2| > 1e-12: {str(f['1e-12']):>5}  > 1e-6: {str(f['1e-06']):>5}  > 1e-2: {str(f['0.01']):>5}  "
          f"最大 {tr['max_absdiff_norm_log2']:.2e}  育ち方 {('%.2f ビット/歩' % g) if g is not None else '—'}"
          f"  1 歩の倍率（中央値）{('%.3f' % tr['step_ratio_median']) if tr['step_ratio_median'] is not None else '—'}")
    for t, c in sc.items():
        print(f"{'':<26}   保存状態 τ={t:>4}: 成分 {c['n_a']}/{c['n_b']}（和集合 {c['n_union']}）、判定を満たす {c['n_match_rule']}、"
              f"値の相対差 {c['rel_l2_diff']:.2e}、最大差 {c['max_abs_diff']:.2e}")


def main():
    res = {}
    print("■ I1（N = 64、純粋な Tri、種 1/10000）— 比べの基準")
    da, db = OLD / "n64_control_bigexp_500" / "I1_prec256", OLD / "n64_control_bigexp_500" / "I1_prec512"
    tr, sc = traj_compare(da, db), state_compare(da, db)
    show("I1", tr, sc)
    res["I1"] = {"traj": tr, "states": sc}
    print("■ I0（N = 64、純粋な Tri、種なし）— 全体の大きさの差だけが育つ例")
    da, db = OLD / "n64_control_bigexp_500" / "I0_prec256", OLD / "n64_control_bigexp_500" / "I0_prec512"
    tr, sc = traj_compare(da, db), state_compare(da, db)
    show("I0", tr, sc)
    res["I0"] = {"traj": tr, "states": sc}

    print()
    print("■ Part IX フル 64D（O8⊗O8 + 種 5/100、κ 混合、v2.0 は 200 歩まで。Part IX の τ = 800 の走行は保存なし）")
    for k in ("0.6340", "0.6395", "0.6440"):
        da, db = OLD / "n64_groupB" / f"part9_64d_k{k}_p256", OLD / "n64_groupB" / f"part9_64d_k{k}_p512"
        tr, sc = traj_compare(da, db), state_compare(da, db)
        show(f"Part IX 64D κ={k}", tr, sc)
        res[f"part9_64d_k{k}"] = {"traj": tr, "states": sc}

    print()
    print("■ Part X（J3(O)、N = 27、κ 混合、v2.0 の追試 A3）")
    base = OLD / "deferred_A3_part10_cp"
    names = sorted({p.name.rsplit("_p", 1)[0] for p in base.iterdir() if p.is_dir()})
    for nm in names:
        da, db = base / f"{nm}_p256", base / f"{nm}_p512"
        if not (da.exists() and db.exists()):
            print(f"{nm:<26} 2 精度の片方が無い（{'256' if da.exists() else '—'} / {'512' if db.exists() else '—'}）。比べられない")
            res[nm] = {"missing": True}
            continue
        tr, sc = traj_compare(da, db), state_compare(da, db)
        show(nm, tr, sc)
        res[nm] = {"traj": tr, "states": sc}

    out = HERE / "check_two_precision_part9_part10_20261208.json"
    out.write_text(json.dumps(res, ensure_ascii=False, indent=1), encoding="utf-8")
    print()
    print("保存：", out.name)


if __name__ == "__main__":
    main()
