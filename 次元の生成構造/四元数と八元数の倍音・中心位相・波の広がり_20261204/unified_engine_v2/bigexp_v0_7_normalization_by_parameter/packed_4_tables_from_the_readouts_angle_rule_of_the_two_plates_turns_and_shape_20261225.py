#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""読出し（readout.tsv、第 2 版）から表を作る：乱れを入れた走行で、角はどの規則で進んでいるか、形は保たれているか。2026-12-25
計画: 実験計画_ギチギチの段に回転を入れた状態_角23over124_…_20261225.md（6 節の予想 2・3）
見るもの（回転の段がある走行について。角は 1 周に対する割合）:
  1 板 2 枚の角 a0, a1 の規則。手計算：板が回転だけなら q_j' = (q_0² + q_1²) q_j なので、a0' = 2 a0 + a1、a1' = a0 + 2 a1（1 周を法として）。
    走行の毎歩について、読んだ角とこの規則との差の大きさを求める。あわせて、単純な 3 倍則 a0' = 3 a0 との差も求める。
  2 板の角の差 a1 − a0 は、規則では変わらない。走行での最小と最大。
  3 和 a0 + a1 は 1 歩に 3 倍。巻き数（readout.tsv の turns）と、240 歩での式の巻き数。
  4 形：回転でない成分の割合、固い段の向きのずれ、段の掛け算の外の割合の、最初の値・最大・最後の値。
出力: runs/packed_rotating_levels_20261225/tables/angle_rule_and_shape_stage_<段階>.tsv、angle_rule_and_shape.txt
使い方: python3 <このファイル> <段階> [<段階> ...]
"""
import csv, importlib, sys
import mpmath as mp
P = importlib.import_module("packed_lib_product_states_of_2x2x2_levels_state_files_engine_and_readout_20261225"); P2 = importlib.import_module("packed_2_run_the_engine_and_read_every_saved_step_rotating_levels_in_the_packed_state_20261225")
mp.mp.prec = 1200; half = mp.mpf(1) / 2; near = lambda x: abs((x + half) % 1 - half); lg = lambda x: float("-inf") if x == 0 else float(mp.log(x, 2)); num = lambda v: float("-inf") if v == "-inf" else float(v)


def one(c):
    d = P.OUT / P2.name(c); f = d / "readout.tsv"
    if not f.exists():
        return None
    R = list(csv.DictReader(open(f), delimiter="\t")); rec = dict(run=P2.name(c), steps=len(R) - 1)
    if R[0]["angle_plate0"] != "none":
        a0 = [mp.mpf(r["angle_plate0"]) for r in R]; a1 = [mp.mpf(r["angle_plate1"]) for r in R]; n = len(R) - 1
        rule = max(max(near(a0[t + 1] - 2 * a0[t] - a1[t]), near(a1[t + 1] - a0[t] - 2 * a1[t])) for t in range(n)); triple = max(near(a0[t + 1] - 3 * a0[t]) for t in range(n)); dif = [near(y - x) for x, y in zip(a0, a1)]
        rec.update(max_log2_distance_from_the_rule_of_two_plates=round(lg(rule), 2), max_log2_distance_from_plain_tripling=round(lg(triple), 2), log2_plate_angle_difference_min=round(lg(min(dif)), 3), log2_plate_angle_difference_max=round(lg(max(dif)), 3),
                   first_step_more_than_1_deg_from_the_formula=next((int(r["tau"]) for r in R if num(r["log2_angle_minus_formula"]) > lg(mp.mpf(1) / 360)), "none"), turns_at_the_end=R[-1]["turns"])
    else:
        rec.update(max_log2_distance_from_the_rule_of_two_plates="none", max_log2_distance_from_plain_tripling="none", log2_plate_angle_difference_min="none", log2_plate_angle_difference_max="none", first_step_more_than_1_deg_from_the_formula="none", turns_at_the_end="none")
    for k, h in (("log2_share_not_rotation", "share_not_rotation"), ("log2_one_minus_overlap_level1", "level1_off"), ("log2_one_minus_overlap_ones", "ones_off"), ("log2_share_outside_the_product", "share_outside_the_product"), ("log2_change_of_that_share_in_the_last_sweep", "change_in_the_last_sweep")):
        v = [num(r[k]) for r in R if r[k] != "none"]; rec.update({f"log2_{h}_start": round(v[0], 2) if v else "none", f"log2_{h}_max": round(max(v), 2) if v else "none", f"log2_{h}_end": round(v[-1], 2) if v else "none"})
    return rec


if __name__ == "__main__":
    T = P.OUT / "tables"; T.mkdir(parents=True, exist_ok=True); txt = []
    for st in sys.argv[1:]:
        R = [r for r in (one(c) for c in P2.STAGES[st]) if r]; (T / f"angle_rule_and_shape_stage_{st}.tsv").write_text("\t".join(R[0]) + "\n" + "\n".join("\t".join(str(v) for v in r.values()) for r in R) + "\n"); txt.append(f"stage {st}: {len(R)} of {len(P2.STAGES[st])} runs read")
        for r in R:
            txt.append(f"  {r['run']}: rule of two plates {r['max_log2_distance_from_the_rule_of_two_plates']}, plain tripling {r['max_log2_distance_from_plain_tripling']}, plate difference {r['log2_plate_angle_difference_min']}..{r['log2_plate_angle_difference_max']}, 1 deg at {r['first_step_more_than_1_deg_from_the_formula']}, turns {r['turns_at_the_end']}; not rotation {r['log2_share_not_rotation_start']}/{r['log2_share_not_rotation_max']}/{r['log2_share_not_rotation_end']}; level 1 {r['log2_level1_off_start']}/{r['log2_level1_off_max']}/{r['log2_level1_off_end']}; ones {r['log2_ones_off_start']}/{r['log2_ones_off_max']}/{r['log2_ones_off_end']}; outside {r['log2_share_outside_the_product_start']}/{r['log2_share_outside_the_product_max']}/{r['log2_share_outside_the_product_end']}")
    print("\n".join(txt)); (T / f"angle_rule_and_shape_stages_{'_'.join(sys.argv[1:])}.txt").write_text("\n".join(txt) + "\n")
