#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N = 64（O8⊗O8）で、対称性を破る種を置かずに長く走らせ、有限の分解能（丸め）から色（内側 SU(3)）と
位置（外側 G2）の対称性が自発的に破れるか、破れた後の構造が精度によらないかを調べる（2026-12-08）。

条件：
  I1：論文 1 の背景生成（O8xO8 ＋ 種 (0,1,0) = 1/10000）
  I0：O8xO8 だけ（種なし）
各 256 ビットと 512 ビットで 5,000 歩、10 スレッド。保存する歩は SAVE。
厳密な計算では I1 は外側 G2 × 内側 SU(3)、I0 は外側 G2 × 内側 G2 を永久に保つ（証明済み）。破れが起きるなら、その
種は丸めの差である。破れる向き（どの色・どの位置）は精度で違ってよいが、破れた後の構造が精度によらなければ、
自発的対称性の破れと読める。

使い方：
  python3 run_n64_spontaneous_long_20261208.py run      … 走行（完了済みの同じ引数の走行は飛ばす）
  python3 run_n64_spontaneous_long_20261208.py analyze  … 分析（各精度で単独に指標を出す）
指標（各走行・各保存歩、成分の 2 乗の重み）：
  外側の参加率 PR_out（積表の台に一様なら 64）、外側の G2 不変の型以外の重み、midC（ℂ が真ん中の脚、端の 2 本が
  同じ色）の 3 色の参加率 PR_color（1 重項 3、1 色 1）、色を持つ成分（1 重項の型以外）の重み、粒子的な成分
  （色を持ち、かつ外側の型が G2 不変以外）の重み、状態の最大から 2^-60 以内の成分の数。
  I0 では内側も G2 不変なので、内側の型は「内側の G2 不変の型以外」の重みも出す（内側の型の数え方は外側と同じ）。
出力：runs/n64_spontaneous_long_20261208/（各走行、analysis_series.tsv、analysis.json、実行記録）
"""
import importlib.util
import json
import math
import pathlib
import subprocess
import sys
import time
from collections import defaultdict

HERE = pathlib.Path(__file__).resolve().parent
ENGINE = HERE / "tri_bigexp_sparse_engine"
OUT = HERE / "runs" / "n64_spontaneous_long_20261208"
STEPS = 5000
SAVE = ",".join(str(t) for t in sorted(set([0, 1, 2, 3, 5, 10, 20, 30, 36, 45, 60, 80] + list(range(100, 1001, 50))
                                          + list(range(1250, 5001, 250)))))
CONDS = {"I1": ["--init", "O8xO8", "--seed", "0,1,0,1/10000"], "I0": ["--init", "O8xO8"]}
PRECS = (256, 512)

spec = importlib.util.spec_from_file_location("sb", HERE / "analyze_n64_symmetry_breaking_seeds_20261208.py")
sb = importlib.util.module_from_spec(spec)
spec.loader.exec_module(sb)


def run():
    OUT.mkdir(parents=True, exist_ok=True)
    log_p = OUT / "run_log.json"
    log = json.loads(log_p.read_text(encoding="utf-8")) if log_p.exists() else {}
    for name, base in CONDS.items():
        for prec in PRECS:
            od = OUT / f"{name}_p{prec}"
            args = base + ["--prec", str(prec), "--steps", str(STEPS), "--threads", "10", "--save-steps", SAVE,
                           "--out-dir", str(od)]
            meta = od / "run_meta.json"; done = od / "run_args.json"
            if meta.exists() and done.exists() and json.loads(done.read_text()) == args \
                    and json.loads(meta.read_text()).get("stopped_reason") == "completed":
                print("skip", name, prec, flush=True)
                continue
            t = time.time()
            p = subprocess.run([str(ENGINE)] + args, capture_output=True, text=True)
            od.mkdir(parents=True, exist_ok=True)
            (od / "stdout.txt").write_text(p.stdout + "\n" + p.stderr, encoding="utf-8")
            if p.returncode != 0:
                raise RuntimeError(p.stderr)
            done.write_text(json.dumps(args, indent=1), encoding="utf-8")
            log[f"{name}_p{prec}"] = {"args": args, "wall_sec": round(time.time() - t, 1), "stdout": p.stdout.strip()}
            log_p.write_text(json.dumps(log, indent=1, ensure_ascii=False), encoding="utf-8")
            print(name, prec, p.stdout.strip(), flush=True)


def single(vals: dict, name: str) -> dict:
    top = max(lg for (n, lg) in vals.values())
    tot = 0.0
    ic_w = defaultdict(float); oc_w = defaultdict(float); pos = defaultdict(float); color = defaultdict(float)
    inner_g2_other = 0.0; particle = 0.0; n60 = 0
    for (i, j, k), (neg, lg) in vals.items():
        rel = lg - top
        if rel > -60:
            n60 += 1
        w = 2.0 ** (2 * rel) if rel > -500 else 0.0
        a, b, c = i % 8, j % 8, k % 8
        A, B, C = i // 8, j // 8, k // 8
        ic = sb.inner_class(a, b, c); oc = sb.outer_class(A, B, C)
        ic_w[ic] += w; oc_w[oc] += w; pos[(A, B, C)] += w; tot += w
        if ic == "midC":
            color[a // 2] += w
        if sb.outer_class(a, b, c) == "outerOther":
            inner_g2_other += w
        if ic in ("Plike", "otherColored") and oc == "outerOther":
            particle += w
    colored = (ic_w["Plike"] + ic_w["otherColored"]) / tot
    return {"n_within_2^-60": n60, "PR_out": sb.pr(list(pos.values())), "outerOther": oc_w["outerOther"] / tot,
            "PR_color_midC": sb.pr(list(color.values())), "colored": colored,
            "inner_G2_other": inner_g2_other / tot, "particle_like": particle / tot,
            "inner_class": {k: v / tot for k, v in ic_w.items() if v / tot > 1e-30}}


def analyze():
    res = {}
    rows = []
    for name in CONDS:
        for prec in PRECS:
            sd = OUT / f"{name}_p{prec}" / "states"
            if not sd.exists():
                continue
            for f in sorted(sd.glob("state_tau_*.tri2")):
                tau = int(f.stem.split("_")[-1])
                r = single(sb.load(f), name)
                res[f"{name}_p{prec}_tau{tau}"] = r
                rows.append({"cond": name, "prec": prec, "tau": tau, "n_within_2^-60": r["n_within_2^-60"],
                             "PR_out": round(r["PR_out"], 3), "outerOther": f"{r['outerOther']:.3e}",
                             "PR_color_midC": round(r["PR_color_midC"], 4), "colored": f"{r['colored']:.3e}",
                             "inner_G2_other": f"{r['inner_G2_other']:.3e}", "particle_like": f"{r['particle_like']:.3e}"})
    (OUT / "analysis.json").write_text(json.dumps(res, indent=1, ensure_ascii=False), encoding="utf-8")
    with open(OUT / "analysis_series.tsv", "w") as f:
        hdr = list(rows[0].keys())
        f.write("\t".join(hdr) + "\n")
        for r in rows:
            f.write("\t".join(str(r[h]) for h in hdr) + "\n")
    for r in rows:
        if r["tau"] in (0, 36, 100, 200, 300, 500, 1000, 2000, 3000, 4000, 5000):
            print(r, flush=True)


if __name__ == "__main__":
    {"run": run, "analyze": analyze}[sys.argv[1]]()
