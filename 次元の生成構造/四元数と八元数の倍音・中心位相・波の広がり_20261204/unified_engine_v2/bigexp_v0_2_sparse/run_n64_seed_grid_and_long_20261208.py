#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N = 64（O8⊗O8）で、論文 1 の背景生成 I1（種 (0,1,0) = 1/10000）に、色（内側 SU(3)）や位置（外側 G2）を破る
2 つ目の種を、置く脚と大きさの組み合わせを変えて足す走行（2026-12-08）。

添字 i = 8A + a（外側 A、内側 a）。種は解析的な有理数（乱数なし）。
色の種：内側 e4（外側 e0）を、置く脚で 3 通り：中 (0,4,0)、左 (4,0,0)、右 (0,0,4)
位置の種：外側 e1（内側 e0）を、置く脚で 3 通り：中 (0,8,0)、左 (8,0,0)、右 (0,0,8)
  （色の向きを e4 以外にしても、e1 を固定する SU(3) で移り合うので同じ結果になる。外側の e1 も G2 で同じ。）
大きさ：10^-2, 10^-4, 10^-6, 10^-8

使い方：
  python3 run_n64_seed_grid_and_long_20261208.py grid   … 30 条件 × 256・512 ビット × 300 歩
  python3 run_n64_seed_grid_and_long_20261208.py long   … base・C8（色の種 中 10^-8）・CL4（色 中 10^-4 ＋ 位置 中 10^-4）
                                                         × 1024・2048 ビット × 1000 歩
出力：runs/n64_seed_grid_20261208/<条件>_p<精度>/、runs/n64_seed_long_20261208/<条件>_p<精度>/
既に status=completed の同じ引数の走行は走らせ直さない（結果はエンジンが決定的なので同じ）。
"""
import json
import pathlib
import subprocess
import sys
import time

HERE = pathlib.Path(__file__).resolve().parent
ENGINE = HERE / "tri_bigexp_sparse_engine"
BASE = ["--init", "O8xO8", "--seed", "0,1,0,1/10000"]
POS_C = {"m": "0,4,0", "l": "4,0,0", "r": "0,0,4"}
POS_P = {"m": "0,8,0", "l": "8,0,0", "r": "0,0,8"}
MAG = {2: "1/100", 4: "1/10000", 6: "1/1000000", 8: "1/100000000"}


def grid_conditions():
    c = {}
    for pl in ("m", "l", "r"):
        for e in (2, 4, 6, 8):
            c[f"C{pl}{e}"] = ["--seed", f"{POS_C[pl]},{MAG[e]}"]
            c[f"P{pl}{e}"] = ["--seed", f"{POS_P[pl]},{MAG[e]}"]
    for ec, ep in ((2, 2), (4, 4), (4, 8), (8, 4)):
        c[f"Cm{ec}Pm{ep}"] = ["--seed", f"{POS_C['m']},{MAG[ec]}", "--seed", f"{POS_P['m']},{MAG[ep]}"]
    c["Cl4Pl4"] = ["--seed", f"{POS_C['l']},{MAG[4]}", "--seed", f"{POS_P['l']},{MAG[4]}"]
    c["Cm4Pl4"] = ["--seed", f"{POS_C['m']},{MAG[4]}", "--seed", f"{POS_P['l']},{MAG[4]}"]
    return c


def long_conditions():
    return {"base": [], "Cm8": ["--seed", f"{POS_C['m']},{MAG[8]}"],
            "Cm4Pm4": ["--seed", f"{POS_C['m']},{MAG[4]}", "--seed", f"{POS_P['m']},{MAG[4]}"]}


SAVE_GRID = "0,1,2,3,5,10,15,20,25,30,33,36,40,45,50,60,80,100,120,150,200,250,300"
SAVE_LONG = ",".join(str(t) for t in sorted(set(list(range(0, 201, 10)) + [33, 36, 45] + list(range(250, 1001, 50)))))


def run_set(name, conds, precs, steps, save):
    out = HERE / "runs" / name
    out.mkdir(parents=True, exist_ok=True)
    log_p = out / "run_log.json"
    log = json.loads(log_p.read_text(encoding="utf-8")) if log_p.exists() else {}
    for cname, extra in conds.items():
        for prec in precs:
            od = out / f"{cname}_p{prec}"
            args = BASE + extra + ["--prec", str(prec), "--steps", str(steps), "--threads", "10",
                                   "--save-steps", save, "--out-dir", str(od)]
            meta = od / "run_meta.json"
            done = od / "run_args.json"
            if meta.exists() and done.exists() and json.loads(done.read_text()) == args \
                    and json.loads(meta.read_text()).get("stopped_reason") == "completed":
                print("skip (completed)", cname, prec, flush=True)
                continue
            t = time.time()
            p = subprocess.run([str(ENGINE)] + args, capture_output=True, text=True)
            od.mkdir(parents=True, exist_ok=True)
            (od / "stdout.txt").write_text(p.stdout + "\n" + p.stderr, encoding="utf-8")
            if p.returncode != 0:
                raise RuntimeError(f"{cname} p{prec}: {p.stderr}")
            done.write_text(json.dumps(args, indent=1), encoding="utf-8")
            log[f"{cname}_p{prec}"] = {"args": args, "wall_sec": round(time.time() - t, 2), "stdout": p.stdout.strip()}
            log_p.write_text(json.dumps(log, indent=1, ensure_ascii=False), encoding="utf-8")
            print(cname, prec, p.stdout.strip(), f"({time.time() - t:.0f} s)", flush=True)


def main():
    mode = sys.argv[1]
    if mode == "grid":
        run_set("n64_seed_grid_20261208", grid_conditions(), (256, 512), 300, SAVE_GRID)
    elif mode == "long":
        run_set("n64_seed_long_20261208", long_conditions(), (1024, 2048), 1000, SAVE_LONG)
    else:
        raise SystemExit("usage: grid | long")


if __name__ == "__main__":
    main()
