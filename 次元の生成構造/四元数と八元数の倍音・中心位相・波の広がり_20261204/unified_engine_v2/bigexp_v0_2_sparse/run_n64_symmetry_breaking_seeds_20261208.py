#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N = 64（O8⊗O8）で、論文 1 の背景生成（I1：種 (0,1,0) = 1/10000）に 2 つ目の種を足し、内部から
「色を持つ」「外側に局在する」成分が生まれるかを調べる走行（2026-12-08）。

添字 i = 8A + a（外側 A、内側 a）。種は解析的な有理数で置く（乱数なし）。
  base ：I1 そのもの（2 つ目の種なし。既存の I1 と同じ引数で、保存する歩だけ違う）
  C4   ：＋ 外側 (0,0,0)・内側 (0,4,0) = 1/10000   → 全体の添字 (0, 4, 0)。内側の SU(3)（色）を破る。XOR の部分群 {0,1,4,5}
  C8   ：＋ 同じ位置に 1/100000000                 → 増幅の速さを見るため
  L4   ：＋ 外側 (0,1,0)・内側 (0,0,0) = 1/10000   → 全体の添字 (0, 8, 0)。外側の G2（位置）を破る。部分群 {0,1,8,9}
  CL4  ：＋ C4 と L4 の両方
各条件を 256 ビットと 512 ビットで 300 歩、10 スレッド。保存する歩は SAVE。
出力：runs/n64_symmetry_breaking_seeds_20261208/<条件>_p<精度>/
"""
import json
import pathlib
import subprocess
import time

HERE = pathlib.Path(__file__).resolve().parent
ENGINE = HERE / "tri_bigexp_sparse_engine"
OUT = HERE / "runs" / "n64_symmetry_breaking_seeds_20261208"
STEPS = 300
SAVE = "0,1,2,3,4,5,6,8,10,15,20,25,30,33,36,40,45,50,60,70,80,100,120,150,200,250,300"
BASE = ["--init", "O8xO8", "--seed", "0,1,0,1/10000"]
COND = {
    "base": [],
    "C4": ["--seed", "0,4,0,1/10000"],
    "C8": ["--seed", "0,4,0,1/100000000"],
    "L4": ["--seed", "0,8,0,1/10000"],
    "CL4": ["--seed", "0,4,0,1/10000", "--seed", "0,8,0,1/10000"],
}


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    log = {}
    for name, extra in COND.items():
        for prec in (256, 512):
            od = OUT / f"{name}_p{prec}"
            args = BASE + extra + ["--prec", str(prec), "--steps", str(STEPS), "--threads", "10",
                                   "--save-steps", SAVE, "--out-dir", str(od)]
            t = time.time()
            p = subprocess.run([str(ENGINE)] + args, capture_output=True, text=True)
            od.mkdir(parents=True, exist_ok=True)
            (od / "stdout.txt").write_text(p.stdout + "\n" + p.stderr, encoding="utf-8")
            (od / "run_args.json").write_text(json.dumps(args, indent=1), encoding="utf-8")
            log[f"{name}_p{prec}"] = {"args": args, "returncode": p.returncode, "wall_sec": round(time.time() - t, 2),
                                      "stdout": p.stdout.strip()}
            print(name, prec, p.returncode, p.stdout.strip(), flush=True)
            if p.returncode != 0:
                raise RuntimeError(p.stderr)
    (OUT / "run_log.json").write_text(json.dumps(log, indent=1, ensure_ascii=False), encoding="utf-8")


if __name__ == "__main__":
    main()
