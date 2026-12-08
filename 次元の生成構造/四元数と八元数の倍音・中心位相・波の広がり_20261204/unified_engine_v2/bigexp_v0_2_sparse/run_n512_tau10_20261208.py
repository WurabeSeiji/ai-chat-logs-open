#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""疎表現エンジン v0_2 で、N = 512 の初期状態を τ = 10 まで走らせる（2026-12-08）。

初期状態：bigexp_v0_1/runs/bench_large_N/init_N512.tri2（読むだけ）
  2026-12-06 のベンチマーク（bench_large_N_and_i1_pretest_20261206.py と同じ作り方）で作られたもの。
  N = 64 の背景 H（I1・512 ビットの τ = 400）に、外側の 8 次の積表 O8 を直積で重ね、1/√64 を掛けた解析的な
  背景（H_N = O8 ⊗ H / 8）。非零成分 32,768 個。格子を細かくしたものではない（論文 1 の 9 節）。
  元のエンジン v0_1 は、これを 256 ビット・10 スレッドで 2 歩だけ走らせた（runs/bench_large_N/run_N512_p256）。

走らせるもの：256 ビットと 512 ビット、10 スレッド、τ = 10、毎歩保存。
照合：256 ビットの τ = 0〜2 の軌跡と τ = 2 の状態を、元のエンジンの結果とバイト単位で比べる。
2 精度の比較：毎歩の軌跡（非零成分数・指数・ノルム）を 256 ビットと 512 ビットで並べる。
測るもの：各歩の時間（step_times.tsv）、メモリの最大（/usr/bin/time -l と run_meta.json）。

出力：runs/n512_tau10_20261208/（p256/・p512/・summary.json）
"""
import hashlib
import json
import pathlib
import subprocess
import time

HERE = pathlib.Path(__file__).resolve().parent
OLD_DIR = HERE.parent / "bigexp_v0_1"
ENGINE = HERE / "tri_bigexp_sparse_engine"
INIT = OLD_DIR / "runs" / "bench_large_N" / "init_N512.tri2"
OLD_RUN = OLD_DIR / "runs" / "bench_large_N" / "run_N512_p256"
OUT = HERE / "runs" / "n512_tau10_20261208"
THREADS = 10
STEPS = 10


def sha256(p: pathlib.Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def read_tsv(p: pathlib.Path) -> list[dict]:
    lines = p.read_text(encoding="utf-8").strip().split("\n")
    head = lines[0].split("\t")
    return [dict(zip(head, ln.split("\t"))) for ln in lines[1:]]


def run(prec: int) -> dict:
    od = OUT / f"p{prec}"
    args = [str(ENGINE), "--init-file", str(INIT), "--prec", str(prec), "--steps", str(STEPS),
            "--threads", str(THREADS), "--save-every", "1", "--out-dir", str(od)]
    t = time.time()
    p = subprocess.run(["/usr/bin/time", "-l"] + args, capture_output=True, text=True)
    wall = time.time() - t
    if p.returncode != 0:
        raise RuntimeError(p.stderr)
    (od / "time_l_stderr.txt").write_text(p.stderr, encoding="utf-8")
    rss = next((int(ln.split()[0]) for ln in p.stderr.splitlines() if "maximum resident set size" in ln), None)
    foot = next((int(ln.split()[0]) for ln in p.stderr.splitlines() if "peak memory footprint" in ln), None)
    meta = json.loads((od / "run_meta.json").read_text(encoding="utf-8"))
    steps = read_tsv(od / "step_times.tsv")
    return {
        "args": args[1:], "stdout": p.stdout.strip(), "wall_sec": round(wall, 2),
        "max_rss_bytes": rss, "peak_memory_footprint_bytes": foot, "run_meta": meta,
        "step_sec": {int(r["tau"]): float(r["sec_step"]) for r in steps},
        "nz": {int(r["tau"]): int(r["nz"]) for r in steps},
    }


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    res = {"init": str(INIT.relative_to(HERE.parent)), "init_sha256": sha256(INIT),
           "engine_sha256": sha256(ENGINE), "threads": THREADS, "steps": STEPS}
    for prec in (256, 512):
        res[f"p{prec}"] = run(prec)
        r = res[f"p{prec}"]
        print(f"p{prec}: {r['stdout']} | max RSS {r['max_rss_bytes'] / 1e6:.1f} MB | "
              f"step sec {[round(v, 2) for v in r['step_sec'].values()]}", flush=True)

    # 元のエンジン（256 ビット、2 歩）との照合
    new_traj = (OUT / "p256" / "trajectory.tsv").read_text(encoding="utf-8").split("\n")
    old_traj = (OLD_RUN / "trajectory.tsv").read_text(encoding="utf-8").split("\n")
    n_old = len([x for x in old_traj if x])
    res["vs_old_v0_1"] = {
        "trajectory_tau0_2_identical": new_traj[:n_old] == old_traj[:n_old],
        "state_tau2_identical": sha256(OUT / "p256" / "states" / "state_tau_000002.tri2")
        == sha256(OLD_RUN / "states" / "state_tau_000002.tri2"),
        "old_elapsed_sec_2steps": json.loads((OLD_RUN / "run_meta.json").read_text(encoding="utf-8"))["elapsed_sec"],
    }

    # 2 精度の軌跡の比較（整数の列は一致を、norm_log2 は差を見る）
    t256 = read_tsv(OUT / "p256" / "trajectory.tsv")
    t512 = read_tsv(OUT / "p512" / "trajectory.tsv")
    rows = []
    for a, b in zip(t256, t512):
        rows.append({
            "tau": int(a["tau"]),
            "int_columns_identical": all(a[k] == b[k] for k in ("k_tri", "E_bitlen", "nz", "max_e_bitlen",
                                                               "min_e_sign", "min_e_bitlen")),
            "nz": int(a["nz"]), "k_tri": int(a["k_tri"]), "E_bitlen": int(a["E_bitlen"]),
            "min_e_log10_abs_256": float(a["min_e_log10_abs"]), "min_e_log10_abs_512": float(b["min_e_log10_abs"]),
            "norm_log2_256": float(a["norm_log2"]), "norm_log2_512": float(b["norm_log2"]),
            "norm_log2_diff": float(a["norm_log2"]) - float(b["norm_log2"]),
        })
    res["precision_comparison"] = rows
    (OUT / "summary.json").write_text(json.dumps(res, indent=1, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(res["vs_old_v0_1"], ensure_ascii=False))
    for r in rows:
        print(r)


if __name__ == "__main__":
    main()
