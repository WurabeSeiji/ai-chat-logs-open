#!/usr/bin/env python3
"""n 歩前の向きとの角（回り続けているのか、行き来しているのか。全 512 セル、八元数の大きさ 1 のまま回す置き方の 2 本）。v2、2026-12-27

定義は同じフォルダの「定義_n歩前の向きとの角_回転か行き来か_全512セル_八元数_大きさ1の2本_20261227.md」。
v1（45 度パターン 1）を写し、読む走行の一覧と、記録・表・図の書き方を変えた。数え方は変えていない。
保存済みの状態ファイルを読むだけ。走行系は動かさない。Tri の演算はしない。乱数は使わない。
出力（このフォルダの中だけ。logs があれば何も始めない）: data/、figures/、logs/、sha256.tsv
使い方（このフォルダで）: python3 -B このファイル start"""
import hashlib, math, os, sys, time
from pathlib import Path
HERE = Path(__file__).resolve().parent; F = HERE.parent
RU = F / "run_n8_octonion_unit_size_steps_2_patterns_closed_60_degrees_and_not_closed_bitexact_v1_2_no_normalization_1000_steps_all_states_saved_20261227" / "runs"
RUNS = [("octonion_unit_pattern_1_closed_60_degrees", RU / "pattern_1_closed_60_degrees"), ("octonion_unit_pattern_2_not_closed_cos_15_over_16", RU / "pattern_2_not_closed_cos_15_over_16")]
N = 8; CELLS = [(i, j, k) for i in range(N) for j in range(N) for k in range(N)]
STEPS = 1000; T0 = 300; LAGS = [1, 2, 3, 4, 5, 6, 7, 8, 10, 12, 16, 20, 32, 50, 100, 200]
LOGS = HERE / "logs"; DATA = HERE / "data"; FIG = HERE / "figures"
NAN = float("nan"); NPART = {"BIGEXP_HEX": 1, "BIGEXP_COMPLEX_HEX": 2, "BIGEXP_OCTONION_HEX": 8}
def say(*a): print(time.strftime("%H:%M:%S"), *a, flush=True)

def tok(m, e):  # [-]H[.H][@D] と指数 -> (整数 a, 指数 s): 値 = a x 2^s（厳密）
    if m == "0": return 0, 0
    neg = m.startswith("-"); body = m[1:] if neg else m
    mant, _, ex = body.partition("@"); ip, _, fp = mant.partition(".")
    a = int(ip + fp, 16); s = int(e) + 4 * ((int(ex) if ex else 0) - len(fp))
    return (-a if neg else a), s

def unit(parts):  # 8 個の (a, s) -> 大きさ 1 の浮動小数 8 個（0 なら None）
    top = max((abs(a).bit_length() + s for a, s in parts if a != 0), default=None)
    if top is None: return None
    v = []
    for a, s in parts:
        if a == 0: v.append(0.0); continue
        L = abs(a).bit_length(); cut = max(0, L - 64)
        v.append(math.ldexp(float(a >> cut if a > 0 else -((-a) >> cut)), s + cut - top))
    r = math.sqrt(sum(x * x for x in v)); return [x / r for x in v]

def read_all(path):  # 行の順の [(セル, 8 個の (a, s))]。複素数は成分 2..7 を 0 にする。行が無いセルは 0
    out = []; n = None
    with open(path) as f:
        for l in f:
            if l.startswith("FORMAT"): n = NPART[l.split()[1]]
            elif l[:1].isdigit():
                t = l.split(); assert len(t) == 3 + 2 * n, path
                out.append(((int(t[0]), int(t[1]), int(t[2])), [tok(t[3 + 2 * d], t[4 + 2 * d]) for d in range(n)] + [(0, 0)] * (8 - n)))
    assert n is not None, path
    return out

def random_reference():  # でたらめな 2 つの向き（8 成分）のあいだの角 acos|c| の平均。密度は (1 - c^2)^(5/2) に比例。中点則で積分
    M = 200000; num = den = 0.0
    for q in range(M):
        cc = (q + 0.5) / M; w = (1 - cc * cc) ** 2.5; num += w * math.degrees(math.acos(cc)); den += w
    return num / den

def work():
    import numpy as np
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    DATA.mkdir(); FIG.mkdir(); ref = random_reference()
    say(f"reference: mean angle between two directions taken uniformly on the sphere of 8 components, x and -x the same: {ref:.3f} degrees")
    for name, D in RUNS:
        say(f"== {name}: reading {STEPS + 1} state files, all {len(CELLS)} cells")
        U = np.zeros((STEPS + 1, len(CELLS), 8))
        for t in range(STEPS + 1):
            d = dict(read_all(D / "states" / f"state_tau_{t:06d}.tri2"))
            for q, c in enumerate(CELLS):
                n = unit(d[c]); assert n is not None, (t, c); U[t, q] = n
        C = np.zeros((len(CELLS), len(LAGS)))
        for x, lag in enumerate(LAGS):
            ip = np.abs(np.einsum("tcx,tcx->tc", U[T0:], U[T0 - lag:STEPS + 1 - lag]))
            C[:, x] = np.degrees(np.arccos(np.clip(ip, 0.0, 1.0))).mean(axis=0)
        with open(DATA / f"lag_angle_by_cell_{name}.tsv", "w") as f:
            f.write("i\tj\tk\t" + "\t".join(f"C_{lag}_degrees" for lag in LAGS) + "\n")
            for q, c in enumerate(CELLS): f.write(f"{c[0]}\t{c[1]}\t{c[2]}\t" + "\t".join(repr(float(v)) for v in C[q]) + "\n")
        idx = np.array(CELLS)
        for ax_, nm in enumerate("ijk"):
            with open(DATA / f"lag_angle_by_{nm}_{name}.tsv", "w") as f:
                f.write(f"{nm}\tcells\t" + "\t".join(f"C_{lag}_mean\tC_{lag}_smallest\tC_{lag}_largest" for lag in LAGS) + "\n")
                for v in range(N):
                    sel = C[idx[:, ax_] == v]
                    f.write(f"{v}\t{len(sel)}\t" + "\t".join(f"{float(sel[:, x].mean())!r}\t{float(sel[:, x].min())!r}\t{float(sel[:, x].max())!r}" for x in range(len(LAGS))) + "\n")
        say(f"   lags n: {LAGS}")
        say(f"   all cells, mean of C_n: {[round(float(v), 1) for v in C.mean(axis=0)]}")
        say(f"   all cells, smallest of C_n: {[round(float(v), 1) for v in C.min(axis=0)]}")
        say(f"   all cells, largest of C_n: {[round(float(v), 1) for v in C.max(axis=0)]}")
        for ax_, nm in enumerate("ijk"):
            spread = max(float((C[idx[:, ax_] == v].max(axis=0) - C[idx[:, ax_] == v].min(axis=0)).max()) for v in range(N))
            say(f"   grouped by {nm}: largest difference (largest minus smallest of C_n among the 64 cells of one group, over all groups and all n): {spread:.3e} degrees")
            for v in range(N):
                sel = C[idx[:, ax_] == v]
                say(f"      {nm} = {v}: mean of C_n: {[round(float(z), 1) for z in sel.mean(axis=0)]}")
            fig, ax = plt.subplots(figsize=(13, 7))
            for v in range(N):
                sel = C[idx[:, ax_] == v]; ax.plot(LAGS, sel.mean(axis=0), marker="o", markersize=4, linewidth=1.0, label=f"{nm} = {v}")
            ax.axhline(ref, color="gray", linewidth=0.8, linestyle="--", label=f"directions with no relation: {ref:.1f}")
            ax.set_xscale("log"); ax.set_xticks(LAGS); ax.set_xticklabels([str(l) for l in LAGS]); ax.set_ylim(0, 92); ax.set_yticks(range(0, 91, 15)); ax.grid(True, linewidth=0.3)
            ax.set_xlabel("n (steps back)"); ax.set_ylabel("degrees"); ax.legend(fontsize=9, ncol=3)
            ax.set_title(f"{name}: mean angle C_n to the direction n steps before (x and -x the same; steps {T0} to {STEPS}; mean of the 64 cells of each {nm})", fontsize=10)
            fig.tight_layout(); fig.savefig(FIG / f"lag_angle_by_{nm}_{name}.png", dpi=110); plt.close(fig); say(f"   written lag_angle_by_{nm}_{name}.png")

def child():
    for _ in range(200):
        if os.getppid() == 1: break
        time.sleep(0.05)
    say(f"pid {os.getpid()}; parent {os.getppid()}; process group {os.getpgrp()}")
    (LOGS / "pid_parent_pgid.txt").write_text(f"pid {os.getpid()}\nparent {os.getppid()}\nprocess_group {os.getpgrp()}\n")
    ok = True
    try: work()
    except Exception as ex:
        import traceback; say("ERROR", repr(ex)); traceback.print_exc(); ok = False
    say("end" if ok else "end with an error"); sys.stdout.flush()
    (LOGS / "done.txt").write_text(time.strftime("%Y-%m-%d %H:%M:%S") + (" ok\n" if ok else " ERROR\n"))
    files = sorted(p for p in HERE.rglob("*") if p.is_file() and p.name not in ("sha256.tsv", ".DS_Store") and "__pycache__" not in p.parts)
    (HERE / "sha256.tsv").write_text("".join(f"{hashlib.sha256(p.read_bytes()).hexdigest()}\t{p.relative_to(HERE)}\n" for p in files))

if __name__ == "__main__":
    if len(sys.argv) != 2 or sys.argv[1] != "start": print(__doc__); sys.exit(1)
    if LOGS.exists(): print("the folder logs exists already; nothing is started"); sys.exit(1)
    LOGS.mkdir()
    if os.fork() > 0: sys.exit(0)
    os.setsid()
    if os.fork() > 0: os._exit(0)
    fd = os.open(str(LOGS / "run_log.txt"), os.O_WRONLY | os.O_CREAT | os.O_APPEND, 0o644)
    os.dup2(fd, 1); os.dup2(fd, 2); os.close(0)
    child()
