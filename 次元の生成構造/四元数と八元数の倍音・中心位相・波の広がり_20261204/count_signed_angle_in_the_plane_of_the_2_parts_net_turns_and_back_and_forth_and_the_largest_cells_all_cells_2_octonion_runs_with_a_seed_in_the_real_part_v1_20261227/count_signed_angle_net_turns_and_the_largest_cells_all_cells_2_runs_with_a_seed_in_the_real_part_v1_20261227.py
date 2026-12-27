#!/usr/bin/env python3
"""2 成分の平面の中の符号つきの角（正味の回転と行き来）と、一番大きいセルを、全セルで数える。実数部の種を入れた八元数の走行 2 本。v1、2026-12-27

定義は同じフォルダの「定義_2成分の平面の中の符号つきの角_正味の回転と行き来_一番大きいセル_全セル_実数部の種の走行2本_20261227.md」。
保存済みの状態ファイルを読むだけ。走行系は動かさない。Tri の演算はしない。
出力（このフォルダの中だけ。logs があれば何も始めない）: data/、results/summary.txt、figures/、logs/、sha256.tsv
使い方（このフォルダで）: python3 -B このファイル start"""
import hashlib, math, os, sys, time
from collections import Counter
from pathlib import Path
HERE = Path(__file__).resolve().parent; F = HERE.parent
RUNS = F / "run_n8_octonion_plate_j_along_e_j_with_a_seed_of_2_to_the_minus_8_in_the_initial_value_4_files_bitexact_v1_2_no_normalization_1000_steps_all_states_saved_20261227" / "runs"
NAMES = ["set_1_seed_real_part_plus_2_to_the_minus_8_in_cell_0_1_1", "set_2_seed_real_part_plus_2_to_the_minus_8_in_cell_0_1_1"]
N = 8; STEPS = 1000; T0 = 300; LAGS = [1, 2, 3, 4, 8, 16, 200]; RANGES = [60, 1000]
PICKED = [(0, j, j) for j in range(8)]
LOGS = HERE / "logs"; DATA = HERE / "data"; FIG = HERE / "figures"; RES = HERE / "results"
def say(*a): print(time.strftime("%H:%M:%S"), *a, flush=True)

def part(mt, et):  # 走行系の読み方（set_from_hex_tokens）と同じ規則。値 = m * 2^e（ゼロは None）
    if mt == "0": return None
    neg = mt.startswith("-"); mant, ex16 = mt.lstrip("-").split("@"); ip, fp = mant.split(".")
    n = int(ip + fp, 16); e = 4 * (int(ex16) - len(fp)) + int(et)
    return (-n if neg else n, e)
def read_state(path):
    cells = {}; body = False
    for ln in path.read_text().splitlines():
        if not ln or ln[0] == "#": continue
        t = ln.split()
        if not body:
            if t[0] == "FORMAT":
                if t[1] != "BIGEXP_OCTONION_HEX": raise RuntimeError(f"format {t[1]} in {path.name}")
                body = True
            continue
        v = tuple(part(t[3 + 2 * x], t[4 + 2 * x]) for x in range(8))
        if any(x is not None for x in v): cells[(int(t[0]), int(t[1]), int(t[2]))] = v
    return cells
def top_of(p): return abs(p[0]).bit_length() + p[1]
def fl(p, top):  # 成分 p を 2^top で割った値の浮動小数（上位 64 ビット）
    if p is None: return 0.0
    m, e = p; a = abs(m); cut = max(0, a.bit_length() - 64); x = e + cut - top
    if x < -1200: return 0.0
    v = math.ldexp(float(a >> cut), x); return -v if m < 0 else v
def wrap(d, half):  # (-half, half] に入れる
    period = 2 * half; d = d % period
    return d - period if d > half else d

def work():
    import numpy as np
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    DATA.mkdir(); FIG.mkdir(); RES.mkdir(); out = []
    def w(s): out.append(s); say(s)
    order = [(i, j, k) for i in range(N) for j in range(N) for k in range(N)]; idx = {c: n for n, c in enumerate(order)}
    for name in NAMES:
        w(f"== {name} ==")
        alpha = np.full((STEPS + 1, 512), np.nan); rel = np.full((STEPS + 1, 512), np.nan); per_step = []; largest = Counter()
        for t in range(STEPS + 1):
            got = read_state(RUNS / name / "states" / f"state_tau_{t:06d}.tri2"); tops = {}; other = 0
            for c, v in got.items():
                a = 2 * (c[1] // 2); b = a + 1; nzp = [m for m in range(8) if v[m] is not None]
                other += any(m not in (a, b) for m in nzp); tops[c] = max(top_of(v[m]) for m in nzp)
                pa, pb = v[a], v[b]
                if pa is None and pb is None: continue
                tp = max(top_of(p) for p in (pa, pb) if p is not None)
                alpha[t, idx[c]] = math.degrees(math.atan2(fl(pb, tp), fl(pa, tp)))
            mx = max(tops.values()); big = sorted(c for c in tops if tops[c] == mx)
            for c in tops: rel[t, idx[c]] = float(tops[c] - mx)
            for c in big: largest[c] += 1
            per_step.append(f"{t}\t{len(got)}\t{other}\t{len(big)}\t{big[0][0]} {big[0][1]} {big[0][2]}")
        (DATA / f"largest_cell_per_step_{name}.tsv").write_text("tau\tcells_not_zero\tcells_with_a_part_outside_the_pair\tcells_with_the_largest_size\tfirst_of_the_largest_cells_i_j_k\n" + "\n".join(per_step) + "\n")
        oth = [int(l.split("\t")[2]) for l in per_step]
        w(f"   cells with a part outside the pair of the plate: steps with none: {sum(x == 0 for x in oth)} of {STEPS + 1}; largest: {max(oth)}")
        d = alpha[1:] - alpha[:-1]
        d360 = np.where(np.isnan(d), np.nan, np.vectorize(lambda x: wrap(x, 180.0) if x == x else x)(d))
        d180 = np.where(np.isnan(d), np.nan, np.vectorize(lambda x: wrap(x, 90.0) if x == x else x)(d))
        missing = np.isnan(d).sum(axis=0)
        W360 = np.nansum(d360, axis=0) / 360; W180 = np.nansum(d180, axis=0) / 360; T180 = np.nansum(np.abs(d180), axis=0) / 360
        ratio = np.where(T180 > 0, np.abs(W180) / np.where(T180 > 0, T180, 1), np.nan)
        m180 = np.nanmean(d180[T0 - 1:], axis=0); s180 = np.nanstd(d180[T0 - 1:], axis=0)
        C = {}
        for n in LAGS:
            x = alpha[T0:] - alpha[T0 - n:STEPS + 1 - n]; x = np.abs(np.where(np.isnan(x), np.nan, np.vectorize(lambda v: wrap(v, 90.0) if v == v else v)(x))); C[n] = np.nanmean(x, axis=0)
        rel_last = rel[STEPS]; rel_mean = np.nanmean(rel[T0:], axis=0)
        cum180 = np.vstack([np.zeros(512), np.nancumsum(d180, axis=0)])
        with open(DATA / f"per_cell_{name}.tsv", "w") as f:
            f.write("i\tj\tk\tparts_of_the_plane\tsteps_without_an_angle\tW360_turns\tW180_turns\tT180_turns\tratio_abs_W180_over_T180\tmean_d180_degrees_steps_300_to_1000\tsd_d180_degrees_steps_300_to_1000\t" + "\t".join(f"C_{n}_degrees" for n in LAGS) + "\trelative_size_in_bits_at_step_1000\tmean_relative_size_in_bits_steps_300_to_1000\tsteps_as_the_largest_cell\n")
            for c in order:
                q = idx[c]; a = 2 * (c[1] // 2)
                f.write(f"{c[0]}\t{c[1]}\t{c[2]}\t{a} {a + 1}\t{int(missing[q])}\t{W360[q]:.6f}\t{W180[q]:.6f}\t{T180[q]:.6f}\t{ratio[q]:.6f}\t{m180[q]:.6f}\t{s180[q]:.6f}\t" + "\t".join(f"{C[n][q]:.4f}" for n in LAGS) + f"\t{rel_last[q]:.6g}\t{rel_mean[q]:.6g}\t{largest[c]}\n")
        ok = ~np.isnan(ratio)
        w(f"   cells with an angle at some step: {int(ok.sum())} of 512; cells without an angle at more than 10 steps: {int((missing > 10).sum())}")
        w(f"   ratio |W180| / T180 over the cells: smallest {np.nanmin(ratio):.4f}, median {np.nanmedian(ratio):.4f}, largest {np.nanmax(ratio):.4f}; cells with ratio above 0.9: {int((ratio > 0.9).sum())}; above 0.5: {int((ratio > 0.5).sum())}; below 0.1: {int((ratio < 0.1).sum())}")
        w(f"   W180 in turns over the cells: smallest {np.nanmin(np.where(ok, W180, np.nan)):.3f}, median {np.nanmedian(np.where(ok, W180, np.nan)):.3f}, largest {np.nanmax(np.where(ok, W180, np.nan)):.3f}; T180 in turns: smallest {np.nanmin(np.where(ok, T180, np.nan)):.3f}, median {np.nanmedian(np.where(ok, T180, np.nan)):.3f}, largest {np.nanmax(np.where(ok, T180, np.nan)):.3f}")
        w("   by plate j (cells with an angle; means over the cells): j, cells, W360 turns, W180 turns (smallest to largest), T180 turns, ratio, mean d180, sd d180, " + ", ".join(f"C_{n}" for n in LAGS) + ", mean relative size in bits at step 1000")
        for j in range(N):
            q = np.array([idx[c] for c in order if c[1] == j and ok[idx[c]]])
            if len(q) == 0: w(f"      {j}: no cell with an angle"); continue
            w(f"      {j}: {len(q)}, {W360[q].mean():.2f}, {W180[q].mean():.2f} ({W180[q].min():.2f} to {W180[q].max():.2f}), {T180[q].mean():.2f}, {ratio[q].mean():.3f}, {m180[q].mean():.3f}, {s180[q].mean():.2f}, " + ", ".join(f"{C[n][q].mean():.2f}" for n in LAGS) + f", {np.nanmean(rel_last[q]):.6g}")
        w(f"   cells that are the largest at some step: {len(largest)}; (cell: steps) for the 8 most frequent: " + "; ".join(f"{c}: {n}" for c, n in sorted(largest.items(), key=lambda x: (-x[1], x[0]))[:8]))
        fin = [c for c in order if not np.isnan(rel_last[idx[c]])]; top8 = sorted(fin, key=lambda c: (-rel_last[idx[c]], c))[:8]
        w("   the 8 largest cells at step 1000: cell, relative size in bits, W360 turns, W180 turns, T180 turns, ratio, mean d180, sd d180, C_1, C_2, C_200")
        for c in top8:
            q = idx[c]; w(f"      {c}, {rel_last[q]:.6g}, {W360[q]:.2f}, {W180[q]:.2f}, {T180[q]:.2f}, {ratio[q]:.3f}, {m180[q]:.3f}, {s180[q]:.2f}, {C[1][q]:.2f}, {C[2][q]:.2f}, {C[200][q]:.2f}")
        nb = int((rel_last > -570).sum()); w(f"   cells with relative size above -570 bits at step 1000: {nb}; at or below -570 bits (the size of the rounding seen from the largest cell): {int((rel_last <= -570).sum())}")
        for label, cells in (("8_cells_one_in_each_plate", PICKED), ("the_8_largest_cells_at_step_1000", top8)):
            for n in RANGES:
                fig, ax = plt.subplots(2, 1, figsize=(15, 10), sharex=True); xs = np.arange(n + 1)
                for c in cells:
                    q = idx[c]; kw = dict(marker="o", markersize=3 if n <= 100 else 0.8, linewidth=0.8 if n <= 100 else 0.3, label=f"cell ({c[0]},{c[1]},{c[2]})")
                    ax[0].plot(xs, alpha[:n + 1, q], **kw); ax[1].plot(xs, cum180[:n + 1, q] / 360, **kw)
                ax[0].set_title("angle alpha in the plane of the 2 parts of the plate, degrees"); ax[0].set_ylim(-185, 185); ax[0].set_yticks(range(-180, 181, 45)); ax[0].set_ylabel("degrees")
                ax[1].set_title("sum of d180 (signed step of the angle, x and -x read as the same direction), in turns"); ax[1].set_ylabel("turns"); ax[1].set_xlabel("step tau")
                for a_ in ax: a_.grid(True, linewidth=0.3)
                ax[0].legend(fontsize=8, ncol=4); fig.suptitle(f"{name}: {label.replace('_', ' ')}, steps 0 to {n}", fontsize=12)
                fig.tight_layout(rect=(0, 0, 1, 0.97)); p = FIG / f"{name}_{label}_steps_0_to_{n}.png"; fig.savefig(p, dpi=110); plt.close(fig); say(f"   written {p.name}")
        fig, ax = plt.subplots(figsize=(12, 8)); cm = plt.get_cmap("tab10")
        for j in range(N):
            q = np.array([idx[c] for c in order if c[1] == j and ok[idx[c]]])
            if len(q): ax.scatter(rel_last[q], W180[q], s=14, color=cm(j), label=f"plate j = {j}")
        ax.set_xscale("symlog", linthresh=1); ax.set_xlabel("relative size in bits at step 1000 (0 = the largest cell; symmetric log scale)"); ax.set_ylabel("W180: sum of d180 over steps 1 to 1000, in turns")
        ax.grid(True, linewidth=0.3); ax.legend(fontsize=8, ncol=4); ax.set_title(f"{name}: all cells with an angle")
        fig.tight_layout(); p = FIG / f"{name}_all_cells_net_turns_against_relative_size.png"; fig.savefig(p, dpi=110); plt.close(fig); say(f"   written {p.name}")
    (RES / "summary.txt").write_text("\n".join(out) + "\n")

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
