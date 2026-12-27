#!/usr/bin/env python3
"""角が毎歩 k 倍で進んでいるか、と、止まった角の値を、全セルで数える。実数部の種を入れた八元数の走行 2 本。v1、2026-12-27

定義は同じフォルダの「定義_角が毎歩3倍で進んでいるか_と_止まった角の値_全セル_実数部の種の走行2本_20261227.md」。
状態ファイルの読み方と角の計算は、同じ日の count_signed_angle_…_v1 のプログラムから写した。
保存済みの状態ファイルを読むだけ。走行系は動かさない。Tri の演算はしない。
出力（このフォルダの中だけ。logs があれば何も始めない）: data/、results/summary.txt、logs/、sha256.tsv
使い方（このフォルダで）: python3 -B このファイル start"""
import hashlib, math, os, sys, time, warnings
from collections import Counter
from pathlib import Path
HERE = Path(__file__).resolve().parent; F = HERE.parent
RUNS = F / "run_n8_octonion_plate_j_along_e_j_with_a_seed_of_2_to_the_minus_8_in_the_initial_value_4_files_bitexact_v1_2_no_normalization_1000_steps_all_states_saved_20261227" / "runs"
NAMES = ["set_1_seed_real_part_plus_2_to_the_minus_8_in_cell_0_1_1", "set_2_seed_real_part_plus_2_to_the_minus_8_in_cell_0_1_1"]
N = 8; STEPS = 1000; T0 = 300; KS = [-3, -2, -1, 1, 2, 3]; EPS = 1e-6; ROUNDING_BITS = -570
LOGS = HERE / "logs"; DATA = HERE / "data"; RES = HERE / "results"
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

def work():
    import numpy as np
    warnings.simplefilter("ignore")
    DATA.mkdir(); RES.mkdir(); out = []
    def w(s): out.append(s); say(s)
    order = [(i, j, k) for i in range(N) for j in range(N) for k in range(N)]; idx = {c: n for n, c in enumerate(order)}
    plate = np.array([c[1] for c in order])
    for name in NAMES:
        w(f"== {name} ==")
        alpha = np.full((STEPS + 1, 512), np.nan); rel_last = np.full(512, np.nan)
        for t in range(STEPS + 1):
            got = read_state(RUNS / name / "states" / f"state_tau_{t:06d}.tri2"); tops = {}
            for c, v in got.items():
                a = 2 * (c[1] // 2); pa, pb = v[a], v[a + 1]; tops[c] = max(top_of(p) for p in v if p is not None)
                if pa is None and pb is None: continue
                tp = max(top_of(p) for p in (pa, pb) if p is not None)
                alpha[t, idx[c]] = math.degrees(math.atan2(fl(pb, tp), fl(pa, tp)))
            if t == STEPS:
                mx = max(tops.values())
                for c in tops: rel_last[idx[c]] = float(tops[c] - mx)
        has = ~np.isnan(alpha[T0:]).any(axis=0); w(f"   cells with an angle at every step from {T0} to {STEPS}: {int(has.sum())} of 512")
        # B: the angles that stopped
        diff = (alpha - alpha[STEPS] + 90.0) % 180.0 - 90.0; ad = np.abs(diff)
        width = np.where(has, np.nanmax(ad[T0:], axis=0), np.nan); stopped = has & (width < EPS)
        first = np.full(512, -1)
        for q in np.where(stopped)[0]:
            bad = np.where(~(ad[:, q] < EPS))[0]; first[q] = int(bad.max()) + 1 if len(bad) else 0
        frozen = np.where(stopped, alpha[STEPS] % 180.0, np.nan)
        # A: alpha(t + 1) - k alpha(t)
        R = {}; Re = {}; Ro = {}; tt = np.arange(T0, STEPS)
        for k in KS:
            r = np.radians(2.0 * (alpha[T0 + 1:STEPS + 1] - k * alpha[T0:STEPS])); z = np.exp(1j * r)
            R[k] = np.abs(np.nanmean(z, axis=0)); Re[k] = np.abs(np.nanmean(z[tt % 2 == 0], axis=0)); Ro[k] = np.abs(np.nanmean(z[tt % 2 == 1], axis=0))
        moving = has & ~stopped
        w(f"   A. R_k of r_k(t) = alpha(t+1) - k alpha(t), steps {T0} to {STEPS - 1}, for the {int(moving.sum())} cells whose angle moves (width at least {EPS} degrees)")
        w("      k: mean, smallest, largest of R_k over the cells; cells with R_k above 0.99; mean of R_k on even steps only; on odd steps only")
        for k in KS:
            if moving.sum() == 0: w(f"      {k}: no moving cell"); continue
            x = R[k][moving]; w(f"      {k:+d}: {x.mean():.4f}, {x.min():.4f}, {x.max():.4f}; {int((x > 0.99).sum())}; {Re[k][moving].mean():.4f}; {Ro[k][moving].mean():.4f}")
        w("      by plate j (moving cells): j, cells, mean R_k for k = " + ", ".join(f"{k:+d}" for k in KS))
        for j in range(N):
            q = moving & (plate == j)
            if q.sum(): w(f"      {j}: {int(q.sum())}, " + ", ".join(f"{R[k][q].mean():.4f}" for k in KS))
        w(f"   B. cells whose angle stopped (width over steps {T0} to {STEPS} below {EPS} degrees): {int(stopped.sum())} of {int(has.sum())}")
        w("      by plate j: j, cells with an angle, cells that stopped, first step of the stop (smallest to largest), different stopped angles, largest width in degrees among the cells that did not stop")
        for j in range(N):
            q = has & (plate == j); s = stopped & (plate == j)
            if q.sum() == 0: continue
            vals = Counter(np.round(frozen[s], 6)); ns = q & ~stopped
            w(f"      {j}: {int(q.sum())}, {int(s.sum())}, " + (f"{int(first[s].min())} to {int(first[s].max())}" if s.sum() else "-") + f", {len(vals)}, " + (f"{np.nanmax(width[ns]):.6g}" if ns.sum() else "-"))
        vals = Counter(np.round(frozen[stopped], 6))
        w(f"      different stopped angles over all the cells: {len(vals)}; (angle in degrees: cells) for the 30 most frequent: " + "; ".join(f"{a:.6f}: {n}" for a, n in sorted(vals.items(), key=lambda x: (-x[1], x[0]))[:30]))
        big = rel_last > ROUNDING_BITS
        w(f"      cells with relative size above {ROUNDING_BITS} bits at step {STEPS}: {int((has & big).sum())}, of which stopped: {int((stopped & big).sum())}; cells at or below {ROUNDING_BITS} bits: {int((has & ~big).sum())}, of which stopped: {int((stopped & ~big).sum())}")
        with open(DATA / f"per_cell_{name}.tsv", "w") as f:
            f.write("i\tj\tk\tangle_at_every_step_from_300\twidth_degrees_steps_300_to_1000\tstopped\tfirst_step_of_the_stop\tstopped_angle_degrees_0_to_180\trelative_size_in_bits_at_step_1000\t" + "\t".join(f"R_k_{k:+d}" for k in KS) + "\t" + "\t".join(f"R_k_{k:+d}_even_steps" for k in KS) + "\t" + "\t".join(f"R_k_{k:+d}_odd_steps" for k in KS) + "\n")
            for c in order:
                q = idx[c]
                f.write(f"{c[0]}\t{c[1]}\t{c[2]}\t{int(has[q])}\t{width[q]:.9g}\t{int(stopped[q])}\t{first[q]}\t{frozen[q]:.9f}\t{rel_last[q]:.6g}\t" + "\t".join(f"{R[k][q]:.6f}" for k in KS) + "\t" + "\t".join(f"{Re[k][q]:.6f}" for k in KS) + "\t" + "\t".join(f"{Ro[k][q]:.6f}" for k in KS) + "\n")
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
        say("ERROR", repr(ex)); ok = False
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
