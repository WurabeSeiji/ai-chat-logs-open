#!/usr/bin/env python3
"""複素数の対照走行 6 本（N = 8）の振幅と位相角（選んだ 5 セル、2 本のグラフ）。v1、2026-12-27

定義は同じフォルダの「定義_複素数の対照走行6本_振幅と位相角_選んだ5セル_2本のグラフ_20261227.md」。
同じ日の実数の図のプログラム v1 を元に、複素数の状態ファイルの読み方、セルの選び方、数える量を変えた。
保存済みの状態ファイルを読むだけ。走行系は動かさない。Tri の演算はしない。
出力（このフォルダの中だけ。logs があれば何も始めない）: data/、figures/、logs/、sha256.tsv
使い方（このフォルダで）: python3 -B このファイル start"""
import hashlib, math, os, sys, time
from collections import Counter
from pathlib import Path
HERE = Path(__file__).resolve().parent; F = HERE.parent
RUNS = F / "run_n8_control_2_complex_bitexact_v1_2_6_files_same_as_the_v1_1_runs_no_normalization_1000_steps_all_states_saved_20261227" / "runs"
NAMES = ["set_2_shape_period_1_phase_fixed", "set_3_shape_period_2_phase_period_8", "set_4_cells_of_different_sizes",
         "set_5_zero_cells_at_the_end_of_the_2x2x2_enumeration", "chirp_c_1_b_3_moving_pattern", "chirp_c_1_b_15_control_pattern_does_not_move"]
FIXED = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (3, 5, 6)]
STEPS = 1000; RANGES = [60, 1000]
LOGS = HERE / "logs"; DATA = HERE / "data"; FIG = HERE / "figures"
NAN = float("nan")
def say(*a): print(time.strftime("%H:%M:%S"), *a, flush=True)

def tok(m, e):  # [-]H[.H][@D] と指数 -> (整数 a, 指数 s): 値 = a x 2^s（厳密）
    if m == "0": return 0, 0
    neg = m.startswith("-"); body = m[1:] if neg else m
    mant, _, ex = body.partition("@"); ip, _, fp = mant.partition(".")
    a = int(ip + fp, 16); s = int(e) + 4 * ((int(ex) if ex else 0) - len(fp))
    return (-a if neg else a), s

def read_all(path):  # 行の順の [(セル, [(a, s), (a, s)])] と E_DEC。行が無いセルは 0
    out = []; E = None
    with open(path) as f:
        for l in f:
            if l.startswith("E_DEC"): E = l.split()[1]
            elif l.startswith("FORMAT"): assert l.split()[1] == "BIGEXP_COMPLEX_HEX", l
            elif l[:1].isdigit():
                t = l.split(); assert len(t) == 7, path
                out.append(((int(t[0]), int(t[1]), int(t[2])), [tok(t[3], t[4]), tok(t[5], t[6])]))
    assert E is not None, path
    return E, out

def amp_phase(parts):  # 2 個の (a, s) -> (log2 r, 位相角)。0 は (nan, nan)
    top = max((abs(a).bit_length() + s for a, s in parts if a != 0), default=None)
    if top is None: return NAN, NAN
    v = []
    for a, s in parts:
        if a == 0: v.append(0.0); continue
        L = abs(a).bit_length(); cut = max(0, L - 64)
        v.append(math.ldexp(float(a >> cut if a > 0 else -((-a) >> cut)), s + cut - top))
    return math.log2(math.hypot(v[0], v[1])) + top, math.degrees(math.atan2(v[1], v[0]))

def key(x): return None if math.isnan(x) else round(x, 6)

def work():
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    DATA.mkdir(); FIG.mkdir(); ZERO = [(0, 0), (0, 0)]
    for P in NAMES:
        E, first = read_all(RUNS / P / "states" / "state_tau_000000.tri2"); d0 = dict(first)
        nonzero0 = [c for c, parts in first if any(a != 0 for a, _ in parts)]
        if all(c in nonzero0 for c in FIXED): CELLS = FIXED; rule = "the 5 fixed cells"
        else: CELLS = nonzero0[:5]; rule = "the first 5 cells not zero at step 0 in the order of the lines of the state file (a fixed cell is zero at step 0)"
        say(f"== {P}: cells not zero at step 0: {len(nonzero0)}; picked: {rule}: {CELLS}")
        S = {c: [] for c in CELLS}
        with open(DATA / f"phase_{P}.tsv", "w") as f:
            f.write("tau\ti\tj\tk\tdecimal_digits_of_E_DEC\tlog2_of_the_amplitude_of_the_stored_value\tphase_angle_degrees\n")
            for t in range(STEPS + 1):
                E, rows = read_all(RUNS / P / "states" / f"state_tau_{t:06d}.tri2"); d = dict(rows)
                for c in CELLS:
                    la, ph = amp_phase(d.get(c, ZERO)); S[c].append((la, ph))
                    f.write(f"{t}\t{c[0]}\t{c[1]}\t{c[2]}\t{len(E.lstrip('-'))}\t{la!r}\t{ph!r}\n")
        for c in CELLS:
            K = [(key(x[0]), key(x[1])) for x in S[c]]; ph = [k[1] for k in K]; la = [k[0] for k in K if k[0] is not None]
            per = next((p for p in range(1, 17) if all(K[t] == K[t - p] for t in range(p + 1, STEPS + 1))), None)
            say(f"   cell {c}: steps with a value {sum(x is not None for x in ph)}, without {sum(x is None for x in ph)}; "
                f"phase angles (value: steps): {dict(sorted(Counter(x for x in ph if x is not None).items()))}; "
                f"different values of log2 r: {len(set(la))}, smallest {min(la) if la else None}, largest {max(la) if la else None}; "
                f"smallest period p in 1..16 from step 1 on: {per if per else 'none'}")
            say(f"      phase angle at steps 0 to 16: {ph[:17]}")
        for n in RANGES:
            fig, ax = plt.subplots(2, 1, figsize=(16, 8), sharex=True); xs = list(range(n + 1))
            for q, c in enumerate(CELLS):
                kw = dict(marker="o", markersize=3 if n <= 100 else 0.8, linewidth=0.8 if n <= 100 else 0.3, label=f"cell ({c[0]},{c[1]},{c[2]})")
                ax[0].plot(xs, [S[c][t][0] for t in xs], **kw); ax[1].plot(xs, [S[c][t][1] + 3 * q for t in xs], **kw)
            ax[0].set_title("amplitude: log2 r of the stored value (common exponent E_DEC not included)"); ax[0].set_ylabel("log2 r")
            ax[1].set_title("phase angle atan2(imaginary part, real part), degrees (the lines of the cells are drawn shifted by 0, 3, 6, 9, 12 degrees)")
            ax[1].set_ylim(-200, 200); ax[1].set_yticks(range(-180, 181, 45)); ax[1].set_ylabel("degrees"); ax[1].set_xlabel("step tau")
            for a in ax: a.grid(True, linewidth=0.3)
            ax[0].legend(fontsize=8, ncol=5)
            fig.suptitle(f"{P}: complex cells; N = 8, bitexact_v1_2, no normalization, steps 0 to {n}", fontsize=12)
            fig.tight_layout(rect=(0, 0, 1, 0.96)); out = FIG / f"{P}_steps_0_to_{n}.png"; fig.savefig(out, dpi=110); plt.close(fig); say(f"   written {out.name}")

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
