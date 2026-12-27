#!/usr/bin/env python3
"""実数の対照走行（N = 8、set_1）の振幅と位相（選んだ 5 セル、2 本のグラフ）。v1、2026-12-27

定義は同じフォルダの「定義_実数の対照走行_set_1_振幅と位相_選んだ5セル_2本のグラフ_20261227.md」。
同じ日の八元数の図のプログラム v1 を元に、実数の状態ファイルの読み方と図の本数を変えた。
保存済みの状態ファイルを読むだけ。走行系は動かさない。Tri の演算はしない。
出力（このフォルダの中だけ。logs があれば何も始めない）: data/、figures/、logs/、sha256.tsv
使い方（このフォルダで）: python3 -B このファイル start"""
import hashlib, math, os, sys, time
from collections import Counter
from pathlib import Path
HERE = Path(__file__).resolve().parent; F = HERE.parent
P = "set_1_real_control_array_1"
RUN = F / "run_n8_control_1_real_bitexact_v1_2_set_1_same_as_the_v1_1_run_no_normalization_1000_steps_all_states_saved_20261227" / "runs" / P
CELLS = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (3, 5, 6)]
STEPS = 1000; RANGES = [60, 1000]
LOGS = HERE / "logs"; DATA = HERE / "data"; FIG = HERE / "figures"
def say(*a): print(time.strftime("%H:%M:%S"), *a, flush=True)

def tok(m, e):  # [-]H[.H][@D] と指数 -> (整数 a, 指数 s): 値 = a x 2^s（厳密）
    if m == "0": return 0, 0
    neg = m.startswith("-"); body = m[1:] if neg else m
    mant, _, ex = body.partition("@"); ip, _, fp = mant.partition(".")
    a = int(ip + fp, 16); s = int(e) + 4 * ((int(ex) if ex else 0) - len(fp))
    return (-a if neg else a), s

def read_cells(path):  # 状態ファイルに行が無いセルは 0
    want = {f"{c[0]} {c[1]} {c[2]} ": c for c in CELLS}; got = {c: (0, 0) for c in CELLS}; E = None
    with open(path) as f:
        for l in f:
            if l.startswith("E_DEC"): E = l.split()[1]
            elif l.startswith("FORMAT"): assert l.split()[1] == "BIGEXP_HEX", l
            elif l[:6] in want:
                t = l.split(); assert len(t) == 5, path
                got[want[l[:6]]] = tok(t[3], t[4])
    assert E is not None, path
    return E, got

def amp_phase(part):  # (a, s) -> (log2 |x|, θ)。0 は (nan, nan)
    a, s = part
    if a == 0: return float("nan"), float("nan")
    L = abs(a).bit_length(); cut = max(0, L - 64)
    return math.log2(abs(a) >> cut) + s + cut, (0.0 if a > 0 else 180.0)

def work():
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    DATA.mkdir(); FIG.mkdir(); S = {c: [] for c in CELLS}
    say(f"{P}: reading {STEPS + 1} state files")
    with open(DATA / f"phase_{P}.tsv", "w") as f:
        f.write("tau\ti\tj\tk\tdecimal_digits_of_E_DEC\tlog2_of_the_amplitude_of_the_stored_value\ttheta_degrees\n")
        for t in range(STEPS + 1):
            E, got = read_cells(RUN / "states" / f"state_tau_{t:06d}.tri2")
            for c in CELLS:
                la, th = amp_phase(got[c]); S[c].append((la, th))
                f.write(f"{t}\t{c[0]}\t{c[1]}\t{c[2]}\t{len(E.lstrip('-'))}\t{la!r}\t{th!r}\n")
    for c in CELLS:
        th = [x[1] for x in S[c]]; la = [x[0] for x in S[c]]
        say(f"   cell {c}: steps with theta 0: {th.count(0.0)}; with theta 180: {th.count(180.0)}; without a value: {sum(math.isnan(x) for x in th)}; "
            f"changes of theta from the step before: {sum(th[t] != th[t - 1] for t in range(1, STEPS + 1))} of {STEPS}; "
            f"steps t = 2..{STEPS} with theta(t) = theta(t-2): {sum(th[t] == th[t - 2] for t in range(2, STEPS + 1))} of {STEPS - 1}; "
            f"values of log2 r (value: steps): {dict(sorted(Counter(la).items()))}")
        say(f"      theta at steps 0 to 16: {[int(x) if not math.isnan(x) else None for x in th[:17]]}")
    for n in RANGES:
        fig, ax = plt.subplots(2, 1, figsize=(16, 8), sharex=True); xs = list(range(n + 1))
        for q, c in enumerate(CELLS):
            kw = dict(marker="o", markersize=3 if n <= 100 else 0.8, linewidth=0.8 if n <= 100 else 0.3, label=f"cell ({c[0]},{c[1]},{c[2]})")
            ax[0].plot(xs, [S[c][t][0] for t in xs], **kw); ax[1].plot(xs, [S[c][t][1] + 3 * q for t in xs], **kw)
        ax[0].set_title("amplitude: log2 r of the stored value (common exponent E_DEC not included)"); ax[0].set_ylabel("log2 r")
        ax[1].set_title("phase theta, degrees (0 for a positive value, 180 for a negative value; the lines of the cells are drawn shifted by 0, 3, 6, 9, 12 degrees)")
        ax[1].set_ylim(-20, 200); ax[1].set_yticks(range(0, 181, 45)); ax[1].set_ylabel("degrees"); ax[1].set_xlabel("step tau")
        for a in ax: a.grid(True, linewidth=0.3)
        ax[0].legend(fontsize=8, ncol=5)
        fig.suptitle(f"{P}: real cells read as octonions with imaginary part 0; N = 8, bitexact_v1_2, no normalization, steps 0 to {n}", fontsize=12)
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
