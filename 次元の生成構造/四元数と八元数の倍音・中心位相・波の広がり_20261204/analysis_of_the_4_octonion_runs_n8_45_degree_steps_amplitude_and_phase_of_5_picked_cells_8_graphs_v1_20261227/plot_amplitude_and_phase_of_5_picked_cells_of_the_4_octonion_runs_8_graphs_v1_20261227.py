#!/usr/bin/env python3
"""八元数のセルの振幅と位相（選んだ 5 セル、8 本のグラフ）。v1、2026-12-27

定義は同じフォルダの「定義_八元数の振幅と位相_選んだ5セル_8本のグラフ_20261227.md」。
保存済みの状態ファイルを読むだけ。走行系は動かさない。Tri の演算はしない。
出力（このフォルダの中だけ。logs があれば何も始めない）: data/phase_<パターン>.tsv、figures/<パターン>_steps_0_to_<n>.png、logs/、sha256.tsv
使い方（このフォルダで）: python3 -B このファイル start"""
import hashlib, math, os, sys, time
from pathlib import Path
HERE = Path(__file__).resolve().parent; F = HERE.parent
RUNS = F / "run_n8_octonion_45_degree_steps_4_patterns_bitexact_v1_2_no_normalization_1000_steps_all_states_saved_20261227" / "runs"
PATTERNS = ["pattern_1_left_strides_1_1_1", "pattern_2_left_strides_1_2_4", "pattern_3_left_strides_3_5_6", "pattern_4_right_strides_1_1_1"]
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

def to_floats(parts):  # 8 個の (a, s) -> 共通の 2 のべき乗 top を外した浮動小数 8 個と top
    top = max((abs(a).bit_length() + s for a, s in parts if a != 0), default=None)
    if top is None: return None, None
    out = []
    for a, s in parts:
        if a == 0: out.append(0.0); continue
        L = abs(a).bit_length(); cut = max(0, L - 64)
        out.append(math.ldexp(float(a >> cut if a > 0 else -((-a) >> cut)), s + cut - top))
    return out, top

def read_cells(path):
    want = {f"{c[0]} {c[1]} {c[2]} ": c for c in CELLS}; got = {}; E = None
    with open(path) as f:
        for l in f:
            if l.startswith("E_DEC"): E = l.split()[1]
            elif l.startswith("FORMAT"): assert l.split()[1] == "BIGEXP_OCTONION_HEX", l
            elif l[:6] in want:
                t = l.split(); assert len(t) == 19, path
                got[want[l[:6]]] = [tok(t[3 + 2 * d], t[4 + 2 * d]) for d in range(8)]
    assert len(got) == len(CELLS) and E is not None, path
    return E, got

def amp_phase(parts):
    v, top = to_floats(parts)
    if v is None: return None
    im = math.sqrt(sum(x * x for x in v[1:])); r = math.sqrt(v[0] * v[0] + im * im)
    theta = math.degrees(math.atan2(im, v[0]))
    phi = [theta * x / im for x in v[1:]] if im > 0 else [float("nan")] * 7
    return math.log2(r) + top, theta, phi

def work():
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    DATA.mkdir(); FIG.mkdir()
    for p in PATTERNS:
        say(f"{p}: reading {STEPS + 1} state files"); S = {c: [] for c in CELLS}
        with open(DATA / f"phase_{p}.tsv", "w") as f:
            f.write("tau\ti\tj\tk\tdecimal_digits_of_E_DEC\tlog2_of_the_amplitude_of_the_stored_value\ttheta_degrees\t" + "\t".join(f"phi_{m}_degrees" for m in range(1, 8)) + "\n")
            for t in range(STEPS + 1):
                E, got = read_cells(RUNS / p / "states" / f"state_tau_{t:06d}.tri2")
                for c in CELLS:
                    la, th, phi = amp_phase(got[c]); S[c].append((la, th, phi))
                    f.write(f"{t}\t{c[0]}\t{c[1]}\t{c[2]}\t{len(E.lstrip('-'))}\t{la!r}\t{th!r}\t" + "\t".join(repr(x) for x in phi) + "\n")
        for n in RANGES:
            fig, ax = plt.subplots(4, 2, figsize=(16, 14), sharex=True); ax = ax.ravel(); xs = list(range(n + 1))
            for c in CELLS:
                lab = f"cell ({c[0]},{c[1]},{c[2]})"; kw = dict(marker="o", markersize=3 if n <= 100 else 0.8, linewidth=0.8 if n <= 100 else 0.3, label=lab)
                ax[0].plot(xs, [S[c][t][0] for t in xs], **kw)
                for m in range(7): ax[m + 1].plot(xs, [S[c][t][2][m] for t in xs], **kw)
            ax[0].set_title("amplitude: log2 r of the stored value (common exponent E_DEC not included)"); ax[0].set_ylabel("log2 r")
            for m in range(7):
                ax[m + 1].set_title(f"phase part phi_{m + 1} (along e_{m + 1}), degrees"); ax[m + 1].set_ylim(-185, 185); ax[m + 1].set_yticks(range(-180, 181, 45)); ax[m + 1].set_ylabel("degrees")
            for a in ax: a.grid(True, linewidth=0.3)
            ax[6].set_xlabel("step tau"); ax[7].set_xlabel("step tau"); ax[0].legend(fontsize=8, ncol=3)
            fig.suptitle(f"{p}: x = r exp(u theta), phi_m = theta u_m; N = 8, octonion cells, no normalization, steps 0 to {n}", fontsize=12)
            fig.tight_layout(rect=(0, 0, 1, 0.97)); out = FIG / f"{p}_steps_0_to_{n}.png"; fig.savefig(out, dpi=110); plt.close(fig); say(f"   written {out.name}")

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
