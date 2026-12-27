#!/usr/bin/env python3
"""試作の図（回った角の合計、全 512 セル、1 枚に 8 セル、横 2 x 縦 4、64 枚、0 から 1000 歩。八元数の 45 度の置き方のパターン 1）。v6、2026-12-27

定義は同じフォルダの「定義_試作_回った角の合計_全512セル_1枚に8セル_横2縦4_64枚_0から1000歩_八元数45度パターン1_20261227.md」。
v5 を写し、歩の範囲を 0 から 1000 に、縦軸を B(1000) の最大に合わせた。計算は変えていない。
保存済みの状態ファイルを読むだけ。走行系は動かさない。Tri の演算はしない。
出力（このフォルダの中だけ。logs があれば何も始めない）: data/、figures/、logs/、sha256.tsv
使い方（このフォルダで）: python3 -B このファイル start"""
import hashlib, math, os, sys, time
from collections import Counter
from pathlib import Path
HERE = Path(__file__).resolve().parent; F = HERE.parent
NAME = "octonion_deg45_pattern_1_left_strides_1_1_1"
D = F / "run_n8_octonion_45_degree_steps_4_patterns_bitexact_v1_2_no_normalization_1000_steps_all_states_saved_20261227" / "runs" / "pattern_1_left_strides_1_1_1"
N = 8; CELLS = [(i, j, k) for i in range(N) for j in range(N) for k in range(N)]
STEPS = 1000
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

def work():
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    DATA.mkdir(); FIG.mkdir()
    S = {c: [] for c in CELLS}; last = {}; sign = {c: 1 for c in CELLS}; tot = {c: 0.0 for c in CELLS}
    say(f"== {NAME}: all {len(CELLS)} cells; steps 0 to {STEPS}")
    with open(DATA / f"sum_of_the_angles_turned_{NAME}.tsv", "w") as f:
        f.write("tau\ti\tj\tk\tsign_s\tangle_b_turned_at_this_step_degrees\tsum_B_of_the_angles_turned_degrees\n")
        for t in range(STEPS + 1):
            d = dict(read_all(D / "states" / f"state_tau_{t:06d}.tri2")); assert len(d) == len(CELLS), t
            for c in CELLS:
                n = unit(d[c]); assert n is not None, (t, c)
                b = NAN
                if c in last:
                    ip = sum(p * q for p, q in zip(n, last[c])) * sign[c]   # 内積（今の符号のまま）
                    if ip < 0: sign[c] = -sign[c]; ip = -ip
                    b = math.degrees(math.acos(min(1.0, ip))); tot[c] += b
                last[c] = [sign[c] * x for x in n]; S[c].append((b, tot[c]))
                f.write(f"{t}\t{c[0]}\t{c[1]}\t{c[2]}\t{sign[c]}\t{b!r}\t{tot[c]!r}\n")
    with open(DATA / "summary_B_at_step_1000.tsv", "w") as f:
        f.write("i\tj\tk\tB_at_step_1000_degrees\tB_at_step_1000_in_turns\tsmallest_b\tlargest_b\tmean_b\n")
        for c in CELLS:
            B = [x[0] for x in S[c][1:]]; f.write(f"{c[0]}\t{c[1]}\t{c[2]}\t{tot[c]!r}\t{tot[c] / 360!r}\t{min(B)!r}\t{max(B)!r}\t{sum(B) / len(B)!r}\n")
    V = sorted((tot[c], c) for c in CELLS); top = V[-1][0]
    say(f"   B(1000) over the 512 cells: smallest {V[0][0]:.1f}, largest {top:.1f}, mean {sum(v for v, _ in V) / len(V):.1f} degrees")
    say(f"   cells in bins of 5000 degrees of B(1000) (lower edge: cells): {dict(sorted(Counter(int(v // 5000) * 5000 for v, _ in V).items()))}")
    say(f"   5 cells with the smallest B(1000): {[(c, round(v, 1)) for v, c in V[:5]]}")
    say(f"   5 cells with the largest B(1000): {[(c, round(v, 1)) for v, c in V[-5:]]}")
    xs = list(range(STEPS + 1)); ymax = top * 1.04
    for i in range(N):
        for j in range(N):
            fig, ax = plt.subplots(4, 2, figsize=(12, 13), sharex=True, sharey=True); ax = ax.ravel()
            for k in range(N):
                c = (i, j, k)
                ax[k].plot(xs, [S[c][t][1] for t in xs], linewidth=0.9, color="C0")
                ax[k].set_title(f"cell ({i},{j},{k}): B(1000) = {tot[c]:.0f} degrees = {tot[c] / 360:.1f} turns", fontsize=10); ax[k].set_ylim(0, ymax); ax[k].grid(True, linewidth=0.3)
            for a_ in ax[0::2]: a_.set_ylabel("degrees")
            ax[6].set_xlabel("step tau"); ax[7].set_xlabel("step tau")
            fig.suptitle(f"{NAME}: sum B of the angles turned, cells ({i},{j},k), k = 0 to 7; steps 0 to {STEPS}; x and -x read as the same direction", fontsize=11)
            fig.tight_layout(rect=(0, 0, 1, 0.97)); fig.savefig(FIG / f"{NAME}_cells_i_{i}_j_{j}_k_0_to_7_steps_0_to_{STEPS}.png", dpi=90); plt.close(fig)
        say(f"   written the 8 figures of i = {i}")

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
