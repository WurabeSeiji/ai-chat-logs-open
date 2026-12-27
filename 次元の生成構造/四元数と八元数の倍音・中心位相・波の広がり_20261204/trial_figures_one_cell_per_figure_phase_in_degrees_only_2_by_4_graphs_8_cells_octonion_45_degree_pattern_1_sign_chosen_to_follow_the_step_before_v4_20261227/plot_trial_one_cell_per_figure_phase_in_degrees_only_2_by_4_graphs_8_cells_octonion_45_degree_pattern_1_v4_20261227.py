#!/usr/bin/env python3
"""試作の図（セルごとに 1 枚、位相を度で、横 2 x 縦 4、8 セル。八元数の 45 度の置き方のパターン 1）。v4、2026-12-27

定義は同じフォルダの「定義_試作_セルごとに1枚_位相を度で_横2縦4_8セル_八元数45度パターン1_20261227.md」。
v3 を写し、図に描く量を向きの成分から位相（度）に変えた。符号の付け替えの計算は変えていない。
保存済みの状態ファイルを読むだけ。走行系は動かさない。Tri の演算はしない。
出力（このフォルダの中だけ。logs があれば何も始めない）: data/、figures/、logs/、sha256.tsv
使い方（このフォルダで）: python3 -B このファイル start"""
import hashlib, math, os, sys, time
from pathlib import Path
HERE = Path(__file__).resolve().parent; F = HERE.parent
NAME = "octonion_deg45_pattern_1_left_strides_1_1_1"
D = F / "run_n8_octonion_45_degree_steps_4_patterns_bitexact_v1_2_no_normalization_1000_steps_all_states_saved_20261227" / "runs" / "pattern_1_left_strides_1_1_1"
CELLS = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (3, 5, 6), (1, 1, 1), (4, 4, 4), (7, 7, 7)]
STEPS = 60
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

def phase(m):  # 追った向き m -> (θ, [φ_1..φ_7])、度
    im = math.sqrt(sum(x * x for x in m[1:])); theta = math.degrees(math.atan2(im, m[0]))
    return theta, ([theta * x / im for x in m[1:]] if im > 0 else [NAN] * 7)

def work():
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    DATA.mkdir(); FIG.mkdir(); ZERO = [(0, 0)] * 8
    S = {c: [] for c in CELLS}; last = {c: None for c in CELLS}; sign = {c: 1 for c in CELLS}
    say(f"== {NAME}: cells {CELLS}; steps 0 to {STEPS}")
    with open(DATA / f"phase_{NAME}.tsv", "w") as f:
        f.write("tau\ti\tj\tk\tsign_s\ttheta_degrees\t" + "\t".join(f"phi_{x}_degrees" for x in range(1, 8)) + "\n")
        for t in range(STEPS + 1):
            d = dict(read_all(D / "states" / f"state_tau_{t:06d}.tri2"))
            for c in CELLS:
                n = unit(d.get(c, ZERO)); assert n is not None, (t, c)
                b = NAN
                if last[c] is not None:
                    ip = sum(p * q for p, q in zip(n, last[c])) * sign[c]   # 内積（今の符号のまま）
                    if ip < 0: sign[c] = -sign[c]; ip = -ip
                    b = math.degrees(math.acos(min(1.0, ip)))
                m = [sign[c] * x for x in n]; last[c] = m; th, phi = phase(m); S[c].append([th] + phi)
                f.write(f"{t}\t{c[0]}\t{c[1]}\t{c[2]}\t{sign[c]}\t{th!r}\t" + "\t".join(repr(x) for x in phi) + "\n")
    xs = list(range(STEPS + 1))
    for c in CELLS:
        fig, ax = plt.subplots(4, 2, figsize=(14, 14), sharex=True); ax = ax.ravel()
        for x in range(8):
            ax[x].plot(xs, [S[c][t][x] for t in xs], marker="o", markersize=3.5, linewidth=0.9, color="C0")
            ax[x].set_title("phase theta (size of the phase), degrees" if x == 0 else f"phase part phi_{x} (along e_{x}), degrees")
            ax[x].set_ylim(-185, 185); ax[x].set_yticks(range(-180, 181, 45)); ax[x].grid(True, linewidth=0.3)
            ax[x].axhline(0, color="gray", linewidth=0.5)
        ax[6].set_xlabel("step tau"); ax[7].set_xlabel("step tau")
        fig.suptitle(f"{NAME}, cell ({c[0]},{c[1]},{c[2]}): phase in degrees, sign chosen to follow the step before; steps 0 to {STEPS}", fontsize=12)
        fig.tight_layout(rect=(0, 0, 1, 0.97)); out = FIG / f"{NAME}_cell_{c[0]}_{c[1]}_{c[2]}_steps_0_to_{STEPS}.png"; fig.savefig(out, dpi=100); plt.close(fig); say(f"   written {out.name}")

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
