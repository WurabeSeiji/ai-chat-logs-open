#!/usr/bin/env python3
"""八元数の走行 6 本（N = 8）の歩数を拡大した図と、前の歩の値との角（選んだ 5 セル、9 本のグラフ）。v1、2026-12-27

定義は同じフォルダの「定義_八元数の走行6本_歩数を拡大した図と_前の歩の値との角_選んだ5セル_9本のグラフ_20261227.md」。
同じ日の八元数の図のプログラム v1 を元に、読む走行、描く歩の範囲、前の歩の値との角を足した。
保存済みの状態ファイルを読むだけ。走行系は動かさない。Tri の演算はしない。
出力（このフォルダの中だけ。logs があれば何も始めない）: data/、figures/、logs/、sha256.tsv
使い方（このフォルダで）: python3 -B このファイル start"""
import hashlib, math, os, sys, time
from collections import Counter
from pathlib import Path
HERE = Path(__file__).resolve().parent; F = HERE.parent
R45 = F / "run_n8_octonion_45_degree_steps_4_patterns_bitexact_v1_2_no_normalization_1000_steps_all_states_saved_20261227" / "runs"
RU = F / "run_n8_octonion_unit_size_steps_2_patterns_closed_60_degrees_and_not_closed_bitexact_v1_2_no_normalization_1000_steps_all_states_saved_20261227" / "runs"
RUNS = [("deg45_pattern_1_left_strides_1_1_1", R45 / "pattern_1_left_strides_1_1_1"), ("deg45_pattern_2_left_strides_1_2_4", R45 / "pattern_2_left_strides_1_2_4"),
        ("deg45_pattern_3_left_strides_3_5_6", R45 / "pattern_3_left_strides_3_5_6"), ("deg45_pattern_4_right_strides_1_1_1", R45 / "pattern_4_right_strides_1_1_1"),
        ("unit_pattern_1_closed_60_degrees", RU / "pattern_1_closed_60_degrees"), ("unit_pattern_2_not_closed_cos_15_over_16", RU / "pattern_2_not_closed_cos_15_over_16")]
CELLS = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (3, 5, 6)]
STEPS = 1000; WINDOWS = [(0, 24), (500, 524)]
LOGS = HERE / "logs"; DATA = HERE / "data"; FIG = HERE / "figures"
NAN = float("nan")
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

def amp_phase(v, top):
    im = math.sqrt(sum(x * x for x in v[1:])); r = math.sqrt(v[0] * v[0] + im * im)
    theta = math.degrees(math.atan2(im, v[0]))
    phi = [theta * x / im for x in v[1:]] if im > 0 else [NAN] * 7
    return math.log2(r) + top, theta, phi

def angle(u, v):  # 8 成分のベクトルの角（度）
    c = sum(p * q for p, q in zip(u, v)) / math.sqrt(sum(p * p for p in u) * sum(q * q for q in v))
    return math.degrees(math.acos(max(-1.0, min(1.0, c))))

def work():
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    DATA.mkdir(); FIG.mkdir()
    for name, D in RUNS:
        say(f"== {name}: reading {STEPS + 1} state files"); S = {c: [] for c in CELLS}; prev = {c: None for c in CELLS}
        with open(DATA / f"phase_and_step_angle_{name}.tsv", "w") as f:
            f.write("tau\ti\tj\tk\tlog2_of_the_amplitude_of_the_stored_value\ttheta_degrees\t" + "\t".join(f"phi_{m}_degrees" for m in range(1, 8)) + "\tangle_a_to_the_value_of_the_step_before_degrees\tangle_b_min_of_a_and_180_minus_a_degrees\n")
            for t in range(STEPS + 1):
                E, got = read_cells(D / "states" / f"state_tau_{t:06d}.tri2")
                for c in CELLS:
                    v, top = to_floats(got[c])
                    if v is None: la, th, phi, a = NAN, NAN, [NAN] * 7, NAN
                    else:
                        la, th, phi = amp_phase(v, top); a = angle(prev[c], v) if prev[c] is not None else NAN
                    prev[c] = v; b = min(a, 180 - a) if not math.isnan(a) else NAN; S[c].append((la, phi, a, b))
                    f.write(f"{t}\t{c[0]}\t{c[1]}\t{c[2]}\t{la!r}\t{th!r}\t" + "\t".join(repr(x) for x in phi) + f"\t{a!r}\t{b!r}\n")
        for c in CELLS:
            A = [x[2] for x in S[c][1:] if not math.isnan(x[2])]; B = [x[3] for x in S[c][1:] if not math.isnan(x[3])]
            bins = Counter(min(int(x // 15), 11) * 15 for x in A); b5 = Counter(min(int(x // 5), 17) * 5 for x in B); top5 = b5.most_common(1)[0]
            say(f"   cell {c}: a(t), {len(A)} steps: smallest {min(A):.3f}, largest {max(A):.3f}, mean {sum(A) / len(A):.3f}; steps in bins of 15 degrees (lower edge: steps): {dict(sorted(bins.items()))}")
            say(f"      b(t) = min(a, 180 - a): smallest {min(B):.3f}, largest {max(B):.3f}, mean {sum(B) / len(B):.3f}; bin of 5 degrees with the most steps: {top5[0]} to {top5[0] + 5}: {top5[1]} steps")
            say(f"      a(t) at steps 1 to 16: {[round(x[2], 1) for x in S[c][1:17]]}")
        for lo, hi in WINDOWS:
            fig, ax = plt.subplots(3, 3, figsize=(20, 13), sharex=True); ax = ax.ravel(); xs = list(range(lo, hi + 1))
            for c in CELLS:
                kw = dict(marker="o", markersize=4, linewidth=0.9, label=f"cell ({c[0]},{c[1]},{c[2]})")
                ax[0].plot(xs, [S[c][t][0] for t in xs], **kw)
                for m in range(7): ax[m + 1].plot(xs, [S[c][t][1][m] for t in xs], **kw)
                ax[8].plot(xs, [S[c][t][2] for t in xs], **kw)
            ax[0].set_title("amplitude: log2 r of the stored value (E_DEC not included)"); ax[0].set_ylabel("log2 r")
            for m in range(7):
                ax[m + 1].set_title(f"phase part phi_{m + 1} (along e_{m + 1}), degrees"); ax[m + 1].set_ylim(-185, 185); ax[m + 1].set_yticks(range(-180, 181, 45))
            ax[8].set_title("angle a between the value of the step before and the value of this step, degrees"); ax[8].set_ylim(-5, 185); ax[8].set_yticks(range(0, 181, 45))
            for a_ in ax: a_.grid(True, linewidth=0.3); a_.set_xticks(range(lo, hi + 1, 2))
            for a_ in ax[6:]: a_.set_xlabel("step tau")
            ax[0].legend(fontsize=8, ncol=2)
            fig.suptitle(f"{name}: N = 8, octonion cells, no normalization, steps {lo} to {hi}", fontsize=13)
            fig.tight_layout(rect=(0, 0, 1, 0.97)); out = FIG / f"{name}_steps_{lo}_to_{hi}.png"; fig.savefig(out, dpi=100); plt.close(fig); say(f"   written {out.name}")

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
