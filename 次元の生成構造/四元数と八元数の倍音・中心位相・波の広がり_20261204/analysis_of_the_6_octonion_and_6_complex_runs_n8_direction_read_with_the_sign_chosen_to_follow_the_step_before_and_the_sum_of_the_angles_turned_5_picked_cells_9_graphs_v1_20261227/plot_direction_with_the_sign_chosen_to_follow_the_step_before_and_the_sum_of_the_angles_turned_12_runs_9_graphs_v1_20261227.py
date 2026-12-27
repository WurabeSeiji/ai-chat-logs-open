#!/usr/bin/env python3
"""反転を符号の付け替えとして読む図（向きの 8 成分と、回った角の合計。八元数 6 本と複素数 6 本、N = 8、選んだ 5 セル）。v1、2026-12-27

定義は同じフォルダの「定義_反転を符号の付け替えとして読む_向きの8成分と回った角の合計_八元数6本と複素数6本_20261227.md」。
同じ日の拡大図のプログラム v1 を元にした。保存済みの状態ファイルを読むだけ。走行系は動かさない。Tri の演算はしない。
出力（このフォルダの中だけ。logs があれば何も始めない）: data/、figures/、logs/、sha256.tsv
使い方（このフォルダで）: python3 -B このファイル start"""
import hashlib, math, os, sys, time
from pathlib import Path
HERE = Path(__file__).resolve().parent; F = HERE.parent
RC = F / "run_n8_control_2_complex_bitexact_v1_2_6_files_same_as_the_v1_1_runs_no_normalization_1000_steps_all_states_saved_20261227" / "runs"
R45 = F / "run_n8_octonion_45_degree_steps_4_patterns_bitexact_v1_2_no_normalization_1000_steps_all_states_saved_20261227" / "runs"
RU = F / "run_n8_octonion_unit_size_steps_2_patterns_closed_60_degrees_and_not_closed_bitexact_v1_2_no_normalization_1000_steps_all_states_saved_20261227" / "runs"
RUNS = [("complex_" + n, RC / n) for n in ["set_2_shape_period_1_phase_fixed", "set_3_shape_period_2_phase_period_8", "set_4_cells_of_different_sizes",
            "set_5_zero_cells_at_the_end_of_the_2x2x2_enumeration", "chirp_c_1_b_3_moving_pattern", "chirp_c_1_b_15_control_pattern_does_not_move"]] + \
       [("octonion_deg45_" + n, R45 / n) for n in ["pattern_1_left_strides_1_1_1", "pattern_2_left_strides_1_2_4", "pattern_3_left_strides_3_5_6", "pattern_4_right_strides_1_1_1"]] + \
       [("octonion_unit_" + n, RU / n) for n in ["pattern_1_closed_60_degrees", "pattern_2_not_closed_cos_15_over_16"]]
FIXED = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (3, 5, 6)]
STEPS = 1000; WINDOWS = [(0, 40), (0, 1000)]
LOGS = HERE / "logs"; DATA = HERE / "data"; FIG = HERE / "figures"
NAN = float("nan"); NPART = {"BIGEXP_COMPLEX_HEX": 2, "BIGEXP_OCTONION_HEX": 8}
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
    DATA.mkdir(); FIG.mkdir(); ZERO = [(0, 0)] * 8
    for name, D in RUNS:
        first = read_all(D / "states" / "state_tau_000000.tri2"); nonzero0 = [c for c, p in first if any(a != 0 for a, _ in p)]
        if all(c in nonzero0 for c in FIXED): CELLS = FIXED; rule = "the 5 fixed cells"
        else: CELLS = nonzero0[:5]; rule = "the first 5 cells not zero at step 0 in the order of the lines"
        say(f"== {name}: picked: {rule}: {CELLS}")
        S = {c: [] for c in CELLS}; last = {c: None for c in CELLS}; sign = {c: 1 for c in CELLS}; tot = {c: 0.0 for c in CELLS}
        with open(DATA / f"direction_{name}.tsv", "w") as f:
            f.write("tau\ti\tj\tk\tsign_s\t" + "\t".join(f"m_{x}" for x in range(8)) + "\tangle_b_turned_at_this_step_degrees\tsum_B_of_the_angles_turned_degrees\treversal_at_this_step\n")
            for t in range(STEPS + 1):
                d = dict(read_all(D / "states" / f"state_tau_{t:06d}.tri2"))
                for c in CELLS:
                    n = unit(d.get(c, ZERO))
                    if n is None: S[c].append(([NAN] * 8, NAN, tot[c], 0)); f.write(f"{t}\t{c[0]}\t{c[1]}\t{c[2]}\t\t" + "\t" * 8 + f"\t{tot[c]!r}\t0\n"); continue
                    b = NAN; rev = 0
                    if last[c] is not None:
                        ip = sum(p * q for p, q in zip(n, last[c])) * sign[c]   # 内積（今の符号のまま）
                        if ip < 0: sign[c] = -sign[c]; rev = 1; ip = -ip
                        b = math.degrees(math.acos(min(1.0, ip))); tot[c] += b
                    m = [sign[c] * x for x in n]; last[c] = m; S[c].append((m, b, tot[c], rev))
                    f.write(f"{t}\t{c[0]}\t{c[1]}\t{c[2]}\t{sign[c]}\t" + "\t".join(repr(x) for x in m) + f"\t{b!r}\t{tot[c]!r}\t{rev}\n")
        for c in CELLS:
            B = [x[1] for x in S[c] if not math.isnan(x[1])]; revs = [t for t in range(STEPS + 1) if S[c][t][3]]
            if not B: say(f"   cell {c}: no step with an angle"); continue
            mean = sum(B) / len(B); sd = math.sqrt(sum((x - mean) ** 2 for x in B) / len(B))
            say(f"   cell {c}: steps with an angle {len(B)}; reversals {len(revs)} (first steps: {revs[:10]}); b smallest {min(B):.3f}, largest {max(B):.3f}, mean {mean:.3f}, standard deviation {sd:.3f}; "
                f"B(1000) = {tot[c]:.1f} degrees = {tot[c] / 360:.2f} turns")
            say(f"      b at steps 1 to 16: {[None if math.isnan(x[1]) else round(x[1], 1) for x in S[c][1:17]]}")
        for lo, hi in WINDOWS:
            fig, ax = plt.subplots(3, 3, figsize=(20, 13), sharex=True); ax = ax.ravel(); xs = list(range(lo, hi + 1)); small = hi - lo <= 100
            for c in CELLS:
                kw = dict(marker="o", markersize=4 if small else 0.8, linewidth=0.9 if small else 0.3, label=f"cell ({c[0]},{c[1]},{c[2]})")
                for x in range(8): ax[x].plot(xs, [S[c][t][0][x] for t in xs], **kw)
                ax[8].plot(xs, [S[c][t][2] for t in xs], **kw)
            for x in range(8):
                ax[x].set_title(f"direction part m_{x} (" + ("real part" if x == 0 else f"along e_{x}") + "), sign chosen to follow the step before"); ax[x].set_ylim(-1.05, 1.05)
            ax[8].set_title("sum B of the angles turned, degrees (a straight line: the same angle at every step)"); ax[8].set_ylabel("degrees")
            for a_ in ax: a_.grid(True, linewidth=0.3)
            for a_ in ax[6:]: a_.set_xlabel("step tau")
            ax[0].legend(fontsize=8, ncol=2)
            fig.suptitle(f"{name}: N = 8, no normalization, steps {lo} to {hi}; x and -x read as the same direction", fontsize=13)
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
