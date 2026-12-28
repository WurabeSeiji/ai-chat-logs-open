#!/usr/bin/env python3
"""1 歩前の向きとの角の最小値（全歩、全 512 セル、種なしの八元数 6 本。向きは毎歩動くか）。v1、2026-12-28

定義は同じフォルダの「定義_1歩前の向きとの角の最小値_全歩_全512セル_種なしの八元数6本_向きは毎歩動くか_20261228.md」。
状態ファイルを読む関数 tok・unit・read_all は、12/27 の count_angle_to_the_direction_n_steps_before_…_v2 と同じものを写した。
保存済みの状態ファイルを読むだけ。走行系は動かさない。Tri の演算はしない。乱数は使わない。
出力（このフォルダの中だけ。logs があれば何も始めない）: data/、logs/、sha256.tsv
使い方（このフォルダで）: python3 -B このファイル start"""
import hashlib, math, os, sys, time
from pathlib import Path
HERE = Path(__file__).resolve().parent; F = HERE.parent
R45 = F / "run_n8_octonion_45_degree_steps_4_patterns_bitexact_v1_2_no_normalization_1000_steps_all_states_saved_20261227" / "runs"
RU = F / "run_n8_octonion_unit_size_steps_2_patterns_closed_60_degrees_and_not_closed_bitexact_v1_2_no_normalization_1000_steps_all_states_saved_20261227" / "runs"
RUNS = [("octonion_deg45_" + n, R45 / n) for n in ("pattern_1_left_strides_1_1_1", "pattern_2_left_strides_1_2_4", "pattern_3_left_strides_3_5_6", "pattern_4_right_strides_1_1_1")] + \
       [("octonion_unit_" + n, RU / n) for n in ("pattern_1_closed_60_degrees", "pattern_2_not_closed_cos_15_over_16")]
N = 8; CELLS = [(i, j, k) for i in range(N) for j in range(N) for k in range(N)]
STEPS = 1000; LIMITS = [1e-10, 1e-6, 1e-3, 1.0]
LOGS = HERE / "logs"; DATA = HERE / "data"
NPART = {"BIGEXP_HEX": 1, "BIGEXP_COMPLEX_HEX": 2, "BIGEXP_OCTONION_HEX": 8}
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

def read_all(path):  # 行の順の [(セル, 8 個の (a, s))]。行が無いセルは辞書に入らない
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
    import numpy as np
    DATA.mkdir(); summary = []
    for name, D in RUNS:
        say(f"== {name}: reading {STEPS + 1} state files, all {len(CELLS)} cells")
        U = np.zeros((STEPS + 1, len(CELLS), 8)); has = np.ones((STEPS + 1, len(CELLS)), dtype=bool)
        for t in range(STEPS + 1):
            d = dict(read_all(D / "states" / f"state_tau_{t:06d}.tri2"))
            for q, c in enumerate(CELLS):
                n = unit(d[c]) if c in d else None
                if n is None: has[t, q] = False
                else: U[t, q] = n
        ok = has[1:] & has[:-1]                                   # 角を数えられる（歩, セル）
        dm = np.linalg.norm(U[1:] - U[:-1], axis=2); dp = np.linalg.norm(U[1:] + U[:-1], axis=2)
        A = np.degrees(2 * np.arcsin(np.clip(np.minimum(dm, dp) / 2, 0.0, 1.0)))     # A[t-1, q] = a(c, t)
        Am = np.where(ok, A, np.inf)
        with open(DATA / f"smallest_angle_by_step_{name}.tsv", "w") as f:
            f.write("step\tsmallest_degrees\ti\tj\tk\tlargest_degrees\tmedian_degrees\t" + "\t".join(f"cells_below_{L:g}" for L in LIMITS) + "\tcells_without_direction\n")
            for t in range(1, STEPS + 1):
                row = Am[t - 1]; q = int(row.argmin()); val = A[t - 1][ok[t - 1]]
                f.write(f"{t}\t{float(row[q])!r}\t{CELLS[q][0]}\t{CELLS[q][1]}\t{CELLS[q][2]}\t{float(val.max())!r}\t{float(np.median(val))!r}\t" + "\t".join(str(int((val < L).sum())) for L in LIMITS) + f"\t{int((~has[t]).sum())}\n")
        with open(DATA / f"smallest_angle_by_cell_{name}.tsv", "w") as f:
            f.write("i\tj\tk\tsmallest_degrees\tstep_of_the_smallest\tsteps_below_1e-06\tsteps_below_1\tsteps_without_direction\n")
            for q, c in enumerate(CELLS):
                col = Am[:, q]; t = int(col.argmin())
                f.write(f"{c[0]}\t{c[1]}\t{c[2]}\t{float(col[t])!r}\t{t + 1}\t{int((col < 1e-6).sum())}\t{int((col < 1.0).sum())}\t{int((~has[1:, q]).sum())}\n")
        flat = int(Am.argmin()); t, q = divmod(flat, len(CELLS)); cnt = [int((Am < L).sum()) for L in LIMITS]
        nodir = int((~has[1:]).sum()); nod0 = int((~has[0]).sum())
        summary.append((name, int(ok.sum()), float(Am[t, q]), t + 1, CELLS[q], cnt, nodir, nod0, float(A[ok].max()), float(np.median(A[ok]))))
        say(f"   pairs (step, cell) counted: {int(ok.sum())} of {STEPS * len(CELLS)}; cells without direction, steps 1..{STEPS} together: {nodir}; at step 0: {nod0}")
        say(f"   smallest angle to the direction one step before: {float(Am[t, q])!r} degrees at step {t + 1}, cell {CELLS[q]}")
        say(f"   largest {float(A[ok].max())!r}, median {float(np.median(A[ok]))!r}")
        say("   pairs below " + ", ".join(f"{L:g} degrees: {n}" for L, n in zip(LIMITS, cnt)))
        say(f"   steps in which at least one cell is below 1e-06 degrees: {int((Am < 1e-6).any(axis=1).sum())}; cells that are below 1e-06 degrees at least once: {int((Am < 1e-6).any(axis=0).sum())}")
        say(f"   smallest of the 10 steps with the smallest values: {sorted((float(Am[x].min()), x + 1) for x in range(STEPS))[:10]}")
    with open(DATA / "summary.tsv", "w") as f:
        f.write("run\tpairs_counted\tsmallest_degrees\tstep\ti\tj\tk\t" + "\t".join(f"pairs_below_{L:g}" for L in LIMITS) + "\tpairs_without_direction_steps_1_to_1000\tcells_without_direction_at_step_0\tlargest_degrees\tmedian_degrees\n")
        for name, n, a, t, c, cnt, nodir, nod0, mx, md in summary:
            f.write(f"{name}\t{n}\t{a!r}\t{t}\t{c[0]}\t{c[1]}\t{c[2]}\t" + "\t".join(map(str, cnt)) + f"\t{nodir}\t{nod0}\t{mx!r}\t{md!r}\n")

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
