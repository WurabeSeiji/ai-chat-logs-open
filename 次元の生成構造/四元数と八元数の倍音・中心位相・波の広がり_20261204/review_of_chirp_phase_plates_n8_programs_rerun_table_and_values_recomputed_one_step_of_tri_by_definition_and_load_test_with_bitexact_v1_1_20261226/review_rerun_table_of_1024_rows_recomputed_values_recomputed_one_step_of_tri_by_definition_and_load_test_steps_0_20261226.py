#!/usr/bin/env python3
"""2 次式の位相で置いた初期値 2 種（N = 8、chirp_phase_plates_n8_..._20261226）の査読用の確認。2026-12-26
提出されたフォルダのファイルは読むだけで、書き換えない（読み込みで __pycache__ を作らないよう sys.dont_write_bytecode を立てる）。出力は全部このフォルダの out/ に書く。
走行系で歩は進めない（--steps 0）。

 R1 再実行              提出された表のプログラムと初期値のプログラムを読み込み、出力先だけ out/rerun/ に替えて make を実行し、
                        表・初期値 2 個・initial_value_files.tsv が提出物と 1 バイトも違わないかを比べる（summary.txt と make_log.txt は時刻の行だけ違うはず）。
 R2 表の 1,024 行        提出物とは別の書き方で全行を作り直して比べる。
                        ・C^e を式で直接置く: (C^e) の (（k + e) mod 8, k) 成分 = i^(floor((k + e) / 8))、ほかは 0（行列の掛け算で作らない）。
                        ・S = Σ_p C^(2 m_p) を 8×8 のガウス整数の行列の足し算で作る（ζ の係数は使わない）。
                        ・S が 0 か、i^a (1+i)^n C^s（a = 0..3、n = 0..8、s = 0, 2, 4, 6）のどれかと行列として同じか、どれでもないかで分類する。
                        ・m、違う位相の数、隣どうしの差、28 組の差の種類の数、分類、a・n・s、条件 1〜3 の列を表と比べる。
 R3 初期値ファイルの値  T[(k + m_p) mod 8][p][k] = i^(floor((k + m_p) / 8))（m_p = (c p² + b p) mod 32 をここで計算）を、提出されたファイルを照合 2 の読み込み
                        （走行系の load_state_v0_8 のとおり）で読んだ値と全 512 マス比べる。読んだ値から照合 2 の text（走行系が書く文面）を作り、ファイルと比べる。
 R4 式の前提            R3 の板 8 枚が、どの 2 枚も交換するか。Σ_p M_p² が表の a・n・s の行列と同じか。
                        定義どおりの Tri_ijk = Σ_pqr T_ipq T_qjr T_rpk を python の整数で 1 歩だけ計算し（走行系は使わない）、S M_j（板 j の (i, k) 成分）と全 512 マス比べる。
                        1 歩後の 0 でないマスの数と、その位置が元の位置・添字 i を 4 ずらした位置のどちらと同じかを書く。
 R5 奇数倍              条件 1・2・3 を満たす行の m の並びが、(c, b) = (1, 3) の並びの u 倍（mod 32）になっているか、u ごとに書く。
 R6 走行系での読み込み  走行系 bitexact_v1_1 を --normalize none --prec 576 --steps 0 --save-steps 0 --threads 1 で起動し、
                        走行系が 0 歩目として書いた状態ファイルと提出された初期値ファイルの SHA-256 を比べる。走行系が数えたマスの数（imaginary_part.tsv）も書く。
出力: out/result.txt、out/rerun/、out/load_test/<ファイル名>/、out/sha256.tsv
使い方: python3 このファイル all"""
import sys
sys.dont_write_bytecode = True
import hashlib, importlib.util, io, contextlib, itertools, os, subprocess, time
from pathlib import Path
HERE = Path(__file__).resolve().parent; F = HERE.parent; OUT = HERE / "out"
SUB = F / "chirp_phase_plates_n8_twisted_shift_c8_equals_i_table_of_s_for_all_c_b_mod_32_and_initial_values_20261226"
TABLE_PY = SUB / "table_of_s_for_plates_with_quadratic_phase_c_p2_plus_b_p_over_32_n8_20261226.py"
GEN_PY = SUB / "make_n8_initial_value_files_for_chosen_c_b_from_the_table_20261226.py"; TABLE = SUB / "results" / "table_of_s_for_all_c_b.tsv"
V11 = F / "unified_engine_v2" / "bitexact_v1_1_from_v0_8_complex_cells_normalization_by_parameter"
EXE = V11 / "tri_bitexact_complex_normalization_by_parameter_engine"
CHECK2 = V11 / "check_2_answer_check_every_step_recomputed_with_python_integers_following_the_operations_of_bitexact_v1_1_one_by_one_20261226.py"
FILES = [("chirp_c_1_b_3_moving_pattern", 1, 3), ("chirp_c_1_b_15_control_pattern_does_not_move", 1, 15)]
N = 8; PREC = 576
sha = lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()
LINES = []
def P(*a):
    s = " ".join(str(x) for x in a); LINES.append(s); print(s, flush=True)

# ---- ガウス整数 (re, im) と 8×8 の行列 ----
Z0 = (0, 0)
def gm(u, v): return (u[0] * v[0] - u[1] * v[1], u[0] * v[1] + u[1] * v[0])
def ga(u, v): return (u[0] + v[0], u[1] + v[1])
IPOW = [(1, 0), (0, 1), (-1, 0), (0, -1)]
def c_power(e):
    """C^e を式で直接置く。C e_k = e_{k+1}、C e_7 = i e_0 なので C^e e_k = i^(floor((k + e) / 8)) e_{(k + e) mod 8}（e >= 0）。"""
    M = [[Z0] * N for _ in range(N)]
    for k in range(N): M[(k + e) % N][k] = IPOW[((k + e) // N) % 4]
    return M
def madd(A, B): return [[ga(A[i][j], B[i][j]) for j in range(N)] for i in range(N)]
def mmul(A, B):
    R = [[Z0] * N for _ in range(N)]
    for i in range(N):
        for k in range(N):
            if A[i][k] != Z0:
                for j in range(N):
                    if B[k][j] != Z0: R[i][j] = ga(R[i][j], gm(A[i][k], B[k][j]))
    return R
def mscal(A, t): return [[gm(A[i][j], t) for j in range(N)] for i in range(N)]
ZERO_M = [[Z0] * N for _ in range(N)]
def forms():
    D = []
    for n in range(9):
        g = (1, 0)
        for _ in range(n): g = gm(g, (1, 1))
        for a in range(4):
            for s in (0, 2, 4, 6): D.append(((a, n, s), mscal(c_power(s), gm(IPOW[a], g))))
    return D

def load_module(path, name):
    spec = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(spec); old = sys.argv; sys.argv = [str(path)]
    with contextlib.redirect_stdout(io.StringIO()): spec.loader.exec_module(m)
    sys.argv = old; return m
def differing_lines(a, b):
    la = Path(a).read_text().split("\n"); lb = Path(b).read_text().split("\n")
    return len(la), len(lb), [n + 1 for n in range(max(len(la), len(lb))) if (la[n] if n < len(la) else None) != (lb[n] if n < len(lb) else None)]

def r1():
    P("== R1 rerun of the two submitted programs into out/rerun/ ==")
    out = OUT / "rerun"; (out / "results").mkdir(parents=True, exist_ok=True); ok = True
    tp = load_module(TABLE_PY, "submitted_table_program"); tp.OUT = out / "results"; old = sys.argv; sys.argv = [str(TABLE_PY), "make"]
    with contextlib.redirect_stdout(io.StringIO()): tp.main()
    a = sha(TABLE); b = sha(out / "results" / "table_of_s_for_all_c_b.tsv"); ok &= a == b; P(f"   results/table_of_s_for_all_c_b.tsv: submitted {a} rerun {b}: {'same' if a == b else 'DIFFERENT'}")
    la, lb, d = differing_lines(SUB / "results" / "summary.txt", out / "results" / "summary.txt"); ok &= d in ([], [1]); P(f"   results/summary.txt: lines {la} and {lb}, lines that differ (numbered from 1): {d}")
    gp = load_module(GEN_PY, "submitted_generator"); gp.HERE = out; gp.TABLE = out / "results" / "table_of_s_for_all_c_b.tsv"; sys.argv = [str(GEN_PY), "make"]
    with contextlib.redirect_stdout(io.StringIO()): gp.main()
    sys.argv = old
    for name, _, _ in FILES:
        a = sha(SUB / "init" / f"{name}.tri2"); b = sha(out / "init" / f"{name}.tri2"); ok &= a == b; P(f"   init/{name}.tri2: submitted {a} rerun {b}: {'same' if a == b else 'DIFFERENT'}")
    a = sha(SUB / "initial_value_files.tsv"); b = sha(out / "initial_value_files.tsv"); ok &= a == b; P(f"   initial_value_files.tsv: submitted {a} rerun {b}: {'same' if a == b else 'DIFFERENT'}")
    la, lb, d = differing_lines(SUB / "make_log.txt", out / "make_log.txt"); ok &= d in ([], [1]); P(f"   make_log.txt: lines {la} and {lb}, lines that differ (numbered from 1): {d}")
    P(f"   R1: {'passed' if ok else 'NOT PASSED'}"); return ok

def read_table():
    head, *rows = [l.split("\t") for l in TABLE.read_text().split("\n") if l]; return [dict(zip(head, r)) for r in rows]

def r2(rows):
    P("== R2 all 1,024 rows of the table made again in another way (C^e placed by its formula, S as a sum of 8x8 matrices, forms compared as matrices) ==")
    FM = forms(); bad = {}; kinds = {}; n = 0
    by = {(int(r["c"]), int(r["b"])): r for r in rows}
    for c, b in itertools.product(range(32), repeat=2):
        r = by[(c, b)]; m = [(c * p * p + b * p) % 32 for p in range(N)]; S = ZERO_M
        for mp in m: S = madd(S, c_power((2 * mp) % 32))
        hit = [key for key, M in FM if M == S]; assert len(hit) <= 1
        kind = "zero" if S == ZERO_M else ("kept_form" if hit else "other"); kinds[kind] = kinds.get(kind, 0) + 1
        a_, n_, s_ = (map(str, hit[0]) if hit else ("", "", ""))
        nd = [(m[p + 1] - m[p]) % 32 for p in range(N - 1)]; pair = {min((m[p] - m[q]) % 32, (m[q] - m[p]) % 32) for p in range(N) for q in range(p)}
        c1 = len(set(m)) == N; c2 = kind == "kept_form"; c3 = c2 and hit[0][2] != 0
        mine = dict(m=" ".join(map(str, m)), distinct_phases=str(len(set(m))), neighbour_differences=" ".join(map(str, nd)), distinct_pair_differences_of_28=str(len(pair)), kind_of_S=kind, a=a_, n=n_, s=s_,
                    cond1_all_phases_distinct=str(int(c1)), cond2_S_kept_form=str(int(c2)), cond3_pattern_moves=str(int(c3)), all_three=str(int(c1 and c2 and c3)))
        for k, v in mine.items():
            if r[k] != v: bad[k] = bad.get(k, 0) + 1
        n += 1
    P(f"   rows compared {n}; rows of the table {len(rows)}; columns compared: m, distinct_phases, neighbour_differences, distinct_pair_differences_of_28, kind_of_S, a, n, s, cond1, cond2, cond3, all_three")
    P(f"   cells that differ, by column: {bad if bad else 'none'}; kinds recomputed: {dict(sorted(kinds.items()))}")
    ok = not bad and n == len(rows) == 1024; P(f"   R2: {'passed' if ok else 'NOT PASSED'}"); return ok

def plates_of(c, b):
    m = [(c * p * p + b * p) % 32 for p in range(N)]; return m, [c_power(mp) for mp in m]

def r3(c2):
    P("== R3 values of the two files made in another way against the files read with the loader of check_2; text of save_state_v0_8 against the file ==")
    ok = True
    for name, c, b in FILES:
        m, Mp = plates_of(c, b); path = SUB / "init" / f"{name}.tri2"; H, M = c2.load(path, PREC); bad = nz = 0
        for i, p, k in itertools.product(range(N), repeat=3):
            z = M.get((i, p, k), c2.ZC); got = []
            for part in z:
                if part[0] == 0: got.append(0)
                else:
                    e = part[1] - PREC; v = part[0] << e if e >= 0 else part[0] >> -e; assert (v >> e if e >= 0 else v << -e) == part[0]; got.append(v)
            bad += tuple(got) != Mp[p][i][k]; nz += Mp[p][i][k] != Z0
        same_text = c2.text(int(H["N"]), PREC, int(H["TAU"]), int(H["E_DEC"]), M).encode() == path.read_bytes()
        P(f"   {name}: m_p = {m}; cells that differ {bad} of 512; cells not zero {nz}; cells in the file {len(M)}; header {H}; text the engine would write is {'the same as' if same_text else 'DIFFERENT from'} the file")
        ok &= bad == 0 and same_text and nz == len(M)
    P(f"   R3: {'passed' if ok else 'NOT PASSED'}"); return ok

def r4(rows):
    P("== R4 premises of the formula: plates commute, sum of squares = form of the table, and ONE step of Tri by its definition (python integers, not the engine) against S M_j ==")
    by = {(int(r["c"]), int(r["b"])): r for r in rows}; ok = True
    for name, c, b in FILES:
        m, Mp = plates_of(c, b); r = by[(c, b)]
        comm = sum(1 for p in range(N) for q in range(p) if mmul(Mp[p], Mp[q]) != mmul(Mp[q], Mp[p]))
        S = ZERO_M
        for M in Mp: S = madd(S, mmul(M, M))
        a, n, s = int(r["a"]), int(r["n"]), int(r["s"]); g = (1, 0)
        for _ in range(n): g = gm(g, (1, 1))
        same_S = S == mscal(c_power(s), gm(IPOW[a], g))
        T = {(i, p, k): Mp[p][i][k] for i, p, k in itertools.product(range(N), repeat=3) if Mp[p][i][k] != Z0}
        row = {};
        for (i, p, q), v in T.items(): row.setdefault(i, []).append((p, q, v))
        U = {}
        for i in range(N):
            for (p, q, v1) in row.get(i, []):
                for (j, r_, v2) in row.get(q, []):
                    for (p2, k, v3) in row.get(r_, []):
                        if p2 == p: U[(i, j, k)] = ga(U.get((i, j, k), Z0), gm(gm(v1, v2), v3))
        U = {c_: v for c_, v in U.items() if v != Z0}
        SM = {}
        for j in range(N):
            X = mmul(S, Mp[j])
            for i in range(N):
                for k in range(N):
                    if X[i][k] != Z0: SM[(i, j, k)] = X[i][k]
        same_tri = U == SM; pos0 = set(T); pos1 = set(U); shifted = {((i + 4) % N, j, k) for (i, j, k) in pos0}
        vals = sorted(set(U.values()))
        P(f"   {name}: pairs of plates that do not commute {comm} of 28; sum of squares {'same as' if same_S else 'DIFFERENT from'} i^{a} (1+i)^{n} C^{s} of the table; "
          f"Tri by its definition after one step {'same as' if same_tri else 'DIFFERENT from'} S M_j in all cells; cells not zero after one step {len(U)}; "
          f"their positions: same as at step 0: {pos1 == pos0}, same as step 0 moved by 4 in the first index: {pos1 == shifted}; values met after one step (re, im): {vals}")
        ok &= comm == 0 and same_S and same_tri
    P(f"   R4: {'passed' if ok else 'NOT PASSED'}"); return ok

def r5(rows):
    P("== R5 rows with all three conditions: is the sequence m the sequence of (c, b) = (1, 3) times u (mod 32)? ==")
    base = [int(t) for t in next(r for r in rows if r["c"] == "1" and r["b"] == "3")["m"].split()]; sel = [r for r in rows if r["all_three"] == "1"]; seqs = {}
    for r in sel: seqs.setdefault(r["m"], []).append((int(r["c"]), int(r["b"])))
    ok = True
    for mseq, cb in sorted(seqs.items(), key=lambda kv: kv[1]):
        m = [int(t) for t in mseq.split()]; us = [u for u in range(32) if [(u * x) % 32 for x in base] == m]
        P(f"   (c, b) {cb}: m = {mseq}: multipliers u that give it: {us}"); ok &= any(u % 2 == 1 for u in us)
    P(f"   rows with all three conditions {len(sel)}; different sequences {len(seqs)}"); P(f"   R5 (every sequence is an odd multiple of the sequence of (1, 3)): {'passed' if ok else 'NOT PASSED'}"); return ok

def r6():
    P("== R6 load test: the engine bitexact_v1_1 reads each file and writes the state of step 0 (no step is made: --steps 0) ==")
    P(f"   engine binary sha256 {sha(EXE)}; engine source sha256 {sha(V11 / 'tri_bitexact_complex_normalization_by_parameter_engine.cpp')}"); ok = True
    for name, _, _ in FILES:
        d = OUT / "load_test" / name; d.mkdir(parents=True, exist_ok=True); init = SUB / "init" / f"{name}.tri2"
        args = ["--normalize", "none", "--prec", str(PREC), "--steps", "0", "--save-steps", "0", "--threads", "1", "--init-file", os.path.relpath(init, HERE), "--out-dir", os.path.relpath(d, HERE)]
        (d / "command.txt").write_text(os.path.relpath(EXE, HERE) + " " + " ".join(args) + "\n（実行した場所: この確認プログラムのあるフォルダ）\n")
        r = subprocess.run([str(EXE)] + args, capture_output=True, text=True, cwd=str(HERE)); (d / "engine_stdout_captured.txt").write_text(r.stdout); (d / "engine_stderr_captured.txt").write_text(r.stderr)
        st = d / "states" / "state_tau_000000.tri2"
        if r.returncode != 0 or not st.exists():
            P(f"   {name}: exit code {r.returncode}, state of step 0 {'written' if st.exists() else 'NOT written'}; stderr: {r.stderr.strip()[:300]}"); ok = False; continue
        a = sha(init); b = sha(st); im = (d / "imaginary_part.tsv").read_text().rstrip("\n").split("\n")
        P(f"   {name}: exit code 0; file {a}, state of step 0 written by the engine {b}: {'same' if a == b else 'DIFFERENT'}; imaginary_part.tsv has {len(im) - 1} row(s), "
          f"step 0: cells not zero, real part not zero, imaginary part not zero = {im[1].split(chr(9))[1:]}; stderr {len(r.stderr)} bytes")
        ok &= a == b and len(im) == 2
    P(f"   R6: {'passed' if ok else 'NOT PASSED'}"); return ok

def main():
    if len(sys.argv) < 2 or sys.argv[1] != "all": print(__doc__); return
    OUT.mkdir(exist_ok=True); P(f"started {time.strftime('%Y-%m-%d %H:%M:%S')}"); P("inputs (sha256):")
    for p in [TABLE_PY, GEN_PY, TABLE, SUB / "initial_value_files.tsv", CHECK2] + [SUB / "init" / f"{n}.tri2" for n, _, _ in FILES]: P(f"   {sha(p)}  {os.path.relpath(p, F)}")
    c2 = load_module(CHECK2, "check_2"); rows = read_table()
    res = [("R1", r1()), ("R2", r2(rows)), ("R3", r3(c2)), ("R4", r4(rows)), ("R5", r5(rows)), ("R6", r6())]
    P("== all =="); P("   " + ", ".join(f"{k} {'passed' if v else 'NOT PASSED'}" for k, v in res)); P(f"finished {time.strftime('%Y-%m-%d %H:%M:%S')}")
    (OUT / "result.txt").write_text("\n".join(LINES) + "\n")
    files = sorted(p for p in OUT.rglob("*") if p.is_file() and p.name != "sha256.tsv")
    (OUT / "sha256.tsv").write_text("".join(f"{sha(p)}\t{os.path.relpath(p, HERE)}\n" for p in [Path(__file__).resolve()] + files))
main()
