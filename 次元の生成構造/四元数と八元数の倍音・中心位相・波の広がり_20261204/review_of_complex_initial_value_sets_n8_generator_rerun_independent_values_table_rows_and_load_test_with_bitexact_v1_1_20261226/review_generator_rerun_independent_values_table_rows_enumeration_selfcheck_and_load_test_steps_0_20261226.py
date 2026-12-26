#!/usr/bin/env python3
"""N = 8 の複素数の初期値 5 組（complex_initial_value_sets_n8_exact_cells_5_sets_initial_values_only_20261226）の査読用の確認。2026-12-26
提出されたフォルダのファイルは読むだけで、書き換えない。出力は全部このフォルダの out/ に書く。

 R1 生成プログラムの再実行  提出された生成プログラムを読み込み、出力先だけ out/rerun/ に替えて make を実行し、
                            init/ の 5 個と initial_value_sets.tsv が提出物と 1 バイトも違わないかを比べる（make_log.txt は時刻の行だけ違うはず）。
 R2 値の独立な計算          提出物とは別の書き方で値を作り、提出されたファイルを照合 2 の読み込み（走行系の load_state_v0_8 のとおり）で読んだ値と全 512 マス比べる。
                            ・2×2×2 の状態 L は、組 1 は packed_lib の A1 の行、組 2〜5 は数え上げの表の「0 歩目の形」の列（番号からの復元は使わない）から取る。
                            ・値は分数（fractions.Fraction）の複素数で i^a (1+i)^n を掛け算して作る（負の n は 1/(1+i) = (1 − i)/2 を掛ける）。
                            ・T[i,j,k] = L[i2,j2,k2] L[i1,j1,k1] L[i0,j0,k0]。
                            さらに、読んだ値から照合 2 の text（走行系の save_state_v0_8 が書く文面）を作り、提出されたファイルと 1 バイトも違わないかを比べる。
 R3 表の行の検算            組 2〜5 に選ばれた 2×2×2 の 4 状態について、数え上げプログラムとは別の書き方（分数の複素数、定義どおりの Tri_ijk = Σ_pqr T_ipq T_qjr T_rpk）で
                            40 歩（数え上げと同じ歩数）進め、毎歩 0 でない最初のマスで割った形を記録して、表の 0 のマスの数・形の周期・周期に入る歩・基準のマスの位相の最後の 8 歩と比べる。
                            これは 2×2×2 の表の行の検算で、N = 8 の Tri は計算しない。
 R4 数え上げの selfcheck    数え上げプログラムを selfcheck で起動し、表示と終了コードを記録する（このモードはファイルを書かない）。
 R5 走行系での読み込み      走行系 bitexact_v1_1 を --normalize none --prec 576 --steps 0 --save-steps 0 --threads 1 で起動し（歩は進めない）、
                            走行系が 0 歩目として書いた状態ファイルと、提出された初期値ファイルの SHA-256 を比べる。
                            走行系の imaginary_part.tsv の 0 歩目の行（0 でないマス・実部が 0 でないマス・虚部が 0 でないマスの数）を initial_value_sets.tsv の数と比べる。
出力: out/result.txt（各確認の結果）、out/rerun/、out/load_test/<組>/（走行系の出力一式と command.txt）、out/sha256.tsv
使い方: python3 このファイル all"""
import hashlib, importlib.util, io, contextlib, itertools, os, re, subprocess, sys, time
from fractions import Fraction as Fr
from pathlib import Path
HERE = Path(__file__).resolve().parent; F = HERE.parent; OUT = HERE / "out"
SUB = F / "complex_initial_value_sets_n8_exact_cells_5_sets_initial_values_only_20261226"
GEN = SUB / "make_n8_complex_initial_value_files_5_sets_initial_values_only_20261226.py"
ENUM_DIR = F / "exact_cells_8_phases_times_power_of_2_enumeration_of_2x2x2_states_closed_under_tri_20261226"
ENUM = ENUM_DIR / "enumerate_2x2x2_states_of_cells_i_a_times_1_plus_i_n_closed_under_tri_20261226.py"
KEPT = ENUM_DIR / "results" / "states_kept_never_fail_not_all_zero_not_real_equivalent.tsv"
V11 = F / "unified_engine_v2" / "bitexact_v1_1_from_v0_8_complex_cells_normalization_by_parameter"
EXE = V11 / "tri_bitexact_complex_normalization_by_parameter_engine"
CHECK2 = V11 / "check_2_answer_check_every_step_recomputed_with_python_integers_following_the_operations_of_bitexact_v1_1_one_by_one_20261226.py"
PACKED = V11 / "packed_lib_product_states_of_2x2x2_levels_state_files_engine_and_readout_keep_equals_prec_for_bitexact_v1_1_20261226.py"
PREC = 576; STEPS_2X2X2 = 40
SETS = [("set_1_real_control_array_1", None), ("set_2_shape_period_1_phase_fixed", ("A", 36212)), ("set_3_shape_period_2_phase_period_8", ("A", 16546)),
        ("set_4_cells_of_different_sizes", ("B", 210443)), ("set_5_zero_cells_at_the_end_of_the_2x2x2_enumeration", ("A", 1188))]
C2 = list(itertools.product(range(2), repeat=3))
sha = lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()
LINES = []
def P(*a):
    s = " ".join(str(x) for x in a); LINES.append(s); print(s, flush=True)

# ---- 分数の複素数 (re, im) ----
def cm(u, v): return (u[0] * v[0] - u[1] * v[1], u[0] * v[1] + u[1] * v[0])
ONE = (Fr(1), Fr(0)); II = (Fr(0), Fr(1)); OPI = (Fr(1), Fr(1)); OPI_INV = (Fr(1, 2), Fr(-1, 2))
def cell_value(a, n):
    v = ONE
    for _ in range(a): v = cm(v, II)
    for _ in range(abs(n)): v = cm(v, OPI if n > 0 else OPI_INV)
    return v
def cdiv(u, v):
    d = v[0] * v[0] + v[1] * v[1]; return cm(u, (v[0] / d, -v[1] / d))

def table_row(stage, index):
    with open(KEPT) as f:
        for l in f:
            r = l.rstrip("\n").split("\t")
            if r[0] == stage and r[1] == str(index): return r
    raise SystemExit(f"row {stage} {index} not in the table")
def level_of_set(src):
    """2×2×2 の状態を (a, n) の 8 個で返す。組 1 は packed_lib の A1 の行、ほかは表の「0 歩目の形」の列（符号 a + 4n）。"""
    if src is None:
        m = re.search(r"^A1 = \[([^\]]*)\]", PACKED.read_text(), re.M); v = [int(t) for t in m.group(1).split(",")]
        return [(0, 0) if t == 1 else (2, 0) for t in v]
    return [(int(c) % 4, int(c) // 4) for c in table_row(*src)[6].split()]

def r1(gen_module):
    P("== R1 rerun of the submitted generator into out/rerun/ ==")
    out = OUT / "rerun"; out.mkdir(parents=True, exist_ok=True); gen_module.HERE = out; old = sys.argv; sys.argv = [str(GEN), "make"]
    with contextlib.redirect_stdout(io.StringIO()): gen_module.main()
    sys.argv = old; ok = True
    for name, _ in SETS:
        a = sha(SUB / "init" / f"{name}.tri2"); b = sha(out / "init" / f"{name}.tri2"); same = a == b; ok &= same
        P(f"   init/{name}.tri2: submitted {a} rerun {b}: {'same' if same else 'DIFFERENT'}")
    a = sha(SUB / "initial_value_sets.tsv"); b = sha(out / "initial_value_sets.tsv"); ok &= a == b; P(f"   initial_value_sets.tsv: submitted {a} rerun {b}: {'same' if a == b else 'DIFFERENT'}")
    la = (SUB / "make_log.txt").read_text().split("\n"); lb = (out / "make_log.txt").read_text().split("\n")
    diff = [n for n in range(max(len(la), len(lb))) if (la[n] if n < len(la) else None) != (lb[n] if n < len(lb) else None)]
    P(f"   make_log.txt: lines {len(la)} and {len(lb)}, lines that differ (numbered from 1): {[n + 1 for n in diff]}"); ok &= diff in ([], [0])
    P(f"   R1: {'passed' if ok else 'NOT PASSED'}"); return ok

def r2(c2):
    P("== R2 values made in another way (fractions) against the submitted files read with the loader of check_2; text of save_state_v0_8 against the file ==")
    ok = True
    for name, src in SETS:
        L = level_of_set(src); U = [cell_value(a, n) for (a, n) in L]; path = SUB / "init" / f"{name}.tri2"
        H, M = c2.load(path, PREC); bad = 0; n_re = n_im = 0
        for i, j, k in itertools.product(range(8), repeat=3):
            v = ONE
            for b in (2, 1, 0): v = cm(v, U[C2.index(((i >> b) & 1, (j >> b) & 1, (k >> b) & 1))])
            z = M.get((i, j, k), c2.ZC); got = tuple(Fr(p[0]) * Fr(2) ** (p[1] - PREC) for p in z)
            bad += got != v; n_re += v[0] != 0; n_im += v[1] != 0
        txt = c2.text(int(H["N"]), PREC, int(H["TAU"]), int(H["E_DEC"]), M).encode(); same_text = txt == path.read_bytes()
        P(f"   {name}: 2x2x2 state (a, n) {L}; cells that differ {bad} of 512; real part not zero {n_re}, imaginary part not zero {n_im}; header {H}; "
          f"text the engine would write is {'the same as' if same_text else 'DIFFERENT from'} the file")
        ok &= bad == 0 and same_text
    P(f"   R2: {'passed' if ok else 'NOT PASSED'}"); return ok

def tri222(T):
    U = {}
    for (i, j, k) in C2:
        s = (Fr(0), Fr(0))
        for (p, q, r) in C2:
            v = cm(cm(T[(i, p, q)], T[(q, j, r)]), T[(r, p, k)]); s = (s[0] + v[0], s[1] + v[1])
        U[(i, j, k)] = s
    return U
def in_set(v):
    """0 か、i^a (1+i)^n の形（実部・虚部が 0 か ±2^m で、両方 0 でないときは絶対値が同じ）"""
    p2 = lambda w: w > 0 and (w.numerator == 1 and w.denominator & (w.denominator - 1) == 0 or w.denominator == 1 and w.numerator & (w.numerator - 1) == 0)
    x, y = abs(v[0]), abs(v[1]); return (x == 0 and y == 0) or (y == 0 and p2(x)) or (x == 0 and p2(y)) or (x == y and p2(x))
def eighth(v):
    """0 でない i^a (1+i)^n の位相（1/8 回転の何倍か）"""
    sx = (v[0] > 0) - (v[0] < 0); sy = (v[1] > 0) - (v[1] < 0)
    return {(1, 0): 0, (1, 1): 1, (0, 1): 2, (-1, 1): 3, (-1, 0): 4, (-1, -1): 5, (0, -1): 6, (1, -1): 7}[(sx, sy)]
def shape(T):
    """(0 でない最初のマスで割った形, そのマスの位相)。全部 0 なら (形, 0)"""
    ref = next((T[c] for c in C2 if T[c] != (0, 0)), None)
    if ref is None: return tuple(T[c] for c in C2), 0
    return tuple(cdiv(T[c], ref) for c in C2), eighth(ref)
def r3():
    P(f"== R3 the four chosen rows of the table recomputed in another way (fractions, Tri by its definition, {STEPS_2X2X2} steps of the 2x2x2 state) ==")
    ok = True
    for name, src in SETS:
        if src is None: continue
        row = table_row(*src); L = [(int(c) % 4, int(c) // 4) for c in row[6].split()]; T = {c: cell_value(*L[n]) for n, c in enumerate(C2)}
        S, g = shape(T); hist = [S]; gs = [g]; left = None
        for t in range(1, STEPS_2X2X2 + 1):
            U = tri222(dict(zip(C2, hist[-1])))            # 形（基準のマスで割ったもの）に Tri を当てる。全体の定数 c は c^3 になるので位相は 3 倍して足す
            if not all(in_set(v) for v in U.values()): left = t; break
            S, g = shape(U); hist.append(S); gs.append((3 * gs[-1] + g) % 8)
        if left is not None:
            P(f"   {name}: stage {src[0]} index {src[1]}: LEAVES THE FORM at step {left}"); ok = False; continue
        period = next((p for p in range(1, STEPS_2X2X2 + 1) if hist[STEPS_2X2X2] == hist[STEPS_2X2X2 - p]), -1)
        pre = next((t for t in range(0, STEPS_2X2X2 - period + 1) if hist[t] == hist[t + period]), -1) if period > 0 else -1
        zeros = sum(1 for v in hist[STEPS_2X2X2] if v == (0, 0)); tail = "".join(str(v) for v in gs[-8:])
        mine = [str(zeros), str(period), str(pre), tail]; same = mine == row[2:6]; ok &= same
        P(f"   {name}: stage {src[0]} index {src[1]}: zeros_final, period, preperiod, g8_tail recomputed {mine}, table {row[2:6]}: {'same' if same else 'DIFFERENT'}; phase of the reference cell at steps 0..16: {''.join(str(v) for v in gs[:17])}")
    P(f"   R3: {'passed' if ok else 'NOT PASSED'}"); return ok

def r4():
    P("== R4 selfcheck of the enumeration program (its own test; it writes no file in this mode) ==")
    r = subprocess.run([sys.executable, str(ENUM), "selfcheck"], capture_output=True, text=True, cwd=str(ENUM_DIR))
    for l in (r.stdout + r.stderr).rstrip("\n").split("\n"): P("   | " + l)
    P(f"   exit code {r.returncode}"); P(f"   R4: {'passed' if r.returncode == 0 else 'NOT PASSED'}"); return r.returncode == 0

def r5():
    P("== R5 load test: the engine bitexact_v1_1 reads each file and writes the state of step 0 (no step is made: --steps 0) ==")
    P(f"   engine binary sha256 {sha(EXE)}; engine source sha256 {sha(V11 / 'tri_bitexact_complex_normalization_by_parameter_engine.cpp')}")
    table = {l.split("\t")[0]: l.rstrip("\n").split("\t") for l in open(SUB / "initial_value_sets.tsv")}; ok = True
    for name, _ in SETS:
        d = OUT / "load_test" / name; d.mkdir(parents=True, exist_ok=True); init = SUB / "init" / f"{name}.tri2"
        args = ["--normalize", "none", "--prec", str(PREC), "--steps", "0", "--save-steps", "0", "--threads", "1", "--init-file", os.path.relpath(init, HERE), "--out-dir", os.path.relpath(d, HERE)]
        (d / "command.txt").write_text(os.path.relpath(EXE, HERE) + " " + " ".join(args) + "\n（実行した場所: この確認プログラムのあるフォルダ）\n")
        r = subprocess.run([str(EXE)] + args, capture_output=True, text=True, cwd=str(HERE)); (d / "engine_stdout_captured.txt").write_text(r.stdout); (d / "engine_stderr_captured.txt").write_text(r.stderr)
        st = d / "states" / "state_tau_000000.tri2"
        if r.returncode != 0 or not st.exists():
            P(f"   {name}: exit code {r.returncode}, state of step 0 {'written' if st.exists() else 'NOT written'}; stderr: {r.stderr.strip()[:300]}"); ok = False; continue
        a = sha(init); b = sha(st); im = (d / "imaginary_part.tsv").read_text().rstrip("\n").split("\n"); row0 = im[1].split("\t"); t = table[name]
        counts_same = row0[1:] == [t[5], t[6], t[7]]; ok &= a == b and counts_same and len(im) == 2
        P(f"   {name}: exit code 0; file {a}, state of step 0 written by the engine {b}: {'same' if a == b else 'DIFFERENT'}; "
          f"imaginary_part.tsv has {len(im) - 1} row(s), step 0: cells not zero, real part not zero, imaginary part not zero = {row0[1:]}, initial_value_sets.tsv {[t[5], t[6], t[7]]}: {'same' if counts_same else 'DIFFERENT'}; "
          f"stderr {len(r.stderr)} bytes")
    P(f"   R5: {'passed' if ok else 'NOT PASSED'}"); return ok

def load_module(path, name):
    spec = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(spec); old = sys.argv; sys.argv = [str(path)]
    with contextlib.redirect_stdout(io.StringIO()): spec.loader.exec_module(m)
    sys.argv = old; return m

def main():
    if len(sys.argv) < 2 or sys.argv[1] != "all": print(__doc__); return
    OUT.mkdir(exist_ok=True); P(f"started {time.strftime('%Y-%m-%d %H:%M:%S')}"); P("inputs (sha256):")
    for p in [GEN, SUB / "initial_value_sets.tsv", KEPT, ENUM, PACKED, CHECK2] + [SUB / "init" / f"{n}.tri2" for n, _ in SETS]: P(f"   {sha(p)}  {os.path.relpath(p, F)}")
    gen = load_module(GEN, "submitted_generator"); c2 = load_module(CHECK2, "check_2")
    res = [("R1", r1(gen)), ("R2", r2(c2)), ("R3", r3()), ("R4", r4()), ("R5", r5())]
    P("== all =="); P("   " + ", ".join(f"{k} {'passed' if v else 'NOT PASSED'}" for k, v in res)); P(f"finished {time.strftime('%Y-%m-%d %H:%M:%S')}")
    (OUT / "result.txt").write_text("\n".join(LINES) + "\n")
    files = sorted(p for p in OUT.rglob("*") if p.is_file() and p.name != "sha256.tsv")
    (OUT / "sha256.tsv").write_text("".join(f"{sha(p)}\t{os.path.relpath(p, HERE)}\n" for p in [Path(__file__).resolve()] + files))
main()
