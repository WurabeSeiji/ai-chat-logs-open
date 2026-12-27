#!/usr/bin/env python3
"""八元数の積の表の検証（2x2x2、1 歩、4 つの初期値）: 走行系 bitexact_v1_2 を 1 歩ずつ動かし、答えと照合する。v1、2026-12-27

定義は同じフォルダの「定義_八元数の積の表の検証_2x2x2_1歩_4つの初期値_20261227.md」。この版はその 6・7 節を行う。
走行（4 本、1 本ずつ）:
   走行系   unified_engine_v2/bitexact_v1_2_from_v1_1_octonion_cells_product_in_the_order_of_the_formula の実行ファイル（作り直さない）。
            ソースと実行ファイルの SHA-256 が下の値、かつそのフォルダの sha256.tsv の値でなければ、1 本も走らせずに止まる。
   引数     --normalize none --prec 576 --steps 1 --save-steps 0..1 --threads 2 --init-file init/<名前>.tri2 --out-dir runs/<名前>
起動: start は fork し、子が setsid して端末から切り離れる。子は親が 1（launchd）になるのを待って logs/pid_parent_pgid.txt に書く。
      走行系が 0 以外で終わったら、記録を残して止まる（やり直さない。照合もしない）。
照合（4 本とも終了コード 0 のときだけ）: 状態ファイルの値は分数として厳密に読む（値 = 仮数 x 2^指数 x 2^E_DEC）。
   1 0 歩目の状態ファイルと init/initial_values.tsv（全セル・全成分）
   2 1 歩目の状態ファイルと answers/answer_<名前>.tsv の 3 列（定義、別の順 A、別の順 B）。等しくない成分は全部書く。
   3 初期値 1 だけ: 1 歩目のセル (1,0,1)（= b a）とセル (0,0,0)（= 2 a b + 1）を 4 進の桁に分けて 64 組の行き先と符号を読み、
     table/product_table.tsv と比べる。
出力: runs/<名前>/、comparison/（per_part_<名前>.tsv、table_read_from_the_engine.tsv、result.txt）、logs/、sha256.tsv（最後に書く）
書き込む場所はこのフォルダの中だけ。ほかのプログラムを読み込まない。
使い方（このフォルダで）: python3 -B このファイル start"""
import hashlib, os, subprocess, sys, time
from fractions import Fraction
from pathlib import Path
HERE = Path(__file__).resolve().parent; F = HERE.parent
V12 = F / "unified_engine_v2" / "bitexact_v1_2_from_v1_1_octonion_cells_product_in_the_order_of_the_formula"
NAME = "tri_bitexact_octonion_product_in_the_order_of_the_formula_engine"
EXE = V12 / NAME; SRC = V12 / f"{NAME}.cpp"
SRC_SHA = "418137326b42ec13c0863bacd60eae4ec47005dc2a015b669c5c0ffb2263283d"
EXE_SHA = "3050e9fcb35145eb79c3feb100f4ef72db36eab8b15edcf6e9665f33bc8472ff"
SETS = ["init_1_cells_a_b_one", "init_2_cells_a_b_c", "init_3_cells_e0_to_e7", "init_4_all_cells_all_parts"]
PREC = 576; THREADS = 2; N = 2
RUNS = HERE / "runs"; LOGS = HERE / "logs"; CMP = HERE / "comparison"
CELLS = [(i, j, k) for i in range(N) for j in range(N) for k in range(N)]
sha = lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()
def say(*a): print(time.strftime("%H:%M:%S"), *a, flush=True)

def check_inputs():
    listed = {}
    for l in (V12 / "sha256.tsv").read_text().split("\n"):
        t = l.split()
        if len(t) == 2: listed[t[1]] = t[0]
    ok = True
    for p, want in ((SRC, SRC_SHA), (EXE, EXE_SHA)):
        now = sha(p); same = now == want and now == listed.get(p.name); ok &= same
        say(f"{os.path.relpath(p, HERE)}: sha256 {now}; expected {want}; in sha256.tsv of its folder {listed.get(p.name)}: {'same' if same else 'DIFFERENT'}")
    for s in SETS:
        p = HERE / "init" / f"{s}.tri2"; say(f"initial value init/{s}.tri2: {'sha256 ' + sha(p) if p.exists() else 'MISSING'}"); ok &= p.exists()
    return ok

def run_all():
    if not check_inputs(): say("an input is not the expected file; nothing is run; stopped"); return False
    if RUNS.exists(): say("the folder runs exists already; nothing is overwritten; stopped"); return False
    RUNS.mkdir()
    for n, s in enumerate(SETS, 1):
        d = RUNS / s; d.mkdir()
        args = ["--normalize", "none", "--prec", str(PREC), "--steps", "1", "--save-steps", "0..1", "--threads", str(THREADS),
                "--init-file", f"init/{s}.tri2", "--out-dir", f"runs/{s}"]
        (d / "command.txt").write_text(os.path.relpath(EXE, HERE) + " " + " ".join(args) + "\n（実行した場所: このプログラムのあるフォルダ）\n")
        say(f"{n} {s}: started"); t1 = time.time()
        with open(d / "engine_stdout.txt", "w") as so, open(d / "engine_stderr.txt", "w") as se:
            rc = subprocess.run([str(EXE)] + args, stdout=so, stderr=se, cwd=str(HERE)).returncode
        (d / "engine_exit_code.txt").write_text(f"{rc}\n")
        say(f"{n} {s}: engine ended, exit code {rc}, {time.time() - t1:.2f} s; stderr {(d / 'engine_stderr.txt').stat().st_size} bytes")
        if rc != 0: say("exit code is not 0; the record is kept; nothing is run again; no comparison; stopped"); return False
    return True

def tok_value(m, e):  # [-]H[.H][@D] と指数: 値 = 符号 x (16 進の数字を 1 つの整数として) x 16^(D - 小数点以下の桁数) x 2^e
    if m == "0":
        assert e == "0", (m, e); return Fraction(0)
    neg = m.startswith("-"); body = m[1:] if neg else m
    mant, _, ex = body.partition("@"); ip, _, fp = mant.partition(".")
    digits = ip + fp; assert digits and all(ch in "0123456789abcdef" for ch in digits), m
    v = Fraction(int(digits, 16)) * Fraction(16) ** ((int(ex) if ex else 0) - len(fp)) * Fraction(2) ** int(e)
    return -v if neg else v

def read_state(path):
    head = {}; cells = {c: [Fraction(0)] * 8 for c in CELLS}; fmt = None; lines = path.read_text().split("\n"); n = 0
    while n < len(lines):
        l = lines[n]; n += 1
        if not l or l.startswith("#"): continue
        t = l.split(); head[t[0]] = t[1]
        if t[0] == "FORMAT": fmt = t[1]; break
    width = {"BIGEXP_HEX": 1, "BIGEXP_COMPLEX_HEX": 2, "BIGEXP_OCTONION_HEX": 8}[fmt]; seen = set()
    for l in lines[n:]:
        if not l or l.startswith("#"): continue
        t = l.split(); c = (int(t[0]), int(t[1]), int(t[2])); assert c in cells and c not in seen and len(t) == 3 + 2 * width, l; seen.add(c)
        E = int(head["E_DEC"])
        cells[c] = [tok_value(t[3 + 2 * d], t[4 + 2 * d]) * Fraction(2) ** E if d < width else Fraction(0) for d in range(8)]
    return head, fmt, cells

def digits_base_4(v):  # 整数を、各桁が +1・-1・0 の 4 進数として読む。桁 -> 符号。読めなければ None
    out = {}; d = 0
    while v != 0:
        r = v % 4
        if r == 1: out[d] = 1; v -= 1
        elif r == 3: out[d] = -1; v += 1
        elif r == 2: return None
        v //= 4; d += 1
    return out

def read_table(parts, left_is_high):  # 8 成分の整数から 64 組を読む。桁 = 8 x (左の番号) + 右の番号（left_is_high）か、その逆
    T = {}; bad = []
    for z in range(8):
        dg = digits_base_4(parts[z])
        if dg is None: bad.append(f"part {z} is not a sum of different powers of 4 with signs"); continue
        for d, s in dg.items():
            if d >= 64: bad.append(f"part {z} has a digit at place {d}"); continue
            key = (d // 8, d % 8) if left_is_high else (d % 8, d // 8)
            if key in T: bad.append(f"pair {key} appears in two parts")
            T[key] = (z, s)
    return T, bad

def compare():
    CMP.mkdir(exist_ok=True); L = []
    def P(*a): s = " ".join(str(x) for x in a); L.append(s); print(s, flush=True)
    P(f"comparison made {time.strftime('%Y-%m-%d %H:%M:%S')} by {Path(__file__).name}")
    iv = {}
    for l in (HERE / "init" / "initial_values.tsv").read_text().rstrip("\n").split("\n")[1:]:
        t = l.split("\t"); iv[(t[0], int(t[1]), int(t[2]), int(t[3]))] = [int(x) for x in t[5:13]]
    all_ok = True; first = {}
    for n, s in enumerate(SETS, 1):
        P(f"== {n} {s} ==")
        h0, f0, c0 = read_state(RUNS / s / "states" / "state_tau_000000.tri2"); h1, f1, c1 = read_state(RUNS / s / "states" / "state_tau_000001.tri2")
        same0 = sum(c0[c][z] == Fraction(iv.get((s,) + c, [0] * 8)[z]) for c in CELLS for z in range(8))
        P(f"   1 step 0 (format {f0}, E_DEC {h0['E_DEC']}): parts equal to the initial value {same0} of 64")
        ans = {}
        for l in (HERE / "answers" / f"answer_{s}.tsv").read_text().rstrip("\n").split("\n")[1:]:
            t = l.split("\t"); ans[(int(t[0]), int(t[1]), int(t[2]), int(t[3]))] = (int(t[4]), int(t[5]), int(t[6]))
        eq = [0, 0, 0]; rows = ["i\tj\tk\tpart\tengine_after_one_step\tby_the_definition\tresult\tequal_to_other_order_A\tequal_to_other_order_B"]; notint = 0
        for c in CELLS:
            for z in range(8):
                v = c1[c][z]; a = ans[c + (z,)]; notint += v.denominator != 1
                for m in range(3): eq[m] += v == a[m]
                rows.append(f"{c[0]}\t{c[1]}\t{c[2]}\t{z}\t{v}\t{a[0]}\t{'same' if v == a[0] else 'DIFFERENT'}\t{v == a[1]}\t{v == a[2]}")
                if v != a[0]: P(f"     DIFFERENT cell {c} part {z}: engine {v}; definition {a[0]}")
        (CMP / f"per_part_{s}.tsv").write_text("\n".join(rows) + "\n")
        P(f"   2 step 1 (format {f1}, E_DEC {h1['E_DEC']}): parts equal to the answer by the definition {eq[0]} of 64; equal to the other order A {eq[1]} of 64; equal to the other order B {eq[2]} of 64; parts of the engine that are not integers {notint}")
        ok = same0 == 64 and eq[0] == 64; all_ok &= ok
        if n == 1: first = c1
    P("== 3 the product table read from the engine (initial value 1, step 1) ==")
    ref = {}
    for l in (HERE / "table" / "product_table.tsv").read_text().rstrip("\n").split("\n")[1:]:
        t = l.split("\t"); ref[(int(t[0]), int(t[1]))] = (int(t[2]), int(t[3]))
    rows = ["read_from\tleft_x\tright_y\tplace_z_engine\tsign_engine\tplace_z_section_2\tsign_section_2\tresult"]
    for label, cell, left_high, shift in (("cell (1,0,1) = b a", (1, 0, 1), True, False), ("cell (0,0,0) = 2 a b + 1, read as (value - 1) / 2", (0, 0, 0), False, True)):
        parts = first[cell]
        if any(v.denominator != 1 for v in parts): P(f"   {label}: a part is not an integer; not read"); all_ok = False; continue
        parts = [int(v) for v in parts]
        if shift:
            parts[0] -= 1
            if any(v % 2 for v in parts): P(f"   {label}: a part is odd after taking 1 from part 0; not read"); all_ok = False; continue
            parts = [v // 2 for v in parts]
        T, bad = read_table(parts, left_high)
        same = sum(T.get(k) == ref[k] for k in ref)
        for k in sorted(ref):
            g = T.get(k, ("-", "-")); rows.append(f"{label}\t{k[0]}\t{k[1]}\t{g[0]}\t{g[1]}\t{ref[k][0]}\t{ref[k][1]}\t{'same' if T.get(k) == ref[k] else 'DIFFERENT'}")
        P(f"   {label}: pairs read {len(T)} of 64; equal to the table of section 2 (place and sign) {same} of 64; problems {len(bad)} {bad[:5]}")
        all_ok &= same == 64 and not bad and len(T) == 64
    (CMP / "table_read_from_the_engine.tsv").write_text("\n".join(rows) + "\n")
    P(f"RESULT: {'every check agrees' if all_ok else 'NOT every check agrees'}")
    (CMP / "result.txt").write_text("\n".join(L) + "\n")

def write_list():
    files = sorted(p for p in HERE.rglob("*") if p.is_file() and p.name != "sha256.tsv" and "__pycache__" not in p.parts and p.name != ".DS_Store")
    (HERE / "sha256.tsv").write_text("".join(f"{sha(p)}\t{p.relative_to(HERE)}\n" for p in files))

def child():
    for _ in range(200):
        if os.getppid() == 1: break
        time.sleep(0.05)
    say(f"pid {os.getpid()}; parent {os.getppid()}; process group {os.getpgrp()}; session {os.getsid(0)}")
    (LOGS / "pid_parent_pgid.txt").write_text(f"pid {os.getpid()}\nparent {os.getppid()}\nprocess_group {os.getpgrp()}\nsession {os.getsid(0)}\n")
    try:
        if run_all(): compare()
    except Exception as ex:
        import traceback; say("ERROR", repr(ex)); traceback.print_exc()
    say("end"); sys.stdout.flush()
    (LOGS / "done.txt").write_text(time.strftime("%Y-%m-%d %H:%M:%S") + "\n")
    write_list()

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
