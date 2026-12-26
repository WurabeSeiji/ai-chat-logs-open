#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""照合 3（bitexact_v1_1）：照合 1・2 で通していない部分を、厳密な答えのある形で通す。N = 8 と 2 × 2 × 2 だけ（N = 64 は入れない）。2026-12-26
内容は bitexact_v1_0 の照合 3（../bitexact_v1_0_complex_cells/check_3_…_20261226.py）の S・B・T・R・G・N2・I・L と、新しく加える V・F・K。
【このプログラムは書いただけで、2026-12-26 の時点では一度も実行していない。bitexact_v1_1 の走行系も一度も実行していない。】
基準の走行: 照合 1 の 30 本（N = 8、--prec 576、1,000 歩、初期値 2 個 × 正規化 5 通り × 出発状態 im0・re0・c1pi、スレッド 2）。先に照合 1 を走らせておくこと。
出発状態は照合 1 の init/ の 6 個のファイルから、文字の書き換えだけで作る（仮数の数字は変えない。計算は入らない。乱数は使わない）。走行は 1,000 歩・全部の歩を保存（別に書いたものを除く）。
答え合わせ＝照合 2 のプログラム（check_2_…py）の計算。走行系の演算を 1 つずつ写した Python の整数だけの計算で、状態ファイルの文面まで比べる。

S  出発状態を 2 倍・4 倍・−1 倍（30 本 × 3 = 90 本）。2 倍・4 倍は 0 でない数の指数に 1・2 を足すだけ、−1 倍は仮数の符号を反転するだけ。
   厳密な答え（基準の走行の同じ歩のファイルから文面を作り、1 バイトずつ比べる。全部の歩）:
     2^k 倍、正規化あり: 1 歩目以降は基準のファイルと同じ文面。0 歩目は指数だけ k 大きい。
     2^k 倍、none      : 1 歩目以降は E_DEC の行だけが違い、E は k × 3^τ 大きい。0 歩目は指数だけ k 大きい（E は 0）。
     −1 倍             : 全部の歩で仮数の符号だけが反対。
B  --prec 577（奇数）で 30 本。出発状態は基準と同じファイル（仮数は 576 ビット以内なので読める）。厳密な答え: 答え合わせを全部の歩に当てる。
T  スレッド数 1 と 8 で 30 本ずつ（60 本）。厳密な答え: 状態ファイルの SHA-256 が全部の歩で基準（スレッド 2）と同じ。
R  基準の 500 歩目の状態ファイルから 500 歩（30 本）。厳密な答え: 500〜1,000 歩目の状態ファイルの SHA-256 が基準と同じ。
G  二乗和が厳密に 0 の塊。初期値から j = 0 の面のマスを全部取り除いた状態を triangle で 100 歩（初期値 2 個 × 出発状態 3 通り = 6 本）。厳密な答え: 答え合わせ。0 の塊の数を数える。
N2 2 × 2 × 2。初期値は配列 1 = (1, 1, 1, −1, −1, −1, 1, −1)（(i, j, k) の昇順。packed_lib… の A1 と同じ並び）。仮数は「0.8@0」指数「1」（= 1）と短く書く。
   正規化 none・whole・cell・triangle × 出発状態 3 通り = 12 本、--prec 576、1,000 歩。block8 は N が 8 の倍数でないので走らせない（拒否されることは L で確かめる）。厳密な答え: 答え合わせ。
I  読み込んだ値がそのまま出発の歩になるか: 基準の 30 本と S・B・T・G・N2 の走行で、初期値ファイルを照合 2 の読み込みで読んで組み立てた文面（見出しの PREC_BITS は引数の値）が、
   走行系が書いた 0 歩目のファイルと同じか。R は、出発に使った 500 歩目のファイルと、走行系が書き直した 500 歩目のファイルの SHA-256 が同じか。
L  読み込みと引数の検査（2 × 2 × 2、1 歩、whole）。期待は v1_1 のソース（読み込みは v0_8 と同じ作り）から読んだもの。loader_tests() の表を見よ。
   通るはずの入力では、0 歩目のファイルが「照合 2 の読み込みで読んで組み立てた文面」と同じかも見る。
V  v0_8 との一致（加える確認 a）。組み込みの出発状態 O8、正規化なし、--prec 576、1,000 歩を、v0_8 と v1_1 の両方で同じ引数で走らせ、状態ファイルの SHA-256 を歩ごとに比べる。
   どの歩までビットを落とさないはずかは見込みで決めず、整数の計算で求めて書く: 照合 2 の計算を P = 9216 ビットにして O8 から 1 歩ずつ進め（切り捨てが 1 回でも起これば止まるようにしてある）、
   1 歩の中に現れる全部の掛け算・足し算の結果について「先頭の 1 から最後の 1 までのビット数」の最大と、足し算の 2 項の指数の差の最大を歩ごとに書く。
   ビット数の最大が 576 以下の歩では、v1_1 は何も切り捨てない（結果が 576 ビットに収まるから）。v0_8 については、結果が 576 ビットに収まり、指数の差が guard_bits（704）以下なら
   何も落とさない、と mpf の作りから読んでいる（これは読みであって、確かめた事実ではない。実際に何歩目から違うかは SHA-256 の比較が示す）。
   ビット数の最大が 2304 を超えたら、その先の整数の計算はやめる（1 歩の中でビット数はおよそ 3 倍になるので、9216 ビットに収まらなくなる前に止める）。v1_1 の走行には答え合わせも当てる。
F  v1_1 にある機能（加える確認 b）。0 歩目のファイルを、このプログラムが整数だけで作った答えの文面と比べ、そのあとの歩に答え合わせを当てる（各 200 歩）。
   F1 組み込みの出発状態 C2（2 × 2 × 2）: none・whole・cell・triangle。O8（N = 8）: none・whole・block8・cell・triangle。表はこのプログラムの cd_table（走行系の cd_mul を写したもの）で作る。
      H4・S16・H4xO8（N = 4・16・32）は使わない大きさ、O8xO8 は N = 64 なので、どれも走らせない（確かめないまま残る）。
   F2 O8 に --seed・--seed-imag を 7 個（SEEDS の表。分数・小数・指数つき・同じマスに 2 回・マスをちょうど 0 にする種を含む）: 5 通りの正規化。
      答え: 種の文字を厳密な有理数 n / d として読み、(|n| << s) // d（s = 2P + d のビット数 + 8）を P ビットに切り捨て、引数の順に照合 2 の add で足す。0 になったマスは持たない。
   F3 FORMAT DEC の初期値ファイル（2 × 2 × 2、DEC_VALUES の表）: none・whole。答え: 同じ読み方。
K  実在する状態ファイルの書き方（加える確認 c）。unified_engine_v2 の下の .tri・.tri2 を全部たどり（この照合の出力フォルダは除く）、ファイルごとに
   「# の行・見出しの項目の並び・FORMAT・1 行の項の数・仮数の文字の形」で種類に分ける。見るのは各ファイルの先頭 2,000 行まで（それより後ろにしか現れない書き方は見つけられない）。
   種類ごとに、いちばん小さいファイルを 1 個選び、v1_1 に --normalize none --prec 576 --steps 0 --save-every 1 で読ませる。仮数が長いと拒否されたら、そのファイルの全部の行から
   いちばん長い仮数のビット数を求め、--prec をその値にしてもう一度読ませる。読めたら、走行系が書いた出発の歩と「照合 2 の読み込みで読んで組み立てた文面」を比べる（DEC は F の読み方）。
   .tri3（bitexact_v1_0 の書式）は対象にしない（v1_1 が読む書式ではない）。「実在するファイルは全部読める」は、この一覧に出た種類の、選んだ 1 個ずつについてしか言えない。
先に書いておく読み: S・T・R・I は全部一致、B・G・N2・F は答え合わせが全部の歩で一致、L は表の期待どおり。V は分からない: O8 の Tri が O8 の定数倍で、その定数が 2 の累乗なら
  仮数は短いままで全部の歩が同じになり、丸めの違いは試されない弱い確認になる。定数が 2 の累乗でなければ仮数は数歩で 576 ビットを超え、そこから先は二つの走行系の切り捨て方の比較になって、
  違いが出るかもしれない。どちらかは走らせる前には決めない（result_V_bits_needed… の表が示す）。外れたら最初に合わなかった所をそのまま書く。合否を自分で丸めない。
出力: runs/check_3_n8_and_2x2x2_20261226/（init/、S/・B/・T/・R/・G/・N2/・L/・V/・F/・K/ の走行フォルダ、answer_check_per_run/、result_*.tsv、summary.txt、sha256.tsv、logs/）
使い方（セッションから切り離して起動する）: nohup python3 <このファイル> all [procs=8] > runs/check_3_n8_and_2x2x2_20261226/logs/all.txt 2>&1 &
"""
import glob, hashlib, importlib, json, os, pathlib, re, signal, subprocess, sys, time
from multiprocessing import Pool

HERE = pathlib.Path(__file__).resolve().parent; sys.path.insert(0, str(HERE)); EXE = HERE / "tri_bitexact_complex_normalization_by_parameter_engine"
V8EXE = HERE.parent / "bigexp_v0_8_complex_cells_normalization_by_parameter" / "tri_complex_normalization_by_parameter_engine"
C2 = importlib.import_module(pathlib.Path(glob.glob(str(HERE / "check_2_answer_check_*.py"))[0]).stem)
BASE = HERE / "runs" / "check_1_n8_same_30_runs_20261226"; OUT = HERE / "runs" / "check_3_n8_and_2x2x2_20261226"
INITS = ("BS__n8__none__512bit", "BS__n8__c14__512bit"); MODES = ("none", "whole", "block8", "cell", "triangle"); STARTS = ("im0", "re0", "c1pi"); P, STEPS = 576, 1000
A1 = (1, 1, 1, -1, -1, -1, 1, -1)
SEEDS = (("--seed", "1,2,3,1/16384"), ("--seed-imag", "2,1,0,-0.000244140625"), ("--seed", "0,0,0,1/3"), ("--seed", "7,7,7,2.5e-3"), ("--seed", "0,0,0,-1/3"), ("--seed-imag", "4,4,4,7@-2"), ("--seed", "0,1,1,-1"))
DEC_VALUES = ("1", "-1", "0.5", "1/3", "2.5e-3", "-7/5", "3@2", "+.25")          # マス (i, j, k) = 000, 001, …, 111 の順
sha = lambda p: hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest(); rel = lambda p: os.path.relpath(p, HERE); neg = lambda m: m if m == "0" else (m[1:] if m.startswith("-") else "-" + m)
sys.set_int_max_str_digits(0)


def split_file(p):
    """状態ファイル → (FORMAT より前の行, FORMAT の値, マスの行のリスト（各行は項のリスト、文字のまま）)"""
    L = pathlib.Path(p).read_text().split("\n"); assert L[-1] == ""; L = L[:-1]; n = next(x for x, l in enumerate(L) if l.startswith("FORMAT ")); return L[:n], L[n].split()[1], [l.split() for l in L[n + 1:]]


def join_file(head, fmt, cells):
    return "\n".join(head + [f"FORMAT {fmt}"] + [" ".join(x) for x in cells]) + "\n"


def mant_cols(x):
    """1 行の中の仮数の項の位置（3、または 3 と 5）"""
    return (3, 5) if len(x) == 7 else (3,)


def scaled(cells, k):
    return [[(str(int(v) + k) if n - 1 in mant_cols(x) and x[n - 1] != "0" else v) for n, v in enumerate(x)] for x in cells]


def negated(cells):
    return [[(neg(v) if n in mant_cols(x) else v) for n, v in enumerate(x)] for x in cells]


def make_inits():
    """基準の 6 個の出発状態から、文字の書き換えだけで作る"""
    D = {}; d = OUT / "init"; d.mkdir(parents=True, exist_ok=True)
    for name in INITS:
        for st in STARTS:
            src = BASE / "init" / f"{name}__{st}.tri2"; head, fmt, cells = split_file(src); D[(name, st, "base")] = src

            def w(tag, c, h=head):
                p = d / f"{name}__{st}__{tag}.tri2"; p.write_text(join_file(h, fmt, c)); return p
            D[(name, st, "x2")] = w("x2", scaled(cells, 1)); D[(name, st, "x4")] = w("x4", scaled(cells, 2)); D[(name, st, "neg")] = w("neg", negated(cells))
            kept = [x for x in cells if x[1] != "0"]; D[(name, st, "plane")] = w("plane_j0_removed", kept, [(f"NZ {len(kept)}" if l.startswith("NZ ") else l) for l in head])
    one = {"im0": lambda s: [s + "0.8@0", "1"], "re0": lambda s: ["0", "0", s + "0.8@0", "1"], "c1pi": lambda s: [s + "0.8@0", "1", s + "0.8@0", "1"]}
    for st in STARTS:
        p = d / f"n2_array_1__{st}.tri2"; D[("A1", st)] = p
        p.write_text(join_file(["# TRI_BIGEXP_STATE_V1", "N 2", f"PREC_BITS {P}", "TAU 0", "E_DEC 0", "NZ 8"], "BIGEXP_HEX" if st == "im0" else "BIGEXP_COMPLEX_HEX", [[str(x >> 2), str(x >> 1 & 1), str(x & 1)] + one[st]("" if A1[x] > 0 else "-") for x in range(8)]))
    return D


def run(a):
    """走行 1 本。a = (走行フォルダ, 引数のリスト（--out-dir を除く）, 保存されるはずの状態ファイルの数, 実行ファイル)"""
    d, args, n_states, exe = a; d = pathlib.Path(d)
    if not (d / "done.json").exists():
        d.mkdir(parents=True, exist_ok=True); cmd = [str(exe)] + [str(x) for x in args] + ["--out-dir", str(d)]
        (d / "command.txt").write_text(" ".join(rel(c) if c.startswith("/") else c for c in cmd) + "\n（実行した場所: このプログラムのあるフォルダ）\n"); r = subprocess.run(cmd, capture_output=True, text=True)
        (d / "engine_stdout.txt").write_text(r.stdout[-20000:]); (d / "engine_stderr.txt").write_text(r.stderr[-20000:])
        if r.returncode != 0:
            return str(d), f"ENGINE RETURNED {r.returncode}: {r.stderr[-300:]}"
        q = json.loads((d / "run_meta.json").read_text()); S = sorted((d / "states").glob("*.tri2"))
        if len(S) != n_states or q["stopped_reason"] != "completed":
            return str(d), f"NOT COMPLETE: {len(S)} states, final_tau {q['final_tau']}, {q['stopped_reason']}"
        (d / "states_sha256.tsv").write_text("file\tsha256\n" + "\n".join(f"{p.name}\t{sha(p)}" for p in S) + "\n")
        (d / "done.json").write_text(json.dumps(dict(engine=q["engine"], gmp=q["gmp_version"], N=q["N"], normalize=q["normalize"], prec=q["prec_bits_requested"], prec_bits_actual=q["prec_bits_actual"], tau_start=q["tau_start"], final_tau=q["final_tau"], stopped=q["stopped_reason"], threads=q["threads"], sec=q["elapsed_sec"], arguments=[rel(str(x)) if str(x).startswith("/") else str(x) for x in args]), indent=1))
    return str(d), "ok"


args_of = lambda init, mode, prec, steps, threads: ["--normalize", mode, "--prec", prec, "--steps", steps, "--save-steps", "0..1000", "--threads", threads, "--init-file", init]
state = lambda d, t: pathlib.Path(d) / "states" / f"state_tau_{t:06d}.tri2"
shas = lambda d: dict(l.split("\t") for l in (pathlib.Path(d) / "states_sha256.tsv").read_text().splitlines()[1:])


def check_scaled(a):
    """S：倍率つきの走行を、基準の走行のファイルから作った文面と比べる"""
    d, base, mode, tag = a; k = {"x2": 1, "x4": 2, "neg": 0}[tag]; n = 0
    for t in range(STEPS + 1):
        head, fmt, cells = split_file(state(base, t)); n += len(cells)
        if tag == "neg":
            want = join_file(head, fmt, negated(cells))
        elif t == 0:
            want = join_file(head, fmt, scaled(cells, k))
        elif mode == "none":
            want = join_file([(f"E_DEC {int(l.split()[1]) + k * 3 ** t}" if l.startswith("E_DEC ") else l) for l in head], fmt, cells)
        else:
            want = join_file(head, fmt, cells)
        if want != state(d, t).read_text():
            return d, f"DIFFERENT at tau {t}", n
    return d, "same as the exact answer at all steps", n


def check_value(a):
    """I：初期値ファイルを照合 2 の読み込みで読んで組み立てた文面 = 走行系が書いた 0 歩目のファイル"""
    d, init, prec = a
    try:
        H, M = C2.load(init, prec); want = C2.text(int(H["N"]), prec, int(H["TAU"]), int(H["E_DEC"]), M)
    except Exception as ex:
        return d, f"THE CHECK COULD NOT READ THE INIT FILE: {type(ex).__name__} {ex}"
    return d, "same" if want == state(d, int(H["TAU"])).read_text() else "DIFFERENT"


def answer(pool, d, mode, prec, t0, steps):
    d = pathlib.Path(d); r = C2.answer_check(pool, d, mode, prec, t0, steps, OUT / "answer_check_per_run" / f"{d.parent.name}__{d.name}.tsv"); print("answer check", r["run"], f"{r['steps_same']}/{r['steps_checked']}", time.strftime("%H:%M:%S"), flush=True); return r


# ----- F: 組み込みの出発状態、種、DEC の答え（整数だけ） -----
def cd_mul(x, y):
    """走行系の cd_mul を写したもの（Cayley–Dickson の掛け算。x, y は整数の成分のリスト）"""
    n = len(x)
    if n == 1:
        return [x[0] * y[0]]
    h = n // 2; a, b, c, d = x[:h], x[h:], y[:h], y[h:]; conj = lambda v: [v[0]] + [-t for t in v[1:]]
    ac = cd_mul(a, c); db = cd_mul(conj(d), b); da = cd_mul(d, a); bc = cd_mul(b, conj(c)); return [ac[i] - db[i] for i in range(h)] + [da[i] + bc[i] for i in range(h)]


def cd_table(N):
    """{(a, b, c): e_a e_b の e_c 成分}（0 でないものだけ）"""
    T = {}
    for a in range(N):
        for b in range(N):
            for c, v in enumerate(cd_mul([int(t == a) for t in range(N)], [int(t == b) for t in range(N)])):
                if v:
                    T[(a, b, c)] = v
    return T


DEC = re.compile(r"([+-]?)([0-9]*)(?:\.([0-9]*))?(?:[eE@]([+-]?[0-9]{1,18}))?")


def dec_exact(t):
    """[+-]D[.D][(e|E|@)[+-]D] → (n, d)、値 = n / d。走行系の parse_dec_exact が受け付ける形だけ"""
    m = DEC.fullmatch(t); assert m and (m.group(2) or m.group(3)), f"the engine refuses: {t}"; ip, fp = m.group(2), m.group(3) or ""; n = int(ip + fp) * (-1 if m.group(1) == "-" else 1); ex = int(m.group(4) or 0) - len(fp)
    assert -1000000 <= ex <= 1000000, f"the engine refuses: {t}"; return (n * 10 ** ex, 1) if ex >= 0 else (n, 10 ** -ex)


def dec_value(t):
    """文字 → 厳密な有理数を P（= C2.P）ビットに切り捨てた数"""
    if "/" in t:
        a, _, b = t.partition("/"); (n1, d1), (n2, d2) = dec_exact(a), dec_exact(b); assert n2 != 0, f"the engine refuses: {t}"; n, d = n1 * d2, d1 * n2
    else:
        n, d = dec_exact(t)
    if d < 0:
        n, d = -n, -d
    if n == 0:
        return C2.Z
    s = 2 * C2.P + d.bit_length() + 8; q = (abs(n) << s) // d; return C2.nrm(-q if n < 0 else q, -s)


def expected_start(N, prec, table, seeds=()):
    """組み込みの表（整数）に種を引数の順に足した状態の文面"""
    C2.P = prec; M = {c: (C2.nrm(v, 0), C2.Z) for c, v in table.items()}
    for flag, spec in seeds:
        i, j, k, val = spec.split(","); c = (int(i), int(j), int(k)); re_, im_ = M.get(c, C2.ZC); v = dec_value(val); M[c] = (re_, C2.add(im_, v)) if flag == "--seed-imag" else (C2.add(re_, v), im_)
    return C2.text(N, prec, 0, 0, {c: z for c, z in M.items() if z != C2.ZC})


def expected_dec(prec):
    C2.P = prec; return C2.text(2, prec, 0, 0, {c: z for c, z in (((x >> 2, x >> 1 & 1, x & 1), (dec_value(DEC_VALUES[x]), C2.Z)) for x in range(8)) if z != C2.ZC})


# ----- V: O8 から、何も切り捨てない計算で進めたときのビット数 -----
def exact_bits(max_steps):
    """照合 2 の計算を P = 9216 で進め、歩ごとに、掛け算・足し算の結果のビット数（先頭の 1 から最後の 1 まで）の最大と、足し算の 2 項の指数の差の最大を返す。切り捨てが起これば assert で止まる"""
    BIG = 16 * P; C2.P = BIG; rec = {"bits": 0, "gap": 0}; nrm0, add0 = C2.nrm, C2.add

    def nrm(m, e):
        if m:
            a = abs(m); b = a.bit_length() - ((a & -a).bit_length() - 1); rec["bits"] = max(rec["bits"], b)
            if b > BIG:
                raise OverflowError("a result does not fit: the exact computation is no longer exact")
        return nrm0(m, e)

    def add(x, y):
        if x[0] != 0 and y[0] != 0:
            rec["gap"] = max(rec["gap"], abs(x[1] - y[1]))
        return add0(x, y)
    C2.nrm, C2.add = nrm, add; rows = []
    try:
        M = {c: (nrm0(v, 0), C2.Z) for c, v in cd_table(8).items()}; E = 0
        for t in range(max_steps):
            rec["bits"] = rec["gap"] = 0
            try:
                M, E = C2.step(M, E, 8, "none")
            except OverflowError:
                rows.append((t, t + 1, f"stopped: a result needed {rec['bits']} bits, more than the {BIG} bits of this computation", "", "")); break
            if M is None:
                rows.append((t, t + 1, "Tri is all zero", "", 0)); break
            rows.append((t, t + 1, rec["bits"], rec["gap"], len(M)))
            if rec["bits"] > 4 * P:
                break
    finally:
        C2.nrm, C2.add = nrm0, add0; C2.P = P
    return rows


# ----- K: 実在する状態ファイルの書き方 -----
def shape(tok):
    """仮数（または DEC の値）の文字の形"""
    if tok == "0":
        return "0"
    for name, rx in (("[-]0.h@0", r"-?0\.[0-9a-f]+@0"), ("[-]0.h@x (x not 0)", r"-?0\.[0-9a-f]+@-?[0-9]+"), ("[-]0.H@x (capital hex digits)", r"-?0\.[0-9a-fA-F]+@-?[0-9]+"), ("integer", r"[+-]?[0-9]+"), ("decimal", r"[+-]?[0-9]*\.[0-9]*"), ("decimal with exponent", r"[+-]?[0-9]*\.?[0-9]*[eE@][+-]?[0-9]+"), ("rational", r"[+-]?[0-9.]+/[+-]?[0-9.]+")):
        if re.fullmatch(rx, tok):
            return name
    return "other: " + re.sub(r"[0-9a-fA-F]+", "h", tok)[:40]


def kind_of(p):
    """1 個のファイル → (種類を表す文字列, 見た行の中でいちばん長い仮数のビット数, ファイルの大きさ)。見るのは先頭 2,000 行まで"""
    comments, keys, fmt, fields, shapes, longest = [], [], "", set(), set(), 0
    try:
        with open(p, encoding="ascii", errors="replace") as f:
            for n, l in enumerate(f):
                if n >= 2000:
                    break
                a = l.split()
                if not a:
                    continue
                if l[0] == "#":
                    comments.append(" ".join(a)); continue
                if not fmt:
                    keys.append(a[0])
                    if a[0] == "FORMAT":
                        fmt = a[1] if len(a) > 1 else "(empty)"
                    continue
                fields.add(len(a))
                for c in ((3,) if fmt == "DEC" else mant_cols(a)):
                    if c < len(a):
                        shapes.add(shape(a[c]))
                        if fmt != "DEC" and "@" in a[c]:
                            try:
                                v = int(a[c].lstrip("-").split("@")[0].replace(".", ""), 16); longest = max(longest, v.bit_length() - ((v & -v).bit_length() - 1) if v else 0)
                            except ValueError:
                                pass
    except OSError as ex:
        return f"COULD NOT BE READ: {ex}", 0, 0
    return " | ".join(["comments: " + "; ".join(comments), "header: " + " ".join(keys), "format: " + fmt, "fields per line: " + ",".join(str(x) for x in sorted(fields)), "shapes: " + "; ".join(sorted(shapes))]), longest, os.path.getsize(p)


def longest_mantissa(p):
    """ファイルの全部の行から、いちばん長い仮数のビット数"""
    head, fmt, cells = split_file(p); best = 0
    for x in cells:
        for c in mant_cols(x):
            if "@" in x[c]:
                v = int(x[c].lstrip("-").split("@")[0].replace(".", ""), 16); best = max(best, v.bit_length() - ((v & -v).bit_length() - 1) if v else 0)
    return best


def load_dec(p, prec):
    """FORMAT DEC の状態ファイル → (見出しの辞書, {(i, j, k): (実部, 0)})。走行系の読み込みのとおり: 後の行で上書き、先頭の 3 項が整数でない行は飛ばす、0 は持たない"""
    C2.P = prec; head, fmt, cells = split_file(p); assert fmt == "DEC"; H = dict((l.split() + [""])[:2] for l in head if l and not l.startswith("#")); N = int(H["N"]); M = {}
    for x in cells:
        if len(x) < 3 or x[0].startswith("#"):
            continue
        try:
            c = (int(x[0]), int(x[1]), int(x[2]))
        except ValueError:
            continue
        assert all(0 <= t < N for t in c), "the engine stops: Index out of range"; M[c] = (dec_value(x[3]), C2.Z)
    return H, {c: z for c, z in M.items() if z != C2.ZC}


def read_once(d, f, prec):
    """v1_1 に 0 歩で読ませる。(戻り値, メッセージ, 出発の歩の比較)"""
    d.mkdir(parents=True, exist_ok=True); cmd = [str(EXE), "--normalize", "none", "--prec", str(prec), "--steps", "0", "--save-every", "1", "--threads", "1", "--init-file", str(f), "--out-dir", str(d)]
    r = subprocess.run(cmd, capture_output=True, text=True); (d / "command.txt").write_text(" ".join(rel(c) if c.startswith("/") else c for c in cmd) + "\n"); (d / "engine_stdout.txt").write_text(r.stdout[-20000:]); (d / "engine_stderr.txt").write_text(r.stderr[-20000:]); cmp = ""
    if r.returncode == 0:
        S = sorted((d / "states").glob("*.tri2"))
        try:
            H, M = load_dec(f, prec) if split_file(f)[1] == "DEC" else C2.load(f, prec); cmp = "start state written = value read by the check" if len(S) == 1 and S[0].read_text() == C2.text(int(H["N"]), prec, int(H.get("TAU", 0)), int(H.get("E_DEC", 0)), M) else "START STATE WRITTEN DIFFERS FROM THE VALUE READ BY THE CHECK"
        except Exception as ex:
            cmp = f"THE CHECK COULD NOT READ THE FILE: {type(ex).__name__} {str(ex)[:80]}"
    return r.returncode, r.stderr.strip().replace("\n", " ").replace(str(HERE.parent), "..")[:200], cmp


def survey(pool):
    root = HERE.parent; files = sorted(p for ext in ("*.tri", "*.tri2") for p in root.rglob(ext) if OUT not in p.parents); K = {}
    for p, (kind, longest, size) in zip(files, pool.imap(kind_of, files, chunksize=64)):
        k = K.setdefault(kind, dict(files=0, longest=0, example=None, size=None)); k["files"] += 1; k["longest"] = max(k["longest"], longest)
        if k["size"] is None or size < k["size"]:
            k["example"], k["size"] = p, size
    rows = []
    for n, (kind, k) in enumerate(sorted(K.items()), 1):
        d = OUT / "K" / f"kind_{n:03d}"; rc, msg, cmp = read_once(d / "prec_576", k["example"], 576); r = dict(kind=n, files_of_this_kind=k["files"], longest_mantissa_bits_in_the_lines_looked_at=k["longest"], example=os.path.relpath(k["example"], root), example_bytes=k["size"], read_at_prec_576_returned=rc, message=msg, comparison=cmp, longest_mantissa_bits_of_the_example="", read_at_that_prec_returned="", message_2="", comparison_2="", description=kind)
        if rc != 0 and "significant bits" in msg:
            try:
                L = longest_mantissa(k["example"]); rc2, msg2, cmp2 = read_once(d / f"prec_{L}", k["example"], L); r.update(longest_mantissa_bits_of_the_example=L, read_at_that_prec_returned=rc2, message_2=msg2, comparison_2=cmp2)
            except Exception as ex:
                r.update(message_2=f"THE CHECK COULD NOT FIND THE LONGEST MANTISSA OF THE FILE: {type(ex).__name__} {str(ex)[:80]}")
        rows.append(r)
    return len(files), rows


# ----- L: 読み込みと引数 -----
def loader_tests():
    """(名前, 初期値ファイルの文面, 正規化, --prec の文字, ほかの引数, 通るはずか, 期待の理由)。期待は v1_1 のソースから読んだもの"""
    d = OUT / "L"; (d / "init").mkdir(parents=True, exist_ok=True); H = ["# TRI_BIGEXP_STATE_V1", "N 2", f"PREC_BITS {P}", "TAU 0", "E_DEC 0", "NZ 8"]; idx = lambda x: [str(x >> 2), str(x >> 1 & 1), str(x & 1)]
    ok = [idx(x) + [("" if A1[x] > 0 else "-") + "0.8@0", "1"] for x in range(8)]; big = f"0.{(1 << P) + 1:x}@0"; okc = [x + ["0", "0"] for x in ok]; T = []

    def mk(name, text):
        p = d / "init" / f"{name}.tri2"; p.write_text(text); return p
    add = lambda name, text, mode, prec, extra, should, why: T.append((name, mk(name, text) if text is not None else None, mode, prec, extra, should, why))
    add("valid_short_mantissas", join_file(H, "BIGEXP_HEX", ok), "whole", str(P), [], True, "the values are exact and fit")
    add("mantissa_longer_than_prec", join_file(H, "BIGEXP_HEX", [ok[0][:3] + [big, "1"]] + ok[1:]), "whole", str(P), [], False, "set_from_hex_tokens: more than P significant bits")
    add("same_cell_twice_the_later_line_wins", join_file(H, "BIGEXP_HEX", ok + [ok[3][:3] + ["0.8@0", "2"]]), "whole", str(P), [], True, "load_state_v0_8: later lines overwrite (as in v0_8)")
    add("line_with_value_zero_is_accepted_and_not_kept", join_file(H, "BIGEXP_HEX", ok[:7] + [ok[7][:3] + ["0", "0"]]), "whole", str(P), [], True, "a zero value is dropped by finalize (as in v0_8)")
    add("prec_bits_of_the_file_differs_from_the_argument", join_file([l.replace(f"PREC_BITS {P}", "PREC_BITS 512") for l in H], "BIGEXP_HEX", ok), "whole", str(P), [], True, "PREC_BITS is informational (as in v0_8)")
    add("nz_differs_from_the_number_of_lines", join_file([l.replace("NZ 8", "NZ 7") for l in H], "BIGEXP_HEX", ok), "whole", str(P), [], True, "NZ is informational (as in v0_8)")
    add("index_out_of_range", join_file(H, "BIGEXP_HEX", ok[:7] + [["2", "0", "0", "0.8@0", "1"]]), "whole", str(P), [], False, "Index out of range")
    add("line_whose_first_three_fields_are_not_integers_is_skipped", join_file(H, "BIGEXP_HEX", ok + [["x", "y", "z", "0.8@0", "1"]]), "whole", str(P), [], True, "load_state_v0_8 skips a line whose i j k cannot be read (as in v0_8)")
    add("mantissa_with_a_character_that_is_not_a_hex_digit", join_file(H, "BIGEXP_HEX", [ok[0][:3] + ["0.8g@0", "1"]] + ok[1:]), "whole", str(P), [], False, "strict reading (a)")
    add("exponent_of_the_mantissa_with_19_digits", join_file(H, "BIGEXP_HEX", [ok[0][:3] + ["0.8@1000000000000000000", "1"]] + ok[1:]), "whole", str(P), [], False, "at most 18 digits (b)")
    add("exponent_with_a_character_that_is_not_a_digit", join_file(H, "BIGEXP_HEX", [ok[0][:3] + ["0.8@0", "1x"]] + ok[1:]), "whole", str(P), [], False, "strict reading (a)")
    add("mantissa_written_without_0_point_and_with_exponent_of_16", join_file(H, "BIGEXP_HEX", [ok[0][:3] + ["-1.8@1", "0"], ok[1][:3] + ["3", "0"]] + ok[2:]), "whole", str(P), [], True, "the token is read as its exact value: -24 and 3")
    add("complex_format_line_with_too_few_fields", join_file(H, "BIGEXP_COMPLEX_HEX", okc[:7] + [okc[7][:5]]), "whole", str(P), [], False, "Short BIGEXP_COMPLEX_HEX line")
    add("unknown_header_key", join_file(H + ["CELLS 8"], "BIGEXP_HEX", ok), "whole", str(P), [], False, "Unexpected header key")
    add("no_format_line", "\n".join(H + [" ".join(x) for x in ok]) + "\n", "whole", str(P), [], False, "the cell lines are read as header lines: Unexpected header key")
    add("e_not_zero_with_whole", join_file([l.replace("E_DEC 0", "E_DEC 5") for l in H], "BIGEXP_HEX", ok), "whole", str(P), [], False, "the start state has E != 0")
    add("block8_with_n_2", join_file(H, "BIGEXP_HEX", ok), "block8", str(P), [], False, "block8 needs N divisible by 8")
    add("prec_0", join_file(H, "BIGEXP_HEX", ok), "whole", "0", [], False, "--prec must be at least 1 (d)")
    add("prec_576abc_is_read_as_576", join_file(H, "BIGEXP_HEX", ok), "whole", "576abc", [], True, "parse_args uses std::stoul, which reads the leading digits (unchanged from v0_8)")
    add("dec_value_with_exponent_beyond_1000000", join_file(H, "DEC", [idx(x) + ["1"] for x in range(7)] + [idx(7) + ["1e1000001"]]), "whole", str(P), [], False, "the fence of +-1000000 (c)")
    add("dec_value_with_zero_denominator", join_file(H, "DEC", [idx(x) + ["1"] for x in range(7)] + [idx(7) + ["1/0"]]), "whole", str(P), [], False, "Zero denominator in rational")
    add("dec_value_that_is_not_a_number", join_file(H, "DEC", [idx(x) + ["1"] for x in range(7)] + [idx(7) + ["1.2.3"]]), "whole", str(P), [], False, "strict reading (a)")
    add("seed_that_is_not_a_number", None, "whole", str(P), ["--init", "C2", "--seed", "0,0,0,abc"], False, "strict reading (a)")
    add("seed_index_out_of_range", None, "whole", str(P), ["--init", "C2", "--seed", "2,0,0,1"], False, "Seed index out of range")
    add("normalize_missing", None, None, str(P), ["--init", "C2"], False, "--normalize is required")
    rows = []
    for name, init, mode, prec, extra, should, why in T:
        o = d / name; o.mkdir(parents=True, exist_ok=True); cmd = [str(EXE)] + (["--normalize", mode] if mode else []) + ["--prec", prec, "--steps", "1", "--save-steps", "0..1", "--threads", "1"] + (["--init-file", str(init)] if init else []) + extra + ["--out-dir", str(o)]
        r = subprocess.run(cmd, capture_output=True, text=True); (o / "command.txt").write_text(" ".join(rel(c) if c.startswith("/") else c for c in cmd) + "\n"); (o / "engine_stdout.txt").write_text(r.stdout); (o / "engine_stderr.txt").write_text(r.stderr); extra_res = ""
        if should and r.returncode == 0 and init is not None:
            try:
                Hh, M = C2.load(init, P); extra_res = "; step 0 = the value read by the check" if state(o, 0).read_text() == C2.text(2, P, 0, 0, M) else "; STEP 0 NOT AS EXPECTED"
            except Exception as ex:
                extra_res = f"; THE CHECK COULD NOT READ THE INIT FILE ({type(ex).__name__})"
        rows.append(dict(test=name, expected="accepted" if should else "refused", reason_of_the_expectation=why, returned=r.returncode, as_expected=("yes" if (r.returncode == 0) == should and "NOT" not in extra_res and "COULD NOT" not in extra_res else "NO") + extra_res, message=r.stderr.strip().replace("\n", " ").replace(str(HERE.parent), "..")[:160]))
    return rows


def table(name, rows):
    H = list(rows[0]); (OUT / name).write_text("\t".join(H) + "\n" + "\n".join("\t".join(str(r[h]) for h in H) for r in rows) + "\n")


if __name__ == "__main__":
    assert sys.argv[1] == "all"; procs = next((int(a[6:]) for a in sys.argv[2:] if a.startswith("procs=")), 8)
    try:
        os.setsid()
    except OSError:
        pass
    signal.signal(signal.SIGHUP, signal.SIG_IGN); (OUT / "logs").mkdir(parents=True, exist_ok=True); (OUT / "logs" / "pid.txt").write_text(f"{os.getpid()}\n"); print("start", time.strftime("%Y-%m-%d %H:%M:%S"), "pid", os.getpid(), "engine source sha256", sha(EXE.with_suffix(".cpp")), flush=True)
    D = make_inits(); base = lambda n, m, s: BASE / f"{n}__{m}__{s}"; J = []; S, B, T, R, G, N2, IV = [], [], [], [], [], [], []
    for n in INITS:
        for m in MODES:
            for s in STARTS:
                IV.append((str(base(n, m, s)), str(D[(n, s, "base")]), P))
                for tag in ("x2", "x4", "neg"):
                    d = OUT / "S" / f"{n}__{m}__{s}__{tag}"; S.append((str(d), str(base(n, m, s)), m, tag)); J.append((str(d), args_of(D[(n, s, tag)], m, P, STEPS, 2), STEPS + 1, EXE)); IV.append((str(d), str(D[(n, s, tag)]), P))
                d = OUT / "B" / f"{n}__{m}__{s}__prec_577"; B.append((str(d), m, 577, STEPS)); J.append((str(d), args_of(D[(n, s, "base")], m, 577, STEPS, 2), STEPS + 1, EXE)); IV.append((str(d), str(D[(n, s, "base")]), 577))
                for th in (1, 8):
                    d = OUT / "T" / f"{n}__{m}__{s}__threads_{th}"; T.append((str(d), str(base(n, m, s)))); J.append((str(d), args_of(D[(n, s, "base")], m, P, STEPS, th), STEPS + 1, EXE)); IV.append((str(d), str(D[(n, s, "base")]), P))
                d = OUT / "R" / f"{n}__{m}__{s}__from_tau_500"; R.append((str(d), str(base(n, m, s)))); J.append((str(d), args_of(state(base(n, m, s), 500), m, P, 500, 2), 501, EXE))
        for s in STARTS:
            d = OUT / "G" / f"{n}__triangle__{s}__plane_j0_removed"; G.append((str(d), "triangle", P, 100)); J.append((str(d), args_of(D[(n, s, "plane")], "triangle", P, 100, 2), 101, EXE)); IV.append((str(d), str(D[(n, s, "plane")]), P))
    for m in ("none", "whole", "cell", "triangle"):
        for s in STARTS:
            d = OUT / "N2" / f"n2_array_1__{m}__{s}"; N2.append((str(d), m, P, STEPS)); J.append((str(d), args_of(D[("A1", s)], m, P, STEPS, 2), STEPS + 1, EXE)); IV.append((str(d), str(D[("A1", s)]), P))
    # V: O8、正規化なし、v0_8 と v1_1
    vargs = ["--init", "O8", "--normalize", "none", "--prec", P, "--steps", STEPS, "--save-steps", "0..1000", "--threads", 2]; Vn, Vo = OUT / "V" / "O8__none__bitexact_v1_1", OUT / "V" / "O8__none__v0_8"; J += [(str(Vn), vargs, STEPS + 1, EXE), (str(Vo), vargs, STEPS + 1, V8EXE)]
    # F: 組み込みの出発状態、種、DEC
    F = []; fargs = lambda mode, more: more + ["--normalize", mode, "--prec", P, "--steps", 200, "--save-steps", "0..1000", "--threads", 2]; seed_args = [x for fs in SEEDS for x in fs]
    dec_init = OUT / "init" / "n2_dec_format.tri2"; dec_init.write_text(join_file(["# TRI_BIGEXP_STATE_V1", "N 2", f"PREC_BITS {P}", "TAU 0", "E_DEC 0", "NZ 8"], "DEC", [[str(x >> 2), str(x >> 1 & 1), str(x & 1), DEC_VALUES[x]] for x in range(8)]))
    for m in ("none", "whole", "cell", "triangle"):
        F.append((OUT / "F" / f"builtin_C2__{m}", m, fargs(m, ["--init", "C2"]), ("table", 2, ())))
    for m in MODES:
        F.append((OUT / "F" / f"builtin_O8__{m}", m, fargs(m, ["--init", "O8"]), ("table", 8, ())))
        F.append((OUT / "F" / f"builtin_O8_with_7_seeds__{m}", m, fargs(m, ["--init", "O8"] + seed_args), ("table", 8, SEEDS)))
    for m in ("none", "whole"):
        F.append((OUT / "F" / f"dec_format_n2__{m}", m, fargs(m, ["--init-file", dec_init]), ("dec",)))
    J += [(str(d), a, 201, EXE) for d, m, a, w in F]
    print("start states written;", len(J), "runs", time.strftime("%H:%M:%S"), flush=True); failed = []
    with Pool(4) as pool:
        for n, (d, msg) in enumerate(pool.imap(run, J, chunksize=1)):
            failed += [] if msg == "ok" else [(rel(d), msg)]
            if msg != "ok" or n % 20 == 19:
                print("run", n + 1, "/", len(J), rel(d), msg, time.strftime("%H:%M:%S"), flush=True)
    if failed:
        (OUT / "summary.txt").write_text("runs that did not finish; no comparison made:\n" + "".join(" ".join(f) + "\n" for f in failed)); print((OUT / "summary.txt").read_text(), "end", time.strftime("%Y-%m-%d %H:%M:%S"), flush=True); sys.exit(1)
    L = ["照合 3（bitexact_v1_1）: N = 8 と 2 x 2 x 2\n"]
    with Pool(procs) as pool:
        rs = [dict(run=rel(d), result=res, cells_compared=n) for d, res, n in pool.imap(check_scaled, S, chunksize=1)]; table("result_S_scaled_start_states.tsv", rs); ok = sum(r["result"].startswith("same") for r in rs)
        L.append(f"S (start state times 2, 4, -1; exact answer made from the base run, every state file byte for byte): {ok} of {len(rs)} runs same\n" + "".join(f"   NOT same: {r['run']}: {r['result']}\n" for r in rs if not r["result"].startswith("same"))); print(L[-1], end="", flush=True)
        rt = []
        for d, b in T:
            A, Bs = shas(d), shas(b); fd = next((k for k in sorted(Bs) if A.get(k) != Bs[k]), None); rt.append(dict(run=rel(d), result=f"same ({len(Bs)} state files)" if fd is None and len(A) == len(Bs) else f"DIFFERENT first at {fd}"))
        table("result_T_threads.tsv", rt); ok = sum(r["result"].startswith("same") for r in rt); L.append(f"T (threads 1 and 8 against 2; SHA-256 of every state file): {ok} of {len(rt)} runs same\n" + "".join(f"   NOT same: {r['run']}: {r['result']}\n" for r in rt if not r["result"].startswith("same"))); print(L[-1], end="", flush=True)
        rr = []
        for d, b in R:
            A, Bs = shas(d), shas(b); want = {k: v for k, v in Bs.items() if int(k[10:16]) >= 500}; fd = next((k for k in sorted(want) if A.get(k) != want[k]), None); rr.append(dict(run=rel(d), result=f"same ({len(want)} state files, tau 500 to 1000; the state rewritten at tau 500 included)" if fd is None and len(A) == len(want) else f"DIFFERENT first at {fd}"))
        table("result_R_resume.tsv", rr); ok = sum(r["result"].startswith("same") for r in rr); L.append(f"R (continued from the saved step 500; SHA-256 of the state files of steps 500 to 1000): {ok} of {len(rr)} runs same\n" + "".join(f"   NOT same: {r['run']}: {r['result']}\n" for r in rr if not r["result"].startswith("same"))); print(L[-1], end="", flush=True)
        ri = [dict(run=rel(d), result=res) for d, res in pool.imap(check_value, IV, chunksize=4)]; table("result_I_start_state_written_by_the_engine.tsv", ri); ok = sum(r["result"] == "same" for r in ri)
        L.append(f"I (init file read by the check and written out = step 0 written by the engine): {ok} of {len(ri)} runs same\n" + "".join(f"   NOT same: {r['run']}: {r['result']}\n" for r in ri if r["result"] != "same")); print(L[-1], end="", flush=True)
        for key, lst in (("B", B), ("G", G), ("N2", N2)):
            ra = [answer(pool, d, m, prec, 0, steps) for d, m, prec, steps in lst]; table(f"result_{key}_answer_check.tsv", ra); tot = {k: sum(r[k] for r in ra) for k in C2.KEYS}; nb = [r for r in ra if r["steps_same"] != r["steps_checked"]]
            L.append(f"{key} (answer check, every step): {len(ra)} runs, {sum(r['steps_same'] for r in ra)} of {sum(r['steps_checked'] for r in ra)} steps same\n" + "".join(f"   NOT same: {r['run']}: {r['first_step_not_same']}\n" for r in nb) + "   branches met: " + ", ".join(f"{k} {v}" for k, v in tot.items()) + "\n"); print(L[-1], end="", flush=True)
        # V
        A, Bs = shas(Vn), shas(Vo); fd = next((k for k in sorted(Bs) if A.get(k) != Bs[k]), None); eb = exact_bits(STEPS)
        (OUT / "result_V_bits_needed_without_any_truncation_O8_none.tsv").write_text("from_tau\tto_tau\tlargest_number_of_bits_from_first_1_to_last_1_of_any_product_or_sum\tlargest_difference_of_exponents_in_an_addition\tcells_not_zero\n" + "".join("\t".join(str(x) for x in r) + "\n" for r in eb))
        last_fit = 0
        for r in eb:
            if isinstance(r[2], int) and r[2] <= P and r[3] <= P + 128:
                last_fit = r[1]
            else:
                break
        va = answer(pool, Vn, "none", P, 0, STEPS); table("result_V_answer_check.tsv", [va])
        L.append(f"V (builtin O8, none, --prec {P}, {STEPS} steps; v0_8 against bitexact_v1_1, SHA-256 of every state file): " + (f"same at all {len(Bs)} steps" if fd is None and len(A) == len(Bs) else f"DIFFERENT first at {fd}") + "\n"
                 + f"   exact integer computation: {len(eb)} steps computed; steps 1 to {last_fit} need at most {P} bits in every product and sum and at most {P + 128} in every difference of exponents (largest bits over these steps: {max((r[2] for r in eb[:last_fit]), default='none')}); " + ("the computation was stopped when a result needed more than 2304 bits\n" if eb and isinstance(eb[-1][2], int) and eb[-1][2] > 4 * P else "all steps computed\n")
                 + f"   answer check of the bitexact_v1_1 run: {va['steps_same']} of {va['steps_checked']} steps same; first not same: {va['first_step_not_same']}\n"); print(L[-1], end="", flush=True)
        # F
        rf = []
        for d, m, a, w in F:
            want = expected_start(w[1], P, cd_table(w[1]), w[2]) if w[0] == "table" else expected_dec(P); r0 = "same" if want == state(d, 0).read_text() else "DIFFERENT"; r = answer(pool, d, m, P, 0, 200); r = dict(run=r["run"], step_0_against_the_answer_made_with_integers=r0, **{k: v for k, v in r.items() if k != "run"}); rf.append(r)
        table("result_F_builtin_states_seeds_and_dec_format.tsv", rf); nb = [r for r in rf if r["steps_same"] != r["steps_checked"] or r["step_0_against_the_answer_made_with_integers"] != "same"]
        L.append(f"F (builtin C2 and O8, seeds, FORMAT DEC): {len(rf)} runs; step 0 same as the answer in {sum(r['step_0_against_the_answer_made_with_integers'] == 'same' for r in rf)}; answer check {sum(r['steps_same'] for r in rf)} of {sum(r['steps_checked'] for r in rf)} steps same\n" + "".join(f"   NOT same: {r['run']}: step 0 {r['step_0_against_the_answer_made_with_integers']}; {r['first_step_not_same']}\n" for r in nb)); print(L[-1], end="", flush=True)
        # K
        nfiles, rk = survey(pool); table("result_K_kinds_of_existing_state_files.tsv", rk)
        L.append(f"K (existing state files under unified_engine_v2: {nfiles} files of .tri and .tri2 looked at, first 2000 lines each): {len(rk)} kinds\n" + "".join(f"   kind {r['kind']}: {r['files_of_this_kind']} files, longest mantissa seen {r['longest_mantissa_bits_in_the_lines_looked_at']} bits; example {r['example']}: --prec 576 returned {r['read_at_prec_576_returned']} {r['comparison']}{r['message']}" + (f"; --prec {r['longest_mantissa_bits_of_the_example']} returned {r['read_at_that_prec_returned']} {r['comparison_2']}{r['message_2']}" if r["longest_mantissa_bits_of_the_example"] != "" else "") + "\n" for r in rk)); print(L[-1], end="", flush=True)
    rl = loader_tests(); table("result_L_loader_and_arguments.tsv", rl); L.append(f"L (loader and arguments): {sum(r['as_expected'].startswith('yes') for r in rl)} of {len(rl)} as expected\n" + "".join(f"   {r['test']}: expected {r['expected']} ({r['reason_of_the_expectation']}), returned {r['returned']}, {r['as_expected']} | {r['message']}\n" for r in rl))
    (OUT / "summary.txt").write_text("".join(L))
    fs = [pathlib.Path(__file__).resolve(), pathlib.Path(C2.__file__).resolve(), EXE.with_suffix(".cpp"), HERE / "Makefile", OUT / "summary.txt"] + sorted(OUT.glob("result_*.tsv")) + sorted((OUT / "answer_check_per_run").glob("*.tsv")) + sorted((OUT / "init").glob("*")) + sorted((OUT / "L" / "init").glob("*")) + sorted(p for g in ("S", "B", "T", "R", "G", "N2", "L", "V", "F") for d in (OUT / g).glob("*") for p in d.glob("*") if p.is_file()) + sorted(p for p in (OUT / "K").rglob("*") if p.is_file() and p.parent.name != "states")
    (OUT / "sha256.tsv").write_text("".join(f"{sha(p)}  {rel(p)}\n" for p in fs)); print((OUT / "summary.txt").read_text(), end=""); print("end", time.strftime("%Y-%m-%d %H:%M:%S"), flush=True)
