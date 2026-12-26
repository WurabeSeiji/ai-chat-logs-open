#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""照合 3（bitexact_v1_0）：照合 1・2 で通していない部分を、厳密な答えのある形で通す。N = 8 と 2 × 2 × 2 だけ（N = 64 は 1 本およそ 2 日かかるので入れない）。2026-12-26
基準の走行: 照合 1 の 30 本（N = 8、576 ビット、1,000 歩、初期値 2 個 × 正規化 5 通り × 出発状態 im0・re0・c1pi、スレッド 2）。照合 2 で全部の歩を定義から計算し直して一致を確かめてある。
出発状態は照合 1 の init/ の 6 個のファイルから、行の書き換えだけで作る（計算は入らない。乱数は使わない）。走行は全部 1,000 歩・全部の歩を保存（別に書いたものを除く）。

S  出発状態を 2 倍・4 倍・−1 倍（30 本 × 3 = 90 本）。2 倍・4 倍は全部の数の指数に 1・2 を足すだけ、−1 倍は仮数の符号を反転するだけ。
   厳密な答え（基準の走行の同じ歩と、状態ファイルの整数どうしで比べる。全部の歩・全マス）:
     2^k 倍、正規化あり: 割る数もちょうど 2^(3k) 倍などになるので、1 歩目以降は基準と全マス同じ（仮数も指数も）。0 歩目は指数だけ k 大きい。
     2^k 倍、none      : 1 歩目以降のマスは基準と同じで、E だけ k × 3^τ 大きい。0 歩目は指数だけ k 大きい（E は 0）。
     −1 倍             : 3 つの掛け算なので毎歩 −1 倍のまま。全部の歩で仮数の符号だけが反対、指数と E は同じ。
B  仮数 577 ビット（奇数。平方根の分岐のため）で 30 本。出発状態は見出しの MANTISSA_BITS を 577 にするだけ（仮数は 576 ビット以内なので読み込みで左に 1 ビット寄せられる）。
   厳密な答え: 照合 2 の答え合わせ（定義から Python の整数だけで 1 歩ずつ計算）を全部の歩に当てる。
T  スレッド数 1 と 8 で 30 本ずつ（60 本）。厳密な答え: 状態ファイルの SHA-256 が全部の歩で基準（スレッド 2）と同じ。
R  基準の 500 歩目の状態ファイルから 500 歩（30 本）。厳密な答え: 500〜1,000 歩目の状態ファイルの SHA-256 が基準と同じ。
G  二乗和が厳密に 0 の塊（照合 2 で一度も通らなかった分岐）。初期値から j = 0 の面のマスを全部取り除いた状態を triangle で 100 歩（初期値 2 個 × 出発状態 3 通り = 6 本）。
   j = 0 の面が 0 なら、辺 (p, q) の p = 0 の 8 本と辺 (r, p) の p = 0 の 8 本の二乗和が 0 になる。厳密な答え: 照合 2 の答え合わせを全部の歩に当て、0 の塊を通った回数を数える。
N2 2 × 2 × 2。初期値は配列 1 = (1, 1, 1, −1, −1, −1, 1, −1)（(i, j, k) の昇順。packed_lib… の A1 と同じ並び）。仮数は「1」「-1」と短いまま書く（読み込みの左寄せを通す）。
   正規化 none・whole・cell・triangle × 出発状態 3 通り = 12 本、576 ビット、1,000 歩。block8 は N が 8 の倍数でないので走らせない（拒否されることは L で確かめる）。
   厳密な答え: 照合 2 の答え合わせを全部の歩に当てる。
I  読み込んだ値がそのまま 0 歩目になるか: 基準の 30 本とこの照合の全部の走行で、初期値ファイルの値と、走行系が書いた 0 歩目（再開では出発の歩）の値が、全マスで有理数として等しいか（m × 2^e を整数で比べる）。
L  読み込みと引数の検査（2 × 2 × 2 の配列 1、1 歩）。規則を破った入力が拒否されるか（戻り値が 0 でない）、正しい入力が通るか:
   仮数が P ビットより長い／同じマスが 2 回／値が 0 のマスの行／MANTISSA_BITS が引数と違う／CELLS が行数と違う／添字が範囲外／--mantissa-bits 576abc／block8 で N = 2／E が 0 でない状態を whole で／正しい短い仮数（通るはず）。
先に書いておく読み: S・T・R・I は全部一致、B・G・N2 は答え合わせが全部の歩で一致、L は拒否 9 件・通過 1 件のはず。外れたら最初に合わなかった所をそのまま書く。合否を自分で丸めない。
出力: runs/check_3_n8_and_2x2x2_20261226/（init/、S/・B/・T/・R/・G/・N2/・L/ の走行フォルダ、answer_check_per_run/、result_*.tsv、summary.txt、sha256.tsv、logs/）
使い方（セッションから切り離して起動する）: nohup python3 <このファイル> all [procs=8] > runs/check_3_n8_and_2x2x2_20261226/logs/all.txt 2>&1 &
"""
import glob, hashlib, importlib, json, os, pathlib, signal, subprocess, sys, time
from multiprocessing import Pool

HERE = pathlib.Path(__file__).resolve().parent; sys.path.insert(0, str(HERE)); EXE = HERE / "tri_bitexact_complex_engine"
C2 = importlib.import_module(pathlib.Path(glob.glob(str(HERE / "check_2_answer_check_*.py"))[0]).stem)
BASE = HERE / "runs" / "check_1_n8_same_30_runs_as_v0_8_20261226"; OUT = HERE / "runs" / "check_3_n8_and_2x2x2_20261226"
INITS = ("BS__n8__none__512bit", "BS__n8__c14__512bit"); MODES = ("none", "whole", "block8", "cell", "triangle"); STARTS = ("im0", "re0", "c1pi"); P, STEPS = 576, 1000
A1 = (1, 1, 1, -1, -1, -1, 1, -1)
sha = lambda p: hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest(); rel = lambda p: os.path.relpath(p, HERE); neg = lambda m: m if m == "0" else (m[1:] if m.startswith("-") else "-" + m)
sys.set_int_max_str_digits(0)


def read(p):
    """状態ファイル → (見出しの辞書, [[i, j, k, rm, re, im, ie]]（文字列のまま）)"""
    H, L = {}, []
    for l in pathlib.Path(p).read_text().splitlines():
        if l.startswith("#"):
            continue
        if l[0].isalpha():
            k, _, v = l.partition(" "); H[k] = v
        else:
            L.append(l.split())
    return H, L


def write(p, N, bits, tau, E, L):
    p.parent.mkdir(parents=True, exist_ok=True); p.write_text(f"# TRI_BITEXACT_STATE_V1\nN {N}\nMANTISSA_BITS {bits}\nTAU {tau}\nE {E}\nCELLS {len(L)}\n" + "".join(" ".join(x) + "\n" for x in L)); return p


def make_inits():
    """基準の 6 個の出発状態から、行の書き換えだけで作る"""
    D = {}; sh = lambda m, e, k: (m, e) if m == "0" else (m, str(int(e) + k))
    for name in INITS:
        for st in STARTS:
            H, L = read(BASE / "init" / f"{name}__{st}.tri3"); assert H["MANTISSA_BITS"] == str(P) and H["E"] == "0" and H["TAU"] == "0"; N = H["N"]; d = OUT / "init"
            for tag, k in (("x2", 1), ("x4", 2)):
                D[(name, st, tag)] = write(d / f"{name}__{st}__{tag}.tri3", N, P, 0, 0, [x[:3] + [*sh(x[3], x[4], k), *sh(x[5], x[6], k)] for x in L])
            D[(name, st, "neg")] = write(d / f"{name}__{st}__neg.tri3", N, P, 0, 0, [x[:3] + [neg(x[3]), x[4], neg(x[5]), x[6]] for x in L])
            D[(name, st, "577")] = write(d / f"{name}__{st}__577_bits.tri3", N, 577, 0, 0, L)
            D[(name, st, "plane")] = write(d / f"{name}__{st}__plane_j0_removed.tri3", N, P, 0, 0, [x for x in L if x[1] != "0"])
            D[(name, st, "base")] = BASE / "init" / f"{name}__{st}.tri3"
    cell = {"im0": lambda v: [v, "0", "0", "0"], "re0": lambda v: ["0", "0", v, "0"], "c1pi": lambda v: [v, "0", v, "0"]}
    for st in STARTS:
        D[("A1", st)] = write(OUT / "init" / f"n2_array_1__{st}.tri3", 2, P, 0, 0, [[str(x >> 2), str(x >> 1 & 1), str(x & 1)] + cell[st](str(A1[x])) for x in range(8)])
    return D


def run(a):
    d, init, mode, bits, steps, threads = a; d = pathlib.Path(d)
    if not (d / "done.json").exists():
        d.mkdir(parents=True, exist_ok=True); cmd = [str(EXE), "--normalize", mode, "--mantissa-bits", str(bits), "--steps", str(steps), "--save-steps", "0..1000", "--threads", str(threads), "--init-file", str(init), "--out-dir", str(d)]
        (d / "command.txt").write_text(" ".join(rel(c) if c.startswith("/") else c for c in cmd) + "\n（実行した場所: このプログラムのあるフォルダ）\n"); r = subprocess.run(cmd, capture_output=True, text=True)
        (d / "engine_stdout.txt").write_text(r.stdout[-20000:]); (d / "engine_stderr.txt").write_text(r.stderr[-20000:])
        if r.returncode != 0:
            return str(d), f"ENGINE RETURNED {r.returncode}: {r.stderr[-300:]}"
        q = json.loads((d / "run_meta.json").read_text()); S = sorted((d / "states").glob("*.tri3"))
        if len(S) != steps + 1 or q["final_tau"] != q["tau_start"] + steps or q["stopped_reason"] != "completed":
            return str(d), f"NOT COMPLETE: {len(S)} states, final_tau {q['final_tau']}, {q['stopped_reason']}"
        (d / "states_sha256.tsv").write_text("file\tsha256\n" + "\n".join(f"{p.name}\t{sha(p)}" for p in S) + "\n")
        (d / "done.json").write_text(json.dumps(dict(engine=q["engine"], gmp=q["gmp_version"], N=q["N"], normalize=mode, mantissa_bits=bits, tau_start=q["tau_start"], steps=steps, final_tau=q["final_tau"], stopped=q["stopped_reason"], threads=threads, sec=q["elapsed_sec"], init=rel(init), init_sha256=sha(init)), indent=1))
    return str(d), "ok"


state = lambda d, t: pathlib.Path(d) / "states" / f"state_tau_{t:06d}.tri3"
shas = lambda d: dict(l.split("\t") for l in (pathlib.Path(d) / "states_sha256.tsv").read_text().splitlines()[1:])


def check_scaled(a):
    """S：倍率つきの走行を基準の走行と、厳密な答えで比べる"""
    d, base, mode, tag = a; k = {"x2": 1, "x4": 2, "neg": 0}[tag]; n = 0
    for t in range(STEPS + 1):
        H0, L0 = read(state(base, t)); H1, L1 = read(state(d, t)); n += len(L0)
        if tag == "neg":
            want = [x[:3] + [neg(x[3]), x[4], neg(x[5]), x[6]] for x in L0]; wantE = int(H0["E"])
        elif t == 0:
            want = [x[:3] + [x[3], x[4] if x[3] == "0" else str(int(x[4]) + k), x[5], x[6] if x[5] == "0" else str(int(x[6]) + k)] for x in L0]; wantE = 0
        else:
            want = L0; wantE = int(H0["E"]) + (k * 3 ** t if mode == "none" else 0)
        if int(H1["E"]) != wantE:
            return d, f"DIFFERENT E at tau {t}", n
        if L1 != want:
            return d, f"DIFFERENT cells at tau {t}", n
    return d, "same as the exact answer at all steps", n


def check_value(a):
    """I：初期値ファイルの値 = 走行系が書いた出発の歩の値（m × 2^e を整数で比べる）"""
    d, init = a; H0, L0 = read(init); H1, L1 = read(state(d, int(H0["TAU"]))); val = lambda m, e: (int(m, 16), int(e))

    def eq(x, y):
        (m1, e1), (m2, e2) = val(*x), val(*y); lo = min(e1, e2); return (m1 << (e1 - lo)) == (m2 << (e2 - lo))
    if H0["N"] != H1["N"] or H0["E"] != H1["E"] or H0["TAU"] != H1["TAU"] or [x[:3] for x in L0] != [x[:3] for x in L1]:
        return d, "DIFFERENT header or cells"
    bad = sum(not (eq(x[3:5], y[3:5]) and eq(x[5:7], y[5:7])) for x, y in zip(L0, L1)); full = all(p == "0" or int(p.lstrip("-"), 16).bit_length() == int(H1["MANTISSA_BITS"]) for y in L1 for p in (y[3], y[5]))
    return d, ("same value in all cells" if not bad else f"DIFFERENT value in {bad} cells") + ("" if full else "; MANTISSA NOT FULL LENGTH")


def answer_check(pool, d, mode, t0, steps):
    """照合 2 の答え合わせを 1 本の走行の全部の歩に当てる"""
    d = pathlib.Path(d); out = OUT / "answer_check_per_run" / f"{d.parent.name}__{d.name}.tsv"; out.parent.mkdir(exist_ok=True)
    if not out.exists():
        R = pool.map(C2.check_step, [(str(d), mode, t) for t in range(t0, t0 + steps)], chunksize=4)
        tmp = out.with_suffix(".tmp"); tmp.write_text("from_tau\tto_tau\tresult\t" + "\t".join(C2.KEYS) + "\n" + "".join(f"{t}\t{t + 1}\t{res}\t" + "\t".join(str(c[k]) for k in C2.KEYS) + "\n" for t, res, c in R)); tmp.rename(out)
    L = [l.split("\t") for l in out.read_text().splitlines()[1:]]; bad = [l for l in L if l[2] != "same"]
    r = dict(run=f"{d.parent.name}/{d.name}", steps_checked=len(L), steps_same=len(L) - len(bad), first_step_not_same=("none" if not bad else f"{bad[0][0]} -> {bad[0][1]}: {bad[0][2]}")); r.update({k: sum(int(l[3 + n]) for l in L) for n, k in enumerate(C2.KEYS)}); return r


def loader_tests():
    """L：規則を破った入力と正しい入力"""
    d = OUT / "L"; ok = [[str(x >> 2), str(x >> 1 & 1), str(x & 1), str(A1[x]), "0", "0", "0"] for x in range(8)]; big = f"{(1 << P) + 1:x}"; T = []
    mk = lambda name, L, bits=P, E=0, cells=None: (lambda p: (p.write_text(p.read_text().replace(f"CELLS {len(L)}", f"CELLS {cells}")) if cells is not None else None, p)[1])(write(d / "init" / f"{name}.tri3", 2, bits, 0, E, L))
    T.append(("valid_short_mantissas", mk("valid_short_mantissas", ok), "whole", str(P), True))
    T.append(("mantissa_longer_than_P_bits", mk("mantissa_longer_than_P_bits", [ok[0][:3] + [big, "0", "0", "0"]] + ok[1:]), "whole", str(P), False))
    T.append(("same_cell_twice", mk("same_cell_twice", ok + [ok[3]]), "whole", str(P), False))
    T.append(("cell_line_with_value_zero", mk("cell_line_with_value_zero", ok[:7] + [ok[7][:3] + ["0", "0", "0", "0"]]), "whole", str(P), False))
    T.append(("mantissa_bits_of_file_differs_from_argument", mk("mantissa_bits_of_file_differs_from_argument", ok, bits=512), "whole", str(P), False))
    T.append(("cells_count_differs_from_lines", mk("cells_count_differs_from_lines", ok, cells=7), "whole", str(P), False))
    T.append(("index_out_of_range", mk("index_out_of_range", ok[:7] + [["2", "0", "0", "1", "0", "0", "0"]]), "whole", str(P), False))
    T.append(("argument_mantissa_bits_576abc", T[0][1], "whole", "576abc", False))
    T.append(("block8_with_N_2", T[0][1], "block8", str(P), False))
    T.append(("E_not_zero_with_whole", mk("E_not_zero_with_whole", ok, E=5), "whole", str(P), False))
    rows = []
    for name, init, mode, bits, should_pass in T:
        o = d / name; o.mkdir(parents=True, exist_ok=True); cmd = [str(EXE), "--normalize", mode, "--mantissa-bits", bits, "--steps", "1", "--save-steps", "0..1", "--threads", "1", "--init-file", str(init), "--out-dir", str(o)]
        r = subprocess.run(cmd, capture_output=True, text=True); (o / "command.txt").write_text(" ".join(rel(c) if c.startswith("/") else c for c in cmd) + "\n"); (o / "engine_stdout.txt").write_text(r.stdout); (o / "engine_stderr.txt").write_text(r.stderr)
        extra = ""
        if should_pass and r.returncode == 0:
            want = f"{1 << (P - 1):x}"; _, L0 = read(state(o, 0)); extra = "; step 0 written with full-length mantissas of the same value" if [x[3:] for x in L0] == [[want if A1[n] > 0 else "-" + want, str(-(P - 1)), "0", "0"] for n in range(8)] else "; STEP 0 NOT AS EXPECTED"
        rows.append(dict(test=name, expected="accepted" if should_pass else "refused", returned=r.returncode, as_expected=("yes" if (r.returncode == 0) == should_pass and "NOT" not in extra else "NO") + extra, message=r.stderr.strip().replace("\n", " ")[:160]))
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
    D = make_inits(); base = lambda n, m, s: BASE / f"{n}__{m}__{s}"; J = []; S, B, T, R, G, N2 = [], [], [], [], [], []
    for n in INITS:
        for m in MODES:
            for s in STARTS:
                for tag in ("x2", "x4", "neg"):
                    d = OUT / "S" / f"{n}__{m}__{s}__{tag}"; S.append((str(d), str(base(n, m, s)), m, tag)); J.append((str(d), D[(n, s, tag)], m, P, STEPS, 2))
                d = OUT / "B" / f"{n}__{m}__{s}__577_bits"; B.append((str(d), m, D[(n, s, "577")])); J.append((str(d), D[(n, s, "577")], m, 577, STEPS, 2))
                for th in (1, 8):
                    d = OUT / "T" / f"{n}__{m}__{s}__threads_{th}"; T.append((str(d), str(base(n, m, s)))); J.append((str(d), D[(n, s, "base")], m, P, STEPS, th))
                d = OUT / "R" / f"{n}__{m}__{s}__from_tau_500"; R.append((str(d), str(base(n, m, s)))); J.append((str(d), state(base(n, m, s), 500), m, P, 500, 2))
        for s in STARTS:
            d = OUT / "G" / f"{n}__triangle__{s}__plane_j0_removed"; G.append((str(d), "triangle", D[(n, s, "plane")])); J.append((str(d), D[(n, s, "plane")], "triangle", P, 100, 2))
    for m in ("none", "whole", "cell", "triangle"):
        for s in STARTS:
            d = OUT / "N2" / f"n2_array_1__{m}__{s}"; N2.append((str(d), m, D[("A1", s)])); J.append((str(d), D[("A1", s)], m, P, STEPS, 2))
    print("start states written;", len(J), "runs", time.strftime("%H:%M:%S"), flush=True); failed = []
    with Pool(4) as pool:
        for n, (d, msg) in enumerate(pool.imap(run, J, chunksize=1)):
            failed += [] if msg == "ok" else [(rel(d), msg)]
            if msg != "ok" or n % 20 == 19:
                print("run", n + 1, "/", len(J), rel(d), msg, time.strftime("%H:%M:%S"), flush=True)
    if failed:
        (OUT / "summary.txt").write_text("runs that did not finish; no comparison made:\n" + "".join(" ".join(f) + "\n" for f in failed)); print((OUT / "summary.txt").read_text(), "end", time.strftime("%Y-%m-%d %H:%M:%S"), flush=True); sys.exit(1)
    L = ["照合 3（bitexact_v1_0）: N = 8 と 2 x 2 x 2\n"]
    with Pool(procs) as pool:
        rs = [dict(run=rel(d), result=res, cells_compared=n) for d, res, n in pool.imap(check_scaled, S, chunksize=1)]; table("result_S_scaled_start_states.tsv", rs); ok = sum(r["result"].startswith("same") for r in rs)
        L.append(f"S (start state times 2, 4, -1; exact answer from the base run, all steps): {ok} of {len(rs)} runs same\n" + "".join(f"   NOT same: {r['run']}: {r['result']}\n" for r in rs if not r["result"].startswith("same"))); print(L[-1], end="", flush=True)
        rt = []
        for d, b in T:
            A, Bs = shas(d), shas(b); fd = next((k for k in sorted(Bs) if A.get(k) != Bs[k]), None); rt.append(dict(run=rel(d), result=f"same ({len(Bs)} state files)" if fd is None and len(A) == len(Bs) else f"DIFFERENT first at {fd}"))
        table("result_T_threads.tsv", rt); ok = sum(r["result"].startswith("same") for r in rt); L.append(f"T (threads 1 and 8 against 2; SHA-256 of every state file): {ok} of {len(rt)} runs same\n" + "".join(f"   NOT same: {r['run']}: {r['result']}\n" for r in rt if not r["result"].startswith("same"))); print(L[-1], end="", flush=True)
        rr = []
        for d, b in R:
            A, Bs = shas(d), shas(b); want = {k: v for k, v in Bs.items() if int(k[10:16]) >= 500}; fd = next((k for k in sorted(want) if A.get(k) != want[k]), None); rr.append(dict(run=rel(d), result=f"same ({len(want)} state files, tau 500 to 1000)" if fd is None and len(A) == len(want) else f"DIFFERENT first at {fd}"))
        table("result_R_resume.tsv", rr); ok = sum(r["result"].startswith("same") for r in rr); L.append(f"R (continued from the saved step 500; SHA-256 of the state files of steps 500 to 1000): {ok} of {len(rr)} runs same\n" + "".join(f"   NOT same: {r['run']}: {r['result']}\n" for r in rr if not r["result"].startswith("same"))); print(L[-1], end="", flush=True)
        pairs = [(str(base(n, m, s)), str(BASE / "init" / f"{n}__{s}.tri3")) for n in INITS for m in MODES for s in STARTS] + [(j[0], str(j[1])) for j in J]
        ri = [dict(run=rel(d), result=res) for d, res in pool.imap(check_value, pairs, chunksize=4)]; table("result_I_start_state_written_by_the_engine.tsv", ri); ok = sum(r["result"] == "same value in all cells" for r in ri)
        L.append(f"I (value of the init file = value of the starting step written by the engine): {ok} of {len(ri)} runs same\n" + "".join(f"   NOT same: {r['run']}: {r['result']}\n" for r in ri if r["result"] != "same value in all cells")); print(L[-1], end="", flush=True)
        for key, lst, steps in (("B", B, STEPS), ("G", G, 100), ("N2", N2, STEPS)):
            ra = []
            for d, m, _ in lst:
                ra.append(answer_check(pool, d, m, 0, steps)); print("answer check", ra[-1]["run"], f"{ra[-1]['steps_same']}/{ra[-1]['steps_checked']}", time.strftime("%H:%M:%S"), flush=True)
            table(f"result_{key}_answer_check.tsv", ra); tot = {k: sum(r[k] for r in ra) for k in C2.KEYS}; nb = [r for r in ra if r["steps_same"] != r["steps_checked"]]
            L.append(f"{key} (recomputed from the definition with Python integers, every step): {len(ra)} runs, {sum(r['steps_same'] for r in ra)} of {sum(r['steps_checked'] for r in ra)} steps same\n" + "".join(f"   NOT same: {r['run']}: {r['first_step_not_same']}\n" for r in nb) + "   branches met: " + ", ".join(f"{k} {v}" for k, v in tot.items()) + "\n"); print(L[-1], end="", flush=True)
    rl = loader_tests(); table("result_L_loader_and_arguments.tsv", rl); L.append(f"L (loader and arguments): {sum(r['as_expected'].startswith('yes') for r in rl)} of {len(rl)} as expected\n" + "".join(f"   {r['test']}: expected {r['expected']}, returned {r['returned']}, {r['as_expected']} | {r['message']}\n" for r in rl))
    (OUT / "summary.txt").write_text("".join(L))
    fs = [pathlib.Path(__file__).resolve(), pathlib.Path(C2.__file__).resolve(), EXE.with_suffix(".cpp"), HERE / "Makefile", OUT / "summary.txt"] + sorted(OUT.glob("result_*.tsv")) + sorted((OUT / "answer_check_per_run").glob("*.tsv")) + sorted((OUT / "init").glob("*")) + sorted((OUT / "L" / "init").glob("*")) + sorted(p for g in "SBTRG" for d in (OUT / g).glob("*") for p in d.glob("*") if p.is_file()) + sorted(p for g in ("N2", "L") for d in (OUT / g).glob("*") for p in d.glob("*") if p.is_file())
    (OUT / "sha256.tsv").write_text("".join(f"{sha(p)}  {rel(p)}\n" for p in fs)); print((OUT / "summary.txt").read_text(), end=""); print("end", time.strftime("%Y-%m-%d %H:%M:%S"), flush=True)
