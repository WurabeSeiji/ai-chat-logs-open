#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""照合 1（bitexact_v1_1）：v0_8 から作り直した走行系を、v0_8 の照合 1・照合 2 と同じ条件で走らせる。条件は足さない。2026-12-26
内容は bitexact_v1_0 の照合 1（../bitexact_v1_0_complex_cells/check_1_…_20261226.py）と同じで、走行系と状態ファイルの書式だけが違う。
【このプログラムは書いただけで、2026-12-26 の時点では一度も実行していない。bitexact_v1_1 の走行系も一度も実行していない。】

初期値（作り直さない）: v0_7 の runs/cross_n8_same_conditions_as_n64_20261225/init/ の BS__n8__none__512bit.tri2 と BS__n8__c14__512bit.tri2。
  SHA-256 を記録（同じフォルダの json）と照合してから使う。書式は v1_1 がそのまま読める（FORMAT BIGEXP_HEX）。
  このファイルの仮数は「512bit」という名前だが最大 576 ビットある。v1_1 は --prec より長い仮数を拒否するので、--prec 576 で走らせる（今日の bitexact_v1_0 の照合と同じ扱い）。
  出発状態 3 通り。どれも文字の並べ替えだけで作る（仮数の文字は 1 文字も変えない。計算は入らない）:
    im0     初期値ファイルそのまま（バイト単位の写し。虚数部は全部 0）       行「i j k 仮数 指数」
    re0     全マスに i を掛ける（実数部は全部 0）。FORMAT を BIGEXP_COMPLEX_HEX にする    行「i j k 0 0 仮数 指数」
    c1pi    全マスに 1 + i を掛ける。FORMAT を BIGEXP_COMPLEX_HEX にする                  行「i j k 仮数 指数 仮数 指数」
走行: 初期値 2 個 × 正規化 5 通り（none・whole・block8・cell・triangle）× 出発状態 3 通り = 30 本。
  引数: --normalize <正規化> --prec 576 --steps 1000 --save-steps 0..1000 --threads 2 --init-file <出発状態> --out-dir <走行フォルダ>

調べること（全部の歩、全部のマス）:
 A  im0: 虚数部が全部 0 のままか。v1_1 は虚数部が全部 0 の状態を FORMAT BIGEXP_HEX で書くので、全部の歩のファイルの FORMAT の行を見る。
 B  re0 対 im0: Tri(iT) = −i Tri(T) なので、s 歩目の re0 の状態は、偶数歩なら i ×、奇数歩なら −i ×（im0 の状態）。
    im0 のファイルの文面から「FORMAT を BIGEXP_COMPLEX_HEX に、各行を『i j k 0 0 仮数 指数』に（奇数歩は仮数の符号を反転）」した文面を作り、
    re0 のファイルと 1 バイトずつ比べる（見出しの E_DEC・NZ も含まれる）。
 D  c1pi 対 im0:
    全部の歩で max_マス |z − u_s x| ÷ max_マス |x| の log2（P + 64 = 640 ビットの mpmath で計算。z は c1pi、x は im0）。
      none: u_s = (±1 + i) × 2^(K_s − (E(c1pi) − E(im0)))、K_0 = 0、K_(s+1) = 3 K_s + 1、符号は偶数歩 +、奇数歩 −。
      正規化あり: u_0 = 1 + i、s ≥ 1 では u_s = e^(iπ/4)（偶数歩）、e^(3iπ/4)（奇数歩）。
    none については、mpmath を通さない照合も行う: 全部のマスで、実部の仮数 = ±（im0 の仮数）、虚部の仮数 = im0 の仮数（文字として）、
      指数 + E(c1pi) = im0 の指数 + K_s + E(im0)、が成り立つか。成り立たないマスの数と最初の歩を書く。
    先に書いておく読み: none は全部の歩で厳密に成り立つはず（実数 a, c に対し (a + ia)(c + ic) の実部は tr(ac) − tr(ac) = 0、虚部は tr(ac) + tr(ac) = 2 tr(ac) で、
      どちらも切り捨てなしに作れる。以後も同じ形が続く）。正規化ありは u_s に √2 が入るので最下位ビット程度のずれは残るはず。外れたらそのまま書く。
 E  新しい走行 対 古い走行（どの程度違うか。一致を確かめるのではない）:
    相手: im0 ↔ v0_8 の照合 1 の ref_v0_7、re0 ↔ 照合 1 の re0_v0_8、c1pi ↔ 照合 2 の times_1_plus_i_v0_8（同じ初期値・正規化・--prec 512・1,000 歩）。
    量: 全部の歩で max_マス |z_new × 2^(E_new − E_old) − z_old| ÷ max_マス |z_old| の log2（640 ビットの mpmath）。E_new − E_old も列に書く。
    古い走行の仮数は 640 ビットより長いことがあり得る（そのときは mpmath が 640 ビットに丸める。表示用の量なので、そのままにする）。
    表（result.tsv）には 1・10・100・300・500・1,000 歩目の値、全部の歩の最大とその歩、はじめて −256 を超えた歩、はじめて −3 を超えた歩を書く
    （−256 と −3 は表にまとめるための目印で、計算には使わない。全部の歩の値は deviation_… と difference_… の表にある）。
    古い走行との違いには、走行系の違いに加えて「古い走行系が実際に持っていた桁数と 576 ビットの違い」が含まれる。
log2 の値は表示用（mpmath から倍精度へ直して 4 桁で書く）。A・B と D の none の厳密な照合は文字列と整数だけで行う。乱数は使わない。合否を自分で丸めない。
出力: runs/check_1_n8_same_30_runs_20261226/（init/、走行 30 本、result.tsv、deviation_<…>.tsv、difference_<…>.tsv、summary.txt、sha256.tsv、logs/）
使い方（セッションから切り離して起動する。このプログラムのあるフォルダで打つ）: mkdir -p runs/check_1_n8_same_30_runs_20261226/logs && nohup python3 <このファイル> all [procs=4] > runs/check_1_n8_same_30_runs_20261226/logs/all.txt 2>&1 &
  プログラムは最初に fork する。親は子の PID を表示してすぐ終わり、子が os.setsid() でセッションから離れて続ける（失敗したらログに書いて止まる）。子の PID と起動時の親の PID は logs/pid_and_parent_pid.txt。
"""
import hashlib, json, os, pathlib, shutil, signal, subprocess, sys, time
from multiprocessing import Pool
import mpmath as mp

HERE = pathlib.Path(__file__).resolve().parent; EXE = HERE / "tri_bitexact_complex_normalization_by_parameter_engine"
V7 = HERE.parent / "bigexp_v0_7_normalization_by_parameter"; V8 = HERE.parent / "bigexp_v0_8_complex_cells_normalization_by_parameter"
SRC = V7 / "runs" / "cross_n8_same_conditions_as_n64_20261225"; OLD1 = V8 / "runs" / "check_1_n8_against_v0_7_20261226"; OLD2 = V8 / "runs" / "check_2_n8_times_1_plus_i_20261226"
OUT = HERE / "runs" / "check_1_n8_same_30_runs_20261226"
INITS = ("BS__n8__none__512bit", "BS__n8__c14__512bit"); MODES = ("none", "whole", "block8", "cell", "triangle"); STARTS = ("im0", "re0", "c1pi")
OLD = {"im0": (OLD1, "ref_v0_7"), "re0": (OLD1, "re0_v0_8"), "c1pi": (OLD2, "times_1_plus_i_v0_8")}
P, STEPS, THREADS = 576, 1000, 2; WP = P + 64
sha = lambda p: hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest(); rel = lambda p: os.path.relpath(p, HERE)
sys.set_int_max_str_digits(0)
neg = lambda m: m if m == "0" else (m[1:] if m.startswith("-") else "-" + m)


def split_file(p):
    """状態ファイル → (FORMAT より前の行, FORMAT の値, マスの行のリスト（各行は項のリスト、文字のまま）)"""
    L = pathlib.Path(p).read_text().split("\n"); assert L[-1] == "", "the file must end with a newline"; L = L[:-1]; n = next(x for x, l in enumerate(L) if l.startswith("FORMAT ")); return L[:n], L[n].split()[1], [l.split() for l in L[n + 1:]]


def header(head):
    return dict(l.split(" ", 1) for l in head if not l.startswith("#"))


def parse(p):
    """状態ファイル → (見出しの辞書, {(i,j,k): (実部の仮数, 実部の指数, 虚部の仮数, 虚部の指数)}（文字のまま。実数だけの書式では虚部は "0", "0"）)"""
    head, fmt, cells = split_file(p); return header(head), {(x[0], x[1], x[2]): (tuple(x[3:7]) if fmt == "BIGEXP_COMPLEX_HEX" else (x[3], x[4], "0", "0")) for x in cells}


def parts(m, e):
    """仮数「[-]0.h@x」と指数 e → 整数の (m, e2)、値 = m × 2^e2。計算は整数だけ"""
    if m == "0":
        return 0, 0
    s = -1 if m.startswith("-") else 1; body, _, x = m.lstrip("-").partition("@"); assert body.startswith("0."), m; h = body[2:]
    return s * int(h, 16), 4 * (int(x) - len(h)) + int(e)


def make_inits(name):
    """初期値 → 3 個の出発状態。文字の並べ替えだけ"""
    src = SRC / "init" / f"{name}.tri2"; rec = json.loads((SRC / "init" / f"{name}.json").read_text())["sha256"]; assert sha(src) == rec, (name, sha(src), rec)
    head, fmt, cells = split_file(src); H = header(head); assert fmt == "BIGEXP_HEX" and H["TAU"] == "0" and H["E_DEC"] == "0" and int(H["NZ"]) == len(cells) and all(len(x) == 5 for x in cells), H
    longest = max(abs(parts(x[3], x[4])[0]).bit_length() for x in cells); assert longest <= P, (name, longest)
    d = OUT / "init"; d.mkdir(parents=True, exist_ok=True); res = {"im0": d / f"{name}__im0.tri2", "re0": d / f"{name}__re0.tri2", "c1pi": d / f"{name}__c1pi.tri2"}
    shutil.copyfile(src, res["im0"]); assert sha(res["im0"]) == rec
    res["re0"].write_text("\n".join(head + ["FORMAT BIGEXP_COMPLEX_HEX"] + [" ".join(x[:3] + ["0", "0", x[3], x[4]]) for x in cells]) + "\n")
    res["c1pi"].write_text("\n".join(head + ["FORMAT BIGEXP_COMPLEX_HEX"] + [" ".join(x[:3] + [x[3], x[4], x[3], x[4]]) for x in cells]) + "\n")
    (d / f"{name}.json").write_text(json.dumps(dict(source=os.path.relpath(src, HERE), source_sha256=rec, cells=len(cells), longest_mantissa_bits=longest, prec_bits_written_in_the_header_of_the_source=H["PREC_BITS"], files={st: dict(file=rel(p), sha256=sha(p)) for st, p in res.items()}), indent=1))
    return res


def run(a):
    name, mode, st, init = a; d = OUT / f"{name}__{mode}__{st}"
    if not (d / "done.json").exists():
        d.mkdir(parents=True, exist_ok=True); cmd = [str(EXE), "--normalize", mode, "--prec", str(P), "--steps", str(STEPS), "--save-steps", f"0..{STEPS}", "--threads", str(THREADS), "--init-file", str(init), "--out-dir", str(d)]
        (d / "command.txt").write_text(" ".join(rel(c) if c.startswith("/") else c for c in cmd) + "\n（実行した場所: このプログラムのあるフォルダ）\n"); t0 = time.time(); r = subprocess.run(cmd, capture_output=True, text=True)
        (d / "engine_stdout.txt").write_text(r.stdout[-20000:]); (d / "engine_stderr.txt").write_text(r.stderr[-20000:])
        if r.returncode != 0:
            return name, mode, st, f"ENGINE RETURNED {r.returncode}: {r.stderr[-300:]}"
        q = json.loads((d / "run_meta.json").read_text()); S = sorted((d / "states").glob("*.tri2"))
        if len(S) != STEPS + 1 or q["final_tau"] != STEPS or q["stopped_reason"] != "completed":
            return name, mode, st, f"NOT COMPLETE: {len(S)} states, final_tau {q['final_tau']}, {q['stopped_reason']}"
        (d / "states_sha256.tsv").write_text("file\tsha256\n" + "\n".join(f"{p.name}\t{sha(p)}" for p in S) + "\n")
        (d / "done.json").write_text(json.dumps(dict(engine=q["engine"], gmp=q["gmp_version"], N=q["N"], normalize=mode, prec=P, prec_bits_actual=q["prec_bits_actual"], steps=STEPS, final_tau=q["final_tau"], stopped=q["stopped_reason"], threads=THREADS, sec=q["elapsed_sec"], wall_sec=time.time() - t0, init=rel(init), init_sha256=sha(init)), indent=1))
    return name, mode, st, "ok"


state = lambda name, mode, st, t: OUT / f"{name}__{mode}__{st}" / "states" / f"state_tau_{t:06d}.tri2"
num = lambda m, e: mp.ldexp(mp.mpf(m), e) if m else mp.mpf(0)
cnum = lambda v: mp.mpc(num(*parts(v[0], v[1])), num(*parts(v[2], v[3])))


def lg(top, big):
    """log2(top / big)。表示用。絶対値が 10^6 以上の値は有効 6 桁の指数表記（none で全体の大きさ 2^E が離れたあと）"""
    if top == 0:
        return "-inf"
    v = mp.log(top / big, 2); return f"{float(v):.4f}" if abs(v) < 1e6 else mp.nstr(v, 6)


def k_list():
    K = [0]
    for _ in range(STEPS):
        K.append(3 * K[-1] + 1)
    return K


KS = k_list()


def check_AB(a):
    """A と B：文字列だけの照合。最初に合わない所を返す"""
    name, mode = a; n = 0; resA = resB = "same"
    for t in range(STEPS + 1):
        head, fmt, cells = split_file(state(name, mode, "im0", t)); n += len(cells)
        if resA == "same" and fmt != "BIGEXP_HEX":
            resA = f"NOT ZERO first at tau {t} (the engine wrote FORMAT {fmt})"
        if resB == "same":
            if fmt != "BIGEXP_HEX":
                resB = f"not compared from tau {t} (the im0 state has imaginary parts)"; continue
            want = "\n".join(head + ["FORMAT BIGEXP_COMPLEX_HEX"] + [" ".join(x[:3] + ["0", "0", x[3] if t % 2 == 0 else neg(x[3]), x[4]]) for x in cells]) + "\n"
            if want != state(name, mode, "re0", t).read_text():
                resB = f"DIFFERENT at tau {t}"
    return name, mode, resA, resB, n


def check_D(a):
    """c1pi 対 im0 の 1 歩ぶん"""
    name, mode, t = a; mp.mp.prec = WP; H0, R0 = parse(state(name, mode, "im0", t)); H1, R1 = parse(state(name, mode, "c1pi", t)); assert H0["N"] == H1["N"] and H0["TAU"] == H1["TAU"], (name, mode, t); ZZ = ("0", "0", "0", "0")
    E0, E1 = int(H0["E_DEC"]), int(H1["E_DEC"]); sh = 0; exact_bad = ""
    if mode == "none":
        sh = KS[t] - (E1 - E0); u = mp.mpc(1 if t % 2 == 0 else -1, 1) * mp.ldexp(mp.mpf(1), sh); nb = 0
        for c in set(R0) | set(R1):
            v = R0.get(c, ZZ); z = R1.get(c, ZZ)
            if v[2:] != ("0", "0") or v[0] == "0" or z[0] == "0" or z[2] == "0":
                nb += not (v == ZZ and z == ZZ); continue
            nb += not (z[0] == (v[0] if t % 2 == 0 else neg(v[0])) and z[2] == v[0] and int(z[1]) + E1 == int(v[1]) + KS[t] + E0 and int(z[3]) + E1 == int(v[1]) + KS[t] + E0)
        exact_bad = str(nb)
    else:
        r2 = 1 / mp.sqrt(2); u = mp.mpc(1, 1) if t == 0 else (mp.mpc(r2, r2) if t % 2 == 0 else mp.mpc(-r2, r2))
    top = big = mp.mpf(0)
    for c in set(R0) | set(R1):
        x = cnum(R0.get(c, ZZ)); top = max(top, abs(cnum(R1.get(c, ZZ)) - u * x)); big = max(big, abs(x))
    return t, lg(top, big), sh, exact_bad, len(R0), len(R1)


def check_E(a):
    """新しい走行 対 古い走行の 1 歩ぶん"""
    name, mode, st, t = a; mp.mp.prec = WP; od, suffix = OLD[st]; H1, R1 = parse(state(name, mode, st, t)); H0, R0 = parse(od / f"{name}__{mode}__{suffix}" / "states" / f"state_tau_{t:06d}.tri2")
    dE = int(H1["E_DEC"]) - int(H0["E_DEC"]); top = big = mp.mpf(0); ZZ = ("0", "0", "0", "0")
    for c in set(R0) | set(R1):
        zo = cnum(R0.get(c, ZZ)); zn = cnum(R1.get(c, ZZ))
        top = max(top, abs(mp.mpc(mp.ldexp(zn.real, dE), mp.ldexp(zn.imag, dE)) - zo)); big = max(big, abs(zo))
    return t, lg(top, big), dE, len(R1), len(R0)


def digest(D):
    """歩ごとの log2 の列 → 表に書く要約"""
    f = lambda v: float(mp.mpf(v)); F = [(f(v), t) for t, v in D if v != "-inf"]; top = max(F) if F else (float("-inf"), "none"); first = lambda lim: next((t for t, v in D if v != "-inf" and f(v) > lim), "never")
    r = {f"at_tau_{t}": D[t][1] for t in (1, 10, 100, 300, 500, 1000)}; r.update(largest=("-inf" if not F else (f"{top[0]:.2f}" if abs(top[0]) < 1e6 else f"{top[0]:.6g}")), largest_at_tau=top[1], first_tau_above_minus_256=first(-256), first_tau_above_minus_3=first(-3)); return r


if __name__ == "__main__":
    assert sys.argv[1] == "all"; procs = next((int(a[6:]) for a in sys.argv[2:] if a.startswith("procs=")), 4)
    (OUT / "logs").mkdir(parents=True, exist_ok=True); child = os.fork()                 # Pool を作る前に fork する。親は子の PID を表示してすぐ終わる
    if child > 0:
        print("started; pid of the child that goes on:", child, "; its records:", rel(OUT / "logs" / "pid_and_parent_pid.txt"), flush=True); os._exit(0)
    parent_at_start = os.getppid()
    try:
        os.setsid()
    except OSError as ex:
        print("os.setsid() failed; the process is not detached from the session; stopped without doing anything:", ex, flush=True); sys.exit(1)
    (OUT / "logs" / "pid_and_parent_pid.txt").write_text(f"pid {os.getpid()}\nparent pid at the start {parent_at_start}\n(after the parent has ended, the parent of this process should be 1 = launchd: ps -o pid,ppid -p {os.getpid()})\n")
    signal.signal(signal.SIGHUP, signal.SIG_IGN); (OUT / "logs").mkdir(parents=True, exist_ok=True); (OUT / "logs" / "pid.txt").write_text(f"{os.getpid()}\n"); print("start", time.strftime("%Y-%m-%d %H:%M:%S"), "pid", os.getpid(), "engine source sha256", sha(EXE.with_suffix(".cpp")), flush=True)
    inits = {name: make_inits(name) for name in INITS}; print("start states written", time.strftime("%H:%M:%S"), flush=True)
    jobs = [(name, mode, st, inits[name][st]) for name in INITS for mode in MODES for st in STARTS]; failed = []
    with Pool(procs) as pool:
        for name, mode, st, msg in pool.imap(run, jobs, chunksize=1):
            sec = json.loads((OUT / f"{name}__{mode}__{st}" / "done.json").read_text())["sec"] if msg == "ok" else float("nan")
            print("run", name, mode, st, msg, f"{sec:.1f} s", time.strftime("%H:%M:%S"), flush=True); failed += [] if msg == "ok" else [(name, mode, st, msg)]
    if failed:
        (OUT / "summary.txt").write_text("runs that did not finish; no comparison made:\n" + "".join(" ".join(f) + "\n" for f in failed)); print((OUT / "summary.txt").read_text(), "end", time.strftime("%Y-%m-%d %H:%M:%S"), flush=True); sys.exit(1)
    rows = []
    with Pool(procs) as pool:
        AB = {(n, m): (a, b, c) for n, m, a, b, c in pool.map(check_AB, [(n, m) for n in INITS for m in MODES], chunksize=1)}; print("A and B done", time.strftime("%H:%M:%S"), flush=True)
        for name in INITS:
            for mode in MODES:
                r = dict(init=name, normalize=mode); r.update({f"sec_{st}": f"{json.loads((OUT / f'{name}__{mode}__{st}' / 'done.json').read_text())['sec']:.1f}" for st in STARTS})
                r["A_imaginary_parts_of_im0"], r["B_re0_vs_im0"], r["A_B_cells_compared"] = AB[(name, mode)]
                D = pool.map(check_D, [(name, mode, t) for t in range(STEPS + 1)], chunksize=16)
                (OUT / f"deviation_{name}__{mode}.tsv").write_text("tau\tlog2_max_abs_z_minus_u_x_over_max_abs_x\tK_s_minus_difference_of_E\tcells_not_exactly_equal_none_only\tcells_im0\tcells_c1pi\n" + "\n".join("\t".join(str(x) for x in d) for d in D) + "\n")
                r.update({f"D_log2_deviation_{k}": v for k, v in digest([(d[0], d[1]) for d in D]).items()})
                r["D_first_tau_where_E_differs_from_K_s"] = next((d[0] for d in D if d[2] != 0), "none")
                r["D_none_exact_integer_check"] = "not made (normalized)" if mode != "none" else ("same at all steps" if all(d[3] == "0" for d in D) else f"DIFFERENT first at tau {next(d[0] for d in D if d[3] != '0')}, {sum(int(d[3]) for d in D)} cell-steps")
                for st in STARTS:
                    Ed = pool.map(check_E, [(name, mode, st, t) for t in range(STEPS + 1)], chunksize=16)
                    (OUT / f"difference_from_old_{name}__{mode}__{st}.tsv").write_text("tau\tlog2_max_abs_new_minus_old_over_max_abs_old\tE_new_minus_E_old\tcells_new\tcells_old\n" + "\n".join("\t".join(str(x) for x in e) for e in Ed) + "\n")
                    r.update({f"E_{st}_log2_difference_{k}": v for k, v in digest([(t, v) for t, v, *_ in Ed]).items()}); r[f"E_{st}_first_tau_where_E_differs"] = next((t for t, _, k, *_ in Ed if k != 0), "none")
                rows.append(r); print(" | ".join(f"{k}={v}" for k, v in r.items()), flush=True)
    Hd = list(rows[0]); (OUT / "result.tsv").write_text("\t".join(Hd) + "\n" + "\n".join("\t".join(str(r[h]) for h in Hd) for r in rows) + "\n")
    L = [f"30 runs of the engine bitexact_v1_1, N = 8, --prec {P}, {STEPS} steps, all steps and all cells compared\n"]
    for r in rows:
        tag = f"{r['init'][4:12]} {r['normalize']}"
        L.append(f"{tag}: A {r['A_imaginary_parts_of_im0']}; B {r['B_re0_vs_im0']}; D exact (none) {r['D_none_exact_integer_check']}; D log2 at tau 1, 10, 100, 1000: {r['D_log2_deviation_at_tau_1']}, {r['D_log2_deviation_at_tau_10']}, {r['D_log2_deviation_at_tau_100']}, {r['D_log2_deviation_at_tau_1000']}, largest {r['D_log2_deviation_largest']} at tau {r['D_log2_deviation_largest_at_tau']}\n")
        for st in STARTS:
            L.append(f"   new - old ({st}) log2 at tau 1, 10, 100, 300, 500, 1000: " + ", ".join(r[f"E_{st}_log2_difference_at_tau_{t}"] for t in (1, 10, 100, 300, 500, 1000)) + f"; first above -256 at tau {r[f'E_{st}_log2_difference_first_tau_above_minus_256']}, above -3 at tau {r[f'E_{st}_log2_difference_first_tau_above_minus_3']}\n")
    (OUT / "summary.txt").write_text("".join(L))
    fs = [pathlib.Path(__file__).resolve(), EXE.with_suffix(".cpp"), HERE / "Makefile", OUT / "result.tsv", OUT / "summary.txt"] + sorted(OUT.glob("deviation_*.tsv")) + sorted(OUT.glob("difference_*.tsv")) + sorted((OUT / "init").glob("*")) + sorted(p for d in OUT.glob("BS__*") for p in d.glob("*") if p.is_file())
    (OUT / "sha256.tsv").write_text("".join(f"{sha(p)}  {rel(p)}\n" for p in fs)); print((OUT / "summary.txt").read_text(), end=""); print("end", time.strftime("%Y-%m-%d %H:%M:%S"), flush=True)
