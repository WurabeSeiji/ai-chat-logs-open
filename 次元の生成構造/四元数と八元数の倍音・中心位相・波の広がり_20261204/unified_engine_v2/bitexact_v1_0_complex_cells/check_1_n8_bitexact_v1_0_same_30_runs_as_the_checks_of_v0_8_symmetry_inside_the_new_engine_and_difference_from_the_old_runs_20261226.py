#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""照合 1（bitexact_v1_0）：作り直した走行系を、v0_8 の照合 1・照合 2 と厳密に同じ条件で走らせる。条件は足さない。2026-12-26
この走行が、作り直した走行系の最初の実行である（それまではコンパイルだけ）。

初期値（作り直さない）: v0_7 の runs/cross_n8_same_conditions_as_n64_20261225/init/ の BS__n8__none__512bit.tri2 と BS__n8__c14__512bit.tri2。
  SHA-256 を記録（同じフォルダの json）と照合してから使う。旧形式（仮数は 16 進の小数、値 = 0.h × 16^x × 2^e）を新形式（整数の仮数 m と指数 e、値 = m × 2^e）へ写す:
  m = int(h, 16)、e = 4 (x − len(h)) + e_old。割り算も丸めも入らない。m が P ビットを超えたら止まる（超えた仮数を縮めない）。
  出発状態 3 通り（どれも写すだけで計算は入らない）:
    im0     そのまま（虚数部は全部 0）                    行「i j k m e 0 0」
    re0     全マスに i を掛ける（実数部は全部 0）          行「i j k 0 0 m e」
    c1pi    全マスに 1 + i を掛ける                       行「i j k m e m e」
走行: 初期値 2 個 × 正規化 5 通り（none・whole・block8・cell・triangle）× 出発状態 3 通り = 30 本。
  引数: --mantissa-bits 576 --steps 1000 --save-steps 0..1000 --threads 2（歩数・保存・スレッド数は v0_8 の照合と同じ。仮数のビット数は下の変更の記録を見よ）。
【変更の記録 2026-12-26】最初の版は --mantissa-bits 512 だった。起動すると、初期値を写す段階で止まった（走行は 1 本も始まらなかった。ログ: logs/all_first_attempt_stopped_…txt）。
  理由: 昨日の初期値ファイルは「512bit」という名前で PREC_BITS 512 と書いてあるが、仮数が 512 ビットに収まっていない
  （種なし 224 マス中 192 マス、種あり 512 マス中 511 マスが 513〜576 ビット、最長 576 ビット）。古い走行系は mpf が語（64 ビット）単位で桁を持つので、指定より長い仮数をそのまま受け取って走っていた。
  著者の決定（案 1）: 初期値は昨日のファイルの値をそのまま使い、新しい走行系を 576 ビットで走らせる。したがって古い走行との違いには、走行系の違いに加えて
  「古い走行系が走行中に実際に持っていた桁数（語単位で演算ごとに変わる。確かめていない）と 576 ビットの違い」が含まれる。
  2 回目の起動: 走行 30 本は全部完了した。照合が種あり・cell の 113 歩目で止まった（ログ: logs/all_second_attempt_…txt）。照合プログラムが「im0 と c1pi で 0 でないマスの集合が同じ」を要求していたが、
  その歩では im0 だけ 4 マスが厳密に 0 だった（走行が離れたあとでは成り立たない要求。v0_8 の照合 2 で一度した誤りと同じ種類）。0 のマスも値 0 として比べるように直し、0 でないマスの数を列に足した。
  none で全体の大きさ 2^E が離れたあとは log2 が非常に大きな数になるので、絶対値 10^6 以上は有効 6 桁の指数表記にした。走行はやり直さない（done.json のある走行はそのまま使う）。
  照合に使う mpmath の桁数も 576 から P + 64 = 640 ビットに変えた（P ビットの数の差を落とさないため）。

調べること（全部の歩、全部のマス）:
 A  im0: 虚数部が全部のマスで「0 0」のままか（状態ファイルを直接読む）。
 B  re0 対 im0: Tri(iT) = −i Tri(T) なので、s 歩目の re0 の状態は、偶数歩なら i ×、奇数歩なら −i ×（im0 の状態）。
    見出しが同じ、実部が「0 0」、虚部の仮数と指数が im0 の実部（奇数歩は符号を反転）と文字単位で同じ、を確かめる。
 D  c1pi 対 im0（前回気づいた問題が直ったか。前回＝ v0_8 の照合 2 では、10 本全部で 1 歩目から 2^-511〜2^-512 ずれた）:
    前回と同じ量を書く: 全部の歩で max_マス |z − u_s x| ÷ max_マス |x| の log2（P + 64 = 640 ビットの mpmath で計算。z は c1pi、x は im0）。
      none: u_s = (±1 + i) × 2^(K_s − (E(c1pi) − E(im0)))、K_0 = 0、K_(s+1) = 3 K_s + 1、符号は偶数歩 +、奇数歩 −。
      正規化あり: u_0 = 1 + i、s ≥ 1 では u_s = e^(iπ/4)（偶数歩）、e^(3iπ/4)（奇数歩）。
    none については、mpmath を通さない照合も行う: 全部のマスで、実部の仮数 = ±（im0 の仮数）、虚部の仮数 = im0 の仮数、
      指数 + E(c1pi) = im0 の指数 + K_s + E(im0)、が整数として厳密に成り立つか。成り立たないマスの数と最初の歩を書く。
    先に書いておく読み: none は全部の歩で厳密に一致するはず。正規化ありは u_s に √2 が入るので最下位ビット程度のずれは残るはず。外れたらそのまま書く。
 E  新しい走行 対 古い走行（どの程度違うか。一致を確かめるのではない）:
    相手: im0 ↔ v0_8 の照合 1 の ref_v0_7、re0 ↔ 照合 1 の re0_v0_8、c1pi ↔ 照合 2 の times_1_plus_i_v0_8（同じ初期値・正規化・512 ビット・1,000 歩）。
    量: 全部の歩で max_マス |z_new × 2^(E_new − E_old) − z_old| ÷ max_マス |z_old| の log2（640 ビットの mpmath）。E_new − E_old も列に書く。
    表（result.tsv）には 1・10・100・300・500・1,000 歩目の値、全部の歩の最大とその歩、はじめて −256 を超えた歩、はじめて −3 を超えた歩を書く
    （−256 と −3 は表にまとめるための目印で、計算には使わない。全部の歩の値は deviation_… と difference_… の表にある）。
log2 の値は表示用（mpmath から倍精度へ直して 4 桁で書く）。A・B と D の none の厳密な照合は文字列と整数だけで行う。乱数は使わない。合否を自分で丸めない。
出力: runs/check_1_n8_same_30_runs_as_v0_8_20261226/（init/、走行 30 本、result.tsv、deviation_<…>.tsv、difference_<…>.tsv、summary.txt、sha256.tsv、logs/）
使い方（セッションから切り離して起動する）: nohup python3 <このファイル> all [procs=4] > <出力フォルダ>/logs/all.txt 2>&1 &
"""
import hashlib, json, os, pathlib, signal, subprocess, sys, time
from multiprocessing import Pool
import mpmath as mp

HERE = pathlib.Path(__file__).resolve().parent; EXE = HERE / "tri_bitexact_complex_engine"
V7 = HERE.parent / "bigexp_v0_7_normalization_by_parameter"; V8 = HERE.parent / "bigexp_v0_8_complex_cells_normalization_by_parameter"
SRC = V7 / "runs" / "cross_n8_same_conditions_as_n64_20261225"; OLD1 = V8 / "runs" / "check_1_n8_against_v0_7_20261226"; OLD2 = V8 / "runs" / "check_2_n8_times_1_plus_i_20261226"
OUT = HERE / "runs" / "check_1_n8_same_30_runs_as_v0_8_20261226"
INITS = ("BS__n8__none__512bit", "BS__n8__c14__512bit"); MODES = ("none", "whole", "block8", "cell", "triangle"); STARTS = ("im0", "re0", "c1pi")
OLD = {"im0": (OLD1, "ref_v0_7"), "re0": (OLD1, "re0_v0_8"), "c1pi": (OLD2, "times_1_plus_i_v0_8")}
P, STEPS, THREADS = 576, 1000, 2; WP = P + 64; OLD_PREC = "512"
sha = lambda p: hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest(); rel = lambda p: os.path.relpath(p, HERE)
sys.set_int_max_str_digits(0)


def old_parts(m, e):
    """旧形式の 1 個の数（仮数 '-0.h@x'、指数 e）→ 整数の (m, e)。値 = m × 2^e。計算は整数だけ"""
    if m == "0":
        return 0, 0
    s = -1 if m.startswith("-") else 1; body, _, x = m.lstrip("-").partition("@"); assert body.startswith("0."), m; h = body[2:]
    return s * int(h, 16), 4 * (int(x) - len(h)) + int(e)


def make_inits(name):
    """旧形式の初期値 → 新形式の 3 個の出発状態。写すだけ"""
    src = SRC / "init" / f"{name}.tri2"; rec = json.loads((SRC / "init" / f"{name}.json").read_text())["sha256"]; assert sha(src) == rec, (name, sha(src), rec)
    H, cells = {}, []
    for l in src.read_text().splitlines():
        if l.startswith("#"):
            continue
        if l[0].isalpha():
            k, _, v = l.partition(" "); H[k] = v
        else:
            i, j, k, m, e = l.split(); mm, ee = old_parts(m, e); assert mm != 0 and abs(mm).bit_length() <= P, (name, l[:40], abs(mm).bit_length())
            cells.append((int(i), int(j), int(k), f"{mm:x}" if mm > 0 else f"-{-mm:x}", str(ee)))
    assert H["FORMAT"] == "BIGEXP_HEX" and H["PREC_BITS"] == OLD_PREC and H["TAU"] == "0" and H["E_DEC"] == "0" and int(H["NZ"]) == len(cells), H
    cells.sort(); d = OUT / "init"; d.mkdir(parents=True, exist_ok=True); res = {}
    line = {"im0": lambda m, e: f"{m} {e} 0 0", "re0": lambda m, e: f"0 0 {m} {e}", "c1pi": lambda m, e: f"{m} {e} {m} {e}"}
    for st in STARTS:
        p = d / f"{name}__{st}.tri3"
        p.write_text(f"# TRI_BITEXACT_STATE_V1\nN {H['N']}\nMANTISSA_BITS {P}\nTAU 0\nE 0\nCELLS {len(cells)}\n" + "".join(f"{i} {j} {k} {line[st](m, e)}\n" for i, j, k, m, e in cells)); res[st] = p
    (d / f"{name}.json").write_text(json.dumps(dict(source=os.path.relpath(src, HERE), source_sha256=rec, cells=len(cells), longest_mantissa_bits=max(int(m.lstrip("-"), 16).bit_length() for *_, m, _ in cells), files={st: dict(file=rel(p), sha256=sha(p)) for st, p in res.items()}), indent=1))
    return res


def run(a):
    name, mode, st, init = a; d = OUT / f"{name}__{mode}__{st}"
    if not (d / "done.json").exists():
        d.mkdir(parents=True, exist_ok=True); cmd = [str(EXE), "--normalize", mode, "--mantissa-bits", str(P), "--steps", str(STEPS), "--save-steps", f"0..{STEPS}", "--threads", str(THREADS), "--init-file", str(init), "--out-dir", str(d)]
        (d / "command.txt").write_text(" ".join(rel(c) if c.startswith("/") else c for c in cmd) + "\n（実行した場所: このプログラムのあるフォルダ）\n"); t0 = time.time(); r = subprocess.run(cmd, capture_output=True, text=True)
        (d / "engine_stdout.txt").write_text(r.stdout[-20000:]); (d / "engine_stderr.txt").write_text(r.stderr[-20000:])
        if r.returncode != 0:
            return name, mode, st, f"ENGINE RETURNED {r.returncode}: {r.stderr[-300:]}"
        q = json.loads((d / "run_meta.json").read_text()); S = sorted((d / "states").glob("*.tri3"))
        if len(S) != STEPS + 1 or q["final_tau"] != STEPS or q["stopped_reason"] != "completed":
            return name, mode, st, f"NOT COMPLETE: {len(S)} states, final_tau {q['final_tau']}, {q['stopped_reason']}"
        (d / "states_sha256.tsv").write_text("file\tsha256\n" + "\n".join(f"{p.name}\t{sha(p)}" for p in S) + "\n")
        (d / "done.json").write_text(json.dumps(dict(engine=q["engine"], gmp=q["gmp_version"], N=q["N"], normalize=mode, mantissa_bits=P, steps=STEPS, final_tau=q["final_tau"], stopped=q["stopped_reason"], threads=THREADS, sec=q["elapsed_sec"], wall_sec=time.time() - t0, init=rel(init), init_sha256=sha(init)), indent=1))
    return name, mode, st, "ok"


def parse_new(p):
    """新形式の状態 → (見出し, {(i,j,k): (rm, re, im, ie)}（文字列のまま）)"""
    H, R = {}, {}
    for l in pathlib.Path(p).read_text().splitlines():
        if l.startswith("#"):
            continue
        if l[0].isalpha():
            k, _, v = l.partition(" "); H[k] = v
        else:
            x = l.split(); R[(x[0], x[1], x[2])] = tuple(x[3:])
    return H, R


def parse_old(p):
    """旧形式の状態 → (見出し, {(i,j,k): ((m, e) 実部, (m, e) 虚部)}（整数）)"""
    H, R = {}, {}
    for l in pathlib.Path(p).read_text().splitlines():
        if l.startswith("#"):
            continue
        if l[0].isalpha():
            k, _, v = l.partition(" "); H[k] = v
        else:
            x = l.split(); R[(x[0], x[1], x[2])] = (old_parts(x[3], x[4]), old_parts(x[5], x[6]) if len(x) == 7 else (0, 0))
    return H, R


state = lambda name, mode, st, t: OUT / f"{name}__{mode}__{st}" / "states" / f"state_tau_{t:06d}.tri3"
neg = lambda m: m[1:] if m.startswith("-") else "-" + m
num = lambda m, e: mp.ldexp(mp.mpf(m), e) if m else mp.mpf(0)
newc = lambda v: mp.mpc(num(int(v[0], 16), int(v[1])), num(int(v[2], 16), int(v[3])))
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
        H0, R0 = parse_new(state(name, mode, "im0", t)); H1, R1 = parse_new(state(name, mode, "re0", t)); n += len(R0)
        if resA == "same" and any(v[2:] != ("0", "0") for v in R0.values()):
            resA = f"NOT ZERO first at tau {t}"
        if resB == "same":
            if H0 != H1 or set(R0) != set(R1):
                resB = f"DIFFERENT header or cells at tau {t}"
            else:
                bad = next((c for c, v in R0.items() if R1[c] != ("0", "0", v[0] if t % 2 == 0 else neg(v[0]), v[1])), None)
                if bad:
                    resB = f"DIFFERENT cell at tau {t}: {' '.join(bad)}"
    return name, mode, resA, resB, n


def check_D(a):
    """c1pi 対 im0 の 1 歩ぶん"""
    name, mode, t = a; mp.mp.prec = WP; H0, R0 = parse_new(state(name, mode, "im0", t)); H1, R1 = parse_new(state(name, mode, "c1pi", t)); assert H0["N"] == H1["N"] and H0["TAU"] == H1["TAU"], (name, mode, t); Z = ("0", "0", "0", "0")
    E0, E1 = int(H0["E"]), int(H1["E"]); sh = 0; exact_bad = ""
    if mode == "none":
        sh = KS[t] - (E1 - E0); u = mp.mpc(1 if t % 2 == 0 else -1, 1) * mp.ldexp(mp.mpf(1), sh); nb = 0
        for c in set(R0) | set(R1):
            v = R0.get(c, Z); z = R1.get(c, Z); assert v[2:] == ("0", "0")
            if v[0] == "0" or z[0] == "0":
                nb += not (v[:2] == ("0", "0") and z == Z); continue
            nb += not (z[0] == (v[0] if t % 2 == 0 else neg(v[0])) and z[2] == v[0] and int(z[1]) + E1 == int(v[1]) + KS[t] + E0 and int(z[3]) + E1 == int(v[1]) + KS[t] + E0)
        exact_bad = str(nb)
    else:
        assert E0 == 0 and E1 == 0; r2 = 1 / mp.sqrt(2); u = mp.mpc(1, 1) if t == 0 else (mp.mpc(r2, r2) if t % 2 == 0 else mp.mpc(-r2, r2))
    top = big = mp.mpf(0)
    for c in set(R0) | set(R1):
        x = newc(R0.get(c, Z)); top = max(top, abs(newc(R1.get(c, Z)) - u * x)); big = max(big, abs(x))
    return t, lg(top, big), sh, exact_bad, len(R0), len(R1)


def check_E(a):
    """新しい走行 対 古い走行の 1 歩ぶん"""
    name, mode, st, t = a; mp.mp.prec = WP; od, suffix = OLD[st]; H1, R1 = parse_new(state(name, mode, st, t)); H0, R0 = parse_old(od / f"{name}__{mode}__{suffix}" / "states" / f"state_tau_{t:06d}.tri2")
    dE = int(H1["E"]) - int(H0["E_DEC"]); keys = set(R0) | set(R1); top = big = mp.mpf(0); zero = ((0, 0), (0, 0))
    for c in keys:
        o = R0.get(c, zero); zo = mp.mpc(num(*o[0]), num(*o[1])); zn = newc(R1[c]) if c in R1 else mp.mpc(0)
        top = max(top, abs(mp.mpc(mp.ldexp(zn.real, dE), mp.ldexp(zn.imag, dE)) - zo)); big = max(big, abs(zo))
    return t, lg(top, big), dE, len(R1), len(R0)


def digest(D):
    """歩ごとの log2 の列 → 表に書く要約"""
    f = lambda v: float(mp.mpf(v)); F = [(f(v), t) for t, v in D if v != "-inf"]; top = max(F) if F else (float("-inf"), "none"); first = lambda lim: next((t for t, v in D if v != "-inf" and f(v) > lim), "never")
    r = {f"at_tau_{t}": D[t][1] for t in (1, 10, 100, 300, 500, 1000)}; r.update(largest=("-inf" if not F else (f"{top[0]:.2f}" if abs(top[0]) < 1e6 else f"{top[0]:.6g}")), largest_at_tau=top[1], first_tau_above_minus_256=first(-256), first_tau_above_minus_3=first(-3)); return r


if __name__ == "__main__":
    assert sys.argv[1] == "all"; procs = next((int(a[6:]) for a in sys.argv[2:] if a.startswith("procs=")), 4)
    try:
        os.setsid()
    except OSError:
        pass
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
    L = [f"30 runs of the engine bitexact_v1_0, N = 8, {P} bit, {STEPS} steps, all steps and all cells compared\n"]
    for r in rows:
        tag = f"{r['init'][4:12]} {r['normalize']}"
        L.append(f"{tag}: A {r['A_imaginary_parts_of_im0']}; B {r['B_re0_vs_im0']}; D exact (none) {r['D_none_exact_integer_check']}; D log2 at tau 1, 10, 100, 1000: {r['D_log2_deviation_at_tau_1']}, {r['D_log2_deviation_at_tau_10']}, {r['D_log2_deviation_at_tau_100']}, {r['D_log2_deviation_at_tau_1000']}, largest {r['D_log2_deviation_largest']} at tau {r['D_log2_deviation_largest_at_tau']}\n")
        for st in STARTS:
            L.append(f"   new - old ({st}) log2 at tau 1, 10, 100, 300, 500, 1000: " + ", ".join(r[f"E_{st}_log2_difference_at_tau_{t}"] for t in (1, 10, 100, 300, 500, 1000)) + f"; first above -256 at tau {r[f'E_{st}_log2_difference_first_tau_above_minus_256']}, above -3 at tau {r[f'E_{st}_log2_difference_first_tau_above_minus_3']}\n")
    (OUT / "summary.txt").write_text("".join(L))
    fs = [pathlib.Path(__file__).resolve(), EXE.with_suffix(".cpp"), HERE / "Makefile", OUT / "result.tsv", OUT / "summary.txt"] + sorted(OUT.glob("deviation_*.tsv")) + sorted(OUT.glob("difference_*.tsv")) + sorted((OUT / "init").glob("*")) + sorted(p for d in OUT.glob("BS__*") for p in d.glob("*") if p.is_file())
    (OUT / "sha256.tsv").write_text("".join(f"{sha(p)}  {rel(p)}\n" for p in fs)); print((OUT / "summary.txt").read_text(), end=""); print("end", time.strftime("%Y-%m-%d %H:%M:%S"), flush=True)
