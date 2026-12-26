#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""照合 2：N = 8 で、全マスに 1 + i を掛けた初期値を v0_8 で走らせ、v0_7 の実数の走行（照合 1 の ref）と照合する。実部と虚部が両方 0 でないマスの掛け算（交差項）を通す。2026-12-26
初期値: 照合 1 と同じ 2 個。各行「i j k 仮数 指数」を「i j k 仮数 指数 仮数 指数」に書き換えるだけ（init_times_1_plus_i/）。計算は入らない。
走行: v0_8、正規化 5 通り、512 ビット、1,000 歩、全部の歩を保存、スレッド 2（照合 1 と同じ引数）。
予想（共役なしの 3 つの掛け算: Tri(cT) = c³ Tri(T)）:
 正規化なし（none）: s 歩目の状態 = c_s ×（ref の状態）、c_0 = 1 + i、c_(s+1) = c_s³。c_s = 2^K_s (1 + i)（偶数歩）、2^K_s (−1 + i)（奇数歩）、K_0 = 0、K_(s+1) = 3 K_s + 1。
   【最初の版の誤り】最初は「2 のべきと符号だけの違いなので全部の桁で照合できる」と考え、仮数を文字単位で比べた。1 歩目で合わなかった（種なし 512 マス中 104 マス、129 桁目あたり＝ 512 ビットより下の桁）。
     理由: ab + ab = 2ab のような足し算で仮数が 1 ビット繰り上がり、mpf が語（64 ビット）単位で切り捨てる位置が実数の計算とずれる。値は同じで、切り捨ての桁だけが違う。
     予想のほうが誤りだったので、none も下の「正規化あり」と同じく、ずれの大きさを測る形に直した。最初の版の出力は result_first_version_… 、summary_first_version_… 、logs/all_first_version_… に残した。
   none で測るもの: z × 2^E(v0_8) と c_s × x × 2^E(ref) の差。u_s = (±1 + i) × 2^(K_s − (E(v0_8) − E(ref))) として、下と同じ量を書く。
     K_s − (E(v0_8) − E(ref)) も列に書く（0 なら全体の大きさが予想どおり。二つの走行が丸めの違いから離れたあとは 0 でなくなり、ずれの値も大きさの違いをそのまま含む）。
     （3 番目の版はこの数が 64 未満であることを要求して止まった。離れたあとの走行では成り立たない要求だったので外した。ログは logs/ に残した。）
 正規化あり（whole・block8・cell・triangle）: 割る数に |1 + i| = √2 が入るので、全部の桁での一致は起きない。s 歩目の状態 = u_s ×（ref の状態）、
   u_0 = 1 + i、s ≥ 1 では u_s = e^(iπ/4)（偶数歩）、e^(3iπ/4)（奇数歩）のはず。合否は付けず、ずれの大きさを測って書く:
     全部の歩で、max_マス |z − u_s x| ÷ max_マス |x| の log2（576 ビットで計算。z は v0_8、x は ref）。表には全部の歩の最大と、それが出た歩、1,000 歩目の値を書く。
乱数は使わない。合わない所があれば、最初に合わなかった歩と項目を書く。
出力: runs/check_2_n8_times_1_plus_i_20261226/（走行 10 本、init_times_1_plus_i/、result.tsv、deviation_<走行>.tsv、summary.txt、sha256.tsv、logs/）
使い方（セッションから切り離して起動する）: nohup python3 <このファイル> all [procs=4] > runs/check_2_n8_times_1_plus_i_20261226/logs/all.txt 2>&1 &
"""
import importlib, json, os, pathlib, signal, sys, time
from multiprocessing import Pool
import mpmath as mp
C1 = importlib.import_module("check_1_n8_v0_8_against_v0_7_imaginary_parts_zero_and_real_parts_zero_five_ways_1000_steps_20261226")
HERE = C1.HERE; REF = C1.OUT; OUT = HERE / "runs" / "check_2_n8_times_1_plus_i_20261226"; INITS, MODES, PREC, STEPS = C1.INITS, C1.MODES, C1.PREC, C1.STEPS; sha = C1.sha; rel = C1.rel; WP = PREC + 64
sys.set_int_max_str_digits(0)


def init_times_1_plus_i(name):
    src = C1.SRC / "init" / f"{name}.tri2"; dst = OUT / "init_times_1_plus_i" / f"{name}__times_1_plus_i.tri2"; dst.parent.mkdir(parents=True, exist_ok=True); out = []
    for l in src.read_text().splitlines():
        if l.startswith("#") or l[0].isalpha():
            out.append("FORMAT BIGEXP_COMPLEX_HEX" if l.startswith("FORMAT") else l)
        else:
            i, j, k, m, e = l.split(); assert m != "0"; out.append(f"{i} {j} {k} {m} {e} {m} {e}")
    dst.write_text("\n".join(out) + "\n"); return dst


def parse(p):
    """状態ファイル → (見出しの辞書, 行のリスト)"""
    H, R = {}, []
    for l in pathlib.Path(p).read_text().splitlines():
        if l.startswith("#"):
            continue
        if l[0].isalpha():
            k, _, v = l.partition(" "); H[k] = v
        else:
            R.append(l.split())
    return H, R


def k_list():
    K = [0]
    for _ in range(STEPS):
        K.append(3 * K[-1] + 1)
    return K


KS = k_list()


def val(m, e):
    if m == "0":
        return mp.mpf(0)
    s = -1 if m.startswith("-") else 1; body, _, x = m.lstrip("-").partition("@"); h = body[2:]; return s * mp.ldexp(mp.mpf(int(h, 16)), 4 * (int(x) - len(h)) + int(e))


def dev_one(a):
    name, mode, t = a; mp.mp.prec = WP; H7, R7 = parse(REF / f"{name}__{mode}__ref_v0_7" / "states" / f"state_tau_{t:06d}.tri2"); H8, R8 = parse(OUT / f"{name}__{mode}__times_1_plus_i_v0_8" / "states" / f"state_tau_{t:06d}.tri2")
    assert len(R7) == len(R8) and all(H7[k] == H8[k] for k in ("N", "TAU", "NZ")), (name, mode, t)
    if mode == "none":
        sh = KS[t] - (int(H8["E_DEC"]) - int(H7["E_DEC"])); u = mp.mpc(1 if t % 2 == 0 else -1, 1) * mp.ldexp(mp.mpf(1), sh)
    else:
        assert H7["E_DEC"] == "0" and H8["E_DEC"] == "0"; r2 = 1 / mp.sqrt(2); u = mp.mpc(1, 1) if t == 0 else (mp.mpc(r2, r2) if t % 2 == 0 else mp.mpc(-r2, r2))
    top = mp.mpf(0); big = mp.mpf(0); sh = sh if mode == "none" else 0
    for x7, x8 in zip(R7, R8):
        assert x7[:3] == x8[:3]; x = val(x7[3], x7[4]); z = mp.mpc(val(x8[3], x8[4]), val(x8[5], x8[6])); top = max(top, abs(z - u * x)); big = max(big, abs(x))
    return t, ("-inf" if top == 0 else f"{float(mp.log(top / big, 2)):.4f}"), sh


if __name__ == "__main__":
    assert sys.argv[1] == "all"; procs = next((int(a[6:]) for a in sys.argv[2:] if a.startswith("procs=")), 4)
    try:
        os.setsid()
    except OSError:
        pass
    signal.signal(signal.SIGHUP, signal.SIG_IGN); (OUT / "logs").mkdir(parents=True, exist_ok=True); (OUT / "logs" / "pid.txt").write_text(f"{os.getpid()}\n"); print("start", time.strftime("%Y-%m-%d %H:%M:%S"), "pid", os.getpid(), flush=True)
    rows = []
    for name in INITS:
        init = init_times_1_plus_i(name)
        for mode in MODES:
            d = OUT / f"{name}__{mode}__times_1_plus_i_v0_8"; q = C1.run(C1.EXE8, init, d, mode); ref = json.loads((REF / f"{name}__{mode}__ref_v0_7" / "done.json").read_text()); r = dict(init=name, normalize=mode, sec_ref_v0_7=f"{ref['sec']:.1f}", sec_v0_8=f"{q['sec']:.1f}")
            P = [l.split("\t") for l in (d / "imaginary_part.tsv").read_text().splitlines()[1:]]; r["cells_with_both_parts_not_zero_at_every_step"] = "yes" if all(x[1] == x[2] == x[3] for x in P) else "NO"
            if True:
                with Pool(procs) as pool:
                    D = pool.map(dev_one, [(name, mode, t) for t in range(STEPS + 1)], chunksize=16)
                (OUT / f"deviation_{name}__{mode}.tsv").write_text("tau\tlog2_max_abs_z_minus_u_x_over_max_abs_x\tK_s_minus_difference_of_E\n" + "\n".join(f"{t}\t{v}\t{k}" for t, v, k in D) + "\n"); F = [(float(v), t) for t, v, _ in D if v != "-inf"]; r["first_tau_where_E_differs_from_the_expected_K_s"] = next((t for t, _, k in D if k != 0), "none"); top = max(F) if F else (float("-inf"), 0)
                r["cells_compared"] = "all cells of 1001 states"; r["log2_deviation_at_tau_1"] = D[1][1]; r["log2_deviation_at_tau_10"] = D[10][1]; r["log2_deviation_at_tau_100"] = D[100][1]; r["log2_largest_deviation_all_steps"] = f"{top[0]:.2f}"; r["at_tau"] = top[1]; r["log2_deviation_at_tau_1000"] = D[-1][1]
            rows.append(r); print(" | ".join(f"{k}={v}" for k, v in r.items()), flush=True)
    H = list(rows[0]); (OUT / "result.tsv").write_text("\t".join(H) + "\n" + "\n".join("\t".join(str(r[h]) for h in H) for r in rows) + "\n")
    (OUT / "summary.txt").write_text("log2 of the largest relative deviation |z - u_s x| / max|x| at tau 1, 10, 100, 1000, and the largest over all steps:\n" + "".join(f"{r['init'][4:12]} {r['normalize']}: {r['log2_deviation_at_tau_1']}, {r['log2_deviation_at_tau_10']}, {r['log2_deviation_at_tau_100']}, {r['log2_deviation_at_tau_1000']}; largest {r['log2_largest_deviation_all_steps']} at tau {r['at_tau']}\n" for r in rows))
    fs = [pathlib.Path(__file__).resolve(), C1.EXE8.with_suffix(".cpp"), OUT / "result.tsv", OUT / "summary.txt"] + sorted(OUT.glob("deviation_*.tsv")) + sorted((OUT / "init_times_1_plus_i").glob("*")) + sorted(p for d in OUT.glob("BS__*") for p in d.glob("*") if p.is_file())
    (OUT / "sha256.tsv").write_text("".join(f"{sha(p)}  {rel(p)}\n" for p in fs)); print((OUT / "summary.txt").read_text(), end=""); print("end", time.strftime("%Y-%m-%d %H:%M:%S"), flush=True)
