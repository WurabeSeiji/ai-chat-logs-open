#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""検証：系 R のエンジン。2026-12-22
1. 独立に書いた計算（mpmath 2048 ビット、行列 Σ_p M_p M_b M_p の形、エンジンのコードを使わない）と、各歩の状態・割った量を比べる。
   初期値 = N = 8 のギチギチに同じ種（過去の走行の初期ファイル）、30 歩。差は 2^-512 の桁から始まり毎歩 3 倍以内で育つはず。
2. 系 R の 1 歩目は、板を 1 にそろえた初期値に系 0 を 1 歩かけ、板ごとに割ったものと同じか。
3. スレッド 1 と 8 で状態がバイト単位で同じか。
4. 通しの 200 歩と、100 歩で保存して再開した 100 歩が、バイト単位で同じか（系 0 も）。
5. 板が 1 でない初期値を --set-plates-to-1-at-start なしで渡すと止まるか。規則を変える引数で止まるか。
6. 系 0：N = 4 の整数の配列で 5 歩、整数の厳密な計算と一致するか（4096 ビット）。
出力: runs/check_engines_20261222.txt
"""
import csv, hashlib, pathlib, subprocess, sys, tempfile
import mpmath as mp
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "bigexp_v0_1")); sys.dont_write_bytecode = True
import tri_bigexp_io as io

E0, ER = HERE / "system_0_tri_only" / "tri_system_0_engine", HERE / "system_R_every_plate_size_1" / "tri_system_R_engine"
PK = HERE.parent / "bigexp_v0_4_sparse_seed_every_step" / "runs" / "n8_all_64_positions_filled_reference_and_three_neighbours_of_cell_000_times_1_plus_eps_different_or_equal_along_i_j_k_long_run_to_40000_steps_20261219"
INIT = PK / "equal_eps_1over16_on_i_j_k" / "states" / "state_tau_000000.tri2"
mp.mp.prec = 2048
TXT = []


def say(s):
    TXT.append(s); print(s, flush=True)


def run(exe, d, *a):
    r = subprocess.run([str(exe), "--out-dir", str(d), *map(str, a)], capture_output=True, text=True); return r


def load(p, prec=2048):
    s = io.load_bigexp_state_mpmath(str(p), prec_bits=prec); mp.mp.prec = 2048; N = s["N"]; T = np.full((N, N, N), mp.mpf(0), dtype=object)
    for (i, j, k), (m, e) in s["entries"].items():
        T[i, j, k] = mp.ldexp(m, e)
    return T, s["E"]


def tri(T):
    N = len(T); M = [T[:, b, :] for b in range(N)]; O = np.empty_like(T)
    for b in range(N):
        O[:, b, :] = sum(M[p].dot(M[b]).dot(M[p]) for p in range(N))
    return O


def plates(T):
    return [mp.sqrt(sum(x * x for x in T[:, b, :].ravel())) for b in range(len(T))]


def main():
    ok = True
    with tempfile.TemporaryDirectory() as td:
        td = pathlib.Path(td)
        r = run(ER, td / "a", "--prec", 512, "--steps", 200, "--save-steps", "0..30,100..200", "--threads", 8, "--init-file", INIT, "--set-plates-to-1-at-start"); assert r.returncode == 0, r.stderr
        T, _ = load(INIT); s = plates(T); T = np.array([[[T[i, j, k] / s[j] for k in range(8)] for j in range(8)] for i in range(8)], dtype=object)
        D = {(int(x["tau"]), int(x["plate_j"])): float(x["log2_size"]) for x in csv.DictReader(open(td / "a" / "divided_sizes.tsv"), delimiter="\t")}
        HX = {(int(x["tau"]), int(x["plate_j"])): (x["size_mantissa_hex"], int(x["size_exponent2"])) for x in csv.DictReader(open(td / "a" / "divided_sizes.tsv"), delimiter="\t")}
        line, worst = [], float("-inf")
        for t in range(31):
            A, E = load(td / "a" / "states" / f"state_tau_{t:06d}.tri2"); assert E == 0
            d = max(abs(x - y) for x, y in zip(A.ravel(), T.ravel())); ds = max(abs(mp.ldexp(io.hex_mant_to_mpf(HX[t, b][0]), HX[t, b][1]) - s[b]) / s[b] for b in range(8))
            mp.mp.prec = 2048
            b2 = float(mp.log(d, 2)) if d else -9999; worst = max(worst, b2 - 1.6 * t)
            if t % 5 == 0:
                line.append(f"{t}: 2^{b2:.1f}, sizes 2^{float(mp.log(ds, 2)) if ds else -9999:.1f}")
            T = tri(T); s = plates(T); T = np.array([[[T[i, j, k] / s[j] for k in range(8)] for j in range(8)] for i in range(8)], dtype=object)
        g = worst < -500; ok &= g; say("1. largest difference from the independent calculation: " + "; ".join(line) + f"  -> stays below 2^(-500 + 1.6 tau): {g}")
        # 2
        r = run(E0, td / "b", "--prec", 512, "--steps", 1, "--save-steps", "0,1", "--init-file", td / "a" / "states" / "state_tau_000000.tri2"); assert r.returncode == 0, r.stderr
        A, E = load(td / "b" / "states" / "state_tau_000001.tri2"); p = plates(A); B, _ = load(td / "a" / "states" / "state_tau_000001.tri2")
        d = max(abs(A[i, j, k] / p[j] - B[i, j, k]) for i in range(8) for j in range(8) for k in range(8)); g = d < mp.mpf(2) ** -505; ok &= g
        say(f"2. one step of system 0, then divided plate by plate, equals one step of system R: {g} (difference 2^{float(mp.log(d, 2)) if d else -9999:.1f})")
        # 3
        sh = lambda d: {f.name: hashlib.sha256(f.read_bytes()).hexdigest() for f in sorted((d / "states").glob("*.tri2"))}
        r = run(ER, td / "c", "--prec", 512, "--steps", 200, "--save-steps", "0..30,100..200", "--threads", 1, "--init-file", INIT, "--set-plates-to-1-at-start"); a, c = sh(td / "a"), sh(td / "c")
        g = a == c and len(a) == 132; ok &= g; say(f"3. threads 1 and 8 give the same {len(a)} state files: {g}")
        # 4
        r = run(ER, td / "e", "--prec", 512, "--steps", 100, "--save-steps", "100..200", "--init-file", td / "a" / "states" / "state_tau_000100.tri2"); assert r.returncode == 0, r.stderr
        e = sh(td / "e"); g = len(e) == 101 and all(a[k] == v for k, v in e.items()); ok &= g; say(f"4. system R resumed at step 100 equals the continuous run in {sum(a[k] == v for k, v in e.items())} of {len(e)} state files: {g}")
        run(E0, td / "f", "--prec", 512, "--steps", 200, "--save-steps", "100..200", "--init-file", INIT); run(E0, td / "g", "--prec", 512, "--steps", 100, "--save-steps", "100..200", "--init-file", td / "f" / "states" / "state_tau_000100.tri2")
        f, h = sh(td / "f"), sh(td / "g"); g = f == h and len(f) == 101; ok &= g; say(f"   system 0, the same test: {g} ({len(f)} files)")
        # 5
        q = [run(ER, td / "h", "--steps", 1, "--init-file", INIT)] + [run(x, td / "h", "--steps", 1, *o) for x in (E0, ER) for o in (("--kappa", "1/2"), ("--antisym",), ("--complex",), ("--seed-all-every-step", "1/100"))]
        g = all(x.returncode != 0 for x in q) and "not 1" in q[0].stderr; ok &= g; say(f"5. stops when the plates are not 1, and on every option that changes the rule ({len(q)} trials): {g}")
        # 6
        T = np.array([((7 * n * n + 3 * n) % 5) - 2 for n in range(64)], dtype=object).reshape(4, 4, 4)
        (td / "i.tri2").write_text(f"# TRI_BIGEXP_STATE_V1\nN 4\nPREC_BITS 4096\nTAU 0\nE_DEC 0\nNZ {int((T != 0).sum())}\nFORMAT BIGEXP_HEX\n" + "".join(f"{i} {j} {k} {'-' if T[i,j,k] < 0 else ''}0.{'8@0 1' if abs(T[i,j,k]) == 1 else '8@0 2'}\n" for i in range(4) for j in range(4) for k in range(4) if T[i, j, k]))
        r = run(E0, td / "j", "--prec", 4096, "--steps", 5, "--save-steps", "0..5", "--init-file", td / "i.tri2"); assert r.returncode == 0, r.stderr
        mp.mp.prec = 8192; g = True
        for t in range(6):
            s_ = io.load_bigexp_state_mpmath(str(td / "j" / "states" / f"state_tau_{t:06d}.tri2"), prec_bits=8192); mp.mp.prec = 8192
            for (i, j, k) in np.ndindex(4, 4, 4):
                m = s_["entries"].get((i, j, k)); v = mp.ldexp(m[0], m[1] + s_["E"]) if m else mp.mpf(0); g &= v == mp.mpf(int(T[i, j, k]))
            T = tri(T)
        ok &= g; say(f"6. system 0 equals the exact integers, N = 4, steps 0..5: {g}")
    say(f"ALL: {ok}")
    (HERE / "runs").mkdir(exist_ok=True); (HERE / "runs" / "check_engines_20261222.txt").write_text("\n".join(TXT) + "\n", encoding="utf-8")


main()
