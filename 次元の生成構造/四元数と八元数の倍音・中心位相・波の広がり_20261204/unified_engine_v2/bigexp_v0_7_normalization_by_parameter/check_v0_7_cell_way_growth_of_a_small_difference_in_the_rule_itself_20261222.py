#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""検証の続き：cell（マスごと）で、エンジンと独立な計算の差が 1.6 ビット/歩より速く育つ理由。2026-12-22
独立な計算（2048 ビット）だけで、初期値を 1 マスだけ 2^-576 倍ずらした 2 本を走らせ、差の育ち方を、エンジンとの差の育ち方と並べる。
5 つの規則の育ち方も書く。
結果：cell では 18 歩ごろから全部のマスの値が 0 へ落ちる（三角形が打ち消し合う）。打ち消し合いで上の桁が消えるので、エンジンの丸めの影響が、初期値の差より速く育つ。
2 つ目の確かめ：エンジンの桁を 512, 1024, 1536 ビットに増やす（独立な計算は 4096 ビット）。エンジンが正しければ、差は増やした桁の分だけ小さくなる。
出力: runs/check_engine_v0_7_cell_growth_20261222.txt
"""
import pathlib, tempfile
import mpmath as mp

HERE = pathlib.Path(__file__).resolve().parent
src = (HERE / "check_v0_7_all_five_ways_against_independent_calculations_threads_resume_and_v0_5_20261222.py").read_text(encoding="utf-8").rsplit("\nmain()", 1)[0]
G = {"__name__": "x", "__file__": str(HERE / "x.py")}; exec(compile(src, "x", "exec"), G)
out = []
with tempfile.TemporaryDirectory() as td:
    td = pathlib.Path(td); G["write"](td / "i", G["packed"](8))
    for m in G["MODES"]:
        G["run"](td / m, m, 20, td / "i", "0..20"); T, _ = G["load"](td / "i"); D = T.copy(); D[3, 4, 5] *= 1 + mp.mpf(2) ** -576; e, g = [], []
        f = lambda X: X / max(abs(x) for x in X.ravel()); d = lambda X, Y: G["bits"](max(abs(x - y) for x, y in zip(f(X).ravel(), f(Y).ravel())))
        for t in range(21):
            A, _ = G["load"](td / m / "states" / f"state_tau_{t:06d}.tri2"); e.append(d(A, T)); g.append(d(D, T)); T, D = G["step"](T, m), G["step"](D, m)
        k = range(0, 21, 4); out.append(f"{m:8s} engine against independent: " + " ".join(f"{e[t]:.1f}" for t in k) + "\n         two starts 2^-576 apart:     " + " ".join(f"{g[t]:.1f}" for t in k) + f"\n         bits per step, steps 8..20: {(e[20]-e[8])/12:.2f} and {(g[20]-g[8])/12:.2f}"); print(out[-1], flush=True)
    import subprocess
    G["mp"].mp.prec = 4096; G["PREC"] = 4096; T, _ = G["load"](td / "i"); H = [T]
    for t in range(22):
        H.append(G["step"](H[-1], "cell"))
    for b in (512, 1024, 1536):
        r = subprocess.run([str(G["EXE"]), "--out-dir", str(td / f"p{b}"), "--prec", str(b), "--steps", "22", "--init-file", str(td / "i"), "--save-steps", "0..22", "--normalize", "cell"], capture_output=True, text=True); assert r.returncode == 0, r.stderr
        L = []
        for t in (4, 12, 16, 18, 20, 22):
            A, _ = G["load"](td / f"p{b}" / "states" / f"state_tau_{t:06d}.tri2"); G["mp"].mp.prec = 4096
            L.append(f"{t}: 2^{G['bits'](max(abs(x - y) for x, y in zip(A.ravel(), H[t].ravel())) / max(abs(x) for x in H[t].ravel())):.1f}")
        out.append(f"cell, engine {b} bit, relative difference from the independent calculation at 4096 bit: " + ", ".join(L)); print(out[-1], flush=True)
    out.append("cell, largest |T| of the independent calculation: " + ", ".join(f"{t}: {mp.nstr(max(abs(x) for x in H[t].ravel()), 3)}" for t in (4, 12, 16, 18, 20, 22))); print(out[-1])
(HERE / "runs" / "check_engine_v0_7_cell_growth_20261222.txt").write_text("log2 of the largest difference (largest cell = 1) at steps 0,4,8,12,16,20; N = 8 packed state with seeds\n" + "\n".join(out) + "\n", encoding="utf-8")
