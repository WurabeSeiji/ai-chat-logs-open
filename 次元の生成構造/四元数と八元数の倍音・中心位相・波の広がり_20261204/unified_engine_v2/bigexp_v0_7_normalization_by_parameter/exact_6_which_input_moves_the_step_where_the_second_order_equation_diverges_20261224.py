#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""2 次の式が発散する歩は、どの入力で変わるか。exact_3 と同じ式を、入力だけを 1 つずつ入れ替えて進める。2026-12-24
理由: 2^-10 の発散は、予備の計算（倍精度）では 5,207 歩、exact_3 では 3,360 歩だった。二つの計算は、位相 φ_n の読み方と、最初の乱れ x_0 の取り方が違う。
入力:
  位相  exact = exact_2 が読んだ φ_n      preliminary = 予備の計算が読んだ φ_n（runs/analysis_one_pair_second_order_every_step_20261224/phases_of_the_runs.tsv、15 桁）
  x_0   fixed = 付け替えを決めた後の x_0（exact_2 の x0.txt）      raw = 初期値の状態そのものから P(φ_0) を引いたもの      scaled = fixed を (1 + 2^-20) 倍したもの
  向き  exact = E_red（付け替えの向きを含まない代表）      preliminary = 予備の計算の 104 の向き E'（coefficients.npz、倍精度）。x = E'(φ) K(φ) c、K = (F_red E')^-1。F_red で読めば同じ c になり、違うのは付け替えの向きの成分だけ（確かめる: largest_part…）
比べる量: 残りの大きさ（exact_3 の second と同じ）。大きさが 10 を超えたら発散として止める。
確かめ: exact・fixed・exact の組は exact_3 の second と同じ値にならなければならない（毎歩、12 桁）。
引数: 乱れ B 位相 x_0 向き      出力: runs/exact_one_pair_20261224/inputs_<乱れ>_B<B>_phases_<位相>_x0_<x_0>_directions_<向き>/ の steps.tsv, summary.json
"""
import hashlib, importlib, json, pathlib, sys, time
import numpy as np
E3 = importlib.import_module("exact_3_second_order_equation_every_step_against_the_runs_multiprecision_20261224"); E2 = importlib.import_module("exact_2_read_the_phase_and_the_changes_of_form_from_every_state_multiprecision_20261224"); X = E3.X; NP, N, H = X.NP, X.N, X.H; PRE = H / "runs/analysis_one_pair_second_order_every_step_20261224/phases_of_the_runs.tsv"


def main(nm, B, ph, st, di):
    t0 = time.time(); L = X.Lib(B); own, _, x0, _ = E3.load(nm, B, ""); pre = [L.fix(l.split("\t")[2]) for l in PRE.read_text().splitlines()[1:] if l.startswith(f"-{nm[2:]}\t")]; phi = {"exact": own, "preliminary": pre}[ph]; k = min(len(own), len(pre)); gap = max(abs((4 * (a - b) + L.pi2 // 2) % L.pi2 - L.pi2 // 2) for a, b in zip(own[:k], pre[:k]))
    T, e = E2.Reader(L, E2.RUN / f"none__{nm}")(0); raw = ((T << e if e >= 0 else T >> -e) - L.pair(L.trig(L.phi0))).ravel(); x0 = {"fixed": x0, "raw": raw, "scaled": x0 + (x0 >> 20)}[st]; far = L.fl(abs(raw - E3.load(nm, B, "")[2]).max())
    d = E3.OUT / f"inputs_{nm}_B{B}_phases_{ph}_x0_{st}_directions_{di}"; d.mkdir(exist_ok=True); stop = "reached the last step"; old = [l.split("\t")[2] for l in (E3.OUT / f"second_order_{nm}_phases_{nm}_B{B}/steps.tsv").read_text().splitlines()[1:]]
    CO = PRE.parent / "coefficients.npz"; z = np.load(CO) if di == "preliminary" else None; TEN = z["T"][:, :L.M] if z is not None else None; KS = np.arange(TEN.shape[2]) - TEN.shape[2] // 2 if z is not None else None; part = 0.; fa = lambda v: np.array([L.fl(q) for q in v]); fx = lambda v: np.array([L.fix(q) for q in v], object)

    def direct(c, f, t):
        """c から x。向きの選び方は di"""
        nonlocal part
        x = L.from_c(c, t)[0]
        if di == "exact": return x
        E = TEN @ np.exp(1j * L.fl(f % L.pi2) * KS); a, b = L.at(L.F, t); F = np.zeros((L.M, X.D), complex); F[L.F["r"], L.F["c"]] = fa(a) + 1j * fa(b); y = (E @ np.linalg.solve(F @ E, fa(c[0]) + 1j * fa(c[1]))).real; part = max(part, float(np.linalg.norm(y - fa(x)) / np.linalg.norm(fa(x)))); return fx(y)
    with open(d / "steps.tsv", "w") as out:
        out.write("tau\tsecond\n"); c = None
        for n in range(len(phi)):
            t, t3 = L.trig(phi[n]), L.trig(3 * phi[n]); c = L.read_c(x0, t) if n == 0 else c; x = direct(c, phi[n], t); size = f"{L.rest_solver(t)(x):.12g}"; out.write(f"{n}\t{size}\n")
            if (ph, st, di) == ("exact", "fixed", "exact"): assert size == old[n], n
            if float(size) > E3.LIMIT: stop = f"diverged at step {n}"; break
            if n < len(phi) - 1: k_ = L.read_c(L.post(L.quad((x0 if n == 0 else x).reshape(NP, N, N), L.pair(t)), t).ravel(), t3); c = c[0] * L.lam + k_[0], c[1] * L.lam + k_[1]
            if n % 200 == 0: out.flush(); print(n, size, f"{time.time() - t0:.0f} s", flush=True)
    s = dict(run=nm, B=B, phases=ph, x0=st, directions=di, largest_part_along_changes_of_basis_in_the_directions=part, steps=n, stop=stop, largest_difference_of_4phi_between_the_two_readings=L.fl(gap), largest_difference_of_x0_raw_and_fixed=far, sec=round(time.time() - t0), sha256={q.name: hashlib.sha256(q.read_bytes()).hexdigest() for q in (pathlib.Path(__file__).resolve(), pathlib.Path(E3.__file__), pathlib.Path(E2.__file__), pathlib.Path(X.__file__), X.BASIS, PRE) + ((CO,) if di == 'preliminary' else ())}); (d / "summary.json").write_text(json.dumps(s, indent=1) + "\n"); print(json.dumps(s))


if __name__ == "__main__": main(sys.argv[1], int(sys.argv[2]), sys.argv[3], sys.argv[4], sys.argv[5])
