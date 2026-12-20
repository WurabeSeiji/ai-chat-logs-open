#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""読出し：ギチギチ 8×8×8（振幅 1/2、4 万歩）の保存済みの状態から、ベース波の中心位相と倍音の次数を読み、保存した全ての歩で追う。2026-12-20

木原さんの読み（12/20）：空間方向の位置は、ベース波が読めるなら、その中心位相。広がりは倍音の次数。
定式化（1 つの状態の中の量だけで書く。歩数は式に入れない。τ は表の行の名前としてだけ使う）:
  状態の値 r_c = x_c / x_r（物差しのマス (7,7,7) との比、1024 ビット。12/18 の読出しの load() と同じ）。
  添字 d（i, j, k のどれか）を 1 周期（8 マスで 360°）として、その方向の波の成分を
     c_n = Σ_c r_c · s(c) · exp(−2πi n c_d / 8)、n = 0〜7
  と置く。s(c) はほかの 2 本の添字についての重みで、4 通りの「区画」を読む：ほかの 2 本とも一様（++）、片方だけ 1 マスごとに符号を反転（+−、−+）、両方反転（−−）。
  （種なしの状態が持つのは波数 0 と 4 だけなので、ほかの 2 本については 0 と 4 の区画だけを見る。）
  n = 1 がベース波、n = 2, 3, 4 が倍音。実数の状態なので c_(8−n) は c_n の複素共役。
  各成分の位相を θ_n = arg c_n とする。1 か所に立つ波なら θ_n = θ_0' − n·φ₀ の形にそろうので、中心位相を隣り合う成分の位相差から読む：
     φ₀(1,2) = −(θ_2 − θ_1)、φ₀(2,3) = −(θ_3 − θ_2)、φ₀(3,4) = −(θ_4 − θ_3)   （度、0〜360）
  3 つが一致すれば、次数 4 までの倍音が 1 つの中心位相にそろっている。大きさ |c_1|〜|c_4| が、どの次数まであるかを示す。
  ベース波が無い（|c_1| = 0）ときは中心位相は読めない。
  割り算（物差しのマスとの比）・フーリエ和・角度はこの読出しの中だけ。乱数は使わない。和は 1024 ビットで取り、位相と大きさを倍精度で出す。
使い方:
  python3 このファイル test   (1) 種なしの基準走行：全ての歩でベース波と 2・3 次が 0 であること（1024 ビットの丸めの範囲、1e-200 未満）。
                              (2) 種ありの τ = 0：式から作った値（i 方向・区画 ++ で c_n = 1/8 − (1/16) e^(−iπn/4) に物差しの符号を掛けたもの、ほか）と一致すること。
                              (3) 1 マスだけに値がある配列をこの読出しに掛けると、3 つの φ₀ がそのマスの添字 × 45° になること（読出し自身の確認）。
                              出力: results/<このファイル名>_test.txt
  python3 このファイル run    種ありの 2 本を全ての保存済みの歩で読む。出力: results/<このファイル名>_equal_eps.tsv、_different_eps.tsv、.txt
"""
import importlib.util, itertools, pathlib, sys, time
from fractions import Fraction
import mpmath
sys.set_int_max_str_digits(0)
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
_spec = importlib.util.spec_from_file_location("readout_1218", HERE / "readout_n8_packed_8x8x8_cell_000_times_1_plus_eps_displacement_of_every_cell_from_the_reference_run_at_every_step_and_frames_for_the_viewer_20261218.py")
Q = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(Q)
ROOT = Q.RUNS_DIR / "n8_all_64_positions_filled_every_cell_times_1over2_or_1over16_reference_and_three_neighbours_of_cell_000_times_1_plus_eps_long_run_to_40000_steps_20261220" / "amplitude_1over2"
REF = "reference_no_change"
SEEDED = {"equal_eps_1over16_on_i_j_k": ("equal_eps", {(1, 0, 0): Fraction(1, 16), (0, 1, 0): Fraction(1, 16), (0, 0, 1): Fraction(1, 16)}),
          "different_eps_i_1over16__j_1over32__k_1over64": ("different_eps", {(1, 0, 0): Fraction(1, 16), (0, 1, 0): Fraction(1, 32), (0, 0, 1): Fraction(1, 64)})}
ARRAY1 = (1, 1, 1, -1, -1, -1, 1, -1)
N = 8
CELLS = list(itertools.product(range(N), repeat=3))
SECTORS = {"++": (0, 0), "+-": (0, 1), "-+": (1, 0), "--": (1, 1)}
OUT = HERE / "results" / pathlib.Path(__file__).stem
W = [mpmath.expjpi(mpmath.mpf(-q) / 4) for q in range(8)]      # exp(−2πi q/8)


def ratios(name, tau):
    r, _, _ = Q.load(ROOT / name / "states" / f"state_tau_{tau:06d}.tri2")
    assert len(r) == N ** 3
    return r


def components(r):
    """c[d][sector][n]（n = 0..7）を 1024 ビットで返す。d = 0,1,2 が添字 i, j, k。"""
    out = {}
    for d in range(3):
        o = [q for q in range(3) if q != d]
        for sname, (pa, pb) in SECTORS.items():
            line = [mpmath.mpf(0)] * N
            for c in CELLS:
                sgn = (-1) ** (pa * c[o[0]] + pb * c[o[1]])
                line[c[d]] += sgn * r[c]
            out[(d, sname)] = [sum(line[x] * W[(n * x) % 8] for x in range(N)) for n in range(N)]
    return out


def read(cn):
    """1 つの方向・区画の c_n から、|c_1..4| と φ₀(1,2), φ₀(2,3), φ₀(3,4)（度）を返す。大きさが 0 の成分を含む位相差は None。"""
    mag = [float(abs(cn[n])) for n in range(5)]
    th = [float(mpmath.arg(cn[n])) * 180 / float(mpmath.pi) if abs(cn[n]) > 0 else None for n in range(5)]
    tiny = max(mag) * 1e-140
    phi = [(-(th[n + 1] - th[n])) % 360 if mag[n] > tiny and mag[n + 1] > tiny else None for n in (1, 2, 3)]
    return mag, th, phi


def fmt(v, f="{:.6f}"):
    return "-" if v is None else f.format(v)


def test():
    t0 = time.time()
    txt = ["TEST 1: reference run without seed, all saved steps: base wave and harmonics 2, 3 must be absent in every direction and sector"]
    taus = sorted(int(p.stem.split("_")[-1]) for p in (ROOT / REF / "states").glob("state_tau_*.tri2"))
    worst, carrier = mpmath.mpf(0), set()
    for tau in taus:
        comp = components(ratios(REF, tau))
        for key, cn in comp.items():
            worst = max(worst, max(abs(cn[n]) for n in (1, 2, 3, 5, 6, 7)))
            for n in (0, 4):
                if abs(cn[n]) > 0:
                    carrier.add(("ijk"[key[0]], key[1], n, mpmath.nstr(abs(cn[n]), 6)))
    txt += [f"   steps: {len(taus)}   largest |c_n| for n = 1, 2, 3, 5, 6, 7 over all steps, directions and sectors: {mpmath.nstr(worst, 5)}",
            "   nonzero components at n = 0 and 4 (direction, sector, n, |c_n|): " + "; ".join(map(str, sorted(carrier))), ""]
    ok1 = worst < mpmath.mpf(10) ** -200      # 1 の 8 乗根を 1024 ビットで持つので、和の残りは 1e-307 程度になる
    txt.append("TEST 2: seeded runs at tau = 0 against the components computed from the formula of the initial value")
    ok2 = True
    for name, (short, eps) in SEEDED.items():
        val = lambda c: Fraction(ARRAY1[4 * (c[0] % 2) + 2 * (c[1] % 2) + (c[2] % 2)]) * (1 + eps.get(c, 0))
        exp = {c: mpmath.mpf(val(c).numerator) / val(c).denominator / (mpmath.mpf(val(Q.RULER).numerator) / val(Q.RULER).denominator) for c in CELLS}
        a, b = components(ratios(name, 0)), components(exp)
        diff = max(abs(a[k][n] - b[k][n]) for k in a for n in range(N))
        ok2 = ok2 and diff < mpmath.mpf(10) ** -200
        e = eps[(1, 0, 0)], eps[(0, 1, 0)], eps[(0, 0, 1)]
        # i 方向・区画 ++：i = 0 の面に (0,1,0) と (0,0,1) の種（配列 1 の値 +1, +1）、i = 1 の面に (1,0,0) の種（値 −1）。物差しのマスの値は −1。
        hand = [(-(e[1] + e[2]) + e[0] * W[n % 8]) for n in (1, 2, 3)]
        dh = max(abs(a[(0, "++")][n] - mpmath.mpc(hand[n - 1])) for n in (1, 2, 3))
        ok2 = ok2 and dh < mpmath.mpf(10) ** -200
        mag, th, phi = read(a[(0, "++")])
        txt += [f"   {name}: largest |c_n (file) - c_n (formula)| over all directions, sectors, n: {mpmath.nstr(diff, 5)}",
                f"      direction i, sector ++: |c_n (file) - (-(eps_j + eps_k) + eps_i exp(-i pi n / 4))| for n = 1, 2, 3: {mpmath.nstr(dh, 5)}",
                f"      |c_1..4| = {', '.join(fmt(v, '{:.6g}') for v in mag[1:])}   phi0(1,2), phi0(2,3), phi0(3,4) = {', '.join(fmt(v, '{:.4f}') for v in phi)} degrees"]
    txt += ["", "TEST 3: an array with a value in one cell only, read with this readout: the three phi0 must equal 45 degrees times the index of the cell"]
    ok3 = True
    for cell in ((0, 0, 0), (3, 0, 0), (1, 5, 6), (7, 2, 4)):
        r = {c: mpmath.mpf(1 if c == cell else 0) for c in CELLS}
        comp = components(r); line = []
        for d in range(3):
            mag, th, phi = read(comp[(d, "++")])
            ok3 = ok3 and all(abs(((p - 45 * cell[d] + 180) % 360) - 180) < 1e-9 for p in phi)
            line.append("ijk"[d] + ": " + ", ".join(fmt(v, "{:.3f}") for v in phi))
        txt.append(f"   cell {cell}:  " + "   ".join(line))
    txt += ["", "TEST 1 passed: " + str(bool(ok1)), "TEST 2 passed: " + str(bool(ok2)), "TEST 3 passed: " + str(bool(ok3)), f"elapsed: {time.time() - t0:.0f} s"]
    pathlib.Path(str(OUT) + "_test.txt").write_text("\n".join(txt) + "\n", encoding="utf-8")
    print("\n".join(txt))


def run():
    t0 = time.time()
    keys = [(d, s) for d in range(3) for s in SECTORS]
    head = ["tau"]
    for d, s in keys:
        p = f"{'ijk'[d]}_{s}"
        head += [f"{p}_abs_c{n}" for n in range(5)] + [f"{p}_theta{n}_deg" for n in (1, 2, 3, 4)] + [f"{p}_phi0_12_deg", f"{p}_phi0_23_deg", f"{p}_phi0_34_deg"]
    info = []
    for name, (short, _) in SEEDED.items():
        taus = sorted(int(p.stem.split("_")[-1]) for p in (ROOT / name / "states").glob("state_tau_*.tri2"))
        with open(str(OUT) + "_" + short + ".tsv", "w", encoding="utf-8") as f:
            f.write("\t".join(head) + "\n")
            for tau in taus:
                comp = components(ratios(name, tau)); row = [str(tau)]
                for key in keys:
                    mag, th, phi = read(comp[key])
                    row += [f"{v:.12e}" for v in mag] + [fmt(th[n], "{:.9f}") for n in (1, 2, 3, 4)] + [fmt(v, "{:.9f}") for v in phi]
                f.write("\t".join(row) + "\n")
        info.append(f"{short} = {name}: {len(taus)} steps")
        print(short, "done", f"{time.time() - t0:.0f} s", flush=True)
    pathlib.Path(str(OUT) + ".txt").write_text("\n".join(info + ["columns: " + ", ".join(head[:13]) + ", ... (the same 12 columns for each direction and sector)", f"elapsed: {time.time() - t0:.0f} s"]) + "\n", encoding="utf-8")


if __name__ == "__main__":
    {"test": test, "run": run}[sys.argv[1]]()
