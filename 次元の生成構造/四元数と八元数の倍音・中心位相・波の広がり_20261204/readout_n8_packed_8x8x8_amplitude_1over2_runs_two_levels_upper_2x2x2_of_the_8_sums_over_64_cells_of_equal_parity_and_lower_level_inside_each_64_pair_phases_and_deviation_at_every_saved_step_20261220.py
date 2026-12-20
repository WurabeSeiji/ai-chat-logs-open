#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""読出し：ギチギチ 8×8×8（振幅 1/2）の走行を 2 つの段に分けて読む。上の段 = 偶数番・奇数番で分けた 8 組それぞれの 64 マスの和を並べた 2×2×2、
下の段 = 各組の 64 マスの中。どちらの段も 2×2×2 と同じ読み方（対 (a, b) を a + i b と読む位相）で読み、各保存歩でずれがどちらの段にあるかを出す。2026-12-20

問い（木原さん、12/20 夜）：2×2×2 の 0〜7 の波のうち 0 はどこに記憶されているか。塊の中か、ほかの 2×2×2 との関係の中か。
  私の読み「0 は塊の中では回せず、上の段の波として動く」を、保存済みの走行で試す。
私が置いた定義（木原さんに申告して了解を得たもの）:
  組 p = (i mod 2, j mod 2, k mod 2) の 8 通り。種なしではこの 64 マスが全部同じ値。
  上の段のマスの値 V_p = 組 p の 64 マスの和（割り算なし）。
  位相 θ(a, b) = atan2(b, a)。上の段は 8 個の V_p の向きつき 56 対、下の段は各組の中の 64×63 対を 8 組ぶん（32,256 対）。
  ずれ δ = θ − 45°×m（m は最も近い奇数）。双対な読み方は全体を 45° 引くだけなので、ずれは同じ。重みは m（1, 3, 5, 7）ごとの対の数。
  ずれの 2 乗和の分け方: 組の平均 μ_p = V_p / 64、下の段の分 = Σ_c (v_c − μ_p)²、上の段の分 = 64 Σ_p (|μ_p| − 8 組の |μ| の平均)²。
読出しの中だけの割り算（申告）: 物差しのマス (7,7,7) の大きさで全マスを割る（v_c = x_c / |x_(7,7,7)|、符号は残す）。μ を出す 64 と 8。走行には入れていない。
  位相と重みは 1024 ビットの値を倍精度に直してから数える（ずれは 1e-3 程度で、倍精度で足りる）。乱数は使わない。添字方向のフーリエ変換は使わない。
走行: 12/20 の振幅 1/2 の走行（種なしの基準、同じ種 = 3 つの隣を 17/16 倍、違う種 = 17/16, 33/32, 65/64 倍）。保存歩は 20 の倍数とその次の歩。
テスト（test）: 基準走行で上の段が配列 1 の符号の並びで大きさが全部同じ、上下の段のずれが 0。同じ種の τ = 0 で V_p が式どおり（3 つの組だけ 64 + 1/16 倍 ÷ 64）。
出力: results/<このファイル名>_test.txt、_reference.tsv、_equal_eps.tsv、_different_eps.tsv、.txt（抜き出した歩の表と実行記録）
使い方: python3 このファイル test / python3 このファイル run
"""
import hashlib, importlib.util, itertools, math, pathlib, sys, time
import numpy as np
sys.set_int_max_str_digits(0)
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
_spec = importlib.util.spec_from_file_location("readout_1218", HERE / "readout_n8_packed_8x8x8_cell_000_times_1_plus_eps_displacement_of_every_cell_from_the_reference_run_at_every_step_and_frames_for_the_viewer_20261218.py")
Q = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(Q)
ROOT = Q.RUNS_DIR / "n8_all_64_positions_filled_every_cell_times_1over2_or_1over16_reference_and_three_neighbours_of_cell_000_times_1_plus_eps_long_run_to_40000_steps_20261220" / "amplitude_1over2"
RUNS = {"reference": "reference_no_change", "equal_eps": "equal_eps_1over16_on_i_j_k", "different_eps": "different_eps_i_1over16__j_1over32__k_1over64"}
OUT = HERE / "results" / pathlib.Path(__file__).stem
CLASSES = list(itertools.product(range(2), repeat=3))
CELLS = {p: [c for c in itertools.product(range(8), repeat=3) if tuple(q % 2 for q in c) == p] for p in CLASSES}
ARRAY1 = dict(zip(CLASSES, (1, 1, 1, -1, -1, -1, 1, -1)))


def values(path):
    """v_c = x_c / |x_物差し|（符号は残す）を倍精度で返す。"""
    r, _, (mr, _) = Q.load(path)
    s = 1.0 if mr > 0 else -1.0
    return {c: s * float(v) for c, v in r.items()}


def pair_stats(x):
    """1 次元の値の列 x の向きつき対（自分自身を除く）の位相を読み、m ごとの数と、ずれの最大・2 乗平均の平方根（度）を返す。"""
    a = np.repeat(x, len(x)); b = np.tile(x, len(x)); keep = np.repeat(np.arange(len(x)), len(x)) != np.tile(np.arange(len(x)), len(x))
    th = np.degrees(np.arctan2(b[keep], a[keep])) % 360.0
    m = (2 * np.floor(th / 90.0) + 1).astype(int)
    d = th - 45.0 * m
    return np.bincount(m, minlength=8)[[1, 3, 5, 7]], d


def read(path):
    v = values(path)
    V = {p: math.fsum(v[c] for c in CELLS[p]) for p in CLASSES}
    w_up, d_up = pair_stats(np.array([V[p] for p in CLASSES]))
    w_lo = np.zeros(4, dtype=int); d_lo = []
    for p in CLASSES:
        w, d = pair_stats(np.array([v[c] for c in CELLS[p]])); w_lo += w; d_lo.append(d)
    d_lo = np.concatenate(d_lo)
    mu = {p: V[p] / 64 for p in CLASSES}; mbar = math.fsum(abs(mu[p]) for p in CLASSES) / 8
    within = math.fsum((v[c] - mu[p]) ** 2 for p in CLASSES for c in CELLS[p])
    between = 64 * math.fsum((abs(mu[p]) - mbar) ** 2 for p in CLASSES)
    return dict(V=V, w_up=w_up, up_max=float(np.abs(d_up).max()), up_rms=float(np.sqrt((d_up ** 2).mean())),
                w_lo=w_lo, lo_max=float(np.abs(d_lo).max()), lo_rms=float(np.sqrt((d_lo ** 2).mean())), within=within, between=between)


def taus(run):
    return sorted(int(f.stem.split("_")[-1]) for f in (ROOT / RUNS[run] / "states").glob("state_tau_*.tri2"))


def path(run, tau):
    return ROOT / RUNS[run] / "states" / f"state_tau_{tau:06d}.tri2"


def test():
    txt = []; ok = True
    for tau in (0, 1, 2000, 4000):
        r = read(path("reference", tau))
        mag = [abs(x) for x in r["V"].values()]
        t = (max(mag) == min(mag) == 64.0) and r["up_max"] == 0 and r["lo_max"] == 0 and r["within"] == 0 and r["between"] == 0
        if tau == 0:
            t = t and all((r["V"][p] > 0) == (ARRAY1[p] > 0) for p in CLASSES)
        txt.append(f"test 1 (reference, tau = {tau}): |V_p| all 64, deviations 0 in both levels{', signs of V_p = array 1' if tau == 0 else ''}: {t}   weights upper {r['w_up'].tolist()} lower {r['w_lo'].tolist()}"); ok &= t
    r = read(path("equal_eps", 0))
    want = {p: ARRAY1[p] * (64 + (1 / 16 if sum(p) == 1 else 0)) for p in CLASSES}
    worst = max(abs(r["V"][p] - want[p]) for p in CLASSES)
    t = worst < 1e-12; ok &= t
    txt.append(f"test 2 (equal seed, tau = 0): V_p = sign * (64 + 1/16 for the three classes with one odd index): max difference {worst:.3e}: {t}")
    txt.append(f"   at tau = 0: upper deviation max {r['up_max']:.6f} deg, lower deviation max {r['lo_max']:.6f} deg, within {r['within']:.6e}, between {r['between']:.6e}")
    txt.append("all tests passed: " + str(ok))
    pathlib.Path(str(OUT) + "_test.txt").write_text("\n".join(txt) + "\n"); print("\n".join(txt)); return ok


def run():
    t0 = time.time(); txt = []
    head = ["tau"] + [f"V_{''.join(map(str, p))}" for p in CLASSES] + [f"w_up_{m}" for m in (1, 3, 5, 7)] + ["up_dev_max_deg", "up_dev_rms_deg"] + [f"w_lo_{m}" for m in (1, 3, 5, 7)] + ["lo_dev_max_deg", "lo_dev_rms_deg", "sq_within_lower", "sq_between_upper"]
    for run_name in RUNS:
        ts = taus(run_name); rows = []
        for tau in ts:
            r = read(path(run_name, tau))
            rows.append([tau] + [r["V"][p] for p in CLASSES] + r["w_up"].tolist() + [r["up_max"], r["up_rms"]] + r["w_lo"].tolist() + [r["lo_max"], r["lo_rms"], r["within"], r["between"]])
        with open(str(OUT) + f"_{run_name}.tsv", "w") as f:
            f.write("\t".join(head) + "\n")
            for row in rows:
                f.write("\t".join(str(x) if isinstance(x, int) else f"{x:.12e}" for x in row) + "\n")
        txt += [f"== {run_name} ({len(ts)} saved steps, tau = {ts[0]} .. {ts[-1]})",
                "    tau | upper: weights m=1,3,5,7   dev max(deg)   dev rms(deg) | lower: weights m=1,3,5,7        dev max(deg)   dev rms(deg) | sq within (lower)  sq between (upper)"]
        last_small = max((row[0] for row in rows if row[-2] < 1.0), default=ts[-1])
        pick = sorted(set([0, 1, 2, 20, 100, 400, 1000, 2000, 3000, 3600, 3800, 3840, 3860, 4000, 6000, 8000, 8240, 8260, 9000, 20000, 40000, last_small]) & set(ts))
        for row in rows:
            if row[0] in pick:
                txt.append(f"  {row[0]:5d} | {str(row[9:13]):24s} {row[13]:12.6f} {row[14]:14.6f} | {str(row[15:19]):30s} {row[19]:12.6f} {row[20]:14.6f} | {row[21]:16.6e} {row[22]:18.6e}")
        txt.append(f"   last saved step with sq within (lower) < 1: tau = {last_small}")
        txt.append("")
        print(run_name, "done", f"{time.time() - t0:.0f} s", flush=True)
    txt += ["program sha256: " + hashlib.sha256(pathlib.Path(__file__).read_bytes()).hexdigest(), time.strftime("run at %Y-%m-%d %H:%M:%S") + f", {time.time() - t0:.0f} s"]
    pathlib.Path(str(OUT) + ".txt").write_text("\n".join(txt) + "\n"); print("\n".join(txt))


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else ""
    if mode == "test":
        sys.exit(0 if test() else 1)
    elif mode == "run":
        if not test():
            sys.exit("test failed; run not started")
        run()
    else:
        sys.exit("usage: python3 this_file test | run")
