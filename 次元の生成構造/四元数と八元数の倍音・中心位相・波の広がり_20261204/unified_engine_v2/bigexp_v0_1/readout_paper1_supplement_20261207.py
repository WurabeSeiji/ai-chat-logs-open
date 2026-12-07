#!/usr/bin/env python3
"""
第 1 論文の追加の読出し（2026-12-07）。

走行系（エンジン tri_bigexp_mp_engine、背景と初期値の関数、状態の書き出しと読み込み）は使うだけで、1 行も変えない。
このプログラムは、保存済みの状態ファイルと測定スクリプトの出力を読んで、図に要る量を計算し、
runs/paper1_readouts_v1/ に保存する。図化プログラム plot_paper1_figures_20261207.py はこの出力だけから描く。

読出しの一覧（サブコマンド）
  init_layout    τ = 0 の状態で、追加した状態と背景が外側の位置 (A, B, C) のどこにあるか（図 2-1）
                 入力：runs/paper1_s3_precision_v2 の系列 1A（4 段階、ε = 0.16、512 ビット）と系列 1C の基準条件の τ = 0 の状態
  bg_generation  背景を作った走行（O8⊗O8 ＋ 種 (0,1,0) = 1/10000、500 歩、256 / 512 ビット）を、同じ引数のまま
                 毎歩保存で走らせ直し、内側の 3 つの対 {2,3}, {4,5}, {6,7} のエネルギーを毎歩、高精度で読む（図 2-2）
                 走らせ直した結果は、元の走行（runs/n64_control_bigexp_500）と trajectory.tsv と保存済みの状態の sha256 で照合する
  orbit_spread   系列 1C の 13 条件で、背景に対して読んだ量の軌道が何本の独立な方向に広がるか（図 5-1）
                 入力：runs/paper1_s3_precision_v2/summary.json と位置ごとの読出し（.npz）
  imag_direction 12/6 の走行 runs/h4_asym_imag_v1（虚部を B = 1 の内側、B = 4 の外向き、傾いた H4' に入れた 4 例）を、
                 第 1 論文と同じ読み方で読む（図 6-5）
  large_n        大きさ N = 64, 128, 256, 512 の保存済みの走行で、成分の数・優勢な成分の数・1 歩の時間を読む（図 9-2）

使い方
  /usr/bin/python3 readout_paper1_supplement_20261207.py all
  /usr/bin/python3 readout_paper1_supplement_20261207.py bg_generation orbit_spread
出力の一覧と各ファイルの sha256、入力の sha256、実行環境は runs/paper1_readouts_v1/manifest_<サブコマンド>.json に書く。

割り算を使う箇所（申告）
  - bg_generation：対のエネルギーを全体のエネルギーで割った割合 f_k を使う（状態は規格化されていないため）。差 f_p − f_q はその割合どうしの差。
  - large_n：1 歩の時間 = 走行時間 ÷ 歩数。
  - それ以外は、引き算・複素共役との積・偏角・二乗和の平方根・特異値分解だけ。
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import platform
import shutil
import subprocess
import sys
import time

import mpmath
import numpy as np

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, SCRIPT_DIR)

import run_paper1_s3_localization_precision_20261207 as RUN  # 走行系と読出し関数（変更しない）
from run_and_analyze_h4_asym_imag import build_outer_subset_probe
from run_and_analyze_n64_stage2_3_probes import extract_H_and_M8, ENGINE, H_SRC

RUNS = os.path.join(SCRIPT_DIR, "runs")
P1 = os.path.join(RUNS, "paper1_s3_precision_v2")
P1_V1 = os.path.join(RUNS, "paper1_s3_precision_v1")  # 再現テスト済みの出力（状態ファイルの比較に使う）
OUT = os.path.join(RUNS, "paper1_readouts_v1")
O8 = RUN.O8


# ---- 共通 -------------------------------------------------------------------------------
def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def write_manifest(name: str, inputs: list, outputs: list, extra: dict) -> None:
    man = {
        "readout": name,
        "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "program": {os.path.basename(__file__): sha256_file(__file__),
                    os.path.basename(RUN.__file__): sha256_file(RUN.__file__)},
        "engine_sha256": sha256_file(ENGINE),
        "env": {"platform": platform.platform(), "python": platform.python_version(),
                "numpy": np.__version__, "mpmath": mpmath.__version__},
        "inputs": {os.path.relpath(p, SCRIPT_DIR): sha256_file(p) for p in inputs},
        "outputs": {os.path.relpath(p, SCRIPT_DIR): sha256_file(p) for p in outputs},
    }
    man.update(extra)
    with open(os.path.join(OUT, f"manifest_{name}.json"), "w", encoding="utf-8") as f:
        json.dump(man, f, indent=2, ensure_ascii=False)


def references():
    """測定スクリプトの系列 1C と同じ参照を作る（RUN.run_series_1C の slice_refs の作り方と同じ行）。"""
    h_unit, m8_unit, active_ac, probe_b = extract_H_and_M8(H_SRC)
    slice_refs = {}
    for B_idx in range(4):
        triples = [(A, B_idx, C, O8[A][B_idx][C]) for A in range(4) for C in range(4) if O8[A][B_idx][C] != 0]
        d_map = build_outer_subset_probe(triples, m8_unit, active_ac, probe_b)
        arr = np.zeros((64, 64, 64), dtype=np.complex128)
        for (i, j, k), v in d_map.items():
            arr[i, j, k] = float(v)
        arr /= np.linalg.norm(arr)
        slice_refs[B_idx] = arr.ravel()
    aux_refs = RUN.build_aux_refs(m8_unit, active_ac, slice_refs)
    block_refs = RUN.build_block_refs(m8_unit, active_ac)
    return {"m8_unit": m8_unit, "active_ac": active_ac, "probe_b": probe_b,
            "slice_refs": slice_refs, "aux_refs": aux_refs, "block_refs": block_refs}


def center_phase(aux: dict) -> dict:
    """スライス m（B = m、A, C = 0..3）を、同じ歩の一様な背景に対して読む（図化プログラムもこの関数を使う）。
    q_m, qJ_m : スライス m の固定参照と、内側を J で回した参照への射影（測定スクリプトの q_re, q_im, qJ）
    g, gJ     : 一様な背景の同じ 2 つの射影（bg_u, bg_uJ）
    amp_m = sqrt(|q_m|^2 + |qJ_m|^2)、 s_m = q_m conj(g) + qJ_m conj(gJ)、 phase_m = arg s_m（s_m = 0 の歩は値なし）
    """
    q = np.array(aux["q_re"], dtype=float) + 1j * np.array(aux["q_im"], dtype=float)
    qJ_raw = np.array(aux["qJ"], dtype=float)
    qJ = qJ_raw[..., 0] + 1j * qJ_raw[..., 1]
    g_raw = np.array(aux["bg_u"], dtype=float)
    gJ_raw = np.array(aux["bg_uJ"], dtype=float)
    g = g_raw[..., 0] + 1j * g_raw[..., 1]
    gJ = gJ_raw[..., 0] + 1j * gJ_raw[..., 1]
    amp = np.sqrt(np.abs(q) ** 2 + np.abs(qJ) ** 2)
    s = q * np.conj(g)[..., None] + qJ * np.conj(gJ)[..., None]
    ph = np.where(np.abs(s) > 0, np.degrees(np.angle(s)), np.nan)
    return {"amp": amp, "s": s, "phase": ph, "fixed_len": np.sqrt(np.sum(np.abs(q) ** 2, axis=-1))}


def block_quantities(X: np.ndarray, fields: list) -> dict:
    """位置ごとの読出し（extract_block_readout の出力）から、長さと、同じ位置の背景に対して読んだ複素数を作る。"""
    f = {name: X[..., i] for i, name in enumerate(fields)}
    zp, zpJ = f["z_pr_re"] + 1j * f["z_pr_im"], f["zJ_pr_re"] + 1j * f["zJ_pr_im"]
    zb, zbJ = f["z_bg_re"] + 1j * f["z_bg_im"], f["zJ_bg_re"] + 1j * f["zJ_bg_im"]
    amp = np.sqrt(np.abs(zp) ** 2 + np.abs(zpJ) ** 2)
    s = zp * np.conj(zb) + zpJ * np.conj(zbJ)
    return {"amp": amp, "s": s, "pr_e": f["pr_e"], "bg_e": f["bg_e"]}


# ---- init_layout（図 2-1） ------------------------------------------------------------------
def readout_init_layout() -> None:
    R = references()
    cases = [(f"1A {st}（ε = 0.16）", os.path.join(P1, "series_1A_hurwitz", f"{st}_eps0.16_p512", "states", "state_tau_000000.tri2"))
             for st in ("R1", "C2", "H4", "O8")]
    cases.append(("1C 基準 (0.16, 0.08, 90°)",
                  os.path.join(P1, "series_1C_asym_matrix", "amp_base_2to1_p90_1step_p512", "states", "state_tau_000000.tri2")))
    arrs = {}
    for i, (label, path) in enumerate(cases):
        arrs[f"case{i}"] = RUN.extract_block_readout(path, R["probe_b"], R["block_refs"])
    os.makedirs(OUT, exist_ok=True)
    out_npz = os.path.join(OUT, "init_layout.npz")
    np.savez_compressed(out_npz, **arrs)
    meta = {"cases": [{"key": f"case{i}", "label": lab, "state": os.path.relpath(p, SCRIPT_DIR)} for i, (lab, p) in enumerate(cases)],
            "fields": list(RUN.BLOCK_FIELDS), "axes": ["A", "B", "C", "field"], "probe_b": R["probe_b"], "active_ac": R["active_ac"]}
    out_json = os.path.join(OUT, "init_layout.json")
    with open(out_json, "w", encoding="utf-8") as f:
        json.dump(meta, f, indent=2, ensure_ascii=False)
    write_manifest("init_layout", [p for _, p in cases], [out_npz, out_json], {})
    print("init_layout ->", out_npz)


# ---- bg_generation（図 2-2） ----------------------------------------------------------------
ORIG_BG = os.path.join(RUNS, "n64_control_bigexp_500")
BG_ARGS = ["--init", "O8xO8", "--seed", "0,1,0,1/10000", "--steps", "500", "--threads", "10"]  # run_and_analyze_n64_control.py の I1 と同じ
PAIRS = {1: (2, 3), 2: (4, 5), 3: (6, 7)}


def pair_energies_highprec(path: str, prec_bits: int) -> dict:
    """状態ファイルを桁を落とさずに読み、内側の添字 a（i = 8A + a）の対ごとのエネルギーの割合 f_k と、その差を返す。"""
    st = RUN.tbio.load_bigexp_state_mpmath(path, prec_bits=prec_bits + 128)
    ents = st["entries"]
    with mpmath.workprec(prec_bits + 128):
        emax = max(e for (_, e) in ents.values())
        E = {k: mpmath.mpf(0) for k in range(4)}
        for (i, j, k), (m, e) in ents.items():
            v = mpmath.ldexp(m, e - emax)
            E[(i % 8) // 2] += v * v
        tot = sum(E.values())
        f = {k: E[k] / tot for k in range(4)}
        out = {"f": {str(k): mpmath.nstr(f[k], 40) for k in range(4)}}
        diffs = {}
        for p, q in ((1, 2), (1, 3), (2, 3)):
            d = f[p] - f[q]
            diffs[f"{p}{q}"] = {"value": mpmath.nstr(d, 25),
                                "log10_abs": (float(mpmath.log10(abs(d))) if d != 0 else None)}
        out["diff"] = diffs
    return out


def readout_bg_generation() -> None:
    res = {"pairs": {str(k): list(v) for k, v in PAIRS.items()}, "runs": {}}
    inputs, outputs = [], []
    for bits in (256, 512):
        orig = os.path.join(ORIG_BG, f"I1_prec{bits}")
        od = os.path.join(OUT, "bg_generation", f"I1_prec{bits}_every_step")
        if os.path.isdir(od):
            shutil.rmtree(od)
        os.makedirs(os.path.dirname(od), exist_ok=True)
        t0 = time.time()
        p = subprocess.run([ENGINE] + BG_ARGS + ["--prec", str(bits), "--save-every", "1", "--out-dir", od],
                           capture_output=True, text=True)
        if p.returncode != 0:
            raise RuntimeError(p.stderr)
        elapsed = time.time() - t0
        # 元の走行との照合
        check = {"trajectory_identical": sha256_file(os.path.join(orig, "trajectory.tsv")) == sha256_file(os.path.join(od, "trajectory.tsv")),
                 "states": {}}
        for fn in sorted(os.listdir(os.path.join(orig, "states"))):
            a, b = os.path.join(orig, "states", fn), os.path.join(od, "states", fn)
            check["states"][fn] = os.path.exists(b) and sha256_file(a) == sha256_file(b)
            inputs.append(a)
        inputs.append(os.path.join(orig, "trajectory.tsv"))
        rows = []
        for tau in range(0, 501):
            sp = os.path.join(od, "states", f"state_tau_{tau:06d}.tri2")
            r = pair_energies_highprec(sp, bits)
            r["tau"] = tau
            rows.append(r)
        # 元の走行が保存していた歩だけ残す（残りは同じ引数で走らせれば同じものが出る。照合結果は上に記録）
        keep = set(os.listdir(os.path.join(orig, "states")))
        for fn in os.listdir(os.path.join(od, "states")):
            if fn not in keep:
                os.remove(os.path.join(od, "states", fn))
        res["runs"][str(bits)] = {"engine_args": BG_ARGS + ["--prec", str(bits), "--save-every", "1"],
                                  "elapsed_sec": round(elapsed, 2), "check_against_original": check, "rows": rows}
        outputs.append(os.path.join(od, "trajectory.tsv"))
        print(f"bg_generation {bits} bit: trajectory identical = {check['trajectory_identical']}, "
              f"states identical = {sum(check['states'].values())}/{len(check['states'])}")
    out_json = os.path.join(OUT, "bg_generation.json")
    with open(out_json, "w", encoding="utf-8") as f:
        json.dump(res, f, indent=1, ensure_ascii=False)
    outputs.append(out_json)
    write_manifest("bg_generation", inputs, outputs,
                   {"note": "毎歩保存の状態は、元の走行が保存していた歩以外を削除した。同じ引数で走らせ直せば同じものが出る。"})


# ---- orbit_spread（図 5-1） ----------------------------------------------------------------
def svd_fracs(X: np.ndarray, center: bool) -> list:
    Y = X - X.mean(axis=0) if center else X
    sv = np.linalg.svd(Y, compute_uv=False)
    e = sv ** 2
    return [float(v) for v in (e / e.sum())]


def readout_orbit_spread(t_start: int = 10) -> None:
    with open(os.path.join(P1, "summary.json"), "r", encoding="utf-8") as f:
        data = json.load(f)
    s1c = data["series_1C"]
    res = {"t_start": t_start, "conditions": {}}
    inputs = [os.path.join(P1, "summary.json")]
    for tag, e in s1c.items():
        c = center_phase(e["traj_1step_aux"])
        ent = {"params": e["params"]}
        for par, start in (("even", t_start), ("odd", t_start + 1)):
            S = c["s"][start::2, :]
            X4 = np.concatenate([S.real, S.imag], axis=1)  # スライス 4 枚、実数 8 次元
            d = {"slices_uncentered": svd_fracs(X4, False), "slices_centered": svd_fracs(X4, True)}
            info = e.get("block_readout_1step")
            if info:
                p = os.path.join(P1, "series_1C_asym_matrix", info["file"])
                if p not in inputs:
                    inputs.append(p)
                X = np.load(p)["data"] if p.endswith(".npz") else np.load(p)
                bq = block_quantities(X, info["fields"])
                occ = np.argwhere(np.any(bq["amp"] > 0, axis=0))
                Sb = np.stack([bq["s"][(slice(start, None, 2),) + tuple(b)] for b in occ], axis=1)
                Xb = np.concatenate([Sb.real, Sb.imag], axis=1)
                d["blocks_n"] = int(len(occ))
                d["blocks_uncentered"] = svd_fracs(Xb, False)
                d["blocks_centered"] = svd_fracs(Xb, True)
            ent[par] = d
        res["conditions"][tag] = ent
    os.makedirs(OUT, exist_ok=True)
    out_json = os.path.join(OUT, "orbit_spread.json")
    with open(out_json, "w", encoding="utf-8") as f:
        json.dump(res, f, indent=1, ensure_ascii=False)
    write_manifest("orbit_spread", inputs, [out_json], {})
    print("orbit_spread ->", out_json)


# ---- imag_direction（図 6-5） --------------------------------------------------------------
def _read_state_exact(path: str, prec_bits: int) -> tuple[dict, dict]:
    """状態ファイル（実数・複素数の両形式）を、ファイルの仮数と指数のまま mpmath で読む。値の換算や規格化はしない。"""
    head, ent = {}, {}
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            parts = line.split()
            if not parts or parts[0].startswith("#"):
                continue
            if parts[0] == "FORMAT":
                head["FORMAT"] = parts[1]
                break
            head[parts[0]] = parts[1]
        with mpmath.workprec(prec_bits):
            for line in f:
                parts = line.split()
                if len(parts) not in (5, 7):
                    continue
                idx = (int(parts[0]), int(parts[1]), int(parts[2]))
                re_v = RUN.tbio.hex_mant_to_mpf(parts[3]) * mpmath.mpf(2) ** int(parts[4]) if parts[3] != "0" else mpmath.mpf(0)
                im_v = mpmath.mpf(0)
                if len(parts) == 7 and parts[5] != "0":
                    im_v = RUN.tbio.hex_mant_to_mpf(parts[5]) * mpmath.mpf(2) ** int(parts[6])
                ent[idx] = (re_v, im_v)
    return head, ent


def state_difference(path_a: str, path_b: str, prec_bits: int = 1024) -> dict:
    """2 つの状態ファイルを成分ごとに比べる。ヘッダー（N・PREC_BITS・TAU・E_DEC・NZ・FORMAT）が同じかと、
    成分の差の最大値・和の最大値（全体の符号が逆なだけかを見る）・成分の最大値（いずれも log2、ファイルに書かれた値のまま。
    割り算はしない）、違う成分の数を返す。"""
    ha, ea = _read_state_exact(path_a, prec_bits)
    hb, eb = _read_state_exact(path_b, prec_bits)
    with mpmath.workprec(prec_bits):
        dmax, smax, vmax, ndiff = mpmath.mpf(0), mpmath.mpf(0), mpmath.mpf(0), 0
        for idx in set(ea) | set(eb):
            ra, ia = ea.get(idx, (mpmath.mpf(0), mpmath.mpf(0)))
            rb, ib = eb.get(idx, (mpmath.mpf(0), mpmath.mpf(0)))
            d = max(abs(ra - rb), abs(ia - ib))
            smax = max(smax, abs(ra + rb), abs(ia + ib))
            v = max(abs(ra), abs(ia), abs(rb), abs(ib))
            ndiff += int(d != 0)
            dmax = max(dmax, d)
            vmax = max(vmax, v)
        return {"header_equal": ha == hb, "header_a": ha, "header_b": hb, "n_entries_a": len(ea), "n_entries_b": len(eb),
                "n_entries_differ": ndiff,
                "log2_max_abs_diff": (float(mpmath.log(dmax, 2)) if dmax != 0 else None),
                "log2_max_abs_sum": (float(mpmath.log(smax, 2)) if smax != 0 else None),
                "log2_max_abs_value": (float(mpmath.log(vmax, 2)) if vmax != 0 else None)}


H4I = os.path.join(RUNS, "h4_asym_imag_v1")
H4I_CASES = [("H4_A_ctrl_real", "虚部なし"), ("H4_B_internal_e1_imag", "虚部を B = 1（置いた 4×4 の内側）に"),
             ("H4_C_shift_e4_imag", "虚部を B = 4（外の 4×4 へ向かう向き）に"), ("H4_D_tilted_H4p_imag", "虚部を傾いた H4' {0,1,4,5} に")]


def readout_imag_direction() -> None:
    R = references()
    res = {"source": os.path.relpath(H4I, SCRIPT_DIR), "eps_re": "16/100", "eps_im": "8/100", "cases": {}}
    inputs, blocks = [], {}
    for case, desc in H4I_CASES:
        ent = {"desc": desc}
        for bits in (256, 512):
            sd = os.path.join(H4I, f"{case}_p{bits}", "states")
            taus = sorted(int(fn[10:16]) for fn in os.listdir(sd) if fn.startswith("state_tau_"))
            rows = {}
            for t in taus:
                p = os.path.join(sd, f"state_tau_{t:06d}.tri2")
                inputs.append(p)
                ob = RUN.extract_step_observables(p, R["probe_b"], R["slice_refs"], R["aux_refs"])
                rows[str(t)] = {k: ob[k] for k in RUN.AUX_KEYS}
                blocks[f"{case}_p{bits}_tau{t:06d}"] = RUN.extract_block_readout(p, R["probe_b"], R["block_refs"])
            ent[f"p{bits}"] = {"taus": taus, "aux": rows}
        res["cases"][case] = ent
    # 12/6 の B と第 1 論文の基準条件が同じ状態かを確かめる。比べる相手は再現テスト済みの v1 の出力（走行中の v2 は使わない）。
    # ファイルの sha256 の一致と、成分ごとの差（state_difference）の両方を残す。
    same, diff = {}, {}
    for t in res["cases"]["H4_B_internal_e1_imag"]["p512"]["taus"]:
        a = os.path.join(H4I, "H4_B_internal_e1_imag_p512", "states", f"state_tau_{t:06d}.tri2")
        b = os.path.join(P1_V1, "series_1C_asym_matrix", "amp_base_2to1_p90_1step_p512", "states", f"state_tau_{t:06d}.tri2")
        if os.path.exists(b):
            inputs.append(b)
            same[str(t)] = sha256_file(a) == sha256_file(b)
            diff[str(t)] = state_difference(a, b)
        else:
            same[str(t)] = None
    res["B_vs_paper1_base"] = {"compared_with": os.path.relpath(os.path.join(P1_V1, "series_1C_asym_matrix", "amp_base_2to1_p90_1step_p512"), SCRIPT_DIR),
                               "sha256_equal": same, "state_difference": diff}
    os.makedirs(OUT, exist_ok=True)
    out_json = os.path.join(OUT, "imag_direction.json")
    out_npz = os.path.join(OUT, "imag_direction_blocks.npz")
    with open(out_json, "w", encoding="utf-8") as f:
        json.dump(res, f, indent=1, ensure_ascii=False)
    np.savez_compressed(out_npz, **blocks)
    write_manifest("imag_direction", inputs, [out_json, out_npz], {"block_fields": list(RUN.BLOCK_FIELDS)})
    print("imag_direction ->", out_json)
    for t, v in diff.items():
        print(f"  B vs paper1 base tau={t}: sha256 equal={same[t]}, header equal={v['header_equal']}, "
              f"differing entries={v['n_entries_differ']}, log2 max|diff|={v['log2_max_abs_diff']}, log2 max|sum|={v['log2_max_abs_sum']}, "
              f"log2 max|value|={v['log2_max_abs_value']}")


# ---- large_n（図 9-2） ---------------------------------------------------------------------
LARGE_N = [
    (64, 512, os.path.join(RUNS, "n64_control_bigexp_500", "I1_prec512")),
    (64, 256, os.path.join(RUNS, "n64_control_bigexp_500", "I1_prec256")),
    (128, 256, os.path.join(RUNS, "repro_20261206_bench_large_N", "I1_N128_tau400_p256")),
    (256, 256, os.path.join(RUNS, "n256_vacuum_control_tau400", "I1_N256_p256")),
    (256, 256, os.path.join(RUNS, "repro_20261206_bench_large_N", "I1_N256_tau10_p256")),
    (512, 256, os.path.join(RUNS, "bench_large_N", "run_N512_p256")),
]


def count_components(path: str) -> dict:
    """状態ファイルの成分の数と、最大の指数から 20 ビット以内にある成分の数（測定スクリプトの dom_nz と同じ決め方）。"""
    exps = []
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            if line.startswith("FORMAT"):
                break
        for line in f:
            parts = line.split()
            if len(parts) == 5 and parts[3] != "0":
                exps.append(int(parts[4]))
            elif len(parts) == 7 and not (parts[3] == "0" and parts[5] == "0"):
                exps.append(max(int(parts[4]) if parts[3] != "0" else -10 ** 30, int(parts[6]) if parts[5] != "0" else -10 ** 30))
    emax = max(exps)
    return {"nz": len(exps), "dom_nz": sum(1 for e in exps if e >= emax - 20)}


def readout_large_n() -> None:
    res = {"runs": []}
    inputs = []
    for N, bits, d in LARGE_N:
        meta_p = os.path.join(d, "run_meta.json")
        with open(meta_p, "r", encoding="utf-8") as f:
            meta = json.load(f)
        inputs.append(meta_p)
        sd = os.path.join(d, "states")
        pts = []
        for fn in sorted(os.listdir(sd)):
            if fn.startswith("state_tau_"):
                p = os.path.join(sd, fn)
                inputs.append(p)
                c = count_components(p)
                c["tau"] = int(fn[10:16])
                pts.append(c)
        steps = meta.get("final_tau", meta.get("steps_requested"))
        res["runs"].append({"N": N, "bits": bits, "dir": os.path.relpath(d, SCRIPT_DIR), "final_tau": steps,
                            "elapsed_sec": meta.get("elapsed_sec"), "threads": meta.get("threads"),
                            "sec_per_step": (meta["elapsed_sec"] / steps) if steps else None, "states": pts})
        print(f"large_n N={N} {bits} bit: {len(pts)} states, final_tau={steps}, elapsed={meta.get('elapsed_sec')}")
    rep = os.path.join(RUNS, "repro_20261206_bench_large_N", "report.txt")
    res["benchmark_report"] = os.path.relpath(rep, SCRIPT_DIR)
    inputs.append(rep)
    os.makedirs(OUT, exist_ok=True)
    out_json = os.path.join(OUT, "large_n.json")
    with open(out_json, "w", encoding="utf-8") as f:
        json.dump(res, f, indent=1, ensure_ascii=False)
    write_manifest("large_n", inputs, [out_json], {})


# ---- block_repro（位置ごとの読出しファイルの再現の確認） --------------------------------------
REPRO = os.path.join(RUNS, "repro_test_paper1_rev3_vs_v1_20261207")


def readout_block_repro() -> None:
    """測定スクリプト rev 5 が書いた位置ごとの読出し（13 条件の npz）を、本番出力（paper1_s3_precision_v2）と
    再現テストの出力（repro_test_paper1_rev3_vs_v1_20261207）で比べる。配列が完全に同じか（np.array_equal）を記録する。"""
    res, inputs = {"a": os.path.relpath(P1, SCRIPT_DIR), "b": os.path.relpath(REPRO, SCRIPT_DIR), "files": {}}, []
    for tag in RUN.BLOCK_READOUT_TAGS:
        fn = f"{tag}_block_readout_1step_p512.npz"
        pa = os.path.join(P1, "series_1C_asym_matrix", fn)
        pb = os.path.join(REPRO, "series_1C_asym_matrix", fn)
        ent = {"exists_a": os.path.exists(pa), "exists_b": os.path.exists(pb)}
        if ent["exists_a"] and ent["exists_b"]:
            inputs += [pa, pb]
            A, B = np.load(pa)["data"], np.load(pb)["data"]
            ent.update({"shape": list(A.shape), "array_equal": bool(A.shape == B.shape and np.array_equal(A, B))})
        res["files"][tag] = ent
    res["all_equal"] = all(v.get("array_equal", False) for v in res["files"].values())
    out_json = os.path.join(OUT, "block_repro.json")
    with open(out_json, "w", encoding="utf-8") as f:
        json.dump(res, f, indent=1, ensure_ascii=False)
    write_manifest("block_repro", inputs, [out_json], {})
    print("block_repro:", "all equal" if res["all_equal"] else res["files"])


READOUTS = {"init_layout": readout_init_layout, "bg_generation": readout_bg_generation,
            "orbit_spread": readout_orbit_spread, "imag_direction": readout_imag_direction, "large_n": readout_large_n,
            "block_repro": readout_block_repro}


def main():
    ap = argparse.ArgumentParser(description="第 1 論文の追加の読出し")
    ap.add_argument("names", nargs="+", choices=list(READOUTS) + ["all"])
    args = ap.parse_args()
    names = list(READOUTS) if "all" in args.names else args.names
    os.makedirs(OUT, exist_ok=True)
    for n in names:
        t0 = time.time()
        READOUTS[n]()
        print(f"[{n}] {time.time() - t0:.1f} s")


if __name__ == "__main__":
    main()
