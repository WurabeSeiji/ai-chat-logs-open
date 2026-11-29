#!/usr/bin/env python3
"""
既存ログの軽量読み直し監査（P10 / P15 / P17）
- 新規シミュレーションなし（既存ログファイルのみを読み込んで機械精度で集計）
- P10: tri_loop_part12_tilt_window_scan_v2.txt の τ_d(γ), τ_c(γ) 両対数解析
- P15: tri_loop_part8_su3_confinement_v0.txt の κ=1 多殻 <C_2>(d) の ln 読み直し
- P17: tri_loop_part8_kappa_lock_test_v0.txt および su3_confinement_v0.txt の
       GLOBAL/SITE 一重項 vs 八重項 ln||Tri|| 差の読み直し
"""
import math
import re
from pathlib import Path
import numpy as np

BASE = Path(__file__).resolve().parent
RES = BASE / "results"


def log_log_fit(xs, ys):
    lx = np.log(np.asarray(xs, dtype=float))
    ly = np.log(np.asarray(ys, dtype=float))
    # ly = a + slope * lx  (tau ~ gamma^slope)
    slope, intercept = np.polyfit(lx, ly, 1)
    pred = slope * lx + intercept
    ss_res = float(np.sum((ly - pred) ** 2))
    ss_tot = float(np.sum((ly - np.mean(ly)) ** 2))
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else float("nan")
    return slope, intercept, r2


def audit_p10():
    lines = []
    lines.append("=" * 96)
    lines.append("[P10] Part XII v2 既存ログの崩壊時間 τ_d(γ), τ_c(γ) 両対数解析")
    lines.append("      出典: results/tri_loop_part12_tilt_window_scan_v2.txt")
    lines.append("=" * 96)

    txt = (RES / "tri_loop_part12_tilt_window_scan_v2.txt").read_text(encoding="utf-8")
    section = None
    data = {"SCAN-A": [], "SCAN-B": []}
    for raw in txt.splitlines():
        if "[SCAN-A]" in raw:
            section = "SCAN-A"
            continue
        if "[SCAN-B]" in raw:
            section = "SCAN-B"
            continue
        if section is None or "|" not in raw or "γ/π" in raw:
            continue
        parts = [p.strip() for p in raw.split("|")]
        if len(parts) < 11:
            continue
        try:
            gp = float(parts[0])
        except ValueError:
            continue
        td_s, tc_s = [s.strip() for s in parts[10].split("/")]
        td = int(td_s) if td_s != "--" else None
        tc = int(tc_s) if tc_s != "--" else None
        data[section].append((gp, td, tc))

    def summarize(label, rows):
        d_pts = [(g, td) for g, td, _ in rows if td is not None]
        c_pts = [(g, tc) for g, _, tc in rows if tc is not None]
        lines.append(f"\n  --- {label} ---")
        if len(d_pts) >= 2:
            sd, id_, r2d = log_log_fit([p[0] for p in d_pts], [p[1] for p in d_pts])
            lines.append(
                f"  τ_d (n={len(d_pts):2d}): ln(τ_d) = {id_:+.4f} + ({sd:+.4f}) * ln(γ/π)  |  R² = {r2d:.4f}  (冪指数 β = {-sd:.4f})"
            )
        if len(c_pts) >= 2:
            sc, ic, r2c = log_log_fit([p[0] for p in c_pts], [p[1] for p in c_pts])
            lines.append(
                f"  τ_c (n={len(c_pts):2d}): ln(τ_c) = {ic:+.4f} + ({sc:+.4f}) * ln(γ/π)  |  R² = {r2c:.4f}  (冪指数 β = {-sc:.4f})"
            )

    summarize("SCAN-A 全体 (γ/π ∈ [0.045, 0.140], τ_max=600)", data["SCAN-A"])
    summarize(
        "SCAN-A 高γ単調帯 (γ/π ∈ [0.070, 0.140], τ_d)",
        [r for r in data["SCAN-A"] if r[0] >= 0.070],
    )
    summarize(
        "SCAN-A 超高γ帯 (γ/π ∈ [0.105, 0.140], 1000の異常点0.100除外)",
        [r for r in data["SCAN-A"] if r[0] >= 0.105],
    )
    summarize("SCAN-B 臨界近傍 (γ/π ∈ [0.0355, 0.0595], τ_max=1000)", data["SCAN-B"])
    summarize("SCAN-A + SCAN-B 全点合算", data["SCAN-A"] + data["SCAN-B"])

    lines.append("\n  [SCAN-A 局所両対数傾き Δln(τ_d)/Δln(γ/π) の推移]")
    a_d = [(g, td, tc) for g, td, tc in data["SCAN-A"] if td is not None]
    lines.append("    γ/π     |  τ_d |  τ_c |  ln(γ/π) |  ln(τ_d) | 局所傾き(τ_d)")
    prev = None
    for g, td, tc in a_d:
        lg, ltd = math.log(g), math.log(td)
        loc = f"{(ltd - prev[1]) / (lg - prev[0]):+7.3f}" if prev is not None else "    ---"
        tc_str = f"{tc:4d}" if tc is not None else "  --"
        lines.append(f"    {g:6.4f} | {td:4d} | {tc_str} | {lg:8.4f} | {ltd:8.4f} | {loc}")
        prev = (lg, ltd)

    lines.append("\n  [SCAN-B 臨界近傍 (0.0355..0.0595) の非単調揺らぎ統計]")
    b_d = [td for _, td, _ in data["SCAN-B"] if td is not None]
    b_c = [tc for _, _, tc in data["SCAN-B"] if tc is not None]
    lines.append(
        f"    τ_d: min={min(b_d)}, max={max(b_d)}, mean={np.mean(b_d):.1f}, std={np.std(b_d):.1f} (CV={np.std(b_d)/np.mean(b_d):.3f})"
    )
    lines.append(
        f"    τ_c: min={min(b_c)}, max={max(b_c)}, mean={np.mean(b_c):.1f}, std={np.std(b_c):.1f} (CV={np.std(b_c)/np.mean(b_c):.3f})"
    )
    # 特に目立つスパイク
    spikes = [(g, td, tc) for g, td, tc in data["SCAN-B"] if td is not None and td >= 700]
    lines.append(f"    τ_d ≥ 700 の滞在スパイク点: {spikes}")
    return "\n".join(lines)


def audit_p15():
    lines = []
    lines.append("\n" + "=" * 96)
    lines.append("[P15] Part VIII κ=1 既存ログの <C_2>(d) 指数（ln）読み直し")
    lines.append("      出典: results/tri_loop_part8_su3_confinement_v0.txt [QCD-2]")
    lines.append("=" * 96)

    txt = (RES / "tri_loop_part8_su3_confinement_v0.txt").read_text(encoding="utf-8")
    cur_k = None
    cur_rep = None
    records = []
    for raw in txt.splitlines():
        m_k = re.search(r"\[K = (\d+), ε = ([\d.]+)\]", raw)
        if m_k:
            cur_k = int(m_k.group(1))
            continue
        m_r = re.search(r"表現 (\S+) \(C_2=([\d.]+)\):", raw)
        if m_r:
            cur_rep = m_r.group(1)
            continue
        if cur_k is not None and cur_rep is not None and "<C2>=[" in raw:
            m_t = re.search(r"τ=\s*(\d+)\s+\|\|P\|\|=([\deE.+-]+)", raw)
            m_c = re.search(r"<C2>=\[([^\]]+)\]", raw)
            if m_t and m_c:
                tau = int(m_t.group(1))
                pnorm = float(m_t.group(2))
                c2_vals = [float(x.split(":")[1]) for x in m_c.group(1).split(",")]
                records.append((cur_k, cur_rep, tau, pnorm, c2_vals))

    for k, rep, tau, pnorm, vals in records:
        if rep == "1_meson":
            continue
        ln_v = [math.log(v) for v in vals]
        diffs = [ln_v[i] - ln_v[i - 1] for i in range(1, len(ln_v))]
        ln_s = ", ".join(f"d={i}:{x:+7.3f}" for i, x in enumerate(ln_v))
        df_s = ", ".join(f"Δ({i-1}→{i}):{d:+7.3f}" for i, d in enumerate(diffs, 1))
        lines.append(f"  K={k} {rep:10s} τ={tau:2d} ||P||={pnorm:.4e} | ln<C2>=[{ln_s}]")
        lines.append(f"                                        | 1殻差 =[{df_s}]")

    lines.append("\n  [参考基準値]")
    lines.append(f"    -ln(8)   = {-math.log(8):.4f}   (1殻あたりのサイト数比 1/8)")
    lines.append(f"    -2 ln(8) = {-2*math.log(8):.4f}")
    lines.append(f"    -3 ln(8) = {-3*math.log(8):.4f}   (Tri 3次写像の体積希釈 1/8³ = 1/512)")
    lines.append(f"    -ln(7)   = {-math.log(7):.4f}   (虚軸7本比)")
    lines.append(f"    -3 ln(7) = {-3*math.log(7):.4f}")
    lines.append(f"    -4 ln(7) = {-4*math.log(7):.4f}")
    return "\n".join(lines)


def audit_p17():
    lines = []
    lines.append("\n" + "=" * 96)
    lines.append("[P17] Part VIII GLOBAL / SITE 一重項 vs 八重項の ln||Tri|| 差の読み直し")
    lines.append("      出典: results/tri_loop_part8_kappa_lock_test_v0.txt [LOCK-2]")
    lines.append("            results/tri_loop_part8_su3_confinement_v0.txt [QCD-3](a)")
    lines.append("=" * 96)

    # 1) LOCK-2 (κ = 0.20, τ = 40, ε = 0.10)
    lock_txt = (RES / "tri_loop_part8_kappa_lock_test_v0.txt").read_text(encoding="utf-8")
    model = None
    lock_data = {}
    for raw in lock_txt.splitlines():
        if "--- Model: GLOBAL" in raw:
            model = "GLOBAL (κ=0.20, τ=40)"
            lock_data[model] = {}
            continue
        if "--- Model: SITE" in raw:
            model = "SITE (κ=0.20, τ=40)"
            lock_data[model] = {}
            continue
        if "[LOCK-3]" in raw:
            model = None
            continue
        if model and ("Singlet 1" in raw or "Octet   8" in raw):
            parts = [p.strip() for p in raw.split("|")]
            key = parts[0]
            v1 = float(parts[1])
            v40 = float(parts[2])
            lock_data[model][key] = (v1, v40)

    for m, d in lock_data.items():
        s0 = d["d=0 (A=0,B=0) Singlet 1"][1]
        s1 = d["d=1 (A=0,B=1) Singlet 1"][1]
        o0 = d["d=0 (A=0,B=0) Octet   8"][1]
        o1 = d["d=1 (A=0,B=1) Octet   8"][1]
        d_s = math.log(s1 / s0)
        d_o = math.log(o1 / o0)
        lines.append(f"\n  --- {m} ---")
        lines.append(f"    Singlet 1: ||Tri||(d=0)={s0:.6e}, (d=1)={s1:.6e}  =>  Δln(d=0→1) = {d_s:+.6f}")
        lines.append(f"    Octet   8: ||Tri||(d=0)={o0:.6e}, (d=1)={o1:.6e}  =>  Δln(d=0→1) = {d_o:+.6f}")
        lines.append(f"    差 Δln(Octet) - Δln(Singlet) = {d_o - d_s:+.6f}")

    # 2) QCD-3(a) (κ = 1.0, GLOBAL, ε = 0.10, τ = 1, 10, 30)
    qcd_txt = (RES / "tri_loop_part8_su3_confinement_v0.txt").read_text(encoding="utf-8")
    in_3a = False
    qcd_3a = {}
    for raw in qcd_txt.splitlines():
        if "(a) K=1" in raw:
            in_3a = True
            continue
        if "(b) K=1" in raw:
            in_3a = False
            continue
        if in_3a and ("Singlet 1" in raw or "Octet   8" in raw):
            parts = [p.strip() for p in raw.split("|")]
            qcd_3a[parts[0]] = (float(parts[1]), float(parts[2]), float(parts[3]))

    for idx, tau in enumerate([1, 10, 30]):
        s0 = qcd_3a["d=0 (A=0,B=0) Singlet 1"][idx]
        s1 = qcd_3a["d=1 (A=0,B=1) Singlet 1"][idx]
        o0 = qcd_3a["d=0 (A=0,B=0) Octet   8"][idx]
        o1 = qcd_3a["d=1 (A=0,B=1) Octet   8"][idx]
        d_s = math.log(s1 / s0)
        d_o = math.log(o1 / o0)
        lines.append(f"\n  --- GLOBAL (κ=1.00 純粋Tri, τ={tau:2d}) ---")
        lines.append(f"    Singlet 1: ||Tri||(d=0)={s0:.6e}, (d=1)={s1:.6e}  =>  Δln(d=0→1) = {d_s:+.6f}")
        lines.append(f"    Octet   8: ||Tri||(d=0)={o0:.6e}, (d=1)={o1:.6e}  =>  Δln(d=0→1) = {d_o:+.6f}")
        lines.append(f"    差 Δln(Octet) - Δln(Singlet) = {d_o - d_s:+.6f}")

    return "\n".join(lines)


def main():
    out = "\n".join([audit_p10(), audit_p15(), audit_p17()]) + "\n"
    out_path = RES / "tri_loop_part12_existing_log_audit_p10_p15_p17.txt"
    out_path.write_text(out, encoding="utf-8")
    print(out)
    print(f"[saved] {out_path}")


if __name__ == "__main__":
    main()
