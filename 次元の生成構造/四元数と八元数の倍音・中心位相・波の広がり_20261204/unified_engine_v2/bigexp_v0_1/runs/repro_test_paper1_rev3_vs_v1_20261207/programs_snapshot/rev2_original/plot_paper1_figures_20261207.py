#!/usr/bin/env python3
"""
Generate publication-quality figures (Fig. 1 - Fig. 5) for Paper 1 (rev 2)
dynamically from runs/paper1_s3_precision_v1/summary.json and trajectory.tsv files.
"""

import json
import math
import os
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, SCRIPT_DIR)
import tri_bigexp_io as tbio

RUN_DIR = os.path.join(SCRIPT_DIR, "runs", "paper1_s3_precision_v1")
SUMMARY_PATH = os.path.join(RUN_DIR, "summary.json")
FIG_DIR = os.path.join(RUN_DIR, "figures")
os.makedirs(FIG_DIR, exist_ok=True)

plt.rcParams.update({
    "font.size": 10,
    "axes.titlesize": 11,
    "axes.labelsize": 10,
    "legend.fontsize": 8.2,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "figure.dpi": 150,
    "savefig.dpi": 300,
    "axes.grid": True,
    "grid.alpha": 0.25,
    "grid.linestyle": "--",
})


def load_eff_and_normlog2(traj_path: str) -> tuple[list[int], list[float], list[float]]:
    rows = tbio.load_trajectory(traj_path)
    taus, effs, nlogs = [], [], []
    for i in range(1, len(rows)):
        eff = 2.0 ** (rows[i]["k_tri"] + rows[i]["norm_log2"] - 3.0 * rows[i - 1]["norm_log2"])
        taus.append(int(rows[i]["tau"]))
        effs.append(float(eff))
        nlogs.append(float(rows[i]["norm_log2"]))
    return taus, effs, nlogs


def make_fig1(data: dict) -> str:
    s1a = data["series_1A"]
    stages = ["R1", "C2", "H4", "O8"]
    eps_list = ["0.08", "0.16", "0.32"]
    colors = ["#4C78A8", "#F58518", "#E45756"]
    max_d256 = max(v["tau200_init_ov_diff_256v512"] for v in s1a.values())

    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.5))
    x = np.arange(len(stages))
    w = 0.25

    ax = axes[0]
    for idx, eps in enumerate(eps_list):
        vals = [s1a[f"{st}_eps{eps}"]["prec512"]["200"]["init_ov"] for st in stages]
        ax.bar(x + (idx - 1) * w, vals, width=w, color=colors[idx], label=f"$\\epsilon = {eps}$", edgecolor="black", linewidth=0.5)
        if eps == "0.32":
            r1_32 = s1a["R1_eps0.32"]["prec512"]["200"]
            ax.annotate(f"Collapse\n(dom={r1_32['dom']},\n$E_{{pr}}$={r1_32['E_pr']:.3f})",
                        xy=(x[0] + w, vals[0]), xytext=(x[0] + 0.55, 0.85), fontsize=8, color="#B22222",
                        arrowprops=dict(arrowstyle="->", color="#B22222", lw=0.9))
    ax.axhline(1.0 / math.sqrt(2.0), color="gray", linestyle=":", linewidth=1.2, label="$1/\\sqrt{2} \\approx 0.7071$")
    ax.set_xticks(x)
    ax.set_xticklabels(["$R_1$ (1D)", "$C_2$ (2D)", "$H_4$ (4D)", "$O_8$ (8D)"])
    ax.set_ylim(0, 1.12)
    ax.set_ylabel("Initial waveform overlap init_ov ($\\tau=200$)")
    ax.set_title("(a) Waveform preservation across Hurwitz stages (512-bit)")
    ax.legend(loc="lower right", framealpha=0.9)

    ax = axes[1]
    for idx, eps in enumerate(eps_list):
        v40 = [s1a[f"{st}_eps{eps}"]["prec512"]["40"]["in_sub"] for st in stages]
        v200 = [s1a[f"{st}_eps{eps}"]["prec512"]["200"]["in_sub"] for st in stages]
        xpos = x + (idx - 1) * w
        ax.bar(xpos, v200, width=w, color=colors[idx], alpha=0.85, edgecolor="black", linewidth=0.5, label=f"$\\epsilon = {eps}$ ($\\tau=200$)")
        ax.scatter(xpos, v40, marker="o", s=24, facecolors="white", edgecolors="black", zorder=5,
                   label="$\\tau=40$" if idx == 0 else None)
    ax.axhline(0.5, color="gray", linestyle=":", linewidth=1.2, label="0.50 (50% core + 50% dress)")
    ax.set_xticks(x)
    ax.set_xticklabels(["$R_1$ (1D)", "$C_2$ (2D)", "$H_4$ (4D)", "$O_8$ (8D)"])
    ax.set_ylim(0, 1.12)
    ax.set_ylabel("Subspace energy fraction in_sub")
    ax.set_title("(b) Core fraction at $\\tau=40$ (circles) vs $\\tau=200$ (bars)")
    ax.legend(loc="lower right", framealpha=0.9)

    fig.suptitle(f"Fig. 1: Series 1A — Hurwitz 4-Stage Waveform Preservation (max 256/512-bit diff = {max_d256:.1e})", fontsize=11.5, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    out = os.path.join(FIG_DIR, "fig1_hurwitz_waveform.png")
    fig.savefig(out)
    plt.close(fig)
    return out


def make_fig2(data: dict) -> str:
    s1b = data["series_1B"]
    keys = sorted(s1b.keys(), key=float)
    eps = np.array([float(k) for k in keys])
    t_arr = np.array([s1b[k]["prec512"]["tau100"]["t"] for k in keys])
    R_arr = np.array([s1b[k]["prec512"]["tau100"]["R"] for k in keys])
    Q_arr = np.array([s1b[k]["prec512"]["tau100"]["Q"] for k in keys])
    tr_arr = t_arr + R_arr
    tri_arr = np.array([s1b[k]["prec512"]["tau100"]["norm_Tri_T"] for k in keys])
    rt_arr = np.array([s1b[k]["prec512"]["tau100"]["R_over_t"] for k in keys])
    dom_arr = [s1b[k]["prec512"]["tau100"]["dom_nz"] for k in keys]
    max_d256 = max(s1b[k]["d256_norm_Tri_tau100"] for k in keys)

    # Detect transition bracket dynamically (largest jump in norm_Tri_T)
    j_idx = int(np.argmax(np.abs(np.diff(tri_arr))))
    ec_lo, ec_hi = float(eps[j_idx]), float(eps[j_idx + 1])

    fig, axes = plt.subplots(1, 3, figsize=(13.6, 4.3))

    ax = axes[0]
    ax.axvspan(ec_lo, ec_hi, color="#E45756", alpha=0.25, label=f"$\\epsilon_c \\in ({ec_lo:.2f}, {ec_hi:.2f})$")
    ax.plot(eps, t_arr, "o-", ms=3.5, lw=1.4, label="$t$ (bg base)")
    ax.plot(eps, R_arr, "s-", ms=3.5, lw=1.4, label="$R$ (bg distortion)")
    ax.plot(eps, Q_arr, "^-", ms=3.5, lw=1.4, label="$Q$ (probe)")
    ax.plot(eps, tr_arr, "k--", lw=1.3, label="$t + R$")
    ax.axhline(1.0, color="gray", linestyle=":", lw=0.9)
    ax.set_xlabel("Perturbation amplitude $\\epsilon$")
    ax.set_ylabel("Amplitude fraction")
    ax.set_title("(a) $(t, R, Q)$ decomposition & $t+R=1$ law")
    ax.legend(loc="center right", fontsize=8)

    ax = axes[1]
    ax.axvspan(ec_lo, ec_hi, color="#E45756", alpha=0.25)
    ax.plot(eps, tri_arr, "o-", ms=4, lw=1.6, color="#4C78A8")
    ax.axhline(3.0 / 64.0, color="#2E7D32", linestyle=":", lw=1.1, label=f"$3/64 = 0.046875$ (dom={dom_arr[j_idx]})")
    ax.axhline(1.0 / 16.0, color="#B22222", linestyle=":", lw=1.1, label=f"$1/16 = 0.062500$ (dom={dom_arr[j_idx+1]})")
    ax.set_xlabel("Perturbation amplitude $\\epsilon$")
    ax.set_ylabel("$\\|\\mathrm{Tri}(\\hat{T})\\|$ at $\\tau=100$")
    ax.set_ylim(0.043, 0.066)
    ax.set_title("(b) Discontinuous jump in $\\|\\mathrm{Tri}(\\hat{T})\\|$")
    ax.legend(loc="lower right", fontsize=8)

    ax = axes[2]
    ax.axvspan(ec_lo, ec_hi, color="#E45756", alpha=0.25)
    ax.plot(eps, rt_arr, "D-", ms=3.8, lw=1.5, color="#F58518", label="$R/t$ measured")
    ax.axhline(math.sqrt(3.0), color="#B22222", linestyle=":", lw=1.2, label="$\\sqrt{3} \\approx 1.7321$")
    ax.set_xlabel("Perturbation amplitude $\\epsilon$")
    ax.set_ylabel("Ratio $R/t$")
    ax.set_ylim(-0.08, 1.95)
    ax.set_title("(c) Strong-coupling lock $R/t = \\sqrt{3}$")
    ax.legend(loc="lower right", fontsize=8.5)

    fig.suptitle(f"Fig. 2: Series 1B — 1-Body Real $H_4$ Strong-Coupling Phase Transition (max 256/512-bit diff = {max_d256:.1e})", fontsize=11.5, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.93])
    out = os.path.join(FIG_DIR, "fig2_strong_coupling_transition.png")
    fig.savefig(out)
    plt.close(fig)
    return out


def make_fig3(data: dict) -> str:
    s1c = data["series_1C"]
    taus = np.arange(401)
    ev_t = taus[10::2]
    od_t = taus[11::2]

    fig, axes = plt.subplots(2, 2, figsize=(12.6, 8.8))

    # (a) bg_011_over_022 amplitude & ratio sweep: even (solid) + odd (faint dashed) to show period-2 alternation
    ax = axes[0, 0]
    cases_a = [
        ("amp_weak_2to1_p90", "weak (0.08, 0.04)", "#4C78A8"),
        ("amp_base_2to1_p90", "base (0.16, 0.08)", "#E45756"),
        ("amp_strong_2to1_p90", "strong (0.32, 0.16)", "#F58518"),
        ("ratio_4to1_p90", "4:1 (0.16, 0.04)", "#72B7B2"),
        ("ratio_1to1_p90", "1:1 (0.16, 0.16)", "#54A24B"),
    ]
    for k, lbl, col in cases_a:
        y_all = np.array(s1c[k]["traj_1step_compact"]["bg_011_over_022"])
        ax.plot(ev_t, y_all[10::2], lw=1.8, color=col, label=lbl)
        ax.plot(od_t, y_all[11::2], lw=0.9, linestyle="--", color=col, alpha=0.45)
        tmin = s1c[k]["stats_1step"]["bg_011_min_tau"]
        vmin = s1c[k]["stats_1step"]["bg_011_min_val"]
        if 15 < tmin < 395:
            ax.scatter([tmin], [vmin], color=col, s=34, zorder=5, edgecolor="black", linewidth=0.6)
    # Dynamic annotations for interior minima
    for k, xy_off, col, tag in [
        ("amp_base_2to1_p90", (205, 0.76), "#E45756", "base min"),
        ("amp_strong_2to1_p90", (78, 0.64), "#F58518", "strong min"),
        ("ratio_1to1_p90", (82, 0.80), "#54A24B", "1:1 min"),
    ]:
        tm = s1c[k]["stats_1step"]["bg_011_min_tau"]
        vm = s1c[k]["stats_1step"]["bg_011_min_val"]
        ax.annotate(f"{tag}:\n{vm:.4f} @ $\\tau={tm}$", xy=(tm, vm), xytext=xy_off,
                    fontsize=8, color=col, arrowprops=dict(arrowstyle="->", color=col, lw=0.9))
    ax.axhline(1.0, color="gray", linestyle=":", lw=0.8)
    ax.set_xlabel("Iteration step $\\tau$ (solid = even, dashed = odd)")
    ax.set_ylabel("bg_011_over_022")
    ax.set_title("(a) Spatial profile: even/odd parity alternation & turnaround ($\\phi_0=90^\\circ$)")
    ax.legend(loc="upper right", fontsize=7.8, framealpha=0.9)

    # (b) Initial phase sweep: show both even (solid) and odd (dashed) to expose branch swap
    ax = axes[0, 1]
    cases_b = [
        ("phi_30deg", "$\\phi_0 = 30^\\circ$", "#4C78A8", "-"),
        ("phi_45deg", "$\\phi_0 = 45^\\circ$", "#72B7B2", "-"),
        ("phi_60deg", "$\\phi_0 = 60^\\circ$", "#54A24B", "-"),
        ("amp_base_2to1_p90", "$\\phi_0 = +90^\\circ$", "#E45756", "-"),
        ("phi_m90deg", "$\\phi_0 = -90^\\circ$ (= $+90^\\circ$)", "#000000", ":"),
        ("phi_120deg", "$\\phi_0 = 120^\\circ$", "#B279A2", "-"),
    ]
    for k, lbl, col, ls in cases_b:
        y_all = np.array(s1c[k]["traj_1step_compact"]["bg_011_over_022"])
        ax.plot(ev_t, y_all[10::2], lw=1.7, linestyle=ls, color=col, label=lbl)
        if k != "phi_m90deg":
            ax.plot(od_t, y_all[11::2], lw=0.85, linestyle="--", color=col, alpha=0.45)
    ax.axhline(1.0, color="gray", linestyle=":", lw=0.8)
    ax.set_xlabel("Iteration step $\\tau$ (solid = even, dashed = odd)")
    ax.set_ylabel("bg_011_over_022")
    ax.set_title("(b) Initial-phase sweep: even/odd branch swap & $\\pm 90^\\circ$ symmetry")
    ax.legend(loc="upper right", fontsize=7.8, framealpha=0.9)

    # (c) Even-step relative phase rel_q1_q0_deg (without overclaiming winding=0)
    ax = axes[1, 0]
    cases_c = [
        ("amp_base_2to1_p90", "base ($+90^\\circ$)", "#E45756"),
        ("phi_m90deg", "base ($-90^\\circ$)", "#333333"),
        ("amp_strong_2to1_p90", "strong ($+90^\\circ$)", "#F58518"),
        ("ratio_1to1_p90", "1:1 ($+90^\\circ$)", "#54A24B"),
        ("phi_60deg", "$\\phi_0 = 60^\\circ$", "#4C78A8"),
    ]
    for k, lbl, col in cases_c:
        y = np.array(s1c[k]["traj_1step_compact"]["rel_q1_q0_deg"])[10::2]
        ax.plot(ev_t, y, lw=1.7, color=col, label=lbl)
    ax.axhline(0.0, color="gray", linestyle=":", lw=0.9)
    ax.set_xlabel("Even iteration step $\\tau$ ($\\tau = 10, 12, \\dots, 400$)")
    ax.set_ylabel("Relative phase rel_q1_q0 (deg)")
    ax.set_title("(c) Even-step relative phase (smooth; 1-step jump $\\approx 176^\\circ$–$180^\\circ$)")
    ax.legend(loc="center right", fontsize=8)

    # (d) Long-time relaxation up to tau=4000 with post-lock regime note
    ax = axes[1, 1]
    long_cases = [
        ("amp_weak_2to1_p90", "weak (0.08, 0.04)", "#4C78A8"),
        ("amp_base_2to1_p90", "base (0.16, 0.08)", "#E45756"),
        ("amp_strong_2to1_p90", "strong (0.32, 0.16)", "#F58518"),
        ("ratio_1to1_p90", "1:1 (0.16, 0.16)", "#54A24B"),
        ("phi_60deg", "$\\phi_0 = 60^\\circ$", "#B279A2"),
    ]
    for k, lbl, col in long_cases:
        lg = s1c[k]["long4000"]
        xs = sorted([int(t) for t in lg.keys()])
        ys = [lg[str(t)]["bg_011_over_022"] for t in xs]
        ax.plot(xs, ys, "o-", ms=4, lw=1.6, color=col, label=lbl)
    ax.set_xscale("log")
    ax.axhline(1.0, color="gray", linestyle=":", lw=1.0)
    ax.text(0.03, 0.93, "Note: $\\tau \\geq 340$ is in the 512-bit post-lock regime ($\\tau > 331$)",
            transform=ax.transAxes, fontsize=7.8, color="#555555",
            bbox=dict(boxstyle="round,pad=0.25", fc="#FFF8E1", ec="#D4A017", alpha=0.9))
    ax.set_xlabel("Iteration step $\\tau$ (log scale, even steps $\\tau = 340 \\dots 4000$)")
    ax.set_ylabel("bg_011_over_022")
    ax.set_title("(d) Long-time relaxation ($\\tau = 340 \\to 4000$, post-lock)")
    ax.legend(loc="lower right", fontsize=8)

    fig.suptitle("Fig. 3: Series 1C — Asymmetric Imaginary $H_4$ Spatial Profile, Parity Alternation & Relative Phase", fontsize=11.5, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.95])
    out = os.path.join(FIG_DIR, "fig3_asym_imag_trajectories.png")
    fig.savefig(out)
    plt.close(fig)
    return out


def make_fig4(data: dict) -> str:
    s1c = data["series_1C"]
    base = s1c["amp_base_2to1_p90"]
    tr = base["traj_1step_compact"]
    top2_val = base["stats_1step"]["uncentered_svd_8d_top2_frac_tau10p"]

    X8 = np.array([tr["q_re"][t] + tr["q_im"][t] for t in range(10, 401)], dtype=np.float64)
    _, _, Vt = np.linalg.svd(X8, full_matrices=False)
    proj = X8 @ Vt[:2].T
    tau_steady = np.arange(10, 401)

    sdir = os.path.join(RUN_DIR, "series_1C_asym_matrix")
    t256, eff256, nlog256 = load_eff_and_normlog2(os.path.join(sdir, "amp_base_2to1_p90_check_p256", "trajectory.tsv"))
    t512, eff512, nlog512 = load_eff_and_normlog2(os.path.join(sdir, "amp_base_2to1_p90_1step_p512", "trajectory.tsv"))
    j256 = next(t for t, v in zip(t256, eff256) if t >= 10 and v > 0.07)
    j512 = next(t for t, v in zip(t512, eff512) if t >= 10 and v > 0.07)
    dj = j512 - j256

    fig, axes = plt.subplots(2, 2, figsize=(12.6, 8.8))

    # (a) 8D uncentered SVD top-2 projection (even steps, scatter only to avoid misleading chord lines)
    ax = axes[0, 0]
    ev_mask = (tau_steady % 2 == 0)
    sc = ax.scatter(proj[ev_mask, 0], proj[ev_mask, 1], c=tau_steady[ev_mask], cmap="viridis", s=18, alpha=0.9)
    cbar = fig.colorbar(sc, ax=ax, pad=0.02)
    cbar.set_label("Even step $\\tau$")
    ax.set_xlabel("1st uncentered singular axis $u_1$")
    ax.set_ylabel("2nd uncentered singular axis $u_2$")
    ax.set_title(f"(a) 8D $(q_{{\\mathrm{{re}}}}, q_{{\\mathrm{{im}}}})$ top-2 projection (top2 = {top2_val:.4f}; scattered)")
    ax.set_aspect("equal", adjustable="datalim")

    # (b) Normalized singular value spectrum (top 4)
    ax = axes[0, 1]
    spec_cases = [
        ("amp_base_2to1_p90", "base (0.16, 0.08)", "#E45756"),
        ("amp_strong_2to1_p90", "strong (0.32, 0.16)", "#F58518"),
        ("ratio_1to1_p90", "1:1 (0.16, 0.16)", "#54A24B"),
        ("phi_60deg", "$\\phi_0 = 60^\\circ$", "#4C78A8"),
    ]
    idx_s = np.arange(1, 5)
    w = 0.18
    for i, (k, lbl, col) in enumerate(spec_cases):
        sv = np.array(s1c[k]["stats_1step"]["uncentered_svd_8d_svals_tau10p"])
        frac = (sv ** 2) / np.sum(sv ** 2)
        ax.bar(idx_s + (i - 1.5) * w, frac, width=w, color=col, edgecolor="black", lw=0.4, label=lbl)
    ax.set_xticks(idx_s)
    ax.set_xticklabels(["$\\sigma_1^2$", "$\\sigma_2^2$", "$\\sigma_3^2$", "$\\sigma_4^2$"])
    ax.set_ylabel("Variance fraction (uncentered)")
    ax.set_title("(b) 8D singular spectrum: 2 paired modes (not a single great circle)")
    ax.legend(loc="upper right", fontsize=8)

    # (c) Precision-dependent jump in eff_tri_norm (256-bit vs 512-bit)
    ax = axes[1, 0]
    ax.plot(t256[9:], eff256[9:], lw=1.8, color="#4C78A8", label=f"256-bit (jump at $\\tau={j256}$)")
    ax.plot(t512[9:], eff512[9:], lw=1.8, color="#E45756", label=f"512-bit (jump at $\\tau={j512}$)")
    ax.axvline(j256, color="#4C78A8", linestyle=":", lw=1.1)
    ax.axvline(j512, color="#E45756", linestyle=":", lw=1.1)
    ax.annotate(f"$\\Delta\\tau = {dj} \\approx 256 / \\log_2 3$", xy=((j256 + j512) / 2, 0.072),
                xytext=((j256 + j512) / 2, 0.073), fontsize=8.5, ha="center",
                bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="gray", alpha=0.9))
    ax.annotate("", xy=(j512, 0.068), xytext=(j256, 0.068),
                arrowprops=dict(arrowstyle="<->", color="black", lw=1.0))
    ax.set_xlabel("Iteration step $\\tau$")
    ax.set_ylabel("$\\|\\mathrm{Tri}(\\hat{T})\\|$ (eff_tri_norm)")
    ax.set_title("(c) Precision-dependent 2x jump: 256-bit vs 512-bit (base)")
    ax.legend(loc="lower right", fontsize=8.5)

    # (d) pr_im_frac, post-norm q_norm, and pre-norm raw scale norm_log2 (twin axis)
    ax = axes[1, 1]
    t_all = np.arange(10, 401)
    qn = np.array(tr["q_norm"])[10:]
    pim = np.array(tr["pr_im_frac"])[10:]
    nlog_512 = np.array(tr["norm_log2"])[10:]
    l1, = ax.plot(t_all, pim, lw=1.1, color="#E45756", alpha=0.82, label=f"512-bit pr_im_frac (locks @ $\\tau={j512}$)")
    l2, = ax.plot(t_all, qn, lw=1.2, color="#2E7D32", label=f"post-norm q_norm (min={qn.min():.4f})")
    ax.axhline(0.5, color="gray", linestyle=":", lw=0.9)
    ax.axvline(j512, color="#E45756", linestyle=":", lw=1.0)
    ax.set_xlabel("Iteration step $\\tau$")
    ax.set_ylabel("pr_im_frac / post-norm q_norm")
    ax.set_ylim(0, 1.18)

    ax2 = ax.twinx()
    l3, = ax2.plot(t_all, nlog_512, lw=0.9, color="#4C78A8", alpha=0.65, label="pre-norm raw norm_log2 (right axis)")
    ax2.set_ylabel("Pre-normalization norm_log2", color="#4C78A8")
    ax2.tick_params(axis="y", labelcolor="#4C78A8")
    ax2.grid(False)

    ax.legend(handles=[l1, l2, l3], loc="upper right", fontsize=7.5, framealpha=0.92)
    ax.set_title("(d) 45° lock, post-norm q_norm & pre-norm norm_log2 (512-bit)")

    fig.suptitle("Fig. 4: Series 1C — $q_B$ Projection, Pre/Post-Norm Scales & Precision-Dependent Event", fontsize=11.5, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.95])
    out = os.path.join(FIG_DIR, "fig4_s3_orbit_and_prec_split.png")
    fig.savefig(out)
    plt.close(fig)
    return out


def make_fig5(data: dict) -> str:
    s1d = data["series_1D"]
    dirs = ["100", "010", "110", "340", "111"]
    dir_lbls = ["(1,0,0)\naxis", "(0,1,0)\naxis", "(1,1,0)\nface-diag", "(3,4,0)\noff-axis", "(1,1,1)\nbody-diag"]
    amps = [("weak", "$\\epsilon=0.08$ (weak)", "#4C78A8"),
            ("base", "$\\epsilon=0.16$ (base)", "#F58518"),
            ("strong", "$\\epsilon=0.32$ (strong)", "#E45756")]
    max_d256 = max(v["d256_R_tau200"] for v in s1d.values())

    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.6))

    ax = axes[0]
    x = np.arange(len(dirs))
    w = 0.25
    for idx, (ap, lbl, col) in enumerate(amps):
        vals = [s1d[f"{ap}_v_{d}"]["prec512"]["tau200"]["R"] for d in dirs]
        ax.bar(x + (idx - 1) * w, vals, width=w, color=col, edgecolor="black", lw=0.5, label=lbl)
    r_110_s = s1d["strong_v_110"]["prec512"]["tau200"]["R"]
    ax.annotate("Anisotropy reversal:\n$R(110) > R(100)$", xy=(2 + w, r_110_s), xytext=(2.65, r_110_s * 0.94),
                fontsize=8, color="#B22222", arrowprops=dict(arrowstyle="->", color="#B22222", lw=0.9))
    ax.set_xticks(x)
    ax.set_xticklabels(dir_lbls)
    ax.set_ylabel("Background distortion norm $R$ ($\\tau=200$)")
    ax.set_title("(a) Lattice anisotropy & strong-amplitude reversal")
    ax.legend(loc="upper left", fontsize=8.5)

    ax = axes[1]
    d1 = [s1d[f"strong_v_{d}"]["prec512"]["prof200"]["d_B1"] for d in dirs]
    d2 = [s1d[f"strong_v_{d}"]["prec512"]["prof200"]["d_B2"] for d in dirs]
    d3 = [s1d[f"strong_v_{d}"]["prec512"]["prof200"]["d_B3"] for d in dirs]
    ax.bar(x - w, d1, width=w, color="#4C78A8", edgecolor="black", lw=0.5, label="$d_{B1}$")
    ax.bar(x, d2, width=w, color="#F58518", edgecolor="black", lw=0.5, label="$d_{B2}$")
    ax.bar(x + w, d3, width=w, color="#54A24B", edgecolor="black", lw=0.5, label="$d_{B3}$")
    ax.axhline(0.0, color="black", lw=0.8)
    d1_340 = s1d["strong_v_340"]["prec512"]["prof200"]["d_B1"]
    ax.annotate(f"Sign flip\n({d1_340:.4f})", xy=(3 - w, d1_340), xytext=(2.02, d1_340 - 0.011),
                fontsize=8, color="#4C78A8", arrowprops=dict(arrowstyle="->", color="#4C78A8", lw=0.9))
    ax.set_xticks(x)
    ax.set_xticklabels(dir_lbls)
    ax.set_ylabel("Axis distortion $d_{Bk} = 1 - \\mathrm{diag}_{Bk}$ ($\\tau=200$)")
    ax.set_ylim(-0.048, 0.19)
    ax.set_title("(b) 3-axis components at strong amplitude ($\\epsilon=0.32$)")
    ax.legend(loc="upper left", fontsize=8.5)

    fig.suptitle(f"Fig. 5: Series 1D — 3-Axis Vector Symmetry ($S_3$) & Lattice Anisotropy (max 256/512-bit diff = {max_d256:.1e})", fontsize=11.5, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.93])
    out = os.path.join(FIG_DIR, "fig5_3axis_anisotropy.png")
    fig.savefig(out)
    plt.close(fig)
    return out


def main():
    with open(SUMMARY_PATH, "r", encoding="utf-8") as f:
        data = json.load(f)
    outs = [
        make_fig1(data),
        make_fig2(data),
        make_fig3(data),
        make_fig4(data),
        make_fig5(data),
    ]
    for p in outs:
        print("Saved:", p)


if __name__ == "__main__":
    main()
