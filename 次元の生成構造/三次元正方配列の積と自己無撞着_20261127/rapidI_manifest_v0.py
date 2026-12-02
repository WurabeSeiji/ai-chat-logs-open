#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Rapid Report I: manifest generator (environment & SHA256 of programs, logs, data, figures).
Usage: /usr/bin/python3 rapidI_manifest_v0.py
"""
import datetime
import hashlib
import pathlib
import platform
import subprocess

HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / "results" / "rapidI_manifest_v0.txt"

GROUPS = [
    (
        "programs: verifications O-Y",
        [
            "tri_loop_54d_simultaneous_sm_gen_v0.py",
            "tri_loop_54d_kappa_bifurcation_07_v0.py",
            "tri_loop_coupled_o8K_54d_dynamics_v0.py",
            "tri_loop_coupled_matter_wall_K1_5_v0.py",
            "tri_loop_coupled_exact_closure_audit_v0.py",
            "tri_loop_K3_exact_survival_window_v0.py",
            "tri_loop_electron_photon_2body_readout_v0.py",
            "tri_loop_4forces_2body_Kscaling_v0.py",
            "tri_loop_em_projected_vertex_K_v0.py",
            "tri_loop_mshell_scale_selection_v0.py",
            "tri_loop_alpha_routes_and_wall_limit_v0.py",
        ],
    ),
    (
        "programs: audit, plotting, manifest",
        [
            "tri_loop_rapidI_independent_audit_v0.py",
            "plot_rapidI_figures_v0.py",
            "rapidI_manifest_v0.py",
        ],
    ),
    (
        "programs: dependent modules",
        [
            "bm_product_algebra_tables_v0.py",
            "hexagon_exp6_54d_kappa_v0.py",
            "hexagon_exp10_54d_symmetry_restricted_v0.py",
            "tri_loop_large_crystal_v0.py",
        ],
    ),
    (
        "logs: verifications O-Y & audit",
        [
            "results/tri_loop_54d_simultaneous_sm_gen_v0.txt",
            "results/tri_loop_54d_kappa_bifurcation_07_v0.txt",
            "results/tri_loop_coupled_o8K_54d_dynamics_v0.txt",
            "results/tri_loop_coupled_matter_wall_K1_5_v0.txt",
            "results/tri_loop_coupled_exact_closure_audit_v0.txt",
            "results/tri_loop_K3_exact_survival_window_v0.txt",
            "results/tri_loop_electron_photon_2body_readout_v0.txt",
            "results/tri_loop_4forces_2body_Kscaling_v0.txt",
            "results/tri_loop_em_projected_vertex_K_v0.txt",
            "results/tri_loop_mshell_scale_selection_v0.txt",
            "results/tri_loop_alpha_routes_and_wall_limit_v0.txt",
            "results/tri_loop_rapidI_independent_audit_v0.txt",
        ],
    ),
    (
        "figure data",
        sorted(str(p.relative_to(HERE)) for p in (HERE / "results" / "rapidI_data").glob("*")),
    ),
    (
        "figures",
        [f"results/fig_rapidI_{i}_{lang}.png" for i in range(1, 7) for lang in ("en", "ja")],
    ),
]


def main():
    import numpy, scipy, sympy, matplotlib

    head = subprocess.run(
        ["git", "rev-parse", "HEAD"], cwd=HERE, capture_output=True, text=True
    ).stdout.strip()
    now = datetime.datetime.now().astimezone().strftime("%Y-%m-%d %H:%M:%S %z")
    lines = [
        "Rapid Report I: manifest (environment and SHA256 of programs, logs, data and figures)",
        f"written: {now}",
        f"python {platform.python_version()}  numpy {numpy.__version__}  scipy {scipy.__version__}  sympy {sympy.__version__}  matplotlib {matplotlib.__version__}",
        f"platform {platform.platform()}  machine {platform.machine()}",
        f"git HEAD {head}",
        "",
    ]
    missing = 0
    for title, rels in GROUPS:
        lines.append(f"[{title}]")
        for r in rels:
            p = HERE / r
            if not p.exists():
                lines.append(f"MISSING  {r}")
                missing += 1
                continue
            h = hashlib.sha256(p.read_bytes()).hexdigest()
            mt = datetime.datetime.fromtimestamp(p.stat().st_mtime).strftime("%Y-%m-%d %H:%M:%S")
            lines.append(f"{h}  {mt}  {r}")
        lines.append("")
    lines.append(f"missing files: {missing}")
    OUT.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"{OUT.relative_to(HERE)} | missing: {missing}")


if __name__ == "__main__":
    main()
