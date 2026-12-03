#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Rapid Report J Reproducibility Manifest Generator (SHA256 & missing-file audit).
Usage: /usr/bin/python3 rapidJ_manifest_v0.py
"""
import hashlib
import json
import pathlib

HERE = pathlib.Path(__file__).resolve().parent
OUT_TXT = HERE / "results" / "rapidJ_manifest_v0.txt"
OUT_JSON = HERE / "results" / "rapidJ_manifest_v0.json"

FILES = [
    # Core verification scripts (Z1-Z5) + shared base
    "hexagon_exp6_54d_kappa_v0.py",
    "tri_loop_114d_su5_5_10_yukawa_map_v0.py",
    "tri_loop_114d_4var_exact_and_casimir_theorem_v0.py",
    "tri_loop_negative_c3_finite_hierarchy_fp_v0.py",
    "tri_loop_114d_sm_breaking_freeze_v0.py",
    "tri_loop_122d_su5_su3f_yukawa_closure_v0.py",
    # Independent audit, plotting, and manifest scripts
    "tri_loop_rapidJ_independent_audit_v0.py",
    "plot_rapidJ_figures_v0.py",
    "rapidJ_manifest_v0.py",
    # Raw execution logs (Z1-Z5 + audit)
    "results/tri_loop_114d_su5_5_10_yukawa_map_v0.txt",
    "results/tri_loop_114d_4var_exact_and_casimir_theorem_v0.txt",
    "results/tri_loop_negative_c3_finite_hierarchy_fp_v0.txt",
    "results/tri_loop_114d_sm_breaking_freeze_v0.txt",
    "results/tri_loop_122d_su5_su3f_yukawa_closure_v0.txt",
    "results/tri_loop_rapidJ_independent_audit_v0.txt",
    # Structured figure data
    "results/rapidJ_data/fig1_casimir_selection.csv",
    "results/rapidJ_data/fig2_114d_fixed_points.csv",
    "results/rapidJ_data/fig3a_2root_obstruction.csv",
    "results/rapidJ_data/fig3b_3gen_plateau_trajectories.csv",
    "results/rapidJ_data/fig4_114d_pure10_sm_breaking.csv",
    "results/rapidJ_data/fig4_114d_pure10_control_nobreak.csv",
    "results/rapidJ_data/fig5_114d_full_sm_breaking_ckm.csv",
    "results/rapidJ_data/fig5_114d_control_nobreak.csv",
    "results/rapidJ_data/fig6_122d_su3f_summary.json",
    "results/rapidJ_data/rapidJ_audit_summary.json",
    # Figures (6 JA + 6 EN = 12 PNGs)
    "results/fig_rapidJ_1_ja.png",
    "results/fig_rapidJ_2_ja.png",
    "results/fig_rapidJ_3_ja.png",
    "results/fig_rapidJ_4_ja.png",
    "results/fig_rapidJ_5_ja.png",
    "results/fig_rapidJ_6_ja.png",
    "results/fig_rapidJ_1_en.png",
    "results/fig_rapidJ_2_en.png",
    "results/fig_rapidJ_3_en.png",
    "results/fig_rapidJ_4_en.png",
    "results/fig_rapidJ_5_en.png",
    "results/fig_rapidJ_6_en.png",
]


def sha256_file(p: pathlib.Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as fp:
        for chunk in iter(lambda: fp.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    entries = []
    missing = []
    for rel in FILES:
        p = HERE / rel
        if not p.exists():
            missing.append(rel)
        else:
            entries.append({
                "path": rel,
                "size_bytes": p.stat().st_size,
                "sha256": sha256_file(p),
            })
    lines = [
        "=" * 92,
        f"Rapid Report J Reproducibility Manifest (total files: {len(entries)}, missing files: {len(missing)})",
        "=" * 92,
    ]
    for e in entries:
        lines.append(f"{e['sha256']}  {e['size_bytes']:9d}  {e['path']}")
    if missing:
        lines.append("\nMISSING:")
        for m in missing:
            lines.append("  - " + m)
    OUT_TXT.write_text("\n".join(lines) + "\n", encoding="utf-8")
    OUT_JSON.write_text(json.dumps({"total": len(entries), "missing": missing, "files": entries}, indent=2), encoding="utf-8")
    print(f"Manifest written: total={len(entries)}, missing={len(missing)}")
    if missing:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
