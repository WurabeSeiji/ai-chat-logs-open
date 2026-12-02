#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
速報 H の再現の手順と記録。このスクリプトは計算をしない。今あるファイルの SHA256 と実行環境を
results/rapidH_manifest_v0.txt に書くだけである。

再現の手順（どれも単独で実行できる。作業フォルダで実行する）
  1. 検証 A〜N（14 本、乱数なし）。それぞれ results/<名前>.txt にログを書く。
       python3 tri_loop_2body_vertex_o8_v0.py              （A、約 40 秒）
       python3 tri_loop_2body_vertex_shells_v0.py          （B）
       python3 tri_loop_2body_vertex_54d_v0.py             （C）
       python3 tri_loop_54d_yukawa_matrix_map_v0.py        （D）
       python3 tri_loop_54d_saddle_hierarchy_v0.py         （E）
       python3 tri_loop_54d_kappa1_kappa2_phases_v0.py     （F）
       python3 tri_loop_coupled_multishell_54d_v0.py       （G）
       python3 tri_loop_42d_sm_matrix_map_v0.py            （H）
       python3 tri_loop_multishell_critical_Kc_v0.py       （I）
       python3 tri_loop_sm_QL_coexistence_v0.py            （J）
       python3 tri_loop_54d_su5_to_sm_breaking_v0.py       （K）
       python3 tri_loop_o8_multishell_dynamics_v0.py       （L）
       python3 tri_loop_o8_2step_and_coupled_lock_v0.py    （M）
       python3 tri_loop_o8_higherK_dynamics_v0.py          （N）
  2. 独立検算と図のデータ（部分ごと。logs は 1 の C・H・J・K のログを読むので、1 の後に実行する）。
       python3 tri_loop_rapidH_independent_audit_v0.py blocks
       python3 tri_loop_rapidH_independent_audit_v0.py multishell     （約 7 分）
       python3 tri_loop_rapidH_independent_audit_v0.py map54
       python3 tri_loop_rapidH_independent_audit_v0.py fixed
       python3 tri_loop_rapidH_independent_audit_v0.py logs
  3. 作図（results/rapidH_data/ だけを読む。計算はしない）。
       python3 plot_rapidH_figures_v0.py
  4. 記録。
       python3 rapidH_manifest_v0.py

注意：ログの中の経過時間の行と、機械精度（1e-13 以下）の誤差の値は実行ごとに変わる。
      奇数殻の滞在が終わる段数も丸め誤差がきっかけなので実行ごとに変わりうる。
      そのためログ・一部のデータ・図の SHA256 は実行ごとに変わりうる。本文はそれより上の桁だけを使う。
"""
import glob
import hashlib
import os
import platform
import subprocess
import sys
import time

os.chdir(os.path.dirname(os.path.abspath(__file__)))
OUT = "results/rapidH_manifest_v0.txt"
VERIF = ["tri_loop_2body_vertex_o8_v0", "tri_loop_2body_vertex_shells_v0", "tri_loop_2body_vertex_54d_v0",
         "tri_loop_54d_yukawa_matrix_map_v0", "tri_loop_54d_saddle_hierarchy_v0", "tri_loop_54d_kappa1_kappa2_phases_v0",
         "tri_loop_coupled_multishell_54d_v0", "tri_loop_42d_sm_matrix_map_v0", "tri_loop_multishell_critical_Kc_v0",
         "tri_loop_sm_QL_coexistence_v0", "tri_loop_54d_su5_to_sm_breaking_v0", "tri_loop_o8_multishell_dynamics_v0",
         "tri_loop_o8_2step_and_coupled_lock_v0", "tri_loop_o8_higherK_dynamics_v0"]
OWN = ["tri_loop_rapidH_independent_audit_v0.py", "plot_rapidH_figures_v0.py", "rapidH_manifest_v0.py"]
DEPS = ["bm_product_algebra_tables_v0.py", "hexagon_exp6_54d_kappa_v0.py",
        "hexagon_exp10_54d_symmetry_restricted_v0.py", "tri_loop_large_crystal_v0.py"]
GROUPS = ["blocks", "multishell", "map54", "fixed", "logs"]


def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for blk in iter(lambda: f.read(1 << 20), b""):
            h.update(blk)
    return h.hexdigest()


def section(lines, title, files):
    lines.append("")
    lines.append(f"[{title}]")
    for f in files:
        if os.path.exists(f):
            mt = time.strftime("%Y-%m-%d %H:%M:%S", time.localtime(os.path.getmtime(f)))
            lines.append(f"{sha(f)}  {mt}  {f}")
        else:
            lines.append(f"{'MISSING':64s}  {'':19s}  {f}")


def main():
    import numpy, scipy, sympy, matplotlib
    lines = ["Rapid Report H: manifest (environment and SHA256 of programs, logs, data and figures)",
             f"written: {time.strftime('%Y-%m-%d %H:%M:%S %z')}",
             f"python {sys.version.split()[0]}  numpy {numpy.__version__}  scipy {scipy.__version__}  "
             f"sympy {sympy.__version__}  matplotlib {matplotlib.__version__}",
             f"platform {platform.platform()}  machine {platform.machine()}",
             "git HEAD " + subprocess.run(["git", "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()]
    section(lines, "programs: verifications A-N", [f"{s}.py" for s in VERIF])
    section(lines, "programs: audit, plotting, manifest", OWN)
    section(lines, "programs: dependent modules", DEPS)
    section(lines, "logs: verifications A-N", [f"results/{s}.txt" for s in VERIF])
    section(lines, "logs: audit", [f"results/tri_loop_rapidH_independent_audit_v0_{g}.txt" for g in GROUPS])
    section(lines, "figure data", sorted(glob.glob("results/rapidH_data/*")))
    section(lines, "figures", sorted(glob.glob("results/fig_rapidH_*.png")))
    missing = [l for l in lines if l.startswith("MISSING")]
    lines.append("")
    lines.append(f"missing files: {len(missing)}")
    with open(OUT, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    print(OUT, "| missing:", len(missing))


if __name__ == "__main__":
    main()
