#!/usr/bin/env python3
"""
第 1 論文の現状の原稿に、作り直した図 23 枚（plot_paper1_figures_20261207.py の出力）を入れた「図挿入版」を作る（2026-12-07）。

- 原稿の本文・表・式は一切変えない。変えるのは図の行だけ。
  - 旧図 Fig. 1〜5（runs/paper1_s3_precision_v1/figures/ の 5 枚）の行を外す。
  - 新しい図 23 枚を、下の PLACEMENT に書いた節の位置（原稿中に 1 回だけ現れる文字列の直後）に入れる。
- 図の表題は図そのものの表題（plot_paper1_figures_20261207.py の suptitle）と同じ番号「図 X-Y」で書く。
  原稿本文が旧図の番号（Fig. 1〜5 とその枠 (a)〜(d)）で参照している箇所は、本文を変えないのでそのまま残る。
- 出力：
  ../../論文1_..._図挿入版_20261207.md（原稿と同じフォルダ）
  ../../論文1_..._図挿入版_20261207.html（pandoc で作る表示用。数式は MathJax）
"""
from __future__ import annotations

import hashlib
import os
import subprocess

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
PAPER_DIR = os.path.abspath(os.path.join(SCRIPT_DIR, "..", ".."))
SRC = os.path.join(PAPER_DIR, "論文1_八元数三角ループ積N64における単一局在状態の波形保存・強結合相転移・非対称移動および3軸異方性の定量観察_20261207.md")
OUT_MD = SRC.replace("_20261207.md", "_図挿入版_20261207.md")
OUT_HTML = OUT_MD.replace(".md", ".html")
FIG_REL = "unified_engine_v2/bigexp_v0_1/runs/paper1_s3_precision_v2/figures"

OLD_FIG_PREFIX = "![Fig. "  # 旧図 5 枚の行はこの文字列で始まる

# 図のファイル名 → 表題（図の中の表題と同じ番号）
CAPTIONS = {
    "fig2_1_initial_layout": "図 2-1：τ = 0 で、追加した状態と背景が外側の位置 (A, B, C) のどこにあるか（512 ビット）",
    "fig2_2_bg_generation": "図 2-2：背景を作った走行での、内側の 3 つの対のエネルギー（N = 64、O8×O8 ＋ 種 (0,1,0) = 1/10000）",
    "fig2_3_precision_range": "図 2-3：256 ビットと 512 ビットの比較（系列 1C、13 条件）",
    "fig3_1_stages_survival": "図 3-1：4 段階の状態を置いたあとの経過（系列 1A、振幅 3 通り、2 精度）",
    "fig3_2_real_amplitude_sweep": "図 3-2：実部だけで置いた H4 の状態、振幅 25 通り（系列 1B、τ = 100、512 ビット）",
    "fig3_3_sweep_checks": "図 3-3：系列 1B の確かめ（25 通り）",
    "fig4_1_readout_method": "図 4-1：スライスの長さの 2 通りの読み方（基準条件、512 ビット）",
    "fig4_2_readout_check_tau0": "図 4-2：τ = 0 の位相の読出しと初期値の式の比較（系列 1C）",
    "fig4_3_block_maps": "図 4-3：追加した状態のある位置（基準条件、512 ビット）",
    "fig4_4_block_timeseries": "図 4-4：位置ごとの長さと位相の経過（基準条件、512 ビット）",
    "fig4_5_blocks_all_conditions": "図 4-5：位置ごとの読出しの、13 条件のまとめ（系列 1C、512 ビット）",
    "fig5_1_orbit_spread": "図 5-1：軌道の広がる方向の数（系列 1C、偶数歩、512 ビット）",
    "fig5_2_orbits": "図 5-2：s_1 の軌道（系列 1C、13 条件、512 ビット）",
    "fig6_1_phase_vs_amplitude": "図 6-1：一様な背景に対して読んだスライスの位相の変化 — 振幅を変える（系列 1C、512 ビット）",
    "fig6_2_phase_vs_ratio": "図 6-2：一様な背景に対して読んだスライスの位相の変化 — 実部と虚部の比を変える（系列 1C、512 ビット）",
    "fig6_3_phase_vs_phi0": "図 6-3：一様な背景に対して読んだスライスの位相の変化 — φ0 を変える（系列 1C、512 ビット）",
    "fig6_4_pitch": "図 6-4：2 歩ごとの位相の進み（系列 1C、512 ビット）",
    "fig6_5_imag_direction": "図 6-5：虚部を入れる向きを変えた 4 例（参考：12/6 の別の走行 h4_asym_imag_v1、512 ビット）",
    "fig7_1_step_size_and_long_run": "図 7-1：位相の 1 歩の変化の大きさと、τ = 4,000 までの値（系列 1C）",
    "fig7_2_bg_ratio_and_phase": "図 7-2：背景の辺の比と、スライス 1 の位相を同じ歩で並べる（系列 1C、512 ビット）",
    "fig8_1_three_axis": "図 8-1：置く向き 5 通り × 振幅 3 通りでの背景の値（系列 1D、512 ビット）",
    "fig9_1_large_amplitude": "図 9-1：振幅が最も大きい条件と基準条件（系列 1C、512 ビット）",
    "fig9_2_large_n": "図 9-2：大きさ N を変えた保存済みの走行（12/4〜12/6 の走行）",
}

# (原稿中に 1 回だけ現れる文字列, その直後に入れる図)
PLACEMENT = [
    ("- **複素積の仕様**：", ["fig2_3_precision_range"]),
    ("を構成する（$\\|H_{\\mathrm{unit}}\\|_F = 1$、$\\mathrm{nz}(H_{\\mathrm{unit}}) = 512$）。", ["fig2_2_bg_generation"]),
    ("単位方向ベクトルは $\\boldsymbol{v}", ["fig2_1_initial_layout"]),
    ("4. **3 軸歪みベクトル（Series 1D）**", ["fig4_1_readout_method", "fig4_2_readout_check_tau0"]),
    ("*Table 1: Series 1A", ["fig3_1_stages_survival"]),
    ("*Table 2: Series 1B", ["fig3_2_real_amplitude_sweep", "fig3_3_sweep_checks"]),
    ("*Table 3: Series 1C", ["fig4_3_block_maps", "fig4_4_block_timeseries", "fig4_5_blocks_all_conditions",
                             "fig6_1_phase_vs_amplitude", "fig6_2_phase_vs_ratio", "fig6_3_phase_vs_phi0", "fig6_4_pitch",
                             "fig7_1_step_size_and_long_run", "fig7_2_bg_ratio_and_phase"]),
    ("とも整合する。", ["fig6_5_imag_direction"]),
    ("*Table 4: 256 ビット対 512 ビット", ["fig5_1_orbit_spread", "fig5_2_orbits"]),
    ("*Table 5: Series 1D", ["fig8_1_three_axis"]),
    ("*Table 6: 不採用", ["fig9_1_large_amplitude", "fig9_2_large_n"]),
]


def sha256(p: str) -> str:
    with open(p, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def main() -> None:
    lines = open(SRC, encoding="utf-8").read().split("\n")
    n_old = sum(1 for ln in lines if ln.startswith(OLD_FIG_PREFIX))
    if n_old != 5:
        raise SystemExit(f"旧図の行が {n_old} 本（5 本のはず）")
    lines = [ln for ln in lines if not ln.startswith(OLD_FIG_PREFIX)]
    used = []
    for anchor, figs in PLACEMENT:
        hits = [i for i, ln in enumerate(lines) if anchor in ln]
        if len(hits) != 1:
            raise SystemExit(f"目印 {anchor!r} が {len(hits)} 回（1 回のはず）")
        block = [""]
        for f in figs:
            path = os.path.join(PAPER_DIR, FIG_REL, f + ".png")
            if not os.path.exists(path):
                raise SystemExit(f"図がない：{path}")
            block += [f"![{CAPTIONS[f]}]({FIG_REL}/{f}.png)", ""]
            used.append(f)
        lines[hits[0] + 1:hits[0] + 1] = block
    if sorted(used) != sorted(CAPTIONS):
        raise SystemExit("入れた図と表題の一覧が一致しない")
    note = ["", "> **図挿入版（2026-12-07）**：原稿の本文・表は変えず、図だけを作り直した 23 枚に入れ替えた版。"
            "本文中の「Fig. 1〜5」とその枠 (a)〜(d) は旧図の番号のまま残っている。"
            f"作成：`unified_engine_v2/bigexp_v0_1/{os.path.basename(__file__)}`、元の原稿の sha256 `{sha256(SRC)[:16]}`。", ""]
    lines[1:1] = note
    with open(OUT_MD, "w", encoding="utf-8") as f:
        f.write("\n".join(lines))
    css = os.path.join(SCRIPT_DIR, "paper_view_20261207.css")
    with open(css, "w", encoding="utf-8") as f:
        f.write("body{max-width:1100px;margin:2em auto;padding:0 1.5em;font-family:'Hiragino Sans',sans-serif;line-height:1.7}"
                "img{max-width:100%;border:1px solid #ddd}figure{margin:1.5em 0}figcaption{font-size:0.92em;color:#333;margin-top:.3em}"
                "table{border-collapse:collapse;font-size:0.85em;margin:1em 0}td,th{border:1px solid #bbb;padding:3px 6px}"
                "blockquote{background:#f6f6f6;border-left:4px solid #999;margin:1em 0;padding:.5em 1em}code{font-size:0.9em}")
    subprocess.run(["pandoc", OUT_MD, "-s", "--mathjax", "--resource-path", PAPER_DIR, "-c", css,
                    "--metadata", "title=第 1 論文（現状の案・図挿入版）", "-o", OUT_HTML], check=True, cwd=PAPER_DIR)
    print("Saved ->", OUT_MD)
    print("Saved ->", OUT_HTML)
    print("figures inserted:", len(used))


if __name__ == "__main__":
    main()
