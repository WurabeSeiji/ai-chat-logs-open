#!/usr/bin/env python3
"""
-180度から+180度までの位相直線上に、
  - 基本波: cos(θ)
  - 1, 3, 9, 27, 81 の線形合成: F(θ) = Σ_{k=0..4} cos(3^k θ)
  - 包絡線:
      (1) 解析信号（複素波 Z(θ) = Σ e^{i 3^k θ}）の包絡線 ±|Z(θ)|
      (2) 最高次 cos(81θ) に対する上下包絡線 F_{1..27}(θ) ± 1
をプロットし、SVGとして保存する。
"""

import math
import os

FREQS = [1, 3, 9, 27, 81]
N_STEPS = 7200  # 0.05度刻み（81次波の1周期あたり約89点）
OUT_DIR = os.path.join(
    os.path.dirname(os.path.abspath(__file__)),
    "results",
)
OUT_SVG = os.path.join(OUT_DIR, "cos_pow3_harmonics_k4_v0.svg")


def build_samples():
    """
    各点で (deg, cos1, F_all, env_amp, env_up, env_lo) を返す。
    """
    samples = []
    for i in range(N_STEPS + 1):
        deg = -180.0 + 360.0 * i / N_STEPS
        rad = math.radians(deg)
        c1 = math.cos(rad)
        re = 0.0
        im = 0.0
        f_low = 0.0
        for m in FREQS:
            c = math.cos(m * rad)
            s = math.sin(m * rad)
            re += c
            im += s
            if m != 81:
                f_low += c
        amp = math.hypot(re, im)
        samples.append((deg, c1, re, amp, f_low + 1.0, f_low - 1.0))
    return samples


def polyline_pts(samples, x0, y0, w, h, ymin, ymax, getter):
    inv_yr = 1.0 / (ymax - ymin)
    pts = []
    for s in samples:
        deg = s[0]
        v = getter(s)
        x = x0 + (deg + 180.0) / 360.0 * w
        y = y0 + (ymax - v) * inv_yr * h
        pts.append(f"{x:.2f},{y:.2f}")
    return " ".join(pts)


def render_svg(samples, out_path):
    W, H = 1140, 820
    ML, MR = 76, 36
    PW = W - ML - MR
    xticks = [-180, -120, -60, 0, 60, 120, 180]

    panels = [
        {
            "title": "上段：生の線形合成 F(θ) = Σ_{m∈{1,3,9,27,81}} cos(mθ) と 2 種類の包絡線、基本波 cos(θ)",
            "y0": 78,
            "h": 310,
            "ymin": -5.6,
            "ymax": 5.6,
            "yticks": [-5, -4, -3, -2, -1, 0, 1, 2, 3, 4, 5],
            "scale": 1.0,
            "ylabel": "振幅（生値）",
            "show_local_band": True,
        },
        {
            "title": "下段：平均化スケール F(θ)/5 と複素包絡線 ±|Z(θ)|/5、基本波 cos(θ) の比較",
            "y0": 456,
            "h": 300,
            "ymin": -1.18,
            "ymax": 1.18,
            "yticks": [-1.0, -0.5, 0.0, 0.5, 1.0],
            "scale": 1.0 / len(FREQS),
            "ylabel": "振幅（1/5 正規化）",
            "show_local_band": False,
        },
    ]

    lines = []
    lines.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" '
        f'viewBox="0 0 {W} {H}" style="background:#ffffff;font-family:-apple-system,BlinkMacSystemFont,Hiragino Sans,Meiryo,sans-serif;">'
    )
    lines.append(
        f'<text x="{W/2:.1f}" y="30" text-anchor="middle" font-size="17" font-weight="600" fill="#111827">'
        f'位相直線 [-180°, +180°] 上の cos(θ) と 1, 3, 9, 27, 81 倍音の線形合成および包絡線'
        f'</text>'
    )
    lines.append(
        f'<text x="{W/2:.1f}" y="50" text-anchor="middle" font-size="12" fill="#4b5563">'
        f'F(θ) = cos(θ) + cos(3θ) + cos(9θ) + cos(27θ) + cos(81θ) ｜ 複素包絡線 |Z(θ)| = |Σ e^(imθ)| ｜ 局所上下包絡線 F_(1..27)(θ) ± 1'
        f'</text>'
    )

    for idx, p in enumerate(panels):
        y0, ph = p["y0"], p["h"]
        ymin, ymax = p["ymin"], p["ymax"]
        sc = p["scale"]
        clip_id = f"clip_{idx}"

        lines.append(f'<defs><clipPath id="{clip_id}"><rect x="{ML}" y="{y0}" width="{PW}" height="{ph}"/></clipPath></defs>')
        lines.append(
            f'<text x="{ML}" y="{y0 - 9}" font-size="13" font-weight="600" fill="#1f2937">{p["title"]}</text>'
        )
        lines.append(f'<rect x="{ML}" y="{y0}" width="{PW}" height="{ph}" fill="#f9fafb" stroke="#9ca3af" stroke-width="1"/>')

        # X グリッド
        for deg in xticks:
            x = ML + (deg + 180.0) / 360.0 * PW
            stroke = "#6b7280" if deg == 0 else "#e5e7eb"
            sw = "1.1" if deg == 0 else "1"
            dash = "" if deg == 0 else ' stroke-dasharray="3,3"'
            lines.append(f'<line x1="{x:.2f}" y1="{y0}" x2="{x:.2f}" y2="{y0+ph}" stroke="{stroke}" stroke-width="{sw}"{dash}/>')
            lines.append(
                f'<text x="{x:.2f}" y="{y0+ph+18}" text-anchor="middle" font-size="11.5" fill="#374151">{deg:+d}°</text>'
                if deg != 0 else
                f'<text x="{x:.2f}" y="{y0+ph+18}" text-anchor="middle" font-size="11.5" fill="#111827" font-weight="600">0°</text>'
            )

        # Y グリッド
        for yt in p["yticks"]:
            y = y0 + (ymax - yt) / (ymax - ymin) * ph
            stroke = "#6b7280" if yt == 0 else "#e5e7eb"
            sw = "1.1" if yt == 0 else "1"
            dash = "" if yt == 0 else ' stroke-dasharray="3,3"'
            lines.append(f'<line x1="{ML}" y1="{y:.2f}" x2="{ML+PW}" y2="{y:.2f}" stroke="{stroke}" stroke-width="{sw}"{dash}/>')
            lbl = f"{yt:+.1f}" if isinstance(yt, float) and yt != 0 else (f"{yt:+d}" if yt != 0 else "0")
            lines.append(f'<text x="{ML-8}" y="{y+4:.2f}" text-anchor="end" font-size="11.5" fill="#374151">{lbl}</text>')

        lines.append(
            f'<text x="20" y="{y0 + ph/2:.1f}" text-anchor="middle" font-size="12" fill="#374151" '
            f'transform="rotate(-90 20 {y0 + ph/2:.1f})">{p["ylabel"]}</text>'
        )

        # 局所上下包絡帯 (F_{1..27} ± 1)（上段のみ）
        if p["show_local_band"]:
            up_pts = polyline_pts(samples, ML, y0, PW, ph, ymin, ymax, lambda s: s[4] * sc)
            lo_pts = polyline_pts(samples, ML, y0, PW, ph, ymin, ymax, lambda s: s[5] * sc)
            lines.append(
                f'<polyline clip-path="url(#{clip_id})" fill="none" stroke="#d97706" stroke-width="1.2" '
                f'stroke-opacity="0.85" points="{up_pts}"/>'
            )
            lines.append(
                f'<polyline clip-path="url(#{clip_id})" fill="none" stroke="#d97706" stroke-width="1.2" '
                f'stroke-opacity="0.85" points="{lo_pts}"/>'
            )

        # 合成波形 F(θ)
        f_pts = polyline_pts(samples, ML, y0, PW, ph, ymin, ymax, lambda s: s[2] * sc)
        lines.append(
            f'<polyline clip-path="url(#{clip_id})" fill="none" stroke="#2563eb" stroke-width="0.95" '
            f'stroke-opacity="0.72" points="{f_pts}"/>'
        )

        # 複素包絡線 ±|Z(θ)|
        ep_pts = polyline_pts(samples, ML, y0, PW, ph, ymin, ymax, lambda s: s[3] * sc)
        em_pts = polyline_pts(samples, ML, y0, PW, ph, ymin, ymax, lambda s: -s[3] * sc)
        lines.append(
            f'<polyline clip-path="url(#{clip_id})" fill="none" stroke="#059669" stroke-width="1.5" '
            f'stroke-dasharray="5,3" points="{ep_pts}"/>'
        )
        lines.append(
            f'<polyline clip-path="url(#{clip_id})" fill="none" stroke="#059669" stroke-width="1.5" '
            f'stroke-dasharray="5,3" points="{em_pts}"/>'
        )

        # 基本波 cos(θ)
        c1_pts = polyline_pts(samples, ML, y0, PW, ph, ymin, ymax, lambda s: s[1])
        lines.append(
            f'<polyline clip-path="url(#{clip_id})" fill="none" stroke="#dc2626" stroke-width="2.2" '
            f'points="{c1_pts}"/>'
        )

        # 凡例
        lx = ML + PW - 318
        ly = y0 + 8
        lh = 76 if p["show_local_band"] else 60
        lines.append(f'<rect x="{lx}" y="{ly}" width="310" height="{lh}" rx="4" fill="#ffffff" fill-opacity="0.92" stroke="#d1d5db" stroke-width="1"/>')
        row_y = ly + 15
        lines.append(f'<line x1="{lx+10}" y1="{row_y}" x2="{lx+34}" y2="{row_y}" stroke="#2563eb" stroke-width="1.5"/>')
        f_lbl = "F(θ) = Σ cos(3^k θ)  [k=0..4]" if sc == 1.0 else "F(θ)/5 = (1/5) Σ cos(3^k θ)"
        lines.append(f'<text x="{lx+42}" y="{row_y+4}" font-size="11" fill="#1f2937">{f_lbl}</text>')
        row_y += 17
        lines.append(f'<line x1="{lx+10}" y1="{row_y}" x2="{lx+34}" y2="{row_y}" stroke="#059669" stroke-width="1.6" stroke-dasharray="5,3"/>')
        e_lbl = "複素包絡線 ±|Z(θ)| = ±|Σ e^(i 3^k θ)|" if sc == 1.0 else "複素包絡線 ±|Z(θ)|/5"
        lines.append(f'<text x="{lx+42}" y="{row_y+4}" font-size="11" fill="#1f2937">{e_lbl}</text>')
        if p["show_local_band"]:
            row_y += 17
            lines.append(f'<line x1="{lx+10}" y1="{row_y}" x2="{lx+34}" y2="{row_y}" stroke="#d97706" stroke-width="1.4"/>')
            lines.append(f'<text x="{lx+42}" y="{row_y+4}" font-size="11" fill="#1f2937">局所上下包絡線 F_(1..27)(θ) ± 1</text>')
        row_y += 17
        lines.append(f'<line x1="{lx+10}" y1="{row_y}" x2="{lx+34}" y2="{row_y}" stroke="#dc2626" stroke-width="2.4"/>')
        lines.append(f'<text x="{lx+42}" y="{row_y+4}" font-size="11" fill="#1f2937">基本波: 振幅 1 の cos(θ)</text>')

    lines.append(
        f'<text x="{W/2:.1f}" y="{H - 16}" text-anchor="middle" font-size="12" fill="#374151">位相 θ（度）</text>'
    )
    lines.append("</svg>")

    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    with open(out_path, "w", encoding="utf-8") as f:
        f.write("\n".join(lines))


def main():
    samples = build_samples()
    render_svg(samples, OUT_SVG)
    print(f"Saved SVG: {OUT_SVG} (samples={len(samples)})")
    by_deg = {round(s[0], 4): s for s in samples}
    print("Key points (deg | cos(θ) | F(θ) | |Z(θ)| | F(θ)/5 | |Z(θ)|/5):")
    for kd in [-180.0, -120.0, -60.0, -20.0, 0.0, 20.0, 60.0, 120.0, 180.0]:
        _, c1, re, amp, _, _ = by_deg[kd]
        print(f"  {kd:+7.1f}° | {c1:+7.4f} | {re:+7.4f} | {amp:7.4f} | {re/5:+7.4f} | {amp/5:7.4f}")


if __name__ == "__main__":
    main()
