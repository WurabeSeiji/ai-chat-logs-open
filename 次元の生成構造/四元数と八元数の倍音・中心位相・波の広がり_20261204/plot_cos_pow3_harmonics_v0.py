#!/usr/bin/env python3
"""
-180度から+180度までの位相直線上に、振幅1の cos(θ) と、
3のべき乗系列の倍音 (3^1, 3^2, ..., 3^100) を線形合成した波形
    F(θ) = sum_{k=0}^{100} cos(3^k * θ)
を高精度（任意精度整数による厳密な位相縮約）で計算し、SVGとして保存する。
"""

import math
import os
from fractions import Fraction

K_MAX = 100          # 3^1 .. 3^100 の100回合成（k=0 の基本波を含め計101波）
M_PRIME = 4001       # 素数分母（一般点グリッド：約8000点）
OUT_DIR = os.path.join(
    os.path.dirname(os.path.abspath(__file__)),
    "results",
)
OUT_SVG = os.path.join(OUT_DIR, "cos_pow3_harmonics_k100_v0.svg")


def verify_no_aliasing(m: int, k_max: int) -> int:
    """3^k mod (2m) が k=0..k_max で重複しないことを検証する。"""
    mod = 2 * m
    seen = set()
    val = 1 % mod
    for k in range(k_max + 1):
        if val in seen:
            raise RuntimeError(f"Aliasing detected at k={k} for mod={mod}")
        seen.add(val)
        val = (val * 3) % mod
    return len(seen)


def eval_pow3_cos_sum(p: int, q: int, k_max: int) -> tuple[float, float]:
    """
    θ = (p / q) * π に対して、
      base = cos(θ)
      total = sum_{k=0}^{k_max} cos(3^k * θ)
    を任意精度整数の剰余 (p * 3^k) mod (2q) で厳密に位相縮約して計算する。
    """
    mod = 2 * q
    r = p % mod
    base = math.cos(math.pi * r / q)
    total = base
    for _ in range(k_max):
        r = (r * 3) % mod
        total += math.cos(math.pi * r / q)
    return base, total


def build_samples() -> list[tuple[float, float, float]]:
    """
    (deg, cos(θ), F(θ)) のソート済みリストを返す。
    一般点（素数分母 M_PRIME）と、3^m 分割点（m=1..4）をマージする。
    """
    verify_no_aliasing(M_PRIME, K_MAX)

    frac_points: set[Fraction] = set()
    # 一般点: j / M_PRIME (-1 <= j/M <= 1)
    for j in range(-M_PRIME, M_PRIME + 1):
        frac_points.add(Fraction(j, M_PRIME))

    # 3^m 分割の共鳴点 (m = 1, 2, 3, 4; 3^4 = 81 分割)
    for m in range(1, 5):
        denom = 3 ** m
        for j in range(-denom, denom + 1):
            frac_points.add(Fraction(j, denom))

    sorted_fracs = sorted(frac_points)
    samples: list[tuple[float, float, float]] = []
    for f in sorted_fracs:
        p, q = f.numerator, f.denominator
        deg = 180.0 * p / q
        base, total = eval_pow3_cos_sum(p, q, K_MAX)
        samples.append((deg, base, total))
    return samples


def polyline_points(
    samples: list[tuple[float, float, float]],
    x0: float,
    y0: float,
    w: float,
    h: float,
    ymin: float,
    ymax: float,
    val_idx: int,
    scale: float = 1.0,
) -> str:
    pts = []
    inv_yr = 1.0 / (ymax - ymin)
    for deg, base, total in samples:
        v = (base if val_idx == 1 else total) * scale
        x = x0 + (deg + 180.0) / 360.0 * w
        y = y0 + (ymax - v) * inv_yr * h
        pts.append(f"{x:.2f},{y:.2f}")
    return " ".join(pts)


def render_svg(samples: list[tuple[float, float, float]], out_path: str) -> None:
    W, H = 1120, 760
    ML, MR = 76, 36
    PW = W - ML - MR

    # 2 パネル配置
    # 上段: 生の線形合成 F(θ) (範囲 -110..+110) + 振幅1の cos(θ)
    # 下段: 1/101 正規化背景 F(θ)/101 + 振幅1の cos(θ) (範囲 -1.15..+1.15)
    panels = [
        {
            "title": "上段：生の線形合成  F(θ) = Σ_{k=0..100} cos(3^k θ)（背景）と 振幅1の cos(θ)（前面・赤）",
            "y0": 72,
            "h": 285,
            "ymin": -112.0,
            "ymax": 112.0,
            "yticks": [-100, -50, 0, 50, 100],
            "bg_scale": 1.0,
            "ylabel": "振幅（生値）",
            "bg_label": "背景: Σ_{k=0..100} cos(3^k θ)  [ピーク ±101]",
        },
        {
            "title": "下段：平均化スケール  F(θ)/101（背景）と 振幅1の cos(θ)（前面・赤）の形状比較",
            "y0": 420,
            "h": 285,
            "ymin": -1.15,
            "ymax": 1.15,
            "yticks": [-1.0, -0.5, 0.0, 0.5, 1.0],
            "bg_scale": 1.0 / (K_MAX + 1),
            "ylabel": "振幅（正規化）",
            "bg_label": "背景: (1/101) Σ_{k=0..100} cos(3^k θ)  [ピーク ±1]",
        },
    ]

    xticks = [-180, -120, -60, 0, 60, 120, 180]

    lines: list[str] = []
    lines.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" '
        f'viewBox="0 0 {W} {H}" style="background:#ffffff;font-family:-apple-system,BlinkMacSystemFont,Hiragino Sans,Meiryo,sans-serif;">'
    )
    lines.append(
        f'<text x="{W/2:.1f}" y="30" text-anchor="middle" font-size="17" font-weight="600" fill="#111827">'
        f'位相直線 [-180°, +180°] 上の cos(θ) と 3 のべき乗倍音系列 (k=0..100) の線形合成'
        f'</text>'
    )
    lines.append(
        f'<text x="{W/2:.1f}" y="50" text-anchor="middle" font-size="12" fill="#4b5563">'
        f'標本点数: {len(samples)}（素数分母 M={M_PRIME} の厳密位相縮約 ＋ 3^m 分割点 m=1..4）｜ 3^100 ≈ 5.15×10^47'
        f'</text>'
    )

    for idx, p in enumerate(panels):
        y0, ph = p["y0"], p["h"]
        ymin, ymax = p["ymin"], p["ymax"]
        clip_id = f"clip_{idx}"

        lines.append(f'<defs><clipPath id="{clip_id}"><rect x="{ML}" y="{y0}" width="{PW}" height="{ph}"/></clipPath></defs>')
        lines.append(
            f'<text x="{ML}" y="{y0 - 8}" font-size="13" font-weight="600" fill="#1f2937">{p["title"]}</text>'
        )
        # 枠
        lines.append(f'<rect x="{ML}" y="{y0}" width="{PW}" height="{ph}" fill="#f9fafb" stroke="#9ca3af" stroke-width="1"/>')

        # 縦グリッド・X軸目盛り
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

        # 横グリッド・Y軸目盛り
        for yt in p["yticks"]:
            y = y0 + (ymax - yt) / (ymax - ymin) * ph
            stroke = "#6b7280" if yt == 0 else "#e5e7eb"
            sw = "1.1" if yt == 0 else "1"
            dash = "" if yt == 0 else ' stroke-dasharray="3,3"'
            lines.append(f'<line x1="{ML}" y1="{y:.2f}" x2="{ML+PW}" y2="{y:.2f}" stroke="{stroke}" stroke-width="{sw}"{dash}/>')
            lbl = f"{yt:+.1f}" if isinstance(yt, float) and yt != 0 else (f"{yt:+d}" if yt != 0 else "0")
            lines.append(f'<text x="{ML-8}" y="{y+4:.2f}" text-anchor="end" font-size="11.5" fill="#374151">{lbl}</text>')

        # Y軸ラベル
        lines.append(
            f'<text x="20" y="{y0 + ph/2:.1f}" text-anchor="middle" font-size="12" fill="#374151" '
            f'transform="rotate(-90 20 {y0 + ph/2:.1f})">{p["ylabel"]}</text>'
        )

        # 背景：3^k 倍音合成
        bg_pts = polyline_points(samples, ML, y0, PW, ph, ymin, ymax, 2, p["bg_scale"])
        lines.append(
            f'<polyline clip-path="url(#{clip_id})" fill="none" stroke="#2563eb" stroke-width="0.85" '
            f'stroke-opacity="0.72" points="{bg_pts}"/>'
        )

        # 前面：振幅1の cos(θ)
        cos_pts = polyline_points(samples, ML, y0, PW, ph, ymin, ymax, 1, 1.0)
        lines.append(
            f'<polyline clip-path="url(#{clip_id})" fill="none" stroke="#dc2626" stroke-width="2.2" '
            f'points="{cos_pts}"/>'
        )

        # 凡例ボックス（右上）
        lx = ML + PW - 315
        ly = y0 + 10
        lines.append(f'<rect x="{lx}" y="{ly}" width="305" height="44" rx="4" fill="#ffffff" fill-opacity="0.90" stroke="#d1d5db" stroke-width="1"/>')
        lines.append(f'<line x1="{lx+10}" y1="{ly+15}" x2="{lx+34}" y2="{ly+15}" stroke="#2563eb" stroke-width="1.5"/>')
        lines.append(f'<text x="{lx+42}" y="{ly+19}" font-size="11" fill="#1f2937">{p["bg_label"]}</text>')
        lines.append(f'<line x1="{lx+10}" y1="{ly+33}" x2="{lx+34}" y2="{ly+33}" stroke="#dc2626" stroke-width="2.4"/>')
        lines.append(f'<text x="{lx+42}" y="{ly+37}" font-size="11" fill="#1f2937">前面: 振幅 1 の cos(θ)</text>')

    lines.append(
        f'<text x="{W/2:.1f}" y="{H - 16}" text-anchor="middle" font-size="12" fill="#374151">'
        f'位相 θ（度）'
        f'</text>'
    )
    lines.append("</svg>")

    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    with open(out_path, "w", encoding="utf-8") as f:
        f.write("\n".join(lines))


def main() -> None:
    samples = build_samples()
    render_svg(samples, OUT_SVG)

    # 代表点の数値を標準出力へ確認表示
    key_degs = [-180.0, -120.0, -60.0, -20.0, 0.0, 20.0, 60.0, 120.0, 180.0]
    by_deg = {round(d, 6): (b, t) for d, b, t in samples}
    vals = [t for _, _, t in samples]
    # 一般点（3^m 分割点を除いた近似統計）
    mean_v = sum(vals) / len(vals)
    std_v = math.sqrt(sum((v - mean_v) ** 2 for v in vals) / len(vals))

    print(f"Saved SVG: {OUT_SVG}")
    print(f"Total samples: {len(samples)}")
    print(f"F(theta) min={min(vals):.4f}, max={max(vals):.4f}, mean={mean_v:.4f}, std={std_v:.4f}")
    print("Key points (deg | cos(theta) | F(theta) | F(theta)/101):")
    for kd in key_degs:
        b, t = by_deg[round(kd, 6)]
        print(f"  {kd:+7.1f}° | {b:+8.4f} | {t:+10.4f} | {t/(K_MAX+1):+8.4f}")


if __name__ == "__main__":
    main()
