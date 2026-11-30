#!/usr/bin/env python3
"""Generate poster-specific high-DPI figures (JA/EN) and QR codes for the A0 physics poster."""

from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
import qrcode

BASE = Path(__file__).resolve().parent
RES = BASE / "results"


def setup_fonts(lang: str) -> None:
    if lang == "ja":
        plt.rcParams["font.family"] = [
            "Hiragino Sans",
            "Hiragino Kaku Gothic ProN",
            "YuGothic",
            "DejaVu Sans",
        ]
    else:
        plt.rcParams["font.family"] = ["DejaVu Sans", "Helvetica", "Arial"]
    plt.rcParams["axes.unicode_minus"] = False


def make_melt_3step(lang: str) -> Path:
    setup_fonts(lang)
    z = np.load(RES / "tri_loop_n64_512melt_snapshots.npz")
    steps = [0, 40, 500]
    maps = [np.log10(np.maximum(z[f"map_ik_{s}"], 1e-6)) for s in steps]

    fig, axes = plt.subplots(1, 3, figsize=(11.5, 4.35), dpi=300)
    plt.subplots_adjust(left=0.055, right=0.895, top=0.74, bottom=0.13, wspace=0.22)

    if lang == "ja":
        suptitle = r"$64^3$ 八元数結晶 ($O_8 \otimes O_8$)：「たった 1 マスの傷」からの融解と再結晶化"
        titles = [
            "step 0: 均一結晶 (4,096)\n＋ 1 マス微小傷 (+10⁻⁴)",
            "step 40: 8×8 融解の溝\n(nz = 3,072)",
            "step 500: 512 マス溶け残り\n(過冷却中間相 H = O₈⊗M₈)",
        ]
        cbar_label = r"$\log_{10}\sqrt{\sum_j |U_{ijk}|^2}$"
        defect_label = "1 マス傷"
    else:
        suptitle = r"$64^3$ Octonion Crystal ($O_8 \otimes O_8$): Melting & Recrystallization from a Single-Cell Defect"
        titles = [
            "step 0: Uniform crystal (4,096)\n+ 1-cell defect (+10⁻⁴)",
            "step 40: 8×8 melting grooves\n(nz = 3,072)",
            "step 500: 512-cell remnant\n(supercooled H = O₈⊗M₈)",
        ]
        cbar_label = r"$\log_{10}\sqrt{\sum_j |U_{ijk}|^2}$"
        defect_label = "1-cell defect"

    fig.suptitle(suptitle, fontsize=14.5, fontweight="bold", y=0.96, color="#12263A")

    im = None
    for idx, (ax, m, title) in enumerate(zip(axes, maps, titles)):
        im = ax.imshow(m, cmap="inferno", vmin=-5.8, vmax=0.0, origin="upper", interpolation="nearest")
        ax.set_title(title, fontsize=11.5, fontweight="bold", pad=8, color="#12263A")
        ax.set_xticks([0, 16, 32, 48, 63])
        ax.set_yticks([0, 16, 32, 48, 63])
        ax.tick_params(labelsize=9.5)
        ax.set_xlabel("k (0..63)", fontsize=10)
        if idx == 0:
            ax.set_ylabel("i (0..63)", fontsize=10)
            # Highlight single-cell defect location at (0,0) corner
            circ = Circle((1.5, 1.5), radius=4.2, edgecolor="#00E5FF", facecolor="none", linewidth=2.2)
            ax.add_patch(circ)
            ax.annotate(
                defect_label,
                xy=(5.5, 5.5),
                xytext=(19, 16),
                color="#00E5FF",
                fontsize=10.5,
                fontweight="bold",
                arrowprops=dict(arrowstyle="->", color="#00E5FF", lw=2.0),
                bbox=dict(boxstyle="round,pad=0.22", facecolor="#0B192C", edgecolor="#00E5FF", alpha=0.88),
            )

    # Arrows between subplots
    for x_pos in (0.312, 0.612):
        fig.text(x_pos, 0.48, "→", fontsize=24, fontweight="bold", color="#C0392B", ha="center", va="center")

    cax = fig.add_axes([0.915, 0.16, 0.018, 0.62])
    cb = fig.colorbar(im, cax=cax)
    cb.set_label(cbar_label, fontsize=10.5)
    cb.ax.tick_params(labelsize=9.5)

    out = RES / f"fig_poster_melt_3step_{lang}.png"
    fig.savefig(out, dpi=300)
    plt.close(fig)
    return out


def make_qr(url: str, filename: str) -> Path:
    qr = qrcode.QRCode(
        version=None,
        error_correction=qrcode.constants.ERROR_CORRECT_M,
        box_size=12,
        border=2,
    )
    qr.add_data(url)
    qr.make(fit=True)
    img = qr.make_image(fill_color="#12263A", back_color="white")
    out = RES / filename
    img.save(out)
    return out


def main() -> None:
    p_ja = make_melt_3step("ja")
    p_en = make_melt_3step("en")
    q1 = make_qr("https://doi.org/10.5281/zenodo.24667654", "qr_zenodo_24667654.png")
    q2 = make_qr("https://github.com/WurabeSeiji/ai-chat-logs-open", "qr_github_repo.png")
    for p in (p_ja, p_en, q1, q2):
        print(f"Generated: {p} ({p.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
