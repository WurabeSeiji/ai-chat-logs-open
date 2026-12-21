"""Build the tex and PDF of the paper on the Tri map and the canonical tensor model (2026-12-21).

Reuses the shared build module of the seed paper (folder B) with HERE set to this folder.
"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
FOLDER_B = HERE.parent / "四元数と八元数の倍音・中心位相・波の広がり_20261204"
sys.path.insert(0, str(FOLDER_B))
import build_tex_and_pdf_of_paper_seed_every_step_20261216 as B  # noqa: E402

B.HERE = HERE
B.SOURCES = {
    "ja": HERE / "論文_三角形ループ積Triの反復とテンソル模型_波動関数の分母の中のTriと結晶Uスターと2005年の解の形_20261221.md",
    "en": HERE / "paper_triangle_loop_product_tri_iteration_and_tensor_models_tri_in_the_wavefunction_denominator_crystal_U_star_and_the_2005_ansatz_20261221_en.md",
}

if __name__ == "__main__":
    langs = sys.argv[1:] or list(B.SOURCES)
    for lang in langs:
        B.build(lang)
