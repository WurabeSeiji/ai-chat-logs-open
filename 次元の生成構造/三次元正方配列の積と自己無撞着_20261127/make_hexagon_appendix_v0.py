#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Hexagon 論文の付録 D（全プログラムの出力の収録）を作る。

results/ の出力ファイルをそのまま（英語版では記号を ASCII に置き換え、長い行を折り返して）
付録 D の Markdown にする。md 本文の「## Appendix D. Complete program outputs」または「## 付録 D. 全プログラムの出力」以降を置き換える。

使い方: python3 make_hexagon_appendix_v0.py
"""
import pathlib
import textwrap

HERE = pathlib.Path(__file__).resolve().parent
FILES = [
    ("hexagon_exp0_structure_checks_v0", "2.3, 3.2, 8"),
    ("hexagon_exp1_composition_tables_exact_v0", "3.3"),
    ("cmp_ops_sandwich_clifford_vogel_check_v0", "3.3, 8"),
    ("cmp_ops_216_sandwich_classification_v0", "4.1-4.3"),
    ("cmp_ops_216_sandwich_theorem_v0", "4.2, 4.3"),
    ("cmp_ops_sym_sandwich_analysis_v0", "2.2, 2.3, 4.3, 4.4, 7.5"),
    ("hexagon_exp2_o8_defect_window_v0", "5.1-5.4"),
    ("hexagon_exp2b_edge_sensitivity_v0", "5.5"),
    ("hexagon_exp2c_symmetry_protection_v0", "5.5"),
    ("hexagon_exp2d_full_scan_summary_v0", "5.2, 5.3, C.4"),
    ("cmp_ops_c512_21_exact_v0", "6.1, 6.3"),
    ("hexagon_exp3_v5_window_v0", "6.2, 6.4"),
    ("hexagon_exp4a_lie_multipliers_exact_v0", "7.1, 7.2"),
    ("cmp_ops_sym2_vogel_all_simple_v0", "7.3, 7.4"),
    ("hexagon_exp4b_su3_window_v0", "9"),
    ("hexagon_exp4c_casimir_identity_check_v0", "13, C.2"),
    ("hexagon_exp6_54d_kappa_v0", "10.1"),
    ("hexagon_exp6b_54d_kappa_endpoints_v0", "10.2"),
    ("hexagon_exp6c_54d_supplementary_v0", "10.3"),
    ("hexagon_exp7_two_block_ratio_map_exact_v0", "6.1, 8.5, 11.3, 11.4"),
    ("hexagon_exp8_seed_depth_saddles_v0", "11.2"),
    ("hexagon_exp9_54d_saddle_depth_v0", "11.2, 11.4"),
    ("hexagon_exp10_54d_symmetry_restricted_v0", "11.5"),
    ("hexagon_exp10b_copy_group_u3_v0", "11.5"),
    ("plot_hexagon_figures_v0", "5.4, 6.4, 9; data behind the figures, the list of all 1798 angles abbreviated here, see the file"),
]
ASCII = {"μ": "mu", "λ": "lambda", "√": "sqrt", "∋": " contains ", "⊗": " (x) ", "⊕": " (+) ", "−": "-",
         "×": "x", "²": "^2", "³": "^3", "∨": "v", "θ": "theta", "≤": "<=", "≥": ">=", "→": "->", "≈": "~",
         "·": "*", "κ": "kappa", "φ": "phi", "Λ": "Lambda", "Σ": "Sum", "δ": "delta", "τ": "tau", "ε": "eps",
         "η": "eta", "α": "alpha", "β": "beta", "γ": "gamma", "ρ": "rho", "π": "pi", "σ": "sigma", "ψ": "psi",
         "ω": "omega", "≠": "!=", "∈": " in ", "…": "...", "–": "-", "—": "-", "°": " deg", "₈": "8", "ᵀ": "^T",
         "⁻": "^-", "¹": "1", "ℝ": "R", "ℂ": "C", "ℍ": "H", "𝕆": "O", "𝕊": "S", "‖": "||", "∞": "inf",
         "≡": "==", "±": "+-", "∓": "-+", "∑": "Sum", "∂": "d", "ν": "nu", "⟨": "<", "⟩": ">", "Δ": "Delta",
         "∧": "^", "ℤ": "Z", "ℚ": "Q", "ϕ": "phi"}


def asciify(s):
    out = []
    for ch in s:
        if ord(ch) < 128:
            out.append(ch)
        elif ch in ASCII:
            out.append(ASCII[ch])
        else:
            out.append("<U+%04X>" % ord(ch))
    return "".join(out)


def block(text, lang):
    lines = []
    for raw in text.splitlines():
        line = asciify(raw) if lang == "en" else raw
        width = 96 if lang == "en" else 66
        if len(line) <= width:
            lines.append(line)
        else:
            ind = len(line) - len(line.lstrip())
            lines.extend(textwrap.wrap(line, width=width, subsequent_indent=" " * (ind + 4),
                                       break_long_words=True, break_on_hyphens=False, drop_whitespace=False))
    return "\n".join(l.rstrip() for l in lines)


def appendix(lang):
    if lang == "en":
        out = ["## Appendix D. Complete program outputs", "",
               "This appendix reproduces the output files `results/<program>.txt` of all programs used in the paper, "
               "so that every number quoted in the text can be checked against the raw output. In this English version, "
               "non-ASCII symbols are transliterated (e.g. mu, lambda, sqrt) and long lines are wrapped; the files themselves "
               "are unchanged.", ""]
    else:
        out = ["## 付録 D. 全プログラムの出力", "",
               "本文で使ったすべてのプログラムの出力ファイル `results/<プログラム名>.txt` をそのまま収録する。"
               "本文に引用した数はすべて、ここで生の出力と照合できる。長い行は折り返して載せる（ファイルそのものは変えていない）。", ""]
    for n, (stem, secs) in enumerate(FILES, start=1):
        text = (HERE / "results" / f"{stem}.txt").read_text(encoding="utf-8")
        text = "\n".join((l[:400] + " ... (abbreviated; full list in the file)") if len(l) > 400 else l for l in text.splitlines())
        if lang == "en":
            plural = any(ch in secs.split(" (")[0] for ch in ",-") 
            head = f"### D.{n} `{stem}.py` ({'Sections' if plural else 'Section'} {secs})"
        elif stem == "plot_hexagon_figures_v0":
            head = f"### D.{n} `{stem}.py`（5.4, 6.4, 9 節。図のもとになったデータ。1798 個の角度の一覧は省略、ファイルを参照）"
        else:
            head = f"### D.{n} `{stem}.py`（{secs} 節）"
        out += [head, "", "\\begingroup\\footnotesize", "", "```", block(text, lang), "```", "", "\\endgroup", ""]
    return "\n".join(out) + "\n"


def main():
    for lang, md, mark in (("en", "hexagon_tri_specific_initial_data_en_20261202.md", "## Appendix D. Complete program outputs"),
                           ("ja", "hexagon_tri_specific_initial_data_ja_20261202.md", "## 付録 D. 全プログラムの出力")):
        p = HERE / md
        if not p.exists():
            print("skip", md)
            continue
        s = p.read_text(encoding="utf-8")
        i = s.find(mark)
        body = s if i < 0 else s[:i]
        # 付録 D（全出力）は文書の末尾（参考文献の後ろ）に置く
        p.write_text(body.rstrip() + "\n\n" + appendix(lang), encoding="utf-8")
        print("wrote appendix C into", md)


if __name__ == "__main__":
    main()
