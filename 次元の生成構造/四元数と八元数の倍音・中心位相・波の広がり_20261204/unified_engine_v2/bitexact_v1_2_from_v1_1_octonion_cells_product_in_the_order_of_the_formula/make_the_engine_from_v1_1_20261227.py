#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""bitexact_v1_1 のソースから、指図の 2 点だけを変えた走行系（bitexact_v1_2）を作る。2026-12-27

土台: ../bitexact_v1_1_from_v0_8_complex_cells_normalization_by_parameter/tri_bitexact_complex_normalization_by_parameter_engine.cpp
      （SHA-256 695cb0ea74a47859ccd49317e4eabfeeac98b32fc0dac03dd3cf021e1c58a9f8。違えば止まる。土台のフォルダには書き込まない）

変更は次の 2 点だけ（査読者の指図と、質問 9 点への回答による）:
  1. セルを、複素数（実数 2 個）から八元数（実数 8 個）に広げる。
     - 型 BigExpComplex（re, im）を BigExpOctonion（c[0..7]）に置き換える。複素数は c[2..7] が 0 の場合として同じ道を通る。
     - 積の符号と行き先の 8 × 8 の表は、ソースにある cd_mul（make_cd_table_flat(8)）から main の最初に作る。手で打たない。
       各成分の 8 項は左の因子の成分番号の昇順に足す。1 項ずつの手順は bec_mul と同じ
       （積を作る → 符号が負なら反転 → 1 項目は写し、2 項目から足す）。
     - 状態ファイル: 新しい FORMAT BIGEXP_OCTONION_HEX（i j k のあとに仮数と指数を 8 組）。成分 1〜7 が全部 0 なら BIGEXP_HEX、
       成分 2〜7 が全部 0 なら BIGEXP_COMPLEX_HEX で書く。読み込みは 3 種類とも受ける。
     - 実部・虚部の 2 個を回している箇所を 8 個に直す: マスの大きさ（8 個の平方和、成分番号の昇順）、最大指数、指数の引き算、
       測定、imaginary_part.tsv と run_meta.json の数え方（列を 8 成分に増やす。ファイル名と今ある 2 列の名前はそのまま）。
     - 種は --seed（成分 0）と --seed-imag（成分 1）のまま。引数は増やさない。
  2. 3 つのセルを掛ける順番を、式 T_ipq · T_qjr · T_rpk のとおり (T_ipq · T_qjr) · T_rpk にする。
     v1_1 までは 1 番目 × 3 番目を先に掛けていた（Σ_p T_ipq × T_rpk を作ってから × T_qjr）。
     - i ごと、p の昇順に: A[j, r] = Σ_q T_ipq · T_qjr（q の昇順。N² 個の作業配列、触った所だけ確保）を作り、
       (j, r) の昇順、k の昇順に、出力 [j, k] へ A[j, r] · T_rpk を足し、A を空にして次の p へ。
       出力のセル (i, j, k) へ足す順番は p の昇順 → r の昇順。行 i は 1 つのワーカーが作るので、スレッド数で順番は変わらない。
     - このための索引の作り替えを含む。
     - compute_tri_sparse と compute_tri_sparse_3 の両方。テンプレートなので、実数の配列（--normalize cell の中）にも
       八元数の配列（複素数を含む）にも同じ文が掛かる。セルの種類で掛ける順番が変わる箇所は無い。

付随して変わる箇所（2 点に伴うもの。行番号は実行時に touched_lines_... に出す）:
  先頭の説明（v1_2 の説明を前に足す）、エンジン名の文字列、終了時の表示、run_meta.json の "cells" の文字列、Makefile の名前。

置き換えの決まり: rep(old, new) は old がソースにちょうど 1 回現れなければ止まる。cut(start, end, new) は start と end が
  それぞれちょうど 1 回現れ、start が前になければ止まる（start から end の直前までを new にする。end は残る）。
出力: tri_bitexact_octonion_product_in_the_order_of_the_formula_engine.cpp、diff_v1_1_to_bitexact_v1_2.txt、Makefile、
      touched_lines_of_v1_1_by_block_20261227.txt
このプログラムは走行系を実行しない。コンパイルもしない。
"""
import difflib, hashlib, pathlib

HERE = pathlib.Path(__file__).resolve().parent
OLD_DIR = HERE.parent / "bitexact_v1_1_from_v0_8_complex_cells_normalization_by_parameter"
OLD = OLD_DIR / "tri_bitexact_complex_normalization_by_parameter_engine.cpp"
OLD_NAME = "tri_bitexact_complex_normalization_by_parameter_engine"
NAME = "tri_bitexact_octonion_product_in_the_order_of_the_formula_engine"
h = lambda t: hashlib.sha256(t.encode("utf-8")).hexdigest()
SRC = OLD.read_text(encoding="utf-8"); s = SRC
assert h(SRC) == "695cb0ea74a47859ccd49317e4eabfeeac98b32fc0dac03dd3cf021e1c58a9f8", "the source of v1_1 is not the expected one"

BLOCKS = []  # (label, point, first line in v1_1, last line in v1_1) of every replaced span, measured on the v1_1 text


def note(label, point, old):
    n = SRC.count(old)
    assert n == 1, f"{label}: the old text is found {n} times in the source of v1_1"
    a = SRC.index(old)
    first = SRC.count("\n", 0, a) + 1
    last = first + old.count("\n") - (1 if old.endswith("\n") else 0)
    BLOCKS.append((label, point, first, last))


def rep(label, point, old, new):
    global s
    n = s.count(old)
    assert n == 1, f"{label}: the old text is found {n} times, not exactly once"
    note(label, point, old)
    s = s.replace(old, new)


def cut(label, point, start, end, new):
    global s
    assert s.count(start) == 1, f"{label}: the start mark is found {s.count(start)} times"
    assert s.count(end) == 1, f"{label}: the end mark is found {s.count(end)} times"
    a, b = s.index(start), s.index(end)
    assert a < b, f"{label}: the start mark is not before the end mark"
    note(label, point, s[a:b])
    s = s[:a] + new + s[b:]


# ---------------------------------------------------------------------------------------------------------------------
# 付随: 先頭の説明（v1_2 の説明を前に足す。v1_1 の説明はそのまま後ろに続く）
# ---------------------------------------------------------------------------------------------------------------------
HEAD = r"""// tri_bitexact_octonion_product_in_the_order_of_the_formula_engine.cpp   (bitexact_v1_2)   2026-12-27
//
// Made from bitexact_v1_1 by make_the_engine_from_v1_1_20261227.py. Two things are changed, nothing else:
//
//   1. A cell is an octonion (8 real parts c[0..7], each a BigExpFloat) instead of a complex number (2 real parts).
//      A complex number is the case c[2..7] = 0 and goes the same way; there is no separate way for complex cells.
//      Product: the table of signs and places is made at the start of main from cd_mul (make_cd_table_flat(8)) and
//      is not typed. Part z of a * b is the sum over x = 0..7, in this order, of  sign * a.c[x] * b.c[y]  with
//      e_x * e_y = sign * e_z. Each term: the product is made, negated if the sign is minus; the first term is
//      copied, the others are added one at a time (the steps of bec_mul of v1_1). With c[2..7] = 0 in both factors
//      the nonzero operations are those of bec_mul:  c[0] = add(mul(a0, b0), -mul(a1, b1)),
//      c[1] = add(mul(a0, b1), mul(a1, b0)).
//      Size of a cell (normalization): the sum of the 8 squares, added in the order of the part number.
//      State files: a state with a nonzero part among c[2..7] is written as FORMAT BIGEXP_OCTONION_HEX
//        i j k  m0 e0  m1 e1  ...  m7 e7      (a zero part is written "0 0")
//      a state with c[1..7] all zero as FORMAT BIGEXP_HEX and one with c[2..7] all zero as FORMAT BIGEXP_COMPLEX_HEX,
//      both as in v1_1. The three formats (and DEC) are read.
//      imaginary_part.tsv and run_meta.json count the cells with each of the 8 parts not zero (the two columns of
//      v1_1 keep their names and are the parts 0 and 1; six columns are added).
//      --seed adds to the part 0 and --seed-imag to the part 1, as in v1_1; there is no option for the parts 2..7.
//
//   2. The three cells of a term are multiplied from the left in the order of the formula,
//        Tri(T)_ijk = sum_pqr (T_ipq * T_qjr) * T_rpk.
//      v1_1 and every earlier engine multiplied the first cell by the third one first
//      (sum_p T_ipq * T_rpk, then times T_qjr). Now, for each i and for p ascending:
//        A[j, r] = sum_q T_ipq * T_qjr            (q ascending; N^2 slots, only the touched ones hold a value)
//        out[j, k] += A[j, r] * T_rpk             ((j, r) ascending, then k ascending)
//      so a cell (i, j, k) of the result receives its terms in the order p ascending, then r ascending.
//      Each row i is made by one worker, so the order does not depend on the number of threads.
//      Both compute_tri_sparse and compute_tri_sparse_3 are changed. They are templates: the same statements are
//      used for the real array (inside --normalize cell) and for the octonion array. There is no place where the
//      order of the product depends on the kind of cell.
//      Because the order of the sums is changed, a result is NOT digit for digit equal to a result of v1_1 once an
//      operation has had to drop a nonzero bit, also for real and complex states.
//
// When this file was made it had only been compiled. NO run of this engine had been made and nothing had been checked
// by running. Everything else (the numbers and their operations, the storage, the options, the ways of normalization,
// the output files) is that of v1_1; the names of functions that are not replaced are kept as they were
// (save_state_v0_8, load_state_v0_8, find_max_exp_complex_sparse, scale_pow2_complex_sparse, measure_complex_sparse).
//
// Header of v1_1 follows.
//
"""
assert s.startswith("// tri_bitexact_complex_normalization_by_parameter_engine.cpp   (bitexact_v1_1)   2026-12-26\n")
s = HEAD + s

# ---------------------------------------------------------------------------------------------------------------------
# 1 点目: 型と積と和（v1_1 の 581〜620 行）
# ---------------------------------------------------------------------------------------------------------------------
cut("type, product and sum of a cell", 1,
    "// ===== VERBATIM BEGIN: bigexp_v0_1 lines 849-886 (BigExpComplex, bec_mul, bec_add_inplace) =====\n",
    "// ===== VERBATIM BEGIN: bigexp_v0_1 lines 739-847 (CLI parsing) =====\n",
    r"""// ===== REPLACED in bitexact_v1_2 (v1_1 had here, verbatim from bigexp_v0_1 lines 849-886: BigExpComplex, bec_mul, bec_add_inplace) =====
// -----------------------------------------------------------------------------
// Octonion cells: BigExpOctonion (8 real parts c[0..7]). A complex number is the case c[2..7] = 0.
// -----------------------------------------------------------------------------
struct BigExpOctonion {
    BigExpFloat c[8];

    inline bool is_zero() const { for (int d = 0; d < 8; ++d) if (!c[d].is_zero) return false; return true; }
    void set_zero() { for (int d = 0; d < 8; ++d) c[d].set_zero(); }
    void set_from(const BigExpOctonion& o) { for (int d = 0; d < 8; ++d) c[d].set_from(o.c[d]); }
};

// Product table of the basis, made once at the start of main from make_cd_table_flat(8) (cd_mul above), not typed:
//   e_x * e_y = g_oct_sign[z][x] * e_z   with   y = g_oct_right[z][x].
// Filled before any thread is started; only read afterwards.
static int g_oct_right[8][8];
static int g_oct_sign[8][8];

static void make_oct_tables() {
    const std::vector<int> T = make_cd_table_flat(8);  // T[(x * 8 + y) * 8 + z] = coefficient of e_z in e_x * e_y
    for (int z = 0; z < 8; ++z) {
        for (int x = 0; x < 8; ++x) {
            int found = 0;
            for (int y = 0; y < 8; ++y) {
                const int t = T[(static_cast<size_t>(x) * 8 + static_cast<size_t>(y)) * 8 + static_cast<size_t>(z)];
                if (t == 0) continue;
                if (t != 1 && t != -1) throw std::runtime_error("octonion table: an entry is not 0, 1 or -1");
                g_oct_right[z][x] = y;
                g_oct_sign[z][x] = t;
                ++found;
            }
            if (found != 1) throw std::runtime_error("octonion table: not exactly one y for a pair (z, x)");
        }
    }
}

static inline void beo_mul(BigExpOctonion& out, const BigExpOctonion& a, const BigExpOctonion& b,
                           unsigned long guard_bits, BigExpFloat& t1, BigExpFloat& t2,
                           mpz_t tmp_m, mpz_t tmp_diff) {
    if (a.is_zero() || b.is_zero()) {
        out.set_zero();
        return;
    }
    // out.c[z] = sum over x = 0..7 (in this order) of  g_oct_sign[z][x] * a.c[x] * b.c[g_oct_right[z][x]]
    for (int z = 0; z < 8; ++z) {
        bef_mul(t1, a.c[0], b.c[g_oct_right[z][0]]);
        if (g_oct_sign[z][0] < 0) t1.neg_inplace();
        out.c[z].set_from(t1);
        for (int x = 1; x < 8; ++x) {
            bef_mul(t2, a.c[x], b.c[g_oct_right[z][x]]);
            if (g_oct_sign[z][x] < 0) t2.neg_inplace();
            bef_add_inplace(out.c[z], t2, guard_bits, tmp_m, tmp_diff);
        }
    }
}

static inline void beo_add_inplace(BigExpOctonion& dst, const BigExpOctonion& src,
                                   unsigned long guard_bits, mpz_t tmp_m, mpz_t tmp_diff) {
    for (int d = 0; d < 8; ++d) bef_add_inplace(dst.c[d], src.c[d], guard_bits, tmp_m, tmp_diff);
}
// ===== END REPLACED in bitexact_v1_2 =====

""")

# ---------------------------------------------------------------------------------------------------------------------
# 1 点目: 型ごとの補助（vz, vswap, vmul, vadd）
# ---------------------------------------------------------------------------------------------------------------------
rep("comment of the value helpers", 1,
    "// NEW in v0_2: value helpers shared by the real (BigExpFloat) and complex (BigExpComplex) paths\n",
    "// NEW in v0_2: value helpers shared by the real (BigExpFloat) and octonion (BigExpOctonion, bitexact_v1_2) paths\n")
rep("vz", 1,
    "static inline bool vz(const BigExpComplex& v) { return v.is_zero(); }\n",
    "static inline bool vz(const BigExpOctonion& v) { return v.is_zero(); }\n")
rep("vswap", 1,
    r"""static inline void vswap(BigExpComplex& a, BigExpComplex& b) {
    vswap(a.re, b.re);
    vswap(a.im, b.im);
}
""", r"""static inline void vswap(BigExpOctonion& a, BigExpOctonion& b) {
    for (int d = 0; d < 8; ++d) vswap(a.c[d], b.c[d]);
}
""")
rep("vmul", 1,
    r"""static inline void vmul(BigExpComplex& out, const BigExpComplex& a, const BigExpComplex& b,
                        unsigned long guard_bits, Scratch& s) {
    bec_mul(out, a, b, guard_bits, s.t1, s.t2, s.tmp_m, s.tmp_diff);
}
""", r"""static inline void vmul(BigExpOctonion& out, const BigExpOctonion& a, const BigExpOctonion& b,
                        unsigned long guard_bits, Scratch& s) {
    beo_mul(out, a, b, guard_bits, s.t1, s.t2, s.tmp_m, s.tmp_diff);
}
""")
rep("vadd", 1,
    r"""static inline void vadd(BigExpComplex& dst, const BigExpComplex& src, unsigned long guard_bits, Scratch& s) {
    bec_add_inplace(dst, src, guard_bits, s.tmp_m, s.tmp_diff);
}
""", r"""static inline void vadd(BigExpOctonion& dst, const BigExpOctonion& src, unsigned long guard_bits, Scratch& s) {
    beo_add_inplace(dst, src, guard_bits, s.tmp_m, s.tmp_diff);
}
""")

# ---------------------------------------------------------------------------------------------------------------------
# 1 点目: 状態ファイルを書く（v1_1 の 918〜957 行）
# ---------------------------------------------------------------------------------------------------------------------
cut("writing a state file", 1,
    "// =============================================================================\n// NEW in v0_8: .tri2 state files for complex cells (TRI_BIGEXP_STATE_V1)\n",
    "// One value from the two tokens of a state file (the statements of load_state_sparse of v0_7)\n",
    r"""// =============================================================================
// NEW in v0_8, octonion cells in bitexact_v1_2: .tri2 state files (TRI_BIGEXP_STATE_V1)
//   every part 1..7 exactly zero        -> FORMAT BIGEXP_HEX, the statements of save_sparse_state of v0_7
//   else every part 2..7 exactly zero   -> FORMAT BIGEXP_COMPLEX_HEX (as in v0_8 and v1_1)
//   otherwise                           -> FORMAT BIGEXP_OCTONION_HEX (8 pairs of mantissa and exponent)
// =============================================================================
// The largest part number d with c[d] not zero in some cell (0 if there is none above the part 0).
static int last_part_not_zero(const SparseTensor<BigExpOctonion>& M) {
    int last = 0;
    for (const auto& r : M.rows) for (size_t c = 0; c < r.n; ++c) for (int d = last + 1; d < 8; ++d) if (!r.val[c].c[d].is_zero) last = d;
    return last;
}

static void save_state_v0_8(const fs::path& path, const SparseTensor<BigExpOctonion>& M,
                            unsigned long prec_bits, long long tau, const mpz_t E) {
    const int last_part = last_part_not_zero(M);
    const bool real_only = (last_part == 0);
    const bool complex_only = (last_part <= 1);
    std::ofstream ofs(path);
    if (!ofs) throw std::runtime_error("Cannot open for write: " + path.string());
    ofs << "# TRI_BIGEXP_STATE_V1\n";
    ofs << "# MANTISSA_FULL_LIMBS 1\n";
    ofs << "N " << M.N << "\n";
    ofs << "PREC_BITS " << prec_bits << "\n";
    ofs << "TAU " << tau << "\n";
    ofs << "E_DEC " << mpz_to_dec(E) << "\n";
    ofs << "NZ " << M.nnz() << "\n";
    ofs << (real_only ? "FORMAT BIGEXP_HEX\n" : (complex_only ? "FORMAT BIGEXP_COMPLEX_HEX\n" : "FORMAT BIGEXP_OCTONION_HEX\n"));
    const uint32_t N = static_cast<uint32_t>(M.N);
    for (int i = 0; i < M.N; ++i) {
        const auto& r = M.rows[static_cast<size_t>(i)];
        for (size_t c = 0; c < r.n; ++c) {
            const BigExpOctonion& v = r.val[c];
            if (real_only) {
                ofs << i << ' ' << (r.jk[c] / N) << ' ' << (r.jk[c] % N) << ' '
                    << mant_to_hex_token_full(v.c[0].m) << ' ' << mpz_to_dec(v.c[0].e) << '\n';
            } else if (complex_only) {
                ofs << i << ' ' << (r.jk[c] / N) << ' ' << (r.jk[c] % N) << ' '
                    << (v.c[0].is_zero ? "0" : mant_to_hex_token_full(v.c[0].m)) << ' '
                    << (v.c[0].is_zero ? "0" : mpz_to_dec(v.c[0].e)) << ' '
                    << (v.c[1].is_zero ? "0" : mant_to_hex_token_full(v.c[1].m)) << ' '
                    << (v.c[1].is_zero ? "0" : mpz_to_dec(v.c[1].e)) << '\n';
            } else {
                ofs << i << ' ' << (r.jk[c] / N) << ' ' << (r.jk[c] % N);
                for (int d = 0; d < 8; ++d) {
                    ofs << ' ' << (v.c[d].is_zero ? "0" : mant_to_hex_token_full(v.c[d].m))
                        << ' ' << (v.c[d].is_zero ? "0" : mpz_to_dec(v.c[d].e));
                }
                ofs << '\n';
            }
        }
    }
}

""")

# ---------------------------------------------------------------------------------------------------------------------
# 1 点目: 状態ファイルを読む
# ---------------------------------------------------------------------------------------------------------------------
rep("signature of the loader", 1,
    "static void load_state_v0_8(const fs::path& path, SparseBuilder<BigExpComplex>& B, mpz_t E_out, long long& tau_out) {\n",
    "static void load_state_v0_8(const fs::path& path, SparseBuilder<BigExpOctonion>& B, mpz_t E_out, long long& tau_out) {\n")
rep("formats accepted by the loader", 1,
    r"""    if (fmt != "BIGEXP_HEX" && fmt != "BIGEXP_COMPLEX_HEX" && fmt != "DEC") throw std::runtime_error("Unsupported FORMAT: " + fmt);
""", r"""    if (fmt != "BIGEXP_HEX" && fmt != "BIGEXP_COMPLEX_HEX" && fmt != "BIGEXP_OCTONION_HEX" && fmt != "DEC") throw std::runtime_error("Unsupported FORMAT: " + fmt);
""")
rep("values of one line of a state file", 1,
    r"""        BigExpComplex& v = B.at(i, j, k);
        if (fmt == "BIGEXP_HEX") {
            std::string m_tok, e_tok;
            iss >> m_tok >> e_tok;
            set_from_hex_tokens(v.re, m_tok, e_tok, path);
            v.im.set_zero();
        } else if (fmt == "BIGEXP_COMPLEX_HEX") {
            std::string rm, re, im, ie;
            if (!(iss >> rm >> re >> im >> ie)) { throw std::runtime_error("Short BIGEXP_COMPLEX_HEX line in " + path.string()); }
            set_from_hex_tokens(v.re, rm, re, path);
            set_from_hex_tokens(v.im, im, ie, path);
        } else {  // DEC: a real value
            std::string val_tok;
            iss >> val_tok;
            bef_set_from_dec_or_rat(v.re, val_tok);
            v.im.set_zero();
        }
""", r"""        BigExpOctonion& v = B.at(i, j, k);
        if (fmt == "BIGEXP_HEX") {
            std::string m_tok, e_tok;
            iss >> m_tok >> e_tok;
            set_from_hex_tokens(v.c[0], m_tok, e_tok, path);
            for (int d = 1; d < 8; ++d) v.c[d].set_zero();
        } else if (fmt == "BIGEXP_COMPLEX_HEX") {
            std::string rm, re, im, ie;
            if (!(iss >> rm >> re >> im >> ie)) { throw std::runtime_error("Short BIGEXP_COMPLEX_HEX line in " + path.string()); }
            set_from_hex_tokens(v.c[0], rm, re, path);
            set_from_hex_tokens(v.c[1], im, ie, path);
            for (int d = 2; d < 8; ++d) v.c[d].set_zero();
        } else if (fmt == "BIGEXP_OCTONION_HEX") {
            std::string mt[8], et[8];
            for (int d = 0; d < 8; ++d) if (!(iss >> mt[d] >> et[d])) { throw std::runtime_error("Short BIGEXP_OCTONION_HEX line in " + path.string()); }
            for (int d = 0; d < 8; ++d) set_from_hex_tokens(v.c[d], mt[d], et[d], path);
        } else {  // DEC: a real value
            std::string val_tok;
            iss >> val_tok;
            bef_set_from_dec_or_rat(v.c[0], val_tok);
            for (int d = 1; d < 8; ++d) v.c[d].set_zero();
        }
""")

# ---------------------------------------------------------------------------------------------------------------------
# 2 点目: Tri を計算する 2 つの関数（v1_1 の 1076〜1197 行と 1314〜1429 行）。本体は 1 つの文面から 2 つ作る。
# ---------------------------------------------------------------------------------------------------------------------
TRI_INDEX_1 = r"""            const V* v = &row.val[c_i];
            ipq_by_ip[static_cast<size_t>(a) * N + b].push_back({c, v});  // first factor T_ipq: i = a, p = b, q = c
            qjr_by_q[a].push_back({b, c, v});                             // second factor T_qjr: q = a, j = b, r = c
            rpk_by_rp[static_cast<size_t>(a) * N + b].push_back({c, v});  // third factor T_rpk: r = a, p = b, k = c
"""
TRI_INDEX_3 = r"""            const V* v = &row.val[c_i];
            const V* vb = &MB.rows[static_cast<size_t>(a)].val[c_i];  // the same cell, side q-r
            const V* vc = &MC.rows[static_cast<size_t>(a)].val[c_i];  // the same cell, side r-p
            ipq_by_ip[static_cast<size_t>(a) * N + b].push_back({c, v});    // first factor T_ipq: i = a, p = b, q = c
            qjr_by_q[a].push_back({b, c, vb});                              // second factor T_qjr: q = a, j = b, r = c
            rpk_by_rp[static_cast<size_t>(a) * N + b].push_back({c, vc});   // third factor T_rpk: r = a, p = b, k = c
"""


def tri_function(signature, index_lines):
    return signature + r"""    const int N = M.N;
    P.reset(N);

    std::vector<std::vector<EntryQv<V>>> ipq_by_ip(static_cast<size_t>(N) * N);
    std::vector<std::vector<EntryJRv<V>>> qjr_by_q(N);
    std::vector<std::vector<EntryKv<V>>> rpk_by_rp(static_cast<size_t>(N) * N);

    // Entries in flat order (a ascending, then (b,c) ascending): every list below is ascending in what it lists
    for (int a = 0; a < N; ++a) {
        const auto& row = M.rows[static_cast<size_t>(a)];
        for (size_t c_i = 0; c_i < row.n; ++c_i) {
            int b = static_cast<int>(row.jk[c_i] / static_cast<uint32_t>(N));
            int c = static_cast<int>(row.jk[c_i] % static_cast<uint32_t>(N));
""" + index_lines + r"""        }
    }

    int T = std::max(1, std::min(num_threads, N));
    std::atomic<int> next_i(0);

    auto worker = [&]() {
        const size_t N2 = static_cast<size_t>(N) * N;
        LazyBuf<V> acc(N2);   // stage-1 accumulator A[j, r] of one (i, p), indexed by j*N + r
        LazyBuf<V> outrow(N2);  // output row i indexed by j*N + k
        V prod;
        Scratch sc;

        while (true) {
            int i = next_i.fetch_add(1, std::memory_order_relaxed);
            if (i >= N) break;

            for (int p = 0; p < N; ++p) {
                const auto& qlist = ipq_by_ip[static_cast<size_t>(i) * N + p];
                if (qlist.empty()) continue;

                acc.reset();

                // Stage 1: A[j, r] = sum_q T_ipq * T_qjr  (q ascending; left factor T_ipq, right factor T_qjr)
                for (const auto& eq : qlist) {
                    const V& a = *eq.v;
                    const auto& jrlist = qjr_by_q[eq.q];
                    for (const auto& ejr : jrlist) {
                        size_t jr = static_cast<size_t>(ejr.j) * N + ejr.r;
                        vmul(prod, a, *ejr.v, guard_bits, sc);
                        if (!acc.has(jr)) {
                            acc.touch(jr).set_from(prod);
                        } else {
                            vadd(acc.get(jr), prod, guard_bits, sc);
                        }
                    }
                }

                if (acc.touched.empty()) continue;
                std::sort(acc.touched.begin(), acc.touched.end());

                // Stage 2: out[j, k] += A[j, r] * T_rpk  ((j, r) ascending, then k ascending; left factor A[j, r])
                for (size_t jr : acc.touched) {
                    const V& av = acc.get(jr);
                    if (vz(av)) continue;
                    int j = static_cast<int>(jr / N);
                    int r = static_cast<int>(jr % N);
                    const auto& klist = rpk_by_rp[static_cast<size_t>(r) * N + p];
                    for (const auto& ek : klist) {
                        vmul(prod, av, *ek.v, guard_bits, sc);
                        size_t jk = static_cast<size_t>(j) * N + static_cast<size_t>(ek.k);
                        V& dst = outrow.has(jk) ? outrow.get(jk) : outrow.touch(jk);
                        vadd(dst, prod, guard_bits, sc);
                    }
                }
            }

            // Store row i: nonzero entries in ascending (j,k)
            acc.reset();
            std::sort(outrow.touched.begin(), outrow.touched.end());
            size_t cnt = 0;
            for (size_t jk : outrow.touched) if (!vz(outrow.get(jk))) ++cnt;
            auto& prow = P.rows[static_cast<size_t>(i)];
            prow.jk.reserve(cnt);
            prow.val.reset(cnt ? new V[cnt] : nullptr);
            prow.n = 0;
            for (size_t jk : outrow.touched) {
                V& v = outrow.get(jk);
                if (vz(v)) continue;
                prow.jk.push_back(static_cast<uint32_t>(jk));
                vswap(prow.val[prow.n], v);
                ++prow.n;
            }
            outrow.reset();
        }
    };

    if (T == 1) {
        worker();
    } else {
        std::vector<std::thread> threads;
        threads.reserve(T);
        for (int t = 0; t < T; ++t) threads.emplace_back(worker);
        for (auto& th : threads) th.join();
    }
}
"""


cut("compute_tri_sparse and its index entries", 2,
    "// =============================================================================\n// Deterministic sparse two-stage Tri(M) (same contraction and order as bigexp_v0_1)\n",
    "// =============================================================================\n// Scaling & Telemetry (same loops as bigexp_v0_1, over the nonzero entries in flat order)\n",
    r"""// =============================================================================
// Deterministic sparse two-stage Tri(M). REPLACED in bitexact_v1_2: the three factors of a term are multiplied from
// the left in the order of the formula,  Tri(T)_ijk = sum_pqr (T_ipq * T_qjr) * T_rpk.
//   for one i and one p (p ascending):  A[j, r] = sum_q T_ipq * T_qjr       (q ascending)
//                                       out[j, k] += A[j, r] * T_rpk        ((j, r) ascending, then k ascending)
//   A cell (i, j, k) of the result receives its terms in the order p ascending, then r ascending.
//   Each row i is made by one worker, so the order does not depend on the number of threads.
//   (v1_1 and earlier: sum_p T_ipq * T_rpk first, then times T_qjr.)
// =============================================================================
template <class V>
struct EntryQv { int q; const V* v; };          // first factor T_ipq, listed for one (i, p), q ascending
template <class V>
struct EntryJRv { int j; int r; const V* v; };  // second factor T_qjr, listed for one q, (j, r) ascending
template <class V>
struct EntryKv { int k; const V* v; };          // third factor T_rpk, listed for one (r, p), k ascending

template <class V>
""" + tri_function(r"""static void compute_tri_sparse(const SparseTensor<V>& M, SparseTensor<V>& P,
                               unsigned long guard_bits, int num_threads) {
""", TRI_INDEX_1) + "\n")

cut("compute_tri_sparse_3", 2,
    "// compute_tri_sparse with one array for each side of the triangle (same nonzero cells); a copy of the function above.\n",
    "// ===== REPLACED in bitexact_v1_1: bef_sqrt, bef_div_inplace, bef_log2 (v0_8: mpf_sqrt, mpf_div, mpf_get_d_2exp) =====\n",
    r"""// compute_tri_sparse with one array for each side of the triangle (same nonzero cells); a copy of the function above.
// bitexact_v1_2: M is the first factor (side p-q), MB the second (side q-r), MC the third (side r-p), multiplied
// from the left in this order, as in the function above.
template <class V>
""" + tri_function(r"""static void compute_tri_sparse_3(const SparseTensor<V>& M, const SparseTensor<V>& MB, const SparseTensor<V>& MC, SparseTensor<V>& P,
                               unsigned long guard_bits, int num_threads) {
""", TRI_INDEX_3) + "\n\n")

# ---------------------------------------------------------------------------------------------------------------------
# 1 点目: 最大指数・指数の引き算・測定
# ---------------------------------------------------------------------------------------------------------------------
cut("largest exponent and subtraction of the exponent", 1,
    "static bool find_max_exp_complex_sparse(const SparseTensor<BigExpComplex>& X, mpz_t k_out, size_t& nz_out) {\n",
    "static BigExpStats measure_complex_sparse(const SparseTensor<BigExpComplex>& X, unsigned long guard_bits) {\n",
    r"""static bool find_max_exp_complex_sparse(const SparseTensor<BigExpOctonion>& X, mpz_t k_out, size_t& nz_out) {
    bool found = false;
    size_t nz = 0;
    for (const auto& r : X.rows)
        for (size_t c = 0; c < r.n; ++c) {
            const auto& v = r.val[c];
            if (v.is_zero()) continue;
            ++nz;
            for (int d = 0; d < 8; ++d) {
                if (!v.c[d].is_zero) {
                    if (!found || mpz_cmp(v.c[d].e, k_out) > 0) { mpz_set(k_out, v.c[d].e); found = true; }
                }
            }
        }
    nz_out = nz;
    return found;
}

static void scale_pow2_complex_sparse(SparseTensor<BigExpOctonion>& X, const mpz_t k) {
    if (mpz_sgn(k) == 0) return;
    for (auto& r : X.rows)
        for (size_t c = 0; c < r.n; ++c) {
            auto& v = r.val[c];
            for (int d = 0; d < 8; ++d) if (!v.c[d].is_zero) mpz_sub(v.c[d].e, v.c[d].e, k);
        }
}

""")
rep("signature of the measurement", 1,
    "static BigExpStats measure_complex_sparse(const SparseTensor<BigExpComplex>& X, unsigned long guard_bits) {\n",
    "static BigExpStats measure_complex_sparse(const SparseTensor<BigExpOctonion>& X, unsigned long guard_bits) {\n")
rep("measurement: exponents of the parts", 1,
    r"""            consider(r.val[c].re);
            consider(r.val[c].im);
""", r"""            for (int d = 0; d < 8; ++d) consider(r.val[c].c[d]);
""")
rep("measurement: squares of the parts", 1,
    r"""                add_sq(r.val[c].re);
                add_sq(r.val[c].im);
""", r"""                for (int d = 0; d < 8; ++d) add_sq(r.val[c].c[d]);
""")

# ---------------------------------------------------------------------------------------------------------------------
# 1 点目: 正規化の割り算と、成分ごとの数え上げ（v1_1 の 1470〜1526 行）
# ---------------------------------------------------------------------------------------------------------------------
cut("divisions of the normalization and the count of the parts", 1,
    "// ===== NEW in v0_8: the divisions of v0_7 for complex cells (size of a cell = a^2 + b^2) =====\n",
    "// ===== END NEW in v0_8 =====\n",
    r"""// ===== NEW in v0_8, octonion cells in bitexact_v1_2: the divisions of v0_7 (size of a cell = sum of the 8 squares of its parts) =====
// Divides every cell of X by the size of its group. group(i, j, k) in [0, G). Sum of the squares in the order of the cells, and in a cell in the order of the part number.
template <class F>
static void divide_by_group_size(SparseTensor<BigExpOctonion>& X, size_t G, F group, unsigned long guard_bits, DivSummary& ds, BigExpFloat* only = nullptr) {
    const uint32_t N = static_cast<uint32_t>(X.N);
    std::unique_ptr<BigExpFloat[]> s(new BigExpFloat[G]);
    BigExpFloat sq; mpz_t tm; mpz_t td; mpz_init(tm); mpz_init(td);
    for (uint32_t i = 0; i < N; ++i) { const auto& r = X.rows[i]; for (size_t c = 0; c < r.n; ++c) {
        BigExpFloat& sg = s[group(i, r.jk[c] / N, r.jk[c] % N)];
        for (int d = 0; d < 8; ++d) if (!r.val[c].c[d].is_zero) { bef_mul(sq, r.val[c].c[d], r.val[c].c[d]); bef_add_inplace(sg, sq, guard_bits, tm, td); } } }
    for (size_t g = 0; g < G; ++g) if (!s[g].is_zero) { bef_sqrt(s[g]); ds.add(bef_log2(s[g])); }
    for (uint32_t i = 0; i < N; ++i) { auto& r = X.rows[i]; for (size_t c = 0; c < r.n; ++c) {
        const BigExpFloat& sg = s[group(i, r.jk[c] / N, r.jk[c] % N)];
        for (int d = 0; d < 8; ++d) if (!r.val[c].c[d].is_zero) bef_div_inplace(r.val[c].c[d], sg); } }
    if (only) only->set_from(s[0]);
    mpz_clear(tm); mpz_clear(td);
}
static void copy_sparse(const SparseTensor<BigExpOctonion>& X, SparseTensor<BigExpOctonion>& Y) {
    Y.reset(X.N);
    for (int i = 0; i < X.N; ++i) {
        const auto& r = X.rows[static_cast<size_t>(i)]; auto& q = Y.rows[static_cast<size_t>(i)];
        q.jk = r.jk; q.n = r.n; q.val.reset(r.n ? new BigExpOctonion[r.n] : nullptr);
        for (size_t c = 0; c < r.n; ++c) q.val[c].set_from(r.val[c]);
    }
}
// The real array of the sums of the 8 squares of the cells of X (same cells; never zero where X is not)
static void abs2_sparse(const SparseTensor<BigExpOctonion>& X, SparseTensor<BigExpFloat>& Y, unsigned long guard_bits) {
    Y.reset(X.N);
    BigExpFloat sq; mpz_t tm; mpz_t td; mpz_init(tm); mpz_init(td);
    for (int i = 0; i < X.N; ++i) {
        const auto& r = X.rows[static_cast<size_t>(i)]; auto& q = Y.rows[static_cast<size_t>(i)];
        q.jk = r.jk; q.n = r.n; q.val.reset(r.n ? new BigExpFloat[r.n] : nullptr);
        for (size_t c = 0; c < r.n; ++c) {
            if (!r.val[c].c[0].is_zero) bef_mul(q.val[c], r.val[c].c[0], r.val[c].c[0]);
            for (int d = 1; d < 8; ++d) if (!r.val[c].c[d].is_zero) { bef_mul(sq, r.val[c].c[d], r.val[c].c[d]); bef_add_inplace(q.val[c], sq, guard_bits, tm, td); }
        }
    }
    mpz_clear(tm); mpz_clear(td);
}
// Every nonzero cell of P divided by sqrt of the same cell of Q (Q = real Tri of the sums of squares: nonzero wherever P is)
static void divide_by_root_of_cells(SparseTensor<BigExpOctonion>& P, const SparseTensor<BigExpFloat>& Q, DivSummary& ds) {
    BigExpFloat d;
    const uint32_t N = static_cast<uint32_t>(P.N);
    for (int i = 0; i < P.N; ++i) { auto& r = P.rows[static_cast<size_t>(i)]; for (size_t c = 0; c < r.n; ++c) {
        const BigExpFloat* q = Q.find(i, static_cast<int>(r.jk[c] / N), static_cast<int>(r.jk[c] % N));
        if (!q) throw std::runtime_error("cell mode: the sum of squares is zero where Tri is not");
        d.set_from(*q); bef_sqrt(d); ds.add(bef_log2(d));
        for (int e = 0; e < 8; ++e) if (!r.val[c].c[e].is_zero) bef_div_inplace(r.val[c].c[e], d); } }
}
// n_part[d] = number of cells with the part d not zero
static void count_parts(const SparseTensor<BigExpOctonion>& M, size_t n_part[8]) {
    for (int d = 0; d < 8; ++d) n_part[d] = 0;
    for (const auto& r : M.rows) for (size_t c = 0; c < r.n; ++c) for (int d = 0; d < 8; ++d) if (!r.val[c].c[d].is_zero) ++n_part[d];
}
""")

# ---------------------------------------------------------------------------------------------------------------------
# 1 点目: main（表を作る、型の名前、組み込みの出発状態と種の行き先、数える列）
# ---------------------------------------------------------------------------------------------------------------------
rep("main: the product table is made", 1,
    r"""        g_P = cfg.prec_bits;
""", r"""        g_P = cfg.prec_bits;
        make_oct_tables();  // bitexact_v1_2: the product table of the octonion basis, from cd_mul
""")
rep("main: type of the builder", 1,
    "        SparseBuilder<BigExpComplex> B;\n",
    "        SparseBuilder<BigExpOctonion> B;\n")
rep("main: builtin start state goes to the part 0", 1,
    "static_cast<int>(f % Nb)).re.set_from(*kv.second);\n",
    "static_cast<int>(f % Nb)).c[0].set_from(*kv.second);\n")
rep("main: seeds go to the parts 0 and 1", 1,
    r"""                BigExpComplex& cell = B.at(sd.i, sd.j, sd.k);
                bef_add_inplace(sd.is_imag ? cell.im : cell.re, seed_bef, guard_bits, tmp_m, tmp_diff);
""", r"""                BigExpOctonion& cell = B.at(sd.i, sd.j, sd.k);
                bef_add_inplace(sd.is_imag ? cell.c[1] : cell.c[0], seed_bef, guard_bits, tmp_m, tmp_diff);
""")
rep("main: type of the state", 1,
    "        SparseTensor<BigExpComplex> M, P;\n",
    "        SparseTensor<BigExpOctonion> M, P;\n")
rep("main: columns of imaginary_part.tsv", 1,
    r"""        imf << "tau\tcells_not_zero\tcells_with_real_part_not_zero\tcells_with_imaginary_part_not_zero\n";
""", r"""        imf << "tau\tcells_not_zero\tcells_with_real_part_not_zero\tcells_with_imaginary_part_not_zero";
        for (int d = 2; d < 8; ++d) imf << "\tcells_with_part_" << d << "_not_zero";
        imf << "\n";
""")
rep("main: a row of imaginary_part.tsv", 1,
    r"""            size_t n_re = 0, n_im = 0;
            count_parts(M, n_re, n_im);
            imf << tau << "\t" << st.nz << "\t" << n_re << "\t" << n_im << "\n";
""", r"""            size_t n_part[8];
            count_parts(M, n_part);
            imf << tau << "\t" << st.nz;
            for (int d = 0; d < 8; ++d) imf << "\t" << n_part[d];
            imf << "\n";
""")
rep("main: type of the three sides", 1,
    "                SparseTensor<BigExpComplex> SA, SB, SC;  // sides p-q, q-r, r-p with unit length\n",
    "                SparseTensor<BigExpOctonion> SA, SB, SC;  // sides p-q, q-r, r-p with unit length\n")
rep("main: count of the parts for run_meta.json", 1,
    r"""            size_t n_re = 0, n_im = 0;
            count_parts(M, n_re, n_im);
            std::ofstream mf(out_dir / "run_meta.json");
""", r"""            size_t n_part[8];
            count_parts(M, n_part);
            std::ofstream mf(out_dir / "run_meta.json");
""")
rep("main: counts written to run_meta.json", 1,
    r"""            mf << "  \"final_cells_with_real_part_not_zero\": " << n_re << ",\n";
            mf << "  \"final_cells_with_imaginary_part_not_zero\": " << n_im << ",\n";
""", r"""            mf << "  \"final_cells_with_real_part_not_zero\": " << n_part[0] << ",\n";
            mf << "  \"final_cells_with_imaginary_part_not_zero\": " << n_part[1] << ",\n";
            for (int d = 2; d < 8; ++d) mf << "  \"final_cells_with_part_" << d << "_not_zero\": " << n_part[d] << ",\n";
""")

# ---------------------------------------------------------------------------------------------------------------------
# 付随: エンジン名、セルの説明の文字列、終了時の表示
# ---------------------------------------------------------------------------------------------------------------------
rep("name of the engine in run_meta.json", 0,
    r"""            mf << "  \"engine\": \"tri_bitexact_complex_normalization_by_parameter_engine_bitexact_v1_1\",\n";
""", r"""            mf << "  \"engine\": \"tri_bitexact_octonion_product_in_the_order_of_the_formula_engine_bitexact_v1_2\",\n";
""")
rep("description of the cells in run_meta.json", 0,
    r"""            mf << "  \"cells\": \"complex, product without conjugate, size of a cell a^2 + b^2\",\n";
""", r"""            mf << "  \"cells\": \"octonion (8 real parts, product table from cd_mul), product (T_ipq T_qjr) T_rpk in the order of the formula, no conjugate, size of a cell the sum of the 8 squares\",\n";
""")
rep("line printed at the end", 0,
    '        std::cout << "Done [bitexact_v1_1]: N="',
    '        std::cout << "Done [bitexact_v1_2]: N="')

# ---------------------------------------------------------------------------------------------------------------------
# 書き出しと、残りの確認
# ---------------------------------------------------------------------------------------------------------------------
import re as _re
is_comment = lambda l: l.lstrip().startswith("//")
(HERE / f"{NAME}.cpp").write_text(s, encoding="utf-8")
d = "".join(difflib.unified_diff(SRC.splitlines(True), s.splitlines(True), "bitexact_v1_1/" + OLD.name, f"bitexact_v1_2/{NAME}.cpp", n=2))
(HERE / "diff_v1_1_to_bitexact_v1_2.txt").write_text(d, encoding="utf-8")
print("bitexact_v1_1 ", h(SRC), len(SRC.splitlines()), "lines")
print("bitexact_v1_2 ", h(s), len(s.splitlines()), "lines")
dl = [l for l in d.splitlines() if l[:1] in "+-" and l[:3] not in ("+++", "---")]
print("diff: lines removed from v1_1:", sum(l[0] == "-" for l in dl), " lines added:", sum(l[0] == "+" for l in dl))
print("      of these, not comment lines: removed", sum(l[0] == "-" and not is_comment(l[1:]) and l[1:].strip() != "" for l in dl),
      " added", sum(l[0] == "+" and not is_comment(l[1:]) and l[1:].strip() != "" for l in dl))
for word, pat in (("BigExpComplex", r"BigExpComplex"), ("bec_", r"\bbec_"), (".re or .im (a member)", r"\.(re|im)\b"),
                  ("EntryPv, EntryRKv, EntryJv", r"\bEntry(Pv|RKv|Jv)\b"), ("has_qr or has_q", r"\bhas_qr?\b")):
    hits = [(n, l) for n, l in enumerate(s.splitlines(), 1) if _re.search(pat, l) and not is_comment(l)]
    print(f"lines of code (not comment lines) of v1_2 that still contain {word}:", len(hits))
    for n, l in hits: print("   ", n, l)
vm = [(n, l.strip()) for n, l in enumerate(s.splitlines(), 1) if "vmul(" in l and not is_comment(l) and "static inline" not in l]
print("calls of vmul in v1_2 (line, text):")
for n, l in vm: print("   ", n, l)

# 置き換えた範囲（v1_1 の行番号）
BLOCKS.sort(key=lambda b: b[2])
POINT = {0: "accompanying (name / description string)", 1: "point 1 (octonion cells)", 2: "point 2 (order of the product)"}
rows = ["label\tpoint\tfirst_line_in_v1_1\tlast_line_in_v1_1\n"]
rows.append("header of v1_2 put before line 1 (the header of v1_1 follows it unchanged)\taccompanying (header)\t1\t1\n")
for label, point, a, b in BLOCKS: rows.append(f"{label}\t{POINT[point]}\t{a}\t{b}\n")
(HERE / "touched_lines_of_v1_1_by_block_20261227.txt").write_text("".join(rows), encoding="utf-8")
print("replaced spans (lines of v1_1):")
for r in rows[1:]: print("   ", r.rstrip("\n"))
for (l1, p1, a1, b1), (l2, p2, a2, b2) in zip(BLOCKS, BLOCKS[1:]): assert b1 < a2, f"spans overlap: {l1} / {l2}"

# ---------------------------------------------------------------------------------------------------------------------
# Makefile（v1_1 のものを写し、名前だけ替える）
# ---------------------------------------------------------------------------------------------------------------------
MK_OLD = (OLD_DIR / "Makefile").read_text(encoding="utf-8"); mk = MK_OLD
for old, new in (("# bitexact_v1_1_from_v0_8_complex_cells_normalization_by_parameter:", "# bitexact_v1_2_from_v1_1_octonion_cells_product_in_the_order_of_the_formula:"),
                 (f"TARGET := {OLD_NAME}\n", f"TARGET := {NAME}\n"),
                 (f"SRC := {OLD_NAME}.cpp\n", f"SRC := {NAME}.cpp\n")):
    assert mk.count(old) == 1, f"Makefile: found {mk.count(old)} times: {old!r}"
    mk = mk.replace(old, new)
(HERE / "Makefile").write_text(mk, encoding="utf-8")
md = [l for l in difflib.unified_diff(MK_OLD.splitlines(), mk.splitlines(), "v1_1/Makefile", "v1_2/Makefile", n=0, lineterm="") if l[:1] in "+-" and l[:3] not in ("+++", "---")]
print("Makefile: lines changed from the Makefile of v1_1:")
for l in md: print("   ", l)
