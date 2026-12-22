#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""v0_5 のソースから、正規化のしかたを引数 --normalize で切り替える 1 本のエンジン（v0_7）を作る。1 か所でも置き換えが合わなければ止まる。2026-12-22"""
import difflib, hashlib, pathlib

HERE = pathlib.Path(__file__).resolve().parent
OLD = HERE.parent / "bigexp_v0_5_sparse_seed_every_step_on_chosen_cells" / "tri_bigexp_sparse_seed_every_step_on_chosen_cells_engine.cpp"
SRC = OLD.read_text(encoding="utf-8"); s = SRC
NAME = "tri_normalization_by_parameter_engine"


def rep(a, b, n=1):
    global s
    assert s.count(a) == n, (s.count(a), a[:90]); s = s.replace(a, b)


HEAD = """// tri_normalization_by_parameter_engine.cpp   (bigexp_v0_7)   2026-12-22
//
// One program, five ways of normalization, chosen by --normalize (required, no default).
//   Tri(T)_ijk = sum_pqr T_ipq T_qjr T_rpk.   One step T -> T':
//   none      T' = Tri(T).  No division. The whole size is kept as 2^E (as in v0_5; same bits).
//   whole     T' = Tri(T) / R,  R = sqrt(sum over all cells of Tri(T)^2).
//   block8    the N x N x N array is cut into blocks of 8 x 8 x 8 cells; every block of Tri(T) is divided by its own
//             sqrt(sum of squares).  (N = 8: the same as whole.)
//   cell      T'_ijk = Tri(T)_ijk / sqrt( sum_pqr (T_ipq T_qjr T_rpk)^2 ): every updated cell is divided by the
//             root of the sum of the squares of the triangles that were added into it.
//   triangle  T'_ijk = sum_pqr T_ipq T_qjr T_rpk / ( a_pq b_qr c_rp ),  a_pq = sqrt(sum_i T_ipq^2),
//             b_qr = sqrt(sum_j T_qjr^2),  c_rp = sqrt(sum_k T_rpk^2): every triangle (p,q,r) is divided by the
//             product of the lengths of its three sides BEFORE the sum. A triangle with a side of length exactly 0
//             is not added.
//   A block or a cell that is exactly zero stays zero (nothing is divided by zero). There is no threshold.
//   In all modes but none, E stays 0. Rounding: GMP mpf (truncating), as in v0_5, also for sqrt and division.
// The divided numbers: whole: every step, all digits (divided_whole.tsv). Every mode: divided_summary.tsv = number,
//   smallest and largest log2 of the divided numbers at every step. They follow from the state of the step before.
// The start state is used as it is given (it is not divided).
// Options of v0_5 that change the rule in other ways (--kappa, --sign-align, --antisym, --complex, --seed-imag,
//   --seed-all-*) are not accepted. Made from v0_5 by make_the_engine_from_v0_5_20261222.py.
//
"""
gone = ['        else if (arg == "--seed-imag") { cfg.seeds.push_back(parse_seed(need(arg), true)); cfg.complex_mode = true; }\n', '        else if (arg == "--complex") cfg.complex_mode = true;\n',
        '        else if (arg == "--kappa") cfg.kappa_str = need(arg);\n', '        else if (arg == "--sign-align") cfg.sign_align = true;\n', '        else if (arg == "--antisym") cfg.antisym = true;\n',
        '        else if (arg == "--seed-all-every-step") cfg.seed_all_val = need(arg);\n', '        else if (arg == "--seed-all-sign") cfg.seed_all_sign = need(arg);\n',
        '        else if (arg == "--seed-all-only-cells-zero-at-start") cfg.seed_all_only_zero_at_start = true;  // NEW in v0_5\n',
        '        else if (arg == "--seed-all-origin") { cfg.seed_all_origin = std::stoll(need(arg)); cfg.seed_all_origin_set = true; }\n',
        '        << "  --kappa <val>                       Mixing parameter in (0,1] (default: 1 = pure Tri)\\n"\n', '        << "  --sign-align                        Align sign of P_sc with M when kappa < 1\\n"\n',
        '        << "  --antisym                           Project Q onto Lambda^3 each step (default: off)\\n"\n']
for g in gone:
    rep(g, "")
a = s.index('        << "  --seed-all-every-step <val>'); e = '(default: the starting tau)\\n";\n'; b = s.index(e, a) + len(e)
s = s[:a] + '        << "  --normalize <none|whole|block8|cell|triangle>   Way of normalization (required)\\n";\n' + s[b:]
rep("    bool seed_all_only_zero_at_start = false;  // NEW in v0_5\n", "    bool seed_all_only_zero_at_start = false;  // NEW in v0_5\n    std::string normalize;                     // NEW in v0_7 (required)\n")
rep('        else throw std::runtime_error("Unknown argument: " + arg);', '        else if (arg == "--normalize") cfg.normalize = need(arg);\n        else throw std::runtime_error("Unknown argument: " + arg);')
rep('    if (cfg.out_dir.empty()) throw std::runtime_error("--out-dir is required");\n', '''    if (cfg.out_dir.empty()) throw std::runtime_error("--out-dir is required");
    if (cfg.normalize != "none" && cfg.normalize != "whole" && cfg.normalize != "block8" && cfg.normalize != "cell" && cfg.normalize != "triangle")
        throw std::runtime_error("--normalize none|whole|block8|cell|triangle is required");
''')

# 三角形ごと：3 本の辺に別々の配列を渡せる Tri。v0_5 の compute_tri_sparse の写しで、和の順序は同じ
a = s.index("template <class V>\nstatic void compute_tri_sparse("); b = s.index("// =============================================================================\n// Scaling & Telemetry", a)
f3 = s[a:b]


def r3(x, y):
    global f3
    assert f3.count(x) == 1, (f3.count(x), x[:80]); f3 = f3.replace(x, y)


r3("static void compute_tri_sparse(const SparseTensor<V>& M, SparseTensor<V>& P,", "static void compute_tri_sparse_3(const SparseTensor<V>& M, const SparseTensor<V>& MB, const SparseTensor<V>& MC, SparseTensor<V>& P,")
r3("            const V* v = &row.val[c_i];\n", "            const V* v = &row.val[c_i];\n            const V* vb = &MB.rows[static_cast<size_t>(a)].val[c_i];  // the same cell, side q-r\n            const V* vc = &MC.rows[static_cast<size_t>(a)].val[c_i];  // the same cell, side r-p\n")
r3("rpk_by_p[b].push_back({a, c, v});", "rpk_by_p[b].push_back({a, c, vc});"); r3("qjr_by_qr[qr].push_back({b, v});", "qjr_by_qr[qr].push_back({b, vb});")
NEW = "// ===== NEW in v0_7 =====\n// compute_tri_sparse with one array for each side of the triangle (same nonzero cells); a copy of the function above.\n" + f3 + r'''
static void bef_sqrt(BigExpFloat& x) {
    if (x.is_zero) return;
    if (mpz_odd_p(x.e)) { mpf_div_2exp(x.m, x.m, 1); mpz_add_ui(x.e, x.e, 1); }
    mpf_sqrt(x.m, x.m);
    mpz_divexact_ui(x.e, x.e, 2);
    x.normalize();
}
static inline void bef_div_inplace(BigExpFloat& v, const BigExpFloat& d) {
    mpf_div(v.m, v.m, d.m);
    mpz_sub(v.e, v.e, d.e);
    v.normalize();
}
static double bef_log2(const BigExpFloat& x) {
    long es = 0;
    const double d = mpf_get_d_2exp(&es, x.m);
    return std::log2(std::fabs(d)) + static_cast<double>(es) + mpz_get_d(x.e);
}
struct DivSummary { size_t n = 0; double lo = 0, hi = 0; void add(double l) { if (!n || l < lo) lo = l; if (!n || l > hi) hi = l; ++n; } };

// Divides every cell of X by the size of its group. group(i, j, k) in [0, G). Sum of squares in the order of the cells.
template <class F>
static void divide_by_group_size(SparseTensor<BigExpFloat>& X, size_t G, F group, unsigned long guard_bits, DivSummary& ds, BigExpFloat* only = nullptr) {
    const uint32_t N = static_cast<uint32_t>(X.N);
    std::unique_ptr<BigExpFloat[]> s(new BigExpFloat[G]);
    BigExpFloat sq; mpf_t tm; mpz_t td; mpf_init(tm); mpz_init(td);
    for (uint32_t i = 0; i < N; ++i) { const auto& r = X.rows[i]; for (size_t c = 0; c < r.n; ++c) { bef_mul(sq, r.val[c], r.val[c]); bef_add_inplace(s[group(i, r.jk[c] / N, r.jk[c] % N)], sq, guard_bits, tm, td); } }
    for (size_t g = 0; g < G; ++g) if (!s[g].is_zero) { bef_sqrt(s[g]); ds.add(bef_log2(s[g])); }
    for (uint32_t i = 0; i < N; ++i) { auto& r = X.rows[i]; for (size_t c = 0; c < r.n; ++c) bef_div_inplace(r.val[c], s[group(i, r.jk[c] / N, r.jk[c] % N)]); }
    if (only) only->set_from(s[0]);
    mpf_clear(tm); mpz_clear(td);
}
static void copy_sparse(const SparseTensor<BigExpFloat>& X, SparseTensor<BigExpFloat>& Y, bool square) {
    Y.reset(X.N);
    for (int i = 0; i < X.N; ++i) {
        const auto& r = X.rows[static_cast<size_t>(i)]; auto& q = Y.rows[static_cast<size_t>(i)];
        q.jk = r.jk; q.n = r.n; q.val.reset(r.n ? new BigExpFloat[r.n] : nullptr);
        for (size_t c = 0; c < r.n; ++c) { if (square) bef_mul(q.val[c], r.val[c], r.val[c]); else q.val[c].set_from(r.val[c]); }
    }
}
// Every nonzero cell of P divided by sqrt of the same cell of Q (Q = Tri of the squares: nonzero wherever P is)
static void divide_by_root_of_cells(SparseTensor<BigExpFloat>& P, const SparseTensor<BigExpFloat>& Q, DivSummary& ds) {
    BigExpFloat d;
    const uint32_t N = static_cast<uint32_t>(P.N);
    for (int i = 0; i < P.N; ++i) { auto& r = P.rows[static_cast<size_t>(i)]; for (size_t c = 0; c < r.n; ++c) {
        const BigExpFloat* q = Q.find(i, static_cast<int>(r.jk[c] / N), static_cast<int>(r.jk[c] % N));
        if (!q) throw std::runtime_error("cell mode: the sum of squares is zero where Tri is not");
        d.set_from(*q); bef_sqrt(d); ds.add(bef_log2(d)); bef_div_inplace(r.val[c], d); } }
}
// ===== END NEW in v0_7 =====

'''
rep("int main(int argc, char** argv) {", NEW + "int main(int argc, char** argv) {")
start = "        BigExpStats st0 = measure_sparse(M, guard_bits);\n"
rep(start, '''        const std::string& nmode = cfg.normalize;
        std::ofstream dsf(out_dir / "divided_summary.tsv"), dwf;
        dsf << "tau\\tnumber_of_divisors\\tlog2_smallest\\tlog2_largest\\n" << std::setprecision(17);
        if (nmode == "whole") { dwf.open(out_dir / "divided_whole.tsv"); dwf << "tau\\tlog2_R\\tR_mantissa_hex\\tR_exponent2\\n" << std::setprecision(17); }
        if (nmode == "block8" && M.N % 8 != 0) throw std::runtime_error("block8 needs N divisible by 8");
        if (nmode != "none" && mpz_sgn(E) != 0) throw std::runtime_error("the start state has E != 0");
''' + start)
rep("            compute_tri_sparse(M, P, guard_bits, cfg.threads);\n", '''            DivSummary ds;
            if (nmode == "triangle") {
                const size_t Nn = static_cast<size_t>(M.N);
                SparseTensor<BigExpFloat> SA, SB, SC;  // sides p-q, q-r, r-p with unit length
                copy_sparse(M, SA, false); copy_sparse(M, SB, false); copy_sparse(M, SC, false);
                divide_by_group_size(SA, Nn * Nn, [Nn](size_t, size_t j, size_t k) { return j * Nn + k; }, guard_bits, ds);
                divide_by_group_size(SB, Nn * Nn, [Nn](size_t i, size_t, size_t k) { return i * Nn + k; }, guard_bits, ds);
                divide_by_group_size(SC, Nn * Nn, [Nn](size_t i, size_t j, size_t) { return i * Nn + j; }, guard_bits, ds);
                compute_tri_sparse_3(SA, SB, SC, P, guard_bits, cfg.threads);
            } else {
                compute_tri_sparse(M, P, guard_bits, cfg.threads);
            }
''')
rep("            scale_pow2_sparse(P, k_tri);\n\n            mpz_set_ui(k_mix, 0);\n            if (is_pure_tri) {\n                M.swap_with(P);\n                mpz_mul_ui(E, E, 3);\n                mpz_add(E, E, k_tri);\n",
    '''            if (nmode == "none") {
                scale_pow2_sparse(P, k_tri);
            } else if (nmode == "whole") {
                BigExpFloat Rw;
                divide_by_group_size(P, 1, [](size_t, size_t, size_t) { return size_t(0); }, guard_bits, ds, &Rw);
                dwf << tau << "\\t" << bef_log2(Rw) << "\\t" << mpf_to_hex_token_full(Rw.m) << "\\t" << mpz_to_dec(Rw.e) << "\\n"; dwf.flush();
            } else if (nmode == "block8") {
                const size_t B = static_cast<size_t>(M.N) / 8;
                divide_by_group_size(P, B * B * B, [B](size_t i, size_t j, size_t k) { return ((i / 8) * B + j / 8) * B + k / 8; }, guard_bits, ds);
            } else if (nmode == "cell") {
                SparseTensor<BigExpFloat> S2, Q2;
                copy_sparse(M, S2, true);
                compute_tri_sparse(S2, Q2, guard_bits, cfg.threads);
                divide_by_root_of_cells(P, Q2, ds);
            }
            if (nmode != "none") { dsf << tau << "\\t" << ds.n << "\\t" << ds.lo << "\\t" << ds.hi << "\\n"; dsf.flush(); }

            mpz_set_ui(k_mix, 0);
            if (is_pure_tri) {
                M.swap_with(P);
                if (nmode == "none") {
                    mpz_mul_ui(E, E, 3);
                    mpz_add(E, E, k_tri);
                }
''')
rep("tri_bigexp_sparse_seed_every_step_on_chosen_cells_engine_v0_5", NAME + "_v0_7", 2)
rep('            mf << "  \\"storage\\": \\"sparse_row_blocked\\",\\n";\n', '            mf << "  \\"normalize\\": \\"" << cfg.normalize << "\\",\\n";\n            mf << "  \\"storage\\": \\"sparse_row_blocked\\",\\n";\n')
rep("Done [bigexp]: N=", "Done [v0_7]: N=", SRC.count("Done [bigexp]: N="))
s = HEAD + "// Header of v0_5 follows.\n//\n" + s
(HERE / (NAME + ".cpp")).write_text(s, encoding="utf-8")
(HERE / "diff_v0_5_to_v0_7.txt").write_text("".join(difflib.unified_diff(SRC.splitlines(True), s.splitlines(True), "v0_5", NAME + ".cpp")), encoding="utf-8")
(HERE / "Makefile").write_text((OLD.parent / "Makefile").read_text(encoding="utf-8").replace("tri_bigexp_sparse_seed_every_step_on_chosen_cells_engine", NAME).replace("bigexp_v0_5_sparse_seed_every_step_on_chosen_cells", "bigexp_v0_7_normalization_by_parameter"), encoding="utf-8")
print("v0_5 sha256", hashlib.sha256(SRC.encode()).hexdigest()[:16], "->", NAME, len(s.splitlines()), "lines, sha256", hashlib.sha256(s.encode()).hexdigest()[:16])
