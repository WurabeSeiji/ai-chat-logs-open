#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""v0_5 のソースから、系 0 と系 R の 2 本のエンジンを作る（置き換えは全部この中。1 か所でも合わなければ止まる）。差分も書き出す。2026-12-22"""
import difflib, hashlib, pathlib

HERE = pathlib.Path(__file__).resolve().parent
OLD = HERE.parent / "bigexp_v0_5_sparse_seed_every_step_on_chosen_cells" / "tri_bigexp_sparse_seed_every_step_on_chosen_cells_engine.cpp"
SRC = OLD.read_text(encoding="utf-8")

HEAD0 = """// tri_system_0_engine.cpp   (bigexp_v0_6, SYSTEM 0: Tri only)   2026-12-22
//
// Rule:  T(tau+1) = Tri(T(tau)),  Tri(T)_ijk = sum_pqr T_ipq T_qjr T_rpk.  Nothing else.
//   No division, no norm, no mixing, no damping, no seed after the start. The whole size is kept:
//   T = M * 2^E, E is an integer without limit (only exact powers of 2 are moved from M to E).
//   Options of older versions that change the rule (--kappa, --sign-align, --antisym, --complex, --seed-imag,
//   --seed-all-*) are not accepted: the engine stops with an error.
// Made from bigexp_v0_5 by make_the_two_engines_from_v0_5_20261222.py. The Tri computation, the order of every
//   sum, every rounding and the state file are untouched (checked against v0_5, not assumed).
// New record (both systems): plate_sizes.tsv = for every tau and every plate j (second index) that is not zero:
//   the size sqrt(sum_ik M_ijk^2) of the stored state M. All digits (hex mantissa and exponent) and log2 as a double.
//
"""
HEADR = """// tri_system_R_engine.cpp   (bigexp_v0_6, SYSTEM R: Tri, then the size of every plate is set to 1)   2026-12-22
//
// Rule:  P = Tri(T(tau));  for every plate j (second index) with P not zero:  r_j = sqrt(sum_ik P_ijk^2),
//        T(tau+1)_ijk = P_ijk / r_j.   A plate that is exactly zero stays zero.
//   THIS IS A DIFFERENT RULE FROM Tri. It divides by a norm. It is a comparison system: it is used to see what the
//   size does in system 0. Whether such a normalization is right is an open question.
//   The divided sizes r_j are never thrown away: divided_sizes.tsv keeps all digits for every tau and every plate.
//   E stays 0. The start state must have plates of size 1: give --set-plates-to-1-at-start for a fresh start (the
//   divided sizes are recorded at tau_start); without it the engine checks the sizes and stops if they are not 1
//   (so a run resumed from a saved state is not touched and equals the continuous run).
//   Options that change the rule in other ways are not accepted (the same list as in system 0).
// Made from bigexp_v0_5 by make_the_two_engines_from_v0_5_20261222.py. The Tri computation is untouched.
//   Order of the sums in r_j: i ascending, then k ascending; one thread. sqrt and division are GMP mpf (truncating).
//
"""

PLATE = r'''
// ===== NEW in v0_6: size of every plate (second index) =====
static void bef_sqrt(BigExpFloat& x) {
    if (x.is_zero) return;
    if (mpz_odd_p(x.e)) { mpf_div_2exp(x.m, x.m, 1); mpz_add_ui(x.e, x.e, 1); }
    mpf_sqrt(x.m, x.m);
    mpz_divexact_ui(x.e, x.e, 2);
    x.normalize();
}
static double bef_log2(const BigExpFloat& x) {
    long es = 0;
    double d = mpf_get_d_2exp(&es, x.m);
    return std::log2(d) + static_cast<double>(es) + mpz_get_d(x.e);
}
struct PlateSizes {
    std::unique_ptr<BigExpFloat[]> s;
    std::vector<size_t> nz;
};
static void plate_sizes(const SparseTensor<BigExpFloat>& X, unsigned long guard_bits, PlateSizes& R) {
    const uint32_t N = static_cast<uint32_t>(X.N);
    R.s.reset(new BigExpFloat[N]);
    R.nz.assign(N, 0);
    BigExpFloat sq;
    mpf_t tm; mpz_t td;
    mpf_init(tm); mpz_init(td);
    for (const auto& r : X.rows)
        for (size_t c = 0; c < r.n; ++c) {
            const uint32_t j = r.jk[c] / N;
            bef_mul(sq, r.val[c], r.val[c]);
            bef_add_inplace(R.s[j], sq, guard_bits, tm, td);
            ++R.nz[j];
        }
    for (uint32_t j = 0; j < N; ++j) bef_sqrt(R.s[j]);
    mpf_clear(tm); mpz_clear(td);
}
static void write_plate_sizes(std::ofstream& f, long long tau, const PlateSizes& R) {
    for (size_t j = 0; j < R.nz.size(); ++j)
        if (!R.s[j].is_zero)
            f << tau << "\t" << j << "\t" << R.nz[j] << "\t" << bef_log2(R.s[j]) << "\t"
              << mpf_to_hex_token_full(R.s[j].m) << "\t" << mpz_to_dec(R.s[j].e) << "\n";
    f.flush();
}
@DIV@// ===== END NEW in v0_6 =====

'''
DIV = r'''static void divide_plates(SparseTensor<BigExpFloat>& X, const PlateSizes& R) {
    const uint32_t N = static_cast<uint32_t>(X.N);
    for (auto& r : X.rows)
        for (size_t c = 0; c < r.n; ++c) {
            const BigExpFloat& s = R.s[r.jk[c] / N];
            BigExpFloat& v = r.val[c];
            mpf_div(v.m, v.m, s.m);
            mpz_sub(v.e, v.e, s.e);
            v.normalize();
        }
}
static void check_plates_are_1(const PlateSizes& R, unsigned long prec) {
    mpf_t d; mpf_init(d);
    for (size_t j = 0; j < R.nz.size(); ++j) {
        if (R.s[j].is_zero) continue;
        if (!mpz_fits_slong_p(R.s[j].e)) throw std::runtime_error("plate size is not 1 (use --set-plates-to-1-at-start)");
        const long e = mpz_get_si(R.s[j].e);
        if (e > 1 || e < 0) throw std::runtime_error("plate size is not 1 (use --set-plates-to-1-at-start)");
        mpf_set(d, R.s[j].m);
        if (e == 1) mpf_mul_2exp(d, d, 1);
        mpf_sub_ui(d, d, 1);
        long es = 0;
        const double m = mpf_get_d_2exp(&es, d);
        if (m != 0 && es > -static_cast<long>(prec) + 16) throw std::runtime_error("plate size is not 1 (use --set-plates-to-1-at-start)");
    }
    mpf_clear(d);
}
'''


def make(system):
    s = SRC

    def rep(a, b, n=1):
        nonlocal s
        assert s.count(a) == n, (system, s.count(a), a[:80]); s = s.replace(a, b)

    R = system == "R"
    # 規則を変える引数を受け付けない
    gone = ['        else if (arg == "--seed-imag") { cfg.seeds.push_back(parse_seed(need(arg), true)); cfg.complex_mode = true; }\n',
            '        else if (arg == "--complex") cfg.complex_mode = true;\n', '        else if (arg == "--kappa") cfg.kappa_str = need(arg);\n',
            '        else if (arg == "--sign-align") cfg.sign_align = true;\n', '        else if (arg == "--antisym") cfg.antisym = true;\n',
            '        else if (arg == "--seed-all-every-step") cfg.seed_all_val = need(arg);\n', '        else if (arg == "--seed-all-sign") cfg.seed_all_sign = need(arg);\n',
            '        else if (arg == "--seed-all-only-cells-zero-at-start") cfg.seed_all_only_zero_at_start = true;  // NEW in v0_5\n',
            '        else if (arg == "--seed-all-origin") { cfg.seed_all_origin = std::stoll(need(arg)); cfg.seed_all_origin_set = true; }\n']
    for g in gone:
        rep(g, "")
    for l in ['        << "  --kappa <val>                       Mixing parameter in (0,1] (default: 1 = pure Tri)\\n"\n', '        << "  --sign-align                        Align sign of P_sc with M when kappa < 1\\n"\n',
              '        << "  --antisym                           Project Q onto Lambda^3 each step (default: off)\\n"\n']:
        rep(l, "")
    a = s.index('        << "  --seed-all-every-step <val>'); b = s.index('(default: the starting tau)\\n";\n', a) + len('(default: the starting tau)\\n";\n')
    s = s[:a] + ('        << "  --set-plates-to-1-at-start          Divide every plate of the start state by its size (fresh start)\\n"\n' if R else "") + '        ;\n' + s[b:]
    rep("int main(int argc, char** argv) {", PLATE.replace("@DIV@", DIV if R else "") + "int main(int argc, char** argv) {")
    if R:
        rep("    bool seed_all_only_zero_at_start = false;  // NEW in v0_5\n", "    bool seed_all_only_zero_at_start = false;  // NEW in v0_5\n    bool set_plates_at_start = false;  // NEW in v0_6 system R\n")
        rep('        else throw std::runtime_error("Unknown argument: " + arg);', '        else if (arg == "--set-plates-to-1-at-start") cfg.set_plates_at_start = true;\n        else throw std::runtime_error("Unknown argument: " + arg);')
    head = '"tau\\tplate_j\\tnz\\tlog2_size\\tsize_mantissa_hex\\tsize_exponent2\\n"'
    start = '        BigExpStats st0 = measure_sparse(M, guard_bits);\n'
    if R:
        rep(start, f'''        std::ofstream divf(out_dir / "divided_sizes.tsv"), platef(out_dir / "plate_sizes.tsv");
        divf << {head}; platef << {head};
        divf << std::setprecision(17); platef << std::setprecision(17);
        PlateSizes psz;
        if (mpz_sgn(E) != 0) {{ if (!cfg.set_plates_at_start) throw std::runtime_error("E of the start state is not 0"); }}
        plate_sizes(M, guard_bits, psz);
        if (cfg.set_plates_at_start) {{
            write_plate_sizes(divf, tau_start, psz);  // sizes of the stored values; the given state is stored * 2^E
            divide_plates(M, psz);
            mpz_set_ui(E, 0);
            plate_sizes(M, guard_bits, psz);
        }} else {{
            check_plates_are_1(psz, actual_prec);
        }}
        write_plate_sizes(platef, tau_start, psz);
''' + start)
        rep("            scale_pow2_sparse(P, k_tri);\n\n            mpz_set_ui(k_mix, 0);\n            if (is_pure_tri) {\n                M.swap_with(P);\n                mpz_mul_ui(E, E, 3);\n                mpz_add(E, E, k_tri);\n",
            "            // SYSTEM R: every plate is divided by its own size; the sizes are recorded with all digits\n            plate_sizes(P, guard_bits, psz);\n            write_plate_sizes(divf, tau, psz);\n            divide_plates(P, psz);\n\n            mpz_set_ui(k_mix, 0);\n            if (is_pure_tri) {\n                M.swap_with(P);\n")
    else:
        rep(start, f'''        std::ofstream platef(out_dir / "plate_sizes.tsv");
        platef << {head};
        platef << std::setprecision(17);
        PlateSizes psz;
        plate_sizes(M, guard_bits, psz);
        write_plate_sizes(platef, tau_start, psz);
''' + start)
    rep("            write_traj_row(tau, k_tri, k_mix, st);\n", "            write_traj_row(tau, k_tri, k_mix, st);\n            plate_sizes(M, guard_bits, psz);\n            write_plate_sizes(platef, tau, psz);\n")
    rep("tri_bigexp_sparse_seed_every_step_on_chosen_cells_engine_v0_5", f"tri_system_{system}_engine_v0_6", 2)
    rep('            mf << "  \\"storage\\": \\"sparse_row_blocked\\",\\n";\n', '            mf << "  \\"rule\\": \\"' + ("Tri, then every plate (second index) divided by its size" if R else "Tri only") + '\\",\\n";\n            mf << "  \\"storage\\": \\"sparse_row_blocked\\",\\n";\n')
    rep('Done [bigexp]: N=', f'Done [system {system}]: N=', SRC.count('Done [bigexp]: N='))
    s = (HEADR if R else HEAD0) + "// Header of v0_5 follows.\n//\n" + s
    name = f"tri_system_{system}_engine"
    d = HERE / ("system_R_every_plate_size_1" if R else "system_0_tri_only")
    (d / (name + ".cpp")).write_text(s, encoding="utf-8")
    (d / f"diff_v0_5_to_system_{system}.txt").write_text("".join(difflib.unified_diff(SRC.splitlines(True), s.splitlines(True), "v0_5", name + ".cpp")), encoding="utf-8")
    mk = (OLD.parent / "Makefile").read_text(encoding="utf-8").replace("tri_bigexp_sparse_seed_every_step_on_chosen_cells_engine", name).replace("bigexp_v0_5_sparse_seed_every_step_on_chosen_cells", f"bigexp_v0_6 system {system}")
    (d / "Makefile").write_text(mk, encoding="utf-8")
    print(name, len(s.splitlines()), "lines, sha256", hashlib.sha256(s.encode()).hexdigest()[:16])


print("v0_5", len(SRC.splitlines()), "lines, sha256", hashlib.sha256(SRC.encode()).hexdigest()[:16])
make("0"); make("R")
