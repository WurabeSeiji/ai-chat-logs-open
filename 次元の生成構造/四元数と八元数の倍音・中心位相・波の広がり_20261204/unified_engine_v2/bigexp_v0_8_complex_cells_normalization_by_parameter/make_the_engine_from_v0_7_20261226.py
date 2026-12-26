#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""v0_7 のソースから、マスが複素数のエンジン（v0_8）を作る。切り取り・置き換えの目印が 1 か所でも合わなければ止まる。2026-12-26
v0_8 の規則: Tri(T)_ijk = Σ_pqr T_ipq T_qjr T_rpk を複素数の掛け算（共役なし）で行う。正規化で割る長さは、マス z = a + ib の大きさを a² + b² として作る。
             虚部が全部ちょうど 0 の状態からは、v0_7 と同じ演算が同じ順で行われる（実部の値・状態ファイル・trajectory.tsv が v0_7 と同じになることを、別の照合プログラムで確かめる）。
v0_7 から変えない部分: BigExpFloat・BigExpComplex と掛け算・足し算、Tri の計算（compute_tri_sparse、compute_tri_sparse_3。もともと型によらない書き方）、bef_sqrt・bef_div_inplace。
取り除く部分: v0_7 の本体で使えなくしてあった規則（kappa、sign-align、antisym、毎歩の種）と、古い複素数の経路（正規化も再開もできない）。
出力: tri_complex_normalization_by_parameter_engine.cpp と diff_v0_7_to_v0_8.txt
"""
import difflib, hashlib, pathlib

HERE = pathlib.Path(__file__).resolve().parent
OLD = HERE.parent / "bigexp_v0_7_normalization_by_parameter" / "tri_normalization_by_parameter_engine.cpp"
SRC = OLD.read_text(encoding="utf-8"); s = SRC
NAME = "tri_complex_normalization_by_parameter_engine"
BAR = "// =============================================================================\n"


def rep(a, b, n=1):
    global s
    assert s.count(a) == n, (s.count(a), a[:90]); s = s.replace(a, b)


def cut(a, b, new=""):
    """a の始まりから b の直前までを new に置き換える（a, b はそれぞれ 1 回だけ現れること）"""
    global s
    assert s.count(a) == 1 and s.count(b) == 1, (s.count(a), s.count(b), a[:70], b[:70]); i, j = s.index(a), s.index(b); assert i < j; s = s[:i] + new + s[j:]


HEAD = """// tri_complex_normalization_by_parameter_engine.cpp   (bigexp_v0_8)   2026-12-26
//
// The cells are complex numbers z = a + i b (two BigExpFloat values). Made from v0_7 by make_the_engine_from_v0_7_20261226.py.
//   Tri(T)_ijk = sum_pqr T_ipq T_qjr T_rpk  with the complex product, NO complex conjugate anywhere in the rule.
//   One step T -> T', the way of normalization chosen by --normalize (required, no default), as in v0_7.
//   The size of a cell used by the normalizations is a^2 + b^2:
//   none      T' = Tri(T).  No division. The whole size is kept as 2^E (E = 3 E + k, k = largest exponent of the
//             real and imaginary parts of Tri(T)).
//   whole     T' = Tri(T) / R,  R = sqrt(sum over all cells of (a^2 + b^2) of Tri(T)).
//   block8    every block of 8 x 8 x 8 cells of Tri(T) is divided by its own sqrt(sum of (a^2 + b^2)).
//   cell      T'_ijk = Tri(T)_ijk / sqrt( sum_pqr |T_ipq|^2 |T_qjr|^2 |T_rpk|^2 ),  |z|^2 = a^2 + b^2
//             (the sum is the real Tri of the array of the |z|^2, computed with the real code path of v0_7).
//   triangle  T'_ijk = sum_pqr T_ipq T_qjr T_rpk / ( a_pq b_qr c_rp ),  a_pq = sqrt(sum_i |T_ipq|^2),
//             b_qr = sqrt(sum_j |T_qjr|^2),  c_rp = sqrt(sum_k |T_rpk|^2).
//   The divisors are real numbers; real and imaginary parts are divided by the same divisor.
//   A block or a cell that is exactly zero stays zero (nothing is divided by zero). There is no threshold.
// When every imaginary part is exactly zero:
//   (a + i0)(c + i0): the real part is a*c plus an exact zero (bef_add_inplace returns at once for a zero),
//   the imaginary part is the sum of two exact zeros. The sums a^2 + b^2 add a^2 and skip the zero b.
//   So the same mpf operations run in the same order as in v0_7 and the imaginary parts stay exactly zero.
//   Such a state is written as FORMAT BIGEXP_HEX by the same statements as v0_7 (the same bytes as a v0_7 file);
//   a state with a nonzero imaginary part is written as FORMAT BIGEXP_COMPLEX_HEX
//   (i j k re_mantissa re_exponent im_mantissa im_exponent, all limbs, "0 0" for an exact zero).
//   Both formats are read by --init-file, so a run can be continued from any saved step with the same values.
//   That the outputs are equal to those of v0_7 is checked by a separate program, not assumed.
// Options: those of v0_7, and --seed-imag i,j,k,val (adds val to the imaginary part of one cell of the start state).
// Not in this engine: --kappa, --sign-align, --antisym, the seed at every step (v0_4, v0_5), the old --complex path.
// New output: imaginary_part.tsv = at every step the number of cells with a nonzero real part and with a nonzero
//   imaginary part. trajectory.tsv, step_times.tsv, divided_summary.tsv, divided_whole.tsv: the columns of v0_7.
//
// Header of v0_7 follows.
//
"""
assert s.startswith("// tri_normalization_by_parameter_engine.cpp   (bigexp_v0_7)"); s = HEAD + s

# --- 引数 ---
rep('        else if (arg == "--seed") cfg.seeds.push_back(parse_seed(need(arg), false));\n',
    '        else if (arg == "--seed") cfg.seeds.push_back(parse_seed(need(arg), false));\n'
    '        else if (arg == "--seed-imag") cfg.seeds.push_back(parse_seed(need(arg), true));  // NEW in v0_8\n')
rep('        << "  --seed <i,j,k,val>                  Add exact decimal/rational seed (repeatable)\\n"\n',
    '        << "  --seed <i,j,k,val>                  Add exact decimal/rational seed to the real part (repeatable)\\n"\n'
    '        << "  --seed-imag <i,j,k,val>             The same, to the imaginary part (repeatable)\\n"\n')

# --- 状態ファイルの読み書き：実数用を取り除き、複素数用に置き換える ---
IO = BAR + """// NEW in v0_8: .tri2 state files for complex cells (TRI_BIGEXP_STATE_V1)
//   every imaginary part exactly zero -> FORMAT BIGEXP_HEX, the statements of save_sparse_state of v0_7
//   otherwise                           -> FORMAT BIGEXP_COMPLEX_HEX
""" + BAR + """static bool all_imag_zero(const SparseTensor<BigExpComplex>& M) {
    for (const auto& r : M.rows) for (size_t c = 0; c < r.n; ++c) if (!r.val[c].im.is_zero) return false;
    return true;
}

static void save_state_v0_8(const fs::path& path, const SparseTensor<BigExpComplex>& M,
                            unsigned long prec_bits, long long tau, const mpz_t E) {
    const bool real_only = all_imag_zero(M);
    std::ofstream ofs(path);
    if (!ofs) throw std::runtime_error("Cannot open for write: " + path.string());
    ofs << "# TRI_BIGEXP_STATE_V1\\n";
    ofs << "# MANTISSA_FULL_LIMBS 1\\n";
    ofs << "N " << M.N << "\\n";
    ofs << "PREC_BITS " << prec_bits << "\\n";
    ofs << "TAU " << tau << "\\n";
    ofs << "E_DEC " << mpz_to_dec(E) << "\\n";
    ofs << "NZ " << M.nnz() << "\\n";
    ofs << (real_only ? "FORMAT BIGEXP_HEX\\n" : "FORMAT BIGEXP_COMPLEX_HEX\\n");
    const uint32_t N = static_cast<uint32_t>(M.N);
    for (int i = 0; i < M.N; ++i) {
        const auto& r = M.rows[static_cast<size_t>(i)];
        for (size_t c = 0; c < r.n; ++c) {
            const BigExpComplex& v = r.val[c];
            if (real_only) {
                ofs << i << ' ' << (r.jk[c] / N) << ' ' << (r.jk[c] % N) << ' '
                    << mpf_to_hex_token_full(v.re.m) << ' ' << mpz_to_dec(v.re.e) << '\\n';
            } else {
                ofs << i << ' ' << (r.jk[c] / N) << ' ' << (r.jk[c] % N) << ' '
                    << (v.re.is_zero ? "0" : mpf_to_hex_token_full(v.re.m)) << ' '
                    << (v.re.is_zero ? "0" : mpz_to_dec(v.re.e)) << ' '
                    << (v.im.is_zero ? "0" : mpf_to_hex_token_full(v.im.m)) << ' '
                    << (v.im.is_zero ? "0" : mpz_to_dec(v.im.e)) << '\\n';
            }
        }
    }
}

// One value from the two tokens of a state file (the statements of load_state_sparse of v0_7)
static void set_from_hex_tokens(BigExpFloat& v, const std::string& m_tok, const std::string& e_tok, const fs::path& path) {
    if (m_tok == "0") {
        v.set_zero();
    } else {
        if (mpf_set_str(v.m, m_tok.c_str(), 16) != 0 ||
            mpz_set_str(v.e, e_tok.c_str(), 10) != 0) {
            throw std::runtime_error("Invalid BIGEXP_HEX token in " + path.string());
        }
        v.is_zero = false;
        v.normalize();
    }
}

// Same header parsing as load_state_sparse of v0_7; entries go into the builder (later lines overwrite).
static void load_state_v0_8(const fs::path& path, SparseBuilder<BigExpComplex>& B, mpz_t E_out, long long& tau_out) {
    std::ifstream ifs(path);
    if (!ifs) throw std::runtime_error("Cannot open for read: " + path.string());

    int N = -1;
    std::string fmt;
    mpz_set_ui(E_out, 0);
    tau_out = 0;

    std::string line;
    bool header_done = false;
    while (std::getline(ifs, line)) {
        if (line.empty() || line[0] == '#') continue;
        std::istringstream iss(line);
        std::string key;
        iss >> key;
        if (key == "N") {
            iss >> N;
            B.N = N;
            B.m.clear();
        } else if (key == "PREC_BITS" || key == "NZ") {
            // informational
        } else if (key == "TAU") {
            iss >> tau_out;
        } else if (key == "E_DEC") {
            std::string es;
            iss >> es;
            if (mpz_set_str(E_out, es.c_str(), 10) != 0) {
                throw std::runtime_error("Invalid E_DEC in " + path.string());
            }
        } else if (key == "FORMAT") {
            iss >> fmt;
            header_done = true;
            break;
        } else {
            throw std::runtime_error("Unexpected header key: " + key);
        }
    }
    if (N <= 0 || !header_done) {
        throw std::runtime_error("Malformed state header in " + path.string());
    }
    if (fmt != "BIGEXP_HEX" && fmt != "BIGEXP_COMPLEX_HEX" && fmt != "DEC") throw std::runtime_error("Unsupported FORMAT: " + fmt);

    mpf_t tmp;
    mpf_init(tmp);
    while (std::getline(ifs, line)) {
        if (line.empty() || line[0] == '#') continue;
        std::istringstream iss(line);
        int i, j, k;
        if (!(iss >> i >> j >> k)) continue;
        if (i < 0 || i >= N || j < 0 || j >= N || k < 0 || k >= N) {
            mpf_clear(tmp);
            throw std::runtime_error("Index out of range in " + path.string());
        }
        BigExpComplex& v = B.at(i, j, k);
        if (fmt == "BIGEXP_HEX") {
            std::string m_tok, e_tok;
            iss >> m_tok >> e_tok;
            set_from_hex_tokens(v.re, m_tok, e_tok, path);
            v.im.set_zero();
        } else if (fmt == "BIGEXP_COMPLEX_HEX") {
            std::string rm, re, im, ie;
            if (!(iss >> rm >> re >> im >> ie)) { mpf_clear(tmp); throw std::runtime_error("Short BIGEXP_COMPLEX_HEX line in " + path.string()); }
            set_from_hex_tokens(v.re, rm, re, path);
            set_from_hex_tokens(v.im, im, ie, path);
        } else {  // DEC: a real value
            std::string val_tok;
            iss >> val_tok;
            mpf_set_from_dec_or_rat(tmp, val_tok);
            v.re.set_from_mpf(tmp);
            v.im.set_zero();
        }
    }
    mpf_clear(tmp);
}

"""
cut(BAR + "// .tri2 State Archive I/O (TRI_BIGEXP_STATE_V1), same format as bigexp_v0_1\n", BAR + "// Deterministic sparse two-stage Tri(M)", IO)

# --- 実数用の集計と、使えなくしてあった規則の部品を取り除く ---
cut("template <class F>\nstatic void for_each_value(", "struct BigExpStats {\n")
cut("static BigExpStats measure_sparse(", "// Complex telemetry (same as bigexp_v0_1 find_max_exp_complex")
cut(BAR + "// NEW in v0_4: add the same seed to every one of the N^3 cells of M, in flat order.\n", BAR + "// Real mode driver (same sequence as bigexp_v0_1 main)\n")
rep(BAR + "// Real mode driver (same sequence as bigexp_v0_1 main)\n" + BAR, BAR + "// Driver (v0_8: complex cells; the sequence of the real mode driver of v0_7)\n" + BAR)

# --- 正規化の部品と本体：複素数用に置き換える ---
NEW = r'''// ===== NEW in v0_8: the divisions of v0_7 for complex cells (size of a cell = a^2 + b^2) =====
// Divides every cell of X by the size of its group. group(i, j, k) in [0, G). Sum of a^2 (+ b^2) in the order of the cells.
template <class F>
static void divide_by_group_size(SparseTensor<BigExpComplex>& X, size_t G, F group, unsigned long guard_bits, DivSummary& ds, BigExpFloat* only = nullptr) {
    const uint32_t N = static_cast<uint32_t>(X.N);
    std::unique_ptr<BigExpFloat[]> s(new BigExpFloat[G]);
    BigExpFloat sq; mpf_t tm; mpz_t td; mpf_init(tm); mpz_init(td);
    for (uint32_t i = 0; i < N; ++i) { const auto& r = X.rows[i]; for (size_t c = 0; c < r.n; ++c) {
        BigExpFloat& sg = s[group(i, r.jk[c] / N, r.jk[c] % N)];
        if (!r.val[c].re.is_zero) { bef_mul(sq, r.val[c].re, r.val[c].re); bef_add_inplace(sg, sq, guard_bits, tm, td); }
        if (!r.val[c].im.is_zero) { bef_mul(sq, r.val[c].im, r.val[c].im); bef_add_inplace(sg, sq, guard_bits, tm, td); } } }
    for (size_t g = 0; g < G; ++g) if (!s[g].is_zero) { bef_sqrt(s[g]); ds.add(bef_log2(s[g])); }
    for (uint32_t i = 0; i < N; ++i) { auto& r = X.rows[i]; for (size_t c = 0; c < r.n; ++c) {
        const BigExpFloat& sg = s[group(i, r.jk[c] / N, r.jk[c] % N)];
        if (!r.val[c].re.is_zero) bef_div_inplace(r.val[c].re, sg);
        if (!r.val[c].im.is_zero) bef_div_inplace(r.val[c].im, sg); } }
    if (only) only->set_from(s[0]);
    mpf_clear(tm); mpz_clear(td);
}
static void copy_sparse(const SparseTensor<BigExpComplex>& X, SparseTensor<BigExpComplex>& Y) {
    Y.reset(X.N);
    for (int i = 0; i < X.N; ++i) {
        const auto& r = X.rows[static_cast<size_t>(i)]; auto& q = Y.rows[static_cast<size_t>(i)];
        q.jk = r.jk; q.n = r.n; q.val.reset(r.n ? new BigExpComplex[r.n] : nullptr);
        for (size_t c = 0; c < r.n; ++c) q.val[c].set_from(r.val[c]);
    }
}
// The real array of the a^2 + b^2 of the cells of X (same cells; never zero where X is not)
static void abs2_sparse(const SparseTensor<BigExpComplex>& X, SparseTensor<BigExpFloat>& Y, unsigned long guard_bits) {
    Y.reset(X.N);
    BigExpFloat sq; mpf_t tm; mpz_t td; mpf_init(tm); mpz_init(td);
    for (int i = 0; i < X.N; ++i) {
        const auto& r = X.rows[static_cast<size_t>(i)]; auto& q = Y.rows[static_cast<size_t>(i)];
        q.jk = r.jk; q.n = r.n; q.val.reset(r.n ? new BigExpFloat[r.n] : nullptr);
        for (size_t c = 0; c < r.n; ++c) {
            if (!r.val[c].re.is_zero) bef_mul(q.val[c], r.val[c].re, r.val[c].re);
            if (!r.val[c].im.is_zero) { bef_mul(sq, r.val[c].im, r.val[c].im); bef_add_inplace(q.val[c], sq, guard_bits, tm, td); }
        }
    }
    mpf_clear(tm); mpz_clear(td);
}
// Every nonzero cell of P divided by sqrt of the same cell of Q (Q = real Tri of the a^2 + b^2: nonzero wherever P is)
static void divide_by_root_of_cells(SparseTensor<BigExpComplex>& P, const SparseTensor<BigExpFloat>& Q, DivSummary& ds) {
    BigExpFloat d;
    const uint32_t N = static_cast<uint32_t>(P.N);
    for (int i = 0; i < P.N; ++i) { auto& r = P.rows[static_cast<size_t>(i)]; for (size_t c = 0; c < r.n; ++c) {
        const BigExpFloat* q = Q.find(i, static_cast<int>(r.jk[c] / N), static_cast<int>(r.jk[c] % N));
        if (!q) throw std::runtime_error("cell mode: the sum of squares is zero where Tri is not");
        d.set_from(*q); bef_sqrt(d); ds.add(bef_log2(d));
        if (!r.val[c].re.is_zero) bef_div_inplace(r.val[c].re, d);
        if (!r.val[c].im.is_zero) bef_div_inplace(r.val[c].im, d); } }
}
static void count_parts(const SparseTensor<BigExpComplex>& M, size_t& n_re, size_t& n_im) {
    n_re = 0; n_im = 0;
    for (const auto& r : M.rows) for (size_t c = 0; c < r.n; ++c) { if (!r.val[c].re.is_zero) ++n_re; if (!r.val[c].im.is_zero) ++n_im; }
}
// ===== END NEW in v0_8 =====

int main(int argc, char** argv) {
    try {
        Config cfg = parse_args(argc, argv);

        mpf_set_default_prec(cfg.prec_bits);
        unsigned long actual_prec = mpf_get_default_prec();
        unsigned long guard_bits = actual_prec + 128;

        auto t_start = std::chrono::steady_clock::now();

        fs::path out_dir(cfg.out_dir);
        fs::path states_dir = out_dir / "states";
        fs::create_directories(states_dir);

        SparseBuilder<BigExpComplex> B;
        mpz_t E;
        mpz_init_set_ui(E, 0);
        long long tau_start = 0;

        if (!cfg.init_file.empty()) {
            load_state_v0_8(cfg.init_file, B, E, tau_start);
        } else {
            SparseBuilder<BigExpFloat> Br;
            init_builtin_sparse(cfg.init_builtin, Br);
            B.N = Br.N;
            const uint64_t Nb = static_cast<uint64_t>(Br.N);
            for (auto& kv : Br.m) {
                if (kv.second->is_zero) continue;
                const uint64_t f = kv.first;
                B.at(static_cast<int>(f / (Nb * Nb)), static_cast<int>((f / Nb) % Nb), static_cast<int>(f % Nb)).re.set_from(*kv.second);
            }
        }

        // Apply explicit seeds (the statements of v0_7; --seed-imag goes to the imaginary part)
        {
            mpf_t seed_mpf, tmp_m;
            mpz_t tmp_diff;
            mpf_init(seed_mpf);
            mpf_init(tmp_m);
            mpz_init(tmp_diff);
            BigExpFloat seed_bef;
            for (const auto& sd : cfg.seeds) {
                if (sd.i < 0 || sd.i >= B.N || sd.j < 0 || sd.j >= B.N || sd.k < 0 || sd.k >= B.N) {
                    throw std::runtime_error("Seed index out of range");
                }
                mpf_set_from_dec_or_rat(seed_mpf, sd.val_str);
                seed_bef.set_from_mpf(seed_mpf);
                BigExpComplex& cell = B.at(sd.i, sd.j, sd.k);
                bef_add_inplace(sd.is_imag ? cell.im : cell.re, seed_bef, guard_bits, tmp_m, tmp_diff);
            }
            mpf_clear(seed_mpf);
            mpf_clear(tmp_m);
            mpz_clear(tmp_diff);
        }

        SparseTensor<BigExpComplex> M, P;
        B.finalize(M);

        auto should_save = [&](long long tau) -> bool {
            if (cfg.save_every > 0 && (tau % cfg.save_every == 0)) return true;
            return std::binary_search(cfg.save_steps.begin(), cfg.save_steps.end(), tau);
        };

        auto snap_path = [&](long long tau) -> fs::path {
            std::ostringstream oss;
            oss << "state_tau_" << std::setw(6) << std::setfill('0') << tau << ".tri2";
            return states_dir / oss.str();
        };

        std::ofstream traj(out_dir / "trajectory.tsv");
        if (!traj) throw std::runtime_error("Cannot open trajectory.tsv");
        traj << "tau\tk_tri\tk_mix\tE_bitlen\tnz\tmax_e_bitlen\tmin_e_sign\tmin_e_bitlen\tmin_e_log10_abs\tnorm_log2\n";
        traj << std::setprecision(17);
        std::ofstream stimes(out_dir / "step_times.tsv");
        stimes << "tau\tsec_step\tnz\n";
        std::ofstream imf(out_dir / "imaginary_part.tsv");
        imf << "tau\tcells_not_zero\tcells_with_real_part_not_zero\tcells_with_imaginary_part_not_zero\n";

        auto write_traj_row = [&](long long tau, const mpz_t k_tri, const mpz_t k_mix, const BigExpStats& st) {
            traj << tau << "\t" << mpz_to_dec(k_tri) << "\t" << mpz_to_dec(k_mix) << "\t"
                 << ((mpz_sgn(E) == 0) ? 0 : mpz_sizeinbase(E, 2)) << "\t"
                 << st.nz << "\t" << st.max_e_bitlen << "\t"
                 << st.min_e_sign << "\t" << st.min_e_bitlen << "\t"
                 << st.min_e_log10_abs << "\t" << st.norm_log2 << "\n";
            traj.flush();
            size_t n_re = 0, n_im = 0;
            count_parts(M, n_re, n_im);
            imf << tau << "\t" << st.nz << "\t" << n_re << "\t" << n_im << "\n";
            imf.flush();
        };

        mpz_t k_tri, k_mix, zero_z;
        mpz_init_set_ui(k_tri, 0);
        mpz_init_set_ui(k_mix, 0);
        mpz_init_set_ui(zero_z, 0);

        const std::string& nmode = cfg.normalize;
        std::ofstream dsf(out_dir / "divided_summary.tsv"), dwf;
        dsf << "tau\tnumber_of_divisors\tlog2_smallest\tlog2_largest\n" << std::setprecision(17);
        if (nmode == "whole") { dwf.open(out_dir / "divided_whole.tsv"); dwf << "tau\tlog2_R\tR_mantissa_hex\tR_exponent2\n" << std::setprecision(17); }
        if (nmode == "block8" && M.N % 8 != 0) throw std::runtime_error("block8 needs N divisible by 8");
        if (nmode != "none" && mpz_sgn(E) != 0) throw std::runtime_error("the start state has E != 0");
        BigExpStats st0 = measure_complex_sparse(M, guard_bits);
        write_traj_row(tau_start, zero_z, zero_z, st0);
        if (should_save(tau_start)) {
            save_state_v0_8(snap_path(tau_start), M, actual_prec, tau_start, E);
        }

        std::string stopped_reason = "completed";
        long long final_tau = tau_start;

        for (long long step = 1; step <= cfg.steps; ++step) {
            auto ts = std::chrono::steady_clock::now();
            long long tau = tau_start + step;
            DivSummary ds;
            if (nmode == "triangle") {
                const size_t Nn = static_cast<size_t>(M.N);
                SparseTensor<BigExpComplex> SA, SB, SC;  // sides p-q, q-r, r-p with unit length
                copy_sparse(M, SA); copy_sparse(M, SB); copy_sparse(M, SC);
                divide_by_group_size(SA, Nn * Nn, [Nn](size_t, size_t j, size_t k) { return j * Nn + k; }, guard_bits, ds);
                divide_by_group_size(SB, Nn * Nn, [Nn](size_t i, size_t, size_t k) { return i * Nn + k; }, guard_bits, ds);
                divide_by_group_size(SC, Nn * Nn, [Nn](size_t i, size_t j, size_t) { return i * Nn + j; }, guard_bits, ds);
                compute_tri_sparse_3(SA, SB, SC, P, guard_bits, cfg.threads);
            } else {
                compute_tri_sparse(M, P, guard_bits, cfg.threads);
            }

            size_t nz_p = 0;
            if (!find_max_exp_complex_sparse(P, k_tri, nz_p)) {
                stopped_reason = "all_zero_tri";
                final_tau = tau;
                break;
            }
            if (nmode == "none") {
                scale_pow2_complex_sparse(P, k_tri);
            } else if (nmode == "whole") {
                BigExpFloat Rw;
                divide_by_group_size(P, 1, [](size_t, size_t, size_t) { return size_t(0); }, guard_bits, ds, &Rw);
                dwf << tau << "\t" << bef_log2(Rw) << "\t" << mpf_to_hex_token_full(Rw.m) << "\t" << mpz_to_dec(Rw.e) << "\n"; dwf.flush();
            } else if (nmode == "block8") {
                const size_t Bk = static_cast<size_t>(M.N) / 8;
                divide_by_group_size(P, Bk * Bk * Bk, [Bk](size_t i, size_t j, size_t k) { return ((i / 8) * Bk + j / 8) * Bk + k / 8; }, guard_bits, ds);
            } else if (nmode == "cell") {
                SparseTensor<BigExpFloat> S2, Q2;
                abs2_sparse(M, S2, guard_bits);
                compute_tri_sparse(S2, Q2, guard_bits, cfg.threads);
                divide_by_root_of_cells(P, Q2, ds);
            }
            if (nmode != "none") { dsf << tau << "\t" << ds.n << "\t" << ds.lo << "\t" << ds.hi << "\n"; dsf.flush(); }

            mpz_set_ui(k_mix, 0);
            M.swap_with(P);
            if (nmode == "none") {
                mpz_mul_ui(E, E, 3);
                mpz_add(E, E, k_tri);
            }

            BigExpStats st = measure_complex_sparse(M, guard_bits);
            write_traj_row(tau, k_tri, k_mix, st);

            if (should_save(tau)) {
                save_state_v0_8(snap_path(tau), M, actual_prec, tau, E);
            }
            final_tau = tau;
            stimes << tau << "\t" << std::chrono::duration<double>(std::chrono::steady_clock::now() - ts).count()
                   << "\t" << st.nz << "\n";
            stimes.flush();
        }

        mpz_clear(k_tri);
        mpz_clear(k_mix);
        mpz_clear(zero_z);

        {
            std::ofstream ef(out_dir / "E_final.txt");
            ef << "tau=" << final_tau << "\n";
            ef << "E_bitlen=" << ((mpz_sgn(E) == 0) ? 0 : mpz_sizeinbase(E, 2)) << "\n";
            ef << "E_dec=" << mpz_to_dec(E) << "\n";
        }

        auto t_end = std::chrono::steady_clock::now();
        double elapsed = std::chrono::duration<double>(t_end - t_start).count();

        {
            size_t n_re = 0, n_im = 0;
            count_parts(M, n_re, n_im);
            std::ofstream mf(out_dir / "run_meta.json");
            mf << "{\n";
            mf << "  \"engine\": \"tri_complex_normalization_by_parameter_engine_v0_8\",\n";
            mf << "  \"cells\": \"complex, product without conjugate, size of a cell a^2 + b^2\",\n";
            mf << "  \"normalize\": \"" << cfg.normalize << "\",\n";
            mf << "  \"storage\": \"sparse_row_blocked\",\n";
            mf << "  \"gmp_version\": \"" << gmp_version << "\",\n";
            mf << "  \"exponent_type\": \"mpz_t_unlimited\",\n";
            mf << "  \"N\": " << M.N << ",\n";
            mf << "  \"init_builtin\": \"" << json_escape(cfg.init_file.empty() ? cfg.init_builtin : "") << "\",\n";
            mf << "  \"init_file\": \"" << json_escape(cfg.init_file) << "\",\n";
            mf << "  \"seeds\": [";
            for (size_t sidx = 0; sidx < cfg.seeds.size(); ++sidx) {
                if (sidx > 0) mf << ", ";
                mf << "{\"i\": " << cfg.seeds[sidx].i
                   << ", \"j\": " << cfg.seeds[sidx].j
                   << ", \"k\": " << cfg.seeds[sidx].k
                   << ", \"part\": \"" << (cfg.seeds[sidx].is_imag ? "imaginary" : "real") << "\""
                   << ", \"val\": \"" << json_escape(cfg.seeds[sidx].val_str) << "\"}";
            }
            mf << "],\n";
            mf << "  \"prec_bits_requested\": " << cfg.prec_bits << ",\n";
            mf << "  \"prec_bits_actual\": " << actual_prec << ",\n";
            mf << "  \"guard_bits\": " << guard_bits << ",\n";
            mf << "  \"tau_start\": " << tau_start << ",\n";
            mf << "  \"steps_requested\": " << cfg.steps << ",\n";
            mf << "  \"final_tau\": " << final_tau << ",\n";
            mf << "  \"final_cells_with_real_part_not_zero\": " << n_re << ",\n";
            mf << "  \"final_cells_with_imaginary_part_not_zero\": " << n_im << ",\n";
            mf << "  \"threads\": " << cfg.threads << ",\n";
            mf << "  \"stopped_reason\": \"" << stopped_reason << "\",\n";
            mf << "  \"peak_rss_bytes\": " << peak_rss_bytes() << ",\n";
            mf << "  \"elapsed_sec\": " << std::fixed << std::setprecision(6) << elapsed << "\n";
            mf << "}\n";
        }

        mpz_clear(E);
        std::cout << "Done [v0_8]: N=" << M.N << " prec=" << actual_prec
                  << " final_tau=" << final_tau << " status=" << stopped_reason
                  << " elapsed=" << std::fixed << std::setprecision(3) << elapsed << "s\n";
        return 0;
    } catch (const std::exception& ex) {
        std::cerr << "Error: " << ex.what() << "\n";
        return 1;
    }
}
'''
a = "// Divides every cell of X by the size of its group. group(i, j, k) in [0, G). Sum of squares in the order of the cells.\n"
assert s.count(a) == 1; s = s[:s.index(a)] + NEW

(HERE / f"{NAME}.cpp").write_text(s, encoding="utf-8")
d = "".join(difflib.unified_diff(SRC.splitlines(True), s.splitlines(True), "v0_7/" + OLD.name, f"v0_8/{NAME}.cpp", n=2))
(HERE / "diff_v0_7_to_v0_8.txt").write_text(d, encoding="utf-8")
h = lambda t: hashlib.sha256(t.encode("utf-8")).hexdigest()
print("v0_7", h(SRC)); print("v0_8", h(s), len(s.splitlines()), "lines")
