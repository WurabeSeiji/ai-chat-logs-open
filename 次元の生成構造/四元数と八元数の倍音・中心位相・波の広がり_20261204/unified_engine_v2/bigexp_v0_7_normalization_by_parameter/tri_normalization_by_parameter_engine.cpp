// tri_normalization_by_parameter_engine.cpp   (bigexp_v0_7)   2026-12-22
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
// Header of v0_5 follows.
//
// tri_bigexp_sparse_seed_every_step_engine.cpp
// Unlimited-Exponent Arbitrary-Precision Tri Engine, sparse storage (bigexp_v0_4_sparse_seed_every_step)
//
// CHANGE in v0_4 (2026-12-15), the only difference from
// bigexp_v0_3_sparse_fullsave/tri_bigexp_sparse_fullsave_engine.cpp:
//   New options (real mode, pure Tri only):
//     --seed-all-every-step <val>     Before every Tri step, add sigma * val * 2^E to every one of the N^3 cells
//                                     (val is a decimal or rational in the stored unit, value = stored * 2^E).
//     --seed-all-sign <plus|minus|alternating>   sigma = +1 / -1 / (+1 when s is even, -1 when s is odd),
//                                     s = tau - origin (default: plus).
//     --seed-all-origin <tau>         The step where s = 0 (default: the tau the run starts from). Give it when
//                                     a run with "alternating" is resumed from a saved state.
//   What one step is, with the options on:  x(tau) --add seed--> x'(tau) --Tri, rescale by 2^k_tri--> x(tau+1).
//   The seed is added at tau = tau_start, ..., tau_start + steps - 1 (not after the last Tri).
//   The addition is the same sequence of calls the engine uses for --seed:
//     mpf_set_from_dec_or_rat(text) -> BigExpFloat::set_from_mpf -> bef_add_inplace(cell, seed, guard_bits),
//   applied to the cells in flat order (i*N + j)*N + k; a cell that is absent (zero) becomes the seed itself;
//   a cell that becomes exactly zero is dropped. For "minus" the text is "-" + val, parsed by the same function.
//   So a run of this engine is meant to reproduce, value for value, a chain of one-step runs of v0_3 in which
//   each run loads the saved state and is given --seed i,j,k,val for all N^3 cells
//   (bigexp_v0_3_sparse_fullsave/run_n8_seed_on_every_cell_at_every_step_20261215.py and
//    run_n8_seed_on_every_cell_at_every_step_minus_and_alternating_20261215.py). This is checked by
//   check_n8_v0_4_vs_v0_3_stepwise_runs_20261215.py, not assumed.
//   Outputs with the options on:
//     trajectory.tsv   unchanged meaning: one row per tau, measured on x(tau) (after Tri, before the seed).
//     states/*.tri2    unchanged meaning: x(tau) (before the seed), so a saved state can be given to
//                      --init-file together with the same options to continue the run.
//     seed_every_step.tsv (new): one row per tau at which a seed was added: the sign, and nz and norm_log2
//                      measured on x'(tau) (after the seed).
//   With the options off, no new code runs and the outputs are those of v0_3 (run_meta.json names v0_4 and
//   has the new fields).
//   The Tri computation, the order of every sum and every rounding are untouched.
//   Memory: with the options on, every cell is nonzero, so the state holds N^3 values (N = 64: 262144).
//
// Header of v0_3 follows.
//
// tri_bigexp_sparse_fullsave_engine.cpp
// Unlimited-Exponent Arbitrary-Precision Tri Engine, sparse storage (bigexp_v0_3_sparse_fullsave)
//
// CHANGE in v0_3 (2026-12-12), the only difference from bigexp_v0_2_sparse/tri_bigexp_sparse_engine.cpp:
//   State files (.tri2) now write every limb of each mantissa that the engine holds in memory.
//   v0_2 wrote mantissas with mpf_get_str(..., n_digits = 0), which prints only the digits GMP
//   guarantees for the requested precision (129 hex digits = 516 bits at --prec 512), while the
//   mpf value itself holds up to prec/64 + 2 limbs (576 to 640 bits). The tail was dropped on every
//   save, so a run resumed from a saved state started 2^-517 away from the continuous run and the
//   two separated by about 1.6 bits per step
//   (bigexp_v0_2_sparse/check_gmp_hex_output_digits_20261212.cpp,
//    bigexp_v0_2_sparse/verify_resume_n64_tau400_to_5000_20261212.py).
//   v0_3 uses mpf_to_hex_token_full(), which prints the limbs themselves (16 hex digits per 64-bit
//   limb), so the token is the exact value, with no rounding. (Asking mpf_get_str for more digits does
//   not work: it caps the digit count at the precision's guarantee.)
//   The Tri computation, the order of every sum and every rounding are untouched. The file format
//   name and layout are unchanged (mantissas are just longer); v0_1 / v0_2 files load as before.
//   A header comment line "# MANTISSA_FULL_LIMBS 1" marks files written by this version.
//
// Original header of v0_2 follows.
//
// Purpose: the same computation as bigexp_v0_1/tri_bigexp_mp_engine.cpp, bit for bit,
// while holding only the nonzero entries of the state (memory proportional to nz, not N^3).
//
// - The numerical primitives (BigExpFloat, bef_mul, bef_add_inplace, BigExpComplex, bec_mul,
//   bec_add_inplace), the parsing/formatting helpers, the Cayley-Dickson tables and the CLI
//   are copied verbatim from bigexp_v0_1 (see the VERBATIM markers; check_verbatim_v0_2.py
//   compares them with the original file).
// - Only the storage changes: a tensor is a list of N rows (index i); each row holds its nonzero
//   entries (j,k) in ascending order. Iterating rows in order and entries in order visits the
//   entries in exactly the flat order (i*N + j)*N + k that bigexp_v0_1 uses, so every sum is
//   formed in the same order and every rounding is the same.
// - Tri(M): the same sparse two-stage contraction as bigexp_v0_1 (q ascending, (r,k) ascending,
//   j in list order). The per-thread work arrays of size N^2 are allocated lazily (only the touched
//   slots get a BigExpFloat), and the output row i is accumulated in a per-thread lazy buffer
//   and then stored as a sorted row.
// - Entries that become exactly zero are dropped; bigexp_v0_1 skips them in every loop, so this
//   changes nothing in the results.
// - Output files (trajectory.tsv, states/*.tri2, E_final.txt) have the same format. run_meta.json
//   names this engine and adds the peak memory; step_times.tsv (new) records the time of each step.

#include <gmp.h>
#include <sys/resource.h>

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <deque>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <utility>
#include <vector>

namespace fs = std::filesystem;

// ===== VERBATIM BEGIN: bigexp_v0_1 lines 35-159 (BigExpFloat, bef_mul, bef_add_inplace) =====
// BigExpFloat: x = m * 2^e, with m in [0.5, 1) (or 0) and e in mpz_t
// -----------------------------------------------------------------------------
struct BigExpFloat {
    bool is_zero = true;
    mpf_t m;
    mpz_t e;

    BigExpFloat() {
        mpf_init_set_ui(m, 0);
        mpz_init_set_ui(e, 0);
    }

    ~BigExpFloat() {
        mpf_clear(m);
        mpz_clear(e);
    }

    BigExpFloat(const BigExpFloat&) = delete;
    BigExpFloat& operator=(const BigExpFloat&) = delete;

    void set_zero() {
        is_zero = true;
        mpf_set_ui(m, 0);
        mpz_set_ui(e, 0);
    }

    void normalize() {
        if (mpf_sgn(m) == 0) {
            set_zero();
            return;
        }
        is_zero = false;
        long de = 0;
        mpf_get_d_2exp(&de, m);
        if (de > 0) {
            mpf_div_2exp(m, m, static_cast<unsigned long>(de));
            mpz_add_ui(e, e, static_cast<unsigned long>(de));
        } else if (de < 0) {
            mpf_mul_2exp(m, m, static_cast<unsigned long>(-de));
            mpz_sub_ui(e, e, static_cast<unsigned long>(-de));
        }
    }

    void set_from(const BigExpFloat& other) {
        if (other.is_zero) {
            set_zero();
            return;
        }
        is_zero = false;
        mpf_set(m, other.m);
        mpz_set(e, other.e);
    }

    void set_si(long v) {
        if (v == 0) {
            set_zero();
            return;
        }
        is_zero = false;
        mpf_set_si(m, v);
        mpz_set_ui(e, 0);
        normalize();
    }

    void set_from_mpf(const mpf_t x) {
        if (mpf_sgn(x) == 0) {
            set_zero();
            return;
        }
        is_zero = false;
        mpf_set(m, x);
        mpz_set_ui(e, 0);
        normalize();
    }

    void neg_inplace() {
        if (!is_zero) mpf_neg(m, m);
    }
};

static inline void bef_mul(BigExpFloat& out, const BigExpFloat& a, const BigExpFloat& b) {
    if (a.is_zero || b.is_zero) {
        out.set_zero();
        return;
    }
    out.is_zero = false;
    mpf_mul(out.m, a.m, b.m);
    mpz_add(out.e, a.e, b.e);
    out.normalize();
}

static inline void bef_add_inplace(BigExpFloat& dst, const BigExpFloat& src,
                                   unsigned long guard_bits, mpf_t tmp_m, mpz_t tmp_diff) {
    if (src.is_zero) return;
    if (dst.is_zero) {
        dst.set_from(src);
        return;
    }
    int cmp = mpz_cmp(dst.e, src.e);
    if (cmp >= 0) {
        mpz_sub(tmp_diff, dst.e, src.e);
        if (mpz_cmp_ui(tmp_diff, guard_bits) > 0) {
            return;  // src is below mantissa precision + guard bits
        }
        unsigned long sh = mpz_get_ui(tmp_diff);
        if (sh == 0) {
            mpf_add(dst.m, dst.m, src.m);
        } else {
            mpf_div_2exp(tmp_m, src.m, sh);
            mpf_add(dst.m, dst.m, tmp_m);
        }
        dst.normalize();
    } else {
        mpz_sub(tmp_diff, src.e, dst.e);
        if (mpz_cmp_ui(tmp_diff, guard_bits) > 0) {
            dst.set_from(src);
            return;
        }
        unsigned long sh = mpz_get_ui(tmp_diff);
        mpf_div_2exp(tmp_m, dst.m, sh);
        mpf_add(dst.m, src.m, tmp_m);
        mpz_set(dst.e, src.e);
        dst.normalize();
    }
}
// ===== VERBATIM END: bigexp_v0_1 lines 35-159 =====

// ===== VERBATIM BEGIN: bigexp_v0_1 lines 208-343 (parsing/formatting helpers, Cayley-Dickson tables) =====
// -----------------------------------------------------------------------------
// Parsing & Formatting Helpers
// -----------------------------------------------------------------------------
static std::string mpz_to_dec(const mpz_t z) {
    char* raw = mpz_get_str(nullptr, 10, z);
    std::string s(raw);
    void (*freefunc)(void*, size_t);
    mp_get_memory_functions(nullptr, nullptr, &freefunc);
    freefunc(raw, std::strlen(raw) + 1);
    return s;
}

static std::string mpf_to_hex_token(const mpf_t x) {
    if (mpf_sgn(x) == 0) return "0";
    mp_exp_t exp16 = 0;
    char* raw = mpf_get_str(nullptr, &exp16, 16, 0, x);
    std::string s(raw);
    void (*freefunc)(void*, size_t);
    mp_get_memory_functions(nullptr, nullptr, &freefunc);
    freefunc(raw, std::strlen(raw) + 1);

    if (s.empty()) return "0";
    std::ostringstream oss;
    if (s[0] == '-') {
        oss << "-0." << s.substr(1) << "@" << static_cast<long long>(exp16);
    } else {
        oss << "0." << s << "@" << static_cast<long long>(exp16);
    }
    return oss.str();
}

// NEW in v0_3: exact hexadecimal output of an mpf value (all limbs in use).
// mpf_get_str cannot be used: it caps the number of digits at what the precision guarantees
// (129 hex digits at --prec 512) even when more digits are requested. So the limbs are printed directly.
// An mpf value is  sign * 0.L[size-1] L[size-2] ... L[0] (base 2^GMP_NUMB_BITS) * (2^GMP_NUMB_BITS)^exp.
// Each limb is GMP_NUMB_BITS / 4 hex digits, so the same digits read in base 16 with exponent
// exp * GMP_NUMB_BITS / 4 are the exact value. Leading zero digits are removed (exponent adjusted) and
// trailing zero digits are removed, so the token looks like the ones mpf_get_str produced.
static std::string mpf_to_hex_token_full(const mpf_t x) {
    if (mpf_sgn(x) == 0) return "0";
    static_assert(GMP_NUMB_BITS % 4 == 0 && GMP_NAIL_BITS == 0, "limbs must be whole hex digits");
    const int per = GMP_NUMB_BITS / 4;
    const long size = x->_mp_size < 0 ? -static_cast<long>(x->_mp_size) : static_cast<long>(x->_mp_size);
    static const char* HEX = "0123456789abcdef";
    std::string digits;
    digits.reserve(static_cast<size_t>(size) * per);
    for (long l = size - 1; l >= 0; --l) {
        mp_limb_t w = x->_mp_d[l];
        for (int d = per - 1; d >= 0; --d) digits.push_back(HEX[(w >> (4 * d)) & 0xf]);
    }
    long long exp16 = static_cast<long long>(x->_mp_exp) * per;
    size_t lead = 0;
    while (lead < digits.size() && digits[lead] == '0') ++lead;
    if (lead == digits.size()) return "0";
    exp16 -= static_cast<long long>(lead);
    size_t end = digits.size();
    while (end > lead && digits[end - 1] == '0') --end;
    std::ostringstream oss;
    oss << (x->_mp_size < 0 ? "-0." : "0.") << digits.substr(lead, end - lead) << "@" << exp16;
    return oss.str();
}

static void mpf_set_from_dec_or_rat(mpf_t out, const std::string& s) {
    auto slash = s.find('/');
    if (slash == std::string::npos) {
        if (mpf_set_str(out, s.c_str(), 10) != 0) {
            throw std::runtime_error("Invalid decimal number: " + s);
        }
    } else {
        std::string num_s = s.substr(0, slash);
        std::string den_s = s.substr(slash + 1);
        mpf_t num, den;
        mpf_init(num);
        mpf_init(den);
        if (mpf_set_str(num, num_s.c_str(), 10) != 0 || mpf_set_str(den, den_s.c_str(), 10) != 0) {
            mpf_clear(num);
            mpf_clear(den);
            throw std::runtime_error("Invalid rational number: " + s);
        }
        if (mpf_sgn(den) == 0) {
            mpf_clear(num);
            mpf_clear(den);
            throw std::runtime_error("Zero denominator in rational: " + s);
        }
        mpf_div(out, num, den);
        mpf_clear(num);
        mpf_clear(den);
    }
}

static double mpz_log10_abs(const mpz_t z) {
    if (mpz_sgn(z) == 0) return -std::numeric_limits<double>::infinity();
    long e2 = 0;
    double d = std::fabs(mpz_get_d_2exp(&e2, z));
    return (static_cast<double>(e2) + std::log2(d)) * 0.30102999566398119521;
}

// -----------------------------------------------------------------------------
// Cayley-Dickson multiplication tables (matches bm_product_algebra_tables_v0.py)
// -----------------------------------------------------------------------------
static std::vector<int> cd_mul(const std::vector<int>& x, const std::vector<int>& y) {
    size_t n = x.size();
    if (n == 1) return {x[0] * y[0]};
    size_t h = n / 2;
    std::vector<int> a(x.begin(), x.begin() + h);
    std::vector<int> b(x.begin() + h, x.end());
    std::vector<int> c(y.begin(), y.begin() + h);
    std::vector<int> d(y.begin() + h, y.end());

    auto conj = [](const std::vector<int>& v) {
        std::vector<int> r = v;
        for (size_t i = 1; i < r.size(); ++i) r[i] = -r[i];
        return r;
    };

    auto ac = cd_mul(a, c);
    auto db = cd_mul(conj(d), b);
    auto da = cd_mul(d, a);
    auto bc = cd_mul(b, conj(c));

    std::vector<int> out(n, 0);
    for (size_t i = 0; i < h; ++i) {
        out[i] = ac[i] - db[i];
        out[h + i] = da[i] + bc[i];
    }
    return out;
}

static std::vector<int> make_cd_table_flat(int N) {
    std::vector<int> T(static_cast<size_t>(N) * N * N, 0);
    for (int a = 0; a < N; ++a) {
        std::vector<int> ea(N, 0);
        ea[a] = 1;
        for (int b = 0; b < N; ++b) {
            std::vector<int> eb(N, 0);
            eb[b] = 1;
            auto prod = cd_mul(ea, eb);
            for (int c = 0; c < N; ++c) {
                T[(static_cast<size_t>(a) * N + b) * N + c] = prod[c];
            }
        }
    }
    return T;
}

static std::vector<int> kron_tables(const std::vector<int>& A, int Na,
                                    const std::vector<int>& B, int Nb) {
    int N = Na * Nb;
    std::vector<int> C(static_cast<size_t>(N) * N * N, 0);
    for (int i1 = 0; i1 < Na; ++i1)
        for (int j1 = 0; j1 < Na; ++j1)
            for (int k1 = 0; k1 < Na; ++k1) {
                int va = A[(static_cast<size_t>(i1) * Na + j1) * Na + k1];
                if (va == 0) continue;
                for (int i2 = 0; i2 < Nb; ++i2)
                    for (int j2 = 0; j2 < Nb; ++j2)
                        for (int k2 = 0; k2 < Nb; ++k2) {
                            int vb = B[(static_cast<size_t>(i2) * Nb + j2) * Nb + k2];
                            if (vb == 0) continue;
                            int i = i1 * Nb + i2;
                            int j = j1 * Nb + j2;
                            int k = k1 * Nb + k2;
                            C[(static_cast<size_t>(i) * N + j) * N + k] = va * vb;
                        }
            }
    return C;
}
// ===== VERBATIM END: bigexp_v0_1 lines 208-343 =====

// ===== VERBATIM BEGIN: bigexp_v0_1 lines 849-886 (BigExpComplex, bec_mul, bec_add_inplace) =====
// -----------------------------------------------------------------------------
// Complex Mode: BigExpComplex (re, im) for imaginary defects / complex Tri
// -----------------------------------------------------------------------------
struct BigExpComplex {
    BigExpFloat re;
    BigExpFloat im;

    inline bool is_zero() const { return re.is_zero && im.is_zero; }
    void set_zero() { re.set_zero(); im.set_zero(); }
    void set_from(const BigExpComplex& o) { re.set_from(o.re); im.set_from(o.im); }
};

static inline void bec_mul(BigExpComplex& out, const BigExpComplex& a, const BigExpComplex& b,
                           unsigned long guard_bits, BigExpFloat& t1, BigExpFloat& t2,
                           mpf_t tmp_m, mpz_t tmp_diff) {
    if (a.is_zero() || b.is_zero()) {
        out.set_zero();
        return;
    }
    // re = a.re*b.re - a.im*b.im
    bef_mul(t1, a.re, b.re);
    bef_mul(t2, a.im, b.im);
    t2.neg_inplace();
    out.re.set_from(t1);
    bef_add_inplace(out.re, t2, guard_bits, tmp_m, tmp_diff);

    // im = a.re*b.im + a.im*b.re
    bef_mul(t1, a.re, b.im);
    bef_mul(t2, a.im, b.re);
    out.im.set_from(t1);
    bef_add_inplace(out.im, t2, guard_bits, tmp_m, tmp_diff);
}

static inline void bec_add_inplace(BigExpComplex& dst, const BigExpComplex& src,
                                   unsigned long guard_bits, mpf_t tmp_m, mpz_t tmp_diff) {
    bef_add_inplace(dst.re, src.re, guard_bits, tmp_m, tmp_diff);
    bef_add_inplace(dst.im, src.im, guard_bits, tmp_m, tmp_diff);
}
// ===== VERBATIM END: bigexp_v0_1 lines 849-886 =====

// ===== VERBATIM BEGIN: bigexp_v0_1 lines 739-847 (CLI parsing) =====
// -----------------------------------------------------------------------------
// CLI Parsing
// -----------------------------------------------------------------------------
struct SeedSpec { int i, j, k; std::string val_str; bool is_imag = false; };

struct Config {
    std::string init_builtin = "O8";
    std::string init_file;
    std::vector<SeedSpec> seeds;
    bool complex_mode = false;
    unsigned long prec_bits = 256;
    long long steps = 1000;
    std::string kappa_str = "1";
    bool sign_align = false;
    bool antisym = false;
    int threads = 0;
    std::string out_dir;
    std::vector<long long> save_steps;
    long long save_every = 0;
    // NEW in v0_4
    std::string seed_all_val;              // empty = off
    std::string seed_all_sign = "plus";    // plus | minus | alternating
    bool seed_all_origin_set = false;
    long long seed_all_origin = 0;
    bool seed_all_only_zero_at_start = false;  // NEW in v0_5
    std::string normalize;                     // NEW in v0_7 (required)
};

static std::vector<long long> parse_save_steps(const std::string& spec) {
    std::vector<long long> res;
    std::istringstream ss(spec);
    std::string item;
    while (std::getline(ss, item, ',')) {
        if (item.empty()) continue;
        auto dots = item.find("..");
        if (dots != std::string::npos) {
            long long a = std::stoll(item.substr(0, dots));
            long long b = std::stoll(item.substr(dots + 2));
            for (long long v = a; v <= b; ++v) res.push_back(v);
        } else {
            res.push_back(std::stoll(item));
        }
    }
    std::sort(res.begin(), res.end());
    res.erase(std::unique(res.begin(), res.end()), res.end());
    return res;
}

static SeedSpec parse_seed(const std::string& spec, bool is_imag = false) {
    std::vector<std::string> parts;
    std::istringstream ss(spec);
    std::string item;
    while (std::getline(ss, item, ',')) parts.push_back(item);
    if (parts.size() != 4) throw std::runtime_error("Seed must be i,j,k,val_str: " + spec);
    return {std::stoi(parts[0]), std::stoi(parts[1]), std::stoi(parts[2]), parts[3], is_imag};
}

static void print_usage(const char* prog) {
    std::cout
        << "Usage: " << prog << " [options]\n"
        << "  --init <C2|H4|O8|S16|H4xO8|O8xO8>   Builtin initial algebra table (default: O8)\n"
        << "  --init-file <path.tri2>             Load arbitrary initial state from .tri2/.tri file\n"
        << "  --seed <i,j,k,val>                  Add exact decimal/rational seed (repeatable)\n"
        << "  --prec <bits>                       GMP mpf mantissa bits (default: 256)\n"
        << "  --steps <tau_max>                   Number of steps (default: 1000)\n"
        << "  --threads <T>                       Worker threads (default: auto hardware cores)\n"
        << "  --save-steps <list>                 Steps to save .tri2 snapshots (e.g. 0..10,100,1000)\n"
        << "  --save-every <K>                    Also save snapshot every K steps\n"
        << "  --out-dir <path>                    Output directory (required)\n"
        << "  --normalize <none|whole|block8|cell|triangle>   Way of normalization (required)\n";
}

static Config parse_args(int argc, char** argv) {
    Config cfg;
    for (int a = 1; a < argc; ++a) {
        std::string arg = argv[a];
        auto need = [&](const std::string& flag) -> std::string {
            if (a + 1 >= argc) throw std::runtime_error("Missing value for " + flag);
            return argv[++a];
        };
        if (arg == "--help" || arg == "-h") { print_usage(argv[0]); std::exit(0); }
        else if (arg == "--init") cfg.init_builtin = need(arg);
        else if (arg == "--init-file") cfg.init_file = need(arg);
        else if (arg == "--seed") cfg.seeds.push_back(parse_seed(need(arg), false));
        else if (arg == "--prec") cfg.prec_bits = std::stoul(need(arg));
        else if (arg == "--steps") cfg.steps = std::stoll(need(arg));
        else if (arg == "--threads") cfg.threads = std::stoi(need(arg));
        else if (arg == "--save-steps") cfg.save_steps = parse_save_steps(need(arg));
        else if (arg == "--save-every") cfg.save_every = std::stoll(need(arg));
        else if (arg == "--out-dir") cfg.out_dir = need(arg);
        else if (arg == "--normalize") cfg.normalize = need(arg);
        else throw std::runtime_error("Unknown argument: " + arg);
    }
    if (cfg.out_dir.empty()) throw std::runtime_error("--out-dir is required");
    if (cfg.normalize != "none" && cfg.normalize != "whole" && cfg.normalize != "block8" && cfg.normalize != "cell" && cfg.normalize != "triangle")
        throw std::runtime_error("--normalize none|whole|block8|cell|triangle is required");
    if (cfg.seed_all_sign != "plus" && cfg.seed_all_sign != "minus" && cfg.seed_all_sign != "alternating")
        throw std::runtime_error("--seed-all-sign must be plus, minus or alternating");
    if (!cfg.seed_all_val.empty() && cfg.seed_all_val[0] == '-')
        throw std::runtime_error("--seed-all-every-step takes a positive value; use --seed-all-sign minus");
    if (cfg.threads <= 0) {
        unsigned int hc = std::thread::hardware_concurrency();
        cfg.threads = (hc > 0) ? static_cast<int>(hc) : 1;
    }
    return cfg;
}

static std::string json_escape(const std::string& s) {
    std::ostringstream oss;
    for (char c : s) {
        if (c == '\\') oss << "\\\\";
        else if (c == '"') oss << "\\\"";
        else oss << c;
    }
    return oss.str();
}
// ===== VERBATIM END: bigexp_v0_1 lines 739-847 =====

// =============================================================================
// NEW in v0_2: value helpers shared by the real (BigExpFloat) and complex (BigExpComplex) paths
// =============================================================================
static inline bool vz(const BigExpFloat& v) { return v.is_zero; }
static inline bool vz(const BigExpComplex& v) { return v.is_zero(); }

// Exchange two values without copying limbs (mpf_swap / mpz_swap keep each precision field with
// its limbs; all values are initialised at the same default precision, as in bigexp_v0_1).
static inline void vswap(BigExpFloat& a, BigExpFloat& b) {
    std::swap(a.is_zero, b.is_zero);
    mpf_swap(a.m, b.m);
    mpz_swap(a.e, b.e);
}
static inline void vswap(BigExpComplex& a, BigExpComplex& b) {
    vswap(a.re, b.re);
    vswap(a.im, b.im);
}

// Scratch objects used by one worker (the same objects bigexp_v0_1 creates in its workers)
struct Scratch {
    BigExpFloat t1, t2;
    mpf_t tmp_m;
    mpz_t tmp_diff;
    Scratch() { mpf_init(tmp_m); mpz_init(tmp_diff); }
    ~Scratch() { mpf_clear(tmp_m); mpz_clear(tmp_diff); }
    Scratch(const Scratch&) = delete;
    Scratch& operator=(const Scratch&) = delete;
};

static inline void vmul(BigExpFloat& out, const BigExpFloat& a, const BigExpFloat& b, unsigned long, Scratch&) {
    bef_mul(out, a, b);
}
static inline void vmul(BigExpComplex& out, const BigExpComplex& a, const BigExpComplex& b,
                        unsigned long guard_bits, Scratch& s) {
    bec_mul(out, a, b, guard_bits, s.t1, s.t2, s.tmp_m, s.tmp_diff);
}
static inline void vadd(BigExpFloat& dst, const BigExpFloat& src, unsigned long guard_bits, Scratch& s) {
    bef_add_inplace(dst, src, guard_bits, s.tmp_m, s.tmp_diff);
}
static inline void vadd(BigExpComplex& dst, const BigExpComplex& src, unsigned long guard_bits, Scratch& s) {
    bec_add_inplace(dst, src, guard_bits, s.tmp_m, s.tmp_diff);
}

// =============================================================================
// NEW in v0_2: row-blocked sparse tensor
//   rows[i].jk[c] = j*N + k (strictly ascending), rows[i].val[c] = the value (never zero)
// =============================================================================
template <class V>
struct SparseRow {
    std::vector<uint32_t> jk;
    std::unique_ptr<V[]> val;
    size_t n = 0;
    void clear() { jk.clear(); jk.shrink_to_fit(); val.reset(); n = 0; }
};

template <class V>
struct SparseTensor {
    int N = 0;
    std::vector<SparseRow<V>> rows;

    void reset(int n) {
        N = n;
        rows.clear();
        rows.resize(static_cast<size_t>(n));
    }
    size_t nnz() const {
        size_t s = 0;
        for (const auto& r : rows) s += r.n;
        return s;
    }
    void swap_with(SparseTensor& o) {
        std::swap(N, o.N);
        rows.swap(o.rows);
    }
    // Lookup (binary search in the row); nullptr if the entry is zero
    const V* find(int i, int j, int k) const {
        const auto& r = rows[static_cast<size_t>(i)];
        uint32_t key = static_cast<uint32_t>(j) * static_cast<uint32_t>(N) + static_cast<uint32_t>(k);
        auto it = std::lower_bound(r.jk.begin(), r.jk.end(), key);
        if (it == r.jk.end() || *it != key) return nullptr;
        return &r.val[static_cast<size_t>(it - r.jk.begin())];
    }
};

// Builder used while loading / seeding: an ordered map of flat index -> value.
// finalize() drops exact zeros and moves the values into the row-blocked tensor in flat order.
template <class V>
struct SparseBuilder {
    int N = 0;
    std::map<uint64_t, std::unique_ptr<V>> m;

    uint64_t flat(int i, int j, int k) const {
        return (static_cast<uint64_t>(i) * N + static_cast<uint64_t>(j)) * N + static_cast<uint64_t>(k);
    }
    V& at(int i, int j, int k) {
        auto& p = m[flat(i, j, k)];
        if (!p) p.reset(new V());
        return *p;
    }
    void finalize(SparseTensor<V>& T) {
        T.reset(N);
        const uint64_t N2 = static_cast<uint64_t>(N) * N;
        std::vector<size_t> cnt(static_cast<size_t>(N), 0);
        for (auto& kv : m) if (!vz(*kv.second)) ++cnt[static_cast<size_t>(kv.first / N2)];
        for (int i = 0; i < N; ++i) {
            auto& r = T.rows[static_cast<size_t>(i)];
            r.jk.reserve(cnt[static_cast<size_t>(i)]);
            r.val.reset(cnt[static_cast<size_t>(i)] ? new V[cnt[static_cast<size_t>(i)]] : nullptr);
            r.n = 0;
        }
        for (auto& kv : m) {
            if (vz(*kv.second)) continue;
            size_t i = static_cast<size_t>(kv.first / N2);
            auto& r = T.rows[i];
            r.jk.push_back(static_cast<uint32_t>(kv.first % N2));
            vswap(r.val[r.n], *kv.second);
            ++r.n;
        }
        m.clear();
    }
};

// Lazy work array of size n: a slot gets a value object only when it is first touched.
// Pool objects are reused across resets (reset() sets them to zero), like bigexp_v0_1's acc[].
template <class V>
struct LazyBuf {
    std::vector<int32_t> slot;
    std::deque<V> pool;
    size_t used = 0;
    std::vector<size_t> touched;

    explicit LazyBuf(size_t n) : slot(n, -1) {}
    inline bool has(size_t key) const { return slot[key] >= 0; }
    inline V& get(size_t key) { return pool[static_cast<size_t>(slot[key])]; }
    inline V& touch(size_t key) {  // precondition: !has(key)
        if (used == pool.size()) pool.emplace_back();
        slot[key] = static_cast<int32_t>(used);
        touched.push_back(key);
        return pool[used++];
    }
    void reset() {
        for (size_t key : touched) {
            pool[static_cast<size_t>(slot[key])].set_zero();
            slot[key] = -1;
        }
        touched.clear();
        used = 0;
    }
};

// =============================================================================
// NEW in v0_2: builtin initial tables (same tables as bigexp_v0_1 init_builtin_tensor)
// =============================================================================
static void init_builtin_sparse(const std::string& name, SparseBuilder<BigExpFloat>& B) {
    std::vector<int> flat;
    int N = 0;
    if (name == "C2") { N = 2; flat = make_cd_table_flat(2); }
    else if (name == "H4") { N = 4; flat = make_cd_table_flat(4); }
    else if (name == "O8") { N = 8; flat = make_cd_table_flat(8); }
    else if (name == "S16") { N = 16; flat = make_cd_table_flat(16); }
    else if (name == "H4xO8") { N = 32; flat = kron_tables(make_cd_table_flat(4), 4, make_cd_table_flat(8), 8); }
    else if (name == "O8xO8") { N = 64; auto o8 = make_cd_table_flat(8); flat = kron_tables(o8, 8, o8, 8); }
    else throw std::runtime_error("Unknown builtin init: " + name);

    B.N = N;
    B.m.clear();
    for (size_t idx = 0; idx < flat.size(); ++idx) {
        if (flat[idx] != 0) {
            int i = static_cast<int>(idx / (static_cast<size_t>(N) * N));
            int j = static_cast<int>((idx / N) % N);
            int k = static_cast<int>(idx % N);
            B.at(i, j, k).set_si(flat[idx]);
        }
    }
}

// =============================================================================
// .tri2 State Archive I/O (TRI_BIGEXP_STATE_V1), same format as bigexp_v0_1
// =============================================================================
static void save_sparse_state(const fs::path& path, const SparseTensor<BigExpFloat>& M,
                              unsigned long prec_bits, long long tau, const mpz_t E) {
    std::ofstream ofs(path);
    if (!ofs) throw std::runtime_error("Cannot open for write: " + path.string());
    ofs << "# TRI_BIGEXP_STATE_V1\n";
    ofs << "# MANTISSA_FULL_LIMBS 1\n";
    ofs << "N " << M.N << "\n";
    ofs << "PREC_BITS " << prec_bits << "\n";
    ofs << "TAU " << tau << "\n";
    ofs << "E_DEC " << mpz_to_dec(E) << "\n";
    ofs << "NZ " << M.nnz() << "\n";
    ofs << "FORMAT BIGEXP_HEX\n";
    const uint32_t N = static_cast<uint32_t>(M.N);
    for (int i = 0; i < M.N; ++i) {
        const auto& r = M.rows[static_cast<size_t>(i)];
        for (size_t c = 0; c < r.n; ++c) {
            const BigExpFloat& v = r.val[c];
            ofs << i << ' ' << (r.jk[c] / N) << ' ' << (r.jk[c] % N) << ' '
                << mpf_to_hex_token_full(v.m) << ' ' << mpz_to_dec(v.e) << '\n';
        }
    }
}

static void save_sparse_complex_state(const fs::path& path, const SparseTensor<BigExpComplex>& M,
                                      unsigned long prec_bits, long long tau, const mpz_t E) {
    std::ofstream ofs(path);
    if (!ofs) throw std::runtime_error("Cannot open for write: " + path.string());
    ofs << "# TRI_BIGEXP_STATE_V1\n";
    ofs << "# MANTISSA_FULL_LIMBS 1\n";
    ofs << "N " << M.N << "\n";
    ofs << "PREC_BITS " << prec_bits << "\n";
    ofs << "TAU " << tau << "\n";
    ofs << "E_DEC " << mpz_to_dec(E) << "\n";
    ofs << "NZ " << M.nnz() << "\n";
    ofs << "FORMAT BIGEXP_COMPLEX_HEX\n";
    const uint32_t N = static_cast<uint32_t>(M.N);
    for (int i = 0; i < M.N; ++i) {
        const auto& r = M.rows[static_cast<size_t>(i)];
        for (size_t c = 0; c < r.n; ++c) {
            const auto& v = r.val[c];
            ofs << i << ' ' << (r.jk[c] / N) << ' ' << (r.jk[c] % N) << ' '
                << (v.re.is_zero ? "0" : mpf_to_hex_token_full(v.re.m)) << ' '
                << (v.re.is_zero ? "0" : mpz_to_dec(v.re.e)) << ' '
                << (v.im.is_zero ? "0" : mpf_to_hex_token_full(v.im.m)) << ' '
                << (v.im.is_zero ? "0" : mpz_to_dec(v.im.e)) << '\n';
        }
    }
}

// Same parsing as bigexp_v0_1 load_bigexp_state; entries go into the builder (later lines overwrite).
static void load_state_sparse(const fs::path& path, SparseBuilder<BigExpFloat>& B, mpz_t E_out, long long& tau_out) {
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
        if (fmt == "BIGEXP_HEX") {
            std::string m_tok, e_tok;
            iss >> m_tok >> e_tok;
            BigExpFloat& v = B.at(i, j, k);
            if (m_tok == "0") {
                v.set_zero();
            } else {
                if (mpf_set_str(v.m, m_tok.c_str(), 16) != 0 ||
                    mpz_set_str(v.e, e_tok.c_str(), 10) != 0) {
                    mpf_clear(tmp);
                    throw std::runtime_error("Invalid BIGEXP_HEX token in " + path.string());
                }
                v.is_zero = false;
                v.normalize();
            }
        } else if (fmt == "DEC") {
            std::string val_tok;
            iss >> val_tok;
            mpf_set_from_dec_or_rat(tmp, val_tok);
            B.at(i, j, k).set_from_mpf(tmp);
        } else {
            mpf_clear(tmp);
            throw std::runtime_error("Unsupported FORMAT: " + fmt);
        }
    }
    mpf_clear(tmp);
}

// =============================================================================
// Deterministic sparse two-stage Tri(M) (same contraction and order as bigexp_v0_1)
// =============================================================================
template <class V>
struct EntryPv { int p; const V* v; };
template <class V>
struct EntryRKv { int r; int k; const V* v; };
template <class V>
struct EntryJv { int j; const V* v; };

template <class V>
static void compute_tri_sparse(const SparseTensor<V>& M, SparseTensor<V>& P,
                               unsigned long guard_bits, int num_threads) {
    const int N = M.N;
    P.reset(N);

    std::vector<std::vector<EntryPv<V>>> ipq_by_iq(static_cast<size_t>(N) * N);
    std::vector<std::vector<EntryRKv<V>>> rpk_by_p(N);
    std::vector<std::vector<EntryJv<V>>> qjr_by_qr(static_cast<size_t>(N) * N);
    std::vector<uint8_t> has_qr(static_cast<size_t>(N) * N, 0);
    std::vector<uint8_t> has_q(N, 0);

    // Entries in flat order (a ascending, then (b,c) ascending), as in bigexp_v0_1
    for (int a = 0; a < N; ++a) {
        const auto& row = M.rows[static_cast<size_t>(a)];
        for (size_t c_i = 0; c_i < row.n; ++c_i) {
            int b = static_cast<int>(row.jk[c_i] / static_cast<uint32_t>(N));
            int c = static_cast<int>(row.jk[c_i] % static_cast<uint32_t>(N));
            const V* v = &row.val[c_i];
            ipq_by_iq[static_cast<size_t>(a) * N + c].push_back({b, v});
            rpk_by_p[b].push_back({a, c, v});
            size_t qr = static_cast<size_t>(a) * N + c;
            qjr_by_qr[qr].push_back({b, v});
            has_qr[qr] = 1;
            has_q[a] = 1;
        }
    }

    int T = std::max(1, std::min(num_threads, N));
    std::atomic<int> next_i(0);

    auto worker = [&]() {
        const size_t N2 = static_cast<size_t>(N) * N;
        LazyBuf<V> acc(N2);   // stage-1 accumulator indexed by r*N + k
        LazyBuf<V> outrow(N2);  // output row i indexed by j*N + k
        V prod;
        Scratch sc;

        while (true) {
            int i = next_i.fetch_add(1, std::memory_order_relaxed);
            if (i >= N) break;

            for (int q = 0; q < N; ++q) {
                if (!has_q[q]) continue;
                const auto& plist = ipq_by_iq[static_cast<size_t>(i) * N + q];
                if (plist.empty()) continue;

                acc.reset();

                const size_t q_off = static_cast<size_t>(q) * N;
                for (const auto& ep : plist) {
                    const V& a = *ep.v;
                    const auto& rklist = rpk_by_p[ep.p];
                    for (const auto& erk : rklist) {
                        if (!has_qr[q_off + erk.r]) continue;
                        size_t rk = static_cast<size_t>(erk.r) * N + erk.k;
                        vmul(prod, a, *erk.v, guard_bits, sc);
                        if (!acc.has(rk)) {
                            acc.touch(rk).set_from(prod);
                        } else {
                            vadd(acc.get(rk), prod, guard_bits, sc);
                        }
                    }
                }

                if (acc.touched.empty()) continue;
                std::sort(acc.touched.begin(), acc.touched.end());

                for (size_t rk : acc.touched) {
                    const V& av = acc.get(rk);
                    if (vz(av)) continue;
                    int r = static_cast<int>(rk / N);
                    int k = static_cast<int>(rk % N);
                    const auto& jlist = qjr_by_qr[q_off + r];
                    for (const auto& ej : jlist) {
                        vmul(prod, av, *ej.v, guard_bits, sc);
                        size_t jk = static_cast<size_t>(ej.j) * N + static_cast<size_t>(k);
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

// =============================================================================
// Scaling & Telemetry (same loops as bigexp_v0_1, over the nonzero entries in flat order)
// =============================================================================
template <class F>
static void for_each_value(const SparseTensor<BigExpFloat>& X, F f) {
    for (const auto& r : X.rows) for (size_t c = 0; c < r.n; ++c) f(r.val[c]);
}

static bool find_max_exp_sparse(const SparseTensor<BigExpFloat>& X, mpz_t k_out, size_t& nz_out) {
    bool found = false;
    size_t nz = 0;
    for_each_value(X, [&](const BigExpFloat& v) {
        if (v.is_zero) return;
        ++nz;
        if (!found || mpz_cmp(v.e, k_out) > 0) {
            mpz_set(k_out, v.e);
            found = true;
        }
    });
    nz_out = nz;
    return found;
}

static void scale_pow2_sparse(SparseTensor<BigExpFloat>& X, const mpz_t k) {
    if (mpz_sgn(k) == 0) return;
    for (auto& r : X.rows)
        for (size_t c = 0; c < r.n; ++c)
            if (!r.val[c].is_zero) mpz_sub(r.val[c].e, r.val[c].e, k);
}

struct BigExpStats {
    size_t nz = 0;
    size_t max_e_bitlen = 0;
    int min_e_sign = 0;
    size_t min_e_bitlen = 0;
    double min_e_log10_abs = -std::numeric_limits<double>::infinity();
    double norm_log2 = -std::numeric_limits<double>::infinity();
};

static BigExpStats measure_sparse(const SparseTensor<BigExpFloat>& X, unsigned long guard_bits) {
    BigExpStats st;
    mpz_t e_max, e_min, diff;
    mpz_init(e_max);
    mpz_init(e_min);
    mpz_init(diff);

    bool found = false;
    for_each_value(X, [&](const BigExpFloat& v) {
        if (v.is_zero) return;
        ++st.nz;
        if (!found) {
            mpz_set(e_max, v.e);
            mpz_set(e_min, v.e);
            found = true;
        } else {
            if (mpz_cmp(v.e, e_max) > 0) mpz_set(e_max, v.e);
            if (mpz_cmp(v.e, e_min) < 0) mpz_set(e_min, v.e);
        }
    });

    if (found) {
        st.max_e_bitlen = (mpz_sgn(e_max) == 0) ? 0 : mpz_sizeinbase(e_max, 2);
        st.min_e_sign = mpz_sgn(e_min);
        st.min_e_bitlen = (st.min_e_sign == 0) ? 0 : mpz_sizeinbase(e_min, 2);
        st.min_e_log10_abs = mpz_log10_abs(e_min);

        mpf_t sum_sq, scaled, sq;
        mpf_init_set_ui(sum_sq, 0);
        mpf_init(scaled);
        mpf_init(sq);
        unsigned long sq_guard = (guard_bits / 2) + 64;
        for_each_value(X, [&](const BigExpFloat& v) {
            if (v.is_zero) return;
            mpz_sub(diff, e_max, v.e);
            if (mpz_cmp_ui(diff, sq_guard) > 0) return;
            unsigned long sh = mpz_get_ui(diff);
            if (sh == 0) mpf_set(scaled, v.m);
            else mpf_div_2exp(scaled, v.m, sh);
            mpf_mul(sq, scaled, scaled);
            mpf_add(sum_sq, sum_sq, sq);
        });
        if (mpf_sgn(sum_sq) > 0) {
            long es = 0;
            double ms = mpf_get_d_2exp(&es, sum_sq);
            double log2_sum_sq = static_cast<double>(es) + std::log2(ms);
            st.norm_log2 = 0.5 * log2_sum_sq + mpz_get_d(e_max);
        }
        mpf_clear(sum_sq);
        mpf_clear(scaled);
        mpf_clear(sq);
    }

    mpz_clear(e_max);
    mpz_clear(e_min);
    mpz_clear(diff);
    return st;
}

// Union / intersection of two tensors in flat order (for kappa < 1 and sign alignment)
template <class F>
static void for_each_union(const SparseTensor<BigExpFloat>& A, const SparseTensor<BigExpFloat>& B, F f) {
    for (int i = 0; i < A.N; ++i) {
        const auto& ra = A.rows[static_cast<size_t>(i)];
        const auto& rb = B.rows[static_cast<size_t>(i)];
        size_t a = 0, b = 0;
        while (a < ra.n || b < rb.n) {
            if (b >= rb.n || (a < ra.n && ra.jk[a] < rb.jk[b])) { f(i, ra.jk[a], &ra.val[a], nullptr); ++a; }
            else if (a >= ra.n || rb.jk[b] < ra.jk[a]) { f(i, rb.jk[b], nullptr, &rb.val[b]); ++b; }
            else { f(i, ra.jk[a], &ra.val[a], &rb.val[b]); ++a; ++b; }
        }
    }
}

// Same as bigexp_v0_1 inner_product_sign: sum over entries nonzero in both, in flat order
static int inner_product_sign_sparse(const SparseTensor<BigExpFloat>& A, const SparseTensor<BigExpFloat>& B,
                                     unsigned long guard_bits) {
    BigExpFloat acc, prod;
    mpf_t tmp_m;
    mpz_t tmp_diff;
    mpf_init(tmp_m);
    mpz_init(tmp_diff);
    for_each_union(A, B, [&](int, uint32_t, const BigExpFloat* a, const BigExpFloat* b) {
        if (!a || !b || a->is_zero || b->is_zero) return;
        bef_mul(prod, *a, *b);
        bef_add_inplace(acc, prod, guard_bits, tmp_m, tmp_diff);
    });
    int s = acc.is_zero ? 1 : ((mpf_sgn(acc.m) < 0) ? -1 : 1);
    mpf_clear(tmp_m);
    mpz_clear(tmp_diff);
    return s;
}

// Same as bigexp_v0_1 antisymmetrize_tensor. bigexp_v0_1 visits every (i,j,k) with distinct indices;
// a triple whose six permutations are all zero gives exactly zero, so only the triples that are a
// permutation of a nonzero entry are visited here (in flat order).
static void antisymmetrize_sparse(const SparseTensor<BigExpFloat>& src, SparseTensor<BigExpFloat>& dst,
                                  unsigned long guard_bits) {
    const int N = src.N;
    SparseBuilder<BigExpFloat> out;
    out.N = N;
    std::set<uint64_t> cand;
    auto flat = [&](int i, int j, int k) {
        return (static_cast<uint64_t>(i) * N + static_cast<uint64_t>(j)) * N + static_cast<uint64_t>(k);
    };
    for (int i = 0; i < N; ++i) {
        const auto& r = src.rows[static_cast<size_t>(i)];
        for (size_t c = 0; c < r.n; ++c) {
            int j = static_cast<int>(r.jk[c] / static_cast<uint32_t>(N));
            int k = static_cast<int>(r.jk[c] % static_cast<uint32_t>(N));
            if (i == j || j == k || i == k) continue;
            cand.insert(flat(i, j, k)); cand.insert(flat(j, k, i)); cand.insert(flat(k, i, j));
            cand.insert(flat(i, k, j)); cand.insert(flat(j, i, k)); cand.insert(flat(k, j, i));
        }
    }
    BigExpFloat acc, neg_v, sixth_inv, zero_v;
    mpf_t tmp_m, one, six;
    mpz_t tmp_diff;
    mpf_init(tmp_m);
    mpf_init_set_ui(one, 1);
    mpf_init_set_ui(six, 6);
    mpf_div(tmp_m, one, six);
    sixth_inv.set_from_mpf(tmp_m);
    mpz_init(tmp_diff);
    auto get = [&](int a, int b, int c) -> const BigExpFloat& {
        const BigExpFloat* p = src.find(a, b, c);
        return p ? *p : zero_v;
    };
    const uint64_t N2 = static_cast<uint64_t>(N) * N;
    for (uint64_t f : cand) {
        int i = static_cast<int>(f / N2);
        int j = static_cast<int>((f / N) % N);
        int k = static_cast<int>(f % N);
        acc.set_from(get(i, j, k));
        bef_add_inplace(acc, get(j, k, i), guard_bits, tmp_m, tmp_diff);
        bef_add_inplace(acc, get(k, i, j), guard_bits, tmp_m, tmp_diff);
        neg_v.set_from(get(i, k, j)); neg_v.neg_inplace();
        bef_add_inplace(acc, neg_v, guard_bits, tmp_m, tmp_diff);
        neg_v.set_from(get(j, i, k)); neg_v.neg_inplace();
        bef_add_inplace(acc, neg_v, guard_bits, tmp_m, tmp_diff);
        neg_v.set_from(get(k, j, i)); neg_v.neg_inplace();
        bef_add_inplace(acc, neg_v, guard_bits, tmp_m, tmp_diff);
        BigExpFloat& d = out.at(i, j, k);
        bef_mul(d, acc, sixth_inv);
    }
    mpf_clear(tmp_m);
    mpf_clear(one);
    mpf_clear(six);
    mpz_clear(tmp_diff);
    out.finalize(dst);
}

// Complex telemetry (same as bigexp_v0_1 find_max_exp_complex / scale_pow2_complex_inplace /
// measure_complex_tensor)
static bool find_max_exp_complex_sparse(const SparseTensor<BigExpComplex>& X, mpz_t k_out, size_t& nz_out) {
    bool found = false;
    size_t nz = 0;
    for (const auto& r : X.rows)
        for (size_t c = 0; c < r.n; ++c) {
            const auto& v = r.val[c];
            if (v.is_zero()) continue;
            ++nz;
            if (!v.re.is_zero) {
                if (!found || mpz_cmp(v.re.e, k_out) > 0) { mpz_set(k_out, v.re.e); found = true; }
            }
            if (!v.im.is_zero) {
                if (!found || mpz_cmp(v.im.e, k_out) > 0) { mpz_set(k_out, v.im.e); found = true; }
            }
        }
    nz_out = nz;
    return found;
}

static void scale_pow2_complex_sparse(SparseTensor<BigExpComplex>& X, const mpz_t k) {
    if (mpz_sgn(k) == 0) return;
    for (auto& r : X.rows)
        for (size_t c = 0; c < r.n; ++c) {
            auto& v = r.val[c];
            if (!v.re.is_zero) mpz_sub(v.re.e, v.re.e, k);
            if (!v.im.is_zero) mpz_sub(v.im.e, v.im.e, k);
        }
}

static BigExpStats measure_complex_sparse(const SparseTensor<BigExpComplex>& X, unsigned long guard_bits) {
    BigExpStats st;
    mpz_t e_max, e_min, diff;
    mpz_init(e_max); mpz_init(e_min); mpz_init(diff);
    bool found = false;
    auto consider = [&](const BigExpFloat& f) {
        if (f.is_zero) return;
        if (!found) { mpz_set(e_max, f.e); mpz_set(e_min, f.e); found = true; }
        else {
            if (mpz_cmp(f.e, e_max) > 0) mpz_set(e_max, f.e);
            if (mpz_cmp(f.e, e_min) < 0) mpz_set(e_min, f.e);
        }
    };
    for (const auto& r : X.rows)
        for (size_t c = 0; c < r.n; ++c) {
            if (r.val[c].is_zero()) continue;
            ++st.nz;
            consider(r.val[c].re);
            consider(r.val[c].im);
        }
    if (found) {
        st.max_e_bitlen = (mpz_sgn(e_max) == 0) ? 0 : mpz_sizeinbase(e_max, 2);
        st.min_e_sign = mpz_sgn(e_min);
        st.min_e_bitlen = (st.min_e_sign == 0) ? 0 : mpz_sizeinbase(e_min, 2);
        st.min_e_log10_abs = mpz_log10_abs(e_min);
        mpf_t sum_sq, scaled, sq;
        mpf_init_set_ui(sum_sq, 0); mpf_init(scaled); mpf_init(sq);
        unsigned long sq_guard = (guard_bits / 2) + 64;
        auto add_sq = [&](const BigExpFloat& f) {
            if (f.is_zero) return;
            mpz_sub(diff, e_max, f.e);
            if (mpz_cmp_ui(diff, sq_guard) > 0) return;
            unsigned long sh = mpz_get_ui(diff);
            if (sh == 0) mpf_set(scaled, f.m); else mpf_div_2exp(scaled, f.m, sh);
            mpf_mul(sq, scaled, scaled);
            mpf_add(sum_sq, sum_sq, sq);
        };
        for (const auto& r : X.rows)
            for (size_t c = 0; c < r.n; ++c) {
                if (r.val[c].is_zero()) continue;
                add_sq(r.val[c].re);
                add_sq(r.val[c].im);
            }
        if (mpf_sgn(sum_sq) > 0) {
            long es = 0;
            double ms = mpf_get_d_2exp(&es, sum_sq);
            st.norm_log2 = 0.5 * (static_cast<double>(es) + std::log2(ms)) + mpz_get_d(e_max);
        }
        mpf_clear(sum_sq); mpf_clear(scaled); mpf_clear(sq);
    }
    mpz_clear(e_max); mpz_clear(e_min); mpz_clear(diff);
    return st;
}

// Peak resident memory of this process in bytes (getrusage: bytes on macOS, KiB on Linux)
static long long peak_rss_bytes() {
    struct rusage ru;
    if (getrusage(RUSAGE_SELF, &ru) != 0) return -1;
#ifdef __APPLE__
    return static_cast<long long>(ru.ru_maxrss);
#else
    return static_cast<long long>(ru.ru_maxrss) * 1024LL;
#endif
}

// =============================================================================
// NEW in v0_4: add the same seed to every one of the N^3 cells of M, in flat order.
//   Each cell: bef_add_inplace(cell, seed) - the call --seed uses. An absent cell starts as zero
//   (bef_add_inplace then copies the seed). Cells that end exactly zero are dropped, as
//   SparseBuilder::finalize() does. Rows stay sorted by jk.
// =============================================================================
//   NEW in v0_5: when only_cells is given (one byte per cell, flat index i*N*N + jk), the seed is added
//   only to the cells whose byte is 1; the other cells are moved through untouched.
static void add_seed_to_every_cell_sparse(SparseTensor<BigExpFloat>& M, const BigExpFloat& seed,
                                          unsigned long guard_bits,
                                          const std::vector<unsigned char>* only_cells = nullptr) {
    const size_t N = static_cast<size_t>(M.N);
    const size_t N2 = N * N;
    mpf_t tmp_m;
    mpz_t tmp_diff;
    mpf_init(tmp_m);
    mpz_init(tmp_diff);
    for (size_t i = 0; i < N; ++i) {
        auto& r = M.rows[i];
        std::unique_ptr<BigExpFloat[]> full(new BigExpFloat[N2]);
        size_t c = 0;
        size_t nz = 0;
        for (size_t jk = 0; jk < N2; ++jk) {
            if (c < r.n && r.jk[c] == static_cast<uint32_t>(jk)) {
                vswap(full[jk], r.val[c]);
                ++c;
            }
            if (!only_cells || (*only_cells)[i * N2 + jk])
                bef_add_inplace(full[jk], seed, guard_bits, tmp_m, tmp_diff);
            if (!full[jk].is_zero) ++nz;
        }
        if (c != r.n) throw std::runtime_error("add_seed_to_every_cell_sparse: row is not sorted");
        r.jk.clear();
        r.jk.reserve(nz);
        r.val.reset(nz ? new BigExpFloat[nz] : nullptr);
        r.n = 0;
        for (size_t jk = 0; jk < N2; ++jk) {
            if (full[jk].is_zero) continue;
            r.jk.push_back(static_cast<uint32_t>(jk));
            vswap(r.val[r.n], full[jk]);
            ++r.n;
        }
    }
    mpf_clear(tmp_m);
    mpz_clear(tmp_diff);
}

// =============================================================================
// Complex mode driver (same sequence as bigexp_v0_1 run_complex_mode)
// =============================================================================
static int run_complex_mode(const Config& cfg, unsigned long actual_prec, unsigned long guard_bits) {
    auto t_start = std::chrono::steady_clock::now();
    fs::path out_dir(cfg.out_dir);
    fs::path states_dir = out_dir / "states";
    fs::create_directories(states_dir);

    SparseBuilder<BigExpFloat> Br;
    mpz_t E;
    mpz_init_set_ui(E, 0);
    long long tau_start = 0;
    if (!cfg.init_file.empty()) load_state_sparse(cfg.init_file, Br, E, tau_start);
    else init_builtin_sparse(cfg.init_builtin, Br);

    SparseBuilder<BigExpComplex> Bc;
    Bc.N = Br.N;
    for (auto& kv : Br.m) {
        if (kv.second->is_zero) continue;
        uint64_t f = kv.first;
        uint64_t N = static_cast<uint64_t>(Br.N);
        Bc.at(static_cast<int>(f / (N * N)), static_cast<int>((f / N) % N), static_cast<int>(f % N)).re.set_from(*kv.second);
    }
    Br.m.clear();

    {
        mpf_t seed_mpf, tmp_m;
        mpz_t tmp_diff;
        mpf_init(seed_mpf); mpf_init(tmp_m); mpz_init(tmp_diff);
        BigExpFloat seed_bef;
        for (const auto& sd : cfg.seeds) {
            if (sd.i < 0 || sd.i >= Bc.N || sd.j < 0 || sd.j >= Bc.N || sd.k < 0 || sd.k >= Bc.N)
                throw std::runtime_error("Seed index out of range");
            mpf_set_from_dec_or_rat(seed_mpf, sd.val_str);
            seed_bef.set_from_mpf(seed_mpf);
            if (sd.is_imag) bef_add_inplace(Bc.at(sd.i, sd.j, sd.k).im, seed_bef, guard_bits, tmp_m, tmp_diff);
            else bef_add_inplace(Bc.at(sd.i, sd.j, sd.k).re, seed_bef, guard_bits, tmp_m, tmp_diff);
        }
        mpf_clear(seed_mpf); mpf_clear(tmp_m); mpz_clear(tmp_diff);
    }

    SparseTensor<BigExpComplex> M, P;
    Bc.finalize(M);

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
    traj << "tau\tk_tri\tk_mix\tE_bitlen\tnz\tmax_e_bitlen\tmin_e_sign\tmin_e_bitlen\tmin_e_log10_abs\tnorm_log2\n";
    traj << std::setprecision(17);
    std::ofstream stimes(out_dir / "step_times.tsv");
    stimes << "tau\tsec_step\tnz\n";

    mpz_t k_tri, zero_z;
    mpz_init_set_ui(k_tri, 0); mpz_init_set_ui(zero_z, 0);
    auto write_row = [&](long long tau, const mpz_t kt, const BigExpStats& st) {
        traj << tau << "\t" << mpz_to_dec(kt) << "\t0\t"
             << ((mpz_sgn(E) == 0) ? 0 : mpz_sizeinbase(E, 2)) << "\t"
             << st.nz << "\t" << st.max_e_bitlen << "\t"
             << st.min_e_sign << "\t" << st.min_e_bitlen << "\t"
             << st.min_e_log10_abs << "\t" << st.norm_log2 << "\n";
        traj.flush();
    };

    BigExpStats st0 = measure_complex_sparse(M, guard_bits);
    write_row(tau_start, zero_z, st0);
    if (should_save(tau_start)) save_sparse_complex_state(snap_path(tau_start), M, actual_prec, tau_start, E);

    std::string stopped_reason = "completed";
    long long final_tau = tau_start;
    for (long long step = 1; step <= cfg.steps; ++step) {
        auto ts = std::chrono::steady_clock::now();
        long long tau = tau_start + step;
        compute_tri_sparse(M, P, guard_bits, cfg.threads);
        size_t nz_p = 0;
        if (!find_max_exp_complex_sparse(P, k_tri, nz_p)) {
            stopped_reason = "all_zero_tri";
            final_tau = tau;
            break;
        }
        scale_pow2_complex_sparse(P, k_tri);
        M.swap_with(P);
        mpz_mul_ui(E, E, 3);
        mpz_add(E, E, k_tri);

        BigExpStats st = measure_complex_sparse(M, guard_bits);
        write_row(tau, k_tri, st);
        if (should_save(tau)) save_sparse_complex_state(snap_path(tau), M, actual_prec, tau, E);
        final_tau = tau;
        stimes << tau << "\t" << std::chrono::duration<double>(std::chrono::steady_clock::now() - ts).count()
               << "\t" << st.nz << "\n";
        stimes.flush();
    }

    mpz_clear(k_tri); mpz_clear(zero_z);
    {
        std::ofstream ef(out_dir / "E_final.txt");
        ef << "tau=" << final_tau << "\nE_bitlen=" << ((mpz_sgn(E) == 0) ? 0 : mpz_sizeinbase(E, 2))
           << "\nE_dec=" << mpz_to_dec(E) << "\n";
    }
    double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
    {
        std::ofstream mf(out_dir / "run_meta.json");
        mf << "{\n  \"engine\": \"tri_normalization_by_parameter_engine_v0_7_complex\",\n"
           << "  \"storage\": \"sparse_row_blocked\",\n"
           << "  \"gmp_version\": \"" << gmp_version << "\",\n"
           << "  \"complex_mode\": true,\n  \"N\": " << M.N << ",\n"
           << "  \"prec_bits_actual\": " << actual_prec << ",\n"
           << "  \"threads\": " << cfg.threads << ",\n"
           << "  \"final_tau\": " << final_tau << ",\n"
           << "  \"stopped_reason\": \"" << stopped_reason << "\",\n"
           << "  \"peak_rss_bytes\": " << peak_rss_bytes() << ",\n"
           << "  \"elapsed_sec\": " << std::fixed << std::setprecision(6) << elapsed << "\n}\n";
    }
    mpz_clear(E);
    std::cout << "Done [bigexp-complex]: N=" << M.N << " prec=" << actual_prec
              << " final_tau=" << final_tau << " status=" << stopped_reason
              << " elapsed=" << std::fixed << std::setprecision(3) << elapsed << "s\n";
    return 0;
}

// =============================================================================
// Real mode driver (same sequence as bigexp_v0_1 main)
// =============================================================================
// ===== NEW in v0_7 =====
// compute_tri_sparse with one array for each side of the triangle (same nonzero cells); a copy of the function above.
template <class V>
static void compute_tri_sparse_3(const SparseTensor<V>& M, const SparseTensor<V>& MB, const SparseTensor<V>& MC, SparseTensor<V>& P,
                               unsigned long guard_bits, int num_threads) {
    const int N = M.N;
    P.reset(N);

    std::vector<std::vector<EntryPv<V>>> ipq_by_iq(static_cast<size_t>(N) * N);
    std::vector<std::vector<EntryRKv<V>>> rpk_by_p(N);
    std::vector<std::vector<EntryJv<V>>> qjr_by_qr(static_cast<size_t>(N) * N);
    std::vector<uint8_t> has_qr(static_cast<size_t>(N) * N, 0);
    std::vector<uint8_t> has_q(N, 0);

    // Entries in flat order (a ascending, then (b,c) ascending), as in bigexp_v0_1
    for (int a = 0; a < N; ++a) {
        const auto& row = M.rows[static_cast<size_t>(a)];
        for (size_t c_i = 0; c_i < row.n; ++c_i) {
            int b = static_cast<int>(row.jk[c_i] / static_cast<uint32_t>(N));
            int c = static_cast<int>(row.jk[c_i] % static_cast<uint32_t>(N));
            const V* v = &row.val[c_i];
            const V* vb = &MB.rows[static_cast<size_t>(a)].val[c_i];  // the same cell, side q-r
            const V* vc = &MC.rows[static_cast<size_t>(a)].val[c_i];  // the same cell, side r-p
            ipq_by_iq[static_cast<size_t>(a) * N + c].push_back({b, v});
            rpk_by_p[b].push_back({a, c, vc});
            size_t qr = static_cast<size_t>(a) * N + c;
            qjr_by_qr[qr].push_back({b, vb});
            has_qr[qr] = 1;
            has_q[a] = 1;
        }
    }

    int T = std::max(1, std::min(num_threads, N));
    std::atomic<int> next_i(0);

    auto worker = [&]() {
        const size_t N2 = static_cast<size_t>(N) * N;
        LazyBuf<V> acc(N2);   // stage-1 accumulator indexed by r*N + k
        LazyBuf<V> outrow(N2);  // output row i indexed by j*N + k
        V prod;
        Scratch sc;

        while (true) {
            int i = next_i.fetch_add(1, std::memory_order_relaxed);
            if (i >= N) break;

            for (int q = 0; q < N; ++q) {
                if (!has_q[q]) continue;
                const auto& plist = ipq_by_iq[static_cast<size_t>(i) * N + q];
                if (plist.empty()) continue;

                acc.reset();

                const size_t q_off = static_cast<size_t>(q) * N;
                for (const auto& ep : plist) {
                    const V& a = *ep.v;
                    const auto& rklist = rpk_by_p[ep.p];
                    for (const auto& erk : rklist) {
                        if (!has_qr[q_off + erk.r]) continue;
                        size_t rk = static_cast<size_t>(erk.r) * N + erk.k;
                        vmul(prod, a, *erk.v, guard_bits, sc);
                        if (!acc.has(rk)) {
                            acc.touch(rk).set_from(prod);
                        } else {
                            vadd(acc.get(rk), prod, guard_bits, sc);
                        }
                    }
                }

                if (acc.touched.empty()) continue;
                std::sort(acc.touched.begin(), acc.touched.end());

                for (size_t rk : acc.touched) {
                    const V& av = acc.get(rk);
                    if (vz(av)) continue;
                    int r = static_cast<int>(rk / N);
                    int k = static_cast<int>(rk % N);
                    const auto& jlist = qjr_by_qr[q_off + r];
                    for (const auto& ej : jlist) {
                        vmul(prod, av, *ej.v, guard_bits, sc);
                        size_t jk = static_cast<size_t>(ej.j) * N + static_cast<size_t>(k);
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

int main(int argc, char** argv) {
    try {
        Config cfg = parse_args(argc, argv);

        mpf_set_default_prec(cfg.prec_bits);
        unsigned long actual_prec = mpf_get_default_prec();
        unsigned long guard_bits = actual_prec + 128;

        if (cfg.complex_mode) {
            if (!cfg.seed_all_val.empty())
                throw std::runtime_error("--seed-all-every-step is implemented for the real mode only");
            return run_complex_mode(cfg, actual_prec, guard_bits);
        }

        auto t_start = std::chrono::steady_clock::now();

        fs::path out_dir(cfg.out_dir);
        fs::path states_dir = out_dir / "states";
        fs::create_directories(states_dir);

        SparseBuilder<BigExpFloat> B;
        mpz_t E;
        mpz_init_set_ui(E, 0);
        long long tau_start = 0;

        if (!cfg.init_file.empty()) {
            load_state_sparse(cfg.init_file, B, E, tau_start);
        } else {
            init_builtin_sparse(cfg.init_builtin, B);
        }

        // Apply explicit seeds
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
                bef_add_inplace(B.at(sd.i, sd.j, sd.k), seed_bef, guard_bits, tmp_m, tmp_diff);
            }
            mpf_clear(seed_mpf);
            mpf_clear(tmp_m);
            mpz_clear(tmp_diff);
        }

        SparseTensor<BigExpFloat> M, P, Q;
        B.finalize(M);

        // Parse kappa
        mpf_t kappa_mpf, omk_mpf, one_mpf;
        mpf_init(kappa_mpf);
        mpf_init(omk_mpf);
        mpf_init_set_ui(one_mpf, 1);
        mpf_set_from_dec_or_rat(kappa_mpf, cfg.kappa_str);
        mpf_sub(omk_mpf, one_mpf, kappa_mpf);
        bool is_pure_tri = (mpf_cmp(kappa_mpf, one_mpf) == 0) && !cfg.antisym;
        if (mpf_sgn(kappa_mpf) <= 0 || mpf_cmp(kappa_mpf, one_mpf) > 0) {
            throw std::runtime_error("kappa must satisfy 0 < kappa <= 1");
        }
        BigExpFloat kappa_bef, omk_bef;
        kappa_bef.set_from_mpf(kappa_mpf);
        omk_bef.set_from_mpf(omk_mpf);
        mpf_clear(kappa_mpf);
        mpf_clear(omk_mpf);
        mpf_clear(one_mpf);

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

        auto write_traj_row = [&](long long tau, const mpz_t k_tri, const mpz_t k_mix, const BigExpStats& st) {
            traj << tau << "\t" << mpz_to_dec(k_tri) << "\t" << mpz_to_dec(k_mix) << "\t"
                 << ((mpz_sgn(E) == 0) ? 0 : mpz_sizeinbase(E, 2)) << "\t"
                 << st.nz << "\t" << st.max_e_bitlen << "\t"
                 << st.min_e_sign << "\t" << st.min_e_bitlen << "\t"
                 << st.min_e_log10_abs << "\t" << st.norm_log2 << "\n";
            traj.flush();
        };

        mpz_t k_tri, k_mix, zero_z;
        mpz_init_set_ui(k_tri, 0);
        mpz_init_set_ui(k_mix, 0);
        mpz_init_set_ui(zero_z, 0);

        // NEW in v0_4: the seed added to every cell before every Tri step
        const bool seed_all = !cfg.seed_all_val.empty();
        const long long seed_all_origin = cfg.seed_all_origin_set ? cfg.seed_all_origin : tau_start;
        BigExpFloat seed_all_plus, seed_all_minus;
        std::ofstream seedf;
        if (seed_all) {
            if (!is_pure_tri) throw std::runtime_error("--seed-all-every-step is implemented for pure Tri only (kappa = 1, no --antisym)");
            mpf_t sm;
            mpf_init(sm);
            mpf_set_from_dec_or_rat(sm, cfg.seed_all_val);
            seed_all_plus.set_from_mpf(sm);
            mpf_set_from_dec_or_rat(sm, "-" + cfg.seed_all_val);
            seed_all_minus.set_from_mpf(sm);
            mpf_clear(sm);
            if (seed_all_plus.is_zero) throw std::runtime_error("--seed-all-every-step value is zero");
            seedf.open(out_dir / "seed_every_step.tsv");
            if (!seedf) throw std::runtime_error("Cannot open seed_every_step.tsv");
            seedf << "tau\tseed_sign\tnz_after_seed\tmax_e_bitlen_after_seed\tmin_e_sign_after_seed\t"
                     "min_e_bitlen_after_seed\tmin_e_log10_abs_after_seed\tnorm_log2_after_seed\n";
            seedf << std::setprecision(17);
        }
        auto seed_all_sign_at = [&](long long tau) -> int {
            if (cfg.seed_all_sign == "plus") return 1;
            if (cfg.seed_all_sign == "minus") return -1;
            long long s = tau - seed_all_origin;
            return (((s % 2) + 2) % 2 == 0) ? 1 : -1;
        };

        // NEW in v0_5: the cells that receive the seed = the cells that are zero in the starting state
        std::vector<unsigned char> seed_cells;
        size_t seed_cells_count = 0;
        if (cfg.seed_all_only_zero_at_start) {
            if (!seed_all) throw std::runtime_error("--seed-all-only-cells-zero-at-start needs --seed-all-every-step");
            const size_t Nn = static_cast<size_t>(M.N);
            seed_cells.assign(Nn * Nn * Nn, 1);
            for (size_t i = 0; i < Nn; ++i) {
                const auto& r = M.rows[i];
                for (size_t c = 0; c < r.n; ++c) seed_cells[i * Nn * Nn + r.jk[c]] = 0;
            }
            for (unsigned char b : seed_cells) seed_cells_count += b;
        }

        const std::string& nmode = cfg.normalize;
        std::ofstream dsf(out_dir / "divided_summary.tsv"), dwf;
        dsf << "tau\tnumber_of_divisors\tlog2_smallest\tlog2_largest\n" << std::setprecision(17);
        if (nmode == "whole") { dwf.open(out_dir / "divided_whole.tsv"); dwf << "tau\tlog2_R\tR_mantissa_hex\tR_exponent2\n" << std::setprecision(17); }
        if (nmode == "block8" && M.N % 8 != 0) throw std::runtime_error("block8 needs N divisible by 8");
        if (nmode != "none" && mpz_sgn(E) != 0) throw std::runtime_error("the start state has E != 0");
        BigExpStats st0 = measure_sparse(M, guard_bits);
        write_traj_row(tau_start, zero_z, zero_z, st0);
        if (should_save(tau_start)) {
            save_sparse_state(snap_path(tau_start), M, actual_prec, tau_start, E);
        }

        std::string stopped_reason = "completed";
        long long final_tau = tau_start;

        BigExpFloat t1, t2, zero_v;
        mpf_t tmp_m;
        mpz_t tmp_diff;
        mpf_init(tmp_m);
        mpz_init(tmp_diff);

        for (long long step = 1; step <= cfg.steps; ++step) {
            auto ts = std::chrono::steady_clock::now();
            long long tau = tau_start + step;
            if (seed_all) {  // NEW in v0_4: x(tau-1) -> x'(tau-1)
                const long long tau_prev = tau - 1;
                const int sg = seed_all_sign_at(tau_prev);
                add_seed_to_every_cell_sparse(M, (sg > 0) ? seed_all_plus : seed_all_minus, guard_bits,
                                              cfg.seed_all_only_zero_at_start ? &seed_cells : nullptr);
                BigExpStats sa = measure_sparse(M, guard_bits);
                seedf << tau_prev << "\t" << sg << "\t" << sa.nz << "\t" << sa.max_e_bitlen << "\t"
                      << sa.min_e_sign << "\t" << sa.min_e_bitlen << "\t" << sa.min_e_log10_abs << "\t"
                      << sa.norm_log2 << "\n";
                seedf.flush();
            }
            DivSummary ds;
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

            size_t nz_p = 0;
            if (!find_max_exp_sparse(P, k_tri, nz_p)) {
                stopped_reason = "all_zero_tri";
                final_tau = tau;
                break;
            }
            if (nmode == "none") {
                scale_pow2_sparse(P, k_tri);
            } else if (nmode == "whole") {
                BigExpFloat Rw;
                divide_by_group_size(P, 1, [](size_t, size_t, size_t) { return size_t(0); }, guard_bits, ds, &Rw);
                dwf << tau << "\t" << bef_log2(Rw) << "\t" << mpf_to_hex_token_full(Rw.m) << "\t" << mpz_to_dec(Rw.e) << "\n"; dwf.flush();
            } else if (nmode == "block8") {
                const size_t B = static_cast<size_t>(M.N) / 8;
                divide_by_group_size(P, B * B * B, [B](size_t i, size_t j, size_t k) { return ((i / 8) * B + j / 8) * B + k / 8; }, guard_bits, ds);
            } else if (nmode == "cell") {
                SparseTensor<BigExpFloat> S2, Q2;
                copy_sparse(M, S2, true);
                compute_tri_sparse(S2, Q2, guard_bits, cfg.threads);
                divide_by_root_of_cells(P, Q2, ds);
            }
            if (nmode != "none") { dsf << tau << "\t" << ds.n << "\t" << ds.lo << "\t" << ds.hi << "\n"; dsf.flush(); }

            mpz_set_ui(k_mix, 0);
            if (is_pure_tri) {
                M.swap_with(P);
                if (nmode == "none") {
                    mpz_mul_ui(E, E, 3);
                    mpz_add(E, E, k_tri);
                }
            } else {
                int sgn = cfg.sign_align ? inner_product_sign_sparse(M, P, guard_bits) : 1;
                // Q = (1-kappa) M + kappa P over the union of the nonzero entries, in flat order
                SparseBuilder<BigExpFloat> QB;
                QB.N = M.N;
                for_each_union(M, P, [&](int i, uint32_t jk, const BigExpFloat* mv, const BigExpFloat* pv) {
                    bef_mul(t1, omk_bef, mv ? *mv : zero_v);
                    bef_mul(t2, kappa_bef, pv ? *pv : zero_v);
                    if (sgn < 0) t2.neg_inplace();
                    BigExpFloat& q = QB.at(i, static_cast<int>(jk / static_cast<uint32_t>(M.N)),
                                           static_cast<int>(jk % static_cast<uint32_t>(M.N)));
                    q.set_from(t1);
                    bef_add_inplace(q, t2, guard_bits, tmp_m, tmp_diff);
                });
                QB.finalize(Q);
                if (cfg.antisym) {
                    antisymmetrize_sparse(Q, P, guard_bits);
                    Q.swap_with(P);
                }
                size_t nz_q = 0;
                if (!find_max_exp_sparse(Q, k_mix, nz_q)) {
                    stopped_reason = "all_zero_mix";
                    final_tau = tau;
                    break;
                }
                scale_pow2_sparse(Q, k_mix);
                M.swap_with(Q);
                mpz_add(E, E, k_mix);
            }

            BigExpStats st = measure_sparse(M, guard_bits);
            write_traj_row(tau, k_tri, k_mix, st);

            if (should_save(tau)) {
                save_sparse_state(snap_path(tau), M, actual_prec, tau, E);
            }
            final_tau = tau;
            stimes << tau << "\t" << std::chrono::duration<double>(std::chrono::steady_clock::now() - ts).count()
                   << "\t" << st.nz << "\n";
            stimes.flush();
        }

        mpf_clear(tmp_m);
        mpz_clear(tmp_diff);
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
            std::ofstream mf(out_dir / "run_meta.json");
            mf << "{\n";
            mf << "  \"engine\": \"tri_normalization_by_parameter_engine_v0_7\",\n";
            mf << "  \"seed_all_every_step\": \"" << json_escape(cfg.seed_all_val) << "\",\n";
            mf << "  \"seed_all_sign\": \"" << json_escape(seed_all ? cfg.seed_all_sign : "") << "\",\n";
            mf << "  \"seed_all_origin\": " << (seed_all ? seed_all_origin : 0) << ",\n";
            mf << "  \"seed_all_only_cells_zero_at_start\": " << (cfg.seed_all_only_zero_at_start ? "true" : "false") << ",\n";
            mf << "  \"seed_all_cells_that_receive_the_seed\": " << seed_cells_count << ",\n";
            mf << "  \"normalize\": \"" << cfg.normalize << "\",\n";
            mf << "  \"storage\": \"sparse_row_blocked\",\n";
            mf << "  \"gmp_version\": \"" << gmp_version << "\",\n";
            mf << "  \"exponent_type\": \"mpz_t_unlimited\",\n";
            mf << "  \"N\": " << M.N << ",\n";
            mf << "  \"init_builtin\": \"" << json_escape(cfg.init_file.empty() ? cfg.init_builtin : "") << "\",\n";
            mf << "  \"init_file\": \"" << json_escape(cfg.init_file) << "\",\n";
            mf << "  \"seeds\": [";
            for (size_t s = 0; s < cfg.seeds.size(); ++s) {
                if (s > 0) mf << ", ";
                mf << "{\"i\": " << cfg.seeds[s].i
                   << ", \"j\": " << cfg.seeds[s].j
                   << ", \"k\": " << cfg.seeds[s].k
                   << ", \"val\": \"" << json_escape(cfg.seeds[s].val_str) << "\"}";
            }
            mf << "],\n";
            mf << "  \"prec_bits_requested\": " << cfg.prec_bits << ",\n";
            mf << "  \"prec_bits_actual\": " << actual_prec << ",\n";
            mf << "  \"guard_bits\": " << guard_bits << ",\n";
            mf << "  \"kappa\": \"" << json_escape(cfg.kappa_str) << "\",\n";
            mf << "  \"is_pure_tri\": " << (is_pure_tri ? "true" : "false") << ",\n";
            mf << "  \"sign_align\": " << (cfg.sign_align ? "true" : "false") << ",\n";
            mf << "  \"antisym\": " << (cfg.antisym ? "true" : "false") << ",\n";
            mf << "  \"tau_start\": " << tau_start << ",\n";
            mf << "  \"steps_requested\": " << cfg.steps << ",\n";
            mf << "  \"final_tau\": " << final_tau << ",\n";
            mf << "  \"threads\": " << cfg.threads << ",\n";
            mf << "  \"stopped_reason\": \"" << stopped_reason << "\",\n";
            mf << "  \"peak_rss_bytes\": " << peak_rss_bytes() << ",\n";
            mf << "  \"elapsed_sec\": " << std::fixed << std::setprecision(6) << elapsed << "\n";
            mf << "}\n";
        }

        mpz_clear(E);
        std::cout << "Done [v0_7]: N=" << M.N << " prec=" << actual_prec
                  << " final_tau=" << final_tau << " status=" << stopped_reason
                  << " elapsed=" << std::fixed << std::setprecision(3) << elapsed << "s\n";
        return 0;
    } catch (const std::exception& ex) {
        std::cerr << "Error: " << ex.what() << "\n";
        return 1;
    }
}
