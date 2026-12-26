// tri_bitexact_complex_normalization_by_parameter_engine.cpp   (bitexact_v1_1)   2026-12-26
//
// Made from bigexp_v0_8 by make_the_engine_from_v0_8_20261226.py. The rule, the storage (only the nonzero cells), the
// order of every sum, the options, the output files and the state file format are those of v0_8 (its header follows).
// What is changed is the representation of a number and the elementary operations, nothing else:
//
//   v0_8 and all earlier versions kept the mantissa in a GMP mpf value. An mpf value has its own exponent in units of
//   64-bit limbs and is cut at limb boundaries, so the mantissa and the exponent of a number were not independent: the
//   number of bits kept depended on where the leading bit fell inside a limb (512 requested: more than 512 kept;
//   mantissas of 589 and 596 bits are found in state files written by v0_7 and v0_8 with --prec 512), and the
//   rounding of the same computation changed when the state was multiplied by 2.
//
//   Here a number is 0, or  x = m * 2^(e - P):
//     m  integer (mpz) with exactly P bits, 2^(P-1) <= |m| < 2^P, carrying the sign;   P = --prec, exactly
//     e  integer (mpz) of any size; the same meaning as in v0_8 (x = f * 2^e with 0.5 <= |f| < 1, f = m / 2^P)
//   trunc_P(v) = the number of this form nearest to v between 0 and v (rounding toward zero; v itself if it fits).
//   Every elementary operation returns trunc_P of the EXACT result of that one operation on its stored operands:
//     bef_mul(a, b)          trunc_P(a * b)
//     bef_add_inplace(d, s)  trunc_P(d + s)        (no guard-bit cut: a far smaller addend is not dropped, see the proof there)
//     bef_div_inplace(v, d)  trunc_P(v / d)
//     bef_sqrt(x)            trunc_P(sqrt(x))
//   Only integer operations of GMP (mpz) are used for values. No mpf anywhere. No floating point enters a value.
//   Consequences expected to hold exactly, for every way of normalization (they follow from the definitions above;
//   when this file was made NO run of this engine had been made and nothing had been checked by running):
//     multiplying the start state by 2^k changes only exponents (none: E; others: nothing after the first division);
//     multiplying it by -1 changes only signs.
//   The sequence of operations is the one of v0_8. In particular the complex product is still
//     re = add(mul(a.re, b.re), -mul(a.im, b.im)),  im = add(mul(a.re, b.im), mul(a.im, b.re))
//   (three roundings per part), and sums are accumulated one term at a time in the order of v0_8.
//   A result of this engine is NOT digit for digit equal to a result of v0_8, because v0_8 kept more than P bits in a
//   way that depended on the limb position. The two are expected to agree exactly as long as no operation of either
//   engine has had to drop a nonzero bit and v0_8's guard-bit cut has not been used (not checked by running).
//
// State files (.tri2, TRI_BIGEXP_STATE_V1): the format of v0_8, unchanged. A mantissa is written as "0.<hex digits>@0"
//   (all P bits, trailing zero digits removed) followed by the exponent e in decimal: the exact value.
//   Reading: a mantissa token [-]H[.H][@[+-]D] (hexadecimal digits H, decimal exponent D of 16) is taken as its exact
//   value. If it has more than P significant bits the engine stops with an error; it never shortens an input.
//   A state file written by v0_7 or v0_8 with --prec 512 holds mantissas longer than 512 bits (589 and 596 bits have
//   been found; the header of v0_3 below says up to 640). Such a file is refused at --prec 512.
//   The start states written by the Python programs of 2026-12-25 with "512 bits" hold mantissas of up to 576 bits.
// Seeds (--seed, --seed-imag) and FORMAT DEC values: [+-]D[.D][(e|E|@)[+-]D], or two of them joined by "/".
//   The text is read as an exact rational number; the value used is trunc_P of it.
// Doubles appear only in the columns for looking at (norm_log2, min_e_log10_abs, log2 of the divisors); they are made
//   from the exact values at the end and never go back into the computation.
// Four things in this engine besides the change of the numbers. Each turns an input that would silently give another
// value, or never finish, into an error. They were made without asking first and declared afterwards; the author
// decided on 2026-12-26 to keep them:
//   a. Strict reading (set_from_hex_tokens, parse_dec_exact). v0_8 passed the text to mpf_set_str / mpz_set_str, which
//      also accept other spellings (white space inside, for example). With mpf gone the accepted spellings had to be
//      defined again; the loose grammar of v0_8 could not be reproduced with certainty, so anything outside the forms
//      given above is an error.
//   b. At most 18 digits in an exponent written in a text (parse_small_int: after "@" in a mantissa, after "e" in a
//      decimal). More digits would overflow a long long and silently give another value.
//   c. A decimal exponent beyond +-1000000 is an error (parse_dec_exact). This is a fence against an absurd input that
//      would never finish; the number 1000000 is not derived from anything.
//   d. --prec 0 is an error (main). With P = 0 the form of a number is not defined.
// guard_bits: still passed through the functions as in v0_8 (so that their text is unchanged) and written to
//   run_meta.json, but no operation on values uses it. It is used only for the display column norm_log2.
//
// Header of v0_8 follows.
//
// tri_complex_normalization_by_parameter_engine.cpp   (bigexp_v0_8)   2026-12-26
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

// ===== REPLACED in bitexact_v1_1 (v0_8 had here, verbatim from bigexp_v0_1 lines 35-159: BigExpFloat, bef_mul, bef_add_inplace on mpf) =====
// BigExpFloat: x = 0, or x = m * 2^(e - P) with m an integer of exactly P bits (sign in m) and e in mpz_t.
// -----------------------------------------------------------------------------
static unsigned long g_P = 0;  // P = --prec. Set once at the start of main, before any value exists; only read afterwards.

struct BigExpFloat {
    bool is_zero = true;
    mpz_t m;
    mpz_t e;

    BigExpFloat() {
        mpz_init_set_ui(m, 0);
        mpz_init_set_ui(e, 0);
    }

    ~BigExpFloat() {
        mpz_clear(m);
        mpz_clear(e);
    }

    BigExpFloat(const BigExpFloat&) = delete;
    BigExpFloat& operator=(const BigExpFloat&) = delete;

    void set_zero() {
        is_zero = true;
        mpz_set_ui(m, 0);
        mpz_set_ui(e, 0);
    }

    // The one place where bits are dropped.
    // On entry:  the EXACT value is  m * 2^e  with m ANY integer (not yet P bits).
    // On exit:   the stored form of trunc_P(value).
    //   Let L = number of bits of |m|. Then value = (m / 2^L) * 2^(e + L) with 0.5 <= |m / 2^L| < 1, so the stored
    //   exponent is e + L. The stored mantissa is m shifted to P bits: L > P: the low L - P bits are dropped by
    //   mpz_tdiv_q_2exp (quotient rounded toward zero, sign and magnitude); L < P: shifted left (exact); L = P: as is.
    void normalize() {
        if (mpz_sgn(m) == 0) {
            set_zero();
            return;
        }
        is_zero = false;
        const size_t L = mpz_sizeinbase(m, 2);  // exact for base 2; the sign is ignored
        if (L > g_P) {
            mpz_tdiv_q_2exp(m, m, L - g_P);
        } else if (L < g_P) {
            mpz_mul_2exp(m, m, g_P - L);
        }
        mpz_add_ui(e, e, L);
    }

    void set_from(const BigExpFloat& other) {
        if (other.is_zero) {
            set_zero();
            return;
        }
        is_zero = false;
        mpz_set(m, other.m);
        mpz_set(e, other.e);
    }

    void set_si(long v) {
        if (v == 0) {
            set_zero();
            return;
        }
        is_zero = false;
        mpz_set_si(m, v);
        mpz_set_ui(e, 0);
        normalize();
    }

    void neg_inplace() {
        if (!is_zero) mpz_neg(m, m);
    }
};

// trunc_P(a * b).  a * b = (a.m * b.m) * 2^(a.e + b.e - 2P) exactly; a.m * b.m has 2P - 1 or 2P bits.
static inline void bef_mul(BigExpFloat& out, const BigExpFloat& a, const BigExpFloat& b) {
    if (a.is_zero || b.is_zero) {
        out.set_zero();
        return;
    }
    out.is_zero = false;
    mpz_mul(out.m, a.m, b.m);
    mpz_add(out.e, a.e, b.e);
    mpz_sub_ui(out.e, out.e, 2 * g_P);
    out.normalize();
}

// dst = trunc_P(dst + src).  dst and src must be different objects.  (guard_bits is not used: see the header.)
// Write A for the operand with the larger stored exponent (dst if they are equal), B for the other, d = e_A - e_B >= 0.
//   A = m_A * 2^(e_A - P),  B = m_B * 2^(e_B - P).
// Near case, d <= P + 2:  A + B = (m_A * 2^d + m_B) * 2^(e_B - P), an exact integer sum; normalize() truncates it.
//   If the sum is exactly zero the result is zero.
// Far case, d >= P + 3:  the exact sum is not formed (d has no bound). Instead X = 4 m_A + sign(m_B) is given to
//   normalize() as the value X * 2^(e_A - P - 2). Proof that trunc_P(X * 2^(e_A-P-2)) = trunc_P(A + B):
//   in the unit u = 2^(e_A - P - 2), A = 4 m_A exactly, and 0 < |B| < 2^(e_B) <= 2^(e_A - P - 3) = u / 2 < u.
//   Take m_A > 0 (the other sign is the mirror image; all operations treat sign and magnitude).
//   (i)  B > 0:  4 m_A < (A + B)/u < 4 m_A + 1 = X.  4 m_A + 1 < 2^(P+2), so both have P + 2 bits; truncation to P bits
//        drops the two low bits: both give 4 m_A, i.e. the result is A.
//   (ii) B < 0:  X = 4 m_A - 1 < (A + B)/u < 4 m_A.
//        m_A > 2^(P-1): X >= 2^(P+1) + 3 has P + 2 bits; dropping two bits gives 4 m_A - 4 for X and for every real
//        number in (4 m_A - 1, 4 m_A): the result is (m_A - 1) * 2^(e_A - P).
//        m_A = 2^(P-1): 4 m_A = 2^(P+1); X = 2^(P+1) - 1 and every real number in (X, 2^(P+1)) lie below 2^(P+1),
//        where P-bit numbers are the even integers; truncation gives 2^(P+1) - 2 for both.
static inline void bef_add_inplace(BigExpFloat& dst, const BigExpFloat& src,
                                   unsigned long /*guard_bits*/, mpz_t tmp_m, mpz_t tmp_diff) {
    if (src.is_zero) return;
    if (dst.is_zero) {
        dst.set_from(src);
        return;
    }
    int cmp = mpz_cmp(dst.e, src.e);
    if (cmp >= 0) {
        mpz_sub(tmp_diff, dst.e, src.e);
        if (mpz_cmp_ui(tmp_diff, g_P + 3) >= 0) {
            // far case, A = dst, B = src
            mpz_mul_2exp(dst.m, dst.m, 2);
            if (mpz_sgn(src.m) > 0) mpz_add_ui(dst.m, dst.m, 1); else mpz_sub_ui(dst.m, dst.m, 1);
            mpz_sub_ui(dst.e, dst.e, g_P + 2);
            dst.normalize();
            return;
        }
        unsigned long sh = mpz_get_ui(tmp_diff);
        mpz_mul_2exp(dst.m, dst.m, sh);
        mpz_add(dst.m, dst.m, src.m);
        mpz_sub_ui(dst.e, src.e, g_P);
        dst.normalize();
    } else {
        mpz_sub(tmp_diff, src.e, dst.e);
        if (mpz_cmp_ui(tmp_diff, g_P + 3) >= 0) {
            // far case, A = src, B = dst
            const int sign_b = mpz_sgn(dst.m);
            mpz_mul_2exp(dst.m, src.m, 2);
            if (sign_b > 0) mpz_add_ui(dst.m, dst.m, 1); else mpz_sub_ui(dst.m, dst.m, 1);
            mpz_sub_ui(dst.e, src.e, g_P + 2);
            dst.normalize();
            return;
        }
        unsigned long sh = mpz_get_ui(tmp_diff);
        mpz_mul_2exp(tmp_m, src.m, sh);
        mpz_add(dst.m, dst.m, tmp_m);
        mpz_sub_ui(dst.e, dst.e, g_P);
        dst.normalize();
    }
}
// ===== END REPLACED (was VERBATIM END: bigexp_v0_1 lines 35-159) =====

// ===== bigexp_v0_1 lines 208-343 (parsing/formatting helpers, Cayley-Dickson tables); in bitexact_v1_1 the three mpf helpers are REPLACED, the rest is verbatim =====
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

// ===== REPLACED in bitexact_v1_1: v0_8 had here mpf_to_hex_token (not used), mpf_to_hex_token_full, mpf_set_from_dec_or_rat =====
static void gmp_free_str(char* raw) {
    void (*freefunc)(void*, size_t);
    mp_get_memory_functions(nullptr, nullptr, &freefunc);
    freefunc(raw, std::strlen(raw) + 1);
}

// The mantissa m (L bits, L = P for every stored value) as the token of v0_8: "[-]0.<hex digits>@0" = |m| / 2^L exactly.
// |m| is shifted left by 0..3 bits to a whole number n of hex digits: (|m| * 2^pad) / 16^n = |m| / 2^L, first digit 8..f.
// Trailing zero digits are removed, as in v0_8.
static std::string mant_to_hex_token_full(const mpz_t m) {
    if (mpz_sgn(m) == 0) return "0";
    mpz_t t;
    mpz_init(t);
    mpz_abs(t, m);
    const size_t L = mpz_sizeinbase(t, 2);
    mpz_mul_2exp(t, t, (4 - L % 4) % 4);
    char* raw = mpz_get_str(nullptr, 16, t);
    std::string digits(raw);
    gmp_free_str(raw);
    mpz_clear(t);
    size_t end = digits.size();
    while (end > 1 && digits[end - 1] == '0') --end;
    return std::string(mpz_sgn(m) < 0 ? "-0." : "0.") + digits.substr(0, end) + "@0";
}

static bool all_of_set(const std::string& t, const char* set) {
    if (t.empty()) return false;
    for (char c : t) if (!std::strchr(set, c)) return false;
    return true;
}

// A small signed decimal integer "[+-]D" (at most 18 digits) as long long; anything else is an error.
static long long parse_small_int(const std::string& t, const std::string& what) {
    size_t p = 0;
    bool neg = false;
    if (p < t.size() && (t[p] == '+' || t[p] == '-')) { neg = (t[p] == '-'); ++p; }
    const std::string d = t.substr(p);
    if (!all_of_set(d, "0123456789") || d.size() > 18) throw std::runtime_error("Invalid exponent in " + what);
    long long v = 0;
    for (char c : d) v = v * 10 + (c - '0');
    return neg ? -v : v;
}

// Exact value of a decimal text  [+-]D[.D][(e|E|@)[+-]D]  as num / den (den > 0). Nothing is rounded.
static void parse_dec_exact(const std::string& text, mpz_t num, mpz_t den) {
    size_t p = 0;
    bool neg = false;
    if (p < text.size() && (text[p] == '+' || text[p] == '-')) { neg = (text[p] == '-'); ++p; }
    size_t x = text.find_first_of("eE@", p);
    const std::string mant = text.substr(p, x == std::string::npos ? std::string::npos : x - p);
    long long ex = 0;
    if (x != std::string::npos) ex = parse_small_int(text.substr(x + 1), text);
    const size_t dot = mant.find('.');
    const std::string ip = mant.substr(0, dot);
    const std::string fp = (dot == std::string::npos) ? std::string() : mant.substr(dot + 1);
    const std::string digits = ip + fp;
    if (!all_of_set(digits, "0123456789") || (dot != std::string::npos && fp.empty() && ip.empty()))
        throw std::runtime_error("Invalid decimal number: " + text);
    if (mpz_set_str(num, digits.c_str(), 10) != 0) throw std::runtime_error("Invalid decimal number: " + text);
    if (neg) mpz_neg(num, num);
    ex -= static_cast<long long>(fp.size());
    if (ex > 1000000 || ex < -1000000) throw std::runtime_error("Decimal exponent out of range: " + text);
    mpz_set_ui(den, 1);
    mpz_t p10;
    mpz_init(p10);
    mpz_ui_pow_ui(p10, 10, static_cast<unsigned long>(ex >= 0 ? ex : -ex));
    if (ex >= 0) mpz_mul(num, num, p10); else mpz_mul(den, den, p10);
    mpz_clear(p10);
}

// out = trunc_P(value of the text), the text a decimal or "decimal/decimal", read as an exact rational number n / d.
// With s >= 0 chosen so that |n| * 2^s has at least P + 1 more bits than d, the quotient q of |n| * 2^s by d
// (mpz_tdiv_q, rounded toward zero) has at least P + 1 bits, and  q <= |n| 2^s / d < q + 1.  Truncating q to P bits is
// therefore the truncation of |n| / d to P bits. The value given to normalize() is  sign * q * 2^(-s).
static void bef_set_from_dec_or_rat(BigExpFloat& out, const std::string& s) {
    mpz_t n, d, n2, d2;
    mpz_init(n); mpz_init(d); mpz_init(n2); mpz_init(d2);
    try {
        auto slash = s.find('/');
        if (slash == std::string::npos) {
            parse_dec_exact(s, n, d);
        } else {
            try {
                parse_dec_exact(s.substr(0, slash), n, d);
                parse_dec_exact(s.substr(slash + 1), n2, d2);
            } catch (const std::exception&) {
                throw std::runtime_error("Invalid rational number: " + s);
            }
            if (mpz_sgn(n2) == 0) throw std::runtime_error("Zero denominator in rational: " + s);
            mpz_mul(n, n, d2);   // (n/d) / (n2/d2) = (n d2) / (d n2)
            mpz_mul(d, d, n2);
            if (mpz_sgn(d) < 0) { mpz_neg(n, n); mpz_neg(d, d); }
        }
        if (mpz_sgn(n) == 0) {
            out.set_zero();
        } else {
            const int sign = mpz_sgn(n);
            mpz_abs(n, n);
            const size_t bn = mpz_sizeinbase(n, 2), bd = mpz_sizeinbase(d, 2);
            const size_t want = g_P + 1 + bd;
            const size_t sh = (want > bn) ? (want - bn) : 0;
            mpz_mul_2exp(n, n, sh);
            mpz_tdiv_q(out.m, n, d);
            if (sign < 0) mpz_neg(out.m, out.m);
            mpz_set_ui(out.e, 0);
            mpz_sub_ui(out.e, out.e, sh);
            out.normalize();
        }
    } catch (...) {
        mpz_clear(n); mpz_clear(d); mpz_clear(n2); mpz_clear(d2);
        throw;
    }
    mpz_clear(n); mpz_clear(d); mpz_clear(n2); mpz_clear(d2);
}
// ===== END REPLACED =====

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
// ===== END of bigexp_v0_1 lines 208-343 (see the note at its beginning) =====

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
                           mpz_t tmp_m, mpz_t tmp_diff) {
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
                                   unsigned long guard_bits, mpz_t tmp_m, mpz_t tmp_diff) {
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
        << "  --seed <i,j,k,val>                  Add exact decimal/rational seed to the real part (repeatable)\n"
        << "  --seed-imag <i,j,k,val>             The same, to the imaginary part (repeatable)\n"
        << "  --prec <bits>                       Mantissa bits, exactly this number (default: 256)\n"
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
        else if (arg == "--seed-imag") cfg.seeds.push_back(parse_seed(need(arg), true));  // NEW in v0_8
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

// Exchange two values without copying limbs (bitexact_v1_1: both fields are mpz).
static inline void vswap(BigExpFloat& a, BigExpFloat& b) {
    std::swap(a.is_zero, b.is_zero);
    mpz_swap(a.m, b.m);
    mpz_swap(a.e, b.e);
}
static inline void vswap(BigExpComplex& a, BigExpComplex& b) {
    vswap(a.re, b.re);
    vswap(a.im, b.im);
}

// Scratch objects used by one worker (the same objects bigexp_v0_1 creates in its workers)
struct Scratch {
    BigExpFloat t1, t2;
    mpz_t tmp_m;
    mpz_t tmp_diff;
    Scratch() { mpz_init(tmp_m); mpz_init(tmp_diff); }
    ~Scratch() { mpz_clear(tmp_m); mpz_clear(tmp_diff); }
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
// NEW in v0_8: .tri2 state files for complex cells (TRI_BIGEXP_STATE_V1)
//   every imaginary part exactly zero -> FORMAT BIGEXP_HEX, the statements of save_sparse_state of v0_7
//   otherwise                           -> FORMAT BIGEXP_COMPLEX_HEX
// =============================================================================
static bool all_imag_zero(const SparseTensor<BigExpComplex>& M) {
    for (const auto& r : M.rows) for (size_t c = 0; c < r.n; ++c) if (!r.val[c].im.is_zero) return false;
    return true;
}

static void save_state_v0_8(const fs::path& path, const SparseTensor<BigExpComplex>& M,
                            unsigned long prec_bits, long long tau, const mpz_t E) {
    const bool real_only = all_imag_zero(M);
    std::ofstream ofs(path);
    if (!ofs) throw std::runtime_error("Cannot open for write: " + path.string());
    ofs << "# TRI_BIGEXP_STATE_V1\n";
    ofs << "# MANTISSA_FULL_LIMBS 1\n";
    ofs << "N " << M.N << "\n";
    ofs << "PREC_BITS " << prec_bits << "\n";
    ofs << "TAU " << tau << "\n";
    ofs << "E_DEC " << mpz_to_dec(E) << "\n";
    ofs << "NZ " << M.nnz() << "\n";
    ofs << (real_only ? "FORMAT BIGEXP_HEX\n" : "FORMAT BIGEXP_COMPLEX_HEX\n");
    const uint32_t N = static_cast<uint32_t>(M.N);
    for (int i = 0; i < M.N; ++i) {
        const auto& r = M.rows[static_cast<size_t>(i)];
        for (size_t c = 0; c < r.n; ++c) {
            const BigExpComplex& v = r.val[c];
            if (real_only) {
                ofs << i << ' ' << (r.jk[c] / N) << ' ' << (r.jk[c] % N) << ' '
                    << mant_to_hex_token_full(v.re.m) << ' ' << mpz_to_dec(v.re.e) << '\n';
            } else {
                ofs << i << ' ' << (r.jk[c] / N) << ' ' << (r.jk[c] % N) << ' '
                    << (v.re.is_zero ? "0" : mant_to_hex_token_full(v.re.m)) << ' '
                    << (v.re.is_zero ? "0" : mpz_to_dec(v.re.e)) << ' '
                    << (v.im.is_zero ? "0" : mant_to_hex_token_full(v.im.m)) << ' '
                    << (v.im.is_zero ? "0" : mpz_to_dec(v.im.e)) << '\n';
            }
        }
    }
}

// One value from the two tokens of a state file (the statements of load_state_sparse of v0_7)
static void set_from_hex_tokens(BigExpFloat& v, const std::string& m_tok, const std::string& e_tok, const fs::path& path) {
    // bitexact_v1_1: the token [-]H[.H][@[+-]D] is read as its exact value
    //   sign * (the hex digits as one integer) * 16^(D - number of digits after the point) * 2^(e_tok - 0),
    //   where the stored exponent convention of the file is  value = (mantissa value) * 2^(e_tok).
    //   More than P significant bits: error (the engine never shortens an input). Otherwise normalize() only shifts.
    if (m_tok == "0") {
        v.set_zero();
    } else {
        size_t p = 0;
        const bool neg = (m_tok[0] == '-');
        if (neg) ++p;
        const size_t at = m_tok.find('@', p);
        const std::string mant = m_tok.substr(p, at == std::string::npos ? std::string::npos : at - p);
        const long long ex16 = (at == std::string::npos) ? 0 : parse_small_int(m_tok.substr(at + 1), path.string());
        const size_t dot = mant.find('.');
        const std::string ip = mant.substr(0, dot);
        const std::string fp = (dot == std::string::npos) ? std::string() : mant.substr(dot + 1);
        const std::string digits = ip + fp;
        const std::string edig = (!e_tok.empty() && e_tok[0] == '-') ? e_tok.substr(1) : e_tok;
        if (!all_of_set(digits, "0123456789abcdefABCDEF") || !all_of_set(edig, "0123456789") ||
            mpz_set_str(v.m, digits.c_str(), 16) != 0 ||
            mpz_set_str(v.e, e_tok.c_str(), 10) != 0) {
            throw std::runtime_error("Invalid BIGEXP_HEX token in " + path.string());
        }
        if (mpz_sgn(v.m) != 0) {  // v.m is still the magnitude here (the sign is applied below)
            const size_t L = mpz_sizeinbase(v.m, 2);
            const size_t low = mpz_scan1(v.m, 0);  // index of the lowest 1 bit of a positive number
            if (L - low > g_P) {
                throw std::runtime_error("A mantissa in " + path.string() + " has " + std::to_string(L - low) +
                                         " significant bits, more than --prec " + std::to_string(g_P) +
                                         "; the engine does not shorten an input");
            }
        }
        if (neg) mpz_neg(v.m, v.m);
        // value = m * 16^(ex16 - number of digits after the point) * 2^(e_tok) = m * 2^(e_tok + 4 * (ex16 - nfrac))
        const long long sh4 = 4 * (ex16 - static_cast<long long>(fp.size()));
        if (sh4 >= 0) mpz_add_ui(v.e, v.e, static_cast<unsigned long>(sh4));
        else mpz_sub_ui(v.e, v.e, static_cast<unsigned long>(-sh4));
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

    while (std::getline(ifs, line)) {
        if (line.empty() || line[0] == '#') continue;
        std::istringstream iss(line);
        int i, j, k;
        if (!(iss >> i >> j >> k)) continue;
        if (i < 0 || i >= N || j < 0 || j >= N || k < 0 || k >= N) {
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
            if (!(iss >> rm >> re >> im >> ie)) { throw std::runtime_error("Short BIGEXP_COMPLEX_HEX line in " + path.string()); }
            set_from_hex_tokens(v.re, rm, re, path);
            set_from_hex_tokens(v.im, im, ie, path);
        } else {  // DEC: a real value
            std::string val_tok;
            iss >> val_tok;
            bef_set_from_dec_or_rat(v.re, val_tok);
            v.im.set_zero();
        }
    }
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
struct BigExpStats {
    size_t nz = 0;
    size_t max_e_bitlen = 0;
    int min_e_sign = 0;
    size_t min_e_bitlen = 0;
    double min_e_log10_abs = -std::numeric_limits<double>::infinity();
    double norm_log2 = -std::numeric_limits<double>::infinity();
};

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
        // bitexact_v1_1: the same quantity as in v0_8 (display only), with integers:
        //   sum_sq = sum over the parts with e_max - e <= sq_guard of  m^2 * 2^(2 (sq_guard - (e_max - e)))   (exact)
        //          = 2^(2 P + 2 sq_guard) * sum of ((m / 2^P) * 2^-(e_max - e))^2
        mpz_t sum_sq, sq;
        mpz_init_set_ui(sum_sq, 0); mpz_init(sq);
        unsigned long sq_guard = (guard_bits / 2) + 64;
        auto add_sq = [&](const BigExpFloat& f) {
            if (f.is_zero) return;
            mpz_sub(diff, e_max, f.e);
            if (mpz_cmp_ui(diff, sq_guard) > 0) return;
            unsigned long sh = mpz_get_ui(diff);
            mpz_mul(sq, f.m, f.m);
            mpz_mul_2exp(sq, sq, 2 * (sq_guard - sh));
            mpz_add(sum_sq, sum_sq, sq);
        };
        for (const auto& r : X.rows)
            for (size_t c = 0; c < r.n; ++c) {
                if (r.val[c].is_zero()) continue;
                add_sq(r.val[c].re);
                add_sq(r.val[c].im);
            }
        if (mpz_sgn(sum_sq) > 0) {
            long es = 0;
            double ms = mpz_get_d_2exp(&es, sum_sq);  // sum_sq = ms * 2^es, 0.5 <= ms < 1 (truncated to a double: display)
            es -= 2 * static_cast<long>(g_P) + 2 * static_cast<long>(sq_guard);
            st.norm_log2 = 0.5 * (static_cast<double>(es) + std::log2(ms)) + mpz_get_d(e_max);
        }
        mpz_clear(sum_sq); mpz_clear(sq);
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
// Driver (v0_8: complex cells; the sequence of the real mode driver of v0_7)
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


// ===== REPLACED in bitexact_v1_1: bef_sqrt, bef_div_inplace, bef_log2 (v0_8: mpf_sqrt, mpf_div, mpf_get_d_2exp) =====
// x = trunc_P(sqrt(x)), x > 0.  x = m * 2^(e - P) = (m * 2^s) * 2^(e - P - s). s = P if e is even, P + 1 if e is odd:
// then e - P - s = e - 2P or e - 2P - 1 is even, and m * 2^s has 2P or 2P + 1 bits, so its integer square root
// r = floor(sqrt(m * 2^s)) (mpz_sqrt: the truncated integer part) has P or P + 1 bits, at least P.
// r <= sqrt(m 2^s) < r + 1, so truncating r to P bits is the truncation of sqrt(m 2^s) to P bits.
// The value given to normalize() is  r * 2^((e - P - s) / 2).
static void bef_sqrt(BigExpFloat& x) {
    if (x.is_zero) return;
    const unsigned long s = mpz_odd_p(x.e) ? g_P + 1 : g_P;
    mpz_mul_2exp(x.m, x.m, s);
    mpz_sqrt(x.m, x.m);
    mpz_sub_ui(x.e, x.e, g_P);
    mpz_sub_ui(x.e, x.e, s);
    mpz_divexact_ui(x.e, x.e, 2);
    x.normalize();
}
// v = trunc_P(v / d), v and d not zero, v and d different objects.
// v / d = (m_v / m_d) * 2^(e_v - e_d) = (m_v * 2^(P+1) / m_d) * 2^(e_v - e_d - P - 1).
// |m_v| 2^(P+1) / |m_d| lies in (2^P, 2^(P+2)), so the quotient q (mpz_tdiv_q, rounded toward zero) has P + 1 or
// P + 2 bits, at least P, and |q| <= |m_v| 2^(P+1) / |m_d| < |q| + 1: truncating q to P bits is the truncation of
// the exact quotient to P bits. The value given to normalize() is  q * 2^(e_v - e_d - P - 1).
static inline void bef_div_inplace(BigExpFloat& v, const BigExpFloat& d) {
    mpz_mul_2exp(v.m, v.m, g_P + 1);
    mpz_tdiv_q(v.m, v.m, d.m);
    mpz_sub(v.e, v.e, d.e);
    mpz_sub_ui(v.e, v.e, g_P + 1);
    v.normalize();
}
// For looking at only (a double). x.m = d * 2^es with 0.5 <= |d| < 1 (es = P), so x = d * 2^(es - P + e).
static double bef_log2(const BigExpFloat& x) {
    long es = 0;
    const double d = mpz_get_d_2exp(&es, x.m);
    es -= static_cast<long>(g_P);
    return std::log2(std::fabs(d)) + static_cast<double>(es) + mpz_get_d(x.e);
}
// ===== END REPLACED =====
struct DivSummary { size_t n = 0; double lo = 0, hi = 0; void add(double l) { if (!n || l < lo) lo = l; if (!n || l > hi) hi = l; ++n; } };

// ===== NEW in v0_8: the divisions of v0_7 for complex cells (size of a cell = a^2 + b^2) =====
// Divides every cell of X by the size of its group. group(i, j, k) in [0, G). Sum of a^2 (+ b^2) in the order of the cells.
template <class F>
static void divide_by_group_size(SparseTensor<BigExpComplex>& X, size_t G, F group, unsigned long guard_bits, DivSummary& ds, BigExpFloat* only = nullptr) {
    const uint32_t N = static_cast<uint32_t>(X.N);
    std::unique_ptr<BigExpFloat[]> s(new BigExpFloat[G]);
    BigExpFloat sq; mpz_t tm; mpz_t td; mpz_init(tm); mpz_init(td);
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
    mpz_clear(tm); mpz_clear(td);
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
    BigExpFloat sq; mpz_t tm; mpz_t td; mpz_init(tm); mpz_init(td);
    for (int i = 0; i < X.N; ++i) {
        const auto& r = X.rows[static_cast<size_t>(i)]; auto& q = Y.rows[static_cast<size_t>(i)];
        q.jk = r.jk; q.n = r.n; q.val.reset(r.n ? new BigExpFloat[r.n] : nullptr);
        for (size_t c = 0; c < r.n; ++c) {
            if (!r.val[c].re.is_zero) bef_mul(q.val[c], r.val[c].re, r.val[c].re);
            if (!r.val[c].im.is_zero) { bef_mul(sq, r.val[c].im, r.val[c].im); bef_add_inplace(q.val[c], sq, guard_bits, tm, td); }
        }
    }
    mpz_clear(tm); mpz_clear(td);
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

        // bitexact_v1_1: P is exactly --prec (v0_8: mpf_set_default_prec, which gave more bits than asked for)
        if (cfg.prec_bits < 1) throw std::runtime_error("--prec must be at least 1");
        g_P = cfg.prec_bits;
        unsigned long actual_prec = g_P;
        unsigned long guard_bits = actual_prec + 128;  // no operation on values uses it; display column norm_log2 only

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
            mpz_t tmp_m;
            mpz_t tmp_diff;
            mpz_init(tmp_m);
            mpz_init(tmp_diff);
            BigExpFloat seed_bef;
            for (const auto& sd : cfg.seeds) {
                if (sd.i < 0 || sd.i >= B.N || sd.j < 0 || sd.j >= B.N || sd.k < 0 || sd.k >= B.N) {
                    throw std::runtime_error("Seed index out of range");
                }
                bef_set_from_dec_or_rat(seed_bef, sd.val_str);
                BigExpComplex& cell = B.at(sd.i, sd.j, sd.k);
                bef_add_inplace(sd.is_imag ? cell.im : cell.re, seed_bef, guard_bits, tmp_m, tmp_diff);
            }
            mpz_clear(tmp_m);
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
                dwf << tau << "\t" << bef_log2(Rw) << "\t" << mant_to_hex_token_full(Rw.m) << "\t" << mpz_to_dec(Rw.e) << "\n"; dwf.flush();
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
            mf << "  \"engine\": \"tri_bitexact_complex_normalization_by_parameter_engine_bitexact_v1_1\",\n";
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
        std::cout << "Done [bitexact_v1_1]: N=" << M.N << " prec=" << actual_prec
                  << " final_tau=" << final_tau << " status=" << stopped_reason
                  << " elapsed=" << std::fixed << std::setprecision(3) << elapsed << "s\n";
        return 0;
    } catch (const std::exception& ex) {
        std::cerr << "Error: " << ex.what() << "\n";
        return 1;
    }
}
