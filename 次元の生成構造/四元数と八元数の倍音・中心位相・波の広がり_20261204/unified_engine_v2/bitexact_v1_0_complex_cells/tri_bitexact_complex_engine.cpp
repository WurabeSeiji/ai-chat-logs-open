// tri_bitexact_complex_engine.cpp   (bitexact_v1_0)   2026-12-26
//
// Written from nothing. No line of the engines bigexp_v0_1 ... v0_8 is used.
// Reason: those engines kept the mantissa in a GMP mpf value. An mpf value has its own exponent in units of one
// limb (64 bit) and is cut off at limb boundaries, so the digits that survive depended on whether an intermediate
// sum had carried, and multiplying a state by 2 changed the low digits. Mantissa and exponent were not independent
// and the number of mantissa bits was not controlled by the program. This engine defines every number and every
// operation itself. GMP is used only for integers (mpz), where every operation is exact.
//
// ---------------------------------------------------------------------------------------------------------------
// 1. Numbers
//    P = number of mantissa bits (--mantissa-bits, required; the state file must name the same P).
//    A real number x is either exactly zero, or  x = m * 2^e  with
//       m : an integer, positive or negative, whose absolute value has EXACTLY P bits (2^(P-1) <= |m| < 2^P),
//       e : an integer without any bound.
//    m and e are two separate integers. Nothing else is stored. Zero is m = 0 (then e = 0).
//    A cell is a complex number z = a + i b : two real numbers a and b, each with its own m and its own e.
//
// 2. The one rounding
//    trunc_P(v), for an exact real value v: the number of the form above nearest to v on the side of zero
//    (the binary digits of |v| after the first P are dropped; nothing is rounded up). trunc_P(0) = 0.
//    trunc_P(-v) = -trunc_P(v) and trunc_P(2^k v) = 2^k trunc_P(v) for every integer k: the rounding does not
//    see the sign and does not see the exponent.
//    There is no other rounding, no threshold and no "guard" rule anywhere in this program.
//
// 3. Operations (every result is the EXACT value of the expression, then one trunc_P)
//    x (+) y            = trunc_P(x + y)
//    two2(x,y,u,v)      = trunc_P(x*y + u*v)          (the two products are formed exactly, as integers)
//    complex product    (a + i b)(c + i d) = two2(a,c,-b,d) + i two2(a,d,b,c)        NO complex conjugate.
//    |z|^2 of a cell    abs2(z) = two2(a,a,b,b) = trunc_P(a^2 + b^2)
//    x (/) y            = trunc_P(x / y)   (y > 0)
//    root(x)            = trunc_P(sqrt(x)) (x > 0)
//    complex sum        (a + i b) (+) (c + i d) = (a (+) c) + i (b (+) d)
//    How trunc_P(x + y) is formed without ever dropping a term: see sum2_trunc below (proof in the comment there).
//
// 4. One step.  N = side of the array, cells T_ijk, indices 0 .. N-1.
//    Tri3(A, B, C)_ijk = SUM_pqr A_ipq B_qjr C_rpk, formed in this fixed order:
//       stage 1:  W_iqrk = ( ... ((A_i0q * C_r0k) (+) (A_i1q * C_r1k)) (+) ... ) (+) (A_i,N-1,q * C_r,N-1,k)     p ascending
//       stage 2:  the terms W_iqrk * B_qjr are added with (+), starting from zero, q ascending and, for the same
//                 q, r ascending.
//    A term that is exactly zero changes nothing ( x (+) 0 = x exactly ), so zero terms are skipped.
//    The result does not depend on the number of threads: every row i is computed by one thread, with the order above.
//    Tri(T) = Tri3(T, T, T).
//    --normalize (required, no default):
//    none      T' = Tri(T). Then one common integer k is subtracted from every exponent (k = largest exponent of
//              all real and imaginary parts, plus P) and the integer E is replaced by 3 E + k.
//              The state means  stored value * 2^E.  Subtracting k changes no mantissa.
//    whole     U = Tri(T);  S = sum with (+) of abs2(U_ijk) over all cells in the order (i, j, k) ascending;
//              R = root(S);  T'_ijk = U_ijk (/) R  (real and imaginary part each).
//    block8    the same for every block of 8 x 8 x 8 cells separately (N must be divisible by 8); inside a block
//              the cells are added in the order (i, j, k) ascending.
//    cell      U = Tri(T);  Q = Tri3(D, D, D) with D_ijk = abs2(T_ijk) (real);  T'_ijk = U_ijk (/) root(Q_ijk).
//    triangle  a_pq = root( sum over i ascending of abs2(T_ipq) ),  A_ipq = T_ipq (/) a_pq
//              b_qr = root( sum over j ascending of abs2(T_qjr) ),  B_qjr = T_qjr (/) b_qr
//              c_rp = root( sum over k ascending of abs2(T_rpk) ),  C_rpk = T_rpk (/) c_rp
//              T' = Tri3(A, B, C).   (Every triangle is divided by the lengths of its three sides before the sum.)
//    A sum of abs2 that is exactly zero means that all its cells are exactly zero; they stay zero, nothing is divided.
//    In all ways but none, E must be 0 at the start and stays 0.
//
// 5. State files (.tri3, text). Everything that defines the state is in the file; nothing is lost when it is written:
//       # TRI_BITEXACT_STATE_V1
//       N <N>
//       MANTISSA_BITS <P>
//       TAU <tau>
//       E <decimal integer>
//       CELLS <number of cells that are not zero>
//       <i> <j> <k> <m of a, hexadecimal integer with sign> <e of a, decimal> <m of b> <e of b>     one line per cell
//    A part that is zero is written "0 0". Cells are written in the order (i, j, k) ascending.
//    Reading: MANTISSA_BITS must be equal to --mantissa-bits. A mantissa with FEWER than P bits is accepted and
//    shifted left to P bits (exponent reduced by the same amount: the value is unchanged, e.g. "1 0" is the number 1).
//    A mantissa with MORE than P bits is an error; the engine never shortens an input.
//    A run continued from a saved state (--init-file) performs exactly the operations of the uninterrupted run.
//
// 6. Outputs in --out-dir
//    states/state_tau_<tau>.tri3   the saved steps (--save-steps, --save-every)
//    trajectory.tsv   tau, k (way none; else 0), number of bits of E, cells not zero, real parts not zero,
//                     imaginary parts not zero, largest and smallest exponent of the parts (exact integers),
//                     log2_sum_abs2_display
//    divided.tsv      per step: number of divisors, log2 of the smallest and of the largest (display)
//    divided_whole.tsv (way whole) R of every step, exact (mantissa in hexadecimal, exponent in decimal)
//    step_times.tsv, E_final.txt, run_meta.json
//    Columns named "display" are made by converting to double precision AFTER the exact computation. They are for
//    looking at, they never go back into the computation, and they must not be used as exact values.
//
// 7. What this program does not have: built-in start states, seeds (a start state is a file made by another
//    program), kappa, sign alignment, antisymmetrization, sparse storage. All N^3 cells are kept in memory
//    (N = 512 would need more memory and time than this version can give; that is a limit of this version).
// ---------------------------------------------------------------------------------------------------------------

#include <gmp.h>
#include <sys/resource.h>

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

namespace fs = std::filesystem;

static unsigned long P = 0;  // mantissa bits, set once in main before any number is made

// ---------------------------------------------------------------------------------------------------------------
// Numbers
// ---------------------------------------------------------------------------------------------------------------
struct Num {
    mpz_t m;  // mantissa: 0, or |m| has exactly P bits
    mpz_t e;  // exponent: any integer (0 when m = 0)
    Num() { mpz_init(m); mpz_init(e); }
    ~Num() { mpz_clear(m); mpz_clear(e); }
    Num(const Num&) = delete;
    Num& operator=(const Num&) = delete;
    bool zero() const { return mpz_sgn(m) == 0; }
    void set_zero() { mpz_set_ui(m, 0); mpz_set_ui(e, 0); }
    void set(const Num& o) { mpz_set(m, o.m); mpz_set(e, o.e); }
    void swap(Num& o) { mpz_swap(m, o.m); mpz_swap(e, o.e); }
};

struct Cplx {
    Num re, im;
    bool zero() const { return re.zero() && im.zero(); }
    void set_zero() { re.set_zero(); im.set_zero(); }
    void set(const Cplx& o) { re.set(o.re); im.set(o.im); }
    void swap(Cplx& o) { re.swap(o.re); im.swap(o.im); }
};

// Integers used inside one thread
struct Work {
    mpz_t p1, q1, p2, q2;      // two exact products and their exponents
    mpz_t top1, top2, d, t;    // used by sum2_trunc
    Num r;                     // a result before it is swapped into its place
    Cplx c;                    // a complex product
    Work() { mpz_inits(p1, q1, p2, q2, top1, top2, d, t, nullptr); }
    ~Work() { mpz_clears(p1, q1, p2, q2, top1, top2, d, t, nullptr); }
    Work(const Work&) = delete;
    Work& operator=(const Work&) = delete;
};

// x.m is any integer, x.e its exponent. Afterwards x = trunc_P(the same value).
//   more than P bits: the low bits are dropped (mpz_tdiv_q_2exp divides and truncates toward zero, also for
//                     negative numbers), the exponent grows by the number of dropped bits.
//   fewer than P bits: shifted left, exponent reduced; the value is unchanged.
static void fix_bits(Num& x) {
    if (mpz_sgn(x.m) == 0) { mpz_set_ui(x.e, 0); return; }
    const size_t b = mpz_sizeinbase(x.m, 2);  // bits of |m|
    if (b > P) {
        const unsigned long s = static_cast<unsigned long>(b - P);
        mpz_tdiv_q_2exp(x.m, x.m, s);
        mpz_add_ui(x.e, x.e, s);
    } else if (b < P) {
        const unsigned long s = static_cast<unsigned long>(P - b);
        mpz_mul_2exp(x.m, x.m, s);
        mpz_sub_ui(x.e, x.e, s);
    }
}

// out = trunc_P( x1 * 2^e1 + x2 * 2^e2 ).  x1, x2: any integers (not only P-bit ones).  out is not x1/e1/x2/e2.
//
// Let A be the term whose highest bit is higher (top = e + number of bits; equal tops: the first term), B the other.
// Case 1 (exact):  eA - topB < P + 3.  Both terms are brought to the smaller of the two exponents by a left shift,
//   added as integers (exact), then fix_bits. The shift is bounded:
//     eA >= eB:  eA - eB < bits(B) + P + 3;    eA < eB:  eB - eA <= bits(A) - bits(B)  (because topA >= topB).
// Case 2 (B lies entirely below A):  eA - topB >= P + 3.  Then |B| < 2^topB <= 2^(eA - P - 3).
//   Write A' = xA * 2^(P+2), an integer, in units u = 2^(eA - P - 2). In these units the sum is A' + beta with
//   0 < |beta| < 1/2, and A' is a multiple of 2^(P+2) with at least P + 3 bits.
//   trunc_P keeps the first P bits, so the numbers it can return are, near A', multiples of at least 2 units
//   (2^(bits(A') - P) >= 8 in the binade of A', 2^(bits(A') - 1 - P) >= 4 in the binade below).
//   beta > 0: trunc_P(A' + beta) = largest such number <= A' + beta. No integer lies in (A', A' + 1) and A' + 1 is
//             itself not such a number, so the result is the same as trunc_P(A' + 1).
//   beta < 0: no integer lies in (A' - 1, A'), so the result is the same as trunc_P(A' - 1).
//   (For negative A the same with the signs exchanged; trunc_P is symmetric.)
//   So in case 2:  out = trunc_P( (xA * 2^(P+2) + sign(B)) * 2^(eA - P - 2) ), which is exact trunc_P of the true sum.
// No term is ever dropped and no approximation is made in either case.
static void sum2_trunc(Num& out, const mpz_t x1, const mpz_t e1, const mpz_t x2, const mpz_t e2, Work& w) {
    if (mpz_sgn(x1) == 0) { mpz_set(out.m, x2); mpz_set(out.e, e2); fix_bits(out); return; }
    if (mpz_sgn(x2) == 0) { mpz_set(out.m, x1); mpz_set(out.e, e1); fix_bits(out); return; }
    mpz_add_ui(w.top1, e1, static_cast<unsigned long>(mpz_sizeinbase(x1, 2)));
    mpz_add_ui(w.top2, e2, static_cast<unsigned long>(mpz_sizeinbase(x2, 2)));
    const bool first = mpz_cmp(w.top1, w.top2) >= 0;
    mpz_srcptr xA = first ? x1 : x2, eA = first ? e1 : e2;
    mpz_srcptr xB = first ? x2 : x1, eB = first ? e2 : e1;
    mpz_srcptr topB = first ? w.top2 : w.top1;
    mpz_sub(w.d, eA, topB);
    if (mpz_cmp_ui(w.d, P + 3) >= 0) {  // case 2
        mpz_mul_2exp(out.m, xA, P + 2);
        if (mpz_sgn(xB) > 0) mpz_add_ui(out.m, out.m, 1); else mpz_sub_ui(out.m, out.m, 1);
        mpz_sub_ui(out.e, eA, P + 2);
        fix_bits(out);
        return;
    }
    if (mpz_cmp(eA, eB) >= 0) {  // case 1
        mpz_sub(w.d, eA, eB);
        if (!mpz_fits_ulong_p(w.d)) throw std::runtime_error("sum2_trunc: shift out of range (cannot happen)");
        mpz_mul_2exp(w.t, xA, mpz_get_ui(w.d));
        mpz_add(out.m, w.t, xB);
        mpz_set(out.e, eB);
    } else {
        mpz_sub(w.d, eB, eA);
        if (!mpz_fits_ulong_p(w.d)) throw std::runtime_error("sum2_trunc: shift out of range (cannot happen)");
        mpz_mul_2exp(w.t, xB, mpz_get_ui(w.d));
        mpz_add(out.m, w.t, xA);
        mpz_set(out.e, eA);
    }
    fix_bits(out);
}

// dst = dst (+) src
static inline void add_inplace(Num& dst, const Num& src, Work& w) {
    if (src.zero()) return;
    if (dst.zero()) { dst.set(src); return; }
    sum2_trunc(w.r, dst.m, dst.e, src.m, src.e, w);
    dst.swap(w.r);
}
static inline void add_inplace(Cplx& dst, const Cplx& src, Work& w) {
    add_inplace(dst.re, src.re, w);
    add_inplace(dst.im, src.im, w);
}

// out = trunc_P( a*b + sgn * c*d ),  sgn = +1 or -1.  out is none of a, b, c, d.
static inline void two2(Num& out, const Num& a, const Num& b, int sgn, const Num& c, const Num& d, Work& w) {
    mpz_mul(w.p1, a.m, b.m); mpz_add(w.q1, a.e, b.e);
    mpz_mul(w.p2, c.m, d.m); mpz_add(w.q2, c.e, d.e);
    if (sgn < 0) mpz_neg(w.p2, w.p2);
    sum2_trunc(out, w.p1, w.q1, w.p2, w.q2, w);
}

// out = a * b (complex product, no conjugate).  out is neither a nor b.
static inline void cmul(Cplx& out, const Cplx& a, const Cplx& b, Work& w) {
    two2(out.re, a.re, b.re, -1, a.im, b.im, w);
    two2(out.im, a.re, b.im, +1, a.im, b.re, w);
}

// out = abs2(z) = trunc_P(a^2 + b^2)
static inline void abs2(Num& out, const Cplx& z, Work& w) {
    two2(out, z.re, z.re, +1, z.im, z.im, w);
}

// x = x (/) d = trunc_P(x / d),  d > 0.
//   |x.m| / d.m lies in (1/2, 2), so trunc(|x.m| * 2^(P+1) / d.m) has P + 1 or P + 2 bits; fix_bits then drops the
//   last 1 or 2 bits. Truncating twice toward zero is the same as truncating once.
static inline void div_inplace(Num& x, const Num& d, Work& w) {
    if (x.zero()) return;
    mpz_mul_2exp(w.t, x.m, P + 1);
    mpz_tdiv_q(x.m, w.t, d.m);
    mpz_sub(x.e, x.e, d.e);
    mpz_sub_ui(x.e, x.e, P + 1);
    fix_bits(x);
}

// out = root(a) = trunc_P(sqrt(a)),  a > 0.
//   s = P or P + 1, chosen so that a.e - s is even. a.m * 2^s has 2P or 2P + 1 bits; its integer square root
//   (mpz_sqrt: the largest integer whose square is not larger) has P or P + 1 bits; fix_bits drops at most one bit.
static inline void root(Num& out, const Num& a, Work& w) {
    const bool e_odd = mpz_odd_p(a.e) != 0;
    const bool p_odd = (P % 2) == 1;
    const unsigned long s = (e_odd == p_odd) ? P : P + 1;
    mpz_mul_2exp(w.t, a.m, s);
    mpz_sqrt(out.m, w.t);
    mpz_sub_ui(out.e, a.e, s);
    mpz_divexact_ui(out.e, out.e, 2);
    fix_bits(out);
}

// Display only: log2 |x| in double precision. Never used in the computation.
static double log2_display(const Num& x) {
    if (x.zero()) return -std::numeric_limits<double>::infinity();
    long ex = 0;
    const double d = mpz_get_d_2exp(&ex, x.m);
    return std::log2(std::fabs(d)) + static_cast<double>(ex) + mpz_get_d(x.e);
}

static std::string z_str(const mpz_t z, int base) {
    char* raw = mpz_get_str(nullptr, base, z);
    std::string s(raw);
    void (*freefunc)(void*, size_t);
    mp_get_memory_functions(nullptr, nullptr, &freefunc);
    freefunc(raw, std::strlen(raw) + 1);
    return s;
}

// ---------------------------------------------------------------------------------------------------------------
// The array: all N^3 cells, cell (i, j, k) at index (i*N + j)*N + k
// ---------------------------------------------------------------------------------------------------------------
struct Array {
    int N = 0;
    std::unique_ptr<Cplx[]> c;
    void reset(int n) { N = n; c.reset(new Cplx[static_cast<size_t>(n) * n * n]); }
    size_t size() const { return static_cast<size_t>(N) * N * N; }
    Cplx& at(int i, int j, int k) { return c[(static_cast<size_t>(i) * N + j) * N + k]; }
    const Cplx& at(int i, int j, int k) const { return c[(static_cast<size_t>(i) * N + j) * N + k]; }
    void copy_from(const Array& o) { reset(o.N); for (size_t x = 0; x < size(); ++x) c[x].set(o.c[x]); }
    void swap(Array& o) { std::swap(N, o.N); c.swap(o.c); }
};

// ---------------------------------------------------------------------------------------------------------------
// State files
// ---------------------------------------------------------------------------------------------------------------
// A whole token as a decimal integer; anything else (also "512abc") is an error.
static long long whole_ll(const std::string& tok, const std::string& what) {
    size_t pos = 0;
    long long v = 0;
    try { v = std::stoll(tok, &pos, 10); } catch (const std::exception&) { pos = std::string::npos; }
    if (pos != tok.size()) throw std::runtime_error("Not a whole decimal integer for " + what + ": " + tok);
    return v;
}

static void write_part(std::ostream& o, const Num& x) {
    if (x.zero()) o << "0 0"; else o << z_str(x.m, 16) << ' ' << z_str(x.e, 10);
}

static void save_state(const fs::path& path, const Array& M, long long tau, const mpz_t E) {
    std::ofstream o(path);
    if (!o) throw std::runtime_error("Cannot open for write: " + path.string());
    size_t cells = 0;
    for (size_t x = 0; x < M.size(); ++x) if (!M.c[x].zero()) ++cells;
    o << "# TRI_BITEXACT_STATE_V1\n";
    o << "N " << M.N << "\n";
    o << "MANTISSA_BITS " << P << "\n";
    o << "TAU " << tau << "\n";
    o << "E " << z_str(E, 10) << "\n";
    o << "CELLS " << cells << "\n";
    for (int i = 0; i < M.N; ++i) for (int j = 0; j < M.N; ++j) for (int k = 0; k < M.N; ++k) {
        const Cplx& z = M.at(i, j, k);
        if (z.zero()) continue;
        o << i << ' ' << j << ' ' << k << ' ';
        write_part(o, z.re); o << ' ';
        write_part(o, z.im); o << '\n';
    }
    o.flush();
    if (!o) throw std::runtime_error("Write failed: " + path.string());
}

static void read_part(Num& x, const std::string& m_tok, const std::string& e_tok, const std::string& where) {
    if (mpz_set_str(x.m, m_tok.c_str(), 16) != 0 || mpz_set_str(x.e, e_tok.c_str(), 10) != 0)
        throw std::runtime_error("Not a number in " + where);
    if (mpz_sgn(x.m) == 0) {
        if (mpz_sgn(x.e) != 0) throw std::runtime_error("Zero mantissa with nonzero exponent in " + where);
        return;
    }
    if (mpz_sizeinbase(x.m, 2) > P) throw std::runtime_error("Mantissa with more than MANTISSA_BITS bits in " + where);
    fix_bits(x);  // fewer than P bits: shifted left, value unchanged
}

static void load_state(const fs::path& path, Array& M, long long& tau, mpz_t E) {
    std::ifstream f(path);
    if (!f) throw std::runtime_error("Cannot open for read: " + path.string());
    std::string line;
    if (!std::getline(f, line) || line != "# TRI_BITEXACT_STATE_V1") throw std::runtime_error("Not a TRI_BITEXACT_STATE_V1 file: " + path.string());
    int N = -1; long long file_bits = -1, cells = -1; bool has_tau = false, has_E = false;
    while (cells < 0) {
        if (!std::getline(f, line)) throw std::runtime_error("Header incomplete: " + path.string());
        std::istringstream is(line);
        std::string key, val, extra;
        if (!(is >> key >> val) || (is >> extra)) throw std::runtime_error("Bad header line: " + line);
        if (key == "N") N = static_cast<int>(whole_ll(val, key));
        else if (key == "MANTISSA_BITS") file_bits = whole_ll(val, key);
        else if (key == "TAU") { tau = whole_ll(val, key); has_tau = true; }
        else if (key == "E") { if (mpz_set_str(E, val.c_str(), 10) != 0) throw std::runtime_error("Bad E: " + line); has_E = true; }
        else if (key == "CELLS") cells = whole_ll(val, key);
        else throw std::runtime_error("Unknown header key: " + key);
    }
    if (N <= 0 || file_bits < 0 || !has_tau || !has_E) throw std::runtime_error("Header incomplete: " + path.string());
    if (static_cast<unsigned long>(file_bits) != P) throw std::runtime_error("MANTISSA_BITS of the file is not --mantissa-bits");
    M.reset(N);
    std::vector<unsigned char> seen(M.size(), 0);
    long long n_lines = 0;
    while (std::getline(f, line)) {
        if (line.empty()) continue;
        std::istringstream is(line);
        int i, j, k; std::string rm, re, im, ie, extra;
        if (!(is >> i >> j >> k >> rm >> re >> im >> ie) || (is >> extra)) throw std::runtime_error("Bad cell line: " + line);
        if (i < 0 || i >= N || j < 0 || j >= N || k < 0 || k >= N) throw std::runtime_error("Index out of range: " + line);
        const size_t idx = (static_cast<size_t>(i) * N + j) * N + k;
        if (seen[idx]) throw std::runtime_error("Cell given twice: " + line);
        seen[idx] = 1;
        Cplx& z = M.c[idx];
        read_part(z.re, rm, re, line);
        read_part(z.im, im, ie, line);
        if (z.zero()) throw std::runtime_error("A cell line with value zero: " + line);
        ++n_lines;
    }
    if (n_lines != cells) throw std::runtime_error("CELLS does not agree with the number of cell lines: " + path.string());
}

// ---------------------------------------------------------------------------------------------------------------
// Tri3(A, B, C)_ijk = SUM_pqr A_ipq B_qjr C_rpk in the fixed order of section 4 of the header
// ---------------------------------------------------------------------------------------------------------------
static void tri3(const Array& A, const Array& B, const Array& C, Array& out, int threads) {
    const int N = A.N;
    if (B.N != N || C.N != N) throw std::runtime_error("tri3: sizes differ");
    out.reset(N);
    std::atomic<int> next_i(0);
    std::vector<std::string> errors(static_cast<size_t>(std::max(1, threads)));

    auto worker = [&](int tid) {
        try {
            Work w;
            const size_t N2 = static_cast<size_t>(N) * N;
            std::unique_ptr<Cplx[]> W(new Cplx[N2]);  // stage 1, index r*N + k
            while (true) {
                const int i = next_i.fetch_add(1, std::memory_order_relaxed);
                if (i >= N) break;
                // out row i starts as zero (reset made all cells zero)
                for (int q = 0; q < N; ++q) {
                    // stage 1: W_rk = sum over p ascending of A_ipq * C_rpk
                    bool any = false;
                    for (size_t x = 0; x < N2; ++x) W[x].set_zero();
                    for (int p = 0; p < N; ++p) {
                        const Cplx& a = A.at(i, p, q);
                        if (a.zero()) continue;
                        for (int r = 0; r < N; ++r) for (int k = 0; k < N; ++k) {
                            const Cplx& c = C.at(r, p, k);
                            if (c.zero()) continue;
                            cmul(w.c, a, c, w);
                            add_inplace(W[static_cast<size_t>(r) * N + k], w.c, w);
                            any = true;
                        }
                    }
                    if (!any) continue;
                    // stage 2: out_ijk gets W_rk * B_qjr, r ascending (q ascending is the outer loop)
                    for (int r = 0; r < N; ++r) for (int k = 0; k < N; ++k) {
                        const Cplx& wv = W[static_cast<size_t>(r) * N + k];
                        if (wv.zero()) continue;
                        for (int j = 0; j < N; ++j) {
                            const Cplx& b = B.at(q, j, r);
                            if (b.zero()) continue;
                            cmul(w.c, wv, b, w);
                            add_inplace(out.at(i, j, k), w.c, w);
                        }
                    }
                }
            }
        } catch (const std::exception& ex) {
            errors[static_cast<size_t>(tid)] = ex.what();
        }
    };

    const int T = std::max(1, std::min(threads, N));
    if (T == 1) {
        worker(0);
    } else {
        std::vector<std::thread> th;
        th.reserve(static_cast<size_t>(T));
        for (int t = 0; t < T; ++t) th.emplace_back(worker, t);
        for (auto& x : th) x.join();
    }
    for (const auto& e : errors) if (!e.empty()) throw std::runtime_error("tri3: " + e);
}

// ---------------------------------------------------------------------------------------------------------------
// Divisions of the normalizations
// ---------------------------------------------------------------------------------------------------------------
struct DivSummary {
    size_t n = 0; double lo = 0, hi = 0;
    void add(double l) { if (!n || l < lo) lo = l; if (!n || l > hi) hi = l; ++n; }
};

// Every cell of X is divided by root( sum of abs2 of the cells of its group ). group(i, j, k) in [0, G).
// The sum of a group is formed with (+) in the order (i, j, k) ascending. A group whose sum is zero is left alone.
// If first_divisor is given, it receives the divisor of group 0 (zero if that group is all zero).
template <class F>
static void divide_by_group(Array& X, size_t G, F group, DivSummary& ds, Work& w, Num* first_divisor = nullptr) {
    const int N = X.N;
    std::unique_ptr<Num[]> s(new Num[G]);
    Num a2;
    for (int i = 0; i < N; ++i) for (int j = 0; j < N; ++j) for (int k = 0; k < N; ++k) {
        const Cplx& z = X.at(i, j, k);
        if (z.zero()) continue;
        abs2(a2, z, w);
        add_inplace(s[group(i, j, k)], a2, w);
    }
    Num rt;
    for (size_t g = 0; g < G; ++g) {
        if (s[g].zero()) continue;
        root(rt, s[g], w);
        s[g].swap(rt);
        ds.add(log2_display(s[g]));
    }
    for (int i = 0; i < N; ++i) for (int j = 0; j < N; ++j) for (int k = 0; k < N; ++k) {
        Cplx& z = X.at(i, j, k);
        if (z.zero()) continue;
        const Num& d = s[group(i, j, k)];
        div_inplace(z.re, d, w);
        div_inplace(z.im, d, w);
    }
    if (first_divisor) first_divisor->set(s[0]);
}

// ---------------------------------------------------------------------------------------------------------------
// Command line
// ---------------------------------------------------------------------------------------------------------------
struct Config {
    std::string init_file, out_dir, normalize;
    long long steps = -1;
    int threads = 0;
    std::vector<long long> save_steps;
    long long save_every = 0;
    unsigned long mantissa_bits = 0;
};

static std::vector<long long> parse_save_steps(const std::string& spec) {
    std::vector<long long> res;
    std::istringstream ss(spec);
    std::string item;
    while (std::getline(ss, item, ',')) {
        if (item.empty()) continue;
        const auto dots = item.find("..");
        if (dots != std::string::npos) {
            const long long a = whole_ll(item.substr(0, dots), "--save-steps"), b = whole_ll(item.substr(dots + 2), "--save-steps");
            for (long long v = a; v <= b; ++v) res.push_back(v);
        } else {
            res.push_back(whole_ll(item, "--save-steps"));
        }
    }
    std::sort(res.begin(), res.end());
    res.erase(std::unique(res.begin(), res.end()), res.end());
    return res;
}

static void usage(const char* prog) {
    std::cout << "Usage: " << prog << " (all of these are required unless marked optional)\n"
              << "  --init-file <path.tri3>     start state (TRI_BITEXACT_STATE_V1)\n"
              << "  --mantissa-bits <P>         number of mantissa bits; must be the MANTISSA_BITS of the start state\n"
              << "  --normalize <none|whole|block8|cell|triangle>\n"
              << "  --steps <n>                 number of steps from the start state\n"
              << "  --threads <T>\n"
              << "  --out-dir <path>\n"
              << "  --save-steps <list>         optional, e.g. 0..10,100,1000 (the tau to save)\n"
              << "  --save-every <K>            optional, also save every tau divisible by K\n";
}

static Config parse_args(int argc, char** argv) {
    Config c;
    for (int a = 1; a < argc; ++a) {
        const std::string arg = argv[a];
        auto need = [&]() -> std::string { if (a + 1 >= argc) throw std::runtime_error("Missing value for " + arg); return argv[++a]; };
        if (arg == "--help" || arg == "-h") { usage(argv[0]); std::exit(0); }
        else if (arg == "--init-file") c.init_file = need();
        else if (arg == "--mantissa-bits") { const long long v = whole_ll(need(), arg); if (v < 2) throw std::runtime_error("--mantissa-bits must be at least 2"); c.mantissa_bits = static_cast<unsigned long>(v); }
        else if (arg == "--normalize") c.normalize = need();
        else if (arg == "--steps") c.steps = whole_ll(need(), arg);
        else if (arg == "--threads") c.threads = static_cast<int>(whole_ll(need(), arg));
        else if (arg == "--out-dir") c.out_dir = need();
        else if (arg == "--save-steps") c.save_steps = parse_save_steps(need());
        else if (arg == "--save-every") c.save_every = whole_ll(need(), arg);
        else throw std::runtime_error("Unknown argument: " + arg);
    }
    if (c.init_file.empty()) throw std::runtime_error("--init-file is required");
    if (c.out_dir.empty()) throw std::runtime_error("--out-dir is required");
    if (c.mantissa_bits < 2) throw std::runtime_error("--mantissa-bits is required (at least 2)");
    if (c.steps < 0) throw std::runtime_error("--steps is required");
    if (c.threads <= 0) throw std::runtime_error("--threads is required");
    if (c.normalize != "none" && c.normalize != "whole" && c.normalize != "block8" && c.normalize != "cell" && c.normalize != "triangle")
        throw std::runtime_error("--normalize none|whole|block8|cell|triangle is required");
    return c;
}

static long long peak_rss_bytes() {
    struct rusage ru;
    if (getrusage(RUSAGE_SELF, &ru) != 0) return -1;
#ifdef __APPLE__
    return static_cast<long long>(ru.ru_maxrss);
#else
    return static_cast<long long>(ru.ru_maxrss) * 1024LL;
#endif
}

// ---------------------------------------------------------------------------------------------------------------
// What is written about a state in trajectory.tsv
// ---------------------------------------------------------------------------------------------------------------
struct StateInfo {
    size_t cells = 0, n_re = 0, n_im = 0;
    std::string e_max = "none", e_min = "none";
    double log2_sum_abs2 = -std::numeric_limits<double>::infinity();
};

static StateInfo measure(const Array& M, Work& w) {
    StateInfo s;
    mpz_t emax, emin;
    mpz_inits(emax, emin, nullptr);
    bool found = false;
    Num sum, a2;
    auto part = [&](const Num& x) {
        if (x.zero()) return;
        if (!found) { mpz_set(emax, x.e); mpz_set(emin, x.e); found = true; }
        else { if (mpz_cmp(x.e, emax) > 0) mpz_set(emax, x.e); if (mpz_cmp(x.e, emin) < 0) mpz_set(emin, x.e); }
    };
    for (size_t x = 0; x < M.size(); ++x) {
        const Cplx& z = M.c[x];
        if (z.zero()) continue;
        ++s.cells;
        if (!z.re.zero()) ++s.n_re;
        if (!z.im.zero()) ++s.n_im;
        part(z.re); part(z.im);
        abs2(a2, z, w);
        add_inplace(sum, a2, w);  // order (i, j, k) ascending
    }
    if (found) { s.e_max = z_str(emax, 10); s.e_min = z_str(emin, 10); }
    s.log2_sum_abs2 = log2_display(sum);
    mpz_clears(emax, emin, nullptr);
    return s;
}

int main(int argc, char** argv) {
    try {
        const Config cfg = parse_args(argc, argv);
        P = cfg.mantissa_bits;
        const auto t_start = std::chrono::steady_clock::now();

        const fs::path out_dir(cfg.out_dir), states_dir = out_dir / "states";
        fs::create_directories(states_dir);

        Array M, U;
        mpz_t E, k;
        mpz_inits(E, k, nullptr);
        long long tau_start = 0;
        load_state(cfg.init_file, M, tau_start, E);
        const int N = M.N;
        const std::string& mode = cfg.normalize;
        if (mode == "block8" && N % 8 != 0) throw std::runtime_error("block8 needs N divisible by 8");
        if (mode != "none" && mpz_sgn(E) != 0) throw std::runtime_error("the start state has E != 0; only the way none can continue it");

        auto should_save = [&](long long tau) {
            if (cfg.save_every > 0 && tau % cfg.save_every == 0) return true;
            return std::binary_search(cfg.save_steps.begin(), cfg.save_steps.end(), tau);
        };
        auto snap_path = [&](long long tau) {
            std::ostringstream o;
            o << "state_tau_" << std::setw(6) << std::setfill('0') << tau << ".tri3";
            return states_dir / o.str();
        };

        std::ofstream traj(out_dir / "trajectory.tsv");
        if (!traj) throw std::runtime_error("Cannot open trajectory.tsv");
        traj << "tau\tk\tE_number_of_bits\tcells_not_zero\treal_parts_not_zero\timaginary_parts_not_zero\tlargest_exponent\tsmallest_exponent\tlog2_sum_abs2_display\n";
        traj << std::setprecision(17);
        std::ofstream stimes(out_dir / "step_times.tsv");
        stimes << "tau\tsec_step\n";
        std::ofstream divf(out_dir / "divided.tsv"), wholef;
        divf << "tau\tnumber_of_divisors\tlog2_smallest_display\tlog2_largest_display\n" << std::setprecision(17);
        if (mode == "whole") { wholef.open(out_dir / "divided_whole.tsv"); wholef << "tau\tR_mantissa_hex\tR_exponent\tlog2_R_display\n" << std::setprecision(17); }

        Work w;
        auto write_row = [&](long long tau, const mpz_t kk) {
            const StateInfo s = measure(M, w);
            traj << tau << "\t" << z_str(kk, 10) << "\t" << (mpz_sgn(E) == 0 ? 0 : mpz_sizeinbase(E, 2)) << "\t"
                 << s.cells << "\t" << s.n_re << "\t" << s.n_im << "\t" << s.e_max << "\t" << s.e_min << "\t" << s.log2_sum_abs2 << "\n";
            traj.flush();
            return s;
        };

        mpz_set_ui(k, 0);
        write_row(tau_start, k);
        if (should_save(tau_start)) save_state(snap_path(tau_start), M, tau_start, E);

        std::string stopped = "completed";
        long long final_tau = tau_start;
        const size_t Nn = static_cast<size_t>(N);

        for (long long step = 1; step <= cfg.steps; ++step) {
            const auto ts = std::chrono::steady_clock::now();
            const long long tau = tau_start + step;
            DivSummary ds;
            mpz_set_ui(k, 0);

            if (mode == "triangle") {
                Array SA, SB, SC;
                SA.copy_from(M); SB.copy_from(M); SC.copy_from(M);
                // cell (x, y, z) of SA is A_ipq with i = x, p = y, q = z: its side is (p, q) = (y, z), sum over x
                divide_by_group(SA, Nn * Nn, [Nn](size_t, size_t y, size_t z) { return y * Nn + z; }, ds, w);
                // cell (x, y, z) of SB is B_qjr with q = x, j = y, r = z: its side is (q, r) = (x, z), sum over y
                divide_by_group(SB, Nn * Nn, [Nn](size_t x, size_t, size_t z) { return x * Nn + z; }, ds, w);
                // cell (x, y, z) of SC is C_rpk with r = x, p = y, k = z: its side is (r, p) = (x, y), sum over z
                divide_by_group(SC, Nn * Nn, [Nn](size_t x, size_t y, size_t) { return x * Nn + y; }, ds, w);
                tri3(SA, SB, SC, U, cfg.threads);
            } else {
                tri3(M, M, M, U, cfg.threads);
            }

            bool any = false;
            for (size_t x = 0; x < U.size() && !any; ++x) any = !U.c[x].zero();
            if (!any) { stopped = "all_cells_zero"; final_tau = tau; break; }

            if (mode == "none") {
                // k = largest exponent of all parts, plus P; subtracted from every exponent. E = 3 E + k.
                bool found = false;
                for (size_t x = 0; x < U.size(); ++x) {
                    for (const Num* pn : {&U.c[x].re, &U.c[x].im}) {
                        if (pn->zero()) continue;
                        if (!found || mpz_cmp(pn->e, k) > 0) { mpz_set(k, pn->e); found = true; }
                    }
                }
                mpz_add_ui(k, k, P);
                for (size_t x = 0; x < U.size(); ++x) {
                    if (!U.c[x].re.zero()) mpz_sub(U.c[x].re.e, U.c[x].re.e, k);
                    if (!U.c[x].im.zero()) mpz_sub(U.c[x].im.e, U.c[x].im.e, k);
                }
                mpz_mul_ui(E, E, 3);
                mpz_add(E, E, k);
            } else if (mode == "whole") {
                Num R;
                divide_by_group(U, 1, [](size_t, size_t, size_t) { return size_t(0); }, ds, w, &R);
                wholef << tau << "\t" << z_str(R.m, 16) << "\t" << z_str(R.e, 10) << "\t" << log2_display(R) << "\n";
                wholef.flush();
            } else if (mode == "block8") {
                const size_t Bk = Nn / 8;
                divide_by_group(U, Bk * Bk * Bk, [Bk](size_t x, size_t y, size_t z) { return ((x / 8) * Bk + y / 8) * Bk + z / 8; }, ds, w);
            } else if (mode == "cell") {
                Array D, Q;
                D.reset(N);
                for (size_t x = 0; x < M.size(); ++x) if (!M.c[x].zero()) abs2(D.c[x].re, M.c[x], w);
                tri3(D, D, D, Q, cfg.threads);
                Num rt;
                for (size_t x = 0; x < U.size(); ++x) {
                    if (U.c[x].zero()) continue;
                    if (Q.c[x].re.zero() || !Q.c[x].im.zero() || mpz_sgn(Q.c[x].re.m) < 0)
                        throw std::runtime_error("cell: the sum of the squared sizes is not a positive real number where Tri is not zero");
                    root(rt, Q.c[x].re, w);
                    ds.add(log2_display(rt));
                    div_inplace(U.c[x].re, rt, w);
                    div_inplace(U.c[x].im, rt, w);
                }
            }
            if (mode != "none") { divf << tau << "\t" << ds.n << "\t" << ds.lo << "\t" << ds.hi << "\n"; divf.flush(); }

            M.swap(U);
            write_row(tau, k);
            if (should_save(tau)) save_state(snap_path(tau), M, tau, E);
            final_tau = tau;
            stimes << tau << "\t" << std::chrono::duration<double>(std::chrono::steady_clock::now() - ts).count() << "\n";
            stimes.flush();
        }

        {
            std::ofstream ef(out_dir / "E_final.txt");
            ef << "tau=" << final_tau << "\nE=" << z_str(E, 10) << "\n";
        }
        const double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
        {
            std::ofstream mf(out_dir / "run_meta.json");
            mf << "{\n"
               << "  \"engine\": \"tri_bitexact_complex_engine_v1_0\",\n"
               << "  \"numbers\": \"m * 2^e, |m| exactly mantissa_bits bits, e unbounded integer; every operation is the exact value truncated toward zero\",\n"
               << "  \"cells\": \"complex, product without conjugate, size of a cell a^2 + b^2\",\n"
               << "  \"gmp_version\": \"" << gmp_version << "\",\n"
               << "  \"mantissa_bits\": " << P << ",\n"
               << "  \"N\": " << N << ",\n"
               << "  \"normalize\": \"" << mode << "\",\n"
               << "  \"tau_start\": " << tau_start << ",\n"
               << "  \"steps_requested\": " << cfg.steps << ",\n"
               << "  \"final_tau\": " << final_tau << ",\n"
               << "  \"stopped_reason\": \"" << stopped << "\",\n"
               << "  \"threads\": " << cfg.threads << ",\n"
               << "  \"peak_rss_bytes\": " << peak_rss_bytes() << ",\n"
               << "  \"elapsed_sec\": " << std::fixed << std::setprecision(6) << elapsed << "\n"
               << "}\n";
        }
        mpz_clears(E, k, nullptr);
        std::cout << "Done [bitexact_v1_0]: N=" << N << " mantissa_bits=" << P << " normalize=" << mode
                  << " final_tau=" << final_tau << " status=" << stopped
                  << " elapsed=" << std::fixed << std::setprecision(3) << elapsed << "s\n";
        return 0;
    } catch (const std::exception& ex) {
        std::cerr << "Error: " << ex.what() << "\n";
        return 1;
    }
}
