// tri_bigexp_mp_engine.cpp
// Unlimited-Exponent Arbitrary-Precision Tri Engine (bigexp_v0_1)
// - Each tensor entry is BigExpFloat: x = m * 2^e
//     m: GMP mpf_t normalized to 0.5 <= |m| < 1 (arbitrary --prec bits)
//     e: GMP mpz_t (arbitrary-precision integer exponent; NO 64-bit limit)
// - Completely independent from tri_unified_mp_engine.cpp
// - Handles double-exponential decay (2^(-2^tau)) for 1000+ steps without overflow/underflow
// - Deterministic multi-threading via std::thread (bit-identical regardless of thread count)

#include <gmp.h>

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <utility>
#include <vector>

namespace fs = std::filesystem;

// -----------------------------------------------------------------------------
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

// -----------------------------------------------------------------------------
// Flat N^3 Tensor of BigExpFloat
// -----------------------------------------------------------------------------
struct BigExpTensor {
    int N = 0;
    size_t total = 0;
    BigExpFloat* data = nullptr;

    BigExpTensor() = default;
    explicit BigExpTensor(int n) { allocate(n); }
    ~BigExpTensor() { clear_mem(); }

    BigExpTensor(const BigExpTensor&) = delete;
    BigExpTensor& operator=(const BigExpTensor&) = delete;

    void clear_mem() {
        delete[] data;
        data = nullptr;
        N = 0;
        total = 0;
    }

    void allocate(int n) {
        clear_mem();
        N = n;
        total = static_cast<size_t>(n) * static_cast<size_t>(n) * static_cast<size_t>(n);
        data = new BigExpFloat[total];
    }

    void set_zero() {
        for (size_t i = 0; i < total; ++i) data[i].set_zero();
    }

    inline size_t idx(int i, int j, int k) const {
        return (static_cast<size_t>(i) * N + static_cast<size_t>(j)) * N + static_cast<size_t>(k);
    }

    inline BigExpFloat& at(int i, int j, int k) { return data[idx(i, j, k)]; }
    inline const BigExpFloat& at(int i, int j, int k) const { return data[idx(i, j, k)]; }

    void swap_with(BigExpTensor& other) {
        std::swap(N, other.N);
        std::swap(total, other.total);
        std::swap(data, other.data);
    }
};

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

static void init_builtin_tensor(const std::string& name, BigExpTensor& M) {
    std::vector<int> flat;
    int N = 0;
    if (name == "C2") { N = 2; flat = make_cd_table_flat(2); }
    else if (name == "H4") { N = 4; flat = make_cd_table_flat(4); }
    else if (name == "O8") { N = 8; flat = make_cd_table_flat(8); }
    else if (name == "S16") { N = 16; flat = make_cd_table_flat(16); }
    else if (name == "H4xO8") { N = 32; flat = kron_tables(make_cd_table_flat(4), 4, make_cd_table_flat(8), 8); }
    else if (name == "O8xO8") { N = 64; auto o8 = make_cd_table_flat(8); flat = kron_tables(o8, 8, o8, 8); }
    else throw std::runtime_error("Unknown builtin init: " + name);

    M.allocate(N);
    for (size_t idx = 0; idx < flat.size(); ++idx) {
        if (flat[idx] != 0) M.data[idx].set_si(flat[idx]);
    }
}

// -----------------------------------------------------------------------------
// .tri2 State Archive I/O (TRI_BIGEXP_STATE_V1)
// -----------------------------------------------------------------------------
static void save_bigexp_state(const fs::path& path, const BigExpTensor& M,
                              unsigned long prec_bits, long long tau, const mpz_t E) {
    std::ofstream ofs(path);
    if (!ofs) throw std::runtime_error("Cannot open for write: " + path.string());

    size_t nz = 0;
    for (size_t idx = 0; idx < M.total; ++idx) {
        if (!M.data[idx].is_zero) ++nz;
    }

    ofs << "# TRI_BIGEXP_STATE_V1\n";
    ofs << "N " << M.N << "\n";
    ofs << "PREC_BITS " << prec_bits << "\n";
    ofs << "TAU " << tau << "\n";
    ofs << "E_DEC " << mpz_to_dec(E) << "\n";
    ofs << "NZ " << nz << "\n";
    ofs << "FORMAT BIGEXP_HEX\n";

    const int N = M.N;
    for (int i = 0; i < N; ++i) {
        for (int j = 0; j < N; ++j) {
            for (int k = 0; k < N; ++k) {
                const BigExpFloat& v = M.at(i, j, k);
                if (!v.is_zero) {
                    ofs << i << ' ' << j << ' ' << k << ' '
                        << mpf_to_hex_token(v.m) << ' ' << mpz_to_dec(v.e) << '\n';
                }
            }
        }
    }
}

static void load_bigexp_state(const fs::path& path, BigExpTensor& M, mpz_t E_out, long long& tau_out) {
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
            M.allocate(N);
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
            if (m_tok == "0") {
                M.at(i, j, k).set_zero();
            } else {
                if (mpf_set_str(M.at(i, j, k).m, m_tok.c_str(), 16) != 0 ||
                    mpz_set_str(M.at(i, j, k).e, e_tok.c_str(), 10) != 0) {
                    mpf_clear(tmp);
                    throw std::runtime_error("Invalid BIGEXP_HEX token in " + path.string());
                }
                M.at(i, j, k).is_zero = false;
                M.at(i, j, k).normalize();
            }
        } else if (fmt == "DEC") {
            std::string val_tok;
            iss >> val_tok;
            mpf_set_from_dec_or_rat(tmp, val_tok);
            M.at(i, j, k).set_from_mpf(tmp);
        } else {
            mpf_clear(tmp);
            throw std::runtime_error("Unsupported FORMAT: " + fmt);
        }
    }
    mpf_clear(tmp);
}

// -----------------------------------------------------------------------------
// Deterministic Sparse-Aware Two-Stage Tri(M) on BigExpTensor
// -----------------------------------------------------------------------------
struct EntryP { int p; size_t flat_idx; };
struct EntryRK { int r; int k; size_t flat_idx; };
struct EntryJ { int j; size_t flat_idx; };

static void compute_tri(const BigExpTensor& M, BigExpTensor& P,
                        unsigned long guard_bits, int num_threads) {
    const int N = M.N;
    P.set_zero();

    std::vector<std::vector<EntryP>> ipq_by_iq(static_cast<size_t>(N) * N);
    std::vector<std::vector<EntryRK>> rpk_by_p(N);
    std::vector<std::vector<EntryJ>> qjr_by_qr(static_cast<size_t>(N) * N);
    std::vector<uint8_t> has_qr(static_cast<size_t>(N) * N, 0);
    std::vector<uint8_t> has_q(N, 0);

    for (int a = 0; a < N; ++a) {
        for (int b = 0; b < N; ++b) {
            for (int c = 0; c < N; ++c) {
                size_t fidx = M.idx(a, b, c);
                if (M.data[fidx].is_zero) continue;
                ipq_by_iq[static_cast<size_t>(a) * N + c].push_back({b, fidx});
                rpk_by_p[b].push_back({a, c, fidx});
                size_t qr = static_cast<size_t>(a) * N + c;
                qjr_by_qr[qr].push_back({b, fidx});
                has_qr[qr] = 1;
                has_q[a] = 1;
            }
        }
    }

    int T = std::max(1, std::min(num_threads, N));
    std::atomic<int> next_i(0);

    auto worker = [&]() {
        const size_t N2 = static_cast<size_t>(N) * N;
        BigExpFloat* acc = new BigExpFloat[N2];
        std::vector<uint8_t> touched_flag(N2, 0);
        std::vector<size_t> touched_list;
        touched_list.reserve(N2);

        BigExpFloat prod;
        mpf_t tmp_m;
        mpz_t tmp_diff;
        mpf_init(tmp_m);
        mpz_init(tmp_diff);

        while (true) {
            int i = next_i.fetch_add(1, std::memory_order_relaxed);
            if (i >= N) break;

            for (int q = 0; q < N; ++q) {
                if (!has_q[q]) continue;
                const auto& plist = ipq_by_iq[static_cast<size_t>(i) * N + q];
                if (plist.empty()) continue;

                for (size_t rk : touched_list) {
                    acc[rk].set_zero();
                    touched_flag[rk] = 0;
                }
                touched_list.clear();

                const size_t q_off = static_cast<size_t>(q) * N;
                for (const auto& ep : plist) {
                    const BigExpFloat& a = M.data[ep.flat_idx];
                    const auto& rklist = rpk_by_p[ep.p];
                    for (const auto& erk : rklist) {
                        if (!has_qr[q_off + erk.r]) continue;
                        size_t rk = static_cast<size_t>(erk.r) * N + erk.k;
                        bef_mul(prod, a, M.data[erk.flat_idx]);
                        if (!touched_flag[rk]) {
                            touched_flag[rk] = 1;
                            touched_list.push_back(rk);
                            acc[rk].set_from(prod);
                        } else {
                            bef_add_inplace(acc[rk], prod, guard_bits, tmp_m, tmp_diff);
                        }
                    }
                }

                if (touched_list.empty()) continue;
                std::sort(touched_list.begin(), touched_list.end());

                for (size_t rk : touched_list) {
                    if (acc[rk].is_zero) continue;
                    int r = static_cast<int>(rk / N);
                    int k = static_cast<int>(rk % N);
                    const auto& jlist = qjr_by_qr[q_off + r];
                    for (const auto& ej : jlist) {
                        bef_mul(prod, acc[rk], M.data[ej.flat_idx]);
                        bef_add_inplace(P.at(i, ej.j, k), prod, guard_bits, tmp_m, tmp_diff);
                    }
                }
            }
        }

        mpf_clear(tmp_m);
        mpz_clear(tmp_diff);
        delete[] acc;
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

// -----------------------------------------------------------------------------
// Scaling & Telemetry (overflow-safe for arbitrary mpz_t exponents)
// -----------------------------------------------------------------------------
static bool find_max_exp(const BigExpTensor& X, mpz_t k_out, size_t& nz_out) {
    bool found = false;
    size_t nz = 0;
    for (size_t i = 0; i < X.total; ++i) {
        if (X.data[i].is_zero) continue;
        ++nz;
        if (!found || mpz_cmp(X.data[i].e, k_out) > 0) {
            mpz_set(k_out, X.data[i].e);
            found = true;
        }
    }
    nz_out = nz;
    return found;
}

static void scale_pow2_inplace(BigExpTensor& X, const mpz_t k) {
    if (mpz_sgn(k) == 0) return;
    for (size_t i = 0; i < X.total; ++i) {
        if (!X.data[i].is_zero) {
            mpz_sub(X.data[i].e, X.data[i].e, k);
        }
    }
}

struct BigExpStats {
    size_t nz = 0;
    size_t max_e_bitlen = 0;
    int min_e_sign = 0;
    size_t min_e_bitlen = 0;
    double min_e_log10_abs = -std::numeric_limits<double>::infinity();
    double norm_log2 = -std::numeric_limits<double>::infinity();
};

static BigExpStats measure_tensor(const BigExpTensor& X, unsigned long guard_bits) {
    BigExpStats st;
    mpz_t e_max, e_min, diff;
    mpz_init(e_max);
    mpz_init(e_min);
    mpz_init(diff);

    bool found = false;
    for (size_t i = 0; i < X.total; ++i) {
        if (X.data[i].is_zero) continue;
        ++st.nz;
        if (!found) {
            mpz_set(e_max, X.data[i].e);
            mpz_set(e_min, X.data[i].e);
            found = true;
        } else {
            if (mpz_cmp(X.data[i].e, e_max) > 0) mpz_set(e_max, X.data[i].e);
            if (mpz_cmp(X.data[i].e, e_min) < 0) mpz_set(e_min, X.data[i].e);
        }
    }

    if (found) {
        st.max_e_bitlen = (mpz_sgn(e_max) == 0) ? 0 : mpz_sizeinbase(e_max, 2);
        st.min_e_sign = mpz_sgn(e_min);
        st.min_e_bitlen = (st.min_e_sign == 0) ? 0 : mpz_sizeinbase(e_min, 2);
        st.min_e_log10_abs = mpz_log10_abs(e_min);

        // Norm relative to e_max: sum_i (m_i * 2^(e_i - e_max))^2
        mpf_t sum_sq, scaled, sq;
        mpf_init_set_ui(sum_sq, 0);
        mpf_init(scaled);
        mpf_init(sq);
        unsigned long sq_guard = (guard_bits / 2) + 64;
        for (size_t i = 0; i < X.total; ++i) {
            if (X.data[i].is_zero) continue;
            mpz_sub(diff, e_max, X.data[i].e);
            if (mpz_cmp_ui(diff, sq_guard) > 0) continue;
            unsigned long sh = mpz_get_ui(diff);
            if (sh == 0) mpf_set(scaled, X.data[i].m);
            else mpf_div_2exp(scaled, X.data[i].m, sh);
            mpf_mul(sq, scaled, scaled);
            mpf_add(sum_sq, sum_sq, sq);
        }
        if (mpf_sgn(sum_sq) > 0) {
            long es = 0;
            double ms = mpf_get_d_2exp(&es, sum_sq);
            double log2_sum_sq = static_cast<double>(es) + std::log2(ms);
            // e_max is typically 0 after scale_pow2_inplace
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

static int inner_product_sign(const BigExpTensor& A, const BigExpTensor& B, unsigned long guard_bits) {
    BigExpFloat acc, prod;
    mpf_t tmp_m;
    mpz_t tmp_diff;
    mpf_init(tmp_m);
    mpz_init(tmp_diff);
    for (size_t i = 0; i < A.total; ++i) {
        if (A.data[i].is_zero || B.data[i].is_zero) continue;
        bef_mul(prod, A.data[i], B.data[i]);
        bef_add_inplace(acc, prod, guard_bits, tmp_m, tmp_diff);
    }
    int s = acc.is_zero ? 1 : ((mpf_sgn(acc.m) < 0) ? -1 : 1);
    mpf_clear(tmp_m);
    mpz_clear(tmp_diff);
    return s;
}

static void antisymmetrize_tensor(const BigExpTensor& src, BigExpTensor& dst, unsigned long guard_bits) {
    const int N = src.N;
    dst.set_zero();
    BigExpFloat acc, neg_v, sixth_inv;
    mpf_t tmp_m, one, six;
    mpz_t tmp_diff;
    mpf_init(tmp_m);
    mpf_init_set_ui(one, 1);
    mpf_init_set_ui(six, 6);
    mpf_div(tmp_m, one, six);
    sixth_inv.set_from_mpf(tmp_m);
    mpz_init(tmp_diff);

    for (int i = 0; i < N; ++i) {
        for (int j = 0; j < N; ++j) {
            for (int k = 0; k < N; ++k) {
                if (i == j || j == k || i == k) continue;
                acc.set_from(src.at(i, j, k));
                bef_add_inplace(acc, src.at(j, k, i), guard_bits, tmp_m, tmp_diff);
                bef_add_inplace(acc, src.at(k, i, j), guard_bits, tmp_m, tmp_diff);
                neg_v.set_from(src.at(i, k, j)); neg_v.neg_inplace();
                bef_add_inplace(acc, neg_v, guard_bits, tmp_m, tmp_diff);
                neg_v.set_from(src.at(j, i, k)); neg_v.neg_inplace();
                bef_add_inplace(acc, neg_v, guard_bits, tmp_m, tmp_diff);
                neg_v.set_from(src.at(k, j, i)); neg_v.neg_inplace();
                bef_add_inplace(acc, neg_v, guard_bits, tmp_m, tmp_diff);
                bef_mul(dst.at(i, j, k), acc, sixth_inv);
            }
        }
    }
    mpf_clear(tmp_m);
    mpf_clear(one);
    mpf_clear(six);
    mpz_clear(tmp_diff);
}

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
        << "  --kappa <val>                       Mixing parameter in (0,1] (default: 1 = pure Tri)\n"
        << "  --sign-align                        Align sign of P_sc with M when kappa < 1\n"
        << "  --antisym                           Project Q onto Lambda^3 each step (default: off)\n"
        << "  --threads <T>                       Worker threads (default: auto hardware cores)\n"
        << "  --save-steps <list>                 Steps to save .tri2 snapshots (e.g. 0..10,100,1000)\n"
        << "  --save-every <K>                    Also save snapshot every K steps\n"
        << "  --out-dir <path>                    Output directory (required)\n";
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
        else if (arg == "--seed-imag") { cfg.seeds.push_back(parse_seed(need(arg), true)); cfg.complex_mode = true; }
        else if (arg == "--complex") cfg.complex_mode = true;
        else if (arg == "--prec") cfg.prec_bits = std::stoul(need(arg));
        else if (arg == "--steps") cfg.steps = std::stoll(need(arg));
        else if (arg == "--kappa") cfg.kappa_str = need(arg);
        else if (arg == "--sign-align") cfg.sign_align = true;
        else if (arg == "--antisym") cfg.antisym = true;
        else if (arg == "--threads") cfg.threads = std::stoi(need(arg));
        else if (arg == "--save-steps") cfg.save_steps = parse_save_steps(need(arg));
        else if (arg == "--save-every") cfg.save_every = std::stoll(need(arg));
        else if (arg == "--out-dir") cfg.out_dir = need(arg);
        else throw std::runtime_error("Unknown argument: " + arg);
    }
    if (cfg.out_dir.empty()) throw std::runtime_error("--out-dir is required");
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

struct BigExpComplexTensor {
    int N = 0;
    size_t total = 0;
    BigExpComplex* data = nullptr;

    BigExpComplexTensor() = default;
    explicit BigExpComplexTensor(int n) { allocate(n); }
    ~BigExpComplexTensor() { clear_mem(); }
    BigExpComplexTensor(const BigExpComplexTensor&) = delete;
    BigExpComplexTensor& operator=(const BigExpComplexTensor&) = delete;

    void clear_mem() { delete[] data; data = nullptr; N = 0; total = 0; }
    void allocate(int n) {
        clear_mem();
        N = n;
        total = static_cast<size_t>(n) * n * n;
        data = new BigExpComplex[total];
    }
    void set_zero() { for (size_t i = 0; i < total; ++i) data[i].set_zero(); }
    inline size_t idx(int i, int j, int k) const { return (static_cast<size_t>(i) * N + j) * N + k; }
    inline BigExpComplex& at(int i, int j, int k) { return data[idx(i, j, k)]; }
    inline const BigExpComplex& at(int i, int j, int k) const { return data[idx(i, j, k)]; }
    void swap_with(BigExpComplexTensor& o) { std::swap(N, o.N); std::swap(total, o.total); std::swap(data, o.data); }
};

static void compute_tri_complex(const BigExpComplexTensor& M, BigExpComplexTensor& P,
                                unsigned long guard_bits, int num_threads) {
    const int N = M.N;
    P.set_zero();
    std::vector<std::vector<EntryP>> ipq_by_iq(static_cast<size_t>(N) * N);
    std::vector<std::vector<EntryRK>> rpk_by_p(N);
    std::vector<std::vector<EntryJ>> qjr_by_qr(static_cast<size_t>(N) * N);
    std::vector<uint8_t> has_qr(static_cast<size_t>(N) * N, 0);
    std::vector<uint8_t> has_q(N, 0);

    for (int a = 0; a < N; ++a)
        for (int b = 0; b < N; ++b)
            for (int c = 0; c < N; ++c) {
                size_t fidx = M.idx(a, b, c);
                if (M.data[fidx].is_zero()) continue;
                ipq_by_iq[static_cast<size_t>(a) * N + c].push_back({b, fidx});
                rpk_by_p[b].push_back({a, c, fidx});
                size_t qr = static_cast<size_t>(a) * N + c;
                qjr_by_qr[qr].push_back({b, fidx});
                has_qr[qr] = 1;
                has_q[a] = 1;
            }

    int T = std::max(1, std::min(num_threads, N));
    std::atomic<int> next_i(0);

    auto worker = [&]() {
        const size_t N2 = static_cast<size_t>(N) * N;
        BigExpComplex* acc = new BigExpComplex[N2];
        std::vector<uint8_t> touched_flag(N2, 0);
        std::vector<size_t> touched_list;
        touched_list.reserve(N2);

        BigExpComplex prod;
        BigExpFloat t1, t2;
        mpf_t tmp_m;
        mpz_t tmp_diff;
        mpf_init(tmp_m);
        mpz_init(tmp_diff);

        while (true) {
            int i = next_i.fetch_add(1, std::memory_order_relaxed);
            if (i >= N) break;

            for (int q = 0; q < N; ++q) {
                if (!has_q[q]) continue;
                const auto& plist = ipq_by_iq[static_cast<size_t>(i) * N + q];
                if (plist.empty()) continue;

                for (size_t rk : touched_list) {
                    acc[rk].set_zero();
                    touched_flag[rk] = 0;
                }
                touched_list.clear();

                const size_t q_off = static_cast<size_t>(q) * N;
                for (const auto& ep : plist) {
                    const BigExpComplex& a = M.data[ep.flat_idx];
                    const auto& rklist = rpk_by_p[ep.p];
                    for (const auto& erk : rklist) {
                        if (!has_qr[q_off + erk.r]) continue;
                        size_t rk = static_cast<size_t>(erk.r) * N + erk.k;
                        bec_mul(prod, a, M.data[erk.flat_idx], guard_bits, t1, t2, tmp_m, tmp_diff);
                        if (!touched_flag[rk]) {
                            touched_flag[rk] = 1;
                            touched_list.push_back(rk);
                            acc[rk].set_from(prod);
                        } else {
                            bec_add_inplace(acc[rk], prod, guard_bits, tmp_m, tmp_diff);
                        }
                    }
                }
                if (touched_list.empty()) continue;
                std::sort(touched_list.begin(), touched_list.end());

                for (size_t rk : touched_list) {
                    if (acc[rk].is_zero()) continue;
                    int r = static_cast<int>(rk / N);
                    int k = static_cast<int>(rk % N);
                    const auto& jlist = qjr_by_qr[q_off + r];
                    for (const auto& ej : jlist) {
                        bec_mul(prod, acc[rk], M.data[ej.flat_idx], guard_bits, t1, t2, tmp_m, tmp_diff);
                        bec_add_inplace(P.at(i, ej.j, k), prod, guard_bits, tmp_m, tmp_diff);
                    }
                }
            }
        }
        mpf_clear(tmp_m);
        mpz_clear(tmp_diff);
        delete[] acc;
    };

    if (T == 1) worker();
    else {
        std::vector<std::thread> ths;
        for (int t = 0; t < T; ++t) ths.emplace_back(worker);
        for (auto& th : ths) th.join();
    }
}

static bool find_max_exp_complex(const BigExpComplexTensor& X, mpz_t k_out, size_t& nz_out) {
    bool found = false;
    size_t nz = 0;
    for (size_t i = 0; i < X.total; ++i) {
        if (X.data[i].is_zero()) continue;
        ++nz;
        if (!X.data[i].re.is_zero) {
            if (!found || mpz_cmp(X.data[i].re.e, k_out) > 0) { mpz_set(k_out, X.data[i].re.e); found = true; }
        }
        if (!X.data[i].im.is_zero) {
            if (!found || mpz_cmp(X.data[i].im.e, k_out) > 0) { mpz_set(k_out, X.data[i].im.e); found = true; }
        }
    }
    nz_out = nz;
    return found;
}

static void scale_pow2_complex_inplace(BigExpComplexTensor& X, const mpz_t k) {
    if (mpz_sgn(k) == 0) return;
    for (size_t i = 0; i < X.total; ++i) {
        if (!X.data[i].re.is_zero) mpz_sub(X.data[i].re.e, X.data[i].re.e, k);
        if (!X.data[i].im.is_zero) mpz_sub(X.data[i].im.e, X.data[i].im.e, k);
    }
}

static void save_bigexp_complex_state(const fs::path& path, const BigExpComplexTensor& M,
                                      unsigned long prec_bits, long long tau, const mpz_t E) {
    std::ofstream ofs(path);
    if (!ofs) throw std::runtime_error("Cannot open for write: " + path.string());
    size_t nz = 0;
    for (size_t idx = 0; idx < M.total; ++idx) if (!M.data[idx].is_zero()) ++nz;
    ofs << "# TRI_BIGEXP_STATE_V1\n";
    ofs << "N " << M.N << "\n";
    ofs << "PREC_BITS " << prec_bits << "\n";
    ofs << "TAU " << tau << "\n";
    ofs << "E_DEC " << mpz_to_dec(E) << "\n";
    ofs << "NZ " << nz << "\n";
    ofs << "FORMAT BIGEXP_COMPLEX_HEX\n";
    const int N = M.N;
    for (int i = 0; i < N; ++i)
        for (int j = 0; j < N; ++j)
            for (int k = 0; k < N; ++k) {
                const auto& v = M.at(i, j, k);
                if (!v.is_zero()) {
                    ofs << i << ' ' << j << ' ' << k << ' '
                        << (v.re.is_zero ? "0" : mpf_to_hex_token(v.re.m)) << ' '
                        << (v.re.is_zero ? "0" : mpz_to_dec(v.re.e)) << ' '
                        << (v.im.is_zero ? "0" : mpf_to_hex_token(v.im.m)) << ' '
                        << (v.im.is_zero ? "0" : mpz_to_dec(v.im.e)) << '\n';
                }
            }
}

static BigExpStats measure_complex_tensor(const BigExpComplexTensor& X, unsigned long guard_bits) {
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
    for (size_t i = 0; i < X.total; ++i) {
        if (X.data[i].is_zero()) continue;
        ++st.nz;
        consider(X.data[i].re);
        consider(X.data[i].im);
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
        for (size_t i = 0; i < X.total; ++i) {
            if (X.data[i].is_zero()) continue;
            add_sq(X.data[i].re);
            add_sq(X.data[i].im);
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

static int run_complex_mode(const Config& cfg, unsigned long actual_prec, unsigned long guard_bits) {
    auto t_start = std::chrono::steady_clock::now();
    fs::path out_dir(cfg.out_dir);
    fs::path states_dir = out_dir / "states";
    fs::create_directories(states_dir);

    BigExpTensor Mr;
    mpz_t E;
    mpz_init_set_ui(E, 0);
    long long tau_start = 0;
    if (!cfg.init_file.empty()) load_bigexp_state(cfg.init_file, Mr, E, tau_start);
    else init_builtin_tensor(cfg.init_builtin, Mr);

    BigExpComplexTensor M(Mr.N);
    for (size_t idx = 0; idx < Mr.total; ++idx) {
        if (!Mr.data[idx].is_zero) M.data[idx].re.set_from(Mr.data[idx]);
    }
    Mr.clear_mem();

    {
        mpf_t seed_mpf, tmp_m;
        mpz_t tmp_diff;
        mpf_init(seed_mpf); mpf_init(tmp_m); mpz_init(tmp_diff);
        BigExpFloat seed_bef;
        for (const auto& sd : cfg.seeds) {
            if (sd.i < 0 || sd.i >= M.N || sd.j < 0 || sd.j >= M.N || sd.k < 0 || sd.k >= M.N)
                throw std::runtime_error("Seed index out of range");
            mpf_set_from_dec_or_rat(seed_mpf, sd.val_str);
            seed_bef.set_from_mpf(seed_mpf);
            if (sd.is_imag) bef_add_inplace(M.at(sd.i, sd.j, sd.k).im, seed_bef, guard_bits, tmp_m, tmp_diff);
            else bef_add_inplace(M.at(sd.i, sd.j, sd.k).re, seed_bef, guard_bits, tmp_m, tmp_diff);
        }
        mpf_clear(seed_mpf); mpf_clear(tmp_m); mpz_clear(tmp_diff);
    }

    BigExpComplexTensor P(M.N);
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

    BigExpStats st0 = measure_complex_tensor(M, guard_bits);
    write_row(tau_start, zero_z, st0);
    if (should_save(tau_start)) save_bigexp_complex_state(snap_path(tau_start), M, actual_prec, tau_start, E);

    std::string stopped_reason = "completed";
    long long final_tau = tau_start;
    for (long long step = 1; step <= cfg.steps; ++step) {
        long long tau = tau_start + step;
        compute_tri_complex(M, P, guard_bits, cfg.threads);
        size_t nz_p = 0;
        if (!find_max_exp_complex(P, k_tri, nz_p)) {
            stopped_reason = "all_zero_tri";
            final_tau = tau;
            break;
        }
        scale_pow2_complex_inplace(P, k_tri);
        M.swap_with(P);
        mpz_mul_ui(E, E, 3);
        mpz_add(E, E, k_tri);

        BigExpStats st = measure_complex_tensor(M, guard_bits);
        write_row(tau, k_tri, st);
        if (should_save(tau)) save_bigexp_complex_state(snap_path(tau), M, actual_prec, tau, E);
        final_tau = tau;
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
        mf << "{\n  \"engine\": \"tri_bigexp_mp_engine_v0_1_complex\",\n"
           << "  \"gmp_version\": \"" << gmp_version << "\",\n"
           << "  \"complex_mode\": true,\n  \"N\": " << M.N << ",\n"
           << "  \"prec_bits_actual\": " << actual_prec << ",\n"
           << "  \"final_tau\": " << final_tau << ",\n"
           << "  \"stopped_reason\": \"" << stopped_reason << "\",\n"
           << "  \"elapsed_sec\": " << std::fixed << std::setprecision(6) << elapsed << "\n}\n";
    }
    mpz_clear(E);
    std::cout << "Done [bigexp-complex]: N=" << M.N << " prec=" << actual_prec
              << " final_tau=" << final_tau << " status=" << stopped_reason
              << " elapsed=" << std::fixed << std::setprecision(3) << elapsed << "s\n";
    return 0;
}

int main(int argc, char** argv) {
    try {
        Config cfg = parse_args(argc, argv);

        mpf_set_default_prec(cfg.prec_bits);
        unsigned long actual_prec = mpf_get_default_prec();
        unsigned long guard_bits = actual_prec + 128;

        if (cfg.complex_mode) {
            return run_complex_mode(cfg, actual_prec, guard_bits);
        }

        auto t_start = std::chrono::steady_clock::now();

        fs::path out_dir(cfg.out_dir);
        fs::path states_dir = out_dir / "states";
        fs::create_directories(states_dir);

        BigExpTensor M;
        mpz_t E;
        mpz_init_set_ui(E, 0);
        long long tau_start = 0;

        if (!cfg.init_file.empty()) {
            load_bigexp_state(cfg.init_file, M, E, tau_start);
        } else {
            init_builtin_tensor(cfg.init_builtin, M);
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
                if (sd.i < 0 || sd.i >= M.N || sd.j < 0 || sd.j >= M.N || sd.k < 0 || sd.k >= M.N) {
                    throw std::runtime_error("Seed index out of range");
                }
                mpf_set_from_dec_or_rat(seed_mpf, sd.val_str);
                seed_bef.set_from_mpf(seed_mpf);
                bef_add_inplace(M.at(sd.i, sd.j, sd.k), seed_bef, guard_bits, tmp_m, tmp_diff);
            }
            mpf_clear(seed_mpf);
            mpf_clear(tmp_m);
            mpz_clear(tmp_diff);
        }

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

        BigExpTensor P(M.N);
        BigExpTensor Q(M.N);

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

        BigExpStats st0 = measure_tensor(M, guard_bits);
        write_traj_row(tau_start, zero_z, zero_z, st0);
        if (should_save(tau_start)) {
            save_bigexp_state(snap_path(tau_start), M, actual_prec, tau_start, E);
        }

        std::string stopped_reason = "completed";
        long long final_tau = tau_start;

        BigExpFloat t1, t2;
        mpf_t tmp_m;
        mpz_t tmp_diff;
        mpf_init(tmp_m);
        mpz_init(tmp_diff);

        for (long long step = 1; step <= cfg.steps; ++step) {
            long long tau = tau_start + step;
            compute_tri(M, P, guard_bits, cfg.threads);

            size_t nz_p = 0;
            if (!find_max_exp(P, k_tri, nz_p)) {
                stopped_reason = "all_zero_tri";
                final_tau = tau;
                break;
            }
            scale_pow2_inplace(P, k_tri);

            mpz_set_ui(k_mix, 0);
            if (is_pure_tri) {
                M.swap_with(P);
                mpz_mul_ui(E, E, 3);
                mpz_add(E, E, k_tri);
            } else {
                int sgn = cfg.sign_align ? inner_product_sign(M, P, guard_bits) : 1;
                for (size_t idx = 0; idx < M.total; ++idx) {
                    bef_mul(t1, omk_bef, M.data[idx]);
                    bef_mul(t2, kappa_bef, P.data[idx]);
                    if (sgn < 0) t2.neg_inplace();
                    Q.data[idx].set_from(t1);
                    bef_add_inplace(Q.data[idx], t2, guard_bits, tmp_m, tmp_diff);
                }
                if (cfg.antisym) {
                    antisymmetrize_tensor(Q, P, guard_bits);
                    Q.swap_with(P);
                }
                size_t nz_q = 0;
                if (!find_max_exp(Q, k_mix, nz_q)) {
                    stopped_reason = "all_zero_mix";
                    final_tau = tau;
                    break;
                }
                scale_pow2_inplace(Q, k_mix);
                M.swap_with(Q);
                mpz_add(E, E, k_mix);
            }

            BigExpStats st = measure_tensor(M, guard_bits);
            write_traj_row(tau, k_tri, k_mix, st);

            if (should_save(tau)) {
                save_bigexp_state(snap_path(tau), M, actual_prec, tau, E);
            }
            final_tau = tau;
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
            mf << "  \"engine\": \"tri_bigexp_mp_engine_v0_1\",\n";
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
            mf << "  \"elapsed_sec\": " << std::fixed << std::setprecision(6) << elapsed << "\n";
            mf << "}\n";
        }

        mpz_clear(E);
        std::cout << "Done [bigexp]: N=" << M.N << " prec=" << actual_prec
                  << " final_tau=" << final_tau << " status=" << stopped_reason
                  << " elapsed=" << std::fixed << std::setprecision(3) << elapsed << "s\n";
        return 0;
    } catch (const std::exception& ex) {
        std::cerr << "Error: " << ex.what() << "\n";
        return 1;
    }
}
