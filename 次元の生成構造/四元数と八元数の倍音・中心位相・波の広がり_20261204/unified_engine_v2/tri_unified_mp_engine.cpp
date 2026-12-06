// tri_unified_mp_engine.cpp
// Unified Arbitrary-Precision Tri Engine (v2.0 / v0.1 draft)
// - Arbitrary tensor size N >= 1
// - GMP arbitrary-precision floating-point (mpf_t) + arbitrary-precision int exponent E (mpz_t)
// - Power-of-two scaling (no per-step norm division)
// - Pure Tri (kappa = 1) and kappa linear mixing (0 < kappa < 1, pow2 scaling)
// - Deterministic multi-threading via std::thread (bit-identical regardless of thread count)
// - Lossless HEX .tri state archive & full-step trajectory.tsv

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
// RAII wrapper for a flat N^3 array of mpf_t
// -----------------------------------------------------------------------------
struct MpfTensor {
    int N = 0;
    size_t total = 0;
    mpf_t* data = nullptr;

    MpfTensor() = default;
    explicit MpfTensor(int n) { allocate(n); }

    ~MpfTensor() { clear_mem(); }

    MpfTensor(const MpfTensor&) = delete;
    MpfTensor& operator=(const MpfTensor&) = delete;

    void clear_mem() {
        if (data != nullptr) {
            for (size_t i = 0; i < total; ++i) {
                mpf_clear(data[i]);
            }
            delete[] data;
            data = nullptr;
        }
        N = 0;
        total = 0;
    }

    void allocate(int n) {
        clear_mem();
        N = n;
        total = static_cast<size_t>(n) * static_cast<size_t>(n) * static_cast<size_t>(n);
        data = new mpf_t[total];
        for (size_t i = 0; i < total; ++i) {
            mpf_init_set_ui(data[i], 0);
        }
    }

    void set_zero() {
        for (size_t i = 0; i < total; ++i) {
            mpf_set_ui(data[i], 0);
        }
    }

    inline size_t idx(int i, int j, int k) const {
        return (static_cast<size_t>(i) * N + static_cast<size_t>(j)) * N + static_cast<size_t>(k);
    }

    inline mpf_t& at(int i, int j, int k) { return data[idx(i, j, k)]; }
    inline const mpf_t& at(int i, int j, int k) const { return data[idx(i, j, k)]; }

    void swap_with(MpfTensor& other) {
        std::swap(N, other.N);
        std::swap(total, other.total);
        std::swap(data, other.data);
    }
};

// -----------------------------------------------------------------------------
// Parsing helpers (decimal or exact rational "num/den")
// -----------------------------------------------------------------------------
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

static void mpf_from_hex_token(mpf_t out, const std::string& tok) {
    if (tok == "0") {
        mpf_set_ui(out, 0);
        return;
    }
    if (mpf_set_str(out, tok.c_str(), 16) != 0) {
        throw std::runtime_error("Invalid HEX mpf token: " + tok);
    }
}

// -----------------------------------------------------------------------------
// Cayley-Dickson multiplication table (matches bm_product_algebra_tables_v0.py)
// (a, b)(c, d) = (ac - conj(d)*b, d*a + b*conj(c))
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

static void init_builtin_tensor(const std::string& name, MpfTensor& M) {
    std::vector<int> flat;
    int N = 0;
    if (name == "C2") {
        N = 2;
        flat = make_cd_table_flat(2);
    } else if (name == "H4") {
        N = 4;
        flat = make_cd_table_flat(4);
    } else if (name == "O8") {
        N = 8;
        flat = make_cd_table_flat(8);
    } else if (name == "S16") {
        N = 16;
        flat = make_cd_table_flat(16);
    } else if (name == "H4xO8") {
        N = 32;
        flat = kron_tables(make_cd_table_flat(4), 4, make_cd_table_flat(8), 8);
    } else if (name == "O8xO8") {
        N = 64;
        auto o8 = make_cd_table_flat(8);
        flat = kron_tables(o8, 8, o8, 8);
    } else {
        throw std::runtime_error("Unknown builtin init: " + name);
    }
    M.allocate(N);
    for (size_t idx = 0; idx < flat.size(); ++idx) {
        if (flat[idx] != 0) {
            mpf_set_si(M.data[idx], flat[idx]);
        }
    }
}

// -----------------------------------------------------------------------------
// .tri State Archive I/O (lossless HEX or DEC)
// -----------------------------------------------------------------------------
static void save_tri_state(const fs::path& path, const MpfTensor& M,
                           unsigned long prec_bits, long long tau, const mpz_t E) {
    std::ofstream ofs(path);
    if (!ofs) throw std::runtime_error("Cannot open for write: " + path.string());

    size_t nz = 0;
    for (size_t idx = 0; idx < M.total; ++idx) {
        if (mpf_sgn(M.data[idx]) != 0) ++nz;
    }

    char* e_str = mpz_get_str(nullptr, 10, E);
    ofs << "# TRI_STATE_V2\n";
    ofs << "N " << M.N << "\n";
    ofs << "PREC_BITS " << prec_bits << "\n";
    ofs << "TAU " << tau << "\n";
    ofs << "E_DEC " << e_str << "\n";
    ofs << "NZ " << nz << "\n";
    ofs << "FORMAT HEX\n";
    void (*freefunc)(void*, size_t);
    mp_get_memory_functions(nullptr, nullptr, &freefunc);
    freefunc(e_str, std::strlen(e_str) + 1);

    int N = M.N;
    for (int i = 0; i < N; ++i) {
        for (int j = 0; j < N; ++j) {
            for (int k = 0; k < N; ++k) {
                const mpf_t& v = M.at(i, j, k);
                if (mpf_sgn(v) != 0) {
                    ofs << i << ' ' << j << ' ' << k << ' ' << mpf_to_hex_token(v) << '\n';
                }
            }
        }
    }
}

static void load_tri_state(const fs::path& path, MpfTensor& M, mpz_t E_out, long long& tau_out) {
    std::ifstream ifs(path);
    if (!ifs) throw std::runtime_error("Cannot open for read: " + path.string());

    int N = -1;
    std::string fmt = "HEX";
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
        throw std::runtime_error("Malformed .tri header in " + path.string());
    }

    mpf_t tmp;
    mpf_init(tmp);
    while (std::getline(ifs, line)) {
        if (line.empty() || line[0] == '#') continue;
        std::istringstream iss(line);
        int i, j, k;
        std::string val_tok;
        if (!(iss >> i >> j >> k >> val_tok)) continue;
        if (i < 0 || i >= N || j < 0 || j >= N || k < 0 || k >= N) {
            mpf_clear(tmp);
            throw std::runtime_error("Index out of range in " + path.string());
        }
        if (fmt == "HEX") {
            mpf_from_hex_token(tmp, val_tok);
        } else if (fmt == "DEC") {
            mpf_set_from_dec_or_rat(tmp, val_tok);
        } else {
            mpf_clear(tmp);
            throw std::runtime_error("Unsupported FORMAT: " + fmt);
        }
        mpf_set(M.at(i, j, k), tmp);
    }
    mpf_clear(tmp);
}

// -----------------------------------------------------------------------------
// Deterministic Sparse-Aware Two-Stage Tri(M)
// Tri(M)[i,j,k] = sum_{p,q,r} M[i,p,q] * M[q,j,r] * M[r,p,k]
// Thread-count invariant: i is partitioned across threads; inner loops follow
// strict ascending order in (q, p, r, k, j).
// -----------------------------------------------------------------------------
struct EntryP {
    int p;
    size_t flat_idx;
};
struct EntryRK {
    int r;
    int k;
    size_t flat_idx;
};
struct EntryJ {
    int j;
    size_t flat_idx;
};

static void compute_tri(const MpfTensor& M, MpfTensor& P, int num_threads) {
    const int N = M.N;
    P.set_zero();

    // Build sparse indices in deterministic ascending order
    std::vector<std::vector<EntryP>> ipq_by_iq(static_cast<size_t>(N) * N);
    std::vector<std::vector<EntryRK>> rpk_by_p(N);
    std::vector<std::vector<EntryJ>> qjr_by_qr(static_cast<size_t>(N) * N);
    std::vector<uint8_t> has_qr(static_cast<size_t>(N) * N, 0);
    std::vector<uint8_t> has_q(N, 0);

    for (int a = 0; a < N; ++a) {
        for (int b = 0; b < N; ++b) {
            for (int c = 0; c < N; ++c) {
                size_t fidx = M.idx(a, b, c);
                if (mpf_sgn(M.data[fidx]) == 0) continue;
                // As M[i, p, q]: a=i, b=p, c=q
                ipq_by_iq[static_cast<size_t>(a) * N + c].push_back({b, fidx});
                // As M[r, p, k]: a=r, b=p, c=k
                rpk_by_p[b].push_back({a, c, fidx});
                // As M[q, j, r]: a=q, b=j, c=r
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
        mpf_t* acc = new mpf_t[N2];
        for (size_t u = 0; u < N2; ++u) mpf_init_set_ui(acc[u], 0);
        std::vector<uint8_t> touched_flag(N2, 0);
        std::vector<size_t> touched_list;
        touched_list.reserve(N2);

        mpf_t prod;
        mpf_init(prod);

        while (true) {
            int i = next_i.fetch_add(1, std::memory_order_relaxed);
            if (i >= N) break;

            for (int q = 0; q < N; ++q) {
                if (!has_q[q]) continue;
                const auto& plist = ipq_by_iq[static_cast<size_t>(i) * N + q];
                if (plist.empty()) continue;

                // Reset previously touched entries in acc
                for (size_t rk : touched_list) {
                    mpf_set_ui(acc[rk], 0);
                    touched_flag[rk] = 0;
                }
                touched_list.clear();

                // Stage 1: acc[r, k] = sum_p M[i, p, q] * M[r, p, k] (only for active (q, r))
                const size_t q_off = static_cast<size_t>(q) * N;
                for (const auto& ep : plist) {
                    const mpf_t& a = M.data[ep.flat_idx];
                    const auto& rklist = rpk_by_p[ep.p];
                    for (const auto& erk : rklist) {
                        if (!has_qr[q_off + erk.r]) continue;
                        size_t rk = static_cast<size_t>(erk.r) * N + erk.k;
                        mpf_mul(prod, a, M.data[erk.flat_idx]);
                        if (!touched_flag[rk]) {
                            touched_flag[rk] = 1;
                            touched_list.push_back(rk);
                            mpf_set(acc[rk], prod);
                        } else {
                            mpf_add(acc[rk], acc[rk], prod);
                        }
                    }
                }

                if (touched_list.empty()) continue;
                // Sort touched_list so Stage 2 accumulation order is strictly deterministic
                std::sort(touched_list.begin(), touched_list.end());

                // Stage 2: P[i, j, k] += acc[r, k] * M[q, j, r]
                for (size_t rk : touched_list) {
                    if (mpf_sgn(acc[rk]) == 0) continue;
                    int r = static_cast<int>(rk / N);
                    int k = static_cast<int>(rk % N);
                    const auto& jlist = qjr_by_qr[q_off + r];
                    for (const auto& ej : jlist) {
                        mpf_mul(prod, acc[rk], M.data[ej.flat_idx]);
                        mpf_t& dst = P.at(i, ej.j, k);
                        mpf_add(dst, dst, prod);
                    }
                }
            }
        }

        mpf_clear(prod);
        for (size_t u = 0; u < N2; ++u) mpf_clear(acc[u]);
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
// Scaling & Telemetry (zero norm-division; overflow/underflow safe)
// -----------------------------------------------------------------------------
struct TensorStats {
    size_t nz = 0;
    long max_exp2 = 0;
    double max_abs_log2 = -std::numeric_limits<double>::infinity();
    double min_nz_abs_log2 = std::numeric_limits<double>::infinity();
    double norm_log2 = -std::numeric_limits<double>::infinity();
};

static bool find_max_exp2(const MpfTensor& X, long& k_out, size_t& nz_out) {
    bool found = false;
    long k_max = std::numeric_limits<long>::min();
    size_t nz = 0;
    for (size_t i = 0; i < X.total; ++i) {
        if (mpf_sgn(X.data[i]) == 0) continue;
        ++nz;
        long e = 0;
        mpf_get_d_2exp(&e, X.data[i]);
        if (!found || e > k_max) {
            k_max = e;
            found = true;
        }
    }
    nz_out = nz;
    if (found) k_out = k_max;
    return found;
}

static void scale_pow2_inplace(MpfTensor& X, long k) {
    if (k == 0) return;
    if (k > 0) {
        unsigned long uk = static_cast<unsigned long>(k);
        for (size_t i = 0; i < X.total; ++i) {
            if (mpf_sgn(X.data[i]) != 0) {
                mpf_div_2exp(X.data[i], X.data[i], uk);
            }
        }
    } else {
        unsigned long uk = static_cast<unsigned long>(-k);
        for (size_t i = 0; i < X.total; ++i) {
            if (mpf_sgn(X.data[i]) != 0) {
                mpf_mul_2exp(X.data[i], X.data[i], uk);
            }
        }
    }
}

static TensorStats measure_tensor(const MpfTensor& X) {
    TensorStats st;
    long k_max = 0;
    size_t nz = 0;
    if (!find_max_exp2(X, k_max, nz)) {
        return st;
    }
    st.nz = nz;
    st.max_exp2 = k_max;

    mpf_t sum_sq, scaled, sq;
    mpf_init_set_ui(sum_sq, 0);
    mpf_init(scaled);
    mpf_init(sq);

    for (size_t i = 0; i < X.total; ++i) {
        if (mpf_sgn(X.data[i]) == 0) continue;
        long e = 0;
        double mant = std::fabs(mpf_get_d_2exp(&e, X.data[i]));
        double lg2 = static_cast<double>(e) + std::log2(mant);
        if (lg2 > st.max_abs_log2) st.max_abs_log2 = lg2;
        if (lg2 < st.min_nz_abs_log2) st.min_nz_abs_log2 = lg2;

        // Shift by -k_max before squaring to prevent any intermediate exponent issues
        if (k_max > 0) {
            mpf_div_2exp(scaled, X.data[i], static_cast<unsigned long>(k_max));
        } else if (k_max < 0) {
            mpf_mul_2exp(scaled, X.data[i], static_cast<unsigned long>(-k_max));
        } else {
            mpf_set(scaled, X.data[i]);
        }
        mpf_mul(sq, scaled, scaled);
        mpf_add(sum_sq, sum_sq, sq);
    }

    if (mpf_sgn(sum_sq) > 0) {
        long es = 0;
        double ms = mpf_get_d_2exp(&es, sum_sq);
        double log2_sum_sq = static_cast<double>(es) + std::log2(ms);
        st.norm_log2 = 0.5 * log2_sum_sq + static_cast<double>(k_max);
    }

    mpf_clear(sum_sq);
    mpf_clear(scaled);
    mpf_clear(sq);
    return st;
}

static int inner_product_sign(const MpfTensor& A, const MpfTensor& B) {
    mpf_t acc, prod;
    mpf_init_set_ui(acc, 0);
    mpf_init(prod);
    for (size_t i = 0; i < A.total; ++i) {
        if (mpf_sgn(A.data[i]) == 0 || mpf_sgn(B.data[i]) == 0) continue;
        mpf_mul(prod, A.data[i], B.data[i]);
        mpf_add(acc, acc, prod);
    }
    int s = mpf_sgn(acc);
    mpf_clear(acc);
    mpf_clear(prod);
    return (s < 0) ? -1 : 1;
}

static void antisymmetrize_tensor(const MpfTensor& src, MpfTensor& dst) {
    const int N = src.N;
    dst.set_zero();
    mpf_t acc, sixth;
    mpf_init(acc);
    mpf_init(sixth);
    mpf_set_ui(sixth, 6);
    for (int i = 0; i < N; ++i) {
        for (int j = 0; j < N; ++j) {
            for (int k = 0; k < N; ++k) {
                if (i == j || j == k || i == k) continue;
                mpf_set(acc, src.at(i, j, k));
                mpf_add(acc, acc, src.at(j, k, i));
                mpf_add(acc, acc, src.at(k, i, j));
                mpf_sub(acc, acc, src.at(i, k, j));
                mpf_sub(acc, acc, src.at(j, i, k));
                mpf_sub(acc, acc, src.at(k, j, i));
                mpf_div(dst.at(i, j, k), acc, sixth);
            }
        }
    }
    mpf_clear(acc);
    mpf_clear(sixth);
}

// -----------------------------------------------------------------------------
// CLI Parsing
// -----------------------------------------------------------------------------
struct SeedSpec {
    int i, j, k;
    std::string val_str;
};

struct Config {
    std::string init_builtin = "O8";
    std::string init_file;
    std::vector<SeedSpec> seeds;
    unsigned long prec_bits = 256;
    long long steps = 100;
    std::string kappa_str = "1";
    bool sign_align = false;
    bool antisym = false;
    int threads = 0;  // 0 = auto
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

static SeedSpec parse_seed(const std::string& spec) {
    std::vector<std::string> parts;
    std::istringstream ss(spec);
    std::string item;
    while (std::getline(ss, item, ',')) parts.push_back(item);
    if (parts.size() != 4) {
        throw std::runtime_error("Seed must be i,j,k,val_str: " + spec);
    }
    return {std::stoi(parts[0]), std::stoi(parts[1]), std::stoi(parts[2]), parts[3]};
}

static void print_usage(const char* prog) {
    std::cout
        << "Usage: " << prog << " [options]\n"
        << "  --init <C2|H4|O8|S16|H4xO8|O8xO8>   Builtin initial algebra table (default: O8)\n"
        << "  --init-file <path.tri>              Load arbitrary initial state from .tri file\n"
        << "  --seed <i,j,k,val>                  Add exact decimal/rational seed (repeatable)\n"
        << "  --prec <bits>                       GMP mpf mantissa bits (default: 256)\n"
        << "  --steps <tau_max>                   Number of steps to evolve (default: 100)\n"
        << "  --kappa <val>                       Mixing parameter in (0,1] (default: 1 = pure Tri)\n"
        << "  --sign-align                        Align sign of P_sc with M when kappa < 1\n"
        << "  --antisym                           Project Q onto Lambda^3 each step (default: off)\n"
        << "  --threads <T>                       Worker threads (default: auto hardware cores)\n"
        << "  --save-steps <list>                 Steps to save .tri snapshots (e.g. 0..10,50,100)\n"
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
        if (arg == "--help" || arg == "-h") {
            print_usage(argv[0]);
            std::exit(0);
        } else if (arg == "--init") {
            cfg.init_builtin = need(arg);
        } else if (arg == "--init-file") {
            cfg.init_file = need(arg);
        } else if (arg == "--seed") {
            cfg.seeds.push_back(parse_seed(need(arg)));
        } else if (arg == "--prec") {
            cfg.prec_bits = std::stoul(need(arg));
        } else if (arg == "--steps") {
            cfg.steps = std::stoll(need(arg));
        } else if (arg == "--kappa") {
            cfg.kappa_str = need(arg);
        } else if (arg == "--sign-align") {
            cfg.sign_align = true;
        } else if (arg == "--antisym") {
            cfg.antisym = true;
        } else if (arg == "--threads") {
            cfg.threads = std::stoi(need(arg));
        } else if (arg == "--save-steps") {
            cfg.save_steps = parse_save_steps(need(arg));
        } else if (arg == "--save-every") {
            cfg.save_every = std::stoll(need(arg));
        } else if (arg == "--out-dir") {
            cfg.out_dir = need(arg);
        } else {
            throw std::runtime_error("Unknown argument: " + arg);
        }
    }
    if (cfg.out_dir.empty()) {
        throw std::runtime_error("--out-dir is required");
    }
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

int main(int argc, char** argv) {
    try {
        Config cfg = parse_args(argc, argv);

        // Set GMP default precision BEFORE initializing any mpf_t
        mpf_set_default_prec(cfg.prec_bits);
        unsigned long actual_prec = mpf_get_default_prec();

        auto t_start = std::chrono::steady_clock::now();

        fs::path out_dir(cfg.out_dir);
        fs::path states_dir = out_dir / "states";
        fs::create_directories(states_dir);

        MpfTensor M;
        mpz_t E;
        mpz_init_set_ui(E, 0);
        long long tau_start = 0;

        if (!cfg.init_file.empty()) {
            load_tri_state(cfg.init_file, M, E, tau_start);
        } else {
            init_builtin_tensor(cfg.init_builtin, M);
        }

        // Apply explicit seeds without passing through float64
        mpf_t seed_val;
        mpf_init(seed_val);
        for (const auto& sd : cfg.seeds) {
            if (sd.i < 0 || sd.i >= M.N || sd.j < 0 || sd.j >= M.N || sd.k < 0 || sd.k >= M.N) {
                throw std::runtime_error("Seed index out of range");
            }
            mpf_set_from_dec_or_rat(seed_val, sd.val_str);
            mpf_add(M.at(sd.i, sd.j, sd.k), M.at(sd.i, sd.j, sd.k), seed_val);
        }
        mpf_clear(seed_val);

        // Parse kappa
        mpf_t kappa, one_minus_kappa, one;
        mpf_init(kappa);
        mpf_init(one_minus_kappa);
        mpf_init_set_ui(one, 1);
        mpf_set_from_dec_or_rat(kappa, cfg.kappa_str);
        mpf_sub(one_minus_kappa, one, kappa);
        bool is_pure_tri = (mpf_cmp(kappa, one) == 0) && !cfg.antisym;
        if (mpf_sgn(kappa) <= 0 || mpf_cmp(kappa, one) > 0) {
            throw std::runtime_error("kappa must satisfy 0 < kappa <= 1");
        }

        MpfTensor P(M.N);
        MpfTensor Q(M.N);

        auto should_save = [&](long long tau) -> bool {
            if (cfg.save_every > 0 && (tau % cfg.save_every == 0)) return true;
            return std::binary_search(cfg.save_steps.begin(), cfg.save_steps.end(), tau);
        };

        auto snap_path = [&](long long tau) -> fs::path {
            std::ostringstream oss;
            oss << "state_tau_" << std::setw(6) << std::setfill('0') << tau << ".tri";
            return states_dir / oss.str();
        };

        std::ofstream traj(out_dir / "trajectory.tsv");
        if (!traj) throw std::runtime_error("Cannot open trajectory.tsv");
        traj << "tau\tk_tri\tk_mix\tE_bitlen\tnz\tmax_abs_log2\tmin_nz_abs_log2\tnorm_log2\n";
        traj << std::setprecision(17);

        // Record tau = tau_start
        TensorStats st0 = measure_tensor(M);
        traj << tau_start << "\t0\t0\t" << mpz_sizeinbase(E, 2) << "\t"
             << st0.nz << "\t" << st0.max_abs_log2 << "\t" << st0.min_nz_abs_log2
             << "\t" << st0.norm_log2 << "\n";
        if (should_save(tau_start)) {
            save_tri_state(snap_path(tau_start), M, actual_prec, tau_start, E);
        }

        std::string stopped_reason = "completed";
        long long final_tau = tau_start;

        mpf_t t1, t2;
        mpf_init(t1);
        mpf_init(t2);

        for (long long step = 1; step <= cfg.steps; ++step) {
            long long tau = tau_start + step;
            compute_tri(M, P, cfg.threads);

            long k_tri = 0;
            size_t nz_p = 0;
            if (!find_max_exp2(P, k_tri, nz_p)) {
                stopped_reason = "all_zero_tri";
                final_tau = tau;
                break;
            }
            scale_pow2_inplace(P, k_tri);

            long k_mix = 0;
            if (is_pure_tri) {
                M.swap_with(P);
                mpz_mul_ui(E, E, 3);
                if (k_tri >= 0) mpz_add_ui(E, E, static_cast<unsigned long>(k_tri));
                else mpz_sub_ui(E, E, static_cast<unsigned long>(-k_tri));
            } else {
                int sgn = cfg.sign_align ? inner_product_sign(M, P) : 1;
                for (size_t idx = 0; idx < M.total; ++idx) {
                    mpf_mul(t1, one_minus_kappa, M.data[idx]);
                    mpf_mul(t2, kappa, P.data[idx]);
                    if (sgn < 0) mpf_neg(t2, t2);
                    mpf_add(Q.data[idx], t1, t2);
                }
                if (cfg.antisym) {
                    antisymmetrize_tensor(Q, P);
                    Q.swap_with(P);
                }
                size_t nz_q = 0;
                if (!find_max_exp2(Q, k_mix, nz_q)) {
                    stopped_reason = "all_zero_mix";
                    final_tau = tau;
                    break;
                }
                scale_pow2_inplace(Q, k_mix);
                M.swap_with(Q);
                if (k_mix >= 0) mpz_add_ui(E, E, static_cast<unsigned long>(k_mix));
                else mpz_sub_ui(E, E, static_cast<unsigned long>(-k_mix));
            }

            TensorStats st = measure_tensor(M);
            traj << tau << "\t" << k_tri << "\t" << k_mix << "\t"
                 << mpz_sizeinbase(E, 2) << "\t" << st.nz << "\t"
                 << st.max_abs_log2 << "\t" << st.min_nz_abs_log2 << "\t"
                 << st.norm_log2 << "\n";

            if (should_save(tau)) {
                save_tri_state(snap_path(tau), M, actual_prec, tau, E);
            }
            final_tau = tau;
        }

        mpf_clear(t1);
        mpf_clear(t2);
        mpf_clear(kappa);
        mpf_clear(one_minus_kappa);
        mpf_clear(one);

        // Save final exact E
        {
            std::ofstream ef(out_dir / "E_final.txt");
            char* e_str = mpz_get_str(nullptr, 10, E);
            ef << "tau=" << final_tau << "\n";
            ef << "E_bitlen=" << mpz_sizeinbase(E, 2) << "\n";
            ef << "E_dec=" << e_str << "\n";
            void (*freefunc)(void*, size_t);
            mp_get_memory_functions(nullptr, nullptr, &freefunc);
            freefunc(e_str, std::strlen(e_str) + 1);
        }

        auto t_end = std::chrono::steady_clock::now();
        double elapsed = std::chrono::duration<double>(t_end - t_start).count();

        // Save run_meta.json
        {
            std::ofstream mf(out_dir / "run_meta.json");
            mf << "{\n";
            mf << "  \"engine\": \"tri_unified_mp_engine_v2_0\",\n";
            mf << "  \"gmp_version\": \"" << gmp_version << "\",\n";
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
        std::cout << "Done: N=" << M.N << " prec=" << actual_prec
                  << " final_tau=" << final_tau << " status=" << stopped_reason
                  << " elapsed=" << std::fixed << std::setprecision(3) << elapsed << "s\n";
        return 0;
    } catch (const std::exception& ex) {
        std::cerr << "Error: " << ex.what() << "\n";
        return 1;
    }
}
