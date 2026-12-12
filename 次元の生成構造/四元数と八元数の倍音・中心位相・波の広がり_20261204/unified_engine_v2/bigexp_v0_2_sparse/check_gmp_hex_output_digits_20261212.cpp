// GMP の mpf を 16 進で書き出すとき（桁数の指定 0 ＝ エンジンの保存と同じ呼び方）に、
// 内部に持っている桁が全部書かれるかを確かめる（2026-12-12）。
// 512 ビット指定の数 x = 1/3 を作り、(1) 保存と同じ書き方、(2) 200 桁を指定した書き方、
// (3) 保存と同じ書き方で書いた文字列を読み直した数 y と x の差、を出す。
#include <gmp.h>
#include <cstdio>
#include <cstring>
int main() {
    mpf_set_default_prec(512);
    mpf_t x, y, d, three;
    mpf_init(x); mpf_init(y); mpf_init(d); mpf_init_set_ui(three, 3);
    mpf_set_ui(x, 1);
    mpf_div(x, x, three);
    std::printf("default_prec_bits %lu\n", mpf_get_default_prec());
    std::printf("mantissa_bits_held %lu\n", (unsigned long)(mpf_get_prec(x) / GMP_NUMB_BITS + 1) * GMP_NUMB_BITS);
    mp_exp_t e;
    char* s0 = mpf_get_str(nullptr, &e, 16, 0, x);
    char* s1 = mpf_get_str(nullptr, &e, 16, 200, x);
    std::printf("hex_digits_as_saved %zu (= %zu bits)\n", std::strlen(s0), 4 * std::strlen(s0));
    std::printf("hex_digits_available %zu (= %zu bits)\n", std::strlen(s1), 4 * std::strlen(s1));
    char buf[512];
    std::snprintf(buf, sizeof buf, "0.%s@%ld", s0, (long)e);
    mpf_set_str(y, buf, 16);
    mpf_sub(d, x, y);
    long ex; double m = mpf_get_d_2exp(&ex, d);
    std::printf("x_minus_reloaded = %.3f * 2^%ld  (zero means nothing was lost)\n", m, ex);
    return 0;
}
