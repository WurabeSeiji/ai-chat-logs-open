// 『毎歩の種』の論文 2.2 節：GMP の mpf で、指定 256・512・1024 ビットのときに実際に持つ仮数の桁を測る。
// XSci の v2 への査読（Reviewer3 の指摘 9、AI Review by XSci の小さな指摘）への確認。
// 測り方 1：12/12 の check_gmp_hex_output_digits_20261212.cpp と同じ式（mpf_get_prec / GMP_NUMB_BITS + 1 語）。
// 測り方 2：1 + 2^(-k) を mpf_add で作り、1 と区別できる最大の k（足し算の結果が保つ桁）。
// 測り方 3：(1 + 2^(-k))^2 を mpf_mul で作り、1 + 2^(1-k) と区別できる最大の k（掛け算の結果が 2^(-2k) の項を保つ桁）。
// ビルド: c++ -O2 -I$(brew --prefix gmp)/include -L$(brew --prefix gmp)/lib <このファイル> -lgmp -o /tmp/<名前>
#include <gmp.h>
#include <cstdio>
int main() {
    const unsigned long precs[3] = {256, 512, 1024};
    for (int t = 0; t < 3; ++t) {
        mpf_set_default_prec(precs[t]);
        mpf_t one, e, x, y, z;
        mpf_init_set_ui(one, 1); mpf_init(e); mpf_init(x); mpf_init(y); mpf_init(z);
        unsigned long held = (unsigned long)(mpf_get_prec(x) / GMP_NUMB_BITS + 1) * GMP_NUMB_BITS;
        unsigned long kadd = 0, kmul = 0;
        for (unsigned long k = 1; k <= 4 * precs[t]; ++k) {
            mpf_div_2exp(e, one, k);            // 2^-k
            mpf_add(x, one, e);                 // 1 + 2^-k
            if (mpf_cmp(x, one) > 0) kadd = k;
            mpf_mul(y, x, x);                   // (1 + 2^-k)^2 = 1 + 2^(1-k) + 2^(-2k)
            mpf_div_2exp(z, one, k - 1);
            mpf_add(z, z, one);                 // 1 + 2^(1-k)
            if (mpf_cmp(x, one) > 0 && mpf_cmp(y, z) > 0) kmul = 2 * k;
        }
        std::printf("specified %lu  mpf_get_prec %lu  GMP_NUMB_BITS %d  mantissa_bits_held %lu  largest k with 1+2^-k != 1: %lu  largest 2k with (1+2^-k)^2 keeping 2^-2k: %lu\n",
                    precs[t], (unsigned long)mpf_get_prec(x), (int)GMP_NUMB_BITS, held, kadd, kmul);
        mpf_clear(one); mpf_clear(e); mpf_clear(x); mpf_clear(y); mpf_clear(z);
    }
    return 0;
}
