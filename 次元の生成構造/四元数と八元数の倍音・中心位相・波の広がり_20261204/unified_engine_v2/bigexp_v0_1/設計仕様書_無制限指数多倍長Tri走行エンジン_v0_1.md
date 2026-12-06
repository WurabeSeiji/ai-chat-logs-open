# 設計仕様書：無制限指数・多倍長 Tri 走行エンジン（`bigexp_v0_1`）

- 作成日：2026-12-06
- 版：v0.1（速度・容量より厳密性と 1,000 歩以上の無破綻完走を優先した高精度基準系）
- 位置づけ：既存の 64-bit 指数版エンジン（`../tri_unified_mp_engine.cpp`）とは**完全に独立した別プログラム**。二重指数減衰 $2^{-2^{\Delta\tau}}$ が起きる軌道（例：$N=8$ の `I1` 崩壊後）でも、指数オーバーフロー／アンダーフロー・偽の 0・人工フロアを一切発生させずに 1,000 歩以上を完走させるための高精度走行系。
- ファイル構成（`unified_engine_v2/bigexp_v0_1/`）：
  - コアエンジン（C++17 + GMP）：`tri_bigexp_mp_engine.cpp`
  - ビルド定義：`Makefile`
  - Python 入出力・2 精度照合ユーティリティ：`tri_bigexp_io.py`

---

## 1. 開発動機（N=8 対照実験で判明した課題の根本解決）

前実験（`runs/n8_control_v2_0`）において、GMP `mpf_t` の 64-bit 指数（$-2^{63} \approx -9.22 \times 10^{18}$）であっても、`I1` が 1 対へ崩壊した直後に発生する**二重指数減衰（毎歩、負けた側の成分の指数が 2 倍：$2^{-2^{\Delta\tau}}$）**によって約 63 歩で 64-bit 指数を突破することが確認された。

本エンジンは速度・メモリ容量を度外視し、**各成分の指数部そのものを GMP の任意精度整数 `mpz_t`（ビット数上限なし）に拡張**することで、1,000 歩（さらに数千歩以上）の走行中にどのような二重指数減衰・極端なダイナミックレンジが発生しても、クラッシュも偽の 0 落ちも起こさないことを目標とする。

---

## 2. 数値表現と算術規約（`BigExpFloat`）

すべてのテンソル成分 $x$ を、次の組 $(m, e)$ で表す：

$$x = \begin{cases} 0 & (\text{is\_zero} = \text{true},\; m = 0,\; e = 0) \\ m \cdot 2^{e} & (\text{is\_zero} = \text{false},\; m \in \text{mpf\_t},\; 0.5 \le |m| < 1,\; e \in \text{mpz\_t}) \end{cases}$$

- **仮数部 $m$**：GMP `mpf_t`（実行時引数 `--prec` で任意ビット指定。例：`256`, `512`, `1024`, `2048` bit）。常に $0.5 \le |m| < 1$ に正規化して保持する。
- **指数部 $e$**：GMP `mpz_t`（符号付き任意精度整数。256 bit でも 10,000 bit でも上限なし）。

### 基本演算
1. **正規化（`normalize`）**：
   - `mpf_sgn(m) == 0` なら厳密 0（`is_zero = true`）とする。
   - それ以外は `long de = 0; mpf_get_d_2exp(&de, m);` で仮数の 2 進指数 `de` を取り出し、$m \leftarrow m \cdot 2^{-de}$、$e \leftarrow e + de$ と更新する（仮数ビット不変）。
2. **乗算（`mul`）**：
   - いずれかが 0 なら 0。
   - $m_{\text{out}} = m_a \cdot m_b$、$e_{\text{out}} = e_a + e_b$（`mpz_add`）、その後 `normalize()`（$0.25 \le |m_a m_b| < 1$ のためシフトは高々 1 bit）。
3. **加算（`add`）**：
   - 片方が 0 なら他方をそのまま返す。
   - 指数が大きい側を $(m_{\text{big}}, e_{\text{big}})$、小さい側を $(m_{\text{small}}, e_{\text{small}})$ とし、非負整数差 $\Delta e = e_{\text{big}} - e_{\text{small}}$ を計算する。
   - **ガード判定**：$\Delta e > \text{actual\_prec} + 128$ のとき、小さい側は大きい側の仮数精度＋128 bit ガードの外側にあるため、`add` の結果は $(m_{\text{big}}, e_{\text{big}})$ そのものとする（指数差が何千ビットあってもオーバーフローせず、かつ不要な仮数演算を回避できる）。
   - $\Delta e \le \text{actual\_prec} + 128$ のとき、`mpf_div_2exp(tmp, m_small, shift)` で桁を合わせて `mpf_add` し、`normalize()` する。
4. **2 のべき乗オフセット（`scale_pow2`）**：
   - テンソル中の全非ゼロ成分の指数 $e_{ijk}$ の最大値 $k = \max e_{ijk}$（`mpz_t`）を求め、全非ゼロ成分について $e_{ijk} \leftarrow e_{ijk} - k$ とする。仮数 $m_{ijk}$ は一切変更しない。

---

## 3. 演算式・更新規約

既存の統一エンジン（`設計仕様書_統一多倍長Tri走行エンジン_v2_0.md` §2）と数学的に完全同一とする：

- **$\mathrm{Tri}$ 演算**：
  $$\mathrm{Tri}(M)_{ijk} = \sum_{p,q,r=0}^{N-1} M_{ipq}\, M_{qjr}\, M_{rpk}$$
- **純粋 $\mathrm{Tri}$（$\kappa = 1$、標準）**：
  1. $P = \mathrm{Tri}(M_\tau)$
  2. $k_{\text{tri}}(\tau+1) = \max_{P_{ijk}\neq 0} e(P_{ijk})$（`mpz_t`）
  3. $M_{\tau+1} = \operatorname{Scale2}(P, k_{\text{tri}}(\tau+1))$
  4. $E(\tau+1) = 3 E(\tau) + k_{\text{tri}}(\tau+1)$（`mpz_t`）
- **$\kappa$ 線形混合（$0 < \kappa < 1$）**：
  1. $P_{\text{sc}} = \operatorname{Scale2}(\mathrm{Tri}(M_\tau), k_{\text{tri}}(\tau+1))$
  2. $Q = (1-\kappa) M_\tau + \kappa \cdot s \cdot P_{\text{sc}}$（`--sign-align` 指定時のみ内積符号 $s \in \{\pm 1\}$、デフォルト $s = +1$。`--antisym` 指定時のみ $\Lambda^3$ 反対称化）
  3. $k_{\text{mix}}(\tau+1) = \max_{Q_{ijk}\neq 0} e(Q_{ijk})$、$M_{\tau+1} = \operatorname{Scale2}(Q, k_{\text{mix}}(\tau+1))$
  4. $E(\tau+1) = E(\tau) + k_{\text{mix}}(\tau+1)$

---

## 4. 並列化・決定論性・出力アーカイブ

- **アルゴリズム**：疎密両対応 2 段階スライス法（$i$ を `std::thread` で分割、内側ループは $(q, p, r, k, j)$ の厳密昇順）。スレッド数 `--threads` によらず出力はビット完全一致する。
- **出力ファイル（`--out-dir <dir>`）**：
  1. `run_meta.json`：全実行条件・GMP バージョン・所要時間・終了ステータス。
  2. `trajectory.tsv`（毎歩フラッシュ）：
     - 列：`tau`, `k_tri`, `k_mix`, `E_bitlen`, `nz`, `max_e_bitlen`, `min_e_sign`, `min_e_bitlen`, `min_e_log10_abs`, `norm_log2`
     - `min_e` が $-2^{10000}$ のような超巨大負整数になっても、`double` で `inf` にならないよう「符号 (`min_e_sign`)・ビット長 (`min_e_bitlen`)・$\log_{10}|e_{\min}|$ (`min_e_log10_abs`)」で安全に記録する。
  3. `E_final.txt`：最終歩の `E(tau)` の完全 10 進文字列。
  4. `states/state_tau_<NNNNNN>.tri2`（無劣化 `TRI_BIGEXP_STATE_V1` 形式）：
     ```text
     # TRI_BIGEXP_STATE_V1
     N 8
     PREC_BITS 256
     TAU 1000
     E_DEC ...
     NZ 128
     FORMAT BIGEXP_HEX
     0 0 0 0.8000000000000000@0 0
     ```
     各行は `i j k <m_hex_token> <e_dec>`。仮数 $m$（$0.5 \le |m| < 1$ の GMP 16 進浮動小数点）と指数 $e$（10 進任意精度整数）を 1 ビットの劣化もなく保存・復元できる。

---

## 5. 既知の計算量・容量の目安（確認用）

- `I1`（$N=8$, `nz = 128`）で崩壊後に二重指数減衰 $2^{-2^{\Delta\tau}}$ が 1,000 歩近く続いた場合、最も小さい成分の指数 $e$ は最大約 800〜1,000 bit（1 成分あたり約 128 バイト）になるが、128 成分全体でも数十 KB 程度であり、メモリ・ディスク容量ともに全く問題なく 1,000 歩完走できる見込み。
- $N = 64$ かつ完全密の場合は $64^3 = 262,144$ 成分に `mpz_t` 指数が付くため、高速版（64-bit 指数版）より 1 歩あたりのオーバーヘッドは増えるが、本プログラムはあくまで**「指数限界による破綻ゼロの厳密基準系」**として位置づける。
