# 差異分析：保留追加実験（優先度 A1〜A6・補完 B1〜B5）の統一多倍長エンジン v2.0 検証レポート

- **実施日**：2026-12-06
- **使用エンジン**：`bigexp_v0_1/tri_bigexp_mp_engine`（無制限 2 進指数 `mpz_t e`、毎歩ノルム除算廃止・2 冪スケーリング、256 bit ＆ 512 bit 2 精度比較）および対称縮小閉包写像の 256/512 bit `mpmath` 実装
- **対象**：v2.0 訂正総括論文（DOI: 10.5281/zenodo.24886184）付録に記録していた未実行の保留追加検証項目（1〜7）

---

## 1. 判定一覧サマリ

| 項目 | 対象論文・検証内容 | 256 vs 512 bit 一致度 | float64 旧結論との差異・判定 |
| :--- | :--- | :--- | :--- |
| **A1** | 速報 E §6：$G_2$ 破れ摂動 $\phi_8 + 0.1(O_8-\phi_8) + \eta P_{V_5^\perp}$（4,000 歩） | 全 9 条件で距離 $0.0 \sim 2.47\times 10^{-48}$ | `e_(1,2,4)` も含め全 9 条件で終点階数 $[1,1,1]$ に収束。旧 float64 の $[2,2,2]$ は初期値差ではなく丸め由来と確定。 |
| **A2-1** | Part 9：10D 閉包（$O_8 + 8_{\mathrm{gluon}}$）Farey 窓（2,000 歩） | $\kappa\le 0.7605$ の 5 点で距離 $0.0 \sim 1.0\times 10^{-77}$ | $p=24$ ($\kappa=0.6240$)、$p=25$ ($0.6395$)、$p=2$ ($0.7605$) 窓は 256/512 bit で維持。$\kappa=0.80, 0.85$ は軌道発散（距離 $1.31, 0.37$）。 |
| **A2-2** | Part 9：フル 64D `SITE` ロック有無のリアプノフ指数比較 | — | 3 初期条件 × 4 点の $\kappa$ で $\lambda_{\mathrm{site}} \in [+0.458, +0.759]$（大域 $\lambda_{\mathrm{global}} \in [+0.439, +0.800]$）。`SITE` ロックは 64D 横方向の指数発散を抑止しない。 |
| **A3-1** | Part 10：有種 `[GEN-1]`（$J_{\mathrm{off}} + 0.12 P_{u/d}$, $\tau=60$） | 全 9 点で距離 $0.0 \sim 7.71\times 10^{-48}$ | 自発的 CP 破れ（$|J_{\mathrm{CP}}| \neq 0$）および $\kappa=0.80$ での CKM 型小混合角・$\kappa=0.25\text{–}0.70$ での PMNS 型大混合角が 256/512 bit で再現。 |
| **A3-2** | Part 10：有種 `[GEN-3]`（$J_{\mathrm{off}} + 0.04 P_u$, $\tau=400$） | $\kappa\le 0.40$ 及び $1.00$ は一致、$\kappa=0.625, 0.80$ は距離 $0.988, 0.983$ | 低 $\kappa$ 領域と $\kappa=1$ は 256/512 bit 一致。中間帯（$\kappa=0.625, 0.80$）は長期走行で正リアプノフ発散。 |
| **A4** | 速報 H §4.2：奇数殻 $O_8^{\otimes K}$ ($K=3,5,7,9$) の $G_\kappa^{(2)}$ プラトー寿命 | 256/512 bit 一致（対称縮小検算誤差 $5.6\times 10^{-155}$） | **旧結論が逆転**：float64 でのプラトー離脱は $4.9\times 10^{-324}$ アンダーフローが原因。無制限指数では $\min|x|\sim 10^{-1556}$ でも離脱せず $n=3000$ まで理論比 $\sqrt{2\cdot 3^K/(3^K-1)}$ を維持。 |
| **A5-1** | 速報 I：$K=3$ 内部 7D 閉包生存帯（2,000 歩） | 全 11 点で 256/512 bit 一致 | $\kappa \in [0.634, 0.656]$ で $y_{2000}=0.6331078416,\; |Q|/|R|=3\sqrt{3}/4=1.299038106$ を維持。帯外は $10^{-840}\text{–}10^{-934}$ へ減衰。 |
| **A5-2** | 速報 I：フル $54^3$ 同時破れ Verification O（$\kappa=0.64$, 2,000 歩） | $\tau=45$: `0.0`、$\tau=2000$: $3.21\times 10^{-48}$ | $\tau=45$ で過渡レプトン比 $(y_2/y_1)_L=0.510538$（ダウンクォーク側 $0.0$）を再現し、$\tau=1000\text{–}2000$ で 1:6 共存結晶（物質エネルギー $6/7=0.857143$）へ収束。 |
| **A6** | 速報 J：フル $114^3$ 有 Yukawa・フル $122^3$ 7変数閉包・境界走査 | 1歩閉包 `0.0`、時間発展 $0.0 \sim 4.57\times 10^{-40}$ | $114^3$ 4変数閉包（漏れ $1.22\times 10^{-15}$）と $122^3$ 7変数閉包（漏れ $1.10\times 10^{-15}$）を 256/512 bit で確認。一般初期値では $\kappa\in[0.20, 0.64]$ で純ゲージへ収束。 |
| **B1** | 補完：セデニオン $S_{16}$ ($16^3$) の $\tau=1,000$ 走行 | $\tau=10$: `0.0` → $\tau=100$: $1.38\times 10^{-24}$ → $\tau\ge 500$: `1.0` | $\tau=100$ までは生存するが不安定であり、$\tau\in(100, 500)$ で丸め誤差が増幅して 256 bit と 512 bit が異なる成分への勝者総取り崩壊へ分岐。 |
| **B2** | 補完：対称サンドイッチ $S(T)_{ijk}=\sum T_{ipq}T_{rjq}T_{rpk}$ | 256 bit: $4.55\times 10^{-78}$、512 bit: $3.93\times 10^{-155}$ | $\Lambda^3$ ($N=6$) 上の $S(T)+\mathrm{Tri}(T)=0$、および $O_8$ 上の不動点 $S(O_8)=-6\,O_8$（相対誤差 $0.0$）を確認。 |
| **B3** | 補完：Part 4 ヒッグス摂動 $H + 0.16 P_{4,4}$（$\tau=1,000$） | 対称性指標は 256/512 bit で 8 桁一致（状態距離 $0.818$） | $\tau=40, 200, 1000$ を通じ $\|W_{1,2,3}(U)\|=1.18902064$（3成分縮退）と残余 8D ノルム $3.27\times 10^{-16}$ を維持。 |
| **B4/B5** | 補完：11/30 総括 $R_0=1.592072$・4クラス歪み・MDS | 256 vs 512 bit 距離 $0.828 \sim 0.999$ | 固定スロット `{4,5}` 読出しの $R_0$ は 256 bit で $0.0$、512 bit で $0.92495$ となり、float64 析出位相に依存する非不変量と判明。 |

---

## 2. 各実験の定量詳細

### 2.1 A1：速報 E §6 E7 同一初期値対照（`runs/deferred_A1_rapidE_e7/`）
- **初期条件**：600 bit `mpmath` により $\hat{\phi}_8 + 0.1\widehat{(O_8-\phi_8)} + \eta P_q$（$P_q$ は $V_5$ 直交補空間への単位ノルム射影）を構成。
- **結果（$\tau=4,000$）**：
  - `sin(1+i+2j+3k)`, `cos(1+ij+k)`, `e_(1,2,4)` の 3 種 × $\eta \in \{10^{-14}, 10^{-10}, 10^{-6}\}$ の 9 条件すべてで、256 bit・512 bit ともに 3 方向展開階数（閾値 $10^{-6}$ および $10^{-12}$）が `[1, 1, 1]` となった。
  - `e_(1,2,4)` では 3 つの $\eta$ すべてで `dist(256, 512) = 0.0`、`dist(Tri(T), T) = 0.0`。

### 2.2 A2：Part 9 10D 閉包 Farey 窓 ＆ 64D SITE ロック検証（`runs/deferred_A2_part9_lock/`）
- **10D 閉包（$\tau=2,000$, 末尾 512 歩周期判定）**：
  - $\kappa=0.6240$: $p=24$ (`1/24`), `d(256,512) = 1.0e-77`
  - $\kappa=0.6340$: $p=0$ (`1/24`), `d(256,512) = 0.0`
  - $\kappa=0.6395$: $p=25$ (`1/26`), `d(256,512) = 0.0`
  - $\kappa=0.6440$: $p=0$ (`1/26`), `d(256,512) = 1.0e-78`
  - $\kappa=0.7605$: $p=2$ (`1/2`), `d(256,512) = 0.0`
  - $\kappa=0.8000, 0.8500$: $p=0$, `d(256,512) = 1.307, 0.367`（高 $\kappa$ カオス帯）
- **64D SITE ロック有無の有限時間リアプノフ指数（$\delta=10^{-9}$, 80 歩）**：
  - `deloc`: $\lambda_{\mathrm{global}} = +0.448\text{–}0.454$, $\lambda_{\mathrm{site}} = +0.458\text{–}0.474$
  - `loc`: $\lambda_{\mathrm{global}} = +0.439\text{–}0.455$, $\lambda_{\mathrm{site}} = +0.463\text{–}0.483$
  - `cryst`: $\lambda_{\mathrm{global}} = +0.683\text{–}0.800$, $\lambda_{\mathrm{site}} = +0.692\text{–}0.759$

### 2.3 A3：Part 10 有種 `[GEN-1]`・`[GEN-3]`（`runs/deferred_A3_part10_cp/`）
- **`[GEN-1]`（$\varepsilon=0.12, \tau=60$）**：
  - $\kappa=0.25$: $(\theta_{12}, \theta_{23}, \theta_{13}) = (66.53^\circ, 29.91^\circ, 27.60^\circ)$, $|J_{\mathrm{CP}}| = 4.136\times 10^{-2}$, `d_u = 1.81e-48`
  - $\kappa=0.625$: $(64.90^\circ, 66.40^\circ, 19.68^\circ)$, $|J_{\mathrm{CP}}| = 4.188\times 10^{-2}$, `d_u = 5.30e-48`
  - $\kappa=0.80$: $(13.05^\circ, 1.69^\circ, 1.78^\circ)$, $|J_{\mathrm{CP}}| = 7.989\times 10^{-5}$, $Q_u=0.9261, Q_d=0.8965$, `d_u = 3.75e-48`
- **`[GEN-3]`（$\varepsilon=0.04, \tau=400$）**：
  - $\kappa=0.10, 0.25, 0.40$: `d(256,512) = 0.0, 1.74e-19, 6.70e-48`
  - $\kappa=0.625, 0.80$: `d(256,512) = 0.988, 0.983`（カオス帯）
  - $\kappa=1.00$: `d(256,512) = 8.27e-48`

### 2.4 A4：速報 H §4.2 奇数殻 $O_8^{\otimes K}$ プラトー寿命（`runs/deferred_A4_rapidH_odd_shells/`）
- $S_K$ 置換対称縮小（次元 $\binom{K+3}{3}$）とフル $4^3=64$ 配列の 1 歩検算誤差は 256 bit で $6.48\times 10^{-78}$、512 bit で $5.59\times 10^{-155}$。
- 無制限指数下での走行結果：
  - $K=3$ ($\kappa=0.4832, 0.6408, 0.7000$, $n=3000$, 256/512 bit)：全条件で $n=27\text{–}38$ から $n=3000$ まで離脱なし。比 `1.441153384245784`（$= \sqrt{27/13}$）、$\log_{10}(\min|x|) = -831 \sim -1538$。
  - $K=5$ (同上, $n=3000$, 256/512 bit)：全条件で $n=28\text{–}39$ から $n=3000$ まで離脱なし。比 `1.417132478919991`（$= 9\sqrt{3}/11$）、$\log_{10}(\min|x|) = -843 \sim -1534$。
  - $K=7$ ($\kappa=0.4832, 0.6408, 0.7000$, $n=3000$, 256/512 bit)：全条件で $n=45\text{–}64$ から $n=3000$ まで離脱なし。比 `1.4145369960108`（$= \sqrt{2\cdot 3^7/(3^7-1)}$）、$\log_{10}(\min|x|) = -848 \sim -1556$。
  - $K=9$ ($\kappa=0.6408$, $n=1000$, 256 bit)：$n=41$ から $n=1000$ まで離脱なし。比 `1.414249488488316`（$= \sqrt{19683/9841}$）、$\log_{10}(\min|x|) = -435.25$。

### 2.5 A5：速報 I $K=3$ 7D 閉包生存帯 ＆ フル 54D 同時破れ（`runs/deferred_A5_rapidI_k3_54d/`）
- **$K=3$ 内部 7D 閉包（2,000 歩, 256/512 bit）**：
  - $\kappa=0.625, 0.630$: $y_{2000} = 5.35\times 10^{-840}, 1.13\times 10^{-849}$（崩壊）
  - $\kappa=0.634, 0.635, 0.640, 0.645, 0.650, 0.655, 0.656$: 全点で $y_{2000} = 0.6331078416$, $|Q|/|R| = 1.299038106 = 3\sqrt{3}/4$（生存）
  - $\kappa=0.660, 0.665$: $y_{2000} = 2.02\times 10^{-922}, 3.95\times 10^{-934}$（崩壊）
- **フル $54^3$ 同時破れ Verification O（`--antisym --sign-align`, $\kappa=0.64$, 2,000 歩）**：
  - $\tau=45$: `dc_y2/y1 = 0.0`, `L_y2/y1 = 0.510538`, `L_y3/y1 = 0.167737`, `matter_E = 0.835582`, `d(256,512) = 0.0`
  - $\tau=1000, 2000$: `dc = 0.0`, `L = 0.0`, `gauge_E = 0.142857 (1/7)`, `matter_E = 0.857143 (6/7)`, `d(256,512) = 3.21e-48`

### 2.6 A6：速報 J フル $114^3$ 有 Yukawa・$122^3$ 7変数閉包・境界走査（`runs/deferred_A6_rapidJ_114_122/`）
- **フル $114^3$ 有 Yukawa（`nz=6,318`）**：1 歩 4 変数閉包漏れ $1.215\times 10^{-15}$（float64 基底構成精度限界、`d(256,512) = 0.0`）。$\kappa=0.20, \tau=200$ では 256/512 bit ともに `eG = 1.0`（純ゲージ崩壊、`d = 0.0`）。
- **フル $122^3$ 7変数閉包（`nz=7,902`）**：1 歩 7 変数閉包漏れ $1.101\times 10^{-15}$（`d(256,512) = 0.0`）。
- **フル $114^3$ ($h=0$) 境界走査**：一般初期値 $(-0.17, 0.31, -0.23, 0)$ に対し $\kappa \in \{0.20, 0.35, 0.50, 0.58, 0.62, 0.64\}$ の全 6 点（$\tau=300$）で `eG = 1.0`（`d(256,512) = 0.0 \sim 4.57\times 10^{-40}`）。

### 2.7 補完 B1〜B5（`runs/deferred_B_supplement/`）
- **B1（セデニオン $S_{16}$, $\tau=1,000$）**：$\tau=10$ まで `d(256,512) = 0.0`、$\tau=100$ で `1.38e-24`、$\tau=500, 1000$ で `1.0`（512 bit は `(0,0,0)` が指数 `0` で支配的・他成分は 2 進指数 $-2.5\times 10^{235} \sim -9.7\times 10^{235}$、256 bit は別成分が支配的）。
- **B2（対称サンドイッチ $S(T)$）**：$\Lambda^3$ ($N=6$) 上で $\|S(T)+\mathrm{Tri}(T)\|/\|T\| = 4.55\times 10^{-78}$ (256 bit), $3.93\times 10^{-155}$ (512 bit)。$O_8$ 上で $S(O_8) = -6\,O_8$（相対誤差 `0.0`）。
- **B3（Part 4 ヒッグス摂動 $H + 0.16 P_{4,4}$, $\tau=1,000$）**：$\tau=40, 200, 1000$ すべてで $\|W_{1,2,3}(U)\| = 1.18902064$（3成分一致）、残余 8D 最大ノルム $3.27\times 10^{-16}$。
- **B4/B5（$R_0=1.592072$・MDS 監査）**：`O8 ⊗ O8 + 1e-4 * e_{0,1,0}` から $\tau=200$ で析出する $H$ は 256 bit と 512 bit で距離 `0.828` だけ内部位相・スロットが異なり、固定スロット `{4,5}` 読出しの $R_0$ は 256 bit で `0.0`、512 bit で `0.92494953`（float64 では `1.592072`）と変化する。

---

## 3. 生成スクリプト・データ一覧

- [run_and_analyze_deferred_A1_rapidE_e7.py](file:///Users/kiharahanakira/GitHub/ai-chat-logs-open/次元の生成構造/四元数と八元数の倍音・中心位相・波の広がり_20261204/unified_engine_v2/bigexp_v0_1/run_and_analyze_deferred_A1_rapidE_e7.py) / `runs/deferred_A1_rapidE_e7/summary_A1_rapidE_e7.json`
- [run_and_analyze_deferred_A2_part9_lock.py](file:///Users/kiharahanakira/GitHub/ai-chat-logs-open/次元の生成構造/四元数と八元数の倍音・中心位相・波の広がり_20261204/unified_engine_v2/bigexp_v0_1/run_and_analyze_deferred_A2_part9_lock.py) / `runs/deferred_A2_part9_lock/summary_A2_part9_lock.json`
- [run_and_analyze_deferred_A3_part10_cp.py](file:///Users/kiharahanakira/GitHub/ai-chat-logs-open/次元の生成構造/四元数と八元数の倍音・中心位相・波の広がり_20261204/unified_engine_v2/bigexp_v0_1/run_and_analyze_deferred_A3_part10_cp.py) / `runs/deferred_A3_part10_cp/summary_A3_part10_cp.json`
- [run_and_analyze_deferred_A4_rapidH_odd_shells.py](file:///Users/kiharahanakira/GitHub/ai-chat-logs-open/次元の生成構造/四元数と八元数の倍音・中心位相・波の広がり_20261204/unified_engine_v2/bigexp_v0_1/run_and_analyze_deferred_A4_rapidH_odd_shells.py) / `runs/deferred_A4_rapidH_odd_shells/summary_A4_rapidH_odd_shells.json`
- [run_and_analyze_deferred_A5_rapidI_k3_54d.py](file:///Users/kiharahanakira/GitHub/ai-chat-logs-open/次元の生成構造/四元数と八元数の倍音・中心位相・波の広がり_20261204/unified_engine_v2/bigexp_v0_1/run_and_analyze_deferred_A5_rapidI_k3_54d.py) / `runs/deferred_A5_rapidI_k3_54d/summary_A5_rapidI_k3_54d.json`
- [run_and_analyze_deferred_A6_rapidJ_114_122.py](file:///Users/kiharahanakira/GitHub/ai-chat-logs-open/次元の生成構造/四元数と八元数の倍音・中心位相・波の広がり_20261204/unified_engine_v2/bigexp_v0_1/run_and_analyze_deferred_A6_rapidJ_114_122.py) / `runs/deferred_A6_rapidJ_114_122/summary_A6_rapidJ_114_122.json`
- [run_and_analyze_deferred_B_supplement.py](file:///Users/kiharahanakira/GitHub/ai-chat-logs-open/次元の生成構造/四元数と八元数の倍音・中心位相・波の広がり_20261204/unified_engine_v2/bigexp_v0_1/run_and_analyze_deferred_B_supplement.py) / `runs/deferred_B_supplement/summary_B_supplement.json`
- [run_and_analyze_deferred_B_extra.py](file:///Users/kiharahanakira/GitHub/ai-chat-logs-open/次元の生成構造/四元数と八元数の倍音・中心位相・波の広がり_20261204/unified_engine_v2/bigexp_v0_1/run_and_analyze_deferred_B_extra.py) / `runs/deferred_B_supplement/summary_B_extra.json`
