# Re-Verification of the 3D Cubic Triangle-Loop Product Without Per-Step Norm Normalization Using an Unlimited-Exponent Multiprecision Engine, and Erratum Audit of 33 Prior Papers

**Author**: Noriaki Kihara (WF System Co., Ltd.)
**ORCID**: 0009-0004-6753-4020
**Date**: December 6, 2026 (v1.0, Erratum and Baseline Synthesis)
**Version DOI**: 10.5281/zenodo.24886184
**Concept DOI**: 10.5281/zenodo.24886183
**License**: CC BY 4.0
**Scope**: Re-verification of the 33 papers in the triangle-loop product $\mathrm{Tri}(T)$ series written between November 28 and December 3, 2026 (Rapid Reports 1–7, Integrated Paper, Parts II–XI, Second Synthesis, Rapid Reports A–K, Rapid A–F Synthesis, and Hexagon Papers 1–2) using a single unlimited-exponent multiprecision engine (`bigexp_v0_1`), separating computational aliases and invalid readings (in particular $xyzt$ spacetime labeling) from reproducible results. (Independent of the published Hexagon Paper 2, which remains valid.)
**Repository (engine, scripts, raw data, 17 diff-analysis reports, 24 figure files)**: `次元の生成構造/四元数と八元数の倍音・中心位相・波の広がり_20261204/unified_engine_v2/bigexp_v0_1/`

---

## Abstract

The triangle-loop product on a real third-order tensor $T \in \mathbb{R}^{N\times N\times N}$,
$$\mathrm{Tri}(T)_{ijk} = \sum_{p,q,r=0}^{N-1} T_{ipq}\, T_{qjr}\, T_{rpk} \tag{1}$$
is homogeneous of degree 3, so unscaled iteration grows or decays on a $3^\tau$ scale. Consequently, the numerical experiments in our 33 prior papers applied per-step Frobenius-norm division $U(\tau+1) = \mathrm{Tri}(U(\tau)) / \|\mathrm{Tri}(U(\tau))\|_F$ in IEEE 754 double precision (float64: 53-bit significand, minimum normal $2^{-1022}$).

Under this setup, (i) float64 roundoff and underflow, (ii) non-binary division error at every step, (iii) code-level artificial floors and fallback values (such as substituting $I/4$ when $\mathrm{tr} < 10^{-20}$), and (iv) dense-matrix SVD roundoff leakage outside the algebraic support were amplified by the cubic iteration, leading to computational aliases being misread as physical phenomena.

We abolish per-step norm division and re-verify the main experiments across $N=8$ (up to 100,000 steps), $N=27$, $N=64$ (up to 20,000 steps), and non-$N=64$ dimensions ($24^3, 45^3, 54^3, 114^3, 248^3\ E_8$) using a unified multiprecision engine (`bigexp_v0_1`) with unlimited integer exponents (GMP `mpf_t` significand $m$ and `mpz_t` exponent $e$), power-of-two scaling $k(\tau)$, two-precision comparison (256 bit vs. 512 bit), dynamic index extraction, and no artificial floors or fallbacks.

Three conclusions follow:
1. **Eight types of computational aliases identified**: In Part 6, the reported horizon entanglement disconnection ($\mathrm{purity}=0.25,\; S=0$) was caused by underflow plus an $I/4$ fallback; in 256/512 bit, $\mathrm{purity} = 1.0000000000$ and $S_{\mathrm{CHSH}} = 2.8284271247$ ($2\sqrt{2}$ to 10 digits) persist at $\tau=60$ (local exponent $-2.27\times 10^{17}$). In Rapid K, the "unmodified Case 2 thawed phase (S0–S5)" does not thaw through 20,000 steps in 256/512 bit and was triggered by float64 SVD roundoff leakage. In Part 8, the $\kappa=0.763$ lower edge was a float64 rounding floor. In Part 9, the 64D $\tau=800$ 2.08x resonance jump lies in a chaotic regime ($\lambda \approx 0.96/\text{step}$, float64 saturation at $\tau\approx 38$) and does not appear in unconstrained 256/512-bit runs. In Rapid 1, $S_{16}$ does not self-destruct at step 36, and the 448 real 1-cell zero defects of $O_8$ do not collapse to 8 cells at $\tau=150$ but split 336 (32-cell dominant) : 112 (48-cell dominant).
2. **Classification of 33 prior papers and cancellation of 5 papers**: Five papers whose core structure relies on $xyzt$ spacetime labeling or computational aliases (Part 2, Part 3, Part 5, Part 6, Rapid K) are marked **Cancelled (Retracted)**; 19 papers are marked **Needs Revision (Core Intact)**; and 9 papers (Rapid 3, 6, 7, Part 7, Rapid B, C, F, G, and published Hexagon Paper 2) are marked **Valid**.
3. **Out of scope**: This paper is restricted to correcting prior errors and fixing the verified baseline. The physical or mathematical meaning of the terms discarded by per-step norm normalization—the cumulative binary exponent $E(\tau)$ and the multi-tier structure inside doubly exponentially decaying sectors—is not analyzed here and is deferred to a separate paper.

---

## 1. Motivation and Problem Statement

Because $\mathrm{Tri}(c\,T) = c^3\,\mathrm{Tri}(T)$, raw iteration scales as $c^{3^\tau}$. Prior papers therefore iterated the normalized map
$$U(\tau+1) = \frac{\mathrm{Tri}(U(\tau))}{\|\mathrm{Tri}(U(\tau))\|_F} \tag{2}$$
in IEEE 754 float64. Four numerical and methodological defects arose from this setup:

1. **Exponent-range underflow**: Collapsed components decay doubly exponentially as $2^{-2^\tau}$. Float64 (minimum normal $2^{-1022}$) [E6] flushes them to 0.0 within ~15 steps, and even standard multiprecision libraries with fixed 64-bit signed exponents (`mp_exp_t`, e.g., MPFR [E2]) overflow the exponent after ~63 steps.
2. **Rounding-driven saddle escapes**: Most $\mathrm{Tri}$ crystals ($O_8$, $\varphi_8$, simple Lie algebras $f_G$, $J_{\mathrm{off}}$, 54D $U^*$) are saddle points with unstable multiplier $\mu > 1$. Float64 roundoff ($O(10^{-16})$) reaches $O(1)$ in $\tau \approx \log_\mu(10^{16})$ steps, producing spurious collapses, thaws, or resonances in chaotic and near-saddle regimes [E4, E5].
3. **Artificial floors, fallbacks, and hardcoded indices**: Substitutions such as $\mathrm{tr} < 10^{-20} \to I/4$ and fixed inner-index assumptions $\{4,5\}$ created apparent phase transitions.
4. **Invalid readout assumptions ($xyzt$ labeling)**: Early Part papers assigned physical spacetime coordinates $(t, x, y, z)$ or spatial distance $r = 5^d$ to fixed octonion basis indices or Hamming distance $d$. Combined with numerical aliases, these invalidated several papers as a whole.

---

## 2. Numerical Method: Unified Multiprecision Engine (`bigexp_v0_1`)

We implemented a single C++20 + GMP 6.3.0 [E3] engine, `tri_bigexp_mp_engine`, with four design rules:

1. **Unlimited integer exponent (`BigExpFloat`)**: Following the arbitrary-size integer exponent concept used in Arb (`arf_t` with `fmpz` exponent) [E1], every nonzero entry is stored as $(m, e) \mapsto m \cdot 2^e$ with normalized GMP `mpf_t` significand $0.5 \le |m| < 1$ and unbounded GMP `mpz_t` integer exponent $e$. This eliminates underflow even at $2^{-2^{100000}}$, overcoming fixed-width exponent limits [E2].
2. **Power-of-two scaling instead of norm division**: Square roots and non-binary norm divisions are removed. At each step, entries are shifted by an integer power $2^{k(\tau)}$ determined from the maximum exponent, and the cumulative integer exponent $E(\tau)$ is recorded. Power-of-two scaling introduces zero rounding error in binary floating-point representation [E6].
3. **Two-precision verification (256 bit vs. 512 bit)**: Following Clean Numerical Simulation (CNS) [E4] and high-precision dynamical systems verification [E5], every run is executed independently at 256 bit (~77 digits) and 512 bit (~154 digits). Agreement confirms precision-independent behavior; divergence in escape time or final branch identifies rounding-driven artifacts.
4. **Deterministic sparse parallelism and removal of ad-hoc code**: Contractions run deterministically over sparse nonzero lists on 10 threads, enabling 100,000 steps at $N=8$, 20,000 steps at $N=64$, and 512-bit verification of $N=248\ (E_8)$ within seconds to minutes. Artificial floors ($10^{-30}$), fallbacks ($I/4$), and hardcoded inner indices ($\{4,5\}$) are removed.

---

## 3. Re-Verification Results (Old Float64 vs. New v2.0)

Results below summarize our 17 diff-analysis reports (`bigexp_v0_1/reports/`).

### 3.1 $N=8$, Small Sizes, and 100,000-Step Runs (Rapid 1, Part 8, Rapid D, E)

- **Cayley–Dickson algebras and $S_{16}$**: One-step vanishing of $C_2$ and period-2 crystals of $H_4, O_8$ hold to 154 digits. By contrast, $S_{16}$ does not self-destruct at step 36; all 256 cells remain dominant at $\tau=100$ (256 vs. 512 bit agree to 24 digits, max relative diff $3.32\times 10^{-24}$).
- **$O_8$ real 1-cell zero defects (448 cases, $\tau=150$)**: While float64 reported 448/448 collapsing to 8 cells, v2.0 finds 0/448 collapsing to 8 cells and an exact 3:1 split—336 (32-cell dominant) : 112 (48-cell dominant)—matching identically at 256 and 512 bit (Fig. 1(a)). Because the 48-cell state grows roundoff by ~3x/step, float64 collapsed around $\tau\approx 65$.
- **Unlimited-exponent 100,000-step tracking**: In $N=8$ I1 (100,000 steps, 85.5 s) and $N=64$ C2 (20,000 steps, 179.7 s), maximum exponent bit-length reaches 99,817 bit and 19,977 bit respectively under $2^{-2^\tau}$ decay, with zero entries lost ($\mathrm{nz} = 128$ and $1,024$ preserved, Fig. 1(b)).
- **Rapid D and E**: $\varphi_8$ and the 100,000-step convergence $\phi_8 \to O_8$ ($d\sqrt{\tau} \to 0.2002$, theoretical 0.2025) agree at 256 and 512 bit. Rapid D §5 (`--antisym OFF` collapse) diverges between 256 and 512 bit (rounding-driven). For pure $O_8 + \eta e_{(1,2,4)}$, both precisions reach a rank-$[2,2,2]$ rotor rather than rank $(1,1,1)$.

![Fig. 1: (a) O8 real 1-cell zero defects (448 cases, τ=150): old float64 vs. new v2.0 (336:112 split); (b) unlimited-exponent tracking under 2^(-2^τ) decay to 100,000 steps (N=8) and 20,000 steps (N=64).](../figures/fig1_n8_defects_and_bigexp_decay_en.png)

### 3.2 $N=64$ Background $H$, Probes, Part 4, and Part 6 Collapse-Phase CHSH

- **Background $H$ (500 steps)**: The non-product singular value $\sigma_2 = 2.576\times 10^{-7}$ reproduces at both 256 and 512 bit. Collapse from the 3,072-cell 3-symmetric state shifts from $\tau\approx 180$ (256 bit) to $\tau\approx 340$ (512 bit), and the active inner pair flips between $\{4,5\}$ (256 bit) and $\{2,3\}$ (512 bit). All $\mathrm{nz}=8,192$ entries remain nonzero through $\tau=500$.
- **Rapid 3, 5, 6, 7**: Two-particle 1:1 coexistence ($E_0/E_1 = 1.0000000000$), WHT 3:3:1 spectrum, critical collapse interval $\epsilon_c \in (0.270, 0.275)$ (49-digit match), 4-class isotropic distortion (59-digit match), Hurwitz 4-level ratios (0, 1.000000, 2.988040, 6.682017; 63-digit match), and chiral splitting are confirmed. However, post-collapse far sites remain nonzero ($\mathrm{nz}=576$, relative exponent $-7.96\times 10^{16}$ at $\tau=60$).
- **Part 6 [SC-5b] reversal (Fig. 2(a))**: The reported discontinuity ($\mathrm{purity}: 1.0 \to 0.25,\; S_{\mathrm{CHSH}}: 2.828 \to 0$) was caused by float64 underflow plus the $\mathrm{tr}<10^{-20} \to I/4$ fallback. Without it, at $\epsilon=0.280, \tau=60$ (local exponent $-2.27\times 10^{17}$), $\mathrm{purity} = 1.0000000000$ and $S_{\mathrm{CHSH}} = 2.8284271247$ ($2\sqrt{2}$ to 10 digits) persist.
- **Part 4 transient decay (Fig. 2(b)) and Part 5/6 spin-2 sign flip**: $\|W_1(U)\|$ decays monotonically from $\tau=10$ through $\tau=200$ (8-digit 256/512 match; $\tau=40$ is not steady). The spin-2 ($\sigma_x$) phase shift $\delta\theta$ reverses sign between background $H(\tau=400)$ and $H(\tau=500)$ ($-0.00278 \leftrightarrow +0.00288$ at $\tau=2$; $+2.408 \leftrightarrow -2.577$ at $\tau=10$).

![Fig. 2: (a) Part 6 [SC-5b]: old float64 (I/4 fallback bug) vs. new v2.0 (S=2√2 and purity=1 persist); (b) Part 4 Higgs action ||W_1(U)|| monotonic decay through τ=200.](../figures/fig2_n64_part6_chsh_and_part4_decay_en.png)

### 3.3 Part 8, Part 9, and Part 10: Rounding Floor and Chaotic Saturation

- **Part 8 (Fig. 3(a))**: Unseeded $O_8$ converges to $O_8^*$ inside the 64-cell subspace with $\kappa_c = 5/6$, but with a $10^{-5}$ seed outside 64 cells, trajectories escape $O_8^*$ for all $\kappa \in [0.20, 0.90]$. The $\kappa=0.763$ lower edge was a float64 rounding floor.
- **Part 9 full 64D (Fig. 3(b))**: For $\kappa \in \{0.6340, 0.6395, 0.6440\}$ (200 steps), all three points lie on the same chaotic plateau (mean effective norm 0.123–0.127) with no 2.08x jump at $\kappa=0.6395$. At all three $\kappa$, 256 bit and 512 bit diverge at $\tau = 185\text{–}186$ ($\lambda \approx 0.96/\text{step}$), implying float64 saturation by $\tau \approx 38$. This also removes the basis for the Part 10 double constraint and Part 11 0.23% triple-constraint window.
- **Part 7 and Part 10 ($N=27\ J_3(\mathbb{O})$)**: Part 7's $J_{\mathrm{off}}$ fixed point (512-bit distance $9.21\times 10^{-87}$) and full $J$ diagonal collapse (27 dominant cells) are confirmed. In Part 10 [GEN-0], unseeded $J_{\mathrm{off}}$ stays fixed for all tested $\kappa$ (distance $0 \text{ to } 10^{-87}$); the float64 $1/12, 1/6$ transitions were rounding-driven.

![Fig. 3: (a) Part 8 unseeded vs. seeded O8* distance (κ=0.763 was a float64 rounding floor); (b) Part 9 full-64D effective Tri norm trajectories (no 2.08x jump; λ≈0.96 chaotic plateau).](../figures/fig3_part8_kappa_and_part9_64d_chaos_en.png)

### 3.4 $N=64$ Case 1, Case 2, and Rapid K (20,000-Step Runs)

- **Case 1**: Exact direct-product initial data remains rank 1 ($\sigma_2 \sim 10^{-16}$) through $\tau=100$ at 256 and 512 bit; the rank 1→2→4 transitions of Rapid 2 and 4 were float64 roundoff artifacts.
- **Natural Case 2 (C1) vs. Explicit Rational Seed (C2) to 20,000 steps (Fig. 4)**:
  - Natural Case 2 (C1, $\mathrm{nz}=512$, retaining $\sigma_2 = 2.576\times 10^{-7}$) stays isotropic ($t^2=0.125$, top-3 eigenvalues $[0.125, 0.125, 0.125]$, effective norm $3/64$) through $\tau=20,000$ at both 256 and 512 bit. Thus Rapid K's "unmodified thawed phase S0–S5" was triggered by float64 SVD roundoff leakage.
  - With an explicit off-support seed $+1/10000$ (C2, $\mathrm{nz}=513$), both precisions agree to 8 digits at $\tau=100$ on a 1+3 quaternion condensation (256 dominant cells, $x^2/\mathrm{im}=1.000000$, $|e_3\cdot v_3|^2=1.000000$, $W^2=0.0$, effective norm $1/8$). The subsequent collapse (256→64 cells) is rounding-driven: 256 bit exits by $\tau=200$ to $[0.333, 0.333, 0.169]$, whereas 512 bit holds the plateau at $\tau=200$ and later lands on $[0.503, 0, 0]$, with no further transitions through $\tau=20,000$.

![Fig. 4: (a) N=64 Case 2 / Rapid K 20,000-step trajectories (C1 unthawed; C2 stage-2 split is precision-dependent); (b) outer Gram top-3 eigenvalues showing 256 vs. 512-bit branch split.](../figures/fig4_n64_case2_rapidK_20000_en.png)

### 3.5 Non-$N=64$ Series ($248^3\ E_8$, GUT Cascade, $54^3$, $114^3$)

- **154-digit crystal verification (Fig. 5(a))**: Constructed at 600 bit, $SU(2), SU(3), SU(5), SO(10)$, full $248^3\ E_8$ ($\mathrm{nz}=30,624$, 2.7 s/step, error $2.61\times 10^{-154}$), 54D $U^*$ ($\lambda=+8/5$, error $1.82\times 10^{-154}$), and full $114^3$ rational closure (error $1.79\times 10^{-154}$, leak $3.56\times 10^{-155}$) hold to 77 digits (256 bit) and 154 digits (512 bit).
- **Rapid C GUT cascade (5,000 steps)**: Under `--antisym OFF`, 2-component rotor collapse delays linearly with precision bits (rounding-driven). Under `--antisym ON`, $SU(3), SU(5), SO(10)$ all converge to $SU(2)$ ($1/6$) by 5,000 steps.
- **Full $54^3$ and $114^3$ long runs (Fig. 5(b))**: At 54D ($\kappa=0.64$, 3-gen perturbation, `--antisym ON`, 2,000 steps), both precisions settle on a coexistence crystal with energy ratio $\mathrm{gauge}^2 : \mathrm{gen}_1^2 = 1 : 6$ ($\mathrm{gauge}=1/\sqrt{7},\; \mathrm{gen}_1=\sqrt{6/7}$). At $\kappa=0.70$, 256 bit stays on the 1:6 branch while 512 bit collapses to pure gauge. Likewise, in full $114^3$ ($\kappa=0.64, h=0$, 1,000 steps), 256 bit retains the $\mathbf{5}$ sector while 512 bit collapses to pure gauge by $\tau=1,000$.

![Fig. 5: (a) 256/512-bit crystal verification across SU(3), SU(5), SO(10), 54D U*, 114D closure, and 248D E8; (b) full 54D and 114D long runs showing the 1:6 crystal and 256 vs. 512-bit basin split.](../figures/fig5_nonN64_lie_54d_114d_en.png)

---

## 4. Eight Types of Computational Aliases

| Type | Mechanism | Misread Examples | Measured v2.0 Result |
| :--- | :--- | :--- | :--- |
| **1. Underflow cutoff** | $2^{-2^\tau} < 2^{-1022}$ flushes to 0.0 | Rapid 1 $N=64$ separation, Rapid 5 / Part 3 $R_{\mathrm{loc}}\to 0$, Rapid H odd shells $4.9\times 10^{-324}$ | Nonzero support preserved ($\mathrm{nz}=576, 8192$; max exp 99,817 bit) |
| **2. Code fallback** | Artificial substitution on near-zero trace | **Part 6 [SC-5b]** $\mathrm{purity}=0.25\ (I/4),\; S=0$ | **$\mathrm{purity}=1.0,\; S=2\sqrt{2}$** persists in collapse |
| **3. SVD / dense roundoff leak** | $O(10^{-16})$ leak into zero support | Rapid 2/4 **Case 1**, Rapid 2 / **Rapid K Case 2** | Case 1 stays rank 1; natural Case 2 **unthawed to 20,000 steps** |
| **4. Saddle roundoff escape** | Unstable mode grows from roundoff | $S_{16}$, $O_8$ real 8-cell, Part 10 $J_{\mathrm{off}}$, Rapid D §5, C2 stage 2 | $O_8$ real splits **336:112**; $J_{\mathrm{off}}$ fixed; C2 stage 2 precision-dependent |
| **5. Rounding-floor boundary** | Roundoff floor mimics stability edge | **Part 8/9** $\kappa=0.763$ gluon window | $O_8^*$ is a saddle for $\kappa\in[0.2, 0.9]$ |
| **6. Chaotic-saturation resonance** | $\lambda\approx 0.96$ saturates float64 at $\tau\approx 38$ | **Part 9** 64D $\tau=800$ 2.08x jump → Part 10/11 locks | Flat chaotic plateau 0.123–0.127 (no jump) |
| **7. Near-bifurcation basin split** | 256 bit and 512 bit fall into different basins | **Rapid H/I** 54D $\kappa=0.70$, **Rapid J** 114D $\kappa=0.64$ | 256 bit retains matter; 512 bit collapses to pure gauge |
| **8. Phase / transient / fixed index** | Instantaneous or transient values read as universal | **Part 4** $\tau=40$ steady, **Part 5/6** spin-2 sign, $\{4,5\}$ | Part 4 decays monotonically; spin-2 flips sign with $H$ phase |

---

## 5. Classification of 33 Prior Papers and Cancellation of 5 Papers

Based on our paper-by-paper audit ([全33論文_統一多倍長エンジンv2_0精読監査およびキャンセル仕分け一覧.md](file:///Users/kiharahanakira/GitHub/ai-chat-logs-open/次元の生成構造/四元数と八元数の倍音・中心位相・波の広がり_20261204/unified_engine_v2/bigexp_v0_1/reports/全33論文_統一多倍長エンジンv2_0精読監査およびキャンセル仕分け一覧.md)), the 33 prior papers are classified as follows (Fig. 6).

![Fig. 6: (a) Chronological classification map of all 33 prior papers (S1–RK); (b) breakdown by series group.](../figures/fig6_33papers_audit_summary_en.png)

### 5.1 Cancelled (Retracted): 5 Papers
1. **Part 2**: No new $\mathrm{Tri}$ dynamics; relies on fixed-basis 3D spatial labeling and inherited S5/spin-2 artifacts.
2. **Part 3**: Primary source of $xyzt$ labeling; $R_{\mathrm{loc}}\to 0$ is a float64 underflow artifact.
3. **Part 5**: Hamming-distance $1/r$ and inverted light-cone misreadings plus background-phase sign flip of spin-2 $g_{00}$ (only the 5D×4D/6D closure algorithm is salvageable).
4. **Part 6**: [SC-5b] is an $I/4$ fallback + underflow artifact ($S=2\sqrt{2}, \mathrm{purity}=1$ persist), plus spin-2 sign flip, SC-3 non-reproduction, and invalid spatial Bell labeling.
5. **Rapid K**: Its foundation ("unmodified Case 2 thawed phase S0–S5") does not thaw through 20,000 steps (float64 SVD roundoff leakage), invalidating the 3-layer spacetime emergence framework built on it.

### 5.2 Valid: 9 Papers
Rapid 3, Rapid 6, Rapid 7, Part 7, Rapid B, Rapid C, Rapid F, Rapid G, and published Hexagon Paper 2 (DOI: 10.5281/zenodo.24734462).

### 5.3 Needs Revision (Core Intact): 19 Papers
Rapid 1, Rapid 2 (§4 Case 1/2 retracted), Rapid 4, Rapid 5, Integrated Paper, Parts 4, 8, 9, 10, 11, Second Synthesis (11/30), Rapid A, D, E, A–F Synthesis, Hexagon Paper 1 (unpublished draft superseded by Hexagon 2), Rapid H, I, J.

### 5.4 Verified Baseline
The results confirmed at 256/512 bit without per-step norm division are:
1. **Hurwitz/Clifford selection and matrix-sandwich structure**: $C_2$ vanishing, $H_4/O_8$ period 2, $S_{16}$ 100-step survival, and the **336 : 112** split of $O_8$ real and imaginary 1-cell zero defects.
2. **154-digit crystal theorems**: 248D $E_8$ ($\mathrm{Tri}(f)=-15f$), 54D $U^*$ ($\lambda=+8/5$), 114D rational closure, $SU(2)$ endpoint in $\Lambda^3$, $J_3(\mathbb{O})$ $J_{\mathrm{off}}$ fixed point, and Hexagon Paper 2 Proposition 11.1.
3. **$N=64$ background $H$ invariants**: $\sigma_2=2.576\times 10^{-7}$, two-particle 1:1 coexistence, WHT 3:3:1, Hurwitz 4-level ratios, critical collapse interval $\epsilon_c\in(0.270, 0.275)$, 1+3 quaternion condensation from explicit seed C2 ($x^2/\mathrm{im}=1.0, W^2=0.0$), and collapse-phase persistence of $\mathrm{purity}=1, S=2\sqrt{2}$.

---

## 6. Out of Scope and Future Work

This paper restricts itself to correcting errors in the 33 prior papers and fixing the verified baseline without per-step norm normalization. What physical or mathematical structures are encoded in the terms previously discarded by per-step norm normalization—the cumulative binary exponent $E(\tau)$ and the internal structure of doubly exponentially decaying sectors—is left for a dedicated future paper.

---

## Appendix: Deferred Verification Candidates (Not Yet Executed)

Figures 1–6 use only existing saved v2.0 data. The following items require new runs and are deferred pending instruction:
1. Rapid E §6 E7 matched initial condition ($\phi_8 + 0.1(O_8-\phi_8) + \eta P_{V_5^\perp}(e_{1,2,4})$) at 256/512 bit.
2. Part 9 64D with SITE lock enabled, and 10D closure Farey windows ($\tau=2000$) at 256/512 bit.
3. Part 10 seeded [GEN-1]/[GEN-3] ($J_{\mathrm{off}} + P_u/P_d$) at 256/512 bit.
4. Rapid H odd-shell $O_8^{\otimes K}$ ($K=3,5,7,9$) plateau lifetime without $4.9\times 10^{-324}$ underflow (3,000 steps).
5. Rapid I $K=3$ 7D closure survival band and full-54D simultaneous breaking (2,000 steps, 256/512 bit).
6. Rapid J full $114^3$ with Yukawa ($h\neq 0$) and 122D 1-step closure at 512 bit.
7. Supplementary checks: $S_{16}$ to $\tau=1000$, Rapid 5 discrete curvature, Part 4 $\|W_1(U)\|$ to $\tau=1000+$, symmetric sandwich $S(T)$ in v2.0, and 11/30 Synthesis vacuum radius $R_0=1.592072$ / 16-vertex MDS sign flip.

---

## 7. References

### 7.1 External References (Numerical Methodology, Multiprecision, and Floating-Point Foundations)

- **[E1]** F. Johansson, *"Arb: Efficient Arbitrary-Precision Midpoint-Radius Interval Arithmetic"*, *IEEE Transactions on Computers*, Vol. 66, No. 8, pp. 1281–1292 (2017). DOI: 10.1109/TC.2017.2690633
- **[E2]** L. Fousse, G. Hanrot, V. Lefèvre, P. Pélissier, and P. Zimmermann, *"MPFR: A Multiple-Precision Binary Floating-Point Library with Correct Rounding"*, *ACM Transactions on Mathematical Software (TOMS)*, Vol. 33, Issue 2, Article 13 (2007). DOI: 10.1145/1236463.1236468
- **[E3]** T. Granlund and the GMP Development Team, *GNU MP: The GNU Multiple Precision Arithmetic Library (Version 6.3.0)* (2023). https://gmplib.org/
- **[E4]** S. Liao, *"On the reliability of computed chaotic solutions of non-linear differential equations"*, *Tellus A: Dynamic Meteorology and Oceanography*, Vol. 61, Issue 4, pp. 550–564 (2009). DOI: 10.1111/j.1600-0870.2009.00402.x
- **[E5]** D. H. Bailey, R. Barrio, and J. M. Borwein, *"High-precision computation: Mathematical physics and dynamics"*, *Applied Mathematics and Computation*, Vol. 218, Issue 20, pp. 10106–10121 (2012). DOI: 10.1016/j.amc.2012.03.087
- **[E6]** D. Goldberg, *"What Every Computer Scientist Should Know About Floating-Point Arithmetic"*, *ACM Computing Surveys*, Vol. 23, No. 1, pp. 5–48 (1991). DOI: 10.1145/103162.103163 (and IEEE Std 754-2019)

### 7.2 Self-Citations (Published DOIs of the 33 Re-Verified Prior Papers)

- **[S1]–[S7]** N. Kihara, *3D Cubic Triangle-Loop Product Series, Rapid Reports 1–7*, Zenodo (2026-11-28):
  - Rapid 1: 10.5281/zenodo.24614040 / Rapid 2: 10.5281/zenodo.24618400 / Rapid 3: 10.5281/zenodo.24619357 / Rapid 4: 10.5281/zenodo.24620262 / Rapid 5: 10.5281/zenodo.24621139 / Rapid 6: 10.5281/zenodo.24621454 / Rapid 7: 10.5281/zenodo.24621788
- **[P1]–[P11]** N. Kihara, *Integrated Paper (Part I) and Parts II–XI*, Zenodo (2026-11-28–29):
  - Integrated: 10.5281/zenodo.24622201 / Part II [Cancelled]: 10.5281/zenodo.24622566 / Part III [Cancelled]: 10.5281/zenodo.24625962 / Part IV: 10.5281/zenodo.24626592 / Part V [Cancelled]: 10.5281/zenodo.24627519 / Part VI [Cancelled]: 10.5281/zenodo.24628297 / Part VII: 10.5281/zenodo.24628776 / Part VIII: 10.5281/zenodo.24638935 / Part IX: 10.5281/zenodo.24639626 / Part X: 10.5281/zenodo.24640131 / Part XI: 10.5281/zenodo.24640678
- **[Syn]** N. Kihara, *Synthesis of Unified Structures and Self-Review Audit of 18 Prior Papers*, Zenodo (2026-11-30), Concept DOI: 10.5281/zenodo.24667653.
- **[RA]–[RK]** N. Kihara, *Rapid Reports A–K and Rapid A–F Synthesis*, Zenodo (2026-11-30–12-03):
  - Rapid A: 10.5281/zenodo.24672927 / Rapid B: 10.5281/zenodo.24672929 / Rapid C: 10.5281/zenodo.24675249 / Rapid D: 10.5281/zenodo.24688105 / Rapid E: 10.5281/zenodo.24704977 / Rapid F: 10.5281/zenodo.24704979 / A–F Synthesis: 10.5281/zenodo.24706118 / Rapid G: 10.5281/zenodo.24714296 / Rapid H: 10.5281/zenodo.24749426 / Rapid I: 10.5281/zenodo.24753057 / Rapid J: 10.5281/zenodo.24766801 / Rapid K [Cancelled]: 10.5281/zenodo.24784349
- **[Hex2]** N. Kihara, *"Symmetry Required by Attraction: Saddle-Type Singularities of the Triangle-Loop Tensor Map and the Necessary Junction of Lie Theory, the Golden Field and the Octonions"* (Hexagon submission v1.0/v1.1), Zenodo (2026-12-02), Version DOI: 10.5281/zenodo.24734462 (Confirmed Valid).
