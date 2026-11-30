# Synthesis of Unified Structures in the 3D Cubic Triangle-Loop Product and Self-Review Audit of 18 Prior Papers
## ― Established Backbone via State-Equals-Action and Built-in Gauge, Readout Framing of the Standard Model and Gravity, Explicit Retraction of $(x,y,z,t)$ Readout with Fundamental Difficulties, and Appendix Audit (Rapid Reports 1–7 and Parts I–XI) ―

**Author:** Noriaki Kihara (WF System Co., Ltd.)
**ORCID:** 0009-0004-6753-4020
**Date:** November 30, 2026
**Version DOI:** 10.5281/zenodo.24667654
**Concept DOI:** 10.5281/zenodo.24667653
**Scope & Role:** Second synthesis paper (new baseline reference) reorganizing the entire Triangle-Loop Product series (Rapid Reports 1–7 [S1–S7] and Parts I–XI [P1–P11], 18 papers in total). The 18 prior papers are preserved unaltered as an intellectual record. Here we strictly separate (Part I) intact mathematical and numerical facts, (Part II) new perspectives and hypotheses pending verification, and (Part III) explicit retractions, fundamental difficulties, and errata, followed by **Appendices A and B** providing a paper-by-paper self-review and master audit ledger of all 18 papers.

---

## Abstract

The Triangle-Loop Product series investigates the emergence of physical structures from a real rank-3 tensor iteration without assuming background spacetime, an external action, quantum axioms, or random numbers:
$$\mathrm{Tri}(T)_{ijk} = \sum_{p,q,r} T_{ipq} T_{qjr} T_{rpk}, \qquad T(\tau+1) = \frac{\mathrm{Tri}(T(\tau))}{\|\mathrm{Tri}(T(\tau))\|_F}. \tag{1}$$
Across 18 papers [S1–S7, P1–P11], extensive algebraic and numerical results have accumulated, while misreadings regarding spacetime $(x,y,z,t)$ readout and several mathematical/implementation errors also propagated across installments. Following the research discipline established in [K0] (§11–§14), this synthesis reorganizes our current standing into three confidence-stratified parts:

1. **[ESTABLISHED] Intact Mathematical and Numerical Backbone Independent of $(x,y,z,t)$ Readout (Part I):** The minimal operation $\mathrm{Tri}(T)$ unifies **state $=$ action** and selects only $\mathbb{H}$ and $\mathbb{O}$ as exact period-2 crystals from Hurwitz multiplication tables ($\mathbb{C}$ vanishes in one step). From the $O_8 \otimes O_8$ phase transition (which passes the 2026-10-21 falsification criterion [K9] with a constant-rate expansion stage), a self-healing direct-product background state $H = O_8 \otimes M_8$ precipitates, exhibiting an isotropic fixed curvature radius in exact vacuum: $\left|\sum_{C=0}^7 z_C^2\right| = \sum |z_C|^2 = R_0^2 = 2.534693$ (ratio `1.000000`, $R_0 = 1.592072$ stationary to 6 digits). Furthermore, $O(64)$ covariance and $L^2$ uniqueness, spontaneous local complex structure $J$, $Spin(8)$ triality, CAR `1:3:3:1`, $G_2 \supset SO(4)$ 100%:0% chiral separation [P4], the 24D $J_{\mathrm{off}}$ exact crystal with $F_4 \supset SO(8) \supset G_2 \supset SU(3)_C$ three-generation triality [P7], the **$\mathrm{Tri}(f) = -\frac{h^\vee}{2}f$ exact crystal theorem across 10 Lie algebras including all 5 exceptional groups** [P9, P11], selective spontaneous symmetry breaking of 248D $E_8$ via the universal spectrum $[7/5, 14/15, 0,0,0]$ [P11], 10D Farey Arnold tongues [P9], and the 5D$\times$4D exact closure engine [P5] all hold at machine precision independently of spacetime coordinate readout.
2. **[HYPOTHESIS / PENDING] Built-in Gauge, Standard Model Approximation, and Phase 2 Framing (Part II):** Because the vacuum state $H$ natively carries a fixed isotropic radius $R_0$ (circumference $2\pi R_0$), distances (viewing angles) can be read without introducing an external observer, offering a structural resolution of the quantum measurement problem. In $\mathrm{Tri}(H + \epsilon P)$, the cross-term $H^2 P$ forms isosceles triangles with the fixed background gauge for automatic distance readout, while $H P^2$ modifies the background gauge spacing itself (gravity as back-reaction on a state that serves as the ruler). The Standard Model is framed as a weak-curvature uniform-gauge approximation absorbing local spacing variations into vertex weights (running couplings). Phase 2 assumptions ($\kappa_1, \kappa_2$, `SITE`/`SECTOR-LOCK`), the 14th Thought Experiment (window-edge slips), and logarithmic re-reading of $\kappa=1$ data are organized.
3. **[RETRACTED / FUNDAMENTAL DIFFICULTIES] Explicit Retraction of $(x,y,z,t)$ Readout and Errata (Part III):** Claims in Part III [P3] and neighboring papers that $(x,y,z,t)$ readout has been closed—as well as interpretations treating outer $O_8$ indices as spatial lattice sites (including the $1/r$ claim in Part V)—are **explicitly retracted**. Rather than a mere implementation gap, $(x,y,z,t)$ readout faces **four fundamental difficulties**: (a) the chasm between initial-value evolution in General Relativity and the self-consistent inverse problem of reconstructing geometry from light-cone relations, (b) the absence of a consensus general solution even in the dedicated literature (Stoica 2016, Causal Set Theory, Boundary Light Observation Sets), (c) partial projection (non-1:1 mapping, $S^3 = S^3$ vs. collapse to $S^1$) compounded by the loss of an external observer reference due to the built-in gauge, and (d) diversity of local phase-space dimensions, radii $R$, and centers. Accordingly, $(x,y,z,t)$ readout is formally deferred. Concrete bugs and formula errors (E1–E4, $4\times$ $SU(3)$ Casimir normalization mismatch) are corrected, and **Appendices A and B** archive the complete 18-paper self-review and audit ledger.

---

## 1. Introduction: Purpose, Research Discipline, and Four-Tier Qualification

### 1.1 Why a Second Synthesis Paper and 18-Paper Self-Review Are Needed
Guided by the project design charter [K0] (2026-09-20), the crystallization inflation predictions [K9] (10-21), the complex-number/exponent audit [K10] (10-23), and projection-axis covariance [K13] (11-16), the Triangle-Loop Product series produced 18 papers [S1–S7, P1–P11]. Only one synthesis paper (Part I [P1], covering Rapid Reports 1–7) had been written prior to this work. To provide a clean baseline for subsequent installments without rewriting historical records, this paper separates what stands solidly at machine precision from hypotheses and explicit retractions.

### 1.2 Four-Tier Qualification Standard
Every claim in this paper is strictly classified as:

| Label | Meaning |
| :--- | :--- |
| **[KNOWN]** | Established theorems, definitions, or experimental values in mathematics and physics. |
| **[ESTABLISHED]** | Deterministic (random-free, machine-precision) numerical or algebraic facts of this series that do not depend on $(x,y,z,t)$ coordinate readout. |
| **[HYPOTHESIS / PENDING]** | New physical interpretations, structural framings, or Phase 2 extensions requiring future verification; never promoted to established fact. |
| **[RETRACTED / FUNDAMENTAL DIFFICULTIES]** | Claims explicitly withdrawn due to errors, bugs, or overreach in the 18 prior papers, and open problems formally deferred due to fundamental mathematical difficulties. |

---

# Part I: Intact Mathematical and Numerical Facts (High Confidence)

All results in Part I hold strictly as algebraic theorems or deterministic numerical facts, independent of any $(x,y,z,t)$ coordinate readout.

## 2. Minimal Operation $\mathrm{Tri}(T)$, State $=$ Action, Hurwitz Selection, and Vacuum Fixed Radius $R_0$ [ESTABLISHED]

### 2.1 Uniqueness of $\mathrm{Tri}(T)$ and State $=$ Action
For a nameless real rank-3 tensor $T \in \mathbb{R}^{N\times N\times N}$, requiring self-interaction, $O(N)$ covariance, minimal nonlinearity ($k=3$ factors), and symmetric treatment of all three factors (one external leg, two contracted internal legs) uniquely selects the triangle-loop contraction $\mathrm{Tri}(T)_{ijk} = \sum_{p,q,r} T_{ipq} T_{qjr} T_{rpk}$ [S1, P1].
- **State $=$ Action:** Unlike conventional formulations requiring separate arrays for states and operators, $T$ simultaneously represents the state and the interaction rule.
- **Cubic Homogeneity:** Because $\mathrm{Tri}(cT) = c^3 \mathrm{Tri}(T)$, global Frobenius normalization $T \mapsto \mathrm{Tri}(T)/\|\mathrm{Tri}(T)\|_F$ acts solely as a uniform origin shift in $\ln A$, leaving all amplitude ratios invariant [S1, P3].

### 2.2 Hurwitz Algebra Selection and Passing the 10/21 Falsification Criterion
Exact period-2 crystal selection from multiplication tables $f_{abc}$ ([S1], correcting Part I Abstract erratum E2):
- **Exact period-2 crystals:** Only quaternions $\mathbb{H}\;(N=4)$ and octonions $\mathbb{O}\;(N=8)$.
- **Non-crystals:** Complex numbers $\mathbb{C}\;(N=2)$ vanish in one step ($\mathrm{Tri}(\mathbb{C}) = 0$), and sedenions $\mathbb{S}\;(N=16)$ self-destruct. ($\mathbb{C}$ instead survives as the exact 8-cell remnant $z_j' = (z_0^2+z_1^2)z_j$ after defect melting of $O_8$ [S1].)
- **Passing the 10/21 falsification test [K9]:** Under a small defect in $O_8 \otimes O_8\;(N=64)$, the logarithmic edge ratio $\ln(L_1/L_3)$ of melting background triangles grows at a constant rate of $\approx 1.82\text{ e-fold/step}$ over $\tau = 36\text{–}69$ (followed by a double-exponential terminal phase hitting the float64 floor `687.5` at $\tau=75$), passing the pre-registered criterion of a sustained expansion ratio strictly above 1 (whether the multiplier equals 3 remains open pending a mapping between block count and viewing angle $\rho$).

### 2.3 Self-Healing Background $H = O_8 \otimes M_8$, Vacuum Fixed Radius $R_0$, and Simplex Bipartition
The 512-cell state $H = O_8 \otimes M_8$ ($\|P\| = 0.046873$, 7-digit SVD direct product) precipitated from $O_8 \otimes O_8$ satisfies [S1, S2, S3, S5]:
1. **Self-healing and elasticity:** Repels $+0.1$ perturbations in zero regions to $10^{-165}$ in 5 steps and heals single-cell holes in 1 step [S2]. Outer $SO(3)$ antisymmetric rotations are strictly flat ($|\lambda|=1.000$), while symmetric stretch/metric deformations relax strictly as $(1/3)^\tau$ [S3]. Two localized probes coexist at exact 1:1 ratio via $H$ [S3].
2. **4-stage doubling entanglement cascade:** Up to $\tau = 10{,}000$, Layer 3 (single complex-structure lock, rank 2) and Layer 4 (triple outer product $a_i b_j c_k \times$ Bell pair, rank 4) are analytically proven (Cases 1 and 2 traverse all 4 stages; Case 3 halts at Layer 3 [S2]).
3. **Vacuum fixed curvature radius $R_0$ (verified 2026-11-29):** Projecting each outer axis $C = 0\dots 7$ onto the inner $\{4,5\}$ complex plane gives $z_C$ with isotropic magnitude $|z_C| = 0.562882$ (max deviation `3.33e-07`) and
   $$\left|\sum_{C=0}^7 z_C^2\right| = \sum_{C=0}^7 |z_C|^2 = R_0^2 = \mathbf{2.534693} \quad (\text{ratio } = \mathbf{1.000000},\;\; R_0 = \mathbf{1.592072}), \tag{2}$$
   where $R_0$ remains stationary to 6 digits across $\tau = 0 \to 4$ while only the global phase $\arg(\sum z_C^2)$ rotates.
4. **4-class distortion and critical collapse:** Under localized probe P4 ($\delta_{000}\otimes M_8, \epsilon=0.16, \tau=40$), the 64 background edges split into 4 classes (`1.3248`, `1.0719`, `1.0123`, `1.0000`, isotropic across 7 directions to 7 digits), undergoing a first-order collapse `nz: 576 -> 16`, $\|P\| \to 1/2$ at $\epsilon_c \in (0.270, 0.275)$ (matching $A=1$ to 6 digits) [S5]. Background edge phases remain synchronized within $|\Delta\theta| < 10^{-9}\text{ rad}$ in the weak-coupling coexistence phase [S5].
5. **Simplex & bipartite structure (verified 2026-11-29):** The bare crystal $O_8$ (8 vertices) is an exact 7-simplex (28 equal edges, MDS Gram matrix `pos=7, neg=0`). In contrast, $H = O_8 \otimes M_8$ has `32/64` active vertices split into two disjoint 16-vertex layers: state vertices ($i,k$: $O_8\times\{4,5\}$) and operator/relation vertices ($j$: $O_8\times\{0,1\}$), with zero overlap. Restricted to the 16 state vertices with contracted edge weights $W_{ik} = \sqrt{\sum_j T_{ijk}^2}$, MDS gives a Euclidean 15-simplex (`pos=15, neg=0`) for $D = W_{ik}$, flipping to Lorentzian signature $(14, 1)$ for logarithmic distance $D = -\ln W_{ik}$ (`tri_loop_simplex_gram_audit_v0.py`).

---

## 3. Exact Algebraic Backbone of Quantum, Gauge, Parity, and Three Generations [ESTABLISHED]

1. **$O(64)$ covariance, $L^2$ uniqueness, and spontaneous complex structure $J$** [S4]: $\mathrm{Tri}$ is $O(64)$-covariant (error `8.84e-16`), with $p=2$ as the unique rotationally invariant $L^p$ norm (deviation `2.22e-16`). A local complex structure $\mathbb{C}$ ($M_8$) emerges spontaneously from real arrays (anisotropy $10^{-16}$). The formal 4$\times$4 density matrix $\rho_{AB}$ on indices 1 and 3 of $H$ satisfies purity `1.0000` and $S_{\mathrm{CHSH}} = 2.828358 \approx 2\sqrt{2}$, restoring product-state perturbations within 3 steps [P6] (structurally identical to Q2 in [S4]).
2. **$Spin(8)$ Triality, CAR `1:3:3:1`, and chiral asymmetry** [S7]: 28D triality-invariant kernel (`8.93e-16`), $2\pi$ rotation sign flip $R_v = +I$ vs. $R_s = R_c = -I$ (spin-$1/2$), left-multiplication $Cl_6$/CAR algebra (`0.000e+00`) yielding $SU(3)$-commuting charge $Q=N/3$ in `1:3:3:1`, and $-1.41\%$ splitting under $M_8 \leftrightarrow M_8^T$ (invariant under simultaneous background-probe reflection [P4]). (External $i$ in CAR [E3] and the $4\times$ Casimir normalization mismatch are noted in Section 8.)
3. **$G_2 \supset SO(4)$ 100%:0% chiral separation** [P3, P4]: Within $G_2$'s `3+4`-preserving subgroup $SO(4) = SU(2)_{\mathrm{pure4}} \times SU(2)_{\mathrm{space}}$, the internal $SU(2)_{\mathrm{pure4}}$ fixing $\{e_1,e_2,e_3\}$ (`8.327e-17`) and flipping $\{e_4,e_5,e_6,e_7\}$ to $-I$ under $2\pi$ rotation (`5.778e-15`) has **100.000000% self-dual (SD) and 0.000000% anti-self-dual (ASD)** content (derivation & Lie-algebra residuals `0.000e+00`), while the ASD partner is 100% locked to $SO(3)$ rotations. Under $\mathrm{Tri}(T)$ dynamics with P4$_4$ ($\tau=40$), $\|W_1\|_F = \|W_2\|_F = \|W_3\|_F$ grow with 6-digit degeneracy while the residual 8D symmetry fixing $e_4$ remains massless (`3.82e-14`) [P4].
4. **Exceptional Jordan algebra $J_3(\mathbb{O})$ off-diagonal 3-generation crystal $J_{\mathrm{off}}$** [P7]: While full $J$ and cubic determinant $D$ collapse to rank-1 diagonal points, the 24D off-diagonal cyclic product $J_{\mathrm{off}}$ ($\mathrm{Re}((xy)z)$) is an exact fixed-point crystal: **$\mathrm{Tri}(J_{\mathrm{off}}) = -\frac{1}{64} J_{\mathrm{off}}$** (error `0.000e+00` at 1 and 100 steps). SVD of the derivation algebra extracts $F_4(52) \supset SO(8)(28) \supset SO(7)_1(21) \supset G_2(14) \supset SU(3)_C(8)$ at machine precision, with fixed-vector dimensions `[1, 0, 0]` proving $8_v \oplus 8_s \oplus 8_c$ triality and identical $SU(3)_C$ Casimir eigenvalues `[0, 0, 8/9×6]` across all three generations [P7].

---

## 4. Non-Abelian Gauge Structure, Exceptional Lie Algebras, and Nonlinear Dynamics [ESTABLISHED]

1. **$\mathrm{Tri}(f) = -\frac{h^\vee}{2} f$ exact crystal theorem across 10 Lie algebras including all 5 exceptional groups** [P9, P11]: Acting with $\mathrm{Tri}$ on orthonormal structure-constant tensors $f_{abc}$ yields $\mathrm{Tri}(f) = -\frac{1}{2}C_2(\mathrm{adj})\,f = -\frac{h^\vee}{2} f$ for all 10 algebras ($SU(2), SU(3), G_2, SO(8), SO(10), F_4, E_6, SO(16), E_7, E_8$: eigenvalues $-1, -3/2, -2, -3, -4, -9/2, -6, -7, -9, -15$; 248D $E_8$ with `30,624` nonzeros, Jacobi residual `2.776e-16`, relative error `5.59e-15`), and `0` for Abelian $U(1)$ (Fig. 1(a)). Thus $\mathrm{Tri}(f)$ directly extracts the **pure-gauge** 1-loop triangle-diagram color factor ($\frac{11}{3}C_2(\mathrm{adj})$ anti-screening ratio $3:2:0$) with zero parameters (comparison with fermion and Higgs $\beta$-function contributions remains open; Section 8.2).
2. **Selective 3-generation SSB of $E_8$ via universal tangent spectrum $[7/5, 14/15, 0, 0, 0]$** [P11]: Exact polynomial closures of 248D $E_8$ (residuals `1.28e-15`–`6.47e-14`) show that $SO(16)$ is linearly stable ($\mu = 14/15 < 1$), whereas both 3-generation-containing maximal decompositions $E_6 \times SU(3)_{\mathrm{gen}}$ and $G_2 \times F_4$ share the exact universal spectrum $[7/5, 14/15, 0, 0, 0]$, selectively breaking symmetry along $\mu_{\mathrm{SSB}} = 7/5 > 1$ (Fig. 1(b)).
3. **Rational $O_8$ Jacobian eigenvalues and 10D Farey Arnold tongues** [P8, P9]: The normalized $\mathrm{Tri}$ Jacobian on $O_8$ has exact rational eigenvalues $+1/5, -3/5, -7/5$, selectively destabilizing isolated quarks (`5/6`) and antisymmetric gluons (`5/9`) at $\kappa=1$ and generating the exact rational $\kappa$-phase diagram ($\mu = 1-\frac{4}{5}\kappa$ vs. $1-\frac{8}{5}\kappa$, turning point $5/8$, bifurcation $5/6$) [P8]. In the 10D exact closure ($\Delta\kappa=0.0005, \tau=2{,}000$), rational Farey locking windows $p = 23 \to 24 \to 49 \to 25 \to 51 \to 26 \to \dots \to 31$ (Arnold tongues) emerge spontaneously without any external Kuramoto model [P9].
4. **5D$\times$4D / 5D$\times$6D exact closure engine** [P5, P8]: Exact finite-dimensional closure enables truncation-free computation of $K=4\;(N=32{,}768$, 280 TB dense equivalent) in 9.5 seconds, agreeing with full $K=1$ dense arrays to `8.89e-14`.

![Figure 1: Intact mathematical and numerical backbone independent of $(x,y,z,t)$ readout. (a) $\mathrm{Tri}(f) = -(h^\vee/2)f$ exact crystal theorem across 10 Lie algebras including all 5 exceptional groups (Parts IX, XI); (b) selective 3-generation SSB via the universal $E_8$ spectrum ($7/5$ vs. $14/15$) and $G_2 \supset SO(4)$ 100%:0% chiral separation (Parts IV, XI).](results/fig_summary1_algebra_ladder_and_ssb_en.png)

---

# Part II: New Perspectives and Hypotheses (Moderate Confidence / Pending Verification)

All framings in Part II are **[HYPOTHESIS / PENDING]** and are strictly distinguished from the established facts of Part I.

## 5. Built-in Gauge, Cross-Term Gravity, and the Standard Model Approximation [HYPOTHESIS / PENDING]

### 5.1 Built-in Vacuum Gauge $R_0$ and Self-Resolution of the Measurement Problem
Conventional physics imports an external ruler (gauge) and observer to measure distances and states. Because the vacuum state $H = O_8 \otimes M_8$ intrinsically carries an isotropic fixed curvature radius $R_0 = 1.592072$ (Eq. (2), of the form $\sum z_n^2 + (iR_0)^2 = 0$), the product $R_0 \Delta\theta$ (circumference $2\pi R_0$) defines a uniform gauge ruler directly from phase angles. Thus, the built-in background gauge $H$ itself serves as the system-wide ruler without requiring an external observer.

### 5.2 Cross-Terms $H^2 P$ and $H P^2$: Distance Readout and Gravitational Back-Reaction
Expanding $\mathrm{Tri}(H + \epsilon P)$ gives:
$$\mathrm{Tri}(H + \epsilon P) = \underbrace{\mathrm{Tri}(H)}_{H^3:\,\text{fixed gauge } R_0} + \epsilon\underbrace{(H^2 P + HPH + PH^2)}_{H^2 P:\,\text{1st cross-term}} + \epsilon^2\underbrace{(H P^2 + PHP + P^2 H)}_{H P^2:\,\text{2nd cross-term}} + \epsilon^3\underbrace{\mathrm{Tri}(P)}_{P^3:\,\text{pure probe}}. \tag{3}$$
1. **First cross-term $H^2 P$:** Forms isosceles triangles (two fixed-gauge edges $H$, one probe edge $P$; cf. [K9] §1), automatically measuring probe-to-gauge viewing angles without an external observer.
2. **Second cross-term $H P^2$:** Because the background gauge $H$ is itself merely a state within $T$, interaction with $P$ automatically alters the gauge spacing ($R_0 \to R_{\mathrm{loc}}$), corresponding structurally to the 4-class distortion (Fig. 2(a)) and $R_{\mathrm{loc}}/R_0 = e^{-\Delta\phi}$ [P3]. *(Note: the 4-class distortion in [S5] is obtained at $\epsilon=0.16, \tau=40$ with all orders mixed; isolating the pure $H P^2$ contribution remains a future check.)* Thus, Standard Model gauge structure (symmetries and uniform-gauge limit of $H$) and gravity (spacing distortion of $H$ via back-reaction) coexist natively inside a single operation $\mathrm{Tri}(T)$.

### 5.3 Standard Model as Weak-Curvature Uniform-Gauge Approximation with Vertex Weights
With matter and interactions present, local phase spaces acquire varying dimensions, radii $R_{\mathrm{loc}}$, and centers, making the background spacing nonuniform. In weak-curvature regimes, however, approximating this nonuniform background by a flat uniform gauge is highly accurate, with local spacing discrepancies absorbed into **vertex weights—i.e., coupling constants** ($\alpha_{\mathrm{em}}, \alpha_s, g_W$, analogous to Hodge-star weights in Discrete Exterior Calculus). Changing the observation scale (resolution/shell depth $K$) shifts the absorbed discrepancies (RG running), while strong curvature ($R_{\mathrm{loc}} \to 0$) breaks the uniform-gauge approximation itself. Whether this framework avoids Einstein's second-clock objection to Weyl's 1918 scale gauge remains untested (P22).

![Figure 2: (a) Vacuum fixed gauge $R_0 = 1.592072$ (ratio `1.000000`) and 4-class distortion under P4 ($\epsilon=0.16, \tau=40$, [S5, P3]); (b) four-tier confidence map across all 18 papers and the $(x,y,z,t)$ readout boundary (2026-11-30).](results/fig_summary2_gauge_r0_and_audit_map_en.png)

---

## 6. Phase 2 Assumptions, the 14th Thought Experiment, and Logarithmic Re-Reading [HYPOTHESIS / PENDING]

1. **Explicit declaration of Phase 2 assumptions ([K0] §12):** Parts VIII–XI introduced two-action mixing $\kappa_1$, color-generation shift $\kappa_2$, and local fiber norms (`SITE`/`LINK`/`SECTOR-LOCK`) after identifying the $\kappa=1$ falsification boundary. Because local locks rewrite relative amplitudes and erase gravitational spacing distortion, they must be declared as **new assumptions** rather than "parameter-free" (S20, S28).
2. **14th Thought Experiment (near-locked regimes):** Window edges of the 10D Arnold tongues [P9], slight offsets among the three windows near $\kappa \approx 0.64$ (`0.6370–0.6415`, `0.640–0.645`, `0.638503`), and $(\tau, \varepsilon)$-dependence of window boundaries (S25–S26) merit study as intermittent phase-slip residence histories (P10).
3. **Logarithmic re-reading of $\kappa=1$ data (P15–P17):** In Part VIII ($K=3$, $\kappa=1$), `8_gluon_T3` yields $\langle C_2\rangle(d) = [2.891, 1.96\times 10^{-4}, 2.56\times 10^{-7}, 1.85\times 10^{-10}]$, whose logarithm $\ln\langle C_2\rangle = [1.06, -8.54, -15.18, -22.41]$ is nearly linear ($\approx -6.6$ to $-7.2$ per shell). Distinguishing confinement (area law) from screening (perimeter law) via Wilson-loop checks (P16) remains open.
4. **Counting physical tilts (P18–P19):** Under symmetry $G$ with stabilizer $H$, physical tilt parameters number $(N-1) - (\dim G - \dim H)$. For 24D $J_{\mathrm{off}}$ under $Spin(8)$ (28D), $H = SU(3)$ (8D) leaves $23 - 20 = 3$ physical tilts. Extending this count along $E_8$ breaking chains is an open task.

---

# Part III: Explicit Retractions, Fundamental Difficulties, and Open Boundaries

## 7. Explicit Retraction of $(x,y,z,t)$ Readout and Four Fundamental Difficulties [RETRACTED / FUNDAMENTAL DIFFICULTIES]

### 7.1 Explicitly Retracted Claims
We **explicitly retract** the following claims in the 18 prior papers:
1. Claims in **Part III [P3]** (Abstract, §2.2 Table 1, §6) that the mapping from state space to $(x,y,z,t,R,Q_1,Q_2,Q_3)$ is closed, together with direct fixed-basis labeling $e_0 \mapsto t, \{e_1,e_2,e_3\} \mapsto (x,y,z)$ on outer $O_8^{\mathrm{ext}}$.
2. Spatial lattice-site interpretations of outer $O_8$ / $O_8^{\otimes K}$ indices across Rapid Reports 2–5, Part I §9.2, Part III §4, Part V, Part VI, and Part VIII. Direct 1-particle translation tests (`tri_loop_xyzt_translation_test_v0.py`) confirm that the 8-site center-of-mass reading collapses to `(0.5, 0.5, 0.5)` within 3–5 steps in all cases.

### 7.2 Four Fundamental Difficulties Behind Deferring $(x,y,z,t)$ Readout
Deferring $(x,y,z,t)$ readout is not a postponement of routine coding; it reflects **four fundamental difficulties**:

1. **Chasm between evolution and reconstruction (non-analytic self-consistent inverse problem):** Standard General Relativity—including Schwarzschild/FLRW solutions and the Choquet-Bruhat–Geroch (1969) [E16] Cauchy theorem—evolves spacetime from a pre-specified manifold, initial 3D hypersurface $(\Sigma, h_{ij}, K_{ij})$, metric, or symmetry. Here, with no background manifold or initial slice, reconstructing event positions, null geodesics, curvature, and distances solely from mutually interdependent light-cone relations is a circular self-consistent inverse problem that cannot be solved analytically.
2. **No consensus general solution in the literature:** Prior mathematical programs reconstructing spacetime from causal/lightlike relations—Hawking–King–McCarthy (1976) [E14], Malament (1977) [E15], Causal Set Theory (Bombelli et al. 1987 [E17]), Horismotic Relations (Stoica 2016 [E18]), and Boundary Light Observation Sets (Kurylev–Lassas–Uhlmann 2018 / IMRN 2019 [E19])—have not established a unified general solution for self-consistently embedding all event light cones without privileging an origin or pre-existing structure.
3. **Partial projection (non-1:1) compounded by loss of observer reference:** In the 8D null relation
   $$x^2 + y^2 + z^2 + (it)^2 + (iR)^2 + (iQ_1)^2 + (iQ_2)^2 + (iQ_3)^2 = 0 \tag{4}$$
   (a $90^\circ$ phase-closure $\sum e^{2i\phi_a} = 0$ in exponential form), grouping different subsets of axes into the right-hand projection norm yields $S^5, S^3, S^2$, or $S^1$ (partial projection, never 1:1). Because only $S^1\;(U(1))$ and $S^3\;(SU(2))$ support associative standing waves, naive readings collapse to $S^1$ (discarding direction $n$). While `(1+3) = (1+3)` ($S^3 = S^3$) is the natural candidate, **the built-in gauge removes the external observer, simultaneously removing the observer-dependent criterion that selects which partial projection to take.**
   - **Concrete numerical illustration (2026-11-29 tests):** Because the 7 outer imaginary axes of $H = O_8 \otimes M_8$ are isotropic, naive energy splitting fixes $x^2 : R'^2 = 3 : 5 = 0.600$ (`tri_loop_null_cone_readout_v0.py`) and octonionic $k$-relation splitting fixes $x^2 : W^2 = 3 : 4$ (`tri_loop_relation_octonion_k_readout_v0.py`) purely by counting, precluding $x^2 - t^2 = W^2$. Across 8-site, $\tau$-as-time, fixed-axis, and octonionic $k$ probes (`tri_loop_xyzt_translation_test_v0.py`, `tri_loop_xyzt_exp_velocity_test_v1.py`, `tri_loop_xyzt_rapidity_and_clock_test_v2.py`, `tri_loop_sr_and_coord_audit_v3.py`, `tri_loop_relation_octonion_k_readout_v0.py`), extracting unique $(x,y,z,t)$ translation dynamics without a projection criterion fails.
4. **Diversity of local phase spaces:** With matter present, local phase spaces differ in dimension, curvature radius $R_{\mathrm{loc}}$, and center (origin), precluding a single global chart. While global convexity (no holes/concavities on the full light cone, with black-hole horizons appearing only on specific slices) connects naturally to discrete conformal geometry (Bobenko–Pinkall–Springborn 2015 [E20]: $l_{ij} = e^{(u_i+u_j)/2} l_{ij}^0$) and Regge calculus [E13], an explicit map from $\mathrm{Tri}(T)$ trajectories remains open.

### 7.3 Status of Iteration Count $\tau$
$\tau$ is not a global physical clock but the count of indivisible self-consistent triangle-closure events. Treating $\tau$ as physical time $t$ is an error, and "constancy during evaluation" is merely an artifact of importing continuous external time into a discrete atomic update.

---

## 8. Errata of the 18 Prior Papers and Roadmap for Subsequent Work [RETRACTED / CORRECTED]

### 8.1 Concrete Bugs, Formula Errors, and Normalization Mismatches
1. **E1 (Part VI §4.3, Abstract 5, and note summary):** Post-horizon "maximally mixed $\mathbb{I}/4$, purity `0.2500`, $S_{\mathrm{CHSH}} = 0$" is a fallback bug in `tri_loop_part6_chsh_and_coulomb_v0.py:43-45` returning `np.eye(4)/4.0` when trace $< 10^{-20}$. Corrected statement: **far amplitude vanishes and $\rho_{AB}$ becomes undefined (unobservable / null)**.
2. **E2 (Part I Abstract 1 & §2.1, Rapid Report 4 §1):** "Selects $\mathbb{R},\mathbb{C},\mathbb{H},\mathbb{O}$ as exact crystals" is erroneous; exact period-2 crystals are **$\mathbb{H}$ and $\mathbb{O}$ only** ($\mathrm{Tri}(\mathbb{C}) = 0$).
3. **E3 (Rapid Report 7 §3, Part I Abstract & §8.2):** CAR operators $\alpha_m = \frac{1}{2}(-L_a + i\,\mathrm{sgn}\cdot L_b)$ use external $i$ and $\dagger$; until rewritten strictly via spontaneous $J$, "without assuming $i$" must not be claimed for CAR.
4. **E4 (Part VII Abstract 4 & §5):** $\sin^2\theta_W^{\mathrm{bare}} = \alpha_{\mathrm{em}}^{\mathrm{bare}}/\alpha_s^{\mathrm{bare}}$ is a formula error; the correct ratio is **$\alpha_{\mathrm{em}}^{\mathrm{bare}}/\alpha_2^{\mathrm{bare}}$** (numerical value $3/8$ unchanged under $1:1:1$).
5. **$4\times$ $SU(3)$ Casimir normalization mismatch (Rapid Report 7 & Parts I–II vs. Parts VIII–XI):** Earlier papers used $\lambda_A$ ($C_2(3) = 16/3$), whereas Parts VIII–XI use standard $\lambda_A/2$ ($C_2(3)=4/3, C_2(8)=3$). Standard $\lambda_A/2$ is adopted henceforth.
6. **Part V retractions/revisions (S12–S14):** Withdraw the $1/r$ gravity claim based on undefined $r = 5^d$ and sign-oscillating data (S12) and the "light-cone front" label for out-of-order arrival ($\tau=2$ at $d=2$, $\tau=3$ at $d=1$; S14); suspend the claim that scalar mass cannot move $g_{00}$ (S13) pending amplitude-side re-examination (P21).

### 8.2 Open Problems Carried Forward to Subsequent Installments
- **Deferred Grand Problem:** Self-consistent light-cone inverse problem and $S^3 = S^3$ partial-projection readout of $(x,y,z,t)$.
- **Immediate Priority Tasks (Algebra, RG, and Spectra):**
  1. **Remaining $\beta$-function coefficients:** Compare fermion and Higgs 1-loop contributions alongside the pure-gauge $3:2:0$ ratio extracted by $\mathrm{Tri}(f)$.
  2. **Explicit declaration of the RG scale $\mu$:** Define unambiguously which quantity (shell count $K$, resolution threshold $\delta_{\mathrm{res}}$, or iteration $\tau$) plays the role of $\ln\mu$.
  3. **Full classification of $\mathrm{Tri}$ Jacobian spectra:** Systematically classify rational eigenvalues across $O_8$ ($+1/5, -3/5, -7/5$), $E_8$ ($7/5, 14/15$), and related crystals (including P4).
- **Additional Concrete Tests:** Part VIII $\kappa=1$ log re-reading & Wilson-loop area vs. perimeter law (P15–P17), Part V amplitude-side $g_{00}$ check (P21), two-path second-clock test (P22), 10D window-edge phase-slip residence times (P10), CP violation under complex structures other than $J_7$ (P3), and physical tilt counting along $E_8$ breaking chains (P18–P19).

---

## References

### A. Self-Citations (All 18 Series Papers and Foundational Preprints)

#### A.1 Triangle-Loop Product Series (18 Papers, Preserved Unaltered as Historical Record)
- **[S1]** N. Kihara, *Crystal Selection and Melting in the 3D Cubic Triangle-Loop Product (Rapid Report 1)*, Zenodo (2026-11-28), Concept DOI: `10.5281/zenodo.24614040` / Version DOI: `10.5281/zenodo.24614041` (rev. Concept `24616930` / Version `24616931`).
- **[S2]** N. Kihara, *Four-Stage Phase Transition and Probe Selection (Rapid Report 2)*, Zenodo (2026-11-28), Concept DOI: `10.5281/zenodo.24618399` / Version DOI: `10.5281/zenodo.24618400`.
- **[S3]** N. Kihara, *$SO(3)$ Spin Selection, $G_2/SU(3)$ Gauge Symmetry, Harmonic Localization, and Two-Particle Coexistence (Rapid Report 3)*, Zenodo (2026-11-28), Concept DOI: `10.5281/zenodo.24619356` / Version DOI: `10.5281/zenodo.24619357`.
- **[S4]** N. Kihara, *Emergence of Quantum Structure from the 3D Cubic Triangle-Loop Product (Rapid Report 4)*, Zenodo (2026-11-28), Concept DOI: `10.5281/zenodo.24620261` / Version DOI: `10.5281/zenodo.24620262`.
- **[S5]** N. Kihara, *Spherical Metric Distortion, Discrete Curvature Gradient, Spin-2 Dragging, and Critical Collapse (Rapid Report 5)*, Zenodo (2026-11-28), Concept DOI: `10.5281/zenodo.24621138` / Version DOI: `10.5281/zenodo.24621139`.
- **[S6]** N. Kihara, *Hurwitz Four-Stage Localized Mass Hierarchy and Direct-Product Exponential Law (Rapid Report 6)*, Zenodo (2026-11-28), Concept DOI: `10.5281/zenodo.24621453` / Version DOI: `10.5281/zenodo.24621454`.
- **[S7]** N. Kihara, *Octonion Triality Spin-$1/2$, CAR Fermion Charge Spectrum, and Time-Crystal Chiral Splitting (Rapid Report 7)*, Zenodo (2026-11-28), Concept DOI: `10.5281/zenodo.24621787` / Version DOI: `10.5281/zenodo.24621788`.
- **[P1]** N. Kihara, *Spontaneous Emergence of Quantum, Gauge, Gravitational, and Fermionic Structures (Integrated Paper Part I)*, Zenodo (2026-11-28), Concept DOI: `10.5281/zenodo.24622200` / Version DOI: `10.5281/zenodo.24622201`.
- **[P2]** N. Kihara, *Unified Connection Hypothesis for Gravity, Electromagnetism, QCD, and Dirac Fields (Part II)*, Zenodo (2026-11-28), Concept DOI: `10.5281/zenodo.24622565` / Version DOI: `10.5281/zenodo.24622566`.
- **[P3]** N. Kihara, *Spacetime and Internal-Space Readout Connection Hypothesis (Part III)*, Zenodo (2026-11-28), Concept DOI: `10.5281/zenodo.24625962` / Version DOI: `10.5281/zenodo.24625963`.
- **[P4]** N. Kihara, *Electroweak Symmetry Breaking and Maximal Parity Violation (Part IV)*, Zenodo (2026-11-28), Concept DOI: `10.5281/zenodo.24626592` / Version DOI: `10.5281/zenodo.24626593`.
- **[P5]** N. Kihara, *Multi-Shell Large-Lattice Gravity, Causal Propagation, and Spin-2 $g_{00}(d)$ Unlocking (Part V)*, Zenodo (2026-11-28), Concept DOI: `10.5281/zenodo.24627519` / Version DOI: `10.5281/zenodo.24627520`.
- **[P6]** N. Kihara, *Two-Particle Dynamical Scattering and Dynamical CHSH Bell Inequality Violation (Part VI)*, Zenodo (2026-11-28), Concept DOI: `10.5281/zenodo.24628297` / Version DOI: `10.5281/zenodo.24628298`.
- **[P7]** N. Kihara, *Exceptional Jordan Algebra $J_3(\mathbb{O})$ Crystal, Three-Generation Triality, and Bare Coupling Unification (Part VII)*, Zenodo (2026-11-28), Concept DOI: `10.5281/zenodo.24628776` / Version DOI: `10.5281/zenodo.24628777`.
- **[P8]** N. Kihara, *Pure $SU(3)_C$ Multi-Shell Color Confinement and Two-Action Coupling $\kappa$ / Local Fiber Lock (Part VIII)*, Zenodo (2026-11-29), Concept DOI: `10.5281/zenodo.24638935` / Version DOI: `10.5281/zenodo.24638936`.
- **[P9]** N. Kihara, *Gauge Structure-Constant Crystal Theorem, Arnold Tongues, and RG Running Interim Audit (Part IX)*, Zenodo (2026-11-29), Concept DOI: `10.5281/zenodo.24639626` / Version DOI: `10.5281/zenodo.24639627`.
- **[P10]** N. Kihara, *Spontaneous CP Violation, PMNS/CKM Two-Phase Separation, and Second Coupling $\kappa_2$ in $J_3(\mathbb{O})$ (Part X)*, Zenodo (2026-11-29), Concept DOI: `10.5281/zenodo.24640131` / Version DOI: `10.5281/zenodo.24640132`.
- **[P11]** N. Kihara, *248D $E_8$ $\mathrm{Tri}(f)$ Exact Crystal Theorem, Universal $7/5$ Selective SSB, and Triple-Constraint Lock Window (Part XI)*, Zenodo (2026-11-29), Concept DOI: `10.5281/zenodo.24640678` / Version DOI: `10.5281/zenodo.24640679`.

#### A.2 Foundational Preprints and Research Charter
- **[K0]** N. Kihara, *Research Project Design: Exploring Emergence of Spacetime, Particles, and Interactions from States and Relations*, Zenodo (2026-09-20), Concept DOI: `10.5281/zenodo.22851944`.
- **[K6]** N. Kihara, *Expressing QCD in Octonions*, Zenodo (2026-11-19), Concept DOI: `10.5281/zenodo.24369465`.
- **[K7]** N. Kihara, *Reading Yang–Mills and Dirac from Octonion Multiplication*, Zenodo (2026-11-20), Concept DOI: `10.5281/zenodo.24387753`.
- **[K9]** N. Kihara, *Relational Readout of Quaternions and Inflation as Crystallization*, Zenodo (2026-10-21), Concept DOI: `10.5281/zenodo.23523237`.
- **[K10]** N. Kihara, *Did We Understand Complex Numbers Correctly? Where Amplitude Lives, Imaginary Readout, and $\mathbb{C}\to\mathbb{H}\to\mathbb{O}$ Attribution*, Zenodo (2026-10-23), Concept DOI: `10.5281/zenodo.23585436`.
- **[K11]** N. Kihara, *Observer Resolution Is a Gauge*, Zenodo (2026-11-10), Concept DOI: `10.5281/zenodo.24097611`.
- **[K12]** N. Kihara, *Bounded Hilbert Space and Emergence of Spacetime and Elementary Particles via Octonions*, Zenodo (2026-11-16), Concept DOI: `10.5281/zenodo.24267347`.
- **[K13]** N. Kihara, *Projection Axis Selection and Covariance of Conservation Laws*, Zenodo (2026-11-16), Concept DOI: `10.5281/zenodo.24273723`.
- **[K14]** N. Kihara, *The Coin and Cup Thought Experiment*, Zenodo (2026-11-26), Concept DOI: `10.5281/zenodo.24562867`.

### B. External Primary Literature
- **[E1]** J. C. Baez, *The Octonions*, Bull. Amer. Math. Soc. **39**(2), 145–205 (2002), arXiv:math/0105155.
- **[E2]** G. M. Dixon, *Division Algebras: Octonions, Quaternions, Complex Numbers and the Algebraic Design of Physics*, Kluwer (1994).
- **[E3]** C. Furey, *$SU(3)_C \times SU(2)_L \times U(1)_Y (\times U(1)_X)$ as a symmetry of division algebraic ladder operators*, Eur. Phys. J. C **78**, 375 (2018), arXiv:1806.00612.
- **[E4]** P. Jordan, J. von Neumann, and E. Wigner, *On an Algebraic Generalization of the Quantum Mechanical Formalism*, Ann. of Math. **35**, 29–64 (1934).
- **[E5]** S. Weinberg, *A Model of Leptons*, Phys. Rev. Lett. **19**, 1264–1266 (1967); A. Salam, in *Elementary Particle Theory* (1968).
- **[E6]** P. W. Higgs, *Broken Symmetries and the Masses of Gauge Bosons*, Phys. Rev. Lett. **13**, 508–509 (1964).
- **[E7]** H. Georgi and S. L. Glashow, *Unity of All Elementary-Particle Forces*, Phys. Rev. Lett. **32**, 438–441 (1974).
- **[E8]** K. G. Wilson, *Confinement of Quarks*, Phys. Rev. D **10**, 2445–2459 (1974).
- **[E9]** D. J. Gross and F. Wilczek, Phys. Rev. Lett. **30**, 1343 (1973); H. D. Politzer, Phys. Rev. Lett. **30**, 1346 (1973).
- **[E10]** V. I. Arnold, *Small Denominators I: Mapping the Circle onto Itself*, Izv. Akad. Nauk SSSR Ser. Mat. **25**, 21–86 (1961).
- **[E11]** Y. Kuramoto, *Chemical Oscillations, Waves, and Turbulence*, Springer-Verlag (1984).
- **[E12]** I. B. Frenkel and V. G. Kac, *Basic representations of affine Lie algebras and dual resonance models*, Invent. Math. **62**, 23–66 (1980).
- **[E13]** T. Regge, *General Relativity without Coordinates*, Nuovo Cimento **19**, 558–571 (1961).
- **[E14]** S. W. Hawking, A. R. King, and P. J. McCarthy, J. Math. Phys. **17**, 174–181 (1976).
- **[E15]** D. B. Malament, J. Math. Phys. **18**, 1399–1404 (1977).
- **[E16]** Y. Choquet-Bruhat and R. Geroch, Commun. Math. Phys. **14**, 329–335 (1969).
- **[E17]** L. Bombelli, J. Lee, D. Meyer, and R. D. Sorkin, *Space-Time as a Causal Set*, Phys. Rev. Lett. **59**, 521–524 (1987).
- **[E18]** O. C. Stoica, *Spacetime Causal Structure and Dimension from Horismotic Relation*, Adv. Math. Phys. **2016**, 6151726 (2016).
- **[E19]** Y. Kurylev, M. Lassas, and G. Uhlmann, Invent. Math. **212**, 781–857 (2018); Int. Math. Res. Not. **2019**(22), 6949–6980 (2019).
- **[E20]** A. I. Bobenko, U. Pinkall, and B. A. Springborn, *Discrete conformal maps and ideal hyperbolic polyhedra*, Geom. Topol. **19**, 2155–2215 (2015).
- **[E21]** Particle Data Group, *Review of Particle Physics*, Phys. Rev. D **110**, 030001 (2024).

---

# Appendix A: Paper-by-Paper Self-Review Audit of All 18 Prior Papers

Each prior paper is preserved unaltered and audited under **(A) Intact Facts**, **(B) Misreadings / Retractions**, and **(C) New Perspectives (Hypothesis)**.

### A.1 Rapid Report 1 [S1] (Crystal Selection & Melting)
- **A:** Cubic homogeneity, exact period-2 selection of $\mathbb{H}, \mathbb{O}$ only ($\mathrm{Tri}(\mathbb{C})=0$, $\mathbb{S}$ self-destructs), 0/1,024 zero-extinctions, exact 8-cell solution $z_j'=(z_0^2+z_1^2)z_j$, passing the 10/21 expansion criterion.
- **B:** Calling the 512-cell $H = O_8 \otimes M_8$ a "particle" initiated the gauge/particle inversion; spatial labels `(0,0,0)` and `(5,16,20)` retracted.
- **C:** 512-cell precipitation as spontaneous birth of a fixed-radius ($R_0$) gauge; 8-cell solution as a target for P22.

### A.2 Rapid Report 2 [S2] (4-Stage Transition & Probe Selection)
- **A:** 7-digit direct-product $H=O_8\otimes M_8$, self-healing, probe 4-way branching, analytic Layer 3/4 theorems up to $\tau=10{,}000$.
- **B:** Labeling P4 ($\delta_{000}\otimes M_8$) a "single spatial site" initiated spatial-site misreading (retracted). Case 2 `{2,4,7}` is not a Fano line and is seeded by $\sim 10^{-16}$ round-off; Case 3 halts at Layer 3 (S1–S2).
- **C:** Self-healing as robustness of the built-in uniform gauge; P4 dressing as prototype of background gauge distortion.

### A.3 Rapid Report 3 [S3] (Spin Selection & Harmonic Localization)
- **A:** $SO(3)$ rotation $|\lambda|=1$ vs. stretch $(1/3)^\tau$, $G_2(14)\supset SU(3)(8)$ dimensions, Layer-4 Jacobian (9 flat / 55 gapped), 1:1 two-probe coexistence via $H$.
- **B:** Unconscious shift of outer $O_8$ indices from "directions/axes" (§2) to "8 spatial sites $\mathbb{Z}_2^3$" (§3) (retracted). `3:3:1` is a $\mathbb{Z}_2^3$ binomial identity (S3); opposite-phase "annihilation" is initial $P+(-P)=0$ (S4).
- **C:** Flat rotations vs. $(1/3)^\tau$ stretch as elastic structure of the background gauge $H$.

### A.4 Rapid Report 4 [S4] (Emergence of Quantum Structure)
- **A:** Triple-angle discretization, spontaneous local complex structure $M_8$ ($10^{-16}$), $O(64)$ covariance (`8.84e-16`), $L^2$ uniqueness (`2.22e-16`).
- **B:** Theorem Q4 ($\Delta x_{\min}=1$ site) depends on 8-site reading and is retracted (bare lower-bound saturation is a subgroup indicator identity: S6). Gleason's theorem in Q3 presupposes a probability measure; strict derivation ends at $L^2$ measure uniqueness (S5). Early E2 wording in §1.
- **C:** $O(64)$ covariance and $L^2$ uniqueness underpin projection-axis covariance [K13].

### A.5 Rapid Report 5 [S5] (Spherical Metric Distortion & Critical Collapse)
- **A:** 4-class splitting (`1.3248, 1.0719, 1.0123, 1.0000`, 7-digit isotropy), $A=1$ control agreement, critical collapse $\epsilon_c\in(0.270,0.275)$, background phase synchronization $<10^{-9}\text{ rad}$.
- **B:** Calling $(0,0,0)$ "spatial center" and seeking time dilation in inner $M_8$ phase (spatial-site reading retracted). "7 far sites disconnected" depends on site reading.
- **C:** 4-class splitting as amplitude distortion of the background gauge ($(0,0,0)$ as $g_{00}$ candidate, $(m,n,p)$ as $g_{ij}$ candidate, $+1.2\%$ mixing $(0,m,m)$ and $(m,m,0)$: P21). Second-clock avoidance remains untested (P22).

### A.6 Rapid Report 6 [S6] (Hurwitz 4-Stage Hierarchy & Exponential Law)
- **A:** Rational laws $(8-d)/d, d/8, (d/8)^2$ for $d\in\{8,4,2,1\}$; direct-product homomorphism (`2.855e-16`).
- **B:** Spatial-site localization reading of $d=8,4,2,1$ retracted. H1–H3 reduce to single weak-coupling equipartition (S7); H4 is not a prediction while $K, r$ are free (S8).
- **C:** Energy partitioning between $d$-dimensional projection subalgebra and $(8-d)$ residual dimensions [K13].

### A.7 Rapid Report 7 [S7] (Triality, CAR, & Chiral Splitting)
- **A:** 28D $Spin(8)$ triality and $2\pi$ sign flip ($-I$), $Cl_6$/CAR (`0.000e+00`) with $Q=N/3$ `1:3:3:1`, $-1.41\%$ splitting under $M_8\leftrightarrow M_8^T$.
- **B:** External $i$ in CAR (E3); $\lambda_A$ normalization giving $C_2=16/3$ ($4\times$ mismatch vs. standard $\lambda_A/2$); conflation with spatial-harmonic `1:3:3:1`.
- **C:** Intact algebraic backbone independent of spatial-site readings.

### A.8 Part I [P1] (Integrated Paper)
- **A:** Systematic record of all intact mathematical/numerical results of [S1–S7].
- **B:** E2 ($\mathrm{Tri}(\mathbb{C})$ crystal error), E3 ("no $i$" claim), and §9.2 illustrative proposal ($M_8=$ time, $O_8^{\mathrm{ext}}=$ space) clashing with Parts III, V, VI.
- **C:** Mathematical and numerical pillars remain intact under re-reading.

### A.9 Part II [P2] (Unified Connection Hypothesis)
- **A:** 27-pair commutativity (`0.000e+00`), Jacobi identities, Dirac dispersion, selective 1-generation gauge couplings, explicit 4-tier qualification.
- **B:** Static identity checks without $\mathrm{Tri}$ iteration (S9); inherits site-disconnection collapse in §6 and $\lambda_A$ normalization.
- **C:** §2 "two-ruler hypothesis realized on $H=O_8\otimes M_8$" foreshadows the built-in gauge framing.

### A.10 Part III [P3] (Spacetime & Internal-Space Readout Hypothesis)
- **A:** Pure $SU(2)\subset G_2$ (`8.327e-17`, $2\pi$ flip `5.778e-15`), $|a|^2=|b|^2=0.500000$ across all 7 `(1+3)+(1+3)` splits (`3.331e-16`), numerical $\Delta\phi, D_{\log}, K_{\mathrm{cut}}=m$.
- **B (CRITICAL RETRACTION):** Full retraction of "readout mapping to $(x,y,z,t,R,Q_1,Q_2,Q_3)$ is closed", Table 1 fixed-basis labels, and §4 site-index dual-use (deferred due to the four fundamental difficulties in Section 7). $\tau=75$ 18-digit invariance is trivial (S10, P2).
- **C:** Principles of log transformation, global normalization as $\ln A$ shift, and resolution-as-gauge carry forward into the 8D null / $S^3=S^3$ partial-projection framework.

### A.11 Part IV [P4] (Electroweak Breaking & Maximal Parity Violation)
- **A:** $G_2\supset SO(4)$ SD `1.000000` : ASD `0.000000` separation, 12-generator commutativity (`0.000e+00`), 6-digit degenerate $W_{1,2,3}$ breaking norms under $\mathrm{Tri}$ with massless 8D residual (`3.82e-14`), $M_8\to M_8^T$ mirror audit.
- **B:** Retracts inherited Part III $xyzt$ fixed-basis and §4.1 "site $A=4$" labels. $\sin^2\theta_W=3/8$ depends on the underived $-\frac{1}{2}P_4\otimes I_8$ term in $Y$, and the 4$\times$4 spectrum is static (weaken "parameter-free": S11).
- **C:** $G_2$ 100%:0% chiral separation stands independently of $xyzt$ readout.

### A.12 Part V [P5] (Multi-Shell Gravity, Causal Propagation, & Spin-2 $g_{00}$)
- **A:** 5D$\times$4D / 5D$\times$6D exact closure engine ($K=4$, 280 TB equivalent in 9.5 s; $K=1$ agreement `8.89e-14`), $\epsilon_c(K)$ scaling, strong-coupling linear slope $\Delta\phi(d)\approx 3.8(K-d)$, independent-clock $H^{\otimes 2}$ lock ($1.35\times 10^{-13}\text{ rad}$), and 12-decade $\sigma_x$ phase unlocking data.
- **B:** Retracts spatial-distance reading of Hamming depth $d$, undefined $r=5^d$ / $1/r$ gravity claim (S12), "light-cone front" label for out-of-order arrival ($\tau=2$ at $d=2$, $\tau=3$ at $d=1$: S14), and assertion that scalar mass cannot move $g_{00}$ (S13).
- **C:** Strong-coupling slope $3.8(K-d)$ as log-linear structure ($2\ln 7 \approx 3.89$: P9); amplitude-side $g_{00}$ check (P21).

### A.13 Part VI [P6] (Two-Particle Scattering & Dynamical CHSH Violation)
- **A:** Two-particle threshold shift (`0.273580 -> 0.269267`), local $U(1)$ redundancy (`0.000e+00`), $\sigma_x$ quadratic scaling ($-1.494\,\epsilon_{\mathrm{s2}}^2$), vacuum $\{4,5\}$ formal density matrix $S_{\mathrm{CHSH}} = 2.828358 \approx 2\sqrt{2}$ and restoration.
- **B (BUG E1):** Retracts post-horizon "maximally mixed $\mathbb{I}/4$, purity `0.2500`, $S_{\mathrm{CHSH}}=0$" (code fallback bug when trace $<10^{-20}$; correct result is undefined/null). Retracts "spatially separated sites / operational Bell test" (restricted to formal index-pair correlation: S17). §2.1 is mass addition (S16); §2.2 is non-monotonic (S15).
- **C:** Post-E1 fix aligns with horizon disappearance below resolution (null [K14]).

### A.14 Part VII [P7] ($J_3(\mathbb{O})$ Crystal & Three Generations)
- **A:** 24D $J_{\mathrm{off}}$ exact crystal ($\mathrm{Tri}(J_{\mathrm{off}})=-\frac{1}{64}J_{\mathrm{off}}$, error `0.000e+00`), $F_4\supset SO(8)\supset SO(7)_1\supset G_2\supset SU(3)_C$ and $8_v\oplus 8_s\oplus 8_c$ proof, honest Koide non-locking boundary.
- **B (ERRATUM E4):** Corrects $\sin^2\theta_W^{\mathrm{bare}}=\alpha_{\mathrm{em}}^{\mathrm{bare}}/\alpha_s^{\mathrm{bare}}$ to $\alpha_{\mathrm{em}}^{\mathrm{bare}}/\alpha_2^{\mathrm{bare}}$. §4 generation ratios are $\tau=40$ transients (S18); §5 `1:1:1` restates Part IV $3/8$ (S19).
- **C:** Strongest $xyzt$-independent pillar of Phase 1; connects to 3 physical tilts on 24D (P18).

### A.15 Part VIII [P8] (Pure $SU(3)_C$ Multi-Shell Confinement & $\kappa$/SITE Lock)
- **A:** $SU(3)_C$ invariance of $O_{8n}$ (`1.348e-16`), 7 Casimir closures, rational $O_8$ Jacobian eigenvalues ($+1/5, -3/5, -7/5$: S21), exact rational $\kappa$ phase diagram ($5/8, 5/6$), honest $\kappa=1$ falsification boundary.
- **B:** Declare `SITE` lock as a new assumption (not "parameter-free": S20); retract spatial-distance reading of $d$; note undefined $\|\mathrm{Tri}\|$-to-potential sign mapping (S22).
- **C:** $\kappa=1$ logarithmic re-reading $\ln\langle C_2\rangle(d)$ is nearly linear (P15–P17).

### A.16 Part IX [P9] (Gauge Structure-Constant Crystal & Arnold Tongues)
- **A:** $\mathrm{Tri}(f)=-\frac{1}{2}C_2(\mathrm{adj})f$ (pure-gauge $3:2:0$), 10D Farey Arnold tongues ($p=23\dots 31$), 64D resonance (`2.08×`), honest upward-ladder falsification boundary.
- **B:** §3.2 nonlinear RG is a hand-written recurrence (S23); §4 relies on `SITE` lock and coupling-readout domain issues (P6).
- **C:** $\mathrm{Tri}(f)$ is an $xyzt$-independent cornerstone; 10D window edges test P10.

### A.17 Part X [P10] ($J_3(\mathbb{O})$ CP Violation & Second Coupling $\kappa_2$)
- **A:** Spontaneous $J_{\mathrm{CP}}\neq 0$ from real tensors, sharp PMNS/CKM transition at $\kappa=5/8$, honest non-uniqueness boundary for $(\kappa_1, \kappa_2)$.
- **B:** Dependence on fixed $J_7$ (S24, P3); $(\tau,\varepsilon)$-dependence of window edge (S25); $\kappa_2 \approx \alpha_s$ underived (S27).
- **C:** Window $\tau$-drift as slip history under the 14th Thought Experiment (P10).

### A.18 Part XI [P11] (248D $E_8$ Crystal Theorem & Triple-Constraint Window)
- **A:** $\mathrm{Tri}(f)=-\frac{h^\vee}{2}f$ across all 10 Lie algebras (all 5 exceptional groups), universal $E_8$ tangent spectrum $[7/5, 14/15, 0,0,0]$ driving selective SSB, honest multistability boundary.
- **B:** Declare `SECTOR-LOCK` as a new assumption (S28); note $(\tau,\varepsilon)$-dependence and non-independence of the three windows near $0.64$ (S25–S26); $\kappa_2 \approx \alpha_s$ underived (S27).
- **C:** Universality of $7/5$ across $O_8$ and $E_8$ (P4) and origin of slight window offsets (A.3).

---

# Appendix B: Master Ledger of Retractions, Errata, Scope Adjustments, and Open Tests

### B.1 Mandatory Retractions, Bugs, and Formula Corrections
| Category | Affected Papers | Retracted / Erroneous Item | Corrected Statement / Action |
| :--- | :--- | :--- | :--- |
| **Retraction 1** | Part III §2.2, §6 & series | "$(x,y,z,t)$ readout closed", fixed-basis labels, spatial-site readings | **Explicitly retracted & deferred** (four fundamental difficulties, Section 7) |
| **E1 (Bug)** | Part VI §4.3 & note | Post-horizon "maximally mixed $\mathbb{I}/4$, purity `0.25`, $S_{\mathrm{CHSH}}=0$" | Zero-amplitude fallback bug; corrected to "undefined / unobservable (null)" |
| **E2 (Erratum)** | Part I Abstract, Rapid 4 §1 | "Selects $\mathbb{R},\mathbb{C},\mathbb{H},\mathbb{O}$ as exact crystals" | Exact period-2 crystals are **$\mathbb{H}, \mathbb{O}$ only** ($\mathrm{Tri}(\mathbb{C})=0$) |
| **E3 (Convention)** | Rapid 7 §3, Part I | "No $i$ assumed" while using external $i$ in CAR | State external $i$ usage explicitly until rewritten via spontaneous $J$ |
| **E4 (Erratum)** | Part VII Abstract 4, §5 | $\sin^2\theta_W^{\mathrm{bare}} = \alpha_{\mathrm{em}}^{\mathrm{bare}}/\alpha_s^{\mathrm{bare}}$ | Corrected to **$\alpha_{\mathrm{em}}^{\mathrm{bare}}/\alpha_2^{\mathrm{bare}}$** (value $3/8$ unchanged) |
| **Norm. 4$\times$** | Rapid 7, Parts I–II | $SU(3)$ Casimir $16/3$ ($\lambda_A$ norm) | Standardize to $\lambda_A/2$ ($4/3$, as in Parts VIII–XI) |
| **S12–S14** | Part V §3.1, §4.1, §4.3 | $1/r$ via $r=5^d$, out-of-order "light cone", scalar $g_{00}$ denial | Retract $1/r$ & light-cone label; re-examine $g_{00}$ on amplitude side (P21) |

### B.2 Claim-Strength Adjustments (S1–S28 Summary)
- **Identities, transients, and prerequisites:** Rapid 2 Case 2 round-off seed & non-closed `{2,4,7}` (S1–S2); Rapid 3–6 $\mathbb{Z}_2^3$ identities, Gleason premise, equipartition reduction, free $K$ (S3–S8); Part II static checks (S9); Part III $\tau=75$ triviality (S10); Part IV underived $-\frac{1}{2}P_4$ (S11); Part VI mass addition, non-monotonicity, formal density matrix (S15–S17); Part VII transient ratios & `1:1:1` restatement (S18–S19).
- **Phase 2 assumptions and windows:** Explicit declaration of `SITE`/`SECTOR-LOCK` and $\kappa_1,\kappa_2$ (S20, S28); foregrounding $O_8$ Jacobian eigenvalues (S21); undefined $\|\mathrm{Tri}\|$ potential sign (S22); Part IX hand-written RG (S23); Part X fixed $J_7$ (S24); $(\tau,\varepsilon)$-dependence & window non-independence (S25–S26); underived $\kappa_2\approx\alpha_s$ (S27).

### B.3 Priority Verification Tasks for Subsequent Installments
- **Immediate post-deferral priorities:** Remaining 1-loop $\beta$ coefficients (fermions & Higgs), explicit declaration of RG scale $\mu$, and full classification of $\mathrm{Tri}$ Jacobian spectra (including $7/5$ universality P4).
- **Targeted tests (P-series):** Part VIII $\kappa=1$ log re-reading & Wilson-loop area law (P15–P17), Part V amplitude-side $g_{00}$ (P21), two-path second-clock test (P22), 10D window-edge slip times (P10), $J_7$-independent CP test (P3), 24D/$E_8$ tilt counting (P18–P19), $\tau=40\text{–}60$ resolution sweep (P2), and beyond-$10^{-300}$ inflation tracking (P1).
