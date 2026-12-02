# Two-Body Sandwich Expansion of the Triangle-Loop Product: Exact Two-Line Yukawa Matrix Map on the 54D Crystal, Automatic Phase I/II Separation of Three-Generation Mass Hierarchies, Multi-Shell Automatic Abelianization of the Three-Axis Sector, and Necessity of Simple-Group Unification (Rapid Report H)
## ― How the Cubic Operator Structure $M = H + P_1 + P_2$ and Multi-Shell Resolution $K$ Generate Dynamical Hierarchies Without Added Parameters ―

**Author:** Noriaki Kihara (WF System Co., Ltd.)
**ORCID:** 0009-0004-6753-4020
**Date:** December 2, 2026 (v1.0 draft)
**Scope & Role:** The eighth rapid report, following Rapid Reports A–G [A–G], the synthesis papers [S, S-AF], Part X–XI [P10, P11], and the Hexagon paper *Symmetry Required by Attraction* [H] (`hexagon:2612.00191v1`, Zenodo Concept DOI `10.5281/zenodo.24734461`). Previous work established single-body fixed points and representation ratios ($\sin^2\theta_W^{\mathrm{bare}} = 3/8$, charge ratios, and the 54D flat crystal $U^* = \mathfrak{su}(5)\oplus 3(\mathbf{5}\oplus\bar{\mathbf{5}})$) but did not explain why external couplings or three-generation mass hierarchies arise. Starting directly from the matrix-sandwich expansion $\mathrm{Tri}(H + P_1 + P_2)_j = \sum_p M_p M_j M_p$ and multi-shell resolution $K$, we report 14 deterministic, random-free, zero-new-normalization verifications (A–N) that resolve the dynamical origin of three-generation hierarchies, establish an exact Phase I/II split matching Part XI's triple-lock values, prove multi-shell automatic Abelianization of the 3-axis sector $Q$ with an even/odd-shell alternation theorem, and algebraically prove the necessity of simple-group unification for Standard Model gauge coexistence.

---

## Abstract

For the triangle-loop product $\mathrm{Tri}(T)_j = \sum_p M_p M_j M_p$ ($(M_j)_{ik} := T_{ijk}$), substituting a vacuum-plus-two-body decomposition $M = H + P_1 + P_2$ separates the cubic operator identically—with zero added assumptions—into four layers: 0th-order vacuum self-maintenance $\mathrm{Tri}(H)$, 1st-order single-body propagation $D\mathrm{Tri}_H[P]$, 2nd-order two-body interaction vertex $B_H(P_1, P_2)$ (and self-backreaction $\frac{1}{2}B_H(P, P)$), and 3rd-order direct collision $\mathrm{Tri}(P_1 + P_2)$. Combining this operator expansion with multi-shell resolution $K$ and the relaxed map $G_\kappa(T) = \mathrm{normalize}((1-\kappa)T + \kappa\,\mathrm{Tri}(T)/\|\mathrm{Tri}(T)\|_F)$, we obtain four main results (all deterministic, random-free, and machine-precision verified):

1. **Exact two-line matrix map on the 54D crystal $U^*$ and non-existence of 3-distinct-eigenvalue fixed points [established / numerically confirmed to $5.36\times 10^{-16}$]**: Parameterizing the $\mathfrak{su}(5)$-invariant 10D subspace of $U^* = \mathfrak{su}(5)\oplus 3(\mathbf{5}\oplus\bar{\mathbf{5}})$ by $(a, Y)\in\mathbb{R}\times\mathrm{Herm}(3)$ with the exact $U(3)$-invariant norm $\|T(a, Y)\|_F^2 = 120 a^2 + 8\,\mathrm{Tr}(Y^2)$ (error `0.00e+00`), the full 54D contraction ($54^3 = 157{,}464$ components) reduces identically to
   $$a' = -\frac{5}{2} a^3 - \frac{1}{54}\,\mathrm{Tr}(Y^3), \qquad Y' = -\frac{5}{6} a\, Y^2 + \frac{1}{90} Y^3. \tag{1}$$
   The coexistence condition for two distinct nonzero eigenvalues is $y_1' y_2 - y_2' y_1 = \frac{1}{90} y_1 y_2 (y_1 - y_2)(y_1 + y_2 - 75 a) = 0$, proving that **no fixed point with three distinct nonzero generations ($y_1\ne y_2\ne y_3$) exists** in pure $\mathrm{Tri}$ (even when gauge and matter have distinct $\kappa_g\ne\kappa_m$). Meanwhile, the rank-1 single-generation-dominant state $(1, 0, 0)$ ($r = -0.12267230$, $\lambda_{\mathrm{unit}} = +0.01155824$) is **strictly locally attracting modulo $U(3)$ without any generation symmetry** for $0 < \kappa < 0.690184$, whereas $U^* = (1, 1, 1)$ requires irreducible generation symmetry ($A_4$) and is stable only for $0 < \kappa < 16/29 = 0.551724$.
2. **Dynamical origin of three-generation mass hierarchies and unadjusted Phase I/II separation matching Part XI [established / numerically confirmed]**: Along the saddle trajectory $U^* = (1,1,1)\to(1,0,0)$ (matching full 54D direct iteration to `8.19e-14`), the two light generations obey $x_i(n+1) = (1-\kappa) x_i(n) + 0.901965\,\kappa\, x_i(n)^2 + O(x_i^3)$ ($x_i = y_i/y_1$). Consequently, both light generations decay geometrically as $(1-\kappa)^n$ while **their ratio $R_{32} = \lim_{n\to\infty} y_3(n)/y_2(n)$ freezes to a finite constant determined solely by the saddle-crossing window**, automatically generating a three-tier hierarchy $y_1\gg y_2\gg y_3$. Inserting the previously established Part XI triple-lock values $\kappa_{\mathrm{eff}}(C_2) = \kappa_1 + \kappa_2 C_2$ without adjustment, **colorless leptons ($\kappa_1\approx 0.4832 < 16/29$) fall into Phase I ($U^*$ $A_4$-stable, mild hierarchy)** while **colored quarks ($\kappa_q\approx 0.6408 \in (16/29, 0.6902)$) fall into Phase II ($U^*$ unstable even under $A_4$, rank-1 $(1,0,0)$ stable, steep hierarchy)**: from identical initial $Z_3$ perturbation ($\varepsilon=10^{-3}, \phi=0.32\pi$) at $n=25$, leptons yield $1 : 0.156 : 1.57\times 10^{-3}$ while quarks yield $1 : 1.10\times 10^{-3} : 2.57\times 10^{-6}$.
3. **Exact 0th–3rd-order multi-shell scaling on $\hat{O}_8^{\otimes K}\otimes U^*$, automatic Abelianization of the 3-axis sector $Q$, and even/odd-shell alternation [established]**: Under the $(1+3)+(1+3)$ slice decomposition $(t, xyz, R, Q)$ of the octonion table $O_8$, all 64 ordered sandwiches $S(e_a, e_b, e_c)$ close with leak `4.08e-16` and diagonalize identically as $C_{abcd} = \delta_{ac}\delta_{bd} M_{ab}$ (error `0.000e+00`). For the coupled $K$-shell vacuum $H^{(K)} = \hat{O}_8^{\otimes K}\otimes U^*$, the 0th–3rd-order scaling bases (relative to $\|\mathrm{Tri}(\hat{O}_8)\|^K = (3/32)^K$) are $(1, 1, 4/3, 4/3)$ for the 1-axis sector ($t, R$) and $(1, 1, \frac{4}{3}\sqrt{2/3}, 4/9)$ for the 3-axis sector ($xyz, Q$). Thus **3-body direct self-collision $Q^3$ decays exponentially as $(4/9)^K$ (automatic large-$K$ Abelianization)**, while 1-axis $R$ reaches 2-body nonlinearity first at critical shell $K_c(\varepsilon) = \ln(1/\varepsilon)/\ln(4/3)$, cutting out a universal internal-mode-independent coupling ratio $r(K_c) = (2/3)^{K_c/2} = \varepsilon^p$ with $p = \frac{\ln(3/2)}{2\ln(4/3)} = 0.704710$ (prefactor $C_Q = 1.000000$). Exact 2-step relaxation $G_\kappa^{(2)}$ for $K=1\text{–}6$ further proves an even/odd alternation: even shells ($K=2,4,6$) condense to $R^{\otimes K}$ ($99.5\text{–}99.8\%$), whereas odd shells ($K=3,5$) lock into an $R/Q$ coexistence attractor with $|c_Q|/|c_R|\to\sqrt{2}$ ($|c_R|/|c_Q|\to 1/\sqrt{2} = 0.7071$).
4. **Algebraic proof of the necessity of simple-group unification in 42D Standard Model subspaces [established / numerically confirmed]**: Decoupling the 12 heavy $X/Y$ bosons from the 54D crystal yields an exact 6-variable closed map (`leak = 4.37e-16`) in which color and weak sectors decouple completely. Adding the bi-fundamental quark doublet $Q_L = (\mathbf{3}, \mathbf{2})_{+1/6}$ (`leak = 3.44e-16`) creates $SU(3)_C\times SU(2)_L$ coexistence fixed points, but their cross-terms are strictly negative (mutually competitive), leaving all coexistence points as unstable saddles ($\mu_{\max} = +7.58$) and driving Abelian $U(1)_Y$ strictly to zero ($\mu(g_1) = -2.58 < 0$). Retaining $X/Y$ inside the 10-variable $G_{\mathrm{SM}}$-invariant subspace of 54D (`leak = 1.38e-16`) yields exactly two unstable breaking modes ($\mu_8 = +1.8423$, $\mu_9 = +2.1797$); small $X/Y$ suppression initially drives $\alpha_3 > \alpha_2 > \alpha_1$ and $\sin^2\theta_W < 3/8$ before single-layer global normalization pulls the orbit to pure QCD.

We also catalog four independent exact values clustering near `0.7` (`0.6902`, `0.7047`, `0.7071`, `~0.70`) while explicitly separating established theorems from the remaining open problem: determining the observer's stopping step $n$ or critical shell $K_c$ (hence the exact numerical values of $\alpha \approx 1/137.036$ and $\alpha_G$) internally from $\mathrm{Tri}$.

---

## 1. Motivation and Operator Structure

In Rapid Reports A–G [A–G] and the Hexagon paper [H], the triangle-loop product $\mathrm{Tri}(T)_j = \sum_p M_p M_j M_p$ established a single parameter-free cubic contraction that selects the octonion table $O_8$, Lie-algebra crystals, and the 54D anti-Jacobi flat crystal $U^* = \mathfrak{su}(5)\oplus 3(\mathbf{5}\oplus\bar{\mathbf{5}})$. Yet a central question remained open: **why do single-body eigenvalues of fixed points yield only small rational numbers (charge ratios, $\sin^2\theta_W^{\mathrm{bare}} = 3/8$), whereas physical coupling constants ($\alpha \approx 1/137$, $\alpha_G \approx 10^{-45}$) and fermion mass ratios ($m_t : m_c : m_u \sim 1 : 10^{-2} : 10^{-5}$) span many orders of magnitude?**

The key lies directly in the **algebraic structure of the cubic sandwich operator** itself. Substituting $M = H + P_1 + P_2$ into $\mathrm{Tri}(M)_j = \sum_p M_p M_j M_p$ separates the operator identically into four layers:
$$\mathrm{Tri}(H + P_1 + P_2)_j = \underbrace{\mathrm{Tri}(H)_j}_{0\text{th: vacuum }H^3} + \underbrace{D\mathrm{Tri}_H[P_1]_j + D\mathrm{Tri}_H[P_2]_j}_{1\text{st: 1-body }H^2 P} + \underbrace{B_H(P_1, P_2)_j + \tfrac{1}{2}B_H(P_1, P_1)_j + \tfrac{1}{2}B_H(P_2, P_2)_j}_{2\text{nd: 2-body vertex }HP_1P_2\text{ and self-backreaction }HP^2} + \underbrace{\mathrm{Tri}(P_1 + P_2)_j}_{3\text{rd: direct collision }P^3}, \tag{2}$$
where the vacuum-mediated two-body interaction vertex is
$$B_H(P_1, P_2)_j = \sum_p \Big( H_p P_{1,j} P_{2,p} + H_p P_{2,j} P_{1,p} + P_{1,p} H_j P_{2,p} + P_{2,p} H_j P_{1,p} + P_{1,p} P_{2,j} H_p + P_{2,p} P_{1,j} H_p \Big). \tag{3}$$

Two structural gaps were previously unexamined:
1. **Two-body vertices $B_H(P_1, P_2)$** had never been computed systematically on either $O_8$ (comparing the 1-axis local-clock/mass sector $R$ against the 3-axis charge sector $Q$ under the $(1+3)+(1+3)$ split) or the 54D crystal $U^*$.
2. **Resolution depth**—the shell count $K$ in $O_8^{\otimes K}$ and the dynamical step count $n$ along saddle trajectories of $G_\kappa$—had not been connected to the 2-body-to-1-body ratio and generation eigenvalues.

All 14 verifications (A–N) reported below use deterministic analytic initial data (zero random numbers) and introduce no new normalizations or divisions beyond the existing unit-sphere map $F(T) = \mathrm{Tri}(T)/\|\mathrm{Tri}(T)\|_F$ and relaxation $G_\kappa(T) = \mathrm{normalize}((1-\kappa)T + \kappa\,\mathrm{sgn}\cdot F(T))$.

---

## 2. Internal 54D Crystal $U^*$: Two-Body Vertex, Exact Two-Line Map, and Dynamical Three-Generation Hierarchy (Verifications C–F)

### 2.1 Exact 10D Two-Body Vertex and $\mathfrak{su}(3)$ $d$-Symbol Structure (Verification C)

On the $\mathfrak{su}(5)$-invariant 10D subspace of the 54D crystal $U^* = \mathfrak{su}(5)\oplus 3(\mathbf{5}\oplus\bar{\mathbf{5}})$, spanned by the orthonormal eigenbasis $\{u_0 (= U^*),\ v_p\ (\mu = -21/8),\ L_1\dots L_8\ (\mu = +33/16)\}$, all 55 pairs of the two-body vertex $B_{U^*}(P_1, P_2)/\lambda$ ($\lambda = 1/162$) close inside the 10D subspace with maximum leak `9.37e-15` (`tri_loop_2body_vertex_54d_v0.py`). Every coefficient belongs to $\mathbb{Q}(\sqrt{5})$ and the $\mathfrak{su}(3)$ totally symmetric $d$-symbol $d_{abc}$ (relative error `8.70e-16`):
$$\frac{B_{U^*}(v_p, v_p)}{\lambda} = -\frac{21}{4} u_0 + \frac{39\sqrt{5}}{20} v_p, \qquad \frac{B_{U^*}(v_p, L_a)}{\lambda} = -\frac{57\sqrt{5}}{40} L_a, \tag{4}$$
$$\frac{B_{U^*}(L_a, L_b)}{\lambda} = \frac{33}{8}\delta_{ab}\, u_0 - \frac{57\sqrt{5}}{40}\delta_{ab}\, v_p + \frac{27\sqrt{5}}{20} d_{abc}\, L_c. \tag{5}$$
Because the coefficient of $v_p$ in Eq. (5) is strictly negative ($-\frac{57\sqrt{5}}{40} < 0$), any second-order generation fluctuation $X\in\mathfrak{su}(3)$ back-reacts toward the matter-dominated direction ($v_p < 0$), while within the generation space it obeys the Jordan-type anticommutator $\{X, Y\}_0 \leftrightarrow d_{abc}$.

### 2.2 Exact Two-Line Matrix Map on $\mathbb{R}\times\mathrm{Herm}(3)$ and Fixed-Point Classification (Verification D)

Re-parameterizing the same 10D space by a gauge scalar $a\in\mathbb{R}$ and a $3\times 3$ Hermitian generation matrix $Y\in\mathrm{Herm}(3)$,
$$T(a, Y) = a B_f + \sum_{c=1}^{3} Y_{cc} B_{cc} + 2\sum_{c<d}\Big(\mathrm{Re}(Y_{cd}) B^{(0)}_{cd} + \mathrm{Im}(Y_{cd}) B^{(1)}_{cd}\Big), \tag{6}$$
the Frobenius norm is strictly $U(3)$-invariant: $\|T(a, Y)\|_F^2 = 120 a^2 + 8\,\mathrm{Tr}(Y^2)$ (`err = 0.00e+00`, where $\|B_f\|^2 = 120$, $\|B_{cc}\|^2 = 8$, $\|B^{(0)}_{cd}\|^2 = \|B^{(1)}_{cd}\|^2 = 4$). Extracting the $U(3)$-equivariant cubic polynomial (`tri_loop_54d_yukawa_matrix_map_v0.py`), all linear-in-$Y$ terms ($a^2 Y$) and trace-coupled terms vanish identically, leaving the **exact two-line matrix map Eq. (1)**:
$$a' = -\frac{5}{2} a^3 - \frac{1}{54}\,\mathrm{Tr}(Y^3), \qquad Y' = -\frac{5}{6} a\, Y^2 + \frac{1}{90} Y^3.$$
Tested on a general non-diagonal complex Hermitian matrix $Y$ against direct 54D $\mathrm{Tri}(T)$, the relative errors are `rel_err(a') = 3.44e-16`, `rel_err(Y') = 3.85e-16`, and **`full 54D tensor rel_err = 5.36e-16`**.

In eigenvalue coordinates $(a; y_1, y_2, y_3)$, $y_i' = -\frac{5}{6} a y_i^2 + \frac{1}{90} y_i^3$. The coexistence condition for two distinct nonzero generations ($y_1\ne y_2,\ y_1 y_2\ne 0$) factorizes exactly as
$$y_1' y_2 - y_2' y_1 = \frac{1}{90}\, y_1 y_2 (y_1 - y_2)(y_1 + y_2 - 75 a) = 0. \tag{7}$$

**Theorem 1 (Non-Existence of 3-Distinct-Generation Fixed Points) [established].** *In the $\mathfrak{su}(5)$-invariant 10D subspace of the 54D crystal under pure $\mathrm{Tri}$ (and even under split gauge/matter relaxation $\kappa_g\ne\kappa_m$, since all three generations share the same Casimir $C_2$), no fixed point exists with three distinct nonzero eigenvalues $y_1, y_2, y_3$.*
*Proof.* Equation (7) requires $y_1 + y_2 = 75 a$ and $y_2 + y_3 = 75 a$, forcing $y_1 = y_3$. $\square$

Table 1 lists the complete classification of projective fixed points of Eq. (1) and their 9D tangent multipliers $\mu$ (where $\mu = +1$ denotes exact $U(3)$ Goldstone directions).

| Fixed-point pattern $(y_1, y_2, y_3)$ | $r = a/y_1$ | $\lambda_{\mathrm{unit}}$ | 9D tangent multipliers $\mu$ | Stability under $G_\kappa$ |
| :--- | :---: | :---: | :--- | :--- |
| Pure gauge $(0,0,0)$ | — | $-1/48$ | $0\ (\times 9)$ | Super-attracting in all matter directions |
| **1-copy rank-1 $(1,0,0)$** | $-0.12267230$ | $+0.01155824$ | $-1.8978,\ 0\ (\times 4),\ +1\ (\times 4)$ | **Locally attracting mod $U(3)$ without symmetry ($0 < \kappa < 0.690184$)** |
| 2-copy equal $(1,1,0)$ | $-0.16759416$ | $+0.00778362$ | $-2.3235,\ 0,\ +1\ (\times 4),\ +2.0737\ (\times 3)$ | Saddle (3 unstable, $\kappa_c = 0.601776$) |
| 3-copy equal $(1,1,1)$ [$U^*$] | $-1/5$ | $+1/162$ | $-21/8,\ +33/16\ (\times 8)$ | Saddle ($A_4$-stable for $0 < \kappa < 16/29 = 0.551724$) |
| 2-copy opposite $(1,-1,0)$ | $0$ | $+1/1440$ | $-25.93,\ 0,\ +1\ (\times 6),\ +28.93$ | Strong saddle |
| Non-degenerate $(1,1,u)$ | $a=-0.003458$ ($u=-1.25937$) | $+0.00048774$ | $-31.19,\ +1\ (\times 4),\ +2.794\ (\times 3),\ +34.23$ | Strong saddle (unique non-degenerate 3-gen FP) |

### 2.3 Saddle-to-Rank-1 Hierarchy Generation and $R_{32}$ Freezing Law (Verification E)

Because $U^* = (1,1,1)$ is a saddle whose unstable manifold flows directly into the rank-1 attractor $(1,0,0)$, the absence of a static 3-distinct-eigenvalue fixed point turns into a **dynamical mechanism for a three-tier mass hierarchy** (`tri_loop_54d_saddle_hierarchy_v0.py`). Over 30 steps of $G_\kappa$ ($\kappa = 0.25$) from a non-diagonal complex perturbation of $U^*$, the two-line map Eq. (1) matches full 54D direct $\mathrm{Tri}$ iteration to `max ||T_54D(n) - T(a_n, Y_n)|| = 8.19e-14`.

Near the rank-1 attractor $(1,0,0)$ ($r_1 = -0.12267230$), the light-to-heavy ratios $x_i = y_i/y_1$ ($i=2,3$) obey the exact asymptotic recurrence
$$x_i(n+1) = (1 - \kappa)\, x_i(n) + \kappa\, C_{\mathrm{quad}}\, x_i(n)^2 + O(x_i^3), \qquad C_{\mathrm{quad}} = \frac{-\frac{5}{6}r_1}{-\frac{5}{6}r_1 + \frac{1}{90}} = 0.90196485. \tag{8}$$
Two immediate consequences follow:
1. Both light generations decay geometrically as $(1-\kappa)^n$ once $x_i \ll 1$.
2. Because $\frac{x_3(n+1)}{x_2(n+1)} = \frac{x_3(n)}{x_2(n)}\bigl(1 + O(x_2(n))\bigr)$, **the light-to-middle ratio $R_{32}(\kappa, \phi) := \lim_{n\to\infty} y_3(n)/y_2(n)$ freezes to a finite nonzero constant** determined entirely during the saddle-crossing window $U^* \to (1,0,0)$. For analytic $Z_3$-harmonic initial perturbations $Y_0 = y^*\,\mathrm{diag}(1 + \varepsilon\cos(2\pi k/3 + \phi))$, approaching the two-heavy-generation boundary $\phi \to \pi/3$ makes $R_{32}$ arbitrarily small, yielding $1 : 10^{-2} : 10^{-5}$ hierarchies at $n \approx 55\text{–}61$ ($\kappa=0.25$) with zero added parameters (e.g., $\phi=0.330\pi,\ n=61$: $y_2/y_1 = 9.24\times 10^{-3},\ y_3/y_1 = 4.30\times 10^{-5}$).

### 2.4 Automatic Phase I/II Separation Matching Part XI Triple-Lock Values (Verification F)

In Eq. (1), the radial stability upper bounds $\kappa_c = 2/(1 - \mu_r)$ form three exact thresholds (`tri_loop_54d_kappa1_kappa2_phases_v0.py`):
$$\kappa_c(U^*) = \frac{16}{29} = 0.551724, \qquad \kappa_c(1,1,0) = 0.601776, \qquad \kappa_c(1,0,0) = 0.690184. \tag{9}$$
Substituting Part XI's previously established triple-lock values ($E_8\cap 24\mathrm{D}\cap 64\mathrm{D}$, $\kappa_{\mathrm{eff}}(C_2) = \kappa_1 + \kappa_2 C_2$ with $\kappa_1 \approx 0.4832$, $\kappa_2 \approx 0.1182$, $\kappa_q \approx 0.6408$) **without any adjustment**:
- **Leptons ($C_2 = 0,\ \kappa_1 \approx 0.4832 < 16/29$)** lie in **Phase I**, where $U^* = (1,1,1)$ is $A_4$-stable.
- **Quarks ($C_2 = 4/3,\ \kappa_q \approx 0.6408 \in (16/29, 0.6902)$)** lie in **Phase II**, where $U^*$ loses stability **even on the $A_4$-invariant subspace** (undergoing period-2 oscillation in $r = a/y$), while **only the rank-1 single-heavy-generation attractor $(1,0,0)$ remains stable**!

Evolving the **exact same** initial $Z_3$ perturbation ($\varepsilon = 10^{-3},\ \phi = 0.32\pi$) for the same step count $n = 25$ produces:
- **Lepton ($\kappa_1 = 0.4832$)**: $y_2/y_1 = 0.1559$, $y_3/y_1 = 1.570\times 10^{-3}$, $y_3/y_2 = 1.008\times 10^{-2}$ (mild hierarchy),
- **Quark ($\kappa_q = 0.6408$)**: $y_2/y_1 = 1.100\times 10^{-3}$, $y_3/y_1 = 2.573\times 10^{-6}$, $y_3/y_2 = 2.339\times 10^{-3}$ (steep quark-like hierarchy).

---

## 3. Standard Model Subspaces and Necessity of Simple-Group Unification (Verifications H, J, K)

To test whether $SU(3)_C \times SU(2)_L \times U(1)_Y$ can coexist stably without the 12 heavy $X/Y$ bosons of $SU(5)$, we analyzed three exact subspaces:

1. **42D $X/Y$-decoupled subspace of 54D (Verification H, `tri_loop_42d_sm_matrix_map_v0.py`)**: On $V_{\mathrm{SM}} = \mathfrak{su}(3)_C \oplus \mathfrak{su}(2)_L \oplus \mathfrak{u}(1)_Y \oplus 3(d^c\oplus\bar{d}^c\oplus L\oplus\bar{L})$, the 6 $G_{\mathrm{SM}}$-invariant variables $(a_3, a_2, y_{3d}, y_{1d}, y_{2L}, y_{1L})$ close with max leak `4.37e-16` to the exact cubic map
   $$\begin{aligned}
   a_3' &= -\tfrac{3}{2}a_3^3 - \tfrac{3}{2}y_{3d}^3,\quad & y_{3d}' &= -\tfrac{3}{2}a_3 y_{3d}^2 + \tfrac{1}{6}y_{3d}^3 - \tfrac{1}{15}y_{3d}y_{1d}^2,\quad & y_{1d}' &= -\tfrac{4}{3}y_{3d}^2 y_{1d} - \tfrac{1}{15}y_{1d}^3, \\
   a_2' &= -a_2^3 - \tfrac{3}{2}y_{2L}^3,\quad & y_{2L}' &= -a_2 y_{2L}^2 + \tfrac{1}{4}y_{2L}^3 - \tfrac{3}{20}y_{2L}y_{1L}^2,\quad & y_{1L}' &= -\tfrac{3}{4}y_{2L}^2 y_{1L} - \tfrac{3}{20}y_{1L}^3.
   \end{aligned} \tag{10}$$
   The color and weak blocks decouple completely, global normalization lets QCD wipe out the weak sector, and $U(1)_Y$ is driven to zero ($\mu(y_{1d}) = -1.0580,\ \mu(y_{1L}) = -0.6894$).
2. **Adding the bi-fundamental quark doublet $Q_L = (\mathbf{3}, \mathbf{2})_{+1/6}$ (Verification J, `tri_loop_sm_QL_coexistence_v0.py`)**: On minimal SM + $3 Q_L$ (max leak `3.44e-16`), the exact 5-variable map acquires negative (mutually competitive) cross-terms $-\frac{3}{4}g_3 g_2^2$ and $-\frac{4}{3}g_3^2 g_2$, while $g_1' = -\frac{4}{3}g_3^2 g_1 - \frac{3}{4}g_2^2 g_1 - \frac{1}{60}g_1^3$ remains strictly negative. Consequently, the $SU(3)_C\times SU(2)_L$ coexistence point ($a_3/a_2 = 0.6526,\ g_3/g_2 = 0.8915$) and full 5-variable coexistence point are **unstable saddles** ($\mu_{\max} = +7.58,\ +1.56$), and $U(1)_Y$ is killed at every $\lambda > 0$ fixed point ($\mu(g_1) = -2.58$). The same instability holds for the full 3-generation SM ($Q_L + u^c + d^c + L + e^c$). **Thus simple-group unification ($SU(5)/SO(10)/E_8$) is algebraically necessary for simultaneous gauge attraction under global $G_\kappa$**, directly confirming the Hexagon paper's thesis [H].
3. **54D $G_{\mathrm{SM}}$-invariant 10-variable space with $X/Y$ retained (Verification K, `tri_loop_54d_su5_to_sm_breaking_v0.py`)**: Keeping all 10 $G_{\mathrm{SM}}$-invariant components (`a3, a2, a3X, a2X, a1X, y3d, y1d, y2L, y1L, yX`) closes in 54D with `leak = 1.38e-16`. At $U^*$, 7 of 9 tangent directions are stable and **exactly 2 are unstable**: $\mu_8 = +1.8423$ (suppressing $U(1)_Y$ to lower $\sin^2\theta_W < 3/8$) and $\mu_9 = +2.1797$ (amplifying $\alpha_3 > \alpha_2$). Under small $X/Y$ suppression ($1 - 10^{-3}$), the initial orbit runs in the physically correct direction ($\alpha_3 > \alpha_2 > \alpha_1$ and $\sin^2\theta_W$ dropping from $0.375$ to $0.368$) before 1-layer global normalization pulls it toward pure QCD ($\sin^2\theta_W(L)\to 0.440$, $\sin^2\theta_W(X)\to 0.317\text{–}0.333$). Reaching $\sin^2\theta_W \approx 0.231$ therefore requires multi-shell RG or sector maintenance beyond 1-layer global normalization.

---

## 4. External Multi-Shell $\hat{O}_8^{\otimes K}\otimes U^*$: 0th–3rd-Order Scaling, Automatic Abelianization, and Even/Odd Alternation (Verifications A, B, G, I, L, M, N)

### 4.1 Exact Closure, Diagonalization, and 0th–3rd-Order Scaling Bases (Verifications A, B, G, I)

Under the $(1+3)+(1+3)$ slice decomposition $O_8 = P_t + P_{xyz} + P_R + P_Q$ (Verification A, `tri_loop_2body_vertex_o8_v0.py`), all 10 two-body vertices close with `0` residual, and internal self-backreactions `B_H(mR, mR)` and `B_H(mQ, mQ)` act on $(t, xyz)$ with Lorentzian signs $(-, +, +, +)$ in exact ratio $1:3$.

On the coupled $K$-shell vacuum $H^{(K)} = \hat{O}_8^{\otimes K}\otimes U^*$ ($\|H^{(K)}\| = 1$, dimension $8^K\times 54$), the 1-body and 2-body norms factorize identically into $3\times 3$ Gram matrix products between external $\hat{O}_8^{\otimes K}$ and internal $U^*$ (Verification G, `tri_loop_coupled_multishell_54d_v0.py`, self-check errors `2.23e-18` and `9.18e-13`; 64D direct check `1.07e-15` in Verification B). Across all orders $0\text{–}3$ relative to $\|\mathrm{Tri}(\hat{O}_8)\|^K = (3/32)^K$ (Verification I, `tri_loop_multishell_critical_Kc_v0.py`):

| External sector | $b_0$ (vacuum) | $b_1$ (1-body) | $b_2$ (2-body $HP^2$) | $b_3$ (3-body $P^3$) | Large-$K$ physical behavior |
| :--- | :---: | :---: | :---: | :---: | :--- |
| **1-axis ($t, R$: local clock / mass)** | $1$ | $1$ | **$4/3 \approx 1.3333$** | **$4/3 \approx 1.3333$** | Both 2-body and 3-body grow exponentially; self-condenses first |
| **3-axis ($xyz, Q$: charge / vector)** | $1$ | $1$ | **$\frac{4}{3}\sqrt{2/3} \approx 1.0887$** | **$4/9 \approx 0.4444$** | **3-body direct self-collision decays as $(4/9)^K$ (automatic Abelianization)** |

**Theorem 2 (Universal $Q/R$ Coupling Cutout and Automatic Large-$K$ Abelianization) [established].**
1. *For every internal 54D mode $Q\in\{B_f, v_p, L_3, L_8, B_{00}\}$, the 3-axis-to-1-axis 2-body coupling ratio $r(K) = g_Q(K)/g_R(K)$ cancels all internal mode dependence (universal prefactor $C_Q = 1.000000$) and locks to $r(K)\to(2/3)^{K/2}$ for $K \ge 12$.*
2. *For any small coherent perturbation $\varepsilon \ll 1$, 1-axis $R$ reaches 2-body nonlinearity ($\varepsilon(4/3)^{K_c} = 1$) first at the critical shell $K_c(\varepsilon) = \ln(1/\varepsilon)/\ln(4/3)$. At $K = K_c(\varepsilon)$, the $Q/R$ coupling ratio is cut out universally as*
   $$r(K_c) = \left(\frac{2}{3}\right)^{K_c/2} = \varepsilon^p, \qquad p = \frac{\ln(3/2)}{2\ln(4/3)} = 0.70471042\dots, \tag{11}$$
   *while 3-body self-collision $Q^3$ is suppressed to $\varepsilon^2(4/9)^{K_c}$ (e.g., at $\varepsilon = 10^{-3}$, $K_c = 24.01$, $r(K_c) = 1/130.06$, and $Q^3 \sim 3.50\times 10^{-15}$).*

### 4.2 Exact Diagonalization of the 4-Block Sandwich and Even/Odd-Shell Alternation (Verifications L, M, N)

On the orthonormal 4-block basis $\{e_t, e_{xyz}, e_R, e_Q\}$ of $O_8$, all 64 ordered sandwiches $S(e_a, e_b, e_c)$ close with leak `4.08e-16` and diagonalize with **zero error** (`0.000e+00`, Verification N, `tri_loop_o8_higherK_dynamics_v0.py`):
$$C_{abcd} = \delta_{ac}\,\delta_{bd}\, M_{ab}, \qquad M = \frac{1}{24}\begin{pmatrix} 3 & 3 & 3 & 3 \\ -3 & 1 & 3 & 3 \\ -3 & 3 & -3 & 3 \\ -3 & 3 & 3 & 1 \end{pmatrix}. \tag{12}$$
Hence for any shell count $K$, exact multi-shell $\mathrm{Tri}$ reduces to a single line: $\mathrm{Tri}(x) = x \odot ((M^T)^{\otimes K}(x\odot x))$. Under $F^2$, $O_8^{\otimes K}$ is stable for $K=1$ ($\mu = 1/9$) and becomes a saddle for $K \ge 2$ ($\mu = 121/81 = (11/9)^2 \approx 1.49383$; Verification L). Under sign-free 2-step relaxation $G_\kappa^{(2)}(x) = \mathrm{normalize}((1-\kappa)x + \kappa F^2(x))$ from $u_{O_8}^{\otimes K} + 10^{-3}(e_R^{\otimes K} + e_Q^{\otimes K})$ for $K = 1\text{–}6$ (Verifications M, N):
- **Even shells ($K = 2, 4, 6$)**: Because $(M_{R,R})^K = (-1/8)^K > 0$ (constructive self-reinforcement), **$R^{\otimes K}$ condenses to $99.5\text{–}99.8\%$**, suppressing $Q^{\otimes K}$ to $4\text{–}7\%$ along the marginal $\mu = 1$ direction.
- **Odd shells ($K = 3, 5$)**: Because $(M_{R,R})^K = (-1/8)^K < 0$ (alternating sign), pure $R^{\otimes K}$ collapse is blocked and the orbit locks into a mixed $R/Q$ coexistence attractor with $|c_Q|/|c_R| = 1.44115\ (K=3),\ 1.41713\ (K=5) \to \sqrt{2}$ (inverse $1/\sqrt{2} = 0.7071$). Under 1-step $G_\kappa$ at $K=3$, a sharp mode transition occurs at $\kappa \approx 0.70$.

---

## 5. Clustering Near `0.7` and Remaining Open Problems

Across independent sectors of the same cubic operator $\mathrm{Tri}$, four exact values cluster near `0.7`:
1. Internal 54D rank-1 $(1,0,0)$ stability upper bound: $\kappa_c(1,0,0) = 0.690184$ (Verifications D, F).
2. External multi-shell $R$-condensation cutout exponent: $p = \frac{\ln(3/2)}{2\ln(4/3)} = 0.704710$ (Verification I).
3. External odd-$K$ coexistence ratio limit $|c_R|/|c_Q| \to 1/\sqrt{2} = 0.707107$ (Verification N; also matching the single-clock SVD in Rapid Report 2).
4. External $K=3$ 1-step $G_\kappa$ mode-switching boundary: $\kappa \approx 0.70$ (Verification L).

Whether these four values share a single underlying theorem—and whether they connect to earlier phase-reflection windows such as $\cos^2(\pi\cdot 23/124) = 0.697134$—remains **unverified [open]**. Likewise, while the *dynamical mechanism* for three-generation mass hierarchies and exponential multi-shell coupling ratios is now established, the **internal locking rule that fixes the stopping step $n$ and critical shell $K_c$ (or initial amplitude $\varepsilon$)**—needed to derive the exact numerical values of $\alpha \approx 1/137.036$, $\alpha_G$, and individual fermion mass ratios—remains the primary open problem.

---

## 6. Reproducibility: Complete List of Scripts and Logs (Verifications A–N)

All 14 scripts are deterministic (zero random numbers), self-contained within `次元の生成構造/三次元正方配列の積と自己無撞着_20261127/`, and committed together with their output logs in `results/`:

| ID | Script | Result log (`results/...`) | Core result |
| :---: | :--- | :--- | :--- |
| **A** | `tri_loop_2body_vertex_o8_v0.py` | `tri_loop_2body_vertex_o8_v0.txt` | 1-layer $O_8$ exact integer 2-body vertex closure (`0` residual), Lorentzian $(-,+,+,+)$ $1:3$ |
| **B** | `tri_loop_2body_vertex_shells_v0.py` | `tri_loop_2body_vertex_shells_v0.txt` | 64D 6-term factorization (`1.07e-15`), $O_8^{\otimes K}$ base split $4/3$ vs $\frac{4}{3}\sqrt{2/3}$ |
| **C** | `tri_loop_2body_vertex_54d_v0.py` | `tri_loop_2body_vertex_54d_v0.txt` | 54D $U^*$ 10D 2-body closure (`9.37e-15`), $\mathbb{Q}(\sqrt{5})$ & $\mathfrak{su}(3)$ $d_{abc}$ (`8.70e-16`) |
| **D** | `tri_loop_54d_yukawa_matrix_map_v0.py` | `tri_loop_54d_yukawa_matrix_map_v0.txt` | Exact 2-line map Eq. (1) (`5.36e-16`), 3-distinct-gen no-go theorem, $(1,0,0)$ attractor |
| **E** | `tri_loop_54d_saddle_hierarchy_v0.py` | `tri_loop_54d_saddle_hierarchy_v0.txt` | $U^*\to(1,0,0)$ saddle orbit (`8.19e-14`), $R_{32}$ freezing law & 3-tier hierarchy |
| **F** | `tri_loop_54d_kappa1_kappa2_phases_v0.py` | `tri_loop_54d_kappa1_kappa2_phases_v0.txt` | Exact $\kappa_c$ phase diagram & unadjusted Part XI Phase I/II lepton–quark split |
| **G** | `tri_loop_coupled_multishell_54d_v0.py` | `tri_loop_coupled_multishell_54d_v0.txt` | Coupled $\hat{O}_8^{\otimes K}\otimes U^*$ exact $3\times 3$ Gram factorization, $C_Q = 1.000000$ |
| **H** | `tri_loop_42d_sm_matrix_map_v0.py` | `tri_loop_42d_sm_matrix_map_v0.txt` | 42D $X/Y$-decoupled SM exact 6-var map (`4.37e-16`), QCD/Weak decoupling |
| **I** | `tri_loop_multishell_critical_Kc_v0.py` | `tri_loop_multishell_critical_Kc_v0.txt` | 0th–3rd-order bases ($Q^3$ base $4/9$ Abelianization), $K_c(\varepsilon)$ & $p = 0.704710$ |
| **J** | `tri_loop_sm_QL_coexistence_v0.py` | `tri_loop_sm_QL_coexistence_v0.txt` | SM + $Q_L$ exact 5-var map (`3.44e-16`), coexistence saddles, simple-group necessity |
| **K** | `tri_loop_54d_su5_to_sm_breaking_v0.py` | `tri_loop_54d_su5_to_sm_breaking_v0.txt` | 54D $G_{\mathrm{SM}}$ 10-var closure (`1.38e-16`), 2 unstable modes, initial $\sin^2\theta_W < 3/8$ |
| **L** | `tri_loop_o8_multishell_dynamics_v0.py` | `tri_loop_o8_multishell_dynamics_v0.txt` | $O_8^{\otimes K}$ ($K=1\text{–}3$) exact dynamics, $K=2$ $R$-condensation, $K=3$ $\kappa\approx 0.70$ transition |
| **M** | `tri_loop_o8_2step_and_coupled_lock_v0.py` | `tri_loop_o8_2step_and_coupled_lock_v0.txt` | Sign-free 2-step $G_\kappa^{(2)}$ on $K=1\text{–}3$, $R$-condensation vs $K=3$ coexistence |
| **N** | `tri_loop_o8_higherK_dynamics_v0.py` | `tri_loop_o8_higherK_dynamics_v0.txt` | Exact diagonalization $C_{abcd}=\delta_{ac}\delta_{bd}M_{ab}$ (`0.000e+00`) & $K=1\text{–}6$ even/odd alternation |

---

## References

- **[A–G]** N. Kihara, *Triangle-Loop Product Rapid Reports A–G* (2026); Rapid Report G v1.1, Zenodo `10.5281/zenodo.24714533` (Concept DOI `10.5281/zenodo.24714296`).
- **[H]** N. Kihara, *Symmetry Required by Attraction: Triangle-Loop Contraction from Specific Initial Data*, `hexagon:2612.00191v1`, Zenodo Concept DOI `10.5281/zenodo.24734461` (2026).
- **[P10, P11]** N. Kihara, *Part X ($J_3(\mathbb{O})$ Three-Generation CP Violation and $\kappa_2$)* and *Part XI ($E_8$ Exact Crystal Theorem and Triple-Lock Window)* (2026).
- **[S, S-AF]** N. Kihara, *Unified Structure of the Triangle-Loop Product and 18-Paper Self-Review* (2026-11-30) and *Pure-Mathematics Synthesis of Rapid Reports A–F* (2026-12-01).
