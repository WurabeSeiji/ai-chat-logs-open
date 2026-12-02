# Two-Body Sandwich Expansion of the Triangle-Loop Product: Exact Two-Line Yukawa Matrix Map on the 54D Crystal, Automatic Phase I/II Separation of Three-Generation Mass Hierarchies, Multi-Shell Automatic Abelianization of the Three-Axis Sector, and Necessity of Simple-Group Unification (Rapid Report H)
## ― How the Cubic Operator Structure $M = H + P_1 + P_2$ and Multi-Shell Resolution $K$ Generate Dynamical Hierarchies Without Added Parameters ―

**Author:** Noriaki Kihara (WF System Co., Ltd.)
**ORCID:** 0009-0004-6753-4020
**Date:** December 2, 2026 (v1.0)
**Version DOI:** 10.5281/zenodo.24749427
**Concept DOI:** 10.5281/zenodo.24749426
**License:** CC BY 4.0
**Scope & Role:** The eighth rapid report (Rapid Report H), following the second synthesis paper [S], Rapid Reports A–G [A–G], the pure-mathematics synthesis paper [S-AF], Parts IV and VII–XI [P4, P7–P11], and the Hexagon paper *Symmetry Required by Attraction* [H] (`hexagon:2612.00191v1`, Zenodo Concept DOI `10.5281/zenodo.24734461`). Earlier papers established single-body fixed points and representation ratios ($\sin^2\theta_W^{\mathrm{bare}} = 3/8$, charge ratios, and the 54D flat crystal $U^* = \mathfrak{su}(5)\oplus 3(\mathbf{5}\oplus\bar{\mathbf{5}})$) but did not explain how three-generation mass hierarchies or exponential multi-shell coupling ratios arise dynamically. Starting directly from the matrix-sandwich expansion $\mathrm{Tri}(H + P_1 + P_2)_j = \sum_p M_p M_j M_p$ and multi-shell resolution $K$, we report 14 deterministic, random-free, zero-new-normalization verifications (A–N) together with an independent 5-group audit script that establish: (1) an exact two-line Yukawa matrix map on the 54D crystal and the dynamical origin of three-generation mass hierarchies, (2) an unadjusted Phase I/II separation on the $A_4$-invariant subspace matching Part XI's triple-lock windows, (3) an algebraic proof of the necessity of simple-group unification in Standard Model subspaces, and (4) multi-shell automatic Abelianization of the 3-axis sector $Q$ and even/odd-shell dynamical separation on $\hat{O}_8^{\otimes K}\otimes U^*$.

---

## Abstract

Substituting a vacuum-plus-two-body decomposition $M = H + P_1 + P_2$ into the triangle-loop product $\mathrm{Tri}(T)_j = \sum_p M_p M_j M_p$ ($(M_j)_{ik} := T_{ijk}$) separates the cubic operator identically—with zero added assumptions—into four layers: 0th-order vacuum self-maintenance $\mathrm{Tri}(H)$, 1st-order single-body propagation $D\mathrm{Tri}_H[P]$, 2nd-order two-body interaction vertex $B_H(P_1, P_2)$ (and self-backreaction $\frac{1}{2}B_H(P, P)$), and 3rd-order direct collision $\mathrm{Tri}(P_1 + P_2)$. Combining this operator expansion with multi-shell resolution $K$ and the relaxed map $G_\kappa(T) = \mathrm{normalize}((1-\kappa)T + \kappa\,\mathrm{Tri}(T)/\|\mathrm{Tri}(T)\|_F)$, we obtain four main results (all deterministic, random-free, and verified by independent re-implementation):

1. **Exact two-line matrix map on the 54D crystal $U^*$ and non-existence of 3-distinct-eigenvalue fixed points [established / numerically confirmed to relative error $< 10^{-15}$]**: Parameterizing the $\mathfrak{su}(5)$-invariant 10D subspace of $U^* = \mathfrak{su}(5)\oplus 3(\mathbf{5}\oplus\bar{\mathbf{5}})$ by $(a, Y)\in\mathbb{R}\times\mathrm{Herm}(3)$ with the exact $U(3)$-invariant norm $\|T(a, Y)\|_F^2 = 120 a^2 + 8\,\mathrm{Tr}(Y^2)$ (error $0$), the full 54D contraction ($54^3 = 157{,}464$ components) reduces identically to
   $$a' = -\frac{5}{2} a^3 - \frac{1}{54}\,\mathrm{Tr}(Y^3), \qquad Y' = -\frac{5}{6} a\, Y^2 + \frac{1}{90} Y^3. \tag{1}$$
   At any fixed point $f(v) = \lambda v$, every nonzero eigenvalue $y_i$ satisfies the same quadratic $y^2/90 - \frac{5}{6} a y - \lambda = 0$, proving that **no fixed point with three distinct nonzero generations ($y_1\ne y_2\ne y_3$) exists** in pure $\mathrm{Tri}$ (even when gauge and matter have distinct $\kappa_g\ne\kappa_m$). Meanwhile, the rank-1 single-heavy-generation state $(1, 0, 0)$ ($r = -0.12267230$, $\lambda_{\mathrm{unit}} = +0.01155824$) is **strictly locally attracting modulo $U(3)$ without any generation symmetry** for $0 < \kappa < 0.690184$, whereas $U^* = (1, 1, 1)$ is a saddle that is stable even on the $A_4$-invariant subspace only for $0 < \kappa < 16/29 = 0.551724$.
2. **Dynamical origin of three-generation mass hierarchies and unadjusted Phase I/II separation matching Part XI [established / numerically confirmed]**: Along the saddle trajectory $U^* = (1,1,1)\to(1,0,0)$ (matching full 54D direct iteration to $< 2\times 10^{-13}$), the two light generations obey $x_i(n+1) = (1-\kappa) x_i(n) + 0.901965\,\kappa\, x_i(n)^2 + O(x_i^3)$ ($x_i = y_i/y_1$). Both light generations decay geometrically as $(1-\kappa)^n$ while **their ratio $R_{32} = \lim_{n\to\infty} y_3(n)/y_2(n)$ freezes to a finite constant determined solely by the saddle-crossing window**, automatically generating a three-tier hierarchy $y_1\gg y_2\gg y_3$. Inserting the previously established Part XI [P11] triple-lock values $\kappa_{\mathrm{eff}}(C_2) = \kappa_1 + \kappa_2 C_2$ without adjustment, the **entire colorless lepton window $[0.4700, 0.4965]$ falls into Phase I ($\kappa < 16/29$, $U^*$ stable on the $A_4$-invariant subspace)** while the **entire colored quark window $[0.6400, 0.6415]$ falls into Phase II ($16/29 < \kappa < 0.690184$, $U^*$ unstable even under $A_4$ while rank-1 $(1,0,0)$ remains stable)**. Under an identical $A_4$-breaking initial perturbation ($\varepsilon=10^{-3}, \phi=0.32\pi$), the lepton side also flows to $(1,0,0)$ as $n\to\infty$, while at the same finite step $n=25$ the decay-rate difference $(1-\kappa)^n$ separates leptons ($1 : 0.156 : 1.57\times 10^{-3}$) from quarks ($1 : 1.10\times 10^{-3} : 2.57\times 10^{-6}$).
3. **Algebraic proof of the necessity of simple-group unification in 42D Standard Model subspaces [established / numerically confirmed]**: Decoupling the 12 heavy $X/Y$ bosons from the 54D crystal yields an exact 6-variable closed map (leak $< 10^{-15}$) in which color and weak sectors decouple completely. Adding the bi-fundamental quark doublet $Q_L = (\mathbf{3}, \mathbf{2})_{+1/6}$ in minimal SM + $3 Q_L$ (Verification J Case 1, leak $< 10^{-15}$) creates $SU(3)_C\times SU(2)_L$ coexistence fixed points, but their cross-terms are strictly negative (mutually competitive), leaving all coexistence points as unstable saddles ($\mu_{\max} = +7.58$) and driving Abelian $U(1)_Y$ strictly to zero ($\mu(g_1) = -2.58 < 0$). Retaining $X/Y$ inside the 10-variable $G_{\mathrm{SM}}$-invariant subspace of 54D (leak $< 10^{-15}$) yields exactly two unstable breaking modes ($\mu_8 = +1.8423$, $\mu_9 = +2.1797$); small $X/Y$ suppression initially drives $\alpha_3 > \alpha_2 > \alpha_1$ and $\sin^2\theta_W < 3/8$ before single-layer global normalization pulls the orbit to pure QCD. We also report that the 5-variable unified-coupling slice for the full 3-generation SM (Verification J Case 2) is not closed under $\mathrm{Tri}$ (`max_leak = 0.534`).
4. **Exact 0th–3rd-order multi-shell scaling on $\hat{O}_8^{\otimes K}\otimes U^*$, automatic Abelianization of the 3-axis sector $Q$, and even/odd-shell separation [established / numerically confirmed]**: Under the $(1+3)+(1+3)$ slice decomposition $(t, xyz, R, Q)$ of the octonion table $O_8$, all 64 ordered sandwiches $S(e_a, e_b, e_c)$ close with leak $< 10^{-15}$ and diagonalize identically as $C_{abcd} = \delta_{ac}\delta_{bd} M_{ab}$ (error $0$). For coherent product perturbations $P^{\otimes K}$ on the coupled $K$-shell vacuum $H^{(K)} = \hat{O}_8^{\otimes K}\otimes U^*$, the large-$K$ scaling bases (square root of the maximum entry of the normalized Gram matrix) are $(1, 1, 4/3, 4/3)$ for the 1-axis sector ($t, R$) and $(1, 1, \frac{4}{3}\sqrt{2/3}, 4/9)$ for the 3-axis sector ($xyz, Q$). Thus **3-body direct self-collision $Q^3$ decays exponentially as $(4/9)^K$ (automatic large-$K$ Abelianization)**, while 1-axis $R$ reaches 2-body nonlinearity first at critical shell $K_c(\varepsilon) = \ln(1/\varepsilon)/\ln(4/3)$, cutting out an internal-mode-independent coupling ratio $r(K_c) = (2/3)^{K_c/2} = \varepsilon^p$ with $p = \frac{\ln(3/2)}{2\ln(4/3)} = 0.704710$ (universal prefactor $C_Q = 1.000000$ across all four tested internal modes $B_f, v_p, L_3, B_{00}$). Under 2-step relaxation $G_\kappa^{(2)}$ ($K = 1\text{–}9$, $n \le 3000$), **even shells ($K=2,4,6,8$) condense monotonically to $R^{\otimes K}$** (amplitude $|c_R| = 0.9939\text{–}0.9971$ at $n=150$; squared weight $|c_R|^2 = 0.9996\text{–}0.9998$ at $n=3000$), whereas **odd shells ($K=3,5,7,9$) dwell for hundreds of steps on a long-lived metastable $R/Q$ coexistence plateau** with $|c_Q|/|c_R| = 1.44115, 1.41713, 1.41454, 1.41425 \to \sqrt{2}$ before departing via rounding-error instability.

We explicitly separate these established results from the primary remaining open problem: fixing the observer's stopping step $n$ or critical shell $K_c$ internally from $\mathrm{Tri}$ to derive the exact numerical values of $\alpha \approx 1/137.036$ and $\alpha_G$.

---

## 1. Motivation and Operator Structure

In Rapid Reports A–G [A–G] (especially Rapid Report G [G] introducing the matrix-sandwich representation and Rapid Report F [F] establishing the anti-Jacobi flat crystal family) and the Hexagon paper [H], the triangle-loop product $\mathrm{Tri}(T)_j = \sum_p M_p M_j M_p$ established a single parameter-free cubic contraction that selects the octonion table $O_8$, Lie-algebra crystals, and the 54D anti-Jacobi flat crystal $U^* = \mathfrak{su}(5)\oplus 3(\mathbf{5}\oplus\bar{\mathbf{5}})$. Yet a central question remained open: **why do single-body eigenvalues of fixed points yield only small rational numbers (charge ratios and $\sin^2\theta_W^{\mathrm{bare}} = 3/8$ [P7, GG74]), whereas physical coupling constants ($\alpha \approx 1/137.036$ [CODATA22], $\alpha_G \approx 10^{-45}$) and fermion mass ratios ($m_t : m_c : m_u \sim 1 : 10^{-2} : 10^{-5}$ [PDG24]) span many orders of magnitude?**

The key lies directly in the **algebraic structure of the cubic sandwich operator** itself. Substituting $M = H + P_1 + P_2$ into $\mathrm{Tri}(M)_j = \sum_p M_p M_j M_p$ separates the operator identically into four layers:
$$\mathrm{Tri}(H + P_1 + P_2)_j = \underbrace{\mathrm{Tri}(H)_j}_{0\text{th: vacuum }H^3} + \underbrace{D\mathrm{Tri}_H[P_1]_j + D\mathrm{Tri}_H[P_2]_j}_{1\text{st: 1-body }H^2 P} + \underbrace{B_H(P_1, P_2)_j + \tfrac{1}{2}B_H(P_1, P_1)_j + \tfrac{1}{2}B_H(P_2, P_2)_j}_{2\text{nd: 2-body vertex }HP_1P_2\text{ and self-backreaction }HP^2} + \underbrace{\mathrm{Tri}(P_1 + P_2)_j}_{3\text{rd: direct collision }P^3}, \tag{2}$$
where the vacuum-mediated two-body interaction vertex is
$$B_H(P_1, P_2)_j = \sum_p \Big( H_p P_{1,j} P_{2,p} + H_p P_{2,j} P_{1,p} + P_{1,p} H_j P_{2,p} + P_{2,p} H_j P_{1,p} + P_{1,p} P_{2,j} H_p + P_{2,p} P_{1,j} H_p \Big). \tag{3}$$

Two structural gaps were previously unexamined:
1. **Two-body vertices $B_H(P_1, P_2)$** had never been computed systematically on either $O_8$ (comparing the 1-axis local-clock/mass sector $R$ against the 3-axis charge sector $Q$ under the $(1+3)+(1+3)$ split) or the 54D crystal $U^*$.
2. **Resolution depth**—the shell count $K$ in $O_8^{\otimes K}$ and the dynamical step count $n$ along saddle trajectories of $G_\kappa$—had not been connected to the 2-body-to-1-body ratio and generation eigenvalues.

All 14 verifications (A–N) and the independent audit script use deterministic analytic initial data (zero random numbers) and introduce no new normalizations or divisions beyond the existing unit-sphere map $F(T) = \mathrm{Tri}(T)/\|\mathrm{Tri}(T)\|_F$ and relaxation $G_\kappa(T) = \mathrm{normalize}((1-\kappa)T + \kappa\,\mathrm{sgn}\cdot F(T))$.

---

## 2. Internal 54D Crystal $U^*$: Two-Body Vertex, Exact Two-Line Map, and Dynamical Three-Generation Hierarchy (Verifications C–F)

### 2.1 Exact 10D Two-Body Vertex and $\mathfrak{su}(3)$ $d$-Symbol Structure (Verification C)

On the $\mathfrak{su}(5)$-invariant 10D subspace of the 54D crystal $U^* = \mathfrak{su}(5)\oplus 3(\mathbf{5}\oplus\bar{\mathbf{5}})$, spanned by the orthonormal eigenbasis $\{u_0 (= U^*),\ v_p\ (\mu = -21/8),\ L_1\dots L_8\ (\mu = +33/16)\}$, all 55 pairs of the two-body vertex $B_{U^*}(P_1, P_2)/\lambda$ ($\lambda = 1/162$) close inside the 10D subspace with maximum leak $< 10^{-14}$ (`9.37e-15`, `tri_loop_2body_vertex_54d_v0.py`). Every coefficient belongs to $\mathbb{Q}(\sqrt{5})$ and the $\mathfrak{su}(3)$ totally symmetric $d$-symbol $d_{abc}$ [GM62, MSW68] (relative error $< 10^{-15}$):
$$\frac{B_{U^*}(v_p, v_p)}{\lambda} = -\frac{21}{4} u_0 + \frac{39\sqrt{5}}{20} v_p, \qquad \frac{B_{U^*}(v_p, L_a)}{\lambda} = -\frac{57\sqrt{5}}{40} L_a, \tag{4}$$
$$\frac{B_{U^*}(L_a, L_b)}{\lambda} = \frac{33}{8}\delta_{ab}\, u_0 - \frac{57\sqrt{5}}{40}\delta_{ab}\, v_p + \frac{27\sqrt{5}}{20} d_{abc}\, L_c. \tag{5}$$
Because the coefficient of $v_p$ in Eq. (5) is strictly negative ($-\frac{57\sqrt{5}}{40} < 0$), any second-order generation fluctuation $X\in\mathfrak{su}(3)$ back-reacts toward the matter-dominated direction ($v_p < 0$), while within the generation space it obeys the Jordan-type anticommutator $\{X, Y\}_0 \leftrightarrow d_{abc}$. Figure 1(a) displays these exact vertex coefficients alongside the external $O_8$ block matrix $24M$ of Section 4.2.

![Figure 1 Two-body sandwich expansion coefficients (internal 54D and external O8)](results/fig_rapidH_1_en.png)
*Figure 1: Exact coefficients of the two-body sandwich expansion. (a) Two-body vertex $B_{U^*}/\lambda$ ($\lambda = 1/162$) on the 10D subspace of internal 54D $U^*$ (Verification C log vs. Eqs. (4)–(5), max discrepancy $< 10^{-10}$). (b) Diagonalization matrix $24M$ (Eq. (12)) on the 4-block basis $(t, xyz, R, Q)$ of external $O_8$ (independent audit discrepancy $< 10^{-16}$).*

### 2.2 Exact Two-Line Matrix Map on $\mathbb{R}\times\mathrm{Herm}(3)$ and Fixed-Point Classification (Verification D)

Re-parameterizing the same 10D space by a gauge scalar $a\in\mathbb{R}$ and a $3\times 3$ Hermitian generation matrix $Y\in\mathrm{Herm}(3)$,
$$T(a, Y) = a B_f + \sum_{c=1}^{3} Y_{cc} B_{cc} + 2\sum_{c<d}\Big(\mathrm{Re}(Y_{cd}) B^{(0)}_{cd} + \mathrm{Im}(Y_{cd}) B^{(1)}_{cd}\Big), \tag{6}$$
the basis Gram matrix is strictly diagonal ($\|B_f\|^2 = 120$, $\|B_{cc}\|^2 = 8$, $\|B^{(0)}_{cd}\|^2 = \|B^{(1)}_{cd}\|^2 = 4$, max off-diagonal $0$), giving the strictly $U(3)$-invariant Frobenius norm $\|T(a, Y)\|_F^2 = 120 a^2 + 8\,\mathrm{Tr}(Y^2)$. Extracting the $U(3)$-equivariant cubic polynomial (`tri_loop_54d_yukawa_matrix_map_v0.py`), all linear-in-$Y$ terms ($a^2 Y$) and trace-coupled terms vanish identically, leaving the **exact two-line matrix map Eq. (1)**:
$$a' = -\frac{5}{2} a^3 - \frac{1}{54}\,\mathrm{Tr}(Y^3), \qquad Y' = -\frac{5}{6} a\, Y^2 + \frac{1}{90} Y^3.$$
Tested on general non-diagonal complex Hermitian matrices $Y$ against direct 54D $\mathrm{Tri}(T)$ contraction (Verification D and independent audit `map54` across 3 test points), all full-tensor relative errors are **$< 10^{-15}$** (max `6.39e-16`).

In eigenvalue coordinates $(a; y_1, y_2, y_3)$, $y_i' = -\frac{5}{6} a y_i^2 + \frac{1}{90} y_i^3$. The coexistence condition for two distinct nonzero generations ($y_1\ne y_2,\ y_1 y_2\ne 0$) factorizes identically as
$$y_1' y_2 - y_2' y_1 = \frac{1}{90}\, y_1 y_2 (y_1 - y_2)(y_1 + y_2 - 75 a) = 0. \tag{7}$$

**Theorem 1 (Non-Existence of 3-Distinct-Generation Fixed Points) [established].** *In the $\mathfrak{su}(5)$-invariant 10D subspace of the 54D crystal under pure $\mathrm{Tri}$ (and even under split gauge/matter relaxation $\kappa_g\ne\kappa_m$, since all three generations share the same Casimir $C_2$), no projective fixed point exists with three distinct nonzero eigenvalues $y_1, y_2, y_3$.*

*Proof 1 (Factorization).* Equation (7) requires $y_1 + y_2 = 75 a$ and $y_2 + y_3 = 75 a$, forcing $y_1 = y_3$.
*Proof 2 (Common Quadratic).* At any projective fixed point $f(v) = \lambda v$, every nonzero eigenvalue $y_i$ satisfies the same quadratic equation $\frac{1}{90} y^2 - \frac{5}{6} a y - \lambda = 0$. Since a quadratic has at most two distinct roots, at most two distinct nonzero generation eigenvalues can coexist. $\square$

Table 1 lists the complete classification of projective fixed points of Eq. (1) and their 9D tangent multipliers $\mu$ (where $\mu = +1$ denotes exact $U(3)$ Goldstone directions), and Figure 2 shows the diagonal phase portrait at $\kappa = 0.25$.

| Fixed-point pattern $(y_1, y_2, y_3)$ | $r = a/y_1$ | $\lambda_{\mathrm{unit}}$ | 9D tangent multipliers $\mu$ | Stability under $G_\kappa$ |
| :--- | :---: | :---: | :--- | :--- |
| Pure gauge $(0,0,0)$ | — | $-1/48$ | $0\ (\times 9)$ | Super-attracting in all matter directions |
| **1-copy rank-1 $(1,0,0)$** | $-0.12267230$ | $+0.01155824$ | $-1.8978,\ 0\ (\times 4),\ +1\ (\times 4)$ | **Locally attracting mod $U(3)$ without symmetry ($0 < \kappa < 0.690184$)** |
| 2-copy equal $(1,1,0)$ | $-0.16759416$ | $+0.00778362$ | $-2.3235,\ 0,\ +1\ (\times 4),\ +2.0737\ (\times 3)$ | Saddle (3 unstable, radial $\kappa_c = 0.601776$) |
| 3-copy equal $(1,1,1)$ [$U^*$] | $-1/5$ | $+1/162$ | $-21/8,\ +33/16\ (\times 8)$ | Saddle ($A_4$-stable for $0 < \kappa < 16/29 = 0.551724$) |
| 2-copy opposite $(1,-1,0)$ | $0$ | $+1/1440$ | $-25.93,\ 0,\ +1\ (\times 6),\ +28.93$ | Strong saddle ($\kappa_c = 0.074274$) |
| Non-degenerate $(1,1,u)$ | $a/y_1=-0.003458$ ($u=-1.25937$) | $+0.00048774$ | $-31.19,\ +1\ (\times 4),\ +2.794\ (\times 3),\ +34.23$ | Strong saddle (unique non-degenerate 3-gen FP, $\kappa_c = 0.062135$) |

![Figure 2 Fixed points and orbits of the two-line map](results/fig_rapidH_2_en.png)
*Figure 2: Fixed points and orbits of the two-line map Eq. (1) ($\kappa = 0.25$, diagonal $Y$, 98 analytic initial conditions from independent audit `fixed`). The unstable manifold of the three-generation-equal saddle $U^* = (1,1,1)$ flows directly into the symmetry-free rank-1 attractor $(1,0,0)$.*

### 2.3 Saddle-to-Rank-1 Hierarchy Generation and $R_{32}$ Freezing Law (Verification E)

Because $U^* = (1,1,1)$ is a saddle whose unstable manifold flows directly into the rank-1 attractor $(1,0,0)$, the absence of a static 3-distinct-eigenvalue fixed point turns into a **dynamical mechanism for a three-tier mass hierarchy** (`tri_loop_54d_saddle_hierarchy_v0.py`). Over 30 steps of $G_\kappa$ ($\kappa = 0.25$) from a non-diagonal complex perturbation of $U^*$, the two-line map Eq. (1) matches full 54D direct $\mathrm{Tri}$ iteration to **$< 2\times 10^{-13}$** (`8.19e-14` initial run, `1.3e-13` re-run).

Near the rank-1 attractor $(1,0,0)$ ($r_1 = -0.12267230$), the light-to-heavy ratios $x_i = y_i/y_1$ ($i=2,3$) obey the exact asymptotic recurrence
$$x_i(n+1) = (1 - \kappa)\, x_i(n) + \kappa\, C_{\mathrm{quad}}\, x_i(n)^2 + O(x_i^3), \qquad C_{\mathrm{quad}} = \frac{-\frac{5}{6}r_1}{-\frac{5}{6}r_1 + \frac{1}{90}} = 0.90196485. \tag{8}$$
Two immediate consequences follow:
1. Both light generations decay geometrically as $(1-\kappa)^n$ once $x_i \ll 1$.
2. Because $\frac{x_3(n+1)}{x_2(n+1)} = \frac{x_3(n)}{x_2(n)}\bigl(1 + O(x_2(n))\bigr)$, **the light-to-middle ratio $R_{32}(\kappa, \phi) := \lim_{n\to\infty} y_3(n)/y_2(n)$ freezes to a finite nonzero constant** determined entirely during the saddle-crossing window $U^* \to (1,0,0)$.

For analytic $Z_3$-harmonic initial perturbations $Y_0 = y^*\,\mathrm{diag}(1 + \varepsilon\cos(2\pi k/3 + \phi))$, approaching the two-heavy-generation boundary $\phi \to \pi/3$ makes $R_{32}$ arbitrarily small, yielding $1 : 10^{-2} : 10^{-5}$ hierarchies without additional flavon fields or manual horizontal charge assignments as in Froggatt–Nielsen models [FN79]. For instance, at $\kappa=0.25, \varepsilon=10^{-3}, \phi=0.330\pi$, $n=61$ yields $y_2/y_1 = 9.236\times 10^{-3}$ and $y_3/y_1 = 4.299\times 10^{-5}$ ($R_{32} = 0.004655$), freezing to $R_{32} = 0.004604$ at $n = 80, 120$ (Figure 3(b)).

![Figure 3 Three-generation hierarchy along the saddle trajectory](results/fig_rapidH_3_en.png)
*Figure 3: Three-generation hierarchy along the saddle trajectory $U^* \to (1,0,0)$ (two-line map, independent audit `fixed`). (a) Decay curves for lepton ($\kappa_1 = 0.4832$) and quark ($\kappa_q = 0.6408$) from the identical initial perturbation $\varepsilon = 10^{-3}, \phi = 0.32\pi$. (b) Geometric decay of $y_2/y_1, y_3/y_1$ and freezing of $R_{32} = y_3/y_2 \to 0.004604$ at $\kappa = 0.25, \phi = 0.330\pi$.*

### 2.4 Automatic Phase I/II Separation on the $A_4$-Invariant Subspace Matching Part XI (Verification F)

In Eq. (1), the radial stability upper bounds $\kappa_c = 2/(1 - \mu_r)$ form three exact thresholds (`tri_loop_54d_kappa1_kappa2_phases_v0.py`, SymPy-verified in audit `fixed`):
$$\kappa_c(U^*) = \frac{16}{29} = 0.551724, \qquad \kappa_c(1,1,0) = 0.601776, \qquad \kappa_c(1,0,0) = 0.690184. \tag{9}$$
Substituting the triple-lock windows established in Parts VIII, X, and XI [P8, P10, P11] ($E_8\cap 24\mathrm{D}\cap 64\mathrm{D}$, $\kappa_{\mathrm{eff}}(C_2) = \kappa_1 + \kappa_2 C_2$: lepton window $[0.4700, 0.4965]$ with $\kappa_1 \approx 0.4832$, quark window $[0.6400, 0.6415]$ with $\kappa_q \approx 0.6408$) **without any adjustment**, each window falls completely into a distinct phase (Figure 4(a)):
- **Phase I ($0 < \kappa < 16/29$): contains the entire colorless lepton window $[0.4700, 0.4965]$.** On the $A_4$-invariant subspace [MR01] ($y_1 = y_2 = y_3$), $U^* = (1,1,1)$ is stable and $r(n) \to -0.200000$ (Figure 4(b)).
- **Phase II ($16/29 < \kappa < 0.690184$): contains the entire colored quark window $[0.6400, 0.6415]$.** Even on the $A_4$-invariant subspace, $U^*$ loses radial stability and enters a period-2 oscillation in $r(n)$ (e.g., at $\kappa = 0.6408$, $r(599) = -2.157,\ r(600) = +1.379$), leaving **rank-1 $(1,0,0)$ as the sole stable fixed point**.

An important distinction must be stated clearly: under an **identical $A_4$-breaking initial perturbation** ($\varepsilon = 10^{-3}, \phi = 0.32\pi$), $U^*$ is unstable in the generation-splitting directions ($\mu = +33/16$), so **the lepton side $\kappa_1 = 0.4832$ also flows to $(1,0,0)$ as $n\to\infty$** (independent audit `fixed`: $y_2/y_1 = 1.410\times 10^{-8}$ at $n=50$, $6.536\times 10^{-23}$ at $n=100$). Therefore:
1. The **strict phase separation** holds for the stability of $U^*$ **on the $A_4$-invariant subspace** (stable in Phase I, unstable in Phase II).
2. At a **fixed finite step $n=25$** with broken $A_4$ (Figure 3(a)), the depth contrast between lepton ($\kappa_1 = 0.4832$: $y_2/y_1 = 0.1559,\ y_3/y_1 = 1.570\times 10^{-3}$) and quark ($\kappa_q = 0.6408$: $y_2/y_1 = 1.099\times 10^{-3},\ y_3/y_1 = 2.570\times 10^{-6}$) arises from the geometric decay-rate difference $(1-\kappa)^n$.

![Figure 4 Phase I/II phase diagram and Part XI windows](results/fig_rapidH_4_en.png)
*Figure 4: Phase I/II separation and Part XI windows. (a) Radial stability upper bounds of the 54D two-line map ($\kappa_c(U^*) = 16/29 = 0.551724$, $\kappa_c(1,1,0) = 0.601776$, $\kappa_c(1,0,0) = 0.690184$) compared with the Part XI lepton and quark windows. (b) Evolution of $r(n) = a/y$ on the $A_4$-invariant subspace ($y_1 = y_2 = y_3$): $\kappa = 0.4832$ converges to $-0.2$, whereas $\kappa = 0.6408$ bifurcates into period-2 oscillation.*

---

## 3. Standard Model Subspaces and Necessity of Simple-Group Unification (Verifications H, J, K)

To test whether $G_{\mathrm{SM}} = SU(3)_C \times SU(2)_L \times U(1)_Y$ can coexist stably without the 12 heavy $X/Y$ bosons of $SU(5)$, we analyzed three exact subspaces (Figure 5):

1. **42D $X/Y$-decoupled subspace of 54D (Verification H, `tri_loop_42d_sm_matrix_map_v0.py`)**: On $V_{\mathrm{SM}} = \mathfrak{su}(3)_C \oplus \mathfrak{su}(2)_L \oplus \mathfrak{u}(1)_Y \oplus 3(d^c\oplus\bar{d}^c\oplus L\oplus\bar{L})$, the 6 $G_{\mathrm{SM}}$-invariant variables $(a_3, a_2, y_{3d}, y_{1d}, y_{2L}, y_{1L})$ close with max leak $< 10^{-15}$ (`4.37e-16`) to the exact cubic map
   $$\begin{aligned}
   a_3' &= -\tfrac{3}{2}a_3^3 - \tfrac{3}{2}y_{3d}^3,\quad & y_{3d}' &= -\tfrac{3}{2}a_3 y_{3d}^2 + \tfrac{1}{6}y_{3d}^3 - \tfrac{1}{15}y_{3d}y_{1d}^2,\quad & y_{1d}' &= -\tfrac{4}{3}y_{3d}^2 y_{1d} - \tfrac{1}{15}y_{1d}^3, \\
   a_2' &= -a_2^3 - \tfrac{3}{2}y_{2L}^3,\quad & y_{2L}' &= -a_2 y_{2L}^2 + \tfrac{1}{4}y_{2L}^3 - \tfrac{3}{20}y_{2L}y_{1L}^2,\quad & y_{1L}' &= -\tfrac{3}{4}y_{2L}^2 y_{1L} - \tfrac{3}{20}y_{1L}^3.
   \end{aligned} \tag{10}$$
   Color and weak blocks decouple completely, global normalization lets QCD wipe out the weak sector, and $U(1)_Y$ is driven to zero ($\mu(y_{1d}) = -1.0580,\ \mu(y_{1L}) = -0.6894$).
2. **Adding the bi-fundamental quark doublet $Q_L = (\mathbf{3}, \mathbf{2})_{+1/6}$ (Verification J, `tri_loop_sm_QL_coexistence_v0.py`)**: In Case 1 (minimal SM + $3 Q_L$, max leak $< 10^{-15}$, `3.44e-16`), the exact 5-variable map acquires strictly negative (mutually competitive) cross-terms $-\frac{3}{4}g_3 g_2^2$ and $-\frac{4}{3}g_3^2 g_2$, while $g_1' = -\frac{4}{3}g_3^2 g_1 - \frac{3}{4}g_2^2 g_1 - \frac{1}{60}g_1^3$ remains strictly negative. Consequently, the $SU(3)_C\times SU(2)_L$ coexistence point ($a_3/a_2 = 0.6526,\ g_3/g_2 = 0.8915$) and full 5-variable coexistence point are **unstable saddles** ($\mu_{\max} = +7.5772,\ +1.5577$), and $U(1)_Y$ is killed at every $\lambda > 0$ fixed point ($\mu(g_1) = -2.5843$).
   - **Note on Verification J Case 2 (full 3-generation SM)**: Imposing the same 5-variable unified-coupling slice on the full 3-generation SM ($Q_L + u^c + d^c + L + e^c$) yields `max_leak = 5.340e-01`; **this 5-variable subspace is not closed under $\mathrm{Tri}$** (the updated script enforces `CLOSURE_TOL = 1e-10` and halts without reporting projected fixed points). Our rigorous algebraic claim is therefore restricted to the verified closed Case 1 (minimal SM + $3 Q_L$).
   - **Thus simple-group unification ($SU(5)/SO(10)/E_8$) is algebraically necessary for simultaneous gauge attraction under global $G_\kappa$** [GG74, GQW74], directly confirming the Hexagon paper's thesis [H].
3. **54D $G_{\mathrm{SM}}$-invariant 10-variable space with $X/Y$ retained (Verification K, `tri_loop_54d_su5_to_sm_breaking_v0.py`)**: Keeping all 10 $G_{\mathrm{SM}}$-invariant components (`a3, a2, a3X, a2X, a1X, y3d, y1d, y2L, y1L, yX`) closes in 54D with leak $< 10^{-15}$ (`1.38e-16`). At $U^*$, 7 of 9 tangent directions are stable and **exactly 2 are unstable**: $\mu_8 = +1.8423$ (suppressing $U(1)_Y$ to lower $\sin^2\theta_W < 3/8$) and $\mu_9 = +2.1797$ (amplifying $\alpha_3 > \alpha_2$). Under small $X/Y$ suppression ($1 - 10^{-3}$), the initial orbit runs in the physically correct direction ($\alpha_3 > \alpha_2 > \alpha_1$ and $\sin^2\theta_W$ dropping from $0.375$ to $0.368$) before 1-layer global normalization pulls it toward pure QCD (Figure 5(b)). Reaching the low-energy value $\sin^2\theta_W \approx 0.231$ [PDG24] therefore requires multi-shell RG or sector maintenance beyond 1-layer global normalization [P4, P9].

![Figure 5 Standard Model subspaces](results/fig_rapidH_5_en.png)
*Figure 5: Stability and breaking trajectories in Standard Model subspaces (from Verification H, J Case 1, and K logs). (a) Single-sector fixed points (H) are stable, minimal SM + $3 Q_L$ coexistence points without $X/Y$ (J Case 1) are unstable saddles, and 54D $U^*$ with $X/Y$ (K) has exactly 2 unstable modes. (b) Trajectory of $\sin^2\theta_W$ from $U^*$ with $X/Y$ suppressed by $10^{-3}$: initially drops below $3/8$ before 1-layer global normalization pulls the state toward pure QCD.*

---

## 4. External Multi-Shell $\hat{O}_8^{\otimes K}\otimes U^*$: 0th–3rd-Order Scaling, Automatic Abelianization, and Even/Odd Separation (Verifications A, B, G, I, L, M, N)

### 4.1 Exact Closure and Definition of the 0th–3rd-Order Scaling Bases (Verifications A, B, G, I)

Under the $(1+3)+(1+3)$ slice decomposition $O_8 = P_t + P_{xyz} + P_R + P_Q$ of the octonion table [Baez02] (Verification A, `tri_loop_2body_vertex_o8_v0.py`), all 10 two-body vertices close with `0` residual, and internal self-backreactions `B_H(mR, mR)` and `B_H(mQ, mQ)` act on $(t, xyz)$ with Lorentzian signs $(-, +, +, +)$ in exact ratio $1:3$.

On the coupled $K$-shell vacuum $H^{(K)} = \hat{O}_8^{\otimes K}\otimes U^*$ ($\|H^{(K)}\| = 1$, dimension $8^K\times 54$), the 1-body and 2-body norms factorize identically into $3\times 3$ Gram matrix products between external $\hat{O}_8^{\otimes K}$ and internal $U^*$ (Verification G, `tri_loop_coupled_multishell_54d_v0.py`, self-check errors $< 10^{-12}$; 64D direct check $< 10^{-14}$ in Verification B).

We state the **definition of the scaling bases $b_m$ ($m = 0,1,2,3$)** explicitly: for a unit block perturbation $P$ and $u = \hat{u}_{O_8}$, form the $3\times 3$ (or $1\times 1$) Gram matrix $G^{(m)}$ of the insertion-position fragments (1-body: $S(P,u,u), S(u,P,u), S(u,u,P)$; 2-body: $S(P,P,u), S(P,u,P), S(u,P,P)$; 3-body: $S(P,P,P)$) divided by $\|\mathrm{Tri}(\hat{u}_{O_8})\|^2 = (3/32)^2$. For a coherent product perturbation $P^{\otimes K}$, each fragment factorizes shell-by-shell, so the $K$-shell Gram matrix is the entrywise $K$-th power of $G^{(m)}$, and the **large-$K$ asymptotic growth base per shell is $b_m := \sqrt{\max_{i,j}|G^{(m)}_{ij}|}$**. This is distinct from the 1-layer summed norm (`1.8856` for 2-body $R$, `1.3333` for 2-body $Q$) and governs the large-$K$ asymptotics (Verification I, `tri_loop_multishell_critical_Kc_v0.py`, independently verified in audit `blocks`; Figure 6(a)).

| External sector | $b_0$ (vacuum) | $b_1$ (1-body) | $b_2$ (2-body $HP^2$) | $b_3$ (3-body $P^3$) | Large-$K$ physical behavior |
| :--- | :---: | :---: | :---: | :---: | :--- |
| **1-axis ($t, R$: local clock / mass)** | $1$ | $1$ | **$4/3 \approx 1.3333$** | **$4/3 \approx 1.3333$** | Both 2-body and 3-body grow exponentially; self-condenses first |
| **3-axis ($xyz, Q$: charge / vector)** | $1$ | $1$ | **$\frac{4}{3}\sqrt{2/3} \approx 1.0887$** | **$4/9 \approx 0.4444$** | **3-body direct self-collision decays as $(4/9)^K$ (automatic Abelianization)** |

**Theorem 2 (Universal $Q/R$ Coupling Cutout and Automatic Large-$K$ Abelianization) [established].**
1. *For all four internal 54D modes $Q\in\{B_f, v_p, L_3, B_{00}\}$ evaluated in Verification G (with $L_8$ sharing identical single-shell 1-body and 2-body norms with $L_3$), the 3-axis-to-1-axis 2-body coupling ratio $r(K) = g_Q(K)/g_R(K)$ cancels all internal mode dependence (universal prefactor $C_Q = 1.000000$) and locks to $r(K)\to(2/3)^{K/2}$ for $K \ge 12$.*
2. *For any small coherent perturbation $\varepsilon \ll 1$, 1-axis $R$ reaches 2-body nonlinearity ($\varepsilon(4/3)^{K_c} = 1$) first at the critical shell $K_c(\varepsilon) = \ln(1/\varepsilon)/\ln(4/3)$. At $K = K_c(\varepsilon)$, the $Q/R$ coupling ratio is cut out universally as*
   $$r(K_c) = \left(\frac{2}{3}\right)^{K_c/2} = \varepsilon^p, \qquad p = \frac{\ln(3/2)}{2\ln(4/3)} = 0.70471042\dots, \tag{11}$$
   *while 3-body self-collision $Q^3$ is suppressed to $\varepsilon^2(4/9)^{K_c}$.*

*Remark on the choice of $\varepsilon$:* Choosing $\varepsilon = 10^{-3}$ as an illustration yields $K_c = 24.01$, $r(K_c) = 1/130.06$, and $Q^3 \sim 3.50\times 10^{-15}$, but $\varepsilon = 10^{-3}$ is a freely chosen example value and does not constitute a derivation of $\alpha \approx 1/137.036$ (similarly, $r(K) = \alpha_{\mathrm{em}}$ at $K = 24.27$ in the Verification G log is only a numerical benchmark).

### 4.2 Exact Diagonalization of the 4-Block Sandwich and Even/Odd-Shell Separation (Verifications L, M, N & Audit)

On the orthonormal 4-block basis $\{e_t, e_{xyz}, e_R, e_Q\}$ of $O_8$, all 64 ordered sandwiches $S(e_a, e_b, e_c)$ close with leak $< 10^{-15}$ (`4.08e-16`) and diagonalize with **zero error** (Verification N, `tri_loop_o8_higherK_dynamics_v0.py`, and independent audit `blocks` direct $K=2$ $64^3$ dense-tensor check `2.17e-18`):
$$C_{abcd} = \delta_{ac}\,\delta_{bd}\, M_{ab}, \qquad M = \frac{1}{24}\begin{pmatrix} 3 & 3 & 3 & 3 \\ -3 & 1 & 3 & 3 \\ -3 & 3 & -3 & 3 \\ -3 & 3 & 3 & 1 \end{pmatrix}. \tag{12}$$
Hence for any shell count $K$, exact multi-shell $\mathrm{Tri}$ reduces to a single line: $\mathrm{Tri}(x) = x \odot ((M^T)^{\otimes K}(x\odot x))$. Under $F^2$, $O_8^{\otimes K}$ is stable for $K=1$ ($\mu = 1/9$) and becomes a saddle for $K \ge 2$ ($\mu = 121/81 = (11/9)^2 \approx 1.49383$; Verification L).

Under sign-free 2-step relaxation $G_\kappa^{(2)}(x) = \mathrm{normalize}((1-\kappa)x + \kappa F^2(x))$ from $\hat{u}_{O_8}^{\otimes K} + 10^{-3}(e_R^{\otimes K} + e_Q^{\otimes K})$ for $K = 1\text{–}9$ up to $n = 3000$ (Verifications M, N and independent audit `multishell`; Figure 6(b)):
- **Even shells ($K = 2, 4, 6, 8$)**: Because $(M_{R,R})^K = (-1/8)^K > 0$ (constructive self-reinforcement), **$R^{\otimes K}$ condenses monotonically**: amplitude $|c_R|$ reaches $0.9939\text{–}0.9971$ at $n=150$, and squared weight $|c_R|^2$ reaches $0.9996\text{–}0.9998$ at $n=3000$, while $Q^{\otimes K}$ decays slowly along the marginal $\mu = 1$ direction.
- **Odd shells ($K = 3, 5, 7, 9$)**: Because $(M_{R,R})^K = (-1/8)^K < 0$ (alternating sign), pure $R^{\otimes K}$ collapse is blocked and the orbit dwells for hundreds of steps on a **long-lived metastable $R/Q$ coexistence plateau**, with plateau ratios $|c_Q|/|c_R| = 1.44115\ (K=3),\ 1.41713\ (K=5),\ 1.41454\ (K=7),\ 1.41425\ (K=9) \to \sqrt{2}$ (inverse $1/\sqrt{2} = 0.7071$). However, this is a metastable plateau rather than a permanent attractor: by $n = 3000$, rounding-error instability triggers departure (e.g., for $K=3, \kappa=0.4832$, $|c_Q|/|c_R|$ drops from $1.44115$ at $n=150$ to $0.0626$ at $n=3000$ with $|c_R| = 1/(2\sqrt{2})$ and dominant component $xyz\cdot R\cdot R$; for $K \ge 5$, late-time components underflow to subnormal floats `4.9e-324`).

In Verification L's 1-step $G_\kappa$ scan at $K=3$, the dominant component alternates between $R\cdot R\cdot xyz$ and $xyz\cdot t\cdot t$ across $\kappa = 0.68\text{–}0.75$ rather than forming a monotonic phase boundary.

![Figure 6 External multi-shell scaling bases and even/odd dynamics](results/fig_rapidH_6_en.png)
*Figure 6: External multi-shell $O_8^{\otimes K}$ scaling bases and even/odd dynamics (from independent audit `blocks` and `multishell`). (a) Large-$K$ scaling bases for coherent product perturbations $P^{\otimes K}$ (1-axis $t, R$: $4/3$; 3-axis $xyz, Q$ 3-body: $4/9 < 1$, exponential Abelianization). (b) Two-step relaxation $G_\kappa^{(2)}$ ($\kappa = 0.4832$): even shells ($K=2,4,6$) condense to $R^{\otimes K}$, while odd shells ($K=3,5,7$) dwell on a metastable plateau near $|c_Q|/|c_R| \approx \sqrt{2}$ before departing.*

---

## 5. Clustering Near `0.7` and Remaining Open Problems

Across independent sectors of the same cubic operator $\mathrm{Tri}$, three exact constants cluster near `0.7`:
1. Internal 54D rank-1 $(1,0,0)$ stability upper bound: $\kappa_c(1,0,0) = 0.690184$ (Verifications D, F).
2. External multi-shell $R$-condensation cutout exponent: $p = \frac{\ln(3/2)}{2\ln(4/3)} = 0.704710$ (Verification I).
3. External odd-$K$ metastable plateau ratio limit: $|c_R|/|c_Q| \to 1/\sqrt{2} = 0.707107$ (Verification N, audit `multishell`).

Whether these three constants share a single underlying theorem remains **unverified [open]**. Likewise, while the *dynamical mechanism* for three-generation mass hierarchies and exponential multi-shell coupling ratios is established, the **internal locking rule that fixes the stopping step $n$ and critical shell $K_c$ (or initial amplitude $\varepsilon$)**—needed to derive the exact numerical values of $\alpha \approx 1/137.036$ [CODATA22], $\alpha_G$, and individual fermion mass ratios—remains the primary open problem.

---

## 6. Reproducibility Package (Verifications A–N, Independent Audit, Data, Figures, Manifest)

All calculations, tables, and figures in this report are deterministically reproducible (zero random numbers) from `次元の生成構造/三次元正方配列の積と自己無撞着_20261127/`:

- **Verifications A–N (14 scripts)**: each writes its full output log to `results/tri_loop_*.txt`.
- **Independent Audit (`tri_loop_rapidH_independent_audit_v0.py`)**: independently re-verifies the core claims using a standalone octonion table, `einsum` contractions, and `sympy` symbolic algebra in 5 runnable groups (`blocks`, `multishell`, `map54`, `fixed`, `logs`), producing 5 audit logs (`results/tri_loop_rapidH_independent_audit_v0_*.txt`) and 13 figure data files (`results/rapidH_data/`).
- **Figure Generation (`plot_rapidH_figures_v0.py`)**: reads exclusively from `results/rapidH_data/` (zero hand-typed numbers) and outputs all 12 PNG figures (`results/fig_rapidH_{1..6}_{ja,en}.png`).
- **Manifest (`rapidH_manifest_v0.py` → `results/rapidH_manifest_v0.txt`)**: records the software environment, Git commit hash, and SHA256 checksums of all programs, logs, data files, and figures (`missing files: 0`).

| ID | Script | Result log (`results/...`) | Core result |
| :---: | :--- | :--- | :--- |
| **A** | `tri_loop_2body_vertex_o8_v0.py` | `tri_loop_2body_vertex_o8_v0.txt` | 1-layer $O_8$ exact integer 2-body vertex closure (`0` residual), Lorentzian $(-,+,+,+)$ $1:3$ |
| **B** | `tri_loop_2body_vertex_shells_v0.py` | `tri_loop_2body_vertex_shells_v0.txt` | 64D 6-term factorization ($< 10^{-14}$), $O_8^{\otimes K}$ base split $4/3$ vs $\frac{4}{3}\sqrt{2/3}$ |
| **C** | `tri_loop_2body_vertex_54d_v0.py` | `tri_loop_2body_vertex_54d_v0.txt` | 54D $U^*$ 10D 2-body closure ($< 10^{-14}$), $\mathbb{Q}(\sqrt{5})$ & $\mathfrak{su}(3)$ $d_{abc}$ |
| **D** | `tri_loop_54d_yukawa_matrix_map_v0.py` | `tri_loop_54d_yukawa_matrix_map_v0.txt` | Exact 2-line map Eq. (1) ($< 10^{-15}$), Theorem 1, $(1,0,0)$ local attractor |
| **E** | `tri_loop_54d_saddle_hierarchy_v0.py` | `tri_loop_54d_saddle_hierarchy_v0.txt` | $U^*\to(1,0,0)$ saddle orbit ($< 2\times 10^{-13}$), $R_{32}$ freezing law & 3-tier hierarchy |
| **F** | `tri_loop_54d_kappa1_kappa2_phases_v0.py` | `tri_loop_54d_kappa1_kappa2_phases_v0.txt` | Exact $\kappa_c$ phase diagram & unadjusted Part XI Phase I/II separation |
| **G** | `tri_loop_coupled_multishell_54d_v0.py` | `tri_loop_coupled_multishell_54d_v0.txt` | Coupled $\hat{O}_8^{\otimes K}\otimes U^*$ exact $3\times 3$ Gram factorization, $C_Q = 1.000000$ (4 modes) |
| **H** | `tri_loop_42d_sm_matrix_map_v0.py` | `tri_loop_42d_sm_matrix_map_v0.txt` | 42D $X/Y$-decoupled SM exact 6-var map ($< 10^{-15}$), QCD/Weak decoupling |
| **I** | `tri_loop_multishell_critical_Kc_v0.py` | `tri_loop_multishell_critical_Kc_v0.txt` | 0th–3rd-order bases ($Q^3$ base $4/9$ Abelianization), $K_c(\varepsilon)$ & $p = 0.704710$ |
| **J** | `tri_loop_sm_QL_coexistence_v0.py` | `tri_loop_sm_QL_coexistence_v0.txt` | Case 1 (minimal SM+$3Q_L$, $< 10^{-15}$) coexistence saddles & simple-group necessity; Case 2 non-closure guard |
| **K** | `tri_loop_54d_su5_to_sm_breaking_v0.py` | `tri_loop_54d_su5_to_sm_breaking_v0.txt` | 54D $G_{\mathrm{SM}}$ 10-var closure ($< 10^{-15}$), 2 unstable modes, initial $\sin^2\theta_W < 3/8$ |
| **L** | `tri_loop_o8_multishell_dynamics_v0.py` | `tri_loop_o8_multishell_dynamics_v0.txt` | $O_8^{\otimes K}$ ($K=1\text{–}3$) exact dynamics, $K=2$ $R$-condensation, $K=3$ 1-step behavior |
| **M** | `tri_loop_o8_2step_and_coupled_lock_v0.py` | `tri_loop_o8_2step_and_coupled_lock_v0.txt` | Sign-free 2-step $G_\kappa^{(2)}$ on $K=1\text{–}3$ |
| **N** | `tri_loop_o8_higherK_dynamics_v0.py` | `tri_loop_o8_higherK_dynamics_v0.txt` | Exact diagonalization $C_{abcd}=\delta_{ac}\delta_{bd}M_{ab}$ (error $0$) & $K=1\text{–}6$ even/odd dynamics |

---

## References

### A. Self-Citations (Zenodo DOIs Verified)

- **[P4]** N. Kihara, *Electroweak Symmetry Breaking and Maximal Parity Violation in the 3D Cubic Triangle-Loop Product (Part IV)*, Zenodo (2026), Concept DOI: `10.5281/zenodo.24626592` / Version DOI: `10.5281/zenodo.24626593`.
- **[P7]** N. Kihara, *Exceptional Jordan Algebra $J_3(\mathbb{O})$ Crystal, Three-Generation Triality, and Bare Coupling Geometric Unification in the 3D Cubic Triangle-Loop Product (Part VII)*, Zenodo (2026), Concept DOI: `10.5281/zenodo.24628776` / Version DOI: `10.5281/zenodo.24628777`.
- **[P8]** N. Kihara, *Pure $SU(3)_C$ Multi-Shell Color Confinement, Two-Action Coupling $\kappa$, and Local Fiber Locking in the 3D Cubic Triangle-Loop Product (Part VIII)*, Zenodo (2026), Concept DOI: `10.5281/zenodo.24638935` / Version DOI: `10.5281/zenodo.24638936`.
- **[P9]** N. Kihara, *Exact Crystal Theorem for Gauge Structure Constants, Arnold Tongues ($m/n$ Locking Windows), and Intermediate RG-Running Audit in the 3D Cubic Triangle-Loop Product (Part IX)*, Zenodo (2026), Concept DOI: `10.5281/zenodo.24639626` / Version DOI: `10.5281/zenodo.24639627`.
- **[P10]** N. Kihara, *Spontaneous CP Violation from $J_3(\mathbb{O})$ Three-Generation Coupling, PMNS/CKM Two-Phase Separation, and $\kappa_2$ Estimate (Part X)*, Zenodo (2026), Concept DOI: `10.5281/zenodo.24640131` / Version DOI: `10.5281/zenodo.24640132`.
- **[P11]** N. Kihara, *Exact $\mathrm{Tri}(f)$ Crystal Theorem for 248D $E_8$, Universal Eigenvalue $7/5$ Selective Symmetry Breaking, Parameter-Free `SECTOR-LOCK` Triple-Constraint Window, and $G_2\times F_4$ Lepton-Window Audit (Part XI)*, Zenodo (2026), Concept DOI: `10.5281/zenodo.24640678` / Version DOI: `10.5281/zenodo.24640679`.
- **[S]** N. Kihara, *Synthesis of Unified Structures in the 3D Cubic Triangle-Loop Product and Self-Review Audit of 18 Prior Papers*, Zenodo (2026), Concept DOI: `10.5281/zenodo.24667653` / Version DOI: `10.5281/zenodo.24667654`.
- **[A]** N. Kihara, *Schur–Casimir Stability Theorem and Product Splitting of $E_8$ in the 3D Cubic Triangle-Loop Product (Rapid Report A)*, Zenodo (2026), doi:`10.5281/zenodo.24672927`.
- **[B]** N. Kihara, *The Triangle-Loop Product versus Other Cubic Self-Contractions: Tetrahedral Tensor Model, Melonic Type, and 216 Triangle-Loop Variants (Rapid Report B)*, Zenodo (2026), doi:`10.5281/zenodo.24672929`.
- **[C]** N. Kihara, *Tri-Only Instability Band Across All Six GUT Cascade Steps, Block-Closure Nonlinear Winner-Take-All, and Angle-Tripling Map Outside $\Lambda^3$ in the 3D Triangle-Loop Product (Rapid Report C)*, Zenodo (2026), doi:`10.5281/zenodo.24675249`.
- **[D]** N. Kihara, *$E_8$ $\Lambda^3$ Maximum $7/5$, Unit-Element Instability in the Full Tensor Space, Sign Conventions of the $\kappa$ Coupling, and the Emergence of the $G_2$ 3-Form ($\lambda=+1/14$) in the 3D Cubic Triangle-Loop Product (Rapid Report D)*, Zenodo (2026), doi:`10.5281/zenodo.24688105`.
- **[E]** N. Kihara, *$\tau^{-1/2}$ Convergence from the $G_2$ 3-Form $\varphi$ to the Octonion Table, the $GL(N)\times O(N)$ Symmetry of Tri, and the Octonion Table as a Saddle in the Full Tensor Space (Rapid Report E)*, Zenodo (2026), doi:`10.5281/zenodo.24704977`.
- **[F]** N. Kihara, *Universal Theorem for Anti-Jacobi Two-Block Positive-Eigenvalue Crystals: Unification of the $G_2$ 3-Form and the $\lambda>0$ Crystals of $E_8$ Decompositions, and the Fibonacci Classification of Flat Gram Matrices (Rapid Report F)*, Zenodo (2026), doi:`10.5281/zenodo.24704979`.
- **[S-AF]** N. Kihara, *Pure-Mathematical Unified Structures Generated by the Triangle-Loop Product Tri(T) on 3D Cubic Arrays (Synthesis of Rapid Reports A–F)*, Zenodo (2026), doi:`10.5281/zenodo.24706118`.
- **[G]** N. Kihara, *Matrix-Sandwich Representation and Vogel's Universal Decomposition of the Triangle-Loop Product (Rapid Report G)*, Zenodo (2026), Concept DOI: `10.5281/zenodo.24714296` / Version 1.1 DOI: `10.5281/zenodo.24714533`.
- **[H]** N. Kihara, *Symmetry Required by Attraction: Saddle-Type Singularities of the Triangle-Loop Tensor Map and the Necessary Junction of Lie Theory, the Golden Field and the Octonions*, `hexagon:2612.00191v1`, Zenodo (2026), Concept DOI: `10.5281/zenodo.24734461` / Version DOI: `10.5281/zenodo.24734462`.

### B. External Literature (DOIs Verified)

- **[GG74]** H. Georgi and S. L. Glashow, *Unity of All Elementary-Particle Forces*, Phys. Rev. Lett. **32**, 438 (1974), doi:`10.1103/PhysRevLett.32.438`.
- **[GQW74]** H. Georgi, H. R. Quinn, and S. Weinberg, *Hierarchy of Interactions in Unified Gauge Theories*, Phys. Rev. Lett. **33**, 451 (1974), doi:`10.1103/PhysRevLett.33.451`.
- **[FN79]** C. D. Froggatt and H. B. Nielsen, *Hierarchy of quark masses, Cabibbo angles and CP violation*, Nucl. Phys. B **147**, 277 (1979), doi:`10.1016/0550-3213(79)90316-X`.
- **[MR01]** E. Ma and G. Rajasekaran, *Softly broken $A_4$ symmetry for nearly degenerate neutrino masses*, Phys. Rev. D **64**, 113012 (2001), doi:`10.1103/PhysRevD.64.113012`.
- **[MSW68]** A. J. Macfarlane, A. Sudbery, and P. H. Weisz, *On Gell-Mann's $\lambda$-matrices, $d$- and $f$-tensors, octets, and parametrizations of $SU(3)$*, Commun. Math. Phys. **11**, 77 (1968), doi:`10.1007/BF01654302`.
- **[GM62]** M. Gell-Mann, *Symmetries of Baryons and Mesons*, Phys. Rev. **125**, 1067 (1962), doi:`10.1103/PhysRev.125.1067`.
- **[Baez02]** J. C. Baez, *The Octonions*, Bull. Amer. Math. Soc. **39**, 145 (2002), doi:`10.1090/S0273-0979-01-00934-X`.
- **[PDG24]** S. Navas et al. (Particle Data Group), *Review of Particle Physics*, Phys. Rev. D **110**, 030001 (2024), doi:`10.1103/PhysRevD.110.030001`.
- **[CODATA22]** P. J. Mohr, D. B. Newell, B. N. Taylor, and E. Tiesinga, *CODATA Recommended Values of the Fundamental Physical Constants: 2022*, Rev. Mod. Phys. **97**, 025002 (2025), doi:`10.1103/RevModPhys.97.025002`.
