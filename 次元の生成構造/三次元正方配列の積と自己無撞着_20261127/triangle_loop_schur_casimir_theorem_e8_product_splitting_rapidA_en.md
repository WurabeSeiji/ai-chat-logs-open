# Schur–Casimir Stability Theorem and Product Splitting of $E_8$ in the 3D Cubic Triangle-Loop Product (Rapid Report A)
## ― General Formula $\mu(R) = 3 - C_2(R)/h^\vee$, Instability of the $E_8$ Representation $\mathbf{3875}$, and a Factor-of-Two Threshold Gap with the Ricci Flow ($h^\vee$ vs $2h^\vee$) ―

**Author:** Noriaki Kihara (WF System Co., Ltd.)
**ORCID:** 0009-0004-6753-4020
**Date:** November 30, 2026
**Version DOI:** 10.5281/zenodo.24672928
**Concept DOI:** 10.5281/zenodo.24672927
**Scope & Role:** Rapid report addressing §4 item 2 ("selective spontaneous symmetry breaking by the universal $E_8$ spectrum $[7/5, 14/15, 0, 0, 0]$") and top-priority task 3 of §8.2 ("full classification of Jacobian spectra") of the second synthesis paper (DOI: 10.5281/zenodo.24667654). We report an audit over all regular maximal subgroups of $E_8$, a general theorem valid for every simple Lie algebra, and a direct comparison with the Ricci flow (stability of Einstein metrics).

---

## Abstract

For the triangle-loop product of a real rank-3 tensor,
$$\mathrm{Tri}(T)_{ijk} = \sum_{p,q,r} T_{ipq} T_{qjr} T_{rpk}, \qquad T(\tau+1) = \frac{\mathrm{Tri}(T(\tau))}{\|\mathrm{Tri}(T(\tau))\|_F} \tag{1}$$
the structure constants $f$ of any simple Lie algebra $\mathfrak{g}$ form an exact crystal $\mathrm{Tri}(f) = \lambda_0 f$ ($\lambda_0 = -h^\vee/2$, long-root normalization; Parts IX, XI). By cubic homogeneity, the global normalization in (1) is only a uniform shift of $\ln A$ and does not change component ratios (synthesis paper §2.1). In this rapid report we establish three results on the linear stability around this crystal.

1. **Schur–Casimir stability theorem**: for the metric deformation $(\delta_S f)_{ijk} = \sum_a (S_{ia} f_{ajk} + S_{ja} f_{iak} + S_{ka} f_{ija})$ by a symmetric matrix $S$ lying in an irreducible representation $R \subset \mathrm{Sym}^2(\mathfrak{g})$,
   $$\frac{D\mathrm{Tri}_f(\delta_S f)}{\lambda_0} = \left(3 - \frac{C_2(R)}{h^\vee}\right) \delta_S f$$
   holds exactly. The instability condition reduces to a single line, **$C_2(R) < 2h^\vee$**. We verified it to machine precision (error $10^{-15}$) on all of $\mathrm{Sym}^2(\mathfrak{g})$ for $SU(2), SU(3), SO(8)$ and on the 248-dimensional $E_8$.
2. **Product splitting of $E_8$**: since $\mathrm{Sym}^2(\mathbf{248}) = \mathbf{1} \oplus \mathbf{3875} \oplus \mathbf{27000}$ with $C_2 = 0, 48, 62$ and $h^\vee = 30$, the multipliers can only take three values: $3$ (overall scale), **$7/5$ ($\mathbf{3875}$, unstable)**, and **$14/15$ ($\mathbf{27000}$, stable)**. Direct computation over all regular maximal subgroups (Borel–de Siebenthal) shows that the directions of the simple subgroups $SO(16), SU(9)$ are stable, while **only the directions of products of two or more simple factors, $E_7 \times SU(2),\ E_6 \times SU(3),\ SU(5) \times SU(5)$ (and $G_2 \times F_4$), are unstable with $7/5$**. This is decided entirely by whether the subgroup $H$ has an invariant in $\mathbf{3875}$. The reading of Part XI, "only the directions containing three generations break", is revised to **"only the directions splitting into a product group break"**.
3. **Factor-of-two threshold gap with the Ricci flow**: linearizing the Ricci flow of left-invariant metrics on the same $E_8$ directly in 248 dimensions gives exactly $D\mathrm{Ric}[h]/\Lambda = C_2(R)/h^\vee$, so the instability condition is **$C_2(R) < h^\vee$**. The arena of the criterion (the Casimir on $\mathrm{Sym}^2(\mathfrak{g})$) is the same, but the threshold differs by exactly a factor of two. The $\mathbf{3875}$ ($C_2 = 48$) lies in the intermediate band $[30, 60)$, so **the product splitting of $E_8$ does not occur under the Ricci flow and occurs only under the Tri dynamics.**

---

## 1. Introduction: From an Audit of "Three-Generation Selection" to a General Theorem

Part XI [P11] computed the tangent Jacobian around the $E_8$ crystal for three decompositions ($SO(16)$, $E_6 \times SU(3)_{\mathrm{gen}}$, $G_2 \times F_4$) and found that the $SO(16)$ direction is stable with $14/15$, while the two directions containing three generations are unstable with $7/5$. This was read as "only the directions containing three generations break selectively".

To test this reading, the same computation must be done for subgroups unrelated to three generations. In this rapid report we first audit all regular maximal subgroups of $E_8$ (§3), then derive the rule found there as a theorem for any simple Lie algebra (§2), and finally compare directly with a known theory sharing the same arena of criterion, the stability of Einstein metrics under the Ricci flow (§4).

The computations and drafting of this paper were carried out under the author's direction using Antigravity (Google Gemini) and Claude Code (Anthropic) in parallel.

---

## 2. Schur–Casimir Stability Theorem

### 2.1 Setting

Let $\mathfrak{g}$ be a simple Lie algebra and $f_{abc}$ its totally antisymmetric structure constants in an orthonormal basis. The adjoint generators $(T_a)_{bc} = -f_{abc}$ satisfy $\mathrm{Tr}(T_a T_b) = -h^\vee \delta_{ab}$ (long-root normalization). The triangle-loop product satisfies
$$\mathrm{Tri}(f) = \lambda_0 f, \qquad \lambda_0 = -\frac{h^\vee}{2} \tag{2}$$
[KNOWN]. This is the same as the color-factor identity of the one-loop triangle diagram, $\mathrm{Tr}(T_i T_j T_k) = -\frac{1}{2} h^\vee f_{ijk}$ (verified to machine precision for 10 algebras from $SU(2)$ to $E_8$ in Parts IX and XI).

Let the first-order variation of the deformation $T(\epsilon) = (e^{\epsilon S})^{\otimes 3} f$ by a symmetric matrix $S \in \mathrm{Sym}^2(\mathfrak{g})$ be
$$(\delta_S f)_{ijk} = \sum_a \left(S_{ia} f_{ajk} + S_{ja} f_{iak} + S_{ka} f_{ija}\right). \tag{3}$$
This deformation changes the metric on $\mathfrak{g}$ in the direction $S$.

### 2.2 Theorem

**Theorem (Schur–Casimir stability formula).** If $S$ belongs to an irreducible representation $R$ of $\mathrm{Sym}^2(\mathfrak{g})$ (quadratic Casimir $C_2(R)$) and $\delta_S f \neq 0$, then
$$\boxed{\frac{D\mathrm{Tri}_f(\delta_S f)}{\lambda_0} = \left(3 - \frac{C_2(R)}{h^\vee}\right) \delta_S f}. \tag{4}$$
Hence the condition for linear instability (spontaneous symmetry breaking) under the normalized iteration (1) is
$$\boxed{\mu(R) > 1 \iff C_2(R) < 2\,h^\vee(\mathfrak{g})}. \tag{5}$$

### 2.3 Outline of the Proof

1. In $\mathrm{Tri}(T(\epsilon))$, the factors $e^{\epsilon S}$ remain on the three outer legs, while on each of the three inner edges two of them meet and give $e^{2\epsilon S} = I + 2\epsilon S + O(\epsilon^2)$.
2. The first-order contribution from the three outer legs is $\lambda_0\, \delta_S f$ (using (2)).
3. Each term with one insertion of $2S$ on an inner edge contains $\sum_a T_a S T_a$. Since the Casimir operator on $\mathrm{Sym}^2(\mathfrak{g})$ can be written as $\mathcal{C}_2(S) = -\sum_a [T_a, [T_a, S]] = 2h^\vee S + 2\sum_a T_a S T_a$, for $S \in R$ we have
   $$\sum_a T_a S T_a = \left(\frac{C_2(R)}{2} - h^\vee\right) S \tag{6}$$
   (Schur's lemma). For $S = I$ ($C_2 = 0$) this gives $-h^\vee I$, consistent with $\mathrm{Tr}(T_aT_b) = -h^\vee\delta_{ab}$.
4. Summing the three inner edges gives $\lambda_0 \left(2 - C_2(R)/h^\vee\right) \delta_S f$; adding the outer contribution $\lambda_0 \cdot 1$ yields (4).

In the overall-scale direction $S = I$ one obtains $\mu = 3$, consistent with the cubic homogeneity of (1).

### 2.4 Checks on Small Lie Algebras

Using `tri_loop_part11_e8_schur_casimir_theorem_v0.py`, we diagonalized the Casimir operator on $\mathrm{Sym}^2(\mathfrak{g})$ and computed $D\mathrm{Tri}$ directly on each irreducible component.

| $\mathfrak{g}$ | $h^\vee$ | $R \subset \mathrm{Sym}^2(\mathfrak{g})$ | $C_2(R)$ | prediction $3 - C_2/h^\vee$ | numerical | error |
| :--- | :---: | :--- | :---: | :---: | :---: | :---: |
| $SU(2)$ | 2 | $\mathbf{1}$ / $\mathbf{5}$ | 0 / 6 | 3 / ($\delta_S f = 0$) | 3 | `1.8e-15` |
| $SU(3)$ | 3 | $\mathbf{1}$ / $\mathbf{8}$ / $\mathbf{27}$ | 0 / 3 / 8 | 3 / 2 / 1/3 | 3 / 2 / 0.333333 | `4.2e-15` |
| $SO(8)$ | 6 | $\mathbf{1}$ / $\mathbf{35}_{v,s,c}$ / $\mathbf{300}$ | 0 / 8 / 14 | 3 / 5/3 / 2/3 | 3 / 1.666667 / 0.666667 | `6.4e-15` |

---

## 3. $E_8$: Audit over All Regular Maximal Subgroups

### 3.1 The Three Values of $\mathrm{Sym}^2(\mathbf{248})$

For $E_8$ ($h^\vee = 30$, $2h^\vee = 60$), $\mathrm{Sym}^2(\mathbf{248}) = \mathbf{1} \oplus \mathbf{3875} \oplus \mathbf{27000}$ ($1 + 3875 + 27000 = 30876 = 248 \cdot 249/2$), and by (4) the multipliers are restricted to three values.

| irreducible component | $C_2$ | $\mu = 3 - C_2/30$ | verdict |
| :--- | :---: | :---: | :--- |
| $\mathbf{1}$ | 0 | 3 | overall scale (removed by (1)) |
| $\mathbf{3875}$ | 48 | **$7/5$** | **unstable** ($48 < 60$) |
| $\mathbf{27000}$ | 62 | **$14/15$** | stable ($62 > 60$) |

### 3.2 Construction of the Subgroups

We use the Borel–de Siebenthal method [E2]. For each node $i$ whose coefficient (mark) in the highest root of $E_8$ is a prime $p$, we take $\Phi_H = \{\alpha : n_i(\alpha) \equiv 0 \bmod p\}$ as the root subsystem (analytic construction, no randomness). The 248 dimensions are divided into "each simple factor of the subgroup" and "the complement (sectored by the $\mathbb{Z}_p$ grading)". The exact cubic closure of $\mathrm{Tri}$ on block-weighted tensors $T(w) = \sum_I w_I f^{(I)}$ is extracted directly from the 248-dimensional structure constants, and the Jacobian around the $E_8$ crystal is computed (`tri_loop_part11_e8_maximal_subgroups_audit_v0.py`).

### 3.3 Results

| subgroup $H$ | # simple factors | sector dimensions | tangent eigenvalues | $\dim \mathbf{3875}^H$ | verdict | closure residual |
| :--- | :---: | :--- | :--- | :---: | :--- | :---: |
| $SO(16)$ | 1 | 120, 128 | $14/15$ | 0 | stable | `1.3e-15` |
| $SU(9)$ | 1 | 80, 168 | $14/15$ | 0 | stable | `9.5e-15` |
| $E_7 \times SU(2)$ | 2 | 133, 3, 112 | $7/5,\ 14/15$ | 1 | **unstable** | `4.8e-14` |
| $E_6 \times SU(3)$ | 2 | 78, 8, 162 | $7/5,\ 14/15$ | 1 | **unstable** | `5.7e-14` |
| $SU(5) \times SU(5)$ | 2 | 24, 24, 100, 100 | $7/5,\ 14/15,\ 14/15$ | 1 | **unstable** | `1.1e-14` |
| $G_2 \times F_4$ (Part XI) | 2 | 14, 52, 182 | $7/5,\ 14/15$ | $\ge 1$ (from eigenvalue $7/5$) | **unstable** | — |

Directions with eigenvalue 0 (omitted in the table) correspond to non-metric deformations. For the five regular subgroups, the dimensions of $\mathbf{3875}^H$ and $\mathbf{27000}^H$ were confirmed with `tri_loop_part11_e8_schur_casimir_theorem_v0.py` by diagonalizing the Casimir on the sector-projector space of each subgroup (the twofold degeneracy of $14/15$ for $SU(5) \times SU(5)$ comes from $\dim \mathbf{27000}^H = 2$). The Casimir decomposition for $G_2 \times F_4$ (a non-regular subgroup) has not been checked.

![Figure 1: (a) Schur–Casimir stability formula $\mu(R) = 3 - C_2(R)/h^\vee$ and the numerical values on the irreducible components of $\mathrm{Sym}^2(\mathfrak{g})$ for $SU(3), SO(8), E_8$ (all on the line to machine precision). (b) Largest multiplier along the regular maximal subgroups of $E_8$ (and $G_2 \times F_4$). Simple subgroups are stable with $14/15$; only product subgroups are unstable with $7/5$.](results/fig_rA_schur_casimir_and_e8_subgroups_en.png)

### 3.4 Closed-Form Confirmation

For the two decompositions without an $\mathfrak{m}\cdot\mathfrak{m}\cdot\mathfrak{m}$ block, the closure coefficients can be written using only $h^\vee$ and the Casimirs $C_i(\mathfrak{m})$ on the complement (`tri_loop_part11_e8_jacobian_analytic_v0.py`). The closure and characteristic polynomials in this subsection are written in the sign convention of $-\mathrm{Tri}$ (fixed point $+15$); they differ from the convention of (2) (fixed point $\lambda_0 = -15$) only by an overall sign, and the tangent eigenvalues $\mu$ are the same.

- $SO(16)$: $\mathrm{Tri}_0 = 7w_0^3 + 8w_1^3$, $\mathrm{Tri}_1 = 7w_0w_1^2 + 8w_1^3$. The characteristic polynomial $(\lambda - 45)(\lambda - 14)$ gives $\mu = 14/15 = 2h^\vee(SO(16))/h^\vee(E_8)$.
- $E_7 \times SU(2)$: with $h^\vee = 18, 2$, $C_{E_7}(\mathbf{56}) = 57/4$, $C_{SU(2)}(\mathbf{2}) = 3/4$, the characteristic polynomial is $\lambda(\lambda-45)(\lambda-21)(\lambda-14)$, giving $\mu = 7/5,\ 14/15$.

Both agree exactly with the numerical audit.

---

## 4. Comparison with the Ricci Flow: Same Arena, Threshold Differing by a Factor of Two

### 4.1 Prior Work

The stability of the bi-invariant (Einstein) metrics on compact simple Lie groups under the Ricci flow has been completely classified by Cao–He [E3] and Hall [E4] [KNOWN]. The stable cases are $SU(2)$, $Spin(n)\ (n \ge 7)$, $E_6, E_7, E_8, F_4$; the unstable ones are $SU(n)\ (n \ge 3)$, $Sp(n)\ (n \ge 2)$, $G_2$. The criterion uses the fact that the Lichnerowicz Laplacian coincides with a Casimir operator (Schwahn [E5], Proposition 3.1).

### 4.2 Direct Computation on $E_8$

We computed the Ricci curvature of left-invariant metrics (formula for unimodular groups [E6]) directly from the 248-dimensional structure constants and linearized it around the bi-invariant metric $g_0$ ($\mathrm{Ric}(g_0) = \Lambda g_0$, $\Lambda = 7.5$, deviation `9.2e-17`) in trace-free left-invariant directions $h$ (`cmp_ops_prepub_checks_v0.py`). The linearization of the volume-normalized Ricci flow is $Lh = -2(D\mathrm{Ric}[h] - \Lambda h)$, so if $D\mathrm{Ric}[h] = c\,h$, the direction is unstable when $c < \Lambda$.

| direction | $c/\Lambda$ (numerical) | $C_2(R)/h^\vee$ | Ricci flow | Tri (eq. (4)) |
| :--- | :---: | :---: | :--- | :--- |
| $\mathbf{3875}$ | `1.600000` | $48/30$ | stable | **unstable ($7/5$)** |
| $\mathbf{27000}$ | `2.066667` | $62/30$ | stable | stable ($14/15$) |

For the Ricci flow, $D\mathrm{Ric}[h]/\Lambda = C_2(R)/h^\vee$ holds exactly in the numerics (closure residual `9e-10`, the precision of central differences), and the instability condition is $C_2(R) < h^\vee$. This conversion is also consistent for $SU(n)$: the adjoint representation contained in $\mathrm{Sym}^2(\mathfrak{su}(n))$ (the $d$-symbol) has $C_2 = h^\vee$ and is exactly neutral, in agreement with Lauret [E7], "the bi-invariant metric on $SU(n)$ is $G$-neutrally stable with nullity $n^2-1$".

### 4.3 Contrast

![Figure 2: Comparison of the instability conditions on $E_8$. The arena of the criterion ($C_2$ on $\mathrm{Sym}^2(\mathfrak{g})$) is the same; the Ricci flow requires $C_2 < h^\vee = 30$, Tri requires $C_2 < 2h^\vee = 60$. The $\mathbf{3875}$ ($C_2 = 48$) lies in the band where only Tri is unstable.](results/fig_rA_ricci_vs_tri_threshold_en.png)

| | Ricci flow | triangle-loop product Tri |
| :--- | :--- | :--- |
| arena of criterion | $C_2(R)$ on $\mathrm{Sym}^2(\mathfrak{g})$ | same |
| instability condition | $C_2(R) < h^\vee$ | **$C_2(R) < 2h^\vee$** |
| $E_8$ representation $\mathbf{3875}$ ($C_2 = 48$) | stable | **unstable ($7/5$)** |
| conclusion for $E_8$ | the bi-invariant metric is stable and does not split | **splits into a product group $H_1 \times H_2$** |

The band $h^\vee \le C_2(R) < 2h^\vee$ is unstable only under Tri. The $\mathbf{3875}$ of $E_8$ lies exactly in this band.

---

## 5. Discussion

1. **Selection rule for product splitting [ESTABLISHED]**: the $E_8$ crystal stays stable along the directions of single simple maximal subgroups ($SO(16), SU(9)$) and breaks spontaneously, with the universal multiplier $7/5$, only along the directions of products of two or more simple factors. This selection does not depend on the details of the block structure and is decided solely by $\dim \mathbf{3875}^H$. It arises from the single triangle-loop product without any external potential.
2. **Correction to Part XI and the synthesis paper**: the reading "only the directions containing three generations break selectively (three-generation selective SSB)" is incorrect. $E_7 \times SU(2)$ and $SU(5) \times SU(5)$, which are unrelated to three generations, break with the same $7/5$, and $SU(9)$, which has a $\mathbb{Z}_3$ structure, is stable. The correct statement is "only the directions splitting into a product group break".
3. **Physical reading [HYPOTHESIS / PENDING]**: the gauge group of the Standard Model, $SU(3) \times SU(2) \times U(1)$, is a product group, and grand unified theories have left the question "why does it split into a product rather than remain simple" to the choice of the Higgs potential. Under the Tri dynamics, the splitting of $E_8$ into product groups is selected solely by the Casimir values $48 < 60 < 62$ of $\mathrm{Sym}^2(\mathbf{248})$. We put forward the hypothesis that this is the origin of the product structure of the Standard Model gauge group. However, which product is finally selected is not decided at the linear level (all four products share $7/5$); the nonlinear evolution deciding which product wins remains to be tested.
4. **Difference from the geometry of gravity**: the arena of the criterion is the same as in the stability theory of Einstein metrics, so the result can be stated in the language of a known framework. The factor-of-two difference in the threshold shows that the Tri dynamics is different from the Ricci flow. The threshold $2h^\vee$ comes from the cubic homogeneity of (1) (three outer legs and three inner edges).
5. **Relation to tensor models**: on totally antisymmetric tensors, Tri coincides with $\frac{1}{4}\nabla I$, the gradient of the tetrahedral ($K_4$) quartic invariant $I(T) = \langle T, \mathrm{Tri}(T)\rangle$ (Rapid Report B). Equation (4) can therefore be read as the diagonalization of the Hessian of the tetrahedral tensor-model interaction in metric directions.

---

## 6. Open Problems

1. **Non-metric directions**: Theorem (4) concerns the directions of metric deformations $\delta_S f$. Stability over the full $248^3$-dimensional tangent space (including directions leaving the space of Lie algebras) is not yet determined and remains as task 3 of §8.2 of the synthesis paper.
2. **Nonlinear competition**: perturb the $E_8$ crystal equally along the four product directions and compare, by nonlinear iteration, which product grows.
3. **Application to other simple Lie algebras**: by (5), one can predict before any heavy tensor computation along which representation and with which multiplier the crystals of $E_6, E_7, F_4, G_2$ and the classical groups break. A list of predictions and numerical checks is to be made.

---

## 7. Reproduction and Public Files

- Check of the general theorem: `tri_loop_part11_e8_schur_casimir_theorem_v0.py` → `results/tri_loop_part11_e8_schur_casimir_theorem_v0.txt`
- Audit of the $E_8$ maximal subgroups: `tri_loop_part11_e8_maximal_subgroups_audit_v0.py` → `results/tri_loop_part11_e8_maximal_subgroups_audit_v0.txt`
- Closed-form confirmation: `tri_loop_part11_e8_jacobian_analytic_v0.py` → `results/tri_loop_part11_e8_jacobian_analytic_v0.txt`
- Direct linearization of the Ricci flow: `cmp_ops_prepub_checks_v0.py` → `results/cmp_ops_prepub_checks_v0.txt`
- Experiment record: `E8極大部分群の接空間安定性監査_Claude実験_20261130.md`
- Figures: `plot_rapidAB_figures_v0.py` → `results/fig_rA_schur_casimir_and_e8_subgroups_{ja,en}.png`, `results/fig_rA_ricci_vs_tri_threshold_{ja,en}.png`

All computations are deterministic with no randomness. Dependencies: `numpy`, `scipy`, `sympy`, and `tri_loop_part11_e8_crystal_and_lock_v0.py` in the same folder (construction of the $E_8$ structure constants).

---

## References

### A. Self-citations
- **[P9]** N. Kihara, *Gauge Structure-Constant Crystal Theorem, Arnold Tongues, and RG Running Interim Audit (Part IX)*, Zenodo (2026-11-29), Concept DOI: `10.5281/zenodo.24639626` / Version DOI: `10.5281/zenodo.24639627`.
- **[P11]** N. Kihara, *248D $E_8$ $\mathrm{Tri}(f)$ Exact Crystal Theorem, Universal $7/5$ Selective SSB, and Triple-Constraint Lock Window (Part XI)*, Zenodo (2026-11-29), Concept DOI: `10.5281/zenodo.24640678` / Version DOI: `10.5281/zenodo.24640679`.
- **[S]** N. Kihara, *Synthesis of Unified Structures in the 3D Cubic Triangle-Loop Product and Self-Review Audit of 18 Prior Papers (Second Synthesis Paper)*, Zenodo (2026-11-30), Concept DOI: `10.5281/zenodo.24667653` / Version DOI: `10.5281/zenodo.24667654`.
- **[B]** N. Kihara, *The Triangle-Loop Product versus Other Cubic Self-Contractions: Tetrahedral Tensor Model, Melonic Type, and 216 Triangle-Loop Variants (Rapid Report B)*, Zenodo (2026-11-30), Concept DOI: `10.5281/zenodo.24672929` / Version DOI: `10.5281/zenodo.24672930` (published simultaneously).

### B. External references
- **[E1]** R. Slansky, *Group theory for unified model building*, Phys. Rep. **79**, 1–128 (1981).
- **[E2]** A. Borel and J. de Siebenthal, *Les sous-groupes fermés de rang maximum des groupes de Lie clos*, Comment. Math. Helv. **23**, 200–221 (1949).
- **[E3]** H.-D. Cao and C. He, *Linear stability of Perelman's ν-entropy on symmetric spaces of compact type*, J. Reine Angew. Math. **709**, 229–246 (2015).
- **[E4]** S. J. Hall, *The canonical Einstein metric on G2 is dynamically unstable under the Ricci flow*, arXiv:1808.00344.
- **[E5]** P. Schwahn, *Stability of Einstein metrics on symmetric spaces of compact type*, arXiv:2012.10524.
- **[E6]** A. L. Besse, *Einstein Manifolds*, Springer (1987), Ch. 7.
- **[E7]** J. Lauret, *On the stability of homogeneous Einstein manifolds*, arXiv:2105.06336.
