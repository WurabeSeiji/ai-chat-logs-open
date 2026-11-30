# The Triangle-Loop Product versus Other Cubic Self-Contractions: Tetrahedral Tensor Model, Melonic Type, and 216 Triangle-Loop Variants (Rapid Report B)
## ― On the Lie-Algebra Domain $\mathrm{Tri} = \frac{1}{4}\nabla I_{K_4}$ (Gradient Flow of the Tetrahedral Tensor Model); Octonion Selection Is Performed Only by a Few Classes of Triangle Orientations ―

**Author:** Noriaki Kihara (WF System Co., Ltd.)
**ORCID:** 0009-0004-6753-4020
**Date:** November 30, 2026
**Version DOI:** 10.5281/zenodo.24672930
**Concept DOI:** 10.5281/zenodo.24672929
**Scope & Role:** Rapid report testing the claim of §2.1 of the second synthesis paper (DOI: 10.5281/zenodo.24667654), "self-contraction is essentially narrowed down to the triangle-loop product", by running representative contractions of tensor models and all variants of the triangle loop through the same experiments, in the same order and with the same criteria, as the series. Published simultaneously with Rapid Report A (Schur–Casimir stability theorem).

---

## Abstract

In physics it often turns out later that an entirely different theory was doing the same thing. We therefore took, as self-contractions Op that are cubic-homogeneous and $O(N)$-covariant like the triangle-loop product
$$\mathrm{Tri}(T)_{ijk} = \sum_{p,q,r} T_{ipq} T_{qjr} T_{rpk}, \qquad T(\tau+1) = \frac{\mathrm{Op}(T(\tau))}{\|\mathrm{Op}(T(\tau))\|_F}, \tag{1}$$
(B) the 216 variants obtained by varying all leg assignments of the triangle loop, (C) the gradient of the tetrahedral ($K_4$) quartic invariant, and (D) the gradient of the melonic quartic invariant, and ran the main experiments of the series (Hurwitz selection, single-cell defects of $O_8$, Lie-algebra fixed points, stability along subgroup directions of $E_8$) in the same order. No randomness is used.

1. **On the Lie-algebra domain, Tri is exactly the gradient flow of the tetrahedral tensor model.** On totally antisymmetric (and totally symmetric) tensors, $I_{K_4}(T) = \langle T, \mathrm{Tri}(T)\rangle$ satisfies $\nabla I_{K_4} = 4\,\mathrm{Tri}(T)$ identically (numerical error $7 \times 10^{-10}$, the precision of central differences). Fixed points, eigenvalues, and the stability spectrum of $E_8$ ($14/15$ and $7/5$) all coincide. $I_{K_4}$ is the same type of contraction as the tetrahedral interaction of the Klebanov–Tarnopolsky / Carrozza–Tanasa tensor models.
2. **On the octonion domain, neither the tetrahedral nor the melonic type can substitute.** As in Rapid Report 1, Tri keeps only $\mathbb{H}, \mathbb{O}$ as period-2 crystals, annihilates $\mathbb{C}$ in one step, and breaks $\mathbb{S}$. The tetrahedral gradient breaks $\mathbb{O}$; the melonic type fixes everything from $\mathbb{R}$ to $\mathbb{S}$ and selects nothing. Among the 216 triangle-loop variants, **only 10 variants (6 equivalence classes) keep $\mathbb{O}$ as a crystal**, and Tri is one of them.
3. **The melonic type serves as a control that selects nothing at any stage.** Lie algebras are fixed points, but the $E_8$ crystal is unstable along all subgroup directions ($29/15, 73/45, 1$) and does not distinguish simple groups from products. This shows that the selection "simple groups stable, products unstable" performed by Tri (= tetrahedral type) is non-trivial.

In summary, **Tri is "an operation that coincides with the existing tetrahedral tensor model on the Lie-algebra domain and goes beyond it in selection on the non-associative octonion domain"**.

---

## 1. Introduction

§2.1 of the synthesis paper stated that, under the conditions of self-interaction, $O(N)$ covariance, three factors, and one outer leg plus two inner legs per factor, self-contraction is essentially narrowed down to the triangle-loop product. On the other hand, in random tensor models [E1–E4] there are tetrahedral and melonic quartic invariants, whose gradients are also cubic self-contractions.

This rapid report asks two questions. (i) Do the results of Tri appear in the same way for other existing contractions? (ii) If so, in which range; if not, what is specific to Tri?

The computations and drafting of this paper were carried out under the author's direction using Claude Code (Anthropic) and Antigravity (Google Gemini) in parallel.

---

## 2. Operations Compared

All map rank-3 tensors to rank-3 tensors and are cubic-homogeneous and $O(N)$-covariant. All iterations use (1). By cubic homogeneity, the global normalization is a uniform shift of $\ln A$ and does not change component ratios (synthesis paper §2.1).

| label | operation | definition |
| :--- | :--- | :--- |
| A | Tri (reference) | $\sum T_{ipq} T_{qjr} T_{rpk}$ |
| B | triangle-loop family | three factors joined in a triangle, varying the position of the free leg of each factor (3 ways) and the orientation of the two inner legs (2 ways): $3^3 \times 2^3 = 216$ variants. A is one of them |
| C | tetrahedral ($K_4$) gradient | gradient $\frac{1}{4}\nabla I_{K_4}$ of $I_{K_4}(T) = \sum T_{ijk} T_{ipq} T_{qjr} T_{rpk}$ (contraction with all four vertices mutually connected) |
| D | melonic gradient | gradient of the melonic quartic invariant symmetrized over three colors, $\frac{1}{3}\sum_c T \times_c G_c$ ($G_c$ is the Gram matrix contracted over the two legs other than color $c$) |

---

## 3. Relation between Tri and the Tetrahedral Type

Differentiating $I_{K_4}$ with respect to each of its four vertices gives four terms, one of which is $\mathrm{Tri}(T)$ itself. If $T$ is totally antisymmetric (or totally symmetric), the symmetry of the $K_4$ graph makes all four terms equal, and
$$\nabla I_{K_4}(T) = 4\,\mathrm{Tri}(T) \qquad (T\ \text{totally antisymmetric or totally symmetric}) \tag{2}$$
holds identically. Numerical check on a deterministic 6×6×6 tensor (`cmp_ops_tet_gradient_identity_v0.py`):

| tensor type | $\|\nabla I - 4\,\mathrm{Tri}\| / \|4\,\mathrm{Tri}\|$ |
| :--- | :--- |
| general (non-symmetric; type of octonion multiplication tables) | `3.7` (no agreement) |
| totally antisymmetric (type of Lie-algebra structure constants) | `6.9e-10` |
| totally symmetric | `6.0e-10` |

Since Lie-algebra structure constants are totally antisymmetric, the Tri iteration on that domain is the same as the gradient flow of the tetrahedral potential $I_{K_4}$ on the unit sphere.

---

## 4. Comparison Experiments in the Same Order as the Series

### 4.1 Hurwitz Selection (same as Rapid Report 1)

| operation | $\mathbb{R}$ | $\mathbb{C}$ | $\mathbb{H}$ | $\mathbb{O}$ | $\mathbb{S}$ |
| :--- | :--- | :--- | :--- | :--- | :--- |
| A Tri | fixed | **vanishes in one step** | **period-2 crystal** | **period-2 crystal** | breaks |
| C tetrahedral | fixed | period 2 | fixed | **breaks** | breaks |
| D melonic | fixed | fixed | fixed | fixed | fixed |

Tri reproduces the result of Rapid Report 1 exactly.

![Figure 1: (a) Hurwitz selection (same test as Rapid Report 1). Only Tri keeps $\mathbb{H}, \mathbb{O}$ as period-2 crystals and annihilates $\mathbb{C}$. The tetrahedral type breaks $\mathbb{O}$, and the melonic type fixes everything. (b) Breakdown of the 216 triangle-loop variants by pattern. Red: the 10 variants that keep $\mathbb{O}$ as a crystal.](results/fig_rB_hurwitz_selection_and_216_variants_en.png)

### 4.2 Single-Cell Defects of $O_8$ (same as Rapid Report 1)

We added $+10^{-4}$ to each of the 512 cells and iterated 150 steps. Under Tri, all 512 cases moved to states different from the original crystal (melting; zero annihilation in 0 cases). For the tetrahedral type, $\mathbb{O}$ is not a crystal and the test does not apply; under the melonic type, all 512 cases moved to different states.

### 4.3 Lie-Algebra Fixed Points (same as Part IX)

| operation | $SU(2)$ | $SU(3)$ |
| :--- | :--- | :--- |
| A Tri | $\lambda = -1$ | $\lambda = -3/2$ |
| C tetrahedral | $\lambda = -1$ | $\lambda = -3/2$ |
| D melonic | $\lambda = +2$ | $\lambda = +3$ |

Under every operation, Lie-algebra structure constants are fixed points. The eigenvalue is $-h^\vee/2$ for Tri and the tetrahedral type, and $+h^\vee$ for the melonic type. For all 216 triangle-loop variants, $SU(2)$ and $SU(3)$ are fixed points as well.

### 4.4 Subgroup Directions around the $E_8$ Crystal (same as Part XI and Rapid Report A)

By (2), the results of the tetrahedral type are identical to those of Tri. The melonic type was computed directly in 248 dimensions (`cmp_ops_step4_e8_mel_v0.py`; all closure residuals of order $10^{-16}$).

| subgroup | Tri (= tetrahedral) | melonic |
| :--- | :--- | :--- |
| $SO(16)$ | $14/15$: stable | $73/45$: unstable |
| $SU(9)$ | $14/15$: stable | $73/45,\ 1$: unstable |
| $E_7 \times SU(2)$ | $7/5,\ 14/15$: unstable | $29/15,\ 73/45,\ 1$: unstable |
| $E_6 \times SU(3)$ | $7/5,\ 14/15$: unstable | $29/15,\ 73/45,\ 1,\ 1$: unstable |
| $SU(5) \times SU(5)$ | $7/5,\ 14/15,\ 14/15$: unstable | $29/15,\ 73/45,\ 73/45,\ 1, \dots$: unstable |

![Figure 2: Largest multiplier along subgroup directions around the $E_8$ crystal. Tri (= tetrahedral type) separates simple groups $14/15$ (stable) from products $7/5$ (unstable), whereas the melonic type is unstable in all directions and selects nothing.](results/fig_rB_e8_tri_vs_melonic_en.png)

### 4.5 Multipliers around the $O_8$ Crystal

| operation | period | multipliers (multiplicity) |
| :--- | :---: | :--- |
| A Tri (two-step map) | 2 | $25/9$ (28), $1$ (210), $1/9$ (273), $0$ (1) |
| D melonic | 1 | $5/3$ (105), $1$ (406), $0$ (1) |

The largest per-step multiplier of Tri, $5/3$, agrees with the asymptotic growth rate $\lambda_R \approx 1.66$ of pure Tri ($\kappa = 1$) in Part VIII and is consistent with the melting in 4.2. The values $+1/5, -3/5, -7/5$ of Part VIII are eigenvalues at the static fixed point $O_8^*(\kappa)$ of the κ-coupled map, a different quantity.

---

## 5. Equivalence Classes of Triangle Loops Selecting $\mathbb{O}$

Breakdown of the 216 variants (in the order $\mathbb{R}\ \mathbb{C}\ \mathbb{H}\ \mathbb{O}\ \mathbb{S}$):

| # variants | pattern | remark |
| ---: | :--- | :--- |
| 112 | fixed · vanish · breaks · breaks · breaks | |
| 24 | fixed · breaks · breaks · breaks · breaks | |
| 24 | fixed · fixed · breaks · breaks · breaks | |
| 20 | fixed · vanish · period 2 · breaks · breaks | keeps only $\mathbb{H}$ |
| 10 | fixed · vanish · fixed · breaks · breaks | keeps only $\mathbb{H}$ |
| 8 | fixed · period 2 · breaks · breaks · breaks | |
| **7** | **fixed · vanish · period 2 · period 2 · breaks** | **includes Tri** |
| 4 | fixed · fixed · period 2 · breaks · breaks | |
| 4 | fixed · fixed · fixed · breaks · breaks | |
| 3 | fixed · vanish · fixed · fixed · breaks | keeps $\mathbb{H}, \mathbb{O}$ with period 1 |

Among the leg permutations $S_3$ (acting simultaneously on all factors and the output), only the identity and "swap of the two input legs" (opposite algebra $T_{abc} \to T_{bac}$, which for composition algebras is $O(N)$-equivalent via conjugation) preserve the Hurwitz results for all 216 variants. Classifying by this $\mathbb{Z}_2$, the 10 variants keeping $\mathbb{O}$ as a crystal fall into 6 equivalence classes, and the class of Tri is one of them (2 variants) (`cmp_ops_prepub_checks_v0.py`).

The precise claim is therefore: **"Among the 216 triangle loops, only 10 variants (6 classes) select $\mathbb{O}$, and Tri is one of them; the tetrahedral and melonic gradients do not select $\mathbb{O}$."** Some pairs of different classes give equal output norms for a deterministic test input, so hidden equivalences beyond $S_3$ may remain.

---

## 6. Discussion

1. **Connection to existing theory [ESTABLISHED]**: on the Lie-algebra and $E_8$ domain, the Tri iteration is the same as the gradient flow of the interaction term of the tetrahedral tensor model. The Schur–Casimir stability theorem of Rapid Report A, $\mu(R) = 3 - C_2(R)/h^\vee$, can be read as the representation-theoretic diagonalization of the Hessian of this tetrahedral potential in metric directions. Being able to express the results in the language of a large established field provides a foundation for the $E_8$ results.
2. **What is specific to Tri [ESTABLISHED]**: the property at the starting point of Tri, "only $\mathbb{H}, \mathbb{O}$ remain as crystals and $\mathbb{C}$ vanishes", is absent from the representative gradients of tensor models (tetrahedral and melonic). Non-associative octonion multiplication tables are neither totally antisymmetric nor totally symmetric, so (2) fails and Tri separates from the tetrahedral gradient. On the octonion domain, the way the triangle is oriented itself decides the selection.
3. **Role of the melonic type**: the melonic type makes Lie algebras fixed points but selects nothing. This shows that the $E_8$ selection "simple groups stable, products unstable" is not a property of gradient flows in general but stems from the form of the triangle (= tetrahedral) contraction.
4. **Revision of the uniqueness claim**: the phrase "essentially unique" in §2.1 of the synthesis paper is more precisely restated as "a small set of triangle loops selecting $\mathbb{O}$ (10 of 216 variants, 6 classes)". In the sense that the physical selection ability resides only in very few forms of contraction, the claim becomes sharper.

---

## 7. Open Problems

1. Determine whether equivalences beyond $S_3$, such as permutations of output legs, exist among the 6 classes selecting $\mathbb{O}$, and fix the number of truly independent classes.
2. Compare whether the supercooling and multistage phase transitions of $O_8 \otimes O_8$ (Rapid Reports 1 and 2) occur in the same way for the other classes sharing Tri's pattern.
3. Investigate the correspondence between large-$N$ results in the tetrahedral tensor-model literature (melonic dominance, etc.) and the fixed-point and stability results of Tri.

---

## 8. Reproduction and Public Files

- Common components (operations and algebra tables): `cmp_ops_common_v0.py`
- Check of (2): `cmp_ops_tet_gradient_identity_v0.py` → `results/cmp_ops_tet_gradient_identity_v0.txt`
- Hurwitz selection, $O_8$ defects, Lie-algebra fixed points, $O_8$ multipliers: `cmp_ops_steps123_v0.py` → `results/cmp_ops_steps123_v0.txt`
- Subgroup directions of $E_8$ (melonic): `cmp_ops_step4_e8_mel_v0.py` → `results/cmp_ops_step4_e8_mel_v0.txt`
- Classification of equivalence classes: `cmp_ops_prepub_checks_v0.py` → `results/cmp_ops_prepub_checks_v0.txt`
- Experiment record: `別演算との比較実験_Tri対K4対メロン_Claude実験_20261130.md`
- Figures: `plot_rapidAB_figures_v0.py` → `results/fig_rB_hurwitz_selection_and_216_variants_{ja,en}.png`, `results/fig_rB_e8_tri_vs_melonic_{ja,en}.png`

All computations are deterministic with no randomness. Dependencies: `numpy`, `scipy`, and, in the same folder, `bm_product_algebra_tables_v0.py` (multiplication tables) and `tri_loop_part11_e8_crystal_and_lock_v0.py` ($E_8$ structure constants).

---

## References

### A. Self-citations
- **[S1]** N. Kihara, *Crystal Selection and Melting in the 3D Cubic Triangle-Loop Product (Rapid Report 1)*, Zenodo (2026-11-28), Concept DOI: `10.5281/zenodo.24614040` / Version DOI: `10.5281/zenodo.24614041` (rev. Concept DOI: `10.5281/zenodo.24616930` / Version DOI: `10.5281/zenodo.24616931`).
- **[P8]** N. Kihara, *Pure $SU(3)_C$ Multi-Shell Color Confinement and Two-Action Coupling $\kappa$ / Local Fiber Lock (Part VIII)*, Zenodo (2026-11-29), Concept DOI: `10.5281/zenodo.24638935` / Version DOI: `10.5281/zenodo.24638936`.
- **[P11]** N. Kihara, *248D $E_8$ $\mathrm{Tri}(f)$ Exact Crystal Theorem, Universal $7/5$ Selective SSB, and Triple-Constraint Lock Window (Part XI)*, Zenodo (2026-11-29), Concept DOI: `10.5281/zenodo.24640678` / Version DOI: `10.5281/zenodo.24640679`.
- **[S]** N. Kihara, *Synthesis of Unified Structures in the 3D Cubic Triangle-Loop Product and Self-Review Audit of 18 Prior Papers (Second Synthesis Paper)*, Zenodo (2026-11-30), Concept DOI: `10.5281/zenodo.24667653` / Version DOI: `10.5281/zenodo.24667654`.
- **[A]** N. Kihara, *Schur–Casimir Stability Theorem and Product Splitting of $E_8$ in the 3D Cubic Triangle-Loop Product (Rapid Report A)*, Zenodo (2026-11-30), Concept DOI: `10.5281/zenodo.24672927` / Version DOI: `10.5281/zenodo.24672928` (published simultaneously).

### B. External references
- **[E1]** R. Gurau, *The 1/N expansion of colored tensor models*, Ann. Henri Poincaré **12**, 829–847 (2011).
- **[E2]** S. Carrozza and A. Tanasa, *O(N) random tensor models*, Lett. Math. Phys. **106**, 1531–1559 (2016), arXiv:1512.06718.
- **[E3]** E. Witten, *An SYK-like model without disorder*, J. Phys. A **52**, 474002 (2019), arXiv:1610.09758.
- **[E4]** I. R. Klebanov and G. Tarnopolsky, *Uncolored random tensors, melon diagrams, and the Sachdev–Ye–Kitaev models*, Phys. Rev. D **95**, 046004 (2017), arXiv:1611.08915.
