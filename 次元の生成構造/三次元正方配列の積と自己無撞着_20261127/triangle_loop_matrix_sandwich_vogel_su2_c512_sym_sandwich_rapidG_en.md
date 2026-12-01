# Matrix-Sandwich Representation and Vogel's Universal Decomposition of the Triangle-Loop Product: $SU(2)$ Uniqueness Across All Simple Lie Algebras, Exact Derivation of $c = 512/21$, Characterization of the 216 Variants, and Discovery of the $O(N)^3$-Symmetric Sandwich Operator (Rapid Report G)
## ― Folding Rapid Reports A–F into a Single Matrix Structure, Advancing Open Problems, and Identifying the Twin Operator $S$ That Keeps the Octonion Table Without Melting It ―

**Author:** Noriaki Kihara (WF System Co., Ltd.)
**ORCID:** 0009-0004-6753-4020
**Date:** December 1, 2026 (v1.1)
**Version DOI:** 10.5281/zenodo.24714533 (v1.1; v1.0: 10.5281/zenodo.24714297)
**Concept DOI:** 10.5281/zenodo.24714296
**Changes in v1.1:** The English version has been retranslated in full from the Japanese version (the v1.0 English version was a condensed rendering that omitted caveats, Eq. (18) and other material). The rounding-level values in §2.1 and §4 were updated to the output of the published reproduction code (Python 3.11.0, NumPy 2.4.4). The list of dependent modules in §8 was completed. The results and conclusions are unchanged from v1.0.
**Scope & Role:** The seventh rapid report, following the second synthesis paper [S], Rapid Reports A–F [A–F], and the pure-mathematics synthesis paper [S-AF]. Starting from the matrix-sandwich representation $\mathrm{Tri}(T)_j = \sum_p M_p M_j M_p$, obtained by a mere rearrangement of indices, we organize the main results of Rapid Reports A–F into a single algebraic framework and report (1) the uniqueness of $SU(2)$ as the absolutely stable case among all simple Lie algebras, (2) a floating-point-free exact derivation of the center-manifold coefficient $c = 512/21$ (Synthesis Paper [S-AF] §7.1 Open Problem 3), (3) the condition that cuts out the 10 $\mathbb{O}$-preserving variants among the 216 variants, together with an account of the number of classes independent under leg permutations (Rapid Report B [B] §7 Open Problem 1), and (4) the discovery of the symmetric sandwich operator $S(T)_j = \sum_p M_p M_j^{\mathsf T} M_p$, which is $O(N)^3$-covariant and stabilized by triality $\mathrm{Spin}(8)$.

---

## Abstract

For the triangle-loop product of real third-order tensors
$$\mathrm{Tri}(T)_{ijk} = \sum_{p,q,r} T_{ipq} T_{qjr} T_{rpk}, \qquad T(\tau+1) = \frac{\mathrm{Tri}(T(\tau))}{\|\mathrm{Tri}(T(\tau))\|_F} \tag{1}$$
we introduce the family of matrices $(M_j)_{ik} := T_{ijk}$ labelled by the second index. Then, identically,
$$\mathrm{Tri}(T)_j = \sum_p M_p\, M_j\, M_p. \tag{2}$$
Using this matrix-sandwich representation together with deterministic exact and numerical computations (no random numbers), we obtained the following six results.

1. **Unification of known theorems through the matrix-sandwich representation [established]**: From Eq. (2), the continuous symmetry group $GL(N)\times O(N)$ of Rapid Report E [E] follows immediately as simultaneous conjugation $M_j \mapsto X M_j X^{-1}$ together with the label rotation $O(N)$. The Lie-algebra crystal $\mathrm{Tri}(f) = -(h^\vee/2)f$ is precisely the color-factor identity $T^a T^b T^a = (C_F - C_A/2)T^b$, and the Hurwitz selection ($\mathbb{C}$ annihilated, $\mathbb{H},\mathbb{O}$ of period 2, $\mathbb{S}$ broken, $\cos(T,\mathrm{Tri}\,T) = (n-2)/n$) is derived in three lines from the Clifford relation $M_a M_b + M_b M_a = -2\delta_{ab}$ alone (the non-associativity of the octonions is not used).
2. **Vogel's universal decomposition and the $SU(2)$ uniqueness theorem across all simple Lie algebras [established]**: Inserting Vogel's universal decomposition [E1–E3] $\mathrm{Sym}^2(\mathfrak{g}) = \mathbf{1}\oplus Y_2(\alpha)\oplus Y_2(\beta)\oplus Y_2(\gamma)$ ($\alpha=-2,\ \alpha+\beta+\gamma=h^\vee$) into the theorem $\mu(R) = 3 - C_2(R)/h^\vee$ of Rapid Report A [A], the Cartan square $2\theta$ is always stable ($\mu = 1 - 2/h^\vee < 1$) and the other components are always unstable ($\mu = 1 + \beta/h^\vee,\ 1 + \gamma/h^\vee > 1$); for all simple Lie algebras except the $Sp(n)$ series they lie in the Tri-only band. Independently of this, as a direct computation, we proved by exact Brauer–Klimyk decompositions for 35 simple Lie algebras ($A_1$–$A_{10}, B_2$–$B_8, C_2$–$C_8, D_3$–$D_8, G_2, F_4, E_6, E_7, E_8$) and explicit components for the classical series at all ranks that **$SU(2)$ is the only simple Lie algebra with no unstable metric deformation in $\Lambda^3$**.
3. **The anti-Jacobi flat family as a truncation of $su(N+k)$ [established]**: The flat family $SU(N)\oplus k\cdot(\mathbf{N}\oplus\bar{\mathbf{N}})$ of Rapid Report F [F] is the truncation of the parent Lie algebra $su(N+k)\supset su(N)\oplus su(k)\oplus u(1)$ obtained by dropping $su(k)\oplus u(1)$ and multiplying $su(N)^3$ by $r=-k/N$ ($(2,1)=su(3)\to 7\text{D}\ (\lambda=1/14)$, $(5,3)=su(8)\to 54\text{D}\ (\lambda=1/162)$). The flatness condition $N^2 - Nk - k^2 = 1$ is the norm-1 equation in the ring of golden integers $\mathbb{Z}[(1+\sqrt{5})/2]$.
4. **Floating-point-free exact derivation of the center-manifold coefficient $c = 512/21$ [established]**: Using Eq. (2), we expanded the cubic map on $V_5$ (14 monomials) in exact SymPy arithmetic (rationals and $\sqrt{7},\ \sqrt{42}$ only) and reduced $F^2$ to third order in gnomonic coordinates on the plane containing the line $L$. From the exact quadratic coefficient $a_{uu}=0$, the direct cubic term $a_{uuu} = -4/3$, the coupling to the $1/9$ direction $a_{uw} = -44\sqrt{14}/21$, and the center-manifold coefficient $h_2 = 11\sqrt{14}/14$,
   $$c = -(a_{uuu} + a_{uw}h_2) = \frac{4}{3} + \frac{484}{21} = \frac{512}{21},\qquad \frac{1}{\sqrt{c}} = \frac{\sqrt{42}}{32} \tag{3}$$
   was derived (resolving Synthesis Paper [S-AF] §7.1 Open Problem 3).
5. **Characterization of the 216 triangle-loop variants and the number of classes under leg permutations [exhaustive check / numerically confirmed]**: Each of the 216 variants has three generalized sandwich representations. The 10 variants that keep $\mathbb{O}$ as a crystal coincide, by exhaustive comparison over the 216 variants, with the algebraic condition **(C)** that requires a same-axis sandwich with equal left and right transposition on a Clifford axis $s\in\{0,1\}$ together with output consistency (216 → 18 → 14 → 10, no omissions and no extras; the periods 1/2 and the signs of the Lie-algebra eigenvalues also agree for all 10 variants). Under input × output leg permutations $S_3\times S_3$ the 10 variants reduce to **two basic operators** (Type I: Tri type, 6 variants; Type II: symmetric sandwich type $S(T)_j = \sum_p M_p M_j^{\mathsf T} M_p$, 4 variants). As iterated dynamical systems, the classes independent under leg permutations are the 6 $\mathbb{Z}_2$ classes, which fall into 3 types by the numerical linearized spectrum of $F^2$ around $O_8$ (whether Classes 2 and 5 are conjugate under other transformations such as $O(N)$ rotations or transpositions is unverified).
6. **Discovery of the $O(N)^3$-symmetric sandwich operator $S(T)$ and retention under $O_8$ defects [the identity is established; the symmetry group, spectrum and defects are numerically confirmed]**: The continuous symmetry group of Type II (representative `izx,yjx,yzk->ijk`) is exactly $O(N)^3$, as numerically confirmed for $N=3, 4$, and the stabilizer subalgebra of $O_8$ is triality $\mathrm{Spin}(8)$ (28-dimensional, $512 = \mathbf{1}\oplus 2\cdot\mathbf{28}\oplus \mathbf{35}_v\oplus \mathbf{35}_s\oplus \mathbf{35}_c\oplus \mathbf{350}$). On the space of tensors antisymmetric in legs 1 and 3 (which contains $\Lambda^3$), $S = -\mathrm{Tri}$ holds as an identity, so the results for Lie algebras, $E_8$, and the $SU(2)$ uniqueness are the same as for Tri. Around $O_8$, on the other hand, 21 of Tri's 28 unstable directions ($\mathbf{7}\oplus\mathbf{21}$ under $\mathrm{Spin}(7)$) are absorbed into the $O(8)^3$-orbit tangent space, and the numerical multipliers of $S$ become $\{1\ (\times 406),\ 1/9\ (\times 105),\ 0\ (\times 1)\}$, with **zero unstable directions**. Under single-entry defects of $O_8$ (512 cases, 150 steps), all 512/512 stayed within projective distance $9.0\times 10^{-5}$ of $O_8$ (for comparison, 448 cases departed under Tri).

---

## 1. Introduction

The second synthesis paper [S], Rapid Reports A–F [A–F], and the pure-mathematics synthesis paper [S-AF] showed that the triangle-loop product $\mathrm{Tri}(T)$ of Eq. (1) produces, from a single cubic contraction, mathematical phenomena such as the period-2 selection of the octonion multiplication table $O_8$, the stability of metric deformations of simple Lie algebras beginning with $E_8$ (the Schur–Casimir theorem $\mu(R) = 3 - C_2(R)/h^\vee$), the $\tau^{-1/2}$ convergence from the $G_2$ 3-form $\varphi$ to $O_8$ (with coefficient $c = 512/21$), and the Fibonacci classification of the anti-Jacobi two-block flat family.

This report has two aims. First, to introduce the matrix-sandwich representation Eq. (2), which is a mere rearrangement of indices, and to organize the structures found separately in Rapid Reports A–F into a single principle. Second, to use this representation to advance the open problems of Synthesis Paper [S-AF] §7.1 and Rapid Report B [B] §7 (generalization of the $SU(2)$ uniqueness to all simple Lie algebras, exact derivation of $c = 512/21$, characterization of the 10 $\mathbb{O}$-preserving variants among the 216 variants and an account of the number of leg-permutation classes), and to study the properties of the twin operator $S(T)$ found along the way.

This report stays strictly within pure mathematics and dynamical systems and keeps physical interpretation separate. We also clearly distinguish results obtained by algebraic proof or exact arithmetic [established], results obtained by finite exhaustive comparison [exhaustive check], results obtained in floating point [numerically confirmed], and unverified matters [outlook / unverified]. The computations and drafts of this report were carried out under the author's direction using Claude (Anthropic: claude.ai and Claude Code) and Antigravity (Google Gemini) in parallel.

---

## 2. Matrix-Sandwich Representation and Hurwitz Selection from the Clifford Relation [established]

### 2.1 The identity and three immediate consequences

For any real $N\times N\times N$ tensor $T$, define the $N$ matrices $(M_j)_{ik} := T_{ijk}$ of size $N\times N$, labelled by the second index. Then, by a rearrangement of indices alone,
$$\mathrm{Tri}(T)_{ijk} = \sum_{p,q,r} T_{ipq} T_{qjr} T_{rpk} = \sum_p (M_p\, M_j\, M_p)_{ik} \tag{4}$$
holds identically (maximum difference $2.1\times 10^{-14}$ on a general deterministic $5\times 5\times 5$ tensor, `cmp_ops_sandwich_clifford_vogel_check_v0.py`). The state $\{M_j\}$ applies to itself the linear map $\Phi_T(X) := \sum_p M_p X M_p$ that it builds, and the crystal condition $\mathrm{Tri}(T) = \lambda T$ can be read as "a family of matrices that are eigen-operators of the action $\Phi_T$ they generate".

From Eq. (4), three properties of Rapid Reports A–F follow immediately:
1. **$GL(N)\times O(N)$ symmetry (Rapid Report E [E], Proposition 1)**: $X \in GL(N)$ acts as simultaneous conjugation of all $M_j$, $M_j \mapsto X M_j X^{-1}$, and $Y \in O(N)$ acts as the orthogonal rotation of the label, $M_j \mapsto \sum_b Y_{jb} M_b$. Eq. (4) commutes with simultaneous conjugation, and $\sum_p$ is invariant under orthogonal rotations, so $GL(N)\times O(N)$ covariance follows in one line.
2. **Lie-algebra crystal = color-factor identity**: For the adjoint representation matrices $(T_a)_{bc} = -f_{abc}$ of a compact simple Lie algebra, $\sum_p T_p T_j T_p = (-C_2(\mathrm{adj}) + h^\vee/2) T_j = -(h^\vee/2) T_j$. This is identical to the color-factor identity $T^a T^b T^a = (C_F - C_A/2) T^b$, known in quantum chromodynamics and elsewhere, and the proof of Theorem 1 of Rapid Report F [F] is the same identity on the representation $V$.
3. **Rank-1 fixed points**: When all $M_j$ are multiples of the same rank-1 matrix, $M_j = y_j\, x z^{\mathsf T}$, we have $\sum_p M_p M_j M_p = (y\cdot y)(z\cdot x)^2 M_j$. The end state after melting in Rapid Report E [E] §6 has this form.

### 2.2 Three-line proof of Hurwitz selection from the Clifford relation

Suppose that $M_0 = I_n$ and that $M_a$ ($a = 1,\dots,n-1$) satisfy the Clifford relation
$$M_a M_b + M_b M_a = -2\delta_{ab} I_n \tag{5}$$
(the transposes of the right-multiplication matrices of a composition algebra, $M_j = R_j^{\mathsf T}$, are of this kind). Substituting into Eq. (4),
- $j = 0$: $\sum_p M_p^2 = I_n - (n-1)I_n = (2 - n) M_0$
- $j = a$: $M_0 M_a M_0 + M_a^3 + \sum_{p\ne 0,a} M_p M_a M_p = M_a - M_a + (n-2) M_a = (n-2) M_a$

Hence
$$\mathrm{Tri}:\ (M_0,\ M_a) \longmapsto \big((2-n)M_0,\ (n-2)M_a\big),\qquad \cos(T, \mathrm{Tri}\,T) = \frac{n-2}{n} \tag{6}$$
follows in three lines.

| Algebra | $n$ | Consequence of Eq. (6) | $\cos(T,\mathrm{Tri}\,T)$ $=(n-2)/n$ | Check error |
| :--- | :-: | :--- | :-: | :---: |
| $\mathbb{R}$ | 1 | Fixed ($+1$ times) | $1$ | $0$ |
| $\mathbb{C}$ | 2 | $\mathrm{Tri}=0$ (annihilated in one step) | — | $0$ |
| $\mathbb{H}$ | 4 | Only the real unit changes sign (period 2) | $1/2$ | $0$ |
| $\mathbb{O}$ | 8 | Only the real unit changes sign (period 2) | $3/4$ | $0$ |
| $\mathbb{S}$ | 16 | Eq. (5) fails (defect 2) → breaks down | — | difference $8$ |

This derivation uses Eq. (5) only and does not use the non-associativity of the octonions at all. By the Hurwitz–Radon theorem [E4, E5], the dimensions in which $\mathbb{R}^n$ carries $n-1$ anticommuting orthogonal complex structures are limited to $n = 1, 2, 4, 8$. The value $\cos(O_8, \mathrm{Tri}\,O_8) = +3/4$ of Rapid Report E [E] is also $(n-2)/n$ at $n=8$.

---

## 3. Vogel's Universal Decomposition and the $SU(2)$ Uniqueness Theorem Across All Simple Lie Algebras [established]

### 3.1 Making the Tri-only band a general theorem via Vogel's universal decomposition

By Vogel's universal decomposition [E1, E2, E3], the symmetric square of the adjoint representation of a simple Lie algebra $\mathfrak{g}$ decomposes, in terms of the Vogel parameters $(\alpha,\beta,\gamma)$ ($\alpha = -2,\ \alpha+\beta+\gamma = h^\vee$), as
$$\mathrm{Sym}^2(\mathfrak{g}) = \mathbf{1} \oplus Y_2(\alpha) \oplus Y_2(\beta) \oplus Y_2(\gamma), \tag{7}$$
and with the normalization $C_2(\mathrm{adj}) = h^\vee$ the quadratic Casimir takes the values $C_2 \in \{0,\ 2h^\vee+2,\ 2h^\vee-\beta,\ 2h^\vee-\gamma\}$ (components of dimension 0 do not appear). Substituting this into the Schur–Casimir stability theorem $\mu(R) = 3 - C_2(R)/h^\vee$ of Rapid Report A [A] gives
$$\mu\big(Y_2(\alpha)\big) = 1 - \frac{2}{h^\vee} < 1,\qquad \mu\big(Y_2(\beta)\big) = 1 + \frac{\beta}{h^\vee} > 1,\qquad \mu\big(Y_2(\gamma)\big) = 1 + \frac{\gamma}{h^\vee} > 1. \tag{8}$$
That is, **the Cartan square $Y_2(\alpha) = 2\theta$ is always stable, and all other nontrivial components are always Tri-unstable**. In particular, for Deligne's exceptional series [E2], $\beta = (h^\vee + 6)/3$ gives the single curve $\mu = 4/3 + 2/h^\vee$, on which all of them lie ($E_8: 7/5,\ E_7: 13/9,\ E_6: 3/2,\ F_4: 14/9,\ G_2: 11/6$).

Furthermore, the condition for lying in the Tri-only instability band $h^\vee \le C_2 < 2h^\vee$ ($1 < \mu \le 2$) is $0 < \beta,\gamma \le h^\vee$, and from $\beta + \gamma = h^\vee + 2$ it holds for all simple Lie algebras except the $Sp(n)$ series ($\gamma = n + 2 > h^\vee$, i.e. $C_2 = h^\vee - 1$, unstable also under the Ricci flow). Therefore, **the fact of Rapid Report C [C] that "all six steps of the grand-unification cascade lie in the Tri-only band" is not a property specific to the cascade, but a corollary of a general theorem for all simple Lie algebras except the $Sp(n)$ series that follows from Vogel's decomposition [E1–E3]** (Figure 1(a)). Note that the general form of Eq. (8) and the statement that "all simple Lie algebras except the $Sp(n)$ series lie in the band" rely on Vogel's decomposition [E1–E3]; what we computed directly in this report are the 35 algebras of the next subsection.

![Figure 1: (a) Multipliers of metric deformations in Sym²(g) obtained from Vogel's universal decomposition, and the SU(2) uniqueness across all simple Lie algebras. (b) Exact eigenvalues of the anti-Jacobi flat family = truncations of su(N+k).](results/fig_sandwich_vogel_en.png)

### 3.2 Direct proof of the $SU(2)$ uniqueness theorem across all simple Lie algebras

Rapid Report C [C] and Synthesis Paper [S-AF] stopped at "within the range examined, the absolutely stable end point of $\Lambda^3$ metric deformations is $SU(2)$ only". In this subsection we prove this for all simple Lie algebras by direct exact computation and explicit components of the classical series, without relying on the formulas of the Vogel literature (`cmp_ops_sym2_vogel_all_simple_v0.py`, rationals and integers only, about 5 s).

1. **Exact decomposition for 35 simple Lie algebras**: All roots were generated from the Cartan matrix by the Weyl group, and $\mathrm{Sym}^2(\mathfrak{g})$ was decomposed exactly into irreducibles, including multiplicities, by the Brauer–Klimyk formula. The 35 algebras are $SU(2)$–$SU(11)$ ($A_1$–$A_{10}$), $SO(5)$–$SO(17)$ ($B_2$–$B_8$), $Sp(2)$–$Sp(8)$ ($C_2$–$C_8$), $SO(6)$–$SO(16)$ ($D_3$–$D_8$), and all five exceptional types ($G_2, F_4, E_6, E_7, E_8$). For all 35 algebras the decomposition is multiplicity-free and the Casimirs agree with $\{0,\ 2h^\vee+2,\ 2h^\vee-\beta,\ 2h^\vee-\gamma\}$.
2. **Generalization to all ranks**: The explicit components of the classical series that lie in $\mathrm{Sym}^2(\mathfrak{g})$, other than $\mathbf{1}$ and $2\theta$, and have $\mu > 1$ are as follows (normalization $C_2(\mathrm{adj}) = h^\vee$):
   - **$SU(N)$ ($N \ge 3$)**: The totally symmetric $d$-symbol $d_{abc} = 2\mathrm{Tr}(\{T_a, T_b\}T_c)$ gives a nonzero invariant map $\mathrm{Sym}^2(\mathfrak{g}) \to \mathfrak{g}$, so the adjoint representation $\mathrm{adj}$ lies in $\mathrm{Sym}^2(\mathfrak{g})$. Since $C_2(\mathrm{adj}) = N = h^\vee$, $\mu = 3 - 1 = 2 > 1$.
   - **$SO(N)$ ($N \ge 7$)**: On $\mathfrak{so}(N) \cong \Lambda^2 V$, the wedge map $\Lambda^2 V \otimes \Lambda^2 V \to \Lambda^4 V$ is symmetric under exchange of the two 2-forms, so $\Lambda^4 V \subset \mathrm{Sym}^2(\mathfrak{so}(N))$. The Casimir of the highest weight ($2\omega_3$ for $N=7$, $2\omega_3$ and $2\omega_4$ for $N=8$, $2\omega_4$ for $N=9$, $\omega_4$ for $N \ge 10$) is $C_2(\Lambda^4 V) = 2(N-4) = 2h^\vee - 4$, and $\mu = 3 - (2h^\vee - 4)/h^\vee = 1 + 4/(N-2) > 1$ ($SO(5)\cong Sp(2)$ and $SO(6)\cong SU(4)$ were computed directly).
   - **$Sp(n)$ ($n \ge 2$)**: On $\mathfrak{sp}(n) \cong \mathrm{Sym}^2 V$, the antisymmetric part (with the trace removed) of the contraction of one leg by the symplectic form $\Omega$ gives a nonzero invariant map $\mathrm{Sym}^2(\mathrm{Sym}^2 V) \to \Lambda^2_0 V$, so $\Lambda^2_0 V \subset \mathrm{Sym}^2(\mathfrak{sp}(n))$. The Casimir of the highest weight $\omega_2$ is $C_2(\Lambda^2_0 V) = n = h^\vee - 1$, and $\mu = 3 - (h^\vee - 1)/h^\vee = 2 + 1/(n+1) > 1$ (since $C_2 < h^\vee$ it is unstable also under the Ricci flow, but $\mu > 1$).
   All five exceptional types were computed directly, and each has one component with $\mu > 1$ ($G_2: \mathbf{27}\ (11/6)$, $F_4: \mathbf{324}\ (14/9)$, $E_6: \mathbf{650}\ (3/2)$, $E_7: \mathbf{1539}\ (13/9)$, $E_8: \mathbf{3875}\ (7/5)$).
3. **Theorem ($SU(2)$ uniqueness)**: The only simple Lie algebra for which $\mathrm{Sym}^2(\mathfrak{g})$ degenerates to $\mathbf{1} \oplus (2\theta)$ and which has no metric deformation with $\mu > 1$ is **$SU(2)$ ($\mathrm{Sym}^2(\mathbf{3}) = \mathbf{1}\oplus\mathbf{5},\ \mu = 0$)**.

Note that this statement concerns "metric deformations within $\Lambda^3$ around simple Lie-algebra crystals"; the block winner-take-all of product (semisimple) crystals [C] is a separate problem. Moreover, in the full $N^3$ space, conversely, $SU(2)$ is the most unstable, with maximal multiplier $3.701562$ [C].

---

## 4. The Anti-Jacobi Flat Family Identified: Truncation of $su(N+k)$ and the $\mathbb{Z}[\phi]$ Norm-1 Equation [established]

The infinite family of flat-Gram crystals $SU(N)\oplus k\cdot(\mathbf{N}\oplus\bar{\mathbf{N}})$ ($k^2 + Nk - (N^2 - 1) = 0$) found in Rapid Report F [F] is constructed uniformly from the Grassmannian-type decomposition of the parent Lie algebra $su(N+k)$,
$$su(N+k) \supset su(N) \oplus su(k) \oplus u(1),\qquad \text{complement } V = (\mathbf{N},\bar{\mathbf{k}})\oplus\mathrm{c.c.} \cong k\cdot(\mathbf{N}\oplus\bar{\mathbf{N}}), \tag{9}$$
as the truncation obtained by dropping all indices of $su(k)\oplus u(1)$, multiplying the $su(N)^3$ block by $r = -k/N$, and keeping the $su(N)\wedge V\wedge V$ block as it is (inside the parent, $I_V = (N+k) - N = k$ and $h^\vee = N$ are fixed automatically).

| $(N,k)$ | Parent Lie algebra | Dimension $d=k(k+3N)$ | Numerical $\lambda$ | Theoretical $\lambda_{\mathrm{flat}}$ | Crystal residual | Gram eigenvalue (min = max) |
| :----: | :------: | :------: | :--------------: | :-------: | :--------: | :---------: |
| $(2,1)$ | $su(3)$ | $7$ | `0.071428571429` | $1/14$ | $0$ | $1/7$ |
| $(5,3)$ | $su(8)$ | $54$ | `0.006172839506` | $1/162$ | $1.3\times 10^{-18}$ | $1/54$ |

- For $(2,1)$, the 7-dimensional space obtained from $su(3)$ by dropping $u(1)$ is exactly the $G_2$ 3-form $\varphi$; this is what "the emergence of $\varphi$ from the neighbourhood of $su(3)$" in Rapid Report D [D] is algebraically.
- The Fibonacci family is the sequence of truncations of $su(F_{2m+2})$ ($su(3)$, $su(8)$, $su(21)$, $su(55)$, $su(144)$, $\dots$; dimensions $7$, $54$, $376$, $2583$, $17710$, $\dots$) (Figure 1(b)), and the flatness condition $N^2 - Nk - k^2 = 1$ is the norm-1 equation in the ring of golden integers $\mathbb{Z}[(1+\sqrt{5})/2]$.
- The three decompositions of $E_8$ ($E_7\times SU(2)$ and the others) have the same construction, "drop one factor from the parent Lie algebra and reverse the sign", and the Jacobi phase ($\lambda < 0$) and the anti-Jacobi phase ($\lambda > 0$) are connected continuously through truncations of the parent Lie algebra.

---

## 5. Exact Derivation of the Center-Manifold Coefficient $c = 512/21$ [established]

### 5.1 Clifford-degree eigenvalues of the map $\Phi$

Diagonalizing the map $\Phi(X) = \sum_p M_p X M_p$ built from the octonion $M_p$ on $\mathrm{End}(\mathbb{R}^8)$ (64-dimensional), when $X$ is a product of $k$ of the $M_a$ ($k = 0, 1, 2, 3$) we have $\Phi(X) = (1 - (-1)^k(7 - 2k))X$, and the eigenvalues are
$$-6\ (\times 1),\qquad +6\ (\times 7),\qquad -2\ (\times 21),\qquad +2\ (\times 35) \tag{10}$$
($1 + 7 + 21 + 35 = 64$). Their ratios to the crystal eigenvalue $6$ are $\mp 1,\ \pm 1/3$, which gives the origin of the multiplier $1/9 = (1/3)^2$ of the two-step map $F^2$.

### 5.2 The exact 14 monomials on $V_5$ and the derivation of $c = 512/21$ (resolving Synthesis Paper [S-AF] §7.1 Open Problem 3)

With `cmp_ops_c512_21_exact_v0.py` (SymPy rationals and $\sqrt{7}, \sqrt{42}$ only; no floating point, no numerical differentiation, no iteration; about 1 s), we applied the matrix-sandwich representation Eq. (2) exactly to the basis $B_0,\dots,B_4$ [E] of the 5-dimensional $G_2$-invariant space $V_5$. The leakage outside $V_5$ is identically $0$, and the cubic map closes with the following 14 monomials:
$$\begin{aligned}
x_0' &= x_0^3 + \tfrac{1}{\sqrt{7}}x_1 x_2 x_3,\\
x_1' &= \tfrac{1}{\sqrt{7}}x_0 x_1 x_2 + \tfrac{1}{7}x_1^2 x_3 + \tfrac{1}{7}x_1 x_4^2,\\
x_2' &= \tfrac{1}{\sqrt{7}}x_0 x_1 x_3 + \tfrac{1}{7}x_2^3 - \tfrac{1}{7}x_2 x_4^2,\\
x_3' &= \tfrac{1}{\sqrt{7}}x_0 x_2 x_3 + \tfrac{1}{7}x_1 x_3^2 + \tfrac{1}{7}x_3 x_4^2,\\
x_4' &= -\tfrac{2}{7}x_1 x_3 x_4 + \tfrac{1}{7}x_2^2 x_4 + \tfrac{1}{14}x_4^3.
\end{aligned} \tag{11}$$
(Note: "15 nonzero coefficients" in Rapid Report E [E] §5.1 counts index orderings separately; the two $-\tfrac{1}{7}$ terms of $x_4'$ combine into the single monomial $-\tfrac{2}{7}x_1 x_3 x_4$, giving 14 monomials.)

After confirming exactly that $\mathrm{Tri}(\mathrm{Tri}(x_{\mathbb{O}})) = \tfrac{81}{1048576}\,x_{\mathbb{O}}$ and $\cos(x_{\mathbb{O}}, \mathrm{Tri}\,x_{\mathbb{O}}) = 3/4$, we took gnomonic coordinates $(a, b)$ centered at $x_{\mathbb{O}}$ in the three-dimensional subspace containing the line $L$ ($x_1 = x_2 = -x_3$), and expanded $F^2$ exactly to third order.
- The linear part is $\begin{pmatrix} 19/27 & 8\sqrt{2}/27 \\ 8\sqrt{2}/27 & 11/27 \end{pmatrix}$, with eigenvalues exactly $1$ and $1/9$. The neutral unit vector in $V_5$ coordinates is $v = (\sqrt{42}/8,\ -\sqrt{6}/8,\ -\sqrt{6}/8,\ \sqrt{6}/8,\ 1/4)$.
- The coefficients of the expansion in eigen-coordinates $(u, w)$, $u' = u + a_{uu} u^2 + a_{uw} u w + a_{uuu} u^3 + \cdots$ and $w' = w/9 + b_{uu} u^2 + \cdots$, are exactly
  $$a_{uu} = 0,\qquad a_{uuu} = -\frac{4}{3},\qquad a_{uw} = -\frac{44\sqrt{14}}{21},\qquad b_{uu} = \frac{44\sqrt{14}}{63}. \tag{12}$$
- The center manifold $w = h_2 u^2 + \cdots$ has $h_2 = b_{uu}/(1 - 1/9) = 11\sqrt{14}/14$, and the cubic coefficient of the reduced map $u' = u - c u^3 + O(u^4)$ is
  $$c = -(a_{uuu} + a_{uw}h_2) = \frac{4}{3} + \frac{484}{21} = \frac{512}{21},\qquad \frac{1}{\sqrt{c}} = \frac{\sqrt{42}}{32}. \tag{13}$$
  Here $4/3$ is the direct cubic term along the neutral direction, and $484/21$ is the product of the coupling to the $1/9$ direction and the curvature of the center manifold. Gnomonic coordinates and spherical arc length differ at third order ($\delta = \arctan u$), but since $a_{uu} = 0$ the cubic coefficient $c$ is exactly invariant under coordinate changes that preserve the linear part, and it agrees with the 80-digit numerical result of Rapid Report E [E] (difference $3.3\times 10^{-18}$).

---

## 6. Sandwich-Type Classification of the 216 Variants and Discovery of the Symmetric Sandwich Operator $S(T)$

### 6.1 Condition (C) cutting out the 10 $\mathbb{O}$-preserving variants among the 216 variants [exhaustive check]

Depending on the choice of the summation variable $p \in \{z, x, y\}$, each of the 216 triangle-loop variants `A,B,C->ijk` (Rapid Report B [B]) has three generalized matrix-sandwich representations
$$\big(\mathrm{Op}(T)^{(\mathrm{out})}\big)^{t_{\mathrm{out}}} = \sum_p \big(M^{(s_L)}_p\big)^{t_L}\,\big(M^{(s_C)}_\ell\big)^{t_C}\,\big(M^{(s_R)}_p\big)^{t_R} \tag{14}$$
(maximum difference $3.03\times 10^{-14}$ over all $216\times 3 = 648$ representations on a deterministic $4^3$ tensor, `cmp_ops_216_sandwich_classification_v0.py`). Here $(M^{(s)}_p)_{uv}$ is the slice matrix with axis $s \in \{0, 1, 2\}$ as the label, and $t \in \{\mathrm{N}, \mathrm{T}\}$ indicates whether the matrix is transposed. For composition algebras ($\mathbb{H}, \mathbb{O}$), with the left multiplication $L_p$, the right multiplication $R_p$, and the conjugation matrix $J = \mathrm{diag}(1, -1, \dots, -1)$,
$$M^{(0)}_p = L_p^{\mathsf T},\qquad M^{(1)}_p = R_p^{\mathsf T},\qquad M^{(2)}_p = L_p J = J R_p^{\mathsf T} \tag{15}$$
hold with error $0$, so axes $0$ and $1$ are the Clifford axes.

By exhaustive comparison over all 216 variants, we confirmed that the 10 variants that keep $\mathbb{O}$ as a crystal (period 1 or 2) coincide exactly with the following algebraic condition **(C)** (10 = 10, no omissions and no extras, `cmp_ops_216_sandwich_theorem_v0.py`):

> **Condition (C):** For some summation variable $p \in \{x, y, z\}$,
> 1. **Same Clifford axis with equal left and right transposition**: $s_L = s_C = s_R = s \in \{0, 1\}$ and $t_L = t_R$ (216 → **18 variants**; all of them multiply $\mathbb{O}$ by $\pm 6$ in the first step with no leakage).
> 2. **The output axis is also a Clifford axis**: $\mathrm{out\_axis} \in \{0, 1\}$ (18 → **14 variants**).
> 3. **Anti-automorphism consistency when the output axis switches**: if $\mathrm{out\_axis} \ne s$, then $t_C \ne t_{\mathrm{out}}$ (14 → **10 variants**).

The period and the sign of the Lie-algebra eigenvalue also agree for all 10 variants: the 3 variants with $\mathrm{out\_axis} = s$ and $t_C \ne t_{\mathrm{out}}$ have period 1 ($\mathrm{Op}(T_{\mathbb{O}}) = -6 T_{\mathbb{O}}$, Lie-algebra eigenvalue $+h^\vee/2$), and the remaining 7 variants have period 2 (Lie-algebra eigenvalue $-h^\vee/2$).

### 6.2 Two basic operators and six classes independent under leg permutations [exhaustive check / numerically confirmed]

Comparing all input × output leg permutations $S_3\times S_3$ ($\mathrm{Op}_2(T) = \pi_{\mathrm{out}}(\mathrm{Op}_1(\pi_{\mathrm{in}}(T)))$) on a deterministic general $4^3$ tensor, the 10 variants reduce to **two basic operators**:
- **Type I (Tri type, 6 variants)**: $\mathrm{Tri}(T)_j = \sum_p M_p M_j M_p$ (the transpositions of the left, right and center factors agree).
- **Type II (symmetric sandwich type, 4 variants)**:
  $$S(T)_j = \sum_p M_p\, M_j^{\mathsf T}\, M_p \qquad (\texttt{izx,yjx,yzk->ijk}) \tag{16}$$
  (only the center factor has the opposite transposition; the representative `izx,yjx,yzk->ijk` is a pure same-axis sandwich on all three axes, and all 4 variants map to one another by output-leg permutations alone).

As iterated dynamical systems, the classes independent under the leg permutation acting simultaneously on input and output (the input two-leg swap $\mathbb{Z}_2$) are the **6 $\mathbb{Z}_2$ classes** of Rapid Report B [B]. Numerically diagonalizing the 512-dimensional Jacobian of the two-step map $F^2$ around $O_8$ for all 10 variants, the 6 classes fall into the following 3 spectral types (multipliers are numerical eigenvalues read as rationals [numerically confirmed]):

| $\mathbb{Z}_2$ class (size) | Representative variant | Basic type | Period | Numerical multipliers of $F^2$ around $O_8$ (multiplicity) |
| :---: | :--- | :---: | :---: | :--- |
| Class 1 (2) | `izx,xjy,yzk` (**Tri**) | I (Tri) | 2 | $25/9$ ($\times 28$), $1$ ($\times 210$), $1/9$ ($\times 273$), $0$ ($\times 1$) |
| Class 4 (2) | `izx,yxj,ykz` | I (Tri) | 1 | $25/9$ ($\times 28$), $1$ ($\times 210$), $1/9$ ($\times 273$), $0$ ($\times 1$) |
| Class 2 (2) | `ixz,yxj,ykz` | II ($S$) | 2 | $1$ ($\times 406$), $1/9$ ($\times 105$), $0$ ($\times 1$) (**0 unstable directions**) |
| Class 3 (1) | `izx,yjx,yzk` (**$S$**) | II ($S$) | 1 | $1$ ($\times 406$), $1/9$ ($\times 105$), $0$ ($\times 1$) (**0 unstable directions**) |
| Class 5 (1) | `zix,jyx,zyk` | II ($S$) | 2 | $1$ ($\times 406$), $1/9$ ($\times 105$), $0$ ($\times 1$) (**0 unstable directions**) |
| Class 6 (2) | `zix,xyj,kyz` | I (cyclic output) | 2 | Complex eigenvalues present ($\max|\mathrm{Im}| \approx 1.50$) |

Classes 1 and 4, and Class 3 and Classes 2 and 5, differ in period and are therefore distinguished as dynamical systems. On the other hand, **Classes 2 and 5 have the same period (2) and the same spectrum, and whether they are conjugate to each other under transformations other than leg permutations ($O(N)$ rotations, transpositions, etc.) is unverified**. The scope of this subsection is therefore "the classes independent under leg permutations are 6" (a partial answer to Rapid Report B [B] §7 Open Problem 1).

### 6.3 The symmetric sandwich operator $S(T)$: symmetry, $\mathrm{Spin}(8)$ decomposition, agreement on $\Lambda^3$, and behaviour under $O_8$ defects

We studied the properties of Type II ($S(T)_j = \sum_p M_p M_j^{\mathsf T} M_p$) with `cmp_ops_sym_sandwich_analysis_v0.py` (no random numbers, about 2 min) (Figure 2):

1. **Continuous symmetry group $O(N)^3$ [numerically confirmed ($N=3, 4$)]**: Solving for the infinitesimal symmetries on general tensors with $N=3, 4$, we found, apart from 2 trivial scalar directions, exactly $so(N)^3$ (dimensions $9, 18$). In matrix terms these are $M_j \mapsto X M_j Y^{\mathsf T}$ ($X, Y \in O(N)$) together with the label rotation $O(N)$, so $S$ has the same $O(N)^3$ covariance as the melonic operator D (the $GL(N)\times O(N)$ of Tri cannot rotate legs 1 and 3 independently).
2. **The stabilizer subalgebra of $O_8$ = triality $\mathrm{Spin}(8)$, and what 406 and 105 are [the decomposition is established; the multipliers are numerically confirmed]**: The subalgebra of $O(8)^3$ that fixes $O_8$ is the 28-dimensional triality $\mathrm{Spin}(8)$ ($\mathbf{8}_v, \mathbf{8}_s, \mathbf{8}_c$ on the three legs). The exact Brauer–Klimyk decomposition for $D_4$ and the numerical diagonalization of the Casimir on the 512-dimensional space (ratios $0 : 12/7 : 16/7 : 24/7$) give
   $$\mathbf{8}_v \otimes \mathbf{8}_s \otimes \mathbf{8}_c = \mathbf{1} \oplus 2\cdot\mathbf{28} \oplus \mathbf{35}_v \oplus \mathbf{35}_s \oplus \mathbf{35}_c \oplus \mathbf{350}. \tag{17}$$
   The $D(F^2)$ of both $S$ and the melonic operator D commute with this $\mathrm{Spin}(8)$ (commutator $10^{-15}$), so they are scalar on each block, and the multiplicities agree with those of the melonic operator in Rapid Report B [B] §4.5, $\{25/9\ (\times 105),\ 1\ (\times 406),\ 0\ (\times 1)\}$: **$406 = 56\,(O(8)^3\text{ orbit } 2\cdot\mathbf{28}) + 350$** and **$105 = \mathbf{35}_v \oplus \mathbf{35}_s \oplus \mathbf{35}_c$** (the numerical multiplier is $1/9$ for $S$ and $25/9$ for the melonic operator).
3. **Why Tri's 28 unstable directions disappear under $S$ [numerically confirmed]**: The stabilizer subalgebra of $O_8$ for Tri is 21-dimensional, and from the Casimir ratios $6:10:12:14:18:20$ and the multiplicities it is identified as $\mathrm{Spin}(7)$ ($\mathbf{8}\otimes(\mathbf{1}\oplus\mathbf{7})\otimes\mathbf{8}$ of $B_3$). Tri's 28 unstable directions ($25/9$) split as $\mathbf{7}\oplus\mathbf{21}$ under $\mathrm{Spin}(7)$, and of these **21 directions lie in the $O(8)^3$-orbit tangent space (56-dimensional)** (singular value $1$). Directions that are neutral by symmetry under $S$ (multiplier $1$) are made unstable, to $25/9$, under Tri, which cannot rotate legs 1 and 3 independently.
4. **On $\Lambda^3$, $S = -\mathrm{Tri}$ is an identity [established]**: If $T$ is antisymmetric in legs 1 and 3 ($T_{bja} = -T_{ajb}$), then
   $$S(T)_{ijk} = \sum_{p,a,b} T_{ipa} T_{bja} T_{bpk} = -\sum_{p,a,b} T_{ipa} T_{ajb} T_{bpk} = -\mathrm{Tri}(T)_{ijk} \tag{18}$$
   holds identically (numerical difference on $\Lambda^3$: $2.2\times 10^{-16}$). Therefore **the Lie-algebra crystals, the $\Lambda^3$ spectrum of $E_8$, the Vogel decomposition, and the $SU(2)$ uniqueness theorem apply to $S$ unchanged** (only the sign of the eigenvalue is reversed, to $+h^\vee/2$). Note that in the full $N^3$ space the maximal one-step $|\mu|$ of $S$ is $3.000000$ for both $SU(2)$ and $SU(3)$, so the instability outside $\Lambda^3$ itself remains for $S$.
5. **Behaviour under single-entry defects of $O_8$ [numerically confirmed]**: Under the same conditions as Rapid Report B [B] §4.2 ($+10^{-4}$ on each of the 512 entries, 150 steps), for comparison 448 cases departed from $O_8$ under Tri, and 64 cases were within distance $10^{-3}$ at 150 steps (in Rapid Report B [B] §4.2, all 512 cases moved to a state different from the original crystal). On the other hand, **under $S$ all 512/512 cases remained within projective distance $9.0\times 10^{-5}$ of $O_8$ at 150 steps** (0 melted, 0 vanished). Decomposing the displacement according to Eq. (17), the 56 component ($O(8)^3$ orbit) is preserved and remains as a rotated octonion table, the 105 component contracts rapidly to a factor of $4\times 10^{-4}$–$6\times 10^{-4}$, and the 350 component decays slowly in a long iteration ($\varepsilon = 10^{-2}$, $10^5$ steps), $8.29\times 10^{-3} \to 9.28\times 10^{-4}$ (local power-law exponent $-0.433$).

![Figure 2: (a) Comparison of the 512-dimensional linearized F² spectrum around O₈ (Tri vs symmetric sandwich S vs melonic). (b) Narrowing of the 216 variants by condition (C), the Spin(8) decomposition of the 512-dimensional space, and comparison under O₈ single-entry defects (512 cases, 150 steps). Each value in the figure is transcribed from the computation logs of §8.](results/fig_rapidG_tri_vs_sym_sandwich_en.png)

---

## 7. Unverified Matters, Outlook, and Remaining Problems

Keeping them strictly separate from the established and confirmed results, we record the unverified matters and future problems below.

### 7.1 Correspondence with external theories [outlook / unverified]
1. **Jordan quadratic representation and $J_3(\mathbb{O})$**: Eq. (2) has the form of a sum $\sum_p U_{M_p}(M_j)$ of the Jordan quadratic representation $U_a(b) = aba$. The precise correspondence with the exceptional Jordan algebra $J_3(\mathbb{O})$ and with the earlier Part X is unverified.
2. **Analogy with the Kraus representation**: It differs from the Kraus representation of quantum channels, $\sum_p K_p X K_p^\dagger$, in whether transposition or adjoint is applied on one side (in $\sum_p M_p M_j^{\mathsf T} M_p$ of $S(T)$, only the center factor is transposed).
3. **Correspondence of formulas with Lauret's bracket flow [E7]**: A direct comparison of formulas between the bracket flow, which is cubic in the structure constants, and $\mathrm{Tri}$ has not been derived.
4. **Compact versus split $G_2$ signs**: The correspondence between the relative sign of the two blocks in $\varphi = e^{123} + \sum_i e^i\wedge\omega_i$ and the anti-Jacobi sign has not been checked against the texts of Bryant [E8] and Harvey–Lawson [E6].

### 7.2 Open computational problems [unverified]
1. **Neutrality of $\mathbf{350}$ under $S$ and the $\tau^{-1/2}$ law**: The algebraic reason why $\mathbf{350}$ has multiplier exactly $1$ for both $S$ and the melonic operator D, and an exact check of the cubic coefficient along the $\mathbf{350}$ directions and of $\tau^{-1/2}$ convergence.
2. **The 7 unstable directions of Tri outside the orbit**: The origin of the 7 directions, among Tri's 28 unstable directions ($\mathbf{7}\oplus\mathbf{21}$), that are orthogonal to the $O(8)^3$ orbit.
3. **Conjugacy of Classes 2 and 5**: Checking whether Classes 2 and 5 map to each other under transformations other than leg permutations ($O(N)$ rotations, transpositions, etc.).
4. **Reading $c = 512/21$ in terms of Clifford degrees**: A hand-calculation expression of which combination of the Clifford-degree eigenvalues ($\pm 6, \pm 2$) of Eq. (10) the term $484/21$ comes from.
5. **Splitting off to the next report (candidate Rapid Report H)**: Stability analysis of the 54-dimensional flat crystal ($(5,3)$) by the representation theory of the parent $su(8)$ ([S-AF] §7.1 Open Problem 4), and the cubic coefficients of the 140 neutral directions around the octonions outside the symmetry ([S-AF] §7.1 Open Problem 1).

---

## 8. Reproduction and Published Files

All computations in this report are deterministic (only the identity checks on general tensors use a fixed seed or deterministic trigonometric tensors).

```bash
python3 cmp_ops_sandwich_clifford_vogel_check_v0.py > results/cmp_ops_sandwich_clifford_vogel_check_v0.txt
python3 cmp_ops_c512_21_exact_v0.py
python3 cmp_ops_sym2_vogel_all_simple_v0.py
python3 cmp_ops_216_sandwich_classification_v0.py
python3 cmp_ops_216_sandwich_theorem_v0.py
python3 cmp_ops_sym_sandwich_analysis_v0.py
python3 plot_sandwich_vogel_figures_v0.py results
python3 plot_rapidG_figures_v0.py
```

| File | Content | Time |
| :--- | :--- | :---: |
| `cmp_ops_sandwich_clifford_vogel_check_v0.py` | Eq. (2) identity, Clifford selection, $so(5)$, $su(N+k)$ truncation, $\Phi$ eigenvalues, $O_8$ weight distribution | about 1 min |
| `cmp_ops_c512_21_exact_v0.py` | Derivation of the 14 monomials on $V_5$ and of $c = 512/21$ in exact SymPy arithmetic | about 1 s |
| `cmp_ops_sym2_vogel_all_simple_v0.py` | Exact Brauer–Klimyk decompositions for 35 simple Lie algebras and the $SU(2)$ uniqueness | about 5 s |
| `cmp_ops_216_sandwich_classification_v0.py` | All 648 sandwich representations of the 216 variants, the 2 basic types under $S_3\times S_3$, the 512D $O_8$ spectra of the 10 variants | about 15 s |
| `cmp_ops_216_sandwich_theorem_v0.py` | Exhaustive 10 = 10 comparison for condition (C), check of periods and Lie-algebra signs | about 5 s |
| `cmp_ops_sym_sandwich_analysis_v0.py` | $O(N)^3$ symmetry of $S(T)$, $\mathrm{Spin}(8)$ and $\mathrm{Spin}(7)$ decompositions, $\Lambda^3$ identity, $O_8$ defects and long iterations | about 2 min |
| `plot_sandwich_vogel_figures_v0.py` | Figure 1 (Japanese and English, PNG and SVG) | about 1 s |
| `plot_rapidG_figures_v0.py` | Figure 2 (Japanese and English, PNG and SVG; each value transcribed from the logs above) | about 1 s |

Each output log is saved as `results/<script_stem>.txt`. Dependent modules: `bm_product_algebra_tables_v0.py`, `cmp_ops_common_v0.py`, `cmp_ops_prepub_checks_v0.py`, `cmp_ops_steps123_v0.py`, `cmp_ops_step4_e8_mel_v0.py`, `tri_loop_part11_e8_crystal_and_lock_v0.py` (`cmp_ops_sym_sandwich_analysis_v0.py` also imports `cmp_ops_sym2_vogel_all_simple_v0.py`). We extracted only the published zip into an empty folder, ran all programs, and confirmed that the 6 logs and the 4 figures agree (the figures pixel by pixel). However, the values of rounding-level quantities (such as $2.1\times 10^{-14}$ in §2.1 and the crystal residual $1.3\times 10^{-18}$ in §4) depend on the versions of Python and NumPy (with Python 3.9.6 and NumPy 2.0.2 the residual in §4 is $1.9\times 10^{-18}$). The values in the text are those obtained with Python 3.11.0 and NumPy 2.4.4.

---

## References

### A. This research series (Noriaki Kihara)
- **[S]** N. Kihara, *Synthesis of Unified Structures in the 3D Cubic Triangle-Loop Product and Self-Review Audit of 18 Prior Papers: State-Equals-Action, Built-in Gauge, Retraction of (x,y,z,t) Readout with Fundamental Difficulties, and Appendix Audit (Rapid Reports 1-7 and Parts I-XI)*, Zenodo (2026-11-30), Concept DOI: `10.5281/zenodo.24667653` / Version DOI: `10.5281/zenodo.24667654`.
- **[A]** N. Kihara, *Schur–Casimir Stability Theorem and Product Splitting of $E_8$ in the 3D Cubic Triangle-Loop Product (Rapid Report A): $\mu(R) = 3 - C_2(R)/h^\vee$, Instability of the 3875, and a Factor-of-Two Threshold Gap with the Ricci Flow*, Zenodo (2026-11-30), Concept DOI: `10.5281/zenodo.24672927` / Version DOI: `10.5281/zenodo.24672928`.
- **[B]** N. Kihara, *The Triangle-Loop Product versus Other Cubic Self-Contractions: Tetrahedral Tensor Model, Melonic Type, and 216 Triangle-Loop Variants (Rapid Report B)*, Zenodo (2026-11-30), Concept DOI: `10.5281/zenodo.24672929` / Version DOI: `10.5281/zenodo.24672930`.
- **[C]** N. Kihara, *Tri-Only Instability Band Across All Six GUT Cascade Steps, Block-Closure Nonlinear Winner-Take-All, and Angle-Tripling Map Outside $\Lambda^3$ in the 3D Triangle-Loop Product (Rapid Report C)*, Zenodo (2026-11-30), Concept DOI: `10.5281/zenodo.24675249` / Version DOI: `10.5281/zenodo.24675250`.
- **[D]** N. Kihara, *$E_8$ $\Lambda^3$ Maximum $7/5$, Unit-Element Instability in the Full Tensor Space, Sign Conventions of the $\kappa$ Coupling, and the Emergence of the $G_2$ 3-Form ($\lambda = +1/14$) in the 3D Cubic Triangle-Loop Product (Rapid Report D)*, Zenodo (2026-12-01), Concept DOI: `10.5281/zenodo.24688105` / Version DOI: `10.5281/zenodo.24688106`.
- **[E]** N. Kihara, *$\tau^{-1/2}$ Convergence from the $G_2$ 3-Form $\varphi$ to the Octonion Table, the $GL(N)\times O(N)$ Symmetry of Tri, and the Octonion Table as a Saddle in the Full Tensor Space (Rapid Report E)*, Zenodo (2026-12-01), Concept DOI: `10.5281/zenodo.24704977` / Version DOI: `10.5281/zenodo.24704978`.
- **[F]** N. Kihara, *Universal Theorem for Anti-Jacobi Two-Block Positive-Eigenvalue Crystals: Unification of the $G_2$ 3-Form and the $\lambda > 0$ Crystals of $E_8$ Decompositions, and the Fibonacci Classification of Flat Gram Matrices (Rapid Report F)*, Zenodo (2026-12-01), Concept DOI: `10.5281/zenodo.24704979` / Version DOI: `10.5281/zenodo.24704980`.
- **[S-AF]** N. Kihara, *Pure-Mathematical Unified Structures Generated by the Triangle-Loop Product $\mathrm{Tri}(T)$ on 3D Cubic Arrays (Synthesis of Rapid Reports A–F)*, Zenodo (2026-12-01), Concept DOI: `10.5281/zenodo.24706118` / Version DOI: `10.5281/zenodo.24706119`.

### B. External references

(Note: The bibliographic data of the external references below were checked against publisher pages, arXiv, and bibliographic catalogues. Among the conclusions of this report, the $SU(2)$ uniqueness (§3.2: direct computation for 35 algebras and explicit components of the classical series), the $su(N+k)$ truncation (§4), the derivation of $c = 512/21$ (§5), and the analysis of the 216 variants and of $S(T)$ (§6) rest on the direct computations and explicit constructions of §8. On the other hand, the general form of Eq. (8) in §3.1 and the general statement that "all simple Lie algebras except the $Sp(n)$ series lie in the band" rely on Vogel's universal decomposition [E1–E3].)

- **[E1]** P. Vogel, *The universal Lie algebra*, preprint, preliminary version (June 1999).
- **[E2]** P. Deligne, *La série exceptionnelle de groupes de Lie*, C. R. Acad. Sci. Paris Sér. I Math. **322**(4), 321–326 (1996).
- **[E3]** J. M. Landsberg and L. Manivel, *A universal dimension formula for complex simple Lie algebras*, Adv. Math. **201**(2), 379–407 (2006), DOI: `10.1016/j.aim.2005.02.007`, arXiv:math/0401296.
- **[E4]** A. Hurwitz, *Über die Komposition der quadratischen Formen*, Math. Ann. **88**, 1–25 (1923).
- **[E5]** J. Radon, *Lineare Scharen orthogonaler Matrizen*, Abh. Math. Sem. Univ. Hamburg **1**, 1–14 (1922), DOI: `10.1007/BF02940576`.
- **[E6]** R. Harvey and H. B. Lawson, *Calibrated geometries*, Acta Math. **148**, 47–157 (1982), DOI: `10.1007/BF02392726`.
- **[E7]** J. Lauret, *Ricci flow of homogeneous manifolds*, Math. Z. **274**(1–2), 373–403 (2013), DOI: `10.1007/s00209-012-1075-z`, arXiv:1112.5900.
- **[E8]** R. L. Bryant, *Some remarks on $G_2$-structures*, Proc. Gökova Geometry-Topology Conference 2005, International Press, 75–109 (2006), arXiv:math/0305124.
