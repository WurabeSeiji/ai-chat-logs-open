# $E_8$ $\Lambda^3$ Maximum $7/5$, Unit-Element Instability in the Full Tensor Space, Sign Conventions of the $\kappa$ Coupling, and the Emergence of the $G_2$ 3-Form ($\lambda = +1/14$) in the 3D Cubic Triangle-Loop Product (Rapid Report D)
## ― From Lie-Algebra Crystals to the Octonion Table: Crystals Without a Unit Element Are Most Unstable Toward Acquiring One ―

**Author:** Noriaki Kihara (WF System Co., Ltd.)
**ORCID:** 0009-0004-6753-4020
**Date:** December 1, 2026
**Version DOI:** 10.5281/zenodo.24688106
**Concept DOI:** 10.5281/zenodo.24688105
**Scope & Role:** Fourth rapid report, following Rapid Report A (Schur–Casimir stability theorem and the $E_8$ product splitting), Rapid Report B (comparison with other operations) and Rapid Report C (Tri-only instability band of the grand-unification cascade). It answers, by deterministic computation, three questions left open in Rapid Reports A and C: (i) whether $7/5$ is the maximum tangent multiplier of the $E_8$ crystal over the whole totally antisymmetric space $\Lambda^3$; (ii) what the strongest unstable direction in the full tensor space is; (iii) whether the two-action coupling $\kappa$ produces coexistence of several gauge factors.

---

## Abstract

For the triangle-loop product of real third-order tensors and its normalized iteration
$$\mathrm{Tri}(T)_{ijk} = \sum_{p,q,r} T_{ipq} T_{qjr} T_{rpk}, \qquad T(\tau+1) = \frac{\mathrm{Tri}(T(\tau))}{\|\mathrm{Tri}(T(\tau))\|_F} \tag{1}$$
we study the tangent spaces of the structure-constant crystals of simple Lie algebras, $\mathrm{Tri}(f) = \lambda_0 f$ ($\lambda_0 < 0$), and of the $G_2$ 3-form $\varphi$ (the multiplication table of the imaginary octonions). No random numbers are used; everything is computed from analytically given values.

1. **The maximum multiplier of the $E_8$ crystal in $\Lambda^3$ is $7/5$ [established]**: computing the 8 multipliers of largest modulus by an iterative method (ARPACK) on $\Lambda^3(\mathfrak{e}_8)$ (about 2.51 million dimensions), all 8 equal $\mu = 7/5$ (the $\mathbf{3875}$). The maximum $7/5$ obtained in Rapid Report A for metric deformations ($\mathrm{Sym}^2$) is also the maximum over all of $\Lambda^3$, including non-metric antisymmetric directions.
2. **The strongest unstable direction in the full tensor space is of "unit-element" type $v_a\delta_{bc}$ [established]**: in the full tensor space $\mathbb{R}^{248^3}$ (about 15.25 million dimensions) the largest multiplier is $\mu = 2.120867$ (0% antisymmetric component), followed by $\mu = -2.014540$. For $su(2), su(3), so(5), su(4)$ we computed the full spectra directly and showed that the top eigenspace has multiplicity exactly $\dim\mathfrak{g}$ and that its share in the unit-element directions $v_a\delta_{bc}$ (three leg positions, $3N$ dimensions in total) is 100% for $su(2)$, 74% for $su(3)$, 63% for $so(5)$, 67% for $su(4)$, and 81% for $E_8$ (99.8% for the second mode $-2.0145$). Crystals made only of Lie brackets, which carry no unit element, are **most strongly unstable toward acquiring a unit element**.
3. **Sign conventions of the $\kappa$ coupling, and no coexistence window in the $E_8$ block closures [established]**: with the two-action coupling $T' = \mathrm{Norm}((1-\kappa)T + \kappa\,\mathrm{Tri}(T)/\|\mathrm{Tri}(T)\|)$ (convention A, no sign alignment), multipliers around a crystal with $\lambda_0 < 0$ become $\mu_\kappa = (1-\kappa-\kappa\mu)/(1-2\kappa)$; modes with $\mu > 1$ are stabilized for $0 < \kappa < 2/(3+\mu)$, while modes with $\mu < 1$ are destabilized. With sign alignment (convention B), $\mu_\kappa = 1 - \kappa + \kappa\mu$ and no inversion occurs. For the $O_8$ crystal of Part VIII, $\cos(O_8, \mathrm{Tri}(O_8)) = +3/4 > 0$, so the two conventions coincide. In the block closures of the three regular products of $E_8$, the tangent space contains $14/15$ and $0$ besides $7/5$, so the $E_8$ crystal is unstable for every $\kappa$ in both conventions. Where it goes depends on the convention. Convention B gives winner-take-all to a single factor. Convention A with the true sign ($\lambda_0 < 0$) reaches, for $\kappa \le 0.25$ ($\kappa \le 0.40$ for $SU(5)\times SU(5)$), **an exact crystal with positive eigenvalue ($\lambda > 0$) made of the smaller factor and the block in which that factor acts on the coset** (residual $10^{-18}$); for $0.40 \le \kappa \le 0.55$ it does not converge, and for $\kappa \ge 0.70$ it is winner-take-all. Coupling to a background $E_8$ crystal (convention C) also yields only bistability, keeping one factor or the other depending on the initial sign. In no convention do two simple factors survive simultaneously.
4. **The $G_2$ 3-form $\varphi$ is a crystal with $\lambda = +1/14$, and convention-A $\kappa$ pulls a Lie-algebra crystal into $\varphi$ [established]**: $\varphi$ satisfies $\mathrm{Tri}(\varphi) = +\varphi/14$ (after normalization, residual 0), opposite in sign to all Lie-algebra crystals ($\lambda < 0$). Its tangent multipliers on $\Lambda^3(\mathbb{R}^7) = \mathbf{1}\oplus\mathbf{7}\oplus\mathbf{27}$ are $0,\ +1\,(\times 7),\ -5/3\,(\times 27)$, so it is stable under convention-A $\kappa$ for $\kappa < 3/4$. Running convention A in $\Lambda^3(\mathbb{R}^8)$ from near $su(3)$, the endpoint for $\kappa \le 0.55$ has $\lambda = +1/14$ and a flat Gram matrix of rank 7 (a rotated $\varphi$); for $\kappa \ge 0.80$ it is $su(2)$ ($\lambda = -1/6$).
5. **$\varphi$ is also unstable in the unit-element directions, and the octonion table lies beyond [established (within the $G_2$-invariant subspace) + hypothesis]**: the largest full-space multipliers of $\varphi$, $-2.621820\,(\times 7)$ and $+2.288487\,(\times 7)$, are both 100% unit-element. Adding to $\varphi$ embedded in 8 dimensions a small part of the octonion table containing the real unit $e_0$ and iterating pure $\mathrm{Tri}$, the state reaches the vicinity of the octonion period-2 orbit (distance about $10^{-3}$) in 10–20 steps and then keeps approaching slowly ($2.35\times10^{-3}$, $9.2\times10^{-4}$, $3.5\times10^{-3}$ at 3200 steps). The share of $e_0$-containing components is 0.344, matching the octonion-table value $22/64$. This suggests a single path "Lie-algebra crystal $\to$ ($\kappa$) $\to$ $G_2$ 3-form $\to$ (unit-element instability) $\to$ octonion table", which is a [hypothesis awaiting verification].

---

## 1. Introduction

Rapid Report A [A] showed that around the structure-constant crystal $\mathrm{Tri}(f) = -\frac{h^\vee}{2} f$ of any simple Lie algebra $\mathfrak{g}$, the linear stability of symmetric rank-2 deformations $S \in R \subset \mathrm{Sym}^2(\mathfrak{g})$ is determined by
$$\mu(R) = 3 - \frac{C_2(R)}{h^\vee(\mathfrak{g})} \tag{2}$$
For $E_8$, $\mathrm{Sym}^2(\mathbf{248}) = \mathbf{1}\oplus\mathbf{3875}\oplus\mathbf{27000}$ gives $\mu = 3,\ 7/5,\ 14/15$. Rapid Report C [C] showed that $\mathrm{Tri}$ preserves the totally antisymmetric space $\Lambda^3(\mathfrak{g})$, that within it the values (2) coincide with the full spectrum, and that the full tensor space has even stronger unstable modes ($su(2)$: 3.70, $su(3)$: 3.12).

Three questions remained:

- (i) For an algebra as large as $E_8$, is the maximum multiplier over all of $\Lambda^3$ really $7/5$?
- (ii) What is the strongest unstable direction in the full tensor space?
- (iii) Pure $\mathrm{Tri}$ produces winner-take-all among simple factors (Rapid Report C). Does the two-action coupling $\kappa$ stop this and let several factors coexist?

This report answers these three questions and reports the role of the $G_2$ 3-form $\varphi$ that appeared along the way.

---

## 2. Tangent spectra of the $E_8$ crystal ($\Lambda^3$ and the full tensor space) [established]

### 2.1 Method

The three terms of the directional derivative $D\mathrm{Tri}_U[\delta] = \mathrm{Tri}(\delta,U,U) + \mathrm{Tri}(U,\delta,U) + \mathrm{Tri}(U,U,\delta)$ at the crystal $U$ were computed by one product each with sparse matrices $W_1, W_2, W_3$ (3,655,104 nonzeros each) built in advance from products of $U$. The eigenvalues of largest modulus of the tangent Jacobian $M = P\,D\mathrm{Tri}_U\,P/\lambda$ ($P$ the projector onto the orthogonal complement of $U$) were computed by ARPACK; the restriction to $\Lambda^3$ is $SMS$ with the total antisymmetrizer $S$. The starting vector was also deterministic. We first checked agreement with a dense direct computation for $su(3)$ (full space 3.118846, $\Lambda^3$ 2.0) and then computed $E_8$.

### 2.2 Results

| Space | Dimension | Top-8 multipliers | antisym / sym / mixed |
| :--- | :---: | :--- | :---: |
| $\Lambda^3(\mathfrak{e}_8)$ | about 2.51 M | $+1.400000$ (all 8) | 1.000 / 0 / 0 |
| $\mathbb{R}^{248^3}$ | 15,252,992 | $+2.120867$ (4), $-2.014540$ (4) | 0 / 0.285 / 0.715, 0 / 0.668 / 0.332 |

- Within $\Lambda^3$, no multiplier exceeds $7/5$, even including non-metric antisymmetric directions. The value $7/5$ of the $E_8$ product splitting in Rapid Report A is the maximum over all of $\Lambda^3$.
- In the full tensor space there is an instability of $2.120867$ in a direction with no antisymmetric component. That instability outside $\Lambda^3$ persists for $E_8$ is of the same type as the $su(2), su(3)$ results of Rapid Report C.
- Computing time: 97 s for $\Lambda^3$ and 172 s for the full space (about 6.3 GB of memory). Since ARPACK computes only the top 8, the multiplicity of $2.120867$ itself is not determined (the smaller algebras of §3 suggest $\dim\mathfrak{g} = 248$).

---

## 3. Identity of the strongest unstable direction: unit-element type $v_a\delta_{bc}$ [established]

We measured, by projection of each eigenspace, how much of the top full-space direction lies in the unit-element directions
$$(v\otimes\delta)_{abc} = v_a\delta_{bc},\quad \delta_{ab}v_c,\quad \delta_{ac}v_b \qquad (v\in\mathbb{R}^N) \tag{3}$$
(three leg positions, $3N$ dimensions in total). For $su(2)$–$su(4)$ the full spectra were computed with dense matrices.

| Algebra | Full dim | Largest multiplier (mult.) | Unit-element share | Second (mult.) | Unit-element share |
| :--- | :---: | :---: | :---: | :---: | :---: |
| $su(2)$ | 27 | $+3.701562$ ($\times 3$) | 1.000 | $-2.701562$ ($\times 3$) | 1.000 |
| $su(3)$ | 512 | $+3.118846$ ($\times 8$) | 0.742 | $-2.358496$ ($\times 8$) | 0.971 |
| $so(5)$ | 1000 | $+3.111141$ ($\times 10$) | 0.625 | $-2.327081$ ($\times 10$) | 0.937 |
| $su(4)$ | 3375 | $+2.833155$ ($\times 15$) | 0.671 | $-2.217073$ ($\times 15$) | 0.973 |
| $E_8$ | 15,252,992 | $+2.120867$ | 0.813 | $-2.014540$ | 0.998 |

![Figure 1: Share of the two full-space modes of largest modulus in the unit-element directions $v_a\delta_{bc}$. Numbers above bars are the multipliers $\mu$. For Lie-algebra crystals and for the $G_2$ 3-form $\varphi$ alike, the strongest instability is concentrated in the directions that add a unit element.](results/fig_rapidD_unit_element_share_en.png)

- In all four cases computed, the multiplicity of the largest multiplier is exactly $\dim\mathfrak{g}$ (one direction per $v \in \mathfrak{g}$).
- The unit-element share is 60–100%; the remainder is a correction coupled to the crystal itself. For $su(2)$ the mode is purely unit-element.
- **Reading**: a Lie-algebra crystal $f_{abc}$ consists only of Lie brackets and has no component corresponding to a unit element (the $\delta_{bc}$ type with two equal indices). The strongest unstable direction in the full tensor space is exactly the one that adds this unit element. Since the quaternion and octonion tables (the Hurwitz crystals of Rapid Report 1 [S1]) carry the real unit $e_0$, this instability is a candidate bridge between Lie-algebra crystals and Hurwitz crystals (§6 gives a concrete example via the $G_2$ 3-form).

---

## 4. Sign conventions of the $\kappa$ coupling, and coexistence in the $E_8$ block closures [established]

### 4.1 Two conventions

Since Part VIII [P8], the two-action coupling has been written in two ways that treat the sign differently:

- **Convention A (no sign alignment, Part VIII)**: $T' = \mathrm{Norm}\big((1-\kappa)T + \kappa\,\mathrm{Tri}(T)/\|\mathrm{Tri}(T)\|\big)$
- **Convention B (sign alignment, Part X [P10], Part XI(b))**: $T' = \mathrm{Norm}\big((1-\kappa)T + \kappa\,\mathrm{sgn}\langle T,\mathrm{Tri}(T)\rangle\,\mathrm{Tri}(T)/\|\mathrm{Tri}(T)\|\big)$

Around a crystal $U$ with eigenvalue $\lambda$, with $\mu$ the tangent multiplier of pure $\mathrm{Tri}$,

$$\lambda > 0:\ \ \mu_\kappa = 1 - \kappa + \kappa\mu \quad(\text{A and B}), \qquad \lambda < 0:\ \ \mu_\kappa^{(A)} = \frac{1 - \kappa - \kappa\mu}{1 - 2\kappa},\quad \mu_\kappa^{(B)} = 1 - \kappa + \kappa\mu \tag{4}$$

In convention A with $\lambda < 0$, $\mathrm{Tri}(U)/\|\mathrm{Tri}(U)\| = -U$, so modes with $\mu > 1$ are stabilized for $0 < \kappa < 2/(3+\mu)$ and modes with $\mu < 1$ are conversely destabilized for $0 < \kappa < 1/2$ (stability and instability are exchanged).

- **The $O_8$ crystal of Part VIII**: $O_8$ is a period-2 crystal with $\cos(O_8, \mathrm{Tri}(O_8)) = +0.75 > 0$, so conventions A and B coincide exactly (over 200 iterations the two conventions give identical numbers; for $\kappa = 0.2, 0.5, 0.7$ a fixed point with one-step change below $10^{-34}$, for $\kappa = 0.9$ no convergence). The results of Part VIII are unaffected by the choice of convention.
- **Lie-algebra crystals ($\lambda < 0$)**: conventions A and B give opposite stability. Below we compare them explicitly.

### 4.2 $\kappa$ sweep in the $E_8$ block closures

In the block-closure subspaces (cubic closure residual $10^{-14}$) of the three regular products $E_7\times SU(2)$, $E_6\times SU(3)$, $SU(5)\times SU(5)$ of $E_8$, a perturbation $\pm 10^{-2}$ along the $\mathbf{3875}$ was added to the $E_8$ crystal and iterated for 600 steps.

Computing the tangent multipliers within the closure directly,

| Product | Multipliers within the closure |
| :--- | :--- |
| $E_7\times SU(2)$ | $7/5,\ 14/15,\ 0$ |
| $E_6\times SU(3)$ | $7/5,\ 14/15,\ 0,\ 0$ |
| $SU(5)\times SU(5)$ | $7/5,\ 14/15\,(\times 2),\ 0\,(\times 4)$ |

(excluding the direction of the crystal itself); besides the $\mathbf{3875}$ ($7/5$) the closure contains modes of the $\mathbf{27000}$ ($14/15$) and $0$. From (4):

- **Convention B**: the $7/5$ mode has $\mu_\kappa = 1 + (2/5)\kappa > 1$, unstable for every $\kappa > 0$.
- **Convention A**: the $7/5$ mode is stabilized for $\kappa < 5/11$, but the $14/15$ mode has $\mu_\kappa = 1 + \frac{\kappa/15}{1-2\kappa} > 1$ and the $0$ mode $\mu_\kappa = \frac{1-\kappa}{1-2\kappa} > 1$, destabilized for $0 < \kappa < 1/2$. For $\kappa > 1/2$ the $7/5$ mode is unstable again (e.g. $\mu_\kappa = 1.7$ at $\kappa = 0.7$).

Hence **in both conventions the $E_8$ crystal is unstable within the closure for every $\kappa$** (scanning $\kappa$ in steps of 0.01, no $\kappa$ makes all modes satisfy $|\mu_\kappa| < 1$ in any of the three cases). The prediction "stable for $\kappa < 5/11$ under convention A", based only on the $7/5$ mode, overlooked the inversion of the $14/15$ and $0$ modes.

**Note on the sign**: in the Part XIII program, the closure coefficients are expressed with the sign $\mathrm{Tri}(w_{E_8}) = +15\,w_{E_8}$ (the actual $E_8$ crystal has $\lambda_0 = -15 < 0$). Consequently, within the closure numerics conventions A and B were the same computation, and the two conventions' rows in the results table were identical. Since convention A depends on the sign, we reran it with the true sign (replacing the closure $\mathrm{Tri}$ by $-\mathrm{Tri}$).

**Nonlinear endpoints** ($\pm 10^{-2}$ along the $\mathbf{3875}$, 3000 steps):

| Convention | $\kappa$ | Endpoint |
| :--- | :---: | :--- |
| B (= convention A within the Part XIII closure) | 0.10–1.00 | $+v$: larger factor ($E_7, E_6, SU(5)$), $-v$: smaller factor ($SU(2), SU(3), SU(5)$); 100% winner-take-all to a pure crystal |
| A (true sign) | 0.10, 0.25 (up to 0.40 for $SU(5)^2$) | exact crystal with positive eigenvalue (residual $10^{-18}$); same from $\pm v$ |
| A (true sign) | 0.40–0.55 | no convergence, oscillation (one-step change 0.6–1.2) |
| A (true sign) | 0.70, 0.90 | winner-take-all to a single factor (period 2 with sign flip each step since $\kappa > 1/2$) |

The endpoint crystals under convention A at small $\kappa$ are

| Product | Block composition (norm share) | $\lambda$ (normalized) |
| :--- | :--- | :---: |
| $E_7\times SU(2)$ | $SU(2)$ structure constants 0.094, $(SU(2), \text{coset}, \text{coset})$ 0.906 | $+0.0084$ |
| $E_6\times SU(3)$ | $SU(3)$ structure constants 0.105, $(SU(3), \text{coset}, \text{coset})$ 0.895 | $+0.0039$ |
| $SU(5)\times SU(5)$ | one $SU(5)$ 0.141, $(SU(5), \text{coset}, \text{coset})$ 0.859 | $+0.0031$ |

All of them are **crystals with positive eigenvalue made only of the structure constants of the smaller factor and the part in which that factor acts on the coset (its representation matrices)**; the larger factor has disappeared. This is the same pattern as in §5, where $su(3)$ moves under convention A to the positive-eigenvalue $G_2$ 3-form (from a $\lambda < 0$ Lie-algebra crystal to a $\lambda > 0$ crystal). The algebraic identity of these crystals (whether they are known invariant forms like the $G_2$ 3-form) has not been determined.

### 4.3 Coupling to a background crystal (convention C)

With a fixed background $E_8$ crystal $U_{E_8}$ mixed in, $T' = \mathrm{Norm}\big((1-\alpha)\,\mathrm{sgn}\cdot\mathrm{Tri}(T)/\|\mathrm{Tri}(T)\| + \alpha U_{E_8}\big)$,

| $\alpha$ | from $+v$ (factor 0 / factor 1 / rest) | from $-v$ |
| :---: | :---: | :---: |
| 0.05 | 0.998 / 0.000 / 0.002 | 0.001 / 0.997 / 0.002 |
| 0.25 | 0.927 / 0.000 / 0.073 | 0.032 / 0.901 / 0.067 |
| 0.35, 0.50 | 0.322 / 0.001 / 0.677 | 0.322 / 0.001 / 0.677 |

(the $E_7\times SU(2)$ case; the other two are of the same type). For $\alpha \le 0.25$ the iteration converges to a fixed point, but it is a **bistability keeping one factor or the other** depending on the sign of the initial perturbation, not a state in which both factors survive. For $\alpha \ge 0.35$ it returns to the $E_8$ crystal itself ($E_7$ block share $0.322 = 133\cdot18/(248\cdot30)$).

**Conclusion [established (within the block closures)]**: in none of conventions A, B, C did a coexistence window with two simple factors surviving simultaneously open within the $E_8$ block closures. Under convention A, a $\lambda > 0$ crystal consisting of "one factor plus its representation" appears instead of single-factor winner-take-all, but this too is not coexistence of two factors. Coexistence of several gauge factors requires a mechanism other than the mixings tried here.

---

## 5. Endpoints of $\kappa$ in $\Lambda^3(\mathbb{R}^8)$ starting from $su(3)$ [established]

A small deterministic perturbation ($10^{-3}$) was added to the $su(3)$ crystal ($N = 8$), and the maps of conventions A and B were run within $\Lambda^3(\mathbb{R}^8)$ (56 dimensions).

| Convention | $\kappa$ | $\lambda$ at endpoint | Gram matrix $\sum_{cd} T_{acd}T_{bcd}$ | Identification |
| :--- | :---: | :---: | :--- | :--- |
| A | 0.10–0.55 | $+0.071429 = +1/14$ | rank 7, flat | rotated $G_2$ 3-form $\varphi$ |
| A | 0.80, 1.00 | $-1/6$ | rank 3, flat | $su(2)$ subalgebra (period 2 with sign flip each step) |
| B | 0.10–1.00 | $-1/6$ | rank 3, flat | $su(2)$ subalgebra |

- Under convention B, as in Rapid Report C, $su(2)$ is the only endpoint.
- Under convention A, the $\Lambda^3$ multiplier $\mu = 1/3\,(\times 27)$ of $su(3)$ is inverted by (4) to $\mu_\kappa = (1-4\kappa/3)/(1-2\kappa) > 1$ and becomes unstable; the system leaves $su(3)$ and reaches **the crystal $\varphi$ with the opposite eigenvalue sign ($\lambda > 0$)**. Since $\varphi$ is stable within $\Lambda^3$ up to $\kappa < 3/4$ (§6), the switch from $\varphi$ at $\kappa \le 0.55$ to $su(2)$ at $\kappa \ge 0.80$ is consistent with this threshold.
- Running convention A in the full tensor space (512 dimensions) leads to states with no antisymmetric component, whose $\lambda_{\mathrm{Tri}}$ differs with $\kappa$ ($0.93$–$0.76$). These are fixed points of the $\kappa$ map, not crystals of $\mathrm{Tri}$; their identity is undetermined.

---

## 6. Properties of the $G_2$ 3-form $\varphi$ as a crystal [established ((d) within the $G_2$-invariant subspace)]

Consider $\varphi_{abc} = O_{a+1,b+1,c+1}$ ($a,b,c = 0,\dots,6$; the imaginary part of products of imaginary units in the octonion table). $\|\varphi\|^2 = 42$, with 42 nonzero entries (7 associative triples × 6 orderings), totally antisymmetric.

**(a) Crystal**: for the normalized $U = \varphi/\|\varphi\|$, $\mathrm{Tri}(U) = \lambda U$ with $\lambda = +1/14$ (residual 0). Since all Lie-algebra crystals have $\lambda < 0$ ($\mathrm{Tri}(f) = -\frac{h^\vee}{2}f$), **the crystals in $\Lambda^3$ split by the sign of the eigenvalue into a Lie-algebra type ($\lambda<0$) and a $G_2$ 3-form type ($\lambda>0$)**.

**(b) Tangent spectra**

- $\Lambda^3(\mathbb{R}^7) = \mathbf{1}\oplus\mathbf{7}\oplus\mathbf{27}$ (irreducible decomposition under $G_2$): $\mu = 0\,(\times 1$, scale direction$)$, $+1\,(\times 7$, neutral directions from $SO(7)/G_2$ rotations$)$, $-5/3\,(\times 27)$.
- Full tensor space $\mathbb{R}^{7^3}$ (343 dimensions): the largest moduli are $-2.621820\,(\times 7)$ and $+2.288487\,(\times 7)$, **both 100% in the unit-element directions**. Next come modulus $5/3$, $+5/3\,(\times 14)$ and $-5/3\,(\times 27)$, neither containing unit-element directions.

**(c) Stability under the $\kappa$ coupling**: since $\lambda > 0$, $\mu_\kappa = 1 - \kappa + \kappa\mu$ of (4) holds in both conventions.

| Direction | $\mu$ | Stable range |
| :--- | :---: | :--- |
| $\mathbf{27}$ in $\Lambda^3$ | $-5/3$ | $0 < \kappa < 3/4$ |
| full space (unit-element) | $-2.621820$ | $0 < \kappa < 0.5522$ |
| full space (unit-element) | $+2.288487$ | none (unstable for every $\kappa > 0$) |

Restricted to $\Lambda^3$, $\varphi$ is stable for $\kappa < 3/4$, but in the full tensor space the unit-element direction $+2.288487$ remains unstable for every $\kappa$.

**(d) Where the unit-element instability leads (nonlinear)**: to $\varphi_8$ embedded in 8 dimensions ($\varphi_8[1{:},1{:},1{:}] = \varphi$) we added $\varepsilon$ times the rest of the octonion table $O$ after removing $\varphi_8$ (the 22 entries containing the real unit $e_0$), and iterated pure $\mathrm{Tri}$ (1).

| $\varepsilon$ | 5 | 10 | 20 | 100 | 400 | 3200 steps |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $10^{-3}$ | $0.56$ | $0.11$ | $3.1\times10^{-3}$ | $3.1\times10^{-3}$ | $3.0\times10^{-3}$ | $2.35\times10^{-3}$ |
| $0.1$ | $2.3\times10^{-2}$ | $9.6\times10^{-4}$ | $9.5\times10^{-4}$ | $9.5\times10^{-4}$ | $9.5\times10^{-4}$ | $9.2\times10^{-4}$ |
| $0.5$ | $2.1\times10^{-2}$ | $2.0\times10^{-2}$ | $1.9\times10^{-2}$ | $1.4\times10^{-2}$ | $9.1\times10^{-3}$ | $3.5\times10^{-3}$ |

(projective distance $\sqrt{1 - \langle\hat T,\hat O\rangle^2}$ to the octonion period-2 orbit $\{O, \mathrm{Tri}(O)\}$)

![Figure 2: Distance to the octonion period-2 orbit when $\varepsilon$ times the $e_0$-containing part is added to $\varphi$ and pure $\mathrm{Tri}$ is iterated (log–log). The state reaches the vicinity of the table in 10–20 steps and then keeps approaching slowly (flow within the $G_2$-invariant subspace).](results/fig_rapidD_phi_to_octonion_en.png)

- For every $\varepsilon$, the state leaves $\varphi$ (distance to $\varphi$ 0.58–0.59), reaches the immediate vicinity of the octonion table in 10–20 steps, and then keeps approaching slowly.
- The share of $e_0$-containing components at 400 steps is 0.340–0.345, matching the octonion-table value $22/64 = 0.3438$.
- **Scope**: $\varphi_8$ and the $e_0$-containing part are both $G_2$-invariant and $\mathrm{Tri}$ is $O(N)$-covariant, so this flow stays within the $G_2$-invariant subspace (5 dimensions). Whether the octonion table is attracting in the full tensor space cannot be concluded from this computation.

---

## 7. Discussion

1. **The conclusion within $\Lambda^3$ is closed [established]**: including $E_8$, the largest multiplier within $\Lambda^3$ is given by the Schur–Casimir values (2) ($7/5$ for $E_8$), and the product-splitting map of Rapid Report A becomes a conclusion for all of $\Lambda^3$.
2. **Outside $\Lambda^3$ lies the unit-element direction [established]**: the strongest full-space instability, for Lie-algebra crystals and for the $G_2$ 3-form alike, is concentrated in the unit-element directions $v_a\delta_{bc}$. For $\mathrm{Tri}$, "having no unit element" is the largest source of instability.
3. **A single path from Lie algebras to the octonions [hypothesis awaiting verification]**: putting §4–§6 together,
$$\begin{aligned}&\text{Lie-algebra crystal}\ (\lambda<0,\ \text{no unit}) \xrightarrow{\ \kappa\ (\text{convention A})\ } G_2\ \text{3-form}\ \varphi\ (\lambda>0)\\ &\qquad \xrightarrow{\ \text{unit-element instability}\ } \text{octonion table (Hurwitz crystal)}\end{aligned}$$
In the $E_8$ closures of §4.2 too, convention A moves the $\lambda<0$ Lie-algebra crystal to a $\lambda>0$ crystal of "smaller factor plus its representation", so the first step may not be limited to $su(3)$. This is a path back from the Lie-algebra side to the octonion table that $\mathrm{Tri}$ selected at the start of the series (Rapid Report 1 [S1]). Each step, however, has been checked only under conditions: the first with the convention-A map restricted to $\Lambda^3(\mathbb{R}^8)$, the second with pure $\mathrm{Tri}$ within the $G_2$-invariant subspace. Whether it happens continuously in the full tensor space has not been verified.
4. **Coexistence of several gauge factors [open]**: in none of conventions A, B, C did two simple factors survive simultaneously in the $E_8$ block closures. The conclusion of Rapid Report C, "pure $\mathrm{Tri}$ alone does not produce coexistence", is unchanged by the $\kappa$ mixings and background coupling tried here.

---

## 8. Open problems

1. **Multiplicity and representation of the $E_8$ full-space maximum $2.120867$**: confirm the multiplicity $\dim\mathfrak{g} = 248$ expected from the smaller algebras and identify the 19% remainder beyond the unit-element share.
2. **Stability of the octonion table in the full tensor space**: §6(d) is a result within the $G_2$-invariant subspace. Compute the full-space multipliers of the $O_8$ period-2 orbit and check whether the path of §7.3 happens continuously in the full tensor space.
3. **Identity of the convention-A endpoints**: algebraic identification of the $\lambda>0$ crystals of "smaller factor plus its representation" of §4.2 (are they known invariant forms?) and of the $\kappa$-map fixed points without antisymmetric component found in the full space in §5.
4. **Mechanism for coexistence**: since simple $\kappa$ mixing and background coupling do not give coexistence, try other mechanisms in the same closures, such as the local fiber normalizations of Parts IX–XI (`SITE`/`SECTOR-LOCK`).

---

## 9. Reproduction and published files

- $\Lambda^3$ and full-space spectra of $E_8$ (ARPACK): `cmp_ops_e8_fullspace_spectrum_v0.py` → `results/cmp_ops_e8_fullspace_spectrum_v0.txt`
- Unit-element shares: `cmp_ops_unit_element_share_v0.py` → `results/cmp_ops_unit_element_share_v0.txt`
- $\kappa$ conventions, $E_8$ block closures and $su(3)$ $\kappa$ sweeps: `tri_loop_part13_kappa_coexistence_window_v0.py` → `results/tri_loop_part13_kappa_coexistence_window_v0.txt`
- $G_2$ 3-form crystal, spectra, nonlinear endpoint, and identification of the §5 endpoints: `cmp_ops_g2_phi_spectrum_v0.py` → `results/cmp_ops_g2_phi_spectrum_v0.txt`
- Closure multipliers of §4.2 ($7/5, 14/15, 0$), stability check over all $\kappa$, and true-sign convention-A nonlinear endpoints: `cmp_ops_e8_closure_tangent_v0.py` → `results/cmp_ops_e8_closure_tangent_v0.txt` (closure built with `build_e8_block_closure` of `tri_loop_part13_kappa_coexistence_window_v0.py`)
- Figures 1 and 2: `plot_rapidD_figures_v0.py` → `results/fig_rapidD_unit_element_share_{ja,en}.png`, `results/fig_rapidD_phi_to_octonion_{ja,en}.png`

All deterministic, no random numbers. Dependencies: `numpy`, `scipy` (ARPACK), and in the same folder `cmp_ops_common_v0.py`, `bm_product_algebra_tables_v0.py`, `tri_loop_part11_e8_crystal_and_lock_v0.py`, `tri_loop_part12_e8_nonlinear_competition_v0.py`. The $E_8$ full-space computation needs about 6.3 GB of memory.

---

## References

### A. Self-citations
- **[S1]** N. Kihara, *Spontaneous Selection of Quaternionic and Octonionic Crystals, Cascade Melting, and Bimodal View-Angle Splitting under the Triangle-Loop Product on Cubic Arrays (Rapid Communication)*, Zenodo (2026-11-28), Concept DOI: `10.5281/zenodo.24614040` / Version DOI: `10.5281/zenodo.24614041`.
- **[P8]** N. Kihara, *Pure $SU(3)_C$ Multi-Shell Color Confinement, Two-Action Coupling $\kappa$ Phase Diagram, and Local-Fiber-Lock q-qbar Attraction-Repulsion Reversal in the 3D Triangle-Loop Product (Part VIII)*, Zenodo (2026-11-29), Concept DOI: `10.5281/zenodo.24638935` / Version DOI: `10.5281/zenodo.24638936`.
- **[P10]** N. Kihara, *Spontaneous Complex CP Violation, PMNS/CKM Two-Phase Split, Estimate of the Second Coupling Constant $\kappa_2$, and the Need for a Third Locking Mechanism in 3-Generation $J_3(\mathbb{O})$ Triangle-Loop Dynamics (Part X)*, Zenodo (2026-11-29), Concept DOI: `10.5281/zenodo.24640131` / Version DOI: `10.5281/zenodo.24640132`.
- **[S]** N. Kihara, *Synthesis of Unified Structures in the 3D Cubic Triangle-Loop Product and Self-Review Audit of 18 Prior Papers (Second Synthesis Paper)*, Zenodo (2026-11-30), Concept DOI: `10.5281/zenodo.24667653` / Version DOI: `10.5281/zenodo.24667654`.
- **[A]** N. Kihara, *Schur–Casimir Stability Theorem and Product Splitting of $E_8$ in the 3D Cubic Triangle-Loop Product (Rapid Report A)*, Zenodo (2026-11-30), Concept DOI: `10.5281/zenodo.24672927` / Version DOI: `10.5281/zenodo.24672928`.
- **[B]** N. Kihara, *The Triangle-Loop Product versus Other Cubic Self-Contractions: Tetrahedral Tensor Model, Melonic Type, and 216 Triangle-Loop Variants (Rapid Report B)*, Zenodo (2026-11-30), Concept DOI: `10.5281/zenodo.24672929` / Version DOI: `10.5281/zenodo.24672930`.
- **[C]** N. Kihara, *Tri-Only Instability Band Across All Six GUT Cascade Steps, Block-Closure Nonlinear Winner-Take-All, and Angle-Tripling Map Outside $\Lambda^3$ in the 3D Triangle-Loop Product (Rapid Report C)*, Zenodo (2026-11-30), Concept DOI: `10.5281/zenodo.24675249` / Version DOI: `10.5281/zenodo.24675250`.

### B. External references
- **[E1]** J. C. Baez, *The Octonions*, Bull. Amer. Math. Soc. **39**, 145–205 (2002).
- **[E2]** R. L. Bryant, *Some remarks on $G_2$-structures*, Proceedings of Gökova Geometry-Topology Conference 2005, 75–109 (2006).
- **[E3]** R. Harvey and H. B. Lawson, *Calibrated geometries*, Acta Math. **148**, 47–157 (1982).
- **[E4]** R. Slansky, *Group theory for unified model building*, Phys. Rep. **79**, 1–128 (1981).
- **[E5]** R. B. Lehoucq, D. C. Sorensen and C. Yang, *ARPACK Users' Guide: Solution of Large-Scale Eigenvalue Problems with Implicitly Restarted Arnoldi Methods*, SIAM (1998).
