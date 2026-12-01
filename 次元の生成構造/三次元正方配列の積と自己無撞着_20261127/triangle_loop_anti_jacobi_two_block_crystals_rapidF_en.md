# Universal Theorem for Anti-Jacobi Two-Block Positive-Eigenvalue Crystals: Unification of the $G_2$ 3-Form and the $\lambda > 0$ Crystals of $E_8$ Decompositions, and the Fibonacci Classification of Flat Gram Matrices (Rapid Report F)
## ― Description by a Single Cubic Equation for Any Simple Lie Algebra $\mathfrak{h}$ and Representation $V$, and Classification of One-Leg-Flat (Perfect-Tensor-Type) Crystals ―

**Author:** Noriaki Kihara (WF System Co., Ltd.)
**ORCID:** 0009-0004-6753-4020
**Date:** December 1, 2026
**Version DOI:** 10.5281/zenodo.24704980
**Concept DOI:** 10.5281/zenodo.24704979
**Scope & Role:** Sixth rapid report, following the second synthesis paper [S] and Rapid Reports A [A] (Schur–Casimir stability theorem), B [B] (comparison with other operations), C [C] (grand-unification cascade), D [D] ($E_8$ full-space spectrum, unit-element direction, $\kappa$ sign conventions, emergence of the $G_2$ 3-form) and E [E] (power-law convergence $\varphi \to$ octonion table and the $GL(N)\times O(N)$ symmetry). It identifies the algebraic nature of the "exact crystals with positive eigenvalue $\lambda > 0$ that appeared under the convention-A $\kappa$ coupling in the three regular product decompositions of $E_8$", left unidentified in Rapid Report D §4.2.

---

## Abstract

Rapid Report D [D] reported that, for the triangle-loop product of real third-order tensors
$$\mathrm{Tri}(T)_{ijk} = \sum_{p,q,r} T_{ipq} T_{qjr} T_{rpk}, \qquad T(\tau+1) = \frac{\mathrm{Tri}(T(\tau))}{\|\mathrm{Tri}(T(\tau))\|_F}, \tag{1}$$
applying the two-action coupling without sign alignment (convention A) to the block closures of the three regular product decompositions of $E_8$ ($E_7\times SU(2),\ E_6\times SU(3),\ SU(5)\times SU(5)$) yields, at small $\kappa$, exact crystals with positive eigenvalue ($\lambda > 0$; residual $\sim 10^{-18}$) consisting only of "the structure constants of the smaller factor $\mathfrak{h}$ and the representation block by which that factor acts on the coset $V$". In this report we unify these crystals and the $G_2$ 3-form $\varphi$ ($\lambda = +1/14$) by deterministic computation and a representation-theoretic proof (no random numbers).

1. **Universal theorem for the anti-Jacobi two-block Tri equation [established]**: for any compact simple Lie algebra $\mathfrak{h}$ (dimension $d_h$, dual Coxeter number $h^\vee$) and a real irreducible representation (or isotypic direct sum) $V$ (dimension $d_v$, Dynkin index $I_V = -\mathrm{Tr}_V(T_a^2)$, quadratic Casimir $C_2(V) = d_h I_V / d_v$), applying $\mathrm{Tri}$ to the totally antisymmetric 3-form $T(x,y) = x\,f_{\mathfrak{h}^3} + y\,T_{\mathfrak{h}\wedge V\wedge V} \in \Lambda^3(\mathfrak{h}\oplus V)$ gives exactly the two-block coefficients
   $$P_0(x, y) = -\frac{h^\vee}{2} x^3 - \frac{I_V}{2} y^3, \qquad P_1(x, y) = -\frac{h^\vee}{2} x y^2 + \left(\frac{h^\vee}{2} - C_2(V)\right) y^3. \tag{2}$$
   The eigenvalue equation for the ratio $r = x/y$,
   $$\frac{h^\vee}{2} r^3 - \frac{h^\vee}{2} r^2 + \left(\frac{h^\vee}{2} - C_2(V)\right) r + \frac{I_V}{2} = 0, \tag{3}$$
   always has a negative real root $r < 0$ for any $I_V > 0$ (an anti-Jacobi solution in which the relative sign of the structure constants and the representation matrices is flipped). For a real root to give a positive eigenvalue $\lambda > 0$, however, $r < r_0 := 1 - 2C_2(V)/h^\vee$ is required (when there is a single real root, $h^\vee r_0^3 + I_V > 0$ is necessary and sufficient). The $G_2$ 3-form and the three $E_8$ decompositions all satisfy this condition, while for representations with large $C_2(V)$, such as $su(2)$ spin $3/2$ and $5/2$, $\lambda < 0$ even though $r < 0$.
2. **The $G_2$ 3-form $\varphi$ and all three $E_8$ decompositions agree with the single equation (3) to 8 digits [established]**:
   - **$G_2$ 3-form $\varphi$**: $(\mathfrak{su}(2),\, 1\cdot\mathbb{R}^4)$, $r = -1/2$, $\lambda = +1/14$ (residual `0`)
   - **$E_7\times SU(2)$ crystal**: $(\mathfrak{su}(2),\, 28\cdot\mathbb{R}^4)$, $r = -2.08886289$, $\lambda = +0.00840773$ (residual `5.31e-18`)
   - **$E_6\times SU(3)$ crystal**: $(\mathfrak{su}(3),\, 27\cdot(\mathbf{3}\oplus\bar{\mathbf{3}}))$, $r = -1.77954987$, $\lambda = +0.00391710$ (residual `2.66e-19`)
   - **$SU(5)\times SU(5)$ crystal**: $(\mathfrak{su}(5),\, 10\cdot(\mathbf{5}\oplus\bar{\mathbf{5}}))$, $r = -0.99201296$, $\lambda = +0.00307846$ (residual `4.69e-19`). Under convention-A iteration, the $\mathbf{10}+\overline{\mathbf{10}}$ part of the 200-dimensional coset (theoretical value on its own $\lambda = +0.00160571$) vanishes, and only the fundamental $\mathbf{5}+\bar{\mathbf{5}}$ part (100 dimensions, 124 in total) remains.
   This proves that the same anti-Jacobi crystallization as "$su(3) \to$ $G_2$ 3-form $\varphi$" found in Rapid Report D occurs in all three $E_8$ decompositions.
3. **Exact condition for flat Gram matrices (one-leg perfect-tensor type) and Fibonacci classification [established]**: the Gram matrix $G_{ab} = \sum_{cd} U_{acd} U_{bcd}$ of this family generally takes two values, on $\mathfrak{h}$ and on $V$; it is flat ($g_h = g_v$, every one-leg map an isometry) if and only if
   $$r = -\frac{I_V}{h^\vee}, \qquad C_2(V) = \frac{I_V(I_V + h^\vee)}{2h^\vee}, \qquad d_v = \frac{2 d_h h^\vee}{I_V + h^\vee}. \tag{4}$$
   Within the range examined (low-dimensional real representations of 12 simple Lie algebras with $k \le 4$ copies, and the fundamental series of $SU, SO, Sp$), the only single-copy ($k=1$) fundamental-representation solution with $\lambda > 0$ is the **$G_2$ 3-form $\varphi$ ($\mathfrak{su}(2) \oplus 1\cdot\mathbb{R}^4$)**. With multiple copies, $SU(N) \oplus k\cdot(\mathbf{N}\oplus\bar{\mathbf{N}})$ gives an infinite family of flat crystals by $k^2 + Nk - (N^2-1) = 0$ (Fibonacci pairs $(N, k) = (2,1),\ (5,3),\ (13,8),\dots$).
4. **Direct real-tensor check of the second Fibonacci term $SU(5) \oplus 3\cdot(\mathbf{5}\oplus\bar{\mathbf{5}})$ (54 dimensions) [established]**: constructing the second term $(N, k) = (5, 3)$ explicitly as a $54\times54\times54$ real tensor, we confirmed total antisymmetry (error `0`), $\lambda = +1/162$ (error and crystal residual both of order $10^{-18}$), and Gram matrix $G = \frac{1}{54} I_{54}$ (flatness `1.000000000000`, maximal error of order $10^{-17}$).

---

## 1. Introduction

Rapid Report D [D] showed that $\mathrm{Tri}$ crystals in the totally antisymmetric space $\Lambda^3$ fall into at least two types according to the sign of the eigenvalue:
- **Lie-algebra crystals ($\lambda < 0$)**: the structure constants $f_{abc}$ of any compact simple Lie algebra $\mathfrak{g}$ satisfy $\mathrm{Tri}(f) = -\frac{h^\vee}{2} f$ (after normalization $\lambda = -\frac{1}{2 d_g} < 0$).
- **$G_2$ 3-form ($\lambda > 0$)**: the structure constants $\varphi_{abc}$ of the 7-dimensional imaginary octonions satisfy $\mathrm{Tri}(U) = +\frac{1}{14} U$ after normalization.

Furthermore, Rapid Report D §4.2 found that applying convention A (the $\kappa$ coupling without sign alignment) with the true sign ($\lambda_0 < 0$) to the block closures of the three regular product decompositions of $E_8$ makes the larger factor vanish at small $\kappa$, leaving exact crystals with $\lambda > 0$ (residual $\sim 10^{-18}$) made only of the smaller factor and its coset-action block:

- $E_7\times SU(2)$: $SU(2)$ 0.094, $(SU(2), \text{coset}, \text{coset})$ 0.906, $\lambda = +0.0084$
- $E_6\times SU(3)$: $SU(3)$ 0.105, $(SU(3), \text{coset}, \text{coset})$ 0.895, $\lambda = +0.0039$
- $SU(5)\times SU(5)$: one $SU(5)$ 0.141, $(SU(5), \text{coset}, \text{coset})$ 0.859, $\lambda = +0.0031$

The question of this report is clear: **what is the algebraic nature of these three $\lambda > 0$ crystals coming from $E_8$, and do they belong to the same universal family as the $G_2$ 3-form $\varphi$?**

---

## 2. Universal Theorem for the Anti-Jacobi Two-Block Tri Equation [Established]

### 2.1 Setting and normalization

Let $\mathfrak{h}$ be a compact simple Lie algebra of dimension $d_h$ and dual Coxeter number $h^\vee$, with totally antisymmetric structure constants $f_{abc}$ ($[e_a, e_b] = f_{abc} e_c$) in an orthonormal basis $\{e_a\}_{a=1}^{d_h}$ satisfying
$$\sum_{b,c} f_{abc} f_{dbc} = h^\vee \delta_{ad}, \qquad \|f\|_F^2 = d_h h^\vee. \tag{5}$$
Let $V$ be a real irreducible representation of $\mathfrak{h}$ of dimension $d_v$ (or a direct sum of $k$ isomorphic irreducibles), with orthogonal representation matrices $T_a$ ($T_a^T = -T_a$, $[T_a, T_b] = f_{abc} T_c$), and define the Dynkin index $I_V$ and quadratic Casimir $C_2(V)$ by
$$\mathrm{Tr}_V(T_a T_b) = -I_V \delta_{ab}, \qquad \sum_{a=1}^{d_h} T_a^2 = -C_2(V)\, I_{d_v}, \qquad d_h I_V = d_v C_2(V). \tag{6}$$
Following the standard convention $[e_a, e_p] = f_{apq} e_q$, we define the totally antisymmetric third-order tensor of the representation block, $T_{\mathfrak{h}\wedge V\wedge V}$, by
$$(T_{\mathfrak{h}\wedge V\wedge V})_{apq} = -(T_a)_{pq} \qquad (a \in \mathfrak{h},\; p, q \in V) \tag{7}$$
and its cyclic/antisymmetric extension. Summing the contributions of the three leg placements ($(a,p,q), (p,q,a), (q,a,p)$), the squared norms of the two blocks are
$$N_0 = \|f_{\mathfrak{h}^3}\|_F^2 = d_h h^\vee, \qquad N_1 = \|T_{\mathfrak{h}\wedge V\wedge V}\|_F^2 = 3 d_h I_V. \tag{8}$$
With two variables $(x, y) \in \mathbb{R}^2$ we consider the totally antisymmetric 3-form
$$T(x, y) = x\, f_{\mathfrak{h}^3} + y\, T_{\mathfrak{h}\wedge V\wedge V} \in \Lambda^3(\mathfrak{h}\oplus V). \tag{9}$$

### 2.2 Proof of the exact formula

**Theorem 1 (anti-Jacobi two-block Tri equation)**: $\mathrm{Tri}(T(x, y))$ closes exactly in $\mathrm{span}\{f_{\mathfrak{h}^3},\, T_{\mathfrak{h}\wedge V\wedge V}\}$, and the coefficients of
$$\mathrm{Tri}(T(x, y)) = P_0(x, y)\, f_{\mathfrak{h}^3} + P_1(x, y)\, T_{\mathfrak{h}\wedge V\wedge V}$$
are
$$P_0(x, y) = -\frac{h^\vee}{2} x^3 - \frac{I_V}{2} y^3, \qquad P_1(x, y) = -\frac{h^\vee}{2} x y^2 + \left(\frac{h^\vee}{2} - C_2(V)\right) y^3. \tag{10}$$

**Proof**:
1. **Vanishing of the $\mathfrak{h}\mathfrak{h}V$ and $VVV$ components**: the nonzero components of $T(x,y)$ carry an even number (0 or 2) of $V$ indices. In $\mathrm{Tri}(T)_{ijk} = \sum_{p,q,r} T_{ipq} T_{qjr} T_{rpk}$ each internal index $p,q,r$ is contracted twice, so the number of $V$ indices among the free indices $(i,j,k)$ is also even (0 or 2). Hence the $\mathfrak{h}\mathfrak{h}V$ and $VVV$ blocks vanish identically.
2. **$\mathfrak{h}^3$ component ($i, j, k \in \mathfrak{h}$)**: the nonvanishing internal indices $(p,q,r)$ are either in $\mathfrak{h}^3$ or in $V^3$.
   - The contribution from $(p,q,r) \in \mathfrak{h}^3$ is $-\frac{h^\vee}{2} x^3 f_{ijk}$ by the basic identity of simple Lie algebras.
   - For $(p,q,r) \in V^3$, by (7) and antisymmetry $T_{ipq} = -(T_i)_{pq},\ T_{qjr} = (T_j)_{qr},\ T_{rpk} = -(T_k)_{rp}$, giving $+y^3 \mathrm{Tr}_V(T_i T_j T_k)$. Since $T_a$ is real antisymmetric ($T_a^T = -T_a$), transposition gives $\mathrm{Tr}_V(T_i T_j T_k) = \mathrm{Tr}_V((T_i T_j T_k)^T) = -\mathrm{Tr}_V(T_k T_j T_i)$, so the part symmetric in $i, j$ vanishes identically. The remaining antisymmetric part is $\frac{1}{2} y^3 \mathrm{Tr}_V([T_i, T_j] T_k) = \frac{1}{2} y^3 f_{ijd}\mathrm{Tr}_V(T_d T_k) = -\frac{I_V}{2} y^3 f_{ijk}$.
   Summing, $P_0(x, y) = -\frac{h^\vee}{2} x^3 - \frac{I_V}{2} y^3$.
3. **$\mathfrak{h}\wedge V\wedge V$ component ($i \in \mathfrak{h},\ j, k \in V$, and cyclic permutations)**: first, for $i \in \mathfrak{h},\ j, k \in V$, the nonvanishing $(p,q,r)$ are $(p,q \in \mathfrak{h}, r \in V)$ and $(p,q \in V, r \in \mathfrak{h})$.
   - Contribution of $(p,q \in \mathfrak{h}, r \in V)$: from $T_{ipq} = x f_{ipq},\ T_{qjr} = -y (T_q)_{jr},\ T_{rpk} = y (T_p)_{rk}$ we get $-x y^2 \sum_{p,q} f_{ipq} (T_q T_p)_{jk} = +\frac{1}{2} x y^2 \sum_{p,q} f_{ipq} [T_p, T_q]_{jk} = +\frac{h^\vee}{2} x y^2 (T_i)_{jk} = -\frac{h^\vee}{2} x y^2 (T_{\mathfrak{h}\wedge V\wedge V})_{ijk}$.
   - Contribution of $(p,q \in V, r \in \mathfrak{h})$: from $T_{ipq} = -y(T_i)_{pq},\ T_{qjr} = -y(T_r)_{qj} = y(T_r)_{jq},\ T_{rpk} = -y(T_r)_{pk}$ we get $+y^3 \sum_r (T_r T_i T_r)_{jk}$. Using the Casimir identity $\sum_r T_r T_i T_r = \sum_r T_r (T_r T_i - [T_r, T_i]) = -C_2(V) T_i + \frac{h^\vee}{2} T_i$, this is $-\left(\frac{h^\vee}{2} - C_2(V)\right) y^3 (T_i)_{jk} = +\left(\frac{h^\vee}{2} - C_2(V)\right) y^3 (T_{\mathfrak{h}\wedge V\wedge V})_{ijk}$.
   Summing, $P_1(x, y) = -\frac{h^\vee}{2} x y^2 + \left(\frac{h^\vee}{2} - C_2(V)\right) y^3$. Moreover, since $\mathrm{Tri}$ preserves the totally antisymmetric space $\Lambda^3$ exactly (Rapid Report C [C]; $\nabla I_{K_4} = 4\,\mathrm{Tri}$, Rapid Report B [B]), the placements with $\mathfrak{h}$ in the second or third index ($V\mathfrak{h}V,\ VV\mathfrak{h}$) have the same coefficient $P_1(x, y)$ by total antisymmetry (also confirmed by direct computation on full real tensors, residual $10^{-17}$–$10^{-19}$). $\square$

### 2.3 Eigenvalue equation and the universal existence of a negative root $r < 0$

With $y \neq 0$ and $r = x/y$, the eigenvalue condition $P_0(r, 1) = r\,P_1(r, 1)$ reduces to the cubic
$$Q(r) := \frac{h^\vee}{2} r^3 - \frac{h^\vee}{2} r^2 + \left(\frac{h^\vee}{2} - C_2(V)\right) r + \frac{I_V}{2} = 0. \tag{11}$$
Since $Q(0) = +I_V/2 > 0$ and $\lim_{r\to-\infty} Q(r) = -\infty$, **for any compact simple Lie algebra $\mathfrak{h}$ and any nontrivial real representation $V$ ($I_V > 0$) there is always at least one negative real root $r < 0$**. The eigenvalue after normalization to the unit sphere is
$$\lambda(r) = \frac{P_1(r, 1)}{N_0 r^2 + N_1} = \frac{-\frac{h^\vee}{2} r + \left(\frac{h^\vee}{2} - C_2(V)\right)}{d_h h^\vee r^2 + 3 d_h I_V}. \tag{12}$$
Setting $r_0 := 1 - 2C_2(V)/h^\vee$ gives $P_1(r, 1) = -\frac{h^\vee}{2}(r - r_0)$, so **$\lambda(r) > 0 \iff r < r_0$**. Moreover $Q(r_0) = \frac{1}{2}(h^\vee r_0^3 + I_V)$ holds identically, so when (11) has a single real root, the negative root gives a positive eigenvalue $\lambda > 0$ if and only if
$$h^\vee r_0^3 + I_V > 0 \qquad \left(r_0 = 1 - \frac{2 C_2(V)}{h^\vee}\right). \tag{12b}$$
For representations with large $C_2(V)$, $r_0$ becomes large and negative and $\lambda < 0$ can occur even with $r < 0$ (for example, the direct tensor check `tri_loop_part14_spin_counterexamples_v0.py` gives $r = -1.879,\ \lambda = -0.00783$ for the 8-dimensional real spin-$3/2$ representation of $su(2)$, and $\lambda = -0.0122$ for spin $5/2$). The $G_2$ 3-form and the three $E_8$ decompositions all satisfy (12b) and have $\lambda > 0$.

Unlike the original Lie-algebra structure constants (crystals made of the structure-constant block only, $\lambda = -1/(2d) < 0$), $r < 0$ is **a configuration in which the relative sign of the structure-constant block and the representation block is flipped**; by violating the Jacobi identity (anti-Jacobi type) it reverses the sign of the eigenvalue from negative to positive under condition (12b) (Figure 1). The crystal residuals of the direct tensor checks with the real representations of $su(2)$ spin $1/2, 3/2, 5/2$ are all $1.27\times 10^{-17}$–$2.65\times 10^{-17}$.

![Figure 1: The anti-Jacobi structure ($r=x/y<0$) of the two-block totally antisymmetric tensor $T(x,y) = x\,f_{\mathfrak{h}^3} + y\,T_{\mathfrak{h}\wedge V\wedge V}$, and an overview of the crystal family unified by the single cubic equation (11).](results/fig_rapidF_structure_en.png)

---

## 3. Agreement of the $G_2$ 3-Form and the Three $E_8$ Decompositions to 8 Digits [Established]

We applied the universal equations (10)–(12) of Theorem 1 directly to the $G_2$ 3-form $\varphi$ and to the $\lambda > 0$ crystals of the three $E_8$ decompositions found in Rapid Report D §4.2 (`tri_loop_part14_e8_pos_crystal_F_v0.py`).

### 3.1 Two-block decomposition of the $G_2$ 3-form $\varphi$

Splitting the 7-dimensional imaginary octonions into $\mathfrak{h} = \mathrm{span}\{e_1, e_2, e_3\} \cong \mathfrak{su}(2)$ ($d_h = 3,\ h^\vee = 2$), corresponding to a quaternion subalgebra, and its orthogonal complement $V = \mathrm{span}\{e_4, e_5, e_6, e_7\} \cong \mathbb{R}^4$ ($d_v = 4,\ I_V = 1,\ C_2(V) = 3/4$), the 42 nonzero components of $\varphi$ divide exactly into $\mathfrak{h}^3$ (6 components) and $\mathfrak{h}\wedge V\wedge V$ (36 components) (residual `0.00e+00`).

Extracting the two-variable polynomials numerically for this decomposition gives
$$P_0(x, y) = -1.000000\,x^3 - 0.500000\,y^3, \qquad P_1(x, y) = -1.000000\,x y^2 + 0.250000\,y^3,$$
in agreement with (10) ($-h^\vee/2 = -1,\ -I_V/2 = -1/2,\ h^\vee/2 - C_2 = 1/4$). Equation (11) factorizes as
$$r^3 - r^2 + \frac{1}{4} r + \frac{1}{2} = \left(r + \frac{1}{2}\right)\left(r^2 - \frac{3}{2} r + 1\right) = 0,$$
with the unique real root **$r = -1/2$**. Substituting into (12),
$$\lambda\!\left(-\frac{1}{2}\right) = \frac{1/2 + 1/4}{6 \cdot (1/4) + 9} = \frac{3/4}{21/2} = +\frac{1}{14},$$
which derives exactly the eigenvalue $+1/14$ of the $G_2$ 3-form and the $\mathfrak{h}^3$ energy fraction $(6/4)/(21/2) = 1/7$.

### 3.2 Comparison with the $\lambda > 0$ crystals of the three $E_8$ decompositions

Comparing the exact cubic closures extracted from the three regular product decompositions of $E_8$, and the results on 248-dimensional real tensors, with the predictions of the universal equations (11)–(12), **all four cases agree to 8 digits**.

(a) Pairs and parameters

| Crystal | Pair $(\mathfrak{h}, V)$ | $(d_h, h^\vee, d_v, I_V, C_2)$ |
| :------------ | :------------------------- | :--------------------: |
| **$G_2$ 3-form $\varphi$** | $\mathfrak{su}(2) \oplus 1\cdot\mathbb{R}^4$ | $(3, 2, 4, 1, 3/4)$ |
| **$E_7\times SU(2)$** | $\mathfrak{su}(2) \oplus 28\cdot\mathbb{R}^4$ | $(3, 2, 112, 28, 3/4)$ |
| **$E_6\times SU(3)$** | $\mathfrak{su}(3) \oplus 27\cdot(\mathbf{3}\oplus\bar{\mathbf{3}})$ | $(8, 3, 162, 27, 4/3)$ |
| **$SU(5)\times SU(5)$** | $\mathfrak{su}(5) \oplus 10\cdot(\mathbf{5}\oplus\bar{\mathbf{5}})$ | $(24, 5, 100, 10, 12/5)$ |

(b) Solutions and values

| Crystal | Exact ratio $r = x/y$ | Eigenvalue $\lambda$ | $\mathfrak{h}^3$ fraction | Residual | Gram rank / ratio $g_h/g_v$ |
| :------------ | :---------: | :---------: | :-------: | :-------: | :-------------: |
| **$G_2$ 3-form $\varphi$** | **$-1/2$** | **$+1/14$** | $1/7$ | `0.00e+00` | $7$ / **`1.000000`** |
| **$E_7\times SU(2)$** | $-2.08886289$ | $+0.00840773$ | $0.094112$ | `5.31e-18` | $115$ / `24.484465` |
| **$E_6\times SU(3)$** | $-1.77954987$ | $+0.00391710$ | $0.104976$ | `2.66e-19` | $170$ / `13.687630` |
| **$SU(5)\times SU(5)$** | $-0.99201296$ | $+0.00307846$ | $0.140905$ | `4.69e-19` | $124$ / `3.108427` |

### 3.3 Automatic selection of the coset in $SU(5)\times SU(5)$ ($\mathbf{5}+\bar{\mathbf{5}}$ versus $\mathbf{10}+\overline{\mathbf{10}}$)

The 200-dimensional coset of $E_8 \supset SU(5)_1 \times SU(5)_2$ splits, as seen from $SU(5)_1$, into two irreducible sectors:
- sector $s = 2$ (10 copies of the fundamental $\mathbf{5}+\bar{\mathbf{5}}$, 100 dimensions): $I_V = 10,\ C_2 = 12/5$ → predicted $r = -0.99201296,\ \lambda = +0.00307846$
- sector $s = 3$ (5 copies of the antisymmetric rank-2 $\mathbf{10}+\overline{\mathbf{10}}$, 100 dimensions): $I_V = 15,\ C_2 = 18/5$ → predicted $r = -1.25507632,\ \lambda = +0.00160571$

The Gram matrix of the 248-dimensional real tensor converged under convention-A iteration has **rank 124 ($= 24 + 100$)**: the $\mathbf{10}+\overline{\mathbf{10}}$ sector vanishes and only the fundamental $\mathbf{5}+\bar{\mathbf{5}}$ sector remains (as observed). (On their own the eigenvalues are $+0.00160571$ for the former and $+0.00307846$ for the latter, the latter being larger; a rigorous proof of the mechanism by which the nonlinear dynamics converges to the latter is left for future work.)

This **proves that the same anti-Jacobi two-block crystallization as "$su(3) \to$ $G_2$ 3-form $\varphi$" in Rapid Report D occurs in all three $E_8$ decompositions** (Figure 2). In particular, the $E_7\times SU(2)$ crystal is nothing but the $G_2$ 3-form ($SU(2) \oplus 1\cdot\mathbb{R}^4$, corresponding to the octonions and $G_2$ structures [E1, E2]) with the number of representation copies raised from $k = 1$ to $28$ (Dynkin indices and Casimirs follow the standard tables of [E3]).

![Figure 2: (a) Theoretical curves of the dimensionless eigenvalue $\lambda\,d_h$ (Eqs. (11)–(12)) and the sign boundary of condition (12b) (the $\lambda>0$ region and the $\lambda<0$ region of the high-spin $su(2)$ counterexamples; the $\mathbf{10}+\overline{\mathbf{10}}$ side of $SU(5)^2$, which vanishes under iteration, is shown hollow as theory only). (b) Agreement to 8 digits between the theoretical $|\lambda_{\mathrm{th}}|$ and the measured $|\lambda_{\mathrm{num}}|$ for the 7 cases with measured values (crystal residuals $10^{-17}$–$10^{-19}$).](results/fig_rapidF_universal_curve_en.png)

---

## 4. Flatness of the Gram Matrix (One-Leg Perfect-Tensor Type) and Fibonacci Classification [Established]

### 4.1 Two-valued Gram matrix and the exact flatness condition

The one-leg Gram matrix $G_{ab} = \sum_{c,d} U_{acd} U_{bcd}$ of the anti-Jacobi two-block crystal $U = T(r, 1) / \|T(r, 1)\|_F$ is a constant multiple of the identity on $\mathfrak{h}$ and on $V$ separately, with unnormalized eigenvalues
$$g_h = h^\vee r^2 + I_V \quad (\text{multiplicity } d_h), \qquad g_v = 2 C_2(V) \quad (\text{multiplicity } d_v). \tag{13}$$
Indeed, the Gram ratios $g_h / g_v$ of the 248-dimensional real tensors in Table 3.2 agree with (13) to at least 6 digits in all cases.

We now combine the condition for $G$ to be flat on all $(d_h + d_v)$ dimensions ($g_h = g_v$, i.e. a perfect-tensor-type building block in which every one-leg map is an isometry),
$$h^\vee r^2 + I_V = 2 C_2(V), \tag{14}$$
with the cubic (11). Substituting $I_V = 2C_2(V) - h^\vee r^2$ from (14) into (11) gives the factorization
$$\frac{h^\vee}{2} r^3 - h^\vee r^2 + \left(\frac{h^\vee}{2} - C_2(V)\right) r + C_2(V) = (r - 1)\left(\frac{h^\vee}{2} r^2 - \frac{h^\vee}{2} r - C_2(V)\right) = 0. \tag{15}$$

- At the root $r = +1$, $P_1(1, 1) = -C_2(V) < 0$, so $\lambda < 0$; this is not an anti-Jacobi ($r < 0$) solution.
- On the anti-Jacobi side ($r < 0$), $\frac{h^\vee}{2} r^2 - \frac{h^\vee}{2} r - C_2(V) = 0$ holds; subtracting (14) ($h^\vee r^2 = 2C_2(V) - I_V$) **determines $r$ uniquely**:
  $$r = -\frac{I_V}{h^\vee}. \tag{16}$$
Substituting back gives the **necessary and sufficient condition for a flat Gram matrix**:
$$C_2(V) = \frac{I_V(I_V + h^\vee)}{2 h^\vee}, \qquad d_v = \frac{2 d_h h^\vee}{I_V + h^\vee}. \tag{17}$$
Substituting further into (12), the eigenvalue of a flat crystal is
$$\lambda_{\mathrm{flat}} = \frac{(h^\vee + I_V)(h^\vee - I_V)}{2 d_h I_V (I_V + 3 h^\vee)} \qquad \left(\lambda > 0 \text{ for } I_V < h^\vee\right). \tag{18}$$
(For the adjoint representation $V = \mathfrak{h}$ with $I_V = h^\vee$, $r = -1$ and it degenerates to the trivial solution $\lambda = 0$. Indeed, (18) reproduces exactly $\frac{3\cdot 1}{2\cdot 3\cdot 1\cdot 7} = \frac{1}{14}$ for $G_2$ and $\frac{8\cdot 2}{2\cdot 24\cdot 3\cdot 18} = \frac{1}{162}$ for the 54-dimensional solution.)

### 4.2 Classification over 12 simple Lie algebras and 3 series, and the infinite Fibonacci family

Searching (17) over low-dimensional real representations (copy number $k = 1,\dots,4$) of 12 compact simple Lie algebras ($su(2), su(3), su(4), su(5), so(5), so(7), so(8), so(10), g_2, f_4, e_6, e_7$) (`tri_loop_part14_e8_pos_crystal_F_v0.py`, Exp 3), only the following two solutions with $\lambda > 0$ appeared:

| Term | Pair $(\mathfrak{h}, V)$ | $(d_h, h^\vee, d_v, I_V, C_2)$ | $r = -I_V/h^\vee$ | Eigenvalue $\lambda$ | Nature |
| :--- | :-------------- | :----------------: | :------: | :-----: | :------------ |
| 1st | $\mathfrak{su}(2) \oplus 1\cdot\mathbb{R}^4$ | $(3, 2, 4, 1, 3/4)$ | $-1/2$ | $+1/14$ | **$G_2$ 3-form $\varphi$** (7 dimensions) |
| 2nd | $\mathfrak{su}(5) \oplus 3\cdot(\mathbf{5}\oplus\bar{\mathbf{5}})$ | $(24, 5, 30, 3, 12/5)$ | $-3/5$ | $+1/162$ | **54-dimensional flat crystal** |

(Adjoint representations with $I_V = h^\vee$, such as $su(2)\oplus\mathrm{adj}$ and $su(3)\oplus\mathrm{adj}$, also satisfy (17), but all have $\lambda = 0$.)

For general $SU(N)$ with $k$ copies of the fundamental, $V = k\cdot(\mathbf{N}\oplus\bar{\mathbf{N}})$ ($h^\vee = N,\ d_h = N^2-1,\ d_v = 2kN,\ I_V = k,\ C_2 = \frac{N^2-1}{2N}$), (17) reads
$$\frac{N^2 - 1}{2N} = \frac{k(k + N)}{2N} \iff k^2 + Nk - (N^2 - 1) = 0. \tag{19}$$
For $k$ to be a positive integer, the discriminant $5N^2 - 4 = (2k + N)^2$ must be a perfect square, which is also sufficient. By a known theorem (Gessel 1972 [E4]; the Lucas identity $L_n^2 - 5 F_n^2 = 4(-1)^n$ and the classification of solutions of the Pell-type equation $y^2 - 5x^2 = -4$), $5N^2 - 4$ is a square for a positive integer $N$ only when $N = F_{2m+1}$ is an odd-indexed Fibonacci number; then $2k + N = L_{2m+1}$ gives $k = (L_{2m+1} - F_{2m+1})/2 = F_{2m}$. The positive integer solutions of (19) are therefore exhausted by the **Fibonacci pairs**
$$(N, k) = (F_{2m+1},\, F_{2m}) = (2, 1),\ (5, 3),\ (13, 8),\ (34, 21),\ \dots \tag{20}$$
For the vector representation of $SO(N)$ ($k=1$) only $N=3$ ($\lambda=0$) occurs, and for the fundamental of $Sp(2n)$ ($k=1$) only $n=1$ ($SU(2)\oplus\mathbb{R}^4$, i.e. the $G_2$ 3-form). Hence, **within the range examined (low-dimensional representations of 12 algebras with $k \le 4$, and the fundamental series of $SU, SO, Sp$), the only single-copy ($k=1$) fundamental-representation crystal with $\lambda > 0$ and a flat one-leg Gram matrix is the $G_2$ 3-form $\varphi$**.

### 4.3 Direct check of the second Fibonacci term $SU(5) \oplus 3\cdot(\mathbf{5}\oplus\bar{\mathbf{5}})$ (54 dimensions)

We constructed the second term $(N, k) = (5, 3)$ of (20) explicitly as a $54\times54\times54$ totally antisymmetric real tensor and checked it by direct computation with `op_tri` (`tri_loop_part14_su5_flat_54d_check_v0.py`):

- **Antisymmetry error**: `0.00e+00`
- **Eigenvalue**: $\lambda = +0.006172839506$ (theory $+1/162 = +0.006172839506$, $|\lambda - 1/162|$ of order $10^{-18}$)
- **Crystal residual**: $\|\mathrm{Tri}(U) - \lambda U\|_F$ of order $10^{-18}$ ($1$–$4\times 10^{-18}$ depending on the floating-point summation order)
- **Gram matrix**: minimum eigenvalue = maximum eigenvalue = $0.018518518519 = 1/54$ (flatness `1.000000000000`, $\max |G - \frac{1}{54}I_{54}|$ of order $10^{-17}$)

This confirms exactly, on a 54-dimensional real tensor, the existence of a higher-dimensional flat $\lambda > 0$ crystal in the direct line of the $G_2$ 3-form $\varphi$ (7 dimensions, $+1/14$) (Figure 3).

![Figure 3: (a) Fibonacci integer solutions $(N,k) = (2,1),(5,3),(13,8),(34,21),(89,55)$ of the flatness condition $k^2 + Nk - (N^2-1) = 0$ and the convergence $k/N \to 1/\phi_{\mathrm{gold}}$. (b) Exact eigenvalues $\lambda_{\mathrm{flat}}$ of Eq. (18) compared with the one-leg Gram ratios $g_h/g_v$.](results/fig_rapidF_fibonacci_flat_en.png)

---

## 5. Integrated Meaning with Rapid Reports A–E and Open Problems

### 5.1 Established results [established]
1. **Two-phase structure of $\Lambda^3$ crystals**: $\Lambda^3$ contains two universal families: the **Lie-algebra phase ($\lambda < 0$)** satisfying the Jacobi identity, and the **anti-Jacobi $(\mathfrak{h}, V)$ phase ($\lambda > 0$ under $h^\vee r_0^3 + I_V > 0$)** with the relative sign of the structure-constant and representation blocks flipped. The "convention-A $\kappa$ coupling $su(3) \to$ $G_2$ 3-form" and the "appearance of $\lambda > 0$ crystals in the three $E_8$ decompositions" observed in Rapid Report D can both be interpreted in a unified way as transitions from negative-eigenvalue crystals to positive-eigenvalue crystals belonging to the same universal equation (11). (A rigorous proof that the nonlinear transition mechanism is the same in both is [hypothesis, to be verified].)
2. **Geometric distinction of the $G_2$ 3-form**: general anti-Jacobi $(\mathfrak{h}, V)$ crystals have two-valued (non-flat) Gram matrices; among single-copy fundamental representations in the range examined, the only one-leg flat (isometric) crystal is the $G_2$ 3-form $\varphi$.
3. **Discovery of the Fibonacci flat family**: allowing multiple copies, flat crystals $SU(N) \oplus k(\mathbf{N}\oplus\bar{\mathbf{N}})$ exist infinitely along the Fibonacci pairs $(N,k) = (2,1), (5,3), (13,8),\dots$.

### 5.2 Hypotheses and open problems [hypothesis, to be verified]
1. **Stability and unit-element directions of the 54-dimensional flat crystal ($(N,k)=(5,3)$)**: $SU(5) \oplus 3\cdot(\mathbf{5}\oplus\bar{\mathbf{5}})$ formally has the dimensional make-up "$SU(5)$ gauge plus three copies of the fundamental", but at present it is only a solution of the algebraic flatness condition (19) (there is not yet any ground for connecting it to three physical generations). Checking the tangent spectrum of this 54-dimensional crystal within $\Lambda^3$ and in the full $54^3$ space (whether it shares the structure of the $-5/3$ of the $G_2$ 3-form and of the unit-element instability) is left for future work.
2. **Integrated organization of Rapid Reports A–F**: through Rapid Reports A–F, the main results are now in place: the Schur–Casimir theorem (A), the comparison of operations (B), the grand-unification cascade (C), the $E_8$ full space, unit-element directions and the $G_2$ 3-form (D), the power-law convergence $\varphi \to \mathbb{O}$, the $GL(N)\times O(N)$ symmetry and the saddle nature of the octonions in the full space (E), and the anti-Jacobi $(\mathfrak{h}, V)$ universal theorem and the flat Fibonacci classification of this report (F). We plan to organize them into a single integrated paper as a map of pure mathematics and dynamical systems (including, as Rapid Report E showed, the fact that in the full tensor space the octonion table is a saddle and the flow does not close).

---

## 6. Reproduction and Program List

Working directory: `次元の生成構造/三次元正方配列の積と自己無撞着_20261127/` (no random numbers, fully deterministic)

```bash
python3 tri_loop_part14_e8_pos_crystal_F_v0.py
python3 tri_loop_part14_su5_flat_54d_check_v0.py
python3 tri_loop_part14_spin_counterexamples_v0.py
python3 plot_rapidF_figures_v0.py
```

| File | Content | Time |
| :--- | :--- | :---: |
| `tri_loop_part14_e8_pos_crystal_F_v0.py` | two-variable polynomial extraction for the three $E_8$ decompositions, 248D Gram check, $G_2$ 3-form decomposition, 8-digit comparison with the universal cubic, flat-Gram search over low-dimensional representations of 12 algebras | ~11 s |
| `results/tri_loop_part14_e8_pos_crystal_F_v0.txt` | full output log of the above | — |
| `tri_loop_part14_su5_flat_54d_check_v0.py` | direct real-tensor check of the second Fibonacci term $SU(5) \oplus 3\cdot(\mathbf{5}\oplus\bar{\mathbf{5}})$ (54 dimensions) | ~11 s |
| `results/tri_loop_part14_su5_flat_54d_check_v0.txt` | full output log of the above | — |
| `tri_loop_part14_spin_counterexamples_v0.py` | direct real-tensor check of Theorem 1 and condition (12b) for the real representations of $su(2)$ spin $1/2, 3/2, 5/2$ | < 1 s |
| `results/tri_loop_part14_spin_counterexamples_v0.txt` | full output log of the above | — |
| `plot_rapidF_figures_v0.py` | reproducible plotting of Figures 1–3 (6 files, ja/en) | ~2 s |
| `results/fig_rapidF_{structure,universal_curve,fibonacci_flat}_{ja,en}.png` | figures of the paper (6 files, ja/en) | — |

Dependent modules (all saved in the same folder and tracked by Git): `bm_product_algebra_tables_v0.py`, `cmp_ops_common_v0.py`, `tri_loop_part11_e8_crystal_and_lock_v0.py`, `tri_loop_part12_e8_nonlinear_competition_v0.py`.

---

## References

### A. This research series (N. Kihara)
- **[S]** N. Kihara, *Synthesis of Unified Structures in the 3D Cubic Triangle-Loop Product and Self-Review Audit of 18 Prior Papers*, Zenodo (2026-11-30), Concept DOI: `10.5281/zenodo.24667653` / Version DOI: `10.5281/zenodo.24667654`.
- **[A]** N. Kihara, *Schur–Casimir Stability Theorem and Product Splitting of $E_8$ in the 3D Cubic Triangle-Loop Product (Rapid Report A)*, Zenodo (2026-11-30), Concept DOI: `10.5281/zenodo.24672927` / Version DOI: `10.5281/zenodo.24672928`.
- **[B]** N. Kihara, *The Triangle-Loop Product versus Other Cubic Self-Contractions: Tetrahedral Tensor Model, Melonic Type, and 216 Triangle-Loop Variants (Rapid Report B)*, Zenodo (2026-11-30), Concept DOI: `10.5281/zenodo.24672929` / Version DOI: `10.5281/zenodo.24672930`.
- **[C]** N. Kihara, *Tri-Only Instability Band Across All Six GUT Cascade Steps, Block-Closure Nonlinear Winner-Take-All, and Angle-Tripling Map Outside $\Lambda^3$ in the 3D Triangle-Loop Product (Rapid Report C)*, Zenodo (2026-11-30), Concept DOI: `10.5281/zenodo.24675249` / Version DOI: `10.5281/zenodo.24675250`.
- **[D]** N. Kihara, *$E_8$ $\Lambda^3$ Maximum $7/5$, Unit-Element Instability in the Full Tensor Space, Sign Conventions of the $\kappa$ Coupling, and the Emergence of the $G_2$ 3-Form ($\lambda = +1/14$) in the 3D Cubic Triangle-Loop Product (Rapid Report D)*, Zenodo (2026-12-01), Concept DOI: `10.5281/zenodo.24688105` / Version DOI: `10.5281/zenodo.24688106`.
- **[E]** N. Kihara, *$\tau^{-1/2}$ Convergence from the $G_2$ 3-Form $\varphi$ to the Octonion Table, the $GL(N)\times O(N)$ Symmetry of $\mathrm{Tri}$, and the Octonion Table as a Saddle in the Full Tensor Space (Rapid Report E)*, Zenodo (2026-12-01), Concept DOI: `10.5281/zenodo.24704977` / Version DOI: `10.5281/zenodo.24704978`.

### B. External references
- **[E1]** J. C. Baez, *The Octonions*, Bull. Amer. Math. Soc. **39**, 145–205 (2002).
- **[E2]** R. L. Bryant, *Some remarks on $G_2$-structures*, Proceedings of Gökova Geometry-Topology Conference 2005, 75–109 (2006).
- **[E3]** R. Slansky, *Group theory for unified model building*, Phys. Rep. **79**, 1–128 (1981).
- **[E4]** I. Gessel, *Fibonacci is a Square* (Problem H-187), The Fibonacci Quarterly **10**(4), 417–419 (1972).
