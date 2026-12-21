# Iteration of the Triangle-Loop Product Tri and Tensor Models
## ― Tri in the Denominator of the Wavefunction of the Canonical Tensor Model, the Crystal $U^*$ and the 2005 Ansatz, and Answers from the Tri Side to Open Problems of Earlier Work ―

**Author**: Noriaki Kihara (WF System Co., Ltd.)
**ORCID**: 0009-0004-6753-4020
**Date**: 22 December 2026 (v1.0)
**Version DOI**: [10.5281/zenodo.25495030](https://doi.org/10.5281/zenodo.25495030)
**Concept DOI**: [10.5281/zenodo.25495029](https://doi.org/10.5281/zenodo.25495029) (common to all versions)
**License**: CC BY 4.0
**Scope**: This paper checks by exact computation, and organizes, the relation between the author's work on the iteration of the triangle-loop product $\mathrm{Tri}$ [K1–K4] and the work of Sasakura and collaborators on tensor models and the canonical tensor model [S05a–KS21].
**Repository**: `https://github.com/WurabeSeiji/ai-chat-logs-open`, folder `次元の生成構造/Tri写像と正準テンソル模型の接続_笹倉論文の精読_20261221/`
**Note on the language**: This is a translation of the Japanese version, which is the original. Both are in the same deposit.

---

## Abstract

In the system that repeatedly applies the triangle-loop product $\mathrm{Tri}(T)_{ijk}=\sum_{p,q,r}T_{ipq}T_{qjr}T_{rpk}$ to a real array $T$ with three indices, the state and the rule are one and the same array. The author has studied this system [K1–K4]. When the references of the previous paper [K1] were examined again, the author realized that a series of works by Sasakura is extremely close to it. In 2005 Sasakura wrote down an equation of motion of the same form as $\mathrm{Tri}(C)=\lambda C$ and built solutions from invariant tensors of Lie groups [S05a]; in 2007 and 2010 he proposed the same triangle contraction as one step of renormalization [S07b, S10]. He then moved to the canonical tensor model and showed that its wavefunction has peaks at Lie-group symmetric configurations. This paper reads 33 of Sasakura's papers closely and organizes the relation again.

There are three claims.

**(1) Tri is inside the denominator of the wavefunction of the canonical tensor model.** For a totally symmetric $P$, with $M^{(a)}_{bc}=P_{abc}$, the denominator $B$ of the wavefunction [S13b, NSS14] ($N=2$) is "ring invariant − tetrahedral invariant" $=\tfrac12\sum_{a,b}\lVert[M^{(a)},M^{(b)}]\rVert^2$, and the gradient of the tetrahedral invariant is $4\,\mathrm{Tri}(P)$ (proved for any $N$). $B=0$ is where all $M^{(a)}$ commute (maximal locality); there $P$ is a collection of points on an orthonormal basis, and $\mathrm{Tri}$ is the map that cubes the weight of each point. For $N=2$, every fixed point of $\mathrm{Tri}$ with $\lambda\neq0$ lies on $B=0$. For $N=3$, $B$ defined by the same contraction (a measure of locality; it is not the denominator of the $N=3$ solution) was studied on the $S_3$-invariant subspace of Section 4 of [NSS14]. There are exactly 3 real points with $B=0$; all 3 are fixed points of $\mathrm{Tri}$ and lie on the planes that [NSS14] obtained as possible peaks of the $N=3$ wavefunction. In particular, for the two planes $2x_2+x_3=0$ and $-x_1+x_3=0$, [NSS14] found no kinematical characterization and wrote that they are "probably more rooted in dynamics, similarly to $B(P)=0$ for $N=2$". On these two planes, the real zeros of $B$ are exactly the fixed points of $\mathrm{Tri}$. Inside the subspace these 3 points are the only fixed points that do not repel; in the full space, the configurations of points of equal weight are saddles with multiplier 3.

**(2) The crystal $U^*$ is built from the 2005 ansatz.** The 2005 ansatz $C_{iBC}=k(J_i)_{BC}$ [S05b], placed as it is, gives $\mathrm{Tri}(C)=0$. On the plane spanned by the totally antisymmetrized block of this ansatz and the block of structure constants, $\mathrm{Tri}$ has only 2 real fixed points: the pure Lie algebra and the 54-dimensional crystal $U^*$ of the previous paper (ratio $-3:5$).

**(3) For some of the points left as open problems in the earlier work, answers are given on the side of the iteration of Tri.** Whether symmetries are selected, the stability of symmetric fixed points, the principle to choose the action, the antisymmetric side, oscillation, and reading a solution as a space. All of them are answers within the system of the iteration of Tri, not within the canonical tensor model itself.

In addition, the paper lists the points shown in Sasakura's papers that the author had not noticed, the open problems common to both, and the open problems noticed from Sasakura's papers. All computations are exact symbolic, rational or integer computations.

![](results/figure_tri_and_canonical_tensor_model_claims_panel_N2_N3_wavefunction_denominator_and_U_star_plane_20261221_en_fig1.png)

*Figure 1: Claims, things learned and open issues of this paper.*

---

## 1. Motivation

The author has studied the system that repeatedly applies to an array $T$ with three indices the triangle-loop product

$$\mathrm{Tri}(T)_{ijk}=\sum_{p,q,r}T_{ipq}\,T_{qjr}\,T_{rpk}.$$

In this system the state and the rule are one and the same array. The author has tried to read out space-time and particles from it. The previous paper [K1] studied what symmetry is needed for states to be attracted to the fixed points of this map.

When the earlier work on Tri was examined again for the references of the previous paper, the author realized that a series of works by Sasakura is extremely close to it. Sasakura [S05a] defined a fuzzy space with a tensor with three indices, wrote as its equation of motion an equation of the same form as $\mathrm{Tri}(C)=\lambda C$, and built its solutions from invariant tensors of Lie groups. Sasakura [S07b, S10] proposed the same triangle contraction as one step of renormalization (coarse graining) of tensor models.

The map that the author reached starting from the triangle loop of the octonions had been written down by Sasakura about 20 years earlier, from a different motivation. The previous paper cited only [S10] and attributed the proposal of renormalization by the triangle contraction to [S10]. [S07b] came first. This was corrected in v1.5 of the previous paper.

The author therefore read 33 of Sasakura's papers from 2005 to 2026 closely and organized the relation to the Tri map again. Sasakura then moved to the canonical tensor model and showed that the wavefunction has peaks at Lie-group symmetric configurations [OS17a, OS17b, S21, KS21]. The author has kept iterating Tri as the development itself and has obtained the multipliers around fixed points as exact rational numbers. The approaches differ, but three points are common: the only variable is an array with three indices; symmetry is not assumed but treated as something selected; and the question is how to read space-time from a tensor.

This paper states the following three things.

1. The results newly shown here (Sections 3 and 4), and the points left as open problems in Sasakura's work for which answers are given on the side of the iteration of Tri (Section 5). These are the claims of this paper.
2. Points shown in Sasakura's papers that the author had not noticed (Section 6).
3. Open problems common to both, and open problems noticed from Sasakura's papers (Section 7).

---

## 2. Notation and identities

### 2.1 Correspondence of notation

$\mathrm{Tri}$ of this paper and the triangle contractions in Sasakura's papers correspond as follows.

- $D_{abc}$ of eq. (4.6) of [S05a], the $g_2$ term of the equation of motion of [S06], $H$ of [S07a], $H_{abc}=C_{ad}{}^{e}C_{be}{}^{f}C_{cf}{}^{d}$ of eq. (17) of [S07b], and $R(C)_{abc}=C_{ade}C_{bdf}C_{cef}$ of eq. (7) of [S10]. On totally symmetric tensors all of them have the same value as $\mathrm{Tri}$; only the order of the indices differs. On totally antisymmetric tensors, $R=-\mathrm{Tri}$ [K1, Section 2.5].
- $I=HHH$ of [S07a] is the contraction of $\mathrm{Tri}$ applied twice.
- The equation of motion $W=C-(K^{-2/9})^3\cdot H=0$ of [S07b] is the fixed-point equation of $\mathrm{Tri}$ with a different normalization.

Let the normalized map be $F(T)=\mathrm{Tri}(T)/\lVert\mathrm{Tri}(T)\rVert$. If $\mathrm{Tri}(T^*)=\lambda T^*$ ($\lambda\neq0$), $T^*$ is a fixed point of $F$, and the multipliers of $F$ in the tangent directions are the eigenvalues of $D\mathrm{Tri}(T^*)/\lambda$ without the radial 3 (which comes from $\mathrm{Tri}$ being homogeneous of degree 3). In this paper "multiplier" is used in this sense.

### 2.2 The tetrahedral invariant and the ring invariant

Let $P$ be a real array with three indices and $M^{(a)}_{bc}=P_{abc}$ ($a=1,\dots,N$) be $N$ matrices.

$$\mathrm{tetra}(P)=\sum P_{ijk}P_{ipq}P_{qjr}P_{rpk}=\langle P,\mathrm{Tri}(P)\rangle,\qquad \mathrm{ring}(P)=\mathrm{Tr}\,K^2,\quad K_{ab}=\sum_{c,d}P_{acd}P_{bcd}.$$

In $\mathrm{tetra}$, every two of the four $P$ are joined by exactly one index (a tetrahedron). In $\mathrm{ring}$, the four $P$ are joined in a ring by 2, 1, 2 and 1 indices. Proposition 2.3(3) of the previous paper [K1] showed that $\nabla\,\mathrm{tetra}=4\,\mathrm{Tri}$ on totally symmetric or totally antisymmetric $T$.

### 2.3 Proposition 1 (totally symmetric $P$, any $N$)

If $P$ is totally symmetric, the following hold.

(a) $\displaystyle\sum_{a,b}\mathrm{Tr}\,[M^{(a)},M^{(b)}]^2=2\,(\mathrm{tetra}-\mathrm{ring})$. Hence
$$B(P):=\mathrm{ring}(P)-\mathrm{tetra}(P)=\tfrac12\sum_{a,b}\lVert[M^{(a)},M^{(b)}]\rVert_F^2\ \ge 0 .$$

(b) $\nabla\,\mathrm{tetra}=4\,\mathrm{Tri}(P)$, $\nabla\,\mathrm{ring}=4\,\mathrm{Sym}(P\cdot K)$ ($(P\cdot K)_{ijk}=\sum_l P_{ijl}K_{lk}$; $\mathrm{Sym}$ symmetrizes the three indices). Hence the equation of the stationary points of $B$ on the sphere $\lVert P\rVert=\text{const}$ is
$$\mathrm{Sym}(P\cdot K)-\mathrm{Tri}(P)=\mu P .$$

(c) $B(P)=0$ if and only if $P=\sum_s p_s\,u_s\otimes u_s\otimes u_s$ with an orthonormal basis $u_1,\dots,u_N$ and real $p_s$. Then
$$\mathrm{Tri}(P)=\sum_s p_s^3\,u_s\otimes u_s\otimes u_s .$$

**Proof.** (a) Use $\mathrm{Tr}[X,Y]^2=2\,\mathrm{Tr}(XYXY)-2\,\mathrm{Tr}(XXYY)$. In $\sum_{a,b}\mathrm{Tr}(M^{(a)}M^{(b)}M^{(a)}M^{(b)})=\sum P_{aij}P_{bjk}P_{akl}P_{bli}$, every two of the four $P$ are joined by one index, so for totally symmetric $P$ it equals $\mathrm{tetra}$. In $\sum_{a,b}\mathrm{Tr}(M^{(a)}M^{(a)}M^{(b)}M^{(b)})=\sum_{i,k}\big(\sum_{a,j}P_{aij}P_{ajk}\big)\big(\sum_{b,l}P_{bkl}P_{bli}\big)$ the brackets are $K_{ik}$ and $K_{ki}$, so it equals $\mathrm{Tr}K^2=\mathrm{ring}$. The commutator of symmetric matrices is antisymmetric, so $\mathrm{Tr}\,C^2=-\lVert C\rVert_F^2$, which gives the second statement. (b) $\mathrm{tetra}$ is a quartic form symmetric in the four $P$, so the four terms of the derivative with respect to one $P$ are all components of $\mathrm{Tri}(P)$ when $P$ is totally symmetric. The same holds for $\mathrm{ring}$: each term is a component of $(P\cdot K)$, and symmetrizing gives $\mathrm{Sym}(P\cdot K)$. (c) If $B=0$, all $M^{(a)}$ are commuting symmetric matrices, so they are diagonalized by a common orthonormal basis $u_s$: $M^{(a)}=\sum_s\mu_{as}u_su_s^{\mathsf T}$. Multiplying the symmetry of the first and second indices of $P$ by $u_t$ gives $\mu_{at}(u_t)_b=\mu_{bt}(u_t)_a$, hence $\mu_{at}=p_t(u_t)_a$. The converse is checked directly. The last formula follows because each of the three contractions of $\mathrm{Tri}$ gives $u_s\cdot u_t=\delta_{st}$. $\square$

(a), (b) and the last formula of (c) were checked by exact symbolic computation in experiment 1 ($N=2,3$) and experiment 4 [A] ($N=4$, 20 independent components).

**Corollary 2.** On $B=0$, the fixed points of $\mathrm{Tri}$ with $\lambda\neq0$ are the collections of points whose nonzero weights all have the same absolute value, $P=\sqrt{\lambda}\sum_{s\in S}\epsilon_s u_s^{\otimes3}$ ($\epsilon_s=\pm1$). The multiplier in the direction of a difference of weights is $3p^2/\lambda=3$: a collection of 2 or more points repels in this direction, and the configuration of a single point attracts within $B=0$.

**Totally antisymmetric $P$.** If $P$ is totally antisymmetric ($\Lambda^3$), the $M^{(a)}$ are antisymmetric matrices, and
$$\tfrac12\sum_{a,b}\lVert[M^{(a)},M^{(b)}]\rVert_F^2=\mathrm{tetra}(P)+\mathrm{ring}(P);$$
the sign of the tetrahedral term is reversed (experiment 4 [B]; the coefficients were fixed exactly for $N=5,6$. For $N=4$ there are only 4 independent components and the coefficients are not determined uniquely).

---

## 3. Main result A: Tri in the denominator of the wavefunction of the canonical tensor model

### 3.1 Background

Sasakura [S13b] obtained the exact wavefunction of the canonical tensor model for $N=2$, showed that its denominator is $-\tfrac14\sum\mathrm{Tr}[M^{(a)},M^{(b)}]^2$, and read it as a measure of locality. Narain, Sasakura and Sato [NSS14] obtained the general solution for physical states $\Psi=g(A^4/B^3)\sqrt A/B$ (eq. (3.15)) and identified the places where $B(P)$ (eq. (3.14)) vanishes as singularities "purely of dynamical origin". By Proposition 1(a), this denominator equals $B/2$, and $B=\mathrm{ring}-\mathrm{tetra}$. $\mathrm{tetra}$ is the quantity whose gradient is $4\,\mathrm{Tri}$: the generating function of $\mathrm{Tri}$ is inside the denominator of the wavefunction.

$B(P)=P_{acd}P_{bde}P_{bef}P_{afc}-P_{acd}P_{bde}P_{aef}P_{bfc}$ of eq. (3.14) is a contraction formula that does not depend on $N$. [NSS14] states, citing [S13b], that the configurations with $B(P)=0$ are those of maximal locality. In this paper $B$ is defined by the same formula also for $N\ge3$ and used as a measure of locality. For $N=2$, $B$ is the denominator of the wavefunction itself. For $N=3$, $B$ is not the denominator of the solution. The possible peaks of the $N=3$ solution are the four planes of Section 3.3.

### 3.2 $N=2$

$P_{112}=0$ can be reached by an $O(2)$ rotation (the rotation by $\pi$ flips the sign of $P_{112}$, so it vanishes on the way). With $P_{111}=a$, $P_{122}=x$, $P_{222}=y$ on this gauge, $B=2x^2(x-a)^2$ (agreeing with eq. (3.14) of [NSS14]). All solutions of $\mathrm{Tri}(P)=\lambda P$ (experiment 1) are as follows.

- One point: $(a,x,y)=(1,0,0)$, $(0,0,1)$. $\lambda=\lVert P\rVert^2$, $B=0$.
- Two points of equal weight: $(\pm1,0,1)$, $(1,1,0)$. $\lambda=\lVert P\rVert^2/2$, $B=0$.
- Kernel of $\mathrm{Tri}$: $(1,-1,0)$ (the configuration of spin 3 only). $\lambda=0$, $B\neq0$.

Hence **for $N=2$, every fixed point of $\mathrm{Tri}$ with $\lambda\neq0$ lies on $B=0$** (Figure 2). There are 2 stationary points of $B$ on the sphere with $B\neq0$: the configuration of spin 3 only is the kernel of $\mathrm{Tri}$, and the configuration of spin 1 only is not a fixed point of $\mathrm{Tri}$.

![](results/figure_tri_and_canonical_tensor_model_claims_panel_N2_N3_wavefunction_denominator_and_U_star_plane_20261221_en_fig2.png)

*Figure 2: $B/\lVert P\rVert^4$ on the sphere of $N=2$ in the gauge $P_{112}=0$, with the fixed points (circles) and the kernel (squares) of $\mathrm{Tri}$. Dark: $B=0$.*

### 3.3 The $S_3$-invariant subspace for $N=3$

Section 4.1 of [NSS14] restricts the totally symmetric $P$ of $N=3$ to the subspace invariant under the permutations $S_3$ of the indices,
$$P_{aaa}=x_1,\quad P_{abb}=x_2,\quad P_{abc}=x_3\qquad(a,b,c\ \text{distinct}),$$
and obtains the general solution (4.15) of the Hamiltonian constraint without a cosmological constant. For the solution (4.11), a product of powers of four linear forms, it then lists the following four planes on which the wavefunction diverges (has a peak) depending on the signs of the powers $c_i$.

- $L_1$: $-x_1+3x_2-2x_3=0$. Configurations invariant under $SO(2)$ (eqs. (4.16)(4.17)).
- $L_2$: $x_1+6x_2+2x_3=0$. $Pvv=0$ with $v=(1,1,1)$ (Grassmann point, eq. (4.18)).
- $L_3$: $2x_2+x_3=0$.
- $L_4$: $-x_1+x_3=0$.

For $L_3$ and $L_4$, [NSS14] writes in the last paragraph of Section 4.1 that no kinematical characterization was found, and that they are probably more rooted in dynamics, similarly to $B(P)=0$ for $N=2$.

$\mathrm{Tri}$ maps this subspace into itself (by the $O(N)$ covariance of $\mathrm{Tri}$; checked in experiment 2). The fixed-point condition is that $(x_1,x_2,x_3)$ and the image under $\mathrm{Tri}$ are proportional, that is, all 2×2 minors vanish. This was triangularized by Gröbner bases on three projective branches and factorized over the rationals, giving all real solutions of $\mathrm{Tri}(P)=\lambda P$ (experiment 2). There are 7 projective solutions, one of which is the kernel of $\mathrm{Tri}$ ($\lambda=0$). The results are as follows.

| Fixed point $(x_1,x_2,x_3)$ | $\lambda/\lVert P\rVert^2$ | $B$ | On the planes | Multipliers in the subspace |
|---|---|---|---|---|
| $(1,1,1)$ (one point) | $1$ | $0$ | $L_1,L_4$ | $0,0$ |
| $(1,0,0)$ (3 points of equal weight) | $1/3$ | $0$ | $L_3$ | $1,0$ |
| $(1,2/5,-4/5)$ (3 points of equal weight) | $1/3$ | $0$ | $L_3$ | $1,0$ |
| $(1,-1/2,-1/8)$ | $1/6$ | $19683/2048$ | none | $(3\pm\sqrt{33})/2$ |
| $(0,0,1)$ | $1/6$ | $6$ | none | $(3\pm\sqrt{33})/2$ |
| $(1,(2t+1)/3,t)$, real root $t\approx-0.8772$ of $244t^3+339t^2+129t+17=0$ | about $-0.0276$ | about $29.6$ | $L_1$ | about $-27.07$, $-14.59$ |
| $(1,-1/2,1)$ | $0$ (kernel) | $729/8$ | $L_2,L_3,L_4$ | — |

The multipliers are the eigenvalues of $D\mathrm{Tri}/\lambda$ without the radial 3. The values of $B$ are at the coordinates as written in the table. The multipliers of the fixed point of the cubic are the roots of two cubics with the real root $t$ substituted (experiment 2 obtained the polynomial with rational coefficients after eliminating $t$ by a resultant, and checked it numerically to 40 digits). At this point $\lambda<0$, so $F$ maps $P$ to $-P$, and with the sign it has period 2.

Next, all real points of the subspace with $B=0$ were obtained from Gröbner bases of the system of $B$ and its gradient ($B$ is a sum of squares, so at a real zero the gradient also vanishes). The result is only the 3 points $(1,1,1)$, $(1,0,0)$, $(1,2/5,-4/5)$, and all 3 are fixed points of $\mathrm{Tri}$ with $\lambda\neq0$. Factorizing $B$ on the possible-peak planes gives

$$B|_{L_1}=\tfrac{27}{8}(x_1-x_2)^2(x_1^2-10x_1x_2+33x_2^2),\qquad B|_{L_2}=\tfrac{27}{8}(x_1^4+8x_1^3x_2-64x_1x_2^3+352x_2^4),$$
$$B|_{L_3}=18\,x_2^2(2x_1-5x_2)^2,\qquad B|_{L_4}=18\,(x_1-x_2)^4 .$$

The real zeros on $L_3$ are $(1,0,0)$ and $(1,2/5,-4/5)$; the real zero on $L_4$ and on $L_1$ is $(1,1,1)$; $L_2$ has no real zero.

**Proposition 3 ($N=3$, $S_3$-invariant subspace).** (i) There are exactly 3 real points with $B=0$, and all 3 are fixed points of $\mathrm{Tri}$ with $\lambda\neq0$. (ii) On the planes $L_3$ and $L_4$, which [NSS14] described as "rooted in dynamics", the real zeros of $B$ are exactly the fixed points of $\mathrm{Tri}$. (iii) Inside the subspace these 3 points are the only fixed points at which $F$ has no repelling direction (the multipliers are 0 or 1; 1 is neutral).

(ii) gives, for the two planes for which [NSS14] found no kinematical characterization, the characterization "the points of maximal locality on the plane are fixed points of the triangle contraction". The expectation of [NSS14] that likened $L_3$ and $L_4$ to $B(P)=0$ for $N=2$ takes a concrete form through $B$ of the same contraction formula and the fixed points of $\mathrm{Tri}$ at its zeros. However, most points on $L_3$ and $L_4$ have $B\neq0$; the planes themselves are not characterized by $B=0$. What can be said is that the points on these planes with $B=0$ are fixed points of $\mathrm{Tri}$ and nothing else.

![](results/figure_tri_and_canonical_tensor_model_claims_panel_N2_N3_wavefunction_denominator_and_U_star_plane_20261221_en_fig3.png)

*Figure 3: $B/\lVert P\rVert^4$ on the $S_3$-invariant subspace of $N=3$ (the projective plane shown as an orthographic view of a hemisphere), the four possible-peak planes of [NSS14], and the fixed points of $\mathrm{Tri}$. Red circles: fixed points with $B=0$; blue diamonds: fixed points with $B\neq0$; grey square: kernel.*

### 3.4 Saddles in the full space

What happens in the full space of totally symmetric tensors (10-dimensional for $N=3$) to the points that do not repel inside the subspace was checked (experiment 4 [C]). Exact factorization of $\det(D\mathrm{Tri}-m\lambda I)$ gives

- $(1,1,1)$: $m^7(m-3)(m-1)^2$. In the tangent directions, multiplier 0 in 7 directions and 1 in 2 (rotations); strongly attracting.
- $(1,0,0)$ and $(1,2/5,-4/5)$: $m(m-3)^3(m-1)^6$. A saddle with multiplier 3 in the two directions of differences of weights (agreeing with Corollary 2). There are 6 directions with multiplier 1, of which 3 are rotations of $O(3)$; the other 3 were not studied.
- The 2 points with $B\neq0$: $(m-3)(m-1)^3(m^2-3m-6)^3$. Three directions with multiplier $(3+\sqrt{33})/2\approx4.37$; repelling.

Inside the subspace fixed by the symmetry there is no repelling direction (for the 3 points of equal weight this includes one neutral direction with multiplier 1), and in the full space they are saddles. This is the same shape as the 54-dimensional crystal $U^*$ of the previous paper [K1]. On the totally symmetric side, $\mathrm{Tri}$ attracts strongly to the configuration of a single point (rank 1).

---

## 4. Main result B: the crystal $U^*$ and the 2005 ansatz

Eqs. (22)(23) of Sasakura [S05b] split the index set into the indices of a representation $R$ and the indices of the generators of a group $G$, and place a solution of the form
$$C_{iBC}=k\,(J_i)_{BC}\qquad(i\ \text{on the side of}\ G,\ B,C\ \text{on the side of}\ R,\ \text{all others } 0).$$
The 54-dimensional crystal $U^*$ of the previous paper [K1] is built by splitting the index set into the adjoint of $\mathfrak{su}(5)$ (24) and three copies of the 10-dimensional real form of $\mathbf5\oplus\bar{\mathbf5}$ (30). In the integer basis of experiment 11 of the previous paper, $U_0=-3B_f+5(B_{11}+B_{22}+B_{33})$, where $B_f$ is the block of structure constants and $B_{cc}$ is the total antisymmetrization of the generator block $-R_{10}(g_a)$ on copy $c$. Importing the program of experiment 11 of the previous paper, the following were checked in the same integer basis (experiment 3).

1. The (adjoint, copy $c$, copy $c$) components of $B_{cc}$ are exactly $k(J_a)_{BC}$ of the form of [S05b].
2. The form of [S05b] placed as it is (not antisymmetrized, one copy, no structure constants) gives $\mathrm{Tri}(C)=0$. In the loop of $\mathrm{Tri}$ the third index of $C_{ipq}$ enters the first index of the next $C_{qjr}$, but in this form the first index has values only on the group side and the third only on the representation side, so the loop does not close. The solution of [S05b] solves the equation of motion of [S05b] (eq. (24)), not the fixed-point equation of $\mathrm{Tri}$.
3. The antisymmetrized generator block alone ($\sum_cB_{cc}$) is not an eigenvector of $\mathrm{Tri}$ (the squared cosine of the angle between $\mathrm{Tri}(T)$ and $T$ is $1/126$).
4. On the plane $xB_f+y\sum_cB_{cc}$, $\mathrm{Tri}$ maps the plane into itself (the residual outside the plane is exactly 0). The components of the image are $-8(5x^3+3y^3)$ along $B_f$ and $-\tfrac85y^2(25x-y)$ along $\sum_cB_{cc}$, and the fixed-point condition is
$$y\,(5x+3y)\,(5x^2-8xy+5y^2)=0 .$$
$5x^2-8xy+5y^2$ has no real zero, so the only real fixed points are $(x:y)=(1:0)$ (the pure Lie algebra) and $(-3:5)$ ($U^*$).

**Proposition 4.** $U^*$ is one of the "solutions built from invariant tensors of Lie groups" of [S05a]; it becomes a fixed point of $\mathrm{Tri}$ when the generator block of [S05b] is totally antisymmetrized and mixed with the block of structure constants in the ratio $-3:5$. Inside the plane $xB_f+y\sum_cB_{cc}$, apart from the pure Lie algebra, it is the only real fixed point.

![](results/figure_tri_and_canonical_tensor_model_claims_panel_N2_N3_wavefunction_denominator_and_U_star_plane_20261221_en_fig4.png)

*Figure 4: On the plane $xB_f+y\sum_cB_{cc}$, the sine of the angle between $T$ and $\mathrm{Tri}(T)$ (orthonormal coordinates). The directions where it vanishes are the fixed points of $\mathrm{Tri}$.*

---

## 5. Points where answers to open problems of earlier work are given on the side of the iteration of Tri

Each item pairs an open problem written in Sasakura's papers with the result of this paper or the previous papers. All are answers within the system of the iteration of Tri.

**5.1 Are symmetries selected?** The conclusion of [S05a] asks how many of the solutions are Lie-group symmetric and writes that, if most are, this would explain "the origin of symmetries in this world". The conclusion of [S13b] writes that it would be interesting to study whether symmetries are preferred. On the other hand, [S09a] states that symmetric configurations have zero volume in the configuration space and can practically be ignored. Proposition 11.1 of the previous paper [K1] showed that the 54-dimensional crystal $U^*$, a saddle-type singularity in the full space, is locally attracting inside the invariant subspace obtained by requiring a symmetry that acts irreducibly on the three copies together with $\mathfrak{su}(5)$. The characteristic polynomial of $D\mathrm{Tri}(U^*)/\lambda$ on that subspace is $(x-3)(x+21/8)(x-33/16)^8$, obtained exactly over the rationals. Section 3.4 of this paper showed that the same shape (not repelling inside the subspace, a saddle in the full space) appears on the totally symmetric side as well. Symmetric configurations of zero volume are selected by the condition of attraction.

**5.2 Stability of symmetric fixed points.** In Section 4 of [S13a], group-symmetric configurations are fixed points of the classical flow of the canonical tensor model, but their stability is not analyzed. [S07a, S08] take the action $S=W^2$, so the solutions are stable by construction, and stability itself is not asked. The previous paper [K1] gave the stability of the crystals exactly by the multipliers of the map: a saddle with unstable directions in the full space, attracting inside the invariant subspace, and attraction opening in windows of the damping $\kappa$ (thresholds $3/4$, $16/29$, $210/401$, …).

**5.3 Principle to choose the action.** [S07a, S08, S09b, S12b, ST19] list as an open problem that actions with Gaussian solutions are complicated and unnatural and that there is no principle to choose the action. The author's system does not choose an action. Only $\mathrm{Tri}$ is placed, and the state itself acts as the rule. All the results of the previous papers come from this single map.

**5.4 The antisymmetric side.** [S06], [S07a], Section IV of [S11a] and Section 7 of [S12a] aim at gravity, restrict to totally symmetric tensors, and set the antisymmetric part aside "to simplify the analysis". The results of the previous paper [K1] are on the side of the structure constants of Lie algebras ($\Lambda^3$); the crystals and their multipliers were obtained exactly on the antisymmetric side.

**5.5 Size and exactness of the computations.** In [S06, S07a, S08], $L=2$ to $10$ was the limit set by computing resources, and 4 dimensions were run in single precision. The author ran the iteration for a long time with arrays of $N=64$ and $512$ [K2, K3, K4] and obtained the multipliers and stability of fixed points exactly with rationals and integers [K1, K3].

**5.6 Oscillation and time.** The conclusion of [S13b] points out that the wavefunction of $N=2$ has no oscillation, and writes that time is measured by counting oscillations and a theory without oscillation should be discarded. The conclusion of [CSS16] writes that the equation of motion is first order in time and that it is not known how to realize the propagation of waves. The iteration of $\mathrm{Tri}$ contains oscillation. The state with the 2×2×2 sign array laid on every block flips its signs back and forth every 2 steps [K3]. With a seed added, a beat of long period appears whose product of the period and the seed strength is nearly constant (about 120) [K4].

**5.7 Reading space from a tensor.** Section 5 of [S05a] writes that the spectrum of a Laplacian could not be obtained from the solutions and the solutions could not be read as a space. [K4] read, from the packed state without a seed, 8 harmonics of orders 0 to 7 and a base wave over the whole, and showed a way to read an equally spaced lattice by phase differences. The structure of the harmonics was checked exactly with integers. Reading it as a lattice is a hypothesis and needs verification.

---

## 6. Things learned: points shown in Sasakura's papers that the author had not noticed

- **Fixed points of $\mathrm{Tri}$ can be built in general from invariant tensors of Lie groups** [S05a, Section 3]. The author's crystals (structure constants of Lie algebras, the multiplication table of the octonions, $U^*$) are examples of this construction (Section 4).
- **Multipliers of the map around a fixed point** [S10, Section 4]. The eigenvalues of the linearization of the renormalization map ($3$ for $K=0$, $1$ for $K=2$, $(3/5)^{3/2}$ for $K=3$, …) were obtained for the Gaussian fixed point. Studying fixed points by the multipliers of the map was done first by Sasakura. The 3 for $K=0$ is the radial multiplier and has the same origin as the factor $(x-3)$ of the characteristic polynomial of the previous paper.
- **Non-associativity is physically necessary** [S11a, footnote 34]. A finite associative algebra reduces to a matrix algebra (Wedderburn's theorem). This fits the author's starting point of the octonions (non-associative).
- **If commutative and associative, it is only a collection of independent points** [S12b, eq. (2.20)]. This is another face of the same fact as "on $B=0$, $\mathrm{Tri}$ cubes the weight of each point" of Proposition 1(c).
- **A cyclically symmetric real tensor is the sum of a totally symmetric and a totally antisymmetric one**, with the same degrees of freedom as a complex generalized Hermitian tensor [S11a, eqs. (1)–(5)]. The author's antisymmetric crystals lie within this frame.
- **Restricting to a subspace invariant under a symmetry makes the problem exactly solvable** [NSS14, Section 4]. This is the same procedure as the restriction to the $\mathfrak{su}(5)$-invariant subspace to obtain the characteristic polynomial in the previous paper, and as Section 3.3 of this paper.
- **The metric can be read as the second moment of the tensor** [SS15, eq. (36); CSS16, eq. (31)]. Formulas for reading the metric from a local totally symmetric tensor are given explicitly.
- **Vector and matrix models do not give gravity, and three indices is the minimum. The Euclidean signature is inconsistent** [S11b].
- **Peaks of high symmetry are high but few, and peaks of low symmetry are low but many** (competition between height and number) [ST19, Section 7; S20a].
- **The beginning of the universe is a process of discarding asymmetric configurations** [S21].

---

## 7. Open problems

### 7.1 Open problems common to both

- The procedure to read space-time from a tensor. Sasakura: rank decomposition and persistent homology [KOS18], the second moment [SS15, CSS16]. The author: phase differences and harmonics [K4].
- The treatment of time. On Sasakura's side, the flow is first order in time and second-order phenomena such as the propagation of waves are missing [CSS16]. On the author's side, there are the steps of the iteration, and the scale of the direction of development needs a seed [K4].
- Whether symmetric configurations dominate at large $N$.
- The origin of gauge symmetries. The conclusion of [NSS14] touches on "why the universe is a uniform space-time with various gauge symmetries". The author [K1] treats them as symmetries required by attraction.

### 7.2 Open problems noticed from Sasakura's papers

- Is the author's crystal one of the peaks of the wavefunction of the canonical tensor model? This has to be asked in the generalized Hermitian model including the antisymmetric side [S11b].
- For $N=3$, the relation between $B=0$ and the fixed points of $\mathrm{Tri}$ outside the $S_3$-invariant subspace has not been studied. For $N\ge4$ there is no exact wavefunction. It is also unknown what the fixed points with $B\neq0$ (3 in the subspace of $N=3$) correspond to in the wavefunction.
- On the totally symmetric side, $\mathrm{Tri}$ attracts strongly to the configuration of a single point (rank 1). In the classical solution of [KOS18], the rank-1 configuration corresponds to the birth of the universe. The relation between the two has not been studied.
- What happens when the metric is read from the author's states with the second moment of [SS15, CSS16]?
- The relation between the critical dimension $d=6$ of [CSS16] and the author's reading of 2×2×2 and three directions.
- Comparing the competition between height and number [ST19, S20a] with the windows of attraction of $\mathrm{Tri}$ (thresholds of $\kappa$).

### 7.3 Hypothesis and what would refute it

The exact results of this paper are for $N=2$, for the $S_3$-invariant subspace of $N=3$, and for the plane of the 54-dimensional crystal. From them the following hypothesis is put forward.

**Hypothesis.** The fixed points of $\mathrm{Tri}$ at which $F$ does not repel inside a subspace invariant under a symmetry are limited to points on $B=0$ (configurations of maximal locality).

In the subspace of $N=3$, Proposition 3(iii) shows this. The hypothesis is refuted if, for larger $N$ or in the subspace of another symmetry, a fixed point with $B\neq0$ and no repelling direction is found.

### 7.4 Incomplete points

- Proposition 3 is limited to the $S_3$-invariant subspace of $N=3$. Not all fixed points of $\mathrm{Tri}$ in the full space of $N=3$ have been counted.
- Of the 6 directions with multiplier 1 in Section 3.4, 3 have not been identified. The same holds for the direction with multiplier 1 inside the subspace (the 3 points of equal weight). The rotations commuting with the permutations of $S_3$ are finite in number (the permutation representation is the sum of irreducible representations of dimensions 1 and 2, and on each only $\pm1$ is allowed), so this direction is not a rotation.
- $B$ for $N=3$ is a measure of locality defined by the same contraction formula as the denominator for $N=2$; it is not a quantity in the $N=3$ solutions (4.11)(4.15). Whether the coincidence of the peak planes of the $N=3$ solution with the points of $B=0$ follows from the structure of the solution has not been shown.
- Whether the wavefunction actually diverges depends on the coefficients of the solution of [NSS14] (the signs of $c_i$). What this paper can say is limited to the relation with "planes on which it may diverge".
- The comparison in Section 4 is limited to the plane $xB_f+y\sum_cB_{cc}$. The list of fixed points in the whole 10-dimensional invariant subspace of the previous paper has not been obtained.

---

## 8. List of all computations

All are exact symbolic, rational or integer computations; no random numbers, no normalization, and no decision by floating point. Floating point was used only to evaluate the grids of the figures and for the auxiliary check of experiment 2 (multipliers to 40 digits).

| Experiment | Content | Result | Used? |
|---|---|---|---|
| 1 | (a)(b)(c) of Proposition 1 ($N=2,3$), the fixed points of $N=2$ and the stationary points of $B$ | All hold. For $N=2$ every fixed point with $\lambda\neq0$ has $B=0$ | Used (Section 3.2) |
| 2 | Fixed points, possible-peak planes, points with $B=0$ and multipliers in the $S_3$-invariant subspace of $N=3$ | 7 real solutions (1 of them the kernel); the 3 points with $B=0$ are all fixed points | Used (Section 3.3) |
| 2' (first version) | The same fixed points by `sympy.solve` and rationalization of approximations | Radical solutions were rewritten by approximations, and 3 spurious solutions with nonzero residuals were mixed in | Not used; replaced by the version with Gröbner bases |
| 3 | Comparison of the crystal $U^*$ with the form of [S05b] | The form itself is in the kernel. Only 2 fixed points on the plane | Used (Section 4) |
| 4 | Proposition 1 for $N=4$, the antisymmetric side, multipliers of the fixed points of $N=3$ in the full space | All hold. The points of equal weight are saddles with multiplier 3 in the full space | Used (Sections 2.3, 3.4) |
| Bibliography | Bibliographic data of the 25 external papers from INSPIRE-HEP | All 25 obtained | Used (references) |

---

## 9. Reproduction

Run the following programs of this folder in order. The outputs are the txt and png files of the same names under `results/`.

- `exp01_wavefunction_denominator_B_ring_minus_tetrahedron_stationary_equation_vs_tri_fixed_point_equation_exact_symbolic_N2_N3_20261221.py`
- `exp02_tri_fixed_points_on_S3_invariant_subspace_N3_vs_wavefunction_singular_planes_of_1410_2683_exact_symbolic_20261221.py`
- `exp03_crystal_U_star_vs_sasakura_2005_ansatz_generators_on_representation_plus_structure_constants_exact_integer_20261221.py` (imports the program of experiment 11 of the previous paper)
- `exp04_identities_ring_minus_tetra_general_N_symmetric_N4_and_antisymmetric_side_and_full_space_multipliers_of_N3_fixed_points_exact_20261221.py`
- `figure_tri_and_canonical_tensor_model_claims_panel_N2_N3_wavefunction_denominator_and_U_star_plane_20261221.py` (with the argument `en` it writes the English figures, in which only the text is in English)
- `fetch_bibliography_from_inspire_for_cited_sasakura_papers_20261221.py`

Used: Python 3.11, sympy 1.14, numpy 2.4, matplotlib 3.10, mpmath 1.3.

---

## Acknowledgments

The author thanks the moderator of Hexagon, who, in the course of the review of the previous paper, encouraged the author to read the earlier work on tensor models.

---

## References

### External papers

- [S05a] N. Sasakura, "An invariant approach to dynamical fuzzy spaces with a three-index variable", Mod. Phys. Lett. A 21, 1017 (2006), doi:10.1142/S0217732306020329, arXiv:hep-th/0506192.
- [S05b] N. Sasakura, "An invariant approach to dynamical fuzzy spaces with a three-index variable: Euclidean models", Bulg. J. Phys. 33(s1), 457 (2006), arXiv:hep-th/0511154.
- [S06] N. Sasakura, "Tensor model and dynamical generation of commutative nonassociative fuzzy spaces", Class. Quant. Grav. 23, 5397 (2006), doi:10.1088/0264-9381/23/17/017, arXiv:hep-th/0606066.
- [S07a] N. Sasakura, "The fluctuation spectra around a Gaussian classical solution of a tensor model and the general relativity", Int. J. Mod. Phys. A 23, 693 (2008), doi:10.1142/S0217751X08038536, arXiv:0706.1618.
- [S07b] N. Sasakura, "The lowest modes around Gaussian solutions of tensor models and the general relativity", Int. J. Mod. Phys. A 23, 3863 (2008), doi:10.1142/S0217751X0804130X, arXiv:0710.0696.
- [S08] N. Sasakura, "Emergent general relativity on fuzzy spaces from tensor models", Prog. Theor. Phys. 119, 1029 (2008), doi:10.1143/PTP.119.1029, arXiv:0803.1717.
- [S09a] N. Sasakura, "Gauge fixing in the tensor model and emergence of local gauge symmetries", Prog. Theor. Phys. 122, 309 (2009), doi:10.1143/PTP.122.309, arXiv:0904.0046.
- [S09b] N. Sasakura, "Emergent general relativity in the tensor models possessing Gaussian classical solutions", AIP Conf. Proc. 1243, 76 (2010), doi:10.1063/1.3460182, arXiv:0911.1170.
- [S10] N. Sasakura, "A renormalization procedure for tensor models and scalar-tensor theories of gravity", Int. J. Mod. Phys. A 25, 4475 (2010), doi:10.1142/S0217751X10050433, arXiv:1005.3088.
- [S11a] N. Sasakura, "Tensor models and 3-ary algebras", J. Math. Phys. 52, 103510 (2011), doi:10.1063/1.3654028, arXiv:1104.1463.
- [S11b] N. Sasakura, "Canonical tensor models with local time", Int. J. Mod. Phys. A 27, 1250020 (2012), doi:10.1142/S0217751X12500200, arXiv:1111.2790.
- [S12a] N. Sasakura, "Uniqueness of canonical tensor model with local time", Int. J. Mod. Phys. A 27, 1250096 (2012), doi:10.1142/S0217751X12500960, arXiv:1203.0421.
- [S12b] N. Sasakura, "Fuzzy spaces from tensor models, cyclicity condition, and n-ary algebras", PoS CORFU2011, 059 (2011), doi:10.22323/1.155.0059, arXiv:1203.6170.
- [S13a] N. Sasakura, "A canonical rank-three tensor model with a scaling constraint", Int. J. Mod. Phys. A 28, 1350030 (2013), doi:10.1142/S0217751X13500309, arXiv:1302.1656.
- [S13b] N. Sasakura, "Quantum canonical tensor model and an exact wave function", Int. J. Mod. Phys. A 28, 1350111 (2013), doi:10.1142/S0217751X1350111X, arXiv:1305.6389.
- [NSS14] G. Narain, N. Sasakura, Y. Sato, "Physical states in the canonical tensor model from the perspective of random tensor networks", JHEP 01, 010 (2015), doi:10.1007/JHEP01(2015)010, arXiv:1410.2683.
- [SS15] N. Sasakura, Y. Sato, "Constraint algebra of general relativity from a formal continuum limit of canonical tensor model", JHEP 10, 109 (2015), doi:10.1007/JHEP10(2015)109, arXiv:1506.04872.
- [CSS16] H. Chen, N. Sasakura, Y. Sato, "Equation of motion of canonical tensor model and Hamilton-Jacobi equation of general relativity", Phys. Rev. D 95, 066008 (2017), doi:10.1103/PhysRevD.95.066008, arXiv:1609.01946.
- [OS17a] D. Obster, N. Sasakura, "Symmetric configurations highlighted by collective quantum coherence", Eur. Phys. J. C 77, 783 (2017), doi:10.1140/epjc/s10052-017-5355-y, arXiv:1704.02113.
- [OS17b] D. Obster, N. Sasakura, "Emergent symmetries in the canonical tensor model", PTEP 2018, 043A01 (2018), doi:10.1093/ptep/pty038, arXiv:1710.07449.
- [KOS18] T. Kawano, D. Obster, N. Sasakura, "Canonical tensor model through data analysis: Dimensions, topologies, and geometries", Phys. Rev. D 97, 124061 (2018), doi:10.1103/PhysRevD.97.124061, arXiv:1805.04800.
- [ST19] N. Sasakura, S. Takeuchi, "Numerical and analytical analyses of a matrix model with non-pairwise contracted indices", Eur. Phys. J. C 80, 118 (2020), doi:10.1140/epjc/s10052-019-7591-9, arXiv:1907.06137.
- [S20a] N. Sasakura, "Numerical and analytical studies of a matrix model with non-pairwise contracted indices", PoS CORFU2019, 192 (2020), doi:10.22323/1.376.0192, arXiv:2004.07419.
- [S21] N. Sasakura, "Phase profile of the wave function of canonical tensor model and emergence of large space-times", Int. J. Mod. Phys. A 36, 2150222 (2021), doi:10.1142/S0217751X21502225, arXiv:2104.11845.
- [KS21] T. Kawano, N. Sasakura, "Emergence of Lie group symmetric classical spacetimes in the canonical tensor model", PTEP 2022, 043A01 (2022), doi:10.1093/ptep/ptac045, arXiv:2109.09896.

The bibliographic data were obtained from INSPIRE-HEP. The year in each key is the year of the arXiv posting and may differ from the year of the journal.

### The author's papers

- [K1] N. Kihara, "Symmetry Required by Attraction: Saddle-Type Singularities of the Triangle-Loop Tensor Map and the Necessary Junction of Lie Theory, the Golden Field and the Octonions", Zenodo, v1.5 (2026), doi:10.5281/zenodo.25466554 (Concept DOI 10.5281/zenodo.24734461); Hexagon, hexagon:2612.00191; XSci, doi:10.66977/xsci.2612.001g.
- [K2] N. Kihara, "Numerical Experiment of Adding a Seed to Every State at Every Step in the Triangle-Loop Product of a 3D Cubic Array", Zenodo, v1.3 (2026), doi:10.5281/zenodo.25467178 (Concept DOI 10.5281/zenodo.25260553); XSci, doi:10.66977/xsci.2612.001i.
- [K3] N. Kihara, "An Initial Value Usable as a Base Point in the Triangle-Loop Product of a 3D Cubic Array", Zenodo, v1.3 (2026), doi:10.5281/zenodo.25467177 (Concept DOI 10.5281/zenodo.25323242); XSci, doi:10.66977/xsci.2612.001h.
- [K4] N. Kihara, "Localized Harmonic Structure and Base Wave in the Seedless State of the Triangle-Loop Product of a 3D Cubic Array", Zenodo, v1.2 (2026), doi:10.5281/zenodo.25467179 (Concept DOI 10.5281/zenodo.25454507); XSci, doi:10.66977/xsci.2612.001j.
