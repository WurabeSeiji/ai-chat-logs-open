# Iteration of the Triangle-Loop Product Tri and Tensor Models
## ― Tri in the Denominator of the Wavefunction of the Canonical Tensor Model, and the Crystal $U^*$ and the 2005 Ansatz ―

**Author**: Noriaki Kihara (WF System Co., Ltd.)
**ORCID**: 0009-0004-6753-4020
**Date**: 22 December 2026 (v1.3); v1.0 to v1.2 on the same day
**Version DOI**: [10.5281/zenodo.25508874](https://doi.org/10.5281/zenodo.25508874) (v1.3); v1.2 is [10.5281/zenodo.25507132](https://doi.org/10.5281/zenodo.25507132), v1.1 is [10.5281/zenodo.25504073](https://doi.org/10.5281/zenodo.25504073), v1.0 is [10.5281/zenodo.25495030](https://doi.org/10.5281/zenodo.25495030)
**Concept DOI**: [10.5281/zenodo.25495029](https://doi.org/10.5281/zenodo.25495029) (common to all versions)
**License**: CC BY 4.0
**Scope**: This paper checks by exact computation, and organizes, the relation between the author's work on the iteration of the triangle-loop product $\mathrm{Tri}$ [K1–K4] and the work of Sasakura and collaborators on tensor models and the canonical tensor model [S05a–KS21].
**Repository**: `https://github.com/WurabeSeiji/ai-chat-logs-open`, folder `次元の生成構造/Tri写像と正準テンソル模型の接続_笹倉論文の精読_20261221/`
**Note on the language**: This is a translation of the Japanese version, which is the original. Both are in the same deposit.

**Record of changes**: The responses to the AI reviews received after publishing v1.0 to v1.2 on XSci are given in Appendix A (v1.1), Appendix B (v1.2) and Appendix C (v1.3). In v1.3, Proposition 5, which holds for general $N$, was added (the rank-1 configuration maximizes $\lambda/\lVert P\rVert^2$, and states close to it converge), and the definition of the basis in Section 4 was rewritten.

---

## Abstract

In the system that repeatedly applies the triangle-loop product $\mathrm{Tri}(T)_{ijk}=\sum_{p,q,r}T_{ipq}T_{qjr}T_{rpk}$ to a real array $T$ with three indices, the state and the rule are one and the same array. The author has studied this system [K1–K4]. When the references of the previous paper [K1] were examined again, the author realized that a series of works by Sasakura is extremely close to it. In 2005 Sasakura wrote down an equation of motion of the same form as $\mathrm{Tri}(C)=\lambda C$ and built solutions from invariant tensors of Lie groups [S05a]; in 2007 and 2010 he proposed the same triangle contraction as one step of renormalization [S07b, S10]. He then moved to the canonical tensor model and showed that its wavefunction has peaks at Lie-group symmetric configurations. This paper reads 33 of Sasakura's papers closely and organizes the relation again (the 26 cited in the text are listed in the references).

First, the scope. What this paper shows is an algebraic relation between a quantity that appears in the wavefunction of the canonical tensor model and the fixed points of $\mathrm{Tri}$. It does not show what the iteration of $\mathrm{Tri}$ corresponds to in the dynamics of the canonical tensor model (the constraints and the flow). The exact new results are for the multipliers of the fixed points with $B=0$ and the maximality of the rank-1 configuration for general $N$, for $N=2$, for the $S_3$-invariant subspace of $N=3$, and for the plane of the 54-dimensional crystal.

There are three claims. Whether each claim is a new result or a known one, and over what range it was checked, is summarized in the table at the end of Section 1.

**(1) The generating function of Tri is inside the denominator of the wavefunction of the canonical tensor model.** For a totally symmetric $P$, set $M^{(a)}_{bc}=P_{abc}$. The denominator of the $N=2$ solution of Narain, Sasakura and Sato [NSS14], $B=\mathrm{ring}-\mathrm{tetra}=\tfrac12\sum_{a,b}\lVert[M^{(a)},M^{(b)}]\rVert^2$ ("ring invariant − tetrahedral invariant"), is exactly twice the denominator of eqs. (74)(75) of Sasakura [S13b]. $B$ is the denominator of the wavefunction for the $N=2$ solution; for $N\ge3$ it is used as a quantity defined by the same formula. These two forms, and the fact that at the zeros all $M^{(a)}$ commute and are diagonalized simultaneously, are written in [S13b]. What this paper points out is that the tetrahedral invariant is $\langle P,\mathrm{Tri}(P)\rangle$ and its gradient is $4\,\mathrm{Tri}(P)$ (Proposition 2.3(3) of the previous paper [K1]); that is, the generating function of $\mathrm{Tri}$ is inside the denominator. The set $B=0$ is the set of orthogonally decomposable tensors ([BDHR17]), and on it $\mathrm{Tri}$ cubes the weight of each point. This paper obtained, for general $N$, the multipliers in the full space of totally symmetric tensors of the fixed points on $B=0$ (collections of points whose weights have equal absolute values). The configuration of a single point (rank 1) has no repelling direction, and a configuration of 2 or more points is a saddle that repels in directions with multiplier 3. Moreover, for every $N$, every fixed point $\mathrm{Tri}(P)=\lambda P$ satisfies $\lambda\le\lVert P\rVert^2$, with equality only for the rank-1 configuration, and an iteration started close to a rank-1 configuration converges to a rank-1 configuration. Within the range where all fixed points were found: for $N=2$, every fixed point with $\lambda\neq0$ lies on $B=0$, and up to rotation there are 2 classes. In the $S_3$-invariant subspace of $N=3$ (Section 4 of [NSS14]), the fixed points with $\lambda\neq0$ form 4 classes up to $O(3)$ (2 classes with $B=0$, 2 classes with $B\neq0$); unlike $N=2$, there are fixed points outside $B=0$. Among these 4 classes, the only one with no repelling direction in the full space is the rank-1 configuration.

**(2) The crystal $U^*$ is built from the 2005 ansatz.** The 2005 ansatz $C_{iBC}=k(J_i)_{BC}$ [S05b], placed as it is, gives $\mathrm{Tri}(C)=0$. For $\mathfrak{su}(5)$ and three copies of its representation, on the plane spanned by the totally antisymmetrized block of this ansatz and the block of structure constants, $\mathrm{Tri}$ has only 2 real fixed points. They are the pure Lie algebra and the 54-dimensional crystal $U^*$ of the previous paper (ratio $-3:5$ in the integer basis of the previous paper, $-1:\sqrt5$ in orthonormal coordinates).

**(3) For some of the points left as open problems in the earlier work, corresponding results on the side of the iteration of Tri are given.** Whether symmetries are selected, the stability of symmetric fixed points, the principle to choose the action, the antisymmetric side, oscillation, and reading a solution as a space. All of them are results in a different system, the iteration of Tri; they are not answers within the canonical tensor model.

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

1. The results newly shown here (Sections 3 and 4), and the points left as open problems in Sasakura's work to which results on the side of the iteration of Tri are made to correspond (Section 5). These are the claims of this paper. In Sections 3 and 4, what is shown exactly (propositions and corollaries), interpretations that borrow the reading of earlier work (such as “locality”), and the hypothesis (Section 7.3) are written separately.
2. Points shown in Sasakura's papers that the author had not noticed (Section 6).
3. Open problems common to both, and open problems noticed from Sasakura's papers (Section 7).

### Status of the claims

The statements of this paper are divided into known results, remarks of this paper, new results of this paper, correspondences and the hypothesis, and are shown together with the range over which they were checked.

| | Content | Status | Range checked | Section |
|---|---|---|---|---|
| 1 | Writing the denominator as “ring − tetrahedron” and as the sum of squares of commutators; simultaneous diagonalization of the $M^{(a)}$ at the zeros | Known [S13b] | As the denominator for $N=2$. The identities for general $N$ | 2.3 |
| 2 | Equivalence of $B=0$ and orthogonal decomposability | Known [BDHR17] | General $N$ | 2.3 |
| 3 | $\nabla\,\mathrm{tetra}=4\,\mathrm{Tri}$ | Known (previous paper [K1]) | General $N$ | 2.3 |
| 4 | The generating function of $\mathrm{Tri}$ is inside the denominator; on $B=0$, $\mathrm{Tri}$ cubes the weights | Remark of this paper (the proof is short) | General $N$ | 2.3 |
| 5 | Multipliers in the full space of the fixed points with $B=0$ (rank 1 does not repel; 2 or more points form a saddle with multiplier 3) | New result of this paper | General $N$ (proved by hand, exact computation for $N\le4$) | 2.3 |
| 6 | At a fixed point $\lambda\le\lVert P\rVert^2$, with equality only for rank 1; states close to rank 1 converge to rank 1 | New result of this paper (the argument for the inequality follows a point raised in a review) | General $N$ (proved by hand; the identity by exact computation for $N\le4$) | 2.4 |
| 7 | For $N=2$, all fixed points with $\lambda\neq0$ lie on $B=0$ | New result of this paper | $N=2$ (that all solutions were found relies on `sympy.solve`) | 3.2 |
| 8 | Classification of the fixed points in the $S_3$-invariant subspace of $N=3$ (4 classes under $O(3)$) and their multipliers | New result of this paper | $S_3$-invariant subspace (3 variables, Gröbner bases) | 3.3, 3.4 |
| 9 | The only fixed points of $\mathrm{Tri}$ on the plane are the pure Lie algebra and $U^*$ | New result of this paper | $\mathfrak{su}(5)$, three copies, 2-dimensional plane | 4 |
| 10 | Correspondence between open problems of earlier work and results on the side of the iteration of $\mathrm{Tri}$ | Correspondence (not answers) | — | 5 |
| 11 | The only fixed points with no repelling direction in the full space are rank-1 configurations | Hypothesis | All fixed points of $N=2$; the $S_3$-invariant fixed points of $N=3$ | 7.3 |

---

## 2. Notation and identities

### 2.1 Correspondence of notation

$\mathrm{Tri}$ of this paper and the triangle contractions in Sasakura's papers correspond as follows.

- $D_{abc}$ of eq. (4.6) of [S05a], the $g_2$ term of the equation of motion of [S06], $H$ of [S07a], $H_{abc}=C_{ad}{}^{e}C_{be}{}^{f}C_{cf}{}^{d}$ of eq. (17) of [S07b], and $R(C)_{abc}=C_{ade}C_{bdf}C_{cef}$ of eq. (7) of [S10]. On totally symmetric tensors all of them have the same value as $\mathrm{Tri}$; only the order of the indices differs. On totally antisymmetric tensors, $R=-\mathrm{Tri}$ [K1, Section 2.5].
- $I=HHH$ of [S07a] is the contraction of $\mathrm{Tri}$ applied twice.
- The equation of motion $W=C-(K^{-2/9})^3\cdot H=0$ of [S07b] is the fixed-point equation of $\mathrm{Tri}$ with a different normalization.

Let the normalized map be $F(T)=\mathrm{Tri}(T)/\lVert\mathrm{Tri}(T)\rVert$. If $\mathrm{Tri}(T^*)=\lambda T^*$ ($\lambda\neq0$, $\lVert T^*\rVert=1$), then $F(T^*)=\mathrm{sgn}(\lambda)\,T^*$: if $\lambda>0$, $T^*$ is a fixed point of $F$, and if $\lambda<0$, it is a point of period 2 including the sign (in both cases it is a fixed point of the map on directions only, $[T]\mapsto[F(T)]$). In this paper a “fixed point of $\mathrm{Tri}$” means a solution of $\mathrm{Tri}(T^*)=\lambda T^*$; $\lambda=0$ (the kernel of $\mathrm{Tri}$) is not included. The multipliers of $F$ in the tangent directions are the eigenvalues of $D\mathrm{Tri}(T^*)/\lambda$ without the radial 3 (which comes from $\mathrm{Tri}$ being homogeneous of degree 3). To be precise, these are the multipliers of the map on directions, $[T]\mapsto[F(T)]$. The derivative of $F$ itself is $\mathrm{sgn}(\lambda)$ times this, so at points with $\lambda<0$ the sign is reversed. All values in the tables and the text of this paper are eigenvalues of $D\mathrm{Tri}(T^*)/\lambda$. The absolute values are the same, so the decision whether a direction repels does not change. In this paper "multiplier" is used in this sense, and a direction whose multiplier has absolute value greater than 1 is called a “repelling direction”. In a direction with multiplier exactly 1 (neutral), the stability is not determined by the linearization alone.

**Lemma ($O(N)$ covariance).** Let an orthogonal matrix $O$ act by $(O\cdot P)_{ijk}=\sum O_{ia}O_{jb}O_{kc}P_{abc}$. Then $\mathrm{Tri}(O\cdot P)=O\cdot\mathrm{Tri}(P)$, and $\lVert P\rVert$ and $\mathrm{tetra}$, $\mathrm{ring}$ and $B$ of Section 2.2 do not change. This is because the contractions in $\mathrm{Tri}$ and in the invariants are all sums over pairs of indices, and $O$ cancels by $\sum_aO_{ai}O_{aj}=\delta_{ij}$. Hence the fixed points of $\mathrm{Tri}$ appear in whole $O(N)$ orbits, and points in the same orbit have equal $\lambda/\lVert P\rVert^2$, $B/\lVert P\rVert^4$ and multipliers. $O=-I$ maps $P$ to $-P$. In this paper, fixed points are counted projectively (nonzero constant multiples are identified), and what remains after further identifying points related by $O(N)$ is called a “class” (up to v1.1, fixed points were counted without this identification).

### 2.2 The tetrahedral invariant and the ring invariant

Let $P$ be a real array with three indices and $M^{(a)}_{bc}=P_{abc}$ ($a=1,\dots,N$) be $N$ matrices.

$$\mathrm{tetra}(P)=\sum P_{ijk}P_{ipq}P_{qjr}P_{rpk}=\langle P,\mathrm{Tri}(P)\rangle,\qquad \mathrm{ring}(P)=\mathrm{Tr}\,K^2,\quad K_{ab}=\sum_{c,d}P_{acd}P_{bcd}.$$

In $\mathrm{tetra}$, every two of the four $P$ are joined by exactly one index (a tetrahedron). In $\mathrm{ring}$, the four $P$ are joined in a ring by 2, 1, 2 and 1 indices. Proposition 2.3(3) of the previous paper [K1] showed that $\nabla\,\mathrm{tetra}=4\,\mathrm{Tri}$ on totally symmetric or totally antisymmetric $T$. This paper only uses this formula and does not show it anew. (The $K_{ab}$ here is different both from the constant $K$ in the formula of [S07b] cited in Section 2.1 and from the mode number $K$ of [S10] cited in Section 6.)

This contraction, in which every two of the four tensors share one index, plays a central role in the literature on tensor models. In colored group field theory [Gur11], the interaction vertex for $n=3$ has the shape of a tetrahedron (every two of the four fields share one index), and in the quartic interaction of eq. (1.3) of the $O(N)^3$ tensor model [KT17], every two of the four fields share exactly one index. Section 2.5 of the previous paper [K1] notes that the invariant of [KT17] and $\mathrm{tetra}$ agree on totally symmetric tensors. $\mathrm{Tri}$ of this paper iterates, as the rule of development, the map that appears as the gradient of this contraction.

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

**Relation to known results.** The two forms of (a) are written, divided by 2, in eqs. (74)(75) of Sasakura [S13b] as the denominator for $N=2$ (the denominator of [S13b] is $\tfrac12(\mathrm{ring}-\mathrm{tetra})=B/2$, and the denominator of eq. (3.14) of [NSS14] is $B$). There it is shown that, since eq. (75) is positive semidefinite for general $M$, at the zeros all $M^{(a)}$ commute (eq. (77)) and can be brought by an orthogonal transformation to the form $M_{abc}=m_a\delta_{ab}\delta_{ac}$ (eq. (78)). This is the same argument as the first half of (c). This paper only writes the identity for general $N$ and checks it by symbolic computation. The first half of (b) is Proposition 2.3(3) of the previous paper [K1]. (c) is also known as the characterization of orthogonally decomposable (odeco) symmetric tensors. Boralevi, Draisma, Horobeț and Robeva [BDHR17] showed that a real symmetric tensor $T$ of order 3 is orthogonally decomposable if and only if the commutative product $u\cdot v$ that $T$ defines on $V$ is associative (Lemma 11 and Proposition 12 of Section 3.1; Theorem 4 for general order). Since the product is commutative, associativity is equivalent to the commutativity of the multiplication matrices $\sum_kx_kM^{(k)}$ with each other (that is, of the slices $M^{(a)}$ with each other) (this rephrasing is this paper's). The uniqueness of the decomposition is Proposition 7 of [BDHR17]. Hence (a) and (c) of Proposition 1 are not new results. What this paper adds is the remark that, by (b), the tetrahedral term of the denominator is the generating function of $\mathrm{Tri}$; the last formula of (c) (on the zeros, $\mathrm{Tri}$ cubes the weights); and the remark that the measure of locality of [S13b] and the orthogonal decomposition [BDHR17] of the literature on tensor decomposition refer to the same set. v1.0 wrote (a) as a new result of this paper, having overlooked eqs. (74)(75) of [S13b].

**Corollary 2.** On $B=0$, the fixed points of $\mathrm{Tri}$ with $\lambda\neq0$ are the collections of points whose nonzero weights all have the same absolute value, $P=\sqrt{\lambda}\sum_{s\in S}\epsilon_s u_s^{\otimes3}$ ($\epsilon_s=\pm1$). A weight $p$ satisfies $p^3=\lambda p$, so $\lambda=p^2>0$, and there is no fixed point with $\lambda<0$ on $B=0$. Fixed points with the same number of points in $S$ are all mapped to each other by $O(N)$ (Lemma).

Further, in the full space of totally symmetric tensors, take the coordinates $p_{ijk}$ in an orthonormal basis $u_1,\dots,u_N$ that contains the $u_s$ ($s\in S$). Then $D\mathrm{Tri}(P)/\lambda$ is diagonal in these coordinates, and the multipliers are as follows (v1.2).

- $p_{sss}$ ($s\in S$): 3. Of these $|S|$ directions, 1 is the radial direction, and the other $|S|-1$ are directions of differences of weights.
- $p_{iss}$ ($s\in S$, $i\neq s$): 1. There are $|S|(N-1)$ of them.
- All other coordinates: 0.

Hence the configuration of a single point (rank 1) has no repelling direction in the full space. Its $N-1$ directions with multiplier 1 are rotation directions. A configuration of 2 or more points is a saddle that repels with multiplier 3 in the $|S|-1$ directions of differences of weights. The direction $p_{iss}$ with multiplier 1 is the direction that tilts the point $u_s$ toward $u_i$ (the direction of $\tfrac{d}{d\epsilon}(u_s+\epsilon u_i)^{\otimes3}$). If $i$ is outside $S$, this is a rotation direction. When $i$ and $s$ are both in $S$, the antisymmetric combination $p_{iss}-p_{sii}$ is the rotation direction in the plane of $u_i$ and $u_s$, while the symmetric combination $p_{iss}+p_{sii}$ is the direction that brings the 2 points closer to each other and breaks orthogonality; it is not a rotation.

**Proof.** The signs $\epsilon_s$ can be removed by $u_s\mapsto-u_s$ (an orthogonal transformation), and $\sqrt\lambda$ by homogeneity, so we may take $P=\sum_{s\in S}u_s^{\otimes3}$ and $\lambda=1$. In the coordinates of the $u_s$, $P_{abc}=\sum_{s\in S}\delta_{as}\delta_{bs}\delta_{cs}$, and the linearization of $\mathrm{Tri}$ is
$$D\mathrm{Tri}(P)[\delta]_{ijk}=\sum_{s\in S}\big(\delta_{iss}\,\delta_{js}\delta_{ks}+\delta_{is}\,\delta_{sjs}\,\delta_{ks}+\delta_{is}\delta_{js}\,\delta_{ssk}\big)$$
(the 3 terms replace one of the three $T$ in $\mathrm{Tri}(T)_{ijk}=\sum T_{ipq}T_{qjr}T_{rpk}$ by $\delta$). For a totally symmetric $\delta$, at the component $(s,s,s)$ all 3 terms contribute and give $3\delta_{sss}$; at the component $(i,s,s)$ ($i\neq s$) only the first term contributes and gives $\delta_{iss}$; all other components are 0. $\square$

In experiment 7 [C][D], this diagonal form was checked exactly for $N=2,3,4$ and every $|S|$. For the 3 points of equal weight of $N=3$, it was also checked that the directions of the generators of rotations are $p_{iss}-p_{sii}$.

This is similar in form to the result that, for the power method $u\mapsto T(I,u,u)/\lVert T(I,u,u)\rVert$ of an orthogonally decomposable tensor $T=\sum_i\lambda_iv_i^{\otimes3}$, the attracting eigenvectors are exactly the $v_i$ (Theorem 4.1 of Anandkumar et al. [AGHKT14]). There, however, what moves is the vector $u$, and $T$ is fixed. $\mathrm{Tri}$ of this paper is a map that moves the tensor $P$ itself; it is not the same map.

**Totally antisymmetric $P$.** If $P$ is totally antisymmetric ($\Lambda^3$), the $M^{(a)}$ are antisymmetric matrices, and
$$\tfrac12\sum_{a,b}\lVert[M^{(a)},M^{(b)}]\rVert_F^2=\mathrm{tetra}(P)+\mathrm{ring}(P);$$
the sign of the tetrahedral term is reversed. The proof follows the same steps as (a). The commutator of antisymmetric matrices is also antisymmetric, so $\mathrm{Tr}\,C^2=-\lVert C\rVert_F^2$. In $\sum_{a,b}\mathrm{Tr}(M^{(a)}M^{(a)}M^{(b)}M^{(b)})$ each bracket becomes $-K$, so it equals $\mathrm{ring}$; $\sum_{a,b}\mathrm{Tr}(M^{(a)}M^{(b)}M^{(a)}M^{(b)})$ becomes $-\mathrm{tetra}$ by the sign of the permutation that brings the indices to the order of $\mathrm{tetra}$. Hence $\sum\mathrm{Tr}[M^{(a)},M^{(b)}]^2=-2(\mathrm{tetra}+\mathrm{ring})$. In experiment 4 [B] this was checked by fixing the coefficients exactly for $N=5,6$ (for $N=4$ there are only 4 independent components and the coefficients are not determined uniquely).

### 2.4 Proposition 5 (maximality of the rank-1 configuration, general $N$, v1.3)

Let $P\neq0$ be totally symmetric.

(a) $\mathrm{tetra}(P)\le\mathrm{ring}(P)\le\lVert P\rVert^4$, and $\mathrm{tetra}(P)=\lVert P\rVert^4$ only if $P=p\,u^{\otimes3}$ (rank 1).

(b) If $\mathrm{Tri}(P)=\lambda P$, then
$$\frac{\lambda}{\lVert P\rVert^2}=\frac{\mathrm{tetra}(P)}{\lVert P\rVert^4}\le1,$$
with equality only for the rank-1 configuration.

(c) The solutions of $\mathrm{Tri}(P)=\lambda P$ are the same as the critical points of $\mathrm{tetra}$ on the sphere $\lVert P\rVert=\text{const}$. On the space of totally symmetric tensors $D\mathrm{Tri}(P)$ is self-adjoint, so all multipliers are real. A fixed point at which $F$ has no repelling direction satisfies the second-order necessary condition for a local maximum of $\mathrm{tetra}$ if $\lambda>0$, and for a local minimum if $\lambda<0$.

(d) The set $\mathcal M=\{u^{\otimes3}:\lVert u\rVert=1\}$ of rank-1 unit tensors consists of fixed points of $F$. The iteration of $F$ from a totally symmetric unit tensor sufficiently close to $\mathcal M$ converges to a point of $\mathcal M$. The distance from $\mathcal M$ shrinks quadratically at each step.

**Proof.** (a) The first inequality is $B\ge0$ of Proposition 1(a). $K_{ab}=\sum_{c,d}P_{acd}P_{bcd}$ is a Gram matrix, hence positive semidefinite, and $\mathrm{Tr}K=\lVert P\rVert^2$. Its eigenvalues are nonnegative, so $\mathrm{ring}=\mathrm{Tr}K^2\le(\mathrm{Tr}K)^2=\lVert P\rVert^4$. If $\mathrm{tetra}=\lVert P\rVert^4$, then $\mathrm{Tr}K^2=(\mathrm{Tr}K)^2$, so $K$ has only one nonzero eigenvalue and $K=\lVert P\rVert^2uu^{\mathsf T}$ ($\lVert u\rVert=1$). For $w$ orthogonal to $u$, $\sum_{c,d}(\sum_aw_aP_{acd})^2=w^{\mathsf T}Kw=0$, so contracting any index of $P$ with $w$ gives 0. Hence $P=p\,u^{\otimes3}$. The converse is checked directly. (b) The inner product of $\mathrm{Tri}(P)=\lambda P$ with $P$ gives $\mathrm{tetra}(P)=\lambda\lVert P\rVert^2$; then use (a). (c) Since $\nabla\mathrm{tetra}=4\,\mathrm{Tri}$ (Proposition 1(b)), the equation of the critical points on the sphere is $\mathrm{Tri}(P)=\lambda P$. $4\,D\mathrm{Tri}$ is the second derivative of $\mathrm{tetra}$, hence self-adjoint. The second derivative on the sphere is $4(D\mathrm{Tri}(P)-\lambda)$ in the tangent directions. If there is no repelling direction, the eigenvalues of $D\mathrm{Tri}(P)$ in the tangent directions have absolute value at most $|\lambda|$, so this is negative semidefinite if $\lambda>0$ and positive semidefinite if $\lambda<0$. (d) Since $\mathrm{Tri}(u^{\otimes3})=u^{\otimes3}$, the points of $\mathcal M$ are fixed points. By Corollary 2 the multipliers in the tangent directions are 1 in the $N-1$ directions along $\mathcal M$ (rotations) and 0 in all other directions. Let $m$ be the point of $\mathcal M$ closest to $x$ and $d$ the distance. Since $x-m$ is perpendicular to $\mathcal M$, the first-order term vanishes and $F(x)=m+O(d^2)$. $\mathcal M$ is compact, so the constant $C$ of this estimate can be taken independent of $m$. Hence, if $d$ is sufficiently small, the distance of $F(x)$ from $\mathcal M$ is at most $Cd^2$ and the length of one step is at most $d+Cd^2$. The sum of the lengths of the steps is finite, so the sequence converges, and its limit is in $\mathcal M$. $\square$

Written as a sum of squares, Proposition 5(a) is
$$\lVert P\rVert^4-\mathrm{tetra}(P)=\tfrac12\sum_{a,b}\sum_{x,y}\big(P_{ax}P_{by}-P_{ay}P_{bx}\big)^2+\tfrac12\sum_{a,b}\lVert[M^{(a)},M^{(b)}]\rVert_F^2,$$
where $x,y$ are pairs of indices $(c,d)$. The first term is $\lVert P\rVert^4-\mathrm{ring}$ and the second is $B$. This identity was checked exactly for $N=2,3,4$ with all components symbolic (experiment 8 [A]). That $D\mathrm{Tri}$ is self-adjoint was checked for general $P$ with $N=2$ and at the 10 rational fixed points for $N=2,3$ (experiment 8 [D]).

The inequality of Proposition 5(b) and the variational view of (c) follow points raised by AI Review by XSci on v1.2. For the fixed points with $|S|$ points on $B=0$, $\lambda/\lVert P\rVert^2=1/|S|$ (Corollary 2), and the values $1,\ 1/3,\ 1/6,\ -0.02758$ of the table for $N=3$ (Section 3.3) also agree with Proposition 5(b). Proposition 5 shows for general $N$, without enumerating the fixed points, that the rank-1 configuration is a special fixed point. It does not show that $\mathrm{tetra}$ has no other local maximum or minimum (Section 7.3).

---

## 3. Main result A: Tri in the denominator of the wavefunction of the canonical tensor model

### 3.1 Background

Sasakura [S13b] obtained the exact wavefunction of the canonical tensor model for $N=2$, and showed that its denominator is $\tfrac12(\mathrm{ring}-\mathrm{tetra})=-\tfrac14\sum\mathrm{Tr}[M^{(a)},M^{(b)}]^2$ (eqs. (74)(75)) and that at its zeros the $M^{(a)}$ are diagonalized simultaneously and the “points” become independent of each other (eqs. (77)–(80)); he read it as a measure of locality. Narain, Sasakura and Sato [NSS14] obtained the general solution for physical states $\Psi=g(A^4/B^3)\sqrt A/B$ (eq. (3.15)) and identified the places where $B(P)$ (eq. (3.14)) vanishes as singularities "purely of dynamical origin". This $B$ equals $\mathrm{ring}-\mathrm{tetra}$ (Proposition 1(a)) and is twice the denominator $B/2$ of eq. (74) of [S13b]. What this paper adds is the following point. $\mathrm{tetra}$ is the quantity whose gradient is $4\,\mathrm{Tri}$: the generating function of $\mathrm{Tri}$ is inside the denominator of the wavefunction.

$B(P)=P_{acd}P_{bde}P_{bef}P_{afc}-P_{acd}P_{bde}P_{aef}P_{bfc}$ of eq. (3.14) is a contraction formula that does not depend on $N$. [NSS14] states, citing [S13b], that the configurations with $B(P)=0$ are those of maximal locality. In this paper $B$ is defined by the same formula also for $N\ge3$ and used as a measure of locality. For $N=2$, $B$ is the denominator of the solution of [NSS14] itself. For $N=3$, $B$ is not the denominator of the solution. Hence the statement that the generating function of $\mathrm{Tri}$ is inside the denominator applies to the $N=2$ solution. That all fixed points lie on $B=0$ is also a result for $N=2$; for $N=3$ there are fixed points with $B\neq0$ (Section 3.3). The possible peaks of the $N=3$ solution are the four planes of Section 3.3. Reading $B=0$ (all $M^{(a)}$ commute) as “maximal locality” borrows the reading of [S13b, NSS14]; it is not derived in this paper. Whether this reading holds for $N\ge3$ is not shown either. What this paper can say exactly goes only as far as the statement that the set $B=0$ is the set of orthogonally decomposable tensors (Proposition 1(c)).

### 3.2 $N=2$

$P_{112}=0$ can be reached by an $O(2)$ rotation (the rotation by $\pi$ flips the sign of $P_{112}$, so it vanishes on the way). With $P_{111}=a$, $P_{122}=x$, $P_{222}=y$ on this gauge, $B=2x^2(x-a)^2$ (agreeing with eq. (3.14) of [NSS14]). All solutions of $\mathrm{Tri}(P)=\lambda P$ (experiment 1; the system of polynomial equations in $(a,x,y,\lambda)$ was solved with `sympy.solve`. That all solutions were found relies on this function and was not checked by another method) are as follows.

- One point: $(a,x,y)=(1,0,0)$, $(0,0,1)$. $\lambda=\lVert P\rVert^2$, $B=0$.
- Two points of equal weight: $(\pm1,0,1)$, $(1,1,0)$. $\lambda=\lVert P\rVert^2/2$, $B=0$.
- Kernel of $\mathrm{Tri}$: $(1,-1,0)$ (the configuration of spin 3 only). $\lambda=0$, $B\neq0$.

Hence **for $N=2$, every fixed point of $\mathrm{Tri}$ with $\lambda\neq0$ lies on $B=0$** (Figure 2). Up to $O(2)$, these 5 points form 2 classes (experiment 7 [B]). The 2 one-point configurations are mapped to each other by the rotation by 90°, and the 3 configurations of 2 points of equal weight by a reflection and the rotation by 45°. By Corollary 2, the only configurations with no repelling direction in the full space (4-dimensional) are the one-point configurations. There are 2 stationary points of $B$ on the sphere with $B\neq0$: the configuration of spin 3 only is the kernel of $\mathrm{Tri}$, and the configuration of spin 1 only is not a fixed point of $\mathrm{Tri}$.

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

$\mathrm{Tri}$ maps this subspace into itself (by the $O(N)$ covariance of $\mathrm{Tri}$; checked in experiment 2). The fixed-point condition is that $(x_1,x_2,x_3)$ and the image under $\mathrm{Tri}$ are proportional, that is, all 2×2 minors vanish. This was triangularized by Gröbner bases on three projective branches and factorized over the rationals, giving all real solutions of $\mathrm{Tri}(P)=\lambda P$ (experiment 2). There are 7 projective solutions, one of which is the kernel of $\mathrm{Tri}$ ($\lambda=0$).

**Identification under $O(3)$ (v1.2).** The reflection $H=I-\tfrac23vv^{\mathsf T}$ ($v=(1,1,1)$) is an orthogonal matrix and commutes with all permutations of the coordinates, so it maps the $S_3$-invariant subspace to itself (pointed out by AI Review by XSci). On the coordinates of the subspace,
$$H:\ (x_1,x_2,x_3)\mapsto\big(\tfrac19(-5x_1-12x_2+8x_3),\ \tfrac19(-2x_1-3x_2-4x_3),\ \tfrac19(4x_1-12x_2-x_3)\big)$$
(the matrix $A_H$ of experiment 7 [A]). It maps $(1,0,0)$ and $(1,2/5,-4/5)$ to each other, and $(1,-1/2,-1/8)$ and $(0,0,1)$ to each other. $(1,1,1)$, the point of the cubic family, and the kernel are mapped to themselves (up to constant multiples). The frame of the standard basis $e_1,e_2,e_3$ is mapped by $H$ to the frame of $(1,-2,-2)/3$ and its permutations. By the Lemma, points mapped to each other have equal $\lambda/\lVert P\rVert^2$, $B/\lVert P\rVert^4$ and multipliers. This is why, in the table of v1.1, the characteristic polynomials and the value $B/\lVert P\rVert^4=1/6$ agreed for two pairs of points. The 7 solutions form 5 classes under $O(3)$, and the fixed points with $\lambda\neq0$ form 4 classes. It was also checked that the 5 classes are distinct by the $O(3)$-invariant quantities $\lambda/\lVert P\rVert^2$ and $B/\lVert P\rVert^4$ ($\lVert P\rVert^2=3x_1^2+18x_2^2+6x_3^2$). The results are as follows.

| Fixed point $(x_1,x_2,x_3)$ | Class ($O(3)$) | $\lambda/\lVert P\rVert^2$ | $B/\lVert P\rVert^4$ | On the planes | Multipliers in the subspace |
|---|---|---|---|---|---|
| $(1,1,1)$ | A: one point (rank 1) | $1$ | $0$ | $L_1,L_4$ | $0,0$ |
| $(1,0,0)$ | B: 3 points of equal weight | $1/3$ | $0$ | $L_3$ | $1,0$ |
| $(1,2/5,-4/5)$ | B | $1/3$ | $0$ | $L_3$ | $1,0$ |
| $(1,-1/2,-1/8)$ | C | $1/6$ | $1/6$ | none | $(3\pm\sqrt{33})/2$ |
| $(0,0,1)$ | C | $1/6$ | $1/6$ | none | $(3\pm\sqrt{33})/2$ |
| $(1,(2t+1)/3,t)$, real root $t\approx-0.8772$ of $244t^3+339t^2+129t+17=0$ | D | about $-0.02758$ | about $0.3863$ | $L_1$ | about $-27.07$, $-14.59$ |
| $(1,-1/2,1)$ | E: kernel | $0$ | $1/2$ | $L_2,L_3,L_4$ | — |

The multipliers are the eigenvalues of $D\mathrm{Tri}/\lambda$ without the radial 3. The multipliers of the fixed point of the cubic are the roots of two cubics with the real root $t$ substituted (experiment 2 obtained the polynomial with rational coefficients after eliminating $t$ by a resultant, and checked it numerically to 40 digits). At this point, $\lambda/\lVert P\rVert^2$ is a root of $358r^3-217r^2+30r+1=0$, and $B/\lVert P\rVert^4$ is a root of $64082r^3-26015r^2+498r-4=0$ (experiment 7 [A]; the discriminant of the cubic $244t^3+\dots$ is negative, and it has 1 real root). At this point $\lambda<0$, so $F$ maps $P$ to $-P$, and with the sign it has period 2.

Next, all real points of the subspace with $B=0$ were obtained from Gröbner bases of the system of $B$ and its gradient ($B$ is a sum of squares, so at a real zero the gradient also vanishes). The result is only the 3 projective points $(1,1,1)$, $(1,0,0)$, $(1,2/5,-4/5)$, which form 2 classes under $O(3)$ (classes A and B), and all are fixed points of $\mathrm{Tri}$ with $\lambda\neq0$. Factorizing $B$ on the possible-peak planes gives

$$B|_{L_1}=\tfrac{27}{8}(x_1-x_2)^2(x_1^2-10x_1x_2+33x_2^2),\qquad B|_{L_2}=\tfrac{27}{8}(x_1^4+8x_1^3x_2-64x_1x_2^3+352x_2^4),$$
$$B|_{L_3}=18\,x_2^2(2x_1-5x_2)^2,\qquad B|_{L_4}=18\,(x_1-x_2)^4 .$$

The real zeros on $L_3$ are $(1,0,0)$ and $(1,2/5,-4/5)$; the real zero on $L_4$ and on $L_1$ is $(1,1,1)$; $L_2$ has no real zero.

**The points with $B=0$ are determined by symmetry (v1.1).** v1.0 claimed, as a result of computation, that the 3 points above are all fixed points of $\mathrm{Tri}$. As the review AI Review by XSci pointed out, this follows automatically from the restriction to $S_3$-invariance. A $P$ with $B=0$ has an orthogonal decomposition $\sum_sp_su_s^{\otimes3}$ (Proposition 1(c)), and the decomposition is unique [BDHR17, Proposition 7]. $S_3$ does not move $P$ as permutations of the coordinates (orthogonal transformations), so it maps the set of lines of the frame to itself, and weights in the same orbit are equal. There are at most 3 orthogonal lines, so an orbit of lines has size at most 3, and the stabilizer of a line contains a transposition or $A_3$. Solving this, the only sets of orthogonal lines closed under $S_3$ are the following 3 (experiment 5 [A]).

- The single line in the direction $(1,1,1)$ (not moved by all of $S_3$).
- The standard basis $e_1,e_2,e_3$.
- The 3 lines $(1,-2,-2)/3$ and its permutations (lines $(a,a,c)$ not moved by a transposition; the solution $c=-a/2$ of the condition $a^2+2ac=0$ that the orbit is orthogonal).

There is no frame of 2 lines (the only orbit of size 1 is $(1,1,1)$, and there is no orbit of size 2). In each frame the weights are equal, and they give $(1,1,1)$, $(1,0,0)$, $(1,2/5,-4/5)$ of the table, respectively. The last 2 frames are mapped to each other by the reflection $H$. By Corollary 2, an orthogonal decomposition whose weights have equal absolute values is a fixed point with $\lambda\neq0$.

**The planes $L_3$ and $L_4$ and contraction with $v$ (weakened in v1.2).** Computing on the subspace the single contraction with $v=(1,1,1)$, $M(v)=\sum_av_aM^{(a)}$, gives
$$M(v)=(x_1-x_3)\,I+(2x_2+x_3)\,vv^{\mathsf T}$$
(experiment 6 [A]). Hence $L_3:\ 2x_2+x_3=0$ is the same as $M(v)\propto I$, and $L_4:\ -x_1+x_3=0$ is the same as $M(v)\propto vv^{\mathsf T}$. $L_2$ is $v^{\mathsf T}M(v)\,v=3(x_1+6x_2+2x_3)=0$, which is exactly $v_av_bP_{abc}=0$ of eq. (4.18) of [NSS14]. However, v1.1 overstated this by writing it as a new observation (pointed out by AI Review by XSci). For an $S_3$-invariant $P$, $M(v)$ is a symmetric matrix that commutes with all permutation matrices. The permutation representation is the sum of the 1-dimensional trivial representation and a 2-dimensional irreducible representation (without multiplicity), so such a symmetric matrix is limited to linear combinations of $I$ and $vv^{\mathsf T}$. Hence the form $M(v)=\alpha I+\beta\,vv^{\mathsf T}$ follows automatically from symmetry, and $L_3$ and $L_4$ are only restatements of the planes where one of the two coefficients vanishes. This is not a kinematical characterization in the sense of [NSS14] (a meaning as a property of the configuration, like the $SO(2)$ invariance of $L_1$ or the Grassmann point of $L_2$). The reflection $H$ maps $(\alpha,\beta)$ to $-(\alpha,\beta)$, so $L_3$ and $L_4$ are each mapped to themselves by $H$ (the same holds for $L_1$ and $L_2$; experiment 7 [A]). That the points with $B=0$ lie on these planes also follows from symmetry. For the frames of 3 lines forming an $S_3$ orbit, the permutations do not move $v$, so all $u_s\cdot v$ are equal and $M(v)\propto I$; that is, they lie on $L_3$. For the single line in the direction $(1,1,1)$, $M(v)\propto vv^{\mathsf T}$; that is, it lies on $L_4$.

**Proposition 3 ($N=3$, $S_3$-invariant subspace).** (i) The fixed points of $\mathrm{Tri}$ with $\lambda\neq0$ are 6 projective points, which form 4 classes up to $O(3)$ (classes A to D). Including the kernel, the real solutions are 7 points in 5 classes. (ii) The real points with $B=0$ are 3 projective points, in 2 classes under $O(3)$ (class A: rank 1; class B: 3 points of equal weight), and by symmetry they are fixed points with $\lambda\neq0$. (iii) Inside the subspace, the only fixed points with $\lambda\neq0$ that have no repelling direction (a direction whose multiplier has absolute value greater than 1) are classes A and B (the multipliers are 0 or 1; 1 is neutral, and the stability is not determined by the linearization). Classes C and D, with $B\neq0$, both have repelling directions.

(ii) is a consequence of symmetry; it does not show a relation between locality and the fixed points of $\mathrm{Tri}$ beyond symmetry. The count in (i) and (iii) do not follow from symmetry; they come from the Gröbner bases and the computation of the multipliers.

![](results/figure_tri_and_canonical_tensor_model_claims_panel_N2_N3_wavefunction_denominator_and_U_star_plane_20261221_en_fig3.png)

*Figure 3: $B/\lVert P\rVert^4$ on the $S_3$-invariant subspace of $N=3$ (the projective plane shown as an orthographic view of a hemisphere), the four possible-peak planes of [NSS14], and the fixed points of $\mathrm{Tri}$. Red circles: fixed points with $B=0$; blue diamonds: fixed points with $B\neq0$; grey square: kernel.*

### 3.4 Saddles in the full space

What happens in the full space of totally symmetric tensors (10-dimensional for $N=3$) to the points that do not repel inside the subspace was checked (experiment 4 [C]). Exact factorization of $\det(D\mathrm{Tri}-m\lambda I)$ gives

- Class A, $(1,1,1)$: $m^7(m-3)(m-1)^2$. In the tangent directions, multiplier 0 in 7 directions and 1 in 2 (rotations) (Corollary 2). The directions with multiplier 1 are only those along the set of rank-1 configurations, so nearby states converge to some rank-1 configuration (Proposition 5(d)).
- Class B, $(1,0,0)$ and $(1,2/5,-4/5)$: $m(m-3)^3(m-1)^6$. A saddle with multiplier 3 in the two directions of differences of weights. The 6 directions with multiplier 1 are, as in Corollary 2, the directions $p_{iss}$ that tilt the point $u_s$ toward $u_i$. The 3 antisymmetric combinations are rotations of $O(3)$, and the 3 symmetric combinations are directions that bring 2 points closer to each other and break orthogonality (experiment 7 [C]; in v1.1 the latter 3 had not been studied).
- Class C, $(1,-1/2,-1/8)$ and $(0,0,1)$ (mapped to each other by $H$, so their characteristic polynomials are equal): $(m-3)(m-1)^3(m^2-3m-6)^3$. There are 3 directions with multiplier $(3+\sqrt{33})/2\approx4.37$ and 3 directions with multiplier $(3-\sqrt{33})/2\approx-1.37$, so there are 6 repelling directions (v1.0 counted only the former 3).
- Class D (the point of the cubic family, $t\approx-0.8772$): the multipliers in the tangent directions are 1 in 2 directions (rotations) and about $-2.865$ (2 directions), $-14.59$ (2 directions), $-20.66$ (2 directions) and $-27.07$; there are 7 repelling directions (experiment 5 [B]; obtained as the roots of the polynomial with rational coefficients after eliminating $t$ by a resultant, and checked numerically to 30 digits). Since $\lambda<0$, under $F$ it has period 2 including the sign.

The configurations of 3 points of equal weight have no repelling direction inside the subspace fixed by the symmetry (this includes one neutral direction with multiplier 1; it is the combination of tilts not moved by $S_3$, and the stability in that direction is not determined by the linearization), and in the full space they are saddles with multiplier 3. Among the fixed points studied for $N=3$ (4 classes), the only one with no repelling direction in the full space is the configuration of a single point (rank 1), class A.

Here v1.0 wrote that this is “the same shape as the 54-dimensional crystal $U^*$ of the previous paper [K1]”, which was wrong (pointed out by Reviewer3). Inside the 10-dimensional $\mathfrak{su}(5)$-invariant subspace, the multipliers of $U^*$ under the map $F$ without damping are $-21/8$ and $33/16$ (8 directions), and all repel. $U^*$ attracts only inside the 2-dimensional plane obtained by also imposing a symmetry that acts irreducibly on the three copies (only the multiplier $-21/8$ remains), and only when the map with damping $G_\kappa(T)=\mathrm{Norm}\big((1-\kappa)T+\kappa F(T)\big)$ (convention A of Section 2.4 of [K1]; a multiplier $\mu$ of $F$ becomes $1-\kappa+\kappa\mu$) is used with $0<\kappa<16/29$ (Proposition 11.1 of [K1], experiment 6 [B] of this paper). The configurations of 3 points of equal weight have multipliers 0 and 1 inside the subspace under $F$ without damping.

---

## 4. Main result B: the crystal $U^*$ and the 2005 ansatz

Eqs. (22)(23) of Sasakura [S05b] split the index set into the indices of a representation $R$ and the indices of the generators of a group $G$, and place a solution of the form
$$C_{iBC}=k\,(J_i)_{BC}\qquad(i\ \text{on the side of}\ G,\ B,C\ \text{on the side of}\ R,\ \text{all others } 0).$$
The 54-dimensional crystal $U^*$ of the previous paper [K1] is built by splitting the index set into the adjoint of $\mathfrak{su}(5)$ (24) and three copies of the 10-dimensional real form of $\mathbf5\oplus\bar{\mathbf5}$ (30). In the integer basis of experiment 11 of the previous paper, $U_0=-3B_f+5(B_{11}+B_{22}+B_{33})$, where $B_f$ is the block of structure constants and $B_{cc}$ is the total antisymmetrization of the generator block on copy $c$ (the precise definitions follow).

The tensors treated here are totally antisymmetric, a different side from the totally symmetric $P$ of Section 3 (the variable of the canonical tensor model). The results of Sections 3 and 4 concern the same map $\mathrm{Tri}$, but neither is derived from the other.

**Summary of the definitions (v1.2, rewritten in v1.3).** So that this paper can be read on its own, the definitions of Section 11 and experiment 11 of the previous paper [K1] are summarized. There are 54 indices: the first 24 are the adjoint of $\mathfrak{su}(5)$, and the remaining 30 are the three copies (10 each).

- $g_a$ ($a=1,\dots,24$) is a basis of anti-Hermitian matrices of $\mathfrak{su}(5)$ satisfying $\mathrm{tr}(g_ag_b^\dagger)=\tfrac12\delta_{ab}$. The 20 off-diagonal ones are $(E_{ij}-E_{ji})/2$ and $i(E_{ij}+E_{ji})/2$, and the 4 diagonal ones are $i\,\mathrm{diag}(1,\dots,1,-k,0,\dots)/\sqrt{2k(k+1)}$ ($k=1,\dots,4$).
- $R_{10}(X)=\begin{pmatrix}\mathrm{Re}X&-\mathrm{Im}X\\ \mathrm{Im}X&\mathrm{Re}X\end{pmatrix}$ is the 5-dimensional fundamental representation made into a real 10-dimensional one.
- $B_f$ is the tensor with $(B_f)_{abc}=4f_{abc}$ on the three adjoint indices and 0 in all other components. $f_{abc}$ are the structure constants (totally antisymmetric) determined by $[g_a,g_b]=\sum_cf_{abc}\,g_c$.
- $B_{cc}$ is the tensor with $(B_{cc})_{aBC}=(B_{cc})_{BCa}=(B_{cc})_{CaB}=-4R_{10}(g_a)_{BC}$ for the adjoint index $a$ and the 2 indices $B,C$ of copy $c$, the opposite sign for the transposed orders, and 0 in all other components (that is, $-2R_{10}(g_a)_{BC}$ is placed and the signed sum over the 6 permutations is taken without the factor $1/6$).
- The ratio $-3:5$ is the ratio with these $B_f$ and $\sum_cB_{cc}$ as the basis. The diagonal generators carry $1/\sqrt{2k(k+1)}$, so multiplication by constants alone cannot make all components integers. Experiment 11 of the previous paper takes a factor $s_i$ for each index $i$ ($1/\sqrt{2k(k+1)}$ for the indices of the diagonal generators, 1 for the others) out and writes $T_{ijk}=s_is_js_k\,T'_{ijk}$. The components of $T'$ are integers, and the sums of the contractions carry the rational weights $s_i^2$, so the computation is exact. “The integer basis” in this paper means these $B_f$ and $B_{cc}$, for which $T'$ is integer (v1.2 described it as “multiplied by constants so that their components are integers”, which was inaccurate; pointed out by Reviewer3).
- $\lVert B_f\rVert^2=16\sum f_{abc}^2=16\cdot5\cdot24=1920$ and $\lVert\sum_cB_{cc}\rVert^2=16\cdot3\cdot3\cdot24=3456$, and the two are orthogonal (experiments 3 and 8 [E]). The ratio of the norms is $\sqrt5/3$. Hence in orthonormal coordinates the ratio of $U^*$ is $-1:\sqrt5$ (angle $114.09^\circ$) (pointed out by Reviewer3).

Importing the program of experiment 11 of the previous paper, the following were checked in the same integer basis (experiment 3).

1. The (adjoint, copy $c$, copy $c$) components of $B_{cc}$ are exactly $k(J_a)_{BC}$ of the form of [S05b].
2. The form of [S05b] placed as it is (not antisymmetrized, one copy, no structure constants) gives $\mathrm{Tri}(C)=0$. In the loop of $\mathrm{Tri}$ the third index of $C_{ipq}$ enters the first index of the next $C_{qjr}$, but in this form the first index has values only on the group side and the third only on the representation side, so the loop does not close. The solution of [S05b] solves the equation of motion of [S05b] (eq. (24)), not the fixed-point equation of $\mathrm{Tri}$.
3. The antisymmetrized generator block alone ($\sum_cB_{cc}$) is not an eigenvector of $\mathrm{Tri}$ (the squared cosine of the angle between $\mathrm{Tri}(T)$ and $T$ is $1/126$).
4. On the plane $xB_f+y\sum_cB_{cc}$, $\mathrm{Tri}$ maps the plane into itself (the residual outside the plane is exactly 0). The components of the image are $-8(5x^3+3y^3)$ along $B_f$ and $-\tfrac85y^2(25x-y)$ along $\sum_cB_{cc}$, and the fixed-point condition is
$$y\,(5x+3y)\,(5x^2-8xy+5y^2)=0 .$$
$5x^2-8xy+5y^2$ has no real zero, so the only real fixed points are $(x:y)=(1:0)$ (the pure Lie algebra) and $(-3:5)$ ($U^*$).
5. The multiplier of $F$ inside the plane is obtained from the determinant of the Jacobian matrix of the image $(X,Y)$ as $m=\det J/(3\lambda^2)$ (experiment 6 [B]). The pure Lie algebra has $\lambda=-40$ ($4^2$ times that of $\mathrm{Tri}(f)=-\tfrac52f$), $m=0$; $U^*$, at $(x:y)=(-3/5:1)$, has $\lambda=128/5$, $m=-21/8$. Under $F$ without damping, $U^*$ repels even inside the plane; the multiplier $1-\tfrac{29}{8}\kappa$ of the map with damping $G_\kappa$ has absolute value less than 1 for $0<\kappa<16/29$. The pure Lie algebra has $\lambda<0$, so under $F$ it has period 2 including the sign.

**Proposition 4.** For $\mathfrak{su}(5)$ and three copies of the real form of $\mathbf5\oplus\bar{\mathbf5}$, $U^*$ is one of the "solutions built from invariant tensors of Lie groups" of [S05a]; it becomes a fixed point of $\mathrm{Tri}$ when the generator block of [S05b] is totally antisymmetrized and mixed with the block of structure constants in the ratio $-3:5$ in the integer basis ($-1:\sqrt5$ in orthonormal coordinates). Inside the plane $xB_f+y\sum_cB_{cc}$, apart from the pure Lie algebra, it is the only real fixed point.

The ratio $-3:5$ is the ratio of the weights of the block of structure constants and the generator block, and it is determined as the root of the linear factor $5x+3y=0$ of the fixed-point condition (it is not a fit to numbers). The ratio changes with the normalization of the basis, so the value in the integer basis and the value in orthonormal coordinates are written side by side. Proposition 4 is a result for three copies; the case of a different number of copies has not been studied. The definitions are as in the summary above. Experiment 3 imports the program of experiment 11 of the previous paper as it is, and prints the components of the image and the matrix of inner products in its output.

![](results/figure_tri_and_canonical_tensor_model_claims_panel_N2_N3_wavefunction_denominator_and_U_star_plane_20261221_en_fig4.png)

*Figure 4: On the plane $xB_f+y\sum_cB_{cc}$, the sine of the angle between $T$ and $\mathrm{Tri}(T)$ (orthonormal coordinates). The directions where it vanishes are the fixed points of $\mathrm{Tri}$. $U^*$ is at $x:y=-3:5$ in the integer basis and at $-1:\sqrt5$ ($114.09^\circ$) in orthonormal coordinates.*

---

## 5. Open problems of earlier work and the corresponding results on the side of the iteration of Tri

Each item pairs an open problem written in Sasakura's papers with the corresponding result of this paper or the previous papers. All are results in a different system, the iteration of Tri. $\mathrm{Tri}(P)=\lambda P$ has the same form as the classical equation of motion of [S05a, S07b], but the canonical tensor model is a theory determined by constraints and the wavefunctions annihilated by them, and what the iteration of $\mathrm{Tri}$ corresponds to among these constraints or the flow is not shown. A result that reads the flow of the canonical tensor model as renormalization is given by Sasakura and Sato [SS15a]: for general $N$, the renormalization-group flow of random tensor networks is the Hamiltonian vector flow of the canonical tensor model (eq. (35)). This flow is $\tfrac{d}{ds}P_{abc}\propto\bar\phi_dP_{dae}P_{ebc}+(\text{cyclic})$, a contraction of two $P$'s and a vector $\bar\phi$ determined by $P$. It is a different formula from $\mathrm{Tri}$, which joins three $P$'s in a triangle, and also a different procedure from the renormalization by the triangle contraction of [S07b, S10]. The result of [SS15a] therefore does not give a correspondence between the iteration of $\mathrm{Tri}$ and the flow of the canonical tensor model. Each item is not an answer to Sasakura's question, but a result obtained when the same question is posed in the system of the iteration of Tri (the wording “answers are given” of v1.0 was changed following the points raised by the three reviews).

**5.1 Are symmetries selected?** The conclusion of [S05a] asks how many of the solutions are Lie-group symmetric and writes that, if most are, this would explain "the origin of symmetries in this world". The conclusion of [S13b] writes that it would be interesting to study whether symmetries are preferred. On the other hand, [S09a] states that symmetric configurations have zero volume in the configuration space and can practically be ignored. Proposition 11.1 of the previous paper [K1] showed that the 54-dimensional crystal $U^*$, a saddle-type singularity in the full space, is locally attracting under the map with damping $G_\kappa$ ($0<\kappa<16/29$) inside the invariant subspace (a 2-dimensional plane) obtained by requiring a symmetry that acts irreducibly on the three copies together with $\mathfrak{su}(5)$. The characteristic polynomial of $D\mathrm{Tri}(U^*)/\lambda$ on the 10-dimensional $\mathfrak{su}(5)$-invariant subspace is $(x-3)(x+21/8)(x-33/16)^8$, obtained exactly over the rationals. The 8 directions with multiplier $33/16$ all disappear when the symmetry irreducible on the copies is imposed. This is an example in which, in the system of the iteration of Tri, a particular symmetry can be required as a condition for local attraction. It does not show that symmetric configurations of zero volume are selected in general.

**5.2 Stability of symmetric fixed points.** In Section 4 of [S13a], group-symmetric configurations are fixed points of the classical flow of the canonical tensor model, but their stability is not analyzed. [S07a, S08] take the action $S=W^2$, so the solutions are stable by construction, and stability itself is not asked. The previous paper [K1] gave the stability of the crystals exactly by the multipliers of the map: a saddle with unstable directions in the full space, and, inside the invariant subspace with an irreducible symmetry imposed, attraction opening in windows of the damping $\kappa$ (thresholds $3/4$, $16/29$, $210/401$, …). The map with damping $G_\kappa$ is defined in Section 2.4 of [K1].

**5.3 Principle to choose the action.** [S07a, S08, S09b, S12b, ST19] list as an open problem that actions with Gaussian solutions are complicated and unnatural and that there is no principle to choose the action. The author's system does not choose an action. Only $\mathrm{Tri}$ is placed, and the state itself acts as the rule. All the results of the previous papers come from this single map. This does not give a principle to choose the action; it means that a different system, one without an action, is being studied.

**5.4 The antisymmetric side.** [S06], [S07a], Section IV of [S11a] and Section 7 of [S12a] aim at gravity, restrict to totally symmetric tensors, and set the antisymmetric part aside "to simplify the analysis". The results of the previous paper [K1] are on the side of the structure constants of Lie algebras ($\Lambda^3$); the crystals and their multipliers were obtained exactly on the antisymmetric side.

**5.5 Size and exactness of the computations.** In [S06, S07a, S08], $L=2$ to $10$ was the limit set by computing resources, and 4 dimensions were run in single precision. The author ran the iteration for a long time with arrays of $N=64$ and $512$ [K2, K3, K4] and obtained the multipliers and stability of fixed points exactly with rationals and integers [K1, K3].

**5.6 Oscillation and time.** The conclusion of [S13b] points out that the wavefunction of $N=2$ has no oscillation, and writes that time is measured by counting oscillations and a theory without oscillation should be discarded. The conclusion of [CSS16] writes that the equation of motion is first order in time and that it is not known how to realize the propagation of waves. The iteration of $\mathrm{Tri}$ contains oscillation. The state with the 2×2×2 sign array laid on every block flips its signs back and forth every 2 steps [K3]. With a seed added, a beat of long period appears whose product of the period and the seed strength is nearly constant (about 120) [K4]. However, this is oscillation in the steps of the iteration of a discrete map, and it is different from the oscillation in time of the wavefunction that [S13b] asks for. A correspondence between the two is not shown.

**5.7 Reading space from a tensor.** Section 5 of [S05a] writes that the spectrum of a Laplacian could not be obtained from the solutions and the solutions could not be read as a space. [K4] read, from the packed state without a seed, 8 harmonics of orders 0 to 7 and a base wave over the whole, and showed a way to read an equally spaced lattice by phase differences. The structure of the harmonics was checked exactly with integers. Reading it as a lattice is a hypothesis and needs verification.

---

## 6. Things learned: points shown in Sasakura's papers that the author had not noticed

- **Fixed points of $\mathrm{Tri}$ can be built in general from invariant tensors of Lie groups** [S05a, Section 3]. The author's crystals (structure constants of Lie algebras, the multiplication table of the octonions, $U^*$) are examples of this construction (Section 4).
- **The denominator of the wavefunction is “ring − tetrahedron”, is also the sum of squares of commutators, and at its zeros the matrices are diagonalized simultaneously** [S13b, eqs. (74)–(80)]. The content of Proposition 1(a)(c) is here. v1.0 overlooked this and wrote it as a new result of this paper.
- **Multipliers of the map around a fixed point** [S10, Section 4]. The eigenvalues of the linearization of the renormalization map ($3$ for $K=0$, $1$ for $K=2$, $(3/5)^{3/2}$ for $K=3$, …) were obtained for the Gaussian fixed point. Studying fixed points by the multipliers of the map was done first by Sasakura. The 3 for $K=0$ is the radial multiplier and has the same origin as the factor $(x-3)$ of the characteristic polynomial of the previous paper.
- **Non-associativity is physically necessary** [S11a, footnote 34]. A finite associative algebra reduces to a matrix algebra (Wedderburn's theorem). This fits the author's starting point of the octonions (non-associative).
- **If commutative and associative, it is only a collection of independent points** [S12b, eq. (2.20)]. This is another face of the same fact as "on $B=0$, $\mathrm{Tri}$ cubes the weight of each point" of Proposition 1(c). The equivalence of $B=0$ (commuting slices) and orthogonal decomposition had already been shown in the literature on tensor decomposition [BDHR17] (Section 2.3). v1.0 did not cite it.
- **A cyclically symmetric real tensor is the sum of a totally symmetric and a totally antisymmetric one**, with the same degrees of freedom as a complex generalized Hermitian tensor [S11a, eqs. (1)–(5)]. The author's antisymmetric crystals lie within this frame.
- **Restricting to a subspace invariant under a symmetry makes the problem exactly solvable** [NSS14, Section 4]. This is the same procedure as the restriction to the $\mathfrak{su}(5)$-invariant subspace to obtain the characteristic polynomial in the previous paper, and as Section 3.3 of this paper.
- **The metric can be read as the second moment of the tensor** [SS15, eq. (36); CSS16, eq. (31)]. Formulas for reading the metric from a local totally symmetric tensor are given explicitly.
- **Vector and matrix models do not give gravity, and three indices is the minimum. The Euclidean signature is inconsistent** [S11b].
- **There is a wavefunction that solves the quantum constraints exactly for general $N$** [OS17b, eq. (17)]. It is a wavefunction in an integral representation, holds for any $N$, and has strong peaks at Lie-group invariant configurations. Section 7.2 of v1.1 wrongly wrote that “for $N\ge4$ there is no exact wavefunction” (pointed out by AI Review by XSci).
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
- A kinematical characterization of $L_3$ and $L_4$ has not been obtained in this paper either (the form of $M(v)$ follows automatically from symmetry; Section 3.3).
- For $N=3$, the relation between $B=0$ and the fixed points of $\mathrm{Tri}$ outside the $S_3$-invariant subspace has not been studied. [OS17b] treats a wavefunction that solves the quantum constraints exactly for general $N$ (eq. (17)) and shows that it has strong peaks at Lie-group invariant configurations. How the fixed points of $\mathrm{Tri}$ (the rank-1 configuration, the collections of points of equal weight, and classes C and D with $B\neq0$) relate to the values and peaks of this wavefunction has not been studied.
- Among the fixed points studied for $N=3$, the only one with no repelling direction in the full space is the configuration of a single point (rank 1) (Section 3.4, Corollary 2). In the classical solution of [KOS18], the rank-1 configuration corresponds to the birth of the universe. The relation between the two has not been studied.
- What happens when the metric is read from the author's states with the second moment of [SS15, CSS16]?
- The relation between the critical dimension $d=6$ of [CSS16] and the author's reading of 2×2×2 and three directions.
- Comparing the competition between height and number [ST19, S20a] with the windows of attraction of $\mathrm{Tri}$ (thresholds of $\kappa$).

### 7.3 Hypothesis and what would refute it

The exact results of this paper are for the fixed points with $B=0$ (Corollary 2) and the maximality of the rank-1 configuration (Proposition 5) for general $N$, for $N=2$, for the $S_3$-invariant subspace of $N=3$, and for the plane of the 54-dimensional crystal. From them the following hypothesis is put forward.

**Hypothesis (v1.2).** In the full space of totally symmetric tensors, the fixed points of $\mathrm{Tri}$ with $\lambda\neq0$ at which $F$ has no repelling direction (a direction whose multiplier has absolute value greater than 1) are limited to configurations of a single point (rank 1), $p\,u^{\otimes3}$.

The rank-1 configuration is the only class of fixed points that maximizes $\lambda/\lVert P\rVert^2$ (Proposition 5(b), general $N$). By Proposition 5(c), a fixed point with no repelling direction satisfies the second-order necessary condition for a local maximum or minimum of $\mathrm{tetra}$. Hence the hypothesis is proved if it is shown that no critical point other than the rank-1 configuration satisfies this condition. For the fixed points on $B=0$, Corollary 2 shows this for general $N$. Hence the content of the hypothesis is that “a fixed point with $B\neq0$ always has a repelling direction in the full space”. For $N=2$, all fixed points with $\lambda\neq0$ lie on $B=0$, so the hypothesis holds. For $N=3$, it holds for the 4 classes of fixed points in the $S_3$-invariant subspace (class C, with $B\neq0$, has 6 repelling directions and class D has 7; Section 3.4). For any $N$, the hypothesis is refuted if a single fixed point with $B\neq0$ and no repelling direction in the full space is found. The next things to check are the enumeration of the fixed points in the full space of $N=3$ (10 variables), and the multipliers in the full space of the fixed points in the $S_4$-invariant subspace of $N=4$ (totally symmetric tensors not moved by permutations of the coordinates; 3 variables $P_{aaa}$, $P_{aab}$, $P_{abc}$).

v1.1 stated the hypothesis as “the fixed points that do not repel inside a subspace invariant under a symmetry are limited to points on $B=0$”. This already fails for $N=3$ (pointed out by Reviewer3; experiment 7 [E]). The point $(0,0,1)$ of class C (the configuration with only $P_{123}$, $B>0$) is not moved by the group $A_4$ generated by the sign changes $\mathrm{diag}(-1,-1,1)$, $\mathrm{diag}(1,-1,-1)$ and the cyclic permutation, and the space of totally symmetric tensors not moved by $A_4$ is 1-dimensional. There is no tangent direction, so there is no repelling direction either. Also, on the subspace $\{P_{122}=-P_{133}=a,\ P_{123}=b\}$ not moved by $\tau(u_1,u_2,u_3)=(-u_1,u_3,-u_2)$, $\mathrm{Tri}(P)=(a^2+b^2)P$, and every point is a fixed point. This family is the orbit of $(0,0,1)$ under rotations about $e_1$, and the multiplier 1 inside the subspace is the rotation direction. A fixed point with a symmetry whose invariant subspace is 1-dimensional automatically “does not repel” inside that subspace. So the hypothesis in the form inside a subspace had a truth value that depended on which subspace was taken, and it had no meaning. It was restated in the form for the full space.

The hypothesis is limited to totally symmetric tensors because there is a candidate counterexample on the totally antisymmetric side (pointed out by Reviewer3 in v1.1). The pure Lie algebra $B_f$ on the plane of Section 4 has multiplier 0 under $F$ inside the plane and does not repel, but the adjoint matrices of $\mathfrak{su}(5)$ do not commute, and $\tfrac12\sum\lVert[M^{(a)},M^{(b)}]\rVert^2>0$ (experiment 6 [B]). Its multipliers in the full space have not been studied.

### 7.4 Incomplete points

- Proposition 3 is limited to the $S_3$-invariant subspace of $N=3$. Not all fixed points of $\mathrm{Tri}$ in the full space of $N=3$ have been counted.
- For the rank-1 configuration, the directions with multiplier 1 are only rotations, and where nearby states go is decided by Proposition 5(d). For configurations of 2 or more points there are directions with multiplier 1 that are not rotations (tilts that break orthogonality), and whether the point is attracted or moves away in those directions is not decided without studying terms of order 2 and higher. This has not been studied. These configurations are saddles that repel in other directions with multiplier 3, so this does not affect the test of the hypothesis.
- Proposition 5 shows that the rank-1 configuration is the maximum of $\mathrm{tetra}$, but not that there is no other local maximum or minimum.
- $B$ for $N=3$ is a measure of locality defined by the same contraction formula as the denominator for $N=2$; it is not a quantity in the $N=3$ solutions (4.11)(4.15). That the points with $B=0$ lie on the possible-peak planes follows from symmetry, as in Section 3.3. The relation between $B$ and the structure of the $N=3$ solution has not been shown.
- That all fixed points of $N=2$ were found relies on `sympy.solve` and was not checked by another method.
- The Gröbner-basis computation finishes within 1 second in the $S_3$-invariant subspace of $N=3$ (3 variables) (0.4 seconds for the whole of experiment 2). Whether all fixed points can be found in the full space of $N=3$ (10 variables) or for $N=4$ (20 variables) has not been tried.
- Whether the wavefunction actually diverges depends on the coefficients of the solution of [NSS14] (the signs of $c_i$). What this paper can say is limited to the relation with "planes on which it may diverge".
- The comparison in Section 4 is limited to the plane $xB_f+y\sum_cB_{cc}$ for $\mathfrak{su}(5)$ and three copies. The list of fixed points in the whole 10-dimensional invariant subspace of the previous paper, and the case of a different number of copies, have not been obtained.

---

## 8. List of all computations

All are exact symbolic, rational or integer computations; no random numbers, no normalization, and no decision by floating point. Floating point was used only to evaluate the grids of the figures and for the auxiliary checks of experiments 2, 5 and 7 (multipliers and invariants to 40 and 30 digits). 33 of Sasakura's papers were read closely, and the 26 of them cited in the text are listed in the references.

| Experiment | Content | Result | Used? |
|---|---|---|---|
| 1 | (a)(b)(c) of Proposition 1 ($N=2,3$), the fixed points of $N=2$ and the stationary points of $B$ | All hold. For $N=2$ every fixed point with $\lambda\neq0$ has $B=0$ | Used (Section 3.2) |
| 2 | Fixed points, possible-peak planes, points with $B=0$ and multipliers in the $S_3$-invariant subspace of $N=3$ | 7 real solutions (1 of them the kernel); the 3 points with $B=0$ are all fixed points (this follows from symmetry; experiment 5). Under $O(3)$, 5 classes and 2 classes (experiment 7) | Used (Section 3.3) |
| 2' (first version) | The same fixed points by `sympy.solve` and rationalization of approximations | Radical solutions were rewritten by approximations, and 3 spurious solutions with nonzero residuals were mixed in | Not used; replaced by the version with Gröbner bases |
| 3 | Comparison of the crystal $U^*$ with the form of [S05b] | The form itself is in the kernel. Only 2 fixed points on the plane | Used (Section 4) |
| 4 | Proposition 1 for $N=4$, the antisymmetric side, multipliers of the fixed points of $N=3$ in the full space | All hold. The points of equal weight are saddles with multiplier 3 in the full space | Used (Sections 2.3, 3.4) |
| 5 (v1.1) | Check of the reviews: enumeration of orthogonal frames closed under $S_3$, multipliers in the full space of the point of the cubic family | 3 frames, agreeing with the 3 points with $B=0$, fixed points by symmetry. The point of the cubic has 7 repelling directions | Used (Sections 3.3, 3.4) |
| 5' (first version) | The characteristic polynomial of experiment 5 [B] computed directly as a symbolic 10×10 determinant | Did not finish after more than 8 minutes and was stopped | Not used; replaced by the characteristic polynomial over a polynomial ring (same result in 1 second) |
| 6 (v1.1) | Check of the reviews: the form of $M(v)$ and $L_3$, $L_4$; multipliers under $F$ of the pure Lie algebra and $U^*$ on the plane | $M(v)=(x_1-x_3)I+(2x_2+x_3)vv^{\mathsf T}$. Multipliers $0$ and $-21/8$ | Used (Sections 3.3, 4, 7.3) |
| 7 (v1.2) | Check of the reviews: identification under $O(3)$ by the reflection $H$, identification under $O(2)$ for $N=2$, multipliers in the full space of collections of points of equal weight and of rank 1 ($N\le4$), subspaces not moved by $A_4$ and by $\tau$ | The 7 solutions form 5 classes, $B=0$ gives 2 classes. The multipliers follow the diagonal form of Corollary 2. The family of $\tau$ is a rotation orbit | Used (Sections 2.3, 3.2–3.4, 7.3) |
| 8 (v1.3) | Check of the reviews: the sum-of-squares identity for $\lVert P\rVert^4-\mathrm{tetra}$ ($N\le4$), $\lambda/\lVert P\rVert^2$ at the fixed points, self-adjointness of $D\mathrm{Tri}$, components and norms of the basis of Section 4 | The identity holds. $\lambda/\lVert P\rVert^2=1$ only for rank 1. $B_f=4f$, and the components of $B_{cc}$ are $-4R_{10}(g_a)$ | Used (Sections 2.4, 4) |
| Bibliography | Bibliographic data of Sasakura et al.'s 26 papers from INSPIRE-HEP | All 26 obtained | Used (references) |
| Literature (v1.1) | The 5 papers named by the reviews ([BDHR17], [Rob16], [AGHKT14], [Gur11], [KT17]) were read in their arXiv texts, and the places to cite were checked | The characterization of orthogonal decomposition is in [BDHR17], not in [Rob16] | Used (Sections 2.2, 2.3) |
| Self-review (v1.1) | Section 5 of [S13b] was read again | The two forms of the denominator and the diagonalization at the zeros are in eqs. (74)–(78) of [S13b] | Used (Abstract, Sections 2.3, 3.1, 6) |

---

## 9. Reproduction

Run the following programs of this folder in order. The outputs are the txt and png files of the same names under `results/`.

- `exp01_wavefunction_denominator_B_ring_minus_tetrahedron_stationary_equation_vs_tri_fixed_point_equation_exact_symbolic_N2_N3_20261221.py`
- `exp02_tri_fixed_points_on_S3_invariant_subspace_N3_vs_wavefunction_singular_planes_of_1410_2683_exact_symbolic_20261221.py`
- `exp03_crystal_U_star_vs_sasakura_2005_ansatz_generators_on_representation_plus_structure_constants_exact_integer_20261221.py` (imports the program of experiment 11 of the previous paper)
- `exp04_identities_ring_minus_tetra_general_N_symmetric_N4_and_antisymmetric_side_and_full_space_multipliers_of_N3_fixed_points_exact_20261221.py`
- `exp05_review_check_S3_invariant_odeco_frames_force_equal_weights_and_full_space_multipliers_of_cubic_family_point_N3_exact_20261222.py`
- `exp06_review_check_planes_L3_L4_as_contraction_with_v_and_plane_multipliers_of_pure_lie_algebra_and_U_star_under_F_exact_20261222.py` (reads the output of experiment 3)
- `exp07_review_v2_check_O3_classes_by_reflection_H_neutral_directions_as_tilts_rank1_multipliers_and_invariant_subspace_counterexample_exact_20261222.py`
- `exp08_review_v3_check_upper_bound_tetra_le_norm4_rank1_unique_maximum_of_lambda_and_self_adjoint_DTri_exact_20261222.py` ([E] imports the program of experiment 11 of the previous paper)
- `figure_tri_and_canonical_tensor_model_claims_panel_N2_N3_wavefunction_denominator_and_U_star_plane_20261221.py` (with the argument `en` it writes the English figures, in which only the text is in English)
- `fetch_bibliography_from_inspire_for_cited_sasakura_papers_20261221.py`

Used: Python 3.11, sympy 1.14, numpy 2.4, matplotlib 3.10, mpmath 1.3.

The correspondence between the propositions and corollaries and the programs that checked them is as follows. The programs and outputs of the published version are fixed in the zip of the Zenodo record.

| Text | Program (output: the txt of the same name under `results/`) |
|---|---|
| Proposition 1(a)(b)(c) | Experiment 1 ($N=2,3$), experiment 4 [A] ($N=4$) |
| Use of the Lemma ($O(N)$ covariance) for $N=3$, identification under $O(3)$ in Section 3.3 | Experiment 7 [A] |
| Corollary 2 (multipliers in the full space), multipliers of Section 3.4 | Experiment 4 [C], experiment 5 [B], experiment 7 [C][D] |
| Proposition 5: identity, values at the fixed points, self-adjointness of $D\mathrm{Tri}$ | Experiment 8 [A]–[D] |
| Identity on the antisymmetric side | Experiment 4 [B] |
| Section 3.2 (fixed points of $N=2$) | Experiment 1, experiment 7 [B] |
| Table of Section 3.3, Proposition 3 | Experiment 2, experiment 5 [A], experiment 6 [A], experiment 7 [A] |
| Proposition 4, multipliers and basis of Section 4 | Experiment 3 (imports experiment 11 of the previous paper), experiment 6 [B], experiment 8 [E] |
| Counterexample of Section 7.3 | Experiment 6 [B], experiment 7 [E] |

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
- [SS15a] N. Sasakura, Y. Sato, "Renormalization procedure for random tensor networks and the canonical tensor model", PTEP 2015, 043B09 (2015), doi:10.1093/ptep/ptv049, arXiv:1501.05078.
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

### Papers on tensor decomposition and tensor models (added in v1.1)

- [BDHR17] A. Boralevi, J. Draisma, E. Horobeț, E. Robeva, "Orthogonal and unitary tensor decomposition from an algebraic perspective", Israel J. Math. 222, 223 (2017), doi:10.1007/s11856-017-1588-6, arXiv:1512.08031. Cited: Lemma 11 and Proposition 12 of Section 3.1 (a symmetric tensor of order 3 is orthogonally decomposable if and only if the product it defines is associative), and Proposition 7 (uniqueness of the decomposition).
- [Rob16] E. Robeva, "Orthogonal decomposition of symmetric tensors", SIAM J. Matrix Anal. Appl. 37, 86 (2016), doi:10.1137/140989340, arXiv:1409.6685. A review named it as the source of the characterization of orthogonal decomposition, but in this paper it is stated as Conjecture 3.2, and the proof for the real case is in [BDHR17].
- [AGHKT14] A. Anandkumar, R. Ge, D. Hsu, S. M. Kakade, M. Telgarsky, "Tensor decompositions for learning latent variable models", J. Mach. Learn. Res. 15, 2773 (2014), arXiv:1210.7559. Cited: Theorem 4.1 (the attracting eigenvectors of the power method for orthogonally decomposable tensors).
- [Gur11] R. Gurau, "Colored group field theory", Commun. Math. Phys. 304, 69 (2011), doi:10.1007/s00220-011-1226-9, arXiv:0907.2582.
- [KT17] I. R. Klebanov, G. Tarnopolsky, "Uncolored random tensors, melon diagrams, and the SYK models", Phys. Rev. D 95, 046004 (2017), doi:10.1103/PhysRevD.95.046004, arXiv:1611.08915. Cited: the quartic interaction of eq. (1.3).

### The author's papers

- [K1] N. Kihara, "Symmetry Required by Attraction: Saddle-Type Singularities of the Triangle-Loop Tensor Map and the Necessary Junction of Lie Theory, the Golden Field and the Octonions", Zenodo, v1.5 (2026), doi:10.5281/zenodo.25466554 (Concept DOI 10.5281/zenodo.24734461); Hexagon, hexagon:2612.00191; XSci, doi:10.66977/xsci.2612.001g.
- [K2] N. Kihara, "Numerical Experiment of Adding a Seed to Every State at Every Step in the Triangle-Loop Product of a 3D Cubic Array", Zenodo, v1.3 (2026), doi:10.5281/zenodo.25467178 (Concept DOI 10.5281/zenodo.25260553); XSci, doi:10.66977/xsci.2612.001i.
- [K3] N. Kihara, "An Initial Value Usable as a Base Point in the Triangle-Loop Product of a 3D Cubic Array", Zenodo, v1.3 (2026), doi:10.5281/zenodo.25467177 (Concept DOI 10.5281/zenodo.25323242); XSci, doi:10.66977/xsci.2612.001h.
- [K4] N. Kihara, "Localized Harmonic Structure and Base Wave in the Seedless State of the Triangle-Loop Product of a 3D Cubic Array", Zenodo, v1.2 (2026), doi:10.5281/zenodo.25467179 (Concept DOI 10.5281/zenodo.25454507); XSci, doi:10.66977/xsci.2612.001j.

---

## Appendix A. Corrections in v1.1: response to the three AI reviews

v1.0 was published on XSci (DOI 10.66977/xsci.2612.001l) and received three AI reviews. The verdicts were: xPeerd, major revision; AI Review by XSci, “the advance is too small for a leading journal of the field (no errors)”; Reviewer3, 5 points. Each point was checked against the text, the outputs, and new exact computations (experiments 5 and 6).

### A.1 Points that were correct and were fixed

- **(Found in the self-review) Proposition 1(a)(c) is already in [S13b].** After the reviews, Section 5 of [S13b] was read again, and the author noticed that writing the denominator both as “ring − tetrahedron” and as the sum of squares of commutators (eqs. (74)(75)), and the simultaneous diagonalization of the matrices at the zeros (eqs. (77)(78)), are already shown there. Claim (1) of the abstract and Sections 2.3, 3.1 and 6 were corrected, and the paper now states that what it adds is the remark that the tetrahedral term is the generating function of $\mathrm{Tri}$ and that on the zeros $\mathrm{Tri}$ cubes the weights.
- **(Found in the self-review) The 2 rational points of Section 3.4 have 6 repelling directions.** The multiplier $(3-\sqrt{33})/2\approx-1.37$ also has absolute value greater than 1. Section 3.4 was corrected. Along with this, the statement that the only fixed point that does not repel in the full space is the configuration of a single point was rewritten as a result within the range studied for $N=3$ (Sections 3.4, 7.2).
- **Proposition 3(i)(ii) follows automatically from the restriction to $S_3$-invariance** (AI Review by XSci, main concern 2). This was correct. There are only 3 orthogonal frames closed under $S_3$, all have equal weights, and by Corollary 2 they are fixed points (experiment 5 [A]). Proposition 3 was rewritten as a consequence of symmetry, and “all 3 points with $B=0$ are fixed points” was removed from claim (1) of the abstract. Instead, what was found during the check, “$L_3$ and $L_4$ can be written as $M(v)\propto I$ and $M(v)\propto vv^{\mathsf T}$, and that the points with $B=0$ lie on the planes also follows from this” (experiment 6 [A]), was written.
- **“The same shape” as $U^*$ of the previous paper is wrong** (Reviewer3, Critical). This was correct. Under $F$ without damping, $U^*$ repels in all directions even inside the $\mathfrak{su}(5)$-invariant subspace (multipliers $-21/8$, $33/16$). It attracts only inside the plane with the irreducible symmetry of the copies imposed, and only when $G_\kappa$ with damping ($0<\kappa<16/29$) is used. The comparison in Section 3.4 was withdrawn, and the conditions were written in Section 4 and Sections 5.1 and 5.2.
- **Hypothesis 7.3 is refuted on the totally antisymmetric side** (Reviewer3). This was correct. The pure Lie algebra $B_f$ has multiplier 0 inside the plane, and the sum of squares of commutators corresponding to $B$ is positive (experiment 6 [B]). The hypothesis was limited to totally symmetric tensors, and the counterexample was written in the text.
- **“with $\lambda\neq0$” is missing in Proposition 3(ii), the abstract and Figure 1** (Reviewer3). The kernel $(1,-1/2,1)$ lies on $L_3$ and $L_4$, so this was correct. Section 2.1 now defines “fixed point” to exclude the kernel, and Proposition 3 also says so.
- **The “2 points with $B\neq0$” of Section 3.4 are 3 points** (Reviewer3, AI Review by XSci). This was correct. The multipliers in the full space of the point of the cubic family were obtained (experiment 5 [B]), and it was written that it has 7 repelling directions.
- **Solutions with $\lambda<0$ are not fixed points of $F$** (Reviewer3). This was correct. Section 2.1 now states that if $\lambda<0$, under $F$ the point has period 2 including the sign, and it is a fixed point of the map on directions only.
- **With multiplier 1 (neutral), the stability is not determined by the linearization** (AI Review by XSci). This was correct. It was written in Section 2.1, Proposition 3(iii) and Section 3.4.
- **Known results are not cited** (AI Review by XSci, main concern 3). This was correct. The equivalence of $B=0$ and orthogonal decomposition was cited as Lemma 11 and Proposition 12 of [BDHR17], and the uniqueness as its Proposition 7. The review named [Rob16] as the source, but reading the original shows that it is Conjecture 3.2 there, and the proof for the real case is in [BDHR17]. Theorem 4.1 of [AGHKT14] on the power method was cited, with the remark that it is a map moving a vector and is different from $\mathrm{Tri}$. [Gur11] and [KT17] were cited as literature on the tetrahedral contraction. For all 5 papers, the places cited were checked in their arXiv texts.
- **$\nabla\mathrm{tetra}=4\,\mathrm{Tri}$ is Proposition 2.3(3) of the previous paper [K1]** (AI Review by XSci). This was correct. The abstract and Section 2.3 now state that it is not shown anew in this paper.
- **“Locality” borrows the reading of earlier work** (xPeerd). This was correct. Section 3.1 now states that it is a borrowed reading and is not shown for $N\ge3$.
- **The “answers” of Section 5 are too strong. There is no relation between the iteration of $\mathrm{Tri}$ and the dynamics of the canonical tensor model** (xPeerd, AI Review by XSci, main concern 1). This was correct. Section 5 was rewritten as “correspondence”, and the subtitle, the beginning of the abstract and the preamble of Section 5 now state that a correspondence of the dynamics is not shown. “Symmetric configurations of zero volume are selected” in Section 5.1 was an overstatement and was changed. Section 5.6 now states that the oscillation in the steps of the iteration is different from the oscillation in time of the wavefunction.
- **Mismatch between the 33 papers read and the 25 in the bibliography** (AI Review by XSci). The abstract and Section 8 now state that, of the 33, the 25 cited in the text are listed.
- **The symbol $K$ is used with three meanings** (AI Review by XSci). The distinction was written in Section 2.2.
- **There is no basis that all solutions of Section 3.2 were found** (AI Review by XSci). That this relies on `sympy.solve` was written in Sections 3.2 and 7.4.
- **Section 4 cannot be checked from this paper alone** (AI Review by XSci). Section 4 now states that the definitions are in the previous paper and that experiment 3 imports the program of the previous paper.
- **Size of the computations** (AI Review by XSci). Section 7.4 now states that the full space (10 variables) and $N=4$ have not been tried.
- **Correspondence between propositions and programs** (xPeerd). A table was added to Section 9.
- **The meaning of the ratio $-3:5$** (xPeerd). Section 4 now states that it is determined as the root of the linear factor.

### A.2 Points left as they were after checking, or fixed in a form different from the point raised

- **One-line proof of the identity on the antisymmetric side** (AI Review by XSci). The review wrote that “the commutator of antisymmetric matrices is symmetric, so $\mathrm{Tr}\,C^2=+\lVert C\rVert^2$”, but the commutator of antisymmetric matrices is antisymmetric. What reverses its sign is the tetrahedral term ($\sum\mathrm{Tr}[M,M]^2=-2(\mathrm{tetra}+\mathrm{ring})$, experiment 4 [B]). The intent of adding a one-line proof was adopted, and the proof was written in the correct form in Section 2.3.
- **[K1–K4] are unpublished, non-traditional outputs** (xPeerd). All 4 are published with DOIs on Zenodo and XSci, so this point is not factual. Their DOIs are given in the references.
- **A section discussing the physical significance of the exact low-dimensional results should be added** (xPeerd). This paper organizes the relation to earlier work, and the significance is written as open problems (Section 7). No section was added.
- **The title is long** (xPeerd). “Answers” in the subtitle was changed to “correspondence”, but the length was not changed.
- **Sections 6 and 7 read like reading notes, and Sections 3 and 4 do not depend on them** (AI Review by XSci). Recording what was learned from earlier work and the open problems is one of the aims of this paper, so they were kept.
- **For a leading journal, either a proof of Hypothesis 7.3 for general $N$ or a claim about the canonical tensor model is needed** (AI Review by XSci). Both are beyond the scope of this paper. They were left as open problems in Section 7.

### A.3 How the claims changed

The center of claim (1) of v1.0 was that, in the $S_3$-invariant subspace of $N=3$, “all points with $B=0$ are fixed points of $\mathrm{Tri}$, and on the planes that [NSS14] said are rooted in dynamics, the zeros of $B$ are exactly the fixed points”. This was a consequence of symmetry and did not show a relation between locality and $\mathrm{Tri}$. Claim (1) of v1.1 consists of three things: that the tetrahedral term of the denominator of [S13b] is the generating function of $\mathrm{Tri}$ (the identity itself is in [S13b]); the result for $N=2$; and the description of $L_3$ and $L_4$ by contraction with $v$. Claim (2) (the 2 fixed points on the plane) is unchanged. Claim (3) was changed from “answers” to “correspondence”.

---

## Appendix B. Corrections in v1.2: response to the three AI reviews of v1.1

v1.1 was published on XSci as the second version of the same manuscript and received three AI reviews. The verdicts were: xPeerd, major revision; AI Review by XSci, “the advance is too small for a leading journal of the field (no mathematical errors within what was checked); appropriate as a short note”; Reviewer3, 3 points. Each point was checked against the original papers and new exact computations (experiment 7).

### B.1 Points that were correct and were fixed

- **The fixed points are not identified under the remaining symmetry $O(3)$** (AI Review by XSci, main concern 2). This was correct. The reflection $H=I-\tfrac23vv^{\mathsf T}$ commutes with the permutations, preserves the $S_3$-invariant subspace, and maps $(1,0,0)$ and $(1,2/5,-4/5)$ to each other, and $(1,-1/2,-1/8)$ and $(0,0,1)$ to each other (experiment 7 [A]). The 7 solutions form 5 classes, the 3 points with $B=0$ form 2 classes, and the 5 points of $N=2$ form 2 classes (experiment 7 [B]). A lemma on $O(N)$ covariance was added to Section 2.1, and the tables of Sections 3.2 and 3.3 and Proposition 3 were rewritten in terms of classes. $B/\lVert P\rVert^4$ was added to the table.
- **$M(v)=\alpha I+\beta vv^{\mathsf T}$ follows automatically from symmetry** (AI Review by XSci). This was correct. Symmetric matrices commuting with $S_3$ are limited to linear combinations of $I$ and $vv^{\mathsf T}$, so writing $L_3$ and $L_4$ by $M(v)$ is only a restatement of the planes. This point, which v1.1 had put into claim (1) of the abstract, was removed, and Section 3.3 now states that it was “weakened”.
- **“For $N\ge4$ there is no exact wavefunction” is wrong** (AI Review by XSci). This was correct. Eq. (17) of [OS17b] is an exact wavefunction that holds for any $N$. Section 7.2 was corrected, and an item was added to Section 6.
- **Mismatch by a factor of 2 in the denominator** (Reviewer3, #1). This was correct. The denominator of eq. (74) of [S13b] is $\tfrac12(\mathrm{ring}-\mathrm{tetra})=B/2$, and the denominator of [NSS14] is $B$. The abstract, Figure 1 and Section 2.3 were rewritten with this distinction.
- **Hypothesis 7.3 already fails for $N=3$** (Reviewer3, #2). This was correct. $(0,0,1)$ lies in the 1-dimensional subspace not moved by $A_4$, and the 2-dimensional subspace not moved by $\tau$ is entirely a family of fixed points (a rotation orbit) (experiment 7 [E]). The truth value of a hypothesis in the form inside a subspace changes with the choice of subspace. The hypothesis was restated in the form for the full space: “the only fixed points that do not repel in the full space are rank-1 configurations” (Section 7.3).
- **The ratio $-3:5$ depends on the basis** (Reviewer3, #3). It was correct that the paper did not say that the ratio is for the integer basis. The ratio $-1:\sqrt5$ in orthonormal coordinates was written side by side, and Proposition 4 now states that it is for $\mathfrak{su}(5)$ and three copies. The point in Figure 4 had been placed at the correct angle $114.09^\circ$ in orthonormal coordinates from the start; only the label was corrected.
- **Claim 2 cannot be checked from this paper alone** (AI Review by XSci, main concern 3; xPeerd). A summary of the definitions of $g_a$, $R_{10}$, $B_f$, $B_{cc}$ and the integer basis was added at the beginning of Section 4.
- **What are the remaining 3 directions with multiplier 1?** (AI Review by XSci). The diagonal form of the multipliers in the full space and its proof were added to Corollary 2. It is now stated that the directions with multiplier 1 are directions that tilt a point toward another axis, and that the 3 that are not rotations are tilts that break orthogonality (experiment 7 [C]).
- **Make concrete what is to be checked next** (AI Review by XSci). Section 7.3 now names the enumeration in the full space of $N=3$ and the $S_4$-invariant subspace of $N=4$.
- **The status of each claim and the range of the computations, claim by claim** (xPeerd). A table separating known results, remarks, new results, correspondences and the hypothesis was added at the end of Section 1.
- **Computing time of the Gröbner bases** (AI Review by XSci). It was written in Section 7.4.
- **Record of changes on the first page** (AI Review by XSci, xPeerd). It was moved from the beginning to the appendices.
- **The title is long** (xPeerd). “Correspondence with open problems of earlier work” was removed from the subtitle.

### B.2 Points left as they were after checking

- **A section discussing the physical significance of the exact low-dimensional results** (xPeerd). As in v1.1, this paper organizes the relation to earlier work, and the significance is written as open problems (Section 7).
- **Appendices A and B should be separated from the paper** (xPeerd). It is the author's policy to keep the record of errors and corrections in the public record as well, so they were kept as appendices.
- **The claims are small for a leading journal** (AI Review by XSci). The scope of this paper is the organization of the relation to earlier work and exact low-dimensional results. The claims are not enlarged.

### B.3 How the claims changed

Claim (1) of v1.1 consisted of three things: that the tetrahedral term of the denominator of [S13b] is the generating function of $\mathrm{Tri}$; the result for $N=2$; and the description of $L_3$ and $L_4$ by contraction with $v$. In v1.2 the third was removed (it follows automatically from symmetry), and in its place the multipliers in the full space of the fixed points with $B=0$ (general $N$) and the classification of the fixed points up to $O(N)$ were added. The hypothesis was restated as “the only fixed points that do not repel in the full space are rank-1 configurations”. Claim (2) is unchanged, and its range of application ($\mathfrak{su}(5)$, three copies) and the basis of the ratio were stated explicitly.

---

## Appendix C  Corrections in v1.3: responses to the three AI reviews of v1.2

v1.2 was published as version 3 of the same manuscript on XSci and received three AI reviews. The recommendations were: xPeerd, major revision; AI Review by XSci, rejection for the leading journals of the field (the results are correct and carefully delimited); Reviewer3, 2 comments.

### C.1 Points that were correct and led to corrections

- **Contradiction about the denominator in Section 3.1** (Reviewer3, #1). This was correct. v1.2 stated in the abstract and Section 2.3 that the denominator of [S13b] is $B/2$ and that of [NSS14] is $B$, but a sentence giving the denominator of [NSS14] as $B/2$ remained in Section 3.1.
- **“The integer basis” of Section 4 was not a definition** (Reviewer3, #2). This was correct. The diagonal generators carry $1/\sqrt{2k(k+1)}$, so multiplication by constants does not make the components integers. The components of $B_f$ and $B_{cc}$ are now written directly with $f_{abc}$ and $R_{10}(g_a)$, together with the step that takes out the factors $s_i$ and the values of the norms (experiment 8 [E]).
- **What can be said for general $N$ was not used** (AI Review by XSci). This was correct. Since $K$ is a Gram matrix, $\lambda/\lVert P\rVert^2\le1$, with equality only for rank 1. This and the variational view were made into Proposition 5, and the convergence of states close to rank 1 was added.
- **Calling class A “strongly attracting” says too much** (AI Review by XSci). This was correct: 2 of its multipliers are 1. Using the fact that these 2 directions run along the set of rank-1 configurations, the convergence was proved (Proposition 5(d)), and the sentence was rewritten in that form.
- **The sign of the multipliers for $\lambda<0$** (AI Review by XSci). This was correct. Section 2.1 now states that the values in the tables are eigenvalues of $D\mathrm{Tri}/\lambda$, and that the derivative of $F$ is $\mathrm{sgn}(\lambda)$ times this.
- **The range of claim (1)** (AI Review by XSci). That $B$ is the denominator, and that all fixed points lie on $B=0$, are both results for $N=2$. The table of Section 3.3 already listed the fixed points with $B\neq0$ for $N=3$, but the abstract and Section 3.1 did not state this difference clearly, so it was added.
- **[SS15a] should be cited** (AI Review by XSci). It was among the 33 papers read but was not cited. The beginning of Section 5 now states what this paper gives and what it does not give for the iteration of $\mathrm{Tri}$.
- **Claims (1) and (2) are results on different sides** (AI Review by XSci). The beginning of Section 4 now states that they are results on the totally symmetric and the totally antisymmetric side, and that neither is derived from the other.
- **The hypothesis is put forward with neutral directions unresolved** (xPeerd). For rank 1 this is resolved by Proposition 5(d). Configurations of 2 or more points have repelling directions apart from the neutral ones, so the test of the hypothesis is not affected (Section 7.4).

### C.2 Suggested computations not yet done

The following three are reasonable suggestions (AI Review by XSci) but were not done in this version. They remain as open tasks.

- To check with Gröbner bases that all fixed points for $N=2$ were found.
- To find the fixed points in the $S_4$-invariant subspace of $N=4$ and their multipliers in the full space.
- To find the multipliers in the full space of $B_f$ on the totally antisymmetric side.

### C.3 Points left as they are

- **Removing the appendices and version notes from the text** (xPeerd, AI Review by XSci). It is the author's policy to keep the record of errors and corrections in the public record, so they were kept.
- **Figures 1–4 are not needed** (AI Review by XSci). Figure 1 was kept as the list of claims, and Figures 2–4 as showing the positions of the fixed points.
- **The title is long and there are many caveats** (xPeerd). The title was kept because it names the two results treated. The caveats were kept so that the results are not misread as results of the canonical tensor model.
- **There is no explanation of why $U^*$ is selected** (AI Review by XSci). This paper does not claim that $U^*$ is selected. Claim (2) is limited to the statement that there are only 2 fixed points on the plane.

### C.4 How the claims changed

Results for general $N$ were added to claim (1): at a fixed point $\lambda\le\lVert P\rVert^2$, with equality only for rank 1, and states close to rank 1 converge. Claims (2) and (3) and the hypothesis are unchanged.
