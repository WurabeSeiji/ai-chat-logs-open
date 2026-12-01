# $\tau^{-1/2}$ Convergence from the $G_2$ 3-Form $\varphi$ to the Octonion Table, the $GL(N)\times O(N)$ Symmetry of $\mathrm{Tri}$, and the Octonion Table as a Saddle in the Full Tensor Space (Rapid Report E)
## ― The Flow Keeps Approaching the Octonion Table but Never Locks at Finite Step, and Falls to the Real-Number Crystal under $G_2$-Breaking Perturbations ―

**Author:** Noriaki Kihara (WF System Co., Ltd.)
**ORCID:** 0009-0004-6753-4020
**Date:** December 1, 2026
**Version DOI:** 10.5281/zenodo.24704978
**Concept DOI:** 10.5281/zenodo.24704977
**Scope & Role:** Fifth rapid report, following Rapid Reports A–D. Rapid Report D observed that adding an $e_0$-containing part to $\varphi$ makes the flow approach the octonion table, but at 3200 steps it was still approaching slowly. Here we settle, by deterministic computation, whether the flow reaches the table, how fast it approaches, and whether the table remains the destination in the full tensor space. It forms a pair with Rapid Report F [F] (anti-Jacobi two-block crystals), carried out in parallel.

---

## Abstract

For the triangle-loop product of real third-order tensors and its normalized iteration
$$\mathrm{Tri}(T)_{ijk} = \sum_{p,q,r} T_{ipq} T_{qjr} T_{rpk}, \qquad T(\tau+1) = F(T(\tau)) := \frac{\mathrm{Tri}(T(\tau))}{\|\mathrm{Tri}(T(\tau))\|_F} \tag{1}$$
we studied the dynamics around the octonion table $\mathbb{O}$ (a period-2 orbit of $F$). No random numbers are used; everything is computed from analytically specified values.

1. **The symmetry of $\mathrm{Tri}$ is $GL(N)\times O(N)$ [established]**: $T \mapsto (X\otimes Y\otimes X^{-\mathsf{T}})\,T$ ($X \in GL(N)$, $Y \in O(N)$) commutes with $\mathrm{Tri}$. This follows from the contraction pattern ("third index with first index" and "second index with second index"). The first and third indices form a vector–dual pair; only the second index is a metric (orthogonal-group) index.
2. **All multipliers of the tangent map at the octonion period-2 orbit are rational [established]**: the multipliers of the two-step map $F^2$ are $25/9$ with multiplicity 28 ($2\cdot\mathbf{7}+\mathbf{14}$ as $G_2$ representations), $1$ with multiplicity 210, $1/9$ with multiplicity 273, and $0$ once. Of the 210 neutral directions, 70 are tangent to the orbit of the above symmetry and the remaining 140 are not due to the symmetry. In the full tensor space the octonion table is a saddle, unstable along 28 $G_2$-breaking directions.
3. **The flow from $\varphi$ approaches the octonion table exactly as $\tau^{-1/2}$ [established]**: on the 5-dimensional $G_2$-invariant subspace $V_5$, $\mathrm{Tri}$ reduces to a cubic map whose coefficients are all $\pm1, \pm1/\sqrt{7}, \pm1/7, 1/14$. The cubic coefficient of the centre manifold on the line traversed by the flow from $\varphi$ is $c = 512/21$ (80-digit computation, difference $3\times10^{-18}$), and the distance to the octonion period-2 orbit is
$$d(\tau) \simeq \frac{\sqrt{42}}{32}\,\tau^{-1/2} = 0.2025231\ldots\,\tau^{-1/2}. \tag{2}$$
Iterating to $10^7$ steps confirms a local exponent $-0.500$ and amplitude $0.2025$, independent of the initial $\varepsilon$. Because the convergence is not exponential, the flow never locks onto the table at any finite step.
4. **One neutral direction is the symmetry family $\mathbb{O}_s$ [established]**: $\mathbb{O}_s = (D_s\otimes 1\otimes D_s^{-1})\,\mathbb{O}$ with $D_s = \mathrm{diag}(s,1,\dots,1)$ (in components $e_0 e_a = s\,e_a$, $e_a e_a = -e_0/s$) are all exact period-2 points. Flows from generic initial values in $V_5$ land on some member of this family (including $s \ne 1$) by the same $\tau^{-1/2}$ law. The flow from $\varphi$ lands on $\mathbb{O}$ itself ($s=1$) because its starting point is symmetric under exchanging the first and second indices.
5. **Under $G_2$-breaking perturbations the flow leaves the table and falls to the real-number crystal (rank 1) [established]**: in all 9 cases (3 perturbation shapes, sizes $\eta = 10^{-14}$ to $10^{-6}$), the flow comes near the table, then leaves at a rate of $5/3$ per step and lands on a rank-1 tensor (equivalent under $GL(8)\times O(8)$ to the real-number table $e_{000}$). The dwell time near the table grows as $\tau^* \approx \ln(1/\eta)/\ln(5/3)$ (measured slope $1.954$, theory $1.958$).

Of the path "Lie-algebra crystal → $G_2$ 3-form → octonion table" in Rapid Report D, the last arrow holds exactly inside the $G_2$-invariant subspace (with power-law convergence). In the full tensor space the octonion table is not a final destination but a saddle where the flow stays temporarily.

---

## 1. Introduction

Rapid Report D [D] reported that when the $G_2$ 3-form $\varphi$ (the multiplication table of the imaginary octonions) is embedded in 8 dimensions and a part containing the real unit $e_0$ is added with weight $\varepsilon$, pure $\mathrm{Tri}$ iteration reaches the vicinity of the octonion period-2 orbit (distance about $10^{-3}$) within 10–20 steps and keeps approaching slowly afterwards. At 3200 steps it was not clear whether the flow reaches the table or stays nearby.

This report answers three questions:

- the multipliers of the tangent map of the two-step map $F^2$ around the table (in particular, whether neutral directions with multiplier 1 exist and what they are);
- how the flow approaches over long times (power law, exponential, or oscillation), and with what exact coefficient;
- whether the table remains the destination in the full tensor space, beyond the $G_2$-invariant subspace.

Along the way we found that the symmetry of $\mathrm{Tri}$ is $GL(N)\times O(N)$, larger than the $O(N)$ used so far. This accounts for half of the neutral directions.

---

## 2. Setting

Let $\mathbb{O}_{ijk}$ be the multiplication table of the octonions [E1] ($e_i e_j = \sum_k \mathbb{O}_{ijk} e_k$, $i,j,k = 0,\dots,7$, $e_0$ the real unit), with $\|\mathbb{O}\|_F = 8$. $\mathbb{O}$ is a period-2 orbit of $F$ (the exact period-2 crystal of Rapid Communication 1 [S1]):
$$\cos(\mathbb{O}, \mathrm{Tri}(\mathbb{O})) = +\tfrac{3}{4}, \qquad F^2(\mathbb{O}) = \mathbb{O} \tag{3}$$
(numerical difference 0).

The space $V_5$ of $G_2$-invariant third-order tensors ($\mathbb{R}^8 = \mathbf{1}\oplus\mathbf{7}$; $\varphi$ is the $G_2$ 3-form [E2]) is 5-dimensional; we take the orthonormal basis
$$B_0 = e_{000},\quad B_1 = \tfrac{1}{\sqrt7}\sum_a e_{0aa},\quad B_2 = \tfrac{1}{\sqrt7}\sum_a e_{a0a},\quad B_3 = \tfrac{1}{\sqrt7}\sum_a e_{aa0},\quad B_4 = \varphi/\sqrt{42} \tag{4}$$
($a = 1,\dots,7$). The coordinates of $\mathbb{O}/8$ are $x_{\mathbb{O}} = (1/8,\ \sqrt7/8,\ \sqrt7/8,\ -\sqrt7/8,\ \sqrt{42}/8)$. The initial value of Rapid Report D, $\varphi_8/\|\varphi_8\| + \varepsilon\,(\mathbb{O}-\varphi_8)/\|\mathbb{O}-\varphi_8\|$, lies in $V_5$, and since $\mathrm{Tri}$ commutes with $G_2$ the flow stays in $V_5$ (after $10^5$ steps the component outside $V_5$ is below $10^{-13}$).

---

## 3. The Symmetry of $\mathrm{Tri}$ Is $GL(N)\times O(N)$ [Established]

**Proposition 1**: for $X \in GL(N)$ and $Y \in O(N)$, let $g = X\otimes Y\otimes X^{-\mathsf{T}}$. Then $\mathrm{Tri}(gT) = g\,\mathrm{Tri}(T)$ for every $T$.

**Proof**: write $(gT)_{ijk} = X_{ia}Y_{jb}Z_{kc}T_{abc}$ with $Z = X^{-\mathsf{T}}$. In $\mathrm{Tri}(gT)_{ijk} = (gT)_{ipq}(gT)_{qjr}(gT)_{rpk}$ the contractions are

- $q$: third index of the first factor with first index of the second factor → $Z^{\mathsf{T}}X = 1$
- $r$: third index of the second factor with first index of the third factor → $Z^{\mathsf{T}}X = 1$
- $p$: second index of the first factor with second index of the third factor → $Y^{\mathsf{T}}Y = 1$

so they cancel, leaving $X, Y, Z$ on the free indices $i, j, k$. $\square$

Numerically, with the analytic tensor $\sin(1+i+2j+3k) + \tfrac12 f_{su(3)}$ and a non-diagonal $X$, the relative error is $1.7\times10^{-15}$. A non-orthogonal $Y$ gives a difference of 0.15, and applying $X$ instead of $X^{-\mathsf{T}}$ to the third index gives 0.72.

The first and third indices behave as a vector–dual-vector pair; only the second index is a metric index. The totally antisymmetric space $\Lambda^3$ is preserved only when the same matrix acts on all three indices, i.e. when $X$ is a nonzero multiple of $Y$ ($X = cY$, so that $X^{-\mathsf{T}} = Y/c$ and $g = Y\otimes Y\otimes Y$). Hence within $\Lambda^3$ (most of Rapid Reports A–D, and Rapid Report F) the symmetry reduces to $O(N)$. In the full tensor space, the orbits of this larger symmetry all appear as directions with multiplier 1 (neutral).

Note that the normalized eigenvalue $\langle \mathrm{Tri}(U), U\rangle$ changes between tensors identified by this symmetry. For example, for $\mathbb{O}_s$ (§5.2), $\|\mathrm{Tri}(T)\|/\|T\|^3$ is $0.09375$ at $s=1$ and $0.0752$ at $s=2$. To compare crystals one must use symmetry-invariant quantities such as the ranks of the unfoldings or the Gram matrix of the second index.

---

## 4. Tangent Map at the Octonion Period-2 Orbit [Established]

We built the Jacobian of $F$ ($512\times512$) at $\mathbb{O}/8$ and at $F(\mathbb{O}/8)$ from exact directional derivatives, and computed the eigenvalues of their product $D(F^2)$. All values are rational and there are no Jordan blocks ($\dim\ker(D(F^2)-1) = \dim\ker(D(F^2)-1)^2 = 210$).

We decomposed each eigenspace into $G_2$ irreducible representations by applying the $G_2$ Casimir (normalized to 2 on $\mathbf{7}$: $\mathbf{1}{:}0,\ \mathbf{7}{:}2,\ \mathbf{14}{:}4,\ \mathbf{27}{:}14/3,\ \mathbf{64}{:}7,\ \mathbf{77}{:}8$).

| Multiplier $\mu$ ($F^2$) | Multiplicity | $G_2$ content |
| :---: | :---: | :--- |
| $25/9 = (5/3)^2$ | 28 | $2\cdot\mathbf{7} + \mathbf{14}$ |
| $1$ | 210 | $2\cdot\mathbf{1} + 5\cdot\mathbf{7} + 2\cdot\mathbf{14} + 3\cdot\mathbf{27} + \mathbf{64}$ |
| $1/9 = (1/3)^2$ | 273 | $2\cdot\mathbf{1} + 3\cdot\mathbf{7} + 2\cdot\mathbf{14} + 3\cdot\mathbf{27} + \mathbf{64} + \mathbf{77}$ |
| $0$ | 1 | $\mathbf{1}$ (scale direction) |

- The **28 unstable directions** consist only of nontrivial $G_2$ representations and contain no $G_2$-invariant component. They therefore do not affect the flow inside $V_5$, but in the full tensor space the octonion table is a saddle.
- Of the **210 neutral directions**, 70 are tangent (projectively) to the $GL(8)\times O(8)$ orbit (on these 70 dimensions $|D(F^2)u - u| \le 7\times10^{-16}$). The remaining 140 are neutral directions not due to the symmetry; exactly one of them is $G_2$-invariant (§5.3).
- Restricted to $V_5$, the multipliers are $1, 1, 1/9, 1/9, 0$.

**Consistency with Rapid Communication 1 [S1]**: the 28 unstable directions have no component at all on the 64 nonzero cells of the octonion table (weight $0.000000$). The subspace spanned by the 64 cells is closed under $D(F^2)$ (zero outgoing component), with multipliers only $0\,(\times1)$, $1/9\,(\times35)$, $1\,(\times28)$ inside. Rapid Communication 1 [S1] reported that every single-cell defect placed on an originally nonzero cell self-repairs to the octonion crystal, while every defect on an originally zero cell moves to another state. This agrees with the present result that the unstable directions lie only on the zero cells.

$5/3$ is the same number as the $-5/3$ ($\mathbf{27}$) in the $\Lambda^3$ spectrum of $\varphi$ in Rapid Report D. The connection between them has not been examined.

---

## 5. The Flow inside the $G_2$-Invariant Subspace $V_5$ [Established]

### 5.1 Reduction to a cubic map

On $V_5$, $\mathrm{Tri}$ is the cubic polynomial map $x_d \mapsto \sum C_{abcd}\,x_a x_b x_c$. There are 15 nonzero coefficients, each one of $\pm1,\ \pm1/\sqrt7,\ \pm1/7,\ 1/14$. This reduced map agrees with $\mathrm{Tri}$ on the full tensor space to $3\times10^{-13}$ even after $10^5$ iterations.

### 5.2 One neutral direction: the symmetry family $\mathbb{O}_s$

Inside $V_5$ we found a curve of period-2 points through $\mathbb{O}$. Points polished by Newton's method have, with parameter $s$, the components
$$e_0 e_0 = e_0,\quad e_0 e_a = s\,e_a,\quad e_a e_0 = e_a,\quad e_a e_a = -\tfrac{1}{s}\,e_0,\quad e_a e_b = \varphi_{abc}\,e_c \tag{5}$$
($e_{0aa}\cdot e_{aa0} = -1$ holds at every point). This is $\mathbb{O}_s = (D_s\otimes 1\otimes D_s^{-1})\,\mathbb{O}$ with $D_s = \mathrm{diag}(s,1,\dots,1)$, an orbit of the symmetry of §3. We verified $F^2(\mathbb{O}_s) = \mathbb{O}_s$ in the full tensor space for $s = 0.1, 0.5, 2, 10, -1, -3$ (difference $1.5\times10^{-8}$ at $s=0.1$, 0 otherwise). $\mathbb{O}_s$ is the same octonion algebra with the scale of $e_0$ rescaled inversely on the first and third indices.

### 5.3 The other neutral direction and the exact coefficient of convergence

At even steps the flow from $\varphi$ lies on the line $L$: $x_1 = x_2 = -x_3$ (invariant under exchanging the first and second indices); at odd steps it lies on the corresponding line on the $\mathrm{Tri}(\mathbb{O})$ side. $L$ meets the family $\{\mathbb{O}_s\}$ only at $s=1$, i.e. at $\mathbb{O}$ (for $\mathbb{O}_s$, $x_1/x_2 = s$).

Restricted to $L$, the multipliers of $D(F^2)$ are $1,\ 1/9,\ 0$. Let $\delta$ be the coordinate along the multiplier-1 direction $v$. After damping the $1/9$ direction down to $9^{-90}$ so that the point lies on the centre manifold, one application of $F^2$ gives
$$\delta_{n+1} = \delta_n - c\,\delta_n^3 + O(\delta_n^5), \qquad c = \frac{512}{21} \tag{6}$$
(80-digit computation; the average over $\delta = \pm10^{-10}$ differs from $512/21$ by $3.3\times10^{-18}$). There is no quadratic term ($(\delta_n-\delta_{n+1})/\delta_n^2 \to 0$). The reduction to the centre manifold follows the standard method [E3]. From $\delta_n^2 \simeq 1/(2cn)$ and $\tau = 2n$, equation (2) follows:
$$d(\tau) \simeq (c\,\tau)^{-1/2} = \sqrt{\tfrac{21}{512}}\;\tau^{-1/2} = \frac{\sqrt{42}}{32}\,\tau^{-1/2}.$$
Since $c > 0$ is the same on both sides of $\delta$, $\mathbb{O}$ is approached from both sides. Note that $\sqrt{42}$ equals $\|\varphi\|_F$.

### 5.4 Long-time iteration

For $\varepsilon = 0.001,\ 0.1,\ 0.5$ we iterated to $10^5$ steps in the full tensor space and to $10^7$ steps with the cubic map on $V_5$ (Figure 1).

| $\varepsilon$ | $d(10^3)$ | $d(10^5)$ | $d(10^7)$ | Local exponent ($3\times10^6 \to 10^7$) | $d\sqrt{\tau}$ ($10^7$) |
| :---: | :---: | :---: | :---: | :---: | :---: |
| 0.001 | $2.81\times10^{-3}$ | $6.28\times10^{-4}$ | $6.403\times10^{-5}$ | $-0.500$ | $0.2025$ |
| 0.1 | $9.43\times10^{-4}$ | $5.32\times10^{-4}$ | $6.390\times10^{-5}$ | $-0.496$ | $0.2021$ |
| 0.5 | $6.09\times10^{-3}$ | $6.40\times10^{-4}$ | $6.404\times10^{-5}$ | $-0.500$ | $0.2025$ |

$\varepsilon = 0.001$ and $0.1$ approach $\mathbb{O}$ from one side ($x_0 < 1/8$) and $\varepsilon = 0.5$ from the other ($x_0 > 1/8$). For $\varepsilon = 0.1$ the starting point lies almost on the neutral direction, so it enters the asymptotic regime later.

![Figure 1: Distance to the octonion period-2 orbit when $\varphi$ plus an $e_0$-containing part of weight $\varepsilon$ is iterated by pure $\mathrm{Tri}$ (log–log, up to $10^7$ steps). The dashed line is the exact asymptote $(\sqrt{42}/32)\,\tau^{-1/2}$. All three values of $\varepsilon$ fall on the same asymptote.](results/fig_rapidE_power_law_en.png)

### 5.5 Generic initial values (off $L$)

On the neutral plane in $V_5$ we started from 72 directions, every 5°, on a circle of radius 0.02 around $\mathbb{O}$, and iterated $4\times10^5$ steps (Figure 2).

- The $1/9$ directions have decayed to $9^{-50}$ by $\tau = 100$. From the distance $\delta_{100}$ to the family $\{\mathbb{O}_s\}$ at that time, the $\tau^{-1/2}$ law of equation (6), $\delta(\tau) = \delta_{100}/\sqrt{1 + c(\tau-100)\delta_{100}^2}$, predicts the distance after $4\times10^5$ steps to within $0.06\%$ for all 72 directions.
- For 66 directions $\delta_{100}$ is large enough that the distance to the family is within $1\%$ of the value of equation (2), $0.2025/\sqrt{4\times10^5} = 3.20\times10^{-4}$. For the remaining 6 directions (near $105^\circ$ and $285^\circ$) the point is already close to the family at $\tau = 100$ ($\delta_{100} = 6.6\times10^{-5}$, etc.) and, as predicted, stays at a smaller distance.
- The distance to $\mathbb{O}$ itself varies from $4.1\times10^{-4}$ to $1.5\times10^{-2}$ depending on the direction. The landing points polished by Newton's method are $\mathbb{O}_s$ with $s = 0.969$ to $1.030$ (residual below $10^{-11}$).

Inside $V_5$, the family $\{\mathbb{O}_s\}$ attracts the flow by the same $\tau^{-1/2}$ law, and which $s$ is reached is determined by the starting point.

![Figure 2: End points after $4\times10^5$ steps from 72 directions on a circle around $\mathbb{O}$ in the neutral plane of $V_5$. Left: distance to $\mathbb{O}$ itself (blue) and to the family $\{\mathbb{O}_s\}$ (orange dots). The orange line is the $\tau^{-1/2}$-law prediction from the value at $\tau = 100$; the dashed line is $(\sqrt{42}/32)/\sqrt{\tau}$. Right: $s$ of the landing point $\mathbb{O}_s$.](results/fig_rapidE_ring_family_en.png)

---

## 6. $G_2$-Breaking Perturbations: The Destination in the Full Tensor Space [Established]

We added a $G_2$-breaking perturbation $\eta P$ to the $\varepsilon = 0.1$ flow. $P$ is one of three analytically fixed tensors ($\sin(1+i+2j+3k)$, $\cos(1+ij+k)$, and the single entry $e_{124}$), projected out of $V_5$ and normalized to 1. We iterated 4000 steps with $\eta = 10^{-14},\ 10^{-10},\ 10^{-6}$.

- In **all 9 cases**, the flow first comes near the table (distance $9.5\times10^{-4}$), then leaves and lands on a fixed point whose unfolding ranks are $(1,1,1)$, i.e. of the form $x\otimes y\otimes z$.
- Since $\mathrm{Tri}(x\otimes y\otimes z) = (y\cdot y)(z\cdot x)^2\,x\otimes y\otimes z$, this is a fixed point whenever $z\cdot x \ne 0$. As $z\cdot x$ is invariant under $GL(8)\times O(8)$, all such fixed points are equivalent to the real-number table $e_{000}$ (a single idempotent).
- The departure rate is $5/3$ per step, matching the multiplier $25/9$ of §4.
- The dwell time near the table (first step at which the distance exceeds $10^{-2}$), $\tau^*$, was $22, 31, 40, 49, 58$ for $\eta = 10^{-6}, 10^{-8}, \dots, 10^{-14}$. The slope of $\tau^* = a\ln(1/\eta) + b$, $a = 1.954$, agrees with $1/\ln(5/3) = 1.958$.

![Figure 3: Distance to the octonion period-2 orbit when a $G_2$-breaking perturbation of size $\eta$ is added to the $\varepsilon = 0.1$ flow (semi-log). Without the perturbation (grey) the flow stays near the table; with it, the flow stays near the table for about $\ln(1/\eta)/\ln(5/3)$ steps, then leaves and falls to the real-number crystal (rank 1).](results/fig_rapidE_g2_breaking_en.png)

---

## 7. Discussion

### 7.1 The last arrow of the path in Rapid Report D

For the path in Rapid Report D, "Lie-algebra crystal →($\kappa$)→ $G_2$ 3-form $\varphi$ →(unit-element instability)→ octonion table", the following is now settled for the last arrow.

- Inside the $G_2$-invariant subspace, the flow from $\varphi$ reaches the octonion table, by a $\tau^{-1/2}$ power law with an exact coefficient.
- Because the convergence is not exponential, the flow never locks onto the table at a finite step; at every step a distance $(\sqrt{42}/32)\,\tau^{-1/2}$ remains.
- In the full tensor space, the octonion table is a saddle, unstable in the $G_2$-breaking $2\cdot\mathbf{7}+\mathbf{14}$ directions. Unless the $G_2$ symmetry is exact, the flow stays near the table for about $\ln(1/\eta)/\ln(5/3)$ steps and then falls to the real-number crystal.

### 7.2 Relation to "near but not locked" [hypothesis]

In this research we have looked for the origin of discreteness and of constants not in fixed points that lock completely, but in states that stay near without locking. From the present results we consider the octonion table to be of this type in two senses: inside the $G_2$-invariant flow it is approached only as $\tau^{-1/2}$ and never locked at finite time; and in the full tensor space, as a saddle, it is visited for a time proportional to the logarithm of the perturbation size. Both the dwell-time coefficient $1/\ln(5/3)$ and the amplitude $\sqrt{42}/32$ are algebraically determined numbers. Whether they connect to the readout of physical constants is [hypothesis, to be verified].

### 7.3 What the $GL(N)\times O(N)$ symmetry implies

Because the first and third indices of $\mathrm{Tri}$ form a vector–dual pair, the normalized eigenvalue $\lambda$ changes between crystals identified by the symmetry. Results inside $\Lambda^3$ (the Schur–Casimir theorem of Rapid Report A [A], the $E_8$ $\Lambda^3$ spectrum of Rapid Report D [D], and the anti-Jacobi crystals of Rapid Report F [F]) involve only $O(N)$ and are unaffected. In tangent spectra over the full tensor space, the orbit directions add multipliers of absolute value 1. The largest full-space multipliers found so far (such as $2.120867$ in Rapid Report D) are not 1 and are therefore unaffected.

---

## 8. Open Problems

1. How the 140 neutral directions not due to the symmetry (other than the one $G_2$-invariant direction) behave at nonlinear order; whether period-2 points other than the $\mathbb{O}$ family exist along $G_2$-breaking neutral directions.
2. The connection between $25/9$ and the $-5/3$ of $\varphi$ in Rapid Report D.
3. The relation between the fall to the real-number crystal (rank 1) and the unit-element instability of Rapid Report D; which path from Lie-algebra crystals to the real-number crystal is actually taken under $G_2$-breaking perturbations.
4. Deriving the amplitude $\sqrt{42}/32$ and the coefficient $c = 512/21$ by symbolic computation (cubic-order centre-manifold expansion). In this report they are fixed by 80-digit numerics.

---

## 9. Reproduction and Published Files

Working directory: `次元の生成構造/三次元正方配列の積と自己無撞着_20261127/` (no random numbers)

```bash
# multipliers (§4), long iteration (§5.4) (~10 min)
python3 cmp_ops_phi_to_octonion_flow_E_v0.py
# symmetry (§3), 70-dim orbit (§4), family/curve (§5.2), circle (§5.5) (~3 min)
python3 cmp_ops_phi_to_octonion_family_E_v0.py
# c = 512/21 (§5.3), G2 content and 64 cells (§4), perturbations (§6) (~3 min)
python3 cmp_ops_phi_to_octonion_rapidE_extra_v0.py
# Figures 1-3 (6 files, ja/en); reads the logs above
python3 plot_rapidE_figures_v0.py
```

| File | Content |
| :--- | :--- |
| `cmp_ops_phi_to_octonion_flow_E_v0.py` | period-2 check, reduction to $V_5$, eigenvalues of $D(F^2)$, $10^5$/$10^7$-step iteration |
| `cmp_ops_phi_to_octonion_family_E_v0.py` | test of the $GL(N)\times O(N)$ symmetry, breakdown of neutral directions, family $\mathbb{O}_s$ and the curve of period-2 points, circle of initial values in $V_5$ and the $\tau^{-1/2}$-law prediction |
| `cmp_ops_phi_to_octonion_rapidE_extra_v0.py` | 80-digit cubic coefficient, check of the line $L$, $G_2$ decomposition, relation to the 64 cells, $G_2$-breaking perturbations, dwell time |
| `plot_rapidE_figures_v0.py` | plotting of Figures 1–3 (ja/en) |
| `results/cmp_ops_phi_to_octonion_*_v0.txt` | output logs of the above (3 files) |
| `results/fig_rapidE_power_law_{ja,en}.png` | Figure 1 |
| `results/fig_rapidE_ring_family_{ja,en}.png` | Figure 2 |
| `results/fig_rapidE_g2_breaking_{ja,en}.png` | Figure 3 |

Dependent modules: `cmp_ops_common_v0.py`, `cmp_ops_g2_phi_spectrum_v0.py`, `bm_product_algebra_tables_v0.py` (octonion table). External libraries: NumPy, SciPy, mpmath, Matplotlib.

---

## References

### A. Self-citations
- **[S1]** N. Kihara, *Spontaneous Selection of Quaternionic and Octonionic Crystals, Cascade Melting, and Bimodal View-Angle Splitting under the Triangle-Loop Product on Cubic Arrays (Rapid Communication)*, Zenodo (2026-11-28), Concept DOI: `10.5281/zenodo.24614040` / Version DOI: `10.5281/zenodo.24614041`.
- **[A]** N. Kihara, *Schur–Casimir Stability Theorem and Product Splitting of $E_8$ in the 3D Cubic Triangle-Loop Product (Rapid Report A)*, Zenodo (2026-11-30), Concept DOI: `10.5281/zenodo.24672927` / Version DOI: `10.5281/zenodo.24672928`.
- **[D]** N. Kihara, *$E_8$ $\Lambda^3$ Maximum $7/5$, Unit-Element Instability in the Full Tensor Space, Sign Conventions of the $\kappa$ Coupling, and the Emergence of the $G_2$ 3-Form ($\lambda = +1/14$) in the 3D Cubic Triangle-Loop Product (Rapid Report D)*, Zenodo (2026-12-01), Concept DOI: `10.5281/zenodo.24688105` / Version DOI: `10.5281/zenodo.24688106`.
- **[F]** N. Kihara, *Universal Theorem for Anti-Jacobi Two-Block Positive-Eigenvalue Crystals: Unification of the $G_2$ 3-Form and the $\lambda > 0$ Crystals of $E_8$ Decompositions, and the Fibonacci Classification of Flat Gram Matrices (Rapid Report F)*, Zenodo (2026-12-01), Concept DOI: `10.5281/zenodo.24704979` / Version DOI: `10.5281/zenodo.24704980`.

### B. External references
- **[E1]** J. C. Baez, *The Octonions*, Bull. Amer. Math. Soc. **39**, 145–205 (2002).
- **[E2]** R. L. Bryant, *Some remarks on $G_2$-structures*, Proceedings of Gökova Geometry-Topology Conference 2005, 75–109 (2006).
- **[E3]** J. Carr, *Applications of Centre Manifold Theory*, Applied Mathematical Sciences **35**, Springer, New York (1981), DOI: `10.1007/978-1-4612-5929-9`.
