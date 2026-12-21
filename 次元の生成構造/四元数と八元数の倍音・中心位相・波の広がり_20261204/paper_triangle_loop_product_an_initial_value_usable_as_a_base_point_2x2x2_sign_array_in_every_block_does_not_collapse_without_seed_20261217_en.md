# An Initial Value Usable as a Base Point in the Triangle-Loop Product of a 3D Cubic Array
## — A State with a 2×2×2 Sign Array Laid at the Same Position in Every Block Does Not Collapse Without a Seed: 40,000 Steps for 8×8×8 and 64×64×64, 100 Steps for 512×512×512, and No Direction in Which a Small Perturbation Grows to First Order, Whatever the Number of Blocks —

**Author**: Noriaki Kihara (WF System Co., Ltd.)
**ORCID**: 0009-0004-6753-4020
**Date**: December 21, 2026 (v1.3; v1.2 was December 21, 2026; v1.1 and v1.0 were December 17, 2026)
**Version DOI**: 10.5281/zenodo.25467177 (v1.3; v1.2 is 10.5281/zenodo.25462879, v1.1 is 10.5281/zenodo.25325975, v1.0 is 10.5281/zenodo.25323243)
**Concept DOI**: 10.5281/zenodo.25323242
**License**: CC BY 4.0
**Positioning**: This is a report paper on numerical experiments and exact computations on the system of the triangle-loop product $\mathrm{Tri}(T)$. It follows the paper on the experiment of adding a seed to every state at every step [S]. [S] wrote "an initial value that does not degenerate in a closed system has not been found in this paper" ([S] Section 11.2) and ended without deciding how to choose the background ([S] Section 12, item 6). This paper reports that one initial value usable as a base point has been found.
**Repository**: `次元の生成構造/四元数と八元数の倍音・中心位相・波の広がり_20261204/` in `https://github.com/WurabeSeiji/ai-chat-logs-open` (the engine is `unified_engine_v2/bigexp_v0_4_sparse_seed_every_step/`, the same as in [S]). The programs, outputs and figures are also in the zip attached to the Zenodo record (Concept DOI).
**Changes in v1.1**: v1.0 was posted on XSci and received 3 AI reviews; the points raised were checked by computation, and formulas and wording were corrected. The one-step relation for $N = 8n$ (factor $4n^3$, the exchange of signs acts on $n$ basis vectors), exact counts of the growing and vanishing directions (no Jordan block), the couplings seen from every cell, the symbols, and a derivation of the relation (an anticommuting pair). The results of the numerical experiments and the outline of the claims are unchanged. The list is in Appendix D.
**Changes in v1.2**: The points raised by the 3 AI reviews of v1.1 on XSci were checked, and the following were corrected. It is now stated that "returns to itself in one step" and "the quantities that do not depend on the reading are the same at every step" hold apart from the common magnitude (an overall constant multiple is not among the changes of reading). That "the common magnitude cannot be read from inside" is a premise is written in Section 3.4. "Distance cannot be read" in Claim 5 and in the abstract was brought into line with the wording of Section 3.4 (there is no near and far across blocks). The splitting of the directions with multiplier 1 into the $40 + 48(n-1)$ moved by changes of reading and the 3 that remain was derived for every $n$ and confirmed by integer computation for $n = 1, 2, 3, 4$ (v1.1 had only $N = 16$). That the formula of Section 3.2 is a signed form of the identity for the sum of sandwiches by the generators of a Clifford algebra (Shirokov [X10]), and the relation to the literature on tensor eigenpairs (Qi [X11], Lim [X12], Kolda–Mayo [X13]), were written and cited. The results of the runs made on 12/18, after publication, in which a change of finite size is put in once, were written in Section 4.1 (the state with one cell made larger by 1/16 leaves this state after about 15,400 steps). The numerical values and the counts up to v1.1 are unchanged. The list is in Appendix E.
**Changes in v1.3**: The points raised by the 3 AI reviews of v1.2 on XSci were checked, and the following were corrected. The step that was missing in the derivation of Section 3.2 (why reversing the sign of one of the mixed labels is the same as a change of basis) was written, and it was confirmed by integer computation for the 256 arrays. "A difference of curvature from place to place" in Claim 5 and Section 3.4 was changed to "a difference from block to block", and it is now written that inside one block the cells and the couplings fall into kinds. The result of the runs with a change of finite size (the state with one cell made larger by 1/16 leaves after about 15,400 steps) was put into the abstract, and Section 4.1 now states that the 2 runs that did not leave during 100,000 steps do not show the range of attraction. The way the generators are multiplied in Section 3.3, the values of $n$ compared in Section 3.4, the note in Figure 5 with the formula for the bit length of the exponent, and the caption of Figure 1 were corrected. The numerical values and the counts do not change. The list is in Appendix F.

---

## Motivation

The aim of this research is to read out spacetime, particles, and interaction (observation) from the relations among states alone, without assuming a background spacetime.

**The axioms that are placed** (the axioms of [H15]; the table in Section 2.1 of [H11]). Axiom 0 is anonymity. States are not distinguished by giving them names or an order. The elements carry no name tags, and what can be read is only the relations that do not change under any exchange of the elements. Axiom 1 is self-consistency. It does not assume a time evolution; it is the axiom that the system becomes self-consistent when the action is repeated. The system of the triangle-loop product satisfies both.

**What should follow from the axioms** (the definitions of [H15]). [H15] lists the following as things derived from the axioms. Self-consistency in the direction of development ($U^n = I$, Definition 1). $\sum z_n^2 = 0$ (Definition 2; "the square is not the square of a norm"). Read through the central projection, this is $\sum z_n^2 = R^2$, where any $z_n$ can be read as the projection axis and $R$ may be complex (Definition 3). The system is finite, bounded, convex, and without holes (Definition 4). [H15] does not write the derivations. It is a declaration of the position.

**The reading placed in this paper**. The following is not a result of the published papers; it is the author's reading, put into writing for the first time in this paper.

- $\sum x_n^2 = R^2$ is the same relation as $\sum x_n^2 + (iR)^2 = 0$. If $R$ is counted as one of the components, $iR$, then $\sum z_n^2 = 0$ always holds, because $z_n$ need not be real. If the central projection is $(N-1)$-dimensional, this relation holds for any $N$. The only thing that is not known is the dimension. Definition 2 of [H15] writes that the relation "does not always hold; it is derived as a result in a metastable state of self-consistency." That is the wording used when $R$ is not counted among the components but placed separately; it differs from the reading above only in the way of counting. The two do not contradict each other. That $R$ may be taken on any axis is shown by [H1b]: whichever axis of the background space is chosen as the centre of projection, the structure of the map, the metric, and the curvature is identical (equivalence of the axes, Theorem 4.1; the dimension $n$ is general), and the coordinate systems centred on different axes can be transformed into one another (Theorem 6.1). Since no axis is special, taking $R$ as an axis does not break anonymity. ([H1b] is written purely as propositions of geometry and does not use the word anonymity. Connecting it with anonymity is the reading of this paper.)
- $R$ is read as the radius of the central projection [H1]. An inhabitant on the sphere cannot observe $R$ by moving only along a line. By moving so as to sweep an area, the inhabitant cannot tell the direction of $R$, but can tell its magnitude and sign. The sign meant here is the sign of $R^2$ (whether the curvature is positive or negative), not the direction of $R$ itself. Since this shows that there is a physical quantity in a direction that does not exist in the inhabitant's own spacetime, it is written with the imaginary unit.
- However many unobservable directions there are, the inhabitant cannot distinguish the axes, so only the combined curvature can be read.
- $R$ need not be constant; it varies. It only looks flat locally, and the presence of distortion can be observed.
- It is unnatural that only the direction of development has an origin. This system can continue the next development from any state.

The relation to the published papers is as follows. The published version of [H1] takes the Lorentz signature as a premise, not as something derived from the central projection, and treats $R$ as a fixed constant. The remark "an unobservable direction is represented by an imaginary axis" was removed from the published version (it remains in the history of the repository; the expression there is $i/R$, which differs in form from $iR$ above). [H1b] showed that $R$ cannot be measured as a length by an internal observer, that it can be measured as the geodesic deviation $|\xi|^2$, a quantity with the dimension of area, and that neither the sign of the coordinate nor the direction of the curvature can be distinguished from inside ([H1b] Theorem 5.2, Remark 5.1). "The direction cannot be told but the magnitude can" is established up to this point. [H1b] treated only the positive curvature $K = 1/R^2$ and writes that the quantity that reaches the inside is a positive quantity without sign, so the statement that the sign of $R^2$ can be read is not contained in [H1b]. Nor does [H1b] write that only the combined curvature can be read however many unobservable axes there are. [H6] organized, within the range of constant positive curvature, the fact that the curvature correction does not enter an expression of lengths alone and first enters with the area spanned by two directions. Reading the sign, and the wording that an inhabitant reads, are not in [H6]. [H7] showed that the minus sign appears only when an imaginary-valued coordinate is squared without conjugation, and that a nontrivial vanishing sum of squares needs at least one non-real component; but it states explicitly that the imaginary-valued coordinate is not identified with $R$, and it lists the geometric motivation for placing an imaginary-valued coordinate as the next task ([H7] Appendix B). The reading above is the author's answer to that task. [H11] says that the readable quantities are ratios and places $R$ on the unobservable side.

**Expectation**. The author expects that, with a special readout of this system, $x, y, z, t$ and $R$ can be read. However, they cannot be read from a state that is completely isotropic, stable, and without development. The readout needs a state that is not isotropic, that is developing, and that does not collapse.

**Why a base point is needed**. To separate whether a change seen after isotropy is broken is the result of the breaking or a motion the system had from the start, a state is needed for which it has been confirmed beforehand that "nothing happens unless it is broken." The scenario of the point reached in [H15] also begins with "prepare an initial value that becomes self-consistent."

The previous paper [S] showed that the degeneration to 8 cells stops and that the remaining state enters a 2×2×2 space. It also confirmed that the 8-cell state reached after the seed was put once does not move for 40,000 steps without a seed ([S] Table 3-1). But that state can be obtained only as the result of a run, and which pair of indices remains changed with the precision of the computation ([S] Section 9.1). [S] wrote "an initial value that does not degenerate in a closed system has not been found in this paper" (Section 11.2) and ended without deciding how to choose the background (Section 12, item 6).

This paper reports that one initial value usable as a base point has been found. This initial value can be placed exactly with only $\pm 1$ and 0, without going through a run; it does not collapse for a long time without a seed; and the same construction works when the size of the system is changed. Whether this is the only correct initial value is not known. It is certain that it is one of the initial values that were being sought.

This paper does not go on to the stage of placing locality. The experiment of breaking isotropy and the readout of $x, y, z, t$ and $R$ are the next tasks.

This interpretation is written first because, if only the computed results were listed without it, the paper would be about properties of mathematics and not about physics.

---

## Nature of this paper

This is a report paper. The claims are written in the following 4 kinds.

- **[Fact confirmed by runs]** A fact that can be read directly from the saved run records.
- **[Fact confirmed by exact computation]** A fact confirmed by computation in integers or fractions. No run is used.
- **[Derived consequence]** A consequence that can be derived from the formulas.
- **[Unverified inference]** An inference that has not been confirmed. It is stated as such.

The terms are the same as in [S]. The number of iterations $\tau$ is a step, not a time. The indices $(i, j, k)$ of the array are not places. One component pointed to by the indices is called a "cell."

---

## Abstract

For the system of the triangle-loop product $\mathrm{Tri}(T)_{ijk} = \sum_{pqr} T_{ipq} T_{qjr} T_{rpk}$, an initial value that does not collapse without a seed is reported.

The initial value is a 2×2×2 array with values $\pm 1$ placed at the same position in every block when the $N \times N \times N$ array is divided into 8×8×8 blocks. The 2×2×2 array is chosen from the 8, among the 256 sign arrays, for which $\mathrm{Tri}$ only exchanges signs so that the array returns after 2 steps, and for which a perturbation does not grow. The position is a pair of indices at which the runs of [S] settled.

**[Fact confirmed by runs]** The runs were made without a seed, with a 512-bit mantissa. For $N = 8$, 24 runs (3 positions × 8 arrays), and for $N = 64$, 3 runs, each for 40,000 steps. For $N = 512$, 1 run for 100 steps. At every step of every run the number of nonzero cells did not change (8; 4,096; 2,097,152), and the saved states had the same cells as the start, magnitudes equal to one another, and the expected signs.

**[Fact confirmed by exact computation]** For $N = 8n$ ($n$ is the number of blocks per index; there are $n^3$ blocks) and magnitude 1, one step of $\mathrm{Tri}$ at this state coincides exactly with a change of reading that reverses the direction of one basis vector in every block, $n$ in all, times $4n^3$ (for $N = 8$: one basis vector and the factor 4; computed directly for $N = 8 \dots 64$, and for every $n$ by the relation of the direct product). When the labels are mixed, the 2 slices become a pair that anticommutes, and the relation is derived in two lines. Since an overall constant multiple is not among the changes of reading, the quantities that do not depend on the reading are the same at every step apart from the factor decided by the common magnitude (a factor $(4n^3)^k$ for a homogeneous expression of degree $k$). For 8×8×8, of the 471 freedoms that depend neither on the reading nor on the common magnitude, the directions in which a perturbation grows to first order number 0, those that vanish with multiplier 0 number 468, and those kept with multiplier 1 number 3. The 3 numbers come from exact ranks over the rationals, and there is no Jordan block at multiplier 1 or at multiplier 0. The 3 kept ones are the 2 traces of the slices taken over the nonzero 2×2 part and the differential of $I_1 = \sum_p \mathrm{tr}(M_p M_p)$; the 3 quantities are all 0 at this state. When $n$ is increased, the growing directions remain 0 and the kept directions remain 3.

**[Fact confirmed by exact computation]** At this state the magnitudes of the couplings in one update take only 3 levels, 0, $2n$ and $4n$, and the number of levels does not increase with $n$. A nonzero cell has the same breakdown of couplings in whichever block it lies. The blocks cannot be told apart, and near and far across blocks cannot be read. The array has no edge.

This state is stable to first order, and its blocks cannot be told apart (this is what this paper calls isotropic). For that reason neither near and far across blocks nor the direction of development can be read. This paper reports it as the base point for breaking isotropy at the next stage. It is stable only to first order. In the runs with a change of finite size put in once ($N = 64$), the state with one cell made larger by 1/16 left this state after about 15,400 steps, and 1/1024 and 1/640000 did not leave it during 100,000 steps. There is an upper limit on the size of the change and on the number of steps for which it can be used as a base point (Section 4.1).

---

## Claims

1. **Initial value**: the state in which a stable period-2 sign array (2×2×2; there are 8) is placed at the same position in all blocks (inner indices $i, k \in$ one of $\{2,3\}$, $\{4,5\}$, $\{6,7\}$, and $j \in \{0,1\}$) can be placed with exact values, without random numbers.
2. **It does not collapse without a seed**: for 40,000 steps at $N = 8$ and $64$, and for 100 steps at $N = 512$, the positions of the nonzero cells, the ratios of their magnitudes, and the alternation of the signs do not change. All of the 3 positions and the 8 arrays were run at $N = 8$ (24 runs; no difference). At $N = 64$ one array was run at the 3 positions, and at $N = 512$ one array at one position. That there is no difference for the combinations that were not run follows not from the runs but from the relation of Section 3.2.
3. **Why it is rigid**: for $N = 8n$ and magnitude 1, $\mathrm{Tri}(T)_{ijk} = 4n^3 \cdot (a_i a_k)\, T_{ijk}$ ($a$ is a sequence of signs with one $-1$ in every block, $n$ in all; for $N = 8$ the factor is 4 and there is one $-1$). When the labels are mixed the 2 slices become an anticommuting pair, and the relation is derived in two lines (Section 3.2). Read without placing a basis, this state returns to itself at every step apart from the common magnitude (the overall factor $4n^3$ is not a change of reading; the treatment of the common magnitude is in Claim 5).
4. **Resistance to perturbation**: there is no direction in which a small perturbation grows to first order, whatever the number $n$ of blocks per index ($N = 8n$; exact ranks; no Jordan block). The directions kept to first order number 3 whatever $n$ is; they are the 2 traces of the slices taken over the nonzero 2×2 part and the differential of $I_1$ (for $n > 1$, summed over all triples of blocks). The splitting of the directions with multiplier 1 into the $40 + 48(n-1)$ moved by changes of reading and the 3 that remain is a derivation for every $n$, and $n = 1, 2, 3, 4$ were confirmed by integer computation (Section 3.3, v1.2).
5. **What cannot be read at this state**: the couplings have 3 levels, there is no edge, and a nonzero cell has the same breakdown of couplings in whichever block it lies (the cells that are 0 fall into 3 kinds by the number of their couplings). The blocks cannot be told apart. Near and far across blocks, a difference from block to block (including a difference between blocks of the curvature read from the way the couplings are connected), and the direction of development cannot be read (whether an index is shared can be read; inside one block the cells fall into 4 kinds by the number of their couplings and the couplings into 2 kinds by magnitude, and this splitting is the same in every block; Section 3.4). The common magnitude cannot be read from inside, under the premise that no standard of magnitude is placed outside the array (Section 3.4).
6. **What is not claimed**: that this initial value is unique. Stability against perturbations of second order and higher (up to v1.1 no run with a perturbation of finite size had been made; in the runs of 12/18, after publication, the state with one cell made larger by 1/16 left this state after about 15,400 steps; Section 4.1). Correspondence with physical quantities.

![Figure 1. The claims on one sheet. The colour on the left shows how each was confirmed (blue: saved run records; green: exact integer computation and what is derived from it; gray: what this paper does not claim). The initial value of item 1 is green because it was chosen by sorting the 256 sign arrays by integer computation. Item 6 is the list of what is not claimed; the runs of 12/18 cited there are themselves run records (Section 4.1). All numbers in the figure are read from the saved result files.](results/paper_base_point_initial_value_figures_20261217/fig1_claims_panel.png)


---

## 1. System and initial value

### 1.1 System

$T$ is an $N \times N \times N$ array of real numbers. The update is

$$\mathrm{Tri}(T)_{ijk} = \sum_{p,q,r} T_{ipq}\, T_{qjr}\, T_{rpk}$$

which is the same as equation (1) of [S]. No conjugation and no normalization are used. The runs use the same engine as [S] (no normalization, unlimited exponent, multiprecision, v0_4); the function of adding a seed is not used.

Fixing the second index and writing $(M_p)_{iq} = T_{ipq}$, the state is a set of $N$ matrices of size $N \times N$, and

$$\mathrm{Tri}(M)_j = \sum_p M_p\, M_j\, M_p$$

([Hex] Proposition 2.2(1), the sandwich identity). Each matrix is sandwiched from both sides by all the matrices and the results are added. The $M_j$ that is updated and the $M_p$ that act as the rule of the update are one and the same array.

### 1.2 The 2×2×2 sign arrays

There are 256 arrays of size 2×2×2 with values $\pm 1$. The result of applying $\mathrm{Tri}$ was examined for all of them **[Fact confirmed by exact computation]**.

| Result of $\mathrm{Tri}$ | Number of arrays |
|---|---|
| All cells become 0 | 24 |
| The magnitudes stay equal (24 of period 1, 16 of period 2) | 40 |
| The magnitudes are no longer equal | 192 |

For 8 of the 16 arrays of period 2, the multipliers of a perturbation over one period are (9, 1, 1, 1, 1, 1, 1, 1), and apart from the 9 in the direction of the common magnitude a perturbation does not grow. In this paper these 8 are called the "stable period-2 arrays."

**The meaning of "stable" in this paper**. In this paper, stable means that among the first-order multipliers over one period (2 applications of $\mathrm{Tri}$) there is none greater than 1, apart from the direction of the common magnitude. The directions with multiplier exactly 1 are kept. Stability against perturbations of second order and higher (nonlinear stability) is not claimed in this paper (Section 4.1).

An example, with the cells ordered as $(i,j,k) = 000, 001, \dots, 111$, is $(1, 1, 1, -1, -1, -1, 1, -1)$. For all 8 the total sum is 0, and $\mathrm{Tri}$ multiplies the whole by 4 and changes the sign of the 4 cells with $i \ne k$.

Program: `check_all_256_sign_arrays_2x2x2_equal_magnitude_tri_orbits_and_stability_exact_integers_20261216.py`

### 1.3 How it is placed

In the $N \times N \times N$ array ($N = 8n$), each index is split as "block number ($0 \dots n-1$) × 8 + inner index ($0 \dots 7$)." There are $n^3$ blocks.

The initial value places, in every block, a stable period-2 array on the 8 cells whose inner indices are $i, k \in P$, $j \in \{0, 1\}$, and sets the other cells to 0. $P$ is one of $\{2,3\}$, $\{4,5\}$, $\{6,7\}$, the pairs of indices at which the large cells settled in the runs of [S] ([S] Section 4.4, Appendix A).

This state is the direct product of "the $n \times n \times n$ array $A$ with all cells 1" and "the 8×8×8 content $x$." For a direct product, $\mathrm{Tri}(A \otimes x) = \mathrm{Tri}(A) \otimes \mathrm{Tri}(x)$ holds ([S] Section 8.2). Writing each index as a pair (block, inner),

$$\mathrm{Tri}(A \otimes x)_{(Ii)(Jj)(Kk)} = \sum_{PQR}\sum_{pqr} A_{IPQ}\,x_{ipq}\; A_{QJR}\,x_{qjr}\; A_{RPK}\,x_{rpk} = \mathrm{Tri}(A)_{IJK}\; \mathrm{Tri}(x)_{ijk}$$

**[Derived consequence]**. When all cells of $A$ are 1, $\mathrm{Tri}(A) = n^3 A$, so the magnitude after one step, starting from magnitude 1, is $4n^3$, and the signs change in the same way in every block.

![Figure 2. The initial value. (a) The 2×2×2 sign array, and its signs and magnitudes when Tri is applied twice (black frames: cells whose sign differs from the start). (b) Where it is put inside one 8×8×8 block (blue: the example of this figure, {6,7}; gray: the other 2 choices). (c) It is put at the same position in every block. The block numbers are not places.](results/paper_base_point_initial_value_figures_20261217/fig2_initial_value.png)

![Figure 3. Classification of the 256 sign arrays of 2×2×2. (a) The result of Tri. (b) The 40 arrays on a periodic orbit, divided by the multipliers of a perturbation over one period. This paper uses the 8 in blue; these 8 are also the only ones whose 2 slices do not commute and for which $I_1 = I_2 = 0$ (Section 3.5).](results/paper_base_point_initial_value_figures_20261217/fig3_256_sign_arrays.png)

**Display in the public viewer**. For the 3 runs of this paper ($N = 8$, $64$, $512$; position $\{6,7\}$; the array is the example of Section 1.2), all the saved steps can be seen in the public viewer (at `https://www.salesweb2.jp/unity/`, open the tab "三角形ループ積の状態" (states of the triangle-loop product) and choose the button "種なし 2" (no seed 2)). The viewer draws each nonzero cell as a sphere at the position of its indices $(i, j, k)$. There is no intention of reading the indices as places; it is an arrangement for looking.

![Figure 4. The initial value in the public viewer ($\tau = 0$). Top: the nonzero cells for $N = 8$, $64$, $512$ (red: plus, green: minus). Bottom: the whole screen of the viewer for $N = 512$. The labels on the screen are in Japanese because the viewer is in Japanese: the selected button "種なし 2" is the series "no seed 2", "マス" is the number of cells, and "表示" is the number shown. Whichever step is opened, the positions of the nonzero cells do not change and only the signs alternate from step to step.](results/paper_base_point_initial_value_figures_20261217/fig4_unity_viewer_en.png)

---

## 2. Runs without a seed

The conditions are common to all runs: no seed, 512-bit mantissa, and magnitude 1 for the initial value.

### 2.1 Quantities read

- The number of nonzero cells at each step.
- The states at the saved steps: the positions, magnitudes, and signs of the nonzero cells.
- $c(\tau) = L(\tau) - 3L(\tau - 1)$, $L(\tau) = \log_2 \sum_{ijk} T_{ijk}(\tau)^2$ (equation (2) of [S]).

At this state there are $8n^3$ nonzero cells and the magnitude $m$ becomes $4n^3 m^3$ in one step, so $c = \log_2\!\big(8n^3 (4n^3)^2\big) - 3\log_2(8n^3) = -2$ **[Derived consequence]**. It does not depend on $N$. It is the same as the value $c = -2$ at which the states degenerated to 8 cells settled in [S].

Below, $c$ is written with the definition of [S] (for the way the output of the readout programs counts it, see the note in Appendix B).

### 2.2 $N = 8$ (24 runs, 40,000 steps)

The 24 runs of 3 positions × 8 arrays were made.

**[Fact confirmed by runs]** In all 24 runs there are 8 nonzero cells at every step. At all 160 saved steps, the same 8 cells as at the start are nonzero, the magnitudes of the 8 cells are identical to one another as character strings, and the signs are as expected (the same as the start at even steps; reversed on the 4 cells with $i \ne k$ at odd steps). $c = -2$. The bit length of the exponent at the last step is 63,399. The difference between the positions and between the arrays is 0.

### 2.3 $N = 64$ (3 runs, 40,000 steps)

The array $(1,1,1,-1,-1,-1,1,-1)$ was placed in all 512 blocks. There are 3 runs, one for each of the 3 positions.

**[Fact confirmed by runs]** In all 3 runs there are 4,096 nonzero cells at every step. At all 160 saved steps the cells were the same, the magnitudes equal to one another, and the signs as expected. $c = -2$. The bit length of the exponent at the last step is 63,401. The difference of 2 from the 63,399 of $N = 8$ follows from this formula: starting from magnitude 1, the magnitude after $\tau$ steps is $(4n^3)^{(3^\tau - 1)/2}$, and its logarithm to base 2 is $(1 + \tfrac{3}{2}\log_2 n)(3^\tau - 1)$ **[Derived consequence]**. For $n = 1$ this is $3^\tau - 1$, for $n = 8$ it is $5.5$ times that, and the bit length is longer by $\log_2 5.5 \approx 2.46$. At every step the logarithm is "multiplied by 3 and increased by $2 + 3\log_2 n$"; it is not exactly tripled. That the bit length grows by $\log_2 3 \approx 1.585$ per step is the same.

### 2.4 $N = 512$ (1 run)

The same array was placed in all 262,144 blocks with $P = \{6, 7\}$ (2,097,152 nonzero cells). One step takes about 13 minutes, so 40,000 steps were not run.

**[Fact confirmed by runs]** At every step up to step 100 there are 2,097,152 nonzero cells. At all 16 saved steps ($\tau = 0, 1, 2, 9, 10, 11, 20, 30, 40, 50, 60, 70, 80, 90, 99, 100$) the cells were the same, the magnitudes equal to one another, and the signs as expected. The value of $c$ read from the steps saved consecutively ($\tau = 1, 2$; $9, 10$; $99, 100$) is $-2$. The first 10 steps took 7,945.8 seconds, and the 20 steps from 80 to 100 took 16,473.4 seconds.

The run is in 3 parts: the first 10 steps; steps 10→100 continued from that saved state (interrupted by a restart of the machine just after the state of step 80 was saved); and steps 80→100 continued from the saved state of step 80. The saved state of step 80 was used for the continuation after its number of lines and its last line were checked and its hash was recorded. The record of the interrupted run has not been deleted.

![Figure 5. Runs without a seed. Top: the number of nonzero cells at each step (all runs are drawn on top of one another). Bottom: the bit length of the common exponent. The magnitude keeps growing by a third power (and a factor $4n^3$) at every step, but the number of nonzero cells does not change. At every step the exponent is multiplied by 3 and increased by $2 + 3\log_2 n$, and the bit length grows by $\log_2 3 \approx 1.585$ per step (the note in the figure up to v1.2 said "the exponent triples").](results/paper_base_point_initial_value_figures_20261217/fig5_runs_without_seed.png)

### 2.5 What these runs confirm and what they do not

The values are powers of 2 at every step, and rounding never occurs. So these runs confirm that "if nothing is added, the state does not change within the steps that were run, for any of the 3 sizes of the system." That it does not change beyond the steps that were run follows not from the runs but from the exact relation of Section 3.2 (one step is an exchange of signs and a constant factor; $4n^3 m^2$ for $N = 8n$ and magnitude $m$) **[Derived consequence]**. What these runs test is therefore not the relation itself but that the engine and the procedure of saving and reading work as the relation says, for the 3 sizes of the system.

The 3 positions are carried into one another by a permutation of the index values, and the 8 arrays by changes of sign and exchanges of the basis vectors and of the labels (Section 3.2). Both are changes of reading, so the 24 runs at $N = 8$ are runs of one and the same state apart from the reading. That the 24 runs do not differ also follows from the covariance (Section 3.1). For the same reason no difference arises for the 7 arrays that were not run at $N = 64$, or for the positions and arrays that were not run at $N = 512$ **[Derived consequence]**.

The resistance to a small perturbation is not tested by these runs. That is treated by the exact computation of Section 3.3, to first order only.

Programs: `unified_engine_v2/bigexp_v0_4_sparse_seed_every_step/run_n8_period_2_…_20261216.py`, `run_n64_period_2_…_20261216.py`, `run_n512_period_2_…_first_10_steps_20261216.py`, `run_n512_period_2_…_continue_10_to_100_20261216.py`, `run_n512_period_2_…_continue_80_to_100_after_restart_of_the_machine_20261217.py`; the readouts are `readout_n8_…`, `readout_n64_…`, `readout_n512_…_20261216.py` (the full names are in Appendix A).

---

## 3. Why it is rigid, and what cannot be read

### 3.1 Changes of reading

There are 2 kinds of changes that commute with $\mathrm{Tri}$ ([Hex] Proposition 2.2(2), covariance, with proof). In this paper they were confirmed again exactly, also in infinitesimal form, at all the states used.

- An invertible matrix $A$ on the first index and the inverse transpose of $A$ on the third ($M_p \to A M_p A^{-1}$).
- An orthogonal matrix $B$ on the second index (it mixes the labels of the matrices).

The 3 indices are not on an equal footing. [Hex] also writes that the action is "by the same $X$, with $X$ on the first leg and $X^{-\mathsf T}$ on the third; this is not the whole of $GL(N)^3$." The first and the third are the entrance and the exit of a matrix, a dual pair that needs no length. The second is the label of the matrices, and the sum of squares is preserved.

A permutation of the values of an index is contained in these changes. Therefore the array has no edge, no vertex, and no side **[Derived consequence]**. The faces and corners seen when it is drawn as a cube belong to the way of drawing, in which an order is given to the indices.

### 3.2 Period 2 is rest when read without placing a basis

**[Fact confirmed by exact computation]** For the stable period-2 arrays,

$$\mathrm{Tri}(T)_{ijk} = 4 \cdot a_i\, a_k\, T_{ijk}, \qquad a = (1, -1)$$

holds. It is the same for the state placed in 8×8×8, where exactly one of the 8 entries of $a$ is $-1$. Multiplying by $a$ is the change that reverses the direction of one basis vector of the matrices; it is $X = \mathrm{diag}(a)$, $Y = I$ in [Hex] Proposition 2.2(2). It is a relation of the same kind as the form that Theorem 3.1 of [Hex] showed for the octonion multiplication table ($\mathrm{Tri}(T) = (d-2)\,(g \cdot T)$, where $d = 8$ is the side of the array and $g$ is the change that reverses the sign of label 0), with the change on the side of the basis instead of the side of the labels.

**With $n^3$ blocks**. At the state for $N = 8n$ and magnitude 1,

$$\mathrm{Tri}(T)_{ijk} = 4n^3 \cdot a_i\, a_k\, T_{ijk}$$

where $a$ is the sequence of 8 signs repeated $n$ times. There is one $-1$ in every block, $n$ in all, and $n$ basis vectors are reversed. At magnitude $m$ the factor is $4n^3 m^2$ ($\mathrm{Tri}$ is homogeneous of degree 3). That this holds for every $n$ follows from the relation of the direct product in Section 1.3 **[Derived consequence]**. For $n = 1, 2, 3, 4, 8$ ($N = 8 \dots 64$) it was confirmed by direct computation in the sandwich form. The 24 cases of 8 arrays × 3 positions were confirmed at $n = 1, 2$ **[Fact confirmed by exact computation]**.

**Why this relation holds (an anticommuting pair)**. For all 8 stable period-2 arrays, $S = M_0 + M_1$ and $D = M_0 - M_1$ have squares that are multiples of the identity ($S^2 = \pm 4I$, $D^2 = \mp 4I$, with opposite signs) and anticommute ($SD = -DS$) **[Fact confirmed by exact computation]**. For the example of Section 1.2, $S = 2\begin{pmatrix} 1 & 0 \\ 0 & -1 \end{pmatrix}$ and $D = 2\begin{pmatrix} 0 & 1 \\ -1 & 0 \end{pmatrix}$. By the change that mixes the labels by 45° (the second kind of Section 3.1; an orthogonal matrix), the slices become $M'_0 = S/\sqrt{2}$, $M'_1 = D/\sqrt{2}$.

In general, when the slices are $M_p = c\,E_p$ with $E_p^2 = \varepsilon_p I$ ($\varepsilon_p = \pm 1$) and $E_p E_q = -E_q E_p$ for $p \ne q$, then $E_p E_j E_p = -\varepsilon_p E_j$ for $p \ne j$ and $E_j E_j E_j = \varepsilon_j E_j$ for $p = j$, so the sandwich form gives

$$\mathrm{Tri}(M)_j = c^2 \Big( \varepsilon_j - \sum_{p \ne j} \varepsilon_p \Big) M_j$$

**[Derived consequence]**. Each slice is only multiplied by a constant. The state of this paper has $c^2 = 2$ and $(\varepsilon_0, \varepsilon_1) = (1, -1)$ or the reverse, and the coefficients are $+4$ and $-4$. That is, $\mathrm{Tri}$ reverses the sign of one of the mixed labels and multiplies by 4.

One more step is needed to see that this is the same as the form $a_i a_k$ above (a change of basis). (Written in v1.3; up to v1.2 the text said only "Seen with the original labels, this is the form $a_i a_k$ above".) Reversing the sign of a mixed label is a change on the side of the labels; seen with the original labels it is the exchange of the 2 slices ($\mathrm{Tri}(M)_0 = \pm 4 M_1$, $\mathrm{Tri}(M)_1 = \pm 4 M_0$), and that alone is not a change of basis. Write $E_+$ for the element on the side whose coefficient is $+$ ($E_+^2 = +I$). $E_+$ commutes with itself and anticommutes with the other element $E_-$, so $E_+ E_+ E_+^{-1} = E_+$ and $E_+ E_- E_+^{-1} = -E_-$. Therefore reversing the sign of one of the mixed labels is the same as the change that sandwiches the slices by $E_+$ (the first of Section 3.1, with $A = E_+$), and

$$\mathrm{Tri}(M)_j = c^2 \big( \varepsilon_+ - \varepsilon_- \big)\, E_+ M_j E_+^{-1} = 4\, E_+ M_j E_+^{-1}$$

**[Derived consequence]**. This holds for every anticommuting pair. For the 8 stable arrays of period 2, $E_+$ is $\pm\mathrm{diag}(1, -1)$ in all 8 (for the 4 with $S^2 = +4I$, $E_+ = S/2$; for the 4 with $D^2 = +4I$, $E_+ = D/2$), and the entries of $E_+ M_j E_+^{-1}$ are $a_i a_k T_{ijk}$ with $a = (1, -1)$ **[Fact confirmed by exact computation]**. For a pair whose $E_+$ is not diagonal, $\mathrm{Tri}$ is still $4\,E_+ M_j E_+^{-1}$, but it moves the positions of the cells (for example $M_0 = \begin{pmatrix} 0 & 2 \\ 0 & 0 \end{pmatrix}$, $M_1 = \begin{pmatrix} 0 & 0 \\ 2 & 0 \end{pmatrix}$ satisfy $S^2 = 4I$, $D^2 = -4I$, $SD = -DS$, but $E_+ = S/2$ is the exchange of the 2 basis vectors, and $\mathrm{Tri}$ exchanges the positions of the nonzero cells). Among the 256 sign arrays, those that satisfy $S^2 = \pm 4I$, $D^2 = \mp 4I$, $SD = -DS$ are these 8 only **[Fact confirmed by exact computation]**. Program: `check_base_point_2x2x2_sign_arrays_mixed_label_sign_flip_equals_conjugation_by_the_slice_combination_with_plus_coefficient_which_is_plus_minus_diag_1_minus1_for_all_8_stable_arrays_exact_integers_20261221.py`.

This computation uses only the squares of the slices and their anticommutation, and in that respect it is of the same kind as Theorem 3.1 of [Hex] (in the octonion multiplication table of [Hex], one label is the identity matrix and the other 7 anticommute with one another).

**Relation to a known identity (v1.2)**. $S/2$ and $D/2$ have squares $+I$ and $-I$ (or the reverse) and anticommute, so they are generators of the real Clifford algebra $C\ell_{1,1}$ (isomorphic to the algebra of all real 2×2 matrices). The formula above is a signed form of the identity for the operation that sandwiches an element of a Clifford algebra between the generators and sums. Shirokov [X10] gives, for the real Clifford algebra $C\ell_{p,q}$ (generators $e_1, \dots, e_m$, $m = p + q$),

$$\sum_{a=1}^{m} e_a^{-1}\, U\, e_a = \sum_{k=0}^{m} (-1)^k (m - 2k)\, \langle U \rangle_k$$

(Section 4.1 of [X10], stated as a particular case of Theorem 4.3; $\langle U \rangle_k$ is the part of $U$ of grade $k$). When $U$ is a generator $e_j$ the right-hand side is $-(m-2)\, e_j$. The sandwich of this paper uses $e_p$ itself, not the inverse $e_p^{-1} = \varepsilon_p e_p$, so each term carries the sign $\varepsilon_p$ and the coefficient becomes $\varepsilon_j - \sum_{p \ne j} \varepsilon_p$. When all $\varepsilon_p$ are equal, the two forms agree apart from that sign. For the $C\ell_{1,1}$ of this paper ($m = 2$), the coefficient of the form of [X10] is 0, and the coefficient of the form of this paper is $\pm 2$ ($\pm 4$ after multiplying by $c^2 = 2$). Therefore, that this state is not sent to 0 by $\mathrm{Tri}$ but to a (signed) constant multiple of itself is due to the fact that $\mathrm{Tri}$ sandwiches by the slices themselves and not by their inverses. The derivation of Section 3.2 is a direct computation of an elementary case of this identity and is not a new identity. What this paper adds is the correspondence: this relation appears as it is in the sandwich form of $\mathrm{Tri}$ and gives a change of reading times $4n^3$.

The 8 arrays form one orbit under the changes of sign of the basis vectors, the exchange of the 2 basis vectors, the changes of sign of the labels, and the exchange of the 2 labels **[Fact confirmed by exact computation]**. All of these are changes of reading, so the 8 arrays are one state apart from the reading.

Therefore the values of the cells change sign at every step and return after 2 steps because the state moves in the direction of a change of reading, and the quantities that do not depend on the reading are the same at every step apart from the factor decided by the common magnitude (for example, the quadratic quantity $I_1$ is multiplied by $(4n^3)^2$ in one step; an overall constant multiple is not among the changes of Section 3.1; "at rest" in the title of this section means apart from the common magnitude). If this state is read in a fixed basis, as a pair of quaternions or as one octonion, it looks like a back-and-forth motion in which the phase swings by 90° and returns (the computations of 12/16 in Appendix A). That swing is how it looks when the basis is fixed.

### 3.3 Resistance to a small perturbation (8×8×8, first order)

The Jacobian matrix of the map of 2 applications of $\mathrm{Tri}$ was computed exactly at this state.

**[Fact confirmed by exact computation]**

| | Number of directions |
|---|---|
| Number of cells | 512 |
| Directions moved by a change of reading | 40 |
| Common magnitude | 1 |
| Directions that depend neither on the reading nor on the magnitude | 471 |
|   of which the multiplier is exactly 1 (kept) | 3 |
|   of which the multiplier is greater than 1 (grow) | 0 |
|   of which the multiplier is 0 (vanish to first order) | 468 |

All 3 numbers are exact. The Jacobian matrix $J_2$ is a 512×512 integer matrix, and since $\mathrm{Tri}^2 x = 256\,x$, a multiplier is an eigenvalue of $J_2$ divided by 256. With ranks over the rationals obtained by integer elimination, the kernel of $J_2$ has dimension 468, the kernel of $J_2 - 256 I$ has dimension 43 (the 40 directions moved by a change of reading and the 3 kept ones), and the kernel of $J_2 - 2304 I$ has dimension 1 (the common magnitude; multiplier 9); for each of them the dimension of the kernel does not change when the matrix is squared. Since $468 + 43 + 1 = 512$, these are the only eigenvalues, and there is no Jordan block at multiplier 1 or at multiplier 0. Therefore a first-order perturbation vanishes in one period in the 468 directions of multiplier 0, and in the directions of multiplier 1 it stays as it is, without growing in proportion to the number of steps. v1.0 counted the growing and vanishing directions from floating-point multipliers. The numbers are the same.

The 3 kept directions equal in number the 3 freedoms, not depending on the reading, that the 2×2×2 system itself has.

![Figure 6. For 6 states of 8×8×8, the breakdown of the 512 directions of a small perturbation. Only the initial value of this paper has no red (growing directions) and has blue (kept directions). For the initial value of this paper all 3 numbers are exact (see the text). For the other 5 states, "kept" on the right is an exact number, and "grow" and "vanish" come from floating-point multipliers.](results/paper_base_point_initial_value_figures_20261217/fig6_first_order_stability.png)

**When the number of blocks is increased**. The initial value for $N = 8n$ is the direct product of "the $n \times n \times n$ array $A$ with all cells 1" and the 8×8×8 content $x$. $\mathrm{Tri}$ is the map $\beta(X, Y, Z)_{ijk} = \sum_{pqr} X_{ipq} Y_{qjr} Z_{rpk}$, linear in each of its 3 arguments, with the same thing put in 3 times, so the Jacobian matrix on the direct product $b \otimes \xi$ of a perturbation $b$ on the side of the blocks and an inner perturbation $\xi$ splits as

$$J(b \otimes \xi) = \beta(b, A, A) \otimes l_1(\xi) + \beta(A, b, A) \otimes l_2(\xi) + \beta(A, A, b) \otimes l_3(\xi)$$

($l_1(\xi) = \beta(\xi, x, x)$ and so on; the sum of the 3 is the Jacobian matrix of 8×8×8). Since all cells of $A$ are 1, splitting each of the block indices into "constant" and "sum 0" gives the following.

**[Derived consequence]** This splitting follows only from the linearity of $\beta$ in each argument and from all cells of $A$ being 1, so it holds for every $n$.

| Perturbation on the side of the blocks | Number | Jacobian matrix |
|---|---|---|
| All 3 indices constant | 1 | $n^3 (l_1 + l_2 + l_3)$; the problem of 8×8×8 itself |
| Exactly 1 index with sum 0 (3 kinds) | $n - 1$ each | $n^3 l_1$, $n^3 l_2$, $n^3 l_3$ |
| 2 or more indices with sum 0 | $3(n-1)^2 + (n-1)^3$ | 0 |

The Jacobian matrices in the table are determined, apart from the factor $n^3$, only by $l_1$, $l_2$, $l_3$ of 8×8×8, and the magnitude of the state also grows in proportion to $n^3$ in one step, so the multipliers over one period do not depend on $n$. Therefore, for every $n$, including $N = 64$ and $512$, the multipliers are exhausted by the computation of the 3 matrices $l_1$, $l_2$, $l_3$ of 8×8×8. Here a multiplier over one period is not an eigenvalue of the one-step $l_i(x)$ but an eigenvalue of the composition of 2 steps, $P_i = l_i(\mathrm{Tri}\,x)\; l_i(x)$, divided by 256. The state has period 2, so the multipliers are taken over the composition of 2 steps (the one-step $l_1(x)$ and $l_3(x)$ are matrices whose square is 0, and all their eigenvalues are 0).

**[Fact confirmed by exact computation]** (a check of the derivation and of the program) The formula of this splitting was compared, at $N = 16$ and for all 4,096 perturbations, with the direct computation of $\beta$, and all agreed. This comparison was made only at $N = 16$; the ground for the splitting holding for every $n$ is the derivation above.

**[Fact confirmed by exact computation]** (the multipliers of the 3 matrices of 8×8×8) For the 3 kinds with "exactly 1 index with sum 0," of the 512 directions 16 have multiplier 1 and 496 have multiplier 0, and the 16 with multiplier 1 are all directions moved by a change of reading (all exact: the kernel of $P_i$ has dimension 496 and the kernel of $P_i - 256 I$ has dimension 16, neither changes when the matrix is squared, and they add up to 512; there is no Jordan block). For the 24 cases of 3 positions × 8 arrays, the breakdown of the multipliers was the same (the comparison of the 24 cases is by floating-point multipliers; the 24 cases are carried into one another by changes of reading, so that they are the same follows from the covariance).

| $N$ | Number of cells | Change of reading | Common magnitude | Kept | Grow | Vanish |
|---|---|---|---|---|---|---|
| 8 | 512 | 40 | 1 | 3 | 0 | 468 |
| 16 | 4,096 | 88 | 1 | 3 | 0 | 4,004 |
| 64 | 262,144 | 376 | 1 | 3 | 0 | 261,764 |
| 512 | 134,217,728 | 3,064 | 1 | 3 | 0 | 134,214,660 |

The directions moved by a change of reading number $40 + 48(n-1)$, and the 88 for $N = 16$ agreed with the value obtained by counting directly the rank of all the changes.

**[Derived consequence]** (v1.2) The splitting of the $43 + 48(n-1)$ directions with multiplier 1 into the $40 + 48(n-1)$ directions moved by changes of reading and the 3 directions that remain holds for every $n$. Write the state as $T = \mathbf{1} \otimes t$ ($\mathbf{1}$ is the array of all ones on the side of the blocks, $t$ is the 8×8×8 content).

- Bound from below. Take $X = u \otimes x$ ($u$ an $n \times n$ matrix on the side of the blocks, $x$ an 8×8 matrix) as a generator of the change on the first index. The direction in which $T$ moves is $(u\mathbf{1}) \otimes \mathbf{1} \otimes \mathbf{1} \otimes (x \cdot t) - \mathbf{1} \otimes \mathbf{1} \otimes (u^{\mathsf T}\mathbf{1}) \otimes (t \cdot x)$ (with the slices as matrices, $x \cdot t$ is $x$ multiplied from the left and $t \cdot x$ is $x$ multiplied from the right; in entries $(x \cdot t)_{ipk} = \sum_c x_{ic}\, t_{cpk}$ and $(t \cdot x)_{ipk} = \sum_c t_{ipc}\, x_{ck}$, so what acts on the third index as a vector is $x^{\mathsf T}$. The side of the blocks is multiplied in the same way: $\mathbf{1}$ multiplied by $u$ from the right, written as a column vector, is $u^{\mathsf T}\mathbf{1}$. Up to v1.2 the text said "$x$ applied to the third index", which did not match the transpose on the side of the blocks). With $u = \mathbf{1}\mathbf{1}^{\mathsf T}/n$ this is a direction of a change of reading of 8×8×8 inside the sector "all 3 constant". With $u = w\mathbf{1}^{\mathsf T}/n$ ($w$ has component sum 0), $u^{\mathsf T}\mathbf{1} = 0$ and the direction is $w \otimes \mathbf{1} \otimes \mathbf{1} \otimes (x \cdot t)$. The set of all $x \cdot t$ as $x$ varies has dimension $8 \times 2 = 16$, because the 2 nonzero sheets of $t$ ($i = 2, 3$) are independent. In the same way 16 dimensions each are obtained for the third index ($u = \mathbf{1}w^{\mathsf T}/n$) and for the second index (the antisymmetric $Y = w\mathbf{1}^{\mathsf T} \otimes y - \mathbf{1}w^{\mathsf T} \otimes y^{\mathsf T}$). Different sectors are independent, so the directions moved by changes of reading number at least $40 + 3(n-1) \cdot 16$ (40 is the value for 8×8×8).
- Bound from above. The 3 linear forms that remain (the 2 traces of the slices taken over the nonzero 2×2 part and the differential of $I_1$, summed over all triples of blocks) are the 8×8×8 forms applied after summing over the blocks. Summing the direction of a generator of a change of reading over the blocks gives a constant multiple of a direction of a change of reading of 8×8×8, on which the 3 forms are 0. The 3 forms are independent on the space with multiplier 1, so the directions moved by changes of reading number at most $43 + 48(n-1) - 3$.

**[Fact confirmed by exact computation]** (v1.2) For $n = 1, 2, 3, 4$ ($N = 8, 16, 24, 32$), the rank of the directions in which all the generators of the changes (the $N^2$ of the first and third indices and the $N(N-1)/2$ of the second index) move the state was counted with integers, and 40, 88, 136, 184 were obtained (the rank modulo the prime $2^{31} - 1$; the rank modulo $p$ does not exceed the rank over the rationals, so it can be used as a bound from below). That the 3 forms are 0 in the directions of all generators, and that the 3 are independent, were also confirmed with integers for the same 4 cases. v1.1 had confirmed this splitting directly only for $N = 16$. Program: `check_base_point_state_dimension_of_the_directions_moved_by_changes_of_reading_for_n_1_to_4_rank_modulo_prime_and_trace_forms_vanish_on_them_20261221.py` (no random numbers; about 1 second). Perturbations that straddle blocks all vanish to first order, except those that amount to a change of reading.

Program: `check_first_order_multipliers_of_the_state_all_ones_times_8x8x8_content_for_any_number_of_blocks_by_sectors_exact_integers_20261217.py`; the exact spectrum and the Jordan blocks are in `check_points_raised_by_the_ai_reviews_…_20261217.py` (the full name is in Appendix A)

**Comparison with the octonion multiplication table**. For the octonion multiplication table $O_8$, [Hex] shows the following. $\mathrm{Tri}(O_8)$ is 6 times the $O_8$ in which only the slice of label 0 has its sign reversed, and it returns to $1296\, O_8$ after 2 steps (Theorem 3.1, Proposition 3.4; exact). The multipliers of the linearization of the normalized map over 2 steps are $25/9$ for 28 directions, $1$ for 210, $1/9$ for 273, and $0$ for 1 (the table of Section 4.3; a numerical computation in 512 dimensions), and the 28 unstable directions have no weight on the nonzero cells of the table. The changes that do not move the table form a 22-dimensional space (Section 4.3).

The computation of this paper obtained the same numbers independently. The directions moved by a change of reading number 70 ($= 92 - 22$); of the 441 directions that depend neither on the reading nor on the magnitude, 28 grow (multiplier about 2.778), 273 vanish (about 0.111), and 140 have multiplier exactly 1. The 140 corresponds to the 210 of [Hex] minus the 70 directions moved by a change of reading. What this paper adds is the exact count of the 140 directions with multiplier exactly 1 (the spectrum of [Hex] is a floating-point computation).

The multiplication table cannot be used as a base point because a perturbation grows in 28 directions. The initial value of this paper has no growing direction.

### 3.4 What cannot be read at this state

**Coupling**: how much the new value of one cell depends on the value of a cell (its own value included) in one update (the derivative; an entry of the Jacobian matrix) is called the coupling.

**[Fact confirmed by exact computation]** The coupling between cells that share no index is 0 whatever the state. At the state of this paper, the couplings seen from one nonzero cell are as follows.

| $N$ | $n$ | Number of cells with nonzero coupling (the cell itself included) | Magnitudes of the coupling |
|---|---|---|---|
| 8 | 1 | 5 | 2 and 4 |
| 64 | 8 | 376 | 16 and 32 |
| 128 | 16 | 1,520 | 32 and 64 |
| 256 | 32 | 6,112 | 64 and 128 |
| 512 | 64 | 24,512 | 128 and 256 |

At all 5 points the magnitudes are $2n$ and $4n$, the number is $6n^2 - n$, and of these the ones with $4n$ number $n$. This number includes the 1 coupling of the cell to itself (magnitude $2n$); the couplings to other cells number $6n^2 - n - 1$. The magnitude $4n$ appears only for cells that share 2 indices. Dividing the pairs of cells by the number of shared indices (0, 1, 2, 3) is the same as dividing them by the distance (3, 2, 1, 0) in the Hamming graph $H(3, N)$ ([X1] Section 9.2, [X9] Section 3.1). However, in the Hamming graph the 3 coordinates are on an equal footing, whereas $\mathrm{Tri}$ does not treat the 3 indices equally. The magnitude of the coupling is not determined by the distance alone, and the values above come from the computation of this paper. At $N = 64$, the breakdown was the same when the cell in question was moved to another block.

![Figure 7. Couplings. (a) At $N = 64$, the couplings seen from one nonzero cell, divided by the number of shared indices. (b) The number of cells with nonzero coupling (points: computed values; line: $6n^2 - n$). (c) The magnitudes of coupling that appear (points: computed values; lines: $2n$ and $4n$).](results/paper_base_point_initial_value_figures_20261217/fig7_coupling.png)

Programs: `check_n64_coupling_of_one_cell_to_every_other_cell_…_20261216.py`, `check_coupling_values_of_one_cell_in_one_tri_step_for_n_8_64_128_256_512_…_20261216.py` (the full names are in Appendix A)

**The formula for every $n$**. For the same reason as in Section 3.3, the entries of the Jacobian matrix at the state for $N = 8n$ are, with each index written as a pair (block, inner),

$$\frac{\partial\, \mathrm{Tri}(T)_{(Ii)(Jj)(Kk)}}{\partial\, T_{(Aa)(Bb)(Cc)}} = n \Big[ \delta_{IA}\,(l_1)_{ijk,\,abc} + \delta_{JB}\,(l_2)_{ijk,\,abc} + \delta_{KC}\,(l_3)_{ijk,\,abc} \Big]$$

**[Derived consequence]**. The block numbers enter only through whether they are equal. Therefore the numbers and magnitudes of the couplings are counted, for every $n$, from the entries of $l_1$, $l_2$, $l_3$ of 8×8×8. This formula was compared with the Jacobian matrix built directly at $N = 8$ and $N = 16$, for all rows and columns, and all agreed **[Fact confirmed by exact computation]**. From this formula the numbers and magnitudes of the couplings were counted for $n = 1, 2, 8, 64$. The 3 rows $n = 1, 8, 64$ of the table above agree with the values counted from this formula ($n = 2$ is not in the table above, and $n = 16, 32$ were not counted from this formula; the 5 rows of the table above are values computed directly as the couplings seen from one cell).

**The couplings seen from every cell**. The table above is as seen from a nonzero cell. Counted for all 512 cells of one block, the cells fall into the following 4 kinds **[Fact confirmed by exact computation: counted from the formula above for $n = 1, 2, 8, 64$; the expressions in the table are the forms that fit these 4 points]**. The count is the same on the side where the new value of the cell depends on other cells (a row of the Jacobian matrix) and on the side where the new values of other cells depend on the cell (a column).

| Cell | Number per block | Coupling to itself | Number of couplings to other cells | Magnitudes |
|---|---|---|---|---|
| Nonzero cell | 8 | $+2n$ (the 4 cells with $i = k$), $-2n$ (the 4 cells with $i \ne k$) | $6n^2 - n - 1$ | $2n$ and $4n$ ($n$ of them at $4n$) |
| Cell that is 0 ($i, k \in P$ and $j \notin \{0, 1\}$) | 24 | $\pm 2n$ | $2n^2 - 1$ | $2n$ |
| Cell that is 0 (the others that have couplings) | 48 | 0 | $2n^2$ | $2n$ |
| Cell that is 0 (without couplings) | 432 | 0 | 0 | – |

The nonzero cells have the same breakdown of couplings to other cells, all 8 of them, and in every block. The cells that are 0 can be told from the nonzero cells by the number of their couplings, and they fall into 3 kinds among themselves. v1.0 wrote "the view is the same from every cell," but what had been computed was the couplings seen from a nonzero cell.

The levels of the coupling are the 3 levels 0, $2n$, $4n$, and the number of levels does not increase when $N$ is made larger. Since a nonzero cell has the same breakdown in every block, the blocks cannot be told apart, and which block one is in cannot be read. What can be read from the couplings goes only as far as whether an index is shared. The coupling to a cell that shares no index is 0, and this is the form of $\mathrm{Tri}$, whatever the state. The block numbers enter only through whether they are equal, so there is no near and far that changes by degrees across blocks. This is a result of all the magnitudes of the values being equal. The coupling is a sum of products of 2 values of the state, so when the values are $\pm 1$ it becomes a count of numbers, and no information on magnitude enters.

**The common magnitude**: a state of magnitude $m$ becomes $4n^3 m^3$ in one step **[Derived consequence]**. It grows if $m > 1/\sqrt{4n^3}$, decreases if smaller, and does not change if exactly equal. In logarithm, the deviation from this threshold triples at every step. However, since the common magnitude cannot be read from inside, whether it is growing or decreasing cannot be distinguished from inside either.

Here "cannot be read from inside" is a wording under the following premise (stated explicitly in v1.2). The readout uses only the ratios between the components of the array and the ratios, with degrees matched, between quantities that do not depend on the reading. No unit serving as a standard of magnitude is placed outside the array. Under this premise $T$ and $mT$ ($m > 0$) give the same readout. This is a premise that this paper places, not a result derived by computation. If a standard is placed outside, the common magnitude can be read as a quantity that changes at every step (the statement about the threshold above is that reading). "Returns to itself in one step" in Claim 3 is a wording under this premise.

**On the curvature read from the way the couplings are connected (v1.3)**. This paper does not define a curvature. "Curvature" in Claim 5 means the value obtained when a curvature per edge or per vertex, such as those of [X2] and [X3b] in Section 5.3, is applied to the graph whose edges are the pairs of cells with a nonzero coupling. This graph is not uniform inside one block. The cells fall into 4 kinds by the number of their couplings (the table above), and the couplings between nonzero cells fall into those of magnitude $2n$ and those of magnitude $4n$. Therefore the curvature per edge is not a single value. What can be said is that this splitting is the same in every block, that is, that there is no difference between blocks. A block is not a place (the section on motivation, Appendix C), and what is said here to be unreadable is "a difference from block to block". "A difference of curvature from place to place" up to v1.2 was changed to this meaning.

**Summary**: this state is uniform over the blocks, has no development, and has no large or small among its couplings across blocks. Neither near and far across blocks, nor a difference from block to block (including a difference of curvature), nor the direction of development can be read. What can be read goes only as far as whether an index is shared. This is not a defect; it is what being a base point consists of.

### 3.5 The number of freedoms that do not depend on the reading

**[Fact confirmed by exact computation]** At a general state of $d \times d \times d$ with side $d$, the number of directions moved by a change of reading is $d^2 - 1 + d(d-1)/2$ (confirmed for $d = 2 \dots 8$). For 8×8×8 it is 91, the freedoms that do not depend on the reading number 421, and 420 apart from the common magnitude. At a general state the rank of the Jacobian matrix of $\mathrm{Tri}$ is 512, and $\mathrm{Tri}$ is locally invertible.

The quadratic quantities that do not depend on the reading are $I_1 = \sum_p \mathrm{tr}(M_p M_p)$ and $I_2 = \sum_p (\mathrm{tr} M_p)^2$. $I_1$ is a square with neither transposition nor conjugation; it is not a norm. The ratio $I_1 / I_2$ was not preserved by $\mathrm{Tri}$ at a general state.

**[Fact confirmed by exact computation]** For the 8 stable period-2 arrays, $I_1 = I_2 = 0$, and they are 0 after $\mathrm{Tri}$ as well. The 2 slices satisfy $M_0^2 = M_1^2 = 0$ and do not commute with each other (example: $M_0 = \begin{pmatrix} 1 & 1 \\ -1 & -1 \end{pmatrix}$, $M_1 = \begin{pmatrix} 1 & -1 \\ 1 & -1 \end{pmatrix}$, $[M_0, M_1] = \begin{pmatrix} 0 & -4 \\ -4 & 0 \end{pmatrix}$). $M_0 + M_1$ and $M_0 - M_1$, obtained by mixing the labels, anticommute. For each of the other 32 arrays on a periodic orbit, the 2 slices commute. The 8 unstable arrays of period 2 have $I_1 = 0$, $I_2 = 8$, and the 24 fixed ones have $I_1 = 8$. That is, among the 256, the stable period-2 arrays are the only set, among the arrays on a periodic orbit, whose 2 slices do not commute, and the only set for which both quadratic quantities that do not depend on the reading are 0.

**Relation to the 8-cell state of [S]**. The 8-cell state to which the runs of [S] fell has the form $M_j = a_j I + b_j J$ ($J = \begin{pmatrix} 0 & 1 \\ -1 & 0 \end{pmatrix}$), and its 2 slices commute ([S] Section 8.2). Reading the saved states again (seed 1 and seed 2, 3 steps each from $\tau = 5000$, 512 bits), the deviation from this form is $10^{-148}$ or less in relative value, the commutator is $10^{-152}$ or less, $I_1$ and $I_2$ are not 0, and the ratio $I_1/I_2$ changed at every step (seed 1: $0.474 \to 0.181 \to -1.640$) (**[Fact confirmed by runs]**: the states saved by the runs of [S] were read; the 8 cells were divided by the largest cell for reading; the division is only on the side of the readout, and the states were not changed). Whether the 2 slices commute does not change under a change of reading ($X$ on the first index, the inverse transpose of $X$ on the third, an orthogonal matrix on the second) **[Derived consequence]**. Therefore the initial value of this paper is not a rereading of the 8-cell state of [S]; it is a different state. Among the $\pm 1$ arrays on a periodic orbit, the ones that have the same form $a_j I + b_j J$ as the 8-cell state of [S] are the 8 unstable arrays of period 2 (example: $M_0 = M_1 = I + J$). What the two have in common is the positions of the nonzero cells and $c = -2$. The state of [S] has $c = -2 - 2\log_2\cosh\delta$ with $\delta \ne 0$, and $I_1/I_2$ moves from step to step. The state of this paper has $c$ exactly $-2$, and none of the quadratic quantities that do not depend on the reading moves.

Program: `check_stable_period_2_sign_arrays_versus_the_8_cell_state_of_the_seed_runs_do_the_two_slices_commute_and_square_invariants_20261217.py`

**The content of the 3 kept freedoms**. **[Fact confirmed by exact computation]** The "3 directions kept with multiplier exactly 1" of Section 3.3 are the following 3 linear forms (all 3 are 0 on the directions of a change of reading and on the direction of the state itself, have multiplier exactly 1 over one period, and are independent of one another, of rank 3).

- The trace of the slice of label 0, $\mathrm{tr}\, M_0$ (the trace on the nonzero 2×2 part)
- The trace of the slice of label 1, $\mathrm{tr}\, M_1$ (likewise)
- The differential of $I_1 = \sum_p \mathrm{tr}(M_p M_p)$

For all 3, the nonzero cells lie only among the 8 cells of the state. That is, the 3 kept ones are all of the freedoms, depending neither on the reading nor on the magnitude, that the 2×2×2 system itself has. For a pair of 2×2 matrices, the quantities that do not depend on the reading are built from the vector of traces $v = (\mathrm{tr} M_0, \mathrm{tr} M_1)$ and the symmetric matrix $S_{pq} = \mathrm{tr}(M_p M_q)$ ($I_2 = |v|^2$, $I_1 = \mathrm{tr}\, S$, and so on). The state of this paper has $v = 0$, $S = \begin{pmatrix} 0 & 4 \\ 4 & 0 \end{pmatrix}$, and lies at the point where the 3 quantities $\mathrm{tr} M_0$, $\mathrm{tr} M_1$, $I_1$ are all 0. The differential of $I_2$ is 0 at this point, so the traces themselves appear in place of $I_2$. The trace over the whole of 8×8×8 (the sum over the 8 indices) was not a linear form with multiplier 1.

For $N = 8n$ ($n > 1$), the 3 kept ones are the 3 linear forms above summed over all triples of blocks $(I, J, K)$ (the row "all 3 constant" of the table in Section 3.3). At $N = 16$ it was confirmed that these 3 are 0 on the directions of the changes of reading and on the direction of the state itself, and that their multiplier over one period is exactly 1. The sum of the differentials of $I_1$ is the differential of $I_1$ of the 16×16×16 array itself. On the other hand, the trace of one whole 16×16 slice (the sum over only the part where the block numbers of the first and third indices are equal) was not a linear form with multiplier 1 **[Fact confirmed by exact computation]**. For $n > 1$, "the trace of a slice" means the sum over all triples of blocks.

Therefore, when a small perturbation is put into this state, only the components that shift the traces of the slices and $I_1$ away from 0 are kept to first order; the rest is absorbed into a change of reading or vanishes. The 8-cell state of [S] is a state whose traces and $I_1$ are not 0, and it lies on the side to which these 3 are shifted from the state of this paper (**[Unverified inference]**: being kept to first order and how a state shifted by a finite amount moves are different questions, and the latter has not been computed).

Program: `check_content_of_the_3_freedoms_kept_to_first_order_at_the_stable_period_2_state_which_invariants_they_are_exact_20261217.py`; $N = 16$ is in `check_points_raised_by_the_ai_reviews_…_20261217.py`

Program for the count of freedoms (the first paragraph of this section): `check_count_of_freedoms_of_the_n_cubed_array_that_do_not_depend_on_the_reading_and_of_those_kept_by_tri_exact_integers_20261217.py`; analysis record: `分析記録_読み方によらない自由度の数え上げとTriで保たれる自由度_20261217.md`

---

## 4. Limits and the next stage

### 4.1 What this paper does not say

- **Uniqueness**: it is not said that this initial value is the only base point. The 24 cases of this paper (8 arrays × 3 positions) are carried into one another by changes of reading, so apart from the reading they are one state. Arrays whose values are not $\pm 1$, and contents larger than 2×2×2, have not been examined. The formula of Section 3.2 holds for any number of slices whose squares are $\pm$ multiples of the identity and which anticommute with one another. States with such a set as their content are the next candidates **[Unverified inference: that each slice is only multiplied by a constant, when the coefficient is not 0, follows from the formula; whether a perturbation grows has not been computed]**.
- **Resistance to perturbation**: what was confirmed is up to first order. Of the 471 directions, 468 have multiplier 0, so where they go is decided by the terms of second order. How the directions with multiplier 0, and the 3 directions kept with multiplier 1, move at second order and higher has not been looked at by formulas. Up to v1.1, no run with a perturbation of finite size had been made either. The results of the runs made on 12/18, after publication, are written in the next item. For systems larger than $N = 16$, the Jacobian matrix itself was not built; the count was made with the splitting derived from the structure of the direct product (the formula of the splitting was compared for all perturbations at $N = 16$). The numbers of growing and vanishing directions of the states used for comparison, such as the octonion multiplication table, come from floating-point multipliers.
- **Runs in which a change of finite size is put in once (v1.2; the runs of 12/18, record [D6])**: **[Fact confirmed by runs]** $N = 64$, the state with one array placed at the position $i, k \in \{6, 7\}$, no seed, 512 bits. The change was put into the initial value only once. (a) In the 7 runs in which the array of one block was replaced by one of the other 7 stable arrays, the nonzero cells stayed 4,096 for 5,000 steps, the signs of the replaced block returned in one step to the same arrangement as the surroundings, and the ratios of the magnitudes of the cells were decided by step 10 and did not change after that in a 6-digit display. (b) In the 3 runs in which only one cell was multiplied by $(1 + \varepsilon)$, the nonzero cells stayed 4,096 for 5,000 steps, but the state does not stop. $I_1$ divided by the sum of squares keeps increasing (from $3.06 \times 10^{-5}$ to $5.10 \times 10^{-5}$ for $\varepsilon = 1/16$). The differential of $I_1$ is one of the 3 directions kept to first order (Section 3.3). Run to 100,000 steps, $\varepsilon = 1/16$ leaves $c = -2$ at $\tau = 15{,}414$, arrives at $c = 0$ at $\tau = 15{,}423$, and becomes a product of three vectors (the deviation from the product form is at the end of the mantissa). After that it does not move up to 100,000 steps. For $\varepsilon = 1/1024$ and $1/640000$, $c$ stays at $-2$ without change in a 12-digit display for the 100,000 steps. Therefore this state is stable to first order, but against a change of finite size it is left after about 15,400 steps when one cell is made larger by 1/16. There is an upper limit on the size of the change and on the number of steps for which it can be used as a base point. Whether $1/1024$ and $1/640000$ leave it beyond 100,000 steps is not decided by these runs. That they did not leave during 100,000 steps does not show that these 2 runs are inside the range of attraction. The run that left moves along a direction that remains at first order (the derivative of $I_1$). The motion along the directions that remain at first order is decided by the terms of second and higher order, and this paper has not examined with what power of $\varepsilon$ the number of steps until leaving grows. If it were proportional to $\varepsilon^{-2}$, the about 15,400 steps of $1/16$ would become about $6.3 \times 10^{7}$ steps for $1/1024$ ($15{,}400 \times 64^2$), far beyond the 100,000 steps that were run. Measuring the step of leaving for several values of $\varepsilon$, and obtaining the second-order formula for the 3 directions that remain and the 468 that vanish at first order, are needed to decide the range in which the state can be used as a base point (v1.3; pointed out by the review of XSci).
- **The scope of "no growing direction"**: it is a statement about the 471 directions that remain after removing the direction of the common magnitude (multiplier 9) and the 40 directions moved by a change of reading. The map $\mathrm{Tri}$ itself has a growing direction, the common magnitude.
- **Runs**: since no rounding occurs in the runs, the runs do not test the resistance to perturbation. What the runs confirm is that the engine and the procedure work as the relation of Section 3.2 says (Section 2.5). $N = 512$ goes up to 100 steps.
- **Correspondence with physical quantities**: the numbers counted (3, 420, and so on) have not been matched to conserved quantities of physics.

### 4.2 Conditions for refutation

- If $N = 512$ is run beyond 100 steps and any of the number, the positions, the ratios of magnitudes, or the signs of the nonzero cells changes, then Claim 2 holds for $N = 512$ only up to that step.
- If, in a run with a small perturbation put into this state, the perturbation grows, then this state is not stable against perturbations of second order and higher. Claim 4 is a claim within first order and so is not broken, but there is then an upper limit on the size of the perturbation for which the state can be used as a base point. In the runs of 12/18 this actually happened for the state with one cell multiplied by $(1 + 1/16)$ (Section 4.1; v1.2).

### 4.3 The next stage [Unverified inference]

For the readout to work, a state is needed that is not isotropic, that is developing, and that does not collapse. In the state of this paper the arrangement of the blocks has the form of a product of 3 vectors (all cells 1; the rank-1 crystal of [Hex] Proposition 2.2(3)), so the blocks cannot be distinguished from one another. If a seed is put into all blocks in the same form, this form is preserved. If it is put into only 1 block, the form is broken. The next experiment is to break the form of the blocks starting from this base point and to see whether large and small appear among the couplings and whether the quantities that do not depend on the reading move from step to step.

One term of $\mathrm{Tri}$, $T_{ipq} T_{qjr} T_{rpk}$, is a closed loop of 3 sides, the smallest shape that encloses an area. How this loop corresponds to "the magnitude and sign of $R$ can be read by sweeping an area," written in the Motivation, is to be checked at a state in which isotropy is broken.

---

## 5. Cited literature and its relation to this paper

All the cited literature was read in the body text, and the places cited were identified by section, equation, and table numbers. Where something could not be read, that is stated.

### 5.1 Self-citations: used for the claims of this paper

| Reference | Place cited | Content used by this paper | Content added by this paper |
|---|---|---|---|
| [S] | Section 1.1 eq. (1), Section 1.2 eq. (2) | Definitions of $\mathrm{Tri}$ and $c(\tau)$ ($L$ is the logarithm of the sum of squares) | – |
| [S] | Section 3, Section 4.4, after eq. (3) of Section 4.6 | The large cells of the 8-cell state have inner indices $i, k$ in the pair $\{6,7\}$ (seed 1) or $\{2,3\}$ (seed 2), and $j$ in $\{0,1\}$. The candidate pairs are $\{2,3\}$, $\{4,5\}$, $\{6,7\}$ | An array of $\pm 1$ is placed on those 8 cells without going through a run |
| [S] | Table 3-1, Table 8-1, Section 8.2 | The 8-cell state does not move for 40,000 steps without a seed, and $c$ is about $-2$ ($-2.000000003$, $-2.000000110$). $c = -2 - 2\log_2\cosh\delta$ | The initial value of this paper has $c$ exactly $-2$. The 8-cell state of [S] has the form in which the 2 slices commute, and it is a different state that cannot be carried into the initial value of this paper (whose slices do not commute) by a change of reading (Section 3.5) |
| [S] | Section 8.2 | For a direct product $X \otimes Y$, $\mathrm{Tri}(X \otimes Y) = \mathrm{Tri}(X) \otimes \mathrm{Tri}(Y)$ (stated as a derived consequence; the formulas of the derivation are not written) | The initial values for $N = 64$ and $512$ are made as the direct product with the arrangement of blocks with all cells 1. The formula of the derivation is written in Section 1.3 |
| [S] | Section 9.1 | Which pair remains changes with the precision ($\{4,5\}$ at 256 bits, $\{6,7\}$ at 512 bits, $\{2,3\}$ at 1024 bits) | The initial value of this paper is placed by choosing the pair. There is no difference in the result among the 3 pairs |
| [S] | Section 11.1, Section 11.2, Section 12 item 6 | "An initial value that does not degenerate in a closed system has not been found in this paper." The way of choosing the background is not decided | One initial value that does not collapse without a seed is reported |
| [S] | Section 2.8, Appendix B | Build of the engine v0_4 (`make`, GMP 6.3.0, `-std=c++17 -O3`) | The engine has not been changed |
| [Hex] | Proposition 2.2(1) | The sandwich identity $\mathrm{Tri}(T)_{\cdot j \cdot} = \sum_p M_p M_j M_p$ | – |
| [Hex] | Proposition 2.2(2) and the remark after it | Covariance: $X \in GL(N)$ on the first index, $X^{-\mathsf T}$ on the third, $Y \in O(N)$ on the second. The action is by the same $X$ and is not the whole of $GL(N)^3$ | Confirmation of the infinitesimal form at all the states used. The number of freedoms that do not depend on the reading (side $d = 2 \dots 8$) |
| [Hex] | Proposition 2.2(3) | Rank-1 crystal: $\mathrm{Tri}(T) = (y \cdot y)(z \cdot x)^2\, T$ | At the state with all cells 1, the multipliers of the 490 directions that do not depend on the reading are all 0 |
| [Hex] | Theorem 3.1, Proposition 3.4 | $\mathrm{Tri}(O_8)$ is 6 times the $O_8$ with the sign of label 0 reversed; $1296\,O_8$ after 2 steps. An exact orbit of period 2 | For the stable period-2 sign arrays as well, a relation of the same kind holds with the change of sign on the side of the basis. The derivation as an anticommuting pair (Section 3.2) |
| [Hex] | The table and text of Section 4.3 | The multipliers over 2 steps at $O_8$: $25/9$ for 28, $1$ for 210, $1/9$ for 273, $0$ for 1 (numerical computation). The stabilizer subalgebra is 22-dimensional | Agreement by an independent computation. The exact number, 140, of directions with multiplier exactly 1 |
| [Hex] | Section 13 | The sandwich product $a b a$ has the same form as the quadratic representation of a Jordan algebra (stated as a suggestion; not investigated) | – (not examined in this paper either) |
| [Err] | Abstract, Section 2 | The run system that abolished the per-step division by the norm and holds the values with an unlimited integer exponent and a multiprecision mantissa | – (this paper uses v0_4 of [S]; the lineage is in [S] Section 2.1) |

[Hex] gives the rate of departure $5/3$ as the square root of the multiplier $25/9$ obtained numerically, and the observed value is about 1.67 (Sections 5.1 and 11.2). It is not an exact proof. The multiplier of about 2.778 in this paper is also a floating-point value.

[Err] uses the word "reference point" for a result that passed re-verification at 2 precisions. The "base point" of this paper is a state used as the starting point of the experiment of breaking isotropy; the meaning is different.

### 5.2 Self-citations: cited as motivation

They are not used as grounds for the claims of this paper (Sections 2 and 3).

| Reference | Place cited | What the original says | What the original does not say |
|---|---|---|---|
| [H15] | Axiom system, Section 1 | Axiom 0, anonymity; Axiom 1, self-consistency ("the axiom that the system becomes self-consistent when the action is repeated"). Whether Axiom 2, interaction = observation, is an axiom or a derivation is left as a task | The wording "what cannot be distinguished is the same thing" |
| [H15] | Axiom system, Section 2, Definitions 1–4 | $U^n = I$ (self-consistency in the direction of development). $\sum z_n^2 = 0$ is a result in a metastable state of self-consistency, not an assumption, and the square is not the square of a norm. Read through the central projection, $\sum z_n^2 = R^2$; any $z_n$ can be read as the projection axis, and $R$ may be complex. The system is finite, bounded, convex, without holes | The derivations. The words "closed" and "without boundary." That $\sum z_n^2 = 0$ always holds |
| [H15] | Point reached, Section 1 | The scenario of preparing, at a highly symmetric initial value, an initial value that becomes self-consistent, and adding a slight seed ("the present prediction") | A claim as a result |
| [H11] | The table of Section 2.1 | A1 anonymity (Axiom 0): there are no name tags, and no special origin, coordinates, distance, sign, or type. What can be read is only the relations that do not change under exchange. A2 self-consistency (Axiom 1) | – |
| [H11] | Section 4.1, Section 5 | Multiplying by the same unit from both sides, $q \mapsto u q u^{-1}$, does not move the scalar part and rotates the vector part. The quantity readable at the stage of the central projection is the ratio $v/q_0$ | That an absolute magnitude can be read |
| [H9] | "Anonymity and the Minimal Unit of Information," Section 2 | The numbering of the edges is a gauge of $S_N$, and only $S_N$ invariants can be read (a hypothesis and exploratory paper) | Calling anonymity an axiom |
| [H10] | Abstract, Section 3, Section 7 | Placing things exactly on a finite cyclic group, not approximately. The possibility that treating $\tau$ specially as the direction of the update conflicts with anonymity. Closure by $U^K = I$ | The sentence "random numbers are not used"; the sentence that the direction of development has no origin |
| [H1] | Section 2.1 eq. (2.1), Section 1.2, Appendix C | The central projection (gnomonic projection) of the sphere. The induced metric of the Lorentzian version coincides with the Beltrami coordinates of de Sitter space (a result of prior work). The Lorentz signature is a premise | Representing the direction of $R$ by an imaginary axis (a remark removed from the published version; $i/R$ in the version in the history). That $R$ varies |
| [H1b] | Section 4 Theorem 4.1, Section 6 Theorem 6.1 | Whichever axis of the background space is chosen as the centre of projection, the structure of the map, the metric, and the curvature tensor is identical (the dimension $n$ is general). The coordinate systems centred on different axes can be transformed into one another | The word anonymity. Counting $R$ as the component $iR$ |
| [H1b] | Section 5 Theorem 5.2, Remark 5.1 | $R$ cannot be measured as a length by an internal observer. It can be measured as the geodesic deviation $\lvert\xi\rvert^2$ (dimension of area). Neither the sign of the coordinate nor the direction of the curvature can be distinguished from inside. The range of positive curvature $K = 1/R^2$ | That the sign of $R^2$ can be read. That only the combined curvature can be read however many unobservable axes there are. That $R$ varies |
| [H6] | Section 0.1 item 4, Section 3 | The curvature correction does not enter an expression of lengths alone and first enters with the area spanned by two directions (constant positive curvature; as an organizing principle) | The wording that an inhabitant reads; reading the sign |
| [H7] | Sections 5.1, 5.3, 5.4, Appendix B | The minus sign appears only when an imaginary-valued coordinate is squared without conjugation. A nontrivial vanishing sum of squares needs a non-real component. The imaginary-valued coordinate is not identified with $R$. "Invisible" is limited to its meaning in the notation. The geometric motivation for placing an imaginary-valued coordinate is the next task | That $\sum x_n^2 = R^2$ and $\sum x_n^2 + (iR)^2 = 0$ are the same relation |

"The reading placed in this paper" in the Motivation is the content corresponding to the right-hand column of this table, put into writing for the first time in this paper.

### 5.3 External literature

The external literature is listed to show which of the already known structures the results of this paper are close to. It is not used as grounds for the claims of this paper. Except for [X1] and [X3], the body texts were read (for [X10], Section 4.1; for [X11]–[X13], the range read in order to write Section 2.5 of v1.4 of [Hex]). [X3] is available only on a paid page and could not be read, so its definition was confirmed in the body text of [X3b], which cites it. [X1] is a book and could not be read, so its definitions were confirmed in the publicly available [X9] and on the authors' page.

| Reference | Place cited | Content that can be cited | Difference from this paper |
|---|---|---|---|
| [X1], [X9] | [X1] Section 9.2 (according to [X9] Section 3.1); [X9] Section 3.1 | The Hamming graph $H(d, q)$: the words of length $d$ are the vertices, adjacent when they differ in exactly 1 place; the distance is the number of differing coordinates; diameter $d$; distance-regular | The 3 coordinates are on an equal footing. A map like $\mathrm{Tri}$ is not treated. What can be cited is the definition and the terms |
| [X2] | Definition 3, Example 8, Proposition 26 | A Ricci curvature defined by the transportation distance on a space given a distance and transition probabilities from each point. It can be used on graphs. $1/N$ on the discrete cube $\{0,1\}^N$ | The distance is an input, not something made from the couplings. Rereading the couplings as transition probabilities needs a normalization (a division). At a uniform state the curvature is not "undefined" but "the same value everywhere" |
| [X3], [X3b] | The body of [X3] was not read. [X3b] Sections 2.2–2.3, eqs. (6), (7), (11) | A curvature is defined for each 1-dimensional cell (edge) of a cell complex from the combinatorial structure and the weights. For a graph (a 1-dimensional complex without faces) it is determined only by the weight of the edge, the weights of the vertices at its 2 ends, and the weights of the edges adjacent to it ([X3b] eq. (11)). If all weights are 1, eq. (11) gives $4 - \deg v_1 - \deg v_2$ (a computation of this paper putting 1 into eq. (11); [X3b] does not write this form) | It is a value per edge, and if all vertices have the same degree it is the same value on all edges. What this paper says goes only as far as "a difference from place to place cannot be read." [X3b] does not treat the case with triangles (2-dimensional cells) |
| [X4] | Sections I, III, VI | Degrees of freedom are placed on the edges of the complete graph, and the dynamics is invariant under permutation of the vertices. Highly connected at high temperature. It is argued, without proof, that a lattice-like form appears at low temperature | It has a quantum Hamiltonian and a temperature. The Hamiltonian is chosen so that a low-dimensional lattice is favoured |
| [X5] | Section VI, Table I, Section I | The high-temperature phase is permutation symmetric and has no locality. The low-temperature phase has far fewer edges, and the permutation invariance is broken to translation invariance. Evidence was given for the 2-dimensional hexagonal lattice; the 3-dimensional lattice is future work | As above. It is about phases in thermal equilibrium, not a time evolution |
| [X6] | Section 4.1 Remark 4.1, Section 5.1, Section 9.2 | In coloured tensor models the Feynman graphs are dual to simplicial pseudo-manifolds. In 3 dimensions, one tensor is a triangle and the contraction of 4 is a tetrahedron | The tensors are integration variables of a path integral, not a state updated by a map. There are 4 coloured complex tensors and the interaction is of tetrahedral type. Invariance under independent transformations for each index is not written in [X6]. That a triangular contraction of 3 tensors appears in the classical equations of motion of Section 9.2 is the reading of this paper |
| [X7] | Introduction, "A disentangling experiment" | In an example of AdS/CFT, when the entanglement between 2 sets of degrees of freedom is reduced, the proper distance between the corresponding spacetime regions increases and the area separating them decreases | An argument inside AdS/CFT; not a definition of distance |
| [X8] | Section III.B eqs. (13), (14), Section III.C, Section VI | For a quantum state with a given factorization, a monotonically decreasing function of the mutual information is taken as the length of an edge, a distance is defined by shortest paths, and the dimension is extracted by multidimensional scaling. The authors call it an ansatz | The input is a quantum state and a given decomposition. The coupling of this paper is not mutual information. The functional form is not fixed |
| [E9] | Section 2 Table 1, Sections 2.1, 1.1, 4.1, 2.3 | The octonion multiplication table and the Fano plane. Nonassociative but alternative. The automorphism group $G_2$ (14-dimensional). Left multiplication by the imaginary units satisfies the relations of $\mathrm{Cliff}(7)$ | Calling the multiplication table an 8×8×8 array is the wording of this paper. $\mathrm{Tri}$ and stability are not treated |
| [X10] | Section 4.1 (a particular case of Theorem 4.3) | Sandwiching an element of a real Clifford algebra between the generators and their inverses and summing multiplies each grade by a fixed coefficient | The sandwich of this paper uses the generators themselves, not their inverses, so the weights of the signs $\varepsilon_p$ appear. In $C\ell_{1,1}$ the form of [X10] sends a generator to 0, and the form of this paper multiplies it by $\pm 4$ (Section 3.2) |
| [X11], [X12], [X13] | [X11] Eq. (3) and Theorem 7, [X12] Section 4, [X13] Algorithms 1 and 2, Theorem 4.8 | Eigenpairs of a real symmetric tensor ($\mathcal A x^{m-1} = \lambda x$, $x^{\mathsf T} x = 1$), the symmetric higher-order power method for finding them (including the shifted version), and the classification of the stability of the fixed points | Inside the spaces of totally symmetric and totally antisymmetric arrays, $\mathrm{Tri}$ corresponds to $\mathcal A T^3$ of a symmetric tensor of order 4 (Section 2.5 of [Hex] v1.4). The state of this paper is neither totally symmetric nor totally antisymmetric and is outside that range. Also, the state of this paper is not a solution of $\mathrm{Tri}(T) = \lambda T$ (a fixed point) but a state that returns after 2 steps with a change of reading. The classification of stability of [X13] is not used in Section 3.3 of this paper; the multipliers of Section 3.3 are direct computations of the composition of 2 steps |

The closest to the outlook of this paper (Section 4.3) are [X5] and [X8]. Neither shows in general that a distance appears: [X5] is a conjecture with evidence in 2 dimensions, and [X8] is a construction with an ansatz.

---

## References

### Self-citations (published)

- **[S]** N. Kihara, "Numerical Experiment of Adding a Seed to Every State at Every Step in the Triangle-Loop Product of a 3D Cubic Array," v1.0, Zenodo (2026-12-16). Version DOI: 10.5281/zenodo.25260554, Concept DOI: 10.5281/zenodo.25260553.
- **[Err]** N. Kihara, "Re-Verification of the 3D Cubic Triangle-Loop Product Without Per-Step Norm Normalization Using an Unlimited-Exponent Multiprecision Engine, and Erratum Audit of 33 Prior Papers," v1.0, Zenodo (2026-12-06). Version DOI: 10.5281/zenodo.24886184, Concept DOI: 10.5281/zenodo.24886183.
- **[Hex]** N. Kihara, "Symmetry Required by Attraction: Saddle-Type Singularities of the Triangle-Loop Tensor Map and the Necessary Junction of Lie Theory, the Golden Field and the Octonions," Hexagon, hexagon:2612.00191v1 (2026-12-02). Zenodo v1.1 Version DOI: 10.5281/zenodo.24735447, Concept DOI: 10.5281/zenodo.24734461.

### Self-citations (cited as motivation)

The numbers are the same as in [S] (only [H1b] is a reference that is not in [S]; it is added in this paper). The DOIs are the Version DOIs of the papers.

- **[H1]** N. Kihara, "Geometric Formulation of 4-Dimensional Space via Central Projection," Zenodo (2026-04-05). DOI: 10.5281/zenodo.19427780.
- **[H1b]** N. Kihara, "Geometric Symmetries of Central Projection: Mathematical Foundations of the Multi-Axis Model," Zenodo (2026-04-06). DOI: 10.5281/zenodo.19434932.
- **[H6]** N. Kihara, "Linear Simplexification by Square-Quantity Readout and a Dimension-wise Organization of Curvature-Correction Candidates," Zenodo (2026-06-21). DOI: 10.5281/zenodo.20785540.
- **[H7]** N. Kihara, "On the Connection Between the Conjugate Complex Norm and Square-Quantity Readout," v0.5, Zenodo (2026-07). DOI: 10.5281/zenodo.21127200.
- **[H9]** N. Kihara, "Dynamics of a Self-Consistent Relational-Wave Closed System: From the Local Instability of the 90-Degree Relative Equilibrium to Inflation, Spontaneous Symmetry Breaking, Grassmann Geometry, Terminal Universality and Relationalism," Zenodo (2026-09-12). DOI: 10.5281/zenodo.22729147. In the same series, "Anonymity and the Minimal Unit of Information: A Single Wave Cannot Carry Information, and the Minimal Zero-Closure Block (Two-Wave +-i Pair) Carries the S_N-Invariant Type (Exploratory Paper)" DOI: 10.5281/zenodo.22729128.
- **[H10]** N. Kihara, "A Finite Complete-Relation Closed System with Time Evolution as Vertices: Exact Minimal Closure at N=1, K=4 under U^K=I and Complete-Network Analysis of Even and Odd Harmonics," v1.2, Zenodo (2026-09-15). DOI: 10.5281/zenodo.22763330.
- **[H11]** N. Kihara, "A Map from a Set of Complex Numbers to Spacetime (1+3): Readout by Quaternions and Partial Projection," v1.1, Zenodo (2026-10-18). DOI: 10.5281/zenodo.23452319.
- **[H15]** N. Kihara, "The Axiom System of the Kihara Theory" and "The Point Reached by the Kihara Theory" (2026-11-27, no DOI). In the repository at `関連研究/Chandrasekaran_Venkatesa/木原理論との比較/`.

### Unpublished records (in the same repository)

- **[D5]** "Analysis record: counting the freedoms that do not depend on the reading, and the freedoms preserved by Tri" (2026-12-17, in Japanese). `分析記録_読み方によらない自由度の数え上げとTriで保たれる自由度_20261217.md`
- **[D6]** "Analysis record: experiments that put a change once into the 'base point' state and into the state packed at all positions, and a search for stable arrays" (runs of 2026-12-18, record of 2026-12-19, in Japanese). `分析記録_基点の状態と全位置に詰めた状態に変更を1回入れる実験_安定な配列の探索_20261218.md`. The names of the programs of the runs and readouts are in Sections 2 and 3 of this record.

### External literature

- **[X1]** A. E. Brouwer, A. M. Cohen, and A. Neumaier, *Distance-Regular Graphs*, Ergebnisse der Mathematik und ihrer Grenzgebiete (3. Folge) **18**, Springer, Berlin, Heidelberg (1989). DOI: 10.1007/978-3-642-74341-2
- **[X2]** Y. Ollivier, "Ricci curvature of Markov chains on metric spaces," *Journal of Functional Analysis* **256**(3), 810–864 (2009). DOI: 10.1016/j.jfa.2008.11.001. The numbers of the definitions and examples are those of arXiv:math/0701886v4.
- **[X3]** R. Forman, "Bochner's Method for Cell Complexes and Combinatorial Ricci Curvature," *Discrete & Computational Geometry* **29**, 323–374 (2003). DOI: 10.1007/s00454-002-0743-x
- **[X3b]** M. Weber, E. Saucan, J. Jost, "Characterizing Complex Networks with Forman-Ricci Curvature and Associated Geometric Flows," arXiv:1607.08654 (2016).
- **[X4]** T. Konopka, F. Markopoulou, and L. Smolin, "Quantum Graphity," arXiv:hep-th/0611197 (2006).
- **[X5]** T. Konopka, F. Markopoulou, and S. Severini, "Quantum graphity: A model of emergent locality," *Physical Review D* **77**(10), 104029 (2008). DOI: 10.1103/PhysRevD.77.104029. arXiv:0801.0861.
- **[X6]** R. Gurau and J. P. Ryan, "Colored Tensor Models – a Review," *SIGMA* **8**, 020 (2012). DOI: 10.3842/SIGMA.2012.020. arXiv:1109.4812.
- **[X7]** M. Van Raamsdonk, "Building up spacetime with quantum entanglement," *General Relativity and Gravitation* **42**, 2323–2329 (2010). DOI: 10.1007/s10714-010-1034-0. arXiv:1005.3035.
- **[X8]** C. Cao, S. M. Carroll, and S. Michalakis, "Space from Hilbert space: Recovering geometry from bulk entanglement," *Physical Review D* **95**, 024031 (2017). DOI: 10.1103/PhysRevD.95.024031. arXiv:1606.08444.
- **[X9]** E. R. van Dam, J. H. Koolen, and H. Tanaka, "Distance-regular graphs," *Electronic Journal of Combinatorics*, Dynamic Survey DS22 (2016). DOI: 10.37236/4925. arXiv:1410.6294.
- **[E9]** J. C. Baez, "The Octonions," *Bulletin of the American Mathematical Society* **39**(2), 145–205 (2002). DOI: 10.1090/S0273-0979-01-00934-X. arXiv:math/0105155.
- **[X10]** D. S. Shirokov, "Clifford algebras and their applications to Lie groups and spinors," in *Proceedings of the Nineteenth International Conference on Geometry, Integrability and Quantization*, Avangard Prima, Sofia, 11–53 (2018). DOI: 10.7546/giq-19-2018-11-53. arXiv:1709.06608.
- **[X11]** L. Qi, "Eigenvalues of a real supersymmetric tensor," *Journal of Symbolic Computation* **40**, 1302–1324 (2005). DOI: 10.1016/j.jsc.2005.05.007
- **[X12]** L.-H. Lim, "Singular values and eigenvalues of tensors: a variational approach," in *Proceedings of the IEEE International Workshop on Computational Advances in Multi-Sensor Adaptive Processing (CAMSAP '05)*, Vol. 1, 129–132 (2005). arXiv:math/0607648
- **[X13]** T. G. Kolda and J. R. Mayo, "Shifted power method for computing tensor eigenpairs," *SIAM Journal on Matrix Analysis and Applications* **32**(4), 1095–1124 (2011). DOI: 10.1137/100801482. arXiv:1007.1267.

---

## Appendix A: List of all computations

The column "Used" says whether the computation was used for the claims of this paper.

| Date | Computation | Program (`.py`; the output of the same name is in `results/` or `runs/`) | Used |
|---|---|---|---|
| 12/16 | Classification and multipliers of the 256 sign arrays of 2×2×2 | `check_all_256_sign_arrays_2x2x2_equal_magnitude_tri_orbits_and_stability_exact_integers_20261216` | Used (1.2) |
| 12/16 | Which cells change sign for the period-2 arrays; reading as a pair of quaternions and as an octonion | `check_sign_arrays_2x2x2_period_2_class_which_cells_flip_and_reading_as_octonion_or_quaternion_pair_20261216` | Used (3.2) |
| 12/16 | The 288 states with a real part in the relation $u$ | `check_period_2_states_2x2x2_with_real_part_in_u_is_tri_conjugation_or_sign_flip_exact_fractions_20261216` | For reference (3.2) |
| 12/16 | Reading as one octonion | `check_period_2_states_2x2x2_read_as_octonion_relation_w_between_a_state_and_its_next_step_exact_fractions_20261216` | For reference (3.2) |
| 12/16 | Phase as a pair of quaternions | `check_period_2_states_2x2x2_read_as_quaternion_pair_phase_of_each_quaternion_and_of_the_relation_per_step_exact_fractions_20261216` | For reference (3.2) |
| 12/16 | $N = 8$, 24 runs, 40,000 steps | `unified_engine_v2/bigexp_v0_4_sparse_seed_every_step/run_n8_period_2_sign_arrays_placed_on_the_8_cells_of_the_degenerate_states_no_seed_to_40000_20261216`; readout `readout_n8_period_2_sign_arrays_placed_on_the_8_cells_no_seed_to_40000_cells_signs_and_trajectory_20261216` | Used (2.2) |
| 12/16 | $N = 64$, 3 runs, 40,000 steps | `…/run_n64_period_2_sign_array_placed_on_the_8_cells_in_every_one_of_the_512_blocks_no_seed_to_40000_20261216`; readout `readout_n64_period_2_sign_array_in_every_one_of_the_512_blocks_no_seed_to_40000_cells_signs_and_trajectory_20261216` | Used (2.3) |
| 12/16 | $N = 512$, first 10 steps | `…/run_n512_period_2_sign_array_placed_on_the_8_cells_in_every_one_of_the_262144_blocks_no_seed_first_10_steps_20261216`; readout `readout_n512_period_2_sign_array_in_every_one_of_the_262144_blocks_no_seed_cells_signs_and_trajectory_20261216` | Used (2.4) |
| 12/16–17 | $N = 512$, steps 10→100 | `…/run_n512_period_2_sign_array_placed_on_the_8_cells_in_every_one_of_the_262144_blocks_no_seed_continue_10_to_100_20261216` | Interrupted by a restart of the machine just after the state of step 80 was saved. Used up to step 80 (2.4) |
| 12/17 | $N = 512$, steps 80→100 | `…/run_n512_period_2_sign_array_placed_on_the_8_cells_in_every_one_of_the_262144_blocks_no_seed_continue_80_to_100_after_restart_of_the_machine_20261217` | Completed (rc = 0, 16,473.4 seconds). Used (2.4) |
| 12/17 | Commutation of the slices, squares, $I_1$, $I_2$ of the 40 arrays on a periodic orbit; comparison with the 8-cell state of [S] | `check_stable_period_2_sign_arrays_versus_the_8_cell_state_of_the_seed_runs_do_the_two_slices_commute_and_square_invariants_20261217` | Used (3.5) |
| 12/17 | First-order multipliers independent of the number of blocks (splitting by the structure of the direct product; comparison at $N = 16$) | `check_first_order_multipliers_of_the_state_all_ones_times_8x8x8_content_for_any_number_of_blocks_by_sectors_exact_integers_20261217` | Used (3.3) |
| 12/17 | Content of the 3 kept freedoms | `check_content_of_the_3_freedoms_kept_to_first_order_at_the_stable_period_2_state_which_invariants_they_are_exact_20261217` | Used (3.5) |
| 12/17 | Checks for v1.1: the one-step relation for $N = 8n$ ($n = 1, 2, 3, 4, 8$), the exact spectrum and the Jordan blocks of the Jacobian matrix of one period, the couplings seen from every cell (the formula for every $n$ and the comparison at $N = 8$ and $16$), the anticommuting pair and the orbit of the 8 arrays, the 3 kept linear forms at $N = 16$ | `check_points_raised_by_the_ai_reviews_exact_spectrum_and_jordan_blocks_of_the_period_jacobian_one_step_relation_for_n_blocks_couplings_of_all_cells_anticommuting_pair_exact_integers_20261217` | Used (1.3, 3.2, 3.3, 3.4, 3.5) |
| 12/17 | Drawing of Figures 1–3 and 5–7 (from the result files and run records) | `plot_paper_base_point_initial_value_figures_claims_panel_initial_value_256_classes_runs_stability_coupling_20261217` | Used (Figures 1–3, 5–7) |
| 12/17 | Export of the data for the public viewer ("no seed 2" for $N = 8$, $64$, $512$), and drawing of Figure 4 (from 3 screens of the public site) | `unity_tri_state_viewer_20261212/tools/export_states_for_unity_viewer_20261212`, `plot_paper_base_point_initial_value_figure_4_unity_viewer_screenshots_of_the_state_no_seed_2_n8_n64_n512_20261217` | Used (Figure 4) |
| 12/16 | Couplings at $N = 64$ (all cells) | `check_n64_coupling_of_one_cell_to_every_other_cell_in_one_tri_step_state_with_period_2_array_in_all_512_blocks_exact_integers_20261216` | Used (3.4) |
| 12/16 | Dependence of the couplings on $N$ (8–512) | `check_coupling_values_of_one_cell_in_one_tri_step_for_n_8_64_128_256_512_period_2_array_in_all_blocks_exact_integers_20261216` | Used (3.4) |
| 12/17 | Count of the freedoms that do not depend on the reading, and of the preserved freedoms | `check_count_of_freedoms_of_the_n_cubed_array_that_do_not_depend_on_the_reading_and_of_those_kept_by_tri_exact_integers_20261217` | Used (3.2, 3.3, 3.5) |
| 12/16 | $\mathrm{Tri}$ of the multiplication tables | `check_tri_of_multiplication_tables_of_complex_quaternion_octonion_and_conjugate_variants_exact_integers_20261216` | For reference (3.3) |
| 12/21 | The number of directions moved by changes of reading ($n = 1, 2, 3, 4$), and that the 3 forms that remain are 0 in those directions (v1.2) | `check_base_point_state_dimension_of_the_directions_moved_by_changes_of_reading_for_n_1_to_4_rank_modulo_prime_and_trace_forms_vanish_on_them_20261221` | Adopted (3.3) |
| 12/21 | The number of the 256 sign arrays that form an anticommuting pair, the element $E_+$ on the side whose coefficient is $+$, $\mathrm{Tri}(M)_j = 4E_+M_jE_+^{-1}$, $E_+ = \pm\mathrm{diag}(1,-1)$, an example whose $E_+$ is not diagonal (v1.3) | `check_base_point_2x2x2_sign_arrays_mixed_label_sign_flip_equals_conjugation_by_the_slice_combination_with_plus_coefficient_which_is_plus_minus_diag_1_minus1_for_all_8_stable_arrays_exact_integers_20261221` | Adopted (3.2) |
| 12/18 | Runs in which a change of finite size is put in once ($N = 64$; 7 runs with the array of one block replaced and 3 runs with one cell multiplied by $(1+\varepsilon)$, 5,000 steps; the latter to 100,000 steps; a rerun of $\varepsilon = 1/16$ to 16,000 steps) and their readouts (cited in v1.2) | The `run_n64_base_point_state_…_20261218` and `readout_…_20261218` listed in Sections 2 and 3 of record [D6] | Adopted (4.1) |

Trial runs (only to measure the time of one step: 0.025 seconds at $N = 64$, about 0.75 seconds at 128, about 23 seconds at 256, about 13 minutes at 512) were made in a scratch area, and no record was kept.

## Appendix B: Steps for reproduction

1. Build the engine by the steps of Appendix B of [S].
2. Run `run_n8_…`, `run_n64_…`, `run_n512_…_first_10_steps_…`, `run_n512_…_continue_10_to_100_…` in this order. Each script makes its file of the initial value. The $N = 512$ run of this paper stopped in the middle of steps 10→100 (just after the save of step 80) because of a restart of the machine, so it was continued from the saved state of step 80 with `run_n512_…_continue_80_to_100_after_restart_of_the_machine_20261217.py`. Without an interruption this script is not needed. The file of the initial value of $N = 512$ (29 MB) and the state files are large and are not in the repository.
3. Run `readout_n8_…`, `readout_n64_…`, `readout_n512_…`.
4. For the exact computations, run the `check_…` programs of Appendix A one by one. The engine is not needed.
5. Figures 1–3 and 5–7 are made by `plot_paper_base_point_initial_value_figures_…_20261217.py`, and Figure 4 by `plot_paper_base_point_initial_value_figure_4_unity_viewer_…_20261217.py` (it only arranges 3 screens of the public viewer; the screens are in the folder of the figures). The data for the viewer are exported by `unity_tri_state_viewer_20261212/tools/export_states_for_unity_viewer_20261212.py --only n8_noseed2 n64_noseed2 n512_noseed2 --max-d 2048 --gzip`. The PDF is made by `build_tex_and_pdf_of_paper_base_point_initial_value_20261217.py`.

Note: in the output of the readout programs (`readout_n8_…`, `readout_n64_…`, `readout_n512_…`), $c$ appears as $-1$. This is because $L$ is counted there as the logarithm of the norm (the square root of the sum of squares) and not as the logarithm of the sum of squares; converted to the definition of [S] (the sum of squares), it is twice that, $-2$. The body text is written with the definition of [S].

## Appendix C: Symbols and terms

- $n = N/8$: the number of blocks per index. There are $n^3$ blocks in all. Where the text says "the number of blocks $n$," it is this $n$.
- $d$: the side of a general array (the count of Section 3.5, the formula of [Hex]). For the state of this paper $d = N$.
- $\tau$: the number of iterations (a step).
- $\beta(X, Y, Z)$: $\mathrm{Tri}$ split into 3 arguments, a map linear in each argument (Section 3.3). $\mathrm{Tri}(T) = \beta(T, T, T)$.
- Isotropic: the blocks cannot be told apart. At the state of this paper the arrangement of the blocks is all cells 1, and the breakdown of the couplings of a nonzero cell is the same in every block.
- Block: the 8×8×8 unit obtained when each index is divided into groups of 8. It is not a place.
- Change of reading: a change of basis that commutes with $\mathrm{Tri}$ (Section 3.1).
- Stable period-2 arrays: the 8 arrays of Section 1.2.
- Coupling: in one update, the derivative of the new value of one cell with respect to the value of a cell (itself included). An entry of the Jacobian matrix.
- Multiplier: an eigenvalue of the Jacobian matrix of one period (2 applications of $\mathrm{Tri}$) divided by the factor that the state receives in one period (256 for 8×8×8 at magnitude 1). The multiplier of the direction of the common magnitude is 9.

## Appendix D: Changes in v1.1

v1.0 (2026-12-17, Zenodo 10.5281/zenodo.25323243) was posted on XSci (DOI 10.66977/xsci.2612.001h) and received 3 AI reviews (Reviewer3, AI Review by XSci, xPeerd). The points raised were checked by computation and the following was corrected. The results of the numerical experiments, the numbers counted, and the outline of the claims have not changed.

| Point raised | Result of the check | Where corrected |
|---|---|---|
| "Times 4" and "exactly one $-1$" hold only for $N = 8$; for $N = 8n$ the factor is $4n^3$ and there are $n$ entries $-1$ (Reviewer3) | As pointed out. Confirmed directly for $n = 1, 2, 3, 4, 8$ | Abstract, Claim 3, 1.3, 2.5, 3.2, Figure 1 |
| The numbers of growing and vanishing directions come from floating point but stand under the tag of exact computation; a Jordan block at multiplier 1 would grow even at first order (Reviewer3, XSci) | Counted again by exact ranks. The numbers are the same (0, 468, 3). There is no Jordan block | Abstract, Claim 4, 3.3, 4.1, Figure 1, caption of Figure 6 |
| The 3 matrices of Section 3.3 are for one step and differ from the multipliers of the period of 2 steps (Reviewer3) | The computation had been made with the composition of 2 steps, $P_i$; the text did not say so. The multipliers of $P_i$ were also counted again exactly | 3.3 |
| "The same from every cell" holds only for the nonzero cells (Reviewer3, XSci) | As pointed out. All cells were counted; they fall into 4 kinds | Abstract, Claim 5, 3.4, Figure 1 |
| The number of couplings $6n^2 - n$ is inferred from 5 sizes (Reviewer3) | The formula for every $n$ was derived and compared with all entries at $N = 8$ and $16$ | 3.4 |
| The definition of coupling says "another cell," but the count includes the cell itself (Reviewer3) | As pointed out | 3.4, Appendix C |
| For $n > 1$, the "traces of the slices" among the 3 kept ones are not the traces of the $N \times N$ slices (Reviewer3) | As pointed out. At $N = 16$ it was confirmed that the sum over all triples of blocks is kept | Abstract, Claim 4, 3.5 |
| $n$ is used with 3 meanings and $\tau$ with 2 (Reviewer3) | As pointed out | The side of a general array is now $d$, and the map of 3 arguments is $\beta$. Appendix C |
| The relation is only confirmed by enumeration and not proved; as an anticommuting pair it is proved in two lines (XSci) | As pointed out. Confirmed for all 8 arrays, and the derivation was written. That the 8 arrays form one orbit was also confirmed | 3.2, Claim 3, 4.1 |
| The runs re-check an identity in which no rounding occurs, and the 24 runs are not independent trials (XSci) | As pointed out. What the runs confirm is the engine and the procedure | Claim 2, 2.5, 4.1 |
| That the positions and arrays make no difference was confirmed by runs only at $N = 8$ (Reviewer3) | As pointed out | Claim 2, 2.5 |
| The derivation of the relation of the direct product is not written in [S] (XSci) | As pointed out | The derivation was written in 1.3 |
| "Isotropic" is not defined (XSci) | As pointed out | Abstract, Appendix C |
| No public location of the programs is given (XSci) | As pointed out | "Repository" at the head |
| The couplings are divided by the number of shared indices (the Hamming distance), so it cannot be said that near and far cannot be read (XSci) | What can be read goes only as far as whether an index is shared, and the block numbers enter only through whether they are equal. The wording was changed to "no near and far across blocks" | Abstract, Claim 5, 3.4 |

The points that were not corrected are the following.

- There is no run with a perturbation of finite size (XSci). As pointed out; it is written in Section 4.1. It is the first thing to be done at the next stage.
- To weaken the physical interpretation and rewrite the paper as a mathematical and computational report (all 3 reviews). This paper is written with the policy of stating the motivation and the interpretation, and what was confirmed by computation is separated from the interpretation by the tags. The structure was not changed.
- To cite the literature on eigenpairs of tensors (fixed points of homogeneous cubic maps and the stability of the normalized iteration) (XSci). It will be cited in the next paper, after the texts have been read and checked.

---

## Appendix E: Changes in v1.2

v1.1 (2026-12-17, Zenodo 10.5281/zenodo.25325975) was uploaded to XSci as v2 and received 3 AI reviews (Reviewer3, AI Review by XSci, xPeerd). The points raised were checked, and the following were corrected. The numerical values and the counts up to v1.1 have not changed.

| Point raised | Result of the check | Place corrected |
|---|---|---|
| The state is multiplied by $4n^3$ in one step, so "returns to itself" and "the quantities that do not depend on the reading are the same" can be said only apart from the common magnitude. An overall constant multiple is not among the changes of reading (Reviewer3, 1) | As pointed out. $I_1$ is multiplied by $(4n^3)^2$ in one step | Abstract, Claim 3, the end of Section 3.2 |
| "The common magnitude cannot be read from inside" is used without a definition (Reviewer3, 2) | As pointed out. It is a premise that this paper places, not a derived result | Claim 5, Section 3.4 |
| The splitting of the directions with multiplier 1 into the $40 + 48(n-1)$ of the changes of reading and the 3 that remain was confirmed only for $N = 16$ (Reviewer3, 3) | A derivation for every $n$ was written. Confirmed by integer computation for $n = 1, 2, 3, 4$ (40, 88, 136, 184) | Claim 4, Section 3.3, Appendix A |
| Claim 5 says unconditionally "distance, curvature, and the direction of development cannot be read", which does not agree with the narrowed wording of Section 3.4 (Reviewer3, 4) | As pointed out. It was left uncorrected when Section 3.4 was corrected in v1.1 | Abstract, Claim 5, the summary of Section 3.4 |
| The anticommuting pair are generators of $C\ell_{1,1}$, and the formula is the averaging identity of Clifford algebras (XSci) | Confirmed by reading Section 4.1 of the original paper [X10]. The form of [X10] sandwiches by the inverses, and the form of this paper is that with the weights of the signs | Section 3.2, Section 5.3, references |
| The literature on tensor eigenpairs is not cited (XSci, xPeerd) | For Qi, Lim, and Kolda–Mayo, read for [Hex] v1.4, the relation was written and they were cited. The state of this paper is neither totally symmetric nor totally antisymmetric and is not a fixed point, so it is outside the range of that theory | Section 5.3, references |
| There is no run with a perturbation of finite size (XSci, xPeerd; a point continuing from the reviews of v1.0) | The results of the runs made on 12/18, after publication, were written. The state with one cell made larger by 1/16 leaves this state after about 15,400 steps, and 1/1024 and 1/640000 do not leave it for 100,000 steps | Claim 6, Section 4.1, Section 4.2, Appendix A, [D6] |

The points that were not corrected are as follows.

- Removing the physical motivation, and weakening the wording "usable as a base point" (XSci, xPeerd). This paper is written with the policy of stating the motivation and the interpretation explicitly. The range in which the state can be used as a base point is written in Section 4.1 as results of runs.
- The title is long (XSci). Not changed.
- [H15] has no DOI (XSci). That it is a document without a DOI is written in the references. It is not used as grounds for the claims of this paper.

Figure 1 (the list of claims) was remade with the wording of Claims 3, 5, and 6 brought into line with the text (the wording in the plotting program was corrected and the program was run again; the numbers do not change).

## Appendix F: Changes in v1.3

v1.2 (2026-12-21, Zenodo 10.5281/zenodo.25462879) was uploaded to XSci as v3 and received 3 AI reviews (xPeerd, Reviewer3, AI Review by XSci). The points raised were checked, and the following were corrected. The numerical values and the counts have not changed.

| Point raised | Result of the check | Place corrected |
|---|---|---|
| In Section 3.2 a step is missing between the reversal of the sign of a mixed label and the form $4\,a_i a_k T_{ijk}$. Seen with the original labels it is the exchange of the 2 slices, and not every anticommuting pair gives a change of the signs of the basis (Reviewer3, 5) | As pointed out. It was derived that it is the same as the change that sandwiches by the element $E_+$ on the side whose coefficient is $+$, and it was confirmed by integer computation over the 256 arrays that $E_+ = \pm\mathrm{diag}(1,-1)$ for the 8 arrays. The example given by the review (a pair whose $E_+$ is not diagonal) was also computed | Section 3.2, Appendix A |
| The paper says "a difference of curvature from place to place cannot be read", but neither curvature nor place is defined. Inside one block the cells fall into 4 kinds by the number of their couplings and the couplings into 2 kinds, so it is not uniform (Reviewer3, 6) | As pointed out. What can be said goes only as far as that there is no difference between blocks | Claim 5, Section 3.4 |
| The abstract does not say that the state is left after about 15,400 steps with a change of $1/16$ (XSci) | As pointed out | Abstract |
| That $1/1024$ and $1/640000$ do not leave during 100,000 steps does not show the range of attraction. If the number of steps until leaving grows as $\varepsilon^{-2}$, $1/1024$ gives about $6 \times 10^7$ steps (XSci) | As pointed out. The power has not been examined. The number of steps in the case $\varepsilon^{-2}$ was written as a conditional statement, and the computations needed were listed. No run was added | Section 4.1 |
| In Section 3.3, "$t \cdot x$ is $x$ applied to the third index" does not match the $u^{\mathsf T}\mathbf{1}$ on the side of the blocks (Reviewer3, 1) | As pointed out. The formula is correct; the explanation of how the product is taken was insufficient. It was written in entries | Section 3.3 |
| In Section 3.4, "the numbers in the table above agree with the values counted from this formula ($n = 1, 2, 8, 64$)" does not match the $n$ of the table above (1, 8, 16, 32, 64) (Reviewer3, 2) | As pointed out. The values counted from the formula are for $n = 1, 2, 8, 64$, and 3 rows overlap with the table | Section 3.4 |
| The note "the exponent triples" in Figure 5 is not exact. It does not agree with the bit lengths of $N = 8$ and $N = 64$ differing by 2 (Reviewer3, 3) | As pointed out. The logarithm is $(1 + \tfrac{3}{2}\log_2 n)(3^\tau - 1)$; at every step it is multiplied by 3 and a constant is added. 63,399 and 63,401 agree with this formula | Section 2.3, Figure 5 (the note was corrected and the figure remade) and its caption |
| In Figure 1 the definition of the initial value is green and item 6, which cites the runs of 12/18, is gray, which does not match the explanation of the colours (Reviewer3, 4) | The colours were not changed; the reason was written in the caption | Caption of Figure 1 |

The points that were not adopted, and the reasons.

- Rewrite the title, the abstract, and the motivation as a mathematical report (xPeerd, XSci). This paper states in the section on motivation that the reading (interpretation) is made explicit first. What was confirmed by computation, what was placed as a premise, and unconfirmed inferences are separated in the abstract and the claims. That no correspondence with physical quantities is claimed is written in Claim 6 and Section 4.1. The title and the motivation are not changed.
- The advance is small; the formula of Section 3.2 is an elementary case of a known identity (XSci). Section 3.2 says so. Obtaining all anticommuting pairs from the classification of the representations of real Clifford algebras is not done in this paper; it is a task for later (the literature named by the review has not yet been read by the author of this paper and is therefore not cited).
- There is no uniqueness and no comparison with other initial values (xPeerd). As written in Claim 6 and Section 4.1, what this paper reports is that there is one initial value usable as a base point.
- Move Appendices D and E and the table of program names out of the paper; Figure 1 overlaps with the section of claims (xPeerd, XSci). The policy is to keep the record of corrections and the list of all computations in the paper as a public record.
- The initial value and the state files of $N = 512$ are not in the repository (xPeerd). As written in Appendix B this is because of their size, and the initial value can be made from the program by the steps of Appendix B.

