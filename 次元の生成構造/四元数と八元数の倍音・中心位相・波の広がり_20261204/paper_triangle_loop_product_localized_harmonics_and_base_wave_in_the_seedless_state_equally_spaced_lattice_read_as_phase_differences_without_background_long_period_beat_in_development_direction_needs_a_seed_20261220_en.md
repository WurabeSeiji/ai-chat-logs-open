# Localized Harmonic Structure and Base Wave in the Seedless State of the Triangle-Loop Product of a 3D Cubic Array
## — Reading an Equally Spaced Lattice as Phase Differences Without Placing a Background Space; the Long-Period Beat in the Direction of Development Needs a Seed —

**Author**: Noriaki Kihara (WF System Co., Ltd.)
**ORCID**: 0009-0004-6753-4020
**Date**: December 21, 2026 (v1.2)
**Version DOI**: 10.5281/zenodo.25467179 (v1.2; v1.1 is 10.5281/zenodo.25464092, v1.0 is 10.5281/zenodo.25454508)
**Concept DOI**: 10.5281/zenodo.25454507
**License**: CC BY 4.0
**Positioning**: This paper reports exact computations and numerical experiments on the system of the triangle-loop product $\mathrm{Tri}(T)$, together with a hypothesis on how to read them. It follows the paper on an initial value usable as a base point [B]. [B] wrote that at the base-point state the sections cannot be told apart and that "for that reason neither distance nor the direction of development can be read," and left the experiment of breaking isotropy and the readout of $x, y, z, t$ and $R$ as the next tasks. This paper examines the state in which the same 2×2×2 array is packed into every cell (a state different from the base-point state of [B]; Section 1.3), reports that the material for reading position (a localized harmonic structure and a base wave) is already present in the state before isotropy is broken, and from there states, as a hypothesis, a reading in which an equally spaced lattice is read as phase differences. For the direction of development, it reports that a long-period beat appears only when a seed is put in.
**Repository**: `次元の生成構造/四元数と八元数の倍音・中心位相・波の広がり_20261204/` in `https://github.com/WurabeSeiji/ai-chat-logs-open` (the engine is `unified_engine_v2/bigexp_v0_4_sparse_seed_every_step/`, the same as in [S] and [B]).
**Changes in v1.1**: The points raised by the three AI reviews of v1.0 (Reviewer3, AI Review by XSci, xPeerd) were checked against the text, the saved results, and computations in integers. (1) v1.0 wrote that "which direction is called the first axis is not in the state"; this was an error. The second index can be told apart from the first and third indices from the values of the state as well. That the origin is not in the state is unchanged (Section 5.2). (2) The derivation of equal spacing (Section 5.2) uses "the 2 that have split cannot be told apart"; v1.0 had confirmed this only for the 2×2×2 blocks. For the last level as well (the two halves inside a block), it was confirmed by a computation in integers, and added, that there is a map that exchanges the two, leaves the state unchanged, and commutes with $\mathrm{Tri}$ (Section 5.1). (3) The beat of Claim 4 is for seeds with $\varepsilon > 0$. With seeds of the reversed sign no peak appears. v1.0 wrote this only in the appendix (Abstract, Claim 4, Section 6.2). (4) Corrections of wording (Sections 1.2, 5.4, 7.5, 9, Appendix C), and a citation of the literature on the tetrahedral contraction (Section 10.3). Claims 1 to 4 and the numbers are unchanged. The result of the check for each point is given in Appendix D.

**Changes in v1.2**: The points raised by the three AI reviews of v1.1 were checked against the text, the figures, and the plotting program. (1) The note in the right panel of Figure 16 wrote the sets of levels where the difference is taken (1, 2, 1+2) as "$s = 1, 2, 1+2$". By the definition of Section 2.4 these are $s = 2, 4, 6$. The plotting program was corrected and the figure remade (the lines and the numbers do not change). (2) "The harmonic structure is determined by the resolution $N$" of Claim 2 could be read as meaning that the 8 harmonics or their weights change with $N$. That what $N$ determines is the number of levels that can be descended is now written also in the abstract and in Claim 2. (3) The map A used by the derivation "for one index at a time" of Section 5.2 reverses the first and the third index at the same time. This relation is now written in Section 5.2. (4) That the phases of the pairs inside one state did not fit the relation of the sphere (0 of 24 cases, Section 8.3) is now written also in the abstract. Claims 1 to 4 and the numbers are unchanged. No run and no computation was added. The result for each point is given in Appendix E.

---

## Motivation

The aim of this research is to read out spacetime, particles, and interaction (observation) from the relations among states alone, without assuming a background spacetime. The axioms that are placed (anonymity and self-consistency; [H15]) and the reading of the radius $R$ of the central projection are as written in the Motivation of the previous paper [B]. The same are placed in this paper.

**What the previous paper left**. The previous paper reported that one initial value usable as a base point had been found. The state in which a period-2 sign array of 2×2×2 is placed on the same 8 cells in every 8×8×8 section can be placed exactly, and it does not collapse unless a seed is put in. But that paper did not go on to the stage of placing locality. It wrote the expectation that "they cannot be read from a state that is completely isotropic, stable, and without development," and left the experiment of breaking isotropy and the readout of $x, y, z, t$ and $R$ as the next tasks.

**The first question of this paper**. Does this rigid state really have nothing? The author has long thought that the position of a standing wave is the central phase of the base wave, and that its spread is the order of the harmonics ([U] Sections 2.6 and 2.10, [O], [W]). Without a base wave, the localization can be read but the winding number cannot, and several positions stand. Without harmonics, the spread cannot be read. If the state made of this 2×2×2 array contains a structure of harmonics and a base wave, then the material for reading position must already be in the state before isotropy is broken.

**The state has been changed**. What this paper examines is not the base-point state of the previous paper itself. It is the state in which the same 2×2×2 array is packed into every cell, leaving no cell at 0. In the previous state many blocks consist only of 0, and the 2×2×2 blocks are not all the same, so the operation of reading blocks that cannot be told apart as one does not apply. In the state packed into every cell, every block is the same, and, like the previous state, it does not collapse unless a seed is put in (Section 1.3).

**The second question of this paper**. Can the direction of development be read? With only waves in integer relations, only the position in the spatial directions can be read. To read the position in the direction of development, a wave of long period that is not in an integer relation with the harmonics is needed. A beat appears in the runs with a seed. The author's outlook is that this may be that wave.

**The reading placed in this paper**. The following is not a result of the published papers; it is the author's reading, put into writing for the first time in this paper.

- Blocks that cannot be told apart are read as one 1×1×1, because what cannot be told apart is the same thing (anonymity).
- Once the whole is read as one turn of phase, in a symmetric state the central phases when one splits into two are equally spaced, because the state contains no reason to make the spacing of things that cannot be told apart unequal.
- What can be read is the phase difference. The origin is not in the state; it is a choice of the reader. In the actual 3-dimensional space as well, an origin is only fixed for convenience. The 3 indices are not on an equal footing. The second index differs from the first and third indices both in its role in Eq. (1) and in the values of the state (Section 5.2; v1.0 wrote that "the names of the axes are not in the state either", which was an error).
- Seen through the phase difference in one direction it looks flat and orthogonal, and yet the whole is finite and closed. This is the feature of the subjective space of one who lives on a geodesic of $S^3$ read through the central projection of radius $R$. Motion along a great circle looks like motion along a straight line to the inhabitant. The inhabitant means to be measuring a distance, and is measuring a phase difference.

**On readings that cannot be told apart**. In this paper two ways of numbering the harmonics appear. Their results cannot be told apart. The author's position is that if they cannot be told apart both are correct, and which one is chosen is a matter of choice. This paper writes so without hiding it.

**What this paper says and does not say**. The claims of this paper are four. Three are for the case without a seed (there is a localized harmonic structure, a base wave can be defined, an equally spaced lattice can be read as phase differences), and one is for the case with a seed (there is a half-wavelength beat in the direction of development). How the spacing of the lattice moves when a seed is put in, whether the central phase of the localization moves, and whether that is seen as an excitation are not claimed in this paper. They have not been started either. What was measured in the runs with a seed is included as a record for the tasks for the next paper.

This interpretation is written first because, if only the computed results were listed without it, the paper would be about properties of mathematics and not about physics.

---

## Nature of this paper

This is a report paper. What is written is divided into the following 6 kinds.

- **[Fact confirmed by runs]** A fact that can be read directly from the saved run records.
- **[Fact confirmed by exact computation]** A fact confirmed by computation in integers or fractions. No run is used.
- **[Derived consequence]** A consequence that can be derived from the formulas.
- **[Numerical computation]** A result of solving the equations numerically in multiprecision. It is not a run.
- **[Author's reading]** An interpretation placed on top of the facts. A hypothesis; it needs verification. Claim 3 and the latter half of Claim 4 are of this kind.
- **[Unconfirmed inference]** An inference that has not been confirmed. It is stated as such.

The terms are the same as in [S] and [B]. The number of iterations $\tau$ is a step, not a time. The indices $(i, j, k)$ of the array are not places. One component pointed to by the indices is called a "cell."

**The meaning of "seed" in this paper**. What this paper calls a seed is a change that multiplies 3 cells of the initial value by $(1+\varepsilon)$, once only (Section 1.5). It is different from the "seed at every step" of [S]; nothing is added in the course of a run. The function of the engine that adds a seed at every step is not used.

**Division in the readout**. No division and no normalization are put into the runs. The readout uses the ratio to the ruler cell ($u_c$ of Section 1.5) and the coefficients of sums and differences (Section 2.4). Division exists only in the readout.

---

## Abstract

For the system of the triangle-loop product $\mathrm{Tri}(T)_{ijk} = \sum_{pqr} T_{ipq} T_{qjr} T_{rpk}$, the state in which a period-2 sign array of 2×2×2 is laid over every cell of the $N \times N \times N$ array (the state packed at every position; the packed state) was examined. Claims 1 to 3 are for the case without a seed and Claim 4 is for the case with a seed; the conditions are different.

**Without a seed**. **[Fact confirmed by exact computation]** When a pair of cells of the 2×2×2 array is read as the complex number $T_a + i T_b$, the phases fall on odd multiples of 45°, and in the dual reading by sum and difference they fall on even multiples. Together they make 8 harmonics of orders 0 to 7. For the 64 pairs that include the pair of each cell with itself, the weights of the 8 harmonics are all 16, and the linear sum of cosine waves stands at only 1 of the 8 points of the circle (value 128; 0 at the other 7 points). When $\mathrm{Tri}$ is applied once, the phase of a pair is multiplied by 1, 3, 5 or 7. Whether the numbers are assigned by the order of the phase or by this multiplier, the weights are the same, and the curves of the linear sum cannot be told apart. For the 262,144 pairs of the packed state of 8×8×8 as well, the weights are all 65,536 and the peak is at only 1 point. **[Derived consequence]** The packed state is a repeated direct product (Kronecker product) with the 2×2×2 array with all cells 1, and $\mathrm{Tri}$ splits factor by factor of the direct product. Since 2×2×2 blocks that cannot be told apart can be read as the same as one 1×1×1, repeating this operation reduces a structure with a hierarchy to 2×2×2 for any $N = 2^k$, and what crosses the levels is only a constant factor (8 per level). The base wave can be defined as the wave of the 2×2×2 to which the state is reduced, and the harmonic structure is determined by the resolution $N$ (what $N$ determines is the number of levels that can be descended; that there are 8 harmonics with equal weights does not depend on $N$). **[Fact confirmed by runs]** In the run of $N = 8$ without a seed, the ratios of the 512 cells do not move at all for 40,000 steps, and only the signs go back and forth in 2 steps. The 64 blocks fall into only 1 kind by their own 8 values. **[Fact confirmed by exact computation]** For the two halves inside a block as well (the side where the value of an index is even and the side where it is odd), for each of the 3 indices there is a map that exchanges the two, leaves the state unchanged, and commutes with $\mathrm{Tri}$. The 3 indices are not on an equal footing: the second index can be told apart from the first and third indices from the values of the state. **[Author's reading]** Once the whole is read as one turn of phase, since the blocks cannot be told apart, there is no reason to make their spacing unequal, and the central phases of the base wave are fixed as equally spaced, $\varphi_n = 360°\,(n + 1/2)/N$. In 3 directions, $N^3$ positions can be read as 3 sets of phase differences. Although no background space is assumed, a lattice of equally spaced scale (gauge), made by standing waves that are at rest and localized, is read out. This lattice, which looks flat in one direction and is finite and closed as a whole, can be read as the subjective space of an inhabitant of a geodesic of $S^3$ read through the central projection of radius $R$.

**With a seed**. **[Fact confirmed by runs]** When 3 cells of the initial value are multiplied by $(1 + \varepsilon)$ ($\varepsilon > 0$), a long-period beat appears in the displacement from the reference run. In the runs of $N = 8$ with the same $\varepsilon$ put into the 3 cells, the number of steps $T$ of one peak (from 0 through the peak and back to 0; this paper calls it the period of the beat; as a wave it corresponds to a half wavelength) is 1,920, 3,860 and 7,700 steps for $\varepsilon = 1/16,\ 1/32,\ 1/64$ (saved every 20 steps), and $T \varepsilon$ is 120.0 to 120.6. The slow flow of the equations in which the state is reduced to 64 variables (agreeing with the runs to 150 digits or more) gives $T \varepsilon = 120.507$, and when $N$ is changed in the same equations it is proportional to $N^3$ ($0.2354 \times N^3$). The agreement to 150 digits is between the equations in 64 variables and the runs; the difference between the slow flow and the runs is at most $10^{-3}$ when the 3 runs are extrapolated to $\varepsilon \to 0$. With equal seeds, the run diverges at $2T$ and switches to a different state. With seeds of the reversed sign (multiplication by $(1 - \varepsilon)$), no peak appears, and with equal seeds the displacement diverges at the step $T$. In the run without a seed, no long period appears for 40,000 steps. What appears is only the back-and-forth of period 2. **[Author's reading]** This beat is a half wavelength in the direction of development, and it can serve as the base that makes the scale of the direction of development. For this periodicity to be read, a seed is needed.

**What is not claimed**. Whether the development that needs a seed and the lattice of the space of high symmetry without a seed (Claim 3) are compatible. How the spacing of the lattice moves when a seed is put in, whether the central phase of the localization moves, and whether that is seen as an excitation. From which quantity the phase $t$ of the direction of development is read. These are tasks for the next paper (Section 8). A computation that confirms the reading as $S^3$ from the state has not been achieved either. When the phases of the pairs inside one state are put into the relation of the sphere $\cos\gamma = \cos\alpha \cos\beta$, it holds in 0 of 24 cases in the reading as it is, and in only 12 of 24 in the dual reading (Section 8.3). What was measured in the runs with a seed (the readout at two levels, the 7 components, the rank-1 state, the kinds of blocks, the comparison with the Fourier transform) is included in Section 7 as a record for that purpose.

---

## Claims

**Without a seed**

1. **Localized harmonic structure**: the states (the 2×2×2 blocks) cannot be told apart from one another, and yet there is a localized harmonic structure. When the pairs of cells of the period-2 array of 2×2×2 are read as complex numbers, the phases fall on integer multiples of 45° and make 8 harmonics of orders 0 to 7. The linear sum of the weighted cosine waves stands at only 1 of the 8 points of the circle. There are two ways of numbering the harmonics, and the results cannot be told apart (Section 3).
2. **Base wave**: a base wave can be defined. Since 2×2×2 blocks that cannot be told apart can be read as the same as one 1×1×1, a structure with a hierarchy also reduces to 2×2×2 for any $N = 2^k$. The harmonic structure is determined by the resolution $N$ (Section 4). Here what $N$ determines is the number of levels that can be descended. That there are 8 harmonics and that their weights are all equal do not depend on $N$ (Section 3.5).
3. **Equally spaced lattice**: even in a state for which no background space is assumed, once the whole is read as one turn of phase, a gauge-like equally spaced lattice structure can be made by standing waves that are at rest and localized, which looks like $S^3$ as a background, and the spacing can be read as phase differences. The equal spacing holds because the blocks cannot be told apart from one another. Position is read not from a difference in the contents of the blocks but from the central phase of the base wave (Section 5). **[Author's reading. A hypothesis; it needs verification]**

**With a seed**

4. **Half-wavelength beat in the direction of development**: there is a half-wavelength beat in the direction of development as well, and it can serve as the base that makes the gauge of the direction of development. For this periodicity to be read, a seed is needed. Without a seed, long-term development (a long period) does not occur. The short-term repetition of period 2 occurs even without a seed. The period × $\varepsilon$ measured in the runs of $N = 8$ is 120.0 to 120.6, the value from the reduced equations is 120.507, in the reduced equations it is proportional to $N^3$, and with equal seeds the run diverges at 2 periods (Section 6). The beat was measured for seeds with $\varepsilon > 0$ (3 cells multiplied by $(1 + \varepsilon)$). With seeds of the reversed sign no peak appears, and with equal seeds the displacement diverges at the step $T$ (Section 6.2). What is called the period here is the number of steps $T$ in which the displacement goes from 0 through one peak and back to 0; as a wave it corresponds to a half wavelength. **[The existence of the beat and the numbers are confirmed facts. That it can serve as the base of the gauge of the direction of development is the author's reading]**

**Tasks for the next paper (not claimed in this paper; not started either)**

- (i) Whether the development that needs a seed and the gauge of the space of high symmetry (Claim 3) are compatible. Claim 3 is without a seed and Claim 4 is with a seed, and it is not settled whether both can be said at the same time.
- (ii) How the spacing of the gauge moves when a seed is added. Whether the central phase of the localization moves like a translation. Whether that is seen as an excitation of the gauge. Or whether the gauge does not move much and the central phase that is the base of a particle-like localized wave moves much.
- (iii) How to read the phase $t$ of the direction of development.

![Figure 1. List of the claims. A: Claims 1 to 3 (without a seed). B: Claim 4 (with a seed). The line is the component $c_{ik}$ of Section 7; without a seed it stays 0, and with a seed it passes through 0 at half a period ($T/2$, 960.7 steps) and diverges at 2 periods ($2T$). The dashed lines are the steps of 1 period ($T$) and 2 periods ($2T$). C: tasks for the next paper (not claimed in this paper). D: observations of the runs with a seed (record only; material for C). All numbers in the figure are read from the saved result files.](results/figure_claims_panel_claims_1_to_3_without_seed_localized_harmonics_base_wave_equally_spaced_gauge_lattice_claim_4_with_seed_long_period_beat_tasks_for_the_next_paper_and_record_of_observations_20261220.png)

---

## 1. System and state

### 1.1 System

$T$ is an $N \times N \times N$ array of real numbers. The update is

$$\mathrm{Tri}(T)_{ijk} = \sum_{p,q,r} T_{ipq}\, T_{qjr}\, T_{rpk} \tag{1}$$

which is the same as Eq. (1) of [S] and Section 1.1 of [B]. No conjugation and no normalization are used. The runs use the same engine as [S] and [B] (no normalization, unlimited exponent, multiprecision, v0_4, 512-bit mantissa); the function of adding a seed at every step is not used. No random numbers are used.

Fixing the second index and writing $(M_p)_{iq} = T_{ipq}$, one can write $\mathrm{Tri}(M)_j = \sum_p M_p M_j M_p$ ([Hex] Proposition 2.2(1), the sandwich identity). The same triangular contraction appears, on symmetric tensors, in Lemma 2.8 of MacGregor [Mac]. The $M_j$ that is updated and the $M_p$ that act as the rule of the update are one and the same array.

### 1.2 The 2×2×2 array and the 8 terms of the product

The 2×2×2 array used in this paper is 1 of the 8 "stable period-2 arrays" of Section 1.2 of [B]; with the cells ordered as $(i,j,k) = 000, 001, \dots, 111$, it is

$$\sigma = (+1, +1, +1, -1, -1, -1, +1, -1) \tag{2}$$

(hereafter "array 1"). When $\mathrm{Tri}$ is applied once, the whole is multiplied by 4, and the signs of the 4 cells whose first and third indices differ (001, 011, 100, 110) change. When it is applied twice, the array returns to the original signs, multiplied by 256. Array 1 is not a fixed point; it has period 2 **[Fact confirmed by exact computation]**. When each cell is set to $\pm 1/2$, $\mathrm{Tri}^2$ is exactly the identity (confirmed in exact rationals up to 4 applications; the sum of squares of the 8 cells is 2 every time).

In what follows, the 4 cells whose sign changes are written F, and the 4 cells whose sign does not change (000, 010, 101, 111) are written U.

One element of Eq. (1) is, for 2×2×2, a sum of 8 terms. Written out for the element (0,0,0) (the indices start at 0; the numbers in Figure 2 start at 1, and (0,0,0) of the text is (1,1,1) of the figure), each of the 8 terms is a product of 3 cells, and the 3 cells pass the indices on one by one and form a ring (a triangle). On array 1 the values of the 8 terms are $+1$ for 6 and $-1$ for 2, and the sum is 4. Among the 24 factors, the diagonal cell (1,1,1) (starting at 0; (2,2,2) in the numbers of Figure 2) never appears.

![Figure 2. The 8 terms of the element (1,1,1) (numbering from 1) of $\mathrm{Tri}$ for 2×2×2, drawn as triangles on the cube of 8 cells. Each term is a product of 3 cells, and each factor has a fixed role (its first, second or third index is the same as that of the element). It is a figure for following the triangles of $\mathrm{Tri}$ by eye when the 8 cells of 2×2×2 are read as the 8 components of an octonion.](results/figure_tri_on_2x2x2_the_8_terms_of_element_1_1_1_drawn_as_triangles_on_the_cube_of_8_cells_with_the_role_of_each_factor_20261220.png)

The 8 real numbers of 2×2×2 can always be read as the 8 components of one octonion. In the multiplication table of the octonions, the 7 imaginary units, taken 3 at a time, make 7 lines (the triangles of the Fano plane) [E9]. The triangles of Figure 2 depict the passing on of the indices in Eq. (1); they are not the lines of the Fano plane themselves. The claims of this paper do not depend on the reading as an octonion.

Program: `analysis_tri_on_2x2x2_expansion_of_the_sum_of_products_for_element_1_1_1_term_by_term_and_its_value_on_the_stable_array_20261220.py`

### 1.3 The packed state

$N$ is even, and $P = N/2$. The packed state is the state in which, for all $a, b, c \in \{0, \dots, P-1\}$,

$$T_{2a+x,\ 2b+y,\ 2c+z} = \alpha \cdot \sigma_{4x+2y+z} \qquad (x, y, z \in \{0, 1\}) \tag{3}$$

is placed ($\alpha$ is the common amplitude). All of the $N^3$ cells are nonzero; half are positive and half are negative. For $N = 8$ there are 512 cells and 64 blocks of 2×2×2.

The base-point state of [B] had the array placed on only 8 cells in every 8×8×8 section, and the other cells were 0. The state of Eq. (3) has the same array packed in, leaving no cell at 0. After the publication of [B], it was run on December 18, and it was confirmed that without a seed it stays at period 2 and does not move (runs R1 and R2 of Section 1.5).

Eq. (3) is the direct product $\alpha\, A_P \otimes \sigma$ of "the $P \times P \times P$ array $A_P$ with all cells 1" and array 1. For a direct product, $\mathrm{Tri}(A \otimes B) = \mathrm{Tri}(A) \otimes \mathrm{Tri}(B)$ holds ([S] Section 8.2, [B] Section 1.3). Since $\mathrm{Tri}(A_P) = P^3 A_P$,

$$\mathrm{Tri}(\alpha\, A_P \otimes \sigma) = 4 P^3 \alpha^3 \cdot A_P \otimes \sigma' \tag{4}$$

follows **[Derived consequence]**. $\sigma'$ is array 1 with the signs of the 4 cells of F changed. For $N = 8$, starting from amplitude 1, it was confirmed in integers for all 512 cells that the values after 1 step are $\pm 256$ and that after 2 steps they are $4{,}294{,}967{,}296$ times the original signs **[Fact confirmed by exact computation]**.

Program: `analysis_n8_packed_8x8x8_no_seed_kronecker_identity_of_tri_weights_of_the_8_harmonics_from_all_262144_ordered_pairs_of_cells_and_wavenumbers_present_along_the_indices_with_the_whole_array_as_one_period_20261220.py` (the parts of its sections 1 and 2)

### 1.4 The overall magnitude and the ratios between cells

From Eq. (4), the logarithm of the magnitude of a cell, $L = \log_2 |T|$, changes in 1 step as

$$L' = 3L + \log_2 (4P^3) \tag{5}$$

For $N = 8$ this is $L' = 3L + 8$, and the point that does not move is $L = -4$ (amplitude $1/16$). In general the magnitude stops when $\alpha = 1/(2 P^{3/2})$. $1/2$ for $N = 2$, $1/16$ for $N = 8$ and $2^{-13}$ for $N = 512$ are rational numbers, and for $N = 64$ it is $2^{-8.5}$, where $\sqrt{2}$ remains **[Derived consequence. $N = 2$ was confirmed by exact computation and $N = 8$ by runs. $N = 64$ and $512$ are values from the formula]**.

**[Fact confirmed by runs]** The packed state of $N = 8$ was run for 40,000 steps with amplitudes 1, 1/2 and 1/16 (R5 and R8 of Section 1.5). In the run without a seed with amplitude 1/16, it stayed at $L = -4$ at all saved steps. With amplitudes 1 and 1/2, $L$ increases as in Eq. (5) (for amplitude 1/2: $-1, 5, 23, 77, 239, \dots$). The ratios between cells were exactly the same for the 3 amplitudes. The displacement $u_c$ of the runs with a seed (Section 1.5) also had a difference of exactly 0 from the runs with amplitude 1, at all cells and all saved steps. The overall magnitude and the ratios between cells are separated. What this paper reads is the ratios (the position that what can be read is ratios continues from Section 4.1 of [H11]).

![Figure 3. The logarithm $L$ of the magnitude of a cell in the packed state without a seed ($N = 8$). With amplitudes 1 and 1/2 it increases at every step by $L' = 3L + 8$, and with amplitude 1/16 it neither increases nor decreases. The ratios between cells are the same in all 3.](results/figure_n8_packed_8x8x8_no_seed_log2_magnitude_of_a_cell_at_every_step_for_amplitude_1_1over2_and_1over16_the_amplitude_1over16_neither_grows_nor_shrinks_20261220.png)

### 1.5 How the seed is put in, and the list of runs

**Seed**. The cells (1,0,0), (0,1,0) and (0,0,1) of the initial value are multiplied by $(1+\varepsilon_i)$, $(1+\varepsilon_j)$ and $(1+\varepsilon_k)$ respectively. They are the 3 neighbours of the cell (0,0,0) obtained by changing just one index. The change is put into the initial value once only. "Equal seeds" means $\varepsilon_i = \varepsilon_j = \varepsilon_k = \varepsilon$, and "different seeds" means $(\varepsilon_i, \varepsilon_j, \varepsilon_k) = (1/16, 1/32, 1/64)$. No random numbers are used.

**How the displacement is read**. A run with a seed and the reference run without one are compared at the same step. With the ruler cell $r = (7,7,7)$, the displacement of cell $c$ is read as

$$u_c = \frac{[x_c / x_r]_{\text{with seed}}}{[x_c / x_r]_{\text{reference}}} - 1 \tag{6}$$

In the reference run $x_c/x_r$ is exactly $\pm 1$, so $u_c$ is a quantity determined from the ratios between cells within one state.

**List of runs** (all with $N = 8$ or 64, 512-bit mantissa, no seed at every step)

| Symbol | State | Seed | Steps | Saved |
|---|---|---|---|---|
| R1 | $N=8$ packed state | None | 100 | Every step |
| R2 | $N=64$ packed state | None / cell (0,0,0) multiplied by $(1+\varepsilon)$ | 100 | Every step |
| R3 | $N=8$ packed state | Cell (0,0,0) multiplied by $(1+\varepsilon)$ ($\varepsilon = 1/16, 1/1024, 1/640000$) | 100 | Every step |
| R4 | $N=8$ packed state | The 3 neighbours, equal seeds $1/16$ and different seeds | 100 | Every step |
| R5 | $N=8$ packed state, amplitude 1 | None (reference) / equal seeds $1/16$ / different seeds | 40,000 | Every step for $\tau \le 200$, then 2 steps every 20 steps |
| R6 | Same as above | Equal seeds $1/32$, $1/64$ | 40,000 | Same as above |
| R7 | Same as above | Seeds with the sign reversed ($1 - \varepsilon$), equal seeds $1/16$ and different seeds | 40,000 | Same as above |
| R8 | $N=8$ packed state, amplitudes $1/2$ and $1/16$ | None / equal seeds $1/16$ / different seeds | 40,000 | Same as above (4,181 steps) |
| R9 | The state at $\tau = 4000$ of the run of R8 with amplitude $1/2$ and equal seeds, taken as the initial value | None / the same 3 cells multiplied by $17/16$ | 200 | Every step |

The readouts of Section 7 use the runs of R8 with amplitude $1/2$ (reference, equal seeds, different seeds). That the ratios do not change with the amplitude has been confirmed in Section 1.4.

The names of the run scripts are listed in Appendix A.1.

---

## 2. Readings

### 2.1 Reading a pair as a complex number (reading A: the order of the phase)

An ordered pair of 2 cells $a, b$ is read as the complex number

$$z_{ab} = T_a + i\, T_b \tag{7}$$

If the magnitudes of the cells are equal, the phase of $z_{ab}$ is one of 45°, 135°, 225°, 315°, and $m = \arg z_{ab} / 45°$ is one of 1, 3, 5, 7. $m$ is called the order of the harmonic of this pair.

When the same pair is read by sum and difference as

$$w_{ab} = (T_a + T_b) + i\,(T_b - T_a) = (1 - i)\, z_{ab} \tag{8}$$

the phase goes back by just 45°, and the order becomes $n = m - 1$ (0, 2, 4, 6). The reading of Eq. (7) is called the "direct reading," and the reading of Eq. (8) the "dual reading." The direct reading gives the odd orders, and the dual reading gives the even orders.

### 2.2 Reading by the multiplier under one application of $\mathrm{Tri}$ (reading B)

With $m_0, m_1$ the orders before and after $\mathrm{Tri}$ is applied once, the $h$ (one of 1, 3, 5, 7) for which $m_1 \equiv h\, m_0 \pmod 8$ is called the multiplier of this pair. In the dual reading the number $s = h - 1$ (0, 2, 4, 6) is used. The even order $n = m - 1$ changes under one application of $\mathrm{Tri}$ as $n_1 \equiv h\, n_0 + s \pmod 8$. $s$ is not a number by which $n$ is multiplied; it is a renumbering. $h$ is determined only by whether the 2 cells of the pair are F or U (Section 3.2).

Reading A reads the phase of a pair within one state, and reading B reads how the phase changes between before and after 1 step.

### 2.3 Position and spread of a standing wave

When cosine waves of equal amplitude $\cos k\theta$ ($k = 0, \dots, K$) are added, one peak forms at $\theta = 0$. The full width at half maximum of the peak narrows with the highest order: 180° for $K = 1$, 67.91° for $K = 3$, 30.18° for $K = 7$ (values computed by the program that draws Figure 4). The closed form of the sum of cosines of equal amplitude is known as the Dirichlet kernel. For the sum of odd harmonics only, that the width shrinks as $1/(N+1)$ with the highest order $N$ is in Eq. (2.9) of Section 2.3 of [O]. When both odd and even orders are added, the sum is exactly 0 on the opposite side of the peak (180°) ([U] Section 2.6). When only the orders that are multiples of 4 are added, 4 peaks of the same height stand, 90° apart.

In the author's reading, the position of a standing wave is the central phase of the fundamental wave (the base wave), and its spread is the highest order of the harmonics ([U] Section 2.10, [W] §2.1). Without a base wave, the localization can be read, but several positions relative to the whole stand and the position is not determined.

![Figure 4. Explanatory figure of the reading of standing waves (known sums of cosines; not measured values of this system). The position is determined by the central phase of the base wave and the spread by the highest order of the harmonics, and without a base wave several peaks stand.](results/figure_schematic_standing_waves_position_is_the_central_phase_of_the_base_wave_spread_is_the_highest_order_of_the_harmonics_and_without_the_base_wave_several_positions_stand_20261220.png)

### 2.4 Reading by sum and difference at each level

One index of $N = 8$, $n = b_0 + 2 b_1 + 4 b_2$, is divided into 3 levels. Level 0 is 2 adjacent cells, level 1 is 2 adjacent 2×2×2 blocks, and level 2 is 2 arrays of 4×4×4. Whether the sum or the difference is taken at each level is expressed by $s = s_0 + 2 s_1 + 4 s_2$ ($s_L = 1$ means the difference at level $L$), and the values are multiplied by the coefficient $(-1)^{\mathrm{popcount}(s\, \&\, n)}$ and added. This is applied to each of the 3 indices. This way of dividing is a definition placed in this paper.

This corresponds to applying to each index the 3-fold direct product of the 2×2 matrix $\begin{pmatrix} 1 & 1 \\ 1 & -1 \end{pmatrix}$. This family of matrices is known as the Hadamard matrices of Sylvester [Sy], and as a system of functions as the system of Walsh [Wa] (the original papers of both have not been read; the definitions follow the encyclopedias [EoM] and [MW]). A prior example of applying the transform of sums and differences to the system of $\mathrm{Tri}$ is in Section 3.1 of the third rapid communication [R3] (its object is the energy distribution over the outer indices for $N = 64$, which is different from this paper). The result of Section 3.1 of [R3] was judged valid in the audit of the erratum summary [Err].

This reading is different from the discrete Fourier transform, which regards an index as a ring of length 8 and divides it into wavenumbers. This paper uses the sum and difference at each level, which is the same way of dividing as the repetition of reading 2×2×2 as 1×1×1 (Section 4). The difference between the two readings is compared in Section 7.5.

---

## 3. Claim 1: a localized harmonic structure in states that cannot be told apart

### 3.1 The phases of the 28 pairs fall on integer multiples of 45°

**[Fact confirmed by exact computation]** Array 1 (each cell $\pm 1/2$) has 56 ordered pairs of 2 different cells (28 pairs if the order is ignored). The breakdown of the order $m$ read by Eq. (7) is

| Order $m$ | 1 | 3 | 5 | 7 |
|---|---|---|---|---|
| Number of pairs | 12 | 16 | 12 | 16 |

In the dual reading (Eq. (8)), the same pairs fall into the orders 0, 2, 4, 6 as 12, 16, 12, 16 pairs. Putting both together, the weights of the 8 harmonics of orders 0 to 7 are

$$w_0, \dots, w_7 = 12,\ 12,\ 16,\ 16,\ 12,\ 12,\ 16,\ 16 \tag{9}$$

The sum of the weights of the even orders and the sum of the weights of the odd orders are both 56.

For the 64 pairs that include the pair of each cell with itself (8 pairs), the weights of the 8 harmonics are all 16.

### 3.2 $\mathrm{Tri}$ multiplies the phase of a pair by 1, 3, 5 or 7

**[Fact confirmed by exact computation]** The multiplier $h$ when $\mathrm{Tri}$ is applied once is determined by whether the cell of the real part and the cell of the imaginary part of the pair are U or F.

| Real part − imaginary part | U−U | F−U | F−F | U−F |
|---|---|---|---|---|
| Multiplier $h$ | 1 | 3 | 5 | 7 |
| Number of pairs (56 pairs) | 12 | 16 | 12 | 16 |

When it is applied twice, all pairs return to their original orders. The products of the multipliers are closed modulo 8 ($3 \cdot 5 \equiv 7$, $3 \cdot 7 \equiv 5$, $5 \cdot 7 \equiv 3$, and each squared is 1). For the pair of a cell with itself, a cell of U has $h = 1$ and a cell of F has $h = 5$.

On array 1, $\mathrm{Tri}$ multiplies the phase of each pair by 1, 3, 5 or 7. A pair can be read as a harmonic whose order is its multiplier. The view that the harmonics of even and odd orders make a complete network continues from [H10] (the object of [H10] is a different system, on a finite cyclic group).

![Figure 5. Reading the 28 pairs of array 1 of 2×2×2 as harmonics. The classification of the pairs whose phase is multiplied by 1, 3, 5 or 7 under one application of $\mathrm{Tri}$, the corresponding waves, the complete network of the 8 cells, and the dual reading by sum and difference (even phases).](results/figure_tri_on_2x2x2_the_28_pairs_of_cells_as_harmonics_phase_multiplied_by_1_3_5_7_under_one_tri_waves_complete_network_and_the_dual_reading_by_sum_and_difference_with_even_phases_20261220.png)

### 3.3 The linear sum stands at only 1 point

The linear sum of the cosine waves with the weights $w_k$,

$$S(\theta) = \sum_{k=0}^{7} w_k \cos k\theta \tag{10}$$

was computed exactly at the 8 points of the circle $\theta = 45° \cdot j$ **[Fact confirmed by exact computation]**.

| | $j=0$ | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---|---|---|---|---|---|---|---|
| 56 pairs (weights of Eq. (9)) | 112 | 0 | $-8$ | 0 | 0 | 0 | $-8$ | 0 |
| 64 pairs (weights all 16) | 128 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |

For the 64 pairs that include the pair of each cell with itself, the linear sum stands at only 1 of the 8 points and is exactly 0 at the other 7 points. In either way of counting, the weights of adjacent even and odd orders are equal ($w_n = w_{n+1}$, $n = 0, 2, 4, 6$), so the complex sum $\sum_k w_k e^{ik\theta}$ has $(1 + e^{i\theta})$ as a factor and is exactly 0 on the opposite side of the peak, $\theta = 180°$. $w_n = w_{n+1}$ follows from the fact that the dual reading is the same pairs read again after a rotation by 45° (Eq. (8)). The statement of Section 2.3, "when both odd and even orders are added, the opposite side vanishes," holds as the result of a choice of reading, namely that both the direct reading and the dual reading are used. It is not a property of the array. With the even orders only, or with the odd orders only, the peak is not determined as one (Figure 6).

![Figure 6. The sums of the cosine waves weighted by the 28 pairs. The even orders only, the odd orders only, and the linear sum of both. Only when both are added is there one peak.](results/figure_tri_on_2x2x2_the_28_pairs_of_cells_sum_of_the_even_harmonics_only_sum_of_the_odd_harmonics_only_and_linear_sum_of_both_cos_waves_weighted_by_the_number_of_pairs_at_each_phase_20261220.png)

### 3.4 The two ways of numbering cannot be told apart

Reading A (the order $m$ of the phase) and reading B (the multiplier $h$ under one application of $\mathrm{Tri}$) give different numbers to the individual pairs. For example, the pair of the cells 000 and 001 has $m = 1$ and $h = 7$. But the number of pairs for each number agrees in both: 12, 16, 12, 16 for 1, 3, 5, 7 (the tables of Sections 3.1 and 3.2). Since the weights are the same, the linear sum of Eq. (10) is the same curve **[Fact confirmed by exact computation]**.

From the curve of the linear sum, the two readings cannot be told apart. If they cannot be told apart both are correct, and which one is chosen is a matter of choice. This paper does not choose either as the correct reading.

![Figure 7. The linear sum under the two ways of numbering (the order of the phase of the pair, and the multiplier under one application of $\mathrm{Tri}$). Since the weights are the same, the curves coincide.](results/figure_tri_on_2x2x2_linear_sum_of_harmonics_by_two_readings_order_of_the_pair_phase_and_multiplier_under_one_tri_same_weights_same_curve_20261220.png)

### 3.5 In the packed state of 8×8×8 as well, the peak is at only 1 point

**[Fact confirmed by exact computation]** When all 262,144 ordered pairs, including the pair of each cell with itself, of the packed state of $N = 8$ (256 positive cells, 256 negative cells) are read by the same method, the weights of the 8 harmonics are all 65,536, and the linear sum is 524,288 at the single point $j = 0$ and exactly 0 at the other 7 points.

**[Fact confirmed by runs]** When the reference run without a seed (R8) is read by the readout at two levels of Section 7.1, at all of the 4,181 saved steps the weights of the pairs of the upper level were 12, 16, 12, 16, the weights of the pairs of the lower level were the same as at the start, and the deviation of the phases was 0.

### 3.6 What follows from the reading, and what is specific to array 1 and $\mathrm{Tri}$

Among the results of Sections 3.1 to 3.5, what follows from the way of reading and counting is separated here from what is specific to array 1 and $\mathrm{Tri}$ **[Derived consequence]**.

**What follows from the way of reading and counting**

- For a sign array of equal magnitudes with $n_+$ positive cells and $n_-$ negative cells, among the ordered pairs including the pair of each cell with itself, those with a given combination of the signs of the real and imaginary parts number $n_\pm n_\pm$. If $n_+ = n_-$, the 4 combinations are equal in number, the weights of the 8 harmonics are equal, and the linear sum stands at only 1 point. The 16 ($4 \times 4$) of the 64 pairs and the 65,536 ($256 \times 256$) of the 262,144 pairs both follow from the positive and negative cells being equal in number. The 12 and 16 ($4 \times 3$ and $4 \times 4$) of the 56 pairs are the same. This is not limited to array 1.
- That the number of pairs for each number agrees between reading A and reading B follows from there being 4 cells of U and 4 cells of F (U−U and F−F are $4 \times 3$; F−U and U−F are $4 \times 4$).
- The harmonics of even order are the same pairs read again after a rotation by 45° (Eq. (8)). They are not quantities independent of the odd orders.

**What is specific to array 1 and $\mathrm{Tri}$**

- When $\mathrm{Tri}$ is applied, the magnitudes stay equal and the positive and negative cells stay equal in number. Of the 256 sign arrays, those whose magnitudes stay equal number 40 ([B] Section 1.2).
- $\mathrm{Tri}$ multiplies the phase of a pair by 1, 3, 5 or 7, and the cells divide into 4 whose sign changes (F) and 4 whose sign does not change (U) (Section 3.2).
- This structure is kept, in the back-and-forth of period 2, without collapsing however many steps pass (Sections 3.5 and 6.1).

That is, the fact itself that the linear sum stands at 1 point is a manifestation of the positive and negative cells being equal in number. The property of this state lies in the fact that this structure is kept under the repetition of $\mathrm{Tri}$, and that $\mathrm{Tri}$ acts as a structure of harmonics that multiplies the phases by odd numbers.

**Summary of Claim 1**. The blocks of the packed state cannot be told apart from one another (Section 5.1). Even so, the phases of the pairs of cells fall on 8 harmonics, and their linear sum is localized at 1 point. The localized harmonic structure is in the state before a seed is put in.

Programs: `analysis_tri_on_2x2x2_all_28_pairs_of_cells_read_as_complex_numbers_phase_in_units_of_45_degrees_and_the_multiplier_of_the_phase_under_one_application_of_tri_on_the_period_2_array_20261220.py`, `analysis_tri_on_2x2x2_all_64_ordered_pairs_of_cells_including_each_cell_with_itself_weights_of_the_8_harmonics_0_to_7_values_of_the_linear_sum_on_the_8_lattice_points_and_the_factor_1_plus_exp_ix_20261220.py`, and the part of section 2 of the program of Section 1.3.

---

## 4. Claim 2: a base wave can be defined

### 4.1 Reading 2×2×2 as one 1×1×1

In the packed state, every 2×2×2 block has the same 8 values (Section 5.1). Since what cannot be told apart is the same thing, a block is read as one 1×1×1. Then the $N \times N \times N$ state becomes an $(N/2) \times (N/2) \times (N/2)$ array that is "all the same." This is again gathered 2×2×2 at a time and read as one. If $N = 2^k$, the whole becomes one 2×2×2 after $k - 1$ times.

In formulas, the array with all cells 1 is $A_P = A_2 \otimes A_2 \otimes \cdots \otimes A_2$ ($P = 2^{k-1}$, with $k - 1$ factors), and the state is

$$T = \alpha \cdot A_2 \otimes \cdots \otimes A_2 \otimes \sigma \tag{11}$$

$\mathrm{Tri}$ splits factor by factor of the direct product, and $\mathrm{Tri}(A_2) = 8 A_2$, so

$$\mathrm{Tri}(T) = \alpha^3 \cdot 8^{k-1} \cdot A_2 \otimes \cdots \otimes A_2 \otimes \mathrm{Tri}(\sigma) \tag{12}$$

follows **[Derived consequence]**. What is passed across the levels is only the constant factor of 8 per level. For $N = 8$ ($k = 3$) this is $8^2 = 64$, which agrees with the value confirmed in Section 1.3 ($\mathrm{Tri}$ of the 4×4×4 array with all cells 1 has all cells 64).

The order of gathering is not unique. Whether adjacent cells are gathered first or cells whose indices have the same parity are gathered first, both reduce in the end to one 2×2×2 (Figure 8). The only difference is at which level array 1 appears. Which digit is called the outer one is a choice of the reader. Among the factors of the direct product, array 1 is 1 factor, and the others are the 2×2×2 array with all cells 1. In the reading that gathers the cells of the same parity first, the 2×2×2 that remains at the end is array 1 (the upper level of Section 7.1 corresponds to this).

![Figure 8. Gathering the packed state without a seed by reading 2×2×2 as one 1×1×1. Two readings: gathering adjacent cells first, and gathering the cells of the same parity first. For any of $N = 8$, $64$, $512$, the end is one 2×2×2 (explanatory figure).](results/figure_schematic_packed_array_without_seed_read_2x2x2_as_one_1x1x1_two_readings_adjacent_cells_first_or_cells_of_equal_parity_first_both_end_in_one_2x2x2_for_n_8_64_512_20261220.png)

### 4.2 Definition of the base wave

Since 2×2×2 blocks that cannot be told apart can be read as the same as one 1×1×1, a structure with a hierarchy also reduces to 2×2×2 (Section 4.1). Among the factors of the direct product (Eq. (11)), array 1 is only 1 factor, and the harmonic structure of Section 3 is in that 2×2×2. The other factors are 2×2×2 arrays whose cells all have the same value, and since the 8 cannot be told apart, each of them can itself be read as one 1×1×1. When all the factors with all cells 1 are read as 1×1×1, what remains is the single 2×2×2 of array 1. In the reading that gathers adjacent cells first, array 1 is at the first level, and the 2×2×2 that remains at the end has all cells 1. In the reading that gathers the cells of the same parity first, array 1 remains at the end (Section 4.1).

**Definition**. In the reading in which the factor of array 1 remains at the end (the reading that gathers the cells of the same parity first), the wave obtained when the whole is read as one 2×2×2 is called the **base wave** relative to the whole. Each time one goes down one level, one section splits into two in each direction. What $N$ determines is the number of levels that can be descended (the resolution). The harmonic structure is determined by this resolution $N$. One can descend as many levels as the resolution allows.

This paper does not claim that every level has the same harmonic structure.

In this definition, the base wave is determined within the same reading as the harmonics (the relations among blocks, on the side of the values). The wavenumbers obtained by regarding an index as a ring are not used. Since the base wave is determined, the position relative to the whole (the central phase) is determined as one, in the sense of Section 2.3.

The idea that when a lattice is divided into cells and each cell is represented by one variable one returns to a computation of the same type was stated by Kadanoff [Ka] for the Ising model. In [Ka] this is placed as "the two basic assumptions of the model," and the side of a cell is taken to be large. Eq. (12) of this paper holds exactly from the formula of the direct product and is not an assumption. The objects are also different ([Ka] treats the free energy of statistical mechanics; this paper treats one state updated by a map).

---

## 5. Claim 3: without placing a background, an equally spaced lattice can be read as phase differences

### 5.1 The blocks cannot be told apart from one another

**[Fact confirmed by runs]** At $\tau = 0, 1, 2, 1000, 2000, 3000, 4000$ of the reference run without a seed (R8, amplitude $1/2$), the 64 blocks of 2×2×2 were classified by their own 8 values. At every step there was 1 kind (all 64 are the same). For any of the 3 indices, however the block numbers 0, 1, 2, 3 are exchanged, nothing in the state changes.

The contents of the blocks contain no material for telling the blocks apart. This does not mean that position cannot be read. It is the reverse.

**The two halves inside a block**. The derivation of Section 5.2 goes down to the resolution $N$, so at the last level one 2×2×2 block is divided into two halves, the side where the value of an index is even and the side where it is odd. These two halves are not the same when their values are listed (when array 1 is divided by the first index, the numbers of positive and negative cells are 3 : 1 and 1 : 3). Whether they can be told apart is decided by whether there is a map that exchanges the two and leaves the state unchanged. The following 2 maps were checked by a computation in integers **[Fact confirmed by exact computation]**.

- **Map A**: reverse the values of the first index and the third index together ($v \to N - 1 - v$), and multiply the whole array by $-1$. It exchanges the two halves along the first index, and the two halves along the third index.
- **Map B**: reverse the value of the second index, and exchange the first index and the third index ($T_{ijk} \to T_{k,\,N-1-j,\,i}$). It exchanges the two halves along the second index.

Both A and B leave array 1 and the packed states of $N = 8$ and $16$ unchanged. Both commute with $\mathrm{Tri}$ (checked on arrays whose cells are all different integers, for sides 2, 3 and 4). The states after $\mathrm{Tri}$ is applied once and twice are also unchanged by A and B. The factor $-1$ of A is a common factor of the whole and does not appear in the ratios of the cells (Section 1.4). A map that reverses the value of only one index changes the state, even if a factor $-1$ is allowed.

Therefore not only the blocks but also the two halves inside a block, for each of the 3 indices, are carried into each other by an exchange that changes neither the state nor $\mathrm{Tri}$.

Program: `check_array_1_and_packed_n8_state_slice_sums_along_each_index_and_symmetries_exchanging_the_two_halves_along_each_index_and_their_covariance_under_tri_exact_integers_20261221.py`

### 5.2 They are equally spaced because they cannot be told apart

**[Author's reading. A hypothesis; it needs verification]**

Position is not something read from a difference in the contents of the blocks. It is read from the central phase of the base wave (Section 2.3).

In Section 4.2, things that cannot be told apart were folded into one 1×1×1. Here, conversely, one is opened up to the resolution $N$. How far it is opened is an operation of the reader, who chooses the resolution $N$.

The whole is read as one turn (360°) of phase, and a section is read as an interval of phase. One interval splits into 2 intervals each time one goes down one level. The 2 that have split cannot be told apart (Section 5.1: the blocks have the same values, and the two halves of the last level are exchanged by the maps A and B). If their widths differed, that would become material for telling the 2 apart, contrary to the fact of Section 5.1. Therefore the 2 widths are equal, and the central phases are fixed at the positions 1/4 and 3/4 of the original interval. When this is repeated level by level, the intervals of the same level all have the same width, and the central phases are equally spaced.

The exchange used in this derivation is only the exchange of the 2 that have split from the same interval. The state does not change under any exchange of the blocks (Section 5.1), but not all of these are required of the way the phases are placed. A placement that does not change under all the exchanges is only an arrangement in which every 2 are equally far apart, and with 4 or more it does not fit on a circle. Reading the whole as one turn of phase, and which digit is read as the outer level, are things placed by the reader.

For one direction, with the whole as 360°, the central phases of the $N$ sections are

$$\varphi_n = \frac{360°}{N}\left(n + \frac{1}{2}\right), \qquad n = 0, \dots, N-1 \tag{13}$$

For $N = 2$ they are 90° and 270°; for $N = 4$, 45°, 135°, 225°, 315°; for $N = 8$, 8 values every 45° starting from 22.5°. Each time one goes down one level, one central phase splits into the 2 on either side of it.

Since the same can be said for the 3 directions, $N^3$ positions can be read as triples of phases $(\varphi_i, \varphi_j, \varphi_k)$.

What can be read is the phase difference. The $n$ of Eq. (13) is not the value of an index but a name for a phase difference. Where the origin is put is not in the state; it is a choice of the reader. There is no edge either.

The 3 indices are not on an equal footing **[Fact confirmed by exact computation]**. The second index has a role in Eq. (1) that differs from that of the first and third indices (in the sandwich form of Section 1.1, the second index is the number of the matrix, and the first and third indices are the row and the column of the matrix), and it can also be told apart from the values of the state. The 2 slices of array 1 cut by the second index both have 2 positive and 2 negative cells and sum 0, and the 2 slices cut by the first index or by the third index have 3 : 1 and 1 : 3 and sums $\pm 2$. The multiplier $h$ (Section 3.2) of the pairs that differ in only one index is 1 and 5 for the second index, and 3 and 7 for the first and third indices. The first index and the third index are exchanged by the map B, so they cannot be told apart from each other. v1.0 wrote here that "which direction is called the first axis is not in the state"; for the second index this was an error. The derivation of equal spacing is made for one index at a time, and does not use that the 3 are on an equal footing. However, the "the two halves are exchanged" that the derivation uses is not shown by a map that moves that index alone. A map that reverses the value of one index alone changes the state (Section 5.1). The map A, which exchanges the two halves of the first index, exchanges the two halves of the third index at the same time, and the map B, which exchanges the two halves of the second index, also exchanges the first index and the third index. What the derivation needs is that there is a map that carries the two halves split along one index into each other without changing the state; it does not need that the map leave the other indices unmoved. Therefore the equal spacings of the 3 indices are not shown independently of one another. The exchange of the halves of the first index and that of the third index are made by one and the same map. How the fact that 1 of the 3 is different is to be applied to the reading of the 3 directions of space is not decided in this paper (Section 8.4).

![Figure 9. The central phases of a symmetric state are equally spaced. One section splits into two at each level, and in 3 directions $N^3$ positions can be read as phase differences (explanatory figure).](results/figure_schematic_central_phases_of_a_symmetric_state_are_equally_spaced_one_cell_splits_into_two_at_each_level_and_three_directions_give_n_cubed_positions_as_phase_differences_20261220.png)

![Figure 10. The 64 blocks of 2×2×2 classified by their own 8 values ($N = 8$, amplitude $1/2$). Without a seed all are the same (1 kind), and there is no material for making the spacing unequal. When a seed is put into 3 cells, there are 2 kinds at $\tau = 0$ and 8 kinds from $\tau = 1$ on (whether the number is 0 or not, for each index). The part with a seed is the record of Section 7.4.](results/figure_n8_packed_8x8x8_amplitude_1over2_which_of_the_64_blocks_of_2x2x2_cells_can_be_told_apart_by_their_own_8_values_no_seed_1_kind_seed_at_step_0_2_kinds_and_from_step_1_on_8_kinds_20261220.png)

### 5.3 A gauge-like lattice made by standing waves that are at rest and localized

This lattice has the following properties.

- **It is at rest**. In the state without a seed, the ratios of the cells do not move at all for 40,000 steps (Sections 1.4 and 3.5). Only the signs go back and forth in 2 steps.
- **It is localized**. The linear sum of the harmonics stands at 1 point (Section 3).
- **It is gauge-like**. What is meant by gauge here is a scale. The phase of the fundamental wave becomes a provisional origin, and position is measured by the phase difference from it (in the sense of [U] Section 2.10). How the origin is taken is a choice, and the phase differences that can be read do not change when it is replaced.

What was put in and what was read out are written separately. What was put in is that there are 3 indices, $N$, that array 1 is packed into everything, and that the whole is read as one turn of phase (Section 5.2). That there is no edge is contained in reading it as one turn of phase. What was read out is that position is a phase difference, that the spacing is equal, and that there is no origin. A lattice dividing space into $N^3$ was not placed as a background. Without assuming a background, a background is read out.

### 5.4 Reading it as the subjective space of an inhabitant of a geodesic of $S^3$

**[Author's reading. A hypothesis; it needs verification]**

Seen through the phase difference in one direction, this lattice is flat, and the 3 directions look orthogonal to one another. And yet the whole is finite, and after advancing $N$ it returns to where it was. It is closed because the whole was read as one turn of phase (Section 5.3). In one direction it looks flat, and the whole is closed. The author reads this as the subjective space of one who lives on a geodesic of $S^3$ read through the central projection of radius $R$.

Motion along a great circle looks like motion along a straight line to the inhabitant. Equal graduations of phase $\Delta\varphi$ look to the inhabitant like graduations of equal length $R\, \Delta\varphi$. When one central projection onto a tangent plane is fixed, the point of phase $\varphi$ is mapped to $x = R \tan\varphi$, equal $\Delta\varphi$ do not become equal lengths, and only half a turn is mapped (left of Figure 11). $R\, \Delta\varphi$ is the graduation at the feet of the inhabitant ($\varphi = 0$) when the inhabitant takes the point where they are as the axis of the projection. Since the structure of the subjective space is the same whichever point is taken as the axis ([H1c]), the inhabitant reads graduations of the same length after moving on as well. What closes after $N$ is the row of these graduations at the feet, not the coordinate on the figure of one projection. The inhabitant means to be measuring a distance, and is measuring a phase difference. Since $N$ graduations make one turn, if one graduation is taken as the unit, $R = N / 2\pi$ (1.2732 for $N = 8$). The direction of the bending, $R$, appears in none of the 3 directions. $R$ cannot be read as a length in a reading along a line ([H1b] Theorem 5.2).

Reading the 3 phases as the product of 3 independent circles (a torus) is not this reading. What the inhabitant reads is the phase difference along a geodesic, and it is only that none of the 3 directions contains the direction of the curvature. What tells $S^3$ and the torus apart, from the state, is the cross term that appears when an area is swept ([H6]). The comparison of the cross term has not been achieved in this paper, and it is placed in task (iii) for the next paper (Section 8.3).

That the metric of the Lorentzian version of the central projection [H1] coincides with the metric of the Beltrami coordinates of de Sitter spacetime was written in Appendix C of [H1]. That geodesics are straight lines on the Beltrami coordinates is shown by Guo et al. [G] ([G] does not use the term "central projection"). That a subjective space can be made for each choice of the axis of the centre of projection, and that their structures are identical, was written in [H1c]. Constructions that read out locality or distance without placing a background include quantum graphity [X4], [X5] and the construction that makes a distance from the mutual information of a quantum state [X8]. The differences from this paper are written in Section 10.3.

![Figure 11. An inhabitant on a great circle reads equal graduations of phase as graduations of equal length $R\,\Delta\varphi$ on a straight line. The central projection of radius $R$, and the closing after $N$ graduations (explanatory figure).](results/figure_schematic_resident_on_a_great_circle_reads_equal_phase_steps_as_a_straight_line_of_equal_lengths_r_times_delta_phi_central_projection_of_radius_r_and_closure_after_n_steps_20261220.png)

**Summary of Claim 3**. In the state without a seed, the blocks cannot be told apart from one another. Therefore, once the whole is read as one turn of phase, the spacing is equal, and position can be read as the difference of the central phases of the base wave. Although no background space is assumed, a lattice of equally spaced scale made by standing waves that are at rest and localized is read out, and it looks like $S^3$ as a background. What was confirmed as fact is that the blocks cannot be told apart (Section 5.1), that the state is at rest, that the harmonic structure is localized, and that a base wave can be defined. The equally spaced lattice and the reading as $S^3$ are the author's hypothesis placed on top of these.

---

## 6. Claim 4: the half-wavelength beat in the direction of development (with a seed)

### 6.1 Without a seed, no long period appears

**[Fact confirmed by runs]** In the reference runs without a seed (R5 and R8, $N = 8$, 40,000 steps), at all saved steps the 512 cells were nonzero, the ratios between cells were the same as at the start, and the displacement was 0. The signs go back and forth in 2 steps.

What occurs in the state without a seed is only the short-term repetition of period 2. A change of long period (long-term development) does not occur for 40,000 steps. From Eq. (4), this holds for all steps **[Derived consequence]**.

### 6.2 When a seed is put in, a long-period beat appears

**[Fact confirmed by runs]** In the run with equal seeds $\varepsilon = 1/16$ (R5), the displacement $u_c$ spreads in 2 steps to 485 of the 512 cells (the remaining 27 cells are in the same class as the ruler cell, and that their displacement is 0 is due to the definition of the reading; Section 6.3), and continues as a back-and-forth of 2 steps with a size proportional to $\varepsilon$ (0.0067 to 0.0073 at the maximum over the even steps). On top of it rides a small component that moves slowly. The movement per step is proportional to $\varepsilon^2$ and the number of steps the movement takes is proportional to $1/\varepsilon$, so the height of the peak is proportional to $\varepsilon$. The value at the even steps of the displacement of the cell (2,3,4) starts from 0, becomes a peak at $\tau = 960$ ($2.834 \times 10^{-5}$), and returns to 0 at $\tau = 1920$ ($-7.7 \times 10^{-8}$).

The number of steps from 0 through the peak and back to 0 is written $T$. In this paper $T$ is called the period of the beat. Since it is the span in which the displacement goes from 0 through one peak and back to 0, as a wave it corresponds to a half wavelength. What returns to 0 is the slowly moving component of the displacement of the class of the cell (2,3,4), not the whole of the state. Seen through the components of Section 7.2, at $\tau = 2000$ of the run with equal seeds, $c_{ik}$ has moved from $-1.2203$ at the start to $1.3172$ (values multiplied by $10^4$, as in the table of Section 7.2). Together with the runs in which $\varepsilon$ was changed (R6),

| Seed | Step of the peak | $T$ (step of the return to 0) | $T \varepsilon$ | Step of the switch | Switch ÷ $T$ |
|---|---|---|---|---|---|
| Equal seeds $1/16$ | 960 | 1,920 | 120.0 | 3,860 | 2.010 |
| Equal seeds $1/32$ | 1,920 | 3,860 | 120.6 | 7,700 | 1.995 |
| Equal seeds $1/64$ | 3,860 | 7,700 | 120.3 | 15,420 | 2.003 |
| Different seeds $(1/16, 1/32, 1/64)$ | 2,440 | 4,880 | – | 8,260 | 1.693 |

(the long runs are saved every 20 steps, so the values of the steps are read in increments of 20 steps). The step of the switch is the saved step at which the maximum of the displacement over all cells first exceeds 0.1. The first saved step at which the state is the state after the switch (Section 7.3) is 3,860 for equal seeds $1/16$ and 8,280 for different seeds. $T$ is proportional to $1/\varepsilon$. The height of the peak is proportional to $\varepsilon$ ($2.834 \times 10^{-5}$, $1.419 \times 10^{-5}$, $7.097 \times 10^{-6}$).

With equal seeds, the displacement diverges at the step $2T$, and the state switches to a different form (Section 7.3). With different seeds, the switch is at $1.693\, T$, which departs from 2.

**The sign of the seed**. The runs so far are those in which the 3 cells are multiplied by $(1 + \varepsilon)$ ($\varepsilon > 0$). In the runs in which the same 3 cells are multiplied by $(1 - \varepsilon)$ (R7), no peak appears. The maximum displacement at the even steps of the runs moves from 0.0078 at $\tau = 1000$ to 1.0001 at $\tau = 2000$ for the equal seed $1/16$, and from 0.0063 at $\tau = 2000$ to 1.0005 at $\tau = 5000$ for different seeds, and after that does not move up to 40,000 steps **[Fact confirmed by runs]**. In the equation of the slow flow (Section 6.3), the seeds of the reversed sign follow the forward path in the reverse direction, and diverge at 1,928.1 steps for the equal seed $1/16$ (the same number of steps as the forward $T$) and at 3,385.0 steps for different seeds **[Numerical computation]**. For these 3 cells, the motion from 0 through a peak and back to 0 appears only on the side $\varepsilon > 0$. The runs with a seed in a single cell (R2, R3) go up to 100 steps and do not reach $T$. Whether a peak appears for other placements of the seed has not been checked.

![Figure 12. The beat of the displacement of the cell (2,3,4) in the long runs of $N = 8$ with a seed. For the 4 seed settings, drawn against the number of steps, and overlaid with the number of steps divided by $T$.](results/figure_n8_packed_8x8x8_long_runs_beat_of_the_displacement_of_cell_2_3_4_for_four_seed_settings_against_tau_and_against_tau_over_beat_period_20261219.png)

### 6.3 The reduced equations and the proportionality to $N^3$

The packed state with seeds put into the 3 neighbours can be written with $4^3 = 64$ variables when the values of an index are divided into 4 classes: "0," "1," "the even ones of the other pairs," and "the odd ones of the other pairs." $N$ enters only as the weight $m = N/2 - 1$ of the classes of "the other" **[Derived consequence]**. This map of 64 variables was compared with the saved runs **[Fact confirmed by runs]**.

- $N = 8$ ($m = 3$): difference 0 from the reference run. From the runs with equal seeds and with different seeds, the relative difference of the ratios of the 512 cells is $3 \times 10^{-153}$ or less up to $\tau = 3000$.
- $N = 64$ ($m = 31$): $6.7 \times 10^{-154}$ or less up to $\tau = 100$ from the run in which the cell (0,0,0) was multiplied by $17/16$ (R2).

Since what is read is the ratio to the ruler cell, the displacement of the class of the ruler is fixed to 0. The variables of the displacement number 63, and the first-order part of the map of 2 steps is a 63×63 matrix. This first-order part is a projection (19 eigenvalues 1 and 44 eigenvalues 0, 63 in all; the same for $m = 3, 31, 255$; in a numerical computation with 50 digits, the deviation from a projection is $10^{-50}$ or less) **[Numerical computation]**. To first order, the displacement falls onto 19 directions in 2 steps and does not move after that. The slow movement comes only from the second-order terms. Putting $\xi = \varepsilon \tau / 2$, the equation of the slow flow $dA/d\xi = J\, Q(A)$ was made from the second-order terms and solved numerically **[Numerical computation. The equation is a derived consequence]**.

| $m$ ($N$) | Equal seeds: $T \varepsilon$ | Divergence × $\varepsilon$ | Divergence ÷ $T$ | Different seeds (ratio 1 : 1/2 : 1/4): divergence ÷ $T$ |
|---|---|---|---|---|
| 3 (8) | 120.507 | 241.013 | 2.0000 | 1.6927 |
| 7 (16) | 964.053 | 1,928.107 | 2.0000 | 1.6927 |
| 31 (64) | 61,699.4 | 123,398.8 | 2.0000 | 1.6927 |
| 255 (512) | 31,590,101 | 63,180,202 | 2.0000 | – (the computation was stopped before reaching the divergence) |

The values for $N = 8$ agree with the values of the runs ($T\varepsilon$ = 120.0 to 120.6; switch ÷ $T$ = 2.00, 1.693). For $\varepsilon = 1/16$, $T = 1{,}928.1$ steps and the divergence is at 3,856.2 steps. When the 3 runs with equal seeds are extrapolated to $\varepsilon \to 0$, the difference from the slow flow goes down to $10^{-3}$ at the maximum.

$T \varepsilon$ becomes 8 times larger each time $N$ is doubled. $964.053 / 120.507 = 8.000$ and $61{,}699.4 / 120.507 = 512.0$, and $T \varepsilon = 0.2354 \times N^3$. $N^3$ is the number of all cells.

The proportionality to $N^3$ comes from the computation of the reduced equations. What was confirmed by long runs with a seed is $N = 8$ only. The reduced equations themselves agree with the run of $N = 64$ as well.

### 6.4 Reading it as a half wavelength

**[Author's reading. A hypothesis; it needs verification]**

The span in which the displacement of the class of the cell (2,3,4) starts from 0, passes through one peak and returns to 0 is half of a wave (it is not that the whole of the state returns; Section 6.2). The author reads this as a half wavelength in the direction of development.

- This beat is not in an integer relation with the harmonics (the back-and-forth of 2 steps and its integer relations). The period is determined by $\varepsilon$ and $N^3$ and becomes as long as one likes.
- The displacement $u_c$ is a ratio between cells within one state (Eq. (6)). What moves the slow flow is only the second-order terms, that is, the products of the components of the state itself (cross terms). The beat is the result of the state interfering with itself, and there is no need to bring in a partner wave from outside.
- The position $\xi$ on the slow flow can be read from the ratios of the components of one state. Without counting the steps, how far it has advanced can be read from the state.

Therefore, this beat can serve as the base that makes the scale (gauge) of the direction of development. Whereas the base wave of the spatial directions (Section 4) could be defined without a seed, the half wavelength of the direction of development can be read only when a seed is put in.

**Summary of Claim 4**. Without a seed, what occurs is only the repetition of period 2, and long-term development does not occur. When a seed is put in, a half-wavelength beat of $T = 120.507 / \varepsilon$ steps ($N = 8$) appears; in the reduced equations it is proportional to $N^3$, and with equal seeds the run diverges at 2 periods. That this can serve as the base of the gauge of the direction of development is the author's reading.

Programs: `analysis_packed_state_with_seeds_on_pair_0_reduced_to_64_variables_with_weights_1_1_m_m_check_against_the_n8_runs_and_linear_part_of_the_two_step_map_20261219.py`, `analysis_packed_state_with_seeds_on_pair_0_slow_flow_from_the_quadratic_term_of_the_two_step_map_on_the_19_unchanged_directions_predicted_beat_period_and_blow_up_for_m_3_31_255_20261219.py`, `analysis_n64_base_point_state_and_n64_packed_state_with_seeds_on_pair_0_same_64_variable_reduction_with_m_7_and_m_31_check_against_the_saved_runs_and_predicted_blow_up_step_20261219.py`, `analysis_packed_state_slow_flow_against_the_three_equal_seed_runs_extrapolated_to_eps_zero_at_equal_eps_times_tau_is_the_flow_the_limit_and_is_the_rest_the_next_order_20261219.py`, readout `readout_n8_packed_8x8x8_long_run_to_40000_three_neighbours_times_1_plus_eps_displacement_at_even_and_next_step_every_20_steps_static_swing_moving_parts_along_i_j_k_and_their_turning_points_20261219.py`.

---

## 7. Observations of the runs with a seed (record)

This section is a record for the tasks for the next paper (Section 8). It is not a claim. From the measurements written here, this paper draws no conclusion about the movement of the spacing of the lattice, the shift of the central phase, translation, or excitation.

What is used is the 4,181 saved steps of the runs of R8 with amplitude $1/2$ (reference, equal seeds $1/16$, different seeds). All of it is **[Fact confirmed by runs]**.

### 7.1 The readout at two levels

The 512 cells are divided into 8 groups by the parity of the indices, $p = (i \bmod 2,\ j \bmod 2,\ k \bmod 2)$ (64 cells each). The **upper level** is the relations among the sums $V_p$ of the 8 groups (one 2×2×2), and the **lower level** is the differences among the 64 cells within each group. The sum of squared deviations from the values without a seed was read for each level.

| | Lower level (within the groups) | Upper level (between the groups) |
|---|---|---|
| Reference (without a seed) | 0 at all saved steps | 0 at all saved steps |
| Equal seeds, $\tau = 0$ | $1.154 \times 10^{-2}$ | $1.144 \times 10^{-4}$ |
| Equal seeds, $\tau = 1$ | $1.014 \times 10^{-3}$ | $1.152 \times 10^{-4}$ |
| Equal seeds, $\tau = 2 \sim 3840$ | $1.013 \times 10^{-3} \sim 1.058 \times 10^{-3}$ | $1.151 \times 10^{-4} \to 5.987 \times 10^{-1}$ |
| Different seeds, $\tau = 2 \sim 8260$ | $4.074 \times 10^{-4} \sim 4.366 \times 10^{-4}$ | $5.690 \times 10^{-5} \to 1.797$ |

The lower level drops to about 1/11 in 1 step, and after that hardly moves until just before the switch. What moves is the upper level. The first even saved step at which the upper level exceeds the lower level is $\tau = 3540$ for equal seeds and $\tau = 7760$ for different seeds. The last saved step before the state becomes the state after the switch (Section 7.3) is 3,841 for equal seeds and 8,261 for different seeds.

![Figure 13. The readout at two levels of the runs with a seed. The sums of squared deviations between the 8 groups (upper level) and within the groups (lower level), drawn at the even saved steps up to the switch.](results/figure_n8_packed_8x8x8_seeded_runs_two_levels_squared_deviation_between_the_8_groups_upper_level_and_inside_the_groups_lower_level_at_every_even_saved_step_up_to_the_switch_20261220.png)

### 7.2 The 7 components of the upper level

When the 8 sums $V_p$ of the upper level are split into sum and difference along each of the 3 indices, 7 components $c_i, c_j, c_k, c_{ij}, c_{jk}, c_{ik}, c_{ijk}$ are obtained besides the total sum. The values at the even steps of the run with equal seeds ($\times 10^4$) are as follows. At the odd steps, the signs of $c_j$, $c_{ij}$ and $c_{jk}$ are reversed.

| $\tau$ | $c_i$ | $c_j$ | $c_k$ | $c_{ij}$ | $c_{jk}$ | $c_{ik}$ | $c_{ijk}$ |
|---|---|---|---|---|---|---|---|
| 0 | 1.2203 | 1.2203 | 1.2203 | $-1.2203$ | $-1.2203$ | $-1.2203$ | $-3.6608$ |
| 1000 | 0.9612 | 1.2198 | 0.9612 | $-1.5552$ | $-1.5552$ | 0.0527 | $-3.6717$ |
| 2000 | 1.2701 | 1.2193 | 1.2701 | $-1.1774$ | $-1.1774$ | 1.3172 | $-3.6719$ |
| 3000 | 2.8700 | 1.2187 | 2.8700 | $-0.5214$ | $-0.5214$ | 3.0804 | $-3.6721$ |
| 3600 | 9.9755 | 1.2161 | 9.9755 | $-0.1523$ | $-0.1523$ | 10.0532 | $-3.6729$ |
| 3840 | 193.54 | 1.1487 | 193.54 | $-0.0773$ | $-0.0773$ | 193.55 | $-3.6953$ |

- The component of the second index alone, $c_j$, and the component of all 3 indices, $c_{ijk}$, hardly move until just before the switch.
- What moves is the 5 that involve the first and third indices. $c_{ik}$ passes through 0 at $\tau = 960.7$.
- The sum of squares of the 7 stays within 5% of its value at the start up to $\tau = 2160$. The first half is an interchange that nearly keeps the sum of squares.
- In the latter half, $c_i$, $c_k$ and $c_{ik}$ grow together and diverge.
- With different seeds, $c_{ik}$ passes through 0 at $\tau = 2439.0$, $c_{jk}$ at 1,488.4 and 3,395.2, and $c_i$ at 5,835.4.

![Figure 14. The 8 sums of the upper level split into 7 components by sum and difference along the 3 indices. The components that do not move, those that turn, and those that diverge.](results/analysis_n8_packed_8x8x8_amplitude_1over2_runs_upper_level_8_sums_split_by_sum_and_difference_along_the_three_indices_into_7_components_which_stay_which_turn_and_which_grow_over_the_saved_steps_20261220.png)

### 7.3 After the switch the state has rank 1

The state after the switch (equal seeds, from $\tau = 3860$ on) coincides with a product of 3 vectors, $T_{ijk} = a_i\, b_j\, c_k$ (rank 1). The relative distance from rank 1 is $4.5 \times 10^{-7}$ at $\tau = 3860$ and of the order of $10^{-154}$ from $\tau = 3880$ on (the floor of the precision of the computation), and the ratios between cells stay at the same values up to 40,000 steps.

The state at $\tau = 4000$ was taken as the initial value, and the same 3 cells were multiplied by $17/16$ once more (R9). The distance from rank 1 became smaller as

$$0.166 \to 6.1 \times 10^{-5} \to 2.7 \times 10^{-10} \to 2.0 \times 10^{-21} \to 9.1 \times 10^{-43} \to 2.3 \times 10^{-86} \to 8.8 \times 10^{-155}$$

at a rate at which the number of digits nearly doubles at every step, and it was back at the floor of the precision of the computation after 6 steps. It then does not move for 200 steps. During these 200 steps, no beat appeared in the rank-1 state.

![Figure 15. The run in which the same seed was put once more into the rank-1 state after the switch. The distance from rank 1 becomes smaller at a rate at which the number of digits nearly doubles at every step, and is back at the floor after 6 steps.](results/figure_n8_rank_1_state_after_the_switch_same_seed_put_in_again_distance_from_rank_1_at_every_step_squares_at_each_step_and_is_back_at_the_floor_after_6_steps_20261220.png)

### 7.4 The kinds of blocks

The 64 blocks of 2×2×2 were classified by their own 8 values (Figure 10).

| | Number of kinds | Breakdown |
|---|---|---|
| Without a seed (all steps read) | 1 | 64 |
| With a seed, $\tau = 0$ | 2 | 1, 63 |
| With a seed, from $\tau = 1$ on (both equal seeds and different seeds, up to $\tau = 4000$) | 8 | 1, 3, 3, 3, 9, 9, 9, 27 |

The 8 kinds after the seed is put in are divided only by whether, for each of the 3 indices, the block number is 0 (the same as the block into which the seed was put) or not. For the blocks of numbers 1, 2, 3, nothing changes when they are exchanged, for any index.

### 7.5 Comparison of the reading by sum and difference at each level with the reading by the Fourier transform

The quantity $Q_d(s)$, obtained by reading the deviation from the reference by sum and difference at each level (Section 2.4), and the quantity $P_d(k)$, obtained by reading it by the discrete Fourier transform that regards an index as a ring of length 8, were compared at all saved steps. The components correspond in groups, as follows.

| Sum and difference at each level, $s$ | Wavenumber of the Fourier transform, $k$ | Meaning |
|---|---|---|
| 0 | 0 | Sum at every level |
| 1 | 4 | Difference at level 0 only |
| 2, 3 | 2, 6 | The highest difference is at level 1 |
| 4, 5, 6, 7 | 1, 3, 5, 7 | The highest difference is at level 2 |

- The group sums agree between the two readings at all saved steps (the relative difference is $9.7 \times 10^{-13}$ or less for equal seeds and $1.8 \times 10^{-12}$ or less for different seeds).
- What differs is only the way of dividing within a group. Read for equal seeds, $\tau = 2000$, index $i$: in the group of the 3rd row of the table, the reading at each level gives 0.0079125 for $s = 2$ and 0.0392851 for $s = 3$, and the Fourier transform gives 0.0235988 for both $k = 2$ and $k = 6$ (the sum is 0.0471976 in both). In the group of the 4th row, the reading at each level gives 0.0079125 for $s = 4, 6$ and 0.0392851 for $s = 5, 7$, and the Fourier transform gives 0.0125069 for $k = 1, 7$ and 0.0346907 for $k = 3, 5$ (the sum is 0.0943952 in both). The reading at each level gives the same 2 values in either group (sum or difference at level 0). In the Fourier transform, $k = 1, 2, 3$ are lined up with a slope, 0.0125069, 0.0235988, 0.0346907, and this slope is a mixture of the 2 values at each level.
- In the reading at each level, the components that take the difference between blocks stay, from $\tau = 2$ to 3,840, at 0.00791 to 0.00823 (sum at level 0) and 0.0393 to 0.0421 (difference at level 0). The 2 components that do not take the difference between blocks grow as 0.2756 → 203.2 and 0.3538 → 208.4.

In the course of this research (in the afternoon of December 20), a readout was made that read the component of wavenumber 1 of the Fourier transform as the "base wave." In it the harmonics were defined by the phases of the pairs (on the side of the values) while the base wave alone was brought in from the side of the indices, so they were not the fundamental and the harmonics of the same standing wave. This paper does not use that readout as a result. It is listed in Appendix A as a record.

![Figure 16. The deviation of the run with equal seeds read by the Fourier transform ($\tau = 2000$), read by sum and difference at each level ($\tau = 2000$), and the change of the components of index $i$ against the number of steps. The group sums agree, and only the way of dividing within a group differs.](results/figure_n8_packed_8x8x8_equal_seed_deviation_from_the_reference_read_without_fourier_by_sum_and_difference_at_3_levels_against_fourier_wavenumbers_group_sums_equal_split_inside_the_groups_differs_20261220.png)

### 7.6 The public viewer

The displacement from the reference of the run in which the cell (0,0,0) of the packed state of $N = 8$ was multiplied by $17/16$ (R3) can be seen at all steps in the public viewer (the tab `三角形ループ積の状態` ("states of the triangle-loop product") at `https://www.salesweb2.jp/unity/`). The viewer draws each cell as a sphere at the position of its indices $(i, j, k)$. There is no intention of reading the indices as places; it is an arrangement for looking.

![Figure 17. The displacement from the reference seen in the public viewer ($N = 8$, the cell (0,0,0) multiplied by $17/16$, $\tau = 0, 1, 2, 10$). The displacement spreads in 2 steps to 7/8 of all the cells.](results/figure_unity_viewer_public_site_packed_n8_displacement_from_the_reference_cell_000_times_17over16_screenshots_at_tau_0_1_2_10_20261220.png)

The names of the programs are listed in Appendices A.2 and A.3.

---

## 8. Tasks for the next paper

They are not claimed in this paper. They have not been started either.

### 8.1 (i) Are the development that needs a seed and the gauge of the space of high symmetry compatible?

The equally spaced lattice of Claim 3 follows from the blocks not being able to be told apart from one another. The beat of Claim 4 appears only when a seed is put in, and when a seed is put in the blocks divide into 8 kinds (Section 7.4). Whether the equally spaced scale of the spatial directions and the scale of the direction of development can be read at the same time in one and the same state is not settled.

### 8.2 (ii) What moves when a seed is put in?

How the spacing of the gauge moves when a seed is added. Whether the central phase of the localization moves like a translation. Whether that is seen as an excitation of the gauge. Or whether the gauge does not move much and the central phase that is the base of a particle-like localized wave moves much.

The record of Section 7 is material for this question. It was measured that only the upper level moves, that the components divide into those that move and those that do not, and that the blocks of numbers 1, 2, 3 remain unable to be told apart. A method of reading that as a shift of the central phase does not exist yet.

### 8.3 (iii) How to read the phase $t$ of the direction of development

In the author's reading, the radius $R$ of the direction invisible to the inhabitant contains both the radius $R'$ of space and the $t$ of the direction of development. Putting $R^2 = R'^2 + t^2$, $x^2 + y^2 + z^2 = R^2$ takes the form

$$x^2 + y^2 + z^2 - t^2 = R'^2 \tag{14}$$

That the minus sign appears when an imaginary-valued coordinate is squared without conjugation was written in Section 5 of [H7] ([H7] does not identify that coordinate with $R$ or $t$). The author thinks that the direction of development looks equally spaced because the choice of observation called the invariance of the speed of light fixes the graduations so that it looks that way. It is not that it is equally spaced; it is read so that it looks equally spaced.

This is an interpretation and not a claim of this paper. Which quantity of the state corresponds to $t$ is not settled. It can be said only that the beat of Section 6 is material for it.

![Figure 18. Explanatory figure of the combined radius $R^2 = R'^2 + t^2$. The form $x^2 + y^2 + z^2 - t^2 = R'^2$, and $R/R' = 1/\cos\eta$ against the phase $\eta$ (explanatory figure of the interpretation; not measured values).](results/figure_schematic_combined_radius_r_squared_equals_space_radius_squared_plus_t_squared_gives_x2_plus_y2_plus_z2_minus_t2_equals_r_prime_squared_and_r_over_r_prime_against_the_phase_eta_20261220.png)

**Computation of the cross term (material)**. The composition of the multipliers of 2 directions, and the phases of the pairs within one state, were compared with the relation of the sphere **[Fact confirmed by exact computation]**.

- The multiplier under one application of $\mathrm{Tri}$, when 2 directions are composed, is $h_{\text{both}} \equiv h_a h_b \pmod 8$. For $s = h - 1$ of the dual reading this is $s_{\text{both}} = s_a + s_b + s_a s_b$, and the linear sum $s_a + s_b$ does not fit (for $s_a = 2$, $s_b = 6$ the linear sum is 0 and the value read is 4). A product term (cross term) enters the composition.
- Within one state, the phases $\alpha$, $\beta$ of the pairs in which one index is changed and the phase $\gamma$ of the pair in which two are changed were put into the relation of the sphere, $\cos\gamma = \cos\alpha \cos\beta$. In the direct reading it holds in 0 of the 24 cases (the $|\gamma|$ read is 45° in 12 cases and 135° in 12 cases; when $|\alpha| = |\beta| = 45°$, it would be 60° for the sphere and 63.64° for the flat case). In the dual reading it holds in 12 of the 24 cases.

Putting only the array of one moment into the formula of the sphere amounts to dropping the direction of development. The author thinks that this is why it does not fit, but a comparison that includes the direction of development has not been achieved.

![Figure 19. The cross term of 2 directions. The composition $s_a + s_b + s_a s_b$ of the multipliers under one application of $\mathrm{Tri}$, and the phases of the pairs within one state compared with the relations of the sphere and of the plane.](results/figure_tri_on_2x2x2_cross_term_of_two_directions_multiplier_under_one_tri_composed_as_s_a_plus_s_b_plus_s_a_s_b_and_pair_phases_of_one_state_against_the_sphere_and_flat_relations_20261220.png)

### 8.4 Other things that remain

- The relation between the beat and the divergence. The reason why the divergence is at exactly 2 periods with equal seeds, the reason why it is 1.6927 with different seeds, and closed formulas for the numbers $0.2354$ and 19 have not been derived.
- The form of the divergence (to the pole of which function it corresponds) has not been examined.
- How the fact that the second index can be told apart from the first and third indices (Section 5.2) is to be applied to the reading of the 3 directions of space. That the component of the second index alone, $c_j$, hardly moves until just before the switch (Section 7.2) must be related to this, but it has not been examined.
- The long runs with a seed are for $N = 8$ only, and the ways of putting in the seed are equal seeds on the 3 neighbours ($\varepsilon = 1/16, 1/32, 1/64$), different seeds, and seeds with the sign reversed. The runs with a seed in a single cell go up to 100 steps. A peak appeared only for the seeds with $\varepsilon > 0$ (Section 6.2).

---

## 9. Limits and conditions for refutation

### 9.1 What this paper does not say

- That the equality of the weights of the 64 pairs and of the 262,144 pairs, and the linear sum standing at 1 point, are specific to array 1. This holds for any sign array with equal numbers of positive and negative cells. That the harmonics of even order are quantities independent of the odd orders. The even orders are the same pairs read again after a rotation by 45° (Section 3.6).
- That every level has the same harmonic structure. What this paper says goes only as far as that a structure with a hierarchy reduces to 2×2×2 (Section 4).
- How the spacing of the lattice, the central phase, and the excitation move when a seed is put in (Section 8.2). About translation, this paper says nothing.
- That the development that needs a seed and the gauge of the space without a seed are compatible (Section 8.1).
- A method of reading the phase $t$ of the direction of development from the state. Eq. (14) is not a claim.
- A computation that tells, from the state, that the equally spaced lattice is $S^3$ and not the product of 3 circles (Section 5.4; the comparison of the cross term goes only as far as the material of Section 8.3).
- Section 3.3 of [U] writes that the position of a standing wave on $S^3$ is determined by 2 phases and 1 mixing angle, and that the 3 cannot be made pure phases at the same time. How the 3 sets of phases of this paper correspond to this has not been examined.
- The 7 stable period-2 arrays other than array 1, and long runs with a seed for cases other than $N = 8$.
- Numerical correspondence with physical quantities (length, time, mass).
- That the 3 indices are on an equal footing. The second index can be told apart (Section 5.2).
- That the beat appears for any seed. What was checked is only the seeds with $\varepsilon > 0$ on the 3 neighbours, and it does not appear for seeds of the reversed sign (Section 6.2).
- That the beat repeats many times. What was measured is one peak, and with equal seeds the run diverges at $2T$ and moves to the state of rank 1 (Sections 6.2, 7.3). What this paper calls a half wavelength is this one peak.

### 9.2 Conditions for refutation

- **Claim 1**: it fails if a computation shows that the weights of the phases of the pairs of array 1 differ from Eq. (9), or that the linear sum of the 64 pairs is nonzero at a point other than the 1 point. Since it is a computation in integers, it can be reproduced with the programs.
- **Claim 2**: it fails if there is an $N = 2^k$ for which the relation of the direct product of Eq. (12) does not hold.
- **Claim 3**: if, in the packed state without a seed, a quantity that tells the blocks apart (a quantity that changes under an exchange of the block numbers) can be read out from the values of the state, the ground "equally spaced because they cannot be told apart" fails. If it is shown, for the two halves inside a block, that the maps A and B (Section 5.1) change the state or do not commute with $\mathrm{Tri}$, the ground of the last level also fails. If it is shown that, while the blocks remain unable to be told apart, a placement of the central phases with unequal spacing can be selected from the values of the state, the derivation of Section 5.2 also fails. Also, if it is shown that, in the reading that sweeps an area (the cross term), the relation of the product of 3 circles and not of the sphere holds exactly, the reading as $S^3$ fails.
- **Claim 4**: if a long period other than period 2 appears in a run without a seed, "for this periodicity to be read, a seed is needed" fails. If, in a long run of $N = 64$ with a seed, $T \varepsilon$ departs from $61{,}699$, the proportionality to $N^3$ fails.

### 9.3 Limits of the way of confirming

- The runs have a 512-bit mantissa. The floor of the distance from rank 1 (of the order of $10^{-154}$) is due to this precision.
- The long runs are saved every 20 steps (2 steps each time), so the steps of the peak, of 0, and of the switch are read in increments of 20 steps. The steps of passing through 0 (960.7 and the like) are values read by joining the saved steps with a line.
- The equation of the slow flow was solved numerically. The divergence is read as the point at which the largest component exceeds $10^6$.
- The map in 64 variables, the 63×63 matrix, and the $J$ and $Q(A)$ of the equation of the slow flow are not written out as formulas in the text. Their definitions are in the programs of Appendix A.2. The proportionality to $N^3$ is read from the numbers at 4 values of $m$, and is not derived from the formulas.

---

## 10. Cited literature and its relation to this paper

The cited literature was read in the body text, and the places cited were identified by section and equation numbers. Where something could not be read, that is stated. The author's own earlier papers are cited as the background of how the work developed and are not used as grounds for the claims of this paper. The relations that this paper uses as grounds (Eq. (1), the formula of the direct product, the sandwich identity) have been confirmed again by the programs of this paper.

### 10.1 The author's own papers from which definitions and tools are taken over

| Symbol | Place cited | Content used by this paper |
|---|---|---|
| [B] | Sections 1.2, 1.3, 3.2 | The stable period-2 arrays of 2×2×2, the formula of the direct product. The state of [B] (8 cells in every section) and the state of this paper (all cells) are different |
| [S] | Section 1.1 Eq. (1), Section 8.2, Appendix B | The definition of $\mathrm{Tri}$, the relation of the direct product, the engine v0_4 |
| [Hex] | Proposition 2.2(1) | The sandwich identity |
| [Err] | Abstract, Section 2 | The lineage of the run system. That the result of Section 3.1 of [R3] was audited as valid |

### 10.2 The author's own papers cited as motivation and background

| Symbol | Place cited | What the original says | What the original does not say (what this paper added) |
|---|---|---|---|
| [U] | Section 2.6 | When harmonics of equal amplitude are composed, a peak is localized at one point. When both odd and even orders are composed, it is exactly 0 on the opposite side | $\mathrm{Tri}$, 3-dimensional arrays, 2×2×2 |
| [U] | Section 2.10 | That a localized peak forms and that an origin is determined are the same event. The phase of the fundamental component is the virtual origin = gauge. If there is only one component, there are several positions and they cannot be told apart | The equally spaced lattice, the $N^3$ positions |
| [U] | Sections 3.3, 3.4 | On $S^3$ the position is 2 phases and 1 mixing angle. The width of the peak is about $\pi R/(N+1)$ | That the 3 directions are 3 phases on an equal footing |
| [U] | Section 3.5 | No time enters the formulas, and waveforms at different positions are separate states at rest. For it to look like a translation, a common parameter needs to come out from within the system | Where that parameter comes from |
| [U] | Section 5.1 | Against a scale equally spaced in phase, the geodesic length becomes unequally spaced | The change of the spacing when a seed is put in |
| [U] | Sections 7.5, 7.6 | The reading of reading from the beat with the phase of a background at rest. The spread of the gauge $s = \omega/k$ was tested and did not hold | The beat of the system of $\mathrm{Tri}$ |
| [O] | Section 2.3 Eq. (2.9), Section 3 | The sum of odd harmonics of constant amplitude has one main peak at the centre, and the width shrinks as $1/(N+1)$. A special case of the Dirichlet kernel | Even harmonics, a physical interpretation (it states explicitly that none is given) |
| [W] | §2.1, §4.1, §6.2, §7.3 | The parameters of a shape-invariant standing wave are the position phase, the wavelength of the base mode, the amplitude, and the highest order. The smallest sphere on which it stands stably is $S^3$ | Discrete arrays, the equally spaced lattice |
| [H1c] | Proposition 2.1, Theorem 5.1, Section 7.2 | A subjective space can be made for each choice of the axis of the centre of projection, and the structures are identical | Reading a phase difference as a distance |
| [H1] | Section 2.1 Eq. (2.1), Appendix C | The central projection. The induced metric of the Lorentzian version coincides with the metric of the Beltrami coordinates of de Sitter | $R^2 = R'^2 + t^2$ |
| [H1b] | Theorem 4.1, Theorem 5.2, Theorem 6.1 | The equivalence of the axes. $R$ cannot be measured as a length, and can be measured as a quantity with the dimension of area | – |
| [H6] | Section 0.1 item 4, Section 3 | The curvature correction first enters with the area | – |
| [H7] | Sections 5.1, 5.3, 5.4 | The minus sign appears when an imaginary-valued coordinate is squared without conjugation | Identifying that coordinate with $R$ or $t$ |
| [H10] | Abstract, Section 3, Section 7 | Placing things exactly on a finite cyclic group. The complete network of even and odd harmonics | – |
| [H11] | Section 4.1, Section 5 | What can be read at the stage of the central projection is the ratio | – |
| [H15] | Axiom system, Sections 1 and 2 | Anonymity, self-consistency | – |
| [R3] | Section 3.1 | In the system of $N = 64$, the outer indices were regarded as $\mathbb{Z}_2^3$, the Walsh–Hadamard transform was applied, and the energy distribution of 1 axis was divided | The reading as levels, the repetition of reading 2×2×2 as 1×1×1, the base wave, the central phase. The physical interpretation of its Section 4 is not cited |

The equation numbers of [O] are those of the published version v0.6. For the closed form of the sum of cosines of equal amplitude, [O] cites the chapter on Fourier series of Teiji Takagi's *Kaiseki Gairon* (*Kaiseki Gairon* itself was not opened this time).

Reference [8] of the published [H1] attaches arXiv:hep-th/0405137 to [G]. In the records of arXiv, [G] is hep-th/0311156. This paper uses the latter. The correction of [H1] will be made separately.

### 10.3 External literature

| Symbol | Place cited (range read) | Relation to this paper and difference from it |
|---|---|---|
| [E9] | The multiplication table of the octonions and the Fano plane | Section 1.2. The triangles of Figure 2 are not the lines of the Fano plane themselves |
| [G] | Section II Eqs. (1)(3)(7), Section III Eq. (16) (read in the HTML of ar5iv) | A hypersurface of 5-dimensional Minkowski space and the Beltrami coordinates; geodesics are straight lines. The term "central projection" is absent. The version for the sphere and $R^2 = R'^2 + t^2$ are not written |
| [Ka] | After Eq. (1), Eqs. (6)–(9) (the body text was read) | When a cell is represented by 1 two-valued variable, the computation is of the same type. It is placed as an assumption, the cell is large, and the repetition is not written. Eq. (12) of this paper is exact, and the object is also different |
| [Wa] | The original paper has not been read. The definition follows [EoM] | The system of functions of sum and difference of Section 2.4 |
| [Sy] | The original paper has not been read. The bibliographic data and the content follow [MW] and [EoM] | The matrix of Section 2.4. A sentence of the form "the $n$-fold direct product of a 2×2 matrix" is not on the pages read (it follows from the replacement of blocks and the property of the tensor product) |
| [X4], [X5] | The same places as in [B] Section 5.3 | The argument that locality appears without placing a background. They are models with a Hamiltonian in which the edges of a graph are the dynamical variables, different from the system of a map of this paper |
| [X8] | The same places as in [B] Section 5.3 | A construction that makes a distance from a quantity of relation (the mutual information). This paper reads phase differences |
| [Mac] | Lemma 2.8 | The same triangular contraction appears on symmetric tensors. It is not used for the claims of this paper |
| [KT] | Eqs. (1.3), (1.4) (read for Section 2.5 (d) of [Hex] v1.4) | The tetrahedral quartic interaction of the model of a real 3-index tensor whose 3 indices are distinguishable. On totally symmetric tensors it is equal to $\langle T, \mathrm{Tri}(T) \rangle$, and on tensors without symmetry it is a different invariant ([Hex] v1.4, Section 2.5 (d)). What [KT] studies is a field theory at large $N$, not the iteration of a map on a particular finite array. Array 1 of this paper is neither totally symmetric nor totally antisymmetric (added in v1.1) |

---

## References

**The author's own papers**

- [B] N. Kihara, "An Initial Value Usable as a Base Point in the Triangle-Loop Product of a 3D Cubic Array," v1.2 (2026-12-21). DOI 10.5281/zenodo.25462879 (Concept DOI 10.5281/zenodo.25323242)
- [S] N. Kihara, "Numerical Experiment of Adding a Seed to Every State at Every Step in the Triangle-Loop Product of a 3D Cubic Array," v1.2 (2026-12-21). DOI 10.5281/zenodo.25462875 (Concept DOI 10.5281/zenodo.25260553)
- [Hex] N. Kihara, "Symmetry Required by Attraction: Saddle-Type Singularities of the Triangle-Loop Tensor Map and the Necessary Junction of Lie Theory, the Golden Field and the Octonions," v1.4 (2026-12-21). DOI 10.5281/zenodo.25455733 (Concept DOI 10.5281/zenodo.24734461). Hexagon 2612.00191 (v4 is under review)
- [Err] N. Kihara, "Re-Verification of the 3D Cubic Triangle-Loop Product Without Per-Step Norm Normalization Using an Unlimited-Exponent Multiprecision Engine, and Erratum Audit of 33 Prior Papers," v1.0 (2026-12-06). DOI 10.5281/zenodo.24886184
- [U] N. Kihara, "Reading Out Time, Space, Mass, Charge, Translational Velocity and Spin from the Relations and Interference of Complex Waves without a Background Spacetime," v1.1 (2026-10-15). DOI 10.5281/zenodo.23386447
- [O] N. Kihara, "An Observation on the Isolated Peak Wave of a Constant-Amplitude Odd-Harmonic Sum on a Half-Wavelength Phase Interval and Its Localization," v0.6 (2026-06-30). DOI 10.5281/zenodo.21073985
- [W] N. Kihara, "Shape-Invariant Standing Waves on Closed Spheres: Stability per Dimension and the Geometric Necessity of 3+1 Spacetime" (2026-04-24). DOI 10.5281/zenodo.19731594
- [H1] N. Kihara, "Geometric Formulation of 4-Dimensional Space via Central Projection" (2026-04-05). DOI 10.5281/zenodo.19427780
- [H1b] N. Kihara, "Geometric Symmetries of Central Projection: Mathematical Foundations of the Multi-Axis Model" (2026-04-06). DOI 10.5281/zenodo.19434932
- [H1c] N. Kihara, "Relativity of Observation in Multiple Subjective Spaces: Geometric Consequences of the Symmetries of Central Projection" (2026-04-06). DOI 10.5281/zenodo.19435162
- [H6] N. Kihara, "Linear Simplexification by Square-Quantity Readout and a Dimension-wise Organization of Curvature-Correction Candidates" (2026-06-21). DOI 10.5281/zenodo.20785540
- [H7] N. Kihara, "On the Connection Between the Conjugate Complex Norm and Square-Quantity Readout," v0.5. DOI 10.5281/zenodo.21127200
- [H10] N. Kihara, "A Finite Complete-Relation Closed System with Time Evolution as Vertices: Exact Minimal Closure at $N=1, K=4$ under $U^K=I$ and Complete-Network Analysis of Even and Odd Harmonics," v1.2 (2026-09-15). DOI 10.5281/zenodo.22763330
- [H11] N. Kihara, "A Map from a Set of Complex Numbers to Spacetime (1+3): Readout by Quaternions and Partial Projection," v1.1 (2026-10-18). DOI 10.5281/zenodo.23452319
- [H15] N. Kihara, "The Axiom System of the Kihara Theory" and "The Point Reached by the Kihara Theory" (2026-11-27, no DOI). In the repository at `関連研究/Chandrasekaran_Venkatesa/木原理論との比較/`
- [R3] N. Kihara, "SO(3) Spin Selection, G2/SU(3) Gauge Symmetries, Spatial Harmonic Localization, and Two-Particle Coexistence in the 3D Triangle-Loop Product (Third Rapid Communication)" (2026-11-28). DOI 10.5281/zenodo.24619357

**External literature**

- [E9] J. C. Baez, "The Octonions", Bull. Amer. Math. Soc. 39(2), 145–205 (2002). DOI 10.1090/S0273-0979-01-00934-X
- [G] H.-Y. Guo, C.-G. Huang, Z. Xu, B. Zhou, "On Beltrami Model of de Sitter Spacetime", Mod. Phys. Lett. A 19, 1701–1710 (2004). DOI 10.1142/S0217732304014033, arXiv:hep-th/0311156
- [Ka] L. P. Kadanoff, "Scaling laws for Ising models near $T_c$", Physics Physique Fizika 2(6), 263–272 (1966). DOI 10.1103/PhysicsPhysiqueFizika.2.263
- [Wa] J. L. Walsh, "A Closed Set of Normal Orthogonal Functions", Amer. J. Math. 45, 5–24 (1923). DOI 10.2307/2387224 (text not read)
- [Sy] J. J. Sylvester, "Thoughts on Orthogonal Matrices, Simultaneous Sign-Successions, and Tessellated Pavements in Two or More Colours, …", Phil. Mag. 34, 461–475 (1867) (text not read; the bibliographic data follow [MW])
- [EoM] Encyclopedia of Mathematics, "Walsh system", "Hadamard matrix" (EMS Press, online edition)
- [MW] E. W. Weisstein, "Hadamard Matrix", MathWorld (online)
- [X4] T. Konopka, F. Markopoulou, L. Smolin, "Quantum Graphity", arXiv:hep-th/0611197
- [X5] T. Konopka, F. Markopoulou, S. Severini, "Quantum graphity: A model of emergent locality", Phys. Rev. D 77, 104029 (2008). DOI 10.1103/PhysRevD.77.104029
- [X8] C. Cao, S. M. Carroll, S. Michalakis, "Space from Hilbert space: Recovering geometry from bulk entanglement", Phys. Rev. D 95, 024031 (2017). DOI 10.1103/PhysRevD.95.024031
- [Mac] MacGregor, "On the planes of Cartan's cubics and the missing seven", hexagon:2611.01171v3
- [KT] I. R. Klebanov, G. Tarnopolsky, "Uncolored random tensors, melon diagrams, and the Sachdev-Ye-Kitaev models", Phys. Rev. D 95, 046004 (2017). DOI 10.1103/PhysRevD.95.046004, arXiv:1611.08915

---

## Appendix A: List of all computations

This is the whole of the computations made on the packed state from December 18 to 20. "Used or not" shows whether the computation was used for the claims and the record of this paper. All the programs are in the folder of the repository, and the outputs are in the files of the same names in `results/`.

### A.1 Runs

| Run | Initial value | Result | Used or not |
|---|---|---|---|
| R1 | $N=8$ packed state, without a seed, 100 steps | Stays at period 2 | Section 1.3 |
| R2 | $N=64$ same, without a seed / one cell multiplied by $(1+\varepsilon)$, 100 steps | Without a seed, period 2. The displacement spreads to 7/8 in 2 steps | Section 6.3 (comparison with the reduced equations) |
| R3 | $N=8$, one cell multiplied by $(1+\varepsilon)$, 100 steps | The displacement is a back-and-forth of 2 steps and does not decay | Section 7.6 (viewer) |
| R4 | $N=8$, the 3 neighbours, 100 steps | The displacement by class | The first 100 steps of Section 6.2 |
| R5 | $N=8$, reference / equal seeds $1/16$ / different seeds, 40,000 steps | Sections 6.1 and 6.2 | Claim 4 |
| R6 | $N=8$, equal seeds $1/32$ and $1/64$, 40,000 steps | Section 6.2 | Claim 4 |
| R7 | $N=8$, seeds with the sign reversed, 40,000 steps | In the equation of the slow flow, equal seeds diverge at 1,928.1 steps without a beat and different seeds at 3,385.0 steps, following the forward path in the reverse direction. The maximum displacement at the even steps of the runs moves from 0.0078 at step 1,000 to 1.0001 at step 2,000 for equal seeds, and from 0.0063 at step 2,000 to 1.0005 at step 5,000 for different seeds, and after that does not move up to 40,000 steps | Section 6.2 (the sign of the seed) |
| R8 | $N=8$, amplitudes $1/2$ and $1/16$, reference / equal seeds / different seeds, 40,000 steps | The ratios do not depend on the amplitude | Sections 1.4, 3.5, 5.1 and 7 |
| R9 | The same seed on the rank-1 state, 200 steps | Returns to rank 1 in 6 steps | Section 7.3 |

Run scripts (in `unified_engine_v2/bigexp_v0_4_sparse_seed_every_step/`):

- R1: `run_n8_all_64_positions_of_the_8x8x8_filled_with_the_stable_2x2x2_array_to_100_steps_20261218.py`
- R2: `run_n64_all_32768_positions_of_the_64x64x64_filled_with_the_stable_2x2x2_array_reference_and_cell_000_times_1_plus_eps_to_100_steps_20261218.py`
- R3: `run_n8_all_64_positions_filled_with_the_stable_2x2x2_array_and_the_cell_000_times_1_plus_eps_to_100_steps_20261218.py`
- R4: `run_n8_all_64_positions_filled_with_the_stable_2x2x2_array_and_the_three_neighbours_of_cell_000_times_1_plus_eps_different_or_equal_along_i_j_k_to_100_steps_20261219.py`
- R5: `run_n8_all_64_positions_filled_with_the_stable_2x2x2_array_reference_and_three_neighbours_of_cell_000_times_1_plus_eps_different_or_equal_along_i_j_k_long_run_to_40000_steps_20261219.py`
- R6: `run_n8_all_64_positions_filled_with_the_stable_2x2x2_array_and_three_neighbours_of_cell_000_times_1_plus_eps_equal_eps_1over32_and_1over64_long_run_to_40000_steps_20261219.py`
- R7: `run_n8_all_64_positions_filled_with_the_stable_2x2x2_array_and_three_neighbours_of_cell_000_times_1_minus_eps_equal_1over16_and_different_1over16_1over32_1over64_long_run_to_40000_steps_20261219.py`
- R8: `run_n8_all_64_positions_filled_with_the_stable_2x2x2_array_every_cell_times_1over2_or_1over16_reference_and_three_neighbours_of_cell_000_times_1_plus_eps_different_or_equal_long_run_to_40000_steps_20261220.py`
- R9: `run_n8_rank_1_state_reached_after_the_switch_of_the_equal_seed_run_taken_at_tau_4000_as_initial_value_reference_and_the_same_three_neighbours_of_cell_000_times_17over16_again_to_200_steps_20261220.py`

In the same period, runs were also made for the base-point state of [B] ($N = 64$) and for the arrangement in which the array is placed on 32 pairs of indices (December 18 and 19). They are not the object of this paper and are not used. The record is in `分析記録_基点の状態と全位置に詰めた状態に変更を1回入れる実験_安定な配列の探索_20261218.md`.

### A.2 Exact computations and analyses

| Program | Content | Used or not |
|---|---|---|
| `analysis_tri_on_2x2x2_expansion_of_the_sum_of_products_for_element_1_1_1_term_by_term_and_its_value_on_the_stable_array_20261220.py` | The 8 terms of the element (1,1,1), period 2 | Section 1.2 |
| `analysis_tri_on_2x2x2_all_28_pairs_of_cells_read_as_complex_numbers_phase_in_units_of_45_degrees_and_the_multiplier_of_the_phase_under_one_application_of_tri_on_the_period_2_array_20261220.py` | The phases and multipliers of the pairs | Claim 1 |
| `analysis_tri_on_2x2x2_all_64_ordered_pairs_of_cells_including_each_cell_with_itself_weights_of_the_8_harmonics_0_to_7_values_of_the_linear_sum_on_the_8_lattice_points_and_the_factor_1_plus_exp_ix_20261220.py` | The weights of the 8 harmonics, the linear sum | Claim 1 |
| `analysis_n8_packed_8x8x8_no_seed_kronecker_identity_of_tri_weights_of_the_8_harmonics_from_all_262144_ordered_pairs_of_cells_and_wavenumbers_present_along_the_indices_with_the_whole_array_as_one_period_20261220.py` | The formula of the direct product, the 262,144 pairs (its sections 1 and 2), the wavenumbers along the indices (its section 3) | Its sections 1 and 2: Claims 1 and 2. Its section 3 (Fourier transform) is not used for the results |
| `analysis_tri_on_2x2x2_cross_term_of_two_index_directions_phase_of_pairs_differing_in_one_index_and_in_two_indices_compared_with_cos_gamma_equals_cos_alpha_cos_beta_and_with_the_flat_sum_of_squares_20261220.py` | The composition of the multipliers, the comparison with the relation of the sphere | Section 8.3 (material) |
| `analysis_packed_state_with_seeds_on_pair_0_reduced_to_64_variables_with_weights_1_1_m_m_check_against_the_n8_runs_and_linear_part_of_the_two_step_map_20261219.py` | The reduction to 64 variables, the comparison with the runs, the first-order part of the map of 2 steps | Claim 4 |
| `analysis_packed_state_with_seeds_on_pair_0_slow_flow_from_the_quadratic_term_of_the_two_step_map_on_the_19_unchanged_directions_predicted_beat_period_and_blow_up_for_m_3_31_255_20261219.py` | The slow flow, the period and the divergence | Claim 4 |
| `analysis_n64_base_point_state_and_n64_packed_state_with_seeds_on_pair_0_same_64_variable_reduction_with_m_7_and_m_31_check_against_the_saved_runs_and_predicted_blow_up_step_20261219.py` | The same reduction for $m = 7$ and $31$ and the comparison with the runs | Section 6.3 |
| `analysis_packed_state_slow_flow_against_the_three_equal_seed_runs_extrapolated_to_eps_zero_at_equal_eps_times_tau_is_the_flow_the_limit_and_is_the_rest_the_next_order_20261219.py` | The extrapolation to $\varepsilon \to 0$ | Section 6.3 |
| `analysis_packed_state_slow_flow_with_the_sign_of_the_seeds_reversed_same_path_backwards_blow_up_and_turning_points_for_m_3_20261219.py` | The reversal of the sign of the seeds | Section 6.2 (the sign of the seed) |
| `analysis_n8_packed_8x8x8_amplitude_1over2_runs_upper_level_8_sums_split_by_sum_and_difference_along_the_three_indices_into_7_components_which_stay_which_turn_and_which_grow_over_the_saved_steps_20261220.py` | The 7 components | Section 7.2 |
| `check_array_1_and_packed_n8_state_slice_sums_along_each_index_and_symmetries_exchanging_the_two_halves_along_each_index_and_their_covariance_under_tri_exact_integers_20261221.py` | Sums of the slices along each index of array 1 and of the packed state, the maps A and B that exchange the two halves, and their commuting with $\mathrm{Tri}$ (added in v1.1) | Sections 5.1, 5.2 |
| `analysis_n8_packed_8x8x8_three_neighbours_of_cell_000_times_g_every_cell_as_exact_polynomial_in_the_seed_factor_g_powers_present_even_and_odd_parts_and_profile_on_the_circle_g_exp_i_theta_20261220.py` | Every cell written as an exact polynomial in the seed factor $g$ ($\tau = 1 \sim 5$) | Not used. It was an attempt to read the exponent of the seed factor as a phase, a reading different from the reading of this paper (the phases of the pairs) |
| `analysis_n8_packed_8x8x8_three_neighbours_times_g_exponent_read_as_phase_turns_of_every_cell_per_turn_of_the_seed_exponent_local_harmonic_number_and_sum_over_the_512_cells_20261220.py` | Reading the exponents of the polynomials above as phases | Not used (same as above) |

### A.3 Readouts

| Program | Content | Used or not |
|---|---|---|
| `readout_n8_all_64_positions_filled_with_the_stable_2x2x2_array_signs_magnitudes_and_multiplier_per_step_20261218.py` | The signs, magnitudes and multiplier per step of R1 | Section 1.3 |
| `readout_n8_packed_8x8x8_cell_000_times_1_plus_eps_displacement_of_every_cell_from_the_reference_run_at_every_step_and_frames_for_the_viewer_20261218.py` | The displacement of R3 (all steps) and the data for the viewer | Section 7.6 |
| `readout_n64_packed_64x64x64_cell_000_times_1_plus_eps_displacement_of_every_cell_from_the_reference_run_step_by_step_while_the_runs_proceed_20261218.py` | The displacement of R2 | Section 6.3 |
| `readout_n8_packed_8x8x8_three_neighbours_of_cell_000_times_1_plus_eps_different_or_equal_along_i_j_k_displacement_from_the_reference_run_by_class_20261219.py` | The displacement by class (100 steps) | Section 6.2 |
| `readout_n8_packed_8x8x8_three_neighbours_times_1_plus_eps_displacement_split_into_static_part_common_swing_and_part_moving_one_position_per_step_along_i_j_k_with_the_growth_of_the_ruler_cell_per_step_20261219.py`, `readout_n8_packed_8x8x8_three_neighbours_times_1_plus_eps_time_series_of_the_displacement_of_single_cells_sign_and_value_at_every_step_which_values_of_the_other_index_share_a_value_20261219.py` | The displacement divided into the part that does not move, the common swing, and the part that shifts along the indices | Not used. It was a reading by name tags, "the index advances by one per step," and is not the reading of this paper |
| `readout_n8_packed_8x8x8_long_run_to_40000_three_neighbours_times_1_plus_eps_displacement_at_even_and_next_step_every_20_steps_static_swing_moving_parts_along_i_j_k_and_their_turning_points_20261219.py` | The displacement of the long runs, the steps at which it turns | Claim 4 |
| `readout_n8_packed_8x8x8_long_runs_equal_seeds_1over16_1over32_1over64_compared_at_equal_eps_times_tau_power_of_eps_of_every_component_and_what_remains_after_removing_it_20261219.py` | The powers of $\varepsilon$ | Claim 4 |
| `readout_n8_packed_8x8x8_every_cell_times_1over2_or_1over16_long_runs_to_40000_displacement_against_the_runs_with_amplitude_1_and_log2_magnitude_of_the_ruler_cell_20261220.py` | The runs with the amplitude changed | Section 1.4 |
| `readout_n8_packed_8x8x8_amplitude_1over2_runs_two_levels_upper_2x2x2_of_the_8_sums_over_64_cells_of_equal_parity_and_lower_level_inside_each_64_pair_phases_and_deviation_at_every_saved_step_20261220.py` | The readout at two levels | Sections 7.1 and 3.5 |
| `readout_n8_packed_8x8x8_amplitude_1over2_seeded_runs_state_after_the_switch_distinct_values_of_the_cells_dependence_on_the_indices_rank_of_the_i_k_table_and_change_from_one_step_to_the_next_20261220.py` | The state after the switch | Section 7.3 |
| `readout_n8_rank_1_state_after_the_switch_as_initial_value_reference_and_same_seed_again_rank_1_residual_change_per_step_and_the_three_factors_at_every_step_to_200_20261220.py` | The return to rank 1 | Section 7.3 |
| `readout_n8_packed_8x8x8_amplitude_1over2_runs_how_many_of_the_64_blocks_of_2x2x2_cells_can_be_told_apart_from_their_own_8_values_and_which_blocks_coincide_20261220.py` | The kinds of blocks | Sections 5.1 and 7.4 |
| `readout_n8_packed_8x8x8_amplitude_1over2_runs_deviation_from_the_reference_read_by_sum_and_difference_at_each_of_the_3_levels_along_each_index_and_compared_with_the_fourier_wavenumbers_at_every_saved_step_20261220.py` | The sum and difference at each level, the comparison with the Fourier transform | Section 7.5 |
| `readout_n8_packed_8x8x8_amplitude_1over2_runs_to_40000_wavenumbers_along_the_indices_of_the_deviation_from_the_reference_run_and_phases_of_all_262144_pairs_of_cells_sum_on_the_8_lattice_points_at_every_saved_step_20261220.py` | The wavenumbers of the Fourier transform, and the phases of all the pairs | The part on the wavenumbers is not used (the circumstances are in Section 7.5). The part on the phases of the pairs: Section 3.5 |
| `readout_n8_packed_8x8x8_amplitude_1over2_runs_central_phase_of_the_base_wave_from_phase_differences_of_neighbouring_harmonics_along_each_index_order_present_and_its_motion_over_the_saved_steps_20261220.py` | The central phase with wavenumber 1 of the Fourier transform read as the "base wave" | Not used. It was a mistaken reading that brought the base wave in from the side of the indices (Section 7.5) |
| `readout_n64_…_20261219.py` (5 programs) | The base-point state of [B], and the cycling through the 32 pairs | Outside the object of this paper |

### A.4 Figures

The programs that draw Figures 1 to 19 of the text are the `figure_….py` of the same names as the figures in `results/` (for Figure 14, `analysis_….py`). The common parts are in `paper_figures_harmonics_and_central_phase_common_style_and_saving_20261220.py`. Each figure has a portrait version (`_portrait_for_phone.png`), a vector version (`.svg`), and a record of the inputs and the execution (`.txt`).

Figures not used in the text: `figure_n8_packed_8x8x8_no_seed_one_localization_from_all_262144_pairs_of_cells_and_wavenumbers_along_the_indices_with_the_whole_array_as_one_period_without_seed_and_with_one_cell_times_17over16_20261220.py` (it includes the part on the wavenumbers of the Fourier transform), `figure_n8_packed_8x8x8_three_neighbours_times_g_…` (2 figures; the polynomials in the seed factor).

---

## Appendix B: Steps for reproduction

1. Obtain the repository and move to the folder `次元の生成構造/四元数と八元数の倍音・中心位相・波の広がり_20261204/`.
2. For the exact computations (Sections 3, 4 and 8.3), run the `analysis_tri_on_2x2x2_….py` programs of Appendix A.2 and `analysis_n8_packed_8x8x8_no_seed_kronecker_identity_of_tri_weights_of_the_8_harmonics_from_all_262144_ordered_pairs_of_cells_and_wavenumbers_present_along_the_indices_with_the_whole_array_as_one_period_20261220.py` as they are with Python 3. No run is needed. Only integers and fractions are used.
3. For the runs (R1 to R9), build the engine in `unified_engine_v2/bigexp_v0_4_sparse_seed_every_step/` (the steps are in Appendix B of [S]) and run the run scripts of Appendix A.1 (R1 to R9), which are in the same folder. The state files are large and are not in the repository. The records of the runs (settings and standard output) are in `runs/`.
4. For the readouts and analyses, run the programs of Appendices A.2 and A.3 after the runs. The outputs are written to `results/` under the same names.
5. For the figures, run the `figure_….py` programs. The input files and their hash values are written in the `.txt` of each figure.

No random numbers are used in any program.

---

## Appendix C: Symbols and terms

| Symbol or term | Meaning |
|---|---|
| $\mathrm{Tri}$ | The triangle-loop product (Eq. (1)) |
| $\tau$ | The number of iterations (steps). It is not time |
| Cell | One component of the array |
| Array 1 | The 2×2×2 sign array $(+1, +1, +1, -1, -1, -1, +1, -1)$ (Eq. (2)) |
| F, U | The 4 cells whose sign changes under one application of $\mathrm{Tri}$, and the 4 cells whose sign does not change |
| Packed state | The state in which array 1 is laid over every cell (Eq. (3)) |
| Block | One 2×2×2 within the packed state (64 of them for $N = 8$) |
| $P$ | $N/2$ |
| Seed | A change that multiplies 3 cells of the initial value by $(1 + \varepsilon)$, once only. Different from the seed at every step of [S] |
| Equal seeds, different seeds | $\varepsilon_i = \varepsilon_j = \varepsilon_k$; $(1/16, 1/32, 1/64)$ |
| $u_c$ | The displacement from the reference run (Eq. (6)) |
| Order $m$, $n$ | The phase of a pair divided by 45°. Odd in the direct reading, even in the dual reading |
| Multiplier $h$, $s$ | $h$ is the number by which the odd order $m$ is multiplied under one application of $\mathrm{Tri}$ ($m_1 \equiv h\, m_0$). $s = h - 1$ is the number in the dual reading, and the even order $n = m - 1$ changes as $n_1 \equiv h\, n_0 + s \pmod 8$. $s$ is not a number by which $n$ is multiplied (Sections 2.2 and 8.3) |
| Maps A, B | The maps that exchange the two halves, leave the state unchanged, and commute with $\mathrm{Tri}$ (Section 5.1) |
| $s$ (Sections 2.4 and 7.5) | The number $s_0 + 2 s_1 + 4 s_2$ that says whether the sum or the difference is taken at each level. Different from the $s$ of the multiplier |
| $\xi$ | The position on the slow flow, $\varepsilon \tau / 2$ (Section 6.3) |
| Base wave | In the reading in which the factor of array 1 remains at the end, the wave obtained when the whole is read as one 2×2×2 (Section 4.2) |
| Central phase | The phase of the position of the peak of a standing wave. Eq. (13) |
| Gauge | A scale. Measuring by phase differences with the phase of the fundamental wave as a provisional origin |
| Level | One application of the operation of reading 2×2×2 as 1×1×1. 3 levels for $N = 8$ |
| Upper level, lower level | The relations among the 8 groups divided by the parity of the indices, and the differences within a group (Section 7.1) |
| Levels 0, 1, 2 (Section 2.4) | The sum and difference for each of the binary digits $b_0, b_1, b_2$ of an index. Level 0 corresponds to the parity of the index. The upper level of Section 7.1 is what is obtained by taking the sum at levels 1 and 2 and the sum or the difference at level 0 |
| $T$ | The number of steps of one peak of the beat (from 0 to 0). A half wavelength |
| $m$ (Section 6.3) | The weight $N/2 - 1$ of the reduced equations. Different from the order $m$ of Section 3 |
| Switch | The displacement diverging and the state moving to the form of rank 1 |

---

## Appendix D: Changes in v1.1

v1.0 (2026-12-20, Zenodo 10.5281/zenodo.25454508) was uploaded to XSci and received three AI reviews (Reviewer3, AI Review by XSci, xPeerd). The points raised were checked against the text, the saved results, and computations in integers. No runs were added. Claims 1 to 4 and the numbers are unchanged.

**Points that were corrected**

| Point raised | Result of the check | Where corrected |
|---|---|---|
| Even in the state without a seed, the second index can be told apart from the first and third indices (Reviewer3, 4) | As pointed out. The 2 slices cut by the second index have sum 0, and the 2 slices cut by the first or third index have sums $\pm 2$. The multipliers of the pairs that differ in one index also differ. "Which direction is called the first axis is not in the state" of v1.0 was an error. That the origin is not in the state, and the derivation of equal spacing for one index at a time, are unchanged | "Motivation", Abstract, Sections 5.2, 8.4, 9.1 |
| What Section 5.1 shows goes only as far as the blocks, and the last split needed for the $N$ of Eq. (13) (the two halves inside a block) is not shown. The two halves can be told apart from their values (Reviewer3, 11) | The first half is as pointed out: v1.0 had not checked the last level. The second half does not hold. The two halves are not the same when their values are listed, but for each of the 3 indices there is a map (A, B) that exchanges them, leaves the state unchanged, and commutes with $\mathrm{Tri}$ | Abstract, Sections 5.1, 5.2, 9.2, Appendices A.2 and C |
| Claim 4 has no condition $\varepsilon > 0$. Seeds of the reversed sign (R7) diverge without making a peak. The seed in a single cell goes up to 100 steps (Reviewer3, 6) | As pointed out. v1.0 wrote this only in Appendix A.1 and Section 8.4 | Abstract, Claim 4, Sections 6.2, 8.4, 9.1, Appendix A |
| "The way of dividing within a group" of Section 7.5, and the wording that lists $s = 2, 4, 6$ together, do not fit the 4 groups of the table (Reviewer3, 1) | The numbers are correct. The wording that listed in one sentence the $s$ belonging to 2 groups was hard to read | Section 7.5 |
| The diagonal cell (1,1,1) of Section 1.2 is confusing with the number (1,1,1) of Figure 2 (Reviewer3, 2) | The text starts at 0 and is correct. In the numbers of the figure it is (2,2,2) | Section 1.2 |
| With one central projection, $x = R \tan\varphi$, equal $\Delta\varphi$ do not become equal lengths, and it does not close (Reviewer3, 3) | For the figure of one projection, that is so. The $R\,\Delta\varphi$ of this paper is the graduation at the feet when the inhabitant takes the point where they are as the axis. v1.0 did not write this | Section 5.4 |
| The even orders are not multiplied by $s = h - 1$ under $\mathrm{Tri}$ (Reviewer3, 13) | As pointed out. $n_1 \equiv h\, n_0 + s \pmod 8$. "The number by which the order is multiplied" of Appendix C is correct only for $h$ | Section 2.2, Appendix C |
| The equations in 64 variables, the matrix, $J$ and $Q(A)$ are not in the text. $N^3$ is from numbers at 4 points (Reviewer3, 8; XSci) | That is so. The definitions are in the programs | Stated as a limitation in Section 9.3 |
| "150 digits" of the Abstract is about the equations in 64 variables, not about the slow flow (XSci) | The sentence of the Abstract says so, but the difference between the slow flow and the runs ($10^{-3}$) was not in the Abstract | Abstract |
| The tetrahedral tensor models are not cited (XSci) | Klebanov–Tarnopolsky, whose original paper was read for [Hex] v1.4, was cited with its relation written. Boulatov, Carrozza–Tanasa, and the literature on the tensor power method (Anandkumar et al.) are not cited, because their original papers have not been read | Section 10.3, reference [KT] |

**Points that were not corrected**

- The beat is a single motion, after which the run diverges and falls to rank 1, so it is not periodic (Reviewer3, 10; XSci). There is no dispute about the measured facts. That it is one peak, and that the run diverges at $2T$, are written in the Abstract, Claim 4 and Section 6.2 of v1.0. Reading this as a half wavelength in the direction of development is the author's reading, and it is kept as a hypothesis. That repetition is not claimed was added to Section 9.1.
- The 8 harmonics and their weights do not depend on $N$ (Reviewer3, 5). This is as Sections 3.5 and 3.6 write. "The harmonic structure is determined by the resolution $N$" of Claim 2 means that the number of levels that can be descended is determined by $N$ (Section 4.2), not that the weights change with $N$.
- That the linear sum stands at 1 point follows from the equal numbers of positive and negative cells and from the construction of the sum of cosines (Reviewer3, 7 and 9; XSci). This is as Sections 3.6 and 9.1 write. What this paper states as a property of the state is that this structure is kept under the repetition of $\mathrm{Tri}$, and that $\mathrm{Tri}$ multiplies the phases by odd numbers.
- In the reading that gathers adjacent cells first, the first block is array 1, and the cells inside it can be told apart (Reviewer3, 12). What Section 4.1 reads as 1×1×1 is reading blocks that cannot be told apart from each other as the same thing; it is not discarding the contents of a block. The definition of the base wave (Section 4.2) uses the reading in which array 1 remains last.
- The lattice read out is a restatement of the lattice of indices of Eq. (3); the physical reading is not derived from the computations; it is not known whether Claim 3 and Claim 4 are compatible; the reading as $S^3$ is not decided (XSci, xPeerd). Claim 3 and Section 5.4 state that they are hypotheses that need verification. What was put in and what was read out are written separately in Section 5.3. The compatibility is task (i) for the next paper.
- The state files are not in the repository; the long runs with a seed are for $N = 8$ only; array 1 only; 3 values of $\varepsilon$; many citations of the author's own papers (XSci, xPeerd). These are limitations written in Section 9 and Appendix B, and no runs were added.

---

## Appendix E: Changes in v1.2

v1.1 (2026-12-21, Zenodo 10.5281/zenodo.25464092) was uploaded to XSci and received three AI reviews (Reviewer3, AI Review by XSci, xPeerd). The points raised were checked against the text, the figures, and the plotting program. No run and no computation was added. Claims 1 to 4 and the numbers have not changed.

**Points corrected**

| Point raised | Result of the check | Place corrected |
|---|---|---|
| The note "$s = 1, 2, 1+2$" in the right panel of Figure 16 is $s = 2, 4, 6$ by the definition of $s$ in Section 2.4 (Reviewer3) | As pointed out. The note wrote the sets of levels where the difference is taken (the notation of the horizontal axis of the middle panel) as $s$. The text output of the plotting program had the same notation | The plotting program and Figure 16 (landscape and portrait), the text output. The lines and the numbers are the same |
| "The harmonic structure is determined by the resolution $N$" has no proviso in the text like that of Appendix D (the weights do not depend on $N$) (XSci) | As pointed out. v1.1 explained it only in Appendix D. The review of v1.0 had raised the same point, and the wording in the text was insufficient | Abstract, Claim 2 |
| Section 5.1 says "a map that reverses the value of one index alone changes the state", and Section 5.2 says the equal spacing is derived "for one index at a time" (XSci) | Both are correct, but the relation was not written. The map A exchanges the halves of the first and the third index at the same time. The equal spacings of the 3 indices are not shown independently of one another | Section 5.2 |
| That the relation of the sphere held in 0 of 24 cases (Section 8.3) is not in the abstract (XSci) | As pointed out. It is a result that bears on the reading as $S^3$, so it was written in "What is not claimed" of the abstract | Abstract |

**Points not corrected**

- The lattice of Claim 3 is a rereading of the lattice of indices put in by Eq. (3) (XSci). What was put in and what was read out are written separately in Section 5.3. Claim 3 is stated explicitly to be a hypothesis that needs verification. This is the same as in Appendix D of v1.1.
- The beat is a single transient, not a period (XSci). That it is one hump and that the run diverges at $2T$ are written in the abstract, Claim 4, Section 6.2, and Section 9.1.
- Claims 1 and 2 are restatements of the construction (XSci). What follows from the way of reading and what is specific to array 1 and $\mathrm{Tri}$ are written separately in Sections 3.6 and 9.1.
- The proportionality to $N^3$ should be provable symbolically from the reduced map (XSci). That is probably so, but this paper has not derived it. That it is read from the numerical values at 4 values of $m$ is written in Section 9.3. That the 64-variable map, the 63×63 matrix, $J$ and $Q(A)$ are not written as formulas in the text is also written in Section 9.3.
- Confirming $N^3$ with a long run with a seed at $N = 16$ (XSci). Not done. It is written in the limits of Section 9.1 and in the falsification condition of Section 9.2 (Claim 4).
- The literature on the decomposition of symmetric tensors and on tensor eigenvalues (De Lathauwer and others) is not cited (XSci). The original papers have not been read, so they are not cited.
- The scope, the reproducibility, and the many citations of the author's own papers (xPeerd). These are limits written in Section 9 and Appendix B, and they are not changed.

