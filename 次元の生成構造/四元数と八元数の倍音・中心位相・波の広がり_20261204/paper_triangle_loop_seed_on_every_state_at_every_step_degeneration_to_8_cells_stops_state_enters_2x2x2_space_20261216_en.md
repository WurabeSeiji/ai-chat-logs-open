# Numerical Experiment of Adding a Seed to Every State at Every Step in the Triangle-Loop Product of a 3D Cubic Array
## — In the 8×8×8 System the Degeneration to 8 Cells Stops and the Remaining State Enters a 2×2×2 Space: No-Seed Controls, 3 Precisions, and Comparison with 64×64×64 —

**Author**: Noriaki Kihara (WF System Co., Ltd.)
**ORCID**: 0009-0004-6753-4020
**Date**: December 21, 2026 (v1.3; v1.2 was December 21, 2026, v1.1 was December 17, 2026, v1.0 was December 16, 2026)
**Version DOI**: 10.5281/zenodo.25467178 (v1.3; v1.2 was 10.5281/zenodo.25462875, v1.1 was 10.5281/zenodo.25328245, v1.0 was 10.5281/zenodo.25260554)
**Concept DOI**: 10.5281/zenodo.25260553
**License**: CC BY 4.0
**Positioning**: This is a report paper on numerical experiments on the system of the triangle-loop product $\mathrm{Tri}(T)$. It follows the summary of corrections [Err], the paper that observed the addition of a single state [P1], and the paper that collected exact results at specific initial values [Hex]. The run system is the same system as in [Err] and [P1], with no normalization, an unlimited exponent, and multiprecision; this time, saving of all digits (v0_3) and the function of adding a seed to every state at every step (v0_4) were added.
**Repository (programs of the engine, runs, and readouts; run records; figures)**: `次元の生成構造/四元数と八元数の倍音・中心位相・波の広がり_20261204/` (inside `https://github.com/WurabeSeiji/ai-chat-logs-open`. The engines are `unified_engine_v2/bigexp_v0_3_sparse_fullsave/`, `unified_engine_v2/bigexp_v0_4_sparse_seed_every_step/`, and `unified_engine_v2/bigexp_v0_5_sparse_seed_every_step_on_chosen_cells/`, added in v1.1). The programs, outputs and figures are also in the zips attached to the Zenodo record (Concept DOI)
**Changes in v1.1**: v1.0 was published on XSci and received 3 AI reviews. We checked the points they raised, corrected the inconsistencies in the text, and added runs and readouts. "18 runs" in the abstract and Claim 3 was corrected to "16 runs" (2 runs enter the 2×2×2 space). The share outside the spaces was read again with all saved digits instead of double precision. The 2 computations that were written as not executed (runs that add the seed at every step only to the 448 cells that are 0 in the table, and the check of −ε at every step with v0_4) were carried out. The term missing from the formula of $c$ (Section 2.5) and the comparison of the rates (Section 9.1) were corrected. The numerical values of the results of the experiments do not change. The list is in Appendix F.
**Changes in v1.2**: The points raised by the 3 AI reviews of v1.1 on XSci were checked one by one against the text, the source data, and the readout programs, and the wrong wordings and inconsistencies in the text were corrected. The range that can be said not to depend on precision was corrected from "constant sign" to "+ε at every step" (−ε was not run at 256 and 1024 bits). The wording "the lower limit of the digits that can be read from the runs" was corrected, and the digits that GMP actually holds for the 256-bit and 1024-bit specifications (320 and 1088 bits) were measured and entered. "The others are smaller by 12 bits or more" in Section 4.5 was corrected to the value of the source data (56 cells are smaller by 10.9 bits). The seed size was stated in item 4 of the abstract, the fact that the other 8 alternating runs have become products was stated in item 7 of the abstract and in Claim 12, and "16 of the 18 runs" was stated in ground (2) of the hypothesis. The difference between the criteria of the steps in Table 8-1 and Table 8-2, and the premise of the formula in Section 4.6 (the inner product is 0), were added. For the literature on higher-order power methods, the relation was written in Section 10.4 and cited within the range that was read (Qi, Lim, Kolda–Mayo, Sasakura). No runs were added. The numerical values of the results of the experiments do not change. The list is in Appendix G.
**Changes in v1.3**: The points raised by the 3 AI reviews of v1.2 on XSci were checked one by one against the text and the source data, and errors of wording and disagreements were corrected. "Regardless of the sign, the seed size, and the precision" in item 7 of the abstract was replaced by the breakdown of the 21 runs that were made (−ε was not run at 256 and 1024 bits, and at 256 and 1024 bits only the states at $s = 40000$ were read). It is now written that the $c$ of +ε at every step, 1/40960000, has not reached a constant value and is still rising at all 3 precisions. It is now written that 8 of the 16 runs in "the distinction of the pair remains in 16 of the 18 runs" are runs that did not leave the 8-cell state. The "seed proportional to the table" and the "seed put only in the 64 cells of the table", which had been given as verifications of the hypothesis, were confirmed by integer computation not to be verifications because their result is decided by the formulas, and the condition of the verification was rewritten. "Does not normalize" and "the seed is a constant array that does not depend on the state" in Section 10.4 were corrected to agree with Eq. (2a). Disagreements in Table 4-6, Table 8-2, Section 2.7, Section 3, item 12 of the panel of claims, and Fact 1 of Section 4.6 were corrected. No run was added. The numerical results of the experiments do not change. The list is in Appendix H.

---

## Motivation

In the research so far, what could be read out from the repeated computation of the triangle loop using octonions was the motion of the phase. The trajectory of a particle moving from place to place (translation) could not be read out. Also, whether the motion of the phase is a rotation within a single plane (S¹) or a motion on a wider 3-dimensional sphere (S³) could not be decided at the coarseness of 64×64×64.

This time the system was extended to 512×512×512 and experiments were made. However, under the same seed conditions as for 64×64×64, a similar state could not be reproduced. When the way of putting the seed was changed, a close state could be reproduced, but it was found that, when developed for a long time, a second phase transition occurs and the state finally degenerates to a clump of 8 real numbers.

It was unknown whether this always occurs, whether it depends on the specific initial value, or whether it depends on the way the seed is put in. Therefore two things were tried. One is an experiment that replaces the initial value, the octonion multiplication table, by the structure tensor of J₃(K) (K is the real numbers, complex numbers, quaternions, or octonions), which includes the exceptional Jordan algebra. This collapsed to a single direction in 3–30 steps when a seed was put in, and in 150–500 steps by rounding alone even when no seed was put in, and was far shorter-lived than the octonion multiplication table. The other is an experiment that keeps the octonion multiplication table and changes the way of putting the seed (putting it at one place, putting it in each block, putting it thinly on all cells). The seed put at one place and the seed put in each block both degenerated to the clump of 8. In the 8×8×8 run in which the seed was put thinly on all cells only once, 169–512 cells remained at 5,000 steps.

At this point the question was changed. This system aims to read out spacetime, particles, and interaction (observation) from the relations between states alone, without assuming a background spacetime. However, it is not even known what the correct readout is. It is not known what the correct initial value is either. The only thing assumed is the operation of the triangle loop, an extremely simple operation that assumes neither unitarity nor even normalization by the norm. That is, there is no answer to check against.

As a result, the question was changed to searching for a system in which, when developed for a long time from an initial state with high symmetry, structure remains without extreme degeneration.

Together with this, the assumption itself that the seed is put in only once at the beginning and the system is closed after that was doubted. Therefore a method was also tried in which the seed is not given to the origin called the initial value or to a specific state, but is given to every state at every step. Considered under the axiom of anonymity, this method also has the merit of having fewer assumptions, in that it does not select a specific stage or a specific state.

The results are as follows. In the 8×8×8 system, when the seed was added to every state at every step starting from the octonion multiplication table, the degeneration to the clump of 8 did not occur, and 64–512 cells remained large even after 40,000 steps. However, the content of the remaining state was 8 numbers of 2×2×2 that can be written with only the real unit and "the equal sum of the 7 imaginary units". With a seed of constant sign, it further becomes a product of three vectors (a single direction). The distinction between the imaginary units that the octonion multiplication table had has disappeared. The "complex and stable structure" that was sought was not obtained with this way of adding the same value to all cells. When the sign of the seed was switched at every step, the only run that kept moving back and forth without getting stuck in one state was the one run with a 512-bit mantissa.

From this result, one hypothesis is set up. It is the hypothesis that the remaining structure is determined by the form of the seed and the state of the starting point. A seed that adds the same value to all cells does not distinguish the 7 imaginary units. The system started from the octonion multiplication table ceased to distinguish the 7 imaginary units under that seed. On the other hand, of the 18 runs started from the state degenerated to the clump of 8, 16 kept, for 40,000 steps, the distinction of the pair of indices that that state had selected (in the remaining 2 runs the distinction almost disappeared). This is a hypothesis and needs verification. The verification is an experiment that adds, at every step, a seed of a form that distinguishes the imaginary units. It is not done in this paper.

This paper publishes, as a report paper on numerical experiments, the conditions and results of the numerical experiments that were made, including what was not obtained. The course of events that led to this motivation is written in the chapter "Research history".

**Design of the numerical computation**

This system repeats the cubic sum of products of the state, but since normalization of the norm is not performed, rapid growth and shrinkage of the values occur, and with ordinary double-precision floating point, overflow and underflow of the exponent occur within a small number of steps. For the mantissa as well, ordinary double-precision floating point lacks the necessary precision.

For this reason, the exponent is not approximated and is held as an integer that has all the necessary digits. The mantissa is held in 3 ways, 256 bits, 512 bits, and 1024 bits, and the same run is made in the 3 ways to compare whether the result depends on the number of digits.

---

## Nature of this paper

This paper is a report paper on numerical experiments. It is not a paper that gives an answer to the readout of spacetime or particles. It records the conditions and results of experiments that searched for a system that does not degenerate even when developed for a long time.

The claims are written in the following 4 kinds.

- **[Fact confirmed by runs]** A fact that can be read directly from the saved run records. The numbers are taken from the outputs of the readout programs (`.txt`, `.json`, `.tsv` in `results/`).
- **[Derived consequence]** A consequence that can be derived from the formulas.
- **[Unverified inference]** An inference that has not been confirmed by runs. It is stated as such.
- **[Not executed]** A computation that has not been done. These are listed in Section 11 as computations necessary for discrimination.

**Scope**: This paper is a paper at the stage of searching for a background. [P1] put an "added state" on the background and read how it remained, its spread, and its phase. This paper does not add a state. The experiments and figures corresponding to the "added state" of [P1] are left as tasks for the next paper (Section 12, Appendix C.2). What this paper takes over from [P1] and reproduces are the figures and quantities concerning the background itself.

Terms: The count of iterations $\tau$ is a step, not time. The indices $(i, j, k)$ of the array are not places. One component pointed to by the indices is called a "cell".

---

## Abstract

The triangle-loop product $\mathrm{Tri}(T)_{ijk} = \sum_{p,q,r} T_{ipq} T_{qjr} T_{rpk}$ is repeated without normalization. The initial values are the octonion multiplication table $O_8$ (8×8×8, 64 nonzero cells) and its direct products.

The $N = 8$ system in which the seed is put in at only one place at the beginning degenerates to 8 cells (2×2×2) in about 350 steps with a 512-bit mantissa (190 steps with 256 bits, 676 steps with 1024 bits), and does not move after that. The $N = 512$ system degenerates to the same 8 cells after two transitions. The system in which the initial value is replaced by the structure tensor of J₃(K) collapses to a single direction in an even smaller number of steps.

In this paper, a rule that keeps adding the seed to all cells at every step was introduced. In runs with $N = 8$, a 512-bit mantissa, and 40,000 steps, the following was obtained.

1. The 9 runs started from the octonion multiplication table (3 signs of the seed × 3 sizes) keep a structure of 64–512 cells after 40,000 steps. They do not degenerate to 8 cells.
2. The 3 controls with no seed, with the same engine, the same precision, and the same number of steps, cause nothing during 40,000 steps. The response of the runs with a seed is not a computational alias due to an insufficient number of digits of the mantissa.
3. A state that has once degenerated to 8 cells also spreads again to 152–512 cells when the seed is added at every step, when the seed size $\varepsilon$ is 1/10000 and 1/640000 and the sign is constant ($\varepsilon$ is in units of the saved value. Section 2.4).
4. When the sign of the seed is switched at every step, in the 512-bit run with $\varepsilon = 1/640000$, $c$ (the indicator of the change of magnitude per step) does not settle to a constant value and keeps moving back and forth within the range $-3.0$ to $-1.8$. At the same 512 bits, the run with $1/10000$ keeps going down during the 40,000 steps and has not reached a constant value, and the run with $1/40960000$ settles to a constant value.
5. The rule of rounding all cells to the same grid step (a rule that only lowers the resolution) causes nothing during 40,000 steps. What causes the move that begins to depart from the table is the value that enters the cells that are 0 in the table. The 9 runs in which the seed was added at every step only to the 448 cells that are 0 in the table make a first valley of the same depth at the same step as the 9 runs in which it was added to all 512 cells, and do not degenerate to 8 cells. The destination after that changes with whether the seed is added to the 64 cells of the table.
6. The same runs were also made with 256-bit and 1024-bit mantissas. The no-seed control is the same at the 3 precisions. Of the 6 runs with the seed at every step, for the 2 runs of +ε at every step ($\varepsilon = 1/10000$ and $1/40960000$) the number of remaining cells agrees at the 3 precisions, and so does the value of $c$ (only 256 bits of 1/40960000 differs, by 0.004). However, the $c$ of 1/40960000 has not reached a constant value. At all 3 precisions it rises by 0.0007 during the last 5,000 steps (about $1.5 \times 10^{-7}$ per step; Section 4.2, Table 9-1). In the 3 alternating runs, 512 cells remain at all 3 precisions, but the value of $c$ and whether it moves back and forth differ for each precision. The step at which the paths begin to separate for each precision is proportional to the number of bits (150–158 steps between 256 bits and 512 bits, 312–322 steps between 512 bits and 1024 bits). The difference between runs of different precisions grows by a factor of 3 per step (1.57–1.63 bits/step), both in the runs that put the seed once and in the runs with the seed at every step. With the seed at every step, that difference lies inside the 2×2×2 space.
7. The content of the remaining structure was read by the singular values of the 3 unfoldings of the saved states. The runs with the seed at every step started from the octonion multiplication table enter, in all 21 runs that were made (at 512 bits, 9 runs of 3 signs × 3 sizes; at 256 and 1024 bits, 6 runs each of +ε and alternating; −ε was not run at 256 and 1024 bits), the 2×2×2 space spanned, for each index, by only two things: "index 0 of the real unit" and "the direction obtained by adding indices 1–7 of the imaginary units with equal weights" (the 9 runs at 512 bits enter by step 60. Read with all saved digits, the share of the sum of squares outside the space is $10^{-298}$ or less from $s = 60$ to $s = 40000$ for the 9 runs at 512 bits, $10^{-144}$ or less for the states at $s = 40000$ at 256 bits, and $10^{-606}$ or less for the states at $s = 40000$ at 1024 bits, which is at the end of the digits of the mantissa. At 256 and 1024 bits only the states at $s = 40000$ were read, and the step of entering was not read). There are 512 large cells because these 8 numbers are being seen in the basis of 512 cells. The 7 imaginary units have become indistinguishable, and the structure of the octonion multiplication table does not remain. Inside that space, the runs of constant sign become a product of three vectors (a single direction). Only the 512-bit alternating run with $\varepsilon = 1/640000$ keeps two components (shares 0.705 and 0.295) at 40,000 steps. Of the 9 alternating runs (3 precisions × 3 sizes), the other 8 have become a product of three vectors at step 40,000 (the share of the second singular value is $1.3 \times 10^{-9}$ or less at the maximum over the 3 unfoldings).
8. All 18 runs started from the state degenerated to 8 cells stay for 40,000 steps inside the 3×3×3 space spanned by the pair of indices (2 indices) that the 8-cell state had selected and the equal sum of the remaining 6 indices (read with all saved digits, the share outside the space is exactly 0). Of these, 16 runs do not enter the above 2×2×2 space (share outside 0.77–1.00), and the distinction of the pair that the state of the starting point had remains. The 2 runs with ±ε, 1/10000 from the 8 cells of seed 2 approach the 2×2×2 space (share outside $7 \times 10^{-7}$), and the distinction of the pair almost disappears.
9. The $c$ of a state that has become a product of three vectors $p_i q_j r_k$ is determined only by the angle $\theta$ between $p$ and $r$ ($c = 4 \log_2 |\cos\theta|$). The value computed with the vectors read from the saved states agrees with the $c$ of the run within $6.4 \times 10^{-5}$ for the 20 runs of constant sign that became a product. The destination of the runs that started from the table and in which $c$ settled to 0 is a state in which $p$ and $r$ are orthogonal to the seed direction (the vector whose components are all equal). In this state, even when the seed is added, only a uniform component of the cube of $\varepsilon$ is added to the output of $\mathrm{Tri}$, and the direction of the product does not move (Eq. (6)). For $c = 0$ it is enough that $p$ and $r$ are parallel. Being orthogonal to the seed direction is a property of the destination of the runs started from the table. The 2 runs started with ±ε, 1/10000 from the 8-cell state (seed 2) also have $c$ approaching 0 ($-2.5 \times 10^{-7}$ and $-2.3 \times 10^{-7}$), but their $p$ and $r$ are close to the seed direction (Fact 9 of Section 4.6).
10. $N = 64$ (the seed is added at every step to all 262,144 cells. $\varepsilon = 1/10000$, 512 bits, 400 steps) enters, both with +ε and with alternating, by step 30, the 4×4×4 space obtained by taking the real unit and "the equal sum of the 7 imaginary units" in each of the outer and inner factors, and becomes a product of three vectors. It is a space of the same form as in the $N = 8$ runs from the table. The destination differs by sign. With +ε, $c$ rises from $-2a$ to near 0 at step 20, all cells are large from step 100, and the three vectors are still moving at step 400. With alternating, the form does not change from step 30, the $c$ of one step is $10^{-13}$ or less, the share of pair {0,1} is 4/7, the other 3 pairs are 1/7 each, and there are 9,800 large cells. $N = 64$ goes up to 400 steps, and whether the motion seen from several thousand steps onward in the alternating runs of $N = 8$ (moving back and forth between two components and a product) occurs in $N = 64$ is not judged at this number of steps.

The 8 cells (2×2×2) to which the runs that put the seed only once fall are a state in which two equal singular values of the unfolding remain, and it has more components than the state at which the runs with +ε at every step settle (one singular value). "512 cells remain with the seed at every step" does not mean "a richer structure remains than in the degeneration to 8 cells".

---

## Claims

The claims of this paper are first stated in prose. The table after that (the claims panel) is an index that lists the same claims with numbers, ways of confirmation, and falsification conditions.

**The relation to the motivation is stated first.** In the motivation, the aim was to avoid degeneration and obtain a "complex and stable intermediate structure". The results of this paper do not reach that goal. What was reached is only as far as stopping the degeneration to 8 cells. When the seed is added to all cells at every step, the degeneration to 8 cells does not occur, and 64–512 large cells remain during 40,000 steps. However, the content of the state that remained in the runs started from the octonion multiplication table is 8 numbers of 2×2×2 that can be written, for each index, with only two things, the "real unit" and "the equal sum of the 7 imaginary units", and with a seed of constant sign it further becomes a product of three vectors (a single direction). The distinction between the imaginary units that the octonion multiplication table had does not remain. With this rule of adding the same value to all cells, the complex structure sought in the motivation was not obtained. This paper reports this fact and the hypothesis set up from it (the remaining structure is determined by the form of the seed and the state of the starting point).

**Claim 1 (no degeneration to 8 cells).** When the seed is added to all cells at every step to the octonion multiplication table of $N = 8$, 64–512 cells remain large after 40,000 steps. The degeneration to 8 cells that occurs when the seed is put only once at one place does not occur in any of the 9 runs of 3 signs of the seed × 3 sizes.

**Claim 2 (not an alias).** This response is not a computational appearance made by an insufficient number of digits of the mantissa. The control with no seed, with the same engine, the same precision, and the same number of steps, causes nothing during 40,000 steps.

**Claim 3 (a degenerated state also spreads again. The distinction of the pair remains in 16 of the 18 runs).** When the seed is added at every step to a state that has once degenerated to 8 cells, the large cells spread again to 152–512 when the seed size $\varepsilon$ is 1/10000 and 1/640000 and the sign is constant. With 1/40960000 it stays at 8 cells during 40,000 steps. The 8 runs that spread again are products of three vectors. All 18 runs started from the 8-cell state stay inside the 3×3×3 space spanned by the pair of indices (2 indices) that the 8-cell state had selected and the equal sum of the remaining 6 indices (read with all saved digits, the share outside the space is exactly 0). In 16 of the 18 runs, the distinction of the pair selected by the 8-cell state remains for 40,000 steps (share outside 2×2×2 of 0.77–1.00). Of these 16 runs, 8 (the 6 runs of 1/40960000 and the 2 alternating runs of 1/640000) did not leave the 8-cell state during the 40,000 steps. These 8 runs do not test whether the distinction is kept under the seed. The runs that left the 8-cell state and in which the distinction remained are 8 (the 4 runs of constant sign with 1/640000, the 2 runs with ±ε, 1/10000 from seed 1, and the 2 alternating runs of 1/10000). Of these, in the 2 runs with ±ε, 1/640000 from the 8 cells of seed 2 the share outside has gone down from 0.93 at $s = 5000$ to 0.89 and 0.83 at $s = 40000$, and whether the distinction remains beyond 40,000 steps is not decided. The 2 runs with ±ε, 1/10000 from the 8 cells of seed 2 approach the 2×2×2 space inside the 3×3×3 space (the share outside is 0.05–0.06 at $s = 5000$ and $7 \times 10^{-7}$ at $s = 40000$), and the distinction of the pair almost disappears. The 3×3×3 space contains the direction with all components equal, so staying in the 3×3×3 space does not guarantee that the distinction of the pair remains.

**Claim 4 (the moving back and forth when the sign is switched is a fact of the 512-bit run).** When the sign of the seed is switched at every step, in the 512-bit run with $\varepsilon = 1/640000$, $c$ does not stop at one value and keeps moving between $-3.0$ and $-1.8$. The 1024-bit run under the same conditions falls within a width of 0.0011 in the last 5,000 steps. It cannot be said that "if it is alternating, it moves back and forth".

**Claim 5 (what causes the move that begins to depart from the table is the value that enters the cells that are 0 in the table).** The rule that only rounds all cells to the same grid step does not move the table during 40,000 steps (the 64 cells of the table have equal magnitude, so this rounding is a multiplication of the whole by a constant. Rounding of a state whose magnitudes are not equal was not tried). The runs in which the seed was put only on the 448 cells that are 0 in the table make, both when it is put once (3 runs) and when it is added at every step (9 runs, v1.1), a first valley of the same depth at the same step as the runs in which it was put on all 512 cells. What causes the move that begins to depart from the table is the value that enters the cells that are 0 in the table. The 9 runs in which the seed was added at every step only to the 448 cells do not degenerate to 8 cells in 40,000 steps either (113–512 large cells). The destination after the first valley (the value of $c$, the number of large cells) changes with whether the seed is also added to the 64 cells of the table. The runs with the seed only on the 448 cells approach the 2×2×2 space but do not enter it down to the end of the digits (share outside $10^{-15}$–$10^{-33}$. Section 6.3).

**Claim 6 (rate of departure).** The step of the first move is delayed by 8 steps each time the seed is made 64 times thinner (steps 16, 24, 32). This agrees with the rate of departure $5/3$ of [Hex].

**Claim 7 (a system in which the seed is put only once degenerates).** A system in which the seed is put in only once, at one place or in each block, degenerates to 8 cells (2×2×2) both for $N = 8$ and for $N = 512$. With the seed put thinly on all cells only once (seed 3), 169–512 cells remain at 5,000 steps.

**Claim 8 ($c$ is the sum over factors).** In a direct-product system in which the seed is put once, $c$ is the sum of the contributions of each factor. A factor that stays as the table gives $-a$, a factor that fell to 8 cells gives about $-2$, and a factor that fell to 1 cell gives 0.

**Claim 9 ($N = 64$ enters a space of the same form and becomes a product. The destination differs by sign).** When the seed is added at every step to all 262,144 cells of $N = 64$, both with +ε and with alternating, by step 30 the state enters the 4×4×4 space obtained by taking the real unit and "the equal sum of the 7 imaginary units" in each of the outer and inner factors, and becomes a product of three vectors. It is a space of the same form as in the $N = 8$ runs from the table. The destination differs by sign. With +ε, all cells are large, $c$ goes toward 0, and the three vectors are still moving at step 400. With alternating, the form does not change from step 30 to step 400, the $c$ of one step is $10^{-13}$ or less, there are 9,800 large cells, and the share of pair {0,1} is 4/7. Both of the 2 runs of $N = 64$ go up to 400 steps. In the alternating runs of $N = 8$ the content moved at several thousand to several tens of thousands of steps, so whether the alternating run of $N = 64$ stays in this form is not decided at 400 steps.

**Claim 10 (the three pairs stay equal).** When the seed is put once, the difference at the end of the mantissa grows by a factor of 3 at every step, and one of the three pairs of indices is selected (the course of Figure 2-2 of [P1]). With the seed at every step, the difference that separates the pairs does not grow ($10^{-153.3}$ or less during 40,000 steps), and the three pairs stay equal. With the seed at every step as well, the difference at the end of the mantissa grows by the same factor of 3. However, that difference lies inside the 2×2×2 space and does not separate the pairs (Section 9.1).

**Claim 11 (what depends on precision and what does not).** At 256, 512, and 1024 bits, the following are the same: that the no-seed control does not move, that there is no degeneration to 8 cells with the seed at every step, and the structure at which 1/10000 and 1/40960000 with +ε at every step settle (−ε was not run at 256 and 1024 bits and is not included here). What differs for each precision is the pair that remains and the step of the fall when the seed is put once, the value of $c$ of the alternating runs, and the number of cells of 1/640000 with +ε at every step. The $c$ of +ε at every step, 1/40960000 (about $-0.295$), is still rising by about $1.5 \times 10^{-7}$ per step at step 40,000 at all 3 precisions, and it cannot be said to have reached a constant value (v1.3; the range of the last 5,000 steps in Table 9-1). What is the same at the 3 precisions is the number of cells, the shares of the pairs, and the value of $c$ up to step 40,000, and the way $c$ rises.

**Claim 12 (the content of the remaining structure).** The states of the seed at every step started from the octonion multiplication table enter the 2×2×2 space spanned, for each index, by the real unit and "the equal sum of the 7 imaginary units". The 6 runs of +ε and alternating at 512 bits enter by step 60, the 3 runs of −ε are inside this space at step 5,000 and step 40,000, and the 12 runs at 256 and 1024 bits are inside this space at step 40,000. The 512 cells are large because those 8 numbers are being seen in the basis of 512 cells. The runs of constant sign become a product of three vectors inside it. At the destination of +ε, 1/10000 (3 precisions) and of −ε, 1/10000, the vectors of indices $i$ and $k$ are real unit : imaginary unit = $1 : -1/7$. This is the only direction inside this space that is orthogonal to the seed direction (the vector whose components are all equal). Only the one run of alternating, 1/640000 at 512 bits keeps two components at 40,000 steps. Of the 9 alternating runs (3 precisions), the other 8 have become a product of three vectors at step 40,000. The 8 cells to which the state falls when the seed is put once are a state in which two singular values remain, and it has more components than the destination of +ε at every step.

**Claim 13 (the $c$ of a state that has become a product is determined by the angle between two vectors).** When $\mathrm{Tri}$ is applied once to a product of three vectors $p_i q_j r_k$, it is multiplied by $(q \cdot q)(p \cdot r)^2$, and the direction does not change. $c = 4 \log_2 |\cos\theta|$ ($\theta$ is the angle between $p$ and $r$). When this formula is computed with the vectors read from the saved states, it agrees with the $c$ of the run within $6.4 \times 10^{-5}$ for the 20 runs of constant sign that became a product. It agrees within $8 \times 10^{-11}$ with the $c$ obtained by computing $\mathrm{Tri}$ directly on the same state. The state after the seed is added deviates slightly from a product, and the difference between the formula and the direct computation due to that deviation is of the same order as the difference from the $c$ of the run. The runs in which $c$ settles to 0 are the runs in which $p$ and $r$ are parallel, and the runs in which $c$ settles to a negative constant value are the runs in which $p$ and $r$ keep a constant angle.

**Hypothesis set up from the claims (needs verification).** The remaining structure is determined by the form of the seed and the state of the starting point. The grounds are 2 facts. (1) A seed that adds the same value to all cells treats indices 0–7 equally. The runs started from the octonion multiplication table ceased to distinguish the 7 imaginary units under that seed (Claim 12). (2) Of the 18 runs started from the 8-cell state, 16 kept for 40,000 steps the distinction of the pair of indices that that state had selected (Claim 3; in the remaining 2 runs the distinction almost disappeared). Of the 16 runs, 8 are runs that did not leave the 8-cell state, and the runs that left it and in which the distinction remained are 8. The part of (2) that can be derived from the formulas is that none of the 18 runs can leave the 3×3×3 space. Each of the 3 free indices of $\mathrm{Tri}$ is carried as it is on an index of one factor. Therefore the state cannot leave the product of subspaces that contains both the state of the starting point and the seed. The 8-cell state and the seed are inside the 3×3×3 space (Section 4.6). Since the 3×3×3 space contains the direction whose components are all equal, whether the distinction of the pair remains inside it is not decided by this formula. That it remained in 16 runs is a fact of the runs. For the same reason, the 2×2×2 space also cannot be left once it is entered. The part of (1) that has not been derived from the formulas is the entering. The table is outside the 2×2×2 space, and that the runs were pulled into that space is a fact of the runs. This is a hypothesis and needs verification. The verification is a run that adds at every step a seed of a form that distinguishes the imaginary units and sees whether a structure larger than 2×2×2 remains (Section 11.3, Section 12). It is not done in this paper. That seed must not be proportional to the table, nor have values only on the 64 cells of the table (v1.3). The $\mathrm{Tri}$ of an array that has values only on the 64 cells of the table has values only on those 64 cells. Therefore, even when such a seed is added, no value enters the 448 cells that are 0 in the table. With a seed proportional to the table, the state does not leave the family written with 2 amplitudes ($\alpha A + \beta B$; $A$ is the 56 cells multiplied by $+6$ under $\mathrm{Tri}$, $B$ the 8 cells multiplied by $-6$) **[Fact confirmed by exact computation]**. With either seed it is decided by the formulas that the share outside the 2×2×2 space stays large, so they are not verifications. Up to v1.2 these 2 were given as examples of the verification. The seed to be used for the verification has values also on the 448 cells that are 0 in the table, and values that differ for each imaginary unit. Program: `check_octonion_table_support_of_64_cells_is_closed_under_tri_so_a_seed_on_those_cells_never_reaches_the_448_zero_cells_and_table_proportional_seed_stays_in_the_two_amplitude_family_exact_20261221.py`.

### Claims panel

| No. | Claim | Classification | Way of confirmation | Section, figures and tables | Falsification condition |
|---|---|---|---|---|---|
| 1 | When the seed is added at every step to the table of $N = 8$, 64–512 cells remain after 40,000 steps. No degeneration to 8 cells | Fact confirmed by runs | 9 runs (3 signs × 3 sizes), 512 bits | Section 4, Table 4-1 | A rerun under the same conditions gives a run with 8 cells or fewer |
| 2 | The response of the runs with a seed is not an alias of the numerical computation | Fact confirmed by runs | The 3 no-seed controls under the same conditions do not move for 40,000 steps | Section 3, Table 3-1 | The no-seed control moves within the same number of steps |
| 3 | A state degenerated to 8 cells spreads again to 152–512 cells when the seed is added at every step (seed sizes 1/10000, 1/640000, constant sign). The 18 runs started from the 8-cell state stay in the 3×3×3 space spanned by the pair selected by that state and the equal sum of the remaining 6 indices | Fact confirmed by runs (spreading again, share outside the space) and derived consequence (that the space cannot be left) | 18 runs (3 signs × 3 sizes × 2 starting points). Share of the sum of squares outside the space (exactly 0 when read with all saved digits. Section 4.7) | Section 4.3, Table 4-2, Section 4.6, Table 4-4, Section 4.7 | A rerun under the same conditions stays at 8 cells. The share outside the 3×3×3 space is not 0 |
| 4 | When the sign is switched at every step, the 512-bit run with $\varepsilon = 1/640000$ keeps moving back and forth without getting stuck in one state. The same run at 1024 bits falls within a width of 0.0011 in the last 5,000 steps, and the way the moving back and forth appears differs by precision | Fact confirmed by runs | 3 alternating runs from the table × 3 precisions, the width of $c$ in the last 5,000 steps | Section 5, Table 5-1, Section 9, Table 9-1 | When the number of steps is extended at 512 bits, $c$ stops at 1 value |
| 5 | What causes the move that begins to depart from the table is not the limitation of resolution but the value that enters the cells that are 0 in the table | Fact confirmed by runs | 9 runs of the rounding rule (of which the 3 runs from the table have a width of $c$ of $7.1 \times 10^{-15}$ over 40,000 steps). The 3 runs in which seed 3 was put only on the 448 cells make the same valley at the same step as the 3 runs in which it was put on all 512 cells. The 9 runs in which the seed was added at every step only to the 448 cells make a first valley of the same depth at the same step as the 9 runs in which it was added at every step to all 512 cells (v1.1) | Section 6, Table 6-1, Section 8.4, Table 8-3 | The table moves with the rounding rule alone. The table does not move in a run that adds at every step only to the 448 cells (run in v1.1; all 9 runs moved) |
| 6 | The step of the first move is delayed by 8 steps each time the seed is made 64 times thinner. It agrees with the rate of departure 5/3 of [Hex] | Fact confirmed by runs (steps) and derived consequence (5/3) | Steps of the first large move: 16, 24, 32 | Section 6.2 | Another thinness deviates from the spacing of 8 steps |
| 7 | A system in which the seed is put in only once, at one place or in each block, degenerates to 8 cells for $N = 8$, $512$ | Fact confirmed by runs | Runs of 12/12–12/14 | Section 8, Table 8-1 | In a rerun under the same conditions, more than 8 cells remain for 5,000 steps |
| 8 | $c$ is the sum of the contributions of each factor (a factor that stays as the table $-a$, a factor that fell to 8 cells $g(\delta) \approx -2$, a factor that fell to 1 cell 0) | Fact confirmed by runs (agreement of the sum) and derived consequence (form of the product) | Differences of $c$ for $N = 8, 64, 512$ | Section 8.2, Table 8-1 | The $c$ of a direct-product system deviates from the sum over factors |
| 9 | $N = 64$, both with +ε at every step and with alternating (1/10000), enters the 4×4×4 space by step 30 and becomes a product of three vectors. With +ε, all 262,144 cells are large and $c \to 0$, and the vectors are still moving at step 400. Alternating is a different product whose form does not change from step 30 (9,800 large cells, pair {0,1} is 4/7) | Fact confirmed by runs | 2 runs (512 bits, up to 400 steps) | Section 7, Figures 7-1–7-5 | When the number of steps is extended, the number of cells of +ε decreases. Alternating splits into two components beyond 400 steps |
| 10 | When the seed is put once, the difference at the end of the mantissa grows by a factor of 3 at every step and one of the three pairs of indices is selected. With the seed at every step, the difference that separates the pairs does not grow, and the three pairs stay equal. The difference at the end grows by a factor of 3 with the seed at every step as well, but lies inside the 2×2×2 space | Fact confirmed by runs | The share of each pair $f_k$ and the order of the difference (the same quantities as in Figure 2-2 of [P1]). With the seed at every step the difference stays at $10^{-153.3}$ or less. Of the difference between runs of different precisions, the share that lies outside the space is $10^{-30}$ or less from step 50 | Section 4.4, Figure 4-3, Section 9.1 | In a run with the seed at every step, the difference between pairs grows from the order of the precision |
| 11 | That there is no degeneration does not depend on precision. $\varepsilon = 1/10000$ with +ε at every step gives, at all 3 precisions, 512 cells, $c \to 0$, and shares of the pairs 25/28 and 1/28; $1/40960000$ gives, at all 3 precisions, 64 cells and $c \approx -0.29$. The 3 alternating runs have 512 cells at all 3 precisions. The difference at the end of the mantissa grows by 1.57–1.63 bits per step (a factor of 3) in every run. What changes with precision is the path (the value of $c$ of alternating, the number of cells of $1/640000$ with +ε at every step) beyond the step at which that difference has fully grown (about 150 steps between 256 bits and 512 bits, about 320 steps between 512 bits and 1024 bits) | Fact confirmed by runs | 24 runs at 256, 512, and 1024 bits (of which the 8 runs at 512 bits already existed; 1 control agrees with the existing run in 40,001 lines) | Section 9, Table 9-1, Figure 9-1, Figure 9-2 | A run that degenerates to 8 cells or fewer appears at another precision |
| 12 | The states of the seed at every step started from the octonion multiplication table enter the 2×2×2 space spanned, for each index, by the real unit and "the equal sum of the 7 imaginary units". The 512 cells are large because those 8 numbers are being seen in the basis of 512 cells, and the distinction between the imaginary units does not remain. The runs of constant sign become a product of three vectors inside it. Only alternating, 1/640000 at 512 bits keeps two components (of the 9 alternating runs, the other 8 are products at step 40,000) | Fact confirmed by runs | The singular values of the 3 unfoldings and the share of the sum of squares outside the space (double-precision readout and the readout with all saved digits; Section 4.7, Table 4-6). The 21 runs of $N = 8$ from the table (9 runs at 512 bits, 12 runs at 256 and 1024 bits) and the 2 runs of $N = 64$ | Section 4.6, Figure 4-5, Table 4-3, Table 4-4 | Among the runs started from the table, one appears whose share outside the space is larger than the end of the digits of the mantissa |
| 13 | In a state that has become a product of three vectors $p_i q_j r_k$, $c = 4\log_2\lvert\cos\theta\rvert$ ($\theta$ is the angle between $p$ and $r$) | Derived consequence (formula) and fact confirmed by runs (agreement) | The difference between the $c$ computed from the read vectors and the $c$ of the run. Within $6.4 \times 10^{-5}$ for the 20 runs of constant sign that became a product | Section 4.6, Table 4-5 | In a constant-sign run that became a product, the $c$ of the formula and the $c$ of the run disagree beyond the order of the seed size |

![Figure 1: Claims panel (N = 8, 512 bits)](results/paper_seed_every_step_figures_20261215/fig1_claims_panel.png)

**How to read Figure 1**

- Upper left (Claims 1 and 2): The $c$ of one step of 3 runs started from the octonion table. The no-seed control (black dashed line) stays at $-a$ for 40,000 steps. The run in which seed 1 was put only once (brown) has $c \approx -2$ from $\tau = 352$. The run with +ε at every step (blue) has $c \to 0$.
- Upper right (Claim 1): The number of large cells of the same runs. The run with the seed once falls to 8. The seed at every step stays near 512.
- Lower left (Claim 4): Alternating, $\varepsilon = 1/640000$ (red) keeps moving within the range from $-3.0$ to $-1.8$. +ε at every step (blue) goes toward 1 value.
- Lower right (Claim 5): The rule that only rounds at every step (green) overlaps the no-seed control and does not move.

The results of $N = 64$ are shown in Figures 7-1–7-5 of Section 7. The numbers of the figures are in the `.tsv` files of the same names.

## Research history: why this motivation was reached

The system and the motivation of this paper were not chosen on a whim. The research since April 2026 has moved, each time it reached an impasse, in the direction of "bring one of the things that were given from outside into the system; for what cannot be brought in, admit that it is given from outside." "Adding the seed to all cells at every step" in this paper is one step concerning the last of these (the seed). This chapter writes that path in order, starting from the early research.

The handling of citations is stated first.

- The author's own works in this chapter are cited as history. They are not used as grounds for the claims of this paper. The grounds for the claims of this paper are only the runs and readouts of Sections 3–9.
- Many of the papers from April to July are research notes that state explicitly that they make no physical claim. This chapter writes where each of them stopped at that time.
- For a connection that is not written in the paper of that time and that the author organized afterward, this chapter notes each time that "this is not written in the paper of that time."
- When the object is a system different from the present system, this chapter writes that it is a different system.

### List of the history

| Period | What was done | What was given from outside / impasse | Reference |
|---|---|---|---|
| April | Examined the metric of the central projection (gnomonic projection) and noticed that $R$ in $\sum x_n^2 = R^2$ connects to the light cone | With real numbers, $\sum x_n^2 = 0$ has only the trivial solution | [H1] |
| April | Without placing a background time, built oscillation, propagation, collision, and collapse from only delay, inversion, and count (delay circuit model) | The wave shapes and rules were written from outside as class definitions. The count $n$ was put into the formulas. The collapse was caused by an "external intervention" | [H2] |
| June | Organized the area of phase space, the correspondence between polarization and the qubit, and the readout of position and time in a discrete system | What is being read (the readout) entered from outside as an assumption | [H3], [H4], [H5] |
| June–July | Organized the reading that takes the square as the basic quantity, and the fact that multiplying by the conjugate drops the phase | The operation of taking the norm discards the phase | [H6], [H7] |
| July | Repeated a 2-channel exchange scattering without placing a background space, and found the roots that return to the original after a finite number of times | The scattering operator $U_R$ and the reflectance $R$ were given from outside | [H8] |
| August–September | In a closed system in which relations are placed on the edges of a complete graph, saw that a rapid expansion occurs from a state of high symmetry | Spacetime could not be read out. The iteration variable $\tau$ was given special treatment | [H9], [H10] |
| October | Built a 1+3 readout with quaternions, and set up the picture of crystallization: a slight seed in a supercooled, highly symmetric state | The octonions were placed as an axiom. What is discarded by division (normalization) became a problem | [H11], [H12], [H13] |
| November | Reread the resolution as a quantity on the reading side, and reached the triangle-loop product, which puts the state and the multiplication rule on the same rank-3 array | Division by the norm was done at every step | [Res], [H14], [H15] |
| December | Stopped the division and re-verified everything, and carried out an experiment that adds a state from outside to a stable background | It was assumed that the seed is put only once at the beginning and that the system is closed | [Err], [P1] |
| This paper | Add the seed to all cells at every step | The form of the seed (the same value in all cells) is decided from outside | – |

### Starting point: the central projection and $\sum x_n^2 = R^2$ (April)

The starting point is the central projection (gnomonic projection), which the author examined out of experience with CG and 3D modeling. When a sphere is projected onto a tangent plane, the neighborhood of the tangent point looks like an equally spaced lattice, and the distortion grows with distance. The metric of this map becomes the same as the Beltrami coordinates of de Sitter spacetime [H1]. Here the author noticed that $R$ in the relation $\sum x_n^2 = R^2$ connects to the light cone.

In the appendix of the April 5 version, the author wrote the note: "The $R$ direction, which is orthogonal to the three spatial axes, cannot be observed, so it can only be expressed as an imaginary axis, and when squared its sign is reversed. The minus sign of the Lorentz metric is a consequence of the fact that the $R$ direction cannot be observed." This note was removed from the public version on the next day (it remains in the history of the repository; the history records that it was moved to another paper and a preliminary manuscript). The public version writes that the Lorentz signature is not something derived from the construction of the central projection but a premise. The view that "when a direction that cannot be read is read as imaginary, the sign of the square changes" remained in the research that followed.

The impasse was that, with real numbers as they are, $\sum x_n^2 = 0$ has only the trivial solution. This became the reason for proceeding to complex numbers [H12].

### An operational model without a background time: the delay circuit (April)

In the same April, the author built a model that does not place a background time [H2]. The parts are only two: a delay circuit that passes information on with a delay of 1 step, and an inversion (which returns to the original after 2 times). Oscillation and propagation were made with a feedback connection that returns the output to the input, and with a closed rope. The author wrote that what can be observed from outside is only the count of how many times the delay operation was executed.

The present system is a realization of this idea. The output of $\mathrm{Tri}$ becomes the next input as it is. The state is updated at each step. There is no background time.

There are 3 things that were given from outside in the model of that time.

- **Wave shapes and rules**: the rules of the rectangular wave, the rotating wave, the elastic collision, and the collapse were written from outside as class definitions. In the present system, the rule is $\mathrm{Tri}$ alone.
- **The count $n$**: the operations referred to the count $n$, and the waveforms were written as formulas in $n$. In the present system, the count is not put into the formulas. $\tau$ is only counted from outside.
- **External intervention**: an operation that rewrites the state from outside the system was allowed, and the author wrote that "seen from an observer inside the system, an external intervention is an event that appears suddenly from outside causality." The collapse of the wave packet was caused by this external intervention.

The third one connects directly to the motivation of this paper. The model of 8 months ago had rewriting from outside the system as a part from the beginning.

### Problems on the readout side (June–July)

From June to July, the organizing continued on the side of what is being read. All of these are research notes that make no physical claim, and their object is different from the present system.

- **Area of phase space** [H4]: within the group of area-preserving transformations, there are the compact rotation (which returns) and the non-compact squeeze (which does not return). The two are carried into each other by $\theta = i\eta$. The author wrote that which plane looks hyperbolic is relative to the choice of the subspace that the observer selects. The author also wrote that the signature is not derived. In Section 8.2 of this paper, the state that has fallen to 8 cells is a state in which "the ratio of magnitudes $\delta$ stops and the phase keeps rotating," and its contribution to $c$ is $-2 - 2\log_2\cosh\delta$. The form is the same in that the quantity that stops is on the side of the hyperbola ($\cosh$) and the quantity that rotates is on the side of the circle. Whether it is the same structure has not been checked.
- **Polarization and the qubit** [H3]: a two-component complex vector is a point on the same sphere, whether for classical polarization or for the qubit. The form is the same as the fact that the 8-cell state can be written with 4 real numbers = 2 complex numbers (Section 8.2). This too goes no further than a correspondence of form.
- **Position and time in a discrete system** [H5]: in a discrete system built without connecting it to the Standard Model, the author reached the result that position is the unread part of the dictionary, time is a derived quantity, which axis is time is a choice (gauge), and the complex numbers are a product of that choice. The entries that remained unfilled were the measure and the action. The readout problem of the present system, "how to read a set of real numbers is a matter of choice," was encountered at this time in a different system.
- **The reading that takes the square as the basic quantity** [H6]: when $X_n = x_n^2$ is taken as the basic quantity, the curved condition $\sum x_n^2 = E$ becomes the straight condition $\sum X_n = E$. The curvature correction does not enter a formula of only one direction, and enters for the first time where two directions appear at the same time (the area). From here the author came to hold the question "why does the Standard Model have so many operations that take the norm and discard the cross terms?" This question is not written in the paper of that time. It is the author's explanation left in the record of 2026-12-14 [D4].
- **Multiplying by the conjugate drops the phase** [H7]: $Z\bar{Z} = x^2 + y^2$ is an operation that bundles the squares of the two real components, and the phase disappears. A minus sign appears only when an imaginary-valued coordinate is squared without taking the conjugate. For a sum of squares that becomes zero to be nontrivial, at least one component that is not real is required. That paper stopped without identifying the coordinate placed on the imaginary axis with $R$. Reading $\sum x_n^2 = R^2$ and $\sum x_n^2 + (iR)^2 = 0$ as two ways of writing the same relation is the author's reading after that [D4].

The fact that $\mathrm{Tri}$ in this paper does not take the conjugate and does not divide by the norm is an extension of the two pieces of organizing in [H6] and [H7]. Multiplying by the conjugate drops the phase, and dividing by the norm drops the magnitude. That the information needed for the readout is among what was dropped was the starting point of the re-verification in December [Err].

### The operator was given from outside: exchange scattering (July)

In July, in a system that repeats a 2-channel exchange scattering without placing a background space, the author swept the reflectance $R$ [H8]. The positions where a sharp response appeared were the roots $R_{n,m} = \cos^2(\pi m / n)$ at which the scattering operator $U_R$ returns to the original after a finite number of times ($U_R^n = I$). The added harmonics did not create the roots and only made the roots visible. Even when the kind, amplitude, phase, and wavelength of the harmonics were changed, the positions hardly moved.

In this system, the paper defined $U_R$ and swept $R$ from outside. That the scattering rule was given from outside was the author's dissatisfaction. This dissatisfaction is not written in the paper of that time. $\mathrm{Tri}$, which takes the octonion multiplication table as the state and makes the next state by the product of states with each other, is a model in which the system generates the scattering array by itself, and it corresponds to an answer to this dissatisfaction.

### States of high symmetry and the seed, anonymity (August–October)

From August to September, the author examined a closed system in which relations are placed on the edges of a complete graph [H9]. From a state of high symmetry, an exponential rapid expansion occurred, and the system locked to a state of equal amplitudes. This system was designed as "a closed system from which the external seed has been removed." The rapid expansion occurred nevertheless. This is because the rounding of double precision became the seed. Even when the seed is removed, the difference at the edge of the computation plays the role of the seed. This fact was confirmed again, also in the multiprecision system, in Section 8.3 of this paper ($O_8 \otimes O_8$ collapses by truncation alone).

In the same period, the author organized anonymity [H9]. The elements have no name tags. What can be read is only the quantities that do not change under permutation. "Which wave" cannot be read.

On September 15, the author suspected that the special treatment that this system gives to the iteration variable $\tau$ and to "the vertex at a certain instant" is contrary to anonymity, and solved completely, on a finite cyclic group, the smallest closed system that uses neither random numbers nor approximation [H10]. The practice of this paper of not putting the initial values by random numbers but putting them by exact values comes from here.

In October the author proceeded to quaternions. When 2 complex numbers are read as 1 quaternion, the 1+3 split comes out of the multiplication from both sides, and what can be read is only the ratio [H11]. The author wrote as a task that the octonions come next, but that since there is no associative law the symmetry needs to be decided anew.

In the paper of October 21 [H12], the author wrote the history up to this point as "the impasse forced the next stage." The last of those stages is the prototype of the experimental design of this paper. If everything is connected, it becomes a rigid crystal and does not develop. If nothing is connected, no structure forms. The clue was crystallization in condensed matter physics: when a slight seed is given to a supercooled structure of high symmetry, a crystal or a glass forms at a geometric (exponential) rate. The use of the octonions was placed as an axiom in that paper. In that paper, the seed was taken to be something that "is not put from outside but arises spontaneously from the fluctuation of the configuration."

In the paper of October 23 [H13], the author wrote that when the relation is read in the exponent the development becomes addition, and that the normalization that makes things look like probability is division and there is 1 dimension that is discarded there. Where to divide was placed as an axiom. This is the stage before the division was stopped in December.

### Resolution, axioms, and the triangle-loop product (November)

On November 10, the numerical experiment that had assumed that the central phase can be moved continuously while using harmonics of integer order came to a stop, and the author reread the resolution as a quantity (gauge) that is brought in not by the wave side but by the reading side [Res]. That Section 6.1 of this paper confirmed that the table does not move under a rule that only lowers the resolution is a question from this view.

On November 27, the author put the axioms and the point reached into a document [H15]. The axioms are 3: anonymity, self-consistency (when the action is repeated the system becomes self-consistent), and interaction = observation. The scenario written as the point reached is as follows. To a highly symmetric octonion initial value (a rigid crystal), a seed of very slight symmetry breaking is added. When the same interaction is repeated, the defect of the crystal spreads, and at a certain point it collapses at a geometric (exponential) rate. The collapse stops spontaneously. What remains unmelted looks like particles. The tasks were the operation rule of the interaction, and the seed.

The operation rule was decided from that night to the next day [H14]. With the square of a matrix, the eigenspaces are fixed by the initial value, so it is impossible in principle to put a slight defect into a highly symmetric crystal and make it move to another metastable structure. The author therefore proceeded to rank-3 arrays. The multiplication tables of the complex numbers, the quaternions, and the octonions are all rank-3 arrays, so the state and the multiplication rule sit in the same container. The contraction that skewers 3 factors with 1 index has no closed loop, and a defect led to an avalanche to zero. The contraction that makes a closed triangular loop by sharing 3 internal indices between the factors two at a time is $\mathrm{Tri}$ of Eq. (1).

The task that remained is the seed.

### Stopping the division, adding from outside (December)

The computations of $\mathrm{Tri}$ up to the end of November were in double precision, with division by the norm at every step. On December 6 the author stopped the division and redid everything in multiprecision [Err]. Of 33 papers, 5 were withdrawn. The author recorded that the rounding error had been driving the escape from the saddle point, and that the readout that assigns spacetime coordinates to a fixed basis had broken down.

In the paper of December 7 [P1], the author once loosened the constraint of reading spacetime and particles from the state alone, added 1 state from outside to a stable background, and read the response. The assumption that "the system is closed" is removed here, for 1 time only.

### Toward the motivation of this paper

The designs up to this point had a common assumption. It is the assumption that the seed is put only once at the beginning and that the system is closed after that. The system of August was "a closed system from which the external seed has been removed" [H9]. The paper of October took the seed to be something that "is not put from outside" [H12]. The point reached in November was that, after the seed is added to the initial value, the same interaction is only repeated [H15].

When the system was extended to $N = 512$ in December, the state developed for a long time degenerated to a clump of 8 real numbers (Section 8.1). Even when the way of putting the seed was changed, and even when the initial value was replaced by J₃(K), the degeneration could not be avoided (Section 8.4, Section 8.5). Structure is born, but it does not reach the expected complexity.

The author therefore doubted the assumption of the design. The grounds are within the history up to this point.

1. **A symmetric state does not move by itself.** $O_8$ with no seed does not move for 40,000 steps (Section 3). What moves it forward is a difference that enters from outside the formula.
2. **Even when the seed is removed, the difference at the edge of the computation becomes the seed.** This was so both in the system of August [H9] and in $O_8 \otimes O_8$ of December (Section 8.3). The "closed system" in fact keeps receiving a difference from outside, namely the truncation at every step. The design of limiting the seed to the first 1 time was not being kept.
3. **Choosing the step and the place at which the seed is put is special treatment.** Seen from anonymity, there is no reason for a choice such as only the first step, or only a specific cell. This is the same doubt as the doubt about the special treatment of $\tau$ in September [H10].
4. **Rewriting from outside is a part that the model of April had from the beginning.** The external intervention was placed as an event that, seen from inside the system, appears from outside causality [H2].

From these 4, the author proceeded to an experiment in which the seed is not put at the first 1 time and in a specific cell, but keeps being added to all cells at every step. The organizing that sets these 4 side by side and arrives at the seed at every step is written for the first time in this paper.

### Placing the result of this paper within the history

The result of this paper is that the degeneration to 8 cells stops, but the state that remains was a simple one determined by the form of the seed (Claim 1, Claim 12). In terms of the direction of the history: when the author admitted that the seed "is given from outside" and added it at every step, this time the fact that the form of the seed (the same value in all cells) is decided from outside was determining the result.

The things given from outside since April were, in the order of the table above, the wave shapes, rules and counts, the assumption about the readout, the scattering operator, the special treatment of the iteration variable $\tau$, the division, and the step and place at which the seed is put. The research has come this far by either bringing each of them into the system or admitting that it is given from outside. What remains is the form of the seed. The next question is whether it is possible to do without deciding the form of the seed from outside. The run with a seed of a form that distinguishes the imaginary units (Section 11.3) will be its first test.

---

## 1. Introduction

### 1.1 System

The state is an $N \times N \times N$ array $T$ of real numbers. One step is

$$
\mathrm{Tri}(T)_{ijk} = \sum_{p,q,r} T_{ipq}\, T_{qjr}\, T_{rpk} \tag{1}
$$

which is a homogeneous form of degree 3. No conjugate is taken. There is no division by the norm.

The initial values are the octonion multiplication table $O_8$ (entries $0, \pm 1$, with 64 nonzero cells; for the octonions and their multiplication table see [E9]) and its direct products $O_8 \otimes O_8$ ($N = 64$) and $O_8 \otimes O_8 \otimes O_8$ ($N = 512$). $O_8$ is a crystal of $\mathrm{Tri}$, and $\mathrm{Tri}(O_8)$ is a constant multiple of $O_8$ [Hex].

### 1.2 Quantities used for the readout

We write the size of the array as $L(\tau) = \log_2 \sum_{ijk} T_{ijk}(\tau)^2$ and read

$$
c(\tau) = L(\tau) - 3 L(\tau - 1) \tag{2}
$$

Because $\mathrm{Tri}$ is a homogeneous form of degree 3, $c$ does not depend on a constant multiple of the whole array. It is a quantity determined only by the shape of the array. If the state stays $O_8$, then $c = -a$, with $a = 12 - 2\log_2 6 = 6.830074998558$.

The other quantity is the "number of large cells", which counts the cells within 8 bits of the largest cell (ratio of the absolute value to that of the largest cell $1/256$ or more).

### 1.3 Questions

The sections of this paper are arranged in the order of the following questions.

1. Is the response that occurs in runs with a seed a computational alias (Section 3)?
2. If the seed is added to all cells at every step, what remains (Sections 4.1–4.5)?
3. What is the content of the structure that remains (Section 4.6)?
4. What changes when the sign of the seed is changed (Section 5)?
5. What is causing the development (Section 6)?
6. Is it the same in a large system ($N = 64$) (Section 7)?
7. What was happening in the system where the seed is put only once at the beginning (Section 8)?
8. Do the results depend on the number of digits of the mantissa (Section 9)?

---

## 2. Numerical system

The history of the design and the full text of the specification are in the design document [D1] in the same folder. Here we write the range needed to read the results of this paper.

### 2.1 History

- **The first run system (November)**: It used double precision and divided by the norm at every step. In this system, the information on the size discarded by the division and the components crushed to zero in double precision were lost. There were cases where a computational alias was read as a phenomenon, and the 33 existing papers were re-verified and a summary of corrections [Err] was published.
- **Multiprecision engine (12/6, v2.0)**: The division by the norm was stopped, and the components were held as multiprecision numbers. The $N = 8$ runs with a seed stopped at $\tau = 216$ at 256 bits and at $\tau = 376$ at 512 bits. This is because the exponent of the small components after the collapse doubled at every step and reached the upper limit of the exponent of each cell.
- **Unlimited-exponent engine (12/6, v0_1)**: The exponent of each cell was made an integer with no upper limit. [Err] and [P1] were run on this system.
- **Sparse representation (12/8, v0_2)**: Only the nonzero cells are held, so that $N = 512$ can be run.
- **All digits saved (12/12, v0_3)**: All digits of the mantissa are written to the state file. A run resumed from a saved state now agrees bit for bit with the continuous run.
- **Seed at every step (12/15, v0_4)**: An argument that adds the seed to all cells at every step was added. This is a change made for this paper.

### 2.2 How numbers are held: exponent and mantissa

One number is held in the form $x = m \times 2^{e}$.

- **Mantissa $m$**: A multiprecision floating-point number of GMP [E3]. $0.5 \le |m| < 1$. There are 3 specifications: 256 bits, 512 bits, and 1024 bits. The digits that GMP actually holds for the specifications of 256, 512, and 1024 bits are 320, 576, and 1088 bits (it holds one more 64-bit limb than the number of limbs that contains the specified number of bits; the 576 for 512 bits is the same as the measurement in [D1]; 256 and 1024 were measured in v1.2, `check_gmp_mantissa_bits_held_for_precision_256_512_1024_limbs_and_smallest_increment_kept_by_addition_20261221.cpp`). The result of a multiplication keeps up to these digits (the largest $2k$ for which the term $2^{-2k}$ of $(1 + 2^{-k})^2$ remains is 320, 576, and 1088). The largest $k$ for which the addition $1 + 2^{-k}$ can be distinguished from 1 is 256, 512, and 1024, as specified. In the run with +ε at every step, 1/10000, the largest order that the difference between pairs in their shares reaches during the 40,000 steps is $10^{-77.6}$ at 256 bits, $10^{-155.1}$ at 512 bits, and $10^{-308.7}$ at 1024 bits, and is proportional to the specified number of bits (Section 9.1). This is not a lower limit of the digits that can be read. Smaller differences are also read ($10^{-155.9}$ at $\tau = 2$ of the 512-bit run in which seed 1 is put once; Section 4.4). v1.1 called this value "the lower limit of the digits that can be read from the runs".
- **Exponent $e$**: An integer with no upper limit (a multiprecision integer of GMP). It is not approximated. Neither overflow nor underflow occurs.
- **Zero**: Held as a flag.

The state is the pair of "the numbers of all cells" and "a power of 2, $E$, common to the whole". At every step, the exponent $k$ of the largest cell is subtracted from the exponents of all cells, and $E \leftarrow 3E + k$ is set. This is only integer subtraction and addition, and does not touch the mantissa. It is not a normalization (division).

GMP truncates the result of an operation. Interval arithmetic [E1] and arithmetic that guarantees correct rounding [E2] are not used. Whether the results depend on the number of digits was checked by doing the same run with 3 numbers of digits and comparing them (Section 9).

### 2.3 Where truncation enters (specification)

When 512 bits is specified, truncation is in the following 4 places.

| Place | Digits kept |
|---|---|
| Result of multiplication and addition (GMP truncates the result) | 576 bits |
| In addition, if the difference of the exponents of the two numbers exceeds this, the smaller side is not added | 640 bits |
| Cells not included in the sum of squares for the readout (smaller than the largest cell by this or more) | 384 bits |
| The value of $\log_2$ written to the trajectory file | double precision (53 bits) |

The last 2 concern only the record of the readout and do not enter the development of the state. The general properties of floating-point truncation and cancellation are in [E6].

### 2.4 The rule of adding the seed at every step (v0_4)

One step is done in the following order.

1. Add $\sigma \varepsilon$ to all $N^3$ cells of the state $x(\tau)$ to make $x'(\tau)$.
2. Do $\mathrm{Tri}$ once.
3. Subtract the power of 2 to make $x(\tau + 1)$.

- $\varepsilon$ is given in the unit of the saved value. The values used are $1/10000$, $1/640000$, and $1/40960000$ (each 64 times thinner).
- $\sigma$ is the sign, and there are 3 kinds. $+1$ at every step (+ε), $-1$ at every step (−ε), and $+1$ at steps where $s$ is even and $-1$ at steps where $s$ is odd (alternating). $s$ is the number of steps since the seed began to be added.
- The computation of $\mathrm{Tri}$, the order of the sums, and the truncation are not changed from v0_3.

We write this as a formula. The value of the state is written as $T(\tau) = x(\tau) \cdot 2^{E(\tau)}$ ($x$ is the saved value, and $E$ is the power of 2 common to the whole; Section 2.2). $E(\tau)$ is determined so that the saved value of the largest cell satisfies $0.5 \le \max|x| < 1$. One step is

$$
T(\tau + 1) = \mathrm{Tri}\!\left( T(\tau) + \sigma\, \varepsilon\, 2^{E(\tau)}\, \mathbf{1} \right) \tag{2a}
$$

($\mathbf{1}$ is the array in which all cells are 1). The value added is not of a constant size, but is determined according to the size of the state at that step (the binary digit of the largest cell). The ratio of the seed to the largest cell is $\varepsilon / \max|x|$, which is greater than $\varepsilon$ and at most $2\varepsilon$. Because $\max|x|$ moves between 0.5 and 1, this ratio changes by up to a factor of 2 from step to step. $\max|x|$ of the saved states at $s = 40000$ was 0.52–0.98, depending on the run. Whether this factor-of-2 width affects the path was not examined.

**Declaration**: This rule is an operation that adds a value from outside the system at every step. Division and normalization are not included. Random numbers are not used. The seed is the same value for all cells, and neither a particular cell nor a particular step is selected.

### 2.5 Two ways of measuring $c$, and "jump" and "large move"

In runs that add the seed at every step, $c$ can be measured in two ways.

- **$c$ of one $\mathrm{Tri}$**: $L(x(\tau+1)) - 3L(x'(\tau)) + 2k$. It is measured from the state after the seed is added. It expresses how $\mathrm{Tri}$ itself changed the shape of the array.
- **$c$ of one step**: $L(x(\tau+1)) - 3L(x(\tau)) + 2k$. It is measured over one step that combines the operation of adding the seed and $\mathrm{Tri}$. It is the same formula as for runs with no seed.

Here $L(x)$ is the $\log_2$ of the sum of squares of the saved values $x$, and $k$ is the power of 2 that the engine took out at that step (procedure 3 of Section 2.4; $x(\tau+1) = 2^{-k}\, \mathrm{Tri}(x'(\tau))$). From $L(T(\tau)) = L(x(\tau)) + 2E(\tau)$ and $E(\tau+1) = 3E(\tau) + k$, writing the $c$ of Eq. (2) with the saved values gives the term $2k$. v1.0 omitted this $2k$. The readout programs have computed with $2k$ from the beginning (`c = 2·(k_tri + norm_log2(s) − 3·norm_log2(s−1))`, where `norm_log2` is half of the $\log_2$ of the sum of squares), and the values of $c$ in this paper do not change.

The difference between the two is 3 times the change in size caused by adding the seed; for example, at $s = 40000$ of the run from the table with +ε and $\varepsilon = 1/10000$, they are $-0.000006190$ (of one $\mathrm{Tri}$) and $0.000000$ (of one step).

**Which one is used where**: Tables and figures that are placed side by side with runs with no seed are written with $c$ of one step (Table 3-1, Figure 3-1, Table 9-1, Figure 9-1, Figure 1, Figure 7-1). Tables and figures that place only the runs with the seed at every step side by side are written with $c$ of one $\mathrm{Tri}$ (Table 4-1, Table 4-2, Table 5-1, Table 4-5, Figure 4-2, Figure 5-1). In the runs that put the seed only once (Section 8), the two are the same quantity. The heading of each table states which $c$ it is.

**Jump**: $c$ changing by more than 0.3 in one step ($|\Delta c| > 0.3$). The "number of jumps" in Table 3-1 and Table 5-1 is the number of steps counted with $c$ of one step.

**Large move**: One interval over which steps with $|\Delta c| > 0.3$ in $c$ of one $\mathrm{Tri}$ continue. The "number of large moves" in Table 4-1 is the number of intervals.

### 2.6 Rounding rule

As a control, a rule of "rounding all cells to the same grid step" without adding the seed was also run. The saved value of each cell is replaced by the nearest of the integer multiples of $\varepsilon$. Cells with $|v| < \varepsilon/2$ become 0. This is done outside the engine, by rewriting the state file at each step.

### 2.7 Controls (check of the engine and the procedure)

| What was checked | Result |
|---|---|
| With v0_3, a run resumed from a saved state and the continuous run ($N = 64$, 5,000 steps) | 29 of 29 states agree. The trajectory agrees in 4,600 of 4,601 rows (the 1 row that differs is the record of $k$ at the first step after resuming, by specification) |
| A run that restarts v0_3 at each step (no seed) and the continuous run ($N = 8$, 5,000 steps) | All 5,000 steps agree |
| v0_4 (no argument) and the step-by-step run of v0_3 | 5,000 steps and all 89 state files agree |
| 9 +ε runs and 9 alternating runs of v0_4, and the step-by-step runs of v0_3 | 40,000 steps each (both records, before and after the seed is added) and 158 state files all agree (there are 159 saved states per run, and the 158 other than the starting point $s = 0$ were compared). The comparison of state files is byte for byte, 2,933 in total ($18 \times 158 + 89$) |
| A run that only rewrites without rounding and the continuous run | All 5,000 steps agree |

| 9 −ε runs of v0_4, and the step-by-step runs of v0_3 (v1.1, 12/17) | 40,000 steps each (both records, before and after the seed is added) and 158 state files all agree (byte for byte, $9 \times 158 = 1{,}422$ in total) |
| Runs of v0_5 (the version with the added option that chooses the cells to which the seed is added) without the option, and v0_4 (v1.1, 12/17) | The 3 cases +ε, −ε and alternating, one run each with v0_5 and with v0_4, 6 runs in total, 400 steps each. In all 3 cases all lines of the trajectory and 10 state files each all agree |
| The first 4 steps of the runs of v0_5 that "add only to the 448 cells that are 0 in the table", and an exact computation with rational numbers (v1.1, 12/17) | 9 runs, 3 signs × 3 sizes. The sets of nonzero cells agree. The difference relative to the largest cell is $2^{-507}$ or less, the same order as for v0_4 (all 512 cells) checked by the same computation |

The runs with −ε at every step were done by the step-by-step method of v0_3. In v1.0 the comparison of the path of −ε with v0_4 was not executed. It was compared in v1.1, and all steps and all state files of the 9 runs agree. The −ε results can be treated in the same way as +ε and alternating.

### 2.8 Environment

An Apple silicon MacBook Air (24 GB of memory), GMP 6.3.0, `-std=c++17 -O3`. The beginning of the sha256 of the engine source is `a5c240fb0c21b4b2` for v0_3, `9e470d14382abfa0` for v0_4, and `0390199664b47bb8` for v0_5.

### 2.9 A display in which the states can be moved and checked (Unity)

We publish a display in which the saved states can be checked in a browser by rotating them and advancing the steps.

- **URL**: https://www.salesweb2.jp/unity/
- After opening it, select "三角形ループ積の状態" (states of the triangle-loop product) in the tabs at the top. No installation is needed (WebGL). It works on both PCs and smartphones.
- The buttons in the lower rows switch the size of the array ($N = 8$, $64$, $512$) and the way the seed is put (first row: no seed, seed 1, seed 2. Second row, "毎歩の種" (seed at every step): +ε A, B, C, and alternating A, B, C). A, B, C are $\varepsilon = 1/10000$, $1/640000$, $1/40960000$. The $\tau$ slider selects the saved step (no seed, seed 1, and seed 2 have 89 states with $\tau = 0$–$5000$; the seed at every step for $N = 8$ has 159 states with $0$–$40000$; the seed at every step for $N = 64$ has 12 states with $0$–$400$). For the runs with the seed at every step, what is displayed is the state before the seed of that step is added. "Auto" starts automatic playback.
- One sphere is one cell. The position is the index $(i, j, k)$; red is plus and green is minus. The indices are not places. The array is only arranged as it is in a cube and viewed.
- "カットオフ" (cutoff) sets how many bits below the largest cell are displayed (all screens in Appendix E are at 32 bits). The band "値の大きさの分布" (distribution of the size of the values) is the distribution of how many bits below the largest the sizes of the cells are. "マス" (cells) is the number of nonzero cells, and "表示" (displayed) is the number of cells being displayed.
- What is displayed is the saved states of the 512-bit runs, and the output of the engine is only converted (the conversion is `unity_tri_state_viewer_20261212/tools/export_states_for_unity_viewer_20261212.py`, and the display is `Unity/Assets/Scripts/TriStateAnimationModule.cs` directly under the repository).

**15 experimental systems are shown.** To the 7 systems consisting of the systems where the seed is put only once at the beginning (Section 8) and the systems with no seed, on 2026-12-16 we added the 8 runs with the seed at every step that are the subject of this paper (6 runs for $N = 8$ and 2 runs for $N = 64$; Sections 3–7). That the 8 are shown on the public page was confirmed on the same day. The 256-bit and 1024-bit runs, the runs with −ε at every step, the runs started from the 8-cell states, and the states just after the seed is added are not shown.

21 representative screens are placed in Appendix E.

---

## 3. Is the response of the runs with the seed a computational alias?

This system is sensitive to precision. In a system that is sensitive to initial values, a double-precision result has to be confirmed by a computation at higher precision [E4], [E5]. In the system of this paper, the state changes through the truncation at the end of the mantissa alone, even without a seed (Section 8.3: $O_8 \otimes O_8$ at $N = 64$ begins to collapse from $\tau = 1748$ at 512 bits). Therefore it is necessary to show separately whether a change that occurred in a run with the seed is due to the seed or due to the truncation at the end of the digits.

The way to separate them is to compare with a run without the seed under the same conditions. With the same engine (v0_4), precision (512 bits), number of steps (40,000), and starting points (3 kinds), 3 runs were made in which only the seed argument was removed.

The starting points are the following 3.

- **Table**: $O_8$ ($\tau = 0$).
- **The 8-cell state (seed 1)**: the state obtained by putting a seed of $1/10000$ once at $(0,1,0)$ of $O_8$ and advancing 5,000 steps. The large cells are the 8 cells with $i \in \{6,7\}, j \in \{0,1\}, k \in \{6,7\}$.
- **The 8-cell state (seed 2)**: the state obtained by putting a seed of $1/640000$ once at the same cell and advancing 5,000 steps. The large cells are the 8 cells with $i \in \{2,3\}, j \in \{0,1\}, k \in \{2,3\}$.

**Table 3-1: The no-seed controls and the runs in which the seed was added at every step ($N = 8$, 512 bits, 40,000 steps). $c$ is the $c$ of one step (Section 2.5). Jump = $|\Delta c| > 0.3$ in one step.**

| Starting point | Run | Number of jumps (first step) | Range of $c$ in the last 1,000 steps | Large cells ($s = 0$ → $40000$) |
|---|---|---|---|---|
| table | no seed | 0 | $-6.830074999$ (constant) | 64 → 64 |
| table | +ε, 1/10000 | 15 ($s = 16$) | $0.000000$ | 64 → 512 |
| table | +ε, 1/640000 | 23 ($s = 24$) | $[-1.692, -1.646]$ | 64 → 64 (512 on the way) |
| table | +ε, 1/40960000 | 9 ($s = 32$) | $[-0.29557, -0.29542]$ | 64 → 64 (512 on the way) |
| table | alternating, 1/10000 | 7 ($s = 18$) | $[-8.51, -7.70]$ | 64 → 512 |
| table | alternating, 1/640000 | 7,845 ($s = 26$) | $[-2.643, -1.897]$ | 64 → 512 |
| table | alternating, 1/40960000 | 1,279 ($s = 34$) | $[-1.318827, -1.318822]$ | 64 → 512 |
| 8 cells (seed 1) | no seed | 0 | $-2.000000003$ (constant) | 8 → 8 |
| 8 cells (seed 1) | +ε, 1/10000 | 6 ($s = 287$) | $-0.032726162$ (constant) | 8 → 176 |
| 8 cells (seed 1) | +ε, 1/640000 | 6 ($s = 4748$) | $[-0.002912, -0.002876]$ | 8 → 416 |
| 8 cells (seed 1) | +ε, 1/40960000 | 0 | $[-2.000043, -1.9999996]$ | 8 → 8 |
| 8 cells (seed 1) | alternating, 1/10000 | 1,126 ($s = 1237$) | $[-5.461, -5.180]$ | 8 → 512 |
| 8 cells (seed 1) | alternating, 1/640000 | 0 | $[-2.000371, -1.999916]$ | 8 → 8 |
| 8 cells (seed 1) | alternating, 1/40960000 | 0 | $[-2.000001, -1.999999]$ | 8 → 8 |
| 8 cells (seed 2) | no seed | 0 | $-2.000000110$ (constant) | 8 → 8 |
| 8 cells (seed 2) | +ε, 1/10000 | 5 ($s = 301$) | $[0.00087, 0.00174]$ | 8 → 512 |
| 8 cells (seed 2) | +ε, 1/640000 | 8 ($s = 4817$) | $[-0.005244, -0.005210]$ | 8 → 224 |
| 8 cells (seed 2) | +ε, 1/40960000 | 0 | $[-2.000041, -1.9999998]$ | 8 → 8 |
| 8 cells (seed 2) | alternating, 1/10000 | 1,540 ($s = 2814$) | $[-0.1586, -0.1537]$ | 8 → 56 |
| 8 cells (seed 2) | alternating, 1/640000 | 0 | $[-2.008009, -1.998622]$ | 8 → 8 |
| 8 cells (seed 2) | alternating, 1/40960000 | 0 | $[-2.000001, -2.000000]$ | 8 → 8 |

Source: `results/readout_n8_no_seed_controls_vs_seed_every_step_to_40000_20261215.txt`

![Figure 3-1: The no-seed controls and the runs in which the seed was added to all cells at every step (N = 8, 512 bits, 40,000 steps)](results/paper_seed_every_step_figures_20261215/fig3_1_no_seed_vs_seed.png)

**How to read Figure 3-1**: The left column is +ε at every step, and the right column is alternating. From the top, the starting point is the table, the 8-cell state (seed 1), and the 8-cell state (seed 2). The black dashed line is the no-seed control, and it is a horizontal straight line in all 6 panels. The colored lines are the runs in which the seed was added, and the horizontal axis is the number of steps on a logarithmic scale. In the top row, a valley of the same shape appears with a delay of 8 steps each, in order of decreasing seed size (Section 6.2).

What can be read:

- **[Fact confirmed by runs]** In the 3 no-seed runs, the number of jumps is 0 during the 40,000 steps, $c$ is constant, and neither the number of large cells nor the number of nonzero cells (64, 128, 128) changes. The first 5,000 steps of the no-seed run started from the table agreed as character strings, in all 5,000 steps, with another run of 12/14.
- **[Fact confirmed by runs]** The 6 runs in which the seed was added from the table make their first jump at $s = 16$–$34$. Since the no-seed control does not move for more than 1,000 times that number of steps, this response was caused by the seed.
- **[Derived consequence]** The size of the seed is $2^{-12.3}$–$2^{-25.3}$ times the largest cell ($\varepsilon$ is $2^{-13.3}$–$2^{-25.3}$, and the ratio to the largest cell is larger than $\varepsilon$ and at most $2\varepsilon$. Section 2.4), and the end of the mantissa is $2^{-576}$ times it (Section 2.2). The seed is larger than the end of the mantissa by a factor of more than 2 to the 550th power.

**Conclusion**: The response that occurred in the runs with the seed is not due to an insufficient number of digits of the mantissa. The ground is that the run without the seed under the same conditions does not move for 40,000 steps. On the other hand, a change of the state occurs even without the seed (Section 8.3). It is a fact that this system is extremely sensitive to precision.

---

## 4. What remains when the seed is kept being added to all cells at every step?

The tables in this section and in Section 5 are written with the $c$ of one $\mathrm{Tri}$ (Section 2.5).

### 4.1 The 9 runs from the table, and +ε at every step

**Table 4-1: The states at $s = 40000$ of the 9 runs started from the table ($N = 8$, 512 bits). $c$ is the $c$ of one $\mathrm{Tri}$**

| Sign | $\varepsilon$ | $c$ at $s = 5000$ | $c$ at $s = 40000$ | Number of large moves | Large cells at the end |
|---|---|---|---|---|---|
| +ε | 1/10000 | $-0.000066780$ | $-0.000006190$ | 1 | 512 |
| +ε | 1/640000 | $-6.013077306$ | $-1.646277162$ | 2 | 64 |
| +ε | 1/40960000 | $-0.300634188$ | $-0.295424094$ | 2 | 64 |
| −ε | 1/10000 | $-0.000274132$ | $-0.000007775$ | 3 | 448 |
| −ε | 1/640000 | $-0.051281246$ | $-0.043250643$ | 3 | 512 |
| −ε | 1/40960000 | $-4.146446074$ | $-4.092437635$ | 2 | 512 |
| alternating | 1/10000 | $-4.018860842$ | $-7.718388009$ | 2 | 512 |
| alternating | 1/640000 | $-2.000432856$ | $-2.243744845$ | 28 | 512 |
| alternating | 1/40960000 | $-2.001426067$ | $-1.318825192$ | 6 | 512 |

Source: `results/readout_n8_seed_on_every_cell_at_every_step_extend_to_40000_20261215.txt`, `results/readout_n8_seed_on_every_cell_at_every_step_minus_and_alternating_20261215.txt`. The definition of a large move is in Section 2.5.

![Figure 4-1: Number of large cells (N = 8, 512 bits)](results/paper_seed_every_step_figures_20261215/fig4_1_large_cells.png)

**How to read Figure 4-1**: The vertical axis is the number of large cells (logarithmic scale). It is a quantity of the same kind as "number of dominant components" in the upper left of Figure 9-2 of [P1], and [P1] showed the course in which the background at $N = 64$ falls from 4,096 to 512 (64 × 8). This figure is for $N = 8$, and shows that the 2 runs in which the seed was put only once (brown and purple) fall to 8 at $\tau \approx 350$, whereas the 6 runs in which it was added at every step stay at 64–512.

- **[Fact confirmed by runs]** In all 9 runs, the large cells after 40,000 steps number 64–512. There is no run that degenerated to 8 cells.
- **[Fact confirmed by runs]** The runs in which the seed was put only once at one place in the same table degenerate to 8 cells with $c \approx -2$ from $\tau = 352$ (seed 1) and $\tau = 360$ (seed 2), and do not move up to 5,000 steps (Section 8.1).

### 4.2 The course of the 3 runs with +ε at every step

- **$\varepsilon = 1/10000$**: At $s = 16$–$54$, $c$ moves from $-7.19$ to $-0.29$ (minimum on the way $-9.01$). The large cells become 512 at $s = 20$. After that $c$ approaches 0, and over the 34,728 steps of $s = 5273$–$40000$ the mean is $-0.0000076$ and the width is $4.7 \times 10^{-5}$. The width over the last 5,000 steps is $9.7 \times 10^{-6}$.
- **$\varepsilon = 1/640000$**: It moves from $-7.14$ to $-2.02$ at $s = 24$–$29$, and from $-1.97$ to $-7.97$ at $s = 517$–$540$. After that $c$ keeps rising, and is $-6.01$ at $s = 5000$, $-3.05$ at $s = 20000$, and $-1.65$ at $s = 40000$. It has not reached a constant value at 40,000 steps. The large cells number 169 at $s = 33500$, 120 at $s = 34000$, and 64 from $s = 37500$ (the plane $i = 0$).
- **$\varepsilon = 1/40960000$**: It moves from $-7.10$ to $-2.24$ at $s = 32$–$37$, and from $-2.18$ to $-0.30$ at $s = 169$–$171$. After that $c$ rises from $-0.3013$ ($s = 173$) to $-0.2954$ ($s = 40000$), by about 0.0001 per 670 steps.

![Figure 4-2: c of one Tri for the 9 runs with +ε at every step (N = 8, 512 bits, up to s = 40,000)](results/readout_n8_seed_on_every_cell_at_every_step_extend_to_40000_20261215.png)

**How to read Figure 4-2**: From the top, the starting point is the table, the 8-cell state (seed 1), and the 8-cell state (seed 2). Orange is $\varepsilon = 1/10000$, blue is $1/640000$, and green is $1/40960000$. The blue line in the top row is the run that keeps rising after it falls to $-7.97$ at $s = 517$–$540$. The green lines in the middle and bottom rows are the runs that stay at $c \approx -2$ with 8 cells (Section 4.3).

The figure that draws only the first 5,000 steps is at `results/readout_n8_seed_on_every_cell_at_every_step_20261215.png`.

### 4.3 From the states degenerated to 8 cells

**Table 4-2: $s = 40000$ of the runs in which a seed of constant sign was added at every step from the 8-cell states ($N = 8$, 512 bits). $c$ is the $c$ of one $\mathrm{Tri}$**

| Starting point | Sign | $\varepsilon$ | $c$ at $s = 40000$ | Large cells at the end |
|---|---|---|---|---|
| seed 1 | +ε | 1/10000 | $-0.032728778$ | 176 |
| seed 1 | −ε | 1/10000 | $-0.107624686$ | 152 |
| seed 1 | +ε | 1/640000 | $-0.002913148$ | 416 |
| seed 1 | −ε | 1/640000 | $-0.001845510$ | 440 |
| seed 1 | +ε | 1/40960000 | $-2.000015471$ | 8 |
| seed 1 | −ε | 1/40960000 | $-2.000029870$ | 8 |
| seed 2 | +ε | 1/10000 | $-0.000000249$ | 512 |
| seed 2 | −ε | 1/10000 | $-0.000000233$ | 512 |
| seed 2 | +ε | 1/640000 | $-0.005234435$ | 224 |
| seed 2 | −ε | 1/640000 | $-0.001591581$ | 412 |
| seed 2 | +ε | 1/40960000 | $-2.000001729$ | 8 |
| seed 2 | −ε | 1/40960000 | $-2.000038784$ | 8 |

- **[Fact confirmed by runs]** The 8 runs with seed sizes 1/10000 and 1/640000 spread again from 8 cells to 152–512 cells. $c$ left $-2$ and took values of $-0.11$–$0$.
- **[Fact confirmed by runs]** The step of the first jump is $s = 287$, $301$ for 1/10000, and $s = 4748$, $4817$ for 1/640000 (Table 3-1). When the seed was made 64 times thinner, the number of steps became about 16 times larger.
- **[Fact confirmed by runs]** The 4 runs with 1/40960000 remain at 8 cells during the 40,000 steps, and $c$ is within $4 \times 10^{-5}$ of $-2$.
- **[Fact confirmed by runs]** The 8 runs that spread again are products of three vectors at $s = 5000$ and $s = 40000$ (the share of the second singular value of the unfolding is $10^{-12}$ or less; the values at $s = 40000$ are in Table 4-4). Of the 8 runs, 6 do not enter the 2×2×2 space (Section 4.6) that the runs started from the table enter. The distinction of the pair of indices that the 8-cell state had selected remains. The contents are shown in Table 4-4 of Section 4.6.
- **[Unverified inference]** The expectation that it spreads also for 1/40960000 if the number of steps is extended is an inference that extends the above "64 times thinner gives about 16 times" as it is (about 76,000 steps). It has not been confirmed by runs.

### 4.4 Share of each pair, and the order of the difference between pairs (reproduction of Figure 2-2 of [P1])

Figure 2-2 of [P1] drew, for the run that makes the background at $N = 64$, the share $f_k$ of the sum of squares of the 3 pairs $\{2,3\}$, $\{4,5\}$, $\{6,7\}$ of the inner index (lower row), and the order of the difference between pairs $\log_{10}|f_p - f_q|$ (upper row). The difference starts from the order of the end of the mantissa ($10^{-154}$ at 512 bits), grows by a factor of about 3 at every step, reaches 1 at $\tau \approx 357$, and only 1 pair remains. This is how the background of [P1] is formed.

The same 2 quantities were read, by the same computation (reading all digits of the saved mantissa at 640 bits), for the $N = 8$ runs of this paper. They are divided by the pairs of the index $i$, and the pair $\{0,1\}$ is also drawn.

![Figure 4-3: Share f_k of each pair of the index i (lower row) and the order of the difference between pairs (upper row). The same quantities and the same arrangement as Figure 2-2 of [P1]](results/paper_seed_every_step_figures_20261215/fig4_3_pair_fractions.png)

**How to read Figure 4-3**: The leftmost column is the data of Figure 2-2 of [P1] (512 bits) itself. The 2nd column is the run in which seed 1 was put only once at $N = 8$. The 3rd and 4th columns are 2 runs with the seed at every step. The gray dashed line in the upper row is the order of the precision, $\log_{10} 2^{-512} = -154.1$. The horizontal axis is linear only in the leftmost column, and logarithmic in the others.

- **[Fact confirmed by runs]** The $N = 8$ run in which seed 1 was put only once follows the same course as $N = 64$ of [P1]. The difference between pairs grows as $10^{-155.9}$ at $\tau = 2$, $10^{-138.7}$ at $\tau = 57$, $10^{-108.2}$ at $\tau = 120$, $10^{-79.5}$ at $\tau = 180$, and $10^{-22.8}$ at $\tau = 300$ (from $\tau = 57$ on, about 0.48 orders per step $= \log_{10} 3$; the value at $\tau = 2$ is at the order of the end of the mantissa), reaches 1 at $\tau \approx 350$, and only 1 pair ($\{6,7\}$) remains. This is the degeneration to 8 cells.
- **[Fact confirmed by runs]** In the 2 runs with the seed at every step, the difference between pairs does not grow. At all 159 saved steps, the difference is $10^{-153.3}$ or less (for +ε at every step, $1/10000$, it is $10^{-154.0}$ or less, and at 51 of the 159 steps the 3 differences are exactly 0). During the 40,000 steps, it does not leave the order of the precision.
- **[Fact confirmed by runs]** The shares at $s = 40000$ for +ε at every step, $\varepsilon = 1/10000$, are $0.892857142857$ for the pair $\{0,1\}$ and $0.035714285714$ each for the other 3. They agree with $25/28$ and $1/28$ to double precision. The range of the pair $\{0,1\}$ for $s \ge 1000$ is $0.8929$–$0.9291$.
- **[Fact confirmed by runs]** For alternating, $\varepsilon = 1/640000$, the share of the pair $\{0,1\}$ moves between $0.357$ and $0.609$ for $s \ge 1000$, and at $s = 40000$ it is $0.397$, with $0.201$ each for the other 3. The differences of the 3 pairs are $10^{-153.3}$ or less during this time as well.
- **[Derived consequence]** $25/28$ and $1/28$ follow from the vector of the index $i$ being (component of index 0) : (each component of indices 1–7) $= 1 : -1/7$. Since the squares are $1 : 1/49$, the total is $1 + 7/49 = 56/49$, the pair $\{0,1\}$ is $1 + 1/49 = 50/49$, the other pairs are $2/49$ each, and the shares are $50/56 = 25/28$ and $2/56 = 1/28$. Where $1 : -1/7$ comes from is written in Section 4.6.

The background of [P1] was formed by the difference at the end of the mantissa growing by a factor of 3 at every step and 1 of the 3 pairs being selected. Under the rule of keeping adding the same seed to all cells, the difference that separates the pairs does not grow. The difference at the end of the mantissa itself grows by a factor of 3 also with the seed at every step, but it grows inside the 2×2×2 space and does not separate the pairs (Section 9.1). The 3 pairs remain equal for 40,000 steps, and the transition in which 1 is selected does not occur. The "does not degenerate" of this paper is seen in the upper row of Figure 4-3 as "the difference stays stuck to the order of the precision".

The columns for 256 bits and 1024 bits are shown in Figure 9-2 of Section 9.1, arranged by precision.

### 4.5 Arrangement of the large cells (counterpart of Figure 2-1 of [P1])

Figure 2-1 of [P1] showed, with a map, at which positions the background and the added state are at $\tau = 0$. Since this paper has no added state, a map of the same form is used to show where in the indices the large cells are.

![Figure 4-4: Arrangement of the large cells. On the plane of the indices (i, k), the size of the largest cell over j (upper row) and the number of large cells (lower row) are drawn](results/paper_seed_every_step_figures_20261215/fig4_4_cell_maps.png)

**How to read Figure 4-4**: From the left: the table ($\tau = 0$), no seed after 40,000 steps, $\tau = 5000$ with seed 1 put once, +ε at every step, $1/10000$, +ε at every step, $1/640000$, and alternating, $1/640000$ (the last 3 are at $s = 40000$). The color in the upper row is $\log_2$ relative to the largest cell. The character in each box is the $j$ of the largest cell at that $(i, k)$.

- **[Fact confirmed by runs]** The map of no seed after 40,000 steps is the same as the table at $\tau = 0$ (64 cells, one $j$ for each $(i, k)$).
- **[Fact confirmed by runs]** In the run in which seed 1 was put once, only the 4 places with $i, k \in \{6, 7\}$ remain (8 cells in total with $j \in \{0, 1\}$).
- **[Fact confirmed by runs]** For +ε at every step, $1/10000$, and alternating, $1/640000$, 8 cells are large at each of all 64 places, 512 cells in total. The largest cell is in the row $i = 0$, and $j = 0$ is the largest at each place.
- **[Fact confirmed by runs]** At $s = 40000$ of +ε at every step, $1/640000$, only the 64 cells of the row $i = 0$ are large. Of the 448 cells with $i > 0$, the 56 cells with $k = 0$ are smaller than the largest cell by 10.9 bits, and the 392 cells with $k > 0$ are smaller by 12.5 bits (from the ratio $-0.000519$ of the components of the vector of index $i$ and the ratio $-0.332$ of the components of the vector of index $k$; `results/readout_seed_every_step_singular_values_of_the_three_unfoldings_n8_n64_20261215_n8_first_vectors.tsv`). Since the criterion of a large cell is within 8 bits of the largest cell, the number 64 does not change. v1.1 wrote "the others are smaller by 12 bits or more".

The figure corresponding to the upper right and the lower row of Figure 9-2 of [P1] (the number of nonzero cells and the run time) is placed in Appendix C as Figure C-1.

### 4.6 What the remaining structure contains: the 2×2×2 space and the product of three vectors

That 512 large cells remain does not mean that the state has 512 independent numbers. The saved states were unfolded in three ways (an 8×64 matrix with index $i$ as the row and $(j, k)$ as the column; the same for $j$ and $k$), and the singular values were read. The product of three vectors $p_i q_j r_k$ has only one singular value in every unfolding. The octonion multiplication table has 8 equal singular values in every unfolding.

In addition, for each index, the space $W$ spanned by two vectors was taken: "index 0 of the real unit" and "the direction $u = (e_1 + \dots + e_7)/\sqrt{7}$ obtained by adding indices 1–7 of the imaginary units with equal weights". The share of the sum of squares of the state that lies outside $W \otimes W \otimes W$ (2×2×2, 8 dimensions) was read. The readout is done after the cells read with all digits are divided by the largest cell and converted to double precision, so the lower limit of the share is about $10^{-16}$.

![Figure 4-5: Share of the second singular value of the unfolding, and share outside the 2×2×2 space (512 bits)](results/readout_seed_every_step_singular_values_of_the_three_unfoldings_n8_n64_20261215.png)

**How to read Figure 4-5**: The left panel is the share of the square of the second singular value in the unfolding by index $i$. The closer it is to 0, the closer the state is to a product of three vectors. The right panel is the share of the sum of squares that lies outside $W \otimes W \otimes W$. Circles are $N = 8$, squares are $N = 64$. Dashed lines are no seed and the run in which the seed was put once. The horizontal axis is the step (logarithmic). The runs with −ε at every step and the runs started from the 8-cell states are also in the same figure (in the right panel, the lines whose share stays near 1 are 16 of the runs started from the 8-cell states. The 2 runs with ±ε, 1/10000 from the 8 cells of seed 2 go down to $7 \times 10^{-7}$). The left panel draws only the unfolding by index $i$. Seen by the largest of the 3 unfoldings, the judgment of being a product does not change (Section 4.7).

**Table 4-3: States at $s = 40000$ ($N = 8$, from the table, +ε at every step and alternating, 3 precisions)**

| Run | Precision | Share outside the space | Shares of the singular values of unfolding $i$ (first / second) | (Component at indices 1–7) ÷ (component at index 0) of the first vector: $i$ / $j$ / $k$ |
|---|---|---|---|---|
| No seed | 512 | 0.9375 | 1/8, eight times | – |
| Seed 1 put once ($\tau = 5000$) | 512 | 0.9727 | 0.5 / 0.5 | – |
| +ε, 1/10000 | 256 | $10^{-15}$ or less | 1 / $2.8 \times 10^{-18}$ | $-0.142857142857$ / $-0.776950786$ / $-0.142857142857$ |
| | 512 | $10^{-15}$ or less | 1 / $2.9 \times 10^{-18}$ | $-0.142857142857$ / $-0.776950921$ / $-0.142857142857$ |
| | 1024 | $10^{-15}$ or less | 1 / $1.4 \times 10^{-17}$ | $-0.142857142857$ / $-0.776950972$ / $-0.142857142857$ |
| +ε, 1/640000 | 256 | $10^{-15}$ or less | 1 / $7.4 \times 10^{-21}$ | $-0.0396$ / $-0.1779$ / $-0.2689$ |
| | 512 | $10^{-15}$ or less | 1 / $5.2 \times 10^{-21}$ | $-0.0005$ / $-0.9868$ / $-0.3324$ |
| | 1024 | $10^{-15}$ or less | 1 / $2.4 \times 10^{-23}$ | $-14.976$ / $0.4291$ / $0.4074$ |
| +ε, 1/40960000 | 256 | $10^{-15}$ or less | 1 / $2.3 \times 10^{-28}$ | $-0.2159$ / $-0.0016$ / $-0.0781$ |
| | 512 | $10^{-15}$ or less | 1 / $2.7 \times 10^{-28}$ | $-0.2164$ / $-0.0013$ / $-0.0777$ |
| | 1024 | $10^{-15}$ or less | 1 / $4.6 \times 10^{-28}$ | $-0.2164$ / $-0.0013$ / $-0.0777$ |
| Alternating, 1/10000 | 256 | $10^{-15}$ or less | 1 / $1.2 \times 10^{-18}$ | $0.6336$ / $0.3975$ / $2.0209$ |
| | 512 | $10^{-15}$ or less | 1 / $7.2 \times 10^{-10}$ | $0.1140$ / $0.0774$ / $-0.6095$ |
| | 1024 | $10^{-15}$ or less | 1 / $8.3 \times 10^{-14}$ | $0.3014$ / $0.3432$ / $-2.1391$ |
| Alternating, 1/640000 | 256 | $10^{-15}$ or less | 1 / $6.4 \times 10^{-19}$ | $-0.6573$ / $-3.1962$ / $0.1279$ |
| | 512 | $10^{-15}$ or less | **0.705 / 0.295** | (two components; the first is $-6.9615$ / $0.3846$ / $0.3844$) |
| | 1024 | $10^{-15}$ or less | 1 / $8.4 \times 10^{-24}$ | $0.4427$ / $0.3892$ / $23.4806$ |
| Alternating, 1/40960000 | 256 | $10^{-15}$ or less | 1 / $6.3 \times 10^{-26}$ | $-0.4918$ / $0.4037$ / $0.0738$ |
| | 512 | $10^{-15}$ or less | 1 / $3.5 \times 10^{-31}$ | $0.4611$ / $0.4925$ / $10.4802$ |
| | 1024 | $10^{-15}$ or less | 1 / $1.0 \times 10^{-25}$ | $0.1115$ / $0.4795$ / $-0.6011$ |

The numbers are taken from `results/readout_seed_every_step_singular_values_of_the_three_unfoldings_n8_n64_20261215.tsv` and `…_real_unit_and_sum_of_imaginary_units.tsv`. The differences among the components at indices 1–7 are at the lower limit of the readout ($10^{-14}$ or less) in every run.

**Table 4-4: States at $s = 40000$ ($N = 8$, 512 bits). The 3 runs from the table with −ε at every step, and the 18 runs started from the 8-cell states**

"Outside 3×3×3" is the share of the sum of squares that lies outside the space spanned by the 2 indices of the pair that the 8-cell state had selected and the equal sum of the remaining 6 indices. The pairs are: for the 8 cells of seed 1, $\{6,7\}$ for indices $i$ and $k$ and $\{0,1\}$ for index $j$; for the 8 cells of seed 2, $\{2,3\}$ for indices $i$ and $k$ and $\{0,1\}$ for index $j$.

| Starting point | Sign | $\varepsilon$ | Large cells | Outside 2×2×2 | Outside 3×3×3 | Shares of the singular values of unfolding $i$ (first / second) |
|---|---|---|---|---|---|---|
| table | −ε | 1/10000 | 448 | $10^{-15}$ or less | – | 1 / $5.8 \times 10^{-18}$ |
| table | −ε | 1/640000 | 512 | $10^{-14}$ or less | – | 1 / $6.0 \times 10^{-28}$ |
| table | −ε | 1/40960000 | 512 | $10^{-14}$ or less | – | 1 / $1.2 \times 10^{-30}$ |
| 8 cells (seed 1) | +ε | 1/10000 | 176 | 1.000 | $10^{-15}$ or less | 1 / $2.3 \times 10^{-19}$ |
| 8 cells (seed 1) | −ε | 1/10000 | 152 | 1.000 | $10^{-15}$ or less | 1 / $2.0 \times 10^{-18}$ |
| 8 cells (seed 1) | alternating | 1/10000 | 512 | 0.767 | $10^{-15}$ or less | 1 / $1.7 \times 10^{-14}$ |
| 8 cells (seed 1) | +ε | 1/640000 | 416 | 0.861 | $10^{-15}$ or less | 1 / $1.7 \times 10^{-22}$ |
| 8 cells (seed 1) | −ε | 1/640000 | 440 | 0.840 | $10^{-15}$ or less | 1 / $4.0 \times 10^{-22}$ |
| 8 cells (seed 1) | alternating | 1/640000 | 8 | 0.975 | $10^{-15}$ or less | 0.502 / 0.498 |
| 8 cells (seed 1) | +ε | 1/40960000 | 8 | 0.981 | $10^{-15}$ or less | 0.500 / 0.500 |
| 8 cells (seed 1) | −ε | 1/40960000 | 8 | 0.972 | $10^{-15}$ or less | 0.500 / 0.500 |
| 8 cells (seed 1) | alternating | 1/40960000 | 8 | 0.983 | $10^{-15}$ or less | 0.500 / 0.500 |
| 8 cells (seed 2) | +ε | 1/10000 | 512 | $6.8 \times 10^{-7}$ | $10^{-14}$ or less | 1 / $6.3 \times 10^{-31}$ |
| 8 cells (seed 2) | −ε | 1/10000 | 512 | $7.7 \times 10^{-7}$ | $10^{-14}$ or less | 1 / $3.2 \times 10^{-31}$ |
| 8 cells (seed 2) | alternating | 1/10000 | 56 | 0.953 | $10^{-15}$ or less | 1 / $3.0 \times 10^{-13}$ |
| 8 cells (seed 2) | +ε | 1/640000 | 224 | 0.899 | $10^{-15}$ or less | 1 / $8.2 \times 10^{-22}$ |
| 8 cells (seed 2) | −ε | 1/640000 | 412 | 0.838 | $10^{-15}$ or less | 1 / $3.0 \times 10^{-22}$ |
| 8 cells (seed 2) | alternating | 1/640000 | 8 | 0.983 | $10^{-15}$ or less | 0.520 / 0.480 |
| 8 cells (seed 2) | +ε | 1/40960000 | 8 | 1.000 | $10^{-15}$ or less | 0.501 / 0.499 |
| 8 cells (seed 2) | −ε | 1/40960000 | 8 | 0.993 | $10^{-15}$ or less | 0.500 / 0.500 |
| 8 cells (seed 2) | alternating | 1/40960000 | 8 | 0.996 | $10^{-15}$ or less | 0.500 / 0.500 |

The numbers are taken from the `.tsv` of the same readout, `…_real_unit_and_sum_of_imaginary_units.tsv`, `…_n8_runs_from_the_8_cell_states_3x3x3_space.tsv`, and `…_n8_first_vectors.tsv`. The numbers of large cells are the same as in Table 3-1, Table 4-1, and Table 4-2.

**[Fact confirmed by runs: runs started from the table]**

1. **All runs with the seed at every step started from the table enter the 2×2×2 space.** The 6 runs with +ε and alternating started from the table at $N = 8$ (512 bits) have a share of 0.0002–0.94 outside the space at $s = 20$, and all are $10^{-15}$ or less at $s = 60$ (the lower limit of the double-precision readout. Read with all saved digits, $10^{-304}$–$10^{-307}$. Section 4.7). The states at $s = 40000$ at 256 bits and 1024 bits are the same. For the 3 runs with −ε (512 bits), the double-precision readout read the states at $s = 5000$ and $s = 40000$, and the readout with all saved digits read the saved states from $s = 20$ to $s = 40000$. The runs with −ε of 1/640000 and 1/40960000 are still outside the space at $s = 20$ (share outside 0.93), and in all 3 runs the share outside is of the order of $10^{-305}$ at $s = 60$ (Table 4-6, Section 4.7). Indices 1–7 of the imaginary units have the same value and cannot be distinguished.
2. **The 512 cells are large because these 8 numbers are seen in the basis of 512 cells.** The numbers that determine the state are 2 for each index, 2×2×2 = 8 in total. The structure of the multiplication among imaginary units in the octonion multiplication table does not remain.
3. **The runs with constant sign become a product of three vectors inside that space.** The share of the second singular value is $10^{-14}$ or less from $s = 60$ for +ε with 1/10000, $10^{-17}$ or less from $s = 1000$ for 1/640000 and 1/40960000, and $10^{-17}$ or less at $s = 5000$ and $s = 40000$ for the 3 runs with −ε.
4. **The destination of +ε, 1/10000 is the same vector at the 3 precisions. For −ε, 1/10000 too, indices $i$ and $k$ arrive at the same direction.** The vectors of indices $i$ and $k$ are (component at index 0) : (each component at indices 1–7) $= 1 : -1/7$ ($-0.142857142857$). The vector of index $j$ is $1 : -0.77695$ for +ε and $1 : 450.66$ for −ε (the component at index 0 is small; for this reason the large cells of −ε are $512 - 64 = 448$).
5. **Among the alternating runs, only 1/640000 at 512 bits keeps two components at 40,000 steps.** The shares of the singular values are 0.501 / 0.499 at $s = 1000$, 0.526 / 0.474 at $s = 20000$, and 0.705 / 0.295 at $s = 40000$ (unfoldings by indices $i$ and $k$; the unfolding by index $j$ is 0.99993 / 0.00007). For 1/10000 at 512 bits the second is $10^{-11}$–$10^{-9}$ from $s = 5000$, and for 1/40960000 it is $10^{-31}$ from $s = 10000$. The 6 alternating runs at 256 bits and 1024 bits are all products of three vectors at $s = 40000$.
6. **The 8 cells reached when the seed is put once are not a product of three vectors.** Two equal singular values remain in the unfoldings by indices $i$ and $k$ (0.5 / 0.5). This state lies outside $W \otimes W \otimes W$ (share outside 0.973).

**[Fact confirmed by runs: runs started from the 8-cell states]**

7. **The 18 runs started from the 8-cell states stay inside the 3×3×3 space.** The share outside the space is $6 \times 10^{-15}$ or less in all of the 36 states at $s = 5000$ and $s = 40000$ (the lower limit of the double-precision readout). Read with all saved digits, it is exactly 0 in all of the 36 states (Section 4.7). The differences among the components of the first vector at the remaining 6 indices are $2 \times 10^{-15}$ or less.
8. **Many of them do not enter the 2×2×2 space.** For 16 of the 18 runs, the share outside 2×2×2 is 0.77–1.00 at $s = 40000$. The 2 indices of the pair that the 8-cell state had selected keep values different from the other 6 indices. For example, at $s = 40000$ of +ε, 1/10000 from the 8 cells of seed 1, the vector of index $i$ is (each component at indices 0–5, index 6, index 7) $= (-0.014694, -0.911835, 1)$, that of index $k$ is $(-0.014694, 1, -0.911835)$, and that of index $j$ is (index 0, index 1, each component at indices 2–7) $= (-0.171278, 0.148186, 1)$.
9. **Only the 2 runs with ±ε, 1/10000 from the 8 cells of seed 2 also enter the 2×2×2 space (share outside $7 \times 10^{-7}$).** The three vectors of these 2 runs have 8 nearly equal components (ratio of the smallest to the largest 0.9984–1). They are states close to the direction of the seed itself (all components equal). The $c$ of one $\mathrm{Tri}$ is $-2.5 \times 10^{-7}$ and $-2.3 \times 10^{-7}$. The $c$ of one step in Table 3-1 is positive (0.00087–0.00174 for +ε) because the state is close to the seed direction and adding the seed directly increases the size (the difference between the two $c$ is 3 times the change of the size caused by adding the seed. Section 2.5).
10. **The runs that spread again become products, and the runs that stay at 8 cells stay with two components.** The 8 runs with constant sign at 1/10000 and 1/640000 and the 2 alternating runs at 1/10000 are products of three vectors at $s = 40000$ (the share of the second singular value is $10^{-12}$ or less). The 2 alternating runs at 1/10000 still had two components at $s = 5000$ (shares 0.618 / 0.382 and 0.809 / 0.191) and became products by $s = 40000$. The 8 runs that remained at 8 cells (alternating at 1/640000, and all of 1/40960000) stay with two components around 0.50 / 0.50.

**[Derived consequence: a space that cannot be left]**

On the right-hand side of Eq. (1), the free indices $i$, $j$, $k$ are each an index of one factor ($i$ is the first of $T_{ipq}$, $j$ is the second of $T_{qjr}$, $k$ is the third of $T_{rpk}$). Therefore, if subspaces $U_1$, $U_2$, $U_3$ are taken for the respective indices and the state lies inside $U_1 \otimes U_2 \otimes U_3$, the result of applying $\mathrm{Tri}$ also lies inside the same $U_1 \otimes U_2 \otimes U_3$. If the seed (the same value in all cells) lies inside the same space, adding the seed does not take the state out. **A product of subspaces that contain the seed direction (the vector with all components equal) cannot be left once it is entered.**

- $W \otimes W \otimes W$ (2×2×2) satisfies this condition. The vector with all components equal is $e_0 + \sqrt{7}\, u$, which lies inside $W$.
- The 3×3×3 space of the 8-cell states also satisfies this condition. The space spanned by the 2 indices of the pair and the equal sum of the remaining 6 indices contains the vector with all components equal. The 8-cell states lie inside this space with all saved digits (the share outside 3×3×3 at $s = 0$ is exactly 0. Section 4.7). Because the starting point lies inside this space, the runs started from the 8-cell states cannot leave this space. Fact 7 agrees with this consequence. However, this space contains the vector with all components equal, so staying inside the space does not guarantee that the 2 indices of the pair keep values different from the other 6 indices. Whether the distinction of the pair remains is a fact of the runs: it remains in 16 runs and almost disappears in 2 runs (Facts 8 and 9).

This argument says only that "once inside it cannot leave" the space. That the runs started from the table "enter" the 2×2×2 space (Fact 1) does not follow from it. The octonion multiplication table lies outside $W \otimes W \otimes W$ (share outside 0.9375), and the runs are pulled into that space by step 60. This is a fact of the runs.

**[Unverified inference]** As the reason for being pulled in, we have the following outlook. The component that remains as the table becomes relatively smaller at a rate of $c = -a = -6.83$ per step. The component inside $W \otimes W \otimes W$ born from the seed has $c$ of 0 to $-2$, and becomes smaller far more slowly. In a few tens of steps, the component of the table is overtaken by the component inside the space. $\mathrm{Tri}$ is cubic and the two components mix with each other, so this outlook has not been shown by a formula. It can be checked by reading the share outside the space at every step. In this paper it was read only at step 20 and step 60.

The contractions of Eq. (1) are made between first and third indices ($q$ and $r$) and between second indices ($p$). For this reason, the operation of applying the same orthogonal transformation $O$ to indices $i$ and $k$ and another orthogonal transformation $O'$ to index $j$ commutes with $\mathrm{Tri}$:

$$
T'_{ijk} = \sum_{a,b,c} O_{ia}\, O'_{jb}\, O_{kc}\, T_{abc} \quad\Longrightarrow\quad \mathrm{Tri}(T') = \mathrm{Tri}(T)' \tag{3}
$$

That in the 8-cell states the pair for indices $i$ and $k$ and the pair for index $j$ are selected separately ($\{6,7\}$ and $\{0,1\}$ for seed 1) agrees with the form of this symmetry. Eq. (3) is not used in the derivation above. It is recorded as a symmetry that $\mathrm{Tri}$ has.

**[Derived consequence: $c$ of a product state, and $1 : -1/7$]**

When $\mathrm{Tri}$ is applied once to a product of three vectors $T_{ijk} = p_i q_j r_k$, it becomes

$$
\mathrm{Tri}(T)_{ijk} = (q \cdot q)\,(p \cdot r)^2\; p_i q_j r_k \tag{4}
$$

and the direction does not change. The sum of squares is multiplied by $(q \cdot q)^2 (p \cdot r)^4$, so

$$
c = \log_2 \frac{(p \cdot r)^4}{|p|^4\, |r|^4} = 4 \log_2 |\cos\theta| \tag{5}
$$

($\theta$ is the angle between $p$ and $r$). $q$ does not enter $c$. When $p$ and $r$ are parallel, $c = 0$.

The space $W$ is 2-dimensional, and inside it there is only one direction orthogonal to the seed direction (the vector with all components equal, $(1, 1, \dots, 1)$). If the component at index 0 is set to 1, each component at indices 1–7 is $-1/7$ ($1 + 7 \times (-1/7) = 0$). The $1 : -1/7$ of Fact 4 is this direction. The destinations of +ε, 1/10000 and −ε, 1/10000 are states in which the vectors of indices $i$ and $k$ are orthogonal to the seed direction and parallel to each other, so that $c = 0$. In the destination of +ε, 1/10000 from the 8 cells of seed 1 (Fact 8) too, the sum of the components of the vector of index $i$ is $6 \times (-0.014694) - 0.911835 + 1 = 0.000001$, and the vector is orthogonal to the seed direction.

**Table 4-5: $c$ of Eq. (5) and $c$ of the runs (of one $\mathrm{Tri}$, $s = 40000$, $N = 8$, 512 bits)**

| Starting point | Sign | $\varepsilon$ | Share of the second singular value | $\lvert\cos\theta\rvert$ | $c$ of Eq. (5) | $c$ of the run | Difference |
|---|---|---|---|---|---|---|---|
| table | +ε | 1/10000 | $2.9 \times 10^{-18}$ | 1.000000000 | $0.000000000$ | $-0.000006190$ | $6.2 \times 10^{-6}$ |
| table | +ε | 1/640000 | $5.2 \times 10^{-21}$ | 0.751813455 | $-1.646213443$ | $-1.646277162$ | $6.4 \times 10^{-5}$ |
| table | +ε | 1/40960000 | $2.7 \times 10^{-28}$ | 0.950095672 | $-0.295421192$ | $-0.295424094$ | $2.9 \times 10^{-6}$ |
| table | −ε | 1/10000 | $5.8 \times 10^{-18}$ | 1.000000000 | $0.000000000$ | $-0.000007775$ | $7.8 \times 10^{-6}$ |
| table | −ε | 1/640000 | $6.0 \times 10^{-28}$ | 0.992533238 | $-0.043250716$ | $-0.043250643$ | $-7.3 \times 10^{-8}$ |
| table | −ε | 1/40960000 | $1.2 \times 10^{-30}$ | 0.492054983 | $-4.092434242$ | $-4.092437635$ | $3.4 \times 10^{-6}$ |
| table | alternating | 1/10000 | $7.2 \times 10^{-10}$ | 0.259181411 | $-7.791863393$ | $-7.718388009$ | $-7.3 \times 10^{-2}$ |
| table | alternating | 1/640000 | 0.295 (not a product) | – | – | $-2.243744845$ | the formula does not apply |
| table | alternating | 1/40960000 | $3.5 \times 10^{-31}$ | 0.795698730 | $-1.318823196$ | $-1.318825192$ | $2.0 \times 10^{-6}$ |
| 8 cells (seed 1) | +ε | 1/10000 | $2.3 \times 10^{-19}$ | 0.994345058 | $-0.032726049$ | $-0.032728778$ | $2.7 \times 10^{-6}$ |
| 8 cells (seed 1) | −ε | 1/10000 | $2.0 \times 10^{-18}$ | 0.981523856 | $-0.107619047$ | $-0.107624686$ | $5.6 \times 10^{-6}$ |
| 8 cells (seed 1) | alternating | 1/10000 | $1.7 \times 10^{-14}$ | 0.391221731 | $-5.415766342$ | $-5.427847124$ | $1.2 \times 10^{-2}$ |
| 8 cells (seed 1) | +ε | 1/640000 | $1.7 \times 10^{-22}$ | 0.999495333 | $-0.002913059$ | $-0.002913148$ | $9.0 \times 10^{-8}$ |
| 8 cells (seed 1) | −ε | 1/640000 | $4.0 \times 10^{-22}$ | 0.999680242 | $-0.001845546$ | $-0.001845510$ | $-3.6 \times 10^{-8}$ |
| 8 cells (seed 2) | +ε | 1/10000 | $6.3 \times 10^{-31}$ | 0.999999957 | $-0.000000249$ | $-0.000000249$ | $1.6 \times 10^{-10}$ |
| 8 cells (seed 2) | −ε | 1/10000 | $3.2 \times 10^{-31}$ | 0.999999960 | $-0.000000233$ | $-0.000000233$ | $1.7 \times 10^{-10}$ |
| 8 cells (seed 2) | alternating | 1/10000 | $3.0 \times 10^{-13}$ | 0.973266599 | $-0.156372200$ | $-0.156380620$ | $8.4 \times 10^{-6}$ |
| 8 cells (seed 2) | +ε | 1/640000 | $8.2 \times 10^{-22}$ | 0.999093353 | $-0.005234433$ | $-0.005234435$ | $1.3 \times 10^{-9}$ |
| 8 cells (seed 2) | −ε | 1/640000 | $3.0 \times 10^{-22}$ | 0.999724242 | $-0.001591561$ | $-0.001591581$ | $2.0 \times 10^{-8}$ |

The numbers are taken from `results/readout_seed_every_step_c_and_pair_shares_from_the_three_vectors_n8_n64_20261216.tsv`. The same file also has the rows of the 12 runs at 256 bits and 1024 bits (from the table, +ε and alternating) and of the 8 runs that remained at 8 cells (they are not products, so the formula does not apply).

**[Fact confirmed by runs: agreement of Eq. (5) with the runs]**

11. **In the 20 runs with constant sign that became products (14 runs at 512 bits, 6 runs at 256 and 1024 bits), the difference between the $c$ of Eq. (5) and the $c$ of the run is $6.4 \times 10^{-5}$ or less.** The difference for the 6 runs at 256 and 1024 bits is $1.0 \times 10^{-5}$ or less.
12. **In the 10 alternating runs that became products, the difference is $7.3 \times 10^{-2}$ or less.** The difference exceeds $10^{-3}$ in 3 runs: 1/10000 from the table at 512 bits ($-0.073$, $\lvert\cos\theta\rvert = 0.259$), 1/10000 from the 8 cells of seed 1 ($0.012$, $0.391$), and 1/10000 from the table at 1024 bits ($-0.0054$, $0.478$). The other 7 runs are $8 \times 10^{-4}$ or less.

The vectors that were read are those of the saved state (before the seed of that step is added). The $c$ of the run is measured from the state after the seed is added. This difference was checked directly from the saved states (no run was added). For the state $x$ at $s = 40000$ and for the state $x' = x + \sigma\varepsilon$ obtained by adding the seed to it, the $c$ obtained directly by computing $\mathrm{Tri}$ once was compared with the $c$ of Eq. (5).

13. **For the state $x$ before the seed is added, Eq. (5) agrees with the direct computation.** Of the 30 runs that became products, in the 26 runs whose share of the second singular value is $10^{-16}$ or less, the difference is $4.8 \times 10^{-9}$ or less ($7.5 \times 10^{-11}$ or less for the 20 runs with constant sign). The remaining 4 runs are all alternating at 1/10000, a share of the second singular value of $7.2 \times 10^{-10}$–$1.7 \times 10^{-14}$ remains, and the difference is $3.2 \times 10^{-4}$–$2.4 \times 10^{-10}$. The state departs from the formula by as much as it departs from a product.
14. **When the seed is added, the state departs slightly from a product.** The share of the second singular value of $x'$ is $2.7 \times 10^{-6}$ or less for $\varepsilon = 1/10000$, $1.1 \times 10^{-9}$ or less for $1/640000$, and $7.3 \times 10^{-13}$ or less for $1/40960000$. For $x'$, the difference between Eq. (5) and the direct computation is $2.5 \times 10^{-5}$ or less in the 20 runs with constant sign and $3.0 \times 10^{-2}$ or less in the 10 alternating runs. The difference exceeds $10^{-4}$ in 4 alternating runs, all of which have $c$ deeper than $-4$ (1/10000 at 512 bits is $3.0 \times 10^{-2}$, 1/10000 from the 8 cells of seed 1 is $3.8 \times 10^{-3}$, 1/10000 at 1024 bits is $1.9 \times 10^{-3}$, and 1/640000 at 256 bits is $2.8 \times 10^{-4}$).
15. **The differences of Facts 11 and 12 are of the same order as this departure.** The $c$ of the run is a quantity measured on the state after the seed is added, and that state is not a product. Eq. (5) is a formula for product states. The $c$ of the run is the value for the state one step earlier, so it is not the same number as the $c$ of $x'(40000)$ computed directly here. It was confirmed that the orders agree.

The numbers are taken from `results/readout_seed_every_step_vectors_after_the_seed_and_growth_of_differences_between_precisions_n8_20261216_A.tsv`.

Eq. (5) holds, for the state before the seed is added, down to the digits of the readout. The runs with the seed at every step repeat, at every step, "product state → the seed is added and the state departs slightly from a product → $\mathrm{Tri}$ returns it to a product".

**[Derived consequence: in a product state orthogonal to the seed direction, the seed acts only through its cube]**

Suppose that in a product state $A_{ijk} = p_i q_j r_k$, both $p$ and $r$ are orthogonal to the seed direction (the sum of the components is 0). Writing the seed as $S_{ijk} = e$ (the same value in all cells),

$$
\mathrm{Tri}(A + S) = \mathrm{Tri}(A) + N^3 e^3\, \mathbf{1} \tag{6}
$$

holds ($\mathbf{1}$ is the array with all cells equal to 1; for $N = 8$, $N^3 = 512$). The reason lies in the form of the contractions of Eq. (1). The third index of the first factor is contracted with the first index of the second factor, and the third index of the second factor is contracted with the first index of the third factor. When $A$ and $S$ enter adjacent factors, the sum of the components of $r$ or the sum of the components of $p$ appears as a multiplier, and the term becomes 0. In each of the 6 terms in which $A$ and $S$ enter the three factors mixed, $A$ and $S$ are adjacent in at least one place, so all of them are 0. What remains is only $\mathrm{Tri}(A)$ and $\mathrm{Tri}(S) = N^3 e^3\, \mathbf{1}$.

Therefore, even if the seed is added to this state, the output of $\mathrm{Tri}$ is only a constant multiple of the original product plus a uniform component of order $\varepsilon^3$. The seed does not move the direction of the product. The inner product of $A$ and $S$ is $\sum_{ijk} A_{ijk} S_{ijk} = e\,(\sum_i p_i)(\sum_j q_j)(\sum_k r_k) = 0$ (the sums of the components of $p$ and of $r$ are 0), so the sum of squares of the state after the seed is added is $|A + S|^2 = |A|^2 + |S|^2$. The $c$ of one $\mathrm{Tri}$ goes down from the value of Eq. (5) by the amount by which the seed increases the sum of squares, and, apart from the $\varepsilon^3$ term, it is

$$
c = 4 \log_2 |\cos\theta| - 3 \log_2\!\left(1 + \frac{|S|^2}{|A|^2}\right)
$$

($\theta$ is the angle between $p$ and $r$; $|\cdot|^2$ is the sum of squares). If $p$ and $r$ are parallel, the first term is 0, and $c$ is close to 0 down to the order of the square of the size of the seed.

**[Fact confirmed by runs: Eq. (6)]**

16. **6 runs are in states that satisfy the condition of Eq. (6).** In the states at $s = 40000$ of the 6 runs, from the table with +ε, 1/10000 (3 precisions), from the table with −ε, 1/10000, and from the 8 cells of seed 1 with ±ε, 1/10000, the cosine between the vectors of indices $i$ and $k$ and the seed direction is $6.1 \times 10^{-13}$ or less. The size of the terms in which $A$ and $S$ are mixed is $2.8 \times 10^{-14}$ or less of $\mathrm{Tri}(A)$, which is the lower limit of the double-precision readout. Here the size of the seed is $7.4 \times 10^{-4}$–$1.5 \times 10^{-3}$ of the state, and the $\varepsilon^3$ term is $4.1 \times 10^{-10}$–$3.1 \times 10^{-9}$ of $\mathrm{Tri}(A)$. For +ε, 1/10000 from the table (512 bits), the size of the seed is $1.336 \times 10^{-3}$ of the state, the $c$ of the formula above is $-7.73 \times 10^{-6}$, and the $c$ computed directly from the state with the seed added is $-7.728 \times 10^{-6}$ (the $c$ of the run in Table 4-5, $-6.19 \times 10^{-6}$, is the value for the state one step earlier). Of the 6 runs, in the 4 runs from the table $p$ and $r$ are parallel and $c$ has settled to 0. In the 2 runs from the 8 cells of seed 1, the cosine between $p$ and $r$ is 0.994 (+ε) and 0.982 (−ε), and $c$ is $-0.033$ and $-0.108$.
17. **The other 24 product runs do not satisfy this condition.** The cosine between the vectors of indices $i$ and $k$ and the seed direction is 0.16 or more, and the mixed terms are $4.1 \times 10^{-8}$–$1.1 \times 10^{-2}$ of $\mathrm{Tri}(A)$. The seed moves the direction of the product at every step.

The numbers are taken from `results/readout_seed_every_step_direction_of_differences_between_precisions_and_seed_orthogonal_product_states_n8_20261216_D.tsv`.

Eq. (6) shows that a product state in which $p$ and $r$ are orthogonal to the seed direction is a state that does not change the direction of the product even when it receives the seed at every step. If $p$ and $r$ are parallel, $c$ settles to 0. The reason why the runs arrive at this state does not follow from it ("numbers without an explanation" below).

**Numbers without an explanation**: The following numbers are values read from the runs and have not been derived from a formula.

- The ratio $-0.77695$ of the vector of index $j$ for +ε, 1/10000 (the same to 6 digits at the 3 precisions), and $450.66$ for −ε, 1/10000. By Eq. (5), $q$ does not enter $c$, so the condition $c = 0$ does not determine $q$.
- The $\lvert\cos\theta\rvert$ of the runs in which $c$ settles to a constant negative value (such as 0.9501 for +ε, 1/40960000).
- The coefficient of index $j$ for alternating at $N = 64$ (Section 7).
- That the difference at the end of the mantissa grows by a factor of 3 per step (Section 4.4, Section 9.1; the slope is 1.57–1.63 bits/step). It is the same number as the factor of 3 per step by which the phase difference grows before the fall to 8 cells (Section 8.2, Figure 8-4), but the factor of 3 has not been derived from a formula.
- The reason why the runs of +ε, 1/10000 and −ε, 1/10000 arrive at a state orthogonal to the seed direction (a state that satisfies the condition of Eq. (6)). That this state does not change its form even when it receives the seed follows from Eq. (6). That the runs are pulled into it is a fact of the runs.

**Reading:** The rule of the seed at every step adds the same value to all cells. This seed itself is a product of three vectors that treats indices 0–7 equally. The result of the runs started from the table shows that, under this seed, no distinction can be kept beyond the one by which the octonion table divides the 8 indices into "1 real unit" and "7 imaginary units treated equally". The result of the runs started from the 8-cell states shows that the distinction that the starting state has (the selected pair) remains as long as the seed does not destroy it. The remaining 2×2×2 lies in a space different from the 2×2×2 (8 cells) reached when the seed is put once. When a state obtained with the seed at every step is used as a background, the background started from the table has 8 numbers, not 512. In a state that has become a product of three vectors, as in the runs with constant sign, there are still fewer. There are 3 directions (ratios) of the three 2-dimensional vectors and 1 overall size, so the numbers that determine the state are 4. What determines $c$ is the directions of only 2 of those vectors.

---

### 4.7 Reading again with all saved digits (v1.1)

The "share outside the space" of Section 4.6 was obtained after converting the state to double precision, so its lower limit was around $10^{-14}$. To see whether a component outside the space is growing below this limit, we read the states again using all the saved digits. The projection is computed at a precision of 4096 bits and is not converted to double precision. The division is only inside the readout.

**Table 4-6: Share of the sum of squares outside the space (readout with all saved digits)**

| Run | Space | Share outside |
|---|---|---|
| From the table, at every step on all 512 cells, 512 bits, 9 runs | 2×2×2 | $10^{-298}$–$10^{-307}$ from $s = 60$ to $s = 40000$ (exactly 0 at $s = 30000$ and $40000$ of +ε, 1/10000) |
| Same, 256 bits (6 runs of +ε and alternating, $s = 40000$) | 2×2×2 | $10^{-144.6}$–$10^{-152.3}$ |
| Same, 1024 bits (6 runs of +ε and alternating, $s = 40000$) | 2×2×2 | $10^{-606.7}$–$10^{-613.5}$ |
| From the 8-cell states, 18 runs ($s = 0$, $5000$, $40000$) | 3×3×3 | Exactly 0 in all of the 54 states |
| $N = 64$, +ε, 1/10000 | 4×4×4 | $10^{-7.0}$ at $s = 20$, $10^{-305.9}$ at $s = 30$, $10^{-307.0}$ at $s = 400$ |
| $N = 64$, alternating, 1/10000 | 4×4×4 | $10^{-117.1}$ at $s = 30$, $10^{-304.6}$ from $s = 60$ to $s = 400$ |

- **[Fact confirmed by runs]** The share outside 2×2×2 of the runs started from the table is at the end of the digits of the mantissa (the 576 bits actually held for the 512-bit setting correspond to $10^{-347}$ for the square. The share is 40–50 digits above that. The 320 and 1088 bits actually held for the 256-bit and 1024-bit settings correspond to $10^{-193}$ and $10^{-655}$ for the square, and the shares $10^{-144}$ and $10^{-606}$ are both about 49 digits above them). The differences among the indices of the imaginary units are not growing below the lower limit of double precision either. In the 3 alternating runs it rises by 2–3 digits during the 40,000 steps (1.7 digits for 1/10000; from $10^{-305.6}$ to $10^{-302.6}$ for 1/640000), but stays at the end of the digits.
- **[Fact confirmed by runs]** The share outside 3×3×3 of the runs started from the 8-cell states is exactly 0. This is as the consequence "cannot leave" of Section 4.6 says, and the truncation does not create a component outside the space either (the components at the remaining 6 indices receive the same operations in the same order, so they stay equal bit for bit **[Unverified inference: this has not been checked down to the order of the summation]**).
- **[Fact confirmed by runs]** The share outside 4×4×4 for $N = 64$ is $10^{-305}$–$10^{-307}$ from step 30 (step 60 for alternating) to step 400, and is not growing. The move of Section 8.3, in which the difference at the end grows by about 0.29 bits per step in $O_8 \otimes O_8$ with no seed, has not appeared outside 4×4×4 in the runs with the seed at every step during the 400 steps.
- **[Fact confirmed by runs]** The judgment of being a product (the share of the second singular value) was looked at again by the largest of the 3 unfoldings, not only by the unfolding by index $i$. Of the 32 runs whose share is smaller than $10^{-9}$ in the unfolding by index $i$, the largest of the 3 is $10^{-9}$ or more only in 1 run, alternating, 1/10000 at 512 bits ($7.2 \times 10^{-10}$ for index $i$, $1.3 \times 10^{-9}$ for index $j$). The judgment of being a product does not change.

Source: `results/readout_seed_every_step_share_outside_the_invariant_spaces_with_all_saved_digits_n8_n64_20261217.txt`, `results/readout_seed_every_step_second_singular_value_share_largest_of_the_three_unfoldings_20261217.txt`

## 5. What changes when the sign of the seed is changed

### 5.1 +ε and −ε

As Table 4-1 and Table 4-2 show, if the sign is constant, the state does not degenerate to 8 cells, with +ε or with −ε. The value of $c$ at which the run settles and the number of remaining cells differ with the sign (for example, from the table with 1/640000, +ε gives $-1.65$ and 64 cells, and −ε gives $-0.043$ and 512 cells).

![Figure 5-1: c of one Tri for −ε at every step (left column) and alternating (right column) (N = 8, 512 bits, up to s = 40,000)](results/readout_n8_seed_on_every_cell_at_every_step_minus_and_alternating_20261215.png)

**How to read Figure 5-1**: The left column is −ε at every step, and the right column is alternating (the first is +). From top to bottom, the starting point is the table, the 8-cell state (seed 1), and the 8-cell state (seed 2). Orange is $\varepsilon = 1/10000$, blue is $1/640000$, and green is $1/40960000$. The left column goes toward one value, as in Figure 4-2. The blue curve at the upper right is the run that keeps moving with a width near $-2$ (Section 5.2).

### 5.2 Alternating

**Table 5-1: The 3 runs from the table with the sign swapped at every step ($N = 8$, 512 bits). $c$ is the $c$ of one $\mathrm{Tri}$. The count of jumps was counted with the $c$ of one step**

| $\varepsilon$ | $c$: $s = 100$ / $1000$ / $5000$ / $10000$ / $20000$ / $30000$ / $40000$ | Range of $c$ in the last 5,000 steps (width) | Count of jumps (Table 3-1) |
|---|---|---|---|
| 1/10000 | $-2.001$ / $-2.016$ / $-4.019$ / $-4.094$ / $-4.910$ / $-5.528$ / $-7.718$ | $[-8.602, -7.393]$ (1.21) | 7 |
| 1/640000 | $-2.000$ / $-2.000$ / $-2.000$ / $-2.028$ / $-1.999$ / $-1.944$ / $-2.244$ | $[-3.006, -1.846]$ (1.16) | 7,845 |
| 1/40960000 | $-2.001$ / $-2.001$ / $-2.001$ / $-1.319$ / $-1.319$ / $-1.319$ / $-1.319$ | $[-1.318826, -1.318818]$ ($8.6 \times 10^{-6}$) | 1,279 |

- **[Fact confirmed by runs]** In the run with 1/640000, $c$ stays near $-2$ and yet jumps 7,845 times during the 40,000 steps, and in the last 5,000 steps it still moves between $-3.0$ and $-1.8$. There are 6 constant intervals, but the run does not stop at any of them. Besides the steps with 512 large cells, there are steps with 498, 414, and 169, and there are 25 saved steps at which the number changed. From $s = 39000$ the number is 512.
- **[Fact confirmed by runs]** In the run with 1/10000, $c$ keeps going down and has not reached a constant value at 40,000 steps. The number of large cells is 512.
- **[Fact confirmed by runs]** In the run with 1/40960000, $c$ moves from $-2.001$ to $-1.319$ between $s = 5000$ and $10000$, and after that it is constant with a width of $10^{-5}$. The number of large cells is 512.
- **[Fact confirmed by runs]** In the runs in which the seed was added with alternating sign from the 8-cell state, the 8 cells break when $\varepsilon$ is 1/10000 (seed 1 from $s = 1237$, minimum of $c$ $-23.02$, 512 cells at the end; seed 2 from $s = 2814$, 56 cells at the end), and when $\varepsilon$ is 1/640000 or 1/40960000 the state stays at 8 cells with $c \approx -2$ for the 40,000 steps (Table 3-1).

In the runs with constant sign, $c$ goes toward one value (Section 4). Among the alternating runs, the run with 1/640000 does not go toward one value at 512 bits and keeps moving back and forth nearby. Of the 9 runs at 512 bits started from the table, this is the only one that is not a product of three vectors at step 40,000 (Section 4.6).

**[Fact confirmed by runs]** This moving back and forth is a property of the 512-bit run. In the 1024-bit run under the same conditions, the $c$ of one step in the last 5,000 steps stays within $[-1.5018, -1.5007]$, and in the 256-bit run it stays within $[-9.453, -9.426]$ (Table 9-1). At all 3 precisions the number of large cells is 512, and the state has not degenerated. The value of $c$ of the alternating runs differs for each precision (Section 9).

---

## 6. What causes the development

### 6.1 Rounding alone does not move the state

The rule of adding the seed at every step contains two actions. One is adding the same component to all cells, and the other is putting nonzero values outside the 64 cells of the table (448 cells). From the view that places the resolution on the readout side [Res], the question is whether lowering the resolution itself causes development. So we compared with a rule that only lowers the resolution (Section 2.6).

- **[Fact confirmed by runs]** From the table, in all 3 runs with grid steps 1/10000, 1/640000, and 1/40960000, $c = -6.830074998558$ with a width of $7.1 \times 10^{-15}$ during the 40,000 steps, and the number of large cells stays at 64. The change in magnitude due to rounding is $10^{-4}$–$10^{-8}$ per step. Even so, the table does not move.
- **[Fact confirmed by runs]** In the runs with the rounding rule from the 8-cell state, the state stays at 8 cells with $c \approx -2.0000$–$-2.0002$.

Source: `results/readout_n8_round_every_cell_to_grid_at_every_step_20261215.txt`

![Figure 6-1: The rule that rounds all cells to the same grid step at every step (N = 8, 512 bits, up to s = 40,000)](results/readout_n8_round_every_cell_to_grid_at_every_step_20261215.png)

**How to read Figure 6-1**: The top row is from the table. All 3 runs overlap at $c = -6.830074998558$, and the ticks of the vertical axis are in steps of $10^{-12}$. The middle and bottom rows are from the 8-cell state. The grid step $1/10000$ (orange) moves between $-2.0000$ and $-2.00025$, but the state stays at 8 cells. In the runs in which the seed was added from the same starting point with the same $\varepsilon$ (Figure 4-2), $c$ moves from $-2$ to near $0$.

**Conclusion**: What moves the table of $N = 8$ is not the limitation of the resolution. It is the values that enter the cells that are 0 in the table (448 cells). There are three grounds (the third is Section 6.3, v1.1). The rounding rule does not put values into the cells that are 0 in the table, and the table does not move. The run in which the seed was put once only on the 448 cells that are 0 in the table makes valleys of the same depth ($-9.111$, $-9.929$, $-10.197$) at the same steps (19, 27, 35) as the run in which it was put on all 512 cells (Section 8.4, Table 8-3). The runs that add the seed at every step only to the 448 cells (carried out in v1.1. Section 6.3) also make a first valley of the same depth at the same step as the runs that add it at every step to all 512 cells.

A limitation on the rounding rule: the 64 cells of the table all have equal magnitude, so rounding all cells to the same grid step is the same as multiplying the whole table by one constant. $\mathrm{Tri}$ is homogeneous, and $c$ does not depend on the overall magnitude. What this control shows is therefore that "a table with equal magnitudes is not moved by rounding"; whether a move occurs when a state whose magnitudes are not equal is rounded was not tried.

### 6.2 The step at which the state first moves, and the rate of departure 5/3

In the runs in which a seed of constant sign was added from the table, the step at which the first large move begins is $s = 16$, $24$, $32$ for $\varepsilon = 1/10000$, $1/640000$, $1/40960000$ in this order (the same for +ε and −ε). For alternating it is 18, 26, 34. Each time the seed is made 64 times thinner, the move is delayed by 8 steps.

**[Derived consequence]** [Hex] showed that, around $O_8$, a deviation in the unstable direction that lies outside the 64 cells of the table is multiplied by $5/3$ at each step (by $25/9$ for the square). Since $\log 64 / \log(5/3) = 8.14$, it takes about 8 steps for the deviation to grow 64 times. The 8-step spacing of the runs agrees with this.

**[Fact confirmed by runs]** The fact that the table with no seed does not move for 40,000 steps (Table 3-1) agrees with the fact that the unstable direction lies outside the 64 cells of the table and that no value enters there from the operations among the cells of the table.

---

### 6.3 Adding the seed at every step only to the 448 cells that are 0 in the table (v1.1)

In v1.0, runs that put the seed only on the 448 cells had been done only in the form "put once" (Section 8.4). In v1.1 we carried out runs that add it at every step only to the 448 cells. Engine v0_5 is v0_4 with an added option "add the seed only to the cells that are 0 at the starting point", and the computation of $\mathrm{Tri}$ is not changed (the checks are in Section 2.7). The starting point is the table, 512 bits, 40,000 steps, 9 runs of 3 signs × 3 sizes, and the saved steps are the same as for the 9 runs on all 512 cells.

**Table 6-1: From the table, runs with the seed added at every step. The 9 runs that add only to the 448 cells and the 9 runs that add to all 512 cells ($N = 8$, 512 bits, 40,000 steps). The first valley is the minimum of the $c$ of one step in the first 60 steps; $c$ (40000) is the $c$ of one $\mathrm{Tri}$**

| Sign | $\varepsilon$ | Cells added to | First valley (step) | $c$ at $s = 40000$ | Number of large moves | Large cells at the end | Share outside 2×2×2 ($s = 40000$) |
|---|---|---|---|---|---|---|---|
| +ε | 1/10000 | 448 | $-9.011$ (17) | $-0.000000114$ | 2 | 512 | $10^{-26.9}$ |
| | | 512 | $-9.014$ (17) | $-0.000006190$ | 1 | 512 | exactly 0 |
| +ε | 1/640000 | 448 | $-9.175$ (25) | $-0.039943631$ | 2 | 512 | $10^{-29.0}$ |
| | | 512 | $-9.175$ (25) | $-1.646277162$ | 2 | 64 | $10^{-303.6}$ |
| +ε | 1/40960000 | 448 | $-9.117$ (33) | $-2.500356165$ | 2 | 512 | $10^{-33.0}$ |
| | | 512 | $-9.117$ (33) | $-0.295424094$ | 2 | 64 | $10^{-298.2}$ |
| −ε | 1/10000 | 448 | $-9.035$ (17) | $-0.000014378$ | 1 | 169 | $10^{-14.9}$ |
| | | 512 | $-9.031$ (17) | $-0.000007775$ | 3 | 448 | $10^{-303.7}$ |
| −ε | 1/640000 | 448 | $-9.176$ (25) | $-1.550269560$ | 2 | 113 | $10^{-23.8}$ |
| | | 512 | $-9.176$ (25) | $-0.043250643$ | 3 | 512 | $10^{-302.7}$ |
| −ε | 1/40960000 | 448 | $-9.117$ (33) | $-5.066919072$ | 2 | 512 | $10^{-30.0}$ |
| | | 512 | $-9.118$ (33) | $-4.092437635$ | 2 | 512 | $10^{-299.7}$ |
| alternating | 1/10000 | 448 | $-9.160$ (19) | $-0.314919032$ | 8 | 512 | $10^{-20.3}$ |
| | | 512 | $-9.230$ (19) | $-7.718388009$ | 2 | 512 | $10^{-304.6}$ |
| alternating | 1/640000 | 448 | $-9.912$ (27) | $-0.005482545$ | 5 | 512 | $10^{-29.8}$ |
| | | 512 | $-9.914$ (27) | $-2.243744845$ | 28 | 512 | $10^{-302.6}$ |
| alternating | 1/40960000 | 448 | $-9.789$ (35) | $-4.835010320$ | 14 | 512 | $10^{-30.6}$ |
| | | 512 | $-9.785$ (35) | $-1.318825192$ | 6 | 512 | $10^{-302.0}$ |

Source: `results/readout_n8_seed_at_every_step_only_on_the_448_cells_vs_on_all_512_cells_to_40000_20261217.txt`; the share outside 2×2×2 is the readout of Section 4.7. The $c$ and the number of large moves in the rows of all 512 cells are the same values as in Table 4-1 (reproduced by applying the same formulas).

- **[Fact confirmed by runs]** The first valley is at the same step in all 9 pairs (17, 25, 33; for alternating 19, 27, 35). The difference of the depth is 0.07 or less, and 0.005 or less in 8 pairs (only alternating, 1/10000 has 0.069). The part added to the 64 cells of the table has no effect on the move that begins to depart from the table.
- **[Fact confirmed by runs]** The 9 runs that add only to the 448 cells do not degenerate to 8 cells in 40,000 steps either. The large cells number 113–512.
- **[Fact confirmed by runs]** The destination after the first valley changes with the cells added to. There is no pair in which the $c$ at $s = 40000$ and the number of large cells agree between the two. +ε with 1/640000 and 1/40960000, which decreased to 64 cells with all 512 cells, stay at 512 cells with only the 448 cells.
- **[Fact confirmed by runs]** The runs that add only to the 448 cells approach the 2×2×2 space but do not enter it down to the end of the digits. The share outside becomes $10^{-15}$–$10^{-31}$ at $s = 60$, and is at $10^{-14.9}$–$10^{-33.0}$ at step 40,000 too. This differs from the runs on all 512 cells ($10^{-298}$ or less). The seed only on the 448 cells is the array with all components equal with the form of the 64 cells of the table removed, and it is not inside $W \otimes W \otimes W$. It does not satisfy the condition of Section 4.6, "a space that contains the seed cannot be left once entered", so a component outside the space is added at every step. The share outside at $s = 60$ goes down by about 7 digits each time $\varepsilon$ is made 64 times thinner ($10^{-15.4}$, $10^{-22.3}$, $10^{-29.1}$ for +ε), which agrees with the 4th power of $\varepsilon$ ($10^{-7.2}$ for 64 times). The values at step 40,000 deviate from this sequence **[Unverified inference: the computation that derives the share from the magnitude of the component of the seed outside the space has not been done]**.

**Conclusion**: "What causes the move that begins to depart from the table is the value that enters the cells that are 0 in the table" of Claim 5 holds for the runs that add at every step too. On the other hand, the part added to the 64 cells of the table has an effect on where the state arrives after that. The wording "what causes the development" of Claim 5 in v1.0 is right only for the first departure.

## 7. Is it the same in a large system ($N = 64$)

From $O_8 \otimes O_8$ (64×64×64, 4,096 nonzero cells), the seed was added at every step to all 262,144 cells. Engine v0_4, 512 bits, 400 steps.

**Table 7-1: Runs of the seed at every step for $N = 64$ (512 bits, 400 steps)**

| Run | Sign | $\varepsilon$ | Number of steps | Run time |
|---|---|---|---|---|
| 1 | +ε | 1/10000 | 400 | 13,898 seconds (about 35 seconds per step) |
| 2 | alternating | 1/10000 | 400 | 13,232 seconds |

The dates and times of the runs, and the course of rerunning the first alternating run, are written in Appendix A.

The runs used for comparison are the $N = 64$ run with no seed of 12/14 and the run in which seed 2 was put once (both at 512 bits). The index is split as $i = 8A + a$, and $A$ is called outer and $a$ inner (the same split as in [P1]).

![Figure 7-1: c for N = 64](results/paper_seed_every_step_figures_20261215/fig7_1_n64_c.png)

**How to read Figure 7-1**: Blue is +ε at every step, red is alternating, brown is seed 2 put once, and the black dashed line is no seed. The dotted lines are comparison lines made from the $c$ of $N = 8$ under the same conditions (green is 2 times it, and purple is it with $-a$ added). The right panel is the first 80 steps.

![Figure 7-2: Number of large cells and number of nonzero cells for N = 64 (counterpart of Figure 9-2 of [P1])](results/paper_seed_every_step_figures_20261215/fig7_2_n64_large_cells.png)

**How to read Figure 7-2**: The left panel is the number of large cells (saved steps), and the right panel is the number of nonzero cells (every step, before the seed is added). Blue is +ε at every step, red is alternating, brown is seed 2 put once, and the black dashed line is no seed. On the left, blue is 262,144 (all cells) from step 100, red goes up to 246,268 at step 20 and is then 9,800 from step 30, and brown goes down from 3,072 to 512 at step 375. On the right, in the 2 runs of the seed at every step all cells are nonzero from step 1 (blue and red overlap). Seed 2 put once stays at 8,192, and no seed stays at 4,096.

![Figure 7-3: Share of the pairs and order of the difference for N = 64 (the same quantities as Figure 2-2 of [P1])](results/paper_seed_every_step_figures_20261215/fig7_3_n64_pair_fractions.png)

**How to read Figure 7-3**: The left column is the run in which seed 2 was put once, the center column is alternating, and the right column is +ε at every step. The upper 2 rows are the pairs of the inner index $a$, and the lower 2 rows are the pairs of the outer index $A$. In each set of 2 rows, the upper one is the order of the difference between pairs, and the lower one is the share of each pair.

![Figure 7-4: Outer arrangement for N = 64 (counterpart of Figure 2-1 of [P1])](results/paper_seed_every_step_figures_20261215/fig7_4_n64_outer_maps.png)

**How to read Figure 7-4**: For each outer index pair $(A, C)$, the $B$ of the block with the largest share of the sum of squares is written as a number inside the frame. The color is the $\log_2$ of the share of that block. The top row is seed 2 put once, the middle row is alternating, and the bottom row is +ε at every step.

![Figure 7-5: The quantities of the background of [P1] read on the N = 64 runs of this paper](results/paper_seed_every_step_figures_20261215/fig7_5_n64_background_values.png)

**How to read Figure 7-5**: In the order upper left, upper right, lower left, lower right: the ratio of the energies of edge (0,1,1) and edge (0,2,2) (`bg_011_over_022` of [P1]), the number of high edges among the 64 edges of the octonion table (`bg_64edge_n_high` of [P1]), the share of the sum of squares that lies outside the 64 edges, and the share of the background channel ($b \in \{0, 1\}$). The colors are the same as in Figure 7-2. In the upper left, all 4 runs stay at 1. In the upper right, no seed and seed 2 put once stay at 64, +ε at every step moves as 64 → 8 ($s = 10$) → 1 → 8 (from $s = 200$), and alternating moves as 64 → 28 ($s = 10$) → 42 ($s = 20$) → 1 (from $s = 30$). In the lower left, no seed and seed 2 put once stay at 0, and the 2 runs of the seed at every step go up to 0.58–0.82 at step 20. In the lower right, no seed stays at 0.25, seed 2 put once goes up to 1 (the background of [P1]), alternating stops at 0.576 from step 30, and +ε at every step keeps going down from 0.548 ($s = 20$) to 0.278 ($s = 400$).

**[Fact confirmed by runs: +ε at every step]**

1. **$c$ goes up from $-2a$ to near 0 at step 20.** The $c$ of one step is $-13.6601$ at $s = 1$ (no seed gives $-13.660150 = -2a$), $-12.80$ at $s = 16$, $-1.58$ at $s = 19$, and $+0.063$ at $s = 20$. After that it keeps going down at small positive values, and is 0.051 at $s = 100$ and 0.010 at $s = 400$. The $c$ of one Tri is $-1.1 \times 10^{-5}$ at $s = 100$ and $-2.8 \times 10^{-8}$ at $s = 400$. $N = 8$ under the same conditions has a two-stage course in which it begins to move at step 16 and goes up to $-0.3$ at about step 50, but $N = 64$ goes up to near 0 in one stage.
2. **From step 100 all cells are large.** The number of cells within 8 bits of the largest cell is 62,924 at $s = 10$, 8,765 at $s = 20$, 230,588 at $s = 60$, and 262,144 (all cells) from $s = 100$ to $s = 400$. In the run in which seed 2 was put once, it decreases to 3,072 from $s = 37$ and to 512 from $s = 375$.
3. **The shares of the pairs have the same values for inner and outer, and the 3 pairs stay equal.** The pair {0,1} is 0.542 at $s = 20$, 0.340 at $s = 100$, and 0.269 at $s = 400$. The other 3 pairs are 0.2436 each at $s = 400$. The difference between the 3 pairs is $10^{-154}$ or less during the 400 steps and does not grow. In the run in which seed 2 was put once, the difference between the inner pairs grows from $10^{-155}$, and at $s = 375$ only one pair ({4,5}) remains.
4. **The sum of squares that was on the 64 edges of the octonion table goes out of the table.** The share outside the 64 edges is 0.0006 at $s = 10$, 0.822 at $s = 20$, and 0.87498 at $s = 400$ (448/512 = 0.875). The number of high edges is 64 → 8 ($s = 10$) → 1 ($s = 20$–150) → 8 ($s = 200$–400). In the outer arrangement (Figure 7-4), from $s = 30$ the block with $B = 0$ is the largest for all $(A, C)$, and the row $A = 0$ and the column $C = 0$ are large. The edge ratio `bg_011_over_022` is 1 during the 400 steps.
5. **The content is the same as for $N = 8$ (the readout of Section 4.6).** The share outside the 4×4×4 space obtained by taking "the real unit and the equal sum of the 7 imaginary units" for each of outer and inner is 0.996 at $s = 10$, $1.0 \times 10^{-7}$ at $s = 20$, and $10^{-13}$ or less from $s = 30$ (the lower limit of the double-precision readout. Read with all saved digits, $10^{-305.9}$ at $s = 30$ and $10^{-307.0}$ at $s = 400$. Section 4.7). The share of the second singular value of the unfolding is $4.1 \times 10^{-9}$ at $s = 30$, $1.3 \times 10^{-12}$ at $s = 100$, and $2.6 \times 10^{-18}$ at $s = 400$. The state at step 400 is a product of three vectors.
6. **The three vectors are still moving at step 400.** When the 4 dimensions of each index of the 4×4×4 space are expressed with the 4 orthogonal vectors (outer, inner) = (real, real), (real, sum of imaginary), (sum of imaginary, real), (sum of imaginary, sum of imaginary), the coefficients of the first vector of index $i$ are (0.682, 0.022, 0.022, 0.731) at $s = 20$, (0.443, 0.183, 0.183, 0.858) at $s = 100$, and (0.275, 0.268, 0.268, 0.883) at $s = 400$. Index $k$ is the same as $i$ to the 4th digit, and index $j$ is (0.272, 0.289, 0.289, 0.871) at $s = 400$. The share of the second singular value when these coefficients are arranged as 2×2 keeps going down: 0.454 at $s = 20$, 0.140 at $s = 100$, and 0.030 at $s = 400$. The state is on the way to the form of a product of an outer vector and an inner vector, and it has not arrived there in 400 steps.

**[Fact confirmed by runs: alternating (+ε and −ε swapped at every step)]**

1. **$c$ goes up from $-2a$ to 0 at steps 22–30, and after that it does not move.** The $c$ of one step is $-13.6601$ at $s = 1$, $-15.81$ at $s = 21$ (it goes down once), $-10.72$ at $s = 22$, $-3.96$ at $s = 25$, $-0.205$ at $s = 28$, $-1.6 \times 10^{-6}$ at $s = 30$, and of magnitude $10^{-13}$ or less from $s = 32$ to $s = 400$. The $c$ of one Tri lies between $-3 \times 10^{-5}$ and $-1.2 \times 10^{-4}$ from $s = 30$ to $s = 400$ and does not approach 0 (+ε at every step gives $-2.8 \times 10^{-8}$ at $s = 400$). It goes up about 8 steps later than +ε.
2. **The number of large cells is 9,800.** The number of cells within 8 bits of the largest cell is 4,096 at $s = 10$, 246,268 at $s = 20$, and 9,800 from $s = 30$ to $s = 400$. The number of nonzero cells is 262,144 (all cells) from the 1st step. This number differs both from +ε, in which all cells are large, and from seed 2 put once, in which the number decreases as 3,072 → 512.
3. **The shares of the pairs stop at 4/7 and 1/7 from step 30.** The pair {0,1} is 0.315 at $s = 20$ and 0.5714285714 from $s = 30$ to $s = 400$ (agreeing with 4/7 to 12 digits), and the other 3 pairs are 0.1428571429 (1/7) each. The values are the same for the inner index and for the outer index. The difference between the 3 pairs is $10^{-153}$ or less during the 400 steps and does not grow.
4. **The structure of the 64 edges disappears.** The share outside the 64 edges is $2.3 \times 10^{-5}$ at $s = 10$, 0.579 at $s = 20$, and 0.80508 from $s = 30$. The number of high edges is 64 → 1 ($s = 30$–400). The outer arrangement (Figure 7-4, middle row) does not change from $s = 30$; the block with $B = 0$ is the largest for all $(A, C)$, and the row $A = 0$ and the column $C = 0$ are large. The edge ratio `bg_011_over_022` stays at 1.
5. **The content is a product of three vectors, and its form does not change from step 30.** The share outside the 4×4×4 space is 0.971 at $s = 20$ and $10^{-14}$ or less from $s = 30$ (the lower limit of the double-precision readout. Read with all saved digits, $10^{-117.1}$ at $s = 30$ and $10^{-304.6}$ from $s = 60$ to $s = 400$. Section 4.7). The share of the second singular value of the unfolding is 0.073 at $s = 20$, $8.1 \times 10^{-13}$ at $s = 30$, and of order $10^{-15}$ from $s = 60$ to $s = 400$. The coefficients expressed with the 4 vectors above are $(0, \pm 0.707107, \mp 0.707107, 0)$ for index $i$ and index $k$, and $(0.711098, 0.003344, 0.003344, 0.703078)$ for index $j$, and they do not change in 12 digits from $s = 30$ to $s = 400$. The vector of indices $i$ and $k$ is the difference between "outer real, inner the sum of the imaginary units" and "outer the sum of the imaginary units, inner real" ($1/\sqrt{2}$ each, with opposite signs), and it is not a product of an outer vector and an inner vector.

**[Derived consequence: the numbers of the destination of alternating come out of the vectors that were read]**

The vector of indices $i$ and $k$ of alternating is $(e_0 \otimes u - u \otimes e_0)/\sqrt{2}$ (outer ⊗ inner; $u$ is the equal sum of the 7 imaginary units). The nonzero components are the 7 with "outer 0 and inner 1–7" and the 7 with "outer 1–7 and inner 0", 14 in total, and their magnitudes are all equal.

- **Share of the pairs**: The sum of squares that enters the inner pair $\{0,1\}$ is $1/2 + (1/2)(1/7) = 4/7$, and the other 3 pairs are $(1/2)(2/7) = 1/7$ each. Splitting by the outer index gives the same values.
- **Number of large cells**: In the vector of index $j$, the 1 component of $e_0 \otimes e_0$ (0.7111) and the 49 components of $u \otimes u$ ($0.7031/7 = 0.1004$ each) are large, and the 14 components of $e_0 \otimes u$ and $u \otimes e_0$ ($0.0033/\sqrt{7} = 0.0013$ each) are smaller than 1/256 of the largest component. The numbers of large components in the three vectors are 14, 50, and 14, and the number of large cells of the product is $14 \times 50 \times 14 = 9{,}800$.
- **$c$**: Since the vectors of indices $i$ and $k$ are parallel, $c = 0$ by Eq. (5).
- **Relation to the seed direction**: The seed direction of $N = 64$ (the vector whose components are all equal) is proportional to $(1, \sqrt{7}, \sqrt{7}, 7)$ in the 4 basis vectors above. The vector $(0, 1, -1, 0)/\sqrt{2}$ of indices $i$ and $k$ is orthogonal to it. As with the destination of +ε and 1/10000 for $N = 8$ (Section 4.6), this is a state in which the vectors of indices $i$ and $k$ are orthogonal to the seed direction and parallel to each other. Since the condition of Eq. (6) is satisfied, in this state too the seed acts only through its cube ($64^3 \varepsilon^3$). **[Unverified inference]** The fact that the $c$ of one $\mathrm{Tri}$ of alternating lies between $-3 \times 10^{-5}$ and $-1.2 \times 10^{-4}$ and does not approach 0 can be read as the amount by which the seed increases the sum of squares (a width of a factor of 4, because the largest cell moves over 0.5–1). This has not been computed on the $N = 64$ state.

The share of the pairs (0.571428571429) and the number of large cells (9,800) computed from the vectors that were read agree with the values counted directly from the state (0.571428571428, 9,800). For +ε at every step too, the share of the pairs computed from the vectors (0.3398 at $s = 100$, 0.2693 at $s = 400$) and the number of large cells (129,158 at $s = 30$, 230,588 at $s = 60$, 262,144 from $s = 100$) agree with the values counted from the state (`results/readout_seed_every_step_c_and_pair_shares_from_the_three_vectors_n8_n64_20261216.tsv`).

Why the coefficients $(0.711098, 0.003344, 0.003344, 0.703078)$ of index $j$ take these values has not been derived. By Eq. (5), the condition $c = 0$ does not determine the vector of index $j$.

**Difference between +ε and alternating**: Both enter the same 4×4×4 space by step 30 and become a product of three vectors. What differs is the three vectors inside the product. For +ε the vectors are still moving at step 400, and all cells are large. Alternating stops from step 30, and the vector of indices $i$ and $k$ takes a form that changes sign under the exchange of outer and inner. That the destination changes with the way the sign is assigned is the same as for $N = 8$ (Section 5).

**The limit of 400 steps**: Since $N = 64$ takes about 35 seconds per step, both runs were stopped at 400 steps ($N = 8$ has 40,000 steps). Alternating for $N = 8$ (512 bits) moved between two components and a product at several thousand to several tens of thousands of steps (Section 4.6, Section 5.2). Whether alternating for $N = 64$ stays in the form above beyond 400 steps is not determined by the runs of this paper.

Source: `results/readout_seed_every_step_singular_values_of_the_three_unfoldings_n8_n64_20261215.txt`, the same with `_real_unit_and_sum_of_imaginary_units.txt`, and the same with `_n64_first_vector_in_the_4_dimensional_space.txt`

**Relation to the "sum over factors" of Section 8.2**: In the $N = 64$ system in which the seed was put once, $c$ was the sum of the contributions of each factor. Since the seed at every step adds a value of the same magnitude to all cells, the state does not keep the form of a product of two factors. The dotted lines of Figure 7-1 (2 times the $c$ of $N = 8$, or it with $-a$ added) do not overlap with the $c$ of $N = 64$. Under the seed at every step, the $c$ of $N = 64$ cannot be read as a sum of the $c$ of $N = 8$.

**Difference from the background of [P1]**: The background of [P1] (one seed, $\tau \le 400$) is a state in which the outer factor remains the table (all 64 edges are high) and the inner factor has fallen to 8 cells. The state of +ε at every step is a product of three vectors in which the structure of the 64 edges disappears at step 20 and which has spread over all cells. The lengths $t$, $R$, and $d_{Bm}$ of the deformed part of [P1] are quantities defined for the type of background in which the inner part has fallen to 8 cells, so they are not applied to this state.

---

## 8. Control: what happened in the systems where the seed is put only once at the start

### 8.1 The series with the way of putting the seed made uniform (12/14)

Names of the seeds: seed 1 = $1/10000$ on the one cell $(0,1,0)$. Seed 2 = $1/640000$ on $(0,1,0)$ of each block (one cell for $N = 8$). Both are put only once, at $\tau = 0$.

**Table 8-1: The number of large cells remaining at $\tau = 5000$ and the intervals where $c$ is constant (512 bits). In the runs where the seed is put only once, the two kinds of $c$ are the same quantity**

| | No seed | Seed 1 | Seed 2 |
|---|---|---|---|
| $N = 8$ | 64 cells. $\tau = 1$–$5000$: $-a$ | 8 cells. $\tau = 352$–$5000$: $-2.000000002673$ | 8 cells. $\tau = 360$–$5000$: $-2.000000109667$ |
| $N = 64$ | 1 cell. $\tau = 1$–$1732$: $-2a$, $\tau = 1783$–$5000$: $0$ | 512 cells (64 × 8). $\tau = 362$–$5000$: $-a - 2.000000970338$ | 512 cells (64 × 8). $\tau = 361$–$5000$: $-a - 2.000000085426$ |
| $N = 512$ | Not run | Not run in this series (v0_3, 12/14). In the v0_2 runs of 12/8–12/10 the form collapsed at $\tau \approx 85$–$100$ (see the text below) | 8 cells. $\tau = 362$–$1729$: $-2a - 2.000000073661$, $\tau = 1781$–$5000$: $-2.000000073661$ |

Source: [D2]

"The interval in which $c$ is constant" in Table 8-1 is an interval in which steps whose difference of $c$ from the neighbouring step is less than $10^{-9}$ continue (the criterion of `readout_seed_form_series_c_plateaus_and_surviving_cells_N8_N64_N512_20261214.py`). "The step of leaving" in Table 8-2 is the step at which $c$ leaves $-2a$ by $10^{-6}$. Because the criteria differ, for no seed at $N = 64$ and 512 bits, the end of the interval in Table 8-1 is $\tau = 1732$ and the step of leaving in Table 8-2 is $\tau = 1748$. They are the same collapse of the same run.

![Figure 8-1: c of the series where the seed is put only once (N = 8, 64, 512, 512 bits, up to τ = 5,000)](results/plot_c_and_R_all_seed_form_cases_N8_N64_N512_20261214_c_vs_tau.png)

**How to read Figure 8-1**: From the left, $N = 8$, $64$, $512$. Blue is seed 2, orange is seed 1, and the gray dashed line is no seed. The numbers in the boxes are the intervals where $c$ is constant and their values. In $N = 512$ on the right, there are two level shifts, at $\tau \approx 360$ and at $\tau \approx 1780$.

![Figure 8-2: c of the same series, the whole range (upper row) and the enlargement of τ = 0–450 (lower row)](results/readout_seed_form_series_c_plateaus_and_surviving_cells_N8_N64_N512_20261214.png)

![Figure 8-3: The three intervals where c jumps, enlarged with one point per step (rows are N = 8, 64, 512; columns are τ = 15–60, 345–372, 1725–1790)](results/plot_c_and_R_all_seed_form_cases_N8_N64_N512_20261214_c_jumps_zoom.png)

**How to read Figure 8-3**: The left column is the valley just after the seed is put ($\tau = 25$ or $33$), the middle column is the steps where a factor falls to 8 cells ($\tau \approx 350$–$360$), and the right column is the steps where $O_8 \otimes O_8$ falls to 1 cell ($\tau \approx 1775$–$1783$). In the right column, no seed at $N = 64$ (gray) and seed 2 at $N = 512$ (blue) rise by the same height ($2a$) at the same steps.

In the $N = 512$ system (the second paragraph of Motivation), the inner factor falls to 8 cells at $\tau \approx 360$, and the outer $O_8 \otimes O_8$ falls to 1 cell at $\tau = 1730$–$1780$, giving 8 cells in total. At $N = 512$, the same way of putting one seed as at $N = 64$ (the runs of 12/8–12/10) collapsed in form at $\tau \approx 85$–$100$, and a state close to that of $N = 64$ was obtained for the first time with seed 2, which puts a thin seed on each block.

### 8.2 $c$ is the sum of the contributions of the factors

**[Derived consequence]** If the array has the form of a direct product $X \otimes Y$, then $\mathrm{Tri}(X \otimes Y) = \mathrm{Tri}(X) \otimes \mathrm{Tri}(Y)$, and $c$ is the sum of the $c$ of each factor.

**[Fact confirmed by runs]** The runs with a seed are not exact direct products, but $c$ agrees with the sum over the factors. The difference between the $c$ of $N = 512$ seed 2 and the $c$ of ($N = 64$ no seed + $N = 8$ seed 2) is $3.6 \times 10^{-8}$ or less, except near the steps of the transitions ($\tau = 341$–$365$, $1701$–$1800$). The difference between $N = 64$ seed 2 and ($N = 8$ no seed + $N = 8$ seed 2) is $2.4 \times 10^{-8}$ or less.

The contribution of one factor is one of three kinds.

| State of the factor | Contribution |
|---|---|
| As in the table (64 cells) | $-a = -6.830074998558$ |
| Fallen to 8 cells (2×2×2) | $g(\delta) = -2 - 2\log_2\cosh\delta$ |
| Fallen to 1 cell | $0$ |

In the 8-cell state, the 2 slices cut by the middle index $j$ (2 values, written 0 and 1) are 2×2 matrices of the form $M_j = a_j I + b_j J$ ($J = \begin{pmatrix} 0 & 1 \\ -1 & 0 \end{pmatrix}$; $a_j$, $b_j$ real). $M_0 + i M_1$ has, according to the eigenvalues $\pm i$ of $J$, the 2 complex numbers $\xi_+ = (a_0 - b_1) + i(b_0 + a_1)$ and $\xi_- = (a_0 + b_1) + i(a_1 - b_0)$ as its eigenvalues. They are not the eigenvalues of one real matrix $a_j I + b_j J$ (which are complex conjugates of each other and equal in magnitude) but the eigenvalues of the matrix that combines the 2 slices as $M_0 + i M_1$ (v1.0 did not state this definition). The ratio of the magnitudes of these $\xi_\pm$, $\delta = \ln(|\xi_+|/|\xi_-|)$, does not move in 15 digits regardless of the step. The difference between $g(\delta)$ and the $c$ of the trajectory is $-1.9 \times 10^{-16}$ (seed 1) and $-3.4 \times 10^{-16}$ (seed 2). On the other hand, the phase difference between $\xi_+$ and $\xi_-$ changes at every step, and takes 30 different values in the 30 steps examined. The 8-cell state is a state in which the ratio of the magnitudes has stopped and the phase keeps rotating.

![Figure 8-4: The phase difference x = (arg ξ+ − arg ξ−)/2π in the interval before the fall to 8 cells (τ = 40–340)](results/readout_wobble_pair_blocks_and_phase_tripling_20261214.png)

**How to read Figure 8-4**: The left panel is $x(\tau + 1)$ against $x(\tau)$, and the points lie on the gray line $3x \bmod 1$. The phase difference is multiplied by 3 at every step. The middle panel is the $c$ of the factor against $x$, and the right panel is $x$ for $\tau = 34$–$100$. These were read from the record of a run of the inner factor alone at 1024 bits [D2].

### 8.3 The table with no seed falls because of truncation, and only $O_8 \otimes O_8$ falls

**Table 8-2: Runs with no seed and the precision**

| | 256 bits | 512 bits | 1024 bits |
|---|---|---|---|
| $N = 8$ ($O_8$) | 64 cells up to $\tau = 5000$, $c = -a$ (the series of 12/14; in the series of 12/15 the same up to 40,000 steps; Section 9.1) | Same | Same |
| $N = 64$ ($O_8 \otimes O_8$): the step at which $c$ departs from $-2a$ by $10^{-6}$ | 863 | 1748 | 3516 |
| The step at which $c$ comes within $10^{-6}$ of 0 | 896 | 1783 | 3555 |
| Step of departure ÷ number of bits | 3.3711 | 3.4141 | 3.4336 |
| The 1 cell that remained | $(9,0,9)$ | $(57,0,57)$ | $(61,0,61)$ |

- **[Fact confirmed by runs]** The step at which $O_8 \otimes O_8$ begins to collapse is proportional to the number of bits of the mantissa. No seed is put. What triggers the collapse is the truncation at the end of the mantissa.
- **[Fact confirmed by runs]** $O_8$ ($N = 8$) does not move for 40,000 steps at any of the 3 precisions (Section 9.1).
- **[Fact confirmed by runs]** The number of steps until the run of $O_8 \otimes O_8$ with no seed begins to collapse is 3.37–3.43 steps per bit. The difference at the end of the mantissa grows by about 0.29 bits per step (a factor of about 1.22). This is about 1/5 of the rate at which the difference between pairs grows in the $N = 8$ run where seed 1 is put once (a factor of 3 per step, $\log_2 3 = 1.585$ bits. Section 4.4. The difference between the runs of different precision also grows by the same factor of 3 both in the runs where the seed is put once and in the runs with the seed at every step. Section 9.1). It also differs from the rate of departure $5/3$ of [Hex] (0.74 bits per step). The reason why the two rates differ, and the number 3.37–3.43 steps per bit, have not been derived.

This system grows a slight difference and selects one out of symmetric candidates. The precision works as a parameter that determines the step at which that selection occurs and which candidate remains.

### 8.4 Putting a thin seed on all cells only once (seed 3)

On the table of $N = 8$, a thin seed was put on all cells only once, at $\tau = 0$ (512 bits, 5,000 steps). There are two ways of putting it: on all 512 cells, and only on the 448 cells that are 0 in the table.

**Table 8-3: Seed 3 at $s = 5000$**

| Way of putting | $\varepsilon$ | Minimum of $c$ (step) | $c$ at $s = 5000$ | Interval where $c$ is constant | Large cells |
|---|---|---|---|---|---|
| All 512 | 1/10000 | $-9.111$ (19) | $-2.029543137$ | None | 385 |
| All 512 | 1/640000 | $-9.929$ (27) | $-2.990785197$ | None | 374 |
| All 512 | 1/40960000 | $-10.197$ (35) | $-0.001560241$ | $s = 105$–$5000$ | 512 |
| 448 | 1/10000 | $-9.111$ (19) | $-2.045277577$ | None | 392 |
| 448 | 1/640000 | $-9.929$ (27) | $-2.006015044$ | None | 286 |
| 448 | 1/40960000 | $-10.197$ (35) | $-0.596945903$ | $s = 85$–$5000$ | 169 |

Source: `results/readout_n8_seed3_thin_seed_on_every_cell_20261215.txt`

![Figure 8-5: c of seed 3 (a thin seed on all cells only once) (N = 8, 512 bits, up to s = 5,000. The lower row is the enlargement of s = 0–450)](results/readout_n8_seed3_thin_seed_on_every_cell_20261215.png)

**How to read Figure 8-5**: The leftmost column (A) is the 6 runs in which seed 3 was put on the table. Table 8-3 of this section was read from this column. The 3 columns on the right (B) are the 12 runs in which seed 3 was added afterwards to the state at $\tau = 5000$, and they are not used for the claims of this paper (Appendix A).

- **[Fact confirmed by runs]** In the 6 runs of seed 3, 169–512 cells remain at 5,000 steps. They have not degenerated to 8 cells.
- **[Fact confirmed by runs]** The runs where the seed was put on all 512 cells and the runs where it was put only on the 448 cells that are 0 in the table make valleys of the same depth ($-9.111$, $-9.929$, $-10.197$) at the same steps (19, 27, 35). The part added to the 64 cells of the table has no effect on the first valley. After the valley the two differ (Table 8-3: for 1/40960000, all 512 cells give $c = -0.0016$ and 512 cells, and only the 448 cells give $c = -0.597$ and 169 cells). The part added to the 64 cells of the table has an effect on the destination after the departure. It is the same for the runs that add at every step (Section 6.3).
- **[Fact confirmed by runs]** In the 2 runs with $\varepsilon = 1/40960000$, $c$ is constant from $s = 105$ and $85$ up to 5,000 steps.
- **[Not executed]** Runs extending seed 3 to 40,000 steps and runs putting seed 3 at $N = 64$ and $512$ have not been done.

Unlike seed 1 and seed 2, which are put at one place, seed 3 does not degenerate in 5,000 steps. The rule of the seed at every step (Section 4) has the form of repeating this seed 3 at every step.

### 8.5 Replacing the initial value with J₃(K) (12/13)

The structure tensor of J₃(K) (K is the real numbers, the complex numbers, the quaternions, or the octonions) was used as the initial value. The sizes of the arrays are 6, 9, 15, 27. What prompted the trial of J₃(K) was [LV], which treats the $G_2$ identities of algebra-valued fields.

- **[Fact confirmed by runs]** An array that contains the identity element is absorbed, with no seed and within 4 steps, into the component of the product of three identity elements (the share of the squared norm of that component is 0.977–0.9999999).
- **[Fact confirmed by runs]** The structure tensor $h_0$ of the trace-0 part is a crystal with $\mathrm{Tri}(h_0) = -(d/8)\, h_0$ ($d = 1, 2, 4, 8$ is the dimension of K). This coefficient agrees with the value obtained by putting $N = 3d + 2$ and $\gamma = 1/6$ into $\gamma(2-N)/4$ of Lemma 2.8 of [M1] ([M1] proved it first. This $N$ is the symbol of [M1] and is a different quantity from the array size $N$ of this paper. $\gamma$ is the constant that [M1] writes as $c$; it is a different quantity from $c(\tau)$ of this paper, so the symbol was changed). When a seed is put, it collapses in 3–30 steps. Even with no seed, it collapses into a single direction within 150–500 steps by truncation alone.
- $O_8$ does not move for 40,000 steps with no seed. J₃(K) is shorter-lived than $O_8$.

Conditions of the runs (from [D3]): the arrays containing the unit element were run exactly with rational numbers for 8 steps and in multiprecision (1024 bits and 4096 bits) for 5,000 steps. The runs in which a seed that chooses no direction was added to $h_0$ are 280 runs at 512 bits and 2048 bits (7 sizes from 1 to $10^{-6}$). The runs with a seed on 1 cell used engine v0_3 at 512 bits. Since the components of $h_0$ contain $\sqrt{2}$, the initial value passed to the engine is rounded to rational numbers with a precision of $2^{-600}$. Unlike the table of $O_8$ ($\pm 1$ and 0, which can be placed exactly in binary), the initial value of J₃(K) is not exact from the beginning. The comparison between "150–500 steps with no seed" and "does not move for 40,000 steps" of $O_8$ therefore includes the difference in how the initial value is placed.

Source: [D3]. J₃(K) was put on hold as a candidate for the initial value.

---

## 9. Conclusions about the precision

1. The exponent is held as an integer with no upper limit and is not approximated. During the 40,000 steps, neither overflow nor underflow occurred.
2. The reactions that occurred in the runs with a seed are not due to an insufficient number of digits of the mantissa. Under the same conditions, the run with no seed does not move for 40,000 steps (Table 3-1), and in the 512-bit runs the seed is larger than the end of the mantissa by a factor of 2 to the power 550 or more (Section 3).
3. Changes of the state occur even without a seed. $O_8 \otimes O_8$ falls to 1 cell by truncation alone, and the step at which it does so is proportional to the number of bits (Table 8-2). It is a fact that this system is extremely sensitive to the precision.
4. The runs with the seed at every step were also done at 256 bits and at 1024 bits (Section 9.1). The absence of degeneration is common to the 3 precisions. The value of $c$ and whether it moves back and forth differ with the precision in the alternating runs and in the run with +ε at every step, $1/640000$. The difference between the runs of different precision grows by a factor of 3 at every step in every run.

### 9.1 Comparison of 256, 512, and 1024 bits (the counterpart of Figures 2-2 and 2-3 of [P1])

The 8 kinds of runs starting from the table of $N = 8$ (no seed, seed 1 once, the 3 runs with +ε at every step, the 3 alternating runs) were done with mantissas of 256 bits and 1024 bits. The engine is v0_4, and the numbers of steps are the same as in the 512-bit runs (5,000 steps for seed 1 once, 40,000 steps for the others). For 512 bits the existing runs are used. The 512-bit run with +ε at every step ($1/10000$) was run again with the same program, and it was confirmed that the 40,001 rows of the trajectory agree with the existing run.

**Table 9-1: Comparison of the 3 precisions ($N = 8$, from the table). $c$ is the $c$ of one step**

| Run | Precision | $c$ at the last step (of one step) | Range of $c$ in the last 5,000 steps | Large cells | Maximum difference of $c$ from 512 bits | First step at which the difference exceeds $10^{-9}$ |
|---|---|---|---|---|---|---|
| No seed | 256 | $-6.830074998558$ | Constant | 64 | $7.1 \times 10^{-15}$ | None |
| | 512 | $-6.830074998558$ | Constant | 64 | – | – |
| | 1024 | $-6.830074998558$ | Constant | 64 | $7.1 \times 10^{-15}$ | None |
| Seed 1 once (5,000 steps) | 256 | $-2.000000024847$ | – | 8 | 5.71 | 174 |
| | 512 | $-2.000000002673$ | – | 8 | – | – |
| | 1024 | $-2.000000000202$ | – | 8 | 3.60 | 333 |
| +ε at every step, 1/10000 | 256 | $0.000000000000$ | Width less than $10^{-9}$ | 512 | $2.2 \times 10^{-3}$ | 153 |
| | 512 | $0.000000000000$ | Width less than $10^{-9}$ | 512 | – | – |
| | 1024 | $0.000000000000$ | Width less than $10^{-9}$ | 512 | $1.8 \times 10^{-3}$ | 315 |
| +ε at every step, 1/640000 | 256 | $-0.797952$ | $[-0.797952, -0.768998]$ | 169 | 7.45 | 156 |
| | 512 | $-1.646266$ | $[-1.894523, -1.646266]$ | 64 | – | – |
| | 1024 | $-1.930400$ | $[-2.177796, -1.930400]$ | 512 | 6.38 | 318 |
| +ε at every step, 1/40960000 | 256 | $-0.291583$ | $[-0.292309, -0.291583]$ | 64 | $4.0 \times 10^{-3}$ | 158 |
| | 512 | $-0.295424$ | $[-0.296162, -0.295424]$ | 64 | – | – |
| | 1024 | $-0.295417$ | $[-0.296154, -0.295417]$ | 64 | $1.5 \times 10^{-5}$ | 322 |
| Alternating, 1/10000 | 256 | $-0.363770$ | $[-0.372653, -0.358540]$ | 512 | 8.23 | 150 |
| | 512 | $-7.721527$ | $[-8.597618, -7.397131]$ | 512 | – | – |
| | 1024 | $-4.259840$ | $[-4.385267, -4.073849]$ | 512 | 4.32 | 312 |
| Alternating, 1/640000 | 256 | $-9.449182$ | $[-9.453158, -9.426359]$ | 512 | 18.01 | 155 |
| | 512 | $-2.243792$ | $[-3.005532, -1.845788]$ | 512 | – | – |
| | 1024 | $-1.501591$ | $[-1.501796, -1.500664]$ | 512 | 1.70 | 315 |
| Alternating, 1/40960000 | 256 | $-4.658783$ | $[-4.658865, -4.658751]$ | 512 | 3.87 | 158 |
| | 512 | $-1.318826$ | $[-1.318827, -1.318817]$ | 512 | – | – |
| | 1024 | $-7.532037$ | $[-7.532211, -7.531811]$ | 512 | 6.22 | 318 |

The numbers are taken from `results/paper_seed_every_step_figures_20261215/table9_precision_summary.tsv`. $c$ is the $c$ of one step (Section 2.5). The $c$ of one Tri is also in the same table (for +ε at every step, 1/10000, at the last step: $-6.10 \times 10^{-6}$ at 256 bits, $-6.19 \times 10^{-6}$ at 512 bits, $-1.04 \times 10^{-5}$ at 1024 bits).

![Figure 9-1: c at 256, 512, and 1024 bits (N = 8, from the table. The counterpart of Figure 2-3 of [P1])](results/paper_seed_every_step_figures_20261215/fig9_1_precision_c.png)

**How to read Figure 9-1**: For each of the 8 kinds of runs, the $c$ of the 3 precisions are overlaid. The red dashed line is 256 bits, blue is 512 bits, and the green dashed line is 1024 bits. The horizontal axis is the step (logarithmic). At the steps where the 3 lines overlap, the path does not depend on the precision.

![Figure 9-2: The shares of the pairs and the order of the differences at 256, 512, and 1024 bits (N = 8. The counterpart of Figure 2-2 of [P1])](results/paper_seed_every_step_figures_20261215/fig9_2_precision_pair_fractions.png)

**How to read Figure 9-2**: The same quantities as in Figure 2-2 of [P1] are arranged with one column per precision (from the left, 256, 512, 1024 bits). The upper 2 rows are the run where seed 1 is put once (up to 1,000 steps), and the lower 2 rows are the run with +ε at every step, 1/10000 (up to 40,000 steps). In each, the upper one is the order of the difference of the shares between pairs, and the lower one is the share of each pair. The gray dashed line is of order $2^{-\text{precision}}$.

**[Fact confirmed by runs]**

1. **The no-seed control is the same at the 3 precisions.** During the 40,000 steps, $c = -6.830074998558$, 64 cells.
2. **The run where seed 1 is put once reproduces the course of Figure 2-2 of [P1] at the 3 precisions.** The difference between pairs starts from order $2^{-\text{precision}}$ and grows with the same slope at every step, and at the step where it reaches 1, one of the 3 pairs is selected. The step at which $c$ settles at $-2$ is 190 at 256 bits, 351 at 512 bits, and 676 at 1024 bits, and is proportional to the number of bits (the first step from which $c$ stays within $10^{-3}$ of its last value; the constant interval of Table 8-1 is counted from the next step, 352). The pair that remains differs with the precision (pair {4,5} at 256 bits, pair {6,7} at 512 bits, pair {2,3} at 1024 bits). At all 3 precisions it degenerates to 8 cells.
3. **+ε at every step, 1/10000, settles to the same structure at the 3 precisions.** 512 cells, $c \to 0$, and the shares of the pairs are 0.892857142857 (25/28) for pair {0,1} and 0.035714285714 (1/28) for each of the other 3 pairs. The difference between pairs does not exceed order $2^{-\text{precision}}$ ($10^{-77.6}$ at 256 bits, $10^{-155.1}$ at 512 bits, $10^{-308.7}$ at 1024 bits) during the 40,000 steps. The difference of $c$ along the path is at most $2.2 \times 10^{-3}$.
4. **For +ε at every step, 1/40960000, too, the number of large cells is the same at the 3 precisions.** 64 cells. $c$ is $-0.2916$, $-0.2954$, $-0.2954$; only 256 bits differs, by 0.004.
5. **+ε at every step, 1/640000, differs with the precision.** The large cells number 169, 64, 512, and $c$ is $-0.80$, $-1.65$, $-1.93$. The 512-bit and 1024-bit runs are still rising at 40,000 steps. The 256-bit run goes down from $-0.769$ to $-0.798$ in the last 5,000 steps. At no precision has it degenerated to 8 cells.
6. **In the 3 alternating runs, 512 cells remain at all 3 precisions.** The value of $c$ differs with the precision. The moving back and forth seen at 512 bits with 1/640000 (width 1.16 in the last 5,000 steps) has width 0.0011 at 1024 bits and width 0.027 at 256 bits. The continued decrease seen at 512 bits with 1/10000 is absent at 256 bits (near $-0.36$ with width 0.014) and at 1024 bits ($-4.39$–$-4.07$).
7. **The step at which the paths begin to separate is proportional to the number of bits.** The first step at which the 256-bit run departs from the 512-bit run by $10^{-9}$ or more is 150–174 in the 7 runs with a seed. For the 1024-bit runs it is 312–333.

**[Derived consequence]** The differences of the steps at which the run where seed 1 is put once settles at $-2$ are $351 - 190 = 161$ and $676 - 351 = 325$. If the difference at the end of the mantissa grows by a factor of 3 at every step (Section 4.4, Claim 10), it takes $256 / \log_2 3 = 161.5$ steps to grow by 256 bits, and $323.0$ steps for 512 bits. The 161 steps and 325 steps of the runs agree with this.

**[Fact confirmed by runs]** The rate at which the difference of the states between the runs of different precision grows was read directly from the saved states. The states of the same run at 256 bits and 512 bits, and at 512 bits and 1024 bits, were each divided by the square root of the sum of squares and then subtracted, and the magnitude of the difference ($\log_2$ of the square root of the sum of squares) was obtained at each saved step. The slopes while the difference grows from the order of the precision to $2^{-40}$ are as follows.

| Run | 256 and 512 bits (bits/step) | 512 and 1024 bits (bits/step) |
|---|---|---|
| Seed 1 once | 1.581 | 1.572 |
| +ε at every step, 1/10000 | 1.566 | 1.577 |
| +ε at every step, 1/640000 | 1.592 | 1.590 |
| +ε at every step, 1/40960000 | 1.611 | 1.583 |
| Alternating, 1/10000 | 1.581 | 1.575 |
| Alternating, 1/640000 | 1.570 | 1.584 |
| Alternating, 1/40960000 | 1.631 | 1.593 |

The 14 slopes are 1.566–1.631 and lie around $\log_2 3 = 1.585$. This slope is the slope of the $\log_2$ of the magnitude of the difference (the square root of the sum of squares), so what it is to be compared with is the rate of departure $5/3$ of [Hex] itself, $\log_2(5/3) = 0.737$ (v1.0 compared it with the square, $\log_2(25/9) = 1.474$; that comparison confused the amplitude with its square). The slopes agree with neither. **Under the seed at every step too, as in the run where the seed is put once, the difference at the last bits of the precision grows by a factor of 3 at every step.** The steps at which the paths depart by $10^{-9}$ or more (150–158 and 312–322 for the 6 runs with the seed at every step; 174 and 333 for the run with seed 1 once) follow from this slope. The difference is of the order of the precision up to the 10th step ($2^{-259}$–$2^{-254}$ for 256 and 512 bits, $2^{-516}$–$2^{-510}$ for 512 and 1024 bits). With +ε at every step, it begins to grow between the 10th and 20th steps for 1/10000, and between the 20th and 30th steps for 1/640000 and 1/40960000. This agrees with the steps of the first large move (16, 24, 32. Section 6.2). For the run with seed 1 once it is between the 20th and 30th steps. For +ε at every step with 1/10000, if the difference grows by 1.585 bits per step from $2^{-237}$ ($2^{-493}$) at the 20th step to $2^{-30}$, this gives step $20 + (237 - 30)/1.585 = 151$ and step $20 + (493 - 30)/1.585 = 312$. These are later than the estimates counted from step 0 (143 steps, 304 steps) because the difference begins to grow at the step of the first large move.

**[Fact confirmed by runs]** The direction in which the growing difference lies was read. For the same differences, the share of the sum of squares lying outside the 2×2×2 space $W \otimes W \otimes W$ was obtained at each saved step.

- In the 6 runs with the seed at every step (+ε and alternating, 2 pairs of precisions), the difference lies inside the 2×2×2 space. The share outside the space is 0.73–1.00 at steps 1–10 (the state is still near the table), and is $9.0 \times 10^{-31}$ or less at all saved steps from step 50 to step 1,000.
- In the run with seed 1 once, the difference lies outside the space. At all saved steps from step 30 to step 160, the share outside is 0.992 or more.

**The difference that grows by the same factor of 3 lies in the direction that separates the pairs in the run where the seed is put once, and lies inside the 2×2×2 space in the runs with the seed at every step.** "With the seed at every step the difference between pairs does not grow" in Section 4.4 and "with the seed at every step too, the difference at the last bits of the precision grows by a factor of 3" here are facts about differences in different directions. Under the seed at every step, the difference in the direction that separates the pairs does not grow, and only the difference inside the space grows. That the path differs with the precision (Table 9-1) is the result of the growth of the difference inside the space. The numbers are taken from `results/readout_seed_every_step_direction_of_differences_between_precisions_and_seed_orthogonal_product_states_n8_20261216_C.tsv`.

The numbers of the slopes and the differences are taken from `results/readout_seed_every_step_vectors_after_the_seed_and_growth_of_differences_between_precisions_n8_20261216_B.tsv` and `…_B_slopes.tsv`.

**Summary**: What does not depend on the precision is (a) that the no-seed control does not move, (b) that with the seed at every step there is no degeneration to 8 cells, (c) the structure to which the +ε runs with 1/10000 and 1/40960000 settle (the number of cells, $c$, the shares of the pairs; −ε was not run at 256 and 1024 bits and is not included here), (d) that with the seed at every step the 3 pairs stay equal, and (e) that the difference between the runs of different precision grows by a factor of 3 at every step. What differs with the precision is the pair that remains and the step of the fall when the seed is put once, the value of $c$ and the moving back and forth in the alternating runs, and the number of cells of the run with +ε at every step, 1/640000. The alternating runs, even after the difference at the end of the mantissa has grown fully, keep 512 cells and stay at a different value of $c$ for each precision. The $c$ of +ε, 1/40960000 keeps rising at all 3 precisions (by 0.000726, 0.000738, 0.000737 during the last 5,000 steps), and "settle" means that the values up to step 40,000 agree (v1.3).

---

## 10. Relation to published papers and records, and corrections

### 10.1 Relation to [Hex]

The results of [Hex] (hexagon:2612.00191v1) and the runs of this paper do not contradict each other. The runs of this paper support the following 3 points of [Hex] numerically.

- Rate of departure $5/3$: when the seed is made 64 times thinner, the first move is delayed by 8 steps (Section 6.2).
- The unstable direction lies outside the 64 cells of the table: the table with no seed does not move for 40,000 steps, and it does not move under the rounding rule either (Section 3, Section 6.1).
- A perturbation that breaks the symmetry causes development: the values that enter the cells that are 0 in the table move the table (Section 6).

[Hex] does not make a claim about the destination after the collapse. Sections 4–5 of this paper record that destination under the rule of the seed at every step.

### 10.2 Relation to [P1]

[P1] is an observation in which one state was added from outside to the $N = 64$ background (1 seed, $\tau \le 400$). The $N = 64$ seed 1 run in Section 8.1 of this paper shows that this background stays at 512 cells (64 × 8) up to $\tau = 5000$, and is constant at $c = -a - 2.000000970338$. The background of [P1] is a state in which the outer factor remains the table and the inner factor has fallen to 8 cells.

### 10.3 Corrections

| Document | Original statement | Correct content |
|---|---|---|
| [P1] Section 2 | The engine is built with C++20 | It is `-std=c++17` |
| Design specification of v0_1 | The 64-bit exponent is exceeded in about 63 steps | This does not agree with the run records. The v2.0 runs stopped, for $N = 8$ with a seed, at $\tau = 216$ for 256 bits and at $\tau = 376$ for 512 bits, and the smallest component at that time is of order 2 to the power $-10^{9}$–$-10^{10}$ [D1] |
| First version of the 12/13 J₃(K) record | $N = 512$ keeps its form beyond 2,000 steps | An error from looking only at the number of nonzero cells. At 1,750 steps a difference appears between the blocks, and at 2,000 steps only 1 block remains (already corrected in the record) |
| Records of 12/9 and 12/10 | Recorded separately as "C" and "C3" by the indices of the dominant cells | They are two routes to the same 8-cell form, and only the block that falls is different [D2] |
| Records up to 12/14 | The "third jump" of $N = 512$ was treated as an event of the factor that contains the seed | It is the process in which the outer $O_8 \otimes O_8$ falls to 1 cell, triggered by truncation (Sections 8.1 and 8.3) [D2] |
| Section 6 of Rapid Report E (12/1), and the note article "物理の理論を探していたら、いつのまにか数学の異なる分野をつなぐ『たった1行の式』を見つけてしまった話" (`note_triangle_loop_math_AF_synthesis_ja_20261201.md`) (English gloss of the title: "While looking for a theory of physics, I ended up finding 'a formula of just one line' that connects different fields of mathematics") | When a fluctuation that breaks $G_2$ is put in, the state stays near the multiplication table and then falls to "the one-dimensional real numbers" (a crystal of rank 1) | This is a fact about the 9 cases of Rapid Report E (3 kinds of fluctuation on the flow with $\varepsilon = 0.1$, $\eta = 10^{-14}$–$10^{-6}$). The destination changes with the form of the fluctuation. In the runs of this paper, when the seed is put once in 1 cell of the table, the state falls to 8 cells (2×2×2, $c \approx -2$) and does not fall to 1 cell ($c = 0$) (Section 8.1). When the seed is put in all cells at every step, 64–512 cells remain (Section 4). The runs that fall to 1 cell are the run of $O_8 \otimes O_8$ with no seed (Section 8.3) and the run in which a seed 10 times the largest cell was added to the 8-cell state (Appendix A). The rate of departure $5/3$ was confirmed in this paper as well (Section 6.2) |


### 10.4 Relation to the literature on tensor eigenpairs and higher-order power methods (v1.2)

The AI reviews of v1.0 and v1.1 asked for citations of the literature on higher-order power methods, which treat convergence to rank 1. v1.1 wrote that they are not cited because the original papers had not been read (Appendix F). After that, the original papers of Qi [E10], Lim [E11], Kolda–Mayo [E12], and Sasakura [E13] were read in order to write Section 2.5 of v1.4 of [Hex] (Zenodo 10.5281/zenodo.25455733). The relation to this paper is written here within the range that was read.

- **Eigenpairs of symmetric tensors [E10], [E11] and their iteration [E12].** For a real symmetric tensor $\mathcal A$ of order $m$, a solution of $\mathcal A x^{m-1} = \lambda x$, $x^{\mathsf T} x = 1$ is a Z-eigenpair ([E10]) or $l^2$-eigenpair ([E11]). The symmetric higher-order power method (S-HOPM) is $x \mapsto \mathcal A x^{m-1} / \lVert \mathcal A x^{m-1} \rVert$, and the shifted version (SS-HOPM) adds $\alpha x$ to $\mathcal A x^{m-1}$ before normalizing (Algorithms 1 and 2 of [E12]). Inside the space $\mathrm{Sym}^3$ of totally symmetric arrays and the space $\Lambda^3$ of totally antisymmetric arrays, $\mathrm{Tri}$ is 1/4 of the gradient of the quartic invariant $I_{K_4}$ and corresponds to $\mathcal A T^3$ of a symmetric tensor of order 4 on that space (Section 2.5 (a) of [Hex] v1.4). There, the repetition of $\mathrm{Tri}$ is S-HOPM except for the normalization.
- **The states of this paper are outside that range.** The octonion multiplication table $O_8$, the 8-cell states, and the product of three vectors $p_i q_j r_k$ are in neither $\mathrm{Sym}^3$ nor $\Lambda^3$. On the whole space $\mathbb R^{N^3}$, $\mathrm{Tri}$ is not a gradient (the numerical check in Section 2.3 of [Hex] v1.4). Therefore the runs of this paper are not iterations for finding eigenpairs of a symmetric tensor, and the convergence theorem (Theorem 4.4) and the classification of stability (Theorem 4.8) of [E12] do not apply to the runs of this paper. This paper does not use them.
- **The difference in the form of the iteration.** The iteration of [E12] moves a vector $x$ under a fixed tensor $\mathcal A$ and normalizes at every step. The system of this paper multiplies the array itself 3 times, does not divide by a norm, and adds the same value to all cells at every step. The value added is $\sigma\varepsilon\, 2^{E(\tau)}$, matched by a power of 2 to the magnitude of the largest cell (Eq. (2a), Section 2.4). Therefore the seed is not, in absolute magnitude, a constant array that does not depend on the state. It is an array whose ratio to the largest cell is kept larger than $\varepsilon$ and at most $2\varepsilon$. Since the seed breaks the homogeneity of $\mathrm{Tri}$, matching the digits by a power of 2 plays the role of a normalization, as a binary alignment of digits with the largest cell as the standard (up to v1.2 the text said "does not normalize" and "the seed is a constant array that does not depend on the state"). If a constant value were added without matching the digits, the magnitude of the state started from $O_8$ would be $6^{(3^\tau - 1)/2}$ after $\tau$ steps and would reach $2^{941}$ at step 6. The seed of $\varepsilon = 1/10000$ would be $2^{-954}$ times the largest cell, which, relative to the largest cell, is below the end of the mantissa specified as 512 bits (576 bits). It is a different operation from the shift of SS-HOPM (adding $\alpha$ times the state $x$) in that the array added is not proportional to the state.
- **A product state is a fixed point except for the normalization.** For $A_{ijk} = p_i q_j r_k$, $\mathrm{Tri}(A) = |q|^2 (p \cdot r)^2 A$ (Eq. (4)). [E12] states that the convergence of S-HOPM is not guaranteed (Section 3.2 of [E12]). That the state goes toward a product in the runs of this paper (Claim 12) is a fact of the runs, and is not derived from a known convergence theorem.
- **The map of Sasakura [E13].** On totally symmetric rank-3 tensors, $\mathrm{Tri}$ is the same as the cubic map of the renormalization procedure of [E13] (confirmed by comparing the components in Section 2.5 (c) of [Hex] v1.4). The states of this paper are not totally symmetric, so the results of [E13] do not apply directly to the runs of this paper.

Of the literature named by the reviews, the paper of De Lathauwer et al. on the higher-order power method and the paper of Kofidis–Regalia are not cited, because the original papers have not been read (the example of the latter is known only through the description in Section 3.2 of [E12]).

---

## 11. Falsification conditions, limits, and discriminating computations

### 11.1 What this paper says and does not say

- What it says: that the runs behaved in that way under the conditions of Table 3-1, Tables 4-1–4-5, Table 5-1, Table 7-1, and Table 9-1, for $N = 8$ (256, 512, 1024 bits, 40,000 steps) and $N = 64$ (512 bits, 400 steps). That the content of the remaining state lies in the 2×2×2 space (4×4×4 for $N = 64$) in the runs started from the table, and in the 3×3×3 space in the runs started from the 8-cell state.
- What it does not say: that the remaining structure corresponds to spacetime or particles. That it is the same beyond 40,000 steps (400 steps for $N = 64$). That it is the same for $N = 512$. That it is the same for a seed that is not the same value in all cells. That there is an initial value that does not degenerate in a closed system (a system to which no seed is added).

### 11.2 Counterexamples and results that do not fit the claims

The following results narrow the scope of Claims 1 and 3. They are included without being removed.

- The 8-cell state does not spread during 40,000 steps at $\varepsilon = 1/40960000$ (Table 4-2). With alternating, it does not spread even at $1/640000$ (Table 3-1). Claim 3 is conditional on the size and the sign of the seed.
- For $1/640000$ and $1/40960000$ of +ε from the table, the large cells decreased from 512 on the way to 64 (Table 4-1). The $c$ of $1/640000$ has not reached a constant value at 40,000 steps. Whether these 2 runs decrease further beyond 40,000 steps is decided by extending the runs.
- For $1/10000$ of alternating from the table, $c$ continues to fall, and where it settles is not decided at 40,000 steps.
- **The remaining structure has 8 numbers (Section 4.6).** All runs with the seed at every step started from the table enter the 2×2×2 space of the real unit and "the equal sum of the 7 imaginary units", and the runs with constant sign become a product of three vectors inside it. "64–512 cells remain" in Claim 1 is a fact about the number of large cells, and does not mean that the structure of the octonion table remains. The 8 cells to which the state falls when the seed is put once are a state in which two singular values remain, and the destination of +ε at every step (one singular value) has fewer components. The "complex and stable intermediate structure" stated in the Motivation has not been obtained under this rule. Only 1 run, alternating with 1/640000 at 512 bits, keeps two components at 40,000 steps.
- The value of $c$ of the alternating runs, and whether they move back and forth, differ for each precision (Table 9-1). The moving back and forth seen for 1/640000 at 512 bits is absent in the last 5,000 steps at 1024 bits and at 256 bits. Claim 4 is a fact about the 512-bit run, and it cannot be said that alternating gives moving back and forth. What is common to the 3 precisions is that 512 cells remain.
- For $1/640000$ of +ε from the table, the number of remaining cells differs for each precision (169, 64, 512).
- Seed 3 (in all cells, only once) does not degenerate in 5,000 steps (Table 8-3). From the runs of this paper it cannot be said that "to avoid degeneration it is necessary to keep adding at every step". What can be said is "with a seed put once in one place the state degenerates, and with a seed put in all cells at every step the state does not degenerate for 40,000 steps".
- **Many of the runs started from the 8-cell state do not enter the 2×2×2 space (Table 4-4).** For 16 of the 18 runs, the share outside the 2×2×2 space is 0.77–1.00 at step 40,000. The remaining 2 runs (±ε, 1/10000 from the 8 cells of seed 2) approach it to $7 \times 10^{-7}$. The abstract and Claim 3 of v1.0 said "the 18 runs do not enter" and "the distinction of the pair remains", which did not agree with this section and with Fact 9 of Section 4.6 (corrected in v1.1). It cannot be said that "all runs with the seed at every step enter the same 2×2×2 space". What can be said is that the runs started from the table enter the 2×2×2 space, and the runs started from the 8-cell state enter the 3×3×3 space.
- The $c$ of Eq. (5) and the $c$ of the run disagree by more than $10^{-3}$ in 3 of the 10 alternating runs that became a product (maximum 0.073). The state after the seed is added is slightly off a product, and the difference between the formula and the direct computation on that state (maximum 0.030) is of the same order as this disagreement. On the state before the seed is added, the formula agrees with the direct computation (Facts 13–15 of Section 4.6). A computation that compares the two directly on the same step has not been done (Section 11.3). Eq. (5) is not a formula for the $c$ of the run itself, but a formula for the state before the seed is added.
- The 9 runs of −ε at every step were run by the method of restarting v0_3 one step at a time. In v1.0 they had not been checked against the −ε path of v0_4. They were checked in v1.1, and all 9 runs agree (Section 2.7).
- Some of the values of $c$ and of the numbers of large cells of the long runs differ with the precision (Table 9-1). The system of this paper is a system in which the difference at the end of the mantissa grows by a factor of 3 at every step, and the paths beyond steps 150–320 are separate for each precision. Of the values at step 40,000, those common to the 3 precisions are (a)–(e) of the summary of Section 9.1. The values of $c$ and the numbers of cells at 512 bits written in items 1, 4 and 6 of the abstract, in Claim 4 and in Figure 1 are facts of the runs at that precision and are not quantities independent of the precision.
- The rate at which the difference at the end grows in the run of $O_8 \otimes O_8$ with no seed (about 0.29 bits per step) does not match the rate of the run in which seed 1 was put once (1.585 bits per step) (Section 8.3). The reason is not known.
- The seed at every step is an operation that adds values from outside the system, and the system is not closed. An initial value that does not degenerate in a closed system has not been found in this paper.

### 11.3 Discriminating computations

| Computation | What it discriminates | Judgment |
|---|---|---|
| Run the 9 runs of −ε at every step with v0_4 and check them against the one-step-at-a-time runs of v0_3 | Whether the −ε path of v0_4 agrees with v0_3 | Counted as verified if the state files agree byte for byte. **Carried out in v1.1: all 9 runs agree (Section 2.7)** |
| Extend seed 3 (only once) to 40,000 steps | Whether the state remains for 40,000 steps with a seed put only once | If it remains, adding at every step is not a condition for avoiding degeneration. If it falls to 8 cells, adding at every step is having an effect |
| Extend +ε $1/640000$ and alternating $1/10000$ from the table beyond 40,000 steps | Where $c$ settles | Record the step at which a constant value is reached and the value |
| Runs at $N = 64$ with the strength of the seed made equal to that of $N = 8$ ($\varepsilon = 1/640000$ and so on. When the same $\varepsilon$ is added to all cells, the share of the sum of squares of the seed at $N = 64$ is 8 times that at $N = 8$) | Whether the difference between $N = 8$ and $N = 64$ of Section 7 (rising in one stage) comes from the size of the system or from the strength of the seed | If it rises in one stage with the strength made equal too, it comes from the size |
| Run under the same rule from an array that is not the octonion table but has the same magnitude and the same number of cells | Whether entering 2×2×2 and becoming a product is specific to the octonion table | If another array also enters a space of the same form and becomes a product, it is not specific |
| Add at every step a seed that is not the same value in all cells but has a form that distinguishes the imaginary units (a seed that has values also on the 448 cells that are 0 in the table and values that differ for each imaginary unit; a seed proportional to the table and a seed put only in the 64 cells of the table cannot be used, because their result is decided by the formulas; the paragraph "Hypothesis set up from the claims", v1.3) | Whether there is a seed at every step under which the distinction of the 7 imaginary units remains | If the state remains for 40,000 steps with the share outside the 2×2×2 space larger than the lower bound, there is a seed at every step that keeps the distinction of the imaginary units |
| Add the seed at every step only to the 448 cells that are 0 in the table ($N = 8$) | Whether what causes the development is the values that enter the cells that are 0 in the table (Claim 5) | If the same moves appear at the same steps as in the run with the seed added to all 512 cells, the part added to the 64 cells of the table has no effect. **Carried out in v1.1: the first valley is at the same step with the same depth in all 9 pairs. The destination after that differs (Section 6.3)** |
| Advance by only 1 step from the saved state at $s = 40000$, and compare the $c$ of the run at that step with Eq. (5) on the same state | Whether the difference between Eq. (5) and the $c$ of the run (maximum 0.073 for alternating) comes only from the departure from a product of the state after the seed is added | If the $c$ of the run agrees with the $c$ computed directly from the state after the seed is added, and the difference from the formula is the value of Fact 14, it comes only from the departure |
| Read at every step the share outside the 2×2×2 space for the runs started from the table ($s = 0$–$60$. A run that saves the state at every step is needed) | The outlook that the components of the table are overtaken by the components inside the space (Section 4.6) | If the share outside falls by a constant ratio at every step, it fits the outlook |
| Extend the 2 runs of $N = 64$ beyond 400 steps (about 35 seconds per step. About 39 hours per run for 4,000 steps) | The form at which the vectors of +ε stop, and whether alternating separates into two components | Judged by the share of the second singular value of the unfolding and by the 4 coefficients |
| Do the 3 alternating runs at precisions other than 256, 512, and 1024 (384, 768 bits, and so on) | How many values of $c$ the alternating runs have across precisions | If there are precisions that fall to the same value, the value of $c$ is selected from a finite number of destinations. If all are different, the destinations are distributed continuously |

---

## 12. Next tasks

**Main task (the task of the next paper)**

1. In a system in which the seed is kept being put in and a structure remains, put one state or several states from outside, test what happens, and examine whether physical quantities such as translation can be read out. Carrying out the experiments and figures of [P1] on the "added state" (the 18 figures of [P1]: Figures 3-1–3-3, 4-1–4-5, 5-1, 5-2, 6-1–6-5, 7-1, the lower panel of 7-2, and 9-1: how the state remains, its spread, and the dimension, movement, and folding back of the phase) against the background of this paper is the task of the next paper. It is not done in this paper.

**To be confirmed before the main task**

2. Whether it is the same in a large system. +ε at every step for $N = 64$ was confirmed in Section 7 (all cells stay large, and the content is a product of three vectors). Alternating for $N = 64$ was also confirmed in Section 7 (a different product whose form does not change from step 30). Both $N = 64$ runs go up to 400 steps, and the steps beyond that, and $N = 512$, have not been run.
3. The content of the remaining structure. In Section 4.6 it was read that the states with the seed at every step started from the table enter the 2×2×2 space, and with constant sign become a product of three vectors inside it. What is to be confirmed next is whether a structure larger than 2×2×2 remains with a seed of a form that distinguishes the imaginary units (Section 11.3). Whether the phase keeps rotating in the two-component state of alternating with 1/640000 at 512 bits is also to be read.
4. Whether it is the same when the precision is changed. For $N = 8$ it was confirmed in Section 9.1 (the absence of degeneration is common, and the value of $c$ for alternating differs for each precision). For $N = 64$ it has not been run.

**Extensions**

5. The thinness and the sign of the seed. The case in which the first sign of alternating is set to −, and the relation between the step at which the 8-cell state breaks and the thinness.
6. Which state to choose as the background. A state that has become a product of three vectors does not change its direction under $\mathrm{Tri}$ (Eq. (4)). As a background for reading the change of an added state, it is a background that itself causes nothing. The only states that are not a product at step 40,000 are alternating with $\varepsilon = 1/640000$ at 512 bits started from the table (two components inside the 2×2×2 space. The path differs for each precision) and the 8 runs that remained as 8 cells. The choice of the background is decided after seeing the results of the runs with a seed of a form that distinguishes the imaginary units (Section 11.3).

**Experiments not included in the scope of this paper**

The experiments in which a seed or a state is added later to a state in the middle of its development (the series of 20 runs of strengths for $N = 8$, the 36 runs of combinations of adding once more, and the 3 runs of $N = 64$ stopped on the way) belong to Main task 1. They are not included in the claims of this paper, and only their record is listed in Appendix A. They are treated in the next paper.

---

## Cited works and their relation to this paper

| Reference | Content this paper uses | Content this paper adds |
|---|---|---|
| [Err] | The run system with no normalization and multiprecision. The record of the misreadings that occurred in the system with norm normalization at every step | The functions of saving all digits and of the seed at every step. The method of separating aliases by a control with no seed |
| [P1] | The $N = 64$ background and the method of adding a state from outside | That this background can be read as a sum of factors. Main task 1 transfers the method of [P1] to the system with the seed at every step |
| [Hex] | That $O_8$ is a crystal, the rate of departure $5/3$, and that the unstable direction lies outside the table | Numerical support for the 3 points, and the record of the destination after the collapse |
| [Res] | The view that places the resolution on the side of the readout | The result that the table does not move under a rule that only lowers the resolution (the rounding rule) |
| [E1], [E2] | Interval arithmetic, and multiprecision arithmetic with correct rounding. This paper does not use them. They are listed as objects of comparison (Section 2.2) | – |
| [E3] | Multiprecision arithmetic. The specification that truncates results | – |
| [E4], [E5] | The finding that, in systems sensitive to initial values, double-precision results need to be confirmed by raising the precision | The record that in this system the precision becomes a parameter that decides "which candidate is selected and when it is selected" (Table 8-2, Table 9-1). In the runs in which the seed is put once, the pair that remains and the step of the fall differ for each precision, and in the runs in which the alternating seed is put at every step, the value of $c$ differs for each precision. The absence of degeneration, and the structure in which the state settles with +ε at every step, 1/10000 and 1/40960000, are the same at the 3 precisions |
| [E10], [E11], [E12], [E13] | Eigenpairs of symmetric tensors, the symmetric higher-order power method and its shifted version, and the cubic map on totally symmetric rank-3 tensors (read and added in v1.2) | The states of this paper are neither totally symmetric nor totally antisymmetric and are outside the range of these theories. The record of runs in which the state goes toward a product under an iteration without normalization that adds a constant seed at every step (Section 10.4) |
| [E6] | The basics of floating-point rounding and cancellation | – |
| [E9] | The octonion multiplication table and the exceptional Jordan algebra J₃(O) | The result of comparing $O_8$ and J₃(K) as initial values of the same operation $\mathrm{Tri}$ (Section 8.5) |
| [M1] | Cartan's cubic forms and planes. The same triangle structure as the crystals of $\mathrm{Tri}$ | Lemma 2.8 of [M1] showed that, for a harmonic eikonal cubic form $d$ ($|x \circ x|^2 = c|x|^4$, dimension $N$), the triangle $T(d)_{ilp} = \sum d_{iam} d_{pab} d_{lbm}$ satisfies $T(d) = \dfrac{c(2-N)}{4}\, d$. This $T$ is the same contraction as the $\mathrm{Tri}$ of this paper on symmetric tensors. On the trace-0 part of J₃(K), $N = 3d + 2$ and $c = 1/6$, so the coefficient is $-d/8$, which agrees with $\mathrm{Tri}(h_0) = -(d/8)\, h_0$ of Section 8.5 (the $c$, $d$, and $N$ in this row are the symbols of [M1], and are different from the $c(\tau)$ and the array size $N$ of this paper). What this paper adds is the record of the lifetime when $\mathrm{Tri}$ is repeated starting from this crystal (3–30 steps with a seed, 150–500 steps with no seed) |
| [LV] | The G₂ identities of algebra-valued fields. It was the occasion for trying J₃(K) | The result that the structure tensor of J₃(K) is shorter-lived than $O_8$ under the repetition of $\mathrm{Tri}$ |

---

## References

### Self-citations (published)

- **[Err]** N. Kihara, "Re-Verification of the 3D Cubic Triangle-Loop Product Without Per-Step Norm Normalization Using an Unlimited-Exponent Multiprecision Engine, and Erratum Audit of 33 Prior Papers," v1.0, Zenodo (2026-12-06). Version DOI: 10.5281/zenodo.24886184, Concept DOI: 10.5281/zenodo.24886183.
- **[P1]** N. Kihara, "Observation Experiment of Adding One State from Outside to a Stable Background of the 3D Cubic Triangle-Loop Product ($N = 64$)," v1.0, Zenodo (2026-12-07). Version DOI: 10.5281/zenodo.24932091, Concept DOI: 10.5281/zenodo.24932090.
- **[Hex]** N. Kihara, "Symmetry Required by Attraction: Saddle-Type Singularities of the Triangle-Loop Tensor Map and the Necessary Junction of Lie Theory, the Golden Field and the Octonions," Hexagon, hexagon:2612.00191v1 (2026-12-02). Zenodo v1.1 Version DOI: 10.5281/zenodo.24735447, Concept DOI: 10.5281/zenodo.24734461.
- **[Res]** N. Kihara, "The Observer's Resolution Is a Gauge: A Thought Experiment That Reads the Harmonic Order in Reverse, and the Prediction of a Theory Assembled from Known Symmetries," v1.0, Zenodo (2026-11-10). Version DOI: 10.5281/zenodo.24097612, Concept DOI: 10.5281/zenodo.24097611.

### Self-citations (cited as history; the chapter "Research history")

They are not used as grounds for the claims of this paper. The DOI is the Version DOI of each paper.

- **[H1]** N. Kihara, "Geometric Formulation of 4-Dimensional Space via Central Projection," Zenodo (2026-04-05). DOI: 10.5281/zenodo.19427780.
- **[H2]** N. Kihara, 5 research notes on the delay circuit model, Zenodo (2026-04-12): "An Information-Theoretic Framework for Information Transmission" DOI: 10.5281/zenodo.19534345 / "Symmetries Inherent in the Delay Circuit Model" DOI: 10.5281/zenodo.19534347 / "Realization of Simple Harmonic Oscillation and Sinusoidal Waves in the Delay Circuit Model" DOI: 10.5281/zenodo.19534349 / "Realization of Perfectly Elastic Collision in the Delay Circuit Model" DOI: 10.5281/zenodo.19534353 / "Realization of a Wave Packet Collapse Model in the Delay Circuit Model" DOI: 10.5281/zenodo.19534355.
- **[H3]** N. Kihara, "An Observation on the Structural Correspondences between Signal/Control Theory and Quantum Mechanics, Quantum Optics, and Open Quantum Systems," Zenodo (2026-06-03). DOI: 10.5281/zenodo.20521599.
- **[H4]** N. Kihara, "Conserved Quantities and Uncertainty as Phase-Space Area: A Unified Viewpoint of Symplectic Symmetry, Wick Rotation, and Stone's Theorem," Zenodo (2026-06). DOI: 10.5281/zenodo.20521567.
- **[H5]** N. Kihara, the dual geometry series, Zenodo (2026-06-14): "Position Had Never Been Read: Sign Sectors, Duality Theorems, the Readout Hierarchy, and the Derived Clock (Dual Geometry of Wavelength and Frequency Spaces, Paper 13)" DOI: 10.5281/zenodo.20690213 / "The Choice of Time Direction and the Stage for Amplitudes: the Marking Theorem, Derived Z4 Phases, Inversion Holonomy, and the Canonical Counting Theorem (Dual Geometry of Wavelength and Frequency Spaces, Paper 14)" DOI: 10.5281/zenodo.20690214 / "Projection onto xyztRQ: Construction and Machine Verification of the Map and Inverse Map from the Discrete Dual System to Spacetime Coordinates (Dual Geometry of Wavelength and Frequency Spaces, Paper 15)" DOI: 10.5281/zenodo.20690216 / "An Exact Reduction of the Measure Problem: Finite Decomposition into Interference Granularity, Event Structure, and Conditioning (Dual Geometry of Wavelength and Frequency Spaces, Paper 16)" DOI: 10.5281/zenodo.20690373.
- **[H6]** N. Kihara, "Linear Simplexification by Square-Quantity Readout and a Dimension-wise Organization of Curvature-Correction Candidates," Zenodo (2026-06-21). DOI: 10.5281/zenodo.20785540.
- **[H7]** N. Kihara, "On the Connection Between the Conjugate Complex Norm and Square-Quantity Readout," v0.5, Zenodo (2026-07). DOI: 10.5281/zenodo.21127200.
- **[H8]** N. Kihara, "Discovery of Finite-Order Resonance in Iterated Exchange Scattering: Identifying Sharp Peaks near Fine-Structure-Constant Inverse Values 137 and 128 with a Reproducible Wave-Packet Model," Zenodo (2026-07-18). DOI: 10.5281/zenodo.21421367.
- **[H9]** N. Kihara, "Dynamics of a Self-Consistent Relational-Wave Closed System: From the Local Instability of the 90-Degree Relative Equilibrium to Inflation, Spontaneous Symmetry Breaking, Grassmann Geometry, Terminal Universality and Relationalism," Zenodo (2026-09-12). DOI: 10.5281/zenodo.22729147. In the same series, "Anonymity and the Minimal Unit of Information: A Single Wave Cannot Carry Information, and the Minimal Zero-Closure Block (Two-Wave +-i Pair) Carries the S_N-Invariant Type (Exploratory Paper)" DOI: 10.5281/zenodo.22729128.
- **[H10]** N. Kihara, "A Finite Complete-Relation Closed System with Time Evolution as Vertices: Exact Minimal Closure at N=1, K=4 under U^K=I and Complete-Network Analysis of Even and Odd Harmonics," v1.2, Zenodo (2026-09-15). DOI: 10.5281/zenodo.22763330.
- **[H11]** N. Kihara, "A Map from a Set of Complex Numbers to Spacetime (1+3): Readout by Quaternions and Partial Projection," v1.1, Zenodo (2026-10-18). DOI: 10.5281/zenodo.23452319.
- **[H12]** N. Kihara, "Relational Readout of Quaternions and Crystallization as Inflation: Anonymity-Preserving Autonomous Structuring and Partial Projection," v1.1, Zenodo (2026-10-21). DOI: 10.5281/zenodo.23523238.
- **[H13]** N. Kihara, "Did We Understand Complex Numbers Correctly? Where the Amplitude Lives, the Imaginary Reading, and Attribution across ℂ → ℍ → 𝕆," v1, Zenodo (2026-10-23). DOI: 10.5281/zenodo.23585437.
- **[H14]** N. Kihara, "Spontaneous Selection of Quaternionic and Octonionic Crystals, Cascade Melting, and Bimodal View-Angle Splitting under the Triangle-Loop Product on Cubic Arrays (Rapid Communication)," v1.0, Zenodo (2026-11-28). DOI: 10.5281/zenodo.24614041. Among the numbers of this rapid communication, those from double-precision computations that divide by the norm at every step were re-verified in [Err]. What this paper cites is only the description of the reason for choosing the rank-3 array and the triangle loop.
- **[H15]** N. Kihara, "The Axiom System of the Kihara Theory" and "The Point Reached by the Kihara Theory" (2026-11-27, no DOI). In the repository at `関連研究/Chandrasekaran_Venkatesa/木原理論との比較/`.

### Unpublished records (in the same repository)

- **[D1]** "Design history and design: the Tri run system, from norm normalization at every step to unlimited-exponent multiprecision and the seed at every step" (2026-12-15). `設計経緯と設計_Tri走行系_毎歩ノルム正規化から無制限指数多倍長と毎歩の種まで_20261215.md`
- **[D2]** "Experimental results: the series with the way of putting the seed made uniform (N = 8, 64, 512): independence of each factor, and the collapse of the table" (2026-12-14). `実験結果_種の入れ方をそろえた系列_N8_N64_N512_因子ごとの独立と表の崩れ_20261214.md`
- **[D3]** "Experimental results: initial-value search: J₃(K) with no seed and with a seed (on hold)" (2026-12-13). `実験結果_初期値探索_J3Kの種なしと種あり_保留_20261213.md`
- **[D4]** "Experimental results: readout of saved states: sum of squares, transitions, and the difference from the side that fell" (2026-12-14). Sections 10–12 record the author's explanation of the connection with the earlier research. `実験結果_保存済み状態の読出し_二乗和と転移と落ちた側との差_20261214.md`

### External references

- **[E1]** F. Johansson, "Arb: Efficient Arbitrary-Precision Midpoint-Radius Interval Arithmetic," *IEEE Transactions on Computers* **66**(8), 1281–1292 (2017). DOI: 10.1109/TC.2017.2690633
- **[E2]** L. Fousse, G. Hanrot, V. Lefèvre, P. Pélissier, and P. Zimmermann, "MPFR: A Multiple-Precision Binary Floating-Point Library with Correct Rounding," *ACM Transactions on Mathematical Software* **33**(2), Article 13 (2007). DOI: 10.1145/1236463.1236468
- **[E3]** T. Granlund and the GMP Development Team, *GNU MP: The GNU Multiple Precision Arithmetic Library*, Version 6.3.0 (2023). https://gmplib.org/
- **[E4]** S. Liao, "On the reliability of computed chaotic solutions of non-linear differential equations," *Tellus A* **61**(4), 550–564 (2009). DOI: 10.1111/j.1600-0870.2009.00402.x
- **[E5]** D. H. Bailey, R. Barrio, and J. M. Borwein, "High-precision computation: Mathematical physics and dynamics," *Applied Mathematics and Computation* **218**(20), 10106–10121 (2012). DOI: 10.1016/j.amc.2012.03.087
- **[E6]** D. Goldberg, "What Every Computer Scientist Should Know About Floating-Point Arithmetic," *ACM Computing Surveys* **23**(1), 5–48 (1991). DOI: 10.1145/103162.103163
- **[E9]** J. C. Baez, "The Octonions," *Bulletin of the American Mathematical Society* **39**(2), 145–205 (2002). DOI: 10.1090/S0273-0979-01-00934-X
- **[E10]** L. Qi, "Eigenvalues of a real supersymmetric tensor," *Journal of Symbolic Computation* **40**, 1302–1324 (2005). DOI: 10.1016/j.jsc.2005.05.007
- **[E11]** L.-H. Lim, "Singular values and eigenvalues of tensors: a variational approach," in *Proceedings of the IEEE International Workshop on Computational Advances in Multi-Sensor Adaptive Processing (CAMSAP '05)*, Vol. 1, 129–132 (2005). arXiv:math/0607648
- **[E12]** T. G. Kolda and J. R. Mayo, "Shifted power method for computing tensor eigenpairs," *SIAM Journal on Matrix Analysis and Applications* **32**(4), 1095–1124 (2011). DOI: 10.1137/100801482, arXiv:1007.1267
- **[E13]** N. Sasakura, "A renormalization procedure for tensor models and scalar-tensor theories of gravity," *International Journal of Modern Physics A* **25**, 4475–4492 (2010). DOI: 10.1142/S0217751X10050433, arXiv:1005.3088
- **[M1]** Robert R. MacGregor, "On the planes of Cartan's cubics and the missing seven," Hexagon, hexagon:2611.01171v3 (math.RA, first version 2026-11-27, v3 2026-11-29). https://hexagonmath.org/2611.01171v3
- **[LV]** Yuri Ximenes Lecca and Willian Goulart Gomes Velasco, "Algebra-Valued Yang-Mills-Type Theories: Polynomial Obstructions and Holonomy Reductions," Hexagon, hexagon:2611.00413v2 (math-ph, 2026-11-13). https://hexagonmath.org/2611.00413v2

[E1] and [E2] are implementations of interval arithmetic and of multiprecision with correct rounding, and are a different scheme from the engine of this paper (truncation of GMP). They are listed as objects of comparison. The reference numbers [E1]–[E9] use the same numbers as [P1]. [E10]–[E13] were added in v1.2.

---

## Appendix A: List of all computations, and use in this paper

This is the list of the runs performed on 12/12–12/15 and of the runs of 12/17 added in v1.1. "Use in this paper" shows whether the run was used for the claims of this paper.

| Run folder (under `unified_engine_v2/`) | Content | Number of runs | Use in this paper |
|---|---|---|---|
| `bigexp_v0_3_sparse_fullsave/runs/verify_resume_exact_n64_tau5000_20261212` | Verification of resuming in v0_3 ($N = 64$, seed 1). The continuous run of 5,000 steps is the $N = 64$ seed 1 run of Section 8.1 | 3 | Section 2.7, Section 8.1, Section 10.2 |
| `…/n512_uniform_thin_seed_tau5000_20261212` | $N = 512$ seed 2, 5,000 steps | 1 | Section 8.1 |
| `…/n8_n64_same_form_series_tau5000_20261214` | $N = 8$ seed 1 and seed 2, $N = 64$ seed 2 | 3 | Sections 8.1 and 8.2 |
| `…/n8_n64_no_seed_tau5000_20261214` | $N = 8$ and $64$, no seed | 2 | Sections 8.1 and 8.3 |
| `…/n8_n64_no_seed_precision_check_tau5000_20261214` | No seed at 256 and 1024 bits | 4 | Section 8.3 |
| `…/n8_seed3_thin_seed_on_every_cell_20261215` | Seed 3 (once on all cells). 6 runs that put it on the table, and 12 runs that put it on the state at $\tau = 5000$ | 18 | The 6 runs that put it on the table: Section 8.4. The remaining 12 runs are record only (experiments that add afterwards) |
| `…/n8_seed_on_every_cell_at_every_step_20261215` | +ε at every step, 5,000 steps (including 1 control run) | 10 | Section 2.7. The first half of the 40,000-step runs |
| `…/n8_seed_on_every_cell_at_every_step_extend_to_40000_20261215` | +ε at every step, 40,000 steps | 9 | Sections 3–4 |
| `…/n8_seed_on_every_cell_at_every_step_minus_and_alternating_20261215` | −ε at every step, alternating, 40,000 steps | 18 | Sections 4–5 |
| `…/n8_round_every_cell_to_grid_at_every_step_20261215` | Rounding rule, 40,000 steps (including 1 control run) | 10 | Section 6.1 |
| `…/n8_add_strong_seed_at_tau5000_strength_series_20261215` | Add the seed once to the state at $\tau = 5000$. Series of strengths | 20 | Record only. The next paper |
| `…/n8_add_seed_again_at_tau5000_all_combinations_20261215` | Add the seed once more to the state at $\tau = 5000$. Combinations | 36 | Record only. The next paper |
| `…/n64_add_seed_at_tau5000_same_combinations_as_n8_20261215` | The same thing at $N = 64$. Stopped partway | 3 | Record only. Incomplete |
| `bigexp_v0_4_sparse_seed_every_step/runs/check_n8_v0_4_vs_v0_3_stepwise_runs_20261215` | Comparison of v0_4 with v0_3 (no arguments 1, +ε 9, alternating 9) | 19 | Section 2.7, Section 3 |
| `…/n8_no_seed_controls_same_conditions_as_seed_every_step_to_40000_20261215` | No-seed controls, 40,000 steps | 3 | Section 3 |
| `…/n8_seed_every_step_precision_256_and_1024_to_40000_20261215` | From the table at $N = 8$, 256 and 1024 bits (no seed, seed 1 put once, 3 runs of +ε at every step, 3 alternating runs), and 1 control run at 512 bits | 17 | Section 9.1 |
| `…/n64_seed_on_every_cell_at_every_step_plus_and_alternating_20261215` | $N = 64$, seed at every step. +ε and alternating, both completed at 400 steps (+ε on 12/15 15:18–19:09, alternating 19:31–23:12. For alternating, the first attempt, started at 19:09, was interrupted at 2 steps by the end of the session that had launched the run, so that folder was deleted and the run was started again from the beginning. Recorded in `progress.txt`) | 2 | Both runs: Section 7 |
| (computation that does not use the engine) `initial_value_search_jordan_j3_*_20261213.py` | J₃(K) with no seed and with seed | – | Section 8.5 |
| `bigexp_v0_4_sparse_seed_every_step/runs/check_n8_v0_4_vs_v0_3_stepwise_runs_minus_sign_20261217` | v1.1: comparison of the 9 runs of −ε at every step and 1 run with no arguments of v0_4 with the step-by-step runs of v0_3 | 10 | Section 2.7, Section 11.2 |
| `bigexp_v0_5_sparse_seed_every_step_on_chosen_cells/runs/check_n8_v0_5_20261217` | v1.1: checks of v0_5 (6 runs for whether it agrees with v0_4 without the option, 9 runs comparing the first 4 steps with the option against the exact computation with rational numbers, and 9 runs applying the same comparison to v0_4) | 24 | Section 2.7 |
| `bigexp_v0_5_sparse_seed_every_step_on_chosen_cells/runs/n8_seed_at_every_step_only_on_the_448_cells_that_are_zero_in_the_table_to_40000_20261217` | v1.1: the seed added at every step only to the 448 cells that are 0 in the table ($N = 8$, 512 bits, 40,000 steps, 3 signs × 3 sizes) | 9 | Section 6.3, Table 6-1, Claim 5 |

Readouts added in v1.1 (no new runs): `readout_seed_every_step_share_outside_the_invariant_spaces_with_all_saved_digits_n8_n64_20261217.py` (share outside the spaces with all saved digits. Section 4.7), `readout_seed_every_step_second_singular_value_share_largest_of_the_three_unfoldings_20261217.py` (the largest of the 3 unfoldings. Section 4.7), `readout_n8_seed_at_every_step_only_on_the_448_cells_vs_on_all_512_cells_to_40000_20261217.py` (Table 6-1).

Check added in v1.3 (no new runs; exact integer computation): `check_octonion_table_support_of_64_cells_is_closed_under_tri_so_a_seed_on_those_cells_never_reaches_the_448_zero_cells_and_table_proportional_seed_stays_in_the_two_amplitude_family_exact_20261221.py` (that the $\mathrm{Tri}$ of an array on the 64 cells of the table has values only on the 64 cells, and that with a seed proportional to the table the state does not leave the family of 2 amplitudes; the hypothesis set up from the claims, Section 12). The output is the `.txt` of the same name in `results/`.

Figures of the runs kept as record only:

![Figure A-1: Add the seed once to the state at τ = 5000. Series of strengths (N = 8, record only)](results/readout_n8_add_strong_seed_at_tau5000_strength_series_20261215.png)

![Figure A-2: Add the seed once more to the state at τ = 5000. 36 runs of combinations (N = 8, record only)](results/readout_n8_add_seed_again_at_tau5000_all_combinations_20261215.png)

Main points of the results of the runs kept as record only: when the seed is added once to $(0,1,0)$ of the 8-cell state, for a ratio to the largest cell of 1/1000–1, the state returns to $c = -2$ in 2–5 steps and the same 8 cells remain. At ratio 10, only the 1 cell $(0,1,0)$ remains ($c = 0$). When the seed is added to the no-seed table ($\tau = 5000$), the state falls to another 8 cells or to 4 cells.

---

## Appendix B: Reproduction procedure

The working folder is `次元の生成構造/四元数と八元数の倍音・中心位相・波の広がり_20261204/`.

1. Building the engines: `make` in `unified_engine_v2/bigexp_v0_3_sparse_fullsave/` and `unified_engine_v2/bigexp_v0_4_sparse_seed_every_step/` (GMP 6.3.0, `-std=c++17 -O3`).
2. Background runs (12/14): `bigexp_v0_3_sparse_fullsave/run_n8_n64_same_form_series_tau5000_20261214.py`, `run_n8_n64_no_seed_tau5000_20261214.py`, `run_n8_n64_no_seed_precision_check_tau5000_20261214.py`.
3. Seed at every step ($N = 8$): in the same folder, `run_n8_seed_on_every_cell_at_every_step_20261215.py`, `…_extend_to_40000_20261215.py`, `…_minus_and_alternating_20261215.py`.
4. Rounding rule: `run_n8_round_every_cell_to_grid_at_every_step_20261215.py`.
5. Seed 3: `run_n8_seed3_thin_seed_on_every_cell_20261215.py`.
6. Check of v0_4 against v0_3, and the no-seed controls: `bigexp_v0_4_sparse_seed_every_step/check_n8_v0_4_vs_v0_3_stepwise_runs_20261215.py`, `run_n8_no_seed_controls_same_conditions_as_seed_every_step_to_40000_20261215.py`.
7. $N = 64$: `bigexp_v0_4_sparse_seed_every_step/run_n64_seed_on_every_cell_at_every_step_plus_and_alternating_20261215.py 400`.
8. Readout: `readout_n8_*_20261215.py` directly under the working folder. The outputs are the `.txt`, `.json`, `.tsv` and `.png` of the same name in `results/`.
9. Figures 1, 3-1, 4-1, 4-3, 4-4 and C-1: `plot_paper_seed_every_step_figures_comparable_to_paper1_20261215.py`. The outputs are the `.png` in `results/paper_seed_every_step_figures_20261215/` and the `.tsv` of the numbers for each figure. It reads the `states/` of the runs and the readout of [P1], `unified_engine_v2/bigexp_v0_1/runs/paper1_readouts_v1/bg_generation.json`.
10. Comparison of precisions: `bigexp_v0_4_sparse_seed_every_step/run_n8_seed_every_step_precision_256_and_1024_to_40000_20261215.py` (17 runs). Figures 9-1 and 9-2 and Table 9-1 are made by `plot_paper_seed_every_step_n8_precision_256_512_1024_comparable_to_paper1_20261215.py`.
11. Figures 7-1–7-5 for $N = 64$: `plot_paper_seed_every_step_n64_figures_comparable_to_paper1_20261215.py`. It reads the `states/` of $N = 64$ in all digits and saves the readout to `results/paper_seed_every_step_figures_20261215/n64_state_readout.json`.
12. Singular values of the unfoldings, and the 2×2×2 and 3×3×3 spaces (Section 4.6, Figure 4-5, Table 4-3, Table 4-4): `readout_seed_every_step_singular_values_of_the_three_unfoldings_n8_n64_20261215.py`. The outputs are the `.tsv`, `.txt` and `.png` of the same name in `results/`, and the following 4. `…_real_unit_and_sum_of_imaginary_units` (share outside the 2×2×2 space, and the ratio of the vectors), `…_n8_first_vectors` (the 8 components of the first vector for $N = 8$), `…_n8_runs_from_the_8_cell_states_3x3x3_space` (share outside the 3×3×3 space), `…_n64_first_vector_in_the_4_dimensional_space` (the 4 coefficients for $N = 64$. Section 7).
13. Compute $c$ of Eq. (5), and the share of the pairs and the number of large cells for $N = 64$, from the vectors that were read, and compare them with the values of the runs (Table 4-5, Section 7): `readout_seed_every_step_c_and_pair_shares_from_the_three_vectors_n8_n64_20261216.py`. It reads the outputs of item 12 and the `trajectory.tsv`, `seed_every_step.tsv` and `per_step.tsv` of the run folders.
14. Readout of the state after the seed is added (Facts 13–15 of Section 4.6), and how the differences between runs of different precisions grow (Section 9.1): `readout_seed_every_step_vectors_after_the_seed_and_growth_of_differences_between_precisions_n8_20261216.py`. It reads only the saved states. The direction of the differences between runs of different precisions (Section 9.1) and the check of Eq. (6) (Facts 16 and 17 of Section 4.6) are in `readout_seed_every_step_direction_of_differences_between_precisions_and_seed_orthogonal_product_states_n8_20261216.py`.
15. Typesetting (.tex and .pdf of the Japanese version and the English version): `build_tex_and_pdf_of_paper_seed_every_step_20261216.py`.
16. The Unity viewer (Section 2.9): the conversion of the saved states is `unity_tri_state_viewer_20261212/tools/export_states_for_unity_viewer_20261212.py`, and the build is `Unity/build_webgl.sh` directly under the repository.
17. The digits that GMP actually holds (Section 2.2, v1.2): `check_gmp_mantissa_bits_held_for_precision_256_512_1024_limbs_and_smallest_increment_kept_by_addition_20261221.cpp`. The build line is at the head of the file. The output is the `.txt` of the same name in `results/`.
18. The condition on the seeds usable for the verification (the hypothesis set up from the claims, v1.3): `check_octonion_table_support_of_64_cells_is_closed_under_tri_so_a_seed_on_those_cells_never_reaches_the_448_zero_cells_and_table_proportional_seed_stays_in_the_two_amplitude_family_exact_20261221.py`. The output is the `.txt` of the same name in `results/`.

The state files in the middle of the runs (`states/`) are large, so they are not put in the repository. The trajectories (`trajectory.tsv`, `seed_every_step.tsv`) and the outputs of the readouts are put in it.

---

## Appendix C: List of figures, and correspondence with the figures of [P1]

All the text inside the figures is in English.

### C.1 Figures of this paper

| Figure | File (under `results/`) | Program that made it | Correspondence with the figures of [P1] |
|---|---|---|---|
| 1 | `paper_seed_every_step_figures_20261215/fig1_claims_panel.png` | `plot_paper_seed_every_step_figures_comparable_to_paper1_20261215.py` | – |
| The 21 screens of Appendix E | `unity_viewer_screenshots_20261215/unity_tri_state_viewer_*.png` | Screens of the Unity viewer (https://www.salesweb2.jp/unity/). 13 were taken from the published viewer, and the 8 of the seed at every step were taken by opening the same build locally | – |
| 3-1 | `paper_seed_every_step_figures_20261215/fig3_1_no_seed_vs_seed.png` | Same as Figure 1 | Same role as Figure 2-3 (confirmation that the result is not an alias) |
| 4-1 | `…/fig4_1_large_cells.png` | Same as Figure 1 | Figure 9-2 upper left (number of dominant components) |
| 4-2 | `readout_n8_seed_on_every_cell_at_every_step_extend_to_40000_20261215.png` | The `readout_….py` of the same name | – |
| 4-3 | `paper_seed_every_step_figures_20261215/fig4_3_pair_fractions.png` | Same as Figure 1 | Upper and lower rows of Figure 2-2. The leftmost column is the data of [P1] itself |
| 4-4 | `…/fig4_4_cell_maps.png` | Same as Figure 1 | Figure 2-1 (map of where things are) |
| 4-5 | `readout_seed_every_step_singular_values_of_the_three_unfoldings_n8_n64_20261215.png` | The `readout_….py` of the same name | – |
| 5-1 | `readout_n8_seed_on_every_cell_at_every_step_minus_and_alternating_20261215.png` | The `readout_….py` of the same name | – |
| 6-1 | `readout_n8_round_every_cell_to_grid_at_every_step_20261215.png` | The `readout_….py` of the same name | – |
| 7-1–7-5 | `paper_seed_every_step_figures_20261215/fig7_1_n64_c.png`, `fig7_2_n64_large_cells.png`, `fig7_3_n64_pair_fractions.png`, `fig7_4_n64_outer_maps.png`, `fig7_5_n64_background_values.png` | `plot_paper_seed_every_step_n64_figures_comparable_to_paper1_20261215.py` | 7-2 is Figure 9-2, 7-3 is Figure 2-2, 7-4 is Figure 2-1, 7-5 is the background quantities of Figure 7-2 upper row and Figure 8-1 |
| 8-1 | `plot_c_and_R_all_seed_form_cases_N8_N64_N512_20261214_c_vs_tau.png` | `plot_c_and_R_all_seed_form_cases_N8_N64_N512_20261214.py` | – |
| 8-2 | `readout_seed_form_series_c_plateaus_and_surviving_cells_N8_N64_N512_20261214.png` | The `readout_….py` of the same name | – |
| 8-3 | `plot_c_and_R_all_seed_form_cases_N8_N64_N512_20261214_c_jumps_zoom.png` | `plot_c_and_R_all_seed_form_cases_N8_N64_N512_20261214.py` | – |
| 8-4 | `readout_wobble_pair_blocks_and_phase_tripling_20261214.png` | The `readout_….py` of the same name | – |
| 8-5 | `readout_n8_seed3_thin_seed_on_every_cell_20261215.png` | The `readout_….py` of the same name | – |
| 9-1 | `paper_seed_every_step_figures_20261215/fig9_1_precision_c.png` | `plot_paper_seed_every_step_n8_precision_256_512_1024_comparable_to_paper1_20261215.py` | Figure 2-3 (comparison of precisions) |
| 9-2 | `…/fig9_2_precision_pair_fractions.png` | Same as Figure 9-1 | Figure 2-2 (a column for each precision). The run that puts seed 1 once is the reproduction of the course of [P1] |
| A-1, A-2 | `readout_n8_add_strong_seed_at_tau5000_strength_series_20261215.png`, `readout_n8_add_seed_again_at_tau5000_all_combinations_20261215.png` | The `readout_….py` of the same name | Record only |
| C-1 | `paper_seed_every_step_figures_20261215/figC_1_nonzero_cells_and_seconds_per_step.png` | Same as Figure 1 | Figure 9-2 upper right (number of components) and lower row (run time) |

![Figure C-1: Number of nonzero cells and run time (N = 8, 512 bits)](results/paper_seed_every_step_figures_20261215/figC_1_nonzero_cells_and_seconds_per_step.png)

**How to read Figure C-1**: The left panel is the number of nonzero cells (measured before the seed is added). It is 64 for no seed, 128 for the seed put once, and 512 from the first step for the seed at every step. The right panel is the total of the seconds taken to compute the steps: at 40,000 steps it is 16.5 seconds for no seed and 220–233 seconds for the seed at every step, and for the seed put once it is 1.1 seconds at 5,000 steps.

### C.2 The 23 figures of [P1], and how this paper treats them

| Figure of [P1] | Content | Treatment in this paper |
|---|---|---|
| 2-1 | Where the background and the added state are at $\tau = 0$ | Reproduced in Figure 4-4 of this paper (arrangement of the large cells for $N = 8$) and Figure 7-4 (outer arrangement for $N = 64$) |
| 2-2 | Shares of the 3 pairs and the order of the differences in the run that makes the background (256 and 512 bits) | Reproduced in Figure 4-3 of this paper (512 bits) and Figure 9-2 (256, 512 and 1024 bits), with the same quantities and the same layout |
| 2-3 | Comparison of 256 bits and 512 bits | In Figure 9-1 and Table 9-1 of this paper, 256, 512 and 1024 bits are compared. The confirmation that the result is not an alias was also made with the no-seed controls (Figure 3-1) |
| 9-2 | Number of dominant components, number of components, time per step | Reproduced in Figure 4-1 and Figure C-1 of this paper |
| 7-2 upper row, 8-1 | Values of the background (ratio of the edges, length of the deformed part, value for each axis) | In Figure 7-5 of this paper, the ratio of the edges and the highs and lows of the 64 edges were read for the $N = 64$ runs that have no added state. The lengths of the deformed part $t$, $R$ and $d_{Bm}$ are quantities defined for the type of background whose inner part fell to 8 cells, so they are not applied to the states of the seed at every step (Section 7) |
| 3-1–3-3, 4-1–4-5, 5-1, 5-2, 6-1–6-5, 7-1, 7-2 lower row, 9-1 | How the added state remains, its spread, and the dimension, movement and folding back of the phase | These are quantities that can be read only after a state is added from outside. This paper is at the stage of searching for a background, and no state is added. **This is a task for the next paper** (main task 1 of Section 12). The same readouts will be made on the background of this paper |

Figures not put in the main text (they are in the same `results/`): the figures of $R$ read from the sum of squares (the 3 figures `plot_R_from_sum_of_squares_vs_tau_*_N64_N512_20261214.png`, the 3 figures `plot_c_and_R_all_seed_form_cases_…_R_*_axis.png`, `…_cube_term_vs_coefficient_term.png`, `readout_R_cube_term_vs_coefficient_term_at_jumps_N64_N512_20261214.png`), the 2 figures of $c$ for $N = 64$ and $512$ only (included in Figures 8-1 and 8-3), and the figure of the first 5,000 steps of +ε at every step. $R$ is not used for the claims of this paper.

---

## Appendix D: Symbols and terms

| Symbol or term | Meaning |
|---|---|
| $T$, $x(\tau)$ | Real rank-3 array ($N \times N \times N$). The state of the system |
| $x'(\tau)$ | The state after the seed is added, $x(\tau) + \sigma\varepsilon$ (Eq. (2a), Section 2.4) |
| $\mathrm{Tri}$ | Triangle-loop product (Eq. (1)) |
| $\tau$ | The count of applications of $\mathrm{Tri}$ (steps). It is not time |
| $s$ | Number of steps since the seed started to be put in |
| cell | One component pointed to by the index $(i, j, k)$. It is not a place |
| large cell | A cell within 8 bits of the largest cell |
| $O_8$ | Octonion multiplication table (components $0, \pm 1$, 64 nonzero cells) |
| $L(\tau)$, $c(\tau)$ | $\log_2$ of the sum of squares, and Eq. (2) |
| $a$ | $12 - 2\log_2 6 = 6.830074998558$. $-c$ while the state stays $O_8$ |
| $g(\delta)$ | Contribution to $c$ of a factor that fell to 8 cells. $-2 - 2\log_2\cosh\delta$ |
| seed 1, seed 2, seed 3 | Seeds put only once. $1/10000$ on 1 cell / $1/640000$ on 1 cell for each block / thinly on all cells |
| seed at every step | The rule that adds $\sigma\varepsilon$ to all cells at every step (Section 2.4) |
| +ε, −ε, alternating | The 3 choices of $\sigma$ |
| rounding rule | The rule that rounds all cells to integer multiples of $\varepsilon$ (Section 2.6) |
| $E$, $k$ | The power of 2 common to the whole, and the exponent subtracted at every step (Section 2.2) |
| $c$ of one $\mathrm{Tri}$, $c$ of one step | The $c$ measured from the state after the seed is added, and the $c$ measured over one step including the operation of adding the seed (Section 2.5) |
| jump, large move | A change of $c$ by more than 0.3 in one step. One interval over which such steps continue (Section 2.5) |
| outer, inner | $A$ and $a$ of the index $i = 8A + a$ for $N = 64$ |
| pair, $f_k$ | The sets that divide the indices 0–7 into $\{0,1\}$, $\{2,3\}$, $\{4,5\}$, $\{6,7\}$, and the share of the sum of squares that falls in each set (Section 4.4) |
| unfolding, share of a singular value | The matrix with one index of the array as rows and the remaining two as columns, and the square of its singular value divided by the total (Section 4.6) |
| $u$, $W$ | The equal sum of the 7 imaginary units $(e_1 + \dots + e_7)/\sqrt{7}$, and the 2-dimensional space spanned by the index 0 of the real unit and $u$ (Section 4.6) |
| the 2×2×2 space | $W \otimes W \otimes W$. For $N = 64$, the 4×4×4 obtained by taking $W$ in each of the outer and the inner |
| the 3×3×3 space | The product of the spaces spanned, for each index, by the 2 indices of the pair that the 8-cell state had chosen and the equal sum of the remaining 6 indices (Section 4.6) |
| $p$, $q$, $r$, $\theta$ | The three vectors of the product state $p_i q_j r_k$, and the angle between $p$ and $r$ (Eqs. (4), (5)) |
| $A$, $S$, $\mathbf{1}$ | The product state, the seed (the same value on all cells), and the array whose cells are all 1 (Eqs. (2a), (6)) |
| $h_0$, $\gamma$ | The structure tensor of the trace-0 part of J₃(K), and the constant of [M1] (Section 8.5) |

---

## Appendix E: Screens of the Unity viewer

These are representative screens, for each experimental system, of the viewer of Section 2.9. For the 6 cases (2)–(7), an intermediate step ($\tau = 90$) and the last step ($\tau = 5000$) were captured. Case (1) is a system that does not move, so it has 1 screen, of the last step. For the systems in which 1–8 cells remain at the last step, the screen is one moved close to the remaining cells with "move close to the displayed cells".

**(1) $N = 8$, no seed** (the control of Section 3 and Section 8.3). This system does not move for 40,000 steps, and at $\tau = 5000$ it is still the 64 cells of the octonion table.

![Unity: N = 8, no seed, τ = 5000](results/unity_viewer_screenshots_20261215/unity_tri_state_viewer_n8_no_seed_tau5000.png)

**(2) $N = 8$, seed 1** (Section 8.1). At $\tau = 90$, 48 cells are displayed, and at $\tau = 5000$ only 8 cells (2×2×2) remain.

![Unity: N = 8, seed 1, τ = 90](results/unity_viewer_screenshots_20261215/unity_tri_state_viewer_n8_seed1_tau90.png)

![Unity: N = 8, seed 1, τ = 5000](results/unity_viewer_screenshots_20261215/unity_tri_state_viewer_n8_seed1_tau5000.png)

**(3) $N = 8$, seed 2** (Section 8.1. For $N = 8$, seed 2 is also a seed put on 1 cell, with size 1/640000). At $\tau = 5000$, 8 cells at another position remain.

![Unity: N = 8, seed 2, τ = 90](results/unity_viewer_screenshots_20261215/unity_tri_state_viewer_n8_seed2_tau90.png)

![Unity: N = 8, seed 2, τ = 5000](results/unity_viewer_screenshots_20261215/unity_tri_state_viewer_n8_seed2_tau5000.png)

**(4) $N = 64$, no seed** (Section 8.3). At $\tau = 90$ it is still the 4,096 cells of the table $O_8 \otimes O_8$. At 512 bits, triggered by truncation, it falls to 1 cell at $\tau \approx 1780$, and at $\tau = 5000$ only 1 cell is displayed.

![Unity: N = 64, no seed, τ = 90](results/unity_viewer_screenshots_20261215/unity_tri_state_viewer_n64_no_seed_tau90.png)

![Unity: N = 64, no seed, τ = 5000 (view moved close to the 1 remaining cell)](results/unity_viewer_screenshots_20261215/unity_tri_state_viewer_n64_no_seed_tau5000_closeup.png)

**(5) $N = 64$, seed 1** (the same placement as the background of [P1]. Section 8.1, Section 10.2). 3,072 cells are displayed at $\tau = 90$, and 512 cells (64 of the outer table × 8 inner cells) at $\tau = 5000$.

![Unity: N = 64, seed 1, τ = 90](results/unity_viewer_screenshots_20261215/unity_tri_state_viewer_n64_seed1_tau90.png)

![Unity: N = 64, seed 1, τ = 5000](results/unity_viewer_screenshots_20261215/unity_tri_state_viewer_n64_seed1_tau5000.png)

**(6) $N = 64$, seed 2** (Section 8.1, the run used for comparison in Section 7). 3,072 cells at $\tau = 90$, and 512 cells at $\tau = 5000$.

![Unity: N = 64, seed 2, τ = 90](results/unity_viewer_screenshots_20261215/unity_tri_state_viewer_n64_seed2_tau90.png)

![Unity: N = 64, seed 2, τ = 5000](results/unity_viewer_screenshots_20261215/unity_tri_state_viewer_n64_seed2_tau5000.png)

**(7) $N = 512$, seed 2** (the system of the second paragraph of the Motivation. Section 8.1). At $\tau = 90$, 196,608 cells are displayed, and at $\tau = 5000$ only 8 cells remain.

![Unity: N = 512, seed 2, τ = 90](results/unity_viewer_screenshots_20261215/unity_tri_state_viewer_n512_seed2_tau90.png)

![Unity: N = 512, seed 2, τ = 5000 (view moved close to the 8 remaining cells)](results/unity_viewer_screenshots_20261215/unity_tri_state_viewer_n512_seed2_tau5000_closeup.png)

The screens were captured on 2026-12-15 from the published viewer. The files are in `results/unity_viewer_screenshots_20261215/`.

(8)–(15) are the runs of the seed at every step, and a step near the end of the saved ones was captured. For $N = 8$ it is $\tau = 39500$, the 158th of the 159 saved, the saved step one before the last step 40000. For $N = 64$ it is the last step $\tau = 400$. In all of them, all cells are displayed at a cutoff of 32 bits. The screens were captured by opening locally the same build as the one synchronized to the published site.

In the 6 screens (8)–(13), all 512 cells are displayed in every one. There are 2 things by which they are told apart. One is the arrangement of the signs. In the product of three vectors $p_i q_j r_k$, the sign of a cell is the product of the signs of the 3 components, so red (plus) and green (minus) switch plane by plane. On which planes they switch differs from run to run. The other is the band "distribution of the magnitudes of the values", in which the positions and the number of the white lines differ from run to run.

**(8) $N = 8$, +ε at every step, 1/10000** (Section 4). The run in which $c$ settles to 0.

![Unity: N = 8, +ε at every step, 1/10000, τ = 39500](results/unity_viewer_screenshots_20261215/unity_tri_state_viewer_n8_every_step_plus_eps_1over10000_tau39500.png)

**(9) $N = 8$, +ε at every step, 1/640000** (Section 4.2). The run in which $c$ is still rising at 40,000 steps.

![Unity: N = 8, +ε at every step, 1/640000, τ = 39500](results/unity_viewer_screenshots_20261215/unity_tri_state_viewer_n8_every_step_plus_eps_1over640000_tau39500.png)

**(10) $N = 8$, +ε at every step, 1/40960000** (Section 4.2). The run that settles to $c \approx -0.295$.

![Unity: N = 8, +ε at every step, 1/40960000, τ = 39500](results/unity_viewer_screenshots_20261215/unity_tri_state_viewer_n8_every_step_plus_eps_1over40960000_tau39500.png)

**(11) $N = 8$, alternating, 1/10000** (Section 5.2). The run in which $c$ keeps falling.

![Unity: N = 8, alternating, 1/10000, τ = 39500](results/unity_viewer_screenshots_20261215/unity_tri_state_viewer_n8_every_step_alternating_eps_1over10000_tau39500.png)

**(12) $N = 8$, alternating, 1/640000** (Section 5.2. The run in which two components remain at 512 bits). Of the 3 visible faces, 1 face is green and 2 faces are red.

![Unity: N = 8, alternating, 1/640000, τ = 39500](results/unity_viewer_screenshots_20261215/unity_tri_state_viewer_n8_every_step_alternating_eps_1over640000_tau39500.png)

**(13) $N = 8$, alternating, 1/40960000** (Section 5.2). All 3 visible faces are red.

![Unity: N = 8, alternating, 1/40960000, τ = 39500](results/unity_viewer_screenshots_20261215/unity_tri_state_viewer_n8_every_step_alternating_eps_1over40960000_tau39500.png)

**(14) $N = 64$, +ε at every step, 1/10000** (Section 7). All 262,144 cells are large.

![Unity: N = 64, +ε at every step, 1/10000, τ = 400](results/unity_viewer_screenshots_20261215/unity_tri_state_viewer_n64_every_step_plus_eps_1over10000_tau400.png)

**(15) $N = 64$, alternating, 1/10000** (Section 7). The large cells number 9,800 ($14 \times 50 \times 14$. Section 7), and the other cells are seen as small spheres.

![Unity: N = 64, alternating, 1/10000, τ = 400](results/unity_viewer_screenshots_20261215/unity_tri_state_viewer_n64_every_step_alternating_eps_1over10000_tau400.png)

---

## Appendix F: Changes in v1.1

v1.0 (2026-12-16, Zenodo 10.5281/zenodo.25260554) was published on XSci (DOI 10.66977/xsci.2612.001i) and received 3 AI reviews (Reviewer3, AI Review by XSci, xPeerd). We checked the points raised against the text, the programs and the runs, and corrected the following. The numerical values of the results of the experiments have not changed.

| Point raised | Result of the check | Place corrected |
|---|---|---|
| Item 8 of the abstract and Claim 3 say "the 18 runs do not enter 2×2×2" and "the distinction of the pair remains", but in Section 4.6 and Table 4-4 2 runs enter (Reviewer3, 1) | As pointed out. It was an inconsistency inside the text | Abstract item 8, Claim 3, how to read Figure 4-5, Section 11.2 |
| That the distinction of the pair remains cannot be derived from staying in the 3×3×3 space (Reviewer3, 12) | As pointed out. 3×3×3 contains the direction with all components equal | Claim 3, Section 4.6 |
| The formula of $c$ in Section 2.5 has no $2k$ (Reviewer3, 2) | As pointed out. It was an omission in the text; the readout programs included $2k$. The values do not change | Section 2.5 |
| The equality of the pairs and the share outside 2×2×2 were read in multiprecision only for some runs (Reviewer3, 3) | The 21 runs started from the table and the 18 runs started from the 8 cells were read again with all saved digits. The component outside is at the end of the digits and is not growing | Abstract items 7 and 8, Section 4.6, new Section 4.7, Table 4-6 |
| The share outside 4×4×4 for $N = 64$ is known only down to the lower limit of double precision (Reviewer3, 4) | Read again with all digits. $10^{-305}$–$10^{-307}$ from step 30 (step 60 for alternating) to step 400 | Section 7, Section 4.7, Table 4-6 |
| "The same at the 3 precisions" was checked only for +ε (Reviewer3, 6) | As pointed out | Summary of Section 9.1 |
| It is not written of which matrix $\xi_\pm$ are the eigenvalues (Reviewer3, 7) | As pointed out. The definition in the readout program was written | Section 8.2 |
| The rounding rule is only a multiplication of the whole by a constant for a table with equal magnitudes (Reviewer3, 8) | As pointed out. The range that the control shows was limited | Claim 5, Section 6.1 |
| Section 9.1 compares the slope of the amplitude with the rate of the square (Reviewer3, 9) | As pointed out. The comparison was changed to $\log_2(5/3) = 0.737$. "Does not agree, grows by a factor of 3" does not change | Section 9.1 |
| The conditions of the runs of J₃(K) are not written. The initial value cannot be placed exactly in binary (Reviewer3, 10) | As pointed out. The conditions of [D3] were written, and it was written that the comparison includes the difference in how the initial value is placed | Section 8.5 |
| With the seed only on the 448 cells, the first valley is the same but what follows differs (Reviewer3, 11) | As pointed out (Table 8-3). It was the same for the runs that add at every step | Claim 5, Section 6.1, Section 6.3, Section 8.4 |
| The judgment of being a product uses only the unfolding by index $i$ (Reviewer3, 13) | Looked at again by the largest of the 3 unfoldings. The judgment does not change | Section 4.7, how to read Figure 4-5 |
| There are no runs that add at every step only to the 448 cells (xPeerd, XSci) | Run (9 runs). The first valley is the same, there is no degeneration, the destination differs | Claim 5, new Section 6.3, Table 6-1, Section 11.3 |
| The 9 runs of −ε at every step are not checked with v0_4 (XSci) | Checked. All steps and all state files of the 9 runs agree | Section 2.7, Section 11.2, Section 11.3 |
| The values of the long runs differ with the precision, yet they are written as results (XSci) | The facts were written in Section 9.1. Which values do not depend on the precision was stated in Section 11.2. This paper reports, as a property of this system, that the difference at the end drives the transitions, and the facts of the runs at each precision are kept | Section 11.2 |
| The place where the programs are public is not written (XSci) | As pointed out | "Repository" at the beginning |
| The strength of the seed is not made equal between $N = 64$ and $N = 8$ (Reviewer3, 5). There is no control with an array that is not the octonions (XSci) | As pointed out; not run | Added to Section 11.3 as computations for discrimination |

The points that were not changed are the following.

- "512 cells remain" is an appearance, and the state has only entered the space determined by the seed (XSci). This is what the title, Claim 12, Section 4.6 and Section 11.2 of v1.0 say, and the claims are not changed.
- Removing the history and motivation of the research and the physical motivation, and making it a short report of numerical experiments (XSci, xPeerd). This paper is written with the policy of stating the motivation and the interpretation explicitly, and the structure is not changed.
- Citing the literature on higher-order power methods (iterations for the rank-1 approximation of a tensor) (XSci). $\mathrm{Tri}$ is a map that multiplies the array itself 3 times, and we have not read that literature to check whether it is the same thing as a method that iterates vectors. It will be treated in the next paper after checking.
- Interval arithmetic, and runs with the precision increased further (xPeerd). Not done.

---

## Appendix G: Changes in v1.2

v1.1 (2026-12-17, Zenodo 10.5281/zenodo.25328245) was uploaded to XSci as v2 and received 3 AI reviews (Reviewer3, AI Review by XSci, xPeerd). The points raised were checked against the text, the source data (the `.tsv` files in `results/`), and the readout programs, and the following were corrected. No runs were added. The numerical values of the results of the experiments have not changed.

| Point raised | Result of the check | Place corrected |
|---|---|---|
| "The others are smaller by 12 bits or more" in Section 4.5 does not agree with the ratio of the components in Section 4.6 (Reviewer3, 1) | As pointed out. From the ratio $-0.000519$ of the components, the 56 cells with $i > 0$ and $k = 0$ are smaller by 10.9 bits. The number of large cells (within 8 bits) stays 64 | Section 4.5 |
| "The lower limit of the digits that can be read from the runs" does not agree with the description that reads a smaller difference ($10^{-155.9}$) (Reviewer3, 2) | As pointed out. This value is the largest order that the difference between pairs reaches during the 40,000 steps in the run with +ε at every step, 1/10000 | Section 2.2 |
| The motivation and ground (2) of the hypothesis still say "kept the distinction of the pair" and "can be derived from the formulas", which does not agree with Claim 3 (16 of the 18 runs) (Reviewer3, 3) | As pointed out. These were left uncorrected when item 8 of the abstract and Claim 3 were corrected in v1.1. What can be derived from the formulas is only that the 3×3×3 space cannot be left | The section "Motivation", the hypothesis set up from the claims |
| The text says "the runs of constant sign are the same at the 3 precisions", but −ε was not run at 256 and 1024 bits (Reviewer3, 4) | As pointed out. The summary of Section 9 stated this restriction in v1.1, but item 6 of the abstract, Claim 11, the table of claims, and the table of cited literature still said "constant sign" | Item 6 of the abstract, Claim 11, row 11 of the table of claims, the summary of Section 9, the table of cited literature |
| Item 4 of the abstract says "keeps moving back and forth" without stating the seed size (Reviewer3, 5) | As pointed out. The run that keeps moving back and forth is 1/640000 (Table 5-1) | Item 4 of the abstract |
| $\tau = 1732$ in Table 8-1 and $\tau = 1748$ in Table 8-2 look inconsistent (Reviewer3, 6) | Both values are correct. The criteria differ (a difference of $10^{-9}$ from the neighbouring step, and a difference of $10^{-6}$ from $-2a$) | A note under Table 8-1 |
| The way of writing that only 1 alternating run keeps two components (Reviewer3, 8) | Of the 9 alternating runs (3 precisions), the other 8 have become products at step 40,000 ($1.3 \times 10^{-9}$ or less at the maximum over the 3 unfoldings) | Item 7 of the abstract, Claim 12, row 12 of the table of claims |
| The digits actually held for the 256-bit and 1024-bit specifications were not measured (Reviewer3, 9; XSci) | Measured: 320 bits and 1088 bits. At all 3 precisions the share outside the space is about 49 digits above the square of the digits actually held | Section 2.2, Section 4.6, item 17 of Appendix B |
| The formula of $c$ after Eq. (6) uses $\vert A + S\vert^2 = \vert A\vert^2 + \vert S\vert^2$ without stating it (Reviewer3, 10) | As pointed out. The inner product is 0 because the sums of the components of $p$ and of $r$ are 0 | Section 4.6 |
| The literature on higher-order power methods and tensor eigenpairs is not cited (XSci, xPeerd) | For the 4 papers whose originals were read for [Hex] v1.4, the relation was written and they were cited. The 2 papers that have not been read are not cited | Section 10.4, references [E10]–[E13], the table of cited literature |

The points that were not corrected are as follows.

- There is no control that adds the seed at every step only to the 64 cells of the table (Reviewer3, 7). New runs are needed. It is listed among the next tasks in Section 12 and is not done in this paper.
- The relation among the 3 rates ($5/3$ in Section 6.2, the factor of 3 per step in Section 9.1, 0.29 bits per step in Section 8.3) is not explained (XSci). It is as the text says, "not derived", and no new computation of the linearization was added.
- The point that the values of the long runs are paths that depend on the precision (XSci). This is what Claim 11 and Section 9 say, and it is not changed.
- The symbols of the contracted indices $p, q, r$ in Eq. (1) and of the vectors $p, q, r$ of the product overlap (XSci). In the part of Eqs. (5) and (6) they are used only in the meaning of the vectors, and the symbols are not changed.
- Rewriting the paper as a short report of a negative result, and removing the hypothesis (xPeerd). The hypothesis is kept as a claim with the explicit statement that it needs verification. That $N = 64$ goes only to 400 steps, and the range of the comparison between Eq. (5) and the runs, are written as limits in Section 11.

## Appendix H: Changes in v1.3

v1.2 (2026-12-21, Zenodo 10.5281/zenodo.25462875) was uploaded to XSci as v3 and received 3 AI reviews (xPeerd, Reviewer3, AI Review by XSci). The points raised were checked against the text and the source data, and the following were corrected. No run was added. The numerical results of the experiments have not changed.

| Point raised | Result of the check | Place corrected |
|---|---|---|
| The "seed proportional to the table" and the "seed put only in the 64 cells of the table", given as verifications of the hypothesis, have a result decided by the formulas (Reviewer3, 10) | As pointed out. The $\mathrm{Tri}$ of an array on the 64 cells of the table has values only on the 64 cells (confirmed over all 512 terms in which all 3 factors are nonzero). With a seed proportional to the table the state does not leave the family of 2 amplitudes (the same formulas as the computation of 12/16, confirmed again) | The hypothesis set up from the claims, the table of Section 12, Appendix A |
| Item 7 of the abstract says "regardless of the sign, the seed size, and the precision", but −ε was not run at 256 and 1024 bits. At 256 and 1024 bits only $s = 40000$ was read (Reviewer3, 7) | As pointed out | Item 7 of the abstract |
| For the 3 runs with −ε, Fact 1 of Section 4.6 and the panel of claims say "$s = 5000$ and $s = 40000$, double precision", while item 7 of the abstract and Table 4-6 say "from $s = 60$ with all digits" (Reviewer3, 5 and 8) | In the source data the 3 runs with −ε were also read with all digits from $s = 20$. 1/640000 and 1/40960000 have a share outside of 0.93 at $s = 20$, and all 3 runs are of the order of $10^{-305}$ at $s = 60$ | Fact 1 of Section 4.6, item 12 of the panel of claims |
| +ε at every step, 1/40960000 is said to "settle", but $c$ keeps rising during the last 5,000 steps (Reviewer3, 11) | As pointed out. It rises by 0.0007 at all 3 precisions. Section 4.2 had said "rises by about 0.0001 every 670 steps" | Item 6 of the abstract, Claim 11, the summary of Section 9 |
| The 16 runs of "the distinction of the pair remains in 16 of the 18 runs" include runs that did not leave the 8-cell state (Reviewer3, 9) | As pointed out. 8 runs did not leave it (Fact 10 of Section 4.6). In the 2 runs with ±ε, 1/640000 from seed 2 the share outside is going down | Claim 3, the hypothesis set up from the claims |
| "The destination of the runs in which $c$ settled to 0 is a state orthogonal to the seed direction" in item 9 of the abstract does not agree with the 2 runs from the 8 cells of seed 2 ($c \approx 0$ in a state close to the seed direction) (Reviewer3, 4) | Item 9 of the abstract is written only for the runs started from the table, but the point that $c = 0$ needs only that $p$ and $r$ be parallel was missing | Item 9 of the abstract |
| "Does not normalize" and "the seed is a constant array that does not depend on the state" in Section 10.4 do not agree with Eq. (2a) (Reviewer3, 6) | As pointed out. The seed is matched to the largest cell by a power of 2, and the alignment of digits plays the role of a normalization | Section 10.4 |
| The row $N = 8$ of Table 8-2 says 5,000 steps, and the item just below says 40,000 steps (Reviewer3, 1) | They are the values of 2 series (12/14 and 12/15), and both are correct. A note was added to the table | Table 8-2 |
| Section 2.7 says 3 runs, Appendix A says 6 runs (Reviewer3, 2) | The 3 cases, one run each with v0_5 and v0_4, 6 runs in total | Section 2.7 |
| "The ratio is $\varepsilon$–$2\varepsilon$" in Section 3 does not agree with "larger than $\varepsilon$ and at most $2\varepsilon$" in Section 2.4 (Reviewer3, 3) | As pointed out | Section 3 |
| $10^{-144}$ and $10^{-606}$ of Section 4.7 do not agree with $10^{-145}$– and $10^{-607}$– of Table 4-6 (XSci) | The maxima in the source data are $10^{-144.6}$ and $10^{-606.7}$. The rounding in the table was different | Table 4-6 |

The points that were not adopted, and the reasons.

- Claim 1 does not agree with the remaining state being a product of three vectors (4 real numbers). The values of the long runs are paths that depend on the precision (XSci). Both are written in items 6 and 7 of the abstract, Claims 4, 11 and 12, and Section 11.2, and this paper reports that "the complex structure sought in the motivation was not obtained". Claim 1 is the fact of the runs that the degeneration to 8 cells, which occurs when the seed is put once, does not occur; it is not changed.
- The literature on the best rank-1 approximation and the higher-order power method, and the reviews of tensor models, are not cited (XSci). The literature named has not yet been read by the author of this paper and is therefore not cited. The relation with what has been read (Qi, Lim, Kolda–Mayo, Sasakura) is written in Section 10.4.
- Showing the number of large cells as a function of the threshold, making the steps of $\varepsilon$ finer, looking at the distribution over many runs with shifted precision or initial values, and long runs of $N = 64$ (XSci). All need new runs. They are not done in this paper. They are listed in Sections 11.3 and 12.
- There is no control in which the seed is added at every step only to the 64 cells of the table (xPeerd). As above, in this control it is decided by the formulas that no value enters the 448 cells that are 0 in the table. This is a fact in the same direction as Claim 5 (what starts the motion away from the table is the value that enters the cells that are 0 in the table), but no run was made.
- Rewriting the title, the abstract, and the motivation as a numerical report of an iteration with a seed put in from outside, and moving the history and the record of corrections to the appendix (xPeerd). The motivation and the history are where the question of this paper comes from, and the policy is to keep the record of corrections as a public record.
- The overlap of the symbols of the contracted indices of Eq. (1) and of the vectors of the product (xPeerd). As written in Appendix G; not changed.

