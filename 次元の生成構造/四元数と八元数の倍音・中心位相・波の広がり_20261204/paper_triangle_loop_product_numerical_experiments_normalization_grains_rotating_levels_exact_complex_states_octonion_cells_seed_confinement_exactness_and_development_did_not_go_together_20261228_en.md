# Numerical Experiments on the Triangle-Loop Product of a 3D Cubic Array: Normalization, Grains, Rotating Levels, Exact Complex States, Octonion Cells, Seed Confinement
## — Exactness and Development Did Not Go Together Within the Form of This Operation —

**Author**: Noriaki Kihara (WF System Co., Ltd.)
**ORCID**: 0009-0004-6753-4020
**Date**: December 28, 2026 (v1.1; v1.0 is of the same day)
**Version DOI**: 10.5281/zenodo.25714206 (v1.1). v1.0 is 10.5281/zenodo.25706848
**Concept DOI**: 10.5281/zenodo.25706847
**Version history**: v1.1 is the version corrected after the 3 AI reviews that v1.0 received on XSci. Every point raised was checked against the text, the original programs and the saved data. The 8 claims and the numbers are unchanged. No run was added. The points corrected, and the points not adopted, are written in Appendix E.
**License**: CC BY 4.0
**Positioning**: This is a paper of numerical experiments on the system of the triangle-loop product $\mathrm{Tri}(T)$. After the previous paper [Har] (2026-12-21), it lists all the experiments carried out from December 22 to 28, including those that did not go well, and fixes the results. It also lists the two errors that the engines had so far (the handling of the mantissa, and the order in which the three factors are multiplied) and their effect on the published papers.
**Repository**: `次元の生成構造/四元数と八元数の倍音・中心位相・波の広がり_20261204/` in `https://github.com/WurabeSeiji/ai-chat-logs-open`. The engines are `bigexp_v0_7_normalization_by_parameter/` (old engine) and `bitexact_v1_0_complex_cells/` and `bitexact_v1_2_from_v1_1_octonion_cells_product_in_the_order_of_the_formula/` (rebuilt engine) in `unified_engine_v2/`.

---

## Motivation

The aim of this research is to read out spacetime, particles and interaction (observation) from the relations between states alone, without assuming a background spacetime. The axioms that are set (anonymity and self-consistency; [H15]) and the reading of the radius $R$ of the central projection are as written in the Motivation of the base-point paper [B]. This paper sets the same ones.

**What the previous paper left**. The previous paper [Har] reported that a state without a seed contains a localized harmonic structure and a base wave, and that an equally spaced lattice can be read from them as phase differences. However, it could not go further. What moves when a seed is put in, whether the central phase of the localization moves, and from which quantity of the state the phase $t$ of the direction of development is read were left as the next tasks ([Har], Section 8). It was also written as it was that, when the phases of the pairs within one state were fitted to the relation of a sphere, not one of the 24 ways matched.

**What is being looked for**. What the author is looking for is an entity that is localized, whose shape does not break, and whose phase keeps rotating. Whether it moves at a constant speed is not asked for the time being. The stable 2×2×2 array returns to itself in 2 steps, so it only looks as if it turns by 180°, and the direction in which it advances cannot be read. Nothing can be read from a state that is frozen and does not move. Nothing can be read from a state that breaks, either. Whether a state between these can be set as an initial value is the starting point of this paper.

**The first question of this paper**. In this system, the overall magnitude grows by the third power at every step. If normalization is put in, do the states that keep rotating stably increase? Or does normalization stop the motion itself? The author takes no normalization as the basis. This is because division may throw away what must not be thrown away. Even so, it was necessary to check what happens when it is put in.

**The second question of this paper**. Reading a phase requires resolution. Interference cannot distinguish winding numbers. If the phase is only one line, the circle $S^1$, then, with the whole as one turn, a phase difference cut as finely as the number of things to be distinguished is needed. In the system of $N = 8$, this cut is not fine enough. However, there was a preconception here. It was the decision that the phase is one line. The imaginary unit has a direction. If the value of a cell is an octonion instead of a complex number, the directions of the phase become 7 lines, and the states should be distinguishable even with a coarse cut. Then the reason for $N$ to be a multiple of 8 also disappears. The $N = 8$ used so far was a number that came out because the first index was implicitly read as an octonion.

**The third question of this paper**. Can states be distinguished without putting in a seed? Until the previous paper, a seed was used to break the isotropy. In this paper, a tilt of the phase is given to the initial value itself. It is a state in which all cells differ little by little and which looks flat nearby. The initial values are not set with random numbers (the way of treating them exactly on a finite cyclic group, not by numerical approximation, is taken over from [H10]). They are limited to values that can be written exactly with powers of 2 alone. This is because, if an irrational number is set, digits are lost at the moment it is set.

**The rebuilding of the engine**. To see that the shape of a wave does not break in a long run, the computation itself must be trustworthy. In the course of preparing this paper, the author found two errors. One is that the handling of the mantissa in the engine was deficient. The other is that the order in which the three factors were multiplied differed from the order of the formula written in the papers. For octonions, the result changes with the order of the product and with the placement of the parentheses. The order is part of the definition of the triangle-loop product. The runs so far were only with real and complex numbers, so the difference stays in the digits of the rounding, but it remains an error. This paper rebuilds the engine and lists the effect on the published papers.

**The reading set in this paper**. The reason for choosing the triangle-loop product was written in the first rapid report [R1]. Distance can be read as the viewing angle of a triangle (that the viewing angle of the triangle made by oneself and two other points is dimensionless is in [H11]). Section 8 of [R1] measured, without setting coordinates, the ratio $\rho = L_3/L_1$ of the three sides of a triangle as an index of the viewing angle. Section 2.2 of the second rapid report [R2] called this $\rho$ an effective coupling constant and reported that it takes 7 discrete values. [R1] and [R2] are among the 33 papers audited by the synthesis of corrections [Err]. This paper cites only the idea and does not cite the numbers. That the viewing angle becomes, as it is, the coupling coefficient of the interaction is the basic idea of the author throughout this series. In this paper, this idea is set in the following form.

- Distance can be read as the viewing angle of a triangle. That viewing angle becomes, as it is, the coupling coefficient of the interaction.
- The weight that connects two cells in the triangle-loop product is the value of the third cell. The weight itself is a continuous number. However, which triples are connected is decided only by whether they share indices. If they do not share them, there is no coupling at all. Since the way of connection is only present or absent, it is too coarse to be read as a viewing angle.
- If the cells are octonions, one term has a length and a direction. The way of connection does not change, but the angle to the destination cell should work as a continuous coupling coefficient. This is what the author expected of octonion cells.

**What this paper says and does not say**. This paper is a paper of numerical experiments. It lists all the experiments carried out after the previous paper, including those that did not go well, and fixes the results. This paper does not say that a method of reading $x, y, z, t$ from the state was found. It was not found. This paper states, as a hypothesis, the author's reading of the reason why it could not be derived. The reading is that, within the form of the operation of the triangle-loop product, a state that can go on being written with a fixed length only has its shape repeat, becomes all 0, or has the ratio of magnitudes open, and that for a state that changes in any other way the length needed to write it becomes about 3 times at every step. In short it is called "exactness and development do not go together". The exactness meant here is not the number of digits of the computer, but that the state can go on being written with numbers of a fixed length.

This interpretation is written first because, if only the results of the computations were listed without writing it, the paper would be about a property of mathematics, not about physics.

---

## Nature of this paper

Each sentence of this paper is one of the following 7 kinds. In the text they are shown with [ ].

| Label | Meaning |
|---|---|
| [Fact confirmed by runs] | A fact obtained by running the rebuilt engine and reading the saved states. It includes rounding |
| [Result of the old engine; not yet taken again] (abbreviated to [Result of the old engine] in Sections 3–5) | A result obtained by running the old engine v0_7. This engine has the two errors of Section 2.1 and Section 2.2, and the result has not been taken again with the rebuilt engine |
| [Fact confirmed by exact computation] | A fact obtained by computation with integers, rational numbers and symbolic expressions alone. It includes no rounding |
| [Derived consequence] | Something derived by hand from the formula and confirmed by a program |
| [Numerical computation] | A computation in double precision or multiple precision that is not by an engine |
| [Author's reading] | An interpretation of the results. A hypothesis; it needs verification |
| [Unconfirmed inference] | Something obtained by hand calculation only and not confirmed by a program |

There are two generations of engines. The experiments of December 22–25 (Claims 2–4) are by the old engine v0_7. Those from December 26 on (Claims 1 and 5–8) are by the rebuilt engine and exact computation. On December 26, the author decided not to use the numbers from the old engine as grounds until the rebuilding is finished. This paper therefore divides the claims into two tiers. The upper tier is what was confirmed by the rebuilt engine and exact computation. The lower tier is the results of the old engine, not yet taken again. The lower tier is kept as a record, but is not counted among the grounds of the author's reading. Of Claim 4, the eigenvalues of the quaternion product table are a computation with integers, so they belong to the upper tier.

Random numbers are not used in any computation. $\tau$ is the number of times Tri is applied (the number of steps) and is not read as time.

---

## Abstract

In the system that repeats the triangle-loop product $\mathrm{Tri}(T)_{ijk} = \sum_{pqr} (T_{ipq}\, T_{qjr})\, T_{rpk}$ of a 3D cubic array $T_{ijk}$, whether "a state that is localized, whose shape does not break, and whose phase keeps rotating" can be set as an initial value was examined in the order of 5 kinds of normalization, grains with quaternion units attached, rotating levels, exact complex states, and octonion cells. The hypothesis of reading $x, y, z, t$ from the state could not be derived from the experiments of this paper. This is not a refutation of the hypothesis.

There are 8 claims, divided into two tiers. What was confirmed by the rebuilt engine and exact computation: (1) The engines so far multiplied the three factors in an order different from the formula. For real and complex numbers the difference is only in the rounding, and the rebuilt engine agreed, at all steps of 30 runs × 1,000 steps, with a computation that traces the same rounding rule with integers. (5) A complex state that can be written with exponents alone does not move from the shape it was given. (6) With octonion cells, too, a motion that keeps rotating in the same direction did not appear. (7) Once the sum no longer collapses to one term, the length needed to write the state becomes about 3 times at every step. (8) The component of the seed put into the octonion product table does not leave the subgroup made by the XOR value of the indices $d = i \oplus j \oplus k$. Results of the old engine (not yet taken again): (2) Normalization does not make the state being looked for. (3) What kept the three conditions in a disturbance was only one grain whose position does not move. (4) When the rotations are increased, a disturbance reduces them to one.

What this paper wants to say is the reason why it could not be derived. **Within the form of the operation of the triangle-loop product, a state that can go on being written with a fixed length only has its shape repeat, becomes all 0, or has the ratio of magnitudes open, and for a state that changes in any other way the length needed to write it becomes about 3 times at every step.** A state in which the sum collapses to one term at every Tri can be written with exponents alone and continues with the same length forever. However, within the range examined, the shapes of the states that could be followed either repeat with period 1 or 2 or have all cells become 0, and the rest are states in which the ratio of magnitudes between cells exceeded $2^{30}$ at steps 3–4, where they were no longer followed. To make a new relation, a sum is needed. Once the sum no longer collapses, the product of the 3 factors then makes the length about 3 times at every step. That the run with 576 bits uses up its precision at step 5 is one example of this. This is the author's reading and is stated as a hypothesis.

---

## Claims

![Figure 1  The claims of this paper](figures_added_for_the_numerical_experiment_paper_v2_figure_a7_labels_fixed_figure_a8_seed_confinement_and_figure_1_panel_of_the_claims_from_saved_tables_20261228/figures_v12/figure_1_panel_of_the_claims_the_authors_reading_and_claims_1_to_8_en.png)

**Figure 1**  The panel of the claims of this paper. The upper box is the author's reading, and the 8 boxes below are Claims 1–8. Claims 2–4 are results of the old engine (not yet taken again).

From the experiments of this paper, the hypothesis of reading $x, y, z, t$ from the state could not be derived. This is not a refutation of the hypothesis. It is a report that, within the range of the initial values and readouts that were tried, it was not reached. What this paper wants to say is the reason why it could not be derived.

**Within the form of the operation of the triangle-loop product, a state that can go on being written with a fixed length only has its shape repeat, becomes all 0, or has the ratio of magnitudes open, and for a state that changes in any other way the length needed to write it becomes about 3 times at every step.** [Author's reading. A hypothesis; it needs verification]

In short it is called "exactness and development do not go together". The exactness meant here is not the number of digits of the computer. It is that the state can go on being written with numbers of a fixed length.

- A state in which the sum collapses to one term at every Tri can be written with exponents alone. The exponents only become 3 times at every step, and the length does not increase. However, within the range examined, the shapes of the states that could be followed either repeat with period 1 or 2 or have all cells become 0, and the rest are states in which the ratio of magnitudes between cells exceeded $2^{30}$ at steps 3–4, where they were no longer followed (the enumeration of 2×2×2, and 9 runs of $N = 8$). In a state that repeats, the relations between cells do not change from those set in the initial value. Whether a state whose ratio exceeded $2^{30}$ only goes on opening the ratio beyond that point has not been examined. The "only has the ratio of magnitudes open" of the reading is a conjecture in this respect. It is also a conjecture for $N = 8$ and above.
- To make a new relation, a sum is needed. When the sum does not collapse to one term, a number that cannot be written with one term is made.
- What then makes the length about 3 times at every step is the product of the 3 factors. In the exact computation with integers, the longest value grows as 14, 43, 130, 393 bits and becomes 2.58 million bits in 11 steps. That the run with 576 bits uses up its precision at step 5 is one example of this.

The foundation of the reading of this paper is the idea that distance = viewing angle of a triangle = coupling coefficient [R1][R2]. The weight that connects two cells in the triangle-loop product is the value of the third cell and is a continuous number. However, which triples are connected is decided only by whether or not they share indices, and if they do not share them there is no coupling. The confinement of Claim 8 is this way of connection appearing as an exact selection rule on the initial value that is the octonion product table. A coupling that can be read as a continuous viewing angle, including the way of connection, was not obtained within the range of this paper. [Author's reading. A hypothesis; it needs verification]

| The author's reading | Supporting claims |
|---|---|
| A state in which the sum collapses to one term continues with the same length, but, within the range that could be followed, the shape repeats or becomes all 0 | Claim 5 (a complex state that can be written with exponents alone stays in the shape it was given), Claim 6 (in an initial value in which the sum collapses to one term the phase does not move) |
| To make a new relation, a sum is needed | Claim 6 (putting in a seed makes pairs of components), Claim 8 (the cells with a value increase) |
| Once the sum no longer collapses, the length becomes about 3 times at every step | Claim 7 (1, 17, 39, 125, 367 bits at 576 bits), the computation of Claim 8 (14, 43, 130, 393 bits) |
| The relations that are made are limited, and the cells that cancel remain exactly zero | Claim 8 (seed confinement) |
| The trustworthiness of the computation itself | Claim 1 (the errors of the engines and their effect) |

The results of the old engine (Claims 2–4) are not counted among the grounds of the author's reading. As observations in the same direction as the reading, the following 3 are recorded. Normalization only adjusted the exponent, and it also stopped the motion (Claim 2). What remained in the disturbance was only the internal phase of one grain (Claim 3). Since one step is cubic, the ratio of magnitudes between the parts is raised to the third power at every step, and only one remained (Claim 4).

### What was found

#### Upper tier: what was confirmed by the rebuilt engine and exact computation

**Claim 1  The errors of the engines and the range of their effect** [Fact confirmed by exact computation] [Fact confirmed by runs] (Section 2)

- The engines so far multiplied the three factors in an order different from the formula. For real and complex numbers the value is the same, and the difference is only in the rounding.
- The rebuilt engine agreed, at all steps and all digits of 30 runs × 1,000 steps, with a computation that traces the same truncation rule from the definition with Python integers alone. This does not mean that it agreed with the true value that includes no rounding.
- The octonion product table was verified with one step of 2×2×2 and 4 initial values, and all 64 pairs agreed. The three factors are multiplied in the order of the formula.
- Whether the difference of rounding grows depends on the initial value and the normalization. In a comparison with the old engine on the same 30 runs of $N = 8$ (a comparison between runs), the difference at step 1 is about $2^{-512}$ in every one. After that, the difference grew in 21 of the 30 runs, and in 9 it did not exceed $2^{-256}$ during 1,000 steps.
- Of the 38 published papers on Tri, those that multiplied in an order different from the formula, or in which the program does not decide the order, are 18 (Section 2.5).

**Claim 5  A complex state that can be written with exponents alone does not move from the shape it was given** [Fact confirmed by exact computation] [Fact confirmed by runs] (Section 6)

- For 2×2×2, the states of cells that can be written with exponents alone were enumerated in full over 2 ranges (16,777,216 for stage A, 64,000,000 for stage B). For most of them, at step 1 the sum can no longer be written with exponents alone (98.6 % for stage A). Among the states followed to 40 steps, there is no state that became impossible to write at step 5 or later.
- The states that could be written with exponents alone up to step 4 divide into three. They remain writable with exponents alone up to 40 steps (38,656 and 2,908), all cells become 0 (43,328 and 2,882), or the ratio of magnitudes between cells exceeds $2^{30}$ at step 3–4 (8,576 and 1,692; the following was stopped there).
- The period of the shape of the states that remained for 40 steps was only 1 or 2 (stage A: 15,808 with period 1, 22,848 with period 2. Stage B: 1,364 and 1,544).
- The states whose ratio exceeded $2^{30}$ can be written with exponents alone up to that point. They are not in the repetition of period 1 or 2. Since they were not followed further, it is not known whether the ratio goes on opening or what becomes of the relations of the phases.
- States that can be used as a background can be set from formulas in 2 ways of construction, not by trial and error.
- When those 7 were run for 1,000 steps, the shapes were of only 1 kind or 2 kinds, and what changed was only the one number that multiplies the whole. The mantissa stays at 1 bit.

**Claim 6  With octonion cells, too, a motion that keeps rotating did not appear** [Fact confirmed by runs] (Section 7)

- In the 6 runs with a tilt of the phase (4 with steps of 45 degrees, 2 keeping magnitude 1), values remained in all 512 cells during 1,000 steps, and they neither diverged nor vanished. The direction moves at every step. In all 6, over all of 1,000 steps × 512 cells, the angle to the direction one step before is 0.087° or more ($x$ and $-x$ are taken as the same direction).
- However, there is no motion that keeps rotating in the same direction. In the setting of 45 degrees (pattern 1), each of the 8 plates swings with a period of 2 steps near a fixed direction. In the setting of magnitude 1, the direction changes within a limited range for each cell.
- In the initial value in which plate $j$ is set in the direction of $e_j$, the sum of 512 terms collapses to one term, and all cells at all steps agreed exactly with the formula. The phase does not move.
- When a seed in the real part is put into only 1 cell there, the cells with a value come to have pairs of 2 components (0 and 1, 2 and 3, 4 and 5, 6 and 7).
- In 1 of the 4 runs with a seed (set_2 of Section 7.4 with the seed in the real part), the angles of 384 of the 512 cells stopped from step 184–231. The angles that stopped are of 12 kinds, which are 6 pairs 90 degrees apart. The angles of the remaining 128 cells keep moving in a way close to advancing 3 times at every step (degree of agreement 0.798; the agreement with 1 time is also 0.463). The net turns are negative in all 128 cells in the reading that takes $x$ and $-x$ as the same direction, about $-14$ turns on average (about 8 % of the sum of the angles turned, about 172 turns), and positive in all of them in the reading that takes them as different directions, about $+2$ turns on average. The average of $-3.5°$ per step is small compared with the spread of 67.7°, and it cannot be called a rotation in one direction.
- This claim is about the 12 initial values examined (6 with a tilt, 2 in which the sum collapses to one term, and 4 with a seed put into these). It is not a claim about octonion cells in general.

**Claim 7  Once the sum no longer collapses to one term, the length needed to write the state becomes about 3 times at every step** [Fact confirmed by runs] [Fact confirmed by exact computation] (Section 8)

- In the initial values in which the sum collapses to one term (the 2 runs without a seed), the mantissa stays at 1 bit during 1,000 steps.
- In the 4 runs in which a seed was put into 1 cell of the same initial values, the number of bits of the longest mantissa becomes almost 3 times at every step, and all 4 reach the precision of 576 bits at step 5. The values after that include rounding.
- In the computation with integers without rounding ($N = 8$ of Claim 8), too, the longest value becomes almost 3 times at every step, as 14, 43, 130, 393 bits, and becomes 2,582,837 bits in 11 steps.
- What first makes a number that cannot be written with one term is the sum. What then makes the length 3 times is the product of the 3 factors.

**Claim 8  Seed confinement** [Fact confirmed by exact computation] (Section 9)

- In the initial values in which the seed $(0, 1, 0) = 1/10000$ is added to the octonion product table and its direct products ($N = 8$, 64, 512), the components do not leave the cells where $d = i \oplus j \oplus k$ is 0 or 1. This is because the $d$ of the output cell is the XOR of the $d$ of the 3 factors (this holds for any initial value), and all cells of the product table have $d = 0$. The confinement is a property of this initial value.
- The cells with $d = 1$ at step 1 are $3N - 2$ in number (22, 190, 1,534). After that, the number stops at 104 (64 + 40) from step 2 for $N = 8$, and at 6,992 (4,096 + 2,896) from step 3 for $N = 64$, and does not increase. In the remaining cells, even where terms arrive, the sum becomes exactly 0.
- The range checked is 11 steps for $N = 8$, 8 steps for $N = 64$, and 1 step for $N = 512$.

**The part of Claim 4 that is a computation with integers** [Fact confirmed by exact computation] (Section 5.4, Section 5.5)

- The quaternion product table itself (an array of $N = 4$) grows a disturbance by exactly 3 times at every step in 16 of the 64 directions. The foundation of the complex version has only 1.
- On the packed background of $N = 8$, the factors of the first-order transformation over 2 steps are only 9, 1 and 0, and their numbers are 1, 43 and 468.

#### Lower tier: results of the old engine; not yet taken again

The following 3 are results of the old engine v0_7. This engine has two errors, in the handling of the mantissa and in the order of the product (Claim 1). They have not been taken again with the rebuilt engine. They are kept as a record, but are not counted among the grounds of the author's reading.

**Claim 2  Normalization does not make the state being looked for** [Result of the old engine; not yet taken again] (Section 3)

- Of the 5 kinds of normalization, only "per triangle" kept the shape of 2×2×2 with a seed for 40,000 steps at $N = 8$.
- However, "per triangle" also stops the motion. The motion remaining in the 32 that stopped among the 37 past runs is, at most, a reversal of sign at every step. It breaks a grain in a thin disturbance in 1 step.
- The grain without normalization (set in a cube of $N = 12$) kept its shape in the same disturbance, and its phase kept moving up to 6,000 steps.

**Claim 3  What kept the three conditions in a disturbance was only one grain** [Result of the old engine; not yet taken again] (Section 4)

- A grain in which quaternion units are attached to one pair of blocks facing each other kept its shape during 6,000 steps, and its internal phase kept moving, even when a disturbance ($2^{-14}$, $2^{-10}$) was put outside the grain ($N = 12$).
- When the disturbance was put both inside and outside the grain, the shape remained up to 6,000 steps for $2^{-14}$, $2^{-12}$ and $2^{-11}$, and for $2^{-10}$ the shape was lost between steps 5,631 and 5,640.
- What moves is the internal phase, and the position of the grain does not move. A motion that advances in a fixed direction has not appeared.

**Claim 4  When the rotations are increased, a disturbance reduces them to one** [Result of the old engine; not yet taken again] (Section 5)

- A state in which the phase rotates while all cells have a value can be set as an exact solution if it is complex with one rotating level, and it kept its shape for 240 steps even when a disturbance was put in.
- When the rotating levels were increased to 2–4, the shape collapsed in 15–17 steps, and when the directions were distributed to 3 with quaternions, in 13–20 steps, and after that they were reduced to one.

### What is not known

1. **How to read $x, y, z, t$**. Which quantity of the state corresponds to distance or to the direction of development is not decided.
2. **How much of the motion after the mantissa is used up is a property of the system**. The values from step 5 on include rounding. Except for the runs that agreed with the formula, this has not been separated.
3. **Whether the 12 kinds of angles that stopped depend on the precision**. Runs with a changed precision have not been made. Where the values of the angles come from is not known either.
4. **Whether the coupling coefficient works as a continuous viewing angle with octonion cells**. There is only an outlook from hand calculation, and it has not been checked.
5. **Whether the exact complex backgrounds remain when a disturbance is put in**. All 7 are without a disturbance.
6. **Whether, for $N = 8$ and above too, the shape of a state in which the sum keeps collapsing to one term is limited to repeating, becoming all 0, or having the ratio of magnitudes open**. The enumeration is for 2×2×2 only.
7. **What lies beyond for the states of 2×2×2 whose ratio of magnitudes exceeded $2^{30}$ (8,576 and 1,692)**. They were not followed beyond steps 3–4.

### Open tasks

Of the claims of this paper, those whose conditions are limited are stated explicitly. They are not removed from the claims, but are left as things to be checked next (Section 11.2).

1. Claims 2–4 are results of the old engine (v0_7). They have not been taken again with the rebuilt engine. Until they are taken again, they are not counted among the grounds of the author's reading.
2. Part of Claims 2–4 are results at sizes other than $N = 8$, 64, 512 (the grains are $N = 12$, the quaternion product table is $N = 4$, the rotating levels are $N = 4$–64).
3. There are 2 computations that have not been taken again (20,000 steps of one grain, and three grains). They are by computations that are not by a formal engine and are not counted among the claims.
4. The runs with the rebuilt engine are only for $N = 8$ and 2×2×2.
5. The number of steps of Claim 4 is up to 240 steps (30 steps for $N = 64$).
6. Claim 8 has not been checked exactly from step 12 on for $N = 8$ and from step 9 on for $N = 64$. The case of two seeds has not been verified.

### Conditions for refutation

The author's reading collapses if either of the following is shown.

- That a state is found in which the sum keeps collapsing to one term at every Tri and yet the shape keeps changing in a way that is neither a repetition of period 1 or 2, nor becoming all 0, nor only the ratio of magnitudes opening to one side.
- That a state is found in which the sum does not collapse to one term and yet the length needed to write the state does not increase, and moreover the shape keeps changing.

There is also a case in which the reading itself does not collapse but a consequence of the reading collapses. If it is shown that, even in a state whose length keeps increasing, the quantities that can be read from a run cut at a fixed precision (such as the angles that stopped of Claim 6) are the same when the precision is changed, then the increase of the length does not hinder the readout.

---

## 1. The system and the engines

### 1.1 The system

To an $N \times N \times N$ array $T_{ijk}$, the triangle-loop product

$$\mathrm{Tri}(T)_{ijk} = \sum_{p,q,r} (T_{ipq}\, T_{qjr})\, T_{rpk} \tag{1}$$

is applied repeatedly. The three factors are multiplied from the left in the order of the formula. If the values of the cells are real or complex numbers, the value is the same even if the order of the product is changed. If the values of the cells are octonions, the value changes with the order and with the position of the parentheses. The order is part of the definition.

If, for each second index $j$, the cells are seen as an $N \times N$ plate $M_j$ ($(M_j)_{ik} = T_{ijk}$), formula (1) can be written as follows.

$$M_j' = \sum_p (M_p M_j)\, M_p \tag{2}$$

The product of plates is the product of matrices.

Since Tri is a homogeneous cubic expression, the overall magnitude grows by the third power at every step. The engine holds a magnitude divided into an exponent (an integer, with no limit on the digits) and a mantissa (a fixed number of bits). In a run without normalization, no division enters.

### 1.2 Versions of the engines

| Engine | Value of the cells | Order of the product | Use in this paper |
|---|---|---|---|
| bigexp_v0_7 (old engine) | real | first × third factor first (different from the formula) | the runs of 12/22–12/25 (Claims 2–4) |
| bigexp_v0_8 | real, complex | same as above | the counterpart of the checks (Claim 1) |
| bitexact_v1_0, v1_1 (rebuilt) | real, complex | same as above (the value is the same) | checks 1–3, the 7 complex runs of 12/26 (Claims 1 and 5) |
| bitexact_v1_2 | real, complex, octonion | the order of the formula | the runs of 12/27 (Claims 6 and 7) |

The rebuilt engine holds the mantissa as a binary integer, and the engine decides where to round. The old engine left the computation and the rounding of the mantissa to a multiple-precision library (mpf of GMP, truncation) (Section 2.1).

### 1.3 Sizes and terms

The size of the runs of this paper is mainly $N = 8$. The experiments of the old engine include $N = 12$ (grains) and $N = 4$–64 (rotating levels). 2×2×2 ($N = 2$) was used for the enumeration and for the verification of the product table.

| Term | Meaning |
|---|---|
| array 1 | The stable 2×2×2 sign array of period 2, $(+,+,+,-,-,-,+,-)$ ([B], Section 1.2) |
| packed | A state in which all cells have a value |
| plate | The $N \times N$ matrix $M_j$ with the second index $j$ fixed |
| level | A factor of a direct product $F \otimes G$. $\mathrm{Tri}(F \otimes G) = \mathrm{Tri}(F) \otimes \mathrm{Tri}(G)$ holds (real and complex numbers; [S], Section 8.2) |
| grain | One pair of blocks facing each other, with the left multiplications by the quaternion units 1, i, j, k attached one each to 4 plates (Section 4) |
| shape | The state divided by the one number that multiplies the whole |
| seed | A small value added at one place of the initial value |
| disturbance c14 | $2^{-14} \times$ (average magnitude) $\times \cos(\sqrt{2}\, n)$ added to all cells. $n$ is the number of the cell |

---

## 2. Claim 1: the errors of the engines and the range of their effect

### 2.1 The defect in the handling of the mantissa

The old engine (bigexp_v0_1 to v0_8) moved the magnitude into an integer exponent and then left the computation and the rounding of the mantissa to the floating point of a multiple-precision library (mpf of GMP, truncation). The engine did not control how many digits are lost in a sum. On December 26, it was decided that the numbers of the experiments made with this engine are not used as grounds until the rebuilding is finished.

The rebuilt engine (bitexact) keeps the specification unchanged and holds the mantissa as an integer, so that the position of the rounding is explicit. The way of normalization, the reading of the initial values and the saving of the state are the same as in the old engine.

### 2.2 The error in the order of the product

On December 27, in the middle of the work of extending the engine to octonion cells, it was found that the engine does not multiply in the order of formula (1). The C++ engine, in all versions from the first one to bitexact_v1_1, multiplied the first factor and the third factor first (there are 13 sources. In version numbers there are 11; v0_6 has two lines, and v1_1 includes the copy kept at the time of the review. The lines concerned in the 13 sources are given with line numbers in the record of the check). For real and complex numbers the value is the same, but since rounding enters at every product, the way the rounding enters is different. In bitexact_v1_2 this was corrected to the order of the formula.

### 2.3 Checks of the rebuilt engine [Fact confirmed by exact computation] [Fact confirmed by runs]

| Check | Content | Result |
|---|---|---|
| Check 1 | The rebuilt engine v1_0 and the old engine v0_8 are compared on the same 30 runs of $N = 8$ (2 initial values × 5 normalizations × 3 placements), 1,000 steps, at all steps and all cells. The rebuilt engine is set to 576 bits, and the old runs on the other side to 512 bits (the mantissas in the files of the initial values have 513–576 bits, and the old engine received them as they are and ran). The difference contains this difference in the number of digits in addition to the difference between the engines | The difference at step 1 is about $2^{-512}$ in every run. After that, Table 1 |
| Check 2, 3 | Every step of the saved runs is computed again with Python integers alone, following the definition of the engine (including the rule of truncation), and compared at all cells and all digits | Check 2: the same values at 30 runs × 1,000 steps = 30,000 steps. Check 3: including runs whose starting state was multiplied by 2, 4 and $-1$, runs with a different number of threads, and runs resumed from the middle, the 3 sets computed again with integers (30,000 steps, 600 steps, 12,000 steps) all give the same values |
| Product table | The octonion product table of bitexact_v1_2 is verified with 2×2×2, 1 step and 4 initial values | All 64 pairs agree. In all 4 runs, the 64 components after 1 step are all equal to the answer of the order of the definition. The components equal to the answer of the old order $(T_{ipq} T_{rpk}) T_{qjr}$ number only 43, 35, 50 and 0 in the 4 runs. The components equal to the answer of the order that differs only in the parentheses, $T_{ipq} (T_{qjr} T_{rpk})$, number 64, 57, 52 and 8; initial value 1 has the same answer from the start, so the parentheses are distinguished by initial values 2–4 |

**Table 1**  The step at which the difference between the rebuilt engine and the old engine ($\log_2$ of the ratio to the largest cell) first exceeds a threshold.

| Initial value | Normalization | Step exceeding $2^{-256}$ | Step exceeding $2^{-3}$ |
|---|---|---|---|
| No disturbance, disturbance c14 | none | 162–163 | 322 |
| No disturbance | whole, per 8×8×8 | 165 | 324–325 |
| No disturbance | per cell | 198 | 384 |
| No disturbance | per triangle | 379–380 | 744 |
| Disturbance c14 | whole, per 8×8×8, per triangle | not exceeded | not exceeded |
| Disturbance c14 | per cell | 41 | 47 |

![Figure 2  Difference between the engines](figures_added_for_the_numerical_experiment_paper_from_saved_data_engine_difference_enumeration_7_complex_runs_mantissa_bits_parts_by_plate_stopped_angles_v1_20261228/figures_v4/figure_a1_difference_between_the_rebuilt_engine_and_the_old_engine_n8_30_runs_title_on_two_lines_en.png)

**Figure 2**  Difference between the rebuilt engine and the old engine ($N = 8$, 30 runs, 1,001 steps). In Figures 2, 9, 10, 13, 14 and 16, the title inside the figure still carries the number given when the figure was made (Figures A1, A2, A3, A6, A7, A8).

Checks 2 and 3 are an agreement with a computation that follows the same rules down to the position of the rounding. They are not an agreement with the true value without rounding. Also, the program of the checks was written from the same comments as the engine, so if the definition itself has been misread, the misreading enters both in the same way. Check 1 is a comparison between runs. The two engines of check 1, v1_0 and v0_8, multiply in the same order (both multiply the first factor and the third factor first; Section 1.2). The difference of Table 1 comes from the different handling of the mantissa and from the difference between 512 and 576 bits. It is not a difference caused by the order of the product.

In 21 of the 30 runs the difference grew, and in 9 runs it did not exceed $2^{-256}$ during the 1,000 steps. The 6 runs with no normalization exceed $2^{-256}$ at steps 162–163 and $2^{-3}$ at step 322. The difference in rounding grows by a factor of about 3 per step, and at a precision of 576 bits it comes to the surface after a little more than 300 steps.

Table 1 gives the step at which the difference first exceeds a threshold. There are runs in which the difference falls again after exceeding it. Without disturbance, for the normalizations "whole" and "per 8×8×8", the 2 runs of the placement c1pi (one of the 3 placements) exceed $2^{-256}$ at step 165 and $2^{-3}$ at step 324, then fall from step 364, and stay at $2^{-350.4}$ from step 368 on (the dotted green line that drops to $-350$ in the left panel of Figure 2). Why it falls has not been examined. The numbers of Table 1 were counted again in v1.1, for each of the 30 runs, from the table behind Figure 2, and all were found to be the same (Appendix E).

### 2.4 How to read the effect

The numerical difference caused by the error in the order of the product is, if any, only a difference in rounding. This is because these 13 sources have no type for quaternion or octonion cells, and there is not a single experiment in which the engine multiplied cells as quaternions or octonions. The size of that difference in rounding has not been measured in this paper. The 7 runs in which v1_1 and v1_2, which differ only in the order, were compared on the same initial values (the controls of Section 7.1) had the same values at all steps; but in these 7 runs the mantissa stays at 1 bit and no rounding enters, so it is natural that no difference appears, and they give no measure of the size. Also, "only a difference in rounding" does not mean "the result is the same". The effect is divided by the kind of claim.

| Kind of claim | Effect |
|---|---|
| Claims by exact computation with integers, rational numbers and symbolic expressions | Not affected |
| Claims up to the number of steps before the rounding comes to the surface (about 160 steps at 576 bits, proportional to the precision) | Not affected (the difference is $2^{-256}$ or less) |
| Claims, for runs with a disturbance, on whether the shape remains and at how many steps it collapses | The details of the number of steps can change. The disturbance ($2^{-14}$ and the like) is far larger than the rounding ($2^{-512}$ or less), so it is expected that the disturbance decides how the shape collapses [Unconfirmed inference] |
| Claims, for long runs without a disturbance, on where the directions grown from the rounding fall | Can change. The time of the fall is decided by the precision, and the destination of the fall changes with the way the rounding enters |

### 2.5 List of the effect on the published papers [Fact confirmed by exact computation]

For the 38 published papers on Tri, the arrangement of the factors in the formula of the text and the order of the product in the programs that the paper names were checked with line numbers (December 27). In the papers that write the definition of Tri with indices, the formula is in the arrangement $T_{ipq}\, T_{qjr}\, T_{rpk}$ in all of them (the text of rapid reports H, I and J is written in the form of plates, and the text of Part 5, 10 and 11 has no formula with indices).

| Class | Number | Papers |
|---|---|---|
| Multiplied in the order of the formula | 17 | Rapid reports 2–7, Part 3–10, rapid report K, the synthesis (11/30), [Can]. Of these, Part 5, 8, 9 and 10 also have lines that do not write the order of the product (an `einsum` that takes the three together). This is an `einsum` without `optimize`, which was confirmed to multiply in the order of the formula (the paragraph later in this section). What was counted as an error are the lines with `optimize`, which let numpy choose the order, and the lines that write an order different from the formula |
| Error: first × third factor first (the C++ engine) | 5 | [Err], [P1], [S], [B], [Har] |
| Error: second × third factor first | 4 | Rapid reports H, I, J, [Hex] (the line of experiment 6. Experiments 1, 4a and 11 of exact computation and experiment 8 of multiple precision are in the order of the formula; experiments 3 and 7 use the reduced cubic formula. It also names the programs of rapid reports A–G with the order left to numpy) |
| Error: order left to numpy | 9 | Rapid reports A, B, C, D, E, F, G (rapid report G also has one program of the exact product of plates in the order of the formula), rapid report 1 ([R1]), the full paper ([Full]). The last 2 papers have both programs in the order of the formula and programs with only the order left to numpy (6 programs, 1 program) |
| Computed with an arrangement of indices different from the formula | 1 | Part 11 ($\sum T_{apq} T_{bqr} T_{crp}$. The same value as $-\mathrm{Tri}$ only for a totally antisymmetric array. It multiplies the first × second factor first. It also has a reduced cubic formula. The array computed with this arrangement is the structure constants of $E_8$ multiplied by a weight that does not change under permutations of the three indices, and it is totally antisymmetric. The program checks the total antisymmetry of the structure constants. It is therefore not counted as an error) |
| No line that computes Tri | 2 | Part 2, the synthesis of A–F |

The 18 papers with an error are all computations with real or complex numbers. The effect is as in the table of Section 2.4, and the main point of each paper does not change. The theorems and propositions of [Hex] are based on exact computation (in the order of the formula) and are not affected. The numbers from runs in [S], [B] and [Har] are mainly in the range of steps before the rounding comes to the surface or in the range supported by exact computation, but the numbers have not been taken again paper by paper. None of the 18 papers contains a statement that the order of the product differs from the formula. This paper is that statement.

Rapid report 1 and the full paper have both programs in the order of the formula and programs that compute Tri only with the order left to numpy. The 6 programs of rapid report 1 are used for the computation of $N = 16$ in Section 4 and the computation of 2 blocks in Section 7 (`tri_loop_sedenion_and_multi_v0.py`), the classification of the 1,024 cases in Section 5.1 (`tri_loop_octonion_spectrum_v0.py`, `tri_loop_32cell_analysis_v0.py`), the tracking and the verification of the 8 cells in Section 5.2 (`tri_loop_octonion_survivor_v0.py`, `tri_loop_8cell_analysis_v0.py`), and the tracking of 20,000 steps in Section 6 (`tri_loop_32cell_long_v0.py`). What is based on programs in the order of the formula is the integer computation of $N = 2$, 4 and 8 in Section 4 and the large crystals of Sections 7 and 8. The 1 program of the full paper (`tri_loop_octonion_spectrum_v0.py`) is used in Chapter 2, which gathers the results of rapid report 1. The same reason as for rapid reports A–G applies to the numbers of these 7 programs. By the same criterion by which [Hex] was counted as an error because it has the line of experiment 6 even though it has exact computation in the order of the formula, these 2 papers are also counted as errors.

The classes were judged again on December 28, by picking up again the lines that compute Tri from all the named programs (Appendix A.4). 3 papers changed from the classes of December 27. Part 11 was moved from "does not name a program that computes Tri" to "computed with an arrangement of indices different from the formula", and rapid report 1 and the full paper were moved from "in the order of the formula" to "order left to numpy". The errors went from 16 papers to 18 papers.

The order in which the specification left to numpy (`einsum` with `optimize`) actually multiplies was checked with arrays for which the output has only one term. With numpy 2.4.4 on the author's computer, it multiplied the second × third factor first. `einsum` without `optimize`, and the function `tri_prod_fast` used by the 17 papers in the order of the formula, multiplied the first × second factor first [Fact confirmed by exact computation. Limited to this version of numpy and one set of values. The sizes are $N = 8$ and 64, and `einsum` without `optimize` only $N = 8$].

The sources of the coefficients of the reduced cubic formulas were traced for all 3. The coefficient table of Part 11 is made by the program of the same paper, multiplying the first × second factor first, and is checked against the direct computation in 248 dimensions. The 14-term formula of experiments 3 and 7 of [Hex] is derived from the product of plates in symbolic computation (in the order of the formula, exact). The 2-line formula of rapid reports H and I has been checked against the direct computation in 54 dimensions (a product of plates that multiplies the second × third factor first) for 30 steps, and the difference is $1.3 \times 10^{-13}$. The 8 items that could not be found from their names in the check of December 27 were all identified (names written with the middle omitted, names written together, tool programs). Among those that compute Tri, the 1 program of [Can] and the 12 programs of rapid report K are in the order of the formula. The 2 of [Hex] are working copies that the table of the paper marked as "not cited here", and the original programs are the order left to numpy and a different arrangement of indices (classified on December 27). None of the 8 changes the classes.

What has not been checked: whether the version of numpy at the time of publication (November 28 to December 1) multiplied in the same order has not been checked (the appendix of rapid report 1 writes NumPy 2.0.2). Whether the zip on Zenodo at the time of publication and the files of the repository are the same has not been checked. For the reduced cubic formulas, there are 2 points that could not be traced. For the 2-line formula of rapid reports H and I, the computation that derived the 4 coefficients has not been found. There is only the check against the direct computation in 54 dimensions. For the formula of 5 components in Part 11, in which the coefficients were copied as numbers, the agreement with the original coefficient table has been checked at only 1 point (the point where the 5 components are equal). The papers before Tri have not been examined.

---

## 3. Claim 2: normalization does not make the state being looked for

From this section to Section 5, the results are [Result of the old engine; not yet taken again]. What was seen in runs is marked [Result of the old engine]. The integer computations (the eigenvalues of Section 5.4, and Section 5.5) are not affected by the errors of the engine.

Engine v0_7. The normalization has 5 ways: none, whole, per 8×8×8, per cell, per triangle. "Per triangle" divides each term of the sum of formula (1) (the triangle $(p, q, r)$) by the product $a_{pq}\, b_{qr}\, c_{rp}$ of the lengths of its three sides before adding it, where $a_{pq} = \sqrt{\sum_i T_{ipq}^2}$, $b_{qr} = \sqrt{\sum_j T_{qjr}^2}$, $c_{rp} = \sqrt{\sum_k T_{rpk}^2}$. A triangle with a side of length exactly 0 is not added. "Per cell" divides each new cell by the square root of the sum of the squares of the terms that were added into it. A cell that is exactly 0 stays 0 (v1.0 wrote "by the magnitudes of the three factors"; what divides is the lengths of the sides, not the magnitudes of the factors themselves).

### 3.1 Only "per triangle" keeps the 2×2×2 with a seed [Result of the old engine]

The base-point state (sparse) and the packed state were run for 40,000 steps, without a seed and with a seed, with the 5 ways of normalization ($N = 8$. With a seed at $N = 64$, 5,000 steps).

| State | none | whole | per 8×8×8 | per cell | per triangle |
|---|---|---|---|---|---|
| Without a seed (3 states) | kept | kept | kept | kept | kept |
| $N = 8$ sparse, with a seed | collapses (opening of magnitudes $7.7 \times 10^4$) | same as left | same as left | breaks at steps 10–20, and all becomes 0 at step 66 | **kept** (opening 1.055) |
| $N = 8$ packed, with a seed | collapses (opening $3.0 \times 10^7$) | same as left | same as left | collapses | **kept** (opening 1.046) |

As long as no seed is put in, the 2×2×2 shape is kept for 40,000 steps with any normalization. In the 2 states of $N = 8$ with a seed, only "per triangle" kept the shape. In the runs with a seed put into the sparse state of $N = 64$ (5,000 steps), the 2×2×2 shape remained in 3 ways, none, whole and per triangle (opening of magnitudes 1.002); per 8×8×8 became a shape that is not 2×2×2, and per cell collapsed. The "only" of the heading is the result for the 2 states of $N = 8$. The 5,000 steps of $N = 64$ are shorter than the 40,000 steps of $N = 8$, and whether the shapes of "none" and "whole" remain beyond that has not been looked at.

![Figure 3  The 5 ways of normalization](unified_engine_v2/bigexp_v0_7_normalization_by_parameter/figures/figure_five_ways_seeded_20261222_en.png)

**Figure 3**  How the shape is kept under the 5 ways of normalization, for the states with a seed.

### 3.2 "Per triangle" also stops the motion [Result of the old engine]

37 past runs (25 runs of $N = 8$ and 12 runs of $N = 64$, chosen from the runs made before the 2×2×2 array was found) were run again with "per triangle", with the same initial values and the same length. 32 runs stopped. The motion that remains in the 32 stopped runs is at most a reversal of the sign at every step (period 2).

![Figure 4  The 37 past runs](unified_engine_v2/bigexp_v0_7_normalization_by_parameter/figures/figure_37_past_runs_none_against_triangle_20261222_en.png)

**Figure 4**  Comparison of no normalization and "per triangle" for the 37 past runs.

In the run in which a thin disturbance was put into one grain (Section 4), "per triangle" broke the grain in 1 step. With no normalization, the grain kept its shape in the same disturbance, and the phase went on moving up to 6,000 steps.

On December 25, the same comparison was made with the initial values of the quaternion levels (Section 5.4). "Per triangle" extended the length over which the shape is kept without a seed from 325 steps to about 700 steps, but after that it fell into another shape and stopped. With a seed, both lost the initial shape in 10–20 steps. Even when continued to 40,000 steps, a state in which the phase goes on rotating was not obtained.

**Summary**: normalization has, at the same time, the action of keeping the shape and the action of stopping the motion. The state that is sought, "the shape does not break and the phase goes on rotating", could not be made by normalization.

---

## 4. Claim 3: what kept the three conditions in a disturbance was only one grain

### 4.1 The grain

When a small change was added to a set of 4 plates made by attaching the quaternion units to a cycle of length 16 (one block of the body multiplied by $(1 + 2^{-20})$, shift of the plates $d = 4$, 40 steps), only one pair out of the 16 places of each plate remained (December 22). It is a block that goes back and forth between the positions $x$ and $y$ in 2 steps, and the left multiplications by the units 1, i, j and k ride on the 4 plates, one on each. This is called a grain. The values of the cells are real numbers.

The first-order map of one grain was examined with 2 ways of counting. The array examined is 5 plates (the 4 plates of the grain and 1 empty plate) × 12 × 12, with 720 entries (12 is 3 positions of 4 seats each: the 2 positions of the grain and 1 empty position). It is not the array of the runs of $N = 12$ itself (1,728 entries). Whether reducing the empty plates to 1 changes the result has not been checked. In both ways of counting, 480 of these 720 directions vanish in 1 step and 240 directions remain. The 480 directions that vanish are all disturbances outside the grain.

- Eigenvalues of the 2-step map at the starting state (phase 0) (December 22, double precision): factor 9 in 4 directions (the overall magnitude and the 3 directions of the phase), factor 1 in 236 directions, 0 in 480 directions.
- Directions carried over at each step in which the grain of phase $\varphi$ moves to the grain of phase $3\varphi$ (December 24, with the axis of the phase fixed to one axis and computed in fractions. The factors are ratios to the grain): factor 3 in 2 directions (the shift of the phase of the grain and the overall magnitude), factor $+1$ in 126 directions, factor $-1$ in 112 directions, 0 in 480 directions. Of the 238 directions of factor $\pm 1$, 134 directions are changes of the basis of the indices and recombinations of the plates, and the shape does not change. The remaining 104 directions are changes of the shape.

The number of growing directions differs, 4 and 2, because what is counted differs. The former are the eigenvalues at one state, and the latter are the directions carried over along the path on which the phase moves. The directions that tilt the axis of the phase toward the remaining 2 axes are counted as growing directions in the former and are not among the 2 growing directions in the latter. The correspondence that they are among the 134 directions of the change of basis in the latter is the author's reading and has not been checked directly [Numerical computation and exact computation. The correspondence is the author's reading]. In either way of counting, one grain has no growing direction other than the phase and the overall magnitude.

### 4.2 Runs of 6,000 steps [Result of the old engine]

Engine v0_7, no normalization, $N = 12$, 12,288 bits, 6,000 steps.

| Disturbance | Where it was put | Result |
|---|---|---|
| $2^{-14}$ | outside the grain | The shape remains up to 6,000 steps. The phase goes on moving (0.13°–179.61° in the last 100 steps). The share outside the grain is $3 \times 10^{-7}$–$5 \times 10^{-7}$. The strength of the 4 plates stays at 0.25000 |
| $2^{-10}$ | outside the grain | The shape remains up to 6,000 steps. The phase goes on moving. The collapse of the shape reaches $4.7 \times 10^{-2}$ in the last 100 steps |
| $2^{-14}$, $2^{-12}$, $2^{-11}$ | inside and outside the grain | The shape remains up to 6,000 steps |
| $2^{-10}$ | inside and outside the grain | **The shape of the grain is lost between steps 5,631 and 5,640**. From step 5,650 the phase stops at 87.43° |

![Figure 5  One grain, 6,000 steps](unified_engine_v2/bigexp_v0_7_normalization_by_parameter/figures/figure_2_one_pair_6000_steps_20261222_en.png)

**Figure 5**  One grain, 6,000 steps with the disturbance put outside. The share outside the grain, the collapse of the shape, and the growth per step.

![Figure 6  Disturbance inside and outside the grain](unified_engine_v2/bigexp_v0_7_normalization_by_parameter/figures/figure_7_one_pair_inside_and_outside_20261224_en.png)

**Figure 6**  One grain, 6,000 steps with the disturbance put inside and outside. $2^{-10}$ loses the shape at steps 5,631–5,640.

What increased first, before the break, was the values outside the grain. The share outside made peaks several times and returned to about $10^{-4}$, and only the last peak did not return. Even in the directions whose first-order factor is 1, the second-order effect remains over a long number of steps. For weak disturbances, the 6,000 steps could be explained by the formula up to second order. The difference between the formula and the run is within 0.09 % for $2^{-14}$ and within 5.9 % for $2^{-12}$ (for $2^{-12}$, within 1.9 % if only the magnitude averaged over 25 steps before and after is compared). For $2^{-11}$ it exceeds 10 % in the latter half [Numerical computation]. The way $2^{-10}$ breaks changes with the sequence of phases that are passed.

### 4.3 Only the internal phase moves

The phase moves by the rule that it is tripled at every step. It is not a constant rotation but an irregular motion in which slight differences spread. The position of the grain does not move. No motion that advances in a fixed direction has appeared.

The cases with more grains are as follows (December 22 to 24).

- For 2 grains at the same 2 positions with only the plates separated, the phase of both went on moving up to 6,000 steps when there was no disturbance. The angle between the 2 stays at 14.25° and does not change [Result of the old engine].
- 2 grains with different axes (i and j) advanced for 6,000 steps as the formula says, and repeated a nearly straight-line arrangement and rests. However, they cannot be said to be robust against disturbance. The component that cannot be written in the shape of grains grew from the rounding $2^{-12288}$ to $2^{-7930}$ in 6,000 steps [Result of the old engine].
- The speed at which the values outside grow with 2 grains is decided by the difference $\Delta$ of the phases of the 2 grains, and is a factor of $1/\cos\Delta$ per step [Numerical computation].

**Computations not counted as claims**. In the first search of December 22, the following were obtained: one grain keeps its shape for 20,000 steps in a disturbance of $2^{-14}$ or less; even when 3 grains are placed, a state in which only the three-body relation is kept is not found in a form that withstands disturbance; all 405 runs of 2 and 3 grains leave the starting shape within 15 steps. These are from computations that are not the formal engine (double precision and 200 digits), and they have not been taken again with the formal engine. In this paper they are recorded as background and are not counted as claims (Appendix A.4).

---

## 5. Claim 4: when the rotations are increased, a disturbance reduces them to one

One grain went on rotating in phase, but it has no counterpart. So a state in which the whole goes on rotating, with values in all cells, was placed by hand, and it was examined whether it is kept when a disturbance is put in (December 25, engine v0_7, no normalization).

### 5.1 Complex version: one rotating level [Result of the old engine]

In the product of levels, the rigid levels (array 1, all ones) are multiplied by a rotating level (a 2×2×2 level whose 2 plates are both $\cos\theta \cdot 1 + \sin\theta \cdot J$, with $J = [[0, 1], [-1, 0]]$). The rotating level becomes $\mathrm{Tri} = 2 \times$ (rotation by the angle $3\theta$) [Derived consequence]. The angles are 23/124 turns (returns in 30 steps), 3/16 turns (returns in 4 steps), and $\cos = 3/5$ (does not return).

- Without disturbance: for all of $N = 4$–64, the runs agreed with the formula within the range of the rounding (at 1,024 bits the difference is at most $2^{-646}$). 23/124 returns every 30 steps, and the winding number in 240 steps is exactly 240.
- With disturbance: it keeps its shape and goes on rotating. The angle departs from the formula (the deviation of the angle grows by a factor of 3 per step, and it departs by 1° or more at steps 10–16 in the runs with disturbance c14 put into all cells, and at steps 4–8 in the runs with a disturbance put into only one place). The difference of the angles of the 2 plates does not change for 240 steps. The share outside the product of levels stays at the size of the disturbance put in and does not grow. The same for $N = 8$, 16, 32 and 64 (64 is 30 steps).

What is kept is the shape, the continued rotation, and the difference of the angles of the plates. The angle itself is not kept.

### 5.2 Complex version: 2 to 4 rotating levels [Result of the old engine]

$N = 32$. The share outside the product of levels grows by 3.17 bits per step from about step 6, and levels off at steps 15–17. The value at which it levels off is 0.500 for 2 rotating levels, 0.750 for 3 and 0.887 for 4, and does not change up to step 240 (the saved value is $-0.17309543$ in $\log_2$, that is, 0.88694. It is the same from step 29 to step 240).

![Figure 7  Complex version](figures_added_for_the_numerical_experiment_paper_from_saved_data_engine_difference_enumeration_7_complex_runs_mantissa_bits_parts_by_plate_stopped_angles_v1_20261228/figures_v5/figure_14_complex_version_share_outside_the_product_of_levels_20261225_title_on_two_lines_en.png)

**Figure 7**  Complex version. The share outside the product of levels.

When there are $K$ rotating levels, $2^{K-1}$ parts are formed that rotate with the sums and differences of the angles. Since 1 step is cubic, the ratio of magnitudes between the parts is cubed per step, and only one remains. If only one remains, the share outside is $1 - 2^{-(K-1)}$ (0.5, 0.75, 0.875), which nearly agrees with the values of the runs (0.500, 0.750, 0.887). In the case of 4 it differs by 0.012 [Unconfirmed inference].

### 5.3 Quaternion version: rotations distributed over 3 directions [Result of the old engine]

The plates of a 4×4×4 level are taken as the left multiplications of the quaternions, and rotations are distributed over the 3 directions. The plates are the left multiplications by $q_0 = 1$ and $q_a = \cos\theta_a + e_a \sin\theta_a$ ($a = 1, 2, 3$), and the angles $\theta_a$ are taken in 3 ways: all three 23/124 turns; with a small offset, 91/496, 92/496, 93/496 turns; with a large offset, 23/124, 69/124, 83/124 turns. How the deviation from the form of left multiplication is measured follows the definition of the readout in `quat_lib_…_20261225.py` (it is not written out in the text). Without disturbance the runs agreed with the formula. When a disturbance is put in, the deviation from the form of left multiplication grows by about 3 bits per step, and the form of left multiplication collapses at steps 13–20. After that, the table of inner products between the plates becomes rank 1, and the 4 plates become real multiples of one and the same matrix (the share of the largest eigenvalue is 0.998 or more. At $N = 16$ of Figure 8, steps 20–40). The same for $N = 8$, 16 and 32. It does not depend on the size of the offset.

![Figure 8  Quaternion version](figures_added_for_the_numerical_experiment_paper_from_saved_data_engine_difference_enumeration_7_complex_runs_mantissa_bits_parts_by_plate_stopped_angles_v1_20261228/figures_v5/figure_15_quaternion_version_largest_share_and_left_multiplication_form_20261225_titles_on_two_lines_en.png)

**Figure 8**  Quaternion version (runs of $N = 16$). The share of the largest eigenvalue and the deviation from the form of left multiplication.

### 5.4 Another placement of the quaternion levels, and a property of the product table itself [Fact confirmed by exact computation]

When the plates are taken as "the matrices that multiply by the unit $e_j$ of the product table from the left and by the phase $u_j$ from the right", the shape is closed under Tri, and the 4 plates remain orthogonal [Derived consequence]. The directions of the phase also remain 3. However, the angles of the phase settle at 0 and 1/4 turn and do not move after that. They settle in 11–12 steps for 2 of the 3 ways of distributing the angles, and in 165 steps for the remaining 1. The placement of Section 5.3 is "it rotates, but the directions are reduced to one", and this placement is "the directions remain, but it does not rotate". Each has only one half of the aim.

The cause lay before the placement. For the states that return to a constant multiple of themselves, the eigenvalues of the first-order transformation were computed with integers.

| State | Directions that grow by a factor of 3 at every step | Directions of factor 1 |
|---|---|---|
| Quaternion product table ($N = 4$, 64 components) | 16 | 48 |
| Base of the complex version (array 1 ⊗ all ones) | 1 (its own magnitude) | — |

The quaternion product table, already before rotations or directions are placed on it, grows a disturbance by a factor of exactly 3 at every step in 16 of the 64 directions.

This initial value (the state that settles into a cross shape) was run for 1,000 steps at $N = 8$ and $N = 64$ [Result of the old engine].

| | Without a seed | Seed $2^{-14}$ |
|---|---|---|
| $N = 8$, no normalization | Leaves the cross shape at step 325; at step 328 the plates of the levels become multiples of one matrix, and it stops | Leaves at step 10, falls into the same shape at step 14 and stops |
| $N = 64$, no normalization | Leaves at step 325, falls into the same shape at steps 328–329 and stops (the difference from 1 step before is $2^{-1040}$) | At steps 13–16, the 3 levels fall into the same shape one after another and stop |
| $N = 8$, per triangle (40,000 steps) | Kept for about 700 steps, moves to another shape (rank 2) at steps 745–756, and stops | Loses the shape in 10–20 steps. The shape changes once more at steps 22,800–22,900, and it stops |

Even without a seed, the difference from the formula that is present at step 0 ($2^{-576}$. Runs set to 512 bits) grows by a factor of exactly 3 at every step and comes to the surface at step 325. The destination is a state in which the level has become a product of 3 vectors $x_i c_j z_k$, and this shape does not change its direction under Tri. Growth occurs, but beyond it neither a distribution of directions nor a phase that goes on rotating remained. The row of $N = 64$ without a seed was read in this paper from the saved table of readouts (it is not in the analysis record of December 25).

### 5.5 Directions that remain on the packed background [Fact confirmed by exact computation]

For the packed background of $N = 8$ (array 1 ⊗ all ones ⊗ all ones), the first-order transformation $J$ of 2 steps (a 512×512 integer matrix) satisfies $J(J - \kappa)(J - 9\kappa) = 0$. Here $\kappa$ is the number by which the background is multiplied in 2 steps (with the background $T_0$, $\mathrm{Tri}(\mathrm{Tri}(T_0)) = \kappa\, T_0$, $\kappa = 2^{32}$). Since the three roots are all different, $J$ is diagonalizable, and the eigenvalues of $J/\kappa$ (the factors relative to the background) are only 9, 1 and 0. Their numbers are 1, 43 and 468, determined from the traces of $J/\kappa$ and of its square. Of the 43 directions of factor 1, 26 are changes of basis, and the remaining directions with content are 17. The destination of the second-order flow above them is only a 3-dimensional space, and there are 107 quadratic forms that the flow keeps. Whether the orbits are closed has not been examined.

**Summary**: the placements that add rotations were reduced to one by a disturbance, both when commuting rotations were stacked level by level and when rotations of different directions were distributed in the same level. Since 1 step is cubic, the ratio of magnitudes between the parts is cubed per step. If there is even a slight difference, only one remains.

---

## 6. Claim 5: a complex state that can be written with exponents alone does not move from the shape it was given

From here on, the results are those of the rebuilt engine.

### 6.1 Why complex numbers, and why powers of 2

Tri cubes the magnitude at every step. The exponent absorbs the magnitude, so the problem is the mantissa. If the sum does not collapse to one term, a number that cannot be written with one term appears, and after that the mantissa grows longer at every product (Section 8). If an irrational number (for example the $\cos$ and $\sin$ of the angle 23/124 turns) is placed in the initial value, rounding enters at the moment it is placed, and that rounding grows by about 3 times per step (Section 2.3). So the values of the cells were restricted to the form

$$T = i^a (1 + i)^n \qquad (a \in \{0,1,2,3\},\ n \text{ an integer})$$

The phase takes 8 values in steps of 45°, and the magnitude is a power of $\sqrt{2}$. The product of numbers of this form is of the same form. The sum is not always of the same form. Only the states in which the sum stays in this form in all cells at every Tri go on while they can be written with exponents alone. How many such states exist was counted.

### 6.2 Enumeration of 2×2×2 [Fact confirmed by exact computation]

For 2×2×2, the states in which all 8 cells are of this form were counted in full, with integer computation, over the following 2 ranges.

- Stage A: all 8 cells with 8 phases ($a = 0$–3, $n = 0, 1$). $8^8 = 16{,}777{,}216$ states.
- Stage B: $T_{000} = T_{001} = 1$ is fixed, and the other 6 cells take 20 values each, $a = 0$–3 and $n = -2$–2. $20^6 = 64{,}000{,}000$ states. They include states in which the magnitude differs from cell to cell. Two cells can be fixed to 1 because under the diagonal change of the first and the third index, $T_{ijk} \to d_i\, e_k\, T_{ijk}$ ($d_i e_i = c$), $\mathrm{Tri}$ is only multiplied by $c^2 d_i e_k$ (checked on 483 examples; no disagreement). States in which $T_{000}$ or $T_{001}$ is 0 are not in stage B.

Each state was advanced up to 40 steps, and it was checked whether all cells again become $i^a(1+i)^n$ or 0 (whether the state can still be written with exponents alone). If even 1 cell can no longer be written so, the state is stopped at that step. States in which the ratio of magnitudes between cells exceeded $2^{30}$ (a difference of 60 in $n$) were also not followed beyond that point. This is because the computation that follows huge exponents did not finish.

| | Stage A | Stage B |
|---|---|---|
| Total | 16,777,216 | 64,000,000 |
| Can no longer be written with exponents alone at step 1 | 16,549,184 | 63,984,834 |
| Can no longer be written so at steps 2–4 | 137,472 | 7,684 |
| Can be written with exponents alone, but the ratio of magnitudes exceeded $2^{30}$ at steps 3–4 (not followed beyond that point) | 8,576 | 1,692 |
| All cells become 0 | 43,328 | 2,882 |
| States that remained writable with exponents alone up to 40 steps | 38,656 | 2,908 |
| Of these, period of the shape 1 | 15,808 | 1,364 |
| Of these, period of the shape 2 | 22,848 | 1,544 |

Among the states followed up to 40 steps, there is no state that could no longer be written so at step 5 or later (the states in which the ratio exceeded $2^{30}$ were not followed beyond step 4). The period of the shape (the state divided by the one number that multiplies the whole) of the states that remained for 40 steps is only 1 or 2; there is none of 3 or more. The phase that multiplies the whole makes one turn in at most 8 steps. In the state taken as an example, the exponent advances by the rule $n' = 3n + 3$.

**States in which the ratio of magnitudes exceeded $2^{30}$**. The 8,576 and the 1,692 states could be written with exponents alone up to steps 3–4, and there the ratio of magnitudes between cells exceeded $2^{30}$. The enumeration saw them only this far. Their destination is different from that of the states that remained for 40 steps (period 1 or 2), and they have not entered a repetition of period 1 or 2. The reading of this paper is that for these states "beyond that point too, the ratio of magnitudes only opens in one direction". This is the view that they go in the direction in which only the large cells remain. However, this has not been checked [Unconfirmed inference]. Whether they can still be written with exponents alone beyond that point, whether the ratio goes on opening, and how the relation of the phases moves have not been looked at, none of them. The possibility remains that a state that meets condition for refutation 1 is among them. The review by XSci pointed out that these states could be followed further by holding the exponents as integers, and that this is the most informative computation left. That is right. It has not been done in this paper.

![Figure 9  Enumeration of 2×2×2](figures_added_for_the_numerical_experiment_paper_from_saved_data_engine_difference_enumeration_7_complex_runs_mantissa_bits_parts_by_plate_stopped_angles_v1_20261228/figures/figure_a2_enumeration_of_2x2x2_states_outcomes_and_period_of_the_shape_en.png)

**Figure 9**  Enumeration of 2×2×2. Breakdown of the destinations, and the period of the shape.

### 6.3 Two constructions of a background [Derived consequence] [Fact confirmed by exact computation]

There are 2 ways of placing an exact state of $N = 8$ from formulas and not by trial and error. Construction A has values in all cells. The 2 runs of construction B have values in 64 of the 512 cells.

**Construction A (product of levels)**. Three closed 2×2×2 states are chosen and multiplied as levels. Since $\mathrm{Tri}(F \otimes G) = \mathrm{Tri}(F) \otimes \mathrm{Tri}(G)$, if each level is closed, the whole is closed too. 5 sets (set_1–set_5) were made.

**Construction B (commuting plates)**. The plates are placed as powers of the shift matrix $C$. $C$ is 8×8: the permutation that shifts by one, with only the entry where it wraps around set to $i$ (the entries are 0, 1 and $i$; $C^8 = i$, $C^{32} = 1$). Plate $p$ is taken as the $m_p$-th power of $C$, with $m_p = c\,p^2 + b\,p \pmod{32}$. All plates commute. When the 3 conditions for closing under Tri (1: the phases $m_p$ of the 8 plates are all different; 2: the factor $S = \sum_p C^{2 m_p}$ that multiplies all plates has the form $i^a (1+i)^n C^s$; 3: $s \neq 0$, that is, $S$ contains a shift) are tabulated for the 1,024 choices of $(c, b)$, 16 choices satisfy all of them, and they are the odd multiples of one placement $(1, 3)$. For these 16 choices, one step takes the form of multiplying all plates by $S = i^a \times 2i \times C^4$, and the pattern shifts by half a turn. Of these, $(1, 3)$ was taken as an initial value. The other run, $(1, 15)$, is not among the 16 choices. Its third condition is 0, and one step only multiplies all plates by the number $S = 2$. It was chosen as a control in which the pattern does not move. This is the only construction in which the phase differs from plate to plate and a tilt is given.

### 6.4 The 7 runs [Fact confirmed by runs]

Engine bitexact_v1_1, normalization none, 576 bits, 1,000 steps; the states of all steps were saved.

| Initial value | Construction | Cells with a value | Kinds of shape | Period of the shape | Period of the phase of the whole | Rule of the exponent |
|---|---|---|---|---|---|---|
| set_1 (real control, array 1) | A | 512 | 2 | 2 | 1 | $n' = 3n + 12$ |
| set_2 | A | 512 | 1 | 1 | 1 | $n' = 3n + 0$ (a fixed point whose magnitude does not change either) |
| set_3 | A | 512 | 2 | 2 | 8 | $n' = 3n + 9$ |
| set_4 (cells of different magnitudes) | A | 512 | 1 | 1 | 2 | $n' = 3n - 6$ |
| set_5 | A | 512 → 64 (from step 1) | 1 from step 1 | 1 | 2 | $n' = 3n + 6$ |
| $(1, 3)$ | B | 64 | 2 | 2 | 4 | $n' = 3n + 2$. At odd steps the pattern shifts by 4 |
| $(1, 15)$ (control that does not move) | B | 64 | 1 | 1 | 1 | $n' = 3n + 2$ |

In all of the 7 runs × 1,001 steps = 7,007 state files, the mantissa is 1 bit. Rounding did not enter even once. There are only 1 or 2 kinds of shape, and what changed was only the one number that multiplies the whole.

![Figure 10  The 7 exact complex runs](figures_added_for_the_numerical_experiment_paper_from_saved_data_engine_difference_enumeration_7_complex_runs_mantissa_bits_parts_by_plate_stopped_angles_v1_20261228/figures/figure_a3_the_7_exact_complex_runs_shape_class_and_phase_of_the_whole_steps_0_to_24_en.png)

**Figure 10**  The 7 exact complex runs. Kinds of shape and the phase of the whole (steps 0–24).

**Summary**: a state that can be written with exponents alone continues exactly, forever. However, it does not move from the shape it was given. The relations between cells do not change from those placed in the initial value. It can be used as a background, but nothing can be read from a background alone.

---

## 7. Claim 6: with octonion cells, too, a motion that keeps rotating did not appear

### 7.1 Making the cells octonions

If the phase is only the one circle $S^1$, the steps of the phase are not enough at $N = 8$. If the value of a cell is itself an octonion, there are 7 imaginary directions. The three factors of formula (1) are multiplied as octonions, in the order of the formula. The size $N$ of the array no longer needs to be a multiple of 8.

The engine bitexact_v1_2 holds the value of a cell as 8 real numbers. The product table was verified in Section 2.3. The 7 lines are $(1,2,3)$, $(1,4,5)$, $(1,6,7)$, $(2,4,6)$, $(2,5,7)$, $(3,4,7)$, $(3,5,6)$. The numbering is the one in which $e_i e_j = \pm e_{i \oplus j}$ (for each of the 7 lines the XOR of the 3 numbers is 0). In the direct products of $N = 64$ and 512 the indices are split into digits, as $i = 8 i_1 + i_2$, so the XOR acts digit by digit. The orientation (sign) of the lines is that of the product table of the engine v1_2. The choice of signs of the product table has not been checked one by one against the table of [E9]. That the table is the octonion product (the 64 products, and the order of the three factors) was confirmed with the programs of this paper.

As controls, 1 real run and 6 complex runs were also run with v1_2 from the same initial values. All of them had the same values as the runs of v1_1 at all steps [Fact confirmed by runs].

### 7.2 Initial values tilted by 45 degrees each (4 runs) [Fact confirmed by runs]

Each time one moves to the next cell, $(1 + e_u)$ is multiplied. $u$ goes around the 7 imaginary units in order. Whichever of the directions $i$, $j$, $k$ one moves in, the angle between neighbors is exactly 45° (this was confirmed for the 448 pairs of inner neighbors, in each of the 3 directions). The components are 0 or ±1, and the magnitudes are 1, $\sqrt{2}$, 2, $2\sqrt{2}$. 4 patterns were made by changing the way $u$ goes around and the side of the multiplication. The path of this multiplication returns to the original direction in 56 steps in the basic case [Fact confirmed by exact computation].

Normalization none, 576 bits, 1,000 steps. In all 4 runs, values remained in all 512 cells during the 1,000 steps. There is neither divergence nor vanishing. The direction moves at every step. When the angle to the direction one step before ($x$ and $-x$ are taken as the same direction) is counted over all of steps 1–1,000 and all of the 512 cells, even the smallest is 0.32°, 0.35°, 0.087°, 0.87° in the order of the 4 runs. There is not one smaller than $10^{-3}$ degrees. However, the angle moved is not constant, and the pairs of step and cell with less than 1° number 883, 843, 3,712 and 64 out of 512,000 [Fact confirmed by runs].

When the direction of a cell is read by choosing the sign on the side close to the direction one step before (the octonions $x$ and $-x$ are not distinguished, since the sign of the whole can change at every step), in cell $(0,0,0)$ the mean of the angle moved in one step is 37–65° for the 4 runs, the spread is 16–20°, and the sum of the angles turned amounts to 104–180 turns in 1,000 steps. It differs from cell to cell, and among the 5 picked cells there are also cells whose direction hardly changes (means 4.5°, 5.7°). When the complex set_3 is read in the same way, it is exactly 45° at every step and 125 turns.

![Figure 11  Direction of the octonion cells](analysis_of_the_6_octonion_and_6_complex_runs_n8_direction_read_with_the_sign_chosen_to_follow_the_step_before_and_the_sum_of_the_angles_turned_5_picked_cells_9_graphs_v1_20261227/figures/octonion_deg45_pattern_1_left_strides_1_1_1_steps_0_to_40.png)

**Figure 11**  The 45-degree placement (pattern 1). Components of the direction and the sum of the angles turned for the 5 picked cells (steps 0–40). Figures 11 and 12 use the figures made in the analysis of December 27 as they are, and the text inside the figures is in English.

However, the growth of the sum of the angles turned does not mean that the cell keeps rotating in the same direction. The angle $C_n$ to the direction $n$ steps before was counted for all 512 cells over steps 300–1,000.

- In pattern 1, $C_2$ is smaller than half of $C_1$ in every plate. The direction has returned close to the direction 2 steps before. The motion is a swing with a period of 2 steps.
- The size of the swing is decided by the plate. Plate $j = 7$ is about 9°, plates $j = 0$ and 4 are 30–40°, and the others are 50–71°. For the 64 cells of the same plate, $C_1$ and $C_2$ have the same values to about 9 decimal places.
- The reference value for the angle between 2 unrelated directions is 72.6°.

![Figure 12  Angle to the direction n steps before](count_angle_to_the_direction_n_steps_before_rotation_or_back_and_forth_all_512_cells_octonion_45_degree_pattern_1_with_complex_set_3_as_a_check_v1_20261227/figures/lag_angle_by_j_octonion_deg45_pattern_1_left_strides_1_1_1.png)

**Figure 12**  The 45-degree placement (pattern 1). The angle to the direction $n$ steps before, by plate.

### 7.3 Initial values tilted with the magnitude kept at 1 (2 runs) [Fact confirmed by runs]

The multiplier was made an octonion whose components are fractions with powers of 2 and whose magnitude is exactly 1. Pattern 1 closes at 60° ($g^6 = 1$; there are 54 different values). Pattern 2 does not close ($\cos = 15/16$, about 20.36°; all 512 cells have different values; the numerators have up to 66 bits).

In both runs, values remained in all 512 cells during the 1,000 steps. The angle to the direction one step before is, over all steps and cells, 1.3° or more for the pattern that closes and 0.38° or more for the pattern that does not close, and the direction moves at every step. The mean of $C_n$ over all cells is 46–53° for every one of $n = 1$–8 (the 8 values are in the record of the execution; the table of the analysis record lists $n = 1$, 2, 3, 4, 8), which is neither a rotation nor a swing of 2 steps (the values per cell are 44–50° for the pattern that closes and 45–68° for the pattern that does not close). They do not line up by plate either. In each cell, the direction changes within a limited range.

### 7.4 Initial values in which the sum collapses to one term (2 runs) [Fact confirmed by exact computation]

A placement that does not lengthen the mantissa was looked for. Plate $j$ is placed in the direction of $e_j$.

$$T_{ijk} = (R_j)_{ik}\, e_j$$

$R_j$ are commuting real matrices with $R_j^2 = \pm 1$ (4 of them $+1$, 4 of them $-1$). $R_j$ is made from a 2×2 matrix $X$ with $X^2 = -1$: to each of the 3 binary digits of the indices $i$ and $k$, $X$ is assigned if that digit of $j$ is 1 and the identity if it is 0, and the three are multiplied together. $R_j^2 = (-1)^{(\text{number of ones of } j)}$, which is $+1$ for $j = 0, 3, 5, 6$ and $-1$ for $j = 1, 2, 4, 7$.

Then, from $(e_p e_j)\, e_p = \sigma(p, j)\, e_j$ ($\sigma = \pm 1$) and $R_p R_j R_p = R_p^2 R_j$, the sum of formula (1) becomes, plate by plate, $\bigl(\sum_p \sigma(p, j)\, R_p^2\bigr) R_j\, e_j = \pm 2\, R_j\, e_j$. More than one term is added, but the result of the sum can be written as one term. In this paper this is what "the sum collapses to one term" means. It does not mean that only one term is non-zero. Plate $j$ at step $t$ becomes

$$M_j(t) = (\pm 1)^t \cdot 2^{(3^t - 1)/2} \cdot R_j\, e_j$$

[Derived consequence]. The 2 runs set_1 (made from $X = [[0,-1],[1,0]]$; values in 64 cells) and set_2 (made from $X = [[1,1],[-2,-1]]$) were run for 1,000 steps, and all cells and all steps were compared with the formula in integers. The 64,064 and the 216,216 values all agreed exactly with the formula. The mantissa stays at 1 bit. The set_1 and set_2 of this section and of Sections 7.5 and 8 are octonion initial values; they are different from the complex set_1–set_5 of Section 6.4.

The phase does not move. Each plate stays in the direction of $e_j$, and only the sign and the magnitude change.

### 7.5 Runs with a seed (4 runs) [Fact confirmed by runs]

A seed of $2^{-8}$ was put into just 1 cell of plate 1 of the 2 initial values of Section 7.4. The seed is put either into the real part or in the direction of $e_1$, 2 ways, which gives 4 runs.

- **Cells with a value**. In the run of set_2 with the seed in the real part, the cells with a value increase as 216, 265, 434, 448, 448, 448, 512, and at step 6 all 512 cells have a value.
- **Pairs of components**. When the seed is put into the real part, the cells with a value come to have a pair of 2 components (the 64 cells with a value for set_1, the 512 cells for set_2; confirmed in the state at step 1,000). The pairs are $\{0, 1\}$ for plates 0 and 1, $\{2, 3\}$ for plates 2 and 3, $\{4, 5\}$ for plates 4 and 5, and $\{6, 7\}$ for plates 6 and 7. In the runs with the seed in the direction of $e_1$, the cells of plate $j$ stay with component $j$ alone.

![Figure 13  Components by plate](figures_added_for_the_numerical_experiment_paper_from_saved_data_engine_difference_enumeration_7_complex_runs_mantissa_bits_parts_by_plate_stopped_angles_v1_20261228/figures/figure_a6_parts_not_zero_by_plate_at_picked_steps_4_runs_with_a_seed_en.png)

**Figure 13**  The 4 runs with a seed. The components that are not zero, by plate.

- **Rotation**. The angle within the plane made by the pair of 2 components was counted with its sign for all cells ($x$ and $-x$ are taken as the same direction; the net turns $W$ and the sum of the angles turned $T$ are counted in turns). For set_1, the ratio $|W|/T$ is 0.14 at most. For set_2, there is 1 cell whose ratio exceeds 0.9 and 34 cells whose ratio exceeds 0.5. These are cells of plates 2–7 that moved only during the first ten-odd steps and then stopped, and $T$ is only 1–2 turns. A cell that turns in the same direction while it keeps moving was not found.
- **Angles that stop and angles that keep moving**. In the run of set_2 with the seed in the real part, the angles of the 384 cells of plates 2–7 stop from steps 184–231. The angles that stopped are of 12 kinds, which are 6 pairs 90° apart. The 128 cells of plates 0 and 1 have one common angle, and that angle keeps moving up to step 1,000. The way it moves is close to 3 times at every step (the degree of agreement with 3 times the angle is 0.798). The degree of agreement is $R_k = \bigl|\frac{1}{700}\sum_{t=300}^{999} e^{2i(\alpha(t+1) - k\,\alpha(t))}\bigr|$, where $\alpha(t)$ is the angle at step $t$ (the angle is taken modulo 180°, so it is doubled). It is 1 if $\alpha(t+1) - k\,\alpha(t)$ is the same at every step and close to 0 if it is scattered. However, the degree of agreement with 1 times (the same angle as the step before) is also 0.463. It does not move by the rule of 3 times alone. The net turns $W$ are negative for all 128 cells, with a mean of $-13.8$ turns for plate 0 and $-14.6$ turns for plate 1. The sum of the angles turned $T$ is about 172 turns, so the net amounts to about 8 %. These are the numbers in the reading in which $x$ and $-x$ are taken as the same direction (angles modulo 180°). When $x$ and $-x$ are counted as different directions (angles modulo 360°), the net turns become positive for all 128 cells, with a mean of $+1.7$ turns (0.7–3.9 turns) for plate 0 and a mean of $+2.0$ turns (0.2–4.1 turns) for plate 1. Both the sign and the size of the net turns change with the reading. The change per step from step 300 on has a mean of $-3.5°$ and a spread of 67.7°. This mean is of the same order as the fluctuation of a mean over about 700 steps (about 2.6°), and it cannot be called a rotation in one direction. However, it cannot be called 0 either.

![Figure 14  Angles that stopped](figures_added_for_the_numerical_experiment_paper_v2_figure_a7_labels_fixed_figure_a8_seed_confinement_and_figure_1_panel_of_the_claims_from_saved_tables_20261228/figures_v11/figure_a7_v2_angles_that_stopped_by_plate_as_a_table_first_step_of_the_stop_and_multiplier_of_the_angle_en.png)

**Figure 14**  The run with a seed (set_2, seed in the real part). The angles that stopped, the step of the stop, and the way the angle advances, by plate.

The angles that stopped and the angle that keeps moving are both values after the mantissa was used up (step 5 and later). Whether this is a property of the system or something decided by the rounding at 576 bits has not been separated, because no runs with a different precision were made.

**Summary**: octonion cells are hard to break. In the 6 runs with a tilt, values remain in all 512 cells for 1,000 steps. However, a motion that keeps rotating in the same direction did not appear, neither with the initial values given a tilt nor with the initial values with a seed. The initial values in which the sum collapses to one term are exact, but they do not move.

---

## 8. Claim 7: once the sum no longer collapses to one term, the length needed to write the state becomes about 3 times at every step

For the 4 runs with a seed, the number of bits of the mantissa was read for all steps and all cells [Fact confirmed by runs].

| Run | Step 0 | Step 1 | Step 2 | Step 3 | Step 4 | Step 5 |
|---|---|---|---|---|---|---|
| set_1, seed in the real part | 1 | 17 | 39 | 125 | 367 | 576 |
| set_1, seed of $e_1$ | 8 | 17 | 44 | 125 | 368 | 576 |
| set_2, seed in the real part | 1 | 17 | 32 | 101 | 287 | 576 |
| set_2, seed of $e_1$ | 9 | 17 | 39 | 107 | 309 | 576 |

The number of bits of the longest mantissa becomes almost 3 times at every step. In all 4 runs it reaches the 576 bits of the precision at step 5. The values at step 5 and later include rounding.

![Figure 15  Number of bits of the mantissa](figures_added_for_the_numerical_experiment_paper_from_saved_data_engine_difference_enumeration_7_complex_runs_mantissa_bits_parts_by_plate_stopped_angles_v1_20261228/figures_v4/figure_15_mantissa_bits_per_step_and_gap_between_the_largest_and_the_smallest_cell_full_range_axis_label_on_two_lines_en.png)

**Figure 15**  Left: number of bits of the mantissa (steps 0–12). Right: the gap in magnitude between the largest cell and the smallest cell. The vertical axis is the common logarithm of the number of bits.

In the right panel, only the run of set_1 with the seed in the real part can be read. The gap of this run is about $4.5 \times 10^{27}$ bits at step 100, and at step 1,000 it is a number of bits that has 299 digits. The small cells are in effect 0 compared with the large cells. The gaps of the other 3 runs are small, and in the figure they overlap at the bottom edge. The run of set_1 with the seed of $e_1$ has 10,815 bits at step 100 and 1,116,106 bits at step 1,000; the 2 runs of set_2 have 1,150 bits and 573 bits at both step 100 and step 1,000, without change.

The 2 runs without a seed (Section 7.4) stay at 1 bit during the 1,000 steps. The engine is the same, the precision is the same, the multiplication is the same. The only difference is whether the sum of the 512 terms collapses to one term. If the sum does not collapse, a number that cannot be written with one term appears. After that, it is the multiplication that increases the length. The product of 3 numbers of $b$ bits has about $3b$ bits.

Even if the precision is made $p$ bits, the number of steps that can be advanced without rounding grows only to about $\log_3 p$. It is 4 steps at 576 bits, and 1 more step when the precision is made 3 times. The number itself, 4 steps at 576 bits, is a number decided by the choice of the precision, and it is not a property of the system. The property of the system is rather that the length becomes about 3 times at every step.

The integer computation of Section 9 was advanced up to 11 steps without rounding. The same thing is seen there too. In the product table of $N = 8$ with a seed, the number of bits of the longest value is 14, 43, 130, 393, 1,180, 3,542, 10,628, 31,886, 95,660, 286,981, 860,945, 2,582,837, almost 3 times at every step. It is 2.58 million bits at 11 steps.

**Summary**: a state in which the sum no longer collapses to one term cannot go on being written with numbers of a fixed length. If it is followed without rounding, the length becomes about 3 times at every step. If it is followed with a fixed precision, rounding enters in about $\log_3$(precision) steps. Normalization does not solve this problem. This is because what normalization corrects is the exponent, and the length of the mantissa does not change.

---

## 9. Claim 8: seed confinement

### 9.1 Background

On December 8, in runs with the octonion product table as the initial value and 1 seed put in (old engine, $N = 8$ and 64), it was found that the cells with a value stop at $2N^2$ and do not increase beyond that. It is explained by the XOR value of the indices, $d = i \oplus j \oplus k$. This result was only in the records of the repository and had not been put into a published paper. In this paper it was confirmed again by exact integer computation. The engine is not used.

### 9.2 Why the seed is confined [Derived consequence]

The octonion product table (a real array $T_{ijk}$; $T_{ijk} = \pm 1$ when $e_i e_j = \pm e_k$) and its direct products have values only in the cells with $k = i \oplus j$. That is, $d = 0$ in all cells.

In one term $T_{ipq}\, T_{qjr}\, T_{rpk}$ of formula (1), let the $d$ of the three factors be $d_1 = i \oplus p \oplus q$, $d_2 = q \oplus j \oplus r$, $d_3 = r \oplus p \oplus k$; then

$$d_1 \oplus d_2 \oplus d_3 = i \oplus j \oplus k$$

holds. $p$, $q$, $r$ each appear 2 times and cancel. The $d$ of the output cell is the XOR of the $d$ of the three factors. If the $d$ of the cell of the seed is $d_s$, then however many steps are taken, only the cells with $d \in \{0, d_s\}$ can have a value. For the seed $(0, 1, 0)$, $d_s = 1$.

### 9.3 Exact computation [Fact confirmed by exact computation]

The initial value is $10000 \times$ (product table) $+$ (1 in cell $(0,1,0)$). The magnitude of the seed is 1/10000 of the product table. For $N = 8$ (the octonion product table), $N = 64$ (the direct product of 2 of them) and $N = 512$ (the direct product of 3), formula (1) was computed with Python integers in the order of the formula. The items checked are 89, and they were fixed in a document before the computation.

| Check | Result |
|---|---|
| The initial product table has ±1 in only the 1 cell $k = i \oplus j$ for each $(i, j)$ | Holds for $N = 8$ (64 cells), 64 (4,096) and 512 (262,144) |
| Values of the cells with $d \geq 2$ | 0 at all steps (steps 0–11 for $N = 8$, steps 0–8 for $N = 64$, steps 0–1 for $N = 512$) |
| Cells with $d = 1$ at step 1 | The $3N - 2$ cells of $\{(0, j, j \oplus 1)\} \cup \{(i, 1, i)\} \cup \{(i, i \oplus 1, 0)\}$. Holds with 22, 190 and 1,534 cells |
| $N = 8$, steps 2–11 | 64 cells with $d = 0$, 40 cells with $d = 1$. The cells with $d = 1$ agree with the rule "$I = 0$ or $J = 0$ or $I = J$" ($I$, $J$ are the quotients of the indices divided by 2). 24 cells are reached by terms but have a sum of 0 |
| $N = 64$, steps 3–8 | 4,096 cells with $d = 0$, 2,896 cells with $d = 1$. The cells with $d = 1$ agree with the rule for $N = 64$ that was fixed before the computation. Writing the indices as $i = 8 i_1 + i_2$, $I_2 = \lfloor i_2/2 \rfloor$, they are all the cells with "$I_2 = 0$ or $J_2 = 0$ or $I_2 = J_2$", and, among the rest, the cells with "$i_1 = 0$ and $j_1 \neq 0$, or $i_1 = j_1 \neq 0$". Applying the rule of $N = 8$ to the inner indices alone does not give this number. 1,200 cells are reached by terms but have a sum of 0 |
| $N = 64$, step 2 | 2,560 cells with $d = 1$, which is 336 fewer than the rule above (1,536 cells are reached by terms but have a sum of 0). The number of the rule is reached at step 3 |

Of the 89 items, 87 are the same as expected and 2 are different. The 2 that differ are both at step 2 of $N = 64$, where the assumption "the number of the rule is reached from step 2" failed. For $N = 64$ it is from step 3. The record of December 8 stated that the true cells at step 2 are 2,560 and that the 336 cells decided by the outer indices are added somewhere in steps 3–10 (the states of steps 3–9 had not been saved). The record was correct, and the present computation showed that they are added at step 3. What failed is the expectation that was placed in the definition document of this paper before the computation.

![Figure 16  Seed confinement](figures_added_for_the_numerical_experiment_paper_v2_figure_a7_labels_fixed_figure_a8_seed_confinement_and_figure_1_panel_of_the_claims_from_saved_tables_20261228/figures_v11/figure_a8_seed_confinement_cells_with_d_1_n8_step_2_n64_step_3_and_number_of_cells_at_every_step_en.png)

**Figure 16**  Seed confinement. Positions of the cells with $d = 1$ (step 2 of $N = 8$, step 3 of $N = 64$) and the number of cells at each step.

The "$2N^2$ cells with a value" counted by the old engine (128 cells, 8,192 cells) are all the cells with $d \in \{0, 1\}$. Of these, 24 cells for $N = 8$ and 1,200 cells for $N = 64$ are exactly 0, and in the engine the remainders of rounding were counted as values.

### 9.4 Reading [Author's reading]

**A property of what**. That the $d$ of the output cell is the XOR of the $d$ of the three factors is an equality that comes from the way the indices of the triangle-loop product are connected, and it holds for any initial value. Confinement occurs because the product table of the initial value has $d = 0$ in all cells. With an initial value that has values from the start in cells of various values of $d$, confinement does not occur.

**Reading as a selection rule**. In the record of December 8, this result was read positively. $d$ is a quantity kept by the triangle-loop product, and the $d$ of the seed becomes a selection rule that decides the range the components reach. The internal seed generates, as a set of cells of a fixed range, the states that had been given from outside. With 1 seed, the cells that can have a value spread from $N^2$ to $2N^2$ and stop there (of these, the cells that are not exactly 0 are 104 and 6,992). The exact computation of this paper has confirmed the fact on which this reading stands.

**Reading as a viewing angle**. The same result also shows that the way of connection is coarse. In the triangle-loop product, the weight that connects two cells is the value of the third cell, which is a continuous number. However, which triples are connected is decided only by whether they share indices. If they are not connected, the coupling is exactly 0, and it stays 0 however many steps are taken. Among the connected cells too, there are some that remain exactly 0 because the terms cancel. Since the way of connection is only present or absent, it is too coarse to be read as a viewing angle that is continuous down to the way of connection.

What has not been checked: step 12 and later of $N = 8$, step 9 and later of $N = 64$, step 2 and later of $N = 512$. The exact computation with a seed rounded in binary. The conjecture that putting a second seed into a cell with $d = 2$ gives $4N^2$ cells.

---

## 10. The author's reading: a state that can be written with a fixed length repeats, becomes 0, or only has its ratio open, and for a state that changes in any other way the length becomes 3 times at every step

This section is [Author's reading]. It is a hypothesis; it needs verification.

In short it is called "exactness and development do not go together". The exactness meant here is not the number of digits of the computer. It is that the state can go on being written with numbers of a fixed length.

**States in which the sum collapses to one term**. If the sum of the triangle-loop product collapses to one term in all cells at every Tri, the state can be written with exponents alone. The exponent becomes 3 times per step, the length does not increase, and the state can be written in the same form forever. The 7 runs of Claim 5 and the 2 runs of Claim 6 in which the sum collapses to one term are of this kind. However, in this case the relations between cells do not change from those placed in the initial value. The shape of the states that could be followed either repeats with period 1 or 2 or all cells become 0 (the rest were not followed beyond the point where the ratio of magnitudes exceeded $2^{30}$ at steps 3–4), and in the states that repeat, the phase either does not move or only the whole turns all at once. This is what was seen in the enumeration of 2×2×2 (the period of the shape of the states that remained writable with exponents alone for 40 steps is only 1 or 2) and in the 9 runs of $N = 8$. Whether it holds for all states of $N = 8$ and larger has not been checked. It is a conjecture.

**States in which the sum does not collapse**. To make a new relation, it is necessary that the sum does not collapse to one term. When 1 seed is put in, the sum no longer collapses, pairs of components are formed (Claim 6), and the cells with a value increase (Claim 6, Claim 8). At this point a number that cannot be written with one term appears. After that, the multiplication of the 3 factors makes the length needed to write the state about 3 times at every step (Claim 7). In the integer computation followed without rounding, it became 2.58 million bits in 11 steps. If it is followed with a fixed precision, rounding enters in about $\log_3$(precision) steps. At 576 bits it is 4 steps. That a new relation is formed and that the length needed to write it goes on increasing are two sides of one and the same event.

**The relations that are made are limited**. The relations that the sum makes are not free either. The components of the seed do not leave the subgroup made by the XOR of the indices. Even where they arrive, there are cells that remain exactly 0 by cancellation (Claim 8). With octonion cells too, what is formed by putting in a seed is 4 pairs of 2 components, and the 7 directions do not mix freely (Claim 6).

**It cannot be solved by normalization**. Normalization only adjusts the exponent and does not change the length of the mantissa. In the results of the old engine, normalization also stopped the motion (Claim 2). Since one step is cubic, the ratio of magnitudes between parts is cubed at every step, and only 1 remained (Claim 4). These 2 are observations not yet taken again, and they are not counted as grounds of the reading.

**Can it be read as a viewing angle**. The author has read distance as the viewing angle of a triangle and has thought that it becomes the coupling coefficient [R1][R2]. In the triangle-loop product, the weight that connects two cells is a continuous number, but which triples are connected is decided only by whether they share indices or not. It was expected that with octonion cells the terms would have directions and the angle to the destination would work as a continuous coupling coefficient. In the runs of this paper, it could not be read so. The phase moved, but it either swung near a direction decided for each plate or stopped. However, the initial values tried with octonion cells are 12, and the reading is only of direction and angle. A quantity that reads the coupling coefficient directly has not yet been defined.

**Distance and time cannot be read in 1 step**. What the author took from the results of this paper is that, as long as the triangle-loop product is used, a relation is not formed in 1 step and cannot be read unless the system is run until it becomes self-consistent. And for a state in which relations have begun to form, the more it is run, the more the length needed to write it increases, 3 times each step. Before the relation one wants to read settles, the state can no longer be written with a fixed length. This is the author's reading of the reason why $x, y, z, t$ could not be derived in this paper.

**Relation to the conditions of November 20**. In Section 17 of the paper [YM], written before the triangle-loop product was begun, the author tabulated the conditions that an update without a background should satisfy. Its first row is "Built only from products of states. No sum followed by normalization". The same section writes, "The concrete form of an update that uses neither sum nor normalization and satisfies the two axioms has not yet been written". The triangle-loop product is a form in which products are joined by a sum. The results of this paper showed that the length needed to write the state begins to increase at the place where that sum enters. The reading of this paper is not so much the discovery of a new restriction as a return, from the side of numerical experiments, to the conditions that the author had placed in [YM].

This is a reading about the "form of the operation" of the triangle-loop product. It is not a reading about the core of the series, that the action comes out of the state itself.

---

## 11. What is not known and open tasks

### 11.1 What is not known

1. **How to read $x, y, z, t$**. Which quantity of the state corresponds to distance or to the direction of development has not been decided. The tasks left by [Har] (what moves when a seed is put in, whether the central phase moves, from which quantity $t$ is read) remain in this paper too.
2. **How much of the motion after the mantissa is used up is a property of the system**. The values from step 5 on contain rounding. Except for the runs that agreed exactly with the formula (Section 6.4, Section 7.4), this has not been separated.
3. **Whether the 12 kinds of angles that stopped** (Section 7.5) depend on the precision. Where the values of the angles come from.
4. **Whether, with octonion cells, the coupling coefficient works as a continuous viewing angle**.
5. **Whether the exact complex backgrounds** (Section 6) remain when a disturbance is put in. All 7 runs are without disturbance.
6. **Whether, for $N = 8$ and above too, the shapes of the states in which the sum goes on collapsing to one term are limited to repeating, becoming all 0, or the ratio of magnitudes opening**. The enumeration is for 2×2×2 only (Section 6.2). On this point, the first half of the author's reading is a conjecture.
7. **What comes after the states of 2×2×2 whose ratio of magnitudes exceeded $2^{30}$ (8,576 and 1,692 states)**. They were no longer followed at steps 3–4. Whether the ratio goes on opening, and how the relations of the phases move, have not been looked at.

### 11.2 Open tasks

1. **Taking again the results of the old engine**. Claims 2–4 rely on the engine v0_7. v0_7 has the two errors of Section 2.1 and Section 2.2. In the runs with a disturbance, the disturbance is far larger than the rounding, so the conclusions are expected not to change, but they have not been taken again. The number of steps of the long run without a seed (the 325 steps of Section 5.4) can change with the way the rounding enters.
2. **Sizes**. The grains are results at $N = 12$, the eigenvalues of the quaternion product table at $N = 4$, and the rotating levels at $N = 4$–64. They have not been aligned to $N = 8$, 64 and 512.
3. **Computations not taken again with the formal engine**. The 20,000 steps of one grain, three grains, and the 405 runs of two to three grains (the search of December 22).
4. **Large systems with the rebuilt engine**. The runs with the rebuilt engine are only $N = 8$ and 2×2×2.
5. **Number of steps**. Claim 4 goes up to 240 steps (30 steps for $N = 64$).
6. **Beyond the seed confinement**. A larger number of steps, and the case of two seeds.
7. **The experiment of increasing the number of grains** (1–6 grains). A plan was made, only the estimate of the computation time was done, and it was put on hold.

---

## 12. Limits and conditions for refutation

### 12.1 Limits

- The runs of this paper are within the range of initial values chosen by the author. There are 12 initial values with octonion cells and 7 exact complex initial values.
- The readouts are shape, phase, direction, angle and number of bits. No quantity that reads distance or the coupling coefficient directly has been defined.
- The checks of the rebuilt engine were done at $N = 8$ and 2×2×2. No check was done at $N = 64$ or 512.
- The octonion product table has not been checked against the sign convention of [E9]. That it is the octonion product has been confirmed.
- The list of Section 2.5 is a check of the programs that the papers named. It is not a retaking of the numbers of each paper.
- The explanation "only one remains" in Section 5.2 and "the disturbance is larger than the rounding, so the conclusions do not change" in Section 2.4 are inferences that have not been checked.

### 12.2 Conditions for refutation

The author's reading, "a state that can go on being written with a fixed length only repeats its shape, becomes all 0, or has its ratio of magnitudes open, and a state that changes in any other way needs a length to write it that becomes about 3 times larger at every step", collapses if either of the following is shown.

1. A state is found in which the sum goes on collapsing to one term at every Tri, and yet the shape goes on changing in a way that is neither a repetition of period 1 or 2, nor becoming all 0, nor only the ratio of magnitudes opening to one side. In the enumeration of Section 6.2, the states of 2×2×2 that could be written with exponents alone up to step 4 either remain for 40 steps and have period 1 or 2, or have all cells become 0, or have the ratio exceed $2^{30}$ at steps 3–4. The states whose ratio exceeded $2^{30}$ have not been followed further, so it cannot yet be said that none of them meets this condition. For $N = 8$ and above, no count has been made. Note that if the length is fixed and the differences of the exponents between cells are bounded, there are only finitely many shapes, so the shape must repeat at some point. If they are not bounded, the ratio opens without limit. Of the first half of the reading, "repeats, or the ratio opens" nearly follows from this counting. The content lies in the fact that the period was only 1 or 2, and this has been seen only in the 2 ranges of 2×2×2 (pointed out by the review by XSci; Appendix E).
2. A state is found in which the sum does not collapse to one term, and yet the length needed to write the state does not grow, and moreover the shape goes on changing. No count has been made for other forms of numbers (other algebraic integers; those that can be written with a finite number of basis elements and are closed under product and sum). The length meant here is the length when a real, complex or octonion value is written as (mantissa) × 2^(exponent). If the values of the cells are taken in a finite ring ($\mathbb{Z}/p$ and the like), the length is fixed by construction and does not grow, the sum does not collapse to one term, and long periods are possible. This condition is therefore limited to the way of writing numbers treated in this paper. Tri over a finite ring has not been computed in this paper (pointed out by the review by XSci; Appendix E).

There is also a case in which the reading itself does not collapse but its consequence, "before the relation one wants to read settles, the state can no longer be written with a fixed length", collapses. If it is shown that, even for a state whose length goes on growing, the quantities that can be read from a run cut at a fixed precision (the angles that stopped and the angles that go on moving, Section 7.5) are the same when the precision is changed, then the growth of the length does not hinder the readout. This paper has made no run with a changed precision, so this remains open (item 3 of Section 11.1).

Each individual claim collapses if the programs are run again by the steps of Appendix B and values different from the saved tables come out.

---

## 13. The cited references and their relation to this paper

### 13.1 The author's own papers from which definitions and tools are taken over

This paper does not use the following papers as grounds. It takes over definitions and terms, and uses only what has been checked again within the range of this paper.

| Key | Where cited | Content used by this paper |
|---|---|---|
| [Har] | Section 8 | The tasks left by the previous paper. The starting point of this paper |
| [B] | Section 1.2, Section 1.3, Section 3.2 | The stable 2×2×2 array of period 2 (array 1), the formula of the direct product |
| [S] | Section 1.1 Eq. (1), Section 8.2 | The definition of Tri, the product of levels |
| [Err] | Abstract, Section 2 | The lineage of the engine (the origin of the engine that stopped the normalization at every step and made the exponent unlimited) |
| [Can] | Section 2.3 Proposition 1 | That the tetrahedron-type term becomes the generating function of Tri. The only paper published since the previous one |

### 13.2 The author's own papers cited as motivation and background

| Key | Where cited | What the original says | What it does not say (what this paper adds) |
|---|---|---|---|
| [R1] | Section 8 | Takes the ratio $\rho = L_3/L_1$ of the three sides of a triangle as an indicator of the viewing angle and measures it without placing coordinates | The words "coupling coefficient" |
| [R2] | Section 2.2 | Calls $\rho$ an internal effective coupling constant and reports that it takes 7 discrete values | The reading of this paper that the coupling is too coarse in the real Tri |
| [H11] | Section 2.3, Section 4.4 | The viewing angle of the triangle made by oneself and two other points is dimensionless and can also be written with quaternions | The coupling coefficient, Tri |
| [H10] | Abstract | Derives states and relations exactly on a finite cyclic group, not by numerical approximation | Initial values with powers of 2 only, the triangle-loop product |
| [H15] | Section 1, Section 2 | Anonymity, self-consistency | – |
| [YM] | Section 17 (the first row of the table of conditions and the paragraph before it) | An update that places no background is made only from products of states with each other. No sum is taken and normalized. The concrete form of such an update has not yet been written | The triangle-loop product, that the length grows when a sum enters |

[R1] and [R2] are among the 33 papers audited by [Err]. They are cited only as the origin of the ideas; no numbers are cited from them.

### 13.3 The author's own papers placed in the list of errors in the order of the product

The 18 papers of Section 2.5. In the References they are placed as a separate group.

### 13.4 External literature

| Key | Where cited (range read) | Relation to this paper and difference |
|---|---|---|
| [E9] | The product table and the Fano plane | The octonion product. No check against the sign convention of the engine of this paper has been done |
| [S11b], [S13a] | Cited through [Can] (not read again for this paper) | The canonical tensor model, whose dynamical variable is a rank-three tensor. The relation with Tri is written in [Can]. This paper adds no new relation |
| [Gur11], [KT17] | The same | Colored tensor models and the tetrahedral interaction. Proposition 1 of [Can] says that the tetrahedral term is a generating function of Tri |

This paper has not been able to place its numerical experiments within the research on tensor models. v1.0 did not list these original papers in the references (pointed out by the review by XSci; Appendix E).

---

## References

### The author's own papers (definitions and background)

- [Har] N. Kihara, "Localized Harmonic Structure and Base Wave in the Seedless State of the Triangle-Loop Product of a 3D Cubic Array: Reading an Equally Spaced Lattice as Phase Differences Without Placing a Background Space; the Long-Period Beat in the Direction of Development Needs a Seed", v1.2 (2026-12-21). DOI 10.5281/zenodo.25467179 (Concept DOI 10.5281/zenodo.25454507)
- [B] N. Kihara, "An Initial Value Usable as a Base Point in the Triangle-Loop Product of a 3D Cubic Array: A State with a 2×2×2 Sign Array Laid at the Same Position in Every Block Does Not Collapse Without a Seed", v1.3 (2026-12-21). DOI 10.5281/zenodo.25467177 (Concept DOI 10.5281/zenodo.25323242)
- [S] N. Kihara, "Numerical Experiment of Adding a Seed to Every State at Every Step in the Triangle-Loop Product of a 3D Cubic Array: In the 8×8×8 System the Degeneration to 8 Cells Stops and the Remaining State Enters a 2×2×2 Space", v1.3 (2026-12-21). DOI 10.5281/zenodo.25467178 (Concept DOI 10.5281/zenodo.25260553)
- [Hex] N. Kihara, "Symmetry Required by Attraction: Saddle-Type Singularities of the Triangle-Loop Tensor Map and the Necessary Junction of Lie Theory, the Golden Field and the Octonions", v1.5 (2026-12-21). DOI 10.5281/zenodo.25466554 (Concept DOI 10.5281/zenodo.24734461). Hexagon 2612.00191
- [Can] N. Kihara, "Iteration of the Triangle-Loop Product Tri and Tensor Models: Tri in the Denominator of the Wavefunction of the Canonical Tensor Model, the Crystal U* and the 2005 Ansatz", v1.3 (2026-12-22). DOI 10.5281/zenodo.25508874 (Concept DOI 10.5281/zenodo.25495029)
- [Err] N. Kihara, "Re-Verification of the 3D Cubic Triangle-Loop Product Without Per-Step Norm Normalization Using an Unlimited-Exponent Multiprecision Engine, and Erratum Audit of 33 Prior Papers", v1.0 (2026-12-06). DOI 10.5281/zenodo.24886184
- [R1] N. Kihara, "Spontaneous Selection of Quaternionic and Octonionic Crystals, Cascade Melting, and Bimodal View-Angle Splitting under the Triangle-Loop Product on Cubic Arrays (Rapid Communication)", v1.0 (2026-11-28). DOI 10.5281/zenodo.24614041
- [R2] N. Kihara, "Supercooled Time-Crystal Background, Probe Selection, and Four-Stage Doubling Entanglement Phase Transitions in the 3D Triangle-Loop Product (Second Rapid Communication)" (2026-11-28). DOI 10.5281/zenodo.24618400
- [YM] N. Kihara, "Reading Out Yang–Mills and Dirac from the Product of Octonions ― A Thought Experiment in the Reverse Direction: The Hypothesis That Action, Distance, and Coupling Are One Number ―", v1.0 (2026-11-20). DOI 10.5281/zenodo.24387754
- [H10] N. Kihara, "A Finite Complete-Relation Closed System with Time Evolution as Vertices: Exact Minimal Closure at $N=1, K=4$ under $U^K=I$ and Complete-Network Analysis of Even and Odd Harmonics", v1.2 (2026-09-15). DOI 10.5281/zenodo.22763330
- [H11] N. Kihara, "A Map from a Set of Complex Numbers to Spacetime (1+3): Readout by Quaternions and Partial Projection", v1.1 (2026-10-18). DOI 10.5281/zenodo.23452319
- [H15] N. Kihara, "The Axiom System of the Kihara Theory" and "The Point Reached by the Kihara Theory" (2026-11-27, no DOI). In `関連研究/Chandrasekaran_Venkatesa/木原理論との比較/` of the repository

### The author's own papers (list of errors in the order of the product; Section 2.5)

[Err], [S], [B], [Har], [Hex] and [R1] (rapid report 1) are listed above. The remaining 12 papers are as follows.

- [Full] N. Kihara, "Spontaneous Emergence of Quantum, Gauge, Geometric, and Fermionic Structures from the 3D Triangle-Loop Product: A Unified Analysis of a Background-Free Real 3-Tensor Iteration" (the full paper, 2026-11-28). DOI 10.5281/zenodo.24622201 (Concept DOI 10.5281/zenodo.24622200)

- [P1] N. Kihara, "Observation Experiment of Adding One State from Outside to a Stable Background of the 3D Cubic Triangle-Loop Product (N = 64)", v1.0 (2026-12-07). DOI 10.5281/zenodo.24932091
- Rapid reports A–G. DOI 10.5281/zenodo.24672928 (A), 24672930 (B), 24675250 (C), 24688106 (D), 24704978 (E), 24704980 (F), 24714533 (G, v1.1)
- Rapid reports H–J. DOI 10.5281/zenodo.24749427 (H), 24753058 (I), 24766802 (J)

The titles are in the index of papers `PAPERS_en.md` of the repository.

### External literature

- [E9] J. C. Baez, "The Octonions", Bull. Amer. Math. Soc. 39(2), 145–205 (2002). DOI 10.1090/S0273-0979-01-00934-X
- [S11b] N. Sasakura, "Canonical tensor models with local time", Int. J. Mod. Phys. A 27, 1250020 (2012). DOI 10.1142/S0217751X12500200, arXiv:1111.2790
- [S13a] N. Sasakura, "A canonical rank-three tensor model with a scaling constraint", Int. J. Mod. Phys. A 28, 1350030 (2013). DOI 10.1142/S0217751X13500309, arXiv:1302.1656
- [Gur11] R. Gurau, "Colored group field theory", Commun. Math. Phys. 304, 69 (2011). DOI 10.1007/s00220-011-1226-9, arXiv:0907.2582
- [KT17] I. R. Klebanov, G. Tarnopolsky, "Uncolored random tensors, melon diagrams, and the SYK models", Phys. Rev. D 95, 046004 (2017). DOI 10.1103/PhysRevD.95.046004, arXiv:1611.08915

---

## Appendix A  List of all computations

These are all the computations done after the previous paper (December 22–28). "Use" shows whether a computation was used for a claim of this paper. The folder names are locations relative to the folder of this paper in the repository. `V7` stands for `unified_engine_v2/bigexp_v0_7_normalization_by_parameter`, and `V10` for `unified_engine_v2/bitexact_v1_0_complex_cells`.

### A.1 Runs (old engine v0_7, December 22–25)

| Date | Computation (folder in `V7/runs/`) | Initial value | Conditions | Use |
|---|---|---|---|---|
| 12/22 | `five_ways_20261222` | Base-point state, packed. Without a seed and with a seed. $N = 8$, 64 | 5 ways of normalization. 40,000 steps (5,000 steps for $N = 64$ with a seed) | Claim 2 |
| 12/22 | `past_37_runs_triangle_20261222` | The same initial values as 37 past runs | Per triangle. The same length as the originals | Claim 2 |
| 12/22 | `one_pair_6_runs_20261222` | One grain, $N = 12$. No disturbance, and $2^{-14}$ and $2^{-10}$ outside | None and per triangle. 4,096 bits, 2,000 steps. 6 runs | Claim 2 |
| 12/22 | `one_pair_none_6000_steps_20261222` | One grain, $N = 12$. Disturbance $2^{-14}$ and $2^{-10}$ outside | No normalization. 12,288 bits, 6,000 steps | Claim 3 |
| 12/23 | `one_pair_3_controls_6000_steps_20261223` | 3 controls of one grain | Same as above | Support for Claim 3 |
| 12/23 | `sparse_n8_2x2x2_every_step_20261223` | 2×2×2 with a seed put in, $N = 8$ | Every step saved | Background (the rule of the shift with a seed) |
| 12/24 | `one_pair_inside_and_outside_6000_steps_20261224`, `…_2p12_2p11_…` | One grain, disturbance inside and outside. $2^{-14}$, $2^{-12}$, $2^{-11}$, $2^{-10}$ | No normalization, 6,000 steps | Claim 3 |
| 12/24 | `one_pair_four_strengths_every_step_20261224` | Same as above, 4 strengths | Every step saved | Claim 3 (comparison with the second-order formula) |
| 12/24 | `two_pairs_perpendicular_axes_6000_steps_20261224`, `…_every_step_…` | Two grains with different axes | No normalization, 6,000 steps | Section 4.3. Not counted as a claim |
| 12/25 | `packed_rotating_levels_20261225` | 1–4 rotating levels, $N = 4$–64. Angles 23/124, 3/16, $\cos = 3/5$. No disturbance, c14, one place | No normalization. 1,024 bits, 240 steps (512 bits, 30 steps for $N = 64$). 61 runs | Claim 4 |
| 12/25 | `quaternion_level_20261225` | Rotations in 3 directions on the quaternion level. $N = 4$–32 (with a disturbance: $N = 8$, 16, 32) | Same as above. 24 runs | Claim 4 |
| 12/25 | `left_frame_right_phase_20261225` | The frame of the product table on the left, a phase for each plate on the right | Same as above. Includes the computation of the integer eigenvalues | Claim 4 |
| 12/25 | `cross_n8_same_conditions_as_n64_20261225` | Initial value that settles into a cross shape, $N = 8$. Without a seed and with a seed $2^{-14}$ | No normalization, 512 bits, 1,000 steps | Section 5.4 |
| 12/25 | `cross_n64_long_run_20261225` | The same, $N = 64$ | Same as above | Section 5.4 |
| 12/25 | `cross_n8_triangle_normalization_20261225` | The same, $N = 8$ | Per triangle. Continued up to 40,000 steps | Section 5.4, Claim 2 |
| 12/25 | `pairs_1_to_6_20261225` | 1–6 grains | Only the estimate of the computation time | On hold. Not run |

### A.2 Runs (rebuilt engine, December 26–27)

The basic setting is $N = 8$, no normalization, 576 bits, 1,000 steps, every step saved, without a seed. The exceptions are checks 1 and 2 (5 ways of normalization), check 3 (it includes 2×2×2, and sets of 600 steps and of 12,000 steps), the verification of the product table (2×2×2, 1 step), and the last row (with a seed).

| Date | Computation (folder) | Initial value | Engine | Use |
|---|---|---|---|---|
| 12/26 | `V10/runs/check_1_n8_same_30_runs_as_v0_8_20261226` | The same 30 runs as the old engine v0_8 | v1_0 | Claim 1 |
| 12/26 | `V10/runs/check_2_answer_check_20261226`, `check_3_n8_and_2x2x2_20261226` | Same as above, and 2×2×2 | v1_0 | Claim 1 |
| 12/26 | `run_n8_complex_initial_value_sets_5_sets_…_20261226` | Exact complex numbers, 5 sets of construction A | v1_1 | Claim 5 |
| 12/26 | `run_n8_chirp_phase_plates_2_files_…_20261226` | $(1,3)$ and $(1,15)$ of construction B | v1_1 | Claim 5 |
| 12/27 | `check_octonion_product_table_of_bitexact_v1_2_n2_one_step_4_initial_values_…_20261227` | 2×2×2, 1 step, 4 initial values | v1_2 | Claim 1 |
| 12/27 | `run_n8_control_1_real_…_20261227` | The real set_1 | v1_2 | Control (the same values as v1_1) |
| 12/27 | `run_n8_control_2_complex_…_6_files_…_20261227` | 6 complex runs | v1_2 | Control (the same values as v1_1) |
| 12/27 | `run_n8_octonion_45_degree_steps_4_patterns_…_20261227` | Octonions, 45 degrees at a time, 4 patterns | v1_2 | Claim 6 |
| 12/27 | `run_n8_octonion_unit_size_steps_2_patterns_…_20261227` | Octonions, magnitude 1, 2 patterns | v1_2 | Claim 6 |
| 12/27 | `run_n8_octonion_plate_j_along_e_j_commuting_real_tables_2_sets_…_20261227` | Octonions, plate $j$ along $e_j$, 2 sets | v1_2 | Claims 6 and 7 |
| 12/27 | `run_n8_octonion_plate_j_along_e_j_with_a_seed_…_4_files_…_20261227` | Same as above with a seed $2^{-8}$ in one cell (once, in the initial value) | v1_2 | Claims 6 and 7 |

### A.3 Exact computations, enumerations and generation of initial values

| Date | Computation (folder) | Content | Use |
|---|---|---|---|
| 12/23–24 | `V7/runs/check_exact_rule_2x2x2_20261223`, `check_exact_rule_pairs_20261223`, `exact_one_pair_20261224`, `analysis_*` | The rule of the shift with a seed, the one-step formula of the grain, the 720 directions of first order, the second-order and third-order formulas | Support for Claim 3 |
| 12/25 | `V7/runs/left_frame_right_phase_20261225/exact_spectrum` | Eigenvalues of the quaternion product table (integers) | Claim 4 |
| 12/25 | `V7/runs/neutral_directions_on_the_n8_packed_background_20261225` | The directions that remain on the packed background (integers) | Section 5.5 |
| 12/26 | `exact_cells_8_phases_times_power_of_2_enumeration_of_2x2x2_states_closed_under_tri_20261226` | Enumeration of 2×2×2 | Claim 5 |
| 12/26 | `complex_initial_value_sets_n8_exact_cells_5_sets_initial_values_only_20261226`, `review_of_complex_initial_value_sets_…` | Initial values of construction A and their review | Claim 5 |
| 12/26 | `chirp_phase_plates_n8_twisted_shift_c8_equals_i_…_20261226`, `review_of_chirp_phase_plates_…` | The table of construction B (1,024 cases), the initial values, the review | Claim 5 |
| 12/27 | `count_path_of_45_degree_steps_…_20261227` | Enumeration of the path of 45 degrees (returns in 56 steps) | Section 7.2 |
| 12/27 | `octonion_initial_value_sets_n8_…_20261227` (4 folders) | 4 kinds of octonion initial values | Claim 6 |
| 12/27 | `review_of_the_2_octonion_runs_…_compared_exactly_with_the_value_of_the_formula_v1_20261227` | Comparing all cells at all steps with the formula | Claim 6 |
| 12/27 | `../audit_of_the_38_tri_papers_…_v1_20261227` | Check of the order of the product in the 38 papers | Claim 1 |
| 12/27 | `../inventory_of_the_early_python_tri_papers_…_v1_20261227` | List of the early Python papers (preparation for a reproduction test) | Not used. The reproduction test was not carried out |
| 12/28 | `exact_integer_check_of_the_seed_confinement_…_v1_20261228` | Exact computation of the seed confinement | Claim 8 |

### A.4 Readouts and analyses

| Date | Computation (folder) | Content | Use |
|---|---|---|---|
| 12/22 | 23 programs of `V7` (listed in `分析記録_局在して形が壊れず…_20261222.md`) | Search for states that are localized and go on rotating. The cycle of 32, the quaternion sets, the examination of 675 runs, the discovery of the grain, the 20,000 steps of one grain, two to three grains | Background. Computations not done with the formal engine; not counted as a claim |
| 12/23 | `V7/runs/readout_*_20261223` | How the outside values grow, the zero cells | Support for Claim 3 |
| 12/26 | `analysis_of_the_7_runs_n8_exact_complex_states_readout_defined_first_program_v1_20261226` | Readout of the 7 runs (definitions fixed first) | Claim 5 |
| 12/26 | `withdrawn_first_attempt_of_the_analysis_of_the_7_runs_…_20261226` | The first analysis of the 7 runs | Withdrawn. Not used because the program was rewritten 3 times on the way |
| 12/27 | `analysis_of_the_…_v1_20261227` (8 folders) | Amplitude and phase, direction, sum of the angles turned | Claim 6 |
| 12/27 | `count_angle_to_the_direction_n_steps_before_…` (2 folders) | The angle to the direction $n$ steps before | Claim 6 |
| 12/27 | `review_of_the_4_octonion_runs_…_cells_not_zero_parts_not_zero_and_mantissa_bits_…` | Cells with a value, components, number of bits | Claims 6 and 7 |
| 12/27 | `count_signed_angle_…`, `count_whether_the_angle_is_multiplied_by_3_…` | Signed angles, the rule of multiplying by 3, the angles that stopped | Claim 6 |
| 12/27 | `trial_figures_…` (4 folders) | Trial figures (all 512 cells and others) | Not used |
| 12/28 | `../rejudgment_of_the_38_tri_papers_…_v1_20261228` | Re-judgement of the classification of the 38 published papers (4,286 lines picked from the named programs), confirmation of the order of the product of numpy, the origin of the coefficients of the reduced cubic formula, identification of the 8 that were not found from their names | Claim 1 (Section 2.5) |
| 12/28 | `確認記録_数値実験論文の査読で確かめきれていなかった3点_…_20261228.md` | Line numbers of the order of the product in the 13 sources of the engine, check of the numbers of the search of 12/22 | Claim 1 (Section 2.2), Section 4.1 and Section 4.3 |
| 12/28 | `count_smallest_angle_between_successive_directions_at_every_step_all_512_cells_6_octonion_runs_without_seed_…_v1_20261228` | The minimum of the angle to the direction one step before, for the 6 runs without a seed (all steps, all cells). A readout of the saved states | Claim 6 (the direction moves at every step) |
| 12/28 | `check_points_raised_by_the_xsci_ai_reviews_…_v1_20261228` | Added in v1.1. From the table behind Figure 2, for each of the 30 runs: the first step at which the difference exceeds each threshold, the last step at which it is above it, and the largest value. A readout of a saved table. The same folder holds the record of the check of the points raised by the 3 reviews | Claim 1 (confirmation of Table 1) |

### A.5 Figures

| Date | Folder | Content |
|---|---|---|
| 12/28 | `figures_added_for_the_numerical_experiment_paper_from_saved_data_…_v1_20261228` | Figures 2, 9, 10, 13 (`figures/`) and Figure 15 (`figures_v3/`; Figure A5 in `figures/` could not be read because the vertical axis of the right panel did not fit, so it was redrawn from the same table). `figures_v4/` holds the English Figure 2 (Figure A1) and the English Figure 15 drawn again from the same tables, because in the English versions the title of Figure A1 was cut on the left and right and the label of the vertical axis of the right panel of Figure 15 ran into the title; `figures_v5/` holds the English Figures 7 and 8 drawn again from the tables of the figure program of December 25, because in the English versions the titles were cut on the right; the English version of this paper uses these 4 figures |
| 12/28 | `figures_added_for_the_numerical_experiment_paper_v2_…_20261228` | Figures 1, 14, 16. Figure 1 uses `figures_v12/`, Figures 14 and 16 use `figures_v11/` (`figures_v12/` is the version of v1.1 in which the wording of the box of Claim 6 in Figure 1 was corrected to "the 6 tilted runs" and "1 of the 4 seeded runs"; its Figures 14 and 16 are the same as in `figures_v11/`). `figures/` and `figures_v3/` are the versions before, which have display defects; `figures_v4/`–`figures_v6/` are the versions before the wording of Figure 1 was corrected after the review; `figures_v7/` is the version in which the second line of the reading in Figure 1 ran out to the right of the frame; `figures_v8/` is the version in which the title of the English Figure 1 ran out of the page on the left and right; `figures_v9/` is the version in which the title of the table of the English Figure A7 ran out of the page on the left; `figures_v10/` is the version in which Claim 6 of Figure 1 was still "the phase moves at every step" |
| 12/28 | `svg_and_png_of_…_20261228` (5 folders) | SVG of the existing figures. The original programs were run again without change, and it was confirmed that the PNG is the same as the original down to the pixel. Two of the `…_v1_…` stopped on the way and were redone as `…_v2_…` |

---

## Appendix B  Steps to reproduce

1. Get the repository. The folder of this paper is `次元の生成構造/四元数と八元数の倍音・中心位相・波の広がり_20261204/`.
2. The engine is built with the `Makefile` in the folder of each version. The executables and the state files of every step of the runs (`states/`) are not in the repository. A list of the SHA-256 of the state files is placed in the folder of each run.
3. The initial values are made with the programs in the folders of the initial values. No random numbers are used, so the same files are produced.
4. The conditions of the runs are in the records in the folder of each run. The runs of the rebuilt engine are `--normalize none --prec 576`, 1,000 steps, every step saved.
5. The programs for readout, enumeration and figures are in each folder, and go together with a definition document, tables of results (tsv), a record of the execution and a list of SHA-256.
6. Claim 8 does not use the engine. It is computed with Python integers only, by the single program of `exact_integer_check_of_the_seed_confinement_…_v1_20261228`. Step 11 of $N = 8$ took about four and a half minutes, and step 8 of $N = 64$ took about 14 minutes.
7. The search of December 22 (the first row of Appendix A.4) is a computation written on the spot. The programs have been kept, but it has not been taken again with the formal engine.

---

## Appendix C  Symbols and terms

| Symbol or term | Meaning |
|---|---|
| $T_{ijk}$ | An $N \times N \times N$ array. The value of a cell is a real number, a complex number or an octonion |
| $\mathrm{Tri}$ | The triangle-loop product. Eq. (1) |
| $M_j$ | Plate. The $N \times N$ matrix with the second index $j$ fixed |
| $\tau$, step | The number of times Tri has been applied. It is not read as time |
| $e_0, \dots, e_7$ | The units of the octonions. $e_0 = 1$ |
| $d$ | $i \oplus j \oplus k$. The value of the XOR of the indices |
| $C_n$ | The angle to the direction $n$ steps before |
| Exponent, mantissa | The two parts when a value is written as (mantissa) × 2^(exponent) |
| Precision | The upper limit of the number of bits of the mantissa |
| Normalization | Dividing, at every step, by the magnitude of a fixed range. The basic choice of this paper is "none" |
| Sparse, packed | A state in which few cells have a value, and a state in which all cells have a value |
| Array 1 | The stable 2×2×2 sign array of period 2 |
| Grain | Section 4.1 |
| Level | A factor of the direct product |
| The sum collapses to one term | The result of the sum of formula (1) is a number that can be written as one term (with exponents alone). It does not mean that only one term is non-zero (Section 7.4) |
| Seed | A small value added at one place of the initial value. In this paper it is put in only once, in the initial value |
| Disturbance | A small value added to all cells or to the cells of a fixed range. It is not a random number; it is fixed by a formula |

---

## Appendix D  List of predictions that failed and of errors on the way

The predictions that failed in the course of the experiments of this paper, and the errors on the author's side, are listed as they are.

| Date | Prediction or error | What actually happened |
|---|---|---|
| 12/22 | If normalization is put in, the states that go on rotating stably increase | "Per triangle" keeps the shape, but it also stopped the motion (Section 3) |
| 12/22 | If the grains are increased to two and three, a relation with a counterpart can be read | It was not found in a form that withstands a disturbance (Section 4.3; not confirmed with the formal engine) |
| 12/25 | If the rotating levels are increased, the degrees of freedom of the phase become 3 | They were reduced to 1 by a disturbance (Section 5.2, Section 5.3) |
| 12/25 | An initial value with directions distributed has a distribution of directions where it settles | It fell to a product of 3 vectors and stopped (Section 5.4) |
| 12/25 | $N = 4$, 16 and 32 were used as sizes of the experiments | The sizes of the series are $N = 8$, 64 and 512. A part of Section 5 remains at these sizes (Section 11.2) |
| 12/26 | The old engine left the rounding of the mantissa to the library (an error) | The engine was rebuilt (Section 2.1) |
| 12/26 | The angle of 23/124 turns was set with $\cos$ and $\sin$ | They are irrational, so rounding enters at the moment they are set. The initial values were changed to powers of 2 only (Section 6.1) |
| 12/26 | In the first analysis of the 7 runs, the program was rewritten on the way | It was withdrawn and redone with the definitions fixed first (Appendix A.4) |
| 12/27 | The order of the product of the engine is the order of the formula | It was different in all of the 13 sources (11 versions). The published papers that used the engine are 5. The published papers that have a program with an order different from the formula, or with the order not fixed, are 18 in total (Section 2.2, Section 2.5) |
| 12/27 | If octonion cells are tilted by 45 degrees at a time, the phase goes on rotating | It was a swing with a period of 2 steps (Section 7.2) |
| 12/27 | The sum of the angles turned is growing, so it is rotating | When the angle to the direction $n$ steps before was counted, it was not a rotation (Section 7.2) |
| 12/27 | If a seed is put in, a structure may form spontaneously and rotate | Pairs of components did form, but the angles either stopped or moved in a way that cannot be called a rotation in one direction (the net turns are about 8 % of the total moved, and cannot be called 0 either; Section 7.5) |
| 12/28 | In the seed confinement, $N = 64$ too takes the number of the rule from step 2 | It was from step 3 (Section 9.3) |
| 12/28 | In the first draft of this paper, the central reading was written as "it is exact only up to step 4" | The 4 steps are a number fixed by the precision of 576 bits, not a property of the system. In Section 9 a system of the same kind is computed with integers for 11 steps without rounding. It was corrected to a wording that does not depend on the precision (the length needed to write it becomes about 3 times larger at every step) |
| 12/28 | The same draft said "what increases the digits is not the product but the sum" | The sum only makes, at first, a number that cannot be written with one term; what makes the length 3 times larger after that is the product (Section 8) |
| 12/28 | The same draft said "in the real Tri the coupling coefficient is only present or absent" | What is present or absent is which triples are connected. The weight is the value of the third cell and is a continuous number (Section 9.4) |
| 12/28 | In the same draft, the results of the old engine (Claims 2–4) were placed on the same tier as the other claims | They were separated into two tiers and removed from the grounds of the author's reading |
| 12/28 | In the same draft, the enumeration of 2×2×2 was written only as "the period of the shape of the remaining states is 1 or 2 only" | There are 8,576 and 1,692 states whose ratio of magnitudes exceeded $2^{30}$ at steps 3–4 while still written with exponents alone (they have not been followed further). There are also 43,328 and 2,882 states in which all cells become 0. They were put into the text and the reading (Section 6.2) |
| 12/28 | In the same draft, Part 11 was put under "names no program that computes Tri", and the engine was written as "13 versions" | Part 11 computes Tri with a different arrangement of the indices. The engine has 13 sources, which are 11 by version number (Section 2.2, Section 2.5) |
| 12/28 | In the same draft, rapid report 1 and the full paper were counted as "in the order of the formula", and the errors were written as 16 papers | The two papers use, for results in their text, programs with only the order left to numpy (6 programs, 1 program). They were counted as errors by the same criterion as [Hex], and the number was corrected to 18 (Section 2.5) |
| 12/28 | In the same draft, the confinement of $N = 64$ was written as "the same rule as $N = 8$" | In the rule of $N = 64$, a condition on the outer indices is added (Section 9.3) |
| 12/28 | The right panel of Figure 15 could not be read because the range of the vertical axis did not fit | It was redrawn from the same table |
| 12/28 | In the same draft, "the shape collapses" (steps 13–20) and "it becomes a real multiple of a single matrix" (after that) of the quaternion version were put together as one | They were written separately (Section 5.3) |
| 12/28 | In the same draft, the "per cell" normalization of the sparse state was written as "stops it in 60 steps" | It breaks in 10–20 steps and becomes all 0 at 66 steps (Section 3.1) |
| 12/28 | In a correction of the same draft, the ceiling of the 4 rotating levels was written as "0.8876; the saved value is 0.88759…" | The value of another column (the angle of the plate) was misread. The saved value is 0.88694, and the 0.887 in the note of the figure is correct (Section 5.2) |
| 12/28 | In the same draft, $(1, 15)$ was written as one of the 16 cases that satisfy all the conditions | $(1, 15)$ is not among the 16 cases; it is a control that does not move (Section 6.3) |
| 12/28 | The same draft said "the record of December 8 states only the numbers from step 10 on" | The record stated that 336 are added somewhere in steps 3–10 (Section 9.3) |
| 12/28 | In the same draft, the agreement of the second-order formula was written as "within 2 %" | That was the value of a preliminary computation. In the formal computation it is 0.09 % and 5.9 % (Section 4.2) |
| 12/28 | In the same draft, there were 11 places where a range of numbers was written wider or narrower than the original data | Places where the number of a single cell was written as if it were the number of the whole, places where the range of the last 100 steps was written as if it were that of the whole interval, and others, were corrected to follow the original tables (Sections 3.1, 4.2, 5.1, 5.4, 6.3, 7.2, 7.3, 7.5, Appendix A.1) |
| 12/28 | In the same draft, the 6 octonion runs were written as "the phase moves at every step" without counting | The angle to the direction one step before was counted at all steps and all cells, the wording was corrected to "the direction moves at every step", and the numbers were written (Section 7.2, Section 7.3) |
| 12/28 | In the same draft, the 720 directions of one grain were written only with the way of counting of December 22 (factor 9 in 4 directions) | It was placed side by side with the computation in fractions of December 24 (factor 3 in 2 directions), and the difference in what is counted was written (Section 4.1) |
| 12/28 | In the same draft, "there are no net turns" and "there is no cell that goes on rotating in the same direction" were written without giving numbers | The numbers were written (Section 7.5) |
| 12/28 | The draft of the claims of this paper | 8 places were corrected after checking against the original results (`確認記録_数値実験論文の主張の下書きを元の実験結果と照合_…_20261228.md`) |

---

## Appendix E  Corrections in v1.1: the points raised by the 3 AI reviews and the results of checking them

v1.0 received 3 AI reviews on XSci (DOI 10.66977/xsci.2612.001t): xPeerd, AI Review by XSci, and Reviewer3 with 23 comments (2026-12-28). Each point was checked against the text, the named programs and the saved data. The 8 claims and the numbers are unchanged. No run was added. One computation was added: the count from the table behind Figure 2 (Appendix A.4). The record of the check is in the folder `check_points_raised_by_the_xsci_ai_reviews_…_v1_20261228`.

### E.1 Points that were right and were corrected

| Point | Place | What was corrected |
|---|---|---|
| Reviewer3, 1 | Summary of Section 7, Figure 1 | "In all 6 runs, values remain in all cells" refers to the 6 runs with a tilt. Section 7 has 12 runs. This is now written (Figure 1 was drawn again) |
| Reviewer3, 3 | Claim 6 | "The 1 run with a seed" is 1 of the 4 runs with a seed (set_2, seed in the real part). This is now written |
| Reviewer3, 4 | Appendix A.2 | "All are … 1,000 steps" in the opening sentence did not fit the verification of the product table (1 step) and check 3 (600 steps, 12,000 steps). The sentence was corrected |
| Reviewer3, 6; XSci | Section 5.5 | $\kappa$ was undefined. $\kappa = 2^{32}$, the reason why $J$ is diagonalizable (the roots are all different) and how the numbers were determined (traces) are now written |
| Reviewer3, 8 and 12 | Sections 2.3, 2.4 | The two engines of check 1 multiply in the same order, and the difference of Table 1 does not measure the effect of the order. It is now written that the size of the rounding difference caused by the order has not been measured |
| Reviewer3, 9 | Section 3 | The description of "per triangle" was wrong. What divides is the lengths of the three sides, not the magnitudes of the factors themselves. The formula and the handling of 0 are now written |
| Reviewer3, 10; XSci | Section 6.2, Claim 5 | The reason for fixing 2 cells in stage B is now written. "All the states were enumerated" now reads "in full over 2 ranges" |
| Reviewer3, 11 | Sections 5.1, 5.3 | $J$ of the rotating level and the angles of the quaternion version are now written. For the measure of the deviation from the form of left multiplication, only the program is pointed to |
| Reviewer3, 14 | Section 2.5 | The criterion by which Part 5, 8, 9 and 10 are not counted as errors (`einsum` without `optimize`) is now written in the table |
| Reviewer3, 16 | Section 6.3 | The matrix $C$ and the 3 conditions are now written |
| Reviewer3, 17 | Section 4.1 | The 720 directions are the entries of an array of 5 plates × 12 × 12. This is now written |
| Reviewer3, 18 and 20 | Section 7.4 | How $R_j$ is made, and what "the sum collapses to one term" means, are now written. The reviewer's own computation ($\pm 2 R_j e_j$) is the same as the formula of the text; there is no contradiction in the formula |
| Reviewer3, 19 | Section 3.1 | It is now written that the "only" of the heading is the result for $N = 8$, and that what lies beyond the 5,000 steps of $N = 64$ has not been looked at |
| Reviewer3, 22; XSci | Section 7.5 | The formula of the degree of agreement $R_k$ is now written |
| Reviewer3, 7 | Section 7.1 | The numbering ($e_i e_j = \pm e_{i \oplus j}$) and the splitting into digits in the direct products are now written |
| XSci | Sections 6.4, 7.4 | set_1 and set_2 name both complex and octonion initial values. It is now written that they are different |
| XSci | Claim 6 | It is now written that the claim is about the 12 initial values examined |
| XSci | Section 13.4, References | 4 original papers on tensor models were added. It is now written that the positioning has not been done |

### E.2 Points that concern the author's reading

| Point | What was checked and what was written |
|---|---|
| Over a finite ring the length does not grow even if the sum does not collapse to one term (XSci) | That is right. It is now written that condition for refutation 2 is limited to the length of real, complex and octonion values written in binary. Tri over a finite ring has not been computed (Section 12.2) |
| With a fixed length the states are finite in number and must repeat; the content lies in the bound on the period (XSci) | That is right. For the case in which the differences of the exponents are bounded, this is now written in Section 12.2. That the period is only 1 or 2 has been seen only in the 2 ranges of 2×2×2 |
| The 10,268 states whose ratio exceeded $2^{30}$ can be followed further by holding the exponents as integers (XSci) | That is right. It has not been done (Section 6.2) |
| The second half of the reading is elementary for a cubic map; the case in which cancellations stop the growth of the length is not excluded (XSci; Reviewer3, 13 and 21) | Section 8 writes "the product of 3 numbers has about 3 times the bits", and the reading is stated as a hypothesis. That there is no state in which cancellations stop the growth has not been shown. That is condition for refutation 2. The wording was not changed |
| The reading stands in front of the results that were confirmed (xPeerd) | The reading is marked "the author's reading; a hypothesis that needs verification" in the abstract, the claims, Section 10 and Figure 1. The way this paper is written, saying first what it wants to say, was not changed |

### E.3 Points that were not right

| Point | What was checked |
|---|---|
| Table 1 and Figure 2 disagree; one "per cell" run does not exceed $2^{-3}$ (Reviewer3, 2) | The count was made again from the table behind Figure 2. "Without disturbance, per cell" is 198 and 384 steps for all 3 runs, and Table 1 is correct. The curve the reviewer read is that of the 2 runs "whole" and "per 8×8×8". That these 2 runs fall after exceeding the threshold was not written in v1.0, so it is now written in Section 2.3 |
| The run of set_2 with a seed in $e_1$ stays at 216 cells (within Reviewer3, 1) | In the table behind Figure 13, at step 6 plate 0 and plate 2 both have values in 64 cells. The reviewer's number could not be confirmed |
| That the number stops at 104 and 6,992 cells is not proved for all steps (Reviewer3, 15) | Claim 8 and Section 9.3 give the range checked (11 steps, 8 steps). Not changed |

### E.4 Points not adopted, and the reasons

- **Remove Claims 2–4 from the claims and the abstract (xPeerd)**. That they are results of the old engine is written in the abstract, the claims, Figure 1 and the headings of the sections. They are not counted as grounds of the reading either. The policy of this paper is not to remove experiments that were done, and to write the retaking as an open task.
- **Move the audit of the 38 papers and Appendices A and D to the repository (XSci)**. Leaving the errors and the course of the work inside the paper is one of the purposes of this paper.
- **Shorten the title; drop the physical reading and rewrite as a numerical study; English copy-editing (xPeerd)**. The title and the character of the paper were not changed. The English version is a translation of the Japanese version.
- **Write out the entries of a grain in the text (Reviewer3, 23)**. The entries of a grain and the definition of the quantity of Figure 5 are in the analysis record of December 22 and in the named programs. They are not written out in the text.
- **Write the program of the checks independently, from formula (1) alone (XSci)**. As written in Section 2.3, the program of the checks was written from the same comments as the engine. A check against an independent implementation has not been done.
- **Runs at a different precision; report of the computational cost (XSci)**. Runs at a different precision remain the open task of Section 11.1. The time taken by the runs was not recorded.
- **No replication by a third party (xPeerd)**. All programs and data are public. Replication is open to the reader.
