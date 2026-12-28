# Thought Experiment: Why Are General Relativity and the Standard Theory Extremely Accurate in the Locally Flat Regime, and Why Can They Not Be Unified?
## — The Hypothesis That a Sum Is Right on Self-Consistent States Where the Cross Terms Cancel, and the Direction After the Suspension of the Triangle-Loop Product —

**Author**: Noriaki Kihara (WF System Co., Ltd.)
**ORCID**: 0009-0004-6753-4020
**Date**: December 28, 2026 (v1.2)
**Version DOI**: 10.5281/zenodo.25716193 (v1.2; v1.1 is 10.5281/zenodo.25714735, v1.0 is 10.5281/zenodo.25710208)
**Concept DOI**: 10.5281/zenodo.25710207
**License**: CC BY 4.0
**Type**: A hypothesis and discussion paper. It is not a paper of proofs, and not a paper of numerical experiments. It also serves as a summary of the research since April 2026, and it reconsiders the direction from here. No new runs were made.
**Repository**: `研究の道筋_note記事を新しい順に遡る_20261228/` in `https://github.com/WurabeSeiji/ai-chat-logs-open`

---

## Abstract

Since April 2026 the author has looked for a theory that assumes no background spacetime and reads out spacetime, particles and interactions from the relations between states alone. There are 17 goals. Of these, the goals up to the 9th are in effect reached, and the direction is visible up to the 12th, but from the 13th on (the fine-structure constant and the Planck constant, mass ratios, the mass hierarchy, unification) it is not visible. The series of the triangle-loop product, started on November 28, 2026, was suspended on December 28.

This paper looks back over this one year and answers two questions with hypotheses. Why do general relativity and the standard theory hold with extremely high accuracy in the locally flat regime? And why, even so, can they not be unified? The author's position is that the two theories are exactly right, and that what is missing is the way of understanding them.

The starting point is one insight. **The sum (Σ) is not what is wrong. When $\sum z_n^2 = 0$ is expanded, it requires the sum of the cross terms to be zero. On self-consistent states where the cross terms cancel, the sum is right.**

From here three hypotheses are set up. All of them are the author's hypotheses and need verification.

1. The two theories are highly accurate in the locally flat regime because they read on states where the cross terms cancel. On such states, the sum, the conjugate and normalization drop nothing. What is dropped starts at second order (area), and the two theories make up for that part in forms such as renormalization.
2. The two theories cannot be unified because the form of the update where the cross terms do not cancel has not yet been written. The place where the cross terms cancel is the place that is read correctly, and at the same time it is the place where nothing happens.
3. The triangle-loop product did not work, not because of the core (the action is determined by the state itself), but because of the form of the operation (the form that fixes the roles of the indices and joins products by a sum). The center of this is that the sum that adds the components of the state remains in the update.

The direction from here is as follows. The core is kept. The sum of products, which had been an exception to the principle of bringing in no sums and no division, is no longer an exception. The author looks for a system of operations in which cancellation is an event on the readout side and the update of the state is written with exponents and phases alone. A product whose result changes with the order is made as an operation that does not have to be expanded into a sum of components. On that basis, the work goes on to the 13th goal and beyond.

---

## Figure 1  Motive, insight, hypotheses and direction of this paper

![Figure 1](figures_for_the_thought_experiment_paper_claims_panel_timeline_of_7_threads_same_triple_second_order_loss_and_17_goals_from_formulas_and_tables_written_first_v1_20261228/figures/figure_1_panel_motive_insight_3_hypotheses_what_to_reconsider_and_direction_en.png)

**Figure 1**  The whole of this paper. The top row is the motive and the insight, the middle row is the three hypotheses (the author's hypotheses; they need verification), and the bottom row is what is reconsidered and the direction from here.

---

## How to read this paper

The sentences of this paper have the following four qualifications. They are shown with [ ] at the end of a paragraph or a list item.

- \[Known\]: A fact found in textbooks or original papers. The source is given, and it is not proved again.
- \[Identity\]: A formula that can be checked by expanding it on the spot. This includes those that the programs drawing Figure 3 and Figure 4 checked numerically before drawing.
- \[History\]: What is written in the author's past papers. This paper does not use it as a basis. It is cited as a record of having approached the same problem many times, and as a clue. Some of the past papers were corrected later (end of Section 2).
- \[Hypothesis\]: The author's hypothesis. It is stated flatly, but its verification is still to come.

Unless stated otherwise, dates are in 2026 and are the dates of the note articles. Some differ from the publication date of the latest version of the paper (the DOIs are given in the references).

What in physics the cross term $2ab$ is read as (charge, mass, a local clock), and what the $n$ and the $I$ of $U^n = I$ mean, are not decided at this stage. This paper does not decide on one of them and writes them side by side (Section 7).

---

## 1. Motive

### 1.1 The research goals, and how far they are reached

There are 17 research goals (recorded on 2026-12-02; `研究目標.md` in the repository). The deadline was set at December 31, 2026.

Figure 5 is the result of judging the 17 goals by reading again the text of the author's past papers. The judgments are divided into "derived" (the formula holds once the premises are assumed), "constructed" (an example was made with numbers or a model), "reading" (a name from physics was given to a formula that holds), "hypothesis" and "not yet". "Derived" says nothing about whether the premises themselves are right.

![Figure 5](figures_for_the_thought_experiment_paper_claims_panel_timeline_of_7_threads_same_triple_second_order_loss_and_17_goals_from_formulas_and_tables_written_first_v1_20261228/figures/figure_5_the_17_research_goals_class_and_where_the_basis_is_with_the_authors_own_view_en.png)

**Figure 5**  The judgment of the 17 research goals, and where the basis is (dates). The right end is the author's own view.

The author's view is that goals 1 to 9 are in effect reached, that the direction is visible for 10 to 12, and that for 13 to 17 it is not visible. The judgments in Figure 5 agree with this view. Here "reached" includes not only derivation but also construction and reading. Among goals 1 to 9 there are 2 constructions and 2 readings. What is not reached is the values of the constants (the fine-structure constant, the Planck constant, the mass ratio of the electron and the proton) and unification.

The side that is reached also has a common form. All the solid results have the form "the law on the state side is linear, and physics appears on the side that is read by squaring" (Section 3.2). All the dead ends also have the form "when it closes exactly it does not move; when one tries to move it, rounding, normalization or a sum comes in" (Section 2, Section 6). This paper reads these two as the front and the back of the same thing.

### 1.2 The question

The question is the one written as the starting point of the research in Section 1.1 of the paper of October 21 [QCrys].

> General relativity and the standard theory cannot be unified well, and yet when a locally flat approximation is made they hold with extremely high accuracy. Why? Is there no way to explain this without introducing many arbitrary parameters?

"With extremely high accuracy" refers to the present state of the two theories. It is not known why, but they explain many phenomena with extremely high accuracy. And yet they cannot be unified. What is known goes only this far: in the locally flat regime, that is, even when there is a certain amount of curvature, the calculation at first order (linear) works, and the problem seems to lie at second order and beyond, where a surface is swept and the effect of curvature can no longer be ignored.

The author's position is written clearly. **General relativity and the standard theory are exactly right. What is missing is the way of understanding them.** [Hypothesis]

This does not mean that the two theories are only first-order approximations. The Einstein equations are nonlinear, and the standard theory contains non-commuting gauge fields and interactions. What this paper says is that the common structure that supports the highly accurate readout of the two theories stands on states where the cross terms cancel.

In Section 23 of the paper of October 15 [UH], the same doubt was written in another form.

> There is also no explanation of why the amplitude is normalized, and why a norm that squares and ignores the cross terms, which are important interference terms, is used so much, and I was also dissatisfied that this is understood by the reasoning that the probability must not exceed 1.

> The gravitational effect and the distortion of spacetime by gravity exist in these interference terms and in the amplitude, and because they are dropped, one is later forced to put the divergence back by renormalization.

This paper answers this doubt again, starting from one insight.

### 1.3 The suspension of the triangle-loop product

On November 28, the author started a system that repeats the triangle-loop product of a 3D cubic array $T_{ijk}$,

$$
\mathrm{Tri}(T)_{ijk} = \sum_{p,q,r} (T_{ipq}\, T_{qjr})\, T_{rpk}
$$

[R1]. The side that multiplies and the side that is multiplied are the same array, and no action is given from outside. In this system, results on the algebra side were obtained, such as the structure constants of Lie algebras becoming exact crystals [Hex].

However, $x, y, z, t$ could not be read from the state. The paper of numerical experiments of December 22 to 28 [NumExp] summarized the reason in the following form.

> Within the form of the operation of the triangle-loop product, a state that can go on being written with a fixed length only has its shape repeat, becomes all 0, or has the ratio of magnitudes open, and for a state that changes in any other way the length needed to write it becomes about 3 times at every step.

On December 28 the author suspended this series for the time being. The suspension is not a withdrawal. The published results remain. What is doubted is the form of the operation.

The doubt the author raised is this. The author has tried to understand physics from the relations of states alone, assuming no background. But had a first-order linear approximation, that is, the locally flat approximation, slipped into the very operations of the triangle-loop product and the sum of products?

The triangle-loop product is a map of degree 3 (cubic) in the state, and it is not linear. What is doubted here is the way the contributions are collected. The roles of the indices are fixed, and all the contributions are added with the same weight. The doubt is that this way of adding is right only on states where the cross terms cancel.

---

## 2. The course of one year: approaching the same wall many times and starting over

The subject of this paper did not appear for the first time in December. Since April the author has approached the same problem many times and started over. Figure 2 places the dates of the note articles on 7 threads of the same subject.

![Figure 2](figures_for_the_thought_experiment_paper_claims_panel_timeline_of_7_threads_same_triple_second_order_loss_and_17_goals_from_formulas_and_tables_written_first_v1_20261228/figures/figure_2_timeline_april_to_december_2026_7_threads_of_the_same_subject_and_corrections_en.png)

**Figure 2**  April to December 2026. Circles are the dates of articles, and squares are corrections and restarts. The content of each article is in the "index of the history of thinking" in the repository (Appendix A).

The 7 threads are as follows. All of them are [History].

- **(a) At first order it is flat, and curvature appears only on surfaces**. In the central projection of April 5, geodesics look like straight lines, and the only means of knowing the curvature is geodesic deviation [CP2]. In Paper 0 of June 21, a geodesic cube with edge length 1 placed on a sphere of constant curvature keeps its edge length exactly 1, and what is distorted is the angles and the areas [P0]. On October 23 the author wrote that the radius of curvature appears only after going once around a closed path that sweeps an area [CRev].
- **(b) A sum cancels the interior and leaves only the boundary**. On April 29 the author wrote that, both in the sum of Wilson plaquettes and in the filling by cubes, the interior cancels and only the boundary remains [α2]. On September 19 the author wrote that when triangles are glued together the shared edges cancel and only the rim remains [CClos].
- **(c) When $\sum z_n^2 = 0$ is expanded, the sum of the cross terms is zero**. The same 2 formulas are written on July 22 [ZSS], on August 12 [4D], on August 20 [Closure], and in the article of October 18.
- **(d) $\sum z_n^2 = 0$ is not something to be assumed; it comes out of self-consistency**. On August 26 and 30 it was written as a theorem that the rotating eigenmodes of a real antisymmetric generator have a sum of squares equal to zero [Infl]. The converse does not hold. On October 12 the author wrote that a complete lock makes nothing happen, and that what has meaning is the place that is near but does not match [TE14].
- **(e) Local flatness is not an approximation; it is a property of reading on a closed state**. On July 11 the author saw that putting in a leak of curvature breaks the closure, and that it recovers when the internal phase absorbs the leak [CurvW]. On October 21 the author wrote "local flatness is not an approximation; it is a property of the readout centered on the observer" [QCrys].
- **(f) The two theories are exactly right. The problem is adding from outside the cancellation, and dividing**. On August 5 the author wrote "both the standard theory and general relativity are exactly right", and that normalization is an operation that drops the scale [Exp]. On August 7 the author wrote that only an antisymmetric generator can keep the closure on all states, and that a symmetric injection breaks it at first order [TwoLayer].
- **(g) The source of development is making the action again from the state itself**. On July 25 the author saw that the seed does not grow when the generator is fixed, and grows when the generator is made again from the state at every step. On September 23 the fixed action $S$ was widened to an action $S_n$ determined by the state [TE4]. The triangle-loop product of November 28 took this as far as "the action is the state itself" [R1].

Section 1.2 of the paper of October 21 [QCrys] writes this course as a record of each dead end forcing the next stage. They are: the central projection and $\sum x_n^2 = R^2$ (in the real numbers $\sum x_n^2 = 0$ has only the trivial solution), the complex $\sum z_n^2 = 0$ (there is no way of reading it as a 4-dimensional spacetime), the complete network (which vertices are related has to be given from outside), the repetition of self-interaction (it develops but spacetime cannot be read out), the quaternions and the octonions, and crystallization. This paper adds to these the 3 products of the octonions (November 20), the triangle-loop product (November 28), and its suspension (December 28).

**Corrections and restarts** also happen in the same place. On August 29 the author withdrew the assumption of $U^n = I$ as an operator identity, and on August 30 fixed a hidden normalization [Infl]. On December 6 the author summarized that the normalization at every step had been making false phenomena [Err]. On December 26 the handling of the mantissa in the engine (the program that performs the runs) was rebuilt, and on December 27 an error in the order of multiplication was found [NumExp]. All of them concern division (normalization) and rounding inside a sum.

---

## 3. The insight: the sum is not what is wrong

### 3.1 Expanding $\sum z_n^2 = 0$

Put $z_n = a_n + i b_n$.

$$
\sum_n z_n^2 = \sum_n (a_n^2 - b_n^2) + 2i \sum_n a_n b_n .
$$

That this is zero is the same as the following two equations. [Identity]

$$
\sum_n a_n^2 = \sum_n b_n^2, \qquad \sum_n a_n b_n = 0 .
$$

The second one is the requirement that the sum of the cross terms is zero. $\sum z_n^2 = 0$ does not drop the cross terms. It requires that the cross terms cancel as a whole.

Here is one example with integers. For $z = 2 + i,\ 1 + 2i,\ 2 - 2i$, we have $z^2 = 3 + 4i,\ -3 + 4i,\ -8i$, and the sum is zero. $\sum(a^2 - b^2) = 3 - 3 + 0 = 0$, $\sum 2ab = 4 + 4 - 8 = 0$, and $\sum (a^2 + b^2) = 5 + 5 + 8 = 18$ (Figure 3 (c)). What cancels is the difference and the cross term; the sum of $a^2 + b^2$ remains.

$\sum z_n^2 = 0$ and $\sum x_n^2 = R^2$ are the same relation. It is enough to put $x_{N+1} = iR$. $R$ does not have to be a constant. If $R$ is read as the radius of the central projection, an inhabitant of the sphere cannot observe $R$ by moving in one dimension, and learns the size and the sign of $R$ only by a movement that sweeps an area. Because this shows that there is a quantity in a direction that is not in one's own spacetime, it is written with the symbol of the imaginary unit. The square here is a true square, not a norm. [Hypothesis. The author's interpretation]

This relation is not something to be assumed; it comes out of self-consistency. If the generator $K$ is a real antisymmetric matrix and $v = a + ib$ is a rotating eigenmode of the generator that it makes itself, then $a^{\mathsf T} a = b^{\mathsf T} b$ and $a^{\mathsf T} b = 0$ (Section 4.1 of [Infl]). The proof is five lines of linear algebra. The converse does not hold. A state that only satisfies $\sum z_n^2 = 0$ is not necessarily self-consistent. [History. As a theorem, its scope is limited to the relational-wave system]

In this paper, the following three are distinguished.

- **Zero closure**: $\sum z_n^2 = 0$ is satisfied.
- **Self-consistent**: the generator is made from the state itself, and that state is a rotating eigenmode of that generator ($K = K(z)$ is a real antisymmetric matrix, $K(z)\,z = i\omega z$, $\omega \neq 0$).
- **Complete lock**: all the relative relations between the states have stopped.

If a state is self-consistent, it has zero closure. The converse does not hold. Complete lock is a still stronger condition. When this paper says "a self-consistent state where cross terms cancel", it means the second one.

### 3.2 The same triple

The 3 quantities that appear in $\sum z_n^2 = 0$, namely $a^2 - b^2$, $2ab$ and $a^2 + b^2$, are tied together for one $z$ by the following identity. [Identity]

$$
(a^2 - b^2)^2 + (2ab)^2 = (a^2 + b^2)^2 .
$$

The two that are squared on the left side are the real part and the imaginary part of $z^2$, and what is squared on the right side is $|z|^2$, the product with the conjugate. The identity itself is $|z^2| = |z|^2$, and it holds for every $z$, whether or not $\sum z_n^2 = 0$ holds. The reading that keeps the cross term ($z^2$) and the reading that removes the cross term ($|z|^2$) are tied together by this one line.

This triple appears again and again in the author's papers, which treated separate systems (Figure 3).

![Figure 3](figures_for_the_thought_experiment_paper_claims_panel_timeline_of_7_threads_same_triple_second_order_loss_and_17_goals_from_formulas_and_tables_written_first_v1_20261228/figures/figure_3_the_same_triple_state_plane_readout_plane_sum_of_squares_zero_and_table_of_5_papers_en.png)

**Figure 3**  (a) The plane of the state $(a, b)$. (b) The plane of the readout. $(a, b) = (2, 1)$ becomes the 3-4-5 right triangle, and the angle is doubled. (c) An example of $\sum z_n^2 = 0$ with integers. (d) The correspondence in 5 papers (for 10/23, the right column only).

| Date | Paper | $a^2 - b^2$ | $2ab$ (cross term) | $a^2 + b^2$ |
|---|---|---|---|---|
| 8/2 | [TwoGr] | difference of the norms (magnitude term) | overlap term (grammar of charge) | sum of the diagonal (conserved quantity) |
| 9/21 | [TE2] | position $x$ | position $y$ | distance $r$ |
| 10/12 | [TE14] | real part of $z^2$ | imaginary part of $z^2$ | square with the conjugate |
| 10/15 | [UH] | momentum $k$ | mass $m$ | the whole $R$ |
| 10/23 | [CRev] | — | — | $\cosh\varphi$ (the quantity that normalization drops) |

In every paper, the law on the side of the state $(a, b)$ is linear (orthogonal rotation, a linear recurrence, superposition of rotation terms). Physics such as force, mass and the light cone appears on the side that is read by squaring. [TE4] of September 23 also takes over the same readout. [History]

The reading of the cross term $2ab$ is the grammar of charge on August 2, and mass on October 15. These are readings of separate systems, and which one is right is not decided. That the cross term has a meaning is stated flatly. What it is read as is not decided (Section 7).

### 3.3 What "cross term" refers to

What this paper calls a cross term is the product of two different quantities that appears, besides the sum of squares, when a sum is squared. The same algebra appears in three layers.

| Layer | What is squared | Sum of squares | Cross term |
|---|---|---|---|
| The real part and the imaginary part of one state | $z = a + ib$ | $a^2 + (ib)^2 = a^2 - b^2$ | $2ab$ (multiplied by $i$) |
| Between states | $\sum_n z_n$ | $\sum_n z_n^2$ | $2\sum_{m<n} z_m z_n$ |
| Between the components of a superposition | $\alpha\psi_1 + \beta\psi_2$ (multiplied by its conjugate) | $\lvert\alpha\rvert^2 + \lvert\beta\rvert^2$ ($\psi_1$ and $\psi_2$ have length 1) | interference term $2\,\mathrm{Re}\,(\alpha^{*}\beta\,\langle\psi_1, \psi_2\rangle)$ |

The square in row 1 and row 2 is the true square. The square in row 3 is the square taken with the conjugate (the norm). The expansions have the same form, but they are not the same operation. This difference is used in Section 4.3.

The cross term of Section 3.1 is row 1. If $\sum z_n = 0$ and $\sum z_n^2 = 0$ both hold, the sum of the cross terms of row 2 is also zero. Row 3 is the interference term of standard quantum mechanics. It vanishes for every $\alpha$ and $\beta$ only when the components are orthogonal (for a pair in which $\alpha^{*}\beta\,\langle\psi_1, \psi_2\rangle$ is purely imaginary, it vanishes even if they are not orthogonal). Whether the three layers are the same thing as physics is not decided. Even if $\sum z_n^2 = 0$ holds, $\sum z_n = 0$ does not necessarily hold ($z = 1,\ i$). It also does not mean that the interference term of row 3 vanishes.

The correspondence between the arguments of this paper and the layers is as follows. $\sum z_n^2 = 0$, and the difference between the square and the square with the conjugate (Sections 3.1, 3.2, 4.1 and 4.3), are row 1. "The sum collapses to one term" for the triangle-loop product (Section 6) is about adding products of different components, and corresponds to row 2. There, the sum of squares becoming exactly 0 and the sum collapsing to one term are separate things (Section 6.2). The doubt of October 15, that the norm drops the interference term (Sections 1.2 and 5.2), is row 3. The square taken with the conjugate itself has the interference term. It is dropped when $\lvert\alpha\rvert^2$ and $\lvert\beta\rvert^2$ of each component are added and read as probabilities. Hypothesis 1 and Hypothesis 2 are set up in row 1, and claim that the same form holds in row 2 and row 3 as well. To move to row 2, $\sum z_n = 0$ is needed. It does not follow from the definition of self-consistency of Section 3.1 (Section 3.4). This does not say that the three cross terms are the same quantity. The claim is that the cancellation in the three layers comes out of one structure of relations. Deriving this by formulas has not yet been done. [Hypothesis]

### 3.4 The insight

The above is put into one sentence.

**The sum (Σ) is not what is wrong. On a state where cross terms cancel, that is, on a self-consistent state, the sum is right.** [Hypothesis]

The sum $\sum$ is the most basic way of reading a conserved quantity. Both $\sum z_n^2 = 0$ and $\sum z_n = 0$ hold, as a rule, on a state that has become self-consistent. [Hypothesis] Of these two, what follows from the definition and the theorem of Section 3.1 is only $\sum z_n^2 = 0$. $\sum z_n = 0$ does not follow from them. For example, $z = (1,\ i)$ satisfies $K z = i z$ when the generator is taken as $K = a b^{\mathsf T} - b a^{\mathsf T}$; it is self-consistent in the sense of Section 3.1 and has $\sum z_n^2 = 0$, but $\sum z_n = 1 + i$. [Identity] That $\sum z_n = 0$ also holds is the author's hypothesis. What must be added to the condition of self-consistency for $\sum z_n = 0$ to follow is left as a question. The sum is not breaking everything. The problem lies in using the sum, where the cross terms do not cancel, as if they cancelled.

The content of "the sum is right" is this. On $\sum z_n^2 = 0$, both $\sum (a_n^2 - b_n^2)$ and $\sum 2 a_n b_n$ are 0, so of the three totals the only one that remains is $\sum (a_n^2 + b_n^2)$. If the total of the squares with the conjugate is read, then at the level of totals everything has been read. What has not been read is the breakdown: which $n$ carries the cross term. [Identity, and its reading]

The author has been quite thorough about not bringing in sums and division (May 7, "division only once"; October 23, "division once, at the end"; the note article of November 17). But the sum of products was made an exception. The product of matrices, the contraction of indices, and a product table written in components all have a sum inside. The triangle-loop product also adds the product of 3 factors over the indices with the same weight. **Making the sum of products an exception was the mistake.** [Hypothesis]

---

## 4. Hypothesis 1: why the two theories are highly accurate in the locally flat regime

**Hypothesis 1**  General relativity and the standard theory hold with extremely high accuracy in the locally flat regime because both of them read, using the sum, the conjugate and normalization, on a self-consistent state where cross terms cancel. On that state, these operations drop nothing. What is dropped begins at second order (area). [Hypothesis. Needs verification]

Several expansions of different orders appear in this section: the distance in coordinates, the area of a closed path, the order of the derivative of the curvature, and the order of the loops of a quantum field. As mathematics they are not the same order. The hypothesis of this paper is that behind them there is a common structure: the mismatch of relations accumulates along a closed path. [Hypothesis]

### 4.1 What is dropped begins at second order

The same thing happens in two separate systems (Figure 4).

**Normalization**. For $w = \varphi + i\theta$,

$$
\left|\cosh\tfrac{w}{2}\right|^2 + \left|\sinh\tfrac{w}{2}\right|^2 = \cosh\varphi, \qquad
\left|\cosh\tfrac{w}{2}\right|^2 - \left|\sinh\tfrac{w}{2}\right|^2 = \cos\theta
$$

holds. [Identity] The sum of the squares taken with the conjugate is not 1 but $\cosh\varphi$, and $\varphi$ is the logarithm of the ratio of magnitudes (the ratio of the magnitudes of the 2 exponential functions $e^{\pm w/2}$ that make up $\cosh$ and $\sinh$; $\varphi = \ln\,(|e^{w/2}| / |e^{-w/2}|)$). To make it look like a probability, one divides by $\cosh\varphi$. The one dimension dropped by that division is $\varphi$ (Section 4.4 of [CRev]). On the section $\varphi = 0$, the sum is 1 without dividing, and normalization drops nothing. While $\varphi$ is small,

$$
\cosh\varphi - 1 = \frac{\varphi^2}{2} + \cdots
$$

so the divisor $\cosh\varphi$ moves away from 1 only from second order in $\varphi$. Around the section $\varphi = 0$, normalization does not change the value that is read at first order. This is what this paper means by "what normalization drops begins at second order". The degree of freedom $\varphi$ itself can no longer be read once the division is made.

General normalization is not like this. If a vector is divided by its own length, the degree of freedom of magnitude is lost at first order. What is said here is that around the section where cross terms cancel ($\varphi = 0$), the divisor moves away from 1 only at second order. The question becomes why, on a self-consistent state, the change of magnitude is suppressed to second order.

**Curvature**. Put a geodesic square with side length $s$ on a sphere of radius $R$. The side length itself is not distorted. The angle $\theta$ at a vertex is given by $\cos\theta = -\tan^2(s/2R)$, and

$$
\theta - \frac{\pi}{2} = \frac{1}{4}\left(\frac{s}{R}\right)^2 + \cdots
$$

holds ([P0]). [Identity] For $s = 1$, it is $91.62°$ at $R = 3$ and $107.36°$ at $R = 1$. As long as one reads along a single axis, the curvature has exactly no effect. It takes effect where 2 or more axes are coupled, that is, from areas on.

![Figure 4](figures_for_the_thought_experiment_paper_claims_panel_timeline_of_7_threads_same_triple_second_order_loss_and_17_goals_from_formulas_and_tables_written_first_v1_20261228/figures/figure_4_what_is_dropped_begins_at_second_order_cosh_minus_1_and_angle_of_the_geodesic_square_en.png)

**Figure 4**  The quantity that normalization drops, $\cosh\varphi - 1$, and the deviation of the vertex angle of the geodesic square, $\theta - \pi/2$. Both have slope 2 and have no first-order term. The points are the 2 values of Figure C of [P0].

That the two quantities begin at second order is itself a known property. The former is because the function is even; the latter is because, in a local inertial frame, the connection can be removed but the curvature cannot. This paper does not derive this from self-consistency. The direction is the opposite. This property of a smooth manifold is itself read as a manifestation of reading on a closed state [QCrys]. [Hypothesis]

That the orders are the same does not mean that $\varphi$ and $s/R$ are the same quantity. The clue is $x_{N+1} = iR$ of Section 3.1. If $s/R$ is multiplied by the imaginary unit, the deviation of the angle of the geodesic square changes sign, and the sphere goes over to the hyperboloid. Whether $\varphi$ and $s/R$ are the same quantity, carried into each other by this multiplication by the imaginary unit, and by which convention of readout the coefficients $1/2$ and $1/4$ correspond, are left as questions.

### 4.2 Correspondence with known facts

This structure of orders appears as it is in known physics.

- When gravity is treated as an effective field theory, the connection is first order in derivatives and the curvature is second order. The terms with the square of the curvature are small compared with the Einstein term at low energy, and experiment bounds their coefficients only to $10^{74}$ or less [Donoghue]. Einstein gravity is finite at 1 loop if there is no matter, but when it is coupled to matter it already diverges at 1 loop [tHV]. Without matter, too, it diverges at 2 loops [GS]. At first order it is extremely accurate, and the problems begin at higher order. [Known]
- The complete description of electromagnetism is neither the field strength nor the potential, but the non-integrable phase factor along a closed path [WuYang] [AB]. Lattice gauge theory writes the action as a sum of products around closed paths (plaquettes), and the interior edges cancel [Wilson]. In Regge's method, the inside of each simplex is flat, and the curvature appears only in the deficit angle of the gluing [Regge]. Holonomy is generated by curvature [AS]. Physics appears on closed paths, and the interior of the path cancels. [Known]

The author's reading is this. The two theories are written on the place where an equally spaced gauge holds, that is, where cross terms cancel. That an equally spaced gauge (a scale with equal divisions) holds means that, as long as one reads along one direction, a scale with equal divisions holds exactly, not approximately. The scale is marked by the length along the line. On one line, however the space is curved, this scale can be made equally spaced. Curvature does not appear inside one line. A great circle of a sphere is a straight line to those who live on it. Only when an area is swept does a remainder of the curvature appear in the cross terms (the geodesic square of Section 4.1). Of the sum, the conjugate and normalization, what general relativity, a classical theory, uses is the sum (the quadratic form of the line element). The conjugate and normalization, and the renormalization and the Wick rotation described next, are operations on the side of quantum theory. When Hypothesis 1 and the abstract write "the sum, the conjugate and normalization" and "such as renormalization" side by side, they speak of the two theories taken together. General relativity does not drop the second-order curvature. It holds it as it is, as the curvature tensor. Taking the sum, multiplying by the conjugate and normalizing there loses things only from second order, and loses nothing at first order. What was lost from second order on is put back as renormalization, and the dropped $i$ is put back by the Wick rotation. In the standard definitions, renormalization is a framework that redefines the relation between the bare parameters and the observables, and the Wick rotation is an analytic continuation. Reading them as "operations that put back what was dropped" is the reading of this paper. Because what was dropped is put back once more, the theories hold with high accuracy. It is not that gauge fields are unnecessary. Closed paths and the locally flat regime are the point. [Hypothesis]

### 4.3 Preserving the norm and preserving the cancellation

Hypothesis 1 is also a claim about "what must be preserved in order to read correctly". What standard theories preserve is the Hermitian norm $\sum |x_n|^2$. The cancellation that this paper speaks of concerns the complex symmetric quadratic form $\sum x_n^2$. The two are different things.

For a perturbation $\delta\Psi = \varepsilon K \Psi$, the change of the closure $C = \Psi^{\mathsf T}\Psi$ is $\delta C = 2\varepsilon\, \Psi^{\mathsf T} K_{\mathrm{sym}} \Psi + O(\varepsilon^2)$. The closure is preserved for all states only when $K^{\mathsf T} = -K$ (Section 4 of [TwoLayer]). The operation that puts a potential into the state as a phase, $K = i\,\mathrm{diag}(V)$, is anti-Hermitian and so preserves the norm, but it is symmetric and so breaks the closure at first order. What breaks it is a $V$ that differs from component to component. If $V$ is the same for all components, the whole state is only multiplied by one phase, and $\Psi^{\mathsf T}\Psi = 0$ is preserved. What breaks the zero closure is the difference of potentials. [Identity] In the numerical values of [TwoLayer], with amplitude $10^{-3}$ and 200 steps, the closure was broken by 31 % in relative terms. [History]

The norm is preserved, and yet the cancellation of the cross terms is broken. How it is broken cannot be seen from the norm. Within standard theories, the operation that puts the potential on the side of the state has this form. [Hypothesis]

From this, one cannot immediately say that standard theories drop the information of gravity. What can be said goes only this far: there is a dynamics that preserves a constraint different from unitarity. Identifying the breaking of that constraint with the distortion of spacetime is the hypothesis of Section 5.2.

---

## 5. Hypothesis 2: why they cannot be unified

**Hypothesis 2**  The two theories cannot be unified because the form of the update of the state, in the place where cross terms do not cancel, has not been written yet. The self-consistent place where cross terms cancel is the place that is read correctly, and at the same time the place where nothing happens. [Hypothesis. Needs verification]

### 5.1 Where the reading is correct, nothing happens

Here "nothing happens" does not mean that the state stands still. The phase keeps rotating. With a real antisymmetric generator, the state can be rotated as much as one likes while zero closure is kept. What is said is that, on a self-consistent state (an eigenmode of the generator that the state itself makes), no new distinguishable event appears on the side of the conserved readout. This does not follow from zero closure alone. For example, when $z = (1,\ i,\ 0,\ 0)$ is rotated between the 1st and the 3rd components, $z = (\cos\Omega t,\ i,\ \sin\Omega t,\ 0)$ keeps zero closure, but $a_n^2 + b_n^2$ of each component changes. [Identity] "Nothing happens" is not a property of the state. It is a property of which readout shows no change. The scattering and decay that the standard theory writes are events on the side of the readout.

In the author's past systems, every exactly closed state only had its phase rotate or its shape repeat. [History]

- If only conserved quantities are read, the angle freezes (Section 4 of [TwoGr]).
- An exact self-consistent state only has its phase rotate. A crowd that only satisfies zero closure does not expand. Only a wave that is self-consistent and also in an unstable balance develops [Exp] [Infl]. What grows then is not the exact state itself but a slight deviation from the exact state (the rise came from the residual of the parent and from rounding).
- A complete lock makes nothing happen. What has meaning is the place that is near but does not coincide, and does not lock completely [TE14].
- In the triangle-loop product, a state in which the sum collapses to one term can be written with a fixed length, but within the range that was followed, its shape repeats or everything becomes 0 [NumExp]. The destination in which everything becomes 0 does not fall under the "nothing happens" meant here (Section 6.2).

This paper reads these as one fact. **"The sum is right in the self-consistent place" and "nothing happens in the self-consistent place" point to the same place.** The conserved readout ($a^2 + b^2$) is exact, and nothing happens there. Everything that happens is on the side of the cross term. [Hypothesis]

The two theories are highly accurate because they stand on the conserved readout. They cannot be unified because the form of the update on the side of the cross term has not been written. Section 17 of the paper of November 20 [YM] wrote: "the concrete form of an update that is made only of products of states, without taking a sum and normalizing, has not been written yet." That is today's position.

### 5.2 Gravity is on the side that is dropped

On October 15, the author wrote that the interference term and the amplitude hold the effect of gravity and the distortion of spacetime, and that because they are dropped, the divergence has to be put back later by renormalization [UH].

The result that including gravity suppresses the divergence of the self-energy appeared early. The classical self-energy of a point charge becomes finite when it is calculated with the gravity of general relativity included [ADM]. There was also a proposal that including the effect of gravity in quantum electrodynamics suppresses the ultraviolet divergence [ISS]. It did not become the mainstream because the remaining mass did not match the mass of the electron, because the divergence became worse when gravity was quantized and expanded in perturbation, and because renormalization succeeded and was justified by effective field theory [Weinberg]. [Known]

In the author's reading, the problem is not that nobody noticed that the effect of gravity was being dropped. It is that gravity was added from outside the cancellation, while the framework of continuous spacetime and point particles was kept. The problem appears when the partner of the cancellation is removed and only a part is treated (the point approximation), when a term that is not cancelled is added from outside, and when the magnitude is dropped by dividing (normalization). [Hypothesis]

### 5.3 The layer where values are determined

The reason why the 13th and later goals are not in sight is also here. The paper of October 12 [TE14] separated two layers. What holds exactly is the layer of the framework $\sum x^2 = 0$ ($x$ is complex; if all are real there is only the trivial solution; if one component is imaginary, as in $x_{N+1} = iR$ of Section 3.1, the rest may be real). This layer does not choose values. Zero itself has no information, and the information is in which axis carries the value. This is the "breakdown" of Section 3.4. Values are determined in the place where the symmetries that choose integers are near but do not coincide, and do not lock completely. A constant is an effective quantity obtained by reading that history. [History. The central hypothesis of [TE14]]

Both the fine-structure constant and the mass ratios are quantities that come from the dynamics of the place where the cancellation is not complete. The form of that dynamics does not exist yet. Hypothesis 2 and the fact that the 13th and later goals are not in sight are one and the same lack. [Hypothesis]

---

## 6. Hypothesis 3: why the triangle-loop product did not work

**Hypothesis 3**  The triangle-loop product did not work not because of the core (the action is determined by the state itself) but because of the form of the operation. The form of the operation means fixing the roles of the indices, joining products of 3 factors by a sum, and fixing the order of the product from outside. [Hypothesis. Needs verification]

### 6.1 What the numerical experiments showed

Of the numerical experiments of December 22 to 28 [NumExp], what was checked with calculations without rounding and with the rebuilt engine is as follows. The numbers are those of [NumExp].

"The sum collapses to one term" means that the result of the sum again falls into the numbers of the multiplicative form fixed in advance (for example $i^a (1+i)^n$ and 0). It does not mean that it can be added as a number.

- In the 2×2×2 array, all states that can be written with exponents alone (the value of a cell is $i^a (1+i)^n$) were counted (16.77 million cases and 64 million cases). The former is $8^8$ cases: all 8 cells take the 8 values with $a = 0$ to 3 and $n = 0, 1$. The latter is $20^6$ cases: 2 cells are fixed to 1, and each of the other 6 cells takes the 20 values with $a = 0$ to 3 and $n = -2$ to 2 (Section 6.2 of [NumExp]). For most of them, the sum can no longer be written with exponents alone at step 1 (98.6 % on the side of the 16.77 million cases). The period of the shape of the states that could be followed up to step 40 was only 1 or 2. For the others, either all cells became 0, or the ratio of magnitudes between cells exceeded $2^{30}$ at step 3 or 4 (following was stopped there).
- For an initial value in which the sum collapses to one term, the mantissa stayed at 1 bit for 1,000 steps, and the shape only repeated. In the 7 runs with complex numbers, there were only 1 or 2 kinds of shape, and what changes is only one number that multiplies the whole.
- When a seed in the real part is put into one of them, the longest mantissa becomes 1, 17, 39, 125, 367 bits, about 3 times at every step (a run whose precision was set to 576 bits; this precision is used up at step 5, and the values after that contain rounding). In the integer calculation without rounding for another initial value (the product table with a seed for $N = 8$), it also increases as 14, 43, 130, 393 bits, and becomes 2.58 million bits at step 11.
- What first makes a number that cannot be written as one term is the sum. What then makes the length 3 times is the multiplication of 3 factors.

### 6.2 The reading of this paper

"The sum collapses to one term" corresponds, inside the triangle-loop product, to "a state where cross terms cancel". There the sum breaks nothing, and the state can be written with a fixed length. And nothing happens. The same thing as in Section 5.1 came out as numbers of calculations without rounding. [Hypothesis] However, the destination in which all cells become 0 is a separate matter, and it is separated below in this section.

The enumeration of 2×2×2 is the result of trying "to write the update with exponents and phases alone" inside the form of the triangle-loop product. Inside that form, the states that can be written with exponents and phases alone only repeated or became all 0, within the range that was followed. What lies beyond the states for which following was stopped where the ratio of magnitudes exceeded $2^{30}$ (8,576 and 1,692 states) has not been seen. A sum is needed to make a new relation, and when the sum no longer collapses, the product of 3 factors makes the length 3 times at every step. What is bad is neither the sum itself nor the product itself. **It is the pair of a sum that does not collapse and a product of 3 factors.** [Hypothesis]

This wall is not specific to the form of the indices of the triangle-loop product. Take a multiplicative group generated by a finite number of numbers inside a field of characteristic 0 such as the complex numbers. The tuples in it that satisfy $a_1 x_1 + \cdots + a_n x_n = 1$ are finite in number, apart from those in which a partial sum becomes 0 [ESS] (for the case of 2 terms, [BS]). [Known] Applied to the enumeration of 2×2×2, the sum of numbers made of $i$ and $1 + i$ falls again into one term of the same form only for the finite number of solutions that the theorem counts (those multiplied as a whole by the same number are counted as the same) or in the case that the theorem leaves out of the count, in which partial sums cancel. The former contains cases such as $1 + 1 = -i\,(1+i)^2$, in which terms of the same direction pile up into one term without any cancellation. That most of them can no longer be written at step 1, and that those that stay writable are the states that cancel, has the shape of this theorem. [Hypothesis. [ESS] is not a theorem about the triangle-loop product. The calculation of fitting each of the contraction formulas to the equation of the theorem and comparing it with the enumeration has not been done]

Therefore, as long as the state is written inside the complex numbers with the exponents of a finite number of generators, if a sum that adds the components of the state remains in the update, it stops at the same place even if the form of the indices is changed. The situation is different in a finite field (Section 8.2). The center of "the form of the operation" in Hypothesis 3 is that a sum remains in the update. The roles of the indices and the order of the product are doubted separately, from the side of anonymity (Section 6.3). [Hypothesis]

The relation between "collapses to one term" and zero closure is seen in detail in the initial value in which the phases of the plates are given by a quadratic expression (the record of December 26 in [NumExp]). In this initial value, where the plates commute, one step is to multiply all plates by $S = \sum_p M_p^2$. The $S$ of the next step becomes $S^3$. The action is nothing other than the sum of the squares of the state. The 1,024 ways of placing the plates divide into three.

| $S$ | Number of cases | Destination |
|---|---|---|
| $S = 0$ | 200 | The sum of squares cancels completely. The action becomes 0, and all values of the next step become 0 |
| One-term form $i^a (1+i)^n C^s$ | 408 | The sum collapses to one term. In the 2 runs that were made, the shape repeated |
| Others | 416 | Does not collapse to one term |

This is the same division as the three destinations of Section 6.1. [Numbers checked against the run records]

Therefore, inside the triangle-loop product, the state in which the sum of squares becomes completely 0 and the state in which the sum collapses to one term are not the same cancellation. In the former, the action itself becomes 0, and all values become 0 at the next step. This does not fall under the "nothing happens" of Section 5.1 (the phase keeps rotating, and no new event appears in the conserved readout). This is because all the readouts change. Here is the difference between the two systems. In the relational-wave system, zero closure and continuing to rotate are compatible (Section 3.1). In this initial value of the triangle-loop product, the action is the sum of squares itself, so the action vanishes when zero closure is reached. In this family of initial values where the plates commute, the triangle-loop product cannot have a state that keeps rotating while staying in zero closure. This is one concrete ground for Hypothesis 3. The latter can contain two cases: the case in which partial sums cancel and one term remains (the side that [ESS] leaves out of the count), and the case in which terms of the same direction pile up into one term without cancellation (the side of the finite number that [ESS] counts). The 408 cases have not been divided into these two. What this section matches to "a state where cross terms cancel" is the latter (the state in which the sum collapses to one term). Whether the case that becomes one term without cancellation may also be matched to it is left as a question. [Hypothesis]

What the numerical experiments showed is a property of the triangle-loop product. It is not direct evidence about the problem of the unification of the two theories. What connects it to Hypothesis 1 and Hypothesis 2 is the reading of this paper.

The triangle-loop product adds over the indices with the same weight. On a state where cross terms cancel, that sum is accurate. In a state where the cancellation has broken down, a sum of products that adds with the same weight treats things that do not cancel as things that cancel. To the question of Section 1.3, namely whether the locally flat approximation had slipped into the triangle-loop product and the operation of the sum of products itself, the answer of this paper is: it had. [Hypothesis]

### 6.3 The core remains

[TE4] of September 23 extended the fixed action to an action determined by the state, $X_{n+1} = S_n X_n$, $S_n = \mathcal S(\mathcal R_n)$. However, the form of the function $\mathcal S$ was given from the known formula of gravity. The paper itself states that it does not derive general relativity. Its closing was "whether $\mathcal S(\mathcal R)$ itself can be derived from a still smaller number of relational invariants". [History]

The triangle-loop product answered this question with "the action is the state itself". This answer is kept. What is kept is: not giving the action and the rule of the update from outside, anonymity, and the idea that distance = viewing angle of a triangle = coupling coefficient.

What is doubted is the index slots specific to the triangle-loop product, the contraction of the triangle, and the order of the product fixed from outside. That the names of the indices can be exchanged and that the roles of the indices have no privilege are not the same. If the positions and roles of the indices and the way of coupling are fixed from outside, anonymity in the strong sense is not satisfied. That there is a rule is not in itself the violation. The problem is that the necessity of fixing that rule is not derived from the relations inside the state. A new system of operations also needs rules.

---

## 7. What to reconsider

With the hypotheses in place, five things that have been taken as premises so far are made objects of reconsideration.

1. **Sum of products**. The product of matrices, the contraction of indices, bilinear forms, and a product table written in components all have a sum inside. They are not treated as "a product, therefore not a sum". When a new system of operations is considered, whether a sum of products has entered is checked first.
2. **The roles of the indices**. Placing index slots first is not taken as necessary. The collection of states is seen not as $N$ independent states lined up but as one huge finite array. The view of $N$ states is a representation for reading that array in parts.
3. **The order of the product**. When products whose result changes with the order are lined up, giving the order from outside goes against anonymity. The quantity that decides the order must also come from the relations of the state.
4. **$U^n = I$**. That $n$ is finite is almost certain. But if $n$ is extremely large, it is indistinguishable from infinity. Whether $I$ means returning completely to the original or a metastable self-consistent state is not known at this stage.
5. **The reading of the cross term**. The cross term can be read as a conserved quantity such as mass or charge, and can also be read like a local clock. Which is right is not known. The reading of August 2 (charge) and the reading of October 15 (mass, the beat against the pinned phase) are kept side by side.

The quaternions and the octonions are also not put into the axioms from the start. What exists first is states that have components, and their interaction. Whether that interaction requires, as a result, a structure that looks like the quaternions or the octonions is made an object of study.

---

## 8. Direction from here

This is the main body of this paper.

### 8.1 What is kept, and the principles that are set

- The action and the rule of update are not given from outside. They are determined by the relations of the state itself.
- Anonymity. Things that are indistinguishable are the same thing. Choosing the initial values and $N$ is not a violation of anonymity. A violation is to give the state, from outside, special names, roles or rules of connection.
- Distance is the viewing angle of a triangle, and the viewing angle is the coupling coefficient.
- Sums and division are not brought in. The sum of products is not made an exception.

The sum meant here is the sum that superposes the components of a state, and the division is the division of normalization. What is forbidden is their use in the update of the state and in the place where the coupling coefficients are made. Addition of exponents with exponents, and of phases with phases, is the product itself, so it is not forbidden. The phase equal to the enclosed area that appears in Section 8.2 is a difference of products of exponents (of the form $a_1 b_2 - b_1 a_2$). It is not a sum that superposes the components of a state, but it is stated here explicitly that a product and a difference appear in the layer of exponents. Subtraction for checks and diagnostics is also a separate matter.

### 8.2 Direction 1: make the cancellation an event on the readout side, and write the update with exponents and phases alone

What is searched for is a system of operations, built from the calculation of exponents and from products, that replaces the sum of products. [Hypothesis]

If numbers are held as exponents, a product becomes an addition of exponents, and it is exact. Only the sum changes the form. This is a known fact. It is known as the method of calculation that holds numbers as logarithms [KR], and as the limit in which one sets $u = h \ln x$, maps the sum to $h \ln(e^{u/h} + e^{v/h})$ and the product to $u + v$, and the sum becomes the operation "take the larger one" as $h \to 0$ [Litvinov]. [Known]

The clue is already in the author's papers. The action of [TE4] is

$$
S_n = R(\theta_{n+1}) \begin{pmatrix} \rho_n & 0 \\ 0 & \rho_n^{-1} \end{pmatrix} R(-\theta_n), \qquad \det S_n = 1
$$

and it is built only from rotations and from the stretching and shrinking of a pair of reciprocals. The update is written only with the phase $\theta$ and the logarithm of the ratio of magnitudes $\ln\rho$. Moreover, while the area is conserved inside, a shift of the periapsis and a shrinking appear in the orbit that is read out. The conservation inside and the change that appears in the readout are in different layers. [History]

The phase factor of a closed path has the same form. The product of the phase factors along a closed path can be made with products alone. On an edge inside the path, a factor and its reciprocal factor are multiplied and become 1. Here the cancellation happens by a product, not by a sum. Seen on the side of exponents, it is an addition of phases [WuYang] [Wilson]. [Known]

There is one question that Direction 1 must answer. **What carries the role that the sum carried, the role of making new relations, without increasing the length needed to write the state?** As in Section 6.2, within the form of the triangle-loop product, the update with exponents and phases alone only repeated, in the range that was followed. Therefore something must be added to the update with exponents and phases alone. The view of this paper is to put it not on the side of the update of the state but on the side of the readout. Whether the cross terms cancel is not an event that happens to the state. It is an event that happens within the resolution of the side that reads. Whether something exists or not is replaced by whether it is visible or not. [Hypothesis]

If the method of readout and the resolution are chosen from outside, the arbitrariness only moves to the readout side. The readout must also be determined by the relations between states. Without a counterpart, there is no readout. [Hypothesis]

The known candidates and the known walls are listed.

- **Read a finite $h$ as the resolution**. The sum of [Litvinov], $h \ln(e^{u/h} + e^{v/h})$, becomes "take the larger one" as $h \to 0$, and the length does not increase. But the limit drops the smaller one completely. If a finite $h$ is read as the resolution, the smaller one is not absent. It is only invisible. [Hypothesis]
- **Make the sum a table lookup of exponents**. In a finite field, every nonzero element is a power of some element $g$, and one can write $1 + g^n = g^{Z(n)}$ [LN]. The sum becomes a table lookup of exponents, and the length of the state does not increase. Because the state is finite, it also follows that the $n$ of $U^n = I$ is finite. [Known] But a finite field has no order of larger and smaller, so how to set the resolution becomes a separate question.
- **Multiply the phase by an integer**. Even without a sum, a map that multiplies the phase by an integer can make the period long. If the angle is a rational multiple of one turn, the period is finite and is determined by the degree of the map and the denominator of the angle. If the denominator is large, it is extremely long. [Known] An angle that is an irrational multiple does not repeat, but the length needed to write it exactly is not finite, so it cannot be used in the sense of Section 8.6. The triangle-loop product is of the third degree, so it multiplies the phase by 3 (the $S \to S^3$ of Section 6.2). In the enumeration of 2×2×2 and in the 7 runs of the complex numbers, the phases were multiples of 45°. On the division into 8 equal parts, $3^2 \equiv 1 \pmod 8$, so multiplying by 3 twice returns to the start. That the period of the shape was only 1 or 2 agrees with this number. The period of the phase that multiplies the whole is a separate matter, and in the 7 runs of [NumExp] it was 1, 2, 4 and 8. [NumExp] writes the rule of the exponents as $n' = 3n + c$ ($c$ is a constant of each run). However, this rule alone does not explain the periods. When $n' = 3n + c$ is repeated on the division into 8 equal parts, it always returns to the start in 4 steps, so the period is one of 1, 2 and 4, and 8 does not appear. Also, 2 runs with the same $c = 2$ have different periods, 4 and 1. The number that multiplies the whole also has a factor $i^a$, and in some runs the shape goes back and forth between 2 kinds. Where the period 8 comes from has not been checked in this paper. [Hypothesis. The calculation that compares this with the enumeration has not been done] This is the smallest example of "$n$ is finite, but if it is extremely large it is indistinguishable from infinity" (Section 7).
- **A product whose result changes with the order**. Addition of exponents is plain addition only when the product commutes. When it does not commute, a commutator is added, as in $\log(e^A e^B) = A + B + \tfrac12 [A, B] + \cdots$ [Hall]. The exchange of the order produces a pair of two directions, that is, a surface. [Known] The role of making new relations can be carried here. Direction 1 and Direction 2 are not separate directions. [Hypothesis] But the commutator $AB - BA$ is a sum of products if it is a matrix, and the pitfall of Section 8.3 applies here too. When the commutator commutes with all elements, the series stops at $\tfrac12 [A, B]$, and the exchange of the order becomes one phase [Hall]. In this case the product can be written with the addition of exponents and a phase equal to the enclosed area alone, and no sum of components appears. The pair of the operation that shifts the phase and the operation that shifts the position is an example. [Known] The limit of this case is clear. The phase of the exchange is the enclosed area multiplied by one number that is the same everywhere. The phase per area, that is, the curvature, is uniform. [Known] The curvature meant here is the curvature of the phase (the operation of shifting the position in a uniform magnetic field is an example). It is not the uniform curvature of the space itself, like the sphere of Section 4.1. For the rotations of a sphere, the commutators do not vanish however many times they are nested, and the series does not stop. [Known] If the curvature changes with place or state, the commutator does not commute with all elements, and the series does not stop at the second order. But it is not always the case that it does not stop. Every term of the series is made of nested commutators [Hall]. When nesting the commutator a fixed number of times always gives zero, the series stops at that order. When it stops at the third order, the curvature is not uniform and changes in proportion to the position. Even so, no sum of components appears. [Known] Therefore the case of uniform curvature is the first rung of a ladder. The range that can be written without a sum of components is the range where the series stops at a finite order, and the rungs count at which order one leaves the locally flat regime. This corresponds, from the side of the operation, to "what is dropped starts at the second order" of Hypothesis 1, and to the boundary that Hypothesis 1 and Hypothesis 2 speak of (the place that can be read in the locally flat regime, and what lies beyond it). The question of Direction 1 here takes this form: can the number that multiplies the phase of the exchange be made something determined by the relations between states, not a constant set from outside? [Hypothesis]

When the state is held with exponents and phases, two things must be decided. Whether the phase is taken to be the same after one turn, or the winding number is held as an integer. And how zero is represented. In exponents it becomes $-\infty$. In the framework of [Litvinov], this $-\infty$ is the zero element of the sum, and zero is not a special case but has a seat inside the operations.

### 8.3 Direction 2: handle a product whose result changes with the order without opening it into components

What decides the order is the coupling coefficient. The viewing angle between states is the coupling coefficient, and a relation with larger influence has a larger viewing angle. That viewing angle decides the relation of priority of the actions. There is no need to bring in another quantity from outside for the order. [Hypothesis] How to define the viewing angle without the sum that adds the components of the state and without the division of normalization has not yet been written as a formula. The usual definition of an angle uses an inner product and a division by lengths. This is the first question that Direction 2 must answer.

Counterparts with equal viewing angles are indistinguishable in that relation. Therefore there is also no need for a person to give a seating order to counterparts with equal viewing angles. Whether things can be distinguished is not judged by an outside observer. It is contained in the structure of the relations. [Hypothesis]

The coupling coefficient does not need to be one number. It can be a table made of several coefficients, such as emission and absorption, or exchange and non-exchange. From here one can doubt the very idea of "the order of the product", and think that the table of the product is generated from the whole of the relations of the states.

The two are different designs. One makes the order from the viewing angles. The other does not use an order, and makes the structure of the action from all the relations at once. The author's thinking has moved to the latter. The former is also kept as a candidate.

But there is a pitfall here. A table of the product written in components becomes a sum of products as it is, if it has values off the diagonal. If one says the sum of products is given up and then uses a huge product table, one is back at the start. Therefore Direction 2 is restated as: to make the operation itself that does not need to be expanded into a sum of components. If the symbols are only bundled and the inside is not looked at, the sum of products remains. The products of quaternions and octonions are also sums of products when expanded into components. [Hypothesis]

Examples of non-commuting products in which no sum of components appears already exist. For the 8 units of the quaternions and the 16 units of the octonions, the product of two units is again one unit. In [NumExp], the octonion initial values for which the sum collapses to one term stayed at a mantissa of 1 bit for 1,000 steps. This is due to this property and to the placement in which the sum collapses to one term (a table of real numbers that commute with each other). It is not enough that the product of two units is a unit. When a seed was put in 1 cell of the same initial values, the mantissa reached 576 bits, the precision of the run, at step 5. The plates of Section 6.2 are of the same kind. The limit is also clear. These are finite groups (the 16 units of the octonions are not a group but a loop, because associativity does not hold), so by themselves they only repeat, and they do not have a continuous viewing angle. [Known, and its limit]

### 8.4 Direction 3: build up from small gates

The basic system is this: there is one huge finite array of real numbers (following Direction 1, the real numbers in the array are exponents and phases), and that array updates itself deterministically by the product with itself. As a concept it can be written $X_{n+1} = \Phi(X_n, X_n)$. The concrete $\Phi$ is not yet decided.

A huge system is not made at once. The behavior of the smallest gate is examined, the coupling coefficients between gates are put in a form that the state itself decides, and this is built up. In systems of small $N$, the behavior is examined, including results that look scattered, and from there the structure of the product, the viewing angles and the coupling coefficients that are needed are extracted. Properties that correspond to the inner product, the norm, conservation laws and unitarity are not built in from the start. Whether they appear from the self-update is examined.

### 8.5 Direction 4: toward the 13th goal and after

Goals 13 to 15 are the dynamics of "the layer where the values are determined" of Section 5.3. What is searched for is not a completely locked state. It is a combination that is near but does not coincide, and does not lock completely. The system of operations obtained in Directions 1 to 3 must be able to handle, in the same way of writing, the place where the cancellation is complete (the place where nothing happens) and the place where the cancellation is slightly broken (the place where something happens). Only when that is possible can the values of the constants be asked as the readout of that boundary.

### 8.6 What would make the author revise this direction

The conditions for revision are separated for each hypothesis and direction.

| Claim | Condition for revision |
|---|---|
| The sum that adds the components of a state prevents exactness and development from holding together (Hypothesis 3) | With the sum of products kept, the state can go on being written at a fixed length, and a development that is not a short repetition is obtained |
| Fixing the roles of the indices does not satisfy anonymity in the strong sense (Hypothesis 3) | That fixing is derived as a necessity from the relations inside the state |
| Combine the update with exponents and phases alone with the cancellation on the readout side (Direction 1) | Even when all candidates of small $N$ are counted, only short repetitions are obtained |
| The viewing angle decides the coupling and the order (Direction 2) | The update is not determined unless counterparts with the same viewing angle are treated as distinct |
| In a self-consistent place, no new event appears on the readout side (Hypothesis 2) | A new relation that can be distinguished is made while self-consistency is kept |

The first and the third are written out a little more.

- If a state whose cross terms do not cancel can go on being written at a fixed length with the sum of products kept, and a development that is not a short repetition is obtained, Hypothesis 3 is wrong. It would mean that the cause was not the form of the operation. The first place to look is what lies beyond the 8,576 and 1,692 states, in the enumeration of 2×2×2, whose following was stopped when the ratio of magnitudes exceeded $2^{30}$ [NumExp].
- If it is shown, by the enumeration of all of small $N$, that even when the update with exponents and phases alone is combined with the cancellation on the readout side, only short repetitions are obtained, like the period 1 or 2 seen in the enumeration of 2×2×2, Direction 1 is revised. If the length needed to write the state is finite, it always repeats at some time. What is asked is whether that period can become so long that, seen from the readout side, it is indistinguishable from infinity.

Here the length is the number of bits needed to write the state exactly, not the number of components. A number held as an exponent does not have a length that never grows, either. If the exponent advances by $n' = 3n + c$, the length needed to write the exponent grows by about 1.58 bits ($\log_2 3$) at every step. What this paper takes as the condition of failure is a growth in which the length is multiplied at every step. A growth in which a fixed amount is added at every step is distinguished from it. To keep the length exactly constant, the exponent has to be wound onto a finite ring (a phase that is the same after one turn, or the exponent of a finite field; Section 8.2). [Identity, and its reading] Even when the number of components is fixed, a rotation by an irrational angle does not repeat. What is asked is whether it can go on being written exactly.

---

## 9. Related ideas

The position of placing no background and reading from relations alone has precedents. A mechanics that treats both motion and time by relations alone [BB]. The view that a closed system is in a stationary state, and that the observed development can be written as a dependence on the reading of an internal clock [PW]. A quantum mechanics that gives up the idea of a state independent of the observer, and writes only the information that systems have about each other [Rovelli]. A construction that makes distance from correlations [CCM]. The view that places the state and the rule in one discrete system [tHooftCA]. Models that take a tensor with 3 indices as the basic variable [Sasakura91] [Sasakura12]. The idea that places spacetime as a discrete set that has only the causal order [BLMS]. [Known]

What this paper adds is not these frameworks, but one view. It is the view that the place where the sum works correctly and the place where development happens are the front and the back of the same self-consistent state.

The other is the following combination. The action is made from the state itself. Anonymity in the strong sense is required. The viewing angle between states is taken as the coupling coefficient. The sum of products is removed from the basic update. The cancellation is moved to the side of the readout. That the length needed to write the state exactly keeps growing is treated as the condition for the failure of the model. The work is built up from exact computations of small gates.

The idea of taking closed paths as the basic variables also exists already [RS]. There are also many attempts to read the structure of the standard theory from the product of octonions [Baez] [GG]. This paper differs in position from the latter in that it does not place the octonions among the axioms.

---

## 10. Conclusion

1. General relativity and the standard theory are exactly right. What is lacking is the way of understanding. [Hypothesis]
2. The sum (Σ) is right on self-consistent states where the cross terms cancel. $\sum z_n^2 = 0$ requires that the sum of the cross terms is zero. [Identity, and its reading]
3. The two theories are highly accurate in the locally flat regime because they read on that state. What the sum, the conjugate and the normalization drop begins at the 2nd order (area). [Hypothesis 1]
4. They cannot be unified because the form of the update at places where the cross terms do not cancel has not been written. The place that can be read correctly and the place where nothing happens are the same place. That the values of the constants have not come out is the same lack. [Hypothesis 2]
5. The triangle-loop product did not go well because of the form of the operation. Its center is that a sum that adds the components of the state remains in the update. The core is kept. Making the sum of products an exception was the mistake. [Hypothesis 3]
6. From now on, the cancellation is made an event on the side of the readout, and the search goes, starting from small gates, for a system of operations that writes the update with exponents and phases alone, and for an operation in which a product whose result changes with the order does not have to be expanded into a sum of components. [Direction]

This paper is not a finished theory. For 1 year, the author approached the same wall many times and started over. This paper puts where that wall is into one statement, and decides the direction in which to go next.

---

## References

### The author's papers (history and clues; cited after reading their main text again)

The DOIs are the latest versions on Zenodo.

- [CP1] "Geometric Formulation of 4-Dimensional Space via Central Projection" DOI 10.5281/zenodo.19427780
- [CP2] "Geometric Symmetries of Central Projection: Mathematical Foundations of the Multi-Axis Model" DOI 10.5281/zenodo.19434932
- [α2] "Chain Complex Structure on the 4D Hypercubic Lattice: Structural Correspondence between Kihara Cube-Packing and Wilson Lattice Gauge Theory (Paper 8, v2)" DOI 10.5281/zenodo.19881119
- [P0] "Paper 0: Distortion of the Geodesic Unit Cell in Positively-Curved Constant-Curvature Space — Exact Evaluation of Edge, Angle, Area, and Volume" DOI 10.5281/zenodo.21303433
- [CurvW] "Curvature Renormalization and Perfect-Reflection Stability by Curved Closed Stationary Waves" DOI 10.5281/zenodo.21332874
- [ZSS] "The Geometric Identity of the Zero-Square-Sum Constraint under Scale Invariance: Isotropic Cone, Projective Quadric, and Intrinsic Quantum Structure — An Expository Note" DOI 10.5281/zenodo.21495306
- [TwoGr] "Two-Grammar Decomposition of Interaction in an Anonymous Two-Channel Closed Wave System" DOI 10.5281/zenodo.21763996
- [Exp] "Geometric Rapid Expansion Is Specific to Unstable Self-Consistent Closures: Causal Discrimination of Onset Modes via Generic Zero-Closure Initial States" DOI 10.5281/zenodo.21798855
- [TwoLayer] "Two-Layer Separation of Waves and Fields — Unifying Gauge and Gravitational Fields via a Universal Field-Readout Function" DOI 10.5281/zenodo.21832257
- [4D] "Zero Closure Was Four-Dimensional: An Interpretive Note on the Geometry and Algebra of Sum x_n^2 = 0" DOI 10.5281/zenodo.21902806
- [Closure] "Symmetry Generation from Zero Closure, Finite Order, and Self-Consistent Geometry: The Single External Parameter N and the Remaining Tasks of Generalization and Dynamics" DOI 10.5281/zenodo.22028073
- [Infl] "Mechanism of Inflation-like Rapid Expansion in Self-Consistent Closed Relational-Wave Systems — Second Edition: Correction of Computational Conditions and Re-examination for N = 3–16" DOI 10.5281/zenodo.22176949
- [CClos] "Reading Relations, Loops, Flux, and Condensates from the Closure of Complex Numbers: A Minimal-Assumption Thought Experiment That Shaves Off Axiom Candidates" DOI 10.5281/zenodo.22841917
- [TE2] "The Second Thought Experiment: Deriving the Coulomb-Type Inverse-Square Force from a Product Readout and an Area Clock - Keeping Two Values and a Linear Law, Obtaining the Focus, Attraction, Repulsion and Neutrality, and Fixing What Two Values Cannot Write" DOI 10.5281/zenodo.22876596
- [TE4] "The Fourth Thought Experiment: From a Fixed Action $S$ to a State-Dependent Action $S_n$ - Can the Relativistic Gravitational Orbits Computed Externally in the Third Thought Experiment Be Regenerated from the Sequential Interaction $X_{n+1} = S_n X_n$?" DOI 10.5281/zenodo.22919788
- [TE14] "The Fourteenth Thought Experiment: Why Can Different Symmetries Never Be Fully Reconciled? - Non-commensurability, Pull-in and Metastability of Integer-Selecting Symmetries, and Readout along the Direction of Evolution" DOI 10.5281/zenodo.23315558
- [UH] "Reading Out Time, Space, Mass, Charge, Translational Velocity and Spin from the Relations and Interference of Complex Waves without a Background Spacetime: An Integrated Hypothesis in the Order of the Thought Experiment, from Residents of a Closed Circle to Residents of a Four-Dimensional Spherical Shell, and on to α, the Four-Dimensional Lattice and E8" DOI 10.5281/zenodo.23386447
- [QCrys] "Relational Readout of Quaternions and Crystallization as Inflation: Anonymity-Preserving Autonomous Structuring and Partial Projection" DOI 10.5281/zenodo.23523238
- [CRev] "Did We Understand Complex Numbers Correctly? Where the Amplitude Lives, the Imaginary Reading, and Attribution across ℂ → ℍ → 𝕆" (the Japanese title of the paper is "Summary of the open issues (2026-10-23)"; the title of the note article is "Did we understand complex numbers correctly?") DOI 10.5281/zenodo.23585437
- [YM] "Reading Out Yang–Mills and Dirac from the Product of Octonions — A Thought Experiment in the Reverse Direction: The Hypothesis That Action, Distance, and Coupling Are One Number —" DOI 10.5281/zenodo.24387754
- [R1] "Spontaneous Selection of Quaternionic and Octonionic Crystals, Cascade Melting, and Bimodal View-Angle Splitting under the Triangle-Loop Product on Cubic Arrays (Rapid Communication)" DOI 10.5281/zenodo.24614041
- [Hex] "Symmetry Required by Attraction: Saddle-Type Singularities of the Triangle-Loop Tensor Map and the Necessary Junction of Lie Theory, the Golden Field and the Octonions" DOI 10.5281/zenodo.25466554. Hexagon 2612.00191
- [Err] "Re-Verification of the 3D Cubic Triangle-Loop Product Without Per-Step Norm Normalization Using an Unlimited-Exponent Multiprecision Engine, and Erratum Audit of 33 Prior Papers" DOI 10.5281/zenodo.24886184
- [NumExp] "Numerical Experiments on the Triangle-Loop Product of a 3D Cubic Array: Normalization, Grains, Rotating Levels, Exact Complex States, Octonion Cells, Seed Confinement — Exactness and Development Did Not Go Together Within the Form of This Operation" v1.0 (2026-12-28). DOI 10.5281/zenodo.25706848 (Concept DOI 10.5281/zenodo.25706847). Also published on XSci (10.66977/xsci.2612.001t)

The papers given as the basis of Figure 5 are shown in Appendix B.

### External references

- [AB] Y. Aharonov, D. Bohm, "Significance of Electromagnetic Potentials in the Quantum Theory," Phys. Rev. 115, 485–491 (1959). DOI 10.1103/PhysRev.115.485
- [ADM] R. Arnowitt, S. Deser, C. W. Misner, "Gravitational-electromagnetic coupling and the classical self-energy problem," Phys. Rev. 120, 313–320 (1960).
- [AS] W. Ambrose, I. M. Singer, "A theorem on holonomy," Trans. Amer. Math. Soc. 75, 428–443 (1953). DOI 10.1090/S0002-9947-1953-0063739-1
- [Baez] J. C. Baez, "The Octonions," Bull. Amer. Math. Soc. 39, 145–205 (2002). DOI 10.1090/S0273-0979-01-00934-X
- [BB] J. B. Barbour, B. Bertotti, "Mach's principle and the structure of dynamical theories," Proc. R. Soc. Lond. A 382, 295–306 (1982). DOI 10.1098/rspa.1982.0102
- [BS] F. Beukers, H. P. Schlickewei, "The equation $x + y = 1$ in finitely generated groups," Acta Arith. 78, 189–199 (1996). DOI 10.4064/aa-78-2-189-199
- [CCM] C. Cao, S. M. Carroll, S. Michalakis, "Space from Hilbert space: Recovering geometry from bulk entanglement," Phys. Rev. D 95, 024031 (2017). DOI 10.1103/PhysRevD.95.024031
- [Donoghue] J. F. Donoghue, "General relativity as an effective field theory: The leading quantum corrections," Phys. Rev. D 50, 3874–3888 (1994). DOI 10.1103/PhysRevD.50.3874
- [ESS] J.-H. Evertse, H. P. Schlickewei, W. M. Schmidt, "Linear equations in variables which lie in a multiplicative group," Ann. of Math. 155, 807–836 (2002). DOI 10.2307/3062133
- [GG] M. Günaydin, F. Gürsey, "Quark structure and octonions," J. Math. Phys. 14, 1651–1667 (1973).
- [GS] M. H. Goroff, A. Sagnotti, "The ultraviolet behavior of Einstein gravity," Nucl. Phys. B 266, 709–736 (1986). DOI 10.1016/0550-3213(86)90193-8
- [Hall] B. C. Hall, *Lie Groups, Lie Algebras, and Representations: An Elementary Introduction*, 2nd ed. (Springer, 2015). DOI 10.1007/978-3-319-13467-3
- [ISS] C. J. Isham, A. Salam, J. Strathdee, "Infinity suppression in gravity-modified quantum electrodynamics," Phys. Rev. D 3, 1805–1817 (1971). DOI 10.1103/PhysRevD.3.1805
- [KR] N. G. Kingsbury, P. J. W. Rayner, "Digital filtering using logarithmic arithmetic," Electron. Lett. 7, 56–58 (1971). DOI 10.1049/el:19710039
- [Litvinov] G. L. Litvinov, "Maslov dequantization, idempotent and tropical mathematics: A brief introduction," J. Math. Sci. 140, 426–444 (2007). DOI 10.1007/s10958-007-0450-5. arXiv:math/0507014
- [LN] R. Lidl, H. Niederreiter, *Finite Fields*, 2nd ed. (Cambridge University Press, 1997). DOI 10.1017/CBO9780511525926
- [PW] D. N. Page, W. K. Wootters, "Evolution without evolution: Dynamics described by stationary observables," Phys. Rev. D 27, 2885–2892 (1983). DOI 10.1103/PhysRevD.27.2885
- [BLMS] L. Bombelli, J. Lee, D. Meyer, R. D. Sorkin, "Space-time as a causal set," Phys. Rev. Lett. 59, 521–524 (1987). DOI 10.1103/PhysRevLett.59.521
- [Regge] T. Regge, "General relativity without coordinates," Nuovo Cimento 19, 558–571 (1961). DOI 10.1007/BF02733251
- [Rovelli] C. Rovelli, "Relational quantum mechanics," Int. J. Theor. Phys. 35, 1637–1678 (1996). DOI 10.1007/BF02302261
- [RS] C. Rovelli, L. Smolin, "Loop space representation of quantum general relativity," Nucl. Phys. B 331, 80–152 (1990). DOI 10.1016/0550-3213(90)90019-A
- [Sasakura91] N. Sasakura, "Tensor model for gravity and orientability of manifold," Mod. Phys. Lett. A 6, 2613–2623 (1991). DOI 10.1142/S0217732391003055
- [Sasakura12] N. Sasakura, "Canonical tensor models with local time," Int. J. Mod. Phys. A 27, 1250020 (2012). DOI 10.1142/S0217751X12500200
- [tHooftCA] G. \'t Hooft, *The Cellular Automaton Interpretation of Quantum Mechanics* (Springer, 2016).
- [tHV] G. \'t Hooft, M. Veltman, "One-loop divergencies in the theory of gravitation," Ann. Inst. Henri Poincaré A 20, 69–94 (1974).
- [Weinberg] S. Weinberg, "Phenomenological Lagrangians," Physica A 96, 327–340 (1979). DOI 10.1016/0378-4371(79)90223-1
- [Wilson] K. G. Wilson, "Confinement of quarks," Phys. Rev. D 10, 2445–2459 (1974). DOI 10.1103/PhysRevD.10.2445
- [WuYang] T. T. Wu, C. N. Yang, "Concept of nonintegrable phase factors and global formulation of gauge fields," Phys. Rev. D 12, 3845–3857 (1975). DOI 10.1103/PhysRevD.12.3845

---

## Appendix A. Where the records and the figures are

The folder of this paper (`研究の道筋_note記事を新しい順に遡る_20261228/`) contains the following.

| File | Content |
|---|---|
| `思考経緯の一覧_note記事96本を新しい順に遡って読む_20261228.md` | The index made by reading the 96 note articles (2026-04-02 to 12-21) from the newest to the oldest. The source of Figure 2 |
| `確認記録_note記事が引く元の論文の本文を読んで導出の成否と当時の課題を整理_20261228.md` | The record of reading the main text of the papers that the articles cite, and of sorting out whether each derivation succeeded and which issues remained at the time. The source of Figure 5 |
| `検討記録_思考実験論文の本文の材料の過不足と_自己引用論文と外部引用論文の候補_20261228.md` | The candidates for citation, and the check of the bibliographic data and the relevant passages of the external references |
| `figures_for_the_thought_experiment_paper_…_v1_20261228/` | Figures 1 to 5. The definitions, the tables (tsv), the programs that write out the tables, the plotting programs, the run logs, and the list of SHA-256 values |
| `tools/`, `results/` | The correspondence between the articles and the DOIs, and the programs that fetched the bibliographic data and the abstracts of the external references, with their results |

The only computations done for this paper are the checks made before drawing the figures.

| Computation | Result |
|---|---|
| The sum of $z^2$ for $z = (2,1), (1,2), (2,-2)$ | The sum of the real parts is 0, the sum of the cross terms is 0, and the sum of $a^2 + b^2$ is 18 (exact in integers) |
| The angle at a vertex of a geodesic square with edge length 1 | $91.621710°$ at $R = 3$, and $107.364315°$ at $R = 1$. They agree to 2 decimal places with $91.62°$ and $107.36°$ in Figure C of [P0] |
| $\cosh\varphi - 1$ and $\varphi^2/2$; the deviation of the angle and $(s/R)^2/4$ | The range from $10^{-3}$ to 1 was drawn in Figure 4. The values are in the run logs |

Among the external references, the ones read as far as the relevant passages of the main text are [Donoghue] and [Litvinov]. For [WuYang], [AB], [BB], [PW], [Rovelli], [Sasakura91], [Sasakura12] and [KR], the content was checked in the abstract. For [AS], [GS], [tHV], [Weinberg], [RS], [BS], [ESS], [Hall] and [LN], the bibliographic data were checked, and they are cited only as sources of facts found in textbooks and reviews. [ADM], [ISS], [Wilson], [Regge], [Baez], [GG], [CCM] and [tHooftCA] were cited in the author's past papers, and are cited here to the same effect.

## Appendix B. The papers given as the basis of Figure 5

| Goal | Where the basis is |
|---|---|
| 1 | [TE2], [UH], [CRev] |
| 2, 3 | [Infl] |
| 4 | [UH] |
| 5 | [Hex], [YM] |
| 6 | The rapid communications that [Err] found valid, and the seed confinement of [NumExp] |
| 7 | [TE2], [TwoGr] |
| 8 | [P0], [CP2], [CRev], [YM], "Observation as Simultaneous Emission and Absorption: Deriving the Born Rule, Bell Correlations and the Tsirelson Bound from a Viewing-Angle Readout Rule" DOI 10.5281/zenodo.23857885 |
| 9 | "Emergence of Discrete Born-Type Weights in Iterated Two-Channel Exchange Systems: A Finite-Order Recurrence Law from Wave-Packet Localization Transfer, Metastable Two-State Dynamics, and Observation Selection" DOI 10.5281/zenodo.21422471, DOI 10.5281/zenodo.23857885 |
| 10 | DOI 10.5281/zenodo.23857885 |
| 11 | The 2 thought experiments on the double slit DOI 10.5281/zenodo.21035809, 10.5281/zenodo.21035831, "Realization of a Wave Packet Collapse Model in the Delay Circuit Model" DOI 10.5281/zenodo.19534355 |
| 12 | DOI 10.5281/zenodo.23857885, "The EPR Paradox Is Not a Paradox: A Supplement to "Observation as Simultaneous Emission and Absorption" — Reading the Position–Momentum Pair as a Closure Identity" DOI 10.5281/zenodo.23860606 |
| 13 | "A Geometric Identity for the Fine-Structure Constant: From the 4D Unit Ball Volume and its Cube-Packing Deficit (Paper 7, v3)" DOI 10.5281/zenodo.19876200, "Discovery of Finite-Order Resonance in Iterated Exchange Scattering: Identifying Sharp Peaks near Fine-Structure-Constant Inverse Values 137 and 128 with a Reproducible Wave-Packet Model" DOI 10.5281/zenodo.21421367, [TE14] |
| 14 | [UH] (only the mass sequence of the leptons) |
| 15 | The rapid communications that [Err] found valid |
| 16 | The seed confinement of [NumExp] (material) |
| 17 | — |

## Version history

- Draft 1 (2026-12-28): first draft.
- Draft 2 (2026-12-28): revised after three reviews (another conversation of Claude Code, Gemini, ChatGPT). The way the numbers of the numerical experiments are written, in 3 places. The distinction between zero closure, self-consistent, and complete lock. The correspondence between the layers of the cross terms and the arguments. The meaning of "nothing happens". The range in which the sum is forbidden. In Direction 1, the known candidates and the walls were listed side by side. The claims were not weakened.
- Draft 3 (2026-12-28): revised after the second reviews. From the points of Gemini's second review, the meaning of "repeat" in Section 8.6, the content of the array in Section 8.4, the correspondence between zero and the zero element of [Litvinov], and the order of the references were corrected. From the points of ChatGPT's second review, the content of the claim about the layers, the difference from normalization in general, the kinds of order, the definition of "collapses to one term", and the table of Section 8.6 were added. From the points of the second review by another conversation of Claude Code, the condition of [ESS], the pitfall that the commutator becomes a sum of products, and the difference between a state whose sum of squares is 0 and a state that collapses to one term (the table of Section 6.2) were added.
- Draft 4 (2026-12-28): revised after the points of the third review by another conversation of Claude Code. That the units of the octonions form not a group but a loop (Section 8.3). To the reason why the mantissa stayed at 1 bit, the placement by which the sum collapses was added (Section 8.3). The state whose sum of squares is 0 is no longer read as the strongest form of "nothing happens", and is written as a difference between the relational-wave system and the triangle-loop product (Section 6.2). That what grows in development is the deviation from the exact state (Section 5.1). The period of the overall phase (Section 8.2). The 2 misprints listed in Gemini's third review were not in the manuscript, so nothing was corrected for them. From the points of Gemini's third review, the statement that when the commutator commutes with all elements the curvature is limited to being uniform was added to Section 8.2.
- Draft 5 (2026-12-28): revised after the points of the fourth review by another conversation of Claude Code. In the paragraph on curvature in Section 8.2, the statement that between "uniform" and "does not stop" there are rungs where the series stops at a finite order was added. In Section 8.1, it was stated explicitly that the phase equal to the enclosed area is a difference of products of exponents. The XSci number was added to [NumExp].
- v1.0 (2026-12-28): draft 5 was made the public version. The DOI was entered, and the English version and the English figures were made. The content of the main text is the same as draft 5.
- v1.1 (2026-12-28): the file name of the Japanese version (md, tex, pdf) was shortened. The name of v1.0 was 283 bytes long and exceeded the limit of 255 bytes for one file name on Linux, so the repository could not be checked out on GitHub. Apart from the lines of date, version and Version DOI and this entry, the text is the same as v1.0.
- v1.2 (2026-12-28): the points raised by the 3 AI reviews of XSci (xPeerd, AI Review by XSci, Reviewer3) were checked against the text and against [NumExp], and the errors and the places where the explanation was not enough were corrected. The claims have not been weakened.
  - Section 3.2: the explanation of the identity was corrected. What is squared on the right side is $|z|^2$, and the identity holds whether or not $\sum z_n^2 = 0$.
  - Section 3.3: $a^2 + (ib)^2$ was written in row 1 of the table. In row 3, the quantity before squaring and the formula of the interference term were written, and that it is the square taken with the conjugate was written below the table. The condition for the interference term to vanish was made exact. That $\sum z_n = 0$ is needed to move to row 2 was written.
  - Section 3.4: it was stated that $\sum z_n = 0$ does not follow from the definition of self-consistency of Section 3.1 (the example $z = (1, i)$), and that it is the author's hypothesis.
  - Section 4.1: the ratio of which $\varphi$ is the logarithm was written as a formula.
  - Section 4.2: that gravity coupled to matter already diverges at 1 loop [tHV] was added. The meaning of "an equally spaced gauge" was written. It was written that, of the sum, the conjugate and normalization, what general relativity as a classical theory uses is the sum, and that the others are operations on the side of quantum theory.
  - Section 4.3: it was added that a potential that is the same for all components does not break the zero closure, and that what breaks it is the difference of potentials.
  - Section 5.3: it was written that the $x$ of $\sum x^2 = 0$ is complex.
  - Sections 6.1 and 8.3: it was written that 576 bits is the precision set for the run.
  - Section 8.2: the explanation that the periods 1, 2, 4 and 8 of the phase of the whole are "because the constant $c$ is added" was wrong. $n' = 3n + c$ alone does not give the period 8. The explanation was withdrawn, and it was written that this has not been checked.
- Draft of v1.3 (2026-12-28; not yet published; the lines of date, version and Version DOI are still those of v1.2): the points raised by the 3 AI reviews of v2 on XSci (Zenodo v1.2) were checked against the text and against [NumExp], and the inconsistencies and the places where the explanation was not enough were corrected. The claims have not been weakened.
  - Section 3.1: that the generator is a real antisymmetric matrix and that $\omega \neq 0$ were written in the definition of self-consistency.
  - Section 3.3: it was written that the square taken with the conjugate itself has the interference term, and that it is dropped when the components are added and read one by one.
  - Section 4.1: the meaning of "what normalization drops begins at second order" was made exact (the divisor moves away from 1 from second order).
  - Section 4.2: it was written that the scale with equal divisions is marked by the length along the line, how the sentences added in v1.2 relate to the wording of Hypothesis 1 and the abstract, and that general relativity does not drop the second-order curvature.
  - Section 5.1: it was written that "nothing happens" is said of a self-consistent state and does not follow from zero closure alone (an example), and that the destination in which everything becomes 0 is not included.
  - Section 5.3: the parenthesis of v1.2 could be read as conflicting with Section 3.1, so it was corrected.
  - Section 6.1: the 2 ranges of the enumeration were written.
  - Section 6.2: "the finite number of solutions" and "the case in which partial sums cancel" of [ESS] had been mixed up and written as "the side of the exceptions"; this was corrected. It was written that a sum can also collapse to one term by terms piling up without cancellation, and that the 408 cases have not been divided into the two.
  - Section 8.2: it was written that the uniform curvature is the curvature of the phase, and that for the curvature of a space such as a sphere the series does not stop.
  - Section 8.3: it was written that how to define the viewing angle without sums and division has not yet been written as a formula.
  - Section 8.6: the word "short repetition" differed between the table and the list; this was corrected. It was written that the length needed to write an exponent also grows by addition at every step, and that what is taken as the condition of failure is a growth by multiplication at every step.
  - Section 9: causal sets [BLMS] were added (checked against Crossref).

## Record of AI involvement

The drafts of this paper were written by Claude Code (Claude Fable 5.2), based on dialogue with the author and on reading again the author's past papers and articles. The record of the thought experiment of December 28 between the author and ChatGPT (a self-updating finite-state system) was used as material for Section 8. The content of the hypotheses and the direction is the author's. The figures and the check computations of Appendix A were done by Claude Code. Draft 1 was read by another conversation of Claude Code, by Gemini and by ChatGPT, and those of their points that the author adopted were put into drafts 2 to 4. [ESS], [BS], [LN] and the example of $\theta \mapsto 2\theta$, the formula of [Hall], the table of Section 6.2 (200, 408, 416), $3^2 \equiv 1 \pmod 8$, the example of the product of units, the statement that when the commutator commutes with all elements the curvature is limited to being uniform (Gemini), and the statement that beyond it there are rungs where the series stops at a finite order (another conversation of Claude Code) came in from the points of the reviews.
