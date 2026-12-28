# Why are the two theories so accurate, and why do they not become one?

In my previous article (December 28), I reported that I had followed a multiplication called the triangle-loop product for a little over a month, and that it did not reach a way to read space and the direction of development. I wrote that I would stop piling up experiments in this form for now and reconsider the form itself. This article is the continuation.

To reconsider, I read again all 96 of my note articles since April, from the newest back to the oldest. I also went back to the main text of the papers those articles cite. It turned out that the wall I ran into in December was not a new wall. Since April, I had approached the same wall many times and started over each time.

I will give the conclusion first. The sum (Σ) was not what was wrong. A sum is right on states that satisfy a certain condition. And the states that satisfy that condition are states that can be read correctly but in which nothing happens. From this one insight, I try to answer an old question of physics with hypotheses. Why are general relativity and the standard theory so accurate? And why, even so, do they not become one?

I put this into one paper and published it on Zenodo on December 28. It is not a paper of proofs, and not a paper of experiments. It looks back over one year of research, sets up hypotheses, and decides the direction again. No new computations were made.

### This paper (December 28, English PDF)
https://zenodo.org/records/25710208/files/paper_thought_experiment_why_general_relativity_and_the_standard_theory_are_highly_accurate_in_the_locally_flat_regime_and_not_unified_sums_are_right_on_self_consistent_states_where_cross_terms_cancel_20261228_en.pdf

### Zenodo (papers in English and Japanese, 5 figures, all records and programs)
https://doi.org/10.5281/zenodo.25710207

### Previous article (December 28)
https://note.com/kiharanoriaki/n/n1510a780636d

![The whole of this paper](figures_for_the_thought_experiment_paper_claims_panel_timeline_of_7_threads_same_triple_second_order_loss_and_17_goals_from_formulas_and_tables_written_first_v1_20261228/figures/figure_1_panel_motive_insight_3_hypotheses_what_to_reconsider_and_direction_en.png)
*Figure 1: The whole of this paper. The top row is the motive and the insight, the middle row is the three hypotheses, and the bottom row is what to reconsider and the direction from here.*

---

## 1. The question: accurate, and yet not one

Modern physics has two pillars. One is general relativity, which deals with gravity and spacetime. The other is the standard theory, which deals with elementary particles and their forces.

Both theories are astonishingly accurate. Nobody knows quite why, but they explain many phenomena with extremely high accuracy. And yet nobody has been able to put the two together into one theory.

One thing is known. Look only at a small region, and regard spacetime there as flat. Under this approximation (the locally flat regime), the two theories fit extremely well. Even if there is some curvature, a first-order computation, that is, a computation along a line, works. Problems seem to appear from second order on, where an area is swept and the effect of curvature can no longer be ignored. That much is known.

This is also the question I wrote in my paper of October 21 as the starting point of my research.

Let me state my position clearly. **General relativity and the standard theory are exactly right**. What is missing, I think, is the way of understanding them. I am not saying that the two theories are wrong, or that they are only rough approximations. My thought is that there is a common mechanism that supports the accuracy of both, and that it has not yet been put into words.

---

## 2. How far along the 17 goals

Since April, I have looked for a theory that does not assume a background spacetime at the start, and that reads out spacetime, particles and forces from the relations between states alone. There are 17 goals. I set the deadline at December 31 of this year.

I read the main text of my past papers again and judged the 17 goals one by one. I divided them into those derived as formulas, those for which an example was constructed numerically or as a model, those where a physical name was only given to a formula that holds, those that are hypotheses, and those not yet done.

![The 17 goals](figures_for_the_thought_experiment_paper_claims_panel_timeline_of_7_threads_same_triple_second_order_loss_and_17_goals_from_formulas_and_tables_written_first_v1_20261228/figures/figure_5_the_17_research_goals_class_and_where_the_basis_is_with_the_authors_own_view_en.png)
*Figure 2: The judgment of the 17 research goals, and the dates of the papers where the basis is. The right end is my own view.*

- Goals 1 to 9 are in effect reached (they include 2 where only an example was constructed and 2 where only a name was given).
- For goals 10 to 12, the direction is visible.
- From goal 13 on, it is not visible: the fine-structure constant and the Planck constant, the mass ratio of the electron and the proton, the mass hierarchy, and unification.

What is reached has a common shape. The law on the side of the state is simple and linear. Physics appears on the side where it is squared and read. The dead ends also have a common shape. When the state closes exactly, it does not move. When I try to make it move, rounding, division or a sum comes in. This paper reads these two as the front and the back of the same thing.

---

## 3. For one year, I kept approaching the same wall

What the rereading showed is that the subject of this paper did not first appear in December.

![The course of one year](figures_for_the_thought_experiment_paper_claims_panel_timeline_of_7_threads_same_triple_second_order_loss_and_17_goals_from_formulas_and_tables_written_first_v1_20261228/figures/figure_2_timeline_april_to_december_2026_7_threads_of_the_same_subject_and_corrections_en.png)
*Figure 3: From April to December. The dates of the articles placed on 7 threads of the same subject. Circles are articles; squares are corrections and restarts.*

The 7 threads are these.

- Seen along a line, it is flat; curvature appears only on an area (April, June, October).
- A sum cancels the inside and leaves only the edge (April, September).
- When the formula "the sum of squares is zero" is expanded, the formula "the sum of the cross terms is zero" comes out (July, August, October).
- That formula is not something to assume; it comes out of the state being consistent with itself (August, October).
- Being locally flat is not an approximation but a property of reading on a closed state (July, October).
- The two theories are exactly right. The problem is adding from outside the cancellation, and dividing (August).
- The source of development is making the action again from the state itself (July, September, November).

The corrections and restarts also happened in the same place: the retraction in August, the fix of a hidden division, the correction of 33 papers on December 6, and the rebuilding of the computation program on December 26 and 27. All of them have to do with division, and with rounding inside a sum.

I had been going around the same wall for 9 months.

---

## 4. The insight: the sum is not what is wrong

There is one formula, the most basic one, that I have used all along. Line up complex numbers z, square them and add them, and the result is zero.

　Σ z² = 0

Writing a complex number as z = a + i b, its square is

　z² = (a² − b²) + 2ab·i

So the first formula says the same thing as the following two.

　Σ (a² − b²) = 0
　Σ 2ab = 0

Look at the second one. 2ab is the term that comes out, besides a² and b², when (a + b)² is expanded. It is called the cross term. The second formula does not drop the cross terms. **It requires that the cross terms cancel as a whole**.

Here is an example with integers. Take the three numbers z = 2 + i, 1 + 2i, 2 − 2i. Their squares are 3 + 4i, −3 + 4i, −8i, and the sum is exactly zero.

- Sum of a² − b²: 3 − 3 + 0 = 0
- Sum of 2ab: 4 + 4 − 8 = 0
- Sum of a² + b²: 5 + 5 + 8 = 18

What cancels is the difference and the cross term; the sum of a² + b² remains. These three quantities are tied together by a formula learned in school.

　(a² − b²)² + (2ab)² = (a² + b²)²

For a = 2, b = 1, it is the 3-4-5 right triangle.

![The same triple](figures_for_the_thought_experiment_paper_claims_panel_timeline_of_7_threads_same_triple_second_order_loss_and_17_goals_from_formulas_and_tables_written_first_v1_20261228/figures/figure_3_the_same_triple_state_plane_readout_plane_sum_of_squares_zero_and_table_of_5_papers_en.png)
*Figure 4: The state (a, b) and the three quantities read by squaring it. The lower right shows how this triple was read in 5 of my past papers, which dealt with different systems.*

This triple appeared again and again in my past papers, which dealt with different systems: sometimes as position and distance, sometimes as momentum and mass. What the cross term 2ab is to be read as in physics (charge, mass, or a local clock) is not yet decided. But I do state plainly that the cross term has a meaning.

Here is the insight.

**The sum (Σ) is not what is wrong. On states where the cross terms cancel, the sum is right**.

A state where the cross terms cancel is a state that is consistent with itself (a self-consistent state). On such a state, the sum of the differences and the sum of the cross terms are both zero, so what remains is only the sum of a² + b². If that is read, everything is read as a whole. The problem lies in using the sum where the cross terms do not cancel, as if they cancelled.

Until now, I had been quite thorough about not bringing sums and division into the theory. But I had made one exception: the computation that multiplies and then adds (the sum of products). Matrix multiplication and the triangle-loop product both have a sum inside. **Making the sum of products an exception was the mistake**. That is what I see on looking back.

---

## 5. Hypothesis 1: what is dropped begins at second order

From here I set up three hypotheses. All of them are my hypotheses, and verification is still to come.

The first is about why the two theories are accurate.

The two theories are extremely accurate in the locally flat regime because both of them read on states where the cross terms cancel. On such states, the sum, multiplying by the conjugate, and the division that sets the magnitude to 1 (normalization) drop nothing. What is dropped begins at second order (area).

The same thing happens in two separate settings.

- **Normalization**. The quantity dropped by the division that evens out the magnitude is cosh φ − 1, where φ is the logarithm of the ratio of magnitudes. When φ is small, this begins at φ²/2. There is no first-order term.
- **Curvature**. Draw a square with side length s on a sphere of radius R. The side lengths are not distorted. What is distorted is the angle, and its deviation from a right angle begins at (s/R)²/4. The angle of a square with side length 1 is 91.62 degrees for R = 3, and 107.36 degrees for R = 1. As long as one reads along a single line, curvature has no effect at all. It takes effect from the area.

![What is dropped begins at second order](figures_for_the_thought_experiment_paper_claims_panel_timeline_of_7_threads_same_triple_second_order_loss_and_17_goals_from_formulas_and_tables_written_first_v1_20261228/figures/figure_4_what_is_dropped_begins_at_second_order_cosh_minus_1_and_angle_of_the_geodesic_square_en.png)
*Figure 5: The quantity dropped by normalization, and the deviation of the angle of a square on a sphere. Both have slope 2 and no first-order term.*

This structure of orders appears as it is in well-known physics. The quantum corrections to gravity are extremely small at low energy, and without matter the one-loop computation is finite. Divergence appears from two loops. In electromagnetism and gauge theory, physics appears in the phase picked up by going once around a closed path, and the inside of the path cancels.

My reading is this. The two theories are written on the place where the cross terms cancel. Adding, multiplying by the conjugate and dividing there lose something only from second order; at first order nothing is lost. What was lost is put back afterwards, in forms such as renormalization. Because what was dropped is put back once more, the theories hold with high accuracy.

Reading renormalization this way is my reading, not the standard explanation.

---

## 6. Hypothesis 2: the place that is read correctly is the place where nothing happens

The second is about why the two do not become one.

The two theories cannot be unified because the form of the update of the state, where the cross terms do not cancel, has not yet been written. The place where the cross terms cancel is the place that is read correctly, and at the same time it is the place where nothing happens.

"Nothing happens" does not mean that the state has stopped. The phase keeps rotating. It means that, on the side that reads the conserved quantities, no new event that can be told apart appears.

In my past systems, every exactly closed state was like that.

- If only the conserved quantities are read, the angle freezes.
- An exactly self-consistent state only has its phase rotate. What grows is not the exact state itself but a slight deviation from it.
- A state that is completely locked makes nothing happen. What has meaning is the place that is near but does not quite match.
- In the triangle-loop product, a state where the sum gathers into one term can be written exactly, but its shape only repeats (the previous article).

This paper reads these as one fact. **The place where the sum is right and the place where nothing happens are the same place**. The conserved reading (a² + b²) is exact, and nothing happens there. Everything that happens is on the side of the cross terms.

The two theories are accurate because they stand on the conserved reading. They do not become one because the form of the update on the side of the cross terms has not been written.

I think this is also why goals 13 and beyond are not visible. The fine-structure constant and the mass ratios are quantities that come out of the motion where the cancellation is not complete. There is not yet a form in which to write that motion. That the theories cannot be unified and that the values of the constants have not come out are one and the same gap.

In October I wrote that the effect of gravity lies on the side of the interference term and the amplitude, and that because it is dropped, it has to be put back later by renormalization. The result that divergence is suppressed when gravity is included has been known since the 1960s. In my reading, the problem was the attempt to add gravity from outside the cancellation.

---

## 7. Hypothesis 3: for the triangle-loop product, the problem was in the form

The third is about the dead end I reported in the previous article.

The triangle-loop product did not work, not because of the core (the action is determined by the state itself), but because of the form of the operation. The center of this is that the sum that adds the components of the state remains in the update.

Let me read the results of the previous article again in the words of this one.

- A state where the sum gathers into one term kept a number length of 1 bit through 1,000 repetitions. And its shape only repeated. This corresponds to a state where the cross terms cancel. The sum breaks nothing, the state can be written exactly, and nothing happens.
- When one seed was put in and the sum no longer gathered, the length of the numbers went 1, 17, 39, 125, 367 bits, about 3 times at every step.
- When all placements were counted in a small 2×2×2 array, most of them (98.6 %) could no longer be written exactly at the first step.

This can be read as the same thing as Hypothesis 2, coming out as numbers of a computation without rounding. What is wrong is neither the sum itself nor the product itself. It is the pair of a sum that does not gather and a product of three numbers.

This wall does not seem to be special to the triangle-loop product. In number theory there is a theorem that, inside a collection of numbers closed under multiplication, the combinations that add up to land again in the same collection are finite in number, apart from the cases that cancel (2002, Evertse, Schlickewei and Schmidt). That most placements can no longer be written at the first step, and that the ones that stay writable are the states that cancel, has the shape of this theorem. It is not a theorem about the triangle-loop product, so this part is a hypothesis.

One more circumstance, specific to the triangle-loop product, was found. For a certain family of initial values, the action is the sum of the squares of the state itself. Then, as soon as the sum of squares becomes zero, the action itself vanishes, and at the next step all values become zero. Going on rotating while the sum of squares stays zero is not possible in this form. In another system I dealt with earlier, the two went together.

The core is kept: not giving the action and the rule from outside; that what cannot be told apart is the same thing; the idea that distance is the viewing angle of a triangle and that this is the strength of the coupling. What I doubt is placing the frame of indices first, the way the triangle is joined, and fixing the order of multiplication from outside.

---

## 8. The direction from here

This is the main body of the paper.

- **The sum goes to the reading side; the update uses exponents and phases alone**. If numbers are held as exponents, a product becomes a sum of exponents, and it is exact. What changes the shape is only the sum of the numbers themselves. So whether things cancel is made an event that happens within the resolution of the reading side, not an event that happens to the state. "It is there or not" is replaced by "it is visible or not".
- **Handle a product whose result changes with the order without expanding it into components**. What decides the order of multiplication should be the viewing angle between states. No separate quantity is brought in from outside for the order. There is a pitfall, though. If a large multiplication table written in components is used, it goes straight back to a sum of products. Bundling things into a symbol and not looking inside leaves the sum in place.
- **Build up from small gates**. A huge system is not built at once. The behavior of the smallest part is examined, the coupling between parts is put in a form that the state itself decides, and the parts are built up.
- **On that basis, on to goal 13 and beyond**. What I look for is not a completely locked state but a pair that is near and does not quite match. Only when the place where the cancellation is complete and the place where it is slightly broken can be handled in the same way of writing can the values of the constants be asked about.

The paper also lists candidates that are already known, and their walls: the operation that takes the larger one, table lookup in a world of finitely many numbers, a map that multiplies the phase by an integer, and the series for a product whose result changes with the order.

I also wrote that the last candidate has a clear limit. When the discrepancy from swapping the order is settled by just one phase, the product can be written with a sum of exponents and a phase for the enclosed area alone. No sum of components appears. But then the curvature is limited to a uniform one, the same everywhere. If the curvature changes from place to place, the rungs beyond are needed. The range that can be written without bringing out a sum of components is arranged in rungs like a ladder, and the rungs count at which order one leaves the locally flat regime. This connects, from the side of the operation, with Hypothesis 1: what is dropped begins at second order.

---

## 9. What is not yet known

- What the cross term 2ab is to be read as in physics. It can be read as charge, as mass, or as a local clock. I leave them side by side without deciding.
- The number of repetitions, when one says that the state returns after some number of repetitions. It is almost certain that it is finite, but if it is extremely large it cannot be told apart from infinity. Whether "returning" means returning completely, or settling into a steady state, is not known either.
- The concrete form of the update where the cross terms do not cancel. This is the work from here.
- What takes over the role that the sum had, of making new relations, without increasing the length of the numbers? This is the one question the direction has to answer.
- The cross term appears in three layers (inside one state, between states, and between the components of a superposition). Deriving with formulas that these three cancellations come from one mechanism.

---

## 10. What would make me revise this view

I stated the hypotheses plainly. In return, I decided for each claim what finding would make me revise it.

- The claim that the sum remaining in the update keeps exactness and development from going together. It is wrong if a development is found that stays a sum of products, can go on being written with a fixed length, and is not a short repetition.
- The claim that fixing the roles of the indices from outside goes against anonymity. I revise it if that fixing is derived as a necessity from the internal relations of the state.
- The direction of combining an update by exponents and phases alone with cancellation on the reading side. I revise it if counting all the candidates of small systems gives only short repetitions.
- The direction that the viewing angle decides the coupling and the order. I revise it if the update cannot be determined without treating partners with the same viewing angle as distinct.
- The claim that no new event appears where the state is self-consistent. It is wrong if a new relation that can be told apart is made while self-consistency is kept.

---

## 11. How this paper was made

This paper contains no proofs and no experiments. Instead, I made clear where each basis lies. Each statement carries a tag: a known fact found in textbooks or original papers, a formula that can be checked on the spot, history written in my past papers, or my hypothesis. My own past papers are not used as a basis. They are cited as the record of approaching the same problem many times.

The index of the 96 articles, the record of checking the original papers, the programs and tables of the 5 figures, and the check of the references are all on Zenodo and in the repository.

The drafts were written by an AI (Claude Code), based on dialogue with me and on reading my past papers and articles again. The content of the hypotheses and the direction is mine. I had other AIs (another conversation of Claude Code, Gemini and ChatGPT) read the draft, and the points I adopted are written in the version history. The theorem from number theory and the limit that the curvature is uniform came in from those points. The claims were not weakened in response. The hypotheses are stated as hypotheses, and verification is still to come.

This paper is also published on XSci, where I have ordered public AI reviews.

It is not a finished theory. For one year, I approached the same wall many times and started over. This paper puts where that wall is into one way of saying it, and decides which way to go next.

---

## Links to all materials

### This paper (Zenodo, CC BY 4.0)
- **Title**: Thought Experiment: Why Are General Relativity and the Standard Theory Extremely Accurate in the Locally Flat Regime, and Why Can They Not Be Unified? — The Hypothesis That a Sum Is Right on Self-Consistent States Where the Cross Terms Cancel, and the Direction After the Suspension of the Triangle-Loop Product —
- **Author**: Noriaki Kihara (WF System Co., Ltd.)
- **Zenodo**: https://doi.org/10.5281/zenodo.25710207 (Version DOI: 10.5281/zenodo.25710208, v1.0)
- **English PDF**:
  https://zenodo.org/records/25710208/files/paper_thought_experiment_why_general_relativity_and_the_standard_theory_are_highly_accurate_in_the_locally_flat_regime_and_not_unified_sums_are_right_on_self_consistent_states_where_cross_terms_cancel_20261228_en.pdf
- **XSci** (public AI reviews; DOI: 10.66977/xsci.2612.001u): https://xsci.com/manuscript/e3b7b765-b2e6-4857-acb7-ed4e7bef0418

### The previous paper
- **Numerical Experiments on the Triangle-Loop Product** (December 28): https://doi.org/10.5281/zenodo.25706847

### Previous article, this article in Japanese, and the repository
- **Previous article** (December 28): https://note.com/kiharanoriaki/n/n1510a780636d
- **This article in Japanese**: https://note.com/kiharanoriaki/n/na7e3fda99f67
- **GitHub repository** (records, figures and programs): https://github.com/WurabeSeiji/ai-chat-logs-open

#TheoreticalPhysics #Physics #Mathematics #GeneralRelativity #StandardModel #QuantumGravity #EmergentSpacetime #ThoughtExperiment #Hypothesis #ResearchSummary #IndependentResearch #OpenScience #Zenodo
