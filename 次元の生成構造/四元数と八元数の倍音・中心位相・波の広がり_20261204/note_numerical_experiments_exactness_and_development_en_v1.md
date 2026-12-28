# Why does a state that can be written down exactly refuse to change?

In my previous article (December 21), I reported that the material for an equally spaced scale was hidden inside a rigid state where nothing moves. I left two questions for the next step: what moves when a seed is put in, and from which quantity of the state the direction of development can be read.

For the past week (December 22 to 28), I worked on those questions. What I looked for was a state that is gathered in one place, whose shape does not break, and whose phase keeps rotating. Nothing can be read from a state that is frozen and does not move. Nothing can be read from a state that breaks apart, either. I wanted to know whether a state between the two can be set from the start.

I will give the conclusion first. I did not find one. A way to read space and the direction of development (x, y, z, t) from the state could not be derived from these experiments. This is not a report that the idea has been refuted. It is a report that the range I tried did not reach it. But as to why it did not reach, a limit that lies in the form of this multiplication itself has come into view. That is the subject of this article.

I put everything, including the experiments that did not work, into one paper and published it on Zenodo on December 28.

### This paper (December 28, English PDF)
https://zenodo.org/records/25706848/files/paper_triangle_loop_product_numerical_experiments_normalization_grains_rotating_levels_exact_complex_states_octonion_cells_seed_confinement_exactness_and_development_did_not_go_together_20261228_en.pdf

### Zenodo (papers in English and Japanese, 16 figures, all programs and computed data)
https://doi.org/10.5281/zenodo.25706847

### Previous article (December 21, in Japanese)
https://note.com/kiharanoriaki/n/nec6ef7d6c4d6

![The claims of this paper](figures_added_for_the_numerical_experiment_paper_v2_figure_a7_labels_fixed_figure_a8_seed_confinement_and_figure_1_panel_of_the_claims_from_saved_tables_20261228/figures_v11/figure_1_panel_of_the_claims_the_authors_reading_and_claims_1_to_8_en.png)
*Figure 1: The claims of this paper. The upper box is my reading; the 8 boxes below are what was checked.*

---

## 1. What kind of computation is this?

I work with an array of numbers arranged in the shape of a cube. For 8×8×8, there are 512 numbers. To this array I apply, again and again, a fixed multiplication that I call the triangle-loop product.

　entry (i, j, k) of the new array = ( T(i, p, q) × T(q, j, r) ) × T(r, p, k), summed over all p, q, r

It is a multiplication in which three numbers hand an index to one another and close into a loop. The side that is multiplied and the side that multiplies are the same single array. The state uses itself as the rule and makes the next state. No rule is given from outside.

This formula has two features that matter later. It multiplies three numbers. And it adds up many such products.

---

## 2. Before that: two errors were found in the way I computed

To see that a shape does not break over a long computation, the computation itself has to be trustworthy. While preparing, I found that the program I had been using had two errors.

- The first was a flaw in how the part that holds the digits of a number was handled.
- The second was that the order in which the three numbers were multiplied differed from the order of the formula written in the papers.

For ordinary numbers (real or complex), the answer is the same in any order. But for the numbers called octonions, which appear later, the answer changes with the order of multiplication. The order is part of the definition of this product. Getting the order wrong was an error that should not have happened.

I went back through all 38 papers on the triangle-loop product that I had published. In 18 of them, the factors were multiplied in an order different from the formula, or the program did not fix the order. However, all of them were computations with real and complex numbers, so the difference in the answers is limited to the very small difference that arises when digits are rounded during the computation. The list of the 18 papers is in the paper.

I then rebuilt the program. The rebuilt program agreed, at every step of 30 runs × 1,000 steps and in every digit, with a separate computation that traces the same rule with integers only.

The results this time are written in two clearly separated groups: those checked with the rebuilt program and exact computation, and those from the old program that have not been taken again. The results from the old program are kept as a record, but I do not count them as grounds for the conclusion.

---

## 3. What I tried (a record from the old program)

In the first four days I tried the following three things. All are results from the old program.

- **Making the size the same at every step** (normalization). In this product, the overall size grows by a third power at every step. If I divide at every step to keep the size the same, would there be more states that keep rotating stably? I tried 5 ways. Only one of them kept the shape, and that one also stopped the motion.
- **Placing a grain**. I placed a grain in which a pair of facing blocks carries the units of the numbers called quaternions. Even with a disturbance around it, it kept its shape for 6,000 steps, and its internal phase kept moving. But the position of the grain did not move. No motion that advances in a fixed direction appeared.
- **Adding more rotations**. A state in which every cell has a value and the phase rotates could be set when there was one kind of rotation. When I increased it to 2 to 4 kinds, the shape broke within about 15 to 20 steps once a disturbance was added, and only one kind remained.

Tidying up by division does not make the state I am looking for. Trying to make the rotation richer reduces it to one. That was the first half.

---

## 4. A state that can be written with powers of 2 alone does not move from the shape it was given

For the second half, I used the rebuilt program and exact computation with integers only.

First I thought about states whose digits do not grow. I put into the cells numbers that can be written with powers of 2 such as 1, 2, 4, 8, their signs, and the imaginary unit. If, after the multiplication, the sum collapses to a single term, the answer can again be written with a power of 2. Such a state can go on being written with numbers of the same short length, however many times the product is repeated.

For the small 2×2×2 array, I counted all such settings. With two ways of choosing the numbers, there are a little over 16.77 million and 64 million of them.

- Most settings can no longer be written with powers of 2 after the first multiplication (98.6 % for the 16.77 million).
- When I followed the states that stayed writable up to 40 steps, their shape either did not change at all or returned after 2 steps. Nothing else.
- The rest either had all cells become 0, or had the ratio of sizes between cells open beyond a billion at steps 3 to 4 (I stopped following those states there).

![Enumeration of 2×2×2](figures_added_for_the_numerical_experiment_paper_from_saved_data_engine_difference_enumeration_7_complex_runs_mantissa_bits_parts_by_plate_stopped_angles_v1_20261228/figures/figure_a2_enumeration_of_2x2x2_states_outcomes_and_period_of_the_shape_en.png)
*Figure 2: The result of counting every 2×2×2 setting that can be written with powers of 2 alone. The states that stay writable only repeat with period 1 or 2.*

From this enumeration I learned two ways to build, from formulas and not by trial and error, states that can be used as a background. This is a gain. When I ran 7 of them on 8×8×8 for 1,000 steps each, every digit was as the formula says.

But the shape stays as it was set. The only thing that changes is a single number multiplying the whole. A state that can be written down exactly did not move from the shape it was given.

---

## 5. Even with octonions in the cells, a motion that keeps rotating did not appear

Next, I dropped one assumption.

To read a phase, fineness is needed. If the phase is a single circle, it has to be cut as finely as the number of things to be told apart. In 8×8×8, that cut is not fine enough. But it was my own assumption that there is only one phase. The imaginary unit has a direction. If the content of a cell is an octonion (7 imaginary directions) instead of a complex number (1 imaginary direction), states should be distinguishable even with a coarse cut.

I expected one more thing from octonion cells. I have long thought that distance is the viewing angle of a triangle, and that this angle is itself the strength of interaction. In the triangle-loop product with ordinary numbers, whether two cells are connected is decided only by whether they share an index. It is either connected or not connected at all. That is too coarse to be read as a viewing angle. If the content of a cell has a direction, I thought, the angle between directions might work as a coupling strength that changes smoothly.

I ran 12 computations on 8×8×8. In 8 of them, every cell has a slightly different direction and no seed is put in; in 4, one seed is added to such a state.

- In the 6 runs with a tilt in the directions, all 512 cells kept a value for 1,000 steps. There was no divergence and no vanishing. I learned that the shape of octonions is hard to break.
- The directions move at every step. But there was no motion that keeps rotating the same way. They only go back and forth near fixed directions.
- The states set so that the sum collapses to one term agreed exactly with the formula in every cell at every step. And the phase did not move.
- In one run with a seed added, the angles of 384 of the 512 cells stopped from steps 184 to 231. The remaining 128 kept moving, but it could not be said that they rotate in one direction.

Even with octonions, the motion I was looking for did not appear.

---

## 6. What came into view: once the sum no longer collapses, the numbers become 3 times as long at every step

Putting the results so far side by side, one dividing line came into view.

A state in which the sum collapses to one term kept the length of its numbers at 1 bit over 1,000 steps. When one seed is put into the same state, the sum no longer collapses. Then the length needed to write the numbers became about 3 times as large at every step.

- The 4 runs computed with a precision of 576 bits all used up the precision at step 5 (1 → 17 → 39 → 125 → 367 → 576 bits).
- It is the same in an integer computation with no rounding at all. The longest number grew as 14, 43, 130, 393 bits, and reached 2.58 million bits in 11 steps.

![Length needed to write the numbers](figures_added_for_the_numerical_experiment_paper_from_saved_data_engine_difference_enumeration_7_complex_runs_mantissa_bits_parts_by_plate_stopped_angles_v1_20261228/figures_v4/figure_15_mantissa_bits_per_step_and_gap_between_the_largest_and_the_smallest_cell_full_range_axis_label_on_two_lines_en.png)
*Figure 3: Left: the length needed to write the numbers (number of bits). The 4 runs with a seed reach the limit of the precision at step 5. Right: the gap in size between the largest cell and the smallest cell.*

The reason is simple. What first makes a number that cannot be written as one term is the sum. After that, the product of three numbers makes the length 3 times as large: multiplying three numbers of length b gives a length of about 3b.

Raising the precision hardly helps. Making the precision 3 times as large adds only one more step that can be taken without rounding. Division that keeps the size the same at every step does not solve this either. What division adjusts is the scale of a number; the length of the number does not change.

---

## 7. The range a seed can reach was fixed exactly

There is one more thing I checked with exact integer computation.

I place the multiplication table of the octonions in the array and add a small seed to one cell. As the product is repeated, the influence of the seed spreads. But where it spreads was fixed. Values appear only in cells where a certain value determined by the three indices (the indices written in binary and compared digit by digit) is 0 or 1. In 8×8×8 the number of such cells stopped at 104 from step 2, and in 64×64×64 at 6,992 from step 3, and did not grow further. There are also cells that the seed should have reached but that remain exactly 0 because the terms cancel.

![Seed confinement](figures_added_for_the_numerical_experiment_paper_v2_figure_a7_labels_fixed_figure_a8_seed_confinement_and_figure_1_panel_of_the_claims_from_saved_tables_20261228/figures_v11/figure_a8_seed_confinement_cells_with_d_1_n8_step_2_n64_step_3_and_number_of_cells_at_every_step_en.png)
*Figure 4: The positions of the cells that the influence of the seed reaches, and the number of such cells at each step. It stops at a fixed number and does not grow.*

This is a phenomenon I had found on December 8, and this time I checked it again by exact computation. It can be read positively: an internal seed produces a set of cells in a fixed range. At the same time, it shows clearly that the way this product connects things is a choice between connected and not connected.

---

## 8. My reading: exactness and development do not go together within the form of this product

What follows is my reading, placed on top of the facts that were checked. It is a hypothesis and needs verification.

Within the form of the triangle-loop product, a state that can go on being written with numbers of a fixed length only has its shape repeat, becomes all 0, or has the ratio of sizes open. For a state that changes in any other way, the length needed to write it becomes about 3 times as large at every step.

In short, exactness and development do not go together. The exactness meant here is not about the number of digits of a computer. It is that the state can go on being written with numbers of a fixed length.

- A state in which the sum collapses to one term every time can be written with the same length forever. But the relations between cells do not change from those set at the start.
- To make a new relation, the sum must fail to collapse.
- Once the sum no longer collapses, the product then makes the length 3 times as large at every step.

That a new relation is made, and that the length needed to write the state keeps growing, were two faces of one and the same event.

In this product, a relation is not made in one step. Only after many repetitions, when the state has settled into a form consistent with itself, should distance and the direction of development become readable. Yet a state in which relations have begun to form needs 3 times the length with each repetition. Before the relations I want to read have settled, the state can no longer be written with a fixed length. This is my reading of why space and the direction of development could not be derived.

Looking back, in a paper of November 20, before I began this product, I had made a table of the conditions that an update without a background should satisfy. Its first row says: built only from products of states; no sum followed by normalization. The same paper also says that the concrete form of an update satisfying those conditions had not yet been written. The triangle-loop product is a form that joins products by a sum. The experiments this time showed that the length of the numbers begins to grow exactly where that sum comes in. Rather than having run into a new wall, I take it that I have come back, from the side of experiment, to a condition I had set myself.

This reading falls if either of the following is found: a state in which the sum keeps collapsing to one term and which nevertheless keeps changing in a way that is neither repetition, nor becoming 0, nor merely an opening ratio; or a state in which the sum does not collapse, the length of the numbers does not grow, and the shape still keeps changing.

---

## 9. One more paper published in the meantime

After the previous article, on December 22, I published one more paper.

### Paper (December 22, English PDF, latest version)
https://zenodo.org/records/25508874/files/paper_triangle_loop_product_tri_iteration_and_tensor_models_tri_in_the_wavefunction_denominator_crystal_U_star_and_the_2005_ansatz_20261221_en.pdf

While rereading the references of an earlier paper, I noticed that a series of studies by Professor Sasakura, in the field called tensor models, is extremely close to the formula I work with. An equation of the same form had already been set up in 2005. The same triangle multiplication had been proposed in 2007 and 2010. Through my own lack of study, I was late in noticing this.

I therefore read 33 of Professor Sasakura's papers and sorted out the relation. By exact computation I confirmed that a quantity that generates the triangle-loop product sits inside the formula of the wavefunction of that model, and that the state I called a crystal in an earlier paper can be built from the form of the 2005 solution. I have not been able to show what the repetition of the triangle-loop product corresponds to in the dynamics of that model. It was work in which I learned a great deal from research that had gone far along the same road before me.

---

## 10. What is still not known

- Which quantity of the state corresponds to distance and to the direction of development. The questions left in the previous article remain this time as well.
- How much of the motion after the length of the numbers exceeds the precision is a property of the system, and how much is the effect of rounding.
- Whether the angles that stopped in the octonion cells depend on the precision of the computation, and where the values of those angles come from.
- Whether, in octonion cells, the coupling strength works as a smooth viewing angle. I tried 12 initial states, and a quantity that reads the coupling strength directly has not yet been defined.
- Whether states that can be written with powers of 2 alone are limited, in larger arrays too, to repeating, becoming 0, or having the ratio open. I counted only 2×2×2.
- Taking again the results from the old program (section 3).

---

## 11. From here

The state makes its own next state, with no rule given from outside. I have pursued this idea in the form of the triangle-loop product for a little over a month, since the end of November. I still hold on to the core: that the action comes out of the state itself. In this month, the symmetry required by attraction, a starting point that does not collapse, and the scale inside a rigid state were all found within this form.

But the limit that came into view this time is not a matter of how the initial values are chosen. It is a matter of the form of the multiplication itself. Multiply three, then add. That addition makes relations and, at the same time, makes the numbers impossible to write down.

So I will stop, for now, piling up experiments in this form. Keeping the core, I will rethink the form itself, without taking for granted the slots of the indices, the way the triangle is joined, or the order of multiplication. I intend to write about that in the next article.

---

## 12. The errors and the predictions that failed are kept, too

This paper carries the list of the 18 papers in which the order of multiplication was wrong. The predictions I made before computing and that failed, and the errors along the way, are also listed in an appendix. For example, of the 89 items about the number of cells a seed reaches that I fixed in a document before computing, 2 turned out differently from the prediction.

Nor have I used results from the old program as grounds for the conclusion without checking them again. What has not been checked again is stated as such and carried as a record.

This paper is also published on XSci, where I have requested public AI reviews. When remarks arrive, I will check them one by one against the computations, as before.

The experiments that did not work, the errors, the programs and their outputs are all public. I consider it the foundation of this research that anyone can redo the same computation and check it.

---

## Links to all materials and reproduction code

All computations can be reproduced with programs that use no random numbers.

### This paper (Zenodo, CC BY 4.0)
- **Title**: Numerical Experiments on the Triangle-Loop Product of a 3D Cubic Array: Normalization, Grains, Rotating Levels, Exact Complex States, Octonion Cells, Seed Confinement — Exactness and Development Did Not Go Together Within the Form of This Operation
- **Author**: Noriaki Kihara (WF System Co., Ltd.)
- **Zenodo**: https://doi.org/10.5281/zenodo.25706847 (Version DOI: 10.5281/zenodo.25706848, v1.0)
- **English PDF**:
  https://zenodo.org/records/25706848/files/paper_triangle_loop_product_numerical_experiments_normalization_grains_rotating_levels_exact_complex_states_octonion_cells_seed_confinement_exactness_and_development_did_not_go_together_20261228_en.pdf
- **XSci** (public AI reviews; DOI: 10.66977/xsci.2612.001t): https://xsci.com/manuscript/d831367b-7a69-46a9-96bb-a3df65f7446b

### The other paper introduced in this article
- **Iteration of the Triangle-Loop Product Tri and Tensor Models** (December 22): https://doi.org/10.5281/zenodo.25495029

### Previous article, this article in Japanese, and the full repository
- **Previous article** (December 21, in Japanese): https://note.com/kiharanoriaki/n/nec6ef7d6c4d6
- **This article in Japanese**: https://note.com/kiharanoriaki/n/n72ac14293fac
- **GitHub repository** (all code, logs and figures): https://github.com/WurabeSeiji/ai-chat-logs-open

#TheoreticalPhysics #Physics #Mathematics #QuantumGravity #Octonions #EmergentSpacetime #NumericalExperiment #ArbitraryPrecision #ExactComputation #ReproducibleResearch #IndependentResearch #OpenScience #Zenodo
