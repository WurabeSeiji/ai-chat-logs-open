# Was a scale of space hidden inside a rigid state where nothing moves?

In my previous article (December 7), I reported an experiment in which I took a finished state playing the role of the "vacuum", added one state from outside playing the role of a particle, and followed its motion. Because the state was given from outside, by the hand of God, that experiment was a step back from my real goal.

My goal is to read out spacetime, particles and interaction (observation) only from the relations among states, without placing a background spacetime in advance. For that, I need a foothold from which I can start inside the system, rather than giving things from outside.

Over the past two weeks, I have published three papers on Zenodo about that foothold. In this article, I summarize the point of the three.

### This paper (December 20, English PDF, latest version)
https://zenodo.org/records/25467179/files/paper_triangle_loop_product_localized_harmonics_and_base_wave_in_the_seedless_state_equally_spaced_lattice_read_as_phase_differences_without_background_long_period_beat_in_development_direction_needs_a_seed_20261220_en.pdf

### Zenodo (papers in English and Japanese, 19 figures, all programs and computed data)
https://doi.org/10.5281/zenodo.25454507

### Previous article (December 7, in Japanese)
https://note.com/kiharanoriaki/n/n93e793e9bc2b

![Flow of the three papers](results/figure_note_article_general_audience_english_four_figures_three_papers_flow_harmonics_sum_to_one_peak_equal_spacing_by_halving_and_long_beat_with_seed_20261221_fig1.png)
*Figure 1: Flow of the three papers. The experiment that keeps adding a seed, a starting point that does not break without a seed, and this time, the material for a scale found inside the rigid state.*

---

## 1. What kind of calculation is this?

I work with an array of numbers laid out in the shape of a cube. For example, 8×8×8 holds 512 numbers. To this array, I apply one fixed multiplication, which I call the triangle-loop product, again and again.

　Entry (i, j, k) of the new array = T(i, p, q) × T(q, j, r) × T(r, p, k), summed over all p, q, r

Three numbers pass their indices on one by one and form a loop (a triangle). The important point is that the array being multiplied and the array doing the multiplying are one and the same. The state uses itself as the rule and makes the next state. No rule is given from outside.

The calculation is exact, with no division and no rounding along the way. In my correction of December 6, I confirmed that dividing at every step creates false phenomena.

---

## 2. The first paper: what happens if a seed keeps being added?

### Paper (December 16, English PDF, latest version)
https://zenodo.org/records/25467178/files/paper_triangle_loop_seed_on_every_state_at_every_step_degeneration_to_8_cells_stops_state_enters_2x2x2_space_20261216_en.pdf

In earlier experiments, when I added a small trigger (I call it a seed) only once at the start, the 8×8×8 array collapsed in about 350 steps into a state where only 8 numbers remain, and stopped there. The development did not continue.

So I tried adding a seed to every cell at every step.

- The collapse stopped. Even after 40,000 steps, 64 to 512 cells stay alive.
- However, the structure of the octonion multiplication table placed at the start did not survive. The state went into a very small space, 2×2×2.
- Changing the precision of the calculation (256, 512 and 1024 bits) did not change the fact that it does not collapse, or that it enters the 2×2×2 space.

If a seed keeps being added, the development does not stop. But where it ends up is a small 2×2×2 world. Then what if I put that 2×2×2 front and center from the start? That became the starting point of the next paper.

---

## 3. The second paper: a starting point that does not break without a seed

### Paper (December 17, English PDF, latest version)
https://zenodo.org/records/25467177/files/paper_triangle_loop_product_an_initial_value_usable_as_a_base_point_2x2x2_sign_array_in_every_block_does_not_collapse_without_seed_20261217_en.pdf

There are 256 arrays of size 2×2×2 made only of +1 and −1. Checking all of them, I found ones that keep their size under this multiplication, only swap their signs, and return to the original after two steps.

A state in which such an array is laid out regularly inside a large array

- did not break at all without a seed: 40,000 steps for 8×8×8 and 64×64×64, and 100 steps for 512×512×512.
- has no direction in which a very small disturbance grows. I confirmed this with an exact integer calculation (to first order).
- can be placed exactly, using only +1, −1 and 0, with no random numbers and no calculation in advance.

There is a limit, however, to clear changes of size. When one cell is made larger by 1/16, the state left this starting point after about 15,400 steps. With 1/1024 and 1/640,000 it did not leave for 100,000 steps, but what happens after that is unknown. There is an upper limit to the size of the change and the number of steps for which it can be used as a starting point.

Even so, I now have a starting point that is confirmed to do nothing if nothing is done. With it, when I change something later, I can clearly tell whether a change I see is the result of what I changed.

But this state was too rigid. No block can be told apart from any other, and there is no near or far. Neither distance nor the direction of development could be read. The paper said so and ended there.

---

## 4. The third paper (this time): does the rigid state really hold nothing?

Here I remembered something I had been thinking about for a long time.

When you pluck a string, the basic wave set by the length of the string (the fundamental) and finer waves at integer multiples of it (the harmonics) sound at the same time. Stacking many harmonics gathers the wave sharply at one place. I have long thought that the position of a wave is where the center of the basic wave lies, and that the spread of a wave is how high an order of harmonics it contains.

If the rigid state holds a harmonic structure and a basic wave, then the material for reading position is already in the state before anything is broken.

This time, I studied the state in which the same 2×2×2 array is packed into every cell with no gaps (a different state from the one in the second paper). This state also does not move at all for 40,000 steps without a seed.

### 4-1. Inside an indistinguishable state, there were harmonics gathering at one point

From the 8 numbers of the 2×2×2 array, I choose two to make a pair, take one as horizontal and the other as vertical, and read them as the direction of an arrow (a phase). Then the direction of every pair lands exactly on an integer multiple of 45 degrees, and they become 8 harmonics, of order 0 to 7. All 8 have the same weight.

When these 8 waves are added together, a peak stands at only one of the 8 points on the circle, and the other 7 points are exactly 0.

![Adding the 8 harmonics, a peak stands at one point](results/figure_note_article_general_audience_english_four_figures_three_papers_flow_harmonics_sum_to_one_peak_equal_spacing_by_halving_and_long_beat_with_seed_20261221_fig2.png)
*Figure 2: Top, the 8 waves of order 0 to 7. Bottom, their sum. The red points are the values at the 8 points on the circle; only one is 128, and the other 7 are exactly 0.*

Counting over the whole 8×8×8 array (512 numbers, a little over 260,000 pairs), a peak likewise stands at only one point. This is a calculation with integers only, with no error.

To be honest, a peak at one point by itself happens whenever there are equal numbers of + and −, and it is not a property of this array alone. What is specific to this array and this multiplication is that the structure is kept without breaking however many times the multiplication is repeated, and that the multiplication changes the direction of the waves by exactly 1, 3, 5 or 7 times. In the paper I wrote this distinction as a section of its own.

### 4-2. A basic wave (base wave) can be fixed

In the packed state, every 2×2×2 lump is the same. If I take things that cannot be told apart to be the same thing, I can read one lump as a single point. Then the whole becomes an "all the same" array one size smaller. I group this again into 2×2×2 lumps. After repeating this a few times, the whole becomes a single 2×2×2.

For 8×8×8, 64×64×64 and 512×512×512 alike, the end is the same single 2×2×2. I named the wave read when the whole is taken as one 2×2×2 the basic wave for the whole, the base wave. What the size N of the array decides is how finely it can be divided (the resolution). The presence of the 8 harmonics and their equal weights do not depend on N.

### 4-3. Equal spacing because the parts cannot be told apart

From here on, this is my reading placed on top of the confirmed facts. It is a hypothesis and needs verification.

I read the whole as one turn of phase. I split that turn into two. The two parts cannot be told apart. If their widths were different, there would be a mark: the wider one and the narrower one. Since there is no mark, the widths must be equal. I split each again into two. Repeating this, the centers of the parts line up at equal spacing.

![Splitting one turn into two indistinguishable parts again and again, the centers line up at equal spacing](results/figure_note_article_general_audience_english_four_figures_three_papers_flow_harmonics_sum_to_one_peak_equal_spacing_by_halving_and_long_beat_with_seed_20261221_fig3.png)
*Figure 3: Splitting one turn into 2, 4 and 8 parts. The red points are the phases of the centers of the parts.*

That the contents are all the same and cannot be told apart did not mean that position cannot be read. It is the opposite. It is precisely because they cannot be told apart that an equally spaced scale holds. Position is read not by differences in content but by the phase of the center of the base wave.

Only differences of phase can be read. Where the origin is, is not in the state. In the three-dimensional space we live in, too, the origin is only fixed for convenience.

In the first version, I wrote that "which direction to call the first axis is not in the state either." That was wrong. Of the three indices, the second can be told apart from the other two by the values of the state (the first and third cannot be told apart from each other). How to assign this difference to a reading of the three directions of space is not yet decided.

So the claim this time is that, without placing a space, an equally spaced scale made by a standing wave can be read out. Seen along one direction this scale looks flat and straight, yet the whole is finite and closed. This is the same feature as the space seen by inhabitants living along a great circle on a sphere (the 3-sphere S³). My reading is that the inhabitants think they are measuring distance, but are in fact measuring differences of phase.

### 4-4. The direction of development needs a seed

So far, this is about the state without a seed. In this state, all that happens is a short repetition in which the signs go and come back every two steps; no development over the long run takes place.

Then what happens with a seed? At the start, I make just three cells slightly larger (for example by 1/16). The seed is put in only once, at the start.

Then, in the difference from the calculation without a seed, a beat with a very long period appeared. Conversely, when the cells were made smaller by 1/16, no peak appeared, and the difference suddenly grew at around step 1,920. The beat appeared with the seed that makes the cells larger.

![A long-period beat appears only when a seed is added](results/figure_note_article_general_audience_english_four_figures_three_papers_flow_harmonics_sum_to_one_peak_equal_spacing_by_halving_and_long_beat_with_seed_20261221_fig4.png)
*Figure 4: Three calculations with the seed strength changed to 1/16, 1/32 and 1/64. Halving the seed halves the peak height and doubles the period. Without a seed (blue) it stays at 0 throughout.*

- With seed strength 1/16, the difference peaked at step 960 and returned to 0 at step 1,920. With 1/32 it returned at step 3,860, and with 1/64 at step 7,700. The period times the seed strength comes to about 120 in every case.
- When I made an equation that recasts the state into 64 variables, this value came out as 120.507, in agreement with the calculation. With the same equation, making the array larger makes this value longer in proportion to the total number of cells (N cubed).
- With equal seeds, the difference suddenly grew at exactly twice the period, and the state switched to a different form.

This long beat is a wave that is not in an integer relation like the harmonics. I read it as a half wavelength of the direction of development, something that could be the foundation for a scale in the direction of development.

The scale of space can be read without a seed, but the scale in the direction of development needs a seed. This difference is what I am most curious about this time.

![The spread right after the seed is added, seen in the public viewer](results/figure_unity_viewer_public_site_packed_n8_displacement_from_the_reference_cell_000_times_17over16_screenshots_at_tau_0_1_2_10_20261220.png)
*Figure 5: Screens of the public viewer. When one cell is made slightly larger, the displacement from the reference spreads to 7/8 of all the cells in two steps. The arrangement of the spheres is only for ease of viewing and does not represent places.*

Public viewer: https://www.salesweb2.jp/unity/

---

## 5. What is not yet known

This is as far as this paper could say. I have not yet touched the following.

- Can development that needs a seed and the symmetric scale of space without a seed coexist in one state?
- When a seed is added, how does the spacing of the scale move? Does the center of the wave move as if sliding sideways? Is that seen as an excitation on the scale? Or does the scale hardly move, while only the center of a particle-like wave moves a lot?
- From which quantity of the state should the phase in the direction of development be read?
- Checking from the state whether this scale really is a sphere (S³). When I matched the directions of the pairs inside one state against the relations of a sphere, with the direct reading not one of the 24 ways fit. I think this is because the comparison uses only one moment and drops the direction of development, but a comparison that includes the direction of development has not been done yet.

What I measured in the calculations with a seed is included in the paper as a record for these questions, without drawing conclusions.

---

## 6. The errors along the way are kept too

Along the way, I once made a calculation that read a wave along the order of the array's indices (the gentlest wave of the Fourier transform) as the base wave. But it fixed the harmonics from the relations among the values, while taking only the base wave from the side of the indices, so they were not the fundamental and harmonics of the same wave. This calculation was not used for the results, and it is kept in the paper together with the reason it was not used.

After publication, the three papers received public AI reviews on XSci, and I revised them by checking each point against the calculations (the current versions are v1.3 for the experiment that keeps adding a seed, v1.3 for the starting point, and v1.2 for this paper). Errors that the reviews correctly pointed out, like the matter of the axis above, I corrected; the points I did not adopt are kept, with my reasons, in the appendix of each paper.

I publish all the programs and outputs of the calculations, errors and misreadings included. I think that anyone being able to redo the same calculation and check it is the foundation of this research.

---

## Links to all materials and reproduction code

Every calculation can be reproduced with programs that use no random numbers. The calculations of the harmonics and the base wave use integers only and finish quickly on an ordinary computer.

### This paper (Zenodo, CC BY 4.0)
- **Title**: Localized Harmonic Structure and Base Wave in the Seedless State of the Triangle-Loop Product of a 3D Cubic Array: Reading an Equally Spaced Lattice as Phase Differences Without Placing a Background Space; the Long-Period Beat in the Direction of Development Needs a Seed
- **Author**: Noriaki Kihara (WF System Co., Ltd.)
- **Zenodo**: https://doi.org/10.5281/zenodo.25454507 (Version DOI: 10.5281/zenodo.25467179, v1.2)
- **English PDF**:
  https://zenodo.org/records/25467179/files/paper_triangle_loop_product_localized_harmonics_and_base_wave_in_the_seedless_state_equally_spaced_lattice_read_as_phase_differences_without_background_long_period_beat_in_development_direction_needs_a_seed_20261220_en.pdf

### The two earlier papers introduced in this article
- **The experiment that keeps adding a seed** (December 16): https://doi.org/10.5281/zenodo.25260553
- **A starting point that does not break without a seed** (December 17): https://doi.org/10.5281/zenodo.25323242

### Previous article, this article in Japanese, public viewer, full reproduction repository
- **Previous article** (December 7, in Japanese): https://note.com/kiharanoriaki/n/n93e793e9bc2b
- **This article in Japanese**: https://note.com/kiharanoriaki/n/nec6ef7d6c4d6
- **Public viewer**: https://www.salesweb2.jp/unity/
- **GitHub repository** (all code, logs and figures): https://github.com/WurabeSeiji/ai-chat-logs-open

#TheoreticalPhysics #Physics #Mathematics #QuantumGravity #Octonions #EmergentSpacetime #Harmonics #StandingWave #NumericalExperiment #ArbitraryPrecision #ReproducibleResearch #IndependentResearch #OpenScience #Zenodo
