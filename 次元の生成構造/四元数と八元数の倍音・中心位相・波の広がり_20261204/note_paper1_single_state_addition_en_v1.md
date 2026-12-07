# If you drop one particle from outside into a finished "vacuum universe", how does it move?

In my addendum of December 6 (the previous article), I reported that I had re-examined all 33 of my earlier papers with an exact calculation that no longer divides by the norm at every step (per-step norm normalization). What I did there was confirm the calculation errors and withdraw what did not hold up.

This time, on top of that exact calculation, I went looking for new facts for the first time. I have published the result on Zenodo as the first report of a three-part series of observation papers.

### Paper (English PDF)
https://zenodo.org/records/24932091/files/paper1_triangle_loop_n64_adding_one_state_to_stable_background_20261207_en.pdf

### Zenodo (papers in English and Japanese, 23 figures, all programs and computed data)
https://doi.org/10.5281/zenodo.24932090

### Previous article (addendum of December 6, in Japanese)
https://note.com/kiharanoriaki/n/nfb9099bf9f48

---

## 1. Why I ran this experiment

Earlier research showed that rich structure arises spontaneously just from computing loops of octonions around triangles. But no matter what I tried, I could not read out from those results any dynamics in which a particle-like state moves. My attempts to read out spacetime (x, y, z, t) did not work either.

So this time I relaxed the rules a little. I regarded the finished state as something like a vacuum universe, placed a particle-like state into it from outside, by the hand of God, and followed how it moved.

This is a considerable step back from my original goal, which is to read out spacetime, particles and interactions (observation) from nothing but the relations between states. Even so, I was able to read out some dynamical results.

However, the present experiment is built only from the three-way relations among just 64 elements (a 64×64×64 array). Its discreteness is extremely strong, and the freedom a particle-like state can take is limited. As a result, I could not derive dynamics such as translation, which I think cannot be read out without some flatness in the neighborhood.

If the system is enlarged to about 512×512×512, it may become possible to derive dynamics close to that. In my estimate, this is about the limit of the CPU environments generally available, and calculations with larger states would need a computing environment with an extremely large memory.

---

## 2. What the experiment is

- **The vacuum**: I took a set of octonion pairs (64×64×64), added a small seed, ran it for 400 steps, and used the settled state as the "vacuum".
- **The particle**: I laid a small state in the shape of a quaternion over part of this vacuum, from outside.
- **How it was added**: I varied the strength, the ratio of real to imaginary parts, the direction of the imaginary part and so on, trying 65 ways in all.
- **Calculation**: Everything was computed at two precisions, 256 bits and 512 bits, and only results on which both agreed were used for conclusions.

In the previous correction I found many cases where rounding in the calculation looked like a "physical phenomenon". This time, a way of telling them apart was built in from the start.

![The setup: top row is the state added from outside as the particle, bottom row is the background playing the vacuum](unified_engine_v2/bigexp_v0_1/runs/paper1_s3_precision_v2/figures/fig2_1_initial_layout_en.png)
*Figure 1: The layout when the calculation starts. The black 8×8 grids in the bottom row are the background playing the vacuum, present at all 64 outer positions. The top row is the state added from outside; the second from the right (H4) and the rightmost (the reference condition of this paper) are placed only at the 16 positions in the lower left (Figure 2-1 of the paper).*

---

## 3. Result 1: Adding a particle from outside did not break the vacuum

This system is very sensitive to its initial values, so I was worried that putting something in from outside might break the system itself. It turned out to be more stable than I expected.

- Up to a strength of 0.72, the vacuum did not budge. A quantity that expresses how the whole system shrinks also kept the same value (within 6 digits of 3/64), whatever the strength.
- At a strength of 0.73, the vacuum did not break; it moved all at once to another stable vacuum. The shrinking quantity jumped discontinuously to a value close to 1/16.

Between 0.72 and 0.73, the character of the system changes completely. It is behavior resembling a phase transition.

![How the vacuum changes with the strength of the added state. It jumps discontinuously between 0.72 and 0.73](unified_engine_v2/bigexp_v0_1/runs/paper1_s3_precision_v2/figures/fig3_2_real_amplitude_sweep_en.png)
*Figure 2: The horizontal axis is the strength added. The red band lies between 0.72 and 0.73. The middle column is the quantity expressing how the whole system shrinks: it stays at a constant value (close to 3/64) up to 0.72 and jumps to a value close to 1/16 at 0.73. The bottom row enlarges the region around the red band (Figure 3-2 of the paper).*

---

## 4. Result 2: The added particle spread over half the world in one step

I placed the particle at 16 of the 64 outer positions. In just one step, it also spread into the diagonally opposite block, reaching 32 positions: exactly half. After that it stayed at those 32 positions all the way to step 400.

In an earlier thought experiment, I had predicted that a wave without overtones would spread with "a width covering a hemisphere". That it covers half of the positions agrees with this prediction. Whether to read it as a hemisphere, however, is still a matter of interpretation.

![Positions where the added state is present. It spreads from 16 to 32 positions in one step and does not change up to step 400](unified_engine_v2/bigexp_v0_1/runs/paper1_s3_precision_v2/figures/fig4_3_block_maps_en.png)
*Figure 3: The top row shows where the added state is. At the far left (step 0) it is only at the 16 positions in the lower left, but at step 1 it also appears in the upper-right block, making 32 positions, and it stays at the same 32 positions up to step 400. The bottom row shows the phase at each position, read against the vacuum of the same step (Figure 4-3 of the paper).*

---

## 5. Result 3: The particle's motion became readable only when compared with the vacuum

This is the result I consider most important this time.

When I read the phase of the particle itself (where the crest of the wave is) with a single fixed ruler, it jumped by as much as 179.8 degrees in one step, and I could not tell how many turns it had made. This was one of the reasons I could not read out motion before.

So I switched to reading it against the vacuum of the same step. Then:

- The change per step stayed within 4.32 degrees for the reference condition and within 16.6 degrees across all conditions tried, so I could follow even how many turns it made (the winding number).
- The motion is not at constant speed. It is fast at first, gradually slows down, and settles toward a certain value.
- When the sign of the imaginary part is reversed, the motion runs in the opposite direction, like a mirror image.
- The motion that looked like "going to the opposite side and bouncing back" was not a slow advance followed by a reflection. It was a motion with a period of 2 steps, switching every step between about 0 degrees and about −178 degrees. Even when followed to step 4,000, no slow motion ever reached the opposite side and came back.

What cannot be read by looking at the state alone becomes readable when compared with a counterpart (here, the vacuum). This turned out to be a numerical confirmation of my view that reading something out requires a counterpart.

![The change per step of the phase read against the vacuum, and its values up to step 4,000](unified_engine_v2/bigexp_v0_1/runs/paper1_s3_precision_v2/figures/fig7_1_step_size_and_long_run_en.png)
*Figure 4: The left panel is the largest change per step of the phase read against the vacuum; for every condition it stays far below 180 degrees. The middle panel is the phase followed to step 4,000, with lines for 512 bits and open squares for 256 bits. The two precisions overlap, and there is no motion that wraps around to the opposite side (Figure 7-1 of the paper).*

---

## 6. Result 4: What I had earlier taken for "phenomena"

As of December 6, with one way of running the system, I had seen what looked like two phenomena: "a turnaround at step 280" and "a lock at 45 degrees at step 340". This time I re-examined them.

- **The turnaround at step 280**: It was not a turnaround of the particle's phase. It was the moment when the ratio of the energies of two edges inside the vacuum reached its minimum.
- **The lock at step 340**: It occurred around step 170 in the 256-bit calculation and around step 330 in the 512-bit calculation. It is an event whose timing depends on the precision of the calculation, not a physical phenomenon. Before and after it, the phase read against the vacuum agreed between the two precisions.

![The ratio of two edges in the vacuum (top) and the change in the particle's phase (bottom), side by side at the same steps](unified_engine_v2/bigexp_v0_1/runs/paper1_s3_precision_v2/figures/fig7_2_bg_ratio_and_phase_en.png)
*Figure 5: The top row is the ratio of the energies of two edges inside the vacuum; the bottom row is the change in the particle's phase. The dots in the top row mark the moment the ratio is smallest; what had looked like a turnaround at step 280 was this minimum (Figure 7-2 of the paper).*

As with the previous correction, this is something I could tell apart only because I moved to the exact calculation.

---

## 7. What could not be read out, and the next step

As I wrote in Section 1, what I could follow this time was the motion of the phase. The trajectory of a particle moving from place to place (translation) has not been read out.

Nor could I decide, at the coarseness of 64×64×64, whether the motion of the phase is a rotation within a single plane (S¹) or a motion on a wider three-dimensional sphere (S³).

The next step is to enlarge the system to about 512×512×512 and run the same experiment. On my machine one step takes about 12 seconds, and running one condition for 400 steps takes about 80 minutes. With large computing resources, I think it is within reach.

I am also preparing an experiment with overtones added (the second report) and an experiment with two particles of different phases (the third report).

The programs used for the calculations, all the computed data, and the 23 figures (in Japanese and English) with their numerical values are published on Zenodo and GitHub.

---

## Links to all materials and reproduction code

Every calculation can be reproduced with programs that use no random numbers. Before publishing, I unpacked the released zip into an empty folder, ran the procedure in Section 15 of the paper from start to finish, and confirmed that it gives the same results.

### Paper (Zenodo, CC BY 4.0)
- **Title**: Observation Experiment of Adding One State from Outside to a Stable Background of the 3D Cubic Triangle-Loop Product (N = 64)
- **Author**: Noriaki Kihara (WF System Co., Ltd.)
- **Zenodo**: https://doi.org/10.5281/zenodo.24932090 (Version DOI: 10.5281/zenodo.24932091)
- **English PDF**:
  https://zenodo.org/records/24932091/files/paper1_triangle_loop_n64_adding_one_state_to_stable_background_20261207_en.pdf

### Previous article, preceding paper, and full reproduction repository
- **Previous article** (addendum of December 6, in Japanese): https://note.com/kiharanoriaki/n/nfb9099bf9f48
- **This article in Japanese**: https://note.com/kiharanoriaki/n/n93e793e9bc2b
- **Erratum synthesis paper** (Zenodo): https://doi.org/10.5281/zenodo.24886183
- **GitHub repository** (all code, logs and figures): https://github.com/WurabeSeiji/ai-chat-logs-open

#TheoreticalPhysics #Physics #Mathematics #QuantumGravity #Octonions #Quaternions #EmergentSpacetime #NumericalExperiment #ArbitraryPrecision #ReproducibleResearch #IndependentResearch #OpenScience #Zenodo
